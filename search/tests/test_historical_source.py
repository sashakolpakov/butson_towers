import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest

spec=importlib.util.spec_from_file_location('historical_source',Path(__file__).resolve().parents[2]/'scripts/historical_source.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)


class HistoricalSourceTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)/'project';self.root.mkdir()
        code=self.root/'experiments/scalar_lift';code.mkdir(parents=True)
        (code/'proof.py').write_text('from pathlib import Path\nimport hashlib,json\nprint(json.dumps({"source":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),"data":Path("artifacts/input.txt").read_text()}))\n')
        (code/'williamson_inputs.json').write_text('{"literal":true}\n')
        data=self.root/'artifacts';data.mkdir();(data/'input.txt').write_text('unchanged data')
        (self.root/'hexagon_key.local').write_text('FAKE-PRIVATE-INPUT')
        states=code/'search-state';states.mkdir();(states/'derived.json').write_text('{}')
        self.manifest=module.create_snapshot(self.root,Path(self.temp.name)/'archive')

    def test_hashes_are_computed_from_real_original_bytes(self):
        snap=module.Snapshot(self.manifest)
        expected=hashlib.sha256((self.root/'experiments/scalar_lift/proof.py').read_bytes()).hexdigest()
        self.assertEqual(snap.source_digest('experiments/scalar_lift/proof.py'),expected)
        with self.assertRaises(module.HistoricalSourceError):snap.source_digest('experiments/scalar_lift/proof.py','0'*64)
        with self.assertRaises(module.HistoricalSourceError):snap.read_bytes('missing.py')

    def test_private_and_derived_store_files_are_not_archived(self):
        snap=module.Snapshot(self.manifest)
        self.assertFalse(any('hexagon' in name or 'search-state' in name for name in snap.contents))

    def test_provenance_certificates_stay_inside_the_replay_root(self):
        certificates = self.root / 'certificates'
        certificates.mkdir()
        record = certificates / 'order.json'
        record.write_text('{"order":12}')
        roots = {'artifacts': self.root / 'artifacts', 'certificates': certificates}
        with module.Snapshot(self.manifest).materialize(roots, copy_roots=('certificates',)) as replay:
            copied = replay / 'certificates/order.json'
            self.assertTrue(copied.resolve().is_relative_to(replay.resolve()))
            self.assertEqual(copied.read_bytes(), record.read_bytes())
            self.assertTrue((replay / 'artifacts').is_symlink())

    def test_archive_tampering_is_rejected(self):
        value=json.loads(self.manifest.read_text());archive=self.manifest.parent/value['archive']
        archive.write_bytes(archive.read_bytes()+b'bad')
        with self.assertRaises(module.HistoricalSourceError):module.Snapshot(self.manifest)

    def test_old_namespace_replay_uses_exact_source_and_explicit_data(self):
        snap=module.Snapshot(self.manifest)
        result=snap.replay_module('experiments.scalar_lift.proof',data_roots={'artifacts':self.root/'artifacts'})
        self.assertEqual(result.returncode,0,result.stderr)
        value=json.loads(result.stdout)
        self.assertEqual(value['source'],snap.source_digest('experiments/scalar_lift/proof.py'))
        self.assertEqual(value['data'],'unchanged data')

    def test_external_root_must_be_declared(self):
        snap=module.Snapshot(self.manifest)
        with self.assertRaises(module.HistoricalSourceError):
            with snap.materialize({'not-declared':self.root}):pass

    def test_unsafe_names_and_member_digests_are_rejected(self):
        for name in ['../escape.py','/absolute.py','a/../../b','a\\b']:
            with self.assertRaises(module.HistoricalSourceError):module.safe_name(name)
        value=json.loads(self.manifest.read_text());value['files'][0]['sha256']='f'*64
        self.manifest.write_text(json.dumps(value))
        with self.assertRaises(module.HistoricalSourceError):module.Snapshot(self.manifest)


if __name__=='__main__':unittest.main(verbosity=2)
