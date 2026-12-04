"""Exact access to a frozen pre-migration source archive.

Historical hashes are checked against archived bytes. They are never
substituted for the digest of a relocated or modified active source file.
"""
from __future__ import annotations

from contextlib import contextmanager
import gzip
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile
import tempfile


class HistoricalSourceError(ValueError):
    pass


def digest_bytes(raw):
    return hashlib.sha256(raw).hexdigest()


def safe_name(value):
    name = PurePosixPath(value)
    if not value or name.is_absolute() or '..' in name.parts or '\\' in value or str(name) in ('', '.'):
        raise HistoricalSourceError('Archive paths must be relative regular-file names')
    return name.as_posix()


def create_snapshot(root, destination):
    """Snapshot the actual working files, including uncommitted source changes."""
    root = Path(root).resolve()
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=False)
    excluded = {'__pycache__', 'search-state', '_build', 'build', '.git', '.venv', '.lake'}
    suffixes = {'.py', '.cpp', '.h', '.hpp', '.json', '.sh', '.toml', '.yaml', '.yml', '.md', '.rst', '.txt', '.tex', '.bib', '.css', '.js', '.svg'}
    selected = []
    for prefix in ('experiments', 'src/hadamard', 'scripts', 'tests', 'docs', 'manuscript'):
        folder = root / prefix
        if not folder.exists():
            continue
        for file in folder.rglob('*'):
            if file.is_file() and not file.is_symlink() and not any(p in excluded for p in file.relative_to(root).parts):
                if file.suffix in suffixes or file.name == 'py.typed':
                    selected.append(file)
    for name in ('AGENTS.md', 'README.md', 'pyproject.toml', 'Makefile', '.gitignore', '.ignore'):
        if (root/name).is_file():
            selected.append(root/name)
    archive = destination/'sources.tar.gz'
    records = []
    with archive.open('wb') as stream:
        with gzip.GzipFile(filename='', mode='wb', fileobj=stream, mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode='w') as output:
                for file in sorted(set(selected)):
                    relative = safe_name(file.relative_to(root).as_posix())
                    raw = file.read_bytes()
                    mode = file.stat().st_mode & 0o777
                    info = tarfile.TarInfo(relative)
                    info.size, info.mode, info.mtime = len(raw), mode, 0
                    output.addfile(info, io.BytesIO(raw))
                    records.append(dict(path=relative, bytes=len(raw), sha256=digest_bytes(raw), mode=mode))
    manifest = dict(schema='historical-source-snapshot-v1', archive=archive.name,
                    archive_sha256=digest_bytes(archive.read_bytes()), files=records,
                    external_data_roots=['artifacts', 'certificates', 'release', 'formal'],
                    scope='Exact working-tree source snapshot; mutable search stores and private inputs are excluded.')
    path = destination/'manifest.json'
    path.write_text(json.dumps(manifest, indent=2)+'\n')
    return path


class Snapshot:
    def __init__(self, manifest, max_bytes=128*1024*1024):
        self.manifest_path = Path(manifest).resolve()
        self.manifest = json.loads(self.manifest_path.read_text())
        if self.manifest.get('schema') != 'historical-source-snapshot-v1':
            raise HistoricalSourceError('Unknown source snapshot schema')
        archive_name = safe_name(self.manifest['archive'])
        archive = self.manifest_path.parent/archive_name
        raw_archive = archive.read_bytes()
        if digest_bytes(raw_archive) != self.manifest['archive_sha256']:
            raise HistoricalSourceError('Source archive digest mismatch')
        self.records = {}
        for entry in self.manifest['files']:
            name = safe_name(entry['path'])
            if name in self.records:
                raise HistoricalSourceError('Duplicate source manifest entry')
            self.records[name] = entry
        self.contents = {}
        total = 0
        with tarfile.open(fileobj=io.BytesIO(raw_archive), mode='r:gz') as source:
            for member in source:
                name = safe_name(member.name)
                if not member.isfile() or name not in self.records or name in self.contents:
                    raise HistoricalSourceError('Unexpected, duplicate or nonregular archive member')
                expected = self.records[name]
                total += member.size
                if total > max_bytes or member.size != expected['bytes']:
                    raise HistoricalSourceError('Source archive size mismatch or budget exceeded')
                stream = source.extractfile(member)
                if stream is None:
                    raise HistoricalSourceError('Missing source member')
                raw = stream.read()
                if digest_bytes(raw) != expected['sha256']:
                    raise HistoricalSourceError('Archived source member digest mismatch')
                self.contents[name] = raw
        if self.contents.keys() != self.records.keys():
            raise HistoricalSourceError('Incomplete source archive')

    def read_bytes(self, relative, expected_sha256=None):
        name = safe_name(relative)
        if name not in self.contents:
            raise HistoricalSourceError('Historical source is unavailable: '+name)
        raw = self.contents[name]
        if expected_sha256 is not None and digest_bytes(raw) != expected_sha256:
            raise HistoricalSourceError('Requested historical digest is not available for '+name)
        return raw

    def source_digest(self, relative, expected_sha256=None):
        return digest_bytes(self.read_bytes(relative, expected_sha256))

    @contextmanager
    def materialize(self, data_roots=None, parent=None, *, copy_roots=()):
        """Expose the archived namespace only inside an ephemeral replay tree."""
        with tempfile.TemporaryDirectory(prefix='hadamard-historical-replay-', dir=parent) as temporary:
            root = Path(temporary)
            for name, raw in self.contents.items():
                path = root/name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(raw)
                path.chmod(self.records[name].get('mode', 0o644) & 0o777)
            for name, destination in (data_roots or {}).items():
                name = safe_name(name)
                if name not in self.manifest.get('external_data_roots', []):
                    raise HistoricalSourceError('Undeclared external replay data root')
                path = root/name
                if path.exists():
                    raise HistoricalSourceError('External root conflicts with archived source')
                destination = Path(destination).resolve()
                if not destination.is_dir():
                    raise HistoricalSourceError('Replay data directory is unavailable')
                if name in copy_roots:
                    shutil.copytree(destination, path, symlinks=True)
                else:
                    path.symlink_to(destination, target_is_directory=True)
            yield root

    def replay_module(self, module, arguments=(), data_roots=None, python=sys.executable,
                      timeout=600, *, copy_roots=()):
        """Run an explicitly selected historical module, normally with --check.

        This validates the archived program. It does not attest current code.
        The caller chooses a read-only verifier command and supplies preserved
        data roots; this helper never rewrites saved reports or their hashes.
        """
        relative = module.replace('.', '/')+'.py'
        if relative not in self.contents:
            raise HistoricalSourceError('Module is not part of the source snapshot')
        with self.materialize(data_roots, copy_roots=copy_roots) as root:
            environment = dict(os.environ)
            environment['PYTHONPATH'] = os.pathsep.join([str(root/'src'), str(root)])
            environment['PYTHONDONTWRITEBYTECODE'] = '1'
            return subprocess.run([str(python), '-B', '-m', module, *map(str, arguments)],
                                  cwd=root, env=environment, stdin=subprocess.DEVNULL,
                                  capture_output=True, text=True, timeout=timeout, check=False)
