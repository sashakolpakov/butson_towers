"""Supervisor regression tests: durable witnesses, finite exclusions and immutable plans.

The installed module is used by default. Set QUOTIENT_CAMPAIGN_MODULE to
test a standalone source copy. No compiler or native workers run.
"""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import signal
import tempfile
import unittest
from unittest import mock

SOURCE=Path(os.environ['QUOTIENT_CAMPAIGN_MODULE'])if 'QUOTIENT_CAMPAIGN_MODULE'in os.environ else None
if SOURCE is not None and SOURCE.is_file():
    spec=importlib.util.spec_from_file_location('quotient_campaign_under_test',SOURCE)
    campaign=importlib.util.module_from_spec(spec);spec.loader.exec_module(campaign)
else:
    from search.code import quotient_campaign as campaign

class CampaignTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='quotient-supervisor-test-')
        self.addCleanup(self.temp.cleanup)
        self.out=Path(self.temp.name)
        for sig in(signal.SIGTERM,signal.SIGINT):
            old=signal.getsignal(sig);self.addCleanup(signal.signal,sig,old)
    def model(self,ident='m0',p=9,r=11,rows=None):
        rows=rows or [[-9,-7,-7,-7,-7,-7],[-3]*6,[-3,-3,-1,-1,-1,-1],[-3,-1,-1,-1,-1,1]]
        return dict(id=ident,p=p,r=r,order=24*p*r+20,rows=rows,modes='FFFF',projection_feasible=True)
    def setup_campaign(self,models):
        frozen=self.out/'frozen';frozen.mkdir();(frozen/'control.txt').write_text('fixed source\n')
        plan=dict(schema='continuous-quotient-source-campaign-v1',models=models,workers=1,segment_seconds=.01,pool_cap=10,draw_cap_per_row=100,stored_pair_cap=100,base_seed=7000,frozen_sha256={'control.txt':campaign.sha(frozen/'control.txt')},source_scope='Prescribed finite QR source model only; sampled batches are bounded.')
        campaign.atomic(self.out/'plan.json',plan)
        db=campaign.database(self.out)
        with db:
            db.execute('INSERT INTO meta VALUES (?,?)',('plan_sha256',campaign.sha(self.out/'plan.json')))
            db.executemany('INSERT INTO models VALUES (?,?,?)',[(m['id'],'active',None)for m in models])
        self.addCleanup(db.close)
        return plan,db
    def job(self,db,ident,model,state='running'):
        row=dict(id=ident,seed=7000+ident,model=model['id'])
        with db:db.execute('INSERT INTO jobs VALUES (?,?,?,?,?,?,?,?,?)',(ident,model['id'],row['seed'],state,None,'start',None,None,None))
        folder=self.out/'jobs'/f'{ident:08d}';folder.mkdir(parents=True)
        return row,folder
    def write_hit(self,folder,permutation,canonical):
        words=[canonical[i]for i in permutation]
        campaign.atomic(folder/'progress.json',{'join_pool_permutation':permutation})
        (folder/'matches.jsonl').write_text('{incomplete ignored}\n'+json.dumps(dict(words=words,join_pool_permutation=permutation,key_match_only=True))+'\n')

    def test_queue_deduplicates_permuted_native_words_and_persists_request(self):
        model=self.model();_,db=self.setup_campaign([model]);canonical=[11,22,33,44]
        a,fa=self.job(db,1,model);b,fb=self.job(db,2,model)
        self.write_hit(fa,[2,0,3,1],canonical);self.write_hit(fb,[1,3,0,2],canonical)
        campaign.ingest(self.out,db,a,model);campaign.ingest(self.out,db,a,model);campaign.ingest(self.out,db,b,model)
        records=db.execute('SELECT * FROM candidates').fetchall();self.assertEqual(len(records),1)
        item=records[0];self.assertEqual(item['state'],'pending');request=campaign.read(self.out/item['request_path'])
        unpacked=[None]*4
        for i,j in enumerate(request['join_pool_permutation']):unpacked[j]=request['words'][i]
        self.assertEqual(unpacked,canonical);self.assertFalse(request['new_matrix_claimed'])
        other=campaign.database(self.out)
        try:self.assertEqual(other.execute('SELECT count(*) FROM candidates').fetchone()[0],1)
        finally:other.close()

    def test_completed_empty_row_retires_translations_and_signs_only_in_same_factor_cell(self):
        base=self.model();same=[row[:]for row in base['rows']];same[0]=[-base['rows'][0][(j+2)%6]for j in range(6)]
        otherrows=[[5]*6,[7]*6,[9]*6,[11]*6]
        models=[base,self.model('equivalent',rows=same),self.model('different-factor',p=11,r=13,rows=same),self.model('unrelated-row',rows=otherrows)]
        _,db=self.setup_campaign(models);job,folder=self.job(db,1,base)
        campaign.atomic(folder/'result.json',dict(empty_complete_row_excludes_model=True,raw_population_per_row=[12,20,20,20],drawn_per_row=[12,3,3,3],accepted_per_row=[0,1,1,1]))
        (folder/'sampled-pools.jsonl').write_text('regenerable diagnostic\n')
        campaign.finish(self.out,db,job,base,0)
        states=dict(db.execute('SELECT id,state FROM models').fetchall())
        self.assertEqual(states,{'m0':'excluded','equivalent':'excluded','different-factor':'active','unrelated-row':'active'})
        self.assertEqual(db.execute('SELECT count(*) FROM exclusions').fetchone()[0],1)
        self.assertTrue((folder/'result.json').is_file());self.assertTrue((folder/'sampled-pool-receipt.json').is_file())
        self.assertFalse((folder/'sampled-pools.jsonl').exists())

    def test_sampled_empty_row_cannot_retire_model_and_status_preserves_scope(self):
        model=self.model();plan,db=self.setup_campaign([model]);job,folder=self.job(db,1,model)
        campaign.atomic(folder/'result.json',dict(empty_complete_row_excludes_model=True,raw_population_per_row=[12,20,20,20],drawn_per_row=[11,3,3,3],accepted_per_row=[0,1,1,1]))
        campaign.finish(self.out,db,job,model,0)
        self.assertEqual(db.execute('SELECT state FROM models').fetchone()[0],'active')
        self.assertEqual(db.execute('SELECT count(*) FROM exclusions').fetchone()[0],0)
        snapshot=campaign.status(self.out,db,plan,{},'control')
        self.assertEqual(snapshot['job_counts'],{'bounded':1});self.assertEqual(snapshot['model_counts'],{'active':1})
        self.assertEqual(snapshot['active_workers'],0);self.assertEqual(snapshot['candidate_orders'],[2396])
        self.assertTrue(snapshot['continue_after_source']);self.assertFalse(snapshot['new_matrix_claimed']);self.assertEqual(snapshot['scope'],plan['source_scope'])

    def test_plan_or_frozen_code_tamper_is_rejected(self):
        _,db=self.setup_campaign([self.model()]);campaign.validate(self.out,db)
        original=(self.out/'plan.json').read_bytes();plan=campaign.read(self.out/'plan.json');plan['workers']=2;campaign.atomic(self.out/'plan.json',plan)
        with self.assertRaisesRegex(ValueError,'plan hash mismatch'):campaign.validate(self.out,db)
        (self.out/'plan.json').write_bytes(original);campaign.validate(self.out,db)
        (self.out/'frozen/control.txt').write_text('changed\n')
        with self.assertRaisesRegex(ValueError,'Frozen file changed'):campaign.validate(self.out,db)

    def test_restart_recovers_uningested_witness_and_start_clears_stop_marker(self):
        model=self.model();_,db=self.setup_campaign([model]);job,folder=self.job(db,1,model)
        self.write_hit(folder,[3,1,0,2],[10,20,30,40]);(self.out/'STOP').touch()
        campaign.serve(self.out,max_jobs=0,poll=.001)
        candidates=db.execute('SELECT * FROM candidates').fetchall()
        self.assertEqual(len(candidates),1,'Existing native witness must be recovered before interrupted jobs are retired')
        self.assertEqual(candidates[0]['state'],'pending')
        fake=mock.Mock();fake.pid=12345
        with mock.patch.object(campaign.subprocess,'Popen',return_value=fake):self.assertEqual(campaign.start(self.out),12345)
        self.assertFalse((self.out/'STOP').exists(),'start must provide a usable resume after stop')

    def test_row_retirement_is_idempotent_and_never_deletes_native_matches(self):
        model=self.model();_,db=self.setup_campaign([model]);job,folder=self.job(db,1,model)
        self.write_hit(folder,[0,1,2,3],[1,2,3,4]);matches=(folder/'matches.jsonl').read_bytes()
        campaign.atomic(folder/'result.json',dict(join_pool_permutation=[0,1,2,3],empty_complete_row_excludes_model=True,raw_population_per_row=[12,20,20,20],drawn_per_row=[12,3,3,3],accepted_per_row=[0,1,1,1]))
        campaign.finish(self.out,db,job,model,0);campaign.finish(self.out,db,job,model,0)
        self.assertEqual(db.execute('SELECT count(*) FROM candidates').fetchone()[0],1)
        self.assertEqual(db.execute('SELECT count(*) FROM exclusions').fetchone()[0],1)
        self.assertEqual((folder/'matches.jsonl').read_bytes(),matches)
        request=db.execute('SELECT request_path FROM candidates').fetchone()[0];self.assertTrue((self.out/request).is_file())

if __name__=='__main__':unittest.main(verbosity=2)
