"""Replay compact exact witnesses from the repository root; no downloads."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer,turyn_rows


def replay(directory=Path(__file__).resolve().parent):
    directory=Path(directory)
    summary=[]
    for order in (26968,41368,42808,43768):
        record=json.loads((directory/'compact'/f'H{order}-compact.json').read_text())
        payload=directory/'compact'/record['compact_payload']
        assert hashlib.sha256(payload.read_bytes()).hexdigest()==record['compact_payload_sha256']
        with np.load(payload,allow_pickle=False) as data:
            F=PairedOD(data['template'],data['WT_rows'],data['row_pairs'],data['column_pairs'])
        field=record['field_recipe']
        regenerated,_=turyn_rows(field['q'],field['primitive_generator'],field['quadratic_field_nonsquare'])
        assert np.array_equal(regenerated,F.rows)
        assert hashlib.sha256(F.rows.astype(np.int8).tobytes()).hexdigest()==record['WT_rows_int8_sha256']
        fp=F.verify()
        assert fp==record['paired_input_verification']
        T=PaleyPairedTransfer(F,order//8)
        tp=T.verify()
        assert tp==record['transfer_verification']
        assert T.order==record['order']==order and F.order==record['paired_input_order']
        rng=np.random.default_rng(1093)
        coords=np.r_[np.arange(8),8+np.arange(8)*(2*T.n),np.array([T.order-1])]
        grid=T.entries(coords[:,None],coords[None,:])
        ri=rng.integers(T.order,size=10000);ci=rng.integers(T.order,size=10000)
        values=T.entries(ri,ci)
        assert hashlib.sha256(grid.astype(np.int8).tobytes()+values.astype(np.int8).tobytes()).hexdigest()==record['entry_replay_sha256']
        summary.append({'order':order,'exact_structural_Gram_verified':True,
            'novelty_status':record['novelty_status'],'dense_final_Gram_replayed':False})
    return summary


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
