"""Replay current paired real Hadamard results with dated author-knowledge labels.

The dated exploratory certificates retain their original priority fields.
The current completed-order certificate supplies subsequent status decisions.
Exact structural Gram proofs and dense replay are separately recorded.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .paired_od import PairedOD, PaleyPairedTransfer, turyn_rows

ROOT=Path(__file__).resolve().parents[2]
CERTIFICATE=Path('certificates/scalar-lift/paired-od-completed-orders-20261128.json')
CURRENT_LEDGER=Path('certificates/scalar-lift/completed-order-inventory-v2.json')


def require(condition,message):
    if not condition:
        raise ValueError(message)


def read_bound(root,reference):
    path=root/reference['path']
    data=path.read_bytes()
    require(hashlib.sha256(data).hexdigest()==reference['sha256'],
            'Input hash mismatch: '+reference['path'])
    return path,data


def replay(root=ROOT,orders=None):
    root=Path(root)
    claim=json.loads((root/CERTIFICATE).read_text())
    read_bound(root,claim['proof_backend'])
    require(claim['status_convention']=="new to the best of the author's knowledge",
            'Unknown literature status convention')
    selected=None if orders is None else set(orders)
    records=[r for r in claim['orders'] if selected is None or r['endpoint_order'] in selected]
    require(selected is None or {r['endpoint_order'] for r in records}==selected,
            'Requested order is outside the current paired certificate')
    for reference in claim['literature_audits']:
        read_bound(root,reference)
    result=[]
    for record in records:
        require(record['status'] in ('new_to_best_of_authors_knowledge','known'),
                'Unaccepted order in completed paired-order certificate')
        _,data=read_bound(root,record['construction_certificate'])
        proof=json.loads(data)
        path,_=read_bound(root,record['compact_payload'])
        with np.load(path,allow_pickle=False) as payload:
            F=PairedOD(payload['template'],payload['WT_rows'],
                       payload['row_pairs'],payload['column_pairs'])
        field=proof['field_recipe']
        rows,_=turyn_rows(field['q'],field['primitive_generator'],
                          field['quadratic_field_nonsquare'])
        require(np.array_equal(rows,F.rows),'Finite-field source reconstruction mismatch')
        require(hashlib.sha256(F.rows.astype(np.int8).tobytes()).hexdigest()==
                proof['WT_rows_int8_sha256'],'Literal source hash mismatch')
        source=F.verify()
        require(source==proof['paired_input_verification'],
                'Complete paired-input Gram proof mismatch')
        n=record['endpoint_order']
        T=PaleyPairedTransfer(F,n//8)
        transfer=T.verify()
        require(transfer==proof['transfer_verification'],
                'Paley/transfer algebra proof mismatch')
        require(T.order==n==proof['order']==record['gram_scale'] and
                F.order==proof['paired_input_order'],'Order or Gram scale mismatch')
        require(record['complete_algebraic_endpoint_Gram_verified'] is True and
                record['proof_assistant_checked'] is False,
                'Incorrect exact/Lean proof scope')
        # Entry controls bind the literal entry convention independently of
        # the structural Gram proof; they are not a replacement for it.
        rng=np.random.default_rng(1093)
        coordinates=np.r_[np.arange(8),8+np.arange(8)*(2*T.n),[T.order-1]]
        grid=T.entries(coordinates[:,None],coordinates[None,:])
        ri=rng.integers(T.order,size=10000);ci=rng.integers(T.order,size=10000)
        values=T.entries(ri,ci)
        digest=hashlib.sha256(grid.astype(np.int8).tobytes()+values.astype(np.int8).tobytes()).hexdigest()
        require(digest==proof['entry_replay_sha256'],'Literal entry replay mismatch')
        if 'prior_representative_certificate' in record:
            _,data=read_bound(root,record['prior_representative_certificate'])
            prior=json.loads(data)
            path,_=read_bound(root,record['prior_representative_payload'])
            with np.load(path,allow_pickle=False) as payload:
                G=PairedOD(payload['template'],payload['WT_rows'],
                           payload['row_pairs'],payload['column_pairs'])
            field=prior['field_recipe']
            rows,_=turyn_rows(field['q'],field['primitive_generator'],
                              field['quadratic_field_nonsquare'])
            require(np.array_equal(rows,G.rows),'Classical source reconstruction mismatch')
            require(G.verify()==prior['paired_input_verification'],
                    'Classical paired-input proof mismatch')
            # The already checked conference and transfer algebra depend on q,
            # not the particular paired input. G.verify() discharges its full
            # Gram and pairing preconditions independently.
            require(prior['transfer_verification']==transfer,
                    'Classical conference/transfer data mismatch')
            U=PaleyPairedTransfer(G,n//8)
            witness=prior['literal_normalized_difference_witness']
            i,j=witness['row'],witness['column']
            def normalized(M):
                return int(M.entries(i,j)*M.entries(i,0)*M.entries(0,j)*M.entries(0,0))
            a,b=normalized(U),normalized(T)
            require(a==witness['classical_normalized_entry'] and
                    b==witness['new_paired20_normalized_entry'] and a!=b,
                    'Normalized labelled-matrix comparison mismatch')
            require(prior['Hadamard_monomial_inequivalence_claimed'] is False,
                    'Unsupported equivalence conclusion')
        result.append({'endpoint_order':n,'status':record['status'],
            'complete_algebraic_endpoint_Gram_verified':True,
            'dense_final_Gram_replayed':False,'proof_assistant_checked':False})
    return result


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--orders',nargs='+',type=int)
    args=parser.parse_args(argv)
    print(json.dumps(replay(orders=args.orders),indent=2))


if __name__=='__main__':
    main()
