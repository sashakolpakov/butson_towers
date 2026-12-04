"""Nondense exact audit of three more fixed prime Spence parameters."""
from pathlib import Path
import sys,json,time,hashlib,importlib.util,os
import numpy as np
from sympy import isprime
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[3]),str(HERE)]
from audit_extended_families import all_shift_strong,direct_first_step
source=HERE/'audited-final-extended_spence_families.py'
spec=importlib.util.spec_from_file_location('additional_source_recipe',source);mod=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mod;spec.loader.exec_module(mod)

def packed(a):
    return int.from_bytes(np.packbits(np.asarray(a,dtype=np.uint8),bitorder='little').tobytes(),'little')

def exact_character(q):
    assert q%4==1 and isprime(q)
    squares={a*a%q for a in range(1,q)}
    row=np.array([0]+[1 if a in squares else -1 for a in range(1,q)],dtype=np.int64)
    assert np.array_equal(row,row[(-np.arange(q))%q]) and row.sum()==0
    p,n=packed(row==1),packed(row==-1);mask=(1<<q)-1
    for shift in range(q):
        sp=((p>>shift)|(p<<(q-shift)))&mask
        sn=((n>>shift)|(n<<(q-shift)))&mask
        value=(p&sp).bit_count()+(n&sn).bit_count()-(p&sn).bit_count()-(n&sp).bit_count()
        assert value==(q-1 if shift==0 else -1),(q,shift,value)
    return row,dict(q=q,prime_verified=True,character_method='explicit set of all nonzero squares',zero_sum_and_evenness_verified=True,all_cyclic_Paley_core_Gram_coefficients_checked=q,core_Gram='qI-J',dense_q_by_q_core_allocated=False)

def main():
    start=time.process_time();report=[]
    for q in [233,10301,30757]:
        rows,origin=mod._prime_recipe(q)
        assert np.array_equal(rows,rows[:,(-np.arange(rows.shape[1]))%rows.shape[1]])
        # A complete circulant Gram is certified by all its cyclic coefficients.
        # Symmetric circulants commute algebraically, so dense products add no information.
        norms=all_shift_strong(rows,(rows.shape[1],),q,0)
        chi,paley=exact_character(q)
        literal=[''.join('+' if x==1 else '-' for x in row)for row in rows]
        rec=dict(q=q,base_order=1262*(q+1),source_width=rows.shape[1],parameter_range='every integer r >= 0 by the uniform strong-norm induction',starter_origin=origin,literal_first_rows_pm=literal,literal_rows_sha256=hashlib.sha256(rows.astype(np.int8).tobytes()).hexdigest(),exact_starter_check=norms,exact_Paley_check=paley,full_large_first_recurrence_materialized=False,full_large_first_recurrence_claimed=False)
        if q==233:
            expanded=direct_first_step(rows,q,chi)
            rec['first_recurrence_exact_check']=all_shift_strong(expanded,(rows.shape[1],q),q,1)
            rec['first_recurrence_endpoint_order']=1262*(q+1)*q
            rec['full_large_first_recurrence_materialized']=True
            rec['full_large_first_recurrence_claimed']=True
        report.append(rec)
    output=dict(schema='independent-three-additional-Spence-parameter-audit-v1',passed=True,source_recipe_module_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),parameters=report,scope='Exact complete cyclic starter and Paley core Grams for all three parameters; full first recurrence additionally for q233. No dense big core or final endpoint and no full first recurrence for q10301 or q30757.',all_parameter_proof='Uniform Turyn symmetric-circulant starter theorem, strong M/P induction and complete T631 substitution, as audited in EXTENDED_FAMILY_AUDIT.md.',no_new_Lean_claim=True,no_priority_claim=True,cpu_seconds=time.process_time()-start)
    (Path(os.environ.get('BUTSON_FAMILY_AUDIT_OUT','/tmp/butson-family-independent-replay'))/'additional-parameters-independent-audit.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(dict(passed=True,parameter_count=len(report),starter_shifts=sum(x['exact_starter_check']['all_group_shifts_checked']for x in report),core_shifts=sum(x['exact_Paley_check']['all_cyclic_Paley_core_Gram_coefficients_checked']for x in report),q233_full_first_shifts=report[0]['first_recurrence_exact_check']['all_group_shifts_checked'],cpu_seconds=output['cpu_seconds'])))
if __name__=='__main__':main()
