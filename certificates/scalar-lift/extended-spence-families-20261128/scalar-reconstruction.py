"""Record every field factor and the all-stage scalar reconstruction."""
from pathlib import Path
import json,sys

# Installed inside certificates/scalar-lift/extended-spence-families-20261128/.
ROOT=next((p for p in Path(__file__).resolve().parents if (p/'experiments').is_dir()),Path.cwd())
assert (ROOT/'experiments').is_dir(),'Run from the repository root'
sys.path.insert(0,str(ROOT))
from experiments.scalar_lift.extended_spence_families import ExtendedSpenceSource,PARAMETERS
from experiments.scalar_lift.williamson_scalar_endpoints import group_algebra_description


def report():
    outputs=[]
    for q,(p,e) in PARAMETERS.items():
        w=(q+1)//2
        for r in (0,1,12):
            source=ExtendedSpenceSource(q,r)
            algebra=group_algebra_description(source.group_dimensions)
            multiplicity=(q**r-1)//(p-1)
            assert all(f['multiplicity']==(1 if f['conductor']%p else multiplicity)
                       for f in algebra['cyclotomic_field_factors'])
            assert algebra['rational_dimension']==w*q**r
            assert sum(f['field_degree']*f['multiplicity']for f in algebra['cyclotomic_field_factors'])==source.order
            outputs.append(dict(q=q,p=p,field_degree=e,r=r,scalar_algebra=algebra,
                weighted_source_order=2524,weighted_source_Gram_scale=2524*source.order,
                weighted_source_entry_alphabet='signed copies of the four recorded group polynomials',
                weighted_source_is_Butson=False,endpoint_order=2524*source.order,
                endpoint_Gram_scale=2524*source.order,endpoint_alphabet=[-1,1],
                dense_endpoint_materialized=False))
    return dict(schema='extended-Spence-scalar-reconstruction-v1',
        all_parameter_range='Every retained q=p^e and every integer r>=0',
        all_parameter_group='G=C_w0 x (C_p)^(e*r), w0=(q+1)/2',
        all_parameter_field_factors=[
            dict(conductor='d for every d|w0',degree='phi(d)',multiplicity=1),
            dict(conductor='d*p for every d|w0',degree='phi(d)*(p-1)',multiplicity='(q^r-1)/(p-1); omit zero multiplicity at r=0')],
        all_parameter_dimension='sum phi(d)*(1+(p-1)*(q^r-1)/(p-1))=w0*q^r',
        involution='g -> -g, complex conjugation in each cyclotomic factor',
        trace='tau(a)=[identity]a=(1/|G|)*sum of all field traces with their full multiplicities',
        metric='I_|G| in the inverse-group basis; cyclotomic factor power-basis blocks have entries RamanujanSum_d(j-i)/|G|',
        reconstruction='Full rational group algebra, Fourier evaluation into all cyclotomic factors, and inverse Fourier reconstruction; no component is projected away.',
        multiplication='rho(f)[i,j]=f[j-i] with componentwise group subtraction',
        adjoint='rho(conjugate(f))=rho(f)^T',
        flatness='Disjoint signed coefficient supports and the four sign group-circulant images give signs in every final entry.',
        zero_policy='Retain zeros in field factors; only the complete group-basis reconstruction is asserted sign-flat.',
        finite_parameter_examples=outputs,all_parameters_covered_by_mathematical_formula=True,
        proof_assistant_checked=False)


if __name__=='__main__':
    destination=Path(sys.argv[1])if len(sys.argv)>1 else Path('/tmp/extended-spence-scalar-reconstruction.json')
    value=report();destination.write_text(json.dumps(value,indent=2)+'\n')
    print(json.dumps({'examples':len(value['finite_parameter_examples']),'output':str(destination),'all_field_factor_dimensions_verified':True}))
