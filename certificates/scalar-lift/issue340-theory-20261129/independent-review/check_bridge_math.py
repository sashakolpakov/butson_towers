"""Independent Gaussian/Fraction and counting-DP review of the bridge."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import argparse,hashlib,importlib.util,json,time

def qa(a,b):return tuple(x+y for x,y in zip(a,b))
def qn(a):return(a[0],-a[1],-a[2],-a[3])
def qm(q,r):
    a,b,c,d=q;e,f,g,h=r
    return(a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def ca(a,b):return(a[0]+b[0],a[1]+b[1])
def cm(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cn(a):return(a[0],-a[1])
def cmm(A,B):
    return[[tuple(sum(cm(A[i][k],B[k][j])[part]for k in range(len(B)))for part in[0,1])for j in range(len(B[0]))]for i in range(len(A))]
def chi(q):
    a,b,c,d=q
    return[[(a,b),(c,d)],[(-c,d),(a,-b)]]
def adj(A):return[[cn(A[j][i])for j in range(len(A))]for i in range(len(A[0]))]
def gamma(q):return[[cm((1,1),z)for z in row]for row in chi(q)]
def ctensor(A,B):
    return[[cm(A[i][j],B[k][l])for j in range(len(A[0]))for l in range(len(B[0]))]for i in range(len(A))for k in range(len(B))]
def flat_real(A):
    rows=[]
    for row in A:
        # Deliberately multiply 2x2 real matrices rather than use the engine's
        # closed formula for rho(z) F2.
        blocks=[]
        for a,b in row:
            R=[[a,-b],[b,a]];T=[[1,1],[1,-1]]
            blocks.append([[sum(R[i][k]*T[k][j]for k in[0,1])for j in[0,1]]for i in[0,1]])
        for i in[0,1]:rows.append([int(z)for block in blocks for z in block[i]])
    return rows
def verify_real(H):
    n=len(H);assert all(len(row)==n and set(row)<={-1,1}for row in H)
    for i,row in enumerate(H):
        for other in H[:i]:assert sum(a*b for a,b in zip(row,other))==0
    return dict(order=n,distinct_row_pairs_checked=n*(n-1)//2,literal_int8_sha256=hashlib.sha256(bytes(x%256 for row in H for x in row)).hexdigest())
def check_sequence(seq):
    for t in range(len(seq)):
        corr=tuple(sum(qm(seq[j],qn(seq[(j+t)%len(seq)]))[k]for j in range(len(seq)))for k in range(4))
        assert corr==((len(seq),0,0,0)if t==0 else(0,0,0,0))
def source_complex(seq):
    return[[gamma(seq[(j-i)%len(seq)])[a][b]for j in range(len(seq))for b in range(2)]for i in range(len(seq))for a in range(2)]

def run(module,doc,saved):
    started=time.perf_counter();module=Path(module);doc=Path(doc)
    sh=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    module_hash=sh(module);doc_hash=sh(doc)
    spec=importlib.util.spec_from_file_location('reviewed_bridge',module);engine=importlib.util.module_from_spec(spec);spec.loader.exec_module(engine)
    half=[tuple(F(x,2)for x in s)for s in product((-1,1),repeat=4)]
    axes=[tuple(F(sign if j==k else 0)for j in range(4))for k in range(4)for sign in(-1,1)]
    hurwitz=axes+half
    for q,r in product(hurwitz,repeat=2):
        assert chi(qm(q,r))==cmm(chi(q),chi(r))
    for q in hurwitz:assert chi(qn(q))==adj(chi(q))
    local=0;raw=set();collision=None;images={}
    for q in half:
        s=tuple(int(2*x)for x in q)
        assert gamma(q)==engine.gamma(s)
        assert cmm(gamma(q),adj(gamma(q)))==[[(2,0),(0,0)],[(0,0),(2,0)]]
        for r in half:
            t=tuple(int(2*x)for x in r)
            image=flat_real(ctensor(gamma(q),gamma(r)))
            assert image==engine.phi(s,t)
            verify_real(image);local+=1;value=qm(q,r);raw.add(value)
            if value in images and images[value][2]!=image:collision=(images[value][:2],(q,r))
            images[value]=(q,r,image)
    assert local==256 and len(raw)==24 and collision

    # A different census implementation: count possible norm-pairs in one
    # coordinate, then convolve that distribution four times.
    one=Counter()
    for a,b,c,d in product((-1,1),repeat=4):one[((a-b-c+d)**2,(a+2*b-c-2*d)**2)]+=1
    distribution=Counter({(0,0):1})
    for coordinate in range(4):
        next_distribution=Counter()
        for (u,v),count in distribution.items():
            for (x,y),ways in one.items():next_distribution[u+x,v+y]+=count*ways
        distribution=next_distribution
    first=sum(v for(u,w),v in distribution.items()if u==36)
    second=sum(v for(u,w),v in distribution.items()if w==36)
    assert sum(distribution.values())==65536 and(first,second,distribution[36,36])==(2304,5120,0)

    # Construct the published witnesses from their symbolic alphabet afresh.
    unit=(F(1),F(0),F(0),F(0));q=(F(1,2),)*4
    i=(F(0),F(1),F(0),F(0));j=(F(0),F(0),F(1),F(0));k=(F(0),F(0),F(0),F(1))
    alphabet={'+':unit,'-':tuple(-x for x in unit),'i':i,'j':j,'k':k,'x':qm(q,i),'y':qm(q,j),'z':qm(q,k)}
    def decode(word):
        values=[]
        for symbol in word:
            base=alphabet[symbol.lower()]
            if symbol.isupper():base=tuple(-x for x in base)
            values.append(qm(q,base))
        return values
    five=decode('x+JJ+');seven=decode('YJ+--+J');check_sequence(five);check_sequence(seven)
    product_rows=[qm(a,b)for a in five for b in seven];points=list(product(range(5),range(7)))
    pafs=[]
    for t,u in points:
        actual=tuple(sum(qm(product_rows[7*a+b],qn(product_rows[7*((a+t)%5)+(b+u)%7]))[c]for a,b in points)for c in range(4))
        assert actual==((35,0,0,0)if(t,u)==(0,0)else(0,0,0,0))
        pafs.append(dict(shift=[t,u],numerator=[int(4*x)for x in actual]))
    palette=set(product_rows);relations=[(a,b,qa(a,b))for a,b in product(palette,repeat=2)if qa(a,b)in palette]
    assert len(palette)==12 and len(relations)==8
    old=engine.actual_five_seven_product()
    assert [[int(2*x)for x in a]for a in five]==[list(a)for a in old['half_integral_inputs'][0]]
    assert [[int(2*x)for x in a]for a in seven]==[list(a)for a in old['half_integral_inputs'][1]]
    assert sorted(tuple(int(2*x)for x in a)for a in palette)==[tuple(a)for a in old['used_palette']]
    assert pafs==old['all_literal_PAFs']
    example=[tuple(F(x,2)for x in a)for a in old['example_x_plus_y_equals_z']]
    assert qa(example[0],example[1])==example[2]and all(a in palette for a in example)

    a=(F(1,2),)*4;b=(F(1,2),F(-1,2),F(-1,2),F(-1,2));three=[a,a,b];check_sequence(three)
    standard_five=list(zip(*[[F(x,2)for x in row]for row in[[-1,1,1,1,1],[-1,1,1,1,1],[1,-1,1,1,-1],[1,1,-1,-1,1]]]))
    check_sequence(standard_five)
    full=[]
    for other in[three,standard_five]:full.append(verify_real(flat_real(ctensor(source_complex(three),source_complex(other)))))
    record=json.loads(Path(saved).read_text());assert record['script_sha256']==module_hash
    assert [r['literal_int8_sha256']for r in full]==[r['literal_int8_sha256']for r in record['positive_full_matrices']]
    # Independent exact nine-block check of the lower-bound size-three input.
    counter=[[a if x==y else b for y in range(3)]for x in range(3)]
    for x,y in product(range(3),repeat=2):
        value=tuple(sum(qm(counter[x][z],qn(counter[y][z]))[c]for z in range(3))for c in range(4))
        assert value==((3,0,0,0)if x==y else(0,0,0,0))
    assert module_hash==sh(module)and doc_hash==sh(doc)
    return dict(schema='independent-quaternion-bridge-math-review-v1',approved=True,
        reviewed_source_sha256=module_hash,reviewed_theory_document_sha256=doc_hash,
        scope='Universal fixed position-independent symbol-pair rule with square d-by-d real sign blocks for every pair of P-valued quaternion Hadamard arrays of odd sizes>1. No restriction claimed on nonlocal or position-dependent rules.',
        independent_exact_controls=dict(chi_homomorphism_pairs=576,chi_adjoint_cases=24,gamma_half_unit_cases=16,local_sign_blocks=256,
            independent_coordinate_counting_DP=dict(assignments=65536,first_norm_survivors=first,second_norm_survivors=second,joint_survivors=0),
            literal_five_seven_PAFs=35,actual_used_palette_size=12,ordered_odd_relations=8,
            lower_bound_source_quaternion_Gram_blocks=9,positive_dense_matrices=full),
        normalization_review=dict(chi='Complex *-homomorphism, no norm scaling.',gamma='Multiply by complex scalar1+i: order2n and Gram2nI with fourth-root entries.',
            tensor='Two Gamma sources give BH(4nm,4).',realification='rho is norm-preserving; right frameI tensorF2 doubles Gram to8nmI and order to8nm.',
            block_order_note='The global tensor and entrywise Phi descriptions differ by a fixed tensor-coordinate shuffle, which preserves Gram and sign entries.'),
        universal_minimum_review=dict(minimum_d=8,necessary_small_d='n=m=3 forces4|d, so onlyd=4 remains below8.',
            dimension4_proof='The two forced normalized row norms have no common sign assignment; both the written squares/parity proof and the independent counting DP establish this.',
            upper_bound='Explicit fixed bilinear Phi succeeds for all ordered half-unit pairs and all quaternion Hadamard inputs.'),
        actual_product_review='The literal rotated published witnesses are perfect; raw product has all35 correct PAFs and an actual three-term palette relation, proving failure of real-linear dense-sign flattening at every dimension.',
        mathematical_blockers_found=[],novelty_claim=False,matrix_order_claim=False,Lean_check_claim=False,
        checker_sha256=sh(Path(__file__)),seconds=time.perf_counter()-started)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--module',type=Path,required=True);p.add_argument('--doc',type=Path,required=True);p.add_argument('--saved-control',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    result=run(args.module,args.doc,args.saved_control);args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(approved=result['approved'],source_sha256=result['reviewed_source_sha256'],norm_census_joint_survivors=result['independent_exact_controls']['independent_coordinate_counting_DP']['joint_survivors'],dense_orders=[r['order']for r in result['independent_exact_controls']['positive_dense_matrices']])))
