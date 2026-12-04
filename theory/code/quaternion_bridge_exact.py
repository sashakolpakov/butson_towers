"""Exact controls for the universal eight-dimensional quaternion pair rule.

This recovers classical H(4a),H(4b)->H(8ab) existence coverage; no new
Hadamard order, family, equivalence class or Lean proof is claimed.
"""
from pathlib import Path
from itertools import product
import argparse,hashlib,json,time

def conj(z):return(z[0],-z[1])
def mul(z,w):return(z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def add(z,w):return(z[0]+w[0],z[1]+w[1])
def mm(A,B):
    cols=list(zip(*B));return[[sum(a*b for a,b in zip(row,col))for col in cols]for row in A]
def transpose(A):return[list(x)for x in zip(*A)]
def identity(n,scale):return[[scale*int(i==j)for j in range(n)]for i in range(n)]
def hamilton(q,r):
    a,b,c,d=q;e,f,g,h=r
    return(a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def qconj(q):return(q[0],-q[1],-q[2],-q[3])
def gamma(s):
    # (1+i)*chi(q), where q=s/2 and s has four sign coordinates.
    a,b,c,d=s
    return[[((a-b)//2,(a+b)//2),((c-d)//2,(c+d)//2)],
           [((-c-d)//2,(-c+d)//2),((a+b)//2,(a-b)//2)]]
def complex_gram(A):
    B=[[conj(z)for z in row]for row in zip(*A)]
    return[[tuple(sum(mul(x,y)[k]for x,y in zip(row,col))for k in (0,1))for col in zip(*B)]for row in A]
def tensor(A,B):
    return[[mul(A[i][j],B[k][l])for j in range(len(A[0]))for l in range(len(B[0]))]for i in range(len(A))for k in range(len(B))]
def real_hadamard(A):
    out=[]
    for row in A:
        even=[];odd=[]
        for a,b in row:
            # rho(a+bi) [[1,1],[1,-1]].
            even.extend((a-b,a+b));odd.extend((a+b,b-a))
        out.extend((even,odd))
    return out
def phi(q,r):return real_hadamard(tensor(gamma(q),gamma(r)))
def verify_sign_gram(H):
    n=len(H);assert all(len(row)==n and set(row)<={-1,1}for row in H)
    words=[];digest=hashlib.sha256()
    for row in H:
        word=0
        for sign in row:word=(word<<1)|int(sign<0)
        for other in words:assert(word^other).bit_count()==n//2
        words.append(word);digest.update(bytes(x%256 for x in row))
    return dict(order=n,row_pairs_checked=n*(n-1)//2,literal_int8_sha256=digest.hexdigest())
def source(sequence):
    n=len(sequence)
    for t in range(n):
        corr=[sum(hamilton(sequence[j],qconj(sequence[(j+t)%n]))[k]for j in range(n))for k in range(4)]
        assert corr==([4*n,0,0,0]if t==0 else[0,0,0,0]),(t,corr)
    return [[gamma(sequence[(j-i)%n])[a][b]for j in range(n)for b in range(2)]for i in range(n)for a in range(2)]

def fixed_four_rule_row_census():
    """Independent finite check of the two necessary sign-row norm equations."""
    vectors=list(product((-1,1),repeat=4));first=second=joint=0
    for a,b,c,d in product(vectors,repeat=4):
        w=tuple(a[i]-b[i]-c[i]+d[i]for i in range(4))
        z=tuple(a[i]+2*b[i]-c[i]-2*d[i]for i in range(4))
        one=sum(x*x for x in w)==36;two=sum(x*x for x in z)==36
        first+=one;second+=two;joint+=one and two
    assert first>0 and second>0 and joint==0
    return dict(sign_row_quadruples_checked=2**16,first_norm36_survivors=first,
                second_norm36_survivors=second,joint_survivors=joint)

def source_three_counterexample():
    """The issue's two-value n=3 input is itself an exact quaternion source."""
    a=(1,1,1,1);b=(1,-1,-1,-1)
    A=[[a if i==j else b for j in range(3)]for i in range(3)]
    for i in range(3):
        for j in range(3):
            gram=[sum(hamilton(A[i][k],qconj(A[j][k]))[c]for k in range(3))for c in range(4)]
            assert gram==([12,0,0,0]if i==j else[0,0,0,0])
    eigenvalues=[tuple(a[k]+2*b[k]for k in range(4)),tuple(a[k]-b[k]for k in range(4))]
    assert all(sum(x*x for x in q)==12 for q in eigenvalues)
    return dict(source_size=3,coordinate_scale=2,diagonal=a,off_diagonal=b,
                all_nine_quaternion_Gram_blocks_checked=True,twice_quaternion_eigenvalues=eigenvalues)

def actual_five_seven_product():
    """Literal source palettes derived from the paper's length-5/7 witnesses."""
    a=[(-1,-1,1,-1),(1,1,1,1),(1,1,-1,-1),(1,1,-1,-1),(1,1,1,1)]
    b=[(1,1,1,-1),(1,1,-1,-1),(1,1,1,1),(-1,-1,-1,-1),(-1,-1,-1,-1),(1,1,1,1),(1,1,-1,-1)]
    source(a);source(b)
    rows=[tuple(x//2 for x in hamilton(q,r))for q in a for r in b]
    points=list(product(range(5),range(7)))
    pafs=[]
    for t,u in points:
        paf=[sum(hamilton(rows[7*i+j],qconj(rows[7*((i+t)%5)+(j+u)%7]))[k]
                 for i,j in points)for k in range(4)]
        assert paf==([140,0,0,0]if(t,u)==(0,0)else[0,0,0,0])
        pafs.append(dict(shift=[t,u],numerator=paf))
    palette=sorted(set(rows));lookup=set(palette)
    relations=[(x,y,tuple(x[k]+y[k]for k in range(4)))for x,y in product(palette,repeat=2)
               if tuple(x[k]+y[k]for k in range(4))in lookup]
    assert len(palette)==12 and len(relations)==8
    example=((-1,-1,-1,-1),(0,0,2,0),(-1,-1,1,-1));assert example in relations
    return dict(group_moduli=[5,7],input_coordinate_scale=2,half_integral_inputs=[a,b],
        literal_product_PAF_shifts_checked=35,PAF_coordinate_scale=4,identity_PAF=[140,0,0,0],all_literal_PAFs=pafs,
        used_palette_coordinate_scale=2,used_palette=palette,odd_three_term_relations=len(relations),
        example_x_plus_y_equals_z=example,scalar_linear_flattening_impossible_at_every_dimension=True)

def equal_product_different_images():
    """An exact collision witnesses that Phi remembers its two inputs."""
    palette=list(product((-1,1),repeat=4));seen={}
    for q,r in product(palette,repeat=2):
        raw=hamilton(q,r);image=phi(q,r)
        if raw in seen and seen[raw][2]!=image:
            oldq,oldr,_=seen[raw]
            return dict(first=[oldq,oldr],second=[q,r],raw_quaternion_product_coordinate_scale=4,
                        equal_raw_product=raw,images_are_distinct=True)
        seen[raw]=(q,r,image)
    raise AssertionError('Expected a collision of the raw product')

def run_checks():
    start=time.perf_counter();palette=list(product((-1,1),repeat=4));raw=set()
    for q in palette:
        assert complex_gram(gamma(q))==[[(2,0),(0,0)],[(0,0),(2,0)]]
        for r in palette:
            H=phi(q,r);assert mm(H,transpose(H))==identity(8,8)
            assert all(abs(x)==1 for row in H for x in row)
            twice=hamilton(q,r);assert all(x%2==0 for x in twice);raw.add(tuple(x//2 for x in twice))
    assert len(raw)==24
    q3=[(1,1,1,1),(1,1,1,1),(1,-1,-1,-1)]
    a=[-1,1,1,1,1];b=a;c=[1,-1,1,1,-1];d=[1,1,-1,-1,1]
    q5=list(zip(a,b,c,d));A=source(q3);B=source(q5)
    assert complex_gram(A)==[[((6,0)if i==j else(0,0))for j in range(6)]for i in range(6)]
    assert complex_gram(B)==[[((10,0)if i==j else(0,0))for j in range(10)]for i in range(10)]
    matrices=[verify_sign_gram(real_hadamard(tensor(A,A))),verify_sign_gram(real_hadamard(tensor(A,B)))]
    u=(-1,1,1,1);u_squared=tuple(x//2 for x in hamilton(u,u));assert tuple(2*int(k==0)+u[k]+u_squared[k]for k in range(4))==(0,0,0,0)
    report=dict(success=True,scope='Sharp minimum block dimension for a universal fixed entrywise half-unit composition, combining the previously stated negative result with a classical positive construction. No new-order, new-family or priority claim.',
        new_Hadamard_order_claimed=False,new_existence_family_claimed=False,Lean_kernel_check_claimed=False,
        palette_pairs_checked=256,all_fixed_blocks_sign_and_gram_8I=True,raw_product_distinct_Hurwitz_units=24,
        positive_source_lengths=[3,5],positive_full_matrices=matrices,
        universal_fixed_rule=dict(minimum_block_dimension=8,
            divisibility_argument='The n=m=3 inputs force a sign Hadamard matrix of order9d>2; hence4 divides d.',
            dimension4_counterexample=source_three_counterexample(),dimension4_independent_row_census=fixed_four_rule_row_census(),
            upper_bound='The explicit bilinear Phi has dimension8 for every ordered half-unit pair.'),
        actual_five_seven_palette_obstruction=actual_five_seven_product(),
        ordered_pair_dependence=equal_product_different_images(),
        odd_relation=dict(twice_u=u,twice_u_squared=u_squared,identity='1+u+u^2=0',consequence='No real-linear dense-sign map on the whole raw palette at any dimension.'),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.perf_counter()-start)
    return report

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args(argv)
    report=run_checks();args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(dict(success=report['success'],minimum_universal_fixed_block_dimension=8,
        dimension4_row_assignments_checked=report['universal_fixed_rule']['dimension4_independent_row_census']['sign_row_quadruples_checked'],
        dimension4_row_assignments_surviving=report['universal_fixed_rule']['dimension4_independent_row_census']['joint_survivors'],
        palette_pairs_checked=256,actual_product_PAF_shifts_checked=35,new_Hadamard_existence_claimed=False)))
if __name__=='__main__':main()
