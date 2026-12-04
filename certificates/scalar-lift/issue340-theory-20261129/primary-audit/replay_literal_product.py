"""Exact controls for the paper's length-five/seven sequences and raw product.

Every quaternion is stored with coordinates multiplied by two. This checks
finite source identities and a scalar-linearity obstruction; it constructs no
new real Hadamard order and does not replay the cited length-35 nonexistence.
"""
from itertools import product
from pathlib import Path
import argparse,json

def multiply(a,b):
    x,y,z,w=a;r,s,t,u=b
    numerators=(x*r-y*s-z*t-w*u,x*s+y*r+z*u-w*t,
                x*t-y*u+z*r+w*s,x*u+y*t-z*s+w*r)
    assert all(v%2==0 for v in numerators)
    return tuple(v//2 for v in numerators)

def conjugate(a):return a[0],-a[1],-a[2],-a[3]

def correlations(sequence,moduli):
    points=list(product(*(range(n)for n in moduli)))
    index={g:i for i,g in enumerate(points)};answer=[]
    for shift in points:
        value=[0]*4
        for g,a in zip(points,sequence):
            h=tuple((x+t)%n for x,t,n in zip(g,shift,moduli))
            for j,c in enumerate(multiply(a,conjugate(sequence[index[h]]))):value[j]+=c
        answer.append(value)
    return answer

def replay():
    q=(1,1,1,1);one=(2,0,0,0);i=(0,2,0,0);j=(0,0,2,0);k=(0,0,0,2)
    alphabet={'+':one,'-':(-2,0,0,0),'q':q,'i':i,'j':j,'k':k,
              'x':multiply(q,i),'y':multiply(q,j),'z':multiply(q,k)}
    alphabet.update({c.upper():tuple(-v for v in a)for c,a in list(alphabet.items())if c.isalpha()})
    words=['x+JJ+','YJ+--+J'];sources=[[alphabet[c]for c in word]for word in words]
    for source in sources:
        n=len(source);assert correlations(source,[n])==[[2*n,0,0,0]]+[[0,0,0,0]]*(n-1)
    rotated=[[multiply(q,a)for a in source]for source in sources]
    assert all(all(abs(v)==1 for v in a)for source in rotated for a in source)
    raw=[multiply(a,b)for a in rotated[0]for b in rotated[1]]
    assert correlations(raw,[5,7])==[[70,0,0,0]]+[[0,0,0,0]]*34
    palette=sorted(set(raw));relations=[]
    for a,b,c in product(palette,repeat=3):
        if tuple(x+y for x,y in zip(a,b))==c:relations.append([a,b,c])
    assert len(palette)==12 and len(relations)==8
    assert [(-1,-1,-1,-1),(0,0,2,0),(-1,-1,1,-1)]in relations
    return dict(success=True,coordinate_scale=2,source_words=words,source_lengths=[5,7],
        source_and_product_PAFs_verified=True,product_group=[5,7],used_palette_size=12,
        sparse_palette_symbols=sum(sum(v!=0 for v in a)==1 for a in palette),
        half_integral_palette_symbols=sum(all(abs(v)==1 for v in a)for a in palette),
        odd_three_term_relations=len(relations),example_relation_scaled_by_two=relations[0],
        consequence='No fixed real-linear map of this actual product palette to sign blocks in any dimension.',
        scope='Finite exact controls and scalar-linearity obstruction only; no new Hadamard matrix, no unrestricted nonexistence, no replay of length35 nonexistence.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path)
    args=parser.parse_args();result=replay();text=json.dumps(result,indent=2)+'\n'
    if args.output:args.output.write_text(text)
    print(text,end='')
