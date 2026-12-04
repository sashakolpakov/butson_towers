"""Independent factor-energy exclusion of the fixed QR7 x QR17 source chart.

All six Q fibers are independent. This does not exclude H2876 generally.
"""
import argparse,hashlib,json
from pathlib import Path
from itertools import product
from collections import defaultdict

def run(path):
    cat=json.loads(path.read_text());profiles=cat['profiles']
    assert cat['quotient_order']==6 and cat['fibre_size']==119 and len(profiles)==4
    wp,wr=(1,3,3),(1,8,8);weights=[a*b for a in wp for b in wr]
    choices=defaultdict(list)
    for values in product((-1,1),repeat=9):
        c=sum(w*v for w,v in zip(weights,values))
        Ep=sum(wr[j]*sum(wp[i]*values[3*i+j]for i in range(3))**2 for j in range(3))
        Er=sum(wp[i]*sum(wr[j]*values[3*i+j]for j in range(3))**2 for i in range(3))
        choices[c].append((Ep,Er))
    records=[]
    for number,profile in enumerate(profiles):
        factors=[]
        for index,factor in enumerate((7,17)):
            target=24*119-20*(factor-1);reachable={0}
            slots=[{energy[index]for energy in choices[c]}for row in profile['rows']for c in row]
            for options in slots:reachable={x+y for x in reachable for y in options if x+y<=target}
            factors.append(dict(compressed_factor=factor,energy_target=target,
                all_six_Q_fibers_independent=True,reachable=target in reachable,
                reachable_energies_not_exceeding_target=sorted(reachable)))
        assert any(not factor['reachable']for factor in factors)
        records.append(dict(profile=number,factors=factors))
    return dict(success=True,scope='Entire fixed QR7 x QR17 invariant four-row source chart, all Q fibers free; no global H2876 nonexistence claim.',
        fixed_N_action_excluded=True,catalogue_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--catalogue',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=run(a.catalogue);a.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k]for k in('success','fixed_N_action_excluded','scope')}))
