"""Read-only proof controls for the dated <=100000 positive-gate comparison."""
from pathlib import Path
import argparse,hashlib,json,math

def is_prime(n):
    return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))

def audit(repo,ceiling=100000):
    repo=Path(repo);ledger=repo/'certificates/scalar-lift/current-source-preflight-v3-20261128.json'
    data=json.loads(ledger.read_text());gaps=data['current_Explorer_source_listed_gaps']
    # The production seed construction includes every multiple of four <=10000
    # absent from its captured gap list. This is a dated sufficient baseline.
    prefix=ceiling//512;pair_bound=math.isqrt(ceiling//16)
    assert max(prefix,pair_bound)<=2500
    assert all(4*u not in gaps for u in range(1,max(prefix,pair_bound)+1))
    tuples=0;largest_pair=0
    maximum_product=ceiling//16
    for a in range(1,math.isqrt(math.isqrt(maximum_product))+2):
        if a**4>maximum_product:break
        for b in range(a,maximum_product+1):
            if a*b**3>maximum_product:break
            for c in range(b,math.isqrt(maximum_product//(a*b))+1):
                for d in range(c,maximum_product//(a*b*c)+1):
                    m=a*b*c*d;smallest_pair=a*b
                    assert smallest_pair**2<=m and smallest_pair<=pair_bound
                    assert 4*smallest_pair not in gaps
                    # Two old binary products on H(4ab),H(4c),H(4d).
                    first=8*smallest_pair*c;second=8*(first//4)*d
                    assert second==16*m
                    tuples+=1;largest_pair=max(largest_pair,smallest_pair)
    for m in range(1,prefix+1):
        assert 4*m not in gaps and 4*m*128==512*m
    candidates=data['unique_candidate_orders'];sixteens=[n for n in candidates if n%16==0]
    assert all(is_prime(n//16)for n in sixteens)
    return dict(schema='bounded-product-gate-redundancy-v1',all_checks_passed=True,ceiling=ceiling,
      scope='No gain from adding the four- and twelve-input rules to an Agaian/Kronecker-closed baseline that contains the indicated known prefix. This compares sufficient existence gates, not all actual Hadamard orders.',
      baseline_capture_sha256=hashlib.sha256(ledger.read_bytes()).hexdigest(),baseline_prefix_confirmed_through_order=4*max(prefix,pair_bound),
      four_input_argument='For16*a*b*c*d<=ceiling, sort a<=b<=c<=d. Then ab<=floor(sqrt(ceiling/16)), whose H(4ab) is already known. Apply binary product to H(4ab),H(4c), then H(4d), obtaining the same order16abcd.',
      four_input_sorted_factor_tuples_checked=tuples,largest_smallest_pair_seen=largest_pair,
      twelve_input_argument='Every order512*m<=ceiling has m<=floor(ceiling/512). The known H(4m) tensor H128 gives the same order. Strong induction handles nested product trees.',
      twelve_input_multiplier_controls=prefix,
      newly_supplied_orders_within_ceiling=0,
      current_source_candidate_count=len(candidates),current_source_candidate_multiples16=sixteens,
      their_prime_odd_parameters=[n//16 for n in sixteens],current_source_candidates_divisible512=[n for n in candidates if n%512==0],
      dated_source_gap_count=len(gaps),dated_source_gaps_divisible16=[n for n in gaps if n%16==0],
      new_global_priority_claimed=False)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--repo',type=Path,default=Path.cwd());p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=audit(a.repo);a.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k]for k in['all_checks_passed','ceiling','newly_supplied_orders_within_ceiling','four_input_sorted_factor_tuples_checked']}))
