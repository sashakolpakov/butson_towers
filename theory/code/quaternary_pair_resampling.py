"""Quarter-conflict certificates and incident-pair resampling for finite row pools."""

from fractions import Fraction
from itertools import combinations
from random import Random


def quarter_section(domains, risk, fixed=None):
    """Test up to three omissions. Each risk(domain, domain) is an exact probability."""
    available = tuple(j for j,domain in enumerate(domains) if domain)
    target = len(domains)-3
    if len(available) < target:
        return None
    risks = {}
    for i,j in combinations(available,2):
        risks[i,j] = risks[j,i] = risk(domains[i], domains[j])
    totals = {j:sum((risks[i,j] for i in available if i!=j),Fraction()) for j in available}
    optional = tuple(j for j in available if j!=fixed)
    for count in range(len(available)-target+1):
        for omit in combinations(optional,count):
            kept = tuple(j for j in available if j not in omit)
            costs = tuple(totals[j]-sum(risks[i,j] for i in omit) for j in kept)
            if all(cost <= Fraction(1,4) for cost in costs):
                return kept, tuple(domains[j] for j in kept), costs
    return None


def sample_conflict_free(domains, conflict, *, seed=None):
    """Redraw a bad pair from certified independent uniform domains until no pair conflicts."""
    rng = Random(seed)
    chosen = [rng.choice(domain) for domain in domains]
    k = len(chosen)
    bad = {(i,j) for i,j in combinations(range(k),2) if conflict(chosen[i],chosen[j])}
    redraws = 0
    while bad:
        ends = bad.pop()
        for i in ends:
            chosen[i] = rng.choice(domains[i])
        for i in ends:
            for j in range(k):
                if i==j:
                    continue
                edge = (min(i,j),max(i,j))
                if conflict(chosen[i],chosen[j]):
                    bad.add(edge)
                else:
                    bad.discard(edge)
        redraws += 1
    return tuple(chosen), redraws
