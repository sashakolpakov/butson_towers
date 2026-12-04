"""Exact arithmetic replay of projective extensions at power-of-two moduli.

The covering certificates give symbolic matrix recipes. The small incidence
replay separately constructs the signs and checks all row and column pairs.
"""
import argparse
from functools import lru_cache
from heapq import heapify, heappop, heappush
from itertools import product
import json
from math import gcd, isqrt

from .signed_gram_threshold import transpose


@lru_cache(maxsize=32768)
def is_prime(n):
    """Exact trial division for the small prime labels used in this replay."""
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % t for t in range(3, isqrt(n) + 1, 2))


@lru_cache(maxsize=32768)
def prime_power(n):
    if n < 2:
        return False
    if is_prime(n):
        return True
    for p in range(2, isqrt(n)+1):
        if n % p == 0:
            while n % p == 0:
                n //= p
            return n == 1
    return False


def projective_parameters(r, d):
    if not is_prime(r) or r == 2 or d < 2:
        raise ValueError("use an odd prime field and dimension at least two")
    k = r**d
    v = (r * k - 1) // (r - 1)
    difference = r**(d - 1)
    return v, k, k - difference


def compatible(n, modulus, v, k, lam):
    return ((v - 1) % modulus == 0 and
            (2*k - v - 1) % modulus == 0 and
            (4*(k-lam) - n) % modulus == 0)


def first_paley_order(residue, step):
    if step % 4 or residue % 4 or gcd(residue-1, step) != 1:
        raise ValueError("the requested Paley progression must be reduced")
    q = (residue - 1) % step
    while not is_prime(q):
        q += step
    return q + 1


def residue_cover(modulus, odd_index):
    """A complete eventual cover of n = 4*odd_index modulo modulus."""
    if modulus < 8 or modulus & (modulus - 1):
        raise ValueError("modulus must be a power of two at least eight")
    M = modulus // 4
    if not (0 < odd_index < M and odd_index % 2):
        raise ValueError("odd_index must be a positive odd residue below modulus/4")
    residue = 4 * odd_index
    r = pow(odd_index, -1, M)
    common = 0
    primes, strides = [], []
    # The proof gives a finite set with a power-of-two gcd. Scanning these
    # primes in order needs neither factorization nor a numerical cutoff.
    while common == 0 or common & (common - 1):
        if is_prime(r):
            v, k, lam = projective_parameters(r, modulus)
            if not compatible(residue, modulus, v, k, lam):
                raise ArithmeticError("incompatible projective extension")
            candidate = gcd(common, v - 1)
            if candidate != common:
                primes.append(r)
                strides.append(v - 1)
                common = candidate
        r += M

    # One exact seed per relevant class modulo the actual stride gcd.
    seeds = [first_paley_order(a, common) for a in range(residue, common, modulus)]
    if common % modulus or not seeds:
        raise ArithmeticError("strides do not preserve the seed class")
    # Modulo the smallest reduced coin a, a shortest path to each residue
    # has at most a-1 edges, each of cost at most the largest coin.
    coins = [s // common for s in strides]
    threshold = max(seeds) + common * (min(coins) - 1) * max(coins)
    return dict(index=odd_index, dimension=modulus, primes=primes, strides=strides,
                gcd=common, paley_seed_orders=seeds, threshold=threshold)


def catalogue(modulus):
    classes = [residue_cover(modulus, j) for j in range(1, modulus//4, 2)]
    odd_threshold = max(c["threshold"] for c in classes)
    # With fewer than log2(modulus)-2 doublings from order 4 times an odd
    # integer, the loss is at most modulus/8. Higher valuations use a Sylvester tensor.
    return dict(modulus=modulus, odd_index_classes=classes,
                all_orders_threshold=(modulus//8)*odd_threshold)


def symmetric_paley(q):
    """Normalized symmetric Paley I obtained by inverting the column labels."""
    if not is_prime(q) or q % 4 != 3 or q+1 > 512:
        raise ValueError("literal Paley replay requires a prime 3 mod 4 and order at most 512")
    squares = {i*i % q for i in range(1, q)}
    rows = [(1 << (q+1)) - 1]
    for x in range(q):
        # A zero character argument receives the negative diagonal of the
        # original Paley core. After y -> -y it lies at x+y = 0.
        rows.append(1 | sum(1 << (y+1) for y in range(q) if (-x-y) % q in squares))
    return tuple(rows)


def high_divisibility(n, modulus):
    """Literal Sylvester tensor (J_u-2I_u), with u the odd part of n."""
    if modulus < 4 or modulus & (modulus-1) or n < 4 or n % modulus or n > 512:
        raise ValueError("require a power of two dividing a literal order at most 512")
    dyadic = n & -n
    u = n//dyadic
    rows = []
    for a in range(dyadic):
        for i in range(u):
            row = 0
            for b in range(dyadic):
                negative_sylvester = (a & b).bit_count() % 2
                for j in range(u):
                    if negative_sylvester == (i == j):
                        row |= 1 << (b*u+j)
            rows.append(row)
    # Eigenvalues of J-2I are u-2 once, and -2 with multiplicity u-1.
    odd_determinant = (u-2)*(-2)**(u-1)
    report = gram_report(rows, modulus)
    return tuple(rows), dict(report, odd_factor=u, odd_factor_determinant=odd_determinant)


def normalized(rows):
    n = len(rows)
    full = (1 << n) - 1
    column_flips = full ^ rows[0]
    rows = [row ^ column_flips for row in rows]
    return tuple(row if row & 1 else row ^ full for row in rows)


def gram_report(rows, modulus):
    n = len(rows)
    if n == 0 or any(type(x) is not int or x < 0 or x.bit_length() > n for x in rows):
        raise ValueError("invalid packed square sign matrix")
    peaks = []
    for lines in (rows, transpose(rows)):
        peak = 0
        for i, left in enumerate(lines):
            for right in lines[:i]:
                dot = n - 2*(left ^ right).bit_count()
                if dot % modulus:
                    raise ValueError("a modular Gram entry failed")
                peak = max(peak, abs(dot))
        peaks.append(peak)
    # If the modulus contains a higher power of two than n, the Gram
    # divided by 2^v2(n) is an integral matrix congruent to I modulo 2.
    dyadic = n & -n
    odd_scaled_gram = modulus % (2*dyadic) == 0
    return dict(order=n, row_column_pairs=n*(n-1), row_peak=peaks[0], column_peak=peaks[1],
                symmetric=tuple(rows) == transpose(rows), odd_scaled_gram_certified_by_modulus=odd_scaled_gram)


def dense_extension(source, modulus, r, d):
    """Build all signs of the displayed extension using normalized projective points."""
    n = len(source)
    v, k, lam = projective_parameters(r, d)
    if n+v-1 > 512:
        raise ValueError("literal replay is limited to order 512")
    if not compatible(n, modulus, v, k, lam):
        raise ValueError("parameters do not satisfy the extension congruences")
    gram_report(source, modulus)
    core = [row >> 1 for row in normalized(source)[1:]]
    points = [(0,)*j + (1,) + tail for j in range(d+1)
              for tail in product(range(r), repeat=d-j)]
    if len(points) != v:
        raise ArithmeticError("projective point count failed")
    design = []
    for x in points:
        row = sum(1 << j for j, y in enumerate(points)
                  if sum(a*b for a, b in zip(x, y)) % r)
        if row.bit_count() != k or any((row & prev).bit_count() != lam for prev in design):
            raise ArithmeticError("literal design parameters failed")
        design.append(row)
    left = (1 << (n-1)) - 1
    right = ((1 << v) - 1) << (n-1)
    output = tuple(x | right for x in core) + tuple(left | (x << (n-1)) for x in design)
    report = gram_report(output, modulus)
    bottom_dot = len(output) - 2*(output[-1] ^ output[-2]).bit_count()
    if bottom_dot != len(output) - 4*(k-lam):
        raise ArithmeticError("ordinary dot product of two projective rows failed")
    return output, dict(report, projective_size=v, projective_weight=k,
                        projective_intersection=lam, projective_row_dot=bottom_dot)


def small_replay():
    source = symmetric_paley(3)
    records = []
    for _ in range(2):
        source, report = dense_extension(source, 8, 7, 2)
        records.append(report)
    return records


def symmetric_paley_ii(p):
    """Literal prime-field Paley II from its symmetric conference matrix."""
    if not is_prime(p) or p % 4 != 1 or 2*(p+1) > 1024:
        raise ValueError("use a prime 1 mod 4 at literal order at most 1024")
    squares = {x*x % p for x in range(1,p)}
    h = p+1
    rows = []
    for i in range(2*h):
        block_i, x = divmod(i, h)
        row = 0
        for j in range(2*h):
            block_j, y = divmod(j, h)
            if x == y:
                c = 0
            elif x == 0 or y == 0:
                c = 1
            else:
                c = 1 if (y-x) % p in squares else -1
            value = c + ((1 if block_i == block_j else -1) if x == y else 0)
            if block_i == block_j == 1:
                value = -value
            if value == 1:
                row |= 1 << j
        rows.append(row)
    return normalized(rows)


def tournament_counts(q, w):
    if q % 4 != 3 or not is_prime(q) or w % 4 != 3:
        raise ValueError("use a prime 3 mod 4 outside and an inner size 3 mod 4")
    v = q*w
    k = (v+1)//2
    return v, k, k-(w+1)//4, k-w*(q+1)//4


def dense_tournament(source, modulus, q, w, inner_source=None):
    """Use the lexicographic tournament with loops, with columns inverted for symmetry."""
    n = len(source)
    v, k, same, different = tournament_counts(q, w)
    if n+v-1 > 512:
        raise ValueError("literal replay is limited to order 512")
    if not all(compatible(n, modulus, v, k, lam) for lam in (same, different)):
        raise ValueError("parameters do not satisfy both intersection congruences")
    gram_report(source, modulus)
    core = [row >> 1 for row in normalized(source)[1:]]
    sq = {i*i % q for i in range(1, q)}
    if inner_source is None:
        inner_source = symmetric_paley(w) if is_prime(w) else symmetric_paley_ii((w-1)//2)
    if len(inner_source) != w+1 or not gram_report(inner_source, modulus)["symmetric"]:
        raise ValueError("inner source must be a symmetric modular matrix of order w+1")
    inner_core = [row >> 1 for row in normalized(inner_source)[1:]]
    points = list(product(range(q), range(w)))
    design = []
    for i, (x, y) in enumerate(points):
        row = 0
        for j, (a, b) in enumerate(points):
            outer = (-a-x) % q
            if outer in sq or (not outer and not (inner_core[y] >> b & 1)):
                row |= 1 << j
        if 2*(row.bit_count()-k) % modulus:
            raise ArithmeticError("tournament row weight congruence failed")
        for j, old in enumerate(design):
            lam = same if points[j][0] == x else different
            if (4*((old & row).bit_count()-lam)) % modulus:
                raise ArithmeticError("literal tournament intersection congruence failed")
        design.append(row)
    left, right = (1 << (n-1)) - 1, ((1 << v) - 1) << (n-1)
    output = tuple(x | right for x in core) + tuple(left | (x << (n-1)) for x in design)
    report = gram_report(output, modulus)
    return output, dict(report, order_before=n, q=q, w=w, points=v,
                        same_group_dot=len(output)-2*(output[-1]^output[-2]).bit_count(),
                        distinct_group_dot=len(output)-2*(output[-1]^output[-w-1]).bit_count())


def progression(residue, modulus, accept=is_prime):
    n = residue % modulus
    while True:
        if accept(n):
            yield n
        n += modulus


def _shortest_indices(distances, coins):
    a = coins[0]
    heap = [(value, j) for j, value in enumerate(distances) if value is not None]
    heapify(heap)
    while heap:
        distance, j = heappop(heap)
        if distance != distances[j]:
            continue
        for coin in coins[1:]:
            target = (j+coin) % a
            cost = distance+coin
            if distances[target] is None or cost < distances[target]:
                distances[target] = cost
                heappush(heap, (cost, target))
    if any(x is None for x in distances):
        raise ArithmeticError("a tournament order residue was missed")


def tournament_residue_cover(modulus, odd_index):
    """Certify the eventual cover and compute a finite cutoff via shortest paths."""
    if modulus < 8 or modulus & (modulus-1) or not (0 < odd_index < modulus//4 and odd_index % 2):
        raise ValueError("use a dyadic modulus at least eight and an odd residue below modulus/4")
    residue = 4*odd_index
    # The inner block only needs row sum (w+1)/2 and pair intersection
    # (w+1)/4. The negative entries of any symmetric normalized H(w+1)
    # core give exactly such a symmetric incidence matrix. Paley I or II
    # supplies it at the inner labels accepted here.
    def inner_label(w):
        return prime_power(w) or (w % 8 == 3 and prime_power((w-1)//2))

    inner = progression(residue-1, modulus, inner_label)
    outer = progression(pow(residue-1, -1, modulus), modulus, prime_power)
    w0 = next(inner)
    q_values = []
    common = 0
    # A prime from each of the two CRT classes in the proof is sufficient.
    # In practice a few smaller prime labels usually give the same gcd.
    while common != modulus:
        q = next(outer)
        q_values.append(q)
        common = gcd(common, q*w0-1)
    # Optional small labels improve the numerical threshold without changing
    # the existence proof. Keep this finite comparison reproducible.
    q_values.extend(next(outer) for _ in range(5))
    w_values = [w0] + [next(inner) for _ in range(5)]
    pairs = [(q, w) for q in q_values for w in w_values]
    coins = sorted({(q*w-1)//modulus for q, w in pairs})
    if gcd(*coins) != 1:
        raise ArithmeticError("tournament strides do not span the entire class")
    a = coins[0]
    # Find a symmetric Paley-I/II seed for each reachable residue modulo the
    # shortest stride. Prime labels suffice to start the calculation.
    distances = [None]*a
    seeds = []
    for j in range(a):
        n = residue+modulus*j
        step = modulus*a
        periods = []
        if gcd(n-1, step) == 1:
            prime = next(progression(n-1, step))
            periods.append(prime+1)
        if gcd(n//2-1, step//2) == 1:
            prime = next(progression(n//2-1, step//2))
            periods.append(2*(prime+1))
        if periods:
            start = min(periods)
            distances[j] = (start-residue)//modulus
            seeds.append(start)

    _shortest_indices(distances, coins)
    upper = max(distances)*modulus+residue
    # Extend the finite scan through a proved bound. A seed or stride above
    # this bound cannot shorten the path to any of the current minima.
    seeds = set(seeds)
    for t in range(max(distances)+1):
        n = residue+modulus*t
        if inner_label(n-1):
            seeds.add(n)
            j = t % a
            distances[j] = min(t, distances[j])
    pairs = set(pairs)
    q_min = q_values[0]
    for w in range(residue-1, (upper+1)//q_min+1, modulus):
        if inner_label(w):
            for q in range(pow(residue-1,-1,modulus), (upper+1)//w+1, modulus):
                if prime_power(q):
                    pairs.add((q,w))
    pairs = sorted(pairs)
    coins = sorted({(q*w-1)//modulus for q,w in pairs})
    _shortest_indices(distances, coins)
    seeds = sorted(seeds)
    last_missing_index = max(distances)-a
    last_missing = (residue+modulus*last_missing_index) if last_missing_index >= 0 else 0
    return dict(index=odd_index, modulus=modulus, pairs=pairs, minimum_coin=a, seeds=seeds,
                least_indices=distances, last_uncovered=last_missing)


def tournament_catalogue(modulus):
    if modulus < 8 or modulus & (modulus-1):
        raise ValueError("modulus must be a power of two at least eight")
    # A Sylvester doubling multiplies the modulus by two as well as the order.
    levels = {}
    for exponent in range(3, modulus.bit_length()):
        reduced = 1 << exponent
        levels[reduced] = [tournament_residue_cover(reduced, i) for i in range(1, reduced//4, 2)]
    last = max((modulus//k)*c["last_uncovered"] for k, classes in levels.items() for c in classes)
    uncovered = sum(i//c["minimum_coin"] for classes in levels.values()
                    for c in classes for i in c["least_indices"])
    return dict(modulus=modulus, levels=levels, all_orders_above=last,
                orders_outside_recipe=uncovered)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modulus", type=int, default=128, choices=(8, 16, 32, 64, 128))
    parser.add_argument("--family", choices=("tournament", "projective"), default="tournament")
    parser.add_argument("--full", action="store_true", help="include integer strides and thresholds")
    args = parser.parse_args()
    if args.family == "tournament":
        data = tournament_catalogue(args.modulus)
        if not args.full:
            data = dict(modulus=args.modulus, all_orders_above=data["all_orders_above"],
                        orders_outside_recipe=data["orders_outside_recipe"], odd_index_classes=len(data["levels"][args.modulus]))
        _, literal = dense_tournament(symmetric_paley(11), 16, 3, 11)
        _, divisible = high_divisibility(3*args.modulus, args.modulus)
        print(json.dumps(dict(symbolic_cover=data, literal_mod16=literal,
                              literal_divisible_order=divisible), indent=2))
        return
    data = catalogue(args.modulus)
    if not args.full:
        classes = data["odd_index_classes"]
        data = dict(modulus=args.modulus, odd_index_classes=len(classes),
                    largest_projective_prime=max(max(c["primes"]) for c in classes),
                    stride_gcds=sorted({c["gcd"] for c in classes}),
                    all_orders_threshold_digits=len(str(data["all_orders_threshold"])))
    _, divisible = high_divisibility(3*args.modulus, args.modulus)
    print(json.dumps(dict(symbolic_cover=data, literal_mod8=small_replay(),
                          literal_divisible_order=divisible), indent=2))


if __name__ == "__main__":
    main()
