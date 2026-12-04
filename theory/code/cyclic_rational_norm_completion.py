"""Exact finite controls for completing two binary cyclic words over Q."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from random import Random

from .cyclic_support_parity import support_fiber
from .paired_yang_product import audit_product
from .symmetric_hadamard_orders import golay_pair


WALSH = ((1, 1, 1, 1), (1, -1, 1, -1),
         (1, 1, -1, -1), (1, -1, -1, 1))


def walsh(values):
    return tuple(sum(a * b for a, b in zip(row, values, strict=True))
                 for row in WALSH)


def periodic_gram(words):
    m = len(words[0])
    return tuple(sum(x * word[(j + shift) % m] for word in words
                     for j, x in enumerate(word)) for shift in range(m))


def positive_nonreal_slack(sigma, tau):
    """Certify positive spectral residual at every nonreal m-th root exactly."""
    m = len(sigma)
    gram = periodic_gram((sigma, tau))
    # Positive shifts at ±1 are harmless; the prescribed sums certify
    # nonnegative residual there. All other Fourier eigenvalues are unchanged.
    matrix = [[4*m*int(i == j) - gram[(i-j) % m] + 1
               + ((-1)**((i+j) % 2) if m % 2 == 0 else 0)
               for j in range(m)] for i in range(m)]
    previous = 1
    for k in range(m):
        pivot = matrix[k][k]
        if pivot <= 0:
            return False
        # The successive Bareiss pivots are the leading principal minors.
        for i in range(k+1, m):
            for j in range(i, m):
                v = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                value, remainder = divmod(v, previous)
                if remainder:
                    raise ArithmeticError("nonexact Bareiss division")
                matrix[i][j] = matrix[j][i] = value
        previous = pivot
    return True


def _adjust(word, sites, target, rng):
    delta = target - sum(word[i] for i in sites)
    direction = 1 if delta < 0 else -1
    pool = [i for i in sites if word[i] == direction]
    if delta % 2 or len(pool) < abs(delta)//2:
        raise ValueError("unattainable sign sum")
    for i in rng.sample(pool, abs(delta)//2):
        word[i] *= -1


def spectral_control(z, length, seed):
    """Try Golay-prefix adjustments; certify the actual successful words."""
    m = sum(x*x for x in z)
    if not 0 < length <= m:
        raise ValueError("the Golay block must fit in the cycle")
    g = walsh(z)
    other = list(z)
    if m % 4 == 2:
        odd = next(i for i, x in enumerate(z) if x % 2)
        other[odd] *= -1
    gp = walsh(other)
    tail = tuple((-1)**((j & (j >> 1)).bit_count() % 2)
                 for j in range(m-length))
    heads = tuple(head + tail for head in golay_pair(length))
    rng = Random(seed)
    for trial in range(1, 41):
        words = [list(word) for word in heads]
        for i, word in enumerate(words):
            if m % 2:
                _adjust(word, range(m), g[i], rng)
            else:
                _adjust(word, range(0, m, 2), (g[i]+gp[i])//2, rng)
                _adjust(word, range(1, m, 2), (g[i]-gp[i])//2, rng)
        assert [sum(w) for w in words] == list(g[:2])
        if m % 2 == 0:
            assert [sum(w[::2])-sum(w[1::2]) for w in words] == list(gp[:2])
        if not positive_nonreal_slack(*words):
            continue
        if m % 2:
            mask = sum(1 << j for j, (x, y) in enumerate(zip(*words)) if x != y)
            fiber = support_fiber(m, mask)
            if fiber is None:
                continue
            assert len(fiber.basis) == (m+1)//2
        return trial
    raise ArithmeticError("finite trial budget exhausted")


def rounding_control(words):
    """Perturb the two residual words rationally, preserving all real characters."""
    m = len(words[0])
    expected = (4*m,) + (0,)*(m-1)
    assert periodic_gram(words) == expected
    if any(a*b*c*d != 1 for a, b, c, d in zip(*words)):
        raise ValueError("the signed-axis control needs positive-column products")
    t = Fraction(1, 1000*m)
    cosine, sine = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    def split(word):
        sums = [Fraction(sum(word), m)] * m
        if not m % 2:
            alt = Fraction(sum(word[::2])-sum(word[1::2]), m)
            sums = [x + (alt if j % 2 == 0 else -alt) for j, x in enumerate(sums)]
        return sums, [a-b for a, b in zip(word, sums)]
    c0, c = split(words[2])
    d0, d = split(words[3])
    rational = (*words[:2],
                tuple(c0[j]+cosine*c[j]+sine*d[j] for j in range(m)),
                tuple(d0[j]-sine*c[j]+cosine*d[j] for j in range(m)))
    assert rational != words and periodic_gram(rational) == expected
    assert tuple(map(sum, rational)) == tuple(map(sum, words))
    p = sum(max(0, abs(x)-1) for w in rational[2:] for x in w)
    n = sum(max(0, -site[0]*x/4) for site in zip(*rational) for x in walsh(site))
    assert 0 < p <= Fraction(2, 5) and 0 < n <= Fraction(1, 16)
    signs = tuple(tuple(1 if x >= 0 else -1 for x in word) for word in rational)
    assert signs == words
    for site, target in zip(zip(*rational), zip(*words), strict=True):
        f = walsh(site)
        idx = max(range(4), key=lambda i: site[0]*f[i])
        assert tuple(site[0]*row[idx] for row in WALSH) == target
    if m % 2:
        audit_product((m,), signs)
    return p, n


def _distance_profile(word):
    m = len(word)
    return tuple(sum((x-word[(j+s) % m])**2 for j, x in enumerate(word))//2
                 for s in range(1, (m+1)//2))


def _arrangements(levels):
    """Permute a multiset without repeated permutations; keep a minimum at 0."""
    values = sorted(set(levels))
    word = [0]*len(levels)
    def fill(i, free):
        if i == 0:
            yield tuple(word)
            return
        value = values[i]
        for positions in combinations(free, levels.count(value)):
            for j in positions:
                word[j] = value
            yield from fill(i-1, tuple(j for j in free if j not in positions))
            for j in positions:
                word[j] = 0
    yield from fill(len(values)-1, tuple(range(1, len(word))))


def eleven_obstruction():
    """The fixed projected obstruction at all lengths 11^(2k+1)."""
    p = 11
    heads = tuple(tuple(map(int, s)) for s in ("00010010011", "00001001001"))
    signs = tuple(tuple(1-2*x for x in head) for head in heads)
    assert tuple(map(sum, signs)) == (3, 5)
    assert positive_nonreal_slack(*signs)
    target = tuple(p-x-y for x, y in zip(*map(_distance_profile, heads)))
    assert target == (5, 4, 8, 6, 6)
    required = 2*sum(target)
    levels = {}
    for a in combinations_with_replacement(range(4), p):
        variance = p*sum(x*x for x in a) - sum(a)**2
        if a[0] == 0 and variance <= required:
            levels.setdefault(variance, []).append(a)
    pairs = [(v, required-v) for v in sorted(levels)
             if v <= required-v and required-v in levels]
    assert pairs == [(18, 40), (28, 30)]
    for left, right in pairs:
        profiles = [{_distance_profile(w) for a in levels[v] for w in _arrangements(a)}
                    for v in (left, right)]
        sizes = tuple(map(len, profiles))
        assert sizes == ((5, 56) if left == 18 else (20, 26))
        counts = [sum(any(all(u[j]+v[j] == target[j] for j in range(r))
                          for v in profiles[1]) for u in profiles[0])
                  for r in (1, 2, 3)]
        assert counts == ([5, 2, 0] if left == 18 else [20, 6, 0])
    return pairs


def replay():
    for z, length in (((5, 2, 2, 0), 32), ((5, 3, 0, 0), 32),
                      ((6, 1, 0, 0), 32), ((6, 2, 0, 0), 40)):
        trial = spectral_control(z, length, seed=73)
        print("spectral slack", sum(x*x for x in z), "trial", trial)
    # Explicit inverse CRT at 1, zeta_3: the last two values at zeta_3
    # are 2 and 0, and their sums are 1 and -3.
    a = (1, 1, -1)
    crt = (a, a, (Fraction(5, 3), Fraction(-1, 3), Fraction(-1, 3)), (-1,)*3)
    assert periodic_gram(crt) == (12, 0, 0)
    assert tuple(map(sum, crt)) == (1, 1, 1, -3)
    print("C3 inverse CRT, exact Gram and four sums verified")
    golay = golay_pair(8)
    labels = (1, 2, 3, 1, 4, 3, 3, -4, -1, 4, -1)
    t11 = tuple(tuple((1 if a > 0 else -1)*row[abs(a)-1] for a in labels)
                for row in WALSH)
    for words in (golay + golay, t11):
        p, n = rounding_control(words)
        print("rounded", 4*len(words[0]), "total excess", p, "negative mass", n)
    print("C11 compressed lattice, incompatible variance pairs", eleven_obstruction())


if __name__ == "__main__":
    replay()
