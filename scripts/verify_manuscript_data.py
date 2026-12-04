#!/usr/bin/env python3
"""Exact finite checks for the literal inputs printed in the manuscript.

Uses the Python standard library only. Independent of repository recipes,
NumPy, saved expanded sequences and previously generated certificates.
"""
import json

# BEGIN_T_INPUT
T = {
    631: (458, 21, [
        (0, 1), (1, 1), (2, -3), (3, 3), (4, 3), (5, 1),
        (6, -4), (7, 1), (8, -4), (9, 2), (10, -2), (12, 1),
        (13, -1), (14, 2), (17, 4), (18, -1), (20, 3), (23, 2),
        (24, 1), (25, -1), (26, -1), (27, 3), (28, -2), (35, 3),
        (36, -4), (46, -2), (50, -2), (52, -3), (56, 4), (70, 2),
        (140, -4),
    ]),
    127: (22, 9, [
        (0, 1), (1, 1), (2, 3), (3, 1), (4, -1), (5, 4),
        (8, 2), (10, -2), (11, 4), (13, -1), (16, 1), (20, -2),
        (23, -3), (33, 3), (39, -2),
    ]),
}
# END_T_INPUT

# BEGIN_W_INPUT
W = {
    3: ('+++', '+--', '+--', '+--'),
    7: ('+--++--', '+-+--+-', '++----+', '+------'),
    9: ('+---++---', '+--+--+--', '+-+----+-', '++------+'),
    13: ('++++-+--+-+++', '+---+-++-+---', '++---+--+---+', '++---+--+---+'),
    17: ('+---+++----+++---', '++-+---+--+---+-+', '+--+-++++++++-+--', '+-++-+++--+++-++-'),
    23: ('++---+---+-++-+---+---+', '+-++-++--++++++--++-++-', '+++---++-+-++-+-++---++', '+++-+++-+------+-+++-++'),
    29: ('+++---++--+-+----+-+--++---++', '+-+---++--+-++++++-+--++---+-', '++++-++-+---++++++---+-++-+++', '++--+--+-+++-++++-+++-+--+--+'),
    31: ('++++++-+--+---++++---+--+-+++++', '+--++---+-+-++----++-+-+---++--', '+--++---+-+-++----++-+-+---++--', '+-----+-++-+++----+++-++-+-----'),
    37: ('+--+-+-+-++---+--++++--+---++-+-+-+--', '+---++-++--+-+-++----++-+-+--++-++---', '+++++-+-----++----++----++-----+-++++', '+--+++-+-----+----++----+-----+-+++--'),
    39: ('+++--+-+-----+--++----++--+-----+-+--++', '+++--++-+---+-+--+----+--+-+---+-++--++', '++++---+--++----+-+--+-+----++--+---+++', '+---++-+-+-----+++-++-+++-----+-+-++---'),
    43: ('++---++++-+--+--++--------++--+--+-++++---+', '+++-+-++--+-+-++++-+----+-++++-+-+--++-+-++', '++-++++++----+-+--++-++-++--+-+----++++++-+', '+---++--++++-+-+++-++--++-+++-+-++++--++---'),
    51: ('+---+++-++-+-+++--+++++--++--+++++--+++-+-++-+++---', '----+++-++-+-+++--+++++--++--+++++--+++-+-++-+++---', '-+--+----+-+++-+-+++++--+--+--+++++-+-+++-+----+--+', '-+--+----+-+++-+-+++++--+--+--+++++-+-+++-+----+--+'),
    61: ('++--+--++--+-+-++++--+-----+------+-----+--++++-+-+--++--+--+', '++--+--++--+-+-++++--+-----+------+-----+--++++-+-+--++--+--+', '+---+-+-++++---++--+-++-+---++++++---+-++-+--++---++++-+-+---', '++++-+-+----+++--++-+--+-+++------+++-+--+-++--+++----+-+-+++'),
}
# END_W_INPUT

# BEGIN_PRIMES
def prime(n):
    if n < 2:
        return False
    d = 2
    while d*d <= n:
        if n % d == 0:
            return False
        d += 1
    return True
assert all(prime(n) for n in
           (5, 13, 17, 61, 101, 109, 127, 137, 631, 885923, 9314821))
# END_PRIMES

# BEGIN_T_CHECK
for p, (mu, m, data) in T.items():
    assert pow(mu, m, p) == 1
    assert all(pow(mu, k, p) != 1 for k in range(1, m))
    b = [None] * p
    b[0] = (1, 0, 0, 0)
    assert data[0] == (0, 1)
    for r, t in data[1:]:
        assert 0 < r < p and 1 <= abs(t) <= 4
        j, sign = abs(t)-1, (1 if t > 0 else -1)
        for k in range(m):
            u = (r * pow(mu, k, p)) % p
            assert b[u] is None
            a = 0 if j == 0 else 1 + (j-1+k) % 3
            b[u] = tuple(sign if i == a else 0 for i in range(4))
    assert all(v is not None and sum(z*z for z in v) == 1 for v in b)
    for s in range(p):
        c = sum(b[x][j] * b[(x+s) % p][j]
                for x in range(p) for j in range(4))
        assert c == (p if s == 0 else 0)
# END_T_CHECK

# BEGIN_W_CHECK
for w, words in W.items():
    assert len(words) == 4
    assert all(len(h) == w and set(h) <= {'+', '-'} for h in words)
    rows = [[1 if z == '+' else -1 for z in h] for h in words]
    assert all(h[x] == h[-x % w] for h in rows for x in range(w))
    for s in range(w):
        c = sum(h[x] * h[(x+s) % w] for h in rows for x in range(w))
        assert c == (4*w if s == 0 else 0)
# END_W_CHECK


# Additional printed symmetric amicable inputs.
NW = {
    47: ('++-+-+++---+-+--+++-+-+---+--++-++-+--+-++-----', '+-+---+++-++++--------------------++++-+++---+-', '--+++-+----+++-++-+-+--++--+-+-++-+++----+-+++-', '--+++--+--++-++---+--+-++-+--+---++-++--+--+++-'),
    53: ('++---++-++----+-+-+-+--++++++++--+-+-+-+----++-++----', '+---++-+-+--++-+--++++++-++++-++++++--+-++--+-+-++---', '+-++++--+---+-----++++-++----++-++++-----+---+--++++-', '+---+-++---+-++---+----++-++-++----+---++-+---++-+---'),
    59: ('++----++++---++--+---+-++-+++--+++-++-+---+--++---++++-----', '+----++-++++-+-+++-+-++-+++-+--+-+++-++-+-+++-+-++++-++----', '+--+----++++-+-+-+--+--+---++--++---+--+--+-+-+-++++----+--', '+-----+---+-+--++++++--+---++++++---+--++++++--+-+---+-----'),
    67: ('+-++-+-++--+---+--+++----+-++--+-++-+--+----+-+-+--+++++--++-+-+---', '+--+--+++--++++++-++-----+---+--------+---+-----++-++++++--+++--+--', '++--++---+-+++----++-+-+-+--+----++----+--+-+-+-++----+++-+---++--+', '+-+-++------+++++---+----+-+--++-++-++--+-+----+---+++++------++-+-'),
    69: ('+-----+-+--++-++-++++---+--++-+-+-++-+-+-++--+---++++-++-++--+-+-----', '++++++-+-++--+--+----+++-++--+-+-+--+-+-+--++-+++----+--+--++-+-+++++', '+++--++-----++++-+----++---+---+-+--+-+---+---++----+-++++-----++--++', '+++--++-----++++-+----++---+---+-+--+-+---+---++----+-++++-----++--++'),
    73: ('+-+-+++----+---+++++-------++---++-+-+--+-++++-++++++--+-+--++-+--+-+-++-', '+-----++--+-+++--+-+++++-+---+++--++--++--+++---+-+++++-+--+++-+--++-----', '+-+--++-------+-+-+++++--+--+-+--++----++--+-+--+--+++++-+-+-------++--+-', '+---++-+--++-+++-+--+++---+-+++++++-++-+++++++-+---+++--+-+++-++--+-++---'),
    79: ('+---+++---+--++-----+---+-----+--++-+++---------+----+--+-+++++--+----++++--+++', '+-++--+++--+--+-+-----++++++-+--+--+++-++-+++--+--+-++++++-----+-+--+--+++--++-', '++---+-++-+++-+++--++-++-+-+-+-++-+----------+-++-+-+-+-++-++--+++-+++-++-+---+', '++-+--+---++---++-+-+-+-+++++---++++--+--+--++++---+++++-+-+-+-++---++---+--+-+'),
    93: ('++--++-+--+-++--++++-+-+++-++--++++-++----+-+-+-++---++-+---++++++-+----+----++--++-+--++-+--', '++-----++++-+-++++-+-++-+-+-------++-+-+-----+--+-----+-+-++-------+-+-++-+-++++-+-++++-----+', '+---+---++--+-+---+++-++-+++-+--++-----+----++++++----+-----++--+-+++-++-+++---+-+--++---+---', '++-+-+--++++-++------++--+--++---+----+++-+--+--+--+-+++----+---++--+--++------++-++++--+-+-+'),
    97: ('+++-+-----+----+------++-++-++---++++++-++++-+-+-++---++-+-+-++---+--++--+--++-+-++----++--+-+--+', '+--++-+--++-+++--++-++++----------++-+-+-+---++----++---+-+-+-++----------++++-++--+++-++--+-++--', '++-----+---+----++-++++---+-++++-+---+---+--++++--++++--+---+---+-++++-+---++++-++----+---+-----+', '+----++++----+--+---++-++-+--++-+-+-+-++-+-+----++----+-+-++-+-+-+-++--+-++-++---+--+----++++----'),
    103: ('--+--+-+-++-++++++-++-+-+++--++-+++--+---++--+-++-++-+++-++--+++-----+-++++++-+++--++++---+-++--++++--+', '+-+-++++++-+-+---++-+-++++-++++-++--+----++-+------++------+-++----+--++-++++-++++-+-++---+-+-++++++-+-', '+-++--++-+-+-++--+-++--+-++++-+-++++--+-+++-------++++-------+++-+--++++-+-++++-+--++-+--++-+-+-++--++-', '----+++++-+--++---+++-+++-++++---++-+---+---++--+-++++-+--++---+---+-++---++++-+++-+++---++--+-+++++---'),
    109: ('-+-+-+-+--+-+++++-++++----++++------+---+--+++-+--+----++++-++-+--++--+-+++--+-++-+++++-+---+++--++---+++-++-', '+--+++-+-++-+-+-+-+-+-++++++++-++-++--+----++--+++----++----+++--++----+--++-++-++++++++-+-+-+-+-+-++-+-+++--', '--+-+-+--+++--++++-++++-++-++--+--+++-++---+----+++++----+++++----+---++-+++--+--++-++-++++-++++--+++--+-+-+-', '--+-+++++++++-+-++-+--+-+--+--++-++--+++-+++------+++----+++------+++-+++--++-++--+--+-+--+-++-+-+++++++++-+-'),
    127: ('+-+-----+++++++-++--+---+++-+-+-+-+++-++-++-+++--+++--+----++++++----+++++++---++-+-+--+--+--++-+-+-++--+++-++--++-+++--+++++-+', '+-+-+------+---++++--+++-----+-+--+-++++++++-+++++++---++-++-+----+-++-++---+++++++-++++++++-+--+-+-----+++--++++---+------+-+-', '+-+++-++-+--++++--+--+--+-+-++++---+--+++--++-++---+++-+-+--+-+--+-+--+-+-+++---++-++--+++--+---++++-+-+--+--+--++++--+-++-+++-', '++-+++--+++----++-++++-+-+-+---+++-----+----+-+++-++-++-++--++-++-++--++-++-++-+++-+----+-----+++---+-+-+-++++-++----+++--+++-+'),
}
for w, words in NW.items():
    assert len(words) == 4 and all(len(h) == w and set(h) <= {'+', '-'} for h in words)
    a = [[1 if c == '+' else -1 for c in h] for h in words]
    symmetric = range(4) if w == 69 else range(1, 4)
    assert all(a[j][x] == a[j][-x % w] for j in symmetric for x in range(w))
    for shift in range(w):
        c = sum(h[x]*h[(x+shift) % w] for h in a for x in range(w))
        assert c == (4*w if shift == 0 else 0)

# The eight stronger recurrence starters printed in the current manuscript.
starters = {
    13: (
        '+-++++-',
        '+-++++-',
        '+--++--',
        '---++--',
    ),
    17: (
        '+--++++--',
        '+--++++--',
        '+-+----+-',
        '--+----+-',
    ),
    61: (
        '++++++-+--+---++++---+--+-+++++',
        '-+++++-+--+---++++---+--+-+++++',
        '+--++---+-+-++----++-+-+---++--',
        '+--++---+-+-++----++-+-+---++--',
    ),
    101: (
        '+---+++-++-+-+++--+++++--++--+++++--+++-+-++-+++---',
        '----+++-++-+-+++--+++++--++--+++++--+++-+-++-+++---',
        '-+--+----+-+++-+-+++++--+--+--+++++-+-+++-+----+--+',
        '-+--+----+-+++-+-+++++--+--+--+++++-+-+++-+----+--+',
    ),
    121: (
        '++--+--++--+-+-++++--+-----+------+-----+--++++-+-+--++--+--+',
        '++--+--++--+-+-++++--+-----+------+-----+--++++-+-+--++--+--+',
        '+---+-+-++++---++--+-++-+---++++++---+-++-+--++---++++-+-+---',
        '----+-+-++++---++--+-++-+---++++++---+-++-+--++---++++-+-+---',
    ),
    5: (
        '+++',
        '-++',
        '+--',
        '+--',
    ),
    109: (
        '+-+--+-+-++--+-+++++-+++--++++--+++-+++++-+--++-+-+--+-',
        '--+--+-+-++--+-+++++-+++--++++--+++-+++++-+--++-+-+--+-',
        '+++----++-++--++----+-+-++++++++-+-+----++--++-++----++',
        '+++----++-++--++----+-+-++++++++-+-+----++--++-++----++',
    ),
    137: (
        '+-----+-+--++-++-++++---+--++-+-+-++-+-+-++--+---++++-++-++--+-+-----',
        '------+-+--++-++-++++---+--++-+-+-++-+-+-++--+---++++-++-++--+-+-----',
        '+++--++-----++++-+----++---+---+-+--+-+---+---++----+-++++-----++--++',
        '+++--++-----++++-+----++---+---+-+--+-+---+---++----+-++++-----++--++',
    ),

}
for q, words in starters.items():
    w = (q + 1) // 2
    assert len(words) == 4
    assert all(len(h) == w and set(h) <= {'+', '-'} for h in words)
    a = [[1 if z == '+' else -1 for z in h] for h in words]
    assert all(h[x] == h[-x % w] for h in a for x in range(w))
    minus = [[a[0][x] - a[1][x] for x in range(w)],
             [a[2][x] - a[3][x] for x in range(w)]]
    plus = [[a[0][x] + a[1][x] for x in range(w)],
            [a[2][x] + a[3][x] for x in range(w)]]
    for s in range(w):
        def corr(rows):
            return sum(h[x] * h[(x+s) % w]
                       for h in rows for x in range(w))
        assert corr(minus) == (4 if s == 0 else 0)
        assert corr(plus) == (4*q if s == 0 else 0)

# Literal order-13 pair printed in the manuscript.
A_WORDS = ('+------------', '---+++++++---', '----++++++--+', '---+++-+++--+', '---++++-++--+', '--++--++--+++', '-++-+---++++-', '-+++--++--+-+', '-++-++--+-++-', '-+-+--++--+++', '-++--+--++++-', '-+++--++---++', '-++-++---+++-')
B_WORDS = ('+++++++++++++', '+++++++------', '+++----+++--+', '+---++-+--+++', '+--+--+-++++-', '+-+++---+-+-+', '+-+-+-+--+-++', '+-+--+++-++--', '+-++-+-++--+-', '++-+-+---+-++', '++---++-+-+-+', '++--+-+++--+-', '++-++--+-++--')
A = [[1 if z == '+' else -1 for z in h] for h in A_WORDS]
B = [[1 if z == '+' else -1 for z in h] for h in B_WORDS]
assert len(A) == len(B) == 13
assert all(len(h) == 13 for h in A+B)
def dot(x, y):
    return sum(a*b for a, b in zip(x, y))
for i in range(13):
    for j in range(13):
        assert dot(A[i], B[j]) == dot(B[i], A[j])
        assert dot(A[i], A[j]) + 3*dot(B[i], B[j]) == 52*(i == j)


# BEGIN_SOURCE351_RANK
def f3_rank(rows, width):
    """Exact Gaussian elimination, storing the 1 and 2 entries as bit sets.

    A pair (r1,r2) encodes one row over F3: bit j is set in r1 or r2
    precisely when that entry is 1 or 2, respectively. Swapping the
    sets negates the row. The formulas below implement addition in F3.
    """
    rows = list(rows)
    mask = (1 << width) - 1
    assert all(not (a & b) and not ((a | b) & ~mask) for a, b in rows)
    rank = 0
    for column in range(width):
        bit = 1 << column
        pivot = next((i for i in range(rank, len(rows))
                      if (rows[i][0] | rows[i][1]) & bit), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        p1, p2 = rows[rank]
        if p2 & bit:
            p1, p2 = p2, p1
            rows[rank] = (p1, p2)
        p0 = mask ^ (p1 | p2)
        for i in range(rank + 1, len(rows)):
            a1, a2 = rows[i]
            if not ((a1 | a2) & bit):
                continue
            # Subtract the pivot for coefficient 1, add it for coefficient 2.
            b1, b2 = (p2, p1) if a1 & bit else (p1, p2)
            a0 = mask ^ (a1 | a2)
            c1 = (a0 & b1) | (a1 & p0) | (a2 & b2)
            c2 = (a0 & b2) | (a2 & p0) | (a1 & b1)
            assert not (c1 & c2) and not ((c1 | c2) & bit)
            rows[i] = (c1, c2)
        rank += 1
    assert all(not (a | b) for a, b in rows[rank:])
    return rank


def pack_f3(row):
    return (sum(1 << j for j, x in enumerate(row) if x % 3 == 1),
            sum(1 << j for j, x in enumerate(row) if x % 3 == 2))


def printed_pair_rank(a, b):
    """Rank of the manuscript's matrix T=[[A,B],[0,A]] modulo 3."""
    n = len(a)
    assert len(b) == n and all(len(row) == n for row in a+b)
    assert all(abs(x) == 1 for row in a+b for x in row)
    rows = [pack_f3(x+y) for x, y in zip(a, b)]
    rows += [(r1 << n, r2 << n) for r1, r2 in map(pack_f3, a)]
    return f3_rank(rows, 2*n)


C = ((0, 1, -1), (-1, 0, 1), (1, -1, 0))
printed_pair_F3_ranks = {}
for level, expected in enumerate((26, 39, 89, 195)):
    n = len(A)
    rank = printed_pair_rank(A, B)
    assert rank == expected
    printed_pair_F3_ranks[n] = rank
    if level < 3:
        A, B = (
            [[B[i][j] for j in range(n) for v in range(3)]
             for i in range(n) for u in range(3)],
            [[A[i][j]*(u == v) + B[i][j]*C[u][v]
              for j in range(n) for v in range(3)]
             for i in range(n) for u in range(3)],
        )
assert len(A) == 351 and 1262*printed_pair_F3_ranks[351] == 246090
assert 246090 != 885924//2 == 442962
# END_SOURCE351_RANK

# BEGIN_PAIRED_INPUTS
PAIR_PARAMETERS = [
    (653, 2, 2, 3271),
    (673, 5, 4, 3371),
    (1069, 2, 3, 5351),
    (1117, 2, 2, 5591),
    (1373, 2, 12, 6871),
    (1381, 2, 2, 6911),
    (1657, 5, 4, 8291),
    (1877, 2, 2, 9391),
    (2017, 5, 5, 10091),
    (2053, 2, 2, 10271),
    (2153, 3, 5, 10771),
    (2213, 2, 2, 11071),
    (2281, 7, 9, 11411),
    (2293, 2, 2, 11471),
    (2297, 3, 7, 11491),
]
T5 = [[1,0,0,0,0], [0,1,1,0,0],
      [0,0,0,1,-1], [0,0,0,0,0]]
PAIR_ROWS = [(0,12),(1,11),(2,10),(3,14),(4,13),
             (5,15),(6,19),(7,18),(8,17),(9,16)]
PAIR_COLS = [(19,7),(6,15),(1,12),(5,16),(0,13),
             (2,11),(8,18),(17,9),(3,10),(4,14)]
IX = [[0,1,2,3],[1,0,3,2],[2,3,0,1],[3,2,1,0]]
SG = [[1,1,1,1],[1,-1,1,-1],
      [1,-1,-1,1],[1,1,-1,-1]]
# GS slots: input, transpose, reversal, sign.
SL = [[(0,0,0,1),(1,0,1,1),(2,0,1,1),(3,0,1,1)],
      [(1,0,1,-1),(0,0,0,1),(3,1,1,-1),(2,1,1,1)],
      [(2,0,1,-1),(3,1,1,1),(0,0,0,1),(1,1,1,-1)],
      [(3,0,1,-1),(2,1,1,-1),(1,1,1,1),(0,0,0,1)]]
E = [[[0]*20 for i in range(20)] for v in range(4)]
for a in range(20):
    for b in range(20):
        k,tr,rev,sg = SL[a//5][b//5]
        i,j = a%5,b%5
        if rev: j=4-j
        if tr: i,j=j,i
        for v in range(4):
            E[v][a][b]=sg*SG[v][k]*T5[IX[v][k]][(j-i)%5]
        assert sum(abs(E[v][a][b]) for v in range(4))==1
for u in range(4):
    for v in range(u+1):
        for a in range(20):
            for b in range(20):
                c=sum(E[u][a][k]*E[v][b][k] for k in range(20))
                if u==v: assert c==5*(a==b)
                else:
                    c+=sum(E[v][a][k]*E[u][b][k] for k in range(20))
                    assert c==0
L=[[sum((v+1)*E[v][a][b] for v in range(4))
    for b in range(20)] for a in range(20)]
assert sorted(x for p in PAIR_ROWS for x in p)==list(range(20))
assert sorted(x for p in PAIR_COLS for x in p)==list(range(20))
for rp in PAIR_ROWS:
    for cp in PAIR_COLS:
        block=[L[a][b] for a in rp for b in cp]
        assert sum(x<0 for x in block)%2==1
        classes=[0 if abs(x)<=2 else abs(x)-1 for x in block]
        assert all(classes.count(c)%2==0 for c in (0,2,3))
paired_checked=[]
for r,d,g0,m in PAIR_PARAMETERS:
    assert prime(r) and r%4==1 and prime(m) and m%4==3
    assert pow(d,(r-1)//2,r)==r-1
    def fm(x,y):
        return ((x[0]*y[0]+d*x[1]*y[1])%r,
                (x[0]*y[1]+x[1]*y[0])%r)
    def fp(x,n):
        z=(1,0)
        while n:
            if n%2: z=fm(z,x)
            x=fm(x,x);n//=2
        return z
    N=r*r-1;left=N;factors=[];p=2
    while p*p<=left:
        if left%p==0:
            factors.append(p)
            while left%p==0: left//=p
        p+=1
    if left>1: factors.append(left)
    g=(g0,1);w=(r+1)//2
    assert fp(g,N)==(1,0)
    assert all(fp(g,N//p)!=(1,0) for p in factors)
    den=fp(g,w);assert den[0]==0 and den[1]
    inv=pow(den[1],-1,r);z=(1,0);b=[]
    for j in range(r+1):
        x=(-2*z[1]*inv)%r
        h=pow(x,(r-1)//2,r) if x else 0
        b.append(-1 if h==r-1 else h);z=fm(z,g)
    h=[(-1)**k*b[2*k] for k in range(w)]
    o=[(-1)**k*b[2*k+1] for k in range(w)]
    s=[o[(k+(w-1)//2)%w] for k in range(w)]
    rows=[s,s,[h[k]+(k==0) for k in range(w)],
              [h[k]-(k==0) for k in range(w)]]
    assert all(abs(x)==1 for row in rows for x in row)
    assert all(row[k]==row[-k%w] for row in rows for k in range(w))
    for shift in range(w):
        c=sum(row[k]*row[(k+shift)%w] for row in rows for k in range(w))
        assert c==4*w*(shift==0)
    assert m==10*w+1 and 20*w==2*(m-1)
    paired_checked.append((20*w,8*m))
PAIRED_EXPECTED = [
    (6540, 26168),
    (6740, 26968),
    (10700, 42808),
    (11180, 44728),
    (13740, 54968),
    (13820, 55288),
    (16580, 66328),
    (18780, 75128),
    (20180, 80728),
    (20540, 82168),
    (21540, 86168),
    (22140, 88568),
    (22820, 91288),
    (22940, 91768),
    (22980, 91928),
]
assert paired_checked==PAIRED_EXPECTED

KNOWN_PAIRED_SY = [(54968,6871,3435,6869),
                   (88568,11071,5535,11069),
                   (91928,11491,5745,11489)]
for n,q,w,p in KNOWN_PAIRED_SY:
    assert prime(q) and q%4==3 and prime(p) and p%4==1
    assert p==q-2 and w==(p+1)//2==(q-1)//2 and n==8*q
# END_PAIRED_INPUTS


# BEGIN_EXTENDED_SPENCE
# Independent finite recipes for the eight additional all-parameter families.
EXTENDED_TURYN_PARAMETERS = [
    (73, 5, 4, 22), (157, 2, 6, 86), (181, 2, 2, 180),
    (193, 5, 7, 146), (233, 3, 3, 85),
    (10301, 2, 6, 2885), (30757, 2, 6, 27180),
]
EXTENDED_25_WORDS = ('----+-++-+---', '+---+-++-+---',
                     '--+++-++-+++-', '--+++-++-+++-')
EXTENDED_SMALL = (25, 73, 157, 181, 193, 233)

def prime_divisors(n):
    result = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            result.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        result.append(n)
    return result

def extended_turyn(q, d, c, delta):
    assert prime(q) and q % 4 == 1
    assert pow(d, (q-1)//2, q) == q-1
    def mul(x, y):
        return ((x[0]*y[0]+d*x[1]*y[1]) % q,
                (x[0]*y[1]+x[1]*y[0]) % q)
    def power(x, n):
        z = (1, 0)
        while n:
            if n & 1:
                z = mul(z, x)
            x = mul(x, x)
            n //= 2
        return z
    g, order, w = (c, 1), q*q-1, (q+1)//2
    assert power(g, order) == (1, 0)
    assert all(power(g, order//p) != (1, 0)
               for p in prime_divisors(order))
    assert power(g, w) == (0, delta) and delta
    inverse, z, b = pow(delta, -1, q), (1, 0), []
    for j in range(q+1):
        x = -2*z[1]*inverse % q
        value = pow(x, (q-1)//2, q) if x else 0
        b.append(-1 if value == q-1 else value)
        z = mul(z, g)
    h = [(-1)**k*b[2*k] for k in range(w)]
    o = [(-1)**k*b[2*k+1] for k in range(w)]
    s = [o[(k+(w-1)//2) % w] for k in range(w)]
    return [s, s, [h[k]+(k == 0) for k in range(w)],
                  [h[k]-(k == 0) for k in range(w)]]

def support_mask(row, value):
    data = bytearray((len(row)+7)//8)
    for i, x in enumerate(row):
        if x == value:
            data[i >> 3] |= 1 << (i & 7)
    return int.from_bytes(data, 'little')

def group_operations(dims):
    n = 1
    for d in dims:
        n *= d
    mask, stride, operations = (1 << n)-1, n, []
    for d in dims:
        stride //= d
        block = d*stride
        repeat = mask//((1 << block)-1)
        operations.append([(b*stride, block-b*stride,
            ((1 << (block-b*stride))-1)*repeat,
            ((1 << (b*stride))-1)*repeat) for b in range(d)])
    return n, operations

def all_group_correlations(rows, dims, expected):
    """Exact ternary dot products for every direct-product group shift."""
    n, operations = group_operations(dims)
    assert all(len(row) == n and set(row) <= {-1, 0, 1} for row in rows)
    planes = tuple(support_mask(row, value)
                   for value in (1, -1) for row in rows)
    count, channels = 0, len(rows)
    def visit(axis, shifted, origin):
        nonlocal count
        if axis == len(dims):
            correlations = []
            for j in range(channels):
                p, m = planes[j], planes[j+channels]
                sp, sm = shifted[j], shifted[j+channels]
                correlations.append((p & sp).bit_count()+(m & sm).bit_count()
                    -(p & sm).bit_count()-(m & sp).bit_count())
            assert correlations == expected(origin, correlations)
            count += 1
            return
        for shift, left, low, wrap in operations[axis]:
            moved = shifted if shift == 0 else tuple(
                ((x >> shift) & low) | ((x & wrap) << left) for x in shifted)
            visit(axis+1, moved, origin and shift == 0)
    visit(0, planes, True)
    assert count == n
    return count

def extended_strong_check(rows, dims, q, r):
    n = len(rows[0])
    assert len(rows) == 4 and all(len(row) == n and set(row) <= {-1, 1}
                                for row in rows)
    # Group inversion is performed digit by digit in the declared dimensions.
    for i in range(n):
        remaining, inverse, stride = i, 0, n
        for d in dims:
            stride //= d
            digit, remaining = divmod(remaining, stride)
            inverse += (-digit % d)*stride
        assert all(row[i] == row[inverse] for row in rows)
    parts = [[(rows[0][i]-rows[1][i])//2 for i in range(n)],
             [(rows[2][i]-rows[3][i])//2 for i in range(n)],
             [(rows[0][i]+rows[1][i])//2 for i in range(n)],
             [(rows[2][i]+rows[3][i])//2 for i in range(n)]]
    def expected(origin, values):
        assert values[0]+values[1] == (q**r if origin else 0)
        assert values[2]+values[3] == (q**(r+1) if origin else 0)
        return values
    return all_group_correlations(parts, dims, expected)

def extended_character(q):
    if q != 25:
        assert prime(q) and q % 4 == 1
        squares = {a*a % q for a in range(1, q)}
        row = [0]+[1 if a in squares else -1 for a in range(1, q)]
        assert all(row[i] == row[-i % q] for i in range(q))
        all_group_correlations([row], (q,),
            lambda origin, values: [q-1 if origin else -1])
    else:
        # GF25=GF5[u]/(u^2-2), indexed by a+5b. Exponent12 is independent
        # of the norm shortcut used by the construction repository.
        assert pow(2, 2, 5) == 4
        def mul(x, y):
            return ((x[0]*y[0]+2*x[1]*y[1]) % 5,
                    (x[0]*y[1]+x[1]*y[0]) % 5)
        row = []
        for i in range(25):
            z, x, exponent = (1, 0), (i % 5, i//5), 12
            while exponent:
                if exponent & 1:
                    z = mul(z, x)
                x = mul(x, x)
                exponent //= 2
            assert z in ((0, 0), (1, 0), (4, 0))
            row.append(0 if z == (0, 0) else 1 if z == (1, 0) else -1)
        sub = lambda a, b: (a % 5-b % 5) % 5+5*((a//5-b//5) % 5)
        core = [[row[sub(j, i)] for j in range(25)] for i in range(25)]
        assert all(core[i][j] == core[j][i]
                   for i in range(25) for j in range(25))
        assert all(sum(a) == 0 for a in core)
        assert all(sum(core[i][k]*core[j][k] for k in range(25))
                   == 25*(i == j)-1 for i in range(25) for j in range(25))
    assert row[0] == 0 and sum(row) == 0 and set(row[1:]) == {-1, 1}
    return row

extended_starters = {25: [[1 if c == '+' else -1 for c in word]
                          for word in EXTENDED_25_WORDS]}
extended_starters.update({q: extended_turyn(q, d, c, delta)
                         for q, d, c, delta in EXTENDED_TURYN_PARAMETERS})
extended_finite_checks = []
for q, rows in extended_starters.items():
    w = (q+1)//2
    assert all(len(row) == w for row in rows)
    extended_strong_check(rows, (w,), q, 0)
    chi = extended_character(q)
    if q in EXTENDED_SMALL:
        expanded = []
        for a, b in ((rows[0], rows[1]), (rows[2], rows[3])):
            for sign in (1, -1):
                expanded.append([(a[k]-b[k])//2
                    +(a[k]+b[k])//2*(chi[x]+sign*(x == 0))
                    for k in range(w) for x in range(q)])
        dims = (w, 5, 5) if q == 25 else (w, q)
        extended_strong_check(expanded, dims, q, 1)
        extended_finite_checks.append((q, w*q, 2524*w*q))
assert extended_finite_checks == [(25, 325, 820300), (73, 2701, 6817324),
    (157, 12403, 31305172), (181, 16471, 41572804),
    (193, 18721, 47251804), (233, 27261, 68806764)]

# Positive prior recipes for the three recovered known first members.
assert prime(410149) and 410149 % 4 == 1 and 2*(410149+1) == 820300
assert prime(3408661) and 3408661 % 4 == 1 and 2*(3408661+1) == 6817324
assert prime(1598953) and 1598953 % 4 == 1
assert (1598953+1)//2 == 799477 and 4*13*799477 == 41572804

# Different growth primes give at most one intersection, by prime valuations.
# The sole common growth prime is new25 versus old5; their bases have
# different 13-valuations, so those two families have no intersection.
OLD_FAMILIES = [(7572,5), (17668,13), (22716,17), (32812,3), (78244,61),
    (128724,101), (153964,121), (174156,137), (15131380,109)]
EXTENDED_FAMILIES = [(1262*(q+1), q) for q in extended_starters]
assert len(OLD_FAMILIES+EXTENDED_FAMILIES) == 17
for i, (base, ratio) in enumerate(EXTENDED_FAMILIES):
    assert ratio % 4 == 1 and len(prime_divisors(ratio)) == 1
    for other_base, other_ratio in OLD_FAMILIES+EXTENDED_FAMILIES[:i]:
        if prime_divisors(ratio) == prime_divisors(other_ratio):
            assert (base, ratio, other_base, other_ratio) == (32812,25,7572,5)
            assert base % 13 == 0 and other_base % 13 != 0
# END_EXTENDED_SPENCE


print(json.dumps({"all_checks_passed": True, "T_lengths": sorted(T),
                  "Williamson_orders": sorted(W), "strong_starters": 8, "additional_strong_starters": 8,
                  "specified_infinite_families": 17,
                  "additional_spence_first_members": extended_finite_checks, "additional_quadruple_widths": sorted(NW),
                  "cubic_seed_order": 13,
                  "paired_input_and_output_orders": paired_checked,
                  "additional_known_SY_parameters": KNOWN_PAIRED_SY,
                  "printed_pair_F3_ranks": printed_pair_F3_ranks,
                  "order885924_F3_rank": 246090,
                  "Paley_order885924_F3_rank": 442962,
                  "known_Paley_parameters_prime": [885923, 9314821]}))
