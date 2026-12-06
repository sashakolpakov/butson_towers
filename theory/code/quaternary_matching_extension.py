"""Append independently selectable Walsh rows to an extendible fourth-root prefix."""

from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from random import Random

from .density_checks import primes_through
from .quaternary_fiber_selection import _word
from .quaternary_matching_rows import _REAL, _IMAG, _turn
from .quaternary_tail_candidates import _inner, _prefix_rows
from .quaternary_triple_extension import triple_extension_pool


@dataclass(frozen=True)
class QuaternaryRowFamily:
    """Independent phase choices at distinct row positions, with a fixed site."""

    base_rows: Sequence
    blocks: tuple

    def row(self, position, phases):
        """Rotate this one row on the listed blocks; other positions are independent."""
        if not 0 <= position < len(self.base_rows):
            raise ValueError("row position is out of range")
        return _turn(self.base_rows[position], self.blocks, phases)


@dataclass(frozen=True)
class PrimePanelRowFamily(QuaternaryRowFamily):
    """A row may also rotate its distinguished panel separately from its other panels."""

    panel_width: int
    positions_per_panel: int

    def row_with_panel_phases(self, position, distinguished, shared):
        """Give this row two fourth-root phase exponents, fixing its bulk."""
        if not 0 <= position < len(self.base_rows):
            raise ValueError("row position is out of range")
        sites, = self.blocks
        start = (position//self.positions_per_panel)*self.panel_width
        end = start + self.panel_width
        return _turn(self.base_rows[position],
                     (sites[start:end], sites[:start] + sites[end:]),
                     (distinguished, shared))


# Existing callers may refer to the type returned by the Walsh-only constructor.
MatchedWalshRows = QuaternaryRowFamily


def _add_phase(tallies, label, exponent):
    tally = tallies.setdefault(label, [0, 0])
    tally[0] += _REAL[exponent % 4]
    tally[1] += _IMAG[exponent % 4]


def append_matched_walsh_rows(prefix, witness, residual_frame):
    """Construct a batch, or return None if the supplied counts do not fit.

    Supply mutually orthogonal prefix rows, one perpendicular witness and a
    K-row fourth-root frame at residual width R, all as exponents 0..3.
    K must be a power of two >= 2 and N-R a nonnegative multiple of 2K.
    The result has K-1 simultaneous row positions with independent phases
    for every listed block at each position. The witness guides placement;
    the appended rows need not include that particular word.
    """
    p, n = _prefix_rows(prefix, None, 2)
    if not p or n % 2:
        raise ValueError("expected a nonempty even-width prefix")
    witness = _word(witness)
    _prefix_rows((*p, witness), n)
    residual, r = _prefix_rows(residual_frame, None, 1)
    k = len(residual)
    if k < 2 or k & (k - 1) or n < r or (n - r) % (2 * k):
        raise ValueError("expected dyadic K >= 2 and N-R a nonnegative multiple of 2K")
    return _place_matched_walsh(p, witness, residual)


def _place_matched_walsh(p, witness, residual):
    n, k, r = len(p[0]), len(residual), len(residual[0])
    repeats = (n - r) // k
    old_positions = defaultdict(list)
    u = {}
    for j in range(n):
        label = tuple((row[j] - p[0][j]) % 4 for row in p)
        old_positions[label].append(j)
        _add_phase(u, label, p[0][j] - witness[j])
    walsh_types = [tuple(2 * ((i & j).bit_count() % 2) for i in range(k - 1))
                   for j in range(k)]
    donor_counts = defaultdict(int)
    for label in walsh_types:
        donor_counts[label] += repeats
    v = {}
    for j in range(r):
        label = tuple((row[j] - residual[0][j]) % 4 for row in residual[:-1])
        donor_counts[label] += 1
        _add_phase(v, label, residual[0][j] - residual[-1][j])
    old_pivot = max(u, key=lambda label: len(old_positions[label]) - sum(map(abs, u[label])))
    donor_pivot = walsh_types[0]
    table = defaultdict(lambda: [0, 0])
    for label, (x, y) in u.items():
        table[label, donor_pivot] = [x, y]
    for label, (x, y) in v.items():
        entry = table[old_pivot, label]
        entry[0] += x
        entry[1] -= y

    columns = [None] * n
    def place(j, label, phase):
        columns[j] = tuple((entry + phase + p[0][j]) % 4 for entry in label)

    for (old, donor), (x, y) in table.items():
        size = abs(x) + abs(y)
        if size > len(old_positions[old]) or size > donor_counts[donor]:
            return None
        for phase, count in ((0 if x >= 0 else 2, abs(x)), (3 if y >= 0 else 1, abs(y))):
            for _ in range(count):
                place(old_positions[old].pop(), donor, phase)
        donor_counts[donor] -= size

    old_pairs = []
    for positions in old_positions.values():
        if len(positions) % 2:
            raise ArithmeticError("unmatched native margin must be even")
        old_pairs.extend(zip(positions[::2], positions[1::2]))
    donor_pairs = defaultdict(list)
    for donor, count in donor_counts.items():
        if count % 2:
            raise ArithmeticError("unmatched donor margin must be even")
        for _ in range(count // 2):
            a, b = old_pairs.pop()
            place(a, donor, 0)
            place(b, donor, 2)
            donor_pairs[donor].append((a, b))

    # If K=2 the two Walsh columns agree after dropping the last row.
    # Partition a type's pairs by its multiplicity to represent every column.
    multiplicity = defaultdict(int)
    for label in walsh_types:
        multiplicity[label] += 1
    block_count = min(len(donor_pairs[label]) // copies for label, copies in multiplicity.items())
    block_count = min(block_count, (n - 1) // (2 * k))
    blocks = []
    for _ in range(block_count):
        blocks.append(tuple(site for label in walsh_types for site in donor_pairs[label].pop()))
    return QuaternaryRowFamily(tuple(zip(*columns)), tuple(blocks))


def _paley_residual(width, height):
    """Return height rows of width equal to one or three shifted odd primes."""
    primes = [p for p in primes_through(width-1) if p >= max(3, height-1)]
    allowed = set(primes)
    factors = None
    if width-1 in allowed:
        factors = (width-1,)
    else:
        target = width-3
        for i, p in enumerate(primes):
            if 3*p > target:
                break
            for j in range(i, len(primes)):
                q = primes[j]
                last = target-p-q
                if last < q:
                    break
                if last in allowed:
                    factors = (p, q, last)
                    break
            if factors:
                break
    if factors is None:
        return None

    rows = [[] for _ in range(height)]
    for p in factors:
        # Infinity comes first. C has character(y-x) in its finite core,
        # ones in its top border and character(-1) in its left border.
        # The two diagonals below give I+C (skew C) and iI+C (symmetric C).
        symmetric = p % 4 == 1
        diagonal = 1 if symmetric else 0
        character = [2] * p
        for x in range(1, p):
            character[x*x % p] = 0
        character[0] = diagonal
        rows[0].extend([diagonal] + [0] * p)
        for i in range(1, height):
            rows[i].append(0 if symmetric else 2)
            x = i-1
            rows[i].extend(character[(y-x) % p] for y in range(p))
    return rows


def extend_quaternary_triple(prefix):
    """Build simultaneous row families from just three orthogonal input rows.

    Entries and rotations are exponents of i in 0..3. For every position j,
    select family.row(j, phases) with one phase per entry of family.blocks.
    All positions are mutually orthogonal for any independent choices and
    stay perpendicular to the input in its original column order and gauge.

    There is always at least one position. At every sufficiently large width
    N there are at least 2*N/7 - O(N**(11/20+eps)) additional positions for
    each fixed eps > 0. Only an even N can admit a triple. The prime-panel
    families also allow two independent rotations per position through
    row_with_panel_phases(j, distinguished, shared).
    Large blocks generate individual base_rows[j] on demand.
    The prime-splitting argument is asymptotic; finite cases are constructed
    directly. The returned batch need not have the largest possible height.
    """
    rows = tuple(_word(row) for row in prefix)
    witness = triple_extension_pool(rows)
    n = len(rows[0])
    protected = _prime_panel_family(rows, n)
    if protected is not None:
        return protected
    k = 1 << ((n//4).bit_length()-1)
    while k >= 4:
        # Try the smallest congruent residual of width at least k first.
        # The second interval [4k,6k) guarantees three large prime panels.
        for residual_width in (k + (n-k) % (2*k), 4*k + n % (2*k)):
            if residual_width + 2*k > n:
                continue
            residual = _paley_residual(residual_width, k)
            if residual is not None:
                family = _place_matched_walsh(rows, witness.base, residual)
                if family is not None and family.blocks:
                    return family
        k //= 2

    # One fixed component removes global phase while retaining every
    # independent rotation provided by the atomic fourth-row construction.
    return QuaternaryRowFamily((witness.base,), witness.components[1:])


def append_repeated_donor_slabs(prefix, packets, repeated_donor, slabs):
    """Fit orthogonal panels and repeated real rows to physical prefix sites.

    All entries are exponents 0..3. Each packet is a disjoint list of
    (site, phase) pairs cancelling every supplied row on its own sites.
    The unused multiplicity of each normalized prefix column must be even.
    Supply a real orthogonal frame (exponents 0 or 2) and a list of
    (frame, witness) pairs. Each slab has an even width and all its frame
    rows are perpendicular to its witness; concatenated slabs have
    orthogonal rows. Every frame has the same height. The remaining width
    must be a positive even number of copies of the real donor. Return
    None if the packets and panels do not fit this placement.
    """
    native,n = _prefix_rows(prefix, None, 1)
    donor,h = _prefix_rows(repeated_donor, None, 1)
    if not native or not donor or any(e % 2 for row in donor for e in row):
        raise ValueError("supply a nonempty prefix and a nonempty real donor in exponents")
    checked = []
    for local, witness in slabs:
        witness = _word(witness)
        local = tuple(_word(row) for row in local)
        if (len(local) != len(donor) or not witness or len(witness) % 2
                or any(len(row) != len(witness) for row in local)):
            raise ValueError("each even-width slab must have the prescribed height")
        if any(_inner(row, witness) for row in local):
            raise ValueError("each slab row must be perpendicular to its witness")
        checked.append((local,witness))
    if not checked:
        raise ValueError("supply at least one protected slab")
    _prefix_rows([tuple(e for local, _ in checked for e in local[i])
                  for i in range(len(donor))], None)
    protected_width = sum(len(w) for _,w in checked)
    if n <= protected_width or (n-protected_width) % (2*h):
        raise ValueError("the remaining width must be a positive even multiple of the real donor width")
    seen = set()
    packets = [tuple(packet) for packet in packets]
    for packet in packets:
        coords = [j for j,_ in packet]
        if any(not 0 <= j < n or j in seen for j in coords) or len(set(coords)) != len(coords):
            raise ValueError("packet sites must be disjoint and in range")
        seen.update(coords)
        phases = _word(e for _,e in packet)
        if any(_inner(tuple(row[j] for j in coords), phases) for row in native):
            raise ValueError("each packet must cancel the native rows on its selected sites")
    return _place_protected(native,packets,donor,checked)


def _place_protected(native,packets,donor,slabs):
    n,h = len(native[0]),len(donor[0])
    repeat = (n-sum(len(w) for _,w in slabs))//h
    donor_counts = defaultdict(int)
    for col in zip(*donor):
        label = tuple((e-col[0]) % 4 for e in col)
        donor_counts[label] += repeat
    columns = [None]*n
    for packet in sorted(packets,key=len,reverse=True):
        label = max(donor_counts,key=donor_counts.get)
        if donor_counts[label] < len(packet):
            return None
        for j,phase in packet:
            columns[j] = tuple((e+phase)%4 for e in label)
        donor_counts[label] -= len(packet)
    native_types = defaultdict(list)
    for j in range(n):
        if columns[j] is None:
            label = tuple((r[j]-native[0][j])%4 for r in native)
            native_types[label].append(j)
    if any(len(group)%2 for group in native_types.values()):
        return None

    protected = []
    for local,witness in sorted(slabs,key=lambda s: len(s[1]),reverse=True):
        sites = max(native_types.values(),key=len,default=())
        if len(sites) < len(witness):
            return None
        for t,col in enumerate(zip(*local)):
            j = sites.pop()
            columns[j] = tuple((v-witness[t]+native[0][j])%4 for v in col)
            protected.append(j)
    pairs = [(j,k) for group in native_types.values() for j,k in zip(group[::2],group[1::2])]
    for label,count in donor_counts.items():
        if count % 2:
            raise ArithmeticError("every remaining real-donor type must come in pairs")
        for _ in range(count//2):
            j,k = pairs.pop()
            columns[j] = tuple((v+native[0][j])%4 for v in label)
            columns[k] = tuple((v+native[0][k]+2)%4 for v in label)
    return QuaternaryRowFamily(tuple(zip(*columns)),(tuple(protected),))


def _real_donor_rows(order,height):
    """Construct the requested real rows by Walsh, Paley, or the exact packet."""
    if order & (order-1) == 0:
        return [tuple(2*((i&j).bit_count()%2) for j in range(order)) for i in range(height)]
    from sympy import isprime
    if order % 4 == 0 and isprime(order-1):
        return _paley_residual(order,height)
    from .complementary_matrix_entries import IndexedHadamard
    from .doubling_block_packets import theorem_exact_plan
    divisor = order & -order
    odd = order//divisor
    plan = theorem_exact_plan(odd,rng=Random(odd))
    extra = divisor.bit_length()-1-plan.width_exponent
    if extra < 0:
        return None
    recipe = IndexedHadamard(plan,extra)
    return [tuple(0 if recipe.entry(i,j) == 1 else 2 for j in range(order)) for i in range(height)]


def _prime_panel_family(rows, n):
    from .quaternary_triple_bulk import _place_triple_bulk, _small_donor
    from .quaternary_triple_quadruples import (
        BLOCK_WIDTH, BLOCK_HEIGHT, PADDED_WIDTH, PADDED_HEIGHT, PANEL_COUNTS, _place_quadruple_bulk,
    )

    counts = defaultdict(int)
    for a,b,c in zip(*rows):
        counts[((b-a)%4, (c-a)%4)] += 1
    original_q = 13 if n % 3 == 2 else 17
    recipes = [(48, 12, original_q)] + [(240, 120, q) for q in (17,41,61,73)]
    recipes.extend((BLOCK_WIDTH, BLOCK_HEIGHT, q) for q in PANEL_COUNTS)
    recipes.extend((PADDED_WIDTH, PADDED_HEIGHT, q) for q in PANEL_COUNTS)
    candidates = []
    primes = primes_through(n//min(original_q,17))
    for bulk, inner, q in recipes:
        roles = q-1
        for p in primes:
            width = p+1
            remaining = n-q*width
            if remaining <= 0:
                break
            if p == 2 or remaining % bulk:
                continue
            order = remaining//bulk
            if order > 2 and order % 4:
                continue
            groups = (width-1)//(2*roles)
            height = min(inner*order, q*roles*groups)
            if height >= 3 and sum(count//width for count in counts.values()) >= q:
                candidates.append((height, order, width, groups, q, bulk))
    for height,order,width,groups,q,bulk in sorted(candidates, reverse=True):
        outer = _real_donor_rows(order, order)
        if outer is None:
            continue
        if bulk in (BLOCK_WIDTH,PADDED_WIDTH):
            family = _place_quadruple_bulk(rows, outer, q, width, groups, padded=bulk==PADDED_WIDTH)
            if family is not None:
                return family
            continue
        roles = q-1
        signs = _small_donor(40) if roles == 40 else _real_donor_rows(roles, roles)
        paley = _paley_residual(width, 2*roles*groups+1)
        slabs = []
        for slab in range(q):
            local = []
            label = 0
            for varying in range(q):
                other_index = slab if slab < varying else slab-1
                for _ in range(groups):
                    for role in range(min(roles, height-len(local))):
                        if slab == varying:
                            local.append(paley[label+role])
                        else:
                            phase = signs[role][other_index]
                            local.append(tuple((e+phase)%4 for e in paley[label]))
                    label += roles if slab == varying else 1
            slabs.append((local, paley[-1]))
        family = _place_triple_bulk(rows, outer, slabs, paired_atoms=(bulk == 240))
        if family is not None:
            return PrimePanelRowFamily(family.base_rows, family.blocks, width, roles*groups)
    return None
