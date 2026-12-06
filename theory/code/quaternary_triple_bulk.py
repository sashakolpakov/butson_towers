"""Place orthogonal blocks and protected slabs under a prescribed quaternary triple."""

from functools import cache
from itertools import permutations, product

import numpy as np

from .quaternary_fiber_selection import _word
from .quaternary_matching_extension import QuaternaryRowFamily, _paley_residual
from .quaternary_tail_candidates import _inner, _prefix_rows
from .quaternary_triple_extension import _LOCAL_DONORS, decompose_triple_profile


# Keys give the sixteen native bin counts; the words are exact orthogonal completions
# or partial completions, in lexicographic column-type order.
_JOINED_WITNESSES = {
    "0001020200101201": "0002230221 0020232012 0202032102 0133212200 0312312020 0233110022 0321310202",
    "0001020200102110": "0002231132 0020232311 0202033211 0322012002 0230210202 0203212020 0022310220",
    "0001021110001111": "0012332201 0032210321 0231313102 0203133121 0321031022 0313212013 0130231213",
    "0002011101102100": "0023201231 0102302123 0203132311 0232110032 0220321020 0331213210 0211330202",
    "0011111001011101": "0023312012 0332102120 0203221103 0031230212 0202023311 0220210320 0211303132",
    "0000030300000303": "023120012032 021023230102 002213213013 022301020312 002231231031 002022022200",
    "0000030300001212": "022310031022 002220113313 020321023201 012133133131 022002313113 020123221003",
    "0000030300002121": "032210002202 031312210230 013132202200 020022012032 021320232010 023120020220",
    "0000030300003030": "023120002220 031123210203 012032202301 002202012133 022200230131 032012020321",
    "0000121200001212": "013312002321 021203230021 023131202130 031321023120 002123322001 032113103213",
    "0000121200002121": "023113032201 031022132020 032131120203 023113210023 032311300221 010322213200",
    "0001021201001202": "013313230112 023113012032 020202020220 002321010232 002123032210 021331032012",
    "0001021201002111": "031321001322 020302213012 013312032120 002213013202 002032230211 020132021203",
    "0001021201003020": "023021002022 003123211320 002220023113 002202002231 023103233111 021023020231",
    "0001030200011211": "031302201321 021033223101 003231202102 012331020022 023020211313 003213220120",
    "0001112101002111": "023120001322 032310213012 032113022130 013202013213 003202231021 001322021302",
    "0002012102002101": "032102031022 020312023120 020321201032 011233012331 023120021203 010133233112",
    "0002021101012110": "021320021320 023231110302 022103022103 020213202031 023011330122 000232023121",
    "0002021110101201": "022012003220 021230313021 020321130312 022103132002 000222002132 003032223111",
    "0002021110102110": "022012002023 031132301231 010323211032 022310020231 013120303212 000322022210",
    "0003012011102100": "002213031231 020022130321 022302121003 023220210130 012030322021 032201203311",
    "0011021111001102": "003221002132 033213213110 031232100321 012023012320 031032322101 022301020123",
    "0011021111002011": "033121302120 022103023210 023312110133 002320310212 020220022002 010133230122",
    "0011030110011111": "003213313121 012130032022 032032120131 023123110313 000322132113 021203022200",
    "0011111101102101": "030202320211 033121031132 032220103311 021331022013 010323123131 012133010223",
    "0011121010010202": "022120001332 032310231113 020321133131 002202003122 020123313113 000322021312",
    "0012012012002001": "003022320121 020022103213 021320021023 012033212002 002231301213 023213201130",
    "0101111101011111": "022120001332 002033221102 003213202021 001322002213 020320221310 003231020221",
    "0101111110101111": "020232112030 003213311231 002023132021 021200331022 023210133210 022031020231",
}


def _parity(profile):
    return sum((value % 2) << j for j, value in enumerate(profile))


def _parity_atoms(counts):
    """Select at most ten available atom copies with the required combined parity."""
    spans = {0: ()}
    for atom, _ in decompose_triple_profile(counts):
        mask = _parity(atom)
        if mask not in spans:
            spans.update({key ^ mask: atoms + (atom,) for key, atoms in spans.items()})
    return spans[_parity(counts)]


def _transport_complements(donors):
    complements = {}
    for rows in donors:
        for ref, x, y in permutations(range(3)):
            for sign, a, b in product((1, -1), range(4), range(4)):
                labels = 4*((a + sign*(rows[x] - rows[ref])) % 4) + (b + sign*(rows[y] - rows[ref])) % 4
                profile = tuple(np.bincount(labels, minlength=16))
                if profile not in complements:
                    unused = sign*(rows[3:] - rows[ref]) % 4
                    complements[profile] = (labels, unused)
    return complements


@cache
def _atom_complements():
    """Transport all unused rows of each literal square along with its triple."""
    donors = [np.array([list(map(int, row)) for row in donor], dtype=np.int8)
              for donor in _LOCAL_DONORS]
    return _transport_complements(donors)


@cache
def _joined_complements():
    donors = []
    for counts, words in _JOINED_WITNESSES.items():
        labels = np.repeat(np.arange(16), list(map(int, counts)))
        native = [np.zeros_like(labels), labels//4, labels % 4]
        extra = [list(map(int, row)) for row in words.split()]
        donors.append(np.array(native + extra, dtype=np.int8))
    return _transport_complements(donors)


def _paired_atoms(counts):
    parts = decompose_triple_profile(counts)
    chosen = [atom for atom, copies in parts if copies % 2]
    if len(chosen) == 1 and sum(chosen[0]) == 4:
        spare = next((atom for atom, copies in parts if copies >= 2), None)
        if spare is None:
            return None
        chosen.extend([spare, spare])
    fours = [atom for atom in chosen if sum(atom) == 4]
    rest = [atom for atom in chosen if sum(atom) != 4]
    packed = []
    if len(fours) % 2:
        if rest:
            packed.append((fours.pop(), rest.pop()))
        else:
            packed.append((fours.pop(), fours.pop(), fours.pop()))
    packed.extend(zip(fours[::2], fours[1::2]))
    packed.extend((atom,) for atom in rest)
    return packed


@cache
def _small_donor(width):
    if width == 8:
        return np.array([[2*((i & j).bit_count() % 2) for j in range(8)] for i in range(8)])
    if width == 40 or width == 120:
        left = np.array([[0, 0], [0, 2]]) if width == 40 else _small_donor(6)
        right = _small_donor(20)
        return ((left[:, None, :, None] + right[None, :, None, :]) % 4).reshape(width, width)
    return np.array(_paley_residual(width, width), dtype=np.int8)


def _marked_block(atom):
    """Twelve rows of H_(48/h) tensor the orthogonal complement of an h-site triple."""
    labels, complement = _atom_complements()[atom]
    h = len(labels)
    small = _small_donor(48 // h)
    block = (small[:, None, :, None] + complement[None, :, None, :]) % 4
    return labels, block.reshape(-1, 48)[:12]


def _paired_packet(atoms):
    if len(atoms) == 1:
        return _atom_complements()[atoms[0]]
    if len(atoms) == 2 and all(sum(atom) == 4 for atom in atoms):
        native, extra = [], []
        for atom in atoms:
            labels, rows = _atom_complements()[atom]
            native.append(np.stack([np.zeros_like(labels), labels//4, labels % 4]))
            extra.append(rows[0])
        labels = np.concatenate([4*panel[1]+panel[2] for panel in native])
        differences = np.hstack([native[0], (native[1]+2) % 4])
        extras = [np.concatenate(extra), np.concatenate([extra[0], (extra[1]+2) % 4])]
        return labels, np.vstack([differences, extras])
    profile = tuple(map(sum, zip(*atoms)))
    return _joined_complements()[profile]


def _paired_marked_block(atoms):
    labels, complement = _paired_packet(atoms)
    small = _small_donor(240 // len(labels))
    block = (small[:, None, :, None] + complement[None, :, None, :]) % 4
    return labels, block.reshape(-1, 240)[:120]


def append_triple_bulk_slabs(prefix, outer_donor, slabs, *, paired_atoms=False):
    """Construct independent fourth-root row choices or return None if placement fails.

    Supply a prescribed orthogonal triple, a square t-row Hadamard donor of
    fourth-root exponents, and at least one (frame, witness) slab. A slab of
    even width has one witness perpendicular to all its rows. The horizontal
    union of the slabs must have k orthogonal rows, with 1 <= k <= 12t.
    The prefix width must equal 48t plus their total width. All supplied
    entries are exponents in 0..3, in arbitrary row and column gauges.

    With paired_atoms=True the bulk uses 240t sites and supports 120t
    positions. Four-column atoms are first paired into larger packets.

    The union of the slabs forms one block on which each output row can be
    rotated independently. The placement greedily fits larger slabs first.
    """
    native, n = _prefix_rows(prefix, None, 4)
    if len(native) != 3:
        raise ValueError("expected exactly three orthogonal native rows")
    outer, t = _prefix_rows(outer_donor, None, 1)
    if len(outer) != t:
        raise ValueError("outer donor must be square")
    checked = []
    for local, witness in slabs:
        witness = _word(witness)
        local = tuple(_word(row) for row in local)
        if not witness or len(witness) % 2:
            raise ValueError("each slab needs a nonempty even-width witness")
        if not local or any(len(row) != len(witness) or _inner(row, witness) for row in local):
            raise ValueError("slab rows must match the witness width and be perpendicular to it")
        if checked and len(local) != len(checked[0][0]):
            raise ValueError("all slabs must have the same row count")
        checked.append((local, witness))
    width, roles = (240, 120) if paired_atoms else (48, 12)
    if not checked or not 1 <= len(checked[0][0]) <= roles*t:
        raise ValueError(f"supply protected slabs of common height between 1 and {roles}t")
    if n != width*t + sum(len(witness) for _, witness in checked):
        raise ValueError(f"prefix width must be {width}t plus the protected width")
    joined = [tuple(x for local, _ in checked for x in local[i]) for i in range(len(checked[0][0]))]
    _prefix_rows(joined, None, 1)
    return _place_triple_bulk(native, outer, checked, paired_atoms=paired_atoms)


def _place_triple_bulk(native, outer, slabs, *, paired_atoms=False):
    """Place already verified ingredients in the original physical coordinates."""
    t, n, k = len(outer), len(native[0]), len(slabs[0][0])
    bins = [[] for _ in range(16)]
    for j, (ref, x, y) in enumerate(zip(*native)):
        bins[4*((x-ref) % 4) + (y-ref) % 4].append(j)
    counts = tuple(map(len, bins))
    if paired_atoms:
        width, roles = 240, 120
        packets, make_marked = _paired_atoms(counts), _paired_marked_block
    else:
        width, roles = 48, 12
        packets, make_marked = _parity_atoms(counts), _marked_block
    if packets is None or len(packets) > t:
        return None
    marked = []
    for packet in packets:
        labels, block = make_marked(packet)
        sites = [bins[label].pop() for label in labels]
        marked.append((sites, block, len(labels)))

    protected = []
    for local, witness in sorted(slabs, key=lambda slab: -len(slab[1])):
        group = max(bins, key=len)
        panel_width = len(witness)
        if len(group) < panel_width:
            return None
        sites = group[-panel_width:]
        del group[-panel_width:]
        protected.append((sites, local, witness))

    for sites, _, h in marked:
        for _ in range(width//h - 1):
            group = max(bins, key=len)
            if len(group) < h:
                return None
            sites.extend(group[-h:])
            del group[-h:]

    # After the parity atoms every unused bin is even. All later allocations
    # remove even-sized groups, so ordinary equal-column pairs always fit.
    pairs = iter((a, b) for group in bins for a, b in zip(group[::2], group[1::2]))
    common = np.repeat(_small_donor(roles), width//roles, axis=1)
    native_gauge = np.asarray(native[0], dtype=np.int8)
    outer = np.asarray(outer, dtype=np.int8)
    slot, role = np.divmod(np.arange(k), roles)
    result = np.empty((k, n), dtype=np.int8)
    for j in range(t):
        if j < len(marked):
            sites, block, _ = marked[j]
            phases = native_gauge[sites]
        else:
            sites = [site for _ in range(width//2) for site in next(pairs)]
            phases = native_gauge[sites].copy()
            phases[1::2] += 2
            block = common
        result[:, sites] = (outer[slot, j, None] + block[role] + phases) % 4
    for sites, local, witness in protected:
        result[:, sites] = (np.asarray(local, dtype=np.int8) + native_gauge[sites]
                            - np.asarray(witness, dtype=np.int8)) % 4
    phase_block = tuple(j for sites, _, _ in protected for j in sites)
    return QuaternaryRowFamily(tuple(tuple(map(int, row)) for row in result), (phase_block,))
