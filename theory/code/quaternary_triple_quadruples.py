"""Group the columns of a prescribed quaternary triple into orthogonal blocks."""

from collections.abc import Sequence
from functools import cache
from operator import index

import numpy as np

from .quaternary_triple_bulk import _atom_complements, _paired_packet, _transport_complements
from .quaternary_triple_extension import _LOCAL_DONORS, decompose_triple_profile


BLOCK_WIDTH = 10080
BLOCK_HEIGHT = 6300
PADDED_WIDTH = 20160
PADDED_HEIGHT = 13440
PANEL_COUNTS = (41, 61, 73, 89, 97, 137)

# Each key encodes the sixteen native counts. Columns of the witness are sorted by type.
_ENLARGED = {
    "0000030300000303": "023120012032 021023230102 002213213013 022301020312 002231231031 002022022200 021203032120 020321202310",
    "0000030300001212": "022310031022 002220113313 020321023201 012133133131 022002313113 020123221003 032131311331 020202102320",
    "0000030300002121": "032210002202 031312210230 013132202200 020022012032 021320232010 023120020220 002202022020 022002130312",
    "0000030300003030": "023120002220 031123210203 012032202301 002202012133 022200230131 032012020321 021320022002 020202131313",
    "0000121200001212": "013312002321 021203230021 023131202130 031321023120 002123322001 032113103213 030221131302 013312220103",
    "0000121200002121": "023113032201 031022132020 032131120203 023113210023 032311300221 010322213200 031202312002 013231023021",
    "0001021201001202": "013313230112 023113012032 020202020220 002321010232 002123032210 021331032012 000322212020 033131231131",
    "0001021201003020": "023021002022 003123211320 002220023113 002202002231 023103233111 021023020231 020202021313 031331213311",
    "0002012102002101": "032102031022 020312023120 020321201032 011233012331 023120021203 010133233112 022013202310 033202210201",
    "0002021110101201": "022012003220 021230313021 020321130312 022103132002 000222002132 003032223111 020313221130 023131311203",
    "0002021110102110": "022012002023 031132301231 010323211032 022310020231 013120303212 000322022210 020202133102 032331213011",
    "0003012011102100": "002213031231 020022130321 022302121003 023220210130 012030322021 032201203311 021013313202 031321002123",
    "0011030110011111": "003213313121 012130032022 032032120131 023123110313 000322132113 021203022200 031231300212 023011331220",
    "0011111101102101": "030202320211 033121031132 032220103311 021331022013 010323123131 012133010223 032313211103 013103232012",
    "0012012012002001": "003022320121 020022103213 021320021023 012033212002 002231301213 023213201130 023231120301 031202013132",
    "0003021110202200": "03203212020131 00201232302210 02321321103130 03222103102002 02002120033212 02113300222200 01220130310232 01130332123012 00232020121320 02313022311013",
    "0012021111102101": "03132201022002 00213230212200 02312021302013 02113303210022 01310232031132 03323113131311 02130131230213 03111320033221 01231033122020 03331322210101",
    "0012021111103010": "02010323201312 01201330222200 02020231020220 02331110331132 02133201213002 00223021021302 02212032100133 03032023123111 00302232311021 00221203003212",
    "0012112011102101": "03221310312020 02310120330221 03032123102210 02020332123011 02002200322102 03223131210103 03203212131031 01130320121233 01201232003123 01332311200312",
    "0111111111101102": "02032101333121 03221310130321 01313321310220 02321312002103 02003313221012 02203121132300 01101333202231 03223103211130 00312133031212 00123331123102",
}

# Here the order is the literal six-site donor repeated three times.
_THREE_SIX = (
    "001030123232230211",
    "010321133102212033",
    "010003332320212112",
    "002310212013320132",
    "020223202100331311",
    "003123220301022120",
    "032321300033112211",
    "032120331211210303",
    "023110010223232031",
    "012022102321003331",
    "001202210021232303",
    "023301201231130123",
)


# The eight native sites are each repeated three consecutive times.
_THREE_EIGHT = (
    "000222000222222000000222",
    "000222333111000222111333",
    "111333333000222222000111",
    "022311200313311022020331",
    "022133202131131002002331",
    "020133220311313200022311",
    "002313202113313200202131",
    "002311200331133202022113",
    "002331022131313002220311",
    "002113020313133022202311",
    "022131200133113220200313",
    "022331022311113020002133",
    "002131020133331220022131",
    "020331220113331002202113",
    "022313022113131200020313",
    "002133202311331020220113",
)


@cache
def _enlarged_complements():
    donors = []
    for profile, words in _ENLARGED.items():
        labels = np.repeat(np.arange(16), list(map(int, profile)))
        native = [np.zeros_like(labels), labels//4, labels % 4]
        donors.append(np.array(native + [list(map(int, row)) for row in words.split()],
                               dtype=np.int8))
    native = [s*3 for s in _LOCAL_DONORS[2][:3]]
    donors.append(np.array([list(map(int, word)) for word in (*native, *_THREE_SIX)],
                           dtype=np.int8))
    native = [np.repeat(list(map(int,s)),3) for s in _LOCAL_DONORS[3][:3]]
    donors.append(np.array(native+[list(map(int,s)) for s in _THREE_EIGHT],dtype=np.int8))
    return _transport_complements(donors)


def _packet_rows(packet):
    if len(packet) == 1 or sorted(map(sum, packet)) in ([4,4],[4,6]):
        return _paired_packet(packet)
    if len(packet)==2 and sum(packet[0])==sum(packet[1]):
        blocks = [_atom_complements()[atom] for atom in packet]
        labels = np.concatenate([lab for lab, _ in blocks])
        natives = [np.stack([np.zeros_like(lab), lab//4, lab % 4]) for lab,_ in blocks]
        a,b = (extra for _, extra in blocks)
        return labels, np.vstack([np.hstack([natives[0], (natives[1]+2) % 4]),
                                  np.hstack([a,b]), np.hstack([a,(b+2) % 4])])
    if len(packet)==4:
        labels, extra = _atom_complements()[packet[0]]
        donor = np.vstack([np.zeros_like(labels),labels//4,labels%4,extra])
        walsh = np.array([[2*((r&j).bit_count()%2) for j in range(4)] for r in range(4)])
        rows = ((walsh[:,None,:,None]+donor[None,:,None,:])%4).reshape(16,16)
        return np.tile(labels,4),rows[3:]
    return _enlarged_complements()[tuple(map(sum, zip(*packet)))]


def _quadruple_packets(counts):
    """Select at most 196 atomic copies and leave every native count divisible by four."""
    parts = decompose_triple_profile(counts)
    bins = {4: [], 6: [], 8: []}
    for atom, multiplicity in parts:
        bins[sum(atom)].extend([atom]*(multiplicity % 4))
    fours, sixes, eights = (bins[h] for h in (4,6,8))
    packets = []
    if len(fours) % 2 and len(sixes) % 2:
        packets.append((fours.pop(), sixes.pop()))
    elif len(fours) % 2 or len(sixes) % 2:
        lone = (fours if len(fours) % 2 else sixes).pop()
        if eights:
            packets.append((lone, eights.pop()))
        else:
            spare = next((atom for atom, multiplicity in parts if multiplicity >= 4), None)
            if spare is None:
                return None
            packets.append((lone,spare))
            if sum(spare) == 8:
                eights.extend([spare]*3)
            else:
                packets.append((spare,)*3)
    packets.extend(zip(fours[::2],fours[1::2]))
    packets.extend(zip(sixes[::2],sixes[1::2]))
    packets.extend((atom,) for atom in eights)
    return packets


def _padded_packets(counts):
    """Use copies of a frequent profile to give every local packet density at least 2/3."""
    parts = decompose_triple_profile(counts)
    atoms = [a for a, count in parts for _ in range(count % 4)]
    if not atoms:
        return []
    spare, copies = max(parts, key=lambda item: item[1] - item[1] % 4)
    width = sum(spare)
    packets, used = [], 0
    for atom in atoms:
        need = 2 if width==4 and sum(atom)==4 else 1
        packets.append((atom,)+(spare,)*need)
        used += need
    small, large = (3, 4) if width == 4 else (2, 3)
    available = copies - copies % 4
    minimum = 4 * ((used + 3) // 4)
    for take in range(minimum, min(available, used + 12) + 1, 4):
        leftover = take - used
        for large_groups in range(leftover // large + 1):
            remainder = leftover - large_groups * large
            if remainder % small == 0:
                packets.extend([(spare,) * large] * large_groups)
                packets.extend([(spare,) * small] * (remainder // small))
                return packets
    return None


def _sites_for_blocks(native, t, q, a, *, padded=False):
    bins = [[] for _ in range(16)]
    for j, (ref,x,y) in enumerate(zip(*native)):
        bins[4*((x-ref)%4)+(y-ref)%4].append(j)
    block_width = PADDED_WIDTH if padded else BLOCK_WIDTH
    select_packets = _padded_packets if padded else _quadruple_packets
    packets = select_packets(tuple(map(len, bins)))
    if packets is None or len(packets) > t:
        return None
    sites, local, odd = [], [], []
    for j, packet in enumerate(packets):
        labels, extra = _packet_rows(packet)
        sites.append([bins[b].pop() for b in labels])
        local.append(extra)
        if len(labels) % 4 == 2:
            odd.append(j)

    def reserve(length):
        largest = max(bins,key=len)
        if len(largest) < length:
            return None
        assigned = largest[-length:]
        del largest[-length:]
        return assigned

    # All counts are multiples of four. If a is two modulo four, take
    # one further homogeneous group from an odd-half-width packet with
    # the unpaired panel, so their total width is zero modulo four.
    special = odd.pop() if a % 4 == 2 else None
    extra = 0 if special is None else local[special].shape[1]
    group = reserve(a+extra)
    if group is None:
        return None
    panels = [group[:a]]
    if special is not None:
        sites[special].extend(group[a:])
    for _ in range(q//2):
        group = reserve(2*a)
        if group is None:
            return None
        panels.extend([group[:a],group[a:]])

    for first, second in zip(odd[::2],odd[1::2]):
        size = local[first].shape[1]
        group = reserve(size+local[second].shape[1])
        if group is None:
            return None
        sites[first].extend(group[:size])
        sites[second].extend(group[size:])
    for marked, words in zip(sites,local):
        h = words.shape[1]
        group_size = h if h % 4 == 0 else 2*h
        while len(marked) < block_width:
            group = reserve(group_size)
            if group is None:
                return None
            marked.extend(group)

    # Flatten each remaining homogeneous bin. Its entire length is a
    # multiple of four, so every consecutive quadruple is homogeneous.
    ordinary = [j for group in bins for j in group]
    sites.extend(ordinary[j:j+block_width] for j in range(0,len(ordinary),block_width))
    return np.asarray(sites), np.asarray(panels), local


@cache
def _characters(p):
    exponents = np.full(p,2,dtype=np.int8)
    residues = np.arange(1,p,dtype=np.int64)
    exponents[residues*residues % p] = 0
    return exponents


def _paley_row(p, row):
    symmetric = p % 4 == 1
    result = np.empty(p+1, dtype=np.int8)
    if row == 0:
        result.fill(0)
        result[0] = int(symmetric)
    else:
        result[0] = 0 if symmetric else 2
        result[1:] = np.roll(_characters(p),row-1)
        result[row] = int(symmetric)
    return result


@cache
def _real_fixed_row(width, row):
    # These are the only fixed outer factors in the marked/ordinary blocks.
    base = {1260:1260, 1008:252, 840:840, 720:720, 560:140, 2520:1260,
            2016:252, 1680:840, 1440:720, 1120:140, 5040:1260}[width]
    walsh_index, paley_index = divmod(row,base)
    signs = np.array([2*((walsh_index & j).bit_count()%2) for j in range(width//base)],
                     dtype=np.int8)
    return ((signs[:,None]+_paley_row(base-1,paley_index)) % 4).ravel()


class _QuadrupleRows(Sequence):
    """Indexed literal rows. Keep the placement and generate one requested row at a time."""

    def __init__(self, native, outer, q, a, groups, placement):
        self.sites, self.panels, self.local = placement
        self.block_width = self.sites.shape[1]
        self.block_height = PADDED_HEIGHT if self.block_width==PADDED_WIDTH else BLOCK_HEIGHT
        self.gauge = np.asarray(native[0],dtype=np.int8)
        self.outer = np.asarray(outer,dtype=np.int8)
        self.groups, self.roles = groups,q-1
        from .quaternary_matching_extension import _real_donor_rows
        role_order = q-1
        base = {40:20, 60:60, 72:72, 88:44, 96:24, 136:68}[role_order]
        piece = np.asarray(_real_donor_rows(base,base),dtype=np.int8)
        m = role_order//base
        walsh = np.array([[2*((r&c).bit_count()%2) for c in range(m)] for r in range(m)])
        self.signs = ((walsh[:,None,:,None]+piece[None,:,None,:]) % 4).reshape(role_order,role_order)
        self.prime = a-1
        self.witness = _paley_row(self.prime,a-1)
        self.ordinary = np.array([[0,2,0,2],[0,0,2,2],[0,2,2,0]],dtype=np.int8)

    def __len__(self):
        return min(self.block_height*len(self.outer),len(self.panels)*self.roles*self.groups)

    def __getitem__(self, position):
        if isinstance(position,slice):
            return tuple(self[j] for j in range(*position.indices(len(self))))
        position = index(position)
        if position < 0:
            position += len(self)
        if not 0 <= position < len(self):
            raise IndexError("row position out of range")
        result = self.gauge.copy()
        layer, role = divmod(position,self.block_height)
        for j, sites in enumerate(self.sites):
            words = self.local[j] if j < len(self.local) else self.ordinary
            r,v = divmod(role,len(words))
            outer = _real_fixed_row(self.block_width//words.shape[1],r)
            block = (outer[:,None]+words[v]).ravel()
            result[sites] += self.outer[layer,j] + block
        group, role = divmod(position,self.roles)
        distinguished, within = divmod(group,self.groups)
        start = distinguished*self.groups
        for j, sites in enumerate(self.panels):
            if j == distinguished:
                label,phase = start+within*self.roles+role,0
            else:
                label = start+within+(self.roles-1)*self.groups*(j<distinguished)
                phase = self.signs[role, j if j<distinguished else j-1]
            result[sites] += _paley_row(self.prime,label) - self.witness + phase
        return tuple(map(int,result % 4))


def _place_quadruple_bulk(native, outer, q, a, groups, *, padded=False):
    from .quaternary_matching_extension import PrimePanelRowFamily
    placement = _sites_for_blocks(native,len(outer),q,a,padded=padded)
    if placement is None:
        return None
    rows = _QuadrupleRows(native,outer,q,a,groups,placement)
    sites = tuple(map(int,rows.panels.ravel()))
    return PrimePanelRowFamily(rows,(sites,),a,(q-1)*groups)

