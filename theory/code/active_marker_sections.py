"""Independent sign-head sections with active quaternary markers on paired columns."""

from dataclasses import dataclass, field

import numpy as np

from .quaternary_fiber_replacements import _donor, _integer
from .quaternary_fiber_selection import _word
from .quaternary_tail_candidates import _prefix_rows
from .walsh_head_sections import _walsh


def _marker_packet(t):
    # Every diagonal is 1 or -i. For i != j, Z_ij = i*conj(Z_ji).
    z = np.zeros((1, 1), dtype=np.uint8)
    while len(z) < t:
        lower = (1 - z.T) % 4
        z = np.block([[z, z], [lower, (lower + 2) % 4]])
    return z


@dataclass(frozen=True, eq=False)
class ActiveMarkerSections:
    """Prepared native exponent rows and independently selectable marker rows."""

    native: np.ndarray = field(repr=False)
    _tails: np.ndarray = field(repr=False)
    _u_sites: np.ndarray = field(repr=False)
    _v_sites: np.ndarray = field(repr=False)
    _diagonal_after: np.ndarray = field(repr=False)
    _positive_flips: np.ndarray = field(repr=False)
    _variable_phase_sites: np.ndarray = field(repr=False)
    _optional_packets: np.ndarray = field(repr=False)

    @property
    def slot_count(self):
        return len(self._tails)

    @property
    def free_packet_count(self):
        return len(self._optional_packets)

    def row(self, slot, sign_head, packet_phases=None):
        """Return exponents for one row with this ordinary ±1 head.

        Use slots numbered from zero. Each optional whole Walsh packet
        accepts one fourth-root phase in 0..3, defaulting to zero.
        """
        slot = _integer(slot, "slot")
        if not 0 <= slot < self.slot_count:
            raise ValueError("slot outside the prepared range")
        head = np.asarray(sign_head)
        if (head.shape != (len(self.native),) or head.dtype.kind not in "iu"
                or not np.all((head == 1) | (head == -1))):
            raise ValueError("supply one integer sign per head coordinate")
        positive = head == 1
        negative = ~positive
        tail = self._tails[slot].copy()
        markers = np.where(positive, self._u_sites[:, slot], self._v_sites[:, slot])
        tail[markers, 0] = self._diagonal_after[slot]
        tail[self._positive_flips[positive], 0] = 2
        # These packets rotate by i for bit one, keeping their first pair fixed.
        bits = np.concatenate((negative, positive))
        sites = self._variable_phase_sites[bits].ravel()
        tail[sites] = (tail[sites] + 1) % 4
        if packet_phases is not None:
            rotations = _word(packet_phases)
            if len(rotations) != self.free_packet_count:
                raise ValueError("supply one exponent for each free packet")
            phase = np.asarray(rotations, dtype=np.uint8)[:, None, None]
            tail[self._optional_packets] = (tail[self._optional_packets] + phase) % 4
        return np.concatenate((np.asarray(2 * negative, dtype=np.uint8), tail.ravel()))


def prepare_active_marker_sections(head, parity_donor, native_remainder, fill_rows,
                                   slot_count, *, free_packets=0):
    """Build independent slots over a normalized symmetric conference head C+iI.

    All input matrices use exponents 0..3. The parity donor is square of
    order u = 2 mod 4 with at least t+1 rows, where t is the dyadic slot
    count. The first a rows of native_remainder must be orthogonal and real
    (exponents 0,2); each of its columns will be doubled. An a-by-zero
    integer array supplies no additional columns. The first t rows of
    fill_rows must be orthogonal and have the exact width L specified below.

    Write a for the head order, h for the least dyadic integer >= a, and
    r=(a-2)/2. Before appending native_remainder the native panel has
    4at+h(t+u/2)+2a+2h column pairs. Thus N=a+2*(total pairs). With F
    optional packets, set A=(1+3a)t+u/2+2at+Ft, D=2a+r+2. The fill
    width must equal L=N/2-A-Dt, a positive even integer. The public
    rows begin with their specified heads and then list consecutive pairs.
    """
    head = _donor(head, "head")
    a = len(head)
    off_diagonal = ~np.eye(a, dtype=bool)
    if (a % 4 != 2 or not np.array_equal(head, head.T) or np.any(np.diag(head) != 1)
            or np.any(head[off_diagonal] % 2) or np.any(head[0, 1:] != 0)):
        raise ValueError("need a symmetric conference head C+iI with a positive border")
    t = _integer(slot_count, "slot_count")
    optional = _integer(free_packets, "free_packets")
    if t < 2 or t & (t - 1) or optional < 0:
        raise ValueError("need a power-of-two slot count >= 2 and a nonnegative packet count")
    parity = _donor(parity_donor, "parity donor")
    u = len(parity)
    if u % 4 != 2 or u <= t:
        raise ValueError("parity donor must have order 2 mod 4 and at least t+1 rows")
    leftover = np.asarray(native_remainder)
    if leftover.ndim != 2 or len(leftover) < a:
        raise ValueError("native remainder needs at least a rows")
    leftover = leftover[:a]
    if leftover.dtype.kind not in "iu" or not np.all((leftover == 0) | (leftover == 2)):
        raise ValueError("native remainder must use real exponents 0,2")
    signs = 1 - leftover.astype(np.int64)
    if not np.array_equal(signs @ signs.T, leftover.shape[1] * np.eye(a, dtype=np.int64)):
        raise ValueError("selected native remainder rows must be orthogonal")

    r = (a - 2) // 2
    h = 1 << (a - 1).bit_length()
    U = np.where(head == 1, 0, head).astype(np.uint8)
    V = np.where(head == 1, 2, head).astype(np.uint8)
    active = np.tile(np.column_stack((U, V, (U + 2) % 4, (V + 2) % 4)), (1, t))
    walsh_head = _walsh(a, h)
    constant_sites = active.shape[1] + h * np.arange(t + u // 2)
    constants = np.tile(walsh_head, (1, len(constant_sites)))
    flip_start = active.shape[1] + constants.shape[1]
    positive_flips = flip_start + a + np.arange(a)
    fixed_start = flip_start + 2 * a
    fixed_flips = np.r_[fixed_start + np.arange(r // 2), fixed_start + h + np.arange(r // 2)]
    left = walsh_head.copy()
    left[0] = 2
    right = (walsh_head + 2) % 4
    right[0] = 2
    meta = np.column_stack((active, constants, U, V, left, right, leftover.astype(np.uint8)))
    pair_count = meta.shape[1]
    width = a + 2 * pair_count
    deleted_packets = 2 * a + r + 2
    occupied = (1 + 5 * a + optional) * t + u // 2
    fill_width = width // 2 - occupied - deleted_packets * t
    fill = np.asarray(fill_rows)
    if (fill_width < t or fill_width % 2 or fill.ndim != 2 or len(fill) < t
            or fill.shape[1] != fill_width):
        raise ValueError(f"need t orthogonal fill rows at positive even width L={fill_width}")
    fill, _ = _prefix_rows(fill[:t], fill_width)
    fill = np.array(fill, dtype=np.uint8)
    fill = (fill - fill[:, :1]) % 4

    # Locations are indices of physical pairs. Their two ordered legs
    # carry (z,-z), except at explicitly changed markers and parity sites.
    tails = np.zeros((t, pair_count, 2), dtype=np.uint8)
    tails[:, :, 1] = 2
    used = np.zeros(pair_count, dtype=bool)

    def install(sites, phases):
        tails[:, sites, 0] = phases
        tails[:, sites, 1] = (phases + 2) % 4
        used[sites] = True

    slots = np.arange(t)
    z = _marker_packet(t)
    diagonal_after = np.where(np.diag(z) == 0, 1, 2).astype(np.uint8)
    u_sites = np.arange(a)[:, None] + 4 * a * slots
    v_sites = u_sites + a
    for positive, negative in zip(u_sites, v_sites):
        install(positive, z)
        install(negative, z)
        permanent = positive + 2 * a
        install(permanent, z)
        tails[slots, permanent, 0] = diagonal_after
    permanent = constant_sites[:t]
    install(permanent, z)
    tails[slots, permanent, 0] = diagonal_after

    parity_sites = constant_sites[t:]
    normalized = (parity[1:t + 1] - parity[:1]) % 4
    tails[:, parity_sites, :] = normalized.reshape(t, -1, 2)
    tails[:, fixed_flips, 0] = 2
    used[np.r_[parity_sites, positive_flips, fixed_flips]] = True
    available = np.flatnonzero(~used)
    walsh = _walsh(t, t)
    cut = (2 * a + optional) * t
    end = cut + deleted_packets * (t - 1)
    if end + fill_width - 1 > len(available):
        raise ValueError("not enough unreserved column pairs for the fill packets")
    complete = available[:cut].reshape(-1, t)
    for sites in complete:
        install(sites, walsh)
    for sites in available[cut:end].reshape(deleted_packets, t - 1):
        install(sites, walsh[:, 1:])
    install(available[end:end + fill_width - 1], fill[:, 1:])

    native = np.column_stack((head, np.repeat(meta, 2, axis=1)))
    for matrix in (native, tails, u_sites, v_sites, diagonal_after, positive_flips, complete):
        matrix.setflags(write=False)
    return ActiveMarkerSections(native, tails, u_sites, v_sites, diagonal_after,
                                positive_flips, complete[:2 * a, 1:], complete[2 * a:])
