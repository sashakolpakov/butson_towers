"""Certify uniform row choices on the mandatory heads of a mixed conference frame."""

from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from itertools import combinations
from operator import index

import numpy as np

from .quaternary_pair_resampling import quarter_section, sample_conflict_free
from .quaternary_simplex_completion import _check_rows, complete_quaternary_last_three
from .quaternary_tail_candidates import _inner


@dataclass(frozen=True)
class MixedHeadCertificate:
    positions: tuple
    domains: tuple
    expected_conflicts: tuple
    fixed_position: int | None

    @property
    def expected_redraws_bound(self):
        """Bound conditional on these domains, including any pinned row."""
        return 2*sum(self.expected_conflicts, Fraction())


class MixedHeadPools:
    """Materialize mandatory row lists for a MixedConferenceFrame.

    Up to three specified head indices may be omitted entirely, saving their
    enumeration. Other heads can also be omitted by the certificate, up to
    three in total. A materialized empty list rules out any completion.
    An omitted list is unknown. All labels in certificate.domains index rows.
    """

    def __init__(self, frame, *, omit=()):
        self.frame = frame
        count = len(frame.head_lines)
        omitted = tuple(map(index, omit))
        if (len(omitted)>3 or len(set(omitted)) != len(omitted)
                or any(j<0 or j>=count for j in omitted)):
            raise ValueError("omit at most three distinct in-range head indices")
        self.omitted = tuple(sorted(omitted))
        rows, domains = [], []
        for j in range(count):
            start = len(rows)
            if j not in omitted:
                rows.extend(frame.row_candidates(j))
            domains.append(tuple(range(start,len(rows))))
        self.rows, self.domains = tuple(rows), tuple(domains)
        self.empty_heads = tuple(j for j,d in enumerate(domains) if not d and j not in omitted)
        self._certificates = {}

    @cached_property
    def _conflicts(self):
        masks = [0]*len(self.rows)
        for left,right in combinations(self.domains, 2):
            for i in left:
                for j in right:
                    if _inner(self.rows[i], self.rows[j]):
                        masks[i] |= 1 << j
                        masks[j] |= 1 << i
        return tuple(masks)

    def _risk(self, left, right):
        mask = sum(1 << j for j in right)
        count = sum((self._conflicts[i] & mask).bit_count() for i in left)
        return Fraction(count,len(left)*len(right))

    @cached_property
    def pair_probabilities(self):
        """Unpinned uniform conflict probabilities; absent/empty domains have None entries."""
        count = len(self.domains)
        table = [[None]*count for _ in range(count)]
        for i,a in enumerate(self.domains):
            if a:
                table[i][i] = Fraction()
                for j in range(i):
                    if self.domains[j]:
                        table[j][i] = table[i][j] = self._risk(a,self.domains[j])
        return tuple(map(tuple,table))

    def quarter_certificate(self, *, pin_one=True):
        """Find at least b−3 heads with incident conflict sums at most 1/4.

        Try the original independent domains, then optionally fix a single
        row and restrict each remaining domain to rows perpendicular to it.
        A failed sufficient test leaves the frame undecided unless empty_heads
        identifies an empty exhaustive list.
        """
        if self.empty_heads:
            return None
        if pin_one in self._certificates:
            return self._certificates[pin_one]
        if False not in self._certificates:
            positions = {d:i for i,d in enumerate(self.domains) if d}
            def original_risk(a,b):
                return self.pair_probabilities[positions[a]][positions[b]]
            result = quarter_section(self.domains, original_risk)
            self._certificates[False] = None if result is None else MixedHeadCertificate(*result,None)
        initial = self._certificates[False]
        if initial is not None or not pin_one:
            return initial
        for j, pool in enumerate(self.domains):
            for chosen in pool:
                bad = self._conflicts[chosen]
                conditioned = tuple((chosen,) if i==j else tuple(k for k in domain if not (bad >> k) & 1)
                                    for i,domain in enumerate(self.domains))
                if any(original and not reduced for original,reduced in zip(self.domains,conditioned)):
                    continue
                result = quarter_section(conditioned,self._risk,j)
                if result is not None:
                    cert = MixedHeadCertificate(*result,j)
                    self._certificates[True] = cert
                    return cert
        self._certificates[True] = None
        return None

    def sample_square(self, *, seed=None, pin_one=True):
        """Return (certificate, pair redraws, full square in canonical head order), or None.

        For a certificate on k positions, independent uniform draws in its
        domains followed by pair redraws terminate almost surely. Expected
        redraws are at most certificate.expected_redraws_bound <= k/2.
        These probabilities are conditional on the tested lists and pin.
        """
        cert = self.quarter_certificate(pin_one=pin_one)
        if cert is None:
            return None
        chosen, redraws = sample_conflict_free(cert.domains,
            lambda i,j: bool((self._conflicts[i] >> j) & 1), seed=seed)
        native = self.frame.native_rows
        selected = tuple(self.rows[i] for i in chosen)
        heads = self.frame.head_lines
        needed = len(heads)-len(chosen)
        terminal = ()
        if needed:
            finished = complete_quaternary_last_three(native+selected)
            if finished is None:
                raise ArithmeticError("the terminal mixed frame did not complete")
            terminal = tuple(tuple(map(int,row)) for row in finished[-needed:])
        by_head = {tuple((e-head[0]) % 4 for e in head):j for j,head in enumerate(heads)}
        ordered = [None]*len(heads)
        for row in selected+terminal:
            key = tuple((e-row[0]) % 4 for e in row[:len(heads[0])])
            j = by_head.get(key)
            if j is None or ordered[j] is not None:
                raise ArithmeticError("a completed row has an unknown or repeated mandatory head")
            shift = heads[j][0]-row[0]
            ordered[j] = tuple((e+shift) % 4 for e in row)
        square = native+tuple(ordered)
        _check_rows(np.asarray(square,dtype=np.int64), "completed mixed frame")
        return cert, redraws, square
