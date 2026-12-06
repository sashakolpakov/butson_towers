"""Construct reciprocal row pairs and interpolate a whole mixed conference square."""

from operator import index

from sympy import Matrix

from .mixed_conference_completion import _EXPONENT, _UNITS, _exponents
from .quaternary_tail_candidates import _inner


_PAIR_SUMS = frozenset(x + y for x in _UNITS for y in _UNITS)


def _gaussian_even(z):
    real, imag = z.as_real_imag()
    return bool(real.is_Integer and imag.is_Integer and (real - imag) % 2 == 0)


def _orthogonal_choices(pools):
    chosen = []
    unresolved = [iter(pools[0])]
    while unresolved:
        for row in unresolved[-1]:
            if all(not _inner(row, earlier) for earlier in chosen):
                if len(unresolved) == len(pools):
                    yield (*chosen, row)
                else:
                    chosen.append(row)
                    unresolved.append(iter(pools[len(chosen)]))
                    break
        else:
            unresolved.pop()
            if chosen:
                chosen.pop()


class MixedConferencePairs:
    """Work with the h opposed head pairs of a verified MixedConferenceFrame.

    Row exponents use the frame's physical gauge. The rows over one basis
    of the omitted Hadamard columns determine all 2h outside rows.
    """

    def __init__(self, frame):
        self.frame = frame
        self.h = frame._h
        plus = frame._b[:, :self.h].T
        minus = frame._b[:, self.h:].T
        self._sums = (plus + minus).row_join(frame._sums.T)
        self._minimum = plus.row_join(
            (frame._scores[:self.h, :] * frame._b / (2*self.h)).expand())
        self._v = frame._v

    def _index(self, c):
        c = index(c)
        if not 0 <= c < self.h:
            raise ValueError("pair index must be in range(h)")
        return c

    def pair_sum_possible(self, c):
        """Whether each coordinate of the forced sum is a sum of two roots."""
        return all(z in _PAIR_SUMS for z in self._sums.row(self._index(c)))

    def row_pairs(self, c):
        """Yield all reciprocal flat pairs at c, enumerating only its plus head."""
        c = self._index(c)
        total = self._sums.row(c)
        if self.pair_sum_possible(c):
            for plus in self.frame.row_candidates(c):
                minus = tuple(_EXPONENT[z-_UNITS[x]] for z, x in zip(total, plus))
                yield plus, minus

    def _interpolation(self, basis):
        if basis is None:
            basis = self._v.rref()[1]
        basis = tuple(self._index(c) for c in basis)
        if len(basis) != self._v.rows or not self._v[:,basis].det():
            raise ValueError("basis must index a nonsingular square of omitted columns")
        weights = self._v[:,basis].inv() * self._v
        offsets = (self._minimum - weights.T*self._minimum[basis,:]).expand()
        return basis, weights, offsets

    def integral_propagation(self, basis=None):
        """True if every orthogonal choice on this basis gives a whole square.

        This tests the sufficient integer interpolation criterion. The basis
        choices may themselves fail to exist.
        """
        _, weights, offsets = self._interpolation(basis)
        return (all(self.pair_sum_possible(c) for c in range(self.h))
                and all(w.is_Integer for w in weights)
                and all(_gaussian_even(z) for z in offsets))

    def completions(self, basis=None):
        """Yield every square in canonical head order, or yield none.

        Enumerates only the v specified plus pools. Distinct compatible choices
        produce distinct output squares. All arithmetic is exact.
        """
        basis, weights, offsets = self._interpolation(basis)
        if not all(self.pair_sum_possible(c) for c in range(self.h)):
            return
        pools = [tuple(self.frame.row_candidates(c)) for c in basis]
        if not all(pools):
            return
        for chosen in _orthogonal_choices(pools):
            pivots = Matrix([[_UNITS[x] for x in row] for row in chosen])
            plus = (offsets + weights.T*pivots).expand()
            if all(z in _EXPONENT for z in plus):
                yield self.frame.native_rows + _exponents(plus) + _exponents(self._sums-plus)
