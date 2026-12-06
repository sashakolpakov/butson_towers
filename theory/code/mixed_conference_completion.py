"""List possible next rows and complete a conference frame with a paired real tail."""

from functools import cached_property
from itertools import islice
from operator import index

from sympy import I, Matrix, Rational, eye, kronecker_product, zeros

from .odd_pivot_completion import _sign_matrix
from .quaternary_simplex_completion import forced_adjacent_rows
from .quaternary_tail_candidates import select_binary_section


_UNITS = (1, I, -1, -I)
_EXPONENT = dict(zip(_UNITS, range(4)))
_OPTION_COST = {1: 0, 2: 1, 4: 2}


def _unit_assignments(center, options, lower, pivots, budget):
    """List assignments whose minimum squared correction fits the exact budget.

    On the selected sites the orthogonal projection onto the free space
    has Gram matrix lower * diag(pivots) * lower.T, with unit diagonal in
    lower. Each fixed value changes the prediction for the remaining sites.
    """
    size = len(options)
    def extensions(site, differences, remaining):
        prediction = center[site] + sum(lower[site,j]*d for j,d in enumerate(differences))
        candidates = []
        for value in options[site]:
            difference = (value - prediction).expand()
            real, imag = difference.as_real_imag()
            cost = (real**2 + imag**2)/pivots[site]
            if cost <= remaining:
                candidates.append((cost, value, difference))
        for cost, value, difference in sorted(candidates, key=lambda item: item[0]):
            yield value, difference, remaining-cost

    # A quadrant can contain more pivots than the Python recursion limit.
    values, differences = [], []
    stack = [extensions(0, differences, budget)]
    while stack:
        choice = next(stack[-1], None)
        if choice is None:
            stack.pop()
            if values:
                values.pop()
                differences.pop()
            continue
        value, difference, remaining = choice
        if len(values)+1 == size:
            yield (*values, value)
        else:
            values.append(value)
            differences.append(difference)
            stack.append(extensions(len(values), differences, remaining))


def _exponents(matrix):
    return tuple(tuple(_EXPONENT[x] for x in matrix.row(j)) for j in range(matrix.rows))


class MixedConferenceFrame:
    """Use the literal native ordering [C+iI | B], with B=[[H,H],[H_D,-H_D]].

    C is a symmetric sign conference matrix with zero diagonal. H is a
    real sign Hadamard matrix. doubled lists the distinct row indices of
    H used in the lower part of B, in order. At least one such row and
    one omission are required. The resulting total width must be 2 mod 4.
    Returned rows are powers of i encoded by 0,1,2,3.
    """

    def __init__(self, conference, hadamard, doubled):
        c, hmat = Matrix(conference), _sign_matrix(hadamard)
        a, h = c.rows, hmat.rows
        labels = tuple(index(i) for i in doubled)
        if h < 2 or h % 2 or hmat.cols != h or hmat * hmat.T != h * eye(h):
            raise ValueError("H must be a real Hadamard matrix of even order")
        if not 0 < len(labels) < h or len(set(labels)) != len(labels) or any(
                j < 0 or j >= h for j in labels):
            raise ValueError("doubled must be distinct indices of a nonempty proper subset")
        if a != h + len(labels) or c.cols != a or (a+2*h) % 4 != 2:
            raise ValueError("the conference order must be h+len(doubled) and the width 2 mod 4")
        if c != c.T or any(c[i,i] != 0 for i in range(a)) or any(
                c[i,j] not in (-1,1) or not c[i,j].is_Integer
                for i in range(a) for j in range(i)) or c*c.T != (a-1)*eye(a):
            raise ValueError("C must be an exact symmetric sign conference matrix")
        k = hmat[labels,:]
        b = hmat.row_join(hmat).col_join(k.row_join(-k))
        self._a, self._h = a, h
        self._k, self._b = k, b
        used = set(labels)
        self._v = hmat[[j for j in range(h) if j not in used],:]
        self._native = (c+I*eye(a)).row_join(b)
        # Every canonical prospective head is one column of B.
        self._scores = (-b.T * (c-I*eye(a))).expand()
        self._sums = (self._scores[:,:h] * hmat / h).expand()

    @cached_property
    def native_rows(self):
        return _exponents(self._native)

    @cached_property
    def head_lines(self):
        """All possible next heads up to scalar, in physical tail-column order."""
        return _exponents(self._b.T)

    @cached_property
    def partner_score_obstruction(self):
        """First (pair, native axis, absolute doubled score, allowed maximum), or None."""
        h = self._h
        for c in range(h):
            for p in range(self._a):
                score = abs((self._scores[c,p]+self._scores[c+h,p]).as_real_imag()[0])
                maximum = self._a if p < h else self._a-2
                if score > maximum:
                    return c, p, score, maximum
        return None

    def _minimum_basis(self, costs):
        """Greedy minimum-cost column basis of the omitted Hadamard rows."""
        order = sorted(range(self._h), key=costs.__getitem__)
        pivots = self._v[:,order].rref()[1]
        return tuple(order[j] for j in pivots)

    def _interpolate(self, free, rhs):
        """Return offset and slope: z = offset + slope*z[free] solves Kz=rhs."""
        slope = self._v.T * self._v[:,free].T.inv()
        particular = self._k.T * rhs / self._h
        return (particular - slope*particular[free,:]).expand(), slope

    def _coordinate_factors(self, sites):
        basis = self._v[:,sites]
        return (basis.T*basis/self._h).LDLdecomposition(hermitian=False)

    @cached_property
    def _omitted_gram(self):
        return self._v.T*self._v

    @property
    def _first_round_certified(self):
        return self._v.rows**2*(self._a+2*self._h) < 2*self._h**2

    @cached_property
    def rounding_certified(self):
        """Whether two rounds of nearest-unit prediction exhaust every head list."""
        if self._first_round_certified:
            return True
        h, v = self._h, self._v.rows
        errors = v*(self._a+2*h)//(2*h)
        coherence = max(abs(self._omitted_gram[i,j]) for i in range(h) for j in range(i))
        return errors == 0 or 8*(v+(errors-1)*coherence)**2 < h**2

    def _round_twice(self, center, options):
        def nearest(values):
            entries = []
            for x, pool in zip(values, options):
                real, imag = x.as_real_imag()
                scores = dict(zip(_UNITS, (real, imag, -real, -imag)))
                entries.append(max(pool, key=scores.__getitem__))
            return Matrix([entries])
        first = nearest(center)
        if self._first_round_certified:
            return first
        corrected = center + (first-center)*self._omitted_gram/self._h
        return nearest(corrected.expand())

    def row_candidates(self, head_index):
        """Yield every compatible row in this head gauge within its squared-norm budget.

        With v omitted rows the exhaustive search costs at most 4^v trials,
        and exp(O((1+v^2/h) log h)) including polynomial overhead.
        Iterate over all head indices to exhaust every eligible row up to scalar.
        """
        h = self._h
        j = index(head_index)
        if not 0 <= j < 2*h:
            raise ValueError("head_index is outside the physical tail-column range")
        totals = self._sums.row(j)
        options = [tuple(z for z in _UNITS if total-z in _EXPONENT) for total in totals]
        if not all(options):
            return
        rhs = (self._scores[j,h:].T + self._k*totals.T)/2
        center = (self._scores[j,:]*self._b[:,:h]/(2*h)).expand()
        if self.rounding_certified:
            first = self._round_twice(center, options)
            if (self._k*first.T-rhs).expand().is_zero_matrix:
                yield self.head_lines[j] + _exponents(first.row_join(totals-first))[0]
            return
        free = self._minimum_basis([_OPTION_COST[len(opts)] for opts in options])
        offset, slope = self._interpolate(free, rhs)
        lower, diagonal = self._coordinate_factors(free)
        budget = Rational(self._v.rows*(self._a+2*h), 4*h)
        for assignment in _unit_assignments(
                center[:,free], [options[t] for t in free], lower, diagonal.diagonal(), budget):
            first = list((offset + slope*Matrix(assignment)).expand())
            if all(z in options[t] for t,z in enumerate(first)):
                second = [total-z for total,z in zip(totals, first)]
                yield self.head_lines[j] + tuple(_EXPONENT[z] for z in first+second)

    def _binary_completion(self):
        """Use the last-three theorem if enough exhaustive lists have size at most two."""
        short = []
        for j in range(2*self._h):
            sample = tuple(islice(self.row_candidates(j), 3))
            if not sample:
                return True, None
            if len(sample) <= 2:
                short.append(sample)
            if len(short) == 2*self._h-3:
                rows = select_binary_section(short)
                if rows is None:
                    return True, None
                last = forced_adjacent_rows(self.native_rows + rows)
                if len(last) != 3:
                    raise ArithmeticError("three missing rows were not recovered")
                # The forced heads register the three returned lines as well.
                head_to_index = {(tuple((e-head[0]) % 4 for e in head)): i
                                 for i,head in enumerate(self.head_lines)}
                ordered = [None] * len(self.head_lines)
                for row in (*rows, *last):
                    reduced = tuple((e-row[0]) % 4 for e in row[:self._a])
                    t = head_to_index[reduced]
                    offset = self.head_lines[t][0] - row[0]
                    if ordered[t] is not None:
                        raise ArithmeticError("a mandatory head occurred more than once")
                    ordered[t] = tuple((e+offset) % 4 for e in row)
                return True, self.native_rows + tuple(ordered)
        return False, None

    def _cell_options(self):
        """Check all two-by-two margins before searching either rows or the quadrant."""
        h = self._h
        plus, minus = self._sums[:h,:], self._sums[h:,:]
        options = {}
        for i in range(h):
            for j in range(h):
                options[i,j] = tuple(z for z in _UNITS
                    if plus[i,j]-z in _EXPONENT and plus[j,i]-z in _EXPONENT
                    and minus[i,j]-plus[j,i]+z in _EXPONENT)
                if not options[i,j]:
                    return None
        return options

    def _minimum_patch(self, options):
        """Choose row and column bases in turn to limit the product of option counts."""
        h = self._h
        costs = [[_OPTION_COST[len(options[i,j])] for j in range(h)] for i in range(h)]
        rows = self._minimum_basis([sum(row) for row in costs])
        cols = self._minimum_basis([sum(costs[i][j] for i in rows) for j in range(h)])
        return rows, cols

    def complete(self):
        """Return one full quaternary square or None after testing the native frame.

        The fixed quadrant needs at most 4^((1-a/(4h))*v²) patch assignments.
        With polynomial overhead the norm budget also bounds the total search
        by exp(O((1+v³/h) log h)).
        This exhausts arbitrary completions up to phases and a permutation of
        the added rows. Their heads equal the physical columns of B, in order.
        """
        h = self._h
        if self.partner_score_obstruction is not None:
            return None
        options = self._cell_options()
        if options is None:
            return None
        decided, square = self._binary_completion()
        if decided:
            return square
        plus, minus = self._sums[:h,:], self._sums[h:,:]
        g = (self._scores[:h,h:] + plus*self._k.T)/2
        rows, cols = self._minimum_patch(options)
        side = len(rows)
        col_offset, col_slope = self._interpolate(rows, g[cols,:].T)
        row_offset, row_slope = self._interpolate(cols, g.T)
        patch = [(i,j) for i in rows for j in cols]
        row_lower, row_diag = self._coordinate_factors(rows)
        col_lower, col_diag = self._coordinate_factors(cols)
        lower = kronecker_product(row_lower, col_lower)
        pivots = kronecker_product(row_diag.diagonal(), col_diag.diagonal())
        center = (self._scores[rows,:]*self._b[:,cols]/(2*h)).expand()
        budget = Rational(side*(self._a+2*h), 4)
        for assignment in _unit_assignments(
                list(center), [options[site] for site in patch], lower, pivots, budget):
            sample = Matrix(side, side, assignment)
            columns = col_offset + col_slope*sample
            x = (row_offset.T + columns*row_slope.T).expand()
            if any(x[i,j] not in candidates for (i,j),candidates in options.items()):
                continue
            wing = x.row_join(plus-x).col_join((plus.T-x).row_join(minus-plus.T+x))
            if (wing*self._b.T-self._scores).expand() != zeros(2*h, self._a):
                continue
            n = self._a+2*h
            if (self._b.T*self._b + wing*wing.H).expand() == n*eye(2*h):
                return self.native_rows + _exponents(self._b.T.row_join(wing))
        return None
