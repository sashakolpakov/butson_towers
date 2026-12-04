"""Complete prescribed rows and columns in the binary orthogonal theta kernel."""

from operator import index

from sympy import Matrix


def _pair(x, y):
    return (x & y).bit_count() % 2


def _quadratic(x):
    return x.bit_count() // 2 % 2


def _marked_words(marked, order):
    """Pack the last-coordinate-zero representatives of the sign exponents."""
    words = {}
    for raw_i, values in marked.items():
        i = index(raw_i)
        if not 0 <= i < order:
            raise ValueError("marked index is outside the matrix")
        try:
            signs = tuple(index(value) for value in values)
        except TypeError as exc:
            raise ValueError("marked vectors must contain integer signs") from exc
        if len(signs) != order or any(value not in (-1, 1) for value in signs):
            raise ValueError("each marked vector must have n signs")
        x = sum(1 << j for j, value in enumerate(signs) if value < 0)
        if signs[-1] != 1 or (i == order - 1 and x):
            raise ValueError("the last row and column must be positive")
        if x.bit_count() % 2:
            raise ValueError("a marked exponent has odd weight")
        words[i] = x
    return words


def _reduce(x, value, pivots):
    while x:
        pivot = pivots.get(x.bit_length() - 1)
        if pivot is None:
            break
        x ^= pivot[0]
        value ^= pivot[1]
    return x, value


def _linear_map(pairs):
    pivots = {}
    for x, value in pairs:
        x, value = _reduce(x, value, pivots)
        if x:
            pivots[x.bit_length() - 1] = (x, value)
        elif value:
            raise ValueError("the prescribed images violate a linear relation")
    return pivots


def _symplectic_pairs(basis):
    rest = list(basis)
    pairs = []
    while rest:
        u = rest.pop()
        partner = next((i for i, x in enumerate(rest) if _pair(u, x)), None)
        if partner is None:
            raise ValueError("the marked span has a singular polar form")
        v = rest.pop(partner)
        pairs.append((u, v))
        rest = [x ^ (u if _pair(x, v) else 0) ^ (v if _pair(x, u) else 0)
                for x in rest]
    return pairs


def _perpendicular_basis(basis, ambient):
    pairs = _symplectic_pairs(basis)
    projected = []
    for x in ambient:
        for u, v in pairs:
            x ^= (u if _pair(x, v) else 0) ^ (v if _pair(x, u) else 0)
        projected.append(x)
    independent = _linear_map((x, 0) for x in projected)
    return (x for x, _ in independent.values())


def _standard_basis(basis):
    """Return hyperbolic pairs followed by at most one anisotropic pair."""
    hyperbolic = []
    anisotropic = []
    for u, v in _symplectic_pairs(basis):
        if _quadratic(u) and _quadratic(v):
            anisotropic.append((u, v))
        else:
            if _quadratic(u):
                u ^= v
            elif _quadratic(v):
                v ^= u
            hyperbolic.extend((u, v))
    while len(anisotropic) >= 2:
        a, b = anisotropic.pop()
        c, d = anisotropic.pop()
        z = a ^ b ^ d
        hyperbolic.extend((a ^ c, b ^ c, z, z ^ c))
    if anisotropic:
        hyperbolic.extend(anisotropic[0])
    return tuple(hyperbolic), len(anisotropic)


class ThetaBorder:
    """Prepare binary theta matrices with prescribed dephased sign rows and columns.

    rows and columns map zero-based indices to their n signs. The positive
    last row and column are implicit. The joint prescribed span must have
    nonsingular polar form. No signs in the unmarked rectangle are inputs.
    """

    def __init__(self, order, rows, columns):
        if type(order) is not int or order < 12 or order % 8 != 4:
            raise ValueError("order must be at least 12 and congruent to 4 modulo 8")
        row_words = _marked_words(rows, order)
        column_words = _marked_words(columns, order)
        for i, x in row_words.items():
            for j, y in column_words.items():
                if ((x >> j) ^ (y >> i)) & 1:
                    raise ValueError("row and column prescriptions disagree at their intersection")

        nonbase = (1 << (order - 1)) - 1
        roots = [nonbase ^ (1 << i) for i in range(order - 1)] + [0]
        prescribed = [(roots[i], row_words[i]) for i in sorted(row_words)]
        prescribed += [(column_words[j], roots[j]) for j in sorted(column_words)]
        partial = list(_linear_map(prescribed).values())
        for i, (x, y) in enumerate(partial):
            if _quadratic(x) != _quadratic(y) or any(
                _pair(x, u) != _pair(y, v) for u, v in partial[:i]
            ):
                raise ValueError("the marked vectors do not preserve the binary quadratic form")

        ambient = roots[:-2]
        source, source_arf = _standard_basis(_perpendicular_basis([x for x, _ in partial], ambient))
        target, target_arf = _standard_basis(_perpendicular_basis([y for _, y in partial], ambient))
        if len(source) != len(target) or source_arf != target_arf:
            raise ValueError("the marked spans have incompatible quadratic complements")
        full_map = _linear_map(partial + list(zip(source, target)))
        self._base_rows = tuple(_reduce(x, 0, full_map)[1] for x in roots)
        self.order = order
        self.residual_basis = target
        self.residual_dimension = len(target)
        self.arf_invariant = target_arf
        self.label_bits = len(target) * (len(target) + 4) + (len(target) == 4 and target_arf == 0)

    def _ambient_vector(self, coordinates):
        coordinates = index(coordinates)
        if coordinates < 0 or coordinates.bit_length() > self.residual_dimension:
            raise ValueError("normal exceeds the residual coordinate width")
        x = 0
        while coordinates:
            bit = coordinates & -coordinates
            x ^= self.residual_basis[bit.bit_length() - 1]
            coordinates ^= bit
        return x

    def is_nonsingular(self, coordinates):
        """Test a normal given in binary coordinates of residual_basis."""
        return bool(_quadratic(self._ambient_vector(coordinates)))

    def packed_rows(self, normals=(), *, swap_planes=False):
        """Evaluate a residual word as packed rows with a set bit for each minus sign.

        Each normal is an integer mask with residual_dimension bits. The
        default empty word gives one extension. In split residual dimension
        four, swap_planes=True supplies the second coset of the subgroup
        generated by reflections. All supported extensions occur this way.
        """
        def checked_normals():
            for coordinates in normals:
                u = self._ambient_vector(coordinates)
                if not _quadratic(u):
                    raise ValueError("a reflection normal must be nonsingular")
                yield u

        return self._row_masks(checked_normals(), swap_planes)

    def packed_rows_from_label(self, label):
        """Evaluate a compact integer label. Every compatible kernel occurs.

        For residual dimension c the first c(c+4) bits encode c+4 slots of
        c bits, least significant first. Singular slots act as identities.
        Split dimension four has one extra top bit for the plane swap.
        """
        if type(label) is not int or label < 0 or label.bit_length() > self.label_bits:
            raise ValueError("label exceeds the residual label width")
        c = self.residual_dimension
        mask = (1 << c) - 1

        def nonsingular_normals():
            slots = label
            for _ in range(c + 4):
                u = self._ambient_vector(slots & mask)
                if _quadratic(u):
                    yield u
                slots >>= c

        return self._row_masks(nonsingular_normals(), bool(label >> (c * (c + 4))))

    def _row_masks(self, normals, swap_planes):
        rows = list(self._base_rows)
        if swap_planes:
            if self.residual_dimension != 4 or self.arf_invariant:
                raise ValueError("the plane swap is for a split four-dimensional complement")
            a, b, c, d = self.residual_basis
            rows = [x ^ ((a ^ c) if _pair(x, b ^ d) else 0)
                      ^ ((b ^ d) if _pair(x, a ^ c) else 0) for x in rows]
        for u in normals:
            rows = [x ^ u if _pair(x, u) else x for x in rows]
        return tuple(rows)

    def _sign_matrix(self, rows):
        return Matrix([[-1 if x & (1 << j) else 1 for j in range(self.order)] for x in rows])

    def matrix(self, normals=(), *, swap_planes=False):
        """Return the dephased sign matrix for a residual reflection word."""
        return self._sign_matrix(self.packed_rows(normals, swap_planes=swap_planes))

    def matrix_from_label(self, label):
        """Return the dephased sign matrix for a packed residual label."""
        return self._sign_matrix(self.packed_rows_from_label(label))


def complete_join_border(order, rows, columns):
    """Complete a dephased two-donor join in the binary quadratic space.

    Return packed sign rows, with the positive last row and column implicit
    in the input as for ThetaBorder. The prescribed panels each have a
    lines including the base, where a is divisible by eight and 2a < n.
    """
    if type(order) is not int or order < 20 or order % 8 != 4:
        raise ValueError("expected a join order at least 20 congruent to 4 modulo 8")
    row_words = _marked_words(rows, order)
    column_words = _marked_words(columns, order)
    row_words.pop(order - 1, None)
    column_words.pop(order - 1, None)
    a = len(row_words) + 1
    if a % 8 or 2 * a >= order or len(column_words) != a - 1:
        raise ValueError("the two prescribed panels must have equal admissible height")
    last_row, last_column = max(row_words), max(column_words)
    reduced_rows = {i: v for i, v in rows.items() if i != last_row}
    reduced_columns = {j: v for j, v in columns.items() if j != last_column}
    images = list(ThetaBorder(order, reduced_rows, reduced_columns).packed_rows())
    nonbase = (1 << (order - 1)) - 1

    def total(words):
        result = 0
        for word in words:
            result ^= word
        return result

    def image(word):
        return total(x for i, x in enumerate(images) if word & (1 << i))

    row_labels = {i: nonbase ^ (1 << i) for i in row_words}
    column_labels = {j: nonbase ^ (1 << j) for j in column_words}
    fixed = [x for i, x in row_words.items() if i != last_row]
    fixed.extend(x for j, x in column_labels.items() if j != last_column)
    singular_pairs = [(total(row_labels.values()), total(row_words.values())),
                      (total(column_words.values()), total(column_labels.values()))]
    for source, target in singular_pairs:
        current = image(source)
        if current != target:
            if _quadratic(current) or _quadratic(target) or any(
                _pair(current, v) or _pair(target, v) for v in fixed
            ):
                raise ValueError("the remaining border sums must be singular radical vectors")
            if _pair(current, target):
                normals = [current ^ target]
            else:
                # An even vector z perpendicular to the fixed words and
                # pairing to one with each endpoint gives two reflections.
                constraints = [(v, 0) for v in fixed]
                constraints.extend([(nonbase, 0), (current, 1), (target, 1)])
                pivots = _linear_map(constraints)
                z = 0
                for bit, (word, value) in sorted(pivots.items()):
                    if _pair(word, z) != value:
                        z |= 1 << bit
                if _quadratic(z):
                    z ^= current
                normals = [current ^ z, z ^ target]
            for normal in normals:
                images = [x ^ normal if _pair(x, normal) else x for x in images]
        fixed.append(target)

    if any(images[i] != x for i, x in row_words.items()) or any(
        image(x) != column_labels[j] for j, x in column_words.items()
    ):
        raise ValueError("the supplied border is incompatible with the extension")
    return tuple(images)
