"""Count and find sign words with prescribed scores modulo eight in an odd matrix."""

from dataclasses import dataclass
from itertools import chain, zip_longest
from operator import index

from .cyclic_support_parity import AffineBits, _affine


@dataclass(frozen=True)
class SignScoreSolutions:
    count: int
    signs: tuple[int, ...] | None
    affine_dimension: int | None
    polar_rank: int | None


def _dot(first, second):
    return (first & second).bit_count() & 1


def _score_linear_space(rows, targets):
    rows = iter(rows)
    try:
        first = tuple(index(x) for x in next(rows))
    except StopIteration as error:
        raise ValueError("at least one matrix row is required") from error
    width = len(first)
    if not width:
        raise ValueError("matrix rows must have positive width")

    def reduced(row, target):
        if len(row) != width or any(x % 2 == 0 for x in row):
            raise ValueError("matrix rows must have equal width and all entries odd")
        shadow = sum(1 << j for j, x in enumerate(row) if (x // 2) % 2)
        difference = (sum(row) - index(target)) % 8
        return shadow, difference

    targets = iter(targets)
    sentinel = object()
    equations = []
    reference = None
    inconsistent = False
    for row, target in zip_longest(chain((first,), rows), targets, fillvalue=sentinel):
        if row is sentinel or target is sentinel:
            raise ValueError("supply one target per matrix row")
        shadow, difference = reduced(tuple(index(x) for x in row), target)
        if reference is None:
            reference, offset = shadow, difference
            equations.append(((1 << width) - 1, (offset // 2) % 2))
        elif (difference - offset) % 4:
            inconsistent = True
        else:
            equations.append((shadow ^ reference, ((difference - offset) // 4) % 2))
        if difference % 2:
            inconsistent = True
    if inconsistent:
        return None
    space = _affine(width, equations)
    if space is None:
        return None

    return width, reference, (offset // 4) % 2, equations, space


def sign_scores_mod_eight(rows, targets, *, rng=None):
    """Return the exact count and one solution of B y = targets (mod 8).

    Rows must have the same positive width and odd integer entries. At least
    one row is needed to specify that width. A missing affine dimension means
    the parity or linear constraints already contradict each other. Supply a
    random generator with randrange() to draw the witness uniformly.
    """
    linear = _score_linear_space(rows, targets)
    if linear is None:
        return SignScoreSolutions(0, None, None, None)
    width, reference, wanted, _, space = linear
    base = space.particular
    dimension = len(space.basis)

    def quadratic(mask):
        return (mask.bit_count() // 2 + _dot(reference, mask)) % 2

    base_value = quadratic(base)

    def slope(vector):
        # Every homogeneous vector has even weight.
        return quadratic(vector) ^ _dot(base, vector)

    work = list(space.basis)
    radical_slope = 0
    arf = 0
    pair_count = 0
    change = None
    factors = []
    while work:
        first = work.pop()
        first_value = slope(first)
        if first_value:
            change = first
        partner = next((i for i, v in enumerate(work) if _dot(first, v)), None)
        if partner is None:
            radical_slope |= first_value
            if rng is not None:
                factors.append(((0, 0), (first, first_value)))
            continue
        second = work.pop(partner)
        second_value = slope(second)
        if first_value:
            change = first
        elif second_value:
            change = second
        else:
            change = first ^ second
        if rng is not None:
            factors.append(((0, 0), (first, first_value), (second, second_value),
                            (first ^ second, first_value ^ second_value ^ 1)))
        arf ^= first_value & second_value
        pair_count += 1
        for i, v in enumerate(work):
            work[i] = v ^ (first if _dot(second, v) else 0) ^ (second if _dot(first, v) else 0)

    bias = 0 if radical_slope else 1 << (dimension - pair_count)
    if arf ^ base_value ^ wanted:
        bias = -bias
    count = ((1 << dimension) + bias) // 2
    signs = None
    if count:
        witness = base
        if rng is not None:
            # Each suffix count is indexed by the desired binary value.
            suffix = [(1, 0)]
            for factor in reversed(factors):
                last = suffix[-1]
                suffix.append(tuple(sum(last[b ^ value] for _, value in factor)
                                    for b in (0, 1)))
            remaining = base_value ^ wanted
            assert suffix[-1][remaining] == count
            rank = rng.randrange(count)
            for i, factor in enumerate(factors):
                after = suffix[len(factors) - 1 - i]
                for vector, value in factor:
                    ways = after[remaining ^ value]
                    if rank < ways:
                        witness ^= vector
                        remaining ^= value
                        break
                    rank -= ways
        elif base_value != wanted:
            assert change is not None
            witness ^= change
        signs = tuple(1 - 2 * ((witness >> j) & 1) for j in range(width))
    return SignScoreSolutions(count, signs, dimension, 2 * pair_count)


def rectangle_tail_space(donor, assignment):
    """Exact affine sign masks passing every spatial rectangle, or None.

    Rows of assignment index coarse groups. Its columns are infinity followed
    by the field coordinates 0, ..., p-1 for an odd prime p, so its width is
    p+1. A signed one-based donor row labels a retained group, and zero marks
    an unused group. The donor rows are ordinary real signs. Bit j in a
    returned mask negates the j-th tail sign. This computes the rectangle
    conditions, which are necessary for the full group scores.
    """
    donor = tuple(tuple(index(x) for x in row) for row in donor)
    if not donor or not donor[0]:
        raise ValueError("supply a nonempty donor")
    width = len(donor[0])
    if any(len(row) != width or any(x not in (-1, 1) for x in row) for row in donor):
        raise ValueError("donor rows must have equal width and all entries +/-1")
    assignment = tuple(tuple(index(x) for x in row) for row in assignment)
    if not assignment or len(assignment[0]) < 4 or len(assignment[0]) % 2:
        raise ValueError("supply a coarse-group table at an even spatial width >= 4")
    h = len(assignment[0])
    if any(len(row) != h for row in assignment):
        raise ValueError("assignment rows must have the same spatial width")
    labels = [abs(x) for row in assignment for x in row if x]
    if len(labels) != len(set(labels)) or any(x > len(donor) for x in labels):
        raise ValueError("retained groups must use distinct valid donor row labels")
    # For an even sum w of four signed rows, its shadow w/2 modulo two
    # is their XOR of minus-sign masks plus the parity of the orientations.
    ones = (1 << width) - 1
    negative = [sum(1 << j for j, x in enumerate(row) if x < 0) for row in donor]
    totals = [sum(row) for row in donor]
    equations = []
    for x in range(1, h // 2):
        reference = None
        for row in assignment:
            forward, backward = row[x + 1], row[h - x]
            if not forward or not backward:
                continue
            if reference is None:
                reference = (forward, backward)
                continue
            signed_labels = (reference[0], -reference[1], -forward, backward)
            mask = 0
            total = 0
            for label in signed_labels:
                pos = abs(label) - 1
                mask ^= negative[pos]
                if label > 0:
                    total += totals[pos]
                else:
                    mask ^= ones
                    total -= totals[pos]
            if total % 4:
                return None
            equations.append((mask, (total // 4) % 2))
    return _affine(width, equations)


@dataclass(frozen=True)
class GroupTailProjection:
    tails: AffineBits
    bulks_per_tail: int
    joint_linear: AffineBits
    bulk_width: int
    width: int
    toggle: int
    reference: int
    wanted: int

    def sample(self, rng):
        """Draw a uniform (bulk, tail) solution. Every tail is equally likely."""
        mask = self.joint_linear.particular
        selected = rng.randrange(self.joint_linear.count)
        for j, vector in enumerate(self.joint_linear.basis):
            if (selected >> j) & 1:
                mask ^= vector
        value = (mask.bit_count() // 2 + _dot(self.reference, mask)) % 2
        if value != self.wanted:
            mask ^= self.toggle
        signs = tuple(1 - 2*((mask >> j) & 1) for j in range(self.width))
        return signs[:self.bulk_width], signs[self.bulk_width:]


def project_group_tails(bulk, donor):
    """Project all signs with bulk*y + donor*z == 0 mod 8 onto the tail.

    For the scalar-group theorem, pass the assigned and oriented G-column
    rows of the group matrix and the full sign donor in corresponding order.
    The pure-bulk quadratic toggle is checked directly. For other matrices
    the function can raise ValueError when this certificate does not apply.
    A None result certifies genuine infeasibility.
    """
    bulk = tuple(tuple(index(x) for x in row) for row in bulk)
    donor = tuple(tuple(index(x) for x in row) for row in donor)
    if not bulk or len(donor) != len(bulk) or not bulk[0] or not donor[0]:
        raise ValueError("supply nonempty bulk and donor blocks of equal height")
    bulk_width, tail_width = len(bulk[0]), len(donor[0])
    if any(len(row) != bulk_width for row in bulk):
        raise ValueError("bulk rows must have equal width")
    if any(len(row) != tail_width or any(x not in (-1, 1) for x in row) for row in donor):
        raise ValueError("donor rows must have equal width and all entries +/-1")
    linear = _score_linear_space((x + z for x, z in zip(bulk, donor)), [0]*len(bulk))
    if linear is None:
        return None
    width, reference, wanted, equations, joint = linear
    toggle = 0
    for mask, _ in equations[1:]:
        toggle ^= mask
    if (toggle >> bulk_width) == (1 << tail_width) - 1:
        toggle ^= (1 << width) - 1
    slope = (toggle.bit_count() // 2 + _dot(reference ^ joint.particular, toggle)) % 2
    if (toggle >> bulk_width or not slope or any(_dot(mask, toggle) for mask, _ in equations)):
        raise ValueError("the prescribed bulk toggle does not certify this projection")
    # The toggle is in the row span of the equations, so its slope is
    # constant on joint_linear. Echelon-reduce its tail projection.
    pivots = {}
    for vector in joint.basis:
        tail = vector >> bulk_width
        while tail:
            pivot = tail & -tail
            if pivot not in pivots:
                pivots[pivot] = tail
                break
            tail ^= pivots[pivot]
    tails = AffineBits(joint.particular >> bulk_width, tuple(pivots.values()))
    bulks_per_tail = joint.count // (2 * tails.count)
    return GroupTailProjection(tails, bulks_per_tail, joint, bulk_width, width,
                               toggle, reference, wanted)
