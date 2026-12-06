"""Select separate real sign rows from the two roles of eligible fourth-root lines."""

from dataclasses import dataclass
from functools import reduce
from itertools import product
from operator import index, xor

from sympy import Matrix, eye

from .quaternary_fiber_selection import _word
from .quaternary_prefix_completion import _PAIRS, _rotate
from .quaternary_tail_candidates import _inner, _prefix_rows
from .quaternary_two_banks import _maximum_mixture_chain


@dataclass(frozen=True)
class RealRoleSelection:
    """Maximum candidate selection, and a real square if the terminal test passed."""

    maximum_real_height: int
    # (candidate index in the projectively deduplicated bank, quarter turn 0/1)
    selected_roles: tuple
    real_prefix: tuple
    square: tuple | None


def _expanded(row):
    first = tuple(v for e in row for v in _PAIRS[e])
    return first, _rotate(first)


def _sign_mask(row):
    # The row product is constant precisely when its mask modulo global
    # sign is zero. Fix the first sign positive to compute in this quotient.
    return sum((x != row[0]) << j for j, x in enumerate(row))


def _maximum_space_mixtures(initial, moves, graph, masks, width):
    """Represent all row spaces of the maximum cuts by ideals of exchanges."""
    owner = {v: j for j, group in enumerate(moves) for v in group}
    closure = []
    changing = []
    for j, group in enumerate(moves):
        old = group & initial
        new = group - initial
        # Selecting a new vertex forces the removal of its old neighbors.
        needed = {owner[v] for w in new for v in graph[w]
                  if v in initial and v in owner and owner[v] != j}
        ancestors = 1 << j
        for earlier in needed:
            ancestors |= closure[earlier]
        closure.append(ancestors)
        # The two orthogonal sets have equal cardinality. Compare their
        # subspaces by summing squared overlaps with the old basis.
        overlaps = sum((width-2*(masks[v]^masks[w]).bit_count())**2
                       for v in old for w in new)
        if overlaps != len(new)*width**2:
            changing.append(j)

    # Each ideal of the space-changing components has a unique maximal
    # antichain. Its full downward closure chooses one representative cut.
    # An antichain has at most the current real deficiency many members.
    def visit(start, generators, ideal, mixture):
        yield mixture
        for pos in range(start, len(changing)):
            j = changing[pos]
            if closure[j] & generators:
                continue
            extended = mixture.copy()
            extra = closure[j] & ~ideal
            while extra:
                bit = extra & -extra
                extended ^= moves[bit.bit_length()-1]
                extra ^= bit
            yield from visit(pos+1, generators | (1 << j), ideal | closure[j], extended)

    yield from visit(0, 0, 0, set(initial))


def _real_candidates(residual):
    _, pivots = residual.rref()
    interpolation = residual.extract(pivots, pivots).inv() * residual.extract(pivots, range(residual.cols))
    for tail in product((1, -1), repeat=len(pivots)-1):
        word = Matrix([(1,) + tail]) * interpolation
        if all(value in (1, -1) for value in word):
            yield word


def _finish_real(rows):
    n = len(rows[0])
    full = Matrix(rows)
    def search(residual, missing, parity):
        if not missing:
            return ()
        if missing == 8 and not parity:
            return None
        for candidate in _real_candidates(residual):
            row = tuple(map(int, candidate))
            following = parity ^ _sign_mask(row)
            if missing == 9 and not following:
                continue
            suffix = search(residual - candidate.T*candidate, missing-1, following)
            if suffix is not None:
                return (row,) + suffix
            if missing <= 8:
                raise ArithmeticError("a certified real row did not extend")
        return None

    suffix = search(n*eye(n)-full.T*full, n-len(rows), reduce(xor, map(_sign_mask, rows), 0))
    return None if suffix is None else rows + suffix


def select_real_roles(prefix, candidates, *, exceptional_lines=(), terminal_limit=8):
    """Maximize the real height from eligible complex lines over a bipartite remainder.

    Input rows are phase exponents 0..3 at width N=2 modulo 4. Both real
    roles of every supplied native row are preserved. Deduplicate the
    candidate list up to phase in input order, then set its first exponent
    to zero. Each such line supplies two individually selectable, opposite
    quarter-turn sign roles; selected_roles indexes this normalized list.

    After deleting the lines indexed by exceptional_lines, the conflict
    graph of the remaining real roles must be bipartite. This includes two
    internally orthogonal complex banks and any bank phaseable to imaginary
    cross products. The algorithm exhausts at most 4**len(exceptional_lines)
    branches, using bipartite matching and cuts on each. It computes the
    exact maximum among the supplied real roles. At eight missing real rows
    it tests every maximum product; at seven or fewer it always constructs
    a square. Setting terminal_limit higher tests every row space of a
    maximum branch mixture by exact sign interpolation up to that real
    deficiency. At any fixed terminal_limit this is polynomial for
    polynomial-size banks and logarithmically many exceptional lines.
    A smaller selection outside the maximum can still extend.
    """
    terminal_limit = index(terminal_limit)
    if terminal_limit < 8:
        raise ValueError("terminal_limit must be at least eight")
    native, width = _prefix_rows(prefix, None, 1)
    if not native or width % 4 != 2:
        raise ValueError("supply a nonempty orthogonal prefix at width 2 modulo 4")
    bank = {}
    for raw in candidates:
        w = _word(raw)
        if len(w) != width or any(_inner(p, w) for p in native):
            raise ValueError("candidate rows must have the prefix width and be perpendicular to it")
        bank.setdefault(tuple((e-w[0]) % 4 for e in w), None)
    lines = tuple(bank)
    roles = tuple(x for w in lines for x in _expanded(w))
    given = tuple(x for w in native for x in _expanded(w))
    signs = tuple(_sign_mask(row) for row in roles)
    base_mask = reduce(xor, (_sign_mask(row) for row in given), 0)
    # The two roles of a line are orthogonal. For distinct lines, equal
    # roles see the real part and different roles see the imaginary part.
    graph = [set() for _ in roles]
    for i, left in enumerate(lines):
        for j in range(i):
            delta = [(a-b) % 4 for a, b in zip(left, lines[j])]
            parts = (delta.count(0) != delta.count(2), delta.count(1) != delta.count(3))
            for offset in (0, 1):
                if parts[offset]:
                    for role in (0, 1):
                        a, b = 2*i+role, 2*j+(role ^ offset)
                        graph[a].add(b)
                        graph[b].add(a)

    exceptions = tuple(dict.fromkeys(map(index, exceptional_lines)))
    if any(j < 0 or j >= len(lines) for j in exceptions):
        raise ValueError("exceptional indices must refer to deduplicated candidate lines")
    special = tuple(2*j+r for j in exceptions for r in (0,1))
    ordinary = set(range(len(roles))) - set(special)
    color = {}
    for v in sorted(ordinary):
        if v in color:
            continue
        color[v] = 0
        todo = [v]
        while todo:
            a = todo.pop()
            for b in graph[a] & ordinary:
                if b not in color:
                    color[b] = 1-color[a]
                    todo.append(b)
                elif color[b] == color[a]:
                    raise ValueError("the remaining real-role conflict graph is not bipartite")

    n = 2*width
    maximum = -1
    branches = []
    for modes in product(range(4), repeat=len(exceptions)):
        fixed = {2*j+r for j, mode in zip(exceptions, modes)
                 for r in (0,1) if mode & (1 << r)}
        blocked = set().union(*(graph[a] for a in fixed))
        if fixed & blocked:
            continue
        left = [v for v in sorted(ordinary-blocked) if not color[v]]
        right = [v for v in sorted(ordinary-blocked) if color[v]]
        rank = {v: j for j, v in enumerate(right)}
        neighbors = [tuple(sorted(rank[b] for b in graph[a] if b in rank)) for a in left]
        initial, moves = _maximum_mixture_chain(neighbors,len(right))
        order = left+right
        chosen = fixed | {order[j] for j in initial}
        if len(chosen) > maximum:
            maximum = len(chosen)
            branches.clear()
        if len(chosen) == maximum:
            switches = tuple({order[j] for j in component} for component in moves)
            branches.append((chosen,switches))

    best = branches[0][0].copy()
    best_square = None
    missing = n-len(given)-maximum
    for chosen, switches in branches:
        can_finish = missing <= 7
        square = None
        if missing == 8:
            parity = reduce(xor, (signs[v] for v in chosen), base_mask)
            for flip in switches:
                if parity:
                    break
                chosen ^= flip
                parity ^= reduce(xor, (signs[v] for v in flip), 0)
            can_finish = bool(parity)
        elif 8 < missing <= terminal_limit:
            for chosen in _maximum_space_mixtures(chosen, switches, graph, signs, n):
                tested = given + tuple(roles[v] for v in sorted(chosen))
                square = _finish_real(tested)
                if square is not None:
                    can_finish = True
                    break
        if can_finish:
            best = chosen
            if square is None:
                square = _finish_real(given + tuple(roles[v] for v in sorted(chosen)))
                if square is None:
                    raise ArithmeticError("the certified real mixture did not complete")
            best_square = square
            break

    kept = tuple(sorted(best))
    real_prefix = given + tuple(roles[v] for v in kept)
    return RealRoleSelection(len(real_prefix), tuple(divmod(v,2) for v in kept),
                             real_prefix, best_square)
