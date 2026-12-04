"""Match integer scores while controlling squared cost and unequal pairs."""

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from operator import index


@dataclass(frozen=True)
class ScoreMatching:
    """All maps give the original target index at each source index."""

    targets: tuple[int, ...]
    sorted_targets: tuple[int, ...]
    exact_targets: tuple[int | None, ...]
    squared_cost: int
    minimum_squared_cost: int
    nonexact_count: int
    minimum_nonexact_count: int


def _integer(value: int) -> int:
    if isinstance(value, bool):
        raise TypeError("scores and block length must be integers")
    return index(value)


def match_scores(source: Iterable[int], target: Iterable[int], block_length: int) -> ScoreMatching:
    """Return a permutation with cost at most block_length times the minimum.

    The number of unequal pairs exceeds its separate minimum by at most
    floor(n / block_length). Maps and both costs are exact, including for
    repeated scores. Sorting takes O(n log n) comparisons and workspace is O(n).
    """
    block_length = _integer(block_length)
    if block_length < 1:
        raise ValueError("block length must be positive")
    source = tuple(map(_integer, source))
    target = tuple(map(_integer, target))
    n = len(source)
    if len(target) != n:
        raise ValueError("source and target must have equal length")

    # Pair in increasing order for minimum squared cost by rearrangement.
    sorted_targets = [0] * n
    owner = [0] * n
    for i, j in zip(sorted(range(n), key=source.__getitem__),
                    sorted(range(n), key=target.__getitem__)):
        sorted_targets[i] = j
        owner[j] = i

    # Pair as many equal scores as the two multiplicities permit.
    available = defaultdict(list)
    for j, value in enumerate(target):
        available[value].append(j)
    exact_targets: list[int | None] = [None] * n
    successor: list[int | None] = [None] * n
    has_predecessor = [False] * n
    targets = sorted_targets.copy()
    for i, value in enumerate(source):
        if available[value]:
            j = available[value].pop()
            exact_targets[i] = targets[i] = j
            successor[i] = owner[j]
            has_predecessor[owner[j]] = True

    # Cycles already have their exact matching. Each path has one unmatched
    # source. Every additional block on it consumes block_length vertices
    # before the next block starts, hence at most n // block_length extra gaps.
    for start, entered in enumerate(has_predecessor):
        if entered:
            continue
        current: int | None = start
        while current is not None:
            first = current
            for _ in range(block_length):
                last = current
                current = successor[last]
                if current is None:
                    break
            # All intervening pairs are equal, so this gap is the sum of the
            # original signed gaps on the block. Cauchy bounds its square.
            targets[last] = sorted_targets[first]

    differences = [source[i] - target[j] for i, j in enumerate(targets)]
    return ScoreMatching(
        targets=tuple(targets),
        sorted_targets=tuple(sorted_targets),
        exact_targets=tuple(exact_targets),
        squared_cost=sum(d * d for d in differences),
        minimum_squared_cost=sum((source[i] - target[j]) ** 2
                                 for i, j in enumerate(sorted_targets)),
        nonexact_count=sum(d != 0 for d in differences),
        minimum_nonexact_count=exact_targets.count(None),
    )
