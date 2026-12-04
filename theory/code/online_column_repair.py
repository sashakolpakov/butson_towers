"""Literal replay of rank-indexed column repairs with a fixed reservoir of rows."""

import operator

import numpy as np


def _rank_matchings(capacity):
    """Round-robin factorization, omitting the bye for an odd number of ranks."""
    if capacity == 1:
        return []
    circle = list(range(capacity))
    if capacity % 2:
        circle.append(None)
    matchings = []
    for _ in range(len(circle) - 1):
        partners = [None] * capacity
        for i, j in zip(circle[:len(circle) // 2], reversed(circle)):
            if i is not None and j is not None:
                partners[i], partners[j] = j, i
        matchings.append(partners)
        circle = [circle[0], circle[-1], *circle[1:-1]]
    return matchings


class OnlineColumnRepair:
    """Keep promoted columns fixed and orthogonal to every column of a sign square.

    The first rows of the replay are the supplied frozen rows in their input
    order. The reserve, starting with four parity rows, follows them. Input
    word libraries have one row per word, with the spare word at index capacity.
    Column labels are supplied one at a time, after inspecting any earlier state.
    """

    def __init__(self, frozen, capacity, q, coarse_blocks, libraries):
        capacity, q, coarse_blocks = map(operator.index, (capacity, q, coarse_blocks))
        frozen = np.asarray(frozen)
        if frozen.ndim != 2 or not np.all((frozen == 1) | (frozen == -1)):
            raise ValueError("frozen rows must be a two-dimensional sign array")
        if not 1 <= capacity <= frozen.shape[1] or q < 4 or q & (q - 1) or coarse_blocks < 1:
            raise ValueError("need a positive rank capacity and block count, and a dyadic q >= 4")
        self._capacity = capacity
        self._q = q
        self._coarse = coarse_blocks
        self._matchings = _rank_matchings(capacity)
        self._marked = []
        self._frozen_count, self._n = frozen.shape
        parity = np.ones((4, self._n), dtype=np.int8)
        parity[-1] = np.prod(frozen, axis=0, dtype=np.int8)
        self._fixed = np.vstack((frozen, parity)).astype(np.int64)

        lengths = [q] * coarse_blocks
        self._fine_units = [1 << j for j in range(2, q.bit_length() - 1)]
        for unit in self._fine_units:
            lengths.extend((q, q + unit))
        self._words = {}
        for length in set(lengths):
            if length not in libraries:
                raise ValueError(f"missing word library at length {length}")
            words = np.asarray(libraries[length])
            if words.ndim != 2 or words.shape[0] < capacity + 1 or words.shape[1] != length:
                raise ValueError(f"need {capacity + 1} sign words of length {length}")
            words = words[:capacity + 1]
            if not np.all((words == 1) | (words == -1)):
                raise ValueError(f"need {capacity + 1} sign words of length {length}")
            wide = words.astype(np.int64)
            if not np.array_equal(wide @ wide.T, length * np.eye(capacity + 1, dtype=np.int64)):
                raise ValueError(f"word library at length {length} is not orthogonal")
            self._words[length] = words.astype(np.int8)

        self._families = []
        stop = self._fixed.shape[0]
        for _ in range(len(self._matchings) + capacity):
            blocks = []
            for length in lengths:
                blocks.append((slice(stop, stop + length), self._words[length]))
                stop += length
            self._families.append(blocks)
        if stop != self._n or self._n % 4:
            raise ValueError("frozen rows and the chosen reserve must form an admissible square")
        self._matrix = np.empty((stop, self._n), dtype=np.int8)
        self._matrix[:self._fixed.shape[0]] = self._fixed
        for blocks in self._families:
            for rows, words in blocks:
                self._matrix[rows] = words[capacity, :, None]

    @property
    def marked(self):
        return tuple(self._marked)

    @property
    def reserve(self):
        """Copy of the current signed replacement rows, including the parity rows."""
        return self._matrix[self._frozen_count:].copy()

    @property
    def matrix(self):
        return self._matrix.copy()

    def planned_moves(self, label):
        """Yield (column label, full signed column) in the order of an activation.

        Iterating previews the single-column writes without mutating the replay.
        Consume the preview before committing a different activation.
        """
        label = operator.index(label)
        rank = len(self._marked)
        if not 0 <= label < self._n or label in self._marked or rank >= self._capacity:
            raise ValueError("label must be available within the remaining rank capacity")
        targets = -(self._fixed[:, label] @ self._fixed)
        targets[label] = 0
        magnitudes = np.abs(targets)
        if np.any(targets % 4) or magnitudes.max() >= (self._coarse + 1) * self._q:
            raise ValueError("a frozen pair score exceeds the reserve or has incompatible parity")
        signs = np.sign(targets)
        directions = [signs * (magnitudes // self._q > k) for k in range(self._coarse)]
        for unit in self._fine_units:
            active = signs * ((magnitudes & unit) != 0)
            directions.extend((-active, active))

        column = self._matrix[:, label].copy()
        for family, blocks in enumerate(self._families):
            partner = self._matchings[family][rank] if family < len(self._matchings) else None
            for block, (rows, words) in enumerate(blocks):
                column[rows] = words[rank]
                if partner is not None and partner < rank:
                    direction = directions[block][self._marked[partner]]
                    if direction:
                        column[rows] = direction * words[partner]
        yield label, column

        # A former outside column has now vacated the older stars. Their
        # contributions were transferred in the single preceding column write.
        # All other outside columns change only on the newly activated star.
        star = self._families[len(self._matchings) + rank]
        protected = {*self._marked, label}
        for other in range(self._n):
            if other in protected:
                continue
            column = self._matrix[:, other].copy()
            for block, (rows, words) in enumerate(star):
                direction = directions[block][other]
                if direction:
                    column[rows] = direction * words[rank]
            yield other, column

    def activate(self, label):
        """Promote one label, preserving every earlier marked column at every write."""
        for other, column in self.planned_moves(label):
            self._matrix[:, other] = column
        self._marked.append(operator.index(label))
