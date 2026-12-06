"""Advance four completed donor banks by two panel columns."""

from dataclasses import dataclass
from itertools import combinations
from operator import index

from sympy import factorint

from .quaternary_panel_gluing import _rows, glue_quaternary_panels
from .quaternary_tail_candidates import _inner, _prefix_rows


@dataclass(frozen=True)
class FourBankTransfer:
    """A full square and the updated local donors in their original row order."""

    square: tuple
    old_donors: tuple
    old_unused: tuple
    new_donors: tuple
    new_selected: tuple
    repaired_indices: tuple


def _donors_and_labels(donors, selected, width=None):
    donors, selected = tuple(donors), tuple(selected)
    if len(donors) != 4 or len(selected) != 4:
        raise ValueError("supply four donors and four lists of selected row indices")
    squares, labels = [], []
    for donor, indices in zip(donors, selected):
        rows, width = _prefix_rows(donor, width, 2)
        if width % 2 or len(rows) != width:
            raise ValueError("each donor must be a full square of the common even width")
        try:
            ids = tuple(map(index, indices))
        except TypeError as exc:
            raise ValueError("expected integer row indices in each donor") from exc
        if len(set(ids)) != len(ids) or any(i < 0 or i >= width for i in ids):
            raise ValueError("selected indices must be distinct and in range within each donor")
        squares.append(rows)
        labels.append(ids)
    return tuple(squares), tuple(labels), width


def _check_tight(rows, name):
    # Every column has squared norm equal to the common number of rows.
    if any(_inner(a, b) for a, b in combinations(zip(*rows), 2)):
        raise ValueError(f"the {name} selected panel must have perpendicular columns")


def _transfer_donors(old_donors, old_selected, new_donors, new_selected):
    old, used, t = _donors_and_labels(old_donors, old_selected)
    new, proposed, _ = _donors_and_labels(new_donors, new_selected, t+2)
    if sum(map(len, used)) != 2*t-2:
        raise ValueError("the old selected panel must have 2t-2 rows")
    unused = tuple(tuple(i for i in range(t) if i not in ids) for ids in map(set, used))
    if any(len(a) != len(b) for a, b in zip(unused, proposed)):
        raise ValueError("each new group must match all unused rows of its old donor")
    _check_tight([old[g][i] for g in range(4) for i in used[g]], "old")
    return old, unused, new, proposed, t


def four_bank_transfer(old_donors, old_selected, new_donors, new_selected, *, max_repairs=3):
    """Glue one step and update both donor systems for the next step.

    Supply four fourth-root Hadamard squares of even width t, and four
    of width t+2. Entries are integer exponents of i. The old selected
    rows must form a column-tight panel of height 2t-2. The output row
    order follows the old bank order, then the *increasing* unused row
    indices in that bank. Each new_selected group lists the matching
    new donor indices in that order. These rows must be column tight.

    Up to max_repairs (0..3) matched rows may be replaced in one group.
    All other left rows remain literal, and their right rows may rotate.
    Return None when no such deletion permits consistent relative phases.
    Invalid donors, labels and panel Grams raise ValueError. On success,
    result.new_donors and result.new_selected are the first two inputs
    for a further transfer. Supply four larger donors and their matched
    row labels at that step as well.
    """
    old, unused, new, next_ids, t = _transfer_donors(
        old_donors, old_selected, new_donors, new_selected)
    slots = [(g, i, j) for g in range(4) for i, j in zip(unused[g], next_ids[g])]
    left = [old[g][i] for g, i, j in slots]
    right = [new[g][j] for g, i, j in slots]
    _check_tight(right, "new")
    glued = glue_quaternary_panels(left, right, max_repairs=max_repairs,
                                  repair_groups=[g for g, i, j in slots])
    if glued is None:
        return None

    # Both panels are still column tight. The outer products of the
    # replacement rows on either side therefore sum to those of the
    # deleted rows. A single donor contains all these rows on each side.
    updated_old = [list(rows) for rows in old]
    updated_new = [list(rows) for rows in new]
    for (g, i, j), row in zip(slots, glued.square):
        updated_old[g][i], updated_new[g][j] = row[:t], row[t:]
    return FourBankTransfer(glued.square, tuple(map(tuple, updated_old)), unused,
                            tuple(map(tuple, updated_new)), next_ids, glued.repaired_indices)


@dataclass(frozen=True)
class PanelDivisibility:
    """Local ranks for an orthogonal block of proposed missing left rows."""

    rows: int
    augmented_mask_rank: int
    odd_ranks: tuple  # (odd rational prime, rank of the realified matrix modulo p)

    @property
    def forces_fourth_roots(self):
        return (self.augmented_mask_rank == self.rows
                and all(rank == 2*self.rows for _,rank in self.odd_ranks))


def _mask_pivot(row, basis):
    # Adjoining a 1 to each dephased mask tests affine independence.
    bits = 1 | sum(((e-row[0]) % 2) << (j+1) for j,e in enumerate(row))
    while bits:
        pivot = bits.bit_length()-1
        if pivot not in basis:
            basis[pivot] = bits
            return True
        bits ^= basis[pivot]
    return False


def _odd_pivots(row, prime, basis):
    # At a split p this is the sum of the two residue ranks. At an
    # inert p it is twice the rank over the quadratic residue field.
    real = [(1,0,-1,0)[e] for e in row]
    imag = [(0,1,0,-1)[e] for e in row]
    for word in (real + [-y for y in imag], imag + real):
        for j,value in enumerate(word):
            value %= prime
            if value == 0:
                continue
            if j not in basis:
                inverse = pow(value, -1, prime)
                basis[j] = tuple((inverse*x) % prime for x in word[j:])
                break
            for k,entry in enumerate(basis[j], j):
                word[k] = (word[k] - value*entry) % prime


def panel_divisibility(rows):
    """Test automatic fourth-root recovery on one nonempty orthogonal row block.

    The width t must be even. The local test takes just the missing
    left rows. Its conclusion assumes the full left panel is column
    tight and the other joined rows have already been made orthogonal.
    A failed rank test leaves direct reconstruction available.
    """
    block,t = _prefix_rows(rows, None, 2)
    if not block or t % 2:
        raise ValueError("supply a nonempty orthogonal block of even width")
    masks = {}
    odd = {int(p): {} for p in sorted(factorint(t)) if p != 2}
    for word in block:
        _mask_pivot(word,masks)
        for p, basis in odd.items():
            _odd_pivots(word,p,basis)
    return PanelDivisibility(len(block), len(masks), tuple((p,len(b)) for p,b in odd.items()))


def choose_absorbing_rows(left, group_labels):
    """Find an automatically recoverable block in a tight four-bank left panel.

    The panel has 2t+2 rows of width t. Labels are 0..3, with the
    rows of each group mutually perpendicular. Returns original row
    indices and requires no right rows. In each group choose a basis
    of affinely independent masks and greedily retain rows independent
    at every odd Gaussian prime dividing t. Return the largest result.
    """
    # The transposed rows must be orthogonal, while the original rows
    # need to be orthogonal only within each given bank.
    left = _rows(left)
    t = len(left[0])
    groups = tuple(map(index, group_labels))
    if t < 2 or t % 2 or len(left) != 2*t+2:
        raise ValueError("supply 2t+2 left rows of positive even width t")
    if len(groups) != len(left) or any(g not in range(4) for g in groups):
        raise ValueError("supply one group label in 0..3 for each left row")
    _check_tight(left,"left")
    primes = tuple(int(p) for p in sorted(factorint(t)) if p != 2)
    largest = []
    for g in range(4):
        ids = [j for j,label in enumerate(groups) if label == g]
        if any(_inner(left[i],left[j]) for i,j in combinations(ids,2)):
            raise ValueError("the left rows in each group must be perpendicular")
        masks = {}
        independent = [j for j in ids if _mask_pivot(left[j],masks)]
        if len(independent) <= len(largest):
            continue
        selected = []
        bases = {p: {} for p in primes}
        for j in independent:
            trial = {p:b.copy() for p,b in bases.items()}
            for p,b in trial.items():
                _odd_pivots(left[j],p,b)
                if len(b) < 2*(len(selected)+1):
                    break
            else:
                selected.append(j)
                bases = trial
        if len(selected) > len(largest):
            largest = selected
    return tuple(largest)
