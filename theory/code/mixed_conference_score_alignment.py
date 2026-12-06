"""Match two prescribed physical tails to a switched conference and a real donor."""

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from functools import cached_property
from itertools import combinations
from math import factorial, perm
from operator import index

import numpy as np

from .mixed_conference_completion import MixedConferenceFrame


@dataclass(frozen=True, eq=False)
class OpposedRowAlignment:
    conference: np.ndarray
    hadamard: np.ndarray
    axis_order: tuple
    doubled: tuple
    plus: tuple
    minus: tuple
    orderings_for_partition: int

    @cached_property
    def frame(self):
        """Build the general symbolic completion solver only when requested."""
        return MixedConferenceFrame(self.conference, self.hadamard, self.doubled)


def _integers(values, name):
    data = np.asarray(values)
    if not np.issubdtype(data.dtype, np.integer):
        raise ValueError(f"{name} must contain integers")
    return data.astype(np.int64, copy=False)


def _bins(keys, labels):
    groups = defaultdict(list)
    for j in labels:
        groups[keys[j]].append(j)
    return groups


def _upper_choices(groups, counts, prescribed):
    if prescribed is not None:
        yield prescribed
        return
    # Iterate the Cartesian product lazily: materializing all combinations
    # from a common-score class can take exponential space.
    classes = [(labels,counts.get(key,0)) for key,labels in groups.items()]
    fixed = tuple(j for labels,size in classes if size == len(labels) for j in labels)
    variable = [(labels,size) for labels,size in classes if 0 < size < len(labels)]
    if not variable:
        yield fixed
        return
    chosen = []
    pending = [combinations(*variable[0])]
    while pending:
        for part in pending[-1]:
            if len(pending) == len(variable):
                yield fixed + tuple(j for group in chosen for j in group) + part
            else:
                chosen.append(part)
                pending.append(combinations(*variable[len(chosen)]))
                break
        else:
            pending.pop()
            if chosen:
                chosen.pop()


def align_opposed_rows(conference, hadamard, plus_tail, minus_tail, *,
                      marker=0, switch=None, upper_axes=None):
    """Return a frame and an orthogonal opposed pair, or None after exact matching.

    Each tail contains 2h fourth-root exponents, in the donor's two physical
    wings. Normalize the marked Hadamard column to ones by row signs and
    switch the conference on both axes by the supplied signs (default +1).
    The physical heads will be all ones and (+1 on upper, -1 on lower).
    Search all upper axis sets unless upper_axes is supplied. The remaining
    conference axes keep their input order. The returned axis_order pulls
    input conference axes into physical order; doubled indexes donor rows.
    orderings_for_partition counts all labelled matches on the chosen set.
    """
    c = _integers(conference, "conference")
    donor = _integers(hadamard, "hadamard")
    if c.ndim != 2 or c.shape[0] != c.shape[1] or donor.ndim != 2 or donor.shape[0] != donor.shape[1]:
        raise ValueError("expected square conference and Hadamard matrices")
    a, h = len(c), len(donor)
    if not 0 < a-h < h or h % 2 or (a+2*h)%4 != 2:
        raise ValueError("mixed frame requires 0 < a-h < h and width 2 modulo 4")
    if (not np.array_equal(c,c.T) or np.any(c.diagonal()) or
            not np.all(abs(c)+np.eye(a,dtype=int)==1) or
            not np.array_equal(c@c.T,(a-1)*np.eye(a,dtype=int))):
        raise ValueError("invalid symmetric conference matrix")
    if not np.all(abs(donor)==1) or not np.array_equal(donor@donor.T,h*np.eye(h,dtype=int)):
        raise ValueError("invalid real Hadamard matrix")
    marker = index(marker)
    if not 0 <= marker < h:
        raise ValueError("marker must be a physical donor column")
    donor = donor*donor[:,marker:marker+1]
    signs = np.ones(a,dtype=int) if switch is None else _integers(switch,"switch")
    if signs.shape != (a,) or not np.all(abs(signs)==1):
        raise ValueError("switch must give one sign per conference axis")
    c = c*signs[:,None]*signs[None,:]
    if upper_axes is not None:
        upper_axes = tuple(map(index, upper_axes))
        if (len(upper_axes) != h or len(set(upper_axes)) != h or
                any(j<0 or j>=a for j in upper_axes)):
            raise ValueError("upper_axes must contain h distinct in-range axes")
    tails = _integers([plus_tail,minus_tail],"tails")
    if tails.shape != (2,2*h) or np.any((tails<0)|(tails>3)):
        raise ValueError("each tail must have 2h exponents in 0..3")
    diffs = np.bincount((tails[0]-tails[1])%4,minlength=4)
    if diffs[0]-diffs[2] != a-2*h or diffs[1] != diffs[3]:
        return None

    real, imag = np.array([1,0,-1,0])[tails], np.array([0,1,0,-1])[tails]
    def donor_scores(direction):
        return list(zip(*(donor@(part[:h] + direction*part[h:])
                          for row in range(2) for part in (real[row], imag[row]))))
    upper, lower = donor_scores(1), donor_scores(-1)
    first_scores = list(zip(-c.sum(axis=1), np.ones(a,dtype=int)))
    first_counts = Counter(first_scores)
    needed = Counter(key[:2] for key in upper)
    available = Counter(key[:2] for key in lower)
    if needed-first_counts or (first_counts-needed)-available:
        return None

    upper_counts, lower_counts = Counter(upper), Counter(lower)
    for selected in _upper_choices(_bins(first_scores,range(a)),needed,upper_axes):
        polarity = -np.ones(a,dtype=int)
        polarity[list(selected)] = 1
        second_real = -c@polarity
        target = [(*first_scores[j],second_real[j],polarity[j]) for j in range(a)]
        remaining = tuple(map(int,np.flatnonzero(polarity<0)))
        demand = Counter(target[j] for j in remaining)
        if Counter(target[j] for j in selected) != upper_counts or demand-lower_counts:
            continue
        by_axis = {key:deque(js) for key,js in _bins(target,selected).items()}
        by_label = {key:deque(js) for key,js in _bins(lower,range(h)).items()}
        order = tuple(by_axis[key].popleft() for key in upper) + remaining
        doubled = tuple(by_label[target[j]].popleft() for j in remaining)
        ways = 1
        for size in upper_counts.values():
            ways *= factorial(size)
        for key,size in demand.items():
            ways *= perm(lower_counts[key],size)
        arranged = c[np.ix_(order,order)]
        arranged.flags.writeable = donor.flags.writeable = False
        plus = (0,)*a + tuple(map(int,tails[0]))
        minus = (0,)*h + (2,)*(a-h) + tuple(map(int,tails[1]))
        return OpposedRowAlignment(arranged,donor,order,doubled,plus,minus,ways)
    return None
