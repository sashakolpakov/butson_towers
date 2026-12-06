"""Choose fourth-root columns across four independently reordered local donors."""

from collections import defaultdict
from dataclasses import dataclass, replace
from fractions import Fraction
from itertools import combinations, product
from math import lcm
from operator import index

from sympy import Matrix, ones, zeros

from .quaternary_donor_anchors import iter_donor_anchor_matches
from .quaternary_donor_column_completion import complete_donor_from_column_types, complete_donor_terminal_columns
from .quaternary_four_bank_transfer import FourBankTransfer, _check_tight, _donors_and_labels, _transfer_donors
from .quaternary_panel_gluing import _literal
from .quaternary_pair_resampling import quarter_section, sample_conflict_free
from .quaternary_prefix_completion import complete_quaternary_prefix
from .quaternary_tail_candidates import _inner, _prefix_rows
from .quaternary_tail_lp import _box_fit


def _direction(col):
    return tuple((e-col[0]) % 4 for e in col) if col else ()


def _column_types(donor, ids):
    types = defaultdict(list)
    for j in range(len(donor)):
        types[_direction(tuple(donor[i][j] for i in ids))].append(j)
    return dict(types)


def _possible_columns(left, positions, retained, types):
    first, second = retained
    omitted = tuple(i for g, ids in enumerate(positions) if g not in retained for i in ids)
    pivot = _literal([left[i] for i in omitted]).H
    inverse = -pivot.inv(method="DM")
    directions = [tuple(types[g]) for g in retained]
    # At every candidate coordinate the t missing entries are forced. Compute
    # each bank's contribution once per projective direction, without floats.
    contributions = []
    for g, words in zip(retained, directions):
        gram_factor = inverse * _literal([left[i] for i in positions[g]]).H
        values = gram_factor * _literal(words).T
        contributions.append([tuple(z.expand().as_real_imag() for z in values.col(j))
                              for j in range(values.cols)])
    scale = lcm(*(int(x.q) for bank in contributions for col in bank
                  for entry in col for x in entry))
    a, b = [[tuple((int(x*scale), int(y*scale)) for x,y in col) for col in bank]
            for bank in contributions]
    units = {(scale,0):0, (0,scale):1, (-scale,0):2, (0,-scale):3}
    n = len(left)
    for v, raw in zip(directions[1], b):
        rotated = raw
        for phase in range(4):
            for u, fixed in zip(directions[0], a):
                forced = []
                for (x,y), (r,s) in zip(fixed, rotated):
                    value = units.get((x+r,y+s))
                    if value is None:
                        break
                    forced.append(value)
                if len(forced) != len(omitted):
                    continue
                col = [0]*n
                for i,e in zip(positions[first],u):
                    col[i] = e
                for i,e in zip(positions[second],v):
                    col[i] = (e+phase) % 4
                for i,e in zip(omitted,forced):
                    col[i] = e
                patterns = tuple(_direction(tuple(col[i] for i in group)) for group in positions)
                if all(p in table for p,table in zip(patterns,types)):
                    yield tuple(col), patterns
            rotated = tuple((-y,x) for x,y in rotated)


@dataclass(frozen=True)
class ColumnPackingResult:
    square: tuple
    chosen: tuple
    transfer: FourBankTransfer | None


@dataclass(frozen=True)
class ColumnPoolCertificate:
    bank: int
    positions: tuple
    domains: tuple
    expected_conflicts: tuple
    fixed_position: int | None


@dataclass(frozen=True)
class ColumnWeightCertificate:
    """A rational affine dimension, or None for inconsistent equations."""

    dimension: int | None
    forced_weights: tuple
    transfer: FourBankTransfer | None

    @property
    def excludes_transfer(self):
        return self.dimension is None or any(x not in (None,0,1) for x in self.forced_weights)


@dataclass(frozen=True)
class FractionalColumnCertificate:
    weights: tuple[Fraction, ...]
    outside_mass: Fraction
    transfer: FourBankTransfer | None


class DonorColumnPools:
    """The entire projective column catalogue for given donors and matched rows.

    Entries throughout are exponents of i. Source row labels have the same
    meaning as in four_bank_transfer. Each new donor can independently
    permute and phase its columns. The old left panel stays literal.
    """

    def __init__(self, old_donors, old_selected, new_donors, new_selected):
        old, unused, new, selected, t = _transfer_donors(
            old_donors, old_selected, new_donors, new_selected)
        self.old, self.unused, self.new, self.selected = old, unused, new, selected
        self.width = t+2
        self.left = tuple(old[g][i] for g in range(4) for i in unused[g])
        positions = []
        start = 0
        for ids in unused:
            positions.append(tuple(range(start,start+len(ids))))
            start += len(ids)
        self.positions = tuple(positions)
        self.types = tuple(_column_types(h, ids) for h,ids in zip(new,selected))
        # Any omitted pair of total size t is an invertible pivot. Use the
        # two retained groups with the fewest projective pairs to try.
        pairs = [pair for pair in combinations(range(4),2)
                 if sum(len(positions[g]) for g in pair)==self.width]
        retained = min(pairs, key=lambda pair: len(self.types[pair[0]])*len(self.types[pair[1]]))
        catalogue = tuple(_possible_columns(self.left, positions, retained, self.types))
        self.columns = tuple(col for col,_ in catalogue)
        self.patterns = tuple(patterns for _,patterns in catalogue)

    def _column_weight_system(self):
        k = len(self.columns)
        if not k:
            return None
        n = len(self.left)
        gram = [[0]*k for _ in range(k)]
        target = []
        for i,(col,patterns) in enumerate(zip(self.columns,self.patterns)):
            gram[i][i] = n*n+4
            target.append(n*n+sum(len(table[p]) for table,p in zip(self.types,patterns)))
            for j in range(i):
                score = _inner(col,self.columns[j])
                same = sum(a==b for a,b in zip(patterns,self.patterns[j]))
                value = int(score.x)**2+int(score.y)**2+same
                gram[i][j] = gram[j][i] = value
        target_norm = self.width*n*n+sum(len(ids)**2 for table in self.types for ids in table.values())
        equations = [row+[value] for row,value in zip(gram,target)]
        equations.append(target+[target_norm])
        reduced,pivots = Matrix(equations).to_DM().rref()
        if k in pivots:
            return None
        free = tuple(j for j in range(k) if j not in pivots)
        return reduced.to_Matrix(),pivots,free

    def column_weight_certificate(self):
        """Solve the linear donor count and Gram equations over the rationals.

        Unforced coordinates are None. A nonbinary forced coordinate or an
        inconsistent system rules out the entire column-monomial orbit.
        A unique binary solution reconstructs the square and four donors.
        The linear system has one variable per surviving catalogue line.
        """
        system = self._column_weight_system()
        k = len(self.columns)
        if system is None:
            return ColumnWeightCertificate(None,(None,)*k,None)
        rref,pivots,free = system
        forced = [None]*k
        for i,j in enumerate(pivots):
            if all(rref[i,c]==0 for c in free):
                forced[j] = Fraction(rref[i,k])
        transfer = None
        if not free and all(x in (0,1) for x in forced):
            transfer = self.finish(tuple(i for i,x in enumerate(forced) if x==1)).transfer
        return ColumnWeightCertificate(len(free),tuple(forced),transfer)

    def iter_weight_transfers(self):
        """Yield all compatible projective column sets, once per set.

        If the rational affine solution space has dimension f, there are at
        most 2**f binary assignments to test. Global column order and phase
        are fixed for each output. Indistinguishable unused donor labels can
        still give different states for the next step.
        """
        system = self._column_weight_system()
        if system is None:
            return
        rref,pivots,free = system
        k = len(self.columns)
        for bits in product(range(2),repeat=len(free)):
            ones = {j for j,b in zip(free,bits) if b}
            selected = set(ones)
            for i,j in enumerate(pivots):
                value = rref[i,k]-sum(rref[i,c] for c in ones)
                if value not in (0,1):
                    break
                if value:
                    selected.add(j)
            else:
                yield self.finish(tuple(sorted(selected))).transfer

    def fractional_weight_certificate(self):
        """Find a vertex of the nonnegative Gram and donor-count polytope.

        None proves the prescribed orbit is fractionally infeasible. Otherwise
        return exact weights and try the columns of largest weight. Outside
        mass < 1 guarantees this choice. A vertex with at most width+2 active
        columns is itself integral at these physical orders.
        """
        system = self._column_weight_system()
        if system is None:
            return None
        rref, pivots, free = system
        k = len(self.columns)
        origin = zeros(k, 1)
        directions = zeros(k, len(free))
        for i, j in enumerate(pivots):
            origin[j] = rref[i, k]
            for h, c in enumerate(free):
                directions[j, h] = -rref[i, c]
        for h, c in enumerate(free):
            directions[c, h] = 1
        # The exact box solver certifies feasibility or infeasibility in
        # the reduced affine space. Then move within its face to a vertex.
        fit = _box_fit(2*origin - ones(k, 1), -2*directions)
        if fit is None:
            return None
        point = origin + directions*fit
        while True:
            active = [i for i in range(k) if point[i] in (0, 1)]
            null = directions[active, :].nullspace()
            if not null:
                break
            step = directions*null[0]
            upper = min((1-u)/v if v > 0 else -u/v for u, v in zip(point, step) if v)
            point += upper*step
        weights = tuple(map(Fraction, point))
        order = sorted(range(k), key=weights.__getitem__, reverse=True)
        chosen = tuple(order[:self.width])
        outside = sum((weights[i] for i in order[self.width:]), Fraction())
        patterns_fit = all(
            sorted(self.patterns[i][g] for i in chosen)
            == sorted(pattern for pattern, labels in table.items() for _ in labels)
            for g, table in enumerate(self.types))
        perpendicular = all(not _inner(self.columns[i], self.columns[j])
                            for i, j in combinations(chosen, 2))
        transfer = self.finish(chosen).transfer if patterns_fit and perpendicular else None
        return FractionalColumnCertificate(weights, outside, transfer)

    def transfer_from_unit_weights(self, weights=None):
        """Finish a fractional resolution while retaining every unit-weight line.

        Supply exact feasible catalogue weights or let the linear program
        choose a vertex. Zero-weight lines are also available for the suffix.
        None means that no reusable transfer keeps these particular unit
        lines, or that the weight system is infeasible in the automatic case.
        """
        if weights is None:
            certificate = self.fractional_weight_certificate()
            if certificate is None or certificate.transfer is not None:
                return certificate.transfer if certificate else None
            weights = certificate.weights
        else:
            weights = tuple(map(Fraction, weights))
            if len(weights) != len(self.columns) or any(x < 0 or x > 1 for x in weights):
                raise ValueError("supply one feasible weight per catalogue line")
            system = self._column_weight_system()
            if system is None:
                raise ValueError("the catalogue weight system is inconsistent")
            rref, pivots, free = system
            if any(weights[j] + sum(rref[row, c]*weights[c] for c in free) != rref[row, -1]
                   for row, j in enumerate(pivots)):
                raise ValueError("weights must satisfy the donor counts and the full Gram")

        fixed = tuple(i for i, x in enumerate(weights) if x == 1)
        needed = [{p: len(labels) for p, labels in table.items()} for table in self.types]
        for i in fixed:
            for counts, p in zip(needed, self.patterns[i]):
                counts[p] -= 1
        choices = tuple(i for i, types in enumerate(self.patterns)
                        if weights[i] != 1 and all(counts[p] for counts, p in zip(needed, types))
                        and all(not _inner(self.columns[i], self.columns[j]) for j in fixed))

        def extend(chosen, candidates):
            if self.width - len(chosen) <= 1:
                return self.finish(chosen).transfer
            smallest = None
            for g, counts in enumerate(needed):
                for p, count in counts.items():
                    if not count:
                        continue
                    domain = tuple(i for i in candidates if self.patterns[i][g] == p)
                    if len(domain) < count:
                        return None
                    if smallest is None or len(domain) < len(smallest):
                        smallest = domain
            for i in smallest:
                types = self.patterns[i]
                for counts, p in zip(needed, types):
                    counts[p] -= 1
                later = tuple(j for j in candidates if j != i
                              and all(counts[p] for counts, p in zip(needed, self.patterns[j]))
                              and not _inner(self.columns[i], self.columns[j]))
                found = extend(chosen + (i,), later)
                for counts, p in zip(needed, types):
                    counts[p] += 1
                if found is not None:
                    return found
            return None

        return extend(fixed, choices)

    @staticmethod
    def _certify(bank, domains, conflict, fixed):
        by_domains = {}
        def risk(first, second):
            key = tuple(sorted((first,second)))
            if key not in by_domains:
                a,b = key
                failures = sum(conflict(x,y) for x in a for y in b)
                by_domains[key] = Fraction(failures,len(a)*len(b))
            return by_domains[key]
        result = quarter_section(domains,risk,fixed)
        return None if result is None else ColumnPoolCertificate(bank,*result,fixed)

    def quarter_certificate(self, *, pin_one=True):
        """Try all four anchor banks, with up to three omitted positions.

        Each remaining position samples uniformly from its local projective
        column type. If the unconditioned families fail, pin_one also tries
        fixing one column and restricting the others to perpendicular lines.
        The reported fractions concern the resulting independent draws.
        """
        costs = {}
        def conflict(x,y):
            key = (min(x,y),max(x,y))
            if key not in costs:
                costs[key] = bool(_inner(self.columns[x],self.columns[y]))
            return costs[key]

        all_domains = []
        for g,(donor,rows) in enumerate(zip(self.new,self.selected)):
            by_type = defaultdict(list)
            for i,patterns in enumerate(self.patterns):
                by_type[patterns[g]].append(i)
            domains = [tuple(by_type[_direction(tuple(donor[i][j] for i in rows))])
                       for j in range(self.width)]
            all_domains.append(domains)
            cert = self._certify(g,domains,conflict,None)
            if cert is not None:
                return cert
        if pin_one:
            for g,domains in enumerate(all_domains):
                if sum(bool(domain) for domain in domains)<self.width-3:
                    continue
                for slot,domain in enumerate(domains):
                    for z in domain:
                        reduced = [(z,) if i==slot else tuple(r for r in pool if not conflict(r,z))
                                   for i,pool in enumerate(domains)]
                        cert = self._certify(g,reduced,conflict,slot)
                        if cert is not None:
                            return cert
        return None

    def sample_square(self, *, seed=None, pin_one=True):
        """Redraw a conflicting pair until a certified choice gives a full square.

        Return (certificate, pair redraw count, ColumnPackingResult), or None
        if no tested assignment passes. Each redraw changes only two column
        choices and retests only incident pairs. A local donor transfer is
        optional here, since the other banks' column labels can recur.
        """
        cert = self.quarter_certificate(pin_one=pin_one)
        if cert is None:
            return None
        chosen,redraws = sample_conflict_free(cert.domains,
            lambda i,j: bool(_inner(self.columns[i],self.columns[j])), seed=seed)
        square = self._complete_square(chosen)
        t = len(self.left[0])
        updated = []
        for donor,ids,group in zip(self.new,self.selected,self.positions):
            bank = tuple(square[i][t:] for i in group)
            h = complete_donor_from_column_types(donor,ids,bank)
            if h is None:
                return cert,redraws,ColumnPackingResult(square,chosen,None)
            updated.append(h)
        transfer = FourBankTransfer(square,self.old,self.unused,tuple(updated),self.selected,())
        return cert,redraws,ColumnPackingResult(square,chosen,transfer)

    def _complete_square(self, chosen):
        prefix = tuple(zip(*self.left))+tuple(self.columns[i] for i in chosen)
        completed = complete_quaternary_prefix(prefix)
        if completed is None:
            raise ArithmeticError("a width with at most three missing columns failed completion")
        return tuple(tuple(map(int,row)) for row in zip(*completed.tolist()))

    def _packing(self, target, required=()):
        n = len(self.columns)
        if n < target:
            return None
        conflicts = [0]*n
        for i,j in combinations(range(n),2):
            if _inner(self.columns[i],self.columns[j]):
                conflicts[i] |= 1<<j
                conflicts[j] |= 1<<i
        capacities = []
        for g,table in enumerate(self.types):
            members = defaultdict(int)
            for i,patterns in enumerate(self.patterns):
                members[patterns[g]] |= 1<<i
            capacities.extend((bits,len(table[p])) for p,bits in members.items()
                              if bits.bit_count()>len(table[p]))

        pinned = sum(1<<i for i in required)
        initial = (1<<n)-1
        for i in required:
            initial &= ~conflicts[i]
        if pinned & initial != pinned:
            return None
        pending = [initial]
        while pending:
            live = pending.pop()
            if live.bit_count() < target:
                continue
            # A surviving solution must omit at least one member of a
            # conflicting pair or of a minimally overfilled donor class.
            obstruction = 0
            for i,neighbors in enumerate(conflicts):
                hits = neighbors & live
                if (live>>i)&1 and hits:
                    obstruction = (1<<i) | (hits & -hits)
                    break
            if not obstruction:
                for members,capacity in capacities:
                    hits = members & live
                    if hits.bit_count()>capacity:
                        for _ in range(capacity+1):
                            bit = hits & -hits
                            obstruction |= bit
                            hits ^= bit
                        break
            if not obstruction:
                return required+tuple(i for i in range(n) if (live>>i)&1 and not (pinned>>i)&1)
            obstruction &= ~pinned
            while obstruction:
                bit = obstruction & -obstruction
                pending.append(live ^ bit)
                obstruction ^= bit
        return None

    def finish(self, chosen):
        """Complete a supplied capacity-respecting orthogonal packing missing at most three.

        The returned square always keeps all left columns. With <=1 missing
        column all four updated donors are guaranteed. At two or three we
        test the unfilled suffix of each donor for a flat local completion
        using a deterministic assignment of indistinguishable donor labels.
        A missing transfer leaves the square valid.
        """
        chosen = tuple(map(index,chosen))
        d = self.width-len(chosen)
        if (d not in range(4) or len(set(chosen))!=len(chosen)
                or any(i<0 or i>=len(self.columns) for i in chosen)):
            raise ValueError("supply distinct catalogue indices leaving zero to three columns")
        assignments = []
        for g,(donor,labels,group) in enumerate(zip(self.new,self.selected,self.positions)):
            used = defaultdict(int)
            order, phases = [], []
            for i in chosen:
                p = self.patterns[i][g]
                if used[p] >= len(self.types[g][p]):
                    raise ValueError("the packing exceeds a donor column multiplicity")
                j = self.types[g][p][used[p]]
                used[p] += 1
                order.append(j)
                phases.append((self.columns[i][group[0]]-donor[labels[0]][j]) % 4 if labels else 0)
            seen = set(order)
            order.extend(j for j in range(self.width) if j not in seen)
            phases.extend((0,)*d)
            assignments.append(tuple(tuple((row[j]+e)%4 for j,e in zip(order,phases))
                                     for row in donor))
        square = self._complete_square(chosen)
        updated = []
        for h,ids,positions in zip(assignments,self.selected,self.positions):
            if d:
                missing = [square[i][-d:] for i in positions]
                h = complete_donor_terminal_columns(h,ids,missing,missing_columns=d)
                if h is None:
                    if d == 1:
                        raise ArithmeticError("one missing donor column must extend")
                    return ColumnPackingResult(square,chosen,None)
            updated.append(h)
        transfer = FourBankTransfer(square,self.old,self.unused,tuple(updated),self.selected,())
        return ColumnPackingResult(square,chosen,transfer)

    def find_transfer(self, anchors=()):
        """Find a reusable transfer in the full independent column-monomial orbits.

        None certifies no such transfer for these donors and fixed row labels.
        Supply optional anchor columns in physical row order. They occupy
        the first right positions with their literal phases in the result.
        One missing column is filled exactly in both the square and donors.
        """
        anchors,_ = _prefix_rows(anchors,len(self.left))
        if len(anchors)>self.width or any(_inner(a,col) for a in anchors for col in zip(*self.left)):
            raise ValueError("anchors must fit the right wing and be perpendicular to the left columns")
        lookup = {_direction(col):i for i,col in enumerate(self.columns)}
        required = tuple(lookup.get(_direction(col)) for col in anchors)
        if None in required:
            return None
        chosen = self._packing(self.width-1,required)
        if chosen is None:
            return None
        result = self.finish(chosen).transfer
        shifts = tuple((a[0]-self.columns[i][0]) % 4 for a,i in zip(anchors,required))
        if not any(shifts):
            return result
        t = len(self.left[0])
        gauge = shifts+(0,)*(self.width-len(shifts))
        def phase(row):
            return tuple((x+y)%4 for x,y in zip(row,gauge))
        return replace(result, square=tuple(row[:t]+phase(row[t:]) for row in result.square),
                       new_donors=tuple(tuple(phase(row) for row in donor) for donor in result.new_donors))

    def find_square(self):
        """Find any packing through width minus three and return its completed square.

        None excludes these packings. A successful result also reports a
        reusable transfer if the chosen local donor completions work.
        """
        chosen = self._packing(self.width-3)
        return self.finish(chosen) if chosen is not None else None


def transfer_from_anchor_columns(old_donors, old_selected, new_donors, anchors, *,
                                 new_selected=None, anchor_columns=None, require_separating=False):
    """Find a transfer containing the supplied anchors, allowing new donor row phases.

    Each anchor is one physical column in old-unused row order. Optionally
    supply four lists of new donor row labels or anchor column labels; None
    entries are unknown. Row labels default to unknown. With separating
    signatures the ordered anchor guesses uniquely identify rows for fixed
    relative anchor phases. Nonseparating signatures can entail factorial
    work if many row labels are unknown. The returned square keeps the left
    panel and starts its right wing with the literal anchors. None excludes
    the searched donor assignments, with the specified constraints.
    """
    old,used,t = _donors_and_labels(old_donors,old_selected)
    _check_tight([old[g][i] for g in range(4) for i in used[g]],"old")
    if sum(map(len,used)) != 2*t-2:
        raise ValueError("the old selected panel must have 2t-2 rows")
    new,_,w = _donors_and_labels(new_donors,((),)*4,t+2)
    left = tuple(old[g][i] for g in range(4) for i in range(t) if i not in used[g])
    anchors,_ = _prefix_rows(anchors,len(left))
    if (not 1<=len(anchors)<=w or
            any(_inner(col,a) for col in zip(*left) for a in anchors)):
        raise ValueError("supply one to w orthogonal anchor columns perpendicular to the left panel")
    labels = (None,)*4 if new_selected is None else tuple(new_selected)
    cols = ((None,)*len(anchors),)*4 if anchor_columns is None else tuple(anchor_columns)
    if len(labels)!=4 or len(cols)!=4:
        raise ValueError("row and anchor column label lists must each have four groups")
    blocks = []
    start = 0
    for ids in used:
        stop = start+t-len(ids)
        blocks.append(tuple(tuple(a[i] for a in anchors) for i in range(start,stop)))
        start = stop

    def search(matches):
        g = len(matches)
        if g==4:
            pools = DonorColumnPools(old,used,tuple(x.donor for x in matches),
                                     tuple(x.selected for x in matches))
            return pools.find_transfer(anchors)
        target_cols = cols[g] if cols[g] is not None else (None,)*len(anchors)
        for match in iter_donor_anchor_matches(new[g],blocks[g],selected=labels[g],
                                               anchor_columns=target_cols,
                                               require_separating=require_separating):
            result = search(matches+(match,))
            if result is not None:
                return result
        return None

    return search(())
