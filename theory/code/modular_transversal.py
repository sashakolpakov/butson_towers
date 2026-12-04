"""One exact-margin mod-8 transvection from a principal crop of a symmetric Hadamard."""

import argparse
from itertools import combinations
import json
from math import gcd, isqrt
from pathlib import Path
from random import Random

from .modular_pair_walk import _assemble, toggle_regular_rows
from .signed_birkhoff_walk import verify_hadamard_bits
from .signed_gram_threshold import transpose


TYPES = (3, 0, 5, 6)
TYPE_SIGNS = ((1, 1, 1, 1), (1, -1, 1, -1), (1, -1, -1, 1), (1, 1, -1, -1))


def symmetric_crop(source, length, rng, *, mode="square"):
    """Crop a normalized symmetric source or the symmetric square of a Hadamard."""
    h = len(source)
    if mode not in ("square", "symmetric"):
        raise ValueError("source mode must be square or symmetric")
    order = h*h if mode == "square" else h
    if type(length) is not int or not 2 <= length < order:
        raise ValueError(f"the crop length must lie between 2 and {order-1}")
    certificate = verify_hadamard_bits(source)
    if source[0] != (1 << h)-1 or any(not (x & 1) for x in source):
        raise ValueError("the supplied Hadamard must have an all-positive border")
    labels = sorted(rng.sample(range(1, order), length))
    if mode == "symmetric":
        if tuple(source) != transpose(source):
            raise ValueError("direct cropping requires a symmetric Hadamard")
        rows = [(1 << i) | sum(((source[a] >> b) & 1) << j for j, b in enumerate(labels))
                for i, a in enumerate(labels)]
        return rows, labels, certificate
    # The square lift K[(a,b),(c,d)] = H[a,d] H[c,b] has positive diagonal.
    coords = [divmod(i, h) for i in labels]
    rows = [sum(1 << j for j, (c, d) in enumerate(coords)
                if ((source[a] >> d) ^ (source[c] >> b)) & 1 == 0)
            for a, b in coords]
    return rows, labels, certificate


def regularize_symmetric(crop, signed_sum):
    """Repair the off-diagonal simple graph while keeping every diagonal sign positive."""
    n = len(crop)
    if (n + signed_sum) % 2:
        raise ValueError("signed sum has the wrong parity")
    degree = (n + signed_sum)//2 - 1
    if not 0 <= degree < n or (n * degree) % 2:
        raise ValueError("regular positive-diagonal signing is infeasible")
    if tuple(crop) != transpose(crop) or any(not (x >> i & 1) for i, x in enumerate(crop)):
        raise ValueError("the crop must be symmetric with positive diagonal")
    full = (1 << n)-1
    rows = list(crop)
    degrees = [x.bit_count()-1 for x in rows]
    edits = [0]*n

    def toggle(i, j, change):
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
        degrees[i] += change
        degrees[j] += change
        edits[i] += 1
        edits[j] += 1

    needed = (n * degree - sum(degrees))//2
    for _ in range(abs(needed)):
        order = sorted(range(n), key=edits.__getitem__)
        for i in order:
            available = (rows[i] ^ full) if needed > 0 else (rows[i] ^ (1 << i))
            if available:
                j = next(j for j in order if available >> j & 1)
                toggle(i, j, 1 if needed > 0 else -1)
                break
    surplus = [i for i in range(n) if degrees[i] > degree]
    deficit = [j for j in range(n) if degrees[j] < degree]
    transfers = 0
    while surplus and deficit:
        i, j = surplus[-1], deficit[-1]
        candidates = rows[i] & ~rows[j] & ~(1 << i)
        # j is already excluded by its positive diagonal.
        k = min((k for k in range(n) if candidates >> k & 1), key=edits.__getitem__)
        toggle(i, k, -1)
        toggle(j, k, 1)
        transfers += 1
        if degrees[i] == degree:
            surplus.pop()
        if degrees[j] == degree:
            deficit.pop()
    if any(row.bit_count() != degree+1 for row in rows) or tuple(rows) != transpose(rows):
        raise AssertionError("symmetric degree repair failed")
    distance = [(x ^ y).bit_count() for x, y in zip(rows, crop)]
    stats = dict(signed_sum=signed_sum, total_edge_adjustments=abs(needed),
                 transfers=transfers, max_edits_per_line=max(edits),
                 max_changed_entries_per_line=max(distance))
    return rows, stats


def quality_starter(crop, *, skew="regular"):
    if skew not in ("regular", "crop"):
        raise ValueError("skew must be regular or crop")
    length = len(crop)
    t = 0 if length % 2 == 0 else (1 if length % 4 == 3 else -1)
    ordinary, ordinary_stats = regularize_symmetric(crop, -t)
    if t:
        distinguished, distinguished_stats = regularize_symmetric(crop, 3*t)
    else:
        distinguished, distinguished_stats = ordinary, ordinary_stats
    # Type 3 is the distinguished type. The cyclic types 0,5,6 give the
    # three rows and columns of the skew core of a normalized Hadamard H4.
    types = TYPES*length
    parity = [(kind & 3).bit_count() % 2 for kind in types]
    orientations = []
    for i, left in enumerate(types):
        row = []
        for j, right in enumerate(types):
            if left == right == 3:
                block = distinguished
            elif skew == "crop" and 3 not in (left, right) and left != right:
                block = crop
            else:
                block = ordinary
            positive = (block[i//4] >> (j//4)) & 1
            if TYPE_SIGNS[i%4][j%4] < 0:
                positive ^= 1
            row.append((1 ^ positive) ^ parity[i])
        if sum(row) % 2 or row[i] != (left == 0):
            raise AssertionError("orientation parity or diagonal constraint failed")
        orientations.append(row)
    starter = _assemble(types, orientations)
    selected = (0, 1, *(3+2*i+s for i, s in enumerate(parity)))
    return starter, selected, dict(ordinary=ordinary_stats, distinguished=distinguished_stats)


def _gram_statistics(rows):
    n = len(rows)
    energy = peak = divisor = 0
    for left, right in combinations(rows, 2):
        value = abs(n-2*(left ^ right).bit_count())
        energy += 2*value*value
        peak = max(peak, value)
        divisor = gcd(divisor, value)
    return dict(energy=energy, peak=peak, offdiagonal_gcd=divisor)


def _audit(core_rows):
    n = len(core_rows)+1
    rows = ((1 << n)-1, *(1 | (x << 1) for x in core_rows))
    columns = transpose(rows)
    if any(x.bit_count() != n//2 for x in rows[1:]+columns[1:]):
        raise AssertionError("bordered row or column sums differ from zero")
    row, column = _gram_statistics(rows), _gram_statistics(columns)
    if row["energy"] != column["energy"] or row["offdiagonal_gcd"] % 8 or column["offdiagonal_gcd"] % 8:
        raise AssertionError("exact Gram energy or mod-8 check failed")
    return dict(row=row, column=column, core_energy=row["energy"]//16,
                exact_margins_verified=True, both_grams_mod8_verified=True)


def run_transversal(length, *, seed=3, source=None, skew="regular", source_mode="square"):
    if type(length) is not int or length < 2:
        raise ValueError("length must be an integer at least two")
    if source is None:
        minimum = length if source_mode == "symmetric" else isqrt(length)
        h = 1 << minimum.bit_length()
        source = [sum(1 << j for j in range(h) if (i & j).bit_count() % 2 == 0)
                  for i in range(h)]
    crop, labels, certificate = symmetric_crop(source, length, Random(seed), mode=source_mode)
    if source_mode == "symmetric":
        crop_info = dict(retained_source_indices=labels,
                         positive_diagonal_edits=sum(not (source[i] >> i & 1) for i in labels))
    else:
        crop_info = dict(retained_square_indices=labels, positive_diagonal_edits=0)
    starter, selected, repairs = quality_starter(crop, skew=skew)
    before = _audit(starter.rows)
    active = toggle_regular_rows(starter.rows, selected)
    expected = 3 | sum(1 << (3+2*i) for i in range(4*length))
    if active != expected:
        raise AssertionError("the transversal did not select the prescribed columns")
    after = _audit(starter.rows)
    return dict(length=length, real_order=8*length+4, seed=seed, skew=skew,
                source_mode=source_mode, source_certificate=certificate, **crop_info, symmetric_repairs=repairs,
                selected_core_rows=list(selected), active_core_columns_hex=hex(active),
                initial=before, final=after, final_core_rows_hex=[hex(x) for x in starter.rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--length", type=int, default=15)
    parser.add_argument("--seed", type=int, default=3)
    parser.add_argument("--skew", choices=("regular", "crop"), default="regular",
                        help="block used on the cyclic edges between ordinary types")
    parser.add_argument("--source", type=Path, help="normalized Hadamard rows_hex certificate")
    parser.add_argument("--source-mode", choices=("square", "symmetric"), default="square",
                        help="form the symmetric square or crop a symmetric source directly")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    source = None
    if args.source:
        source = [int(x, 16) for x in json.loads(args.source.read_text())["rows_hex"]]
    result = run_transversal(args.length, seed=args.seed, source=source, skew=args.skew,
                             source_mode=args.source_mode)
    rendered = json.dumps(result, indent=2)+"\n"
    if args.output:
        with args.output.open("x") as handle:
            handle.write(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
