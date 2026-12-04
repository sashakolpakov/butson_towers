"""Bounded fixed-margin diffusion along alternating rectangles of a Paley crop.

The stochastic part of each attempted move is sampled at its first exit.
Use --output to keep a reproducible audit of the full rows and columns.
"""
import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path
import random

import numpy as np


def gram_defect(core, target):
    packed = np.packbits(core, axis=1, bitorder="little")
    padded = np.pad(packed, ((0, 0), (0, (-packed.shape[1]) % 8)))
    packed = np.ascontiguousarray(padded).view(np.uint64)
    v = len(core)
    defect = np.empty((v, v), dtype=np.int16)
    for i, row in enumerate(packed):
        overlaps = np.bitwise_count(row & packed).sum(axis=1, dtype=np.int16)
        defect[i] = overlaps - target
    np.fill_diagonal(defect, 0)
    return defect


def energy(defect):
    return int(np.einsum("ij,ij->", defect, defect, dtype=np.int64))


def initial_core(order, prime):
    if not 8 <= order <= prime + 1 <= 16384 or order % 4 or prime % 4 != 3:
        raise ValueError("need 8 <= order <= p+1 <= 16384, order divisible by 4, p = 3 mod 4")
    if any(prime % d == 0 for d in range(2, isqrt(prime) + 1)):
        raise ValueError("Paley source modulus must be prime")
    # The diagonal is negative. The nonzero quadratic residues give plus entries.
    residues = np.zeros(prime, dtype=np.int8)
    labels = np.arange(1, prime, dtype=np.int64)
    residues[labels * labels % prime] = 1
    v = order - 1
    labels = np.arange(v)
    crop = residues[(labels[None, :] - labels[:, None]) % prime]
    core = crop.copy()
    r = order // 2 - 1
    row_load = np.zeros(v, dtype=np.int32)
    col_load = row_load.copy()
    for i, row in enumerate(core):
        excess = int(row.sum()) - r
        if excess:
            eligible = np.flatnonzero(row == int(excess > 0))
            chosen = eligible[np.argsort(col_load[eligible], kind="stable")[:abs(excess)]]
            row[chosen] ^= 1
            col_load[chosen] += 1
            row_load[i] += len(chosen)
    balance = core.sum(axis=0) - r
    heavy, light = list(np.flatnonzero(balance > 0)), list(np.flatnonzero(balance < 0))
    while heavy and light:
        a, b = heavy[-1], light[-1]
        count = min(balance[a], -balance[b])
        eligible = np.flatnonzero((core[:, a] == 1) & (core[:, b] == 0))
        chosen = eligible[np.argsort(row_load[eligible], kind="stable")[:count]]
        if len(chosen) != count:
            raise AssertionError("column transfer fell short")
        core[chosen, a], core[chosen, b] = 0, 1
        row_load[chosen] += 2
        balance[a] -= count
        balance[b] += count
        if balance[a] == 0:
            heavy.pop()
        if balance[b] == 0:
            light.pop()
    if np.any(core.sum(axis=0) != r) or np.any(core.sum(axis=1) != r):
        raise AssertionError("crop repair lost the margins")
    return crop, core


def summarize(defect):
    return dict(energy=energy(defect), failed_pairs=int(np.count_nonzero(defect)) // 2,
                max_absolute_intersection_defect=int(np.abs(defect).max()))


def run(order, prime, seed, steps, batch, *, tensor=False):
    if steps < 0 or batch < 1:
        raise ValueError("steps must be nonnegative and batch must be positive")
    rng = random.Random(seed)
    if tensor:
        from search.code.paley_tensor_crop import tensor_crop
        crop, core = tensor_crop(order, prime)
    else:
        crop, core = initial_core(order, prime)
    v = len(core)
    target = order // 4 - 1
    defect = gram_defect(core, target)
    initial = summarize(defect)
    current = initial["energy"]
    initial_distance = int(np.count_nonzero(crop != core))
    marks = [dict(step=0, energy=current)]
    offered = retracted = accepted = scored = completed = 0
    for step in range(1, steps + 1):
        if not current:
            break
        completed = step
        if (step - 1) % 128 == 0:
            # Keep a static candidate pool between refreshes. Recheck every proposed cell.
            imperfect = np.argwhere(core != crop)
            pools = [imperfect[core[tuple(imperfect.T)] == b].tolist() for b in (0, 1)]
        best = 0
        move = None
        for j in range(batch):
            pool_bit = rng.randrange(2)
            pool = pools[pool_bit]
            if j % 4 and len(pool) >= 2:
                (a, c), (b, d) = rng.sample(pool, 2)
            else:
                a, b = rng.sample(range(v), 2)
                c, d = rng.sample(range(v), 2)
            if a == b or c == d or core[a, c] != core[b, d] or core[a, d] != core[b, c] or core[a, c] == core[a, d]:
                continue
            if not core[a, c]:
                c, d = d, c
            change = core[:, d] - core[:, c]
            change[a] = change[b] = 0
            delta = 4 * (int(np.dot((defect[a] - defect[b]).astype(np.int64), change))
                         + np.count_nonzero(change))
            scored += 1
            if delta < best:
                best, move = int(delta), (a, b, c, d, change)
        if move is not None:
            offered += 1
            # Initial deterministic travel to 1/2, then standard Brownian
            # motion on [0,1] until absorption. Its exact exit law is a fair bit.
            if not rng.getrandbits(1):
                retracted += 1
            else:
                a, b, c, d, change = move
                defect[a] += change
                defect[b] -= change
                defect[:, a] += change
                defect[:, b] -= change
                core[a, c], core[a, d], core[b, c], core[b, d] = 0, 1, 1, 0
                current += best
                accepted += 1
        if step % max(1, steps // 10) == 0 or current == 0:
            marks.append(dict(step=step, energy=current))
    if marks[-1]["step"] != completed:
        marks.append(dict(step=completed, energy=current))
    if not np.array_equal(defect, gram_defect(core, target)):
        raise AssertionError("incremental row Gram replay failed")
    rows = summarize(defect)
    cols = summarize(gram_defect(core.T, target))
    r = order // 2 - 1
    if rows["energy"] != current or cols["energy"] != current:
        raise AssertionError("energy disagreement")
    if np.any(core.sum(axis=0) != r) or np.any(core.sum(axis=1) != r):
        raise AssertionError("wrong final margins")
    source = dict(paley_source_order=prime+1)
    if tensor:
        source.update(crop_kind="H4 tensor dephased Paley core", parent_order=4*(prime+1))
    return dict(schema="paley-crop-rectangle-diffusion-v1", order=order, core_size=v, margin=r,
                **source, seed=seed, requested_steps=steps, completed_steps=completed,
                candidates_per_step=batch, candidates_scored=scored, diffusion_excursions=offered,
                returned_to_start=retracted, moved_to_other_vertex=accepted,
                diffusion="deterministic travel to midpoint; exact unbiased Brownian exit from [0,1]; downhill edges selected by exact vertex energy",
                energy_definition="ordered sum of squared off-diagonal binary row intersection errors",
                source_crop_edits=initial_distance, initial_rows=initial, history=marks,
                final_rows=rows, final_columns=cols, final_sign_gram_energy=16*current,
                margins_verified=True, zero_energy=current == 0,
                numpy_version=np.__version__,
                final_core_sha256=hashlib.sha256(core.tobytes()).hexdigest(),
                final_binary_rows_hex=([hex(int.from_bytes(row, "little")) for row in
                                        np.packbits(core, axis=1, bitorder="little")] if current == 0 else None))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--prime", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--steps", type=int, required=True)
    parser.add_argument("--batch", type=int, default=24)
    parser.add_argument("--tensor", action="store_true",
                        help="start from the nearest matching repair of a Walsh times Paley crop (order = 4p)")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = run(args.order, args.prime, args.seed, args.steps, args.batch, tensor=args.tensor)
    output = json.dumps(result, indent=2) + "\n"
    if args.output:
        with args.output.open("x") as stream:
            stream.write(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
