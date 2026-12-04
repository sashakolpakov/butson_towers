"""Exact replay of a monotone sequence of rank-two source isometries."""

import numpy as np

from .sparse_gram_blocks import paley_control, sparse_gram_blocks


def descent_control(t=8):
    if t < 4 or t % 4:
        raise ValueError("the finite control needs a positive multiple of four")
    seed = paley_control()
    k = 8
    skew = seed[:k, :k]+2*np.eye(k, dtype=np.int64)
    library = seed[:k, 64:]
    c = np.ones((t, t), dtype=np.int64)

    def make_square():
        outer = np.block([[c, -c], [-c, c]])
        raw = sparse_gram_blocks(outer, skew, library)
        return raw[-1, -1]*raw[-1]*raw[:, -1, None]*raw

    def energy(x):
        dots = (x @ x.T)[np.triu_indices(len(x), 1)]
        return int(dots @ dots)

    x = make_square()
    energies = [energy(x)]
    while True:
        square = c @ c
        cube = square @ c
        score = c*(k*cube-3*square)-(2*t*k-6)
        i, j = np.unravel_index(np.argmax(np.triu(score, 1)), score.shape)
        if i >= j or score[i, j] <= 0:
            break

        old_bits = (1-x)//2
        indicators = []
        for label in (i, j):
            mask = np.zeros(len(x), dtype=np.int64)
            for outer in (label, t+label):
                mask[k*outer:k*(outer+1)] = 1
            indicators.append(mask)
        a, b = indicators
        moved_bits = (old_bits + np.outer(old_bits @ a, b) + np.outer(old_bits @ b, a)) % 2
        c[i, j] *= -1
        c[j, i] *= -1
        x = make_square()
        if not np.array_equal(x, 1-2*moved_bits):
            raise ArithmeticError("the rank-two isometry disagrees with the rebuilt signs")
        new_energy = energy(x)
        predicted = energies[-1]-128*k*k*int(score[i, j])
        if new_energy != predicted or new_energy >= energies[-1]:
            raise ArithmeticError("the ordinary energy decrease failed")
        energies.append(new_energy)
    return len(x), energies


if __name__ == "__main__":
    for t in (4, 8, 12):
        n, energies = descent_control(t)
        print(f"Order {n}, {len(energies)-1} strict rank-two moves, "
              f"energy {energies[0]} to {energies[-1]}")
