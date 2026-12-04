"""Literal symmetric block construction at small orders with a Walsh second summand."""

import numpy as np

from .dyadic_modular_orders import is_prime, symmetric_paley_ii


def _block_data(prime, walsh_order, k, s, *, auxiliary_primes=(), seed=None):
    """Build the equivariant partial rows and the skew Paley main factor."""
    if not is_prime(k-1) or k % 8 or s < 8 or s % 8:
        raise ValueError("use prime k-1 and 8 | k,s")
    sources = []
    for label in (prime, *auxiliary_primes):
        bits = symmetric_paley_ii(label)
        square = np.array([[2*((row >> j) & 1)-1 for j in range(len(bits))]
                           for row in bits], dtype=np.int64)
        # Site 0 is infinity and site i+1 is field element i.
        negation = [0] + [1 + (-i) % label for i in range(label)]
        action = np.array(negation + [label+1+i for i in negation])
        sources.append((square, action))
    if walsh_order is not None:
        if walsh_order < 8 or walsh_order & (walsh_order-1):
            raise ValueError("the Walsh library order must be dyadic and at least eight")
        square = np.array([[1-2*((i & j).bit_count() % 2) for j in range(walsh_order)]
                           for i in range(walsh_order)], dtype=np.int64)
        chunk = walsh_order//4
        action = np.concatenate([np.arange(t*chunk, (t+1)*chunk) for t in (0, 2, 1, 3)])
        sources.append((square, action))
    rng = np.random.default_rng(seed) if seed is not None else None
    q = k-1
    row_swap = np.array([0] + [1 + (-i) % q for i in range(q)])
    mains = np.flatnonzero(np.arange(k) < row_swap)
    fixed = np.flatnonzero(np.arange(k) == row_swap)
    actions = []
    d = 0
    rows = []
    for source, action in sources:
        actions.append(d+action)
        d += len(source)
        valid_centres = np.flatnonzero((np.arange(len(action)) == action) & (source.sum(axis=1) == 0))
        representatives = np.flatnonzero(np.arange(len(action)) < action)
        if rng is not None:
            rng.shuffle(representatives)
        representatives = representatives[:len(mains)]
        if len(representatives) != len(mains) or len(valid_centres) < 2:
            raise ValueError("the chosen libraries have too few balanced row orbits")
        selection = np.empty(k, dtype=int)
        selection[mains] = representatives
        selection[row_swap[mains]] = action[representatives]
        selection[fixed] = valid_centres[:2]
        selected = source[selection]
        if rng is not None:
            signs = rng.choice((-1, 1), size=k)
            signs[row_swap[mains]] = signs[mains]
            selected *= signs[:, None]
        rows.append(selected)
    r = np.concatenate(rows, axis=1)
    column_swap = np.concatenate(actions)
    if not (np.all(r.sum(axis=1) == 0) and np.array_equal(r[row_swap], r[:, column_swap])
            and np.array_equal(r @ r.T, d*np.eye(k, dtype=np.int64))):
        raise ArithmeticError("the joined rows do not have the required involution and Gram")

    residues = {i*i % q for i in range(1, q)}
    t = np.ones((k, k), dtype=np.int64)
    t[1:, 0] = -1
    for i in range(q):
        for j in range(q):
            if i != j:
                t[1+i, 1+j] = 1 if (i-j) % q in residues else -1
    return t, r, row_swap, column_swap


def symmetric_block_control(prime, walsh_order, k, s):
    """Use a rank-one outer sign matrix with complete cross-block orthogonality."""
    t, r, row_swap, column_swap = _block_data(prime, walsh_order, k, s)
    d = r.shape[1]
    v = np.tile((1, -1), s//2)
    a_matrix = np.outer(v, v)
    border = np.tile(r, (s, 1))
    x = np.block([[np.kron(a_matrix, t)-2*np.eye(s*k, dtype=np.int64), border],
                  [border.T, 2*np.eye(d, dtype=np.int64)-np.ones((d, d), dtype=np.int64)]])
    main_action = np.tile(row_swap, (s, 1)) + np.arange(s)[:, None]*k
    main_action[:, 0] = (np.arange(s) ^ 1)*k
    perm = np.concatenate((main_action.ravel(), s*k+column_swap))
    y = x[:, perm]
    if not np.array_equal(y, y.T):
        raise ArithmeticError("the column permutation failed to symmetrize the square")
    gram_top = np.kron(k*(a_matrix @ a_matrix)-4*a_matrix+4*np.eye(s, dtype=np.int64)+d,
                      np.eye(k, dtype=np.int64))
    gram_bottom = s*(r.T @ r)+(d-4)+4*np.eye(d, dtype=np.int64)
    gram = y @ y.T
    if not (np.array_equal(gram[:s*k, :s*k], gram_top)
            and np.all(gram[:s*k, s*k:] == 0)
            and np.array_equal(gram[s*k:, s*k:], gram_bottom)):
        raise ArithmeticError("the ordinary Gram formulas failed")
    signs = y[0].copy()
    return y[0, 0]*signs[:, None]*y*signs[None, :], s*k


def corrected_block_control(primes, k, s, seed=21):
    """Flip four signs at each infinity row to correct its Gram residues."""
    if len(primes) != 3:
        raise ValueError("the corrected control uses three Paley II libraries")
    t, r, row_swap, column_swap = _block_data(primes[0], None, k, s,
                                              auxiliary_primes=primes[1:], seed=seed)
    d = r.shape[1]
    # A symmetric circulant with zero row sums and positive diagonal.
    outer_size = s//4
    offsets = {0}
    if outer_size % 4 == 0:
        offsets.add(outer_size//2)
    for offset in range(1, (outer_size//2-len(offsets))//2+1):
        offsets.update((offset, outer_size-offset))
    c = np.array([[1 if (i-j) % outer_size in offsets else -1
                   for j in range(outer_size)] for i in range(outer_size)], dtype=np.int64)
    h4 = np.ones((4, 4), dtype=np.int64)-2*np.eye(4, dtype=np.int64)[[1, 0, 3, 2]]
    a = np.kron(c, h4)
    signed_swap = np.eye(k, dtype=np.int64)[row_swap]
    signed_swap[0, 0] = -1
    main = np.kron(a, t @ signed_swap)-2*np.kron(np.eye(s, dtype=np.int64), signed_swap)
    border = np.tile(r[:, column_swap], (s, 1))
    corner = (2*np.eye(d, dtype=np.int64)-1)[:, column_swap]
    y = np.block([[main, border], [border.T, corner]])
    uncorrected_gram = y @ y.T
    infinity = np.arange(s)*k
    affected = np.arange(s*k) % k == 0
    expected = np.tile(4*r[0], (s, 1))
    if not (np.array_equal(uncorrected_gram[:s*k, s*k:][affected], expected)
            and np.all(uncorrected_gram[:s*k, s*k:][~affected] == 0)):
        raise ArithmeticError("the only preliminary cross errors must occur at infinity")

    for row in range(s):
        partner = (row//4) ^ 1
        columns = infinity[4*partner:4*partner+4]
        y[infinity[row], columns] *= -1
    gram = y @ y.T
    gram[np.diag_indices_from(gram)] = 0
    if not (np.array_equal(y, y.T) and np.all(gram % 8 == 0)):
        raise ArithmeticError("the four-sign correction failed")
    phases = y[0].copy()
    return y[0, 0]*phases[:, None]*y*phases[None, :], s*k


if __name__ == "__main__":
    for parameters in ((17, 32, 8, 8), (29, 64, 8, 16), (41, 128, 24, 8)):
        x, split = symmetric_block_control(*parameters)
        n = len(x)
        gram = x @ x.T
        bad = np.count_nonzero(np.triu(gram, 1))
        print(f"Order {n}, split {split}+{n-split}, {bad} of {n*(n-1)//2} nonorthogonal pairs")
    for primes, k, s in (((17, 29, 37), 24, 24), ((29, 41, 53), 24, 32)):
        x, split = corrected_block_control(primes, k, s, seed=0)
        gram = x @ x.T
        dots = gram[np.triu_indices(len(x), 1)]
        print(f"Corrected order {len(x)}, {np.count_nonzero(dots)} nonorthogonal pairs, "
              f"peak {np.max(np.abs(dots))}")
