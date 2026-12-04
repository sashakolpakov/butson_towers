"""Cooper–Wallis interiors with prescribed line sums for modular constructions."""
import numpy as np


# T23 from SageMath's T_sequences_smallcases(23), the Turyn length-six case.
T23 = ('+0000000000000000000000', '0+++++--+-+-00000000000',
       '000000000000+0+0-0+0-0+', '0000000000000+0+0-0+0+0')

# A symmetric Williamson solution at 25 obtained by matching the five-,
# five-, seven- and one-magnitude character sums and all twelve shifts.
W25 = ('++---+-+-++-++-++-+-+---+', '+++----+---+--+---+----++',
       '++++-++--++----++--++-+++', '+-+-++-++++----++++-++-+-')


def _circulant(word):
    row = np.array([{'+': 1, '-': -1, '0': 0}[s] for s in word], dtype=np.int8)
    x = np.arange(len(row))
    return row[(x-x[:, None]) % len(row)]


def _goethals_seidel(a, b, c, d):
    return np.block([[a, b[:, ::-1], c[:, ::-1], d[:, ::-1]],
                     [-b[:, ::-1], a, -d.T[:, ::-1], c.T[:, ::-1]],
                     [-c[:, ::-1], d.T[:, ::-1], a, -b.T[:, ::-1]],
                     [-d[:, ::-1], -c.T[:, ::-1], b.T[:, ::-1], a]])


def cooper_wallis(t_words, w_words):
    """Build the 4tw real array and certify its two input Gram identities."""
    t = [_circulant(word) for word in t_words]
    w = [_circulant(word) for word in w_words]
    if len(t) != 4 or len(w) != 4:
        raise ValueError('each input consists of four circulants')
    if not np.all(sum(np.abs(x) for x in t) == 1):
        raise ValueError('the four T-matrices must partition the support')
    if not all(np.array_equal(x, x.T) and np.all(np.abs(x) == 1) for x in w):
        raise ValueError('expected four symmetric Williamson sign matrices')
    for matrices, factor in ((t, 1), (w, 4)):
        size = len(matrices[0])
        wide = [x.astype(np.int64) for x in matrices]
        gram = sum(x @ x.T for x in wide)
        if not np.array_equal(gram, factor*size*np.eye(size, dtype=np.int64)):
            raise ValueError('the input periodic autocorrelations do not cancel')

    a, b, c, d = t
    units = (_goethals_seidel(a, b, c, d), _goethals_seidel(b, -a, d, -c),
             _goethals_seidel(c, -d, -a, b), _goethals_seidel(d, c, -b, -a))
    return sum(np.kron(unit, matrix) for unit, matrix in zip(units, w))


def cooper_wallis_575():
    """Four groups of 575 with first block-row sums (5,5,-39,27)."""
    return cooper_wallis(T23, W25)
