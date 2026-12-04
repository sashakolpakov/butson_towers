"""Verify the singleton wrap signs by literal cyclic dot products."""

import numpy as np


WALSH = np.array([[1, 1], [1, -1]], dtype=np.int64)


def word_from_sites(axes, signs, masks):
    length = 2 * len(masks) - 1
    word = np.empty((length, 4), dtype=np.int64)
    for t, ((a, b), (x, y), mask) in enumerate(zip(axes, signs, masks)):
        word[t, :2] = x * WALSH[:, a]
        word[t, 2:] = y * WALSH[:, b]
        if t:
            word[-t, :2] = mask * word[t, :2]
            word[-t, 2:] = -mask * word[t, 2:]
    return word


def correlation(signs, lag):
    return sum(x * y for x, y in zip(signs, signs[lag:]))


def check_correlations_and_dc(word, predicted, dc):
    observed = [
        int(np.sum(word * np.roll(word, shift=lag, axis=0)))
        for lag in range(1, len(predicted) + 1)
    ]
    assert observed == predicted
    assert all(value % 16 == 0 for value in observed)
    assert all(value == 0 for value in observed[len(observed) // 2 :])
    totals = word.sum(axis=0)
    assert (int(totals @ totals) == 4 * len(word)) == dc


def test_equal_intervals():
    rng = np.random.default_rng(31)
    for k in range(1, 25):
        r = 2 * k
        for stronger in [False, True] if k % 2 == 0 else [False]:
            u, v = (rng.choice([-1, 1], size=k).tolist() for _ in range(2))
            if stronger:
                half = rng.choice([-1, 1], size=k // 2).tolist()
                relatives = half + [-x for x in reversed(half)]
                v = [x * y for x, y in zip(u, relatives)]
            signs = [(1, 1)] + [(x, x) for x in u + v]
            masks = [1] + [1] * k + [-1] * k
            word = word_from_sites([(0, 0)] + [(1, 1)] * r, signs, masks)
            predicted = [
                8 * (correlation(u, lag) + correlation(v, lag))
                for lag in range(1, r + 1)
            ]
            check_correlations_and_dc(word, predicted, sum(u)**2 + sum(v)**2 == 2*k)
            if stronger:
                assert all(value % 32 == 0 for value in predicted)


def test_split_midpoint():
    rng = np.random.default_rng(47)
    for h in range(1, 38):
        k, extra = divmod(h - 1, 2)
        r = 2 * h - 1
        half = rng.choice([-1, 1], size=k // 2).tolist()
        middle = rng.choice([-1, 1], size=k % 2).tolist()
        for u, v in [
            (half + middle + list(reversed(half)), rng.choice([-1, 1], size=k).tolist()),
            ([1] * k, [1] * k),
        ]:
            low = [x for value in u for x in (value, value)] + [1] * extra
            high = [x for pair in zip(u, v) for x in pair] + [1] * extra
            mid_axes = (0, 1) if h % 2 == 0 else (1, 0)
            axes = [(0, 0)] * h + [mid_axes] + [(1, 1)] * (h - 1)
            signs = [(1, 1)] + [(x, x) for x in low] + [(-1, -1)] + [(x, x) for x in high]
            masks = [1] * (r + 1)
            for j in range(1, h):
                masks[h - j if j % 2 else h + j] = -1
            word = word_from_sites(axes, signs, masks)
            extended = u + [1] * extra
            predicted = []
            for lag in range(1, r + 1):
                j = lag // 2
                value = 0 if lag % 2 else 8 * (
                    2 * correlation(extended, j) + correlation(u, j) + correlation(v, j)
                )
                predicted.append(value)
            dc = 3 * sum(u)**2 + 4 * extra * sum(u) + sum(v)**2 == 4*k
            check_correlations_and_dc(word, predicted, dc)
            if all(x == 1 for x in u + v):
                assert predicted == [
                    16 * (h-1-lag) if lag % 2 == 0 and lag <= h-2 else 0
                    for lag in range(1, r + 1)
                ]
