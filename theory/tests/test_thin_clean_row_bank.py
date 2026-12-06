"""Exact controls for the thin labelled bank and its symmetric-head margins."""
import numpy as np
import pytest

from theory.code.scarpis_extension import paley_core
from theory.code.spectral_rigidity import skew_conference


def walsh(order):
    return np.array(
        [[(-1) ** ((i & j).bit_count()) for j in range(order)] for i in range(order)],
        dtype=np.int64,
    )


def literal_tail(d, width):
    # For these controls fill four packets of width d or d+4; when needed,
    # orders 12 and 20 are normalized Paley matrices.
    extra_packets = (width - 4 * d) // 4
    blocks = [walsh(d)] * (4 - extra_packets)
    if extra_packets:
        core, _ = paley_core(d + 3)
        large = np.ones((d + 4, d + 4), dtype=np.int64)
        large[1:, 1:] = core
        blocks.extend([large[:d]] * extra_packets)
    return np.concatenate(blocks, axis=1).T


@pytest.mark.parametrize(
    "d,offset", [(2, 2), (4, 0), (8, 0), (8, 4),
                 (16, 0), (16, 4), (16, 8), (16, 12)]
)
def test_bank_gram_inverse_balanced_diagonal_and_binary_parity(d, offset):
    tail_count = 5
    k = 20 * d * tail_count + offset
    n = k + d
    width = 4 * d + k * pow(tail_count, -1, d) % d
    assert n % 4 == width % 4 == 0
    tail = literal_tail(d, width)
    identity = np.eye(d, dtype=np.int64)
    np.testing.assert_array_equal(tail.T @ tail, width * identity)

    skew = identity + np.array(skew_conference(d), dtype=np.int64)
    raw = np.concatenate([skew, -skew.T, tail])
    types = (raw * raw[:, :1]).T
    class_count = types.shape[1]
    selector = np.zeros((class_count, d), dtype=np.int64)
    indices = np.arange(d)
    selector[indices, indices] = raw[:d, 0]
    selector[d + indices, indices] = -raw[d:2 * d, 0]

    np.testing.assert_array_equal(types @ selector, 2 * identity)
    np.testing.assert_array_equal(selector.T @ selector, 2 * identity)
    np.testing.assert_array_equal(types @ types.T, class_count * identity)
    assert 6 * d <= class_count < 7 * d
    assert np.all(types[0] == 1)

    packets, remainder = divmod(k - width * tail_count, d)
    assert remainder == 0
    counts = np.repeat([packets // 2, (packets + 1) // 2, tail_count],
                       repeats=[d, d, width])
    assert counts.sum() == k
    rng = np.random.default_rng(4 + n)
    positive = counts // 2
    odd = np.flatnonzero(counts % 2)
    positive[rng.permutation(odd)[:len(odd) // 2]] += 1
    negative = counts - positive

    reference = rng.permutation(np.repeat([-1, 1], k // 2))
    label_ids = np.arange(class_count)
    labels = np.empty(k, dtype=int)
    for sign, multiplicities in [(1, positive), (-1, negative)]:
        labels[reference == sign] = rng.permutation(np.repeat(label_ids, multiplicities))
    balance = (np.bincount(labels[reference == 1], minlength=class_count)
               - np.bincount(labels[reference == -1], minlength=class_count))
    assert np.max(np.abs(balance)) <= 1
    assert np.all(positive > 0) and np.all(negative > 0)

    t = types[:, labels].T
    head = walsh(d)
    panel = np.vstack([head, t])
    assert np.trace(head) == 0
    assert np.all(np.abs(panel) == 1)
    np.testing.assert_array_equal(t.T @ t, k * identity)
    np.testing.assert_array_equal(panel.T @ panel, n * identity)

    twice_targets = head @ types
    if d == 2:
        assert np.all((twice_targets[0] - twice_targets[1]) % 4 == 2)
    twice_targets[0] += k
    assert np.all(twice_targets % 2 == 0)
    targets = twice_targets // 2
    assert np.all((targets - targets[:1]) % 2 == 0)
    np.testing.assert_array_equal(
        types @ (selector @ ((targets - types[:, :1] * targets[:1]) // 2))
        + types[:, :1] * targets[:1], targets,
    )
    mass = targets[0] @ counts
    assert mass == (k * k + k * head[0, 0]) // 2
    assert mass % 2 == (k // 2) % 2
