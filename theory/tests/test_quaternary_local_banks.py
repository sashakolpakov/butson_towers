"""Replay the binary rank screen and finite assemblies with literal fourth roots."""

from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def walsh(order):
    return np.array([[2 * ((i & j).bit_count() % 2) for j in range(order)]
                     for i in range(order)])


def gaussian_gram(left, right):
    re, im = (np.array(axis)[left % 4] for axis in ((1, 0, -1, 0), (0, 1, 0, -1)))
    x, y = (np.array(axis)[right % 4] for axis in ((1, 0, -1, 0), (0, 1, 0, -1)))
    return re @ x.T + im @ y.T, im @ x.T - re @ y.T


def rank2(values):
    pivots = {}
    for row in np.asarray(values, dtype=np.int64) % 2:
        word = int.from_bytes(np.packbits(row, bitorder="little").tobytes(), "little")
        while word:
            pivot = word.bit_length()
            if pivot not in pivots:
                pivots[pivot] = word
                break
            word ^= pivots[pivot]
    return len(pivots)


def assert_frame(rows):
    re, im = gaussian_gram(rows, rows)
    np.testing.assert_array_equal(re, rows.shape[1] * np.eye(len(rows), dtype=int))
    assert not im.any()


def reduced_gram(words):
    re, im = gaussian_gram(words, words)
    assert not (re % 2).any() and not (im % 2).any()
    return (re // 2 + im // 2) % 2


def rank_formula(libraries):
    masks, parities = [], []
    for bank in libraries:
        relative = (bank[1:] - bank[0]) % 4
        mask = relative % 2
        assert not (mask.sum(axis=1) % 2).any()
        masks.append(mask @ mask.T % 2)
        parities.extend((relative // 2).sum(axis=1) % 2)
    size = len(parities)
    form = np.zeros((size, size), dtype=int)
    start = 0
    for gram in masks:
        stop = start + len(gram)
        form[start:stop, start:stop] = gram
        start = stop
    core_rank = rank2(form)
    return 1 + core_rank + (rank2(np.vstack([form, parities])) > core_rank)


def test_rank_formula_for_complete_lists_and_correlated_sublists():
    rng = np.random.default_rng(136)
    ranks = set()
    for trial in range(35):
        widths = [4, 4, 2] if trial % 2 else [6, 4]
        banks = []
        for width in widths:
            bank = rng.integers(4, size=(rng.integers(1, 6), width))
            bank[:, 0] += bank.sum(axis=1) % 2
            bank += rng.integers(4, size=width)
            banks.append(bank % 4)
        all_words = np.array([np.concatenate(row) for row in product(*banks)])
        gram = reduced_gram(all_words)
        bound = rank_formula(banks)
        ranks.add(bound)
        assert rank2(gram) == bound
        assert rank2(gram[::3, ::3]) <= bound
    assert {1, 2, 3, 4, 5} <= ranks


def test_one_hot_rank_when_eight_wide_choices_vary():
    h6, h8 = paley_quaternary_donor(5), walsh(8)
    labels = np.array(list(product(range(6), repeat=3)))
    words = np.column_stack([h6[labels[:, j]] + labels[:, [(j+1) % 3]] for j in range(3)]
                            + [h8[labels.sum(axis=1) % 8]])
    gram = reduced_gram(words)
    np.testing.assert_array_equal(gram, (labels[:, None] == labels[None, :]).sum(axis=2) % 2)
    assert rank2(gram) == 14


def deformed_bank(base, pairs):
    out = base.copy()
    for a, b in pairs[:-1]:
        unequal = (base[:, a] - base[:, b]) % 4 != 0
        out[np.ix_(unequal, [a, b])] += 1
    assert_frame(out)
    return out


def paley_twelve():
    residues = {x*x % 11 for x in range(1, 11)}
    core = np.array([[1 if (i-j) % 11 in residues else -1 for j in range(11)]
                     for i in range(11)])
    signs = np.ones((12, 12), dtype=int)
    signs[1:, 1:] = core
    return 2 * (signs < 0).astype(int)


@pytest.mark.parametrize("width", [4, 8])
def test_unbiased_walsh_partners_contribute_no_centered_directions(width):
    base = walsh(width)
    phase = np.array([0, 0, 0, 2] if width == 4 else
                     [j.bit_count() for j in range(width)])
    partner = base + phase
    re, im = gaussian_gram(base, partner)
    np.testing.assert_array_equal(re**2 + im**2, np.full((width, width), width))
    gram = reduced_gram(np.vstack([base, partner]))
    assert not ((gram + gram[[0], :] + gram[:, [0]] + gram[0, 0]) % 2).any()


@pytest.mark.parametrize("width", [4, 8, 12])
def test_two_complex_banks_reach_full_centered_rank(width):
    base = paley_twelve() if width == 12 else walsh(width)
    assert_frame(base)
    if width == 8:
        pairs = [[(0, 1), (2, 4), (3, 6), (5, 7)], [(0, 2), (1, 5), (3, 4), (6, 7)]]
    else:
        pairs = [[(j, j+1) for j in range(0, width, 2)],
                 [(j, (j+1) % width) for j in range(1, width, 2)]]
    bank = np.vstack([deformed_bank(base, matching) for matching in pairs])
    gram = reduced_gram(bank)
    centered = (gram + gram[[0], :] + gram[:, [0]] + gram[0, 0]) % 2
    assert rank2(centered) == width - 2


def palette():
    labels = set()
    for sign_flip in (0, 2):
        real = walsh(4)
        real[:, 0] += sign_flip
        for special in [None, *range(4)]:
            bank = real.copy()
            if special is not None:
                bank[:, special] += 1
            assert_frame(bank)
            labels.update(map(tuple, (bank - bank[:, [0]]) % 4))
    return labels


def test_ten_bank_cover_and_per_slot_choices_after_join():
    labels = palette()
    words = np.array(list(product(range(4), repeat=4)))
    allowed = words[(words % 2).sum(axis=1) != 2]
    assert labels == set(map(tuple, (allowed - allowed[:, [0]]) % 4))
    assert len(labels) == 40
    head = paley_quaternary_donor(13)[:12]
    tail = head[:, -2:]
    core = head[:, :-2]
    # An actual two-word bank partition attaining two rows per bank.
    classes = (tail[:, 0] - tail[:, 1]) % 4
    assert set(classes) == {0, 2}
    positive, negative = np.where(classes == 0)[0], np.where(classes == 2)[0]
    assert len(positive) == len(negative) == 6
    for i, j in zip(positive, negative):
        assert_frame(core[[i, j]])
    re, im = gaussian_gram(core, core)
    tr, ti = gaussian_gram(tail, tail)
    np.testing.assert_array_equal(re + tr, 14 * np.eye(12))
    np.testing.assert_array_equal(im, -ti)
    def assemble(phase1, phase2):
        return np.column_stack([core, walsh(16)[:12] + phase1, walsh(16)[:12] + phase2, tail])
    variants = [assemble(a, b) for a, b in product(range(4), repeat=2)]
    for matrix in variants:
        for start in range(0, matrix.shape[1]-2, 4):
            block = matrix[:, start:start+4]
            assert set(map(tuple, (block-block[:, [0]]) % 4)) <= labels
    # Checking all distinct-slot cross-Grams covers independent choices in every slot.
    for x, y in product(variants, repeat=2):
        xr, xi = gaussian_gram(x, y)
        off = ~np.eye(len(head), dtype=bool)
        assert not xr[off].any() and not xi[off].any()
    for i in range(len(head)):
        assert len({tuple((x[i]-x[i, 0]) % 4) for x in variants}) == 16
    base = variants[0]
    odd_blocks = np.zeros((len(head), len(head)), dtype=int)
    for start in range(0, base.shape[1]-2, 4):
        re, im = gaussian_gram(base[:, start:start+4], base[:, start:start+4])
        odd_blocks += (re % 2 != 0) | (im % 2 != 0)
    for i, j in combinations(range(len(head)), 2):
        assert odd_blocks[i, j] == (0 if i // 4 == j // 4 else 2)
