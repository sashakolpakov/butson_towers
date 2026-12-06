import numpy as np

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.tests.test_quaternary_scalar_group_extra_row import paired_bulk_at_width_212
from theory.tests.test_quaternary_scalar_group_frames import K, realify


def test_each_packet_leaves_the_same_maximal_frame_at_order_212():
    group, bulk, pairs = paired_bulk_at_width_212()
    signs = "++++++++++++++++++++++++-++++----+++-----++++----++++-----------"
    y = np.array([1 if sign == "+" else -1 for sign in signs])
    scores = group @ y
    peak = pairs[0]
    np.testing.assert_array_equal(scores[list(peak[:2])], [18, 2])

    # Each rectangle consists of two oriented pairs at finite spatial
    # labels 1 and -1. Keep only the complete ordinary rectangles.
    by_first = {pair[0]: pair for pair in pairs}
    ordinary = []
    for first, second, _ in pairs:
        if first % 4 == 2:
            rectangle = [first, second, first + 1, second + 1]
            if np.all(abs(scores[rectangle]) == 2):
                ordinary.extend([by_first[first], by_first[first + 1]])
    assert len(ordinary) == 10

    rotations = [np.linalg.matrix_power(K, power) for power in range(4)]
    donor = realify(paley_quaternary_donor(19)).reshape(10, 2, 20)

    def oriented_score(pair):
        first, second, orientation = pair
        return scores[[first, second]] * [1, orientation]

    def packet(pair, rows):
        first, second, orientation = pair
        heads = np.stack([bulk[3*first:3*first + 3],
                          orientation * bulk[3*second:3*second + 3]], axis=1)
        tails = np.broadcast_to(rows, (3, 2, 20))
        return np.concatenate((heads, tails), axis=2).reshape(6, 212)

    tails = []
    packets = []
    for pair, rows in zip(ordinary, donor):
        rows = next(rotation @ rows for rotation in rotations
                    if np.array_equal(2 * rotation @ rows[:, 0], oriented_score(pair)))
        tails.append(rows)
        packets.append(packet(pair, rows))
    native = np.vstack(packets)
    np.testing.assert_array_equal(native @ native.T, 212 * np.eye(60, dtype=int))
    products = np.prod(native, axis=0)
    assert np.all(products == products[0])

    columns = [(3*i + j, 3*k + j, sign) for i, k, sign in pairs for j in range(3)]
    columns.extend((192 + j, 193 + j, 1) for j in range(0, 20, 2))
    first, second, orientation = np.array(columns).T

    for released, rows in enumerate(tails):
        # Normalize the flipped coordinate so the other nine donors
        # have exactly the same background for either choice of peak row.
        available = []
        for row in rows:
            z = row[0] * row
            z[0] -= 2
            for rotation in rotations:
                rotated = rotation @ rows
                if np.array_equal(rotated @ z, -oriented_score(peak)):
                    available.append((z, rotated))
        (z, moved_rows), = available
        word = np.r_[np.repeat(y, 3), z]
        partner = word.copy()
        partner[first] = -orientation * word[second]
        partner[second] = orientation * word[first]
        kept = [p for index, p in enumerate(packets) if index != released]
        taller = np.vstack([*kept, packet(peak, moved_rows), word, partner])
        np.testing.assert_array_equal(taller @ taller.T, 212 * np.eye(62, dtype=int))

        a, b = taller[::2, first], taller[1::2, first]
        np.testing.assert_array_equal(taller[::2, second] * orientation, -b)
        np.testing.assert_array_equal(taller[1::2, second] * orientation, a)
        real, imag = (a + b) // 2, (b - a) // 2
        assert np.all(abs(real) + abs(imag) == 1)
        np.testing.assert_array_equal(real @ real.T + imag @ imag.T,
                                      106 * np.eye(31, dtype=int))
        assert not np.any(imag @ real.T - real @ imag.T)

        if released == len(tails) - 1:
            def exponents(frame):
                a, b = frame[::2, first], frame[1::2, first]
                return np.where(a > 0, np.where(b > 0, 0, 3), np.where(b > 0, 1, 2))

            _verify_exchange_at_next_scale(exponents(native), exponents(taller))


def test_two_packets_release_two_independent_complex_positions_at_order_396():
    from theory.tests.test_quaternion_scalar_group_extra_row import (
        LEFT, extra_orbit, fine_design, group_matrix, oriented_bulk_at_group_orbits,
        oriented_quartets, paley_quaternion_blocks, spatial_matrices,
    )

    u, v, w, _ = fine_design((8, 1, 7), 2)
    conf, spatial = spatial_matrices(3)
    groups = oriented_quartets(128)
    bulk_groups = group_matrix(u, v, w, 4, conf, spatial)
    # Group orbits 14 and 15 lie at opposite nonzero spatial sites.
    # The peak is at 8. Use one complex pair at each of 2 and 3 for
    # the second rectangle in the maximal starting frame.
    layout = [14, 15, 8, 2, 3]
    heads, physical = oriented_bulk_at_group_orbits(u, v, w, conf, spatial, groups, layout)
    signs = ("----++++++++----++++-------++++-++++-+------++++----++++++++----"
             "++++----++++--------++++----++++++++--------++++++++----++++----")
    y = np.array([1 if s == "+" else -1 for s in signs])
    alternate = y.copy()
    alternate[abs(groups[[9, 10, 25, 26]]).ravel() - 1] *= -1
    used = groups[layout[:3]]
    targets = (bulk_groups @ y)[abs(used) - 1] * np.sign(used)
    np.testing.assert_array_equal((bulk_groups @ alternate)[abs(used) - 1] * np.sign(used),
                                  targets)
    assert sorted(abs(targets[2])) == [2, 2, 2, 10]
    assert np.all(abs(targets[:2]) == 2)

    donor = paley_quaternion_blocks(11).reshape(3, 4, 12)
    z = donor[2, 1].copy()
    z[3] *= -1
    rotations = [sign * unit for unit in LEFT for sign in (1, -1)]
    tails = [next(rotation @ rows for rotation in rotations
                  if np.array_equal(rotation @ rows @ z, -target))
             for rows, target in zip(donor, targets)]

    def with_tail(head, tail):
        return np.concatenate((head, np.broadcast_to(tail, (*head.shape[:2], 12))),
                              axis=2).reshape(-1, 396)

    regular = [with_tail(heads[j], tails[j]) for j in (0, 1)]
    first_pair = with_tail(heads[3, :, :2], tails[2][:2])
    second_tail = tails[2][2:] * [[1], [-1]]
    for turn in (np.eye(2, dtype=int), K):
        second_pair = with_tail(heads[4, :, :2], turn @ second_tail)
        maximal = np.vstack([*regular, first_pair, second_pair])
        products = np.prod(maximal, axis=0)
        if np.all(products == products[0]):
            break
    assert np.all(products == products[0])
    np.testing.assert_array_equal(maximal @ maximal.T, 396 * np.eye(36, dtype=int))

    peak_packet = with_tail(heads[2], tails[2])
    extras = [extra_orbit(word, z, physical) for word in (y, alternate)]
    assert np.any(extras[0][0] != extras[1][0]) and np.any(extras[0][2] != extras[1][2])
    for first in extras:
        for second in extras:
            tall = np.vstack([*regular, peak_packet, first[:2], second[2:]])
            np.testing.assert_array_equal(tall @ tall.T, 396 * np.eye(40, dtype=int))
            # The directed i-pairs are (1,i) and (j,-k) in each quartet.
            blocks = tall.reshape(10, 4, 99, 4)
            for pair, orientation in ((0, 1), (2, -1)):
                first_row, next_row = blocks[:, pair], orientation * blocks[:, pair + 1]
                np.testing.assert_array_equal(first_row[..., [1, 3]] * [1, -1],
                                              -next_row[..., [0, 2]])
                np.testing.assert_array_equal(next_row[..., [1, 3]] * [1, -1],
                                              first_row[..., [0, 2]])

def _verify_exchange_at_next_scale(native, taller):
    """Lift the 30-to-31 exchange to a 90-to-93 exchange at complex width 490."""
    from theory.code.quaternary_group_assignments import assign_grouped_rows
    from theory.code.quaternary_simplex_completion import forced_adjacent_rows
    from theory.tests.test_quaternary_group_assignments import compressed_bulk_heads, gram
    from theory.tests.test_quaternary_scalar_group_frames import pairs, scalar_bulk

    bulk, pairing, ell, donor_width = scalar_bulk((61, 2, 1))
    heads = compressed_bulk_heads(bulk, pairing, ell)
    assert donor_width == 212
    assert forced_adjacent_rows(native).shape == (0, 106)
    assert forced_adjacent_rows(taller).shape == (0, 106)
    group_pairs = list(pairs(pairing))
    group_ids = {first: idx for idx, (first, _, _) in enumerate(group_pairs)}
    rectangles = [[idx, group_ids[first + 1]] for first, idx in group_ids.items()
                  if first % 4 == 2]
    labels = np.asarray(rectangles[:15]).ravel()
    native = native.copy()
    original = assign_grouped_rows(heads, native, labels)
    products = realify(original).prod(axis=0)
    if products[0] != products[-1]:
        native[-1] = (native[-1] + 1) % 4
        original = assign_grouped_rows(heads, native, labels)
    products = realify(original).prod(axis=0)
    assert np.all(products == products[0])

    shared = 27
    np.testing.assert_array_equal(native[:shared], taller[:shared])
    spare_labels = [i for i in range(len(heads)) if i not in labels]
    new_labels = [*labels[:shared], *spare_labels[:len(taller) - shared]]
    enlarged = assign_grouped_rows(heads, taller, new_labels)
    assert original.shape == (90, 490)
    assert enlarged.shape == (93, 490)
    np.testing.assert_array_equal(original[:shared * ell], enlarged[:shared * ell])
    for frame in (original, enlarged):
        assert forced_adjacent_rows(frame).shape == (0, 490)
        real, imag = gram(frame, frame)
        np.testing.assert_array_equal(real, 490 * np.eye(len(frame), dtype=int))
        assert not imag.any()


def test_three_private_row_choices_above_one_maximal_comparator():
    from itertools import product
    from theory.code.quaternary_group_assignments import assign_grouped_rows
    from theory.tests.test_quaternary_group_assignments import compressed_bulk_heads, gram
    from theory.tests.test_quaternary_scalar_group_frames import pairs, scalar_bulk

    # An all-one row and a real balanced row at width six have constant
    # product after real expansion. Deleting the latter admits two Paley rows.
    old = np.array([[0] * 6, [0, 0, 0, 2, 2, 2]])
    paley = paley_quaternary_donor(5)
    tall = (paley[:3] - paley[:1]) % 4
    common = 1
    for weights in ((12, 1, 3), (60, 1, 3)):
        bulk, pairing, ell, M = scalar_bulk(weights)
        heads = compressed_bulk_heads(bulk, pairing, ell)
        assert 2 * old.shape[1] == M
        ids = {i: g for g, (i, _, _) in enumerate(pairs(pairing))}
        rectangles = [(label, ids[i + 1]) for i, label in ids.items() if i % 4 == 2]
        old_labels = np.array(rectangles[:len(old) // 2]).ravel()
        base = assign_grouped_rows(heads, old, old_labels)
        if np.ptp(realify(base).prod(axis=0)):
            old = old.copy()
            old[-1] = (old[-1] + 1) % 4
            base = assign_grouped_rows(heads, old, old_labels)
        assert not np.ptp(realify(base).prod(axis=0))
        re, im = gram(base, base)
        np.testing.assert_array_equal(re, base.shape[1] * np.eye(len(base), dtype=int))
        assert not im.any()
        unused = [j for j in range(len(heads)) if j not in old_labels]
        tall_labels = [*old_labels[:common], *unused[:len(tall) - common]]
        if len(old) == 2:
            old = base
            tall = assign_grouped_rows(heads, tall, tall_labels)
            common *= ell
            np.testing.assert_array_equal(old[:common], tall[:common])
            continue

        fixed = assign_grouped_rows(heads, tall[:len(old)], tall_labels[:len(old)])
        np.testing.assert_array_equal(fixed[:ell * common], base[:ell * common])
        assert base.shape == fixed.shape == (18, 486)
        surplus = tall[len(old):]
        assert len(surplus) == 3
        pools = np.array(unused[-6:]).reshape(3, 2)
        for choices in product((0, 1), repeat=3):
            labels = pools[np.arange(3), choices]
            added = assign_grouped_rows(heads, surplus, labels, physical_index=0)
            result = np.vstack((fixed, added))
            real, imag = gram(result, result)
            np.testing.assert_array_equal(real, 486 * np.eye(21, dtype=int))
            assert not imag.any()
        for row, pair in zip(surplus, pools):
            options = assign_grouped_rows(heads, np.stack((row, row)), pair, physical_index=0)
            real, imag = gram(options, options)
            assert real[0, 1] == M // 2 and not imag.any()
