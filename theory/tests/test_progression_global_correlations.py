from collections import Counter

import pytest


@pytest.mark.parametrize("length", [2013, 2027])
def test_distinct_lags_have_only_boundedly_many_common_walsh_summands(length):
    cutoff = 13 * length // 100

    def character(indices):
        support = set()
        for index in indices:
            label = min(index % length, -index % length)
            if label:
                support.symmetric_difference_update([label])
        return frozenset(support)

    rows = [[] for _ in range(4)]
    for site in range(length):
        in_interval = min(site, length - site) <= cutoff
        both_kinds = character([site - 2, site + 2, 2 * (site - cutoff),
                                2 * (site + cutoff), 2 * (site - cutoff - 1),
                                2 * (site + cutoff + 1)])
        axis_bit = character([2 * site - 2, 2 * site + 2])
        for row_index, row in enumerate(rows):
            has_x_in_orientation = (not in_interval) ^ (row_index // 2 == in_interval)
            support = both_kinds if has_x_in_orientation else both_kinds ^ axis_bit
            row.append(support if site else frozenset())

    def lag_character_counts(lag):
        counts = Counter(row[site] ^ row[(site + lag) % length]
                         for row in rows for site in range(length))
        counts.pop(frozenset(), None)
        return counts

    prescribed = lag_character_counts(16)
    for other in (1, 2, 4, 8, 12, 15, 17, 20, 32, length // 3):
        untested = lag_character_counts(other)
        overlap = sum(multiplicity * untested[support]
                      for support, multiplicity in prescribed.items())
        assert overlap == 32
    assert lag_character_counts(length - 16) == prescribed
