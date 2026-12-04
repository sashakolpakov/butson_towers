"""Exact four-site recolouring checks on an odd additive group.

Field labels in the addition table are integers, with zero at index 0.
A word stores (axis, sign) at each group element; axis 0 is the source
axis and the move introduces balanced pairs on axes 1 and 2.
"""


def correlations(add, word, lags):
    """Compute the integer scalar correlations directly over all sites."""
    result = {}
    for lag in lags:
        total = 0
        for site, (axis, sign) in enumerate(word):
            other_axis, other_sign = word[add[site][lag]]
            if axis == other_axis:
                total += sign * other_sign
        result[lag] = total
    return result


def recolor(add, word, lags, *, x, s, d, ell, unit):
    """Return the new word if all local hypotheses for this unit hold.

    Supply one representative of each nonzero lag up to negation, including
    s. Coincident exterior neighbours are allowed when their signs agree.
    """
    if unit not in (-1, 1):
        raise ValueError("the requested change must be one signed unit")
    lags = tuple(lags)

    def negative(value):
        return next(i for i, entry in enumerate(add[value]) if entry == 0)

    shifts = tuple(h for lag in lags for h in (lag, negative(lag)))
    if s not in lags or 0 in shifts or len(set(shifts)) != len(shifts):
        raise ValueError("use distinct nonzero lags up to sign, including s")

    y = add[x][s]
    external = add[d][negative(x)]
    z = add[external][negative(s)]
    w = add[x][ell]
    sites = (x, y, z, w)
    if len(set(sites)) != 4:
        raise ValueError("the four sites must be distinct")
    if [word[i] for i in sites] != [(0, 1), (0, 1), (0, -1), (0, -1)]:
        raise ValueError("the four source sites must have signs +,+,-,- on axis 0")

    for site in sites:
        for shift in shifts:
            neighbour = add[site][shift]
            if neighbour in sites:
                if (site, neighbour) not in ((x, y), (y, x)):
                    raise ValueError("an additional internal edge has a tested lag")
                continue
            expected = 1
            if unit == -1 and neighbour == external:
                if site != z or shift != s:
                    raise ValueError("the negative exterior neighbour has another incidence")
                expected = -1
            if word[neighbour] != (0, expected):
                raise ValueError("an exterior neighbour has the wrong axis or sign")

    result = list(word)
    for site, axis in zip(sites, (1, 2, 2, 1)):
        result[site] = (axis, word[site][1])
    return result
