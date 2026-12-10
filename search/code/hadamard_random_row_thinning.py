"""Exact Poisson thinning bounds for fixed-column iid Hadamard sections."""
from fractions import Fraction
from math import factorial, isqrt, prod


def one_minus_exp_upper(x):
    # Taylor's formula at zero, through an odd degree, bounds 1-exp(-x) above for x>=0.
    return sum((-1)**(i+1) * x**i / factorial(i) for i in range(1, 10))


def retention_lower(width, rows, mean):
    """Bound E[min(1,(N)_h/(m)_h)] below for N Poisson with positive integer mean."""
    if rows < width or mean <= 0:
        raise ValueError("expected at least width rows and a positive integer mean")
    radius = 8*(1 + isqrt(mean))
    left, right = max(0, mean-radius), mean+radius
    row_choices = prod(range(rows-width+1, rows+1))

    def retained(n):
        if n >= rows:
            return 1
        if n < width:
            return 0
        return Fraction(prod(range(n-width+1, n+1)), row_choices)

    # Work with masses relative to the mode, avoiding exp(-mean).
    mass = Fraction(1)
    good = retained(mean)
    right_weight = Fraction(1)
    for n in range(mean+1, right+1):
        right_weight *= Fraction(mean, n)
        mass += right_weight
        good += right_weight * retained(n)
    left_weight = Fraction(1)
    for n in range(mean-1, left-1, -1):
        left_weight *= Fraction(n+1, mean)
        mass += left_weight
        good += left_weight * retained(n)
    # Beyond either endpoint each successive ratio is at most the first one.
    upper_tail = right_weight * Fraction(mean, right+1-mean)
    lower_tail = left_weight * Fraction(left, mean-left)
    return good / (mass + upper_tail + lower_tail)


def success_upper(width, bases, rows, mean):
    types = 2**(width-1)
    q = one_minus_exp_upper(Fraction(mean, types))
    y = q**width
    if not 0 < y < 1:
        raise ValueError("Taylor upper bound for the occupancy probability must lie in (0,1)")
    # -log(1-y) <= y/(1-y).
    poisson_upper = one_minus_exp_upper(bases * y / (1-y))
    return min(Fraction(1), poisson_upper / retention_lower(width, rows, mean))


if __name__ == "__main__":
    # Interval comparisons are exact rationals. Float conversion is only for display.
    examples = [(12, 10321920, 586, 567, 499191),
                (16, 64561751654400, 4681, 4636, 499822)]
    for width, bases, rows, mean, millionths in examples:
        bound = success_upper(width, bases, rows, mean)
        if not bound < Fraction(millionths, 10**6) < Fraction(1, 2):
            raise ArithmeticError(f"probability comparison failed at {width=}, {rows=}")
        print(f"width {width}, {rows} rows, Poisson mean {mean}: P <= {float(bound):.9f} (rounded)")
