"""Replay the four order-sixteen exclusions over proper odd prime powers below 127."""
import argparse
import json
from pathlib import Path
import subprocess

from search.code.verify_paley_twelve_prime_powers import character_of_difference, check_modulus, digits, remainder

DATA = Path(__file__).resolve().parents[1] / "data/paley-order-sixteen.json"


def field_table(prime, modulus):
    """Generate characters and the minimum in each six-element cross-ratio orbit."""
    check_modulus(prime, modulus)
    degree = len(modulus) - 1
    order = prime**degree
    coefficients = [digits(x, prime, degree) for x in range(order)]

    def label(values):
        return sum((value % prime) * prime**i for i, value in enumerate(values))

    def subtract(x, y):
        return label(a-b for a, b in zip(coefficients[x], coefficients[y]))

    def multiply(x, y):
        product = [0] * (2*degree-1)
        for i, a in enumerate(coefficients[x]):
            for j, b in enumerate(coefficients[y]):
                product[i+j] += a*b
        return label(remainder(product, modulus, prime))

    inverse = [0] + [next(y for y in range(1, order) if multiply(x, y) == 1)
                     for x in range(1, order)]
    squares = {multiply(x, x) for x in range(1, order)}
    signs = [character_of_difference(x, 0, prime, modulus) for x in range(order)]
    if len(squares) != (order-1)//2 or squares != {x for x, sign in enumerate(signs) if sign == 1}:
        raise ArithmeticError("squaring and Euler's criterion disagree")
    lines = []
    for x in range(order):
        y = subtract(1, x)
        representative = x
        if x > 1:
            representative = min(x, y, inverse[x], inverse[y], subtract(1, inverse[x]), subtract(1, inverse[y]))
        lines.append(" ".join(map(str, [representative, *(signs[subtract(x, b)] for b in range(order))])))
    return "\n".join(lines) + "\n"


def replay(matcher, prefix_matcher):
    runs = json.loads(DATA.read_text())["extension_runs"]
    if [(run["q"], run["p"]) for run in runs] != [(49, 7), (81, 3), (121, 11), (125, 5)]:
        raise ValueError("the proper odd prime-power fields in [32,127) must appear exactly once")
    for run in runs:
        q, p, modulus = run["q"], run["p"], run["modulus"]
        if p**(len(modulus)-1) != q:
            raise ValueError("wrong degree for a listed field")
        table = field_table(p, modulus)
        counts = [run["walsh_frames"], run["pairings"], run["max_extra_rows"], run["eight_clique_calls"]]
        for program, expected in [(matcher, counts), (prefix_matcher, [*counts[:2], counts[-1]])]:
            output = subprocess.run([program, "--field-table", str(q)], input=table, text=True,
                                    capture_output=True, check=True).stdout.split()
            if output != [str(q), "empty", *map(str, expected)]:
                raise ArithmeticError(f"unexpected result from {program} at {q}: {output}")
        print(f"No order-sixteen section at {q}. Both searches verified {counts[0]} frames and {counts[1]} pairings.",
              flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matcher", type=Path, help="compiled paley_order_sixteen")
    parser.add_argument("prefix_matcher", type=Path, help="compiled paley_order_sixteen_prefix")
    args = parser.parse_args()
    replay(args.matcher.resolve(), args.prefix_matcher.resolve())
