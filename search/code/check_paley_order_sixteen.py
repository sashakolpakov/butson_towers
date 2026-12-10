"""Verify the universal Walsh half and the affirmative affine section at 127."""
import hashlib
import json
from pathlib import Path

from collections import Counter
from itertools import combinations
from math import prod

from search.code.verify_paley_twelve_interval import verify_section


DATA = Path(__file__).resolve().parents[1] / "data"


def verify():
    census = json.loads((DATA / "paley-order-sixteen.json").read_text())
    data = (DATA / "mckay-hadamard-order16.txt").read_bytes()
    if hashlib.sha256(data).hexdigest() != census["representatives_sha256"]:
        raise ArithmeticError("changed representative data")
    classes = data.decode("ascii").splitlines()
    if len(classes) != 5:
        raise ArithmeticError("expected the five Hall classes")
    for i, line in enumerate(classes):
        masks = [int(word, 16) for word in line.split()]
        signs = [[1 if mask & (1 << j) else -1 for j in reversed(range(16))] for mask in masks]
        if len(signs) != 16 or any(sum(a*b for a, b in zip(x, y)) for x, y in combinations(signs, 2)):
            raise ArithmeticError("invalid order-16 representative")
        if i == 4:
            signs = list(zip(*signs))
        top = signs[0]
        signs = [[value*top[j]*row[0]*top[0] for j, value in enumerate(row)] for row in signs]
        signatures = list(zip(signs[1], signs[2], signs[4]))
        for row in range(8):
            generated = [prod(x for j, x in enumerate(signature) if row & (1 << j))
                         for signature in signatures]
            if signs[row] != generated:
                raise ArithmeticError("representative lacks the claimed Walsh half")
        if sorted(Counter(signatures).values()) != [2]*8:
            raise ArithmeticError("a Walsh column is missing or repeated with wrong multiplicity")
    record = census["runs"][-1]
    if record["p"] != 127:
        raise ValueError("expected the endpoint witness at 127")
    verify_section(127, record["affine_rows"], record["affine_columns"], width=16)


if __name__ == "__main__":
    verify()
    print("All five Hall representatives have the Walsh half up to transpose. The affine section at 127 has Gram 16I.")
