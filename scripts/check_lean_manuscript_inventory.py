#!/usr/bin/env python3
"""Ensure the concrete orders and family parameters checked in Lean match the paper."""

from pathlib import Path
import json
import re

ROOT = Path(__file__).resolve().parents[1]
FORMAL = ROOT / "formal/ButsonTowers"


def within(text, start, end):
    if text.count(start) != 1:
        raise ValueError(f"Expected one {start!r}")
    contents, separator, _ = text.split(start, 1)[1].partition(end)
    if not separator:
        raise ValueError(f"Missing {end!r} after {start!r}")
    return contents


def lean_list(text, name):
    match = re.search(rf"^def {name} : List [^\n]+ :=\s*\[([^\]]*)\]", text, re.MULTILINE)
    if match is None:
        raise ValueError(f"Missing Lean list {name}")
    return list(map(int, re.findall(r"\d+", match[1])))


def main():
    paper = (ROOT / "manuscripts/butson_towers_and_high_rank_hadamard_matrices.tex").read_text()
    sources = (FORMAL / "ManuscriptOrders.lean").read_text()
    orders = within(paper, "following forty-nine new orders:", r"\end{gathered}")
    families = within(paper, "following seventeen families:", r"\end{gathered}")
    table = within(paper, r"\subsubsection{The thirty-seven known orders}", r"\end{longtable}")
    new = list(map(int, re.findall(r"\d+", orders)))
    known = list(map(int, re.findall(r"^(\d+)\s*&", table, re.MULTILINE)))
    pairs = re.findall(r"(\d+)\\cdot(\d+)\^r", families)
    if len(set(new + known)) != 86 or len(new) != 49 or len(known) != 37 or len(set(pairs)) != 17:
        raise ValueError("Construction-paper inventory changed")
    for name, expected in (("mainOrders", new), ("comparisonOrders", known),
                           ("mainFamilies", [int(x) for pair in pairs for x in pair])):
        if lean_list(sources, name) != expected:
            raise ValueError(f"{name} differs from the manuscript")

    records = json.loads((ROOT / "search/code/near_williamson_inputs.json").read_text())["entries"]
    bit_source = (FORMAL / "KnownOrderInputs.lean").read_text()
    actual = {int(w): [int(x, 16) for x in digits.split(",")]
              for w, digits in re.findall(r"^  \| (\d+), i => !\[([^\]]+)\] i", bit_source, re.MULTILINE)}
    expected = {}
    for row in records:
        w = row["width"]
        if w in (35, 65, 95, 133):
            if not row["first_matrix_reversed"] or any(
                len(word) != w or set(word) - {"+", "-"} for word in row["first_rows_pm"]
            ):
                raise ValueError(f"Unexpected row or reversal at width {w}")
            expected[w] = [sum(1 << i for i, c in enumerate(word) if c == "-")
                           for word in row["first_rows_pm"]]
    if len(expected) != 4 or actual != expected:
        raise ValueError("Packed rows differ from the archived source")
    print("Lean inventory matches all 86 finite orders, 17 families and four additional row witnesses.")


if __name__ == "__main__":
    main()
