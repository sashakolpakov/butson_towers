"""Check the finite assertions of Hadamard sections of Paley matrices offline."""
import json
from math import comb
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE if (HERE / "search").is_dir() else HERE.parent
CODE = ROOT / "search/code"
DATA = ROOT / "search/data"


def run(*args):
    result = subprocess.run(args, cwd=ROOT, capture_output=True, text=True)
    if result.returncode:
        sys.stderr.write(result.stdout)
        sys.stderr.write(result.stderr)
        result.check_returncode()
    return result.stdout


def replay():
    census = json.loads((DATA / "paley-order-sixteen.json").read_text())["runs"]
    with TemporaryDirectory() as temporary:
        def compile_program(name):
            binary = Path(temporary) / name
            run(os.environ.get("CXX", "c++"), "-O3", "-std=c++20", CODE / (name+".cpp"), "-o", binary)
            return binary

        def module(name, *args):
            print(run(sys.executable, "-m", "search.code."+name, *args).strip(), flush=True)

        module("verify_paley_twelve_interval")
        matcher = compile_program("paley_order_twelve")
        module("verify_paley_twelve_prime_powers", "--matcher", matcher)
        for line, q in zip(run(matcher).splitlines(), [23, 29, 31, 37, 41, 43, 47], strict=True):
            if line.split()[:2] != [str(q), "found" if q == 47 else "empty"]:
                raise ArithmeticError(line)
        orbits = compile_program("paley_subset_orbits")
        for q in (25, 27, 29, 31, 37, 41, 43, 49):
            line = run(orbits, str(q), "12").strip()
            if not line.startswith(f"no section at p={q}, h=12,") and not line.startswith(f"no section at q={q}, h=12,"):
                raise ArithmeticError(line)
            if not line.endswith(f", {comb(q+1,12)} row sets"):
                raise ArithmeticError(line)
            print(line, flush=True)
        module("check_paley_order_sixteen")
        sixteen_searches = []
        for name in ("paley_order_sixteen", "paley_order_sixteen_prefix"):
            binary = compile_program(name)
            sixteen_searches.append(binary)
            lines = run(binary).splitlines()
            for record, line in zip(census, lines, strict=True):
                expected = [str(record["p"]), "found" if record["section_found"] else "empty",
                            str(record["walsh_frames"]), str(record["pairings"])]
                if line.split()[:4] != expected:
                    raise ArithmeticError(line)
            print(f"{name} matched every prime, frame count and column count.", flush=True)
        module("verify_paley_sixteen_prime_powers", *sixteen_searches)
        print(run(compile_program("hadamard_sixteen_row_orbits")).strip(), flush=True)
        module("hadamard_sixteen_row_overlaps", "--isomorphisms",
               compile_program("check_sixteen_row_subset_isomorphisms"))
        module("hadamard_sixteen_random_rows")
        module("hadamard_random_row_thinning")
        overlap_file = Path(temporary) / "overlaps.json"
        output = run(compile_program("hadamard_twelve_row_overlaps"))
        if json.loads(output) != json.loads((DATA / "hadamard-twelve-row-overlaps.json").read_text()):
            raise ArithmeticError("overlap inventory mismatch")
        overlap_file.write_text(output)
        module("hadamard_twelve_random_rows", "--inventory", overlap_file)


if __name__ == "__main__":
    replay()
