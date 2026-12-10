"""Build the offline supplement for Butson Hadamard matrices of order 8q from finite fields."""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "build/replays/butson_hadamard_matrices_of_order_8q_from_finite_fields_supplement.zip"
FILES = (
    "LICENSE", "search/__init__.py", "search/code/__init__.py",
    "search/code/affine_butson_56.py", "search/data/affine-butson-56.json",
    "search/code/verify_paley_twelve_prime_powers.py", "search/code/extension_phase_gauss_sections.py",
    "search/code/walsh_weil_extension.py", "search/code/find_walsh_weil_sections.py",
    "search/code/walsh_weil_butson.py", "search/code/prime_phase_gauss_sections.py",
    "search/data/extension-phase-gauss-sections.json", "search/data/prime-phase-gauss-sections.json",
    "search/data/prime-phase-gauss-sections-additional.json",
    "search/data/walsh-weil-butson.json", "search/data/walsh-weil-extensions.json",
)

README = """Butson Hadamard matrices of order 8q from finite fields

Repository: https://github.com/sashakolpakov/butson_towers
In a repository checkout, run python3 scripts/replay_index_eight.py.

To use this optional offline copy, extract it and run

    python3 replay.py

Python 3.10 or later suffices. At order 56 the program checks the row
and column differences and the ordered row triples that distinguish the
matrix from its conjugate. The exponents are in
search/data/affine-butson-56.json.

At each of the ten odd field sizes from 9 through 34, the program checks
the projective coordinates listed in replay.py. It also takes the four
least nonzero squares in the specified field labelling, chooses two rows
that split these squares in the same way, and checks the resulting signs.

With NumPy and SymPy installed, run

    python3 replay.py --expanded

The second command constructs a field-valued array from each choice of
coordinates. For every pair of rows it checks that each field element
occurs eight times in their difference. This checks 149,776 row pairs for
the listed coordinates and another 149,776 for the four-square choices.
Both commands use exact arithmetic and local files.
"""


def build():
    entries = {name: (ROOT / name).read_bytes() for name in FILES}
    entries["replay.py"] = (ROOT / "scripts/replay_index_eight.py").read_bytes()
    entries["README.txt"] = README.encode()
    DEST.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=DEST.parent) as temporary:
        path = Path(temporary) / DEST.name
        with ZipFile(path, "w") as archive:
            for name, content in sorted(entries.items()):
                info = ZipInfo(name, (2026, 12, 9, 0, 0, 0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                archive.writestr(info, content, compress_type=ZIP_DEFLATED, compresslevel=9)
        if not DEST.exists() or path.read_bytes() != DEST.read_bytes():
            path.replace(DEST)


if __name__ == "__main__":
    build()
