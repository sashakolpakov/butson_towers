"""Build an optional offline copy of the Paley sections data and replay."""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "build/replays/hadamard_sections_of_paley_matrices_supplement.zip"
SOURCES = {
    "search/code": (
        "verify_paley_twelve_interval.py", "verify_paley_twelve_prime_powers.py",
        "paley_order_twelve.cpp", "paley_subset_orbits.cpp", "paley_order_sixteen.cpp",
        "paley_order_sixteen_prefix.cpp", "check_paley_order_sixteen.py",
        "paley_walsh_field_table.hpp", "verify_paley_sixteen_prime_powers.py",
        "hadamard_sixteen_row_orbits.cpp", "hadamard_sixteen_random_rows.py",
        "hadamard_sixteen_subset_orbits.cpp", "hadamard_sixteen_row_overlaps.py",
        "check_sixteen_row_subset_isomorphisms.cpp", "hadamard_random_row_thinning.py",
        "hadamard_twelve_row_overlaps.cpp", "hadamard_twelve_random_rows.py",
        "find_paley_twelve_interval.cpp", "paley_orbit_sections.py", "prime_phase_gauss_sections.py",
    ),
    "search/data": (
        "prime-phase-gauss-sections.json", "prime-phase-gauss-sections-additional.json",
        "paley-twelve-primes-199-25999.csv",
        "paley-twelve-proper-prime-powers.json", "mckay-hadamard-order16.txt",
        "paley-order-sixteen.json", "hadamard-twelve-row-overlaps.json",
        "hadamard-sixteen-subset-orbits.json",
    ),
}


def build():
    entries = {"replay.py": (ROOT / "scripts/replay_paley_sections.py").read_bytes(),
               "LICENSE": (ROOT / "LICENSE").read_bytes(),
               "README.txt": (
                   "Hadamard sections of Paley matrices, 8 December 2026\n\n"
                   "Repository: https://github.com/sashakolpakov/butson_towers\n"
                   "In a repository checkout, run python3 scripts/replay_paley_sections.py.\n\n"
                   "From this directory run python3 replay.py (Python 3.10 or newer).\n"
                   "The replay uses the standard library and a C++20 compiler with 128-bit integers.\n"
                   "Set CXX to the compiler path if needed. The longest check enumerates row sets over F49.\n"
                   "To build the order-564 matrix and count all its row differences, install NumPy and SymPy,\n"
                   "then run python3 -m search.code.prime_phase_gauss_sections --expanded 564.\n"
                   "Hall representatives from B. D. McKay: https://users.cecs.anu.edu.au/~bdm/data/hadamard/had16.txt\n"
               ).encode()}
    for directory, names in SOURCES.items():
        for name in names:
            relative = f"{directory}/{name}"
            entries[relative] = (ROOT / relative).read_bytes()
    DEST.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=DEST.parent) as temporary:
        candidate = Path(temporary) / DEST.name
        with ZipFile(candidate, "w") as archive:
            for name, content in sorted(entries.items()):
                info = ZipInfo(name, (2026, 12, 8, 0, 0, 0))
                info.external_attr = 0o100644 << 16
                archive.writestr(info, content, compress_type=ZIP_DEFLATED, compresslevel=9)
        if not DEST.exists() or candidate.read_bytes() != DEST.read_bytes():
            candidate.replace(DEST)


if __name__ == "__main__":
    build()
