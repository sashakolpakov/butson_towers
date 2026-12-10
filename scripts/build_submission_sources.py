"""Package each current paper as a single main.tex for submission."""

import argparse
from io import BytesIO
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parents[1]
PAPERS = ROOT / "manuscripts"
PACKAGES = ROOT / "release" / "manuscript_sources"


def package_bytes(source):
    buffer = BytesIO()
    with ZipFile(buffer, "w") as archive:
        # Fixed metadata and an uncompressed entry make the bytes reproducible.
        member = ZipInfo("main.tex", (1980, 1, 1, 0, 0, 0))
        member.create_system = 3
        member.external_attr = 0o100644 << 16
        archive.writestr(member, source)
    return buffer.getvalue()


def compile_paper(archive, title):
    with TemporaryDirectory() as work:
        archive.extract("main.tex", work)
        result = subprocess.run(
            ["latexmk", "-norc", "-pdf", "-no-shell-escape", "-Werror",
             "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
            cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if result.returncode:
            raise SystemExit(f"{title}: LaTeX build failed\n{result.stdout}")
        log = (Path(work) / "main.log").read_text(errors="replace")
        warnings = re.findall(
            r"^(?:LaTeX Warning:|(?:Package|Class) \S+ Warning:|(?:Over|Under)full \\[hv]box).*$",
            log, re.MULTILINE,
        )
        if warnings:
            print(f"{title}: " + "\n".join(warnings))
        pages = re.search(r"Output written on main\.pdf \((\d+) pages?", log)
        if not pages:
            raise SystemExit(f"{title}: missing PDF page count in the final LaTeX log")
        print(f"{title}: {pages[1]} pages, {len(warnings)} warnings")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="verify the existing archives without rewriting them")
    parser.add_argument("--compile", action="store_true",
                        help="compile each archived main.tex in an empty directory")
    args = parser.parse_args()

    sources = sorted(PAPERS.glob("*.tex"))
    if not sources:
        raise SystemExit(f"No manuscripts found in {PAPERS}")
    if not args.check:
        PACKAGES.mkdir(parents=True, exist_ok=True)
    expected = {paper.with_suffix(".zip").name for paper in sources}
    extra = sorted(path.name for path in PACKAGES.glob("*.zip") if path.name not in expected)
    if extra:
        raise SystemExit("No current manuscript for: " + ", ".join(extra))

    for paper in sources:
        source = paper.read_bytes()
        target = PACKAGES / paper.with_suffix(".zip").name
        expected_bytes = package_bytes(source)
        if not target.is_file() or target.read_bytes() != expected_bytes:
            if args.check:
                raise SystemExit(f"Missing or out-of-date archive: {target.name}")
            with TemporaryDirectory(dir=PACKAGES) as temp:
                replacement = Path(temp) / target.name
                replacement.write_bytes(expected_bytes)
                replacement.replace(target)
        with ZipFile(target) as archive:
            if archive.namelist() != ["main.tex"] or archive.read("main.tex") != source:
                raise SystemExit(f"{target.name}: main.tex differs from {paper.name}")
            if args.compile:
                compile_paper(archive, paper.stem)
    print(f"Verified {len(sources)} manuscript source archives.")


if __name__ == "__main__":
    main()
