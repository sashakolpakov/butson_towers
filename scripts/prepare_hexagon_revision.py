"""Prepare the single upload file and locate a paper's existing Hexagon submission."""

import argparse
import hashlib
import json
import re
import subprocess
import sys
import webbrowser
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen
from zipfile import BadZipFile, ZipFile


ROOT = Path(__file__).resolve().parents[1]
REGISTRY = Path(".local/hexagon-submission-origins.json")
ACCOUNT = "https://hexagonmath.org/account"
ARTICLE = re.compile(r"[0-9]{4}\.[0-9]{5}")
OWNER_ID = re.compile(r"[A-Za-z0-9_-]{1,128}")


def words(title):
    return " ".join(re.findall(r"[a-z0-9]+", title.lower()))


def prepare(root, query):
    """Select one manuscript, check its archive and atomically stage main.tex."""
    registry_path = root / REGISTRY
    registry = json.loads(registry_path.read_text()) if registry_path.exists() else {}
    if not isinstance(registry, dict):
        raise ValueError("Expected an object in the local submission registry.")
    query = query.strip().removeprefix("hexagon:")
    article = query if ARTICLE.fullmatch(query) else None
    if article:
        if article not in registry:
            raise ValueError("This checkout has no receipt for that ID. Select the paper by title.")
        query = registry[article]["title"]
    for suffix in (".tex", ".pdf", ".zip"):
        query = query.removesuffix(suffix)
    wanted = words(query)
    papers = sorted((root / "manuscripts").glob("*.tex"))
    matches = [paper for paper in papers if words(paper.stem) == wanted]
    if not matches and wanted and not article:
        matches = [paper for paper in papers if f" {wanted} " in f" {words(paper.stem)} "]
    if len(matches) != 1:
        choices = ", ".join(paper.stem for paper in matches or papers)
        raise ValueError(f"Select one manuscript by title or filename. Choices: {choices}")
    paper = matches[0]
    entries = [(key, entry) for key, entry in registry.items()
               if words(entry["title"]) == words(paper.stem)]
    if len(entries) > 1:
        raise ValueError("The registry assigns this title to more than one article.")
    record = None
    if entries:
        key, entry = entries[0]
        if not ARTICLE.fullmatch(key):
            raise ValueError("Invalid article ID in the local submission registry.")
        record = dict(entry, article_id=key)

    source = paper.read_bytes()
    archive = root / "release" / "manuscript_sources" / (paper.stem + ".zip")
    try:
        with ZipFile(archive) as package:
            valid = package.namelist() == ["main.tex"] and package.read("main.tex") == source
    except (BadZipFile, FileNotFoundError):
        valid = False
    if not valid:
        raise ValueError(f"Rebuild {archive.name} with python3 scripts/build_submission_sources.py.")
    target = root / "build" / "hexagon-upload" / paper.stem / "main.tex"
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.is_file() or target.read_bytes() != source:
        with TemporaryDirectory(dir=target.parent) as directory:
            tmp = Path(directory) / target.name
            tmp.write_bytes(source)
            tmp.replace(target)
    return target, record


def owner_page(record):
    """Accept only the ordinary owner pages on Hexagon's HTTPS origin."""
    if not record:
        return ACCOUNT
    for field in ("pending_revision_form", "owner_confirmation_url"):
        saved = record.get(field)
        if saved:
            if not re.fullmatch(r"https://hexagonmath\.org/submit/[A-Za-z0-9_-]{1,128}", saved):
                raise ValueError("Invalid owner link in the private registry.")
            return saved
    draft = record.get("owner_submission_id")
    if draft:
        if not OWNER_ID.fullmatch(draft):
            raise ValueError("Invalid private receipt locator.")
        return f"https://hexagonmath.org/submit/{draft}"
    return ACCOUNT


def check_public(article, digest):
    """Compare the entry point even if its published filename differs from main.tex."""
    req = Request(f"https://hexagonmath.org/api/v1/works/{article}/source",
                  headers={"User-Agent": "Mozilla/5.0 (Butson Towers manuscript check)",
                           "Accept": "application/json"})
    try:
        with urlopen(req, timeout=20) as response:
            source = json.load(response)["source"]
    except HTTPError as error:
        if error.code == 404:
            return "Hexagon has no public source tree at this ID."
        raise
    version = source["identifier"].removeprefix("hexagon:")
    if not re.fullmatch(re.escape(article) + r"v[1-9][0-9]*", version):
        raise ValueError("Hexagon returned a source tree for another article.")
    entries = [f for f in source["files"] if f["path"] == source["entryPoint"]]
    if len(entries) != 1 or not re.fullmatch(r"[0-9a-fA-F]{64}", entries[0].get("sha256", "")):
        raise ValueError("Hexagon did not identify one hashed manuscript entry point.")
    same = entries[0]["sha256"].lower() == digest
    return f"Public {version}: " + ("exact source match." if same else "different manuscript bytes.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paper", help="title, distinctive phrase, filename stem or recorded article ID")
    parser.add_argument("--status", action="store_true",
                        help="compare the public source for papers using the API workflow")
    parser.add_argument("--open", action="store_true",
                        help="show the upload file in Finder on macOS and open the owner page when applicable")
    args = parser.parse_args()
    target, record = prepare(ROOT, args.paper)
    print(f"Upload file: {target}")
    if target.parent.name == "hadamard_orders_in_short_intervals":
        print("Upload main.tex manually. The Hexagon API may not work for this paper.")
        if args.open and sys.platform == "darwin":
            subprocess.run(["open", "-R", str(target)], check=True)
        return
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    if record:
        print(f"Hexagon article: {record['article_id']} ({record['origin']})")
        if record.get("source_sha256") == digest and record.get("receipt_version"):
            if record.get("source_hash_basis") == "supplied local manuscript":
                print(f"Local source saved with receipt {record['receipt_version']}. "
                      "Use --status to compare it with the public edition.")
            else:
                print(f"These source bytes were already recorded for {record['receipt_version']}.")
        if record.get("pending_revision_form"):
            print("A revision form is already recorded. Check its current status before uploading.")
        if args.status:
            print(check_public(record["article_id"], digest))
    else:
        print("No private receipt in this checkout. Find this title under Account → Your submissions.")
        if args.status:
            raise ValueError("A registered article ID is required for the public source check.")
    if args.open:
        page = owner_page(record)
        if sys.platform == "darwin":
            subprocess.run(["open", "-R", str(target)], check=True)
        profile = record.get("chrome_profile_directory") if record else None
        chrome = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")
        if sys.platform == "darwin" and profile and chrome.is_file():
            if not re.fullmatch(r"Default|Profile [0-9]+", profile):
                raise ValueError("Invalid Chrome profile directory in the private registry.")
            subprocess.Popen([chrome, f"--profile-directory={profile}", page],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                             start_new_session=True)
        elif not webbrowser.open(page):
            raise ValueError("Open https://hexagonmath.org/account in your signed-in browser.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, URLError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit(str(error)) from None
