"""Record a completed Hexagon deposit for the next revision. Uses local files only."""

import argparse
from contextlib import contextmanager
from datetime import datetime
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile


ROOT = Path(__file__).resolve().parents[1]
ORIGINS = {"api": "submission bearer", "browser": "ORCID browser session"}
RECORDED = "recorded file digest"
LOCAL_ONLY = "supplied local manuscript"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def version_number(article, version):
    match = re.fullmatch(re.escape(article) + r"v([1-9][0-9]*)", version)
    require(match, "Version does not identify this article.")
    return int(match[1])


def manuscript_title(source):
    # The current manuscripts use inline math delimiters or a line break in the title.
    title = re.search(r"(?m)^\s*\\title\s*\{([^{}]*)\}", source.decode())
    require(title, "Could not read a plain manuscript title from the supplied TeX.")
    plain = title[1].replace(r"\\", " ").replace(r"\(", "").replace(r"\)", "").replace("$", "")
    return " ".join(plain.split())


def read_deposit(receipt_path, source_path):
    envelope = json.loads(receipt_path.read_bytes())
    data = envelope.get("body", envelope)
    receipt = data.get("receipt", data)
    # Retain the private locator, title and dates, without copying account or upload data.
    receipt = {k: receipt[k] for k in ("identifier", "versionId", "draftId", "title",
                                       "receivedAt", "sourceTreeSha256")}
    article, draft = receipt["identifier"], receipt["draftId"]
    require(re.fullmatch(r"[0-9]{4}\.[0-9]{5}", article), "Invalid article identifier.")
    version_number(article, receipt["versionId"])
    require(re.fullmatch(r"[A-Za-z0-9_-]{1,128}", draft), "Invalid private draft locator.")
    require(re.fullmatch(r"[a-fA-F0-9]{64}", receipt["sourceTreeSha256"]),
            "Invalid receipt source-tree digest.")
    try:
        datetime.fromisoformat(receipt["receivedAt"].replace("Z", "+00:00"))
    except ValueError:
        raise ValueError("Invalid receipt timestamp.") from None
    source = source_path.read_bytes()
    require(manuscript_title(source) == receipt["title"], "Receipt and manuscript titles differ.")
    digest = hashlib.sha256(source).hexdigest()
    for key, expected in (("workIdentifier", article), ("versionId", receipt["versionId"]),
                          ("draftId", draft), ("draft", draft)):
        if isinstance(data.get(key), str):
            require(data[key] == expected, "Envelope and receipt identify different deposits.")
    if "receipt" in data and data.get("id"):
        require(data["id"] == draft, "Envelope and receipt identify different drafts.")
    uploaded_sha = None
    if "uploads" in data:
        uploads = data["uploads"]
        require(len(uploads) == 1 and uploads[0].get("kind") == "source"
                and uploads[0].get("relativePath", "").endswith(".tex")
                and uploads[0].get("sizeBytes") == len(source),
                "The server's uploaded-file inventory differs from the manuscript.")
        uploaded_sha = uploads[0].get("sha256")
    hashes = [data.get("source"), data.get("source_sha256"), uploaded_sha]
    hashes = [h for h in hashes if h is not None]
    require(all(h == digest for h in hashes), "Manuscript differs from the recorded file digest.")
    # A local dispatch record also has the server's successful per-part checksum check.
    attested = uploaded_sha or (data.get("source") and data.get("uploaded") is True
                               and data.get("parts_ok") is True)
    basis = RECORDED if attested else data.get("source_hash_basis", LOCAL_ONLY)
    require(basis in (RECORDED, LOCAL_ONLY) and (hashes or basis == LOCAL_ONLY),
            "Unsupported file digest evidence.")
    return dict(receipt=receipt, draft=draft, source=digest, source_hash_basis=basis,
                status=data.get("status") if isinstance(data.get("status"), str) else "received",
                checked_at=data.get("checked_at") or None)


def merge(registry, deposit, origin, private_record, credential):
    r = deposit["receipt"]
    article, version, draft = r["identifier"], r["versionId"], r["draftId"]
    old = registry.get(article, {})
    previous = old.get("receipt_version")
    published = old.get("published_version")
    form = f"https://hexagonmath.org/submit/{draft}"
    matching_parent = old.get("owner_confirmation_url") == form or old.get("owner_submission_id") == draft
    matching_form = old.get("pending_revision_form") == form
    if previous:
        same = previous == version
        require(version_number(article, version) >= version_number(article, previous),
                "An older receipt cannot replace the recorded edition.")
    else:
        # The public and private version numbers can differ for exactly the same deposit.
        same = matching_parent
        if published and not (matching_parent or matching_form):
            require(version_number(article, version) > version_number(article, published),
                    "Confirm the owner record before replacing a public edition.")
    if same:
        old_draft = old.get("owner_submission_id")
        old_confirmation = old.get("owner_confirmation_url")
        require((not old_draft or old_draft == draft)
                and (not old_confirmation or old_confirmation == form)
                and old.get("title") == r["title"]
                and old.get("origin") == ORIGINS[origin]
                and old.get("source_sha256", deposit["source"]) == deposit["source"],
                "A different submission is already recorded for that version.")
        if origin == "api" and old.get("credential_file"):
            require((ROOT / old["credential_file"]).resolve() == (ROOT / credential).resolve(),
                    "This receipt is already associated with a different credential file.")
    entry = dict(old) if same else {}
    if old and not same:
        entry["history"] = [*old.get("history", []), {k: v for k, v in old.items() if k != "history"}]
    if same and old.get("private_record") and (ROOT / old["private_record"]).is_file():
        private_record = old["private_record"]
    entry.update(title=r["title"], origin=ORIGINS[origin], receipt_version=version,
                 owner_submission_id=draft, private_record=private_record, source_sha256=deposit["source"])
    if not same or old.get("source_hash_basis") != RECORDED:
        entry["source_hash_basis"] = deposit["source_hash_basis"]
    if origin == "api":
        entry["credential_file"] = credential
    else:
        entry["owner_confirmation_url"] = form
        if old.get("chrome_profile_directory"):
            entry["chrome_profile_directory"] = old["chrome_profile_directory"]
    if old.get("published_version"):
        entry["published_version"] = old["published_version"]
    if old.get("pending_revision_form") == form:
        entry.pop("pending_revision_form", None)
    elif old.get("pending_revision_form"):
        entry["pending_revision_form"] = old["pending_revision_form"]
    registry[article] = entry
    return entry


def write_private(path, value):
    with NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        temp = Path(handle.name)
        try:
            json.dump(value, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            temp.unlink(missing_ok=True)
            raise
    try:
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


@contextmanager
def locked(private, check):
    if not private.exists() and check:
        yield
        return
    if not check:
        private.mkdir(mode=0o700, exist_ok=True)
    fd = os.open(private, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_SH if check else fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


def record(args):
    credential = None
    if args.origin == "api":
        require(args.credential_file and args.credential_file.is_file(),
                "Specify the existing credential file used for this API deposit.")
        path = args.credential_file.resolve()
        credential = str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path)
    else:
        require(not args.credential_file, "The browser origin takes no credential file.")
    deposit = read_deposit(args.receipt, args.source)
    private = ROOT / ".local"
    index = private / "hexagon-submission-origins.json"
    saved = private / "hexagon-receipts" / (deposit["receipt"]["versionId"] + ".json")
    with locked(private, args.check):
        registry = json.loads(index.read_bytes()) if index.exists() else {}
        entry = merge(registry, deposit, args.origin, str(saved.relative_to(ROOT)), credential)
        record_path = ROOT / entry["private_record"]
        if record_path.is_file():
            existing = read_deposit(record_path, args.source)
            require(existing["receipt"] == deposit["receipt"],
                    "The retained private receipt differs from the input receipt.")
            if existing["source_hash_basis"] == RECORDED:
                entry["source_hash_basis"] = RECORDED
        if not args.check:
            if not record_path.is_file():
                saved.parent.mkdir(mode=0o700, exist_ok=True)
                write_private(saved, deposit)
            elif record_path == saved and existing["source_hash_basis"] == LOCAL_ONLY and deposit["source_hash_basis"] == RECORDED:
                saved_data = json.loads(saved.read_bytes())
                saved_data["source_hash_basis"] = RECORDED
                write_private(saved, saved_data)
            write_private(index, registry)
    print("Validated receipt and manuscript." if args.check else "Recorded the receipt in the private revision registry.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, help="official receipt JSON or its deposit envelope")
    parser.add_argument("source", type=Path, help="exact .tex file that was submitted")
    parser.add_argument("--origin", choices=ORIGINS, required=True)
    parser.add_argument("--credential-file", type=Path, help="path to the API deposit's original key file")
    parser.add_argument("--check", action="store_true", help="validate without writing any files")
    try:
        record(parser.parse_args())
    except (KeyError, TypeError, AttributeError, OSError, UnicodeError, json.JSONDecodeError):
        parser.exit(1, "Could not read a valid local receipt, manuscript, or registry.\n")
    except ValueError as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
