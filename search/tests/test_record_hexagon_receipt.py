"""Exercise the local Hexagon receipt CLI in isolated repository roots."""
from hashlib import sha256
import json
import sys

import pytest

from scripts import record_hexagon_receipt as importer


TITLE = "Hadamard orders in short intervals"
ARTICLE = "2612.99999"


@pytest.fixture
def checkout(tmp_path, monkeypatch):
    root = tmp_path / "checkout"
    root.mkdir()
    monkeypatch.setattr(importer, "ROOT", root)
    source = tmp_path / "main.tex"
    source.write_text(f"\\title{{{TITLE}}}\n")
    return root, source


def receipt(version):
    return {
        "identifier": ARTICLE,
        "versionId": f"{ARTICLE}v{version}",
        "draftId": f"revision-{version}",
        "title": TITLE,
        "receivedAt": "2026-12-10T01:00:00Z",
        "sourceTreeSha256": "f" * 64,
    }


def run_cli(monkeypatch, source, payload, *options):
    incoming = source.parent / "incoming.json"
    incoming.write_text(json.dumps(payload))
    monkeypatch.setattr(sys, "argv", ["record_hexagon_receipt.py", str(incoming), str(source),
                                      "--origin", "browser", *options])
    importer.main()


def test_browser_revision_updates_the_matching_form_and_preserves_its_profile(checkout, monkeypatch):
    root, source = checkout
    index = root / ".local" / "hexagon-submission-origins.json"
    index.parent.mkdir()
    old = {
        "title": TITLE,
        "origin": "ORCID browser session",
        "published_version": ARTICLE + "v2",
        "owner_confirmation_url": "https://hexagonmath.org/submit/revision-2",
        "pending_revision_form": "https://hexagonmath.org/submit/revision-3",
        "chrome_profile_directory": "Default",
    }
    index.write_text(json.dumps({ARTICLE: old}))
    digest = sha256(source.read_bytes()).hexdigest()
    payload = {"receipt": receipt(3), "status": "under_review",
               "uploads": [{"kind": "source", "relativePath": "main.tex",
                            "sizeBytes": source.stat().st_size, "sha256": digest}]}

    run_cli(monkeypatch, source, payload)

    entry = json.loads(index.read_bytes())[ARTICLE]
    assert entry["receipt_version"] == ARTICLE + "v3"
    assert entry["chrome_profile_directory"] == "Default"
    assert entry["owner_confirmation_url"] == old["pending_revision_form"]
    assert "pending_revision_form" not in entry
    assert entry["history"] == [old]
    saved = json.loads((root / entry["private_record"]).read_bytes())
    assert saved["receipt"]["sourceTreeSha256"] != entry["source_sha256"] == digest
    assert saved["source_hash_basis"] == "recorded file digest"

    snapshot = index.read_bytes()
    with pytest.raises(SystemExit) as error:
        run_cli(monkeypatch, source, receipt(2))
    assert error.value.code != 0
    assert index.read_bytes() == snapshot
    assert not (index.parent / "hexagon-receipts" / f"{ARTICLE}v2.json").exists()


def test_check_bare_receipt_leaves_fresh_checkout_untouched(checkout, monkeypatch):
    root, source = checkout
    run_cli(monkeypatch, source, receipt(3), "--check")
    assert list(root.iterdir()) == []


def test_bare_receipt_retains_local_source_provenance(checkout, monkeypatch):
    root, source = checkout
    run_cli(monkeypatch, source, receipt(3))
    saved = root / ".local" / "hexagon-receipts" / f"{ARTICLE}v3.json"
    assert json.loads(saved.read_bytes())["source_hash_basis"] == "supplied local manuscript"
    reread = importer.read_deposit(saved, source)
    assert reread["source_hash_basis"] == "supplied local manuscript"
    assert reread["source"] == sha256(source.read_bytes()).hexdigest()


def test_known_owner_record_matches_even_when_public_and_private_numbers_differ(checkout, monkeypatch):
    root, source = checkout
    index = root / ".local" / "hexagon-submission-origins.json"
    index.parent.mkdir()
    index.write_text(json.dumps({ARTICLE: {
        "title": TITLE, "origin": "ORCID browser session", "published_version": ARTICLE + "v2",
        "owner_confirmation_url": "https://hexagonmath.org/submit/revision-1",
    }}))

    run_cli(monkeypatch, source, receipt(1))

    entry = json.loads(index.read_bytes())[ARTICLE]
    assert entry["published_version"] == ARTICLE + "v2"
    assert entry["receipt_version"] == ARTICLE + "v1"
    assert "history" not in entry
