"""Prepare a Hexagon upload without touching a browser or submission service."""
from io import BytesIO
import json
from zipfile import ZipFile

import pytest

from scripts.build_submission_sources import package_bytes
from scripts import prepare_hexagon_revision as revision
from scripts.prepare_hexagon_revision import prepare


def write_paper(root, title):
    stem = title.lower().replace(" ", "_")
    source = root / "manuscripts" / f"{stem}.tex"
    archive = root / "release" / "manuscript_sources" / f"{stem}.zip"
    source.parent.mkdir(parents=True, exist_ok=True)
    archive.parent.mkdir(parents=True, exist_ok=True)
    source.write_text(f"\\documentclass{{article}}\n\\title{{{title}}}\n")
    archive.write_bytes(package_bytes(source.read_bytes()))
    return source, archive


@pytest.mark.parametrize("query", ["hadamard_orders_in_short_intervals", "Hadamard orders in short intervals"])
def test_prepare_in_checkout_without_private_registry(tmp_path, query):
    source, _ = write_paper(tmp_path, "Hadamard orders in short intervals")
    path, record = prepare(tmp_path, query)
    assert path == tmp_path / "build" / "hexagon-upload" / source.stem / "main.tex"
    assert path.read_bytes() == source.read_bytes()
    assert record is None
    assert list(path.parent.iterdir()) == [path]


def test_ambiguous_title_creates_no_upload(tmp_path):
    write_paper(tmp_path, "Hadamard orders in short intervals")
    write_paper(tmp_path, "Hadamard sections of Paley matrices")
    with pytest.raises((ValueError, SystemExit)):
        prepare(tmp_path, "Hadamard")
    assert not (tmp_path / "build" / "hexagon-upload").exists()


def test_article_id_resolves_to_its_registered_title(tmp_path):
    write_paper(tmp_path, "Hadamard sections of Paley matrices")
    title = "Hadamard orders in short intervals"
    source, _ = write_paper(tmp_path, title)
    article = "2612.99999"
    entry = {"title": title, "origin": "ORCID browser session", "published_version": article + "v2"}
    registry = tmp_path / ".local" / "hexagon-submission-origins.json"
    registry.parent.mkdir()
    registry.write_text(json.dumps({article: entry}))

    path, record = prepare(tmp_path, article)
    assert path.parent.name == source.stem
    assert path.read_bytes() == source.read_bytes()
    assert record["title"] == title
    assert record["origin"] == entry["origin"]


@pytest.mark.parametrize("problem", ["stale source", "extra archive member"])
def test_invalid_release_preserves_previously_prepared_file(tmp_path, problem):
    source, archive = write_paper(tmp_path, "Hadamard orders in short intervals")
    path, _ = prepare(tmp_path, source.stem)
    previous = path.read_bytes()
    replacement = previous + b"% next edition\n"
    source.write_bytes(replacement)
    archive.write_bytes(package_bytes(replacement))
    if problem == "stale source":
        source.write_bytes(replacement + b"% updated after packaging\n")
    else:
        with ZipFile(archive, "a") as package:
            package.writestr("supplement.txt", b"unexpected ancillary material")

    with pytest.raises((ValueError, SystemExit)):
        prepare(tmp_path, source.stem)
    assert path.read_bytes() == previous
    assert list(path.parent.iterdir()) == [path]


def test_reuses_the_saved_form_before_the_older_receipt():
    pending = "https://hexagonmath.org/submit/current-form"
    parent = "https://hexagonmath.org/submit/published-parent"
    record = {"pending_revision_form": pending, "owner_confirmation_url": parent}
    assert revision.owner_page(record) == pending
    assert revision.owner_page({"owner_confirmation_url": parent}) == parent
    assert revision.owner_page(None) == revision.ACCOUNT


@pytest.mark.parametrize("url", ["https://example.test/submit/current-form",
                                 "http://hexagonmath.org/submit/current-form"])
def test_rejects_unexpected_owner_origin(url):
    with pytest.raises(ValueError):
        revision.owner_page({"pending_revision_form": url})


def test_public_check_uses_the_declared_entry_point(monkeypatch):
    article = "2612.99999"
    entry = "hadamard_orders_in_short_intervals.tex"
    manifest = {
        "identifier": f"hexagon:{article}v2",
        "entryPoint": entry,
        "files": [
            {"path": "other.tex", "sha256": "a" * 64},
            {"path": entry, "sha256": "b" * 64},
        ],
    }

    def public_source(request, timeout):
        assert request.full_url == f"https://hexagonmath.org/api/v1/works/{article}/source"
        assert not request.has_header("Authorization")
        return BytesIO(json.dumps({"source": manifest}).encode())

    monkeypatch.setattr(revision, "urlopen", public_source)
    assert "exact source match" in revision.check_public(article, "b" * 64)
    assert "different manuscript" in revision.check_public(article, "a" * 64)
    manifest["identifier"] = "hexagon:2612.99998v2"
    with pytest.raises(ValueError):
        revision.check_public(article, "b" * 64)


def test_short_interval_revision_only_reveals_upload(tmp_path, monkeypatch, capsys):
    source, _ = write_paper(tmp_path, "Hadamard orders in short intervals")
    monkeypatch.setattr(revision, "ROOT", tmp_path)
    monkeypatch.setattr(revision.sys, "platform", "darwin")
    monkeypatch.setattr(revision.sys, "argv", ["prepare", "short intervals", "--status", "--open"])
    monkeypatch.setattr(revision, "check_public", lambda *args: pytest.fail("unexpected API call"))
    monkeypatch.setattr(revision, "owner_page", lambda *args: pytest.fail("unexpected browser lookup"))
    calls = []
    monkeypatch.setattr(revision.subprocess, "run", lambda args, check: calls.append(args))

    revision.main()

    target = tmp_path / "build" / "hexagon-upload" / source.stem / "main.tex"
    assert calls == [["open", "-R", str(target)]]
    assert "Hexagon API may not work" in capsys.readouterr().out
