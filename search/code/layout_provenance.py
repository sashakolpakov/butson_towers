"""Verify dated evidence after the search/theory directory split.

Saved certificates keep their original paths and source hashes. Data files
are read at their current locations with their original byte hashes. A
changed source hash is accepted only after checking the archived original
and an exact, mechanical namespace/path substitution against the active
file. Mathematical fields and witness hashes are compared without changes.
"""
from functools import lru_cache
import hashlib
from pathlib import Path

from scripts.historical_source import Snapshot

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = Path('archive/layout-before-split-20261129/manifest.json')
THEORY_MODULES = ('existence_product_closure', 'quaternion_bridge_exact')


def relocated_path(name):
    for module in THEORY_MODULES:
        old = 'experiments/scalar_lift/' + module + '.py'
        if name == old:
            return 'theory/code/' + module + '.py'
    if name.startswith('experiments/scalar_lift/'):
        return 'search/code/' + name[len('experiments/scalar_lift/'):]
    if name.startswith('docs/'):
        return 'search/' + name
    return name


def relocate_text(value):
    for module in THEORY_MODULES:
        value = value.replace('experiments.scalar_lift.' + module,
                              'theory.code.' + module)
        value = value.replace('experiments/scalar_lift/' + module + '.py',
                              'theory/code/' + module + '.py')
    value = value.replace('experiments.scalar_lift', 'search.code')
    value = value.replace('experiments/scalar_lift', 'search/code')
    for quote in ("'", '"'):
        value = value.replace(quote + 'docs/', quote + 'search/docs/')
    return value


@lru_cache(maxsize=2)
def snapshot(root=ROOT):
    return Snapshot(Path(root) / ARCHIVE)


def verified_source_digest(root, old_path, expected=None):
    """Return the actual relocated digest only for an exact path-only edit."""
    root = Path(root)
    old = snapshot(root).read_bytes(old_path, expected)
    current = (root / relocated_path(old_path)).read_bytes()
    if relocate_text(old.decode()).encode() != current:
        raise ValueError('Source differs beyond declared relocation: ' + old_path)
    return hashlib.sha256(current).hexdigest()


def read_bound(root, reference):
    """Read a dated input, checking its exact data or archived source digest."""
    root = Path(root)
    name, expected = reference['path'], reference['sha256']
    path = root / relocated_path(name)
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() == expected:
        return raw
    if name.endswith('.py') and relocated_path(name) != name:
        verified_source_digest(root, name, expected)
        return snapshot(root).read_bytes(name, expected)
    raise ValueError('Input hash mismatch: ' + name)


def assert_relocated_report(current, saved, implementations=(), root=ROOT):
    """Compare every field, permitting only independently verified relocation.

    Callers explicitly list the historical implementation files whose source
    digests appear in the report. No other digest is replaced or ignored.
    """
    root = Path(root)
    substitutions = {}
    for name in implementations:
        old = snapshot(root).source_digest(name)
        substitutions[old] = verified_source_digest(root, name, old)

    def compare(actual, historical, where):
        if type(actual) is not type(historical):
            raise ValueError('Certificate JSON types differ at ' + where)
        if isinstance(actual, dict) and isinstance(historical, dict):
            matched = set()
            for key, value in historical.items():
                target = key if key in actual else relocated_path(key)
                if target not in actual or target in matched:
                    raise ValueError('Certificate keys differ at ' + where)
                matched.add(target)
                compare(actual[target], value, where + '.' + target)
            if matched != actual.keys():
                raise ValueError('Certificate keys differ at ' + where)
            return
        if isinstance(actual, list) and isinstance(historical, list) and len(actual) == len(historical):
            for i, (a, b) in enumerate(zip(actual, historical)):
                compare(a, b, where + '[' + str(i) + ']')
            return
        if actual == historical:
            return
        if isinstance(actual, str) and isinstance(historical, str):
            moved = relocated_path(relocate_text(historical))
            if actual == moved or actual == substitutions.get(historical):
                return
        raise ValueError('Certificate differs beyond declared relocation at ' + where)

    compare(current, saved, '$')
