#!/usr/bin/env python3
"""Replay a dated --check command with the exact pre-split source bytes.

Example, from the repository root:
  python scripts/replay_historical.py experiments.scalar_lift.echelon_preflight --check

This attests the archived implementation. Current implementations have their
own tests, exact source hashes and separately audited path transformations.
Use check modes only: the temporary tree links most retained evidence folders,
so this launcher is not a sandbox for untrusted programs.
"""
import argparse
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.historical_source import Snapshot


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--timeout', type=int, default=600)
    parser.add_argument('module', help='Historical dotted module name')
    parser.add_argument('arguments', nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    if '--check' not in args.arguments:
        parser.error('an explicit --check mode is required')
    if args.timeout <= 0:
        parser.error('--timeout must be positive')
    if any(arg.startswith('--') and arg != '--check' for arg in args.arguments):
        parser.error('only --check and its positional certificate path are accepted')
    archive = Snapshot(ROOT / 'archive/layout-before-split-20261129/manifest.json')
    # This verifier requires its resolved certificate paths to stay inside its
    # source tree. The other data roots can remain linked for every replay.
    copies = ('certificates',) if args.module == 'scripts.audit_known_order_provenance' else ()
    result = archive.replay_module(args.module, args.arguments,
        data_roots={name: ROOT / name for name in archive.manifest['external_data_roots']},
        timeout=args.timeout, copy_roots=copies)
    sys.stdout.write(result.stdout)
    sys.stderr.write(result.stderr)
    return result.returncode


if __name__ == '__main__':
    raise SystemExit(main())
