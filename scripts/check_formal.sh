#!/usr/bin/env bash
set -euo pipefail
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
python3 "$ROOT/scripts/check_lean_literal_data.py"
python3 "$ROOT/scripts/check_lean_additional_sources.py"
python3 "$ROOT/scripts/check_lean_manuscript_inventory.py"
cd "$ROOT/formal"
python3 build.py
PYTHONPATH="$ROOT/release/lean_verification/source${PYTHONPATH:+:$PYTHONPATH}" python3 - <<'PY_AUDIT'
from pathlib import Path
from verify import parse_axioms, run
reports = parse_axioms(run(["lake", "env", "lean", "AuditAxioms.lean"], Path.cwd()))
print(f"Validated {len(reports)} theorem reports: standard axioms only.")
PY_AUDIT

PYTHONPATH="$ROOT/release/lean_sixth_root_pair/source${PYTHONPATH:+:$PYTHONPATH}" python3 - <<'PY_PAIR_AUDIT'
from pathlib import Path
from verify import parse_axioms, run
reports = parse_axioms(run(["lake", "env", "lean", "AuditSixthRootPair.lean"], Path.cwd()))
print(f"Validated {len(reports)} sixth-root matrix reports: standard axioms only.")
PY_PAIR_AUDIT

PYTHONPATH="$ROOT/release/additional_source_verification/source${PYTHONPATH:+:$PYTHONPATH}" python3 - <<'PY_ADDITIONAL_AUDIT'
from pathlib import Path
import re
from verify import THEOREMS, parse_axioms, run
assert len(THEOREMS) == 48
reports = parse_axioms(run(["lake", "env", "lean", "AuditAdditionalSources.lean"], Path.cwd()))
print(f"Validated {len(reports)} additional source/result reports: standard axioms only.")
headlines = {
    "AuditUniformSpence.lean": {"uniform_spence", "design_spence"},
    "AuditManuscriptOrders.lean": {"all_finite_orders", "mainFamilies_exist", "saved_cannot_give_skew",
                                 "saved_rank_exact", "saved_isHadamard", "paleySeed_rank", "full_trace_gram",
                                 "saved_field_entry"},
    "AuditMultiplicativeOrders.lean": {"fixed_seed_ford", "firstFamily_asymptotic", "twoSource_asymptotic",
                                      "sourceClosure_density_zero", "fixedProducts_count", "manuscriptClosure_density_zero",
                                      "structured_spence_design"},
    "AuditMultiplicativeSeeds.lean": {"two_design_shifted_prime_orders", "fixed_design_list_orders", "G_631",
                                     "combined_design_counts", "two_source_design_orders", "structured_design_631",
                                     "inequivalent_doublings"},
    "AuditDensityNegacyclic.lean": {"G_t_of_pair", "G_t", "paley_four_blocks", "G_t_from_paley"},
    "AuditShortIntervals.lean": {"dyadic_multiples_of_prescribed_order", "hadamard_orders_in_short_intervals",
                                 "hadamard_orders_in_fixed_ratio_intervals", "iterated_log_gap",
                                 "all_larger_symmetric_exponents", "symmetric_from_word_pairs",
                                 "inequivalent_matrices_in_short_intervals"},
    "AuditTensorSections.lean": {"binary_field_section_count", "section_gram_charpoly", "singular_of_non_binary_order",
                                  "schur_mask_sq", "sign_mask_gain", "cyclic_perturbation", "cyclic_gain",
                                  "switched_classes_log_lower", "uniform_row_sections", "quarter_sections",
                                  "nearGain_of_conditioned", "conditioned_quarter_sections"},
}
for audit, required in headlines.items():
    names = re.findall(r"^#print axioms (ButsonTowers\.[\w.]+)$",
                       Path(audit).read_text(), re.MULTILINE)
    missing = required - {name.rsplit(".", 1)[-1] for name in names}
    if missing or len(names) != len(set(names)):
        raise ValueError(f"Missing headline or duplicate declaration in {audit}: {sorted(missing)}")
    reports = parse_axioms(run(["lake", "env", "lean", audit], Path.cwd()), names)
    print(f"Validated {len(reports)} statements in {audit}.")
PY_ADDITIONAL_AUDIT
