# Final language audit, 28 November 2026

Three independent editorial passes covered the main text and all appendices. They made 78 targeted prose edits, defined the basis-change matrix before its use and repaired a broken proof sentence. All 1845 existing mathematical fragments, displayed equations, tables, code and the main theorem were preserved. The only added mathematical fragment names the existing matrix B. The reproduction guide and repository citation now use the immutable v4 code tag.

The PDF has 45 pages, with 10 pages before the appendices. A final independent read-through recommended no further changes. The build has no undefined references or overfull boxes.

The first full test run from the exported snapshot exposed one packaging omission: Git had ignored the published T463 source record. That run passed 522 tests and four subtests; its other four results came from the missing record. The corrected export adds its five source/provenance files and passes all six tests in the affected module. Every previously exported file is byte-identical. The two logs preserve both stages rather than presenting the first run as a clean pass. The manuscript checker, inventory, paired construction command, extended Spence command, source decoder and portable Lean payload check also pass from exported/extracted data. The Lean kernel was not rerun for this language audit.

Earlier language, structure and submission records remain unchanged. The v4 submission package is in release/hexagon_2611_01070_v4; its status file records the later remote result.
