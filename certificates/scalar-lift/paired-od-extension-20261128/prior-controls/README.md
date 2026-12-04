# Explicit classical known-order controls

All three controls passed exact compact construction verification in16.83CPU seconds, within the30-second authorization. These instantiate the older Seberry–Yamada/Miyamoto quaternary-input construction, using the universal quaternion coefficientOD4 and classical Turyn Williamson inputs.

| Order | Paley prime | Turyn prime | WT width |
|---:|---:|---:|---:|
| 54968 | 6871 | 6869 | 3435 |
| 88568 | 11071 | 11069 | 5535 |
| 91928 | 11491 | 11489 | 5745 |

The source rows, coefficientOD4, consecutive pair partitions and exact finite proofs are retained in eachJSON/NPZ. All input cyclic Gram coefficients and every required Paley correlation/half-row sum were checked. Constantpositive2×2 determinant signs in this OD4 construction identify it as the classical quaternary-input case of the more general paired-block transfer. No dense final matrix was allocated.

For each order we also found an explicit differing entry after normalizing both this classical representative and the new OD20 representative to positive first row and column. The exact positions/signs are in`literal_normalized_difference_witness`. This proves only that these particular normalized labelled arrays differ. **No Hadamard monomial inequivalence is claimed.**

These known-order controls supply explicit previous-recipe representatives for54968,88568 and91928. They do not supplyPender's unresolved41368representative and do not justify any comparison atthatorder.

The researchreplay usesNumPy/SymPy and the repositorybackend. It retains its original scratch path for the OD20comparisoninputs; all literal classicalwitnesses needed forstandaloneverificationareinNPZ.
