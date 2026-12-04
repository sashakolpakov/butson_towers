# Alpöge-release prior-claim check

Fresh primary retrieval: 28 November 2026 UTC. This audit found no prior construction claim for real Hadamard orders **26968** or **42808** in the inspected Alpöge–Voinov–Reynolds-Haertle material. It supports the project's qualified label **new to the best of the author's knowledge**, not an absolute priority assertion.

## Sources and scope

- [The original release's announcement page](https://epoch.ai/frontiermath/open-problems/hadamard) describes twelve previously missing orders below 2000.
- [Claude, *Hadamard matrices of orders 668,…,1964*, Hexagon 2611.00637v1](https://hexagonmath.org/2611.00637v1), supervised by Alpöge, Reynolds-Haertle and Voinov, is the current version returned by both unversioned and versioned public work APIs. Its TeX was freshly retrieved and hashed; see `fetch-manifest.json`.
- The paper's main theorem and Appendix A supply 668,716,892,1132,1244,1388,1436,1676,1772,1916,1948,1964, with an additional order-668 representative. Neither target appears in its explicit existence list, defining data, or stated later applications. Searches cover digits and ordinary TeX thousands separators, and the statements were read.

The wider-border theorem is conditional on an actual four-block core with prescribed correlation/spectral data. It does not assert existence at every numerically admissible group order. The applications named in related work are 2148,2636,3356,3964,5788,8476. The theorem alone therefore supplies no prior existence at either target without an additional ingredient.

## Arithmetic consequence check

26968=8·3371 and 42808=8·5351, with 3371 and 5351 prime. The odd parts of the twelve released matrices are 167,179,223,283,311,347,359,419,443,479,487,491. Kronecker, doubling and Agaian products of those witnesses preserve the multiplicative semigroup of odd parts, so cannot yield either target. The paired-transfer inputs required at these two Paley parameters have orders 6740 and 10700; neither is among the released inputs. The paper states that none of its thirteen four-block cores converts to T-matrix inputs by its stated equivalences, so arbitrary Cooper–Wallis reuse cannot be inferred from those cores.

This is a bounded source audit, not a proof that no unlocated prior construction exists. The project's separate sufficient classical-gate audit remains applicable. `audit.json` records exact parameters and the downloaded source hash.
