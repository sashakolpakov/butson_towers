# Independent paired-OD transfer audit

The frozen stage passes this audit. The finite certificates for H26968, H41368 and H42808 establish compact exact constructions, conditional on no unverified algebraic or large-matrix orthogonality assumption. Their novelty remains unassessed. The audit did not allocate their dense inputs or final matrices.

## Complete input Gram and pairing

For each coefficient-template row pair and every cyclic shift, `PairedOD.verify()` sums the actual signed cross-correlations of its substituted circulants. A block-circulant matrix is determined by these coefficients; checking all `d²w` coefficients therefore proves the entire substituted Gram, including all off-diagonal row pairs. This direct check is stronger than relying on the formal OD and WT identities alone. Squareness then gives both `FFᵀ=2kI` and `FᵀF=2kI`.

The lifted pairing uses the same inner circulant row index within an outer row pair, and the same inner column index within an outer column pair. Thus all four substituted entries use the same cyclic offset. Even multiplicity of each literal-equal WT row class cancels the corresponding sign values, while the coefficient block contributes sign product −1. This proves every lifted 2x2 block is Hadamard, rather than checking a sample of lifted blocks.

The three retained inputs were fully replayed: 134800, 206800 and 214000 exact input Gram coefficients respectively. Their WT rows also match the separate retained literal witnesses exactly.

## Noncommutative V identity

Set `D=I_k⊗H2`, `Fprime=−(DFD)ᵀ/2` and `V=[[D,F],[Fprime,D]]`. The upper-right Gram block is `D Fprimeᵀ+FD=−D²FD/2+FD=0`. The diagonal blocks reduce to `2qI` using `D²=2I` and `FFᵀ=FᵀF=2kI`, where `k=q−1`. No commutation of D and F is needed. Every one of the eight possible Hadamard 2x2 sign tiles produces a sign tile after the Fprime operation.

## U, sector and border cancellation

Deleting the zero index from the Paley character matrix gives `Qstar Qstarᵀ=qI−J−χχᵀ`. Grouping its nonzero points by the two character signs turns the last two terms into two diagonal blocks `−2J_n`. Hence, in the implemented strand order, `UUᵀ=2qI−4L`, with `L=I8⊗J_n`. All cyclic character correlations and all half-row sums were replayed for each endpoint.

Write the bulk as `W=U⊗J2+V⊗Pi`, with `J2 Pi=Pi J2=0`. The mixed products vanish without any relation between U and V. Since `J2²=2J2`, `Pi²=2Pi` and `J2+Pi=2I2`, its Gram is `8qI−8(L⊗J2)`. Let E repeat each strand coordinate `2n` times. Then `EEᵀ=L⊗J2`, and the lower border `C=E Zprime` supplies exactly the missing `8EEᵀ`.

The verified half-row sums give `W E=2E Sigma`. With upper-right border `R=Z Eᵀ`, the cross block is therefore `(B Zprimeᵀ+2 Z Sigmaᵀ)Eᵀ=0`, precisely the checked 8x8 identity. Finally `B Bᵀ=8I`, `Z Zᵀ=8I` and `EᵀE=2nI` give the top Gram `8qI`. Thus the whole final Gram follows from verified finite identities.

## Independent entry-formula control

The audit rebuilt F60 directly from coefficient-template Kronecker products and explicit row/column permutations. It then built U, V and the border independently as dense small Kronecker sectors, applied the explicit strand permutation, and compared every resulting H248 entry with `entries()`. All 61504 entries agree, and direct integer multiplication verifies `H248 H248ᵀ=248I`, including the separate border/core cancellation.

The three larger compact certificates were replayed without alteration, including all finite source and transfer checks, witness hashes and recorded entry-sample hashes, in 3.72 seconds. The executable and source hash are recorded in `audit.json`; replay source is `/tmp/audit_paired_od_stage.py`.

`LiteralPaired` intentionally has an external full-Gram precondition. Its transfer verification is conditional as documented. The three audited endpoints use `PairedOD.verify()`, which discharges that precondition fully. This distinction should remain in the public API and documentation.
