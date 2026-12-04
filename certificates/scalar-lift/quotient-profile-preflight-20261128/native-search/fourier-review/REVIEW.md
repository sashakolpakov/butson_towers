# Independent review of targeted C6 Fourier keys

Scope: QR-orbit rows on C6 x (F_p,+) x (F_r,+), where p and r are odd
prime powers. This reviews necessary spectral filters and exact matching
keys. It asserts no binary core, flat border, Hadamard matrix, or new order.

## The source and targets

The four original rows have total periodic correlation4(6pr) at zero,
-20 at nonzero shifts in N=F_p x F_r, and4 outside N. Therefore their
combined Fourier energy is H=24pr+20 at every character nontrivial on N,
and also at the trivial character. At characters trivial on N but
nontrivial on C6, the combined energy is20. An admitted coarse profile
already supplies all four of those N-trivial equations.

The factor actions are multiplication by the nonzero squares in finite
fields, so their three orbits have sizes1,(p-1)/2,(p-1)/2 and similarly
for r. F9 and F27 here mean additive finite fields, not cyclic Z9 or Z27.
The latter have extra character-conductor classes and cannot use this
three-class Gauss calculation unchanged.

Let epsilon_p=(-1)^((p-1)/2), and similarly epsilon_r. A nontrivial
additive character has doubled class periods (2,0),(-1,+1),(-1,-1) in
the basis(1,u), with u^2=epsilon_p p; trivial-character periods are
(2,0),(p-1,0),(p-1,0). Products of the doubled periods give a uniform
4 times the N-transform, including cases with one or both factors trivial.

## Reflected C6 rows

For pointwise Q-reflection f(q,n)=f(-q,n), the four C6 frequency rows of
coefficients on q-orbits0,1,2,3 are exactly

    [1,2,2,1], [1,1,-1,-1], [1,-1,-1,1], [1,-2,2,-1].

Write4hat(f)=A+Bv+Cu+Duv. The general norm coefficients in basis
(1,v,u,uv) are

    E=A^2+r B^2+p C^2+pr D^2,
    F_v=(1+epsilon_r)(AB+pCD),
    F_u=(1+epsilon_p)(AC+rBD),
    F_uv=(1+epsilon_p epsilon_r)AD+(epsilon_p+epsilon_r)BC.

Thus mixed imaginary-first/real-second has only E,F_v, with
F_v=2AB+2pCD. Both imaginary has E,F_uv, with F_uv=2AD-2BC.
The mirror mixed case instead uses F_u. Both real retains all four.

For E+F sqrt(d), the bound at both radical signs is exactly
T-E>=0 and (T-E)^2>=dF^2. With uniform4hat scaling T=16H, except
the N-trivial/nonzero-Q case, which uses16*20=320. The native reflected
tool uses that uniform scaling correctly, even for pure N-factor cases.

Omitting the already checked N-trivial keys leaves16 coefficients in the
both-imaginary case,20 in the mixed case, and32 in the both-real case.
The reviewed reflected native implementation supports imaginary-first
mixed and both-imaginary charts and packs those16/20 coefficients correctly.

## Full C6 rows and the eight-basis ring

Let w^2=-3 and zeta6=(1+w)/2. The six coefficient pairs for2zeta6^q are

    (2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1).

Multiplying each4hat_N(f_q) by this doubled phase and summing over six
positions gives8hat(f). Its norm therefore has target64H; the exceptional
N-trivial/nonzero-Q bound is64*20=1280.

Conjugation changes u by epsilon_p, v by epsilon_r and w by-1. In the
eight monomial basis, discard only the coefficients odd under this star;
they vanish identically in the norm. Match the constant coefficient to
64H and every other retained coefficient to zero.

These formal coefficients remain legitimate even when a Gauss root is
rational (F9), proportional to w (F3,F27), or dependent on the other Gauss
root. At a fixed primitive C6 frequency, the independent signs of the two
nontrivial N-character classes still vary freely. For every choice u^i v^j
there is exactly one w parity that makes a monomial star-real. Its value is
a nonzero constant times the Walsh character s_p^i s_r^j. Hence the four
retained monomials are independent functions of the actual character
labels. They must not be collapsed using a field relation at one selected
character. Pure N-factor cases have the analogous two-label statement.

The constant norm coefficient E is the average over those character labels.
Consequently E<=T is a safe necessary PSD gate. Each other real coefficient
F at monomial m separately obeys (T-E)^2>=m^2 F^2: condition on that Walsh
character and average the others. These individual inequalities are necessary;
with two active N factors they need not jointly be sufficient. The native
full-Q tool uses them as necessary filters, and its final exact coefficient
match imposes the full norm identity.

Frequencies0..3 cover4 and5 by real-row conjugation together with the
retained N-character sign labels. The full-Q native packing has26 coefficients
for mixed charts,24 for both-imaginary charts, and32 for both-real charts.

If exactly one row has free Q coordinates while the other three satisfy
pointwise Q-reflection holding n fixed, all w-containing norm coefficients
of the free row must vanish: the other rows have no w coefficients and
cannot cancel them. This extra single-free-row gate is valid for the stated
R/F modes. Merely assuming simultaneous inversion(q,n)->(-q,-n) would not
justify that gate.

## Implementation checks and independent diagnostics

The reflected native source uses the doubled zero/trivial periods and hence
uniform4hat scaling correctly. Its norm formulas, pure-factor packing,
per-pair necessary PSD gates, linear hash with retained collision chains,
and exact coordinate equality checks were reviewed.

The full-Q native source constructs the eight coefficients with basis-bit
order(u,v,w), whereas the independent checker uses(w,v,u); the comparison
explicitly translates this indexing. Its norm's diagonal terms use positive
absolute radicands; cross terms use the appropriate conjugation sign and
signed shared-root square. This matches direct multiplication by the star.

The exact independent diagnostics construct actual finite fields, build
literal full group rows, and compute every periodic correlation in integer
arithmetic. For reflected rows they verify160 Fourier identities across
10 rows/10,092 literal shifts, plus5,000 symbolic norm cases. For unreflected
rows they verify288 Fourier identities across12 rows/10,272 literal shifts,
plus6,000 symbolic eight-basis norm cases. They cover7/17,11/19,11/9,27/11,
9/13, and additionally3/5 in the full-Q check.

The full-Q identity checked is exactly

    Norm(8hat(f)) = 8*(8hat(PAF(f))) = 64hat(PAF(f)).

An include-based C++ harness uses the actual native Model::F and Model::norm.
All eight transform and norm coefficients agree in all288 cases with the
independent literal finite-field computation. See native-full-comparison.json
for the exact compiled source hash. These are row-level diagnostics, not a
Hadamard source witness.

Matching witnesses are written in join-pool permutation order. Independent
literal replay must undo the recorded permutation. A successful key match
still requires literal finite-field correlation replay and a verified flat
border before any matrix/order claim.
