# Can the order-4792 construction be halved?

O’Neill, Kirkby and Astra give a Hadamard matrix of order \(4792=2\cdot2396\)
and two certificates built from four sign functions each. We tested two ways
to obtain order 2396 from their construction. One looks for a factor of two
in the matrix. The other seeks two complementary sign functions among
recodings of the four published functions. Both certificates rule out the tested
descents. The existence of a Hadamard matrix of order 2396 remains open.
[Original release and paper](https://github.com/charlieoneill11/maths-releases/tree/df499d7f102b99d02b0d596fc01eeff966f0b902/hadamard-4792)

## A test for a hidden doubling

Regard a sign row as a binary vector, with a negative entry encoded by 1.
Identify a row with its negative, so the row lives in
\(V=\mathbb F_2^{4792}/\langle\mathbf1\rangle\). If \(S\subset V\) is the
set of row classes, call \(c\) a period when \(S+c=S\). Row signs do not
affect \(S\). Column signs translate \(S\), and coordinate permutations
permute its periods. Existence of a nonzero period is therefore invariant
under signed row and column permutations.

In a doubled matrix \(\left(\begin{smallmatrix}A&B\\A&-B\end{smallmatrix}\right)\),
changing the signs in the second column block interchanges the top and
bottom rows in pairs. This gives a nonzero projective row period. Taking
\(A=B\) includes the Kronecker product \(H_2\otimes A\). Transposing the
test also covers doublings performed on the other axis.

Normalize the first row and column to positive signs. Now \(0\in S\), so
every period is already one of the row classes. Starting with the 4791
nonzero candidates, test \(c+s\in S\) for successive rows \(s\). If the
candidate set becomes empty, the check is exhaustive. The replay also
verifies the literal Gram matrix by testing that every two distinct
normalized rows differ in exactly 2396 positions.

For both rebuilt matrices the successive candidate counts are **3, 3, 3, 0**
on each axis, in the published ordering. Each matrix passed all 11,479,236
row-pair checks. The SHA-256 fingerprints below refer to the sign matrices
stored in row-major order as signed eight-bit integers. The published CSV
and the reconstruction from the primary certificate agree on that fingerprint.

| Source | Matrix SHA-256 |
| --- | --- |
| Primary | cf359484344872f980fd0126c281885a0fa70081d8e952543b096334b97c5299 |
| Case 523 | 5196ef79e04d8be7a843c91d4d14227f5288501bed285317f0b7005cfb33f43b |

## Two functions from four

Write \(G=\mathbb Z_7\times\mathbb Z_{19}\times\mathbb F_3^2\), so
\(|G|=1197\). A Legendre pair \(F,H:G\to\{1,-1\}\) has summed periodic
autocorrelation \(-2\) at every nonzero shift. It gives a real Hadamard
matrix of order \(2(|G|+1)=2396\). At every nontrivial character \(\chi\),
the Fourier transform of the required autocorrelation identity is
\[
                |\widehat F(\chi)|^2+|\widehat H(\chi)|^2=2396.
\]
At the trivial character the right side is \(2\), so each function has
sum \(1\) or \(-1\). [Legendre pairs on finite abelian groups](https://doi.org/10.1002/jcd.21745)

Both published certificates are invariant under \(z\mapsto-z\) on
\(\mathbb F_3^2\). Any coordinatewise Boolean rule applied to the four
signs inherits this symmetry. At a character of order three, its three
fiber sums have the form \(a,b,b\). The Fourier coefficient is
\(a+b(\omega+\omega^2)=a-b\). Thus a pair of such recodings would express
\(2396\equiv12\pmod{16}\) as a sum of two integer squares, which is
impossible. The two rules may differ. Translating either output multiplies
its Fourier coefficient by a unit complex number, and any automorphism
of \(G\) preserves the subgroup of characters of order dividing three.

We also tried to break this symmetry before applying the Boolean rule.
For each donor separately, apply an arbitrary affine change of coordinates
on \(\mathbb F_3^2\), keeping its \(\mathbb Z_7\times\mathbb Z_{19}\)
coordinates fixed. The donor distinguishes its center, the nonzero
vectors on two axis lines, and the remaining nonzero vectors. Its image
therefore has nine possible centers and six choices of axis pair. All
six occur because any two distinct lines span the plane. A common affine
change fixes the first donor in its original position. There are \(54^3\)
relative placements of the other three, or 19,820 orbits under the eight
signed coordinate permutations preserving the first placement. For each
representative we enumerate all Boolean rules on four bits up to output
negation, retaining both admissible row sums.

For the four character lines of order three, three fiber sums \(a,b,c\)
give the integer norm \(a^2+b^2+c^2-ab-bc-ca\). Sorting the four norms
allows all relative permutations of these character lines between the
outputs. At orders \(p=7,19\) the projected fiber sums are constant on
the quadratic residues and separately on the nonresidues, by the donor multiplier
\((x,y)\mapsto(2x,4y)\). The periodic autocorrelation \(C\) of the
projection is even. Since \(-1\) is a nonsquare at both primes, all
nonzero shifts have the same \(C(1)\). The norm at any nontrivial
character on this quotient is therefore \(C(0)-C(1)\).
All six norms must have a partner summing to 2396. We allow independent
rules, placements, translations, and group automorphisms of the two
outputs in this comparison.

The primary certificate gave 29,055,816 balanced placement-and-rule
combinations and case 523 gave 31,332,830, counting each rule and its
negative once. After taking the eight-element stabilizer into account,
the respective counts were 3,656,109 and 3,944,441. These count recipes,
so two recipes giving the same function may both contribute. The table
counts unordered pairs of these representatives and allows a representative
to be paired with itself.

| Four donors used for each output | Pairs passing order 3 | Pairs passing orders 3, 7 and 19 |
| --- | ---: | ---: |
| Both from the primary certificate | 41 | 0 |
| Both from case 523 | 195 | 0 |
| One from each certificate | 53 | 0 |

This exhausts the stated recodings in which each output uses the four
functions of a single certificate. Other choices of two functions on
the group, changes to the donors on the 7- or 19-coordinate, and a
general search for half-order submatrices lie outside these tests.

## Replay

Use Python with NumPy. Download the pinned files to a local directory,
then run the replay from the repository root.

~~~sh
base=https://raw.githubusercontent.com/charlieoneill11/maths-releases/df499d7f102b99d02b0d596fc01eeff966f0b902/hadamard-4792/code
data_dir=$(mktemp -d)
for file in H4792.csv.gz certificate.json certificate-case523.json; do
  curl -fsSL "$base/$file" -o "$data_dir/$file"
done
.venv/bin/python -m search.code.order_4792_descent_check \
  --matrix "$data_dir/H4792.csv.gz" \
  --certificate "$data_dir/certificate.json" "$data_dir/certificate-case523.json"
~~~

The replay verifies SHA-256 before reading the numerical data. It
rebuilds each matrix from the bordered array, checks its signs and every
row pair, and tests both axes for periods. It checks all 1196 nonzero
four-donor correlations before enumerating rules. [Replay code](../code/order_4792_descent_check.py)
