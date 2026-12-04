# Completing the product of two quadratic characters

Let \(q,r\) be odd prime powers and let \(G\) be the additive group
\(\mathbb F_q\times\mathbb F_r\), of order \(v=qr\). Suppose a sign
function \(f\) on \(G\) agrees, up to an overall sign, with
\(\chi_q(x)\chi_r(y)\) whenever \(xy\ne0\). Here \(xy\ne0\) means
that both coordinates are nonzero. The values on the two axes may
be chosen independently at every point.

**Theorem.** A choice giving autocorrelation \(-1\) at every
nonzero shift exists precisely when \(|q-r|=2\). If \(r=q+2\)
and the sign on the interior is fixed, there are exactly two
choices. The entries on \(\mathbb F_q^\times\times\{0\}\) and at
the origin have a common sign, and the entries on
\(\{0\}\times\mathbb F_r^\times\) have the opposite sign.
When \(q=r+2\), exchange the coordinates.

The construction for twin prime powers is due to Stanton and Sprott.
The necessity argument below allows arbitrary signs on the axes.
In particular, \(q=r\) never works. Indeed every autocorrelation
of a binary periodic sequence on \(G\) is \(v\bmod4\), since a
translate changes as many positive entries to negative ones as it
changes negative entries to positive ones. The target \(-1\) thus
requires \(v\equiv3\pmod4\).
[Stanton and Sprott, *A Family of Difference Sets*](https://doi.org/10.4153/CJM-1958-008-5)

## How much Fourier energy the axes contribute

Extend each quadratic character by zero at the origin, and put
\(h=\chi_q\otimes\chi_r\). After a global sign change write \(f=h+g\),
so \(g\) is zero wherever both coordinates are nonzero and has sign
entries everywhere else. Use the unnormalized additive Fourier transform.
Let \(S\) consist of the characters nontrivial in both coordinates,
and let \(P\) be the orthogonal projection onto their span. The Fourier
transform of \(h\) is supported on \(S\) and has absolute value
\(\sqrt{qr}\) there by the quadratic Gauss sum identity. Since \(h\)
and \(g\) have disjoint supports, Parseval gives
\[
 \frac1{|S|}\sum_{\gamma\in S}|\widehat f(\gamma)|^2
     =v+\frac{v}{|S|}\lVert Pg\rVert_2^2,\qquad
 |S|=(q-1)(r-1).
\]

Define \(D_q u(x)=u(x)-u(0)\) for \(x\ne0\), and likewise define
\(D_r\). The matrix \(D_qD_q^{\mathsf T}=I+J\) has top eigenvalue
\(q\), with the constants as its one-dimensional top eigenspace.
Set \(D=D_q\otimes D_r\). It kills all frequencies outside \(S\),
and \(DD^{\mathsf T}\) has top eigenvalue \(qr\), again with only
the constants as top eigenvectors. At each \(x,y\ne0\),
\[
              Dg(x,y)=-g(x,0)-g(0,y)+g(0,0)
\]
is an odd integer. Thus
\[
             |S|\le\|Dg\|_2^2=\|DPg\|_2^2\le v\|Pg\|_2^2.
\]
The mean Fourier energy on \(S\) is at least \(v+1\).

For autocorrelation \(-1\) at every nonzero shift, Fourier transforming
the correlation function gives \(|\widehat f(\gamma)|^2=v+1\) at
every nontrivial character. Both inequalities above must then be
equalities. Equality in the operator norm puts \(Dg\) in the top
eigenspace of \(DD^{\mathsf T}\), so \(Dg\) is a constant \(e=\pm1\).
Varying \(x\) or \(y\) shows that the nonzero parts of the axes have
constant signs \(A=g(x,0)\) and \(B=g(0,y)\), respectively.
With \(C=g(0,0)\) we have \(e=C-A-B\).

At a character trivial on \(\mathbb F_q\) and nontrivial on
\(\mathbb F_r\), the transform of \(f\) is \(Aq+e\). Hence
\[
             qr+1=(Aq+e)^2=q^2+2Aeq+1.
\]
This forces \(r=q+2Ae\). If \(r=q+2\), then \(e=A\), so the sign
equation \(C=2A+B\) gives \(B=-A\) and \(C=A\).

## The exact construction

Take \(r=q+2\) and \(A=C=1,\ B=-1\). The trivial Fourier coefficient
is \(q-r+1=-1\). At a character nontrivial in just one coordinate the
coefficient is \(q+1\) or \(1-r\), both of whose squares are \(v+1\).
At a character in \(S\) it is one plus a product of two quadratic
Gauss sums. This product has absolute value \(\sqrt v\) and is purely
imaginary: conjugating a quadratic Gauss sum multiplies it by
\(\chi(-1)\), and \(q,r\) are opposite modulo four. Thus its sum with
one has squared modulus \(v+1\). Reversing all three axis signs gives
the other solution by the same calculation. Fourier inversion now
gives the required autocorrelations.

Use the choice with sum \(-1\). The translates of \(f\) form the rows
of a sign matrix with Gram \((v+1)I-J\). Adjoining an all-positive
border gives an ordinary Hadamard matrix of order \(v+1=(q+1)^2\).
For example, on \(\mathbb F_5\times\mathbb F_7\) there are 24 prescribed
interior signs and 11 free axis signs. Checking all \(2^{11}\) fillings
against all 34 nonzero shifts yields exactly the two above, giving
order 36. On \(\mathbb F_3\times\mathbb F_{13}\), the order 39 has
the requisite residue modulo four, but none of the \(2^{15}\) axis
fillings works. [Explicit difference-set formula, Theorem 5.1](https://arxiv.org/pdf/math/0609586#page=10)

The same inequality tests a four-block Goethals–Seidel proposal.
If each block agrees up to sign with \(h\) off the axes, the mean
of the sum of their four squared Fourier magnitudes on \(S\) is
at least \(4v+4\). An unbordered Goethals–Seidel matrix of order
\(4v\) requires this sum to equal \(4v\) at every character. A
construction at that order therefore has to change some interior signs
or use different blocks.

## Flat expected character power at every odd size

Let \(v>1\) be odd. Write \(v=\prod_{i=1}^k q_i\), taking one prime
power for each distinct prime divisor, and let \(G\) be the product of
the additive groups of the fields \(\mathbb F_{q_i}\). There is an
explicit finite law on functions \(f:G\to\{\pm1\}\) with
\(\sum_x f(x)=-1\) such that
\[
               \mathbb E |\widehat f(\gamma)|^2=v+1
                       \qquad(\gamma\ne1).
\]
Each individual word is invariant under multiplication by nonzero
squares separately in each field coordinate. The construction allows
its autocorrelations to vary between words.

Begin with a random ternary function \(g\) whose only zero is at the
origin, whose sum is zero and whose expected squared Fourier magnitude
is \(v\) at every nontrivial character. On a single field take the
quadratic character \(\chi\), extended by zero. For \(u\ne0\),
\(\sum_x\chi(x)\chi(x+u)=-1\), since \(x\mapsto x/(x+u)\) runs
through all field elements other than \(1\) for \(x\ne-u\).
The energy at zero shift is \(q_i-1\). Fourier transform gives the
required power \(q_i\).

Suppose \(X,Y\) are independent ternary inputs already constructed on
groups of sizes \(a,b\). Write \(1_a,\delta_a\) for the constant one
and the indicator of the origin on the first group, and similarly
for \(b\). Choose one row of the following table. Give every displayed
summand its own independent fair sign before adding. The last three
columns are the expected squared Fourier magnitudes according to which
components of the character are nontrivial.

| Summands | Probability | First only | Second only | Both |
| --- | --- | ---: | ---: | ---: |
| \(X\otimes1_b,\ \delta_a\otimes Y\) | \(p=1/(b+1)\) | \(ab^2\) | \(b\) | \(b\) |
| \(1_a\otimes Y,\ X\otimes\delta_b\) | \(q=1/(a+1)\) | \(a\) | \(ba^2\) | \(a\) |
| \(X\otimes Y,\ \delta_a\otimes Y,\ X\otimes\delta_b\) | \(1-p-q\) | \(a\) | \(b\) | \(ab+a+b\) |

The supports in each row partition the complement of the origin,
and every summand has sum zero. Independent signs kill the cross
terms. Independence of \(X,Y\) gives power \(ab\) for their tensor
product at a character nontrivial in both components. The mixture has
power \(a[1+p(b^2-1)]=ab\) at a character nontrivial only in the first
component, and \(b[1+q(a^2-1)]=ab\) for the second. The power in the
last column is constant across all \((a-1)(b-1)\) remaining characters.
It too must be \(ab\), since Parseval gives total power \(ab(ab-1)\)
and the trivial character contributes zero. This proves the ternary
claim by induction and preserves the coordinatewise square invariance.
To finish, let \(f=\epsilon g-\delta_0\) with an independent fair sign
\(\epsilon\). The sum is \(-1\), and the extra term adds one to the
expected nontrivial power.

There is a rational mixture requiring relatively few words before
taking translates. Put \(\lambda=\#\{i:q_i\equiv3\bmod4\}\) and
\[
                    h=(3^k+3^{k-\lambda})/2.
\]
The square multipliers have three shift orbits in each coordinate,
given by zero, nonzero squares and nonsquares. Real autocorrelation
\(C_f(u)=\sum_x f(x)f(x+u)\) also agrees at \(u\) and \(-u\).
Inversion fixes a square-multiplier orbit precisely when its coordinates
at all \(\lambda\) fields with nonsquare \(-1\) are zero. Thus there
are \(h\) orbits after inversion, including the origin. Every vector
of autocorrelations on these orbits satisfies \(C_f(0)=v\) and
\(\sum_{u\in G}C_f(u)=1\), two independent affine constraints.
Fourier inversion of the expected powers gives \(\mathbb E C_f(u)=-1\)
for \(u\ne0\). By Carathéodory's theorem this average uses at most
\(h-1\) words. The weights may be kept rational, since the original
mixture is rational and affine dependencies among the integral
autocorrelation vectors can be eliminated over \(\mathbb Q\).

Now put \(n=v+1\). Choose a word from this mixture and translate it
uniformly in \(G\). Its mean at each coordinate is \(-1/v\), and its
second moment is \(((v+1)I_v-J_v)/v\). Prepend \(+1\) to get a
balanced sign row of length \(n\). Give these rows total mass \(v/n\)
and the all-ones row mass \(1/n\). The off-diagonal second moments
cancel, and every diagonal entry is one. This gives an isotropic law
with one prescribed direction of weight \(1/n\) and at most
\(1+v(h-1)\) projective directions. A fixed coordinate sign change
sends the all-ones row to any prescribed sign direction.

A single translated word would demand constant power \(v+1\) at
each nontrivial character. When \(3\mid v\), an order-three character
would make \(v+1\) the norm of an Eisenstein integer. Its norm
\(u^2-uw+w^2\) is even only when \(u,w\) are both even, so a positive
norm has an even exponent of two. This excludes the single-word
choice, for example, throughout \(v+1\equiv40\bmod48\).

### Four words for two prime-power factors

Suppose \(v=ab\equiv3\bmod4\) with \(a,b\) odd prime powers. Label
the factors so \(a\equiv3\bmod4\), \(b\equiv1\bmod4\). Write \(X,Y\)
for their quadratic characters and put \(r=1-p-q\), with \(p,q\)
as in the table. The following four ternary words give the balanced
sign words directly on subtracting \(\delta_0\) from each:

| Ternary word | Weight |
| --- | ---: |
| \(X\otimes1_b-\delta_a\otimes Y\) | \(p\) |
| \(1_a\otimes Y+X\otimes\delta_b\) | \(q\) |
| \(X\otimes Y-\delta_a\otimes Y+X\otimes\delta_b\) | \((r-q)/2\) |
| \(-X\otimes Y-\delta_a\otimes Y+X\otimes\delta_b\) | \((r+q)/2\) |

All four weights are positive, since \(a\ge3\), \(b\ge5\) and
\(p+2q<1\). On nontrivial characters the Fourier transforms of \(X,Y\)
are \(i\sqrt a\,\epsilon\) and \(\sqrt b\,\eta\) respectively, with
\(\epsilon,\eta\in\{\pm1\}\). This follows from their squared
magnitudes and from \(X(-x)=-X(x)\), \(Y(-y)=Y(y)\).
For a character nontrivial only on the first factor, all terms
involving \(\epsilon\) disappear on taking squared magnitudes.
For one nontrivial only on the second factor, the four squared
magnitudes have coefficients \(1,-a,1,1\) on \(2\sqrt b\,\eta\).
Their weighted sum is \(p-aq+r=0\). If both factors are nontrivial,
the coefficients on \(2\sqrt b\,\eta\) are \(1,0,1+a,1-a\).
Their weighted sum again is \(p+r-aq=0\). In each case the
remaining constant terms are those in the product table plus one.
Thus the expected nontrivial power is \(ab+1\), without any further
random signs. These four weighted representatives suffice for two
prime-power factors, including cases excluded by the single-word
norm test.
