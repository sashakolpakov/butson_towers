# Exchanging an orthogonal sign row at constant Gram energy

Fix \(j\) perpendicular sign rows \(P\) of length \(n\), with \(4\mid n\).
Normalize the first row and column to be positive. Suppose \(v,w\) are
two sign words perpendicular to \(P\), both with first entry positive.
For \(j\le n/2-3\sqrt n\) one can exchange \(v\) for \(w\) along a
continuous path of fractional squares keeping \(P\), the first column,
both design margins and every singular value fixed. The endpoints are
the canonical matrices for the two enlarged prefixes. The words may
occupy the same physical row or two specified unused labels.

After installing a row with an unwanted continuation, one can release
it and install another eligible row while keeping the energy gained
in the last step. This exchange assumes that the alternative word is
available. The released row becomes fractional while its contribution
to the singular spectrum persists.

## The two directions of the exchange

Write \(h=n-j\), and form the [canonical matrix for the original
prefix](prefix_gram_diffusion.md#the-center-for-a-given-prefix) by
putting the same row \(g^{\mathsf T}\) on all \(h\) unused labels, where
\[
                g=(nI-P^{\mathsf T}P)e_1/h.
\]
We prove the exchange under the more general sufficient condition
\[
       h\ge6,\qquad
       \delta:=1-\max_{k>1}|g_k|\ \ge\ 6\sqrt n/h.                 \tag{1}
\]
For \(k>1\), the sum of the \(j\) signs in column \(k\) of \(P\) gives
\(|g_k|\le j/h\). Thus \(n-2j\ge6\sqrt n\) implies (1).

Let \(X_j\) be the canonical matrix. For \(z\in\ker P\) one has
\(g^{\mathsf T}z=nz_1/h\), since \(Pz=0\). Also
\(g_1=1\), \(Pg=0\), and \(\|g\|^2=n/h\). It follows that
\(b_v=v-g\) and \(b_w=w-g\) lie in
\(K=\ker P\cap g^\perp\), with common length
\(L=\sqrt{n(1-1/h)}\). Every vector in \(K\) has first coordinate
and coordinate sum zero.

On the unused labels let \(\alpha_i\) have entry one at label \(i\)
and \(-1/(h-1)\) elsewhere. Its sum is zero and its length is
\(R=\sqrt{h/(h-1)}\). Extend such label vectors by zeros on the
prescribed rows. The matrix \(X_j+\alpha_i b_v^{\mathsf T}\) puts \(v\)
at \(i\) and \((hg-v)/(h-1)\) at the other unused labels, as required
for the new canonical matrix.

We shall use only matrices
\[
                    X=X_j+a b^{\mathsf T},\qquad
       \mathbf 1^{\mathsf T}a=0,\quad \|a\|=R,\quad b\in K,\quad \|b\|=L ,
\]
with \(a\) supported on unused labels. All have the specified margins
and first column. Since \(X_j^{\mathsf T}a=0\) and \(X_jb=0\), the
new rank-one action is perpendicular to every old action on both axes.
Its singular value is \(RL=\sqrt n\). The old row Gram is
\(nI_j\oplus(n/h)J_h\), so \(X\) has exactly \(j+2\) singular values
equal to \(\sqrt n\) and all others zero. The squared Gram energy on
either axis is \(n^2(h-2)\) throughout.

## Keeping the entries inside the cube

Let \(i,k\) be the initial and final unused labels. Choose \(\beta\)
zero at both, and on the remaining labels use equally many positive
and negative entries of a common magnitude, leaving at most one zero
there. Scale to \(\|\beta\|=R\). For \(h\ge6\) this gives
\(\|\beta\|_\infty\le2/\sqrt h\). Its sum is zero, so
\(\beta\perp\alpha_i,\alpha_k\).

First hold \(b=b_v\) and rotate the label vector from \(\alpha_i\)
to \(\beta\) along
\[
                   a(t)=\cos t\,\alpha_i+\sin t\,\beta,
                         \qquad 0\le t\le\pi/2 .
\]
Its \(i\)th entry is \(\cos t\). Every other entry is at most
\(2/\sqrt h\) and at least \(-1/(h-1)-2/\sqrt h\ge-3/\sqrt h\).
For a nonnegative coefficient \(a_s\), the free row
\(g+a_s(v-g)\) is a convex combination of \(g\) and \(v\).
A negative coefficient moves a noninitial entry by at most
\(6/\sqrt h\), which fits in the slack (1). The same argument works
in reverse from \(\beta\) to \(\alpha_k\) with \(w\).

Between these rotations hold \(a=\beta\). There is a vector \(u\) of
length \(L\) in \(K\cap b_v^\perp\cap b_w^\perp\) with
\(\|u\|_\infty\le L/\sqrt{h-3}\). Indeed, that space has dimension
\(d\ge h-3\). At a vertex of its section by the unit cube
\([-1,1]^n\), at least \(d\) coordinates have absolute value one.
Otherwise a nonzero direction in the space could keep all those
coordinates fixed and move slightly in either direction. Rescaling
the vertex gives the bound. One can find such a point by moving in
successive free directions until a new coordinate reaches a bound.

Rotate \(b_v\) to \(u\), then \(u\) to \(b_w\), using the same
cosine and sine parameterization for each orthogonal pair.
During either arc the length stays \(L\) and
\[
     \|b(t)\|_\infty\le \sqrt{4+n/(h-3)},\qquad
     \|\beta\|_\infty\,\|b(t)\|_\infty
        \le 2\sqrt{6}\,\sqrt n/h .
\]
The first inequality uses \(\|v-g\|_\infty,\|w-g\|_\infty\le2\).
The second uses \(h-3\ge h/2\) and \(n\ge h\). Condition (1) keeps
every noninitial entry inside the cube, while the first column is fixed.
Concatenating the four arcs proves the claim.

## A diffusion along the exchange

On each arc the angle can instead be the absolute value of a standard
Brownian motion started at zero and stopped on first reaching
\(\pi/2\) in absolute value. Use fresh motions on successive arcs.
Each stop is finite almost surely. This reflected angular diffusion,
with the arc recorded as part of its state, inherits the margins and
the exact spectrum at every time. It has drift in the physical entries.

If the replacement word is to be chosen uniformly, first draw it
conditional on \(P\) using the [exact row sampler](../code/prefix_row_profiles.py)
and then follow its arcs. The terminal law on words is exactly the
sampler's law. Its running time can grow rapidly with \(j\).
