# How many grouped signs can a completion keep?

Consider the [grouped physical square](scalar_group_deficit.md) at order
\(n=\ell G+M\), with \(d=G-M>0\) and \(w=M+\ell d\). Prescribe the
maximal grouped rows using a Hadamard matrix of order \(M\) as the
tail. Thus \(M\) physical row groups each have a designated sign word,
and those words form the rows of a matrix \(H\) with
\(H^{\mathsf T}H=MI_M\). On the column side choose any \(M\) original
physical groups. A kept column agrees with the physical square on
all its physical row labels. Row and column group choices may differ.

Suppose at most \(a<\ell\) individual rows are released in each
designated row group. In designated column group \(j\), release
\(f_j\) individual columns, where \(0\le f_j\le\ell\). All columns
of the other \(d\) groups are available for changes. If a single row
in any of the other \(d\) physical row groups can be filled with signs
perpendicular to the kept rows, then
\[
 M\ \le\ 2\sqrt{w\left(d+\sum_{j=1}^M f_j^2/\ell^2\right)}
 +2\sqrt{\frac{an}{\ell(\ell-a)}
                 \left(\ell d+\sum_{j=1}^M f_j\right)} .       \tag{1}
\]
In particular this is necessary for an ordinary Hadamard completion.
When both axes start with maximal frames, the transposed bound also
holds.

## Averaging the equations in the rows that survive

Let \(X\) be the original physical square, \(P=I_G\otimes{\bf1}_\ell\)
and \(Q=PP^{\mathsf T}/\ell\). Its action on group constants satisfies
\(P^{\mathsf T}X=BP^{\mathsf T}\) and
\(BB^{\mathsf T}=wI_G\). Its row Gram is \(nI-MPP^{\mathsf T}\), so
\(\|(I-Q)X\|_{\rm op}=\sqrt n\) for \(\ell>1\).

Fix the physical row to be filled. Write its entries as its original
row from \(X\) plus a change vector \(v^{\mathsf T}\), followed by a
sign tail \(z^{\mathsf T}\) of length \(M\). Each component of \(v\)
is zero or \(\pm2\). In designated column group \(j\), at most \(f_j\)
components can change. Therefore for \(\bar v=P^{\mathsf T}v/\ell\),
\[
 \|\bar v\|_2^2\le4\left(d+\sum_j f_j^2/\ell^2\right),
 \qquad \|v\|_2^2\le4\left(\ell d+\sum_j f_j\right).
\]
Originally the physical row was orthogonal to every row of each
designated group, since it belongs to a different group. Thus in
group \(i\) every kept row that is perpendicular to the filled row
has the same entry of \(Xv\), namely \(-(Hz)_i\).

The full-group averages of \(Xv\) are \(B\bar v\), of norm at most
\(\sqrt w\,\|\bar v\|_2\). Compare them with the averages over the
kept rows. In a group with \(m\) released labels the difference of
the two averaging vectors has squared norm
\[
 (\ell-m)\left(\frac1{\ell-m}-\frac1\ell\right)^2
      +\frac{m}{\ell^2}
 =\frac{m}{\ell(\ell-m)} .
\]
These difference vectors have disjoint supports and annihilate group
constants. The vector of all the differences in the designated
groups consequently has norm at most
\(\sqrt{a/[\ell(\ell-a)]}\,\|(I-Q)Xv\|_2\).
The kept averages form \(-Hz\), whose norm is exactly \(M\).
The triangle inequality and the two bounds on \(v\) prove (1).

## Consequences at large orders

Use the [pointwise parameter choice](scalar_group_row_iteration.md),
available at every sufficiently large multiple of four. There
\(\ell\to\infty\), \(\delta=\ell d/M\to0\), \(\ell\delta\to0\),
\(w/M\to1\) and \(n/(\ell M)\to1\). The statements below concern the
prescribed maximal frame whenever its smaller Hadamard input exists.

* If every designated row is kept, (1) requires
  \(d+\sum_j f_j^2/\ell^2\ge M^2/(4w)\). The total number
  \(\ell d+\sum_j f_j\) of physical column labels open to changes is
  therefore at least \(\ell M^2/(4w)=(1/4-o(1))n\), since
  \(f_j^2/\ell^2\le f_j/\ell\).
* Suppose both axes release at most \(s\) labels in each designated
  group. Substituting \(a=s,\ f_j\le s\) in (1), then dividing by \(M\),
  requires
  \[
   1\le2\sqrt{(w/M)(d/M+(s/\ell)^2)}
      +2\sqrt{\frac{s}{\ell-s}\,
                     \frac{n}{\ell M}\,(\delta+s)} .
  \]
  If \(s=O(\sqrt\ell)\), the first term tends to zero and the second
  is \(2s/\sqrt\ell+o(1)\). Thus completion requires
  \(s\ge(1/2-o(1))\sqrt\ell\). The same necessary bound is automatic
  if \(s/\sqrt\ell\to\infty\). It concerns the largest number of
  released labels in a group. It does not say every group must
  release that many.
* If all original designated columns are kept, every sign filling
  has the following failure on each formerly omitted physical row.
  One entire designated row group has no perpendicular row among
  its original prescriptions that were kept, even if only one
  row per designated group was prescribed. Otherwise select one
  perpendicular row in each group and apply (1) with
  \(a=\ell-1\) and \(f_j=0\). Its right-hand side divided by \(M\)
  is \(O(\sqrt{d/M}+\sqrt{\ell\delta})=o(1)\).
  With all designated rows kept, this forces at least \(\ell^2d\)
  distinct nonorthogonal row pairs, each joining a formerly omitted
  row to a designated row. If the column tails are also maximal,
  the same count holds for columns.

For a sampler confined to any of the impossible prescriptions above,
every full sign square fails to be Hadamard. The
[mixed-pair inequality](gram_pair_threshold.md#a-one-pair-target-for-a-distribution-on-full-sign-matrices)
therefore places its row-or-column failure probability at or above
\(1/(n-1)\). This implication uses the universal inequality.
The explicit \(\ell^2d\) cross-pairs per axis alone have order
\(\delta n\) in this regime. The argument places no restriction
on a sampler that changes the prescribed signs more broadly.
