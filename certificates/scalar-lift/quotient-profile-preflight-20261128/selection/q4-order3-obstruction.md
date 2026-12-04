# A pure quotient order-three symmetry is impossible for the q4 source model

This is a necessary-condition gate for a specific proposed search symmetry.
No novelty, Lean verification, matrix existence, or unrestricted Hadamard
nonexistence is claimed. The argument was independently rederived by the
coordinating agent.

Let G=V4 x N, where N is finite abelian of size s. Suppose four sign rows
have combined periodic correlation 16s at zero, -12 at nonzero elements of
{0} x N, and4 outside that subgroup. Suppose an order-three automorphism
acts on V4 by cycling its three nonzero points, acts identically on N,
and fixes each row separately.

Write row i as a_i(n) at quotient0 and b_i(n) at the other three quotient
positions. At a shift (h,0) with h nonzero in V4, its combined correlation is

    sum_{i,n} [2 a_i(n)b_i(n)+2]
      =4 * #{(i,n):a_i(n)=b_i(n)}.

It must equal4. Therefore there is exactly one agreement across all four
rows and all N positions. After a row permutation, three rows satisfy
a_i=-b_i everywhere. The fourth satisfies a_4=-b_4 except at one point,
where both signs are epsilon in {-1,1}.

Let A_i=sum_n b_i(n), B=sum_n b_4(n). The four compressed rows on V4 are

    (-A_i,A_i,A_i,A_i), for i=1,2,3;
    (-B+2epsilon,B,B,B).

Their combined compressed correlation at any nonzero V4 shift is
4 epsilon B. Summing the original source correlations on its coset requires
that value to be4s, hence B=epsilon s.

The compressed zero energy is consequently

    4 sum_{i=1}^3 A_i^2 +4s^2-4s+4 =4s+12,

or

    sum_{i=1}^3 A_i^2 = -s^2+2s+2.

For s>=3 the right side is negative. For s=2 it is2, whereas every A_i is
even, so the left side is divisible by4. Thus only s=1 can survive.

The literal regression `q4_order3_regression.py` independently computes
actual correlations on V4 x C_s for s=1,2,3. It uses only the necessary
one-agreement identity to select candidate quartets and tests every shift
of every selected quartet. There are16 solutions with the exceptional row
role fixed at s=1, and none at s=2 or3. The s=1 example is a source control;
this regression constructs no final Hadamard matrix.

This gate does not apply when the automorphism also acts nontrivially on N,
when it permutes the four rows or changes signs, or when the quotient action
is affine rather than the specified pure automorphism. Such coupled actions
need their own derivation. In particular, it cannot be used to reject a
general order-three coordinate action in the T-matrix searches.
