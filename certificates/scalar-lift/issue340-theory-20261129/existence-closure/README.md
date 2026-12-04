# Existence coverage through classical Hadamard products

This is a conditional proof-carrying order calculation, not a search for matrices. Its generic arithmetic checker assumes each input H(4a_i) has independently been established; it does not verify input existence from the order's divisibility by four. Given those hypotheses, the cited classical product theorems and the recorded tree prove the output existence statement. The uniform specializations below supply the input hypotheses from our separately retained all-parameter source theorem and attach that provenance to their reports. This calculation adds no order, family or Lean count to the manuscript.

## The all-parameter corollary

The existing T631/Spence theorem supplies

    H(1262(q+1)q^r), q=1 mod4 a prime power, r>=0.

Choose s such sources independently, with parameters q_i,r_i, and put

    a_i=631(q_i+1)q_i^r_i/2.

The classical product rules used here are:

- two inputs H(4a),H(4b) give H(8ab);
- four inputs H(4a_i) give H(16 product(a_i));
- twelve inputs H(4a_i) give H(512 product(a_i)).

These rules have no symmetry, coprimality, distinctness or oddness requirement on the positive integers a_i. Their primary references and page numbers are pinned in `source-provenance.json`.

Let c(1)=0 and, omitting terms with invalid indices, define

    c(s)=min(1+c(s-1), 2+c(s-3), 7+c(s-11)).

Then real Hadamard matrices exist at every order

    2^(2+c(s)) product(a_i)
      =2^(2+c(s)-s) 631^s product((q_i+1)q_i^r_i).

The expression is always an integer: every q_i+1 is even. Additional powers of two are available by ordinary Sylvester tensoring. In particular:

    s=4:  H(631^4 product_{i=1}^4((q_i+1)q_i^r_i));
    s=12: H((631^12/8) product_{i=1}^12((q_i+1)q_i^r_i)).

This is broader multivariate existence coverage from the existing source theorem. The product theorems are classical, and these corollaries are not counted as additional new families. No particular output order is labelled new without its own literature comparison.

## Why the recurrence is exact within this grammar

A product tree with u_2 binary nodes, u_4 four-input nodes and u_12 twelve-input nodes has

    s-1=u_2+3u_4+11u_12.

Each binary node adds one to the normalized power c; the other nodes add two and seven. Thus

    c=u_2+2u_4+7u_12.

Conversely, every nonnegative triple satisfying the leaf-count equation is realized by a caterpillar tree: start from one leaf and repeatedly replace a leaf by the required number of children. Therefore minimizing the integer count expression gives the least exponent among these product trees. It is not an optimum over all Hadamard constructions, products, or richer structured intermediates.

The code compares three independent descriptions through 64 inputs: a full min-plus partition algorithm over tree arities, the displayed recurrence, and direct enumeration of nonnegative node counts. Every emitted tree is independently evaluated on integer parameters, with input Hadamard existence declared as a separate hypothesis rather than checked by that evaluation. Tamper controls reject duplicate leaves, invalid indices, changed arities/rule labels, changed target orders and malformed input orders. Uniform-family specializations use the prior proof in `docs/EXTENDED_SPENCE_FAMILIES.md` and `docs/SPENCE_SCALAR_FAMILIES.md`; they do not replay matrix entries or add Lean claims.

## Bounded relevance

These rules do not change the existing positive-gate conclusions through 100000. For a four-input output 16abcd in this range, sort a<=b<=c<=d. Then ab<=79. The already known H(4ab), together with H(4c),H(4d), gives the same output by two binary products. For a twelve-input output 512m in this range, m<=195, and the already known H(4m) tensor H128 gives the same output. Strong induction applies to nested trees.

`bounded_gate_audit.py` checks the required known prefix in the dated source capture, all sorted four-factor tuples in range, and all 195 twelve-product multipliers. Its conclusion concerns these sufficient gates. It neither assesses global order novelty nor proves nonexistence outside the baseline.

## Quaternionic bridge and its limit

The circulant QT-to-amicable argument extends to any finite abelian group. At a complex character, write the four component values as z_i=x_i+iy_i and set w_ij=x_i y_j-y_i x_j. The three quaternion norm equations give

    w_01=-w_23, w_02=w_13, w_03=-w_12.

The elementary Plücker identity

    w_01 w_23-w_02 w_13+w_03 w_12=0

then gives minus a sum of three squares. All w_ij vanish, so the four real group-developed blocks are pairwise amicable. After a common quaternion rotation takes Q+ to the half-sign cube, every Q+-perfect array on a finite abelian group G supplies four sign blocks with summed Gram 4|G| I. Substitution into the disjoint T631 design gives H(2524|G|). The weighted algebra-valued source has order2524 and Gram scale2524|G|; regular restriction in the inverse-group basis has trace metric I_|G| and a sign endpoint of the same order and Gram scale. Symmetry of the four source blocks is unnecessary.

This is a conditional source-lifting statement. It does not supply Q+-perfect arrays at all group orders. In particular, QT inputs at lengths5 and7 exist but a QT input at35 does not; C5 x C7 is cyclic of order35. Hence even an arbitrary global rule cannot always preserve that output source class on the direct-product group. A general Hadamard product must permit a broader output class, an inflated order, or restricted input pairs.

Also, q=(1+i+j+k)/2 satisfies q^2=q-1. Any additive scalar-linear map sending all of1,q,q^2 to dense sign blocks would send their three-term relation to an impossible odd sum of signs, entry by entry modulo2. Increasing the block dimension alone does not remove that palette obstruction. These observations restrict particular source models and maps; they do not obstruct arbitrary real Hadamard matrices.

## Replay

Only Python's standard library is needed:

```sh
python3 existence_product_closure.py --limit 64 --output /tmp/product-closure.json
python3 bounded_gate_audit.py --repo /path/to/butson_towers --output /tmp/bounded-product-gates.json
```

The checked outputs are retained beside the scripts. Internal mathematical and executable checks are separate from primary-source attribution and from proof-assistant verification.
