# Elliptic-curve conductor moments from quadratic 3-torsion

Write \(E(q)\) for the number of \(\mathbb Q\)-isogeny classes of elliptic curves of conductor \(q\). Let \(\gamma=\log(3)/(2\beta(0))=1.9745\ldots\) with \(\beta(0)\) as in Helfgott–Venkatesh, Theorem 3.8, and [Pierce–Turnage-Butterbaugh–Wood, Theorem 1.12](sources/pierce-turnage-butterbaugh-wood-1902.02008v3.pdf).

## Discriminant conversion and the transferred moments

Theorem 1.12 requires a bound \(\ll_{k,\varepsilon} X^{\Theta_k+\varepsilon}\) for the \(k\)-th moment of quadratic class-group \(3\)-torsion ordered by absolute **field discriminant**, for a fixed real \(k\ge 1/\gamma\) and \(\Theta_k\ge1\). It gives the same exponent in \(Q\) for \(\sum_{q\le Q}E(q)^{\gamma k}\). Its proof in §6.3 actually bounds the larger number of isomorphism classes using the same exponent.

Apply [Pagano's Theorem 1.1 and Corollary 1.2](sources/pagano-quadratic-3-torsion-second-moment-2026-12-03.pdf)
directly to the field-discriminant family at \(k=2\). The two
signs together give \(\Theta_2=1\). For \(k\ge2\),
[Chan–Koymans, Theorem 1.1](https://arxiv.org/pdf/2505.00611)
gives the pointwise bound \(h_3(K)\ll|\operatorname{disc}K|^\kappa\)
where \(\kappa=1597/5000\). Thus
\(\sum h_3(K)^k\le(\max h_3(K))^{k-2}\sum h_3(K)^2\)
on the same family. This gives \(\Theta_k=1+\kappa(k-2)\).
For \(1/\gamma\le k\le2\), \(h_3(K)\ge1\) gives \(\Theta_k=1\).
In particular, for \(Q\ge2\),
\[
 \sum_{q\le Q}E(q)^{2\gamma}\ll_{\varepsilon} Q^{1+\varepsilon},
 \qquad
 \sum_{q\le Q}E(q)^{4\gamma}\ll_{\varepsilon} Q^{4097/2500+\varepsilon}.
\]
The same transfer applied to the
[prime-path radicand moments](ABC_QUADRATIC_THREE_TORSION_FERMAT_TAIL.md#moment-consequences-and-remaining-terms)
gives exponents \(17/14\) and \(23/14\), respectively.
For that route use \(|d|\le|\operatorname{disc}K|\) for the
unique squarefree radicand \(d\). Corollary 1.13 of the transfer
paper gives \(23/18\) and \(11/6\) using Heath-Brown–Pierce.

## AFM5 and the linear conductor moment target

An [AFM5](TWO_PRIME_MIRROR_INTERMEDIATE_FIELDS.md#the-full-prime-level-second-moment)
upper exponent \(\beta\ge1/4\) on either original sign gives
the radicand second moment at \(4\beta+\varepsilon\). Scholz
reflection gives both signs. Theorem 1.12 with \(k=2\) and
\(\Theta_2=4\beta\) yields \(\sum_{q\le Q}E(q)^{2\gamma}
\ll_\varepsilon Q^{4\beta+\varepsilon}\). Pagano's bound
supplies \(\beta=1/4\). Markov's inequality yields
\[
 \#\{q\le Q:E(q)\ge T\}
       \ll_\varepsilon Q^{1+\varepsilon}T^{-2\gamma}
       \qquad (Q\ge2,\ T\ge1).
\]
These moment arguments alone leave the pointwise question open.

## Pointwise bound at a fixed conductor

**Corollary (Pointwise Brumer–Silverman bound).** For each
\(\varepsilon>0\) and all integers \(q\ge1\),
\[
                         E(q)\ll_\varepsilon q^\varepsilon.
\]
Use the [pointwise torsion input](ABC_ROOT_RATIO_MIXED_COVERS.md#the-pointwise-torsion-input)
at degree two and order three, for both signs. Put
\[
 H_3(Y)=\max_{\substack{[K:\mathbb Q]=2\\|\operatorname{disc}K|\le Y}}
                  |\operatorname{Cl}(K)[3]|.
\]
For \(Y\ge3\) the input gives \(H_3(Y)\ll_\eta Y^\eta\) for each
\(\eta>0\), uniformly in the field. The Brumer–Silverman estimate in
[Pierce–Turnage-Butterbaugh–Wood, §6.1, (6.1)](sources/pierce-turnage-butterbaugh-wood-1902.02008v3.pdf#page=15)
now gives
\[
 E(q)\ll_\eta q^\eta H_3(1728q)\ll_\eta q^{2\eta}.
\]
Take \(\eta=\varepsilon/2\). This classical implication uses the
class-group component of project 11 independently of the moment
estimates above. It concerns a single conductor. The more precise
rate for all curves with good reduction outside a prescribed set
of primes is a separate question.

## Internal checks on the prime-path input

In the witness construction the ideal of \(\bar\beta_i\beta_j/p_0^3\) is \((\bar{\mathfrak p}_i\mathfrak p_j)^3\), and \(\alpha_{12}\alpha_{23}=p_2^3\alpha_{13}\) follows from \(\beta_2\bar\beta_2=p_0^3p_2^3\) including when the middle vertex is the anchor. The signed coefficient minors satisfy the Plücker relation. Three products of equal edge colors would share a common scalar \(c^2\), where \(c\) is the common positive cube-free part, and canceling \(c^2\) gives the signed Fermat equation. Counting nonmonochromatic four-subsets then counts adjacent edge pairs with multiplicity at most \(s-3\) in a coset of size \(s\). The split-prime estimate in Heath-Brown–Pierce (2.5)–(2.7) is used at a common \(Z\) in each \((X,H)\) box, with \(Z\gg X^{1/6}\). Summing a moment uses only logarithmically many \(H\)-boxes, or the pointwise bound on the exceptional portion.

For the full-modulus count, the even part of a \(q_i\) requires \(v_2(y_i)\ge3\). In the corresponding norm congruence the left side has valuation two, forcing \(v_2(j)=1\). Dividing by four at 2 yields a unit cube congruence. An even \(r\) instead forces both \(y_i\) odd. Thus no two retained moduli share a 2-part. The cofactor constraints in the rank-two branch come from substituting the congruences into integer minors. They do not require reducing a basis of the plane to a linearly independent pair modulo a composite modulus. After division by the common gcd of the cofactor parameters, scaling the primitive coefficient-plane lattice by the reciprocal box widths gives the covolume in the proof. The primitive modulus triple bound in a line is needed to handle the first minimum separately from the rank-two bound. These checks are internal. Independent review of the lattice count, the witness construction and the complete import chain remains open.

## Explicit high-rank conductor families

[PM2–PM3](PELL_NORM_SECTIONS_MORDELL_RANK.md) give separate
lower counts on the two Pell families. They give exact conductors
for a rank-at-least-three quartic slice and for rank-at-least-two
curves carrying the high-order moving prime and its prescribed
affine Frobenius. The generic ranks and bases are determined
in PM1, PM4 and PM5.
