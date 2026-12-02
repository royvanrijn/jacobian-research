# Marked local solvability of the HG21 intersection

The [HG21 intersection](GENUS_THREE_CUBIC_GLOBAL_INTERSECTION.md) has
nondegenerate independent marked points at each of its three prescribed
places, 5, 13 and 17. This note supplies exact certificates, including the
bad-reduction place 5. It does not supply a global rational marked point.

The useful distinction is between a Jacobian having local three-torsion
and that torsion being realized in the specific normalized
[HG18](GENUS_THREE_CUBIC_MARKED_NORMS.md) charts. The certificates below
establish the latter. At 5 the auxiliary Jacobians are not units; a
quantitative Hensel argument and vertical valuations replace a smooth
modulo-5 lifting argument.

## Statement

Use the polynomials \(F_*,B,H\) and \(M_0\) from HG21:
\[
 F_*=\prod_{i=0}^3((x-i)^2-5^{3(i+1)}),\qquad
 M_0=5^{13}\cdot13\cdot17,
\]
\[
 B(x)=x^8 F_{\rm node}(1+1/x)/F_{\rm node}(1).
\]
The [checker](verify_genus_three_hg21_local_marked.py) includes the exact
rational coefficients of \(B,H\). Put
\[
 R_0=\{a/b\in\mathbb Q:\gcd(b,5\cdot13\cdot17)=1\}.
\]

**Theorem HG22.** The following statements hold.

1. The HG21 marked intersection has a point over each of
   \(\mathbb Q_5,\mathbb Q_{13},\mathbb Q_{17}\), with three independent
   marked order-three classes, nonzero \(c_i\), and all HG18
   coprimality conditions. At 5 one can take \(f=F_*\); at 13 and 17
   one can take \(f=B\). In each case the corresponding HG21
   coefficient parameters \(z_j=(f_j-H_j)/M_0\) are integral at that place.
2. More uniformly, let \(f\in R_0[x]\) be any monic octic satisfying
   \[
   f\equiv F_*\pmod {5^{46}},\qquad
   f\equiv B\pmod {13},\qquad f\equiv B\pmod {17}.          \tag{1}
   \]
   At each of the three places, there are three norm identities
   \[
      g_i^2-f\ell_i^2=c_iq_i^3,\quad
      g_i,\ell_i\text{ monic of degrees }6,2,\quad
      q_i=u_ix^3+x^2+v_ix+w_i,                            \tag{2}
   \]
   with \(c_i u_i\ne0\) and \(\gcd(g_i,\ell_iq_i)=1\), whose marked
   divisor classes form an isotropic basis of
   \[
                  J_f(\mathbb Q_p)[3^\infty]\simeq C_3^3
                  \quad(p=5,13,17).                     \tag{3}
   \]
   The rows recover HG18 Hermite coordinates and solve the actual
   denominator-cleared HG21 equations over each local field.
3. The congruences (1) define a nonempty explicit subfamily of HG21.
   Every such rational \(f\) has a smooth genus-three curve, a
   geometrically simple Jacobian and
   \[
                J_f(\mathbb Q)_{\rm tors}\simeq C_3^r,
                \qquad 0\le r\le3,                      \tag{4}
   \]
   by HG21. The theorem does not determine \(r\).

Thus the original HG21 **existential** local problem at these places is
settled. The stronger modulus \(5^{46}\), replacing \(5^{13}\), is a
sufficient condition for the **uniform** marked statement in assertion 2.
No marked-solvability claim for every member of the larger \(5^{13}\)
neighbourhood is made. Local solvability at other places, a common
rational marked point, a rational parameter curve and nonemptiness of a
chosen HG7 component remain separate questions.

## A quantitative Hensel lemma

Let \(P:\mathbb Z_p^m\to\mathbb Z_p^m\) be a polynomial map with integral
coefficients, \(a\in\mathbb Z_p^m\), and \(J=P'(a)\) invertible over
\(\mathbb Q_p\). Define
\[
 t=\max\{0,-\min_{r,s}v_p((J^{-1})_{rs})\},\qquad
 n=\min_r v_p((J^{-1}P(a))_r).
\]
If \(n\ge t+2\), there is a root \(a^*\) with
\[
                         a^*-a\in p^n\mathbb Z_p^m.       \tag{5}
 \]
It is the unique root in \(a+p^{t+1}\mathbb Z_p^m\).

Here is a proof with the bounds needed below. Put \(k=t+1\) and
\[
              Q(U)=p^{-k}J^{-1}P(a+p^kU).
\]
Its constant term has valuation at least \(n-k\ge1\), its linear part
is \(U\), and every coefficient of degree \(j\ge2\) has valuation at
least \((j-1)k-t\ge1\). Taylor coefficients are integral because both
the polynomial coefficients and \(a\) are integral. The equation for
\(U\) is therefore a strict contraction of \(\mathbb Z_p^m\), with
unique solution in \(p^{n-k}\mathbb Z_p^m\). This proves (5).

For (2), order the twelve auxiliary variables as
\[
 (\ell_0,\ell_1,g_0,\ldots,g_5,w,v,u,c).
 \]
Equate coefficients of degrees zero through eleven in
\(g^2-f\ell^2-cq^3\). The degree-twelve terms cancel. The Jacobian
columns, in the same order, are the coefficient vectors of
\[
 -2f\ell,\ -2xf\ell,\quad
 2g x^j\ (0\le j\le5),\quad
 -3cq^2,\ -3cxq^2,\ -3cx^3q^2,\quad -q^3.               \tag{6}
 \]
All these coefficient maps are integral when \(f\) is integral.

The lemma also gives a uniform perturbation statement. Keep the
inverse of the Jacobian for \(f_0\) at \(a\), and replace \(f_0\) by
\(f\equiv f_0\pmod{p^N}\). The new preconditioned constant has valuation
at least
\[
                            n_f=\min(n,N-t).             \tag{7}
 \]
The change of the preconditioned linear part has coefficients in
\(p^{N-t}\mathbb Z_p\); the higher terms retain the preceding bounds.
Consequently the same contraction applies if
\[
                       n_f\ge t+2,\qquad N-t\ge1.        \tag{8}
 \]
The resulting root differs from \(a\) by \(p^{n_f}\mathbb Z_p^{12}\).

## The exact 5-adic roots

Three twelve-dimensional **integer** centers are retained in
[the certificate](genus_three_hg21_local_marked_certificate.json).
They are residues modulo \(5^{80}\), in the order preceding (6).
Their large entries need not be interpreted as rational norm solutions.
Exact rational evaluation of (6), its inverse and the residual gives:

| Row | \(v_5(\det J)\) | \(t\) | \(n=v_5(J^{-1}P(a))\), minimum | \(n_f\) for \(N=46\) |
|---|---:|---:|---:|---:|
| 1 | 13 | 6 | 29 | 29 |
| 2 | 10 | 6 | 30 | 30 |
| 3 | 52 | 22 | 29 | 24 |

These are exact integer/rational calculations, rather than valuation
estimates extracted from approximate zeros. All rows satisfy (8).
In particular, the determinant-unit criterion would not lift these
centers modulo 5; the inverse-Jacobian bounds do.

For the same centers, the valuations controlling the chart are:

| Row | \(c\) | \(u\) | \(\operatorname{Res}(g,\ell)\) | \(\operatorname{Res}(g,q)\) | \(\operatorname{Res}(\ell,q)\) | \(\operatorname{disc}(q)\) |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 3 | 7 | 2 | 2 |
| 2 | 0 | 0 | 0 | 5 | 0 | 0 |
| 3 | 6 | 0 | 18 | 16 | 8 | 1 |

Every entry is below the corresponding \(n_f\). These invariants are
integral polynomials in the auxiliary coordinates. Their valuations
therefore persist at the actual roots supplied by (5)–(8). This proves
all nonvanishing and coprimality assertions, including cubic \(q_i\).
The HG18 divisor argument now gives rational local classes
\[
 T_i=[D_i-2\infty_+-\infty_-],\qquad
 \operatorname{div}(g_i+\ell_i y)=3D_i-6\infty_+-3\infty_-.
                                                               \tag{9}
 \]

### Independence from vertical valuations

Use the regular semistable model in
[HG20, LC1–LC2](GENUS_THREE_LOCAL_COMPONENT_OBSTRUCTIONS.md).
Name the two original components \(V_+,V_-\), with \(V_+\) given by
\(y=P(x)\), \(P=x(x-1)(x-2)(x-3)\), on the special fibre.
Each edge of length \(n_i=3(i+1)\) resolves into an integral chain.
Let \(E_i\) be the component adjacent to \(V_+\) in that chain.

There is a direct independence test which does not presume a numerical
Jacobian group law at bad reduction. For any rational function \(h\)
in (9), write \(\nu_v(h)\) for its valuation on a regular special-fibre
component. Let \(L\) be the full graph Laplacian and \(d\) the
intersection multidegree of the horizontal closure of
\(D_i-2\infty_+-\infty_-\). Intersecting the principal divisor of \(h\)
with every component gives
\[
                              L\nu(h)=3d.               \tag{10}
 \]
If a combination \(\sum e_iT_i\) were zero, its generic divisor would
be principal. Intersecting that principal divisor similarly gives
\(d=L\eta\) for an integral vector \(\eta\). Hence
\[
                 L\left(\sum e_i\nu(h_i)-3\eta\right)=0.
 \]
The graph is connected, so the vector in parentheses is constant.
For every row \(\nu_{V_+}(h_i)=0\): the coefficient of \(x^6\) in
\(g_i+\ell_iP\) is 2 modulo 5. It follows that
\[
                \sum e_i\nu_{E_j}(h_i)=0\pmod3
                \quad\text{for every }j.                \tag{11}
 \]
Thus a rank-three matrix of these valuations modulo 3 proves
independence in the Jacobian itself.

The exact valuation matrix, with rows \(h_i\) and columns
\(E_0,E_1,E_2,E_3\), is
\[
       W=\begin{pmatrix}4&0&2&0\\0&2&1&0\\2&1&1&2\end{pmatrix}.
                                                               \tag{12}
 \]
Its first three columns have determinant \(-7\equiv2\pmod3\).
This proves independence. Each row sum is zero modulo 3, as required
by the vertex relation; the checker also verifies the corresponding
vectors in the kernel of the 28-vertex graph Laplacian modulo 3.

Here is how (12) is certified, including its precision bound. At node
\(i\), let
\[
 H_i(z)=\prod_{j\ne i}((i+z-j)^2-5^{3(j+1)}).
\]
Choose its square-root series \(S_i(z)\) with residue
\(\prod_{j\ne i}(i-j)\). At the generic point of \(E_i\), use the
Gauss valuation in a unit variable \(U\) and put
\[
 u=5^{n_i-1}U,\quad v=-5/U,\quad z=(v-u)/2,\quad
 x=i+z,\quad y=S_i(z)(u+v)/2.                              \tag{13}
 \]
This is the completed node equation \(uv=-5^{n_i}\) from HG20,
with \(v_5(u)=n_i-1\), \(v_5(v)=1\), on the component adjacent
to \(V_+\). Construct \(S_i(z)\) through degree fifteen modulo
\(5^{16}\) by integral Newton lifting of its constant term and
coefficient recursion. The checker verifies the square-root identity
coefficient by coefficient. Since \(v_5(z)=1\), the omitted error in
\(S_i(z)\) has valuation at least 16, and the error in \(y\) has
valuation at least 17. Substitution of each integer center into
(13) is an exact Laurent polynomial over \(\mathbb Q\).
Its least coefficient valuation is the entry in (12), always at most 4.
The error bounds therefore certify that entry exactly.

The actual norm roots differ from the centers by at least \(5^{24}\),
so the values in (12) persist. They also persist for
\(f\equiv F_*\pmod {5^{46}}\). On the Gauss annulus (13), \(y\)
has valuation 1 and the change in \(f\) has valuation at least 46.
The corresponding square-root branch changes by valuation at least 45.
The completed-node coordinates, whose valuations are at most 11,
remain on the same components. Changes in the auxiliary coefficients
have valuation at least \(n_f\ge24\). Both changes are strictly above
the valuations in (12).

HG20 identifies the whole local three-primary group with \(C_3^3\)
throughout the larger \(5^{13}\) neighbourhood. The independent
classes just constructed are consequently a basis. They are
isotropic because \(\mathbb Q_5\) does not contain \(\mu_3\).

## The good-prime roots

The certificate retains three explicit rows over each of
\(\mathbb F_{13}\) and \(\mathbb F_{17}\). All satisfy (2) exactly
with \(f=B\), and all HG18 coprimality conditions. Their auxiliary
Jacobian determinants are
\[
             (1,3,4)\pmod {13},\qquad (16,10,15)\pmod {17}.          \tag{14}
 \]
Therefore each row lifts uniquely over \(\mathbb Z_p\) for every
monic \(f\equiv B\pmod p\).

Independence is checked by exact finite-field Jacobian arithmetic,
using the odd model \(F_{\rm odd}\) of HG21. Its normalization satisfies
\[
 B(x)=x^8F_{\rm odd}(1+1/x)/s^2,\qquad
       s=\frac{663552}{117649}\frac{27}{8}.
\]
For a row, transport the effective divisor defined by
\(q(x)=0,\ y=-g/\ell\) to this odd model. If \(T\) is the old
coordinate, its monic support is proportional to
\[
                       (T-1)^3q(1/(T-1)).
\]
The \(y\)-coordinate is
\(-s(T-1)^4g(1/(T-1))/\ell(1/(T-1))\).
Subtract the class of \((T,y)=(1,s)\), since
\(2\infty_++\infty_-\) transports to a divisor linearly equivalent
to that point plus twice the odd-model infinity. The checker
verifies that each resulting class is killed by 3 and that all
27 combinations are distinct.

The rows also have the required trivial Weil pairings. At 17 this
already follows from the absence of \(\mu_3\) in \(\mathbb F_{17}\).
At 13 a direct function calculation gives the same answer.
For distinct rows let \(v_i=-g_i/\ell_i\bmod q_i\) and
\[
 A_{ij}=\operatorname{Res}(q_j/u_j,\ g_i+\ell_i v_j\bmod q_j).
\]
The supports \(q_i,q_j\) are coprime. The Weil pairing, evaluated
with local leading coefficients at the shared pole divisor
\(2\infty_++\infty_-\), is
\[
                 e_3(T_i,T_j)
       =-\frac{A_{ij}}{A_{ji}}\frac{c_j u_j^3}{c_i u_i^3}.          \tag{15}
 \]
Indeed the common-support sign is
\((-1)^{3(2\cdot2+1\cdot1)}=-1\); the leading coefficients
at \(\infty_+\) are both 2, and those at \(\infty_-\) are
\(c_i u_i^3/2\). The usual divisor-function definition of the Weil
pairing, or moving one divisor and applying Weil reciprocity, gives
(15). All three values are 1 at both primes. Good-reduction lifting
preserves these pairings.

The good-prime orders in HG21 have three-adic valuation three.
The independent reductions therefore exhaust their three-primary
groups, and prime-to-\(p\) torsion lifts uniquely through the formal
kernel at good reduction. This proves (3) at both good primes.

## Recovering the actual HG21 coordinates

For any lifted row, \(q\) is invertible modulo \(\ell^2\).
As in HG18, put
\[
 r=\operatorname{rem}(g/q),\qquad
 k=(g-\operatorname{rem}(r^3)/c)/\ell^2.
\]
Then \(r\) has degree at most three, \(k\) is monic quadratic and
\(\operatorname{rem}(r^2)=cq\). These are the required Hermite
coordinates; hence the lifted rows solve HG21 equations (8)–(9),
including their normalization. This proves assertion 1 as well as
the marked part of assertion 2.

The refined coefficient region is explicit. For \(0\le j\le7\), define
\[
 b_j=\left(\frac{(F_*)_j-H_j}{5^{13}}\right)
                221^{-1}\pmod {5^{33}},
\quad
 H'=H+M_0\sum b_jx^j,\quad M'=5^{46}\cdot13\cdot17.          \tag{16}
 \]
Choose integer representatives for \(b_j\). Then
\[
                       f_w=H'+M'\sum_{j=0}^7w_jx^j,
                       \qquad w_j\in R_0
 \]
satisfies (1) and belongs to HG21. This proves nonemptiness of
the coefficient region and assertion 3.
It supplies no rational point on the marked cover: the three sets
of auxiliary local coefficients need not be rational or agree
with one another.

## Sources, replay and assurance

Run in the canonical checkout with SageMath 10.9:

    sage -python research/arithmetic/verify_genus_three_hg21_local_marked.py

The 6,244-byte JSON certificate is pinned by SHA-256 in the checker.
The five-adic checks use only exact rational matrices, integer
congruences and Laurent polynomials. Approximate torsion projections
were used to discover centers, but are not proof inputs. The
good-prime checks use exact finite fields and Jacobian arithmetic.
The Hensel existence statement, independence implication (10)–(11)
and uniform specialization bounds are the written proof.

The closest primary chart is
[Lupoian, arXiv:2210.02225v4, Proposition 2, pp.4–6](sources/lupoian-genus-three-three-torsion-2210.02225v4.pdf).
Its actual pole-space statement was inspected. Here each specific
norm identity and chart condition is certified directly; no assertion
that every local torsion point fits a normalized chart is imported.
The regular model and graph input is HG20, based on the retained
Dokchitser–Dokchitser–Maistret–Morgan and Bosch–Lütkebohmert–Raynaud
sources listed there. The independence argument above is also written
directly using intersections of principal divisors.

Hensel lifting, graph intersections and finite-field divisor arithmetic
are classical methods. The result is a concrete local completion of
the HG21 construction problem, not a new local-to-global theorem,
global rational construction or historical-priority claim. This is
internal exact computation and proof; independent external replay,
external mathematical review and formal verification remain absent.
