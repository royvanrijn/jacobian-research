# The complete three-torsion field of the maximal-three-rank example

Let \(C\) and \(J=\operatorname{Jac}(C)\) be the HG1 curve and Jacobian:
\[
 C:\quad y^2=x^8-6x^7-x^6+18x^5+93x^4-36x^3-4x^2+48x+16.
\]
The [existing HG5 proof](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md)
gives a rational isogeny of degree \(2^9\) between \(J\) and the product
of the three elliptic curves
\[
 E_h:\quad y^2=x^3+(hx+h+1)^2,\qquad
 (h_1,h_2,h_3)=(3/2,-3/4,-7/6).                         \tag{1}
\]
Its degree is prime to three, so it identifies their complete
three-torsion **as Galois modules**. We use this earlier result rather
than repeat the gluing proof.

Write \(C_n=\mathbb Z/n\mathbb Z\), fix the positive real radicals
\(u=\sqrt[3]{2}\), \(v=\sqrt[3]{5}\), and put
\[
 K=\mathbb Q(\zeta),\quad \zeta=\zeta_3,\qquad L=K(u,v).
\]
All fields below are specified inside one algebraic closure of \(\mathbb Q\).

## Statement

**Theorem HG19.** The following assertions hold.

1. The full three-torsion field is
   \[
                    \mathbb Q(J[3])=L,\qquad [L:\mathbb Q]=18.       \tag{2}
   \]
   Its Galois group is \(G=(C_3)^2\rtimes C_2\), with inversion action.
   In a suitable basis of \(J[3]\), indexed by three pairs, write
   \(g=(a,b,\epsilon)\), where \(a,b\in\mathbb F_3\) and
   \(\epsilon\in\{1,-1\}\). Then
   \[
   \rho_3(g)=
    \bigoplus_{\ell\in\{a,b,a+b\}}
      \begin{pmatrix}1&\epsilon\ell\\0&\epsilon\end{pmatrix}.         \tag{3}
   \]
   Here \(g(u)=\zeta^a u\), \(g(v)=\zeta^b v\), and
   \(g(\zeta)=\zeta^\epsilon\).
2. For every number field \(F\), in the fixed algebraic closure,
   \[
   \dim_{\mathbb F_3}J(F)[3]=
   \begin{cases}
   6,&L\subseteq F,\\
   4,&L\nsubseteq F\text{ and at least one of }
      K(u),K(v),K(uv)\text{ is contained in }F,\\
   3,&\text{otherwise}.
   \end{cases}                                                     \tag{4}
   \]
   Thus the attainable dimensions are exactly \(3,4,6\).
   In particular dimension five is impossible over **every** number
   field, including fields not contained in \(L\).
3. There are exactly 28 intermediate fields of \(L/\mathbb Q\).
   Their explicit descriptions and inclusions are given below.
   Only the three sextic fields in (4) and \(L\) itself increase
   three-torsion dimension.
4. Among rational primes of good reduction the natural densities for
   dimensions \(3,4,6\), respectively, are
   \[
                         \frac{11}{18},\quad\frac13,\quad\frac1{18}.
                                                                    \tag{5}
   \]
   The dimension is never five or any other value.
5. For every nonsquare \(d\in\mathbb Q^\times\), the quadratic twist
   \(J^{(d)}\) has \(J^{(d)}(\mathbb Q)[3]=0\).
   This is a torsion statement; it determines neither its rank nor its
   Selmer or Tate–Shafarevich group.

## Elliptic three-torsion and exact coordinates

The relevant primary result is
[Fisher, *On families of 9-congruent elliptic curves*,
Acta Arithmetica 171 (2015), Lemma 4.1, p.378](https://doi.org/10.4064/aa171-4-5).
For a characteristic-zero elliptic curve with a rational point of order
three and discriminant \(\Delta\), it identifies its full three-torsion
field as \(k(\zeta_3,\sqrt[3]{\Delta})\).
The [retained primary PDF](sources/fisher-nine-congruent-2015.pdf)
contains the statement and proof, including a Tate-form basis.
The hypotheses apply to (1): \((0,-h-1)\) has exact order three
and all three discriminants are nonzero.

For completeness, the following coordinates also verify the needed
field and action without relying on an implicit implementation of that
lemma. Set \(b=h+1\), \(s=\sqrt{-3}\), and
\[
 \theta^3=2(27b-4h^3),\quad
 P=(0,-b),\qquad
 Q=\left(-\frac{6b}{\theta+2h},
           \frac{sb\theta}{\theta+2h}\right).                       \tag{6}
\]
For the three parameters in (1), the denominators are nonzero.
Substitution in the curve equation and the duplication formula gives
\(3P=3Q=0\). Since \(x(Q)\ne0\), \(P,Q\) are independent.
Their coordinates recover
\[
 \theta=-6b/x(Q)-2h,\qquad
 s=y(Q)(\theta+2h)/(b\theta).                                        \tag{7}
\]
It follows that \(\mathbb Q(E_h[3])=\mathbb Q(s,\theta)\).
Alternatively, change to Tate form using \(Y=y-(hx+b)\):
\[
 Y^2+2hxY+2bY=x^3,\qquad
 \Delta=(2b)^3(8h^3-54b).
 \]
In these coordinates \(P\) is the inverse of \((0,0)\).
The discriminants of the original models and their cube classes are
\[
\begin{array}{c|c|c}
h&\Delta&\Delta\text{ modulo rational cubes}\\ \hline
3/2&-13500=(-15)^3\,4&4\\
-3/4&-135/64=(-3/4)^3\,5&5\\
-7/6&100/729=(1/9)^3\,100&100 .
\end{array}                                                        \tag{8}
\]
We can take
\[
            \theta_1=3u^2,\quad \theta_2=3v/2,\quad
            \theta_3=(uv)^2/3.
\]
Consequently the three full elliptic fields are \(K(u),K(v),K(uv)\),
and their compositum is \(L\). The prime-to-three HG5 isogeny proves (2).

The classes of 2 and 5 in \(K^\times/K^{\times3}\) are independent:
at primes above 2 and 5 their valuations are respectively
\((1,0)\) and \((0,1)\). Both rational primes are unramified in
\(K=\mathbb Q(\sqrt{-3})\). Thus a cube \(2^a5^b\) has
\(a=b=0\) in \(\mathbb F_3\).
[Milne, *Fields and Galois Theory* v5.10, Theorem 5.30,
pp.75–76](sources/milne-fields-galois-510.pdf) applies because \(K\)
has characteristic zero and contains \(\mu_3\), and gives \([L:K]=9\).
Complex conjugation fixes \(u,v\) and inverts \(\zeta\); hence
the group and degree in (2) follow.

For \(\zeta=(s-1)/2\), substituting \(\zeta\theta\) into (6) changes
\(Q\) to \(Q+P\). Complex conjugation sends \(Q\) to \(-Q\)
and fixes \(P\). These identities follow directly from the elliptic
addition law, and the checker verifies all 18 specialized actions.
Replacing \(Q\) by \(-Q\) in the first and third factors normalizes
the translation forms to \(a,b,a+b\). Since
\[
 (a,b,\epsilon)(a',b',\epsilon')
   =(a+\epsilon a',\,b+\epsilon b',\,\epsilon\epsilon'),
\]
we obtain exactly (3). These three forms have trivial common kernel;
the representation is faithful.

## Fixed spaces and all number fields

Let \(U=(C_3)^2=\operatorname{Gal}(L/K)\).
For a subgroup \(H\le G\), a nonidentity translation in the \(i\)-th
block fixes just \(\langle P_i\rangle\); a reflection has a
one-dimensional fixed space in that block. The point \(P_i\) is fixed
by all of \(G\). Thus
\[
 \dim J[3]^H=
 \begin{cases}
 3,&H\nsubseteq U,\\
 3+\#\{\ell\in\{a,b,a+b\}:\ell|_H=0\},&H\subseteq U .
 \end{cases}                                                       \tag{9}
\]
For \(H=0\) the second line is 6. A nonzero line in \(U\)
is the kernel of exactly one of these three distinct forms, or of
the fourth projective form \(a-b\). Hence its fixed dimension is
4 or 3, respectively. For \(H=U\) it is 3.

For an arbitrary number field \(F\), the restriction image of
\(\operatorname{Gal}(\overline{\mathbb Q}/F)\) in \(G\) has fixed field
\(L\cap F\). It is therefore \(H=\operatorname{Gal}(L/(L\cap F))\).
Applying (9) proves (4), with no normality assumption on \(F\).
The examples \(F=\mathbb Q,K(u),L\) realize all three dimensions.

## The complete intermediate-field lattice

Put
\[
 {\cal T}=\{(1,0),(0,1),(1,1),(1,-1)\},\qquad
 \alpha_{a,b}=u^av^b .
\]
In the following table \(j,r,t\in\mathbb F_3\).

| Degree | Fields | Number | \(\dim J(F)[3]\) |
|---|---|---:|---:|
| 1 | \(\mathbb Q\) | 1 | 3 |
| 2 | \(K\) | 1 | 3 |
| 3 | \(B_{a,b,j}=\mathbb Q(\zeta^j\alpha_{a,b})\), \((a,b)\in{\cal T}\) | 12 | 3 |
| 6 | \(F_{a,b}=K(\alpha_{a,b})\), \((a,b)\in{\cal T}\) | 4 | 4 for the first three; 3 for \((1,-1)\) |
| 9 | \(N_{r,t}=\mathbb Q(\zeta^ru,\zeta^tv)\) | 9 | 3 |
| 18 | \(L\) | 1 | 6 |

These are distinct fields, rather than isomorphism classes.
For example \(F_{1,-1}=K(\sqrt[3]{50})\) has degree six but
does not add rational three-torsion. The nine degree-nine fields need
not be totally real: \(N_{0,0}\) is embedded in \(\mathbb R\) but has
only one real embedding.

All proper nontrivial containments, apart from those involving
\(\mathbb Q\) or \(L\), are generated by
\[
 K\subset F_{a,b},\qquad B_{a,b,j}\subset F_{a,b},\qquad
 B_{a,b,j}\subset N_{r,t}\ \Longleftrightarrow\
                         j=ar+bt\text{ in }\mathbb F_3.              \tag{10}
\]
In particular (10) is a complete specification of the lattice, not
just a list of degrees.

To prove completeness, every subgroup of the generalized dihedral
group \(G\) is either a subgroup \(W\le U\), or is generated by
such a \(W\) and a reflection. For \(W=0\), there are nine
reflection subgroups; for each of the four lines \(W\), there
are three order-six subgroups; and for \(W=U\), there is \(G\)
itself. The subgroups contained in \(U\) are \(0\), four lines,
and \(U\). This gives \(6+9+12+1=28\).
The subgroup fixing \(B_{a,b,j}\) satisfies
\(aA+bB+\epsilon j=j\); that fixing \(N_{r,t}\) satisfies
\(A+\epsilon r=r,\ B+\epsilon t=t\).
The fields and inclusions in the table and (10) now follow by
Galois correspondence. The checker independently enumerates the
subgroups and confirms the complete incidence relations.

## Frobenius dimensions and densities

At any good prime \(p\ne3\), specialization of the prime-to-\(p\)
torsion identifies \(J(\mathbb F_p)[3]\) with the fixed space of a
Frobenius element in (3). The HG6 arithmetic calculation gives
good reduction away from \(2,3,5\); all these good primes are
unramified in \(L\).

There are nine reflections, each of fixed dimension 3.
Among the nine translations there is one identity of fixed dimension
6; the six nonzero elements of the three kernel lines in (9) have
dimension 4; and the other two have dimension 3.
Thus the element counts are \(11,6,1\).
The conditions are unions of conjugacy classes, so the Chebotarev
density theorem gives (5) exactly; see
[Lenstra, Theorem 3.1, pp.3–4](sources/lenstra-chebotarev-density-notes.pdf)
for the natural-density statement used here.

There is a useful primewise version. If \(p\equiv2\pmod3\),
the dimension is 3. If \(p\equiv1\pmod3\), test whether
\(2,5,10\) are cubes in \(\mathbb F_p^\times\):
\[
 \dim J(\mathbb F_p)[3]=
 \begin{cases}
 6,&\text{all three are cubes},\\
 4,&\text{exactly one is a cube},\\
 3,&\text{none is a cube}.
 \end{cases}                                                       \tag{11}
\]
Exactly two cannot be cubes. Formula (11) follows from the Kummer
Frobenius characters \(a,b,a+b\), independently of point-count
experiments. Direct elliptic enumeration gives dimensions
3,4,6 at \(p=7,13,127\), respectively.

## Quadratic twists

The only nontrivial quadratic subfield of \(L\) is \(K\).
If \(\mathbb Q(\sqrt d)\nsubseteq L\), there is an automorphism
fixing \(L\) on which the twisting character is \(-1\).
It acts as \(-I\) on \(J^{(d)}[3]\), so there are no rational
nonzero three-torsion points.
For \(\mathbb Q(\sqrt d)=K\), the twist multiplies (3) by
\(\epsilon\). Invariants under \(U\) lie in
\(\langle P_1,P_2,P_3\rangle\); a reflection acts on this subspace
as \(-1\) after twisting. Its fixed subspace is zero.
This proves assertion 5.
The [HG5 transfer theorem](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md)
continues to apply to Selmer and Sha groups of these twists, but this
corollary alone imposes no bound on them.

## Evidence, dependencies and novelty

Run from the canonical checkout with SageMath 10.9:

    sage -python research/arithmetic/verify_genus_three_three_torsion_field.py

The checker verifies the exact degree-18 number-field tower, all elliptic
torsion coordinates and recovery formulas, all 18 Galois actions,
faithfulness, all 28 subgroups and their field labels, the incidence
relations, every subgroup fixed dimension and every element fixed
dimension. It also checks the quadratic-twist invariant calculation
and compares (11) with direct elliptic enumeration at every prime
between 7 and 149. The written proof, rather than this finite
comparison, proves the field-independent statements and densities.
The Fisher primary PDF is pinned by SHA-256 in the checker.

The essential earlier inputs are HG1 and HG5 for the particular
prime-to-three elliptic decomposition, and HG6 only for the convenient
complete list of bad primes. Fisher's lemma is the closest primary
field theorem and already supplies the general elliptic mechanism.
Howe–Leprévost–Poonen supplies the gluing context used in HG1/HG5.
Levin–Yan–Wiljanen and Müller–Reitsma motivate the rational torsion
construction; neither is needed for the field-lattice proof.
The new contribution here is the complete explicit arithmetic of this
particular six-dimensional module, its field-growth obstruction and
densities, together with the twist corollary. These are deductions
from classical theory and the earlier construction, not a new general
theory of elliptic torsion fields. No claim is made that the same
dimension-five obstruction holds for arbitrary genus-three Jacobians,
or that the explicit specialization has historical priority.
External mathematical review and independent computational replay
remain separate obligations.
