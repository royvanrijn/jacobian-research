# Universal Keller-fibre multiplicity

**Theorem (fixed algebra, maximal multiplicity).** Let $K$ be a field of
characteristic zero and $A$ a finite étale $K$-algebra of rank $N\ge3$.
There are exactly $|K|$ stable polynomial left–right classes of Keller maps
over $K$ having a full-degree fibre isomorphic to $\operatorname{Spec}A$.
Representatives for $|K|$ distinct classes can be taken on $\mathbb A^3_K$
with determinant one, generic degree $N$ and the same restriction over
an entire target plane. They remain pairwise inequivalent over $\bar K$.

Here a Keller map is a polynomial self-map of affine space with constant
nonzero Jacobian determinant. Full degree means that the entire fibre
scheme over a $K$-point is finite étale of rank equal to the generic degree.
We allow adjoining identity coordinates and independent polynomial
automorphisms of source and target. Neither the plane nor the point is
marked in this equivalence relation.

The idea is to change where the inverse equation loses its leading term.
Three parallel planes of smaller fibres recover a target coordinate up to
an affine change. Just one member of its pullback to the source is
reducible. This identifies the origin, so the three planes recover the
parameter itself. Sections 1–3 prove the theorem. Section 4 checks the two
earlier infinite sequences, including the Newton area calculation.

## 1. One construction and its full fibre

Choose a monic squarefree $f$ with $A\simeq K[T]/(f)$. Indeed, over
$\bar K$ the $N$ distinct projections of $A$ separate a general element.
Each pairwise equality excludes a proper $K$-linear subspace of $A$.
As $K$ is infinite, an element avoiding all of them exists. Its first $N$
powers starting at exponent zero form a basis by the Vandermonde determinant.

Write $f(a+S)=\sum_{j=0}^N g_jS^j$ with $a\in K$ such that
$g_1\prod_{j=3}^N g_j\ne0$.
Each $g_j=f^{(j)}(a)/j!$ is a nonzero polynomial in $a$, so only finitely
many choices are excluded. Write $c_j=g_j/g_1$. Only $g_1g_3g_N\ne0$
is needed through Section 3.

For polynomials $e_j(P)$ with $e_3(1)=0$ and $e_j(1)=c_j$ for $j\ge4$, set

$$
 H(P,S)=S+c_2PS^2+c_3PS^3+\sum_{j=3}^N e_j(P)P^j S^j.
$$

Put $t=1+xy$, $q=t^2z+c_3^{-1}y^2(1+3t)$ and $P=tq$. Define

$$
\begin{aligned}
 B &= y+2c_2P+3c_3xq+\sum_{j=3}^N j e_j(P)t^2x^{j-2}q^j,\\
 C &= x(5-3t)-c_3x^3z+\sum_{j=3}^N(2-j)e_j(P)(xq)^j,\\
 F &= (P,-B/2,C).
\end{aligned}
$$

We use the unscaled coordinates $(P,B,C)$ for all fibre calculations.
The same fixed linear change applies to every map.

**Lemma (reconstruction).** The determinant of $F$ is one and its generic
degree is $N$. On $P\ne0$ its inverse scheme is the root scheme of

$$
 E=H(P,S)-(BS^2+C)/2
$$

with $E_S$ inverted. The maps agree on $P=1$ and there the common fibre
at $(1,0,-2g_0/g_1)$ is $\operatorname{Spec}A$.

**Proof.** On $t\ne0$ take $S=x/t$. The change to $(P,y,S)$ has
determinant $-t$ since $P_z=t^3$ and $S_x=t^{-2}$. Its inverse is

$$
 D=1-Sy,\qquad t=D^{-1},\qquad x=S/D,\qquad
 q=PD,\qquad z=(q-c_3^{-1}y^2(1+3t))/t^2.
$$

Direct substitution, using $2S-yS^2-c_3PS^3=x(5-3t)-c_3x^3z$, gives

$$
 B=y+(H_S-1)/S,\qquad C=2H-BS^2.
$$

The quotient in $B$ is polynomial even at $S=0$. Replacing $y$ by $B$
is a translation at fixed $P,S$. Differentiating $C$ at fixed $P,B$
gives $2(H_S-BS)=2D=2/t$. This proves the unscaled determinant $-2$ on
a dense open, hence everywhere, and the scaled determinant is one.
The function field is $K(P,B,S)$. Over $K(P,B)$ the expression for $C$
is a degree-$N$ polynomial in $S$, since its leading coefficient is
nonzero at $P=1$. Subtracting the indeterminate $C$ gives an irreducible
polynomial by linearity in $C$ and Gauss's lemma. The degree stays $N$
over $\bar K$.

For $P$ a unit, both $t$ and $q$ are units. Conversely a root with
$E_S$ invertible gives $y=B-(H_S-1)/S$ and $D=E_S$, then $x,z$ by
the inverse formulas. These identities are mutual inverses over any
commutative test algebra. At the stated point $E=f(a+S)/g_1$, so $E_S$
is already a unit modulo $E$ by squarefreeness. All maps restrict
identically to $P=1$ by the prescribed values of $e_j(1)$. In particular
they have the same finite étale cover over the squarefree open of that
plane, with coordinate algebra given by $E=0$. $\square$

## 2. Recognizing the planes from the map

Work over $k=\bar K$. Let $Z$ be the reduced closure of the set of
targets with fewer than $N$ geometric preimages. We use only its
codimension-one components. A left–right equivalence transports this
set by its target automorphism. Adjoining identities takes its product
with affine space, preserving these components and their intersections.

**Lemma (deficient fibres).** Write $L(P)=[S^N]H$. The divisorial
components of $Z$ are the following.

* There is one irreducible surface $\Delta$ dominating the $P$-line.
* Each distinct nonzero root of $L$ contributes its entire plane.
* The plane $P=0$ occurs exactly when $N\ge4$.

The surface $\Delta$ meets each of the listed planes.

**Proof.** On $U=\{P L(P)\ne0\}\subset\mathbb A^1_P$, reconstruction counts precisely the
simple roots. A multiple root $r$ cannot be zero since $E_S(P,0)=1$.
Solving for its target gives

$$
 B=H_S(P,r)/r,\qquad C=2H(P,r)-rH_S(P,r).
 \tag{1}
$$

The image of $U\times\mathbb G_m$ is exactly the repeated-root locus
there. It is closed, irreducible and two-dimensional. Indeed $r$ is
integral by $E=0$ after division by $L$, and $E_S=0$ expresses $r^{-1}$
polynomially in $P,B,r$. Thus the parametrization is finite onto its
image. Its closure is $\Delta$. Taking $r=1$ extends (1) across all
excluded values of $P$ and proves the intersection assertion.

At a nonzero root of $L$ the inverse polynomial has smaller degree and
still has linear coefficient one. Every target there is deficient.
At $P=0$ the chart $t\ne0$ still counts the simple roots of
$S-(BS^2+C)/2$, by the same inverse formulas. This gives two points
when $B(1-BC)\ne0$, and at most two everywhere. In the remaining chart
$t=0$ one has $xy=-1$, $q=c_3^{-1}y^2$ and $B=-2y$. There is one
additional point for $B\ne0$ since $C$ is linear in $z$ with nonzero
slope $-c_3x^3$. For $B=0$ there is none. Thus the generic count on
this plane is three and no count exceeds three. For $N=3$ the exceptional
subset inside the plane has codimension at least two in the target.
This exhausts the possible divisors. $\square$

## 3. A parameter recovered from three planes

Start with $e_3=0$, $e_j=c_j$ for $j\ge4$. Multiply just the coefficient
of $S^N$ in this $H$ by

$$
 h_v(P)=1+vP^2(P-1),\qquad v\in K\setminus\{0,27/4\}.
$$

In rank three this means $e_3=c_3v(P-1)$. In higher rank it means
$e_N=c_N h_v$. Since $h_v(1)=1$, the common plane and fibre are unchanged.
There are three distinct nonzero roots, as $h_v'=vP(3P-2)$ and
$h_v(2/3)=1-4v/27$.

Suppose two parameters $v,w$ give equivalent maps after stabilization.
The component $\Delta$ is the only divisor in Section 2 meeting every
other one. The vertical planes are pairwise disjoint, and there are at
least three. Hence the target isomorphism permutes the vertical planes
between the two arrangements. Pulling back the prime ideal of even one
of them forces

$$
 P'=aP+b,\qquad a\in k^\times,\quad b\in k,
$$

since equal principal ideals in a polynomial ring have generators
differing by a constant unit. This also holds with extra variables.

The source isomorphism must therefore carry the hypersurface $tq=\lambda$
to $t'q'=a\lambda+b$, with the same extra affine factors. At $\lambda=0$
the hypersurface is reducible, with nonempty disjoint pieces $t=0$ and
$q=0$. For $\lambda\ne0$, $t$ is invertible and the equation solves
uniquely for $z$. Its coordinate ring is $k[x,y,1/t]$ before stabilization,
so it remains integral afterwards. This forces $b=0$, including in
rank three where the zero plane is absent from the divisor list.

Scaling by $a$ now takes the three roots of $h_v$ to those of $h_w$.
Each triple has sum one, so $a=1$. The constant terms equal one, hence
the two cubics coincide and $v=w$. This gives $|K|$ classes. There are
at most $|K|$ polynomial maps over $K$ in all finite dimensions together,
which proves the theorem. The representatives even have fixed maximum
coordinate degree, $27$ for $N=3$ and $6N+23$ otherwise. Indeed
$\deg(t,q,P)=(2,5,7)$ coordinatewise, and the unique highest term in
$B$ comes from the added top coefficient.

## 4. Checking the original infinite sequences

**Proposition (historical families).** The cubic lifts indexed by $n\ge4$
are pairwise stably inequivalent. For fixed $N\ge4$ the power shifts
indexed by $m\ge0$ are pairwise stably inequivalent, with normalized
Newton area $2N-3+(N-2)m$. Both statements hold over $k$.

**Cubic lifts.** Use $e_3=c_3(P^{n-3}-1)$, so
$L=c_3P(1+P^{n-1}-P^2)$. The factor in parentheses has $n-1$ distinct
nonzero roots. A repeated root $u$ would satisfy
$u^{n-3}=2/(n-1)$ and $u^2=(n-1)/(n-3)$. Squaring the first identity
and raising the second to $n-3$ would equate a rational number less than
one with one greater than one. Section 2 gives exactly $n$ divisors.

**Power shifts.** Use $e_3=0$ and $e_j=c_jP^m$ for $j\ge4$. There
are just two divisors, $\Delta$ and $P=0$. We distinguish them intrinsically
before using $P$ to compute an invariant.

On $P\ne0$, (1) is the normalization of $\Delta^\circ=\Delta\cap\{P\ne0\}$.
Finiteness was proved in Section 2. To see birationality, work over
$k(P)$ and write $M=k(P,B(r),C(r))$. Since $B$ has a term $1/r$,
it is nonconstant in $r$. The derivation $d/dB$ at fixed $P$ on $k(P,r)$
preserves $M$ by separability, as is seen by differentiating a minimal
polynomial of $C$ over $k(P,B)$. Formula (1) gives $dC/dB=-r^2$.
Thus $r^2\in M$. The involution $r\mapsto-r$ changes $B$ because of
its $1/r$ term. Consequently $M=k(P,r)$, and the normal Laurent ring
$R=k[P^{\pm1},r^{\pm1}]$ gives the normalization.

In $R$, differentiation at fixed $P$ gives $B_r=J_m/r^2$ and $C_r=-J_m$,
where

$$
 J_m=rH_{SS}(P,r)-H_S(P,r)
     =-1+3c_3Pr^2+\sum_{j=4}^N j(j-2)c_jP^{j+m}r^{j-1}.
$$

Thus $\Omega_{R/k[\Delta^\circ]}=(R/(J_m))\,dr$ has zeroth Fitting
ideal $(J_m)$. This module is nonzero since $J_m$ is not a unit.
The normalization is therefore not an isomorphism, so $\Delta$ is
nonnormal. The plane is normal. After adjoining identities the normalization
is still finite, birational and normal, with ring $R[\mathbf u]$, and
the relative module is obtained by polynomial extension. Hence any stable
equivalence must preserve the two components separately and so also
$\Delta^\circ$ and its normalization with the indicated Fitting ideal.

The units of $R[\mathbf u]$ are exactly scalar Laurent monomials in
$P,r$. An isomorphism acts on units modulo scalars by
$\mathrm{GL}_2(\mathbb Z)$. A generator of the transported ideal differs
from the new one by a unit. The support polygon is therefore intrinsic
up to a unimodular transformation and translation. The higher exponents
$(j+m,j-1)$ are collinear and their endpoints occur since $c_4c_N\ne0$.
Together with the other two terms they give the vertices in cyclic order

$$
 (0,0),\quad (4+m,3),\quad (N+m,N-1),\quad (1,2)
$$

with the middle two coincident for $N=4$. Twice the area by the shoelace
formula is $(4+m)(N-1)-3(N+m)+2(N+m)-(N-1)=2N-3+(N-2)m$.
It increases strictly with $m$. This proves the proposition. $\square$

## 5. Correction to the old branch calculation

Section 5 of the archived power-shift proof counted $N-2$ affine
residue-degree-one branches over the generic discriminant. Geometric
points need not split over its function field. In fact, over $k(P,r)$
the residual polynomial $Q(S)=E(S)/(S-r)^2$ is irreducible. Its leading
coefficient is an $r$-adic unit. All its positive-degree coefficients
are regular at $r=0$ by descending division from the coefficients of
$S^j$ for $j\ge3$. Its constant coefficient is
$-C/(2r^2)=-1/(2r)+O(r)$ by (1). Hence $rU^{N-2}Q(1/U)$ is Eisenstein
at $r$. For $N\ge4$ this gives one irreducible residual factor of degree
$N-2$. It is separable and cannot contain $r$ as a root, so reconstruction
applies to that entire factor.

For example, $f=T^4+T^3+T$, $a=0$, $m=0$ gives

$$
 Q=P^4S^2+(P+2P^4r)S+P^4r^2+Pr/2-1/(2r).
$$

Its discriminant $P^2+2P^5r+2P^4/r$ has a simple pole at $r=0$.
Even extending the constant field to $k$ cannot split it.

There is a separate base-field issue at $P=0$. For $K=\mathbb Q$,
$f=T^5+T^4+T^3+T$, $a=m=0$, the specialization at $P=0$ of
$P^5 E(P,B,C,P^{-2}U)$ is $U^3(1+U^2)$. The two nonzero roots are
conjugate over $\mathbb Q(B,C)$. Counting them separately requires a
field extension. Neither splitting assertion enters the proofs above.

## 6. Sources and scope of the checks

The construction is a specialization of the unbylined Ulam note
[*A counterexample to the Jacobian conjecture*, Theorem 5.2 and equation (10), pp. 6–7](https://www.ulam.ai/research/jacobian.pdf).
In its coordinates use $z'=c_3 z$, $P'=c_3P$, $Q'=B-2c_2P$, $R'=C$
and $\eta_{j-2}(P')=j c_3^{-j}e_j(P'/c_3)$ for $3\le j\le N$.
That theorem treats the determinant, inverse and degree over $\mathbb C$.
The calculations here work over $K$ and add the separation with a fixed
fibre. See also the [comparison for the existence theorem](../../unpublished/common-arithmetic-fibers/LITERATURE_AUDIT.md).
No priority claim is made.

The original statement asserted infinitude. At Git revision
`b6168eb67bb51b966f86f4e8ee980f92e8866b75` the relevant files in
`research/foundations/verified/` were `UNIVERSAL_KELLER_FIBER_MULTIPLICITY.md`,
`UNIVERSAL_CUBIC_GAUGE_MULTIPLICITY.md`,
`UNIVERSAL_POWER_SHIFTED_GAUGE_MULTIPLICITY.md` and
`WHOLE_PLANE_STABLE_MULTIPLICITY.md`. Section 3 gives the stronger
cardinality argument. Sections 4–5 replace the branch-based selection
in the power-shift proof.

Run `.venv/bin/python research/arithmetic/verify_universal_keller_multiplicity.py`
from the repository root. The [checker](verify_universal_keller_multiplicity.py)
uses exact symbolic arithmetic for the displayed families and counterexamples.
The ten archived regressions for the universal families, witnesses, low
ranks, quadratic moduli and common plane also passed locally with Python
3.12.3 and SymPy 1.14.0. Their finite tests missed the splitting issue.
The general proof is written mathematics. These checks are internal,
with no claim of formal verification or external review of multiplicity.

The Lean companions
[WholePlaneStableMultiplicity](../foundations/formal/finite-etale-keller/FiniteEtaleKeller/WholePlaneStableMultiplicity.lean)
and
[StableSeparationCertificates](../foundations/formal/finite-etale-keller/FiniteEtaleKeller/StableSeparationCertificates.lean)
cover the historical common restrictions and the numerical separation
implications. The latter takes preservation of the invariants as a
hypothesis. The geometric proof and the parameter family in Section 3
are outside those certificates. Both modules built with the pinned
toolchain. From the finite-etale-keller project directory run

```sh
lake build FiniteEtaleKeller.StableSeparationCertificates FiniteEtaleKeller.WholePlaneStableMultiplicity
```
