# X1092, the elliptic parent of curve 302 and a genus two search

The elliptic K3 surface X1092 has geometric Picard number 19 and a full
rank-17 Mordell–Weil basis defined over $\mathbb Q(t)$. At $t=0$ its fibre
is ICARM curve 302, with at least 31 independent rational points. A different
map from the same quartic gives a double plane. We found two distinct
genus two curves on it with **at least 94 rational points each**. This
search fell well short of 738.

The elliptic rank calculation and the genus two certificates share the
quartic. Neither result requires the rank of the Jacobian of any genus two
section. In particular, adding points in a single elliptic fibre does not
produce points on a general section of the double plane.

## Recovered construction

The historical result was `EC-CURVE302-RECOVERED-MW17-PARENT` with follow-up
`EC-CURVE302-PARENT-GEOMETRIC-PICARD19`. Commit
`caf5685db1099cb90e608556d4b8d825734f29cb` contains the inputs under
`research/artifacts/generated-results/elliptic-curves/`.

* [construction_inputs.json](construction_inputs.json) preserves
  `curve302_recovered_mw17_construction_inputs_v1.json` verbatim,
  Git blob `559ddb14b5e1d0f755f25073e4f0d28b518a453b`.
* [model.json](model.json) retains the equation, sections, specialization
  parameter, height matrix and specialization matrix from
  `curve302_recovered_mw17_parent_v1.json`, blob
  `247fbed8356369d2f800fc3263b7f6a2ac917b16`. The fibre coefficients and
  31 rational pairs come from `research/elliptic-curves/cas/icarm_curve302.py`
  at `8cea0cf2ad1a546fffe25ef8017f5199b8b2be2a`. Rational functions are
  ratios of coefficient lists in ascending powers of $t$.
* [pencil.py](pencil.py) and [rank.py](rank.py) adapt the archived
  `reconstruct_curve302_recovered_parent.sage` and
  `verify_curve302_parent_geometric_picard.sage` in that same CAS directory.
  The public fibre predates the reconstruction. This is an explicit
  alternative parent. We do not know the discoverers' original construction.

Write the quartic as $F=CL+WQ_3$ in coordinates $(X,Y,Z,W)$ with

$$
L=X-Y+\frac{727317917032131068613045358848720}{6403254827996423}Z.
$$

The pencil $W=tL$ contains a fixed line. Dividing by $L$ leaves the plane
cubic $C+tQ_3(X,Y,Z,tL)$ with origin $(1:1:0)$. The checker reconstructs
points on the cubic from 15 lines and four conics and selects the 17
indicated by the stored indices. It takes the third intersection of the
tangent at the origin and uses its tangent to make a projective frame.
In this frame the quadratic substitution $(X^2,YZ,XZ)$ cancels a factor
$X^2Z$ and gives a Weierstrass cubic after rescaling. This substitution
is invertible on the torus. The final change of Weierstrass coordinates
uses $(-6,15,-3,-108)$. The resulting equation

$$
 y^2+xy+y=x^3+x^2+a_4(t)x+a_6(t)
$$

and each of the 17 section coordinates agree exactly with the saved model.
On the original quartic the parameter can be recovered as $W/L$ on the
open set $L\ne0$.

## Generic and specialized ranks

The short equation has degrees $(8,12)$ and squarefree discriminant of
degree 24. Its minimal elliptic surface over the projective line has
fundamental line bundle $\mathcal O(2)$, hence is K3. Infinity is smooth,
and each singular fibre is irreducible nodal. In particular there are no
fibre correction terms in the [Shioda pairing](https://arxiv.org/pdf/0907.0298)
(Schütt–Shioda, Corollary 6.13, Theorem 11.5 and §11.8).

For a nonzero section $P$ with reduced short coordinate $x(P)=N/D$,

$$
 h(P)=4+2(P\cdot O)=\max(\deg N,4+\deg D).
$$

Indeed the finite poles of $x$ count twice the intersection multiplicities
with the zero section. At infinity use $t^{-4}x$ instead. Polarizing with
$h(P-Q)$ gives the stored positive definite integral Gram matrix $G$ of
determinant 1092. The same formula rules out torsion. Any proper integral
overlattice of the same rank would have index two since the square of the
index divides $1092=4\cdot3\cdot7\cdot13$. Its new coset would be represented
by half the nonzero vector in the one-dimensional radical modulo two.
The chosen lift has half-vector norm 45, impossible in an even lattice.

The fibre, zero section and 17 independent sections give 19 rational divisor
classes. The checker verifies good reduction by the same discriminant tests
and counts all fibres, including infinity, over two fields per prime.

| $p$ | $\#X(\mathbb F_p)$ | $\#X(\mathbb F_{p^2})$ | $a$ | $a^2-4p^2$ |
| ---: | ---: | ---: | ---: | ---: |
| 149 | 24,636 | 493,345,524 | −248 | −27,300 |
| 151 | 25,276 | 520,355,556 | −244 | −31,668 |

After removing the 19 known classes the orthogonal complement in degree two
has dimension three. By duality its eigenvalues have the form
$\epsilon p,\alpha,\beta$ with $\epsilon=\pm1$ and $\alpha\beta=p^2$.
Put $s_i=\#X(\mathbb F_{p^i})-1-p^{2i}-19p^i$ by the trace formula.
Then $s_2=s_1^2-2\epsilon p s_1$, forcing $\epsilon=-1$ in both rows and
$a=\alpha+\beta=s_1+p$. Since $a/p$ is rational and nonintegral, the
normalized quadratic roots cannot be roots of unity.

Over $\mathbb F_{p^2}$ precisely 20 eigenvalues are $p^2$. The
[Tate theorem for K3 surfaces](https://arxiv.org/pdf/1301.6326v3)
(Madapusi Pera, Theorem 1) applies in both odd characteristics. The
[Artin–Tate formula and two-prime test](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Computeralgebra/Publications-elsenhans/det2m_r3.pdf)
(Elsenhans–Jahnel, §1, especially 1.7–1.8) give signed discriminant class
$a^2-4p^2$. Indeed the remaining factors at $p^2$ multiply to
$p^2(4p^2-a^2)$, the Brauer group has square order and the lattice has
signature $(1,19)$. A geometric rank of 20 in characteristic zero would
specialize with finite index in both lattices. Their discriminant ratio is
$29/25$, a nonsquare. Thus the geometric Picard rank is 19. Shioda–Tate
and the index obstruction prove that the 17 rational sections form a full
geometric basis.

At zero the specialized equation agrees literally with the stored ICARM
equation. For each of 31 good primes through 733 with group order $2m$,
$m$ odd, reduction followed by multiplication by $m$ maps into a group
of order two. On the displayed points these rows have rank 31 over
$\mathbb F_2$. Good reduction of odd order at 727 rules out rational
2-torsion. Consequently an integral relation could be divided by two
until a coefficient was odd, contradicting the row rank. This proves a
lower bound of 31. The checker also verifies the 17 specialized columns
by rational addition. Their Smith factors are all one, proving primitivity
inside the displayed subgroup. The exact fibre rank is undetermined here.

## Projection and point certificates

Project from $(1:1:0:0)$ by writing $(X,Y,Z,W)=(u+a,u,b,c)$. The quartic
becomes $Qu^2+Gu+H$, with ternary coefficients of degrees 2, 3 and 4.
The nondegenerate quadratic part gives an ordinary double point. In the
coordinates $(a,b,c)^t=M z$ of [plane.json](plane.json) one has

$$
 G^2-4QH=r^2 S(z),\qquad (2Qu+G)^2=r^2 S(z)
$$

on the quartic, for a nonzero rational $r$. The inverse is
$u=(rY-G)/(2Q)$ for $Y^2=S(z)$ and $Q\ne0$. The matrix $M$ was obtained
by using projected lines as a frame, changing the integral lattice at
small primes and reducing its basis. The checker only needs its exact
value. The three affine charts of the gradient ideal give one reduced
singularity, $(40:-7:5)$. A general line through it has a double branch
root and cannot give a smooth genus two section.

[check_plane.py](check_plane.py) checks 23 square line restrictions and
all 544 distinct smooth conics in [conics.jsonl](conics.jsonl). Each has
$S=g^2+qh$ with $\deg(q,g,h)=(2,3,4)$ respectively. Coefficients of
degree $d$ follow $z_0^{d-i}z_1^{i-j}z_2^j$ with $0\le j\le i\le d$,
$i$ outermost. These lists need not exhaust the split curves.

For every pair of retained conics [pair.py](pair.py) eliminates $z_0$.
In the chart $z_2=1$ write the equations as $ax^2+bx+c, dx^2+ex+f$
with coefficients in $\mathbb Q[z_1]$ and $ad\ne0$. Set $k=ae-db$,
$h=af-dc$. Then $kx+h=0$ and $ah^2-bhk+ck^2=0$. Factor the latter
polynomial, solving the original quadratic when $k=h=0$. A missing
leading term triggers the separate test at infinity. The point
$(1:0:0)$ lies on none of these conics.

There are 77,996 distinct rational intersections. The node lies on
187 conics, 15 other points lie on three each, and 77,980 lie on two.
The 15 triple crossings determine 105 distinct lines avoiding the node.
Thus the three-crossing rule of the [earlier search](../genus-two-conic-search/README.md)
selects no line from these conics. We tested all 105 secants through
two triple crossings instead.

| Selection | Sections | Best through the first search and cubic interpolation | Best after deeper searches |
| --- | ---: | ---: | ---: |
| Two triple crossings | 105 | 62 | 62 |
| Surface point incidences | 19,016 | 88 | 94 |

For the second row, `k3pts` returned 35,268 primitive plane points of
height at most 8,000 off the 23 lines. We used `k3inc` to select lines
of height at most 400 containing at least three such points and avoided
the node. Each section uses a reduced integral line basis $U,V$ with
$S(xU+V)=f(x)$. Seeds include rational intersections with the 23 lines
and 544 conics, and the direct `g2rp` search to x-height 3,000. We used
`cubic` with up to 30 passes. All 105 secants and the 25 other sections
with at least 76 points were searched again at height 100,000. Six with
at least 88 were retested at 500,000. The height thresholds limit the
direct search only.

[sections.jsonl](sections.jsonl) records the 130 deeper tests. For each
primitive pair $(x,z)$, the checker verifies the exact integer square
$\sum f_i x^i z^{6-i}$, counting both signs unless the root is zero. It
also verifies smoothness and the line restriction. The two leaders on
$(5,25,-44)$ and $(9,5,-64)$ have 47 projective x-values each and 66
and 57 points respectively at good reduction modulo 43. The counts
distinguish them over $\mathbb Q$. These are finite lower bounds. No
upper bound on rational points or on other presentations of X1092 follows.

## Reproduction

From this directory use SageMath 10.9 with assertions enabled.

```sh
sage -python pencil.py
sage -python rank.py
sage -python check_plane.py
```

To regenerate the search use a fresh directory, Ubuntu 24.04, Python 3.12
with NumPy, GCC 13, GMP and the same SageMath. Set `UPSTREAM` to the
[Sutherland source checkout](https://github.com/AndrewVSutherland2/g2ratpoints738/tree/32f1f72184c6c84ee92a78f1b0ff618f037f2d68).
The script checks its inputs against the [shared pins](../genus-two-conic-search/upstream.blobs).

```sh
bash replay.sh "$UPSTREAM" ../../../.scratch/replay-x1092 10
```

[split.py](split.py) lifts line restrictions. The shared conic sieve and
node-aware lift use 105 digits at each of 31, 37, 41, 43, 47, 53, 59 and
61. Degenerate reductions, rank failures and reconstruction can lose
candidates. [search.py](search.py) performs the two searches and
[pack.py](pack.py) retains the exact certificates. The scripts compare
both regenerated JSONL files byte for byte. All checks are internal.
