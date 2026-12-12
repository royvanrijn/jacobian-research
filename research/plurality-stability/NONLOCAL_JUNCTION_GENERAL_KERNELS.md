# The $120^\circ$ junction minimizes every monotone radial nonlocal perimeter

Two existing notes prove that the planar $120^\circ$ tripod $Y$ strictly
minimizes a nonlocal cut under finite-area changes. The proof has two
steps: a rearrangement along parallel lines, and a scalar sign calibration
on the resulting separated labellings.
[The Euclidean junction note](EUCLIDEAN_THREE_CELL_JUNCTION.md#strict-comparison-by-fiber-rearrangement)
does this for the unit Gaussian kernel.
[The two-block note](TWO_BLOCK_SIMPLEX_JUNCTION.md#one-ordered-block-by-euclidean-fiber-rearrangement)
extends the rearrangement to integrable radial nonincreasing kernels that
are positive almost everywhere and have a finite first moment, and
[its calibration](TWO_BLOCK_SIMPLEX_JUNCTION.md#weyl-symmetric-kernels) on
separated labellings also covers singular kernels with
$\int\min(1,|z|)k(z)\,dz<\infty$.

This note removes the integrability, moment and positivity hypotheses from
the unrestricted comparison and records what follows for nonlocal
perimeters of clusters.

- The tripod $Y$ and its cylinders $Y\times\mathbb R^{n-2}$ minimize the cut
  of every radial nonincreasing kernel under bounded changes (Theorem 1).
  When the kernel is positive and the cut of $Y$ is finite, no other
  labelling attains the minimum (Theorem 2).
- For the kernels $|z|^{-(n+s)}$ this makes the $120^\circ$ cone a local
  minimizer of the fractional perimeter of clusters, and the unique
  solution of its Dirichlet problem, for every $s\in(0,1)$. Cesaroni and
  Novaga obtain local minimality for $s$ close to $1$ and leave the full
  range open (Corollary 3).
- In the plane, with two equal weights, the stationary three-sector cone
  of the weighted fractional perimeter is the unique minimizer among
  three-phase competitors, for every $s$ (Theorem 4).
- A planar cone with four or more sectors and pairwise different labels is
  not a local minimizer, for every $s$. The proof is an explicit
  competitor, in which the narrowest sector retreats along its bisector.
  Among the cones whose phases are single sectors, the local minimizers
  are therefore exactly the half-planes and the $120^\circ$ cones
  (Theorem 5 and Corollary 6). Cones with a phase made of several sectors
  are covered only in part.
- The comparison for the tetrahedral cone with one separated pair of cells
  extends to every radial nonincreasing kernel. Its unrestricted minimality
  stays open.
- For the Gaussian measure with volume constraints, no affine lower bound
  on separated labellings certifies the simplex at any correlation
  (Proposition 7), and the comparison of two fibers used in Step 1 fails
  for correlations close to $1$ (Proposition 8). These results therefore
  do not extend the range of correlations in the three-cell plurality
  theorem.

The searches listed under [Comparison with the literature](#comparison-with-the-literature)
found no statement of Corollary 3, Theorem 4 or Corollary 6 for all $s$.
That is a report of what was searched, not a proof of novelty.

## Setting and statements

Let $n\ge2$ and write points of $\mathbb R^n$ as $p=(s,x,z)$ with
$s,x\in\mathbb R$ and $z\in\mathbb R^{n-2}$; for $n=2$ there is no $z$. Put
$\zeta=(s,z)\in\mathbb R^{n-1}$, so that $\zeta$ indexes the lines parallel to
the $x$-axis, called fibers. A labelling is a measurable map $U$ from
$\mathbb R^n$ to a finite set, with cells $U_i=\{U=i\}$. Let

\[
 g(p)=-s-\frac{|x|}{\sqrt3},\qquad
 Y_M=\{g>0\},\quad Y_A=\{g<0,\ x<0\},\quad Y_B=\{g<0,\ x>0\}.
\]

For $n=2$ these are three sectors of opening $120^\circ$. The ray between
$A$ and $B$ is $\{x=0,\ s>0\}$, and $M$ is bounded by the two rays
$\{g=0\}$. For $n\ge3$ the labelling $Y$ is the cylinder over the planar
tripod.

A kernel is a measurable $K:\mathbb R^n\to[0,\infty]$. For a measurable set
$\Omega$ the cut of $U$ relative to $\Omega$ counts ordered pairs,

\[
 P_K(U;\Omega)=\iint_{(p,q)\notin\Omega^c\times\Omega^c}
     K(p-q)\,1_{\{U(p)\ne U(q)\}}\,dp\,dq\ \in[0,\infty].
 \tag{GK1}
\]

For $K_s(z)=|z|^{-(n+s)}$ this is the fractional perimeter $P_s(U;\Omega)$ of
a cluster in (1)–(2) of Cesaroni–Novaga: a pair with labels $i\ne j$ is
counted once in the perimeter of $U_i$ and once in that of $U_j$. If $U=V$
outside $\Omega$ and $\Omega\subseteq\Omega'$, the pairs counted for
$\Omega'$ and not for $\Omega$ have both points outside $\Omega$ and
contribute the same amount to both cuts. When that amount is finite,
$P_K(U;\Omega')-P_K(V;\Omega')=P_K(U;\Omega)-P_K(V;\Omega)$. When
$K\in L^1$ and $|\{U\ne V\}|<\infty$ the relative cut

\[
 J_K(U,V)=\iint K(p-q)\big(1_{\{U(p)\ne U(q)\}}-1_{\{V(p)\ne V(q)\}}\big)\,dp\,dq
 \tag{GK2}
\]

converges absolutely, because the integrand vanishes unless $p$ or $q$ lies
in $\{U\ne V\}$. It equals $P_K(U;\Omega)-P_K(V;\Omega)$ whenever $U=V$
outside a bounded $\Omega$. Write $J_K(U)=J_K(U,Y)$.

**Theorem 1 (minimality).** Let $K(z)=\kappa(|z|)$ with
$\kappa:(0,\infty)\to[0,\infty]$ nonincreasing.

1. If $\Omega$ is bounded and $U$ is a labelling with $U=Y$ outside $\Omega$,
   then $P_K(U;\Omega)\ge P_K(Y;\Omega)$.
2. If $K\in L^1$ and $|\{U\ne Y\}|<\infty$, then $J_K(U)\ge0$.

The labelling $U$ may use labels other than $A,M,B$.

**Theorem 2 (uniqueness).** Suppose in addition that $\kappa>0$ on
$(0,\infty)$. In case 1, if $P_K(U;\Omega)\le P_K(Y;\Omega)<\infty$ then
$U=Y$ almost everywhere. In case 2, if $J_K(U)\le0$ then $U=Y$ almost
everywhere.

The finiteness $P_K(Y;\Omega)<\infty$ for bounded $\Omega$ holds for instance
when $\int\min(1,|z|)K(z)\,dz<\infty$: the points of $\Omega$ within distance
$t$ of the interfaces of $Y$ have measure at most $C_\Omega\min(1,t)$.

**Hypotheses used.** The proof uses the following properties of $K$, stated
for $n=2$.

- (K1) $K\ge0$ and $K(-z)=K(z)$.
- (K2) For every $s$, the function $x\mapsto K(s,x)$ is even and
  nonincreasing in $|x|$.
- (K3) $K\circ R=K$ for the reflections $R$ across the two lines through the
  origin parallel to the rays $\{g=0\}$.

They hold for $K=f\circ N$ whenever $f$ is nonincreasing and $N$ is a norm
invariant under the three reflections fixing the rays of $Y$. Then
$N(s,\cdot)$ is even and convex, hence nondecreasing in $|x|$. Theorem 1,
and Theorem 2 when $f>0$, hold for these kernels with the same proof, the
balls in
[the reduction](#reduction-to-indicator-kernels) being replaced by the
balls of $N$. The proof of Theorem 2 uses only that the section of such a
ball along a fiber is a centered interval whose length tends to infinity
with the radius.

**Corollary 3 (fractional perimeters).** Let $n\ge2$, $s\in(0,1)$ and
$K_s(z)=|z|^{-(n+s)}$.

1. $Y$ is a local minimizer of $P_s$ among $k$-clusters for every $k\ge3$,
   in the sense of Definition 3.1 of Cesaroni–Novaga: every cluster $F$ with
   $F_i\setminus B=Y_i\setminus B$ for a ball $B$ has
   $P_s(F;B)\ge P_s(Y;B)$.
2. Equality forces $F=Y$. For every bounded open $\Omega$, the cluster $Y$
   is therefore the unique solution of the Dirichlet problem (6) of
   Cesaroni–Novaga with unit weights and exterior datum
   $Y\setminus\Omega$.
3. Let $n=2$. A cone with three sectors is a local minimizer of $P_s$ if
   and only if its three angles equal $2\pi/3$, for every $s\in(0,1)$.
   Sufficiency is item 1. Necessity is
   [Corollary 6](#cones-with-four-or-more-sectors), which gives an explicit
   competitor. Their Lemma 3.2 shows in addition that the $120^\circ$ cone
   is the only stationary cone with three half-lines.

[Cesaroni–Novaga, arXiv:1910.03429v3, (1)–(2), Definition 3.1, Lemma 3.2, Proposition 3.3, Theorem 3.4, Remarks 3.5–3.6](https://arxiv.org/pdf/1910.03429)

Theorem 3.4 there states that for $s>s_0$ the locally minimizing cones are
exactly the half-planes and the $120^\circ$ cones. Remark 3.5 leaves open
whether this holds for all $s$ and conjectures that it does. Corollary 3
and [Corollary 6](#cones-with-four-or-more-sectors) prove it for every $s$
among the cones whose phases are single sectors. Definition 2.4 there lets
a phase of a cone consist of several sectors, and such cones with at least
three phases are excluded here only in part.

Proposition 3.3 there shows, for $s>s_0$, that the Dirichlet minimizer
with tripod datum has a singular point, and Remark 3.6 notes that several
singular points are not excluded. Item 2 identifies the minimizer for
every $s$. Theorem 2.6 there, following Colombo and Maggi, bounds the
Hausdorff dimension of the singular set of a solution of the Dirichlet
problem in $\mathbb R^n$ by $n-2$. The singular set of
$Y\times\mathbb R^{n-2}$ is $\{s=x=0\}$, so by item 2 this bound is
attained for every $s\in(0,1)$ and every $n\ge2$.

## Reduction to indicator kernels

For radial nonincreasing $K$ and $t>0$ the set $\{K>t\}$ is a centered ball
$B_{r(t)}$ up to a null set, and $K=\int_0^\infty 1_{\{K>t\}}\,dt$. By
Tonelli's theorem

\[
 P_K(U;\Omega)=\int_0^\infty P_{1_{B_{r(t)}}}(U;\Omega)\,dt,
 \tag{GK-L}
\]

and likewise for $J_K$ when $K\in L^1$. A layer with $r(t)=\infty$ has
kernel $1$, and its cut is infinite for every labelling that equals $Y$
outside a bounded set $\Omega$ of positive measure, so it satisfies the
inequality of case 1. For the other layers $1_{B_r}\in L^1$ and both cuts
are finite. It therefore suffices to prove
$J_K(U)\ge0$ for $K=1_{B_r}$ and labellings with values in $\{A,M,B\}$ and
$|\{U\ne Y\}|<\infty$. Other labels are removed first: replacing every
label outside $\{A,M,B\}$ by $A$ does not increase
$1_{\{U(p)\ne U(q)\}}$ and keeps $U=Y$ where it held.

## Step 1: rearrangement along the fibers

This step restates (J11)–(J13) of the Euclidean junction note for a
general kernel. Write $K(\zeta,h)$ for the value of $K$ at the point with
$(s,z)=\zeta$ and $x=h$. Let $K$ be bounded with bounded support, and let
$h\mapsto K(\zeta,h)$ be even and nonincreasing in $|h|$ for every
$\zeta\in\mathbb R^{n-1}$. Let $U$ have values in $\{A,M,B\}$ and
$|\{U\ne Y\}|<\infty$.

The fiber of $Y$ at $\zeta=(s,z)$ carries $A$ on $(-\infty,-\ell_s)$, $M$ on
$(-\ell_s,\ell_s)$ and $B$ on $(\ell_s,\infty)$, where
$\ell_s=\sqrt3\max(-s,0)$. For almost every $\zeta$ the differences
$1_{U_i}(\zeta,\cdot)-1_{Y_i}(\zeta,\cdot)$ are integrable. Define

\[
 a_\zeta=-\ell_s+\int(1_{U_A}-1_{Y_A})(\zeta,x)\,dx,\qquad
 b_\zeta=\ell_s-\int(1_{U_B}-1_{Y_B})(\zeta,x)\,dx,\qquad
 m_\zeta=b_\zeta-a_\zeta.
\]

The three indicators sum to one, so $m_\zeta$ is the length of the $M$ part
of the fiber and $m_\zeta\ge0$. Let $U^*$ carry $A$ on
$(-\infty,-m_\zeta/2)$, $M$ on $(-m_\zeta/2,m_\zeta/2)$ and $B$ on
$(m_\zeta/2,\infty)$ on the fiber at $\zeta$. Then
$|\{U^*\ne Y\}|=\int|m_\zeta-2\ell_s|\,d\zeta\le|\{U\ne Y\}|$.

Fix two fibers $\zeta,\zeta'$ and put $k(h)=K(\zeta-\zeta',h)$. Since
$1_{\{U(p)\ne U(q)\}}=\frac12\sum_i|1_{U_i}(p)-1_{U_i}(q)|$, the interaction
of the two fibers is

\[
 C_{\zeta\zeta'}(U)=\iint k(x-x')1_{\{U(\zeta,x)\ne U(\zeta',x')\}}\,dx\,dx'
   =\frac12\sum_{i}\int k(h)D_i(h)\,dh,\qquad
 D_i(h)=\int\big|1_{U_i}(\zeta,x)-1_{U_i}(\zeta',x-h)\big|\,dx .
\]

It is finite, because $k$ is bounded with bounded support and both fibers
differ from half-lines and an interval on sets of finite length.

*The half-line labels.* The function $1_{U_A}(\zeta,\cdot)$ differs from
$1_{(-\infty,a_\zeta)}$ by an integrable function of integral zero, by the
definition of $a_\zeta$. The same holds for the translated second fiber and
$(-\infty,a_{\zeta'}+h)$. Taking the absolute value of the integral gives

\[
 D_A(h)\ \ge\ |a_\zeta-a_{\zeta'}-h|,\qquad
 D_B(h)\ \ge\ |b_\zeta-b_{\zeta'}-h|,
 \tag{GK3}
\]

with equality when the two fibers of that label are half-lines. Let
$F(c)=\int k(h)|c-h|\,dh$. It is convex, and even because $k$ is even.
Hence

\[
 F(a_\zeta-a_{\zeta'})+F(b_\zeta-b_{\zeta'})
   =F(a_{\zeta'}-a_\zeta)+F(b_\zeta-b_{\zeta'})
   \ \ge\ 2F\big(\tfrac12(m_\zeta-m_{\zeta'})\big).
 \tag{GK4}
\]

*The middle label.* Here
$\int kD_M=\|k\|_1(m_\zeta+m_{\zeta'})-2\iint k(x-x')1_{U_M}(\zeta,x)1_{U_M}(\zeta',x')\,dx\,dx'$.
The kernel $k$ is its own symmetric decreasing rearrangement, so the
one-dimensional Riesz inequality bounds the double integral by its value
for the centered intervals of lengths $m_\zeta$ and $m_{\zeta'}$:

\[
 \int k\,D_M\ \ge\ \|k\|_1(m_\zeta+m_{\zeta'})
   -2\iint k(x-x')\,1_{\{|x|<m_\zeta/2\}}1_{\{|x'|<m_{\zeta'}/2\}}\,dx\,dx'.
 \tag{GK5}
\]

[Riesz rearrangement, as stated in Burchard–Hajaiej, (1.2)](https://arxiv.org/pdf/math/0506336)

For $U^*$ equality holds in (GK3), its thresholds satisfy
$a^*_\zeta-a^*_{\zeta'}=-\frac12(m_\zeta-m_{\zeta'})=-(b^*_\zeta-b^*_{\zeta'})$,
and its middle term is the right side of (GK5). Therefore
$C_{\zeta\zeta'}(U)\ge C_{\zeta\zeta'}(U^*)$ for almost every pair of fibers.
By Fubini's theorem in (GK2),
$J_K(U)=\iint\big(C_{\zeta\zeta'}(U)-C_{\zeta\zeta'}(Y)\big)\,d\zeta\,d\zeta'$
with absolute convergence, and the same for $U^*$. Subtracting,

\[
 J_K(U)\ \ge\ J_K(U^*).
\]

Monotonicity of the kernel enters only in (GK5).

## Step 2: separated labellings and the sign calibration

Call a labelling with values in $\{A,M,B\}$ *separated* if
$U_A\subseteq\{x<0\}$ and $U_B\subseteq\{x>0\}$ up to null sets. The
rearranged $U^*$ is separated. The computation below is the one in (J10)
and in (BC2)–(BC6) of the two-block note, written on the whole space
without folding. It is repeated because Theorem 4 changes one term of it.

Let $K\in L^1$ be radial, with no monotonicity assumed, and let $U$ be
separated with $|\{U\ne Y\}|<\infty$.
Put $u=1_{U_M}$, $u_Y=1_{Y_M}=1_{\{g>0\}}$, $v=u-u_Y$ and
$\chi(p,q)=1_{\{x_px_q<0\}}$. Two points with labels in $\{A,B\}$ differ
exactly when they lie on opposite sides of $\{x=0\}$, and
$(1-u)(1-u')=1-\frac12(u+u')-\frac12|u-u'|$ for $u,u'\in\{0,1\}$. Hence

\[
 1_{\{U(p)\ne U(q)\}}=\Big(1-\frac{\chi}{2}\Big)|u(p)-u(q)|
     +\chi\Big(1-\frac{u(p)+u(q)}2\Big).
 \tag{GK6}
\]

Subtract the same identity for $Y$. With
$K_\sharp(p,q)=K(p-q)(1-\chi(p,q)/2)\ge0$ and
$W(p)=\int K(p-q)\chi(p,q)\,dq$,

\[
 J_K(U)=\iint K_\sharp(p,q)\big(|u(p)-u(q)|-|u_Y(p)-u_Y(q)|\big)\,dp\,dq
        -\int v(p)W(p)\,dp .
\]

Let $\sigma(p,q)=\operatorname{sgn}(g(p)-g(q))$ and let
$I=\{(p,q):u(p)=1,\ u(q)=0,\ g(p)<g(q)\}$ be the set of pairs whose order
under $g$ is inverted by $u$. The level sets of $g$ are null, so for almost
every pair

\[
 |u(p)-u(q)|-|u_Y(p)-u_Y(q)|=\sigma(p,q)\big(v(p)-v(q)\big)+2\cdot1_I(p,q)+2\cdot1_I(q,p).
\]

Indeed $|u_Y(p)-u_Y(q)|=\sigma(u_Y(p)-u_Y(q))$, and
$|u(p)-u(q)|-\sigma(u(p)-u(q))$ equals $2$ on inverted pairs and $0$
otherwise. Integrating against the symmetric kernel $K_\sharp$ and using
the antisymmetry of $\sigma$,

\[
 J_K(U)=\int v(p)\big(2\Theta(p)-W(p)\big)\,dp+4\iint K_\sharp\,1_I\,dp\,dq,
 \qquad \Theta(p)=\int K_\sharp(p,q)\sigma(p,q)\,dq .
\]

*The tie identity.* Fix $p$ with $x_p>0$ and put $c=g(p)$. The set
$M_c=\{g>c\}$ is the cell $Y_M$ translated by $-c$ along the $s$-axis. Let
$B_c=\{g<c,\ x>0\}$ be the corresponding cell of the translated tripod, and
write $\mathfrak m(S)=\int_SK(p-q)\,dq$. Since
$\sigma(p,q)=1-2\cdot1_{M_c}(q)$ almost everywhere and
$\chi(p,q)=1_{\{x_q<0\}}$, expanding the product gives

\[
 2\Theta(p)-W(p)=2\big(\mathfrak m(B_c)-\mathfrak m(M_c)\big).
\]

The point $p$ lies on the common face of $M_c$ and $B_c$. The reflection
across the hyperplane containing that face fixes $p$, exchanges $M_c$ and
$B_c$ because the three cells are congruent with dihedral angle
$120^\circ$, and preserves $K(p-\cdot)$ because $K$ is radial. Therefore
$\mathfrak m(B_c)=\mathfrak m(M_c)$. The case $x_p<0$ is symmetric. This
proves the slack identity

\[
 J_K(U)=4\iint K(p-q)\Big(1-\frac{\chi(p,q)}2\Big)1_I(p,q)\,dp\,dq\ \ge\ 0
 \qquad\text{for separated }U .
 \tag{GK7}
\]

By monotone approximation with $\min(K,j)1_{\{|z|<j\}}$, separated
labellings therefore satisfy case 1 of Theorem 1 for every radial
$K\ge0$. This is the sign calibration of Pagliari and Cabré for
half-spaces, applied to the scalar problem left by Step 1. It is not a
paired calibration of the cluster.
[Pagliari, arXiv:1905.00623, Theorem 2.3 and Lemma 2.4](https://arxiv.org/pdf/1905.00623)
[Cabré, arXiv:1905.10790](https://arxiv.org/pdf/1905.10790)

*Proof of Theorem 1.* For $K=1_{B_r}$, Steps 1 and 2 give
$J_K(U)\ge J_K(U^*)\ge0$. Integrating over $t$ in (GK-L) proves both
cases.

## Proof of Theorem 2

Assume equality, and first let $U$ have values in $\{A,M,B\}$. The layers
in (GK-L) have nonnegative relative cut and integrate to zero, so
$J_{1_{B_r}}(U)=0$ for $r=r(t)$ and almost every $t$. The radii are finite
because $P_K(Y;\Omega)<\infty$ in case 1 and $K\in L^1$ in case 2.
Since $\kappa>0$, the radii $r(t)$ are unbounded as $t\downarrow0$. Choose
$r_j\uparrow\infty$ with $J_{1_{B_{r_j}}}(U)=0$. Then for every $j$ both
$J_{1_{B_{r_j}}}(U^*)=0$ and $J_{1_{B_{r_j}}}(U)=J_{1_{B_{r_j}}}(U^*)$.

*The rearranged labelling is $Y$.* By (GK7) the inverted pairs of $u^*$ at
distance less than $r_j$ form a null set for every $j$, so the set of all
inverted pairs is null. Thus
$\operatorname{ess\,sup}_{\{u^*=0\}}g\le\operatorname{ess\,inf}_{\{u^*=1\}}g$,
and $u^*=1_{\{g>c\}}$ for some $c$. A nonzero shift changes infinite
measure, so $c=0$ and $m_\zeta=2\ell_s$ for almost every $\zeta$.

*The fibers are half-lines.* For the kernel $1_{B_{r_j}}$ and fibers at
distance $\tau<r_j$, the fiber kernel is $k=1_{(-\rho_j,\rho_j)}$ with
$\rho_j^2=r_j^2-\tau^2$, and $F(c)=\rho_j^2+c^2$ for $|c|\le\rho_j$, which is
strictly convex there. Equality in Step 1 for every $j$ gives, for almost
every pair $\zeta,\zeta'$, equality in (GK3) for almost every
$|h|<\rho_j$ and equality in (GK4), for every $j$ with $r_j>\tau$. Since
$\rho_j\to\infty$, equality in (GK3) holds for almost every
$h\in\mathbb R$, and equality in (GK4) with
$\rho_j>\max(|a_\zeta-a_{\zeta'}|,|b_\zeta-b_{\zeta'}|)$ gives
$a_\zeta+b_\zeta=a_{\zeta'}+b_{\zeta'}$. The function $(a_\zeta+b_\zeta)/2$
is therefore almost everywhere constant. Its absolute value is at most the
length of $\{U\ne Y\}$ on the fiber, so it is integrable and the constant is
zero. With $m_\zeta=2\ell_s$ this gives $a_\zeta=-\ell_s$ and
$b_\zeta=\ell_s$.

Equality in (GK3) for $A$ means that the integrand has a constant sign.
With $d=a_\zeta-a_{\zeta'}$, for almost every $h<d<h'$,

\[
 1_{U_A}(\zeta',x-h)\ \le\ 1_{U_A}(\zeta,x)\ \le\ 1_{U_A}(\zeta',x-h')
 \qquad\text{for almost every }x .
\]

So $f=1_{U_A}(\zeta',\cdot)$ satisfies $f(y+\delta)\le f(y)$ for almost
every $y$, first for almost every $\delta>0$ and then for every $\delta>0$
by continuity of translations in $L^1_{\rm loc}$. Its mollifications are
nonincreasing, so $f$ is almost everywhere the indicator of a left
half-line, which must be $(-\infty,a_{\zeta'})$. The same argument gives
the right half-line $(b_{\zeta'},\infty)$ for $B$. Hence $U=Y$ on almost
every fiber.

*Other labels.* For a general $U$ let $\tilde U$ be $U$ with all other
labels replaced by $A$. Its cut is at most that of $U$, so equality holds
for $\tilde U$ and $\tilde U=Y$ by the above. Hence
$E=\{U\notin\{A,M,B\}\}$ lies in $Y_A$. The pairs in $E\times(Y_A\setminus E)$ are cut by $U$ and not by
$\tilde U$. Since $K>0$, the cut of $U$ exceeds that of $Y$ unless $E$ is
null.

## Two equal weights

For weights $c_A,c_M,c_B>0$ the weighted fractional perimeter (15) of
Cesaroni–Novaga is (GK1) with $1_{\{U(p)\ne U(q)\}}$ replaced by
$\frac12\sum_ic_i|1_{U_i}(p)-1_{U_i}(q)|$. Take $n=2$ and $c_A=c_B$. Their
Lemma 4.1 gives a unique stationary $3$-cone. Its angles are less than
$\pi$ and are determined by the weights, so the cells $A$ and $B$ have
equal angles and after a rotation the cone is

\[
 Y^c_M=\{g_\varphi>0\},\quad Y^c_A=\{g_\varphi<0,\ x<0\},\quad
 Y^c_B=\{g_\varphi<0,\ x>0\},\qquad g_\varphi(p)=-s-|x|\cot\varphi,
\]

for some $\varphi\in(0,\pi/2)$. Its stationarity condition (16) on the ray
between $M$ and $B$ reads, as a principal value at any point $p\ne0$ of
that ray,

\[
 \mathrm{p.v.}\!\int K_s(p-q)\Big((c_M+c_A)\big(1_{Y^c_B}-1_{Y^c_M}\big)(q)
     +(c_M-c_A)1_{Y^c_A}(q)\Big)\,dq=0 .
 \tag{GK8}
\]

[Cesaroni–Novaga, arXiv:1910.03429v3, (15)–(16), Lemma 4.1 and Proposition 4.3](https://arxiv.org/pdf/1910.03429)

**Theorem 4.** Let $s\in(0,1)$, $c_A=c_B>0$ and $c_M>0$. For every bounded
$\Omega$ and every labelling $U$ with values in $\{A,M,B\}$ and $U=Y^c$
outside $\Omega$, the weighted fractional perimeter satisfies
$P_{s,c}(U;\Omega)\ge P_{s,c}(Y^c;\Omega)$, with equality only for $U=Y^c$
almost everywhere.

Proposition 4.3 there states, for $s>s_0(c)$, that among $2$-cones and
$3$-cones the local minimizers are the half-planes and the stationary cone.
When two weights are equal, Theorem 4 supplies the minimality of the
stationary cone among $3$-clusters for every $s$. The necessity statements
in that proposition do not involve $s_0$. They rest on the stationarity of
minimizing cones, which that paper asserts in the proof of its
Theorem 2.6: a minimizing cone with three half-lines is then the cone of
Lemma 4.1, and a minimizing $2$-cone minimizes the fractional perimeter of
one set, hence is a half-plane. Whether a half-plane stays minimizing when
a third phase with its own weight may be inserted is not treated here.

*Proof.* Step 1 applies with the three terms weighted by $c_A,c_M,c_B$.
The fibers of $Y^c$ have the same form with
$\ell_s=\tan\varphi\max(-s,0)$, and (GK4) uses $c_A=c_B$. With the layers
of (GK-L) this gives $P_{s,c}(U;\Omega')\ge P_{s,c}(U^*;\Omega')$ for a
bounded $\Omega'$ containing $\Omega$ and $\{U^*\ne Y^c\}$.

For Step 2 use the radial kernel $K^\varepsilon=K_s1_{\{|z|>\varepsilon\}}$,
which is integrable. A pair in $\{A,B\}$ on opposite sides costs $c_A$ and
a pair with exactly one point in $M$ costs $\frac12(c_A+c_M)$. The
computation of Step 2 with
$K_\sharp=\frac12K^\varepsilon\,(c_M+c_A(1-\chi))\ge0$ and $g_\varphi$ in
place of $g$ gives

\[
 J_{K^\varepsilon,c}(U^*)=\int v(p)\,e_\varepsilon(p)\,dp
    +4\iint K_\sharp\,1_I\,dp\,dq ,
\]

where, for $x_p>0$ and $c=g_\varphi(p)$, the function $e_\varepsilon(p)$ is
the integral in (GK8) for the translated cone, taken over
$\{|p-q|>\varepsilon\}$. The point $p$ lies on the ray between the
translated cells $M_c$ and $B_c$, at distance $x_p/\sin\varphi$ from the
vertex. If $\varepsilon<c_0x_p$, with $c_0>0$ depending on $\varphi$ only,
the disc of radius $\varepsilon$ about $p$ meets only these two cells and
is bisected by the ray. The part of (GK8) inside the disc then vanishes by
reflection, so $e_\varepsilon(p)=0$ by (GK8) and homogeneity. For the
remaining points $|e_\varepsilon|\le C\varepsilon^{-s}$. Since $v$ is
bounded with bounded support,

\[
 \Big|\int v\,e_\varepsilon\Big|\le C\varepsilon^{-s}\,
   \big|\{p\in\operatorname{supp}v:\ |x_p|\le\varepsilon/c_0\}\big|
   \le C'\varepsilon^{1-s}\longrightarrow0 .
\]

By monotone convergence $P_{K^\varepsilon,c}\uparrow P_{s,c}$ on both
labellings, and $P_{s,c}(Y^c;\Omega')<\infty$. Hence

\[
 P_{s,c}(U^*;\Omega')-P_{s,c}(Y^c;\Omega')
   =4\iint \tfrac12K_s(p-q)\big(c_M+c_A(1-\chi)\big)1_I\,dp\,dq\ \ge0 .
\]

Since $P_{s,c}(Y^c;\Omega')<\infty$, the inequality passes from $\Omega'$
to $\Omega$. In the equality case the inverted pairs of $u^*$ are null, so
$U^*=Y^c$ as in the proof of Theorem 2, and the fiber argument there gives
$U=U^*$. $\qquad\blacksquare$

For $c_A=c_B=c_M$ the integral (GK8) vanishes for every radial kernel by
reflection, which is why Theorems 1 and 2 need no homogeneity. For three
different weights the stationary cone has no reflection symmetry and Step 1
does not apply.

## Cones with four or more sectors

A planar cone $C$ is given by open sectors $S_1,\dots,S_h$ with vertex $0$,
in counterclockwise order, with angles $\alpha_1,\dots,\alpha_h$ adding to
$2\pi$, and by a label for each sector. Consecutive sectors carry different
labels and indices are read cyclically. A phase of $C$ is the union of the
sectors with one label. A local minimizer of $P_K$ is defined as in item 1
of Corollary 3, with $P_K$ in place of $P_s$.

**Theorem 5 (a retreating sector).** Let $n=2$ and $K(z)=\kappa(|z|)$ with
$\kappa$ nonincreasing and not identically zero and
$\int\min(1,|z|)K(z)\,dz<\infty$. Let $C$ be a cone with $h\ge2$ sectors in
which the label of $S_1$ is carried by no other sector. Suppose that

- $h=2$ and $\alpha_1<\pi$, or
- $h\ge3$, $\alpha_1\le\alpha_2$, $\alpha_1\le\alpha_h$ and
  $\alpha_1<2\pi/3$.

Then there are a ball $B$ and a labelling $U$ with the labels of $C$ such
that $U=C$ outside $B$ and $P_K(U;B)<P_K(C;B)$.

The kernels $K_s$ with $s\in(0,1)$ satisfy the hypotheses. For $h\ge4$ the
bound $\alpha_1<2\pi/3$ follows from the other two, because
$3\alpha_1\le\alpha_h+\alpha_1+\alpha_2<2\pi$. The labels of the sectors
other than $S_1$ may repeat.

**Corollary 6.** Let $K$ be as in Theorem 5 and let $C$ be a planar cone
whose $h$ sectors carry pairwise different labels.

1. If $h\ge4$, or $h=3$ and the angles are not all $2\pi/3$, or $h=2$ and
   the angles are not both $\pi$, then $C$ is not a local minimizer of
   $P_K$.
2. For every $s\in(0,1)$, the cone $C$ is a local minimizer of $P_s$ if and
   only if it is a pair of half-planes or a $120^\circ$ cone.

In item 1 apply Theorem 5 to a sector of least angle. That angle is at
most $\pi/2$ when $h\ge4$, less than $2\pi/3$ when $h=3$ and less than
$\pi$ when $h=2$. In item 2 the $120^\circ$ cone is a local minimizer by
Corollary 3. A pair of half-planes minimizes the cut among two-phase
labellings by the calibration cited in Step 2, and a competitor with
further labels has at least the cut of the two-phase labelling obtained by
merging them into one of the two labels. The other cones are excluded by
item 1. No regularity or stationarity statement is used.

Definition 2.4 of Cesaroni–Novaga allows a phase of a cone to consist of
several sectors. Among the cones with two phases only the half-planes are
local minimizers, by the theorem of Savin and Valdinoci on minimal cones
in the plane.
[Savin–Valdinoci, arXiv:1202.0973, Theorem 1](https://arxiv.org/pdf/1202.0973)
Theorem 5 excludes a cone with a repeated label whenever one of its
sectors with an unrepeated label is no wider than its two neighbours and
narrower than $2\pi/3$. If the label $a$ of $S_1$ is carried by other
sectors, (GK13)–(GK15) below hold with $e(p)$ replaced by
$e(p)-2\,\mathfrak m_p(E_a\setminus S_1)$, where $E_a$ is the phase of $a$,
and Step B no longer decides the sign. The cones with at least three
phases to which Theorem 5 does not apply are not treated here. The first
such pattern has four sectors labelled $a,b,a,c$ in which neither the
$b$-sector nor the $c$-sector satisfies the hypotheses. Remark 3.5 of
Cesaroni–Novaga is thus settled for cones with connected phases and stays
open for the others.

*Proof of Theorem 5.* Write $\alpha=\alpha_1$ and choose coordinates with
$S_1=\{(x,y):|y|<x\tan(\alpha/2)\}$, so that $S_2$ is adjacent to $S_1$ along
the ray with $y>0$ and $S_h$ along the ray with $y<0$. Let $a$ be the label
of $S_1$, let $b^+,b^-$ be the labels of $S_2,S_h$, and let $E^\pm$ be the
phase of $b^\pm$. For $h=2$ the two sectors and the two labels coincide.
Put $e_1=(1,0)$ and

\[
 g(p)=x-|y|\cot(\alpha/2)\quad(p=(x,y)\in S_1),\qquad
 \{g>t\}=S_1+te_1,\qquad D_t=\{q\in S_1:g(q)<t\}.
\]

For a bounded measurable $D\subset S_1$ let $U_D$ carry $a$ on
$S_1\setminus D$, $b^+$ on $D\cap\{y>0\}$, $b^-$ on $D\cap\{y<0\}$, and the
labels of $C$ outside $S_1$. Let $\chi(p,q)=1$ if $b^+\ne b^-$ and
$y_py_q<0$, and $\chi=0$ otherwise. Write $K_\sharp=K(1-\chi/2)$ and
$\mathfrak m_p(E)=\int_EK(p-q)\,dq$. Balls $B_r$ are centered at the origin.

*Step A: an identity.* Let first $K\in L^1$, and let $B$ be a ball
containing $D$. A pair $(p,q)$ with $p\in D$ and $q\notin D$ is cut by $C$
exactly when $q\notin S_1$, because $a$ labels no other sector, and by
$U_D$ exactly when $q$ is outside the phase of the new label of $p$. A pair
in $D\times D$ is cut by $U_D$ exactly when $\chi=1$. Hence, with
$E^{(p)}=E^\pm$ for $\pm y_p>0$,

\[
 J(D):=P_K(U_D;B)-P_K(C;B)
   =2\int_D\big[\mathfrak m_p(S_1\setminus D)-\mathfrak m_p(E^{(p)})\big]\,dp
     +\iint_{D\times D}K\chi .
 \tag{GK13}
\]

For $p\in S_1$ with $y_p\ne0$ and $t=g(p)$ let $D_t^{(p)}$ be the part of
$D_t$ on the side of the axis $\{y=0\}$ containing $p$ when $b^+\ne b^-$,
and all of $D_t$ when $b^+=b^-$. Define

\[
 e(p)=2\big[\mathfrak m_p\big(E^{(p)}\cup D_t^{(p)}\big)
        -\mathfrak m_p(S_1+te_1)\big],\qquad t=g(p).
 \tag{GK14}
\]

This is the first variation of the cut at $p$ for the labelling in which
$S_1$ has retreated to $S_1+te_1$. Let
$I_D=\{(p,q):p\in S_1\setminus D,\ q\in D,\ g(p)<g(q)\}$. Then

\[
 J(D)=-\int_De(p)\,dp+4\iint K_\sharp\,1_{I_D}\,dp\,dq .
 \tag{GK15}
\]

To see this, split $S_1$ at the level of $p$ into $L_p=\{g<g(p)\}$ and
$H_p=\{g>g(p)\}=S_1+g(p)e_1$. By (GK13) and (GK14),

\[
 J(D)+\int_De
  =2\int_D\big[\mathfrak m_p(L_p\setminus D)+\mathfrak m_p(D_t^{(p)}\setminus D)
     +\mathfrak m_p(D_t^{(p)}\cap D)-\mathfrak m_p(H_p\cap D)\big]\,dp
     +\iint_{D\times D}K\chi .
\]

The first two terms are $2\iint_{I_D}K$ and $2\iint_{I_D}K(1-\chi)$, after
renaming the variables. In the last two, exchanging $p$ and $q$ in the
integral of $\mathfrak m_p(H_p\cap D)$ leaves
$-2\iint_{D\times D}K\chi\,1_{\{g(q)<g(p)\}}=-\iint_{D\times D}K\chi$. This
proves (GK15).

*Step B: the sign of $e$.* Let $y_p>0$, $t=g(p)$ and $W=S_1+te_1$. The
point $p$ lies on the boundary ray of $W$ with direction angle $\alpha/2$.
The reflection $\varrho$ across the line through that ray fixes $p$, so
$\mathfrak m_p(W)=\mathfrak m_p(\varrho(W))$ for radial $K$, and

\[
 \varrho(W)=\{te_1+r(\cos\phi,\sin\phi):\ r>0,\ \alpha/2<\phi<3\alpha/2\}.
\]

Up to a null set, $\varrho(W)\subseteq E^{(p)}\cup D_t^{(p)}$. For $h=2$ the
right side is the complement of $W$, and $\varrho(W)$ is disjoint from $W$
because $W$ is convex and $\varrho$ reflects across a supporting line. Let
$h\ge3$ and $q\in\varrho(W)$. Since $3\alpha/2<\pi$ it has $y_q>0$, and its
polar angle $\theta$ lies in $(0,\phi)$. If $\theta<\alpha/2$ then
$q\in S_1$ and $q\notin\overline W$, so $q\in D_t^{(p)}$. If
$\theta>\alpha/2$ then $\theta<3\alpha/2\le\alpha/2+\alpha_2$ and
$q\in S_2\subseteq E^+$. Therefore

\[
 e(p)=2\,\mathfrak m_p\big((E^{(p)}\cup D_t^{(p)})\setminus\varrho(W)\big)\ \ge0 .
 \tag{GK16}
\]

Let $\kappa>0$ on $(0,r_0)$. Put $\phi_1=\pi$ for $h\ge3$ and
$\phi_1=2\pi-\alpha/2$ for $h=2$, so that $3\alpha/2<\phi_1$. The set

\[
 Z_p=\{te_1+r(\cos\phi,\sin\phi):\ 0<r<t\sin(\alpha/2),\ 3\alpha/2<\phi<\phi_1\}
\]

lies in $S_1$, because $t\sin(\alpha/2)$ is the distance from $te_1$ to the
boundary of $S_1$. It is disjoint from $W$ and $\varrho(W)$, and for
$h\ge3$ it lies in $\{y>0\}$. Hence
$Z_p\subseteq D_t^{(p)}\setminus\varrho(W)$. Its points are within
$|p-te_1|+t\le2|p|$ of $p$. So $e(p)\ge2\,\mathfrak m_p(Z_p)>0$ whenever
$2|p|<r_0$. The case $y_p<0$ is the same with $S_h$ and
$\alpha\le\alpha_h$. In particular

\[
 A_0:=\int_{D_1\cap B_1}e(p)\,dp>0 .
\]

*Step C: singular kernels.* If $K\notin L^1$, define $e$ by (GK16) and
apply Steps A and B to $K^\varepsilon=K1_{\{|z|>\varepsilon\}}$, which is
radial and integrable. Step B uses only that the kernel is radial and
nonnegative. The corresponding $e_\varepsilon$ increase to $e$ as
$\varepsilon\downarrow0$, and so do the cuts and the last integral in
(GK15). The set in (GK16) lies outside $W\cup\varrho(W)$, hence at distance
at least $|p-te_1|\sin\alpha$ from $p$. In the coordinates
$p=te_1+r(\cos\frac\alpha2,\pm\sin\frac\alpha2)$ one has $t,r\le|p|$, so for
$D\subset B_{R_0}$

\[
 \int_De\le4R_0\int_0^{R_0}\int_{\{|z|>r\sin\alpha\}}K(z)\,dz\,dr<\infty .
\]

Also $P_K(C;B)<\infty$, as for $Y$ after Theorem 2. By monotone convergence
(GK15) holds for $K$, with $J(D)\in(-\infty,\infty]$.

*Step D: a tapered set.* Let $\eta(\tau)=\min(1,\max(0,2-\tau))$ and, for
$R\ge2$,

\[
 D^R=\{p\in S_1:\ g(p)<\eta(|p|/R)\}\ \subset B_{2R}.
\]

It contains $D_1\cap B_1$, so $\int_{D^R}e\ge A_0$. Let
$(p,q)\in I_{D^R}$ and write $\eta_p=\eta(|p|/R)$. Then
$\eta_p\le g(p)<g(q)<\eta_q\le1$. Hence $|p|>R$, $|q|<2R$ and

\[
 0<g(q)-g(p)<\eta_q-\eta_p\le\frac{|p-q|}R,\qquad
 0\le g(p)-\eta_p<\frac{|p-q|}R .
 \tag{GK17}
\]

Both points lie in $\{g<1\}$, that is, within distance $\sin(\alpha/2)$ of
the boundary rays of $S_1$.

*Pairs on opposite sides of the axis.* Let $y_p>0>y_q$, and let $u_p$ be
the coordinate of $p$ along the boundary ray with $y>0$. Then
$u_p\ge|p|-1>R-1$ and $|p-q|\ge y_p\ge u_p\sin(\alpha/2)-1$. The
admissible $q$ fill an area at most $2R$ and the admissible $p$ lie in a
strip of width at most $1$, so these pairs contribute at most
$2R\int_{R-1}^\infty\kappa(u\sin(\alpha/2)-1)\,du
\le C_1R\int_{c_1R}^\infty\kappa(v)\,dv$ for large $R$, with $c_1,C_1>0$
depending on $\alpha$. The pairs with $y_p<0<y_q$ are estimated in the same
way.

*Pairs on the same side.* Let $y_p,y_q>0$. Use the orthonormal coordinates
$(u,n)$ with $u$ along the boundary ray and $n$ the distance from it, so
that $g=n/\sin(\alpha/2)$. Put $\delta=|u_p-u_q|$. By (GK17),
$0<n_q-n_p\le|p-q|/R\le(\delta+n_q-n_p)/R$, hence $n_q-n_p\le\delta$ and
$\delta\le|p-q|\le2\delta$. For fixed $u_p$ the function
$n\mapsto g-\eta$ has derivative at least $1-1/R\ge1/2$, so by (GK17) the
admissible $n_p$ form an interval of length at most $\min(4\delta/R,1)$.
For fixed $p$ and $u_q$ the admissible $n_q$ form an interval of length at
most $\min(2\delta/R,1)$. Since $0<u_q<2R$ and $\kappa$ is nonincreasing,
these pairs contribute at most

\[
 2R\cdot2\int_0^\infty\kappa(\delta)\min\Big(\frac{8\delta^2}{R^2},1\Big)\,d\delta
 \le\frac{32}R\int_0^R\delta^2\kappa(\delta)\,d\delta+4R\int_R^\infty\kappa(\delta)\,d\delta ,
\]

and the pairs with $y_p,y_q<0$ contribute at most the same.

*Conclusion.* In the plane
$\int_{\{|z|<R\}}|z|K=2\pi\int_0^R\delta^2\kappa$ and
$\int_{\{|z|>R\}}K/|z|=2\pi\int_R^\infty\kappa$. Both bounds above tend to
zero as $R\to\infty$:

\[
 R\int_{\{|z|>R\}}\frac{K}{|z|}\le\int_{\{|z|>R\}}K,\qquad
 \frac1R\int_{\{|z|<R\}}|z|K\le\frac1R\int_{\{|z|<A\}}|z|K+\int_{\{|z|>A\}}K
 \quad(A<R),
\]

and $\int_{\{|z|>A\}}K\to0$ as $A\to\infty$ because
$\int\min(1,|z|)K<\infty$. With $K_\sharp\le K$ and (GK15),

\[
 P_K(U_{D^R};B_{2R})-P_K(C;B_{2R})\le-A_0+o(1)<0
\]

for large $R$. $\qquad\blacksquare$

For the tripod the same construction gives $e\equiv0$: the labelling in
which a sector has retreated along its bisector is the translated tripod.
This is the tie identity of Step 2, and (GK15) is then the slack identity
(GK7) restricted to these competitors.

## The tetrahedral cone with one separated pair

In $\mathbb R^3$ with coordinates $(x,y,w)$ let

\[
 h=|x|-|y|+\sqrt2\,w,\qquad
 T_A=\{h>0,x<0\},\ \ T_B=\{h>0,x>0\},\ \ T_C=\{h<0,y>0\},\ \ T_D=\{h<0,y<0\}.
 \tag{GK9}
\]

These are the Voronoi cells of the vertices of a regular tetrahedron
centered at the origin: with vertices $(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)$
in coordinates $u$, take $w=u_1$, $x=-(u_2+u_3)/\sqrt2$ and
$y=(u_2-u_3)/\sqrt2$.

The two-block note proves that a finite-volume change of $T$ strictly
increases the cut when one prescribed pair of labels stays on opposite
sides of its bisecting plane, for integrable radial nonincreasing kernels
that are positive almost everywhere and have a finite first moment.
[One ordered block by Euclidean fiber rearrangement](TWO_BLOCK_SIMPLEX_JUNCTION.md#one-ordered-block-by-euclidean-fiber-rearrangement)

**Remark (all radial nonincreasing kernels).** Let $K$ be radial and
nonincreasing on $\mathbb R^3$, let $\Omega$ be bounded, and let $U$ have
values in $\{A,B,C,D\}$ with $U=T$ outside $\Omega$,
$U_C\subseteq\{y>0\}$ and $U_D\subseteq\{y<0\}$ up to null sets. Then
$P_K(U;\Omega)\ge P_K(T;\Omega)$.

By (GK-L) it suffices to treat $K=1_{B_r}$. The fiber of $T$ parallel to
the $x$-axis at $\zeta=(y,w)$ carries $A$ on a left half-line, $B$ on the
reflected right half-line, and on the centered interval between them the
single label $C$ if $y>0$ and $D$ if $y<0$. Each fiber of $U$ also has a
single middle label. Step 1 applies: for two fibers with the same middle
label (GK3)–(GK5) hold as before, and for two fibers with different middle
labels the middle terms equal $\|k\|_1(m_\zeta+m_{\zeta'})$ for every
arrangement. The rearranged labelling has both pairs $\{A,B\}$ and
$\{C,D\}$ separated.

For such a labelling put $m=1_{U_A\cup U_B}$, $\chi_x=1_{\{x_px_q<0\}}$ and
$\chi_y=1_{\{y_py_q<0\}}$. Checking the three cases for $(m(p),m(q))$ gives

\[
 1_{\{U(p)\ne U(q)\}}=\Big(1-\frac{\chi_x+\chi_y}2\Big)|m(p)-m(q)|
     +\frac{m(p)+m(q)}2\,(\chi_x-\chi_y)+\chi_y .
\]

The computation of Step 2, with $h$ in place of $g$, $1_{\{h>0\}}$ in place
of $u_Y$ and $K_\sharp=K(1-\frac12\chi_x-\frac12\chi_y)\ge0$, gives
$J_K(U,T)=\int(m-1_{\{h>0\}})(p)\,e(p)\,dp+4\iint K_\sharp1_I$, where
$\mathfrak m_p(E)=\int_EK(p-q)\,dq$ and, for $c=h(p)$,

\[
 e(p)=2\big[\mathfrak m_p(\{h<c,\ yy_p>0\})-\mathfrak m_p(\{h>c,\ xx_p>0\})\big].
\]

These two sets are cells of the cone $T$ translated by $c/\sqrt2$ along the
$w$-axis, and they meet along a face through $p$. The reflection across
the plane of that face fixes $p$ and exchanges the two cells. Hence
$e\equiv0$ for radial $K$ and $J_K(U,T)\ge0$. The two-block note proves
this ordered comparison, with strict inequality, for integrable
nonnegative even kernels invariant under the site permutations and bounded
below near the origin.
[Folding and the translated score tie, (BC2)–(BC6), and Weyl-symmetric kernels](TWO_BLOCK_SIMPLEX_JUNCTION.md#weyl-symmetric-kernels)

The hypothesis is used where a fiber may carry both $C$ and $D$: then the
two middle terms cannot both be centered. Unrestricted minimality of $T$
for nonlocal kernels is open here. The near-one obligation
`GAP-PIS-NEAR-ONE-EXACT-OPTIMALITY` records the unrestricted four-cell core
comparison as open. For the classical perimeter the two-block note cites
the paired calibration of Lawlor and Morgan for comparison.
[Lawlor–Morgan, Section 1](https://msp.org/pjm/1994/166-1/pjm-v166-n1-p04-p.pdf)

## The Gaussian measure: two obstructions

Let $(X,X')$ be standard Gaussian vectors in $\mathbb R^2$ with correlation
$\rho\in(0,1)$ and let $N(U)=\Pr[U(X)\ne U(X')]$. The balanced three-cell
problem minimizes $N$ under $\gamma(U_i)=1/3$. Neither step transfers to it
in the form used above. This is consistent with the affine-separation notes, where a separated
maximizer is identified with the simplex under an additional convexity or
semialgebraic hypothesis.
[Affine separation at every correlation](THREE_CELL_AFFINE_SEPARATION_ALL_CORRELATIONS.md)

**Proposition 7 (no sign calibration).** For separated $U$ with $u=1_{U_M}$,
identity (GK6) gives

\[
 N(U)=\mathbb E\Big[\Big(1-\frac\chi2\Big)|u(X)-u(X')|\Big]
      -\mathbb E[q(X)u(X)]+\mathbb E\chi,\qquad q(X)=\mathbb E[\chi\mid X].
\]

For measurable $g$ let
$\vartheta_g(X)=\mathbb E[(1-\chi/2)\operatorname{sgn}(g(X)-g(X'))\mid X]$
and $L_g(u)=\mathbb E[u(X)(2\vartheta_g-q)(X)]+\mathbb E\chi$. Then
$N(U)\ge L_g(u)$, with equality when $u=1_{\{g>c\}}$. For no
$\rho\in(0,1)$ is there a $g$ with $Y_M=\{g>0\}$ such that
$L_g(u)\ge L_g(1_{Y_M})$ for all indicators $u$ with
$\mathbb E[u;x>0]=\mathbb E[u;x<0]=1/6$.

*Proof.* Suppose $g$ exists and put $\psi=2\vartheta_g-q$. On each
half-plane $\{\pm x>0\}$ the indicator $1_{Y_M}$ minimizes
$\mathbb E[u\psi]$ at fixed mass, so there are constants $\mu_\pm$ with
$\psi\le\mu_\pm$ on $Y_M$ and $\psi\ge\mu_\pm$ off $Y_M$, almost everywhere
on that half-plane. Then $(\psi-\mu_\pm)(u-1_{Y_M})\ge0$ pointwise, so for
every indicator $u$, with no mass constraint,

\[
 N(u)-\mu_+\mathbb E[u;x>0]-\mu_-\mathbb E[u;x<0]\ \ge\ N(Y)-\frac{\mu_++\mu_-}6 .
\]

The choice $u\equiv1$ has $N=0$ and gives $\mu_++\mu_-\le-3N(Y)$. The
choice $u\equiv0$ is the pair of half-planes, with
$N=\mathbb E\chi=\theta/\pi$ and $\theta=\arccos\rho$, and gives
$\theta/\pi\ge\frac32N(Y)$. On the other hand $N(Y)$ is $\frac32$ times the
probability that $X,X'$ are separated by one cell of $Y$. By Borell's
inequality that probability is at least its value for a half-plane of
measure $1/3$, which is
$2\int_\rho^1(2\pi\sqrt{1-r^2})^{-1}e^{-t^2/(1+r)}\,dr\ge e^{-t^2}\theta/\pi$
with $t=\Phi^{-1}(1/3)$. Thus
$\theta/\pi\ge\frac94e^{-t^2}\theta/\pi$, which is false since
$e^{-t^2}>0.83$. $\qquad\blacksquare$

[Borell's inequality as in Mossel–Neeman, Theorem 1.1](https://ems.press/content/serial-article-files/32017)

The proof uses only that $L_g$ is affine in $u$, lies below $N$ on
separated labellings and agrees with $N$ at $Y$. So no affine lower bound
with these two properties is minimized at $Y$ under the two mass
constraints.

The flat proof has no such obstruction because it has no volume
constraint: there the certificate is pointwise. In the Gaussian problem a
sign calibration would certify the simplex for the penalized problem with
free volumes, where it is not optimal.

**Proposition 8 (the fiber comparison fails).** Label the real line by
$A,M,B$ with Gaussian masses $(\frac{1-m}2,m,\frac{1-m}2)$ and compare the
sorted arrangement $A\,|\,M\,|\,B$ with the arrangement $M\,|\,A\,|\,B$.
For a labelling by finitely many intervals with boundary points $t_j$, and
$(X,X')$ standard Gaussians with correlation $\rho=\cos\theta$,

\[
 \Pr[\text{labels differ}]=\frac\theta\pi\sum_je^{-t_j^2/2}+o(\theta)
 \qquad(\rho\uparrow1).
 \tag{GK10}
\]

The sorted arrangement has boundary points $\pm\delta$ with
$\delta=\Phi^{-1}(\frac{1+m}2)$, and the other has $\Phi^{-1}(m)$ and
$\delta$. Hence

\[
 \lim_{\rho\uparrow1}\frac\pi\theta
  \big(\Pr\nolimits_{A|M|B}-\Pr\nolimits_{M|A|B}\big)
  =e^{-\delta^2/2}-e^{-\Phi^{-1}(m)^2/2}\ >0
  \qquad\text{for }m<\tfrac13 .
 \tag{GK11}
\]

So for two fibers with these masses the sorted arrangement, which is the
arrangement of the simplex, is not the best one when $\rho$ is close to
$1$. This refutes the comparison of pairs of fibers. It does not by itself
refute an inequality integrated over all fibers. The fibers of the simplex have $0<m<1/3$ exactly at heights
$-\Phi^{-1}(2/3)/\sqrt3<s<0$, next to the junction.

*Proof.* A single boundary point $t$ separates $X$ and $X'$ with
probability
$2\int_\rho^1(2\pi\sqrt{1-r^2})^{-1}e^{-t^2/(1+r)}\,dr=(\theta/\pi)e^{-t^2/2}(1+o(1))$.
Two distinct boundary points both lie between $X$ and $X'$ with
probability $O(e^{-c/(1-\rho)})$. This gives (GK10). The sign in (GK11) is
the statement $\Phi^{-1}(1-m)>\Phi^{-1}(\frac{1+m}2)$, that is $m<1/3$.
$\qquad\blacksquare$

## Checks

[check_nonlocal_junction_general_kernels.py](check_nonlocal_junction_general_kernels.py)
runs with `.venv/bin/python` and prints `all checks passed`.

In exact arithmetic it tests the following.

- The fiber-pair inequality of Step 1 for the kernels $1_{\{|h|\le c\}}$ on
  4000 random pairs of three-label rows, on 2000 pairs with different
  middle labels as in the tetrahedral remark, and (GK4) on 20000 triples.
- The identity (GK13)–(GK15) on a set of 196 points with two integer
  kernels, for six cones and 150 sets $D$ each. Two of the cones repeat a
  label, one on the retreating sector, where the extra term stated after
  Corollary 6 is included, and one on a neighbour.
- The label identity of the tetrahedral remark in all 64 cases.

In floating point it tests the following.

- The coordinates (GK9) and the reflection used in the tetrahedral remark,
  on 200000 points each.
- The slack identity (GK7) on a grid for the kernels $e^{-|z|}$ and
  $(1+|z|^2)^{-5/2}$, truncated at $|z|=6$, with four competitors each. The
  competitors are symmetric in $x$ and only the half $x>0$ of a disc is
  summed. The two sides agree within $1.5\%$.
- The containment of Step B on 400 random wedges, and its failure when the
  neighbouring sector is narrower.
- The relative cut (GK13) of the tapered set $D^R$ of Step D with $R=12$,
  for the kernel $(1-|z|/3)_+$ on a grid of step $0.1$. It is $+0.525$ for
  the tripod and negative for five cones covered by Theorem 5: $-1.324$
  for four sectors of $90^\circ$, $-3.310$ for angles $90,135,135$,
  $-12.304$ for angles $90,270$, $-2.271$ for five sectors of $72^\circ$,
  and $-14.028$ for angles $60,120,60,120$ labelled $a,b,c,b$. The grid is
  shifted so that no grid point lies on a ray; without the shift the
  $45^\circ$ rays pass through grid points and the sums are not reliable.
- (GK11) at $m=0.2$, $\rho=0.999$.

These runs are sanity tests of the formulas. The proofs do not depend on
them, and they are internal runs, not an independent replay. The weighted
fiber inequality of Theorem 4 is not tested by the script.

## Comparison with the literature

- For two phases, half-spaces are local minimizers of the fractional
  perimeter for every $s$. The calibration proofs of Pagliari and Cabré
  cover general kernels, and Step 2 is that argument on the scalar problem
  (GK6). Savin and Valdinoci prove that in the plane the half-planes are
  the only minimizing cones for every $s$.
  [Savin–Valdinoci, arXiv:1202.0973, Theorem 1](https://arxiv.org/pdf/1202.0973)
- For three phases, the closest statements found are Theorem 3.4 and
  Proposition 4.3 of Cesaroni–Novaga, for $s$ close to $1$, proved by
  convergence to the classical perimeter. Their Remark 3.5 states the
  all-$s$ question and asks whether nonlocal calibrations extend to
  clusters in the spirit of paired calibrations.
- Gabard and Millot study minimizing and stationary partitions for the
  same functionals with coefficients $\sigma_{ij}$, at every fractional
  order. Their Theorem 1.4 bounds the singular set of a minimizer by
  dimension $n-2$ when the coefficients are nearly constant. On page 8
  they recall that Cesaroni–Novaga classify the planar conical
  $3$-partitions as triple junctions, with angles given by an implicit
  equation in the weights, and state that this shows the bound is sharp.
  The pages read, 7 to 9 and the references, contain no proof that the
  $120^\circ$ cone is a minimizer for every order and no statement on
  cones with four or more sectors. The rest of that paper was not read.
  [Gabard–Millot, arXiv:2506.20226, Theorem 1.4 and page 8](https://arxiv.org/pdf/2506.20226)
- Web searches on 2026-12-11 and 2026-12-12 for a proof of local
  minimality of the $120^\circ$ junction for fractional or general nonlocal
  perimeters at every $s$, for nonlocal paired calibrations of clusters,
  for the exclusion of cones with four or more sectors at every $s$, and
  for later work citing the all-$s$ question, returned no such result.

Within this repository the two steps of the minimality proof are those of
the Euclidean junction note and the two-block note cited at the top. What
this note adds is the reduction (GK-L), which gives the unrestricted
comparison for kernels that are not integrable, have no first moment or
vanish on a set of positive measure; the equality case for positive
kernels with finite cut; the cylinders; Corollary 3 and its relation to
the cited open question; Theorem 4; Theorem 5 and Corollary 6; and
Propositions 7 and 8.

## Open questions

1. Decide, for every $s\in(0,1)$, whether a planar cone with at least three
   phases, one of which consists of several sectors, can be a local
   minimizer. Theorem 5 excludes some of these cones. The first pattern it
   leaves is four sectors labelled $a,b,a,c$. With Corollaries 3 and 6 a
   negative answer would give Theorem 3.4 of Cesaroni–Novaga for all $s$.
2. Prove Theorem 4 for three different weights.
3. Prove the tetrahedral comparison without the separation hypothesis.
4. The three-cell Gaussian problem on the open range of correlations is
   unchanged by this note.
