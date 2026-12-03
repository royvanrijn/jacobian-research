# An adaptive split of the complement of one cell

For a balanced three-cell Gaussian maximizer, one cell's self-agreement
controls the stability of a competitor that replaces the other two labels
with an independent Gaussian sign. A balanced reassignment of the spectator
then gives a stronger necessary inequality. It is linear in the spectator's
diagonal stability and one smoothed test function, with an optional convex
quadratic Hermite term.

The resulting diagonal bound improves the independent split by an explicit
multiple of $(1-r)^2$ for all $4/5\le r<1$. It applies to measurable cells without a topological or
stationarity hypothesis. The numerical comparison below concerns the
strength of the constraint at the simplex and does not exclude contacts
throughout a correlation band.

## The balanced reassignment

Fix $0<r<1$, a balanced partition $A$, and its spectator cell $A_k$.
Write $a=1_{A_k}$, $E=A_k^c$, $p_k=\langle a,T_ra\rangle$,
$u=T_r1_E$, and $c=r/\sqrt{1-r^2}$. Let $Z$ be an independent
one-dimensional standard Gaussian and put

\[
h=1-\frac{\arccos r}{\pi},\qquad
W(z)=1+\Phi(c|z|),\qquad V(x,z)=W(z)u(x),
\]

where $\Phi$ is the standard normal distribution function. In the product
space let $g_0$ keep the label $k$ on $A_k\times\mathbb R$ and assign its
complement by the sign of $z$, with other labels $j,\ell$. For every
measurable set $B$ of product Gaussian mass $1/3$, invariant under
$z\mapsto-z$, let $g_B$ use label $k$ on $B$ and the same sign split
elsewhere. Both competitors are ordinary balanced partitions. The
independent split gives

\[
 S_r(g_0)=(1+h)p_k+h/3.
\]

The scores of $g_0$ for the spectator and for the label matching the sign
of $z$ are respectively $1-u(x)$ and $\Phi(c|z|)u(x)$. Also
$\mathbb EW(Z)=1+h$ by the Gaussian sign agreement formula. Expanding the
quadratic objective and using $\int(1_B-a)=0$ gives the exact identity

\[
 S_r(g_B)=\frac{2+3h}{3}-(1+h)p_k-2\mathbb E[1_B V]
                      +\|g_B-g_0\|_r^2,\qquad
 \|b\|_r^2=\langle b,T_rb\rangle .                       \tag{AS1}
\]

Indeed the cross term before simplifying is
$2\mathbb E[(a-1_B)(V-1)]$, and $\mathbb E[aV]=(1+h)(1/3-p_k)$.

Suppose $U_r$ is an upper bound on the stability of all balanced
partitions in the product dimension. With
$k_B(x)=\mathbb E_Z[1_B(x,Z)W(Z)]$, equation (AS1) gives

\[
 (1+h)p_k+2\langle 1_E,T_r k_B\rangle
 \ge \frac{2+3h}{3}-U_r+
          \sum_{n=1}^{N}r^n\|\Pi_n(g_B-g_0)\|_2^2 .     \tag{AS2}
\]

Here $\Pi_n$ denotes product-space Hermite projection. The sum may be
omitted. For fixed $B$, the left-hand side is affine in $p_k$ and the
spectator's labelled spatial moments. Each Hermite coefficient on the right
is affine in $a$, since

\[
 g_B-g_0=(1_B-a)\big(e_k-1_{\{z>0\}}e_j-1_{\{z<0\}}e_\ell\big).
\]

Thus (AS2) uses a convex quadratic constraint. In particular it can be
added to a spatial cone without introducing products of unknown slice
masses. Its first-degree term has the explicit form

\[
 \|\Pi_1(g_B-g_0)\|_2^2=\frac32|v|^2+\frac12 w^2,\qquad
 v=\mathbb E[X(1_B-a)],\quad w=\mathbb E[|Z|(1_B-a)].
\]

The planar first moments of the two sign labels are $-v/2$ each. Their
auxiliary first moments are $-w/2$ and $w/2$. For fixed $B$, the only
candidate-dependent degree-one data are the spectator's planar first
moments, because $a$ is independent of $Z$ and has mean $1/3$.

For a correlation band, the set $B$ can be held fixed while its
probe and coefficients vary with the correlation. At a hypothetical
rightmost contact, $U_s=S_s(T)$ can be used at the contact and each larger
correlation $s$ by the defining upper comparison. At smaller correlations
the same statement is available wherever the simplex upper bound has been
proved. The spectator indicator stays the same across these comparisons.

## The score-quantile choice

The law of $V$ is atomless. For each fixed $x$, $u(x)>0$ because the
Gaussian kernel is strictly positive and $E$ has positive mass. Also
$W(Z)$ is a strictly increasing continuous function of $|Z|$. Choose $d$
so that $B_* = \{V\le d\}$ has mass $1/3$. This minimizes $\mathbb E[1_BV]$
over sets of that mass, and $B_*$ is invariant under the sign reflection.
Write $L_{1/3}(V)=\mathbb E[1_{B_*}V]$. The linear half-gain is

\[
 \delta=(1+h)(1/3-p_k)-L_{1/3}(V)
      =\mathbb E\left[a(V-d)_+ +(1-a)(d-V)_+\right].     \tag{AS3}
\]

If the cylinder of $A$ is a global maximizer, one can take
$U_r=S_r(A)$. The dimension reduction theorem allows this for planar
maximizers and their cylinders in every ambient dimension at least two.
[Heilman–Tarter dimension reduction](https://arxiv.org/abs/2011.05583)

For the full range $4/5\le r<1$ we prove

\[
 \boxed{\delta\ge \frac{(1-r)^2}{20{,}000}},\qquad
 p_k\ <\ \frac{U_r-h/3-(1-r)^2/10{,}000}{1+h}.         \tag{AS4}
\]

The strict inequality follows because the positive half-gain ensures
$g_{B_*}\ne g_0$, and $T_r$ is strictly positive definite by its positive
Hermite eigenvalues. The proof of the quantitative margin is independent
of optimality and works for any $a$ of mass $1/3$.

### A uniform band of mixed sign decisions

Write $e=\sqrt{1-r}$. Throughout this proof $4/5\le r<1$.
If $D$ is any set of Gaussian mass $1/3$, then
$\langle 1_D,T_r1_E\rangle\ge C(r)$, where $C(r)$ is the crossing
probability of a pair of correlated one-dimensional standard Gaussians
through $t_0=\Phi^{-1}(1/3)$. This is the two-set Gaussian noise stability
inequality applied to $D$ and $E^c$. In particular, if $q$ is a $1/3$
quantile of $u(X)$, then $q/3\ge C(r)$ by choosing $D$ among the lowest
third of $u$. Since $V\ge3u/2$, we have $d\ge(9/2)C(r)$.
The bivariate Gaussian distribution function satisfies
\[
 C(r)=\frac1{2\pi}\int_r^1
      \frac{\exp(-t_0^2/(1+t))}{\sqrt{1-t^2}}\,dt .      \tag{AS5}
\]
For example, differentiate the bivariate Gaussian density in the
correlation parameter, using that this is its mixed second spatial
derivative, and use the fully correlated value at $t=1$.
Here $|t_0|<1/2$, so the exponential is at least $31/36$ on the band.
Also $\arccos r\ge\sqrt{2}e$. These bounds give $d>5e/6$.
[Borell's two-set inequality, Theorem 1.1 of Mossel and Neeman](https://arxiv.org/pdf/1210.4126)

The gradient formula for Gaussian smoothing gives
$\|\nabla u\|_\infty\le c\phi(0)\le\sqrt2/(5e)$, where $\phi=\Phi'$.
Here $4/3\le c\le1/(\sqrt2e)$ and $\phi(0)<2/5$.
In each direction the integral of a one-dimensional standard normal
against a function taking values in $[0,1]$ is bounded in absolute value
by $\phi(0)$, as seen by restricting the integral to its positive or
negative half-line.

Set $w_0=1+\Phi(1/4)$, $w_1=1+\Phi(3/8)$, $w_2=1+\Phi(2)$, and
$w_3=1+\Phi(5/2)$. Define the three disjoint regions
$D_-=\{u<d/w_2\}$, $D_+=\{u>d/w_1\}$, and their complement $D_0$.
The conditional expectation in (AS3) has the following lower bounds:

\[
\begin{array}{ll}
 a=1,\ x\notin D_-:&d(w_3/w_2-1)\Pr(W\ge w_3),\\
 a=0,\ x\notin D_+:&d(1-w_0/w_1)\Pr(W\le w_0).
\end{array}
\]

The high-$W$ factors satisfy
\[
 w_3/w_2-1>1/125,\qquad \Pr(W\ge w_3)\ge 2\bar\Phi(15/8)>3/50 .
\]
For the low-$W$ factors, $1-w_0/w_1>1/50$, and using
$c\ge4/3$ and $\phi(3/16)>3/8$ gives
\[
 \Pr(W\le w_0)=2\int_0^{1/(4c)}\phi(t)\,dt
       \ge\frac{\phi(3/16)}{2c}>\frac{3\sqrt{2}e}{16}>\frac e4 .
\]

Each displayed conditional expectation is therefore greater than
$e^2/1200$. For the high-$W$ case, use $d>5e/6$ to give $e/2500$,
which exceeds $e^2/1200$ because $e\le1/\sqrt5<12/25$.
For the low-$W$ case the bound is $de/200>e^2/240$.
In particular, $\delta\ge(e^2/1200)\gamma(D_0)$.

If $\delta\ge e^2/24{,}000$, then (AS4) already follows since $e^2\le1/5$.
Otherwise each of $A_k\setminus D_-$ and $E\setminus D_+$ has mass less
than $1/20$. Thus $\gamma(D_-)>17/60$ and $\gamma(D_+)>37/60$, and
$b_-=\gamma(D_-)<23/60$ by disjointness. The distance between $D_-$
and $D_+$ exceeds $e^2/4$, because $w_1^{-1}-w_2^{-1}>1/10$ and
\[
 \frac{d(w_1^{-1}-w_2^{-1})}{\sqrt2/(5e)}>
                   \frac{5e^2}{12\sqrt2}>\frac{e^2}{4} .
\]
Consequently the $e^2/4$ enlargement of $D_-$ lies in $D_-\cup D_0$.
Since $-1<\Phi^{-1}(b_-)<0$, the Gaussian enlargement inequality and
$\phi(1)>6/25$ give
\[
 \gamma(D_0)\ \ge\ \Phi\big(\Phi^{-1}(b_-)+e^2/4\big)-b_-
              >\frac{3e^2}{50}.
\]
Multiplying by the gain $e^2/1200$ proves (AS4). In particular, the lower
bound for $\delta$ is $1/8{,}000{,}000$ on $[4/5,19/20]$.
[Borell's Gaussian enlargement inequality](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2023/06/Borell-Subspace-original.pdf)

## Numerical comparison with the independent split

The table gives the old stability slack $S_r(T)-S_r(g_0)$, the score
gain $2\delta$, and the retained change in the degree-one Hermite energy
$r\|\Pi_1(g_{B_*}-g_0)\|^2$. The spectator is one cell of the regular
three-sector simplex. Values are from a floating-point Sobol quadrature
of the planar Gaussian integral and an analytic conditional integral over
$Z$. The uniform bound (AS4) does not use this experiment.

| Correlation | Old slack | Score gain | Degree-one term | Slack after test |
|---|---:|---:|---:|---:|
| 0.80 | 0.018251 | 0.006413 | 0.000196 | 0.011642 |
| 0.85 | 0.017517 | 0.005301 | 0.000135 | 0.012082 |
| 0.90 | 0.015973 | 0.003938 | 0.000075 | 0.011960 |
| 0.95 | 0.012855 | 0.002251 | 0.000025 | 0.010580 |

The shape-independent improvement in (AS4) is much smaller than the
gains from these adapted test sets. The latter depend on retaining the
spatial probe. The relaxation still allows substantial slack at the
simplex in this test. No exclusion count on the remaining contact frontier
is asserted.

Replay the elementary interval comparisons and optional undirected pilot
with [check_three_cell_adaptive_pair_split.py](check_three_cell_adaptive_pair_split.py).

## A fixed pair of reflected strips

A single product-set probe gives an explicit planar test function
at every rate in \([4/5,19/20]\). Its geometry is independent of
the candidate and the rate.

Fix label \(k\) and a reference simplex \(T\). In the plane set
\(f=1_{A_k}\), \(u=T_r(1-f)\), and let \(Z\) be an additional
independent standard Gaussian coordinate. Write
\[
 c=\frac{r}{\sqrt{1-r^2}},\qquad h=1-\frac{\arccos r}{\pi},\qquad
 W(z)=1+\Phi(c|z|),\qquad p=\Pr(|Z|\le1/4).
\]
Choose \(q_*>0\) so \(\Pr(|Z|\ge q_*)=p\).
For each of the two outgoing rays of \(\partial T_k\), use
orthonormal ray coordinates \((s,t)\) with \(t\) positive into
\(T_k\). Let \(C_+\) and \(C_-\) be the respective unions of the
two strips \(s\ge1/4,\ 0<t\le1/32\) and
\(s\ge1/4,\ -1/32\le t<0\).
The strips are disjoint up to boundaries, since their directions
are within \(\arctan(1/8)\) of the corresponding rays.
Thus \(C_+\subset T_k\), \(C_-\subset T_k^c\), and
\(\gamma_2(C_+)=\gamma_2(C_-)\) by reflection on each ray.

Use \(B\) for the subset of the lifted space obtained from
\(T_k\times\mathbb R\) by removing \(C_+\times\{|Z|\ge q_*\}\)
and adding \(C_-\times\{|Z|\le1/4\}\). Its mass is \(1/3\).
Put \(w_H=\mathbb E[W(Z)\mid |Z|\ge q_*]\) and
\(w_L=\mathbb E[W(Z)\mid |Z|\le1/4]\). Its probe in the plane is
\[
 k_B(x)=\mathbb E_Z[W(Z)1_B(x,Z)]
       =(1+h)1_{T_k}(x)-p w_H1_{C_+}(x)+p w_L1_{C_-}(x).
                                                                  \tag{AS6}
\]
Here \(\mathbb E_Z\Phi(c|Z|)=h\) by the agreement formula for
the sign of two correlated Gaussians.

Use this probe in (AS2) with the same candidate throughout a rate
band or across different reference orientations. Each term in
\(T_r k_B\) is the score of a fixed sector or of two fixed rectangles
in ray coordinates. This form does not need an optimized level set
to supply the probe itself.

At \(A=T\), the first-order gain can be bounded without planar
quadrature. The factor \(1+h\) in \((1+h)(1/3-p_k)-\langle 1_E,T_r k_B\rangle\) cancels the
first term of (AS6). Abbreviate \(b=1/32\). On the
inside strip \(u(x)\ge\Phi(-ct)\ge1/2-(5/4)t\),
because \(T_k\) is contained in the reference halfspace
and \(c\phi(0)\le5/4\) on the stated rate interval.
The latter constant also bounds \(\operatorname{Lip}(u)\):
differentiate the conditional Gaussian and maximize
the directional first moment over indicators by a halfspace.
The average of \(t\) on the inside strip is at most \(b/2\),
by monotonicity of the Gaussian density on \([0,b]\).
Comparing to the reflected outside strip therefore gives
\[
 \mathbb E[u\mid C_+]\ge 1/2-5/256,\qquad
 \mathbb E[u\mid C_-]-\mathbb E[u\mid C_+]\le5/128.
\]
Also \(q_*>5/4\), \(w_H>39/20\), and \(w_L<5/3\).
The second bound uses \(c\ge4/3\) and
\(\Phi(5/3)>19/20\). For the third, on \(|Z|\le1/4\)
the average of \(|Z|\) is at most \(1/8\), while
\(\Phi(c|Z|)\le1/2+(5/4)|Z|\).
Using (AS6) for the half-gain \(\delta_B=\langle g_B-g_0,T_rg_0\rangle\) now gives
\[
 \delta_B(T) >
 2\left(\frac25\right)\left(\frac3{250}\right)\left(\frac{19}{100}\right)
 \left[
       \left(\frac{39}{20}-\frac53\right)\left(\frac12-\frac5{256}\right)
                    -\frac53\,\frac5{128}
 \right] > \frac1{8000}.\tag{AS7}
\]
The three factors in front of the bracket are lower
bounds on the one-dimensional tangential, normal and
auxiliary strip masses. The checker verifies the
one-dimensional probabilities and the rational margin
at both ends of the rate interval used in the proof.
Thus the fixed probe certifies a full stability improvement greater than \(1/4000\) over the independent split at \(A=T\). A sign comparison for distant partitions remains open.

[Directed scalar checks](check_three_cell_fixed_adaptive_split_probe.py)

## The noise Gram matrix underlying layer probes

Let $C$ range over a measurable partition of the base space. For fixed
$q_C\in[0,1]$ satisfying $\sum_C\gamma(C)q_C=1/3$, the auxiliary layers
$B=\bigcup_C C\times[-z_C,z_C]$, with $2\Phi(z_C)-1=q_C$, give a probe
using the common spatial variables alone. Put
$U_C=\langle 1_C,T_r1_E\rangle$ and
$\kappa(q)=\int_{-\Phi^{-1}((1+q)/2)}^{\Phi^{-1}((1+q)/2)} W\,d\gamma_1$.
Then $\langle 1_E,T_rk_B\rangle=\sum_C\kappa(q_C)U_C$. Thus the linear
score test at an incumbent has a minimizing layer probe by selecting the
lowest third of $W(Z)U_C/\gamma(C)$ under the panel probabilities. The
layer masses can be rounded to feasible rationals and frozen. This cuts
using integrated scores from the same spatial assignment rather than
estimating each spectator independently.

The strength of such fixed probes has an exact limitation. Let $V$ be
the span of the panel indicators and all base Hermites through degree
$N$, including the constant. Write $P$ for the scalar projection onto
$V$ in the Gaussian noise quadratic form, and let
$\widetilde g_0=(Pa,(1-Pa)1_{\{z>0\}},(1-Pa)1_{\{z<0\}})$ in the same
label coordinates as $g_0$. For any layer probe this is the projection
of $g_0$ onto the product subspace containing $g_B$ and all Hermites
through total degree $N$. The full discrepancy decomposes as
\[
 \|g_B-g_0\|_r^2=\|g_B-\widetilde g_0\|_r^2
                          +(1+h)(p_k-\|Pa\|_r^2).
\]
The factor $1+h$ counts the spectator and the two auxiliary sign weights.
The second term is orthogonal to the product-space Hermite head.
Substituting in (AS1) gives
\[
\begin{split}
 S_r(g_0)+2\langle g_B-g_0,T_rg_0\rangle
    +\sum_{n=1}^N r^n\|\Pi_n(g_B-g_0)\|_2^2
 &\le S_r(g_B)-(1+h)(p_k-\|Pa\|_r^2).               \tag{AS8}
\end{split}
\]
The degree-zero discrepancy vanishes by balance. In particular every
fixed layer-probe cut (AS2) follows from the individual Bessel inequality
$p_k\ge \|Pa\|_r^2$ and the fixed competitor's upper bound. Even in a
relaxation with a positive Bessel deficit $\|Pa\|_r^2-p_k$, a probe with
$U_r-S_r(g_B)\ge(1+h)(\|Pa\|_r^2-p_k)$ supplies no exclusion.

The common Bessel inequality can be imposed without optimizing a probe.
Let $Q_C$ be the panel indicator with its Hermite head through degree
two removed, and let $K_{CD}=\langle Q_C,T_rQ_D\rangle$. For each label
retain the common residual measurements $Z_{Ck}=\langle Q_C,T_rf_k\rangle$,
and the residual label Gram matrix $G_{k\ell}=\langle Qf_k,T_rQf_\ell\rangle$,
where $Q$ projects away the head. Then
\[
 G\succeq Z^{\mathsf T}K^\dagger Z .                  \tag{AS9}
\]
This is the simultaneous Bessel inequality in the noise norm.
The individual diagonal inequalities imply (AS8) for $N\le2$, using
the same head weights throughout. For a finite directional relaxation,
each chosen label vector $v$ gives the second-order cone
$\|K^{\dagger/2}Zv\|_2^2\le v^{\mathsf T}Gv$. At a fixed kernel, $K$ uses
the same panel-pair Gaussian integrals as the spatial model. The probe
bound therefore diagnoses a missing label-resolved energy constraint.
Replacing the fixed output $g_B$ by one that varies with the actual
partition is needed for additional contact information once this common
projection is exact.

## Shape-dependent layer exchanges

The layer construction can instead preserve the spectator outside two
auxiliary windows. Let $H,L$ be disjoint sign-symmetric auxiliary sets
with the same Gaussian mass. Fix a partial matching from high-window
panels $C$ to low-window panels $D$ of the same base Gaussian mass.
Write $q_C=\int_C a/\gamma(C)$. Replace the spectator assignment on
$C\times H$ by $q_D$ and on its matched $D\times L$ by $q_C$, leaving it
equal to $a$ elsewhere. Split the complementary assignment by the sign
of $z$ as in $g_0$, and call the resulting fractional competitor $g'$.
Each pair preserves spectator mass. Sign reflection then gives both
other labels mass $1/3$. The choice of matching can be made from an
incumbent and held fixed, with $q_C$ still given by the candidate's
individual panel masses.

The ordinary optimum also bounds this fractional competitor. The
balanced fractional set is weakly compact, and compactness of $T_r$
makes its energy weakly continuous. If a fractional maximizer has two
labels bounded below on a set of positive mass, split a subset into
two equal-mass pieces, then vary those two label fractions with opposite
signs on the pieces. Both signs of a sufficiently small variation are
feasible. Strict positive definiteness increases the average of their
energies, so a fractional maximizer is ordinary.

Define $A_C=\langle 1_C a,T_r1_E\rangle$ and $w_J=\int_J W\,d\gamma_1$
for $J=H,L$. Using the scores of $g_0$ and exact mass preservation as in
(AS1) gives
\[
 S_r(g')-S_r(g_0)
 =2\sum_{(C,D)}\bigl[w_H(A_C-q_D U_C)+w_L(A_D-q_C U_D)\bigr]
                          +\|g'-g_0\|_r^2.             \tag{AS10}
\]
The coefficients $A_C$ use the assigned slice's score integral from the
same labelled variables. This gain involves products of the shared
panel masses and score integrals. The construction retains candidate
information outside the matched panels, so (AS8)'s fixed-output
argument does not apply.

For a base Hermite $H_\alpha$, let $b_{J,\alpha}$ be the integral against
$H_\alpha$ of the base spectator change in window $J$. For example,
$b_{H,\alpha}=\sum_{(C,D)}(q_D\int_C H_\alpha-\int_C aH_\alpha)$.
Put $\chi_J=1_J(e_k-1_{\{z>0\}}e_j-1_{\{z<0\}}e_\ell)$ and
$M_{I,J}=\langle\chi_I,T_r\chi_J\rangle$ in the auxiliary space. Then
\[
 \|g'-g_0\|_r^2\ge
    \sum_{|\alpha|\le2}r^{|\alpha|}b_{\alpha}^{\mathsf T} M b_{\alpha}.
                                                              \tag{AS11}
\]
This keeps all auxiliary degrees for each base Hermite. The retained
norm uses only the existing local Hermite assignments and bivariate
one-dimensional Gaussian probabilities. Its contribution is a convex
quadratic in the local masses and moments after freezing the matching.

### Matched floating-point screening

Eight representative boxes were selected from the original-root broad
frontier, half by shallow depth and half by fixed seed. At both $0.85$
and $0.90$ the unsigned spatial cone with actual-rate pair transport
was feasible in all 16 cases. Adding the diagonal cap (AS4) and then
the individual and pair probes of (AS9) preserved feasibility. The
score-quantile layer probes at the default capped solutions and the
shape-dependent tests (AS10)–(AS11) produced no positive margins.
For the shape-dependent test the best retained score-plus-norm margin
was about $-0.00039$. The matching was chosen by the linear score gain
with optional unmatched panels, before evaluating the norm term.

An adversarial check froze the default layer probe for each label and
maximized the tangent affine violation over the same capped cone.
Fourteen of sixteen cases then exhibited positive numerical violations,
up to about $0.099$. This diagnoses feasible extreme states that the
kernel consistency tests missed. Every tested box retained feasible points.
The common projected-energy inequality explains why these fixed-output
probes cannot supply independent contact restrictions once their tested
energy subspace is enforced. Four matched solves with the signed
regression rows also kept feasible default states and supplied no
positive score-quantile violation.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/three_cell_adaptive_split_cone_pilot.py --unsigned --samples 8 --workers 4

[Floating-point matched pilot](three_cell_adaptive_split_cone_pilot.py) ·
[Matched point results and input archive hashes](three_cell_adaptive_split_cone_experiment.json)
