# An annulus test for distributed three-cell width changes

Let \(T\) be the regular planar tripod. Use physical radius \(R\),
noise length \(h=\sqrt{1-r^2}\), and assume \(.9335\le r<1\).
Write \(P_i(R)\) for the circular fractions of an ordinary measurable
three-cell partition \(A\). The following conditions suffice for
\(S_r(A)<S_r(T)\) unless \(A\) is a regular tripod up to symmetries
and null sets. Conditions on radii are almost everywhere.

| Physical radii | Condition |
|---|---|
| \(0<R<.1h\) | Arbitrary |
| \(.1h\le R<2h\) | All three fractions equal \(1/3\) |
| \(2h\le R<10.4\) | Every fraction at least \(1/6\) |
| \(10.4\le R<16\) | Every fraction at least \(1/5\) |
| \(16\le R\) | Arbitrary |

No common orientation, connectedness, angular order, or global
mass constraint is needed. In particular a pure center can coexist
with a change on every exterior circle. For a balanced example
split the inner disk into three rings of equal Gaussian mass with
one pure label each. Beyond \(2h\) divide the radial law into
three equal-mass pieces and use cyclic permutations of
\((3/5,1/5,1/5)\). All angular realizations satisfy the test.

The quantitative form below applies to **all** circular widths.
The two key estimates have different signs. The endpoints of one
arc give a negative term against the intermediate annulus. Between
two exterior radii one only needs to bound a mixed term with
exponent \(rxy/2\), which can be split symmetrically between the
endpoints. A one-sided row bound for the same term would grow
like a Gaussian exponential in \(x^2\) and exhaust the annular
estimate. Far out, the radial Gaussian drift pays for the loss
of a label.

## AWC1. The comparison with a common error budget

Put \(x=R/h,\ y=S/h,\ d\nu=x e^{-x^2/2}\,dx\), and use
\(d\mu=R e^{-R^2/2}\,dR\) for the physical marginal.
Let \(z(x)=P(hx)-\mathbf1/3\), \(a=rxy\), and set
\[
 F(v)=\int_0^{|v|}(|v|-t)e^{a\cos(\pi t)}dt,\qquad
 B(v)=F(2/3+v)-F(2/3)-v F'(2/3).
\]
The dependence on \(a\) is implicit. With \(I_0\) the modified
Bessel function, put
\[
 H=\frac{\sum_i B(z_i(x)+z_i(y))}{2I_0(a)},\qquad
 N=\frac{\sum_i F(z_i(x)-z_i(y))}{2I_0(a)},\qquad
 d\omega=h^2 I_0(a)\,d\nu(x)d\nu(y).
\]
Both costs are nonnegative. By the
[centered-arc identity](THREE_CELL_SHARP_ALIGNED_PAIR.md#separate-the-midpoint-and-the-difference)
and [circular rearrangement DG0](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md),
\[
 S_r(A)-S_r(T)\le\iint(H-N)\,d\omega .                         \tag{1}
\]
The form uses only that the fractions sum to one on each circle.
The same rearrangement is used in
[Heilman, Appendix A](https://arxiv.org/pdf/2608.00333v1).
Its Theorem A.1 is for \(0<r\le2/5\). No extrapolation of its
final correlation bound is used here.

Split the scaled radii into \(I=(0,.1),\ J=[.1,2),\ O=[2,\infty)\).
Let \(G\subset O\) consist of those radii with \(\min_i P_i\ge1/6\).
Put
\[
 U=\int_I x|z|^2d\nu,\qquad V=\int_J |z|^2d\nu,\qquad
 W=\int_G e^{.9x}|z|^2d\nu .
\]
Use the scalar excess \(p(R)=(.2-\min_i P_i(R))_+\) and write
\[
 E=\int_{R\ge16}p(R)^2\,d\mu/x,\qquad
 C=\int_{10.4\le R<16}p(R)^2\,d\mu.
\]
Let \(\mathcal B\) consist of ordered pairs with at least one
endpoint in \(O\setminus G\) at physical radius below 16.
Then
\[
\begin{split}
 S_r(A)-S_r(T)\ \le\ &
 \tfrac{h^2}2\big(3000V-.06U-.008W\big)
 - .10\iint_{O^2} N\,d\omega -6 E\\
 &+3.3 C +\iint_{\mathcal B}H\,d\omega .                     \tag{2}
\end{split}
\]
The following correction can be **subtracted** from the right
side of (2) to keep the actual angular placements. At scaled
radius \(x\) let \(u_i(x)\) be the integral of the angular unit
vector on label \(i\) against normalized circular measure, and
\(s_i(x)=\sin(\pi P_i(hx))/\pi\). The correction is
\[
 h^2\iint a e^{-a}\sum_i
      \big[s_i(x)s_i(y)-u_i(x)\cdot u_i(y)\big]\,d\nu(x)d\nu(y).
                                                               \tag{3}
\]
It can also be restricted to any measured pairs, for example
those meeting \(J\). This is the
[first-mode loss GAC2](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md#gac1-the-first-mode-comparison-before-pairwise-relaxation).
Indeed split \(a e^{-a}(1+\cos\theta)\) from \(e^{a\cos\theta}\).
The remainder has nonnegative derivative in the cosine and is
positive at cosine \(-1\), so circular rearrangement applies to
it. The constant term cancels, leaving (3) as a lower bound for
the difference lost in (1). For a set of given circular mass,
the first moment has length at most \(s_i\) by filling a cosine
superlevel, with equality only at an arc for nontrivial masses.

In the displayed table \(V,C,\omega(\mathcal B)\) vanish.
Every nonequal width profile then has positive \(U,W\) or \(E\).
For equal widths equality requires (3) to vanish. Equality in the
first harmonic pairing aligns each label's arc centers across almost
all pairs, giving one tripod.

## AWC2. A signed expansion in the two radii

First integrate over \((I\cup J\cup G)^2\), leaving the full
negative term \(-N\) on \(G^2\) aside. Work in units of \(h^2/2\),
so the measure is \(\nu\otimes\nu\) and the pairing per label,
with \(v=z_i(x),\ w=z_i(y)\), is \(B(v+w)-F(v-w)\).
The mixed terms in the expansion are
\[
 vw\int_{[0,1]^2}
 \left[e^{a\cos\pi(2/3+sv+tw)}
           +e^{a\cos\pi(sv-tw)}\right]ds\,dt.
                                                               \tag{4}
\]
The remaining terms are \(B(v)-F(v)+B(w)-F(w)\). On \(G^2\)
omit the second exponential and both subtracted \(F\)'s.
This is the fundamental theorem of calculus in each variable.

**Diagonal terms.** For all \(-1/3\le v\le2/3\),
\[
 F(v)-B(v)\ge a e^{-a} v^2/2 .
\]
Indeed the difference of the two cosines in the Taylor integrals
is \(\sqrt3\sin(\pi(1/3+sv))\ge(3/2)(1-s)\) for \(0\le s\le1\)
by concavity. Apply the exponential derivative bound and integrate
with weight \(1-s\). For \(x\in I\) keep only \(0<y<2\).
With \(m_j=\int_0^2 y^j d\nu(y)\), the two orders give a cost
of at least \(r(m_1-.2)U\) using \(e^{-a}\ge1-.1y\) and
\(\int_0^\infty y^2d\nu=2\). For \(J\) drop this cost.

For \(x\in G\), \(-1/6\le v\le1/3\). Thus
\(B(v)\le v^2/2\), and
\[
 F(v)\ge (v^2/2)e^{a(1-\pi^2/108)} .
\]
This follows from the quadratic cosine bound and Jensen with
density \(2(1-s)\). Use \(F(v)\) only against \(0<y<2\).
Since \(r(1-\pi^2/108)m_1/m_0>.9\), Jensen in \(y\) gives
a net diagonal cost of at least \((m_0-e^{-1.8})W\).

**Exterior mixed term.** On \(G^2\) the first exponential of (4)
is at most \(e^{a/2}\), since \(2/3+sv+tw\in[1/3,4/3]\).
Thus the total mixed contribution on \(G^2\) is at most
\[
 \left(\int_G e^{x^2/4}|z|\,d\nu\right)^2
 \le W\int_2^\infty x e^{-.9x}dx .
\]
This leaves more than \(.127W\) in the exterior diagonal cost.

**Other mixed terms.** Use \(2e^{xy}|z(x)||z(y)|\) after summing
over labels. On \(I^2\) this costs at most \(2(.1)e^{.01}U\),
leaving more than \(.47U\). On \(J^2\) the cost is at most
\(2 e^4 V<110V\). In both orders together, \(I,J\) cost at most
\(4e^{.2}\sqrt{.1UV}<1.6\sqrt{UV}\) for positive energies.
For \(I,G\) the bound is
\[
 4\sqrt{.1UW\int_2^\infty e^{-.7y}d\nu(y)}
                    \le .24\sqrt{UW}.
\]
For \(J,G\) it is at most \(28\sqrt{VW}\) since
\[
 \int_0^2\int_2^\infty e^{(2y-.9)x}d\nu(x)d\nu(y)<49 .
\]
For the last inequality bound \(y\) by the right endpoint on
256 equal subintervals with exact \(\nu\)-masses. At \(t=2y-.9\)
the inner integral is
\(e^{2t-2}+t e^{t^2/2}\sqrt{\pi/2}\operatorname{erfc}((2-t)/\sqrt2)\)
by completing the square.

Together the bound before the reserved negative term is
\[
 -.47U-.127W+110V+.24\sqrt{UW}+1.6\sqrt{UV}+28\sqrt{VW}.
                                                               \tag{5}
\]
Use Young's inequality spending \(.30U,.10U,.07W\) on the
three products respectively. This gives the first term of (2).
One may retain (5) or the signed integral (4) instead.

## AWC3. Arbitrary far widths

Use physical radii again. Call a pair comparable in this step if
\(\max(R,S)\ge16,\ \min(R,S)\ge .65\max(R,S)\), and let
\(\mathcal D\) be this symmetric set. It is contained in \(O^2\).
Here \(a>1100,\ \sqrt a\ge .77\max(x,y)\).
Write \(D=|z(x)-z(y)|,\ d_p=|p(R)-p(S)|\le D\).
The [CWF1 angular bounds](THREE_CELL_CLIPPED_WIDTH_FLOW.md#proof-of-the-negative-charge)
before any reserve give
\[
 N\ge
 \begin{cases}
 .10\sqrt a\,d_p^2,&\sqrt a D\le1,\\
 .33 d_p,&\sqrt a D>1 .
 \end{cases}
\]
Indeed the normalized Taylor factor there is at least
\(.58\min(1,1/(\sqrt a D))\) and
\(\rho_a=e^{-a}I_0(a)\le.41/\sqrt a\).

For a comparable pair with one endpoint outside \(G\), we have
\[
                H\le17(p(R)^2+p(S)^2)/\sqrt a .              \tag{6}
\]
If some fraction sum is below .08 or above 1.92 then
\(p(R)+p(S)\ge .32\). In the second case the two remaining
labels have combined sum below .08. Apply the
[CWF1 positive Taylor bound](THREE_CELL_CLIPPED_WIDTH_FLOW.md#positive-charge)
\(H\le.31(8/3)/\sqrt a\).
Otherwise all sums and their interpolations from \(2/3\)
stay .08 away from 0 and 2, giving
\(H\le(2/3)e^{-.03a}/\rho_a\). Use
\(\rho_a\ge.39/\sqrt a\) and \(\max(p(R),p(S))\ge1/30\).

For \(R\ge16\) define the conditional drift
\(d(R)=\mathbb E[1_{\mathcal D}\operatorname{sgn}(R-S)\mid R]\).
We use
\[
 d(R)\ge
 \begin{cases}
 .18hR,& hR\le5,\\
 .95,& hR>5 .
 \end{cases}                                                 \tag{7}
\]
Indeed \(S/h=|(rx+U_0,V_0)|\) for independent standard normals.
When \(|V_0|\le x\), use
\(\sqrt{x^2-V_0^2}\ge x-V_0^2/x\) and restrict to \(U_0\ge-rx\).
The probability loss at the upper endpoint is at most
\(1/(x\sqrt{2\pi})\). The noncomparable event requires a planar
normal displacement of length at least \(.27x\). The sign
expectation is therefore at least
\[
 2\Phi(hR/(1+r))-1-\sqrt{2/\pi}/x-6e^{-(.27x)^2/2}
 \ \ge\ 2\Phi(hR/2)-1-1/x .
\]
Use concavity up to \(hR=5\), \(1/x=h/R\le hR/256\), and
\(x\ge16/.36\) to obtain (7).

## AWC4. Integrating the drift and exceptions

By symmetry the integral of
\(1.4\operatorname{sgn}(R-S)p(R)^2\) on \(\mathcal D\) against
\(\omega\) is at most the integral of
\(.7d_p(p(R)+p(S))\). On large jumps \(.90N\) covers this.
On small jumps the cost beyond \(.90N\) is at most
\[
 \frac{1.4^2}{.36\sqrt a}\frac{p(R)^2+p(S)^2}{2}
\]
by completing the square. In the drift integral the possible
negative contribution from \(R<16\) costs at most \(1.4 C\).
Combining with (6), the integrated positive cost of comparable
pairs touching \(O\setminus G\), less \(.90N\) on **all**
comparable pairs, is thus bounded by
\[
 K\left(E+\frac{.36}{10.4}C\right)+1.4C
       -1.4\int_{R\ge16} d(R)p(R)^2\,d\mu,\qquad
 K=(34+1.4^2/.36)/.77 .
\]
This argument uses the marginal and reversibility of the same
radial law as (1).

On noncomparable pairs touching a bad endpoint at \(R\ge16\),
use \(H\le1\) from the aligned self-pairing at the mean widths,
and the preceding displacement tail. Both orders cost at most
\(.001 E\) since \(p(R)\ge1/30\) there. By (7),
\(1.4xd(R)\ge1.4\min(.18\cdot256,.95\cdot16/.36)>K+6.001\).
The total cost is therefore at most \(3.3 C-6 E\).
Any remaining pairs outside the AWC2 comparison touch
\(\mathcal B\), where we charge their positive term.
We still have at least \(.10N\) on every outer pair. This
proves (2).

## Scope

Run [the directed checks](check_three_cell_annular_width.py)
with python-flint and assertions enabled for the scalar inequalities.
The argument strengthens the
[nonlinear exterior comparison](THREE_CELL_NONLINEAR_EXTERIOR_WIDTH_COMPARISON.md)
in the exact anchoring case and retains the actual outer difference
cost in (2). The annular condition remains unproved for general
maximizers. In particular [the small-amplitude obstruction](THREE_CELL_LOCAL_ALIGNED_OBSTRUCTION.md)
precludes a universal sign proof by independent arc centering
alone. A uniform bridge still needs the interaction between the
labels' actual angular placements on the annulus.
