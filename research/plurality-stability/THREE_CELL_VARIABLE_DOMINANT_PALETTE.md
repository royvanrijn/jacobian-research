# Radius-variable subordinate widths

Let \(r\in[22/25,9/10]\) and take a balanced planar Gaussian
partition. At each radius in a measurable set \(B\), suppose the
circular widths are a permutation of
\[
        (1-2m(R),m(R),m(R)),\qquad 79/400\le m(R)\le81/400.
\]
At other radii the widths are equal thirds.
The large-label assignments and the angular sets are arbitrary,
and \(m\) may vary measurably on \(B\).
Then the regular simplex gains at least
\[
        \frac1{160}\int_B D_* \left(\frac{1-3m(R)}{2/5}\right)^2
                                                        d\nu(R).
                                                               \tag{VDP1}
\]
Here \(D_*\) is the same explicit positive row as in the
[dominant-width comparison](THREE_CELL_DOMINANT_WIDTH_PALETTE.md).
The equal-width uniqueness argument applies when \(B\) is null.

The proof keeps the exact ordinary balance of the variable
amplitudes. The two first-order effects appear as a difference
of positive operators. Bounding that difference uses the larger
operator bound rather than the sum.

## The centered field and angular contrast

Write \(m_0=1/5\), \(d_0=2/5\), \(d_m=1-3m\), and
\(\delta(R)=m(R)-m_0\) on \(B\).
For \(R\in B\) put \(h_i(R)=1_{\{J(R)=i\}}-1/3\), where \(J\)
is its large label, and put \(h_i=0,\delta=0\) off \(B\).
Define
\[
           v_i=(d_m/d_0)h_i,\qquad w_i=\delta v_i.
\]
Then \(\int v_i\,d\nu=0\) exactly and
\(\|w\|_* \le \epsilon\|v\|_*\), with
\(\epsilon=1/400\) and
\(\|v\|_*^2=\int D_*\sum_i v_i^2\,d\nu\).

Let \(f_p\) denote a centered circular cap of width \(p\),
and define angular functions
\[
 M_m=(f_{1-2m}+2f_m)/3,\quad
 g_m=f_{1-2m}-f_m,\quad G_m=(d_0/d_m)g_m.
\]
The independently aligned indicators on \(B\) are
\(M_m+v_iG_m\).
Use \(M_*=f_{1/3}\) and zero \(v_i\) off \(B\).
At two radii the label-summed angular pairing splits into
the mean pairing and the contrast pairing.
Angular Cauchy--Schwarz bounds the mean pairing by the
average of its two self-pairings. Subtract the simplex value
to obtain
\[
 I_r-S_r(T)
 \le \sum_i\langle v_iG_m,T_r(v_iG_m)\rangle
                     -\tfrac32\int \widetilde D_{r,m}\sum_i v_i^2\,d\nu,
 \qquad
 \widetilde D_{r,m}=(d_0/d_m)^2 D_{r,m}.                       \tag{VDP2}
\]
The diagonal row \(D_{r,m}\) is the row of the difference
between the one-third arc self-sum and \(3\langle M_m,U_aM_m\rangle\),
as in the [width chord](THREE_CELL_WIDE_DOMINANT_PALETTE.md).
The parameter \(m\) in that row is the local \(m(R)\).
The proof of row monotonicity there holds for each such \(m\).
Thus the row in (VDP2) can be frozen at \(r=22/25\).
The contrast energy is a nonnegative Hermite series of a
fixed field, even when \(m\) depends on radius. It can be
bounded above at \(r=9/10\).

For each angular harmonic, expand
\[
       G_m=G_0+\delta H+E_m,\qquad
       G_0=g_{m_0},\quad H=g'_{m_0}+(3/d_0)g_{m_0}.
\]
The derivatives here may be read in angular Fourier
coefficients. The finite bounds below ensure convergence
in the seminorm
\(\|F\|_T^2=\sum_i\langle F_i,T_{9/10}F_i\rangle\)
for the first derivative and the remainder, so this
expansion is valid in that seminorm.

## The signed first-order comparison

Let \(K_{01}\) be the radial kernel obtained from the angular
pairing \(\langle G_0,U_a H\rangle\) at \(r=9/10\).
Let \(D'_0\) be the derivative in \(m\) at \(m_0\) of
the frozen normalized row \(\widetilde D_{22/25,m}\).
The first-order contribution to the bracket in (VDP2),
after dividing by \(3/2\), is
\[
          2\sum_i \left\langle v_i,
                   \big(\tfrac23 K_{01}-\tfrac12 D'_0 I\big)w_i
                                                 \right\rangle_\nu .
                                                               \tag{VDP3}
\]
In the weighted radial space with squared norm
\(\int D_* f^2\,d\nu\), the absolute norm of this cross
operator is at most \(21/5\).

Here are the signed angular densities that prove the bound.
Use \(x\in[0,1]\) for angular displacement divided by \(\pi\).
The unnormalized densities for \(K_{01}\)'s angular part
and for the normalized diagonal derivative are respectively
\[
 \begin{split}
 P(x)&=\begin{cases}
  3/2-15x/2&x\le2/5,\\
  -2+15x/4&2/5<x\le4/5,\\
  -1/2&4/5<x
 \end{cases},\\
 V(x)&=\begin{cases}
  2-10x&x\le2/5,\\
  16/3-10x&2/5<x\le2/3,\\
  -29/3+25x/2&2/3<x\le4/5,\\
  1/3&4/5<x .
 \end{cases}
 \end{split}
\]
They follow by differentiating
\([F_a(s+t)-F_a(s-t)]/2\), where
\(F_a''(y)=e^{a\cos(\pi y)}\), in the arc overlap expressions.
For the cross density the raw derivative
\(\langle g_{m_0},U_a g'_{m_0}\rangle\) has densities
\(-3/2,-1/2,-2\) on the three pieces of \(P\).
Add \(15/2\) times the base contrast density.
For \(V\), the unnormalized derivative of \(D_m\) has density
\(-2\) through \(2/5\) and \(4/3\) afterward.
Add 15 times the base row density.

Both \(P\) and \(V\) have mean zero. Their cosine-power moments
are nonnegative. For \(P\), the cumulative integral of its
even fold \(P(x)+P(1-x)\) is nonnegative on \([0,1/2]\)
and zero at the last point: check the pieces separated by
\(1/5,2/5\).
Its odd fold has one sign change from positive to negative,
at \(1/5\), and its first cosine moment is positive.
For \(V\), the cumulative integral of its odd fold is
nonnegative, checking the pieces separated by
\(1/5,1/3,2/5\).
The cumulative integral of its even fold changes sign once,
from positive to negative at \(3/8\), and is zero at the
last point. Its even cosine moment of order two is positive.
Integration by parts gives positivity of all higher even
moments. In this comparison the order-two integral has
weight \(\sin(\pi x)\cos(\pi x)\), and a higher order
multiplies that weight by a decreasing positive factor.
The odd one-sign-change comparison for \(P\) works by
multiplying the first cosine moment by a decreasing power.
The checker verifies the two strict starting moments.

Thus \(K_{01}\) is positive semidefinite by its positive
rank-one radial expansion, and has a nonnegative kernel.
The diagonal derivative \(D'_0\) is nonnegative.
The verifier bounds the row of \((2/3)K_{01}\) by \((21/5)D_*\),
and \(D'_0/2\) by the same bound.
On \(R\le4\) this uses 250 positive cosine-power terms with
an explicit two-parity tail, divided by \(R\) as in (DP4).
On \(R>4\), the angular suprema and the lower row \(5/21\)
suffice, since \(\sup P=3/2\) and \(\sup V=2\).
A row bound is an operator bound for the nonnegative kernel
by the inequality \(2|f(R)f(S)|\le f(R)^2+f(S)^2\).
The difference of two positive operators bounded by
\((21/5)I\) lies between \(-(21/5)I\) and \((21/5)I\).
This gives the claimed cross norm in (VDP3).

## The weighted amplitude constraint

The base comparison (DP4) controls \(G_0v\), since \(v_i\)
are ordinarily centered.
The rank modal bound now keeps the allowed amplitude
\(\alpha=d_m/d_0\in[157/160,163/160]\).
For a centered label axis, write
\(\chi=\alpha(1_A-\tfrac12 1_E)\), \(E=B\setminus A\).
Exact balance is \(\int\chi\,d\nu=0\).
The verifier proves
\[
     \left(\int\chi e^{-R^2/2}\,d\nu\right)^2
                  \le \tfrac6{25}\int_B D_*\alpha^2\,d\nu .
\]
As in (DP5), subtract a price using the exact balance.
The three pointwise options, for each sign and amplitude
\(\lambda\), are zero and two concave quadratics in \(\alpha\).
Maximize each over its actual interval. This keeps the
linear amplitude term and the quadratic budget coupled.
For small \(\lambda\) take price one, using \(\alpha\ge157/160\);
for \(\lambda\ge51/100\) use the median price \(1/2\) and
\(\alpha\le163/160\).
For intermediate intervals a single dyadic price is tested
at the endpoints against the tangent to \(\lambda^2\).
Convexity of the support integral proves the whole interval.
The maximum directed ratio is below \(0.942336\).
Combining the six label axes gives
\[
 \sum_i\langle v_i,e^{-R^2/2}\rangle_\nu^2\le\tfrac8{25}\|v\|_*^2.
\]
Therefore the normalized base coefficient is at most
\(4/5+(11/25)(8/25)=588/625\).

## Uniform nonlinear errors

For the squared \(H\)-term, its angular self-pairing before
normalization is nonnegative from its squared Fourier
coefficients. Its atom part is
\[
       \tfrac52e^a+4e^{a\cos(6\pi/5)}
                   +\tfrac52e^{a\cos(2\pi/5)} .
\]
Its continuous angular density's positive part has mass
\(1/4\) supported on \([2/3,4/5]\). Indeed the density is
15 times the raw cross density above plus \(225/4\) times
the base contrast density. Thus the whole self-pairing is
bounded above by \((5/2)e^a+(17/4)+(5/2)e^{31a/100}\).
The radial kernels with those three exponential factors have
weighted operator bounds at most \(80,18,23\), respectively.
It follows that \(\|Hw\|_T\le19\|w\|_*\), and that its squared
form has bound \(334\|w\|_*^2\).

For completeness, write \(d=1-r^2,\beta=r/d\) and
\(\gamma=(1-r)/(2(1+r))\) at \(r=9/10\).
For the kernel with exponential \(e^a\), changing to
Lebesgue measure gives the symmetric kernel
\[
         d^{-1}u(R)u(S)e^{-\beta(R-S)^2/2},
         \qquad u(R)^2=(R/D_*(R))e^{-\gamma R^2}.
\]
Use the Schur test with weight \(u\). For the additional factor
\(a=\beta RS\) use weight \(Ru(R)\).
Their bounds are at most \(80\) and \(14000\), respectively.
The verifier maximizes the elementary weights on the core
panels and uses the maxima of \(R e^{-\gamma R^2}\) and
\(R^3e^{-\gamma R^2}\) on the exterior.
For exponential coefficient \(0\le c<1\), use
\(cRS\le c(R^2+S^2)/2\) and
\(R/D_*\le6(1+R)\) to obtain the rank-one integral bound.
This gives the constants for coefficients zero and \(31/100\)
above.

The angular mean of \(G_m\) is the constant \(d_0\).
For integer \(l\ge1\) its Fourier coefficient is
\((d_0/d_m)[\sin(\pi l(1-2m))-\sin(\pi l m)]/(\pi l)\).
Its second derivative in the allowed interval is bounded
in absolute value by \(17l+48+80/l\), by differentiating
this expression. Taylor's integral bound then applies to
each remainder coefficient with factor \(\epsilon^2/2\).
The positive angular Bessel kernels and
\(2\sum_{l\ge1}l^2 I_l(a)=a e^a\),
\(2\sum_{l\ge1} I_l(a)\le e^a\) give
\[
     \|vE_m\|_T\le
          \frac{\epsilon^2}{2}\big(17\sqrt{14000}
                       +128\sqrt{80}\big)\|v\|_*
          \le 1600\epsilon^2\|v\|_*.
\]
Use the triangle inequality over the positive harmonic
quadratic forms. This estimate holds with different
Taylor coefficients at each radius.

The normalized diagonal row has second derivative in \(m\)
bounded in absolute value by \(4400D_*\).
For the raw angular density \(j_m\) of \(D_m\), one has
\(|j_m|\le3/10\) and mean zero. Its \(m\)-derivative has
density bounded in absolute value by 2 and mean zero:
on the full interval it is
\[
 \tfrac43-\tfrac23 1_{\{x<4m\}}+\tfrac23 1_{\{x<1-m\}}
            -2 1_{\{x<1-3m\}}-\tfrac43 1_{\{x<2m\}}.
\]
The ordering of the first and last pairs of thresholds
gives the bound 2.
In a normalized angular tilt, a mean-zero density with
absolute bound \(C\) has expectation bounded by
\(C\min(1,a)\). This follows by the covariance bound on
the derivative with respect to the tilt.
The second derivative of the raw diagonal is bounded by
\(36\min(1,a)\): differentiate the arc primitive twice,
subtract the zero constant coefficient at \(a=0\), and use
\(e<3\) for \(a\le1\). For \(a\ge1\), all the exponents
in that derivative have cosine at most \(1/2\), and
\(I_0(a)\ge e^{a/2}/3\).
The derivative bounds for the factor \((d_0/d_m)^2\) give
a combined upper angular bound \(211\min(1,a)\).
Finally \(a=\eta|Z+\eta e|\) under the radial conditioning,
with \(\eta=rR/\sqrt{1-r^2}\), so
\(\mathbb E a\le(9/2)R^2+(27/10)R\).
The row checks against \(D_*\) give the constant \(4400\),
including the tail using \(D_*\ge5/21\).

## The combined deficit

The linearized contrast norm is at most
\((6/5+19\epsilon)\|v\|_*\), using the base and \(H\)-bounds.
Let \(e_*=1600\epsilon^2\).
After dividing the stability gain by \(3/2\), the normalized
upper coefficient before subtracting \(\|v\|_*^2\) is bounded by
\[
 \frac{588}{625}+\frac{42}{5}\epsilon+\frac23(334)\epsilon^2
       +\frac23[2(6/5+19\epsilon)e_*+e_*^2]+2200\epsilon^2
       =\frac{119237}{120000}<\frac{159}{160}.
\]
The terms are the base form, signed cross, squared first
derivative, quadratic-form remainder, and diagonal remainder,
respectively.
Since \(\sum_i v_i^2=(2/3)(d_m/d_0)^2 1_B\), this proves (VDP1).

All positive radial kernel and modal calculations use the
same directed row as (DP4).
The checker reuses the established DP operator. Its optional
operator replay verifies that dependency afresh.

[Directed replay](check_three_cell_variable_dominant_palette.py).
