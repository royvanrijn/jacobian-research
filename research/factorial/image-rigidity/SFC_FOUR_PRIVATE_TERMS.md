# Four private linear variables with homogeneous monomial factors

Consider \(F=\sum_{i=1}^4 c_i X_iY^{a_i}\), where the \(X_i\)
are separate variables, independent of \(Y\), and the four
nonnegative integer core columns \(a_i\) have a common degree.
Group equal cores, denoting their multiplicities by \(r_g\)
and their positive-entry counts by \(t_g\).

**Theorem.** Over characteristic zero every sufficiently late
window of the actual support size has a nonzero ordinary factorial
moment, except possibly in these two configurations, up to labeling:
\[
\begin{array}{c|c}
 (r_A,r_B,r_C)&\text{positive-entry counts}\\ \hline
 (3,1,0)&t_B=t_A+4\\
 (2,1,1)&t_B=t_C=t_A+2 .
\end{array}                                                       \tag{1}
\]
In particular the conclusion holds for **all** equal counts,
including fully shared cores, and for all lists of cores in
one or two variables. The threshold is uniform under the bounds
of the [repeated-core theorem](SFC_REPEATED_CORES.md).
The two rows of (1) are necessary patterns for unbounded failures.
They are not examples of zero windows.

This extends the distinct-core result in the
[mixed coefficient comparison](SFC_MIXED_COEFFICIENT_DECAY.md).
The main issue is a pair of contributions whose leading arguments
can approach opposition. We use the distances to the two
other labels to compare the remaining angular margin with
the error of the limiting test.

## Setup and the angle from an outside label

Suppose there were failures along an unbounded sequence.
Use the notation and subsequences of (1)–(7) of the repeated-core
proof. The cases of at most three active labels, all distinct cores,
and a single core are already proved there or in the mixed comparison.
Write \(I\) for the selected cluster, \(p\) for its maximizing label,
and \(I_g=g\cap I,\ b_g=|I_g|\). Thus
\[
 e_g=\lim E_g/H,\qquad
 E_g=n^{\lambda_g+b_g-1}
            \prod_{j\in g\setminus I}(1-q_j/q_p)^{-1},
 \qquad H=\max_{g:I_g\ne\varnothing}|E_g|
\]
for the groups meeting \(I\), with
\(\lambda_g=(t_g-\min_f t_f)/2\).
A group contributes if \(e_g\ne0\). At least two groups
contribute. With \(w_i=\lim n(q_i/q_p-1)\) on \(I\), the function
\[
        \sum_g c'_g z^{\lambda_g}[w_i:i\in I_g]e^{z w},
                 \qquad c'_g=e_g F_g(1),                       \tag{2}
\]
summed over contributing groups, has a zero of order at least
\(|I|\) at \(z=1\). This uses homogeneity in (3)–(4) there.

In comparing the directions of \(c'_A,c'_B\), labels of \(I\)
give positive factors in \(F_g(1)\). For an outside label \(j\)
write \(u_j=q_j/q_p\), so \(|u_j^*|\le1\). Set \(\beta_{gg}=1\)
for this comparison. Apart from positive multipliers the factor
for \(j\) in the ratio of the two weights has the limiting
direction of
\[
            \frac{1-\beta_{Bf}u_j}{1-\beta_{Af}u_j},
                        \qquad j\in f .                         \tag{3}
\]
It has argument in the closed interval
\([-\pi/2,\pi/2]\) in the limit. In fact if both betas are
strictly below one in the limit, the two arguments being
subtracted have the same weak sign and moduli strictly below
\(\pi/2\). The same strict bound holds with a beta equal to
one when \(u_j^*\ne1\).

When \(u_j\to1\) and \(j\) belongs to one of the two groups,
we use a stronger observation. Let \(i\in I_f\) belong to
that contributing group. Its weight \(W_i\) in (1) of the
repeated-core proof is comparable to \(W_p\), by the comparison
with \(E_f/H\) in that proof. The label \(j\) is kept. Each
factor from a label in another group in \(I\) gains a factor
comparable to \(n|1-u_j|\) in \(W_j/W_i\). A factor from
the one possible further outside label \(l\) in a different
group has ratio
\[
                         d_{jl}/d_{il}.
\]
If this ratio is bounded below, maximality therefore forces
\(|u_j|^n\to0\), giving the asserted weak angle bound.

For completeness even when that ratio tends to zero, we have
\(d_{il}=O(|1-u_j|)\) in this case and \(d_{jl}\ge1/n\).
So \(W_j/W_i\gg |u_j|^n\) and \(|u_j|\le1+O(1/n)\).
Since \(n|1-u_j|\to\infty\), the direction of \(1-u_j\)
still has nonnegative real part in the limit. These arguments
also work with no further outside label or with \(l\in f\),
when the possible loss is absent.

## Two labels in the selected cluster

Here \(I\) contains one label of each of two groups \(A,B\).
The value and first derivative in (2) force
\[
                       w_A+\lambda_A=w_B+\lambda_B
\]
where \(w_g\) denotes the sole displacement in \(I_g\).
Consequently \(c'_A/c'_B\) must be negative real. In view of
(3), both outside arguments must tend to the same endpoint
\(\pi/2\) or \(-\pi/2\). Thus both outside labels are in
\(A\cup B\), both \(u_j\to1\), and if they are in different
groups then \(1-u_j\) tend in opposite imaginary directions.
In this last case \(d_{jl}\gg d_{il}\) for the other outside
label \(l\). In all cases we obtain
\[
       |u_j|^n\to0,\qquad
       n(1-|u_j|)\to\infty,\qquad
       \eta=\min_{j\notin I}|1-u_j|,\qquad n\eta\to\infty .       \tag{4}
\]

We give the quantitative details needed at this endpoint.
Uniformly for \(x\) near \(q_p\) and \(z\) near one the amplitude
in (5) of the repeated-core proof satisfies
\[
 n^{-\lambda_g} A_g(x,nz)=
     z^{\lambda_g}K_g\prod_{f\ne g}\prod_{j\in f}
                (1-\beta_{gf}q_j/x)^{-1}+O(1/n).                \tag{5}
\]
Here the parameters on the right are the actual ones along
the sequence. A proof with uniform error is given below.

For the two tests \(k=0,1\) of the repeated-core proof the sum
of the normalized outside contributions is \(O(1/(n\eta))\)
by the bound after (7) there. Write
\[
 C_g=(E_g/H)K_g\prod_{f\ne g}\prod_{j\in f}
                (1-\beta_{gf}q_j/q_p)^{-1},\qquad
 w_{g,n}=n(q_i/q_p-1)\quad(i\in I_g).
\]
On the inner circles in that proof the normalized polynomial
and its fixed derivatives differ from \(w^k\) and its derivatives
by \(O(1/(n\eta))\), since the outside factors are at distance
at least \(\eta |q_p|\) and the degree group is unique.
Each same-group outside denominator has the same relative
error on replacement by its value at \(q_p\). The exponential
approximation to \((1+w/n)^{n+r_g-1}\) costs \(O(1/n)\).
Equation (5) gives the finite-difference estimate (6) there
with error \(O(1/n)\) and the current parameters, by Cauchy
estimates and the bounded displacement on the circle. Taking
the single residue for each inner label gives
\[
 \sum_{g=A,B} C_g e^{w_{g,n}}=O(1/(n\eta)),\qquad
 \sum_{g=A,B} C_g e^{w_{g,n}}(w_{g,n}+\lambda_g)=O(1/(n\eta)).
\]
Both summands in the first equation are bounded away from zero.
Subtracting a multiple of that equation from the second yields
\(\Im(w_{A,n}-w_{B,n})=O(1/(n\eta))\).
Thus the direction of \(C_A/C_B\) is within \(O(1/(n\eta))\)
of the negative real ray.

The factors of this ratio from \(I\) have arguments \(O(1/n)\).
Since \(|u_j|<1\), the absolute argument in (3) for an exterior
label is at most \(|\arg(1-u_j)|\), by monotonicity of the argument
along the segment from \(1\) to \(1-u_j\). Its deficit from
\(\pi/2\) is at least \((1-|u_j|)/|1-u_j|\) by taking the sine
of the deficit. For the label attaining \(\eta\) this exceeds
every fixed multiple of \(1/(n\eta)\) eventually, by (4).
The two arguments cannot approach opposition as required.

### The rate in the amplitude estimate

We prove (5) without a bound on the number of core coordinates.
In the layer sum before (6) of the repeated-core proof put
\(t=nz,\ h=\sum_{j\notin g}k_j,\ T=\sum_{f\ne g}\sum_{j\in f} k_j S_{gf}\).
Thus \(T\ge s_0 h\). The terms with \(T>C\log n\) cost
\(O(n^{-2})\) for a sufficiently large fixed \(C\).
Indeed the first inequality in (13) of the mixed comparison
and its disk bound (4) give \(e^{-c T}\) for the factorial
ratio, with \(c>0\) uniform. Take \(|x|\) close enough to
one to absorb the base ratios into half that exponent.
The other amplitude factors are bounded since \(h\le L\log n\).
The geometric series on the right of (5) has the same tail
estimate by \(\beta_{gf}\le e^{-S_{gf}/2}\), including the
tail \(h>L\log n\) by choosing \(L\) large.

At \(T\le C\log n\) put \(a=a_{\nu g}\) in row \(\nu\),
\(u_\nu=\sum_{f\ne g}\sum_{j\in f}k_j(a_{\nu f}-a)\), and let
\(D=\sum_{a=0}u_\nu\le T\). By equal degrees the remaining
shifts sum to \(-D\). Relative to the pure amplitude the exact
term, with the factors \(\prod (q_j/x)^{k_j}\) removed, is
\[
 t^{-D}\prod_{a=0}u_\nu!\,
 \prod_{f\ne g}\prod_{j\in f}
       \left(\frac{\prod_{a>0}a^{a_{\nu f}}}{L_f}\right)^{k_j}
 \prod_{a>0} V_{a,u_\nu}(1/t),                                  \tag{6}
\]
where \(V\) is the finite shift product (2) of
[the higher order comparison](SFC_FIVE_TERM_WEIGHT_CANCELLATION.md).
This follows by the Gamma recurrence also at complex \(t\):
in the product of \(R(t)\) with the pure amplitude ratios,
the pure Gamma powers cancel, leaving the central shifted
ratios and powers of \(L_g/L_f\). All logarithms agree by
continuation from the positive axis.

For \(a>0\) the ratio \(\max(a,a_{\nu f})/a\) for a contributing
\(f\) is at most \(2+4T\) since a gap at least half the larger
forces that larger entry to be at most \(4T\). Hence
\[
 \sum_{a>0}u_\nu^2/a\le h(2+4T)T .
\]
Since the shifts are integers the sum with \(|u_\nu|\) is
bounded by the same quantity. The logarithm of the last
product in (6) is \(O(h(2+4T)T/n)\) by summing the logarithms
of \(1+l/(ta)\) at the signed shifts. Their increments have
modulus \(o(1)\) uniformly by the preceding estimate.

If \(D=0\) the middle product in (6) is exactly
\(\prod\beta_{gf}^{k_j}\) over the indicated labels. If \(D>0\)
it is at most \(e^{D-(T-D)/2}\), since on the positive rows
the sum of the weighted gaps is \(-D\) and the convexity loss
is at least \((T-D)/2\). The zero rows only add inverse
integer powers. Thus the product with the first two factors
is at most \(e^{-T/2}(2e^{3/2}D/n)^D\) using \(D!\le D^D\).
For \(1\le D\le C\log n\) this is \(O(e^{-T/2}/n)\):
the last power decreases in \(D\) on this interval for large
\(n\). The corresponding geometric term vanishes. Summing
the errors gives \(O(1/n)\) by the exponential in \(T\)
and the polynomial count of layers at each \(h\).
The pure amplitude contributes its own \(O(1/n)\) after scaling
by the Stirling estimate of the mixed proof. This proves (5).


## At least three labels in the selected cluster

There is at most one outside label. For any two contributing
groups \(\Re(c'_B/c'_A)\ge0\) by (3). Thus two contributing
singletons in \(I\) alone are impossible by the first derivative
argument above.

### A pair and a singleton

Suppose the only contributors have \(b_A=2,b_B=1\).
There may also be a label in a group with zero limiting
coefficient. From the formula for \(E_g\), the possible
outside factor has modulus bounded below and \(o(n)\).
Thus comparability and half-integrality give
\[
           \delta=\lambda_B-\lambda_A-1\in\{-1/2,0,1/2\}.
\]
Write the displacements as \(a+x,a-x,a+v\). After removing
nonvanishing factors from (2) we need a zero of order at
least three at one of
\[
 \frac{\sinh(xz)}{xz}+C z^\delta e^{vz},\qquad
                  C=c'_B/c'_A\ne0,\quad\Re C\ge0 .
\]
The quotient is one at \(x=0\). In that case the first two
logarithmic derivatives give \(\delta=v=0\), contradicting
the value. For \(x\ne0\) the quotient is nonzero at one and
its second logarithmic derivative there is
\(1-x^2/\sinh^2 x=-\delta\). Consequently
\[
 \sinh x=\epsilon a_0 x,\quad a_0=(1+\delta)^{-1/2},\quad
 v=x\coth x-1-\delta,\quad C=-\epsilon a_0 e^{-v},
                     \qquad \epsilon=\pm1 .
\]
Real \(x\) gives \(\epsilon=1\) and real \(v\), a contradiction.
For \(x=iy\) we have \(|y|\le1/a_0\le\sqrt{3/2}<\pi/2\),
with the same contradiction.

Otherwise take \(x=u+iy\), \(u,y>0\), using negation and
complex conjugation. Then
\[
 \cos y=\epsilon a_0 u/\sinh u,\qquad
 \sin y=\epsilon a_0 y/\cosh u,\qquad
 \Im v=y\tanh u .
\]
Write \(y=k\pi+\theta\) with \(0<\theta<\pi/2\) and
\((-1)^k=\epsilon\). For \(k=0\) clearly
\(0<\Im v<\pi/2\). For \(k\ge1\) we have
\(\cosh u\ge a_0\pi\), so \(e^{-u}/a_0\le1/(a_0^2\pi)<1\).
Thus \(y(1-\tanh u)=e^{-u}\sin\theta/a_0<\theta\).
In both cases \(k\pi<\Im v<k\pi+\pi/2\) and
\(\Re C<0\), as required for a contradiction.

### Three singletons with one outside label

Let \(A,B,C\) each contribute one label to \(I\). By the
distinct-core case we may assume that the outside label repeats
\(A\). Write \(u_j\to u^*\) for this label. If \(u^*\ne1\),
comparability forces the three \(\lambda_g\) to coincide.
After division by that common power of \(z\), (2) becomes
a sum of three exponentials. Its coefficients are positive
multiples of \((1-\beta_{gA}^*u^*)^{-1}\), with
\(\beta_{AA}^*=1\). They have positive real part, so grouping
equal displacements leaves nonzero coefficients. The Vandermonde
matrix on the distinct displacements rules out the required
vanishing.

For \(u^*=1\), comparability and \(n|1-u_j|\to\infty\)
give \(\lambda_B=\lambda_C=\lambda_A+1/2\).
All factors in \(F_g(1)\) are positive. Removing the power
and exponential at \(A\), we obtain
\[
      a+z^{1/2}(b e^{u z}+c e^{v z}),\qquad
          a\ne0,\quad\Re a\ge0,\quad b,c>0 ,
\]
using the limiting direction in (3). Put \(X=u+1/2\)
and \(Y=-(v+1/2)\). The two derivative equations read
\[
 b e^X X=c e^{-Y}Y,\qquad
 b e^X(X^2-1/2)+c e^{-Y}(Y^2-1/2)=0 .
\]
By the value equation \(b e^X+c e^{-Y}\ne0\). Subtracting
\(X-Y\) times the first equation in zero form from the
second gives \(XY=1/2\). Interchanging the two exponentials
sends \((X,Y)\) to \((-Y,-X)\). Take \(R=|Y|\le1/\sqrt2\).
Then
\[
           -a=c e^{-1/2-Y}(1+2Y^2),\qquad
                     e^{X+Y}=2(c/b)Y^2 .
\]
Real \(Y\) is impossible by the first equation. Otherwise
the distance of \(2\arg Y\) to \(2\pi\mathbb Z\) is at least
\(2|\Im Y|/R\). By the second equation this is at most
\(|\Im(X+Y)|=|\Im Y|(1/(2R^2)-1)\).
So \(1/2-R^2\ge2R\), whence \(R<1/4\). The right side
of the first equation has absolute argument at most
\(R+\arcsin(2R^2)<\pi/2\), again impossible.

### Four labels with no outside label

The contributing groups are exactly those maximizing
\(\lambda_g+r_g-1\), and all their \(c'_g\) are positive.
For multiplicities \((2,2)\) a tie forces equal \(\lambda_g\).
Removing the common power from (2) gives
\[
   c'_A[w_1,w_2](e^w P(w))+c'_B[w_3,w_4](e^w P(w))=0
\]
for every polynomial \(P\) of degree below four by taking
linear combinations of the first four Taylor coefficients.
Choose the Hermite interpolant to \(w e^{-w}\) at the four
nodes with repetitions. It exists since the kernel of the
interpolation map consists of multiples of the product of
the four linear factors. Both divided differences then equal
one, a contradiction.

For \((2,1,1)\) the cases of just two contributors have
already been excluded. A three-way tie is precisely the
second row of (1). For \((3,1)\) a tie is the first row.
This completes the proof.

## Remaining tests and checks

In the two cases in (1), an unbounded sequence would require
a zero of order at least four at \(z=1\) in the respective
line below, with positive real \(C,D\) and complex nodes:
\[
 \begin{split}
 [w_1,w_2,w_3]e^{z w}+C z^2 e^{v z},\\
 \frac{\sinh(xz)}{xz}+C e^{u z}+D e^{v z}.
 \end{split}
\]
These follow by dividing out common factors in (2). The proof
leaves both tests open, as well as early windows in general.

The [supplementary checker](verify_sfc_four_private_terms.py)
compares (6) to direct shifted factorials and checks the
derivative eliminations and interpolation by rational identities.

~~~sh
python3 research/factorial/image-rigidity/verify_sfc_four_private_terms.py
~~~
