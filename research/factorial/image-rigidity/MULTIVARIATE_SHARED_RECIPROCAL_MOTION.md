# Fully shared binomials by a reciprocal series at a root

Take distinct ordinary exponent columns in any finite dimension.
Delete equal rows and suppose every remaining pair \((a_i,b_i)\)
has positive integer entries. Put
\[
 d_i=b_i-a_i,\quad S=\sum_i\frac{d_i^2}{\max(a_i,b_i)},\quad
 Q_m(u)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,u^k .
\]

**Theorem.** For \(S\le1/12\), the roots of \(Q_n,Q_{n+1}\) have
disjoint arguments for every positive integer \(n\). At \(n\ge14\)
the smaller angular distance in radians between **any** two roots
of the respective orders is greater than
\[
                       \frac{\sqrt S}{4n(n+1)} .                 \tag{1}
\]
Every root at order \(m\ge14\) is simple. For \(n\ge14\)
the arguments in \((0,2\pi)\) strictly alternate, starting
and ending with order \(n+1\). Within either order the angular
gap exceeds twice the bound in (1). In particular SFC(2)
holds on these supports over any characteristic-zero field by
rational Bézout identities. The comparison allows independent
positive rescaling of the two variables in the root equations.

For example, the rows \((18,19),(36,35)\) have
\(S=1/19+1/36<1/12\). The single row \((11,12)\)
attains the endpoint. The signs can be mixed and neither total
degree nor the number of rows is bounded. The circle theorem of
[Kabluchko, Lemma 2.1](https://arxiv.org/pdf/2203.05533v3)
applies to the quadratic Gaussian model. Here we retain the exact
factorial ratios. We use the [motion from Hermite roots](MULTIVARIATE_SHARED_HERMITE_MOTION.md)
for the initial polynomial, and improve the initial gap. The
main change is to divide out most of the forward shifts in the
moment recurrence. The reciprocal series left after this division
has a small quadratic coefficient even when one factor dominates.
The velocity has a real leading term. Following that straight
line makes the displacement estimate smaller. To control the
difference of velocities we eliminate a finite block of moments
backwards, keeping real polynomials in a single complex variable.
This permits cancellation between the factorial and logarithmic
terms before taking absolute values. We use the full velocity
for the difference estimate, including the leading term.

Use the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
as in the Hermite proof for \(n<14\). In the rest of the proof
\(N=n+1,\ n\ge14,\ m=n,N,\ h=1/m,\ H=1/n_0\).

Here \(n_0\) is the lower endpoint of the applicable order
range in the Hermite gap lemma below.

## The path and its orientation

Set \(X=\sum_i d_i^2/a_i\). For a row with \(D=|d_i|\) take
\(D\) factors
\[
 \sigma=\operatorname{sign}d_i,\qquad
 c=\frac{D}{a_i X},\qquad \nu=\frac{\ell}{a_i X},
 \quad\begin{cases}
 1\le\ell\le D & \sigma=+1,\\
 0\le\ell<D & \sigma=-1.
 \end{cases}
\]
Thus \(\sum c=1,\ 0\le\nu\le c\). Write
\[
 d=\sum\sigma c^2,\quad e=\sum c^3,\quad p=\max c,\qquad
 \gamma=(1-d)/2,\quad \beta=1-\gamma .
\]
Choose the orientation with \(d\ge0\), interchanging the
columns if necessary. Indeed before division by \(X^2\) the
positive terms use the smaller row denominator and the negative
ones the larger. Adding the two unnormalized signed sums gives
a positive number. Reversal just inverts roots. We prove (1)
with \(\sqrt X\) in place of \(\sqrt S\) whenever
\[
                        X\le1/11
\]
in this orientation, with no restriction on the largest mass \(p\).
Indeed \(S\le X\le S/(1-S)\) for \(S<1\), by
\(|d_i|/\max(a_i,b_i)\le S\). All endpoints are included.

Useful bounds are
\[
 0\le d\le\sum c^2,\qquad d^2\le e\le(1+3d^2)/4.                 \tag{2}
\]
The lower bound on \(e\) is Cauchy with masses \(c\). For
\(p\le1/2\) use \(e\le p^2\). For \(p>1/2\) the largest factor
is increasing, \(d\ge p^2-(1-p)^2=2p-1\), and
\(e\le p^3+(1-p)^3\). In particular all decreasing factors have
\(c\le1/2\).

Take \(0\le\lambda\le\sqrt X\), and put
\[
 G(t)=\prod(1+\sigma ct/(1+\sigma\nu v))^\sigma,\quad
 v=\lambda^2 h,\qquad
 p_0=1,\quad(k+1)p_{k+1}=(m-k)G(\lambda^2 kh)p_k .
\]
The roots of \(\sum p_k u^k\) at the endpoint are those of
\(Q_m\) after positive rescaling, by consecutive ratios.
Write \(u=-\exp(\lambda z)\). The initial roots in \(z\) are the
zeros of \(\mathrm{He}_m(z/(i\sqrt h))\), with probabilists'
Hermite polynomials. Indeed the [initial expansion](MULTIVARIATE_SHARED_HERMITE_MOTION.md#the-path-from-a-multiple-zero)
uses \(-1/(1-\lambda z_{\rm old})\), where
\(z_{\rm old}=(1-e^{-\lambda z})/\lambda=z+O(\lambda)\).
After removing the common power \(\lambda^m\) that expansion
is analytic with simple initial zeros. Hence the branches
start analytically, purely imaginary and of modulus less than
two at zero.

## A stronger Hermite gap

**Lemma.** For any pair of starting roots at orders \(n,N\),
\[
         |z_n(0)-z_N(0)|>g_0/(nN),\qquad |z_m(0)|<Z_0^*.          \tag{3}
\]

| Range of \(n\) | \(n_0\) | \(n_1\) | \(Z_0^*\) | \(g_0\) | \(b_0\) | \(k\) | \(c_0\) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 14–21 | 14 | 22 | 1.73 | 2.9 | 6 | 11 | .8 |
| 22–34 | 22 | 35 | 1.80 | 2.9 | 6 | 11 | .8 |
| 35–99 | 35 | 100 | 1.90 | 4 | 8 | 32 | 1.1 |
| 100–299 | 100 | 300 | 1.95 | 6 | 11 | 32 | 1.6 |
| 300 and above | 300 | \(\infty\) | 2 | 8 | 15 | 50 | 2.2 |

Here \(1/n_1\le h\le H\), using \(1/\infty=0\).
For the finite height bounds the [checker](verify_multivariate_shared_reciprocal_motion.py)
tests positive definiteness of \(Z_0^*I\) minus the Hermite
matrix of order \(m\), with zero diagonal and edges
\(\sqrt{i/m}\), \(1\le i<m\), by exact rational pivots.
For larger orders use the row sums.

Let \(x\) be a root of \(\mathrm{He}_n(\sqrt N\,x)\).
We first prove \(|x|<2-b_0/N\). The symmetric tridiagonal Hermite
matrix in reverse order has zero diagonal and successive edges
\(\sqrt{1-i/N}\), \(i=2,\ldots,n\), by the three-term recurrence.
Upper bound the edges by \(1-i/(2N)\), which can only increase
the top eigenvalue by testing on absolute values. The spectrum
is symmetric. For the first \(k\) pivots of \(2-b_0/N\) times
identity minus this enlarged matrix, the leading block is
affine in \(1/N\). At zero the pivots are \(1+1/j\), and at
\(1/(n_0+1)\) (use \(1/15\) for both first rows) rational elimination gives positive pivots and
the last greater than one. The last pivot is at least one
throughout by applying convexity of positive semidefiniteness
to the block with one subtracted from its last diagonal entry.
The remaining pivots are at least one by induction, since
\(2-b_0/N-(1-i/(2N))^2\ge1\) for \(k<i\le n\), using
\(3(k+1)/4\ge b_0\).

Now \(x\) is a critical point of \(f(x)=\mathrm{He}_N(\sqrt N\,x)\)
and \(f(x)\ne0\). For \(g(t)=f(x+t/N)/f(x)\) the Hermite
differential equation gives
\[
 g''=(x+t/N)g'-g,\qquad g(0)=1,\quad g'(0)=0 .
\]
Before the first positive zero \(g'<0\) at positive times, by
the sign of \(g''\) at a stationary point. Up to \(1+c_0/N\)
we have \(x+t/N\le2a,\ a=1-3c_0/N\), since
\(1+c_0/N+6c_0\le b_0\). Thus
\(g''-2ag'+g\ge0\) up to the earlier of these times.
The homogeneous solution with the given data first vanishes at
\(\theta/\sin\theta\) where \(\theta=\arccos a\).
This exceeds \(1+(1-a)/3\) since
\(3\theta-(4-\cos\theta)\sin\theta\) has derivative
\(2(1-\cos\theta)^2\). The forcing kernel
\(e^{at}\sin(t\sin\theta)/\sin\theta\) stays positive until
then. Reflection handles negative times. Moving \(x\) to
\(\sqrt{N/n}\,x\) therefore leaves a gap which, multiplied
by \(nN\), exceeds
\(n+c_0 n/N-(2N-b_0)/(1+\sqrt{N/n})\).
In the last three ranges, replacing the denominator by two
already gives \(b_0/2-1+c_0 n/N>g_0\).
In the first two ranges use
\[
 n+.8n/N-\frac{2n-4}{2+.49/n}
 \ \ge\ 2+.8\cdot14/15+\frac{49\cdot12}{200\cdot14+49}>2.9.
\]
Here \(\sqrt{1+1/n}\ge1+.49/n\) by squaring. This proves (3).

## Dividing the recurrence

For positive \(\lambda\) take the functional \(L\) with weights
\(p_k u^k\) at \(x_k=\lambda kh\), and
\(P_j(x)=\prod_{i=0}^{j-1}(x-i\lambda h)\). Put \(Y_j=L(P_j)\),
\(a_j=\min(jh,1)\), \(a=\operatorname{diag}(a_j)\), and let
\(S_+\) be the forward shift. Multiplication by \(x\) acts by
\(W=S_++\lambda a\), exactly since \(Y_j=0\) for \(j>m\).
Shifting the sum by one index and using
\(xP_j(x-\lambda h)=P_{j+1}(x)\) gives
\[
 e^{-\lambda z}S_+Y=G(\lambda W)(W-\lambda)Y .
\]
The upper endpoint vanishes by \(x_m=\lambda\).
Use the reciprocal series
\[
 J(t,v)=\frac{t}{G(t)-1}=1-\gamma t+K(t,v),\quad
 Z_0=\frac{1-e^{-\lambda z}}{\lambda},\quad
 F=(1-\lambda\gamma Z_0)^{-1},\qquad b=F Z_0 .
\]
The first two terms subtracted in \(K\) are those at \(v=0\).
The series estimates below justify all substitutions. Equivalently
one can first multiply on the finite mesh, where the singularity
at zero is removable. Using \(W-\lambda=S_+-\lambda(1-a)\)
gives
\[
 WS_+Y=(J+\lambda W)(1-a)Y-Z_0 J S_+Y .
\]
Move the term \(\lambda\gamma Z_0 WS_+Y\) to the left. We get
\[
 \begin{split}
 Y_{j+2}&=A_jY_j-D_jY_{j+1}+E_j,\\
 A_j&=F(1-a_j)(1+\lambda^2\beta a_j),\\
 D_j&=b+\lambda[a_j-F\beta(1-a_{j+1})],\\
 E&=K(\lambda W,v)\,[F(1-a)-b S_+]Y .                          \tag{4}
 \end{split}
\]
In particular only \(K\), of order at least two in \(\lambda\),
requires unbounded forward shifts.

## A sharp disk for the reciprocal series

**Lemma.** For any finite list with \(\sum c=1,\ c>0\),
\(\sigma=\pm1,\ 0\le\nu\le c\), the Taylor series of \(J(t,0)\)
converges on \(|t|<4\). The constant four is sharp. The following
joint bound also controls mesh derivatives.

Take \(p_-\le p\le p_+\) and put
\[
 d_0=(2p_--1)_+,\quad V_*=(1-d_0^2)/8,\quad
 s_*=\min(p_+,\sqrt{2V_*}),\quad m_*=t/4+p_+v,
 \qquad \chi=\frac1{12}\left(1-\frac{4p_-^3}{1+3p_-}\right).
\]
Then \(K=J-1+\gamma t\) is absolutely majorized coefficientwise by
\[
 \kappa(t,v)=p_+v+\chi t^2+
 \frac{V_*t^2 m_*+2\sqrt{V_*}s_*tv+s_*^2v^2}{1-m_*}.            \tag{5}
\]
Here (2) applies with \(|d|\) in place of \(d\) for an unoriented
list, by flipping all signs if necessary.

Use weighted mean \(\langle w\rangle=\sum c_i w_i\) on the factor
list, with the corresponding Euclidean norm. Let \(Q\) be
orthogonal projection off constants. In any fixed ordering define
\[
 (T w)_i=\sum_{j<i}c_j w_j+\mathbf1_{\sigma_i=-1}c_i w_i,\qquad
 D_\nu=\operatorname{diag}(\sigma_i\nu_i).
\]
On the mean-zero space, \(QT\) has norm at most \(1/4\).
Indeed for a real vector the partial sums start and end at zero,
so their range is at most half the total variation
\(\sum c_i|w_i|\le\|w\|\). Each entry of \(Tw\) is one of those
partial sums. Subtraction of the mean has at most the norm
cost of subtracting the midrange, giving the other factor
\(1/2\). Apply this separately to real and imaginary parts.

Set \(L_*=tT-v D_\nu\) and solve
\[
 w=\mathbf1+QL_*w,\qquad y_0=1-\langle L_*w\rangle .
\]
Then \(w=y_0\mathbf1+L_*w\). With
\(y_i=y_{i-1}+tc_i w_i\), the value \((1+\sigma_i\nu_i v)w_i\)
is \(y_{i-1}\) on a positive factor and \(y_i\) on a negative one.
The ratio of consecutive \(y\)'s is exactly its factor of \(G\).
Also the last value is \(y_0+t\) since \(\langle w\rangle=1\).
Thus \(y_0=J(t,v)\) as a formal series. On the mean-zero space
the repeated operator \(QL_*Q\) costs \(m_*\) in positive
majorants. In particular at \(v=0\) the series converges for
\(|t|<4\). Two positive factors of mass \(1/2\) give
\(J(t,0)=1/(1+t/4)\).

For detail on the end factors of the series, let
\(M_i=\sum_{j<i}c_j+c_i/2\) and \(B_i=\sigma_i c_i/2\).
Then \(T\mathbf1=M-B\) and \(T^*\mathbf1=\mathbf1-M-B\).
The variance of \(M\) is \((1-e)/12\), by splitting a uniform
variable on \([0,1]\) into intervals of lengths \(c_i\) and
subtracting the within-interval variances. The variance of \(B\)
is \((e-d^2)/4\). Thus the mean of the squared norms of
\(QT\mathbf1,QT^*\mathbf1\) is
\((1+2e-3d^2)/12\le V_*\) by (2) and \(|d|\ge d_0\).
Their product of norms is at most \(V_*\) and their sum of
norms at most \(2\sqrt{V_*}\). Also
\(\|Q D_\nu\mathbf1\|\le s_*\). Indeed the entries have
modulus at most \(p_+\) and range at most one since any two
distinct masses sum to at most one. For a fixed containing
interval the variance is convex in each coordinate, so its
maximum occurs with all entries at endpoints. The endpoint
carrying a largest mass has probability at least \(p\),
giving variance at most \(p(1-p)\) for \(p\ge1/2\) and at most
\(1/4\) in all cases.

Finally expand \(1-\langle L_* w\rangle\). Its linear term is
\(-\gamma t+v\langle D_\nu\mathbf1\rangle\).
The pure quadratic \(t\) coefficient is
\(-\langle TQT\mathbf1\rangle=(1-e)/12-(e-d^2)/4\), between
zero and \(\chi\). The lower bound is (2). For the upper
bound choose a largest mass with sign \(\sigma_*\).
For \(p<1\), Cauchy on the other masses gives
\[
 e-\tfrac34d^2\ \ge\
 p^3+\frac{(d-\sigma_*p^2)^2}{1-p}-\tfrac34d^2
 \ \ge\ \frac{p^3}{1+3p}\ \ge\ \frac{p_-^3}{1+3p_-}.
\]
The middle step minimizes a quadratic in \(d\), and \(p=1\)
gives the same bound directly. For all remaining terms
use the preceding bounds on the end factors, with at least
one middle operator for two pure \(t\) ends and any number
for the mixed and pure \(v\) ends. This proves (5).

## Bounds on the root functional

Write \(z_*=iy_*\) for a starting value and \(Y=Z_0^*\)
for the height bound in (3). We follow the line with initial
velocity \(C_*\) computed below. Take \(0\le l_-\le\lambda\le
l\le.30152\), with \(\lambda>0\), and suppose
\[
 |z-z_c|\le s,\qquad z_c=z_*+\lambda C_*,\qquad
 C_*=\tfrac d6 z_*^2+(\tfrac d6-\tfrac12)(1-h).
\]
We write a triple of bounds
for a quantity and its two absolute difference costs, per unit
change in \(z\) and in \(h\) respectively. Thus the difference
is bounded by the second entry times \(|z_1-z_2|\) plus the
third times \(|h_1-h_2|\). Use the triangle inequality and
the product rule on bounds, treating the last two entries
as first derivatives of the first. All bounds below are uniform
on this box at a common \(\lambda\).

Put
\[
 \begin{split}
 d_*&=\begin{cases}p_+&p_+\le1/2,\\p_+^2+(1-p_+)^2&p_+>1/2,\end{cases}
 &\gamma_*&=\min(1/2,1-p_-),\quad \beta_*=(1+d_*)/2,\\
 D_c&=l(1/2+d_*(Y^2-1+H)/6),& Z_c&=\sqrt{Y^2+D_c^2},\\
 \eta&=D_c+s,& Z&=Z_c+s .
 \end{split}
\]
The bounds on the signed sums use (2) and
\(\sum c^2\le\min(p,p^2+(1-p)^2)\).
Since \(C_*\le0\), we have \(-\eta\le\Re z\le s,\ |z|\le Z\).
Check \(lZ<1\). Use
\[
 \begin{split}
 f&=\frac{e^{l\eta/2}}{\sqrt{1-(1-d_0^2)\sin^2(lZ/2)}},
 \quad B_z=f^2,\quad T_0=Z^2-\eta^2>0,\\
 A_s&=1-l_-^2T_0/24+l_-^4T_0^2/1920,\quad
 B=f\sqrt{\eta^2\cosh^2(l\eta/2)+T_0 A_s^2},\\
 B_{\rm re}&=f^2\max(\eta,s+d_*lZ^2/2),\quad
 A=f(1+l^2\beta_*),\quad D=\sqrt{B^2+l^2+2lB_{\rm re}}.
 \end{split}
\]
The following triples bound the coefficients of (4).
\[
 \begin{array}{c|ccc}
 &\text{size}&z&h\\ \hline
 b&B&B_z&0\\
 F&f&l\gamma_* B_z&0\\
 A_j&f&l\gamma_*B_z&jA\\
 D_j&D&B_z&l(j+(j+1)f\beta_*)
 \end{array}                                                     \tag{6}
\]
Indeed \(F=1+\lambda\gamma b\). The common denominator
\(\beta e^{\lambda z/2}+\gamma e^{-\lambda z/2}\) in \(b\)
has modulus at least \(1/f\). Indeed the angle between the
terms is less than one radian. Reducing both exponential moduli
to \(e^{-l\eta/2}\) can only decrease the norm, and
\(4\beta\gamma=1-d^2\le1-d_0^2\).
The numerator is \(2\sinh(\lambda z/2)/\lambda\). At fixed
modulus of \(z\) its squared modulus increases with \((\Re z)^2\).
Indeed the real and imaginary contributions involve the squares
of hyperbolic sine and sine, whose derivatives with respect to
the squared coordinates after scaling are respectively
\(\sinh(x)/x\ge1\) and \(\sin(y)/y\le1\) for
\(x=\lambda\Re z,\ y=\lambda\Im z\). Both are positive.
Thus take the coordinates \(\eta,\sqrt{T_0}\). Integration
bounds the hyperbolic term and the decreasing sine quotient at
\(l_-\sqrt{T_0}/2\) is at most \(A_s\) by alternating series.
The derivative \(b_z\) is the inverse square of the common
denominator and has positive real part, since the argument
of that denominator has modulus below \(1/2\). For \(F\)
use \(\beta+\gamma e^{-\lambda z}\). Reducing the exponential
modulus to \(e^{-l\eta}\) leaves a sum of lengths at least
\(e^{-l\eta/2}\) by weighted AM–GM. The smaller relative weight
is now at most \(\gamma\), so the same angular bound applies.

On the imaginary axis \(\Re b(iy)=d\lambda|b(iy)|^2/2\) by
the denominator formula and \(|b(iy)|\le f Z\) for \(|y|\le Z\).
Integrating horizontally with \(0<\Re b_z\le f^2\) gives
\(|\Re b|\le B_{\rm re}\). In \(D_j\) the coefficient of
\(b\) is \(1-\lambda^2\gamma\beta(1-a_{j+1})\in[0,1]\)
and the remaining real term has modulus at most \(l\).
For \(A_j\), \((1-a_j)(1+\lambda^2\beta a_j)\le1\).
The remaining differences use \(|\Delta a_j|\le j|\Delta h|\).

We will also need \(|b-z_*|\le D_b\). Write \(f_c\) for \(f\)
at \((D_c,Z_c)\) in place of \((\eta,Z)\), and put
\[
 \begin{split}
 C_{\max}&=\max(1/2,d_*Y^2/3-(1/2-d_*/6)(1-H)),\\
 D_b&=s B_z+f_c\cosh(lD_c/2)\left[
 l\sqrt{C_{\max}^2+(d_*Y D_c/2)^2}
 +\frac2l\left(\tan(lZ_c/2)-lZ_c/2\right)
                    \sqrt{1+(d_*lY/2)^2}\right].
 \end{split}
\]
Indeed for \(w=2\tanh(\lambda z_c/2)/\lambda\),
\(b(z_c)=w/(1+d\lambda w/2)\), so
\[
 b(z_c)-z_*=
 \frac{\lambda(C_*+d y_*^2/2)-d\lambda^2 z_* C_*/2+
            (w-z_c)(1-d\lambda z_*/2)}{1+d\lambda w/2}.
\]
The first two terms in the numerator are perpendicular, with
\(|C_*+d y_*^2/2|\le C_{\max}\). The inverse denominator
costs at most \(f_c\cosh(lD_c/2)\) by the same exponential
formula. Bound \(w-z_c\) by the tangent remainder, using the
nonnegative Taylor coefficients of tangent from its differential
equation. Integrate \(b_z\) over the last segment of length at
most \(s\) to obtain the claim.

Take \(R>1,\ t=l(R+l),\ v=l^2H\) for the majorants and write
\[
 C=f+BR,\quad k=\kappa(t,v),\quad k_i=(t\partial_t)^i\kappa(t,v)
 \ (i=1,2),\qquad k_v=\partial_v\kappa(t,v).
\]
The [checker](verify_multivariate_shared_reciprocal_motion.py)
requires
\[
                 R^2>f+DR+Ck,\qquad P=R^2-Ck_1>0 .              \tag{7}
\]
In the norm \(\sup_{j\ge0}|Y_j|R^{1-j}\), \(W\) has norm at
most \(R+l\). Thus (4) with fixed \(Y_0,Y_1\) is a contraction.
At a root \(Y_0=0\). If \(Y_1=0\) the sequence would vanish
identically, impossible since \(L(P_m)\ne0\). This proves
simplicity by \(Y_1=\lambda h u\partial_u\sum p_k u^k\).
Divide \(Y\) by its first moment from now on. The normalized
sequence has norm at most one by (7).

For the difference costs define
\[
 \begin{split}
 c_z&=\frac{RB_z}{P}\big[l\gamma_*(1+l^2)+R+k(l\gamma_*+R)\big],\\
 c_h&=\frac R{2P}\big[A+l(1+f)R+Cl^2k_1/t+fk\big],\\
 c_1&=\frac1P\big[R(lfR+Cl^2(k_v+k_2/t)+fk_1)
                                      -c_h(R^2-Ck_2)\big]_+ .
 \end{split}
\]
For \(j\ge1\) we claim the triple
\[
 Y_j:\quad \left(R^{j-1},\
 c_z(j-1)R^{j-2},\
 [c_h(j-1)^2+c_1(j-1)]R^{j-2}\right).                           \tag{8}
\]
Both difference costs are zero at \(j=0\). For \(E_j\) use the
triple \(R^{j-1}\) times
\[
 \begin{split}
 &Ck,\\
 &c_z C(jk+k_1)/R+k B_z(l\gamma_*+R),\\
 &C[c_h(j^2 k+2jk_1+k_2)+c_1(jk+k_1)]/R\\
 &\hspace{20mm}{}+Cl^2[k_v+(k_2+jk_1)/t]+f(k_1+jk).
 \end{split}                                                     \tag{9}
\]

Here is the verification. For a power of degree \(i\) in
\(\lambda W\), the largest index used by the bracket in (4)
is \(j+i+1\). Thus a weight \(j-1\) in (8) costs at most
\(j+i\), and its square costs at most \((j+i)^2\).
This gives the terms with \(c_z,c_h,c_1\) in (9).
A change of the diagonal in one of the \(i\) steps costs at
most \(l^2(j+i)\) per unit \(h\), leaving the power bound
\(t^{i-1}\). The change in the scalar coefficient costs \(l^2 k_v\)
after summation. The last terms come from the bracket itself.
All these series converge by strict positivity of the inverse
denominators.

Insert (9) in the difference of (4), bounding the factors
\(j-1\) for \(Y_j\) by \(j\). In units \(R^{j-2}\), the
coefficient of \(j\) in the proposed \(z\) bound for
\(Y_{j+2}\) exceeds the linear propagation cost by
\(c_z(R^2-f-DR-Ck)\). The constant inequality is exactly the
one defining \(c_z\). For \(h\) the quadratic surplus is
\(c_h(R^2-f-DR-Ck)\), the linear inequality follows from
\(2P c_h\) in the definition and the nonnegative surplus from
\(c_1\), and the constant inequality is that for \(P c_1\).
This proves the upper solution inequalities. For actual
differences one may add the least multiple of \(R^{j-1}\)
to the combined bound needed to dominate them. A positive
multiple must have a contact, since both sequences vanish past
the larger order, and (7) precludes it. This proves (8) and (9)
without requiring analytic continuation in the order.

### Refining the first rows

Initialize triples for \(Y_0,\ldots,Y_{27}\) by (8) with
\(Y_0=0,\ Y_1=1\), and for \(E_0,\ldots,E_{23}\) by (9).
In a forward pass apply (4) with (6) at rows \(i=0,\ldots,23\),
reducing the entries for \(Y_{i+2}\) by componentwise minima.
For the size entry at \(i\ge1\) also take the minimum with
the estimate from
\[
 Y_{i+2}=(A_i+D_iD_{i-1})Y_i-D_i A_{i-1}Y_{i-1}
                           +E_i-D_i E_{i-1}.
\]
In this expression use the bound
\[
 |A_i+D_iD_{i-1}|
 \le\sqrt{(B^2-u_i)^2+4(1+l^2)B_{\rm re}^2}
                      +l(2+\gamma_*)B,
\quad u_i=(1-iH)_+-l^2,
\]
where the previous bound gives
\(|\Re b|\le B_{\rm re}\). Indeed substituting \(F=1+\lambda\gamma b\)
gives the coefficient as \(u+v b+w b^2\), with real
\(u_i\le u\le1+l^2,\ |v|\le l(2+\gamma_*),\ 0\le w\le1\).
Use
\(|u+w b^2|^2=(u-w|b|^2)^2+4uw(\Re b)^2\) and
\(\big|u-w|b|^2\big|\le B^2-u_i\), since \(B\ge1.72\).
The estimate on each difference is still obtained from the
single step, using the improved predecessor sizes. This is
valid for any two branches in the box since all the bounds
apply separately to both endpoints of each product difference.

After the first forward pass do the following refinement twice,
each time followed by a new forward pass. Use the triple product
rule on the positive series (5). The bounds for \(\lambda W,v\)
and the bracket in (4), now with the current triples for \(Y_i\),
are
\[
 \begin{split}
 \mathcal T &=l S_++\operatorname{diag}_i
                 (l^2\min(iH,1),0,l^2 i),\quad
 \mathcal V=(l^2 H,0,l^2),\quad
 \mathcal M=\mathcal T/4+p_+\mathcal V,\\
 \mathcal G_i&=(f,l\gamma_* B_z,0)(1,0,i)Y_i+(B,B_z,0)Y_{i+1}.
 \end{split}
\]
To bound the geometric sum with ratio \(\mathcal M\) applied to
the bracket, start at index 27 with (9) using \(1/(1-m_*)\)
in place of \(\kappa\), including its derivatives. This is
valid by the same termwise estimate with the original (8)
throughout the tail. For \(i=26,\ldots,0\) the resulting
triples \(\mathcal Z_i\) are obtained by summing diagonal
repetitions before the next shift. With
\(u=1-l^2(\min(iH,1)/4+p_+H)>0\) take
\[
 \mathcal Z_i=(1/u,0,l^2(i/4+p_+)/u^2)
                  (\mathcal G_i+l\mathcal Z_{i+1}/4).
\]
Thus (5) permits reducing the first 24 error triples by
componentwise minima with
\[
 p_+\mathcal V\mathcal G+\chi\mathcal T^2\mathcal G+
 V_*\mathcal T^2\mathcal M\mathcal Z+
 2\sqrt{V_*}s_* \mathcal V\mathcal T\mathcal Z+
 s_*^2\mathcal V^2\mathcal Z .
\]
For \(E_0/\lambda\) take the final error triple at zero divided
by \(l\). In fact each candidate for this triple before division
majorizes terms of degree at least two in \(\lambda\), with
nonnegative coefficients when the input \(Y\) bounds and other
uniform constants are held fixed. This also applies to the
derivatives in (9), since \(t=\lambda(R+\lambda)\), \(v=\lambda^2 H\)
and the power and coefficient derivatives carry the factors
\(\lambda^2\). The division is valid for each candidate and
therefore for their minimum.

## Cancellation in the velocity

For \(1\le j\le m\) put
\[
 r_j=\sum_{\rm factors}
 \frac{(-\sigma)^{j-1} c^j}
 {\prod_{i=0}^j(1+\sigma\lambda^2(\nu+ci)h)}.
\]
At fixed \(k\) the derivative of \(\log G(\lambda^2 kh)\)
along the path, including the change in \(v\), has Newton
coefficient \(2\lambda^{j-1}r_j\) at \(P_j\) and zero constant.
Indeed each factor contributes
\(2cx/[(1+\sigma\nu v)(1+\sigma\nu v+\sigma\lambda c x)]\).
Multiply by the last denominator and use
\(xP_j=P_{j+1}+j\lambda hP_j\) to check the coefficients.
Summing from zero to \(k-1\) with step \(\lambda h\) sends
\(P_j\) to \(P_{j+1}/(j+1)\). Differentiating the root equation
and using \(Y_1=1\) therefore gives
\[
 \dot z=-z/\lambda-\sum_{j=1}^m
              \frac{2\lambda^{j-2}}{j+1}r_jY_{j+1}.              \tag{10}
\]
The last summand is zero. Use the same sum through \(j=n\)
for both orders.

### The first velocity coefficients

Choose a cutoff \(J\le n_0\) (a number, distinct from the
reciprocal function \(J(t,v)\)). For \(1\le j\le J\) put
\[
 q_j=-\frac{2\lambda^{j-2}r_j}{j+1}
        +\frac{\mathbf1_{j=1}}\lambda-\mathbf1_{j=2}\frac{2d}3 .
\]
The two corrections remove the coefficients at \(h=0\),
where \(r_1=1,\ r_2=-d\). Use intervals for \(q_j\) and its
\(h\) derivative at common \(\lambda\). Here and below keep
\(\lambda\in[l_-,l],\ h\in[1/n_1,H],\ d\in[d_0,d_*]\),
unless explicitly extended to \(h=0\).

For a sublist of total mass at most \(w\) with each mass
at most \(r\le1/2\), write
\[
 \rho=\frac{r}{(1-(1+H)l^2r)^3},\quad
 b_j=w(j+2)l^j\rho^j,\qquad
 a_j^*=\frac{2w l^{j-2}\rho^{j-1}}{j+1}\quad(j\ge3).
\]
The derivative costs at most \(b_j\) for any \(j\ge1\)
with \(jh\le1\), and the uncorrected size at most \(a_j^*\)
for \(j\ge3\), with nonpositive sign for odd \(j\).
Indeed the denominators are at least \(1-(1+H)l^2r\).
Differentiation costs an extra numerator
\(l^2 c(j+1)(j+2)/2\) and one more inverse denominator.
Use \(j+2\le3j\) for the derivative and \(j+1\le3(j-1)\)
for the size.

For \(p_-\ge1/2\), separate a largest increasing factor with
\(c=\nu=p\). This is possible by (2) and the last copy
\(\ell=D\) of an increasing row. If \(p=1/2\) and a largest
factor is decreasing, \(d\ge0\) forces the other half to be
one increasing factor. Use the preceding bounds on the rest
with \(w=r=1-p_-\). The separated contribution before correction
and its mesh derivative are
\[
 \begin{split}
 s_j&=\prod_{k=1}^{j+1}(1+kp\lambda^2h)^{-1},\qquad
 t_j=\sum_{k=1}^{j+1}\frac{kp}{1+kp\lambda^2h},\\
 u_j&=\frac{2(-1)^j p^j\lambda^{j-2}s_j}{j+1},\qquad
 \partial_h u_j=-\lambda^2 t_j u_j .
 \end{split}
\]
Cancel the negative power of \(\lambda\) before evaluation.
For \(j=1\) use \(u_1+p/\lambda=
\lambda h p^2(3+2p\lambda^2h)s_1\) and allow \(H b_1\)
for the rest. In bands with \(p_+\le1/2\) use no separation,
take \(w=1,\ r=p_+\), and allow \(H b_1\) for all of \(q_1\).
In this case use \(-\lambda e/2\) with
\(e\in[p_-^3,p_+^2]\) and error \(H b_3\) for \(q_3\).
For \(q_2\) in all cases multiply \(h\) by the interval for
its derivative over \([0,H]\), by integration from zero.
For the remaining coefficients add the separated interval,
if present, to the signed or two-sided size interval above.

### Backward elimination

Retain real polynomials in \(b\) using \(F=1+\lambda\gamma b\).
In \(\sum_{j=1}^J q_j Y_{j+1}\) let \(W_i\) denote the
current weight of \(Y_i\). For \(i=J-1,\ldots,0\) save
\(V_i=W_{i+2}\), then by (4) add \(V_i A_i\) to \(W_i\)
and subtract \(V_i D_i\) from \(W_{i+1}\). The result is
\(W_1+\sum_{i=0}^{J-1} V_i E_i\), as \(Y_0=0\).
Carry the derivatives at fixed \(b\) by the product rule,
using \(a_i=ih\) through \(i=J\).

The two terms held aside are \(-Y_2/\lambda+2dY_3/3\).
With \(g_i=D_i-b\) the first two rows of (4) give
\[
 \begin{split}
 Y_2&=-b+\lambda\beta F(1-h)+E_0,\\
 Y_3&=b^2+1-h+T+E_1-D_1E_0,\\
 T&=(1-h)(\lambda\gamma b+\lambda^2\beta h F)
                 +b(g_0+g_1)+g_0g_1 .                         \tag{11}
 \end{split}
\]
Here \(g_0\) in (11) is local to this formula.
Using \(z=\lambda^{-1}\log((1+\gamma\lambda b)/(1-\beta\lambda b))\),
define
\[
 \begin{split}
 C(b,h)&=d b^2/6+(d/6-1/2)(1-h),\\
 U&=W_1+2dT/3-\lambda\gamma b\,\beta(1-h)
       -\sum_{j=3}^J\frac{\beta^j-(-\gamma)^j}{j}\lambda^{j-2}b^j,\\
 \widetilde V_i&=V_i+\tfrac{2d}3(\mathbf1_{i=1}-D_1\mathbf1_{i=0}).
 \end{split}
\]
Then the velocity in (10), apart from \(j>J\), is
\[
 C(b,h)+U+\sum_{i=0}^{J-1}\widetilde V_i E_i-E_0/\lambda
                    +\mathcal R .                              \tag{12}
\]
Indeed the linear logarithm cancels \(b/\lambda\) and the
quadratic contributes \(-db^2/2\). Thus \(C_*=C(z_*,h)\)
is the initial velocity, since \(U=O(\lambda)\) and the
error terms vanish there. Compute the mesh derivative of
\(C+U\) directly as
\[
 W_1'+\tfrac{2d}3(A_1'+D_1'D_0+D_1 D_0')+\beta F,
\]
where primes hold \(b\) fixed.

The logarithmic remainder \(\mathcal R\) has triple
\[
 (B Q/(J+1), B_z Q,0),\qquad
 Q=\frac{(\beta_*^{J+1}+\gamma_*^{J+1})l^{J-1}B^J}
                   {1-l\beta_* B_{\rm re}} .
\]
We check \(l\beta_* B_{\rm re}<1\), so both linear factors
in the logarithm have positive real part and the principal
logarithms give the indicated identity by \(lZ<1\). Apply
the finite geometric identity to each logarithmic derivative
on \(|b|\le B,\ |\Re b|\le B_{\rm re}\). The remainders in
the derivative of \(-z/\lambda\) are bounded by \(Q\).
Integration from zero gains \(B/(J+1)\) since they contain
\(b^J\). This works even without a disk of absolute convergence
of the logarithmic series.

Use \(\|P\|_B=\sum_j B^j\sup|[b^j]P|\) on interval polynomials.
From now on the size entry bounds \(|\dot z-C_*|\), while
the difference entries apply to the **full** \(\dot z\).
The polynomial part of (12) contributes
\[
 \left(\|U\|_B+d_*(B+Y)D_b/6,\quad B_z\|\partial_b(C+U)\|_B,
                       \quad \|\partial_h(C+U)\|_B\right).
\]
Add the logarithmic triple, the refined \(E_0/\lambda\) triple
and the products of the refined error triples with
\((\|\widetilde V_i\|_B,B_z\|\partial_b\widetilde V_i\|_B,
\|\partial_h\widetilde V_i\|_B)\). All polynomial difference
estimates follow by integrating on straight segments in the
indicated convex domains.

## Tail and angular comparison

For \(J<j\le n\) use the sublist bounds \(a_j^*,b_j\)
with \(w=1\) and \(\rho\) replaced by
\[
 c_*=\max\left(p_+,\frac{\min(p_+,1/2)}
                         {(1-l^2(1+H)/2)^3}\right).
\]
This covers all factors since the increasing ones have
denominators at least one, and all decreasing masses are
at most \(1/2\). Add the product of \((a_j^*,0,b_j)\) and
the triple for \(Y_{j+1}\), refined through \(j=24\) and
from (8) thereafter. Sum through \(n_1-1\), using a geometric
bound from \(j=96\) inclusive if reached. The ratio
\(l c_* R(97/96)^2<1\) bounds all successive ratios there
because at most quadratic powers of \(j\) occur. This extends
only the numerical majorants of the finite sum.

Call the resulting bounds \(V,L_0,M_0\). For each order
range in (3) take successive closed bands for \(p\) using
the following cuts in units of \(1/200\).
All rows start with
\[
 0,50,80,90,100,110,120,130,140,150,156,160,164,168,
 172,176,178,180,184 .
\]
For \(n_0<35\) append \(188,192,194,196,198,200\).
For \(n_0\ge35\) append \(186,188,190,192,194,196,197,198,199,200\).
Use 160 equal steps up to \(\lambda_*=.30152>1/\sqrt{11}\)
with \(J=8\) for \(p_+\le.5\), \(J=10\) for \(.5\le p_-<.8\),
and \(J=\min(n_0,16)\) otherwise. Override this with 192
steps and \(J=22\) for \(n_0\ge35,\ p_-\ge.92\).

Start the displacement from the line, rotation and mesh
bounds \(s,L,M\) at zero. For step width \(w\) and step \(i\)
use \(l_-=(i-1)w,\ l=iw\). In the tube estimates replace
\(s\) by \(s+\delta\), trying \(\delta=w,2w,4w,8w,16w\)
in order. Increase \(R\) from 2.35 by .01 up to 4.80 until
the contraction test holds, keeping the current radius between
trials and steps within each band. Check (7), the denominators
and series conditions above, and accept a step when
\(wV<\delta\). With the new \(L\) in the last assignment use
\[
           s\gets s+wV,\quad L\gets L+w L_0,\quad
                       M\gets M+w M_0 e^L.
\]
Use these bounds up to the actual endpoint, possibly partway
through a step. Each root stays within \(s\) of its own
line after each step. Indeed (7) ensures simplicity in the
tube, and the bound on \(\dot z-C_*\) prevents first exit.
The \(m\) starting branches exhaust the roots, since
\(lZ<1\) prevents coincidence by logarithmic wrapping.

At the end the checker gives
\[
                    L<1,\qquad g_0\cos L-M> e^L/4.
\]
For the difference \(w_0=z_n-z_N\) of any two branches,
\(|\dot w_0|\le L_0|w_0|+M_0/(nN)\). Write
\(\dot w_0=\alpha w_0+q\) with \(|\alpha|\le L_0\) and
\(|q|\le M_0/(nN)\) by projecting the velocity onto the
first disk, using zero multiplier at a coincidence.
The integrating factor shows that the final difference is
\(e^{\int\alpha}\) times its initial value plus an error
inside that same multiplier of modulus at most \(M/(nN)\).
The initial value is purely imaginary with (3), and
\(|\int\alpha|\le L\). Hence
\[
 |\Im w_0|\ge e^{-L}(g_0\cos L-M)/(nN)>1/(4nN).
\]
The root argument difference is \(\sqrt X\,\Im w_0\) up to
reversal and is smaller than \(\pi\) in absolute value by
\(lZ<1\). This proves (1).

At zero the scaled heights strictly interlace. Indeed the
critical points of \(f\) in the proof of (3) strictly
interlace its roots by Rolle's theorem, and the subsequent
scaling in that proof moves no critical point past a root.
The same initial order holds for arguments close to time zero
since \(\arg u=\pi+\lambda\Im z\). The gap proof applies at
every positive intermediate time, replacing the final
\(\sqrt X\) by that time. A first loss of alternation would
require equality of adjacent arguments, which come from
different orders. Thus alternation persists, and any pair
within the same order has an intervening argument of the
other order. All arguments lie within one radian of \(\pi\),
so adding the two cross-order bounds gives the stated spacing.
Reversing the orientation preserves alternation and all gaps.

## The corresponding transformation for one private unit

The disk lemma applies also to the
[one-private-unit factors](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#the-exact-factors).
Write \(G_h(w)\) for their normalized product, with nonnegative
time parameters \(t_i\) and slopes \(\beta_i\) as there. Assume
\(1+\sigma_i t_i\beta_i>0\) for every factor and put
\[
 r_i=\frac{t_i\beta_i}{1+\sigma_i t_i\beta_i},\qquad
 q=\sum r_i=G_h'(1),\qquad
 G_h(w)=\prod(1+\sigma_i r_i(w-1))^{\sigma_i}.
\]
Suppose \(q>0\), omitting zero slopes. Take \(c_i=r_i/q\)
and zero \(v\) in the lemma. The series
\[
 J_h(w)=\frac{w-1}{G_h(w)-1}=\frac1q J(q(w-1),0)
\]
therefore converges for \(|w-1|<4/q\), including a neighborhood
of \([0,1]\) whenever \(q<4\). For the finite sequences in
[the shifted recurrence](MULTIVARIATE_PRIVATE_ONE_FACTOR_LAWS.md#the-recurrence-with-several-modulus-ranges)
write \(W_h=S_++\operatorname{diag}(\min(jh,1))\).
At a simple root the recurrence becomes
\[
 J_h(W_h)\big[(S_+-u)Z-hS_+Y\big]=u(W_h-I)Z .
\]
This follows by left multiplication, with no commutation of
\(S_+\) through \(J_h(W_h)\). For \(0<q<4\) substitution of
the series is valid on the finite invariant space of sequences
supported through index \(m\), by the diagonal spectrum.
In particular the reciprocal operation stays regular at \(q=1\).
In the zero-mesh symbol the coefficient of \(w-1\) in
\(J_h(w)(w-u)-u(w-1)\) at \(u=1\) is \(1/q-1\). This still
vanishes at \(q=1\). Convergence of the series alone supplies
no inverse bound for this equation in that regime.
The [moving reciprocal](MULTIVARIATE_PRIVATE_ONE_MOVING_RECIPROCAL.md)
instead factors at the inverse branch of the translated
equation and bounds a difference of the reciprocal uniformly
through criticality.

## Replay and scope

Run with CPython 3.12.3 and python-flint 0.9.0 from the root.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_shared_reciprocal_motion.py --jobs 5
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_shared_reciprocal_motion.py --jobs 5 --extra-bits 128
~~~

The checker uses exact rational pivots and sample Newton
identities of both signs, then interval arithmetic at 192 and
320 bits respectively for the 22,080 accepted steps. In both
runs the largest rotation bound is below .973 and the least
slack in \(g_0\cos L-M-e^L/4\) exceeds .086. The order ranges
enter via the mesh interval, the tail cutoff, the linked difference
\(|1/n-1/N|=1/(nN)\) and the uniform starting gap.
The calculation depends on the strict inequalities (7) and
on control of the velocity tail. The
[intermediate ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
remain open in general.
