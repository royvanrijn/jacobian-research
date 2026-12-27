# Private variables and shared gaps of total size at most two

Let \(a,b\) be distinct columns of nonnegative integers of the same
finite length. A private row has just one positive entry. Define
\[
  d_{\rm sh}=\sum_{a_i b_i>0}|b_i-a_i|,\qquad
  Q_m(z)=\sum_{k=0}^m {m\choose k}\prod_i((m-k)a_i+kb_i)!\,z^k .
\]

**Theorem.** If there is a private row and \(d_{\rm sh}\le2\),
then \(Q_n,Q_{n+1}\) are coprime for every \(n\ge1\) over every
characteristic-zero field. In particular every ordinary pair
with a private variable and \(\sum_i|b_i-a_i|\le3\) satisfies
SFC(2).

The new comparisons concern a single private unit and two units
of shared increase. For example, for arbitrary \(H,K\ge1\) both
\[
                x^H y^K(a u+bxy),\qquad x^H y^K(a+bxyu)
\]
satisfy the two-moment assertion, using \(a,b\) here for scalars.
The shared changes may also be combined in one row of gap two.
The comparison for the first orientation runs backwards from
an upper root. In the second orientation a lower root gives two
dependent complex parameters. Removing one factor of a positive
resolvent controls the angle between them. The estimates for
unbounded heights use only two scalar recurrences in each case.

## Reduction to two orientations

Equal rows contribute nonzero scalars. Interchanging the columns
reverses the polynomials, whose endpoint coefficients never vanish.
Coprimality over the complex numbers suffices by rational Bézout
identities. At a collision the root must be nonreal since one order
is even and the factorial functional is integration against the
product of unit exponential densities.

The cases with [private rows on both sides](MULTIVARIATE_BOTH_PRIVATE_ALL_DEGREES.md)
or one private side of degree
[two](MULTIVARIATE_PRIVATE_TWO_AND_ONE_INTERLACING.md),
[three](MULTIVARIATE_PRIVATE_THREE_ALL_ANGLES.md) or
[at least four](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md)
are already known. Take a single private unit. The
[finite velocity theorem](MULTIVARIATE_PRIVATE_ONE_FINITE_VELOCITY.md)
applies when \(\sum_{\rm shared}(a_i-b_i)^2/\max(a_i,b_i)\le1/2\),
in particular for \(d_{\rm sh}\le1\). Two unit gaps of
[opposite signs](MULTIVARIATE_PRIVATE_MIXED_PAIR.md) are covered.
Orient the remaining shared rows to increase. Call the private
unit **opposed** if it is \((1,0)\), **aligned** if it is \((0,1)\).

The velocity theorem and the
[cyclic comparison, Theorem 1](MULTIVARIATE_PRIVATE_CYCLIC_COMPARISON.md)
leave just the lists below. Indeed the latter theorem treats the
case where the sum of the smaller shared entries is at most two.
For the former the two curvatures are \(1/(H+1)+1/(K+1)\)
and \(4/(h+2)\), respectively.
\[
 \begin{array}{ll}
 (H,H+1),(K,K+1)& H=1,\ K\ge2,\ \text{or }(H,K)=(2,2),(2,3),(2,4),\\
 (h,h+2)& h=3,4,5 .
 \end{array}                                                    \tag{1}
\]
The [short orders](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
through [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
allow us to take \(n\ge14\).

Use \(N=n+1,\ e=1/n,\ L=1+e,\ D=z\partial_z,\ r=(N-D)/n\).
From here \(a,b\) denote positive Gamma shapes. For two unit gaps
put \(a=nH+1,\ b=nK+1\), with increments \(i=H,\ j=K\)
at the upper order. For gap two put \(H=K=h/2,\ a=nH+1/2,\ b=nK+1\)
and \(i=\lceil h/2\rceil,\ j=\lfloor h/2\rfloor\). For odd \(h\)
the upper shapes occur in reverse order. The variable \(z\) below
includes a common factor four in the gap-two case, since
\((nh+1)_{2k}=4^k(a)_k(b)_k\), with rising factorials.
Write
\[
 A=(a+N)/n,\quad B=(b+N)/n,\quad A_+=A+ie,\quad B_+=B+je .
\]
An increase of one in the shape at \(B\) acts by \(1-r/B\)
up to a scalar. The displayed normalization preserves the leading
term at order \(N\). Then increase \(B\) by \(e\). Similarly for
\(A\). Throughout, a superscript \(+\) on a polynomial means
the upper shapes, whereas \(P_N\) uses the unchanged lower shapes.

## Opposed private unit

After scalar normalization the order polynomial is
\[
              P_m(z)=\sum_{k=0}^m (a)_k(b)_k z^k/k!.
\]
Set \(s=nz=v/M\), with \(M=(H+1)(K+1)\) for two unit gaps,
and \(M=(H+1-e/2)(K+1)\) for gap two. Then \(|v|\le1\)
at every lower root. In fact
\((a+k-1)(b+k-1)/k\) decreases through \(k=n\) because
\((a-1)(b-1)\ge n^2\), and its last value is \(nM\).
For a polynomial with positive coefficients the largest ratio
of one coefficient to the next bounds the root radii. To see it,
scale to nondecreasing coefficients and multiply by \(1-z\).
Beyond the unit disk the last term strictly dominates the rest.

Fix a putative common root with \(\Im v>0\). At the upper zero put
\[
 g_+=\frac{a+i+b+j+D^2P_N^+/DP_N^+}{n}.
\]
By [mixed Gamma interpolation](MULTIVARIATE_MIXED_GAMMA_INTERPOLATION.md)
with decreasing shape one, the root is simple and \(\Im g_+>0\).
Indeed the extra factor \((1)_{m-k}\) cancels the corresponding
factorial in the binomial coefficient.

For any current upper polynomial let \(p,d,t\) be its value,
the value after applying \(r\), and the value of its leading
monomial. Coefficient comparison gives
\[
 (A-r)(B-r)P_N=(L-r)P_N/s+ABt .
\]
Use the current shapes in this identity. If the increase at \(B\)
takes \((p,d)\) to \((p',d')\), we have \(p'=p-d/B\).
The identity gives the inverse step
\[
 d=\frac{L p'+Bs(d'-A(p'-t))}{1-L/B},
                   \qquad p=p'+d/B .                           \tag{2}
\]
Here \(B\) is the value before the increase. At the upper zero
\(r^2P_N^+/d=A_++B_+-g_+\), so
\(g_+=1/s-A_+B_+t/d\).

Start at \(p=0\) with data \(t,d\), undo all the \(A\) increases
and then the \(B\) increases. The resulting value minus \(t\)
is proportional to the lower polynomial, by deleting the top
term. Write this difference as \(Ud-D_0t\), with real polynomials
in \(v\). The necessary equality is \(Ud=D_0t\).
On the six isolated lists in (1) we check
\[
              [U,D_0](v):=\frac{\Im(U(v)\overline{D_0(v)})}
                                  {\Im v}>0 .                  \tag{3}
\]
It implies \(D_0\ne0\) and \(\Im(t/d)>0\), contradicting the
formula for \(g_+\).

### The long row in (2)

Now take \(H=1,\ K\ge2\), so \(A=2L,\ M=2(K+1)\).
After undoing the single \(A\) increase the value is \(2s(d+B_+t)\)
and its \(r\) value is \(A\) times that value. Put
\[
 f_l=B+(K-1-l)e,\qquad \pi_l=\prod_{j<l}(1-L/f_j).
\]
For \(l\) further inverse steps write \(P_l=\pi_l p\) and
\(Z_l=\pi_l(d_{\rm current}-A p+At)\).
Use two initial columns \((t,d)=(1,0),(0,K+1)\).
With \(P_0=2s(d+B_+t),\ Z_0=2Lt\), (2) becomes
\[
 P_{l+1}=P_l+\frac vM Z_l,\qquad
 Z_{l+1}=2Lt\pi_{l+1}-L P_{l+1}
                       +\frac{f_l-L}{M}v Z_l .                 \tag{4}
\]
For this range redefine \(U,D_0\) to be the second final \(P_K\)
and \(\pi_K\) minus the first final \(P_K\), respectively.
Then \(Ud/(K+1)=D_0t\) and a collision requires
\[
       g_+/M=1/v-\frac{A_+ B_+}{M(K+1)}\,U/D_0                 \tag{5}
\]
whenever \(D_0\ne0\). We check (3) on the disk for \(K<512\)
and on \(|v|\le1/2\) otherwise. On the remaining annulus for
\(K\ge512\) we use the quotient estimate below.

## Aligned private unit

Here the normalized polynomial is
\[
        P_m(z)=\sum_{k=0}^m m^{\underline k}(a)_k(b)_k z^k ,
\]
where the underline indicates a falling factorial.
Set \(w=1/(n^3z)=Mv,\ M=(H+1)(K+1)\).
The consecutive coefficient ratios
\((n-k)(a+k)(b+k)\le n^3 M\) bound the reversed radius,
so again \(|v|\le1\). Choose the root with \(\Im v>0\).
At this lower zero set
\[
 g=(a+b+D^2P_n/DP_n)/n,\qquad \omega=nw/DP_n,\qquad G=g+1/6 .
\]
If \(\theta=\arg v\in(0,\pi)\), then
\[
       \theta-\pi\le\arg G<0,\qquad \Im(\omega/G)\le0.          \tag{6}
\]

To prove (6), reverse to \(Q(x)=x^n P_n(1/x)\), \(x=n^3w\).
The coefficient recurrence of \(Q\) uses the function
\(F(k)=1/[(a+n-1-k)(b+n-1-k)]\) in place of \(G(k)\) in
the [cyclic comparison, (3)–(5)](MULTIVARIATE_PRIVATE_CYCLIC_COMPARISON.md#the-common-matrix-and-its-factors).
Use \(R=R_F,\ C(k)=(a+n-1-k)F(k)\). At a root,
\[
 Q'=-x^nR,\qquad (a+n-1)Q'-xQ''=-x^nR_C .
\]
The second equation follows by removing the first reciprocal
factor in the truncated coefficient sum for \(Q'\).
The polynomial is simple, \(\Im(xQ''/Q')>0\), and both
\(R,R_C\) are nonzero positive sums of \(1/(1-\lambda x)\)
with \(\lambda\ge0\). Reversal gives \(DP_n=xR\) and
\(D^2P_n/DP_n=2n-1-xQ''/Q'\). Thus
\[
       g=\frac{b+n}{n}+\frac{R_C}{nR},
                   \qquad \omega=\frac1{n^2 R}.
\]
Both resolvent sums have argument in \([0,\pi-\theta]\).
Their quotient here has negative imaginary part, and adding
a positive constant moves its argument toward zero.
Also \(G/\omega\) is a positive linear combination of the
two sums. This proves (6).

### The forward comparison

Use the values \(p,R_1,S_1,o\) of
\(P_N,rP_N,r^2P_N,P_N(0)\), scaled by \(nw/DP_n\).
Since \(rP_N=LP_n\) and
\(r(A-r)(B-r)P_N=w(P_N-P_N(0))\) by coefficient comparison,
at the lower root they start at
\[
              (L g+\omega,0,-wL,\omega).
\]
Indeed \(r^3P_N=L(N-D)^2P_n/n^2\) before scaling. Thus at
the lower root the scaled third power is
\(Lw(D^2P_n/DP_n-2N)/n\). Substituting it and \(S_1=-wL\)
in the cubic identity gives
\[
 p-o=L\left(A+B+\frac{D^2P_n/DP_n-2N}{n}\right)=Lg .
\]
For an increase at \(B\) the same equation gives
\[
 \begin{split}
 p'&=p-R_1/B,\qquad R_1'=R_1-S_1/B,\\
 S_1'&=A R_1'-w(p-o)/B,\qquad o'=(1-L/B)o.                    \tag{7}
 \end{split}
\]
First perform the \(B\) increases and then the \(A\) increases.
The final first coordinate is \(y+b_0 G+c_0\omega\)
with real polynomials \(y,b_0,c_0\). With the fixed shift \(1/6\)
the checker proves three simultaneous inequalities.
\[
                [c_0,b_0]>0,\qquad [c_0,y]>0,\qquad
                [y,vc_0]>0 .                                  \tag{8}
\]
In fact \(c_0\ne0,\ \Im(b_0/c_0)<0\) and
\(-\pi<\arg(y/c_0)<\theta-\pi\). For the last assertion
the second test puts the argument in \((-\pi,0)\) and the
third requires a positive sine after subtracting \(\theta\).
Consequently \(y/(c_0G)\) has negative imaginary part by (6).
The other terms after division by \(c_0G\) are \(b_0/c_0\)
and \(\omega/G\), so the sum cannot vanish.

### The long row in (7)

For \(H=1\) put \(B_l=B+le,\ \gamma_l=\prod_{j<l}(1-L/B_j)\).
Write \(P_l=p,\ X_l=p-R_1/A\) after \(l\) increases at \(B\).
Then \(X_K\) is the desired final value after the \(A\) step.
With \(P_0=P_1=Lg+\omega,\ X_1=P_1-v(K+1)/B\) we have
for \(1\le l<K\)
\[
 \begin{split}
 X_{l+1}&=X_l-\frac{M v}{A B_l B_{l-1}}
                            (P_{l-1}-\gamma_{l-1}\omega),\\
 P_{l+1}&=(1-A/B_l)P_l+(A/B_l)X_l .                            \tag{9}
 \end{split}
\]
This follows by subtracting \(R_1'/A\) from \(p'\) and using
the previous step for \(S_1-A R_1\).
In the three columns for \(y,b_0,c_0\), the constant terms of
both sequences are \(-L/6,L,1\), respectively. The linear
term subtracted in \(X_1\) occurs only in the first column.

## Uniform certificate

The [checker](verify_multivariate_private_two_shared_units.py)
uses real ball arithmetic on \(0\le e\le1/14\). For each of
the six isolated lists in (1) use (2) and (7) directly on
128 equal subintervals. For \(H=1,\ 2\le K<512\) use (4) and
(9) on 12 equal subintervals. All \(K\ge512\) are covered
together on 32 equal subintervals by the time integration below.
In the long row formulas keep powers of \(v\) through degree
72. All updates are triangular in the degree, so truncation
leaves these coefficients unchanged.

### Coefficient tails

Let \(\|p\|_r=\sum |p_l|r^l\) and take \(r=3/2\) temporarily.
In (4), \(r(f_l-L)/M\le3L/4<.81\), and \(\|P_0\|_r<2\).
If \(E_l\) is the running maximum of \(\|P_i\|_r\) through
\(i=l\), summing the geometric series gives
\(\|Z_l\|_r\le6(2+E_l)\).
Thus \(2+E_K\le4\exp(6rK/M)\le4\exp(4.5)<400\), by bounding
the product of the one-step factors \(1+6r/M\).
In (9) the second equation is a convex combination and
\(M/(A B_l B_{l-1})\le1/K\).
All initial norms are below 3. Adding one to the running
maximum absorbs the \(\gamma\) term, so it stays below
\(4\exp(3/2)\). These estimates bound the \(r\)-norm of
each output by 1000, including the subtraction in \(D_0\).

Write \(\|p\|=\|p\|_1,\ \|p\|_*=\sum(1+l)|p_l|\).
Even after multiplying a tail by \(v\), its starred norm is
below \(\epsilon=10^{-6}\), since
\[
             1000\cdot75(2/3)^{73}<10^{-6}
\]
and \((l+2)(2/3)^l\) decreases for \(l\ge73\).

### Enclosing the coefficients for \(K\ge512\)

Use \(\tau\in[0,1/512]\) enclosing \(1/K\). Divide
\([0,1]\) into 256 equal closed cells. A recurrence
\(Y_{i+1}-Y_i=D_i/K\) is integrated by taking the step
function \(D_{\lfloor Kx\rfloor}\). Its integral up to \(i/K\)
is exactly \(Y_i-Y_0\). Multiply each cell's slope enclosure
by its width and accumulate. The hull of the starting and
updated intervals covers every partial integral within that
cell, by allowing the width to vary from zero to the full width.
No divisibility of \(K\) by 256 is needed.

For a cell \([p,q]\), \(i=\lfloor Kx\rfloor\) and \(x\) in
the cell, the times \(i/K\) and \((i-1)/K\) when defined lie
in \([\max(0,p-2/512),q]\), within the same or preceding cell.
Use this enlarged interval for \(u\) in
\[
 b(u)=1+(1+2e)\tau+eu,\qquad
 f(u)=1+(1+e)\tau+e(1-u).
\]
At \(u=i/K\) these give \(B_i/K,f_i/K\). For the products
\(\pi_i,\gamma_i\) and
\(\sigma_i=\prod_{j<i}(1-A/B_{j+1})\), integrate the logarithm.
For a factor \(1-\tau h/d\), with
\((h,d)=(L,f),(L,b),(2L,b+e\tau)\) respectively, the slope
lies between \(-h/(d-\tau h)\) and \(-h/d\) by integration
of \(1/(1-x)\). Exponentiating the two endpoint enclosures
and taking their hull covers the whole cell by monotonicity.

For clarity the coefficient integrations in the checker are as
follows. All negative degree indices are zero.

* For (4), at degree \(k\) first integrate \(P\) from the
  indicated initial value, using slope
  \(Z_{i,k-1}/(2(1+\tau))\). Next enclose \(Z_{i,k}\) from
  \(2Lt\pi_i\mathbf1_{k=0}-LP_{i,k}\) plus
  \((f((i-1)/K)-L\tau)Z_{i-1,k-1}/(2(1+\tau))\).
  Use the hull of the current and preceding cells for the
  earlier values and include \(Z_{0,k}\) separately at the
  first cell. For degree zero \(P_{i,0}=0,\ \pi_0=1\)
  already include the initial value.
* For (9) use grid time \(i/K\) for \(X_{i+1},P_{i+1}\).
  At degree \(k>0\) the slope of \(X\) is
  \[
      -\frac{1+\tau}{L b(i/K)(b(i/K)+e\tau)}
         (P_{i,k-1}-\gamma_i\omega\mathbf1_{k=1}),
  \]
  with the \(\omega\) contribution only in its own column.
  Use \(P_0=P_1\) at the initial step. Next integrate the
  degree \(k\) coefficient of \(P_{i+1}/\sigma_i\) from zero,
  using slope \(2L X_{i+1,k}/[(b(i/K)+e\tau)\sigma_{i+1}]\),
  then multiply back by \(\sigma_i\). This is (9) divided by
  its product of diagonal factors. Use current and preceding
  cells for \(P_i,\gamma_i,X_{i+1}\), and include the following
  endpoint for \(\sigma_{i+1}\) since \((i+1)/K\) may pass the
  right cell boundary. The recurrence can be continued one
  extra step to fill the interval. Read \(X_K\) in the last
  cell, which contains \((K-1)/K\).

### Testing the sign

For the outer part of (5), \(K\ge512,\ 1/2\le|v|\le1\),
the coefficient of \(U/D_0\) is at most \(1.3/(K+1)\).
For the retained polynomials take a lower bound \(l\) from
the smaller of the two values at \(x=1/2,1\) of
\[
        |[v]D_0|x-|D_0(0)|-x^2\sum_{j\ge2}|[v^j]D_0|-\epsilon .
\]
Concavity gives \(l\le |D_0(v)|\) throughout the annulus for
the full denominator. The checker verifies \(l>0\) and
\[
 1.3\big((\|U'\|+\epsilon)l+
         (\|D_0'\|+\epsilon)(\|U\|+\epsilon)\big)<513l^2.
\]
Use differences at \(v,\overline v\), bounding the difference
of each polynomial by \(2|\Im v|\) times its derivative norm.
The last inequality bounds the absolute imaginary part of
the second term in (5) by less than \(|\Im v|\), so the
first term forces the wrong sign. This only uses a lower
bound for the denominator at the two endpoints of the chord.

For every disk test write \(v=\rho\exp(i\theta)\). Rescale
the two polynomials by substituting \(v/2\) for the half disk.
For real coefficient lists \(p,q\),
\[
 [p,q]=\sum_{j>k}(p_jq_k-p_kq_j)\rho^{j+k-1}
                           U_{j-k-1}(\cos\theta),
\]
where \(U_l(\cos\theta)=\sin((l+1)\theta)/\sin\theta\).
Since \(|U_l|\le l+1\), this bilinear form costs at most
\(\|p\|_*\|q\|_*\). Allow
\(\epsilon(\epsilon+\|p\|_*+\|q\|_*)\) for the coefficient
tails. For retained lists further omit terms with \(j>10\),
allowing
\[
           \|q\|\sum_{j>10}j|p_j|+\|p\|\sum_{j>10}j|q_j|.
\]
The remaining polynomial is converted to Bernstein coefficients
in degrees \(22,10\) in \(\rho,(1+\cos\theta)/2\).
The coefficient at index \(i\) of a power \(x^j\) in degree \(d\)
is \(\binom ij/\binom dj\). Every tensor coefficient exceeds
the total error in every test. Nonnegativity and partition of
unity give (3) and (8) on the indicated disks, completing the proof.

## Replay

From this directory use Python 3.12 and python-flint 0.9.0.

```sh
python3 verify_multivariate_private_two_shared_units.py --jobs 4 --bits 128
```

The checker also makes 100 rational comparisons at ten lists,
five starting orders and both orientations. It forms the original
factorial polynomials, checks their gcd and compares the transferred
identity modulo the polynomial whose root was used. In the opposed
case the unchanged upper polynomial minus its leading term equals
the lower polynomial, with the normalization from (2) contributing
the inverse product of the factors \(1-L/f\) at each shifted
shape \(f\). In the aligned case the product itself multiplies the
upper polynomial in (7). These finite checks supplement the
uniform inequalities. The conclusion concerns the common physical
coefficient ratio at consecutive orders.
