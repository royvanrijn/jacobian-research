# One private unit above the critical directed curvature

Take two ordinary exponent columns in any finite dimension, delete
equal rows and orient the unique private row as \((1,0)\).
The remaining rows \((a_i,b_i)\) have both entries positive.
Write \(d_i=b_i-a_i,\ D_i=|d_i|\) and put
\[
 S=\sum_i\frac{d_i^2}{\max(a_i,b_i)},\qquad
 Y=\sum_i\frac{d_i^2}{b_i},\qquad
 Q_m(z)=m!\sum_{k=0}^m\prod_i(ma_i+kd_i)!\,\frac{z^k}{k!}.
\]

**Theorem.** Suppose \(Y>1\) and put \(\tau=\min(1,Y-1)\).
The roots of \(Q_n,Q_{n+1}\) have disjoint arguments whenever
\[
                              n\tau^4\ge10^{13}(1+\log(5/(2\tau))).                 \tag{1}
\]
If \(S\le15/8\), define \(h\) by (4) below. Then \(h\ge\tau/10\)
and the sharper condition \(nh^4\ge10^9(1+\log(1/(4h)))\) suffices.
Under this condition with \(S\le15/8\), all the roots are simple
and their arguments in \((0,2\pi)\) strictly alternate, starting
and ending at order \(n+1\). Every cross-order angular gap exceeds
\(h/(2n(n+1))\) radians.

The theorem allows unequal total degrees and arbitrary positive
rescalings at each order. Rational Bézout identities therefore
give SFC(2) on these windows over any characteristic-zero field.
For example a decreasing shared row \((2,1)\) with any nonempty
unequal shared tail already has \(Y>1\). For the two shared rows
\((2,1),(3,2)\) one has \(S=5/6\) and \(Y=3/2\).
For this pair the checker gives \(.68150275109<Q<.68150275110\)
in (2) and \(h>.18918\), so \(n\ge10^{12}\) suffices.
For \(\tau=1/10\), (1) suffices from \(5\cdot10^{17}\).
The remaining width above the critical value in (1)
is of order \((\log n/n)^{1/4}\).

The [regular one-private comparison](MULTIVARIATE_EFFECTIVE_ONE_PRIVATE_REGULAR_ANGLES.md)
gives an unevaluated computable cutoff on each fixed band above
one, in the reverse orientation. Here the cutoff is explicit,
with fourth-power and logarithmic dependence on the inverse distance. For \(S\ge15/8\) use the
[averaged exponential section](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md),
called G, since (1) implies \(n\ge10^9\). The remainder of this
proof assumes \(S\le15/8\). For context,
[Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956)
concerns two special bivariate families, and
[Kriecherbauer et al., Theorems 4.1 and 4.2](https://arxiv.org/pdf/0709.1213)
give expansions for zeros of individual exponential sections.
Our sections are averaged and we need the change at one step
in the order uniformly in all shared rows.

The main changes to G are geometric. A real integral equation
chooses the cutoff and gives its distance to the tilted mean.
A sector inequality on the complex balance curve controls the
exponential remainder. On the horizontal contour the largest
permitted shift is tested by the same real balance equation.
Finally the vertical comparison is convex in \(1-\cos\gamma\),
where \(\gamma\) is the height. This last assertion holds
**after** optimizing the density tilt. It avoids an angular
loss estimate with constants degenerating near \(Y=1\).
Two cancellations give the order dependence in (1). Dilating
the local integral removes its quadratic term from the order
derivative. At the endpoint we couple the two tilted Gamma laws
and use an exact differential identity between consecutive sections.

## The real balance and its margins

Use the [normalization of G](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md#identity-and-conventions).
Write \(r_i=d_i/a_i,\ w_i=d_i/b_i,\ Y_i=d_i^2/b_i\), and set
\[
 \begin{split}
 L(q)&=\sum_i[(a_i+d_iq)\log(1+r_iq)-qb_i\log(1+r_i)],\\
 A(q)&=L''(q)=\sum_i\frac{d_i^2}{a_i+d_iq},\qquad P(t)=t A(t),\\
 Z(q)&=\log q+1-q-L(q)-(1-q)L'(q).
 \end{split}
\]
The real part of \(Z\) is independent of the log branch.
Since \(S\le15/8\), the slopes satisfy
\[
                 -2/3\le r_i\le2,\qquad -2\le w_i\le2/3 .
\]
Indeed a ratio \(D_i/\min(a_i,b_i)>2\) would give \(S_i>2\)
where \(S_i=d_i^2/\max(a_i,b_i)\).
The only rows with \(D_i>\min(a_i,b_i)\) are
\((1,3),(2,5)\) and their reversals. For \(D_i\ge4\)
one would have \(S_i\ge D_i^2/(2D_i-1)>15/8\).
Also \(Y\le3S\), and \(S\ge1/2\) since either such a row
occurs or \(Y\le2S\).

On \([0,1]\), \(S\le A\le3S\le45/8\), \(P\) strictly
increases from zero to \(Y\), and \(P'\le9S<17\).
There is a unique \(Q\in(0,1)\) with
\[
       Z(Q)=\int_Q^1 \frac{1-t}{t}\,[P(t)-1]\,dt=0.             \tag{2}
\]
Indeed \(Z(1)=0,\ Z'(t)=(1-t)(1-P(t))/t\), and \(Z(0+)=-\infty\).
In particular \(P(Q)<1\).
Adding a row increases the integral, so can only decrease this
interior crossing. If any of the four exceptional rows above
occurs, \(Q<.35\) by testing the individual row at .35.
The [checker](verify_multivariate_private_one_supercritical.py)
includes these and the scalar inequalities below.

Set
\[
 \ell_0=1+\log Q-L'(Q)=Q-\int_0^Q t A(t)\,dt,\quad
 c=1-\ell_0,\qquad \mu=L'(1).
\]
Here \(0<\ell_0\le Q-Q^2/4\le.75\), and
\(Q\ge e^{-1-45/16}>.02\) by integrating \(A\)
against \(1-t\) to obtain \(-L'(0)\).
The balanced integral gives
\[
 1-Q\ge3\tau/8,\qquad 1-P(Q)\ge\tau/10,\qquad
                         \mu-c\ge\tau^2/96.                      \tag{3}
\]
For the first bound observe
\[
 Y-P(Q)=(1-Q)\sum_i\frac{Y_i}{1-w_i(1-Q)}
           \le\frac{Y(1-Q)}{1-2(1-Q)/3}.
\]
Thus \(1-Q\ge (Y-1)/(Y+2(Y-1)/3)\).
For the second bound use \(P(Q)\le(45/8)Q\) if \(Q\le.16\).
Otherwise give \([Q,1]\) probability density proportional to
\((1-t)/t\), so \(\mathbb E P=1\).
With \(v=(t-Q)/(1-Q)\), each row gives
\[
 \frac{P_i(t)-P_i(Q)}{P_i(1)-P_i(Q)}
      =v\,\frac{1+r_i}{1+r_i t}\ge\frac{v}{3-2t}.
\]
This lower bound is increasing and convex in \(v\).
The mean of \(v\) increases with \(Q\) since the density
is proportional to \((1-v)/(Q+(1-Q)v)\) and the density
ratio for a larger \(Q\) increases in \(v\).
At \(Q=.16\) its mean is
\[
     m_0=\frac{(1-Q^2)/2+Q\log Q}{(1-Q)(-\log Q-1+Q)} .
\]
Substitution in \(v/(3-2t)\) gives more than \(1/10\).
Hence \(1-P(Q)\ge(Y-P(Q))/10\).

For the last bound let \(\mathbb E\) now use density \(1/(Jt)\)
on \([Q,1]\), \(J=-\log Q\). By (2),
\[
 \mu-c=\int_Q^1(P(t)-1)\,\frac{dt}{t}
       =J\frac{\operatorname{Cov}(t,P(t))}{\mathbb E(1-t)}.
\]
Every row derivative \(P_i'\) is at least one third of its
secant slope on this interval, by the ratio of the endpoint
row denominators. Thus the covariance is at least
\((Y-P(Q))\operatorname{Var}(t)/(3(1-Q))\).
Use \(J\operatorname{Var}(t)\ge(1-Q)^3/12\) by minimizing
the unweighted integral of \((t-a)^2\) in \(a\).
This gives \((Y-P(Q))(1-Q)/36\) and proves (3).

In the rest of the proof put
\[
 h=\min\{1/4,\ 1-Q,\ 1-P(Q),\ \sqrt{\mu-c}\},\qquad
 d=10^{-4}h^3,\quad mh^4\ge10^9(1+\log(1/(4h))).                            \tag{4}
\]

Then \(1-Q\le60h\). Indeed \(P'\ge S/3\ge1/6\) gives
\(Y-P(Q)\ge(1-Q)/6\), so use the lower bounds just proved for
\(1-P(Q)\) and \(\mu-c\), including \(1-P(Q)\ge.1\)
when \(Q\le.16\). Also
\[
                     \frac{\log m}{mh^4}\le\frac{27}{10^9}.
\]
It suffices to substitute the least real order allowed in (4)
and use \(\log(1+t)\le t\) at \(t=\log(1/(4h))\ge0\).

## Sector and radius bounds

Use \(\ell=\log|z|\) and \(\theta=|\arg z|\in[0,\pi]\).
On \(\ell\le\ell_0+d\) and at zero take the solution near zero of
\[
 q=ze^{-1+L'(q)},\qquad F(z)=L(q)-q L'(q)+q,\qquad
 zF'(z)=q .
\]
It is simple and analytic there with
\[
 u=|q|\le q(|z|)<Q_+=Q+h^2/1000,\qquad
                 P(Q_+)\le1-.99 h .                              \tag{5}
\]
Indeed the derivative of \(1+\log t-L'(t)\) is
\((1-P(t))/t\), so the real image in log coordinates at \(Q_+\)
exceeds \(\ell_0+d\). For each row
\(\Re L_i'(q)\le L_i'(u)\) by monotonicity in \(\Re q\)
at fixed modulus. The row log arguments have positive real part
on this disk, using \(Q<.35\) for the exceptional rows.
Apply Rouché at \(Q_+\), and then compare at \(u\)
on the increasing real branch. Write
\[
 x=\Re q,\quad v=\Im q,\quad y_*=L'(q),\quad \eta=\Im y_*.
\]
By conjugation use the upper half-plane. The saddle is upper
there by continuation since real \(q\) would imply real \(z\).
The arctangents in \(\eta=\sum_i d_i\arg(1+r_iq)\)
are taken with the signs of \(d_i v\). Thus
\(\psi=\theta+\eta=\arg q\in[0,\pi]\).

If \(x\le0\), then \(u<.54\).
It suffices to consider the case without exceptional rows.
Compare to the real inverse at \(Q_+\).
An increasing row subtracts from \(\log Q_+\) in the upper
bound on \(\log u\) at least
\[
 D_i\log\frac{1+r_i Q_+}{\sqrt{1+r_i^2 Q_+^2}}
                        \ \ge\ Y_i Q_+\log2 .
\]
Use \(\log(1+a)\ge a\log2\) for \(0\le a\le1\) with
\(a=2r_i Q_+/(1+r_i^2 Q_+^2)\).
For a decreasing row put \(k=-r_i\le1/2\). The loss is at least
\(-D_i\log(1-kQ_+)\ge Y_i(Q_+/2+Q_+^2/8)\), by the first
two powers and minimization at \(k=1/2\).
Thus \(u\le Q_+\exp(-Q_+/2-Q_+^2/8)\le e^{-5/8}<.54\).

At each \(\theta\) the equation
\(\ell=\Re F(e^{\ell+i\theta})\) has exactly one solution
\(\ell_*(\theta)\) in \((-\infty,\ell_0]\).
Indeed the difference increases with derivative \(1-x\),
and \(\Re F\) decreases with \(\theta\) on each circle.
The initial value is \(\ell_*(0)=\ell_0\).
On this curve
\[
 \Re Z(q)=0,\qquad
                    -1/\sqrt3<\ell_*'(\theta)=-v/(1-x)\le0.       \tag{6}
\]
To prove the strict sector bound suppose \(v=(1-x)/\sqrt3\).
Then \(u\ge1/2\), so there are no exceptional rows, and \(x>0\)
by the negative-side estimate. Put \(p=1-q\). Direct integration
of \(Z'\) along the segment from 1 gives
\[
 Z(q)=p^2\int_0^1 t\left[\sum_i\frac{Y_i}{1-w_i t p}
                              -\frac{1}{1-tp}\right]dt .
\]
At the proposed equality write \(s=t(1-x)\).
Taking real parts reduces the bracket after multiplication by
\(p^2\), up to a common positive factor, to
\[
 \sum_i Y_i f(w_i s)-f(s),\qquad
                 f(s)=\frac{1-2s}{1-2s+4s^2/3}.
\]
For \(0\le s\le1/2\) we have \(f(w_i s)\ge f(s)\ge0\)
since \(-1\le w_i\le1/2\), using the formula
\(f(s)=1-(4s^2/3)/(1-2s+4s^2/3)\).
For \(1/2<s\le1\), \(f(w_i s)\ge0>f(s)\).
The integral is strictly positive by \(Y>1\), a contradiction.
This proves (6) by continuity from the positive ray.

At \(\theta=\pi\), \(q\) is negative and \(|q|\le|z|/e\)
since \(L'(0)<0\). Radial integration gives
\(-\ell_*(\pi)\le e^{\ell_*(\pi)-1}\), hence
\(\ell_*(\pi)>-.28\).
Consequently \(D=\ell_0-\ell_*(\theta)\le\min(1.03,\theta/\sqrt3)\).
This gives the angular loss
\[
                e^{-D}\cos\theta-1+D\le-.005\theta^2 .          \tag{7}
\]
In fact \(e^D(1-D)\ge1-D^2/2-D^3/3-.18D^4\) by the power
series at the largest \(D\). Subtracting the cosine upper
polynomial through degree four at \(\sqrt3D\) gives at least
\(D^2(1-D/3-.555D^2)\), still at least \(.022 D^2\)
after multiplication by \(e^{-D}\).
Convexity of \(\cos\sqrt t\) through \(t=\pi^2\) gives the extra
loss at least \(.02(\theta^2-3D^2)\), by the chord from \(3D^2\)
to \(\pi^2\). The checker verifies the endpoint constants.

For \(|\ell-\ell_*|\le b\le.001 h^2\), put \(\delta=\ell-\ell_0\).
A Taylor bound in \(\ell\), using
\(1-e^{-D}\cos\theta\le D+1-\cos\theta\le2\theta\), gives
\[
         e^\delta\cos\theta-1-\delta
              \le-.005\theta^2+2b\theta+b^2
              \le-.002\theta^2+335 b^2 .                         \tag{8}
\]

## Contour bounds for the full exponential

Use (1)–(3) of G for the shared Gamma law of \(U\), its
exponential tilt \(\mathbb E_1\) and its multiplier
\(B_m=B\exp R_m,\ B(q)=\prod(1+r_iq)^{1/2}\).
Thus \(\mathbb E e^{mqU}=e^{mL(q)}B_m(q)\) and
\[
 P_m(z)=J_m(z)+z^m B_m(1)d_m H_m(z),\quad
 J_m(z)=\mathbb E[e^{m z e^{U-1}}\mathbf1_{U\le c}],
 \qquad d_m=m^m e^{-m}/m! .                                      \tag{9}
\]
Here \(P_m\) is the rescaled polynomial, distinct from the real
function \(P(t)\). Since \(\sum_i 1/a_i\le\sum_i|r_i|\le45/8\),
the bound (1) of G on \(R_m,\partial_m R_m\) holds throughout
the lines below.

On \(|\ell-\ell_*|\le d\) define
\[
 I_m=e^{-m F}J_m/B(q),\quad a=A(x),\quad C=A(q),\qquad
 I_*=(1-q C)^{-1/2}.
\]
We prove
\[
 |I_m-I_*|<.02,\qquad
 |I_{m+1}-I_m|\le\frac{.02}{m} .                        \tag{10}
\]

### Horizontal comparison up to the unit exponential argument

Use the [shifted horizontal of G](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md#the-horizontal-and-its-endpoint)
at \(y=y_*+s\), ending at \(c+i\eta\), and take the real tilt
in the fixed interval \([t_l,1]\), with \(t_l=\min(x,0)-.01\).
Throughout that interval
\[
 1+r_i t\ge.27,\quad |r_i/(1+r_i t)|\le8,\quad
                       .25\le A(t)\le22.
\]
Use \(u<.351\) with an exceptional row, and the bound at \(x\le0\)
otherwise. Also
\[
 \nu_i=\frac{r_i v}{1+r_i x},\quad |\nu_i|\le1,\quad
               \Re C\ge a/2,\quad |C|^2\le a\Re C .
\]
For \(|r_i|u\le.702\), the maximum ratio is bounded by
\(.702/\sqrt{1-.702^2}<1\). This covers the exceptional case,
\(x\le0\) and all decreasing rows. Otherwise \(0<r_i\le1,\ x>0\).
The bounds on \(C=\sum A_i(x)/(1+i\nu_i)\) follow by
Cauchy–Schwarz. Thus \(\Re(1/C-q)\ge(1-P(x))/a\),
\(|1-q C|\ge.49 h,\ |1-q C|\le23\).
The log of \(1-qC\) is given by the two right half-plane
factors \(C\) and \(1/C-q\), with argument bounded by \(\pi\).

As in G the rowwise frequency maxima give relative real exponent
per unit order at most
\[
       B_x(s,t)=x(e^s-1)-ts+L(t)-L(x)-(t-x)L'(x)                 \tag{11}
\]
before the multiplier. Minimize over the tilt interval.
The optimum is \(L'(t)=L'(x)+s\), clipped at the endpoints.
The optimized derivative in \(s\) is \(xe^s-t\).
For \(s<0\) it is positive, as follows directly for \(x\le0\)
and by the increase of \(P(t)\) for \(0<t<x\).
On the frozen left it is at least .01. For \(s>0\) and \(x\le0\)
it stays negative. For \(x>0\), until \(s_0=-\log x\) it can
change sign only from negative to positive. Indeed before clipping
the sign is given by \(\log x+L'(t)-L'(x)-\log t\).
This expression starts at zero, decreases then increases, by
the increase of \(P(t)\). If the tilt reaches one before \(s_0\),
the derivative is nonpositive there and up to \(s_0\).

The endpoint is at
\[
    s_e=c-\Re L'(q)=\delta-\log u
       \ge-\log Q-[L'(Q_+)-L'(Q)]\ge.99h .
\]
For positive \(x\) we have \(s_e\le s_0+d\). At \(s_0\)
the choice \(t=1\) in (11) gives **exactly \(Z(x)\)**.
For \(0<x\le Q-h^2/1000\) this is at most \(-h^4/1000\)
by integration of \(Z'\) up to \(Q\).
For \(Q-h^2/1000\le x\le Q_+\) it is at most \((1-Q)d\le.006 h^4\)
at the actual \(x\), since \(x\le q(|z|)\) and
\(Z'=(1-t)(1+\log t-L'(t))'\) on this segment.
Moreover the \(t\)-derivative of (11) at \(t=1,\ s=s_0\) is
\(\mu-L'(x)+\log x\ge.9h^2\) by (4) and \(Q>.02\).
Using \(t=1-h^2/10\) instead gains at least
\(.09 h^4-3h^4/100>.05h^4\).
From \(s_0\) to \(s_0+d\) keep the respective test tilt
\(1\) or \(1-h^2/10\). The tested bound increases by
at most \(d^2+dh^2/10<.00001 h^4\).
These estimates control the entire right end once a loss has
been proved just outside the saddle.

### Convexity at the vertical connector

At the real point \(y=c\), use \(t=1-h^2/10\) to give
\(L(t)-tc\le-c-.07 h^4\) by (4).
On the band of width \(d\) we have
\(1-x\le60h+3(2\theta+d)/h\). In fact
\(|\partial_{\log z}q|=|q/(1-q C)|\le3/h\) on the disk of (5)
by the same bounds on \(C\), so compare to \(Q\) using (6).
Thus \(|\ell-\Re F|\le d(60h+3(2\theta+d)/h)\)
by radial integration. With (8) the relative log rate there is
bounded above by
\[
 -.07h^4+d(60h+3(2\theta+d)/h)-.002\theta^2+335d^2<-.06h^4.                         \tag{12}
\]
The bound at the top \(y=c+i\eta\) comes from (11).
We show that the larger of the two bounds suffices at every
intermediate height, with no smallness requirement on \(a u\).

If \(\eta>0\), write \(\alpha_i=\arctan(\nu_i)/\eta\).
Then \(\sum d_i\alpha_i=1,\ |\alpha_i|\le1\) because
the summands in \(\eta\) all have the same sign.
At \(y=c+i\gamma\) assign the imaginary parts \(d_i\alpha_i\gamma\)
to the individual rows. The optimized upper bound on the real
rate before subtracting \(\Re F\) is
\[
 e^\delta\cos(\theta+\gamma)+
 \min_{t_l\le t\le1}\left\{ L(t)-tc-
       \sum_i(a_i+d_i t)\log\cos(\alpha_i\gamma)\right\}.         \tag{13}
\]
This follows by maximizing in each row frequency as in
(11) of G. At the top the allocations are exactly those of
the horizontal calculation, so the two optimized values agree.

Set \(b=1-\cos\gamma\). The first term in (13) is convex in
\(b\), since \(\sin\gamma=\sqrt{b(2-b)}\) and \(\sin\theta\ge0\).
For \(|\alpha|\le1\) the function
\(\cos(\alpha\gamma)\) is concave in \(b\).
Indeed \(\sin(|\alpha|\gamma)/\sin\gamma\) increases
by the decrease of \(t\cot t\) on \((0,\pi)\), so the derivative
in \(b\) is nonincreasing. These cosines remain positive here.
Up to affine terms each row in braces has the form
\(p\log(p/q')\) for \(p=a_i+d_i t,\ q'=\cos(\alpha_i\gamma)\).
This is jointly convex in positive \(p,q'\) by its Hessian
and decreasing in \(q'\). Hence the braces are jointly convex
in \(t,b\). Minimizing over the same tilt interval preserves
convexity in \(b\), by interpolating two minimizing tilts.
This proves the claim on the whole connector.
If \(\eta=0\) only the real endpoint is needed.

### Uniform errors through the saddle

Here we give the estimates for replaying the
[local integral calculation of G](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md#local-integral-and-tails)
with a shrinking Hessian margin.
Put \(\lambda=s/\sqrt a,\ k=\sqrt a(w-v)\) for Fourier
frequency \(w\). Use \(t=x+\lambda/\sqrt a\) when
\(|\lambda|\le.001 h\), and the minimizing tilt otherwise.
The straight tilt is available on this whole segment by (5)
and the bound on \(s_e\). Set
\[
 f=\lambda+i k,\quad R=|f|,\qquad
 \begin{split}
 U_1&=q(e^s-1-s)+L(q+f/\sqrt a)-L(q)-f y_*/\sqrt a-f\lambda,\\
 U_2&=a q\lambda^2/2+(C/a) f^2/2-f\lambda .
 \end{split}
\]
These are the exponent and its quadratic part after removing \(F\).
On the rectangle \(|\lambda|\le.001h,\ |k|\le.01h\)
we have
\[
 \begin{split}
 \Re U_1,\ \Re U_2 &\le-.4 h\lambda^2-.2(k-\kappa\lambda)^2,\\
 |U_1-U_2|&\le18|\lambda|^3+.35 R^3,\qquad |U_1|\le13R^2,         \tag{14}
 \end{split}
\]
where \(\kappa=\sum A_i(x)\nu_i/a\) has modulus at most one.
In fact \(|s|\le.002,\ R\le.003\).
The real quadratic coefficient in (11) on the straight tilt
is at most \(-.99 h/2\). The cubic error is bounded by
\((18+.35)|\lambda|^3\), using
\(22\sqrt{22} e^{.002}/6<18\) and
\(|L'''(q+\beta f/\sqrt a)|\le 2a^{3/2}/(1-.006)^2\)
for \(0\le\beta\le1\), also from \(x\) on the real segment.
The last inequality follows by bounding each normalized row
slope by \(2\sqrt a\). Indeed the denominator
\(a_i+d_i x\) can be below one, but it is at least .27, so
\[
  \frac{|d_i|}{a_i+d_i x}
       =\frac{\sqrt{A_i(x)}}{\sqrt{a_i+d_i x}}\le2\sqrt a .
\]
Thus the relative displacement of any denominator is at most
\(2R\le.006\). These same constants give the absolute
Taylor bound. The maximizing frequencies correspond to
\(k=\nu_i\lambda\). The ratio \(|r_i w/(1+r_i t)|\)
is at most \(1.005/.999\) throughout the local rectangle.
The negative real second derivative per row in frequency is
\(A_i(t)/(1+(r_iw/(1+r_it))^2)\).
Using \(A_i(t)\ge A_i(x)/1.001\) gives the second loss in
(14) after taking the weighted mean. The quadratic bound
follows by scaling to zero.
Outside this frequency interval the extra loss is at least
\(.2(.009h)^2\) by monotonicity on either side of the row optima.

Off the local \(s\) interval the optimized loss is at least
\(3\cdot10^{-7}h^4\) by (11) and its shape, since it is at least
\(.4\cdot10^{-6}h^3\) at the local boundary.
Thus the same lower loss holds on the connector.
All maximizing frequencies have modulus below 3 since they
are \(v+(t-x)\nu_i\) on the horizontal and the scaled arctangents
only decrease their size on the vertical.
Up to \(|w|=5\) the negative second derivatives sum to at least
\(.25/(1+40^2)\). Beyond 5 the extra loss relative to the row
maxima is at least \(.0002(1+|w|-5)\) by concavity.
Also \(\log|B_m(t+iw)/B(q)|\le11+3|t+iw|\)
by (1) of G and the row denominator bounds.
These estimates justify Fourier inversion and the shift as in G.
In particular the intermediate heights scale the same arctangents,
so the inversions are analytic and agree on every admissible tilt
line, and \(t_l<0\) closes the contour at the far left.
The full length from the left freezing point to \(c\) equals
\(c-L'(t_l)-\epsilon\) with \(\epsilon=\Re L'(q)-L'(x)\),
and is below 60 by \(|L'(0)|\le45/16\) and
\(|\epsilon|\le a|v|/2\le11\).
The frozen tail costs at most \(100/m\) in length and the
vertical adds at most \(\pi\). Consequently the omitted part
in \(I_m\) is less than \(1/m\), by
\[
 \frac{70m}{2\pi}\left(10e^{27-3\cdot10^{-7}mh^4}
                 +\frac{2e^{27-.0002m}}{.0002m-3}\right).
\]
Here \(3\cdot10^{-7}mh^4\ge11\log m\) by (4),
and \(e^{27}\le3m\). All later exponential comparisons follow
from the same lower bound on \(mh^4/\log m\).

The full integral of \(e^{m U_2}\) with measure
\(m\,d\lambda\,dk/(2\pi)\) equals \(I_*\) by integration first
in \(k\). Its omitted part is below \(1/m\) using half the loss
in (14) for integration. Introduce
\(X=\sqrt{mh}\lambda,\ V=\sqrt m(k-\kappa\lambda)\).
Then \(\sqrt{mh}R\le2|X|+.5|V|\).
Apart from \(h^{-1/2}\), the dominating measure has density
\(e^{-.4X^2-.2V^2}/(2\pi)\). Its mass is below 2,
its \(|X|^3\) integral below 4 and its moments of
\(2|X|+.5|V|\) at orders one through three below \(5,17,79\).
The checker uses the Gaussian moments and the triangle inequality.
The multiplier \(B_m(q+f/\sqrt a)/B(q)\) has modulus below 1.2,
distance to one at most \(4R+24/m\), and order derivative
at most \(24/m^2\) by (1) of G and
\(\sum_i |d_i|/(a_i+d_i x)\le a\).
Thus the first error in (10) is bounded by
\[
       \frac{125}{\sqrt m\,h^2}+\frac{50}{m\sqrt h}<.02 ,
\]
using (14) on the segment between \(U_1,U_2\) and adding the
multiplier error and both tails.

For the order difference use real orders on the local rectangle.
Scale both \(\lambda,k\) by \(1/\sqrt m\) from fixed integration
coordinates. This removes \(m\) from the measure. With
\(D_0=\lambda\partial_\lambda+k\partial_k\), the derivative of
the exponent in \(\log m\) at fixed scaled coordinates is
\(m(U_1-D_0U_1/2)\). The quadratic cancels, leaving
\[
           |U_1-D_0U_1/2|\le50|\lambda|^3+.9R^3 .
\]
Indeed use the two absolute cubic bounds from (14) and for
\(D_0(U_1-U_2)\) use three times those bounds by Taylor
expansion of the first derivatives along the straight radius.
The log-order derivative of the multiplier is at most
\(3R+24/m\) in absolute value, using
\(|\partial_q\log B|\le a/(2\cdot.994)\) on that radius and
Cauchy with radius .01 on \(R_m\), in addition to the direct
derivative. Thus the integrated cost is at most
\[
 \frac{1.2(50\cdot4+.9\cdot79)+3\cdot5}{\sqrt m\,h^2}
                   +\frac{48}{m\sqrt h}<.011.
\]
The expanding boundary costs less than \(1/m\).
Indeed the scaled area is at most \(m\), with log-order
derivative equal to that area, and the loss on every edge
is at least \(3\cdot10^{-7}mh^4\) by (14).
Integrate from \(m\) to \(m+1\) in log order. The two
omitted tails of the actual integral each cost less than
\(1/m^2\) by their displayed bound, giving (10).

## The endpoint average

For this calculation allow the wider band
\(|\ell-\ell_*|\le b_0=.001 h^2\).
Then \(-1.031\le\delta\le b_0,\ \delta\ge-\theta/\sqrt3-b_0\).
Set \(g(y)=1/(1-e^{1-y}/z)\).
We show
\[
 H_m=g(\mu)(1+\omega_m),\qquad |\omega_m|\le\frac{1000}{m h^4}.
                                                                    \tag{15}
\]
Here \(|g(\mu)|>1/4\) by \(\mu>c\) and the lower bound on
\(\delta\). With \(W=U-\mu\), the two cumulants under the
tilted law as in G give
\[
 |\mathbb E_1 W|\le4/m,\qquad \mathbb E_1 W^2\le6/m .
\]
Indeed the mean correction and variance are
\((\log B_m)'(1)/m,\ Y/m+(\log B_m)''(1)/m^2\).
Use \(\sum_i|d_i|/b_i\le Y\le45/8\) and Cauchy on \(R_m\)
with radius .01. We also have
\[
 \Pr_1(|W|>.01 h^2)\le3 e^{-.000007 m h^4},\qquad
 \Pr_1(U\le c+.5 h^2)\le2 e^{-.02 m h^4} .
\]
For the first probability use the tilts \(\pm.0015 h^2\),
for the second \(-.08 h^2\) and \(\mu-c\ge h^2\).
Indeed on \(|t|\le.01\) use \(A(1+t)\le6\) for real \(t\)
and \(|\log B_m(1+t)-\log B_m(1)|\le3|t|+40/m\).

Write \(s=U-c,\ r=ze^{U-1}\), so \(\log|r|=\delta+s\).
For \(s\le0\) the integrand in \(H_m\) is
\(-mr\int_0^1(1-t)^m e^{mrt}\,dt\) as in (16) of G.
This costs at most \(2m\exp(.000002 m h^4)\) by
\(|r|\le e^{b_0}\) and \(\log(1-t)\le-t-t^2/2\).
For \(s>0\) the integrand is the reversed section
\(G_m(r)=m!(mr)^{-m}\sum_{j=0}^m(mr)^j/j!\).
Its modulus is at most \(m+1\) if \(|r|\ge1\).
Otherwise it is the integral just displayed plus a term of
modulus at most
\[
              3\sqrt m\, e^{m(\Re r-1-\log|r|)}.
\]
The exponent per unit order decreases with \(s\) up to
\(|r|=1\), hence is at most \(-.002\theta^2+.000335 h^4\)
by (8). With the second probability bound the entire part
\(s\le.5h^2\) contributes less than \(1/m^2\).

For \(s>.5h^2\), both \(|1-1/r|\) and \(|1-r|\) exceed
\(.24h^2\). If \(\theta\ge.25 h^2\) minimize over the modulus
to get \(\sin\theta\) up to \(\pi/2\) and one thereafter.
Otherwise \(\log|r|>.35h^2\).
Also \(|r|<1\) implies \(\theta>.85 h^2\), so the exponential
above has rate less than \(-.001 h^4\).
The [section estimates (17) of G](MULTIVARIATE_PRIVATE_ONE_GAMMA_SECTION.md#pointwise-section-estimates)
therefore give
\[
    |G_m(r)/g(U)-1|\le\frac{17}{m(.24h^2)^2}.
\]
Indeed the summation by parts for \(|r|\ge1\) and the integral
estimate by parts for \(|r|<1\) are unchanged. In the latter
case the extra exponential term still costs less than
\(1/(m|1-r|^2)\) in relative error since \(|r|\ge e^{-1.031}\).

On \(|W|\le.01h^2\) the segment from \(\mu\) to \(U\) stays in
\(s>.5h^2\), so
\[
 |g'/g|\le5/h^2,\quad |g''/g|\le55/h^4,\quad |g/g(\mu)|<1.06 .
\]
The omitted expectations of the constant and linear Taylor terms
cost less than \(1/m^2\) in relative error by Cauchy–Schwarz
and the first probability bound. For the omitted part with
\(s>.5h^2\) use the same probability and \(|g(U)|<1/(.24h^2)\).
With the lower tail already estimated, all discarded terms cost
less than \(1/(m h^4)\) in relative error. Thus the Taylor
estimate and the pointwise error together give (15) since
\[
             4\cdot5+1.06\cdot55\cdot3+1.06\cdot17/.24^2+1<1000 .
\]

### Coupling consecutive orders

Put \(N=n+1\). On the narrower band of width \(d\) we claim
\[
           |H_N-H_n|\le \frac{3\cdot10^8}{n^2 h^4}|g(\mu)| .
                                                                    \tag{15a}
\]
Two separate estimates from (15) would lose a factor of the order.

Write \(U_m\) for the variable under its order-\(m\) tilted law.
Its Gamma shapes are \(mb_i+1\). Use independent Beta variables
\(V_i\) with parameters \(nb_i+1,b_i\), independent also of all
order-\(N\) Gamma variables. Multiply each of the latter by
\(V_i\) to obtain the order-\(n\) Gamma variables.
Indeed in the densities of two independent unit-rate Gammas
of shapes \(nb_i+1,b_i\), changing to sum and first proportion
gives the product of the sum density and the Beta density, with
Jacobian equal to the sum. This is the elementary identity used in
[Seppäläinen's proof of Lemma 3.2](https://arxiv.org/pdf/0911.2446).
Here the dependence on the order gives, with \(l=\log(N/n)\),
\[
             U_n=U_N+Z,\qquad Z=\sum_i d_i(\log V_i+l).
\]
In particular \(Z\) is independent of \(U_N\).
For \(b=b_i\) the moment of \(V_i\) at power \(t\) near zero is
\(\prod_{j=1}^b(nb+j)/(nb+j+t)\) by the Beta integral.
Thus the mean of \(-\log V_i\) differs from
\(\int_0^b (nb+s)^{-1}ds=l\) by at most \(1/(n^2 b)\)
by right sums. Its variance is at most \(1/(n^2 b)\)
by summing the inverse squares. With \(T=Z-l\) we get
\[
 |\mathbb E(T+1/N)|\le7/n^2,\quad
          \mathbb E T^2\le8/n^2,\quad \mathbb E|T|\le3/n .
\]
Use \(0\le l-1/N\le1/n^2,\ \sum_i |d_i|/b_i\le Y\le45/8\).

Define \(J(y)=G_N(ze^{y-1})\), with \(G_N\) the reversed
section above. We have the exact identity
\[
                G_n(ze^{U_n-1})=J(U_N+T)+J'(U_N+T)/N .
\]
Indeed the multiplier on the term of reversed index \(j\) is
\((N/n)^j(1-j/N)\), converting \(N^{\underline j}/N^j\)
to \(n^{\underline j}/n^j\) and killing the last term.

On the joint event \(|U_m-\mu|\le.01h^2\) for \(m=n,N\),
the segment between \(U_N\) and \(U_N+T\) stays within
\(.0101h^2\) of \(\mu\). For any point of that segment,
a complex disk of radius \(.00025h^2\) there gives
\(|J|\le1.1 |g(\mu)|\). Indeed absorb the disk displacement
into \(\log z\), remaining in the band of width \(b_0\) by (6).
Use the pointwise section estimate above and integrate
\(|g'/g|\le5/h^2\) along the real and complex displacements.
Cauchy gives
\[
      |J'|\le 4400 |g(\mu)|/h^2,\qquad
      |J''|\le 3.52\cdot10^7 |g(\mu)|/h^4 .
\]
Taylor expansion about \(U_N\) now leaves the linear term
\((T+1/N)J'(U_N)\) and an error bounded by the second derivative
bound times \(T^2/2+|T|/N\). For the linear term keep just the
order-\(N\) event so that independence applies. The cost of this
extension is below \(|g(\mu)|/n^2\) by Cauchy–Schwarz and the
probability bound for the other event. Similarly the omitted
parts of the two averages together cost less than
\(10|g(\mu)|/n^2\), using the tail estimates in (15) and the
bounded integrand on either individual good event.
Since \(7\cdot4400+7\cdot3.52\cdot10^7+11<3\cdot10^8\),
this proves (15a).

## Comparing consecutive phases

On the band of width \(d\) take
\[
 K_m=\log B(q)+\log I_m-\log B_m(1)-\log d_m-\log H_m,\qquad
 F_m=F+K_m/m.
\]
Use the logs real at positive \(z\). For \(I_m\) use (10)
around \(I_*\), which has modulus at least \(1/\sqrt{23}\).
For \(H_m\) use (15) and the principal log of \(1-e^{1-\mu}/z\).
At \(\theta=0\) the latter argument is positive by \(\mu-c\ge h^2\).
All logs are single valued and respect conjugation.
By (9) the root equation becomes
\[
                             e^{m F_m(z)}=-z^m .                 \tag{16}
\]
On this band
\[
 \begin{split}
 |K_m|&\le50+\tfrac12\log m+3|\log h|\le3\log m,\qquad
 |\Im K_m|\le20,\\
 |K_N-K_n|&\le4/n.
 \end{split}
\]
Indeed \(|\log B(q)|\le11\) by integrating on the straight
radius using \(\sum |r_i|\le45/8,\ \Re(1+r_iq)\ge.27\),
and similarly for \(B(1)\). Use \(.49h\le|1-q C|\le23\)
and \(1/4<|g(\mu)|<1/(.24h^2)\).
The consecutive log changes for \(I,H\) are bounded by
\(.2/n\) and \(.4/n\), respectively.
This follows from (10), (15) and (15a) by taking logs relative
to the same leading terms and using \(nh^4\ge10^9\).
Use (1) of G on \(R_m\), Stirling's bound for \(d_m\) and
\(|\log(d_N/d_n)|=1-n\log(1+1/n)\le1/(2n)\).

On the inner band \(|\ell-\ell_*|\le d/10\), log-coordinate
disks of radii \(d/2\) and \(b_0/2\) lie in the respective
outer bands by (6). Dots denote log-coordinate derivatives.
The bound on the imaginary part gives
\[
 |\dot K_m|\le80/d,\qquad |\ddot K_m|\le320/d^2
\]
since each positive Fourier coefficient of the imaginary part
on a circle is the corresponding Taylor coefficient times the
radius power divided by \(2i\). By \(\dot F=q,\ \ddot F=q/(1-q C)\),
\[
 \begin{split}
 |\dot F_m-q|&<.001 h,\qquad |\ddot F_m|\le33/h^2,\\
 |\dot K_N-\dot K_n|&\le\frac{8}{n d}<.001 h .
 \end{split}                                                     \tag{17}
\]
For the last line use Cauchy for the consecutive log change.
Here \(320/(m d^2)\le32/h^2\) and \(80/(m d)\le.0008 h\)
by (4).

At fixed angle the function \(\ell-\Re F_m\) increases
with derivative at least \(.99 h\) by (5) and (17).
It has opposite signs on the inner boundaries since
\(3\log m/m<.99 h d/10\). Write \(\ell_m(\theta)\)
for its unique zero. Then \(|\ell_m'|\le.6\).
Indeed the change from \(q\) on the original curve to
\(\dot F_m\) on this curve costs at most
\(.001 h+3d/(10h)<.002h\). Apply (6) to the ratio of
imaginary to real parts of \(1-\dot F_m\), using
\(1-x\ge.999 h\) on the original curve.
By reflection use angles through \(2\pi\).
Along this new curve the phase \(b_m=m(\theta-\Im F_m)\)
has derivative
\[
 b_m'=m\frac{|1-\dot F_m|^2}{1-\Re\dot F_m}\in(0,2m],
\]
since \(|\dot F_m|<1\). It goes from zero to \(2\pi m\).
Thus the odd multiples of \(\pi\) in (16) give \(m\) distinct
simple roots and exhaust the degree.

By the radial derivative bound and the change in \(K_m/m\),
\[
 |\ell_N-\ell_n|\le \frac{2(4+3\log n)}{h nN}.
\]
Compare the phases at \(0\le\theta\le\pi\), first at radius
\(e^{\ell_n}\) and then moving the order-\(N\) radius.
There \(|\Im F|\le(1-.999h)\theta\) by (5) at constant radius.
For \(\Im(K_N-K_n)\) integrate (17) along the order-\(n\) curve.
This curve and every fixed convex combination of the two curves
in log coordinates have speed below 1.2. Along each such curve
\(|\Im\dot F_N|\le40\theta/h^2\) by (17) and reality on the
positive ray. Therefore
\[
 |b_N-b_n-\theta|\le\theta\left(
 1-.999h+1.2\cdot.001h+
 \frac{80(4+3\log n)}{n h^3}\right)
                         \le(1-.9h)\theta .                      \tag{18}
\]
The last summand is below \(.001h\) by (4).
Thus \(0<b_N-b_n<2\pi\) for \(0<\theta<2\pi\), using reflection
for the lower half. This proves strict alternation.
At any order-\(N\) root reflected into \(0<\theta\le\pi\)
we have \(\theta\ge\pi/(2N)\) and the order-\(n\) phase
has distance at least \(.9h\theta\) from all odd multiples of
\(\pi\). Its derivative bound gives a circular gap at least
\(.9 h\pi/(4nN)>h/(2nN)\). This proves the theorem.

## Replay and remaining scope

Run the [scalar checker](verify_multivariate_private_one_supercritical.py)
with CPython 3.12.3 and python-flint 0.9.0, first without
arguments (160 bits), then with argument 128 (288 bits).
It checks the exceptional rows, scalar margins, Gaussian moments,
coupling and phase budgets. The sector argument, contour
deformation, estimates uniform in the rows and deduction of
interlacing are analytic. The [remaining ranges](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
include smaller orders, profiles approaching \(Y=1\) too rapidly,
the critical and subcritical side, and fully shared profiles.
