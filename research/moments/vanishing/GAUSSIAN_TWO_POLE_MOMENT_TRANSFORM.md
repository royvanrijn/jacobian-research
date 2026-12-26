# Two radial variables and the angular inverse branches

Take a circular Gaussian pair \(W,Z\) and an independent standard
Gaussian \(Y\), so \(E[W^a Z^bY^c]=[a=b]b!E[Y^c]\). Give \(W,Z,Y\)
weights \(0,2,1\).

**Theorem TP.** Suppose the entire highest part of a polynomial \(P\) is
\[
           Z^jY^k C(W),\qquad j\ge1,\quad k=0,1,\qquad
           \operatorname{ord}_0 C<j<\deg C .
\]
Then infinitely many even moments of \(P\) are nonzero over any
characteristic-zero field. The lower weights are arbitrary.
For algebraic coefficients in \(\mathbb C\), more precisely,
\[
  0<\limsup_{n\to\infty}
    \left|\frac{E[P^{2n}]}{(2jn)!\,(1/2)_{kn}}\right|^{1/n}
     <\infty ,                                                   \tag{1}
\]
where the second factor is a rising factorial. The quantifiers
on (1) require a fixed polynomial and a fixed complex embedding.

The angular function \(F(x)=C(x)/x^j\) has poles at zero and infinity.
With no lower terms the normalized moments are constant terms of
\((2^k F^2)^n\). [Pakovich, Theorem 6.1](https://arxiv.org/abs/0910.2105v1)
rules out eventual vanishing in that fixed Laurent problem by taking
the differential \(dx/x\). With lower terms there are extra radial
factorials and the angular integrand changes with the order.

The point of dividing by **two** factorials is to keep the angular
equation \(zF(x)^2=1\) intact under continuation. Primitives in one
radial variable pay for derivatives in the other. We can then take
differences of continuations around the full set of critical values.
The logarithmic derivatives of the inverse branches give the weights
in [the radial contour lemma MR](GAUSSIAN_WEIGHTED_RADIAL_CONTOURS.md#the-weighted-rays).
This removes the restrictions on collisions and local degrees in the
[separating contour method](GAUSSIAN_ANGULAR_CRITICAL_VALUES.md).
Only the highest part is required to have the displayed form.

## The exact transform

Let \(D=2j+k\). Use \(x\) as angular variable, \(w\) for the radial
product and \(v\) for half the square of the real Gaussian variable.
Write
\[
 \begin{aligned}
 P_\epsilon(q)&=q^D P\left(x,\frac{w}{q^2x},
                                      \frac{\epsilon\sqrt{2v}}q\right),\\
 K(q,w,v)&=v^{-1/2}\operatorname{CT}_x
          \frac12\sum_{\epsilon=\pm1}\frac{1}{1-P_\epsilon(q)^2},
       & z&=2^k w^{2j}v^k .
 \end{aligned}                                                    \tag{2}
\]
The constant term initially uses a fixed circle about zero for
small \(w,v,q\). The apparent negative powers of \(q\) disappear
by the weight condition. At \(q=0\) each denominator is
\(1-zF(x)^2\).

In the expansion of \(P_\epsilon^{2n}\), a term surviving sign
averaging has exponents \(2jn-l,kn-m\) of \(w,v\), respectively.
Its \(q\)-exponent is \(2L\), \(L=l+m\). A monomial \(W^a Z^bY^c\)
contributes \(j-b\) to \(l\) and \((k-c)/2\) to \(m\). Thus
\(l\ge0\), since even a lower monomial has \(b\le j\).
One can have \(m<0\). There is a fixed \(A\) such that
\[
       l+|m|\le A L,\qquad -m\le\rho l\ \text{if }m<0,
                  \quad 0\le\rho<1 .                            \tag{3}
\]
Indeed each lower monomial contributes at least \(1/2\) to \(L\)
and a bounded amount to the other indices. The top contributes
zero throughout. One can take \(A\ge1,\ \rho=1-1/A\).

Group the terms of (2) as
\[
 K=\sum_{l,m}q^{2L} K_{lm},\qquad
 K_{lm}=w^{-l}v^{-m-1/2}\phi_{lm}(z).
\]
Here \(\phi_{lm}\) includes \(2^{-m}\). Let \(I_w,I_v\) denote
integration in the indicated coordinate from zero. Negative powers
mean differentiation. As germs we have
\[
 \sum_{l,m} I_w^l I_v^m K_{lm}
  =v^{-1/2}\sum_{n\ge0}
       \frac{E[P^{2n}]}{(2jn)!\,(1/2)_{kn}}\ w^{2jn}v^{kn}.
                                                                    \tag{4}
\]
Indeed the operations multiply each coefficient by
\[
 \frac{(2jn-l)!}{(2jn)!}\,
 \frac{\Gamma(kn-m+1/2)}{\Gamma(kn+1/2)} .
\]
The powers of two in \(K_{lm}\) supply \(2^{kn-m}\). This is
exactly Wick contraction divided by the two factors in (4),
including in the differentiation case. The angular constant term
imposes equality of the two circular exponents.

## Continuation and bounds

Continue in \(z\) along any fixed finite piecewise smooth path
from a small nonzero base point avoiding zero and the nonzero
finite critical values of \(1/F^2\). The contour for (2) can be
transported by moving the finitely many distinct roots of
\(zF^2=1\) inside a fixed compact annulus in the punctured plane.
Along sufficiently short pieces keep a fixed deformed contour.
Compactness gives uniform separation from poles on these pieces,
including for small independent perturbations of each lower
coefficient.

In detail, replace \(F\) in \(1/(1-zF^2)\) by
\(F+\sum t_{abc}d_{abc}x^{a-b}\), where \(d_{abc}\) are the
lower coefficients. After taking the angular constant term,
group the Taylor coefficients in the \(t_{abc}\) by \(l,m\),
retaining integral \(m\) and multiplying by \(2^{-m}\).
This gives \(\phi_{lm}\) by factoring \(w^j(\epsilon\sqrt{2v})^k\)
out of \(P_\epsilon\). There are at most \(2L\) perturbation
factors. Cauchy's bound on the transported contours gives
\(|\phi_{lm}|\le C^{L+1}\) for a fixed \(C\), also on a small
disk at zero using the initial contour.

For \(0\le a\le l,\ 0\le b\le\max(m,0)\), write
\[
 I_w^a I_v^b K_{lm}
       =w^{a-l}v^{b-m-1/2}G_{ab}(z).
\]
The suppressed indices \(l,m\) are fixed in this formula. On a
smaller initial disk, \(|G_{ab}|\le C^{L+1}/(a!b!)\), by termwise
integration. The original \(w\)-powers are nonnegative and the
\(v\)-powers are at least \(-1/2\), so the second denominator
can first be taken as \((1/2)_b\). Its difference from \(b!\)
is absorbed in \(C^{L+1}\). With \(E_z=z\partial_z\),
\[
 (2j E_z+a-l)G_{ab}=G_{a-1,b}\quad(a>0),\qquad
 (k E_z+b-m-1/2)G_{ab}=G_{a,b-1}\quad(b>0).
\]
The second equation is needed only for \(k=1\). These equations
continue the same germs. For instance use the first whenever
\(a>0\), then the second when \(a=0,b>0\). The equations left
over persist by continuation. In the variables \(a!b!G_{ab}\)
the triangular system has row sums in absolute value bounded by
\(C'(L+1)\) along the path, treating \(G_{00}=\phi_{lm}\) as
known. The integral inequality for the maximum norm gives the
same factorial bound with a larger \(C\).

On compact pieces away from \(wv=0\) this gives
\[
 |I_w^a I_v^b K_{lm}|\le
 C^{L+1}
 \begin{cases}
  1/(a!b!) & b\ge0,\\
  h!/a! & b=-h,\quad 0\le h\le -m .
 \end{cases}                                                       \tag{5}
\]
For the last line use Cauchy's derivative estimate in \(v\) on
slightly larger pieces. For \(k=0\) the last line also works
down to \(v=0\) with the extra factor \(|v|^{-m-h-1/2}\),
by direct differentiation of the sole power of \(v\). In
particular, terms with \(h<-m\) then tend to zero.
All constants can be chosen uniformly on compact families of
the paths used below, by the same finite contour charts and
bounded lengths.

For \(a=l,b=m<0\) the factorial ratio is at most \(1/L!\).
For \(m\ge0\) the bound uses \(1/(l!m!)\). Thus (4) converges
normally after continuation, and initially after removal of
\(v^{-1/2}\), including at \(z=0\). This proves the upper
bound in (1). Suppose henceforth the limsup is zero. Then the
right hand side of (4) is entire in \(z\) times \(v^{-1/2}\).

## A loop with a transverse interval

Fix a nonzero finite critical value \(z_*\) of \(1/F^2\). Such
a value exists. The reduced rational function \(xF'/F\) has
one simple pole per distinct nonzero root, at least one, and has
finite nonzero values at zero and infinity. It therefore has a
zero away from the poles and both ends.

Near \(z_*\) choose coordinates \(p,y\) with
\[
       z=z_*(1+p/\sigma)^D,\qquad w+v=\sigma+p+y^2,
                    \quad \sigma\ne0 .                          \tag{6}
\]
For \(k=1\) choose \(\sigma\) by
\(z_*=2(2j\sigma/D)^{2j}(\sigma/D)\). At fixed \(p\),
\(w+z/(2w^{2j})\) has a simple stationary point at
\(w=2j(\sigma+p)/D\) with value \(\sigma+p\). Factoring the
double zero and taking an analytic square root gives \(y\).
The Jacobian of \((w,v)\) in \((p,y)\) is a unit. For \(k=0\)
choose \(\sigma^{2j}=z_*\), put \(w=\sigma+p,\ v=y^2\), and
take \(\sqrt v=y\) on a half interval. In both cases
\[
       v^{-1/2}dw\wedge dv=J(p,y)\,dp\wedge dy
\]
with \(J\) an analytic unit, equal to 2 for \(k=0\). All choices
have algebraic Taylor coefficients for algebraic data.

Let \(q=\tau e^{i\theta}\). Use a positively oriented \(p\)-circle
of radius \(\delta\) starting at \(\delta e^{2i\theta}\) and
the straight \(y\)-interval from \(-a e^{i\theta}\) to
\(a e^{i\theta}\), with \(0<2\delta<a^2\) sufficiently small.
For \(k=0\) use first the half interval from zero. Denote the
product by \(\Sigma\), keeping the two ends of the lifted circle
separate. Reach its start by any of the paths above, using a
local choice of \(\sqrt v\). The functions \(G_{ab}\) depend
only on the path in \(z\). Hence every continuation in \(z\)
is available at the same terminal coordinates. Indeed for \(k=1\)
one can take \(w\) nonzero and put \(v=z/(2w^{2j})\) along the
path, and for \(k=0\) lift the path backwards from the prescribed
\(w\) under \(z=w^{2j}\). Every initial root is available by (4).
A change of sign of the exterior square root is corrected by a
common sign.
For varying \(\theta\) append the corresponding circular arc
to a fixed incoming path.

**Lemma TL.** On each such lift, locally uniformly in \(\theta\),
\[
       \int_\Sigma e^{-(w+v-\sigma)/q^2} K(q,w,v)\,dw\wedge dv
                    =O(e^{-c/\tau^2})\qquad(c>0).                \tag{7}
\]

Integrate (4) with the same exponential. The right integral
vanishes on closing the \(p\)-circle for each fixed \(y\).
For a holomorphic \(f\), integration of \(\partial_v f\)
against the exponential gives \(q^{-2}\) times the integral of
\(f\) plus the boundary integral from Stokes' formula, with
differential \(-f\,dw\) times the exponential. The \(w\)
version uses \(f\,dv\). These identities hold on the product
in (6) even though its sides need not be coordinate lines in
\(w,v\). First remove the \(v\)-operations, then the
\(w\)-primitives. The interior factor is \(q^{2m+2l}\), as
required. For \(k=0\) the boundary at \(y=0\) contributes zero
by (5) for every \(v\)-derivative removal and by \(dv=0\)
on this edge for the \(w\)-operations. Equivalently truncate
at a positive distance from zero and take the limit, using
\(dv=2y\,dy\) on the other edges.

On the other boundaries the exponential has modulus at most
\(e^{-c_0/\tau^2}\), \(c_0=\min(\delta,a^2-\delta)>0\).
Here are summable bounds for the remaining factors. Fixed
exponential factors \(C^{L+1}\) and polynomial counts of indices
are absorbed by enlarging \(C\).

* For \(m\ge0\), removing the \(i\)-th \(v\)-primitive costs at
  most \(C^{L+1}\tau^{2i}/(l!(m-i+1)!)\), \(1\le i\le m\).
  Removing the \(i\)-th \(w\)-primitive costs at most
  \(C^{L+1}\tau^{2(m+i)}/(l-i+1)!\), \(1\le i\le l\).
  Both sums are bounded for small \(\tau\) by geometric and
  exponential series.
* For \(m=-H<0\), after removing \(i\) derivatives the next
  boundary costs at most
  \[
       C^{L+1}\tau^{-2i}(H-i-1)!/l!
            \le C^{L+1}\tau^{-2i}/(L+i)! ,
                         \qquad 0\le i<H .
  \]
  Here \(i\le\rho(L+i)\) by (3). Grouping by \(L+i\) bounds
  the sum by \(C'\exp(C'/\tau^{2\rho})\).
  The \(i\)-th \(w\)-boundary costs at most
  \(C^{L+1}\tau^{2(i-H)}/(l-i+1)!\). For \(i<H\) group by
  \(l-i=L+(H-i)\), using \(H-i\le\rho(l-i)\). For \(i\ge H\)
  sum as in the first case, since \(L=(i-H)+(l-i)\).

The loss is subexponential on the scale \(\tau^{-2}\).
The interior series is (2) by normal convergence on the
lifted circle, with the integrable endpoint already handled
for \(k=0\). This proves TL.

## Which residue combinations are accessible

At a regular base value of \(z\) number the inverse branches
\(x_i(z)\) of \(1/F^2\). For small \(z\) let \(e\) be the
indicator of the sheets near \(x=0\), transported to the base
value. All other sheets start near infinity. Let \(V\) be
the rational span of differences of translates of \(e\) by
monodromy on the punctured target used above.

**Lemma TV.** The vector \((d\log x_i/dz)_i\) lies in
\(V\otimes\mathbb C\). So does each coefficient of its local
Puiseux expansions, in the corresponding sheet numbering.
The same is true after an unramified coordinate change of
the target, and for complex conjugates of coefficient vectors.

Take any integral vector \(b\) perpendicular to \(V\). Then
\(b\cdot e'\) is constant over all translates. Its average is
\((\sum_i b_i)d_0/(d_0+d_\infty)\), where \(d_0,d_\infty\)
are the pole orders of \(F^2\), by transitivity. Indeed the
source sphere with finitely many points removed is connected.
Near \(z=0\) each inverse branch has order \(1/d_0\) or
\(-1/d_\infty\) in \(z\). Thus every continuation of
\(\prod x_i^{b_i}\) has order zero there. At every other
target point, including infinity, all \(x_i\) are units on
a local ramified cover. The product is constant. For example
the elementary symmetric functions of its finite orbit are
single-valued and bounded across every puncture, hence constant
on the sphere. The product then takes only finitely many values.
Logarithmic differentiation proves the assertion, since the
rational orthogonal space has an integral spanning set.
Linear relations persist coefficientwise, and \(V\) is real.

For each sign let \(R_{i,\epsilon}\) denote the residue in \(x\)
of
\[
               \frac{dx}{x(1-P_\epsilon(q)^2)}
\]
at the moving root issuing from \(x_i\) on the lifted circle.
At \(q=0\) these roots are simple along all the regular paths
used to reach and traverse that circle. In (7) we can replace
\(K\) by
\[
        v^{-1/2}\frac12\sum_{\epsilon,i} b_i R_{i,\epsilon},
                         \qquad b\in V\otimes\mathbb C .         \tag{8}
\]
Indeed at the small base value the original contour encloses
the sheets of \(e\). Two transports of this contour to the
same point have winding differences given by the corresponding
difference of indicators. For each fixed path the perturbed
roots in the annulus stay in the same contour classes for
sufficiently small \(q\), by compactness and simple inversion.
Any extra poles near zero or infinity have the same winding
on both transports. They make no contribution to the difference,
even if the perturbation changes a pole order. Apply the residue
theorem and subtract the two bounds (7). Only finitely many
paths are needed for a basis. For varying starting point on the
circle use the continued labeling. For \(k=0\) we can now use
the full \(y\)-interval, since the sum over signs after including
\(J\) is even and this only doubles the integral.

## Pullback at a critical value

Take \(r\ge2\) maximal among local degrees over the chosen \(z_*\).
For each point \(c\) of this degree, the equation
\(1-P_\epsilon(q)^2=0\) near \(x=c,y=p=q=0\) is
\[
             p=T_{c,\epsilon}(q,y,x)
\]
by the implicit function theorem, since the derivative of the
denominator in \(p\) at the center is \(-D/\sigma\).
For \(q=0\) this function is independent of \(y,\epsilon\).
Take an analytic coordinate \(s\) at \(c\) such that
\[
   T_{c,\epsilon}(0,y,x_c(s))=s^r,\qquad
   x_c(s)=c+a_c s+O(s^2),\qquad a_c\ne0 .
\]
This construction uses finite roots of analytic units. All
Taylor coefficients are algebraic for algebraic input.
Label the sheets by \(s=\omega^h p^{1/r}\), with
\(\omega=e^{2\pi i/r}\), starting with positive \(p^{1/r}\)
at positive \(p\). The coefficient of \(p^{1/r-1}\) in
\(d\log x_i/dp\) is \(a_c\omega^h/(rc)\) on these sheets,
zero on all smaller clusters. By TV we can use in (8) the
weights
\[
          \overline{a_c/c}\,\omega^{-h}
\]
on the maximal clusters, zero elsewhere. The same choice works
for both signs, which have the same unperturbed inverse branches.

Write \(f=1-P_\epsilon^2\) and abbreviate \(T_{c,\epsilon}\)
by \(T\). On each lift the pulled-back differential, omitting
the common factor \(1/2\), is
\[
 J(p,y)R_{i,\epsilon}\,dp\wedge dy
   =-\frac{J(T,y)}{f_p(q,T,y,x_c(s))}
            \frac{x_c'(s)}{x_c(s)}\,ds\wedge dy .              \tag{9}
\]
In fact \(f_x+f_pT_x=0\) along the root. The expression on
the right is regular across the moving critical points.
At \(q=y=s=0\) its coefficient is
\(J(0,0)(\sigma/D)a_c/c\), the same nonzero multiple of
\(a_c/c\) for all points and signs.

For fixed \(y\) the endpoints of the lifted \(p\)-circle in
the \(s\)-disk are \(O(q)\) from
\[
       s_h=\delta^{1/r}e^{2i\theta/r}\omega^h,\qquad s_{h+1}.
\]
This follows from simple inversion on the circle at zero
perturbation, uniformly on the small closed transverse interval.
Joining to the exact endpoints costs \(O(e^{-c_1/\tau^2})\)
since \(T=\delta e^{2i\theta}+O(q)\) on the short joining paths
and \(y^2/q^2\) is nonnegative. By (9) the paths can then pass
through zero on the two straight rays. The integral is an
outgoing ray minus its predecessor, with a transverse Gaussian
factor. We give the needed version of MR explicitly.

## Transverse Gaussian integration

**Lemma TG.** Use the adjacent differences of rays of MR for
a nonempty finite list indexed by \(i\), with analytic phases
and amplitudes
\[
    y^2+s^r+q B_i(y,s)+q^2 C_i(q,y,s),\qquad H_i(q,y,s),
                    \quad h_i=H_i(0,0,0)\ne0 .
\]
Assume algebraic Taylor coefficients. Integrate the amplitude
times the exponential of minus the phase divided by \(q^2\)
also over the straight transverse interval in (6). With the
weights \(\overline{h_i}\omega^{-h}\) on adjacent differences
the sum cannot be \(O(e^{-c/\tau^2})\) locally uniformly in
every direction, allowing \(c>0\) to depend on the sector.

Here are details of the extension to a transverse interval.
Extract the spatial phase
\[
       s^r+qB_i(0,s)+q^2
       \left(C_i(q,0,s)-\tfrac14 B_{i,y}(0,s)^2\right).          \tag{10}
\]
After dividing the transverse integral by \(\sqrt\pi q\)
and removing the exponential of (10), the remaining amplitude
is \(H_i(0,0,s)+O(|q|)\) uniformly on a small complex \(s\)-disk.
Indeed on writing \(y=q t\) the limiting transverse exponential
before the square correction is
\(e^{-t^2-t B_{i,y}(0,s)}\). Its integral is
\(\sqrt\pi e^{B_{i,y}(0,s)^2/4}\).
The error in the exponent is bounded by
\(C|q|(|t|^2+|t|)\). The Gaussian absorbs this error, and
integrating the difference gives the stated bound. This also
works with the transverse endpoints fixed at the central angle
of a sufficiently small sector. The \(t\)-line then lies in
the Gaussian decay sectors and the limiting integral is the
same by contour rotation.

For clarity, the following are the amplitude requirements in
[MR](GAUSSIAN_WEIGHTED_RADIAL_CONTOURS.md#removing-the-first-constants).

* On sectors with endpoints fixed the new amplitude is holomorphic
  for \(q\ne0\) and bounded uniformly. Resetting transverse
  endpoints on an overlap costs \(O(e^{-c_2/\tau^2})\) on the
  rays, by the strict quadratic decay at the endpoints. Thus
  the first-constant separation and the chain of disks in MR
  apply unaltered. Under division by \(q\) and by exponentials
  of size \(e^{O(1/\tau)}\) these errors remain exponentially
  small on the original scale.
* For a spatial term below half the order, the translated
  intervals in MR stay inside the complex \(s\)-disk. The
  amplitude is holomorphic there, uniformly bounded, and tends
  to \(h_i\) as \(s,q\to0\). The Gaussian rescaling consequently
  gives the same positive factor \(|h_i|^2\) in MR (3).
  All exponential comparisons use only the analytic phase
  (10), whose coefficients are algebraic. The mean square and
  exponential independence argument therefore still applies.
* At or above half the order, uniform boundedness gives the same
  integrable majorant after \(s=\omega^h q^{2/r}t\) for positive
  \(q\). The limiting weighted sum is again the one in MR,
  with the constant coefficient from (10). The exponential
  or beta-integral noncancellation there applies.

The adjacent differences only multiply the weighted ray sum by
\(\omega-1\). This proves TG without assuming convergence of
a stationary phase expansion in \(q\).

## Conclusion and scope

Apply TG to (9), with \(i=(c,\epsilon)\), phase
\(y^2+T_{c,\epsilon}(q,y,x_c(s))\) and the amplitude in (9).
The weights from TV agree with those of TG up to a common
nonzero scalar. The contradiction to (7) proves (1).

If all sufficiently late even moments vanished over a
characteristic-zero field, impose these polynomial equations
on the finite coefficient list for the given support. Invert
the two extreme coefficients of \(C\). The ideal is proper
and remains proper over \(\overline{\mathbb Q}\) by field
extension from \(\mathbb Q\). The weak Nullstellensatz gives
an algebraic solution with the same two poles, contradicting
(1). This proves TP.

In particular both tests of AC, the nonvanishing conclusion
of AQ and all five rows of AT also follow directly by
specialization of the hypotheses of TP. The separate critical
point calculations in those arguments give additional information
about collisions. TP does not require their eliminations.
A lowest charge zero or positive is outside TP, as is a highest
part involving more than one pair of exponents of \(Z,Y\).
For example the two terms in \(W\) and \(Y^2\) in the frame
of [Long, Theorem 5.1](https://arxiv.org/abs/2607.18186) tie
when the variable called \(W\) there has weight two. That
example has a varying coefficient of the fibre square.

This is an internal argument. Independent review of the
continuation, the two integrations by parts and the weighted
ray comparison is pending.
