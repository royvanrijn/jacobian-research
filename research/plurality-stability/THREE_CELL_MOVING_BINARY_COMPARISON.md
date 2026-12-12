# Moving the binary comparisons with the common junction

Let \(A\) be any balanced ordinary planar three-cell partition,
\(T\) a regular centered tripod with cyclic labels, and \(T^p(x)=T(x-p)\).
Write \(N(A)=1-S_r(A)\), \(D=N(A)-N(T)\) and \(h=\sqrt{1-r^2}\).
Here \(N\) also denotes binary disagreement when its argument is a set.
All comparisons in this note are at the **original** correlation \(r\).

Moving a junction can produce two artificial closing segments in
[fixed binary comparisons](THREE_CELL_BINARY_RETURN_SPLIT.md#why-a-fixed-fraction-of-the-binary-deficits-cannot-be-reserved).
Move the three comparison lines together instead. The mass swept out by
each *ray* is generally different from the mass swept out by its line.
Matching the first quantity makes the difference of the two binary
threshold costs pay for the motion of the tripod. The proof works
at every \(0<r<1\) and for any \(p\).

Here is a consequence for \(.899\le r<1\) and \(|p|\le1/2\).
Use the orientation condition (SW1) below. Measure a label change from
\(T^p\) in tangent and normal coordinates \((s,u)\) about \(p\)
on the ray separating the **two labels of that change**. Suppose all
changes are in
\[
        |x-p|\le h \qquad\text{or}\qquad s\ge0,\quad |u|\le s/2 .
\]
Then \(D>0\) unless \(A=T\) up to null sets, provided
\[
  \int_{\{A\ne T^p,\ s<15h\}}
       |u|e^{-s^2/(3h^2)}\,dx
               \le \frac{h^2 |p|^2}{500}.
\]
The integral uses planar area. For example, in the three forward
cones it suffices to have \(|u|\le |p|s/(60\sqrt h)\) up to
\(s=15h\). Beyond that length the full cones are available.
There is no bound on the number, lengths or slopes of interfaces.

For \(|p|\le.1\), (SW11)–(SW15) remove the restriction on the
two labels from \(s=15h\) onwards in each of the three cones.
All spectator changes there are allowed and the comparison keeps
a positive fraction of their own binary disagreement. It also
allows spectator changes back to \(8h\) as specified in (SW15).

The more general (SW10) keeps arbitrary changes **everywhere**.
It leaves just a signed interaction involving a change in the core
or outside the allowed outgoing cones. No contact slope or
maximizer hypothesis enters the comparison.

## Match the signed mass swept by each ray

Write \(\tau_i\) for the outgoing unit tangent between \(i,i+1\)
and \(n_i\) for the unit normal toward \(i+1\), indices modulo three.
Put \(\lambda_i=n_i\cdot p,\ a_i=\tau_i\cdot p\). For tag \(i\) the
coordinates are \(s=\tau_i\cdot(x-p),\,u=n_i\cdot(x-p)\).
Let \(b_i(x)\) be \(+1\) on transfers \(i\to i+1\) from \(T^p\)
to \(A\), \(-1\) on reverse transfers and zero otherwise. At most
one tag is active at a point. Use a frame satisfying
\[
 \int b_i\,d\gamma_2
   =v_i:=\int_0^1\lambda_i\phi(t\lambda_i)\Phi(-ta_i)\,dt
                    \qquad(i=0,1,2).                              \tag{SW1}
\]
Such a rotation exists for every fixed \(p\) and labeling of the
reference. If \(\pi_i(t)=\gamma_2(T_i^{tp})\), then
\[
 \pi_i'(t)=\lambda_i\phi(t\lambda_i)\Phi(-ta_i)
          -\lambda_{i-1}\phi(t\lambda_{i-1})\Phi(-ta_{i-1}).
\]
Indeed the normal speed on each ray is constant and integration
along the moving half-line gives the stated factor. This also follows
by integrating the derivative of the translated Gaussian density
over the fixed sector. By balance,
\(\int(b_i-b_{i-1})=\pi_i(1)-1/3=v_i-v_{i-1}\).
It suffices to make the sums match. Both sums depend continuously
on rotation and have rotational mean zero. For the transfers the
reference label is uniform at every \(x\ne p\), and for each swept
mass reversing the sign of \(\lambda_i\) at fixed \(a_i\) reverses
the integrand. This proves existence. When applying an additional
geometric condition one needs it in the same frame.

Let \(G_i=\{n_i\cdot x>\lambda_i\}\), \(1_{B_i}=1_{G_i}+b_i\).
This is an ordinary set since \(b_i\) can be positive only outside
\(G_i\) and negative only inside. Let \(d_i\) satisfy
\(\gamma_2(B_i)=\Phi(-d_i)\). By (SW1), \(d_i\) lies between
0 and \(\lambda_i\), and, for \(L=|\lambda_i|>0\),
\[
    \int_{|d_i|}^L\phi(v)\,dv
       =\int_0^L\phi(v)\Phi(-a_i v/L)\,dv.
\]
Write \(C(q)=N(\{x_1>q\})\), an even function, and put
\[
 \begin{split}
 J_i&=N(B_i)-C(d_i)\ge0,\\
 Q&=N(T^p)-N(T)+\sum_i[C(d_i)-C(\lambda_i)] .
 \end{split}
\]
Nonnegativity of \(J_i\) follows from the [Gaussian two-set
inequality, Mossel–Neeman, Theorem 1.1](https://arxiv.org/pdf/1210.4126)
applied with the same set twice, using the actual binary mass.

We claim
\[
 Q\ge0,\quad Q>0\ \text{if }p\ne0,\qquad
 Q\ge .027\,h |p|^2\quad\text{if } |p|\le1/2 .                    \tag{SW2}
\]
Set \(k=(1-r)/h=h/(1+r)\) and \(g(v)=2\Phi(kv)-1\).
Differentiating a threshold at both observations gives
\(C'(v)=-2\phi(v)g(v)\). On ray \(i\) at time \(t\), the absolute
posterior contrast of labels \(i,i+1\) for \(T^{tp}\) is at most
\(g(t|\lambda_i|)\). In fact the normal coordinate relative to the
moving line has conditional mean \(-(1-r)t\lambda_i\) and variance
\(h^2\). The binary sign is set to zero on the spectator sector.
At any fixed tangential coordinate this deletes a symmetric interval
about zero. The Gaussian density difference between reflected
points has constant sign on the positive half-line, proving the bound.

Differentiating disagreement on the three rays now gives
\[
 N(T)-N(T^p)
   \le 2\sum_{i:L>0}\int_0^L\phi(v)g(v)\Phi(-a_i v/L)\,dv ,
            \qquad L=|\lambda_i|\ \text{in summand }i.
\]
For this differentiation one can translate both variables in the
joint Gaussian integral and integrate the derivatives on each
sector. Each observation gives the boundary contrast times the
normal speed. There is no vertex term. Since \(g\) is strictly
increasing, each integral is strictly smaller than the integral
with \(\Phi(-a_i v/L)\) replaced by \(1_{v>|d_i|}\), with the
same \(\phi\)-mass. This proves the first two claims.

For \(L\le1/2,\ |a_i|\le1/2\), the fraction lies in \([.3,.7]\),
\(\phi(v)>.35\), and \(g'(v)>.35h\). Subtract \(g(|d_i|)\)
before comparing. Each difference, including the factor two,
is at least
\[
  2(.3)(.35)^2 h \int_0^L |v-|d_i||\,dv
     \ge .018 h L^2.
\]
Use \(\sum_i\lambda_i^2=3|p|^2/2\).

## The signed interaction that is left

Let \(c_i\) denote the spectator \(i+2\), and put
\(H_i=(2\,1_{G_i}-1)1_{T^p_{c_i}}\). For a vector of functions
\(b\) define
\[
 \mathcal M(b)=2\sum_i\langle b_i,T_rH_i\rangle+
                   \sum_{i\ne j}\langle b_i,T_r b_j\rangle .
\]
Inner products use \(\gamma_2\). There is an exact identity
\[
                    D= Q+\sum_i J_i+\mathcal M(b).                \tag{SW3}
\]
Indeed the label difference is
\(\sum_i(e_{i+1}-e_i)b_i\). The vector inner products are \(2\)
on the diagonal and \(-1\) otherwise. The binary change in
disagreement is
\(-2\langle b_i,T_r(2\,1_{G_i}-1)\rangle-2\langle b_i,T_rb_i\rangle\).
The reference label contrast is \(2\,1_{G_i}-1-H_i\). Substitution
proves (SW3) with the ordered off-diagonal sum shown. In particular
the cost of changing which tag is active has been retained.

## The opposite sector anchors the conditional centroid

We first prove a two-dimensional estimate. Use orthonormal coordinates
\((u,s)\) with law \(Y\sim N(m,I)\), \(|m|\le1/2\). Suppose a set
\(B\) agrees with \(G=\{u>0\}\) on \(s<-|u|/\sqrt3\).
Let \(q=\Pr(Y\in B)\), \(b=\mathbb E[(Y-m)1_B(Y)]\) and
\(I(q)=\phi(\Phi^{-1}(q))\). Then
\[
 I(q)^2-|b|^2
       \ge 4\cdot10^{-7}\,\mathbb E[|u|1_{B\triangle G}(Y)] .
                                                                    \tag{SW4}
\]
The two halves of the specified sector each have standard Gaussian
mass \(1/6\). Under translation each has mass at least
\(\exp(-1/8-\sqrt2/2)/6\), by Jensen on the density ratio and
\(\mathbb E[|Y|^2\mid\text{sector half}]=2\) at zero mean.
Thus \(I(q)>.05\), using concavity and the chord from 0 to \(1/2\)
and its reflection.

Take a halfspace \(H=\{\delta u+\xi s>\theta\}\) of the same
mass with unit normal along \(b\), choosing any unit normal if
\(b=0\). The exact one-dimensional threshold regret is
\[
 L=I(q)-|b|=\mathbb E[|\delta u+\xi s-\theta|1_{B\triangle H}].
\]
Write \(W=\mathbb E[|u|1_{B\triangle G}]\le1.5\).
On \(-2<s<-1/2,\ |u|<.8\) the density exceeds .004 and
\(B=G\). At fixed \(s\) put \(a=\theta-\xi s\). On the side
with \(\operatorname{sgn}u=\operatorname{sgn}a\) the unweighted
regret integrated in \(u\) is at least
\(\int_0^{.8}(|a|-v)_+\,dv\).
If \(|\theta|>3\), then \(|a|>1\) throughout the rectangle.
If \(\delta\le-1/2\), the integrand on the selected side is at
least \(v/2\), also for \(a=0\) with either side selected.
Each case gives \(W\le120000L\).

For \(|\theta|\le3\), the last positive-part integral is at
least \(.14a^2\) for \(|a|\le5\). The Gram of \((1,-s)\) on
the indicated interval has diagonal \(1.5,2.625\) and
off-diagonal \(1.875\), so its least eigenvalue exceeds .1.
Consequently \(L\ge .000056(\theta^2+\xi^2)\).
This suffices when \(|\delta|\le1/2\).
For \(\delta>1/2\), at a mismatch with \(G\) the regret
against \(H\) is \((\delta|u|-\operatorname{sgn}(u)a)_+\).
Thus \(\delta W/2\) is at most \(L\) plus the expected
positive part of \(\operatorname{sgn}(u)a-\delta|u|/2\).
At fixed \(s\) the latter is at most \(\phi(0)a^2/\delta\),
by integrating the triangle on one side of zero. Since
\(\mathbb E a^2\le2(\theta^2+\xi^2)\), this yields
\(W\le4L+6.4(\theta^2+\xi^2)\le120000L\).
Multiplying by \(I(q)+|b|\) proves (SW4).

Use the single-observation formula in
[the Borell reveal comparison](THREE_CELL_BORELL_REVEAL_INTERPOLATION.md#the-single-observation-formula-and-a-strict-reversal)
for a **single** indicator of arbitrary mass. The calculation
there is termwise, with initial threshold equal to its mass.
This is the conditional centroid method of
[Eldan](https://arxiv.org/abs/1307.2781).
At scale \(d=\sqrt{1-t}\), let \(U\sim N(0,tI_2)\),
and compute \(q,b\) for \((B_i-U)/d\) under the standard law.
Put \(v=(r-t)/(1-t)\). For binary disagreement the formula is
\[
 J_i=2(1-r)\int_0^r
 \frac{\mathbb E_U\!\left[
   e^{v\Phi^{-1}(q)^2/(1+v)}(I(q)^2-|b|^2)\right]}
 {(1-t)^2\sqrt{1-v^2}}\,dt .                                     \tag{SW5}
\]
There is a factor two because the binary disagreement at fixed
mass is twice the single-set agreement loss. For use below take
\(.899\le r<1,\ |p|\le1/2\). Then
\[
 J_i\ge\frac{4\cdot10^{-11}}{h}W_i,\qquad
 W_i=\int_{\mathbb R^2}|u|\,|b_i(x)|
                    e^{-|x-p|^2/(6h^2)}\,dx .                    \tag{SW6}
\]
Indeed \(B_i=G_i\) throughout the spectator sector, regardless
of the other transfers. Keep \(1.8h\le d\le 2h\), a subinterval
of \([\sqrt{1-r},1]\). In the \(d\) integral the weight
including the Jacobian is at least \(2h/d^2\), since
\(1-v^2\le2(1-r)/d^2\) and the exponential is at least one.
On \(|U-p|\le d/2\) the density of \(U\) exceeds .02 by
\(t\ge1-4h^2\) and \(|U|\le.5+h\). Apply (SW4) in coordinates
centered at \(p\) and scaled by \(d\). At each \(x\) the integral
of the conditional Gaussian density over these centers, including
the density of \(U\), is at least
\[
 .02\,\frac{e^{-1/8}}{8}\,e^{-|x-p|^2/(2d^2)}
             \ge .002\,e^{-|x-p|^2/(6h^2)} .
\]
This follows by pairing opposite displacements of the center
from \(p\) and using \(\cosh\ge1\). The normal distance contributes
\(|u|/d\). Now use
\(\int_{1.8h}^{2h}d^{-3}\,dd\ge .025/h^2\).
This gives (SW6) uniformly over all shapes of the three sets.

## Paying for the entire exterior of the three cones

The following estimates still use \(.899\le r<1,\ |p|\le1/2\).
In each tag keep an arbitrary measurable portion \(f_i\) of
the corresponding signed transfers \(b_i\) in
\[
  \{|x-p|\le h\}\ \cup\ \{s\ge0,\ |u|\le s/2\}.
\]
It need not have zero signed mass. Define
\[
 V_i(f)=\int |u|\,|f_i(x)|e^{-s^2/(3h^2)}\,dx,\qquad
 V(f)=\sum_i V_i(f),\qquad W=\sum_i W_i.
\]
We have
\[
              |\mathcal M(f)|\le .012h|p|^2+6V(f)/h.           \tag{SW7}
\]
For \(i\ne j\), if both points belong to their respective
forward cones, the cosine of the angle between \(x-p,y-p\)
is at most \(\cos(2\pi/3-2\arctan(1/2))<.4\).
The Gaussian joint density with respect to \(dx\,dy\) is
\[
 \frac{\exp[-r|x-y|^2/(2h^2)-(|x|^2+|y|^2)/(2(1+r))]}
      {4\pi^2h^2}.
\]
On these pairs it is at most
\(3e^{-(s^2+s'^2)/(4h^2)}/(4\pi^2h^2)\), where \(s'\) is the
second tangent coordinate. This also covers \(|x-p|\le h\)
by \(|x-y|^2\ge .6|y-p|^2-1.5|x-p|^2\) and \(e^1<3\).
The case \(|y-p|\le h\) follows by symmetry.

On each tangent fiber the square of the total changed length
is at most four times its \(|u|\) moment, by filling from zero
on each side. Cauchy–Schwarz in \(s\) gives
\[
 \int |f_i|e^{-s^2/(4h^2)}dx\le2(6\pi)^{1/4}\sqrt{hV_i(f)},\qquad
 \int |f_i|e^{-s^2/(3h^2)}dx\le2(3\pi)^{1/4}\sqrt{hV_i(f)}.
\]
Using \(\sum_{i\ne j}\sqrt{V_i V_j}\le2V\) bounds the
off-diagonal sum in absolute value by \(2.7V/h\).

For the linear term in \(\mathcal M(f)\), the spectator
requires a negative tangent coordinate. At fixed negative
tangent coordinate the spectator occupies a symmetric interval
in the normal coordinate. Integrating the signed normal density
on it gives
\[
 |T_rH_i(x)|\le
 \frac{2\phi(0)}h\big(|u|+(1-r)|\lambda_i|\big)
       \Phi(-rs/h+k a_i).
\]
On the retained set the last factor is at most
\(1.5e^{-s^2/(3h^2)}\). For \(-h\le s\le0\) use the bound one.
For \(s\ge0\), use \(k|a_i|<.12\) and
\(\Phi(-v)\le e^{-(v_+)^2/2}\), then maximize the resulting
quadratic in \(s/h\). Including the bound \(1/(2\pi)\) on
the planar density, the absolute value of the linear term is at most
\[
 .4 V/h+
 .8(3\pi)^{1/4}\sqrt{3/2}\,\frac{h^{3/2}}{1+r}
                \sqrt{h|p|^2}\sqrt{V/h}
 \ \le\ .4 V/h+.012 h|p|^2+1.875 V/h .
\]
The product coefficient is below .3. This proves (SW7).

Let \(V_{<}(f)\) restrict \(V(f)\) to \(s<15h\). On the
remaining part \(s^2+u^2\le5s^2/4\). Hence
\[
 6(V(f)-V_{<}(f))\le 6e^{-225/8}W < 10^{-11}W.                 \tag{SW8}
\]
Combining (SW2)–(SW3) with (SW6)–(SW8) proves the following
comparison for **every** balanced \(A\) in the frame (SW1).
Use the exact signed remainder
\[
 \begin{split}
 \mathcal L(f)&=\mathcal M(b)-\mathcal M(f)\\
 &=\sum_i\left\langle b_i-f_i,\
       T_r\left(2H_i+\sum_{j\ne i}(b_j+f_j)\right)\right\rangle .
                                                                    \tag{SW9}
 \end{split}
\]
Then
\[
 \boxed{\quad D\ge .015 h |p|^2+\tfrac12\sum_i J_i
      +10^{-11} W/h-6V_{<}(f)/h+\mathcal L(f).\quad}              \tag{SW10}
\]
The first claim follows by taking \(f=b\).
For its slope version the three full strips give
\(V_{<}\le3(3^{3/2}\sqrt\pi/4)h^2|p|^2/60^2<h^2|p|^2/500\)
when \(p\ne0\), with zero cost at \(p=0\).
If \(D\le0\) under the stated integral bound, (SW10) forces
\(p=0\) and \(W=0\), which implies no changes up to null sets.

## Test of the moving junction

In the [shifted graph of (BR6)](THREE_CELL_BINARY_RETURN_SPLIT.md#why-a-fixed-fraction-of-the-binary-deficits-cannot-be-reserved)
take \(p=(\epsilon,0)\), with \(k_0=1/\sqrt3\) the reference
graph slope in those coordinates. Reflection cancels the sum
of the signed transfers and also the sum of the swept masses,
so (SW1) holds. The horizontal arm has no transfers in this
frame. At height \(|y|=v\) every change has horizontal distance
from the translated incident ray at most
\[
 |F(v)-k_0 v-\epsilon|\le C\epsilon v ,
\]
where \(C\ge1\) is independent of \(h,\epsilon\), by the bounded
derivatives of the two bumps and \(a(\epsilon)=O(\epsilon)\).
Projection on that ray gives \(s\ge v/2\) and
\(|u|\le2C\epsilon s\) for small enough \(\epsilon\).
Thus the slope test applies for \(\epsilon\le1/(4C)\) sufficiently
small and \(h\le(120C)^{-2}\). In this frame the full comparison
can retain half of **each** binary deficit on the very family
that invalidates a fixed positive fraction in the original frame.

## Recoloring a whole spectator set at once

Here is a version allowing **all three labels** in each of the
three outer cones. Keep \(.899\le r<1\), now with \(|p|\le.1\),
and use (SW1) for the original partition. Write \(s_i,u_i\)
for the coordinates of a point in frame \(i\). Define the disjoint sets
\[
 K_i=\{s_i\ge8h,\ |u_i|\le s_i/2\},\qquad
 C_i=K_i\cap A_{c_i},\qquad m_i=\gamma_2(C_i),\quad m=\sum_i m_i .
\]
On \(C_i\) the reference label is always incident to the ray.
Flip one fair coin for the **whole** of \(C_i\) to choose one of
\(i,i+1\), independently for the three rays. This defines eight
ordinary assignments \(\widehat A\). Keep \(A\) unchanged elsewhere.
Expectations with hats below average over these choices. We do
not impose balance on any of them.

Outside \(\bigcup_i C_i\) let \(f\) consist of all changes in
the disk or in their incident cones as in (SW7). Let \(E\)
be the support of the other changes outside \(\bigcup_i C_i\).
In particular \(E\cap\bigcup_i K_i=\varnothing\).
Let \(\widehat b\) be the transfers for \(\widehat A\), and
\(\widehat f\) consist of \(f\) plus the transfers of \(\widehat A\)
on \(\bigcup_i C_i\). Then \(\widehat b-\widehat f=b1_E\).
For a standard Gaussian pair \(X,Y\) with correlation \(r\) put
\[
 P_i=\Pr(X\in C_i,Y\notin C_i)=N(C_i)/2,\qquad
 Z_i=\Pr(X\in C_i,Y\in E\cap A_{c_i}).
\]

### Agreement gain and the distant interaction

We first show
\[
 N(A)-\mathbb E N(\widehat A)
       \ge (1-10^{-6})\sum_i P_i-3\sum_i Z_i .                 \tag{SW11}
\]
Two points in the same \(C_i\) stay together. Points in
different \(C_i\)'s used to disagree. Against a point outside
all three sets the expected agreement gain for \(X\in C_i\)
is \(1/2\) unless the other label is \(c_i\), in which case
it is \(-1\). Counting both orders gives the baseline
\(\sum_i P_i\) minus the ordered cross terms between distinct
sets and three times the outgoing probabilities to unchanged
spectators.

If \(Y\) is in another \(C_j\), then \(s_i(Y)\le0\), since
\(-1/2+\sqrt3/4<0\). An unchanged spectator outside \(E\)
also satisfies \(s_i(Y)\le h\). Indeed it is in the reference
spectator sector, the disk, or another forward cone. For fixed
\(x\in C_i\), the conditional mean of \(s_i(Y)/h\) is
\[
             r s_i(x)/h-k a_i\ \ge\ 8(.899)-.025>7.16.
\]
Translate all \(y\) with \(s_i(y)\le h\) by \(6h\tau_i\).
Their images still lie outside \(C_i\). The conditional Gaussian
density increases by a factor at least
\(\exp(6(7.16-1)-18)>10^8\). Thus the entire probability
of \(X\in C_i,\ s_i(Y)\le h\) is at most \(10^{-8}P_i\).
This gives (SW11) even if the spectator material has arbitrarily
many components. An absolute Gaussian tail times \(m_i\)
would lose uniformity as \(h\) tends to zero.

### Paying for the unbalanced binary masses

Use hats for \(B_i,d_i,J_i,Q,W\) formed with \(\widehat b\)
at the **original** \(T^p\). Define
\(\Delta_i=\int(\widehat b_i-b_i)\,d\gamma_2\). We claim
\[
 \mathbb E\widehat Q\ge Q-.454h m,\qquad
                     \sum_i P_i\ge .51h m.                      \tag{SW12}
\]
The translated mass of any sector of centered mass \(a\)
is at most \(a+\sqrt{a(1-a)(e^{|p|^2}-1)}\), by applying
Cauchy–Schwarz to the centered indicator and density ratio.
Hence each half of a forward cone has mass at most .101 and
each whole cone at most .184. Use \(a=\arctan(1/2)/(2\pi)\)
and twice that value.

For a fixed tag, a positive change of its signed integral can
come only from adding a positive transfer on one half of its
own cone, or removing a negative transfer on one half of one
other cone. Indeed the removed negative transfer has source
\(i+1\) and target \(i\), fixing the spectator and hence the
cone. The negative changes obey the reverse bound. Therefore
\[
       |\Delta_i|\le.202,\qquad
       \mathbb E\sum_i|\Delta_i|\le 3m/2.
\]
For the latter, each point removes one transfer and introduces
a new one with probability \(1/2\).

Let \(F(z)=C(\Phi^{-1}(z))\), the binary halfspace disagreement
as a function of its mass. With \(d=\Phi^{-1}(1-z)\),
\[
 F'(z)=2g(d),\qquad F''(z)=-4k\phi(kd)/\phi(d).
\]
In (SW1) the unswept fraction of the interval from 0 to
\(|\lambda_i|\) in Gaussian mass is at most \(\Phi(.1)\).
Since \(\phi\) is decreasing there,
\(|d_i|\le\Phi(.1)|\lambda_i|\le.054\).
Thus \(|F'(\gamma_2 B_i)|\le .046h\).
Up to displacement .202 from that mass, \(|d|\le.60\) and
\(|F''|\le2.54h\). Taylor's inequality gives total expected
loss at most \((.046+1.27\cdot.202)(3/2)hm<.454hm\) for \(m>0\).

Finally \(2P_i\ge F(m_i)\) by the same binary inequality
as in (SW3). Concavity and \(F(0)=0\) reduce the second part of
(SW12) to \(m_i=.184\). For \(q=\Phi^{-1}(1-.184)<1\),
\[
 F(.184)=\frac{1}{\pi}\int_0^{\arccos r}
             e^{-q^2/(1+\cos t)}\,dt
       \ge \frac{h}{\pi} e^{-1/1.899}.
\]
The identity follows by differentiating the bivariate Gaussian
probability in the correlation. The density derivative is its
mixed spatial derivative, so the two integrations leave the
density at \((q,q)\). At correlation one the disagreement is zero.
This proves (SW12).

### Shortening the collar and keeping arbitrary exceptions

Changes introduced on \(C_i\) also satisfy
\[
          6[V_<(\widehat f)-V_<(f)]/h\le .003\sum_i P_i .         \tag{SW13}
\]
For \(x\in C_i\) and \(8\le t=s_i(x)/h<15\) the left integrand
with respect to area is at most \(3t e^{-t^2/3}\). The density
of \(X\) is at least \(\exp(-(.49t+.1)^2/2)/(2\pi)\), since
\(\sqrt{5/4}\,h<.49\). The conditional probability of
\(s_i(Y)<8h\) is at least \(\Phi(8-t-.025)\), hence at least
\(\phi(t-8+.525)/2\) by integrating over half a unit.
The ratio of the two area integrands is bounded by
\[
  180\pi\sqrt{2\pi}\exp\left(
       -t^2/3+(.49t+.1)^2/2+(t-8+.525)^2/2\right)<.003 .
\]
The exponent is convex, so checking 8 and 15 suffices.

Define \(\widehat{\mathcal L}\) by (SW9) using
\(\widehat b,\widehat f\). The algebra of (SW3) applies to
each recoloring with its **own** threshold costs. The centroid
bound and (SW7)–(SW9) also apply without balance. Use these
bounds before replacing \(\mathbb E\widehat Q\) by the lower
bound in (SW12). Equations (SW2) and (SW11)–(SW13) give
\[
 \begin{split}
 D\ \ge\ &.015h |p|^2
  +\mathbb E\left[\tfrac12\sum_i\widehat J_i
                +10^{-11}\widehat W/h\right]
  +.10\sum_i P_i -6 V_<(f)/h\\
 &+\mathbb E\widehat{\mathcal L}-3\sum_i Z_i .                  \tag{SW14}
 \end{split}
\]
Indeed \(1-10^{-6}-.003-.454/.51>.10\).
The signed term on the last line is an integral against
\(b1_E\). Each \(Z_i\) also requires an endpoint in \(E\).
Consequently that line is bounded below by
\(-7\gamma_2(E)\), since the score in (SW9) has absolute
value at most four and the \(C_i\) are disjoint.

Thus there is no restriction on the choice of labels or
locations of changes in the three cones from \(15h\) onwards,
apart from global balance and the common frame (SW1). The
following test suffices for strict comparison unless
\(A=T\) almost everywhere:
\[
      7\gamma_2(E)+6V_<(f)/h
             \ \le\ .014h|p|^2+.05\sum_i P_i .                 \tag{SW15}
\]
For if \(D\le0\), then \(p=0\) and all \(P_i=0\), so there
is no spectator material by (SW12). Now \(\widehat W=0\)
gives \(A=T\). In (SW15) the quantity \(V_<(f)\) still
counts the **original incident** changes at \(8h\le s_i<15h\).
It makes no charge for spectators there. For instance, if all
changes are in the three cones from \(15h\) onwards then
\(E=\varnothing\) and \(V_<(f)=0\), regardless of label.
The same conclusion of strict comparison holds if additional
incident changes and disk changes satisfy the original inner
bound \(V_<(f)\le h^2|p|^2/500\) and \(E=\varnothing\).
In contrast with the [exterior tube comparison](THREE_CELL_EXTERIOR_TUBES.md),
the starting distance here scales with the noise length and
the opening is explicit. Balance and the choice of frame matter
for this version.

## The outstanding interaction

In particular take \(f_i=b_i1_{\{s\ge15h,\ |u|\le s/2\}}\).
There is now no \(V_<\) term. A nonsimplex
[worst witness](THREE_CELL_WORST_RATIO_EXCLUSION.md) must satisfy,
for every \(|p|\le1/2\) and every frame satisfying (SW1),
\[
 -\mathcal L(f)\ge .015h|p|^2+\tfrac12\sum_i J_i+10^{-11}W/h>0 .
\]
The test function in (SW9) is evaluated only against changes
in the core or off the three outgoing cones. The scores there
still depend on the entire assignment. Showing that this negative
interaction cannot occur in every such frame at an actual worst
witness would settle the remaining problem. No automatic
confinement or core estimate of that strength is assumed here.
For \(|p|\le.1\) one can instead use (SW14) to keep all
spectators in the outer cones at positive net cost. It remains
to control the inner integral and the last line of (SW14) in
the same frame. The result gives no new unrestricted correlation
interval.

The [scalar checker](check_three_cell_moving_binary_comparison.py)
uses Arb for the constants. Its optional integration test compares
the swept masses, threshold costs and the direct three-cell value
in (SW3) on shifted balanced wedges. It supplies numerical checks
only. The shape derivative, centroid estimate and comparison are
analytic.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_moving_binary_comparison.py --pilot
```
