# A local obstruction for independently aligned arcs

For every \(4811/5000\le r<1\), balanced radial width profiles
arbitrarily close to \(b=(1/3,1/3,1/3)\) in \(L^\infty\) have strictly
higher independently aligned-arc stability than \(b\). The same
profiles, realized by actual consecutive arcs with fixed cyclic order
and zero mean angular displacement at each radius, have strictly
lower stability than the simplex in the small-amplitude limit.
The exact quadratic loss from the varying arc centers accounts for
the difference.

[Circular pairing and the exact aligned width Hessian](THREE_CELL_EXACT_ALIGNED_HESSIAN.md)
· [Finite-amplitude aligned obstruction](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md)

## A balanced radial direction

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), \(d=1-r^2\),
\(W=d^{-1}e^{-r^2(t+s)/d}\), and \(a=2r\sqrt{ts}/d\).
Fix a unit vector \(v\in\mathbb R^3\) with \(\sum_i v_i=0\).
For a bounded scalar \(h\) of ordinary mean zero, the profiles
\(p(t)=b+\epsilon v h(t)\) are feasible for sufficiently small
\(|\epsilon|\). The coefficient of \(\epsilon^2\) in the aligned
stability excess is
\[
 H_r(h)=\frac12\iint W\big[(e^a+e^{-a/2})h(t)h(s)
                 -(e^a-e^{-a/2})h(t)^2\big]\,d\nu(t)d\nu(s).
 \tag{LO1}
\]
The sum of first derivatives vanishes because \(\sum_i v_i=0\).

Evaluate this form at \(h(t)=t^{-1/2}-\sqrt\pi\).
The direction has ordinary mean zero. The diagonal coefficient
of \(h(t)^2\) in (LO1) is \(O_r(\sqrt t)\) at zero, from the
exact integrated row in the aligned Hessian. Both pairing
integrals are absolutely convergent. For example, after putting
\(t=dx^2\), \(s=dy^2\), the two paired singular factors cancel
the Jacobian \(xy\), and the quadratic Gaussian exponent
is negative definite. The compensated diagonal difference
has integrable singularity at zero and Gaussian tails.
Consequently
\[
 h_M(t)=\min(t^{-1/2},M)-
                  \int\min(t^{-1/2},M)\,d\nu(t)
\]
converges in the form (LO1), by dominated convergence. Each
\(h_M\) is bounded and has exact ordinary mean zero.

## Closed evaluation and its sign

For \(-1<q<1\) put
\[
 Z(q)=\int_0^\infty\int_0^\infty e^{-x^2-y^2+2qxy}\,dx\,dy
     =\frac{\pi/2+\arcsin q}{2\sqrt{1-q^2}},
 \qquad J(q)=2Z'(q).
\]
The integral for \(Z\) follows by polar coordinates in the
positive quadrant and the substitution \(u=\tan\theta\).
Let \(I_{i,j}(q)\) denote the same integral with factor
\(4x^{i+1}y^{j+1}\). Differentiation gives \(I_{0,0}=J\), and
\[
 I_{-1,-1}(q)=4Z(q),\qquad
 I_{-1,0}(q)=\frac{\sqrt\pi}{1-q}.
\]
The second identity follows by integrating the derivative in
\(x\) of the Gaussian exponentiated and using symmetry between
the two coordinates. The difference of the individually
divergent \(I_{-2,0}\) integrals is finite and satisfies
\[
 I_{-2,0}(q)-I_{-2,0}(p)=4\big(qZ(q)-pZ(p)\big).
\]
Indeed its derivative in \(q\) is \(8\int y^2 e^{-x^2-y^2+2qxy}\,dx\,dy\),
which equals \(4(Z(q)+qZ'(q))\) by integrating
\(\partial_y[y e^{-x^2-y^2+2qxy}]\). These differentiations
are dominated on compact subintervals of \((-1,1)\).

Set \(q=r,\ p=-r/2\), and \(u=\sqrt d\). Substituting
\(t=dx^2,\ s=dy^2\) into (LO1) gives
\[
 H_r(h)=2\big[(1-q)Z(q)+(1+p)Z(p)\big]
        -\frac{2\pi u}{1-p}+\pi u^2 J(p).                     \tag{LO2}
\]
In the checker write \(r=\sqrt{1-u^2}\) and
\[
 2(1-r)Z(r)=\frac{u(\pi-\arcsin u)}{1+r}.
\]
This form is regular at \(u=0\). Directed differentiation
bounds the derivative of (LO2) by \(-1.82\) on
\(0\le u\le273/1000\). At \(r=4811/5000\) the checker
gives \(u<273/1000\) and \(H_r(h)>1/2500\).
Thus \(H_r(h)>0\) throughout \([4811/5000,1)\).

For each such \(r\), take \(M\) sufficiently large that
\(H_r(h_M)>0\). Formula (LO1) is a true Taylor coefficient
for \(h_M\), since all angular derivatives through order two
are dominated by constants depending on \(M\) times \(W e^a\),
which is integrable. This yields positive aligned excess
at arbitrarily small nonzero \(\epsilon\).

## The compatibility loss for the same widths

Measure angles in turns. If the three endpoint shifts are
\(s_i(t)\) with cyclic indices, the width shifts are
\(z_i(t)=s_i(t)-s_{i-1}(t)\), and the center shifts are
\(c_i(t)=(s_i(t)+s_{i-1}(t))/2\).
Choose \(\sum_i s_i(t)=0\), which fixes the common pose.
On this centered plane,
\[
 \sum_i(c_i(t)-c_i(s))^2
       =\frac1{12}\sum_i(z_i(t)-z_i(s))^2 .
\]
This follows by expanding the two squares and using
\(\sum_i s_i=0\). Adding a common pose shift adds three times
its squared difference, so the centered choice minimizes
this quadratic cost.

For one arc pair the pairing as a function of its relative
center shift \(\xi\) is even. At widths \(1/3,1/3\), its
second derivative in \(\xi\) at zero is \(2(e^{-a/2}-e^a)\).
This follows by integrating the two derivatives of
\(e^{a\cos(2\pi(\alpha-\beta+\xi))}\) over the two arc
intervals. The mixed derivatives with the widths vanish
at zero shift by evenness. Hence the exact coefficient lost
by imposing consecutive arcs is
\[
 L_r(h)=\frac1{12}\iint W(e^a-e^{-a/2})
                          (h(t)-h(s))^2\,d\nu(t)d\nu(s).
\]
For the singular trial the constant cancels and the same
quadrant integrals give
\[
 L_r(h)=\frac23\big[(1-p)Z(p)-(1-q)Z(q)\big].
\]
The difference from (LO2) reduces to
\[
 \frac{H_r(h)-L_r(h)}{u}=
   \frac{4(\pi-\arcsin u)}{3(1+r)}-\frac{2\pi}{1-p}
   +u\left[\frac{4Z(p)}{3(1+r)}+\pi J(p)\right].
\]
Here \(p\le0\), so comparison of the defining integrands
to their values at zero gives \(Z(p)\le\pi/4\) and \(J(p)\le1\).
Together with \(4811/5000\le r\), \(0<u<273/1000\) and
\(1-p<3/2\), these inequalities bound the last displayed
quantity by a number less than \(-1\), as checked by directed
arithmetic. Convergence of \(L_r(h_M)\) follows from the
same integrable diagonal bound and absolute convergence as
for \(H_r(h_M)\). Thus a single bounded balanced truncation
has positive aligned coefficient and negative consecutive-arc
coefficient for each rate in the stated interval.

The positive variation belongs to the relaxation that centers
each label separately. The consecutive-arcs construction is
an ordinary partition and exhibits the stabilizing quadratic
contribution of angular compatibility for this direction.

## An analytic comparison for all consecutive-arc directions

At the constant-width configuration, the exact consecutive-arc
quadratic form is strictly negative in every nonzero balanced
radial width direction for \(r>1/3\).
For a scalar direction \(h\) in one centered unit label direction,
write the form as
\[
 H_r(h)-L_r(h)=\langle h,Kh\rangle_\nu-\int D h^2\,d\nu
\]
with
\[
 K(t,s)=\tfrac23 W(e^a+\tfrac12 e^{-a/2}),\qquad
 D(t)=\tfrac23\int W(e^a-e^{-a/2})\,d\nu(s).
\]
The three label coordinates add, so the scalar bound also
applies to arbitrary centered label directions that vary with
radius.

Put \(h_0(t)=t^{-1/2}\), \(x=\sqrt t\), and
\[
 A(w)=\operatorname{erfc}(-w)
       +\tfrac12 e^{-3w^2/4}\operatorname{erfc}(w/2).
\]
The two Gaussian integrals, with \(w=rx/\sqrt d\), give
\[
 D(t)=\frac{2\sqrt\pi r}{3\sqrt d}\,x A(w),\qquad
 (Kh_0)(t)=\frac{2\sqrt\pi}{3\sqrt d} A(w)
          =\frac{D(t)}r h_0(t).
\]
For the second integral, substitute \(s=y^2\) and complete
the square. The factor \(1/\sqrt s\) cancels \(y\) from
\(ds\). For the first integral the \(e^{-w^2}\) terms from
the two kernels cancel. The function \(A\) increases
from \(3/2\) to \(2\). Differentiating gives
\[
 A'(w)=\frac{3}{2\sqrt\pi}e^{-w^2}
       -\frac{3w}{4}e^{-3w^2/4}\operatorname{erfc}(w/2)>0,
\]
where the Gaussian tail bound proves the inequality for \(w>0\).

Write \(h(t)=h_0(t)f(x)\). Balance becomes
\(\int_0^\infty f(x)e^{-x^2}\,dx=0\).
The identity for \(Kh_0\) gives
\[
 H_r(h)-L_r(h)
 =\frac{1-r}{r}\int D h^2\,d\nu
  -\frac12\iint K(t,s)h_0(t)h_0(s)
              (f(\sqrt t)-f(\sqrt s))^2\,d\nu(t)d\nu(s).
 \tag{LO3}
\]
It follows by expanding the square in the last integral.
The diagonal satisfies
\[
 \int D h^2\,d\nu\le \frac{8\sqrt\pi r}{3\sqrt d}
                         \int_0^\infty f(x)^2e^{-x^2}\,dx.
\]
After substituting \(t=x^2,\ s=y^2\), the last integral of
(LO3), including its factor \(1/2\), becomes
\[
 \frac4{3d}\iint_{[0,\infty)^2}
       e^{-(x^2+y^2)/d}(e^a+\tfrac12 e^{-a/2})
                      (f(x)-f(y))^2\,dx\,dy .
\]
Here \(a=2rxy/d\ge0\), so
\(e^a+\tfrac12 e^{-a/2}\ge\tfrac34(e^a+e^{-a})\).
The kernel with the latter two terms and prefactor
\(1/(2\sqrt{\pi d})\) is the Dirichlet form of the
one-dimensional even Ornstein–Uhlenbeck semigroup on
\(e^{-x^2}\,dx\) restricted to the positive half-line.
Its mean-zero gap is \(1-r^2\) because the first
nonconstant even Hermite mode has degree two.
Therefore (LO3) implies
\[
 H_r(h)-L_r(h)
 \le -\frac{8\sqrt\pi}{3\sqrt d}(1-r)
        \left[\frac34(1+r)-1\right]
                    \int_0^\infty f(x)^2e^{-x^2}\,dx.         \tag{LO4}
\]
The estimate applies whenever \(\int D h^2\,d\nu\) is finite,
since \(A\ge3/2\) and the symmetric form in (LO3) is then
finite by the identity for \(Kh_0\). A varying common pose
adds a nonnegative difference cost to \(L_r\). In particular
(LO4) supplies an explicit quadratic reserve of order
\(\sqrt{1-r}\) as \(r\) tends to one.

[Directed checker](check_three_cell_local_aligned_obstruction.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_local_aligned_obstruction.py
