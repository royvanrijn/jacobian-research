# Centering the binary transfer measure on the reference rays

Fix \(0<r<1\). Let \(T\) be the centered regular three-cell simplex
in the plane, with rays \(\tau_j\) at angles \(2\pi j/3\), indexed
cyclically. Let \(T_j\) be the reference cell counterclockwise from
ray \(j\). In the wedge of angles at most \(\pi/3\) from ray \(j\),
call a transfer binary if it exchanges the two labels \(j-1,j\).
Every point outside the bisectors and rays has a unique such
nearest reference ray. Other transfers will be called third-label
transfers.

**A balanced stationary winner which agrees with \(T\) off a compact
set and makes only binary transfers in these wedges has strictly
lower stability than \(T\) unless it equals \(T\).** Thus an actual
maximizer with compact simplex exterior has no nontrivial defect
consisting only of these exchanges. All three rays can carry
arbitrary simultaneous transfers, with independent placements
and no reflection symmetry.

The comparison centers each even transfer by putting its signed
normal mean on the reference ray. A positive kernel bound controls
the centered energy. The correction couples the normal means to the
actual score traces on the same rays.

## Tilted measures and the score-trace correction

Use the half wedges and binary profiles of
[(ME1)](THREE_CELL_MIRROR_TRANSFER_ENERGY.md#the-common-assignment-on-the-three-wedges).
On the positive half of wedge \(j\), with coordinates \((z,t)\),
\(0<t<\sqrt3z\), put \(a_j=A_{j-1}(z,t)\) and
\(a_j'=A_j(z,-t)\). Write
\[
 \alpha_j=(a_j+a_j')/2,\qquad \beta_j=(a_j-a_j')/2,\qquad
 d_j=\mathbf e_{j-1}-\mathbf e_j.
\]
At signed normal coordinate \(\epsilon t\), \(\epsilon\in\{1,-1\}\),
the binary transfer vector \(f_B\) is
\(d_j(\epsilon\alpha_j+\beta_j)\).
For fractional assignments the same formulas apply.
In particular \(\alpha_j+|\beta_j|\le1\) and
\(|\beta_j|\le\alpha_j\). Write \(f=1_A-1_T=f_B+P\)
for ordinary assignments, or \(f=A-1_T\) for fractional assignments.

Let \(d=1-r^2,\ \kappa=r/d\) and \(\nu_k=\gamma_{d I_k}\).
For signed label measures of the forms below use
\[
  \mathcal B(\lambda,\lambda')=
      d\iint e^{\kappa x\cdot y}\,d\lambda(x)\cdot d\lambda'(y),
 \qquad\mathcal Q(\lambda)=\mathcal B(\lambda,\lambda).
\]
Expanding the joint Gaussian density gives
\(Q_r(g)=\mathcal Q(g\nu_2)\) for bounded functions \(g\).
The measures on the plane and on the rays have bounded
densities relative to the appropriate \(\nu_k\).
All pair integrals converge absolutely since \(\kappa d=r<1\),
using \(2|x\cdot y|\le |x|^2+|y|^2\).
The positive tensor series for \(e^{\kappa x\cdot y}\)
therefore gives \(\mathcal Q(\lambda)\ge0\).

Define \(m\) by pushing forward
\[
  2 d_j b_j(z)\,d\nu_1(z)\quad(z>0),\qquad
  b_j(z)=\int_0^{\sqrt3 z}\beta_j(z,t)\,d\nu_1(t)
\]
to \(z\tau_j\) and adding the three measures.
Let \(\widetilde f_B=f_B\nu_2-m\).
Completing the square in the noise kernel gives
\[
 \mathcal B(f\nu_2,m)
 =2\sqrt d\sum_j\int_0^\infty b_j(z)\,
        d_j\cdot T_rf(z\tau_j)\,d\gamma_1(z).
 \tag{RC1}
\]
Indeed \(T_rf(z\tau_j)=e^{-r^2z^2/(2d)}
\int e^{\kappa z\tau_j\cdot y} f(y)\,d\nu_2(y)\),
and \(e^{r^2z^2/(2d)}d\nu_1(z)=d^{-1/2}d\gamma_1(z)\).
These are the signed pair scores of the actual candidate, since
the reference pair contrast vanishes on the line. In a spatial
test \(b_j\) is a local even normal moment of the same assignment
that gives those scores.

## The centered binary energy

Let \(L_B=-\langle f_B,T_r1_T\rangle\). There is an explicit
nonnegative linear functional \(\mathcal R\) of \(\alpha\) such that
\[
                   \mathcal Q(\widetilde f_B)\le 2L_B-\mathcal R .
 \tag{RC2}
\]
This reserve is strictly positive whenever a nonzero binary
transfer is made.

The even binary transfer has zero linear regret by reflection of
the full reference pair scores. With an observation \(x\) on the
positive half of wedge \(j\), the reference contrast is the integral
over \(T_j\) of the odd reflected kernel. Thus \(2L_B\) is the
sum of the observation costs \(4\alpha_j(x)\) times these
odd-kernel integrals, including \(d\,d\nu_2(x)d\nu_2(y)\).

For two points on one positive half wedge, put \(C=\kappa tu\),
where \(t,u\) are the two positive depths. Apart from the common
factor \(d e^{\kappa zv}\), with \(z,v\) their tangential coordinates,
the centered quadratic is
\[
  8\left[\sinh C\,\alpha_x\alpha_y+
                    (\cosh C-1)\beta_x\beta_y\right].
\]
The mixed term vanishes by reflection. The constant subtracted
from the even term is precisely the contribution of the virtual
line measure. Since \(\cosh C-1\le\sinh C\),
the bracket is at most \(\sinh C\,(\alpha_x+\alpha_y)/2\);
indeed \(\alpha_x^2+\beta_x^2\le\alpha_x\) at both endpoints.
This pays the same-wedge part of the linear regret after
symmetrizing it.

For an unordered pair of successive wedges \(j,j+1\), write
\(x=z\tau_j+t n_j\), \(y=v\tau_{j+1}+u n_{j+1}\) for the positive
points, with \(n_j\) the counterclockwise normal to \(\tau_j\).
Their two sign choices \(\epsilon,\eta\) give the kernel factors
\[
 w_{\epsilon\eta}=\exp(\epsilon A-\eta B-\epsilon\eta C),\qquad
 A=\kappa\sqrt3\,t v/2,\quad B=\kappa\sqrt3\,z u/2,\quad C=\kappa tu/2.
\]
The omitted common factor is \(d e^{-\kappa zv/2}\).
Here \(A,B\ge C\ge0\), since \(t\le\sqrt3 z\) and \(u\le\sqrt3v\).
Set
\[
 \begin{split}
 I_x&=w_{+-}-w_{--},& J_x&=w_{++}-w_{-+},\\
 I_y&=w_{+-}-w_{++},& J_y&=w_{--}-w_{-+}.
 \end{split}
\]
Then \(0\le J_x\le I_x,\ 0\le J_y\le I_y\), and
\[
 K=I_x-J_x=I_y-J_y
  =4(\cosh A\cosh B\sinh C+\sinh A\sinh B\cosh C).
\]
The coefficient of \(\alpha_x\alpha_y\) in the centered
quadratic is \(K\), using \(d_j\cdot d_{j+1}=-1\).
The mixed coefficient with odd part at \(x\) and even part at \(y\)
drops a term \(4\sinh A\) from \(I_x+J_x\), since the normal at
\(y\) has been collapsed to zero. Its absolute value is at most
\(K\): the resulting magnitude is nonnegative, and \(K\) minus it
equals \(4[\sinh A+e^{-B}\sinh(C-A)]\ge0\).
The other mixed coefficient has the bound with \(A,B\) interchanged.

For the centered even-even coefficient the double subtraction at
both zero normals gives the absolute value
\[
 W=4\left[(\cosh A-1)(\cosh B-1)+
           (\cosh C-1)\cosh A\cosh B+\sinh C\sinh A\sinh B\right].
\]
It is at most \(K\), because replacing
\((\cosh A-1)(\cosh B-1)\) by \(\sinh A\sinh B\)
leaves \(K-W\ge4(1-e^{-C})\cosh(A-B)\).
Accounting for the label sign by these absolute bounds,
the centered cross block, for one ordering, is at most
\[
 K(\alpha_x+|\beta_x|)(\alpha_y+|\beta_y|)
       \le K(\alpha_x+\alpha_y).
\]
The last step uses \(uv\le(u+v)/2\) for \(u,v\in[0,1]\)
and \(\alpha+|\beta|\le2\alpha\).

The two incident reference costs in this block are
\(I_x\alpha_x+I_y\alpha_y\). To see the coefficient count, the
positive half of the source cell \(T_j\) is \(C_j^+\).
Its other half is the negative half wedge of \(j+1\) directly,
or the reflected positive half wedge of \(j-1\).
The block with either neighbor therefore pays two of the
four units in the observation cost \(4\alpha_j\) on that other half.
Multiplying once for each ordering of an unordered pair gives the
exact total reference cost across the three blocks.
Their remaining reserve is at least \(J_x\alpha_x+J_y\alpha_y\)
per ordering. Thus one may take
\[
 \mathcal R=2d\sum_{j=0}^2\int_{C_j^+\times C_{j+1}^+}
      e^{-\kappa zv/2}(J_x\alpha_x+J_y\alpha_y)\,
                          d\nu_2(x)d\nu_2(y).
\]
In the interior of the two half wedges, \(A>C\), \(B>C\)
and \(J_x,J_y>0\). Hence any positive transfer mass gives a
strict reserve, even if the transfer support is unbounded.
This proves (RC2).

## Actual winners and the remaining third-label terms

For binary-only transfers, (RC1)–(RC2) give
\[
 S_r(T)-S_r(A)
 \ge \mathcal R+\mathcal Q(m)-
        4\sqrt d\sum_j\int_0^\infty
                      b_j(z)\,d_j\cdot T_rf(z\tau_j)\,d\gamma_1(z).
 \tag{RC3}
\]
For a compact simplex defect of an adjusted winner, the binary
reference arcs beyond the defect give the corresponding adjusted
score ties. Real analyticity on each full supporting line extends
the tie, and the score of the compact transfer tends to zero
on its forward ray. The pair-price differences vanish, as in
[the compact-discrepancy line argument (CD1)](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#every-label-must-receive-a-bounded-discrepancy).
Thus the last term of (RC3) is zero. Strictness of \(\mathcal R\)
proves the stated exclusion.

For general transfers the right side of (RC3) has the additional
terms
\[
  2L_P-\mathcal Q(P\nu_2)-2\mathcal B(\widetilde f_B,P\nu_2),
  \qquad L_P=-\langle P,T_r1_T\rangle.
 \tag{RC4}
\]
This follows from \(f\nu_2-m=\widetilde f_B+P\nu_2\) and
the polarization of \(\mathcal Q\). It keeps the actual full
scores in (RC1), with the binary and third-label transfers
from the same assignment. In a compact-core comparison apply
(RC3)–(RC4) to \(1_T+\chi f\). The radial cutoff commutes
with the ray reflection before defining \(m\). The score
weight and exterior adjustment are the ones in (ME3).
The unrestricted middle-band cover still requires bounds on
the signed score-trace correction and on the third-label terms.

### A quantitative reserve when the reference score traces vanish

Let \(D_0\) be the total binary transfer mass in \(B_{R_0}\),
and set \(\ell=\min(\sqrt d/3,1/(1+\kappa R_0))\).
The reserve satisfies
\[
 \mathcal R\ge
    \frac{\kappa\ell^3 e^{-7/4-r^2 R_0^2/(2d)}}
         {48\pi d\,\phi(0)}D_0^2 .
 \tag{RC5}
\]
For each positive observation in \(B_{R_0}\) keep the \(J_x\)
part of the next wedge's integral and use the rectangle
\(v\in[\ell,2\ell]\), \(u\in[0,\ell/2]\) there.
Then \(A-C\ge\kappa t\ell/2\),
\(e^{-\kappa zv/2-B}\ge e^{-1-\sqrt3/4}\),
and the source density is at least \(e^{-17/72}/(2\pi d)\).
The rectangle has area \(\ell^2/2\), so its contribution to
\(2d\int J_x e^{-\kappa zv/2}\,d\nu_2(y)\)
is at least \(\kappa t\ell^3 e^{-7/4}/(2\pi)\).
The observation density satisfies
\(d\nu_2/d\gamma_2\ge d^{-1}e^{-r^2R_0^2/(2d)}\) on this core.
The one-sided Gaussian strip bound on each positive half wedge,
followed by Cauchy–Schwarz across the three masses, gives
\(\sum_j\int_{C_j^+\cap B_{R_0}}\alpha_j t\,d\gamma_2
\ge D_0^2/(24\phi(0))\). This proves (RC5).

For a compact simplex defect of an adjusted winner the actual score
traces vanish, even when third-label transfers are present.
Suppose these transfers have total mass \(\delta\) in \(B_S\).
The Mehler kernel bound on \(B_S\times B_S\) gives
\(Q_r(P)\le 2\delta^2 e^{r S^2/(1+r)}/d\).
From (RC2) and the Cauchy–Schwarz inequality for \(\mathcal B\),
their additional cost in (RC4) is at most
\(Q_r(P)+2\sqrt{2L_B\,Q_r(P)}\).
Thus the explicit reserve in (RC5) also absorbs nonzero
third-label leakage when it exceeds this cost.
The bound decays rapidly with the core radius at fixed rate.
The joint kernel terms in (RC4) remain available for sharper
tests using the same continuous assignment.

## Adjusted scores and ordinary balance

Let \(p\) be any price vector and set
\(\lambda_j=p_{j-1}-p_j\). Write \(V_j(z)=d_j\cdot
T_rf(z\tau_j)-\lambda_j\) for the adjusted line contrast.
Subtracting the pressure from the trace term of (RC3) yields the
exact identity
\[
\begin{split}
 2\mathcal B(f\nu_2,m)={}&
 4\sqrt d\sum_j\int_0^\infty b_j(z)V_j(z)\,d\gamma_1(z)
 +2p\cdot\int f_B\,d\gamma_2\\
 &-4\sum_j\lambda_j\int_{C_j^+}\beta_j(x)
              [1-e^{-r^2t^2/(2d)}]\,d\gamma_2(x).
\end{split}                                                     \tag{RC6}
\]
Indeed \(\sqrt d\,d\nu_1(t)=e^{-r^2t^2/(2d)}d\gamma_1(t)\),
and \(\int f_B\,d\gamma_2=2\sum_j d_j\int_{C_j^+}\beta_j\,d\gamma_2\).
For a balanced candidate \(\int f_B\,d\gamma_2=-\int P\,d\gamma_2\).
For a relative radial cutoff use the actual \(\int\chi f_B\,d\gamma_2\)
in (RC6). The remaining pressure correction along each ray has
a normal \(t^2\) moment bound from \(1-e^{-q}\le q\).
This gives a common assignment formulation for the adjusted score
probes, their balance pressure, and the even normal moments after
centering.
