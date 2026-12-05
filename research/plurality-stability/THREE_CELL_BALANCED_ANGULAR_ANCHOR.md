# Exact balance in angular-matched correlation tests

Let \(f=1_A\) be an ordinary balanced planar three-cell partition and
\(T\) the centered regular simplex. Let \(G\) act on label fields by
rotating space through \(2\pi/3\) and permuting the labels in the
matching cycle. Write \(P=(I+G+G^2)/3\), \(F=Pf\), \(H=f-F\), and
\(b=\|T_{\sqrt r}H\|_2\). Fix \(r,s\in(0,1)\), and assume the simplex
is optimal at \(s\). The correlation \(s\) may be a certified lower
anchor or an upper anchor at a rightmost contact.

The finite comparison below preserves the cyclic component of an
angular-matched competitor and its balance exactly. The assignment
can choose a different cyclic mixture at each radius. The retained
noncyclic score energy controls an exponential moment of the angular
loss. For \(s<r\) this gives an upper bound on the fourth radial
moment used by the dilation test (DC6).
[Angular-matched identity](THREE_CELL_ANGULAR_MATCH_CONTACT_EXIT.md) ·
[Cyclic dilation estimate](THREE_CELL_CYCLIC_DILATION_ENTRY.md)

## A balanced competitor with a fixed cyclic component

Use the angular-matched scale, mass density, and pair normalizer
\[
 q=\lambda^2=\frac{r(1-s^2)}{s(1-r^2)},\qquad
 d\nu_q(t)=q e^{-qt}\,dt,\qquad
 C=\frac{rq}{s},\qquad
 k=\frac{1-r/s}{2(1-r^2)} .
\]
Here \(t=|x|^2/2\) refers to the source point before dilation by
\(\lambda\), so its radial law after applying \(x\mapsto x/\lambda\)
to a standard Gaussian is \(\nu_q\). For any label field \(L\) write
\(D_\lambda L(x)=L(x/\lambda)\).

Let \(\zeta_j(t)\) be the circular mean of \(G^jH\) on the radius
\(\sqrt{2t}\). These are the three cyclic permutations of
\(\zeta_0(t)=p(t)-(1,1,1)/3\), with \(p(t)\) the circular widths of
\(A\). Let \(u(t)=(u_0(t),u_1(t),u_2(t))\in\Delta_3\) be measurable,
and impose the two centered-label constraints
\[
 \int\sum_{j=0}^2 u_j(t)\zeta_j(t)\,d\nu_q(t)=0 .
                                                               \tag{BA1}
\]
The competitor \(D_\lambda\sum_j u_j G^jf\) is simplex-valued and
balanced. Its cyclic component is \(D_\lambda F\), because the
weights are radial. Its noncyclic smoothed component is
\[
 Z_s(u)=T_{\sqrt s}D_\lambda\sum_j u_j G^jH .
\]
Orthogonality and simplex optimality at \(s\) give
\[
             S_s(T)-S_s(D_\lambda F)\ \ge\ \|Z_s(u)\|_2^2 .
                                                               \tag{BA2}
\]
Simplex optimality for ordinary balanced partitions gives the
same upper bound for balanced fractional fields. In fact simple
fractional approximations on finer Gaussian panels can be purified
inside each panel while preserving every mass, and Mehler smoothing
is compact in Gaussian \(L^2\). Equivalently one can use a maximizing
extreme point of the balanced simplex-valued ball.

## The exact priced support

For a fixed label-vector probe \(Q\in L^2(\gamma_2)\), define
\(a_j(t)\) as the circular mean of
\[
 (G^jH)(x)\cdot (T_{\sqrt s}Q)(\lambda x)
                 \quad\text{on } |x|=\sqrt{2t}.
\]
The conditional Gaussian integral against \(\nu_q\) is finite by
Cauchy–Schwarz. In particular
\(\langle Z_s(u),Q\rangle=\int\sum_j u_j a_j\,d\nu_q\).
The exact support in direction \(Q\) is
\[
 M_s(Q)=\max_{u\ {\rm satisfying}\ (BA1)}\langle Z_s(u),Q\rangle
       =\inf_{\xi\in\mathbf1^\perp}
         \int\max_j(a_j(t)-\xi\cdot\zeta_j(t))\,d\nu_q(t).        \tag{BA3}
\]
For the proof, weak-* compactness of the simplex-valued weights
gives a compact convex image in the two quota coordinates and
the single score coordinate. The unconstrained quota image contains
the disk of radius \(A_0/2\) about zero, for
\(A_0=\int|\zeta_0(t)|\,d\nu_q(t)\). In every unit direction the
support of the three cyclic permutations is at least
\(|\zeta_0(t)|/2\), and choosing the maximizing phase measurably and
integrating proves the disk inclusion. When \(A_0>0\), the concave
upper boundary of the score image therefore has a supergradient at
the zero quota. Its two components give the prices in (BA3).
When \(A_0=0\) the quotas are automatic. The uniform mixture gives
\(Z_s=0\) and hence \(M_s(Q)\ge0\). By the same disk inclusion, a
minimizer can be selected with \(|\xi|\le 4B_0/A_0\) when \(A_0>0\),
where \(B_0=\int\max_j|a_j(t)|\,d\nu_q(t)\): the dual value is at
least \(|\xi|A_0/2-B_0\), and at zero it is at most \(B_0\).

There is an inexpensive primal bound using the ordinary quota error
\(m=\int\zeta_0\,d\nu_q\) of the scaled input. If \(A_0>0\), set
\(\eta=2|m|/(A_0+2|m|)\). The disk inclusion supplies a phase mixture
with quota \(-(1-\eta)m/\eta\) for \(m\ne0\). Combine it with
\(u=(1,0,0)\) at weights \(\eta,1-\eta\). This proves
\[
 M_s(Q)\ \ge\
 \left[(1-\eta)\int a_0(t)\,d\nu_q(t)-\eta B_0\right]_+ .         \tag{BA4}
\]
Use \(\eta=0\) when \(m=0\). A sharper lower bound can use any
explicit feasible weights from (BA1) or a globally certified
minimum in (BA3). Evaluating a single price gives an upper bound
on the support. A lower bound for use in (BA2) is needed here.

By duality of the Hilbert norm and (BA2), for every unit probe,
the cyclic loss at the anchor is at least \(M_s(Q)^2\).
In particular all corrections in (BA1) operate on the orthogonal
residual, preserving the cyclic stability exactly.

## The fourth radial moment at a lower anchor

Under the \(r\)-correlated Gaussian law, put \(W=|X|^2+|Y|^2\), and
let \(g\) be the conditional angular agreement deficit of \(F\)
relative to \(T\). The equal circular widths of \(F\) give
\(0\le g\le1\). If \(S_r(A)=S_r(T)\), orthogonality also gives
\(\mathbb E_r g=b^2\). Angular matching and (BA2) now give
\[
           C\,\mathbb E_r[e^{kW}g]\ \ge\ M_s(Q)^2
           \qquad(\|Q\|_2=1).                                  \tag{BA5}
\]
Suppose \(s<r\), so \(\kappa=-k>0\). When \(b>0\), set
\(L=M_s(Q)^2/(Cb^2)\). For any \(\eta'\ge0\) and \(\tau\in\mathbb R\),
\[
 \frac{\mathbb E_r[W^2g]}{b^2}
   \ \le\ \tau-\eta' L
          +\frac{\mathbb E_r[(W^2+\eta'e^{-\kappa W}-\tau)_+]}{b^2}.
                                                               \tag{BA6}
\]
This follows by integrating the pointwise bound on a function
multiplied by \(g\in[0,1]\). The same proof allows adding \(cW\) to
the positive part and subtracting the corresponding lower bound
on \(c\,\mathbb E_r[Wg]/b^2\) supplied by (AM1), for \(c\ge0\).

For \(s>r\), the scalar constraints (BA5) alone cannot improve the
fourth-moment upper bound. At fixed mass \(b^2\), a function
\(g=1_{\{W\ge t_b\}}\), where \(\mathbb P_r(W\ge t_b)=b^2\),
simultaneously maximizes the fourth moment, the first radial
moment and every positive exponential moment \(\mathbb E_r[e^{kW}g]\).
It satisfies every such lower bound that is feasible in the scalar
relaxation with \(0\le g\le1\). The lower anchor uses a decreasing
exponential and removes this particular obstruction.

For a numerical scale, take \(r=9/10\), \(s=22/25\), \(b^2=10^{-6}\)
and suppose a unit probe gives \(M_s(Q)\ge 3b/4\). Then (BA6) gives
\(\mathbb E_r[W^2g]/b^2<1952\). The unconstrained scalar supremum
exceeds \(3200\). The calculation uses
\(W=2(1+r)E_1+2(1-r)E_2\) for independent mean-one exponentials.
For the positive part in (BA6), select \(\eta',\tau\) so its
untruncated argument vanishes at \(.0008\) and \(54.8\).
Strict convexity of that argument makes the two exterior
intervals the exact integration domain. Elementary exponential
antiderivatives certify the constants. The probe hypothesis is a
condition on the same assignment whose angular loss is bounded.

## A probe transported exactly from the actual winner

Suppose now that \(A\) is an actual maximizer at \(r\), with centered
winner prices \(\beta\), and \(s<r\). Set \(h=T_{\sqrt r}H\) and denote
by \(\widetilde a_j(t)\) the circular mean of
\(G^jH\cdot(T_rH-\beta)\). The pointwise adjusted winner inequality
of \(f\), tested against \(G^jf\) at each radius, gives
\[
  \widetilde a_0(t)=\max_j \widetilde a_j(t)\ge0,\qquad
  \max_j|\widetilde a_j(t)|\le 2\widetilde a_0(t),\qquad
  \int\widetilde a_0(t)e^{-t}\,dt=b^2 .                           \tag{BA7}
\]
Indeed \(G^jf-f=G^jH-H\) is orthogonal on each circle to the cyclic
score \(T_rF\). Also \(\sum_j G^jH=0\) and the original residual is
balanced. These facts give the displayed zero sum and integral.

The tested score transports exactly under the angular-matched
dilation. Define
\[
 z=\frac{r-s}{(1+r)(1-s)},\qquad
 v=1-2z=\frac{(1-r)(1+s)}{(1+r)(1-s)},\qquad
 \ell=\frac{1+s}{1+r},\qquad
 Q(y)=\sqrt v\,e^{z|y|^2/2}\big(h(\sqrt v\,y)-\beta\big).
\]
The Gaussian density change gives \(\|Q\|_2^2=b^2+|\beta|^2\).
Tilting the conditional \(N(\sqrt{s}\lambda x,(1-s)I)\) by the
exponential in \(Q\) changes its mean and covariance to
\(\sqrt{s}\lambda x/\ell\) and \((1-s)I/\ell\).
Since \(vsq/\ell^2=r\) and \(v(1-s)/\ell=1-r\), convolution with
the smoothing in \(h\) gives \(T_rH(x)\). Including the normalizer
of the tilt gives the exact identity
\[
 (T_{\sqrt s}Q)(\lambda x)\,q e^{-qt}
     =\sqrt C\,e^{-t-2\kappa t}\big(T_rH(x)-\beta\big),
     \qquad t=|x|^2/2 .                                         \tag{BA8}
\]
Here the two-dimensional normalizer uses
\(\sqrt v\,q/\ell=\sqrt C\), and
\(q-1-zsq/\ell=2\kappa\).
The probe may be centered to \(\bar Q=Q-\int Q\,d\gamma_2\):
its pairing with any balanced \(Z_s(u)\) is unchanged.

Use the exactly balancing mixture underlying (BA4), now in the
transported score (BA8). By (BA7) its pairing with \(\bar Q\) is
at least \(\sqrt C(1-3\eta)\int e^{-2\kappa t}\widetilde a_0(t)e^{-t}dt\).
The zero residual is also feasible. Thus (BA5), at a simplex contact,
has the following explicit lower bound when \(b>0\):
\[
 \frac{\mathbb E_r[e^{-\kappa W}g]}{b^2}
 \ \ge\ \frac{b^2}{\|\bar Q\|_2^2}(1-3\eta)_+^2
                      \exp(-4\kappa V_0),\qquad
 V_0=\frac1{b^2}\int t\,\widetilde a_0(t)e^{-t}dt .                \tag{BA9}
\]
If \(\bar Q=0\), use the trivial zero bound. The exponential estimate
is Jensen's inequality for the probability density in (BA7). One
can retain the entire tilted integral for a stronger bound.

There is also a signed connection to the correlation slope already
used at right contacts. In the notation of (AM1), namely
\(U_g=\mathbb E_r[Wg]/b^2\), \(U_h=\int |x|^2|h|^2d\gamma_2/b^2\),
\(N_h=r\partial_rS_r(H)/b^2\), and
\(d_{{\rm flux},i}=\int(2-|x|^2)f_i\,d\gamma_2\), one has
\[
 \begin{split}
 2V_0&=\frac{1+r^2}{2r}U_h
        -\frac{(1-r)^2}{r}(1+N_h)
        +\frac{\beta\cdot d_{\rm flux}}{b^2},\\
 \frac{2r(1-r^2)D'_r}{b^2}
      &=U_g-4V_0-\frac{2r^2\beta\cdot d_{\rm flux}}{b^2}.
 \end{split}                                                    \tag{BA10}
\]
To see the first equality, \(T_{\sqrt r}(|x|^2H)\) equals
\(r|x|^2h+2(1-r)x\cdot\nabla h+(1-r)^2\Delta h/r+2(1-r)h\)
by conditional Gaussian integration by parts. Pairing with \(h\)
and integrating by parts gives
\(\int h\,x\cdot\nabla h=\int(|x|^2-2)|h|^2/2\) and
\(\int h\Delta h=\int h\,x\cdot\nabla h-\int|\nabla h|^2\).
The Hermite ladder gives \(\int|\nabla h|^2=b^2N_h\). The radial
flux of \(F\) vanishes in the centered label plane. This proves
the first equality, and substituting it in (AM1) gives the second.
Equations (BA6), (BA9), and (BA10) can therefore use the same
positive base score measure and its exact shape slope.

For \(r\in[.90,.91]\) and \(s=.88\), one sufficient measured condition is
\[
  V_0\le\tfrac12,\qquad |m|\le A_0/100,\qquad
  \|\bar Q\|_2^2\le 11b^2/10.
\]
Then \(\eta\le1/51\). The directed check in (BA9) gives
\(\mathbb E_r[e^{-\kappa W}g]\ge .66b^2\).
The allowed quota error is relative to the total circular quota
variation \(A_0\). The same lower Laplace bound can be inserted directly
in the conditional chart-free dilation cap.
[Cap from a lower Laplace bound](THREE_CELL_FINITE_LOWER_ANCHOR_DILATION_CAP.md#fourth-moment-certificate-and-explicit-conditional-entry)

## An ordinary input with nonzero quota displacement

For the fixed rates above let \(T^+\) denote \(T\) with label
\(\ell=0,1,2\) centered at angle \(2\pi\ell/3\), and let \(T^-\)
reverse labels \(1,2\). For \(\delta=10^{-8}\), modify the common
boundary of sectors \(0,1\) of \(T^+\) by angle \(\delta\) to expand
label \(0\) for \(t<\log(3/2)\). Shrink it by the same angle for
\(\log(3/2)<t<\log 3\). Use \(T^-\) for
\(\log 3<t<\log 3+\delta\), and \(T^+\) outside. The first two radial
blocks have equal Gaussian masses at unit scale, giving ordinary
balance. At the anchor after dilation their masses differ, and
the positive quota error is
\[
 d_s=\frac{\delta}{2\pi}\big(1-2(2/3)^q+3^{-q}\big)
       > .006\delta .
\]

Take the uniform phase mixture off the reversed band and keep
\(T^-\) on that band. This satisfies (BA1) since the reversed band
has equal circular widths. On it \(PT^-=(1,1,1)/3\).
The degree-one energy gives the following lower bound on
\(\|Z_s(u)\|_2^2\), writing \(a=q\log 3\), \(c=a+q\delta\):
\[
 \frac{s}{3}\left[
     \frac{3\sqrt3}{2\pi}\sqrt{2a}\,(e^{-a}-e^{-c})
               \right]^2>\delta^2/20 .
\]
For this calculation identify the centered label plane with the
complex label coordinate \(\sum_{\ell=0}^2 e^{2\pi i\ell/3}H_\ell\),
whose squared norm is \(3/2\) times the label-vector norm. On the
reversed sector its product with \(x_1+i x_2\) has angular average
\(|x|\,3\sqrt3/(2\pi)\), and the other orientation has zero average.
The sum of squared real first Hermite coefficients is therefore
one third of the squared complex moment. Restrict its radial
integral to the band and bound the radius below by \(\sqrt{2a}\).

For comparison the union-bound repair of the scaled input gives
the lower estimate \(S_s(D_\lambda H)-2d_s\) for the residual
contribution in the anchor inequality. It is negative on this
example: the mismatch of the scaled input from \(T^+\) is
at most \(\delta/(2\pi)+q\delta<2\delta\). Consequently
\(\|D_\lambda H\|_1\le4\sqrt2\delta\) by averaging and subtraction.
The support of this residual is in the disk of squared radius
\(2c\), where the \(s\)-Mehler kernel is bounded by
\(\exp(2sc/(1+s))/(1-s^2)<20\).
Thus \(S_s(D_\lambda H)\le640\delta^2<2d_s\). This sample establishes
genuine retention of the residual under exact balance; it is
an ordinary test input used to compare the two mass corrections.

The remaining step for unconditional entry is to pass from the
shared assignment and winner constraints to a sufficiently strong
lower bound on the balanced support across the surviving DC6
branch, or to exclude that branch by another comparison. The
stated conditional fourth-moment improvement supplies no new
unrestricted correlation band.

    .venv/bin/python -B research/plurality-stability/check_three_cell_balanced_angular_anchor.py

[Directed numerical replay](check_three_cell_balanced_angular_anchor.py)
