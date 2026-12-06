# Signed upper-anchor bounds for joint orbit exchanges

Let \(A\) be an ordinary balanced planar three-cell maximizer at
\(r\in[.90,.91]\). Suppose the centered regular simplex \(T\) is globally
optimal at \(q=129r/125\), as at a hypothetical rightmost simplex contact.
Write \(\epsilon=S_r(A)-S_r(T)\ge0\). This comparison retains the actual
mixed-orbit dilation interaction and a signed gain from balanced
competitors. It does not impose a smallness bound on either pure cyclic
orientation.

## Ordinary competitors sharing the same orbit data

Use root-of-unity label encoding \(u\) and its three physical rotation
characters \(u_0,u_1,u_2\) as in (OE1). Split physical rotation orbits
into all-equal \(E_0\), positive \(E_+\), negative \(E_-\), and two-equal
\(D\). Put \(U_\pm=1_{E_\pm}u_{1,2}\), \(D_j=1_Du_j\),
\(P_+=U_++D_1\) and \(H=u_0+D_2\). Thus the original label code is
\(P_++H+U_-\). Let \(Q_s(v)=\langle v,T_sv\rangle\) with the complex
inner product conjugate in its first slot, and define
\[
 B_s=\tfrac23 Q_s(H),\qquad
 C_s=\tfrac43\operatorname{Re}\langle D_2,T_sU_-\rangle.
\]
The three ordinary chirality merges replace \(U_-\) by
\(\zeta\overline{U_-}\), where \(\zeta^3=1\). Their cyclic projections
\(F_\zeta\) have complex fields \(P_++\zeta\overline{U_-}\) and all three
circular means \(1/3\). Their average angular loss at rate \(s\) is
\[
 \bar J_s=S_s(T)-\frac13\sum_{\zeta^3=1}S_s(F_\zeta)
         =S_s(T)-S_s(A)+B_s+C_s .                              \tag{OC1}
\]
Use rotation-character orthogonality and the cancellation of the
three phase terms. The common constant label contributes \(1/3\).
[Physical rotation characters and chirality merges](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md)

There is an identical balanced residual family \(\mathcal H\) for the
three \(F_\zeta\). On \(D\cup E_0\) choose a measurable permutation of
the three rotation-coded labels on each physical orbit, keep their
orbit mean, and subtract it to form the residual \(J\). Extend \(J=0\)
on the pure orbits. Require \(\int J\,d\gamma_2=0\). This is exactly
the two ordinary quota conditions, since each \(F_\zeta\) has global
mean \(1/3\) in each label. The coded tuple is unchanged on
\(D\cup E_0\) in every merge, and each modified pure orbit has zero
coded residual. Thus each choice \(J\in\mathcal H\) works for every
phase. Let \(J_2\) denote its physical character-two component.
[Exact balanced coded-orbit support](THREE_CELL_BALANCED_ORBIT_ANCHOR.md)

Let \(\mathcal V\) consist of all measurable reverse cyclic
root-of-unity assignments on \(E_-\), continued by zero outside
\(E_-\). Each \(V\in\mathcal V\) cycles through the three labels in
reverse order around a physical orbit. For every \(J\in\mathcal H\)
and \(V\in\mathcal V\), both
\[
                      P_++J+V,\qquad P_++J+\bar V
\]
are ordinary balanced competitors. On \(E_-\) either orientation uses
all three labels on an orbit. Elsewhere the same coded permutation
works for both. In particular these comparisons use the same
assignment for all probes of each competitor.

For \(0<s<1\), let \(\Gamma_s\) be the supremum over this common family
of
\[
 \frac23\big[Q_s(J)-Q_s(H)+Q_s(V)-Q_s(U_-)\big]
 +\frac43\max\left\{
       \operatorname{Re}\langle J_2,T_sV\rangle,\,
       \operatorname{Re}\langle P_+,T_s\bar V\rangle\right\}.
                                                                    \tag{OC2}
\]
The maximum chooses one ordinary competitor. It follows directly
from expanding the two energies that at every optimality anchor \(s\),
\[
                            B_s+\Gamma_s\le\bar J_s.             \tag{OC3}
\]
At the base rate the original \(A\) is in this family, so maximality
gives \(\Gamma_r=C_r\) even if \(\epsilon>0\). In particular \(C_r\ge0\),
since one can try all three constant phases of \(U_-\).

Two simple lower bounds retain useful signed terms without optimizing
over the family. Set
\[
 \begin{split}
 \Phi_s&=\tfrac43\max_{\zeta^3=1}
                  \operatorname{Re}\langle P_+,T_s(\zeta\bar U_-)\rangle,\\
 \widehat C_s&=\tfrac43\max_{\zeta^3=1}
                  \operatorname{Re}\langle D_2,T_s(\zeta U_-)\rangle,\\
 L_s&=\frac{2s}{3}
       \left[\frac{3\sqrt3}{2\pi\sqrt2}\int_{E_0}|x|\,d\gamma_2(x)
                      +\frac{\gamma_2(D)^{3/2}}9\right]^2 .
 \end{split}
\]
Then \(\Gamma_s\ge\max\{\widehat C_s,\Phi_s+[L_s-B_s]_+\}\).
Indeed \(\widehat C_s\) uses \(J=H\) and a constant phase of \(U_-\)
in the unflipped candidate. In the flipped candidate optimize \(J\)
independently of the constant phase. The supremum of
\(\tfrac23Q_s(J)\) is at least \(B_s\) and at least \(L_s\) by the
common first-degree probe in (OBA3). The two-equal coded set is exactly
\(D\); the all-distinct coded set of each merge is exactly \(E_0\).
The OBA3 construction is used on these unscaled physical orbits.
[First-degree reserve on balanced coded permutations](THREE_CELL_BALANCED_ORBIT_ANCHOR.md#oa2-a-closed-first-degree-reserve)

## Signed dilation inequality

Let \(\mathscr D_r\) be the quadratic pair form (DC6) on fields,
with same-label agreement replaced by the corresponding scalar
product. For scalar complex fields let \(\mathscr B_r\) denote its
real polarization. Define the actual signed cross interaction
\[
                       C_{\mathscr D}=\tfrac43\mathscr B_r(U_-,D_2).
\]
The form is real and commutes with the physical rotation. Its pure
constant term vanishes by the centered Gaussian moments in (DC6).
Phase averaging therefore gives
\[
 \mathcal A_b=\frac13\sum_{\zeta^3=1}\mathscr D_r(F_\zeta)
                      +\tfrac23\mathscr D_r(H)+C_{\mathscr D},
\]
where the form on \(F_\zeta\) is taken in label-vector normalization.
[Volume pair form (DC6)](THREE_CELL_DILATION_CONICAL_ENTRY.md#a-volume-probe-for-the-dilation-cap)
· [Phase-averaged dilation decomposition (PA9)](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md#pa5-a-direct-dilation-entry-for-both-orientations-and-positive-mixed-orbit-mass)

Let \(\bar\mu_r\) be the average of the three positive angular deficit
measures for \(F_\zeta\). Cumulative circular rearrangement applies
label by label to their equal-width fractional slices. The fractional Riesz--Sobolev inequality applies on the circle to
the two slice densities in \([0,1]\) and the angular cap indicator.
It compares the pairing to that of centered arcs with the same
integrals. [Christ and Iliopoulou, Theorem 1.5, v2](https://arxiv.org/abs/1808.08368)

The marginal density cap of (PD4) is unchanged by averaging, and
\(\bar\mu_r(1)=B_r+C_r-\epsilon\) by (OC1). The transport identity
(UA2) gives \(\bar J_q\) as the same exponential integral of
\(\bar\mu_r\). Write \(c_d=2+.90+1/.90\), \(\alpha=-680\), and
\(\eta=660\). The spectral bound in (UA4) says
\(\tfrac23\mathscr D_r(H)\le c_d(\alpha B_r+\eta B_q)\).
Apply (OC3) in place of \(B_q\), and write
\(\alpha B_r=\alpha\bar\mu_r(1)-\alpha(C_r-\epsilon)\).
This leaves exactly the polynomial and exponential bracket of
(UA4) against the average measure, with the same cap \(5170\) and
the same two tails. Consequently
\[
 \boxed{\mathcal A_b\ \le\
   5170 B_r+(5170+680c_d)(C_r-\epsilon)
            +C_{\mathscr D}-660c_d\,\Gamma_q+\mathcal E ,}
                                                                    \tag{OC4}
\]
where \(\mathcal E<3.736658\cdot10^{-10}\). This also holds with the
two orientations exchanged. It uses only one upper anchor.
[Joint angular and spectral comparison (UA2–UA4)](THREE_CELL_UPPER_ANCHOR_DILATION.md#one-constraint-for-the-two-dilation-terms)

For a nonsimplex rightmost contact, \(\epsilon=0\) and the right side
of (OC4) must exceed \(1.5\cdot10^{-7}\) in both orientations. For
example, \(\Gamma_q\ge 2B_r+3C_r+[C_{\mathscr D}]_+/(660c_d)\)
forces entry into the simplex basin. Here the coefficients \(2,3\)
round the relative coefficients of \(B_r,C_r\) upward. Large mixed
mass alone does not determine the sign of the retained cross or
the gain from the ordinary competitors.
[Chart-free dilation basin](THREE_CELL_TWO_OBSERVATION_WINNER_BASIN.md#a-finite-trace-at-the-larger-dilation-cap)

## Explicit mixed-mass corollary

Write \(\beta=\tfrac23 Q_r(u_0)\), and let \(\delta=\gamma_2(D)\).
At a rightmost contact,
\[
                            \beta+\delta\le1.39\cdot10^{-11}      \tag{OC5}
\]
forces the simplex, with no bound on \(Q_r(U_\pm)\) and no assumed
chart. The result also applies to the actual base maximizer under the
single stated upper anchor.

Indeed \(B_r\le\beta+2r\delta/9\) by mean zero of character two
and \(\|D_2\|_2^2=\delta/3\). The mixed fields give
\(C_r\le 4\delta/(3\sqrt3)\).
For the signed dilation cross use the PA10 conditional polynomial
bound \(24+12|y|^2+(3/2)|y|^4\) for the absolute pair polynomial.
The exact support of \(D_2\) bounds
\[
 C_{\mathscr D}
 \le\frac{4\delta}{3\sqrt3}
       \big[6\log^2(1/\delta)+36\log(1/\delta)+60\big]
\]
with value zero at \(\delta=0\). This follows by the radial bathtub
bound, placing the mass \(\delta\) in the Gaussian upper tail of
\(|y|^2/2\). The expression increases in \(\delta\), by differentiation.
In (OC4) drop the favorable anchor gain and \(-\epsilon\) term.
The remaining coefficient of \(\delta\) outside the logarithmic
term is greater than \(5170\), so under a fixed cap on \(\beta+\delta\)
this upper bound is largest at \(\beta=0\) and \(\delta\) equal to
the cap. The directed value at (OC5) is less than
\(1.498066\cdot10^{-7}\), strictly inside the chart-free basin.
[Absolute pair-polynomial bound (PA10)](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md#pa5-a-direct-dilation-entry-for-both-orientations-and-positive-mixed-orbit-mass)

The sign condition in (OC4) allows tests at larger mixed mass
without using this last absolute bound. A general estimate on
\(B_r,C_r,C_{\mathscr D},\Gamma_q\) for all actual candidates is still
needed to cover the middle interval.

## Replay

~~~sh
.venv/bin/python -Bu research/plurality-stability/check_three_cell_joint_orbit_upper_anchor.py
~~~

The replay checks the 88 low-displacement and 46 high-displacement
cells, the integer spectral majorant, their two directed tails and
the scalar (OC5) cap. It reuses the UA4 primitives unchanged.
[Directed verifier](check_three_cell_joint_orbit_upper_anchor.py)
