# Linear surface-row calibration for an arbitrary core

Let \(r\in[.90,.91]\) and \(h=\sqrt{1-r^2}\). Consider an actual
balanced planar right-contact maximizer. Assume the three exterior
interfaces outside the centered disk of radius \(a\) form the
ordered tagged chart of (CT3), with \(|\theta_e|\le 3/50\) and
\(|t\theta_e'|\le8/25\). Inside the disk the interfaces are arbitrary.
Use the same constant-angle fill \(B\), exterior angular energy \(E\),
and mismatch \(m=\gamma_2(A\ne B)\le a^2/2\) as in (CT4).
Rotate the regular directions \(u_e\) by the mean exit angle and
write \(\delta_e=\theta_e(a)-\frac13\sum_f\theta_f(a)\). Define
\[
 P=\mathcal H^1(\text{actual core interfaces}),\qquad
 L=a\sum_e\cos\delta_e,\qquad D_A=P-L,\qquad D_B=3a-L .
\]
The two deficits \(D_A,D_B\) are nonnegative by the constant
boundary flux calibration. For \(a/h\le1/100\),
\[
 \left(.04-1.2\,a/h\right)E+\tfrac12D_A
 \ \le\ 175hm^2+33a^3/h^2+1.21D_B+\frac{2a}{h}\sqrt{6aD_B}.
                                                               \tag{LC1}
\]
In particular a common exit angle permits \(a\le1/1500\) on this
band. More generally \(a\le1/2000\) and \(\sum_e\delta_e^2\le
1/25000\) suffice. Both criteria give entry to the strict
\(4\cdot10^{-4}\) basin. The exterior chart remains a hypothesis.
[Truncated-arm slope budget](THREE_CELL_CORE_CYCLE_ENTRY.md#pay-the-core-interaction-using-the-three-exit-traces) ·
[Strict local basin](THREE_CELL_LARGER_WINNER_BASIN.md)

## Linear vector fields with prescribed normal components

Let \(J\) be the quarter-turn and \(n_e=Ju_e\), oriented in the
cyclic label order. For any vectors \(b_e\in\mathbb R^2\) there
are divergence-free linear fields \(V_e\) such that
\(\sum_e V_e=0\), \(V_e(x)\cdot n_e=b_e\cdot x\), and
\[
               |V_e(x)|\le\sqrt{11}\,\max_f|b_f|\,|x|.
                                                               \tag{LC2}
\]
To prove this, take \(V_e(x)=J A_e x\) for symmetric \(A_e\).
Write \(b_e=p_eu_e+q_en_e\). In the \(u_e,n_e\) frame prescribe
\[
 A_e^0=\begin{pmatrix}p_e&q_e\\q_e&0\end{pmatrix},\qquad
 A_e=A_e^0+c_e n_e n_e^{\mathsf T}.
\]
Put \(M=-\sum_e A_e^0\) in physical coordinates. The three
matrices \(n_e n_e^{\mathsf T}\) are a basis of the symmetric
plane matrices because their pairwise Hilbert–Schmidt products
are \(1/4\) and their diagonal products are one. The choice
\(c_e=(4/3)n_e^{\mathsf T}Mn_e-(1/3)\operatorname{tr} M\)
therefore gives \(\sum_e A_e=0\).
The coefficient of \(p_e\) in \(c_e\) is \(1/3\).
For each other \(f\), the two coefficients of \(p_f,q_f\)
have magnitudes \(2/3,2\sqrt3/3\) and combined norm \(4/3\).
Thus \(|c_e|\le3\max |b_f|\), and the Frobenius norm
of \(A_e\) is at most \(\sqrt{11}\max |b_f|\).
The trace of \(J A_e\) vanishes by symmetry, as required.

The zero cyclic sum makes each \(V_e\) the difference of two
divergence-free label fields. Their total flux on the core
interfaces is therefore fixed by the common exterior trace.
Use oriented interface normals \(N_e^A,N_e^B\), including
in the actual core any interfaces on the cut. Applying the
constant fields \(n_e\) first gives
\[
 \sum_e\int_{\Sigma_e(A)} |N_e^A-n_e|^2\,ds=2D_A,\qquad
 \sum_e\int_{\Sigma_e(B)} |N_e^B-n_e|^2\,ds=2D_B ,
\]
where the integrals here are restricted to the core.
The corresponding integrals of \(V_e\) agree between the two
partitions. By Cauchy–Schwarz, (LC2) gives
\[
 \left|\sum_e\left(\int_{\Sigma_e(A)}-\int_{\Sigma_e(B)}\right)
                    b_e\cdot x\,ds\right|
 \le a\sqrt{11}\max |b_e|
                    \left(\sqrt{2PD_A}+\sqrt{6aD_B}\right).
                                                               \tag{LC3}
\]
For a cut with interfaces on the circle, apply the flux identity
at radii decreasing to \(a\) from above. The extra exterior chart
length tends to zero and the closed-core traces and integrals
give the same result.

## The second-order row remainder

Use \(c_h=(2\pi h)^{-1}\), \(H_f\), \(H_0\) and the tag
interaction of (CT4). The exterior interaction row for a core
point of tag \(e\), divided by \(c_h\), is
\(R_e(x)=(4H_e(x)+\sum_{f\ne e}H_f(x))/c_h\).
Take \(b_e=\nabla R_e(0)\) in (LC3). We have
\[
                   |b_e|<.60/h,\qquad
 \sup_{|x|\le a}\|D^2 R_e(x)\|\le5.46/h^2 .
\]
For the gradient, the three straight-tail gradients of
\(H_f/c_h\) at zero equal \(b_*u_f\), with
\(b_*=(r/(2\pi h))e^{-a^2/(2h^2)}\).
The straight-tail weighted sum is \(3b_*u_e\).
For the curved tails, \(|J_f\zeta_f-u_f|\le .05+.12=.17\),
where \(J_f=\sqrt{1+|t\theta'_f|^2}\) and \(\zeta_f\) is
its radial unit vector. The angle loss uses the mean exit
rotation. Thus \(|b_e|\le(3+6(.17))r/(2\pi h)<.60/h\).

For the Hessian, at \(k=a/h\) and \(|x|\le a\), the bound
\(\pi_r(x,y)\le (2\pi h)^{-2}e^{k^2/2-|y|^2/(4h^2)}\)
is valid by completing the square and bounding \(r\le1\).
Differentiate twice in \(x\) and use
\((a+|y|)^2/h^4+1/h^2\) for the normalized Hessian factor.
Integrating on each tail with arclength density at most \(21/20\)
bounds the Hessian of \(H_f/c_h\) by
\[
 \frac{(21/20)e^{k^2/2}}{2\pi h^2}
                   \left[\sqrt\pi(3+k^2)+4k\right]<.91/h^2 .
\]
The stated row bound follows, since its weights sum to six.

A preliminary length bound \(P<4a\) follows directly from
the coarse row bounds in (CT4). Indeed \(R_e(x)\ge1.119\),
while the core–exterior interaction of \(B\) is at most
\(c_h(3.663 a+.012E)\) and its core–core interaction is
at most \(c_h(.015a)\). The slope budget
\((\mathcal L_r(B)-\mathcal L_r(T))/c_h\ge.04E-175hm^2\)
and right-contact inequality give
\(.028E+1.119P\le3.678a+175hm^2\).
Use \(a\le.01\), \(h\le1\), and \(m\le a^2/2\).

Now expand each row through its linear term. The difference
of the constant terms for \(A\) and \(B\) is at least
\[
       (6H_0/c_h)(D_A-D_B)-1.2\,aE/h,
\]
because \(0\le H_f(0)-H_0\le .2 c_h E_f/h\) and every core
arm of \(B\) has length \(a\). The negative linear error is
at most the right hand side of (LC3), with
\(\sqrt{11}\max|b_e|<2/h\). From \(P\le4a\), Young's inequality
bounds the part containing \(D_A\) by
\(.6D_A+(40/3)a^3/h^2\). The part containing \(D_B\)
is at most \(2a\sqrt{6aD_B}/h\). Taylor's error from the two
cores is at most \(2.73(P+3a)a^2/h^2\le19.11a^3/h^2\).

In the core–core interaction, all Gaussian kernels are at
least \((2\pi h)^{-2}e^{-2a^2/h^2}\). For the three tag
lengths \(\ell_e\) of \(A\), their weighted square is
\((3/2)\sum_e\ell_e^2+(1/2)P^2\ge P^2\).
Use \(P\ge3a-D_B\) and the upper bound
\(9a^2/(2\pi h)\) for the core–core term of \(B\) divided
by \(c_h\). The difference is at least
\[
            -\frac{18}{2\pi h^3}a^4
            -\frac{6a}{2\pi h}D_B
       \ \ge\ -.029 a^3/h^2-.01D_B.
\]
Together the losses with factor \(a^3/h^2\) sum to less than
\(33a^3/h^2\). Use \(1.14<6H_0/c_h<1.2\) and add the
slope-budget bound for \(B\) to obtain (LC1).

Finally \(d(A,\operatorname{Orb}T)\le(5/2)m+.31\sqrt E\)
by (CT2). For the common exit, set \(D_B=0\); for the
second assertion use \(D_B\le(a/2)\sum_e\delta_e^2\).
The right sides after substituting \(h>.4\), \(h<1\)
are increasing in \(a\) on the relevant intervals. The
directed scalar replay gives strict distance below
\(4\cdot10^{-4}\) at both indicated radii.

## Chart parts missing from the actual exterior

Keep the same auxiliary chart \(B\). Let \(\ell_{\rm out}\) be
its missing exterior tagged length in \(A\), and \(q_\partial\)
the arclength of the trace mismatch on the core circle. Allow
any other interfaces of \(A\) in the exterior and use the full
mismatch \(m=\gamma_2(A\ne B)\). Assume
\[
 \ell_{\rm out}\le a/100,\quad q_\partial\le a/100,\quad
 175hm^2\le a/100 .
\]
Let \(L_A=\sum_e\int_{\Sigma_e(A)\cap\overline B_a} n_e\cdot
N_e^A\,ds\) be the actual constant flux and set \(D_A=P-L_A\).
Then (LC1) holds with this \(D_A\) and its right side increased
by
\[
                5.13\,\ell_{\rm out}
                      +(1.21+2a/h)q_\partial .                \tag{LC4}
\]
Thus missing trace and tagged lengths cost their actual measured
values. Extra exterior interfaces with matching chart tags need
only enter through the full \(m\).

Indeed the unchanged chart gives the same row formulas. Removing
unmatched exterior interfaces from the lower comparison costs
at most \(5.1\,\ell_{\rm out}\) in outer–outer interaction by
(CT5). The core–exterior row at each core point loses at most
\(4\ell_{\rm out}/(2\pi h)\) after dividing by \(c_h\).
The preliminary length estimate becomes
\[
 .028E+\left(1.119-\frac{4\ell_{\rm out}}{2\pi h}\right)P
                   \le 3.678a+5.1\ell_{\rm out}+175hm^2 .
\]
The three assumptions still imply \(P<4a\), so the total outer
interaction loss is at most \(5.13\,\ell_{\rm out}\).
The mismatched trace loses at most \(q_\partial\) in the
constant flux, since the constant label-field differences are
unit vectors. In the linear flux it loses at most
\(2a q_\partial/h\) by (LC2). The bound on core–core interaction
uses \(P\ge3a-D_B-q_\partial>0\). The extra coefficient of
\(q_\partial\) in the core–core error is at most
\(6a/(2\pi h)<.01\). The constant row charges a further
\(1.2q_\partial\), giving (LC4).

[Directed constants](check_three_cell_linear_core_row_calibration.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_linear_core_row_calibration.py
