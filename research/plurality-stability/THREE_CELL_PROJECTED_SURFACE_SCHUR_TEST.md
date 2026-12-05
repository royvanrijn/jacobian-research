# Localized projected-surface test for a singular posterior direction

Fix \(0<r<1\), let \(A\) be an actual balanced planar three-cell
Gaussian noise-stability maximizer, and put \(U_i=T_r1_{A_i}\).
The localized test below compares the directional derivative of
the posterior vector with the projected arclength of its tagged
interfaces. It applies at an arbitrary observation point, including
a critical point inside a bounded strict-winner component.

Let \(\nu_e\) be Gaussian arclength on tag \(e\), \(N_e\) its unit
normal, and \(d_e\) the corresponding oriented label difference.
For a fixed unit vector \(v\), put \(q_e(y)=v\cdot N_e(y)\).
Use the positive measure \(\mu(dy)=|q_e(y)|d\nu_e(y)\) on the tagged
union and put \(d(y)=\operatorname{sgn}(q_e(y))d_e\) on this measure.
All the notation on subsets refers to the tagged union.
Choose an observation \(x\), a bounded Borel window \(B\) on the
surface, and put \(O=\Sigma\setminus B\). With
\(w(y)=M_r(x,y)\) and \(c=r/(1-r^2)\), define
\[
 \begin{split}
 J&=\int_\Sigma w(y)d(y)\,d\mu(y),&
 J_O&=\int_O w(y)d(y)\,d\mu(y),\\
 t_e&=\int_{B\cap\Sigma_e}w\,d\mu,&
 L_B&=\sum_e t_e,\\
 b_B&=\int_B w(y)\sqrt{e^{c|y-x|^2}-1}\,d\mu(y),&
 R_{BO}&=\iint_{B\times O} w(y)w(z)
             |e^{c(y-x)\cdot(z-x)}-1|\,d\mu(y)d\mu(z).
 \end{split}
\]
The conditional Euclidean density times arclength is exactly
\(M_r(x,y)d\nu_e(y)\). Differentiating the convolution and integrating
by parts gives \(|J|=\|\partial_v U(x)\|/r\).

For cyclic edge orientations the exact rank-one sign optimization is
\[
 \mathcal M(t)=\max_{\epsilon_e=\pm1}\left|\sum_e\epsilon_e t_e d_e\right|^2
   =2\left(\sum_e t_e^2+\sum_{e<f}t_e t_f-2\min_{e<f}t_e t_f\right).
\]
In particular \(\mathcal M(t)\ge(8/9)L_B^2\), with equality when
the three nonnegative masses are equal. The actual maximizer obeys
\[
   \frac{\|\partial_v U(x)\|^2}{r^2}
       \ge |J_O|^2+\mathcal M(t)-2b_B^2-4R_{BO}.                \tag{PS1}
\]
This test retains the signed contribution of the exterior to the
actual posterior derivative. At a critical direction \(J=0\),
its rank-one part subtracts \(|J_O|^2\) from the current kernel
energy, which strengthens the exclusion.

### Proof

The first extra-coordinate form (G1) is nonnegative without a
mass constraint and \(q_e=v\cdot N_e\) is a zero mode by (G2).
Consequently changing signs while preserving the absolute speeds
can only decrease the kernel energy. On \(B\), change the speeds
to \(\epsilon_e|q_e|\) with signs attaining \(\mathcal M(t)\).
Multiplying all changed speeds by a further common sign leaves
the \(B^2\) interaction invariant and can make their mixed
\(B\times O\) interaction nonnegative. Leave all speeds on \(O\)
unchanged. Removing the common \(O^2\) term from the comparison now
gives
\[
 E(B,B)+2E(B,O)\ \ge\ \widetilde E(B,B),
\]
where \(E\) is the original kernel pairing, including the scalar
products of label differences.
[Translation form and its integrability](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#translation-equations-on-an-unconstrained-space-of-speeds)

The Mehler Schur remainder at \(x\) has the exact formula
\[
 M_r(x,x)M_r(y,z)-w(y)w(z)
       =w(y)w(z)(e^{c(y-x)\cdot(z-x)}-1).
\]
It is positive semidefinite by its tensor power expansion.
Cauchy–Schwarz bounds the original \(B^2\) remainder above by
\(2b_B^2\), since each \(d(y)\) has squared norm two.
The original mixed remainder is at most \(2R_{BO}\).
The changed \(B^2\) remainder is nonnegative. The original
rank-one terms in the comparison sum to
\(|J-J_O|^2+2(J-J_O)\cdot J_O=|J|^2-|J_O|^2\), and the
changed rank-one term is \(\mathcal M(t)\). This yields (PS1).

For the rank-one optimization, all sign choices give the same
same-tag terms. Among the choices with one sign different, take
the equal-sign pair of smallest product. A common sign gives
a weakly smaller value. The lower bound on \(\mathcal M(t)\)
also follows because its square root is a convex symmetric
function of \(t\), and averaging the six permutations gives
\((L_B/3,L_B/3,L_B/3)\).
All integrals in the comparison are finite by (G3) and its mixed
kernel bounds. Since \(B\) is bounded, the residual formula
implies absolute integrability of its mixed remainder from
\(M_r(x,x)M_r(y,z)+w(y)w(z)\). The Gaussian conditional row
integrals and the score differentiation can be justified by
the local length bound (SX1) and exhaustion.
[Unoriented label-plane signs](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#a-three-sign-bound-for-reversal-of-projected-normals)
[One-anchor comparison for reflected mismatches](THREE_CELL_REFLECTION_SCHUR_MISMATCH.md#the-bound-from-the-odd-kernel)

## Effective local versions

If \(B\subset\{y:|y-x|\le d\}\) and \(cd^2\le1/4\), put
\[
                C_O(d)=\int_O w(z)(e^{cd|z-x|}-1)\,d\mu(z).
\]
Then \(b_B^2\le(e^{1/4}-1)L_B^2\) and \(R_{BO}\le L_B C_O(d)\).
Since \(8/9-2(e^{1/4}-1)>8/25\), a singular posterior
direction with \(L_B>0\) requires \(C_O(d)>(2/25)L_B\).
With a single tag in the window, \(\mathcal M(t)=2L_B^2\)
and the required ratio is strictly greater than \(7/20\).
In particular, at each bounded strict-winner component the
critical point and direction from the posterior degree test
must pass (PS1).
[Critical directions in bounded components](THREE_CELL_REFLECTION_DIRECTED_TYPES.md#critical-posterior-directions-and-ordered-half-lines)

The same test can retain signed moments in the small window.
For \(m\ge1\) set
\[
 F_m=\int_B w(y)d(y)\otimes(y-x)^{\otimes m}\,d\mu(y).
\]
The original \(B^2\) remainder in units \(M_r(x,x)\) is
\(\sum_{m\ge1}c^m\|F_m\|^2/m!\). The absolute tail after
degree \(k\) is at most
\(2L_B^2\sum_{m>k}(cd^2)^m/m!\) for a window of radius \(d\).
The mixed remainder can retain the same tensors: its degree-\(m\)
term pairs \(F_m\) against
\(\int_O w(z)d(z)\otimes(z-x)^{\otimes m}d\mu(z)\).
Charge the absolute tail by
\[
 2L_B\int_O w(z)\sum_{m>k}\frac{(cd|z-x|)^m}{m!}\,d\mu(z).
\]
In (PS1), \(2b_B^2+4R_{BO}\) can accordingly be replaced by
the actual \(B^2\) remainder plus twice the signed mixed remainder,
or rigorous upper bounds of those quantities.
The signed tensors retain cancellation from nearly symmetric
binary arms. A uniform estimate of the exterior term for an
arbitrary right contact is still needed for chart entry.
