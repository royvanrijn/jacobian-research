# Signed balance fixes a small apex of three proper arms

There exist absolute \(\rho_0<1\) and \(p_0>0\) with the following property. Let \(\rho_0<r<1\). Suppose a balanced planar Gaussian noise-stability maximizer \(A\) satisfies \(S'_r(A)\le S'_r(T)\), and its interfaces consist, up to arclength-null sets, of three proper injective rectifiable arms of distinct fixed pair tags, disjoint except at a common initial point \(p\). If \(|p|\le p_0\), then \(p=0\) and \(A\) is the simplex up to its pose and null sets. The constants are existence constants. The theorem is conditional on the specified topology and a small common apex.

Use the notation of the uniform arclength estimate (UAO1). Thus \(h=\sqrt{1-r^2}\), the arms are \(p+u_i(s)\) with physical arclength \(s\), \(D_i(s)=s^2-|u_i(s)|^2\), \(S(s)=\sum_i u_i(s)\), and \(G=\sum_i\int\phi D_i+hE_{\exp}\). Its conclusion gives \(G\le C|p|^2\), and its proof gives the late-return exclusion, the estimates (UAO3), and three directions \(v_i=u_i(1)/|u_i(1)|\) approximated by a labeled regular set of rays \(\tau_i\) to \(O(|p|+\sqrt G)\) in the cyclic order. Write \(J\) for the counterclockwise quarter-turn and \(\phi\) for the one-dimensional Gaussian density.

[Uniform arclength control and late-return exclusion](THREE_CELL_UNIFORM_ARCLENGTH_STRESS_BALANCE.md)

## Balance as a signed integral of crossings

Assume \(G>0\) is sufficiently small, and let \(L^2=(3/2)\log(1/G)\). Write \(t_i(s)=|u_i(s)|\) and \(\ell_i(s)=s-t_i(s)\). Then \(\ell_i\ge0\), with \(\ell_i'=1-t_i'\ge0\) almost everywhere. The proof of the late-return estimate in (UAO2) applies with this \(L\). The radial delay estimate there can also use the interval \([L,L+1/L]\). Because \(D_i(s)\ge L\ell_i(L)\) on that interval and \(\phi(L+1/L)\ge c\phi(L)\), it gives
\[
             \ell_i(L)\le C G/\phi(L)=O(G^{1/4}).
\]
In particular \(L\ell_i(L)=o(1)\). Also \(\ell_i(1)=O(G)\).

Consider centered Gaussian measure in the coordinates about \(p\), and put \(t_0=G^{1/3}\) and \(t_1=.85L\). On every radius \(t\in[t_0,t_1]\), all crossings of arm \(i\) lie in its strip about \(\tau_i\), and have \(s\le L\). Define the signed angular displacement \(\eta_i(s)\) from \(\tau_i\) for these \(s\), taking the unique small representative. Its uniform bound is
\[
 |\eta_i(s)|\le C\big(|p|+G^{1/8}\big).
\]
For \(t\ge1/2\), use \(s\le t+\ell_i(L)\), (UAO3), and \(D_i(s)\le2s\ell_i(L)\). For \(t<1/2\) one has \(s<1\) once \(G\) is small. The bound then follows from \(s\le t+O(G)\), \(|u_i(s)-sv_i|\le C\sqrt{sG}\), and \(t\ge t_0\).

Orient arm \(i\) from \(p\) to infinity, and number regions so that phase \(i\) is between \(\tau_i\) and \(\tau_{i+1}\) in the centered reference. At a generic radius \(t\), the net shift of the \(i\)-th angular boundary is the signed sum
\[
          \sum_{\{s:t_i(s)=t\}}\operatorname{sgn}t_i'(s)\,\eta_i(s).
                                                               \tag{SA1}
\]
To justify the sign, the oriented arms separate the same left and right regions along their entire length. This follows by applying Jordan separation to the union of an arm and either other arm, with \(p\) and infinity as common endpoints. The choice of left and right agrees with the sectors on the three fixed annular gaps. At a transverse crossing the determinant of the oriented arm tangent and the increasing angular tangent has the sign of \(t_i'(s)\). Thus the angular derivative of the appropriate label indicator in its strip has jumps with that sign, or its negative for the other label. At almost every \(t\) the crossings are finite and transverse in this sense by one-dimensional coarea. Points where \(t_i'\) vanishes or is undefined contribute no exceptional set of positive radial measure. Integration by parts in the angular coordinate now gives (SA1) even when a branch crosses a circle more than once. More explicitly, on the lower ray the contribution to the signed angular mass of phase \(i\) relative to its reference sector is the negative of (SA1), and on the upper ray it is the positive counterpart. The label agrees with the reference outside the strips on this annulus.

Set
\[
                          L_i=\int_0^\infty\phi(s)\,J\tau_i\cdot u_i(s)\,ds.
\]
Let \(\widetilde A_i=A_i-p\) and use ordinary centered Gaussian measure in these coordinates. Then signed coarea gives
\[
 \gamma_2(\widetilde A_i)-\tfrac13
             =\frac{L_{i+1}-L_i}{\sqrt{2\pi}}+
                                        O\big(|p|^{1+1/16}\big).   \tag{SA2}
\]
Here are the uniform error bounds. In the annulus, the signed integral from arm \(i\) is
\(\int_{\{t_0\le t_i(s)\le t_1\}}\phi(t_i(s))t_i(s)t_i'(s)\eta_i(s)\,ds\) divided by \(\sqrt{2\pi}\). Replace \(\phi(t_i(s))\) by \(\phi(s)\); the weight ratio is \(e^{D_i(s)/2}=1+O(D_i(s))\) since \(s\le L\) and \(D_i(s)\le2L\ell_i(L)=o(1)\). With \(|t_i'|\le1\) and bounded \(\eta_i\), this costs \(O(LG)\). Next replace \(t_i'\) by one. The error is bounded by \(C\int_0^L s\phi(s)\ell_i'(s)\,ds=O((1+L)G)\), by integration by parts. The boundary contribution uses \(L\phi(L)\ell_i(L)\le CLG\). The integral over \(s\le1\) uses \(\ell_i(1)=O(G)\), and over \(1\le s\le L\) use \(\ell_i(s)\le D_i(s)/s\).

Since \(t_i\sin\eta_i=J\tau_i\cdot u_i\), the remaining angular replacement costs at most
\[
 C\big(|p|^2+G^{1/4}\big)
       \int_{\{t_0\le t_i\le t_1\}}\phi(s)t_i(s)|\eta_i(s)|\,ds
 \le C\big(|p|^2+G^{1/4}\big)(|p|+\sqrt G).
\]
For the last inequality, compare \(t_i\eta_i\) with \(|u_i-sv_i|+s|v_i-\tau_i|+\ell_i(s)\), and integrate (UAO3) by Cauchy–Schwarz. The omitted inward portion has Gaussian area \(O(t_0^2)\); arclength terms there have \(s\le t_0+O(G)\) and cost the same. The omitted exterior has Gaussian area \(O(e^{-t_1^2/2})\); its arclength terms have \(s\ge t_1\) and \(|u_i(s)|\le s\), giving the same error. Here \(e^{-t_1^2/2}=G^{867/1600}\). All these errors are \(O(|p|^{1+1/16})\) using \(G\le C|p|^2\). The normalization in (SA2) is \(t e^{-t^2/2}\,dt/(2\pi)=t\phi(t)\,dt/\sqrt{2\pi}\).

## Cancellation of the linear common-shift cost

Expanding the translated Gaussian density in \(L^1\) gives
\[
 \gamma_2(\widetilde A_i)-\tfrac13
     =p\cdot\int_{\widetilde A_i} z\,d\gamma_2(z)+O(|p|^2).
\]
The Hessian of the Gaussian density is integrable, so the error is uniform over measurable cells. The arclength comparison and angular gauge give \(d(\widetilde A,T_\tau)\le C(|p|+\sqrt G)=O(|p|)\), using also the \(O(|p|)\) total variation under translation. The first moment in this formula can therefore be replaced by the reference moment at cost \(O(|p|^{1/2})\), by Cauchy–Schwarz. The reference moment of phase \(i\) is \(\sqrt3(\tau_i+\tau_{i+1})/(2\sqrt{2\pi})\). Combining with (SA2) yields
\[
 L_{i+1}-L_i=\frac{\sqrt3}{2}(\tau_i+\tau_{i+1})\cdot p+
                                          O(|p|^{1+1/16}).
\]
Since \(J\tau_{i+1}-J\tau_i=-\sqrt3(\tau_i+\tau_{i+1})\), it follows that \(L_i=-J\tau_i\cdot p/2\) up to a common scalar and these errors. The longitudinal difference \(\int\phi(s)(s-u_i(s)\cdot\tau_i)\,ds\) is \(O(G+|p|^2)\). Indeed twice its integrand before weighting, times \(s\), is \(D_i(s)+|u_i(s)-s\tau_i|^2\); apply (UAO3) separately on \(s<1\) and \(s\ge1\). Using \(\sum_i\tau_i=0\) and \(\sum_i(J\tau_i)(J\tau_i)^{\mathsf T}=3I/2\) therefore gives
\[
                 \int_0^\infty\phi(s)S(s)\,ds
                           =-\frac34p+O(|p|^{1+1/16}).           \tag{SA3}
\]

Let \(w(s)=\int_0^\infty (2J_d(s,t)+J_o(s,t))\,dt\) as in (UAO1). The centered same-ray marginal gives \(h\int2J_d(s,t)\,dt=\phi(s)\Phi(rs/h)/\pi\). For the different rays, their dot product is \(-1/2\), so direct Gaussian integration gives \(h\int J_o(s,t)\,dt\le C e^{-s^2/(2h^2)}\). Hence
\[
 \left|h w(s)-\phi(s)/\pi\right|
         \le C\phi(s)e^{-c s^2/h^2}.
\]
It follows that \(\int h w(s)\,ds=1/(2\pi)+O(h)\). Also
\[
 \int h w(s) S(s)\,ds
       =-\frac{3}{4\pi}p+O\big(|p|^{1+1/16}+|p|h^{3/2}\big).
\]
For the latter estimate, use \(|S(s)|\le C(|p|s+\sqrt{sG})\) for \(s\le1\), by (UAO3) and \(|\sum v_i|=O(|p|+\sqrt G)\). Integrating the two terms against \(e^{-c s^2/h^2}\) gives \(O(|p|h^2+\sqrt G h^{3/2})\). For \(s\ge1\) use \(\int\phi|S|\le C|p|\) from (UAO3), multiplied by \(e^{-c/h^2}\).

In the signed linear comparison of (UAO1), the common shift contributes, after multiplication by \(h\),
\[
 -\frac{3|p|^2}{1+r}\int h w(s)\,ds
                 -\frac{2}{1+r}p\cdot\int h w(s) S(s)\,ds.
\]
The two leading terms cancel by (SA3). The positive unshifted loss and the exponential remainder in that comparison control \(G\). Keeping their signs and using the upper bound from (LO5) yields
\[
                      G\le C\big(h+|p|^{1/16}\big)|p|^2.         \tag{SA4}
\]

## A positive remainder on one receding arm

If \(p\ne0\), one of the directions satisfies \(p\cdot v_i\le -c|p|\): this holds with a uniform constant for three sufficiently near-regular directions. On the compact arclength interval \([1,3]\), (UAO3) gives \(u_i(s)=s v_i+O(\sqrt G)=s v_i+O(|p|)\) uniformly, because monotonicity and the weighted integral bound give \(\sup_{[1,3]}D_i=O(G)\). In particular \(p\cdot u_i(s)\le-c'|p|\) for all these \(s\), for \(|p|\) sufficiently small.

On same-arm pairs \(1\le s\le2,\ s\le t\le s+h/2\), the unshifted logarithmic exponent gain \(\zeta_{ii}\) is nonnegative by the arclength chord inequalities. Adding the translation contributes
\[
             -\frac{p\cdot(u_i(s)+u_i(t))+|p|^2}{1+r}
                                                        \ge c''|p|.
\]
As \(e^\zeta-1-\zeta\ge\zeta^2/2\) for \(\zeta\ge0\), and \(hJ_d(s,t)\ge c/h\) on this same compact strip of \(t\)-width \(h/2\), one has \(G\ge hE_{\exp}\ge c_1|p|^2\) with \(c_1>0\) uniform. This argument also applies if \(G=0\): then the arms already lie on straight rays, whose balanced translated sectors give the same nearly regular directions. Thus \(G=0\) is incompatible with a sufficiently small nonzero \(p\).

For sufficiently small \(h\) and \(|p|\), the lower bound contradicts (SA4). Consequently \(p=0\). The signed linear comparison of (UAO1) then gives \(G=0\). The arms are straight centered rays and balance makes their sectors regular. These conclusions require the stated proper tagged three-arm network and give no unrestricted correlation interval.

The [extra-interface estimate](THREE_CELL_COMPACT_EXTRA_INTERFACE_DELETION.md) extends the same cancellation to locally finite compact graphs disjoint from the three arms, without a location bound.
