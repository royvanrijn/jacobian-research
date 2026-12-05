# Thin spectator lenses reduce the unsigned surface comparison

Fix \(4/5<r<1\) and put \(h=\sqrt{1-r^2}\). There are
ordinary balanced planar partitions \(A_\delta\) agreeing with the
centered labeled regular simplex \(T\) outside \(B_{4h}\) such that,
for every sufficiently small \(\delta>0\),
\[
 \mathcal L_r(A_\delta)<\mathcal L_r(T),\qquad
 S'_r(A_\delta)<S'_r(T),\qquad S_r(A_\delta)<S_r(T).
                                                               \tag{TL1}
\]
The perturbations tend to \(T\) in Gaussian label distance. The
first inequality holds with a strict finite limiting surface deficit
as the width of the lenses tends to zero. The derivatives in (TL1)
are taken with the partitions held fixed at the selected \(r\).
The surface functional is that of
[(LO5)](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#the-label-plane-surface-interaction).

## Balanced compact construction

Denote the three rays by \(t u_e\), \(t\ge0\), indexed by their pair
tags \(e\). Take a unit normal \(n_e\) at each ray. Put
\(t_0=3h/r\), \(I=[t_0,t_0+h/10]\), and let \(b\) be the
continuous triangular function supported on \(I\) that is zero at
its endpoints and one at its midpoint. At each ray reassign
\[
           t u_e+v n_e,\qquad t\in I,\quad |v|<\delta h b(t),
\]
to its spectator label. For \(\delta<1/10\), the three lenses
are disjoint, lie in \(B_{4h}\), and each meets only the two
reference cells adjacent to its ray. These facts follow from
\(t_0>3h\), \(t_0+h/10<3.85h\), and the \(120^\circ\) angles
between the rays. The partition is equivariant under rotation by
\(120^\circ\) with the corresponding cyclic relabeling, so each
Gaussian mass is exactly \(1/3\). Each lens removes a segment of
its original tag and inserts two other tags on its two graph sides.

## Unsigned surface limit

Let \(\mu_e\) be the reference ray arclength and \(\sigma_e\) its
restriction to \(I u_e\). Set
\[
 Q(\nu,\eta)=\iint \pi_r(x,y)\,d\nu(x)d\eta(y),
\]
with \(\pi_r\) the joint Gaussian Lebesgue density. As
\(\delta\downarrow0\), the vector arclength change for lens \(e\)
converges weakly to \(d_e\sigma_e\), where \(d_e\) has entry
\(-1\) at \(e\) and \(+1\) at the other two tags. In fact the two
new sides are the graphs \(\pm\delta h b(t)\), with length
densities \(\sqrt{1+\delta^2 h^2 b'(t)^2}\) tending uniformly to
one away from the single vertex. All changed measures have uniformly
bounded mass on \(\overline B_{4h}\), so their pairings converge by
continuity of the kernel on the compact product. Pairings against
unchanged ray measures converge as well, since, for \(x\) in the
compact set, \(\pi_r(x,y)=\phi_2(x)G_h(y-rx)\) is dominated along
each ray by an integrable Gaussian in \(|y|\).

Write \(B\) for the three-by-three matrix with diagonal two and
off-diagonal \(1/2\), so that the surface energy is \(Q\) with
coefficient matrix \(B\). Direct multiplication gives
\[
 (B d_e)_e=-1,\quad (B d_e)_f=2\ (f\ne e),\qquad
 d_e^{\mathsf T}B d_e=5,\quad d_e^{\mathsf T}B d_f=-1\ (f\ne e).
\]
Thus the limiting change from the linear term for lens \(e\) and
its own quadratic term is
\[
        -2Q(\mu_e,\sigma_e)
        +4\sum_{f\ne e}Q(\mu_f,\sigma_e)+5Q(\sigma_e,\sigma_e).
                                                               \tag{TL2}
\]
All quadratic pairings between different lenses are nonpositive.

For \(x=t u_e\), \(t\in I\), put \(\lambda=rt/h\ge3\).
Writing \(\phi,\Phi\) for the standard scalar Gaussian density and
distribution function and \(\phi_2\) for the standard planar
Gaussian density, the row integrals along the rays are
\[
 \int\pi_r(tu_e,y)\,d\mu_e(y)
       =\frac{\phi_2(tu_e)\phi(0)}h\,\Phi(\lambda),\qquad
 \int\pi_r(tu_e,y)\,d\mu_f(y)
       =\frac{\phi_2(tu_e)\phi(0)}h
                    e^{-3\lambda^2/8}\Phi(-\lambda/2)
       \quad(f\ne e).
\]
These formulas follow by resolving the conditional mean \(r t u_e\)
into the tangential and normal coordinates of the integrating ray.
The second row is at most \(1/16\) of the first, since
\(e^{27/8}>16\) and \(\Phi(-\lambda/2)\le\Phi(\lambda)\).
The row integral over just \(Iu_e\) is at most \(1/10\) of the
whole same-ray row, by bounding its scalar Gaussian integral by
\(\phi(0)|I|/h\) and using \(\Phi(\lambda)\ge1/2\) and
\(2\phi(0)<1\).
Consequently (TL2) is at most
\(-Q(\mu_e,\sigma_e)<0\). Summing establishes the asserted
strict limiting inequality for the surface functional.

## The exact slope also decreases

Define \(f_\delta=1_{A_\delta}-1_T\), and let \(L_r\) be the
simplex score regret on the transfers. The exact deficit is
\[
 D_r(A_\delta)=2L_r-\langle f_\delta,T_r f_\delta\rangle.
\]
At either side of ray \(e\), the transfer is to its spectator.
At the ray itself its regret pointwise is
\((1-3p(\lambda))/2\), where
\[
             p(\lambda)=
             \int_{\mathbb R}\phi(v)
                   \Phi(-\lambda-|v|/\sqrt3)\,dv .
\]
This follows by integrating the conditional Gaussian in the
spectator sector \(\{(x,y):x\le-|y|/\sqrt3\}\), in coordinates
parallel and perpendicular to \(u_e\). At the ray the two other
scores agree by reflection. We have \(p(0)=1/3\) and
\(p'(\lambda)=-\int\phi(v)\phi(\lambda+|v|/\sqrt3)\,dv<0\).
When the physical lens is held fixed and the operation
\(\partial_r\) is evaluated at the selected rate,
\(\partial_r(rt/h)=t/h^3>0\). Thus the pointwise regret on each
removed ray segment has both value and \(r\)-derivative strictly
positive. The scores and their rate derivatives are continuous,
and each segment is compact. The regret and its rate derivative
are therefore bounded below by positive constants, depending on
the selected \(r\), throughout the lenses for small \(\delta\).

The Gaussian mass of the lenses is positive and of order
\(\delta\) for fixed \(r\). The transfer term and its \(r\)-derivative
are \(O_r(\delta^2)\), since the indicator differences have
uniformly bounded coordinates, are supported on the lenses, and
\(\pi_r,\partial_r\pi_r\) are bounded on
\(\overline B_{4h}\times\overline B_{4h}\). This proves the last
two assertions of (TL1).

The lens construction shows why an unsigned surface lower bound
cannot by itself handle an arbitrary compact core in a rigidity
proof. A thin spectator replaces one tag by two others. Its two new
interfaces create a positive local quadratic term, while the
interaction with the rest of the original ray loses a larger linear
term. Exact right-contact equality or maximality would supply a
further condition here. The constructed partitions are strictly
suboptimal.
