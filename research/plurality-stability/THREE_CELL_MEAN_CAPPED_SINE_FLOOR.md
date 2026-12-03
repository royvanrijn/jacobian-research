# The joint raw-moment and mean cap for the first sine gain

The profile-sensitive aligned-arc comparison extends the connected direct range from \(77/100\) to \(3081/4000=0.77025\). At each stage the first tilted law supplies both an upper bound on its raw moment and an upper bound on its mean magnitude. Keeping these two caps in the coupled sine calculation improves the certified gain. [Coupled remainder on the full simplex](THREE_CELL_COUPLED_SINE_FLOOR.md)

For a random width vector \(p\in\Delta_3\) set \(z=p-p_*\), \(R=\mathbb E|z|^2\), \(m=|\mathbb Ez|\), and \(V=R-m^2\). Use \(F,C,K_C\) from the coupled remainder comparison, where \(C\) is the remainder coefficient averaged with weight \(|z|^2/R\) and \(K_C=\min(207/100,5C/2-39/5)\). Put \(b_0=\pi/2\), \(\ell=11/4+q\), and \(G=5/4+q-b_0^2\). For \(R>0\) the same orthogonal decomposition gives
\[
 \frac{F-qV}{R}
 \ge \sqrt3\, C-\ell
      -R(C^2/3+K_C^2)-2 b_0 K_Cm+Gm^2/R .
\]
When \(G>0\), the right-hand side is nonincreasing in \(R\) for each fixed \(C,m\). Thus a raw cap \(R^+>0\) can be substituted for \(R\) before minimizing over \(0\le m\le M\), with \(M\) the directed upper bound on the same law's mean magnitude. For fixed \(m\), the resulting function of \(C\) is concave on each linear piece of \(K_C\). Test the two endpoints and the breakpoint of \(K_C\). At each of these three points the minimum over \(m\) is attained at
\[
 m_*=\min(M,b_0 K_C R^+/G).
\]
The replay uses the endpoint formula when it verifies \(GM\le b_0K_C R^+\) and uses the unconstrained quadratic minimum otherwise. When \(R=0\) both \(F\) and \(V\) vanish.

## Verified range

The closed slab \([77/100,3081/4000]\) uses three priced supports at stages 6, 13 and 22 before applying the mean cap. They prove \(q=9/5,12/5,53/20\) using \(128,196,469\) priced boxes and \(19,29,45\) analytic boxes, respectively. All root domains are covered. The new comparison increases the existing first coefficient through the same (PT8) maximum and preserves the (AP2) budget guard. The conditional adverse profile set only shrinks across the updates, so an earlier proved lower bound on \(F/V\) remains valid.

After 32 updates the directed comparison norm plus the omitted spectral tail is below \(1.962714325<2-10^{-5}\). This proves strict aligned-arc deficit for nonconstant widths throughout the slab. The constant-width angular equality case, dimension reduction and the adjoining direct comparison give unrestricted regular simplex optimality and uniqueness for every \(0<\rho\le3081/4000\). The balanced low-influence voting consequence holds at the same correlations.

[Directed checker](check_three_cell_profile_sine_mean_cap.py) · [Exact receipt](three_cell_profile_sine_mean_cap_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_mean_cap.py
~~~

## The adjoining slab through \(1541/2000\)

On \([3081/4000,1541/2000]\), the priced gains \(9/5,12/5,53/20\)
again activate at stages 6, 13 and 22. Their complete supports
have respectively 154, 207 and 498 priced boxes and 21, 29 and
48 analytic boxes. The shared raw and mean caps increase the gain
through stage 31. After 32 updates the directed spectrum bound with
its tail is less than \(1.993444458\). The adjoining direct range
therefore reaches \(1541/2000=0.7705\), with the same uniqueness and
voting conclusions.

[Exact adjoining slab receipt](three_cell_profile_sine_mean_cap_to7705_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_mean_cap.py --receipt research/plurality-stability/three_cell_profile_sine_mean_cap_to7705_verification.json.xz
~~~
