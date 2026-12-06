# Finite balanced relabeling on nearly pure radial sets

Let \(f_i=1_{A_i}\) be any balanced ordinary planar partition. The
test below applies to actual global maximizers at any \(0<r<1\).
It also applies to planar maximizers obtained by dimension reduction.
A directed example excludes a whole width neighborhood on
\([.892,.944]\). The test keeps the full positive radial quadratic
energy of a finite change and requires no contact derivative.

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\) and normalized angular Haar
measure. Let \(P_0\) be circular averaging, \(p_i=P_0f_i\), and
\(K_r\) the radial restriction of \(T_r\). Its kernel against \(\nu\) is
\[
 K_r(t,s)=\frac{e^{-r^2(t+s)/(1-r^2)}}{1-r^2}
                   I_0\!\left(\frac{2r\sqrt{ts}}{1-r^2}\right).
\]
Write \(q_i=K_rp_i\).

## The exact finite comparison

Fix distinct labels \(i,j\) and disjoint measurable radial sets \(D,E\).
With \(B=A_i\cap\{t\in D\}\), \(C=A_j\cap\{t\in E\}\), put
\[
 m_B=\gamma(B)>0,\quad m_C=\gamma(C)>0,\quad
 g=1_B/m_B-1_C/m_C,\quad
 \bar g=P_0g=1_Dp_i/m_B-1_Ep_j/m_C,\quad
 \tau=\min(m_B,m_C).
\]
The assigned parts can have unequal masses. If either mass is zero, omit the test.
For \(0\le u\le\tau\), the fractional assignment
\[
      f'=f+ug(\mathbf e_j-\mathbf e_i)
\]
has the same masses and takes values in \(\Delta_3\) at every point.
The two changes occur on disjoint label supports and each has
magnitude at most one. A global maximizer over ordinary balanced
partitions also maximizes over balanced fractional assignments.
In fact, refine a finite family of measurable Gaussian panels
on which any prescribed finite family of \(L^2\) tests is well
approximated by constants. In each panel split its Gaussian mass
into ordinary labels with the exact fractional masses of that
panel. Such splits exist by nonatomicity. Refining gives weak
\(L^2\) approximation of the fractional assignment, and compactness
of \(T_r\) in finite dimension gives convergence of its energies.

For \(U_{ij}=T_r(f_i-f_j)\), the exact energy gain is
\[
       S_r(f')-S_r(f)
       =-2u\langle g,U_{ij}\rangle+2u^2\langle g,T_rg\rangle .
\]
Circular averaging is an orthogonal projection commuting with
\(T_r\succeq0\). Taking \(u=\tau\) yields the necessary inequality
\[
        \langle g,U_{ij}\rangle
                     \ge \tau\langle \bar g,K_r\bar g\rangle.   \tag{PR1}
\]
This is the finite fractional-swap identity with the entire radial
energy retained. The usual pairwise averaged first-order winner
test gives only \(\langle g,U_{ij}\rangle\ge0\), since the score
price cancels between two normalized assigned parts. This derivation
uses no price assumption. If \(D,E\) are exactly pure with equal
masses, the choice \(u=\tau\) is an ordinary swap of entire circles
with no approximation.

## A width-only upper on the charged contrast

For \(a=2r\sqrt{ts}/(1-r^2)\), let \(L_a(v,w)\) be the pairing of
centered arcs of widths \(v,w\) for the normalized von Mises density,
and put \(C_a(v,w)=L_a(v,w)-vw\). Each \(C_a\ge0\), since alignment
maximizes the pair and averaging over relative rotations gives \(vw\).
Define the exact width functional
\[
 H_i^{ij}(t;p)=\int K_r(t,s)
 \left[
   C_a(p_i(t),p_i(s))+C_a(1-p_i(t),p_j(s))
 \right]d\nu(s).
\]
At fixed \(t,s\), subtract the mean from each angular pairing of
\(f_i(t,\cdot)\) with \(f_i(s,\cdot)-f_j(s,\cdot)\).
Circular rearrangement bounds the positive first term by
\(C_a(p_i(t),p_i(s))\). For the negative second term, replace the
receiving indicator by its complement, which reverses its centered
pairing. Apply rearrangement to the complement and input label \(j\).
Consequently
\[
 \langle g,U_{ij}\rangle
 \ \le\ \langle\bar g,K_r(p_i-p_j)\rangle+
   \frac{\int_D H_i^{ij}\,d\nu}{m_B}
   +\frac{\int_E H_j^{ji}\,d\nu}{m_C}.                          \tag{PR2}
\]
The right side only involves one shared width law and the exact
Gaussian kernels. It requires no angular regularity, connectivity
or angular phase information. The two corrections vanish identically
on exactly pure receiving radii even if all other radii are
fragmented. Combining (PR1) and (PR2) excludes a maximizer whenever
the right side of (PR2) is strictly less than the right side of (PR1).

There is also a direct arbitrary-impurity bound for the difference
between the actual and radial contrasts. On a given receiving
circle the centered pair score \(U_{ij}-q_{ij}\) has mean zero and
absolute value at most two. Therefore its integral over the assigned
label \(i\) is the negative of its integral on the complement, so
\[
 \left|\langle g,U_{ij}\rangle-\langle\bar g,K_r(p_i-p_j)\rangle\right|
 \le 2\left[
      \frac{\int_D(1-p_i)\,d\nu}{m_B}
      +\frac{\int_E(1-p_j)\,d\nu}{m_C}\right].                 \tag{PR3}
\]
These observed radial quantities do not require local coexistence.

More generally, on any measurable set \(H\) of exactly pure radial
slices, changing all its radial label assignments with the same
total masses in each label leaves every nonzero angular Fourier
mode unchanged. Consequently an actual maximizer must optimize
\(\sum_i\langle p_i,K_rp_i\rangle\) over all such relabelings,
with its exterior widths fixed. This is an exact variational
statement, including fractional changes by the preceding
approximation, and holds even if the angular pairing deficit
on all pairs incident to \(H\) is identically zero. The test
(PR1)--(PR3) is a robust version for near-pure radii. It is
compatible with the independent IP9 angular correction, since
it is a separate necessary maximality test and does not add
a second value reserve for the same pair.

## A complete width family separating the finite and first-order tests

Use survival \(y=e^{-t}\), which is uniform on \((0,1)\). Take
\[
 D=[.85,.86],\quad E=[.18,.19],\quad m=.01,\quad
 d=1_D-1_E,\qquad b=1_{[.90,1]}-1_{[0,.10]} .
\]
Take labels 1 and 2 exactly pure on \(D\) and \(E\), respectively.
On their complement put \(p^0_3=1/[3(1-2m)]\) and set
\(p^0_1-p^0_2=-\lambda b\), with \(1/25\le\lambda\le2/25\).
The three widths sum to one, are nonnegative, and are exactly
ordinarily balanced. The two pure rings need no angular fit.

Let \(C_r=\langle d,K_rd\rangle\) and \(J_r=\langle d,K_rb\rangle\).
They are both strictly positive for every interior rate.
For \(C_r\) use the strictly positive Laguerre spectrum.
For \(J_r\), the planar norm of
\(r x+\sqrt{1-r^2}Z\) is stochastically increasing in \(|x|\).
Indeed its probability of belonging to a centered ball,
after conditioning on the perpendicular Gaussian coordinate,
is the probability of a centered interval under a one-dimensional
Gaussian shifted by \(r|x|\), and is strictly decreasing
in that shift for every nonempty bounded interval. Since \(b\)
is decreasing with radius, \(K_rb\) is strictly decreasing.
Every radius in \(D\) is less than every radius in \(E\), so
their equal masses give \(J_r>0\).

For the exact law, \(\bar g=g=d/m\),
\(q_{12}=K_r(d-\lambda b)\), and
\[
 \langle g,U_{12}\rangle=(C_r-\lambda J_r)/m,\qquad
 \tau\langle\bar g,K_r\bar g\rangle=C_r/m.
\]
Hence the pure-slice swap improves stability by \(2\lambda J_r\).
For \(C_r>\lambda J_r\) the paired averaged first-order winner test
on precisely these two assigned slices is satisfied strictly.
The comparison concerns the averaged test for this pair of slices.

A directed check over \(2080\) equal slabs on \([.892,.944]\)
verifies \(C_r>.00044\) and \(.0039<J_r<.0043\).
For an arbitrary balanced width law \(p\) with
\[
                   \epsilon=\sum_i\|p_i-p_i^0\|_{L^1(\nu)}
                                      \le 10^{-5},
\]
the assigned masses remain at least \(m-\epsilon\) and at most
\(m\). Then \(\|\bar g-d/m\|_1\le 2\epsilon/m\) by normalization.
Since \(K_r\) is a self-adjoint Markov contraction, the change in
the radial score contrast in (PR2) is at most \(3\epsilon/m\).
In the quadratic cost in (PR1), the change of \(\tau\) costs
at most \(2\epsilon/m\), since \(\|d/m\|_2^2=2/m\). The change
of the profile costs at most \(4\epsilon/m\), since
\(\tau(\|\bar g\|_\infty+\|d/m\|_\infty)\le2\).
The absolute angular error in (PR3) is at most \(4\epsilon/m\).
Thus the paired first-order contrast stays above
\[
       (.00044-.08\cdot.0043-7\epsilon)/m\ge .0026.
\]
At the same time the finite margin stays above
\[
       (.04\cdot.0039-13\epsilon)/m\ge .0026.
\]
The ordinary competitor obtained from the fractional swap has
a stability gain greater than \(5\cdot10^{-5}\), using
\(2(m-\epsilon)\) times the latter margin and weak purification.
Every angular realization of this full continuum of radial
profiles is therefore excluded from maximality. The example
separates the finite quadratic test from the paired first-order
test even after allowing independent deformations of all widths.
Other width profiles still require a comparison or a necessary condition for maximality.

For the directed check, put \(\delta=1-r^2\), and let \(A_k(F)\)
be the mass of \(F/\delta\) for a \(\mathrm{Gamma}(k+1,1)\) law
in the \(t/\delta\) variable. The positive Bessel expansion of
the radial kernel gives, with \(D_k=A_k(D)-A_k(E)\) and
\(B_k=A_k([.90,1])-A_k([0,.10])\) for the corresponding
sets in \(t=-\log y\),
\[
 C_r=\delta\sum_{k\ge0}r^{2k}D_k^2,\qquad
 J_r=\delta\sum_{k\ge0}r^{2k}D_k B_k .
\]
The omitted absolute tail after \(k=N\) is at most
\(r^{2N+2}\) in each series. The gamma survival at a finite
boundary \(x\) is \(e^{-x}\sum_{h=0}^k x^h/h!\).
It is monotone in \(x\), so for an interval rate the checker
evaluates the two directed endpoints for each survival and
takes their hull. This avoids cancellation widening in the
gamma formula. The checker uses \(N=145\) and no rate sampling
assumption.


[Interval checker](check_three_cell_pure_radial_relabeling.py)

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_pure_radial_relabeling.py
~~~
