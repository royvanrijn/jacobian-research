# Conditional centroid penalties for the compact score comparison

A fixed-price affine assignment gives a joint quadratic penalty for the
conditional centroids of the three labels. Optimizing the prices retains the
exact Gaussian perimeter-profile cost of the same conditional masses. At the
reference prices the new penalty gives a degree-weighted spectral constraint
and reduces the compact-core Hermite cutoffs in (LW7).

## Fixed-price conditional assignments

Write \(\phi_0=(2\pi)^{-1/2}\). On the plane let \(c_1,c_2,c_3\) be the
centered equilateral simplex vertices of pairwise distance one.
Let \(Z\) be standard Gaussian, and let \(B(Z)\) be a shared conditional
assignment with masses \(p_i\) and vector centroids \(m_i\).
The assignment may also be fractional, by taking the indicated
expectations against its label probabilities. For any prices
\(\lambda_i\), write
\[
  \mathcal S(V,\lambda)=\mathbb E\max_i(V_i\cdot Z+\lambda_i).
\]
Let \(W^\lambda\) be the ordinary affine winner for \(c,\lambda\),
and write \(m^\lambda_i=\mathbb E[Z1_{\{W^\lambda=i\}}]\).
It is unique almost everywhere. The following moment bound holds
without any marginal restriction on \(B\):
\[
 \mathcal S(c,\lambda)-\sum_i(c_i\cdot m_i+\lambda_i p_i)
              \ \ge\ \frac{1}{10\phi_0}\sum_i|m_i-m_i^\lambda|^2. \tag{CP1}
\]

Here is a support Hessian calculation with uniform constants. Let
\(D=(D_i)\) be centered in the label index and
\(\|D\|_F<1/\sqrt2\), and set \(V_i(t)=c_i+tD_i\),
\(0\le t\le1\). The matrix with rows \(c_i\) has both
singular values \(1/\sqrt2\), so the slopes remain noncollinear.
The three winner cells are intersections of affine halfplanes
meeting at a single point. Differentiating the linear assignment
integral once gives its slope derivative against the winner
centroids at \(V(t),\lambda\). The second derivative is
\[
 \frac{d^2}{dt^2}\mathcal S(V(t),\lambda)
   = \sum_{i<j} \frac{1}{|V_i(t)-V_j(t)|}
      \int_{\Sigma_{ij}(t)}
          ((D_i-D_j)\cdot z)^2\,\phi_2(z)\,d\mathcal H^1(z).
\]
Indeed the normal speed into a neighboring cell is the score
contrast derivative divided by its spatial normal derivative.
Pairing the two first-derivative boundary contributions gives
the displayed square, with each interface counted once.
The junction has zero length. One can first differentiate on a
bounded disk with transverse crossings, then pass to larger disks.
The uniform positive pair separation and Gaussian moments bound
the line integrals and their tails on the whole parameter segment.

On a full line of unit normal \(n\), unit tangent \(\tau\),
and signed distance \(a\), the displayed integrand has integral
\[
 \phi(a)\left[a^2((D_i-D_j)\cdot n)^2+
                         ((D_i-D_j)\cdot\tau)^2\right]
               \le\phi_0 |D_i-D_j|^2 .
\]
This uses \(a^2e^{-a^2/2}\le2/e<1\).
Extend each active ray to its full line, use
\(|V_i(t)-V_j(t)|\ge1-\sqrt2\,t\|D\|_F\), and sum the
pair squares, which equal \(3\|D\|_F^2\).
Consequently
\[
 \mathcal S(c+D,\lambda)
 \le \mathcal S(c,\lambda)+\sum_iD_i\cdot m_i^\lambda
       +3\phi_0 I(\sqrt2\|D\|_F)\,\|D\|_F^2,
 \quad
 I(u)=\int_0^1\frac{1-t}{1-ut}\,dt .
\]
Set \(D_i=(m_i-m_i^\lambda)/(6\phi_0)\), which is centered.
Each conditional centroid has norm at most \(\phi_0\), by
the one-label Gaussian halfspace moment bound after projecting
in its direction. Thus \(\|D\|_F\le1/\sqrt3<1/\sqrt2\)
and \(\sqrt2\|D\|_F\le\sqrt{2/3}<5/6\).
The function \(I\) is increasing and
\[
 I(5/6)=\frac65-\frac6{25}\log 6<\frac45 .
\]
For the last inequality, \(e<11/4\) and \((11/4)^5<6^3\)
give \(\log 6>5/3\).
Substituting the same candidate assignment into
\(\mathcal S(c+D,\lambda)\) and comparing the resulting
lower bound to this upper bound proves (CP1), with coefficient
\(\bigl(1/6-3(4/5)/36\bigr)/\phi_0=1/(10\phi_0)\).

## The exact conditional mass cost is preserved

Use the notation of (CSP17). With \(Y=\mu+hZ\), where \(h>0\),
the reference prices in standardized coordinates are
\(\lambda_i^0=c_i\cdot\mu/h\). The candidate affine regret is
\[
  G=\mathbb E\left[\max_i c_i\cdot Y-c_{B(Z)}\cdot Y\right].
\]
Combining (CP1) with the price identity gives
\[
 \frac Gh\ge
    (\lambda-\lambda^0)\cdot p+\mathcal S(c,\lambda^0)
                    -\mathcal S(c,\lambda)
                    +\frac{\|m-m^\lambda\|_F^2}{10\phi_0}.     \tag{CP2}
\]
For fixed \(\lambda,\mu,h\), this is a convex quadratic constraint
in the linear probes \(G,p,m\) of the same conditional assignment.

If \(p_i>0\) for each \(i\), choose the matching price by
minimizing \(\mathcal S(c,\lambda)-\lambda\cdot p\) on centered
prices. Indeed
\(\mathcal S(c,\lambda)\ge\max_i\lambda_i\) by Jensen, and the
difference is at least
\((\min_i p_i)(\max_i\lambda_i-\min_i\lambda_i)\).
This gives coercivity. All pair score ties are Gaussian-null,
so the derivative is \(p(W^\lambda)-p\) and vanishes at a
minimizer. Therefore \(W^\lambda\) has exactly the masses \(p\),
and its centroid matrix \(m^p=m^\lambda\) is determined by the
mass vector. To see the latter, any two minimizing price vectors
give the same supporting objective on all mass-matched
assignments. The winner of either one is unique almost everywhere,
so they give the same conditional configuration. The first
three terms on the right in (CP2) are then the exact mass-only
cost in (CSP19). In particular
\[
 \frac Gh
  \ge I(p^0)+\nabla I(p^0)\cdot(p-p^0)-I(p)
                    +\frac{\|m-m^p\|_F^2}{10\phi_0},           \tag{CP3}
\]
where \(I(p)\) now denotes the Gaussian cluster perimeter profile
of (CSP19) and \(p^0=p(W^{\lambda^0})\).
The identification of the mass cost with \(I\) is the existing
Gaussian multi-bubble consequence in (CSP19).
Every translated regular fan with the reference orientation makes
the additional centroid defect vanish. This feature can measure
local departure from translated models near the translation
mode. It does not assert a global localization from the penalty.

## Degree-weighted transfer budget

Take \(q\in(0,1)\), \(s=\sqrt q\), \(h=\sqrt{1-q}\),
and \(\mu=sx\) for \(x\sim\gamma_2\). Use \(\lambda=\lambda^0\)
in (CP2). Then the price terms vanish and
\[
 m_i(x)-m_i^{\lambda^0}(x)
   =\mathbb E [Z e_i(sx+hZ)]
   =\frac hs \nabla T_s e_i(x),\qquad e=1_A-1_T.
\]
The second equality follows by differentiating the conditional
Gaussian density, whose derivative in \(x\) is \(sZ/h\).
The unconditional law of \(Y=sx+hZ\) is \(\gamma_2\), so
averaging \(G\) gives the affine regret \(R_{\rm aff}\)
from (CSP20). Gaussian Hermite differentiation then gives
\(\sum_i\int|\nabla T_s e_i|^2 d\gamma_2=\sum_{m\ge1}m q^m W_m(e)\).
Consequently
\[
      \frac{(1-q)^{3/2}}q\sum_{m\ge1}m q^m W_m(e)
                      \le10\phi_0 R_{\rm aff}.                 \tag{CP4}
\]
There is no balance hypothesis in (CP1), so (CP4) also holds when
the candidate agrees with the reference outside a specified core.
Any nonzero degree-zero coefficient drops out after
differentiation. The new row and (CSP20) may both be imposed
on the same transfer spectrum. Before subtracting the retained
head, the degree-weighted row gives the smaller bound on
the tail above degree \(N\) when
\(N+1>(5/2)q/(1-q)\). One can retain the known spectral head
on the left before bounding the tail.

## Smaller compact-core spectral heads at intermediate high rates

Use the core and exterior transfer split of (LW7), with
\(R_c=36\) on \([9/10,91/100]\) and \(R_c=50\) on
\([9/10,19/20]\).
When a core point with reference label \(i\) is assigned label
\(j\), its affine regret is the normal coordinate
\(t=(c_i-c_j)\cdot x\), since \(|c_i-c_j|=1\).
It satisfies \(0\le t\le R_c\).
The reference noise-score floor in (LW7) gives
\(U_{\rho,ij}(x)\ge\min(t,1)/10\), by the reflected Gaussian
normal calculation of (PH6) in the posterior head clipping note.
Thus \(t\le R_c\min(t,1)\le10 R_cU_{\rho,ij}(x)\) on the core.
The dimensionless coefficient remains valid for the core transfer
alone, and \(R_{\rm aff}^c\le10R_c L_c\).

For \(q>b\ge\rho\), use (CP4) on the core assignment and
compare each omitted multiplier \(\rho^m\) with
\((b/q)^{N+1}q^m m/(N+1)\). This yields
\[
 \sum_{m>N}\rho^m W_m(e^c)
 \le \frac{40R_c q}{(N+1)(1-q)^{3/2}}
                   (b/q)^{N+1} L_c,                            \tag{CP5}
\]
using \(\phi_0<2/5\). The bound on \(\phi_0\) follows from
\(\pi>25/8\).
One can instead retain \(R_{\rm aff}^c\) itself, which is a
linear combination of head first moments, and retain the other
known \(q\)-weighted terms from (CP4).

The coefficient in (CP5) is less than \(10^{-4}\) for the
following exact choices.

| \(b\) | \(R_c\) | \(q\) | \(N\) |
|---:|---:|---:|---:|
| \(91/100\) | 36 | \(424/427\) | 212 |
| \(19/20\) | 50 | \(806/809\) | 403 |

This replaces only the omitted-degree estimate in (LW7).
Its exterior and mixed terms and \(L_c,L_t\) coefficients
are unchanged. The resulting heads use 212 and 403 degrees
instead of 260 and 520. This reduces the dimension of the
ordinary total-degree feature space before any segmentation
or candidate constraints. It does not prove a strict distant
comparison on the resulting (B17) core body, or a larger
mismatch entrance to the local basin.

## Local translation variation

Let \(\Pi(\xi)\) be the mass vector of \(T\) under \(Z+\xi\).
The positive mass domain has a smooth inverse \(\Pi^{-1}\).
Centered prices have the form \(C\xi\), where \(C\)
has rows \(c_i\). Existence and uniqueness of the priced
assignment give existence and uniqueness of the translating
apex. The Jacobian of the price-to-mass map is the weighted
graph Laplacian of the three active boundaries, with edge weights
\[
  w_{ij}(\xi)=\int_{\Sigma_{ij}(T)}
                     \phi_2(y-\xi)\,d\mathcal H^1(y).
\]
This follows by differentiating each active affine wall in
the price contrast. The pair slope has norm one. The
Jacobian \(D\Pi(\xi)\) is therefore \(L(\xi)C\), where the
centered eigenvalues of \(L\) are positive.

For \(p(x)=T_sf(x)\) with \(s=\sqrt q\) and \(h=\sqrt{1-q}\),
define \(a(x)=s x-h\Pi^{-1}(p(x))\). This is the translation
that reproduces the posterior mass vector at \(x\).
Differentiating its definition and using the Gaussian
conditional centroid identity gives
\[
 m(x)-m^{p(x)}=-s^{-1}D\Pi(\Pi^{-1}(p(x)))\,Da(x).
\]
If all \(p_i(x)\ge1/4\), then \(|\Pi^{-1}(p(x))|<7/5\).
For an observation direction, one of the six oriented pair
normals has projection at least half the observation length.
The disadvantaged label at that pair has mass at most
\(\Phi(-|\xi|/2)\). Also \(\Phi(7/10)>3/4\), by bounding
\(e^{-t^2/2}\ge 1-t^2/2\) over \(0\le t\le7/10\) and
\(\phi_0>39/100\).
The first unit segment on each ray shows \(w_{ij}>1/200\),
because \((2\pi)^{-1}e^{-(12/5)^2/2}>1/200\).
It follows that \(L\) has centered eigenvalues at least
\(3/200\). The two singular values of \(C\) are \(1/\sqrt2\).
Consequently (CP3) strengthens the mass profile inequality by
\[
 \frac Gh-\big[I(p^0)+\nabla I(p^0)\cdot(p-p^0)-I(p)\big]
        \ge \frac{9}{800000\phi_0s^2}\|Da(x)\|_F^2
       \qquad(\min_i p_i(x)\ge1/4).                           \tag{CP6}
\]
The term vanishes for a fixed translated tripod. It controls
variation of fitted translations on regions where all three
posterior masses are comparable.

## Reproduction and dependencies

~~~sh
python3 research/plurality-stability/check_three_cell_conditional_centroid_penalty.py
~~~

[Existing conditional assignment support and exact mass cost](THREE_CELL_SMOOTHED_SCORE_PENALTY.md#exact-joint-conditional-assignment-support)

[Reference score floor](THREE_CELL_POSTERIOR_HEAD_CLIPPING.md)

[Compact-core comparison](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md#a-smaller-compact-core)
