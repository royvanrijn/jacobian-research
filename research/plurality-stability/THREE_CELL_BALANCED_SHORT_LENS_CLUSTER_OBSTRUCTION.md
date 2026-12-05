# Arbitrarily short two-junction lenses can resist all balanced edits on their windows

Fix \(9999/10000\le r<1\), put \(h=\sqrt{1-r^2}\), and
let \(T\) be the centered regular three-cell simplex.
For every \(0<\epsilon<10^{-8}\) there is an ordinary
balanced planar partition \(A\) with the following
properties.

- It agrees with \(T\) outside three disjoint disks of radius \(9h\)
  centered at distance one on the three reference rays.
  Its centered first-moment matrix has least singular value
  greater than \(3/8\).
- Inside the concentric three disks of radius \(h/100\), each
  spectator phase has precisely one genuine two-junction lens.
  Its two junctions are nondegenerate. Their separation
  is at most \(2\sqrt{6\epsilon}\,h\).
- Every distinct partition obtained by changing \(A\) only in the
  union of the three radius-\(h/100\) disks has strictly smaller
  stability. This includes all exactly balanced edits on that
  union, without lower bounds on edited areas.
- A balanced edit that also changes the prescribed larger
  surrounding disks strictly improves \(A\).

The mass mismatch satisfies
\(\gamma_2(A\ne T)\le(243/2)h^2\), so the examples satisfy the
usual \(10^{-8}\) coarse simplex proximity for
\(r\ge1-10^{-11}\). The construction is an exact Gaussian
obstruction to excluding a cluster using replacements confined
to small windows around its junctions. The larger competitor exhibits the remaining exterior constraint.
[Prior fixed-window rank-one example](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md#a-genuine-rank-one-junction-can-minimize-on-a-fixed-local-window) ·
[Balanced lens comparison](THREE_CELL_BALANCED_LENS_REMOVAL.md)

## A cyclic exterior with a tunable spectator stripe

Set \(s=1/100\). On each reference ray take the unit-distance
center \(x_e=u_e\). In coordinates \(x=x_e+h(n\nu_e+t u_e)\)
use \(n\) for the normal and \(t\) for the longitudinal variable.
Let \(D_e=B_{sh}(x_e)\) and \(E_e=B_{9h}(x_e)\).
The \(E_e\) are disjoint, and the reference spectator never
occurs in \(E_e\), since every point there has positive
projection on \(u_e\) while the reference spectator has
nonpositive projection. The Gaussian conditional source mean
in the noise coordinates is
\((rn,rt+\mu)\), where \(\mu=(r-1)/h\).
Given one parameter \(c\in[2/5,1/2]\), prescribe the spectator
on \(E_e\setminus D_e\) where \(|t-\mu|<c\), and use the
reference labels elsewhere on \(E_e\setminus D_e\). Outside
the union of the \(E_e\), use \(T\). The prescription and
the free windows are invariant under the simplex dihedral
group, acting simultaneously on space and labels.

Optimize exact Gaussian noise stability over simplex-valued
assignments on \(\bigcup_eD_e\), with the prescribed ordinary
exterior and no mass constraint on the windows. This has a
maximizer by weak compactness and compactness of \(T_r\) on
Gaussian \(L^2\). It is ordinary. Otherwise a two-sided
nonzero transfer is admissible between two positive
coordinates on a positive-measure set. The average change of
the two stabilities is its strictly positive quadratic
Mehler pairing, contradicting maximality. Varying to a fixed
rival on a positive-measure set shows that every such maximizer
uses a winning score for \(W_i=T_r1_{A_i}\) almost everywhere
in the free windows.

## Uniform transversality and uniqueness on the union of windows

Consider any candidate with this exterior, ordinary or fractional.
For a window \(D_e\) compare to the unbounded stripe model
with spectator \(k\) on \(|t-\mu|<c\) and the two rivals \(i,j\)
on the remaining left and right half-planes, respectively.
In the window's noise coordinates the model scores are
\[
 P(t)=\Phi(c-rt)-\Phi(-c-rt),\quad
 W_k^0=P(t),\quad
 W_i^0=\Phi(-rn)(1-P(t)),\quad
 W_j^0=\Phi(rn)(1-P(t)).
\]
For every pair contrast, its value, first directional
derivative and second directional derivative differ from the
model by at most \(2s^2\) on \(B_s\).
Indeed the contrast source can differ by at most two on
\(B_s\cup B_9^c\). On \(B_s\), each of the Gaussian kernel
and its first two directional derivatives is bounded in
absolute value by \(1/(2\pi)\), as are the conditional
derivatives with respect to the noise-coordinate observation,
since \(r\le1\). This gives \(s^2\).
On \(B_9^c\) the conditional kernel displacement has magnitude
greater than eight because \(|\mu|+s<1\).
Bounding all three orders there by
\(2\mathbb E[(1+|Z|^2)1_{\{|Z|\ge8\}}]\)
for a standard planar \(Z\) gives \(134e^{-32}<s^2\).

Since \(1-P(t)>3/5\) and \(\phi(.01)>.39\), each of the
three ordered model contrasts, from the label order \(i,k,j\),
has normal derivative greater than \(.23\). Thus every
actual ordered contrast has normal derivative at least \(1/5\)
in these windows.

Take an ordinary maximizing winner \(A\) and any ordinary
competitor with the same exterior. Let \(m_e\) be the
changed Lebesgue area in the noise coordinates of window \(e\),
and let \(L\) be the score regret computed at \(A\).
For a fixed unordered pair, the portion of the window where
its contrast has magnitude at most \(v\) has area at most
\(20sv\): the normal section has length at most \(10v\),
and the tangential interval has length \(2s\). Summing over
the three pairs gives the bound \(60sv\) on the area of
changed points with regret at most \(v\). Put
\(\omega=\phi_2(u_e)\), the identical planar Gaussian
density at the three unit centers. On each window the
marginal density lies in \([.99\omega,1.01\omega]\).
Layer cake therefore gives
\[
                   2L\ge\omega h^2\frac{.99}{60s}
                                             \sum_e m_e^2.
\]
Write \(d\) for the vector indicator change. The conditional
Gaussian density in noise coordinates is at most \(1/(2\pi)\)
for every pair of windows, and \(|d(x)\cdot d(y)|\le2\).
Hence its quadratic pairing is bounded by
\[
 Q_r(d)\le\omega h^2\,\frac{1.01}{\pi}
                        \left(\sum_e m_e\right)^2
            \le\omega h^2\,\frac{3.03}{\pi}\sum_e m_e^2 .
\]
The exact stability loss is \(2L-Q_r(d)\).
Since \(.99/(60s)=1.65>3.03/\pi\), the loss is strictly
positive for every nonzero change. In particular the
ordinary window optimizer is unique. By the dihedral
symmetry it has Gaussian mass \(1/3\) for every label.

These unique optimizers vary weakly continuously with \(c\).
Indeed the prescribed exterior converges in Gaussian measure
along any convergent \(c\)-sequence. Every subsequential weak
limit is a maximizer for the limiting exterior, by compactness
of \(T_r\) and comparison with competitors whose window
assignments are fixed along the sequence. Uniqueness identifies
the limit. The resulting scores and their first two derivatives
are continuous in \(c\) uniformly on the compact windows,
by the conditional kernel and its derivatives as uniformly
continuous \(L^2\) tests.

## Two short, nondegenerate junctions in each window

Reflection about the supporting ray swaps the two rivals
and preserves the spectator. By uniqueness, their scores
match along \(n=0\). Let \(F_c(t)\) be the spectator score
minus their common value there, for \(|t|\le s\). Its model
is \((3P(t)-1)/2\).
For the model on \(|t|\le s\),
\[
 \left(\frac{3P-1}{2}\right)''
   =-\frac{3r^2}{2}\big[(c-rt)\phi(c-rt)+(c+rt)\phi(c+rt)\big].
\]
Since \(c\pm rt\) lie in \([.39,.51]\) and
\(\phi(.51)>.34\), the earlier derivative error
gives \(F_c''\le-1/3\). Also
\(|F_c'(0)|\le2s^2\) because the model is even.
Thus the unique maximum is attained in \((-s/8,s/8)\).
For \(c=2/5\), the maximum is negative since
\(2\Phi(2/5)-1<.32\). For \(c=1/2\), the value at zero is
greater than \(10^{-8}\), since
\[
 2\Phi(1/2)-1
    \ge 2\phi(0)\left(\frac12-\frac{(1/2)^3}{6}\right)>.37 .
\]
Uniform continuity of the scores in \(c\) gives a parameter
with \(\max F_c=\epsilon\).

By the concavity bound \(F_c\) has exactly two zeros
\(t_-,t_+\), within \(\sqrt{6\epsilon}\) of its maximizer.
They lie in \((-s/4,s/4)\). Along each intervening fiber
the winning spectator region is between the two unique
pair equality graphs. In fact at \(n=0\) the spectator
wins by \(F_c(t)>0\), its contrast with the left label
is increasing with normal derivative at least \(1/5\),
and its contrast with the right label is decreasing with
normal derivative at most \(-1/5\).
The graphs lie in \(|n|\le5\epsilon\) and meet exactly
at the two zeros. For all other fibers the spectator
has no strict wins in \(D_e\), by the same contrast
monotonicity. Thus this is a bounded component of the
strict spectator wins on the window, whose entire closure
lies in its interior. At both ends there are strict wins of
all three labels arbitrarily close. The positive normal
derivative of \(W_j-W_i\) and nonzero tangential derivative
\(F_c'(t_\pm)\) give a rank-two score differential.
This proves the claimed lens description and upper bound
on junction separation.

## Full-rank centroids and a larger improving edit

The changed area from \(T\) is contained in the three disks
of radius \(9h\), so
\(\gamma_2(A\ne T)\le (243/2)h^2\).
The first-moment matrices differ in operator norm by at most
\(\sqrt2(1+9h)(243/2)h^2<.04\) for \(r\ge9999/10000\).
The simplex first-moment matrix has least singular value
\(3/(4\sqrt\pi)>.42\). Hence the example's least singular
value exceeds \(3/8\).

For each ray, collect its entire introduced spectator set
\(S_e=A_k\cap E_e\), with \(k\) that ray's spectator.
In the tangential coordinate this lies in the prescribed
interval \(|t-\mu|<c\), since \(s+|\mu|<c\), and its
conditional self-retention is at most
\(2c\phi(0)<.4\).
For \(x\in E_e\), the conditional probability of hitting
the reference spectator phase away from these disks or
any other disk \(E_f\), \(f\ne e\), is at most
\(\eta=2\exp[-1/(4h^2)]\).
Indeed the reference spectator has \(u_e\cdot y\le0\)
and \(r u_e\cdot x>.8\). The union of the other disks has
distance greater than one from \(r x\).
The scalar and planar Gaussian tail bounds give the
two terms in \(\eta\).

For one set \(S_e\), recolor all of it to the rival with
greater interaction with \(S_e\). Writing
\(C(B,D)=\langle1_B,T_r1_D\rangle\), the resulting agreement gain
is at least
\[
 \gamma_2(S_e)-C(S_e,S_e)-3C(S_e,A_k\setminus S_e)
                   \ge(.6-3\eta)\gamma_2(S_e).
\]
This follows by averaging over the two rivals and noting
that agreements of pairs both inside \(S_e\) do not change.
Use a cyclic permutation of the rival choices and make
all three edits simultaneously. The partition stays exactly
balanced by cyclic symmetry. Mixed terms cost at most
\(2\eta\sum_e\gamma_2(S_e)\), by the same tail bound on
other disks and the product bound two on transfer vectors.
The gain is strictly positive because \(\eta<1/10\).
This larger competitor changes the exterior data responsible
for the short lenses.

Even joint edits preserving all three Gaussian masses leave these
lenses intact when their support is confined to the small windows. The
argument leaves open controls that use maximality against
edits of the exterior stripe or connect to a signed tail fit.
