# Which joint character averages detect a split ordinary factor?

At frequency \(T=X^{1/6}\), the full box of Hecke characters and
symmetric powers can have the expected diagonal main term even with
one prescribed failure at **every** split prime. A smaller average
suffices for ordinarity. Each frequency determines a predicted prime
norm. Keep only primes within relative distance \(O(1/\log^2 X)\) of
that norm. Here the diagonal costs \(o(N^2)\), where \(N\) counts the
split places in \(X<p\le 2X\). A positive failure proportion forces
an off-diagonal contribution of order at least \(N^2\) along a
subsequence.

We prove the reduction and the counterexample to using the full box.
The short-interval estimate for the reductions of one fixed threefold
is open. We also give a second sufficient test with just \(O(\sqrt X)\)
frequencies, in which the symmetric powers must be summed with their
signs before taking the mean square.

## The six frequencies

Let \(A/K\) be a polarized threefold over a number field with
Rosati-compatible real multiplication by a totally real cubic field
\(F\) defined over \(K\). Use good absolute degree-one places \(v\)
above rational primes \(p\) split completely in \(F\), omitting the
finitely many exceptions to integral good reduction with this action.
Write
\[
  Z^2-a_v Z+p,\qquad
  x_i=\sigma_i(a_v)/\sqrt p=2\cos\theta_i,\qquad 0\le\theta_i\le\pi
\]
for the relative polynomial and the three real traces. A label
\(\mathfrak q\mid p\) fails precisely if \(a_v\in\mathfrak q\).
Use dyadic \(X\) throughout. Then \(N\asymp X/\log X\) by Chebotarev
over \(K\) for the compositum with the normal closure of \(F\).
Higher absolute degrees cost \(O_K(\sqrt X)\). The arguments also
apply to one local trace per split rational prime.

Fix an integral representative \(J\) of each narrow ideal class. For
\(\mathfrak q=(\alpha)J\), \(\alpha\) totally positive, put
\[
 s=\log(p/X),\qquad z_i=\log\sigma_i(\alpha)-\tfrac13\log(p/NJ),
 \qquad y_i=s/6-z_i.
\]
Here \(NJ\) denotes the ideal norm. The vector \(z\) lies in the
sum-zero plane \(H\) modulo the logarithm lattice \(\Lambda\) of the
totally positive units. Take a nonnegative smooth compactly supported
\(W\) on \(H\) with \(\sum_{\lambda\in\Lambda}W(z+\lambda)=1\),
obtained by dividing a bump positive on a fundamental cell by its
periodization. Thus only balanced generators enter the average. Fix
\(0\ne\xi_J\in J^{-1}\mathfrak D_F^{-1}\), using the codifferent.
For fixed \(m\ge1\) set
\[
 C_i=4\pi m(NJ)^{1/3}\sigma_i(\xi_J),\qquad
 \Phi(y,\theta)=\sum_i C_i e^{y_i}\cos\theta_i .
\]
Then \(T\Phi=2\pi m\operatorname{Tr}(\xi_J a_v/\alpha)\).
Use the weighted sum \(H_m\) of \(\exp(iT\Phi)\) over places, labels
and all lifts of \(z\), with weight \(W(z)\) on each lift. For a failed
label every lift contributes phase one. This is the
[balanced dual test](CM_NEWTON_SPLIT_TRACE_FOURIER_CRITERION.md)
with a smooth choice of lifts. Its Fejér inequality is
\[
 \#\{v\text{ nonordinary in the block}\}
 \le 3N/R+(2/R)\sum_{1\le m<R}(1-m/R)\operatorname{Re}H_m .       \tag{1}
\]
Indeed the square of the modulus of the normalized sum of the first
\(R\) exponentials is nonnegative and equals one at the failed labels.
The weights sum to one for each label.

Use radian frequencies \(h\) with \(h\cdot\Lambda\subset2\pi\mathbb Z\)
in \(H\), and \(\tau\in(2\pi/4)\mathbb Z\) for \(s\) of period 4.
The factor \(\exp(ih\cdot z)\) is a unitary Hecke character of
\(\mathfrak q\) times a constant depending on \(J,h\). Indeed the rule
\((\alpha)\mapsto\exp(ih\cdot\log\sigma(\alpha))\) on totally positive
principal ideals is well defined. Extend it to fractional ideals by
adjoining generators of the finite quotient one at a time and taking
the required roots in the circle. Different extensions differ by
narrow class characters. The radial twist is \((p/X)^{i\tau}\).
In the \(y\) coordinates the joint linear form is
\[
  h\cdot z+\tau s=b\cdot y,\qquad b_i=2\tau-h_i .
\]
In particular \(b\) runs through a fixed full lattice in three dimensions.
Omitting the radial twist would freeze a phase varying by order \(T\)
on the block.

For \(n\ge0\) put \(V_n(\theta)=\cos(n\theta)\). Thus \(V_0=1\) and
\[
 2V_n=U_n(\cos\theta)-U_{n-2}(\cos\theta)\quad(n\ge1),\qquad U_{-1}=0,
\]
where \(U_n\) is the character of the \(n\)-th symmetric power of
\(\mathrm{SU}(2)\). The differences keep the summands bounded even at
the endpoints. For \(k=(h,\tau,\mathbf n)\), \(\mathbf n\ge0\)
coordinatewise, and \(I\subset[0,\log 2]\), set
\[
 S_{J,k}(I)=
 \sum_{\substack{v,\ \mathfrak q\mid p,\ [\mathfrak q]^+=[J]^+\\ s\in I}}
 e^{i(h\cdot z+\tau s)}\prod_{i=1}^3 V_{n_i}(\theta_i).                \tag{2}
\]
All prime sums are within the block. Each involves at most eight
signed products of symmetric-power characters, with the same trace in
all factors.

## Matching an interval to each frequency

Write \(B=\lceil(\log X)^2\rceil\). Partition \((0,\log 2]\) into
\(B\) equal half-open intervals \(I_j\), with midpoints \(s_j\).
For \(r_i=(b_i^2+n_i^2)^{1/2}\) define
\[
 P_{J,m}(k)=\left(\frac{r_1r_2r_3}{|C_1C_2C_3|}\right)^2 .
\]
Choose fixed \(0<c<C\) so that \(|C_i|e^{y_i}\) lies strictly inside
\([c,C]\) on the support of \(W\) for \(-1\le s\le 2\).
Use the sets
\[
 \mathcal A_{J,m,j}=\left\{k:\ cT\le r_i\le CT\ (1\le i\le3),\
      |\log(P_{J,m}(k)/X)-s_j|\le 4/B\right\}.
\]

**Theorem (matched intervals).** For each fixed \(m\) one has
\[
 |H_m|^2\ll_{F,W,\xi,m}
    \mathcal E_m(X)+o(N^2),\qquad
 \mathcal E_m(X)=\sum_{J,j}\sum_{k\in\mathcal A_{J,m,j}}
                       |S_{J,k}(I_j)|^2 .                           \tag{3}
\]
In particular \(\mathcal E_m(X)=o(N^2)\) for every fixed \(m\)
implies relative natural density one for split ordinarity. In (3)
the terms with the same rational prime on both sides of the square
total \(O_{K,F,W,\xi,m}(NX/B)=o(N^2)\). It suffices to bound the
remaining signed sum from above by \(o(N^2)\).

To see why these intervals occur, extend each angle to the full circle.
In the variables \((y_i,\theta_i)\) the two derivatives of the phase
are \(C_i e^{y_i}(\cos\theta_i,-\sin\theta_i)\). At a stationary point
of the Fourier integral they equal \((b_i,\pm n_i)/T\). Thus
\[
 r_i=T|C_i|e^{y_i},\qquad
 \prod_i r_i=T^3|C_1C_2C_3|e^{s/2}=|C_1C_2C_3|\sqrt p .
\]
The Hessian in each pair has determinant \(-C_i^2 e^{2y_i}\),
including where the cosine vanishes. The radial relation is exact.

For each \(j\) multiply the periodized wave
\(\sum_{\lambda\in\Lambda}W(z+\lambda)
  \exp(iT\Phi(s\mathbf{1}/6-z-\lambda,\theta))\)
by a smooth cutoff equal to one on \(I_j\), supported in
\(|s-s_j|\le 1/B\), with derivatives of order \(d\) bounded by
\(O_d(B^d)\). Extend by periodicity in \(s\). Expand in the exponentials
in \(z,s\) and the cosine products in \(\theta\). Parseval bounds the
sum of squares of these coefficients by \(O(1/B)\) for each \(J,j\),
since the wave has modulus at most one and the squared norms of the
cosine products are at least \(1/8\) for probability Haar measure.

For truncation unfold the \(z\) integral to \(H\) and change variables
to \(y\). For any choice of signs in the cosines and \(|k|\le C' T\),
outside the displayed set the gradient of
\(\Phi-(b\cdot y+\sum_i\pm n_i\theta_i)/T\) has norm
\(\gg 1/B\) throughout the support. Otherwise all three radii divided
by \(T\) would agree with \(|C_i|e^{y_i}\) to within a sufficiently
small multiple of \(1/B\), and taking logarithms would put the mode
inside. For phase \(\psi\) so normalized integrate by parts with
\(\nabla\psi\cdot\nabla/(iT|\nabla\psi|^2)\).
Derivatives of order \(d\) of \(\nabla\psi/|\nabla\psi|^2\) are
\(O_d(B^{d+1})\), so \(L\) integrations cost \(O_L((B^2/T)^L)\).
For \(|k|>C'T\) with \(C'\) sufficiently large, normalizing by
\(|k|\) gives \(O_L((B/|k|)^L)\). There are no boundary terms.
Summing in six dimensions gives \(O_A(T^{-A})\) for any fixed \(A\)
by choosing \(L\) large. This also justifies evaluation at each prime.
Sum over the disjoint intervals and use Cauchy–Schwarz with the
coefficient square bound to get (3).

For each \(j\) the set has \(O(T^6/B)\) points. Indeed thicken by
bounded fundamental cells of the frequency lattice. The logarithmic
condition widens by \(O(1/T)\). In polar coordinates in each of the
three pairs \((b_i,n_i)\), fixing the first two radii restricts the
third to length \(O(T/B)\). This proves the count. The bounded
multiplicity of places and labels above \(p\) and \(|V_n|\le1\) give
the asserted diagonal estimate. Finally apply (1), first fixing \(R\)
and then sending it to infinity. A dyadic \(o(N)\) exceptional count
implies natural density zero by summing blocks up to the next dyadic
endpoint. Conversely, positive upper relative failure density forces
\(\mathcal E_m(X)\gg N^2\) on a subsequence for some fixed \(m\), by
the same argument and the finite pigeonhole principle.

The width can be changed. For \(B=\lceil(\log X)^D\rceil\), a bound
\(\mathcal E_m\ll NX(\log X)^A/B\) suffices as soon as \(D>A+1\).
Over the entire block and box a diagonal estimate \(O(NX)\) misses
the target by a logarithm. The counterexample below shows why that
loss matters.

### Only close pairs are needed

There is a version of the sufficient estimate involving only distinct
rational primes at distance \(O(X^{5/6}\log^3 X)\). Their unit angles
and all three trace angles must simultaneously agree to within
\(O(X^{-1/6}\log^3 X)\). The sum over these pairs retains a signed
kernel, so this is not a bound for their number.

Use integer coordinates for \(h,\tau\) in fixed bases, allow
\(\mathbf n\in\mathbb Z^3\) and retain the cosines in (2). For each
\(J,m,j\) let \(E\) be the set given by the conditions defining
\(\mathcal A_{J,m,j}\) in these six integer coordinates, with both signs
allowed. Put \(L=\lceil\log X\rceil\), \(M=\lfloor T/(BL)\rfloor\)
and let \(\rho\) be uniform probability on \([-M,M]^6\cap\mathbb Z^6\).
Replace the indicator by
\[
  \omega=\mathbf{1}_{E+([-LM,LM]^6\cap\mathbb Z^6)}*\rho^{*L}.
\]
It equals one on \(E\), is nonnegative, and has total mass \(O(X/B)\)
by the same volume argument, since the enlargement is \(O(T/B)\).
The resulting energy majorizes (3) and has the same diagonal bound.

Its kernel on two labels in the interval is the sum with weights
\(\omega(k)\) of the product of the summand in (2) at the first
label and its complex conjugate at the second. Expand each cosine
into exponentials. The kernel is an average of Fourier sums of
\(\omega\) at six circle coordinates. The first three are the
differences of the two unit coordinates and of \(s/4\), in turns
dual to the chosen indices. The other three are signed sums or
differences of the corresponding trace angles divided by \(2\pi\).
If any coordinate has distance \(d\) from zero, the geometric sum
for the corresponding factor of \(\rho\) bounds the Fourier sum by
\[
                O(X/B)\min(1,1/(2(2M+1)d))^L .
\]
For \(d\ge 100/M\) this is \(o(1)\) uniformly. A sum of two angles
in \([0,\pi]\) is at least as far from \(2\pi\mathbb Z\) as their
difference. Thus pairs outside the stated neighborhood contribute
\(o(N^2)\) in total, since \(1/M\ll\log^3 X/T\) and each pair occurs
in at most one interval for its class. Only the signed contribution
of the close pairs with \(p\ne p'\) remains to be bounded from above
by \(o(N^2)\). A positive upper failure density forces it to be
\(\gg N^2\) for some fixed harmonic on a subsequence.

## Three frequencies from the trace quotient

Here is a different way to average. For a fixed sign vector
\(\epsilon\in\{\pm1\}^3\), take a smooth product cutoff \(0\le g\le1\)
supported in \(\delta<\epsilon_i x_i<2-\delta\) for each \(i\).
On its support put
\[
 w_i=y_i+\log |x_i|,\qquad
 u=\sum_i w_i=\log\frac{|N_F(a_v)|}{p\sqrt X}.
\]
Thus \(w\bmod\Lambda\) records the absolute embeddings of \(a_v/\alpha\)
up to a common scale. This quotient lies in \(J\) exactly on a failure.
Choose a smooth compact radial cutoff equal to one on the possible
\(u\)'s and supported inside a period of length \(L\). Take
\(\nu=h+t\mathbf{1}\) with \(h\) as before and \(t\in(2\pi/L)\mathbb Z\).
Define
\[
 Q_{J,g}(\nu)=\sum_{\substack{v,\ \mathfrak q\mid p\\ [\mathfrak q]^+=[J]^+}}
   e^{-ih\cdot z}(p/X)^{it/2}\,g(x)\prod_i |x_i|^{i\nu_i}.           \tag{4}
\]
Terms off the support are zero. The summand equals \(g(x)e^{i\nu\cdot w}\).
In particular both the angular and radial twists are tied to the
exponents on the traces.

**Proposition (trace quotient).** Assume that the upper proportion
of places with some \(|x_i|\le\eta\) or \(|x_i|\ge2-\eta\) tends to
zero as \(\eta\downarrow0\). For split ordinarity of relative density
one it suffices that, for every such fixed \(g,J\) and fixed \(0<c<C\),
\[
 \sum_{\substack{\nu\\ cT\le|\nu_i|\le CT\ (1\le i\le3)}}
                  |Q_{J,g}(\nu)|^2=o(N^2).                        \tag{5}
\]
One may take any sufficiently large fixed period for each cutoff.
In particular a uniform bound \(O(X^{3/4-\varepsilon})\) in these
ranges for some \(\varepsilon>0\) would suffice. The boundary
assumption follows from the [pairwise Sato–Tate result](CM_NEWTON_SATO_TATE_COFACTOR_BULK.md)
for \(K\) totally real with full geometric endomorphism algebra \(F\)
and all endomorphisms defined over \(K\).

Indeed, use the partition of unity \(W\) now on
\(w-u\mathbf{1}/3\), periodizing in its unit translates. These amount to
changing the totally positive generator by a unit. The phase before
periodization is
\[
             T\sum_i (C_i/2)\epsilon_i e^{w_i}.
\]
This choice of lifts is allowed to depend on the trace. All lifts
still detect a failed label, and on the fixed support they are balanced.
Multiply by the radial cutoff and take Fourier series in the unit torus
and \(u\). Parseval gives bounded coefficient square sum. After unfolding,
every component of the gradient divided by \(T\) has absolute value
bounded above and bounded away from zero on the compact support.
As in (3), integration by parts discards all but a box as in (5)
with arbitrarily small power error. There are \(O(T^3)=O(\sqrt X)\)
frequencies. Thus (5) gives \(o(N)\) for every fixed harmonic weighted
by \(g\). Apply (1) with these weights, using the same lifts for
every harmonic. Choose the cutoffs equal to one on
\(2\delta\le\epsilon_i x_i\le2-2\delta\), sum over signs and let
\(\delta\downarrow0\). This proves the proposition.

To express (4) literally in symmetric powers, write \(g=\prod g_i\).
The one-coordinate coefficients are
\[
 d_{i,n}(\nu_i)=\frac{2}{\pi}\int_0^\pi
  g_i(2\cos\theta)|2\cos\theta|^{i\nu_i}
               \sin\theta\sin((n+1)\theta)\,d\theta.
\]
Sum the product of these coefficients against the prime sums with
\(\prod U_{n_i}\) and the two twists in (4), then square the result.
Orthogonality bounds the coefficient square sum uniformly. On the
support, \(|\tan\theta|\) is bounded above and away from zero.
For modes in (5) the phases have derivatives
\(-\nu_i\tan\theta\pm(n+1)\), so outside
\(c'T\le n+1\le C'T\) repeated integration by parts gives
\(O_A((T+n+1)^{-A})\). The bound \(|U_n|\le n+1\) justifies uniform
truncation with arbitrary power saving, also after summing over \(\nu\).
This identifies the signed combinations in (5) entirely inside the
critical range. Applying Cauchy–Schwarz separately to each inner sum
would return to a six-dimensional second moment.

## A full mean square with the diagonal main term and one failure everywhere

Use one local trace at each sufficiently large split rational prime,
and let \(N\) count these primes in the block. Fix any basis of the
angular frequency lattice and use its two integer indices and the
integer radial index for \((h,\tau)\). Let \(\mathcal B\) be any
fixed bounded axis-parallel box of positive volume in
\(\mathbb R^3\times[0,\infty)^3\). Use these three integer indices
and the three indices \(n_i+1\) for membership in \(T\mathcal B\).
Let \(N_J\) count **labels** in class \(J\) in the block. Denote by
\(S^U_{J,k}\) the full-block version of (2) with \(U_{n_i}\) in
place of \(V_{n_i}\).

**Theorem (full boxes).** Prescribe one failed label per prime
and a countable family of weights of modulus at most one including the
constant one. There is one sequence of traces of simple prime-field
RM threefolds with exactly those failures such that, for every \(J,\mathcal B\),
\[
 \sum_{k\in T\mathcal B}|S^U_{J,k}|^2
   = \operatorname{vol}(\mathcal B) T^6 N_J + o(N T^6).            \tag{6}
\]
For the cosine sums (2) over the whole block, using indices \(n_i\)
in the box, the same formula holds with main term divided by 8.
The sequence simultaneously satisfies the
[low-degree square-root bounds](CM_NEWTON_SPLIT_MOMENT_MATCHING.md#one-deterministic-sequence-of-local-traces)
with \(D_p=1\) for the prescribed weights, possibly with a smaller
degree constant.
In contrast, for some fixed \(m\) its matched energy in (3) is
\(\gg N^2\) along a subsequence. With cutoffs covering the bulk, some
sum in (5) is also \(\gg N^2\) along a subsequence.

The last assertions follow from (1) and the proofs of (3) and (5).
For (5), the low-degree bounds imply weak convergence to the product
semicircle law on the blocks, by partial summation and polynomial
approximation, so fixed cutoffs can retain at least half the primes.
The estimates in (6) concern genuine joint modes, including all three
coefficient labels with the **same** trace at a prime. We give the
construction because diagonal-sized bounds for the whole family could
otherwise seem to supply the missing cancellation.

### Sampling measures with controlled masses

Let \(\mu\) be the product semicircle law, with one-coordinate density
\(\sqrt{4-x^2}/(2\pi)\). Take the nonzero normalized lattice traces
from the prescribed prime ideal, retaining only points at distance
at least \(1/T\) from every face of the cube. They are still an
\(O(1/T)\)-net by moving targets inside first and applying the
[one-failure lattice construction](CM_NEWTON_SPLIT_TRACE_FOURIER_CRITERION.md#sharp-spatial-scale-and-locally-realizable-data).
They are separated by \(\gg1/T\), since a nonzero trace difference
has absolute norm at least \(p\) before normalization. The same
construction gives the stated simple local realizations.

Assign each node the \(\mu\)-mass \(w_a\) of its nearest-point cell
with ties broken measurably. There are probability weights
\(\nu_p(a)\le 2w_a\) giving exact moments of individual degrees
up to \(c_0\sqrt T\). To see this, the weighted oscillation estimate
in the [positive quadrature proof](CM_NEWTON_SPLIT_MOMENT_MATCHING.md#exact-moments-at-one-split-prime)
applies to the nearest-node map \(P_0\). Its angular displacement is
\(O(T^{-1/2})\), so for \(c_0\) small and any real polynomial \(f\)
in these degrees,
\[
 \int|f-f\circ P_0|\,d\mu\le\tfrac14\int|f|\,d\mu.
\]
Hence \(|\int f\,d\mu-\sum w_a f(x(a))|\le
\tfrac13\sum w_a|f(x(a))|\). This last right side is the support
function of the possible moment corrections \(|\Delta w_a|\le w_a/3\).
Finite-dimensional separation gives the desired weights, and the
constant moment gives their sum.

Write \(D(\theta)=\prod_i(\sin\theta_i)^{-1}\). At a node each
\(\sin\theta_i\gg T^{-1/2}\), and everywhere in its cell the respective
sines are at most a constant times those at the node, by the cell
diameter. In particular
\[
 \nu_p(a)D(\theta(a))\ll T^{-3},\qquad
 D^2\ll T^3,\qquad \mathbb E_{\nu_p}D^2=8+o(1).                    \tag{7}
\]
For the last equality the exact moments give weak convergence. The
contribution near the faces is uniformly small in the limit since
the cell comparison bounds it by a constant times the integral of
\(D^2\,d\mu=(2/\pi)^3d\theta\) over the enlarged boundary region.
The total integral is 8. All estimates are uniform in the block.

Sample independently with these laws. The exponential-moment proof
of the cited low-degree bounds applies unchanged. The squared characters
are exact through half the degree cutoff, and the failure probability
after taking the first \(\log_2 X\) weights and all prefixes and allowed
degrees is summable on dyadic blocks.

### How close can two ideal angles be?

Let \(u_{\mathfrak q}\in(\mathbb R/\mathbb Z)^3\) denote the angular
coordinates and \(s/4\) paired with the three integer indices. Write
\(\|\cdot\|\) for circle distance to zero in one coordinate and put
\[
 P_{\mathfrak q\mathfrak r}
   =\prod_{i=1}^3(1+T\|u_{\mathfrak q,i}-u_{\mathfrak r,i}\|)^{-6}.
\]
Within a fixed class two estimates suffice:
\[
 \sup_{\mathfrak q}\sum_{\mathfrak r} P_{\mathfrak q\mathfrak r}=o(T^3),
 \qquad
 \sum_p\sum_{\substack{\mathfrak q\ne\mathfrak r\\
                        \mathfrak q,\mathfrak r\mid p}}
 P_{\mathfrak q\mathfrak r}=o(N).                                 \tag{8}
\]

For the first, any cube of side \(1/T\) in these coordinates contains
\(o(T^3)\) labels uniformly. Choose lifts in bounded fundamental
regions. The generators lie in the fixed lattice \(J^{-1}\), in
boundedly many boxes of side \(O(T)\), since their real sizes are
\(\asymp T^2\). For any fixed finite list of split rational primes
\(\ell\), exclude one sublattice \(\mathfrak l J^{-1}\) of index
\(\ell\) for each, where \(\mathfrak l\mid\ell\). Large prime ideals
\((\alpha)J\) avoid all these divisibilities. By the Chinese remainder
theorem and counting cells of the fixed common sublattice, the upper
bound is \(O_F(T^3\prod_\ell(1-1/\ell))+O_{\rm list,F}(T^2)\),
with representatives fixed. The product tends to zero by positive
density of split primes and partial summation. Sum the decaying
weights over the cubes.

For the second, pairs at distance greater than \(T^{-1+\gamma}\)
in any coordinate contribute \(O(NT^{-6\gamma})\). Take
\(0<\gamma<1/3\). For a closer pair choose lifts giving generators
\(\alpha,\alpha+d\in J^{-1}\) of sizes \(O(T^2)\), with
\(0\ne d=O(T^{1+\gamma})\) in all embeddings. There are
\(O(T^{3+3\gamma})\) possible \(d\)'s. They satisfy
\[
                    N_F(\alpha+d)-N_F(\alpha)=0.                  \tag{9}
\]
For each \(d\) there are \(O(T^{2+o(1)})\) possible \(\alpha\)'s,
uniformly. Here are details of this quadratic count.

In a fixed integral basis of the lattice, clear fixed denominators.
The quadratic part of (9) is nonsingular, since in embedding
coordinates it is \(\sum_i d_i\alpha_j\alpha_k\), with \(j,k\)
the two other indices, and its matrix determinant is a nonzero
constant times \(N_F(d)\). Choose from a fixed finite set a rational
linear change making the first and second leading principal minors
nonzero. Indeed the product of those minors and the change-of-basis
determinant is a nonzero polynomial in the matrix entries of bounded
degree, so it cannot vanish on a sufficiently large fixed integer
grid. Clear the bounded denominators of the new coordinates as well.

Fix the third integer coordinate \(z'\) in \(O(T^2)\) ways. Completing
squares in the first two variables and clearing denominators maps
solutions injectively to
\[
                  U^2-D'V^2=M(z'),\qquad D'\ne0,
\]
with integral coefficients and all quantities bounded by fixed powers
of \(T\). The leading quadratic coefficient of \(M\) is nonzero by the
Schur complement of the binary block. At its at most two zeros, the
original binary equation has \(O(T^2)\) solutions by fixing one variable.
For nonzero \(M\) and square \(D'\) factor the difference of squares.
Otherwise the element \(U+V\sqrt{D'}\) in the maximal quadratic order
has absolute norm \(|M|\). At most the divisor count of \(|M|\) ideals
have that norm, by prime ideal factorization. Each has \(O(\log T)\)
such generators. In the imaginary case the unit group has bounded size.
In the real case both embeddings of a generator are polynomially bounded
above and bounded below by an inverse power, and successive distinct
absolute unit sizes have a uniform ratio greater than one by the
integral trace and norm \(\pm1\). These counts are \(T^{o(1)}\) by the
divisor bound. This proves the claimed estimate and gives at most
\(T^{5+3\gamma+o(1)}=o(N)\) close pairs, proving (8).

### The second moment

First use a product of smooth compactly supported frequency weights,
evaluated at the indices divided by \(T\). Use even weights on the
three symmetric-power indices \(n_i+1\). Divide the second moment
by \(T^6\). The resulting kernel between two labels is bounded by
a constant times
\[
 P_{\mathfrak q\mathfrak r} D(\theta_p)D(\theta_{p'})
       \prod_i (1+T|\theta_{p,i}-\theta_{p',i}|)^{-6},             \tag{10}
\]
where \(p,p'\) lie under the labels. Indeed the normalized full
integer Fourier sum of a smooth weight is \(O((1+T\|t\|)^{-6})\)
by six finite differences. For a trace factor, extend the product
of the two sines evenly in the positive integer index, with zero
term zero. The cosine difference formula gives both a difference and
a sum of angles. On \([0,\pi]\) the latter is at least as far from
\(2\pi\mathbb Z\) as the former.

For \(p\ne p'\), condition on \(\theta_p\). By (7), the expectation
over \(\theta_{p'}\) of its \(D\) times the decay product is
\(O(T^{-3})\). Each angular cube of side \(1/T\) has boundedly many
nodes by separation in \(x\) and the Lipschitz bound for cosine.
The decay is summable over these cubes. The remaining \(D\) has
bounded expectation. Thus the sum of (10) over distinct rational
primes has expectation \(o(N)\) by the first part of (8).
For distinct labels over the same \(p\), use the bounded expectation
of \(D^2\) and the second part of (8), again obtaining \(o(N)\).

For identical labels the three ordinary Fourier factors tend to the
integrals of their weights. A trace factor with weight \(f\) equals
\[
 \frac{1}{T}\sum_{\ell\ge1} f(\ell/T)
       \frac{\sin^2(\ell\theta)}{\sin^2\theta}
   =\frac{1}{\sin^2\theta}\left(\frac12\int_0^\infty f(t)\,dt+o(1)\right)
\]
uniformly on the nodes by \(T\sin\theta\gg\sqrt T\) and the same
Fourier estimate. If \(b_J(p)\) counts the labels of class \(J\)
above \(p\), then
\[
              \sum_p b_J(p)D(\theta_p)^2=8N_J+o(N)
\]
with probability tending to one, with a deterministic error tolerance
tending to zero after division by \(N\). Indeed (7) gives the mean
and a variance \(O(NT^3)=o(N^2)\) by independence and \(D^2\ll T^3\).
The factor 8 cancels the three halves.

By Markov's inequality the sum of the common majorant (10) over
unequal labels is \(o(N)\) with probability tending to one, also with
some deterministic vanishing relative tolerance. Select a successful
assignment on each large block satisfying both bounds for all classes
and the low-degree conditions. These events do not involve the choice
of smooth weights. Thus one assignment works for every fixed product
of such weights. Approximate a rectangular box from above and below
by nonnegative smooth products, using even extensions for the positive
indices. Positivity of the squared sums and \(N_J\le3N\) yield (6).

For (2) use the same even weights in \(n_i\) and initially give
index zero half weight in each cosine variable. The even extension
now gives a sum of the two cosine kernels. Bound (10) still applies
since \(D\ge1\). On the diagonal each trace factor contributes half
the integral on the positive half-line, with no sine denominator.
This gives the factor \(1/8\). The weighted mass of a coordinate
plane \(n_i=0\) in any bounded rescaled box is \(o(NT^6)\) before
normalization, by majorizing it with a smooth strip of arbitrarily
small fixed width in the rescaled coordinates. Restoring full weight
there costs at most a factor 8 on this negligible mass. This proves
the cosine assertion for the same assignment.

## Scope of the arithmetic input

[Wang and Zhang, Theorems 1.1–1.3, 1.8 and §4](https://arxiv.org/pdf/2503.21111v2)
give positive density under their respective base, endomorphism and
splitting hypotheses. For example, Theorem 1.3 assumes absolute
simplicity, a base-defined field of degree the dimension, exclusion
of type IV and a joint splitting witness. In degree three its inert
case makes a failed label force \(p^3\mid N_F(a_v)\), hence \(a_v=0\)
for large \(p\). A split label gives only \(p\mid N_F(a_v)\).

For comparison, [Khale et al., §1.1 and Theorem 1.1](https://arxiv.org/pdf/2008.09677v3)
use narrow ideal classes and Hecke angles. Their prime count in
shrinking sectors and short intervals assumes a Galois field of degree
\(d\) and exponents below \(2/(5d)\), without these trace factors.
[Thorner, Theorem 2.1 and §6](https://arxiv.org/html/2404.06482v2#S6.SS1)
treats a pair of symmetric powers in the joint Hilbert modular setting.
For a conditional comparison, [Bucur, Fité and Kedlaya, Conjecture 2.4
and Proposition 2.5](https://arxiv.org/pdf/2002.08807v2) give an
untwisted prime-sum estimate under analytic continuation, a functional
equation and GRH for the character. The error carries the representation
dimension, which for three indices of size \(T\) is already
\(\prod(n_i+1)\asymp\sqrt X\). This estimate supplies neither the
matched off-diagonal bound nor the signed averages in (5).

The remaining question is whether the compatible Frobenius traces of
a fixed threefold prevent the concentration detected by (3) or (5).
Both tests are sufficient. Neither is asserted necessary for density
one. The sequence proving (6) consists of local isogeny classes and
makes no assertion about global realization.
