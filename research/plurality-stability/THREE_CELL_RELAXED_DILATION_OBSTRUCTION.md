# Scalar anchors and affine stability do not give the dilation cap

For every \(r\in[.90,.91]\) there is a real three-component
Gaussian \(L^2\) function \(F\) with \(\sum_i F_i=1\),
\(\int F_i\,d\gamma_2=1/3\), and \(\sum_i\|F_i\|_2^2=1\)
with the following properties. Its formal scalar stability
and correlation slope tie the centered simplex at \(r\).
It satisfies every strict scalar anchor away from \(r\),
the full [affine Hermite equalities](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md) (AH2)–(AH4), the first
extra-coordinate affine Gram test, and the balanced affine
ordinary second-variation test. Nevertheless the dilation
probe from (DC6) is greater than \(2.28\cdot10^{-6}\).
This is an obstruction to combining only these spectral and
affine restrictions into the small dilation cap. A second construction below also satisfies every weighted norm
identity of degree at most two and has dilation energy above
\(2\cdot10^{-7}\). Both functions belong to the relaxed Hermite
problem. The second fails the quartic radial norm identity.

## A finite reweighting with all scalar anchors

Let \(f_i=1_{T_i}\) for the labeled centered simplex, let
\(f_{i,n}=\Pi_n f_i\), and denote its joint degree weights by
\(W_n=\sum_i\|f_{i,n}\|_2^2\).
Use \(\varepsilon=10^{-5}\), and define \(c_n=c_n(r)\) by
\[
 -\sum_n c_n s^n=s^2(r^2-s^2)^2(1-s^2)+10^{-3}s(r-s)^2(1-s).
\]
Its support is contained in \(\{1,2,3,4,6,8\}\). The strict
centroid deficit is \(W_1(T)-W_1(F)=10^{-3}\varepsilon r^2\).
Set \(\alpha_n=\sqrt{1+\varepsilon c_n/W_n}\) on this support,
and \(\alpha_n=1\) elsewhere. The check below verifies the
positive radicands. Put \(F_i=\sum_n\alpha_n f_{i,n}\).
The mass and label-sum identities are inherited from \(T\).
The full Parseval norm is unchanged because \(\sum_n c_n=0\).
At every scalar \(0<s<1\), the formal stability deficit is
exactly
\[
           S_s(T)-\sum_i\langle F_i,T_s F_i\rangle
                =\varepsilon\bigl[s^2(r^2-s^2)^2(1-s^2)+10^{-3}s(r-s)^2(1-s)\bigr].
                                                               \tag{RW1}
\]
In particular it vanishes together with its first derivative at
the selected \(r\), and is strictly positive elsewhere.

To evaluate the even weights exactly, write \(t=|x|^2/2\).
The normalized polar Hermite basis has radial part
\[
 (-1)^k\sqrt{k!/(k+\ell)!}\,t^{\ell/2}L_k^\ell(t),
 \qquad n=2k+\ell,\quad \ell\ge0,
\]
multiplying \(e^{\pm i\ell\theta}\) for positive \(\ell\).
This is the standard two-dimensional Laguerre decomposition,
obtained by applying the two circular creation operators,
or directly by checking the Hermite eigenvalue and the
Laguerre orthogonality identity. Its integral against
\(e^{-t}dt\) is
\[
 (-1)^k \sqrt{k!/(k+\ell)!}\,
               \Gamma(1+\ell/2)\,(\ell/2)_k/k! .
\]
This follows from the Rodrigues formula and \(k\)
integrations by parts, with convergent endpoint terms.
The angular Fourier coefficient of a width-one-third sector
has modulus \(|\sin(\ell\pi/3)|/(\pi\ell)\). Thus for positive
even \(n\),
\[
 W_n=\frac{9}{2\pi^2}
       \sum_{\substack{0<\ell\le n,\ \ell\ {\rm even}\\3\nmid\ell}}
       \frac{k!}{(k+\ell)!}
       \frac{[(\ell/2)!(\ell/2)_k/k!]^2}{\ell^2}.
                                                               \tag{RW2}
\]
The three labels and the two angular signs have already been
counted. Modes with \(\ell=0\) have vanishing radial integral
when \(n>0\). All needed \(W_n\) are therefore rational
multiples of \(\pi^{-2}\).

## Exact affine equalities and positive Gram tests

Write \(v=T_{\sqrt r}F\), and use the operators
\(P_B,\Delta_B,B_X,C_X\) in (AH1).
Define the formal local and kernel matrices by the two
pairings in (AH1). All their entries are finite.

For the simplex itself the equalities (AH2)–(AH4) hold at
every correlation by stationary score calibration, independently
of global maximality. For (AH2) the coefficient of each
\(s^{n+1}\) concerns the single degree pair \((n,n+2)\).
It therefore vanishes separately by uniqueness of the analytic
power series. In (AH3) reindex the second term to group both
summands for the same input degree pair \((n,n+1)\), with
common weight \(s^{n+1/2}\). Dividing by \(\sqrt s\)
again proves each coefficient vanishes. Multiplying both
input degrees by the corresponding \(\alpha\)'s preserves
every equality separately. Thus all the affine symmetry
constraints hold exactly for the reweighted \(F\).

The dihedral \(D_3\) action still intertwines the physical
variables and the three labels of \(F\). Under conjugation
on matrices, scalar dilation, skew rotation and symmetric
traceless shears are inequivalent real irreducible
representations. Invariant symmetric forms therefore
have no cross terms among those three pieces: this also
follows directly by averaging over the \(120^\circ\)
rotation and one reflection. Skew rotation has zero flux.
The dilation flux vanishes, since it vanishes for \(T\)
and is multiplied by \(\alpha_2\). Shear flux is multiplied
by \(\alpha_2\), and the degree-one moment matrix remains invertible on the centered label plane.
Hence the ordinary balanced affine speeds split into
dilation, rotation and the two translation-corrected shears,
with the correction for a shear multiplied by \(\alpha_2/\alpha_1\).
For the first extra-coordinate form the translations have
zero rows by the exact equality (AH3), so it suffices to
use the linear dilation, rotation and shear fields.

Rotation is immediate: its formal \(A\) and \(K\)
coincide. For dilation, conicality of \(T\) gives
\(\Delta f_{n+2}=-n f_n\), from \(x\cdot\nabla f=0\)
in distributions. The formal dilation and kernel energies
of \(F\) are consequently
\[
 A_b=\sum_{n\ge1} r^n n^2 W_n
         (\alpha_n-\alpha_{n+2})(\alpha_n-r^2\alpha_{n+2}),
 \qquad
 X_b=\sum_{n\ge1}r^n n^2 W_n(\alpha_n-\alpha_{n+2})^2 .
                                                               \tag{RW3}
\]
Only altered degrees and their degree-two predecessors contribute. The directed check verifies
\(A_b>2.28\cdot10^{-6}\) and \(A_b-X_b>0\)
throughout the band. The first extra-coordinate dilation
test follows since \(X_b\ge0\). The \(A_b\) in RW3
coincides with the formal DC6 volume probe, by the
algebra of (AH1) and Gaussian integration by parts.
The latter identity needs only the indicated integrability
for the volume side, including for this \(F\).

For shear, normalize the symmetric traceless matrix \(B\)
by \(\|B\|_F=1\). On the simplex ray with direction \(u_e\)
and static normal \(n_e\) the linear speed is
\(t\,b_e\), with \(b_e=n_e\cdot B u_e\). The three
\(b_e\)'s sum to zero and \(\sum b_e^2=3/4\).
The volume-fixing translation \(w\) satisfies
\(w\cdot n_e=-b_e\sqrt{2/\pi}\), and \(|w|=1/\sqrt\pi\).
The squared unweighted norm of the balanced shear is
\[
 V_0=\tfrac34\,(\phi(0)/2)(1-2/\pi).
\]
Its unweighted rotation projection is zero by \(\sum b_e=0\).
The simplex gap (S37) therefore gives ordinary affine
shear margin at least \(\kappa_3(r)V_0\).
The first extra-coordinate gap (G17), as applied to
the simplex with its translation identity and its balanced
gap, gives margin at least \((1-r)(r\ell/h)V_0\) for the
uncorrected shear, where \(\ell=3\phi(0)/2\) and
\(a_e\ge r\ell/h\) by (S15).
The squared unweighted distance of the uncorrected shear
to translations is \(V_0\), since \(w\) realizes the
unweighted Gaussian mean subtraction on each ray.

The perturbation of both margins is explicit. Write
\(v_0=T_{\sqrt r}f\) and \(\delta v=v-v_0\).
The checker gives
\[
    \|N v_0\|<\sqrt8,\qquad
    \Big(\sum_j\|\partial_j v_0\|^2\Big)^{1/2}<\sqrt2,
    \qquad \|N\delta v\|<70\varepsilon,\qquad
    |\alpha_2/\alpha_1-1|<7\varepsilon .
\]
For unit Frobenius \(B\), both \(P_B\) and \(\Delta_B\)
are bounded in norm on each chaos by its number, so
the first and third inequalities bound both operators.
The same estimates bound a directional derivative by
its direction length times the displayed gradient bound;
on \(\delta v\) one may use \(\|N\delta v\|\).
These inequalities follow from the creation and
annihilation bounds following (AH1). The checker uses
the exact scalar derivatives of the simplex value (D0)
for the first two bounds, and the finite altered
degrees for the latter two.

For the ordinary test on \(B+w\), form
\(p_0=B_{B+w}v_0\) and \(q_0=(C_{B+w}-B_{B+w})v_0\).
For the perturbed \(F\) replace \(w\) by \((\alpha_2/\alpha_1)w\)
and \(v_0\) by \(v\).
The absolute change of \(\langle p_0,q_0\rangle\)
is bounded by
\(\|\delta p\|\|q_0\|+\|p_0\|\|\delta q\|
   +\|\delta p\|\|\delta q\|\).
For the extra-coordinate form use \(w=0\) and
\(q_0=(C_B-rB_B)v_0\).
The checker evaluates these bounds, retaining the small
coefficients of the differences \(C_X-B_X\) and
\(C_X-rB_X\).
The base ordinary and extra-coordinate margins exceed
\(.00418\) and \(.00604\), respectively, while the
corresponding errors are below \(.002724\) and \(.001673\).
This proves all the stated affine matrix restrictions,
with the balance condition for the ordinary form.

## An ordinary-label identity that rejects the witness

Every ordinary partition has \(\sum_i f_i^2=1\)
pointwise, so in particular
\[
         \sum_i\int (|x|^2/2-1)f_i^2\,d\gamma_2=0 .
\]
The corresponding moment for \(F\) is
\[
          \sum_{n\ge1} n W_n \alpha_n(\alpha_n-\alpha_{n+2})
                   \ \in\ (-7.1,-6.4)\cdot10^{-6}.           \tag{RW4}
\]
Indeed multiplication by \(|x|^2/2-1\) is
\(N+(\Delta+\Delta^*)/2\) in the planar Hermite basis.
Subtract the zero value at \(f\) before expanding.
Only finitely many changed pairings remain, and the
same conical recurrence gives (RW4).
The checker verifies its strict sign on the band.
Thus this particular formal obstacle is removed by a
weighted pointwise norm condition, which is not a
consequence of the ordinary unweighted Parseval mass
and the affine tests above.

## The affine witness can satisfy quadratic weighted Parseval

Use the notation of the preceding reweighted witness
(RW1)–(RW4), including the exact conical Hermite coefficients
and the affine tests (AH1)–(AH4).
For \(r\in[.90,.91]\) set \(\epsilon=3\cdot10^{-7}\)
and replace the scalar deficit by
\[
 -\epsilon\sum_n c_n s^n
 =\epsilon \left[(s^2+\tau s^5)(r^2-s^2)^2(1-s^2)
                    +10^{-3}s(r-s)^2(1-s)\right].
                                                               \tag{RW5}
\]
The parameter \(\tau\) is selected in \([7,8]\) as below.
Set \(\alpha_n=\sqrt{1+\epsilon c_n/W_n}\) on the altered
degrees and one elsewhere, and \(F_i=\sum_n\alpha_n f_{i,n}\).
Every anchor \(0<s<1\) except \(r\) is strict, and the
value and slope tie at \(r\). Parseval equality is exact
at \(s=1\). The first degree has strictly smaller weight
than that of the simplex, since its change is
\(-10^{-3}\epsilon r^2\). The centroid matrix retains full rank.

The normalized Laguerre formula (RW2) for \(W_n\) uses the
same radial factor for odd \(n\), with positive odd \(\ell\)
and
\[
 \Gamma(1+\ell/2)^2
    =\pi\left(\frac{(2m)!}{4^m m!}\right)^2,\qquad
                         m=(\ell+1)/2 .
\]
Thus odd weights are rational multiples of \(\pi^{-1}\).
All radicands in the reweighting are strictly positive.
The same simplex coefficient argument proves every exact
affine equality for the new weights. Symmetry still splits
the affine forms into scalar dilation, rotations and shears.
The balancing translation for the shear is now multiplied
by \(\alpha_2/\alpha_1\).
The checker bounds its relative change by \(7\cdot10^{-5}\)
and the head perturbation's number norm by \(70\cdot10^{-5}\).
The unaltered ordinary and first-extra-coordinate shear
margins from the previous witness therefore absorb the
perturbations in exactly the same way. Dilation is balanced;
the checker verifies \(A_b-X_b>0\). Rotation and translation
blocks are as before. The Gaussian-preserving dilation flow in the
[shared affine test](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md)
also has strictly negative stability gain at sufficiently small
nonzero times for each witness. Its first derivative at zero
vanishes by the mean-zero auxiliary coordinate. If \(V\) is
its generator, then \(VF=y\mathsf D_b F\) and skew adjointness
in Gaussian measure gives
\[
  \left.\frac{d^2}{dh^2}S_r(F\circ\Phi_h)\right|_{h=0}
     =2\langle VF,T_r VF\rangle-2\langle VF,V T_rF\rangle
     =-2(A_b-rX_b)<0 .
\]
The conical component \(1_T\) is invariant under the flow.
Both derivatives on the polynomial difference can be taken
in Gaussian \(L^2\), since the generator and its square take
polynomials to polynomials and the flow is measure preserving.
This sign gives no bound at arbitrary finite times.

Write \(t=|x|^2/2\). The quadratic weighted Parseval
residual is the finite sum
\[
 {\cal R}(\tau)=\mathbb E[(t-1)|F|^2]
        =\sum_{n\ge1} n W_n \alpha_n(\alpha_n-\alpha_{n+2}).
\]
Its signs at \(7,8\) are respectively negative and positive
on each full rate slab of the directed check. For every fixed
\(r\), continuity gives at least one \(\tau\) with
\({\cal R}(\tau)=0\). The check may narrow the parameter
bracket while preserving those endpoint signs on a whole
slab. It checks all parameters in the retained bracket, so
the dilation and stability conclusions require neither a
unique root nor a numerically exact root. By \(D_3\) symmetry
the full quadratic tensor moment
\(\mathbb E[(xx^{\mathsf T}-I)|F|^2]\) is scalar and has
the same vanishing trace. This also applies to the linear
weighted norm conditions, since there is no nonzero vector
invariant under rotation by \(120^\circ\).

The fourth-degree radial weighted condition still fails.
For \(L_2(t)=1-2t+t^2/2\), the formal norm residual is
\[
\begin{split}
 \mathbb E[L_2(t)|F|^2]
  ={}&\sum_n(\alpha_n^2-1)
     \left[\frac{n(n-1)}2 W_n
                      +\frac{(n-2)^2}4W_{n-2}\right]\\
     &-\sum_n n^2W_n(\alpha_n\alpha_{n+2}-1)
                   +\frac14\sum_n n(n+2)W_n
                                            (\alpha_n\alpha_{n+4}-1).
\end{split}                                                     \tag{RW6}
\]
Take terms \(W_{n-2}=0\) when \(n<2\).
To verify this identity, multiplication by \(t\) is
\(N+1+(\Delta+\Delta^*)/2\).
The diagonal of its square consists of \((n+1)^2\)
and the two round trips via \(\Delta,\Delta^*\).
Use
\(\|\Delta f_n\|^2=(n-2)^2W_{n-2}\) and
\(\|\Delta^* f_n\|^2=\|\Delta f_n\|^2+(4n+4)W_n\).
The two-hop off-diagonal blocks of \(L_2(t)\) are
\(n\Delta/2\) and \(\Delta^2/8\), mapping down from
degrees \(n+2\) and \(n+4\), respectively.
Pairing the two orders and using
\(\Delta f_{n+2}=-n f_n\) gives the two off-diagonal
terms above. Subtract the ordinary simplex value
before expanding, so only finitely many altered terms
occur. Every ordinary partition has zero residual,
because \(|F|^2=1\) and \(t\) has unit exponential law.
The checker certifies the strict negative sign on the
entire retained rate and parameter cover.

Thus even enforcing the quadratic weighted norm
identities alongside every scalar anchor and the affine
tests does not give the optimized dilation cap. The
quartic radial norm identity is one explicit ordinary
constraint still missing from this enlarged relaxation.
The witness is a Gaussian \(L^2\) perturbation of the simplex by
a finite Hermite polynomial. An estimate for actual contact
maximizers must impose further spatial assignment or maximality
constraints.

## Score tests and non-affine stationarity reject both witnesses

Use the cubic stream function \(p=t^{3/2}\sin(3\theta)\) with
\(t=|x|^2/2\), and place label \(0\) on the reference sector
centered at angle zero. The [Gaussian stream identity and
score Gram](THREE_CELL_DILATION_SHARED_AFFINE_TEST.md) give
necessary conditions that use the same coefficient profiles.
The directed bounds are
\[
\begin{array}{c|c|c}
  &\mathcal K_p(F)&\text{contact score}\\ \hline
  \text{RW1}&<-2\cdot10^{-6}
      &T_r F_0(\sqrt{13/2},0)>1+9\cdot10^{-6}\\
  \text{RW5}&<-2\cdot10^{-7}
      &T_r F_0(\sqrt8\,(\cos(5\pi/6),\sin(5\pi/6)))<-10^{-6}.
\end{array}
\]
They hold at every \(r\in[.90,.91]\) and, for RW5, every
\(\tau\in[7,8]\), including the exact weighted Parseval root.
The score inequalities use only diagonal entries in the
score Gram and the common label sum. The entire Gram family
characterizes ordinary label feasibility when the norm is exact.

Here is the finite calculation underlying the replay.
The Fourier mode \(m\ne0\) in a degree-\(n\) reference
sector projection is
\[
  \frac{\sin(|m|\pi/3)}{\pi|m|}
  \frac{\Gamma(1+|m|/2)(|m|/2)_k}{(k+|m|)!}
        t^{|m|/2} L_k^{|m|}(t)e^{\mathrm im\theta},
  \qquad 2k+|m|=n .
\]
This is (RW2) before squaring the expansion coefficients.
In \(D_p=(p-\partial_t p)\partial_\theta+
(\partial_\theta p)\partial_t\), the two terms send \(m\) to \(m\pm3\).
For a radial monomial \(t^u\), their combined coefficient at
\(m+3\sigma\), \(\sigma=\pm1\), is
\[
       \tfrac12\sigma m\,t^{u+3/2}
                +\tfrac12(3u-\tfrac32\sigma m)t^{u+1/2}.
\]
Thus all required matrix elements in (AH7) are rational
multiples of \(\pi^{-3/2}\) obtained by integrating integer
monomials against \(e^{-t}dt\). All three labels contribute
equally by the \(120^\circ\) rotation, which leaves \(p\)
invariant. Subtract the simplex value of (AH7), zero by
stationarity, before inserting the changed coefficient
products. Only changed degrees or their neighbors at gaps
one and three remain. The replay collects the part linear
in \(\varepsilon\) as a polynomial centered at \(r=.90\).
It then encloses the exact correction from the
arithmetic-geometric mean identity for \(\alpha_n\alpha_m\).
This preserves the cancellations in the signed probe.

For the score bounds, evaluate the same finite projection
at the two displayed points with multiplier
\(r^n(\alpha_n-1)\). On the bisector point the unperturbed
reference's deficit from one is at most twice the Gaussian
tail with squared normal distance \(39/8\) in observation
coordinates. This follows by the union bound on the two
wedge halfspaces. At the second point the reference score
is at most the tail for squared distance \(8\), since the
point is perpendicular to the outgoing boundary at angle
\(\pi/3\) and lies in the opposite halfspace.
The standard deviation in both tails is
\(\sqrt{1-r^2}\), and the distances are multiplied by \(r\).
The replay uses directed enclosures of these finite
perturbations and one-dimensional tails.

## Six core observations suffice at the contact rate

The score Gram test also separates both families using
only points of radius at most \(3/2\). At the rate
\(r_0=.90\), take six points on a line of angle \(\theta\),
at signed distances \(a+jb\), \(j=0,\ldots,5\).
For \(r\in[.90,.91]\) multiply each observation by
\[
 \lambda(r)=\frac{r_0}{r}\sqrt{\frac{1-r^2}{1-r_0^2}}\le1 .
\]
The exponentially decaying factor in (AH9) and the reference
sector's score at each scaled midpoint are then invariant
in \(r\). The latter holds because a cone sees only the
normalized conditional mean \(r x/\sqrt{1-r^2}\).
Use these exact line and vector data for label \(0\).
The displayed integer vectors are divided by \(10^6\).
\[
\begin{array}{c|c|c|c|rrrrrr}
 &\theta&a&b&\multicolumn{6}{c}{10^6 v}\\ \hline
 \text{RW1}&3\pi/4&-.95&.49&
 -3822&26010&-100796&283735&-592125&747015\\
 \text{RW5}&\pi&-1.225&.545&
 -1624&10996&-46705&160103&-454651&874846
\end{array}
\]
Directed arithmetic proves \(v^{\mathsf T}\mathsf K_0 v<
-1.2\cdot10^{-7}\) for RW1 and \(<-10^{-8}\) for RW5
uniformly on the rate band, also uniformly over
\(\tau\in[7,8]\) in the second case. The same replay verifies
that all three label scores at all observed midpoints exceed
\(10^{-4}\). As their sum is one, they individually satisfy the
scalar probability bounds there. The separation uses the
joint Gram inequality.

For the reference score, the two inward normals of the
sector have dot product \(1/2\). The score is therefore
the bivariate standard Gaussian CDF at the corresponding
two normalized mean projections. The value for covariance
parameter \(z=1/2\) is the independent CDF plus the integral
in \(z\) from \(0\) to \(1/2\) of the bivariate density at
those projections. This follows by checking
\(\partial_z\phi_z=\partial_{a}\partial_b\phi_z\) and integrating
in both Gaussian coordinates. On each of 64 panels, use the
three-point Gaussian rule. On the complex disk of radius
\(1/5\) about a panel center, the density at fixed real
projections has absolute value below \(1/4\). Indeed
\(|z|\le.7\) and the real parts of \(1/(1\pm z)\) are
positive in its exponential representation. The first six
Taylor terms integrate exactly. With panel width \(\ell=1/128\),
the total error is at most
\((5\ell/2)^6/[4(1-5\ell/2)]<1.5\cdot10^{-11}\) by
Cauchy's estimate and the masses of the integral and rule.
The remaining score terms are the finite polar polynomials
already used above, evaluated at the scaled midpoints.
One collects the part linear in \(\varepsilon\) as polynomials
separated by parity, and encloses the exact correction
\(\sqrt{1+d}-1-d/2=-d^2/[2(1+\sqrt{1+d})^2]\) for
\(d=\varepsilon c_n/W_n\).

## Exact finite dilation at certified lower anchors

The same coefficient profiles fail an
[exact finite-anchor tilt test](THREE_CELL_FINITE_ANCHOR_DENSITY_TILT.md).
Matching difference variance and expanding the polynomial part of
the centered dilation gives certified gains above the simplex
value at \(s=.88\) for RW1 and \(s=.85\) for RW5. The same replay
checks both bands without differentiating at the base rate.

## Directed replay

Run the following command at the repository root.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_relaxed_dilation_obstruction.py
~~~

The affine and norm margins are enclosed over 512 full rate slabs using
100-bit Arb arithmetic. The cubic stream and score range tests use
independent covers of the full rate and parameter rectangles. The second uses bisection with directed
sign tests and covers the entire retained parameter bracket.
The contact, balance and affine symmetry identities are exact.
