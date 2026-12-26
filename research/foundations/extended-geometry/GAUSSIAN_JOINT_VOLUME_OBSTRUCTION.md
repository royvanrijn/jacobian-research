# A joint volume obstruction for Gaussian moments

Let \(X=\mathbb A^3_{\mathbb C}\), let \(H=\sum x_i^2/2\), let
\(\omega=dx_1\wedge dx_2\wedge dx_3\) and let \(E\) denote Wick
expectation for three independent standard Gaussians.

**Theorem JV.** Suppose a nonconstant polynomial \(f\) has finite
six-dimensional Lebesgue volume on
\[
             \{x\in\mathbb C^3: |H(x)|\le M,\ |f(x)|\le M\}
                                                               \tag{1}
\]
for each finite \(M>0\). Then \(E[f^m]\ne0\) for infinitely many
positive integers \(m\).

The two bounds in (1) are simultaneous. On the compactification they
permit poles of \(\omega\) above \(H=\infty\). The exponential
connection absorbs these poles. The other issue is that resolving
the zero fiber may change the affine chart. In dimension three we
can descend the period relations across its exceptional image.

The model is the [proper-volume lemma](../../../results/primitive-balanced-image-spectrum/proper-volume.tex).
Its input is a regular volume and an ordinary compact cycle.
Here we establish the filtered estimate for a meromorphic exponential
connection and evaluate the Fourier relations by formal Wick integration.
No convergence of the generating series is needed.

## The model and the filtered generator

Resolve the rational map \((f,H)\) from projective space to
\(\mathbb P^1\times\mathbb P^1\), then take a log resolution of the
union of the zero divisor of \(f\) and the pole divisor of \(H\).
Apply [Bierstone–Milman, Theorem 1.10](https://arxiv.org/abs/alg-geom/9508005v2)
twice on smooth projective varieties, first to the base ideal of the
map in the Segre embedding and then to the product ideal of the two
divisors. Principalizing the base ideal gives the morphism by removing
the common local generator from the homogeneous coordinates.
Remove the fiber
\(f=\infty\). On the resulting smooth \(Y\), \(f:Y\to\mathbb A^1_s\)
is proper. Write \(D=H^{-1}(\infty)_{\rm red}\). The original
affine space minus a closed set of codimension at least two
identifies with an open \(U\subset Y\setminus D\). Indeed the
projective birational morphism to the original smooth projective
space is an isomorphism outside such a set, as is also seen by
extending its rational inverse at codimension one by properness.

The pulled-back form \(\omega\) is regular off \(D\). In a relatively
compact chart there the two functions are bounded, so (1) gives
finite squared integral of the form on the dense isomorphism locus.
Removed proper complex subvarieties have measure zero. A pole along
a divisor would give a divergent transverse integral at a general
point. Smoothness then gives the claimed regularity. Thus \(\omega\)
is a top form with coefficients in \(\mathcal O_Y(*D)\).

Use left modules and the negative exponential connection
\[
 \mathcal E=\mathcal O_Y(*D)e,\qquad
 \partial e=-(\partial H)e.
\]
Let \(w=e\otimes\delta(s-f)\) in its graph module, and write
\(b=-\partial_s s\). We use [Chen, Dirks and Mustaţă, v1](https://arxiv.org/pdf/2402.07816v1)
(CDM), Definition 5.5, Theorem 5.11(ii) and Corollary 5.15. We prove
that the connection has a \(V\)-filtration along \(f\) and that
\[
                    \mathcal O_Y(*D)w\subset V^{>0}.             \tag{2}
\]
This statement concerns sections without normal derivatives of
the graph delta.

Use local coordinates \(z_i\) for the crossing divisor, with
\(f=u\prod z_i^{a_i}\), \(u\) a unit. Near \(D\) also write
\(H=v\prod z_i^{-d_i}\) with \(v\) a unit. At least one \(d_j>0\).
For \(m_i\ge0\), put \(W=z^m w\). The graph action gives
\[
 z_j\partial_j W=
 \left(m_j+(a_j+z_j\partial_j u/u)b
             +(d_j-z_j\partial_j v/v)H\right)W.                 \tag{3}
\]
Shrink about the point so the last coefficient of \(H\) is a unit.
In particular \(HW\in\mathcal D_Y[b]W\). Repeating (3) on \(H^lW\)
adds the regular logarithmic derivative \(l(z_j\partial_j v/v-d_j)\).
Thus all \(H^lW\) for \(l\ge0\) belong to the same module. The same
calculation before graph embedding, omitting the \(b\)-term, shows
that \(e\) generates the connection, since powers of \(H\) allow
all pole orders on \(D\). This gives coherence by local Noetherianity.

Start with \(fw\), discard its unit and use powers of \(H\) followed
by multiplication by regular monomials to remove all factors with
\(d_i>0\). In \(\mathcal D_Y[b]fw\) this leaves \(z^m w\) with
only \(d_i=0,\ m_i=a_i>0\) to remove. For each such \(i\),
\[
 \partial_i(z^m w)=(m_i+a_i b)z^{m-e_i}w
        +((\partial_i u/u)b-\partial_i H)z^m w .
\]
Here \(e_i\) in the exponent is the coordinate vector.
The last term lies in \(\mathcal D_Y[b]z^m w\) by (3), since
\(\partial_i H=(\partial_i v/v)H\) near \(D\). Away from \(D\)
the same removal works directly with \(H\) regular, using every
\(a_i>0\). Successive removal therefore gives
\[
 \left(\prod_{i:\ d_i=0}\prod_{l=1}^{a_i}(l+a_i b)\right)w
                         \in\mathcal D_Y[b]fw
                         \subset V^1\mathcal D_{Y\times\mathbb A^1}w ,
\]
where off \(D\) all \(d_i\) are taken to be zero. The inclusion uses
\(fw=sw\). This polynomial has only strictly negative rational roots,
with the empty product allowed. CDM now gives existence and positive
index for \(w\). Since \(\mathcal D_Y[b]\) preserves every \(V\)-piece,
(3) proves (2). The bound can be taken uniform over the zero fiber by
quasi-compactness.

## The formal period and the exceptional image

Project the graph module to the \(s\)-line and take degree zero of
the direct image. The smooth projection is proper on the graph
support. By CDM Theorem 8.1 the class \(m=[\omega w]\) is in
\(V^\alpha\) near zero for some \(\alpha>0\), by the filtered
relative de Rham complex and (2). Here \(\omega w\) denotes the
meromorphic scalar form times the generator. The theorem requires a
coherent module with a filtration, as verified above.

Fourier transform with \(\tau=\partial_s,\ \partial_\tau=-s\).
As in the proper-volume lemma, the transformed global module in
degree zero is degree-three hypercohomology on \(Y\) of
\[
 \left(\Omega^\bullet_Y(*D)[\tau],
          d-dH\wedge-\tau\,df\wedge\right),
 \qquad\partial_\tau=\partial/\partial\tau-f .
\]
This follows directly from the graph action on the relative complex
and affine base. An operator relation on the transformed class
gives a polynomial family of top forms, obtained by applying that
operator to \(\omega\) with the displayed action, which is zero in
this hypercohomology. Restrict to \(U\). Multiplying by
\(\exp(-\tau f)\) modulo \(\tau^N\) carries the complex to the
one with differential \(d-dH\wedge\) alone. Thus each coefficient
through \(N-1\) vanishes in twisted degree three on \(U\). The
operator is applied before truncation.

Here is why those coefficients already vanish in twisted cohomology
on \(X\). For a smooth closed stratum of codimension \(c\) in a
smooth open ambient space, the de Rham complex of this connection
with supports in the stratum has zero hypercohomology in degrees
below \(2c\). In fact local cohomology of each form sheaf is
concentrated in degree \(c\), by the Čech complex on a regular
sequence of normal parameters \(y_1,\ldots,y_c\). Its top local
cohomology uses Laurent principal parts with all \(c\) exponents
strictly negative. Locally one can compute in normal formal
coordinates since each principal part is killed by a power of
the ideal. More explicitly, on a smooth coordinate patch the
étale coordinates along the stratum lift to its successive
thickenings by formal étaleness, giving the power series description
with the normal parameters. The twist in the normal variables
is removed by multiplication by \(\exp(-(H-H|_{\rm stratum}))\)
in these coordinates. Filter by tangential form degree. In one
normal variable the derivative on negative powers is injective
with cokernel spanned by \(dy/y\). Tensoring in the normal variables
puts the first possible de Rham degree at \(c\), in addition to
the support degree \(c\). This proves the asserted vanishing by
the local and global spectral sequences. For a singular complement
stratify by successive smooth loci and use the exact sequences
for nested supports. All strata have \(c\ge2\), so restriction in
degree three is injective. This is the dimension restriction in JV.

On affine \(X\) the coefficients are polynomial top forms, hence
twisted boundaries of polynomial forms. Wick expectation kills them
by \(E[\partial_i g]=E[x_i g]\). For arbitrary \(N\) this proves
that every Weyl relation on the transformed class holds on
\[
               F(\tau)=\sum_{j\ge0}(-\tau)^j E[f^j]/j!.
\]
If \(F\) were polynomial, its constant coefficient one would make
it a nonzero generator of the polynomial Weyl module. Inverse
Fourier transform gives a quotient of the cyclic submodule generated
by \(m\) onto the point module \(\delta_0\), with nonzero image of
\(m\). CDM Proposition 3.19(ii), Corollary 3.20 and Example 3.18
give the induced filtration, strictness and \(V^{>0}\delta_0=0\).
This contradicts the positive index of \(m\) and proves JV.
