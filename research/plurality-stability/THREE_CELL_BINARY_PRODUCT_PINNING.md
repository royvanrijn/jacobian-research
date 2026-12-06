# Fixed-radius product pinning for ordinary binary defects

Use tangent and normal coordinates \((s,u)\), the centered unit
Gaussian kernel \(G\), and the flat reference halfplane split.
Let a compact ordinary binary defect be represented by
\(d=f(\mathbf e_j-\mathbf e_i)\), where \(f\) takes values in
\(\{0,1\}\) on \(u>0\), values in \(\{0,-1\}\) on \(u<0\), and
vanishes off \(B_Q\), \(Q\ge1\). The two switch directions can
have arbitrary shapes and need not be disjoint when projected
onto the tangent. Let
\[
 \begin{split}
 F(u)&=2\Phi(|u|)-1,\qquad
 w(s,u)=e^{-\eta(s^2+u^2)/2},\qquad \varepsilon=\eta Q^2,\\
 L(f)&=\int F(u)|f(s,u)|\,ds\,du,\qquad
 J(f)=2L(f)-2\langle f,G*f\rangle,\qquad
 M=\int |u||f(s,u)|\,ds\,du .
 \end{split}
\]
If \(\varepsilon\le4\cdot10^{-7}\), then
\[
  2L(w^2 f)-2\langle w f,G*(w f)\rangle
    \ge\frac14J(f)\ge \frac{L(w^2 f)}{10^6Q^2}.                \tag{FBP1}
\]
The product-weight error is second order in physical radius
through \(\eta Q^2\). The theorem assumes ordinary transfers
and does not require that any fiber is an interval.

## Ordinary unweighted normal and tangent slacks

Write \(P\) for convolution in the normal coordinate by
\(\phi_{1/\sqrt2}\). Set
\[
 N_s=\int F|f_s|-\|P f_s\|_2^2,\qquad \xi_s=P f_s,\qquad
 E_T=\iint \phi(s-t)\|\xi_s-\xi_t\|_2^2\,ds\,dt.
\]
Exact expansion gives \(J(f)=2\int N_s\,ds+E_T\). For a
single positive fiber \(A\subset[0,Q]\), with \(m=|A|\),
its normal sorting slack is
\[
 N=2\int_0^\infty\phi(h)D_A(h)\,dh,\qquad
 D_A(h)=\int_{u\ge h}1_A(u)(1-1_A(u-h))\,du .
\]
This follows by ordering \(u,v\) in the normal self-pairing
and using \(F(u)=2\int_0^u\phi(u-v)\,dv\). Thus \(N\ge0\).
The negative-side case is reflected, and mixing the two
signs only adds a nonnegative cross term to the normal slack.

First,
\[
           \int_Au\,du-\frac{m^2}{2}\le10Q^2N .               \tag{FBP2}
\]
Indeed the left side equals \(\int_0^QD_A(h)\,dh\).
For a fixed \(n=\lceil Q\rceil\le2Q\), ordered telescoping
gives \(D_A(h)\le nD_A(h/n)\): on \(u\ge h\), a rise from
zero at \(u-h\) to one at \(u\) forces one of the \(n\)
one-step rises. Integrate in \(u,h\), and use
\(2\phi(1)>2/5\) for the integral up to one.

For the next step, the following pointwise isoperimetric
control works when \(N<1/40\):
\[
                         |A\triangle[0,m]|\le13\sqrt N .      \tag{FBP3}
\]
Partition the normal half-line into consecutive blocks of
length one half. Put \(p_j=2|A\cap I_j|\). Inversions between
neighboring blocks give
\(N\ge\sum_j(1-p_j)p_{j+1}/10\).
Let \(n\) be the first block with \(p_n\le1/2\).
Every subsequent block has \(p_j<1/2\); a first
subsequent rise to \(1/2\) or more would cost at least
\(1/40\). Each hole in a block \(j\le n-2\) is charged
against the next block and each occupied point in a block
\(j\ge n+1\) against the previous block. Their respective
total lengths are at most \(10N\). The two intervening
blocks \(n-1,n\), omitting the first when \(n=0\),
together have length at most one. Fill them from the left
to their actual total mass. Every hole/excess pair of
this interval rearrangement is within distance one, so
if their common mass is \(v\), then \(N\ge(2/5)v^2\).
This gives a half-interval candidate at distance at most
\(20N+2\sqrt{5N/2}\). Moving its endpoint to \(m\) costs
at most this much again, proving (FBP3).

Consider now two positive fibers with normal masses
\(m_s,m_t\), and put \(v=|m_s-m_t|\),
\(H(v)=v^2/(1+v)\). For their left-filled intervals the
difference is a single interval of length \(v\).
Its squared smoothed \(L^2\) norm is
\(2\int_0^v(v-h)\phi(h)\,dh\ge H(v)/10\), using
\(h\le1\) when \(v\le1\) and \(h\le1/2\) otherwise.
For small \(N_s,N_t\) use (FBP3), the triangle inequality
for \(P:L^1\to L^2\) with norm below one, and
\((a+b)^2\le2a^2+2b^2\). This gives
\[
 H(|m_s-m_t|)\le20\|\xi_s-\xi_t\|_2^2
                                    +6760(N_s+N_t).
\]
The same bound holds when either normal slack is at least
\(1/40\). Indeed for \(a,b\in[0,1]\),
\(|a-b|\le(a-b)^2+a(1-a)+b(1-b)\).
For \(\xi_s=P1_{A_s}\) the integral of
\(\xi_s(1-\xi_s)\) is at most \(N_s+2\phi(0)\), and
\(\int\xi_s=m_s\). Integrate the pointwise inequality
and absorb the constant \(4\phi(0)<2\) by the large slack.

The convex function \(H\) admits an explicit pinned
Poincaré estimate. For \(s\in[-Q,Q]\) and
\(h\in[1/2,1]\), telescope through
\(n=\lceil4Q\rceil+1\le6Q\) steps until the exterior,
where \(m=0\). Convexity, monotonicity and \(m_s/n\le1\)
give \(m_s^2\le2n\sum H(|m_{s+kh}-m_{s+(k+1)h}|)\).
Integrate in \(s\) and average \(h\). Using the preceding
pair bound gives
\[
 \int m_s^2\,ds
   \le144Q^2\left(50E_T+6760\int N_s\,ds\right)
   \le486720Q^2J(f).
\]
Combining with (FBP2) proves
\[
                            M\le250000Q^2J(f).                \tag{FBP4}
\]
This derivation was for positive fibers. Apply it separately
to \(f_+\) and \(f_-\), using
\(J(f)\ge J(f_+)+J(f_-)\), since their quadratic cross
pairing has a negative sign.

## Product-weighted normal slack and Gaussian commutator

Factor \(w=w_S(s)w_U(u)\) and put \(w_0=e^{-\eta Q^2/2}\).
For one positive fiber \(A\), in the analogue of its
normal slack with \(w_U1_A\), the integrand on the set
\(0\le v\le u,\ u\in A\) is
\[
       2\phi(u-v)
       [w_U(u)^2-1_A(v)w_U(u)w_U(v)] .
\]
For \(v\notin A\) this gives at least \(w_0^2\) times
the ordinary normal slack. For \(v\in A\), its negative
part is bounded using \(w_U(v)-w_U(u)\le\eta u(u-v)\).
Integrate in \(v\) using
\(\int_0^\infty h\phi(h)\,dh=\phi(0)\).
The summed defect is at most
\(2\eta\phi(0)\int_A u\). Reflect for a negative fiber.
The favorable cross pairing between the two signs is
preserved with factor at least \(w_0^2\).
Multiplication by \(w_S^2\) and integration gives the
weighted normal part of the deficit at least
\(2w_0^4\int N_s-2\eta M\).

To compare tangential slacks, extend both weights constantly
outside their respective coordinate intervals \([-Q,Q]\).
This does not change any supported transfer. For the normal
commutator \(C f=P(w_U f)-w_U Pf\), the weight difference
is bounded by \(\eta|u-v|(|v|+|u-v|)\). With
\(P_k(x)=|x|^k\phi_{1/\sqrt2}(x)\), Young's inequalities
therefore give
\[
 \|C f_s\|_2^2
 \le 2\eta^2\left[
       \|P_1\|_1^2\int u^2 |f_s|
               +\|P_2\|_2^2\|f_s\|_1^2
                      \right]\le10\eta^2 Q M_s ,
\]
where \(M_s=\int |u||f_s(u)|du\). We used
\(u^2\le Q|u|\) on support and
\(\|f_s\|_1^2\le4M_s\) by centered interval sorting
of its occupied support. Both displayed kernel norms
are below one.

The weighted tangent field is
\(\zeta_s=w_S(s)w_U\xi_s+w_S(s)C f_s\).
Its difference from \(\zeta_t\) has leading term
\(w_S(s)w_U(\xi_s-\xi_t)\), and the three errors
\[
 (w_S(s)-w_S(t))w_U\xi_t,\quad w_S(s)C f_s,\quad
                       -w_S(t)C f_t .
\]
Use \(\|a+b\|^2\ge\|a\|^2/2-\|b\|^2\) with the
squared triangle bound for the three errors.
The tangent weight is \(\eta Q\)-Lipschitz and
\(\|\xi_t\|^2\le\int F|f_t|\le M_t\).
After integrating \(\phi(s-t)\) this gives at least
\(w_0^4 E_T/2-63\eta^2Q^2 M\) for the weighted tangent
slack. Thus the whole weighted deficit is at least
\[
      \tfrac12e^{-2\varepsilon}J(f)
                         -(2\eta+63\eta^2 Q^2)M.
\]
Insert (FBP4). At \(\varepsilon\le4\cdot10^{-7}\) the
coefficient is above \(1/4\). Finally
\(L(w^2f)\le M\) and (FBP4) prove (FBP1).

## Three separated outgoing defects

The result also gives an actual three-cell comparison if
the compact defect from the centered reference tripod is
confined to three separated outward cones and uses only their
respective incident pairs. Work in the noise coordinates
rescaled by the standard deviation \(b\) from (FP1).
The convolution kernel then has variance one, and \(\eta\)
in (FBP1)–(FBP6) denotes \(b^2\) times the parameter \(\eta\)
of (FP1).
In each ray's coordinates assume its defect is in
\(s\ge S\ge1,\ |u|\le s/8\), and the full defect in \(B_Q\),
where \(Q\ge1\) and \(\varepsilon=\eta Q^2\le4\cdot10^{-7}\).
Assume
\[
                  [2\bar\Phi(S)+3e^{-S^2}]Q^2
                              \le 1/(2\cdot10^6).            \tag{FBP5}
\]
All transfers inside a given cone use the reference two
incident labels, with arbitrary shape and either sign.

On one cone the reference pair score of the tripod is
between \(1-\bar\Phi(s)\) and one times the flat pair score.
Reflect the source across the pair line. The difference
of the two normal kernels is nonnegative on the positive
normal side, and the sources removed from the flat compare
are all in the backward tangential half-plane. Its factor
is at most \(\bar\Phi(s)\). Thus the incident reference
linear regret loses at most \(\bar\Phi(S)\) of the
flat regret used in (FBP1).

The angle between any two of the cones is greater than
\(\pi/2\), so their cross kernel is bounded by
\((2\pi)^{-1}e^{-(s^2+t^2)/2}\).
For a cone's defect \(D_j\), its fiber length squared is at
most four times its own linear regret \(M_j\) on the fiber.
Cauchy--Schwarz and the tail integral give
\(\int_{D_j}e^{-s^2/2}\le2e^{-S^2/2}\sqrt{M_j}\).
Because the squared norm of each transfer vector is two,
the sum of ordered cross-cone quadratic interactions is
bounded above by \(3e^{-S^2}\sum_j M_j\).
Combining (FBP1), the reflected score estimate and (FBP5)
therefore gives
\[
 2\mathcal L_1(w^2d)-\mathcal Q_1(wd)
          \ge \tfrac18\sum_j J(f_j)
          \ge \frac{\mathcal L_1(w^2d)}{2\cdot10^6 Q^2}.
                                                               \tag{FBP6}
\]
The reference linear regret here is that of the tripod.
One sufficient separation is
\(S\ge\sqrt{2\log(8\cdot10^6 Q^2)}\), by Mills' bound.
No defects are assumed at a mixed-tag vertex in (FBP6).

In physical coordinates, if this separated-cone defect is
inside the fixed disk of radius \(1/4000\), the product
factorization (FP3) proves strict simplex stability.
Indeed \(Q e b\le1/4000\) implies
\(\eta Q^2\le(1/4000)^2/(1+r)\), and
\(2(1-r^3)\le3e^2<1/(2\cdot10^6 Q^2)\).
This statement applies to any ordinary separated-cone
transfer satisfying its hypotheses. It does not establish
that an arbitrary compact discrepancy has this geometry.
[Exact product factorization](THREE_CELL_EXACT_PRODUCT_CORE_PINNING.md)

## A soft-amplitude counterexample to squared localization

The ordinary-transfer assumption of (FBP1) is essential.
Fix \(0<\varepsilon\le1\), let \(Q\to\infty\), put
\(\eta=\varepsilon/Q^2\) and \(h=Q/4\). Let \(d_0\) be the
ordinary wrong transfer in the rectangle
\(Q/4<s<3Q/4,\ 0<u<h\) in an outgoing tripod ray frame.
Let \(\chi(s)=\sin(2\pi(s/Q-1/4))\) on its tangent
interval, zero outside. The weighted squared-localization
expression
\[
       2\mathcal L_1(w^2\chi^2d_0)
                         -\mathcal Q_1(w\chi d_0)             \tag{FBP7}
\]
is strictly negative for all sufficiently large \(Q\).
In particular no unrestricted ground-state form argument
can replace the ordinary width estimate by its quadratic
extension in the soft amplitude \(\chi\).

It suffices to use the flat reference, since its pair score
is at least the tripod score on this rectangle.
Let \(B(s)=w_S(s)\chi(s)\), \(U(u)=w_U(u)1_{[0,h]}(u)\),
\(D_n=L(U^2)-\langle U,\phi*U\rangle\). For \(h\ge4\), restrict
the ordered normal formula for \(-D_n\) to
\(u\in[h/2,h]\) and \(u-v\in[1/2,1]\).
There \(w_U(u)\ge e^{-\varepsilon/2}\), and
\(w_U(v)-w_U(u)\ge\eta h e^{-\varepsilon/2}/8\).
Hence \(D_n\le-\eta h^2 e^{-\varepsilon}/80
=-\varepsilon e^{-\varepsilon}/1280\).
Also \(\|B\|_2^2\ge e^{-\varepsilon}Q/4\),
\(\|B'\|_2^2\le2(\pi^2+\varepsilon^2/4)/Q\), and
\(\langle U,\phi*U\rangle\le h\).
The exact factored expression in (FBP7), with the flat
score, is therefore bounded above by
\[
  2\|B\|_2^2 D_n+
       2(\|B\|_2^2-\langle B,\phi*B\rangle)
                          \langle U,\phi*U\rangle
 \ \le -\frac{\varepsilon e^{-2\varepsilon}Q}{2560}
                       +\frac{\pi^2+\varepsilon^2/4}{2}.
\]
The family works with arbitrarily small
\(\varepsilon=\eta Q^2\), hence at arbitrarily small fixed
physical radius. The obstruction is precisely the
quadratic-in-amplitude loss. The actual linear score
regret of the corresponding fractional partition would be
\(\mathcal L_1(w^2\chi d_0)\), which has additional
positive slack. No counterexample to ordinary product
pinning follows.

[Exact arithmetic replay](check_three_cell_binary_product_pinning.py).
