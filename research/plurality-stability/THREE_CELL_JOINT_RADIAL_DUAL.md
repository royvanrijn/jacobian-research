# Joint radial profiles at three quarters

At \(\rho=3/4\), the sharp aligned-arc comparison with the first quartic
tilt and the central positive remainder admits an exactly balanced
28-annulus obstruction. Keeping higher angular coefficients
gives a strict simplex comparison on a wider class of planar
partitions. It covers circular masses within \(11/40\) of \(1/3\) at
almost every radius and an \(L^2\) neighborhood of the constant mass
profile. The unrestricted comparison at this correlation still
requires a bound for profiles outside these classes and the
explicit neighborhood of pure radial profiles.

Use \(t=|x|^2/2\), \(d\nu(t)=e^{-t}dt\), \(d=1-\rho^2\),
\(\kappa=\rho^2/d\), \(\gamma=2\rho/d\), \(p_*=(1,1,1)/3\),
and \(z(t)=p(t)-p_*\). The ordinary balance condition is
\(\int z\,d\nu=0\). Write \(C=\rho d/(2\pi)\), and for \(j\ge0\) put
\[
 f_j(t)=t^{j/2}e^{-\kappa t},\qquad
 Z_j=\Gamma(1+j/2)d^{1+j/2},\qquad d\mu_j=f_j\,d\nu/Z_j .
\]
Here \(\mu_0\) is the degree-zero measure in this note. Let \(K,J\)
be the sharp kernel and row of (GH3) with \(P=P_\sharp\). Write
\(Q(z)=\iint K\,z\cdot z'\,d\nu\,d\nu-2\int J|z|^2d\nu\).
[Sharp arc envelope](THREE_CELL_SHARP_POSITIVE_ARC_ENVELOPE.md)

## Two separate remainders

Set \(a=\gamma\sqrt{ts}\). With \(u=p-q\) and \(G_a\) as in (GH2),
the negative Taylor slack is
\[
 {\cal N}_a(u)=\frac12\sum_i[G_a(u_i)-G_a(1)u_i^2].
\]
It has nonnegative coefficients in its series in \(a\). Indeed, for
\(n>0\) odd and \(0<|u_i|\le1\), the normalized second primitive of
\(\cos^n(\pi v)\) at \(|u_i|\) is at least its normalized value at
\(1\). This follows by comparing
\(2\int_0^1(1-v)\cos^n(\pi v|u_i|)\,dv\) with the same integral at
\(|u_i|=1\). For even \(n\), the cosine expansion has a constant
term and nonnegative coefficients of even harmonics. The constant
term cancels. A nonconstant even harmonic of order \(m\) has
second primitive \((1-\cos(m\pi u_i))/(m\pi)^2\); it is
nonnegative and vanishes at \(1\). The formula extends to \(u_i=0\)
and the degree-zero slack is zero.

In particular, one may retain exactly the first two coefficients.
They give the integrated lower bound \(C(N_1+N_2)\), where
\[
 \begin{split}
 N_1&=\tfrac12\sum_i\big(1-|\mathbb E_{\mu_1}e^{i\pi p_i}|^2\big)
                   -2\operatorname{Var}_{\mu_1}(p),\\
 N_2&=\frac{\rho}{4\pi}\sum_i
                  \big(1-|\mathbb E_{\mu_2}e^{2i\pi p_i}|^2\big).
 \end{split}                                                     \tag{JR1}
\]
To see the constants, the first two slack coefficients before
radial integration are
\(a\sum_i(1-\cos(\pi u_i)-2u_i^2)/(2\pi^2)\) and
\(a^2\sum_i(1-\cos(2\pi u_i))/(32\pi^2)\). The radial factor is
\(e^{-\kappa(t+s)}/d\). Use
\(\mathbb E_{\mu_j^2}\cos(m\pi(p_i-q_i))=
|\mathbb E_{\mu_j}e^{im\pi p_i}|^2\). These terms replace the
corresponding orders of the old negative slack. They do not add to
a bound that has already spent those orders.

A simpler first-tilt alternative keeps only one phase frequency.
For \(|u|\le1\) set \(y=\sin^2(\pi u/2)\). The function
\((\arcsin\sqrt{y})^2/y\) is convex on \([0,1]\), by its
nonnegative power coefficients and continuity at the endpoints.
The chord between \(1\) and \(\pi^2/4\) bounds it above. Hence
\[
 \frac{1-\cos(\pi u)}2-u^2
 \ \ge\ (1-4/\pi^2)y(1-y)
 \ =\ \frac{1-4/\pi^2}{8}(1-\cos(2\pi u)).
\]
This gives a positive first-tilt phase variance at the *same*
frequency as the second tilt, with the exact quadratic coefficient
at zero displacement. It replaces \(N_1\) when the one-frequency
form is easier to certify.

For the other Taylor remainder put
\(\ell(p)=\min(1/4,\min_i p_i)\), \(\eta=31\pi^3/1000\), and set
\[
 e=\mathbb E_{\mu_1}\ell,\quad b_1=\mathbb E_{\mu_1}(\ell z),\quad
 b_2=\mathbb E_{\mu_1}(\ell|z|^2),\quad m_1=\mathbb E_{\mu_1}z,\quad
 R_1=\mathbb E_{\mu_1}|z|^2.
\]
By (CC5) and \(m_{1/2}(p+q)\ge\ell(p)+\ell(q)\), the integrated
positive slack is at least
\[
       C P_1,\qquad P_1=\eta(2b_2+2eR_1+4m_1\cdot b_1).         \tag{JR2}
\]
The right side is the exact expansion of the nonnegative product
expectation with weight \(\ell(p)+\ell(q)\). Thus
\(S_\rho(A)-S_\rho(T)\le Q(z)-C(N_1+N_2+P_1)\). This holds for
all simplex-valued profiles, with no division by the central mass
or variance. The actual first angular rearrangement loss is still
available. [Conditional central-shift bootstrap](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md)

## The first-tilt obstruction

Retaining the exact pair expectations in the separated first-tilt
bound gives the upper envelope
\[
 Q(z)-C\,\mathbb E_{\mu_1^2}
       \big[D(1-D/2)+\eta m_{1/2}(p+q)|z+z'|^2\big],
 \qquad D=|p-q|^2.                                             \tag{JR3}
\]
Its sign can be positive even with exact ordinary balance and
pointwise simplex constraints. Take 28 annuli each of \(\nu\)-mass
\(1/28\), ordered from the origin. On them let \(p_3=k/300\) and
\(p_1=p_2=(1-p_3)/2\), where
\[
 k=(300,232,184,163,150,140,132,125,120,114,109,104,99,95,
     91,85,80,76,70,65,59,53,47,40,32,23,12,0).
\]
The integers sum to 2800. The profile is realizable by taking three
consecutive arcs of those masses on every circle. Directed integration
encloses (JR3) in \(0.00014162164472\pm5.57\cdot10^{-15}\).
A residual budget inferred solely from nonnegativity of (JR3) or
of a weaker upper test must admit this witness. This certifies a
failure of that upper envelope, without determining the witness's
actual stability deficit.

The degree-three term of the full negative quartic bound (SR2)
subtracts \(0.0012866205760265\) to the displayed precision on this
profile, so the first- plus third-degree bound is strictly negative
there. The full quartic term also makes it strictly negative. The
joint envelope using (JR1) and (JR2) is enclosed by
\(-0.00339867798087\pm3.20\cdot10^{-15}\) on the same profile. To
isolate the third degree, the signed density of \(M-I_0\) is
\(1-2v\). Folding at \(1/2\) gives zero for even powers of cosine
and a positive integral for each odd power. The coefficient uses
\(\tfrac34\cos(\pi v)+\tfrac14\cos(3\pi v)\), giving an integrated
weight of \(C(7\rho^2/6)\) under \(\mu_3^2\). These checks concern
one profile. [Directed checker](check_three_cell_first_tilt_quartic_obstruction.py)
[Verification receipt](three_cell_first_tilt_quartic_obstruction_verification.json)

## Directed comparison for restricted masses

Suppose \(|p_i(t)-1/3|\le11/40\) almost everywhere for all \(i\).
Then \(|p_i-q_i|\le D_0=11/20\) and
\(m_{1/2}(p+q)\ge2/3-D_0\). Put
\(H_m(D_0)=(1-\cos(m\pi D_0))/D_0^2-(1-(-1)^m)\).
For \(m=1,2,3\) the corresponding ratio at
\(0\le x\le D_0\) is at least \(H_m(D_0)\), because
\(\sin u/u\) is nonnegative and decreasing on
\(0\le u\le3\pi D_0/2<\pi\).
Use (JR1), (CC5) and the independent-pair second moments for
the first two terms. For the later terms expand powers of cosine
into their Fourier harmonics and integrate each degree under
\(\mu_j^2\). At degree four the frequency-four term is
nonnegative and may be dropped. At degree five the frequency-five
ratio is at least \(-2\). The resulting gains at \(\rho=3/4\) are
\[
 \begin{array}{c|c|l}
 j&q_j&\text{lower bound for the available gain}\\ \hline
 1 &2047/1000&H_1(D_0)+2\eta(2/3-D_0)\\
 2 &769/1000&\rho H_2(D_0)/(2\pi)\\
 3 &287/250&\tfrac32\rho^2[\tfrac34 H_1(D_0)+\tfrac1{36}H_3(D_0)]\\
 4 &577/1000&2\rho^3 H_2(D_0)/(3\pi)\\
 5 &167/250&\tfrac{15}{8}\rho^4[\tfrac58 H_1(D_0)+\tfrac5{144}H_3(D_0)-\tfrac1{200}].
 \end{array}                                                     \tag{JR4}
\]
Indeed, if \(c_{jm}\) is the coefficient of \(\cos(m\theta)\)
in \(\cos^j\theta\), each harmonic contributes the variance
gain \(\gamma^j Z_j^2 c_{jm}H_m(D_0)/(d\,j!\,\pi^2 C m^2)\).
The displayed rational gains are all strictly below the
corresponding computed bounds. Thus one may subtract
\(C\sum_{j=1}^5 q_j V_j\), with \(V_j=\operatorname{Var}_{\mu_j}(p)\).
These gains use the higher Taylor coefficients in place of the
quartic approximation. The omitted positive mean-square term from
(CC5) is nonnegative.

Absorb the five variances by changing the row to
\(J'=J+\frac C2\sum_{j=1}^5 q_j f_j/Z_j\) and the kernel to
\(K'=K+C\sum_{j=1}^5 q_j f_j\otimes f_j/Z_j^2\).
The directed centered operator norm in \(L^2(J'\nu)\) is less
than \(1.995\). Thus the comparison is strict for every nonconstant
profile in this class. At the constant profile, the circular
rearrangement equality cases force aligned arcs of equal masses
and hence the regular three-sector partition.
[Equality in the angular comparison](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md)
[Directed checker](check_three_cell_restricted_profile_rho75.py)
[Verification receipt](three_cell_restricted_profile_rho75_verification.json)

The spectral computation uses a polynomial lower row on \(x=\sqrt
t\le6\) and \(J\ge9/(250x)\) on \(x>6\). Here is a derivation of the
outer bound. The folded even difference density for \(M-P_\sharp\)
is \(2-9v\) up to \(1/3\), then \(-1\) on \([1/3,1/2]\).
Its integral is zero and its sign changes at \(2/9\). Subtracting
\(\cos^{2l}(2\pi/9)\) makes the integrand nonnegative. For \(x\ge2\)
the positive mass on \([0,1/(5x)]\) is at least \(31/(100x)\).
There \(\cos^2(\pi v)\ge1-\pi^2/(25x^2)\), while
\(\cos^2(2\pi/9)<3/5\). Sum the resulting bounds on the even
moments in the row using \(l!/(2l)!\ge1/(4^l l!)\). At
\(\kappa=9/7\) and using \(\pi^2<10\), this gives
\[
 J(x^2)\ge \frac{31}{400x}
       \big(e^{-18/35}-e^{-72/35}\big)>\frac{9}{250x}.           \tag{JR5}
\]
Since \(J\) is bounded below by a positive constant times \(x\)
near zero, \(\int (J')^{-1}d\nu<\infty\). Ordinary balance can
therefore be projected in the full row norm even at \(3/4\).

For the rank-one tail of the kernel, set \(b=1+2\kappa\).
Above \(x=2\), the \(n\)-th trace contribution is bounded using
\(\int_0^\infty x^{2n+2}e^{-b x^2}2\,dx=
\Gamma(n+3/2)/b^{n+3/2}\).
The folded density for \(M_n+P_n\) is bounded above by \(2+9v\)
on \([0,1/2]\). Integrating against
\(\cos^n(\pi v)\le e^{-n\pi^2 v^2/2}\) gives the upper bound
\(\sqrt{2/(\pi n)}+9/(\pi^2 n)\). Together with
\(\Gamma(n+3/2)/n!\le\sqrt{n+1}\) by Jensen under
\(\operatorname{Gamma}(n+1,1)\), this bounds the outer trace tail
by a geometric series with ratio \(\gamma/b=24/25\).
The inner contribution uses the first nonzero polynomial row term.
Centering can only decrease this positive trace tail.

For the finite part the Gram matrix uses each feature
\(\sqrt{k_n}f_n\) divided by the lower row, with the ordinary
balance vector \(1\) also divided by that row. Compression is in
the Hilbert space of the lower row. The resulting bound applies
with the same ordinary balance and the larger true row.
The inner radial integrals use cubic Hermite enclosures with a
fourth-derivative error on each panel. The exterior integrals for
the lower-row norm are incomplete gamma integrals. In the finite
Gram matrix a dyadic unit direction up to normalization has
Rayleigh quotient \(a_0\), residual squared \(r_0^2\), and a
complementary compression whose norm is at most \(b_0\), bounded
by the fourth root of its fourth-power trace. For \(a_0>b_0\),
the block Rayleigh estimate gives
\(\lambda_{\max}\le a_0+r_0^2/(a_0-b_0)\).
This verifies the finite upper bound independently of how the
trial direction was found.

## A neighborhood in radial mass distance

The pointwise restriction can be weakened to sufficiently small
\(\int |p-p_*|^2d\nu\), allowing arbitrary masses on sets of radii
of small measure. We give the compactness argument, which does not
supply an explicit neighborhood size.

Use \(H=L^2(J\,d\nu)\), and suppose a sequence of nonconstant balanced
profiles has \(\varepsilon=\|z\|_H\to0\). Let \(B\) be the set
where the pointwise restriction fails, and decompose \(z=z_G+z_B\)
by restriction to \(G=B^c\) and \(B\). Then
\(\int_B J\,d\nu\le \varepsilon^2/(11/40)^2\). The normalized
\(z_B/\varepsilon\) is bounded and tends weakly to zero in \(H\)
by absolute continuity of the \(L^2(J\,d\nu)\) integral.
Ordinary balance is continuous on \(H\) by (JR5), so
\(\int z_Gd\nu=o(\varepsilon)\). The kernel part of \(Q\) is
compact on \(H\) by the same trace-tail argument. Its cross term
with \(z_B\) and its quadratic part on \(z_B\) are
\(o(\varepsilon^2)\).

Retain the nonnegative Taylor gains only on \(G\times G\). In
(JR4) the difference-pair second moment on \(G\times G\) for tilt
\(j\) is
\(2[(1-\mu_j(B))\int |z_G|^2d\mu_j-|\int z_Gd\mu_j|^2]\).
The positive remainder uses the plus sign in front of the mean
square. By (JR5) and the first row term near zero, all five
\(d\mu_j/(Jd\nu)\), \(1\le j\le5\), are bounded. Hence \(\mu_j(B)=o(1)\)
and the retained gains are at least
\(C\sum_j q_j\operatorname{Var}_{\mu_j}(z_G)-o(\varepsilon^2)\).
The ordinary-centered projection changes \(z_G\) in
\(L^2(J'\nu)\) by \(o(\varepsilon)\). Applying the directed gap
to that projection bounds the total deficit above by
\[
 -(2-1.995)\|z_G\|_H^2-2\|z_B\|_H^2+o(\varepsilon^2)<0
\]
eventually. Finally \(J\le1/2\): in the row integral
\(M-P_\sharp\le2I_0(a)\), and the radial Mehler row with \(I_0\)
integrates to one. Thus small ordinary squared mass distance
implies small \(\|z\|_H^2\).

## A strict comparison near pure radial profiles

Let \(f_i\) be the three indicators of an ordinary balanced planar
partition or of its independently centered arcs. Their circular masses
sum to one at each radius and are \(1/3\) in Gaussian measure. In
particular \(\sum_i\|f_i\|_2^2=1\) even if the arcs overlap.
The radial projection \(f_i\mapsto p_i(t)\) commutes with the noise
operator by rotation invariance. The angular residual therefore
contributes a separate quadratic form with squared norm
\[
  M=1-\int\sum_i p_i^2\,d\nu .
\]
Write \(R_2,R_4\) for the radial Hermite weights of degrees two and
four, \(W_1\) for the full first weight, \(H_2\) for the nonradial
second weight, and \(O\) for the total odd weight. Odd radial
weights vanish, so \(O\) is part of \(M\).

The normalized radial polynomials of degrees two and four are
\(1-t\) and \(1-2t+t^2/2\), as follows from
\(\int t^j\,d\nu=j!\) and orthogonality to the lower degrees.
For either centered score \(g(t)\), sort a unit label direction
and test it against \((\int g p_i\,d\nu)_i\). By summation by parts
this is a nonnegative linear combination of the integrals of \(g\)
against \(p_1\) and \(p_1+p_2\), plus an integral against the
constant one. The first two integrals are at most the integrals
on the top score sets of masses \(1/3\) and \(2/3\). This applies
to fractional masses because both functions take values in
\([0,1]\) and have those exact Gaussian means. If the two top score
integrals are \(A_{1/3},A_{2/3}\), the weight is at most
\[
   A_{1/3}^2+(A_{2/3}-A_{1/3})^2+A_{2/3}^2.                    \tag{JR10}
\]
For \(g=1-t\), the two integrals are \(2\log(3/2)/3\) and
\(\log(3)/3\). For \(g=1-2t+t^2/2\), its top score set of mass
\(q=1/3\) or \(2/3\) is \([0,l]\cup[4-l,\infty)\), where
\(u=e^{-l}=\big(1-q+\sqrt{(1-q)^2+4e^{-4}}\big)/2\).
A primitive of \(g(t)e^{-t}\) is \(F(t)=t(t-2)e^{-t}/2\), so
\(A_q=F(4-l)-F(l)\). Directed evaluation gives
\[
     R_2<\bar R_2=216369/10^6,\qquad
     R_4<\bar R_4=152889/10^6 .
\]

First use \(R_2<11/50\) and the upper spectral factor \(\rho^4\)
on the remaining radial terms. The two coarse bounds are
\[
 \begin{split}
 S_\rho&\le B_4+(\rho-\rho^4)M,\\
 S_\rho&\le B_4+(\rho^2-\rho^4)M+(\rho-\rho^2)W_1,\\
 B_4&=\tfrac13+\tfrac23\rho^4+(\rho^2-\rho^4)\tfrac{11}{50}.
 \end{split}                                                     \tag{JR12}
\]
At \(3/4\), either \(M\le1/6\) in the first bound or
\(126M+96W_1\le37\) in the second gives
\(S_{3/4}\le 12877/19200 < S_{3/4}(T)\).
The strict inequality follows from the closed form (D0). The
checker certifies \(S_{3/4}(T)>4193663/6250000\).
[Exact simplex value](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex)

For a stronger bound let
\(B_6=\tfrac13+\tfrac23\rho^6+(\rho^2-\rho^6)\bar R_2
+(\rho^4-\rho^6)\bar R_4\). The radial tail starts in degree
six. The even angular tail above \(H_2\) starts in degree four,
and the odd tail above \(W_1\) starts in degree three. Hence
\[
 S_\rho\le B_6+(\rho^4-\rho^6)M
     +(\rho^3-\rho^4)O+(\rho-\rho^3)W_1+(\rho^2-\rho^4)H_2 .
                                                                  \tag{JR13}
\]
Either radial cap in \(B_6\) can be replaced by its available
moment enclosure. Using \(H_2\le M-O\) yields the upper bound
\(B_6+(\rho^2-\rho^6)M-(\rho^2-\rho^3)O+(\rho-\rho^3)W_1\).
At \(3/4\) this gives the sufficient exclusion cut
\(1575M+1344W_1-576O\le469\), since \(B_6+469/4096<S_{3/4}(T)\).
Dropping the nonnegative improvement \(576(O-W_1)\) gives the
simpler cut \(1575M+768W_1\le469\).

Two bounds require only one scalar moment:

- Put \(e(t)=1-\max_i p_i(t)\) and \(E=\int e\,d\nu\).
  The remaining two masses have squared sum at least \(e(t)^2/2\),
  so \(M\le2E-3E^2/2\) by Jensen. In particular \(E\le4/45\)
  implies \(M\le1/6\), as in (JR12).
  To sharpen this, let \(m_i=\gamma_2(\{f_i=1\}\setminus
  \{-x:f_i(x)=1\})\), the mass unpaired with its antipode.
  Then \(\sum_i m_i=2O\), \(m_i\le O\), and \(O\le E\).
  For an ordinary partition \(m_i\le O\) follows by pairing
  the two orientations of each antipodal label disagreement,
  and \(O\le E\) follows by comparing each label to the largest
  circular mass at that radius. For centered arcs, the
  unpaired circular masses are \(\min(p_i,1-p_i)\).
  Their sum is twice \(\min(e(t),1/2)\), and each is at most
  half that sum. Thus \(O=\int\min(e(t),1/2)\,d\nu\) for arcs.
  The first moment of a label equals the first moment of its
  unpaired set because the paired part is centrally symmetric.
  In any direction, the halfspace of mass \(m_i\) maximizes
  the first moment by one-dimensional rearrangement. Thus
  \(W_1\le\sum_i I(m_i)^2\) for
  \(I(u)=\phi(\Phi^{-1}(u))\).
  The square \(I(u)^2\) vanishes at zero and is convex on
  \([0,\Phi(-1)]\) since its second derivative is
  \(2((\Phi^{-1}(u))^2-1)\). For \(O\le E\le E_0=73/500\)
  this gives \(W_1\le2I(O)^2\le
  (2I(E_0)^2/E_0)O<(73/100)O\) for \(O>0\);
  \(W_1=0\) when \(O=0\).
  The checker uses \(E_0<\Phi(-21/20)\) and
  \(2\phi(21/20)^2/E_0<73/100\).
  Substitution in the parity cut bounds its left side by
  \[
     1575(2E_0-3E_0^2/2)+(1344\cdot73/100-576)E_0
         =46868847/100000<469 .
  \]
  Thus \(E\le73/500\) gives a strict comparison.

- For \(M\) alone, put \(m(t)=1-\sum_i p_i^2\).
  At fixed circular masses the centered arcs maximize the
  first moment of each label in magnitude, by maximizing
  its projection onto any unit direction. For these arcs
  the first weight is
  \(2\sum_i(\int\sqrt t\,\sin(\pi p_i)d\nu)^2/\pi^2\).
  The inequality \(\sin(\pi u)\le4u(1-u)\) on \([0,1]\)
  follows on \([0,1/2]\) by observing that the second
  derivative of \(4u(1-u)-\sin(\pi u)\) has just one
  change from negative to positive. Its first derivative
  starts positive and ends at zero, and its values at
  both endpoints are zero. Reflect to cover the other half.
  Also \(p_i(1-p_i)\le m/2\) for every \(i\) by the
  pair-product formula for \(m\), and their sum is \(m\).
  Consequently
  \(\|\sin(\pi p)/\pi\|_2\le (2\sqrt2/\pi)m\).
  Minkowski and \(0\le m\le2/3\) give
  \[
    W_1\le \frac{16}{\pi^2}\left(\int\sqrt t\,m\,d\nu\right)^2
    \le \frac{64}{9\pi^2}\Gamma\!\left(\tfrac32,
                            \log\!\frac{2}{3M}\right)^2.
  \]
  The second inequality fills the highest score tail of
  \(\sqrt t\) up to mass \(3M/2\). At \(M=0\) use the
  limiting zero bound. The right side increases with \(M\).
  At \(M=11/50\) the directed upper bound on \(W_1\) is
  \(0.158085\), which gives \(1575M+768W_1<469\).
  Hence \(M\le11/50\) also gives a strict comparison.

The resulting exclusions hold for ordinary partitions and for the
exact independent aligned-arc objective. At \(M=0\), (JR12) also
gives a pure radial stability gap greater than \(3/1000\).
[Directed checker and feasibility cut](check_three_cell_radial_purity_cut.py)
[Verification receipt](three_cell_radial_purity_cut_verification.json)

## Exact finite joint feasibility

Let \(\Gamma(t,p)\in\mathbb R^m\) be Borel measurable in \(t\),
continuous in \(p\in\Delta_3\) and integrably bounded. Include
ordinary balance, the projected residual
\(\int J_0(t)|p(t)-q(t)|^2\,d\nu\) for any integrable nonnegative
row \(J_0\), and whatever spectral moments and remainder moments
are needed. The set of vectors attained by ordinary profiles is
\[
 {\cal M}=\left\{\int\Gamma(t,p(t))\,d\nu(t):
                     p(t)\in\Delta_3\ \text{measurably}\right\},
 \qquad
 h_{\cal M}(u)=\int\max_{p\in\Delta_3}u\cdot\Gamma(t,p)\,d\nu(t).
                                                               \tag{JR6}
\]
The set is compact and convex by the convexity and compactness
theorems for integrals of sets, applied to the compact images
\(\Gamma(t,\Delta_3)\) on the nonatomic interval under the quantile
coordinate \(1-e^{-t}\). A measurable selection in these images
lifts to a profile by measurable selection from its nonempty
closed fibers. For the support formula one can also take
measurable approximate maximizers in a countable dense subset of
\(\Delta_3\). All constraints in (JR6) retain the ordinary measure,
even when the \(L^2(\mu_1)\) change of density from \(\nu\) diverges.
[Aumann, Theorems 1 and 4 and Proposition 2.1 (local copy)](sources/aumann-1965-integrals-of-set-valued-functions.pdf) ·
[Primary reference](https://econweb.ucsd.edu/~rstarr/201/Aumann%20Journal%20of%20Mathematical%20Analysis%20and%20Applications%201965.pdf)

For a linear objective \(u\cdot m\), equality \(b=0\) and residual
budget \(r\le R^2\), the constrained support is exactly the infimum
over \(\lambda\ge0,\ \xi\in\mathbb R^{\dim b}\) of
\[
 \lambda R^2+\int
   \max_{p\in\Delta_3}\big[u\cdot\Gamma_m(t,p)
      -\xi\cdot\Gamma_b(t,p)-\lambda\Gamma_r(t,p)\big]\,d\nu(t).
                                                               \tag{JR7}
\]
Assume the slice is feasible. Weak duality follows by integrating
the pointwise inequality. For the converse, project the compact
convex moment set onto \((b,r,u\cdot m)\) and add the cone of
nonnegative increments in \(r\) and nonpositive increments in
\(u\cdot m\). The sum is closed and convex. Strictly separate any
\((0,R^2,L)\) with \(L\) above the optimum from this sum. The
coefficient of \(L\) is positive, since the sum contains
\((0,R^2,L_0)\) for some \(L_0<L\), and the coefficient of
\(R^2\) is nonpositive by the cone. Normalizing gives an upper
bound in (JR7) below \(L\). This proof needs no interiority of the
residual budget. The central-mass dual is the one-objective
version of the same pointwise optimization.
[Central-mass dual](THREE_CELL_CENTRAL_MASS_DUAL.md)

With (JR1) and (JR2), the moment vector includes the real and
imaginary phase coordinates and the five central moments.
Each support maximization is over one triangle. Split it along
the affine branches of \(\ell\). On each piece, the polynomial
part has degree at most three in the mass variables and the
phase terms have explicit derivative bounds. A quadratic Taylor
majorant with a directed cubic error on a triangle can be
maximized by checking vertices, edge stationary points and any
interior critical point. Integration uses the original radial
weights. In a maximization, the panel and tail errors both enter
with upper enclosure directions.

For a cheaper directional lower test on a phase variance, choose
any centered complex function \(\psi\) under the corresponding
tilt. Then
\[
 \operatorname{Var}_{\mu_j}(e^{im\pi p_i})\ge
          2\operatorname{Re}\mathbb E_{\mu_j}
                  [e^{im\pi p_i}\overline\psi]
          -\mathbb E_{\mu_j}|\psi|^2 .
\]
This is the square inequality for the centered phase and is exact
when \(\psi\) equals that centered phase. The phase of the clipped
reference profile gives a trial \(\psi\). In a bin where a spectral
bound has the form
\(Q(z)\le \alpha A^2-\beta\|z-A\phi v\|_{J_0}^2\), the same
quadratic residual cost may be added inside the pointwise lower
test along with all Taylor losses. This spends the residual
penalty once and leaves ordinary balance available through a
multiplier. It requires a verified bound uniform over the bin.

There is also a finite hierarchy using the *exact* aligned
objective, so the optimization need not depend on Taylor choices.
In the circular Fourier expansion, the centered arc of mass \(p_i\)
has zeroth coefficient \(p_i\) and \(m\)-th coefficient
\(\sin(m\pi p_i)/(m\pi)\) for \(m\ne0\).
Expand the Bessel coefficient as
\(I_m(a)=\sum_{l\ge0}(a/2)^{m+2l}/[l!(m+l)!]\).
Grouping by \(n=m+2l\) gives the degree-\(n\) contribution to the
aligned objective
\[
 d\rho^n\left[
 {\bf1}_{n\ {\rm even}}\sum_i(\mathbb E_{\mu_n}p_i)^2
 +\frac{2}{\pi^2}
   \sum_{\substack{1\le m\le n\\m\equiv n\ (2)}}
  \frac{\Gamma(1+n/2)^2}{((n-m)/2)!((n+m)/2)!\,m^2}
        \sum_i(\mathbb E_{\mu_n}\sin(m\pi p_i))^2
 \right].                                                       \tag{JR8}
\]
The radial integration factors in every term. Absolute
integrability for the expansion follows from the same nonnegative
majorant used for the tail below. The constant simplex attains
its aligned value, and circular rearrangement bounds every
partition by its aligned value. This treatment retains the exact
effect of both Taylor remainders.

By log-convexity of \(\Gamma\), the displayed factorial ratio is
at most one. The two sums in brackets are respectively at most
one and one, using \(\sum_m1/m^2=\pi^2/6\) for the second
bound. Hence the error in the degree-\(N\) stability *difference*
between any profile and the simplex has absolute value at most
\(2d\rho^{N+1}/(1-\rho)\). The finite objective is a squared
Euclidean norm \(\|m\|^2\) after scaling its coordinates.
Using \(\|m\|^2=\max_v(2v\cdot m-\|v\|^2)\), its exact
optimization is an outer maximization on a compact box of trial
vectors \(v\), with an inner support problem (JR7). One may
append the weighted radial distance to \(p_*\) as an extra moment
to restrict the outer comparison to distant profiles.
The independent-arc envelope itself fails sufficiently close to one,
where compatibility of the labels is necessary.
[Independent-arc obstruction](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)

For a fixed adverse mode \(\phi\) and unit label direction \(v\),
a projection test is available before evaluating the phase
moments. Write \(A=\int J_0\phi\,v\cdot z\,d\nu\) and normalize
\(\phi\) in \(L^2(J_0\,d\nu)\). A budget
\(\|z-A\phi v\|_{J_0}\le rA\) requires
\(\int J_0|z|^2d\nu\le(1+r^2)A^2\). The least squared norm with
the given \(A\) and exact ordinary balance is
\[
 \sup_{\alpha\in\mathbb R,\,\xi\in\mathbb R^3}\!
   \left\{2\alpha A+\int\min_{z\in\Delta_3-p_*}
 [J_0|z|^2-2\alpha J_0\phi\,v\cdot z+2\xi\cdot z]\,d\nu\right\}.
                                                               \tag{JR9}
\]
The same compact separation proof gives equality when the affine
slice is feasible. Pointwise the minimizer is the Euclidean
projection of \(\alpha\phi v-\xi/J_0\) onto
\(\Delta_3-p_*\) where \(J_0>0\). Where \(J_0=0\) the
minimization is linear. Therefore even the amplitude screening
step can enforce the actual balance and clipping simultaneously.

### Applying the radial purity cut

Append \(M\) and \(E\) as linear moment coordinates of the profile
law. In the remaining branch use \(M\ge11/50\) and
\(E\ge73/500\). The support dual (JR7) enforces either lower
constraint by adding \(+\lambda\Gamma_j(t,p)\) under the pointwise
maximum and \(-\lambda\) times the cutoff outside, for
\(\lambda\ge0\). Split the triangle on the largest-label lines
if using \(E\). In an amplitude slice \(p=p_*+A v\phi+z_{\rm res}\)
the cut applies to the actual profile, including the residual.

For a tighter cut, append the following scalar or vector moments
for the centered arcs:
\[
 \begin{gathered}
 O=\int \min(e(t),1/2)\,d\nu,\qquad
 b_i=\int \sqrt t\,\sin(\pi p_i)\,d\nu,\qquad
 c_i=\int t\sin(2\pi p_i)\,d\nu,\\
 d_{2i}=\int(1-t)p_i\,d\nu,\qquad
 d_{4i}=\int(1-2t+t^2/2)p_i\,d\nu .
 \end{gathered}
\]
They give \(W_1=2\sum_i b_i^2/\pi^2\),
\(H_2=\sum_i c_i^2/(4\pi^2)\), and \(R_j=\sum_i d_{ji}^2\).
Here the normalized second angular polynomials are
\(t\cos(2\theta)\) and \(t\sin(2\theta)\).
Use upper enclosures for the squared norms in a moment box.
The executable cut exposes \(\texttt{exclude_aligned_profile}\)
to prune the box, and \(\texttt{contender_mixing_floor}\) to
invert its affine upper bounds in \(M\) into a valid linear
lower constraint for (JR7). Directions and bounds on \(O\)
are handled by interval evaluation of its signed coefficients.
The necessary comparison with (JR13) is a quadratic superlevel
test on the original moment coordinates. The box-derived linear
constraint is the part entered into the support dual.

## Relative radial truncation error at three quarters

There is a version of (JR8) with an error proportional to the
squared radial mass distance. Write the scalar aligned pairing
as \(B_a(p,q)=[G_a(p+q)-G_a(p-q)]/2\), and set \(b_*=1/3\).
For a radius \(t\) and a mass \(u\in[0,1]\), define
\[
 U_t(u)= 2\int \frac{e^{-\kappa(t+s)}}d
  [B_a(u,b_*)-B_a(b_*,b_*)-\partial_1 B_a(b_*,b_*)(u-b_*)]
        \,d\nu(s).
\]
Since \(\partial_1^2 B_a(u,b_*)=[k_a(u+b_*)-k_a(u-b_*)]/2\le0\),
this pointwise potential is nonpositive. Subtract the constant
arc profile in the Fourier features of (JR8) and expand the
squares. The exact difference equals \(\int\sum_i U_t(p_i)d\nu\)
plus the squared feature terms of (JR8) with \(p_i\) and
\(\sin(m\pi p_i)\) replaced respectively by their deviations from
the values at \(b_*\). The linear term in the total radial
potential cancels because the three mass deviations sum to zero
at each radius.

Keep this potential as a single joint linear moment. In the
squared-feature part, the degree \(n\) contribution is at most
\[
 d\rho^n(1+2n)\frac{\int f_n^2/J\,d\nu}{Z_n^2}\|z\|_H^2 .
                                                                  \tag{JR11}
\]
Indeed each scalar feature changes by at most \(m\pi|p_i-b_*|\)
for a sine, and by \(|p_i-b_*|\) for the zeroth angular mode.
Use weighted Cauchy–Schwarz and the factorial ratio bound in
(JR8). On \(x\ge2\), (JR5) bounds the numerator in (JR11) by
\(\Gamma(n+3/2)/[(9/250)(1+2\kappa)^{n+3/2}]\).
The inequalities
\(\Gamma(n+3/2)/n!\le\sqrt{n+1}\) and
\(n!/\Gamma(1+n/2)^2\le2^n\) follow from Jensen and the gamma
duplication formula. For the latter, the remaining ratio
\(\Gamma((n+1)/2)/[\sqrt{\pi}\Gamma(1+n/2)]\) is at most one
by the beta integral with second argument \(1/2\).
The resulting outer tail is bounded by an explicit sum of
\(O(n^{3/2})(24/25)^n\). On \(x\le2\) the first row term bounds
the numerator by a constant times \(4^n\), leaving a faster
tail from \(Z_n^2\). Thus the truncation bound divided by
\(\|z\|_H^2\) tends uniformly to zero. A directed approximation
can also approximate each retained radial feature in
\(L^2(d\nu/J)\) with an explicit relative error by the same
Cauchy–Schwarz bound. This relative truncation keeps the exact
potential, which still needs a directed radial enclosure in an
implementation.

## Finite radial programs with at most two extra atoms

Approximate each of the finitely many densities \(f_n/Z_n\) in
(JR8) in \(L^1(\nu)\) by a function constant on each of finitely
many common radial bins. Use the same approximation on the
integrable coefficient functions in any additional moment
constraints. For example, a projected residual has coefficients
\(J_0\), \(J_0q\), and \(J_0|q|^2\). Every coordinate error is bounded
uniformly over profiles by its density error times the supremum
of the associated mass function. Ordinary balance counts bin
masses exactly. Widen any approximated constraints by their
directed errors.

Within each bin retain the probability law of \(p(t)\) under
conditional \(\nu\). Every such law is realizable by an ordinary
profile on the nonatomic bin. Using only one mean profile per bin
could lose the sine moments in (JR8). Using the laws, the objective
is a convex squared norm of finitely many linear moments. There is
a maximizing tuple with at most two excess atoms beyond one atom
per bin, if ordinary balance is the only constraint across bins.
With \(r\) additional scalar moment constraints, there are at most
\(2+r\) excess atoms.

Here is a finite-dimensional proof. The bin moment ranges are
compact convex hulls of compact images of the mass triangle.
Take a maximizing moment tuple, and represent its bin moments
by finitely many atoms using Carathéodory's theorem. For bin \(j\)
with \(l_j\) atoms of positive weight, there are \(l_j-1\)
independent signed weight changes preserving the bin total.
If their combined dimension exceeds \(2+r\), a nonzero change
preserves the two independent ordinary balances and the \(r\)
extra moments. The feasible weight interval in this direction
has two endpoints and the starting point is between them.
Convexity of the objective gives an endpoint with at least the
starting value, and that endpoint loses at least one atom.
Iterate until the number of excess atoms is at most \(2+r\).
This also applies to inequality constraints by preserving their
particular attained moment values during the elimination.

Consequently, under ordinary balance the finite radial programs
approximate the supremum of the exact aligned objective with a
uniform error bound. Any further constraints approximated with
error give an upper test when their domains are widened accordingly.
A directed proof still has to cover the continuous masses and
weights of the remaining atoms.

The unresolved test at \(3/4\) is a directed upper cover for
profiles outside the neighborhoods of constant and pure
circular masses. It must include profiles that leave the
pointwise mass box on a set of radii of positive measure. If the
exact aligned optimum is positive on this region, the next test is
whether the three labels' arcs are compatible.
