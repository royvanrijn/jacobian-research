# An explicit interior cutoff for the initial homogeneous trinomial window

If one column of an ordinary homogeneous bivariate trinomial has both
exponents at least \(2\cdot10^{30}\), its factorial moments at orders
\(1,2,3\) have no common nonzero coefficient direction. The coefficients
may belong to any characteristic-zero field. The cutoff is obtained by
a bounded-angular-span reduction and one local comparison with a
Gaussian system. There are no nested width selections.

In conjunction with the [integral axis sieve](SFC_HOMOGENEOUS_TRINOMIAL_INTEGRAL_AXIS_SIEVE.md),
an exhaustive computation can now use any axis offset cap at least
\(2\cdot10^{30}-1\). This cutoff is far too large to imply that the
finite residual has been checked.

## 1. A fixed angular diameter suffices

Use the shifted angular coordinate \(\xi_D(e)\), normalized beta
densities \(f_e\) and pure moments \(J_m(e)\) of the
[separated support argument](SFC_HOMOGENEOUS_ANGULAR_SEPARATION.md).
We show that every failing triple has angular diameter less than 44.
If both adjacent distances are at least 12, the separated-support
theorem applies. Otherwise let the nearer pair have distance
\(0<\delta<12\), and suppose its distance to the other column is
\(W\ge32\). We eliminate that singleton, call the pair densities
\(f,g\), and order them by \(z=\int f^2\ge y=\int g^2\).
Write \(r=\int f^3\), \(q=\int g^3\), \(x=\int s^2\),
\(p=\int s^3\) for the corresponding pair and singleton moments.
Also put \(u=\int fg\) and \(v=\int fg^2\).

Delete the mixed moments of the singleton with the pair and denote the
resulting remainder by \(S_{\mathrm{sep}}\), with \(S=-R\) in
the singleton-eliminated chart. The
[beta pair comparisons](SFC_HOMOGENEOUS_TRINOMIAL_BOUNDED_TRANSLATIONS.md#sign-in-the-original-endpoint-chart)
give \(u\le y\), \(v/q\le u/y\) and \(r/q\ge(z/y)^2\).
The three pure pair contributions and the singleton term are
\[
 S_{\mathrm{sep}}=(y+x)^2r+2(z+x)(u+x)q-3(z+x)(y+x)v
       +[(z-y)(y+x)+2(z+x)(y-u)]p .
\]
The first three terms, divided by \(q\), are at least
\[
 x(y+x)(z/y-1)+(z+x)(1+3x/y)(y-u)
       +(y+x)^2(z/y)(z/y-1).
\]
Since \(z\ge y\), their sum is at least \((y+x)(z-u)q\).
The singleton term has the same lower bound with \(p\) in place of
\(q\). By the mixed beta moment estimate (2) of the separated-support
proof, \(u\le\sqrt{zy}e^{-\delta^2/8}\), whence
\[
 \frac{S_{\mathrm{sep}}}{\delta^2}
 \ \ge\ \frac{y(x+y)(p+q)}{152}.
 \tag{1}
\]
Here \(z-\sqrt{zy}e^{-s}\) increases for \(z\ge y\), and
\(1-e^{-s}\ge s/(1+s)\) at \(s=\delta^2/8\).

To control the deleted moments uniformly even at small \(\delta\),
put \(X=f-s\) and \(Y=g-s=X+\delta H\), where \(H=(g-f)/\delta\).
Use \(a,b,c\) for the integrals of \(X^2,XH,H^2\) and \(d,e,f_*,g_*\)
for those of \(X^3,X^2H,XH^2,H^3\). Direct expansion of
\(S=C^2D+ABG-ACF\) gives
\[
 \begin{split}
 S/\delta^2={}&3a^2f_*-6abe-acd+4b^2d\\
 &+\delta(2a^2g_*-6ace+4bcd)\\
 &+\delta^2(2abg_*-3acf_*+c^2d).
 \end{split}
 \tag{2}
\]
The same identity holds for the decoupled model, since deletion applies
to a multilinear moment tensor.

Here are limits for the beta derivatives needed in (2). Let \(I\) be
a mixed beta moment of \(m\le3\) densities, let \(T\) be their shifted
angular diameter, and take \(k\le3\) derivatives in distinct arguments.
Then
\[
 |\partial^k I|\le [16(1+T)]^k I.
 \tag{3}
\]
For a first log derivative in the argument \(e_i\), the left-coordinate
contribution is
\[
 w(e_i)\bigl(\psi(m\bar e+1)-\psi(e_i+1)\bigr),\qquad
 w(e)=\sqrt{(e+1)(D-e+1)/(D+2)}.
\]
There is a right-coordinate contribution of opposite sign with the
complementary exponents. Subtract \(\log m\) in each contribution.
Convexity of log Gamma and its recurrence give
\(0\le\log(v+1)-\psi(v+1)\le1/(v+1)\) at \(v\ge0\).
Thus the part \(\psi(m\bar e+1)-\log m-\psi(\bar e+1)\) has
absolute value at most \(4/(\bar e+1)\).
The series for \(\psi_1\) gives \(\psi_1(t)\le2/t\) for \(t\ge1\).
Consequently the remaining difference in the two digammas is
bounded by \(2|\log((e_i+1)/(\bar e+1))|\). If \(v,\bar v>0\) and
\(v/\bar v\le m\), then
\[
 \sqrt v\,|\log(v/\bar v)|\le2\sqrt m\,|\sqrt v-\sqrt{\bar v}|.
\]
This follows from \(\log t\le t-1\) on whichever ratio of square
roots is at least one. The derivative of \(\sqrt{e+1}\) in \(\xi_D(e)\)
has magnitude at most \(1/2\), and so does its reflected counterpart.
Using \(w(e_i)\le\sqrt{e_i+1}\) bounds the two contributions together
by \(8\sqrt{m}+4\sqrt{m}T\le14(1+T)\).

The second log derivative in two distinct variables is bounded by 4
and the third by 6. For the left coordinate use the bounds
\(\psi_1(v)\le2/v\), \(|\psi_2(v)|\le3/v^2\) at \(v\ge1\) from
the polygamma series, and
\(\prod_{i\in E} w(e_i)\le(1+\sum_i e_i)^{|E|/2}\).
The right coordinate obeys the same bounds. Differentiating the
exponential through order three proves (3). The divided difference \(H\)
averages such first derivatives over the pair interval separately in
each argument.

All pure pair tuples used this way have \(T\le12\).
Equation (3) and the pure-moment comparison (3) in the separated-support
proof bound them by \(3500(16\cdot13)^3\) times \(y\) or \(q\) in the
respective row. For a tuple mixing the singleton and at least one
point of the pair interval, its diameter \(T\) is at least \(W\).
Equations (3) and (4) of the separated-support bounds, together
with (3) here, bound each term by
\[
 E(W)=4\cdot10^8(1+W)^5e^{-W^2/8}
\]
times \(y\) or \(q\). Indeed the tuple bound relative to its
smallest pure moment is \(21(1+T)^2 e^{-T^2/8}\) before derivatives.
At any pair point the pure moments are at most \(3500\) times
\(y,q\), and \(3500\cdot21\cdot16^3<4\cdot10^8\).
The function of \(T\) is decreasing for \(T\ge32\).

It follows that the seven moment entries in (2), either full or
decoupled, have absolute value at most \(10^{12}\) times \(x+y\) in
row two and \(p+q\) in row three. The errors between the two systems
are at most \(8E(W)\) times \(y\) or \(q\). There are at most eight
signed summands before division and averaging. The pure moments
satisfy \(x^2\le p\le2x^2\), \(y^2\le q\le2y^2\), by the
separated-support proof, so \(q(x+y)\le3y(p+q)\).
Each product in (2) has two second and one third moment entries.
Telescoping them gives
\[
 |S-S_{\mathrm{sep}}|/\delta^2
 \le 10^{30} E(W)\,y(x+y)(p+q).
\]
The absolute sum of the coefficients in (2) is at most \(1022\)
for \(\delta\le12\). The numerical inequality
\(152\cdot10^{30} E(32)<1\) follows even on replacing
\(e^{-128}\) by \((3/8)^{128}\), since \(e>8/3\).
Thus (1) excludes a common zero. The same proof applies when the
singleton is first rather than last, as we may choose its elimination
chart for this nonvanishing assertion.

## 2. A uniformly conditioned Gaussian comparison

Let every column have smaller exponent at least \(H=10^{30}\), and
suppose its shifted angular diameter is at most 44. In the unshifted
angle \(\eta(e)=2\sqrt D\arcsin\sqrt{e/D}\), the diameter is at most 45,
since \(\eta'(e)/\xi_D'(e)\le 1+1/H\) on the cluster interval.
Use the Gaussian model from the
[uniform corner proof](SFC_UNIFORM_HOMOGENEOUS_TRINOMIAL_INITIAL_CORNER.md#2-gaussian-moment-systems-for-at-most-three-nodes).
In degrees \(m=2,3\) its Gram matrix
\(M_m=(e^{-(t_i-t_j)^2/(2m)})\) has
\[
 \det M_m\ge
 \frac{a^2}{m+a^2}\frac{b^2}{m+b^2}
       \frac{a^2+b^2}{2m+a^2+b^2},
 \tag{4}
\]
where \(a,b\) are the two adjacent unshifted angular distances.
Indeed put \(x=a^2/m,y=b^2/m,z=ab/m\). The determinant is
\((1-e^{-x})(1-e^{-y})-e^{-x-y}(1-e^{-z})^2\).
The second term as a fraction of the first is at most
\(xy/((e^x-1)(e^y-1))\le(1+(x+y)/2)^{-1}\).
Also \(1-e^{-x}\ge x/(1+x)\), proving (4).

Choose the raw basis when both distances are at least one. If exactly
one distance is less than one, use the first divided difference there,
one raw member of the pair and the raw singleton. If both are less
than one, use the Newton triple. Then the Gram determinant in the
chosen basis is uniformly at least \(1/256\) in both degrees.
In the first case (4) gives \(1/64\). In the second it is divided
by the square of the one small distance and gives \(1/112\).
In the third the denominator is \(a^2 b^2(a+b)^2\), and
\((a^2+b^2)/(a+b)^2\ge1/2\) gives \(1/256\).
The Gaussian Fourier representation of \(M_2\) bounds the squared
norms of a raw function and its first and second divided differences
by \(1,1/2,3/16\) respectively, by averaging derivatives of the
character and their moments. Subtract one raw function from each of
the other raw functions, if any, to give two basis vectors on the
first-zero plane. The trace of its Gaussian quadratic \(Q_{\rm G}\)
is at most \(8,9/2,11/16\) in the three cases respectively.
The determinant of this block dominates the determinant of the
whole Gram matrix, by the Schur complement and the unit norm of
the raw function used for elimination. Combining the casewise
bounds, the least eigenvalue of the block is at least \(1/512\).

The cubic also has a uniform lower bound on the Gaussian isotropic
lines in the normalization \(v^*Q_{\rm G}v=1\). This estimate can be
computed in the raw first-zero plane, whose three coefficients
are \(c_0,c_1,c_2\) with sum zero. Put
\[
 P=\prod_{\zeta\in\{a,b,a+b\}}(1-e^{-\zeta^2/4}).
\]
Writing each coordinate as a real linear form on this plane and using
the \(2\)-by-\(2\) inverse quadratic matrix gives
\[
 |c_0c_1c_2|^2=P/(\det Q_{\rm raw})^3 .
 \tag{5}
\]
Indeed, for \(c_0,c_1\) as coordinates the three adjugate quadratic
values at the rows for \(c_0,c_1,-c_0-c_1\) are the three pairwise
squared differences \(2(1-e^{-\zeta^2/4})\). For any real linear row
\(\ell\), its squared modulus at a unit \(Q_{\rm raw}\)-isotropic
vector is \(\ell Q_{\rm raw}^{-1}\ell^\mathsf{T}/2\), by the
orthogonality and equal \(Q_{\rm raw}\)-length of its real and
imaginary parts. This proves (5).

The determinant proof of (4), keeping the factors \(1-e^{-x}\)
and \(1-e^{-y}\), gives \(\det M_3\ge P/4\).
For the remaining factor use
\[
 \frac{a^2+b^2}{6+a^2+b^2}\ge\frac{(a+b)^2}{12+(a+b)^2}
       \ge\frac{1-e^{-(a+b)^2/4}}{4}.
\]
The last step follows from \(t/(3+t)\ge(1-e^{-t})/4\), by using
\(1-e^{-t}\le t\) for \(0\le t\le1\) and \(1-e^{-t}\le1\) otherwise.
Moreover \(\det Q_{\rm raw}\le20P\). The adjacent differences give
another unimodular basis for the raw first-zero plane, and their
squared norms bound the determinant by
\(4(1-e^{-a^2/4})(1-e^{-b^2/4})\). This suffices if \(a+b\ge1\)
since \(1-e^{-1/4}\ge1/5\). If \(a+b\le1\), divide each adjacent
difference by its spacing. They are averages of the first derivative
of the Gaussian Fourier character on the two intervals, with the
same orientation. The first average has squared norm at most
\(1/2\). The difference of the averages has squared norm at most
\(3(a+b)^2/16\), since the second derivative has norm \(\sqrt{3/4}\)
and the mean distance between the two intervals' points is \((a+b)/2\).
Consequently \(\det Q_{\rm raw}\le3a^2 b^2(a+b)^2/32\), while
\(P\ge a^2b^2(a+b)^2/125\) by \(1-e^{-t}\ge t/(1+t)\).
Equation (5) and the Gaussian cubic formula now give the
basis-independent lower bound
\[
 |F_{3,\rm G}(v)|\ge 3/(4\cdot20^{3/2}).
 \tag{6}
\]

Suppose the exact normalized beta moment entries in the selected,
pre-elimination basis are within \(\epsilon=1.2\cdot10^{-8}\) of
the Gaussian entries. The first forms are identical. In the first-plane
basis the quadratic changes by at most \(8\epsilon\) in operator norm.
Hence the exact quadratic \(Q\) lies between
\((99/100)Q_{\rm G}\) and \((101/100)Q_{\rm G}\) in quadratic-form order,
and its least eigenvalue is at least \(1/520\).
At an exact isotropic vector \(v\) with \(v^*Qv=1\), each real
linear form has squared modulus \(\ell Q^{-1}\ell^\mathsf{T}/2\).
Thus its modulus is at least \(\sqrt{100/101}\) times its modulus on
a Gaussian isotropic vector normalized by \(Q_{\rm G}\).
The Gaussian cubic is a product of three real linear forms, so
(6) gives \(|F_{3,\rm G}(v)|>1/150\) on this exact isotropic locus.
The cubic's change there is at most \(8(1040)^{3/2}\epsilon<1/300\):
each tensor entry changes by at most \(8\epsilon\) after eliminating
the first form, and \(|v_1|+|v_2|\le\sqrt{2\cdot520}\).
This excludes a common zero of the three exact forms.

## 3. Explicit beta kernel error

Let \(c\) be the leftmost exponent and write \(s=\sqrt{c(D-c)/D}\).
In unshifted angular displacement \(t\), the exponent extends
analytically as \(e(t)=D\sin^2((\eta(c)+t)/(2\sqrt D))\).
Consider the unit complex disk about each real point of \([0,45]\).
On their union \(|t|\le46\), \(|\operatorname{Im}t|\le1\) and
\(|e''(t)|\le1\). Hence for \(y=e(t)-c\),
\[
 |y-st|\le1058,\qquad |y|\le47s,\qquad
 |y|/c,\ |y|/(D-c)\le47/\sqrt H.
\]
The same bounds apply to averages of such \(y,t\).
For \(F(e)=e\log e+(D-e)\log(D-e)\), the second derivative at \(c\)
is \(1/s^2\) and on the segment from \(c\) to \(c+y\) the absolute
third derivative is at most \(4/c^2+4/(D-c)^2\). Consequently
\[
 |F(c+y)-F(c)-F'(c)y-t^2/2|< 2.11\cdot10^5/\sqrt H.
\]
The two contributions are bounded respectively by
\(\frac23\cdot47^3\cdot2/\sqrt H\) for the third-order remainder
and \(93\cdot1058/(2s)\) for replacing \((y/s)^2/2\) by \(t^2/2\).
Thus the Jensen exponent in the exact kernel differs from the
Gaussian exponent by less than \(1.27\cdot10^6/\sqrt H\).

For the width \(h(e)=\sqrt{e(D-e)}/D^{3/2}\), the modulus of
\(\log(h(c+y)/h(c))\) is at most \(94/\sqrt H\). Binet's integral
in the [effective axial reduction](SFC_HOMOGENEOUS_TRINOMIAL_AXIS_DEGREE_SIEVE.md#3-making-the-absolute-bound-effective)
gives the complex bound \(|\mathcal R(w)|\le3/\operatorname{Re}w\)
for \(\operatorname{Re}w>0\). It follows that \(|r_{D,m}(c+y)|\le
16/H\) in the uniform corner kernel formula. All these estimates
apply also for \(m=1\). Normalize each density by its first integral,
and use the common positive row factor that replaces the normalized
densities with \(g_e K_{D,1}(c)/K_{D,1}(e)\), where \(g_e,K_{D,m}\)
are the functions of the uniform corner proof. Then divide each row
by \(\sqrt{2\pi/m}\,h(c)\). The resulting exact kernel differs by a
multiplicative \(\exp E\) from its Gaussian kernel with
\(|E|<1.4\cdot10^6/\sqrt H\). This includes the extra correction
for each \(K_{D,1}(c)/K_{D,1}(e)\), whose log has modulus at most
\(94/\sqrt H+32/H\). The normalized first kernel equals one, after
division by its constant if needed.

The modulus of the Gaussian kernel on these polydisks is at most
\(e^2\), since all the imaginary parts are in \([-1,1]\).
The absolute kernel error is therefore at most \(1.2\cdot10^7/\sqrt H\),
using \(|e^E-1|\le |E|e^{|E|}\), \(e^2<8\) and \(e^{|E|}<15/14\).
Cauchy's estimate at radius one gives this same bound on each derivative
divided by the product of its factorials. Averaging over the divided
difference simplices therefore preserves the bound in every selected
moment entry. With \(H=10^{30}\) this is the error used in Section 2.

Finally, if one exponent pair has both entries at least \(2H\), then all
pairs in a shifted angular cluster of diameter at most 44 have both
entries at least \(H\). This follows by the \(1/2\)-Lipschitz bound
for both \(\sqrt{e+1}\) and \(\sqrt{D-e+1}\) in \(\xi_D\), since
\(\sqrt{2H+1}-22>\sqrt{H+1}\). The separated case is handled by
Section 1 and the close case by Sections 2–3. The characteristic-zero
assertion follows by rationality of the polynomial moment equations
and the Nullstellensatz on projective charts.

The [internal algebra and constants replay](verify_sfc_trinomial_explicit_interior.py)
checks (2), the Gaussian determinant identity, and the final rational
inequalities. The functional estimates and the coverage argument are
the written proof above. The replay uses Python 3.12.3 and SymPy 1.14.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_trinomial_explicit_interior.py
~~~
