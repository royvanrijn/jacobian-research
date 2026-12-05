# Angular mixing on the middle Gaussian annulus

Let \(I=\{1/4\le t\le2\}\) in the radial coordinate \(t=|x|^2/2\).
Every balanced planar maximizing three-cell partition at
\(r\in[.90,.97]\) has Gaussian mass greater than \(3/200\) from
each label in \(I\). Moreover its angular widths cannot be pure
at almost every radius in this annulus. In fact no balanced
partition on this band is maximizing if it has a circular
transition between two locally pure collars at any interior
radius in \(I\), regardless of the exterior labels.

These conclusions supply integrated label entry and exclude an
annular succession of pure layers. Pointwise entry of all three
labels remains open.

## An annular label-mass bound

Write \(O=I^{\mathrm c}\), \(P=T_r1_O\),
\(\delta=\gamma(O)-1/3\),
and \(\epsilon_i=\gamma(A_i\cap I)\).
For \(H=O\setminus A_i\), self-adjointness and positivity give
\[
\begin{split}
 S_r(A_i)
 &=\langle1_{A_i},T_r1_O\rangle
   +\langle1_{A_i},T_r1_{A_i\cap I}\rangle
   -\langle1_{A_i},T_r1_H\rangle\\
 &\le S_r(O)-\int_H P\,d\gamma+\int_{A_i\cap I}P\,d\gamma+\epsilon_i\\
 &\le S_r(O)-q_{\rm out}\delta+
                  (1+q_{\rm in}-q_{\rm out})\epsilon_i
\end{split}
\]
whenever \(P\ge q_{\rm out}\) on \(O\) and \(P\le q_{\rm in}\)
on \(I\).

For radial source parameter \(t\), the conditional law of the
other radius squared divided by two is a
\(\operatorname{Gamma}(n+1,d)\) mixture with
\(n\sim\operatorname{Poisson}(r^2t/d)\), \(d=1-r^2\).
Write \(F_a(\lambda)\) for its cumulative probability through
\(a\), with \(\lambda=r^2t/d\) and \(v_a=a/d\).
Its derivative in \(\lambda\) is
\[
 -G_a(\lambda)=-e^{-\lambda-v_a}
     \sum_{n\ge0}\frac{\lambda^n v_a^{n+1}}{n!(n+1)!}.
\]
This follows by subtracting consecutive Gamma cumulative
probabilities. The ratio \(G_b/G_a\), \(b>a>0\), increases with
\(\lambda\): the ratio of the two series' coefficients increases
strictly with their degree. Differentiating the ratio of the
series and pairing unequal degrees proves the assertion term by
term. Thus \(P=F_{1/4}+1-F_2\) has at most one critical point and
it must be a minimum. Its maximum on \(I\) is at an endpoint.
On \(O\), bound separately by \(F_{1/4}\) on the inner disk and
\(1-F_2\) on the outer region, using monotonicity in \(\lambda\).

[The directed mass check](check_three_cell_middle_annulus_mass.py) gives \(P> .35\) on \(O\) and \(P<.5\) on \(I\).
It also bounds \(S_r(O)\) by the positive exact radial expansion
\[
 S_r(O)=d\sum_{n\ge0}r^{2n}
       \big(\mathbb P_{\operatorname{Gamma}(n+1,d)}[O]\big)^2.
\]
Use the upper rate endpoint for that stability on each subinterval
and a tail at most \(r^{402}\).
The label stability of any global maximizer is at least
\(S_r(T)-2S_r(H)\), where \(H\) is a halfspace of mass \(1/3\).
Use the simplex value at the lower rate endpoint and the upper
halfspace integral at the upper endpoint. The resulting lower
bound on \(\epsilon_i\) exceeds \(3/200\).

## A circular cut has a free improving deformation

Use physical radius \(R\), write \(d=1-r^2\), and let
\(\ell(S)=S e^{-S^2/2}\).
Let \(W(R,S)=d^{-1}e^{-r^2(R^2+S^2)/(2d)}\) and
\(k=rR/d\). The radial operator has kernel
\(W(R,S)I_0(kS)\) against the radial measure \(\ell(S)dS\).
For \(R>0\) the sign of its \(R\) derivative is that of
\[
 S\,I_1(kS)/I_0(kS)-rR .
\]
The ratio \(I_1/I_0\) is strictly increasing on positive arguments
because it is the mean cosine under the exponential angular law,
whose derivative is the strictly positive variance of cosine.
The derivative of the radial kernel therefore changes sign once,
from negative to positive. Its radial integral is zero since
constants are preserved.

For any contrast of two label indicators, the angular average is
a radial contrast in \([-1,1]\). Its smoothed radial derivative in
absolute value is consequently bounded by the largest derivative
obtained by taking a radial disk with contrast one and its
complement with contrast minus one. For a disk of radius \(S\)
the radial Gaussian convolution derivative in absolute value is
\[
 r\,\ell(S) W(R,S)I_1(kS).
\]
Differentiate in the observation direction and integrate by parts
over the source disk, which gives the circle integral against its
normal cosine. Hence the averaged normal derivative of a label
contrast at \(R\) is bounded by the supremum of twice this
quantity over \(S>0\).

Put \(H(S)=S e^{-S^2/(2d)} I_1(kS)\).
The modified Bessel identity \((x I_1(x))'=xI_0(x)\) gives
\[
 (\log H)'(S)=-S/d+k I_0(kS)/I_1(kS).
\]
Since its second term is decreasing, \(\log H\) is strongly
concave with coefficient \(1/d\). Complete the square in the
upper tangent parabola at \(R\), obtaining
\[
 \log\frac{\sup_S H(S)}{H(R)}
 \ \le\ \frac{t}{d}
     \left(r\frac{I_0(2rt/d)}{I_1(2rt/d)}-1\right)^2 .
\]
[The directed circle check](check_three_cell_middle_annulus_circle.py) proves that the upper bound is less than
\(-\log r-.01\) throughout \([.90,.97]\times[1/4,2]\).
The verifier uses the monotone ratio at the two endpoint
arguments of each rectangle, before evaluating the remaining
scalar bound. This avoids interval cancellation between
the two growing Bessel functions.

Now suppose \(B\) has label \(i\) on a pure collar just inside
\(R\) and label \(j\) on a pure collar just outside \(R\).
Use the radial mass coordinate \(u=1-e^{-R^2/2}\), in which the
Gaussian polar measure is \(du\,d\sigma(\theta)\).
Move the cut from \(u_0\) to \(u_0+\epsilon f(\theta)\), where
\(f=\cos\theta\) or \(\sin\theta\). For small \(\epsilon\) the
variation stays inside the collars. Its mean is zero, so it
preserves the label masses exactly. Average the stability gain
for the two signs of \(\epsilon\). For each \(f\) the quadratic
coefficient is
\[
 \int \partial_u(T_r1_{B_i}-T_r1_{B_j})(u_0,\theta)f^2\,d\sigma
 +2\iint M_r(R\theta,R\eta)f(\theta)f(\eta)
                           \,d\sigma(\theta)d\sigma(\eta).
\]
This follows by integrating the score through the thin signed
transfer strip, and using the continuous Mehler kernel for the
quadratic term. Taking both signs cancels the first-order term for arbitrary
\(B\). The exchange transfers mass directly between the two collar labels.

The sum of the two Fourier coefficients has first term the
averaged \(u\) derivative, bounded below by
\(-2r W(R,R)I_1(kR)\sup H/H(R)\).
The kernel integral in the second term sums to
\(2W(R,R)I_1(kR)\), since the first cosine and sine are its first
harmonic eigenfunctions. The directed Bessel bound therefore
makes the sum strictly positive. For one mode the averaged gain
is positive for sufficiently small displacement, and at least
one of its two signs strictly improves stability.

## Consequence for a purely radial middle annulus

Suppose a maximizing partition were purely radial at almost
every \(t\in I\). Its adjusted pair scores are real analytic and
none are identically zero by injectivity of Gaussian smoothing.
There is some direction on which all three adjusted contrasts
are nonidentically zero functions of the radial coordinate.
Take for each pair a radius where its angular restriction is
nonzero, and avoid the union of the finite angular zero sets
there. On that chosen ray all three pair contrasts have only
finitely many zeros in the closed interval of physical radii
corresponding to \(I\). Off those radii the unique winning label
on the ray agrees with the pure label on almost every whole
circle. Indeed a strict contrary winner at the ray point would
persist on an angular neighborhood, contradicting purity and the
almost-everywhere wedge winner rule. This uses Fubini to choose
the full-measure set of radii on which all angular assignments
obey the winner inequalities. Thus the pure radial label changes
only at a finite list of radii, and each jump has two pure
neighboring collars. The annular mass bound makes each label
appear with positive measure. There must then be an interior
jump, ruled out by the finite deformation above.

By compactness of actual balanced maximizers on the compact
correlation band, the annular mixing
\(\int_I(1-\sum_i p_i^2)\,d\nu\) has a strictly positive infimum.
A zero-limit sequence would converge strongly after dimension
reduction and passage to a subsequence, giving a purely radial
maximizer on the annulus. This yields a qualitative uniform bound on the integral.

## Local-winner limitation

A full-rank example can have a pure middle subannulus that
satisfies the local winner equation. Let \(D\) be the central Gaussian disk of mass \(1/3\),
and initially split its exterior by sign of the first coordinate.
Remove from \(D\) a downward wedge of angular width \(1/6\)
on the radial interval with Gaussian radial survival coordinates between
\(2/3\) and \(53/75\). Add an upward width-\(1/6\) wedge on the
interval with survival coordinates between \(47/75\) and \(2/3\).
Call the modified disk cell 3 and still split its complement
by sign of the first coordinate. Both moves have mass \(1/150\).
Reflection in the second-coordinate axis preserves cell 3 and
interchanges the others, so all masses are \(1/3\).

The second centroid coordinate of cell 3 is at least
\[
 \frac{\sqrt{2\log(75/53)}+\sqrt{2\log(3/2)}}{50\pi}.
\]
Each of the other second coordinates is minus half this
coordinate. Their first coordinates are opposite, each of
absolute value at least \(e^{-1/2}/\pi\) from the unaffected
exterior beyond \(t=1/2\). The centroid matrix thus satisfies
\(\lambda_{\min}(C^{\mathsf T}C)>.00018>1/32000\).

At every \(t\in[1/4,57/200]\), the profile is entirely label 3.
It satisfies its own unadjusted winner equation at every point
there, uniformly over \(r\in[.90,.97]\). Indeed cell 3 contains
the entire disk \(t\le\log(75/53)\). The conditional Gaussian
probability of that inner disk decreases with source radius
by the Poisson mixture law, and [the directed fixture check](check_three_cell_middle_annulus_local_winner.py) at
\(t=57/200\) gives probability \(>.5167\) throughout the band.
Thus the third score exceeds half and is the unique winner
on this whole subannulus. The verified winner condition is confined
to that subannulus.

Replay the three enclosures from the repository root.

    .venv/bin/python -B research/plurality-stability/check_three_cell_middle_annulus_mass.py
    .venv/bin/python -B research/plurality-stability/check_three_cell_middle_annulus_circle.py
    .venv/bin/python -B research/plurality-stability/check_three_cell_middle_annulus_local_winner.py
