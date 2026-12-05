# Cyclic purification tests with a shared radial trace

Let \(f=1_A\) be an ordinary balanced planar three-partition,
and let \(T\) be a labeled centered simplex. Choose the simultaneous
\(120^\circ\) physical rotation and label shift \(G\) fixing \(T\),
write \(P=(I+G+G^2)/3\), \(F=Pf\), \(H=f-F\), and set
\(B=S_r(H)\). The quadratic \(S_r\) is summed over the three
labels, including for signed perturbations. Write
\[
  \mathcal L=S_r(T)-S_r(F),\qquad
  M(R)=\int |H(R,\theta)|^2\,d\sigma(\theta)
       =1-\int |F(R,\theta)|^2\,d\sigma(\theta),\qquad
  d\nu(R)=R e^{-R^2/2}\,dR .
\]
The two definitions of \(M\) agree by the three-point orbit
covariance. Equal-width circular rearrangement gives
\(\mathcal L\ge0\), and stability at least that of \(T\) gives
\(\mathcal L\le B\) by orthogonality. These conditions require
neither stationarity nor a correlation derivative restriction.
[Radial trace and shared spectrum](THREE_CELL_CYCLIC_RADIAL_TRACE.md)

## A balanced perturbation retaining every signed odd harmonic

For every equivariant real label field \(a\) with sum zero and
\(|a_i(x)|\le F_i(x)\), the fields \(F+a\) and \(F-a\) are
simplex-valued, equivariant and balanced at every radius.
They are valid for the fractional equal-width rearrangement
comparison at \(r\). Adding their two comparisons with \(T\) gives
\[
 \mathcal L\ \ge\ S_r(a).
 \tag{CG1}
\]
The stronger individual comparisons give
\(\mathcal L\ge S_r(a)+2|\langle a,T_rF\rangle|\).

For a real zero-label-sum field encode the labels by
\(z_a=a_1+\omega a_2+\omega^2a_3\) for \(\omega=e^{2\pi i/3}\).
Then \(S_r(a)=(2/3)\langle z_a,T_rz_a\rangle\) with the complex
\(L^2(\gamma_2)\) inner product. The possible pointwise \(F\) have
one of the three unordered patterns
\((1,0,0)\), \((2/3,1/3,0)\), and \((1/3,1/3,1/3)\).
For each \(\psi\in[0,2\pi)\), choose the \(a^\psi\) maximizing
\(\Re(e^{-i(\theta+\psi)}z_a)\) at each \((R,\theta)\).
On the first pattern the choice is zero. On the second it is an
endpoint of the segment with \(z_a=\pm(\omega^i-\omega^j)/3\)
for the two supported labels. On the third it is a vertex of the
regular hexagon consisting of all six such differences. Break
ties by a measurable equivariant choice on orbit representatives.
The scores and the feasible set transform by the same rotation
under \(G\), so this gives an admissible \(a^\psi\) in (CG1).

For \(m=1+6k\), \(k\in\mathbb Z\), let
\(\widehat z_{a^\psi,m}(R)=\int e^{-im\theta}z_{a^\psi}(R,\theta)
\,d\sigma(\theta)\). Both the segment and the hexagon have
nonzero vertices of modulus \(1/\sqrt3\), with angles
\(\vartheta\in\pi/6+(\pi/3)\mathbb Z\). On a segment the maximizing
vertex is \(e^{i\vartheta}\operatorname{sgn}(\cos(\theta+\psi-\vartheta))
/\sqrt3\). Its \(m\)-th Fourier coefficient in \(\theta+\psi\) is
\[
 \frac{2\sin(m\pi/2)}{\pi m\sqrt3}\,e^{i(1-m)\vartheta}
 =\frac{2}{\pi m\sqrt3}.
\]
For the hexagon integrate over the six intervals of length
\(\pi/3\) in which each vertex wins. The corresponding coefficient
is \(6\sin(m\pi/6)e^{i(1-m)\vartheta}/(\pi m\sqrt3)
=\sqrt3/(\pi m)\).
The two nonzero coefficients are in the same ratio as the respective
pointwise fractionalnesses \(1-|F|^2=4/9,2/3\).
Writing \(c_1=3\sqrt3/(2\pi)\), Fubini now gives
\[
  \mathbb E_\psi\big[e^{-im\psi}\widehat z_{a^\psi,m}(R)\big]
       =\frac{c_1}{m}M(R).
\]
Here the expectation is with uniform \(\psi\) and uses the same
field \(a^\psi\) for all harmonics. The angular decomposition of
the Mehler operator uses the positive radial operators
\[
 K_{r,j}(R,S)=
 \frac{e^{-r^2(R^2+S^2)/(2(1-r^2))}}{1-r^2}
       I_j\!\left(\frac{rRS}{1-r^2}\right)
\]
against \(\nu\). Here \(I_j\) is the \(j\)-th circular Fourier
coefficient of \(e^{a\cos\theta}\). Positivity in each block
follows by restricting the positive self-adjoint Mehler operator
to that angular mode. Its quadratic form is unchanged by
multiplying the radial coefficient by \(e^{-im\psi}\).
Average (CG1) and apply Jensen in each block to obtain the exact
shared radial test
\[
 \boxed{\quad
   \mathcal L\ \ge\
   \frac{9}{2\pi^2}
     \sum_{m\equiv1\pmod6}\frac1{m^2}
       \langle M,K_{r,|m|}M\rangle_{L^2(\nu)} .
   \quad}
 \tag{CG2}
\]
Finite subsums suffice, and the full result follows by monotone
convergence. This is a joint two-radius constraint on the actual
trace, with all summands coming from the same phase family.

The first Hermite radial coefficient in the first harmonic uses
the unit function \(R/\sqrt2\) and eigenvalue \(r\). In particular,
if \(S_r(A)\ge S_r(T)\),
\[
 \int R M(R)\,d\nu(R)\le\frac{2\pi}{3\sqrt r}\sqrt B,\qquad
 \|H\|_2^2\le\left(\frac{\pi\sqrt B}{\sqrt{3r}}\right)^{2/3}.
 \tag{CG3}
\]
For the second inequality let \(m_0=\int M\,d\nu\). Since
\(M\le2/3\), its mass at radius at most \(s\) is bounded by
\(s^2/3\). Integrate \((m_0-s^2/3)_+\) in \(s\) to obtain the lower
bound \(2m_0^{3/2}/\sqrt3\) for the first radial moment.

## A sharper first-mode cost on each circle

Use \(z_F=F_1+\omega F_2+\omega^2F_3\). For any phase \(\psi\)
write the loss from the optimal simplex first moment in this
direction as \(c_1-\Re(e^{-i\psi}\widehat z_{F,1}(R))\).
The reference angular score at angle \(\theta+\psi\) is the
maximum of the three root projections. If the distance to the
nearest reference sector edge is \(z\in[0,\pi/3]\), the two largest
root projections differ by \(\sqrt3\sin z\). Thus the loss on
the two-label fractional type is at least \(u(z)=\sin z/\sqrt3\).
On the all-thirds type the loss is \(v(z)=\cos(\pi/3-z)\).
Their difference satisfies \(v-u=\cos(z-\pi/6)/\sqrt3\ge1/2\).

Let \(s\) be the circular fraction of both fractional types
combined, and \(s_3\) the fraction of all-thirds. Since \(u\)
increases and \(z\) is uniform on \([0,\pi/3]\), the loss is
at least
\[
 g(s)+\tfrac12s_3,\qquad
 g(s)=\frac{\sqrt3}{\pi}\big(1-\cos(\pi s/3)\big).
\]
At fixed \(M=(4s+2s_3)/9\) this lower bound equals
\(g(s)-s+9M/4\) and decreases in \(s\), since \(g'(s)\le1/2\).
Use \(s\le\min(9M/4,1)\). For \(M\le4/9\), the lower bound is
\(g(9M/4)\ge a_0 M^2\), with \(a_0=81\sqrt3/(32\pi)\) by the
decreasing ratio \((1-\cos u)/u^2\) on \([0,\pi/3]\).
For \(M\ge4/9\), it is \(g(1)-1+9M/4\) and still dominates
\(a_0 M^2\), since equality holds at \(4/9\) and \(2a_0 M<9/4\).
This gives, for every phase and almost every radius,
\[
   c_1-\Re(e^{-i\psi}\widehat z_{F,1}(R))
       \ \ge\ a_0 M(R)^2 .
 \tag{CG4}
\]

On \([.90,.91]\) use the optimized cyclic angular extraction
\[
 \mathcal L\ge k_r(c_1^2-|c_F|^2),\qquad
 d\mu_\sigma(R)=\frac{R^2e^{-R^2/(2\sigma)}}{\sqrt{\pi/2}\,\sigma^{3/2}}\,dR,
 \qquad
 c_F=\int\widehat z_{F,1}(R)\,d\mu_\sigma(R),
\]
where \(\sigma=(1-r^2)/(1+3r/16)\) and
\(k_r=\pi r(1-r^2)/(6(1+3r/16)^3)\).
This is (PA4) applied to the equal-width field \(F\).
With the phase of \(c_F\) in (CG4) and \(\mathcal L\le B\) we get
\[
 B\ \ge\
 a_0 k_r\left(c_1+\sqrt{[c_1^2-B/k_r]_+}\right)
              \int M^2\,d\mu_\sigma .
 \tag{CG5}
\]
[Optimized cyclic angular extraction](THREE_CELL_PHYSICAL_ORBIT_ANGULAR_MIXING.md#pa4-optimized-two-mode-extraction-with-the-same-chirality-merges)

## Noncyclic defect must reach outside radius \(0.457\)

Let \(d=1-r^2\) and define the nonnegative radial function \(V_r\)
by
\[
 V_r(R)^2=\frac{2(e^{rR^2/(1+r)}-1)
         +(e^{-(r^2+r/2)R^2/d}-1)-6(e^{-r^2R^2/(2d)}-1)}{3d}.
\]
The following bound retains the zero mean and noncyclic projection:
\[
         \sqrt B\ \le\ \sqrt2\int V_r(R)M(R)\,d\nu(R).
 \tag{CG6}
\]
To see this, write \(\Phi_x=M_{\sqrt r}(x,\cdot)\) for the
Gaussian-relative kernel viewed as an \(L^2(\gamma_2)\) feature.
Its kernel inner product is \(M_r(x,y)\). Balance gives
\(\int H\,d\gamma_2=0\), and commutation gives
\(PT_{\sqrt r}H=0\). Thus
\[
 T_{\sqrt r}H=\int (I-P)\big((\Phi_x-\Phi_0)H(x)\big)\,d\gamma_2(x).
\]
For a centered label vector \(v\), the nontrivial cyclic relabeling
satisfies \(v\cdot Lv=-|v|^2/2\). The squared feature norm after
projection is then
\[
 |v|^2\left(
  M_r(x,x)+M_r(0,0)-2M_r(x,0)
             -\frac{M_r(x,x)-M_r(x,R_{120}x)}3\right)
 = |v|^2 V_r(|x|)^2 ,
\]
where \(R_{120}\) is physical rotation through \(120^\circ\).
This also proves nonnegativity of the displayed formula for \(V_r^2\).
Apply the triangle inequality. On an orbit with two transported
labels, the centered norm of \(H\) averages
\(4\sqrt2/9=\sqrt2(1-|F|^2)\); on an all-distinct transported
orbit the norm is \(\sqrt{2/3}<\sqrt2(2/3)\).
Hence the circular mean of \(|H|\) is at most \(\sqrt2 M\).
The integrals converge by Gaussian decay, proving (CG6).

For a cutoff \(u\), apply Cauchy–Schwarz to the contribution on
\([0,u]\) in (CG6), with the weight from (CG5).
Writing
\[
 J_r(u)=\int_0^u V_r(R)^2\sqrt{\pi/2}\,\sigma^{3/2}
                              e^{(1/(2\sigma)-1)R^2}\,dR ,
 \quad
 C_r(u,B)^2=
 \frac{2J_r(u)}{a_0 k_r(c_1+\sqrt{[c_1^2-B/k_r]_+})},
\]
we get the complementary tail constraint
\[
 \sqrt2\int_{R>u}V_r(R)M(R)\,d\nu(R)
       \ \ge\ (1-C_r(u,B))\sqrt B .
 \tag{CG7}
\]
There are two uniform directed consequences on \([.90,.91]\).

- At \(u=.30\), \(C_r(u,B)^2<(1-\sqrt2/4)^2\) for every \(B\).
  Thus the weighted radial trace outside \(.30\) is greater than
  \(\sqrt B/4\) if \(B>0\).
- If \(H=0\) outside radius \(.457\), then \(M\le2/3\) and
  (CG6) give \(B\le[(2\sqrt2/3)\int_0^{.457}V_r\,d\nu]^2<.014\).
  At that radius and \(B\le.014\), \(C_r(.457,B)<.99\).
  The zero tail in (CG7) forces \(B=0\).

By injectivity, \(B=0\) implies \(f=Pf\), and equal circular
widths with stability at least that of \(T\) give the centered
simplex by the strict circular rearrangement equality case.
This excludes every ordinary balanced challenger with its
noncyclic part confined inside the indicated disk, with no
assumption about its cyclic field outside the disk.
[Equal circular widths and rigidity](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#circular-balance-and-compatibility-of-first-angular-moments)

The integral bounds enclose the nonnegative integrands on
512 radial panels and 100 rate panels using 100-bit Arb.
The compact \(B\)-cap is below \(.013261\), the squared
compact core factor below \(.977707\), and the squared
factor at \(.30\) below \(.402043\).

    .venv/bin/python -B research/plurality-stability/check_three_cell_cyclic_purification_gain.py
