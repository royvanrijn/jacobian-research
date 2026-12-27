# Charging arbitrary exterior widths by inward Gaussian drift

Let \(A\) be an ordinary measurable balanced three-cell partition
of the Gaussian plane, \(P\) the regular tripod,
\(x=|X|/\sqrt2\), and \(z(x)\) the vector of circular fractions
minus \(\mathbf1/3\). Use Euclidean norms and put
\[
           .93\le r<1,\qquad d=1-r^2,\qquad h=\sqrt d .
\]
Each of these conditions implies \(S_r(A)<S_r(P)\) unless \(A\)
is a regular tripod up to symmetries and null sets.

* On \(0\le x\le5\) almost everywhere,
  \[
                 |z(x)|\le\min(.00625,.028h).                 \tag{1}
  \]
* On \(0\le x\le5\) off a measurable set \(B\) of Lebesgue length
  at most \(.00005d\),
  \[
                 |z(x)|\le\min(.00625,.026h).                 \tag{2}
  \]

In both cases the entire exterior is arbitrary, even for
correlations arbitrarily close to one. The two tolerances through
.98 are at least .00557 and .00517 respectively. The second test
allows exceptional length \(1.98\cdot10^{-6}\) through .98.
For example \(\int_0^5 |z(x)|^2 dx\le5.29\cdot10^{-11}\) suffices
on this band by Chebyshev's inequality. This last integral uses
unweighted length.

The [relative width comparison](THREE_CELL_RELATIVE_WIDTH_FLOW.md)
has strong control at equal widths. Cutting off its quadratic form
creates a boundary charge. Instead project the actual widths onto
the allowed ball at **every exterior radius**. The increase in the
aligned-arc bound from the discarded part is small except where
a label can nearly disappear. There the negative angular term
controls both small and large radial jumps. A signed test of
the radial Gaussian transition pays for the discarded part,
regardless of the number and spacing of the jumps.

The proof gives a test (10) with no smallness assumption on the
exceptional set. Controlling its remaining interior charge for
all maximizers is open.

## CWF1. Prices on a pair with an exterior excess

Take \(\delta\) to be the bound in (1) or (2).
More generally for either choice let \(B\subset[0,5]\) include
all interior violations up to null sets. Put
\[
 Z(x)=\begin{cases}
 0&x\in B,\\
 \Pi_\delta z(x)&x\notin B ,
 \end{cases}
 \quad
 p(x)=1_{\{x>5\}}(z(x)-Z(x)),\qquad
 E_p=\int_{5}^\infty \frac h x |p(x)|^2d\nu(x),
 \quad d\nu=2xe^{-x^2}dx ,
\]
where \(\Pi_\delta\) projects onto the closed ball about zero.
Thus \(z=Z+p+1_B z\). Use
\[
 a=2rxy/d,\quad \rho_a=e^{-a}I_0(a),\quad
 R(x,y)=d^{-1}e^{-r^2(x^2+y^2)/d}I_0(a),\quad
 d\omega=R(x,y)d\nu(x)d\nu(y).
\]
Here \(I_0\) is the modified Bessel function of order zero.
The reversible transition \(K_x(dy)=R(x,y)d\nu(y)\) is the
radius law of \((rx+hU,hV)\) with independent variables
\(U,V\) of density \(e^{-u^2}/\sqrt\pi\).
Write \(G\) for the conditional angular gain over \(P\), using
the normalized angular kernel \(e^{a\cos\theta}/I_0(a)\).
Then the stability gain is \(\int G\,d\omega\).

Write \(G_0\) for the right side of
[RWF3 (6)](THREE_CELL_RELATIVE_WIDTH_FLOW.md#rwf3-change-the-gaussian-scale-before-estimating-the-loss)
at \(Z(x),Z(y)\), divided by \(I_0(a)\).
On pairs outside \(B\) on which \(p\) vanishes at both ends,
\(G\le G_0\). Consider now a pair outside \(B\) on which
at least one \(p\) is nonzero. Call the pair comparable if
\(\min(x,y)\ge .65\max(x,y)\). On comparable pairs \(a>200\)
and \(\sqrt a\ge1.09\max(x,y)/h\).
Write \(D_z=|z(x)-z(y)|,\ D_p=|p(x)-p(y)|\).
The negative part of the midpoint–difference formula for
aligned arcs, after reserving the negative term of \(G_0\),
still pays at least
\[
 C(x,y)=
 \begin{cases}
 .10\sqrt a\,D_p^2& \sqrt a D_z\le1,\\
 .33 D_p&\sqrt a D_z>1.
 \end{cases}                                                 \tag{3}
\]
Here and below the aligned-arc gain bounds the actual gain by
circular rearrangement, with no shape condition on either slice.

### Proof of the negative charge

Use the [exact midpoint–difference formula](THREE_CELL_SHARP_ALIGNED_PAIR.md#separate-the-midpoint-and-the-difference)
and the [saturated angular cost](THREE_CELL_NONLINEAR_EXTERIOR_WIDTH_COMPARISON.md#retain-the-exact-negative-taylor-factor).
With
\[
 M(v)=\int_0^1 2(1-u)e^{a(\cos(\pi vu)-1)}du,\qquad
 m(t)=\int_0^1 2(1-u)e^{-\pi^2t^2u^2/2}du ,
\]
the negative cost before division by \(4\rho_a\) is the sum
of the squared coordinate differences times \(M\) of their
magnitudes. This is at least \(D_z^2 m(\sqrt a D_z)\).
Here \(m(1)>.58\) by integrating the Gaussian, \(m\) decreases,
\(tm(t)\) increases by substitution, and
\(m(t)\ge e^{-\pi^2 t^2/12}\) by Jensen.
The required reserve in those units is at most
\[
      \tfrac43 e^{-79a\delta^2}\min(D_z^2,4\delta^2)
\]
by nonexpansiveness. For \(D_z\le2\delta\) the fraction consumed
is at most \((4/3)e^{-(79-\pi^2/3)a\delta^2}\).
The same bound for \(D_z>2\delta\) follows by monotonicity of
\(t^2m(t)\). Since \(a\delta^2\ge
2(.93)(.65)25(.00625/.368)^2\), more than .30 remains.
Using \(D_p\le D_z\) by firm nonexpansiveness of projection
and \(\rho_a\le.41/\sqrt a\) gives the first line of (3).
For \(\sqrt a D_z>1\) the original cost is at least
\(.58D_z/\sqrt a\), and the reserve is at most
\(16/(3\cdot79\exp(1)a)\), giving the second line.

### Positive charge

Let \(H=\max(|z(x)|,|z(y)|)\).
If \(H>.25\), the positive part after subtracting the tripod
and summing out linear terms is at most
\[
                \frac{.67}{\sqrt a}(|p(x)|^2+|p(y)|^2).       \tag{4}
\]
Indeed on an interpolation from \(2/3\) to any sum of label
widths in \([0,2]\), at parameter \(u\) the distance to the
nearest of 0 and 2 is at least \((1-u)2/3\). Thus each squared
sum of deviations has Taylor coefficient bounded by
\[
 \frac9{8\rho_a}\int_0^{2/3}v e^{-a(1-\cos\pi v)}dv
       \le \frac{.31}{\sqrt a}.
\]
For \(a\ge200\), the integral is at most \(.105/a\) and
\(.39\le\sqrt a\,\rho_a\le.41\). For the upper bounds split
the angle at \(1/2\), using \(1-\cos t\ge.489t^2\) below
and \(1-\cos t\ge.12\) above through \(\pi\).
For the lower bound integrate the Gaussian lower kernel
through \(3/\sqrt a\). Finally
\[
 \sqrt{|z(x)|^2+|z(y)|^2}
 \le (1+\sqrt2\delta/(.25-\delta))\sqrt{|p(x)|^2+|p(y)|^2},
\]
since the largest deviation is exterior and its excess norm exceeds \(.25-\delta\).
This gives (4). In the integral over ordered pairs the cost
of (4) is at most \(1.23 E_p\).

If \(H\le.25\), the sum angles throughout interpolation have
cosine at most .7 by the bound \(\sqrt{2/3}\,H\) on individual
coordinate deviations. Thus the positive part is at most
\(H^2 e^{-.3a}/\rho_a\). The positive term of \(G_0\) can be
discarded in both estimates.

## CWF2. Inward drift pays the exterior charge

In the rest of the proof use
\[
 c_h=3h/(8\sqrt\pi),\quad q=r(1-79\delta^2),\quad
 s=(1-q^2)/d,\quad f=xZ,\quad d\mu_s=e^{-sx^2}dx,\quad
 N=\int |f|^2d\mu_s .
\]
In particular \(s<1.125\) by RWF4.
Denote by \(\mathcal C\) the comparable pairs outside \(B\)
and write \(K_x(B)\) for the probability of landing in \(B\).

First the small positive term for \(H\le.25\) and the entire
excess on noncomparable pairs with at least one exterior
violation and neither radius in \(B\) together cost at most
\[
                 .001 E_p + .0002dN/c_h .                    \tag{5}
\]
For noncomparable pairs the elementary Taylor bound including
the reserve for \(G_0\) gives \(G-G_0\le2.34 H^2/\rho_a\).
Charge a largest deviation endpoint, which has \(x>5\) and
\(p(x)\ne0\), counting both possible orders. With \(X=x/h\)
and \(b=.93-.65=.28\), the row integral of \(1/\rho_a\)
on the noncomparable region is at most \(4e^{-b^2 X^2}\).
Indeed it is the integral of
\(2v e^{-(v-rX)^2}dv\) on \(v<.65X\) or \(v>X/.65\).
The first part is bounded by \(e^{-b^2X^2}/b\), and the second
by \((1+1/u)e^{-u^2X^2}\) with \(u=1/.65-1\).
On comparable pairs \(e^{-.3a}/\rho_a\le e^{-b^2X^2}\).
Using \(|z(x)|^2\le2(|Z(x)|^2+|p(x)|^2)\), both errors together
cost at most
\[
 42\int_{x>5} e^{-b^2 X^2}(|Z(x)|^2+|p(x)|^2)d\nu(x).
\]
This gives (5) since \(X\ge5/.368\) and
\(2c_h e^{(s-1)x^2}/(xd)\le
(3/(4\sqrt\pi))(X/25)e^{.125(.368)^2X^2}\).

For \(x>5\), the signed drift toward smaller radii satisfies
\[
 \int 1_{\mathcal C}(x,y)\operatorname{sgn}(x-y)K_x(dy)
 \ge .46\min(hx,1)-K_x(B).                                   \tag{6}
\]
If \(|B|\le.00005d\), where bars denote length, the last
subtraction can be omitted. To see this, condition on \(V\)
in the radius law. For \(|V|\le X\) use
\(\sqrt{X^2-V^2}\ge X-V^2/X\) and restrict to \(U\ge-rX\).
The loss in probability at the upper endpoint of the allowed
\(U\) interval is at most \(\mathbb E V^2/(\sqrt\pi X)\).
The drift before omitting \(B\) is therefore at least
\[
 \operatorname{erf}(hx/(1+r))-\frac1{\sqrt\pi X}
          -4e^{-(.93X)^2}-2e^{-b^2X^2}.
\]
The last term covers deleting smaller noncomparable radii by
the tail of the centered planar displacement. The error function
is at least \(.52\min(hx,1)\) by concavity.
On \(B\) with \(y\le5<x\) the radial density is at most
\(1/h\), since \(\rho_a\le\sqrt{\pi/(8a)}\) by
\(1-\cos t\ge2t^2/\pi^2\) on \([0,\pi]\).
Thus the loss for a short \(B\) is at most \(.00005h\).
Use \(1/X=h/x\le hx/25\) for \(hx\le1\) and
\(1/X\le.368/5\) otherwise. This proves both versions of (6).

Multiply the drift by \(.38|p(x)|^2\) and integrate.
By reversibility the resulting integral is bounded above by
\[
 \frac{.38}2\int_{\mathcal C} D_p(|p(x)|+|p(y)|)\,d\omega .
\]
On the large jumps this costs at most the second line of (3)
because \(|p|\le\sqrt{2/3}\). On the small jumps use the
first line and complete a square. The extra cost is at most
\(.38^2 E_p/(4\cdot.10\cdot1.09)<.34 E_p\).
Pairs where both excesses vanish require no payment.
Since \(\min(hx,1)/(h/x)\ge5/.368\), (3)–(6) imply
\[
 \int_{B^c\times B^c}(G-G_0)d\omega
 \le -.8 E_p+.0002dN/c_h
       +.38\int |p(x)|^2 K_x(B)d\nu(x).                       \tag{7}
\]
Indeed \(.38\cdot.46\cdot5/.368-.34-1.23-.001>.8\).
For a short \(B\) omit the last term. This is why the cutoff
can stay fixed even when \(h\) tends to zero.

## CWF3. A test retaining the actual cost of interior exceptions

Use the notation of [RWF4](THREE_CELL_RELATIVE_WIDTH_FLOW.md#rwf4-the-trace-estimate-and-gaussian-balance).
In particular \(f=a_*+a_e+u\), where \(u\) has mean zero
in \(\mu_s\), \(a_*+u\) has mean zero in \(\mu_1\) and
\(a_e=\int f\,d\mu_1/n\), \(n=\sqrt\pi/2\). Put
\[
 Q=.75\mathcal E_q(u)-(1-q)\|u\|_{\mu_s}^2,\qquad
 N_e=\|a_e\|_{\mu_s}^2,\qquad w_h(x)=\min(1,x/h),\qquad
 E_B=\int_B w_h|z|^2d\nu .
\]
Then \(Q\ge .23d\|u\|^2_{\mu_s}\) and
\[
 N\le 2Q/(.23d)+2N_e,\qquad
 N_e=\frac{|\int (p+1_Bz)d\nu|^2}{4n\sqrt s}
 \le |B| E_B+8\cdot10^{-11} E_p/h .                         \tag{8}
\]
Indeed \(\|a_*\|_{\mu_s}^2\le.008\|u\|_{\mu_s}^2\).
Use balance, \(d\nu/w_h\le dx\), and
\(\int_5^\infty x\,d\nu\le5.1e^{-25}\) in Cauchy–Schwarz.

For any \(\xi>0\), RWF3–RWF4 give
\[
 c_h\int G_0\,d\omega
 \le-[1-(1+\xi)\Lambda]Q+(1+1/\xi)d N_e,                    \tag{9}
\]
where \(\Lambda=.99\) for the threshold (1) and
\(\Lambda=.916\) for (2). The second follows by replaying
the RWF4 trace check with slope .026. Use the two-square
inequality with weights \(1+\xi,1+1/\xi\) in the constant
and trace terms, since \(1-q+L\sqrt{1-q^2}\le d\).

Let \(\mathcal B\) denote all ordered pairs meeting \(B\).
Define
\[
 \mathcal A_B=\int_{\mathcal B}(G-G_0)d\omega
                 +.38\int |p(x)|^2 K_x(B)d\nu(x),
\]
omitting the last term when \(|B|\le.00005d\).
Combining (7)–(9) proves for **any** \(B\) covering the
interior violations
\[
 \begin{split}
 c_h(S_r(A)-S_r(P))\le{}&
 -[1-(1+\xi)\Lambda-.0004/.23]Q\\
 &+(1.0004+1/\xi)d N_e+c_h(\mathcal A_B-.8 E_p).
 \end{split}                                                \tag{10}
\]
The signed balance defect in (8) can be kept exactly.
Only pairs touching the interior exceptional set still need
their actual angular comparison. An upper bound from independent
arc alignment or another angular estimate can replace \(G\)
on those pairs.

For (1) take \(B=\varnothing,\ \xi=.002\). The coefficient
on \(Q\) is strictly negative. Since
\(502\cdot8\cdot10^{-11}h<.5c_h\), (8) absorbs the defect.
If \(Q=E_p=0\) then \(f=0\) and all widths are equal.
This proves (1) by [equal-width rigidity](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions).

## CWF4. Sparse radii on the fixed disk

Take the bound in (2), and \(|B|\le\eta d\), \(\eta=.00005\).
Then \(s-1\le158(.026)^2<.107\). We show that for a nonnegative
function \(V\)
\[
 \begin{split}
 c_h\mathcal A_B&\le c_h(-.023E_B+.151E_p)+\int V |f|^2d\mu_s,\\
 \|V\|_\infty&\le39\eta h,\qquad \int V\,dx\le39\eta d .
 \end{split}                                                \tag{11}
\]

First, removal of the negative surrogate on \(\mathcal B\)
costs the row on \(|f|^2d\mu_s\) from
[RWF5 (12)](THREE_CELL_RELATIVE_WIDTH_FLOW.md#removing-the-fictitious-pairs),
\[
 V_0(x)=\frac{1}{\sqrt\pi h x}
          \int_B y e^{-(y-qx)^2/d}\min(1,3xy/d)dy .
\]
For \(x<h\) use \(y^2 e^{-(y-qx)^2/d}\le2d\), by maximizing
the scaled function at center 1. For \(x\ge h\) use
\(y/x\le q+|y-qx|/h\). Integrating first in \(x\ge h\)
gives at most \(1+1/(q\sqrt\pi)<2\) per unit length of \(B\).
Thus the supremum is at most \(6|B|/(\sqrt\pi h)\) and the
integral is at most \((6/\sqrt\pi+2)|B|\).

On \(\mathcal B\) use the [BWP1 (2)](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#the-two-tails)
angular estimate. Retain the full diagonal at \(B\). This
pays \(.114 E_B\) by [SD2](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md#the-sharp-gaussian-row-increases-with-radius).
Indeed the first positive term is
\(3e^{-t}\sqrt t/(2\pi^{3/2})\) for \(t=r^2x^2/d\) by the
degree-one moment. All the remaining coefficients after multiplication
by \(e^t\) are nonnegative by
[DV7](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md#every-angular-diagonal-degree-favors-equal-widths)
applied to the widths \((0,1/2,1/2)\), as in the
[sharp row expansion](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md).
Use this bound through \(t=1/2\) and monotonicity thereafter.

The remaining positive product on \(B^2\) is at most
\(10\eta E_B\). Indeed in Lebesgue measure after conjugating by
\(\sqrt{w_h\,d\nu/dx}\) the kernel is bounded by
\(2\sqrt{\max(h,b)\max(h,x)}/d\le10/d\) for \(b,x\in B\).
For a nonnegative scalar function \(g\) write
\(Rg(b)=\int R(b,x)g(x)d\nu(x)\). The remaining products from
both orders cost at most
\[
 (.07+.02) E_B+
 \frac1{.07}\int_B (R|Z|)^2\frac{d\nu}{w_h}
 +\frac1{.02}\int_B (R|p|)^2\frac{d\nu}{w_h}.                \tag{12}
\]
This leaves more than \(.023E_B\) of the diagonal.

### Bounds for the two mixed products

For \(b\in B,\ l=b/h,\ X=x/h\), put
\[
 K_{\alpha,l}(X)=e^{-\alpha(X-l)^2}\rho_{2\alpha Xl}.
\]
This is the angular mean of
\(\exp(-\alpha|X e_1-l e_\varphi|^2)\).
For \(\alpha\ge.8\) both its supremum and its integral in
\(dX\) are bounded by \(1/\max(1,l)\). For the supremum
split at \(X=l/2\) and use the Gaussian factor below, and
\(\rho_a\le\sqrt{\pi/(8a)}\) above. For the integral,
extend the angular average evenly and integrate the full
Gaussian to get
\(\sqrt\pi\,\rho_{\alpha l^2/2}/(2\sqrt\alpha)\).
Consequently
\(\int X^2 K_{r,l}^2 dX\le2+\sqrt\pi/(2r)^{3/2}<3\),
using \(X^2\le2l^2+2(X-l)^2\).

Conjugating by the Gaussian square roots gives
\[
 e^{-b^2/2} Rg(b)\le
     \frac2d\int x e^{-x^2/2}g(x) K_{r,l}(x/h)\,dx .
\]
The omitted factor is \(\exp(-(1-r)^2(x^2+b^2)/(2d))\le1\).
Thus \((e^{-b^2/2}R|p|(b))^2\le 6 E_p/d\) by
Cauchy–Schwarz. The last term of (12) is bounded by
\(60\eta E_p/.02\le.151E_p\).

For \(Z\) put \(F(x)=|f(x)|e^{-s x^2/2}\).
The kernel in the preceding display after replacing
\(x e^{-x^2/2}|Z(x)|\) by \(F(x)\) is bounded by
\[
 D_b(X)=e^{.058 b^2} K_{.8,l}(X).
\]
Indeed \((s-1)x^2/2\le.13(X-l)^2+.058b^2\) by completing
the square. The factor \(e^{.13(X-l)^2}\) is absorbed before
the angular average, since \(r-.8\ge.13\).
Writing \(M_b=\int D_b\,dX\), we have
\[
 \max(1,l)M_b\max(M_b,\sup D_b)
   \le e^{.116 b^2}/\max(1,l)\le1.35 .
\]
For \(b\ge h\) check the endpoints of \([h,5]\) by convexity
of the logarithm of the last ratio there.
Cauchy–Schwarz now gives
\[
 (e^{-b^2/2}R|Z|(b))^2
       \le \frac{4M_b}{h^3}\int D_b(x/h)F(x)^2dx .
\]
After normalization the middle term of (12) costs the row
\[
 V_1(x)=\frac{8c_h}{.07h^2}
         \int_B \max(1,l)M_bD_b(x/h)\,db .
\]
The supremum is bounded by \(33|B|/h\) and the integral by
\(33|B|\). Taking \(V=V_0+V_1\) gives (11).

## CWF5. A local bound for an arbitrary row

For any bounded integrable \(V\ge0\), the mean-zero part \(u\)
in (8) satisfies
\[
 \int V|u|^2d\mu_s\le
 \left[1.48\|V\|_\infty+\frac{1.41\cdot7.5}{d}
                                   \int V\,dx\right] Q .       \tag{13}
\]
To see this use the inverse multiplier bound in the proof of
[RWF4 (9)](THREE_CELL_RELATIVE_WIDTH_FLOW.md#rwf4-the-trace-estimate-and-gaussian-balance).
In degree \(2j,\ j\ge1\) the inverse is bounded by
\(1.48+1.41/[d(j-2/3)]\). For the second part we need a uniform
trace density. With \(\psi_{2j}\) the normalized Hermites in
\(\mu_s\),
\[
 \sum_{j\ge1}\frac{e^{-sx^2}\psi_{2j}(x)^2}{j-2/3}\le7.5 .
\]
The term \(j=1\) is at most \(2.4\), since
\(\sqrt{s/\pi}(2v-1)^2e^{-v}<.8\) for \(v=sx^2\ge0\).
For a finite combination \(g=\sum_{j\ge2} c_j\psi_{2j}\)
with \(\sum(j-2/3)c_j^2\le1\), put \(F=e^{-sx^2/2}g\).
Then \(\|F\|_2^2\le.75\) and
\[
 \|F'\|_2^2\le \|g'\|_{\mu_s}^2+s\|g\|_{\mu_s}^2
       =s\sum(4j+1)c_j^2\le6.75s .
\]
Use integration by parts and the Hermite derivative identity.
Now \(|F(x)|^2\le2\|F\|_2\|F'\|_2\) by integration toward
infinity. Taking the supremum over those coefficients bounds
the tail of the trace density by \(2\sqrt{.75\cdot6.75s}\).
This proves the claim. Sandwiching the inverse by multiplication
by \(\sqrt V\) as in RWF4, the first part costs its supremum
bound and the second at most its trace. This gives (13)
by finite approximation, summing over label coordinates.

Apply (13) with (11). Since \(2\sqrt{s}/\sqrt\pi<1.21\) and
\(\|a_*\|_{\mu_s}^2\le .008 Q/(.23d)\), splitting off both
constant terms yields
\[
 \int V|f|^2d\mu_s
 \le 2\int V|u|^2d\mu_s+
     4(1.21)(.008 Q/(.23d)+N_e)\int V\,dx
 \le .045Q+.01dN_e .
\]
The integral of \(V\) in (13) is important. A bound by only
the spectral gap and the supremum would lose a factor of order
\(1/h\) on exceptional sets of length proportional to \(d\).

Finally use (10) with \(\xi=.01\), then (11). The normalized
gain is at most
\[
 -[1-1.01\cdot.916-.0004/.23-.045]Q+102d N_e
              -c_h(.023 E_B+.649 E_p).
\]
The bracket is positive, and by (8) the positive error is
less than \(c_h(.02E_B+.5E_p)\) when either energy is nonzero.
Thus equality or improvement requires \(Q=E_B=E_p=0\), giving
equal widths. This proves (2).

## Replay and remaining question

Run [the directed checker](check_three_cell_clipped_width_flow.py)
with Python and python-flint, assertions enabled. It imports the
rate enclosure from [the RWF checker](check_three_cell_relative_width_flow.py).
The checks concern the numerical inequalities in the proof.
They give no test of whether all maximizers satisfy (1) or (2).
For larger exceptional regions (10) keeps the actual angular gain
on those pairs and the signed mass defect. It does not require
control of the circular order or widths at infinity.
