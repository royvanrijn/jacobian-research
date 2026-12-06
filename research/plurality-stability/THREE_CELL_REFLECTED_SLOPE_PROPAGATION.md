# Fixed noise-scale propagation of slope in the reflected branch

Let \(A\) be an actual balanced planar Gaussian noise-stability maximizer, invariant under one centered reflection combined with exchange of labels \(1,2\). Use the graph coordinates and conclusions of the single-reflection reduction (RF1)–(RF3). [Single-reflection reduction](THREE_CELL_REFLECTION_REDUCTION.md) Thus label \(3\) lies above the reflected graph \(y=h(|x|)\), and labels \(1,2\) lie below it on their respective sides of the axis. The function \(h\) is finite and analytic for \(x\ge0\), with positive derivative. Let \(\sigma=\sqrt{1-r^2}\), \(9/10\le r<1\). Suppose
\[
 |\beta_3-\beta_1|\le1/10,\qquad
 x_0\ge60\sigma,\qquad
 h'(x)\le 1\quad \text{for }x\ge r x_0-2\sigma.                     \tag{RP1}
\]
The last assumption is an upper slope bound outside a finite initial segment. The allowed slopes there range from zero to one. A slope bound of \(1/4\) in coordinates tangent to the reference
arm gives \(h'\le1\) on that portion of the reflected graph. The
reference arm has angle \(30^\circ\) in the reflected coordinates
and \(\arctan(1/4)<15^\circ\).

For any \(k\in[0,1]\), put \(m_0=\sup_{0\le x\le x_0}|h'(x)-k|\). Then
\[
 \sup_{x\ge0}|h'(x)-k|
 \le m_0+50000\exp\!\left(-\frac{31x_0^2}{200\sigma^2}\right)
 <m_0+10^{-230}.                                                  \tag{RP2}
\]
In particular the propagation length is proportional to the noise standard deviation, with no factor \((1-r)^{-1}\). This controls the slope but by itself neither bounds the absolute graph height relative to a line nor forces exact linearity.

## The exact substochastic kernel

Write \(p=(x,h(x))\), \(q=(s,h(s))\), and \(q^*=(-s,h(s))\), with \(x,s>0\). As in RF3, let \(M=M_r(p,q)\), \(M_R=M_r(p,q^*)\), \(w=-N_y>0\), and let \(d\nu\) be Gaussian arclength on the right graph. Set
\[
 I(x)=\int M w\,d\nu,\qquad I_R(x)=\int M_R w\,d\nu,\qquad
 D_\pm(x)=2I(x)\pm I_R(x).
\]
Since \(M_R/M=e^{-2r x s/\sigma^2}\), \(D_->0\). Define the nonnegative substochastic kernel
\[
 (P f)(x)=\frac{\int (2M-M_R)f(s)w\,d\nu}{D_+(x)}.
\]
Dividing the two translation identities in (RF3) gives the pointwise equation
\[
 z(x)-k=P(z-k)(x)+F_k(x),\qquad z=h',\qquad
 F_k(x)=\frac{J_0(x)-2k I_R(x)}{D_+(x)}.                          \tag{RP3}
\]
The row lost from \(P\) is \(2I_R/D_+\). The axis term and the two rows have the exact one-dimensional forms
\[
 \begin{aligned}
 I(x)&=\int_0^\infty p_\sigma(s-rx)
                  p_\sigma(h(s)-r h(x))\,ds,\\
 I_R(x)&=\int_0^\infty p_\sigma(s+rx)
                  p_\sigma(h(s)-r h(x))\,ds,\\
 J_0(x)&=p_\sigma(rx)\Phi((h(0)-r h(x))/\sigma).
 \end{aligned}
\]
Here \(p_\sigma\) denotes the normal density of variance \(\sigma^2\), and \(\phi,\Phi\) are the standard density and cumulative distribution. These formulas follow by \(w\,d\nu=\phi(x)\phi(h(x))\,dx\) and cancellation of the observation Gaussian marginal against the relative Mehler density.

## Uniform lower row and force envelopes

Fix \(x\ge x_0\). At the interface \(p=(x,h(x))\), the tie and label sum give
\[
 2U_3(p)-1+U_2(p)=\beta_3-\beta_1 .
\]
Label \(2\) lies in the negative horizontal halfplane, so \(U_2(p)\le\Phi(-rx/\sigma)<1/20\). Thus \(.425<U_3(p)\le.55\). In the conditional Gaussian centered at \((rx,r h(x))\), the square of half-width \(3\sigma/2\) has probability \((2\Phi(3/2)-1)^2>.64\). If \(|h(rx)-r h(x)|>3\sigma\), the slope bound on \([rx-3\sigma/2,rx+3\sigma/2]\) makes this whole square either lie in label \(3\) or avoid it. Either event contradicts the preceding bounds on \(U_3\). Consequently
\[
 |h(rx)-r h(x)|\le3\sigma .
\]
Both the square and the test interval below lie in the positive horizontal halfplane by \(rx\ge54\sigma\), and their slopes fall within the last guard of RP1.

On the interval \(H_x=[rx-\sigma,rx-\sigma/2]\), it follows that
\[
 p_\sigma(s-rx)\ge\phi(1)/\sigma,\qquad
 p_\sigma(h(s)-r h(x))\ge\phi(4)/\sigma.
\]
Since \(D_+(x)\le3\phi(0)/\sigma\) everywhere and \(2M-M_R\ge M\),
\[
  P_x(H_x)\ge\frac{\phi(1)\phi(4)}{6\phi(0)}
       =\frac{\phi(0)e^{-17/2}}6>10^{-5}.
\]
Also \(D_+(x)\ge2I(x)\ge\phi(1)\phi(4)/\sigma>1/(50000\sigma)\) for \(x\ge x_0\). For the rational margins, \(\phi(0)>1/3\), \(\phi(0)<1/2\), and \(e^{17/2}<5000\) suffice. The elementary bounds are justified below.

The force has
\[
 J_0\le\frac{\phi(0)}{\sigma}e^{-r^2x^2/(2\sigma^2)},\qquad
 I_R\le\frac{\phi(0)}{\sigma}\bar\Phi(rx/\sigma)
       \le\frac{\phi(0)}{2\sigma}e^{-r^2x^2/(2\sigma^2)}.
\]
The last Gaussian tail inequality follows by writing \(\phi(t+v)\le e^{-t^2/2}\phi(v)\) for \(t,v\ge0\). As \(0\le k\le1\) and \(\phi(0)<1/2\), this proves
\[
 |F_k(x)|\le 50000 e^{-r^2x^2/(2\sigma^2)}
 \qquad(x\ge x_0).
\]

## Bounded barrier and hitting all central states

Put \(g(x)=e^{-x^2/(4\sigma^2)}\). On \(H_x\), \(0<s\le x-\sigma/2\). Hence for \(x\ge x_0\)
\[
 \frac{Pg(x)}{g(x)}
 \ge 10^{-5}\exp\left(\frac{x/\sigma-1/4}{4}\right)
 >2 .
\]
For \(x/\sigma\ge60\), the exponent exceeds \(14\), and \(e^{14}>2\cdot10^5\), say from \(e>5/2\) and \((5/2)^{14}>2\cdot10^5\). Set
\(\varepsilon=50000\exp(-31 x_0^2/(200\sigma^2))\). Since \(r^2/2-1/4\ge31/200\), the force bound gives \(|F_k|\le\varepsilon g\) on the tail. As \(P1\le1\), the bounded function
\(H(x)=m_0+\varepsilon(1-g(x))\) satisfies \(H-PH\ge\varepsilon g\) there. On \((0,x_0]\) it majorizes both signs of \(z-k\).

To apply this barrier globally, let \(\widehat P\) be the Markov kernel with the same numerator as \(P\) and denominator \(D_-\). Then \(P\le\widehat P\) as positive operators and \(\widehat P\) has a finite reversible invariant measure
\[
 \pi(dx)=c\,D_-(x)w(x)\,d\nu(x),
\]
where \(c\) normalizes the mass. Indeed \(2M-M_R\) is symmetric in the two graph points by reflection invariance of \(M_r\). Finiteness follows from \(0<D_-\le3\phi(0)/\sigma\) and \(w\,d\nu=\phi(x)\phi(h(x))\,dx\). The transition density is strictly positive on \(s>0\), and \(\widehat P(x,\cdot)\) is absolutely continuous with respect to \(\pi\) for every \(x>0\).

For completeness let \(B=(0,x_0]\) and define \(v(x)\) to be the \(\widehat P\)-probability of never hitting \(B\), counting time zero. It is zero on \(B\), and \(v=\widehat Pv\) off \(B\). Thus \(\widehat P v\ge v\) everywhere. Invariance makes the nonnegative difference vanish \(\pi\)-almost everywhere. Since \(\pi(B)>0\), there is an \(x\in B\) with \(\widehat Pv(x)=0\), which by strict positivity implies \(v=0\) \(\pi\)-almost everywhere. Absolute continuity and the equality off \(B\) then imply \(v=0\) for every state. No uniform hitting time is asserted or used.

Apply this to the bounded positive parts of \(\pm(z-k)-H\), which vanish on \(B\) and are subsolutions of \(P\) off \(B\) by (RP3). Iterating the inequality on the complementary states and using \(P\le\widehat P\) bounds their value at \(x\) by their supremum times the probability of avoiding \(B\) through step \(n\). This tends to zero at every \(x\), proving RP2 along with continuity at zero.

All constants here are direct analytic enclosures. One simple way to verify \(e^{17/2}<5000\) is \(e<2.719\) by the Taylor series and its geometric tail, \(\sqrt e<1.649\), then \(2.719^8(1.649)<5000\) by rational arithmetic. Mills' inequality gives \(\bar\Phi(3/2)<1/10\) and \(\bar\Phi(2)<1/20\). Finally \((31/200)60^2=558\), \(\log10<2.31\), and \(50000\cdot 10^{-241}<10^{-230}\).

## Only a collar controls the exterior slope

In (RP1), let \(L\ge2\) satisfy \(a=rx_0-L\sigma>0\). Put
\[
 m_{\rm col}=\sup_{a\le s\le x_0}|h'(s)-k|,\qquad
 M_{\rm core}=h(a)-h(0)+ka.
\]
Then the same conclusion restricted to the exterior strengthens to
\[
 \sup_{x\ge x_0}|h'(x)-k|
 \le m_{\rm col}+\varepsilon+
       50000e^{-L^2/2}\frac{M_{\rm core}}{\sigma},                \tag{RP4}
\]
where \(\varepsilon=50000\exp(-31 x_0^2/(200\sigma^2))\). In particular there is no need to observe the slope below the collar. The core contribution depends on its total height variation. For \(L=12\) its coefficient, before \(M_{\rm core}/\sigma\), is below \(10^{-26}\).

Here is the weighted first-hit estimate. At a state \(x>x_0\), write
\[
 D_x(s)=p_\sigma(s-r x)p_\sigma(h(s)-r h(x)).
\]
Up to a factor depending only on \(x\), the map \(s\mapsto D_x(s)/D_{x_0}(s)\) is
\[
 \exp\big(r[(x-x_0)s+(h(x)-h(x_0))h(s)]/\sigma^2\big).
\]
It is nondecreasing by the monotonicity of \(h\) and because \(x>x_0\). The unnormalized numerator for \(\widehat P\) is \(D_x(s)[2-e^{-2rx s/\sigma^2}]\), whose bracket lies between one and two. Let \(J=[rx_0-\sigma,rx_0-\sigma/2]\), which lies inside the collar. For any nonnegative \(b\) supported on \((0,a)\), the two preceding facts imply the bound
\[
 \int b(s)\widehat P_x(ds)
   \le 2\frac{\int b(s)D_{x_0}(s)\,ds}{\int_J D_{x_0}(s)\,ds}
                      \widehat P_x(J)                           \tag{RP5}
\]
for every \(x>x_0\). Indeed the density ratio is no larger on the support of \(b\) than anywhere on \(J\), so any value of that ratio between the two intervals may be inserted into numerator and denominator.

The base denominator is at least \(\phi(1)\phi(4)/(2\sigma)>1/(100000\sigma)\) by the earlier box estimate at \(x_0\). On \(0<s<a\) the horizontal displacement is at least \(L\sigma\), giving
\(D_{x_0}(s)\le\phi(0)^2 e^{-L^2/2}/\sigma^2\).
Use \(b(s)=(h'(s)+k)1_{(0,a)}(s)\), with integral \(M_{\rm core}\), in (RP5). The resulting coefficient is at most \(50000 e^{-L^2/2}M_{\rm core}/\sigma\), since \(2\phi(0)^2<1/2\). Sum this inequality over pre-hit steps of the Markov chain stopped at first entry to \(B=(0,x_0]\). The right-hand probabilities of ending in \(J\) at the first hit sum to at most one. Thus the expected boundary value \(b\) at the first hit is bounded by the same coefficient, uniformly over starting states \(x>x_0\).

Finally use the barrier \(H(x)=m_{\rm col}+\varepsilon(1-g(x))\) in place of its previous version. The positive parts of \(\pm(z-k)-H\) are bounded subsolutions on \(x>x_0\) and on first entering \(B\) are bounded by \(b\), since they vanish on the collar. Iteration dominated by \(\widehat P\), the just-proved bound on the boundary contribution, and the zero probability of perpetual survival give RP4. The value at \(x_0\) is already covered by the collar assumption.

## Slope-angle propagation using only coarse height growth

The coarse derivative hypothesis in RP1 can also be dropped if the geometry supplies the weaker positional guard
\[
 0\le h(x)\le x\quad (x\ge x_0),\qquad x_0\ge400\sigma
                                                                    \tag{RP6}
\]
and the same pressure and correlation guards. Use the bounded slope ratio
\(\vartheta(x)=h'(x)/(1+h'(x))\), and any constant \(b\in[0,1]\). Then
\[
 \sup_{x\ge0}|\vartheta(x)-b|
 \le\sup_{0\le x\le x_0}|\vartheta(x)-b|
       +10^{21}\exp\!\left(-\frac{41x_0^2}{200\sigma^2}\right).
                                                                    \tag{RP7}
\]
The slope hypothesis is the positivity supplied by RF1. The wedge guard in RP6 is satisfied if the upper graph is within a fixed angular tube about the reference \(30^\circ\) arm.

Use \(a(p)\) for the interface derivative from RF3, and \(f=N_x,w=-N_y\) for the positive horizontal and vertical normal components. Add its two equations, and put \(D=a(p)(f+w)(p)/r\). The numerator kernel now uses \((2M-M_R)(f+w)\,d\nu\), so
\[
 P_1=\text{its row}/D,\qquad
 \vartheta-b=P_1(\vartheta-b)+F_b,\qquad
 F_b=\frac{(1-b)J_0-2b\int M_Rw\,d\nu}{D}.
\]
Indeed \(D\) is the numerator row mass plus \(J_0+2\int M_Rw\,d\nu\), so \(P_1\) is substochastic. In these coordinates
\[
 M(f+w)d\nu=p_\sigma(s-rx)p_\sigma(h(s)-r h(x))(ds+dh(s)).
\]
Its unweighted row is at most \(2\phi(0)/\sigma\): integrate the horizontal density against \(ds\) for the first part, and the vertical density by the change of variable \(h(s)\) for the second. Hence \(D\le7\phi(0)/\sigma\), using \(M_R\le M\) and \(J_0\le\phi(0)/\sigma\).

At \(x\ge x_0\), the same price and absent-label bounds as above prove \(.425<U_3\le.55\) at the observed graph point. Thus the conditional square of coordinate half-width \(1.5\sigma\), of probability greater than .64, contains points on both sides of the actual graph. Its horizontal endpoints are positive. Continuity yields some graph point \(q\) in the square. Use the strictly increasing intrinsic parameter \(\lambda(s)=s+h(s)\). Then
\[
 |\lambda(q)-r\lambda(x)|\le3\sigma,\qquad
 \lambda(q)-\lambda(0)\ge rx-1.5\sigma .
\]
Set \(A_x=\min(\lambda(q),\lambda(x)-\sigma)\). The intrinsic-parameter interval
\([A_x-\sigma,A_x-\sigma/2]\) lies on the positive graph. Its distance along the intrinsic parameter from \(q\) is at most \(5\sigma\): this is immediate if \(A_x=\lambda(q)\), and otherwise follows from \(\lambda(q)\le r\lambda(x)+3\sigma\le\lambda(x)+3\sigma\), since \(\lambda(x)\ge0\). Along the monotone graph a change in either coordinate is at most that intrinsic displacement. Thus every point of this segment is within \(6.5\sigma\) in each coordinate of the conditional mean. Its \(ds+dh\) measure is \(\sigma/2\), and its \(\lambda\)-value is at most \(\lambda(x)-1.5\sigma\).

Consequently the numerator kernel gives this segment mass at least
\(\phi(6.5)^2/(2\sigma)\), because \(2M-M_R\ge M\). This gives \(D>10^{-21}/\sigma\) and \(P_1\)-mass greater than \(10^{-21}\) on the segment. Indeed \(\phi(6.5)^2=\phi(0)^2e^{-42.25}\), with \(\phi(0)>1/3\), \(e^{-42.25}>10^{-19}\); for the normalized mass use \(D\le7\phi(0)/\sigma\). The numerator in \(|F_b|\) is bounded by the previous axis/reflection estimate, which still involves only \(w\,d\nu=\phi_2\,ds\) for the reflected term. Thus
\[
 |F_b(x)|\le 10^{21}e^{-r^2x^2/(2\sigma^2)}.
\]

Let \(g(x)=\exp[-\max(\lambda(x),0)^2/(20\sigma^2)]\). On the intrinsic segment,
\[
  \frac{g(s)}{g(x)}
   \ge \exp\!\left(\frac{3\lambda(x)/\sigma-9/4}{20}\right).
\]
Since \(\lambda(x)\ge x\ge400\sigma\), the exponent exceeds \(59\), and \(10^{-21}e^{59}>2\). Thus \(P_1g\ge2g\). Also \(\lambda(x)\le2x\) on the same exterior, so \(g(x)\ge\exp[-x^2/(5\sigma^2)]\). This makes
\[
 |F_b(x)|\le \eta\,g(x),\qquad
 \eta=10^{21}\exp[-41 x_0^2/(200\sigma^2)] .
\]
Use the barrier \(m_0+\eta(1-g)\), with \(m_0=\sup_{0\le x\le x_0}|\vartheta(x)-b|\). The Markov normalization of \(P_1\)'s positive numerator is reversible with a finite invariant measure, exactly as for \(P\), now with base measure
\((f+w)d\nu=\phi_2(x,h(x))(dx+dh(x))\).
Its finiteness follows by integrating Gaussian density in \(x\) or \(h\) for its two terms. The numerator row is bounded above by \(4\phi(0)/\sigma\), and the transition density is strictly positive and absolutely continuous relative to the invariant measure. Thus hitting \(B=(0,x_0]\) holds for every positive state by the earlier argument. The bounded comparison proves RP7.

### An intrinsic collar and explicit entry hypotheses

In RP6–RP7, choose any \(L\ge4\), \(\lambda_0=x_0+h(x_0)\), and let
\[
 m_{\rm col}=\sup_{\substack{0\le x\le x_0\\
                          \lambda(x)\ge r\lambda_0-L\sigma}}
                      |\vartheta(x)-b|.
\]
Then the slope-free exterior bound is
\[
 \sup_{x\ge x_0}|\vartheta(x)-b|
 \le m_{\rm col}+\eta+\frac8L e^{169/4-L^2/4},
 \qquad
 \eta=10^{21}\exp[-41 x_0^2/(200\sigma^2)].                      \tag{RP8}
\]
At \(L=20\) the last term is below \(4\cdot10^{-26}\), and at \(L=24\) it is below \(10^{-44}\). The required collar length in intrinsic coordinates is \((1-r)\lambda_0+L\sigma\).

In the RP7 construction at the base observation \(x_0\), the good graph segment has \(\lambda\)-values at least \(r\lambda_0-4\sigma\) and at most \(\lambda_0-\sigma\). It is therefore contained in the collar, and its conditional-kernel integral against \(ds+dh\) is at least \(\phi(6.5)^2/(2\sigma)\). For the deep core use \(ds+dh=d\lambda\) exactly. Since the sum of the two squared source coordinate displacements is at least \((\lambda-r\lambda_0)^2/2\), the product conditional density is at most \(\phi(0)^2 e^{-(\lambda-r\lambda_0)^2/(4\sigma^2)}/\sigma^2\). Hence its deep integral against \(d\lambda\) is at most
\[
  \frac{\phi(0)^2}{\sigma}\int_L^\infty e^{-u^2/4}\,du
  \le \frac{2\phi(0)^2}{L\sigma}e^{-L^2/4}.
\]

Now apply the monotone likelihood-ratio comparison of RP5 with the two sets just identified and with the base measure \(ds+dh\). That proof uses only monotonicity of the likelihood ratio and that the deeper set is to the left of the good segment, so this change of base measure preserves the inequality. The Markov mass of the deep core at any pre-hit state \(x>x_0\) is at most \((8/L)e^{169/4-L^2/4}\) times its mass on the good segment, using the bracket factor two and \(\phi(6.5)^2=\phi(0)^2e^{-169/4}\). Sum on the first-hit steps as in RP5. Since \(\vartheta\) and \(b\) lie in \([0,1]\), the positive part of the unguarded boundary discrepancy is at most one. Repeating the barrier proof with \(m_{\rm col}\) in place of \(m_0\) therefore gives RP8.

Here are concrete entry implications for the hypotheses. If a centered reference simplex has tagged cone confinement \(|v_j|\le s_j/10\) outside \(B_S\) and the partition has the exact reflection under discussion, the right \(3/1\) graph for \(x\ge S\) must be in its corresponding cone. Indeed a reference-cone complement contains no changed labels and no interface, and the other cones in that right half-plane cannot carry a \(3/1\) interface, by their tags and angles. The reference right arm lies at \(30^\circ\) above the horizontal in these reflected coordinates. Its cone aperture \(\arctan(1/10)<15^\circ\) gives \(0\le h(x)\le x\) for \(x\ge S\), so use \(x_0\ge S\).

For the pressure guard under that same tagged confinement and \(S\le1/2\), let \(B_A\) and \(B_T\) be the actual and reference centroid matrices of size \(3\) by \(2\). A changed point yields a rank-one centroid discrepancy with Frobenius norm \(\sqrt2 |x|\). The three cones occupy angular fraction \(3\arctan(1/10)/\pi\), and \(\mathbb E|X|=\sqrt{\pi/2}\) in the plane. On \(B_S\), \(\int |x|d\gamma_2\le S^3/3\). Consequently
\[
 \|B_A-B_T\|_{\rm op}
 \le \frac{3\arctan(1/10)}{\sqrt\pi}+\frac{\sqrt2\,S^3}{3}
 <.233 .
\]
The two nonzero singular values of \(B_T\) are \(3/(4\sqrt\pi)>.42\). The inverse for \(B_A^{\mathsf T}\) on the centered price plane has norm below six. The common translation price identity (TP1), together with Cauchy–Schwarz on the disagreement event and the centered Gaussian midpoint, gives
\[
 |B_A^{\mathsf T}\boldsymbol\beta|
      \le \sqrt{\frac{1-S_r(A)}{1+r}} .
\]
For \(u=\arccos r\), change of simplex label implies that the
noisy endpoints are on opposite sides of at least one of the
three supporting lines. Thus its disagreement is at most
\(3u/\pi\le 2\sin(u/2)=e\) for \(r\ge.9\). The inequality
follows from \(u\le\pi/6\) and
\(\sin(u/2)\ge(u/2)-(u/2)^3/6\).
Since \(A\) is a maximizer, the price oscillation is below
\(9\sqrt e\). In particular when \(e\le10^{-4}\), this is below
\(1/10\), as required. The pressure and coarse envelope use
the exact monotone-graph structure from RF1.
[Common translation price identity](THREE_CELL_SHARED_TRANSLATION_PRESSURE.md).

Uniform thin-arm entry still calls for this reflected geometry
or another propagation argument applicable without exact
reflection. (RP8) controls slopes. Applying a width-based
rigidity theorem also requires height or a relative comparison
that can accommodate the resulting slope error.
