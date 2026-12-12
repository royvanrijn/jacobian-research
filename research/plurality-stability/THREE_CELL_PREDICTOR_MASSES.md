# Charging the predictor's actual masses

Let \(A\) be an arbitrary ordinary three-label partition in the
plane. Take \(.899\le r<1,\ \sigma=\sqrt{1-r^2},\ \lambda=\sigma/r\)
and a receiver \(|x|\le .05\). Suppose the **actual** posterior
probabilities satisfy
\[
  \left|\Pr\{rx+\sigma Z\in A_i\}-1/3\right|\le 10^{-4}
       \qquad(1\le i\le3),\quad Z\sim\gamma_2.
\]
Use the nearby width \(s=\sqrt{3/2}\,\sigma\) and write
\(f_i(z)=1_{A_i}(rx+sz)\), \(p_i=\mathbb E f_i\),
\(m_i=\mathbb E Zf_i(Z)\). Define \(w\) by the conditional
triangle slack in [BC2](THREE_CELL_BALANCED_CENTERS.md#from-a-center-to-a-prediction-inequality).
Then
\[
 Q_x+\tfrac{13}{20}\min_i|m_i|^2>.0636,\qquad
 Q_x=\tfrac12\mathbb E w(x+\lambda U/\sqrt2),\quad U\sim\gamma_2 .
                                                               \tag{PM1}
\]
The three \(p_i\) can be different. The result requires no
symmetry, global balance, boundary model or maximizing condition.

At a [worst witness RR8](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests),
RR12 and the square completion in [BC7](THREE_CELL_BALANCED_CENTERS.md#packing-and-the-rank-bound)
give \(Q_x<.0605\), now with the smaller \(a^2=1/2\).
Consequently **every** label has \(|m_i|>.069\).
In particular no such receiver has a centrally symmetric cell
about \(rx\), even without reflection relations between the
other two labels. This also applies at every adjusted triple tie
in the disk when \(\theta=\arccos r\le10^{-6}\), since
[RR17](THREE_CELL_RANK_ROUNDING.md#entry-to-the-degree-test) gives
\(|\beta|\le195N_A\le195N_T\le195(3/(2\pi))\theta<10^{-4}\)
by RR12's concavity calculation. The three vector lower bounds
do not assert linear independence. In particular three nonzero
collinear centroids can sum to zero. The centroids in (PM1)
are taken at \(s\), whereas the actual Jacobian uses \(\sigma\).

## Keeping the three Gaussian laws together

With \(a^2=1/2\), the observation parameters of (BC2) are now
\(b^2=1/3,\ c=-1/3\). Use a separate price \(l_i\) per label and
write \(u_i=\Pr\{x+a\lambda U\in A_i\}\). The elementary upper bound
on prediction is
\[
 \mathbb E\,g(U)\cdot T_b f(U)
 \ \le\ \sum_i[l_i u_i+\mathbb E(T_b f_i-l_i)_+] .
\]
This retains which labels can be predicted frequently. Treating
\(u\) as a free probability vector loses a restriction even for
parallel strips.

For a pair \((t,l)\) use \(R,K,L_R\) of (BC3) with the new
\(b\), and set
\[
 C_j=2Kt^j-(-1/3)^j,\quad D=\max(0,C_2),\quad E=\max(D,C_3),
 \quad B=C_1-E,\qquad
 F(p)=2L_R(p)-(1+D)p^2+(D+E)p/2.
\]
As in (BC4), the odd weight of label \(i\) is at most \(p_i/2\),
and at least \(p_i/2-p_i^2\) of the nonconstant weight is even.
For the choices below all even coefficients are at most \(D\)
as \(t<1/3\) and either \(2Kt^2<1/9\) or \(D>2Kt^4\).
The higher odd ones are at most \(C_3\). Thus
\[
 1-2Q_x\le\sum_i[2l_i u_i+F_i(p_i)+B_i|m_i|^2].               \tag{PM2}
\]
Designate any label as third. Put \(p=p_3\).
For \(T=|Z|^2/2\) the density ratio of the actual posterior law
to the \(s\)-window law is \(L(T)=1.5e^{-T/2}\). Sorting by
radius for the two extreme ratios gives
\(1-(2/3+.0001)^{2/3}\le p_i\le(1/3+.0001)^{2/3}\).
In particular all lie in \([.235,.485]\).

| Range of \(p\) | \((t,l)\) for both outer labels | \((t_3,l_3)\) |
| --- | --- | --- |
| \([.235,.355]\) | \((.08,.43)\) | \((.252,.36)\) |
| \([.355,.485]\) | \((.11,.42)\) | \((.252,.37)\) |

Each \(F_i\) is convex on \([.22,.49]\). To check
\(L_R''\ge1+D\) it suffices to check the endpoints since its
logarithm is concave in the normal quantile. The checker verifies
these inequalities. For the common outer function, \(F''\le G\)
where \(G=2(2K-1)>0\). Set \(e=(p_1-p_2)/2\ge0\), exchanging the
outer labels if needed, and \(d=|m_1-m_2|\). We have \(e\le.125\)
and \(d\le2\phi(0)<.8\). The two outer mass costs sum to at most
\(2F((1-p)/2)+G e^2\). Moreover
\[
 |m_1|^2+|m_2|^2=(d^2+|m_3|^2)/2 .
\]

## One angular assignment, two prices

Put \(k=2(l-l_3)>0\) and \(J=3r^2\in[2.42,3]\). In the \(s\)
coordinates the predictor's law is Gaussian with center
\((1-r)x/s\) and coordinate variance \(1/J\). Removing this shift
costs at most \(.0066\) in total variation, since the normal CDF
bound is
\(\phi(0)\sqrt{2(1-r)/(1+r)}\,|x|\) after dropping a factor \(r\).
The centered density ratio is \(P_J(T)=Je^{-(J-1)T}\).
In particular the price term \(2l-ku_3\) in (PM2) is at most
\(2l-k\mathbb E[P_J f_3]+.0066k\).

Represent the quadratic terms by supporting lines
\[
  B d^2/2+G e^2
  =\max_{0\le D_0\le .8,\ 0\le E_0\le .125}
  B(D_0d-D_0^2/2)+G(2E_0e-E_0^2).
\]
Choose the vertical direction \(Y\) along \(m_1-m_2\), arbitrary
when this vanishes. Then \(d=\mathbb E Y(f_1-f_2)\).
We may replace \(2e\) by \(\mathbb E(1-4L/5)(f_1-f_2)\) at
error below \(.0002\), since the two actual posterior entries
differ by at most \(.0002\). This subtraction preserves the
signed label difference. It avoids an independent worst-case
estimate of the effect of unequal masses.

For any real \(z,h\), put
\[
 \begin{split}
 \Psi&=\mathbb E\max\{|BD_0 Y+GE_0(1-4L/5)|,\ z+hL-kP_J\},\\
 \mathcal U&=F_3(p)+2F((1-p)/2)+2l-zp-h/3+10^{-4}|h|+\Psi\\
   &\hspace{9mm}-BD_0^2/2-GE_0^2+.0002GE_0+.0066k .
 \end{split}
\]
The three pointwise scores inside this maximum correspond to
the three **mutually exclusive** choices of the original label.
Indeed add \(z+hL\) to the third label and use
\(\mathbb E L f_3=1/3\) up to \(10^{-4}\). Thus
\[
 1-2Q_x\le (B_3+B/2)|m_3|^2+
       \max_{D_0,E_0}\inf_{z,h}\mathcal U .                       \tag{PM3}
\]
The same argument permits additional prices on any known linear
moments. In this application \((B_3+B/2)/2<.65\), and the
numerical check gives \((1-\max\inf\mathcal U)/2>.0636\)
uniformly. This proves (PM1) by choosing each possible third label.

## Finite proof of the bound

Run the [predictor check](check_three_cell_predictor_masses.py)
with the [normal integral helpers](check_three_cell_balanced_centers.py)
in the repository environment.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_predictor_masses.py
```
The directed calculation of \(L_R\) is as in BC4.
The checker covers 25 closed \(p\) intervals of length \(.01\).
It proposes \(z,h\) numerically and uses the rounded multiples of
\(10^{-4}\) only after checking their support cost. A given pair
is used for the whole interval at a fixed \(D_0\) grid point.
Convexity in \(p\) permits the two endpoints.

Use spacings \(.1,.025,.058\) for \(D_0,E_0,J\), respectively.
After dropping the two negative squares, the maximum of the
three scores for any fixed assignment is bounded by the endpoint
comparisons by linear interpolation in the first two variables.
More explicitly, keep the same \(f_i\) in the inequality preceding
the pointwise maximum. Interpolate this **linear** expression
before bounding each vertex with its own prices. This costs
\(B/800+G/6400\) for restoring the squares.
Equivalently interpolate the prices and use joint convexity
of the pointwise maximum in \(D_0,E_0,z,h\).
For \(J\), the integrated absolute second derivative of \(P_J\)
is at most \(4/J^2\), by the first two exponential moments.
The interpolation error in the integrated price term is at most
\(4k(.058)^2/(8(2.42)^2)\). These estimates cover closed
intervals without a grid hypothesis on the partition.

At radius \(v\), \(Y=v\cos\alpha\) for uniform angle \(\alpha\).
Set \(q=(z+hL-kP_J)_+\), \(b_0=GE_0(1-4L/5)\), \(w=BD_0v\).
The angular expectation is
\(q+C(b_0-q,w)+C(-b_0-q,w)\), with
\[
 C(b,w)=\mathbb E(b+w\cos\alpha)_+
 =\begin{cases}
 0& b\le-w,\\
 b& b\ge w,\\
 (b\arccos(-b/w)+\sqrt{w^2-b^2})/\pi& |b|<w.
 \end{cases}
\]
For an unresolved switch the upper bound \(b_++w\) suffices.
Interpolate on radial panels of length \(1/25\) on \([0,6]\).
The absolute second derivatives in \(v\) of \(L\) and \(P_J\)
are bounded by \(3/4\) and \(J(J-1)\) respectively, since
\(|(1-u^2)e^{-u^2/2}|\le1\). Take the maximum after interpolating
the three scores. Convexity bounds the result by the chord of
their maximum with an added uniform error
\[
 \frac{kJ(J-1)+(|h|+GE_0)3/4}{8\cdot25^2}.
\]
Integrate the chord weights against \(v e^{-v^2/2}\,dv\).
Beyond six, the checked price bounds \(|z|,|h|\le3\) give the
pointwise upper bound \(8+v\), with total contribution below
\(20e^{-18}\). Displayed floats are not used in acceptance.
The smallest recorded lower bound exceeded \(.06372\) on
\([.265,.275]\). Only the threshold \(.0636\) is required.

The remaining geometric obstruction is a possible near-balanced
critical point whose nearby centroids all clear the lower bound.
A test of one projection of the narrower first moments could price
the missing rank condition in (PM3). This step and exclusion of
folds throughout the intervening scales remain open.
