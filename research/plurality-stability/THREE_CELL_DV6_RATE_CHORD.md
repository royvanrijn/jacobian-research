# Quadratic rate chords for the matched polar amplitude band

Use (DV6) with \(J=14,N=12\) and its mixed lower cost
\(\widehat C_r\) from the matched PSD comparison (MP1). Let
\(m_r=\int F_r\,d\nu\) be the actual moment of the width profile.

For every \(197/250\le r\le801/1000\), no balanced width profile
with \(27/100\le |m_r|\le33/100\) attains the simplex aligned-arc
value. All other amplitudes in this correlation range remain
outside the present result.

## Exact-rate matrix anchors

Use the projection \(P\) of (PN1), let \(a_0=3/10\), and set
\(Q=(7/10)I+(3/10)(251/250)^2PP^{\mathsf T}\).
The matched PSD checker verifies
\[
 H_r(\theta)=\frac{2\theta\cdot m_r}{a_0}
            -\frac{\int\widehat C_r\,d\nu}{a_0^2}
       \le \Lambda_r\,\theta^{\mathsf T}Q\theta
\]
for balanced widths and every unit \(\theta\) at each of these
four exact rates.

| Rate \(r\) | Matrix level \(\Lambda_r\) | Shape rows |
|---:|---:|---|
| \(197/250\) | \(193/200\) | 656 rows fitted at this rate |
| \(797/1000\) | \(99/100\) | Same 697 rows as at \(4/5\) |
| \(4/5\) | \(39/40\) | 697 rows fitted at this rate |
| \(801/1000\) | \(99/100\) | Same 697 rows as at \(4/5\) |

All exact-rate replays include the row inflation factors and the
width, radial interpolation and exterior charges. The fixed balance
shift may differ between the two row banks, since it vanishes in
each integrated moment of a balanced profile.

## A uniform second rate derivative bound

During differentiation hold the width profile and the unit
direction fixed. Under \(\mu_n\), \(U=t/(1-r^2)\) has gamma shape
\(k=1+n/2\) and unit scale. Write \(d=1-r^2\),
\(X=U-k\), and \(b=2r/d\). The log derivative of an angular
probe \(\sqrt{b_n}\,w_n\) is
\[
 A=\frac n{2r}+\frac{(n+1)r}{d}-\frac{2rt}{d^2}
   =\frac n{2r}-\frac r d - bX .
\]
The derivative at fixed \(t\) is \(A'=c-eU\), where
\(c=-n/(2r^2)+(n+1)(1+r^2)/d^2\) and
\(e=2(1+3r^2)/d^2\).
Consequently its second derivative is the original probe times
\(A^2+A'\). For a diagonal coefficient \(b_nw_n\) the same
calculation uses
\[
 L=\frac n r-\frac{2r}d - bX,\qquad
 L'=c_\mathrm{diag}-eU,\qquad
 c_\mathrm{diag}=\frac{n(3r^2-1)}{r^2d^2}.
\]
For \(Y=A^2+A'\) or \(Y=L^2+L'\), write \(Y=D_0+D_1X+D_2X^2\).
The centered gamma moments give
\[
  \mathbb EY^2=D_0^2+(D_1^2+2D_0D_2+4D_1D_2)k
                         +D_2^2(3k^2+6k).
\]

For the angular moment head use Cauchy–Schwarz under \(\mu_n\)
and the weighted increment norm bound \(2/3\), as in (MP2).
For the radial head apply Bessel with squared coefficient
\(j^2(j-1)^2r^{2j-4}\). Together these give the directed norm
bound \(\|m_r''\|<207.10\).
For the cost on \(t\le49\), retain the nonnegative \(B_n(p)\)
and the harmonic caps of (MP2). Its positive second derivative
charge per coefficient uses
\[
 \mathbb E(Y_+)\ \le\ \tfrac12\big[(\mathbb EY^2)^{1/2}
                                      +\mathbb EY\big].
\]
The sum bounds the integral on \(t\le49\) by extending its absolute
positive terms over the whole half-line.
The exterior coefficient \(641/1000\) is fixed.
The second derivative of \(-\epsilon_{14}(r)w|z|^2\) is nonpositive
and therefore helps the positive cost bound.
The directed result is \((\int\widehat C_r\,d\nu)''<57.72\).
All rate derivatives can be integrated, since the finite Gamma
and Laguerre lists admit integrable dominating functions on
the closed rate range. In particular \(-H_r''<2022\).

## Projected directional prices between anchors

Replay the same exact 47 direction prices of (PN1) at each
of the four anchors. In their centered amplitude
normalization \(a_0=3/10\), write \(I_r\) for the corresponding
priced support integral, excluding the external scalar price
\(\lambda\). This verifies each upper at 48 diagonal degrees.

Interpolation applies to the underlying scalar score of each
fixed balanced profile before maximizing over profiles.
For \(v=P u\) at a net direction \(u\), its negative second
derivative is bounded by
\(\|v\|\,207.10/a_0+\lambda\,57.72/a_0^2\).
Here the same positive coefficient bound applies to \(K=48\);
there is no separate exterior constant when using the 48-degree
cost over the whole half-line. Thus, for
\(\ell\le r\le u_*\) and \(x=(r-\ell)/(u_*-\ell)\), bound \(I_r\)
by the affine chord of the two priced support upper values
plus \(L (u_*-\ell)^2x(1-x)/2\).
The verifier takes the exact quadratic maximum.
Physical-price transfer then checks \(a=27/100,33/100\)
in \(\lambda a/a_0+I_r a_0/a\).

The spherical net can use the sharper dot product
\[
 \cos(\delta_{\mathrm{lat}})-
   \sin(\theta_1)\sin(\theta_2)[1-\cos(\delta_{\mathrm{azi}})]
 \ \ge\ \cos(9^\circ)+\cos(7.5^\circ)-1 .
\]
This follows from the exact latitude and azimuth dot product formula;
at a pole only the latitude error matters.
The resulting directed norm bounds for \(\|P^{\mathsf T}m_r\|/a\)
on the three successive slabs are below \(0.96710\), \(0.96305\),
and \(0.96411\). In particular all are below \(489/500\).

## Exclusion on the full rate and amplitude rectangle

Apply the same chord estimate with \(L=2022\) to \(H_r(\theta)\).
At an adverse profile choose the fixed direction
\(\theta=m_r/|m_r|\) at the actual rate, and put \(a=|m_r|\).
The lower cost gives \(\int\widehat C_r\,d\nu\le a^2\), so
\(H_r(\theta)\ge1-(a/a_0-1)^2\ge99/100\).
But the projection bound and the four anchors give a scalar
quadratic upper on each adjacent rate slab. Even using the
common norm cap \(489/500\), their maximum is below
\(0.989327286803\). This contradicts adversity.

## Replays

From the checkout use the current matched PSD checker with the
exact rates and levels in the table. The bank at \(4/5\)
also supplies the replays for \(797/1000\) and \(801/1000\).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_matched_psd.py --exact-rate 197/250 --norm 193/200 --rows research/plurality-stability/three_cell_dv6_matched_psd_788_rows.json.xz
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_matched_psd.py --exact-rate 797/1000 --norm 99/100
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_matched_psd.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_matched_psd.py --exact-rate 801/1000 --norm 99/100
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_dv6_rate_chord.py --workers 8
~~~

[Matched PSD support](THREE_CELL_DV6_MATCHED_PSD.md)
· [Projection net](THREE_CELL_DV6_PROJECTED_NET.md)
· [Second-order chord checker](check_three_cell_dv6_rate_chord.py)
· [Refitted lower anchor](three_cell_dv6_matched_psd_788_rows.json.xz)
