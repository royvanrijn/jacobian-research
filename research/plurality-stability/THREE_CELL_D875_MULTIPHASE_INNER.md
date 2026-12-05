# Independent angular prices in the D875 inner region at \(881/1000\)

At \(r=881/1000\), every nonconstant balanced width profile with
\(.016\le|\beta|\le .020\) satisfies
\[
  B_r(p)-S_r(T)<-.0013|\beta|^2.
\]
Here \(B_r\) is the independently aligned-arc upper envelope and
\(\beta=\int\varphi(t)(p(t)-(1,1,1)/3)\,d\nu(t)\) is the fixed
D875 label moment. This comparison concerns the stated moment
annulus. The outer moment region and the joining comparison
above \(.8803\) remain separate proof obligations.
[Definition of the fixed moment](THREE_CELL_RADIAL_ANGULAR_CHORDS.md)
· [Endpoint join through \(.8803\)](THREE_CELL_D875_ENDPOINT_JOIN.md)

## Split the phase price by Fourier frequency

Retain \(h_{mi}=a_m(p_i)-a_m(1/3)\), \(d_m=\cos(m\pi/3)\),
the Dirichlet operator \(A_m\), and the signed local weight
\(W_m\) of (RP10) and the multi-Gamma weighted residual.
Put \(s=|\beta|>0\) and \(e=\beta/s\).
For each frequency \(m=1,\ldots,16\), use its own scalar step
function \(Z_m\) in the exact identity
\[
\begin{aligned}
 \langle h_{mi},A_m h_{mi}\rangle
  ={}&2s d_m e_i\langle h_{mi},A_mZ_m\rangle
       -s^2d_m^2e_i^2\langle Z_m,A_m Z_m\rangle\\
    &+\langle h_{mi}-s d_m e_i Z_m,
             A_m(h_{mi}-s d_m e_i Z_m)\rangle .
\end{aligned}
\]
The shared label direction is unchanged. For the residual on each
frequency apply the existing variance bound separately at each
retained polar degree \(n\), with the same core and tail for all
frequencies belonging to that \(n\). This gives
\[
 \langle h_{mi}-s d_m e_i Z_m,
             A_m(h_{mi}-s d_m e_i Z_m)\rangle
 \ge \int W_m(t)(h_{mi}-s d_m e_i Z_m)^2\,d\nu(t).
\]
The real numbers \(W_m(t)\) can have either sign. Summation over the
labels uses \(\sum_i e_i^2=1\). The fixed term in (RP10) becomes
\[
 B_{\rm modes}=\sum_m d_m^2\left(
      \langle Z_m,A_m Z_m\rangle
         -\int W_m Z_m^2\,d\nu\right).
\]
Replace the response coefficient of \(h_{mi}\) by
\(-2d_m(A_mZ_m-W_m Z_m)\); the signed width cost and the ordinary
balance and moment prices have their original form. The pointwise
support therefore still optimizes over one triangle of width vectors
with a shared phase response. The tail calculation uses \(Z_m=0\)
for \(\sqrt t\ge4\), and bounds the rest with the appropriate
\(|\mathbb E_{\mu_n}Z_m|\) for each pair \((n,m)\).
[Dirichlet and price identities (RP9)–(RP11)](THREE_CELL_RADIAL_ANGULAR_PRICES.md#a-relative-angular-price-basin)
· [Weighted residual](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#weighted-residuals-for-several-gamma-measures)

## The rest of the inner region

At \(r=.881\), the common-price inner comparison covers the four
overlapping annuli from \(.008\) through \(.016\). It uses
\((c,\tau)=(.8741055,.6627)\), with finite radial coefficient
\(.8740461\), and gives relative upper bounds below \(-.015\).
The old second-band price also covers \(|\beta|\le.008\) throughout
\([.8803,.881]\). The checker uses the fine radial rows at \(.8803\)
and \(.88065\) to prove \((c,\tau)=(.869422,.68)\) on
\([.8803,.88065]\) and \((.8710984,.68)\) on
\([.88065,.881]\). Bisecting each interval for the price comparison
gives relative upper bounds below \(-.026\). For \(\beta=0\),
strictness for nonconstant profiles follows from the positive
sharp radial row and \(c<1\). Together these tests cover the entire
moment ball \(|\beta|\le.020\) at \(.881\).

## Directed replay

The degree-48 radial compression has \((c,\tau)=(.876459,.657)\).
The finite coefficient is \(.8763985\) and the verified radial
tail is less than \(.000059155\). The witness uses frequencies
1 through 16, with eight weighted polar degrees and separate
prices fitted for frequencies 1 through 5. Frequencies 6 through
16 share a sixth price. The price steps and scalar prices are
dyadic. The checker recomputes the radial inequalities, Gamma
masses, signed width support, and terminal row directly. It
gets relative upper bound below \(-.00130965\) on the full
annulus \([.016,.020]\). The width lattice has 420 subdivisions,
uses the signed small-width estimate below \(7/200\), and
retains 56 polar terms for the diagonal row.

[Checker](check_three_cell_d875_multiphase_inner.py)
· [Directed support engine](check_three_cell_radial_angular_price_inner.py)
· [Dyadic witness](three_cell_d875_multiphase_inner_0881.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d875_multiphase_inner.py

Pass --full to replay the lower moment regions as well.
