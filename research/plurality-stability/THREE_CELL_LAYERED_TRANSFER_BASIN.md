# Depth-dependent transfer bounds near the simplex

For ordinary balanced planar three-cell partitions, use the
centroid alignment (NS1). Write \(D=\gamma_2(A\ne T)\) and
\(L_r=L_r(A;T)\) for the exact simplex score regret.
Then
\[
 S_r(T)-S_r(A)\ge L_r/200
\]
whenever \(D\le10^{-53}\) and \(r\in[0.90,0.91]\), or
\(D\le10^{-108}\) and \(r\in[0.90,0.95]\).
The estimates also bound the weighted ratio in (NS6)
and shorten the finite price range in (NS4).

Use the normal coordinates and shallow-interface projection
of (LW6). Its normal depth is \(h\le10^{-4}\).
Split the part at depth greater than \(h\) into transfers
with \(h<t\le H\) and those with \(t>H\), where \(h<H\le1\).
Denote their score losses by \(L_m,L_f\) and their mismatch
masses by \(D_m,D_f\). The original deep cost is their sum.
For \(r\ge9/10\) the reflected integral in (LW6) gives
\[
 U_{r,ij}(z,t)\ge\tfrac12
   \big[\Phi(2(9/10)t/\sqrt{1-(9/10)^2})-\tfrac12\big]
 \ge c_H\min(t,H),
 \quad
 c_H=\frac{\Phi(2(9/10)H/\sqrt{1-(9/10)^2})-1/2}{2H}.
 \tag{DT1}
\]
The second inequality uses the concavity of \(\Phi\) on the
positive half-line and monotonicity beyond \(H\).
In particular \(L_m\ge c_H hD_m\) and \(L_f\ge c_H HD_f\).

[Exact reference score and normal projection](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md#energy-comparison-with-normal-projection-at-all-radii)

## The interaction at intermediate depths

Fix an ordered transfer from \(i\) to \(j\) in
\(h<t\le H\). Let \(F(z,t)\) be its indicator, with \(t\) the
unit normal coordinate to the reference line for that label
pair. Let \(m(z)=\int F(z,t)\,d\gamma_1(t)\).
Write \(D_F\) for its total mass and \(L_F\) for its score loss
at \(r\). A positive measure on the normal half-line with
density at most \(\phi(0)\) and mass \(m(z)\) has first moment
at least \(m(z)^2/(2\phi(0))\). Indeed its first moment is
minimized by filling from zero at density \(\phi(0)\).
Consequently (DT1) gives
\[
 \int m\,d\gamma_1=D_F,\qquad
 \int m^2\,d\gamma_1\le 2\phi(0)L_F/c_H.
\]
Let \(b\ge r\) be the band upper endpoint.
On \(0\le t,t'\le H\), the normal Mehler kernel satisfies
\[
 M_b^{(1)}(t,t')\le
 \frac{\exp[bH^2/(1+b)]}{\sqrt{1-b^2}} .
\]
This follows from \(2tt'\le t^2+(t')^2\).
The full kernel factors into this normal kernel and the
tangential one. Gaussian hypercontractivity on the tangential
line then bounds \(\langle F,T_bF\rangle\) by this constant
times \(\|m\|_{1+b}^2\).
Put \(\delta=(1-b)/(1+b)\).
Interpolating the \(L^1\) and \(L^2\) bounds gives
\[
 \|m\|_{1+b}^2
  \le D_F^{2\delta}
          (2\phi(0)L_F/c_H)^{1-\delta}.
\]
Since \(D_F\le D\) and \(L_F\ge c_H h D_F\), this is at most
\((2\phi(0))^{1-\delta}h^{-\delta}D^\delta L_F/c_H\).
These estimates also hold when the transfer has zero measure.

The six transfers enter with their signed label incidences.
For any nonnegative \(a_{ij}\), \(i\ne j\), one has
\[
 \left\|\sum_{i\ne j} a_{ij}(\mathbf e_j-\mathbf e_i)\right\|^2
      \le 3\sum_{i\ne j}a_{ij}^2.
\]
Indeed at a unit vector \(v\) the pairing is bounded by
Cauchy–Schwarz against \((v_j-v_i)_+\). Its sum of squares is
\(\sum_{i<j}(v_j-v_i)^2\le3\).
Apply the bound pointwise to the nonnegative functions
\(a_{ij}=T_{\sqrt b}F_{ij}\), and then integrate.
Projecting off constants can only decrease the norm.
Thus the squared centered feature norm of the intermediate
transfers is at most \(K_mD^\delta L_m\), where
\[
 K_m=\frac{3\exp[bH^2/(1+b)](2\phi(0))^{1-\delta}}
                  {c_H\sqrt{1-b^2}\,h^\delta}.                  \tag{DT2}
\]
The factor depending on the projection depth is \(h^{-\delta}\).

[Gaussian hypercontractivity, Theorem 1.1](https://doi.org/10.1007/BF02392573)

## Combining the two depths

For the far region use (NS14) on the support of the absolute
signed transfer for each label. Those support masses are at
most \(D\), and their sum is \(2D_f\). Provided
\(D\le\overline\Phi(u_0)\), positivity of the Mehler kernel gives
squared centered feature norm at most
\(2 C_b(u_0)D^\delta D_f\), hence at most \(K_fD^\delta L_f\)
with \(K_f=2C_b(u_0)/(c_H H)\).
Cauchy–Schwarz, after adding the two feature vectors, yields
the following replacement for the squared coefficient of the
deep loss in (LW6) and (NS6):
\[
                c_{\rm LW}^2=(K_m+K_f)D^\delta.                 \tag{DT3}
\]
The shallow, junction, and alignment bounds still use the
same cut at \(h\). The factor \(1/(c_H H)\) in the far estimate
uses the actual lower score at the outer edge of the
intermediate strip.

[Halfspace tail coefficient (NS14)](LOCAL_GAUSSIAN_SCORE_WINNER_RIGIDITY.md#a-larger-basin-from-rare-set-interactions)

The directed scalar comparison verifies the following choices
on bands starting at \(9/10\).

| Upper rate \(b\) | \(h\) | \(H\) | \(u_0\) | Mismatch entrance | Weighted ratio upper bound | Price intervals |
|---:|---:|---:|---:|---:|---:|---:|
| \(0.91\) | \(7\times10^{-6}\) | \(0.19\) | \(15.3\) | \(10^{-53}\) | \(1.993833\) | \(2300\) |
| \(0.95\) | \(2.1\times10^{-6}\) | \(0.181\) | \(22.1\) | \(10^{-108}\) | \(1.994436\) | \(4470\) |

Indeed (NS6) now uses (DT3) in place of (NS15).
The squared norms are below \(1.995\) against the weighted
reference score loss, so the exact stability deficit is at
least \(L_r/200\) in the stated neighborhoods. Multiplying
by \(\exp(15\cdot10^{-5})\) still gives a weighted ratio below
\(1.996\) for the opposite-endpoint test in (NS6).
The upper prices \(10^{57}\) and \(10^{112}\) suffice by the
same Gaussian depth and score-loss bound in the price reduction.
The price grid keeps its ratio \(53/50\) and its lower endpoint
\(1/10\). The remaining comparison at intermediate prices
concerns the same joint assignment body in (NS4).

[Directed scalar check](check_three_cell_layered_transfer_basin.py)
