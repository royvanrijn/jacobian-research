# Two radial moment coordinates through correlation 0.85

Let \(p(t)\) be a balanced three-label circular width profile and
\(z=p-(1,1,1)/3\), with \(d\nu(t)=e^{-t}dt\).
On each rate interval \([\ell,u]\) in the table use one fixed
scalar probe \(\varphi\), and put \(\beta=\int\varphi z\,d\nu\).
Set
\[
 q_\ell=\frac{9\ell^2}{16(1-\ell^2)},\qquad
 E_\ell(p)=\int d_*(q_\ell t)|z(t)|^2\,d\nu(t),
\]
where \(d_*\) is the piecewise lower diagonal row in (RS2), including
\(d_*(t)=(6/25)\sqrt t\) on \(t<19/100\).
The positive radial energy \(Q_r\) in (RS1) satisfies
\[
                     Q_r\le c E_\ell(p)+\tau|\beta|^2
                         \qquad(\ell\le r\le u).                 \tag{HRP1}
\]

| Correlations | Fixed scalar probe | \(c\) | \(\tau\) | Finite coefficient \(k\) | Coordinate bounds on \(\beta\) |
| --- | --- | ---: | ---: | ---: | ---: |
| \([4/5,161/200]\) | The same probe as in (RP1) | \(0.779\) | \(0.715\) | \(0.778688\) | \([-0.24846,0.27147]\) |
| \([161/200,81/100]\) | The same probe as in (RP1) | \(0.797\) | \(0.751\) | \(0.796567\) | \([-0.24846,0.27147]\) |
| \([81/100,163/200]\) | The same probe as in (RP1) | \(0.815\) | \(0.793\) | \(0.814401\) | \([-0.24846,0.27147]\) |
| \([163/200,41/50]\) | The same probe as in (RP1) | \(0.833\) | \(0.842\) | \(0.832171\) | \([-0.24846,0.27147]\) |
| \([41/50,33/40]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{835}\) | \(0.8394\) | \(0.668\) | \(0.8381\) | \([-0.2369,0.2854]\) |
| \([33/40,83/100]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{835}\) | \(0.8451\) | \(0.675\) | \(0.8434\) | \([-0.2369,0.2854]\) |
| \([83/100,167/200]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{835}\) | \(0.8516\) | \(0.681\) | \(0.8493\) | \([-0.2369,0.2854]\) |
| \([167/200,21/25]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{850}\) | \(0.8811\) | \(0.668\) | \(0.8780\) | \([-0.2300,0.2905]\) |
| \([21/25,169/200]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{850}\) | \(0.8881\) | \(0.674\) | \(0.8838\) | \([-0.2300,0.2905]\) |
| \([169/200,17/20]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{850}\) | \(0.8949\) | \(0.682\) | \(0.8891\) | \([-0.2300,0.2905]\) |

The first three slabs above \(0.82\) use the fixed physical probe at
\(0.835\), and the last three use the fixed physical probe at \(0.85\).
Only the enclosing row, compression coefficients and Laguerre basis
change within each group.

The two new probes use the named dyadic coefficient arrays in the
checker against \(u^jL_j(t)\) for \(1\le j\le24\).
The coordinates satisfy \(\sum_i\beta_i=0\).
The exact domain of each probe is the intersection of this plane with
the box from its lower and upper tercile integrals, by (RP6).
The displayed boxes enclose that domain.
In particular the proof through \(0.82\) uses the same moment
coordinates and feasible domain as (RP1).

All nonnegative angular variances in (RS1) remain available for the
joint angular pricing of (RP4)–(RP5). The full comparison on \([4/5,41/50]\) uses the same probe and
sharper endpoint rows in the convex rate chords (RC1)–(RC2).
[Complete endpoint and chord comparison](THREE_CELL_RADIAL_ANGULAR_CHORDS.md)

[Lower diagonal cost](THREE_CELL_RADIAL_SUPPORT_PRESSURE.md#diagonal-loss-and-its-directed-lower-row)
· [Radial compression, angular pricing and the feasible domain](THREE_CELL_RADIAL_ANGULAR_PRICES.md)

## Transporting the lower diagonal row

In (DV1) the angular diagonal depends on \(r,t\) only through
\(x=r^2t/(1-r^2)\). Its deficit at \((r,t)\) is therefore
its deficit at \((4/5,q_rt)\). Applying (RS2) at \(4/5\) gives
\[
        \mathscr D_r(t,p)\ge d_*(q_rt)|p-b|^2
                          \ge d_*(q_\ell t)|p-b|^2 .
\]
The second inequality uses monotonicity of the lower row, including
its upward jump at \(19/100\).
Also \(d_*(q_\ell t)\ge(6/25)\min(\sqrt t,1)\).

## Directed compression and coordinate caps

For the positive radial head of degree 24, increase \(r\) to \(u\)
in all the squared radial terms. Center the probes \(u^j L_j(t)\)
against \(d\nu/d_*(q_\ell t)\) and form their Gram matrix \(G\),
as in the proof of (RP1). In the coordinate \(s=\sqrt t\), the entries
reduce to Gaussian moments with constant or inverse-linear
weight on each interval. Divide row boundaries by \(q_\ell\) in \(t\)
and multiply the near-origin coefficient by \(\sqrt{q_\ell}\).

Write \(y\) for the desired probe in the basis \(u^jL_j(t)\).
In the first four intervals the coefficient of the fixed probe for degree \(j\) is
multiplied by \(((4/5)/u)^j\), with zero coefficients after degree 16.
Verify
\[
       P=I-\tau yy^{\mathsf T}\succ0,\qquad
                          kP^{-1}-G\succ0 .
\]
The finite coefficient \(k\) for each slab is given in the table.
The proof of (RP1) bounds the head by \(kE_\ell(p)+\tau|\beta|^2\).
Use (DV5) with \(J=24\) and
\(\min(\sqrt t,1)/d_*(q_\ell t)\le25/6\) for the radial tail.
The resulting total coefficient is below the indicated \(c\)
in all three cases.

For the coordinate bounds, apply the scalar threshold integral
following (RP6) to each fixed polynomial probe. The checker
integrates the signed polynomial on sign-certified panels,
bounds the positive part where the sign is unresolved, and uses
the Laguerre bound on \(t>40\).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_prices.py
~~~

[Gram and tercile verifier](check_three_cell_radial_angular_prices.py)

## Strict local comparison throughout the higher-rate bands

Write \(\beta\) for the probe in (HRP1) on the stated band. Every
balanced width profile satisfies
\[
 X_r(p)<-\epsilon|\beta|^2
       \qquad(0<|\beta|\le R)                                  \tag{HRP2}
\]
with the parameters below. The profile with \(\beta=0\) is
strictly suboptimal unless its widths equal \(b\) almost everywhere,
by (RS1), the transported (RS2), and the corresponding radial
compression.

| Rates | \(c\) | \(\tau\) | \(R\) | \(\epsilon\) |
| --- | ---: | ---: | ---: | ---: |
| \([4/5,41/50]\) | \(0.881\) | \(0.801\) | \(0.015\) | \(0.011\) |
| \([41/50,167/200]\) | \(0.866\) | \(0.681\) | \(0.015\) | \(0.090\) |
| \([167/200,17/20]\) | \(0.909\) | \(0.682\) | \(0.008\) | \(0.080\) |

The first line uses a second valid radial comparison with the same
probe as (HRP1). The degree-24 Gram test with \(\tau=801/1000\) and
\(k=22/25\) gives the coefficient \(c=881/1000\), after adding
the tail. The lower pivots exceed \(0.6332\) and \(0.2258\).
For these two wider inner comparisons the checker also replays
the transported rows on the entire probe groups, with finite
coefficients \(0.863\) and \(0.903\), respectively.

Use (RP10) with \(d_*(q_\ell t)\) in place of \(d_*(t)\). On each
wide rate band, the step witness fixes \(Z,\gamma,\xi,\eta\) and the
radius of the set \(A\). The replay evaluates the step moments of
\(Z\) and \(Z^2\) by incomplete Gamma integrals. Summation by parts
on the step endpoints counts each enclosed internal survival
probability only against the jump in the height.

For small \(|z|\), write \(\widetilde C=C/\min(\sqrt t,1)\) as in
(RP11). On an amplitude interval \(\alpha\le|z|\le b_0\le1/20\)
the Taylor estimates of the original relative comparison supply
\(\widetilde C\ge D|z|^2\) and \(P\le F|z|\), where \(D>0\) and
\(F\) use the upper amplitude \(b_0\). Retain the lower amplitude
in the quadratic maximum. It gives the upper bound
\[
 \sup_{y\ge \alpha\min(u_l,1)/R}(-D y^2+F y)
\]
for the normalized support on this part of the panel. This applies
with arbitrary distributions of the pointwise amplitudes. The
replay uses ten equal amplitude intervals between zero and \(1/20\).

For larger \(|z|\), round the actual cost using its full curvature
estimate. At fixed \(t\), the one-width second derivative of the
angular diagonal loss is \(2-2K_x(\cos(2\pi p_i))\). Positivity and
monotonicity of \(K_x\) show that the full normalized cost has a
one-width upper second-derivative bound
\[
 U_C=\frac{2(1-K_x(-1))}{v}+6|W/v|,
 \qquad v=\min(\sqrt t,1).
\]
Here the negative scalar curvature from the radial row can be
discarded. For \(u=\sqrt t\le1\), use
\(1-K_x(-1)=1-e^{-x}+\sqrt{\pi x}\operatorname{erfc}(\sqrt x)\)
to bound this quotient at the origin. On each rounded triple, take
the better cost lower bound from the truncated positive diagonal
series and the transported lower row. The tail row (LB3) may also
be used for \(x\ge6\). These lower bounds are valid at each node
separately because the interpolation error uses the actual cost.
The price response uses the same nodes and the same rounding
distribution as in (RP11). The Gamma tail comparison is unchanged
in form and uses (LB3) with \(u\ge4\).

The directed check encloses 50 consecutive rate slabs of length
\(1/1000\). The largest coefficient bounds in the three rows of
the table are below \(-0.01186698\), \(-0.09348862\), and
\(-0.08543935\), respectively. This controls the indicated local
moment balls. Distant-profile exclusion above \(4/5\) remains a
separate obligation.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_price_inner.py --high
~~~

[Relative comparison checker](check_three_cell_radial_angular_price_inner.py)
· [High-rate rational step witnesses](three_cell_radial_angular_price_inner_high.json)
