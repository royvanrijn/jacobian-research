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

| Correlations | Fixed scalar probe | \(c\) | \(\tau\) | Coordinate bounds on \(\beta\) |
| --- | --- | ---: | ---: | ---: |
| \([4/5,41/50]\) | The same probe as in (RP1) | \(0.854\) | \(0.900\) | \([-0.24846,0.27147]\) |
| \([41/50,167/200]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{835}\) | \(0.866\) | \(0.681\) | \([-0.2369,0.2854]\) |
| \([167/200,17/20]\) | Upper-rate Laguerres with \(\mathrm{DIRECTION}_{850}\) | \(0.909\) | \(0.682\) | \([-0.2300,0.2905]\) |

The two new probes use the named dyadic coefficient arrays in the
checker against \(u^jL_j(t)\) for \(1\le j\le24\).
The coordinates satisfy \(\sum_i\beta_i=0\).
The exact domain of each probe is the intersection of this plane with
the box from its lower and upper tercile integrals, by (RP6).
The displayed boxes enclose that domain.
In particular the proof through \(0.82\) uses the same moment
coordinates and feasible domain as (RP1).

All nonnegative angular variances in (RS1) remain available for the
joint angular pricing of (RP4)–(RP5). The resulting two-coordinate
comparison above \(0.80\) remains open.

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
In the first interval the old coefficient for degree \(j\) is
multiplied by \(((4/5)/u)^j\), with zero coefficients after degree 16.
Verify
\[
       P=I-\tau yy^{\mathsf T}\succ0,\qquad
                          kP^{-1}-G\succ0 .
\]
The values of \(k\) are \(0.853,\ 0.863,\ 0.903\), respectively.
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
