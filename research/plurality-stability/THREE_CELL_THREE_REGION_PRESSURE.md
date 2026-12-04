# Three radial regions required by an adverse arc profile

Let \(p(t)\in\Delta_3\) have ordinary Gaussian balance,
\(t=|x|^2/2\), \(b=(1,1,1)/3\), and \(z=p-b\). Write \(X_r\)
for the exact independently aligned-arc gain and put
\[
 E(B)=\int_B w(t)|z(t)|^2\,d\nu(t),\qquad
 w(t)=\min(\sqrt t,1),\qquad d\nu=e^{-t}dt.
\]
If a nonconstant profile satisfies \(X_r\ge0\), then the following
necessary conditions hold.

- For \(197/250\le r\le4/5\), each of the three intervals
  \([0,19/100)\), \([19/100,5/4]\), and \((5/4,\infty)\) has
  \(E(B)>E([0,\infty))/8000\).
- For \(197/250\le r\le17/20\), the middle interval
  \([19/100,7/4]\) has \(E(B)>E([0,\infty))/8000\).

In particular, at correlations through \(4/5\), a profile supported
on both radial extremes cannot be adverse if its deviation vanishes
or is sufficiently small throughout the intermediate annulus.
All conclusions apply at arbitrary width amplitudes. The global
comparison remains open for profiles that meet these energy
requirements.

The aligned-arc formulation uses the same circular rearrangement
starting point as the positive-correlation comparison in Appendix A
of Heilman. The proof here uses the exact polar variance expansion
and separates the omitted radial region before estimating the centered
Laguerre quadratic form.
[Heilman, Appendix A](https://arxiv.org/html/2608.00333v1#A1)
· [Polar diagonal and variance](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Central-region necessity](THREE_CELL_RADIAL_SUPPORT_PRESSURE.md#required-energy-in-the-central-disk)

## Angular variance from the omitted radii

Use \(d=1-r^2\), \(x=r^2t/d\),
\(\mathscr D=|z|^2-g_x(p)\), \(a_n(x)=e^{-x}(2\sqrt{x})^n
\Gamma(1+n/2)/n!\), and
\[
 q^\oplus_{n,m}=2^{1-n}\binom{n}{(n-m)/2},\qquad
 \Delta_m(p_i)=\frac{\sin(m\pi p_i)-\sin(m\pi/3)}{m\pi},
\]
for \(m>0\) of the parity of \(n\). Let \(M\) be the radial region
on which the profile has little energy, and \(S=M^c\).
The exact comparison (RS1) is radial positive energy minus
\(\int\mathscr D\,d\nu\) and all the angular variances.

For a fixed \(n,m,i\), split \(\Delta_m(p_i)\) into
\(f_S=1_S\Delta_m(p_i)\) and \(f_M=1_M\Delta_m(p_i)\).
In \(L^2(\mu_n)\) subtract their respective means. Cauchy–Schwarz
on \(S\) gives
\[
 \operatorname{Var}_{\mu_n} f_S\ge
          \mu_n(M)\int_S|\Delta_m(p_i)|^2\,d\mu_n .
\]
For the sum, the squared norm of the centered vectors satisfies
\(\|u+v\|^2\ge(9/10)\|u\|^2-9\|v\|^2\).
Use the full collection of angular harmonics for \(n\le56\) and
the crude upper \(|\Delta_m(p_i)|\le|z_i|\) on \(M\).
The exact angular cost plus the diagonal is bounded below by
\[
 \int_S\left(\mathscr D(t,p)+\frac9{10}\sum_{n\le56}
       a_n(x)\mu_n(M)\sum_{m>0}q^\oplus_{n,m}
         \sum_i|\Delta_m(p_i)|^2\right)\,d\nu
       -9H_M\int_M |z|^2\,d\nu,                                 \tag{TR1}
\]
where \(H_M\) is an upper bound on the angular-degree envelope
\(\sum_{n\le56}a_n(x)(1-q_{n,0})\) for \(t\in M\).
The omitted angular variances and the diagonal loss on \(M\) are
nonnegative. The angular coefficient envelope is at most
\(K_x(1)-1\le2\sqrt{\pi x}\) by (DV1) and the radial
zero-mode diagonal. If \(M=[a,b]\), use \(x\le r_{\rm hi}^2 b/(1-r_{\rm hi}^2)\).
If \(M=(a,\infty)\), use \(H_M=2\sqrt{28\pi}\).
Indeed the envelope is bounded by this expression up to \(x=28\),
and all 56 retained degree weights decrease thereafter.

## Directed lower cost on the two retained radial parts

A lower row \(w(t)q(t)|z|^2\) bounds the integrand in parentheses
in (TR1), uniformly over all widths on \(S\). Divide \(S\) into cells
of width at most \(1/64\) in \(u=\sqrt t\), split at \(u=1\)
if applicable, and use a last half-line starting at \(u=4\)
when \(S\) is unbounded. On that half-line use (LB3) and drop the
added variance. All other cells use the following uniform estimates.

For each rate slab, lower-bound the annular mass \(\mu_n([a,b])\)
by the regularized upper Gamma function of order \(1+n/2\)
at \(a/(1-r_{\rm hi}^2)\), minus the same function at
\(b/(1-r_{\rm lo}^2)\). Clip the difference at zero.
For an unbounded interval omit the second term.
For each spatial cell, use the smaller endpoint of
\(x^{n/2}e^{-x}\) when \(w=1\).
When \(w=u\), use \(a_n(x)/u\), whose radial factor is
\(\sqrt{\kappa}\,x^{(n-1)/2}e^{-x}\) with \(\kappa=r^2/d\).
Use the lower endpoint of \(\sqrt\kappa\) and the smaller endpoint
of the unimodal \(x\)-factor. All estimates enclose the entire
radial cell and rate slab.

For the diagonal, the truncated polar degrees are nonnegative by
(DV7). Their lower weights and the lower variance weights just
described give a separable cost in the three widths. For
\(|z|\ge3/50\) use the width grid of denominator 288.
Round to neighboring grid widths by dependent rounding that keeps
their sum and their means. Each width variance is at most
\(1/(4\cdot288^2)\). The scalar functions \(a_m(p_i)^2\) and
\(\Delta_m(p_i)^2\) have absolute second derivative at most \(2\)
and upper second derivative at most \(6\), respectively.
If \(L\) is the corresponding weighted sum of these bounds for
one coordinate, subtract \(3L/(8\cdot288^2)\) from the nodal cost.
Take the minimum of the corrected cost divided by \(|z|^2\)
over all rounded vertices with \(|z|\ge3/50-2/288\).
Each affected rounded vertex meets this weaker distance threshold.
The centered square \(|z|^2\) has nonnegative second derivative,
so subtracting the resulting lower ratio times \(|z|^2\) introduces
no additional upper curvature. The interpolation therefore gives
the stated lower cost at the original width.

For \(|z|\le3/50\), the paths from the equal widths all have
\(p_i\in[1/4,1/2]\). Use the exact diagonal Hessian row \(1-K_x(-1/2)\),
with Taylor loss at most
\((2\pi/3)\sqrt{\pi x}\,e^{-x}|z|\) in its quadratic coefficient.
This follows as in (LB4) from
\(\partial_c K_x(c)\le\sqrt{\pi x}e^{-x}\) for \(c\le0\).
For each retained angular variance diagonal use the linearized
square coefficient \(\cos^2(m\pi/3)\), decreasing it by
\((m\pi/2)|z|\) when \(3\nmid m\), or by \((m\pi)^2|z|^2/3\)
when \(3\mid m\), by the same scalar Taylor bounds in (LB4).
Take the smaller lower bound from the two width cases.

## One balance price for the retained and omitted parts

Let \(E_S=\int_S wq|z|^2\,d\nu\) and \(O_M=\int_M|z|^2\,d\nu\).
Use the first 24 radial Laguerre probes at \(r_{\rm hi}\) on each
rate slab and choose their balance price by projecting away
ordinary balance in \(L^2(S,wq\,d\nu)\). Use that same price for the
omitted region \(M\). This subtraction preserves the full radial
moments. Denote by \(\lambda_S,\lambda_M\) the upper centered
Gram norms with inverse weight \(1/(wq)\) on \(S\) and weight one
on \(M\), respectively. The checker evaluates both with the
Gaussian moment recurrence and encloses the spectral norm by
an even power trace of the dyadic midpoint plus the Frobenius
radius. The positive radial tail is bounded by (DV5) with
\(\epsilon=\epsilon_{24}(r_{\rm hi})\).
Using \(\underline q\le q\), the full upper bound from (TR1) is
\[
 X_r\le -E_S+
     \bigl(\sqrt{\lambda_S E_S}+\sqrt{\lambda_M O_M}\bigr)^2
     +\epsilon E_S/\underline q+(9H_M+\epsilon)O_M.              \tag{TR2}
\]
The following directed caps bound the positive terms in (TR2)
divided by \(E_S\) when \(O_M\le\eta E_S\).

| Rate band | Omitted region \(M\) | Rate slab width | \(\eta\) | \(\underline q\) | Mixed cap |
| --- | --- | ---: | ---: | ---: | ---: |
| \([197/250,4/5]\) | \([19/100,5/4]\) | \(3/1000\) | \(3/5000\) | \(0.815\) | \(0.995449\) |
| \([197/250,4/5]\) | \((5/4,\infty)\) | \(3/1000\) | \(13/20000\) | \(0.425\) | \(0.981473\) |
| \([197/250,17/20]\) | \([19/100,7/4]\) | \(31/5000\) | \(1/2500\) | \(0.815\) | \(0.989636\) |

All caps are smaller than one. If \(E_S=0\) and the omitted region
satisfies the bound \(O_M\le\eta E_S\), the profile is constant.
Otherwise this proves strict comparison under that inequality.
For the stated adverse conditions use \(E_S\ge\underline q E(S)\)
and \(E(M)\ge\min(1,\sqrt{\inf M})\,O_M\).
For the central region on the smaller rate band,
(RS2) and the central pressure test give
\(E([0,19/100))>(0.212/1600)E([19/100,\infty))\).

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_three_region_pressure.py

[Directed checker](check_three_cell_three_region_pressure.py)
