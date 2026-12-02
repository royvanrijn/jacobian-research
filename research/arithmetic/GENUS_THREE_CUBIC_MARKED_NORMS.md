# Cubic marked norms and rational interpolation charts

This note enlarges the quadratic-norm chart in
[HG7](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md#exact-tangent-calculation-hg7).
It proves a full eight-coefficient local projection and gives rational
coordinates for each individual norm identity. It does **not** give a rational
curve on the simultaneous three-row scheme, or a geometrically simple
Jacobian with exact full torsion \((\mathbb Z/3)^3\).

The primary comparison is
[Lupoian, arXiv:2210.02225v4, Proposition 2](sources/lupoian-genus-three-three-torsion-2210.02225v4.pdf).
For a monic even octic, that proposition uses the space of functions with
poles bounded by \(3\infty_++6\infty_-\), and obtains a cubic norm.
Exchanging the two infinities gives the convention used here. The arguments
below establish the chart, its boundary and its interpolation coordinates
directly; they do not require a completeness assertion for the primary chart.

## The enlarged coefficient scheme

Let \(f,g_i,\ell_i\) be monic of degrees \(8,6,2\), respectively, and put
\[
 q_i=u_i t^3+t^2+v_i t+w_i,\qquad c_i\ne0.
\]
Impose
\[
                 g_i^2-f\ell_i^2=c_iq_i^3,\qquad i=1,2,3. \tag{1}
\]
There are eight coefficients of \(f\) and twelve auxiliary coefficients
per row, hence 44 variables. The degree-twelve terms cancel identically;
equating degrees zero through eleven gives 36 equations. The HG7 seed lies
on this scheme with all \(u_i=0\); its octic and three rows are recorded
exactly in the [checker](verify_genus_three_cubic_marked_norms.py).

**Proposition HG18.** At that seed, each row's twelve-by-twelve auxiliary
coefficient Jacobian is invertible over \(\mathbb Q\). The full coefficient
Jacobian has rank 36, its kernel has dimension eight, and projection of
that kernel onto the eight coefficients of \(f\) is an isomorphism.
Consequently (1) is smooth of dimension eight at the seed, and its
coefficient projection to monic octics is étale there.

For a row, the first variation is
\[
 2g_i\delta g_i-\ell_i^2\delta f
 -2f\ell_i\delta\ell_i-q_i^3\delta c_i
 -3c_iq_i^2\delta q_i.
\]
In column order
\((\ell_0,\ell_1,g_0,\ldots,g_5,w,v,u,c)\), and coefficient order
\(t^0,\ldots,t^{11}\), the three auxiliary determinants are
\[
 9917964518400000000,\qquad
 22649241600000000,\qquad
 -831979165027663872.
\]
Their nonvanishing gives all assertions: each \(\delta f\) has one and
only one auxiliary lift in each row. This counts coefficients, rather
than dimensions of an unmarked moduli space. In particular it gives
formal lifts of arbitrary octic coefficient arcs near the seed; rational
coefficients of the entire lifted arc do not follow from étaleness.

## The divisor and its root at infinity

Work on the open locus where \(f\) is squarefree and
\(\gcd(g_i,\ell_iq_i)=1\). On \(C:y^2=f(t)\), name the infinities by
\(y/t^4=\pm1\), and set \(h_i=g_i+\ell_i y\).
At \(\infty_+\), \(h_i\) has pole order six and leading coefficient two.
At \(\infty_-\), its conjugate has the same pole order and coefficient.
Since
\[
                  h_i\overline h_i=c_iq_i^3,
\]
the pole order of \(h_i\) at \(\infty_-\) is three if \(u_i\ne0\).
At a finite root of \(q_i\), the conjugate factors cannot both vanish:
otherwise \(g_i=0\), contrary to coprimality. Each zero multiplicity of
\(h_i\) is therefore divisible by three. There is a rational effective
degree-three divisor \(D_i^{(3)}\) such that
\[
 \operatorname{div}(h_i)
       =3D_i^{(3)}-6\infty_+-3\infty_-,\qquad
 [D_i^{(3)}-2\infty_+-\infty_-]\in J[3](\mathbb Q). \tag{2}
\]

The specialization at \(u_i=0\) must retain the root at infinity. Write
\(z=1/t\) and
\[
 Q_i(z)=u_i+z+v_i z^2+w_i z^3.
\]
Near \(\infty_-\), the section \(z^3h_i\) satisfies
\[
 (z^3h_i)(z^6\overline h_i)=c_i Q_i(z)^3,
 \qquad (z^6\overline h_i)(0)=2. \tag{3}
\]
Thus its zero divisor is three times the local divisor of \(Q_i\).
When \(u_i=0\), that polynomial has a simple zero at \(z=0\).
The degree-three divisor in (2) consequently specializes to
\[
 D_i^{(3)}=D_i^{(2)}+\infty_-,\qquad
 [D_i^{(3)}-2\infty_+-\infty_-]
       =[D_i^{(2)}-2\infty_+]. \tag{4}
\]
This recovers the original HG7 class. In fact \(h_i\) itself has neither
a zero nor a pole at \(\infty_-\) in that fibre: its value there is
\(c_i/2\). The additional zero in (3) belongs to its section in the
fixed pole bundle, rather than to its divisor as a rational function.

Equations (2)–(4) define the marked torsion sections across this boundary.
On the smooth open component containing the seed they remain independent:
for every nonzero vector in \(\mathbb F_3^3\), the vanishing locus of the
corresponding combination is open and closed in the finite étale
three-torsion group scheme, and none vanishes at the seed. This does not
produce new rational points on that component.

## Rational coordinates for one row

The divisibility condition by \(\ell^2\) can be solved rationally before
matching different rows. Choose a monic quadratic \(\ell\), a polynomial
\(r\) of degree at most three, and a monic quadratic \(k\). Let
\(\operatorname{rem}\) denote remainder modulo \(\ell^2\), and set
\[
 \begin{split}
  c&=[t^2]\operatorname{rem}(r^2),\\
  q&=\operatorname{rem}(r^2)/c,\\
  g&=\operatorname{rem}(r^3)/c+\ell^2k,\\
  f&=(g^2-cq^3)/\ell^2. \tag{5}
 \end{split}
\]
On \(c\ne0\), the last expression is a polynomial: modulo \(\ell^2\)
its numerator is \(r^6/c^2-r^6/c^2=0\). It is monic of degree eight,
\(g\) is monic of degree six, and \([t^2]q=1\), with \(\deg q\le3\).
There are eight free coefficients, two of \(\ell\), four of \(r\), and
two of \(k\).

Conversely, on the coprime locus of a row of (1), \(q\) is a unit modulo
\(\ell^2\). Take
\[
 r=\operatorname{rem}(g/q).
\]
The norm identity gives \(r^2\equiv cq\) and \(r^3\equiv cg\pmod{\ell^2}\).
The condition \([t^2]q=1\) recovers \(c\), and (5) then recovers \(q,g,f\)
and the unique monic quadratic \(k\). Thus (5) is a rational coordinate
chart for a single marked row, rather than a formal parametrization.
It works equally for irreducible or split \(\ell\).

For the seed rows indexed by \(a=-1,0,2\), the coordinates are

| \(a\) | \(r\) | \(k\) |
|---|---|---|
| \(-1\) | \(-20t^3-140t^2-370t-370\) | \(t^2-8t+28\) |
| \(0\) | \(-5t^2+10\) | \(t^2-3t-7\) |
| \(2\) | \(t^2-4t+10\) | \(t^2+t+1\) |

For example, keep \(\ell=t^2+5t+7\), \(k=t^2-8t+28\), replace the
first \(r\) by \(r+s\), and use (5). This gives an actual rational
one-row family through the seed, with
\[
 \begin{split}
 c_s&=-300-280s,\\
 q_s&=\frac{40st^3+(300+280s)t^2+(600+740s)t+300+740s-s^2}
                  {300+280s}.
 \end{split} \tag{6}
\]
The seed is smooth, so the generic octic is squarefree. The checker also
verifies that its first coefficient variation is outside the three-dimensional
infinitesimal \(\mathrm{PGL}_2\) orbit of the binary octic. Thus (6) changes
geometric moduli. It carries the one marked three-torsion class; it has
not been lifted rationally to the other two rows.

Using (5) independently in three rows replaces the original 36 equations
in 44 variables by equality of the eight nonleading octic coefficients:
16 equations in 24 rational chart coordinates. Its derivative has rank
16 at the seed. Fixing all three \(\ell_i\) gives a smooth surface there:
the resulting derivative has size \(16\times18\) and rank 16. These
reductions supply smaller structured systems for constructing rational
curves; they do not imply that these simultaneous systems are rational.

## Replay and remaining construction obligation

From the canonical Linux checkout run

```sh
sage -python research/arithmetic/verify_genus_three_cubic_marked_norms.py
```

The internal replay used SageMath 10.9. It checks the exact norm inputs,
the three determinants and coefficient ranks, the inverse interpolation
formulas at the seed, the derivatives of the rational charts, and the
infinity expansions for (6) and its boundary. It is not independent
mathematical review or an external replay.

The target remains a rational point or a rational/positive-rank genus-one
curve on the **simultaneous** three-row scheme, followed by a smooth rational
specialization, an absolute-simplicity certificate and a full torsion
upper bound of 27. Neither HG18 nor the one-row rational family supplies
these global obligations.
