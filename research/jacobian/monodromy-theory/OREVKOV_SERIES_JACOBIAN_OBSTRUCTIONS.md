# A polynomial obstruction for six members of the Orevkov series

Adachi [II, §7(a)](sources/adachi-2612.01005v1.pdf) asks about the
data \(\mathfrak S(e)\) for \(e\equiv2\bmod3\), and mentions rank
experiments for \(e=2,5,8,11,14\). We prove a finite algebraic
obstruction for those five values and \(17\). The argument uses the
first six homogeneous equations, with a separate parity argument at
one exceptional parameter. The transfer from boundary geometry is
conditional on the cited preprint inputs. No formal verification,
independent replay or external review is claimed.

## The polynomial equations

**Theorem (six finite Jacobian obstructions).** Work over \(\mathbb C\).
Let \(e\in\{2,5,8,11,14,17\}\), \(d=4e,\ n=3e+1\). Choose scalars
\(u,c,\lambda,v,m,b,C\) with \(C\ne0\) and a monic polynomial
\(\psi\) of degree \(e\). Set
\[
 a=x-uz,\quad \beta=a^3z-ma^2-ba,\qquad
 t=z(x^2-z^2)+2z(cx-\lambda z)+vz-mx.
\]
There is no polynomial \(g\) of degree at most \(d\) with
\[
 J(g,t)=g_x t_z-g_z t_x=a\psi(\beta)-C.                 \tag{1}
\]

This is an algebraic statement independent of any existence or
classification theorem for Keller maps. In particular \(v\) is free,
and we impose no nonvanishing assumptions on \(c,\lambda\) or \(u\).

### The triangular calculation

Write \(t_i,g_i\) for the homogeneous pieces of degree \(i\).
For \(w=0,\ldots,5\) put \(k=d-w\). In degree \(k+1\), subtract
\(J(g_{k+1},t_2)+J(g_{k+2},t_1)\) from the right side of (1), with
pieces above \(d\) zero. The remaining target must be \(J(g_k,t_3)\).
For a monomial \(x^i z^{k-i}\) this operator has coefficients
\(3i-2k\) at \(x\)-degree \(i+1\) and \(-3i\) at \(i-1\).
Thus descending elimination determines the coefficients successively,
leaving a condition at \(x\)-degree zero. If \(3\mid k\) there is one
additional condition at \(2k/3+1\). Set the free coefficient at
\(2k/3\) to zero. This is legitimate for a putative solution by
subtracting a multiple of \(t^{k/3}\), whose leading form has that
coefficient one. This subtraction preserves (1) and every higher piece.

Let \(h=[T^{e-1}]\psi(T)\). The right side in these six degrees
contains precisely the terms
\[
 {e-j\choose r}{e-j-r\choose s}\,
 h^j(-m)^r(-b)^s a^{n-3j-r-2s}z^{e-j-r-s},
 \quad 4j+2r+3s=w,\quad r+s\le e-j
\]
for nonnegative \(j,r,s\). Indeed the coefficient of \(\beta^{e-j}\)
first enters at weight \(4j\), so only \(j=0,1\) occur. The constant
term has weight \(d+1\).

At weight zero the single remaining condition, made monic, is
\(f(u)=0\), of degree \(n\). At even \(e\) it has a simple factor
\(u\), treated separately below. Let \(F=f/u\) in these cases and
\(F=f\) otherwise. Compute in \(\mathbb Q[u]/(F)\). A unit in this
ring is nonzero at **every** complex root of \(F\). No irreducibility,
squarefreeness or numerical root isolation is needed.

1. At weight one the condition is linear homogeneous in \(c,\lambda\)
   with unit coefficient of \(\lambda\). At weight two there are two
   affine conditions on \(v,m\) with unit determinant. Their matrix
   is independent of \(c,\lambda\), since \(v,m\) act only on
   \(g_d\) or the first correction of \(\beta^e\). The remaining
   terms are homogeneous quadratic in \(c,\lambda\).
2. If \(c=0\) this forces \(\lambda=v=m=0\). Then \(dt\) vanishes
   at the origin, contradicting (1). Otherwise scale to \(c=1\).
   Explicitly replace \(x,z\) by \(cx,cz\), divide \(t,g\) by
   \(c^3,c^d\), divide \(m,v,b,C\) by \(c^2,c^2,c^3,c^{d+1}\)
   respectively, and use \(c^{-4e}\psi(c^4T)\).
3. Solve the first two layers, then the single affine equations in
   \(b\) at weight three and \(h\) at weight four. Both coefficients
   are units. At weight five **each** of the two remaining conditions
   has unit left side when written with right side zero. This contradicts
   (1) at every nonzero root.

The exact calculations in these steps are given by
[the checker](verify_orevkov_series.py). It obtains the affine columns
by differences at zero and one, checks every inverse by multiplication,
and substitutes every solved layer back into its homogeneous equation.
The determinants and residuals are tested over the rationals. Run
from the repository root with Python 3.12 and python-flint 0.9.0.

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_orevkov_series.py
~~~

| \(e\) | \(9e\) | \(\deg F\) | \(u=0\) root | Unit residuals at weight five |
|---:|---:|---:|:---:|---:|
| 2 | 18 | 6 | yes | 2 |
| 5 | 45 | 16 | no | 2 |
| 8 | 72 | 24 | yes | 2 |
| 11 | 99 | 34 | no | 2 |
| 14 | 126 | 42 | yes | 2 |
| 17 | 153 | 52 | no | 2 |

### The zero root

At \(u=0\) the first condition is a nonzero multiple of \(c\).
With \(c=0\) the weight-two matrix remains invertible and the solution
has \(m=0\) at \(\lambda=1\), as checked over \(\mathbb Q\).
Homogeneity gives \(m=0\) for all \(\lambda\), including zero.
The rest is the parity argument of [II, Lemma 6.1 and Proposition
6.5](sources/adachi-2612.01005v1.pdf), included to make its scope clear.

Now \(t\) is even in \(x\), and \(\beta=x^3z-bx\) is odd. The even
part of (1) has left side \(J(g_{\rm odd},t)\) and right side
\(x\psi_{\rm odd}(\beta)-C\). In particular \(g_{\rm odd}\ne0\).
Its top form \(G\) of degree \(k\ge1\) has nonzero Jacobian with
\(t_3\) since the only possible kernel is spanned by the even form
\(t_3^{k/3}\), by the elimination above. So the right side must have
degree at least two. If \(j\) is the highest odd exponent of \(\psi\)
with nonzero coefficient, then \(k=4j\) and \(J(G,t_3)\) is a nonzero
multiple of \(x^{3j+1}z^j\). This is impossible. In descending
elimination at even \(x\)-degrees, the targeted row \(3j+1\) forces
a nonzero odd coefficient of \(G\), and each lower even row forces
another nonzero odd coefficient down to degree one. Indeed \(3i-2k\)
never vanishes for odd \(i\). Row zero then fails. This finishes
the proof.

## Transfer to Orevkov maps

Use [Adachi I, Definition 1.1](sources/adachi-2612.00809v3.pdf).
The complex plane Keller map is noninjective, its branch curve has one
place at infinity with two characteristic pairs, it has one dicritical
component, and the specified boundary curve \(L_1\) is unsplit.
By Corollary 7.10(a) it suffices, under the first conditions, to
find a boundary component on a smooth projective compactification of
the range with exactly one curve above it in the normalization.
The [six-sheet boundary budget](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md)
alone does not supply these hypotheses.

* **Small degree.** By I, §9 and Appendix A, degree \(N\le9\) forces
  \(N=9\) and the data \(\mathfrak S(1)\). By Theorem 8.1(c) and
  Proposition 8.2 the component degrees in suitable coordinates are
  \(64,48\). The retained plane theorem through degree 104 excludes
  these. Alternatively use [II, Theorem 1.1](sources/adachi-2612.01005v1.pdf)
  at \(e=1\). Thus the conditional floor is ten for Orevkov maps.
  The enumeration and the geometric reduction have separate proof
  obligations. We have not replayed the author's Lean development.
* **Series.** Use the full data \(\mathfrak S(e)\) of II, Definition
  3.1, with \(e>0,\ 3\nmid e,\ N=9e\). The degree alone does not
  specify the data. Proposition 3.7 and Theorem 4.3 reduce them to
  \((\mathrm{Cf}_e)\). Lemmas 5.4 and 5.5, Proposition 5.7 and
  (5.5)–(6.1) give (1) with \(z=\rho,\ x=\alpha+y_0\rho,\ u=y_0\),
  \(c=c_1,\ m=\mu_3,\ b=\mu_2,\ v=c_1^2-\lambda^2-2s,\ C=c_0\).
  The coordinate change has determinant one. Drop the constant of
  \(t\) and divide \(g\) by \(2\varepsilon\), which is nonzero.
  This derivation precedes the residue restriction \(e\equiv1\bmod3\).
  The six obstructions above cover the other class through \(17\).
  With II, Theorem 1.1, the first possible index is therefore **20**,
  giving **\(N\ge180\)** in this series. Existence at 20 is undecided.
* **Local tests.** [III, Theorem 1.1](sources/adachi-2612.01330v1.pdf)
  excludes three precise tuples \((N,n,d_H,\Gamma_D)\). They are
  \((16,5,3,\langle6,9,5\rangle)\), \((21,5,2,\langle8,12,7\rangle)\)
  and \((22,10,1,\langle4,6,3\rangle)\). The middle tuple gives
  component degrees \(72,108\) in suitable coordinates. Reversing this
  implication would require proving the boundary data for all remaining
  maps with those degrees.
* **Pencil test.** [IV, Theorems 1.1–1.3 and §6.4](sources/adachi-2612.01169v1.pdf)
  imposes three coprimality conditions and, for
  \(\tilde d'_1\in\{1,2\},\ d_H+n<\tilde d_D,\ d_\Lambda\ge2\),
  a comparison with the semigroup generated by \(d_\Lambda,\tilde d_2\).
  In the series \(\mathfrak S(e)\), \(d_\Lambda=1\), so that
  positive-genus obstruction does not apply.

**Open question (uniform obstruction).** For \(e\equiv2\bmod3\)
prove that the weight-one through weight-four pivots are units off the
zero branch and the two final residuals have no common zero there, or
derive a later obstruction on the exceptional factors. A possible
approach uses the three-term recurrence of II, Lemma 6.3, for the
shifted moments defining \(f\) to control the gcds. The finite proof
does not settle this question.
