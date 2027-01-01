# X948 and X1020 as marked elliptic surfaces

These two equations over $\mathbb Q(t)$ can be used independently of
the [genus two search](SEARCH.md). The names identify the historical
surfaces. The local results certify explicit equations, marked points and
the checks below. They do not reprove Picard numbers or saturation.

| Model | Marked points available here | Useful test |
| --- | ---: | --- |
| [X948](x948.json) | [17 sections](x948-sections.json) | Specialization, rank jumps and quadratic base change |
| [X1020](x1020.json) | One section on the source fibration | Split singular fibres, changes of fibration and reconstruction of the second pencil |

## Loading the models

Run SageMath 10.9 from this directory. The loader reads the coefficients
directly. A finite rational parameter selects the original short
Weierstrass fibre and evaluates each marked section. Singular fibres raise
`ValueError`. Use `polynomials` for the coefficients and polynomial points
even at bad parameters.

```python
from sage.all import QQ
from models import load_surface, polynomials

E, sections = load_surface("x948")                 # Q(t), in published order
F, points = load_surface("x948", -QQ(9529)/5471)  # Q
G, marked = load_surface("x1020")                 # Q(t), source pencil
f, g, P = polynomials("x1020")                    # y^2 = x^3 + f*x + g
```

Run `sage -python models.py` for both checks, or append `x948` or
`x1020` to select one. The input coefficient lists use ascending powers
and exact rational strings. [The loader and checker](models.py) need no
external search software.

## X948 and specialization

[Elkies, Theorem 4 and §2.1](https://arxiv.org/pdf/2608.25406) gives
the fibration and sections. We use the Git blobs
`028e460709df1c92428a51d20e95eba6cf598fb1` and
`86c063cfb4f54564ebb0f97e05bb289a80b285c0` from the historical
`research/elkies-k3/data/fibrations/elkies_2026_published_r17_*.json`
at commit `8cea0cf2ad1a546fffe25ef8017f5199b8b2be2a`.

For the points given by chords, recover $y_i=y_j+m_i(x_i-x_j)$.
All 17 polynomial pairs satisfy the equation. The discriminant polynomial
$4f^3+27g^2$ has degree 24 and is squarefree. For a reduced rational
function $x=n/d$, set $h(x)=\max(\deg n,4+\deg d)$. The matrix with
diagonal 4 and off-diagonal entries $4-h(x(P_i-P_j))/2$ is positive
definite of determinant 948. The checker verifies this degree computation
directly.

Elkies §2.3 lists the following benchmarks. The rank bounds are from
the paper. Evaluating the 17 sections alone does not certify those ranks.

| Original $t$ | Reported rank at least |
| --- | ---: |
| $-2/377$ | 25 |
| $-308/251$ | 26 |
| $2456/135$ | 27 |
| $-9529/5471$ | 28 |

A useful comparison is to score rational fibres without using their rank
labels, then inspect where these four examples fall relative to controls
of similar parameter height. Reserve other fibres for testing any selection
rule. A high score is a reason to search for additional independent points.
Elkies Theorem 3 also provides a test of rank gain by quadratic base change.

## X1020 source reconstruction

The same historical commit contains
`research/elkies-k3/DET1020_EXPLICIT_RATIONAL_SOURCE_2026-09-15.md`,
`DET1020_CENTER_COMPONENT_SOURCE_CHART_2026-09-15.md` and
`scripts/certify_det1020_explicit_source.py` under that directory.
The generated coefficient packet was unavailable. The reconstruction
uses the archived parameters

$$
r=203702/35733,\qquad e=(r^2-106)/84,\qquad
\lambda=1115965697/2039997255,\qquad
\mu=-186544085931511/182748398174889.
$$

Write the marked point as $(a,c)$, with $a,c$ monic of degrees 6 and 9.
Set $a(1)=e^2/3$, $B=3a^2+f$ and $g=c^2-a^3-af$. In `chart` the five
free coefficients are $(a_0,a_2,a_3,a_4,a_5)$. First impose
$t^5\mid B,c$. Cancel degrees 17 through 14 of $g$ by descending through
$c_8,\ldots,c_5$, initially with $f_8=0$. Adjust $c_5$ and $f_8$ together
to impose $c(1)=0$, then use $f_7$ to cancel degree 13. Choose $f_5,f_6$
so that $B(1)=0$ and $B'(1)+2ec'(1)=0$.

The seven remaining equations are vanishing of the first three Taylor
coefficients of $4f^3+27g^2$ at $\lambda$ and the first four at $\mu$.
A modular search supplied the seed $(26,35,10,9,0)$ at 41. The Jacobian
has column rank five there. The checker doubles the precision, reconstructs
rationals and verifies the equations over $\mathbb Q$. It compares all
four resulting polynomials with the stored coefficients. This selects
one solution without asserting global uniqueness.

Over $\mathbb Q$, $\mathbb F_{41}$ and $\mathbb F_{59}$, the discriminant
has degree 24, orders $(10,3,3,4)$ at $(0,1,\lambda,\mu)$ and a squarefree
residual quartic disjoint from them. At each marked parameter the repeated
root of the cubic is $u=-3g/(2f)$ and $3u$ is a nonzero square, giving
two rational tangent directions. For comparison with the archive we sum
projective Weierstrass fibre counts, including infinity, and apply its
correction $(9+2+2+3)q=16q$ for the split fibres. The
[shared counter](../x1092/rank.py) gives the following corrected totals.

| $p$ | $q=p$ | $q=p^2$ |
| ---: | ---: | ---: |
| 41 | 2,436 | 2,860,376 |
| 59 | 4,548 | 12,193,016 |

The historical `DET1020_COMPLETE_MW17_EQUATION_2026-09-15.md` describes
a different fibration of source degree 20 on this surface. Its generated
pencil, Weierstrass coefficients and 17 section pairs have not been
recovered here. A reconstruction can be tested by checking both rational
maps, the displayed sections and the reported determinant 1020 against
the source. The four counts are consistency checks and do not establish
identity with a missing file.
