# Six X1020 fibres with more than 6,000 integral points each

Each of the following [X1020 specializations](../x1020/README.md)
has at least the indicated number of distinct affine integral points on
its global minimal Weierstrass model. Each listed abscissa contributes
two points. The rank column is a separate lower bound over $\mathbb Q$.

| Compact $r$ | Rank at least | Certified abscissas | Integral points at least |
|---:|---:|---:|---:|
| $-198/5$ | 24 | 4,394 | 8,788 |
| $-5713/2297$ | 26 | 3,956 | 7,912 |
| $-25/26$ | 22 | 3,887 | 7,774 |
| $-13/2$ | 18 | 3,643 | 7,286 |
| $-85/54$ | 22 | 3,371 | 6,742 |
| $-1585/254$ | 24 | 3,294 | 6,588 |

For historical context [Elkies, Oberwolfach Report 34/2007, PDF page 48](https://publications.mfo.de/bitstream/handle/mfo/3020/OWR_2007_34.pdf?isAllowed=y&sequence=1)
gave a lower bound of 2,810 pairs for a curve of rank at least 25.
The table makes no claim to a current record or to exhaustive counts.

## Certificates

Run `python3 integral.py` in this directory. The [checker](integral.py)
uses only the standard library, the [stored witnesses](integral.json),
the [compact model](../x1020/model.json) and the existing
[reduction certificate](../x1020-search/README.md#certificates).

For $r=m/n$ in lowest terms let $A=n^8 A(r)$ and $B=n^{12}B(r)$ denote
the homogeneous coefficients in the short model. The checker verifies
smoothness and the rational witnesses on that model, then proves
independence by the full binary reduction rank and one prime with odd
group order.

On the displayed integral model
$y^2+a_1xy+a_3y=x^3+a_2x^2+a_4x+a_6$, put $b_2=a_1^2+4a_2$.
Completing the square and shifting $x$ gives short coefficients
$-c_4/48,-c_6/864$ in coordinates
$X=x+b_2/12,\ Y=y+(a_1x+a_3)/2$. The checker finds an integer
$u>0$ with $u^4 c_4=-48A,\ u^6 c_6=-864B$.
Thus $(u^2X,u^3Y)$ gives the required isomorphism.
A reduction of discriminant valuation by an integral change to a
smaller local model at $p$ would require $p^4\mid c_4$ and
$p^6\mid c_6$ by the scaling of the invariants. No prime satisfies
both conditions in these six models, proving minimality.

For each distinct stored integer $x$ the checker recovers one ordinate
by the quadratic formula with integer square root, computes its inverse
$-y-a_1x-a_3$, and verifies both solutions by exact substitution.
It requires the two ordinates to differ.

## Discovery

The search used the same short-combination idea as the
[rank-28 fibre calculation](FIBRES.md), applied across ranks. We reduced
each height pairing rounded after scaling by $10^5$, enumerated
short lattice vectors up to sign, and used high-precision real group
addition to propose nearby integer abscissas. The height bound and
candidate budget varied by pass. Numerical errors or truncation can
miss points. The lower bounds rely only on the exact certificates.
