# Genus two sections of X948 and X1020

The best section found on [X948](README.md) has **at least 50 rational
points**. On X1020 both tested projections gave examples with **at least
eight**. All three samples fell short of [Sutherland's 738](https://math.mit.edu/~drew/g2ratpoints738.html).
The line counts refer to individual presentations. They do not count
isomorphism classes or bound the number of rational points on a curve.

| Plane | Split lines used | Certified split conics | Sections tested | Searched deeper | Best found |
| --- | ---: | ---: | ---: | ---: | ---: |
| X948 | 15 | 503 | 16,604 | 310 | 50 |
| X1020 source | 2 | 0 | 17,279 | 32 | 8 |
| X1020 after quadratic transformation | 1 | 1 | 29,688 | 64 | 8 |

## From a marked section to a plane

Start from $y^2=x^3+fx+g$ with the point $(a,c)$ of polynomial degrees
$(6,9)$. On X1020 take the [source section](x1020.json). On X948 use
$P_2-P_{17}$ in one-based order. Its x-coordinate has denominator
proportional to $(t-55/13)^2$. Substitute $t=55/13+1/s$ and multiply
$x,y,f,g$ by $s^4,s^6,s^8,s^{12}$ respectively. Rename $s$ as $t$.

Put $X=x-a$, $U=(y+c)/X$ and $v=U+\lfloor c/a\rfloor$, where the floor
denotes polynomial quotient. Substitution and cancellation of $X$ give

$$
X^2+(3a-U^2)X+3a^2+f+2Uc=0,\qquad
D=U^4-6aU^2-8cU-3a^2-4f.
$$

On the open set where the substitutions are defined, $Y^2=D$ has inverse
$X=(U^2-3a+Y)/2$, $x=a+X$, $y=UX-c$. The two discriminants in $(v,t)$
have total degree six. Homogenize with $w$ and substitute each matrix in
[planes.json](planes.json) times a column of three new variables.
[check.py](check.py) verifies the result equals a nonzero rational square
times the stored sextic $S$. Coefficients of degree $n$ are ordered by
$x^{n-i}y^{i-j}z^j$ with increasing $0\le i\le n$, then $0\le j\le i$.

For the third plane (`flip`), let $M$ have as columns the last three
marked singularities on the X1020 plane. Substitute
$T=M(yz,xz,xy)^{\mathsf T}$ in its sextic and divide by $(xyz)^2$.
This quadratic transformation is invertible on a dense open set since
coordinatewise inversion is an involution there. The lift through the
square factor just rescales the double-cover coordinate. The single split
conic recovered on this plane is the transform of the original line
$2x+y=0$, since
$2T_1+T_2=-152551xy+5967731xz+561yz$ in one-based order.
This explains why the change of coordinates supplied little new leverage.

## Exact lower bounds

A split line has nonzero square restriction. Each entry of
[conics.jsonl](conics.jsonl) gives a smooth conic $q$ and an identity
$S=g^2+qh$ with $q\nmid g$. Thus rational intersections with either type
of curve yield square values. The checks include all listed singularities,
split lines and conics. No completeness assertion is made for those lists.

On X948, [cross.py](cross.py) changes coordinates so every conic has
nonzero leading coefficient and uses [homogeneous elimination](../x1092/pair.py)
to intersect the pairs over $\mathbb Q$. This gives 69,329 points on two
conics, 17 on three and one singularity on 225. The 17 triple crossings
give 136 distinct secants. The leader, with line normal $(27,14329,253703)$,
passes through two triple crossings. Its 25 distinct projective positions
comprise 15 from split lines, eight on one conic each and the two triple
crossings. All give nonzero square values, hence 50 points.

[sections.jsonl](sections.jsonl) records 406 deeper tests. For each reduced
integral basis $U,V$ of a line, the verifier checks $F(x,z)=S(xU+zV)$,
squarefreeness of $F(x,1)$ and degree five or six, including the condition
for smoothness at infinity. Thus the double cover is branched at six simple
points and has genus two. The verifier counts distinct primitive pairs
$(x,z)$ up to sign and both integer roots of $F(x,z)$, counting zero once.
These explicit witnesses certify lower bounds independently of the search
heuristics.

## Selection and replay

The modular sieve used 31, 37, 41, 47, 53, 59 and 61, plus 43 on X948.
The X1020 source has denominators divisible by 43. The three lifts used
160, 260 and 360 base-$p$ digits respectively. A conic through a marked
singularity modulo $p$ was constrained to keep that incidence. Singular
reductions, deficient Jacobians, inconsistent lifts or failed rational
reconstruction can discard conics. In particular none of the 37 modular
candidates on the first X1020 plane produced a certificate.

* X948 gave 474 primitive plane points of height at most 10,000 off
  the split lines. We joined pairs of height at most 4,500 and used
  `k3inc` at line height 400 for incidences with at least three points.
  [dual.py](dual.py) also screened the $17\cdot69329$ triple-to-double
  joins for a square restriction discriminant on at least six conics.
  For a line normal $l$ and conic matrix $Q$ with $2q=x^\mathsf{T}Qx$
  the square test is $-l^\mathsf{T}\operatorname{adj}(Q)l$, by restricting
  to a basis of the line. There were 28 distinct qualifying joins. After
  deduplication, 136 triple-to-triple secants, 27 mixed joins, one incidence
  and 16,440 small-point secants remained, in that priority order.
* On the first X1020 plane the same point sieve returned zero off the two
  split lines through height 10,000. For both X1020 planes, joining two
  singularities gives a restriction $x^2z^2(Ax^2+Bxz+Cz^2)$. We parametrized
  the residual conic from a square value where available. [panel.py](panel.py)
  samples 19 slopes per usable pair and joins the resulting points,
  excluding lines through marked singularities. The first plane supplied
  195 points and the transformed plane 222. On the transformed plane
  22,584 secants gave six points each. Joining the 222 points to 32 points
  on the split conic yielded another 7,104 sections with eight each.

The [shared section search](../x1092/search.py) combines geometric seeds,
`g2rp` to x-height 3,000 and `cubic` for up to 30 passes. The direct bound
does not constrain geometric or interpolated points. [pack.py](pack.py)
retains all X948 tests except small-point secants below 40, plus the 32
best tests per X1020 method and plane. At ties it prefers smaller line
height, then lexicographic order. All 406 were rerun at 100,000. The best
three per group where available and all counts at least 48 were retested at
500,000, covering 31 sections. The maxima did not change.
[summary.json](summary.json) records the first-pass distributions and
SHA-256 digests of the full, deterministically ordered first-pass outputs.

Run the certificate check from this directory with SageMath 10.9.

```sh
sage -python check.py
```

For the optional search replay set `UPSTREAM` to the
[Sutherland source checkout](https://github.com/AndrewVSutherland2/g2ratpoints738/tree/32f1f72184c6c84ee92a78f1b0ff618f037f2d68).
Use a fresh output directory with Ubuntu 24.04, Python 3.12 with NumPy,
GCC 13, GMP and SageMath 10.9.

```sh
bash replay.sh "$UPSTREAM" ../../../.scratch/replay-x948-x1020 14
```

[replay.sh](replay.sh) checks the [upstream blob IDs](../genus-two-conic-search/upstream.blobs).
[wide.py](wide.py) adapts the plane sieve to GMP coefficients. The conic
lifter uses an integer square root at high precision. The internal replay
matched both JSONL files and the summary byte for byte.
