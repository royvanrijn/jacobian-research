# A Four-Term Counterexample to the Special Image Conjecture in Three Pairs

[Paper](three-pair-image-counterexample.pdf) · [LaTeX](main.tex) · [Source archive](source.zip) · [Deposited edition](published/)

A four-term polynomial and a linear multiplier suffice to disprove the Special Image Conjecture in three contraction pairs. Take

$$
f=\tau(t-y)(wz+vt),\qquad g=y.
$$

For the standard contraction map $\mathcal E$ and every $m\ge1$,

$$
\mathcal E(f^m)=0,\qquad
[t]\mathcal E(gf^m)=(-1)^{m-1}(m+1)!\,m!.
$$

Every positive power lies in the image of the three operators $\partial_t-\tau$, $\partial_z-w$ and $\partial_y-v$. Multiplying by $g$ takes every one of those powers outside the image. Dehomogenizing one pair recovers Long’s counterexample for $SU(2)$.

The current revision also proves the [two-pair identity](../../research/foundations/extended-geometry/TWO_PAIR_IMAGE_MATHIEU_COUNTEREXAMPLE.md) of bidegree $(4,4)$. Together with the one-pair theorem, it identifies **two** as the first failing pair dimension. The earlier deposit left the choice between two and three open.

[Three-pair calculation](verify_three_pair_image_mathieu_counterexample.py) · [Balanced degrees](../primitive-balanced-image-spectrum/) · [Build and metadata](metadata.json) · [Supporting records](verification.json)
