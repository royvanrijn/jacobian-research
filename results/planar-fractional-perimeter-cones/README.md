# Minimal cones and interior regularity for planar fractional perimeter

[Paper](planar-fractional-perimeter-cones.pdf) · [LaTeX](main.tex) · [Source archive](planar-fractional-perimeter-cones-hexagon-source.zip) · [Technical companion](VERIFICATION.md)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.11065v1) · 29 December 2026 · [Deposited files](published/)

How many regions can meet at a point in a partition that minimizes fractional perimeter? The paper treats finitely many phases in the plane, with equal weights for every pair of phases and no prescribed areas. The interaction between points $x$ and $y$ in different phases has weight $|x-y|^{-2-s}$.

## A straight line or a three-way junction

A cone is a partition that looks the same at every magnification about its vertex. [Theorem 1](planar-fractional-perimeter-cones.pdf#page=1) classifies all nonconstant locally minimizing cones for every $0<s<1$. A line separates two half-planes, or three rays divide the plane into sectors of $120^\circ$ each. This gives the full range of orders in the conjecture of Cesaroni and Novaga.

A single phase may occupy several sectors. In the cyclic pattern $A,B,A,C$, moving one sector labelled $A$ changes its interaction with the other. The proof estimates both moving faces together to show that a suitable local change lowers the perimeter. [Figure 1](planar-fractional-perimeter-cones.pdf#page=3) shows the motion, and [Table 1](planar-fractional-perimeter-cones.pdf#page=4) tracks the contributions from the surrounding phases.

## What happens near a junction

[Theorem 2](planar-fractional-perimeter-cones.pdf#page=1) applies to general local minimizers. The interior interface is smooth except at isolated triple points. At each one, exactly three $C^{1,\alpha}$ arcs meet at $120^\circ$, with $\alpha>0$ depending only on $s$.

The cone classification alone leaves open whether the three rays could rotate as the scale shrinks. [Sections 8 and 9](planar-fractional-perimeter-cones.pdf#page=9) bound the normalized extension energy excess by $O(r^s)$. This gives a unique limiting orientation and a unique assignment of the phase labels to the three sectors.

[Cone classification](../../research/plurality-stability/PLANAR_FRACTIONAL_CONES.md) · [Interior regularity](../../research/plurality-stability/PLANAR_FRACTIONAL_INTERIOR_REGULARITY.md) · [Review record](verification.json) · [Publication metadata](metadata.json)
