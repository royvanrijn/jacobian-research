# Proper rays for the translated Gaussian mass map

Let \(A\) be a planar three-cell Gaussian noise-stability maximizer at a fixed positive correlation, with positive prescribed masses \(v=(v_1,v_2,v_3)\). Use its strict-winner representatives \(O_1,O_2,O_3\). Write
\[
 M(q)=\int \mathbf 1_A(q+x)\,d\gamma_2(x),
 \qquad
 L=\{y\in\mathbb R^3:\textstyle\sum_i y_i=0\}.
\]
The translated mass map is real analytic, has \(M^{-1}(v)=\{0\}\), and has an invertible derivative from \(\mathbb R^2\) to \(L\) at zero. In addition, for some \(c>0\),
\[
             \|M(q)-v\|_1\ge c\min\{|q|^2,1\}.
\]
These are the translation-degree estimates (TD1)–(TD5). The constant can be taken uniform for balanced maximizers on compact positive-correlation bands.
[Translation degree and the quantitative mass separation](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-unique-balancing-translation)

For each ray of directions \(t h\), \(t>0\), in \(L\), its preimage under \(M-v\) contains a proper embedded ray issuing from zero. Rays selected for distinct quota directions are disjoint off zero. Their first intersections with each centered circle have the same cyclic order as the quota directions, up to reversal by the sign of the determinant at zero.

In particular each label \(k\) has a proper path of translates whose window masses favor \(k\) over its prescribed mass while decreasing each of the other two masses. Every point of this path off zero lies within distance \(\sqrt{2\log(1/v_k)}\) of \(O_k\), with uniformly positive \(k\)-area in the corresponding balls outside a fixed central disk. If \(O_k\) has only bounded components, there must be an escaping chain of distinct such components with consecutive Euclidean distance less than \(2\sqrt{2\log(1/v_k)}\).

## The sign-changing level curve

Fix a unit vector \(h\in L\). Choose a perpendicular unit vector \(h^\perp\in L\) and set
\[
 F(q)=h^\perp\cdot (M(q)-v),\qquad t(q)=h\cdot (M(q)-v).
\]
Centered Gaussian convolution of a bounded indicator is real analytic, so \(F\) and \(t\) are real analytic. The nonzero derivative of \(F\) at zero in particular makes it nonidentically zero. Along its smooth zero curve at zero, \(t\) has a nonzero derivative, since the two rows of the derivative of \((F,t)\) are independent there.

Use the one-dimensional edges of \(F=0\) on which the two adjacent open regions have opposite signs of \(F\). Their closure is a locally finite embedded graph, allowing loops and edges without finite end vertices. Here one uses planar local analytic stratification, including that finitely many distinct analytic half-arcs meet at each finite singular point. Each half-arc meets every sufficiently small centered circle about that point once, and the signs between them are constant. Edges with the same sign on both sides are discarded. Every vertex of the retained graph then has even valence: the sign changes precisely on crossing a retained half-arc and must return to its initial value around that circle. Isolated zeros have no retained edges. On each compact set only finitely many local graph branches are needed, by a finite subcover of the local stratification charts.
[Planar analytic jump stratification and its local finiteness](THREE_CELL_CONNECTED_NETWORK_TOPOLOGY.md#the-local-graph-and-its-three-faces)

Intersect this graph with \(\{t\ge0\}\). The only point of the graph with \(t=0\) is zero, because \(F=t=0\) is equivalent to \(M=v\). Thus the intersection changes no valence other than at zero. The regular zero curve there supplies one retained half-edge, since \(t\) increases in one direction and decreases in the other. Zero has valence one, and every other finite vertex has even valence.

The component containing zero is unbounded. If it were bounded, then closedness and local finiteness would make it a finite graph with exactly one odd vertex, contradicting the sum of the valences. One can further realize a proper embedded path in this component. Add degree-two subdivisions at intersections with centered circles of radii tending to infinity. Choose radii on whose circles \(F\) is nonidentically zero, which is possible by analyticity and the fact that \(F\) is not the zero function. Each such intersection set is finite, by analyticity on the compact circle. The local graph and these subdivisions give a connected locally finite combinatorial graph with compact edges. It has infinitely many vertices. A rooted tree of shortest paths has finite degree and infinitely many levels, so it contains an infinite simple path from zero. The embedded path is proper because any compact set meets just finitely many edges of the subdivisions. This proves the claimed inverse ray:
\[
          M(q)=v+t(q)h,\qquad t(q)>0\text{ on the path off zero}.
                                                               \tag{TR1}
\]

For two distinct quota rays, their inverse rays have no common point outside zero because \(M(q)-v\) cannot belong to both target rays. For any finite collection of distinct quota directions, the local ordering of the inverse rays near zero is determined by \(DM(0)\). The initial arcs from zero up to their first intersections with a fixed centered circle are disjoint in its open disk. Their order at the boundary is the local order at zero, by the Jordan curve theorem applied to pairs of arcs joined by one of the boundary intervals. This proves the stated cyclic order.

## Consequences for proximity of connected components

For label \(k\), apply (TR1) in the direction of \(e_k-v\), where \(e_k\) is the \(k\)-th label vector. On the resulting path \(\Gamma_k\),
\[
 M(q)=v+\lambda(q)(e_k-v),\qquad
 M_k(q)\ \ge\ v_k+\frac c2\min\{|q|^2,1\}
                                           \quad(q\in\Gamma_k). \tag{TR2}
\]
Indeed \(\|e_k-v\|_1=2(1-v_k)\). Let \(D=\sqrt{2\log(1/v_k)}\). In dimension two the Gaussian probability of \(\{|x|\ge D\}\) is exactly \(v_k\). As the Gaussian density is at most \(1/(2\pi)\), equation (TR2) implies
\[
        |O_k\cap B_D(q)|\ \ge\ \pi c\min\{|q|^2,1\}.            \tag{TR3}
\]
Thus \(\Gamma_k\setminus\{0\}\) lies in one connected component of the open \(D\)-neighborhood of \(O_k\), and that component is unbounded.

For the chain consequence, suppose every component \(C\) of \(O_k\) is bounded. Its open \(D\)-neighborhood is connected. Two such neighborhoods intersect only when the components have Euclidean distance less than \(2D\). Conversely distance less than \(2D\) gives an intersection. The neighborhoods cover the open \(D\)-neighborhood of \(O_k\), so the connected components of the union correspond to connected components of this overlap graph. Local analytic stratification of the strict winners gives only finitely many components meeting any fixed compact disk. Since each individual component \(C\) is bounded, its adjacent components must meet a fixed disk about \(C\). The overlap graph therefore has finite degree. The unbounded component containing the proper mass path requires infinitely many vertices, since each single neighborhood is bounded. A simple infinite path in its overlap graph gives the escaping chain of distinct components. The chain leaves every fixed disk by the same local finiteness of the strict-winner components.

These statements constrain the spacing of any bounded components that collectively support an unbounded maximizing label. They allow a chain of close distinct components and do not by themselves establish an unbounded component of the strict winner.
