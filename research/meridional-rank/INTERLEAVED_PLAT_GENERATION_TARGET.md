# Meridional rank four for the interleaved plat and its twist variants

The explicit 8-plat below has bridge number and meridional rank four. Its two components are an unknot and a trefoil, whose separate knot bridge numbers sum to three. A representation over the field of seven elements excludes every three-meridian generating tuple. The same representation settles an infinite family of twist variants.

## The plat and its components

Number braid positions from left to right. Attach top and bottom caps to `(1,2)`, `(3,4)`, `(5,6)`, and `(7,8)`. Read the following 33 rows from top to bottom. Odd-numbered rows have boxes with braid generators `σ_2, σ_4, σ_6`. Even-numbered rows have boxes with generators `σ_1, σ_3, σ_5, σ_7`. Every box has exponent 4 except those in this table.

| Row | Changed exponents |
| --- | --- |
| 1 and 33 | `σ_2^3`, `σ_6^3` |
| 2, 4, 6, and 8 | `σ_3^3` |
| 7 | `σ_4^(-3)` |
| 10 and 12 | `σ_5^3` |
| 11 | `σ_4^3` |

Label the four top caps `A,B,A,B`, in order. The first row changes the lane sequence from `AABBAABB` to `ABABABAB`. Rows 2 and 4 temporarily interchange lanes 3 and 4. Rows 6 and 8 repeat that interchange. Rows 10 and 12 temporarily interchange lanes 5 and 6. The last row restores `AABBAABB`. Between these episodes, all crossings involve one strand of each label. The intermediate rows 3, 7 and 11 are the only rows with same-label crossings. Deleting the other component and renumbering the four surviving lanes gives the subbraids

```text
A: σ_2^4 σ_2^(-3) σ_3^4 = σ_2 σ_3^4
B: σ_1^4 σ_1^4 σ_2^3    = σ_1^8 σ_2^3.
```

The end twists `σ_3^4` for `A` and `σ_1^8` for `B` lie next to the respective closing caps and can be undone by rotating those caps. The 4-plats of `σ_2` and `σ_2^3` are the unknot and a trefoil, up to the choice of mirror convention. Each is connected. The [exact strand checker](verify_interleaved_plat.py) verifies these braid restrictions and the connected components of the full plat by tracking the strands and cap pairings. A separate internal Spherogram 2.4.1 run using the braid word and consecutive-cap closure also produced two components, which simplified to the empty unknot diagram and a three-crossing trefoil diagram.

## Independent bridge number

The exhibited bridge sphere has four bridges. The two component bridge numbers give a lower bound of three, because a generic height function must have at least one maximum on the unknot and at least two on the trefoil. All 33 rows have twists of absolute value at least three, and the length exceeds `4·4·(4−2)=32`. The high-distance minimality theorem therefore gives bridge number four. This uses the link version, via [Moriah and Purcell, *Diagram uniqueness for highly twisted plats*, Corollary 2.8](https://users.monash.edu/~jpurcell/papers/DiagramUnique082017.pdf), combining the distance formula and the bridge comparison theorem for links. [Johnson and Moriah, Theorem 1.2](https://msp.org/agt/2016/16-6/agt-v16-n6-p08-p.pdf), [Johnson and Tomova, Theorem 4.4](https://msp.org/agt/2011/11-4/agt-v11-n4-p05-p.pdf).

The literal diagram has even-column gcds `1,1,1`, so the sufficient nonunit-gcd criterion does not apply to this presentation. That observation gives no conclusion about arbitrary meridional tuples or other diagrams. [Blair, Kjuchukova and Pfaff, Proposition 1.4 and Section 2.2](https://doi.org/10.1017/S030500412610214X).

## Constructive generation test

The four top cap meridians `x_1,x_2,x_3,x_4` generate the presented link group. For a three-element tuple, use one meridian on `A` and two on `B` to be compatible with the induced tuple after deletion of `A`. Deletion sends the `A` meridian to the identity, and the trefoil group is noncyclic, as witnessed by its quotient onto `S_3` from two meridians sent to adjacent transpositions.

In the disk-meridian presentation start with the ordered labels `x_1,x_1^(-1),...,x_4,x_4^(-1)`. Each cap connects one upward orientation around its puncture to the other, so the two consistently oriented disk meridians are inverse elements. At a positive crossing, incoming labels `(a,b)` become `(a b a^(-1), a)`, and at a negative crossing they become `(b,b^(-1) a b)`. The script introduces one new generator at each underpass and the corresponding relation. At each bottom cap the product of adjacent labels is set to the identity. This retains the actual meridians for all generators and gives a presentation with 452 generators and 452 relators. A constructive certificate may express all four `x_i` in the proposed three meridians. Each equality can be checked by a product of conjugates of the retained relators and free reduction.

Both admissible top-cap triples reached a 20,000-coset limit in GAP 4.15.1. That calculation alone left generation undecided. The following argument excludes all triples.

## The reflection obstruction

**Theorem P1.** The interleaved plat has meridional rank and bridge number four. No generating triple of meridians exists, even with arbitrary conjugations and choices of signs.

Work over \(\mathbb F_7\) on column vectors with basis \(e_1,\ldots,e_4\). Let \(B_i\) be row \(i\) of
\[
 B=\begin{pmatrix}
 2&0&3&1\\
 0&2&0&1\\
 3&0&2&1\\
 1&1&1&2
 \end{pmatrix},\qquad S_i=I-e_i B_i.
\]
Use \(S_i\) for the \(i\)-th top cap. Since \(B_i e_i=2\), these matrices are involutions and \(\operatorname{im}(S_i-I)=\langle e_i\rangle\).

The [checker](verify_interleaved_plat.py) evaluates every signed relator of the presentation above. Starting with \(S_1,S_1,\ldots,S_4,S_4\), update each adjacent pair \(X,Y\) by
\[
 H(X,Y)=(XYX,X),\qquad H^{-1}(X,Y)=(Y,YXY)
\]
for a positive or negative crossing respectively. Every new matrix is an involution by conjugacy. The 448 updates give bottom pairs with both entries equal, in order, to
\[
 S_1,\quad S_2,\quad S_4,\quad S_3 S_4 S_3.
\]
In particular all four cap products are identities, giving a representation of the whole link group.

For any matrices \(X,Y\), the identity \(XY-I=(X-I)Y+(Y-I)\) puts the displacement image of a product in the sum of those of the factors. Inversion preserves that image. Every meridian of either component is conjugate to a top cap meridian or its inverse, so its displacement image is a line. If \(s\) meridians generate, their \(s\) lines must therefore span the four independent top cap lines. This forces \(s\ge4\). The four top meridians generate, and the displayed bridge sphere gives the matching upper bound. This proof also yields the bridge lower bound independently of the distance theorem, since bridge arcs give meridional generators.

[Baader, Blair and Kjuchukova, Proposition 1](https://arxiv.org/pdf/1907.02982) uses a surjection onto a Coxeter group with meridians going to reflections. Here the dimension argument is direct and requires no identification of the finite matrix group as a Coxeter group.

## Changes of twist exponents

**Corollary P2.** At each of the 115 boxes take the least positive period \(p\) of the **ordered input pair** under \(H\) in the original diagram. Independently change that box's signed exponent \(z\) to \(z+np\) for any integer \(n\). All resulting plats have meridional rank and bridge number four.

Indeed, the map \(H\) is invertible on pairs of involutions. The modified box gives the same output whenever the input agrees. Induction over the boxes preserves the entire boundary labeling at each step. The four top lines and the bottom cap equations still give the same obstruction. The new links need not have the same number of components, and the argument allows small or zero exponents.

The period counts are

| Least period | 1 | 2 | 3 | 4 | 7 |
|---|---:|---:|---:|---:|---:|
| Boxes | 15 | 30 | 59 | 5 | 6 |

The checker computes each first return, in row order and then from left to right. It verifies the original presentation, also checks a simultaneous positive and negative variation, and rejects this assignment when just the first row's last exponent changes from 3 to 4. Failure of this assignment says nothing about other representations of that changed plat.

Already the first box, on lanes 2 and 3, has period two because \(S_1,S_2\) commute and are distinct. Replacing just its exponent 3 by \(3+2n\) preserves the strand permutation and changes only crossings between the two components. Deleting either component recovers the same subplat as before. With orientations transported through the unchanged endpoints, the linking number changes by \(\pm n\) with fixed sign. Its absolute value is unbounded, giving infinitely many distinct links of an unknot and a trefoil in this family.

The proposed triple together with the independent bridge benchmark would imply a strict link separation. P1 refutes that premise. P2 also excludes the entire indicated family from this search. The [general separation problem](LINK_COMPONENT_COVER_BOUNDS.md) remains open here.

```sh
python3 research/meridional-rank/verify_interleaved_plat.py
python3 research/meridional-rank/verify_interleaved_plat.py --periods
```

## Why the annular-twist component bound does not give the target

An annular twist of the fixed six-strand, thirteen-row Purcell–Zupan parent, with both annular boundary components retained, illustrates an allocation problem. The six cap meridians of its parallel components and one meridian of the unknot generate the parent group. The two parallel components each have bridge number three. At 37 annular twists, the catching disk has Euler characteristic `−1` and gives `b(K_37) ≥ ceil(37/72+1/2)=2` for the twisted component. Hyperbolicity of the fixed exterior rules out the essential-annulus alternative, and the nontrivial boundary knots rule out putting the annulus on a sphere. The resulting link has at least eight bridges by adding its component bounds. Its original allocation of one generator on the twisted knot cannot yield seven generating meridians. Filling the other components along the changed meridians would give a cyclic group for the nontrivial twisted knot. [Purcell and Zupan, Lemmas 3.2 and 3.4 and Corollary 4.3](https://arxiv.org/pdf/1512.03869v2), [Baker, Gordon and Luecke, Definition 1.2 and Theorem 1.3](https://msp.org/agt/2016/16-1/agt-v16-n1-p01-p.pdf).

More generally, if a link has a generating tuple of total length smaller than the sum of its component knot bridge numbers, one component gets fewer meridians than its own bridge number. Filling all other components sends the tuple onto that component's knot group. Any separation certified solely by this sum would already exhibit a single-component counterexample. The interleaved plat has a whole-link bridge bound beyond that sum, but P1 rules out a smaller meridional generating set.
