# An upper bound of 149 for binary codes of length 23 and distance ten

**Theorem (Length 23).** A binary code of length 23 and minimum Hamming distance
at least ten has at most 149 words. Equivalently, \(A(22,9)=A(23,10)\le149\).

No linearity, prescribed encoding or symmetry is required. Puncturing
one coordinate gives the first direction of the equality, and adjoining
a parity bit gives the converse. It suffices to take any 150 words,
puncture and extend them this way, and rule out the resulting even code.

[Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html) lists
96 to 150 at these parameters. The argument below proves an upper
bound without using either entry. Its starting point is the column
parity method of [Best, Brouwer, MacWilliams, Odlyzko and Sloane,
Theorem 8 and its proof](https://neilsloane.com/doc/Me54.pdf#page=7).
Their statement assumes extremal size congruent to two modulo four.
We derive the character restrictions directly at the fixed size 150.
We also use the cell counts behind [Tseng and Yu, arXiv:2612.18146v2,
Lemma 6 and Theorems 7 and 13](https://arxiv.org/pdf/2612.18146).
All needed arguments are given here.

The cubic polynomial leaves very few pairs outside three distances.
At a word incident to none of these pairs, a quadratic polynomial
counts the distance-16 neighbors. Weighting this same count by each
coordinate sign gives 23 congruences at that word. The triple sums
enter these congruences with their signs. The proof uses the small
total squared character sums twice, first to simplify the signs by
column switches, then to show that too many congruences would have
to agree.

## Integer projections and the cubic

Write a row as \(x\in\{1,-1\}^{23}\), with \(-1\) for a one bit.
Put \(S_I=\sum_x\prod_{i\in I}x_i\), omitting braces and commas in
subscripts. A column is called even or odd according to its number
of one bits. Switching a column negates that sign in every row.
It preserves column parity, distances and the property that all rows
have the same parity. The common parity may change.

For a set \(J\) of \(s\) positions write \(n_v\) for the number of
rows taking the sign pattern \(v\) there. Expanding indicators gives
\[
  2^s n_v=\sum_{I\subseteq J}S_I\prod_{i\in I}v_i,\qquad
  \sum_{\varnothing\ne I\subseteq J} S_I^2
       =2^s\sum_v n_v^2-150^2\ \ge r(2^s-r),
  \quad r=150\bmod 2^s .
\]
The second identity follows by orthogonality on the sign cube. The
minimum is attained for cell sizes differing by at most one, since
moving a unit from a larger to a smaller cell decreases the sum of
squares when the gap exceeds one. In particular three positions
require squared sum at least 12. We retain the individual integer
cells, especially the all-plus cell, giving
\[
 S_{ijk}\equiv-150-S_i-S_j-S_k-S_{ij}-S_{ik}-S_{jk}\pmod8.       \tag{1}
\]
In the other direction every cell has capacity \(A(23-s,10)\) by
deleting the fixed positions. This gives the capacity inequality
by filling as many cells as possible to that limit to maximize the
sum of squares. We will apply the individual capacities at \(s=5\).

For \(X=x\cdot v=23-2d(x,v)\) set
\(K_j(X)=\sum_{|I|=j}\prod_{i\in I}x_i v_i\).
Thus \(K_1=X,\ 2K_2=X^2-23,\ 6K_3=X^3-67X\). We have
\[
 P(X)=(X-3)(X+5)(X+9)=118+70K_1+22K_2+6K_3.
\]
At distances \(0,10,12,14,16,18,20,22\) its values are respectively
\(17920,0,-128,0,0,-512,-1920,-4608\).
Join two distinct rows by an exceptional edge if their distance is
outside \(\{10,14,16\}\). Write \(e\) for the number of these edges.
At least \(150-2e\) rows are **regular**, meaning isolated in this graph.
Summing the cubic over ordered pairs gives
\[
  70\sum_i S_i^2+22\sum_{i<j} S_{ij}^2+6\sum_{i<j<k} S_{ijk}^2
  +256e\ \le\ 150(17920-118\cdot150)=33000.                    \tag{2}
\]

Let \(m\) be the number of even columns and \(n=23-m\).
The sum of the binary row weights is even, so \(n\) is even.
Modulo four, \(S_I\) is 150 minus twice the number of odd columns
in \(I\), by counting minus signs modulo two. Hence \(S_I^2\)
is at least 4 for an even number of odd columns, and at least 0
otherwise. After subtracting these minima the budget in (2) is
\[
 R=33000-4\left[70m+22\left(\binom m2+\binom n2\right)
                    +6\left(\binom m3+m\binom n2\right)\right].
\]

| \(m\) | 1 | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 17 | 19 | 21 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(R\) | 6848 | 1472 | −1344 | −2368 | −2368 | −2112 | −2368 | −3904 | −7488 | −13888 | −23872 | −38208 |

Thus \(e\le26\) for \(m=1\) and \(e\le5\) for \(m=3\).
All costs below are excesses over the subtracted minima.
For instance changing a sum from \(\pm2\) to another integer in the
same class modulo eight, a displacement \(8v\), increases its square
by at least \(32v^2\). The corresponding costs are at least
\(2240v^2,704v^2,192v^2\) at levels one, two and three.

## Switching the odd columns

On the \(n\) odd columns write \(S_i=4d_i\) and draw a graph with
edge indicators \(b_{ij}\) defined by \(S_{ij}\equiv-2+4b_{ij}\pmod8\).
By (1), an odd-column triple has \(S_{ijk}\equiv4\pmod8\) just when
\[
        d_i+d_j+d_k+b_{ij}+b_{ik}+b_{jk}\equiv1\pmod2 .
\]
Call such a triple marked and write \(h\) for their number.
Each costs at least 96. In any four-set the parity of the number of
marked triples equals the sum of its four \(d_i\) modulo two.
If \(w\) of the \(d_i\) are odd, then
\[
 1120w+96h\le R,\qquad (n-3)h\ge w\binom{n-w}{3}.
\]
Indeed each four-set with exactly one such index contains a marked
triple. For \(n=22\), \(1\le w\le6\) would give at least 1330
such four-sets and \(h\ge70\). For \(n=20\), only \(w=1\)
needs testing and \(h\ge57\). Both violate the budget.
So \(S_i=8l_i\) for all odd columns.

Switching an odd column toggles its incident edges. Choose a vertex
on at most \(\lfloor3h/n\rfloor\) marked triples and switch its
neighbors, making it isolated. The remaining edges correspond exactly
to marked triples through that vertex. Write \(b\) for the resulting
number of edges. Counting edge incidences with triples and allowing
a loss of two per pair of adjacent edges gives
\[
 b\le\lfloor3h/n\rfloor,\qquad
 h\ge b(n-2)-2\binom b2=b(n-1-b).
\]
Thus for \(n=20\), \(h\le15,\ b\le2\) force \(b=0\).
For \(n=22\), \(h\le71,\ b\le9\) give \(b\le4\).
Independently switch the even columns so \(S_a\equiv2\pmod8\)
for each such column \(a\).

## The local equations

For a regular row \(x\), let \(c\) be its number of neighbors at
distance 16, \(f\) the number at distance 14, and
\(z_k=\sum_{v:d(x,v)=16}x_kv_k\). Write \(L=\sum_i S_i x_i\).
The first moment and the quadratic
\[
        (X-3)(X+5)/2=4+K_1+K_2
\]
give
\[
 L=470-8f-12c,\qquad
 24c=320+L+\sum_{i<j}S_{ij}x_i x_j.                            \tag{3}
\]
Indeed the quadratic takes values \(280,0,0,24\) at distances
\(0,10,14,16\). Weighting it by \(x_k v_k\) before summing gives
\[
 24 z_k=-130+L+3S_k x_k+
 x_k\left(\sum_{i\ne k}S_{ik}x_i+
             \sum_{\substack{i<j\\i,j\ne k}}S_{ijk}x_i x_j\right),
 \qquad z_k\equiv c\pmod2 .                                   \tag{4}
\]
Here the \(k\)-term of \(K_1\) contributes 150 and the terms of
\(K_2\) containing \(k\) give \(L-S_k x_k\). This explains both
the constant and the coefficient three.

## Three even columns

Now \(R=1472\), so all odd-column singles vanish and all three
even-column singles equal 2. Denote the odd signs by \(y_i\) and
the sum of the three even signs by \(A\). Write \(S_{ai}=4q_{ai}\)
for a mixed pair. Among odd columns
\(S_{ij}=-2+8B_{ij}\) and \(S_{ijk}\equiv0\pmod8\).

Discard odd indices \(k\) touched by any of the following deviations.

| Deviation | Minimum cost | Maximum discarded per occurrence |
|---|---:|---:|
| \(q_{ak}\ne0\) | 352 | 1 |
| \(B_{ik}\ne0\) | 704 | 2 |
| Nonzero all-odd triple sum | 384 | 3 |
| Nonzero sum on two even and one odd column | 96 | 1 |
| \(S_{aij}\ne2(-1)^{q_{ai}+q_{aj}}\) | 192 | 2 |

The last row follows from (1). Discarding an index costs at least
96 on average, so at least five remain. For any remaining \(k\),
substitution into (4) at a regular row with \(A=1\) gives
\[
  24z_k=-128+y_k H,\qquad
  H=\sum_i\left(-2+2\sum_{a\ {\rm even}} x_a(-1)^{q_{ai}}\right)y_i ,
\]
where \(i\) ranges over odd columns. The coefficient at \(k\) vanishes,
so \(H\) is common to all remaining indices. Both signs cannot give
multiples of 24, since 24 does not divide 256. These five columns
therefore agree at every such row.

There are three patterns with \(A=1\). Each occurs at least 14 times
by the cell formula, since \(|S_{ab}|\le6\) and \(|S_{abc}|\le15\)
on even columns by (2) after subtracting minima, and
\((150-6-3\cdot6-15)/8>13\). This leaves at least \(42-10=32\)
regular rows. Each constant pattern of the five agreeing columns
has capacity at most 10. Indeed \(N>0\) rows in one cell puncture
to length 18, where \(10\binom N2\le18N^2/4\) by counting differing
pairs per position. Two such cells cannot contain 32 rows.

## One even column

Index this column by 0. Denote its sign by \(a\), the 22 others
by \(y_i\), and put \(t=\sum_i y_i\). From now on indices \(i,j,k\)
range over these 22 positions. Use the integers
\[
  S_0=2+8p,\quad S_i=8l_i,\quad S_{0i}=4q_i,\quad
  S_{ij}=-2+4b_{ij}+8B_{ij}.
\]
In particular \(p\in\{-1,0,1\}\) and \(\sum l_i^2\le1\).
Each nonzero \(l_i\) costs 4480 and the mixed pairs cost
\(352\sum q_i^2\). Equation (1) gives
\[
           S_{0ij}=2(-1)^{b_{ij}+q_i+q_j}+8G_{ij}.              \tag{5}
\]
For arrays write \(\|B\|_1=\sum_{i<j}|B_{ij}|\), and likewise
for other arrays with each unordered index set counted once.
Pair arrays are extended symmetrically off the diagonal.

### Row parity fixes the mixed pairs modulo eight

Let \(\rho\) denote the common binary row parity after switching.
Take the binary inner product of odd column \(i\) with the sum of
all 23 binary columns. This is \(\rho\) modulo two. The diagonal
inner product is odd. The intersection with another odd column \(j\)
has parity \(1+b_{ij}\), by the cell count
\((150-S_i-S_j+S_{ij})/4\). The intersection with column 0 has
parity \(1+q_i\). Thus
\[
                   q_i\equiv 1+\rho+\deg_b(i)\pmod2.           \tag{6}
\]
If \(\rho=0\), at least \(22-2b\) of the \(q_i\) are odd.
But \(352(22-2b)+96b(21-b)>6848\) for \(0\le b\le4\).
Consequently \(\rho=1\), and the odd \(q_i\) are exactly the
odd-degree vertices. In particular their number is even.

We have \(t\equiv0\pmod4\) on the plus slice \(a=1\) and
\(t\equiv2\pmod4\) on the minus slice \(a=-1\), by row parity.
On regular rows (3) makes \(c\) odd on the plus slice and even
on the minus slice. With \(D=pa+\sum_i l_i y_i\), (3) becomes
\[
 24c=342+2a-t^2+8D+
       4\left(a\sum_i q_i y_i+\sum_{i<j}(b_{ij}+2B_{ij})y_i y_j\right).
                                                                    \tag{7}
\]
Here \(-2\sum_{i<j}y_i y_j=22-t^2\).
Reducing (7) modulo eight gives \(b\) even. If \(b=4\), then
\(h\ge68\) leaves only 320, so all degrees are even. A simple
four-edge graph with all degrees even is a four-cycle. It has
\(4\cdot20-2\cdot4=72\) marked triples, too many. Only \(b=0,2\)
remain.

### No edges after switching

Write \(q_i=2Q_i,\ S_{ijk}=8U_{ijk}\). The budget implies
\[
 70\big((2+8p)^2-4\big)+4480\sum l_i^2+
 1408\|Q\|_1+704\|B\|_1+192\|G\|_1+384\|U\|_1+256e\le6848.       \tag{8}
\]
At every regular plus row,
\[
            F=D+\sum_i Q_i y_i+\sum_{i<j} B_{ij}y_i y_j
\]
is even and nonzero. Indeed \(24c=344-t^2+8F\) forces evenness
modulo 16. If \(F=0\), then \(t^2\equiv32\pmod{48}\), whereas
a multiple of four has square 0 or 16 modulo 48.
There is always a regular plus row since the plus slice has at
least 72 rows and at most 52 rows are irregular.

For each odd column put
\[
 T_k=y_k\left(a Q_k+\sum_{i\ne k}(B_{ik}+aG_{ik})y_i+
                 \sum_{\substack{i<j\\i,j\ne k}} U_{ijk}y_i y_j\right)
\]
and let \(m_k\) be the sum of the absolute values of its coefficients,
counting \(B\) and \(G\) separately. In particular \(|T_k|\le m_k\).
Expanding (4) and using (5) gives
\[
 6z_k=-32-\frac{1-a}{2}y_k t+2(D+3l_k y_k+T_k).               \tag{9}
\]
In fact the constant pair and triple terms in the parentheses of
(4) contribute \(2(a-1)(t-y_k)\) before multiplication by \(y_k\).
Thus at a regular plus row
\[
               T_k\equiv 1-D-3l_k y_k\pmod6 .                \tag{10}
\]
The cost of the four arrays \(Q,B,G,U\) in (8) equals
\[
        96\sum_k m_k+1312\|Q\|_1+512\|B\|_1+96\|U\|_1.        \tag{11}
\]

First eliminate nonzero singles beyond \(S_0=2\).

* If \(p=1\), the cost 6720 leaves only 128, giving \(F=1\).
* If some \(l_i=\pm1\), take a regular plus row with \(l_i y_i=-1\).
  Such rows exist. Here \(p=0\) or \(-1\), \(|S_{0i}|\le8\)
  by the remaining budget, so this cell contains at least
  \((150-6-8-8)/4=32\) rows and \(2e\le18\).
  Now \(D=p-1\), so (10) gives \(m_k\ge2\) at all 21 other
  indices. This costs at least \(4480+42\cdot96>6848\).
* If \(p=-1\) and all \(l_i=0\), (10) gives \(m_k\ge2\) everywhere.
  Evenness of \(F\) requires a nonzero \(Q\) or \(B\).
  The cost is at least \(2240+44\cdot96+512>6848\).

Hence \(p=0\) and \(l_i=0\) for all \(i\). Now \(T_k\equiv1\pmod6\)
on regular plus rows, so each \(m_k\) is odd. Also
\(\|Q\|_1+\|B\|_1\ge2\) since \(F\) is even and nonzero. Thus
\[
       96\sum_k m_k+1024+256e\le6848 .
\]
This gives \(e\le14\), and at least two indices have \(m_k=1\).
Otherwise \(\sum m_k\ge1+21\cdot3=64\), too costly.

For any index with \(m_k=1\), \(T_k=1\) on every regular plus row.
There are at least \(76-28=48\) of these. Its sole term cannot
come from \(Q,B,G\). On the plus slice such a term is a signed
single or pair and its sum has absolute value at most 4, by
\[
 \sum_{a=1}y_k=4Q_k,\qquad
 \sum_{a=1}y_i y_k=4(B_{ik}+G_{ik}).
\]
It could equal 1 on at most 40 rows there. The term must therefore
be \(T_k=U_{ijk}y_i y_j y_k\) with \(|U_{ijk}|=1\). Its sum over
all 150 rows is 8, so it equals 1 on exactly 79 rows.

Choose two such indices \(k,k'\). On the minus slice
\(\sum_{a=-1}y_k y_{k'}=(-2-2)/2=-2\), since neither index is
incident to a nonzero \(B\) or \(G\). Hence they disagree on 38
of the 74 rows there. On a regular minus row (9) gives
\[
                   T_k\equiv -2+y_k t/2\pmod6 .
\]
On disagreement the two \(T\)'s sum to \(2\bmod6\), forcing
both to be 1. Counting regular plus rows and regular minus
disagreements together, \(T_k=1\) on at least
\(76+38-2e\ge86\) rows. This contradicts 79.

### Two edges after switching

The two edges are adjacent or disjoint. They mark respectively
38 or 40 triples. Let \(J\) be their vertex set and \(O\) the
odd-degree vertices. The initial costs are as follows.

| Edges | Vertices | Odd degrees | Initial cost | Left |
|---|---:|---:|---:|---:|
| Adjacent | 3 | 2 | 4352 | 2496 |
| Disjoint | 4 | 4 | 5248 | 1600 |

Consequently \(l_i=0,\ p=0\) or \(-1\), and \(|q_i|=1\)
on \(O\), since magnitude three would cost 2816 extra. Write
\(q_i=2Q_i\) off \(O\), and take \(Q_i=0\) on \(O\). Let
\(s=\|B\|_1+\|Q\|_1\). This costs at least \(704s\) extra.

In the adjacent case, if \(p=0\) we must have \(s\ge1\).
Otherwise label the edges \(ij,ik\). On a regular plus row (7)
reduces to
\[
 24c=344-t^2+4\big((q_j+y_i)y_j+(q_k+y_i)y_k\big).
\]
The bracket must be a nonzero multiple of four by the same
residues modulo 16 and 48 as before. Both terms must be nonzero,
forcing \(y_i=q_j=q_k\). This fixes \(y_i\) on at least
\(76-2\lfloor2496/256\rfloor=58\) plus rows, whereas
\(S_i=S_{0i}=0\) gives only 38 in either cell.

Put \(g=\|G\|_1\). Let \(u\) count the all-odd triples whose
absolute sum exceeds the minimum in its class modulo eight
(4 for marked triples, 0 otherwise). Each costs at least 384
extra. With \(R_*\) the last column of the table, we have
\[
       704s+2240|p|+192g+384u+256e\le R_* .                   \tag{12}
\]
In particular \(192g+384u+256e\le1792\).

We will need the 22 odd columns to be linearly independent over
the reals on the full plus slice. Its Gram matrix has diagonal
\(N=76+4p\) and off-diagonal entries
\[
 \frac{S_{ij}+S_{0ij}}2
    =\frac{-2+4b_{ij}+2(-1)^{b_{ij}+q_i+q_j}}2
      +4(B_{ij}+G_{ij}).
\]
The first term vanishes except across the cut \(O,O^c\), where
its magnitude is two. Its Frobenius norm is at most
\(2\sqrt{2\cdot4\cdot18}=24\). The second matrix has Frobenius
norm at most \(4\sqrt2(\sqrt{2496/704}+\sqrt{1792/192})<30\),
using the squared costs of the displacements. Their sum has
operator norm less than \(54<N\). Thus the Gram matrix is positive
definite.

Select a set \(K\) of indices as follows.

1. Omit \(J\), the indices of nonzero \(Q\), the endpoints of
   nonzero \(B\), and the vertices of the \(u\) triples.
2. In the multigraph with edge multiplicities \(|G_{ij}|\), omit
   all vertices of degree at least two and one endpoint of each
   isolated edge. This costs at most \(g\) vertices. In each
   component with more than one edge, the degree sum bounds the
   number of vertices of degree at least two by the edge count.

Then \(K\) has no internal \(G\)-edge and each member has total
\(G\)-degree at most one. Moreover
\[
 \begin{aligned}
 |K|-2e&\ge22-|J|-2s-g-3u-2e\\
       &\ge22-|J|-R_*/128+(704/128-2)s+(2240/128)|p|>2.
 \end{aligned} \tag{13}
\]
For adjacent edges use \(s\ge1\) or \(p=-1\), giving at least
3 on the right. For disjoint edges the lower bound is \(5.5\).

On regular plus rows equation (4) for \(k\in K\) becomes
\[
 6z_k=-32+2p+y_k H_k,\qquad
 H_k=-\sum_{i\in O} y_i +2\sum_{i\ne k}G_{ik}y_i
       +\sum_{ij\ {\rm edge}}\epsilon_{ijk}y_i y_j ,           \tag{14}
\]
where \(\epsilon_{ijk}=S_{ijk}/4\in\{1,-1\}\) for the two edges.
Indeed \(S_{ik}+S_{0ik}=-4\,{\bf1}_{i\in O}+8G_{ik}\), and
the only marked triples through \(k\) come from those edges.
Since \(z_k\) is odd,
\(y_k H_k\equiv2-2p\pmod{12}\).
For \(p=0\), \(|H_k|\le4+2+2=8\), giving equality with 2.
For \(p=-1\) the edges must be adjacent and \(|H_k|\le6\),
giving equality with 4.

It follows that the linear forms
\[
      (2-2p)y_k+\sum_{i\in O}y_i-2\sum_{i\ne k}G_{ik}y_i,
                       \qquad k\in K,
\]
when evaluated on regular plus rows, belong to the span of just
the two functions \(y_i y_j\) on the edges. Yet their coefficient
matrix restricted to \(K\) is \((2-2p)I\). By positive definiteness
they have rank \(|K|\) on the full plus slice, and deleting at
most \(2e\) rows leaves rank greater than two by (13).
This contradiction finishes the proof.

## What survives at 128 words

**Open question.** Can 128 words occur? At size 128 the right side
of (2) becomes \(128(17920-118\cdot128)=360448\). In fact the
following formal distance distribution passes all the averaged
integer projection and capacity inequalities of Tseng and Yu
(Corollary 10 and Theorem 13), as well as the Delsarte inequalities
and the antipodal inequality in their Lemma 5.

| Distance \(d\) | 0 | 10 | 12 | 14 | 16 | Other |
|---|---:|---:|---:|---:|---:|---:|
| Count \(A_d\) per row | 1 | 74 | 22 | 14 | 17 | 0 |

For \(j=0,\ldots,11\) the sums \(\sum_d A_d K_j(23-2d)\) are
\[
 128,0,0,0,8704,45056,100352,216192,493312,854016,1146880,1329664 .
\]
These follow by taking coefficients of
\(\sum_d A_d(1+z)^{23-d}(1-z)^d\), symmetric in degrees \(j,23-j\).
No distance exceeds 16. For a projection onto \(s\) independent
binary linear forms, if \(s\le7\) then \(2^s\mid128\).
The averaged projection bound follows from the nonnegative sums
just displayed. Indeed the indicator of equal projections is the
average of the characters in the span of the forms. Permuting
coordinates averages each weight-\(j\) character to
\(K_j/\binom{23}j\), and the trivial character already gives
the required \(128/2^s\) ordered matches per row. If \(s>7\),
one match per row is the integer minimum, supplied by the diagonal.

For coordinate projections define
\[
  P_s=\sum_d A_d\binom{23-d}s/\binom{23}s .
\]
For \(s=1,2,3\) this equals \(128/2^s\), the minimum. For
\(s=4,5,6\) the values are respectively
\(71384/8855,\ 141172/33649,\ 239390/100947\).
Cell capacities at these lengths are at least \(20,10,5\).
For length 19 use zero and the 19 translates of the complement
of the nine nonzero squares modulo 19. Differences of distinct
squares cover each nonzero residue four times by direct count,
so these words have mutual distance ten. Shorten on a majority
bit once and twice. For \(7\le s\le11\), \(P_s\le P_7=379922/245157<2\)
and two opposite words still fit in a cell. In every case \(P_s\)
is at most the capacity bound \((qU^2+(128-qU)^2)/128\), where
\(U\ge A(23-s,10)\) is integral, \(128\le 2^sU\), and
\(q=\lfloor128/U\rfloor\). The bound is nondecreasing in \(U\)
by its cell maximization interpretation.

Even the first per-coordinate counts are consistent at one row.
The three vanishing sums would force every character sum through
level three to vanish, since their totals over ordered pairs are
sums of squares. Translate the row to zero. For one coordinate
let \(p_d\) count words of weight \(d\) with a one there.
Uniformity through three positions requires
\[
   \sum p_d=64,\qquad \sum(d-1)p_d=22\cdot32,\qquad
   \sum\binom{d-1}2p_d=\binom{22}2\,16 ,
\]
where the sums range over the four positive weights. These are met by
\((p_{10},p_{12},p_{14},p_{16})=(44-v,3v-24,44-3v,v)\).
Choosing \(v=12\) on 19 coordinates and \(v=11\) on four gives
the required totals \(d A_d\) for each weight. These counts do
not impose compatibility across pairs of coordinates or different
centers. They provide no construction. The [kernel restrictions](FIVE_FACTOR_CODES.md#the-next-length)
and [polar restrictions](POLAR_SCREEN.md) concern special families.

### Compatibility of the centres

**Proposition (Common neighbours).** Suppose the formal distribution
above is realized, even just as an average. For a word \(x\) let
\(D_x\) consist of all words at distance divisible by four from \(x\),
including \(x\). Every \(D_x\) has size 40. For \(d(x,y)=12\) or
16, the size of \(D_x\cap D_y\) is a multiple of four at least eight.
There is no affine plane with three direction weights \(12,16,16\).

Use binary addition for words, writing \(X_{xz}=23-2d(x,z)\) for
their sign inner product. The three vanishing character levels give
a strength-three orthogonal array. In particular every polynomial
of degree at most three in the signs has the same average as on the
full cube. At each centre the zeroth through third moments of
\(X_{xz}\), after subtracting the diagonal, uniquely determine the
four off-diagonal counts by Vandermonde inversion. Thus every centre
has the displayed distribution. Each character sum, of any degree,
is divisible by 16. Expand its sign product as a product of one
minus twice a bit. Terms of degrees up to three sum to signed
multiples of 128 and all higher coefficients are divisible by 16.

Here are simultaneous restrictions on a centre and its coordinate
pairs. Use agreement sets with \(x\), of sizes \(13,11,9,7\).
If \(r_i\) counts the seven-sets containing \(i\), the four incidence
counts there are
\[
             (47-r_i,\ 3r_i-5,\ 21-3r_i,\ r_i),
      \qquad 3\le r_i\le7,\qquad \sum r_i=119 .
\]
This follows from the one-coordinate equations above with
\(v=17-r_i\), requiring all counts to lie within their shell sizes.
If a coordinate pair occurs in \(a\) seven-sets and \(b\) nine-sets,
its four off-diagonal counts are
\[
                 (18+2a+b,\ 13-3a-2b,\ b,\ a).
\]
Indeed the pair agrees on 32 words including \(x\), and each of the
other 21 coordinates differs on 16 of them. These counts apply
simultaneously. For example summing \(a\) and \(b\) over pairs
through \(i\) gives \(6r_i\) and \(8(21-3r_i)\).

For another centre put \(e_x(z)=(3-X_{xz})/4=(d(x,z)-10)/2\),
including the diagonal value \(-5\). It is odd exactly on \(D_x\).
The symmetric difference of \(D_x,D_y\) has size divisible by eight,
since the difference modulo two of their indicators is affine in
the binary word \(z\). Indeed half the weight of an even vector
modulo two equals its second elementary symmetric function, with
polar form given by the dot product on even vectors. Apply this
to \(z+x,z+y\) and use the character divisibility above.
Hence the intersection size is divisible by four.

Moreover the binary sum of the common words is zero. In sign notation
write \(x_i,y_i,z_i\) for the corresponding signs. Orthogonality
through triples gives
\[
 \sum_z e_x(z)e_y(z)=8(9+X_{xy}),\qquad
 \sum_z e_x(z)e_y(z)z_i=-24(x_i+y_i).
\]
Subtract and halve. The sum of \(e_x e_y\) over the negative signs
in column \(i\) is even. This proves the assertion on every coordinate.

If \(d(x,y)=12,16\), both endpoints lie in the intersection. Size
four would give an affine plane by the zero sum. Translate and label
its points \(p_0=0,p_1,p_2,p_3=p_1+p_2\) with the original endpoints
first. All three nonzero weights \(u,v,w\) belong to \(\{12,16\}\).
The corresponding membership indicators sum to zero modulo two.
The polar term \(p_1\cdot p_2\) is zero since all three weights are
divisible by four. Thus \(D_{p_0}\triangle D_{p_1}\) equals
\(D_{p_2}\triangle D_{p_3}\). Both intersections have size four,
so no outside word has two distances divisible by four within either
indicated pair.

The following small cubic certificates exclude this situation.
For an outside word put \(t_i=e_{p_i}(z)\), with indices added by
binary XOR. Use the nine polynomials
\[
 1,\quad \sum t_i,\quad\sum t_i^2,\quad L_1,\quad L_2+L_3,\quad
 \sum t_i^3,\quad M_1,\quad M_2+M_3,\quad\sum_{i<j<k}t_it_jt_k ,
 \qquad
 L_j=\sum_{i<i\oplus j}t_it_{i\oplus j},\quad
 M_j=\sum_i t_i^2 t_{i\oplus j}.
\]
Each row gives coefficients in this order.

| \(u,v,w\) | Coefficients | Outside profiles | Required outside sum |
|---|---|---:|---:|
| 12,12,12 | 0,64,−66,4,−36,17,−1,3,10 | 76 | 384 |
| 12,12,16 | 0,−12,−12,12,−12,9,−3,−4,11 | 57 | 368 |
| 16,12,12 | 0,36,−36,12,−24,9,−3,3,8 | 59 | 160 |
| 12,16,16 | −24,8,−24,24,24,13,−17,−17,24 | 41 | 304 |

In the last row relabel the directions freely and omit even the
intersection restriction. Three sixteens are impossible since the
union of two generating supports would have size 24. Otherwise
swap the last two points if needed. To check the sign on outside
words divide the coordinates according to the bits of \(p_1,p_2\)
in order \(00,11,10,01\). The block sizes are
\[
 23-(u+v+w)/2,\quad (u+v-w)/2,\quad (u+w-v)/2,\quad(v+w-u)/2 .
\]
Range each block weight from zero through its size. Compute the four
distances by complementing the selected blocks, keep only allowed
distances and impose the indicated pair restriction in the first
three rows. The maximum polynomial value is zero in every row.
Yet the required sum is positive. For a monomial of degree zero,
one, two or three the sum over all words is respectively
\[
                   128,\quad96,\quad72+8Y,\quad54+6Y,
\]
where \(Y\) sums \(X_{p_i p_j}\) over pairs of factor occurrences,
including repetitions. This follows by expanding the sign products.
Subtracting the four plane evaluations gives the last column.
This proves the proposition.

### How often a difference can occur

**Proposition (Difference multiplicities).** Under the same formal
distribution, a fixed difference of weight \(10,12,14,16\) occurs
on at most \(32,42,16,42\) unordered pairs respectively. In
particular no nonzero translation period is possible.

Fix the difference of weight \(W\). For any pair \(x,y\) with that
difference let \(a,b\) count the positions where \(z\) differs from
\(x\) outside and inside its support. Define \(K_{ij}\) as the product
of the two ordinary Krawtchouk polynomials in those blocks, of degrees
\(i,j\), respectively. Equivalently sum the difference characters
over all choices of \(i\) outside and \(j\) inside positions. Take
\(P\) to be the indicated high-degree combination, \(L\) the
combination at indices \((0,2),(1,0),(1,2),(2,0),(3,0)\), and \(c\)
a function on the four distances in increasing order.

| \(W\) | \(P\) | \(L\) coefficients | \(c\) | \(s\) | \(N\) |
|---|---|---|---|---:|---:|
| 10 | \(174(8K_{0,10}+4K_{1,10}+K_{2,10})\) | −146,0,−58,86,0 | 852,−1992,−420,0 | 22272 | 1740 |
| 12 | \(45K_{0,10}\) | 0,−37,−22,−15,−22 | −136,−280,0,0 | 1920 | 270 |
| 14 | \(2(K_{0,14}+K_{1,14})\) | −2,0,0,0,2 | 5,−11,−11,5 | 64 | 2 |
| 16 | \(99(K_{0,14}+2K_{0,16}+2K_{3,16})\) | −107,0,−80,388,316 | 0,0,−576,−1120 | 15840 | 2178 |

For \(0\le a\le23-W,\ 0\le b\le W/2\) with both distances allowed,
the table satisfies
\[
  P(a,b)+L(a,b)+c(a+b)+c(a+W-b)\le0,\qquad
  s=\sum_d (A_d-{\bf1}_{d=W})c(d)-(P+L)(0,0)>0 ,
\]
where \(d\) ranges over the four positive distances. The checker
evaluates all such profiles. All inside degrees are even, so the
same inequality holds on replacing \(b\) by \(W-b\). Sum over the
126 other words, then restore both endpoints. Since \(L\) sums to
zero by the design property, \(\sum_z P(x,z)\le-2s\) at every
paired endpoint.

On the entire code define the positive semidefinite matrix
\(T=(P(x,z)/128)_{x,z}\) for the fixed coordinate split.
Its operator norm is at most \(N\). Indeed each character contributes
an orthogonal projector onto its sign column with its indicated
coefficient. Within a family of masks differing pairwise on at most
three positions the columns are orthogonal. Use the following
covers after removing the common factor in each row.

* At ten, suppress the fixed inside mask. Give weight \(1/2\) to
  each of the thirteen families consisting of an outside singleton
  \(i\) and all pairs through \(i\). Give weight \(7/2\) to the
  family of all singletons. Include the empty outside mask in
  the singleton family and in a fraction 9/13 of each star by
  splitting its coefficient. This gives it weight eight at total
  cost ten.
* At twelve the inside masks omit a pair. Give weight \(1/2\) to
  each star of omitted pairs, costing six.
* At fourteen there is just one family.
* At sixteen the same stars cost eight. Include the full inside
  mask in four stars to give it weight two. For outside triples
  with full inside mask, use all triples containing a prescribed
  pair, with weight \(2/3\) for each of the 21 pairs. This costs
  fourteen more.

Let \(p\) be the fraction of paired endpoints. The contraction
\(I-2T/N\) sends the all-ones vector to a vector with entries at
least \(1+2s/(64N)\) on them. Its squared norm is at most 128.
Thus \(p\le(1+2s/(64N))^{-2}\). Taking the floor of \(64p\)'s
upper bound gives the stated integers.

These restrictions leave geometric realizability open. A further
test is to assign the common sets simultaneously, with binary sum
zero and the coordinate-pair incidences above, while respecting the
multiplicities of the actual differences. Even excluding this profile
would not rule out other size-128 distributions.

## Scope and arithmetic checks

The proof is internal and written. The [integer checker](replay/check_binary_23_upper.py)
recomputes the budgets and residue tests, checks the local polynomial
expansions by character multiplication, and verifies the finite bounds
in the case splits. It also checks the size-128 distribution, the four cubic separators
and the four difference certificates above.
Run from the repository root with Python 3.12.3
and the standard library.

    python3 research/combinatorics/replay/check_binary_23_upper.py

The internal run passed, including 234 budget tuples in (12)–(13).
The checker does not enumerate codes or verify the written deductions
formally. No independent review or publication is claimed.
