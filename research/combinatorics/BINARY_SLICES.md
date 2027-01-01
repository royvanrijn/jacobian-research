# Opposite slices in odd binary codes

**Theorem (Length 27).** Every binary code of length 27 and minimum
Hamming distance at least twelve has at most 168 words. Equivalently
\(A(26,11)=A(27,12)\le168\).

The proof is computer-assisted. It excludes a subset of size 169. It
does not require linearity, transitivity or prescribed column weights.
For comparison, [Gijswijt, Mittelmann and Schrijver, Proposition 1 and
Table 1](https://arxiv.org/pdf/1005.4959) report a quadruple bound of
170.667, and [Brouwer's table](https://aeb.win.tue.nl/codes/binary-1.html)
lists 169. Neither comparison is an input.

## From characters to opposite slices

Use the normalization, cubic budget and [odd-size theorem](BINARY_MOMENTS.md#weighted-triangles-and-signed-moments-for-binary-codes)
of the weighted triangle and signed moment method. Puncturing and
extending by parity allows an even code, and gives the stated
equivalence. Switch the columns of odd weight. Write \(x_i=\pm1\),
\(x_I=\prod_{i\in I}x_i\), \(S_I=\sum_x x_I\).
At size 169 every singleton is one modulo eight. Thus
\[
 S_i=1+8u_i,\qquad S_{ij}=1-4q_{ij}+8v_{ij},\qquad
 S_{ijk}=1-4h_{ijk}+8g_{ijk}.
\]
The graph \(q\) has even degrees and an even number \(b\) of edges.
The mark \(h_{ijk}\) is the edge count on the triple modulo two.
Write \(h=\sum h_{ijk}\), \(U=\sum|u_i|\), \(V=\sum|v_{ij}|\),
\(M_q=\sum_{q_{ij}=1}|v_{ij}|\), \(V_i=\sum_{j\ne i}|v_{ij}|\).
Let \(G_i=\sum_{j<k,\ j,k\ne i}|g_{ijk}|\). Each unordered set
is counted once unless specified.

Here is the accounting from the cubic \(P(X)=(X-3)(X+5)(X+9)\).
Give an unordered pair of distinct rows weight \(-P(x\cdot y)/128\).
At distances \(12,14,16,18,20,22,24,26\) the weights are
\(0,1,0,0,4,15,36,70\), respectively. Let \(e\) be their sum.
A row meeting no positive weight is regular. At least \(169-2e\)
rows are regular. With \(A,B\) the exact costs of the pair and triple
displacements beyond their least representatives,
\[
 176b+48h+3936U+A+B+256e\le18144,\qquad
 A\ge A_0=352M_q+1056(V-M_q)+2816[M_q-b]_+.                 \tag{1}
\]
Indeed a displacement \(z\) at a mark \(p\) costs
\(16c((1-4p)z+4z^2)\) with \(c=82,22,6\) at the three levels.
At a marked pair each unit after the first costs at least 2816 extra.
At a triple the charge is at least 96 per unit, or 288 if unmarked.
Write \(B_i\) for the part of \(B\) incident to \(i\), and \(A_{\bar i}\)
for the part of \(A\) avoiding \(i\). We have \(\sum_i B_i=3B\).

The key step uses a quadratic at a row \(x\) with \(x_i=+1\), summing
only over rows with \(y_i=-1\). This removes the diagonal and turns
the quadratic into a square on the other coordinates. At any length
put
\[
 W(X)=((X+1)^2-16)/16,\quad
 N_i(x)=\sum_{y_i=-1} W(x\cdot y)
 =\frac{(n-17)(M-S_i)}{32}
   +\frac1{16}\sum_{j<k,\ j,k\ne i}(S_{jk}-S_{ijk})x_jx_k .  \tag{2}
\]
Here \(M\) is the code size. On a regular row \(N_i\) is divisible
by three, as \(W(3)=W(-5)=0,\ W(-9)=3\).
Call an index ordinary if \(u_i=0\) and it is isolated in \(q\).
For these indices \(h_{ijk}=q_{jk}\), so
\[
 2N_i=105-L_i,\qquad L_i=\sum_{j<k,\ j,k\ne i}(g_{ijk}-v_{jk})x_jx_k,
 \qquad
 \sum_{x_i=+1}L_i=B_i/96-A_{\bar i}/352.                    \tag{3}
\]
For the last equality multiply each coefficient by
\((S_{jk}+S_{ijk})/2=1-4q_{jk}+4(v_{jk}+g_{ijk})\).
This ties the mean on the slice to the same costs as (1).

## Two parities and the short sums

For every pair \(i,j\), the sum over \(k\ne i,j\) of the number of
rows minus at \(i,j,k\) is even. Each row minus at \(i,j\) has an
even number of other minuses. Expanding the triple cell, its parity
is one plus the indicator of at least two edges of \(q\) on the
triple, plus all seven displacements on it. Summing yields
\[
 \sum_{k\ne i,j}g_{ijk}\equiv
  1+U+v_{ij}+V_i+V_j+(q^2)_{ij}\pmod2.                     \tag{4}
\]
Indeed the majority of three bits modulo two is the sum of their
pair products. The terms involving \(q_{ij}\) cancel by the even
degrees. The signed congruence [equation (7)](BINARY_MOMENTS.md#signed-cost-beyond-the-least-representatives)
also gives
\[
             G_i\equiv 1+u_i+V+V_i\pmod2.                   \tag{5}
\]

At an ordinary index, the coefficients of \(L_i\) have constant
degree parity \(1+U+V_i\) by (4). Switching the even number of minus
positions of \(x\) changes \(L_i\) by twice a cut of even sum.
Thus \(L_i\) is constant modulo four on the plus slice. It is odd
by (5). Call the index short if \(G_i+V-V_i<9\).
Then \(|L_i|\le7\). At every plus row with \(N_i\equiv0\bmod3\)
the only possible value of \(L_i\) is the one of \(3,-3\) in
the required residue modulo four. At other plus rows the change
from that value is at most eight, by the same residue constraint.
Let \(e_i\) be the total weight of exceptional pairs crossing column
\(i\). The number of these other plus rows is at most \(e_i\).
Each pair of weight one crosses 14 columns. Larger weights need care
when summing the errors. Each exceptional pair can affect at most
one plus row in each of at most 26 columns, hence contributes at
most 14 times its weight to the total number of affected plus rows.
Consequently if \(s\) selected ordinary indices are short, then
\[
 \begin{split}
 255&\le8e+A/352+B/96\quad(s>0),\\
 255s&\le112e+sA/352+3B/96 .                               \tag{6}
 \end{split}
\]
Each of the other selected ordinary indices requires
\(G_i\ge9-V+V_i\). Their combined cost is at least 96 times the
sum of these positive parts. Indeed a marked triple meets at most
one isolated vertex and an unmarked triple pays for three.

## Generating the degree lists

The checker [binary_slices.py](replay/binary_slices.py) first lists
all possible decreasing degree lists \(d\) of the mark graph, allowing
ties. For a prefix of length \(k\) its sum is at most
\(k(k-1)+\sum_{j>k}\min(k,d_j)\) by counting edges. Before completing
the tail use the lesser of its degree sum and \(k(n-k)\) for that last
sum. The recursion tries all even degrees up to the preceding degree,
respecting the remaining sum. Use both lower bounds
\[
  3h\ge\sum_i |b-d_i(n-d_i)|,\qquad
  h=nb-\sum_i d_i^2+4T ,
\]
where \(T\) counts triangles of \(q\). The first follows by switching
the neighbors of each vertex to isolate it. The second counts edges
on triples, subtracting twice each adjacent edge pair and correcting
triangles. For each vertex \(i\) sum \([d_i+d_j-n]_+\) over the
\(d_i\) smallest other degrees. The total is at most \(6T\) by
counting common neighbors along oriented edges. Reserve 544 beyond
the marks by the earlier signed cost bound.

For each list try all nonnegative \(U,V,M_q\) satisfying (1) with
\(A=A_0,\ B=e=0,\ M_q\le V\), and \(M_q=0\) if \(b=0\).
The following tests exhaust these budgets.

### Even singleton mass

For even \(U\), apply (4) on the tail after deleting \(a=0\) or
\(2\) leading vertices. Write \(k=n-a\),
\(l=b-\sum_{i\le a}d_i+\binom a2\) and
\(f=ak-\sum_{i\le a}d_i+2\binom a2\). These bound the internal
tail edges and missing cross edges from above. In computing common
neighbors of tail vertices modulo two, replace each of the first
\(a\) neighborhoods by its complement on the tail. This adds a cut
of side at most \(f\), since \(a\) is even. The \(V_i+V_j\) term
adds a cut of side at most \(2V\). Thus at least
\[
 D=\binom k2-z(k-z)-\sum_{i>a}\binom{d_i}2-\binom f2-V,\qquad
 z=\min(\lfloor k/2\rfloor,f+2V)
\]
pairs need odd triple incidence. The subtractions cover all possible
common neighbors and \(v_{ij}\). This costs at least \(32D\), and
at least \(48(D-l)\) since a marked triple covers at most two nonedges.

There are also at least \(p=[k-2l-f]_+\) vertices adjacent exactly to
the first \(a\), using the exact isolate count instead for \(a=0\).
On \(p\) such vertices the common-neighbor parity vanishes. An
unmarked pair touches at most two of them, a marked pair at most
one, and none when \(a=0\). Put
\(j=\min(\lfloor p/2\rfloor,2(V-M_q)+{\bf1}_{a=2}M_q)\).
A further lower bound on \(B\) is
\(96(\binom p2-j(p-j)-(V-M_q))\), since a triple containing
two such vertices is unmarked. The maximum of the bounds exceeds
the available cost in every even case.

### Comparing equal neighborhoods

Here is a test used in both remaining branches. Suppose \(U=1\)
and write \(D(x)=\sum u_i x_i=\pm1\). Take a group of nonadjacent
vertices with identical neighborhoods in \(q\), with \(u_i=V_i=0\).
For a vertex \(i\) call the signed array \(g_{ijk}\) on pairs \(j,k\)
its link, extending it by zeros on pairs containing \(i\). Write
\(F_i(x)=\sum_{j<k}g_{ijk}x_jx_k\).
On every regular row
\[
                      D(x)x_i+F_i(x)\pmod3                   \tag{7}
\]
is the same for the whole group. Indeed
\(\sum_y W(x\cdot y)y_i\) is divisible by three, including the
diagonal \(W(27)=48\). For all nonempty characters replaced by
one, this sum is \(21x_i+((1+\sum_j x_j)/4)^2-1\), by expansion
of \(8W=6+K_1+K_2\). The mark correction is
\(-(\sum_{j\ne i}q_{ij}x_j+\sum_{j<k,\ j,k\ne i}h_{ijk}x_jx_k)/2\),
common to the group since triples containing two members are
unmarked. The remaining terms are precisely (7).

In the applications \(e\le18\). Two identical links would force the
corresponding columns to agree at all regular rows, whereas they
agree on just 85 rows since \(S_{ij}=1\). By (4) all links have
the same odd-degree set, using even common-neighbor parity within
the group. Thus at most one link is empty, and at most two have
mass one, since their endpoints are fixed. By (5) all masses are
odd when \(V\) is even and even otherwise. A group of size \(r\)
therefore costs at least \(96(3r-4)\) or \(96(2r-2)\), respectively.
As before a marked triple meets the group at most once.

For odd \(U\) and \(b\ge27\), the budget loop checks \(U=1,\ e\le15\).
At least \(d_1+d_2-2-25\) vertices in the tail are joined to both
leading vertices. Subtract the number of tail degrees different from
two, then \(1+2V-M_q\) for the singleton and pair displacements.
The group bound at the resulting lower bound for \(r\) excludes
every such list.

### Short sums and the last links

For odd \(U,\ b<27\), choose as many ordinary indices as the lower
bound \(r=\#\{i:d_i=0\}-U\). Write
\(J=18144-176b-48h-3936U-A_0-256e\), using the lower bound for \(h\).
Try \(0\le s\le r\) and nonnegative integer \(e\) with
\(J\ge H=96(r-s)[9-V]_+\).
In the first inequality of (6) use \(A_0/352+J/96\) for an upper
bound on the two costs together. In the second use
\(A\le A_0+J-H,\ B\le J\). All survivors have
\(s=0,\ U=1,\ e\le18\).

Let \(o\) be the number of odd \(V_i\). Try even \(o\le\min(27,2V)\).
For \(b=0\), (4) requires at least \(o(27-o)-V\) odd pairs across
this cut. Each triple covers at most two and costs at least 288
per unit. Of the \(r\) selected vertices let \(j\) have \(V_i>0\).
Then \(j\le\min(r,2(V-M_q),V-M_q+o/2)\) since all but at most
\(o\) touched vertices use at least two incidences. These vertices
require at least \(j(9-V)+\sum V_i\) units by the long sum test.
Their incidence sum is at least \(j\), and at least \(V\) if
\(b=0\), since at most one vertex then lies outside the selection.

The remaining \(c=r-j\) form a group as in (7). Their links have
odd-degree set of size \(o\) by (4). Each mass is at least the
smallest integer \(t\ge\max(9-V,o/2)\) of parity \(1+V\). Apply
the following further lower bounds in units of 96.

* If \(o=0\), mass one is impossible. A nonempty mass-two link
  then consists of one doubled edge. Its triple costs at least
  960 if marked or 1344 if unmarked, so even after division among
  the incident group members it pays at least four units per link.
  Use \((c-1)(4\text{ if }V\text{ odd, else }3)\).
* For \(t=1\) use \(3c-4\). For \(t=2,\ o=4\), a mass-two link
  is one of three matchings on the four endpoints with four sign
  choices each. Use \(4c-24\).
* For \(t=2,\ o=2\), a mass-two link is a path between the two
  prescribed endpoints. Its value vanishes when the product of
  their signs has one prescribed value. Each value occurs at
  least 70 times by (1), since every pair sum has magnitude at
  most 28. When \(70-2e>43\), at most two such links can use each
  value. Otherwise (7) forces three columns to agree on more than
  43 rows, but their agreement count is
  \((169+1+1+1)/4=43\). Use \(4c-8\).

The two groups of vertices share the same cost allocation of
96 per incident unit, with the increased charge for doubled edges
justified above. The combined lower bound exceeds \(J\) for every
remaining choice. This proves the theorem.

## Length 23

**Theorem (Five classes).** In a normalized even binary code of size
149, length 23 and minimum distance at least ten, the number of columns
with sign sum one modulo eight belongs to \(\{0,1,2,22,23\}\).

Again use the [odd-size theorem](BINARY_MOMENTS.md#the-character-test-at-odd-sizes).
It leaves the classes \(0,1,2,3,19,20,21,22,23\).
Use \(A\) for the \(m\) positions of residue one and \(W\) for the
other \(w=23-m\), and \(\alpha_i={\bf1}_{i\in A}\). The singleton
representatives are one and minus three, respectively. Keep the
displacement notation, now with \(a,b,c\) counting edges of \(q\)
in \(A,W\) and between them. The degree parity in \(A,W\) is
\(w,w+1\), respectively, \(c\) is even and \(a+b\equiv w\bmod2\).
A triple is marked for odd
\(T=\sum\alpha_i+\sum q_{ij}\) on it. Beyond the marks there is at most
\[
           R=32560-560w-176(a+b+c)-48h                       \tag{8}
\]
available, with \(h\) the total number of marked triples.
We need \(R\ge544\), and singleton, pair and triple units cost at
least 1120, 352 and 96. Unmarked pairs and triples still cost at
least 1056 and 288 per unit. Equation (5) holds unchanged.
In particular, when \(V\) is even at least \(23-U-2V\) vertices
need odd triple incidence. For \(V=1\) at least \(2-U\) do.

For a pair write \(a_i=\sum_{k\in A}q_{ik}\) with \(q_{ii}=0\).
The generalization of (4) is
\[
 \sum_{k\ne i,j}g_{ijk}\equiv U+v_{ij}+V_i+V_j+
 \alpha_i\alpha_j+m(q_{ij}+\alpha_i+\alpha_j)
 +a_i+a_j+(q^2)_{ij}\pmod2.                                 \tag{9}
\]
Indeed the parity of the least-representative minus cell on a
triple is \(\binom T2\bmod2\), from
\(18+(4-T+(T\bmod2))/2\).
Sum the expansion of \(\binom T2\) over the third vertex, using
\(\deg i+\deg j\equiv\alpha_i+\alpha_j\). As before all seven
displacements contribute. Ordinary vertices for (2) here are in
\(W\), with \(u_i=0\) and \(q_{ij}=\alpha_j\) on the other positions.
Then \(h_{ijk}=q_{jk}\), and (3) holds with 57 instead of 105.
In (6) use 219 instead of 255 and 96 instead of 112, since the
plus slice has size 73 and a weight-one pair crosses 12 columns.

### A smaller graph for the mixed classes

In addition to the [earlier lower bounds on marks](BINARY_MOMENTS.md#bounding-the-number-of-marks),
use a common switch on the larger class of size \(n=\max(m,w)\),
with smaller class of size \(s\). Take the complement of \(q\) on
\(A\) and \(q\) itself on \(W\). Let \(l,d\) be the respective
edge counts of the resulting graphs on the **larger** and **smaller**
classes in that order. On either class the marked triples are the
odd triangles of its graph. With two positions in one class and an
anchor in the other, marks count nonedges after switching by the
anchor's cross neighborhood.

Take a cut giving the fewest edges \(z\) in the switched larger
graph \(F\), with parts of sizes \(j,k\), \(j+k=n\).
For odd \(n\) take \(j\) even, otherwise \(j\le k\).
Write \(x,y,t\) for the two internal edge counts of \(F\) and its
crossing edges. Then
\[
 z=x+y+t\le l,\qquad l=jk+x+y-t,\qquad
 \max\deg F\le D=\lfloor(n-1)/2\rfloor .
\]
The last bound follows by switching one vertex. Each anchor in the
smaller class sees at least \(\binom n2-\lfloor n^2/4\rfloor-z\)
marks, since the two switches compose to a cut. Thus the marks
outside the larger class number at least
\[
 \begin{split}
 &\max\{s(\tbinom n2-\lfloor n^2/4\rfloor-z),
             s(\tbinom n2-l)-(n-1)c\}\\
 &\qquad+\mathrm{internal}(s,d)+[n(\tbinom s2-d)-(s-1)c]_+ .
 \end{split}
\]
Here \(\mathrm{internal}\) is the earlier odd-triangle bound.
The terms involving \(c\) subtract at most the number of triples
a cross edge can change.

For the number \(K\) of odd triangles in \(F\), use the maximum
of the following bounds, also retaining \(\mathrm{internal}(n,l)\).

* Each vertex of degree \(f\) sees at least
  \(\max(z,f(n-f)-z)\) odd triangles by isolating it. In particular
  \(3K\ge nz\). Also \(K\ge nz-\sum f^2\).
  Combine these two bounds with weights \(1-r/20,r/20\)
  for integers \(1\le r<20\), minimizing over real multiplicities
  of integer degrees between zero and \(D\) with sum \(2z\).
  Two bracketing degrees suffice by the two linear equalities.
* \(K\ge z(n-2)-2P\), where \(P\) bounds adjacent edge pairs.
  To compute such a bound delete a largest star of size \(f\).
  It adds at most \(\binom f2+\min(2(z-f),f(f-1))\) pairs to the
  remaining graph, whose degrees are at most \(f\). Maximize
  recursively from the empty graph. Alternatively add the two
  internal bounds and \(\binom t2+t(x+y)\).
* For a larger class \(A\), the original \(q\) consists of two
  cliques with the edges of \(F\) toggled. On the side of size
  \(j\), let \(p=j\) if \(j-1\not\equiv w\bmod2\) and zero otherwise.
  At least \([p-2x-t]_+\) cross edges to \(W\) are needed on this
  side. Add the analogous demand on the other side and compare
  to \(c\). At least \(o=[p-t-c]_+\) vertices have odd internal
  degree on this side in \(F\). This gives a second bound
  \(\binom{2x-o+1}2\) on its adjacent pairs, by concentrating
  the degree units after the first at each positive degree.
  Use the analogous bound on the other side.
* Before inserting the \(t\) crossing edges of \(F\), the mixed
  triangles on its two parts contribute \(kx+jy\). Hence
  \(K\ge kx+jy+\mathrm{internal}(j,x)+\mathrm{internal}(k,y)-(n-2)t\).

The generator tries the class counts, \(z,j,x\) in their full
ranges subject to these requirements. The equations determine
\(t,y\). Counts after testing (8) are 65, 0, 3 and 100 profiles
at \(m=3,19,20,21\), respectively.

### Finishing four classes

At \(m=3\), take a group in \(W\) independent in \(q\), with
identical neighborhoods within \(W\). We can take at least
\(\max(20-2b,\max(j,k)-2z)\), using isolated vertices or the
untouched part of a cut side. Their masks of neighbors in \(A\)
have fixed parity, giving at most four possible masks.
Within the group each odd \(V_i\) costs at least 352. A pair
internal to the group is unmarked, so even after paying for both
ends there is at least 96 left for a nonzero \(v_{ij}\).
A triple covering a group pair pays at least 96 per such pair,
since one covering three is unmarked.

If \(U\) is even, (9) requires a correction at each pair of
equal masks and equal \(V_i\) parity. Indeed the common-neighbor
count is the full degree, which is odd. Split the group by \(V_i\)
parity in all ways and balance each part across four masks to
minimize the number of equal pairs. The resulting cost exceeds
(8). For odd \(U\) the single and pair costs and (5) leave only
\(b\le2\). Use \(20-2b\) isolates in \(W\). Their masks are the
three singletons with counts \(p,q,r\) and the full mask with
count \(f\). Put \(L=p+q+r\), so \(L+3f\le c\le L+3f+6b\).
For each singleton count \(p\) the corresponding anchor has cross
degree \(d'\) between \(f+p\) and \(\min(20,f+p+2b)\). It sees
at least \(\binom{20}2-b-d'(20-d')\) marks. Add the three minima
to \(\mathrm{internal}(20,b)\) as another lower bound for \(h\).
If \(i\) of the \(L\) positions have odd \(V_i\), (9) at unequal
singleton masks requires at least
\[
              1120+352i+96[pq+pr+qr-i(L-i)]_+
\]
beyond marks. This exceeds the available amount for every choice.

At \(m=20\) all three profiles have \(j=k=10\) and \(z=0\).
Equation (5) and the costs force even \(U\). At least \(20-c\)
positions have no neighbors in \(W\). On their pairs (9) has
constant one apart from \(v_{ij}+V_i+V_j\), since the common
degree within a clique is eight and across cliques is zero.
In a group of size \(p=20-c\) at least
\(\binom p2-i(p-i)-V\) pairs need odd incidence, with
\(i=\min(2V,\lfloor p/2\rfloor)\). Each costs at least 32,
exceeding the remaining budget.

At \(m=21\) let \(p\) count untouched vertices in the odd part
of size \(k=21-j\), meaning incident to neither \(F\) nor the
cross edges to \(W\). We may use the lower bound
\[
        p\ge [k-\lfloor(2y+t+c-[j-2x-t]_+)/2\rfloor]_+ ,
\]
since every affected vertex there needs at least two incidences
by degree parity. For even \(U\) the same pair test works with
96 instead of 32. The common-neighbor count on these pairs is
\(k-2\), and any triple covering three of the pairs is unmarked.

For odd \(U\), take the untouched vertices with \(V_i=0\).
Here and in this test one may read \(V_i=0\) as even parity,
discarding at most \(2V\) vertices with a nonzero displacement.
For such an \(i\) and any other position \(l\), (9) reduces to
\(1+U+\deg_j(l)+V_l\), where \(\deg_j\) counts neighbors in
the even part of size \(j\) in the original \(q\). Indeed the
neighbors of \(i\) are exactly the other vertices of the odd part.
At least \([j-2x-2V]_+\) vertices of the even part have no internal
defect and no incident pair displacement, hence odd \(\deg_j\).
This gives at least \([p-2V]_+[j-2x-2V]_+\) required pairs at
32 each. The only remaining profiles have \(c=t=y=0,\ V=1\).
Then every \(\deg_j\) is even by the degree rule. Each of at least
\(p-2\) untouched vertices avoiding the displaced pair needs a
link with both its endpoints of odd degree. These links cost at
least 96 each in aggregate, since a marked triple meets the group
at most twice and a link of mass one must join the two fixed
endpoints. More directly, a triple meeting two group members cannot
pay for a mass-one link at either, and a triple meeting three is
unmarked. This exceeds the remaining budget.

### What remains at size 149

The same generator runs the mixed-profile search on the five other
classes. A profile counts the tuple \((a,b,c,j,x,y,t)\). The second
column below includes the switching tests. The third retains a profile
if some displacement masses pass the additional necessary tests.
Different minimum switches of one graph may give different profiles.

| \(m\) | After switching | After further tests |
|---:|---:|---:|
| 0 | 798 | 797 |
| 1 | 1333 | 1040 |
| 2 | 646 | 634 |
| 22 | 4028 | 3320 |
| 23 | 3869 | 3457 |

For \(m\le2\) take the larger of the isolate group in \(W\) and
the two untouched cut sides, using the lower bounds
\(w-2b,\ j-2x-t,\ w-j-2y-t\). When \(U+w+1\) is odd use the equal
mask cost from class 3 with \(2^{\max(0,m-1)}\) masks. For \(m=0\)
nonempty even-degree graphs have at least three edges. For (6) use
at least \([w-2b-U]_+\) ordinary vertices if \(m=0\), and
\([\lfloor c/m\rfloor-2b-U]_+\) otherwise. Indeed an isolate
inside \(W\) has all cross neighbors when \(m=1\), and either both
or neither when \(m=2\). At most \(2b\) vertices can be nonisolated.
For \(m\ge22\) take untouched groups within each clique whose
degree parity is correct before toggling. Use the same lower bound
as for class 21 inside \(A\), dropping the cross demand of the
other part. Apply (9) within each group of original clique size
\(n'\) when \(1+U+m+n'\) is odd. Such pairs cost 96 each after
the parity cut and the subtraction for displaced pairs.
These are relaxations. In particular a code must realize the same
links at every row in both slices. The [contact argument](../../unpublished/binary-distance-ten/main.tex)
excludes 149 words in all five classes using an independent set of
rows and sharper bounds on short links.

## Exact replay

Run from the repository root with Python 3 and assertions enabled.

~~~sh
python3 research/combinatorics/replay/binary_slices.py
~~~

Internal replay with Python 3.12.3 used only the standard library
and [the earlier checker](replay/binary_moments.py). At length 27
there were 144 degree lists and 3,375 budgets. Of these 2,903 used
the even singleton test and 92 the two leading vertices. In the
remaining branch the program checked 161 slice cases after (6)
and 7,848 final link cases. Disabling the mass-two path and matching
bounds in a disposable copy failed the final link comparison.
The controls check odd triangles, cuts, degree lists and adjacent
edge bounds on all 1,024 labelled graphs of order five. They also
compare (2) to direct row summation and the pair congruences to
character counts on eight normalized even codes without assuming
minimum distance. At length 27 with arbitrary singleton marks the
control uses (9) with an added \(1+m\), from the different constant
and singleton contribution to the minus cell. The proof at 169 uses
only the all-unmarked singleton case.

The checker generates degree lists, budgets and link tests rather
than reading solver output. The switching and degree routines take
variable graph sizes. The slice counts require the residue, cost
and distance hypotheses in (1)–(6). The terminal comparisons are
specific to the two parameter sets. This is internal evidence, with
no independent replay, formal verification, external review or claim
of priority.
