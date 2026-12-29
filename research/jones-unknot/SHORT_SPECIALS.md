# An elementary matching and a torsion bound for all special lengths

Let \(T\) satisfy the [preferred quotient hypotheses](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space)
with \(S_T=0\), Watson rank \(R>0\), special lengths \(2n_i\)
and branch components \(K_1,K_2\) of the straight closure. Work over
\(\mathbb F_2\). Put \(M=\sum_i n_i=R/2\), and use the endpoint
coordinates with \(U=(0,0)\), \(L_i=(u_i,j_i)\). Make a list of
**elementary starts** with multiplicity
\[
        (u,j)=(u_i+2a,j_i+2a),\qquad 0\le a<n_i .
\]
Use \(\lambda=u-2j\) on this list, and write \(m_k\) for the number
at \(\lambda=k\). On Bar–Natan complexes use the same total grading
\(\ell=u-q\), with \(\deg_\ell G=2\).

* In the tensor product over \(\mathbb F_2[G]\) of the two reduced
  Bar–Natan knot complexes, let \(B\) denote the torsion in homology.
  Then
  \[
               \dim_{\mathbb F_2} B_k\le m_{k+1}.                    \tag{1}
  \]
  Consequently the total torsion length in **each** \(\ell\) parity
  is at most \(R/4\). Every torsion exponent of either knot is at most
  \(R/4\). In particular a rank-seven component is impossible at
  Watson rank sixteen.
* If **both components are unknots**, the \(M\) elementary starts
  admit a perfect matching with arrows
  \[
       \Delta\lambda=1,\quad \Delta u<0,
       \qquad\text{equivalently}\qquad
       (\Delta u,\Delta j)=(1-2i,-i),\quad i\ge1.                  \tag{2}
  \]
  For all short specials these are exactly the left ends. With a
  mixture of lengths the test still uses all starts, including the
  interior ones. There is no exceptional unmatched start.

The argument projects the [curved differential](GEOMETRIC_SPLITTING.md#from-an-actual-diagram-to-a-curved-differential)
before eliminating any cap generators. The key is to recover the
ordinary projected torsion from the reduced curve data even when a
lift of those curves to an ordinary complex is unknown.

## The projection

Use the minimal ordinary complex \(Y\) over the two-vertex quiver,
and the deformation \(\partial=d+\sum_{i\ge1}d_i\) with square
\(D_\circ\). Send both vertices to free modules of rank one over
\(\mathbb F_2[G]\), with
\[
 D_\bullet=D_\circ=0,\qquad
 s:\bullet\longrightarrow\circ\ \mapsto G,\qquad
 s:\circ\longrightarrow\bullet\ \mapsto 1 .
\]
This respects the relations and takes \(D+s^2\) to \(G\). Lower the
cap generator degrees in \(\ell\) by one. The projected differential
squares to zero and the order \(i\) part has degree
\((1-2i,1)\) in \((u,\ell)\), including coefficients.

The full projection is homotopy equivalent in \(\ell\) to the tensor
product in (1). Indeed the [graded splitting proof](GRADED_WATSON.md#splitting-with-the-variable-retained)
uses the undotted Reidemeister and crossing-change equivalences of
[Gujral–Levine, v2, Theorem 4.1, Lemma 6.2 and Remarks 6.3–6.4](https://arxiv.org/pdf/2009.03406v2)
before projection. The total shift is zero by linking number zero.
After separation only straight vertices remain, with the unmarked
strand dot acting by \(D_\bullet\)
([KWZ, v1, proof of Proposition 3.24](https://arxiv.org/pdf/2602.23442v1)).
Here its value is zero, so both knot complexes have the usual reduction.

## The cap subspace determined by the ordinary arrows

Let \(V\) be the cap generator space of \(Y\). Write \(a,b\) for
the ordinary single-\(s\) coefficients into and out of \(V\), and
\(H,N\) for the ordinary cap coefficients of \(D,s^2\).
Use right-to-left composition in this note. Write \(p\) for the
number of specials and put
\[
             A=\operatorname{im}a,\qquad K=\ker b .
\]
We have \(\dim V=2M,\ \dim A=\operatorname{rank}b=p\).
Indeed the [reduced cone](ZERO_WATSON_EULER.md#a-two-generator-factor-for-arbitrary-special-lengths)
\(K(Y)\) repeats the cap space and single-\(s\) maps twice. Each of
the two rows of special \(i\) has \(2n_i\) cap positions and one
single-\(s\) arrow at each end. The rational component consists of
two straight vertices.

The ordinary square gives
\[
    A\subset K,\qquad N(A)\subset A,\qquad N(K)\subset K,
              \qquad N^2(K)\subset A.
\]
These read the coefficients of \(s^2,s^3,s^4\). In the last identity
the terms besides \(N^2\) either factor through \(b\) on the input
or through \(a\) on the output. Thus \(N\) induces a square-zero
map on \(K/A\), of rank at most \(M-p\).

Starting with \(W_0=A\), form the increasing sequence
\[
         W_{r+1}=A+N(HW_r\cap K),\qquad W=\bigcup_{r\ge0}W_r .
\]
All terms lie in \(A+NK\), so \(\dim W\le M\).
This construction is intrinsic under graded minimal isomorphisms.
After the scalar basis change, the single arrows \(a,b,H\) are
unchanged. The change to \(N\) has the form \(aT+T'b\) by comparing
the \(s^2\) coefficients of the chain map identity. On \(K\) this
changes outputs only by \(A\).

On the reduced cone apply the same construction, using a superscript
\(c\). On each special row the single-\(s\) input hits the first
cap position. The \(D\) arrows go from odd cap positions to the
following even ones, and the \(s^2\) arrows from even positions to
the following odd ones until the last outgoing \(s\). Thus \(W^c\)
is the span of the odd cap positions, and \(W^c+H^cW^c=V^c\).
In cone coordinates the first projection takes \(A^c,K^c\) into
\(A,K\) and intertwines \(H^c,N^c\) with \(H,N\). The extra arrows
from the cone map \(G=D+s^2\) go from the first copy to the second.
Hence the first projection takes \(W^c_r\) into \(W_r\) by induction.
Projecting the spanning equality gives \(W+HW=V\). Consequently
\[
         V=W\oplus HW,\qquad \dim W=M,\qquad W=A+NK .             \tag{3}
\]
In particular \(N\) on \(K/A\) has rank exactly \(M-p\).

In the projected gradings the degree list of \(W\) is
\[
                     (u+1,\lambda-1)                              \tag{4}
\]
over all elementary starts. Here is a way to check the shifts without
choosing cone copies for individual specials. In the cone each first
cap position has degree \((1,-1)\) relative to its left end in the
projected \((u,\ell)\) coordinates. Each further odd cap position
adds \((2,-2)\). The even positions repeat the odd list with
\((1,-1)\) added, the degree of \(H\). The two-copy factor for the
cone is the same on the cap space and on the left flag quotient.
Cancel this factor from the dimension polynomials, as in the
[endpoint calculation](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space).
The resulting list for \(V\) is (4) and its translate by
\((1,-1)\). Now cancel the latter two-term factor using (3).

## Ordinary homology of the projection

First take only the ordinary differential \(d\). Modulo \(G\) this
is \(b\), so its homology is
\[
             (B_\bullet/\operatorname{im} b)\oplus K .
\]
This has dimension \(1+2M\), since the straight space has dimension
\(1+2p\). The coefficient of \(G\) induces a square-zero map \(J\)
on this homology. Both assertions about \(J\) follow by comparing
the linear and quadratic terms of the square of the differential.
The projection of its image to \(K\) is \(A+NK\), since the
straight-to-cap term is \(a\) and the cap-to-cap term is \(N\).
By (3), \(J\) has rank at least \(M\), hence exactly \(M\), and
projection identifies its image with \(W\) in both gradings.

The graded elementary divisor decomposition over \(\mathbb F_2[G]\)
now gives one free generator and \(M\) torsion generators, each of
order one and of the degrees (4). Indeed a unit pair is invisible
modulo \(G\), a \(G^r\) pair contributes two classes there and
contributes one to the rank of \(J\) precisely for \(r=1\).
Its torsion generator is the target of that arrow. The decomposition
can be obtained directly by cancelling entries in increasing order
of \(G\) exponent, using homogeneous basis operations. A least
nonzero exponent divides all entries, so the pair can be isolated,
and the square-zero relation excludes any incidence with the
adjacent differentials.

The free generator is at \((0,0)\). To check this, each pair uses
(4) and its source \((u,\lambda)\), since the order-one coefficient
has degree \((1,-1)\). The space \(B_\bullet/\operatorname{im} b\)
has the degrees of the left ends and \(U\).
In \(K=W\oplus(HW\cap K)\), the second summand has exactly the
degrees of the starts other than the first in each special. Indeed
\(b\) takes \(HW\) onto the right ends with degree \((1,1)\).
Subtracting their list shifted by \((-1,-1)\) from that of \(HW\)
removes exactly the last translated position of each special,
since \(R_i=(u_i+2n_i+1,u_i-2j_i+1-2n_i)\) in \((u,\ell)\).
This accounts for all degrees except that of \(U\).

## The reverse terms and torsion

Filter the full projected complex by \(u-\ell\), taking subspaces
of weight at most the filtration index. The ordinary part preserves
weight, the order \(i\) part drops it by \(2i\), and multiplication
by \(G\) drops it by two. This filtration is finite in each total
degree \(\ell\), and the possible \(u\) values lie in one fixed
finite interval. Thus the spectral sequence converges to the
associated graded of the full homology. Its first homology page is
the ordinary homology just computed. Index the later differentials
by half the filtration drop, since odd drops give zero. Each has
\[
                  (\Delta u,\Delta\ell)=(1-2i,1),\qquad i\ge1 .
\]
They commute with \(G\), which is a filtered chain map with the
specified shift.

On every page there is one free tower, and the torsion is killed by
\(G\). Indeed no differential maps torsion to a nonzero element of
the free quotient. On the rank-one free quotient the induced
square-zero endomorphism is zero over the domain \(\mathbb F_2[G]\).
Thus the next free quotient is the kernel of the map from the old
free quotient to torsion modulo torsion boundaries. This kernel
contains the \(G\)-multiple of the free quotient and is free of
rank one. It has a homogeneous generator in the original free
degree or two higher in \(\ell\). The new torsion is a subquotient
of the old torsion in each total degree.

The filtration on \(B\) induced from full homology has associated
graded embedding into the last page, and its image consists of
torsion. Indeed each class killed by a power of \(G\) has its
associated graded class killed by that same power. The pagewise
bound and (4) prove (1). Parity balance at each starting \(j\)
gives \(M/2=R/4\) entries of each \(\lambda\) parity.

More explicitly, a pair with coefficient \(G^r\) and target of
total degree \(k\) contributes one to the demand on each of
\[
                   m_{k+1},m_{k+3},\ldots,m_{k+2r-1} .             \tag{5}
\]
The demands from all pairs add. Each knot has one free summand
and pairs by [KWZ, v1, Proposition 3.5](https://arxiv.org/pdf/1910.14584v1).
Tensoring a pair of one knot with the free summand of the other
retains its exponent, proving the individual bound. At rank sixteen
a rank-seven component would need a pair of order at least five
by the [rank-seven gap](WATSON_ENDPOINTS.md#what-changes-at-small-rank).
This contradicts \(R/4=4\).

## A perfect matching for two unknotted components

Now the full projected homology is just the free tower starting
in total degree zero. On the first homology page assign each torsion
generator the coordinates of its start, subtracting \((1,-1)\)
from its bidegree as in (4). In particular \(\lambda=\ell+1\).
Below \(\lambda=1\) every class must disappear and there is no
free class on any page. A differential from \(\lambda=0\) to \(1\)
also has image in torsion. Consequently for every \(k\le0\) there
is a matching of
\[
               c_k=m_k-m_{k-1}+m_{k-2}-\cdots
\]
arrows of type (2) from level \(k\) to level \(k+1\).
In detail, record the ranks of the page differentials on each
bidegree of torsion. An outgoing rank deletes that many entries
in its bidegree and the same number in the target bidegree.
This assigns distinct copies of the original entries because
the next page is a subquotient after those deletions. Extra
boundaries from free sources cannot occur at levels \(k\le0\).
Thus the total outgoing counts there satisfy
\(c_{k-1}+c_k=m_k\), starting with zero below the support.

For the other cuts apply the same argument to the mirror. Negating
the endpoint degrees and exchanging ends takes the elementary
starts to
\[
                  (u',\lambda')=(-u-3,1-\lambda)
\]
in reversed order within each special, by the
[endpoint formula](WATSON_ENDPOINTS.md#two-tests-on-the-same-endpoint-space).
The mirror again satisfies the hypotheses. Reversing its arrows
preserves (2). For \(k>0\) the cut from \(k\) to \(k+1\) thus
admits \(m_{k+1}-m_{k+2}+\cdots\) arrows. This equals \(c_k\)
defined by the same alternating sum from below, since the total
multiplicities of the two parities agree.

Finally the separate cut matchings can be made simultaneous.
At level \(k\) reserve the largest \(c_k\) values of \(u\) for
outgoing arrows and the other \(c_{k-1}\) for incoming arrows.
Changing any matching of size \(c_k\) across its cut to these
sources and targets only increases the sources and decreases
the targets in sorted order. Thus every strict inequality in
(2) can be retained. Parity is automatic from the two levels.
The reserved copies are disjoint, proving the perfect matching.

These are necessary conditions obtained by internal argument.
They do not construct a quotient tangle or exclude all rank-sixteen
placements.
