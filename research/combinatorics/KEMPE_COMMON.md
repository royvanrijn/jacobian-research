# A common second coordinate can fail at degree five

The [common-second-coordinate conjecture](KEMPE_COMPATIBILITY.md#a-condition-involving-the-whole-exterior)
is false. On a sphere of order 42 **neither admissible starting bit
can share an exterior second bit with any full target cut**. A single
target cut nevertheless repairs both starts through both marks. The
[one-of-four conjecture](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
remains open here.

There are two distinct obstructions. At order 42 even finding a full
target with the common bit is impossible. A second example at order 43
has such targets for both starts, including targets crossing a mark,
but every one leaves an isolated component of the difference.

## Which switches can coexist on one disk

Let \(G\) be a simple sphere triangulation of minimum degree five,
with no separating triangle or quadrilateral and no pentagon with at
least two vertices on each open side. Fix a degree-five vertex \(v\)
and a proper four-colouring of \(G-v\) with four colours on its rim.
Use the [two admissible bits](KEMPE_FIVE.md) \(x,y\), both extended by
1 at \(v\). For \(a=x\) or \(y\) its marks are the two spokes whose
ends agree in \(a\). Write \(E=G-N[v]\), retaining the second ring.

A *target cut* \(z\) is a binary coordinate of a proper colouring of
all of \(G\). Bits are taken up to complement. By the
[binary cut test](KEMPE_EXCHANGE.md#counting-cycles-with-the-cut-code),
an ordinary repair of \(a\) requires \(d=a+z\) to change across at
least one mark and to have both sides connected. In fact the dual
difference has \(b(d)-1\) cycles, where \(b(d)\) counts the connected
components on the two bit values together. Indeed the dual of the
difference cut consists of disjoint circles since it is a symmetric
difference of perfect matchings. They divide the sphere into one
more region than circles. Within each region one can walk through
adjacent dual faces, exactly a primal walk in one difference value.
Thus the regions are precisely the components.

The stronger conjecture
asks, whenever both immediate tests fail, for a choice of \(a\) and
an ordinary repair with a bit \(t\) on \(E\) making **both**
\((a,t)\) and \((z,t)\) proper. The second bit of the full target is
free to differ from \(t\).

[Righi, Theorem 1.1](https://hexagonmath.org/2612.02983v1) gives a
class of twenty colourings trapped under Kempe changes on \(G-v\).
Our intermediate colourings need only be proper on the smaller
graph \(E\). That theorem does not impose an obstruction there.
For the disk paths we use the same alternating edge types as in
[Dvořák and Lidický, §1.2, Observation 4](https://arxiv.org/pdf/1907.04066#page=4).
Here we retain the positions of the edges along each path, including
the internal edges invisible to the boundary pairing.

**Lemma (Strand parities).**
Let \(E\) be a triangulated disk and \(a\) a coordinate of a proper
colouring on it. Join the two \(a\)-changing edges in every triangle.
This partitions the changing edges into strands, paths or circles.
For an arbitrary bit \(z\) on \(E\), mark the positions on each
strand where \(z\) is unchanged across the edge. A common \(t\)
exists if and only if on each strand all marked positions have
one parity. If there are \(p\) strands and \(r\) of them are marked,
there are then exactly \(2^{p-r}\) choices of \(t\) up to complement.

**Proof.**
Put \(\delta t(ij)=t_i+t_j\). On each edge where \(a\) agrees,
\(\delta t=1\) is forced. The sum of the three differences around
a triangle is zero, so on its two changing edges the differences
are opposite. They alternate down each strand. Circles have even
length because \(a\) already has a proper companion. Either phase
of each strand can be chosen independently. The resulting labels
sum to zero on every triangle, hence on every cycle by summing
faces inside it in the disk. They integrate to a bit \(t\) unique up
to complement. Properness of \((z,t)\) requires exactly the extra
ones at the marked positions. Each touched strand either fixes its
phase or demands both phases, giving the assertion. \(\square\)

Call a strand demanding both phases a *conflict*. Equivalently these
are strands on which \(\delta(a+z)=1\) occurs on both parities.
This tests all simultaneous switches, including switches on closed
strands of that same exterior.

There is also a useful way to count rounds. On a disk containing a
triangle, make a graph of the possible coordinate cuts. Write
\(a\sim t\) when \((a,t)\) is proper. A colouring up to palette has
the three cuts \(a,t,a+t\), pairwise adjacent. One *round* holds
one of its cuts fixed and changes the companion by flipping any
subset of the equal-bit components of the fixed cut. By the
[component equations](KEMPE_CUTS.md#keeping-one-coordinate) this
allows exactly the transitions between colourings sharing a cut.
Palette permutations are free.

**Lemma (Number of rounds).**
For distinct colourings up to palette, the minimum number of rounds
on \(E\) is one plus the graph distance between their two sets of
three cuts, allowing infinite distance.

**Proof.**
In a shortest sequence of \(s\) rounds, consecutive held cuts are
distinct since otherwise the rounds merge. They occur together in
the intermediate colouring, so they give a walk of length \(s-1\).
Conversely along a shortest path \(a_0,\ldots,a_k\) use the
intermediate colourings \((a_i,a_{i+1})\), holding each \(a_i\)
in succession. For \(k=0\) the endpoints already share a cut.
This gives at most \(k+1\) rounds. \(\square\)

## No shared target at order 42

**Theorem (No common coordinate).**
There is an internally six-connected example of order 42 with both
immediate tests failing and no common \(t\) for either start and any
target cut, even dropping both the mark and connectivity tests.
The minimum number of exterior rounds to reach the restriction of
any full colouring is three. Every three-round solution first
holds \(x+y\). One such solution gives the same target cut for
repairs of both \(x\) and \(y\) through both marks.

**Certificate.**
Read the following cyclic neighbour lists in vertex order
\(a,\ldots,z,A,\ldots,P\), starting at index zero. The last line
gives the colours \(x+2y\) as integers, with the centre entry
recording the two extended bits.

~~~text
ciHICdDP,dlKeLC,aijkmP,aCblD,bKJOL,nowyE,hpyEvK,gpqBizJK,acjsBhzH,
cistk,cjtum,bdDMnvK,ckuNGP,foMlvE,fnMNw,ghqAwy,hpArB,qAxsB,ijtxrB,
jkuxs,kmNwxt,gEnlK,foNuxApy,rstuwA,fwpgE,hiHFOJ,pqrxw,hisrq,adbLI,
adlMGP,fnvgy,zHILO,mNMDP,aizFI,aCLFH,eKhzO,beJhgvl,beOFIC,lnoNGD,
muwoMG,eJzFL,acmGD
032210013130121233202131120011302130223033
~~~

Take \(v=q\), index 16. The rim \(h,p,A,r,B\) has colours
\(1,2,0,3,0\) and degrees \(8,6,5,5,5\). The marks go to \(h,r\)
for \(x\) and \(p,r\) for \(y\). Each pair is joined away from \(q\)
in its own bit. Since the companion bits at the two ends are
opposite, the path closes an odd equal-bit cycle through \(q\).
The exterior is the disk bounded by \(gKJzisxwy\).

**Verification.**
The [checker](replay/check_kempe_common.py) builds the faces from
successive neighbours. For both examples it verifies a connected
closed surface with circular links and Euler characteristic two.
It checks minimum degree five, faciality of every triangle, absence
of induced four-cycles and a common neighbour of every induced
five-cycle. A chord in a short separating cycle would give a smaller
separation. The common neighbour fills one side with its five faces.
These checks give the required internal six-connectivity. It also
checks the rim, properness on the deletion, both failed starts and
the boundary of the exterior by triangle incidences.

For a fixed \(a\) let \(F_a\) consist of all edges with equal
\(a\)-bits, retaining isolated vertices. Starting with the other
given bit on \(E\), add every sum of indicators of components
of \(F_a(E)\) to obtain the possible \(t\). For each \(t\), the
possible differences \(a+z\) on \(E\) are exactly all sums of
indicators of components of \(F_t(E)\). Indeed the edges of
\(F_t(E)\) require both \(a\) and \(z\) to change. These equations
are sufficient too. In either sum omit one component to remove
complementation. Deduplicate the exterior differences up to
complement, then try **all 64** completions of each on the omitted
vertices. A full bit \(z\) is a target exactly when \(F_z(G)\) is
bipartite. This last test allows a fresh companion on the whole
sphere.

| Start | Differences per choice of \(t\), sorted | Distinct | Completions tested | Target cuts |
| --- | --- | ---: | ---: | ---: |
| \(x\) | 8, 8, 16, 32 | 57 | 3,648 | 0 |
| \(y\) | 4, 4, 8, 8, 8, 16, 16, 32 | 77 | 4,928 | 0 |

For a second computation enumerate all proper full colourings by
assigning vertices in a fixed order, allowing an existing colour
or the first unused colour. This represents each palette orbit once.
Take the three unions of the centre's colour class with one other
class, deduplicating the cuts. The 28,951 colourings give 27,190
cuts. Test the strand lemma for every one. Each strand in a row
of the next table is identified by its length in primal edges,
distinct within each start.

| Start | Conflicting lengths | Target cuts | Ordinary repairs |
| --- | --- | ---: | ---: |
| \(x\) | 18 | 76 | 31 |
| | 45 | 4,024 | 941 |
| | 18, 45 | 23,090 | 3,070 |
| \(y\) | 7 | 17 | 4 |
| | 10 | 14 | 5 |
| | 47 | 9,913 | 1,570 |
| | 7, 10 | 16 | 2 |
| | 7, 47 | 3,810 | 584 |
| | 10, 47 | 9,610 | 1,628 |
| | 7, 10, 47 | 3,810 | 634 |

Every nonempty conflict set occurs even among ordinary repairs.
The empty set never occurs. The ordinary totals are 4,042 and
4,427, of which 1,889 and 2,076 respectively cross both marks.

For the round bound, every initial cut \(f\) occurs with at least
one of \(x,y\) distinct from it, say \(a\). If a final cut \(z\)
were adjacent to \(f\), then \(a\sim f\sim z\), contrary to the
table. Equality of an initial and a final cut is also impossible,
since then another final cut would be adjacent to an initial cut.
Thus at least three rounds are needed. In a shortest sequence of
three rounds the held cuts form a path of length two. Starting
with \(x\) or \(y\) would again give a common companion. Only
\(c=x+y\) remains.

In fact 113 full target cuts share a companion with \(c\) on \(E\).
Here is a witness. Use the full target word
\(103320120201131032313020331120213201332002\), written \(z+2u\).
Encode a bit by the integer with its value at vertex \(i\) in
position \(i\), least significant first. Then
\[
  z=247214209101,\qquad u=2694342714012,\qquad t=595669310065,
\]
with \(t\) padded by zeros off \(E\). On \(E\) the successive
proper pairs are
\[
            (x,y),\quad (c,t),\quad (t,z),\quad (z,u).
\]
The two differences \(x+z,y+z\) each have connected sides on \(G\)
and change at both of their respective marks. The only conflicts
are on the strands of lengths 45 and 47 respectively. The third
projection \(c\) can be held on the exterior even though it is
inadmissible as a starting matching at the centre. This proves
all assertions of the theorem. \(\square\)

## A shared target can still have disconnected difference

**Proposition (An isolated pair).**
On an internally six-connected example of order 43, both immediate
tests fail. For each start six full target cuts have a common
exterior companion. Four of the six cross a mark. All six have
a separate two-vertex difference component strictly inside \(E\),
and none gives an ordinary repair.

**Certificate and verification.**
Use the same conventions and centre, with one more vertex \(Q\).

~~~text
deELC,ghJOLE,ijklCQH,aemlC,admnfE,enMogE,bhpofE,bgpqBiJ,cjsBhJzH,
cistk,cjtuvl,ckvDmdC,denDl,efMDm,fgpKNM,ghqAwKo,hpArB,qAxsB,ijtxrB,
jkuxs,ktxwv,klDPIwu,pAxuvIyK,rstuwA,wIGNK,iHFOJ,pqrxw,hisrq,adlcQL,
lmnMPv,aefgbL,zHQLO,yIPMN,cizFQ,vwyGP,bhizO,opwyN,aCQFObE,fnDPGNo,
oKyGM,bJzFL,vDMGI,cCLFH
3322010131301332332021310000122211221002133
~~~

The same rim has degrees \(7,7,5,5,5\) and the same colours. The
boundary of \(E\) is \(bgoKwxsiJ\). In each
start the eight companion choices give \(8,8,8,16,16,32,32,32\)
exterior differences before merging duplicates, leaving 124 and
hence 7,936 completions. The six successful target cuts agree as
a set with the conflict-free cuts among the 42,265 projections of
44,786 full colourings up to palette. Here are the counts for
each start separately.

| Marks crossed | \(b(d)=3\) | \(b(d)=4\) |
| ---: | ---: | ---: |
| 0 | 1 | 1 |
| 1 | 2 | 2 |

The isolated pair is \(\{z,H\}\) for the low start and
\(\{y,I\}\) for the high start, using vertex names. Both vertices
of each pair are adjacent, of degree five and off the second ring.
Thus even the best shared target crossing a mark needs two cycles
in its matching difference. Removing the common-bit condition gives
4,349 ordinary repairs per start, including 2,077 through both marks.

## Replay and remaining question

~~~sh
python3 -B research/combinatorics/replay/check_kempe_common.py
~~~

The internal check uses CPython 3.12.3 with the standard library,
[the surface test](replay/check_kempe_five.py) and
[the component and bipartiteness routines](replay/check_kempe_cuts.py).
The rotation systems and words suffice to reproduce the proofs.
No minimality or frequency claim is made.

A sufficient question left by these examples is whether, whenever
both starts fail, an ordinary repair of some \(a\in\{x,y\}\) can
be chosen with its target \(z\) sharing an exterior companion with
**some** \(f\in\{x,y,x+y\}\), allowing \(f\ne a\). This decouples
the first held cut from the bit whose difference must be connected.
The witness above needs that freedom. The general one-of-four
conjecture places no restriction on exterior rounds. Neither a proof
of that conjecture nor a catalogue-free induction follows here.
