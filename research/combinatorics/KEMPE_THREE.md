# Three initial projections at a degree-five deletion

The [three-projection conjecture](KEMPE_COMMON.md#replay-and-remaining-question)
is false. On a sphere of order 45 we can reach the restrictions of
230 full colourings in three exterior rounds. In every case the cut
held in the last round gives a disconnected difference for **both**
admissible starts. Yet in eight of those same colourings another
coordinate repairs both starts through both marks.

This distinction leaves the [one-of-four conjecture](KEMPE_PARITY.md#what-would-finish-a-direct-proof)
open. We also give a direct repair under a local condition on the
contacts of the repeated pair.

## The exact requirement

Use a simple sphere triangulation \(G\) of minimum degree five with
no separating triangle or quadrilateral and no pentagon having two
or more vertices on each open side. Fix a degree-five vertex \(v\)
and a proper four-colouring of \(G-v\) with all four colours on its rim.
Use the [degree-five convention](KEMPE_FIVE.md). In cyclic order the
rim \(A_0,B,A_1,C,D_0\) has colours \(0,3,0,2,1\), written \(x+2y\)
with low bit \(x\) and high bit \(y\). Both extended bits at \(v\)
are 1. For \(a=x\) or \(y\), its marks are the two equal-bit spokes.

Write \(E=G-N[v]\), including the second ring. For cuts on this
exterior, taken modulo complement, write \(f\sim t\) if \((f,t)\)
is proper on \(E\). A *target cut* \(z\) is a coordinate of a proper
colouring of all of \(G\). A start succeeds immediately if it is
itself a target cut. Otherwise the [binary repair criterion](KEMPE_EXCHANGE.md#counting-cycles-with-the-cut-code)
asks that both sides of \(a+z\) be connected on \(G\) and that
\(a+z\) change across at least one mark. Indeed the dual difference
of the two matchings is the cut of \(a+z\). Its disjoint circles
separate the sphere into one more region than circles. The regions
are the equal-difference components, by walking across adjacent
dual faces.

When both starts fail immediately, the conjecture asked for an
ordinary repair \(a,z\) and, independently, a choice
\[
              f\in\{x,y,x+y\},\qquad f\sim t\sim z|_E.       \tag{1}
\]
There are six choices of \((f,a)\). We allow any intermediate cut
\(t\). Even in the case \(f=x+y\) the difference tested on the
sphere is \(a+z\).

A [round](KEMPE_COMMON.md#which-switches-can-coexist-on-one-disk)
keeps one coordinate and permits arbitrary simultaneous flips of
the other on components of the equal-bit graph of the held cut.
This includes closed interior switches. Global permutations of the
four colours are free. The switching bijection in [Dvořák and
Lidický, §1.2, Observation 4](https://arxiv.org/pdf/1907.04066#page=5)
preserves counts for boundary precolourings compatible with a fixed
signature. It does not impose connectivity of a difference cut after
changing which coordinate is held. [Righi, Theorem 1.1](https://hexagonmath.org/2612.02983v1)
concerns switches on \(G-v\). Here each intermediate pair is
required to be proper only on \(E\).

For a fixed full colouring with cut \(z\), (1) means that its
restriction can be reached in at most three rounds with \(z\) held
last, allowing idle rounds. Indeed take intermediate pairs
\((f,t),(t,z)\), then the target. Conversely, in three rounds
the three held cuts occur in consecutive pairs. Repeated consecutive
cuts can be merged. Distance zero or one also gives a two-edge walk,
by using a companion for a return walk or inserting the sum of an
adjacent pair. Thus (1) tests exactly distance at most two from the
initial triple in the graph of proper pairs. Merely reaching the
full colouring allows the repairing cut to differ from the last
held cut.

## A counterexample on 45 vertices

**Theorem (Three projections fail).**
For the following internally six-connected sphere and deletion
colouring, both starts fail immediately. There are exactly 63 full
target cuts satisfying (1) for some \(f\), and for each such \(z\)
both \(x+z\) and \(y+z\) have a disconnected side, even without the
mark requirement. The minimum distance from the initial triple to
a repairing cut is three for each start, attained by one cut
repairing both through both marks.

**Certificate.**
Read the comma-separated cyclic lists in vertex order
\(a,\ldots,z,A,\ldots,S\) from index zero. The last line is the
deletion colouring including the two extended bits at \(v=q\).

~~~text
bJCeS,aJHGS,mGHMO,iksujt,aCPRS,yzECB,oqAzMO,ikpwAz,dkhzt,dtyFu,
dihps,zEJHM,cGQDO,vILDQN,gqrxILO,hksxrw,gorwA,oqwpx,dkpxu,dizyj,
djFxs,nIxFN,hprqA,orpsuFvI,fztjFKB,fytihAgMlE,gqwhz,fyKPC,aePBfEJ,
mOLnQ,fzlJC,juxvNKy,bHcmQRS,bGcMlJ,nvxoL,abHlEC,yBPQNF,nDOoI,
cHlzgO,nvFKQ,cmDLogM,eCBKQR,mDnNKPRG,ePQGS,abGRe
313100323203100332203211310213200230110323212
~~~

The cyclic rim \(g,o,r,w,A\) has colours \(3,0,2,1,0\) and
degrees \(6,7,5,5,5\). The marks go to \(g,w\) for \(x\) and
\(g,r\) for \(y\). The second ring is \(hpxILOMz\).

**Verification.**
The [checker](replay/check_kempe_three.py) forms the triangles
from consecutive neighbours and applies the [surface test](replay/check_kempe_five.py).
The links are cycles, every edge borders two triangles, the surface
is connected and its Euler characteristic is two. Minimum degree
is five. Every triangle is facial, no induced four-cycle occurs and
each induced pentagon has a common neighbour. A chord would give a
smaller separation and such a common neighbour fills one whole side
of a pentagon. The checker verifies the deletion colouring, the rim
and the exterior boundary. For each start the marked neighbours
are joined away from \(v\) in their bit. The other bit differs at
the ends and alternates along the path, giving an odd cycle through
\(v\) in the equal-bit graph.

For any bit \(b\) let \(F_b\) be the spanning graph of edges with
equal \(b\)-bits. On \(E\), begin with a known companion of \(f\)
and flip it on all possible subsets of components of \(F_f\).
For each resulting \(t\), add to \(f\) the indicators of any subset
of components of \(F_t\) to obtain the possible restrictions of
\(z\). This is exhaustive by the [binary component equations](KEMPE_CUTS.md#keeping-one-coordinate).
At each stage fix one component to remove complementation.
Deduplicate the exterior cuts and complete them in all \(2^6\) ways
on the omitted vertices. Retain \(z\) exactly when \(F_z(G)\) is
bipartite. This last condition allows a fresh companion on the sphere.

| First held \(f\) | Choices of \(t\) | Distinct exterior cuts | Full bits tested | Target cuts | Cross an \(x\) mark | Cross a \(y\) mark |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| \(x\) | 4 | 49 | 3,136 | 0 | 0 | 0 |
| \(y\) | 16 | 136 | 8,704 | 34 | 32 | 24 |
| \(x+y\) | 8 | 97 | 6,208 | 29 | 27 | 27 |

The last two columns test changes in \(x+z\) and \(y+z\)
respectively. The two nonempty target sets are disjoint.
Here is a short way to check the connectivity obstruction. For
each of the 63 targets and each row below, at least one listed
pair takes the same difference value but has its two vertices
in different components of that value.

| Difference | Pairs of vertex names |
| --- | --- |
| \(x+z\) | \(iI,\ aI,\ lm\) |
| \(y+z\) | \(pt,\ DP,\ jP,\ hj\) |

The checker verifies these pairs directly. It also recomputes the
target sets from the opposite direction. Enumerate all proper full
colourings by a fixed vertex order, choosing any previous colour or
the first unused colour. This visits every orbit under palette
permutation once. Unite the centre's colour class with each of the
other three in turn. The 81,368 colourings give 62,370 distinct
target cuts. Apply the [strand parity lemma](KEMPE_COMMON.md#which-switches-can-coexist-on-one-disk)
to each. On each strand of \(f\), the edges unchanged by \(z\)
must all occur on positions of one parity. The strand lengths,
counting primal edges, are \(10,60\) for \(x\), \(8,8,15,40\)
for \(y\), and \(19,22,30\) for \(x+y\). The two computations
give identical sets for every \(f\).

## Changing the output coordinate

No target cut is equal or adjacent on \(E\) to a member of the
initial triple. Checking this on the 63 cuts suffices, since any
such cut would satisfy (1). For each of the 63, enumerate every
full companion by the component equations on \(G\). A full colouring
up to palette is exactly the unordered triple of its cuts. Indeed
any two different members give the colouring up to a change of
binary basis and constants, and these \(6\cdot4\) affine maps
exhaust the palette permutations. There are 230 such full colourings,
each containing exactly one of the 63 cuts. By the
[round distance formula](KEMPE_COMMON.md#which-switches-can-coexist-on-one-disk)
each is reachable on \(E\) in exactly three rounds. In eight of
them another projection repairs both starts through both marks.

Here is one such full colouring as the word \(w+2z\).

~~~text
202111232002011132332300201302311321001232303
~~~

Starting with \((x,y)\), the following operations on \(E\)
produce its restriction up to complement. Letters inside braces
are vertices.

1. Hold \(y\) and flip \(x\) on the component \(\{x,F,K\}\),
   obtaining \(t\).
2. Hold \(t\) and flip \(y\) on the two components \(\{j,t\}\)
   and \(\{p\}\), obtaining \(z\).
3. Hold \(z\) and flip \(t\) on the component
   \(\{d,j,k,p,x,F,K\}\), obtaining the complement of \(w\).

In the last round the held coordinate is \(z\). The difference
\(y+z\) on the sphere has support \(\{j,p,t\}\), split into the
edge \(jt\) and the isolated vertex \(p\). Reading \(w\) instead
gives connected sides of sizes \(6,39\) for \(x+w\) and \(21,24\)
for \(y+w\), crossing both respective marks. Thus
\[
                        y\sim t\sim z|_E\sim w|_E
\]
attains distance three. The lower bound follows from the failure
of (1) for every ordinary repair. This proves the theorem.
\(\square\)

Without (1) the full enumeration gives 7,615 ordinary repair cuts
for \(x\) and 10,949 for \(y\), of which 3,415 and 5,665 respectively
cross both marks. The two sets crossing both have 494 cuts in common.

## A positive case without a size bound

Call a rim vertex's neighbours in \(E\) its contacts. They form
a path in the second ring. No vertex of \(E\) contacts two
nonconsecutive rim vertices, since that gives a separating
quadrilateral through \(v\). Consecutive rim vertices have only
their exterior triangle tip in common among the contacts, by
faciality of all triangles on the sphere. These are the
[second-ring properties](KEMPE_FIVE.md#the-degrees-of-the-five-neighbours).

A missing colour on **all** of \(E\) is impossible. Indeed if
\(S\) is the second ring of length \(k\), the paths give
\(k=\sum_{r\sim_G v}(\deg r-4)\). The total of \(6-\deg\)
on the sphere is 12 by Euler's formula, and \(v\) and its rim
contribute \(11-k\). Thus
\[
  \sum_{u\in E-S}(6-\deg u)=1+\sum_{u\in S}(\deg u-5)\ge 1 .
\]
Some vertex strictly inside \(E\) has degree five. Its link needs
three colours and the vertex itself a fourth.

**Proposition (A contact condition).**
Let \(K_i\) be the contact path of \(A_i\). Put
\[
  U=\{b\in K_0:\operatorname{colour}(b)=2\}
       \cup\{u\in K_1:\operatorname{colour}(u)=1\}.
\]
Suppose no vertex of \(U\) has an old colour-0 neighbour in \(E\).
If \(U\) contains an edge, assume also that no old 0 is within
distance two of \(U\) in \(E\). Then some start has a repair
satisfying (1) with \(f=a\).

**Proof.**
If there is an edge \(bu\) from
\(b\in K_0\) to \(u\in K_1\), consider the pentagon
\(v,A_0,b,u,A_1\). The cyclic order at \(v\) places \(B\) on
one side and \(C,D_0\) on the other. Thus \(B\) is alone on its
side. Minimum degree five forces it to be adjacent to all five
vertices of the pentagon and to have no other neighbours. So
\(b,u\) are the unique tips of \(A_0B,BA_1\) respectively.
In particular there is at most one such edge.

Give \(v\) colour 0 and change \(A_0,A_1\) to \(2,1\)
respectively. First try changing the old 2s of \(K_0\) and the
old 1s of \(K_1\) to 0. No old 0 in \(E\) is adjacent to a
changed vertex, and within each path the changes form an
independent set. This works unless the edge \(bu\) exists and
\(b,u\) have colours \(2,1\).

In this exceptional case suppose first that \(K_0\) has a 3.
Take the maximal terminal block of colours 1 and 2 ending at
\(b\) on \(K_0\). Make the following simultaneous changes in
\(E\), using the old colours throughout.

- Send every 2 in that block to 1, and all other 2s of \(K_0\)
  to 0.
- Send every old 1 adjacent in \(E\) to a block 2, and every
  old 1 of \(K_1\), to 0.

The block stops at a 3, so none of its 2s contacts \(D_0\) at
the far end of \(K_0\). They cannot contact \(A_1\) either,
and every old 1 neighbour in \(E\) was changed. Thus the new
1s cause no conflict. All vertices newly given 0 lie within
one step of \(U\), so they avoid old 0 neighbours by the extra
hypothesis when \(U\) contains an edge. A new 0 from \(K_1\) cannot be adjacent to an old
2 changed to 0 on \(K_0\), since the only contact edge uses
the block vertex \(b\). If an old 1 were adjacent to both a
block 2 and a nonblock 2 on \(K_0\), those four vertices
including \(A_0\) would form a quadrilateral. Its only possible
diagonal joins the 1 to \(A_0\), since the two 2s are nonadjacent.
The diagonal must exist, and faciality of both triangles puts
the three contacts consecutively on \(K_0\), contradicting
maximality of the block. This proves properness.

In both successful constructions so far take \(z\) to be the new
high bit. On \(E\) it changes exactly on the old 2s of \(K_0\).
The old low bit is a common companion there, because these changes
would give the independent old 2s colour 0 with no old 0 neighbours.
The support of \(y+z\) on the sphere induces a star with centre
\(A_0\), leaves \(v\) and those old 2s. Its complement is
connected. Indeed a path between two complementary vertices may
be drawn avoiding this embedded tree, since a tree does not
separate the sphere. Perturb it through faces, crossing only
edges with at least one endpoint outside the tree. Choose such
an endpoint at each crossing. Consecutive choices coincide or
are adjacent on the intervening triangle. Both high marks are
crossed. If \(K_1\) has a 3 instead, reflect the rim, interchange
1 and 2, and use the low bit.

It remains that the exceptional edge has colours \(2,1\) and
neither path has a 3. Use a different filling. Give \(v\)
colour 0, the rim colours \(3,1,3,2,1\) and change only \(u\)
to 0 on \(E\). This is proper since \(B\) has just the contacts
\(b,u\), the two paths avoid 3 and \(u\) has no old 0 neighbour
in \(E\). The high bit is unchanged on \(E\), so the old low
bit again works there. The high difference has connected support
\(\{v,A_0,B,A_1\}\) with connected complement \(E\cup\{C,D_0\}\)
and crosses \(vC\). \(\square\)

Here is an instance with both immediate tests failing and neighbour
degree sum 30. The same [checker](replay/check_kempe_three.py)
verifies the input and the resulting full colouring. Use the same
vertex convention as before through \(t\), with centre \(q\).

~~~text
bcdefg,acihg,abijd,acjkle,adlmnf,aenog,abhof,bgopi,bcjrqph,cdkri,
djrsl,demsk,elstn,efopqtm,fghpn,hiqno,ipntr,ijkstq,klmtr,mnqrs
23131012021032313320
23131010201032310321
~~~

The ordered rim is \(i,r,t,n,p\) with degrees \(7,6,5,7,5\).
The paths \(rkdcbgop\) and \(rsmn\) connect the two respective
marked pairs off the centre. Here \(U=\{h,j\}\) is independent
and neither vertex is adjacent to \(f\) or \(l\), the old 0s of
\(E\). The high difference is the star on \(\{q,i,h,j\}\).

## Replay and remaining question

~~~sh
python3 -B research/combinatorics/replay/check_kempe_three.py
~~~

The certificate uses CPython 3.12.3, the standard library and the
local [surface](replay/check_kempe_five.py), [binary](replay/check_kempe_cuts.py)
and [switch](replay/check_kempe_common.py) routines. These are internal
checks. There is no claim of minimum order. The example has three
consecutive degree-five neighbours. The [induction with a chosen
repeated pair](KEMPE_FIVE.md#the-degrees-of-the-five-neighbours)
can handle that geometry by choosing the repeated pair differently.
The counterexample concerns a prescribed deletion colouring.

One sufficient question is whether, when both starts fail, some
full colouring reachable on \(E\) in at most three rounds has
**any** projection giving an ordinary repair. Equivalently let
\(z\) satisfy (1) and choose a full companion \(u\) on \(G\).
Test the three cuts \(z,u,z+u\) against either start. This is a
finite test for each input. A general proof would suffice for
the induction. The counterexample shows why the choice of output
coordinate matters. It leaves this weaker question and the
unrestricted degree-five repair open.
