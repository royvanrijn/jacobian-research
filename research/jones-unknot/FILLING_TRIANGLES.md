# Floer ranks of the rational fillings

Let \(T\) satisfy the [preferred quotient hypotheses](WATSON_ENDPOINTS.md).
Write \(R=R_T\), \(L=\tau(0)\) and \(K_+,K_-\) for the knot fillings
with one positive or negative crossing in the parallel orientation.
Use \(\mathbb F_2\) throughout. Let \(r(p/q)\) be the total rank of
\(\widehat{HFK}(\tau(p/q))\) for odd \(p\) in lowest terms, and
\(h=\dim\widehat{HFL}(L)\).

There are integers \(N\) and \(\lambda\) such that
\[
 16\le N\le R,\qquad 8\mid N,\qquad 4\mid\lambda,\qquad
 |\lambda|\le N/2.
\]
The knot ranks and the straight link rank satisfy
\[
 \begin{split}
 r(p/q)&=(N-|\lambda|)|q|+|p-\lambda q|,\\
 h&=r(1)+r(-1)=2N+2\mathbf1_{\lambda=0}.
 \end{split}                                                     \tag{1}
\]
Here \(\lambda\) records the rational slope in the **Heegaard Floer**
tangle invariant. The corresponding Khovanov slope is zero.
Reversing the sign convention for slopes negates \(\lambda\).

In particular, at **either Watson rank 16 or 20**, the unordered rank
pairs must have the following form.

| \(N\) | \(\lvert\lambda\rvert\) | \(r(1),r(-1)\) | \(h\) | \(r(1/2),r(-1/2)\) |
| --- | --- | --- | --- | --- |
| 16 | 0 | 17, 17 | 34 | 33, 33 |
| 16 | 4 or 8 | 15, 17 | 32 | 31, 33 |

With nonzero slope the smaller rank in each pair occurs on the side
with the sign of \(\lambda\). These are necessary conditions only.

## The meridional pairing

Use [Kotelskiy–Watson–Zibrowius, *Thin links and Conway spheres*, v3,
§§3.2–3.3, Theorems 3.5, 3.9 and 3.10, Lemmas 3.7 and 3.11,
Definition 3.8 and Figure 6](https://arxiv.org/pdf/2105.06308v3#page=14).
Choose slope coordinates for the pairing so that the rational **test
curve** has slope \(p/q\) in the filling \(\tau(p/q)\). In the
convention of Theorem 3.5, using the rational tangle first, this means
gluing \(Q_{-p/q}\) to \(T\), since the first tangle is mirrored.
Use the meridian and straight filling for the coordinate axes.
The endpoint pairing of a rational tangle is determined by the
primitive slope vector modulo two, as seen by pairing the four
lattice classes modulo two along the direction of that vector.
The two arcs of \(T\) connect the ends as for slope zero.
Thus the filling is a knot for odd \(p\), and by Lemma 3.11 every
rational component of \(\operatorname{HFT}(T)\) has slope vector
congruent to the straight one modulo two. In particular there can be
no rational component of slope \(\infty\).

We give the intersection counts to specify all factors of two.
Use the planar cover punctured at \(\mathbb Z^2\), with intermediate
torus \(\mathbb R^2/2\mathbb Z^2\). Two distinct rational slopes have
twice the absolute determinant of their primitive vectors as the
number of intersections downstairs. Indeed each rational curve
lifts to two parallel simple curves on the torus, and the total for
the four pairs is divided by two. With coincident rational slopes
and trivial one-dimensional systems the pairing has rank two,
also obtained by pairing the corresponding rational tangles to
give the two-component unlink.

A special \(\mathbf s_n\) with a one-dimensional system and a rational
test curve of distinct slope give **four times** \(n\) times the
absolute determinant. To check this, put the special in the horizontal
position of Figure 6 by an integral change of coordinates. One trip
along the displayed lift advances \(4n\) horizontal units, the two
runs each advancing \(2n\). Thus each of its two torus lifts has
horizontal homology class of absolute multiplicity \(2n\).
The algebraic intersection lower bound with each straight test lift
is attained. Indeed, the displayed curve can be drawn as a periodic
graph over the horizontal coordinate by rounding the transitions
between the two runs. Rescale its height near the line through the
punctures to make the graph transverse to the chosen nonhorizontal
direction with constant intersection sign on each pair of lifts.
This gives the count after division by two. For a test curve along
the special slope one can separate them, giving rank zero. For
different slopes the rank is the minimal intersection number times
the local system dimensions, by the discussion after Theorem 3.5.
Special systems split as copies of the identity by Theorem 3.9.

The meridional closure is the unknot, so the pairing with its test
curve has rank **two** by Theorem 3.5. Every nonvertical special
would already cost at least four. Thus there are only vertical
specials and exactly one rational component, with one-dimensional
system and determinant one against the meridian. Its slope is an
even integer \(\lambda\). By Theorem 3.10 the vertical specials
occur in conjugate pairs with equal \(n\). Set
\[
                   B=4\sum_{\text{pairs}} n,
             \qquad N=B+|\lambda|.
\]
For a knot filling the pairing computes the knot Floer group
tensored with a two-dimensional space. Thus the special contribution
to \(r(p/q)\) is \(B|q|\) and the rational contribution is
\(|p-\lambda q|\). For the straight link there is no tensor factor.
The special contribution is \(2B\) and the rational contribution
is \(2|\lambda|\) if \(\lambda\ne0\), two otherwise. Since
\(\lambda\) is even this proves (1).

## Bounds and divisibility

By the [band and determinant bounds](BAND_FLOER.md#the-two-neighboring-knots)
the ranks of \(K_+\) and \(K_-\) are both at least 15, at most
\(R+1\), and congruent to \(\pm1\pmod8\). The same counts apply to the
mirrors by simultaneous reflection of the slopes in Lemma 3.7.
Their maximum is \(N+1\).
If \(\lambda\ne0\) their minimum is \(N-1\), forcing \(8\mid N\).
If \(\lambda=0\), then \(4\mid N=B\), and the congruence for
\(N+1\) again forces \(8\mid N\). Hence \(16\le N\le R\) and
\(4\mid\lambda\).

At the filling of rank \(N+1\) the rational pair of curves contributes
\(|\lambda|+1\) dimensions in a single \(d=M-A\) degree, by
[KWZ, Definition/Lemma 4.17](https://arxiv.org/pdf/2105.06308v3)
and the single relative diagonal of the two-dimensional tensor factor
in Theorem 3.5. The rational slopes being paired are distinct since
one is odd and the other even.
In §1, pp. 2–3, KWZ use the opposite diagonal sign with a doubled Alexander
coordinate, which does not affect the dimension bound.
Since \(\Delta(-1)=1\), the even and odd \(d\) dimensions are
\(N/2+1\) and \(N/2\). This gives \(|\lambda|\le N/2\).

In fact the [diagonal bound](BAND_FLOER.md#cancellations-by-diagonal)
gives \(N\le R-4B_{\rm diag}\), where \(B_{\rm diag}\) is the
sum of distances there, since the larger knot rank is \(N+1\).
If \(N=R\), let \(d_r\) be the diagonal of the single rational
Khovanov class in the larger filling, keeping the stable classes
in the grading of that same filling. Then
\[
                        2m_{d_r}\ge |\lambda|.
\]
Indeed each Floer special contributes an even \(2n\) to a single
diagonal by the count and Definition/Lemma 4.17. Thus the rational
Floer contribution is at the unique diagonal of odd dimension.
The same is true for the mirror since mirroring reflects all curve
slopes by Lemma 3.7. The spectral sequence in the diagonal bound
has equal initial and final ranks here. Hence the odd diagonal of
the mirror knot Floer group corresponds to the odd diagonal of
reduced Khovanov homology, of dimension \(2m_{d_r}+1\).

## Two orientations of the straight link

Write \(H_{m,s}(X)\) for the hat group in integral Maslov grading
\(m\) and total Alexander grading \(s\), using the sum of the two
Alexander gradings for a link. Use
[Ozsváth–Szabó, *On the skein exact sequence for knot Floer homology*,
Theorem 1.1, first case, §2 and the proof from Theorem 3.1](https://arxiv.org/pdf/0707.1165#page=2).
We use the hat triangle over \(\mathbb F_2\), taking the chain-level
mapping cone construction with coefficients reduced modulo two.
For knots \(X_+,X_-\) and the two-component oriented resolution
\(X_0\) the sequence has terms
\[
 H_{m,s}(X_+)\xrightarrow{f}H_{m,s}(X_-)
 \longrightarrow H_{m-1,s}(X_0)\longrightarrow H_{m-1,s}(X_+).
\]
After summing, the resolution rank is the sum of the knot ranks
minus twice the rank of \(f\).

First orient the tangle strands in parallel and write \(L_{\parallel}\)
for the resolution of \(K_+,K_-\). Equation (1) gives equality with
the sum of the knot ranks, so \(f=0\). Consequently at every
\((m,s)\) there is a short exact sequence
\[
 0\longrightarrow H_{m+1,s}(K_-)
 \longrightarrow H_{m,s}(L_{\parallel})
 \longrightarrow H_{m,s}(K_+)\longrightarrow0.                    \tag{2}
\]
In particular the total Alexander multiplicities add with no loss.

Next use the [band orientation](EKT_BAND_HOMOLOGY.md#from-an-oriented-band-to-a-jones-counterexample)
and write \(L_b\) for that oriented link. A single full twist of
either sign gives the knots of slopes \(1/2,-1/2\). Each is related
by a crossing change to the unknot, with resolution \(L_b\).
Let \(P_+\) be the one for which the changed crossing starts positive,
and \(P_-\) the other. The total rank of \(L_b\) is the same \(h\)
as above, also immediate from the unoriented curve count. At every
\(s\ne0\), since the unknot group vanishes there, the two triangles
give
\[
 H_{m,s}(P_+)\cong H_{m,s}(L_b)\cong H_{m+1,s}(P_-).              \tag{3}
\]
At \(s=0\), the map \(f\) in each triangle has rank zero if that
full twist knot has rank \(h-1\), and one if it has rank \(h+1\).
Thus (1) determines which triangles have zero map even at the center.
The Alexander multiplicities in (2) and (3) use different orientations
of one component and cannot in general be equated.
