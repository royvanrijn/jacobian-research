# Width pressure and label presence in exterior radial cells

Fix \(9/10\le r<1\), put \(d=1-r^2\) and \(\tau=1-r\).
Use the noise coordinate \(x=|X|/\sqrt{2d}\) and write
\(p_i(x)\) for the circular widths of an ordinary balanced planar
partition, \(z_i(x)=p_i(x)-1/3\), and \(a=2rxy\) for the pair
of radii \(x,y\). Let \(I_j=[j/2,(j+1)/2)\) and
\(w(x)=e^{-\tau x^2}\).

The results below remove a pointwise width floor from the
[nonlinear exterior comparison](THREE_CELL_NONLINEAR_EXTERIOR_WIDTH_COMPARISON.md).
For the comparison at large radii, each label may be checked
separately. A label can disappear entirely on sufficiently thin
components. Neither their angular shapes nor simultaneous
presence of all three labels on an anchor circle is assumed.

## A sharper exact positive Taylor row

For a width sum \(v\in[0,2]\) its normalized positive Taylor
factor in the aligned-arc identity is
\[
 P_v(a)=\int_0^1 2(1-u)
            e^{a\cos(\pi((1-u)(2/3)+uv))}\,du.
\]
Write \(\Delta(t)=\min(t,2-t)\) on \([0,2]\).
By concavity,
\(\Delta((1-u)(2/3)+uv)\ge(2/3)(1-u)\).
The inequality \(1-\cos(\pi t)\ge2\Delta(t)^2\) gives
\[
 P_v(a)\le e^a\frac{1-e^{-8a/9}}{8a/9}
           \le e^a\min(1,9/(8a)).                         \tag{LP1}
\]
The quotient is one at \(a=0\). Also set
\(m_v=\min(2/3,\Delta(v))\).
The same concavity gives a second lower bound \(m_v\) on
the interpolated distance. Averaging the squares of the two
lower bounds gives
\[
      P_v(a)\le e^{a(1-m_v^2)}\min(1,9/(4a)).
                                                               \tag{LP2}
\]
Thus even two exactly absent slices lose an inverse angular
concentration in the positive Taylor factor. If at least one
width is present and at least one is bounded below one, the
interpolated distance also has a positive lower bound.

For example, in the
[arbitrary-radius exception bound (WX2)](THREE_CELL_NONLINEAR_WIDTH_EXCEPTIONS.md#exceptions-at-arbitrary-radii),
let \(B\) be the exceptional radii. Its exception–exception
charge can be replaced by
\[
 \frac53\iint_{B\times B}
       e^{-r(x-y)^2}w(x)w(y)\,dx\,dy
 \ \le\ \frac{35}{3}\sum_{j\ge0}
       \left(\int_{B\cap I_j} w(x)\,dx\right)^2.           \tag{LP3}
\]
Indeed the scaled radial factor after the Taylor coefficient
is \(dxy e^{-x^2-y^2}\). In (LP1),
\(xy\cdot9/(8a)=9/(16r)\). Also
\(|z(x)+z(y)|^2\le8/3\) and \(3/(2r)\le5/3\).
The cell matrix \(e^{-r(|j-l|-1)_+^2/4}\) has row sums
less than seven as in (WX3). The new charge omits the
radial factor \(x\) in each endpoint integral.

## Comparison using each label's presence separately

Set
\[
 B_i^-=\{x:p_i(x)<1/8\},\quad
 B_i^+=\{x:p_i(x)>7/8\},\quad
 G_i=\{x:1/4\le p_i(x)\le3/4\}.
\]
Write \(b_{i,\pm,j}=|B_i^\pm\cap I_j|\),
\(g_{i,j}=|G_i\cap I_j|\), and
\(s_{i,\pm,j}=\int_{B_i^\pm\cap I_j}w(x)\,dx\).
Use the core radius \(R=41/2\), and put
\[
 \begin{split}
 \beta&=\cos(\pi/8),\qquad \sigma_r=1-r^2\beta^2,\\
 J_{\rm core}&=\int_0^R x(1+4x)e^{-\sigma_r x^2}|z(x)|^2\,dx,\\
 P_{\rm core}&=\sum_{i=1}^3\sum_{j=0}^{40}
       \left(\frac{35}{18}s_{i,-,j}^2
                         +\frac{70}{9}s_{i,+,j}^2\right),\\
 E_{40}&=\sum_{j\ge40} e^{-\tau(j+2)^2/2}
       \int_{I_j\times I_{j+1}}\min(j^2D_{xy}^2,jD_{xy})\,dx\,dy,
       \qquad D_{xy}=|z(x)-z(y)|.
 \end{split}
\]

Here are two alternatives for the exterior hypothesis. They
may be combined independently for each label. For a fixed
label, start at cell \(k=40\), and cover every exterior cell
by successive blocks of the following forms. Each block
with current anchor \(k\) covers cells \(k+1,\ldots,k+L\)
and sets the next anchor to \(k+L\).

* A one-cell block \(L=1\) is allowed whenever both
  \[
    b_{i,-,k+1}\le k g_{i,k}/1500,\qquad
    b_{i,+,k+1}\le k g_{i,k}/5000 .                         \tag{LP4}
  \]
* A block of any positive integer length \(L\le k/25000\)
  is allowed when \(g_{i,k}\ge1/4\). It places no
  restriction on the widths in the covered cells.

If such a cover exists for each label, then
\[
 \boxed{
 S_r(A)-S_r(T)\le
    d\left[4J_{\rm core}+P_{\rm core}-E_{40}/200\right].}   \tag{LP5}
\]
In particular \(4J_{\rm core}+P_{\rm core}\le E_{40}/220\)
suffices for simplex optimality, with equality only at regular
simplexes. The exterior condition holds when all widths are in
\([1/8,7/8]\) there, and also admits the prescribed severe
exceptions. The core itself may have arbitrary widths.

## Proof of the exterior comparison

Unless \(x,y\) both belong to \(B_i^-\) or both to \(B_i^+\),
their width sum for label \(i\) lies in \([1/8,15/8]\).
The positive Taylor factor is then at most \(e^{\beta a}\).
Charge this bound for all pairs and add the two same-class
exception charges. For \(B_i^-\) one has
\(|z_i(x)+z_i(y)|^2\le4/9\), and for \(B_i^+\) it is
at most \(16/9\). Apply (LP1) and the matrix row bound
used in (LP3). After division by \(d\), these exceptional
terms are at most
\[
           \sum_{i,j}\left(\frac{35}{18}s_{i,-,j}^2+
                                     \frac{70}{9}s_{i,+,j}^2\right).
                                                            \tag{LP6}
\]
For the lower coefficient use \(7/(4r)\le35/18\), and for
the upper one use \(7/r\le70/9\).

To control the \(e^{\beta a}\) term, complete the square
in the second radial coordinate:
\[
 \int_0^\infty y e^{-x^2-y^2+2r\beta xy}\,dy
    \le e^{-\sigma_r x^2}(1/2+2x).
\]
Since \(|z(x)+z(y)|^2\le2(|z(x)|^2+|z(y)|^2)\),
the pressure divided by \(d\) is at most
\(2\int_0^\infty x(1+4x)e^{-\sigma_r x^2}|z(x)|^2\,dx\).
Use the neighboring-cell chain of (WX2) with the full
width diameter \(\sqrt2\), now anchored in \(I_{40}\).
The expected squared difference between uniform samples
in \(I_{40},I_j\), \(j\ge41\), is at most
\((12/40)e^{\tau(j+1)^2/2}E_{40}\).
In fact the small increments have squared sum bounded
by their energy divided by 39. The large increments
have sum at most their energy divided by 40. The end
distance squared is at most twice the first bound plus
\(2\sqrt2\) times the second, hence at most \(3/40\)
times the total energy. Uniform pair averaging multiplies
by four, and the weakest edge weight gives the exponential.

Let \(u_r(x)=x(1+4x)e^{-\sigma_r x^2}\).
Bounding \(|z(x)|^2\) by twice the anchor second moment
plus twice the mean squared difference controls the outer
integral. The anchor charge including the pressure factor
two is at most \(8J_{\rm core}\) times
\[
 \frac{\int_R^\infty u_r(x)\,dx}
      {\inf_{x\in I_{40}}u_r(x)}
 \le \frac{4+16R+64/R}{20\cdot81}<\frac14 .
\]
Here \(\sigma_r\ge1/8\); integrate \(x e^{-\sigma_r x^2}\)
directly and use integration by parts and the Gaussian
tail bound for \(x^2 e^{-\sigma_r x^2}\). Thus the core
and anchor together cost less than \(4J_{\rm core}\).

For the difference term, \(\sigma_r-2\tau
=r^2(1-\beta^2)-\tau^2\ge1/10\) since
\(1-\beta^2=(2-\sqrt2)/4>7/50\) and \(r\ge9/10\).
Hence for \(j\ge41\),
\(-\sigma_r j^2/4+\tau(j+1)^2/2\le-j^2/80\).
The weight \(u_r\) is decreasing on \(x\ge20\).
Accounting for the cell length \(1/2\), the difference
term is at most
\[
 \frac{24}{40} E_{40}\sum_{j\ge41}
                (j/2+j^2)e^{-j^2/80}
 \le 996e^{-20}E_{40}<E_{40}/1000 .
\]
The sum is at most its integral from 40, using that the
summand decreases there. Integrating \(x/2\) exactly
and \(x^2\) by parts gives the bound \(1660e^{-20}\).
This completes the base pressure estimate.

For the negative Taylor term, denote it by \(N\ge0\),
including its Gaussian scaling. Its exact saturated
bound from (NW1) gives \(N/d\ge E_{40}/70\). Define the
labelwise exact weighted edge energies
\[
 {\cal E}_{i,j}=\int_{I_j\times I_{j+1}}
       w(x)w(y)\min(j^2v_{i,xy}^2,jv_{i,xy})\,dx\,dy,
 \quad v_{i,xy}=|p_i(x)-p_i(y)|.
\]
For both orders of neighboring pairs, retain
\(e^{-r(x-y)^2}\ge e^{-1}\).
Also \(xy\ge j^2/4\) and \(xy/\sqrt a\ge j/(2\sqrt2)\).
The exact lower bound on each factor \(M_{v_i}\) of
(NW1), without any width floor, gives
\(N/d\ge (12e)^{-1}\sum_{i,j\ge40}{\cal E}_{i,j}\).
Averaging these two bounds reserves the distinct amounts
\[
              \frac{E_{40}}{140}
                  +\frac1{24e}\sum_{i,j\ge40}{\cal E}_{i,j}
                         \quad\text{from }N/d.              \tag{LP7}
\]

For a one-cell block at anchor \(k\), take a point \(x\)
in either severe class in \(I_{k+1}\) and \(y\in G_i\cap I_k\).
Then \(v_{i,xy}\ge1/8\), \(w(y)\ge w(x)\), and \(k\ge40\).
Thus the contribution to \({\cal E}_{i,k}\) from these
two disjoint classes is at least
\[
 \frac{k\,g_{i,k}}8 \sum_{\pm}
            \int_{B_i^\pm\cap I_{k+1}} w(x)^2\,dx.
\]
Cauchy–Schwarz bounds \(s_{i,\pm,k+1}^2\) by the
corresponding integral times \(b_{i,\pm,k+1}\).
By (LP4) this pays the two terms in (LP6) using less than
\({\cal E}_{i,k}/(24e)\):
\(35/(18\cdot1500)<1/(192e)\) and
\(70/(9\cdot5000)<1/(192e)\).

For a longer block anchored at \(k\), let \(B_i=B_i^-\cup B_i^+\).
For each \(k<j\le k+L\), sample the anchor uniformly
on \(G_i\cap I_k\), intermediate points uniformly in their
cells, and the endpoint in \(B_i\cap I_j\).
On any such path the end difference is at least \(1/8\).
If the small increments sum to at least \(1/16\), their
unweighted edge energy is at least \(k^2/(256(j-k))\)
by Cauchy–Schwarz. If the large increments sum to at least
\(1/16\), their energy is at least \(k/16\).
Since \(j-k\le k/16\), the sum of all the unweighted
edge energies on the path is at least \(k/16\).

Integrate this inequality with endpoint measure
\(w(x)^2 1_{B_i\cap I_j}\,dx\), using independent choices
at other vertices. For each earlier edge, monotonicity of
\(w\) bounds the endpoint weight by the product of the
two edge weights. The integrals over those edges have
normalization at most \(\max(4,2/g_{i,k})\), and integration
of the endpoint contributes a length at most \(1/2\).
For the last edge the endpoint is on the edge itself,
so its normalization is at most
\(C_g=\max(2,1/g_{i,k})\). Thus
\(\int_{B_i\cap I_j} w^2\le (16C_g/k)\sum_{l=k}^{j-1}{\cal E}_{i,l}\).
Applying Cauchy–Schwarz to the severe class integrals and
summing \(j\) in this block gives
\[
 \sum_{j=k+1}^{k+L}\sum_\pm s_{i,\pm,j}^2
              \le \frac{8C_g L}{k}\sum_{l=k}^{k+L-1}{\cal E}_{i,l}.
\]
Here \(C_g\le4\) and \(L/k\le1/25000\). Even charging
both classes at the larger coefficient \(70/9\) costs
less than \((24e)^{-1}\sum_{l=k}^{k+L-1}{\cal E}_{i,l}\).
Successive blocks use disjoint edges for each label.
Subtracting the reserve (LP7) and the pressure cost
\(E_{40}/1000\) proves (LP5). Any remaining true angular
rearrangement deficit is nonnegative.

If the sufficient condition holds and \(E_{40}>0\), the
estimate is strict. If \(E_{40}=0\), the core defect must
vanish. The vanishing neighboring edges propagate these
equal widths from \(I_{40}\) over all exterior radii.
The ordinary equal-width equality case is a simplex
with one shared angular pose.

## Arbitrary tail after a final presence anchor

The exterior cover in (LP5) may terminate in one infinite
block for each label. The anchor indices for different
labels can differ. At the final anchor \(I_k\), assume
\(g_{i,k}>0\), put \(C_g=\max(2,1/g_{i,k})\), and require
\[
  \frac{8960 C_g}{9(k-1)}
     \left(2+\frac1{\tau(k+2)}\right)
                    \le \frac1{24e},\qquad \tau=1-r.        \tag{LP8}
\]
Then there is no further restriction on the widths of
label \(i\) at any \(x\ge(k+1)/2\).
In particular, \(g_{i,k}\ge1/4\),
\(k-1\ge 10^6\), and \(\tau(k-1)^2\ge10^6\) suffice.
This special case follows because the left side is
at most \(3\cdot35840/(9\cdot10^6)<1/(24e)\).
For rates tending to one the numerical conditions can
hold at a fixed physical radius, for example 1100, provided
the required label presence holds in the chosen cell there.
Indeed \(x=|X|/\sqrt{2(1-r^2)}\) and \(k\simeq2x\), so
\(\tau(k-1)^2\to |X|^2\) at a fixed physical radius.

To prove this claim, use the same path from the anchor
\(G_i\cap I_k\) to \(B_i^-\cup B_i^+\) in \(I_j\), \(j>k\),
as in the finite-block proof. Its endpoint difference
is at least \(1/8\). The unweighted edge energy on the
path is at least \((k-1)/256\) regardless of its length.
Indeed a small-increment sum at least \(1/16\) uses
\(\sum_{l\ge k} l^{-2}\le1/(k-1)\) in Cauchy–Schwarz.
A large-increment sum at least \(1/16\) instead
costs at least \(k/16\).

For earlier edges \(l\le j-2\), keep the precise
decrease of the endpoint weight. With \(x_m\in I_m\)
for each path vertex,
\[
 \frac{w(x_j)^2}{w(x_l)w(x_{l+1})}
   \le \exp\bigl(-\tau[j^2-(l+2)^2]/2\bigr).
\]
Here \(x_j\ge j/2\) and both edge radii are at most
\((l+2)/2\). For the last edge use ratio at most one,
since \(x_{j-1}\le x_j\).
As in the finite-block proof, integration of the
endpoint times the normalized edge averages has
constant at most \(C_g\). For an earlier edge the
endpoint length is at most \(1/2\) and the edge
normalization is at most \(2C_g\); for the last edge
the endpoint is already on that edge. Cauchy–Schwarz
for each severe occupancy adds another factor at
most \(1/2\). Therefore
\[
 \sum_\pm s_{i,\pm,j}^2\le
   \frac{128 C_g}{k-1}
   \left[
       {\cal E}_{i,j-1}
       +\sum_{l=k}^{j-2} e^{-\tau[j^2-(l+2)^2]/2}
                                   {\cal E}_{i,l}
   \right].
\]
Sum over \(j>k\) and interchange the nonnegative sums.
For each fixed edge \(l\) the last-edge term occurs once.
The remaining coefficient is at most
\(\sum_{h\ge0}e^{-\tau(l+2)h}
 \le1+1/[\tau(l+2)]\).
We obtain
\[
 \sum_{j>k,\pm}s_{i,\pm,j}^2
  \le \frac{128 C_g}{k-1}
      \left(2+\frac1{\tau(k+2)}\right)
                           \sum_{l\ge k}{\cal E}_{i,l}.      \tag{LP9}
\]
The factor \(70/9\) from (LP6) and (LP8) now pay
the entire tail pressure using the half-debit in (LP7).
The finite blocks up to the final anchor use only
edges \(l<k\), so there is no overlap with this charge.

The anchor supplies a nonzero endpoint difference;
local edge energy alone cannot control arbitrary
constant missing-label tails. To see the limitation,
make the widths constant on \(x\ge k/2\), with one label
absent there, for instance \(p(x)=(0,1/2,1/2)\). The
severe-occupancy sum of that label is positive and all
the edge energies restricted to this tail are zero.
For a tail of Gaussian mass less than \(2/3\), constant
widths on the complementary radii can enforce ordinary
balance, and consecutive arcs realize the profile.
Thus a proof of this specific tail estimate needs an
anchor, a charge for the transition into the tail, or
an independent relative tail bound. It does not need
continued presence of every label arbitrarily far out.

## Antecedent Gaussian proximity on a fixed physical annulus

Let \(u=\sqrt d\,x=|X|/\sqrt2\) be the physical half-radius,
and let \(0<u_0<u_1\) delimit a fixed annulus.
Write \(\epsilon=\int|p-b|^2\,d\nu\) for the radial width
square, where \(d\nu=2u e^{-u^2}\,du\) in this coordinate.
For each label the set \(p_i\notin[1/4,3/4]\) in the annulus
has \(u\)-length at most
\[
                       \delta=72e^{u_1^2}\epsilon/u_0 .
\]
Indeed on that set \(|p_i-1/3|\ge1/12\), and the radial
density is at least \(2u_0e^{-u_1^2}\).
A full cell inside the annulus with \(g_{i,j}<1/4\) has
at least half its physical length in this bad set. Therefore
a consecutive run of such cells has physical length at most
\(2\delta\). Between successive cells with \(g_{i,j}\ge1/4\),
the block ending at the next anchor has length at most
\(2\delta+\sqrt d/2\) in \(u\). If both \(\delta\) and
\(\sqrt d/2\) are at most \(u_0/200000\), that block has
\(L\le k/25000\) relative to any starting anchor in the
annulus. In particular Gaussian proximity gives these
label-specific block conditions on any fixed compact
physical annulus for all sufficiently high rates.
A final anchor in a fixed annulus about a sufficiently
large physical radius can also satisfy (LP8).

The first cell in (LP5) is at physical distance of order
\(\sqrt d\). The fixed-annulus argument leaves a mesoscopic
interval between this cell and the first guaranteed
physical anchor. It also leaves the comparison of the
core pressure with the surviving edge energy. Both are
required for unrestricted maximizer entry.
