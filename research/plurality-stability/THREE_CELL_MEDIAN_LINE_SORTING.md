# Sorting along a line using its Gaussian score trace

Fix \(0<r<1\). Let \(A\) be an ordinary balanced planar
three-cell noise-stability maximizer. For a pair of labels
\(i,j\), call an affine line a mass bisector for the pair
when each side contains Gaussian mass \(1/3\) of
\(A_i\cup A_j\). If the two unadjusted Gaussian scores agree
along such a line, then the line separates \(A_i\) and \(A_j\).
This assertion allows arbitrary measurable cells and an
affine line in any position.

If every pair has a line with both properties, the whole
partition is the centered regular simplex. There is also a
sharper centered criterion. Suppose the three unadjusted
pair scores agree on the three corresponding full lines of
an origin-centered regular simplex. Then a mass bisector on just
one of those lines forces \(A\) to be that simplex or its
antipode. No assumption of exact exterior agreement is
needed. The compact-discrepancy bisector argument
[(CD5)–(CD6)](THREE_CELL_COMPACT_SIMPLEX_DISCREPANCY.md#a-spectator-bisector-forces-the-simplex)
uses the centered comparison where the traces vanish.

The same sorting gain bounds angular misassignment from
a nonzero score trace and an imperfect mass split. This
gives a joint three-trace condition for the directed
maximizer basin on \([9/10,91/100]\).

## Retaining the energy of the trace

Write a point in orthonormal coordinates \((s,t)\) with \(s\)
tangent to the chosen line \(t=b\). Let \(h=1_{A_i}-1_{A_j}\),
\(d=1-r^2\), \(\kappa=r/d\),
\[
 \mu_b=\gamma_{d}\otimes\gamma_{rb,d},\qquad
 g_b=\exp[-r b^2/(1+r)],\qquad
 m_b(s)=\int h(s,t)\,d\gamma_{rb,d}(t).
\]
Here \(\gamma_d=\gamma_{0,d}\) and the subscripts on
\(\gamma_{a,d}\) specify mean and variance.
The trace \(H_b(s)=(T_r h)(s,b)\) is
\(T_r^{[1]}m_b(s)\), by independence of the conditional
source coordinates. Write
\[
 C=\{\operatorname{sgn}(t-b)h=1\},\quad
 E=\{\operatorname{sgn}(t-b)h=-1\},\quad
 \delta_b=\left|\gamma_2((A_i\cup A_j)\cap\{t>b\})-\tfrac13\right|.
\]
Either orientation can be selected by reversing the normal.
Use the nonnegative kernel
\[
 \mathcal K_b(x,y)
   =d\,g_b e^{\kappa ss'}
               \left|e^{\kappa(t-b)(t'-b)}-1\right|
   \quad(x=(s,t),\ y=(s',t')) .
\]
Then every balanced maximizer satisfies
\[
 2\iint_{C\times E}\mathcal K_b\,d\mu_b\,d\mu_b
  \ \le\
  2\delta_b+\frac{\sqrt d\,g_b}{2}\,
        \langle m_b,T_r^{[1]}m_b\rangle_{\gamma_1}.           \tag{MLS1}
\]
This form couples actual line scores with the assignment on
both sides of the same line. Its trace term admits the bound
\[
  \langle m_b,T_r^{[1]}m_b\rangle_{\gamma_1}
   \le c^2+\|H_b-c\|_{L^2(\gamma_1)},\qquad
   c=\int H_b\,d\gamma_1.                                    \tag{MLS2}
\]
In particular a constant unadjusted price difference has a
quadratic cost in (MLS1).

To prove the inequality, only the scalar split
\(\frac12\langle h,T_r h\rangle_{\gamma_2}\) in the stability
changes when the spectator and hence the union
\(A_i\cup A_j\) are held fixed. Tilt both transverse Gaussian
marginals by writing \(tt'=(t-b)(t'-b)+b(t+t')-b^2\).
The full split uses the kernel
\(d g_b e^{\kappa ss'}e^{\kappa(t-b)(t'-b)}\)
relative to \(\mu_b\otimes\mu_b\).
Dropping the nonconstant transverse dependence from the
exponential gives the positive semidefinite form
\[
 d g_b \iint e^{\kappa ss'}m_b(s)m_b(s')\,
                            d\gamma_d(s)d\gamma_d(s')
        =\sqrt d\,g_b\langle m_b,T_r^{[1]}m_b\rangle_{\gamma_1}.
\]
The remaining scalar form has kernel \(\mathcal K_b\) on the
sign-adjusted function \(\operatorname{sgn}(t-b)h\). Orient
the whole split by replacing \(h\) with
\(\operatorname{sgn}(t-b)|h|\). This flips both ordered
interactions between \(C\) and \(E\) and gains
\(2\iint_{C\times E}\mathcal K_b\) in the split term. The
new transverse constant form is nonnegative. Subtracting
the old transverse constant form gives the lower bound on
the change in stability before repair. The oriented split
needs a correction of Gaussian mass \(\delta_b\) from its
larger label to its smaller label to be balanced. This costs
at most \(2\delta_b\) in stability by the union bound at the
two Gaussian observations. This proves (MLS1). The constant
function is preserved by the one-dimensional Ornstein–Uhlenbeck
operator, so \(\int m_b\,d\gamma_1=c\). Since \(|m_b|\le1\),
Cauchy–Schwarz for the remaining centered term proves (MLS2).

If \(H_b\) vanishes identically, Gaussian injectivity gives
\(m_b=0\) by the one-dimensional Hermite expansion. If also
\(\delta_b=0\), (MLS1) and strict positivity of \(\mathcal K_b\)
off the line say that \(C\) or \(E\) has zero measure. Thus
the line separates the labels in one of the two orientations.

For a centered reference pair line one may instead charge the
trace to the actual transfer. If \(D=\gamma_2(A\ne T)\)
for its reference simplex \(T\), the reference contrast has
zero transverse mean. Jensen's inequality then gives
\[
  \|m_0\|_{L^2(\gamma_1)}^2
       \le 4d^{-1/2}D,
\]
because the density ratio of \(\gamma_d\) to standard Gaussian
measure is at most \(d^{-1/2}\). The trace cost in (MLS1)
is therefore at most \(d^{1/4}\sqrt D\,\|H_0\|_2\) by
Cauchy–Schwarz. This provides a relative form for assigning the
line penalty from the same transfer as the energy.
For a finite trace test, an interval covering \([-J,J]\)
with score bound \(|H_b|\le s\) gives
\(\|H_b\|_2^2\le s^2+2\overline\Phi(J)\) using \(|H_b|\le1\)
on the complement. The interval bound itself can come from
actual score probes and their Gaussian Lipschitz bound.

## Rigidity from exact line data

When all three pairs are separated by affine lines, take the
intersection of the two containing half-planes for each
label. These three intersections are pairwise disjoint off
the lines and contain the respective cells. As the cells
partition the plane, the intersections are the cells up to
null sets. The [convex-maximizer theorem](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#convex-and-conical-maximizers)
then identifies the centered regular simplex.

For the centered criterion, first use (MLS1) at the single
mass-bisecting pair line and orient coordinates so that it
is \(x=0\), with \(A_1\) on \(x>0\) and \(A_2\) on \(x<0\).
Choose \(T\) or its antipode so that its label 1 is on
\(x>0\), and use the bisector of \(T_3\) as positive \(y\).
If \(u_i\) are these three unit sector bisectors, the three
exact line equalities give
\(\nabla(U_i-U_j)(0)=c_{ij}(u_i-u_j)\), where
\(U_i=T_r1_{A_i}\). Summing the three cyclic differences
forces a common scalar \(c\), by the independence of two
edge directions. Also
\[
  \partial_x(U_1-U_2)(0)
       =\kappa\int x(1_{A_1}-1_{A_2})\,d\gamma_{d I_2}>0 .
\]
Thus \(c>0\), so both \(\partial_y(U_3-U_i)(0)>0\)
for \(i=1,2\).

The [perpendicular-fiber argument (ASR1)–(ASR2)](THREE_CELL_AFFINE_SEPARATION_RIGIDITY.md#rearrangement-of-the-perpendicular-fibers)
gives \(A_3=\{y>h(x)\}\) and the corresponding subgraph
on each side belonging to the other label. It applies for
all \(0<r<1\). That argument initially allows either
vertical orientation. Its strict derivative assertion and
the signs just proved force the epigraph orientation in
the chosen coordinates. Thus \(U_3-U_i\) is strictly
increasing in \(y\).

On \(x>0\) the exact \(1,3\) line supplies one zero
\(y=\ell_{13}(x)\) of the unadjusted contrast, and similarly
the \(2,3\) line supplies \(y=\ell_{23}(x)\) on \(x<0\).
The reference label \(T_i\) is the corresponding subgraph
on its own half-plane. If \(\beta_3-\beta_i>0\), where
\(\beta\) is the stationary price vector, then \(A_i\)
contains \(T_i\) and also a positive-measure strip just
above that graph. Indeed the only two labels present on
the half-plane are \(i,3\), and \(U_3-U_i\) is strictly
below the price difference on this strip. If the price
difference is negative, \(A_i\) is contained in \(T_i\)
and loses a positive-measure strip just below its graph.
Both cases contradict \(\gamma_2(A_i)=\gamma_2(T_i)=1/3\).
Hence both price differences are zero. The two line
zeros give exactly the two reference subgraphs, so the
partition is \(T\) in its chosen orientation.

There is a second criterion using only two centered
reference lines. If the two corresponding pairs have
zero score trace and both lines bisect their respective
pair masses, (MLS1) separates both pairs. Their common
label is in the intersection of two oriented half-planes.
An intersection of angle \(\pi/3\) has mass \(1/6\),
so the angle must be \(2\pi/3\). Balance fills that
intersection, making the common label exactly its
reference sector after the choice of \(T\) or \(-T\).
The remaining defect has scalar form \(f\) and \(-f\)
on the other two labels. Both exact traces imply that
\(T_rf\) vanishes on the two nonparallel lines, hence
\(\int x f(x)\,d\gamma_{d I_2}(x)=0\).
The sign of \(f=1_{A_i}-1_{T_i}\) is nonpositive on \(T_i\)
and nonnegative on the other remaining sector. Pairing
this first moment with the normal positive on \(T_i\)
and negative on the other sector makes \(f=0\) almost
everywhere. This last criterion needs only global
maximality and the two trace and mass conditions.

## An explicit three-line implication on the middle band

Take the three centered regular reference lines and let
\(b=0\) on each. Suppose on each line
\[
           2\delta_0+\tfrac12\|H_0\|_{L^2(\gamma_1)}
                                    \le 10^{-66}.             \tag{MLS3}
\]
For \(r\in[9/10,91/100]\) an actual balanced maximizer
satisfying (MLS3) is the simplex.

Choose the orientation of each pair so that
\(\gamma_2(C)\ge1/3\). Keep \(y\in C\cap B_2\) with
\(|t'|\ge1/10\). Its Gaussian mass exceeds \(1/10\), since the
omitted mass is at most \(e^{-2}+2\phi(0)/10\), where
\(\phi\) is the standard normal density. Keep
\(x\in E\cap B_5\) with \(|t|\ge10^{-5}\).
Relative to standard Gaussian marginals, the nonconstant
factor in \(\mathcal K_0\,d\mu_0\,d\mu_0\) is at least
\[
 d^{-1}e^{-[.91^2(25+4)/2+.91\,(10)]/.1719}
      \frac12\min(\kappa\,10^{-6},1) >10^{-60}.
\]
The exponential follows from the extremal squared radii and
\(|ss'|\le10\). For the normal factor, use
\(|e^v-1|\ge\frac12\min(|v|,1)\) for real \(v\).
With \(\sqrt d\le1\), (MLS1)–(MLS3) therefore force the
retained part of \(E\) to have mass at most \(5\cdot10^{-6}\).
The omitted part has mass at most
\(e^{-25/2}+2\phi(0)10^{-5}<1.2\cdot10^{-5}\).
Each separator thus misassigns mass less than
\(1.7\cdot10^{-5}\).

For a given label the two oriented half-planes would
intersect in a sector of angle \(\pi/3\) if their choices
had opposite signs relative to the reference orientation.
Its mass \(1/6\) would be too small to contain that label
except for the two bounded separator errors. Thus the
orientations agree across all three lines. The Gaussian
mismatch to the corresponding reference simplex is at most
the sum of the three errors, less than \(5.1\cdot10^{-5}\).
The [directed \(1/2500\) maximizer basin](THREE_CELL_LARGER_WINNER_BASIN.md)
on the band proves the assertion. This sufficient condition
uses three full trace norms. A small trace at just a single
point on each line gives no such norm bound.
