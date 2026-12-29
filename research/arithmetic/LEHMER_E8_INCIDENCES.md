# The elliptic branch inside the E8 shell

Write \(Q(z)=(z,z)/2\) and \(X_n=\{z\in E_8:Q(z)=n\}\).
The [split branch count](LEHMER_TANGENT_DIRECTIONS.md#a-subset-of-one-exceptional-direction)
occurs on a block of the shell. Its incidences across **all** the
\(D_4\oplus D_4\) splittings in the Weyl orbit account for just two
types of vectors when \(p\equiv3\bmod4\). Even the labelled
intersections of arbitrarily many such branch subsets are determined
by the original count. There is more information on a different
part of the same splitting, where the second block vanishes.

Here are the additional measurements. Put
\(D_4=\{x\in\mathbb Z^4:\sum x_i\equiv0\bmod2\}\). For
\(z_1=x_1+i x_2,\ z_2=x_3+i x_4\), use
\[
 P_6=\operatorname{Re}(z_1^4)(|z_1|^2-5|z_2|^2),\qquad
 P_8=\operatorname{Re}(z_1^8).
\]
On \(X_n\cap(D_4\oplus0)\) take the sums
\[
 C_n=-\frac1{96}\sum_{Q(x)=n} P_6(x),\qquad
 D_n=\frac1{80}\sum_{Q(x)=n} P_8(x),\qquad x\in D_4.
\]
Use the notation of [B1–B4](LEHMER_BRANCH_PRECISION.md). For primes
\(p\equiv-1\bmod 2^{14}\), write
\[
 u=(p+1)/2^{14},\quad v=K_p/128,\quad t=\tau(p)/2^{14},
 \qquad c_p=C_p/2^{13},\quad d_p=D_p/2^{13}.
\]
The appearance of \(\tau\) agrees with the intersection normalization
by [the genus-six comparison (5)](LEHMER_ELLIPTIC_CYCLES.md#the-exact-cancellation-to-exclude).

**Theorem E1 (Fourteen bits from the branch and two angular moments).**
All five numbers are integers, and
\[
 \boxed{\quad 4t\equiv372u-144v-605p\,c_p+137d_p\pmod{65536}.\quad}        \tag{1}
\]
Thus the right side is divisible by four and determines \(t\bmod2^{14}\).
On the progression \(-1\bmod 691\cdot 2^{14}\), this rules out
a further \(63/64\) of the primes passing B1, in relative natural
density. The surviving fraction of the progression is \(1/16384\).

**Theorem E2 (Limit of the three measurements).**
In any fixed reduced prime progression refining \(-1\bmod2^{14}\),
impose any fixed dyadic residues on \(v,c_p,d_p\). If the resulting
set has positive density, the bits of \(t\) after its first fourteen
are uniform. Precisely, for each \(j\ge1\), the integer
\(\lfloor t/2^{14}\rfloor\bmod 2^j\) takes each value with relative
natural density \(2^{-j}\) in that set. One may also prescribe the
first fourteen bits compatibly. This allows arbitrarily high *fixed*
precision in the inputs. It gives no assertion about exact zeros.

The proof below separates the geometric obstruction from the arithmetic
one. The two angular sums are unchanged when a Weyl isometry transports
the splitting and the coordinate frame together. They use actual coordinates within
one block. Neither the design hypothesis nor a count of the branch
incidences alone supplies their values.

## The two residue types

Realize \(E_8\) by diagonal glue in \((D_4^*)^2\). The dual consists
of integral and all-half-integral vectors. Its four classes modulo
\(D_4\) have representatives \(0,e_1,h,h-e_1\) with
\(h=(1,1,1,1)/2\). Each nonzero class has odd squared lengths
and eight unit vectors. This construction is even and unimodular
by the glue norms and index four. Simultaneous triality permutes
the three nonzero classes. Indeed a sign change in both blocks is
in the Weyl group by the two roots \((e_1,\pm e_1)\), and reflection
in \(h\) in each block is the product for \((h,\pm h)\). These
transpositions generate the permutations.

For a splitting \(A,B\), the zero glue term with \(Q(x)=a,Q(y)=b\)
has size \(r(a)r(b)\), where
\[
 r(0)=1,\qquad r(a)=24\sigma_1(a_{\rm odd})\quad(a>0).
\]
This follows from [Jacobi's formula (1.1)](https://web.maths.unsw.edu.au/~mikeh/webpapers/paper18.pdf)
at \(2a\), since even squared length enforces even coordinate sum.
In each other glue term the squared lengths are odd, say \(s,t'\)
of sum \(2n\), with multiplicity \(64\sigma_1(s)\sigma_1(t')\)
by the integral odd class and triality. The branch subset of \(X_p\)
has \(x\in A,y\in B,\ Q(x)\) odd and \(Q(y)=4b\) for \(b\) odd.
Its cardinality is \(576g_p=72K_p\) by D2, (6). This is an equality
of counts with the specified multiplicity.

**Proposition E3 (Incidence and joint counts).**
For \(p\equiv3\bmod4\) and \(z\in X_p\), there is a unique root
pair \(\{\pm r\}\) with \(z=r+2w,\ w\in E_8\). The invariant
\(\epsilon=Q(w)\bmod2\) is independent of the sign.
There are 1575 unordered splittings in the Weyl orbit. Exactly 315
have zero glue for \(z\). Orient these with the odd block first.
The valuation of the other half-norm has the following distribution,
with infinity included in the last column.

| \(\epsilon\) | Number of vectors | 1 | 2 | at least 3 |
|---|---:|---:|---:|---:|
| 0 | \(2160K_p\) | 210 | 105 | 0 |
| 1 | \(240(1+p^3)-2160K_p\) | 270 | 0 | 45 |

Each labelled pattern of glue classes and the three valuation
categories is a union of residue classes modulo \(4E_8\) on this
shell. Each residue of type zero has \(K_p/4\) vectors. Each of type
one has \((1+p^3-9K_p)/28\). Thus every joint cell count is obtained
by multiplying these two numbers by the respective numbers of
residues in the cell and adding. The assertion includes all
intersections of branch subsets, without any restriction on how the
splittings meet.

### The finite orthogonal geometry

Let \(V=E_8/2E_8\) with quadratic form \(Q\bmod2\) and nondegenerate
polar form \((\, ,\,)\). For \(L=A\oplus B\) the image \(L/2E_8\)
is \(U^\perp\) for the totally singular plane
\(U=2L^*/2E_8\). Indeed \(2D_4^*\subset D_4\) has even half-norms
and the dimensions follow from the indices. The quotient
\(U^\perp/U\) is the sum of two anisotropic planes \(D_4/2D_4^*\).
For the latter assertion the four classes are the all-equal
coordinate parities and the three partitions into pairs given by
two odd coordinates up to complementation. Precisely the last three
have odd half-norm. Hence \(U^\perp\) has \(4\cdot6=24\) nonsingular
vectors. Off \(U^\perp\) exactly half are nonsingular by translating
by an element of \(U\) with pairing one. This gives 120 in total.
The 240 roots (48 in \(L\) and 64 per other class) therefore
represent them each up to sign. Indeed two roots congruent modulo
two that are distinct must have squared distance at least eight.

Root reflections induce the transvections
\(v\mapsto v+(v,a)a\) for every nonsingular \(a\).
They act transitively on nonzero singular vectors. For two with
pairing one use their sum as \(a\). For distinct ones with pairing
zero choose a vector pairing to one with each, adjusting its norm
by adding the first if needed. The same argument in the quotient
of a singular perpendicular space by its singular line proves
transitivity on singular planes, since the quotient transvections
lift fixing the line. There are \(135\cdot70/6=1575\) such planes.
In fact 64 singular vectors pair to one with a given singular
nonzero vector, by translation by it. This leaves 70 singular
partners after excluding zero and the vector itself. A plane
recovers \(L\) by inverse image of its perpendicular space, and the
two blocks from the connected components of its roots under
nonorthogonality. This proves the splitting count.

Transvections also act transitively on nonsingular vectors, by the
same sum argument. A required nonsingular intermediate vector with
two given independent pairings exists since the affine solution
space has dimension six. The quadratic form cannot be constant
on an affine subspace of dimension greater than four, as its
direction space would be totally isotropic for the polar form.
Consequently 315 splittings contain a given root pair by counting
their 24 pairs each.

For \(z=r+2w\) we have \((r,w)=1\bmod2\) by \(p\bmod4\). Changing
the sign of \(r\) adds \(r\) to \(w\), preserving \(\epsilon\).
For a fixed signed root the classes of \(w\) in \(V\) with this
pairing number 72 singular and 56 nonsingular. In \(r^\perp\)
translation by \(r\) switches the norms, accounting for 64 of each
there. The stabilizer of the root pair is transitive on each of
the two sets of partners in \(V\). For partners pairing to one
use the transvection in their sum, perpendicular to \(r\). For
distinct partners pairing to zero, they and \(r\) are independent.
An intermediate partner of the required norm pairing to one with
all three exists by the dimension-five argument above. To fix
the signed root one must allow the change \(w\mapsto w+r\) if
the root sign changes. In fact one can correct the isometry by
central negation, which fixes \(V\) pointwise and belongs to the
Weyl group by the eight orthogonal roots \(e_{2j-1}\pm e_{2j}\)
in the eight coordinates. This proves transitivity on the
\(120\cdot72\) and \(120\cdot56\) classes of \(z\bmod4E_8\).

For zero glue, equivalently \(r\in L\), take \(r\) in the first
block. Then \(y=2w_B\). If \(w\notin L\), \(Q(y)\) has valuation
one. In \(L\), the pairing forces \(Q(w_A)\) odd by the anisotropic
plane description. Thus \(Q(w_B)\) is odd exactly for \(\epsilon=0\).
For a fixed splitting containing the pair, there are \(8\cdot12/4=24\)
partners of type zero in \(L/2E_8\) and \(8\cdot4/4=8\) of type one
there. This counts in \(L/2L\) first, with eight first-block choices
from the pairing and with the fourfold quotient preserving both
norm parities. Transitivity now gives \(315\cdot24/72=105\) and
\(315\cdot8/56=45\). Counting oriented branch incidences gives
\(3150\cdot72K_p/105=2160K_p\) vectors of type zero.
For instance at seven, \(K_7=32\), so the two totals are
69120 and 13440. The full size used in the table follows below. In each residue class the
description works simultaneously for every splitting, proving E3.

## What the design would require

For the modular input use the even-lattice weighted theta theorem
as stated in [Hirao–Nozaki–Tasaka, §7 and Proposition 7.1](https://arxiv.org/pdf/2303.09000).
With \(q=e^{2\pi i z}\) a harmonic of positive degree \(j\) gives
a cusp form of weight half the rank plus \(j\), at level one for
\(E_8\) and level two for \(D_4\) and its orthogonal double. In the
last two cases \(\Gamma_1(2)=\Gamma_0(2)\), and the dual norm
description above gives level two. In degree zero the \(E_8\)
series is \(E_4\) by the constant term and level-one valence, so
\(|X_n|=240\sigma_3(n)\). Use [Stein, Theorems 2.10, 5.8 and 9.18](https://www.wstein.org/msri06/refs/stein-book-on-modular-forms.pdf)
for valence, Eisenstein series and Sturm, with the level-two cusp
order argument of B1.

For \(a=Q(x), b=Q(y), n=a+b\) put
\[
 H=n^4-14n^2ab+42a^2b^2
   =\big(21(a-b)^4-14n^2(a-b)^2+n^4\big)/8 .
\]
This is harmonic by applying \(2a\partial_a^2+4\partial_a\) and
its \(b\) counterpart and adding. Its sum on \(X_n\) is \(72\tau(n)\)
by weight twelve, since the first coefficient is \(48+192/8\).
All lower positive harmonic sums vanish by the level-one cusp
dimensions and antipodality. All degree-eight harmonic sums are
multiples of \(\tau(n)\). This recovers the criterion of Venkov,
de la Harpe and Pache in [Bannai–Miezaki, Proposition 1.2](https://arxiv.org/pdf/0812.4643)
by harmonic decomposition on a sphere. In particular the normalized
fourth moment of \((a-b)/n\) must be \(3/35\), using the second
moment \(1/5\) from the spherical density proportional to \(1-s^2\)
on \([-1,1]\) for this difference (the two blocks have dimension four).

Even taking each glue term separately gives no further obstruction
from this harmonic at odd indices. Its series for \(L\) is in
\(S_{12}(\Gamma_0(2))\), spanned by \(\Delta(q),\Delta(q^2)\).
Indeed the cusp order sum bound is three, so vanishing of the first
two coefficients leaves no nonzero cusp form. The first coefficient
is 48. Hence the four sums at odd \(n\) are \(48,8,8,8\) times
\(\tau(n)\), by triality. In particular at odd primes
\[
 \tau(p)=p^4(p+1)+24\!\!\sum_{\substack{0<b<p\\2\mid b}}
   \sigma_1(p-b)\sigma_1(b_{\rm odd})H(p-b,b).                    \tag{2}
\]
Here the notation \(H(a,b)\) uses half-norms. Pair the two orientations
and retain the even second half-norm, treating zero separately.
The branch is the part with \(v_2(b)=2\) before weighting.
At seven the even half-norms are 0, 2, 4 and 6. The four terms give
\(8\cdot7^4+24(6\cdot(-259)+4\cdot217+4\cdot(-203))=-16744\).

## Four traces at two

The polynomials \(P_6,P_8\) are harmonic. For \(P_6\) the two
Laplacian terms have coefficients 20 and \(-5\cdot4\).
On the roots the four vectors in the first coordinate plane
contribute \(-32,64\) and the sixteen mixed vectors \(-64,16\)
respectively. This explains the normalizations. The two theta
series \(C,D\) are the normalized newforms of weights 8 and 10
at level two. In each weight a form vanishing twice at infinity
and once at zero would exceed the cusp order bound \(k/4\), and
there is no level-one cusp form. More explicitly, in the notation
of [D2](LEHMER_TANGENT_DIRECTIONS.md#integral-congruences-for-the-common-count)
and B1,
\[
 f=(E_4(q)-E_4(q^2))/240,\quad A=2E_2(q^2)-E_2(q),\qquad
 C=f(E_4(q^2)-16f),\quad D=AC .
\]
Indeed the second factor of \(C\) has zero constant at zero by
the level-one transformation of \(E_4\), and \(f\) vanishes at
infinity. This also proves integrality. The degree-six connection
with the weight-eight newform appears already in Hirao–Nozaki–Tasaka,
§§7–8. Here both weights will be needed.

Use the four representations for \(h,C,D,\Delta\), in this order,
where \(h\) is the branch form of B1. By
[Edixhoven, Theorem 1](https://math.uni.lu/nt/summerschool2018/bas.pdf)
their arithmetic Frobenius traces are the prime coefficients, with
determinants \(\chi^{k-1}\) for the cyclotomic character \(\chi\),
unramified outside two. We use
[Serre, §1, (1.4) and Proposition 1](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf)
on finite quotients. The joint image including \(\chi\) is pro-2.
For the two extra forms the traces at odd primes are even since
both series reduce to \(f\) modulo two and \(1+p^3\) is even.
The stable-lattice and quadratic-character argument of B1 therefore
applies unchanged. In detail the residual matrices all have trace
zero by Chebotarev, hence order dividing two. Congruence kernels
are pro-2. Complex conjugation \(c\) and a Frobenius \(X\) at three
generate topologically because any proper image in a finite 2-group
lies in an index-two subgroup, whereas \(-1,3\) detect every
quadratic character unramified outside two. As in B1 the kernel
of \(\chi\) is topologically generated by \(J_i=cX^icX^{-i}\)
for \(i\ge1\). The closed subgroup they generate is normal by
\(cJ_ic=J_i^{-1}, XJ_iX^{-1}=J_1^{-1}J_{i+1}\) and continuity
of powers. The abelian quotient maps isomorphically to
\(\langle-1\rangle\times 3^{\mathbb Z_2}\).

### Parameters of the four representations

In each representation let \(T=\operatorname{tr}X,\ M=3^{k-1}\),
\(s=\operatorname{tr}(cX)\), and use
\[
 \kappa=(T^2-s^2)/4-M,\qquad
 \alpha=T^2/M,\quad \beta=\kappa/M,\quad \gamma=2\beta,\quad
 r=v_2(\beta).
\]
Here and below matrix letters refer to a single component when
they occur in a formula for all four. We need the following data.

| Weight | \(T\) | \(\alpha\bmod 1024\) | \(r\) |
|---:|---:|---:|---:|
| 4 | \(-4\) | 304 | 6 |
| 8 | 12 | 944 | 8 |
| 10 | \(-156\) | 432 | 8 |
| 12 | 252 | 816 | 9 |

The outer rows use B1. In the middle rows \(s\equiv1-M\bmod512\)
since \(\chi(cX)=-3\equiv5\bmod8\). In fact on \(n\equiv5\bmod8\)
the coefficients of \(C,D\) agree modulo 512 with
\(\sigma_7(n),\sigma_9(n)\) respectively. Project the differences
with the corresponding Eisenstein series scaled to first coefficient
one, using D2's translation proof. Constants drop out. At level 64
the bounds are 64 and 80. The common residues starting at 5 with
step 8 are
\[
\begin{array}{c|rrrrrrrrrr}
 8&302&358&416&342&270&486&510&310\\
 10&358&430&32&62&134&238&278&350&96&96
\end{array}
\]
and successive division by two proves the assertion by Sturm.
Use Chebotarev and substitute in \(\kappa\), giving
\(\beta\equiv256\bmod512\) in both cases. In all four \(v_2(s)=1\).

Write \(c=\operatorname{diag}(1,-1)\) in the eigenbasis and
rescale so \(X\) has off-diagonal entries \(1,\kappa\), possible
as \(\kappa\ne0\). Its diagonal entries \((T\pm s)/2\) are odd.
Use B1's basis \(I,P,Q,R\) in the matrix algebra (here \(Q\)
denotes a matrix). In detail,
\[
 J_i=x_i I+P_i,\quad x_i=1+\gamma b_i^2/M^{i-1},\quad
 b_0=0,\ b_1=1,\ b_{i+1}=T b_i-M b_{i-1},
\]
\[
 P=P_1,\quad Q=P_2,\quad L=\operatorname{tr}(cPQ)=-4\kappa sT/M^2,
 \quad R=(PQ-QP)/2=(L/2)c .
\]
In particular \(v_2(L)=r+5\). For any finite word \(S\) in the
generators and inverses write
\(S=xI+yP+zQ+wR\). All four coordinates are evaluations of common
integer polynomials in \(\alpha,\gamma\), with \(x-1\) divisible
by \(\gamma\). To see this, \(P_i=y_iP+z_iQ\) with
\(y_i=d_{i2},z_i=d_{1i}\) by B1, (3), where
\[
 d_{ij}=b_i b_j b_{j-i}/(T M^{j-2})\quad(i<j)
\]
is extended by skew symmetry. Homogeneity and the even index
among \(i,j,j-i\) give polynomials in \(\alpha\), as for
\(b_i^2/M^{i-1}\). Inverses change the sign of \(P_i\).
The multiplication table is
\[
 P^2=\lambda I,\quad Q^2=\mu I,\quad PQ=\nu I+R,\quad QP=\nu I-R,
 \qquad
 \lambda=2\gamma+\gamma^2,\quad
 \mu=2\gamma\alpha+\gamma^2\alpha^2,\quad
 \nu=\gamma\alpha(1+\gamma).
\]
The remaining entries follow from \(R=PQ-\nu I\), in particular
\(RP=\nu P-\lambda Q,\ RQ=\mu P-\nu Q,\ R^2=(\nu^2-\lambda\mu)I\).

We will need a parity fact about the coefficient of \(\gamma\)
at \(\alpha=0\). For \(x\) it is \(y(0,0)\bmod2\). For \(w\)
it is **even**. Indeed put \(\alpha=0\) and work modulo
\((2,\gamma^2)\). The scalar factors are \(1+\gamma y_i\) since
\(b_i^2/M^{i-1}\) and \(y_i\) have parity \(i\). All three of
\(\lambda,\mu,\nu\) vanish. In the \(R\) coordinate the coefficient
of \(\gamma\) comes in triples of positions, each contributing
\(y_i d_{jl}+y_j d_{li}+y_l d_{ij}=0\) by the two-dimensional
determinant identity. This is the cancellation used in B3.

## The lattice of possible traces

Let \(\mathcal L\subset\mathbb Z_2^4\) be generated by the four
evaluation vectors
\[
                1,\quad \alpha,\quad \alpha^2,\quad 2\gamma       \tag{3}
\]
in weight order \(4,8,10,12\). The parameters are those of the
actual representations. Only their low bits enter the index calculation.

**Lemma E4 (Evaluation lattice).**
The index of \(\mathcal L\) is \(2^{31}\), and its projection onto
the first three coordinates has index \(2^{17}\). For an integral
polynomial \(F(\alpha,\gamma)\) whose coefficient of the monomial
\(\gamma\) is even, its evaluation belongs to \(\mathcal L\). Its
coordinates modulo \(2\mathcal L\) are the coefficients of
\(1,\alpha,\alpha^2\) modulo two and half the coefficient of
\(\gamma\) modulo two.

For the determinant replace \(\alpha\) by
\(a=\alpha-\alpha_{12}\) and \(\gamma\) by
\(g=\gamma-\gamma_{12}\). Eliminate the constant with row 12.
Use rows \(8,4,10-8\) and columns \(a,2g,a^2\).
Their valuations are
\[
 \begin{pmatrix}
 7&10&14\\
 9&8&18\\
 9&\ge11&\ge17
 \end{pmatrix}.
\]
In the last entry use \(a_{10}-a_8\) of valuation nine and
\(a_{10}+a_8\) divisible by \(2^8\). The unique lowest determinant
term has valuation \(14+8+9=31\). For the projection eliminate
the constant with row 8. In the remaining rows \(4-8,10-8\) the
columns \(a,2g\) have valuations \((7,8),(9,\ge11)\) and the
square column is divisible by \(2^{14}\). This gives index
\(2^{17}\) by the minors.

A useful sufficient condition for \(e\in2\mathcal L\) is
\[
 v_2(e_4)\ge14,\quad v_2(e_8),v_2(e_{12})\ge15,\quad
 v_2(e_{10}-e_8)\ge17 .                                         \tag{4}
\]
After eliminating the constant as above, elimination with the
first pivot of valuation seven leaves right sides of valuations
at least 14 and 17. The second pivot has valuation eight, with
last-row entry of valuation at least eleven. Thus the last right
side still has valuation at least 17 and the last pivot has
valuation 16. All solution coefficients are even.
For the polynomial assertion the remaining monomials are multiples
of \(\alpha^3,\alpha\gamma,\gamma^2\). The square \(\gamma^2\)
and its multiples satisfy (4) directly. For mixed terms first
expand around \(\alpha_{12}\). The terms containing \(a\gamma\)
satisfy (4) since \(v_2(\gamma_{10}-\gamma_8)\ge10\), and the
constant-in-\(a\) coefficient of \(\gamma\) from a mixed term is
a multiple of \(16\). Similarly pure powers of degree at least
three give even coefficients through degree two in \(a\), and
\(a^3\) and higher satisfy (4). The change back to \(\alpha\)
is integral. This proves E4.

### Removing the cyclotomic term

Write a joint element with \(\chi\equiv-1\bmod2^{14}\) as
\(cX^{2m}S\) with \(m\in 2^{11}\mathbb Z_2\) and \(S\in\ker\chi\),
using the unit group decomposition in B1. Set
\(q_*=3^{2m}=-\chi,\ \sqrt{q_*}=3^m,\ u=(1-q_*)/2^{14}\).
Define the trace vector by
\[
 Z_k=\frac{\operatorname{tr}_k(cX^{2m}S)}
               {2^{r_k+5} q_*^{(k-2)/2}},\qquad
 \ell_k=L_k/2^{r_k+5}.
\]
Each \(\ell_k\) is a unit. We show for a fixed integral vector \(b\)
that
\[
                  Z\ \in\ u b+\operatorname{diag}(\ell_k)\mathcal L . \tag{5}
\]
More precisely, for fixed \(\chi\), the variable part after dividing
out \(\ell_k\) agrees with \(w\) modulo \(2\mathcal L\), with control
of its increments at every higher power.

Take nonnegative integer \(m\) first. Let \(B_0=0,B_1=1\),
\(B_{j+1}=(\alpha-2)B_j-B_{j-1}\), and
\(A_m=\operatorname{tr}(X^{2m}/M^m)/2\).
Then \(B_m=b_{2m}/(M^{m-1}T)\) by Cayley–Hamilton for \(X^2/M\).
Direct multiplication gives
\[
 \frac{Z_k}{\ell_k}
 =\sqrt{q_*}\left[
 -\frac{B_m}{4\beta}
 + A_m w
 -\frac{B_m}{2}\left(\frac{x-1}{\gamma}+y+\alpha z\right)
 \right]_k .                                                     \tag{6}
\]
Indeed \(\operatorname{tr}(cX^{2m})=s b_{2m}\) and
\(\operatorname{tr}(cX^{2m}P_i)=s b_{2m}(x_i-1)\) from the
off-diagonal entries in B1, while \(R=(L/2)c\).

Here \(X^2/M\equiv-I\bmod4\) and repeated squaring gives
\(X^{2m}/M^m\equiv I\bmod2^{13}\). Determinant one implies
\(A_m\equiv1\bmod2^{25}\). Also \(B_m\) lies in
\(2^{11}\mathbb Z[\alpha/2]\), by eleven doublings using
\(B_{2j}=2A_j B_j\), where \(A_j\) is integral as a polynomial
in \(\alpha/2\) by the same trace recurrence. Consequently
\(B_m/2\) times any integral polynomial in \(\alpha,\gamma\)
evaluates into \(2\mathcal L\). Its value in weight twelve times
the constant vector lies there, and after subtraction the remaining
entries satisfy (4) by the parameter differences, of valuation at
least six in \(\alpha/2,\gamma\), and at least eight between 10
and 8. The term \((A_m-1)w\) also satisfies (4).

For the first term put \(m_0=2^{11}, m=j m_0\) and use subscripts
zero on \(q_*,u\) for the values at \(m_0\), so \(u_0\) is odd.
The power recurrence gives
\(B_m=B_{m_0}(j+O(2^{26}))\) since the recurrence parameter for
the \(j\)-th power is \(2A_{m_0}\equiv2\bmod2^{26}\).
Here \(O(2^a)\) denotes divisibility by \(2^a\). Also
\[
 u/u_0=\sum_{i=0}^{j-1}q_0^i
       \equiv j(\sqrt{q_0})^{j-1}\pmod{2^{26}}
\]
by expansion in \(\sqrt{q_0}-1\), divisible by \(2^{13}\), with
linear coefficient \(j(j-1)\) on both sides. Since
\(v_2(B_{m_0})\ge11\ge v_2(4\beta)\), the constant term of (6)
equals \(u b_k/\ell_k\) modulo \(2^{26}\), with
\(b_k=-\ell_k\sqrt{q_0}B_{m_0}/(4\beta u_0)\). This proves (5)
by E4 and passage to the closure. In particular the normalized
traces are integral.

## Calibration of the congruence

At a prime write \(Z=(H',C',D',T')\). B1, (2) gives
\[
 H'=\frac{128g_p-1-p^3}{7\cdot 2^{11}(-p)},\quad
 C'=c_p/(-p)^3,\quad D'=d_p/(-p)^4,\quad T'=t/(-p)^5 .
\]
Thus \(v\equiv 7H'+24u\bmod 2^{12}\), since \(g_p=16v\) and
\((1+p^3)/2^{11}\equiv24u\bmod2^{12}\).
Modulo \(2^{16}\) we have \(C'\equiv-pc_p,\ D'\equiv d_p\)
and \(4T'\equiv4t\).

The [integer checker](check_lehmer_e8.cpp) gives these residues
modulo \(2^{16}\), using (2) for the last column.

| \(p\) | \(u\) | \(H'\) | \(C'\) | \(D'\) | \(T'\) |
|---:|---:|---:|---:|---:|---:|
| 81919 | 5 | 47823 | 2665 | 53551 | 28736 |
| 131071 | 8 | 24640 | 17776 | 16784 | 46296 |
| 245759 | 15 | 29173 | 9059 | 58789 | 34616 |
| 671743 | 41 | 5874 | 64608 | 12048 | 5609 |

The four rows in the columns \(u,H',C',D'\) have determinant
of valuation 17, computed before truncation. By (5) they belong
to the lattice obtained by adjoining the free \(u\) coordinate
and translating the projected lattice by \(u(b_4,b_8,b_{10})\),
with diagonal unit scalings. Its index is \(2^{17}\) by E4.
The rows therefore span it over \(\mathbb Z_2\). The kernel in
the last coordinate of the full lattice with \(u\) adjoined is
\(2^{14}\mathbb Z_2\), by the ratio of indices in E4. On all four
rows one checks
\[
 4T'\equiv372u-144(7H'+24u)+605C'+137D'\pmod{2^{16}}.
\]
Every other row differs from an integral 2-adic combination by a
kernel element killed by four modulo \(2^{16}\). This proves (1).
For example at 81919 the old test gives \(t\equiv64\bmod256\),
and the enlarged test gives \(t\equiv12352\bmod16384\).
The proportions in E1 follow from [B2](LEHMER_BRANCH_PRECISION.md)
with \(k=14\) after partitioning into classes modulo \(2^{22}\cdot691\).
Exactly one of the 64 lifts of zero modulo 256 is zero modulo 16384.

## All higher bits

We prove equality of distributions in (5) for each fixed cyclotomic
value, using normalized Haar measure on the coset of \(\ker\chi\).
The key is to vary four binary coordinates by right multiplication.
Use their order \(1,\alpha,\alpha^2,2\gamma\) from (3).

**Lemma E5 (Four independent changes).**
For every \(j\ge0\), right multiplication of \(S\) by the
\(2^j\)-th powers of the following words preserves \(Z\) modulo
\(2^j\operatorname{diag}(\ell_k)\mathcal L\).
After division of the change by \(2^j\operatorname{diag}(\ell_k)\),
its first nonzero coordinate modulo \(2\mathcal L\) is respectively
the first, second, third and fourth, for every starting \(S\).
\[
 J_1J_2J_3,\quad J_1J_4J_5,\quad J_1J_2J_3J_4J_5J_6J_7,\quad
 N=[J_1,J_2][J_1,J_3],\qquad [A,B]=ABA^{-1}B^{-1}.                \tag{7}
\]

First take a finite word \(S\) and one word \(U\) of (7). Subscripts
on coordinates now indicate words. In each case \(y_U,z_U\) vanish
at the origin modulo two, as is also seen below. Write
\[
 U^{2^j}=x^{(j)}I+2^j h_j(U-x_U I),\qquad
 h_j=\prod_{l=0}^{j-1}x^{(l)},\quad x^{(0)}=x_U .
\]
Indeed these matrices have determinant one, so
\(x^{(l+1)}=2(x^{(l)})^2-1\). In particular
\(F_j=(x^{(j)}-1)/2^j\) is an integral polynomial divisible by
\(\gamma\), since \(F_{j+1}=F_j(x^{(j)}+1)\).
The change of \(w\) divided by \(2^j\) is
\[
 F_j w_S+h_j(x_S w_U+y_S z_U-z_S y_U).                            \tag{8}
\]
Its coefficient of \(\gamma\) is even. For \(j=0\) this follows
from the parity fact for \(SU,S\), and the linear coefficient of
\(x_U\) in \(\gamma\) at \(\alpha=0\) is even by \(y_U(0,0)\).
The latter property passes to \(F_j,h_j\), proving the claim
for every \(j\). Likewise the divided changes of \(x,y,z\)
are integral polynomials with the first divisible by \(\gamma\),
by the product table. Hence by (6) and (4) the change in E5
modulo \(2\mathcal L\) is exactly the evaluation of (8).
The odd common factor \(\sqrt{q_*}\) has no effect on this residue.

At \(\gamma=0\) we have \(F_j=0,h_j=1,x_S=1\).
Work over \(\mathbb F_2[\alpha]/(\alpha^3)\). In multiplication
\(y,z,w+yz\) are additive by the product table. The recurrence for
\(d_{ij}\) gives the generator data
\[
\begin{array}{c|ccc}
 i & y_i & z_i & y_i z_i\\ \hline
 1&1&0&0\\
 2&0&1&0\\
 3&1+\alpha&1+\alpha&1+\alpha^2\\
 4&\alpha^2&\alpha+\alpha^2&0\\
 5&1&\alpha+\alpha^2&\alpha+\alpha^2\\
 6&\alpha^2&1+\alpha&\alpha^2\\
 7&1+\alpha&1&1+\alpha
\end{array}
\]
Thus for the first three words the pairs \((y_U,z_U)\) are
\((\alpha,\alpha),(\alpha^2,0),(0,0)\) and \(w_U\) has leading
term \(1,\alpha,\alpha^2\) respectively. The other terms in (8)
cannot change the indicated leading term. All three coordinates
vanish in this ring for \(N\).

For its fourth coordinate set \(\alpha=0\) and work modulo
\(\gamma^2\) over the integers. Here
\(J_1=xI+P,J_2=I+Q,J_3=xI+P-Q\), with \(x=1+\gamma\),
\(\mu=\nu=0,\lambda=2\gamma\). Multiplying the commutator
differences \(2R,-2R\) on the right by the respective inverse
pairs gives
\[
 [J_1,J_2]=I+2xR+2\lambda Q,\qquad
 [J_1,J_3]=I-2(x^2+\lambda)R-4x\lambda Q .
\]
Consequently \(x_N=1,\ y_N=0,\ z_N=-4\gamma,\ w_N=-6\gamma\)
in this quotient. The coefficient of \(\gamma\) in (8) is
\(2\bmod4\), independent of \(S,j\). This finishes E5 by E4,
density of words and continuity.

### Distribution and its scope

For a fixed cyclotomic value the four multiplications are
measure-preserving bijections of the kernel. At depth \(j\) fix
the earlier digits, then prescribe the four coordinates of the
next digit successively. E5 pairs the two choices at each step
without altering any earlier choice. Starting with (5) this proves
uniformity on every quotient by \(2^j\mathcal L\) after removing
the diagonal units. Thus \(Z\) is uniform on the entire coset (5).

Translation in the last coordinate by any multiple of \(2^{14}\)
preserves this measure while fixing all three other traces, by E4.
This gives the same invariance for \(t=q_*^5 T'\), since the factor
is a unit. The branch measurement \(v\) is recovered from \(H'\)
and \(\chi\) by the exact formula before the calibration table.
Hence the invariance holds for every finite residue condition of
E2. Integrate over the prescribed cyclotomic values (Haar measure
on a compact group averages Haar measure on the kernel over the
quotient, also seen by counting on finite quotients). All the
residue events are continuous finite-valued trace conditions, so
factor through finite quotients and are conjugacy invariant. As
in B2 the odd cyclotomic field is disjoint from each finite joint
image field, since an intersection would otherwise contain a
quadratic field unramified at every finite prime. Chebotarev now
gives E2. In particular even knowledge of all the labelled counts
in E3 at fixed dyadic precisions adds no further bits, since their
formulas require only fixed additional precision on \(p,K_p\).

## Checks and the remaining inequality

Run from the repository root with a C++17 compiler.

~~~sh
mkdir -p .scratch
g++ -std=c++17 -O3 -Wall -Wextra -pedantic research/arithmetic/check_lehmer_e8.cpp -o .scratch/check_lehmer_e8
.scratch/check_lehmer_e8
~~~

For each pair of integer coordinates the checker groups the count
and the real fourth and eighth powers by squared length. It scans
nonnegative ordered pairs, with a sign factor two per nonzero
entry since each real power is even in each coordinate. Combining
complementary lengths \(i,2p-i\) gives the two angular sums,
with factor \(i-5(2p-i)\) on the fourth power. The divisor sieve
adds each odd divisor to all its multiples. It gives \(g_p\)
and (2) directly. Unsigned arithmetic is modulo \(2^{64}\).
Division by a power of two checks the low bits and discards that
many bits of precision. Odd denominators use modular inverses.
The greatest total loss in any one column is \(5+13=18\) bits,
leaving at least 46 for the determinant test modulo \(2^{18}\).

Internal runs with GCC 13.3.0 and Clang 18.1.3 (undefined behaviour
sanitizer) gave the four displayed rows and determinant
\(2^{17}\bmod 2^{18}\). The checker verifies primality by trial
division, the linear congruence, both Sturm tables, the angular
product expansions through 80 and (2) against D1 at odd indices
through 79. These are arithmetic checks. The incidence argument
and the four-representation image calculation require written review.

**Open question (uniform noncancellation).**
By [L2](LEHMER_ELLIPTIC_CYCLES.md) and
[S3](LEHMER_SUPERSINGULAR_INTERSECTIONS.md) followed by D2,
a possible prime zero lies in \(-1\bmod691\cdot2^{14}\).
On the primes there with the right side of (1) zero modulo 65536, can one
exclude
\[
 24\!\!\sum_{\substack{0<b<p\\2\mid b}}
   \sigma_1(p-b)\sigma_1(b_{\rm odd})H(p-b,b)=-p^4(p+1)?
\]
For example, incidences distinguishing individual even half-norms
inside the last column of E3 would require finer data than the
patterns counted there. E2 leaves open arguments using exact
sizes or new measurements. No uniform inequality or exclusion of
all prime 8-designs follows from these results.
