# Small Orevkov data and conditional bounds through twenty-five sheets

For the complex plane Orevkov maps of [Adachi I, Definition 1.1](sources/adachi-2612.00809v3.pdf),
the boundary theorem and numerical relations of I imply \(N\ge15\).
With the extra coordinate and inversion hypotheses
[below](#the-next-two-profiles) one gets [\(N\ge25\)](#the-new-counts)
using the [common partial degrees](OREVKOV_PARTIAL_DEGREES.md),
the rulings [at twenty-one](OREVKOV_TWENTY_ONE_RULINGS.md) and
[at twenty-four sheets](OREVKOV_TWENTY_FOUR_RULING.md) and
[the simple pole and differential](OREVKOV_SIMPLE_POLE_AND_DIFFERENTIAL.md).
The key steps are a strict determinant bound on the contracted affine
chain and [two pencil arguments](OREVKOV_TWO_SMALL_PENCILS.md).
We separate the integer calculation, the exclusions of marked
profiles and the geometric input needed to exhaust the class.

## Finite calculation

**Theorem (integer rows through 120).** There are 857 labeled
solutions of the following positive integer system with \(N\le120\).
Only \(\mathfrak S(1)\) occurs for \(N\le9\), two rows occur for
\(N=10\) and none for \(N=11\). The coprimality and minimum tests
below leave 501 rows. Deleting the rows \(\mathfrak S(e)\) from
these leaves 492. The three local tests below then leave 490.
Exactly one of the 490 has \(N\le11\).

Use I, Definition 5.17, Proposition 6.1(a), Lemma 6.2 and (6.2).
Write \(x=-d_\infty,\ t_1=\tilde d'_1,\ p_2=d'_2,\ L=d_\Lambda\),
\(t_j=\tilde d_j\) for \(j=D,2,Q\), and \(i_j=\iota_j\) for
\(j=D,Q,2,\Lambda\). In the checker the subscript L stands for
\(\Lambda\). In particular \(n\) here is the transverse index.
Require positivity of all displayed variables, \(d_R,d_D,d_2\ge2\),
\(N=n_1m_1\) and
\[
\begin{aligned}
 \gcd(d_D,d_R)&=\gcd(d_2,p_2)=1,& p_2+d_Q&=d_Rd_Dd_2,\\
 t_1+x t_Q&=L t_Dt_2,& x&=d_H+n,\\
 d_D&=i_Dt_D,& d_2&=i_2t_2,\\
 t_Q/d_Q&=n_1/m_2=n_2/i_Q,& L&=n_2/m=n/i_\Lambda,\\
 m_1&=k_Rd_R=i_D+k_Dd_D=i_Q+k_Q,& m_2&=i_2+k_2d_2,\\
 i_Q&=k_R+k_D,& i_\Lambda&=k_2+1,\\
 t_Dt_1/x&=n_1d_Rd_D/m_1,& t_2t_QL/t_1&=n_2d_Qd_2/m_2,\\
 m i_2t_1&=n_1,& m i_D i_2 x&=k_R .
\end{aligned}
\]
The two labels on the first twigs are retained even when an exchange
is possible. The claims concern this explicit system, including the
positivity and (6.2) conditions.

Here is the exhaustion argument for the [integer checker](verify_orevkov_boundary_data.py).

1. Since \(n=L(k_2+1)\ge2\), we have \(x\ge3\), hence
   \(3\le k_R\le60\). Loop over all \(d_R\ge2,n_1\ge1\)
   with \(n_1 k_R d_R\le120\). This fixes \(N,m_1\).
2. The product \(m i_2\) divides \(\gcd(n_1,k_R)\). Enumerate
   both factors by successive divisor lists, then all divisors
   \(i_D\) of \(k_R/(m i_2)\). Now \(t_1,x\) are known.
3. Choose \(d_D\) dividing \(m_1-i_D\), subject to \(i_D\mid d_D\),
   the lower bound and coprimality. This gives \(k_D,t_D,i_Q,k_Q\).
   Choose \(L\mid n_1i_Q/m\). The ratio in the fourth line gives
   \(n_2=mL,\ m_2=n_1 i_Q/n_2\).
4. Choose \(k_2\mid m_2-i_2\), which determines \(d_2,t_2,i_\Lambda\)
   and \(n,d_H\). A nonpositive dividend gives no choice.
   Finally \(t_Q=(L t_Dt_2-t_1)/x,\ d_Q=t_Q m_2/n_1\), and the
   first line gives \(p_2\). Reject failed divisions, signs or gcds.
   The checker verifies the original equations again on every output
   and checks for duplicates. Every choice is forced or ranges over
   the complete finite set just described.

Use the numerical tests in IV, Theorem 1.1 and Corollary 1.4.
Put \(a=(L-d_H t_2)/x\) and \(b=t_Dt_2a-t_Q\). All 857 values of
\(a\) are integral. The conditions
\(\gcd(t_2,a)=\gcd(t_D,b)=\gcd(d_H,n)=1\) fail respectively
156, 117 and 7 times, with 270 rows in their union.
Among the remaining 587, when \(t_1\in\{1,2\},\ x<t_D,\ L\ge2\),
require \(t_1\min(k_R,k_D)\ge\min(t_2,L)\).

| \(t_1\) | \(x<t_D\) | Also \(L\ge2\) | Removed by the minimum test |
|---|---:|---:|---:|
| 1 | 235 | 81 | 78 |
| 2 | 41 | 9 | 8 |

These counts agree with IV, Table 4. We apply only the stated
minimum test from the pencil argument. The checker compares entire
rows with [Adachi II, Definition 3.1](sources/adachi-2612.01005v1.pdf).
All nine indices \(1,2,4,5,7,8,10,11,13\) occur after the two tests.
Removing them gives \(587-86-9=492\). This subtraction does not
remove every multiple of nine. For instance there are other rows
of degree eighteen. The result is a count after specified filters,
with no realization assertion.

For a further comparison take the seven entries
\((N,n,d_H,d_R,d_D,p_2,d_2)\) in
[Adachi III, Corollary 3.3](sources/adachi-2612.01330v1.pdf).
Each listed pattern occurs exactly once in the original enumeration.

| Pattern | Among the 492 |
|---|---|
| \((16,5,3,2,3,5,3)\) | yes |
| \((21,5,2,3,2,7,4)\) | yes |
| \((22,10,1,2,3,3,2)\) | no, failed coprimality |

Thus deleting the three patterns leaves \(492-2=490\). In the
last row \(a=0,\ t_2=2\), so subtracting all three again would
double-count the exclusion at 22.

~~~sh
python3 research/jacobian/monodromy-theory/verify_orevkov_boundary_data.py
~~~

## The affine chain and the twigs

**Lemma (affine chain bound).** Suppose a smooth completion of a
complex plane Keller map has the affine boundary of (Sh1) in
[I, Definition 2.10](sources/adachi-2612.00809v3.pdf), with transverse
index \(n\ge2\). Then
\[
                        d_H<n,\qquad \gcd(d_H,n)=1.
\]
Only the smooth rational chain, its transverse attachment to the
dicritical and the map near it enter. This gives another argument
for the third gcd in IV, Theorem 1.1.

Use the minimal chain as in the
[affine description](OREVKOV_BOUNDARY_REDUCTION.md#the-affine-part).
Contracting a \((-1)\)-curve of the contracted tail preserves its
determinant by elimination at the diagonal entry one. The map
descends locally because its two regular functions there descend
under a point blow-down. An empty chain has determinant one.
Otherwise number its components \(H_1,\ldots,H_s\) from the
dicritical, with \(H_j^2=-b_j,\ b_j\ge2\).
Set \(\lambda_j=1+\operatorname{ord}_{H_j}(dP\wedge dQ)\).
**Each \(\lambda_j\ge2\)** because both regular functions restrict
to constants on the contracted curve, so their two differentials
are dependent there.

The canonical divisor of this form is supported on the boundary
by the Keller condition. The dicritical coefficient is \(n-1\)
by differentiating in a local normal parameter at a general point,
where the restriction is unramified. No polar component meets the
tail. Thus by adjunction \(K H_j=b_j-2\), or
\[
 b_j\lambda_j=\lambda_{j-1}+\lambda_{j+1},\qquad
 \lambda_0=n,\quad \lambda_{s+1}=1.
\]
Compare the label formula in [Adachi III, (4.1)](sources/adachi-2612.01330v1.pdf).
Let \(D_{-1}=0,D_0=1,D_j=b_jD_{j-1}-D_{j-2}\) be the initial
determinants. They strictly increase, consecutive terms are coprime
and substitution gives \(n=D_j\lambda_j-D_{j-1}\lambda_{j+1}\).
At \(j=s\) this gives \(n\ge2d_H-D_{s-1}>d_H\) and coprimality.

**Lemma (branch determinants).** For the full boundary shape of I
with the branch determinants of Proposition 6.1(c,d), the other two
gcd tests follow directly on the original tree.

Indeed its negative intersection matrix is unimodular. The boundary
curves freely generate the Picard group by localization and the units
of the affine plane, and the intersection form on a smooth rational
surface is unimodular by point blow-ups and blow-downs. Two different
branches at a vertex have coprime determinants. Otherwise over a
common prime field take a nonzero kernel vector on each branch and
extend both by zero. Their images under the full matrix are supported
at the common vertex, so some nonzero linear combination lies in
the full kernel. At the distinguished lift of \(L_2\), the branches
of determinants \(t_2,a\) give the first test by Proposition 6.1(d).
The branch toward the lift of \(L_1\) has determinant one by (c).
Within it, cut the edge from the lift of \(L_1\) toward the connector.
If the connector is nonempty, determinant expansion gives
\(1=u t_Q-t_D v\) for integers \(u,v\). Here \(u\) is the determinant
on the first side, \(v\) that of the connector minus its adjacent
vertex, and the other twigs at the first lift have product \(t_D\).
The two terms come from omitting the edge or using its transposition.
If the connector is empty then \(t_Q=1\). Hence
\(\gcd(t_D,b)=\gcd(t_D,t_Q)=1\) in either case. Compare I,
Remark 6.4 and IV, §3.2. These deductions use the actual branch
determinants, beyond the integer system alone.

## Overlap of the exclusions

Applying \(d_H<n\) and \(\gcd(d_H,n)=1\) alone leaves 581 of 857
rows. Starting after all three gcd tests, the strict inequality gives
the following counts.

| Other tests after the gcds | Before \(d_H<n\) | After \(d_H<n\) |
|---|---:|---:|
| None | 587 | 405 |
| Pencil minimum | 501 | 367 |
| Pencil minimum and series | 492 | 358 |
| Pencil minimum, series and three local patterns | 490 | 356 |

With no pencil or local test, remove the nine series rows from
405, then the single rows at 12 and 14 to obtain 394. With the
pencil test the row at 14 is already absent, so the additional
removal at 12 leaves 357, or 355 with the local patterns.
The checker compares the full tuples at 12 and 14 and verifies
that 13, 17 and 19 have no rows at all. Applying the degree cutoff
to the 355 before removing F would remove only E, leaving 354.
These are literal filters on the displayed integers.

## Implications for maps

**Corollary (conditional floor).** Assuming the boundary shape and
relations of Adachi I, every complex plane Orevkov map has topological
degree at least fifteen. At most 394 labeled profiles through 120
remain under these hypotheses. The two additional preprint tests
give the respective bounds 357 and 355 as detailed above.

We use I, Proposition 5.12 and Proposition 6.1 including (c,d),
Lemma 6.2 and (6.2), with the geometric meaning of the entries.
For \(N\le9\) the arithmetic gives I, (9.1) directly. The
[series exclusion](OREVKOV_SERIES_JACOBIAN_OBSTRUCTIONS.md#transfer-to-orevkov-maps)
then gives \(N\ge10\). No replay of the author's Lean formalization
is claimed.

For \(N=10\) the complete rows are given below. Both have
\(m=n_1=i_D=i_2=k_2=t_1=1,\ m_1=10,\ k_R=5,\ d_R=i_\Lambda=2\),
\(t_D=d_D,\ t_2=d_2,\ L=n_2\).

| Row | \(n\) | \(d_H\) | \(n_2\) | \(m_2\) | \(d_D\) | \(d_2\) | \(d_Q\) | \(k_D\) | \(i_Q\) | \(k_Q\) | \(t_Q\) | \(p_2\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 2 | 3 | 1 | 8 | 3 | 7 | 32 | 3 | 8 | 2 | 4 | 10 |
| B | 4 | 1 | 2 | 3 | 9 | 2 | 21 | 1 | 6 | 4 | 7 | 15 |

For B, \(a=0\) gives \(\gcd(t_2,a)=2\). This contradicts either
the branch determinant lemma or IV, Theorem 1.1. For A,
\(a=-4,\ b=-88\), so all three gcds are one. But \(d_H=3>2=n\)
contradicts the affine chain bound. There is also a separate proof
against A. The [index-two endpoint proposition](KELLER_BOUNDARY_CUSP_PROFILES_AND_OREVKOV_INVARIANT.md#small-ramification-indices-at-a-contracted-endpoint)
forces the full finite normalization to be smooth along this omitted
prime. Its minimal resolution would have empty tail, of determinant
one. The older necessary degree computation for A using I, Theorem
8.1(c) and Proposition 8.2 gives
\[
 (\deg P,\deg Q)=m d_2(n+2d_H)(d_D,d_R)=56(3,2)=(168,112).
\]
The degrees alone cannot recover the row.

There is no row at eleven, giving \(N\ge12\). The only rows at
twelve and fourteen are [C and D](OREVKOV_TWO_SMALL_PENCILS.md),
excluded by their respective pencils. D also fails IV, Corollary 1.4
since \(t_1=1,\ x=7<13=t_D,\ L=2,\ k_D=1\).
There is no row at thirteen. This proves the claimed floor and
justifies the profile counts by the overlaps above. The transfer to
all maps in the class remains conditional on I.

## The next two profiles

After the chain and gcd tests the only rows at fifteen have
\(m=n_1=n_2=i_D=i_2=t_1=L=1,\ m_1=15,\ k_D=2,\ i_Q=m_2,\)
\(k_Q=15-i_Q,\ i_\Lambda=n,\ k_2=n-1,\ d_D=t_D=7,\ t_2=d_2\).

| Row | \(n,d_H\) | \(d_R,d_2\) | \(k_R,m_2\) | \(d_Q,t_Q,p_2\) | Degrees under I, §8 |
|---|---|---|---|---|---|
| E | 2,1 | 5,4 | 3,5 | 45,9,95 | 112,80 |
| F | 3,2 | 3,3 | 5,7 | 28,4,35 | 147,63 |

The [quartic square obstruction](OREVKOV_INDEX_THREE_SQUARE.md)
excludes F with its actual marked data. Thus under the boundary
input of I, only E remains at fifteen. The count 394 drops to 393,
or 356 with the additional minimum test, or 354 with the minimum
test and local patterns. These counts still include E.

**Corollary (conditional eighteen sheets).** Assume in addition
the degree formula with the two-point coordinates of I, Theorem
8.1(c) and Proposition 8.2, and
[plane inversion through 124](../../BREAKTHROUGH_TARGET_ASSESSMENT.md)
with the hypotheses of that route. Then \(N\ge18\).
Indeed the degrees exclude E, leaving 353 profiles under all the
listed tests. There is just one row at sixteen after the chain and
gcd tests. It is the pattern at sixteen of III, Corollary 3.3, also
of degrees \(99,66\) under I, §8. The degree route therefore removes
it without III. There is no row at seventeen. This argument for
eighteen uses neither III nor the minimum test of IV.

## The eighteen-sheet profiles

At eighteen, after the chain and gcd tests and the series exclusion,
two labeled rows remain. Both have
\[
 n=2,\quad d_H=m=n_1=n_2=i_2=k_2=t_1=t_D=L=1,\quad
 m_1=18,\quad m_2=i_Q=14,\quad i_\Lambda=2,\quad k_Q=4,
\]
\[
 d_2=t_2=13,\quad d_Q=56,\quad t_Q=4,\quad p_2=22 .
\]
The remaining entries \((d_R,d_D,i_D,k_R,k_D)\) are
\((2,3,3,9,5)\) and \((3,2,2,6,8)\). In both, the actual two
partitions over the first twigs are nine twos and six threes in
some order, including the marked index \(i_D=d_D\).
The index fourteen must fit the second restriction of degree
fourteen with partitions \((14),(13,1),(2,1^{12})\).
The degrees in I, §8 are \(156,104\) up to order.

**Corollary (conditional twenty sheets).** The [ruled surface
argument](OREVKOV_EIGHTEEN_RULED_SURFACE.md) excludes both
markings. Since there is no row at nineteen, the hypotheses of
the eighteen-sheet corollary give \(N\ge20\). Removing the two
markings lowers the counts \(393,356,354,353\) to \(391,354,352,351\),
respectively. These are counts of labeled rows throughout.

## The partial-degree filter

The sole row at twenty after the chain and gcd tests has
\[
 \begin{aligned}
 &(n,m,d_H,n_1,m_1,n_2,m_2)=(4,1,1,2,10,2,8),\\
 &(d_R,d_D,d_2,d_Q,p_2)=(2,3,7,32,10),\\
 &(i_D,k_R,k_D,i_Q,k_Q,i_2,k_2,i_\Lambda)=(1,5,3,8,2,1,1,2),\\
 &(t_1,t_D,t_2,t_Q,L)=(2,3,7,8,2).
 \end{aligned}
\]
It passes the pencil minimum and local tests. Its total degrees
\(126,84\) exceed the limit of the preceding inversion argument.

**Corollary (conditional twenty-one sheets).** Under the same
boundary, coordinate and plane inversion hypotheses, \(N\ge21\).
Indeed the [partial-degree test](OREVKOV_PARTIAL_DEGREES.md)
excludes the row at twenty since \(m d_H d_2 d_D=21\) and
\(m d_H d_2 d_R=14\). Like the bound of eighteen this conclusion
requires neither the minimum test of IV nor the local tests of III.

Among the 391, the other failures of the partial-degree test are
the two labelings at thirty-six with
\(m=d_H=1,\ n=5,\ d_2=7,\ d_Q=29,\ \{d_D,d_R\}=\{2,3\}\).
All three failures also occur among the 351, so the counts become
388 with the coordinate input added to the 391, and 348 with all
filters. The checker includes the strict leading-coefficient test
at partial degree 24. No extra row is removed by that test.

## At twenty-one sheets

Under the twenty-one-sheet hypotheses the remaining rows are as
follows. Here \(m=n_1=i_D=i_2=t_1=1\) and \(m_1=21\).

| Row | \(n,d_H\) | \(n_2,m_2\) | \(d_R,d_D,d_2,d_Q,p_2\) | Common partial degrees | Total degrees |
|---|---|---|---|---|---|
| G | 2,1 | 1,5 | 7,10,4,65,215 | 40,28 | 160,112 |
| H | 2,1 | 1,8 | 7,4,7,72,124 | 28,49 | 112,196 |
| J | 4,3 | 2,4 | 3,20,3,68,112 | 180,27 | 600,90 |

The fourth row after the chain and gcd tests has total degrees
\(72,108\) and is already removed by the degree route. Its larger
partial degree is 24 with complementary exponent exactly 84,
so the strict partial-degree test alone would miss it. Row J fails
the minimum test of IV since \(t_1=1,\ x=7<t_D=20,\ L=2\) and
\(k_D=1<\min(3,2)\). G and H pass these numerical tests.

**Corollary (conditional twenty-two sheets).** Under the hypotheses
of the twenty-one-sheet corollary and the pencil minimum of IV,
\(N\ge22\). The [two rulings](OREVKOV_TWENTY_ONE_RULINGS.md)
exclude G and H as actual profiles. The minimum excludes J as above.
The three local tests of III are unnecessary. At this stage,
omitting the minimum leaves just J at 21. The direct simple-pole
argument below excludes it.

### Profile counts through 120

The two labels G and H lie in every list below. The checker verifies
their full tuples, including the marked indices, before deleting
either. The columns count possible labels, with no assertion of
realizability. Each pair of columns uses the same hypotheses as the
corresponding earlier count.

| Filters after the eighteen-sheet exclusions | Before G,H | After G,H | Before G,H with partial test | After G,H with partial test |
|---|---:|---:|---:|---:|
| Basic chain, coprimality, series and small profile exclusions | 391 | 389 | 388 | 386 |
| Also the minimum of IV | 354 | 352 | 351 | 349 |
| Also the local tests of III | 352 | 350 | 349 | 347 |
| Also the total degree cutoff at 124 | 351 | 349 | 348 | 346 |

There is a shorter route to the last row. In each of the first two
rows the total degree cutoff removes exactly E, the row at sixteen
and the fourth row at twenty-one. All three are disjoint from the
partial-degree failures at twenty and thirty-six. Hence applying
both degree tests gives at most \(389-3-3=383\) with the hypotheses
of the twenty-one-sheet corollary, and \(352-3-3=346\) with the
minimum added. In the latter case the two extra rows removed by
III have already gone by total degree. Thus 346 requires no local
test of III. These are set differences in the enumeration, not
subtractions from abstract upper bounds.

### The remaining profiles below twenty-four

Already after the chain and coprimality tests, there is exactly
one row at 22 and none at 23. The row at 22 passes all the numerical
tests above. In the notation of the finite calculation it is
\[
\begin{aligned}
 &(n,m,d_H,n_1,m_1,n_2,m_2)=(6,1,5,1,22,3,6),\\
 &(d_R,d_D,d_2,d_Q,p_2)=(2,3,5,24,6),\\
 &(i_D,k_R,k_D,i_Q,k_Q,i_2,k_2,i_\Lambda)=(1,11,7,18,4,1,1,2),\\
 &(t_1,t_D,t_2,t_Q,L)=(1,3,5,4,3).
\end{aligned}
\]
Its partial degrees are \(75,50\), its total degrees \(240,160\).
The pencil hypothesis \(n+d_H<t_D\) fails since \(11>3\).
The genus-zero calculation for G and H does not apply here.

### The new counts

Apply [SP, DD and EQ](OREVKOV_SIMPLE_POLE_AND_DIFFERENTIAL.md).
For the integer calculation start with the 405 labels left by the
chain and coprimality tests. The [checker](verify_orevkov_boundary_data.py)
forms three disjoint sets.

* SP removes 30 labels with \(t_1=k_D=1,\ d_D>d_R,\ t_D>n+d_H\)
  and \(L,t_2\ge2\). These include D at fourteen and J at twenty-one.
  Only D was already absent from the first list of 389. The minimum
  of IV covers all 30.
* DD removes 17 labels with \(m=1,\ \{d_R,d_D\}=\{2,3\},\
  1<d_2,\ p_2<2d_2\) and
  \(N-1-n+[d_H>1]>(n-1)(d_2-1)\).
  The sheet numbers with repetitions are
  \(16,18,18,21,24,24,36,36,45,72,72,72,72,80,99,120,120\).
  The two at eighteen were already absent from the 389. The ones
  at sixteen and twenty-one were removed by the local tests of III
  or by total degree. Both at thirty-six fail the partial-degree test.
* EQ removes exactly the displayed label at 22. It passes the
  inequality of DD since \(16\le20\). Its proof uses the equality
  of the gcd degree and the degree of the differential.

In fact DD can replace all three local exclusions of III in each
earlier count that used them. The third of the three, with
\(N=22,n=10\), satisfies \(11>9\) and was already absent from
the 405 by coprimality. The other two are in the list of 17.
For this substitution we use just those three consequences of DD.

The following table applies those deletions to the four rows of
[the preceding table](#profile-counts-through-120), before and
after the partial-degree test. The counts bound the number of
realizable labels under the same respective hypotheses.

| Filters through 120 | After G,H | After SP, DD, EQ | Also partial degrees |
|---|---:|---:|---:|
| Basic | 389 | 344 | 343 |
| Also the minimum of IV | 352 | 336 | 335 |
| Also the local tests of III | 350 | 336 | 335 |
| Also total degree | 349 | 335 | 334 |

In each of the first two new lists the only remaining loss by total
degree is E at fifteen, leaving 343 and 335 respectively.
The only remaining loss by partial degrees
is the label at twenty. Applying both degree tests therefore leaves
at most **342** labels without the minimum and **334** with it.
Neither count uses the three local exclusions of III. These
calculations use full tuples throughout, including when a later
obstruction supplies another proof of an earlier exclusion.

**Corollary (conditional twenty-four sheets).** Under the same
boundary, coordinate and plane inversion hypotheses as for the
twenty-one-sheet corollary, \(N\ge24\). Indeed the rulings
exclude G and H, SP excludes J, EQ excludes the sole remaining
row at 22 and there is no label at 23. This route uses neither
the minimum of IV nor the three local exclusions of III.

The sole label at 24 is
\[
\begin{aligned}
 &(n,m,d_H,n_1,m_1,n_2,m_2)=(2,1,1,2,12,1,8),\\
 &(d_R,d_D,d_2,d_Q,p_2)=(4,11,7,100,208),\\
 &(i_D,k_R,k_D,i_Q,k_Q,i_2,k_2,i_\Lambda)=(1,3,1,4,8,1,1,2),\\
 &(t_1,t_D,t_2,t_Q,L)=(2,11,7,25,1).
\end{aligned}
\]
Already the chain and coprimality tests followed by DD leave just
this label at 24. Both other markings have \(d_2=9,p_2=16,n=3\)
and violate DD. The displayed row has total degrees \(308,112\)
and common partial degrees \(77,28\). It passes both degree tests
and the minimum. The [ruling at twenty-four sheets](OREVKOV_TWENTY_FOUR_RULING.md)
excludes it as actual data, without any of the conditional inputs.
In both final lists it is the only label below 25. So the two counts
above become at most **341** labels without the minimum and **333**
with it.

**Corollary (conditional twenty-five sheets).** Under the same
hypotheses as the corollary for twenty-four sheets, \(N\ge25\).
Indeed the ruling excludes the sole remaining label at 24.

**Open question (the rows at twenty-five).** Can one exclude the
two actual profiles at 25 sheets? Both have
\((n,m,d_H,n_1,n_2)=(3,1,2,1,1)\), \(d_R=5\), \(k_R=5\),
\(i_D=1\), \(i_2=1,\ k_2=2\), \(i_\Lambda=3\) and \(t_1=L=1\).
The rest of the labels is
\[
\begin{aligned}
 &(m_2,d_D,d_2,d_Q,p_2,k_D,i_Q,k_Q,t_D,t_2,t_Q)=(17,2,8,51,29,12,17,8,2,8,3),\\
 &(m_2,d_D,d_2,d_Q,p_2,k_D,i_Q,k_Q,t_D,t_2,t_Q)=(7,12,3,49,131,2,7,18,12,3,7).
\end{aligned}
\]
Their total degrees are \(112,280\) and \(252,105\) and their
common partial degrees \(32,80\) and \(72,30\). Both pass the
degree tests, SP, DD and the minimum. Here \(d_H=2\), so the affine
tail is not empty and the rulings above do not apply as they stand.

Excluding both would give \(N\ge28\) under the same hypotheses.
Indeed no label has 26 sheets, and the only one at 27 is excluded
[as actual data](OREVKOV_INDEX_THREE_FAMILY.md). The checker of the
ruling at twenty-four sheets verifies this list from 24 through 27.
No realization is asserted.
