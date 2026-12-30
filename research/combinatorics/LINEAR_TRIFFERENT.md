# Linear trifference and the limits of short inner codes

Put $G=\mathbb F_3^2$ and $p=25/81$. Write $T_L(N)$ for the largest
size of a linear ternary code of length $N$ in which every three
distinct words have three different symbols somewhere. For nonempty $C\subseteq G^n$
write $F(C)$ for the probability that three independent uniform words
have **no** such coordinate over $G$. Repetitions count.

**Theorem (Linear size bound).** For all sufficiently large $N$,
$$
 T_L(N)\ \ge\ c\sqrt N\,(9/5)^{N/4}
$$
for an absolute $c>0$. The codes are ternary minimal codes.

**Theorem (Inner codes).** Let $C\le G^n$ be additive, $n\ge1$.
If $n\le115$ **or** the ternary codimension $r=2n-\dim C$ is at
most 106, then $F(C)\ge p^n$. The full space attains equality.

The first theorem improves the prefactor in
[Bishnoi, D’haeseleer, Gijswijt and Potukuchi, Theorem 1.5](https://arxiv.org/pdf/2301.09457#page=4).
Their Theorem 6.2 identifies linear trifference with ternary minimality.
[Han, Sun and Ge, Theorem 1.1](https://arxiv.org/pdf/2607.26376#page=3)
give the square-root factor for unrestricted codes. Here the repair
uses linear independence, as in the [binary argument](BINARY_ONE_COLUMN.md).
The second theorem explains a difficulty with adapting
[Yuan and Zhu, Lemma 3.1 and Theorem 3.2](https://arxiv.org/pdf/2611.11262#page=10).
Their length-14 inner code tests the parity of the number of copies of
one letter. It beats $p^{14}$ without an additivity requirement.
No priority claim is made. The proofs below are self-contained.

## From blocks to a ternary code

Use the four linear forms $\phi(a,b)=(a,b,a+b,a-b)$ of the Tetra code.
Each of the three pairwise differences of distinct letters rules out
just one form, so some form separates. Over the ternary field, a linear
code is trifferent exactly when no nonzero word has support properly
contained in another's. Indeed a containment for $u,v$ makes $u,-u,v$
fail. Conversely translate a failed distinct triple to $0,u,v$.
Wherever both words are nonzero they agree, so the support of $u+v$
is their union and properly contains at least one of the two supports.

For fixed $C\le G^n$ with $F(C)<1$, take $m$ independent uniform
linear maps from $\mathbb F_3^k$ to $C$. Concatenate their outputs
and apply $\phi$ letter by letter. For an independent pair $u,v$,
their two outputs in a block are independent uniform words of $C$.
The failure probability for $0,u,v$ is $F(C)$ by translating three
independent draws by the first. A union bound over the pairs costs
at most $3^{2k}F(C)^m$. For $k\ge2$ success also implies injectivity,
since any nonzero kernel vector could be extended to an independent
pair. The remaining triples translate to $0,u,-u$ and separate by
injectivity. Taking $k$ just below $-m\log_3 F(C)/2$ proves
$$
 \limsup_N \frac{\log_3 T_L(N)}N \ \ge\ -\frac{\log_3 F(C)}{8n}.       \tag{1}
$$
Thus the strict inner inequality would raise the rate above
$\log_3(9/5)/4$. The linear maps avoid deletion of individual words.

## Repairing all remaining triples

Take
$$
 m=\left\lceil\frac{2k\ln3-\ln(k/1000)}{\ln(81/25)}\right\rceil
$$
and independent uniform linear maps from $\mathbb F_3^k$ to $G$.
For large $k$ we have $k<m\le2k$ and $\mu=3^{2k}p^m\le k/1000$.
Rank loss has probability at most $3^{k-2m}$.

A flag consists of a message plane $P$ and a line $L$ in it. Choose
once and for all an ordered basis $u,v$ of $P$ with $L=\langle u+v\rangle$.
For one map, $0,u,v$ fail to separate exactly when the map kills
one of the three lines other than $L$. This depends only on the flag.
The allowed output pairs are
$$
 E=\{(x,y)\in G^2:x=0\text{ or } y=0\text{ or }x=y\},
 \qquad |E|=25 .
$$
Call the flag bad if all $m$ maps fail on it. If the concatenated
list of chosen bases of the bad flags is independent, append **one**
ternary coordinate after the Tetra expansion. Prescribe values $1,-1$
on each chosen pair and extend linearly. On that plane the new
functional has kernel exactly $L$, so it separates every pair giving
the flag. This covers all independent pairs.

Consider a minimal dependent family of $t$ distinct flags. Its $2t$
basis vectors have relation space $K\le(\mathbb F_3^2)^t$. Every
projection of $K$ onto a pair is injective by minimality. Thus $t\ge2$,
$d=\dim K$ is 1 or 2, and each nonzero relation uses every pair.
For ordered flags there are at most $B_d^t$ possibilities for $K$,
with $B_1=8,B_2=48$, by writing an ordered basis in each projection.
For fixed $K$ there are at most $3^{k(2t-d)}$ lists, by factoring the
map of basis vectors through the quotient by $K$. Divide by $t!$ for
unordered families, since one fixed basis is used for each flag.

On one random map the two rows of evaluations are independent and
uniform on $K^\perp$. The probability of simultaneous failure is at most
$$
 p^t\left[1+(9^d-1)(7/25)^t\right].                                \tag{2}
$$
Indeed, condition independent uniform output pairs to lie in $E^t$.
The ratio to $p^t$ is the sum of character means indexed by $K\times K$,
by expanding the indicator that both rows annihilate $K$ and cancelling
its unconditional probability $9^{-d}$. A nontrivial frequency
$(a,b)\in G^2$ on $E$ has mean
$$
 \frac{9({\bf1}_{a=0}+{\bf1}_{b=0}+{\bf1}_{a+b=0})-2}{25}
 \in\{7/25,-2/25\},
$$
using the three subspaces defining $E$. Each nonzero pair of relations
induces a nontrivial frequency on every block.

For $d=t=2$ the two flags have the same plane but different lines.
Their two sets of three allowed kernel lines share two lines. A map
killing one line from each set either kills a shared line or kills
the plane. Thus the exact probability is $17/81$, giving ratio
$17\cdot81/625$ to $p^2$. Including this case, the ratio in one map
is bounded by $A_1=1.628$ or $A_2=2.757$, using (2) for $t\ge2$ or
$t\ge3$ respectively.

For each $d$, summing the expected counts over all $t$ now costs at most
$$
 3^{-kd} A_d^m \sum_{t\ge2}\frac{(B_d\mu)^t}{t!}
 \ \le\ \left(3^{-d}A_d^2 e^{B_d/1000}\right)^k=o(1).
$$
Both bases are below one, even replacing $e^x$ by $1/(1-x)$.
Consequently length $4m+1$ suffices for dimension $k$. For arbitrary
large $N$ take the largest such $k$ with $4m+1\le N$ and pad with
zeros. Consecutive lengths differ by $O(1)$ and $k=\Theta(N)$, giving
$k\ln3=(N/4)\ln(9/5)+\tfrac12\ln N+O(1)$. This proves the size bound.

## Counting failure with the dual

Let $D=C^\perp$ for the sum of the ordinary dot products. Translate
the three draws to $0,x,y$ and put $s=x+y$. Now $s,x$ are independent
uniform in $C$. Failure means $x_i\in\langle s_i\rangle$ for every $i$,
including $x_i=0$ when $s_i=0$. Write $w$ for block weight and set
$$
 f(z)=\frac9{25}3^{{\bf1}_{z\ne0}},\qquad
 V_a=\{s\in C:a_i\cdot s_i=0\ \text{for all }i\},\qquad
 Y_a=\mathbb E_{s\in C}{\bf1}_{s\in V_a}\prod_i f(s_i).
$$
The product of the lines $\langle s_i\rangle$ has size $3^{w(s)}$.
Its intersection with $C$ has relative size in $C$ equal to
$3^{w(s)-2n}$ times the number of $a\in D$ annihilating the product,
by the dimension formula for a sum of subspaces. Hence
$$
 \frac{F(C)}{p^n}=\sum_{a\in D}Y_a,\qquad
 Y_0=\sum_{a\in D}(-2/25)^{w(a)}.                                  \tag{3}
$$
The latter identity follows by expanding the indicator of $C$ in
characters of $D$. On $G$ the uniform mean of $f$ is one and its
other Fourier coefficients are all $-2/25$. In particular **only odd
weights can cause a deficit**. It suffices to show
$Y_a\ge(2/25)^{w(a)}$ for each odd-weight word.

## Restrictions on a shortest counterexample

Take a code with $F(C)<p^n$ for which no shorter such code has
ternary codimension at most $r=2n-k$, where $k=\dim C$. If any
counterexample exists, choose one of minimum length among those with
codimension no larger than that of the original counterexample. Use $F=1$ at
length zero.

For a nonempty set $S$ of coordinates write $l=\dim C|_S$. Puncturing
on $S$ loses at most $2|S|$ dimensions and hence cannot increase
codimension. Conditional on $s$ and on failure off
$S$, $x$ is uniform on a subspace, and $x|_S=0$ has
probability at least $3^{-l}$. Thus $F(C)\ge3^{-l}p^{n-|S|}$ and
$$
 l>|S|\log_3(81/25)>1.07|S|.                                       \tag{4}
$$
In particular all coordinate projections are full and $D$ has no
word of weight one.

Fix $0\ne a\in D$ and put $w=w(a)$, $V=V_a$, $h=k-\dim V$.
The sum of the defining equations of $V$ already vanishes on $C$,
so $1\le h\le w-1$. Let $n_i$ count the coordinate projections of
$V$ of rank $i=0,1,2$. On the $n_0$ zero positions the projection
of $C$ has rank at most $h$. Moreover we may remove those positions
and pair the rank-one positions, combining two scalars into one
$G$-symbol and padding a leftover scalar by zero. This map on $V$
is injective. Failure of a triple after combining implies failure
before combining. The length drops by $g=n_0+\lfloor n_1/2\rfloor$.
The two translated words both lie in $V$ with probability $3^{-2h}$.
The compressed code has codimension $r+h-2g$. If $2g\ge h$,
its length is strictly smaller and minimality gives
$p^n>3^{-2h}p^{n-g}$, hence $g<2h/\log_3(81/25)<1.87h$.
If $2g<h$ the last bound holds directly. Together with (4) this gives
$$
 n_0\le \lfloor h/1.07\rfloor,\qquad
 2n_0+n_1\le 2\lfloor1.87h\rfloor+1 .                            \tag{5}
$$

## A lower bound on each correction

A uniform word in $V$ typically has more zero positions than the
weight $\prod f$ favours. We change the distribution on independent
coordinates to reduce zeros, paying the exact entropy cost. Write
$U$ for the uniform law on $V$ and $Q$ for a positive law on $V$.
Jensen's inequality applied after changing measure gives
$$
 \ln(3^hY_a)\ge n\ln(27/25)-\ln3\sum_i Q(s_i=0)
                  -\mathbb E_Q\ln(Q/U).                            \tag{6}
$$

Choose a maximal list of coordinates whose pairs of scalar forms
are jointly independent on $V$. Denote their values by $I$. Modulo
these forms every remaining block has rank at most one. Extend to
a basis of $V^*$ by choosing one scalar $t$ in each of some further
blocks. Each such block is either rank one, or has coordinates
$(L(I),t)$ after an invertible change, with $L$ a nonzero linear
form. These changes preserve zeros. Define $Q$ as follows.

* Sample the blocks in $I$ independently with mass $1/25$ at zero
  and $3/25$ at each other letter, hence density $f$.
* Given $I$, sample the added scalars independently. For a rank-one
  block, or when $L(I)=0$, use probabilities $(4/15,11/30,11/30)$
  on $(0,1,-1)$. Otherwise use uniform probabilities.

The law is invariant under negation, so character means are real.
Every nontrivial character on $V$ has expectation at most $0.01$.
Indeed a nontrivial character on $I$ has mean $(-2/25)^j$ for some
$j\ge1$. With two or more added scalars, the conditional scalar
means have magnitude at most $1/10$ each. With just one added scalar
the mean is $-1/10$ times the expectation of a character on $I$,
possibly multiplied inside the expectation by $\mathbf1_{L(I)=0}$.
Expanding this indicator averages three character means, each at least
$-2/25$. In particular $Q(L(I)=0)\le0.34$ as well.

For an unselected block of rank $e$, character orthogonality bounds
its zero probability by $3^{-e}(1+(3^e-1)/100)$. Thus its cost in
the negative of the right side of (6) is at most $1.022,0.297,0.055$
in ranks $0,1,2$ respectively. The entropy cost splits over the
chosen blocks by the product of conditional densities. Each block
in $I$ costs exactly zero, as its log density cancels its log weight.
Put
$$
 B=\tfrac4{15}\ln(12/5)+\tfrac{11}{15}\ln(11/10)<0.304.
$$
This is the relative entropy of the specified scalar law against
uniform plus $(4/15)\ln3$. The added rank-one blocks cost
$B-\ln(27/25)$ and the added rank-two blocks cost at most
$0.34B-\ln(27/25)$. Consequently each of the $k-h$ chosen scalar
forms saves at least $0.0275$ from the indicated upper bounds.
We obtain
$$
 \ln\frac{Y_a}{(2/25)^w}
 \ge w\ln(25/2)-h\ln3-0.055n-0.242 n_1-0.967 n_0+0.0275(k-h).        \tag{7}
$$

For odd $w$, set $j=w-1\ge2$. Use (5) in (7), grouping the two
deficiency costs as $0.242(2n_0+n_1)+0.483n_0$. The length terms
combine to $-0.0275r$ exactly. The result is strictly greater than
$$
 2.5257(j+1)-1.12612j-0.242(2\lfloor1.87j\rfloor+1)
           -0.483\lfloor j/1.07\rfloor-0.0275r .                 \tag{8}
$$
At $r=106$ the values for $j=2,4,6,8,10,12,14$ are respectively
$0.23286,0.13002,0.02718,0.40834,0.30550,0.20266,0.09982$.
Dropping the floors gives a lower bound with slope above $0.043$
and value above $0.058$ at $j=16$. All logarithmic comparisons here
can be made with rationals. For $x>1$ put $u=(x-1)/(x+1)$ and use
$2\sum_{i=0}^{79}u^{2i+1}/(2i+1)$ with remainder between zero and
$2u^{161}/(161(1-u^2))$ for $\ln x$.

Thus $r\le106$ would make the corrections in (3) cover all
negative terms, a contradiction. By (4) we have $r<0.93n$, so
$r\ge107$ forces $n\ge116$. These two necessary inequalities pass
back to the original code since neither parameter increased.
The loss proportional to $r$ in (8) prevents an unrestricted conclusion.

## Parity constraints at arbitrary length

**Proposition (Affine subcodes).** Let $A$ be an affine ternary
subspace of $G^n$ satisfying a family of constraints covering all
positions. Each constraint specifies a subset of positions and one
letter at each of them, and fixes the parity of the number of matches
on the subset. Then $\dim A\le n$, so $F(A)\ge3^{-n}>p^n$ for $n>0$.

Parametrize $A$ injectively by $x\in\mathbb F_3^k$. Write $W_i$
for the space spanned by the linear parts of the two scalar forms at
position $i$. Call a position active if at least one of its specified
letters is attained. Inactive positions have rank at most one.

Work in $\mathbb F_4$ with an element $\omega$ of order three. In a
constraint containing an attained letter at $i$, take any nonzero
$\ell\in W_i$. Multiply the parity equation by $\omega^{\ell(x)}$
and sum over $x$. The constant term sums to zero. A match at $j$ has
empty fibre or a coset of $W_j^\perp$. Its character sum vanishes
unless $\ell\in W_j$, in which case a nonempty fibre contributes a
nonzero value because its size is odd. The contribution at $i$ must
therefore have company. Every nonzero direction of an active space
occurs in at least two active spaces.

Choose a basis for the span of the active spaces from their union.
Each active space contains at most two of these basis vectors. Double
counting bounds the dimension by the number of active positions.
Adding the inactive positions gives $k\le n$ by injectivity.
Two draws coincide with probability $3^{-k}$, as required.

This includes the Yuan–Zhu constraint, even after arbitrary local
relabeling. It also includes the matching words of
[Sun and Ge, §2](https://arxiv.org/pdf/2612.20852#page=2) for simple
9-regular bipartite graphs. Each right vertex prescribes exactly one
match among its neighbours. These obstructions concern affine subsets
of the respective families.

## Open rate question

Does $\limsup_N N^{-1}\log_3 T_L(N)>\log_3(9/5)/4$?
The factor $\sqrt N$ makes no change to this limit superior.
The [projective test](PROJECTIVE_TRIFFERENT.md) allows arbitrary
ternary linear inner codes. Any strict witness needs at least seven
dimensions and seven independent checks.

In the special case of a Tetra expansion, it suffices to find an additive block with
$F(C)<p^n$ at $n\ge116$ and $r\ge107$. A shortest witness must satisfy (4) and
have an odd dual word for which (8) is negative. To exclude the
route in full, it would suffice to cover the odd-weight deficit in
(3) in aggregate, even where individual estimates (7) are too small.
