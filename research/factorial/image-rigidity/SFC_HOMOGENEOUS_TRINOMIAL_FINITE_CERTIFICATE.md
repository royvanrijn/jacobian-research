# An executable residual for initial homogeneous bivariate trinomials

Take the [explicit interior cutoff](SFC_HOMOGENEOUS_TRINOMIAL_EXPLICIT_INTERIOR.md)
\(B=2\cdot10^{30}\). In every possible failure at orders \(1,2,3\),
each of the three columns has smaller exponent at most \(M_{\max}=B-1\).
The same proof confines the shifted angular diameter to less than \(44\).
The replay below combines those bounds, the integral axis sieve and
the isolated-singleton test. A completed full replay would decide the
initial homogeneous bivariate trinomial statement. The required full
replay remains open.

## Assign to the nearest axis

In total degree \(D\), reflect the two variables as necessary. If all
three left coordinates lie at or below \(D/2\), write them
\(0\le s<t<M\le D/2\). These are the same-axis profiles. Otherwise the
three columns can be written with two low left coordinates \(s<t\)
and a high third left coordinate \(D-u\), so that
\[
  0\le s<t\le M,\qquad 0\le u\le M,\qquad
  M=\max(t,u),\qquad D\ge2M,\qquad t<D-u .
\]
An exponent coordinate exactly \(D/2\) can be assigned to either side.
This only permits duplicate symmetry representatives.

Use the [span-through-80 theorem](SFC_HOMOGENEOUS_TRINOMIAL_SHORT_SPANS.md)
when the span is at most \(80\) and the
[integral axis replay](SFC_HOMOGENEOUS_TRINOMIAL_INTEGRAL_AXIS_SIEVE.md#exact-replay)
when \(M\le12\). In a same-axis profile, all three moments agree with the
decoupled moments. The nonzero integer polynomial \(P(D)\) of the
integral sieve has degree at most \(18M\) and a failure occurs exactly
when it has an integer root \(D\ge2M\). Over \(\mathbb C\), vanishing of the
cleared resultant in that range gives an actual projective common
direction. Thus only one polynomial root computation is needed per
remaining offset triple. No factorial evaluation at a large isolated
integer root is required.

In implementing the sieve, let \(\ell\) be the smallest of the three
fixed axis offsets. A pure-side coefficient of order \(m\), apart from
its multinomial factor, is \(U!/(mD)_{\underline U}\) with \(U\ge m\ell\).
Divide this row by \((m\ell)!/(mD)_{\underline{m\ell}}\), which never
vanishes on the permitted integer degrees. Its remaining coefficient is
\[
 \frac{\prod_{i=m\ell+1}^{U}i}
      {(mD-m\ell)_{\underline{U-m\ell}}}.
\]
It suffices to clear \(m(M-\ell)\) falling-factorial factors. The
multidegrees \(6,3,2\) now bound the resultant degree by
\(18(M-\ell)\). The cutoff in the older integral mixed-axis argument
still applies with its original \(M\).

The angular derivative
\[
 \xi_D'(e)=\sqrt{\frac{D+2}{(e+1)(D-e+1)}}\ \ge\ \frac{1}{\sqrt{e+1}}
\]
gives the further necessary condition
\((M-s)^2<44^2(M+1)\), independent of \(D\).

## The mixed-axis replay has only a short degree interval

For a mixed-axis profile, put \(g=\max(t-s,D-u-t)\) and
\(d=D-u-s\). The derivative \(\xi_D'(e)\ge2/\sqrt{D+2}\) and the
angular diameter bound give \(d^2<484(D+2)\). The
[isolated-singleton inequality](SFC_HOMOGENEOUS_TRINOMIAL_BOUNDED_TRANSLATIONS.md#a-separated-singleton-at-arbitrary-translations)
also excludes a common direction if
\[
       5g^2 \ge 7(D+2)K(D),\qquad
       K(D)=\operatorname{bitlength}\big(2304(D+1)(D+2)^4\big).
\]
Indeed the larger angular gap \(W\) has \(W^2/8\ge
g^2/(2(D+2))\ge (7/10)K(D)\).
Since \(\log 2<7/10\), the left side in that singleton inequality
is strictly smaller than \(2304\cdot2^{-K(D)}\).

Write \(j=D-2M\). Then \(j\le d\), so a failure has
\[
 0\le j<242+\sqrt{242^2+968(M+1)} .
\]
For a further bound, if \(D\ge4M\) then \(g\ge D-u-t\ge D/2\).
For \(D\ge1024\), take \(k=\lfloor\log_2 D\rfloor\ge10\).
Here \(K(D)\le12+5(k+2)\). The inequality
\(2^k\ge (56/5)(12+5(k+2))\) holds at \(k=10\) and propagates
by doubling. Hence \(g^2/[2(D+2)]\ge D/16\ge(7/10)K(D)\).
Thus the singleton test excludes \(D\ge\max(4M,1024)\).
On the range below that upper bound, the integer gap cap is monotone
in degree. In particular \(j\le g\) gives the final extra bound
in \(\texttt{mixed\_degree\_stop}\).

At each degree below the three bounds, the checker enumerates
\(t=M\) or \(u=M\), with the tie assigned to \(t=M\), and keeps both
gaps and the total span in their required intervals. It checks the
restricted moment resultant modulo a prime or, if that does not
prove nonvanishing, with the exact integer Sylvester determinant.
The mixed-axis computation therefore avoids forming an offset
resultant polynomial at all in this case. It retains all possible
mixed-axis counterexamples.

## Replay and cost

The [replay](verify_sfc_homogeneous_trinomial_residual.py) uses the
existing integral sieve routines. The proof of coverage above is
independent of which modular checks succeed. Use Python 3.12 with
python-flint 0.9.0 and SymPy 1.14.0, from the repository root.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_sfc_homogeneous_trinomial_residual.py \
  --max-axis-offset 1999999999999999999999999999999 --plan-only
~~~

Removing \(\texttt{--plan-only}\) starts the complete finite test. The
optional \(\texttt{--count-mixed}\) counts exact candidate ranges for a
practical cap. It is unnecessary for the large-cap estimate. The
unconditional upper counts from the plan are below \(3.88\cdot10^{63}\)
same-axis polynomial root computations and \(1.71\cdot10^{80}\)
mixed-axis resultant evaluations. These are counts of operations on
polynomial or integer inputs, with bit costs increasing with the cap.

The current schedule is infeasible even with an optimistic unit cost.
For each exact \(M\ge6400\), let \(v=\lfloor\sqrt M\rfloor\). Choose
\(1\le j\le v\), \(1\le b\le v\) and \(v\le a<2v\), and take
\[
 D=2M+j,\qquad t=M,\qquad u=M-b,\qquad s=M-a .
\]
All \(v^3\) profiles exceed span \(80\), pass the two integer angular
screens of this schedule, and occur in the enumerated degree interval.
Summing just the upper half of the offsets at the proved cap gives
more than \(9\cdot10^{74}\) scheduled evaluations. Even at \(10^9\)
evaluations per second this lower bound on the present schedule exceeds
\(10^{58}\) years. A faster test per profile alone cannot close this
finite residual at the proved cutoff.

At cap \(24\) the checker tested 110,949 mixed-axis degrees, with no
survivors. At cap \(40\), the 1,096,451 mixed-axis checks took 15.7
seconds in one internal run, about 70,000 evaluations per second.
For comparison, the older consecutive-degree schedule
for the mixed assignments of exact offset \(13,\ldots,24\) carries
69,594,551 candidates before removing duplicate columns and adding
any isolated integer roots. This comparison measures scheduling,
not evidence for the missing high-offset cases.
