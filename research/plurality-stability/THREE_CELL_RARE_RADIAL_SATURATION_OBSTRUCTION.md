# Rare radial types suppress the full angular loss

A positive penalty proportional to the saturated width-pair statistic
\[
  \sqrt d\,\mathbb E\min\{\|p(R)-p(S)\|^2/d,1\},
          \qquad d=1-\rho^2,                                  \tag{RAT1}
\]
cannot hold for every ordinary balanced planar partition, even if it
uses the actual common coloring and the full Gaussian kernel.
Here \(R,S\) are the correlated Gaussian radii. Fix any rare
mass fraction \(0<w\le1/4\) and fixed trim parameters
\(0<a_-<a_+<1/12\). There are balanced partitions for arbitrarily
small \(d\) with (RAT1) bounded below by a positive constant
times \(w\sqrt d\), while their difference from the independent
aligned objective is \(O(w^2d)+O(w e^{-c/d})\).
The construction uses rapidly oscillating radial profiles, which
are outside any uniform radial perimeter bound.

## Angular nesting

Let \(T_i\) be three consecutive angular thirds. For a chosen enlarged
label \(j\) and \(a\in[a_-,a_+]\), trim a length \(a\) from each
end of both arcs \(T_i\) with \(i\ne j\). Assign their complement
to \(j\). Denote the resulting coloring by \(B^j(a)\).
The two small widths are \(1/3-2a\) and the large width is
\(1/3+4a\). Each \(B^j(a)\) has four angular boundary points.

For a pair of angular slices the independent centered-arc
overlap bounds each matched overlap after integrating an
even monotone kernel. At a fixed shift the summed independent
overlap is at most the sum of the three smaller matched widths.
For \(T\) paired with \(B^j(a)\), the actual overlap realizes
these smaller widths on every shift \(|\theta|\le a_-\).
The shifted smaller labels lie in their \(T_i\), and the
enlarged label contains \(T_j\) with room on both sides.
The same reasoning applies to \(B^j(a),B^k(a_0)\) for \(j\ne k\),
for the two labels whose roles differ, since each large cell
contains its original third and each small cell is trimmed
inside that third. The remaining small
label at the two radii is already centered in the same third
and attains its aligned overlap for every shift. Consequently
all those different-type pairs attain the independent overlap
for \(|\theta|\le a_-\). The case with two fixed width types
and no amplitude variation is the trimmed-sector phenomenon
used in the fragmented two-slice obstruction.
[Fragmented angular pair obstruction (FS3)](THREE_CELL_FRAGMENTED_ANGULAR_NOISE_SCALE.md#a-fragmented-saturation-obstruction)

For a pair of the same enlarged type \(j\) with amplitudes \(a,a_0\),
the two trimmed arcs are matched with themselves under nested
translations. Their complements have the same nesting in reverse.
Every label thus attains its smaller-width overlap as long as
\(|\theta|\le|a-a_0|\), and hence attains the centered-arc overlap
there. On a larger shift the raw deficit is at most \(4|\theta|\):
the true pair at shift zero attains the maximal sum of smaller
widths, and shifting a coloring with four boundary points changes
its assigned labels on measure at most \(4|\theta|\). The
independent overlap never exceeds the maximal sum.

At fixed radii the actual angular increment has normalized
von Mises law
\[
 k_\kappa(\theta)=e^{\kappa\cos(2\pi\theta)}/I_0(\kappa),
                  \qquad \kappa=\rho RS/d.
\]
On the centered period, \(1-\cos(2\pi\theta)\ge8\theta^2\).
For \(\kappa\ge1\), \(k_\kappa(0)\le6\sqrt\kappa\): integrate the
unnormalized relative-to-peak density over
\(|\theta|\le1/(2\pi\sqrt\kappa)\), where it exceeds \(e^{-1/2}\).
It follows that the same-type angular deficit obeys
\[
 \operatorname{loss}_\kappa(B^j(a),B^j(a_0))
 \le 4\int_{|\theta|>|a-a_0|} |\theta| k_\kappa(\theta)d\theta
 \le 3\kappa^{-1/2} e^{-8\kappa(a-a_0)^2}.                        \tag{RAT2}
\]
For the different-type pairs above, use pointwise deficit at
most one and angular tail
\(\int_{|\theta|>a_-}k_\kappa(\theta)d\theta
 \le 6e^{-4\kappa a_-^2}\).
This follows by reserving \(4\kappa a_-^2\) in the Gaussian
exponent and extending the remaining integral to the real line.
All conditional integrated deficits are nonnegative by
circular rearrangement.

## A balanced radial realization and its exact kernel estimate

Let \(m_0=e^{-1/2}-e^{-2}\) be the Gaussian mass of radii in
\([1,2]\). Use the survival coordinate \(u=e^{-R^2/2}\), in
which the Gaussian radial law is uniform. Subdivide
\([e^{-2},e^{-1/2}]\) into \(N\) equal periods of length \(h=m_0/N\).
In each period assign disjoint subintervals of relative length
\(w/3\) to each of the types \(B^1,B^2,B^3\). On each such
subinterval use trim amplitude increasing affinely from
\(a_-\) to \(a_+\). Assign all remaining radii the coloring \(T\).
Writing \(E_j\) for the radial set of type \(j\) and
\(E=\bigcup_j E_j\), its radial mass is \(m_0 w\).
The three types have identical amplitude laws with mass
\(m_0 w/3\) each. Their width displacements from the thirds
sum to zero at every common amplitude, so the resulting ordinary
planar partition is exactly Gaussian balanced.

For fixed \(\rho<1\), the conditional survival density \(g_R(u)\)
of \(S\) given \(R\) is \(C^1\) on this compact survival interval,
uniformly for \(R\in[1,2]\). This follows by the polar change
of variables in the Gaussian density of \(\rho R e_1+\sqrt d\,Z\);
the radius and survival coordinates have nonzero derivative
there. Write \(M_\rho\) for a finite bound on its derivative.
For any measurable amplitude set \(H\subseteq[a_-,a_+]\)
and given type \(j\), every period has a preimage of relative
length
\[
       f=\frac{w}{3}\frac{|H|}{a_+-a_-}.
\]
Subtract the value of \(g_R\) at the left endpoint of each
period in comparing its integral over this preimage to \(f\)
times the integral over the full period.
The constant contribution cancels exactly, and the difference
has magnitude at most \(2M_\rho h^2 f\) per period.
Choose \(N\) so large that \(2M_\rho h m_0\le1\).
Then uniformly in \(R\in[1,2]\),
\[
 \Pr(S\in E_j,\ a(S)\in H\mid R)
           \le \frac{2w}{3}\frac{|H|}{a_+-a_-}.                 \tag{RAT3}
\]
This gives a density bound for the conditional amplitude
on each rare type, as it applies to all measurable \(H\).
In particular \(\Pr(S\in E\mid R)\le2w\).

Assume \(\rho\ge3/4\) and \(d\le1/4\). For same-type rare
radii \(R,S\in[1,2]\), (RAT2) is bounded by
\(4\sqrt d\,e^{-6(a(R)-a(S))^2/d}\). Apply (RAT3) to the
conditional amplitude integral and integrate the Gaussian
majorant over the real line. The total same-type contribution
is at most
\[
                \frac{8m_0}{3(a_+-a_-)}
                         \sqrt{\frac\pi6}\,w^2d.
\]
For any different-type pair with loss, at least one radius
lies in \(E\). If its partner radius is at least \(1/2\),
then \(\kappa\ge1/(4d)\), so its angular tail loss is at most
\(6e^{-a_-^2/d}\). If the partner radius is less than \(1/2\),
conditionally on the rare radius \(R\in[1,2]\) this requires
\(|Z|\ge1/(4\sqrt d)\) in \(\rho Re_1+\sqrt d\,Z\).
Its probability is at most \(e^{-1/(32d)}\) by the planar
Gaussian radial tail. Exchangeability allows counting both
endpoints at total rare mass at most \(2m_0w\).
Writing \(I_\rho(p)\) for the independently centered-arc
value and \(A\) for the constructed partition, these estimates
give the explicit full-kernel bound
\[
 0\le I_\rho(p)-S_\rho(A)
 \le
 \frac{8m_0}{3(a_+-a_-)}\sqrt{\frac\pi6}\,w^2d
       +2m_0w\big[6e^{-a_-^2/d}+e^{-1/(32d)}\big].              \tag{RAT4}
\]

On \(R\in E,S\notin E\) the squared width difference is
\(24a(R)^2\ge24a_-^2\). Thus for \(d\le24a_-^2\),
\[
       \mathbb E\min\{\|p(R)-p(S)\|^2/d,1\}
               \ge m_0 w(1-2w).                               \tag{RAT5}
\]
The ratio of (RAT4) to (RAT1) tends to zero as \(\rho\uparrow1\)
even for a fixed positive rare fraction \(w\).
In particular no fixed positive coefficient multiplying the linear
pair statistic (RAT1) can be justified for all these balanced
ordinary realizations from shared assignment or angular kernel
positivity alone.

This is a failure of that proposed lower bound on the angular
gap, not a rival maximizer. In fact for a fixed \(w>0\) the
Gaussian disagreement of any realization of these widths is
bounded below by \(4a_-m_0 w(1-2w)\), since the minimum
disagreement of slices with widths \(p,q\) is at least
\(\|p-q\|_1/2\). This tends to a strictly positive lower bound
while the simplex disagreement vanishes. The specific construction
also has no uniform Gaussian perimeter bound as \(N\) grows.
Every period has at least one radius where membership moves from
an ordinary third to a trimmed type. Its mass jump alone costs
a positive amount bounded below independently of \(N\), by the
left-right traces on the circle and the positive Gaussian weight
on \([1,2]\). The argument therefore leaves open penalties that
use radial regularity or the geometry of actual maximizers.

## Check on the stored obstructions

For the stored two-equal-width profiles, a mixed realization
uses consecutive arcs where the singled-out width \(x\le1/3\),
and fixes and trims the other two arcs where \(x>1/3\).
The latter is the enlarged-label construction above.
Its full polar head was evaluated through degree 1000 with
the exact rational survival and width inputs converted to
double precision for the gamma integrals. At matched rates
the results were as follows.

| Width fixture | Rate | Aligned excess | Consecutive loss | Mixed trim loss |
| --- | ---: | ---: | ---: | ---: |
| Refined .9613 | .9613 | \(1.5482\cdot10^{-8}\) | \(1.4530\cdot10^{-5}\) | \(1.1821\cdot10^{-3}\) |
| Refined .9613 | .97 | \(1.7872\cdot10^{-6}\) | \(1.4954\cdot10^{-5}\) | \(1.1771\cdot10^{-3}\) |
| Refined .9613 | .98 | \(4.2857\cdot10^{-6}\) | \(1.5501\cdot10^{-5}\) | \(1.1673\cdot10^{-3}\) |
| Original .963 | .963 | \(1.6110\cdot10^{-7}\) | \(2.6410\cdot10^{-5}\) | \(1.5693\cdot10^{-3}\) |

These are floating-point diagnostics of specified ordinary
realizations. They give no lower bound for all realizations of
the corresponding width fixture. The explicit trim mechanism
does not improve these recorded examples. Their widths have
a shrinking-label core and very small widened-label excursions,
which are unlike the high-rate rare rapid alternations above.
[Refined and original width inputs](THREE_CELL_FINITE_AMPLITUDE_ALIGNED_OBSTRUCTION.md#directed-witnesses-and-angular-exclusion)


    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_trimmed_width_source.py

[Floating-point replay](experiment_three_cell_trimmed_width_source.py)

[A shrinking annulus with five periods](THREE_CELL_MOVING_ANNULUS_ANGULAR_OBSTRUCTION.md)
extends the obstruction to ordinary partitions with perimeter convergence
and simultaneously quantifies the radial variance that excludes this branch.
