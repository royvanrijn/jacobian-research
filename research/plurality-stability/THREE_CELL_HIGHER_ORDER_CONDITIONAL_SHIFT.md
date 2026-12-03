# Higher-order conditional radial comparison through 4329/6250

For \(69/100\le\rho\le4329/6250\), the exact independently
aligned-arc objective of every balanced measurable three-label
radial profile is at most the simplex value. Equality forces
all circular masses to be \(1/3\) almost everywhere.
Consequently the unrestricted balanced Gaussian three-cell
comparison and equality rigidity extend to \(0<\rho\le4329/6250\)
in every dimension \(d\ge2\).

## The directed extension

Apply the shifted conditional bootstrap (CC9)–(CC10) to the
sharp quadratic radial comparison. The starting gain \(12/25\)
uses the same-label and quartic inequalities within the aligned
objective. The proof leaves the angular deficit from enforcing
a joint partition available as a separate remainder. Thus the
bootstrap applies to every balanced simplex-valued radial mass
profile, including the independent aligned-arc representation.
[Conditional bootstrap and preceding interval](THREE_CELL_CONDITIONAL_CENTRAL_SHIFT_BOOTSTRAP.md#directed-correlation-cover)
[Same-label angular reserve within the aligned objective](THREE_CELL_SAME_LABEL_VARIANCE_PENALTY.md)

On each rational correlation slab, use degrees through 224
or 256 at **every** stage. The larger Gram block reduces
the positive feature tail in the adverse-mode and residual
bounds used to improve the gain. Each strictly improved
coefficient is rounded down to a multiple of \(1/10000\).
The terminal comparison bounds the full centered norm,
including the omitted positive feature trace, by \(1999/1000\).
The preliminary radial reserve \(10^{-5}\), the row order
96 and the radial quadrature on \([0,12]\) with 512 panels
are kept throughout. The condition \(1/2<\kappa=\rho^2/(1-\rho^2)<1\)
ensures the weighted moment controls used by the bootstrap
have their stated domain.

The four adjacent covers use the following exact input widths.

| Interval | Slabs | Width | Feature degree |
| --- | ---: | ---: | ---: |
| \([69/100,3451/5000]\) | 16 | \(1/80000\) | 224 |
| \([3451/5000,6911/10000]\) | 45 | \(1/50000\) | 256 |
| \([6911/10000,173/250]\) | 45 | \(1/50000\) | 256 |
| \([173/250,1731/2500]\) | 10 | \(1/25000\) | 256 |

Strict negativity holds for every nonconstant balanced profile
because the final upper norm is below two and the row is positive
at every positive radius. Circular rearrangement transfers the
pointwise result to planar balanced partitions. Equality at
constant masses is the regular three-sector partition by the
equality case of circular rearrangement. Heilman–Tarter,
Theorem 1.9, reduces fixed-mass maximizers to a plane at positive
correlation. The interval adjoins the earlier unrestricted
certificate through \(69/100\).
[Equality for circular balance](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md)
[Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)

## Six additional slabs

The same comparison with the settings of the last row certifies
six adjoining slabs of width \(1/25000\), beginning at \(1731/2500\).
Each uses the degree-256 Gram block and the full positive feature tail.
The largest terminal upper bound is below \(1.990786\).
The strict gain steps and terminal comparison extend both optimality
and equality rigidity through \(4329/6250=0.69264\).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_higher_order_conditional_shift_extension.py --verify --workers 6
~~~

[Extension checker](check_three_cell_higher_order_conditional_shift_extension.py)
· [Extension receipt](three_cell_higher_order_conditional_shift_extension_verification.json)

## Replay of the initial cover

Run each command from the repository root with Python 3.12.3,
python-flint 0.9.0, NumPy 1.26.4 and 110-bit Arb arithmetic.
The receipt normalizes the directed runs with the four band
settings above and stores every accepted gain path. The fixed
replay command rechecks the same slabs and asserts adjacency
and strict terminal comparison. The largest recorded upper
bound is (1.998990543487889).

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_higher_order_conditional_shift.py --workers 12
~~~

[Checker](check_three_cell_higher_order_conditional_shift.py)
[Verification receipt](three_cell_higher_order_conditional_shift_verification.json)
