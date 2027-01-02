# At least 17,938 integral points on ICARM curve 8073

[ICARM entry 8073](https://elliptic-rank.icarm.cloud/curve/8073) supplies
the equation and rational points used for discovery. The entry was
submitted by FNacc on 24 November 2026. The integral point count below
is a separate computation. It exceeds the
[8,788-point lower bound on X1020](../x1020-raise/INTEGRAL.md).
Neither count is asserted to be exhaustive or a world record.

The published model is $y^2+xy=x^3+Ax+B$ with

```text
A = -26213668123183048897531936531015670991941810
B = 54361071759099149338792711046179793970682080339246354891888788100
```

Here $c_4=1-48A$, $c_6=-1+72A-864B$, and $c_4^3\ne c_6^2$.
The two invariants are coprime. A decrease of the discriminant valuation
at $p$ would require $p^4\mid c_4$ and $p^6\mid c_6$ by the scaling of
invariants between integral models. Thus the model is globally minimal.

For each of the [8,969 distinct integers](abscissas.json) put
$R=x^3+Ax+B$. The [checker](check.py) takes an integer square root of
$x^2+4R$, forms the candidate $y$ by the quadratic formula and checks
that $y$ and $-x-y$ are distinct integers satisfying the equation.
This proves the stated affine count by direct substitution.

For discovery we searched short sums of the submitted rational points,
using a reduced height pairing and approximate real addition to propose
integer abscissas. The integer verification requires neither those
approximations nor any assumption about rank. Run `python3 check.py` here.

The comparison uses data from the Elliptic Curve Rank Leaderboard,
maintained by the Institute for Computer-Aided Reasoning in Mathematics
(ICARM) with support from NSF grant DMS 2425401.
