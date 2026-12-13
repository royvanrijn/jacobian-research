module

public import SquareFull.Rational
public import OAI.NumberTheory.Vojta.Unbounded.LinearForms.Bounds

@[expose] public section


namespace SquareFull

/-- Rational marked-line product estimate in every dimension. -/
theorem product (m : ℕ) : ProductBound m :=
  product_of_joint OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound m

end SquareFull
