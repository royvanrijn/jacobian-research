import OAI.NumberTheory.Beal.SpectralBound.Inequality
import OAI.NumberTheory.Beal.Cyclic.LocalEstimate
import OAI.NumberTheory.Beal.Cyclic.Bridge
import OAI.NumberTheory.Beal.Cyclic.Rational

/- Compile against openai/math d8a83e95. The scan is an explicit premise below. -/
namespace Erdos939

open OAI.NumberTheory.Beal OAI.NumberTheory.Beal.Cyclic

theorem fourFullHeight {T U V : ℕ} (h : PrimitiveSum T U V)
    (ht : Full 4 T) (hu : Full 4 U) (hv : Full 4 V) :
    max T (max U V) < 2 ^ 74 :=
  (rationalBounds (global_of_spectral @Spectral.inequality localBridge)).c4_lt h ht hu hv

/-- All positive prime orders are at least four. In particular 1 is allowed. -/
def fourFull (n : ℕ) : Prop :=
  ∀ p : ℕ, p.Prime → p ∣ n → 4 ≤ n.factorization p

theorem sumHeight {a b : ℕ} (ha : 0 < a) (hb : 0 < b) (h : Nat.gcd a b = 1)
    (fa : fourFull a) (fb : fourFull b) (fc : fourFull (a + b)) :
    a + b < 2 ^ 74 := by
  have ab : a.Coprime b := h
  have prim : PrimitiveSum a b (a + b) :=
    ⟨ha, hb, by omega, ab, Nat.coprime_add_self_right.mpr ab.symm,
     Nat.coprime_self_add_right.mpr ab, Or.inr (Or.inr rfl)⟩
  have bound := fourFullHeight prim fa fb fc
  omega

/-- Exactly the finite assertion checked by verify_erdos_939_bounded.cpp. -/
def boundedExclusion : Prop :=
  ∀ a b : ℕ, 0 < a → 0 < b → max a b ≤ 18889465931478580854783 →
    Nat.gcd a b = 1 → fourFull a → fourFull b → fourFull (a + b) → False

theorem exclusionOfScan (scan : boundedExclusion) (a b : ℕ)
    (ha : 0 < a) (hb : 0 < b) (h : Nat.gcd a b = 1)
    (fa : fourFull a) (fb : fourFull b) (fc : fourFull (a + b)) : False := by
  have hc := sumHeight ha hb h fa fb fc
  exact scan a b ha hb (by omega) h fa fb fc

#print axioms fourFullHeight
#print axioms sumHeight
#print axioms exclusionOfScan

end Erdos939
