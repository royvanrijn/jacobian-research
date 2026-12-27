import Consecutive

/- Width three in #137 and consecutive triples in #364, using only
   the unconditional part of the Nam and Nam development. -/
namespace NamCenter
set_option autoImplicit false
set_option exponentiation.threshold 600

private lemma factor {a b : ℕ} (co : Nat.Coprime a b) (hb : b ≠ 0)
    (h : Nat.Full 2 (a*b)) : Nat.Full 2 a := by
  intro p hp
  have ha := (Nat.mem_primeFactors.mp hp).2.2
  have hpa := Nat.dvd_of_mem_primeFactors hp
  have cp : Nat.Coprime (p^2) b := (co.coprime_dvd_left hpa).pow_left 2
  apply cp.dvd_of_dvd_mul_right
  apply h
  rw [Nat.primeFactors_mul ha hb]
  exact Finset.mem_union_left _ hp

theorem width_three {N : ℕ} (hN : 2 ≤ N)
    (h : Nat.Full 2 ((N-1)*N*(N+1))) : N < 2^228 := by
  have co : Nat.Coprime N ((N-1)*(N+1)) := by
    apply Nat.Coprime.mul_right
    · have e : N = 1 + (N-1) := by omega
      nth_rw 1 [e]
      exact Nat.coprime_add_self_left.2 (Nat.coprime_one_left _)
    · rw [Nat.add_comm N 1]
      exact (Nat.coprime_add_self_left.2 (Nat.coprime_one_left _)).symm
  rw [mul_comm (N-1) N, mul_assoc] at h
  have side : 0 < (N-1)*(N+1) := Nat.mul_pos (by omega) (by omega)
  have hn : N ≠ 0 := by omega
  have center := factor co side.ne' h
  have outer := factor co.symm hn (by rwa [mul_comm])
  have e : (N-1)*(N+1)+1=N^2 := by
    obtain ⟨k, rfl⟩ : ∃ k, N = k+1 := ⟨N-1, by omega⟩
    rw [Nat.add_sub_cancel]
    ring
  have full : Nat.Full 3 ((N-1)*(N+1)+1) := by
    rw [e, sq]
    intro p hp
    rw [Nat.primeFactors_mul hn hn] at hp
    have d := center p (by simpa using hp)
    exact dvd_trans (pow_dvd_pow p (by decide : 3 ≤ 2+2))
      (by rw [pow_add]; exact mul_dvd_mul d d)
  have cut := Consecutive366.original_bound side outer full
  rw [e] at cut
  by_contra! big
  have bad : (2^228 : ℕ)^2 ≤ N^2 := Nat.pow_le_pow_left big 2
  rw [← pow_mul] at bad
  exact Nat.not_lt_of_ge bad cut

end NamCenter
#print axioms NamCenter.width_three
