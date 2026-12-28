import Mathlib

/-!
Limits on what a configuration law or a harmonic map can say. All are statements about numbers, not about atoms.
-/

namespace ConfigurationSelection

/-- A straight line in d occupancy that is also symmetric between electrons and holes is constant. -/
theorem hole_symmetric_line_is_constant (a b n : ℝ) (hn : n ≠ 5)
    (h : a + b * n = a + b * (10 - n)) : b = 0 := by
  have h1 : b * (n - 5) = 0 := by linarith
  rcases mul_eq_zero.mp h1 with h2 | h2
  · exact h2
  · exact absurd (by linarith) hn

/-- If two systems share every label but not the frequency, no function of the labels gives the frequency. -/
theorem no_law_of_shared_labels {S C : Type*} (c : S → C) (k : S → ℝ) (i j : S)
    (hc : c i = c j) (hk : k i ≠ k j) : ¬ ∃ F : C → ℝ, ∀ s, F (c s) = k s := by
  rintro ⟨F, hF⟩
  exact hk (by rw [← hF i, ← hF j, hc])

/-- Any finite list of frequencies in rational ratio is a set of whole-number harmonics of one base.
So an unrestricted harmonic assignment always succeeds and carries no information. -/
theorem always_harmonics_of_one_base {ι : Type*} [Fintype ι] (q : ι → ℚ) (hq : ∀ i, 0 < q i)
    (k : ℝ) (hk : 0 < k) :
    ∃ b : ℝ, 0 < b ∧ ∀ i, ∃ n : ℕ, 0 < n ∧ k * (q i : ℝ) = b * n := by
  classical
  let D : ℕ := ∏ i, (q i).den
  have hD : 0 < D := Finset.prod_pos fun i _ => (q i).den_pos
  have hD' : (0 : ℝ) < D := by exact_mod_cast hD
  refine ⟨k / D, div_pos hk hD', fun i => ?_⟩
  obtain ⟨m, hm⟩ : (q i).den ∣ D := Finset.dvd_prod_of_mem (fun i => (q i).den) (Finset.mem_univ i)
  have hm0 : 0 < m := Nat.pos_of_ne_zero (by rintro rfl; simp [hm] at hD)
  have hnum : 0 < (q i).num := Rat.num_pos.mpr (hq i)
  refine ⟨(q i).num.toNat * m, Nat.mul_pos (by omega) hm0, ?_⟩
  have hden : ((q i).den : ℝ) ≠ 0 := by exact_mod_cast (q i).den_nz
  have hmr : (m : ℝ) ≠ 0 := by exact_mod_cast hm0.ne'
  have hn : (((q i).num.toNat : ℕ) : ℝ) = ((q i).num : ℝ) := by
    exact_mod_cast Int.toNat_of_nonneg hnum.le
  have hqr : (q i : ℝ) = ((q i).num : ℝ) / ((q i).den : ℝ) := by exact_mod_cast (Rat.num_div_den (q i)).symm
  have hDr : (D : ℝ) = (q i).den * m := by exact_mod_cast hm
  rw [hqr, hDr]
  push_cast
  rw [hn]
  field_simp

/-- Two waves with different frequencies agree in phase at some reference point.
So one matching pair of phases is not evidence for a common origin. -/
theorem two_phases_always_meet (k₁ k₂ φ₁ φ₂ : ℝ) (h : k₁ ≠ k₂) :
    ∃ x₀ : ℝ, 0 < x₀ ∧ φ₁ + k₁ * Real.log x₀ = φ₂ + k₂ * Real.log x₀ := by
  refine ⟨Real.exp ((φ₂ - φ₁) / (k₁ - k₂)), Real.exp_pos _, ?_⟩
  have h' : k₁ - k₂ ≠ 0 := sub_ne_zero.mpr h
  rw [Real.log_exp]
  field_simp
  ring

end ConfigurationSelection

#print axioms ConfigurationSelection.hole_symmetric_line_is_constant
#print axioms ConfigurationSelection.no_law_of_shared_labels
#print axioms ConfigurationSelection.always_harmonics_of_one_base
#print axioms ConfigurationSelection.two_phases_always_meet
