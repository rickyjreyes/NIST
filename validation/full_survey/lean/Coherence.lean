import Mathlib

/-! Limits and identities used in PROTOCOL.md section 7. They are about sums of waves, not about atoms. -/

open Complex Finset

/-- Multiplying all energies by one factor shifts every ln x by the same c. The strength of the wave at any k is unchanged. -/
theorem common_shift_keeps_strength {ι : Type*} (s : Finset ι) (l : ι → ℝ) (k c : ℝ) :
    ‖∑ j ∈ s, exp (I * (k * (l j + c) : ℝ))‖ = ‖∑ j ∈ s, exp (I * (k * l j : ℝ))‖ := by
  have h : ∀ j, exp (I * (k * (l j + c) : ℝ)) = exp ((k * c : ℝ) * I) * exp (I * (k * l j : ℝ)) := by
    intro j
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  simp_rw [h, ← mul_sum, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]

/-- Two groups with a relative phase: averaging over opposite phases leaves the sum of the squared strengths. -/
theorem opposite_phases_average (a b : ℂ) :
    (‖a + b‖ ^ 2 + ‖a - b‖ ^ 2) / 2 = ‖a‖ ^ 2 + ‖b‖ ^ 2 := by
  have h := parallelogram_law_with_norm ℝ a b
  nlinarith [h]

/-- Any number of groups, every group with an independent random sign: the cross terms cancel. -/
theorem random_signs_average {n : ℕ} (a : Fin n → ℂ) :
    ∑ e : Fin n → Bool, ‖∑ j, (if e j then a j else -a j)‖ ^ 2 = 2 ^ n * ∑ j, ‖a j‖ ^ 2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [← (Fin.consEquiv (fun _ => Bool)).sum_comp, Fintype.sum_prod_type]
    simp only [Fin.consEquiv_apply, Fin.sum_univ_succ, Fin.cons_zero, Fin.cons_succ, Fintype.sum_bool, if_true, Bool.false_eq_true, if_false]
    rw [← Finset.sum_add_distrib]
    have h : ∀ e : Fin n → Bool, ‖a 0 + ∑ j : Fin n, (if e j then a j.succ else -a j.succ)‖ ^ 2 + ‖-a 0 + ∑ j : Fin n, (if e j then a j.succ else -a j.succ)‖ ^ 2
        = 2 * ‖a 0‖ ^ 2 + 2 * ‖∑ j : Fin n, (if e j then a j.succ else -a j.succ)‖ ^ 2 := by
      intro e
      have p := parallelogram_law_with_norm ℝ (∑ j : Fin n, (if e j then a j.succ else -a j.succ)) (a 0)
      have q : -a 0 + ∑ j : Fin n, (if e j then a j.succ else -a j.succ) = (∑ j : Fin n, (if e j then a j.succ else -a j.succ)) - a 0 := by ring
      rw [q, add_comm (a 0)]
      nlinarith [p]
    simp_rw [h, Finset.sum_add_distrib, ← Finset.mul_sum, ih (fun j => a j.succ)]
    simp
    ring

/-- Scale symmetry alone selects no frequency: exp(i k l) is an eigenfunction of d/dl for every real k. -/
theorem every_frequency_is_allowed (k l : ℝ) :
    HasDerivAt (fun x : ℝ => exp (I * (k * x : ℝ))) (I * k * exp (I * (k * l : ℝ))) l := by
  have h : HasDerivAt (fun x : ℝ => I * ((k * x : ℝ) : ℂ)) (I * k) l := by
    have := ((hasDerivAt_id l).const_mul k).ofReal_comp.const_mul I
    simpa using this
  simpa [mul_comm] using h.cexp

/-- A closed circuit of length L in ln x selects k = 2 pi n / L: every k > 0 is reached by some L, so L must be known independently. -/
theorem any_frequency_from_some_length (k : ℝ) (hk : 0 < k) : ∃ L : ℝ, 0 < L ∧ exp (I * (k * L : ℝ)) = 1 := by
  refine ⟨2 * Real.pi / k, by positivity, ?_⟩
  rw [mul_div_cancel₀ _ hk.ne', mul_comm]
  push_cast
  exact Complex.exp_two_pi_mul_I

#print axioms common_shift_keeps_strength
#print axioms opposite_phases_average
#print axioms random_signs_average
#print axioms every_frequency_is_allowed
#print axioms any_frequency_from_some_length
