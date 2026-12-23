import Mathlib

/-!
Identities used by the harmonic audit that are not already in `math` (`FractionalRoot.lean`).
They are statements about exponentials only. They do not say that any atom follows a harmonic family.
-/

namespace HarmonicScale

open Real

/-- Recurrence factor of a log-periodic wave of frequency `k`. -/
noncomputable def lam (k : ℝ) : ℝ := exp (2 * π / k)

/-- Multiplying the frequency by `h` takes the `h`-th root of the recurrence factor. -/
theorem lam_mul (k h : ℝ) : lam (k * h) = lam k ^ (1 / h) := by
  unfold lam
  rw [← exp_mul]
  congr 1
  simp only [div_eq_mul_inv, mul_inv, one_mul]
  ring

/-- The same for the squared factor `R = lam ^ 2`. -/
theorem lam_sq_mul (k h : ℝ) : lam (k * h) ^ 2 = (lam k ^ 2) ^ (1 / h) := by
  have h0 : 0 ≤ lam k := (exp_pos _).le
  rw [lam_mul, ← rpow_natCast, ← rpow_natCast, ← rpow_mul h0, ← rpow_mul h0]
  congr 1
  ring

/-- A wave that changes sign after one circuit of length `L` has half-integer winding. -/
theorem sign_flip_iff (k L : ℝ) :
    Complex.exp ((k * L : ℝ) * Complex.I) = -1 ↔ ∃ n : ℤ, k * L = (2 * n + 1) * π := by
  constructor
  · intro h
    have h' : Complex.exp ((k * L : ℝ) * Complex.I) = Complex.exp (π * Complex.I) := by
      rw [h, Complex.exp_pi_mul_I]
    obtain ⟨n, hn⟩ := Complex.exp_eq_exp_iff_exists_int.mp h'
    refine ⟨n, ?_⟩
    have := congrArg Complex.im hn
    simp at this
    linarith
  · rintro ⟨n, hn⟩
    rw [hn, ← Complex.exp_pi_mul_I, Complex.exp_eq_exp_iff_exists_int]
    exact ⟨n, by push_cast; ring⟩

end HarmonicScale

#print axioms HarmonicScale.lam_sq_mul
#print axioms HarmonicScale.sign_flip_iff
