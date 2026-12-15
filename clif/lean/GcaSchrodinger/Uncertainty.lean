/-
記事「不確定性」の節。
* 個数についての関係 `N_j N_k ≥ n`（ドノホー＝スターク。記事では証明を省略）
* 標準偏差についての関係 `σ_j σ_k ≥ n/(4π) (1 - (ασ_k)²/2)`（記事では証明を省略）
-/
import GcaSchrodinger.TimeEvolution
import Mathlib.Algebra.Order.Chebyshev

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA

variable {n : ℕ} [NeZero n]

/-! ## 個数についての関係 -/

/-- 0 でない成分の個数。 -/
noncomputable def supportCard (ψ : V n) : ℕ := by
  classical exact (univ.filter (fun j => ψ j ≠ 0)).card

lemma norm_s_sq : ‖s n‖ ^ 2 = (n : ℝ)⁻¹ := by
  rw [s, Complex.norm_real, Real.norm_eq_abs, sq_abs, inv_pow,
    Real.sq_sqrt (Nat.cast_nonneg _)]

/-- 変換後の各成分の大きさは `|φ_k|² ≤ N_j/n · ∑|ψ_j|²`。 -/
lemma normSq_F_le (ψ : V n) (k : ZMod n) :
    normSq (F ψ k) ≤ (supportCard ψ : ℝ) / n * ∑ j, normSq (ψ j) := by
  classical
  set S := univ.filter (fun j => ψ j ≠ 0) with hS
  have h1 : ‖F ψ k‖ ≤ ‖s n‖ * ∑ j ∈ S, ‖ψ j‖ := by
    rw [F_apply, norm_mul]
    apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
    calc ‖∑ j, e (-(j * k)) * ψ j‖ ≤ ∑ j, ‖e (-(j * k)) * ψ j‖ := norm_sum_le _ _
      _ = ∑ j, ‖ψ j‖ := by simp [norm_e]
      _ = ∑ j ∈ S, ‖ψ j‖ := by
        rw [hS, Finset.sum_filter_of_ne]; intro j _ h h0; apply h; simp [h0]
  have h2 : (∑ j ∈ S, ‖ψ j‖) ^ 2 ≤ S.card * ∑ j ∈ S, ‖ψ j‖ ^ 2 := sq_sum_le_card_mul_sum_sq
  have h3 : ∑ j ∈ S, ‖ψ j‖ ^ 2 ≤ ∑ j, normSq (ψ j) := by
    simp_rw [Complex.sq_norm]
    exact Finset.sum_le_sum_of_subset_of_nonneg (subset_univ _)
      (fun _ _ _ => Complex.normSq_nonneg _)
  have hcard : (supportCard ψ : ℝ) = S.card := by simp [supportCard, hS]
  rw [← Complex.sq_norm, hcard]
  calc ‖F ψ k‖ ^ 2 ≤ (‖s n‖ * ∑ j ∈ S, ‖ψ j‖) ^ 2 := by gcongr
    _ = ‖s n‖ ^ 2 * (∑ j ∈ S, ‖ψ j‖) ^ 2 := by ring
    _ ≤ ‖s n‖ ^ 2 * (S.card * ∑ j, normSq (ψ j)) := by
        gcongr; exact h2.trans (by gcongr)
    _ = _ := by rw [norm_s_sq]; ring

/-- **個数についての関係**：割合の合計が 1 の並び `ψ` と変換 `φ = Fψ` について
`N_j N_k ≥ n`。 -/
theorem count_uncertainty (ψ : V n) (hψ : ∑ j, normSq (ψ j) = 1) :
    (n : ℝ) ≤ supportCard ψ * supportCard (F ψ) := by
  classical
  set T := univ.filter (fun k => F ψ k ≠ 0) with hT
  have hn : (0 : ℝ) < n := Nat.cast_pos.mpr (NeZero.pos n)
  have h1 : (1 : ℝ) = ∑ k ∈ T, normSq (F ψ k) := by
    rw [← hψ, ← F_normSq ψ, hT, Finset.sum_filter_of_ne]
    intro k _ h h0; apply h; simp [h0]
  have h2 : ∑ k ∈ T, normSq (F ψ k) ≤ ∑ k ∈ T, (supportCard ψ : ℝ) / n := by
    apply sum_le_sum; intro k _
    have := normSq_F_le ψ k; rwa [hψ, mul_one] at this
  rw [sum_const, nsmul_eq_mul] at h2
  have key : (1 : ℝ) ≤ T.card * supportCard ψ / n := by rw [mul_div_assoc]; linarith
  rw [le_div_iff₀ hn, one_mul] at key
  have hcard : (supportCard (F ψ) : ℝ) = T.card := by simp [supportCard, hT]
  rw [hcard, mul_comm]; exact key

/-! ## 標準偏差についての関係 -/

/-- 原点の両側に振った番号（実数として）。 -/
noncomputable def vm (j : ZMod n) : ℝ := (j.valMinAbs : ℝ)

/-- 原点のまわりの2乗のばらつき `∑ j² |ψ_j|²`（記事の `σ²`）。 -/
noncomputable def var (ψ : V n) : ℝ := ∑ j, vm j ^ 2 * normSq (ψ j)

/-- 標準偏差 `σ = √(∑ j² |ψ_j|²)`。 -/
noncomputable def σ (ψ : V n) : ℝ := Real.sqrt (var ψ)

/-- `α = 2π/n`。 -/
noncomputable def alpha (n : ℕ) : ℝ := 2 * π / n

lemma var_nonneg (ψ : V n) : 0 ≤ var ψ :=
  sum_nonneg fun _ _ => mul_nonneg (sq_nonneg _) (Complex.normSq_nonneg _)

lemma alpha_pos : 0 < alpha n := by
  have : (0 : ℝ) < n := Nat.cast_pos.mpr (NeZero.pos n)
  unfold alpha; positivity

/-- 原点の反対側を越えなければ、隣の番号との差は 1。 -/
lemma valMinAbs_add_one (m : ZMod n) (h : (m.valMinAbs + 1) * 2 ≤ n) :
    (m + 1).valMinAbs = m.valMinAbs + 1 := by
  rw [ZMod.valMinAbs_spec]
  refine ⟨by simp, ?_, h⟩
  have := (ZMod.valMinAbs_mem_Ioc m).1
  linarith

/-- **標準偏差についての関係**：割合の合計が 1 で、原点の反対側
（番号が正から負へ飛ぶところ。`2·j̃ ≥ n-1` となる番号）で値が 0 の並び `ψ` について
`σ_j σ_k ≥ n/(4π) · (1 - (α σ_k)²/2)`。
番号と波数の平均が 0 であることは仮定しなくてよい
（`σ` は原点のまわりの2乗の平均の平方根として定義している）。 -/
theorem std_uncertainty (ψ : V n) (hψ : ∑ j, normSq (ψ j) = 1)
    (hA : ∀ j : ZMod n, (n : ℤ) < (j.valMinAbs + 1) * 2 → ψ j = 0) :
    (n / (4 * π)) * (1 - (alpha n * σ (F ψ)) ^ 2 / 2) ≤ σ ψ * σ (F ψ) := by
  set φ := F ψ with hφ
  -- c = ⟨ψ, Xψ⟩
  set c : ℂ := ∑ j, conj (ψ j) * ψ (j - 1) with hc
  -- 波数で見た c
  have hc_four : c = ∑ k, conj (φ k) * (e (-k) * φ k) := by
    have h := F_inner ψ (X ψ)
    have hX : ∀ k, F (X ψ) k = e (-k) * φ k := by
      intro k
      have := congrArg (fun T => T ψ k) (FX_eq_ZinvF (n := n))
      simpa [Module.End.mul_apply] using this
    simp only [hX, X_apply] at h
    rw [hc, ← h]
  have hc_re : c.re = ∑ k, Real.cos (alpha n * vm k) * normSq (φ k) := by
    rw [hc_four, Complex.re_sum]
    apply sum_congr rfl; intro k _
    have : conj (φ k) * (e (-k) * φ k) = e (-k) * (normSq (φ k) : ℂ) := by
      rw [Complex.normSq_eq_conj_mul_self]; ring
    rw [this, Complex.re_mul_ofReal, e_neg, Complex.conj_re, re_e]
    congr 2; simp only [alpha, vm]; ring
  -- 下からの評価：cos x ≥ 1 - x²/2
  have hlow : 1 - alpha n ^ 2 * var φ / 2 ≤ c.re := by
    rw [hc_re]
    have hsum : (1 : ℝ) = ∑ k, normSq (φ k) := by rw [hφ, F_normSq, hψ]
    have : 1 - alpha n ^ 2 * var φ / 2
        = ∑ k, (1 - (alpha n * vm k) ^ 2 / 2) * normSq (φ k) := by
      rw [var, Finset.mul_sum, Finset.sum_div]
      conv_lhs => rw [hsum]
      rw [← Finset.sum_sub_distrib]
      apply sum_congr rfl; intros; ring
    rw [this]
    apply sum_le_sum; intro k _
    exact mul_le_mul_of_nonneg_right Real.one_sub_sq_div_two_le_cos (Complex.normSq_nonneg _)
  -- 番号を掛けてからずらすことと、ずらしてから番号を掛けることの食い違い
  have hkey : ∀ j : ZMod n, ((vm j : ℂ) - vm (j - 1)) * (conj (ψ j) * ψ (j - 1))
      = conj (ψ j) * ψ (j - 1) := by
    intro j
    by_cases h : (n : ℤ) < ((j - 1).valMinAbs + 1) * 2
    · simp [hA _ h]
    · push_neg at h
      have hj : j.valMinAbs = (j - 1).valMinAbs + 1 := by
        simpa using valMinAbs_add_one (j - 1) h
      simp only [vm, hj]; push_cast; ring
  set d : V n := fun j => ψ (j - 1) - ψ (j + 1) with hd_def
  set W : ℂ := ∑ j, (vm j : ℂ) * conj (ψ j) * d j with hW_def
  have hW : c.re = W.re := by
    have e0 : ∑ j, (vm j : ℂ) * conj (ψ (j + 1)) * ψ j
        = ∑ j, (vm (j - 1) : ℂ) * conj (ψ j) * ψ (j - 1) := by
      rw [← Equiv.sum_comp (Equiv.subRight (1 : ZMod n))]; simp
    have e1 : c = ∑ j, (vm j : ℂ) * conj (ψ j) * ψ (j - 1)
        - ∑ j, (vm j : ℂ) * conj (ψ (j + 1)) * ψ j := by
      rw [e0, ← sum_sub_distrib, hc]
      apply sum_congr rfl; intro j _; rw [← hkey j]; ring
    have e2 : W = ∑ j, (vm j : ℂ) * conj (ψ j) * ψ (j - 1)
        - conj (∑ j, (vm j : ℂ) * conj (ψ (j + 1)) * ψ j) := by
      simp only [hW_def, hd_def, map_sum, map_mul, Complex.conj_ofReal, Complex.conj_conj,
        ← sum_sub_distrib]
      apply sum_congr rfl; intros; ring
    rw [e1, e2, Complex.sub_re, Complex.sub_re, Complex.conj_re]
  -- d = (X - X⁻¹)ψ を波数で見る
  have hd : ∑ j, normSq (d j) ≤ 4 * alpha n ^ 2 * var φ := by
    have hF : ∀ k, F d k = (e (-k) - e k) * φ k := by
      intro k
      have h1 := congrArg (fun T => T ψ k) (FX_eq_ZinvF (n := n))
      have h2 := congrArg (fun T => T ψ k) (FXinv_eq_ZF (n := n))
      simp only [Module.End.mul_apply, Zinv_apply, Z_apply] at h1 h2
      have : d = X ψ - Xinv ψ := by ext j; simp [hd_def]
      rw [this, map_sub, Pi.sub_apply, h1, h2]; ring
    rw [← F_normSq d, var, Finset.mul_sum]
    apply sum_le_sum; intro k _
    rw [hF, Complex.normSq_mul, e_neg_sub_e]
    have hs : normSq (-(2 * I) * (Real.sin (2 * π * k.valMinAbs / n) : ℝ))
        = 4 * Real.sin (alpha n * vm k) ^ 2 := by
      rw [Complex.normSq_mul, Complex.normSq_neg, Complex.normSq_mul, Complex.normSq_ofReal,
        Complex.normSq_I]
      have : (2 * π * k.valMinAbs / n : ℝ) = alpha n * vm k := by simp only [alpha, vm]; ring
      rw [this]; norm_num; ring
    rw [hs]
    have h1 := Real.sin_sq_le_sq (x := alpha n * vm k)
    have h2 := Complex.normSq_nonneg (φ k)
    calc 4 * Real.sin (alpha n * vm k) ^ 2 * normSq (φ k)
        ≤ 4 * (alpha n * vm k) ^ 2 * normSq (φ k) := by gcongr
      _ = 4 * alpha n ^ 2 * (vm k ^ 2 * normSq (φ k)) := by ring
  -- コーシー＝シュワルツ
  have hS : W.re ≤ σ ψ * Real.sqrt (∑ j, normSq (d j)) := by
    have hCS := Finset.sum_mul_sq_le_sq_mul_sq univ (fun j => |vm j| * ‖ψ j‖) (fun j => ‖d j‖)
    have h1 : W.re ≤ ∑ j, |vm j| * ‖ψ j‖ * ‖d j‖ := by
      calc W.re ≤ ‖W‖ := Complex.re_le_norm W
        _ ≤ ∑ j, ‖(vm j : ℂ) * conj (ψ j) * d j‖ := norm_sum_le _ _
        _ = _ := by simp [norm_mul, Complex.norm_real, Real.norm_eq_abs]
    have h2 : ∑ j, (|vm j| * ‖ψ j‖) ^ 2 = var ψ := by
      simp only [var]; apply sum_congr rfl; intros; rw [mul_pow, sq_abs, Complex.sq_norm]
    have h3 : ∑ j, ‖d j‖ ^ 2 = ∑ j, normSq (d j) := by simp_rw [Complex.sq_norm]
    simp only at hCS
    rw [h2, h3] at hCS
    calc W.re ≤ ∑ j, |vm j| * ‖ψ j‖ * ‖d j‖ := h1
      _ ≤ |∑ j, |vm j| * ‖ψ j‖ * ‖d j‖| := le_abs_self _
      _ ≤ Real.sqrt (var ψ * ∑ j, normSq (d j)) := Real.abs_le_sqrt hCS
      _ = σ ψ * Real.sqrt (∑ j, normSq (d j)) := by rw [σ, Real.sqrt_mul (var_nonneg ψ)]
  have hd' : Real.sqrt (∑ j, normSq (d j)) ≤ 2 * alpha n * σ φ := by
    have hnn : 0 ≤ 2 * alpha n * σ φ :=
      mul_nonneg (mul_nonneg zero_le_two alpha_pos.le) (Real.sqrt_nonneg _)
    calc Real.sqrt (∑ j, normSq (d j)) ≤ Real.sqrt (4 * alpha n ^ 2 * var φ) :=
          Real.sqrt_le_sqrt hd
      _ = 2 * alpha n * σ φ := by
          rw [show 4 * alpha n ^ 2 * var φ = (2 * alpha n * σ φ) ^ 2 by
            rw [mul_pow, σ, Real.sq_sqrt (var_nonneg _)]; ring, Real.sqrt_sq hnn]
  have hfin : 1 - (alpha n * σ φ) ^ 2 / 2 ≤ 2 * alpha n * (σ ψ * σ φ) := by
    have : (alpha n * σ φ) ^ 2 = alpha n ^ 2 * var φ := by
      rw [mul_pow, σ, Real.sq_sqrt (var_nonneg _)]
    rw [this]
    calc 1 - alpha n ^ 2 * var φ / 2 ≤ c.re := hlow
      _ = W.re := hW
      _ ≤ σ ψ * Real.sqrt (∑ j, normSq (d j)) := hS
      _ ≤ σ ψ * (2 * alpha n * σ φ) := mul_le_mul_of_nonneg_left hd' (Real.sqrt_nonneg _)
      _ = 2 * alpha n * (σ ψ * σ φ) := by ring
  have hn : (0 : ℝ) < n := Nat.cast_pos.mpr (NeZero.pos n)
  have hconst : (n : ℝ) / (4 * π) * (2 * alpha n) = 1 := by
    have := Real.pi_pos.ne'
    simp only [alpha]; field_simp; ring
  calc (n : ℝ) / (4 * π) * (1 - (alpha n * σ φ) ^ 2 / 2)
      ≤ n / (4 * π) * (2 * alpha n * (σ ψ * σ φ)) :=
        mul_le_mul_of_nonneg_left hfin (by positivity)
    _ = σ ψ * σ φ := by
        rw [show (n : ℝ) / (4 * π) * (2 * alpha n * (σ ψ * σ φ))
          = (n / (4 * π) * (2 * alpha n)) * (σ ψ * σ φ) by ring, hconst, one_mul]

end GCA
