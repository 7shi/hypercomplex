/-
記事「とびとびのエネルギー」の節。
`G = (2 - X - X⁻¹)/2 + (2 - Z - Z⁻¹)/2` を行っても数 `g` 倍されるだけの並びについて、
`g` は実数で `0 < g ≤ 4`（最も低い値も 0 にならない）。
（具体的な値 `0.4985α, …` は数値計算であり、ここでは扱わない。）
-/
import GcaSchrodinger.Uncertainty

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA

variable {n : ℕ} [NeZero n]

/-- `U = (2 - Z - Z⁻¹)/2`。 -/
noncomputable def U0 : Module.End ℂ (V n) := (1 / 2 : ℂ) • ((2 : ℂ) • 1 - Z - Zinv)

lemma angle_eq (j : ZMod n) : (2 * π * j.valMinAbs / n : ℝ) = alpha n * vm j := by
  simp only [alpha, vm]; ring

/-- 第2項は j 番の成分を `1 - cos αj` 倍する。 -/
theorem U0_apply (ψ : V n) (j : ZMod n) :
    U0 ψ j = ((1 - Real.cos (alpha n * vm j) : ℝ) : ℂ) * ψ j := by
  have h := e_add_e_neg j
  rw [angle_eq] at h
  push_cast at h ⊢
  simp [U0]
  linear_combination (-(1 / 2) * ψ j) * h

/-- 第1項は波数 k の成分を `1 - cos αk` 倍する（変換 `F` で見て）。 -/
theorem F_G0 (ψ : V n) (k : ZMod n) :
    F (G0 ψ) k = ((1 - Real.cos (alpha n * vm k) : ℝ) : ℂ) * F ψ k := by
  have hG : G0 ψ = ψ - (1 / 2 : ℂ) • (Xinv ψ + X ψ) := by
    ext j; simp [G0_apply]; ring
  have h1 := congrArg (fun T => T ψ k) (FX_eq_ZinvF (n := n))
  have h2 := congrArg (fun T => T ψ k) (FXinv_eq_ZF (n := n))
  simp only [Module.End.mul_apply, Zinv_apply, Z_apply] at h1 h2
  have h := e_add_e_neg k
  rw [angle_eq] at h
  rw [hG, map_sub, map_smul, map_add]
  simp only [Pi.sub_apply, Pi.smul_apply, Pi.add_apply, smul_eq_mul, h1, h2]
  push_cast at h ⊢
  linear_combination (-(1 / 2) * F ψ k) * h

lemma inner_G0 (ψ : V n) :
    inner ψ (G0 ψ) = ((∑ k, (1 - Real.cos (alpha n * vm k)) * normSq (F ψ k) : ℝ) : ℂ) := by
  rw [inner, ← F_inner]
  push_cast
  apply sum_congr rfl; intro k _
  rw [F_G0, Complex.normSq_eq_conj_mul_self]; push_cast; ring

lemma inner_U0 (ψ : V n) :
    inner ψ (U0 ψ) = ((∑ j, (1 - Real.cos (alpha n * vm j)) * normSq (ψ j) : ℝ) : ℂ) := by
  rw [inner]
  push_cast
  apply sum_congr rfl; intro j _
  rw [U0_apply, Complex.normSq_eq_conj_mul_self]; push_cast; ring

/-- 原点以外では `cos αj < 1`。 -/
lemma cos_lt_one_of_ne (j : ZMod n) (hj : j ≠ 0) : Real.cos (alpha n * vm j) < 1 := by
  have hnr : (0 : ℝ) < n := Nat.cast_pos.mpr (NeZero.pos n)
  have hb := ZMod.valMinAbs_mem_Ioc j
  have hb1 : -(n : ℝ) < (j.valMinAbs : ℝ) * 2 := by exact_mod_cast hb.1
  have hb2 : (j.valMinAbs : ℝ) * 2 ≤ n := by exact_mod_cast hb.2
  have hv : (j.valMinAbs : ℝ) ≠ 0 := by
    have : j.valMinAbs ≠ 0 := fun h => hj ((ZMod.valMinAbs_eq_zero j).mp h)
    exact_mod_cast this
  set x := (j.valMinAbs : ℝ) * 2 / n with hx
  have hx1 : -1 < x := by rw [hx, lt_div_iff₀ hnr]; linarith
  have hx2 : x ≤ 1 := by rw [hx, div_le_one hnr]; exact hb2
  have key : alpha n * vm j = π * x := by
    simp only [alpha, vm, hx]; field_simp
  have hne : alpha n * vm j ≠ 0 := mul_ne_zero alpha_pos.ne' hv
  have h1 : -(2 * π) < alpha n * vm j := by rw [key]; nlinarith [Real.pi_pos]
  have h2 : alpha n * vm j < 2 * π := by rw [key]; nlinarith [Real.pi_pos]
  exact lt_of_le_of_ne (Real.cos_le_one _)
    (fun h => hne ((Real.cos_eq_one_iff_of_lt_of_lt h1 h2).mp h))

/-- 重みが原点以外で正の和が 0 なら、原点以外の成分は 0。 -/
lemma eq_zero_of_weighted_sum (f : V n)
    (h : ∑ j, (1 - Real.cos (alpha n * vm j)) * normSq (f j) = 0) (j : ZMod n) (hj : j ≠ 0) :
    f j = 0 := by
  have hnn : ∀ i ∈ (univ : Finset (ZMod n)), 0 ≤ (1 - Real.cos (alpha n * vm i)) * normSq (f i) :=
    fun i _ => mul_nonneg (by linarith [Real.cos_le_one (alpha n * vm i)]) (Complex.normSq_nonneg _)
  have := (Finset.sum_eq_zero_iff_of_nonneg hnn).mp h j (mem_univ _)
  have hpos : 0 < 1 - Real.cos (alpha n * vm j) := by linarith [cos_lt_one_of_ne j hj]
  rcases mul_eq_zero.mp this with h0 | h0
  · exact absurd h0 hpos.ne'
  · exact Complex.normSq_eq_zero.mp h0

lemma weighted_sum_le (f : V n) :
    ∑ j, (1 - Real.cos (alpha n * vm j)) * normSq (f j) ≤ 2 * ∑ j, normSq (f j) := by
  rw [Finset.mul_sum]; apply sum_le_sum; intro j _
  have := Complex.normSq_nonneg (f j)
  have := Real.neg_one_le_cos (alpha n * vm j)
  nlinarith

lemma weighted_sum_nonneg (f : V n) :
    0 ≤ ∑ j, (1 - Real.cos (alpha n * vm j)) * normSq (f j) :=
  sum_nonneg fun j _ =>
    mul_nonneg (by linarith [Real.cos_le_one (alpha n * vm j)]) (Complex.normSq_nonneg _)

/-- **とびとびのエネルギーの範囲**：`n ≥ 2` のとき、`(G₀ + U)ψ = gψ`（`ψ ≠ 0`）なら
`g` は実数で `0 < g ≤ 4`。特に最も低い値も 0 にはならない。 -/
theorem energy_bounds (hn : 1 < n) (ψ : V n) (hψ : ψ ≠ 0) (g : ℂ)
    (h : (G0 + U0 : Module.End ℂ (V n)) ψ = g • ψ) : g.im = 0 ∧ 0 < g.re ∧ g.re ≤ 4 := by
  set A := ∑ k, (1 - Real.cos (alpha n * vm k)) * normSq (F ψ k) with hA
  set B := ∑ j, (1 - Real.cos (alpha n * vm j)) * normSq (ψ j) with hB
  set N := ∑ j, normSq (ψ j) with hN
  have hNpos : 0 < N := by
    obtain ⟨j, hj⟩ : ∃ j, ψ j ≠ 0 := by
      by_contra hc; push_neg at hc; exact hψ (funext hc)
    exact Finset.sum_pos' (fun i _ => Complex.normSq_nonneg _)
      ⟨j, mem_univ _, Complex.normSq_pos.mpr hj⟩
  have hinner : g * (N : ℂ) = ((A + B : ℝ) : ℂ) := by
    have e1 : inner ψ ((G0 + U0 : Module.End ℂ (V n)) ψ) = inner ψ (G0 ψ) + inner ψ (U0 ψ) := by
      simp only [inner, LinearMap.add_apply, Pi.add_apply, mul_add, sum_add_distrib]
    have e2 : inner ψ (g • ψ) = g * (N : ℂ) := by
      simp only [inner, Pi.smul_apply, smul_eq_mul, hN]; push_cast
      rw [Finset.mul_sum]; apply sum_congr rfl; intro j _
      rw [Complex.normSq_eq_conj_mul_self]; ring
    rw [← e2, ← h, e1, inner_G0, inner_U0, hA, hB]; push_cast; ring
  have him : g.im * N = 0 := by
    have := congrArg Complex.im hinner
    simpa [Complex.mul_im] using this
  have hre : g.re * N = A + B := by
    have := congrArg Complex.re hinner
    simpa [Complex.mul_re] using this
  have hgim : g.im = 0 := by
    rcases mul_eq_zero.mp him with h0 | h0
    · exact h0
    · exact absurd h0 hNpos.ne'
  have hAle : A ≤ 2 * N := by rw [hA, hN, ← F_normSq]; exact weighted_sum_le _
  have hBle : B ≤ 2 * N := weighted_sum_le _
  have hA0 : 0 ≤ A := weighted_sum_nonneg _
  have hB0 : 0 ≤ B := weighted_sum_nonneg _
  refine ⟨hgim, ?_, ?_⟩
  · -- A + B > 0
    have hpos : 0 < A + B := by
      by_contra hc
      have hA' : A = 0 := by linarith
      have hB' : B = 0 := by linarith
      haveI : Fact (1 < n) := ⟨hn⟩
      have hψj : ∀ j : ZMod n, j ≠ 0 → ψ j = 0 := eq_zero_of_weighted_sum ψ hB'
      have hφ1 : F ψ 1 = 0 := eq_zero_of_weighted_sum (F ψ) hA' 1 one_ne_zero
      have hF1 : F ψ 1 = s n * ψ 0 := by
        rw [F_apply]; congr 1
        rw [Finset.sum_eq_single 0]
        · simp [e_zero]
        · intro j _ hj; simp [hψj j hj]
        · intro h0; exact absurd (mem_univ _) h0
      have hs : s n ≠ 0 := by
        have : (0 : ℝ) < (Real.sqrt n)⁻¹ :=
          inv_pos.mpr (Real.sqrt_pos.mpr (Nat.cast_pos.mpr (NeZero.pos n)))
        rw [s]; exact_mod_cast this.ne'
      have hψ0 : ψ 0 = 0 := by
        rw [hF1] at hφ1; exact (mul_eq_zero.mp hφ1).resolve_left hs
      apply hψ; funext j
      by_cases hj : j = 0
      · rw [hj, hψ0]; rfl
      · exact hψj j hj
    have : 0 < g.re * N := by rw [hre]; exact hpos
    exact pos_of_mul_pos_left this hNpos.le
  · have : g.re * N ≤ 4 * N := by rw [hre]; linarith
    exact le_of_mul_le_mul_right this hNpos

end GCA
