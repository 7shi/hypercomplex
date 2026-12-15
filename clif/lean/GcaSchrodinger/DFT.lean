/-
# 波と離散フーリエ変換

記事の節「n準位系での座標変換」「離散フーリエ変換」に対応する。
-/
import GcaSchrodinger.Basic

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA

variable {n : ℕ} [NeZero n]

/-! ## 波 v_k -/

/-- 波 `v_k`：j 番の成分が `ω^{jk}` である並び。 -/
noncomputable def v (k : ZMod n) : V n := fun j => e (j * k)

/-- 1点の並び `u_j`。 -/
noncomputable def u (j : ZMod n) : V n := Pi.single j 1

/-- 表「2種類の基底に対する基本操作」：`X v_k = ω^{-k} v_k`。 -/
theorem X_v (k : ZMod n) : X (v k) = e (-k) • v k := by
  ext j; simp only [X_apply, v, Pi.smul_apply, smul_eq_mul]
  rw [← e_add]; congr 1; ring

/-- 表：`Z v_k = v_{k+1}`。 -/
theorem Z_v (k : ZMod n) : Z (v k) = v (k + 1) := by
  ext j; simp only [Z_apply, v]
  rw [← e_add]; congr 1; ring

theorem Xinv_v (k : ZMod n) : Xinv (v k) = e k • v k := by
  ext j; simp only [Xinv_apply, v, Pi.smul_apply, smul_eq_mul]
  rw [← e_add]; congr 1; ring

/-- 表：`Z u_j = ω^j u_j`。 -/
theorem Z_u (j : ZMod n) : Z (u j) = e j • u j := by
  ext i; by_cases h : i = j <;> simp [u, h, Pi.single_apply]

/-- 表：`X u_j = u_{j+1}`。 -/
theorem X_u (j : ZMod n) : X (u j) = u (j + 1) := by
  ext i; simp only [X_apply, u, Pi.single_apply]
  congr 1; apply propext; constructor <;> intro h <;> [rw [← h]; rw [h]] <;> ring

/-- `X` でずらすと全体が `ω^{-k}` 倍になる並びは、`v_k` の数倍に限られる。 -/
theorem eigen_X_unique (k : ZMod n) (ψ : V n) (h : X ψ = e (-k) • ψ) :
    ψ = ψ 0 • v k := by
  have step : ∀ j : ZMod n, ψ (j + 1) = e k * ψ j := by
    intro j
    have := congrFun h (j + 1)
    simp only [X_apply, add_sub_cancel_right, Pi.smul_apply, smul_eq_mul] at this
    rw [this, ← mul_assoc, e_mul_e_neg, one_mul]
  have hnat : ∀ m : ℕ, ψ (m : ZMod n) = e ((m : ZMod n) * k) * ψ 0 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      push_cast
      rw [step, ih, ← mul_assoc, ← e_add]; congr 2; ring
  ext j
  have := hnat j.val
  rw [ZMod.natCast_zmod_val] at this
  rw [this]; simp [v, mul_comm]

/-! ## 離散フーリエ変換 -/

/-- `1/√n`。 -/
noncomputable def s (n : ℕ) : ℂ := ((Real.sqrt n)⁻¹ : ℝ)

lemma s_sq : s n ^ 2 = (n : ℂ)⁻¹ := by
  simp only [s]
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  push_cast
  rw [inv_pow, ← Complex.ofReal_pow, Real.sq_sqrt hn]; simp

lemma conj_s : conj (s n) = s n := by simp [s]

lemma s_mul_conj_s : conj (s n) * s n = (n : ℂ)⁻¹ := by rw [conj_s, ← sq, s_sq]

/-- 離散フーリエ変換 `φ_k = (1/√n) ∑_j ω^{-jk} ψ_j`。 -/
noncomputable def F : Module.End ℂ (V n) where
  toFun ψ k := s n * ∑ j, e (-(j * k)) * ψ j
  map_add' ψ χ := by ext k; simp [mul_add, Finset.sum_add_distrib]
  map_smul' c ψ := by
    ext k; simp [Finset.mul_sum]; apply Finset.sum_congr rfl; intros; ring

lemma F_apply (ψ : V n) (k : ZMod n) : F ψ k = s n * ∑ j, e (-(j * k)) * ψ j := rfl

lemma n_ne_zero : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)

/-- 新しい基底での展開：`ψ = ∑_k φ_k v_k / √n`（逆変換）。 -/
theorem F_inversion (ψ : V n) (j : ZMod n) :
    ψ j = ∑ k, F ψ k * (s n * v k j) := by
  classical
  simp only [F_apply, v]
  have : ∀ k, s n * (∑ i, e (-(i * k)) * ψ i) * (s n * e (j * k))
      = (n : ℂ)⁻¹ * ∑ i, ψ i * e (k * (j - i)) := by
    intro k
    rw [Finset.mul_sum, Finset.sum_mul, Finset.mul_sum]
    apply Finset.sum_congr rfl; intro i _
    have : e (k * (j - i)) = e (-(i * k)) * e (j * k) := by rw [← e_add]; congr 1; ring
    rw [this, ← s_sq]; ring
  simp_rw [this, ← Finset.mul_sum]
  rw [Finset.sum_comm]
  simp_rw [← Finset.mul_sum, sum_e_mul, sub_eq_zero]
  simp only [mul_ite, mul_zero]
  rw [Finset.sum_ite_eq]
  simp only [Finset.mem_univ, if_true]
  field_simp [n_ne_zero]
  rw [mul_div_cancel_right₀ _ n_ne_zero]

/-- 内積の保存（プランシュレル）：`∑ conj(φ_k) χ'_k = ∑ conj(ψ_j) χ_j`。 -/
theorem F_inner (ψ χ : V n) :
    ∑ k, conj (F ψ k) * F χ k = ∑ j, conj (ψ j) * χ j := by
  have hconj : ∀ k, conj (F ψ k) = s n * ∑ j, conj (ψ j) * v k j := by
    intro k
    simp only [F_apply, map_mul, map_sum, conj_e, neg_neg, conj_s, v]
    congr 1; apply Finset.sum_congr rfl; intros; ring
  calc ∑ k, conj (F ψ k) * F χ k
      = ∑ k, F χ k * (s n * ∑ j, conj (ψ j) * v k j) := by
        apply Finset.sum_congr rfl; intro k _; rw [hconj]; ring
    _ = ∑ j, conj (ψ j) * ∑ k, F χ k * (s n * v k j) := by
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intros; apply Finset.sum_congr rfl; intros; ring
    _ = ∑ j, conj (ψ j) * χ j := by
        apply Finset.sum_congr rfl; intro j _; rw [← F_inversion]

/-- 割合の合計の保存（パーセバル）：`∑ |φ_k|² = ∑ |ψ_j|²`。 -/
theorem F_normSq (ψ : V n) : ∑ k, normSq (F ψ k) = ∑ j, normSq (ψ j) := by
  have h := F_inner ψ ψ
  simp_rw [← Complex.normSq_eq_conj_mul_self] at h
  exact_mod_cast h

/-! ## 波数で見た基本操作 -/

/-- 記事の式 `FZ = XF`。 -/
theorem FZ_eq_XF : (F : Module.End ℂ (V n)) * Z = X * F := by
  refine LinearMap.ext fun ψ => funext fun k => ?_
  simp only [Module.End.mul_apply, F_apply, Z_apply, X_apply]
  congr 1; apply Finset.sum_congr rfl; intro j _
  rw [← mul_assoc, ← e_add]; congr 2; ring

/-- 記事の式 `FX = Z⁻¹F`。 -/
theorem FX_eq_ZinvF : (F : Module.End ℂ (V n)) * X = Zinv * F := by
  refine LinearMap.ext fun ψ => funext fun k => ?_
  simp only [Module.End.mul_apply, F_apply, X_apply, Zinv_apply]
  rw [← Equiv.sum_comp (Equiv.addRight (1 : ZMod n))]
  simp only [Equiv.coe_addRight, add_sub_cancel_right, Finset.mul_sum]
  apply Finset.sum_congr rfl; intro j _
  have : e (-((j + 1) * k)) = e (-k) * e (-(j * k)) := by rw [← e_add]; congr 1; ring
  rw [this]; ring

/-- 同様に `F X⁻¹ = Z F`。 -/
theorem FXinv_eq_ZF : (F : Module.End ℂ (V n)) * Xinv = Z * F := by
  refine LinearMap.ext fun ψ => funext fun k => ?_
  simp only [Module.End.mul_apply, F_apply, Xinv_apply, Z_apply]
  rw [← Equiv.sum_comp (Equiv.subRight (1 : ZMod n))]
  simp only [Equiv.subRight_apply, sub_add_cancel, Finset.mul_sum]
  apply Finset.sum_congr rfl; intro j _
  have : e (-((j - 1) * k)) = e k * e (-(j * k)) := by rw [← e_add]; congr 1; ring
  rw [this]; ring

/-! ## 具体例 -/

/-- 1点の並び `u_0` を変換すると、すべての波を均等に `1/√n` ずつ含む。 -/
theorem F_u0 (k : ZMod n) : F (u 0) k = s n := by
  classical
  simp [F_apply, u, Pi.single_apply]

/-- 波そのもの `v_j/√n` を変換すると、波の量は1か所（j 番）に集中する。 -/
theorem F_v (j k : ZMod n) : F (s n • v j) k = if k = j then 1 else 0 := by
  classical
  simp only [F_apply, v, Pi.smul_apply, smul_eq_mul]
  have : ∀ i : ZMod n, e (-(i * k)) * (s n * e (i * j)) = s n * e (i * (j - k)) := by
    intro i; rw [mul_left_comm, ← e_add]; congr 2; ring
  simp_rw [this, ← Finset.mul_sum, sum_e_mul, sub_eq_zero]
  split_ifs with h1 h2 h2
  · rw [← mul_assoc, ← sq, s_sq, inv_mul_cancel₀ n_ne_zero]
  · exact absurd h1.symm h2
  · exact absurd h2.symm h1
  · simp

/-- `n = 4` の例：`ω = i`。 -/
example : ω 4 = I := by
  rw [ω_eq]
  have : (2 * π * I / (4 : ℕ) : ℂ) = (π / 2 : ℝ) * I := by push_cast; ring
  rw [this, Complex.exp_mul_I]
  simp [← Complex.ofReal_cos, ← Complex.ofReal_sin]

/-- `n = 4` の例：`F(1,0,0,0) = (1/2, 1/2, 1/2, 1/2)`。 -/
example (k : ZMod 4) : F (u 0) k = 1 / 2 := by
  rw [F_u0]; simp only [s]
  have : Real.sqrt (4 : ℕ) = 2 := by
    rw [show ((4 : ℕ) : ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  rw [this]; push_cast; norm_num

/-- `n = 2` の例：`ω = -1`、波は `v_0 = (1,1)`, `v_1 = (1,-1)`、`(1,0) = (v_0 + v_1)/2`。 -/
theorem ω_two : ω 2 = -1 := by
  rw [ω_eq]
  have : (2 * π * I / (2 : ℕ) : ℂ) = π * I := by push_cast; ring
  rw [this, Complex.exp_pi_mul_I]

example : u (0 : ZMod 2) = (1 / 2 : ℂ) • (v 0 + v 1) := by
  have h1 : e (1 : ZMod 2) = -1 := ω_two
  have h10 : (1 : ZMod 2) ≠ 0 := by decide
  funext j
  have hj : j = 0 ∨ j = 1 := by
    have h := ZMod.val_lt j
    have hv := ZMod.natCast_zmod_val j
    interval_cases hval : j.val
    · left; rw [← hv]; norm_num
    · right; rw [← hv]; norm_num
  rcases hj with rfl | rfl
  · simp [u, v]; norm_num
  · simp [u, v, h1, h10]

end GCA
