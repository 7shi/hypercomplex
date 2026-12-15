/-
# 時間変化

記事の節「時間変化」に対応する。
-/
import GcaSchrodinger.Operators
import Mathlib.Analysis.Calculus.Deriv.Star
import Mathlib.Analysis.Real.Pi.Bounds

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA

variable {n : ℕ} [NeZero n]

/-! ## 1つの複素数が回り続けるとき -/

/-- `ψ(t) = e^{-igt} ψ(0)` なら `dψ/dt = -igψ(t)`。 -/
theorem deriv_rotation (g : ℝ) (ψ0 : ℂ) (t : ℝ) :
    HasDerivAt (fun t : ℝ => exp (-(I * g * t)) * ψ0) (-(I * g) * (exp (-(I * g * t)) * ψ0)) t := by
  have h1 : HasDerivAt (fun t : ℝ => -(I * g * (t : ℂ))) (-(I * g)) t := by
    have := ((hasDerivAt_id t).ofReal_comp).const_mul (-(I * g))
    simpa [mul_comm, mul_assoc, mul_left_comm] using this
  have := (h1.cexp).mul_const ψ0
  convert this using 1; ring

/-- 回っても絶対値は変わらない（`g` が実数のとき）。 -/
theorem norm_rotation (g t : ℝ) (ψ0 : ℂ) : ‖exp (-(I * g * t)) * ψ0‖ = ‖ψ0‖ := by
  rw [norm_mul]
  have : -(I * g * t) = ((-(g * t) : ℝ) : ℂ) * I := by push_cast; ring
  rw [this, Complex.norm_exp_ofReal_mul_I, one_mul]

/-! ## X だけで作った操作 -/

/-- `X^l` は波数 k の波を `ω^{-lk}` 倍する。 -/
theorem X_pow_v (l : ℕ) (k : ZMod n) : (X ^ l) (v k) = e (-((l : ZMod n) * k)) • v k := by
  ext j; simp only [X_pow_apply, v, Pi.smul_apply, smul_eq_mul]
  rw [← e_add]; congr 1; ring

/-- `a + b(X + X⁻¹)` は波数 k の波を `a + 2b cos αk` 倍する。 -/
theorem symmetric_op_v (a b : ℂ) (k : ZMod n) :
    (a • (1 : Module.End ℂ (V n)) + b • (X + Xinv) : Module.End ℂ (V n)) (v k)
      = (a + 2 * b * Real.cos (2 * π * k.valMinAbs / n)) • v k := by
  rw [LinearMap.add_apply, LinearMap.smul_apply, LinearMap.smul_apply, LinearMap.add_apply,
    X_v, Xinv_v, Module.End.one_apply, ← add_smul, smul_smul, ← add_smul]
  congr 1
  have := e_add_e_neg k
  rw [show a + b * (e (-k) + e k) = a + b * (e k + e (-k)) by ring, this]; push_cast; ring

/-- 隣どうしで割合を移す操作 `G₀ = (2 - X - X⁻¹)/2`。 -/
noncomputable def G0 : Module.End ℂ (V n) := (1 / 2 : ℂ) • ((2 : ℂ) • 1 - X - Xinv)

/-- `G₀` は j 番の成分を両隣の平均との差に変える。 -/
theorem G0_apply (ψ : V n) (j : ZMod n) :
    G0 ψ j = ψ j - (ψ (j + 1) + ψ (j - 1)) / 2 := by
  simp [G0]; ring

/-- `G₀` は波数 k の波を `1 - cos αk` 倍する（`α = 2π/n`、k は原点の両側に振った番号）。 -/
theorem G0_v (k : ZMod n) : G0 (v k) = ((1 - Real.cos (2 * π * k.valMinAbs / n) : ℝ) : ℂ) • v k := by
  have h := symmetric_op_v (n := n) 1 (-1 / 2) k
  have hG : (G0 : Module.End ℂ (V n)) = (1 : ℂ) • 1 + (-1 / 2 : ℂ) • (X + Xinv) := by
    rw [G0]; module
  rw [hG, h]; congr 1; push_cast; ring

/-- `G₀` が波に掛ける数は 0 以上 2 以下。 -/
theorem G0_eigenvalue_bounds (k : ZMod n) :
    0 ≤ 1 - Real.cos (2 * π * k.valMinAbs / n) ∧ 1 - Real.cos (2 * π * k.valMinAbs / n) ≤ 2 := by
  constructor <;> linarith [Real.cos_le_one (2 * π * k.valMinAbs / n),
    Real.neg_one_le_cos (2 * π * k.valMinAbs / n)]

/-- `G₀` は「どの場所も同じに扱う」：`G₀ X = X G₀`。 -/
theorem G0_commute_X : (G0 : Module.End ℂ (V n)) * X = X * G0 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp [G0_apply, Module.End.mul_apply]

/-! ## 割合の合計の保存 -/

/-- 内積 `⟨a, b⟩ = ∑ conj(a_j) b_j`。 -/
noncomputable def inner (a b : V n) : ℂ := ∑ j, conj (a j) * b j

/-- 操作 `G` が自己共役（エルミート）であること。 -/
def SelfAdjoint (G : Module.End ℂ (V n)) : Prop := ∀ a b : V n, inner a (G b) = inner (G a) b

theorem selfAdjoint_add {G H : Module.End ℂ (V n)} (hG : SelfAdjoint G) (hH : SelfAdjoint H) :
    SelfAdjoint (G + H) := by
  intro a b; simp only [inner, LinearMap.add_apply, Pi.add_apply, map_add, mul_add, add_mul,
    Finset.sum_add_distrib]
  have h1 := hG a b; have h2 := hH a b; simp only [inner] at h1 h2; rw [h1, h2]

/-- 実数を掛ける対角操作は自己共役。 -/
theorem selfAdjoint_diag_real (u : ZMod n → ℝ) : SelfAdjoint (diag (fun j => (u j : ℂ))) := by
  intro a b; simp only [inner, diag_apply, map_mul, Complex.conj_ofReal]
  apply Finset.sum_congr rfl; intros; ring

/-- `G₀` は自己共役。 -/
theorem selfAdjoint_G0 : SelfAdjoint (G0 : Module.End ℂ (V n)) := by
  intro a b
  simp only [inner, G0_apply, map_sub, map_div₀, map_add, map_ofNat]
  have h1 : ∑ j, conj (a j) * b (j + 1) = ∑ j, conj (a (j - 1)) * b j := by
    rw [← Equiv.sum_comp (Equiv.subRight (1 : ZMod n))]; simp
  have h2 : ∑ j, conj (a j) * b (j - 1) = ∑ j, conj (a (j + 1)) * b j := by
    rw [← Equiv.sum_comp (Equiv.addRight (1 : ZMod n))]; simp
  have L : ∑ j, conj (a j) * (b j - (b (j + 1) + b (j - 1)) / 2)
      = ∑ j, conj (a j) * b j - (∑ j, conj (a j) * b (j + 1) + ∑ j, conj (a j) * b (j - 1)) / 2 := by
    rw [add_div, Finset.sum_div, Finset.sum_div, ← Finset.sum_add_distrib,
      ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl; intros; ring
  have R : ∑ j, (conj (a j) - (conj (a (j + 1)) + conj (a (j - 1))) / 2) * b j
      = ∑ j, conj (a j) * b j - (∑ j, conj (a (j + 1)) * b j + ∑ j, conj (a (j - 1)) * b j) / 2 := by
    rw [add_div, Finset.sum_div, Finset.sum_div, ← Finset.sum_add_distrib,
      ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl; intros; ring
  rw [L, R, h1, h2]; ring

/-- 時間変化の法則 `dψ/dt = -iGψ` に従い、`G` が自己共役なら、割合の合計 `∑|ψ_j|²` は時間によらない。
（波に掛ける数 `r_k` が実数であることは、`G` が自己共役であることにあたる。） -/
theorem normSq_conserved (G : Module.End ℂ (V n)) (hG : SelfAdjoint G) (ψ : ℝ → V n)
    (hψ : ∀ t j, HasDerivAt (fun t => ψ t j) (-I * G (ψ t) j) t) (t : ℝ) :
    ∑ j, normSq (ψ t j) = ∑ j, normSq (ψ 0 j) := by
  -- N(t) = ∑ conj(ψ_j) ψ_j の微分は 0
  let N : ℝ → ℂ := fun t => ∑ j, conj (ψ t j) * ψ t j
  have hN : ∀ t, HasDerivAt N 0 t := by
    intro t
    have hsum : HasDerivAt N (∑ j, (conj (-I * G (ψ t) j) * ψ t j
        + conj (ψ t j) * (-I * G (ψ t) j))) t := by
      apply HasDerivAt.fun_sum; intro j _
      have hc : HasDerivAt (fun t => conj (ψ t j)) (conj (-I * G (ψ t) j)) t :=
        (hψ t j).star
      exact hc.mul (hψ t j)
    convert hsum using 1
    have := hG (ψ t) (ψ t)
    simp only [inner] at this
    simp only [map_mul, map_neg, Complex.conj_I, neg_neg, Finset.sum_add_distrib]
    have e1 : ∑ j, I * conj (G (ψ t) j) * ψ t j = I * ∑ j, conj (G (ψ t) j) * ψ t j := by
      rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intros; ring
    have e2 : ∑ j, conj (ψ t j) * (-I * G (ψ t) j) = -I * ∑ j, conj (ψ t j) * G (ψ t) j := by
      rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intros; ring
    rw [e1, e2, this]; ring
  have hconst : N t = N 0 := by
    have hd : Differentiable ℝ N := fun t => (hN t).differentiableAt
    exact is_const_of_deriv_eq_zero hd (fun t => (hN t).deriv) t 0
  have : (∑ j, normSq (ψ t j) : ℂ) = ∑ j, normSq (ψ 0 j) := by
    push_cast; simp_rw [Complex.normSq_eq_conj_mul_self]; exact hconst
  exact_mod_cast this

/-! ## 波数が速さを決める（近似の誤差評価） -/

/-- 加法定理による展開 `cos αk = cos αk₀ cos αΔk - sin αk₀ sin αΔk`
（記事の近似 `cos αΔk ≒ 1, sin αΔk ≒ αΔk` の前の、厳密な式）。 -/
theorem cos_expand (a h : ℝ) : Real.cos (a + h) = Real.cos a * Real.cos h - Real.sin a * Real.sin h :=
  Real.cos_add a h

/-- 近似 `1 - cos αk ≒ (1 - cos αk₀) + αΔk sin αk₀` の誤差は `αΔk` の2乗の程度：
`|h| ≤ 1` のとき誤差は `h²/2 + |h|³/6 + 5h⁴/96` 以下。 -/
theorem cos_linear_approx (a h : ℝ) (hh : |h| ≤ 1) :
    |(1 - Real.cos (a + h)) - ((1 - Real.cos a) + h * Real.sin a)|
      ≤ h ^ 2 / 2 + |h| ^ 3 / 6 + |h| ^ 4 * (5 / 96) := by
  have e : (1 - Real.cos (a + h)) - ((1 - Real.cos a) + h * Real.sin a)
      = Real.cos a * (1 - Real.cos h) + Real.sin a * (Real.sin h - h) := by
    rw [Real.cos_add]; ring
  rw [e]
  have c1 : 0 ≤ 1 - Real.cos h := by linarith [Real.cos_le_one h]
  have c2 : 1 - Real.cos h ≤ h ^ 2 / 2 := by linarith [Real.one_sub_sq_div_two_le_cos (x := h)]
  have s1 : |Real.sin h - h| ≤ |h| ^ 3 / 6 + |h| ^ 4 * (5 / 96) := by
    have := Real.sin_bound hh
    calc |Real.sin h - h| = |(Real.sin h - (h - h ^ 3 / 6)) - h ^ 3 / 6| := by ring_nf
      _ ≤ |Real.sin h - (h - h ^ 3 / 6)| + |h ^ 3 / 6| := abs_sub _ _
      _ ≤ |h| ^ 4 * (5 / 96) + |h| ^ 3 / 6 := by
        gcongr; rw [abs_div, abs_pow]; norm_num
      _ = _ := by ring
  calc |Real.cos a * (1 - Real.cos h) + Real.sin a * (Real.sin h - h)|
      ≤ |Real.cos a * (1 - Real.cos h)| + |Real.sin a * (Real.sin h - h)| := abs_add_le _ _
    _ = |Real.cos a| * (1 - Real.cos h) + |Real.sin a| * |Real.sin h - h| := by
        rw [abs_mul, abs_mul, abs_of_nonneg c1]
    _ ≤ 1 * (h ^ 2 / 2) + 1 * (|h| ^ 3 / 6 + |h| ^ 4 * (5 / 96)) := by
        gcongr
        · exact Real.abs_cos_le_one a
        · exact Real.abs_sin_le_one a
    _ = _ := by ring

/-- 図の数値：`n = 256` で `150 sin(2π·8/256)` は約 29（29 と 30 の間）。 -/
theorem drift_k8 : 29 < 150 * Real.sin (2 * π * 8 / 256) ∧ 150 * Real.sin (2 * π * 8 / 256) < 30 := by
  have hx : 2 * π * 8 / 256 = π / 16 := by ring
  rw [hx]
  have hp1 := Real.pi_gt_d6; have hp2 := Real.pi_lt_d6
  have hpos : 0 < π / 16 := by positivity
  have hle : |π / 16| ≤ 1 := by rw [abs_of_pos hpos]; linarith
  have hb := Real.sin_bound hle
  rw [abs_of_pos hpos] at hb
  have hb' := abs_le.mp hb
  constructor
  · nlinarith [hb'.1, sq_nonneg (π / 16), pow_pos hpos 3, pow_pos hpos 4]
  · nlinarith [hb'.2, sq_nonneg (π / 16), pow_pos hpos 3, pow_pos hpos 4]

/-- 図の数値：`150 sin(2π·16/256)` は約 57（57 と 58 の間）。 -/
theorem drift_k16 : 57 < 150 * Real.sin (2 * π * 16 / 256) ∧ 150 * Real.sin (2 * π * 16 / 256) < 58 := by
  have hx : 2 * π * 16 / 256 = π / 8 := by ring
  rw [hx]
  have hp1 := Real.pi_gt_d6; have hp2 := Real.pi_lt_d6
  have hpos : 0 < π / 8 := by positivity
  have hle : |π / 8| ≤ 1 := by rw [abs_of_pos hpos]; linarith
  have hb := Real.sin_bound hle
  rw [abs_of_pos hpos] at hb
  have hb' := abs_le.mp hb
  constructor
  · nlinarith [hb'.1, sq_nonneg (π / 8), pow_pos hpos 3, pow_pos hpos 4]
  · nlinarith [hb'.2, sq_nonneg (π / 8), pow_pos hpos 3, pow_pos hpos 4]

end GCA
