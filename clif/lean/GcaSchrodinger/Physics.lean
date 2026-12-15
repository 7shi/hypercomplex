/-
記事「モデルを物理として読む」以降の節のうち、等式・不等式として確かめられる部分。
物理としての読み方（位置・運動量・確率とみなすこと）そのものは定義であり、証明の対象ではない。
ここでは、その読み方のもとで記事が行う換算の計算が正しいことを確かめる。
-/
import GcaSchrodinger.Energy
import GcaSchrodinger.Algebra

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA.Physics

/-! ## 換算の代数（ε, η, τ, n は正の実数） -/

section Conversion

variable (ε η τ : ℝ) (N : ℝ) (hε : 0 < ε) (hη : 0 < η) (hτ : 0 < τ) (hN : 0 < N)

/-- 位相差の角度 `α = 2π/n`。 -/
noncomputable def α : ℝ := 2 * π / N
/-- 換算プランク定数 `ħ = εη/α`。 -/
noncomputable def hbar : ℝ := ε * η / α N
/-- 質量 `m = ητ/(εα)`。 -/
noncomputable def mass : ℝ := η * τ / (ε * α N)

include hε hη hτ hN

lemma α_pos : 0 < α N := by unfold α; have := Real.pi_pos; positivity

/-- `ħ = εηn/(2π)`。 -/
theorem hbar_eq : hbar ε η N = ε * η * N / (2 * π) := by
  have := Real.pi_pos.ne'
  simp only [hbar, α]; field_simp

/-- `m = ħτ/ε²`。 -/
theorem mass_eq : mass ε η τ N = hbar ε η N * τ / ε ^ 2 := by
  have := (α_pos ε η τ N hε hη hτ hN).ne'
  simp only [mass, hbar]; field_simp

/-- `α = εη/ħ`。 -/
theorem α_eq : α N = ε * η / hbar ε η N := by
  have := (α_pos ε η τ N hε hη hτ hN).ne'
  simp only [hbar]; field_simp

/-- 物質波：`p = ηk`, `λ = εn/k` なら `pλ = 2πħ`（`k ≠ 0`）。 -/
theorem p_mul_lambda (k : ℝ) (hk : k ≠ 0) : (η * k) * (ε * N / k) = 2 * π * hbar ε η N := by
  rw [hbar_eq ε η τ N hε hη hτ hN]
  have := Real.pi_pos.ne'
  field_simp

/-- 波長と波数：`λ = n/k` なら `kλ = n`。 -/
theorem k_mul_lambda (k : ℝ) (hk : k ≠ 0) : k * (N / k) = N := by field_simp

/-- 位相の角度を位置・運動量で：`αj = η x_j/ħ`, `αk = ε p_k/ħ`。 -/
theorem angle_position (j : ℝ) : α N * j = η * (ε * j) / hbar ε η N := by
  rw [α_eq ε η τ N hε hη hτ hN]
  have : hbar ε η N ≠ 0 := by
    rw [hbar_eq ε η τ N hε hη hτ hN]; have := Real.pi_pos; positivity
  field_simp

theorem angle_momentum (k : ℝ) : α N * k = ε * (η * k) / hbar ε η N := by
  rw [α_eq ε η τ N hε hη hτ hN]
  have : hbar ε η N ≠ 0 := by
    rw [hbar_eq ε η τ N hε hη hτ hN]; have := Real.pi_pos; positivity
  field_simp

/-- 不確定性の換算：`εη · n/(4π) = ħ/2`。 -/
theorem bound_conversion : ε * η * (N / (4 * π)) = hbar ε η N / 2 := by
  rw [hbar_eq ε η τ N hε hη hτ hN]; have := Real.pi_pos.ne'; field_simp; ring

/-- 不確定性関係の換算：`σ_j σ_k ≥ n/(4π)(1 - (ασ_k)²/2)` から、
`σ_x = εσ_j`, `σ_p = ησ_k` について `σ_x σ_p ≥ ħ/2 (1 - (εσ_p/ħ)²/2)`。 -/
theorem uncertainty_conversion (σj σk : ℝ)
    (h : N / (4 * π) * (1 - (α N * σk) ^ 2 / 2) ≤ σj * σk) :
    hbar ε η N / 2 * (1 - (ε * (η * σk) / hbar ε η N) ^ 2 / 2) ≤ (ε * σj) * (η * σk) := by
  rw [← angle_momentum ε η τ N hε hη hτ hN, ← bound_conversion ε η τ N hε hη hτ hN]
  have hεη : 0 < ε * η := mul_pos hε hη
  calc ε * η * (N / (4 * π)) * (1 - (α N * σk) ^ 2 / 2)
      = ε * η * (N / (4 * π) * (1 - (α N * σk) ^ 2 / 2)) := by ring
    _ ≤ ε * η * (σj * σk) := mul_le_mul_of_nonneg_left h hεη.le
    _ = (ε * σj) * (η * σk) := by ring

/-- 時間の換算：`ħ/(2τ) = ħ²/(2mε²)`（`m = ħτ/ε²`）。 -/
theorem kinetic_coeff : hbar ε η N / (2 * τ) = hbar ε η N ^ 2 / (2 * mass ε η τ N * ε ^ 2) := by
  rw [mass_eq ε η τ N hε hη hτ hN]
  have : hbar ε η N ≠ 0 := by
    rw [hbar_eq ε η τ N hε hη hτ hN]; have := Real.pi_pos; positivity
  field_simp

/-- 運動のエネルギー：`(ħ/τ)(αk)²/2 = p²/(2m)`（`p = ηk`）。 -/
theorem kinetic_energy (k : ℝ) :
    hbar ε η N / τ * (α N * k) ^ 2 / 2 = (η * k) ^ 2 / (2 * mass ε η τ N) := by
  have hα := (α_pos ε η τ N hε hη hτ hN).ne'
  simp only [mass, hbar]; field_simp

/-- 目盛りを細かくするときの関係：`η = 2πħ/(εn)`, `τ = mε²/ħ`。 -/
theorem refine_relations :
    η = 2 * π * hbar ε η N / (ε * N) ∧ τ = mass ε η τ N * ε ^ 2 / hbar ε η N := by
  have : hbar ε η N ≠ 0 := by
    rw [hbar_eq ε η τ N hε hη hτ hN]; have := Real.pi_pos; positivity
  constructor
  · rw [hbar_eq ε η τ N hε hη hτ hN]; have := Real.pi_pos.ne'; field_simp
  · rw [mass_eq ε η τ N hε hη hτ hN]; field_simp

/-- とびとびのエネルギーの係数合わせ：`E₀ = ħ/τ`、`Ω = E₀α/ħ` とすると、
`Q²` の係数 `E₀η²/(2ħ²)` は `mΩ²/2` に等しい。 -/
theorem oscillator_coeff :
    let E0 := hbar ε η N / τ
    let Ω := E0 * α N / hbar ε η N
    mass ε η τ N * Ω ^ 2 / 2 = E0 * η ^ 2 / (2 * hbar ε η N ^ 2) := by
  intro E0 Ω
  have hα := (α_pos ε η τ N hε hη hτ hN).ne'
  simp only [E0, Ω, mass, hbar]; field_simp

end Conversion

/-! ## 時間変化の法則の換算と n 準位系でのシュレーディンガー方程式 -/

variable {n : ℕ} [NeZero n]

/-- `ħ/τ · G₀` の j 番の成分は `-ħ²/(2mε²) (ψ_{j+1} - 2ψ_j + ψ_{j-1})`
（`ħ/(2τ) = ħ²/(2mε²)` を使った書き換え。近似を含まない）。 -/
theorem schrodinger_n_level (c : ℂ) (ψ : V n) (j : ZMod n) :
    c * G0 ψ j = -(c / 2) * (ψ (j + 1) - 2 * ψ j + ψ (j - 1)) := by
  rw [G0_apply]; ring

/-- 換算した法則：`dψ/dt = -(i/τ)Gψ` と `iħ dψ/dt = (ħ/τ)Gψ` は同値（`ħ ≠ 0`）。 -/
theorem law_conversion (ħ τ : ℝ) (hħ : ħ ≠ 0) (dψ Gψ : ℂ) :
    dψ = -(I / τ) * Gψ ↔ I * ħ * dψ = (ħ / τ : ℂ) * Gψ := by
  have hħ' : (ħ : ℂ) ≠ 0 := by exact_mod_cast hħ
  constructor
  · intro h; rw [h]; field_simp; ring_nf; rw [I_sq]; ring
  · intro h
    have : dψ = (I * ħ)⁻¹ * ((ħ / τ : ℂ) * Gψ) := by
      rw [← h, ← mul_assoc, inv_mul_cancel₀ (mul_ne_zero I_ne_zero hħ'), one_mul]
    rw [this]; field_simp; ring_nf; rw [I_sq]; ring

/-! ## 正準交換関係 -/

/-- 規則 `ZX = ωXZ` の書き換え：`(Z-1)(X-1) - (X-1)(Z-1) = ZX - XZ = (ω-1)XZ`。 -/
theorem commutator_ZX :
    ((Z : Module.End ℂ (V n)) - 1) * (X - 1) - (X - 1) * (Z - 1) = Z * X - X * Z ∧
    (Z : Module.End ℂ (V n)) * X - X * Z = (ω n - 1) • (X * Z) :=
  GCA.Abstract.commutator_identity X Z (ω n) ZX_eq

/-- 1点の並びでは成り立たない：位置 `x_0 = 0` を掛ける `Q` と、**どんな**線形な `P` についても、
`(QP - PQ)u_0` の 0 番の成分は 0 で、`iħ u_0` の 0 番の成分 `iħ` とは異なる（`ħ ≠ 0`）。 -/
theorem ccr_fails_u0 (x : ZMod n → ℝ) (hx : x 0 = 0) (P : Module.End ℂ (V n)) (ħ : ℝ) (hħ : ħ ≠ 0) :
    let Q := diag (fun j => (x j : ℂ))
    (Q * P - P * Q) (u 0) 0 = 0 ∧ (I * ħ) * u (0 : ZMod n) 0 ≠ 0 := by
  intro Q
  classical
  constructor
  · have hQu : Q (u 0) = 0 := by
      ext j; simp only [Q, diag_apply, u, Pi.single_apply, Pi.zero_apply]
      split_ifs with h
      · subst h; simp [hx]
      · simp
    simp [Module.End.mul_apply, hQu, Q, hx]
  · simp [u, hħ, I_ne_zero]

/-- 小さな角度での近似 `e^{iθ} ≒ 1 + iθ` の誤差：`|θ| ≤ 1` なら `|e^{iθ} - 1 - iθ| ≤ θ²`。 -/
theorem exp_I_approx (θ : ℝ) (hθ : |θ| ≤ 1) : ‖exp (θ * I) - 1 - θ * I‖ ≤ θ ^ 2 := by
  have h : ‖(θ : ℂ) * I‖ = |θ| := by simp
  have := Complex.norm_exp_sub_one_sub_id_le (x := (θ : ℂ) * I) (by rw [h]; exact hθ)
  rwa [h, sq_abs] at this

/-! ## 目盛りを細かくした先（関数の微分） -/

/-- 運動量の操作 `P = -iħ d/dx` について、`e^{ipx/ħ}` は `p` 倍される。 -/
theorem P_plane_wave (ħ p : ℝ) (hħ : ħ ≠ 0) (x : ℝ) :
    -(I * ħ) * deriv (fun y : ℝ => exp (I * p * y / ħ)) x = p * exp (I * p * x / ħ) := by
  have hħ' : (ħ : ℂ) ≠ 0 := by exact_mod_cast hħ
  have hd : HasDerivAt (fun y : ℝ => exp (I * p * y / ħ)) (exp (I * p * x / ħ) * (I * p / ħ)) x := by
    have h1 : HasDerivAt (fun y : ℝ => I * p * (y : ℂ) / ħ) (I * p / ħ) x := by
      have := ((hasDerivAt_id x).ofReal_comp).const_mul (I * p / ħ)
      convert this using 1
      · ext y; simp; ring
      · simp
    exact h1.cexp
  rw [hd.deriv]
  field_simp
  ring_nf
  rw [I_sq]; ring

/-- 正準交換関係（積の微分法）：`Q` を `x` を掛ける操作、`P = -iħ d/dx` とすると
`(QP - PQ)ψ = iħψ`。 -/
theorem ccr_continuum (ħ : ℝ) (ψ : ℝ → ℂ) (x : ℝ) (hψ : DifferentiableAt ℝ ψ x) :
    (x : ℂ) * (-(I * ħ) * deriv ψ x) - (-(I * ħ) * deriv (fun y : ℝ => (y : ℂ) * ψ y) x)
      = I * ħ * ψ x := by
  have hd : HasDerivAt (fun y : ℝ => (y : ℂ) * ψ y) (1 * ψ x + (x : ℂ) * deriv ψ x) x := by
    have h1 : HasDerivAt (fun y : ℝ => (y : ℂ)) 1 x := (hasDerivAt_id x).ofReal_comp
    exact h1.mul hψ.hasDerivAt
  rw [hd.deriv]; ring

/-! ## 数値の見積もり（記事の有効数字の範囲で） -/

/-- `n/(4π)` は `n = 256` で約 `20.37`。 -/
theorem bound_256 : 20.365 < (256 : ℝ) / (4 * π) ∧ (256 : ℝ) / (4 * π) < 20.375 := by
  have h1 := Real.pi_gt_d4
  have h2 := Real.pi_lt_d4
  have hp := Real.pi_pos
  constructor
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · rw [div_lt_iff₀ (by positivity)]; nlinarith

/-- 宇宙の直径とプランク長さからの見積もり：`8.8×10²⁶ / 1.6×10⁻³⁵ = 5.5×10⁶¹`。 -/
theorem n_estimate : (8.8e26 : ℝ) / 1.6e-35 = 5.5e61 := by norm_num

/-- `α = 2π/n ≒ 1.1×10⁻⁶¹`（`1.05×10⁻⁶¹ < α < 1.15×10⁻⁶¹`）。 -/
theorem α_estimate : 1.05e-61 < 2 * π / (5.5e61 : ℝ) ∧ 2 * π / (5.5e61 : ℝ) < 1.15e-61 := by
  have h1 := Real.pi_gt_d2
  have h2 := Real.pi_lt_d2
  constructor
  · rw [lt_div_iff₀ (by norm_num)]; nlinarith
  · rw [div_lt_iff₀ (by norm_num)]; nlinarith

/-- `η = 2πħ/(εn) ≒ 7.5×10⁻⁶¹`（`ħ = 1.05×10⁻³⁴`, `εn = 8.8×10²⁶`。
`7.45×10⁻⁶¹ < η < 7.55×10⁻⁶¹`）。 -/
theorem η_estimate :
    7.45e-61 < 2 * π * 1.05e-34 / (8.8e26 : ℝ) ∧ 2 * π * 1.05e-34 / (8.8e26 : ℝ) < 7.55e-61 := by
  have h1 := Real.pi_gt_d2
  have h2 := Real.pi_lt_d2
  constructor
  · rw [lt_div_iff₀ (by norm_num)]; nlinarith
  · rw [div_lt_iff₀ (by norm_num)]; nlinarith

end GCA.Physics
