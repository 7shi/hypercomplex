/-
# 文字の規則についての代数的な主張

記事の節「交換しない文字の多項式」「3次の一般化クリフォード代数と3準位系」
「規則を保つ置き換え」「正準交換関係」（恒等式の部分）に対応する。

係数を体 `K` に取り、文字は `K` 上の多元環 `R` の元とする（係数はどの文字とも交換する）。
-/
import GcaSchrodinger.DFT

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex

namespace GCA.Abstract

variable {K R : Type*} [Field K] [Ring R] [Algebra K R]

/-- `(ax+bz)^2 = a^2 + b^2`（反交換する2文字の規則のもとで）。 -/
theorem clifford_sq (x z : R) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1) (hzx : z * x = -(x * z))
    (a b : K) : (a • x + b • z) ^ 2 = algebraMap K R (a ^ 2 + b ^ 2) := by
  have hx' : x * x = 1 := by rw [← sq, hx]
  have hz' : z * z = 1 := by rw [← sq, hz]
  rw [sq, add_mul, mul_add, mul_add, smul_mul_smul_comm, smul_mul_smul_comm,
    smul_mul_smul_comm, smul_mul_smul_comm, hx', hz', hzx, map_add, Algebra.algebraMap_eq_smul_one,
    Algebra.algebraMap_eq_smul_one]
  rw [smul_neg, mul_comm b a]
  abel_nf
  simp [sq]

/-- `(xz)^2 = -1`。 -/
theorem xz_sq (x z : R) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1) (hzx : z * x = -(x * z)) :
    (x * z) ^ 2 = -1 := by
  have hx' : x * x = 1 := by rw [← sq, hx]
  have hz' : z * z = 1 := by rw [← sq, hz]
  calc (x * z) ^ 2 = x * (z * x) * z := by noncomm_ring
    _ = -(x * x * (z * z)) := by rw [hzx]; noncomm_ring
    _ = -1 := by rw [hx', hz', mul_one]

/-- `zx = c·xz` のもとで `xxz + xzx + zxx = (1 + c + c²) x²z`。 -/
theorem three_terms (x z : R) (c : K) (hzx : z * x = c • (x * z)) :
    x * x * z + x * z * x + z * x * x = (1 + c + c ^ 2) • (x ^ 2 * z) := by
  have h1 : x * z * x = c • (x * x * z) := by
    rw [mul_assoc, hzx, mul_smul_comm, ← mul_assoc]
  have h2 : z * x * x = c ^ 2 • (x * x * z) := by
    rw [hzx, smul_mul_assoc, mul_assoc, hzx, mul_smul_comm, smul_smul, ← mul_assoc, sq]
  rw [h1, h2, sq x, add_smul, add_smul, one_smul]

/-- `c^3 - 1 = (c - 1)(c^2 + c + 1)`。 -/
theorem cube_factor (c : K) : c ^ 3 - 1 = (c - 1) * (c ^ 2 + c + 1) := by ring

/-- 3次の規則のもとで `(ax+bz)^3 = a^3 + b^3`（`1 + ω + ω² = 0`）。 -/
theorem gca3_cube (x z : R) (ω : K) (hx : x ^ 3 = 1) (hz : z ^ 3 = 1)
    (hzx : z * x = ω • (x * z)) (hω : 1 + ω + ω ^ 2 = 0) (a b : K) :
    (a • x + b • z) ^ 3 = algebraMap K R (a ^ 3 + b ^ 3) := by
  -- z を右へ寄せる規則
  have r1 : x * z * x = ω • (x * x * z) := by
    rw [mul_assoc, hzx, mul_smul_comm, ← mul_assoc]
  have r2 : z * x * x = ω ^ 2 • (x * x * z) := by
    rw [hzx, smul_mul_assoc, mul_assoc, hzx, mul_smul_comm, smul_smul, ← mul_assoc, sq]
  have r3 : z * x * z = ω • (x * z * z) := by rw [hzx, smul_mul_assoc]
  have r4 : z * z * x = ω ^ 2 • (x * z * z) := by
    rw [mul_assoc, hzx, mul_smul_comm, ← mul_assoc, hzx, smul_mul_assoc, smul_smul, sq]
  have hx3 : x * x * x = 1 := by rw [← hx]; noncomm_ring
  have hz3 : z * z * z = 1 := by rw [← hz]; noncomm_ring
  have expand : (a • x + b • z) ^ 3
      = (a ^ 3) • (x * x * x) + (a ^ 2 * b) • (x * x * z + x * z * x + z * x * x)
        + (a * b ^ 2) • (x * z * z + z * x * z + z * z * x) + (b ^ 3) • (z * z * z) := by
    simp only [pow_succ, pow_zero, one_mul, add_mul, mul_add, smul_mul_smul_comm, smul_add]
    simp only [mul_assoc]
    module
  rw [expand, r1, r2, r3, r4, hx3, hz3]
  have e1 : x * x * z + ω • (x * x * z) + ω ^ 2 • (x * x * z)
      = (1 + ω + ω ^ 2) • (x * x * z) := by rw [add_smul, add_smul, one_smul]
  have e2 : x * z * z + ω • (x * z * z) + ω ^ 2 • (x * z * z)
      = (1 + ω + ω ^ 2) • (x * z * z) := by rw [add_smul, add_smul, one_smul]
  rw [e1, e2, hω, zero_smul, zero_smul, smul_zero, smul_zero, add_zero, add_zero,
    map_add, Algebra.algebraMap_eq_smul_one, Algebra.algebraMap_eq_smul_one]

/-- 規則を保つ置き換え：`z` が可逆なら `x z⁻¹ = ω z⁻¹ x` ⟺ `zx = ωxz`。 -/
theorem swap_rule_iff (x z zi : R) (ω : K) (h1 : z * zi = 1) (h2 : zi * z = 1) :
    x * zi = ω • (zi * x) ↔ z * x = ω • (x * z) := by
  constructor
  · intro h
    have := congrArg (fun y => z * y * z) h
    simp only at this
    calc z * x = z * (x * zi) * z := by rw [mul_assoc z, mul_assoc x, h2, mul_one]
      _ = z * (ω • (zi * x)) * z := by rw [h]
      _ = ω • (x * z) := by
        rw [mul_smul_comm, smul_mul_assoc, ← mul_assoc z, h1, one_mul]
  · intro h
    calc x * zi = zi * (z * x) * zi := by rw [← mul_assoc zi, h2, one_mul]
      _ = zi * (ω • (x * z)) * zi := by rw [h]
      _ = ω • (zi * x) := by
        rw [mul_smul_comm, smul_mul_assoc, mul_assoc, mul_assoc, h1, mul_one]

/-- `z^n = 1` なら `z⁻¹ = z^{n-1}` も `n` 乗して `1`。 -/
theorem inv_pow_n {M : Type*} [Monoid M] (z zi : M) (n : ℕ) (h : z * zi = 1) (h' : zi * z = 1)
    (hz : z ^ n = 1) : zi ^ n = 1 := by
  have hc : Commute z zi := by rw [Commute, SemiconjBy, h, h']
  calc zi ^ n = (z ^ n) * zi ^ n := by rw [hz, one_mul]
    _ = (z * zi) ^ n := by rw [hc.mul_pow]
    _ = 1 := by rw [h, one_pow]

/-- 正準交換関係の節の恒等式 `(Z-1)(X-1) - (X-1)(Z-1) = ZX - XZ = (ω-1)XZ`。 -/
theorem commutator_identity (X Z : R) (ω : K) (h : Z * X = ω • (X * Z)) :
    (Z - 1) * (X - 1) - (X - 1) * (Z - 1) = Z * X - X * Z ∧
    Z * X - X * Z = (ω - 1) • (X * Z) := by
  refine ⟨by noncomm_ring, ?_⟩
  rw [h, sub_smul, one_smul]

/-- シュレーディンガー方程式の節：`(1 - cU)(1 - cG₀) = 1 - c(G₀+U) + c² U G₀`
（`c = iδ` とすれば `c² = -δ²`）。 -/
theorem product_identity (U G : R) (c : K) :
    (1 - c • U) * (1 - c • G) = 1 - c • (G + U) + c ^ 2 • (U * G) := by
  simp only [sub_mul, mul_sub, one_mul, mul_one, smul_mul_smul_comm, smul_add, sq]
  abel

end GCA.Abstract

namespace GCA

/-! ## 3次の場合の ω の値 -/

/-- `ω = e^{2πi/3} = (-1 + √3 i)/2`。 -/
theorem ω_three : ω 3 = (-1 + Real.sqrt 3 * I) / 2 := by
  rw [ω_eq]
  have : (2 * π * I / (3 : ℕ) : ℂ) = (2 * π / 3 : ℝ) * I := by push_cast; ring
  rw [this, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
  have hc : Real.cos (2 * π / 3) = -1 / 2 := by
    have : 2 * π / 3 = π - π / 3 := by ring
    rw [this, Real.cos_pi_sub, Real.cos_pi_div_three]; ring
  have hs : Real.sin (2 * π / 3) = Real.sqrt 3 / 2 := by
    have : 2 * π / 3 = π - π / 3 := by ring
    rw [this, Real.sin_pi_sub, Real.sin_pi_div_three]
  rw [hc, hs]; push_cast; ring

/-- `1 + ω + ω² = 0`（`n = 3`）。 -/
theorem one_add_ω_add_ω_sq_three : 1 + ω 3 + ω 3 ^ 2 = 0 := by
  have h := (ω_isPrimitiveRoot (n := 3)).geom_sum_eq_zero (by norm_num)
  simpa [Finset.sum_range_succ, add_assoc] using h

/-- 一般の n で、1 の n 乗根の和は 0（`n ≥ 2`）。 -/
theorem sum_roots_zero {n : ℕ} [NeZero n] (hn : 1 < n) :
    ∑ j ∈ Finset.range n, ω n ^ j = 0 :=
  (ω_isPrimitiveRoot (n := n)).geom_sum_eq_zero hn

/-! ## 2準位系の注意「一般の角度の回転とSU(2)」 -/

section TwoLevel

local notation "X₂" => (X : Module.End ℂ (V 2))
local notation "Z₂" => (Z : Module.End ℂ (V 2))

lemma X2_sq : X₂ ^ 2 = 1 := X_pow_n
lemma Z2_sq : Z₂ ^ 2 = 1 := Z_pow_n
lemma ZX2 : Z₂ * X₂ = -(X₂ * Z₂) := by rw [ZX_eq, ω_two]; exact neg_one_smul ℂ (X₂ * Z₂)

/-- `(XZ)² = -1`。 -/
theorem XZ_sq : (X₂ * Z₂) ^ 2 = -1 :=
  Abstract.xz_sq X₂ Z₂ X2_sq Z2_sq ZX2

/-- `XZ(ψ₀,ψ₁) = (-ψ₁, ψ₀)`。 -/
theorem XZ_apply (ψ : V 2) : (X₂ * Z₂) ψ 0 = -ψ 1 ∧ (X₂ * Z₂) ψ 1 = ψ 0 := by
  have h1 : e (1 : ZMod 2) = -1 := ω_two
  constructor
  · simp [Module.End.mul_apply, h1]
  · simp [Module.End.mul_apply]

/-- 角 θ の成分間の回転は `cos θ + sin θ · XZ`。 -/
theorem rotation_between (θ : ℝ) (ψ : V 2) :
    ((Real.cos θ : ℂ) • (1 : Module.End ℂ (V 2)) + (Real.sin θ : ℂ) • (X₂ * Z₂)) ψ 0
      = Real.cos θ * ψ 0 - Real.sin θ * ψ 1 ∧
    ((Real.cos θ : ℂ) • (1 : Module.End ℂ (V 2)) + (Real.sin θ : ℂ) • (X₂ * Z₂)) ψ 1
      = Real.sin θ * ψ 0 + Real.cos θ * ψ 1 := by
  obtain ⟨h0, h1⟩ := XZ_apply ψ
  simp only [LinearMap.add_apply, LinearMap.smul_apply, Pi.add_apply, Pi.smul_apply,
    smul_eq_mul, Module.End.one_apply, h0, h1]
  constructor <;> ring

/-- 位相を逆向きに回す成分内の回転は `cos θ + i sin θ · Z`。 -/
theorem rotation_within (θ : ℝ) (ψ : V 2) :
    ((Real.cos θ : ℂ) • (1 : Module.End ℂ (V 2)) + (I * Real.sin θ) • Z₂) ψ 0
      = exp (θ * I) * ψ 0 ∧
    ((Real.cos θ : ℂ) • (1 : Module.End ℂ (V 2)) + (I * Real.sin θ) • Z₂) ψ 1
      = exp (-(θ * I)) * ψ 1 := by
  have h1 : e (1 : ZMod 2) = -1 := ω_two
  have hneg : exp (-(θ * I)) = Real.cos θ - Real.sin θ * I := by
    rw [show -((θ : ℂ) * I) = ((-θ : ℝ) : ℂ) * I by push_cast; ring, Complex.exp_mul_I]
    simp [← Complex.ofReal_cos, ← Complex.ofReal_sin]; ring
  constructor
  · simp only [LinearMap.add_apply, LinearMap.smul_apply, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, Module.End.one_apply, Z_apply, e_zero]
    rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]; ring
  · simp only [LinearMap.add_apply, LinearMap.smul_apply, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, Module.End.one_apply, Z_apply, h1, hneg]; ring

/-- `iZ`, `iX` も2乗すると `-1`。 -/
theorem iZ_sq : ((I : ℂ) • Z₂) ^ 2 = -1 := by
  rw [smul_pow, Z2_sq, I_sq, neg_one_smul]

theorem iX_sq : ((I : ℂ) • X₂) ^ 2 = -1 := by
  rw [smul_pow, X2_sq, I_sq, neg_one_smul]

/-- `XZ, iZ, iX` は四元数の `i, j, k` と同じ規則 `i² = j² = k² = ijk = -1` に従う。 -/
theorem quaternion_rules :
    let qi := X₂ * Z₂; let qj := (I : ℂ) • Z₂; let qk := (I : ℂ) • X₂
    qi ^ 2 = -1 ∧ qj ^ 2 = -1 ∧ qk ^ 2 = -1 ∧ qi * qj * qk = -1 := by
  intro qi qj qk
  refine ⟨XZ_sq, iZ_sq, iX_sq, ?_⟩
  have hij : qi * qj = qk := by
    simp only [qi, qj, qk, mul_smul_comm, mul_assoc]
    rw [← sq, Z2_sq, mul_one]
  rw [hij, ← sq, iX_sq]

end TwoLevel

/-! ## 3準位系 -/

/-- 3準位系の基本操作が満たす関係（記事の式）。 -/
theorem three_level_relations :
    (X : Module.End ℂ (V 3)) ^ 3 = 1 ∧ (Z : Module.End ℂ (V 3)) ^ 3 = 1 ∧
    (Z : Module.End ℂ (V 3)) * X = ((-1 + Real.sqrt 3 * I) / 2 : ℂ) • (X * Z) :=
  ⟨X_pow_n, Z_pow_n, by rw [ZX_eq, ω_three]⟩

/-- 3準位系の操作で `(aX + bZ)^3 = a^3 + b^3`。 -/
theorem three_level_cube (a b : ℂ) :
    (a • (X : Module.End ℂ (V 3)) + b • Z) ^ 3 = algebraMap ℂ _ (a ^ 3 + b ^ 3) :=
  Abstract.gca3_cube X Z (ω 3) X_pow_n Z_pow_n ZX_eq one_add_ω_add_ω_sq_three a b

end GCA
