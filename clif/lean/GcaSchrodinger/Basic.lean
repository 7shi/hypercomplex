/-
# 基本設定：n 準位系の並びと基本操作 X, Z

記事「gca-schrodinger.md」の節
「n次の一般化クリフォード代数とn準位系」「2つの文字の入れ替え」に対応する。

並び ψ = (ψ_0, …, ψ_{n-1}) を、番号 `ZMod n` から複素数への関数として表す。
番号を `ZMod n` に取ると、「n-1 番の次は 0 番に戻る」という文字盤の構造がそのまま入る。
-/
import Mathlib.Analysis.SpecialFunctions.Complex.CircleAddChar
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.ZMod.ValMinAbs
import Mathlib.RingTheory.RootsOfUnity.Complex
import Mathlib.NumberTheory.LegendreSymbol.AddCharacter

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA

variable {n : ℕ} [NeZero n]

/-! ## 1の n 乗根による位相 -/

/-- `e j = ω^j = exp(2πi j / n)`。`ZMod n` 上の加法指標として定義する。 -/
noncomputable def e (j : ZMod n) : ℂ := ZMod.stdAddChar j

/-- 位相差 `ω = e^{2πi/n}`。 -/
noncomputable def ω (n : ℕ) [NeZero n] : ℂ := e (1 : ZMod n)

lemma e_add (a b : ZMod n) : e (a + b) = e a * e b :=
  AddChar.map_add_eq_mul _ a b

@[simp] lemma e_zero : e (0 : ZMod n) = 1 := AddChar.map_zero_eq_one _

lemma e_intCast (j : ℤ) : e (j : ZMod n) = exp (2 * π * I * j / n) :=
  ZMod.stdAddChar_coe j

lemma ω_eq : ω n = exp (2 * π * I / n) := by
  have := e_intCast (n := n) 1
  simpa [ω] using this

lemma norm_e (a : ZMod n) : ‖e a‖ = 1 := by
  simp [e, ZMod.stdAddChar_apply]

lemma e_mul_e_neg (a : ZMod n) : e a * e (-a) = 1 := by
  rw [← e_add]; simp

lemma e_neg (a : ZMod n) : e (-a) = conj (e a) := by
  have h1 := e_mul_e_neg a
  have h2 : e a * conj (e a) = 1 := by
    rw [Complex.mul_conj']; simp [norm_e]
  have hne : e a ≠ 0 := by
    intro h; simp [h] at h1
  exact mul_left_cancel₀ hne (h1.trans h2.symm)

lemma conj_e (a : ZMod n) : conj (e a) = e (-a) := (e_neg a).symm

lemma normSq_e (a : ZMod n) : normSq (e a) = 1 := by
  rw [Complex.normSq_eq_norm_sq, norm_e]; norm_num

lemma e_nsmul (m : ℕ) (a : ZMod n) : e (m • a) = e a ^ m :=
  AddChar.map_nsmul_eq_pow _ m a

lemma e_pow_n (a : ZMod n) : e a ^ n = 1 := by
  rw [← e_nsmul]; simp

lemma e_natCast (m : ℕ) : e (m : ZMod n) = ω n ^ m := by
  rw [ω, ← e_nsmul]; simp

/-- `ω^n = 1`。 -/
lemma ω_pow_n : ω n ^ n = 1 := e_pow_n 1

/-- `ω = e^{2πi/n}` は 1 の原始 n 乗根。 -/
lemma ω_isPrimitiveRoot : IsPrimitiveRoot (ω n) n := by
  rw [ω_eq]; exact Complex.isPrimitiveRoot_exp n (NeZero.ne n)

/-- 指標の直交性：`∑_x ω^{x b} = n`（`b = 0`）、`0`（それ以外）。 -/
lemma sum_e_mul (b : ZMod n) :
    ∑ x : ZMod n, e (x * b) = if b = 0 then (n : ℂ) else 0 := by
  classical
  have := AddChar.sum_mulShift (ψ := (ZMod.stdAddChar : AddChar (ZMod n) ℂ)) b
    (ZMod.isPrimitive_stdAddChar n)
  simpa [e, ZMod.card] using this

/-- 位相の角度：`e j = exp(i · 2π j̃ / n)`、`j̃` は原点の両側に振った番号 `valMinAbs`。 -/
lemma e_eq_exp_valMinAbs (j : ZMod n) :
    e j = exp (((2 * π * j.valMinAbs / n : ℝ) : ℂ) * I) := by
  conv_lhs => rw [← ZMod.coe_valMinAbs j]
  rw [e_intCast]; congr 1; push_cast; ring

/-- 位相 `e j` の実部は `cos(2π j̃ / n)`。 -/
lemma re_e (j : ZMod n) : (e j).re = Real.cos (2 * π * j.valMinAbs / n) := by
  rw [e_eq_exp_valMinAbs, Complex.exp_ofReal_mul_I_re]

/-- 位相 `e j` の虚部は `sin(2π j̃ / n)`。 -/
lemma im_e (j : ZMod n) : (e j).im = Real.sin (2 * π * j.valMinAbs / n) := by
  rw [e_eq_exp_valMinAbs, Complex.exp_ofReal_mul_I_im]

/-- `ω^j + ω^{-j} = 2 cos(2π j̃/n)`。 -/
lemma e_add_e_neg (j : ZMod n) :
    e j + e (-j) = (2 * Real.cos (2 * π * j.valMinAbs / n) : ℝ) := by
  rw [e_neg, Complex.add_conj, re_e]

/-- `ω^{-j} - ω^{j} = -2i sin(2π j̃/n)`。 -/
lemma e_neg_sub_e (j : ZMod n) :
    e (-j) - e j = -(2 * I) * (Real.sin (2 * π * j.valMinAbs / n) : ℝ) := by
  have h : conj (e j) - e j = -(2 * I) * ((e j).im : ℂ) := by
    apply Complex.ext <;> simp [Complex.conj_re, Complex.conj_im] <;> try ring
  rw [e_neg, h, im_e]

/-! ## 並びと基本操作 -/

/-- 並び（複素数 n 個の組）。 -/
abbrev V (n : ℕ) := ZMod n → ℂ

/-- 操作 `X`（ずらす）：j 番には j-1 番にあった数が来る。 -/
noncomputable def X : Module.End ℂ (V n) := LinearMap.funLeft ℂ ℂ (fun j : ZMod n => j - 1)

/-- `X` の逆向き：j 番には j+1 番にあった数が来る。 -/
noncomputable def Xinv : Module.End ℂ (V n) := LinearMap.funLeft ℂ ℂ (fun j : ZMod n => j + 1)

/-- 成分ごとに数 `d j` を掛ける操作。 -/
noncomputable def diag (d : ZMod n → ℂ) : Module.End ℂ (V n) where
  toFun ψ j := d j * ψ j
  map_add' ψ χ := by ext j; simp [mul_add]
  map_smul' c ψ := by ext j; simp; ring

/-- 操作 `Z`（回す）：j 番の成分に `ω^j` を掛ける。 -/
noncomputable def Z : Module.End ℂ (V n) := diag e

/-- `Z` の逆向き：j 番の成分に `ω^{-j}` を掛ける。 -/
noncomputable def Zinv : Module.End ℂ (V n) := diag (fun j => e (-j))

@[simp] lemma X_apply (ψ : V n) (j : ZMod n) : X ψ j = ψ (j - 1) := rfl
@[simp] lemma Xinv_apply (ψ : V n) (j : ZMod n) : Xinv ψ j = ψ (j + 1) := rfl
@[simp] lemma diag_apply (d : ZMod n → ℂ) (ψ : V n) (j : ZMod n) :
    diag d ψ j = d j * ψ j := rfl
@[simp] lemma Z_apply (ψ : V n) (j : ZMod n) : Z ψ j = e j * ψ j := rfl
@[simp] lemma Zinv_apply (ψ : V n) (j : ZMod n) : Zinv ψ j = e (-j) * ψ j := rfl

lemma X_pow_apply (m : ℕ) (ψ : V n) (j : ZMod n) : (X ^ m) ψ j = ψ (j - m) := by
  induction m generalizing ψ with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, Module.End.mul_apply, ih]
    simp only [X_apply]; congr 1; push_cast; ring

lemma Z_pow_apply (m : ℕ) (ψ : V n) (j : ZMod n) : (Z ^ m) ψ j = e j ^ m * ψ j := by
  induction m generalizing ψ with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, Module.End.mul_apply, ih]; simp; ring

/-- 記事の式 `X^n = 1`。 -/
theorem X_pow_n : (X : Module.End ℂ (V n)) ^ n = 1 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp [X_pow_apply, ZMod.natCast_self]

/-- 記事の式 `Z^n = 1`。 -/
theorem Z_pow_n : (Z : Module.End ℂ (V n)) ^ n = 1 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp [Z_pow_apply, e_pow_n]

/-- 記事の式 `ZX = ωXZ`（n 準位系の基本操作が満たす関係）。 -/
theorem ZX_eq : (Z : Module.End ℂ (V n)) * X = ω n • (X * Z) := by
  refine LinearMap.ext fun ψ => funext fun j => ?_
  simp only [Module.End.mul_apply, Z_apply, X_apply, LinearMap.smul_apply, Pi.smul_apply,
    smul_eq_mul, ω]
  have : e j = e (1 : ZMod n) * e (j - 1) := by rw [← e_add]; congr 1; ring
  rw [this]; ring

theorem X_mul_Xinv : (X : Module.End ℂ (V n)) * Xinv = 1 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp

theorem Xinv_mul_X : (Xinv : Module.End ℂ (V n)) * X = 1 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp

theorem Z_mul_Zinv : (Z : Module.End ℂ (V n)) * Zinv = 1 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp only [Module.End.mul_apply, Z_apply, Zinv_apply, Module.End.one_apply]
  rw [← mul_assoc, e_mul_e_neg, one_mul]

theorem Zinv_mul_Z : (Zinv : Module.End ℂ (V n)) * Z = 1 := by
  refine LinearMap.ext fun ψ => funext fun j => ?_; simp only [Module.End.mul_apply, Z_apply, Zinv_apply, Module.End.one_apply]
  rw [← mul_assoc, mul_comm (e (-j)), e_mul_e_neg, one_mul]

/-- `X^{-1} = X^{n-1}`（`X` だけで書ける）。 -/
theorem Xinv_eq_pow : (Xinv : Module.End ℂ (V n)) = X ^ (n - 1) := by
  refine LinearMap.ext fun ψ => funext fun j => ?_
  rw [X_pow_apply]; simp only [Xinv_apply]
  congr 1
  have h1 : 1 ≤ n := Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
  rw [Nat.cast_sub h1]; simp

/-- `Z^{-1} = Z^{n-1}`。 -/
theorem Zinv_eq_pow : (Zinv : Module.End ℂ (V n)) = Z ^ (n - 1) := by
  have h : (Z : Module.End ℂ (V n)) * Z ^ (n - 1) = 1 := by
    rw [← pow_succ']
    have h1 : 1 ≤ n := Nat.one_le_iff_ne_zero.mpr (NeZero.ne n)
    rw [Nat.sub_add_cancel h1, Z_pow_n]
  calc Zinv = Zinv * (Z * Z ^ (n - 1)) := by rw [h, mul_one]
    _ = Z ^ (n - 1) := by rw [← mul_assoc, Zinv_mul_Z, one_mul]

/-! ## 規則を保つ置き換え z → x, x → z⁻¹（操作の版） -/

/-- 置き換えた後の文字 `X' = Z^{-1}`, `Z' = X` も同じ規則 `Z'X' = ω X'Z'` を満たす。 -/
theorem swapped_rule :
    (X : Module.End ℂ (V n)) * Zinv = ω n • (Zinv * X) := by
  -- Z (X Zinv) Z = Z (ω Zinv X) Z ⟺ ZX = ω XZ
  refine LinearMap.ext fun ψ => funext fun j => ?_
  simp only [Module.End.mul_apply, X_apply, Zinv_apply, LinearMap.smul_apply, Pi.smul_apply,
    smul_eq_mul, ω]
  have : e (-(j - 1)) = e (1 : ZMod n) * e (-j) := by rw [← e_add]; congr 1; ring
  rw [this]; ring

end GCA
