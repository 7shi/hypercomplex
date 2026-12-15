/-
# 操作の表し方についての主張

- 「どの場所も同じに扱う」操作（X と交換する線形操作）は X だけで作った操作に限られる（時間変化の節）
- 成分ごとに数を掛ける操作は 1, Z, …, Z^{n-1} の数倍の和（シュレーディンガー方程式の節、証明は記事では省略）
- どの操作も X^a Z^b の数倍の和（注意「SU(3)と九元数」、記事では「知られている」）
- 角度の増え方が一定の成分内の回転は、全体の位相を除いて Z の繰り返しだけ（n準位系の節）
-/
import GcaSchrodinger.DFT

set_option autoImplicit false
open scoped Real
set_option linter.unusedSectionVars false
set_option linter.unusedSimpArgs false

open Complex Finset ComplexConjugate

namespace GCA

variable {n : ℕ} [NeZero n]

lemma X_pow_u0 (m : ℕ) : (X ^ m) (u (0 : ZMod n)) = u (m : ZMod n) := by
  classical
  ext j; simp only [X_pow_apply, u, Pi.single_apply, sub_eq_zero]

lemma sum_u (ψ : V n) : ψ = ∑ i, ψ i • u i := by
  classical
  ext j; simp [u, Pi.single_apply]

/-- X と交換する線形操作は `∑_l c_l X^l` の形（c = T u_0）。 -/
theorem commute_X_eq_poly (T : Module.End ℂ (V n)) (hT : T * X = X * T) :
    T = ∑ l : ZMod n, (T (u 0) l) • X ^ l.val := by
  classical
  have hc : ∀ m : ℕ, T * X ^ m = X ^ m * T := fun m =>
    (Commute.pow_right (show Commute T X from hT) m).eq
  have hTu : ∀ i : ZMod n, T (u i) = (X ^ i.val) (T (u 0)) := by
    intro i
    have := congrArg (fun f => f (u (0 : ZMod n))) (hc i.val)
    simp only [Module.End.mul_apply, X_pow_u0, ZMod.natCast_zmod_val] at this
    exact this
  refine LinearMap.ext fun ψ => funext fun j => ?_
  have hψ : T ψ j = ∑ i, ψ i * T (u 0) (j - i) := by
    conv_lhs => rw [sum_u ψ]
    rw [map_sum, Finset.sum_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [map_smul, hTu, Pi.smul_apply, X_pow_apply, ZMod.natCast_zmod_val, smul_eq_mul]
  rw [hψ]
  simp only [LinearMap.coeFn_sum, Finset.sum_apply, LinearMap.smul_apply, Pi.smul_apply,
    smul_eq_mul, X_pow_apply, ZMod.natCast_zmod_val]
  exact Fintype.sum_equiv (Equiv.subLeft j) _ _ (fun i => by
    simp only [Equiv.subLeft_apply, sub_sub_cancel]; ring)

/-- 成分ごとに数 `d_j` を掛ける操作は `∑_l c_l Z^l`、`c_l = (1/n) ∑_j d_j ω^{-lj}`。 -/
theorem diag_eq_poly_Z (d : ZMod n → ℂ) :
    diag d = ∑ l : ZMod n, ((n : ℂ)⁻¹ * ∑ i, d i * e (-(l * i))) • Z ^ l.val := by
  classical
  refine LinearMap.ext fun ψ => funext fun j => ?_
  simp only [diag_apply, LinearMap.coeFn_sum, Finset.sum_apply, LinearMap.smul_apply,
    Pi.smul_apply, smul_eq_mul, Z_pow_apply]
  have hz : ∀ l : ZMod n, e j ^ l.val = e (l * j) := by
    intro l; rw [← e_nsmul, nsmul_eq_mul, ZMod.natCast_zmod_val, mul_comm]
  simp_rw [hz]
  have : ∀ l : ZMod n, (n : ℂ)⁻¹ * (∑ i, d i * e (-(l * i))) * (e (l * j) * ψ j)
      = (n : ℂ)⁻¹ * ψ j * ∑ i, d i * e (l * (j - i)) := by
    intro l; rw [Finset.mul_sum, Finset.mul_sum, Finset.sum_mul]
    apply Finset.sum_congr rfl; intro i _
    have : e (l * (j - i)) = e (-(l * i)) * e (l * j) := by rw [← e_add]; congr 1; ring
    rw [this]; ring
  simp_rw [this, ← Finset.mul_sum]
  rw [Finset.sum_comm]
  have h2 : ∀ i, ∑ l : ZMod n, d i * e (l * (j - i)) = if j = i then d i * n else 0 := by
    intro i; rw [← Finset.mul_sum, sum_e_mul]
    by_cases h : j = i
    · simp [h]
    · simp [h, sub_eq_zero]
  simp_rw [h2]
  rw [Finset.sum_ite_eq]; simp only [Finset.mem_univ, if_true]
  field_simp [n_ne_zero]
  rw [mul_div_cancel_right₀ _ n_ne_zero]

/-- どの線形操作も `X^a Z^b` の数倍の和として書ける（n 準位系で n² 個）。 -/
theorem span_XaZb (T : Module.End ℂ (V n)) :
    ∃ c : ZMod n → ZMod n → ℂ, T = ∑ a : ZMod n, ∑ b : ZMod n, c a b • (X ^ a.val * Z ^ b.val) := by
  classical
  -- 対角線ごとに分ける：T = ∑_a X^a D_a、D_a は i 番に (T u_i)(i+a) を掛ける操作
  let dg : ZMod n → ZMod n → ℂ := fun a i => T (u i) (i + a)
  have hT : T = ∑ a : ZMod n, X ^ a.val * diag (dg a) := by
    refine LinearMap.ext fun ψ => funext fun j => ?_
    conv_lhs => rw [sum_u ψ]
    simp only [map_sum, map_smul, Finset.sum_apply, Pi.smul_apply, smul_eq_mul,
      LinearMap.coeFn_sum, Module.End.mul_apply, X_pow_apply, diag_apply,
      ZMod.natCast_zmod_val, dg, sub_add_cancel]
    rw [← Equiv.sum_comp (Equiv.subLeft j)]
    simp only [Equiv.subLeft_apply]
    apply Finset.sum_congr rfl; intros; ring
  refine ⟨fun a b => (n : ℂ)⁻¹ * ∑ i, dg a i * e (-(b * i)), ?_⟩
  conv_lhs => rw [hT]
  apply Finset.sum_congr rfl; intro a _
  rw [diag_eq_poly_Z (dg a), Finset.mul_sum]
  apply Finset.sum_congr rfl; intro b _
  rw [mul_smul_comm]

/-- 角度の増え方が一定の成分内の回転（`d_{j+1} = r d_j`）は、全体の位相（定数倍）を除いて
`Z^m` のいずれかに等しい。 -/
theorem constant_increment_is_Z_pow (d : ZMod n → ℂ) (r : ℂ) (hd0 : d 0 ≠ 0)
    (hr : ∀ j, d (j + 1) = r * d j) : ∃ m : ℕ, diag d = d 0 • Z ^ m := by
  have hnat : ∀ k : ℕ, d (k : ZMod n) = r ^ k * d 0 := by
    intro k; induction k with
    | zero => simp
    | succ k ih => push_cast; rw [hr, ih, pow_succ]; ring
  have hrn : r ^ n = 1 := by
    have := hnat n
    simp only [ZMod.natCast_self] at this
    have h' : (r ^ n - 1) * d 0 = 0 := by rw [sub_mul, ← this]; ring
    rcases mul_eq_zero.mp h' with h | h
    · exact sub_eq_zero.mp h
    · exact absurd h hd0
  obtain ⟨m, _, hm⟩ := (ω_isPrimitiveRoot (n := n)).eq_pow_of_pow_eq_one hrn
  refine ⟨m, ?_⟩
  refine LinearMap.ext fun ψ => funext fun j => ?_
  simp only [diag_apply, LinearMap.smul_apply, Pi.smul_apply, smul_eq_mul, Z_pow_apply]
  have := hnat j.val
  rw [ZMod.natCast_zmod_val] at this
  rw [this, ← hm, ← pow_mul, ← e_natCast]
  have : e (((m * j.val : ℕ) : ZMod n)) = e j ^ m := by
    rw [← e_nsmul]; congr 1; push_cast; rw [ZMod.natCast_zmod_val, nsmul_eq_mul]
  rw [this]; ring

end GCA
