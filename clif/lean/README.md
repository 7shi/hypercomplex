# gca-schrodinger.md の主張の Lean 証明

記事 [一般化クリフォード代数から正準量子化へ](../gca-schrodinger.md) のうち、数学として確かめられる主張を Lean 4 で証明したものです。
`sorry` はなく、主な定理が使う公理は Lean 標準の `propext`, `Classical.choice`, `Quot.sound` だけです（`#print axioms` で確認）。
記事の数学に誤りは見つかりませんでした。

- Lean 4.29.1 + Mathlib v4.29.1
- ビルド：このフォルダで `lake exe cache get`（使えれば）のあと `lake build`

## モデルの置き方

- 並び ψ は `ZMod n → ℂ`（番号を `ZMod n` に取ると「n-1 の次は 0」が自動で入る）
- `e j = exp(2πij/n)`、`ω = e 1`
- `X ψ j = ψ (j-1)`、`Z ψ j = ω^j ψ j`、離散フーリエ変換 `F ψ k = (1/√n) ∑ ω^{-jk} ψ j`
- 「原点の両側に振った番号」は `ZMod.valMinAbs`

## 記事の主張と定理の対応

| 記事の節 | 主張 | 定理（ファイル） |
|---|---|---|
| 交換しない文字の多項式 | `x²=z²=1, zx=-xz` なら `(ax+bz)²=a²+b²`、`(xz)²=-1` | `clifford_sq`, `xz_sq`（Algebra） |
| 2準位系 | 成分間・成分内の回転の行列表示、`XZ, iZ, iX` が四元数の規則に従う | `rotation_between`, `rotation_within`, `XZ_apply`, `quaternion_rules`（Algebra） |
| 3次 | `xxz+xzx+zxx=(1+c+c²)x²z`、`c³-1` の因数分解、`(ax+bz)³=a³+b³`、`ω=(-1+√3i)/2`、`1+ω+ω²=0` | `three_terms`, `cube_factor`, `gca3_cube`, `ω_three`, `one_add_ω_add_ω_sq_three`, `three_level_relations`, `three_level_cube`（Algebra） |
| n次 | `(ax+bz)^n=a^n+b^n`（記事では証明省略。q 二項係数で一般に証明） | `gca_pow_n`, `XZ_pow_n`（Power） |
| n準位系 | `X^n=Z^n=1`, `ZX=ωXZ`、逆操作、角度の増え方が一定の成分内回転は全体の位相を除いて `Z^m` | `X_pow_n`, `Z_pow_n`, `ZX_eq`, `Xinv_eq_pow`, `Zinv_eq_pow`（Basic）、`constant_increment_is_Z_pow`（Operators） |
| 規則を保つ置き換え | `xz⁻¹=ωz⁻¹x ⟺ zx=ωxz`、入れ替えた規則 | `swap_rule_iff`, `inv_pow_n`（Algebra）、`swapped_rule`（Basic） |
| 座標変換・離散フーリエ変換 | 波は X の固有ベクトル（定数倍を除いて唯一）、`F` の逆変換、内積・割合の合計の保存、`FZ=XF` など、2準位の例 | `X_v`, `Z_v`, `eigen_X_unique`, `F_inversion`, `F_inner`, `F_normSq`, `FZ_eq_XF`, `FX_eq_ZinvF`, `F_u0`, `F_v`（DFT） |
| 時間変化 | 回転の微分と絶対値の保存、`G₀` が波に掛ける数 `1-cos αk ∈ [0,2]`、`G₀` は X と交換、X と交換する操作は X の多項式、自己共役なら割合の合計が保存 | `deriv_rotation`, `norm_rotation`, `G0_v`, `G0_eigenvalue_bounds`, `G0_commute_X`, `selfAdjoint_G0`, `normSq_conserved`（TimeEvolution）、`commute_X_eq_poly`（Operators） |
| 波数が速さを決める | 近似 `1-cos αk ≒ (1-cos αk₀)+αΔk sin αk₀` の誤差評価、図の数値 約29・約57 | `cos_linear_approx`, `drift_k8`, `drift_k16`（TimeEvolution） |
| 不確定性 | `N_j N_k ≥ n`（記事では証明省略） | `count_uncertainty`（Uncertainty） |
| 不確定性 | `σ_j σ_k ≥ n/(4π)(1-(ασ_k)²/2)`（記事では証明省略） | `std_uncertainty`（Uncertainty） |
| 物理としての読み方・物質波・換算 | `ħ=εηn/2π`、`pλ=2πħ`、`εη·n/4π=ħ/2`、運動エネルギー `p²/2m`、振動子の係数、目盛りを細かくするときの関係 | `hbar_eq`, `mass_eq`, `p_mul_lambda`, `bound_conversion`, `uncertainty_conversion`, `kinetic_energy`, `refine_relations`, `oscillator_coeff`（Physics） |
| 正準交換関係 | `(Z-1)(X-1)-(X-1)(Z-1)=(ω-1)XZ`、1点の並びでは成り立たない、連続の場合は積の微分で `iħ`、`e^{iθ}≒1+iθ` の誤差 | `commutator_identity`（Algebra）、`commutator_ZX`, `ccr_fails_u0`, `ccr_continuum`, `P_plane_wave`, `exp_I_approx`（Physics） |
| シュレーディンガー方程式 | 成分ごとに数を掛ける操作は Z の多項式（記事では証明省略）、どの操作も `X^aZ^b` の和、`(1-cU)(1-cG₀)` の展開、法則の換算 | `diag_eq_poly_Z`, `span_XaZb`（Operators）、`product_identity`（Algebra）、`schrodinger_n_level`, `law_conversion`（Physics） |
| とびとびのエネルギー | `(G₀+U)ψ=gψ` なら `g` は実数で `0<g≤4`（最低値も 0 にならない） | `energy_bounds`（Energy） |
| 数値 | `256/(4π)≒20.37`、`n≒5.5×10⁶¹`、`α≒1.1×10⁻⁶¹`、`η≒7.5×10⁻⁶¹` | `bound_256`, `n_estimate`, `α_estimate`, `η_estimate`（Physics） |

## 証明していないもの

- **物理としての読み方そのもの**：位置・運動量・確率とみなすことは定義なので、証明の対象ではありません。換算の計算だけを確かめています。
- **近似として述べられた主張**：波束の動き（ドリフトの法則）、`QP-PQ ≒ iħ`、`H ≒ P²/2m + V` などは極限や近似の主張です。誤差の評価（`cos_linear_approx`, `exp_I_approx`）と、目盛りを細かくした先の厳密な式（`ccr_continuum`）だけを証明しています。
- **数値計算の結果**：`n=256` の固有値 `0.4985α, 1.4923α, …` と σ の表は Python で照合し、記事と一致しました（Lean では扱っていません）。
- **ドノホー＝スタークの等号が成り立つ場合**：不等式だけを証明しています。
