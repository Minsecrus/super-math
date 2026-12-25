# 第二卷《超级逻辑与数学基础》

> **Super Logic and Foundations of Mathematics**  
> 规格：**五编 16 章**（全书完稿，每章 6 题，共 **96 道分层习题及独立《习题全解》**） · 配套语言：**Lean 4 / Python (stdlib, NumPy, SciPy)**

## 编章清单

### 第一编 一阶逻辑、证明论与形式系统
- **第 1 章** `01_logic.tex` — 一阶逻辑、证明论、SMT 与 Gödel 不完备定理（完稿，配 `_sol_01.tex`）
- **第 2 章** `02_propositional_sequent_cut_elim.tex` — 命题逻辑、自然演绎、矢列演算与切消定理（完稿，配 `_sol_02.tex`）
- **第 3 章** `03_modal_intuitionistic_linear_logic.tex` — 模态逻辑、直觉主义逻辑与亚结构逻辑（完稿，配 `_sol_03.tex`）

### 第二编 模型论与非标准分析
- **第 4 章** `04_model_theory_quantifier_elimination.tex` — 模型论基础：紧致性、量词消去与范畴性（完稿，配 `_sol_04.tex`）
- **第 5 章** `05_stability_forking_morley.tex` — 类型空间、Morley 秩与稳定理论导引（完稿，配 `_sol_05.tex`）
- **第 6 章** `06_ominimality_nip_model_groups.tex` — o-极小性、NIP 理论与模型论群（完稿，配 `_sol_06.tex`）
- **第 7 章** `07_nonstandard_analysis_ultraproducts.tex` — 超积、Łoś 定理与非标准分析（完稿，配 `_sol_07.tex`）

### 第三编 公理集合论、力迫法与描述集合论
- **第 8 章** `08_zfc_ordinals_cardinals_constructible.tex` — ZFC 公理、序数/基数算术与可构造宇宙 $L$（完稿，配 `_sol_08.tex`）
- **第 9 章** `09_forcing_independence_martin.tex` — Cohen 力迫法、连续统假设独立性与 Martin 公理（完稿，配 `_sol_09.tex`）
- **第 10 章** `10_large_cardinals_inner_models.tex` — 大基数层级、基本嵌入与内模型导引（完稿，配 `_sol_10.tex`）
- **第 11 章** `11_descriptive_set_theory_determinacy.tex` — 描述集合论：Borel/射影层级与决定性公理（完稿，配 `_sol_11.tex`）

### 第四编 证明论、可计算性与逆向数学
- **第 12 章** `12_ordinal_analysis_proof_mining.tex` — 序数分析、Gentzen 相容性证明与证明挖掘（完稿，配 `_sol_12.tex`）
- **第 13 章** `13_computability_degrees_reverse_math.tex` — 图灵度、算术/解析层级与逆向数学五大系统（完稿，配 `_sol_13.tex`）

### 第五编 类型论、HoTT 与形式化证明工程
- **第 14 章** `14_dependent_type_theory_cic.tex` — 依值类型论、构造演算与 Curry–Howard–Lambek 对应（完稿，配 `_sol_14.tex`）
- **第 15 章** `15_homotopy_type_theory_univalence.tex` — 同伦类型论（HoTT）、单值公理与高阶归纳类型（完稿，配 `_sol_15.tex`）
- **第 16 章** `16_lean4_mathlib_ai_verification.tex` — Lean 4/Mathlib 元理论、策略引擎与 AI 形式化证明校验（完稿，配 `_sol_16.tex`）

## 构建产物

执行 `powershell -ExecutionPolicy Bypass -File build.ps1` 生成：
- `latex/超级逻辑与数学基础.pdf`（主卷）
- `latex/超级逻辑与数学基础_习题全解.pdf`（独立习题全解）
- `markdown/`（16 章、96 题解答及索引同步输出）

原典归档清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
