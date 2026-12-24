# 第零卷《超级初等数学》

> **Super Elementary Mathematics: Proofs, Algebra, Geometry, and Calculus Bridge**  
> 规格：**四编 14 章**（目标 84 道习题及全解） · 镜像语言：**Python**（`NumPy` / `SciPy`） · 状态：**已接入合订本流程（第 1–3 章已补厚含 18 题全解，第 4–14 章为骨架）**

## 定位与原则
- 作为主系列（Vol 01–10）的桥梁册，`vol00` 编号天然排在 `vol01` 之前，不影响现有十卷编号。
- **本卷专用文风约定（仅适用于第零卷）**：保持低密度、易读的教学节奏——具体例子先于定义、短句分步、配必要示意图，证明不跳步；同时**不用**哄读者式开场、自我播报节奏的元旁白（如“这一章放慢脚步”“再去看……就顺畅多了”）以及“其实 / 觉得 / 顺便一提 / 别慌 / 唬人 / 简直 / 惊人”等口癖虚词。
- 全部骨架文件：`latex/main.tex`、`latex/solutions.tex`、`latex/cover.tex`、`latex/cover_solutions.tex`、`latex/preamble.tex`、`build.ps1`、`sources/MANIFEST.md`。

## 编章清单

### 第一编 语言、证明与离散热身
- **第 1 章** `01_sets_maps_relations.tex` — 朴素集合、映射、关系与商集（已补厚，配 `_sol_01.tex`）
- **第 2 章** `02_logic_proofs_induction.tex` — 逻辑直觉、证明写法与数学归纳法（已补厚，配 `_sol_02.tex`）
- **第 3 章** `03_counting_combinatorics_graphs.tex` — 计数、容斥、鸽巢与基础图论（已补厚，配 `_sol_03.tex`）

### 第二编 初等数论、代数与具体线代
- **第 4 章** `04_elementary_number_theory.tex` — 整除、同余与中国剩余定理（骨架）
- **第 5 章** `05_polynomials_complex_inequalities.tex` — 多项式、复数几何与经典不等式（骨架）
- **第 6 章** `06_concrete_linear_algebra.tex` — 消元、体积、特征值与二次型（骨架）

### 第三编 欧氏、解析与射影几何
- **第 7 章** `07_euclidean_plane_solid_geometry.tex` — 欧氏平面与立体几何精粹（骨架）
- **第 8 章** `08_trig_analytic_space_vectors.tex` — 三角、解析几何与空间向量（骨架）
- **第 9 章** `09_transformations_projective_geometry.tex` — 变换几何与射影几何初探（骨架）

### 第四编 微积分引擎、初等 ODE 与有限概率
- **第 10 章** `10_limits_single_calculus.tex` — 极限、连续与一元微积分核心（骨架）
- **第 11 章** `11_taylor_series_elementary_functions.tex` — Taylor 展开、级数与初等函数统一观（骨架）
- **第 12 章** `12_multivariable_vector_calculus.tex` — 多元微积分与矢量分析直觉（骨架）
- **第 13 章** `13_elementary_odes_modeling.tex` — 初等常微分方程与建模原型（骨架）
- **第 14 章** `14_finite_probability_statistics.tex` — 有限概率、分布与基础统计直觉（骨架）

## 待办事项（后续扩写阶段）
1. 补齐第 4–14 章详尽正文、Python 实测脚本与逐章解答 `_sol_04.tex`–`_sol_14.tex`。
2. 随正文同步扩充附录 A/B 与名词索引，执行 `.\build.ps1 -Volume vol00` 并视觉复核两份封面。
3. 本卷已接入根 `build.ps1`、`shared/tools/build_book.py`、`shared/tools/audit_series.py` 与 `site/scripts/sync-docs.mjs`。
