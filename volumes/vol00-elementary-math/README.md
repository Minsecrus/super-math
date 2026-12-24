# 第零卷《超级初等数学》

> **Super Elementary Mathematics: Proofs, Algebra, Geometry, and Calculus Bridge**  
> 规格：**四编 14 章**（**84 道分层习题及完整解答**） · 镜像语言：**Python**（`NumPy` / `SciPy`） · 状态：**已完稿（通过 6 项 XeLaTeX 质量门禁、全量 Python 实测核验与 Markdown 同步）**

## 定位与原则
- 作为主系列（Vol 01–10）的桥梁册，`vol00` 编号天然排在 `vol01` 之前，不影响现有十卷编号。
- **本卷专用文风约定（仅适用于第零卷）**：保持低密度、易读的教学节奏——具体例子先于定义、短句分步、配必要示意图，证明不跳步；同时**不用**哄读者式开场、自我播报节奏的元旁白以及口癖虚词。
- 全部源文件：`latex/main.tex`、`latex/solutions.tex`、`latex/cover.tex`、`latex/cover_solutions.tex`、`latex/preamble.tex`、`build.ps1`、`sources/MANIFEST.md`。

## 编章清单

### 第一编 语言、证明与离散热身
- **第 1 章** `01_sets_maps_relations.tex` — 朴素集合、映射、关系与商集（配 `_sol_01.tex`）
- **第 2 章** `02_logic_proofs_induction.tex` — 逻辑直觉、证明写法与数学归纳法（配 `_sol_02.tex`）
- **第 3 章** `03_counting_combinatorics_graphs.tex` — 计数、容斥、鸽巢与基础图论（配 `_sol_03.tex`）

### 第二编 初等数论、代数与具体线代
- **第 4 章** `04_elementary_number_theory.tex` — 整除、同余与中国剩余定理（配 `_sol_04.tex`）
- **第 5 章** `05_polynomials_complex_inequalities.tex` — 多项式、复数几何与经典不等式（配 `_sol_05.tex`）
- **第 6 章** `06_concrete_linear_algebra.tex` — 消元、体积、特征值与二次型（配 `_sol_06.tex`）

### 第三编 欧氏、解析与射影几何
- **第 7 章** `07_euclidean_plane_solid_geometry.tex` — 欧氏平面与立体几何精粹（配 `_sol_07.tex`）
- **第 8 章** `08_trig_analytic_space_vectors.tex` — 三角、解析几何与空间向量（配 `_sol_08.tex`）
- **第 9 章** `09_transformations_projective_geometry.tex` — 变换几何与射影几何初探（配 `_sol_09.tex`）

### 第四编 微积分引擎、初等 ODE 与有限概率
- **第 10 章** `10_limits_single_calculus.tex` — 极限、连续与一元微积分核心（配 `_sol_10.tex`）
- **第 11 章** `11_taylor_series_elementary_functions.tex` — Taylor 展开、级数与初等函数统一观（配 `_sol_11.tex`）
- **第 12 章** `12_multivariable_vector_calculus.tex` — 多元微积分与矢量分析直觉（配 `_sol_12.tex`）
- **第 13 章** `13_elementary_odes_modeling.tex` — 初等常微分方程与建模原型（配 `_sol_13.tex`）
- **第 14 章** `14_finite_probability_statistics.tex` — 有限概率、分布与基础统计直觉（配 `_sol_14.tex`）

### 附录与索引
- **附录 A** `app_a_glossary.tex` — 核心术语中英对照速查表（覆盖第 1–14 章）
- **附录 B** `app_b_reading_guide.tex` — 参考读物定位与主卷衔接表
- **名词索引** `app_d_index.tex` — 英中对照可跳转索引（覆盖 64 组 `\idxtarget` 锚点）
