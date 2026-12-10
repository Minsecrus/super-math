# 第三卷《超级代数学》（规划骨架）

> **Super Algebra: Groups, Rings, Galois, Commutative & Algebraic Geometry, Lie & Quantum Groups**  
> 镜像语言：**Lean 4 (+ SymPy)**（`Mathlib` 类型类形式化 + Gröbner 基算法） · 状态：骨架就绪

## 七大核心模块

1. **高等线性与多重线性代数**：有理与 Jordan 标准型、双线性型/二次型与 Witt 群、张量代数/对称代数/外代数与 Clifford 代数。
2. **有限群、群作用与表示论**：轨道-稳定子定理、Sylow 定理、可解群与幂零群、Jordan–Hölder 合成列与群扩张；有限群表示论、Maschke 定理、Schur 引理、特征标表、诱导表示与 Frobenius 互反律。
3. **环论、模论与同调代数计算**：UFD/PID/ED、Jacobson 根与 Artin–Wedderburn 半单环分类、Brauer 群初探；PID 上有限生成模结构定理、投射/内射/平坦模、调用卷一阿贝尔框架展开 $\mathrm{Tor}/\mathrm{Ext}$ 显式计算、群上同调与 Hochschild 上同调。
4. **域扩张与 Galois 理论**：代数与超越扩张、可分与正规扩张、Galois 基本定理、有限域结构、根式可解、Kummer 与 Artin–Schreier 理论、无限 Galois 投射极限群。
5. **交换代数、代数数论与概形导引**：局部化、Nakayama 引理、准素分解、整扩张与 Noether 正规化、Hilbert 零点定理、Krull 维数、完备化与正则局部环；Dedekind 整环与 DVR、理想唯一分解与类群、Dirichlet 单位定理与分歧理论、局部域与 $\mathbb{Q}_p$/Hensel 引理、类域论 Artin 互反律概览；$\operatorname{Spec}$ 与 Zariski 拓扑、概形与纤维积、准凝聚层、除子与线丛、光滑/平展态射、Čech 上同调、Serre 对偶与 Riemann–Roch 定理。
6. **李理论、代数群与量子群**：幂零与可解李代数、Engel 与 Lie 定理、Killing 型、半单李代数、根系与 Dynkin 图分类；李群与指数映射/BCH 公式、泛包络代数与 PBW 定理、Verma 模与最高权定理、紧李群极大环面、Weyl 特征标公式与 Peter–Weyl 定理；仿射代数群、Hopf 代数与对极、量子群 $U_q(\mathfrak{g})$ 与 Yang–Baxter 方程。
7. **同伦代数、算术与计算代数前沿**：调用卷一导出/模型框架展开 DGA、Koszul 对偶与 André–Quillen 同调；椭圆曲线群律与 Mordell–Weil 定理、模形式与 Hecke 算子、Galois 表示与 Langlands 纲领导引；Gröbner 基与 Buchberger 算法、数域基础算法及 Lean 4 形式化编码。

## 跨卷衔接

- 向上调用：**卷一**（阿贝尔范畴、蛇引理、层论、导出范畴与模型范畴，不重复奠基证明）。
- 向下输出：**卷四**（Clifford 代数直连 Spin 旋量丛与 Dirac 算子；李群与同调）、**卷五**（有限域、多项式卷积与格）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
