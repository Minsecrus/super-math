# 第 7 章 超积、Ł o\'s 定理与非标准分析

> [!TIP] 用超滤子严格实现无穷小量与局部–整体极限
> 本章将卷三·第 1–2 章的滤子与超滤子提升为模型论核心构造——超积（Ultraproduct），证明 Ł o\'s 基本定理（并重证紧致性与 Ax–Kochen ${\mathbb{Q}}_p/{\mathbb{F}}_p((t))$ 渐近等价），进而构建超实数 ${}^*{\mathbb{R}}$、迁移/溢出原理与 Loeb 测度空间，演示超有限随机游走如何直接造出布朗运动。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 7.1 超滤子、超积与 Ł o\'s 基本定理

- TODO：非主超滤子存在性（Zorn 引理 / 选择公理）、约化积与超积 $\prod_i \mathcal{M}_i/\mathcal{U}$。
- TODO：Ł o\'s 定理对公式复杂度的完整归纳证明；超积直接推导紧致性定理与 Keisler–Shelah 超幂同构定理陈述。
- TODO：代数/数论震撼应用：$\prod_{p} \overline{{\mathbb{F}}_p}/\mathcal{U} \cong {\mathbb{C}}$（Lefschetz 原理）、Ax–Grothendieck 极简重证与 Ax–Kochen–Ershov 原理（${\mathbb{Q}}_p$ 与 ${\mathbb{F}}_p((t))$ 对任意固定语句大素数初等等价，衔卷六·第 1 章）。

## 7.2 超实数 ${}^*{\mathbb{R}}$、迁移原理与饱和性

- TODO：超幂构造 ${}^*{\mathbb{R}} = {\mathbb{R}}^{\mathbb{N}}/\mathcal{U}$、有限/无穷小/无限大超实数与标准部分映射 $\operatorname{st}$。
- TODO：内集（Internal）vs 外集（如 ${\mathbb{N}}$ 与无穷小晕 $\mu(0)$）、溢出（Overspill）与下溢原理、可数饱和性（$\aleph_1$-饱和）。
- TODO：非标准微积分：连续、一致连续、紧致、Bolzano–Weierstrass 与 Peano ODE 存在性定理的超有限网格证明。

## 7.3 Loeb 测度与随机分析应用

- TODO：从内有限加性测度经 Carathéodory 外测度扩张（回调卷三·第 4 章）建造 $\sigma$-可加 Loeb 测度空间。
- TODO：Anderson 定理：超有限随机游走的标准部分恰为标准布朗运动（回调卷七·第 3 章），以及超有限图/伪有限群与 Tao 非标准结构理论视角。

## 7.4 代码镜像与习题规划（待补）

- TODO（陷阱）：辨析外集不可应用迁移原理（例如无穷小晕 $\mu(0)$ 有上界但无最小上界，不违反 ${}^*{\mathbb{R}}$ 迁移的完备性，因为 $\mu(0)$ 不是内集）。
- TODO（代码）：Python (NumPy) 模拟大 $N$ 超有限步长 $dt = 1/N$ 对称随机游走与 Donsker 标度收敛至布朗运动二次变差 $[B]_t = t$，并在有限素数表上数值验证 Ax–Kochen 型 Artin $C_2$ 齐次方程（如 $d=2,3$ 多变量二次型/三次型）低素数例外。
- TODO（习题，对应 `_sol_07.tex`）：(1) 易：用 Ł o\'s 定理证明任意域特征 0 闭域理论可用 $\overline{{\mathbb{F}}_p}$ 超积实现；(2) 易：证明 ${\mathbb{N}} \subset {}^*{\mathbb{N}}$ 是外集并推导溢出原理；(3) 中：用非标准定义完整证明闭区间连续函数必一致连续；(4) 中：用超幂证明紧集上任意开覆盖必有有限子覆盖；(5) 难：证明标准部分映射将 Loeb 可测函数拉回为 Lebesgue 积分（针对连续函数）；(6) 编：验证 $N=10^5$ 步随机游走极大值分布趋近 $|Z|$。
