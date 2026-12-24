# 第 6 章 o-极小性、NIP 理论与模型论群

> [!TIP] 驯良拓扑与代数/丢番图几何的模型论工具
> 本章超越稳定性进入驯良序结构与无独立性理论：先建立 o-极小结构的单调性、胞腔分解与 Euler 示性数（直连实代数几何与 Wilkie ${\mathbb{R}}_{\exp}$ 定理），再打通 NIP 理论与统计学习 VC 维的精确对应，最后以 Pillay 模型论群讲义为主线呈现稳定群降链条件、$\mathrm{DCF}_0$ 与 Pila–Wilkie 丢番图计数应用。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 6.1 o-极小结构、胞腔分解与 ${\mathbb{R}}_{\exp}$

- TODO：单调性定理（单变量可定义函数分段严格单调连续）与胞腔分解定理（Cell Decomposition）完整证明。
- TODO：维数理论、o-极小 Euler 示性数、可定义选择与一致有界有限性（Uniform Finiteness）。
- TODO：Wilkie 定理（$({\mathbb{R}}, +, \cdot, <, \exp)$ 模型完备且 o-极小）与限制解析函数 ${\mathbb{R}}_{\mathrm{an}, \exp}$；Pila–Wilkie 超越部分有理点次多项式计数定理（衔接卷六丢番图应用）。

## 6.2 NIP 理论与 VC 维对应

- TODO：独立性质（IP）、Sauer–Shelah 增长界（回调卷七·第 6 章 VC 维与 Rademacher 复杂度）、不变型与外部可定义集（Shelah）。
- TODO：典型 NIP 例子：所有稳定理论、所有 o-极小理论、代数闭赋值域 $\mathrm{ACVF}$ 与 $p$-进域 ${\mathbb{Q}}_p$（Macintyre 量词消去）。

## 6.3 模型论群与丢番图几何桥梁

- TODO：稳定群的可定义子群降链条件（DCC，对应代数群 Zariski 拓扑 Noether 性，回调卷四·第 15 章）、连通分支 $G^0$、泛型（Generic Types）与 Zilber 不可分解定理。
- TODO：微分闭域 $\mathrm{DCF}_0$、Hrushovski–Sokolovi\'c 群构造及 Hrushovski 对函数域 Mordell–Lang 猜想的模型论证明主干（呼应卷六·第 14 章）。

## 6.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (SymPy/NumPy) 实现二维实多项式半代数集圆柱胞腔分解（CAD 简化版）输出各维数胞腔与 Euler 示性数，并编写有限集合族 VC 维精确计算器验证 Sauer–Shelah 边界。
- TODO（习题，对应 `_sol_06.tex`）：(1) 易：证明 $({\mathbb{R}}, +, \cdot, <)$ 中无法定义整数集 ${\mathbb{Z}}$（利用 o-极小性）；(2) 易：计算半空间与闭球在 ${\mathbb{R}}^d$ 上的 VC 维验证其 NIP；(3) 中：证明任意 o-极小群满足可定义子群降链条件（DCC）且为可交换（一维情形）；(4) 中：用胞腔分解证明可定义集的闭包与边界维数严格下降；(5) 难：证明稳定群中左平移作用下的泛型存在且 $G = G^0$ 当且仅当泛型唯一；(6) 编：在椭圆曲线/指数曲线 $y = e^x$ 有限高度框内数值统计有理点验证 Pila–Wilkie 稀疏趋势。
