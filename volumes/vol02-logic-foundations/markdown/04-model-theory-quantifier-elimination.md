# 第 4 章 模型论基础：紧致性、量词消去与范畴性

> [!TIP] 用逻辑公式刻画代数结构的可定义子集
> 本章将模型论工具系统化：用上下 Löwenheim–Skolem 与 Ehrenfeucht–Fra\"issé 博弈刻画初等等价，用量词消去（QE）把 $\mathrm{DLO}$、$\mathrm{ACF}$、$\mathrm{RCF}$ 与 Presburger 算术化归为无量词代数/序条件（衔接卷四·第 7–8 章），并以 Ryll-Nardzewski 定理完全刻画可数范畴性理论。待补齐完整证明、Python/Z3 镜像与 6 道分层习题及解答。

## 4.1 初等嵌入、Löwenheim–Skolem 与 EF 博弈

- TODO：Tarski–Vaught 判准、上下 Löwenheim–Skolem 定理与初等链并集定理。
- TODO：Ehrenfeucht–Fra\"issé（EF）有限轮往返博弈证明：$(\mathbb{N}, <)$ 上无序性/稠密性、有限图上连通性不可一阶定义。
- TODO：Robinson 联合相容性、模型完备性（Abraham Robinson）与 Lindström 定理（一阶逻辑是同时满足紧致性与可数 LS 的最强逻辑）。

## 4.2 量词消去（QE）四大经典范例

- TODO：QE 抽象判准（存在封闭原子公式与向后延伸引理）。
- TODO：完整证明：(a) 无端点稠密线性序 $\mathrm{DLO}$（Cantor 往返）；(b) 代数闭域 $\mathrm{ACF}_p$（推论：Chevalley 可构造集定理、Hilbert 零点定理、Ax–Grothendieck 定理）；(c) 实闭域 $\mathrm{RCF}$（Tarski–Seidenberg 定理，衔卷四·第 8 章）；(d) Presburger 算术 $({\mathbb{Z}}, +, <, 0, 1)$（Cooper 算法）。

## 4.3 省略类型、素模型与 $\aleph_0$-范畴性

- TODO：省略类型定理（Baire 纲视角，呼应卷三·第 2 章）、原子模型/素模型与 $\kappa$-饱和模型。
- TODO：Ryll-Nardzewski 定理完整证明（$T$ 为 $\aleph_0$-范畴 $\iff$ 每个 $S_n(T)$ 有限）；Vaught 非二定理（无恰好 2 个可数模型的完全一阶理论）。

## 4.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 手写 Presburger 算术 Cooper 量词消去器（含余数整除消元）并对照 Z3 求解结果；编写小型 $\mathrm{DLO}$ / 有限线性序 EF 博弈必胜策略搜索器。
- TODO（习题，对应 `_sol_04.tex`）：(1) 易：用紧致性证 $({\mathbb{N}}, +, \cdot)$ 存在非标准模型且无有限公理化一阶连通图；(2) 易：证 $\mathrm{ACF}_0$ 零点定理推论（每个有限多项式系无解 $\implies$ 理想含 $1$）；(3) 中：验证 $({\mathbb{Z}}, <)$ 无 QE 但添加后继函数 $S$ 后满足 QE；(4) 中：证明 $\mathrm{RCF}$ 上可定义单变量集合必为有限个点与开区间之并；(5) 难：证明 Ax–Grothendieck 定理（${\mathbb{C}}^n$ 上单射多项式映射必满射）；(6) 编：实现 Fourier–Motzkin 实线性不等式消去并与 Z3 `qe` 策略基准对照。
