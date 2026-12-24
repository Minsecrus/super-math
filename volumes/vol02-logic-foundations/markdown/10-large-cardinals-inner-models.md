# 第 10 章 大基数层级、基本嵌入与内模型导引

> [!TIP] 用更高强度的无穷公理校准集合论相容性阶梯
> 本章将各种数学领域（拓扑、代数、描述集合论）碰到的高一致性强度公理排入线性阶梯：强不可达 $\to$ Mahlo $\to$ 弱紧 $\to$ 可测（Scott $V\neq L$）$\to$ $0^\#$ $\to$ 强基数 / Woodin 基数 $\to$ 超紧基数，并停在 Kunen 矛盾（$j: V\to V$ 不存在）的天花板之下。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 10.1 不可达、Mahlo 与弱紧基数

- TODO：强不可达基数（正则强极限）与 $V_\kappa \models \mathrm{ZFC}$；Grothendieck 宇宙等价性（呼应卷一·第 1 章范畴尺寸控制）。
- TODO：Mahlo 基数（不可达在 $\kappa$ 内驻留）与弱紧基数六大等价刻画（树性质、不可分划 $\kappa\to(\kappa)^2_2$、$\mathcal{L}_{\kappa,\kappa}$ 紧致性、$\Pi^1_1$-不可描述性）。

## 10.2 可测基数、超幂嵌入与 $0^\#$

- TODO：$\kappa$-完备非主超滤子与 Ulam 测度问题；Mostowski 坍缩构造基本嵌入 $j: V \to M$（临界点 $\kappa$）。
- TODO：Scott 定理完整证明（若存在可测基数则 $V \neq L$，且不满足 $V=L$ 的任何内模型）；Silver 不可辨识元与 $0^\#$（$L$ 的非平凡初等自嵌入存在性）。
- TODO：Solovay 模型（坍缩不可达基数至 $\omega_1$ 证明 $\mathrm{ZF}+\mathrm{DC}$ 下全实数集 Lebesgue 可测相对相容）。

## 10.3 Woodin 基数、超紧基数与 Kunen 天花板

- TODO：扩展子（Extender）、强基数、Woodin 基数（$V_\kappa$ 的 $j$-可反射性质，支撑投射决定性 PD，衔第 11 章）与超紧基数（$M^\lambda \subseteq M$）。
- TODO：Kunen 不一致性定理完整证明（ZFC 中不存在非平凡基本嵌入 $j : V_{\lambda+2} \to V_{\lambda+2}$）；内模型理论（$L[\mu]$、核心模型 $K$）展望。

## 10.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 绘制有限分划箭号关系 $R(k,r)$ / Erd\H{o}s–Rado 上下界对比与大基数相容性偏序有向无环图（含 $\mathrm{PD}$ / $\mathrm{AD}^{L({\mathbb{R}})}$ / 不可达 / Woodin 对应边）。
- TODO（习题，对应 `_sol_10.tex`）：(1) 易：证明最小强不可达基数不是 Mahlo 基数（在 $V_\kappa$ 中可一阶定义）；(2) 易：验证若 $\kappa$ 为可测基数则 $j(\kappa) > \kappa$ 且 $\kappa$ 是 $\kappa$ 的第 $\kappa$ 个不可达基数；(3) 中：证明若存在非主 $\kappa$-完备超滤子，则 $\kappa$ 必正则且强极限；(4) 中：完成 Scott 定理证明（利用 $\kappa$ 为 $M$ 中最小可测基数导出矛盾）；(5) 难：证明 Kunen 矛盾（利用 $\omega$-序列 J\'onsson 函数与 $\lambda = \sup_n j^n(\kappa)$）；(6) 编：验证有限二元染色树的 König 分枝性质并构造 $\omega$-Aronszajn 树有限截断示意。
