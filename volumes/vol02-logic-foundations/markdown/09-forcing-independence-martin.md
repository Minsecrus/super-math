# 第 9 章 Cohen 力迫法、连续统假设独立性与 Martin 公理

> [!TIP] 构造新的集合论宇宙以证明命题不可判定
> 本章将 Cohen（1963）力迫法从可数传递模型（CTM）出发逐引理推演到底：偏序条件、$\mathbb{P}$-名字、力迫关系 $\Vdash$ 的可定义性与真理引理、c.c.c. 与 $\kappa$-闭基数保持、添加 $\aleph_2$ 个 Cohen 实数证 $\mathrm{Con}(\mathrm{ZFC}+\neg\mathrm{CH})$，随后展开有限支撑迭代力迫证明 $\mathrm{MA}+\neg\mathrm{CH}$ 及力迫模态逻辑（Hamkins–Löwe）。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 9.1 力迫偏序、$\mathbb{P}$-名字与真理引理

- TODO：可数传递模型 $M$（相对性说明：避免直接假设 $\mathrm{Con}(\mathrm{ZFC}+\text{CTM})$）、稠密子集与 Rasiowa–Sikorski 泛型滤子 $G$ 存在定理。
- TODO：$\mathbb{P}$-名字的递归定义、赋值映射 $\tau_G$、泛型扩张 $M[G]$ 传递性及名字空间最大原理（Maximal Principle）。
- TODO：强力迫关系 $p \Vdash^* \varphi$ 的 $M$-内可定义性引理与真理引理（$M[G]\models \varphi \iff \exists p\in G,\, p\Vdash \varphi$）完整证明，并验证 $M[G] \models \mathrm{ZFC}$。

## 9.2 基数保持、Cohen 实数与 CH 独立性

- TODO：反链、可数链条件（c.c.c.）保全部共尾性与基数；$\Delta$-系统引理完整证明 $\mathrm{Fn}(I, 2)$ 满足 c.c.c.。
- TODO：Nice Names 基数计数证 $M[G] \models 2^{\aleph_0} \ge \aleph_2$（完整证明 $\neg\mathrm{CH}$ 相对相容性）；$\kappa$-闭偏序不添新 $<\kappa$-序列（Lévy 坍缩与 Easton 连续统函数定理概览）。
- TODO：其他经典力迫变体：随机实数（Random Reals）、Sacks 极小实数与 Prikry 力迫（不坍缩 $\kappa$ 但改变其共尾性为 $\omega$，衔第 10 章）。

## 9.3 迭代力迫、Martin 公理与力迫模态逻辑

- TODO：两步迭代 $\mathbb{P} * \dot{\mathbb{Q}}$ 与有限支撑迭代保持 c.c.c. 定理；Solovay–Tennenbaum 构造 $\mathrm{MA}(\kappa) + 2^{\aleph_0} = \aleph_2$ 及 Suslin 假设（SH）独立性。
- TODO：布尔值模型 $V^{\mathbb{B}}$ 与 Shoenfield 非分歧替代视角；Hamkins–Löwe 力迫模态逻辑（将力迫扩展视作 Kripke 可达关系，验证 $\mathbf{S4.2}$）。

## 9.4 代码镜像与习题规划（待补）

- TODO（陷阱）：区分“在 $M$ 中 $p$ 决定 $\varphi$”与“在元理论 $V$ 中 $\varphi$ 成立”；以及为何不可以直接用 $M$ 内的一个 $\mathbb{P}$-偏序添加 $M$ 自身的泛型 $G$（若 $\mathbb{P}$ 无原子，任何 $M$ 中滤子必漏掉某稠密补集）。
- TODO（代码）：Python 构造有限偏序/布尔完备化正则开集格（Regular Open Algebra）、自动检验稠密子集与最大反链，并实现 $\Delta$-系统引理有限族枚举器。
- TODO（习题，对应 `_sol_09.tex`）：(1) 易：证明无原子偏序的泛型滤子 $G$ 必不在基模型 $M$ 中；(2) 易：证明 $\mathrm{Fn}(\omega_1, 2)$ 中任两个不同条件相容当且仅当在公共定义域取值一致；(3) 中：证明 $\kappa$-闭偏序不破坏 $\le\kappa$ 的基数与共尾性；(4) 中：证明若 $M[G]\models \mathrm{ZFC}$ 由 $\mathbb{P}=\mathrm{Fn}(\omega_2\times\omega, 2)$ 得到，用 Nice Name 上界算出在 $M\models\mathrm{GCH}$ 下恰有 $2^{\aleph_0} = \aleph_2$；(5) 难：证明 $\mathrm{MA}(\aleph_1)$ 蕴含无 Suslin 树且全部 $< 2^{\aleph_0}$ 零测集之并仍零测；(6) 编：编写有限布尔代数正则开集生成器验证双重伪补 $\operatorname{int}(\overline{U}) = U$。
