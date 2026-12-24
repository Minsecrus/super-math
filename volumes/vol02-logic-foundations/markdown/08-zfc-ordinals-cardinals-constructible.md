# 第 8 章 ZFC 公理、序数/基数算术与可构造宇宙 $L$

> [!TIP] 为全部经典数学搭建累积层级与相对相容性基准
> 本章从零严谨建立 ZFC 公理系统（替换、正则、幂集与选择），经由 Mostowski 坍缩、累积层级 $V_\alpha$、反射定理、基数共尾性与 Club/驻留集（Fodor 压下引理），最终完成 Gödel 可构造宇宙 $L$ 的凝聚引理与 $\mathrm{Con}(\mathrm{ZF}) \implies \mathrm{Con}(\mathrm{ZFC}+\mathrm{GCH})$ 证明。待补齐完整证明、Python/Lean 4 镜像与 6 道分层习题及解答。

## 8.1 ZFC 公理、良基关系与 Mostowski 坍缩

- TODO：外延、分离、对、并、幂集、无穷、替换、基础（正则）与选择公理；如何避免 Russell/Burali-Forti 悖论。
- TODO：累积层级 $V_\alpha$ 与秩函数；良基外延关系的 Mostowski 坍缩定理完整证明。
- TODO：Lévy–Montague 反射原理（任意有限组 ZFC 定理在某 $V_\alpha$ 上绝对成立），推论：ZFC 无法有限公理化（若相容）。

## 8.2 序数、基数算术、共尾性与驻留集

- TODO：超限归纳/递归定理、Cantor 范式、奇异 vs 正则基数、共尾性 $\operatorname{cf}(\kappa)$ 与 König 不等式（$\kappa < \kappa^{\operatorname{cf}(\kappa)}$，推出 $\operatorname{cf}(2^{\aleph_0}) > \omega$）。
- TODO：闭无界集（Club）、驻留集（Stationary）、Fodor 压下引理（Pressing Down Lemma）与 Solovay 驻留集分裂定理；Silver 奇异基数定理概览。

## 8.3 绝对性、可构造宇宙 $L$ 与 GCH 相对相容性

- TODO：Lévy 公式层级（$\Delta_0, \Sigma_1, \Pi_1$）、传递模型绝对性与内部 Gödel 算术/定义幂集算子 $\operatorname{Def}(M)$。
- TODO：Gödel 凝聚引理（Condensation Lemma：$M \prec L_\theta$ 的 Mostowski 坍缩必为某 $L_\alpha$）。
- TODO：完整证明 $L \models \mathrm{ZF} + V=L$，进而证明 $V=L \implies \mathrm{AC} + \mathrm{GCH} + \diamondsuit$（菱形原理与 Suslin 树存在性）。

## 8.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 实现序数 Cantor 范式加法/乘法/幂运算及遗传有限集合（$V_\omega$）Ackermann 编码解码与 Mostowski 坍缩；对照 Lean 4 `Ordinal`/`Cardinal` 接口。
- TODO（习题，对应 `_sol_08.tex`）：(1) 易：用基础公理证明不存在无穷递降 $\in$-链；(2) 易：证明 $\omega^\omega$ 上普通乘法不满足左分配律例外并算 $(\omega+1)\cdot\omega$ vs $\omega\cdot(\omega+1)$；(3) 中：证明 $\omega_1$ 上可数多个 Club 集之交仍是 Club；(4) 中：用 König 定理证 $\aleph_\omega$ 不能等于 $2^{\aleph_0}$；(5) 难：证明 $V=L$ 蕴含 $\mathrm{GCH}$（凝聚引理 + Skolem 壳基数估计）；(6) 编：编写有限良基有向无环图 Mostowski 坍缩函数并输出其 von Neumann 集合表示。
