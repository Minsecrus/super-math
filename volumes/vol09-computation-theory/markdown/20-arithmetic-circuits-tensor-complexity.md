# 第 20 章 算术电路下界、矩阵乘法指数与 $\mathsf{VP}$ vs $\mathsf{VNP}$

> [!TIP] 代数计算模型中的电路规模、张量秩与永久式分离
> 本章衔接第 13 章 Valiant 代数复杂性（积和式 $\#\mathsf{P}$/$\mathsf{VNP}$ 完全性）与卷六·第 17–20 章张量渐近谱/欧氏与算术张量几何，系统建立算术电路结构定理、偏导/移位偏导下界方法、矩阵乘法指数 $\omega$ 与激光法（Laser Method），以及基于轨道闭包/张量渐近不变量的 $\mathsf{VP}$ 与 $\mathsf{VNP}$ 分离主干。待补齐完整证明、Python/Rust 镜像与 6 道分层习题及解答。

## 20.1 算术电路结构、深度约化与部分导数下界

- TODO：Valiant–Skyum–Berkowitz–Rackoff（VSBR）深度约化定理（任何度数 $d$ 规模 $s$ 电路可压缩至深度 $O(\log d \log s)$、规模 $\operatorname{poly}(s, d)$）完整证明。
- TODO：部分导数（Nisan–Wigderson）、移位偏导（Shifted Partial Derivatives，Kayal）与常深度/齐次深度-4 电路指数下界（Gupta–Kamath–Kayal–Saptharishi）。
- TODO：Baur–Strassen 廉价梯度定理（回调卷十·第 1 章反向模式自动微分）推导初等对称多项式 $\Omega(n\log n)$ 下界。

## 20.2 张量秩、边界秩与矩阵乘法指数 $\omega$

- TODO：Strassen $2\times 2$ 矩阵乘法（秩 7 给出 $\omega \le \log_2 7 \approx 2.807$）、Bini 边界秩（Border Rank）与 Schönhage 渐近和定理（$\tau$ 定理）。
- TODO：Coppersmith–Winograd（CW）张量、激光法（Laser Method）与渐近谱接口（回调卷六·第 17–18 章 Strassen 支撑/量子泛函与欧氏定价）。
- TODO：为何 CW 家族自身存在激光法障碍（Ambainis–Filmus–Le Gall / Alman–Vassilevska Williams）。

## 20.3 $\mathsf{VP}$ 与 $\mathsf{VNP}$ 分离障碍与证明路线

- TODO：行列式复杂性 $\mathrm{dc}(\mathrm{perm}_n)$（Mignon–Ressayre 二次下界）、代数自然证明障碍（Grochow–Kumar–Saks–Saraf / Forbes–Shpilka–Volk）。
- TODO：Mulmuley–Sohoni 几何复杂度理论（GCT）：$\overline{\mathrm{GL}_{n^2}\cdot \det_m}$ 轨道闭包重数障碍及 Ikenmeyer–Mulmuley–Walter 否证单纯“发生障碍”（Occurrence Obstructions）。
- TODO：依托张量渐近不变量与结构化分离判准的 $\mathsf{VP} \neq \mathsf{VNP}$ 主干证明梳理与可验证步骤分解。

## 20.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SymPy) (a) 验证 Strassen 7 次乘法分解与 Laderman $3\times 3$ 秩 23 分解；(b) 构造矩阵乘法张量 $\langle 2,2,2\rangle$ 与 W-张量 $\sum e_i\otimes e_i\otimes e_1$（边界秩 2 但普通秩 3！）的逼近序列与平展秩（Flattening Rank）下界；(c) 实现小变量算术电路的偏导/移位偏导矩阵秩计算器对照 $\det_n$ vs $\mathrm{perm}_n$。
- TODO（习题，对应 `_sol_20.tex`）：(1) 易：用 $2\times 2$ 分块验证 Strassen 7 乘法与 18 加减恒等式并算递归复杂度；(2) 易：证明 W-张量 $e_0\otimes e_0\otimes e_1 + e_0\otimes e_1\otimes e_0 + e_1\otimes e_0\otimes e_0$ 的边界秩为 $2$ 而普通秩为 $3$；(3) 中：验证 $n=2$ 时 $\mathrm{perm}_2(x_{00},x_{01},x_{10},x_{11}) = \det_2(x_{00},-x_{01},x_{10},x_{11})$ 而 $n=3$ 不存在仿射投影到 $3\times 3$ 行列式；(4) 中：用 Baur–Strassen 证明计算 $\sum_{i=1}^n x_i^d$ 至少需要 $\Omega(n\log d)$ 门；(5) 难：证明 Schönhage 渐近和定理（从直和张量秩反推 $\omega$ 上界）；(6) 编：编写脚本搜索 $n=3$ 时 $\mathrm{perm}_3$ 的移位偏导矩阵秩并与 $\det_3$ 比较。
