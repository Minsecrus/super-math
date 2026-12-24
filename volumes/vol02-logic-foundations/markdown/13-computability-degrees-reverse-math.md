# 第 13 章 图灵度、算术/解析层级与逆向数学五大系统

> [!TIP] 测定经典数学定理各自所需的最小公理强度
> 本章在卷九·第 10 章图灵机与停机不可判定性基础上，深入递归论的精细结构（Post 问题、Friedberg–Muchnik 有限伤害优先法、低基定理），并全面展开 Friedman–Simpson 逆向数学计划：标定实分析、组合、代数与拓扑核心定理在“五大基准系统”（$\mathrm{RCA}_0 < \mathrm{WKL}_0 < \mathrm{ACA}_0 < \mathrm{ATR}_0 < \Pi^1_1\text{-}\mathrm{CA}_0$）中的精确等价位置。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 13.1 算术层级、图灵跳跃与优先法

- TODO：c.e. 集刻画、Post 定理（$\Delta^0_{n+1} \iff \le_T \emptyset^{(n)}$）与相对化停机跳跃 $A'$。
- TODO：Post 问题（是否存在非零非完全 c.e. 度）与 Friedberg–Muchnik 有限伤害优先法完整构造；Sacks 密度定理陈述与 Jockusch–Soare 低基定理（Low Basis Theorem，即 $\mathrm{WKL}_0$ 计算复杂性根基）。

## 13.2 二阶算术编码与前两大系统（$\mathrm{RCA}_0, \mathrm{WKL}_0$）

- TODO：在 $\mathrm{RCA}_0$（递归概括 + $\Sigma^0_1$-归纳）中编码 ${\mathbb{Q}}, {\mathbb{R}}$、可分度量空间与连续函数。
- TODO：证明 $\mathrm{WKL}_0$（弱 König 引理：无限二元树有无限路径）在 $\mathrm{RCA}_0$ 上等价于：Heine–Borel 紧性、闭区间连续函数有界/达最值、Brouwer 不动点、Peano ODE 局部解存在性、Hahn–Banach 可分版本及每个交换环有极大理想（衔接卷三与卷四）。
- TODO：$\mathrm{WKL}_0$ 对 $\Pi^1_1$ 语句相对于 $\mathrm{RCA}_0$ 的保守性（Harrington 定理，利用力迫/低基）。

## 13.3 三大强系统与逆向数学“动物园”

- TODO：$\mathrm{ACA}_0$（算术概括）等价于：Bolzano–Weierstrass、单调有界收敛、Arzelà–Ascoli、König 无限树引理、Noether 环 Hilbert 基定理、任意域存在代数闭包。
- TODO：$\mathrm{ATR}_0$（算术超限递归，证明论序数 $\Gamma_0$）等价于：良序可比性、Lusin $\Sigma^1_1$ 分离、Ulm 阿贝尔群定理与开/Clopen 决定性。
- TODO：$\Pi^1_1\text{-}\mathrm{CA}_0$ 等价于：Cantor–Bendixson 分解、Silver 补分析定理、每个阿贝尔群为可除群与约化群直和；以及超出线性序列的“动物园”——二元二色 Ramsey 定理 $\mathrm{RT}^2_2$（Seetapun 与 Liu 定理：$\mathrm{RT}^2_2$ 不蕴含 $\mathrm{WKL}_0$ 亦不被其蕴含）。

## 13.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 模拟 Friedberg–Muchnik 有限伤害优先法构造阶段表（实时追踪需求 $R_e$ 满足、见证值选择与受伤次数上限 $2^e$）并实现一阶/二阶算术公式 $\Sigma^0_n / \Pi^0_n$ 范式层级分类器。
- TODO（习题，对应 `_sol_13.tex`）：(1) 易：证每个无限计算二元树未必有计算路径（Kleene 树）；(2) 易：证明 $\mathrm{RCA}_0$ 上单调有界实数列收敛推出 $\mathrm{ACA}_0$（用算术单射像逼近）；(3) 中：证明 $\mathrm{RCA}_0$ 上 $\mathrm{WKL}_0$ 等价于 $[0,1]$ 上连续函数达最大值；(4) 中：核验 Friedberg–Muchnik 构造中需求 $R_e$ 至多被伤害 $2^e - 1$ 次；(5) 难：证明 $\mathrm{RCA}_0$ 上“每个可数交换环有素理想”等价于 $\mathrm{WKL}_0$；(6) 编：编写有限树 Kleene 不可计算分支模拟器验证低基定理强制选择左/右子树启发。
