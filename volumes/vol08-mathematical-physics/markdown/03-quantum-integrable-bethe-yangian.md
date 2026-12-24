# 第 3 章 量子可积系统：Bethe 拟设、转让矩阵与 Yangian 代数

> [!TIP] 以 Yang–Baxter 方程统一量子自旋链、二维格点模型与量子群
> 本章将经典零曲率对易流提升为算子值单值矩阵 $T(u)$ 的 RTT 关系，完整推导六顶点模型星–三角恒等式、一维 Heisenberg XXX/XXZ 链的坐标与代数 Bethe 拟设，并贯通 Drinfeld Yangian、仿射量子群与 KZ 方程。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 3.1 Yang–Baxter 方程、RTT 关系与二维顶点模型

- TODO：带谱参数 Yang–Baxter 方程 $R_{12}(u-v)R_{13}(u)R_{23}(v) = R_{23}(v)R_{13}(u)R_{12}(u-v)$（衔卷四·第 15 章辫群 $R$-矩阵）。
- TODO：六顶点模型 Boltzmann 权重、自由费米子线与冰模型（Lieb 残余熵 $\frac{4}{3}\sqrt{3}$ 预告）；由 RTT 导出转让矩阵对易族 $[t(u), t(v)] = 0$ 与对数导数提取局域 XXX/XXZ 哈密顿量。

## 3.2 坐标 Bethe 拟设与代数 Bethe 拟设（QISM）

- TODO：XXX 自旋链二磁振子散射矩阵 $S(p_1, p_2)$、周期边界 Bethe 方程与弦假设（String Hypothesis）。
- TODO：Faddeev 量子反散射方法（QISM）：$T(u) = \left(\begin{smallmatrix} A(u) & B(u) \\ C(u) & D(u) \end{smallmatrix}\right)$ 交换关系、赝真空 $|\Omega\rangle$ 上 $B(u_1)\cdots B(u_M)|\Omega\rangle$ 的“无用项抵消”与 Bethe 方程严格推导。
- TODO：反铁磁基态热力学极限（Hulthén 积分方程求 $E_0/L = \frac{1}{4} - \ln 2$）与低能自旋子（Spinon）色散。

## 3.3 Yangian 代数、仿射量子群与可积概率

- TODO：Drinfeld Yangian $Y(\mathfrak{sl}_2)$ 的 RTT 呈示、评估表示与 Drinfeld 多项式分类；量子仿射代数 $U_q(\widehat{\mathfrak{sl}_2})$ 与 Baxter $TQ$-方程。
- TODO：Gaudin 可积模型、KZ 微分方程与卷七·第 14 章 ASEP/随机六顶点模型之间的规范相似变换。

## 3.4 代码镜像与习题规划（待补）

- TODO（陷阱）：注意完备性问题——奇异 Bethe 根（含 $u_j = \pm i/2$）与 $SU(2)$ 最高权多重态缺失，需说明 Mukhin–Tarasov–Varchenko 定理与代数完备性判准。
- TODO（代码）：Python (NumPy/SciPy) 对 $L=6,8$ 周期 XXX 链做精确对角化与 Bethe 方程数值求解逐级比对，并计算 $L=4$ 六顶点模型配分函数（验证转移矩阵对易）。
- TODO（习题，对应 `_sol_03.tex`）：(1) 易：直接验证有理 $R$-矩阵 $R(u) = uI + iP$ 满足 Yang–Baxter 方程；(2) 易：由 $\left.\frac{\mathrm{d}}{\mathrm{d} u}\ln t(u)\right|_{u=0}$ 导出 XXX 链最近邻交换哈密顿量；(3) 中：推导两磁振子坐标 Bethe 方程与束缚态能量；(4) 中：用代数 Bethe 拟设 $A(u)B(v)$ 与 $D(u)B(v)$ 对易关系推出 $M=2$ 方程；(5) 难：用 Fourier 变换求解 Hulthén 反铁磁积分方程得 $\frac{1}{4}-\ln 2$；(6) 编：求解 $L=8, M=4$ 基态 Bethe 根并与 $\ln 2 - \frac{1}{4}$ 误差对照。
