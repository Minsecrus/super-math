# 第 22 章 Connes 非交换几何：谱三元组、循环上同调与 Baum–Connes 鸟瞰

> [!TIP] 用算子代数与 Dirac 算子谱数据重构广义非交换空间
> 本章将卷三·第 13 章 Gelfand 对偶（交换 $C^*$-代数 $\leftrightarrow$ 紧拓扑空间）与第 16、19 章 Spin/Dirac 算子指标理论推向非交换领域：以谱三元组 $(\mathcal{A}, \mathcal{H}, D)$ 统一黎曼流形、叶状空间、群 $C^*$-代数与非交换环面 $\mathbb{T}^2_\theta$，建立循环上同调、Chern–Connes 特征与指标配对，并鸟瞰 Baum–Connes 装配映射与量子霍尔效应/谱作用量应用。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 22.1 谱三元组与 Connes 距离/重构定理

- TODO：为何经典商拓扑在无理旋转叶状空间 $\mathbb{T}^2/\text{流}$ 上退化；改用卷积 $C^*$-代数与非交换环面 $A_\theta = \langle U, V \mid VU = e^{2\pi i\theta} UV\rangle$。
- TODO：谱三元组 $(\mathcal{A}, \mathcal{H}, D)$（偶/奇分次 $\gamma$、实结构 $J$、一阶条件与正则性）；Connes 重构定理（满足七公理的交换谱三元组恰来自紧 $\mathrm{Spin}^c$ 黎曼流形）。
- TODO：Connes 度量公式 $d(\varphi, \psi) = \sup\{|\varphi(a) - \psi(a)| : \|[D, a]\| \le 1\}$ 还原黎曼测地距离（并推广至有限两点空间给出 Higgs 场距离直观）。

## 22.2 非交换积分、Dixmier 迹与循环上同调

- TODO：Wodzicki 非交换残数、Dixmier 迹 $\operatorname{Tr}_\omega(|D|^{-d})$ 重建流形体积积分（Weyl 律视角）。
- TODO：Hochschild 边界 $b$ 与 Connes 算子 $B$（$b^2 = B^2 = bB + Bb = 0$，回调卷四·第 6 章）构成 $(b, B)$-双复形、Connes 长正合列（SBI 序列）与周期循环上同调 $HP^*(\mathcal{A})$。
- TODO：算子代数 $K$-理论与周期循环上同调的 Chern–Connes 配对 $\langle \mathrm{ch}(e), \tau \rangle$（举例：非交换环面 Powers–Rieffel 投射的迹恰为 $\theta$，揭示整数约束！）。

## 22.3 局部指标公式、KK-理论与 Baum–Connes

- TODO：Connes–Moscovici 局部指标公式（非交换版 Atiyah–Singer 指标，回调第 19 章）。
- TODO：Kasparov 双变元 $KK$-理论与交积；Baum–Connes 装配映射 $\mu : K_*^{\mathrm{top}}(\underline{E}\Gamma) \to K_*(C^*_r(\Gamma))$ 及其对 Novikov 高阶符号差猜想与 Kadison–Kaplansky 幂等元猜想的蕴含。

## 22.4 物理接口：量子霍尔效应与谱作用量

- TODO：Bellissard 整数量子霍尔效应（IQHE）的非交换布里渊区（无序磁平移代数）与 Hall 电导量子化（回调第 16 章 Berry/Chern 数）。
- TODO：Chamseddine–Connes 谱作用量原理 $\operatorname{Tr}(f(D/\Lambda))$（热核展开重构爱因斯坦–希尔伯特作用量 + 标准模型 Higgs 势）。

## 22.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 在有限两点空间谱三元组 $({\mathbb{C}}\oplus{\mathbb{C}}, {\mathbb{C}}^2, D = \left(\begin{smallmatrix} 0 & m \\ \bar{m} & 0 \end{smallmatrix}\right))$ 上数值验证 Connes 距离恰为 $1/|m|$；(b) 构造截断无理旋转代数 $A_\theta$（$\theta = \frac{p}{q}$ 有理逼近）中的 Powers–Rieffel 投射矩阵 $e$，计算其非交换第一 Chern 数 $\tau_0(e[\delta_1(e), \delta_2(e)])/(2\pi i) = 1$ 及 $\operatorname{Tr}(e)/q \approx \theta$。
- TODO（习题，对应 `_sol_22.tex`）：(1) 易：证明圆周 $S^1$ 上 $D = -i\frac{\mathrm{d}}{\mathrm{d}\theta}$ 的 Connes 距离公式精准恢复弧长距离；(2) 易：验证两点空间 $D$ 的谱距离为 $1/|m|$；(3) 中：显式验证 $(b, B)$ 关系 $b^2 = B^2 = bB + Bb = 0$ 并计算 $HP^*({\mathbb{C}})$；(4) 中：构造无理旋转代数中的 Rieffel 投射并验证 $e = e^* = e^2$ 与迹 $\tau(e) = \theta$；(5) 难：证明无理旋转代数中导子 $(\delta_1, \delta_2)$ 诱导的 2-循环上闭链给出非交换 Chern 数整值性；(6) 编：数值计算 2D Hofstadter 蝴蝶磁布里渊区（$\phi = p/q$）各能隙 Chern 整数验证 Diophantine 方程 $q c + p d = 1$。
