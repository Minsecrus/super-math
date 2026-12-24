# 第 14 章 微扰量子场论、重正化与构造场论（$\phi^4_2 / \phi^4_3$）导引

> [!TIP] 从形式路径积分的紫外发散走向严格重正化与欧氏构造测度
> 本章横跨两套语言：物理侧的 Feynman 圈图、正规化与 BPHZ/Wilson 重正化群，以及严格分析侧的 Glimm–Jaffe 构造场论（$\phi^4_2$ 与 $\phi^4_3$）和近代随机量化视角（衔接卷七·第 9 章正则性结构）。待补齐完整证明、Python 数值验证与 6 道分层习题及解答。

## 14.1 自由标量场、生成泛函与 Wick 展开

- TODO：欧氏协方差 $C = (-\Delta + m^2)^{-1}$、高斯测度支撑（负 Sobolev 空间 $H^{-s}$）与 Wick 正规序 $:\!\phi^n\!:$ 递归定义。
- TODO：Feynman 规则、连通/1PI 图生成泛函（$W[J]$ 与有效作用量 $\Gamma[\phi]$）及树级–圈图 $\hbar$ 计数。

## 14.2 紫外发散、表面发散度与微扰重正化

- TODO：幂次计数定理（$\omega(G)$）、超可重正化（$\phi^4_2, \phi^4_3$）/可重正化（$\phi^4_4$, QED）/不可重正化分类。
- TODO：动量截断、Pauli–Villars 与维数正规化对照；BPHZ 森林公式（Zimmermann）与抵消项局部性。
- TODO：Callan–Symanzik 方程、$\beta$-函数、渐近自由（Yang–Mills 预告，衔第 16 章）与 Landau 极点。

## 14.3 Hopf 代数重正化视角（Connes–Kreimer）

- TODO：Feynman 图的余积 $\Delta(\Gamma)$ 与 Birkhoff 分解重构 BPHZ 抵消项（衔接卷四·第 15 章 Hopf 代数）。

## 14.4 严格构造场论：$P(\phi)_2$ 与 $\phi^4_3$ 测度

- TODO：Nelson 超收缩性估计（衔接卷七·第 4 章对数 Sobolev）、有限体 $P(\phi)_2$ 指数可积性证明（完整推导）。
- TODO：$\phi^4_3$ 紫外发散的二阶真空/质量抵消项、Glimm 相空间胞腔展开与 Hairer–Shen/Barashkov–Gubinelli 随机量化构造路线。
- TODO：反射正性与 OS 公理验证（回调第 13 章），以及 $d=4$ 平凡性（Aizenman–Duminil-Copin，衔第 12 章）。

## 14.5 典型陷阱、代码镜像与习题规划（待补）

- TODO（陷阱）：Borel 发散级数（Dyson 论点）——微扰展开不收敛但 $\phi^4_2$ 存在 Borel 可和唯一非微扰解。
- TODO（代码）：Python (NumPy/SciPy) 计算 1D/2D 格点 $\phi^4$ 单圈自能发散随截断 $\Lambda$ 的对数依赖、Wick 正规序矩阵元以及 $\phi^4_2$ 零维/单模 Borel 求和对比。
- TODO（习题，对应 `_sol_14.tex`）：(1) 易：$\phi^3_6 / \phi^4_4$ 表面发散度计算；(2) 易：维数正规化单圈泡泡积分；(3) 中：Wick 指数生成恒等式证明；(4) 中：Nelson 超收缩性推导 $P(\phi)_2$ 负指数可积；(5) 难：零维 $\phi^4$ 渐近级数系数阶乘增长与 Borel 可和性；(6) 编：2D 格点 $\phi^4$ HMC 采样验证质量重正化偏移。
