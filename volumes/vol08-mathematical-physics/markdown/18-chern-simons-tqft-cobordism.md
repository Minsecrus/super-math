# 第 18 章 Chern–Simons 理论、拓扑量子场论（TQFT）与配边假说

> [!TIP] 不依赖背景度规的量子场论将流形配边范畴函子化为代数与高阶范畴不变量
> 本章把卷一·第 12、18 章对称幺半/高阶范畴、卷五·第 12–13 章配边与纽结 Jones 多项式以及第 15 章 WZW 模型汇合成三维 Chern–Simons 理论与 Atiyah–Segal/Baez–Dolan 扩展 TQFT 框架。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 18.1 Atiyah–Segal 公理与 2D TQFT 的 Frobenius 代数分类

- TODO：定向配边对称幺半范畴 $\mathbf{Bord}_n^{\mathrm{or}}$ 与幺半函子 $Z : \mathbf{Bord}_n^{\mathrm{or}} \to \mathbf{Vect}_k$。
- TODO：完整证明定理 $\mathrm{Fun}^\otimes(\mathbf{Bord}_2^{\mathrm{or}}, \mathbf{Vect}_k) \simeq \mathbf{cFrob}_k$（交换 Frobenius 代数生成元与裤管关系图解）。
- TODO：闭/开 2D TQFT 与 Calabi–Yau / 知识 Frobenius 代数；状态和模型（Turaev–Viro 前奏）。

## 18.2 三维 Chern–Simons 理论与规范不变性

- TODO：Chern–Simons 作用量 $\frac{k}{4\pi}\int_M \operatorname{Tr}(A\wedge dA + \frac{2}{3}A\wedge A\wedge A)$、大规范变换与能级 $k \in {\mathbb{Z}}$ 量子化。
- TODO：运动方程即平坦联络 $F_A = 0$；边界 $\partial M = \Sigma$ 诱导 WZW 手征代数（回调第 15 章）。

## 18.3 Wilson 圈、Jones 多项式与 Reshetikhin–Turaev 不变量

- TODO：Witten 启发式推导：$\mathrm{SU}(2)_k$ Wilson 圈期望值与框化（Framing）给出 Jones 多项式及纽结绞结关系（Skein Relation，衔卷五·第 13 章）。
- TODO：模张量范畴（MTC）数据、Dehn 手术公式与 Reshetikhin–Turaev（RT）三维流形不变量严格构造；Turaev–Viro 与 RT 平方关系。

## 18.4 扩展 TQFT、配边假说与凝聚态拓扑相

- TODO：完全扩展 TQFT 作为 $(\infty, n)$-范畴函子（衔接卷一·第 18 章）、全可对偶对象（Fully Dualizable Objects）与 Baez–Dolan–Lurie 配边假说（Cobordism Hypothesis）陈述。
- TODO：紧李群规范 TQFT（Freed–Hopkins–Lurie–Teleman）与三维阿贝尔/非阿贝尔拓扑序（任意子、Toric Code、Fibonacci 任意子，联系卷九·第 15 章量子纠错）。

## 18.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy) 构造 $\mathrm{SU}(2)_k$（$k=1,2,3$）与 Ising/Fibonacci 模张量范畴的 $S, T$ 矩阵与 $F/R$-符号，自动计算三叶结/Hopf 链环与透镜空间 $L(p,1)$ 的 RT 不变量，并验证 $(ST)^3 = S^2$ 与 $\mathrm{SL}_2({\mathbb{Z}})$ 关系。
- TODO（习题，对应 `_sol_18.tex`）：(1) 易：验证 $k[{\mathbb{Z}}/n{\mathbb{Z}}]$ 为交换 Frobenius 代数并算亏格 $g$ 曲面值；(2) 易：证明 CS 作用量在大规范变换下改变 $2\pi k \cdot \deg(g)$；(3) 中：验证 $\mathrm{SU}(2)_k$ 任意子维数与总量子维数 $\mathcal{D}^2$；(4) 中：用 2D 状态和（三角剖分半单代数）重证三角恒等式不变性；(5) 难：证明闭曲面上的 2D 扩展 TQFT 对应半单 Frobenius 代数与配边假说在 $n=1$ 的验证；(6) 编：计算 $L(p,q)$ 的 $\mathrm{U}(1)_m$ 阿贝尔 Chern–Simons 配分函数。
