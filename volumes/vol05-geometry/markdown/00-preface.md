{}

{ 前 言}
{ PREFACE}

{}

> 
   几何与拓扑研究的对象是“局部平凡、整体弯曲或扭转”的空间：在每一点附近，流形、向量丛与度量都可以写成坐标与矩阵；而曲率、上同调类、示性类与指标度量的，恰恰是这些局部描述无法拼成整体平凡结构的程度。本卷沿“**局部微积分 $\to$ 度量与曲率 $\to$ 代数拓扑不变量 $\to$ 纤维丛与规范场 $\to$ 整体定理与离散计算 $\to$ 现代辛拓扑与非交换几何**”的路线组织六编 22 章，综合 25 部开放获取原著，并为每章配以可直接运行的 Python（NumPy / SciPy）计算镜像。作为《超级数学》第五卷，本书调用第一卷的函子、伴随与模型范畴语言，第三卷的反函数定理、常微分方程、Fredholm 与椭圆正则性理论，以及第四卷的外代数、Clifford 代数、李代数与 DGA；全部原典出处与跨卷接口集中于附录 B。

### 一、原著蓝本与结构骨架

- **光滑流形与外微积分（第 1–3 章）**：以 **Liviu Nicolaescu**（*Lectures on the Geometry of Manifolds*）与 **Nigel Hitchin**（*Differentiable Manifolds*）为主干，处理图册、切丛、横截性、Lie 导数、Frobenius 定理、Stokes 定理与 de Rham 上同调。
- **Riemann 几何、几何流、度量几何与辛几何（第 4–8 章）**：综合 **Wolfgang Ziller** 的 Riemann 几何讲义、**Peter Topping**（Ricci 流）、**Sean Carroll**（广义相对论）、**Alexander–Kapovitch–Petrunin**（Alexandrov 几何）、**Lott–Villani**（最优传输与 Ricci 曲率）与 **Ana Cannas da Silva**（辛几何讲义与综述）。
- **代数拓扑与低维拓扑（第 9–13 章）**：依托 **Allen Hatcher**（*Algebraic Topology*、谱序列讲义、*Vector Bundles and K-Theory*）、**J.\,Peter May**（*A Concise Course*）、**Kathryn Hess**（有理同伦论）、**Daniel Freed**（配边理论）、**Bruno Martelli**（几何拓扑）与 **Jennifer Hom**（Heegaard Floer 同调）。
- **纤维丛、规范场与示性类（第 14–16 章）**：以 **Hatcher** 的向量丛讲义、**Nicolaescu** 的联络与 Chern–Weil 理论和 **José Figueroa-O'Farrill**（*Spin Geometry*）为主。
- **整体几何与计算几何拓扑（第 17–20 章）**：融合 **Nicolaescu**（*An Invitation to Morse Theory*、椭圆算子与 Dirac 算子）、**Andrei Moroianu**（Kähler 几何）、**Jean-Pierre Demailly**（复解析与微分几何）、**Keenan Crane**（离散微分几何）与 **Tamal Dey–Yusu Wang**（面向数据分析的计算拓扑）。
- **现代辛拓扑与非交换几何（第 21–22 章）**：整合 **Denis Auroux**（Fukaya 范畴导引）与 **Alain Connes**（非交换几何综述），贯通 $J$-全纯曲线、Floer 同调、Fukaya $A_\infty$-范畴、谱三元组、非交换环面、循环上同调与 Baum–Connes 装配映射。

### 二、四色卡片与每章结构

1. **墨绿卡片（低维标本卡）**：章首说明问题与动机，并在下文四大试水标本上预演本章的核心现象。
2. **藏青卡片（定义、定理与证明）**：核心定理给出完整证明；超出篇幅的深刻结论给出精确陈述，并明确标注“证明要点”或“证明从略”。
3. **灰底卡片**（Python 离散几何与拓扑代码镜像）：用 NumPy / SciPy 自包含地实现测地线积分、单纯同调、离散外微积分与持续同调等计算，并给出可复现的运行结果。
4. **琥珀卡片（局部$\to$整体障碍诊断）**：收录典型反例，并指出局部成立的性质在整体上失效时由哪个拓扑或几何不变量度量。
5. **藏靛卡片（无坐标 vs 局部坐标）**：并列同一对象的内蕴定义与坐标 / 组合表达，并说明它与其他章节的联系。
6. **分层习题与全解**：每章末配 6 道分层习题（**[基础]** 、**[进阶]** 、**[挑战]** 、**[编程]** ），完整解答独立成册《**超级几何学·习题全解**》。

### 三、记号与约定

- **流形与张量**：流形默认 Hausdorff、第二可数且光滑；采用 Einstein 求和约定。外积取行列式约定 $(\alpha\wedge\beta)(X, Y) = \alpha(X)\beta(Y) - \alpha(Y)\beta(X)$，从而 $\mathrm{d} x^1\wedge\cdots\wedge\mathrm{d} x^n$ 在标准立方体上积分为 $1$。
- **曲率**：$R(X, Y)Z = \nabla_X\nabla_Y Z - \nabla_Y\nabla_X Z - \nabla_{[X, Y]}Z$，截面曲率 $K(X, Y) = \langle R(X, Y)Y, X\rangle / (|X|^2|Y|^2 - \langle X, Y\rangle^2)$，故单位球面 $K \equiv 1$。主丛联络的曲率取 $F = \mathrm{d} A + \frac{1}{2}[A\wedge A]$（矩阵群时即 $\mathrm{d} A + A\wedge A$）。
- **Laplace 算子与号差**：第 6 章几何流沿用分析约定 $\Delta = \operatorname{div}\circ\operatorname{grad}$（非正）；第 17–20 章取 Hodge–Laplacian $\Delta = \mathrm{d}\mathrm{d}^* + \mathrm{d}^*\mathrm{d}$（非负）。Lorentz 度规号差取 $(-, +, +, +)$。
- **示性类与旋量**：$c(E) = \bigl[\det\bigl(I + \frac{i}{2\pi}F\bigr)\bigr]$；Clifford 关系取 $v\cdot w + w\cdot v = -2g(v, w)$，即卷四·第 1 章的 $\operatorname{C\ell}(V, q)$ 取 $q = -g$。
- **跨卷调用约定**：凡直接调用第一卷（函子性、余单子、模型范畴、Grothendieck 纤维化）、第三卷（反函数定理、线性常微分方程、Fredholm 与椭圆理论、热核）或第四卷（外代数、Clifford 代数、李代数、DGA）之处，正文以“卷一·第 $X$ 章”等形式标明，不再重复铺陈。

### 四、贯穿全卷的四大试水标本

| **标本** | **拓扑骨架** | **标志性现象** |
| --- | --- | --- |
| $S^1$ | $\pi_1 = {\mathbb{Z}}$，$H^1_{\mathrm{dR}} \cong {\mathbb{R}}$，$\chi = 0$ | $\mathrm{d}\theta$ 闭而不恰当；覆叠 ${\mathbb{R}} \to S^1$ |
| $S^2$ | 单连通，$\pi_3(S^2) \cong {\mathbb{Z}}$，$\chi = 2$ | 毛球定理、Gauss–Bonnet 公式、Hopf 纤维化与 Dirac 单极子 |
| $T^2$ | $\pi_1 = {\mathbb{Z}}^2$，平坦且可平行化，$\chi = 0$ | 调和形式 $\mathrm{d} x, \mathrm{d} y$；Gromov–Hausdorff 塌缩；Brillouin 区 Chern 数 |
| ${\mathbb{RP}}^n$ | $\pi_1 = {\mathbb{Z}}/2$（$n \ge 2$），$H^*(\,\cdot\,; {\mathbb{Z}}/2) = {\mathbb{Z}}/2[a]/(a^{n+1})$ | 偶数维不可定向；整系数同调的挠；$w(T{\mathbb{RP}}^n) = (1 + a)^{n+1}$ |

### 五、版式与跨卷输出

 本卷同步输出 **LaTeX 双栏/单栏矢量 PDF** 与 **Markdown 电子书**，向下为卷十提供几何工具：Riemann 流形上的优化与信息几何度规（本卷第 4 章）、综合曲率 $\mathrm{CD}(K, N)$ 与最优传输（本卷第 7 章）与辛积分器（本卷第 8 章）。

{}

{ 三套推荐阅读路线}

| **读者定位** | **推荐路径** | **核心收获** |
| --- | --- | --- |
| 微分几何主线 | 第 1–5 章 $\to$ 第 14–16 章 $\to$ 第 17–19 章 | 流形与外微积分、联络与曲率、纤维丛与示性类、Hodge 理论与 Atiyah–Singer 指标定理 |
| 代数拓扑与低维拓扑 | 第 1、3 章 $\to$ 第 9–12 章 $\to$ 第 13、16 章 | 基本群与覆叠、同调与对偶、纤维化与谱序列、$K$-理论与配边、纽结与三/四维流形 |
| 数学物理与计算 | 第 2–4 章 $\to$ 第 6–8 章 $\to$ 第 15、20–22 章 | Lie 导数与可积性、Ricci 流与广义相对论、辛力学与 Floer/Fukaya、规范场、非交换几何、DEC 与持续同调 |

> [!NOTE] 学习几何与拓扑的三个常用检验
> 面对一个新的几何或拓扑结论，可先做三项检验：**(1) 标本检验**：在 $S^1, S^2, T^2, {\mathbb{RP}}^n$ 上逐一验算，区分单连通与非单连通、可定向与不可定向、平坦与弯曲；**(2) 坐标无关检验**：确认所写的量在换坐标、换标架或规范变换下如何变化，张量与非张量（如 Christoffel 符号、规范势）不可混用；**(3) 局部$\to$整体障碍检验**：局部总能做到的事（解方程、取截面、平凡化、选定向）在整体上失败时，找出度量这种失败的不变量——de Rham 类、基本群、示性类或指标。
