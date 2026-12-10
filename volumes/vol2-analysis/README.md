# 第二卷《超级分析学》（规划骨架）

> **Super Analysis: Real, Complex, Harmonic, Functional, PDE, and Stochastic Synthesis**  
> 镜像语言：**Python / Julia**（`SciPy` · `DifferentialEquations.jl` · `iisignature`） · 状态：骨架就绪

## 六大核心模块

1. **集合公理与拓扑分析地基**：ZFC 公理、选择公理/Zorn 引理与超限归纳、实数完备性等价环、点集拓扑、一致空间与紧致性、Tychonoff 定理、Baire 纲定理、Arzelà–Ascoli 定理、Stone–Weierstrass 逼近定理、Banach 压缩映射与隐函数/反函数定理。
2. **测度论、经典不等式与 $L^p$ 空间**：Carathéodory 外测度构造、Lebesgue 积分与三大收敛定理、Fubini–Tonelli 定理、Radon–Nikodym 与 Lebesgue 分解定理、Riesz 表示与测度弱收敛、Jensen/Hölder/Minkowski/Young 卷积不等式、$L^p$ 与 $L^{p,\infty}$ 空间几何及 Riesz–Thorin/Marcinkiewicz 插值定理。
3. **复分析与现代调和分析**：全纯刚性、Cauchy 积分公式、留数定理、辐角原理与 Rouché 定理、最大模原理、解析延拓与 Riemann 映射定理；Fourier 变换、Schwartz 空间与缓增分布、Plancherel 定理、Paley–Wiener 与不确定性原理；Hardy–Littlewood 极大函数、Calderón–Zygmund 奇异积分与 Hilbert 变换、Littlewood–Paley 分解与 BMO/Hardy 空间。
4. **泛函分析、谱理论与算子代数**：Banach 空间四大基石（Hahn–Banach/一致有界/开映射/闭图像）、Banach–Alaoglu 弱$^*$ 紧性与 Krein–Milman 定理；Hilbert 空间、紧算子与 Fredholm 择一性、无界自伴算子谱测度定理、Stone 单参数酉群定理；Banach 代数与 Gelfand 变换、$C^*$-代数与 GNS 构造、von Neumann 双交换子定理。
5. **PDE、变分法与微局部分析**：Sobolev 空间与弱导数、Gagliardo–Nirenberg–Sobolev 嵌入与 Rellich–Kondrachov 紧嵌入、变分直接法与 Euler–Lagrange 方程；椭圆 Lax–Milgram 与 De Giorgi–Nash–Moser 正则性、双曲能量法与有限传播速度、抛物热核/极值原理与 Hille–Yosida 半群；拟微分算子符号演算、微局部波前集与奇性传播。
6. **经典概率、遍历论、随机分析与粗糙路径**：独立性与 Borel–Cantelli 引理、特征函数、LLN/CLT/Cramér LDP、Birkhoff 与 von Neumann 遍历定理；条件期望、鞅收敛、可选停时与 Doob–Meyer 分解、布朗运动与二次变差、Itô 公式与 SDE、Girsanov 测度变换、Feynman–Kac 公式与 Kolmogorov/Fokker–Planck 对偶、Lyons 粗糙路径与迭代积分 Signature。

## 跨卷衔接

- 向上承接：**卷一**（度量/拓扑/Banach 范畴与泛性质视角）。
- 向下输出：**卷四**（Sobolev/椭圆正则性与热核支撑 Hodge/指标定理）、**卷六**（SDE 与 Fokker–Planck 对偶直连 Langevin 采样与 Wasserstein JKO 梯度流）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
