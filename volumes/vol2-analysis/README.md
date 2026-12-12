# 第二卷《超级分析学：正则性、对偶、算子与随机演化》

> **Super Analysis: Regularity, Duality, Operators, and Stochastic Evolution**  
> 规格：**六编 21 章**（完备精装版 · 主书 123 页 + 独立《习题全解》23 页全 126 题 · 328 条英中索引） · 镜像语言：**Python**（`NumPy` / `SciPy`） · 状态：**已完成（双册 6 项门禁全零通过）**

## 前言与定制教学组件
- 分析学原著蓝本与结构骨架；记号与傅里叶归一化约定；三套阅读路线。
- **定制四色卡片**：量纲标度直觉卡 / 软硬分析双轨证明卡 / 病理反例专栏 / Python 数值仿真镜像。
- **四大试水函数空间**：$\mathbb{R}^n$、$\mathbb{T}^n$、$\ell^p$、$C([0,1])$。

## 完整编章细目

### 第一编 完备性、拓扑与非线性分析地基
- **第 1 章 集合公理、超限归纳与实数完备性等价环**：1.1 ZFC 公理系统、选择公理、Zorn 引理与超限归纳；1.2 实数完备性的七大等价命题与 Dedekind/Cauchy 构造；1.3 序拓扑、Cantor 集与病态实函数初遇；1.4 数值镜像：浮点实数陷阱与 Cantor 魔鬼函数的递归构造（Python / NumPy）· 本章习题。
- **第 2 章 点集拓扑、一致空间与紧致性理论**：2.1 拓扑空间、网与滤子收敛及一致空间（Uniform Spaces）；2.2 紧致性、Tychonoff 定理与局部紧化（调用卷一 Ch.5/7 超滤子视角）；2.3 Baire 纲定理、Arzelà–Ascoli 紧性判准与 Stone–Weierstrass 逼近定理；2.4 数值镜像：等度连续性失效的震荡族与多项式逼近误差可视化（Python）· 本章习题。
- **第 3 章 度量不动点、拓扑度与经典非线性分析**：3.1 Banach 压缩映射原理、Picard–Lindelöf 常微分方程局部适定性与 Schauder/Leray–Schauder 不动点定理；3.2 Banach 空间中的 Fréchet 微分与高阶变分；3.3 隐函数定理、反函数定理与常秩定理的分析版本；3.4 数值镜像：不动点迭代收缩率监测与 Newton–Kantorovich 局部收敛域（Python / SciPy）· 本章习题。

### 第二编 测度论、几何测度论与 $L^p$ 几何
- **第 4 章 测度构造与 Lebesgue 积分引擎**：4.1 $\sigma$-代数、Carathéodory 外测度扩张与 Lebesgue 测度；4.2 可测函数、三大收敛定理（单调收敛、Fatou 引理、控制收敛）与 Egorov/Lusin 定理；4.3 乘积测度、Fubini–Tonelli 换序定理与不可交换反例；4.4 数值镜像：Riemann 不可积与 Lebesgue 可积的采样对照及 Fubini 奇异核检验（Python）· 本章习题。
- **第 5 章 符号测度、几何测度论与测度弱收敛**：5.1 符号测度、Hahn–Jordan 分解、Radon–Nikodym 定理、有界变差函数与 Lebesgue 微分定理；5.2 几何测度论（GMT）核心：Hausdorff 测度与分形维数、面积/余面积公式、高维 $\mathrm{BV}(\Omega)$/有限周长集（Caccioppoli 集）与等周不等式；5.3 Riesz–Markov–Kakutani 表示定理、测度弱收敛与 Prokhorov 紧性；5.4 数值镜像：Cantor 集盒维数估计、奇异测度逼近与经验分布弱收敛模拟（Python / SciPy）· 本章习题。
- **第 6 章 经典不等式引擎、$L^p$ 空间与算子插值**：6.1 标度齐次直觉：Jensen、Hölder、Minkowski 与 Young 卷积不等式；6.2 $L^p$ 空间完备性、对偶性与弱 $L^{p,\infty}$（Marcinkiewicz）空间几何；6.3 算子插值：Riesz–Thorin 复插值定理与 Marcinkiewicz 实插值定理；6.4 数值镜像：Young 卷积临界指数边界扫描与 $L^p$ 单位球几何（Python）· 本章习题。

### 第三编 复分析、多复变与现代调和分析
- **第 7 章 全纯刚性、Cauchy 积分、留数与调和位势**：7.1 Cauchy–Riemann 方程、全纯刚性与 Cauchy 积分公式；7.2 孤立奇点、Laurent 展开、留数定理、辐角原理与 Rouché 定理；7.3 最大模原理、Schwarz 引理、Riemann 映射定理与调和函数位势论（Poisson 核、Harnack 不等式与 Perron 方法）；7.4 数值镜像：围道留数数值积分、零点计数与共形映射（Schwarz–Christoffel）仿真（Python / SciPy）· 本章习题。
- **第 8 章 整函数分解、黎曼面、解析数论与多复变导引**：8.1 整函数与亚纯函数：Weierstrass 乘积分解、Hadamard 分解与 Mittag–Leffler 定理；8.2 $\Gamma$ 函数、Riemann $\zeta(s)$ 解析延拓与函数方程、Dirichlet $L$-函数与素数定理（PNT，直连卷三 Ch.11/18）；8.3 复环面椭圆函数（Weierstrass $\wp$ 函数）、黎曼面单值化概览与多复变（SCV）初探（Hartogs 延拓现象、伪凸域与 $\bar\partial$-问题，直连卷四 Ch.18）；8.4 数值镜像：临界带内 $\zeta(\frac{1}{2}+it)$ 零点追踪、素数计数 $\pi(x)$ vs $\mathrm{Li}(x)$ 与 $\wp(z)$ 双周期相图（Python / SciPy）· 本章习题。
- **第 9 章 Fourier 变换、Schwartz 空间与缓增分布**：9.1 环面 Fourier 级数、Dirichlet 核与 $L^1$ 处处发散反例；9.2 Schwartz 速降空间 $\mathcal{S}(\mathbb{R}^n)$、Fourier 逆转、Poisson 求和与 Plancherel 定理；9.3 缓增分布 $\mathcal{S}'(\mathbb{R}^n)$、广义导数、常系数 PDE 基本解/Green 函数（$-\Delta G = \delta$）、Paley–Wiener 定理与 Heisenberg 不确定性原理；9.4 数值镜像：FFT 频谱泄漏、Gibbs 现象与时频局域化不确定性验证（Python / SciPy）· 本章习题。
- **第 10 章 现代调和分析：奇异积分、频率分解与振荡积分**：10.1 覆盖引理（Vitali / Calderón–Zygmund）与 Hardy–Littlewood 极大函数；10.2 Calderón–Zygmund 奇异积分算子与 Hilbert 变换的 $L^p$ 有界性；10.3 Littlewood–Paley 二进频率分解、Hardy 空间 $H^1$/BMO 对偶与振荡积分稳相法（van der Corput / 稳相渐近）；10.4 数值镜像：Hilbert 变换主值奇异核与 Littlewood–Paley 频带拆解实验（Python）· 本章习题。

### 第四编 泛函分析、谱理论与算子代数
- **第 11 章 Banach 空间、局部凸空间与弱紧性**：11.1 Hahn–Banach 延拓与几何分离定理及不连续泛函反例；11.2 一致有界性原理、开映射定理与闭图像定理；11.3 弱拓扑与弱$^*$ 拓扑、Banach–Alaoglu、Krein–Milman 极点定理及局部凸/Fréchet 空间与 Schwartz 核定理（为 Ch.9/18 分布算子筑基）；11.4 数值镜像：极点重构与弱收敛不蕴含强收敛的振荡序列演示（Python）· 本章习题。
- **第 12 章 Hilbert 空间、Fredholm 理论与无界自伴算子谱定理**：12.1 正交投影、Riesz 表示、紧算子谱分解与 Fredholm 择一性；12.2 无界闭算子、定义域陷阱、对称 vs 本质自伴与亏指数判准；12.3 无界自伴算子谱测度定理与 Stone 单参数酉群定理；12.4 数值镜像：非正规算子伪谱敏感性反例与离散 Schrödinger 算子谱演化（Python / SciPy）· 本章习题。
- **第 13 章 算子代数导引：$C^*$-代数与 von Neumann 代数**：13.1 交换 Banach 代数与 Gelfand–Naimark 变换（调用卷一 Ch.3 对偶等价）；13.2 非交换 $C^*$-代数、正泛函与 GNS（Gelfand–Naimark–Segal）构造；13.3 算子拓扑、von Neumann 双交换子定理与因子分类掠影；13.4 数值镜像：有限维矩阵 $C^*$-代数上的 GNS 表示与态纯化计算（Python / NumPy）· 本章习题。

### 第五编 动力系统、变分法、偏微分方程与微局部分析
- **第 14 章 常微分方程定性理论、Sturm–Liouville 与光滑动力系统**：14.1 线性 ODE 系统、矩阵指数、Floquet 理论与 Sturm–Liouville 边值谱展开；14.2 非线性定性理论：Hartman–Grobman 线性化、稳定/不稳定/中心流形定理、Lyapunov 稳定性、Poincaré–Bendixson 定理与 Hopf 分岔；14.3 光滑动力系统与混沌：Smale 马蹄、双曲/Anosov 系统、Lyapunov 指数、拓扑熵与 KAM 环面保持理论掠影（呼应卷四 Ch.8 辛力学）；14.4 数值镜像：Van der Pol 极限环相图、Logistic/Hopf 分岔图与 Lorenz 最大 Lyapunov 指数计算（Python / SciPy）· 本章习题。
- **第 15 章 Sobolev 空间、紧嵌入与现代变分法**：15.1 弱导数、Sobolev 空间 $W^{k,p}(\Omega)$、迹定理与标度临界指数；15.2 Gagliardo–Nirenberg–Sobolev 嵌入与 Rellich–Kondrachov 紧嵌入；15.3 弱下半连续性、变分直接法、Euler–Lagrange 方程与非凸临界点理论（Palais–Smale 条件与 Ambrosetti–Rabinowitz 山路引理）；15.4 数值镜像：二维极小能量泛函有限元验证与双井势山路鞍点搜索（Python / SciPy）· 本章习题。
- **第 16 章 经典线性 PDE 三大范式：椭圆、双曲与抛物**：16.1 椭圆方程：Green 函数、Lax–Milgram 弱解、Schauder 估计与 De Giorgi–Nash–Moser 正则性；16.2 双曲方程：能量估计、有限传播速度与特征线法；16.3 抛物方程：热核表示、极值原理与 Hille–Yosida 算子半群理论；16.4 数值镜像：热核平滑效应、波方程依赖域与非光滑系数椭圆解对比（Python / JAX）· 本章习题。
- **第 17 章 非线性 PDE：双曲守恒律、粘性解与色散方程**：17.1 非线性双曲守恒律：特征相交与激波形成、Rankine–Hugoniot 跳跃条件、Lax/Kruzhkov $L^1$ 熵解唯一性（直供卷六 Ch.8 FVM）；17.2 Hamilton–Jacobi 方程与 Crandall–Lions 粘性解（Viscosity Solutions，比较原理与最优控制连接，直供卷六 Ch.14）；17.3 色散 PDE（非线性 Schrödinger 方程 NLS / KdV）：守恒律、稳相衰减、Strichartz 估计与 Leray–Hopf Navier–Stokes 弱解掠影；17.4 数值镜像：无粘 Burgers 激波/稀疏波解析演化与分裂步长法（Split-Step Fourier）求解 1D 孤子 NLS（Python / JAX）· 本章习题。
- **第 18 章 微局部分析：拟微分算子、半经典与奇性传播**：18.1 符号类 $S^m_{\rho,\delta}$、拟微分算子 $\Psi\mathrm{DO}$、Weyl 量子化与 Kohn–Nirenberg 复合演算；18.2 椭圆正则性与参量构造（Parametrix，衔卷二 Ch.9 基本解）；18.3 波前集（Wavefront Set）与 Hörmander 奇性沿双特征线传播定理；18.4 数值镜像：相空间短时 Fourier / Wigner 分布追踪波包奇性传播（Python / SciPy）· 本章习题。

### 第六编 概率论、遍历论、随机分析与控制
- **第 19 章 现代概率极限定理、遍历论与 Markov/Lévy 过程**：19.1 独立性、Borel–Cantelli 引理、0–1 律、特征函数、LLN/CLT 与 Cramér 大偏差原理（LDP）；19.2 保测动力系统、Poincaré 复现、von Neumann $L^2$ 与 Birkhoff 逐点遍历定理（呼应 Ch.14 拓扑动力系统）；19.3 离散与连续时间 Markov 过程、Feller 半群生成元（衔 Ch.16.3 Hille–Yosida）、Poisson 过程与 Lévy–Khintchine 跳跃过程分解；19.4 数值镜像：LDP 罕见事件重要抽样、无理旋转遍历平均与复合 Poisson/$\alpha$-稳定 Lévy 跳跃轨迹模拟（Python / NumPy）· 本章习题。
- **第 20 章 条件期望与鞅论**：20.1 条件期望作为 $L^2$ 正交投影与滤子空间；20.2 离散与连续时间鞅、Doob 极大不等式与鞅收敛定理；20.3 可选停时定理（Optional Stopping）与 Doob–Meyer 分解；20.4 数值镜像：停时破产概率边界测试与鞅差分解验证（Python）· 本章习题。
- **第 21 章 布朗运动、Itô 随机分析、随机控制/滤波与粗糙路径**：21.1 布朗运动构造、处处不可微性与二次变差 $[B]_t = t$；21.2 Itô 随机积分、Itô 公式、SDE 适定性、Girsanov 测度变换、Feynman–Kac 与 Kolmogorov/Fokker–Planck 前后向对偶；21.3 随机滤波（Kallianpur–Striebel / Kalman–Bucy 滤波方程）与随机最优控制（动态规划与 HJB 验证定理，衔 Ch.17 粘性解与卷六 Ch.14）；21.4 超越半鞅：Lyons 粗糙路径、迭代积分 Signature、奇异 SPDE（正则性结构）掠影与数值镜像（Python / Diffrax + `iisignature`）· 本章习题。

### 书末附录
- **附录 A**：分析学核心术语中英对照与“不等式—代码”速查词典
- **附录 B**：原著蓝本定位与跨卷接口溯源表 · **名词索引**

## 跨卷衔接与原典
- 向上承接：**卷一**（Ch.3 Gelfand 对偶、Ch.5/7 紧致性与超滤子单子）。
- 向下输出：**卷三**（$\zeta(s)$/PNT、椭圆函数 $\wp$）、**卷四**（多复变 $\bar\partial$、Fredholm 指标、Sobolev/椭圆正则性与热核）、**卷五**（复分析奇点与鞍点法）、**卷六**（隐函数微分、Sobolev 弱形式、非线性守恒律熵解与 HJB 粘性解、SDE/Fokker–Planck 与随机最优控制）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
