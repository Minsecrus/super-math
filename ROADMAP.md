# 《超级数学》全六卷知识点蓝图与跨卷架构（ROADMAP · 完备精装版）

> **出版体例与撰写原则**：全六卷严格对齐第一卷《超级范畴论》的出版体例——采用 8pt 紧凑双栏瑞士网格排版，每卷均配备“前言（原著蓝本、定制四色卡片、试水模型、阅读路线）+ 编/章/节正文 + 每章 6 道分层习题（配独立《习题全解》）+ 附录 A（中英术语与数学—代码速查词典）+ 附录 B（原典溯源与跨卷调用矩阵）+ 名词索引”。各卷直接调用第一卷的泛性质、伴随、阿贝尔范畴、算畴、纤维化、导出/模型范畴与 $\lambda$-演算内核，不重复铺陈基础推导；以**知识点完整深度与严格证明为第一优先**，不因控页削减要点（完备精装版全六卷共 **119 章**，六卷主书合计 **658 页**，配独立《习题全解》全 714 题）。全书统一采用 **5 种镜像语言**（Haskell / TypeScript / Lean 4 / Rust / Python）。

---

## 六卷总览表

| 卷次 | 书名 | 编 / 章规格 | 双栏版篇幅 / 目标 | 配套代码与形式化镜像 |
| :---: | :--- | :---: | :---: | :--- |
| **第一卷** | 《超级范畴论：结构、计算与高阶综合》 | 五编 18 章（已完成） | 82 页 | Haskell / TypeScript |
| **第二卷** | 《超级分析学：正则性、对偶、算子与随机演化》 | 六编 21 章（已完成） | 101 页 + 23 页全解 | Python（NumPy / SciPy / JAX / Diffrax / iisignature） |
| **第三卷** | 《超级代数学：对称、分类、几何对偶与算术前沿》 | 六编 20 章（已完成） | 140 页 + 38 页全解 | Lean 4 (+ Python / SymPy) |
| **第四卷** | 《超级几何学：流形、曲率、同伦与规范场》 | 五编 20 章（已完成） | 110 页 + 28 页全解 | Python（NumPy / SciPy） |
| **第五卷** | 《超级计算理论：组合、逻辑、复杂度与现代密码》 | 六编 20 章（已完成） | 112 页 + 25 页全解 | Rust 2021 / Python（NumPy / SciPy 自包含实现，正文对照 `arkworks-rs` / `Z3`） |
| **第六卷** | 《超级计算数学：逼近、数值、优化与高维随机》 | 五编 20 章（已完成） | 113 页 + 25 页全解 | Python（NumPy / SciPy 自包含实现，正文对照 `JAX` / `Optax` / `FEniCS` / `CVXPY`） |

---

## 跨卷依赖与知识骨架图

```mermaid
flowchart TB
  V1["第一卷《超级范畴论》<br/>五编 18 章（已完成）<br/>Haskell / TypeScript"]
  V2["第二卷《超级分析学》<br/>六编 21 章（已完成）<br/>Python (SciPy / JAX)"]
  V3["第三卷《超级代数学》<br/>六编 20 章（已完成）<br/>Lean 4 / SymPy"]
  V4["第四卷《超级几何学》<br/>五编 20 章（已完成）<br/>Python"]
  V5["第五卷《超级计算理论》<br/>六编 20 章（已完成）<br/>Rust / Python"]
  V6["第六卷《超级计算数学》<br/>五编 20 章（已完成）<br/>Python (NumPy / SciPy)"]

  V1 -->|"超滤子单子 · Gelfand 对偶 · 极限"| V2
  V1 -->|"阿贝尔/导出/模型 · 算畴 · 层/纤维化 · Kan 扩张"| V3
  V1 -->|"余楔 Stokes · 万有覆叠余单子 · 辫幺半/稳定 ∞-范畴 · 超迹"| V4
  V1 -->|"类型半环 · CCC/λ-演算 · Lawvere 不动点 · ZX-演算"| V5
  V2 -->|"ζ(s)/PNT · 椭圆函数 ℘"| V3
  V2 -->|"多复变 ∂̄ · Fredholm · Sobolev/椭圆正则 · 热核"| V4
  V2 -->|"复分析奇点 · 留数与鞍点法"| V5
  V2 -->|"隐函数微分 · Sobolev · 守恒律熵解/HJB 粘性解 · SDE/Fokker-Planck"| V6
  V3 -->|"自由群融积 · Clifford · 李代数 · 量子群 R-矩阵 · DGA"| V4
  V3 -->|"轨道-稳定子 · 有限域 · 实闭域 · 代数曲线"| V5
  V3 -->|"实代数 SOS · 多项式代数"| V6
  V4 -->|"黎曼几何/信息度规 · 综合曲率 CD(K,N) · 辛流形"| V6
  V5 -->|"谱图 Cheeger · #P 采样等价 · LP/SDP · 概率方法"| V6
```

---

## 第一卷：《超级范畴论：结构、计算与高阶综合》（已完成 · 82 页 · 五编 18 章）

**SUPER CATEGORY THEORY: STRUCTURE, COMPUTATION, AND HIGHER SYNTHESIS**

- **第一编 范畴的语言与结构思维**：第 1 章 范畴、态射与对偶；第 2 章 泛性质、代数数据类型与类型半环；第 3 章 函子、自然变换与范畴等价。
- **第二编 范畴论的三大支柱**：第 4 章 米田引理与可表函子；第 5 章 极限与余极限；第 6 章 伴随函子。
- **第三编 计算、效应与普适综合**：第 7 章 单子、余单子与代数；第 8 章 Kan 扩张与端/余端演算。
- **第四编 类型、同调、Topos 与张量丰富宇宙**：第 9 章 笛卡尔闭范畴、$\lambda$-演算与 Lawvere 不动点；第 10 章 阿贝尔范畴与同调代数；第 11 章 Topos 与层论；第 12 章 幺半、线性与量子范畴；第 13 章 丰富范畴与超范畴。
- **第五编 现代代数、纤维化、同伦与高阶综合**：第 14 章 代数理论、算畴、正则与局部可表示范畴；第 15 章 单子复合、代数效应与应用范畴论；第 16 章 Grothendieck 纤维化与依值类型；第 17 章 局部化、导出范畴与模型范畴；第 18 章 高阶范畴与同伦类型论。
- **代码镜像**：Haskell / TypeScript。

---

## 第二卷：《超级分析学：正则性、对偶、算子与随机演化》（已完成 · 101 页 + 126 题全解 · 六编 21 章）

**SUPER ANALYSIS: REGULARITY, DUALITY, OPERATORS, AND STOCHASTIC EVOLUTION**

- **前言**：分析学原著蓝本与结构骨架；定制四色卡片（量纲标度直觉卡 / 软硬分析双轨证明卡 / 病理反例博物馆 / Python 数值仿真镜像）；记号与傅里叶归一化约定；四大试水函数空间（$\mathbb{R}^n$、$\mathbb{T}^n$、$\ell^p$、$C([0,1])$）；三套阅读路线。
- **第一编 完备性、拓扑与非线性分析地基**
  - **第 1 章 集合公理、超限归纳与实数完备性等价环**：1.1 ZFC 公理系统、选择公理、Zorn 引理与超限归纳；1.2 实数完备性的七大等价命题与 Dedekind/Cauchy 构造；1.3 序拓扑、Cantor 集与病态实函数初遇；1.4 数值镜像：浮点实数陷阱与 Cantor 魔鬼函数的递归构造（Python / NumPy）· 本章习题。
  - **第 2 章 点集拓扑、一致空间与紧致性引擎**：2.1 拓扑空间、网与滤子收敛及一致空间（Uniform Spaces）；2.2 紧致性、Tychonoff 定理与局部紧化（调用卷一 Ch.5/7 超滤子视角）；2.3 Baire 纲定理、Arzelà–Ascoli 紧性判准与 Stone–Weierstrass 逼近定理；2.4 数值镜像：等度连续性失效的震荡族与多项式逼近误差可视化（Python）· 本章习题。
  - **第 3 章 度量不动点、拓扑度与经典非线性分析**：3.1 Banach 压缩映射原理、Picard–Lindelöf 常微分方程局部适定性与 Schauder/Leray–Schauder 不动点定理；3.2 Banach 空间中的 Fréchet 微分与高阶变分；3.3 隐函数定理、反函数定理与常秩定理的分析版本；3.4 数值镜像：不动点迭代收缩率监测与 Newton–Kantorovich 局部收敛域（Python / SciPy）· 本章习题。
- **第二编 测度论、几何测度论与 $L^p$ 几何**
  - **第 4 章 测度构造与 Lebesgue 积分引擎**：4.1 $\sigma$-代数、Carathéodory 外测度扩张与 Lebesgue 测度；4.2 可测函数、三大收敛定理（单调收敛、Fatou 引理、控制收敛）与 Egorov/Lusin 定理；4.3 乘积测度、Fubini–Tonelli 换序定理与不可交换反例；4.4 数值镜像：Riemann 不可积与 Lebesgue 可积的采样对照及 Fubini 奇异核检验（Python）· 本章习题。
  - **第 5 章 符号测度、几何测度论与测度弱收敛**：5.1 符号测度、Hahn–Jordan 分解、Radon–Nikodym 定理、有界变差函数与 Lebesgue 微分定理；5.2 几何测度论（GMT）核心：Hausdorff 测度与分形维数、面积/余面积公式、高维 $\mathrm{BV}(\Omega)$/有限周长集（Caccioppoli 集）与等周不等式；5.3 Riesz–Markov–Kakutani 表示定理、测度弱收敛与 Prokhorov 紧性；5.4 数值镜像：Cantor 集盒维数估计、奇异测度逼近与经验分布弱收敛模拟（Python / SciPy）· 本章习题。
  - **第 6 章 经典不等式引擎、$L^p$ 空间与算子插值**：6.1 标度齐次直觉：Jensen、Hölder、Minkowski 与 Young 卷积不等式；6.2 $L^p$ 空间完备性、对偶性与弱 $L^{p,\infty}$（Marcinkiewicz）空间几何；6.3 算子插值：Riesz–Thorin 复插值定理与 Marcinkiewicz 实插值定理；6.4 数值镜像：Young 卷积临界指数边界扫描与 $L^p$ 单位球几何（Python）· 本章习题。
- **第三编 复分析、多复变与现代调和分析**
  - **第 7 章 全纯刚性、Cauchy 积分、留数与调和位势**：7.1 Cauchy–Riemann 方程、全纯刚性与 Cauchy 积分公式；7.2 孤立奇点、Laurent 展开、留数定理、辐角原理与 Rouché 定理；7.3 最大模原理、Schwarz 引理、Riemann 映射定理与调和函数位势论（Poisson 核、Harnack 不等式与 Perron 方法）；7.4 数值镜像：围道留数数值积分、零点计数与共形映射（Schwarz–Christoffel）仿真（Python / SciPy）· 本章习题。
  - **第 8 章 整函数分解、黎曼面、解析数论与多复变导引**：8.1 整函数与亚纯函数：Weierstrass 乘积分解、Hadamard 分解与 Mittag–Leffler 定理；8.2 $\Gamma$ 函数、Riemann $\zeta(s)$ 解析延拓与函数方程、Dirichlet $L$-函数与素数定理（PNT，直连卷三 Ch.11/18）；8.3 复环面椭圆函数（Weierstrass $\wp$ 函数）、黎曼面单值化概览与多复变（SCV）初探（Hartogs 延拓现象、伪凸域与 $\bar\partial$-问题，直连卷四 Ch.18）；8.4 数值镜像：临界带内 $\zeta(\frac{1}{2}+it)$ 零点追踪、素数计数 $\pi(x)$ vs $\mathrm{Li}(x)$ 与 $\wp(z)$ 双周期相图（Python / SciPy）· 本章习题。
  - **第 9 章 Fourier 变换、Schwartz 空间与缓增分布**：9.1 环面 Fourier 级数、Dirichlet 核与 $L^1$ 处处发散反例；9.2 Schwartz 速降空间 $\mathcal{S}(\mathbb{R}^n)$、Fourier 逆转、Poisson 求和与 Plancherel 定理；9.3 缓增分布 $\mathcal{S}'(\mathbb{R}^n)$、广义导数、常系数 PDE 基本解/Green 函数（$-\Delta G = \delta$）、Paley–Wiener 定理与 Heisenberg 不确定性原理；9.4 数值镜像：FFT 频谱泄漏、Gibbs 现象与时频局域化不确定性验证（Python / SciPy）· 本章习题。
  - **第 10 章 现代调和分析：奇异积分、频率分解与振荡积分**：10.1 覆盖引理（Vitali / Calderón–Zygmund）与 Hardy–Littlewood 极大函数；10.2 Calderón–Zygmund 奇异积分算子与 Hilbert 变换的 $L^p$ 有界性；10.3 Littlewood–Paley 二进频率分解、Hardy 空间 $H^1$/BMO 对偶与振荡积分稳相法（van der Corput / 稳相渐近）；10.4 数值镜像：Hilbert 变换主值奇异核与 Littlewood–Paley 频带拆解实验（Python）· 本章习题。
- **第四编 泛函分析、谱理论与算子代数**
  - **第 11 章 Banach 空间、局部凸空间与弱紧性**：11.1 Hahn–Banach 延拓与几何分离定理及不连续泛函反例；11.2 一致有界性原理、开映射定理与闭图像定理；11.3 弱拓扑与弱$^*$ 拓扑、Banach–Alaoglu、Krein–Milman 极点定理及局部凸/Fréchet 空间与 Schwartz 核定理（为 Ch.9/18 分布算子筑基）；11.4 数值镜像：极点重构与弱收敛不蕴含强收敛的振荡序列演示（Python）· 本章习题。
  - **第 12 章 Hilbert 空间、Fredholm 理论与无界自伴算子谱定理**：12.1 正交投影、Riesz 表示、紧算子谱分解与 Fredholm 择一性；12.2 无界闭算子、定义域陷阱、对称 vs 本质自伴与亏指数判准；12.3 无界自伴算子谱测度定理与 Stone 单参数酉群定理；12.4 数值镜像：非正规算子伪谱炸裂反例与离散 Schrödinger 算子谱演化（Python / SciPy）· 本章习题。
  - **第 13 章 算子代数导引：$C^*$-代数与 von Neumann 代数**：13.1 交换 Banach 代数与 Gelfand–Naimark 变换（调用卷一 Ch.3 对偶等价）；13.2 非交换 $C^*$-代数、正泛函与 GNS（Gelfand–Naimark–Segal）构造；13.3 算子拓扑、von Neumann 双交换子定理与因子分类掠影；13.4 数值镜像：有限维矩阵 $C^*$-代数上的 GNS 表示与态纯化计算（Python / NumPy）· 本章习题。
- **第五编 动力系统、变分法、偏微分方程与微局部分析**
  - **第 14 章 常微分方程定性理论、Sturm–Liouville 与光滑动力系统**：14.1 线性 ODE 系统、矩阵指数、Floquet 理论与 Sturm–Liouville 边值谱展开；14.2 非线性定性理论：Hartman–Grobman 线性化、稳定/不稳定/中心流形定理、Lyapunov 稳定性、Poincaré–Bendixson 定理与 Hopf 分岔；14.3 光滑动力系统与混沌：Smale 马蹄、双曲/Anosov 系统、Lyapunov 指数、拓扑熵与 KAM 环面保持理论掠影（呼应卷四 Ch.8 辛力学）；14.4 数值镜像：Van der Pol 极限环相图、Logistic/Hopf 分岔图与 Lorenz 最大 Lyapunov 指数计算（Python / SciPy）· 本章习题。
  - **第 15 章 Sobolev 空间、紧嵌入与现代变分法**：15.1 弱导数、Sobolev 空间 $W^{k,p}(\Omega)$、迹定理与标度临界指数；15.2 Gagliardo–Nirenberg–Sobolev 嵌入与 Rellich–Kondrachov 紧嵌入；15.3 弱下半连续性、变分直接法、Euler–Lagrange 方程与非凸临界点理论（Palais–Smale 条件与 Ambrosetti–Rabinowitz 山路引理）；15.4 数值镜像：二维极小能量泛函有限元验证与双井势山路鞍点搜索（Python / SciPy）· 本章习题。
  - **第 16 章 经典线性 PDE 三大范式：椭圆、双曲与抛物**：16.1 椭圆方程：Green 函数、Lax–Milgram 弱解、Schauder 估计与 De Giorgi–Nash–Moser 正则性；16.2 双曲方程：能量估计、有限传播速度与特征线法；16.3 抛物方程：热核表示、极值原理与 Hille–Yosida 算子半群理论；16.4 数值镜像：热核平滑效应、波方程依赖域与非光滑系数椭圆解对比（Python / JAX）· 本章习题。
  - **第 17 章 非线性 PDE：双曲守恒律、粘性解与色散方程**：17.1 非线性双曲守恒律：特征相交与激波形成、Rankine–Hugoniot 跳跃条件、Lax/Kruzhkov $L^1$ 熵解唯一性（直供卷六 Ch.8 FVM）；17.2 Hamilton–Jacobi 方程与 Crandall–Lions 粘性解（Viscosity Solutions，比较原理与最优控制连接，直供卷六 Ch.14）；17.3 色散 PDE（非线性 Schrödinger 方程 NLS / KdV）：守恒律、稳相衰减、Strichartz 估计与 Leray–Hopf Navier–Stokes 弱解掠影；17.4 数值镜像：无粘 Burgers 激波/稀疏波解析演化与分裂步长法（Split-Step Fourier）求解 1D 孤子 NLS（Python / JAX）· 本章习题。
  - **第 18 章 微局部分析：拟微分算子、半经典与奇性传播**：18.1 符号类 $S^m_{\rho,\delta}$、拟微分算子 $\Psi\mathrm{DO}$、Weyl 量子化与 Kohn–Nirenberg 复合演算；18.2 椭圆正则性与参量构造（Parametrix，衔卷二 Ch.9 基本解）；18.3 波前集（Wavefront Set）与 Hörmander 奇性沿双特征线传播定理；18.4 数值镜像：相空间短时 Fourier / Wigner 分布追踪波包奇性传播（Python / SciPy）· 本章习题。
- **第六编 概率论、遍历论、随机分析与控制**
  - **第 19 章 现代概率极限定理、遍历论与 Markov/Lévy 过程**：19.1 独立性、Borel–Cantelli 引理、0–1 律、特征函数、LLN/CLT 与 Cramér 大偏差原理（LDP）；19.2 保测动力系统、Poincaré 复现、von Neumann $L^2$ 与 Birkhoff 逐点遍历定理（呼应 Ch.14 拓扑动力系统）；19.3 离散与连续时间 Markov 过程、Feller 半群生成元（衔 Ch.16.3 Hille–Yosida）、Poisson 过程与 Lévy–Khintchine 跳跃过程分解；19.4 数值镜像：LDP 罕见事件重要抽样、无理旋转遍历平均与复合 Poisson/$\alpha$-稳定 Lévy 跳跃轨迹模拟（Python / NumPy）· 本章习题。
  - **第 20 章 条件期望与鞅论**：20.1 条件期望作为 $L^2$ 正交投影与滤子空间；20.2 离散与连续时间鞅、Doob 极大不等式与鞅收敛定理；20.3 可选停时定理（Optional Stopping）与 Doob–Meyer 分解；20.4 数值镜像：停时破产概率边界测试与鞅差分解验证（Python）· 本章习题。
  - **第 21 章 布朗运动、Itô 随机分析、随机控制/滤波与粗糙路径**：21.1 布朗运动构造、处处不可微性与二次变差 $[B]_t = t$；21.2 Itô 随机积分、Itô 公式、SDE 适定性、Girsanov 测度变换、Feynman–Kac 与 Kolmogorov/Fokker–Planck 前后向对偶；21.3 随机滤波（Kallianpur–Striebel / Kalman–Bucy 滤波方程）与随机最优控制（动态规划与 HJB 验证定理，衔 Ch.17 粘性解与卷六 Ch.14）；21.4 超越半鞅：Lyons 粗糙路径、迭代积分 Signature、奇异 SPDE（正则性结构）掠影与数值镜像（Python / Diffrax + `iisignature`）· 本章习题。
- **书末附录**：附录 A（分析学核心术语中英对照与“不等式—代码”速查词典）· 附录 B（原著蓝本定位与跨卷接口溯源表）· 名词索引。

---

## 第三卷：《超级代数学：对称、分类、几何对偶与算术前沿》（已完成 · 140 页 + 120 题全解 · 六编 20 章）

**SUPER ALGEBRA: SYMMETRY, CLASSIFICATION, GEOMETRIC DUALITY, AND ARITHMETIC FRONTIERS**

- **前言**：代数学原著蓝本与结构骨架；定制四色卡片（三大试水模型对照卡 / 完整分类不变量账本 / 上同调障碍诊断卡 / Lean 4 + SymPy 镜像）；环含幺与左右模约定；三大试水宇宙（$\mathbb{Z}/\mathbb{Q}(\sqrt{d})$、$k[x_1,\dots,x_n]$、$M_n(k)/\mathrm{GL}_n(k)$）；三套阅读路线。
- **第一编 线性骨架、群论与表示论**
  - **第 1 章 高等线性与多重线性代数**：1.1 不变子空间、有理标准型与 Jordan 标准型（与卷三 Ch.5 PID 模结构互证）；1.2 双线性型、二次型分类与 Witt 群结构；1.3 张量代数、对称代数、外代数与 Clifford 代数（调用卷一 Ch.2 张量泛性质）；1.4 形式化镜像：Lean 4 中的 `LinearMap`、`TensorProduct` 与 `CliffordAlgebra` 类型类 · 本章习题。
  - **第 2 章 有限群、自由群与组合/几何群论**：2.1 群作用、轨道-稳定子定理、Burnside 引理与 Sylow 三大定理及低阶单群判定；2.2 正规列、Jordan–Hölder 合成列、可解群、幂零群与群扩张（半直积）；2.3 无限群基石：自由群、群展示 $\langle S\mid R\rangle$、自由融积 $G_1 *_H G_2$ 与 HNN 扩张（直供卷四 Ch.9 Seifert–van Kampen）及几何群论导引（Cayley 图、拟等距、Gromov 双曲群与 Bass–Serre 树作用）；2.4 形式化与符号镜像：Lean 4 `Sylow` 证明骨架、SymPy 置换群合成列与自由群字约简 · 本章习题。
  - **第 3 章 有限群表示、对称群与模表示导引**：3.1 群代数 $k[G]$、Maschke 完全可约定理、Schur 引理、特征标正交关系与特征标表构造；3.2 诱导表示与 Frobenius 互反律（调用卷一 Ch.8 Kan 扩张伴随）；3.3 对称群 $S_n$ 表示（分拆、Young 表、Specht 模、钩长公式与 Schur–Weyl 对偶）及特征 $p \mid |G|$ 模表示论与块理论掠影；3.4 形式化与符号镜像：特征标表自动构造、$S_4/S_5$ Young 不可约分解（SymPy + Lean 4）· 本章习题。
- **第二编 环论、模论、箭图表示与同调代数**
  - **第 4 章 结合环结构、箭图表示与格论对偶**：4.1 素/极大理想、因子分解阶梯（ED $\subset$ PID $\subset$ UFD）、Jacobson 根与非交换 Nakayama 前奏；4.2 半单环、Artin–Wedderburn 结构定理、中心单代数/Brauer 群，以及路代数 $kQ$、箭图表示（Quiver Representations）与 Gabriel 的 ADE 有限表示型分类定理；4.3 格论、分配格 Birkhoff 表示与布尔代数 Stone 对偶（与卷二 Gelfand 对偶、卷三 $\mathrm{Spec}$ 对偶构成三大对偶）；4.4 形式化与符号镜像：Lean 4 非交换环/四元数实例与 $A_3$ 箭图不可分解表示验证 · 本章习题。
  - **第 5 章 模论与同调计算引擎**：5.1 PID 上有限生成模结构定理（不变因子与初等因子对偶）；5.2 投射模、内射模与平坦模的等价判准（Baer 判准与 Lazard 视角）；5.3 调用卷一 Ch.10 阿贝尔框架：$\mathrm{Tor}_n^R$ 与 $\mathrm{Ext}_R^n$ 的显式投射分解速算；5.4 形式化镜像：Lean 4 `Module` / `Projective` 定义与 Smith 标准型分解脚本 · 本章习题。
  - **第 6 章 群上同调、Hochschild 上同调与谱序列**：6.1 群上同调 $H^n(G, M)$、Bar 分解与 $H^1$（导子）/ $H^2$（群扩张分类）；6.2 结合代数的 Hochschild（上）同调 $HH_n(A), HH^n(A)$ 与形变障碍；6.3 谱序列计算简明工具箱（Lyndon–Hochschild–Serre 谱序列算例）；6.4 符号与形式化镜像：有限群 $H^2$ 2-上循环求解与 Lean 4 群上同调接口 · 本章习题。
- **第三编 域扩张、Galois 理论与实代数基础**
  - **第 7 章 域扩张、有限域与 Galois 基本定理**：7.1 代数扩张、超越扩张（超越次数）与分裂域；7.2 可分扩张、正规扩张与 Galois 基本定理（子域格 $\leftrightarrow$ 子群格反序同构）；7.3 有限域 $\mathbb{F}_{p^n}$ 的存在唯一性、Frobenius 自同构与分圆扩张；7.4 形式化与符号镜像：Lean 4 `IntermediateField` Galois 对应与有限域多项式分解 · 本章习题。
  - **第 8 章 根式可解、Kummer 理论、射有限群与实闭域**：8.1 尺规作图、五次方程根式不可解与可解 Galois 群；8.2 Hilbert 定理 90、Kummer 扩张（特征 0）与 Artin–Schreier 扩张（特征 $p$）；8.3 无限 Galois 扩张、Krull 拓扑与射有限群，以及 Artin–Schreier 实闭域（RCF）、Hilbert 第 17 问题（平方和 SOS）与实 Positivstellensatz（直连卷五 Ch.10 Tarski 可判定性与卷六 Ch.11 SDP）；8.4 符号与形式化镜像：低次多项式 Galois 群判别式、$p$-进射有限极限与实多项式 SOS 分解检验 · 本章习题。
- **第四编 交换代数、代数数论与现代代数几何**
  - **第 9 章 交换代数核心：局部化、准素分解与维数理论**：9.1 局部化、Nakayama 引理与 Noether 环的 Lasker–Noether 准素分解；9.2 整扩张、Going-Up/Down、Noether 正规化与 Hilbert 零点定理；9.3 Krull 维数理论、$I$-进完备化、Artin–Rees 引理与 Hilbert–Samuel 重数；9.4 形式化镜像：Lean 4 `Localization` 与 Hilbert 基定理骨架 · 本章习题。
  - **第 10 章 同调交换代数：正则序列、深度与 Cohen–Macaulay 环**：10.1 正则序列、Koszul 复形及其正合性判准（为 Ch.17 Koszul 对偶筑基）；10.2 深度（Depth）、整体/投射维数、Auslander–Buchsbaum 公式与正则局部环的 Auslander–Buchsbaum–Serre 同调刻画；10.3 Cohen–Macaulay 环、局部上同调与 Gorenstein 环/对偶化模导引（直连 Ch.13 Serre 对偶）；10.4 符号与形式化镜像：SymPy/Lean 4 构造多项式环 Koszul 复形并验证深度与正则序列 · 本章习题。
  - **第 11 章 Dedekind 整环、局部域与代数数论**：11.1 整闭整环、离散赋值环（DVR）、Dedekind 整环与理想唯一分解；11.2 理想类群有限性、Minkowski 几何与 Dirichlet 单位定理、素理想分歧分解；11.3 局部域、$p$-进数 $\mathbb{Q}_p$、Hensel 引理、Dedekind $\zeta_K(s)$（衔卷二 Ch.8 解析数论）与类域论 Artin 互反律概览；11.4 符号与形式化镜像：SymPy/Python 算二次域类数与 Hensel 牛顿提升求 $\mathbb{Q}_p$ 根 · 本章习题。
  - **第 12 章 概形理论：仿射与射影概形、除子与双有理几何**：12.1 素谱 $\mathrm{Spec}(R)$、Zariski 拓扑、局部环空间与仿射/一般概形（调用卷一 Ch.11 层语言与 Ch.16 纤维化/下降视角）；12.2 分次环与射影概形 $\mathrm{Proj}(S)$、扭转层 $\mathcal{O}(n)$、Hilbert 多项式、Bézout 定理与 Grassmannian/Plücker 嵌入；12.3 概形纤维积、准凝聚层 $\widetilde{M}$、Weil/Cartier 除子、Picard 群与吹胀（Blow-up）/曲面双有理几何初探；12.4 形式化镜像：Lean 4 `PrimeSpectrum` 仿射概形结构层与 SymPy 射影簇交点计数 · 本章习题。
  - **第 13 章 层上同调、平展上同调与代数曲线**：13.1 凝聚层 Čech 上同调、Serre 消失定理与 Serre 对偶（衔 Ch.10 Gorenstein 对偶化层）；13.2 光滑与平展态射、代数曲线 Riemann–Roch 定理与 Hurwitz 亏格公式（直供卷五 Ch.18 代数几何码）；13.3 Grothendieck 平展拓扑（调用卷一 Ch.11 Topos）、$\ell$-进平展上同调 $H^i_{\text{ét}}(X,\mathbb{Q}_\ell)$ 与有限域代数簇的 Weil 猜想（直连 Ch.18 $\ell$-进 Galois 表示）；13.4 符号镜像：代数曲线亏格、Riemann–Roch 维数与有限域点计数 Zeta 函数有理性实测（Python / SymPy）· 本章习题。
- **第五编 李理论、约化代数群与量子对称**
  - **第 14 章 李代数结构、Coxeter 群与 Dynkin 图分类**：14.1 幂零与可解李代数、Engel 定理、Lie 定理与 Levi 分解；14.2 Killing 型、Cartan 判准与复半单李代数的完全可约性（Weyl 定理）；14.3 Cartan 子代数、抽象根系、Coxeter/Weyl 群与 $A_n, B_n, C_n, D_n, E_{6,7,8}, F_4, G_2$ 分类；14.4 符号镜像：Cartan 矩阵生成正根系与 Weyl 反射轨道计算（Python / SymPy）· 本章习题。
  - **第 15 章 李群、泛包络代数与最高权表示**：15.1 李群、指数映射、Baker–Campbell–Hausdorff（BCH）公式与 Lie 对应；15.2 泛包络代数 $U(\mathfrak{g})$、Poincaré–Birkhoff–Witt（PBW）定理与 Verma 模；15.3 最高权分类定理、紧李群极大环面、Weyl 特征标公式、Peter–Weyl 定理与 Borel–Weil–Bott 几何表示论掠影；15.4 符号镜像：Freudenthal 重数公式与 $\mathfrak{sl}_3(\mathbb{C})$ 权图计算（Python / SymPy）· 本章习题。
  - **第 16 章 约化代数群、Hopf 代数、Hecke 代数与量子群**：16.1 仿射代数群作为可表群函子与坐标 Hopf 代数（调用卷一 Ch.4/12）、Borel/抛物子群与约化群 Bruhat 分解；16.2 Hopf 代数公理、对极（Antipode）与双代数对偶；16.3 辫群、Iwahori–Hecke 代数、量子包络代数 $U_q(\mathfrak{g})$、准三角 $R$-矩阵与 Yang–Baxter 方程（直连卷一 Ch.12 辫幺半范畴与卷四 Ch.13 Jones 纽结不变量）；16.4 符号镜像：$U_q(\mathfrak{sl}_2)$ $R$-矩阵验证 Yang–Baxter 恒等式与 $\mathrm{GL}_n$ Bruhat 分解实测（SymPy）· 本章习题。
- **第六编 同伦代数、算术几何与计算形式化前沿**
  - **第 17 章 同伦代数：DGA、Koszul 对偶与 André–Quillen 同调**：17.1 调用卷一 Ch.17 导出与模型框架：微分分次代数（DGA）与导出张量积（直连卷四 Ch.11 有理同伦论）；17.2 二次代数、Bar–Cobar 伴随与 Koszul 对偶（外代数 $\leftrightarrow$ 对称代数，呼应卷一 Ch.14 算畴 Operads 与卷三 Ch.10）；17.3 单纯交换环、余切复形与 André–Quillen 同调导引；17.4 形式化镜像：分次复形微分验证与 Koszul 复形正合性检查（Lean 4 / SymPy）· 本章习题。
  - **第 18 章 椭圆曲线、模形式与 Langlands 纲领鸟瞰**：18.1 椭圆曲线群律、Weierstrass 方程（衔卷二 Ch.8 $\wp$ 函数）、挠点与 Mordell–Weil 有限生成定理；18.2 上半平面模形式、尖点形式空间维数与 Hecke 算子特征形式；18.3 $L$-函数、$\ell$-进 Galois 表示（衔 Ch.13 平展上同调）、模性定理与 Langlands 互反对应鸟瞰；18.4 符号镜像：有限域与有理数域椭圆曲线点群运算与 $L$-级数系数计算（Python / SymPy）· 本章习题。
  - **第 19 章 计算代数：Gröbner 基、实半代数与数域算法**：19.1 单项式序、多元多项式除法与 Hilbert 理想成员问题；19.2 Gröbner 基、S-多项式、Buchberger 终止算法、消元定理与柱形代数分解（CAD）掠影；19.3 代数数域基础算法（整基、范数、理想分解与多项式因式分解 Berlekamp/Cantor–Zassenhaus）；19.4 代码镜像：手写精简 Buchberger 算法与多元方程组消元实测（Python / SymPy）· 本章习题。
  - **第 20 章 代数结构的形式化工程与 Lean 4 类型类架构**：20.1 依赖类型论中的代数层级设计（从 `Semigroup` 到 `CommRing`、`IsPrincipalIdealRing` 与 `Algebra`）；20.2 忘却路径冲突、菱形继承问题与 Mathlib 解决范式（`outParam` 与 `SMul`）；20.3 自动化代数策略（`ring`、`abel`、`linear_combination`）的底层原理；20.4 形式化镜像：在 Lean 4 中从零搭建并验证一条完整群环定理链 · 本章习题。
- **书末附录**：附录 A（代数学核心术语中英对照与“数学—Lean 4”速查词典）· 附录 B（原著蓝本定位与跨卷接口溯源表）· 名词索引。

---

## 第四卷：《超级几何学：流形、曲率、同伦与规范场》（已完成 · 110 页 + 120 题全解 · 五编 20 章）

**SUPER GEOMETRY: MANIFOLDS, CURVATURE, HOMOTOPY, AND GAUGE FIELDS**

- **前言**：几何学原著蓝本与结构骨架；定制四色卡片（无坐标 vs 局部坐标双栏卡 / 低维标本卡 / 局部→整体障碍诊断卡 / Python 离散几何与拓扑代码镜像）；外微分与曲率符号约定；四大试水标本（$S^1, S^2, T^2, \mathbb{RP}^n$）；三套阅读路线。
- **第一编 光滑流形、外微积分与 de Rham 理论**
  - **第 1 章 光滑流形、切丛与横截性**：1.1 微分流形、光滑图卡转移、单位分解与 Whitney 嵌入掠影；1.2 切空间、切丛、向量场与浸入/淹没定理；1.3 横截性（Transversality）、Sard 测度零定理、Brouwer 映射度与 Poincaré–Hopf 向量场指标定理；1.4 几何镜像：曲面参数图卡雅可比与数值计算球面映射度（Python / NumPy）· 本章习题。
  - **第 2 章 向量场流、Lie 导数与 Frobenius 可积性**：2.1 单参数微分同胚流、Lie 括号与李代数结构（直连卷三 Ch.14）；2.2 Lie 导数、张量场与分布（Distributions）；2.3 Frobenius 可积性定理（向量场对合版本与微分理想版本）；2.4 几何镜像：非完整约束（如平行泊车分布）与 Lie 括号生成新方向可视化（Python）· 本章习题。
  - **第 3 章 外微分形式、Stokes 定理与 de Rham 上同调**：3.1 微分 $k$-形式、拉回 $f^*$、外微分 $d^2=0$、Cartan 魔术公式 $\mathcal{L}_X = d\iota_X + \iota_X d$ 与李群 Maurer–Cartan 形式；3.2 流形定向、流形积分与广义 Stokes 定理（呼应卷一 Ch.8 余楔刻画）；3.3 de Rham 上同调、同伦不变性与 Poincaré 引理（局部闭 $\Rightarrow$ 局部恰当的整体障碍）；3.4 几何镜像：穿孔平面闭而不恰当 1-形式的环路积分数值检验（Python / SciPy）· 本章习题。
- **第二编 Riemann 几何、度量曲率、伪 Riemann 与辛拓扑**
  - **第 4 章 仿射联络、Levi-Civita 联络与 Cartan 活动标架**：4.1 黎曼度规、仿射联络、协变导数与挠率张量；4.2 黎曼几何基本定理（Levi-Civita 联络存在唯一性与 Koszul 公式）与 Cartan 活动标架结构方程（为 Ch.15 主丛曲率铺路）；4.3 测地线方程、沿曲线平行移动与完整群（Holonomy Group）；4.4 几何镜像：球面与环面测地线求解及三角形平行移动角亏仿真（Python / Geomstats）· 本章习题。
  - **第 5 章 曲率张量、变分公式、极小曲面与比较定理**：5.1 Riemann/Ricci/标量曲率张量、子流形第二基本形式（Gauss–Codazzi 方程）与面积第一/二变分及极小曲面；5.2 指数映射、Gauss 引理、测地线第一/二变分与 Jacobi 场；5.3 Hopf–Rinow 完备性定理、Bonnet–Myers 直径界与 Bishop–Gromov 体积比较定理；5.4 几何镜像：Jacobi 场共轭点追踪、极小悬链面与常曲率模型空间（$S^n, \mathbb{R}^n, \mathbb{H}^n$）体积增长对比（Python）· 本章习题。
  - **第 6 章 几何流与伪 Riemann 时空导引**：6.1 Ricci 流方程 $\partial_t g = -2\mathrm{Ric}$、短时存在性、二维均匀化与 Perelman 熵/三维手术鸟瞰（呼应 Ch.13 几何化）及平均曲率流（MCF）；6.2 伪 Riemann 流形与 Lorentz 度规（类时/类光/类空因果结构）；6.3 Einstein 场方程、Schwarzschild 真空解与测地偏离；6.4 几何镜像：二维离散曲面 Ricci 流共形均匀化与 Schwarzschild 光线偏折数值追踪（Python / SciPy）· 本章习题。
  - **第 7 章 度量几何、Gromov–Hausdorff 收敛与综合曲率**：7.1 长度空间、测地空间与 Alexandrov / $\mathrm{CAT}(k)$ 非光滑截面曲率比较几何；7.2 Gromov–Hausdorff 距离、Gromov 预紧性定理与流形塌缩直觉；7.3 Lott–Sturm–Villani 综合 Ricci 曲率界 $\mathrm{CD}(K,N)$：通过熵在 Wasserstein 测地线上的位移凸性定义非光滑曲率（直连卷六 Ch.17 最优传输）；7.4 几何镜像：离散点集/图度量空间的 Gromov–Hausdorff 近似与树空间 $\mathrm{CAT}(0)$ 三角形细瘦检验（Python / NumPy）· 本章习题。
  - **第 8 章 辛流形、Poisson 几何、接触几何与现代辛拓扑**：8.1 辛形式、Darboux 局部标准型、Hamilton 向量场、Poisson 流形（辛叶分解与李群胚直觉）与 Liouville–Arnold 完全可积系统；8.2 群作用的动量映射、Marsden–Weinstein 辛约化与接触几何（Contact Form）；8.3 现代辛拓扑前沿：拉格朗日子流形、Gromov 非挤压定理（辛容量）、伪全纯曲线与 Arnold 猜想 / Floer 同调导引（呼应 Ch.17 Morse 理论）；8.4 几何镜像：刚体自由旋转的相空间约化、辛相流守恒与非挤压相体积投影可视化（Python）· 本章习题。
- **第三编 代数拓扑、同伦论与低维拓扑**
  - **第 9 章 基本群、覆叠空间与 Seifert–van Kampen 定理**：9.1 道路同伦、基本群 $\pi_1(X,x_0)$ 与函子性（呼应卷一 Ch.3 Brouwer 定理）；9.2 覆叠空间分类、万有覆叠与拓扑 Galois 对应（呼应卷一 Ch.7 余单子）；9.3 Seifert–van Kampen 定理（调用卷三 Ch.2 自由群与群自由融积）与曲面基本群计算；9.4 拓扑镜像：有限图覆叠空间与多边形粘合曲面基本群关系约化（Python）· 本章习题。
  - **第 10 章 同调、上同调环与 Poincaré 对偶**：10.1 CW 复形、奇异与胞腔同调、切除公理、Mayer–Vietoris 长正合列（调用卷一 Ch.10）与 Lefschetz 不动点定理；10.2 上同调群、杯积（Cup Product）环结构、万有系数定理与 Künneth 公式；10.3 定向流形基本类、Poincaré 对偶与向量丛 Thom 同构；10.4 拓扑镜像：单纯复形边界矩阵求 Betti 数与上同调杯积矩阵计算（延续卷一 Ch.10 代码，Python）· 本章习题。
  - **第 11 章 高阶同伦群、纤维化、谱序列与有理同伦论**：11.1 高阶同伦群 $\pi_n$、Serre 纤维化长正合列、Hurewicz 与 Whitehead 定理（调用卷一 Ch.17 模型范畴）；11.2 Eilenberg–MacLane 空间 $K(G,n)$ 与 Serre 谱序列计算范例；11.3 有理同伦论导引：从微分形式到 Sullivan 极小模型（连接 Ch.3 de Rham 上同调与卷三 Ch.17 DGA）；11.4 拓扑镜像：Hopf 纤维化 $S^1 \to S^3 \to S^2$ 的立体投影渲染与球面同伦群查表（Python）· 本章习题。
  - **第 12 章 广义上同调、Steenrod 运算、$K$-理论与配边理论**：12.1 上同调运算：Steenrod 平方 $Sq^i$、Steenrod 代数与 Adams 谱序列掠影；12.2 稳定同伦论与谱（Spectra，呼应卷一 Ch.18 稳定 $\infty$-范畴）及拓扑 $K$-理论与 Bott 周期性；12.3 Thom 配边理论（Pontryagin–Thom 构造）与高维流形手术：h-配边定理与 Milnor 怪球 $S^7$ 掠影；12.4 拓扑镜像：射影空间上同调环 Steenrod 运算验证与向量丛 $K$-群稳定等价算例（Python）· 本章习题。
  - **第 13 章 低维拓扑：双曲几何、纽结不变量与三/四维流形**：13.1 闭曲面分类、双曲几何模型（$\mathbb{H}^2, \mathbb{H}^3$）、Fuchsian 群与 Teichmüller 空间直觉；13.2 纽结与链环理论：Reidemeister 移动、纽结群、Alexander 多项式与 Kauffman 括号 / Jones 多项式（直连卷一 Ch.12 辫幺半范畴与卷三 Ch.16 量子群 $R$-矩阵）；13.3 三维流形拓扑（Heegaard 分裂、Dehn 手术与 Thurston 八大几何化）与四维流形奇异世界（交截形式、Donaldson 瞬子定理与 Seiberg–Witten 不变量鸟瞰，呼应 Ch.15–16）；13.4 拓扑镜像：用 Kauffman 状态和自动计算三叶结与 8 字结 Jones 多项式及双曲圆盘测地线绘图（Python）· 本章习题。
- **第四编 纤维丛、规范场与示性类**
  - **第 14 章 向量丛、主 $G$-丛与分类空间**：14.1 纤维丛、向量丛、过渡函数（1-上循环）与拉回丛（调用卷一 Ch.16 Grothendieck 纤维化与拉回构造）；14.2 主 $G$-丛、伴随丛构造与底流形丛结构群约化；14.3 万有丛 $EG \to BG$ 与同伦分类定理 $[M, BG] \cong \mathrm{Prin}_G(M)$；14.4 几何镜像：Möbius 带与实射影丛的过渡函数和截面不可全局非零验证（Python）· 本章习题。
  - **第 15 章 主丛联络、曲率与 Yang–Mills 规范理论**：15.1 Ehresmann 联络、水平分布与 $\mathfrak{g}$-值联络 1-形式；15.2 曲率 2-形式 $F = dA + \frac{1}{2}[A, A]$、结构方程（衔 Ch.4.2 活动标架）与 Bianchi 恒等式；15.3 规范变换群、Yang–Mills 作用量与瞬子（自对偶 $F = \pm *F$，呼应 Ch.13.3 Donaldson 模空间）；15.4 几何镜像：二维格点规范场（Lattice Gauge）Wilson 圈与非阿贝尔完整计算（Python / NumPy）· 本章习题。
  - **第 16 章 示性类、Spin 旋量丛与 Dirac 算子**：16.1 Chern–Weil 同态：从曲率不变多项式导出示性类；16.2 四大示性类谱系（Euler、Chern、Pontryagin、Stiefel–Whitney 类与分裂原理）；16.3 调用卷三 Ch.1 Clifford 代数：$\mathrm{Spin}(n)$ 双覆叠、Spin/$\mathrm{Spin}^c$ 结构、旋量丛与 Dirac 算子；16.4 几何镜像：Chern 数在二维布里渊区（网格 Berry 曲率积分）的数值计算（Python）· 本章习题。
- **第五编 整体几何综合与计算几何拓扑**
  - **第 17 章 Hodge 理论与 Morse 理论**：17.1 Hodge 星算子 $*$、余微分 $d^*$、Hodge–Laplacian $\Delta$ 与紧流形 Hodge 分解定理（调用卷二 Ch.16 椭圆正则性）；17.2 Morse 函数、非退化临界点指标与 Morse 引理；17.3 句柄附着（Handle Attachment）、CW 胞腔重构与 Morse 不等式（呼应 Ch.8 Floer 与 Ch.12 h-配边）；17.4 几何镜像：倾斜环面高度函数的临界点指标追踪与 Betti 数验证（Python）· 本章习题。
  - **第 18 章 复流形、Kähler 几何与 Calabi–Yau 流形**：18.1 复结构、全纯切丛、$\bar{\partial}$ 算子（衔卷二 Ch.8 多复变）与 Dolbeault 上同调 $H^{p,q}_{\bar{\partial}}(M)$；18.2 Hermite 度规、Kähler 条件（$d\omega = 0$）、Kähler 恒等式与紧 Kähler 流形 Hodge 分解、Hodge 菱形及 Lefschetz 硬定理；18.3 Kodaira 消没与射影嵌入定理及 Ricci 平坦 Kähler 度规：Calabi 猜想与 Yau 存在性定理鸟瞰；18.4 几何镜像：$\mathbb{CP}^1$ 上 Fubini–Study 度规与 Kähler 形式数值验证（Python）· 本章习题。
  - **第 19 章 整体几何的终极合流：Atiyah–Singer 指标定理**：19.1 椭圆微分算子的 Fredholm 解析指标 $\mathrm{ind}(D) = \dim\ker D - \dim\mathrm{coker} D$（调用卷二 Ch.12）；19.2 四大经典特例统一：Chern–Gauss–Bonnet、Hirzebruch 符号差、Hirzebruch–Riemann–Roch 与 Dirac 算子 $\hat{A}$-亏格；19.3 热核渐近展开（McKean–Singer 超迹公式，呼应卷一 Ch.13 超范畴与卷二 Ch.16.3 热核）与 Atiyah–Singer 指标定理鸟瞰；19.4 几何镜像：二维曲面 Gauss–Bonnet 积分与离散示性数误差收敛实测（Python）· 本章习题。
  - **第 20 章 离散微分几何（DEC）、计算几何与拓扑数据分析（TDA）**：20.1 计算几何地基：凸包、Voronoi 图、Delaunay 三角剖分对偶与 Alpha 复形；20.2 单纯网格上的离散外微积分（DEC）：原始/对偶网格、离散外微分、Hodge 星、余切 Laplacian、离散 Gauss 角亏与测地线热方法；20.3 Vietoris–Rips / Alpha 滤过复形、持续同调（Persistent Homology）与条形码/瓶颈距离稳定性定理；20.4 几何拓扑镜像：Delaunay 网格余切 Laplacian 特征模态与点云持续同调求解（Python：`PyDEC` / `Ripser` / `Gudhi`）· 本章习题。
- **书末附录**：附录 A（几何拓扑核心术语中英对照与“无坐标—坐标—DEC”速查词典）· 附录 B（原著蓝本定位与跨卷接口溯源表）· 名词索引。

---

## 第五卷：《超级计算理论：组合、逻辑、复杂度与现代密码》（已完成 · 112 页 + 120 题全解 · 六编 20 章）

**SUPER THEORY OF COMPUTATION: COMBINATORICS, LOGIC, COMPLEXITY, AND CRYPTOGRAPHY**

- **前言**：离散与计算理论原著蓝本；定制四色卡片（归约与构造链路卡 / 复杂度与信息下界账本 / 极端图与反例博物馆 / Rust + Python 镜像）；渐近记号与模型约定；三套阅读路线。
- **第一编 计数组合与解析组合学**
  - **第 1 章 生成函数、反演与对称计数**：1.1 形式幂级数环、普通生成函数（OGF）与指数生成函数（EGF）（呼应卷一 Ch.2 类型半环）；1.2 容斥原理、偏序集上的 Möbius 反演与 Dilworth/Sperner 极值定理；1.3 群作用与 Pólya 计数定理（调用卷三 Ch.2 轨道-稳定子）；1.4 算法镜像：Rust 形式幂级数算术与 Pólya 颈链计数生成器 · 本章习题。
  - **第 2 章 解析组合学：奇点分析与渐近估计**：2.1 组合类的符号方法（序列、集合、循环与树）；2.2 调用卷二 Ch.7 复分析：主奇点定位、指数增长阶与亚指数多项式因子；2.3 鞍点法、留数定理与 Catalan 数 / 整数分拆渐近公式推导；2.4 代码镜像：Python 复平面奇点定位与精确计数 vs 解析渐近误差对比 · 本章习题。
- **第二编 极值图论、加性组合、布尔分析与谱图论**
  - **第 3 章 极值图论、图结构与线性代数/熵方法**：3.1 Ramsey 定理上下界、Turán 极值图定理与 Erdős–Stone 定理；3.2 Szemerédi 正则性引理、三角形移除引理与图结构基石（图着色 Brooks/Vizing、平面图 Kuratowski 与树宽/图子式直觉）；3.3 线性代数方法（多项式法 / 奇偶城问题）与 Shearer 信息熵计数法；3.4 算法镜像：小规模 Ramsey 图局部搜索与多项式法矩阵秩验证（Rust / Python）· 本章习题。
  - **第 4 章 概率方法与随机图相变**：4.1 期望存在性、删除法与一阶/二阶矩方法；4.2 Lovász 局部引理（LLL）与 Moser–Tardos 算法化构造；4.3 Erdős–Rényi 随机图 $G(n,p)$ 的连通性、巨分支与临界相变阈值；4.4 代码镜像：Moser–Tardos 随机 $k$-SAT 重采样与 $G(n,p)$ 巨分支相变仿真（Rust）· 本章习题。
  - **第 5 章 加性组合、布尔函数 Fourier 分析与性质检测**：5.1 加性组合核心：$\mathbb{Z}/N\mathbb{Z}$ 离散 Fourier 分析、Roth 三项等差数列定理、Freiman 结构定理与有限域多项式法（Cap Set）；5.2 布尔超立方体 $\{-1,1\}^n$ 上的 Walsh–Hadamard Fourier 展开、噪声稳定性、Bonami–Beckner 超压缩性与 KKL 影响定理（为 Ch.15 PCP 与不可近似性提供核心引擎）；5.3 亚线性性质检测（Property Testing）：BLR 线性测试、图性质测试（呼应 Ch.3.2 正则性引理）与 Arrow 不可能定理的 Fourier 证法；5.4 代码镜像：Rust/Python 快速 Walsh–Hadamard 变换（FWHT）、布尔变量影响力计算与 BLR 线性测试仿真 · 本章习题。
  - **第 6 章 谱图论与扩图构造**：6.1 邻接矩阵、图 Laplacian、Courant–Fischer 变分刻画与代数连通度；6.2 Cheeger 离散等周不等式与随机游走谱间隙；6.3 扩图（Expander Graphs）、Alon–Boppana 谱界、Ramanujan 图与 Zig-Zag 组合构造；6.4 代码镜像：正则图第二大特征值谱间隙计算与随机游走混合实验（Python）· 本章习题。
- **第三编 组合优化、近似算法与算法博弈论**
  - **第 7 章 图论算法、网络流与匹配对偶**：7.1 最短路势能重权与负环判别（Dijkstra / Bellman–Ford）；7.2 最大流最小割定理、增广路与线性规划对偶视角；7.3 二分图匹配（König / Hall 定理）与一般图 Tutte–Berge 公式 / Edmonds 带花树；7.4 算法镜像：Rust 实现 Dinic 最大流与二分图最小点覆盖对偶证书检验 · 本章习题。
  - **第 8 章 拟阵、次模优化、近似算法与在线竞争**：8.1 拟阵公理（独立集 / 基 / 秩）、贪心算法充要条件与 Edmonds 拟阵交定理；8.2 次模函数（Submodular Function）性质、Lovász 延拓与次模极小化；8.3 LP/SDP 舍入与原始-对偶近似算法（呼应卷六 Ch.11 Max-Cut SDP）、唯一博弈猜想（UGC）与在线竞争分析（滑雪租借 / 分页 / $k$-服务器）；8.4 算法镜像：拟阵交、次模覆盖贪心近似率与在线 LRU 竞争比实测（Rust / Python）· 本章习题。
  - **第 9 章 算法博弈论、机制设计与分布式共识导引**：9.1 策略博弈、Nash 均衡存在性与 $\mathrm{PPAD}$-完全性、无政府代价（PoA / Braess 悖论）与无悔学习收敛至粗相关均衡；9.2 算法机制设计：激励相容（IC）、VCG 通用机制、Myerson 最优拍卖与双边稳定匹配；9.3 分布式计算与共识理论：同步/异步消息模型、FLP 异步共识不可能性定理与拜占庭容错（BFT）门槛界；9.4 算法镜像：Python/Rust 实现 VCG 拍卖、路由自私均衡 PoA 仿真与乘法权重无悔博弈收敛 · 本章习题。
- **第四编 数理逻辑、证明论与可计算性**
  - **第 10 章 一阶逻辑、证明论、SMT 与 Gödel 不完备定理**：10.1 一阶逻辑语法/语义、Gödel 完备性定理、紧致性与 Löwenheim–Skolem 定理；10.2 证明论与可判定理论：Gentzen 矢列演算与切消定理、量词消去（Presburger 算术 / 实闭域 Tarski 定理，衔卷三 Ch.8）及 SMT 求解架构 `DPLL(T)`；10.3 Peano 算术（PA）、Gödel 编码、对角引理与 Gödel 第一/二不完备定理（呼应卷一 Ch.9 Lawvere 不动点）；10.4 代码镜像：Python / Z3 一阶与线性/实算术 SMT 求解及非标准算术模型演示 · 本章习题。
  - **第 11 章 形式语言、时序逻辑、可计算性与 Kolmogorov 复杂度**：11.1 有限自动机、上下文无关文法、Chomsky 谱系及模态/时序逻辑（LTL/CTL）与 Büchi 自动机模型检验；11.2 图灵机、通用图灵机及其与 $\lambda$-演算的等价性（调用卷一 Ch.9）；11.3 归约、对角线法、停机不可判定性、Rice 定理与 Kolmogorov 不可压缩复杂度；11.4 代码镜像：Rust 极简图灵机模拟器、迷你 LTL 有限状态验证与不可压缩性实验 · 本章习题。
- **第五编 计算复杂度谱系与量子信息**
  - **第 12 章 经典时间空间复杂度与描述复杂度**：12.1 时间/空间层级定理、$\mathrm{P}$、$\mathrm{NP}$ 与多项式时间归约；12.2 Cook–Levin 定理（$\mathrm{SAT}$ 的 $\mathrm{NP}$-完全性）、经典归约网络与描述复杂度（Fagin 定理 $\mathrm{NP}=\exists\mathrm{SO}$）；12.3 空间复杂度：$\mathrm{L}, \mathrm{NL}, \mathrm{PSPACE}$、Savitch 定理、Immerman–Szelepcsényi 定理与多项式层级 $\mathrm{PH}$；12.4 代码镜像：Rust 精简 DPLL/CDCL SAT 求解器核心循环 · 本章习题。
  - **第 13 章 电路、通信、证明复杂度与细粒度/参数化硬度**：13.1 布尔电路、$\mathrm{P/poly}$、Karp–Lipton、$\mathrm{AC}^0$ 下界（Håstad 切换引理）与命题证明复杂度（归结 Resolution 与 Haken 鸽笼原理下界）；13.2 双人通信复杂度、秩下界与愚弄集方法；13.3 细粒度复杂度（ETH / SETH 与条件二次下界）与参数化复杂度（$\mathrm{FPT}$、$\mathrm{W}$-层级、核化与树宽动态规划）；13.4 代码镜像：随机限制下 CNF 坍缩实验、通信矩阵秩下界与小树宽图独立集 FPT 求解（Python）· 本章习题。
  - **第 14 章 计数复杂度（$\#\mathrm{P}$）与代数复杂度（$\mathrm{VP}/\mathrm{VNP}$）**：14.1 计数复杂度类 $\#\mathrm{P}$、Valiant 积和式（Permanent）完全性定理与 Toda 定理（$\mathrm{PH}\subseteq\mathrm{P}^{\#\mathrm{P}}$）；14.2 近似计数（FPRAS）、自归约与随机采样等价性（Jerrum–Sinclair，直连卷六 Ch.16 MCMC）；14.3 代数/算术电路复杂度：多项式恒等检验（PIT / Schwartz–Zippel 引理，直供 Ch.15 Sum-Check 与 Ch.19 ZK-SNARK）、行列式 vs 积和式与 Valiant $\mathrm{VP}$ vs $\mathrm{VNP}$ 猜想；14.4 代码镜像：Rust/Python 基于 Schwartz–Zippel 的二分图完美匹配随机检测与 Ryser 积和式计算 · 本章习题。
  - **第 15 章 随机复杂度、交互证明与 PCP 定理**：15.1 随机复杂度类 $\mathrm{BPP}, \mathrm{RP}, \mathrm{ZPP}, \mathrm{RL}$ 与困难度—随机性权衡（去随机化 / Nisan–Wigderson 生成器）；15.2 交互式证明系统、和检验协议（Sum-Check，调用 Ch.14 Schwartz–Zippel）与 Shamir 定理 $\mathrm{IP}=\mathrm{PSPACE}$；15.3 PCP 定理陈述、局部可检验证明（调用 Ch.5 布尔 Fourier 与线性测试）与不可近似性硬度；15.4 代码镜像：有限域多项式 Sum-Check 交互验证协议实现（Python）· 本章习题。
  - **第 16 章 量子计算、量子信息论与量子纠错**：16.1 量子信息基础：量子比特、密度矩阵、量子信道（Kraus 表示）、纠缠与 Bell/CHSH 非局域博弈、von Neumann 熵与 Holevo 界（呼应卷一 Ch.12 匕首紧闭范畴与 ZX-演算）；16.2 量子算法与复杂度：QFT、Shor 周期寻找/分解、Grover 搜索、查询下界与 $\mathrm{BQP}/\mathrm{QMA}$ 边界；16.3 量子纠错码：Stabilizer 稳定子形式化、Shor/Steane 码与二维表面码（Surface Code）拓扑直觉；16.4 代码镜像：Python/NumPy 态矢量模拟器跑通 QFT、Grover 与 3/7-量子比特纠错仿真 · 本章习题。
- **第六编 代数算法、编码理论与现代密码学**
  - **第 17 章 代数与数论算法引擎**：17.1 快速傅里叶变换（FFT）与有限域原根数论变换（NTT）多项式卷积（调用卷三 Ch.7，与卷六 Ch.6 连续 NUFFT 互补）；17.2 模幂、二次剩余与素性测试（Miller–Rabin 随机测试与 AKS 确定性多项式思路）；17.3 整数分解（Pollard-$\rho$ / 二次筛）与离散对数算法；17.4 算法镜像：Rust 零开销原根 NTT 多项式乘法与 Miller–Rabin 素性测试 · 本章习题。
  - **第 18 章 信息论、信源/信道编码与现代纠错码**：18.1 Shannon 信源熵压缩与离散无记忆信道编码容量极限；18.2 线性码、Hamming/Singleton 界、Reed–Solomon 代数码（调用卷三有限域）、Guruswami–Sudan 列表译码与代数几何（AG）码（呼应卷三 Ch.13 代数曲线）；18.3 LDPC 稀疏图码（Tanner 图信念传播）、Polar 极化码与局部可译码（LDC）；18.4 代码镜像：有限域 Reed–Solomon 编码与 Berlekamp–Welch 纠错解码（Python / Rust）· 本章习题。
  - **第 19 章 现代密码学基石、安全多方计算与零知识证明**：19.1 密码学原语谱系：单向函数（OWF）、PRG/PRF、Goldreich–Levin 硬核谓词、抗碰撞哈希、语义安全（IND-CPA/CCA）与数字签名/双线性配对；19.2 交互式零知识证明、Fiat–Shamir 变换、算术电路 R1CS/QAP、多项式承诺（KZG）与简洁零知识证明（ZK-SNARK 与基于 FRI 的 STARK 骨架）；19.3 安全多方计算（MPC）：Shamir 门限秘密共享、不经意传输（OT）与 Yao 混淆电路；19.4 代码镜像：Python/Rust 实现 Schnorr 零知识认证、Shamir 秘密共享与迷你 QAP 约束验证 · 本章习题。
  - **第 20 章 格几何算法、后量子密码与全同态加密**：20.1 欧氏格、最短向量问题（SVP）、Minkowski 凸体定理与 Gram–Schmidt 正交化；20.2 LLL（Lenstra–Lenstra–Lovász）格基约简多项式算法与近似因子；20.3 容错学习问题（LWE / Ring-LWE）、Regev 最坏到平均归约与基于 LWE 的全同态加密（FHE：分层同态与自举 Bootstrapping 原理）；20.4 代码镜像：Python/Rust 实现 LLL 格基约简与玩具级 LWE 加法/乘法同态演示 · 本章习题。
- **书末附录**：附录 A（离散与计算理论术语中英对照与“复杂度类—定理”全景图）· 附录 B（原著蓝本定位与跨卷接口溯源表）· 名词索引。

---

## 第六卷：《超级计算数学：逼近、数值、优化与高维随机》（已完成 · 113 页 + 120 题全解 · 五编 20 章）

**SUPER COMPUTATIONAL MATHEMATICS: APPROXIMATION, NUMERICS, OPTIMIZATION, AND HIGH-DIMENSIONAL PROBABILITY**

- **前言**：计算数学原著蓝本与结构骨架；定制四色卡片（稳定性与条件数账本 / 归约与松弛路径卡 / 数值翻车博物馆 / Python + JAX 代码镜像）；矩阵范数与误差渐近约定；三套阅读路线。
- **第一编 误差分析、自动微分与现代数值线性代数**
  - **第 1 章 浮点算术、后向稳定性与自动微分**：1.1 IEEE 754 浮点模型、机器精度与问题条件数 vs 算法后向稳定性；1.2 计算图上的前向模式（对偶数）与反向模式自动微分（Reverse-Mode AD）；1.3 隐函数微分定理在不动点/优化层求导中的应用（调用卷二 Ch.3）；1.4 数值镜像：经典 Gram–Schmidt 失正交翻车与手写迷你反向 AD 引擎（Python / JAX）· 本章习题。
  - **第 2 章 稠密矩阵分解与非线性方程组求解**：2.1 选主元 LU / Cholesky 分解、Householder/Givens QR 分解与最小二乘（为何禁用正规方程 $A^TA$）；2.2 奇异值分解（SVD）、Eckart–Young 最佳低秩逼近与 Schur/隐式移位 QR 特征值算法及非对称病态性；2.3 非线性代数系统与非线性最小二乘：Newton–Raphson 全局化、同伦延拓法、Gauss–Newton 与 Levenberg–Marquardt；2.4 数值镜像：条件数平方灾难对比、Householder QR 与 Levenberg–Marquardt 拟合实测（Python / NumPy-SciPy）· 本章习题。
  - **第 3 章 稀疏系统、Krylov、多重网格与积分方程**：3.1 稀疏直接法（填充消元与嵌套剖分）与 Krylov 子空间（CG 切比雪夫界、GMRES、Arnoldi/Lanczos 大规模特征值）；3.2 预处理、区域分解法（Schwarz / FETI）与代数/几何多重网格（Multigrid）；3.3 积分方程、边界元法（BEM）、快速多极子方法（FMM）直觉与 Jacobian-Free Newton–Krylov（JFNK）；3.4 数值镜像：二维泊松方程 CG vs V-Cycle 多重网格收敛步数随网格加密对比（Python / SciPy）· 本章习题。
  - **第 4 章 随机数值线性代数（RandNLA）与张量分解**：4.1 随机投影、草图最小二乘与随机化 SVD（Halko–Martinsson–Tropp 误差界）；4.2 Nyström 低秩核矩阵逼近与杠杆分数采样；4.3 高阶张量分解：CP 分解、Tucker 分解与张量列车（Tensor Train / MPS）；4.4 数值镜像：大矩阵随机 SVD 加速实测与 Tensor Train 压缩高维函数（Python / JAX）· 本章习题。
- **第二编 函数逼近论与快速变换**
  - **第 5 章 多项式、有理逼近、样条与数值求积**：5.1 Weierstrass 定理、Chebyshev 多项式极小极大性质、Runge 振荡反例与有理逼近（Padé / AAA 算法对奇点的指数收敛）；5.2 一般正交多项式三项递推与 Gauss–Legendre / Clenshaw–Curtis 谱精度求积；5.3 分段三次样条（B-Splines）及其最小曲率变分性质；5.4 数值镜像：等距 Runge 炸裂 vs Chebyshev 与 AAA 有理逼近对比（Python / NumPy）· 本章习题。
  - **第 6 章 小波多分辨、再生核与压缩感知**：6.1 小波变换、多分辨分析（MRA）与 Daubechies 紧支撑小波；6.2 再生核希尔伯特空间（RKHS）、表示定理与高维非线性逼近（Barron 空间掠影）；6.3 FFT / 非均匀 FFT（NUFFT，与卷五 Ch.17 离散 NTT 互补）与压缩感知：限制等距性（RIP）保证 $\ell_1$ 精确恢复稀疏信号；6.4 数值镜像：$\ell_1$ 基追踪从欠采样随机测量中恢复稀疏信号（Python / JAX + CVXPY）· 本章习题。
- **第三编 数值微分方程、高维积分与不确定性量化**
  - **第 7 章 刚性 ODE、DAE、数值 SDE 与辛几何积分器**：7.1 单步 Runge–Kutta、线性多步法与 Dahlquist 障碍、刚性（A/L-稳定性）与微分代数方程（DAE）；7.2 保结构积分：调用卷四 Ch.8 辛流形，推导 Störmer–Verlet / 辛 Runge–Kutta 与修正哈密顿量长期能量守恒；7.3 随机微分方程数值求解（调用卷二 Ch.21）：Euler–Maruyama、Milstein 格式、强/弱收敛阶与随机稳定性；7.4 数值镜像：显式欧拉刚性发散、天体二体问题 RK4 vs 辛 Verlet 千年漂移及 SDE 强弱收敛阶实测（Python / SciPy + Diffrax）· 本章习题。
  - **第 8 章 有限差分（FDM）、有限体积（FVM）与双曲守恒律**：8.1 有限差分（FDM）、相容性、von Neumann 稳定性分析与 Lax 等价定理；8.2 双曲守恒律 CFL 条件（调用卷二 Ch.17 熵解理论）、有限体积法（FVM）、Godunov 格式与数值通量；8.3 激波捕捉、熵条件、总变差不增（TVD）限制器与高阶重构；8.4 数值镜像：Burgers 激波 FVM 捕捉与迎风/Lax–Wendroff 数值耗散色散对比（Python / NumPy）· 本章习题。
  - **第 9 章 有限元（FEM/DG）、自适应网格、谱方法与伴随优化**：9.1 有限元法（FEM，调用卷二 Ch.15 Sobolev 弱形式与 Céa 引理）、后验误差估计与自适应网格加密（AMR）、间断 Galerkin（DG）与傅里叶/切比雪夫谱方法；9.2 PDE 约束下的最优控制、反问题建模与 Tikhonov/贝叶斯正则化；9.3 伴随状态法（Adjoint State Method）：与参数维度无关的 $O(1)$ 梯度计算及“离散后伴随（AD）vs 伴随后离散”一致性辨析；9.4 数值镜像：二维椭圆 FEM 刚度矩阵求解（Python / FEniCS）与热方程初值反演伴随状态 + JAX 自动微分梯度校准 · 本章习题。
  - **第 10 章 高维数值积分、方差缩减、QMC 与不确定性量化（UQ）**：10.1 维数灾难、蒙特卡洛积分与方差缩减引擎（重要性采样、控制变量、对偶变量与多层蒙特卡洛 MLMC）；10.2 准蒙特卡洛（QMC）：低差异序列（Sobol / Halton）与 Koksma–Hlawka 误差界；10.3 不确定性量化（UQ）与数据同化：高斯过程代理（GP）、多项式混沌展开（PCE，衔 Ch.5 正交多项式）、序贯蒙特卡洛（粒子滤波）与集合卡尔曼滤波（EnKF）；10.4 数值镜像：高维期权/物理积分 MC vs Sobol QMC vs MLMC 收敛率实测及非线性系统 EnKF 同化（Python / SciPy + JAX）· 本章习题。
- **第四编 凸分析、现代优化与序列决策控制**
  - **第 11 章 凸分析、Fenchel 对偶、单纯形与锥/整数规划**：11.1 凸集分离、次梯度、Fenchel 共轭 $f^*$、Moreau 包络与近端算子 $\mathrm{prox}$；11.2 线性规划单纯形法（多面体顶点几何）、半定规划（SDP）、Slater 资格条件、KKT 强对偶与多项式 SOS/Lasserre 层次（呼应卷三 Ch.8 实代数）；11.3 内点法（自协调障碍函数多项式收敛）与混合整数线性规划（MILP：全幺模性 TUM、分支定界与 Gomory 割平面）；11.4 数值镜像：Max-Cut 的 Goemans–Williamson SDP 松弛与原始-对偶内点路径追踪（Python / CVXPY + SciPy）· 本章习题。
  - **第 12 章 现代一阶、二阶、分裂与在线优化引擎**：12.1 光滑/强凸梯度下降收敛率、Nesterov 动量加速与拟牛顿法（BFGS / L-BFGS）；12.2 Bregman 散度、镜像下降（Mirror Descent）与在线凸优化 $O(\sqrt{T})$ 遗憾界；12.3 近端梯度（ISTA/FISTA）与交替方向乘子法（ADMM）的算子分裂视角；12.4 数值镜像：Lasso 病态问题上 GD、FISTA、L-BFGS 与 ADMM 收敛曲线同台竞技（Python / JAX + Optax）· 本章习题。
  - **第 13 章 非凸优化、鞍点博弈、黎曼流形与零阶优化**：13.1 非凸随机梯度下降（SGD）、方差缩减（SVRG）与扰动梯度逃离严格鞍点；13.2 极小极大（Minimax）鞍点优化、外梯度法（Extragradient）与极限环振荡陷阱；13.3 黎曼流形优化（调用卷四 Ch.4）：Stiefel/Grassmann 流形回缩与测地梯度，以及零阶/无导数与贝叶斯优化导引；13.4 数值镜像：双线性博弈 GD 发散 vs 外梯度收敛及 Stiefel 流形主成分优化（Python / JAX + PyManopt）· 本章习题。
  - **第 14 章 最优控制、多臂老虎机与强化学习数学**：14.1 确定性与随机最优控制：Pontryagin 极大值原理、Hamilton–Jacobi–Bellman（HJB）方程（调用卷二 Ch.17 粘性解与 Ch.21 随机控制）与线性二次调节器（LQR / Riccati 方程）；14.2 探索—利用与多臂老虎机（承接 Ch.12 OCO）：UCB、Thompson 采样与对抗 EXP3 遗憾界；14.3 马尔可夫决策过程（MDP）、Bellman 算子压缩性、值迭代/策略梯度与函数逼近收敛分析；14.4 数值镜像：倒立摆 LQR Riccati 求解、UCB vs EXP3 遗憾曲线与表格/线性 MDP 策略梯度实验（Python / JAX）· 本章习题。
- **第五编 高维随机、计算推断、最优传输与现代学习理论**
  - **第 15 章 集中不等式、高维几何与随机矩阵**：15.1 亚高斯/次指数尾界（Hoeffding / Bernstein）、Talagrand 凸距离不等式与高斯等周不等式；15.2 矩阵 Bernstein 不等式、Johnson–Lindenstrauss 随机降维引理与流式草图（Count-Sketch）；15.3 随机矩阵谱极限：Wigner 半圆律与样本协方差 Marchenko–Pastur 律；15.4 数值镜像：高维样本协方差特征值直方图与 Marchenko–Pastur 理论密度拟合（Python / NumPy-SciPy）· 本章习题。
  - **第 16 章 马尔可夫链采样、扩散动力学与变分推断**：16.1 MCMC 细致平衡、Metropolis–Hastings、混合时间与 Cheeger 谱间隙（呼应卷五 Ch.6 与 Ch.14 近似计数）；16.2 过阻尼/欠阻尼 Langevin 动力学、Hamiltonian Monte Carlo（HMC）与对数凹采样收敛界；16.3 变分推断（ELBO / 平均场 VI / EM 算法）与采样即优化：调用卷二 Ch.21 Fokker–Planck 方程，将 Langevin 演化刻画为 Wasserstein 空间上的 KL 散度梯度流（JKO 格式）；16.4 数值镜像：多峰分布上 MH、ULA、HMC 与平均场变分推断 ESS/误差对比（Python / JAX）· 本章习题。
  - **第 17 章 计算最优传输、Wasserstein 几何与扩散生成模型**：17.1 Monge 与 Kantorovich 线性规划松弛、Brenier 极分解定理与 Kantorovich–Rubinstein 对偶；17.2 Wasserstein 距离 $W_p$、Benamou–Brenier 动态流体公式与位移插值（呼应卷四 Ch.7 综合曲率 $\mathrm{CD}(K,N)$）；17.3 熵正则 OT（Sinkhorn–Knopp 缩放）与现代生成动力学：时间反演 SDE（衔卷二 Ch.21）、分数扩散模型（Score-based Diffusion）、流匹配（Flow Matching）与 Schrödinger 桥；17.4 数值镜像：OTT-JAX 实现 Sinkhorn Wasserstein 重心插值与二维分布条件流匹配采样（Python / JAX）· 本章习题。
  - **第 18 章 现代数理统计推断、高维估计与信息几何**：18.1 指数族、充分统计量、极大似然（MLE）渐近理论与 M-估计；18.2 Fisher 信息矩阵、Cramér–Rao 信息下界与信息几何（Fisher–Rao 黎曼度规、$\alpha$-联络与自然梯度，呼应卷四 Ch.4 与卷六 Ch.12 镜像下降）；18.3 高维统计估计：Lasso 限制特征值误差界（呼应 Ch.6 RIP）、低秩矩阵补全与 Stein 收缩估计；18.4 数值镜像：自然梯度 vs 欧氏梯度高斯族拟合与高维 Lasso 稀疏恢复相变曲线（Python / JAX）· 本章习题。
  - **第 19 章 信息论极小极大下界与统计学习理论**：19.1 Shannon 熵、KL 散度、$f$-散度与数据处理不等式；19.2 统计估计极小极大下界：Le Cam 两点法、Fano 不等式与 Assouad 引理；19.3 经验过程与统计泛化：VC 维、Rademacher 复杂度与 PAC–Bayes 泛化界；19.4 数值镜像：高维均值估计经验风险与 Fano 下界斜率实测、Rademacher 复杂度蒙特卡洛估算（Python / JAX）· 本章习题。
  - **第 20 章 深度学习与科学机器学习的数学理论**：20.1 神经网络表达与优化动力学：神经切线核（NTK）惰性区 vs 平均场极限（Wasserstein 梯度流特征学习，衔 Ch.16–17）与最大更新参数化（$\mu$P）；20.2 过参数化泛化机制：双下降（Double Descent）与良性过拟合（调用 Ch.15 RMT Marchenko–Pastur）及梯度下降的隐式偏置（最大间隔 / 最小范数）；20.3 科学机器学习：物理信息神经网络（PINN）变分误差分析与神经算子（DeepONet / Fourier 神经算子 FNO，衔 Ch.6 & Ch.9 PDE）；20.4 数值镜像：随机特征回归双下降相变曲线与 1D Burgers 方程迷你 FNO 算子学习实测（Python / JAX）· 本章习题。
- **书末附录**：附录 A（计算数学核心术语中英对照与“算法—收敛率—稳定性”速查表）· 附录 B（原著蓝本定位与跨卷接口溯源表）· 名词索引。

---

## 工程里程碑跟踪

- [x] **M0**：完成第一卷《超级范畴论》18 章 + 108 题全解双册 PDF & Markdown 同步交付。
- [x] **M1**：仓库升级为 `super-math` 六卷本 Monorepo，抽离共享 `shared/latex` 排版核与通用门禁工具，完成第 2–6 卷封面设计与**完备精装版全六卷 119 章细目定稿**（5 语言镜像栈：Haskell / TypeScript / Lean 4 / Rust / Python）。
- [x] **M2**：第二卷《超级分析学》（六编 21 章）OA 原典核校与逐章编写验证。
- [x] **M3**：第三卷《超级代数学》（六编 20 章）OA 原典核校、逐章编写与 Lean 4 / SymPy 镜像验证（全部 Lean 4 代码已对 Mathlib 实际编译通过）。
- [x] **M4**：第四卷《超级几何学》（五编 20 章）OA 原典核校、逐章编写与 Python DEC/TDA 镜像验证（前言、附录 A/B 与 256 条名词索引已合编整卷）。
- [x] **M5**：第五卷《超级计算理论》（六编 20 章）依托本地 29 部 OA 原典全面重构完成（主书 112 页 + 25 页全解，316 条名词索引，40 段 Rust/Python 代码真机实跑全绿，双册 6 项门禁全零）。
- [x] **M6**：第六卷《超级计算数学》（五编 20 章）依托本地 37 部 OA 原典全面重构完成（主书 113 页 + 25 页全解，324 条名词索引，40 段 Python 数值代码真机实跑全绿，双册 6 项门禁全零）。
- [x] **M7**：全六卷合订引擎、跨卷交叉引用与双向习题跳转审计（`audit_series.py`）及在线站点（术语检索与 714 组习题—解答双向链接）全部终版构建验证通过。
