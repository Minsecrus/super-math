# 附录 B 原著蓝本定位与跨卷接口溯源表

本卷遵循“以原典为本、正文纯粹、溯源集中”的编纂原则：正文各章只保留经过统一记号与重新组织的数学定义、定理证明与数值镜像，所依据的文献全部集中在本附录。全卷九编 20 章综合参考了以下**三十七部开放获取（Open Access）的数值线性代数、可微编程、函数逼近、有限差分/有限元、高维积分、凸与流形优化、强化学习、高维概率、采样、最优传输、统计学习与深度学习理论原著和讲义**；第二节逐章列出主要依据的原著章节、数值镜像与反例要点，以及与第一至五卷的理论接口，便于读者查阅原文。

## 本卷直接综合的三十七部开放获取原典清单

### 自动微分、数值线性代数与随机张量计算

1. **[Blondel–Roulet DP]** Mathieu Blondel & Vincent Roulet，*The Elements of Differentiable Programming*（`arXiv:2403.14606`）——Ch. 1、8–11 计算图、前/反向 AD、隐式层与双层伴随微分（第 1、9 章）。
2. **[Baydin AD]** Atilim Gunes Baydin, Barak A. Pearlmutter, Alexey Andreyevich Radul & Jeffrey Mark Siskind，*Automatic Differentiation in Machine Learning: a Survey*（*JMLR* Vol. 18 OA）——§2–4 对偶数、反向模式与数值差分对比（第 1 章）。
3. **[Saad IMLS]** Yousef Saad，*Iterative Methods for Sparse Linear Systems*（2nd ed.，明尼苏达大学作者主页）——Ch. 1 矩阵基础（第 2 章）；Ch. 4、6、9–10、13–14 稀疏存储、CG/GMRES、不完全分解预条件、区域分解与多重网格（第 3 章）；正交多项式专题（第 5 章）。
4. **[XZ AMG]** Jinchao Xu & Ludmil T. Zikatanov，*Algebraic Multigrid Methods*（`arXiv:1611.01917`，*Acta Numerica*）——§1–4 子空间校正框架、两网格收敛与代数多重网格（第 3 章）。
5. **[MT RandNLA]** Per-Gunnar Martinsson & Joel A. Tropp，*Randomized Numerical Linear Algebra*（`arXiv:2002.01387`）——§2 稠密分解与 SVD（第 2 章）；§8–11、14–15 随机值域逼近、幂迭代、子空间嵌入与 Nyström（第 4 章）。
6. **[KB Tensors]** Tamara G. Kolda & Brett W. Bader，*Tensor Decompositions and Applications*（*SIAM Review* OA）——§1–4 模态展开、CP、Tucker/HOSVD 与高阶张量低秩压缩（第 4 章）。

### 函数逼近、数值微分方程与不确定性量化

1. **[Trefethen ATAP]** Lloyd N. Trefethen，*Approximation Theory and Approximation Practice*（Ch. 1–6，Chebfun 公开章）——Ch. 1–6 Chebyshev 插值、重心公式、等振荡、Bernstein 椭圆、Gauss 与 Clenshaw–Curtis 求积（第 5 章）。
2. **[LL FDM]** Hans Petter Langtangen & Svein Linge，*Finite Difference Computing with PDEs*（Springer CC BY 4.0）——Ch. 1 刚性 ODE 离散稳定（第 7 章）；Ch. 2–4 波动/扩散/平流有限差分、von Neumann 稳定与 CFL（第 8 章）。
3. **[Süli FEM]** Endre Süli，*Lecture Notes on Finite Element Methods for PDEs*（牛津大学讲义）——Ch. 1–4 弱形式、Lax–Milgram、Galerkin 正交、Céa 引理、Aubin–Nitsche 与守恒律基础（第 8–9 章）。
4. **[FEniCS Book]** Anders Logg, Kent-Andre Mardal & Garth N. Wells，*Automated Solution of Differential Equations by the Finite Element Method*（GNU FDL OA）——Ch. 1–2 变分装配与自适应有限元（第 9 章）。
5. **[LL FEniCS]** Hans Petter Langtangen & Anders Logg，*Solving PDEs in Python: The FEniCS Tutorial I*（Springer CC BY 4.0）——Ch. 2 泊松与热方程弱形式数值实践（第 9 章）。
6. **[Owen MC]** Art B. Owen，*Monte Carlo Theory, Methods and Examples*（Stanford 作者主页）——Ch. 2、8–10 Monte Carlo 收敛、控制变量、重要性采样、ESS 与分层抽样（第 10 章）。
7. **[Owen QMC]** Art B. Owen，*Practical Quasi-Monte Carlo Integration*（Stanford 作者主页）——Ch. 15–16 星差异、Koksma–Hlawka 不等式与数字网/Sobol 序列（第 10 章）。
8. **[Giles MLMC]** Michael B. Giles，*Multilevel Monte Carlo Methods*（*Acta Numerica* 2015 OA）——§1–3 多层耦合构造与复杂度定理（第 10 章）。
9. **[SS Filtering]** Simo Särkkä & Lennart Svensson，*Bayesian Filtering and Smoothing*（2nd ed.，阿尔托大学主页）——SDE 离散章节（第 7 章）；Ch. 10–11 粒子滤波与集合卡尔曼滤波（第 10 章）。
10. **[RW GPML]** Carl Edward Rasmussen & Christopher K. I. Williams，*Gaussian Processes for Machine Learning*（`gaussianprocess.org`）——Ch. 2 高斯过程回归后验与不确定性代理（第 10 章）。

### 凸分析、现代优化、流形方法与序列决策

1. **[BV CVX]** Stephen Boyd & Lieven Vandenberghe，*Convex Optimization*（斯坦福作者主页）——App. C 数值线性代数（第 2 章）；Ch. 6 稀疏逼近（第 6 章）；Ch. 2–5、11 凸集、对偶、KKT、SDP 与障碍内点法（第 11 章）。
2. **[Boyd ADMM]** Stephen Boyd, Neal Parikh, Eric Chu, Borja Peleato & Jonathan Eckstein，*Distributed Optimization and Statistical Learning via ADMM*（斯坦福作者主页）——§2–3 ADMM 算法、算子分裂与收敛证明（第 12 章）。
3. **[Bubeck Opt]** Sébastien Bubeck，*Convex Optimization: Algorithms and Complexity*（`arXiv:1405.4980`）——Ch. 1、5 凸分析与内点法（第 11 章）；Ch. 3–4 一阶下界、Nesterov 加速与镜像下降（第 12 章）；§4.5、§6.3 鞍点与随机梯度（第 13 章）。
4. **[Hazan OCO]** Elad Hazan，*Introduction to Online Convex Optimization*（`arXiv:1909.05207`）——Ch. 2–3、5 在线梯度、正则化跟随领导与镜像遗憾界（第 12 章）；Ch. 6 老虎机反馈（第 14 章）。
5. **[GG SGD]** Guillaume Garrigos & Robert M. Gower，*Handbook of Convergence Theorems for (Stochastic) Gradient Methods*（`arXiv:2301.11235`）——§2、9 光滑与强凸分析（第 12 章）；§2–5 非凸驻点、PL 条件与 SVRG（第 13 章）。
6. **[Boumal Manifolds]** Nicolas Boumal，*An Introduction to Optimization on Smooth Manifolds*（EPFL 作者主页）——Ch. 3–4、7 嵌入子流形、回缩、Stiefel/Grassmann 切空间与黎曼梯度下降（第 13 章）。
7. **[LS Bandits]** Tor Lattimore & Csaba Szepesv\'ari，*Bandit Algorithms*（`tor-lattimore.com`）——Ch. 7、11、15、36–38 UCB、EXP3、对抗遗憾与 Thompson 采样（第 14 章）。
8. **[SB RL]** Richard S. Sutton & Andrew G. Barto，*Reinforcement Learning: An Introduction*（2nd ed.）——Ch. 3–4、13 MDP、动态规划、Baird 死三角反例与策略梯度定理（第 14 章）。

### 高维概率、采样、最优传输、统计与学习理论

1. **[Vershynin HDP]** Roman Vershynin，*High-Dimensional Probability*（2nd ed.，UCI 主页）——Ch. 10 压缩感知与高维恢复（第 6、18 章）；Ch. 2–5 亚高斯/次指数、JL 引理与随机矩阵非渐近奇异值界（卷七·第 4 章）。
2. **[Tropp Matrix]** Joel A. Tropp，*An Introduction to Matrix Concentration Inequalities*（`arXiv:1501.01571`）——Ch. 1、3、6 矩阵矩母函数、Lieb 凹性与矩阵 Bernstein 不等式（卷七·第 4 章）。
3. **[Tao RMT]** Terence Tao，*Topics in Random Matrix Theory*（AMS GSM 132 作者草稿）——Ch. 2 Wigner 半圆律、矩法与 Marchenko–Pastur 谱极限（卷七·第 4 章）。
4. **[LP Mixing]** David A. Levin, Yuval Peres & Elizabeth L. Wilmer，*Markov Chains and Mixing Times*（2nd ed.，俄勒冈大学主页）——Ch. 1、3–5、12 可逆链、细致平衡、耦合、电导与谱隙混合时间（第 15 章）。
5. **[Chewi Sampling]** Sinho Chewi，*Log-Concave Sampling*（作者 GitHub Pages）——Ch. 1–4 Langevin 离散化、LSI 指数收敛、MALA/HMC 与 Wasserstein 梯度流（第 7、16、17、20 章）。
6. **[BKM VI]** David M. Blei, Alp Kucukelbir & Jon D. McAuliffe，*Variational Inference: A Review for Statisticians*（`arXiv:1601.00670`）——§2–4 ELBO、平均场变分族与坐标上升 CAVI（第 15 章）。
7. **[PC CompOT]** Gabriel Peyré & Marco Cuturi，*Computational Optimal Transport*（`arXiv:1803.00567`）——Ch. 2–4、7 Kantorovich 对偶、Wasserstein 几何、对数域 Sinkhorn 与重心插值（第 16 章）。
8. **[Song ScoreSDE]** Yang Song et al.，*Score-Based Generative Modeling through Stochastic Differential Equations*（`arXiv:2011.13456`）——§3–4 反向时间 SDE、概率流 ODE 与得分匹配（第 16 章）。
9. **[Lipman FM]** Yaron Lipman et al.，*Flow Matching Guide and Code*（`arXiv:2412.06264`）——§2–4 连续性方程、条件流匹配（CFM）等价定理与最优传输路径（第 16 章）。
10. **[Duchi InfoStat]** John Duchi，*Information Theory, Learning, and Statistics*（斯坦福作者主页）——App. B–C 凸对偶（第 11 章）；Ch. 3、5 指数族、Fisher 信息与 M-估计（卷七·第 5 章）；Ch. 2、4、9 $f$-散度、Le Cam/Fano/Assouad 极小极大下界（卷七·第 6 章）。
11. **[Bach LTFP]** Francis Bach，*Learning Theory from First Principles*（ENS / Inria 作者主页）——Ch. 7–8 RKHS、Barron 空间与稀疏高维回归（第 6、18 章）；Ch. 4、15 Rademacher 与泛化界（卷七·第 6 章）；Ch. 9、12 隐式偏置、NTK 与过参数化（第 17 章）。
12. **[SSBD UML]** Shai Shalev-Shwartz & Shai Ben-David，*Understanding Machine Learning*（HUJI 作者主页）——Ch. 6、26 VC 维、Sauer–Shelah 引理、Rademacher 复杂度与 PAC–Bayes（卷七·第 6 章）。
13. **[RYH PDLT]** Daniel A. Roberts, Sho Yaida & Boris Hanin，*The Principles of Deep Learning Theory*（`arXiv:2106.10165`）——Ch. 1–4、10 宽神经网络标度律、NTK 冻结与有限宽修正（第 17 章）。

## 全卷第 1–20 章“百家之长”溯源与跨卷调用矩阵




**表 B.1：第一、二编（第 1–6 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 1 章 浮点算术、后向稳定性与自动微分 | Blondel–Roulet DP Ch. 1、8–11；Baydin AD §2–4 | Python：手写反向 `Var`/前向 `Dual` AD、Läuchli CGS/MGS/QR 与隐式不动点伴随；早停展开偏差 | 调用卷三·第 3 章隐函数定理与卷五·第 1 章余切拉回；奠基全卷误差与梯度引擎 |
| 第 2 章 稠密矩阵分解与非线性方程组求解 | MT RandNLA §2；BV CVX App. C；Saad IMLS Ch. 1 | Python：Householder QR 对比正规方程、带位移 Hessenberg QR 特征值与 LM 非线性最小二乘；Wilkinson 多项式 | 调用卷四·第 1 章标准型分解与欧氏正交群（紧算子奇异值见卷三·第 12 章）；输出至第 3–4、11–12 章 |
| 第 3 章 稀疏系统、Krylov、多重网格与积分方程 | Saad IMLS Ch. 4、6、9–10、13–14；XZ AMG §1–4 | Python：2D Poisson 上 CG、预条件 PCG 与几何 V-Cycle 加密步数对比；非对称系统误用 CG | 调用卷三·第 12 章 Hilbert 空间与本卷第 5 章 Chebyshev 多项式；服务第 9 章 FEM 求解 |
| 第 4 章 随机数值线性代数与张量分解 | MT RandNLA §8–11、14–15；KB Tensors §1–4 | Python：随机化 SVD（幂迭代 $q=0,1,2$）、杠杆分数 vs 均匀 Nyström 与 TT-SVD；高相干阵均匀采样失真 | 调用卷七·第 4 章高维集中与卷四·第 1 章张量积；加速大规模核与学习算法 |
| 第 5 章 多项式、有理逼近、样条与数值求积 | Trefethen ATAP Ch. 1–6；Saad IMLS 正交多项式 | Python：等距 vs Chebyshev vs AAA 有理逼近对比 Runge 与 $\|x\|$、Golub–Welsch vs CC 求积 | 调用卷三·第 7 章复分析与卷三·第 12 章正交基；输出至第 3 章 CG 界与第 9 章谱方法 |
| 第 6 章 小波多分辨、再生核与压缩感知 | Bach LTFP Ch. 7–8；BV CVX Ch. 6；Vershynin HDP Ch. 10 | Python：Daubechies-4 小波去噪、核岭回归表示定理与 ADMM $\ell_1$ 稀疏恢复相变；相干字典失效 | 调用卷三·第 9–10 章 Fourier 与频率分解及卷九·第 16 章 FFT；输出至卷七·第 5 章高维 Lasso |




**表 B.2：第三、四编（第 7–14 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 第 7 章 刚性 ODE、DAE、数值 SDE 与辛几何积分器 | LL FDM Ch. 1；SS Filtering SDE 节；Chewi Sampling 离散化 | Python：刚性显/隐欧拉、开普勒 RK4 vs 辛 Verlet 漂移与 GBM EM/Milstein 收敛斜率 | 调用卷三·第 14 章 ODE 与卷五·第 8 章辛几何；输出至第 15 章 HMC 与第 16 章 SDE 生成 |
| 第 8 章 有限差分、有限体积与双曲守恒律 | LL FDM Ch. 2–4；Süli FEM 守恒律 | Python：1D 无粘 Burgers 激波/稀疏波对比迎风、LF、LW 与 TVD minmod MUSCL；非守恒错激波速 | 调用卷三·第 17 章守恒律弱解；输出至第 9 章 PDE 离散与第 16 章连续性方程 |
| 第 9 章 有限元、自适应网格、谱方法与伴随优化 | Süli FEM Ch. 1–4；FEniCS Book Ch. 1–2；LL FEniCS Ch. 2；Blondel–Roulet DP Ch. 10 | Python：2D P1 三角有限元（验证 $H^1/L^2$ 阶）+ 1D 热方程初值反演离散伴随与 Tikhonov；热逆时炸裂 | 调用卷三·第 15–16 章 Sobolev 空间与椭圆弱解及卷五·第 20 章离散外微积分；衔接第 17 章 PINN/FNO |
| 第 10 章 高维数值积分、方差缩减、QMC 与 UQ | Owen MC Ch. 2、8–10；Owen QMC Ch. 15–16；Giles MLMC §1–3；SS Filtering Ch. 10–11；RW GPML Ch. 2 | Python：MC vs 控制变量 vs Sobol QMC vs MLMC 收敛阶 + Lorenz-63 EnKF 与粒子滤波同化；高维 IS ESS 塌缩 | 调用卷七·第 1–3 章随机过程与滤波；输出至第 15 章 MCMC 与第 13 章贝叶斯优化 |
| 第 11 章 凸分析、Fenchel 对偶、单纯形与锥/整数规划 | BV CVX Ch. 2–5、11；Bubeck Opt Ch. 1、5；Duchi InfoStat App. B–C | Python：原始-对偶路径跟踪 LP 内点法 + Max-Cut SDP 与 Goemans–Williamson 舍入；Slater 失效间隙 | 调用卷九·第 7–8 章网络流与近似舍入；奠基第 12–13 章优化与第 16 章 OT 对偶 |
| 第 12 章 现代一阶、二阶、分裂与在线优化引擎 | Bubeck Opt Ch. 3–4；Hazan OCO Ch. 2–3、5；Boyd ADMM §2–3；GG SGD §2、9 | Python：病态 Lasso 上 ISTA/FISTA/L-BFGS/ADMM 对比 + 单纯形镜像下降 vs OGD 遗憾；步长超 $2/L$ 发散 | 呼应卷九·第 9 章无悔学习至 CCE；输出至第 13 章非凸与卷七·第 5 章高维估计算法 |
| 第 13 章 非凸优化、鞍点博弈、黎曼流形与零阶优化 | GG SGD §2–5；Boumal Manifolds Ch. 3–4、7；Bubeck Opt §4.5、§6.3 | Python：双线性博弈同时 GD vs 外梯度法 + Stiefel 流形黎曼梯度 PCA + 扰动 GD 逃鞍；同时 GD 螺线发散 | 调用卷五·第 4 章 Riemann 几何与测地线；输出至卷七·第 5 章信息几何与第 17 章深度学习训练 |
| 第 14 章 最优控制、多臂老虎机与强化学习数学 | LS Bandits Ch. 7、11、15、36–38；SB RL Ch. 3–4、13；Hazan OCO Ch. 6 | Python：倒立摆 LQR Riccati 闭环 + UCB1/Thompson/EXP3 遗憾 + MDP 与 Baird 死三角发散复现 | 调用卷三·第 3 章压缩映射与本卷第 12 章在线遗憾；贯通控制、博弈与决策 |




**表 B.3：第五编（第 15–20 章）原著溯源与跨卷接口矩阵**


| 本卷章节 | 主要数学原著定位 | 数值镜像与反例要点 | 跨卷接口（向上调用 / 向下输出） |
| --- | --- | --- | --- |
| 卷七·第 4 章 集中不等式、高维几何与随机矩阵 | Vershynin HDP Ch. 2–5；Tropp Matrix Ch. 1、3、6；Tao RMT Ch. 2 | Python：Wigner 半圆律与 Marchenko–Pastur 理论密度拟合 + JL 保距与矩阵 Bernstein 尾界；重尾无亚指数尾 | 调用卷九·第 1 章 Catalan 配对与卷九·第 4 章概率方法；奠基第 4、6、18–20 章 |
| 第 15 章 马尔可夫链采样、扩散动力学与变分推断 | LP Mixing Ch. 1、3–5、12；Chewi Sampling Ch. 1–4；BKM VI §2–4 | Python：2D 相关/双峰分布上 MH、ULA、MALA、HMC 与平均场 CAVI 同台对比；ULA 偏差与 VI 低估方差 | 调用卷九·第 6 章谱隙 Cheeger 与本卷第 7 章辛蛙跳；输出至第 16 章 Wasserstein 流 |
| 第 16 章 计算最优传输、Wasserstein 几何与扩散生成模型 | PC CompOT Ch. 2–4、7；Song ScoreSDE §3–4；Lipman FM §2–4 | Python：对数域 Sinkhorn（核对 `linprog` 与去偏散度）+ 2D 重心 + CFM 流匹配与反向 OU 采样 | 调用卷五·第 7 章 $\mathrm{CD}(K,N)$ 综合曲率与本卷第 11 章对偶；驱动第 17 章平均场流 |
| 卷七·第 5 章 现代数理统计推断、高维估计与信息几何 | Duchi InfoStat Ch. 3、5；Bach LTFP Ch. 8；Vershynin HDP Ch. 10 | Python：高斯自然梯度 vs 欧氏梯度 + 高维 Lasso $\sqrt{s\log d/n}$ 标度 + $d=10$ James–Stein 风险 | 调用卷五·第 4 章黎曼度规与本卷第 11 章凸共轭；衔接卷七·第 6 章极小极大下界 |
| 卷七·第 6 章 信息论极小极大下界与统计学习理论 | Duchi InfoStat Ch. 2、4、9；SSBD UML Ch. 6、26；Bach LTFP Ch. 4、15 | Python：高维均值估计经验风险 vs Fano 下界斜率 + Rademacher 与 PAC–Bayes 界对比；良性过拟合打破一致界 | 调用卷九·第 17 章 Shannon 熵；奠基第 17 章泛化理论反思 |
| 第 17 章 深度学习与科学机器学习的数学理论 | RYH PDLT Ch. 1–4、10；Bach LTFP Ch. 9、12；Chewi Sampling Wasserstein 流 | Python：随机特征 $p/n=1$ 双下降 + 有限宽 MLP NTK 漂移 + 纯 NumPy 1D 谱层迷你 FNO；PINN 高频谱偏置 | 综合全卷第 1 章 AD、第 6 章 RKHS、第 9 章 PDE、第 16 章 Wasserstein 流收官 |
