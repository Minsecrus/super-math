# 第六卷《超级计算数学：逼近、数值、优化与高维随机》

> **Super Computational Mathematics: Approximation, Numerics, Optimization, and High-Dimensional Probability**  
> 规格：**五编 20 章**（完备精装版 · 约 140 页 · 配独立《习题全解》） · 镜像语言：**Python (JAX / SciPy)**（`JAX`/`Optax`/`OTT-JAX` · `SciPy`/`Diffrax`/`FEniCS` · `PyManopt` · `CVXPY`） · 状态：细目定稿

## 前言与定制教学组件
- 计算数学原著蓝本与结构骨架；矩阵范数与误差渐近约定；三套阅读路线。
- **定制四色卡片**：稳定性与条件数账本 / 归约与松弛路径卡 / 数值翻车博物馆 / Python + JAX 代码镜像。

## 完整编章细目

### 第一编 误差分析、自动微分与现代数值线性代数
- **第 1 章 浮点算术、后向稳定性与自动微分**：1.1 IEEE 754 浮点模型、机器精度与问题条件数 vs 算法后向稳定性；1.2 计算图上的前向模式（对偶数）与反向模式自动微分（Reverse-Mode AD）；1.3 隐函数微分定理在不动点/优化层求导中的应用（调用卷二 Ch.3）；1.4 数值镜像：经典 Gram–Schmidt 失正交翻车与手写迷你反向 AD 引擎（Python / JAX）· 本章习题。
- **第 2 章 稠密矩阵分解与非线性方程组求解**：2.1 选主元 LU / Cholesky 分解、Householder/Givens QR 分解与最小二乘（为何禁用正规方程 $A^TA$）；2.2 奇异值分解（SVD）、Eckart–Young 最佳低秩逼近与 Schur/隐式移位 QR 特征值算法及非对称病态性；2.3 非线性代数系统与非线性最小二乘：Newton–Raphson 全局化、同伦延拓法、Gauss–Newton 与 Levenberg–Marquardt；2.4 数值镜像：条件数平方灾难对比、Householder QR 与 Levenberg–Marquardt 拟合实测（Python / NumPy-SciPy）· 本章习题。
- **第 3 章 稀疏系统、Krylov、多重网格与积分方程**：3.1 稀疏直接法（填充消元与嵌套剖分）与 Krylov 子空间（CG 切比雪夫界、GMRES、Arnoldi/Lanczos 大规模特征值）；3.2 预处理、区域分解法（Schwarz / FETI）与代数/几何多重网格（Multigrid）；3.3 积分方程、边界元法（BEM）、快速多极子方法（FMM）直觉与 Jacobian-Free Newton–Krylov（JFNK）；3.4 数值镜像：二维泊松方程 CG vs V-Cycle 多重网格收敛步数随网格加密对比（Python / SciPy）· 本章习题。
- **第 4 章 随机数值线性代数（RandNLA）与张量分解**：4.1 随机投影、草图最小二乘与随机化 SVD（Halko–Martinsson–Tropp 误差界）；4.2 Nyström 低秩核矩阵逼近与杠杆分数采样；4.3 高阶张量分解：CP 分解、Tucker 分解与张量列车（Tensor Train / MPS）；4.4 数值镜像：大矩阵随机 SVD 加速实测与 Tensor Train 压缩高维函数（Python / JAX）· 本章习题。

### 第二编 函数逼近论与快速变换
- **第 5 章 多项式、有理逼近、样条与数值求积**：5.1 Weierstrass 定理、Chebyshev 多项式极小极大性质、Runge 振荡反例与有理逼近（Padé / AAA 算法对奇点的指数收敛）；5.2 一般正交多项式三项递推与 Gauss–Legendre / Clenshaw–Curtis 谱精度求积；5.3 分段三次样条（B-Splines）及其最小曲率变分性质；5.4 数值镜像：等距 Runge 炸裂 vs Chebyshev 与 AAA 有理逼近对比（Python / NumPy）· 本章习题。
- **第 6 章 小波多分辨、再生核与压缩感知**：6.1 小波变换、多分辨分析（MRA）与 Daubechies 紧支撑小波；6.2 再生核希尔伯特空间（RKHS）、表示定理与高维非线性逼近（Barron 空间掠影）；6.3 FFT / 非均匀 FFT（NUFFT，与卷五 Ch.17 离散 NTT 互补）与压缩感知：限制等距性（RIP）保证 $\ell_1$ 精确恢复稀疏信号；6.4 数值镜像：$\ell_1$ 基追踪从欠采样随机测量中恢复稀疏信号（Python / JAX + CVXPY）· 本章习题。

### 第三编 数值微分方程、高维积分与不确定性量化
- **第 7 章 刚性 ODE、DAE、数值 SDE 与辛几何积分器**：7.1 单步 Runge–Kutta、线性多步法与 Dahlquist 障碍、刚性（A/L-稳定性）与微分代数方程（DAE）；7.2 保结构积分：调用卷四 Ch.8 辛流形，推导 Störmer–Verlet / 辛 Runge–Kutta 与修正哈密顿量长期能量守恒；7.3 随机微分方程数值求解（调用卷二 Ch.21）：Euler–Maruyama、Milstein 格式、强/弱收敛阶与随机稳定性；7.4 数值镜像：显式欧拉刚性发散、天体二体问题 RK4 vs 辛 Verlet 千年漂移及 SDE 强弱收敛阶实测（Python / SciPy + Diffrax）· 本章习题。
- **第 8 章 有限差分（FDM）、有限体积（FVM）与双曲守恒律**：8.1 有限差分（FDM）、相容性、von Neumann 稳定性分析与 Lax 等价定理；8.2 双曲守恒律 CFL 条件（调用卷二 Ch.17 熵解理论）、有限体积法（FVM）、Godunov 格式与数值通量；8.3 激波捕捉、熵条件、总变差不增（TVD）限制器与高阶重构；8.4 数值镜像：Burgers 激波 FVM 捕捉与迎风/Lax–Wendroff 数值耗散色散对比（Python / NumPy）· 本章习题。
- **第 9 章 有限元（FEM/DG）、自适应网格、谱方法与伴随优化**：9.1 有限元法（FEM，调用卷二 Ch.15 Sobolev 弱形式与 Céa 引理）、后验误差估计与自适应网格加密（AMR）、间断 Galerkin（DG）与傅里叶/切比雪夫谱方法；9.2 PDE 约束下的最优控制、反问题建模与 Tikhonov/贝叶斯正则化；9.3 伴随状态法（Adjoint State Method）：与参数维度无关的 $O(1)$ 梯度计算及“离散后伴随（AD）vs 伴随后离散”一致性辨析；9.4 数值镜像：二维椭圆 FEM 刚度矩阵求解（Python / FEniCS）与热方程初值反演伴随状态 + JAX 自动微分梯度校准 · 本章习题。
- **第 10 章 高维数值积分、方差缩减、QMC 与不确定性量化（UQ）**：10.1 维数灾难、蒙特卡洛积分与方差缩减引擎（重要性采样、控制变量、对偶变量与多层蒙特卡洛 MLMC）；10.2 准蒙特卡洛（QMC）：低差异序列（Sobol / Halton）与 Koksma–Hlawka 误差界；10.3 不确定性量化（UQ）与数据同化：高斯过程代理（GP）、多项式混沌展开（PCE，衔 Ch.5 正交多项式）、序贯蒙特卡洛（粒子滤波）与集合卡尔曼滤波（EnKF）；10.4 数值镜像：高维期权/物理积分 MC vs Sobol QMC vs MLMC 收敛率实测及非线性系统 EnKF 同化（Python / SciPy + JAX）· 本章习题。

### 第四编 凸分析、现代优化与序列决策控制
- **第 11 章 凸分析、Fenchel 对偶、单纯形与锥/整数规划**：11.1 凸集分离、次梯度、Fenchel 共轭 $f^*$、Moreau 包络与近端算子 $\mathrm{prox}$；11.2 线性规划单纯形法（多面体顶点几何）、半定规划（SDP）、Slater 资格条件、KKT 强对偶与多项式 SOS/Lasserre 层次（呼应卷三 Ch.8 实代数）；11.3 内点法（自协调障碍函数多项式收敛）与混合整数线性规划（MILP：全幺模性 TUM、分支定界与 Gomory 割平面）；11.4 数值镜像：Max-Cut 的 Goemans–Williamson SDP 松弛与原始-对偶内点路径追踪（Python / CVXPY + SciPy）· 本章习题。
- **第 12 章 现代一阶、二阶、分裂与在线优化引擎**：12.1 光滑/强凸梯度下降收敛率、Nesterov 动量加速与拟牛顿法（BFGS / L-BFGS）；12.2 Bregman 散度、镜像下降（Mirror Descent）与在线凸优化 $O(\sqrt{T})$ 遗憾界；12.3 近端梯度（ISTA/FISTA）与交替方向乘子法（ADMM）的算子分裂视角；12.4 数值镜像：Lasso 病态问题上 GD、FISTA、L-BFGS 与 ADMM 收敛曲线同台竞技（Python / JAX + Optax）· 本章习题。
- **第 13 章 非凸优化、鞍点博弈、黎曼流形与零阶优化**：13.1 非凸随机梯度下降（SGD）、方差缩减（SVRG）与扰动梯度逃离严格鞍点；13.2 极小极大（Minimax）鞍点优化、外梯度法（Extragradient）与极限环振荡陷阱；13.3 黎曼流形优化（调用卷四 Ch.4）：Stiefel/Grassmann 流形回缩与测地梯度，以及零阶/无导数与贝叶斯优化导引；13.4 数值镜像：双线性博弈 GD 发散 vs 外梯度收敛及 Stiefel 流形主成分优化（Python / JAX + PyManopt）· 本章习题。
- **第 14 章 最优控制、多臂老虎机与强化学习数学**：14.1 确定性与随机最优控制：Pontryagin 极大值原理、Hamilton–Jacobi–Bellman（HJB）方程（调用卷二 Ch.17 粘性解与 Ch.21 随机控制）与线性二次调节器（LQR / Riccati 方程）；14.2 探索—利用与多臂老虎机（承接 Ch.12 OCO）：UCB、Thompson 采样与对抗 EXP3 遗憾界；14.3 马尔可夫决策过程（MDP）、Bellman 算子压缩性、值迭代/策略梯度与函数逼近收敛分析；14.4 数值镜像：倒立摆 LQR Riccati 求解、UCB vs EXP3 遗憾曲线与表格/线性 MDP 策略梯度实验（Python / JAX）· 本章习题。

### 第五编 高维随机、计算推断、最优传输与现代学习理论
- **第 15 章 集中不等式、高维几何与随机矩阵**：15.1 亚高斯/次指数尾界（Hoeffding / Bernstein）、Talagrand 凸距离不等式与高斯等周不等式；15.2 矩阵 Bernstein 不等式、Johnson–Lindenstrauss 随机降维引理与流式草图（Count-Sketch）；15.3 随机矩阵谱极限：Wigner 半圆律与样本协方差 Marchenko–Pastur 律；15.4 数值镜像：高维样本协方差特征值直方图与 Marchenko–Pastur 理论密度拟合（Python / NumPy-SciPy）· 本章习题。
- **第 16 章 马尔可夫链采样、扩散动力学与变分推断**：16.1 MCMC 细致平衡、Metropolis–Hastings、混合时间与 Cheeger 谱间隙（呼应卷五 Ch.6 与 Ch.14 近似计数）；16.2 过阻尼/欠阻尼 Langevin 动力学、Hamiltonian Monte Carlo（HMC）与对数凹采样收敛界；16.3 变分推断（ELBO / 平均场 VI / EM 算法）与采样即优化：调用卷二 Ch.21 Fokker–Planck 方程，将 Langevin 演化刻画为 Wasserstein 空间上的 KL 散度梯度流（JKO 格式）；16.4 数值镜像：多峰分布上 MH、ULA、HMC 与平均场变分推断 ESS/误差对比（Python / JAX）· 本章习题。
- **第 17 章 计算最优传输、Wasserstein 几何与扩散生成模型**：17.1 Monge 与 Kantorovich 线性规划松弛、Brenier 极分解定理与 Kantorovich–Rubinstein 对偶；17.2 Wasserstein 距离 $W_p$、Benamou–Brenier 动态流体公式与位移插值（呼应卷四 Ch.7 综合曲率 $\mathrm{CD}(K,N)$）；17.3 熵正则 OT（Sinkhorn–Knopp 缩放）与现代生成动力学：时间反演 SDE（衔卷二 Ch.21）、分数扩散模型（Score-based Diffusion）、流匹配（Flow Matching）与 Schrödinger 桥；17.4 数值镜像：OTT-JAX 实现 Sinkhorn Wasserstein 重心插值与二维分布条件流匹配采样（Python / JAX）· 本章习题。
- **第 18 章 现代数理统计推断、高维估计与信息几何**：18.1 指数族、充分统计量、极大似然（MLE）渐近理论与 M-估计；18.2 Fisher 信息矩阵、Cramér–Rao 信息下界与信息几何（Fisher–Rao 黎曼度规、$\alpha$-联络与自然梯度，呼应卷四 Ch.4 与卷六 Ch.12 镜像下降）；18.3 高维统计估计：Lasso 限制特征值误差界（呼应 Ch.6 RIP）、低秩矩阵补全与 Stein 收缩估计；18.4 数值镜像：自然梯度 vs 欧氏梯度高斯族拟合与高维 Lasso 稀疏恢复相变曲线（Python / JAX）· 本章习题。
- **第 19 章 信息论极小极大下界与统计学习理论**：19.1 Shannon 熵、KL 散度、$f$-散度与数据处理不等式；19.2 统计估计极小极大下界：Le Cam 两点法、Fano 不等式与 Assouad 引理；19.3 经验过程与统计泛化：VC 维、Rademacher 复杂度与 PAC–Bayes 泛化界；19.4 数值镜像：高维均值估计经验风险与 Fano 下界斜率实测、Rademacher 复杂度蒙特卡洛估算（Python / JAX）· 本章习题。
- **第 20 章 深度学习与科学机器学习的数学理论**：20.1 神经网络表达与优化动力学：神经切线核（NTK）惰性区 vs 平均场极限（Wasserstein 梯度流特征学习，衔 Ch.16–17）与最大更新参数化（$\mu$P）；20.2 过参数化泛化机制：双下降（Double Descent）与良性过拟合（调用 Ch.15 RMT Marchenko–Pastur）及梯度下降的隐式偏置（最大间隔 / 最小范数）；20.3 科学机器学习：物理信息神经网络（PINN）变分误差分析与神经算子（DeepONet / Fourier 神经算子 FNO，衔 Ch.6 & Ch.9 PDE）；20.4 数值镜像：随机特征回归双下降相变曲线与 1D Burgers 方程迷你 FNO 算子学习实测（Python / JAX）· 本章习题。

### 书末附录
- **附录 A**：计算数学核心术语中英对照与“算法—收敛率—稳定性”速查表
- **附录 B**：原著蓝本定位与跨卷接口溯源表 · **名词索引**

## 跨卷衔接与原典
- 向上贯通：**卷二**（隐函数微分、Sobolev 弱形式、非线性守恒律熵解与 HJB 粘性解、SDE/Fokker–Planck 与随机控制 → 数值 SDE、Langevin/JKO 与扩散流匹配）、**卷三**（实代数 SOS → SDP/Lasserre）、**卷四**（黎曼流形与信息度规、综合曲率 $\mathrm{CD}(K,N)$ 与辛流形）、**卷五**（Cheeger 谱间隙与 `#P` 采样等价 → MCMC；LP/SDP 对偶与概率方法）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
