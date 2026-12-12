# 第六卷《超级计算数学：逼近、数值、优化与高维随机》

> **Super Computational Mathematics: Approximation, Numerics, Optimization, and High-Dimensional Probability**  
> 规格：**五编 20 章**（完备精装版 · 主书 **113 页** + 独立《习题全解》**25 页**全 120 题 · **324 条**英中可点击索引） · 镜像语言：**Python (`NumPy` / `SciPy`)**（全卷 40 段零额外依赖自包含数值仿真镜像；正文客观对照 `JAX`/`Optax`/`FEniCS`/`CVXPY` 工业接口） · 状态：**已完成（双册 6 项硬门禁全零通过；全部 40 段代码真机实跑通过且实测输出逐字对齐）**

[主书 PDF](./超级计算数学.pdf)　·　[全解 PDF](./超级计算数学_习题全解.pdf)　·　[分卷前言](./markdown/00-preface.md)　·　[阅读目录](./markdown/SUMMARY.md)　·　[习题全解](./markdown/solutions.md)

## 前言与定制教学组件
- 综合 **37 部开放获取原著**（[原典归档清单](./sources/MANIFEST.md)），正文与全解严格保持纯粹数学论述，全部文献溯源与跨卷接口矩阵集中于《前言》与《附录 B》。
- **定制五色卡片**：直观动机卡 / 定义定理证明卡 / Python 数值与仿真镜像卡 / 数值陷阱与反例诊断卡 / 多维视角与跨卷贯通卡。
- **四大试水标本**：病态矩阵与 2D Poisson 算子 $A_h$、1D Burgers 与 2D 椭圆/热方程、病态 Lasso 与 Max-Cut SDP/双线性博弈、高维各向异性高斯与双峰混合分布。

## 完整编章细目

### 第一编 误差分析、自动微分与现代数值线性代数
- **[第 1 章 浮点算术、后向稳定性与自动微分](./markdown/01-roundoff.md)**：IEEE 754 浮点模型与 $\gamma_k$ 后向误差界、条件数与失正交、前向对偶数（JVP）与反向磁带（VJP）自动微分、Baur–Strassen 定理与不动点隐式层伴随求导 · Python 镜像。
- **[第 2 章 稠密矩阵分解与非线性方程组求解](./markdown/02-dense.md)**：选主元 LU、Cholesky、Householder/Givens QR 与最小二乘 $\kappa^2$ 病态、SVD 与 Eckart–Young 最佳低秩逼近、带位移 QR 特征值与伪谱、Newton–Kantorovich 与 Levenberg–Marquardt · Python 镜像。
- **[第 3 章 稀疏系统、Krylov、多重网格与积分方程](./markdown/03-krylov.md)**：稀疏填充、共轭梯度法（CG）切比雪夫收敛界、GMRES 与 Arnoldi/Lanczos、不完全分解预条件、Schwarz 区域分解与几何/代数多重网格、边界积分与 FMM/JFNK · Python 镜像。
- **[第 4 章 随机数值线性代数（RandNLA）与张量分解](./markdown/04-sketch.md)**：子空间嵌入、随机化 SVD 与幂迭代误差界、Nyström 低秩核逼近与杠杆分数采样、高阶张量 CP、Tucker/HOSVD 与 TT-SVD 分解 · Python 镜像。

### 第二编 函数逼近论与快速变换
- **[第 5 章 多项式、有理逼近、样条与数值求积](./markdown/05-approximation.md)**：Chebyshev 等振荡定理、Lebesgue 常数、Runge 现象与 Padé/AAA 有理逼近、正交多项式三项递推、Golub–Welsch Gauss 与 Clenshaw–Curtis 求积、自然三次样条最小弯曲能量 · Python 镜像。
- **[第 6 章 小波多分辨、再生核与压缩感知](./markdown/06-sparse.md)**：多分辨分析（MRA）与 Daubechies 正交小波、RKHS 表示定理与 Barron 空间、FFT/NUFFT 与压缩感知零空间性质（NSP）及限制等距性（RIP）保证 $\ell_1$ 基追踪精确恢复 · Python 镜像。

### 第三编 数值微分方程、高维积分与不确定性量化
- **[第 7 章 刚性 ODE、DAE、数值 SDE 与辛几何积分器](./markdown/07-integrators.md)**：Runge–Kutta、Dahlquist 障碍、刚性 A/L-稳定性与 DAE 指标、辛积分器 Störmer–Verlet 与修正哈密顿量、数值 SDE（Euler–Maruyama 与 Milstein）强弱收敛阶 · Python 镜像。
- **[第 8 章 有限差分（FDM）、有限体积（FVM）与双曲守恒律](./markdown/08-conservation.md)**：有限差分相容性与 von Neumann 稳定、Lax–Richtmyer 等价定理、CFL 条件、有限体积 Lax–Wendroff 弱解定理、Godunov 障碍、熵条件与 TVD 通量限制器 · Python 镜像。
- **[第 9 章 有限元（FEM/DG）、自适应网格、谱方法与伴随优化](./markdown/09-adjoint.md)**：有限元弱形式、Galerkin 正交性与 Céa 引理、Aubin–Nitsche $L^2$ 超收敛、后验残差 AMR、DG 与谱方法、反问题 Tikhonov 正则化与 PDE 伴随状态法 · Python 镜像。
- **[第 10 章 高维数值积分、方差缩减、QMC 与不确定性量化（UQ）](./markdown/10-integration.md)**：维数灾难、控制变量与重要性采样、多层蒙特卡洛（MLMC）复杂度定理、Sobol 准随机与 Koksma–Hlawka 不等式、高斯过程代理、PCE 与粒子滤波/EnKF 数据同化 · Python 镜像。

### 第四编 凸分析、现代优化与序列决策控制
- **[第 11 章 凸分析、Fenchel 对偶、单纯形与锥/整数规划](./markdown/11-duality.md)**：超平面分离、次微分、Fenchel–Moreau 共轭对偶与近端算子、Slater 强对偶与 KKT 充要性、单纯形/SDP/SOS 层次、自协调障碍内点法与全幺模（TUM）整数规划 · Python 镜像。
- **[第 12 章 现代一阶、二阶、分裂与在线优化引擎](./markdown/12-descent.md)**：光滑/强凸 GD、一阶下界、Nesterov 加速与 BFGS/L-BFGS、Bregman 散度镜像下降与在线凸优化 $O(\sqrt{T})$ 遗憾、近端梯度（ISTA/FISTA）与 ADMM 算子分裂收敛 · Python 镜像。
- **[第 13 章 非凸优化、鞍点博弈、黎曼流形与零阶优化](./markdown/13-nonconvex.md)**：非凸 GD/SGD 驻点率、PL 条件、SVRG 方差缩减与扰动 GD 逃离严格鞍点、双线性博弈外梯度法、Stiefel/Grassmann 黎曼流形优化与零阶/贝叶斯优化 · Python 镜像。
- **[第 14 章 最优控制、多臂老虎机与强化学习数学](./markdown/14-control.md)**：Pontryagin、HJB、LQR 与离散 Riccati 方程、多臂老虎机（UCB1/Thompson/EXP3）遗憾界、MDP Bellman 压缩性、策略梯度定理与 Baird 死亡三角反例 · Python 镜像。

### 第五编 高维随机、计算推断、最优传输与现代学习理论
- **[第 15 章 集中不等式、高维几何与随机矩阵](./markdown/15-concentration.md)**：亚高斯/次指数尾界（Hoeffding/Bernstein/McDiarmid）、高斯等周与 Talagrand 凸距离、矩阵 Bernstein、Johnson–Lindenstrauss 引理、Wigner 半圆律与 Marchenko–Pastur 谱极限 · Python 镜像。
- **[第 16 章 马尔可夫链采样、扩散动力学与变分推断](./markdown/16-sampling.md)**：MCMC 细致平衡与谱隙混合时间、过阻尼/欠阻尼 Langevin（ULA/MALA）、HMC 与对数 Sobolev（LSI）指数衰减、变分推断（ELBO/CAVI）与 JKO Wasserstein 梯度流 · Python 镜像。
- **[第 17 章 计算最优传输、Wasserstein 几何与扩散生成模型](./markdown/17-transport.md)**：Monge/Kantorovich 对偶与 Brenier 定理、Wasserstein 几何与 Benamou–Brenier 动态公式、对数域 Sinkhorn 缩放与去偏散度、反向 SDE、概率流 ODE 与条件流匹配（CFM） · Python 镜像。
- **[第 18 章 现代数理统计推断、高维估计与信息几何](./markdown/18-inference.md)**：指数族充分统计量与对数配分凸对偶、Cramér–Rao 下界、Fisher–Rao 信息几何与自然梯度、高维 Lasso 限制特征值（RE）误差界与 James–Stein 收缩 · Python 镜像。
- **[第 19 章 信息论极小极大下界与统计学习理论](./markdown/19-minimax.md)**：Shannon 熵、$f$-散度、Pinsker 与数据处理不等式、Le Cam/Fano/Assouad 极小极大下界、Rademacher 复杂度、VC 维/Sauer–Shelah 引理与 PAC–Bayes 泛化界 · Python 镜像。
- **[第 20 章 深度学习与科学机器学习的数学理论](./markdown/20-networks.md)**：神经切线核（NTK）惰性区 vs 平均场 Wasserstein 特征学习与 $\mu$P、双下降与良性过拟合、梯度流最大间隔隐式偏置、PINN 误差分解与 Fourier 神经算子（FNO） · Python 镜像。

### 书末附录与索引
- **[附录 A 核心术语中英对照与“定义—误差/收敛—Python”速查词典](./markdown/app-a-glossary.md)**
- **[附录 B 原著蓝本定位与跨卷接口溯源表](./markdown/app-b-reading-guide.md)**
- **[名词索引（英中对照，324 条）](./markdown/app-d-index.md)**

## 复现构建与真机校验
从仓库根目录运行以下命令即可完整重编本卷双册 PDF、同步全套 Markdown 并真机实跑全部 40 段 Python 数值仿真代码：

```powershell
.\build.ps1 -Volume vol6
python shared/tools/check_examples.py --volume 6
```
