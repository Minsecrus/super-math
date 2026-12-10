# 第六卷《超级计算数学》（规划骨架）

> **Super Computational Mathematics: Numerical Linear Algebra, AD, PDEs, Optimization, Sampling & OT**  
> 镜像语言：**Julia / Python (JAX)**（`DifferentialEquations.jl` · `JAX`/`Optax`/`OTT-JAX` · `Manopt.jl`） · 状态：骨架就绪

## 五大核心模块

1. **误差分析、自动微分与数值线性代数**：IEEE 754 浮点模型、条件数与后向稳定性、前向/反向模式自动微分 AD 与隐函数微分；Householder QR、SVD 低秩截断与 Schur 分解、大规模稀疏系统与 Krylov 子空间 CG/GMRES/Lanczos/Arnoldi 算法、预处理与多重网格法、快速多极子 FMM、随机数值线性代数 RandNLA 与张量分解。
2. **函数逼近与快速变换**：Weierstrass 与 Chebyshev 最佳一致逼近、正交多项式谱系、样条插值、Gauss 求积、小波多分辨分析、RKHS 再生核与高维非线性逼近、FFT/NUFFT 与压缩感知 RIP 恢复。
3. **数值微分方程与保结构几何积分**：刚性 ODE 与 A-/L-稳定性、有限差分 FDM/有限体积 FVM 与双曲 CFL 条件/激波捕捉、有限元 FEM/间断 Galerkin/谱方法与 Lax 等价定理、Hamilton 系统辛积分器、PDE 约束优化与伴随状态法。
4. **凸分析、变分对偶与现代优化**：凸集分离、次梯度、Fenchel 共轭、Moreau 包络与近端算子、线性规划与半定规划 SDP、Slater 条件与 KKT 强对偶；梯度下降、Nesterov 加速与拟牛顿 L-BFGS、镜像下降与在线凸优化遗憾界、ADMM、内点法自协调障碍、极小极大鞍点优化、非凸随机优化 SGD 与方差缩减、黎曼流形优化。
5. **高维概率、采样、最优传输与统计信息极限**：亚高斯与次指数集中不等式、Talagrand 与高斯等周不等式、矩阵 Bernstein 不等式、随机矩阵 Wigner 半圆律与 Marchenko–Pastur 律、Johnson–Lindenstrauss 降维与流式草图；MCMC 混合时间与 Cheeger 谱间隙、Langevin 动力学扩散采样与 Wasserstein 梯度流 JKO 格式、计算最优传输与 Sinkhorn 算法；Shannon 熵与 KL 散度、Fano/Le Cam/Assouad 信息论下界、VC 维/Rademacher 复杂度与 PAC–Bayes 泛化界。

## 跨卷衔接

- 向上贯通：**卷二**（SDE/Fokker–Planck -> Langevin 采样与 JKO 梯度流；Sobolev -> FEM）、**卷四**（黎曼流形与辛结构 -> 黎曼优化与辛积分器）、**卷五**（Cheeger 谱间隙 -> MCMC 混合时间）。
- 原典入库清单见 [`sources/MANIFEST.md`](./sources/MANIFEST.md)。
