# 附录 A 计算数学核心术语中英对照与“定义—误差/收敛—Python”速查词典

本附录按全卷五编结构汇总数值分析、偏微分方程离散、凸与非凸优化、高维概率、采样与最优传输以及现代学习理论的核心术语。每一行并列同一概念的三重视角：**数学定义与核心定理**给出严格表述或主干等价定理；**误差界与收敛率**指明条件数依赖、逼近阶、迭代速率或极小极大下界；**Python 速查与反例**给出 NumPy / SciPy 对应实现要点或典型失效反例。记号与正文一致：$u=\varepsilon_{\mathrm{mach}}/2$，$\kappa(A)=\|A\|\|A^{-1}\|$，$W_p$ 为 Wasserstein 距离。

## 第一编：误差分析、自动微分与现代数值线性代数（第 1–4 章）




**表 A.1：第一编核心术语与“定义—误差—Python”速查表（第 1–4 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| 条件数与后向稳定性 Condition / Backward Stability | $\kappa(f,x)$ 度量输出对输入扰动灵敏度；后向稳定解为扰动输入 $x+\Delta x$ 的精确解 | 前向误差 $\lesssim \kappa(f,x)\,\eta_{\mathrm{back}}$；求和满足 $\gamma_k=ku/(1-ku)$ | Kahan 补偿与二叉求和压制顺序累加；Läuchli 阵上 CGS 失正交 |
| 自动微分（JVP/VJP） Automatic Differentiation | 前向对偶数算 JVP $J_f(x)v$；反向伴随磁带算 VJP $u^T J_f(x)$ | Baur–Strassen 定理：反向求全梯度开销 $\le c\,\mathrm{cost}(f)$ | 点积检验 $\langle Jv,u\rangle=\langle v,J^Tu\rangle$；中心差分步长 $h\approx u^{1/3}$ |
| 隐式层微分 Implicit Differentiation | 由 $F(z^*(\theta),\theta)=0$ 解伴随方程 $(\partial_z F)^T\lambda=-\nabla_z L$ 得 $\nabla_\theta L$ | 与内层迭代步数无关的 $O(1)$ 内存开销 | 提前截断展开产生 $O(q^K)$ 梯度偏差，需近不动点后求解伴随 |
| LU、QR 与 SVD LU / QR / SVD | 部分选主元 $PA=LU$；Householder $A=QR$；$A=U\Sigma V^T$ | Eckart–Young：截断 SVD $A_k$ 在谱与 F 范数下均最优 | 正规方程 $A^TA$ 平方条件数 $\kappa^2$；Wilkinson 多项式与非正规伪谱 |
| Newton 与 LM 非线性求解 Newton / Levenberg–Marquardt | $x_{k+1}=x_k-J(x_k)^{-1}F(x_k)$；阻尼正规方程 $(J^TJ+\mu I)\Delta x=-J^Tr$ | Newton–Kantorovich 局部二次收敛；LM 平滑插值 GN 与最速下降 | 零残差时 Gauss–Newton 二次收敛，大残差病态需 LM 阻尼 |
| 共轭梯度与 GMRES CG / GMRES | SPD 系统在 Krylov 子空间 $\mathcal{K}_k(A,r_0)$ 极小化 $A$-能量范数；GMRES 极小化 $\\|r_k\\|_2$ | CG 误差 $\le 2\bigl(\frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\bigr)^k\\|e_0\\|_A$；精确算术 $n$ 步终止 | 非对称矩阵误用 CG 发散；预条件子 $M^{-1}$ 聚集特征值加速 |
| 多重网格与 FMM Multigrid / FMM | 高频靠光滑子（Jacobi/GS）衰减，低频在粗网格精确消除；FMM 层次低秩压缩远场 | V-Cycle 网格无关 $O(N)$ 收敛因子 $\rho<1$；FMM $O(N)$ 算 $N$-体势 | 2D Poisson 加密 $N=16\to 128$ 时 CG 步数线性涨而 V-Cycle 恒定 |
| 随机化 SVD 与杠杆采样 RandSVD / Leverage Score | 高斯草图 $Y=(AA^T)^q A\Omega$ 正交化投影；Nyström 按列杠杆分数 $\ell_i=\\|V_{i,:}\\|_2^2$ 采样 | 期望 F 误差 $\le (1+\frac{k}{p-1})^{1/2}\sigma_{k+1}$；幂迭代 $q$ 压制缓慢谱衰减 | 高相干稀疏低秩阵上均匀采样严重失真，杠杆采样保持子空间嵌入 |
| 张量分解（CP/Tucker/TT） CP / Tucker / Tensor Train | CP 秩-1 和；Tucker 核张量乘因子阵；TT-SVD 串联三维核张量 | TT-SVD 满足全局截断界 $\\|{\mathcal A}-\widehat{\mathcal A}\\|_F\le\sqrt{\sum_{i=1}^{d-1}\varepsilon_i^2}$ | 打破高维存储 $O(n^d)$ 至 $O(d n r^2)$；CP 最佳低秩逼近未必存在 |

## 第二编：函数逼近论与快速变换（第 5–6 章）




**表 A.2：第二编核心术语与“定义—误差—Python”速查表（第 5–6 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| Chebyshev 逼近与等振荡 Chebyshev / Equioscillation | $T_n(\cos\theta)=\cos(n\theta)$ 首一极小一致范数 $2^{1-n}$；最佳逼近误差至少 $n+2$ 次交错极值 | 解析于 Bernstein 椭圆 $E_\rho$ 时误差 $O(\rho^{-n})$；Lebesgue 常数 $O(\log n)$ | 等距插值出现 Runge 指数发散；$\|x\|$ 多项式仅 $O(1/n)$ 而 AAA 根指数 |
| Gauss 与 Clenshaw–Curtis Gauss / CC Quadrature | 正交多项式零点为节点，Golub–Welsch 由三对角 Jacobi 阵特征分解算权 | $n$ 点 Gauss 达 $2n-1$ 阶代数精度；CC 借 FFT $O(n\log n)$ 达相近指数阶 | 含端点奇性函数应改用 Gauss–Jacobi 或分段自适应求积 |
| 自然三次样条 Natural Cubic Spline | 节点处 $C^2$ 连续且端点 $S''(a)=S''(b)=0$ 的分段三次插值多项式 | 在所有 $H^2$ 插值函数中唯一极小化弯曲能量 $\int_a^b (f'')^2\,\mathrm{d} x$ | $O(h^4)$ 误差且无全局 Runge 振荡；B-样条给出局部紧支稳定基 |
| 多分辨分析与正交小波 MRA / Daubechies Wavelet | 嵌套闭子空间 $V_j\subset V_{j+1}$ 与紧支尺度/小波双尺度滤波方程 | $p$ 阶消失矩压制光滑区系数，FWT 复杂度 $O(N)$ | Daubechies-4 阈值去噪保留阶跃奇点，Fourier 截断产生 Gibbs 振铃 |
| RKHS 与表示定理 RKHS / Representer Theorem | 评价泛函有界之 Hilbert 空间，由正定核 $K$ 唯一确定（Moore–Aronszajn） | 经验风险 + 核范数正则的最优解必落于 $\operatorname{span}\{K(\cdot,x_i)\}_{i=1}^n$ | Barron 空间以 $O(m^{-1/2})$ 克服维数灾难；核岭回归仅解 $n\times n$ 线性系 |
| 压缩感知（NSP / RIP） Compressed Sensing | $\ell_1$ 基追踪精确恢复 $s$-稀疏信号 $\iff$ 测量阵满足零空间性质（NSP） | $\delta_{2s}<\sqrt{2}-1$ 推稳定鲁棒恢复；亚高斯随机阵需 $m=O(s\log(n/s))$ | 高度相干字典下 $\ell_1$ 松弛失效；ADMM 扫描 Donoho–Tanner 相变 |

## 第三编：数值微分方程、高维积分与不确定性量化（第 7–10 章）




**表 A.3：第三编核心术语与“定义—误差—Python”速查表（第 7–10 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| 刚性、A/L-稳定与 DAE Stiffness / A-L-Stability | 稳定域包含左半复平面为 A-稳定，且 $\|R(\infty)\|=0$ 为 L-稳定；Dahlquist 第二障碍阶 $\le 2$ | 隐式 Euler/Radau L-稳定衰减刚性模态；梯形法 A-稳定但非 L-稳定 | 显式 Euler 步长越过 $2/\|\lambda\|$ 刚性发散；高指标 DAE 需降指标或投影 |
| 辛积分器与修正哈密顿量 Symplectic Integrator | 单步流映射保持辛 2-形式 $\mathrm{d} q\wedge\mathrm{d} p$（如 Störmer–Verlet、隐式中点） | 后向误差分析保证指数长时间内精确守恒修正哈密顿量 $\widetilde{H}=H+O(h^2)$ | 开普勒轨道上 RK4 长期能量单调漂移，Verlet 能量有界振荡 |
| 数值 SDE（EM / Milstein） Euler–Maruyama / Milstein | It\^o SDE 离散化；Milstein 补充 $\frac{1}{2}\sigma\sigma'((\Delta W)^2-\Delta t)$ 项 | EM 强阶 $1/2$、弱阶 $1$；Milstein 强阶 $1$，需核验均方稳定步长 | 几何布朗运动实测对数误差斜率区分强路径逼近与弱期望逼近 |
| Lax 等价与 von Neumann Lax–Richtmyer / CFL | 适定线性初值问题中，相容格式收敛 $\iff$ 稳定；Fourier 放大因子 $\|G(\xi)\|\le 1+O(\Delta t)$ | 迎风格式 CFL 条件 $\|\nu\|=\|a\|\Delta t/\Delta x\le 1$ | FTCS 解平流方程无条件不稳定；修正方程揭示数值耗散与频散 |
| 守恒律、熵解与 TVD Conservation Law / TVD | 守恒有限体积更新满足 Lax–Wendroff 弱解定理；Rankine–Hugoniot 决定激波速度 | Godunov 障碍：线性单调格式至多一阶；MUSCL 限制器（minmod）保 TVD | 非守恒离散算错激波速度；Lax–Wendroff 在 Burgers 激波处伪振荡 |
| 有限元、Céa 与 Aubin–Nitsche FEM / Céa / Adjoint | 弱形式 $a(u_h,v_h)=\ell(v_h)$ 满足 Galerkin 正交性与 Céa 准最优界 | P1 有限元 $H^1$ 误差 $O(h)$，经 Aubin–Nitsche 对偶达 $L^2$ 超收敛 $O(h^2)$ | 对流主导无稳定化产生振荡；伴随状态法以 $O(1)$ 次 PDE 求解算全梯度 |
| 方差缩减与 MLMC Variance Reduction / MLMC | 控制变量、重要性采样（IS）与多层伸缩期望 $\mathbb{E}[P_L]=\mathbb{E}[P_0]+\sum\mathbb{E}[P_\ell-P_{\ell-1}]$ | MLMC 复杂度从标准 MC $O(\varepsilon^{-3})$ 降至 $O(\varepsilon^{-2})$ | 高维 IS 权重集中导致有效样本量 ESS 退化 |
| QMC 与数据同化（GP/EnKF） QMC / Koksma–Hlawka / EnKF | 低差异序列（Sobol）积分误差 $\le V_{\mathrm{HK}}(f)D_N^*$；高斯过程后验闭式、EnKF 集合更新 | QMC 近似 $O((\log N)^d/N)$；粒子滤波高维权重退化，EnKF 保持低秩协方差 | `scipy.stats.qmc.Sobol` 对比 MC/MLMC；Lorenz-63 同化实测 |

## 第四编：凸分析、现代优化与序列决策控制（第 11–14 章）




**表 A.4：第四编核心术语与“定义—收敛—Python”速查表（第 11–14 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| Fenchel 对偶与近端算子 Fenchel / Proximal | $f^*(y)=\sup_x(\langle y,x\rangle-f(x))$；闭真凸函数 $f^{**}=f$；Moreau 恒等式 $x=\operatorname{prox}_f(x)+\operatorname{prox}_{f^*}(x)$ | 联系原/对偶次微分 $y\in\partial f(x)\iff x\in\partial f^*(y)$ | $\ell_1$ 范数近端算子即软阈值算子，支撑 ISTA/FISTA 与 ADMM |
| Slater、KKT、SDP 与 TUM KKT / SDP / TUM | Slater 严格可行推强对偶与 KKT 充要；自协调障碍内点法多项式求解；全幺模矩阵顶点整性 | 内点法迭代 $O(\sqrt{\nu}\log(1/\varepsilon))$；Max-Cut SDP 舍入达 $0.878$ 近似 | Slater 失效可致严格对偶间隙；手写路径跟踪 LP 内点法追间隙 |
| 光滑/强凸 GD 与 NAG GD / Nesterov Acceleration | $L$-光滑降阶引理；$\mu$-强凸线性收敛；Nesterov 动量借估计序列/势能函数加速 | 光滑 $O(1/k)\to O(1/k^2)$；强凸 $(1-1/\kappa)^k\to (1-1/\sqrt{\kappa})^k$ | 步长超 $2/L$ 发散；NAG 目标值可出现非单调波纹（需重启技巧） |
| 镜像下降、OCO 与 ADMM Mirror Descent / OCO / ADMM | Bregman 散度 $D_\phi(x,y)$ 匹配非欧几何；ADMM 交替极小化增广 Lagrange | 单纯形熵镜像下降达 $O(\sqrt{T\ln d})$ 遗憾；ADMM 原始/对偶残差趋零 | 病态 Lasso 同台对比 ISTA、FISTA、L-BFGS 与 ADMM |
| PL 条件、SVRG 与外梯度 PL / SVRG / Extragradient | PL 条件 $\frac{1}{2}\\|\nabla f\\|^2\ge\mu(f-f^*)$ 取代凸性；外梯度法前瞻一步修正旋转场 | 非凸 GD $O(1/T)$ 驻点；PL 与 SVRG 线性收敛；扰动 GD 逃离严格鞍点 | 双线性极小极大 $\min_x\max_y x^TAy$ 上同时 GD 螺线发散，外梯度收缩 |
| 黎曼流形优化与贝叶斯优化 Riemannian / BayesOpt | 切空间梯度 $\nabla_{\mathcal{M}}f=\operatorname{Proj}_{T_x\mathcal{M}}(\nabla f)$ 配合回缩 $R_x$；GP 采集函数（UCB/EI） | Stiefel 流形 QR/极分解回缩保持 $X^TX=I$ 至机器精度 $<10^{-14}$ | 欧氏步长直接离开流形；手写 Stiefel 黎曼梯度解 PCA/Brockett |
| LQR、老虎机与强化学习 LQR / Bandits / MDP | 线性二次调节由离散 Riccati 方程闭式反馈；Bellman 算子 $\gamma$-压缩；策略梯度定理 | UCB1 实例遗憾 $O(\sum\frac{\ln T}{\Delta_i})$；EXP3 对抗遗憾 $O(\sqrt{KT\ln K})$ | Baird 死亡三角展示离线+函数逼近+自举可致 TD 发散 |

## 第五编：高维随机、计算推断、最优传输与现代学习理论（第 15–20 章）




**表 A.5：第五编核心术语与“定义—统计界—Python”速查表（第 15–20 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与统计极限 | Python 速查与反例 |
| --- | --- | --- | --- |
| 亚高斯集中与矩阵 Bernstein Sub-Gaussian / Matrix Bern. | MGF 控尾界（Hoeffding/Bernstein/McDiarmid）；Lieb 凹性推矩阵 Bernstein；JL 降维 | JL 保持 $N$ 点距离仅需 $k=O(\varepsilon^{-2}\ln N)$；随机阵算子范数非渐近界 | 重尾分布无指数尾；高维单位立方体体积集中于边角与赤道 |
| Wigner 与 Marchenko–Pastur Semicircle / MP Law | 对称随机阵谱收敛至半圆律 $\frac{1}{2\pi}\sqrt{4-x^2}$；样本协方差谱服从 MP 律 | 矩法由 Catalan 非交叉配对导出半圆律；高维 $d/n\to\gamma$ 特征值展宽 | 样本数不足时样本协方差特征值严重偏离总体真谱 |
| MCMC、Langevin 与 VI MCMC / ULA / MALA / VI | 细致平衡推平稳分布；MALA/HMC 结合梯度与接受步；变分推断极大化 ELBO | 对数 Sobolev（LSI）推连续 Langevin $\mathrm{KL}$ 指数衰减；CAVI 单调不降 | ULA 离散步长留渐近偏差；平均场 VI 低估相关方差且易漏多峰 |
| 最优传输与 Sinkhorn Optimal Transport / Sinkhorn | Kantorovich 松弛与 Brenier 凸势梯度映射；Benamou–Brenier 流体动态公式 | 熵正则 OT 由 Sinkhorn 矩阵缩放依 Hilbert 度量线性收敛 | 熵正则致 $W_\varepsilon(\mu,\mu)>0$，须用 Sinkhorn 散度去偏；对数域防溢出 |
| 反向 SDE 与条件流匹配 Score SDE / CFM | Anderson 时间反演 SDE 依赖得分 $\nabla\log p_t$；概率流 ODE 与 CFM 边际化等价 | CFM 将难算的边际速度回归化为无偏条件速度最小二乘 | 2D 混合分布数值验证对数域 Sinkhorn、CFM 流匹配与反向 OU 采样 |
| 指数族、信息几何与 Lasso Exponential Family / Info Geom | 对数配分 $A(\eta)$ 凸对偶映射自然与均值参数；Fisher–Rao 度规诱导自然梯度 | Cramér–Rao 界；$d\ge 3$ James–Stein 严格占优 MLE；Lasso RE 界 $O(\sigma\sqrt{\frac{s\log d}{n}})$ | 奇异统计模型 Fisher 阵退化；高维线性回归需限制特征值条件 |
| 极小极大下界与泛化理论 Le Cam / Fano / Rademacher | Le Cam 两点、Fano 多假设与 Assouad 超立方体下界；Rademacher、VC/Sauer–Shelah、PAC–Bayes | 高斯均值估计极小极大下界 $\Omega(\sigma^2 d/n)$；一致泛化界 $O(\mathfrak{R}_n+\sqrt{\frac{\ln(1/\delta)}{n}})$ | 过参数化插值网络满足良性过拟合，经典一致收敛界变得空洞 |
| NTK、双下降与神经算子 NTK / Double Descent / FNO | 无限宽惰性区 NTK 冻结成核回归；平均场 Wasserstein 梯度流实现特征学习 | 最小范数插值在 $p/n\to 1$ 处方差发散呈双下降；FNO 谱卷积跨分辨率泛化 | PINN 具高频谱偏置；纯 NumPy 实现随机特征双下降与 1D 迷你 FNO |
