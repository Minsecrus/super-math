# 附录 A 计算数学核心术语中英对照与“定义—误差/收敛—Python”速查词典

本附录按全卷九编结构汇总数值分析、偏微分方程离散、凸与非凸优化、控制与强化学习、高维随机、计算推断、最优传输以及现代学习理论的核心术语。每一行并列同一概念的三重视角：**数学定义与核心定理**给出严格表述或主干等价定理；**误差界与收敛率**指明条件数依赖、逼近阶、迭代速率或极小极大下界；**Python 速查与反例**给出 NumPy / SciPy 对应实现要点或典型失效反例。记号与正文一致：$u=\varepsilon_{\mathrm{mach}}/2$，$\kappa(A)=\|A\|\|A^{-1}\|$，$W_p$ 为 Wasserstein 距离。

## 第一编：误差分析、自动微分与现代数值线性代数（第 1–4 章）




**表 A.1：第一编核心术语速查表之一：误差分析、自动微分与稠密数值线性代数（第 1–2 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| 条件数与后向稳定性 Condition / Backward Stability | $\kappa(f,x)$ 度量输出对输入扰动灵敏度；后向稳定解为扰动输入 $x+\Delta x$ 的精确解 | 前向误差 $\lesssim \kappa(f,x)\,\eta_{\mathrm{back}}$；求和满足 $\gamma_k=ku/(1-ku)$ | Kahan 补偿与二叉求和压制顺序累加；Läuchli 阵上 CGS 失正交 |
| 混合精度迭代精化与区间算术 Mixed-Precision IR / Interval | 三精度 $(u_f,u,u_r)$ 迭代精化及 GMRES-IR 以低精度 LU 作预条件；定向舍入区间算术保包含单调 | 极限前向误差 $O(u+\kappa_\infty u_r)$；GMRES-IR 放宽条件至 $\kappa_\infty u_f<1$；区间 Newton 二次收缩 | `fp16`/`fp32` 分解配合 `fp64` 残差提速；依赖效应可致朴素区间包装过度膨胀 |
| 自动微分（JVP/VJP） Automatic Differentiation | 前向对偶数算 JVP $J_f(x)v$；反向伴随磁带算 VJP $u^T J_f(x)$ | Baur–Strassen 定理：反向求全梯度开销 $\le c\,\mathrm{cost}(f)$ | 点积检验 $\langle Jv,u\rangle=\langle v,J^Tu\rangle$；中心差分步长 $h\approx u^{1/3}$ |
| 隐式层微分 Implicit Differentiation | 由 $F(z^*(\theta),\theta)=0$ 解伴随方程 $(\partial_z F)^T\lambda=-\nabla_z L$ 得 $\nabla_\theta L$ | 与内层迭代步数无关的 $O(1)$ 内存开销 | 提前截断展开产生 $O(q^K)$ 梯度偏差，需近不动点后求解伴随 |
| LU、QR 与 SVD LU / QR / SVD | 部分选主元 $PA=LU$；Householder $A=QR$；$A=U\Sigma V^T$ | Eckart–Young：截断 SVD $A_k$ 在谱与 F 范数下均最优 | 正规方程 $A^TA$ 平方条件数 $\kappa^2$；Wilkinson 多项式与非正规伪谱 |
| 矩阵函数、Sylvester 与 QZ Matrix Functions / Sylvester / QZ | 缩放-平方 Padé 算 $e^A$；Bartels–Stewart 与 Schur–Parlett 解 $AX+XB=C$ 与 $f(A)$；QZ 解广义特征值 $Ax=\lambda Bx$ | 均以正交 Schur/广义 Schur 约化保后向稳定，复杂度 $O(n^3)$ | `scipy.linalg.expm`、`solve_sylvester`、`qz`；奇异 $B$ 下切忌显式求 $B^{-1}A$ |
| Newton 与 LM 非线性求解 Newton / Levenberg–Marquardt | $x_{k+1}=x_k-J(x_k)^{-1}F(x_k)$；阻尼正规方程 $(J^TJ+\mu I)\Delta x=-J^Tr$ | Newton–Kantorovich 局部二次收敛；LM 平滑插值 GN 与最速下降 | 零残差时 Gauss–Newton 二次收敛，大残差病态需 LM 阻尼 |




**表 A.2：第一编核心术语速查表之二：稀疏 Krylov、预条件、随机草图与张量分解（第 3–4 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| 共轭梯度与 GMRES CG / GMRES | SPD 系统在 Krylov 子空间 $\mathcal{K}_k(A,r_0)$ 极小化 $A$-能量范数；GMRES 极小化 $\\|r_k\\|_2$ | CG 误差 $\le 2\bigl(\frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\bigr)^k\\|e_0\\|_A$；精确算术 $n$ 步终止 | 非对称矩阵误用 CG 发散；预条件子 $M^{-1}$ 聚集特征值加速 |
| MINRES、LSQR 与稀疏特征值 MINRES / LSQR / IRAM / LOBPCG | MINRES 借三项 Lanczos 解对称不定系；LSQR 借 Golub–Kahan 双对角化解稀疏最小二乘；IRAM/LOBPCG 求极端特征对 | Krylov 逼近 $f(A)v$ 对 $k-1$ 次多项式精确；LSQR 避免显式构造 $A^TA$ | `scipy.sparse.linalg.minres`、`lsqr`、`eigsh`/`lobpcg`；对称不定阵忌用 CG |
| 循环与 Toeplitz 预条件 Circulant / Toeplitz Precond. | 循环阵由 DFT 对角化 $C=F^*\Lambda F$；Toeplitz 嵌入 $2n$ 阶循环阵配 Strang/Chan 预条件 | 矩阵向量乘 $O(n\log n)$；正定 Wiener 类 Toeplitz 预条件谱聚集于 $1$，步数与 $n$ 无关 | `np.fft.fft` 快速乘；无预条件大尺寸病态 Toeplitz 迭代步数随 $n$ 增长 |
| 多重网格与 FMM Multigrid / FMM | 高频靠光滑子（Jacobi/GS）衰减，低频在粗网格精确消除；FMM 层次低秩压缩远场 | V-Cycle 网格无关 $O(N)$ 收敛因子 $\rho<1$；FMM $O(N)$ 算 $N$-体势 | 2D Poisson 加密 $N=16\to 128$ 时 CG 步数线性涨而 V-Cycle 恒定 |
| 随机化 SVD 与杠杆采样 RandSVD / Leverage Score | 高斯草图 $Y=(AA^T)^q A\Omega$ 正交化投影；Nyström 按列杠杆分数 $\ell_i=\\|V_{i,:}\\|_2^2$ 采样 | 期望 F 误差 $\le (1+\frac{k}{p-1})^{1/2}(\sum_{j>k}\sigma_j^2)^{1/2}$；幂迭代 $q$ 压制缓慢谱衰减 | 高相干稀疏低秩阵上均匀采样严重失真，杠杆采样保持子空间嵌入 |
| Hutch++ 与随机 Kaczmarz Hutch++ / Rand. Kaczmarz | Hutch++ 对低秩投影精确求迹并仅对残差作 Hutchinson 估计；随机 Kaczmarz 按 $\\|a_i\\|_2^2/\\|A\\|_F^2$ 投影 | Hutch++ 将迹估计阵-向乘由 $O(\varepsilon^{-2})$ 降至 $O(\varepsilon^{-1})$；Kaczmarz 期望按 $(1-\kappa_F^{-2})^k$ 指数收敛 | 需 $A\succeq 0$ 保证 Hutch++ 界；高度相干方程按均匀行采样比按范数采样慢得多 |
| 张量分解（CP/Tucker/TT） CP / Tucker / Tensor Train | CP 秩-1 和；Tucker 核张量乘因子阵；TT-SVD 串联三维核张量 | TT-SVD 满足全局截断界 $\\|{\mathcal A}-\widehat{\mathcal A}\\|_F\le\sqrt{\sum_{i=1}^{d-1}\varepsilon_i^2}$ | 打破高维存储 $O(n^d)$ 至 $O(d n r^2)$；CP 最佳低秩逼近未必存在 |

## 第二编：函数逼近论与快速变换（第 5–6 章）




**表 A.3：第二编核心术语与“定义—误差—Python”速查表（第 5–6 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| Chebyshev 逼近与等振荡 Chebyshev / Equioscillation | $T_n(\cos\theta)=\cos(n\theta)$ 首一极小一致范数 $2^{1-n}$；最佳逼近误差至少 $n+2$ 次交错极值 | 解析于 Bernstein 椭圆 $E_\rho$ 时误差 $O(\rho^{-n})$；Lebesgue 常数 $O(\log n)$ | 等距插值出现 Runge 指数发散；$\|x\|$ 多项式仅 $O(1/n)$ 而 AAA 根指数 |
| Gauss 与 Clenshaw–Curtis Gauss / CC Quadrature | 正交多项式零点为节点，Golub–Welsch 由三对角 Jacobi 阵特征分解算权 | $n$ 点 Gauss 达 $2n-1$ 阶代数精度；CC 借 FFT $O(n\log n)$ 达相近指数阶 | 含端点奇性函数应改用 Gauss–Jacobi 或分段自适应求积 |
| 自然三次样条 Natural Cubic Spline | 节点处 $C^2$ 连续且端点 $S''(a)=S''(b)=0$ 的分段三次插值多项式 | 在所有 $H^2$ 插值函数中唯一极小化弯曲能量 $\int_a^b (f'')^2\,\mathrm{d} x$ | $O(h^4)$ 误差且无全局 Runge 振荡；B-样条给出局部紧支稳定基 |
| Smolyak 稀疏网格与 RBF Smolyak / RBF Native Space | Smolyak 组合张量差分 $\Delta_{i_1}\otimes\cdots\otimes\Delta_{i_d}$ 剪枝高阶项；RBF 经条件正定核构造原生空间最小范数插值 | 混合光滑函数点数由 $O(N^d)$ 降至 $O(N(\log N)^{d-1})$；RBF 无网格适应散乱点 | `scipy.interpolate.RBFInterpolator`；平坦核参数 $\varepsilon\to 0$ 致插值阵极度病态 |
| Kolmogorov $n$-宽度 Kolmogorov $n$-Width | $d_n(\mathcal{K};X)=\inf_{\dim V_n=n}\sup_{f\in\mathcal{K}}\inf_{g\in V_n}\\|f-g\\|_X$ 度量线性子空间最优逼近极限 | 紧椭球 $n$-宽度等于第 $n+1$ 半轴；纯平流激波流形 $d_n=\Omega(n^{-1/2})$ | 揭示线性降阶（POD/RBM）在输运主导问题中的根本瓶颈，催生非线性降阶 |
| 多分辨分析与正交小波 MRA / Daubechies Wavelet | 嵌套闭子空间 $V_j\subset V_{j+1}$ 与紧支尺度/小波双尺度滤波方程 | $p$ 阶消失矩压制光滑区系数，FWT 复杂度 $O(N)$ | Daubechies-4 阈值去噪保留阶跃奇点，Fourier 截断产生 Gibbs 振铃 |
| 双正交提升与框架理论 Lifting Scheme / Frames | 提升格式分步“分裂–预测–更新”原地构造双正交小波；框架满足 $A\\|f\\|^2\le\sum\|\langle f,\phi_k\rangle\|^2\le B\\|f\\|^2$ | 整数到整数无损变换；紧框架 $A=B$ 满足典范对偶重建且冗余抗噪误差缩减 $1/A$ | JPEG 2000 采用 CDF 9/7 与 5/3 提升小波；过度冗余增加计算但压制量化噪声 |
| RKHS 与表示定理 RKHS / Representer Theorem | 评价泛函有界之 Hilbert 空间，由正定核 $K$ 唯一确定（Moore–Aronszajn） | 经验风险 + 核范数正则的最优解必落于 $\operatorname{span}\{K(\cdot,x_i)\}_{i=1}^n$ | Barron 空间以 $O(m^{-1/2})$ 克服维数灾难；核岭回归仅解 $n\times n$ 线性系 |
| 压缩感知（NSP / RIP） Compressed Sensing | $\ell_1$ 基追踪精确恢复 $s$-稀疏信号 $\iff$ 测量阵满足零空间性质（NSP） | $\delta_{2s}<\sqrt{2}-1$ 推稳定鲁棒恢复；亚高斯随机阵需 $m=O(s\log(n/s))$ | 高度相干字典下 $\ell_1$ 松弛失效；ADMM 扫描 Donoho–Tanner 相变 |

## 第三编：数值微分方程、高维积分与不确定性量化（第 7–10 章）




**表 A.4：第三编核心术语速查表之一：ODE/SDE 数值积分与双曲守恒律（第 7–8 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| 刚性、A/L-稳定与 DAE Stiffness / A-L-Stability | 稳定域包含左半复平面为 A-稳定，且 $\|R(\infty)\|=0$ 为 L-稳定；Dahlquist 第二障碍阶 $\le 2$ | 隐式 Euler/Radau L-稳定衰减刚性模态；梯形法 A-稳定但非 L-稳定 | 显式 Euler 步长越过 $2/\|\lambda\|$ 刚性发散；高指标 DAE 需降指标或投影 |
| 指数积分、IMEX 与算子分裂 ETD / IMEX / Strang Splitting | ETD 用 $\varphi_k(hL)$ 精确积分线性刚性项；IMEX 隐式处理刚性项、显式处理非刚性项；Strang 对称分裂 $e^{\frac{h}{2}A}e^{hB}e^{\frac{h}{2}A}$ | Lie–Trotter 一阶、Strang 二阶（由 BCH 公式对称复合消去偶数阶）；高阶分裂需含负步长 | `scipy.linalg.expm` 算 $\varphi$-函数；非齐次边界条件易致 ETD/IMEX 阶数降阶 |
| 辛积分器与修正哈密顿量 Symplectic Integrator | 单步流映射保持辛 2-形式 $\mathrm{d} q\wedge\mathrm{d} p$（如 Störmer–Verlet、隐式中点） | 后向误差分析保证指数长时间内精确守恒修正哈密顿量 $\widetilde{H}=H+O(h^2)$ | 开普勒轨道上 RK4 长期能量单调漂移，Verlet 能量有界振荡 |
| 数值 SDE（EM / Milstein） Euler–Maruyama / Milstein | It\^o SDE 离散化；Milstein 补充 $\frac{1}{2}\sigma\sigma'((\Delta W)^2-\Delta t)$ 项 | EM 强阶 $1/2$、弱阶 $1$；Milstein 强阶 $1$，需核验均方稳定步长 | 几何布朗运动实测对数误差斜率区分强路径逼近与弱期望逼近 |
| Lax 等价与 von Neumann Lax–Richtmyer / CFL | 适定线性初值问题中，相容格式收敛 $\iff$ 稳定；Fourier 放大因子 $\|G(\xi)\|\le 1+O(\Delta t)$ | 迎风格式 CFL 条件 $\|\nu\|=\|a\|\Delta t/\Delta x\le 1$ | FTCS 解平流方程无条件不稳定；修正方程揭示数值耗散与频散 |
| 守恒律、熵解与 TVD Conservation Law / TVD | 守恒有限体积更新满足 Lax–Wendroff 弱解定理；Rankine–Hugoniot 决定激波速度 | Godunov 障碍：线性单调格式至多一阶；MUSCL 限制器（minmod）保 TVD | 非守恒离散算错激波速度；Lax–Wendroff 在 Burgers 激波处伪振荡 |
| 近似 Riemann 与 WENO Roe / HLLC / WENO | Roe 线性化矩阵精确分辨单波；HLL/HLLC 以波速估计保正性并恢复接触间断；WENO5 按光滑度指示子非线性凸组合三模板 | WENO5 光滑区达五阶精度，激波附近自动切至无振荡子模板 | 跨音速稀疏波处 Roe 需 Harten 熵修正防膨胀激波；HLL 过度涂抹接触波 |




**表 A.5：第三编核心术语速查表之二：有限元、反问题、高维积分与数据同化（第 9–10 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| 有限元、Céa 与 Aubin–Nitsche FEM / Céa / Adjoint | 弱形式 $a(u_h,v_h)=\ell(v_h)$ 满足 Galerkin 正交性与 Céa 准最优界 | P1 有限元 $H^1$ 误差 $O(h)$，经 Aubin–Nitsche 对偶达 $L^2$ 超收敛 $O(h^2)$ | 对流主导无稳定化产生振荡；伴随状态法以 $O(1)$ 次 PDE 求解算全梯度 |
| 混合有限元、LBB 与 FEEC Mixed FEM / LBB / FEEC | 鞍点系统稳定性由核上强制性与离散 LBB（Inf-Sup）条件充要保证（Brezzi 定理）；FEEC 构造交换离散 de Rham 子复形 | 满足 LBB 时速度与压强均达准最优阶；FEEC 消除电磁 Maxwell 伪特征模态 | Stokes 问题中同阶 $\mathbb{P}_1$–$\mathbb{P}_1$（或 $\mathbb{Q}_1$–$\mathbb{Q}_1$）违背 LBB 出现棋盘压强伪振荡，须用 Taylor–Hood $\mathbb{P}_2$–$\mathbb{P}_1$ |
| 模型降阶与数值均匀化 POD / RBM / Homogenization | POD 对快照 SVD 提取最优正交基；RBM 借后验界贪心选基；MsFEM 在粗单元内求解局部胞元问题捕获微观振荡 | RBM 误差受 Kolmogorov $n$-宽度控制；MsFEM 避免尺度共振误差 $O(\varepsilon/H)$ | 粗网格标准 FEM 在高频周期系数上完全失真，过采样 MsFEM 消除边界层误差 |
| Radon 层析与函数空间 pCN Radon FBP / Bayesian pCN | Fourier 切片定理 $\widehat{(\mathcal{R}f)}(\theta,\sigma)=\widehat{f}(\sigma\omega)$（$\omega=(\cos\theta,\sin\theta)^T$）导出滤波反投影（FBP）；函数空间 pCN 提议保高斯先验测度 | Radon 反演为 $1/2$ 阶轻度不适定（净效应按 $\|\sigma\|^{1/2}$ 放大高频噪声）；pCN 接受率与网格维数 $N$ 无关 | 标准随机游走 MH 随网格加密接受率塌缩至 $0$，pCN 保持网格无关混合 |
| 方差缩减与 MLMC Variance Reduction / MLMC | 控制变量、重要性采样（IS）与多层伸缩期望 $\mathbb{E}[P_L]=\mathbb{E}[P_0]+\sum\mathbb{E}[P_\ell-P_{\ell-1}]$ | MLMC 复杂度从标准 MC $O(\varepsilon^{-3})$ 降至 $O(\varepsilon^{-2})$ | 高维 IS 权重集中导致有效样本量 ESS 退化 |
| QMC 与集合数据同化 QMC / Koksma–Hlawka / EnKF | 低差异序列（Sobol）积分误差 $\le V_{\mathrm{HK}}(f)D_N^*$；高斯过程后验闭式、EnKF 集合更新 | QMC 近似 $O((\log N)^d/N)$；粒子滤波高维权重退化，EnKF 保持低秩协方差 | `scipy.stats.qmc.Sobol` 对比 MC/MLMC；Lorenz-63 同化实测 |
| 变分数据同化（3D/4D-Var） 3D-Var / 4D-Var Adjoint | 3D-Var 静态极小化背景与观测二次泛函；4D-Var 纳入时间窗口动力学约束并借切线性/伴随方程回扫求初值梯度 | 线性高斯情形下 3D-Var 精确等价于单步 Kalman 更新，4D-Var 窗口末态等价于 Kalman 滤波 | 混沌系统同化窗口过长引发多极小与伴随指数放大，须用弱约束或增广分段 |

## 第四编：凸分析、现代优化与序列决策控制（第 11–14 章）




**表 A.6：第四编核心术语速查表之一：凸对偶、锥/整数规划与一阶/分裂优化（第 11–12 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| Fenchel 对偶与近端算子 Fenchel / Proximal | $f^*(y)=\sup_x(\langle y,x\rangle-f(x))$；闭真凸函数 $f^{**}=f$；Moreau 恒等式 $x=\operatorname{prox}_f(x)+\operatorname{prox}_{f^*}(x)$ | 联系原/对偶次微分 $y\in\partial f(x)\iff x\in\partial f^*(y)$ | $\ell_1$ 范数近端算子即软阈值算子，支撑 ISTA/FISTA 与 ADMM |
| Slater、KKT、SDP 与 TUM KKT / SDP / TUM | Slater 严格可行推强对偶与 KKT 充要；自协调障碍内点法多项式求解；全幺模矩阵顶点整性 | 内点法迭代 $O(\sqrt{\nu}\log(1/\varepsilon))$；Max-Cut SDP 舍入达 $0.878$ 近似 | Slater 失效可致严格对偶间隙；手写路径跟踪 LP 内点法追间隙 |
| SOCP、Benders 与列生成 SOCP / Benders / Column Gen. | 二阶锥自对偶统一鲁棒 LP 与二次约束；Benders 投影复杂变量生成最优/可行割；Dantzig–Wolfe 借定价子问题动态生列 | SOCP 内点法多项式迭代 $O(\sqrt{m}\log(1/\varepsilon))$；分解算法在结构稀疏大规模 MILP 上指数降维 | 仅含非凸子问题时经典 Benders 割失真；切割下料问题列生成直接控约化成本 |
| 光滑/强凸 GD 与 NAG GD / Nesterov Acceleration | $L$-光滑降阶引理；$\mu$-强凸线性收敛；Nesterov 动量借估计序列/势能函数加速 | 光滑 $O(1/k)\to O(1/k^2)$；强凸 $(1-1/\kappa)^k\to (1-1/\sqrt{\kappa})^k$ | 步长超 $2/L$ 发散；NAG 目标值可出现非单调波纹（需重启技巧） |
| 坐标下降与 Frank–Wolfe Coord. Descent / Frank–Wolfe | 坐标下降逐块按光滑常数 $L_i$ 更新；Frank–Wolfe 以线性极小化预言机（LMO）替代昂贵欧氏投影 | 随机 CD 期望 $O(\sum L_i/k)$；FW 光滑凸达 $O(LD^2/k)$ 且保持 $k$-稀疏凸组合 | Lasso 坐标下降软阈值闭式极快；核范数球上 FW 每步仅需一次顶奇异向量 |
| 镜像下降、OCO 与 ADMM Mirror Descent / OCO / ADMM | Bregman 散度 $D_\phi(x,y)$ 匹配非欧几何；ADMM 交替极小化增广 Lagrange | 单纯形熵镜像下降达 $O(\sqrt{T\ln d})$ 遗憾；ADMM 原始/对偶残差趋零 | 病态 Lasso 同台对比 ISTA、FISTA、L-BFGS 与 ADMM |
| 单调算子、DR 与 PDHG Douglas–Rachford / PDHG | 极大单调算子预解式 $J_{\gamma A}=(I+\gamma A)^{-1}$ 强非扩张；DR 反射迭代；Chambolle–Pock PDHG 求解 $\min_x f(x)+g(Kx)$ | 步长满足 $\tau\sigma\\|K\\|_2^2<1$ 时 PDHG 遍历原始–对偶间隙 $O(1/k)$，无需对 $K$ 求逆 | 全变分图像去噪中 PDHG 仅需显式算子乘 $K,K^T$ 与简单近端映射 |




**表 A.7：第四编核心术语速查表之二：非凸约束、控制理论与强化学习（第 13–14 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与收敛率 | Python 速查与反例 |
| --- | --- | --- | --- |
| PL 条件、SVRG 与外梯度 PL / SVRG / Extragradient | PL 条件 $\frac{1}{2}\\|\nabla f\\|^2\ge\mu(f-f^*)$ 取代凸性；外梯度法前瞻一步修正旋转场 | 非凸 GD $O(1/T)$ 驻点；PL 与 SVRG 线性收敛；扰动 GD 逃离严格鞍点 | 双线性极小极大 $\min_x\max_y x^TAy$ 上同时 GD 螺线发散，外梯度收缩 |
| SQP、LICQ 与 Clarke 次微分 SQP / LICQ / Clarke Subdiff. | LICQ/MFCQ 保证 KKT 乘子存在唯一/有界；SQP 逐步求解二次近似子问题；Clarke 广义次微分刻画局部 Lipschitz 非光滑驻点 | LICQ + 二阶充分条件下 SQP 局部二次收敛；弱凸 Moreau 包络随机次梯度达 $O(\varepsilon^{-4})$ | `scipy.optimize.minimize(..., method='SLSQP')`；不满足 MFCQ 可致 KKT 无解 |
| Wasserstein-DRO、双层与 Pareto W-DRO / Bilevel / Pareto | Wasserstein 球最坏期望对偶化为 Lipschitz / 对偶范数正则；双层优化借隐函数求超梯度；多目标非支配集构成 Pareto 前沿 | $1$-Wasserstein DRO 等价经验风险加范数正则；正权重标量化仅覆盖凸 Pareto 前沿 | 非凸 Pareto 前沿凹段无法由线性加权求得，须改用 $\varepsilon$-约束或切比雪夫标量化 |
| 黎曼流形优化与贝叶斯优化 Riemannian / BayesOpt | 切空间梯度 $\nabla_{\mathcal{M}}f=\operatorname{Proj}_{T_x\mathcal{M}}(\nabla f)$ 配合回缩 $R_x$；GP 采集函数（UCB/EI） | Stiefel 流形 QR/极分解回缩保持 $X^TX=I$ 至机器精度 $<10^{-14}$ | 欧氏步长直接离开流形；手写 Stiefel 黎曼梯度解 PCA/Brockett |
| LQR、老虎机与强化学习 LQR / Bandits / MDP | 线性二次调节由离散 Riccati 方程闭式反馈；Bellman 算子 $\gamma$-压缩；策略梯度定理 | UCB1 实例遗憾 $O(\sum\frac{\ln T}{\Delta_i})$；EXP3 对抗遗憾 $O(\sqrt{KT\ln K})$ | Baird 死亡三角展示离线+函数逼近+自举可致 TD 发散 |
| 可控性 PBH 与 $H_\infty$/Nyquist Controllability / PBH / $H_\infty$ | Kalman 秩判据与 PBH 谱检验判定可控/可观性并推极点任意配置；Nyquist 与小增益定理 $\gamma_1\gamma_2<1$ 刻画频域鲁棒稳定 | 有界实引理将 $\\|G\\|_\infty<\gamma$ 等价转为代数 Riccati / LMI 凸可行性 | 不可控不稳定模态无法经任何状态反馈镇定；$H_\infty$ 控最坏扰动增益而 $H_2$ 控白噪声能量 |
| 离散卡尔曼滤波与 LQG 分离 Discrete Kalman / LQG | 线性高斯状态空间最小均方最优递推估计；LQG 分离原理表明最优控制 $=$ LQR 反馈作用于 Kalman 状态估计 | 稳态协方差满足对偶滤波 Riccati 方程；分离原理使控制器与观测器可独立设计 | EKF 线性化在强非线性处发散；LQG 不自动具备 LQR 的 $60^\circ$ 相位裕度（Doyle 反例） |
| TD/Q-Learning 与 TRPO/PPO TD / Q-Learning / TRPO / PPO | Robbins–Monro 条件确保表格 Q-Learning 与在策略线性 TD(0) 几乎必然收敛；性能差引理导引 KL 信赖域 TRPO 与截断代理 PPO | 步长满足 $\sum\alpha_t=\infty,\ \sum\alpha_t^2<\infty$；TRPO 单调策略改进，PPO 以一阶截断近似 KL 约束 | 离策略 + 线性函数逼近 + 自举构成死亡三角；PPO 截断比 $\varepsilon$ 过大破坏信赖域单调性 |

## 第五编：高维随机、计算推断、最优传输与现代学习理论（第 15–20 章）




**表 A.8：第五编核心术语速查表之一：高维随机矩阵、采样与概率图统计物理（第 15–16 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与统计极限 | Python 速查与反例 |
| --- | --- | --- | --- |
| 亚高斯集中与矩阵 Bernstein Sub-Gaussian / Matrix Bern. | MGF 控尾界（Hoeffding/Bernstein/McDiarmid）；Lieb 凹性推矩阵 Bernstein；JL 降维 | JL 保持 $N$ 点距离仅需 $k=O(\varepsilon^{-2}\ln N)$；随机阵算子范数非渐近界 | 重尾分布无指数尾；高维单位立方体体积集中于边角与赤道 |
| Wigner 与 Marchenko–Pastur Semicircle / MP Law | 对称随机阵谱收敛至半圆律 $\frac{1}{2\pi}\sqrt{4-x^2}$；样本协方差谱服从 MP 律 | 矩法由 Catalan 非交叉配对导出半圆律；高维 $d/n\to c$ 特征值展宽 | 样本数不足时样本协方差特征值严重偏离总体真谱 |
| Stieltjes、BBP 与 TW 边缘 Stieltjes / BBP / Tracy–Widom | Stieltjes 变换 $m_\mu(z)=\int(x-z)^{-1}\mathrm{d}\mu$ 经反演定谱密；BBP 刻画尖峰协方差离群阈值 $\theta>\sqrt{c}$（总体特征值 $\ell_1>1+\sqrt{c}$）；最大特征值经 $d^{2/3}$ 或 $n^{2/3}$ 缩放收敛至 Tracy–Widom 律 | 低于 BBP 阈值 $\theta\le\sqrt{c}$ 时尖峰完全淹没于 MP 噪声体谱，特征向量与真信号正交 | 高维 PCA 主特征值显著高估真方差；四阶矩下边缘涨落具普适 TW 尺度 $O(n^{-2/3})$ |
| 自由概率与 $R$-变换 Free Probability / $R$-Transform | 非交换概率空间中 Voiculescu 自由独立性刻画渐近独立随机矩阵；Cauchy 逆导出 $R$-变换 $R_{\mu\boxplus\nu}=R_\mu+R_\nu$ | 自由加性卷积线性化随机矩阵和的极限谱，自由累积量对应非交叉划分 | 经典独立对应对数特征函数相加，而大型独立随机阵之和服从自由卷积而非经典卷积 |
| MCMC、Langevin 与 VI MCMC / ULA / MALA / VI | 细致平衡推平稳分布；MALA/HMC 结合梯度与接受步；变分推断极大化 ELBO | 对数 Sobolev（LSI）推连续 Langevin $\mathrm{KL}$ 指数衰减；CAVI 单调不降 | ULA 离散步长留渐近偏差；平均场 VI 低估相关方差且易漏多峰 |
| Gibbs、NUTS 与 SVGD 采样 Gibbs / NUTS / SVGD | Gibbs 沿精确全条件无拒绝扫描；NUTS 借递归二叉树与回转判据自动定 HMC 积分步数；SVGD 用 Stein 核排斥驱动确定性粒子流 | 切片与 NUTS 免人工调路径长；SVGD 在 RKHS 中沿 KL 最速下降方向演化 | 强相关多峰下 Gibbs 混合极慢；有限粒子 SVGD 存在方差低估偏差 |
| 概率图与 Hammersley–Clifford PGM / Hammersley–Clifford | 有向贝叶斯网按 DAG 因子分解；无向 MRF 严格正分布满足 Markov 性 $\iff$ 极大团 Gibbs 势能分解（HC 定理） | 团势能分解化全局联合概率为局部因子乘积，支撑分布式消息传递 | 含零概率硬约束时 Hammersley–Clifford 充要性可失效（Moussouris 反例） |
| BP/Bethe、Ising 与 AMP BP–Bethe / Ising / AMP | 和-积 BP 树上精确，含环不动点等价 Bethe 自由能驻点；Ising 展示铁磁相变与电导瓶颈；AMP 借 Onsager 反应项消除迭代相关 | 2D Ising $\beta>\beta_c$ 时电导 $e^{-\Omega(\sqrt{n})}$ 致指数慢混合；AMP 均方误差精确服从一维状态演化 | 略去 Onsager 项退化为 ISTA 破坏高斯解耦；环图强耦合下有环 BP 可振荡不收敛 |




**表 A.9：第五编核心术语速查表之二：最优传输、生成动力学与现代统计因果推断（第 17–18 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与统计极限 | Python 速查与反例 |
| --- | --- | --- | --- |
| 最优传输与 Sinkhorn Optimal Transport / Sinkhorn | Kantorovich 松弛与 Brenier 凸势梯度映射；Benamou–Brenier 流体动态公式 | 熵正则 OT 由 Sinkhorn 矩阵缩放依 Hilbert 度量线性收敛 | 熵正则致 $W_\varepsilon(\mu,\mu)>0$，须用 Sinkhorn 散度去偏；对数域防溢出 |
| 反向 SDE 与条件流匹配 Score SDE / CFM | Anderson 时间反演 SDE 依赖得分 $\nabla\log p_t$；概率流 ODE 与 CFM 边际化等价 | CFM 将难算的边际速度回归化为无偏条件速度最小二乘 | 2D 混合分布数值验证对数域 Sinkhorn、CFM 流匹配与反向 OU 采样 |
| 随机插值与 Schrödinger 桥 Stoch. Interpolants / SB–IPF | 随机插值 $x_t=I_t(x_0,x_1)+\gamma(t)z$ 统一流匹配与扩散 SDE；Schrödinger 桥极小化路径相对熵，动静等价熵正则 OT | IPF（Sinkhorn 路径版）交替投影两边缘，满足熵投影全局收敛 | 相比直线流匹配，Schrödinger 桥自动寻找动力学最小弯折传输路径 |
| 指数族、信息几何与 Lasso Exponential Family / Info Geom | 对数配分 $A(\theta)$ 凸对偶映射自然与均值参数；Fisher–Rao 度规诱导自然梯度 | Cramér–Rao 界；$d\ge 3$ James–Stein 严格占优 MLE；Lasso RE 界 $O(\sigma\sqrt{\frac{s\log d}{n}})$ | 奇异统计模型 Fisher 阵退化；高维线性回归需限制特征值条件 |
| UMVUE 与 Neyman–Pearson UMVUE / Neyman–Pearson | Rao–Blackwell 条件期望降方差，Lehmann–Scheffé 由完备充分统计量唯一定 UMVUE；NP 引理证似然比检验为简单假设最优势检验 | UMVUE 达到一致最小方差（未必紧贴 Cramér–Rao 下界）；单调似然比族推 UMP 检验 | 非完备充分统计量不能保证唯一 UMVUE；双侧检验一般不存在 UMP 检验 |
| 三大渐近检验、BLUE 与 GLM LRT–Wald–Score / GLM | Wilks 似然比、Wald 与 Rao 得分检验局部渐近等价于 $\chi^2_r$；Gauss–Markov 证 OLS 为 BLUE；GLM 经典范连接与 IRLS 求解 | GLM 典范连接使对数似然全局凹且 IRLS 与 Newton–Raphson 重合 | 非正态重尾噪声下 OLS 虽仍为 BLUE 却远逊于稳健 M-估计；Wald 检验不具重参数化不变性 |
| 自助法、保形预测与 FDR–BH Bootstrap / Conformal / FDR | Bootstrap/Jackknife 非参数估计抽样方差；分裂保形预测借可交换性构造区间；BH 过程排序 $p$-值控制错误发现率 | 分裂保形具精确有限样本无分布覆盖 $\ge 1-\alpha$；独立或 PRDS 下 BH 严格控 $\mathrm{FDR}\le q$ | 极值统计量上朴素 Bootstrap 失效；分布漂移破坏保形预测可交换性前提 |
| 因果推断（SCM、AIPW 与 DML） SCM / $do$-Calculus / AIPW / DML | Pearl SCM 借 $d$-分离与 $do$-演算（后门/前门）判定可识别性；Rubin 潜在结果借倾向得分与双重稳健 AIPW / 正交得分 DML 估计 ATE | AIPW 仅需倾向或结果模型其一正确即一致；DML 交叉拟合使核/树干扰估计达 $\sqrt{n}$-渐近正态 | 对碰撞节点（collider）条件化会引入虚假相关；弱工具变量导致 2SLS 严重偏倚 |
| 时序、生存、BvM 与稳健极值 Time Series / Survival / BvM / EVT | ARMA 谱密度与 Kriging；Kaplan–Meier 与 Cox 部分似然；Bernstein–von Mises 后验渐近正态与 Dirichlet 过程；MoM 与极值 GEV | 均值中位数（MoM）仅需有限方差即达亚高斯尾界；FTG 定理将极大值域归类为三族 | 忽略右删失直接删样本严重低估生存率；高维或非正则模型中 BvM 定理可失效 |




**表 A.10：第五编核心术语速查表之三：极小极大、经验过程与现代深度学习理论（第 19–20 章）**


| 术语（中文 / English） | 数学定义与核心定理 | 误差界与统计极限 | Python 速查与反例 |
| --- | --- | --- | --- |
| 极小极大下界与泛化理论 Le Cam / Fano / Rademacher | Le Cam 两点、Fano 多假设与 Assouad 超立方体下界；Rademacher、VC/Sauer–Shelah、PAC–Bayes | 高斯均值估计极小极大下界 $\Omega(\sigma^2 d/n)$；一致泛化界 $O(\mathfrak{R}_n+\sqrt{\frac{\ln(1/\delta)}{n}})$ | 过参数化插值网络满足良性过拟合，经典一致收敛界变得空洞 |
| 非参数极小极大与低次硬度 Nonparam. Minimax / Low-Degree | Hölder/Sobolev 光滑类上核密度与局部多项式权衡偏差–方差；低次多项式似然比投影刻画植入团/稀疏 PCA 计算–统计间隙 | $d$ 维 $\beta$-光滑类极小极大率 $\Theta(n^{-2\beta/(2\beta+d)})$；统计可行与多项式可解间存在相变间隙 | 高维 $d$ 增大使非参数速率指数恶化（维数灾难），需低维流形或稀疏结构假设 |
| Dudley 链化与局部复杂度 Dudley / Donsker / Local Rad. | Dudley 多尺度链化用覆盖数熵积分控经验过程上确界；Donsker 类推弱收敛至高斯过程；局部 Rademacher 聚焦低方差子集 | 熵积分收敛推 Donsker 性；结合 Bernstein 条件，局部复杂度将慢率 $O(n^{-1/2})$ 提升至快率 $O(1/n)$ | 单尺度 $\varepsilon$-网损失对数因子或发散，必须多尺度链化积分控制精细几何 |
| 算法一致稳定性 Algorithmic Stability | 单样本替换致损失变化 $\le\beta_n$（Bousquet–Elisseeff 一致稳定性）直接推出泛化误差界，摆脱假设类一致收敛 | $L$-光滑凸目标上 $T$ 步 SGD 稳定性 $\beta_n=O(T\eta/n)$；岭回归 $\beta_n=O(1/(\lambda n))$ | 即使模型容量极大，正则化或早停赋予的稳定性仍能解释良好泛化 |
| 通用逼近与深度分离 UAT / Depth Separation | Cybenko–Hornik 证单隐层非多项式激活网络在紧集上稠密逼近连续函数；深度分离构造深层复合函数需浅层指数级宽度 | 深层 $O(k)$ 节点 ReLU 锯齿（或三层 $\mathrm{poly}(d)$ 径向函数），单隐层逼近分别需 $\Omega(2^k)$ 或 $\exp(\Omega(d))$ 宽度 | 通用逼近仅保证存在性而不给出参数效率或可优化性，深度决定表征效率 |
| NTK、双下降与神经算子 NTK / Double Descent / FNO | 无限宽惰性区 NTK 冻结成核回归；平均场 Wasserstein 梯度流实现特征学习 | 最小范数插值在 $p/n\to 1$ 处方差发散呈双下降；FNO 谱卷积跨分辨率泛化 | PINN 具高频谱偏置；纯 NumPy 实现随机特征双下降与 1D 迷你 FNO |
| Adam、稳定性边缘与标度律 Adam / EoS / Scaling Laws | Adam 借二阶矩预条件适应各向异性曲率（$\beta_1=\beta_2=0$ 退化为 SignGD）；GD 在全批训练中锐度 $\lambda_{\max}$ 悬停于 $2/\eta$ 附近（EoS）；核谱幂律推导神经标度律 | 算力最优分配呈幂律 $L\propto C^{-\alpha}$；EoS 靠三次项自稳定抑制发散 | 存在凸在线反例令原版 Adam 不收敛（须 AMSGrad 或增大 $\beta_2$）；经典 $L$-光滑下降引理在 EoS 区失效 |
| Transformer 与 GNN–WL Rank Collapse / ICL / GNN–WL | 自注意力视为球面相互作用粒子流，纯多层无残差致双指数秩坍缩；线性注意力前向实现上下文隐式梯度下降（ICL）；MPNN 表达力等价 $1$-WL 颜色细化 | 残差连接与 LayerNorm 抑制秩坍缩；GIN 达 $1$-WL 上界，区分非同构正则图需 $k$-WL（$k\ge 3$） | 纯 MPNN 无法区分 $C_6$ 与 $2K_3$ 两个 2-正则图，也无法计数一般子图三角形 |
