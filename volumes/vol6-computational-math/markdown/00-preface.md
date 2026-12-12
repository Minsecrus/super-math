# 前言

{}

 {}

>
    计算数学将连续分析、几何结构与概率测度翻译为有限精度、有限算力下可定量认证的数值引擎：从浮点舍入与后向稳定出发，经由条件数、逼近阶、守恒通量、对偶间隙与样本复杂度，回答“残差极小是否意味着解准确、迭代以何速率收敛、采样与学习能否突破维数灾难”。本卷沿“**误差与数值线代 $\to$ 函数逼近与稀疏变换 $\to$ 微分方程与高维积分 $\to$ 凸/非凸优化与控制 $\to$ 高维概率、传输与现代学习**”组织五编 20 章，综合 37 部开放获取原著，每章均配自包含可运行的 Python（NumPy / SciPy）数值镜像。作为《超级数学》第六卷，本书向下汇通前五卷的泛函、Sobolev、流形、辛几何与谱图工具；全部原典出处与跨卷接口集中于附录 B。

### 一、原著蓝本与结构骨架

- **误差、自动微分与数值线代（第 1–4 章）**：综合 **Blondel–Roulet**（可微编程）、**Baydin et al.**（AD 综述）、**Yousef Saad**（稀疏迭代法）、**Xu–Zikatanov**（代数多重网格）、**Martinsson–Tropp**（RandNLA）与 **Kolda–Bader**（张量分解）。
- **函数逼近与稀疏变换（第 5–6 章）**：依托 **Lloyd N. Trefethen**（逼近理论）、**Francis Bach**（RKHS 与 Barron 空间）、**Boyd–Vandenberghe** 与 **Roman Vershynin**（压缩感知）。
- **数值 PDE、积分与 UQ（第 7–10 章）**：融合 **Langtangen–Linge**（有限差分）、**Endre Süli** 与 **Logg et al.**（有限元与 FEniCS）、**Art B. Owen**（MC 与 QMC）、**Michael B. Giles**（MLMC）、**Särkkä–Svensson**（贝叶斯滤波）与 **Rasmussen–Williams**（高斯过程）。
- **优化与序列决策（第 11–14 章）**：以 **Boyd–Vandenberghe**、**Boyd et al.**（ADMM）、**Sébastien Bubeck**、**Elad Hazan**（在线凸优化）、**Garrigos–Gower**（SGD）、**Nicolas Boumal**（流形优化）、**Lattimore–Szepesv\'ari**（多臂老虎机）与 **Sutton–Barto**（强化学习）为主干。
- **高维随机、传输与学习（第 15–20 章）**：综合 **Vershynin**、**Tropp**、**Terence Tao**（随机矩阵）、**Levin–Peres**、**Sinho Chewi**（对数凹采样）、**Blei et al.**（变分推断）、**Peyré–Cuturi**（计算最优传输）、**Yang Song**/**Yaron Lipman**（扩散与流匹配）、**John Duchi**、**Shalev-Shwartz–Ben-David** 与 **Roberts–Yaida–Hanin**（深度学习理论）。

### 二、四色卡片与每章结构

1. **墨绿卡片（直观动机卡）**：从经典病态算例、刚性振荡或采样失真出发，引出后续误差界与算法架构。
2. **藏青卡片（定义、定理与证明）**：主干误差界、收敛率与下界给出完整证明；篇幅浩繁者精确陈述并标明证明要点。
3. **灰底卡片（Python 数值与仿真镜像）**：纯 NumPy / SciPy 从零自包含实现算法核心，附不变量断言与实测输出表（工业界 `JAX`/`FEniCS`/`CVXPY` 于正文客观对照）。
4. **琥珀卡片（数值陷阱与反例诊断）**：剖析失正交、Runge 振荡、激波伪解、Slater 失效、ULA 偏差与频谱偏置。
5. **藏靛卡片（多维视角与跨卷贯通）**：显式贯通数值稳定、变分对偶、几何结构与信息论统计界。
6. **分层习题与全解**：每章 6 题（**[基础]** 、**[进阶]** 、**[挑战]** 、**[编程]** ），完整解答独立成册《**超级计算数学·习题全解**》。

### 三、记号与约定

- **浮点与矩阵**：$\operatorname{fl}(\cdot)$ 表 IEEE 754 双精度舍入，单位舍入误差 $u=\varepsilon_{\mathrm{mach}}/2=2^{-53}$；矩阵条件数 $\kappa(A)=\|A\|\|A^{-1}\|$，核与值域记为 $\operatorname{null}(A), \operatorname{range}(A)$，向量张成写 $\operatorname{span}$。
- **微分与凸分析**：梯度 $\nabla f$、Hessian $\nabla^2 f$、散度 $\operatorname{div}$、微分 $\mathrm{d}$；凸函数次微分 $\partial f$、Fenchel 共轭 $f^*$、近端算子 $\operatorname{prox}_{\gamma f}$、凸集欧氏投影 $\operatorname{Proj}_C$、在线遗憾 $\operatorname{Regret}_T$。
- **概率、散度与传输**：$\mathbb{P}, \mathbb{E}, \operatorname{Var}, \operatorname{Cov}$ 表概率与矩，$\operatorname{Law}(X)$ 表分布；$\mathrm{KL}(\mu\|\nu)$、$\mathrm{TV}(\mu,\nu)$、$W_p(\mu,\nu)$ 分别为相对熵、总变差与 $p$-Wasserstein 距离；本卷 $\ln$ 与未标底的 $\log$ 均指自然对数（以区别于卷五中以 $2$ 为底的 $\log$）。
- **高维概率与学习理论**：Rademacher 复杂度记为 $\mathfrak{R}_n(\mathcal{F})$，VC 维记为 $\operatorname{VC}(\mathcal{H})$；第 15 章以矩母函数 $\mathrm{SG}(\sigma^2)$、$\mathrm{SE}(\nu^2,\alpha)$ 刻画亚高斯与次指数变量（与 Orlicz 范数 $\|X\|_{\psi_2}, \|X\|_{\psi_1}$ 等价）。
- **跨卷调用**：调用前五卷结论时正文径记“卷二·第 $X$ 章”“卷四·第 $Y$ 章”等，具体接口矩阵见附录 B。

### 四、贯穿全卷的四大试水标本



| **标本** | **数学骨架** | **标志性现象** |
| --- | --- | --- |
| 病态阵与 2D Poisson | Läuchli 阵、Hilbert 阵与离散 $-\Delta_h$ | 失正交与 $\kappa^2$ 放大、CG 切比雪夫界与 V-Cycle 网格无关收敛 |
| Burgers 与椭圆/热方程 | 1D 守恒律与 $H^1_0$ 弱变分问题 | 激波熵解与 TVD 限制、Céa/Aubin–Nitsche 阶、热反演伴随正则 |
| Lasso、SDP 与双线性博弈 | 非光滑复合凸、半定锥与极小极大 | ISTA/FISTA/ADMM 加速、Max-Cut 舍入、同时 GD 发散 vs 外梯度收缩 |
| 高维高斯与双峰混合 | 各向异性协方差、对数凹与多峰核 | Wigner/MP 谱、MALA/HMC 混合、Sinkhorn 与 CFM 流匹配、双下降峰 |

### 五、版式与跨卷输出

  本卷同步输出 **LaTeX 双栏/单栏矢量 PDF** 与 **Markdown 电子书**，全卷 40 段 Python 数值镜像均通过固定随机种子离线实跑验证，构成《超级数学》六卷体系从抽象结构通向科学计算与现代智能的收官之作。

 {}

### 三套推荐阅读路线



| **读者定位** | **推荐路径** | **核心收获** |
| --- | --- | --- |
| 科学计算与数值 PDE | 第 1–3、5 章 $\to$ 第 7–10 章 | 浮点稳定与 AD、Krylov 与多重网格、Chebyshev/Gauss、辛积分、FVM/FEM/伴随与 MLMC |
| 现代优化与控制 | 第 1–2、4 章 $\to$ 第 11–14 章 | 自动微分、随机线代、Fenchel/KKT/SDP、加速/镜像/ADMM、非凸流形、LQR 与强化学习 |
| 高维概率与现代学习 | 第 1、4、6 章 $\to$ 第 15–20 章 | RKHS 与压缩感知、随机矩阵、Langevin/HMC/VI、最优传输与流匹配、极小极大下界与 NTK/FNO |

> [!NOTE] 驾驭计算数学的三条诊断准则
> 拿到任意数值求解器或学习算法时，先做三项诊断：**(1) 误差归因检验**：将总误差拆解为截断/逼近误差、优化/迭代误差、抽样方差与浮点舍入误差，分清是条件数太大还是算法后向不稳定；**(2) 守恒与对偶检验**：用能量/质量/辛结构、点积测试（JVP vs VJP）或原始-对偶间隙独立交叉核验，绝不盲信单侧残差；**(3) 标度律检验**：随网格加密 $h\to h/2$、维数 $d$ 或样本数 $n$ 变化绘制对数收敛斜率，确认数值行为与理论阶严丝合缝。
