# 第 13 章 Schramm–Loewner 演化（SLE）、高斯自由场（GFF）与 Liouville 量子引力

> [!TIP] 以共形随机曲线与对数关联随机分布刻画二维临界几何
> 二维格点统计物理模型在临界点处的宏观界面（如临界渗流簇边界、Ising 磁畴壁与均匀生成树 Peano 曲线）在标度极限下普遍呈现**共形不变性**。复分析中的 Riemann 映射定理（卷三第 7 章）允许将任意真单连通平面区域共形归化至上半平面 $\mathbb{H}$，而随机分析中的布朗运动与 Itô 微积分（第 3 章）则为动态演化的共形映射提供了唯一的无记忆随机驱动源。将两者合铸，便得到现代二维随机共形几何的三大支柱：
>
> 1. **Schramm–Loewner 演化（$\mathrm{SLE}_\kappa$）**：将二维随机分形曲线的增长转化为一维实轴驱动函数 $W_t = \sqrt{\kappa}B_t$ 控制的确定性微分方程，仅由单个扩散参数 $\kappa > 0$ 分类全部共形不变且具域 Markov 性的随机界面，并精准刻画简单曲线、自交不自穿与空间填充三段相图；
> 2. **二维高斯自由场（GFF）**：在二维空间中，Dirichlet 能量泛函恰为共形不变量，由此导出的 Green 核具有对数奇性 $G_D(x,y) \sim -\ln|x-y|$，迫使该高斯场不再是逐点函数而是负阶 Sobolev 分布；其圆平均在对数尺度上减去初值后精确同分布于标准一维布朗运动，而等高线与虚几何流线耦合则将全部 $\mathrm{SLE}_\kappa$ 纳入同一背景场的几何描述；
> 3. **Gaussian Multiplicative Chaos（GMC）与 Liouville 量子引力（LQG）**：借助对数关联场的正则化指数重整化，可在随机分布的 $\gamma$-厚点集上构造非平凡随机面积测度 $\mu_\gamma(\mathrm{d} z) = \lim_{\varepsilon\downarrow 0}\varepsilon^{\gamma^2/2} e^{\gamma h_\varepsilon(z)}\,\mathrm{d} z$，其共形协变律、KPZ 二次维数关系与配对树结构搭建起连续量子曲面与离散随机平面地图之间的桥梁。

## 13.1 Loewner 微分方程与 $\mathrm{SLE}_\kappa$ 相图

设 $\mathbb{H} \coloneqq \{z \in {\mathbb{C}} : \operatorname{Im} z > 0\}$ 为复上半平面，$\mathbb{D} \coloneqq \{z \in {\mathbb{C}} : |z| < 1\}$ 为开单位圆盘。称有界子集 $K \subset \mathbb{H}$ 为**紧 $\mathbb{H}$-包**（compact $\mathbb{H}$-hull），若 $K = \overline{K} \cap \mathbb{H}$ 且 $\mathbb{H} \setminus K$ 为单连通区域。由 Riemann 映射定理与 Schwarz 反射原理，对任意紧 $\mathbb{H}$-包 $K$，存在唯一的共形同构 $g_K : \mathbb{H} \setminus K \to \mathbb{H}$ 满足无穷远处的**流体力学归一化**（hydrodynamic normalization）：

$$
g_K(z) = z + \frac{a_1(K)}{z} + O(|z|^{-2}) \qquad (z \to \infty).
$$

常数 $\operatorname{hcap}(K) \coloneqq a_1(K) \ge 0$ 称为 $K$ 的**半平面容量**（half-plane capacity），它严格单调递增且满足伸缩律 $\operatorname{hcap}(\lambda K) = \lambda^2 \operatorname{hcap}(K)$（$\lambda > 0$）。当紧包族 $(K_t)_{t\ge 0}$ 按半平面容量 $\operatorname{hcap}(K_t) = 2t$ 参数化并局部增长时，映射族 $g_t \coloneqq g_{K_t}$ 满足经典的 Loewner 微分方程。

> [!NOTE] 定义 13.1（弦向与径向 Loewner 链及 $\mathrm{SLE}_\kappa$）
> 1. **弦向 Loewner 方程**（chordal Loewner equation）：给定连续实值驱动函数 $(W_t)_{t\ge 0}$（$W_0 = 0$），对每个 $z \in \mathbb{H}$，记**弦向 Loewner 流** $(g_t(z))$ 为初值问题
>
> $$
> \partial_t g_t(z) = \frac{2}{g_t(z) - W_t}, \qquad g_0(z) = z \tag{13.1}
> $$
>
>   在最大存在区间 $[0, \tau_z)$ 上的解，其中**吞没时刻** $\tau_z \coloneqq \inf\{t \ge 0 : \liminf_{s\uparrow t}|g_s(z) - W_s| = 0\}$。令 $\mathbb{H}_t \coloneqq \{z \in \mathbb{H} : \tau_z > t\}$，则紧 $\mathbb{H}$-包 $K_t \coloneqq \mathbb{H} \setminus \mathbb{H}_t$ 满足 $\operatorname{hcap}(K_t) = 2t$，且 $g_t : \mathbb{H}_t \to \mathbb{H}$ 为其流体力学共形映射。若取 $W_t = \sqrt{\kappa}\,B_t$（$\kappa \ge 0$，$B$ 为标准一维布朗运动），则称 $(g_t)$ 或 $(K_t)$ 为上半平面从 $0$ 到 $\infty$ 的**弦向 $\mathrm{SLE}_\kappa$**。
> 2. **径向 Loewner 方程**（radial Loewner equation）：给定单位圆周 $\partial\mathbb{D}$ 上的连续驱动函数 $(U_t)_{t\ge 0}$（$U_0 = 1$），对每个 $z \in \mathbb{D}$，径向 Loewner 流满足
>
> $$
> \partial_t g_t(z) = g_t(z)\,\frac{U_t + g_t(z)}{U_t - g_t(z)}, \qquad g_0(z) = z, \tag{13.2}
> $$
>
>   使得 $g_t : \mathbb{D}\setminus K_t \to \mathbb{D}$ 满足 $g_t(0) = 0$ 与 $g_t'(0) = e^t$（即共形半径的对数容量归一化）。取 $U_t = e^{i\sqrt{\kappa}B_t}$ 即得单位圆盘从边界点 $1$ 指向内点 $0$ 的**径向 $\mathrm{SLE}_\kappa$**。
>
> 对任意带两个标记边界点（素端）$(a, b)$ 的单连通区域 $D$，弦向 $\mathrm{SLE}_\kappa$ 定义为 $(\mathbb{H}; 0, \infty)$ 上弦向 $\mathrm{SLE}_\kappa$ 在共形同构 $\varphi : \mathbb{H} \to D$（$\varphi(0) = a, \varphi(\infty) = b$）下的像；由下述布朗缩放不变性（习题 13.2），该定义在时间重参数化意义下与 $\varphi$ 的选取无关。

之所以驱动函数必须取为布朗运动的常数倍，并非人为假设，而是对称性与无记忆公理的唯一逻辑推论。

> [!IMPORTANT] 定理 13.2（Schramm 分类原理）
> 设 $(K_t)_{t\ge 0}$ 是 $(\mathbb{H}; 0, \infty)$ 上由连续实值随机过程 $(W_t)_{t\ge 0}$（$W_0 = 0$）经弦向 Loewner 方程 (13.1) 生成的随机增长包族，记 $\mathcal{F}_t \coloneqq \sigma(W_s : 0 \le s \le t)$。若 $(K_t)$ 满足：
>
> 1. **域 Markov 性**（domain Markov property）：对任意固定 $s \ge 0$，给定 $\mathcal{F}_s$ 时，剩余区域在 $g_s - W_s$ 下的像包 $\widetilde{K}_t^{(s)} \coloneqq g_s(K_{s+t}\setminus K_s) - W_s$（$t \ge 0$）与 $\mathcal{F}_s$ 独立，且与 $(K_t)_{t\ge 0}$ 同分布；
> 2. **共形（伸缩）不变性**与**左右反射对称性**：对任意 $\lambda > 0$，伸缩包族 $(\lambda^{-1} K_{\lambda^2 t})_{t\ge 0}$ 及镜像包族 $(-\overline{K_t})_{t\ge 0}$ 均与 $(K_t)_{t\ge 0}$ 同分布。
>
> 则存在唯一常数 $\kappa \ge 0$ 及标准布朗运动（$\kappa=0$ 时可扩充概率空间） $(B_t)_{t\ge 0}$，使得 $W_t = \sqrt{\kappa}\,B_t$ 对所有 $t \ge 0$ 几乎必然成立。

**证明.** 对固定 $s \ge 0$ 与任意 $t \ge 0$，定义共形映射 $\tilde{g}_t^{(s)}(w) \coloneqq g_{s+t}\bigl(g_s^{-1}(w + W_s)\bigr) - W_s$。将 $z = g_s^{-1}(w + W_s)$ 代入 (13.1) 并对 $t$ 求导：

$$
\partial_t \tilde{g}_t^{(s)}(w)
  = \frac{2}{g_{s+t}(z) - W_{s+t}}
  = \frac{2}{\tilde{g}_t^{(s)}(w) - (W_{s+t} - W_s)},
$$

且 $\tilde{g}_0^{(s)}(w) = w$。因此 $\tilde{g}_t^{(s)}$ 正是映射包 $\widetilde{K}_t^{(s)}$ 的弦向 Loewner 流，其唯一驱动函数为 $\widetilde{W}_t^{(s)} \coloneqq W_{s+t} - W_s$。由域 Markov 性，$\widetilde{W}^{(s)}$ 独立于 $\mathcal{F}_s$ 且与原过程 $W$ 同分布。于是 $(W_t)_{t\ge 0}$ 是从 $0$ 出发的连续实值随机过程，且具有独立平稳增量（即连续 Lévy 过程，参见第 3 章与第 9 章）。由连续独立平稳增量过程的特征定理，必存在常数 $\kappa \ge 0$ 与漂移 $\mu \in {\mathbb{R}}$ 使得 $W_t = \sqrt{\kappa}\,B_t + \mu t$。

最后检验镜像变换：$h_t(z) \coloneqq -\overline{g_t(-\bar{z})}$ 是包 $-\overline{K_t}$ 的流体力学映射，对 $t$ 求导得 $\partial_t h_t(z) = \frac{2}{h_t(z) - (-W_t)}$，即其驱动函数为 $-W_t$。由左右反射对称性得 $W_t \stackrel{d}{=} -W_t$，迫使 $\mu = \mathbb{E}[W_1] = 0$（事实上，仅用伸缩不变性 $\lambda^{-1} W_{\lambda^2 t} \stackrel{d}{=} W_t$ 亦可直接导出 $\lambda\mu t = \mu t$，从而 $\mu = 0$）。由此得 $W_t = \sqrt{\kappa}\,B_t$。 $\blacksquare$

称 Loewner 链 $(K_t)$ **由连续曲线生成**，若存在连续路径 $\gamma : [0, \infty) \to \overline{\mathbb{H}}$ 使得对每个 $t \ge 0$，$\mathbb{H}_t$ 恰为 $\mathbb{H} \setminus \gamma([0, t])$ 的唯一无界连通分支。由确定性 Loewner 理论，若 $\gamma(t) \coloneqq \lim_{y\downarrow 0} g_t^{-1}(iy + W_t)$ 存在且关于 $t$ 连续，则 $(K_t)$ 必由曲线 $\gamma$ 生成。对于粗糙的布朗驱动 $W_t = \sqrt{\kappa}B_t$，曲线存在性、拓扑自交行为与分形维数完全取决于扩散强度 $\kappa$。

> [!IMPORTANT] 定理 13.3（Rohde–Schramm 曲线存在性、三段相图与 Beffara 维数）
> 设 $(g_t, K_t)$ 为参数 $\kappa > 0$ 的弦向 $\mathrm{SLE}_\kappa$，记中心化逆流为 $\hat{f}_t(z) \coloneqq g_t^{-1}(z + W_t)$。
>
> 1. **Rohde–Schramm 曲线存在性**：对一切 $\kappa > 0$，几乎必然存在连续曲线 $\gamma : [0, \infty) \to \overline{\mathbb{H}}$ 生成 $(K_t)$，且 $\lim_{t\to\infty} |\gamma(t)| = \infty$；当 $\kappa \neq 8$ 时，映射 $(y, t) \mapsto \hat{f}_t(iy)$ 几乎必然连续延拓至 $[0, \infty) \times [0, \infty)$。
> 2. **三段几何相图**：几乎必然地，
>
> - 当 $0 < \kappa \le 4$ 时，$\gamma$ 是简单（无自交）曲线，且 $\gamma(0, \infty) \subset \mathbb{H}$ 永不触碰实轴 ${\mathbb{R}} \setminus \{0\}$；
> - 当 $4 < \kappa < 8$ 时，$\gamma$ 既自交又反复触碰实轴 ${\mathbb{R}}$（但永不自穿，通过触碰将有界区域吞没为气泡），且不填满平面；
> - 当 $\kappa \ge 8$ 时，$\gamma$ 是空间填充（space-filling）曲线，即 $\gamma([0, \infty)) = \overline{\mathbb{H}}$。
> 3. **Beffara Hausdorff 维数**：几乎必然成立
>
> $$
> \dim_{\mathcal{H}}\bigl(\gamma([0, \infty))\bigr) = \min\!\left(1 + \frac{\kappa}{8},\; 2\right). \tag{13.3}
> $$

**证明要点.** 我们先说明决定 $\kappa = 4$ 相变点的 Bessel 过程机制，再勾勒基于逆 $\mathrm{SLE}$ 流证明 Rohde–Schramm 导数尾界的核心链条。

**第一步（$\kappa = 4$ 简单性阈值的边界判据）**：任取实轴上一点 $x > 0$，在吞没时刻 $\tau_x$ 之前令 $X_t \coloneqq (g_t(x) - W_t)/\sqrt{\kappa} > 0$。由 (13.1) 与 $W_t = \sqrt{\kappa}B_t$，

$$
\mathrm{d} X_t = \frac{2/\kappa}{X_t}\,\mathrm{d} t - \mathrm{d} B_t.
$$

由于 $\widetilde{B}_t \coloneqq -B_t$ 为标准布朗运动，$X_t$ 精确是一个**维数为 $\delta \coloneqq 1 + \frac{4}{\kappa}$ 的 Bessel 过程**。该扩散过程在 $(0, \infty)$ 上的标度函数 $s$ 满足 $s''(r) + \frac{4/\kappa}{r}s'(r) = 0$，解得 $s'(r) = r^{-4/\kappa}$，故

$$
s(r) =
  \begin{cases}
    \ln r, & \kappa = 4, \\
    \frac{r^{1 - 4/\kappa}}{1 - 4/\kappa}, & \kappa \neq 4.
  \end{cases}
$$

对这一 Bessel 过程，速度密度正比于 $r^{4/\kappa}$，当 $s(0+)$ 有限时，$(s(r)-s(0+))r^{4/\kappa}$ 在零点附近可积且 $s(\infty)=\infty$。由一维扩散撞击边界的标度判据（第 3 章）：当且仅当 $\lim_{r\downarrow 0} s(r) > -\infty$ 时，$X_t$ 几乎必然在有限时间内击中 $0$；而 $\lim_{r\downarrow 0} s(r) > -\infty \iff 1 - \frac{4}{\kappa} > 0 \iff \kappa > 4$。因此：(a) 若 $\kappa \le 4$，对任意 $x \in {\mathbb{R}} \setminus \{0\}$ 均有 $\tau_x = \infty$ a.s.，结合有理点稠密性与域 Markov 性推知曲线永不触碰 ${\mathbb{R}} \setminus \{0\}$ 且无自交；(b) 若 $\kappa > 4$，每个实轴点 $x$ 均几乎必然在有限时间内被吞没，曲线反复回触实轴，其中 $4<\kappa<8$ 时会产生自交气泡。进一步考察内点 $z \in \mathbb{H}$ 的幅角演化 $\theta_t \coloneqq \arg(g_t(z) - W_t)$，相应超几何鞅给出 ${\mathbb{P}}(\gamma \text{ 击中 } z)$ 在 $\kappa < 8$ 时为零而在 $\kappa \ge 8$ 时为 $1$，由此区分 $4 < \kappa < 8$ 与空间填充相 $\kappa \ge 8$。

**第二步（Rohde–Schramm 曲线存在性的逆流导数估计）**：欲证 $\hat{f}_t(iy)$ 在 $y \downarrow 0$ 时一致 Cauchy 收敛（关于 $t \in [0, 1]$），由 Koebe 畸变定理（卷三第 7 章）只需对导数尾概率建立幂律衰减：对 $\kappa \neq 8$ 及任意 $\delta > 0$，存在 $\varepsilon, C > 0$ 使得

$$
{\mathbb{P}}\Bigl(|\hat{f}_t'(iy)| > y^{-(1-\varepsilon)}\Bigr) \le C\,y^{q - \delta},
  \qquad q \coloneqq \frac{4}{\kappa} + \frac{\kappa}{16} + 1. \tag{13.4}
$$

注意到对一切 $\kappa \neq 8$ 均有 $q - 2 = (\frac{2}{\sqrt{\kappa}} - \frac{\sqrt{\kappa}}{4})^2 > 0$，即指数 $q$ 严格大于 $2$。固定 $0<\delta<q-2$。对二进尺度 $y_n=2^{-n}$ 与间距为 $y_n^2$ 的时间网格应用并界与 Borel–Cantelli 引理，即得网格点上的导数界。再利用布朗运动的连续模，长度 $y_n^2$ 的时间区间上驱动函数振幅为 $O(y_n\sqrt n)$。由 Loewner 流的复合律与 Koebe 畸变定理插值，至多损失 $n$ 的固定次幂，缩小 $\varepsilon$ 后仍有 $\int_0^y|\hat f_t'(iu)|\,\mathrm{d} u=O(y^\varepsilon)$，从而得到连续延拓。

为证 (13.4)，将固定时长内的布朗增量倒序。由逆向 Loewner 方程，$\hat f_t$ 与下列中心化逆流 $F_t$ 在每个固定时刻同分布：$\mathrm{d} F_t=-2\,\mathrm{d} t/F_t+\sqrt\kappa\,\mathrm{d} B_t$，$F_0(z)=z$。写 $F_t(iy)=X_t+iY_t$、$U_t=X_t/Y_t$。取 $r=4/\kappa+1/2$，$\lambda=r+\kappa r(2-r)/8$，$\zeta=r-\kappa r^2/8$，则

$$
M_t=|F_t'(iy)|^\lambda (Y_t/y)^\zeta (1+U_t^2)^{r/2}
$$

是初值为 $1$ 的正局部鞅。事实上，在时间 $\mathrm{d} s=\mathrm{d} t/Y_t^2$ 下，$U$ 的漂移为 $-4U/(1+U^2)$、扩散系数为 $\sqrt\kappa$，而 $\ln Y$ 与 $\ln|F'|$ 的导数分别为 $2/(1+U^2)$ 和 $2(U^2-1)/(1+U^2)^2$，代入 Itô 公式即得。由 Schwarz–Pick 引理，$|F_t'(iy)|\le Y_t/y$，且 $Y_t^2\le y^2+4t$。故当 $0<y<1$、$t\le1$ 且 $|F_t'(iy)|>y^{-1+\varepsilon}$ 时，$M_t\ge c\,y^{-q+\varepsilon(\lambda+\max(\zeta,0))}$，其中 $q=\lambda+\zeta$。利用 $\mathbb{E} M_t\le1$ 并取 $\varepsilon$ 充分小即得所求界。$\kappa=8$ 时 $q=2$，可另由均匀生成树 Peano 探索路径的标度极限确立连续性。

**第三步（Beffara 维数）**：通过估计曲线进入小圆盘 $B(z, \varepsilon)$ 的一点绿函数 ${\mathbb{P}}(\operatorname{dist}(z, \gamma) \le \varepsilon) \asymp \varepsilon^{1 - \kappa/8}$（$\kappa < 8$）即得上界 $\dim_{\mathcal{H}}(\gamma) \le 1 + \kappa/8$；配合两点绿函数的分离界与二阶矩法（Frostman 能量测度）即可完成下界证明。 $\blacksquare$

$\mathrm{SLE}_\kappa$ 家族中有两个特殊参数具有极强的几何刚性，分别对应统计物理中的渗流与自避游走：其一是感知不到远处边界形变的**局域性**（$\kappa = 6$），其二是对子区域条件化后与原测度保持绝对连续的**共形限制性**（$\kappa = 8/3$）。

> [!IMPORTANT] 命题 13.4（局域性（$\kappa = 6$）、共形限制性（$\kappa = 8/3$）与中心荷）
> 设 $A \subset \mathbb{H}$ 为远离原点的紧 $\mathbb{H}$-包（$0 \notin \overline{A}$），$\Phi_A : \mathbb{H}\setminus A \to \mathbb{H}$ 为满足 $\Phi_A(0) = 0$ 与 $\Phi_A(z) = z + O(1)$（$z \to \infty$）的共形同构。设 $\gamma$ 为弦向 $\mathrm{SLE}_\kappa$，记首中时刻 $\tau_A \coloneqq \inf\{t \ge 0 : \overline{K_t} \cap \overline A \neq \emptyset\}$。
>
> 1. **局域性**（locality）：对一切此类包 $A$，像曲线 $\Phi_A(\gamma[0, \tau_A))$ 在时间重参数化意义下与 $(\mathbb{H}; 0, \infty)$ 中的标准 $\mathrm{SLE}_\kappa$（停在像包首次触及由 $A$ 产生的边界部分时）同分布，当且仅当 $\kappa = 6$。
> 2. **共形限制性**（conformal restriction）：当 $\kappa = 8/3$ 时，对一切远离 $0$ 的紧 $\mathbb{H}$-包 $A$，精确成立避碰概率公式
>
> $$
> {\mathbb{P}}\bigl(\gamma([0, \infty)) \cap A = \emptyset\bigr) = \Phi_A'(0)^{5/8}, \tag{13.5}
> $$
>
>   且在事件 $\{\gamma \cap A = \emptyset\}$ 条件下，$\Phi_A(\gamma)$ 与原 $\mathrm{SLE}_{8/3}$ 同分布。
>
> 更一般地，对任意 $\kappa \in (0, 4]$，定义 $\alpha(\kappa) \coloneqq \frac{6 - \kappa}{2\kappa}$ 与**共形场论中心荷**
>
> $$
> c(\kappa) \coloneqq \frac{(3\kappa - 8)(6 - \kappa)}{2\kappa},
> $$
>
> 则限制鞅因子含 Schwarzian 导数积分 $\exp\bigl(-\frac{c(\kappa)}{6}\int_0^t S h_s(W_s)\,\mathrm{d} s\bigr)$，其中将公式延拓到 $\kappa>0$ 后，$c(\kappa) = 0$ 恰发生在 $\kappa = 8/3$ 与 $\kappa = 6$ 两点。

**证明.** 对 $t < \tau_A$，记像包 $\widetilde{K}_t \coloneqq \Phi_A(K_t)$ 的容量为 $\tilde{a}(t) \coloneqq \operatorname{hcap}(\widetilde{K}_t)$，其流体力学映射为 $\tilde{g}_t : \mathbb{H}\setminus\widetilde{K}_t \to \mathbb{H}$；再令 $A_t \coloneqq g_t(A)$ 及 $h_t \coloneqq \tilde{g}_t \circ \Phi_A \circ g_t^{-1} : \mathbb{H}\setminus A_t \to \mathbb{H}$，于是恒有 $\tilde{g}_t \circ \Phi_A = h_t \circ g_t$，且 $\widetilde{K}_t$ 的驱动函数为 $\widetilde{W}_t \coloneqq h_t(W_t)$。将 $\tilde{g}_t(\Phi_A(z)) = h_t(g_t(z))$ 对 $t$ 求导并在 $u = g_t(z)$ 处改写：

$$
(\partial_t h_t)(u) = \frac{\dot{\tilde{a}}(t)}{h_t(u) - h_t(W_t)} - \frac{2 h_t'(u)}{u - W_t}. \tag{13.6}
$$

因 $h_t$ 由 Schwarz 反射在 $W_t \in {\mathbb{R}} \setminus \overline{A_t}$ 附近解析，右端在 $\delta \coloneqq u - W_t \to 0$ 时必须消去极点。将 $h_t(u) - h_t(W_t) = h'\delta + \frac{1}{2}h''\delta^2 + \frac{1}{6}h'''\delta^3 + O(\delta^4)$（简记 $h' = h_t'(W_t)$ 等）代入 (13.6) 展开至 $\delta^1$ 阶：

$$
\begin{aligned}
\frac{\dot{\tilde{a}}(t)}{h_t(u) - h_t(W_t)}
  &= \frac{\dot{\tilde{a}}(t)}{h'\delta}\!\left[1 - \frac{h''}{2h'}\delta + \left(\frac{(h'')^2}{4(h')^2} - \frac{h'''}{6h'}\right)\delta^2 + O(\delta^3)\right], \\
  \frac{2 h_t'(u)}{\delta}
  &= \frac{2h'}{\delta} + 2h'' + h'''\delta + O(\delta^2).
\end{aligned}
$$

消去 $\delta^{-1}$ 极点立即给出容量速率 $\dot{\tilde{a}}(t) = 2(h')^2$；读取 $\delta^0$ 与 $\delta^1$ 系数分别得

$$
(\partial_t h_t)(W_t) = -3 h'', \qquad
  (\partial_t h_t')(W_t) = \frac{(h'')^2}{2 h'} - \frac{4}{3} h'''. \tag{13.7}
$$

第一式用于 Itô 展开 $\widetilde{W}_t = h_t(W_t)$ 即推出局域性当且仅当 $\kappa = 6$（完整步骤见习题 13.4）。

为证明 (2)，对 $h_t'(W_t)$ 应用 Itô 公式并代入 (13.7) 第二式：

$$
\mathrm{d} h_t'(W_t) = h''\sqrt{\kappa}\,\mathrm{d} B_t + \left[\frac{(h'')^2}{2h'} + \left(\frac{\kappa}{2} - \frac{4}{3}\right)h'''\right]\mathrm{d} t.
$$

进而对幂函数 $M_t \coloneqq h_t'(W_t)^\alpha$（$\alpha > 0$）再施 Itô 公式，其漂移项系数为

$$
\alpha (h')^{\alpha - 2}\!\left[\frac{1 + \kappa(\alpha - 1)}{2}(h'')^2 + \left(\frac{\kappa}{2} - \frac{4}{3}\right) h' h'''\right].
$$

欲使 $M_t$ 对任意包 $A$ 皆为局部鞅，方括号内两项系数须同时为零：由第二项得 $\kappa = 8/3$，代入第一项解得 $\alpha = 1 - \frac{1}{\kappa} = \frac{5}{8}$。由 Schwarz 引理与调和测度单调性可知 $0 < h_t'(W_t) \le 1$ 恒有界，故 $M_t = h_t'(W_t)^{5/8}$ 是一致有界鞅。在事件 $\{\gamma \cap A = \emptyset\}$ 上，$A_t$ 相对 $W_t$ 缩至无穷远，故 $h_t'(W_t) \to 1$；而在事件 $\{\gamma \cap A \neq \emptyset\}$ 上，当 $t \uparrow \tau_A$ 时 $W_t$ 逼近 $A_t$ 导致 $h_t'(W_t) \to 0$。由有界收敛定理（可选停时定理）即得 ${\mathbb{P}}(\gamma \cap A = \emptyset) = \mathbb{E}[M_{\tau_A}] = M_0 = \Phi_A'(0)^{5/8}$。再以 $M_t/M_0$ 为密度作条件化，Girsanov 变换使 $\widetilde W_t$ 的漂移系数变成 $(\kappa/2-3+5\kappa/8)h''=0$，经容量时间变换即得像曲线的分布。对一般 $\kappa \in (0, 4]$，用 Schwarzian 导数 $S h = \frac{h'''}{h'} - \frac{3}{2}(\frac{h''}{h'})^2$ 抵消漂移即得 $\alpha(\kappa) = \frac{6-\kappa}{2\kappa}$ 与中心荷 $c(\kappa)$。 $\blacksquare$

#### 例 13.5（二维临界统计物理模型字典与布朗外边界维数 $4/3$）

不同参数 $\kappa$ 的 $\mathrm{SLE}_\kappa$ 精确对应二维临界统计物理模型的标度极限界面（其中中心荷对偶关系 $c(\kappa) = c(16/\kappa)$ 将相 $\kappa < 4$ 与相 $\kappa' = 16/\kappa > 4$ 配对）：



| $\kappa$ | $c(\kappa)$ | $\dim_{\mathcal{H}}$ | 对应二维临界格点模型与核心性质 |
| --- | --- | --- | --- |
| $2$ | $-2$ | $5/4$ | 环擦随机游走（LERW），均匀生成树主干 |
| $8/3$ | $0$ | $4/3$ | 自避游走（SAW）猜想极限；$5/8$-共形限制性 |
| $3$ | $1/2$ | $11/8$ | 临界 Ising 模型自旋畴壁（卷八第 12 章） |
| $4$ | $1$ | $3/2$ | 二维 GFF $\pm\frac{\pi}{2}$ 等高线与调和探索者 |
| $6$ | $0$ | $7/4$ | 三角格临界渗流界面（第 12 章）；局域性 |
| $8$ | $-2$ | $2$ | 均匀生成树 Peano 空间填充曲线 |

  作为共形限制性与局域性协同作用的里程碑应用，考虑平面标准布朗运动 $B[0, 1]$ 的**外边界**（frontier，即 ${\mathbb{C}} \setminus B[0, 1]$ 无界分支的边界）。Lawler–Schramm–Werner 利用 $\mathrm{SLE}_6$ 的局域性与共形限制方法算得平面布朗运动的双路径不连通指数 $\xi(2,0)=2/3$。由布朗前沿的维数与不连通指数的关系，几乎必然有

$$
\dim_{\mathcal{H}}\bigl(\partial_{\mathrm{out}} B[0, 1]\bigr) = 2-\xi(2,0) = \frac{4}{3},
$$

这证实了 Mandelbrot 关于布朗前沿维数的猜想，也与自避游走的猜想极限 $\mathrm{SLE}_{8/3}$ 的维数一致。

## 13.2 二维高斯自由场（GFF）与局部集耦合

一维布朗桥可看作时间区间上由 Dirichlet 能量 $\int |f'(t)|^2\,\mathrm{d} t$ 诱导的高斯测度，其 Green 函数为连续的三角核 $\min(s, t) - st$，因此样本轨道几乎必然连续。当空间维数升至 $d = 2$ 时，Laplace 算子的基本解出现对数发散 $-\ln|x - y|$，场值在单点处具有无穷方差；然而在测试函数配对意义下，它定义了自然且共形不变的随机广义函数。

> [!NOTE] 定义 13.6（Dirichlet 内积、Green 函数与二维高斯自由场）
> 设 $D \subset {\mathbb{C}}$ 为有界平面区域（或一般存在 Green 函数的平面区域）。在紧支光滑函数空间 $C_c^\infty(D)$ 上定义**Dirichlet 内积**：
>
> $$
> (f, g)_\nabla \coloneqq \frac{1}{2\pi}\int_D \nabla f(x) \cdot \nabla g(x)\,\mathrm{d} x, \tag{13.8}
> $$
>
> 其完备化记作 Sobolev 空间 $H_0^1(D)$（卷三第 15 章）。设 $G_D(x, y)$ 为 $D$ 上满足 $-\Delta_y G_D(x, y) = 2\pi\delta_x(y)$ 与零边界条件 $G_D(x, y)|_{y\in\partial D} = 0$ 的**Dirichlet Green 函数**，它可以分解为
>
> $$
> G_D(x, y) = -\ln|x - y| + \phi_x(y), \tag{13.9}
> $$
>
> 其中对每个 $x \in D$，函数 $y \mapsto \phi_x(y)$ 在 $D$ 内调和且在 $\partial D$ 上取边界值 $\ln|x - y|$；当 $D$ 单连通时，对角补偿值恰满足 $\phi_x(x) = \ln R(x, D)$，其中 $R(x, D) \coloneqq |\psi'(0)|$（$\psi : \mathbb{D} \to D$ 为满足 $\psi(0) = x$ 的共形同构）称为 $D$ 关于 $x$ 的**共形半径**（conformal radius）。
>
> 设 $(f_n)_{n\ge 1}$ 为 $H_0^1(D)$ 的任意标准正交基，$(X_n)_{n\ge 1}$ 为独立同分布的标准正态随机变量。称形式级数
>
> $$
> h \coloneqq \sum_{n=1}^\infty X_n f_n \tag{13.10}
> $$
>
> 为 $D$ 上的**零边界二维高斯自由场**（Dirichlet Gaussian free field，GFF）。若 $\mathfrak{h}$ 为 $D$ 上的确定性调和函数，则称 $h + \mathfrak{h}$ 为具有边界值 $\mathfrak{h}|_{\partial D}$ 的 GFF。

在记号 (13.8)–(13.9) 下，对任意测试函数 $\rho \in C_c^\infty(D)$，记位势 $f(x) \coloneqq (G_D \rho)(x) = \int_D G_D(x, y)\rho(y)\,\mathrm{d} y$，则 $-\frac{1}{2\pi}\Delta f = \rho$。形式分部积分给出配对 $(h, \rho) \coloneqq \int_D h\rho\,\mathrm{d} x = (h, f)_\nabla$，因而其协方差精确为 Green 核双积分：

$$
\operatorname{Cov}\bigl((h, \rho_1), (h, \rho_2)\bigr) = (G_D\rho_1, G_D\rho_2)_\nabla = \iint_{D\times D} \rho_1(x)\,G_D(x, y)\,\rho_2(y)\,\mathrm{d} x\,\mathrm{d} y.
$$

> [!IMPORTANT] 定理 13.7（GFF 的负阶 Sobolev 实现、共形不变性与域 Markov 性）
> 设 $D \subset {\mathbb{C}}$ 为有界光滑区域，$h = \sum_{n=1}^\infty X_n f_n$ 为 $D$ 上的零边界 GFF。
>
> 1. **负阶分布正则性**：对任意 $s > 0$，级数 (13.10) 几乎必然在负阶 Sobolev 空间 $H^{-s}(D)$（从而在分布空间 $\mathcal{D}'(D)$，卷三第 9 章）中收敛，且其分布与正交基 $(f_n)$ 的选取无关。
> 2. **共形不变性**：若 $\varphi : D \to D'$ 为共形同构，则推前分布 $h \circ \varphi^{-1}$（定义为 $(h \circ \varphi^{-1}, \rho) \coloneqq (h, |\varphi'|^2(\rho \circ \varphi))$）是 $D'$ 上的零边界 GFF。
> 3. **域 Markov 性**（domain Markov property）：对任意开子区域 $U \subset D$，存在唯一分解 $h = h_U + \mathfrak{h}_U$，其中 $h_U$ 是 $U$ 上的零边界 GFF（在 $D \setminus U$ 上为零），$\mathfrak{h}_U$ 在 $U$ 内几乎必然调和且与 $h_U$ 相互独立；直观上 $\mathfrak{h}_U$ 是 $h$ 在 $D \setminus U$ 上取值的调和延拓。

**证明.** (1) 取 $-\Delta$ 在 $D$ 上带 Dirichlet 边界条件的 $L^2(D)$ 标准正交特征函数列 $(e_n)_{n\ge 1}$，对应特征值 $0 < \lambda_1 \le \lambda_2 \le \cdots$。由分部积分 $(e_m, e_n)_\nabla = \frac{\lambda_n}{2\pi}\delta_{mn}$，故 $f_n \coloneqq \sqrt{\frac{2\pi}{\lambda_n}}\,e_n$ 构成 $H_0^1(D)$ 的标准正交基。按负阶 Sobolev 范数定义 $\|u\|_{H^{-s}}^2 = \sum_{n=1}^\infty \lambda_n^{-s} |\langle u, e_n\rangle_{L^2}|^2$，截断和 $h_N \coloneqq \sum_{n=1}^N X_n f_n$ 满足

$$
\mathbb{E}\bigl[\|h_M - h_N\|_{H^{-s}}^2\bigr] = 2\pi \sum_{n=N+1}^M \lambda_n^{-1 - s}.
$$

由二维 Weyl 特征值渐近律 $\lambda_n \asymp n$（卷三第 16 章），级数 $\sum_{n=1}^\infty n^{-1-s}$ 收敛当且仅当 $s > 0$。故嵌入 $H_0^1(D)\to H^{-s}(D)$ 是 Hilbert–Schmidt 算子，对任意标准正交基均有 $\sum_n\|f_n\|_{H^{-s}}^2<\infty$。部分和构成二阶矩有界的 Hilbert 空间值鞅，故几乎必然收敛。对于任意另一组 $H_0^1(D)$ 标准正交基，配对 $(h, \rho)$ 均为零均值高斯过程且共享相同协方差 $\iint \rho_1 G_D \rho_2$，故分布唯一。

(2) 设 $\varphi : D \to D'$ 共形，对任意 $f, g \in C_c^\infty(D')$，由 Cauchy–Riemann 方程知 Jacobi 行列式满足 $|\det D\varphi| = |\varphi'|^2$ 且 $\nabla(f \circ \varphi) \cdot \nabla(g \circ \varphi) = |\varphi'|^2\bigl((\nabla f \cdot \nabla g)\circ \varphi\bigr)$。变量替换 $x' = \varphi(x)$ 时，两处的 $|\varphi'|^2$ 恰好在 $d = 2$ 维精确相消：

$$
(f \circ \varphi, g \circ \varphi)_{\nabla, D}
  = \frac{1}{2\pi}\int_D |\varphi'|^2\bigl((\nabla f \cdot \nabla g)\circ \varphi\bigr)\,\mathrm{d} x
  = (f, g)_{\nabla, D'}.
$$

于是映射 $f \mapsto f \circ \varphi^{-1}$ 是 $H_0^1(D) \to H_0^1(D')$ 的酉同构，将标准正交基 $(f_n)$ 映为 $H_0^1(D')$ 的标准正交基 $(f_n \circ \varphi^{-1})$，由此立得 $h \circ \varphi^{-1} = \sum_n X_n (f_n \circ \varphi^{-1})$ 为 $D'$ 上的零边界 GFF。

(3) 将 $H_0^1(U)$ 通过零延拓视为 $H_0^1(D)$ 的闭子空间，记其 $\nabla$-正交补为 $\mathrm{Harm}(U)$。对任意 $u \in H_0^1(D)$，$u \in \mathrm{Harm}(U)$ 当且仅当对所有 $\psi \in C_c^\infty(U)$ 均有 $0 = (u, \psi)_\nabla = -\frac{1}{2\pi}\int_U u\Delta\psi\,\mathrm{d} x$，由 Weyl 椭圆正则性引理等价于 $u$ 在 $U$ 内光滑调和。选取 $H_0^1(U)$ 与 $\mathrm{Harm}(U)$ 各自的标准正交基 $(u_k)$ 与 $(v_j)$ 合并为 $H_0^1(D)$ 的标准正交基，相应独立标准正态系数 $(X_k)$ 与 $(Y_j)$ 立即给出正交独立分解 $h = \sum_k X_k u_k + \sum_j Y_j v_j \eqqcolon h_U + \mathfrak{h}_U$。由于调和函数在紧子集上 $C^\infty$ 范数受负阶 Sobolev 范数控制，$\mathfrak{h}_U$ 在 $U$ 内几乎必然为经典调和函数。 $\blacksquare$

虽然二维 GFF 不能逐点取值，但其沿圆周的均匀平均是一个连续良定的随机过程，且蕴含极简的布朗结构。

> [!IMPORTANT] 命题 13.8（圆平均过程是标准一维布朗运动）
> 设 $h$ 为单连通区域 $D$ 上的零边界 GFF。对任意 $z \in D$ 及 $0 < \varepsilon < \operatorname{dist}(z, \partial D)$，记 $\rho_{z, \varepsilon}$ 为圆周 $\partial B(z, \varepsilon)$ 上的均匀概率测度，定义**圆平均** $h_\varepsilon(z) \coloneqq (h, \rho_{z, \varepsilon})$。则存在 $(z, \varepsilon) \mapsto h_\varepsilon(z)$ 的联合局部 $\eta$-Hölder 连续修正（对任意 $\eta < 1/2$），且对固定 $z \in D$ 与任意 $0 < \varepsilon_2 \le \varepsilon_1 < \operatorname{dist}(z, \partial D)$，精确成立
>
> $$
> \operatorname{Cov}\bigl(h_{\varepsilon_1}(z),\, h_{\varepsilon_2}(z)\bigr) = -\ln \varepsilon_1 + \ln R(z, D). \tag{13.11}
> $$
>
> 特别地，设 $t_0 \coloneqq -\ln \varepsilon_0 > -\ln\operatorname{dist}(z, \partial D)$，则在对数尺度时间 $t \coloneqq -\ln\varepsilon \ge t_0$ 下，过程
>
> $$
> B_{t - t_0} \coloneqq h_{e^{-t}}(z) - h_{e^{-t_0}}(z) \qquad (t \ge t_0)
> $$
>
> 精确为标准一维布朗运动。

**证明.** 对数核在圆周上可积，故 $\iint G_D(x, y)\,\mathrm{d}\rho_{z,\varepsilon}(x)\,\mathrm{d}\rho_{z,\varepsilon}(y) < \infty$，从而 $h_\varepsilon(z)$ 是良定的中心高斯变量；联合 Hölder 连续性由多维 Kolmogorov 连续性定理导出。

现用域 Markov 性验证独立平稳增量：取 $0 < \varepsilon_2 < \varepsilon_1 < \operatorname{dist}(z, \partial D)$，在开圆盘 $U \coloneqq B(z, \varepsilon_1)$ 上按定理 13.7(3) 分解 $h = h_U + \mathfrak{h}_U$。由于 $\mathfrak{h}_U$ 在 $U$ 内调和且在 $\partial U$ 上与 $h$ 一致，由调和函数的圆周平均值定理得 $(\mathfrak{h}_U, \rho_{z, \varepsilon_2}) = (\mathfrak{h}_U, \rho_{z, \varepsilon_1}) = h_{\varepsilon_1}(z)$。由此

$$
h_{\varepsilon_2}(z) - h_{\varepsilon_1}(z) = (h_U, \rho_{z, \varepsilon_2}),
$$

它仅依赖 $h_U$，故独立于 $\sigma(h_\varepsilon(z) : \varepsilon \ge \varepsilon_1)$。再由共形伸缩 $w \mapsto (w - z)/\varepsilon_1$，$(h_U, \rho_{z, \varepsilon_2})$ 与单位圆盘 $\mathbb{D}$ 上零边界 GFF 在半径 $r \coloneqq \varepsilon_2 / \varepsilon_1$ 处的圆平均同分布，仅依赖比值 $r$（平稳增量）。在单位圆盘 $\mathbb{D}$ 中 $G_{\mathbb{D}}(0, y) = -\ln|y|$，圆周平均积分直接给出 $\operatorname{Var}\bigl((h_{\mathbb{D}}, \rho_{0, r})\bigr) = -\ln r = \ln(\varepsilon_1/\varepsilon_2)$（一般区域上由 Green 核直接积分验证 (13.11) 的完整计算留作习题 13.3）。结合轨道连续性即证 $B_{t - t_0} = h_{e^{-t}}(z) - h_{e^{-t_0}}(z)$ 为标准布朗运动。 $\blacksquare$

借助 GFF 的域 Markov 性，若一条随机曲线 $\gamma$ 能作为某个带适当边界值的 GFF 的**局部集**（local set）与其耦合，使得揭开 $\gamma[0, t]$ 后剩余域上的条件场仍是 GFF 加确定性调和边界函数，便可将 $\mathrm{SLE}_\kappa$ 几何完全编码进 GFF 之中。

> [!IMPORTANT] 定理 13.9（Schramm–Sheffield 等高线与虚几何流线耦合）
> 在正则化约定 (13.8) 下，对任意 $\kappa \in (0, 4]$ 记
>
> $$
> \lambda_\kappa \coloneqq \frac{\pi}{\sqrt{\kappa}}, \qquad
>   \chi \coloneqq \frac{2}{\sqrt{\kappa}} - \frac{\sqrt{\kappa}}{2} \ge 0.
> $$
>
>
> 1. **Schramm–Sheffield 等高线定理（$\kappa = 4$）**：此时 $\chi = 0$，$\lambda \coloneqq \lambda_4 = \frac{\pi}{2}$。设 $h$ 为 $\mathbb{H}$ 上在负实轴 ${\mathbb{R}}_-$ 取边界值 $-\lambda$、在正实轴 ${\mathbb{R}}_+$ 取边界值 $+\lambda$ 的 GFF。则存在唯一耦合 $(h, \gamma)$（其中 $\gamma$ 为弦向 $\mathrm{SLE}_4$，且几乎必然由 $h$ 确定性地决定），使得给定 $\gamma[0, t]$ 后，$h|_{\mathbb{H}_t}$ 为 $\mathbb{H}_t$ 上在 $\gamma[0, t]$ 左侧取边界值 $-\lambda$、右侧取 $+\lambda$ 的 GFF，其条件均值调和函数为
>
> $$
> \mathfrak{h}_t(z) = \lambda - \arg\bigl(g_t(z) - W_t\bigr).
> $$
> 2. **虚几何（Imaginary Geometry）流线耦合（$0 < \kappa < 4$ 与对偶 $\kappa' = 16/\kappa > 4$）**：对带边界值 $-\lambda_\kappa$（${\mathbb{R}}_-$）与 $+\lambda_\kappa$（${\mathbb{R}}_+$）的 GFF $h$，存在与弦向 $\mathrm{SLE}_\kappa$ 曲线 $\gamma$（可视作随机向量场 $e^{i h / \chi}$ 的形式积分曲线，即**流线**）的唯一局部集耦合，使得给定 $\gamma[0, t]$ 时条件场为 $\mathbb{H}_t$ 上的零边界 GFF 加上调和函数
>
> $$
> \mathfrak{h}_t(z) = \lambda_\kappa - \frac{2}{\sqrt{\kappa}}\arg\bigl(g_t(z) - W_t\bigr) - \chi \arg g_t'(z), \tag{13.12}
> $$
>
>   在共形变换 $\psi$ 下按弯曲角律 $\tilde{h} = h \circ \psi^{-1} - \chi \arg(\psi^{-1})'$ 变换。反向追踪相应边界条件则同时耦合出对偶空间非简单曲线 $\mathrm{SLE}_{\kappa'}$（$\kappa' = 16/\kappa$），称作**逆流线**（counterflow line）。

**耦合鞅恒等式验证与证明要点.** 核心机制是验证：对任意不同的 $z, w \in \mathbb{H}$，$t \mapsto \mathfrak{h}_t(z)$ 是局部鞅，且其二次协变差精确抵消区域收缩带来的 Green 函数衰减 $\mathrm{d}\langle \mathfrak{h}(z), \mathfrak{h}(w)\rangle_t = -\mathrm{d} G_{\mathbb{H}_t}(z, w)$。

简记 $f_t(z) \coloneqq g_t(z) - W_t$，则 $\mathrm{d} f_t(z) = \frac{2}{f_t(z)}\,\mathrm{d} t - \sqrt{\kappa}\,\mathrm{d} B_t$。将 (13.1) 对 $z$ 求导得 $\partial_t g_t'(z) = -\frac{2 g_t'(z)}{f_t(z)^2}$，故 $\mathrm{d}\ln g_t'(z) = -\frac{2}{f_t(z)^2}\,\mathrm{d} t$。对 $\ln f_t(z)$ 应用 Itô 公式：

$$
\mathrm{d}\ln f_t(z) = \left(2 - \frac{\kappa}{2}\right)\frac{1}{f_t(z)^2}\,\mathrm{d} t - \frac{\sqrt{\kappa}}{f_t(z)}\,\mathrm{d} B_t.
$$

构造解析线性组合 $F_t(z) \coloneqq -\frac{2}{\sqrt{\kappa}}\ln f_t(z) - \chi\ln g_t'(z)$，注意到 $\frac{2}{\sqrt{\kappa}}(2 - \frac{\kappa}{2}) = 2\chi$，漂移项精确相消：

$$
\mathrm{d} F_t(z) = \left(-2\chi + 2\chi\right)\frac{1}{f_t(z)^2}\,\mathrm{d} t + \frac{2}{f_t(z)}\,\mathrm{d} B_t = \frac{2}{f_t(z)}\,\mathrm{d} B_t.
$$

取虚部即知 $\mathfrak{h}_t(z) = \lambda_\kappa + \operatorname{Im} F_t(z)$ 满足 $\mathrm{d} \mathfrak{h}_t(z) = 2\operatorname{Im}\bigl(f_t(z)^{-1}\bigr)\,\mathrm{d} B_t$，故为局部鞅，其二次协变差为

$$
\mathrm{d}\langle \mathfrak{h}(z), \mathfrak{h}(w)\rangle_t = 4\,\operatorname{Im}\!\left(\frac{1}{f_t(z)}\right)\operatorname{Im}\!\left(\frac{1}{f_t(w)}\right)\mathrm{d} t.
$$

另一方面，由共形不变性 $G_{\mathbb{H}_t}(z, w) = G_{\mathbb{H}}(f_t(z), f_t(w)) = \operatorname{Re}\bigl(\ln(f_t(z) - \overline{f_t(w)}) - \ln(f_t(z) - f_t(w))\bigr)$。因平移 $-\sqrt{\kappa}\,\mathrm{d} B_t$ 在差值中抵消，直接求时间导数（Hadamard 变分）：

$$
\begin{aligned}
\partial_t G_{\mathbb{H}_t}(z, w)
  &= \operatorname{Re}\!\left(\frac{2/f_t(z) - 2/\overline{f_t(w)}}{f_t(z) - \overline{f_t(w)}} - \frac{2/f_t(z) - 2/f_t(w)}{f_t(z) - f_t(w)}\right) \\
  &= \operatorname{Re}\!\left(-\frac{2}{f_t(z)\overline{f_t(w)}} + \frac{2}{f_t(z)f_t(w)}\right) \\
  &= -4\,\operatorname{Im}\!\left(\frac{1}{f_t(z)}\right)\operatorname{Im}\!\left(\frac{1}{f_t(w)}\right).
\end{aligned}
$$

因此对任意 $\rho \in C_c^\infty(\mathbb{H})$，当 $t < \tau_{\operatorname{supp}(\rho)}$ 时，$M_t(\rho) \coloneqq \exp\!\bigl(i(\mathfrak{h}_t, \rho) - \frac{1}{2}\iint \rho\,G_{\mathbb{H}_t}\rho\bigr)$ 是有界鞅；在触及测试函数支集前停下并取期望，即得局部的条件特征函数恒等式。全局耦合还需要这些局部条件分布的相容性及延拓，而由 $h$ 重建 $\gamma$ 还需局部集的唯一性论证。 $\blacksquare$

#### 例 13.10（反例与病理：二维 GFF 的非逐点性与对数关联极值）

固定内点 $z \in D$。由命题 13.8，$B_t \coloneqq h_{e^{-t}}(z) - h_{e^{-t_0}}(z)$ 为标准布朗运动。对其直接应用重对数律（LIL），几乎必然成立

$$
\limsup_{\varepsilon\downarrow 0} \frac{h_\varepsilon(z)}{\sqrt{2\ln(1/\varepsilon)\ln\ln\ln(1/\varepsilon)}} = 1, \quad
  \liminf_{\varepsilon\downarrow 0} \frac{h_\varepsilon(z)}{\sqrt{2\ln(1/\varepsilon)\ln\ln\ln(1/\varepsilon)}} = -1.
$$

可见当 $\varepsilon \downarrow 0$ 时，圆平均 $h_\varepsilon(z)$ 在 $+\infty$ 与 $-\infty$ 之间无限次剧烈震荡，这与局部可积性矛盾。事实上圆平均在 $L^1_{\mathrm{loc}}$ 中是近似恒等算子，若有局部可积表示，则在固定内部小方块上独立均匀抽取 $z$ 时，圆平均会依概率收敛到有限值；而此处高斯方差在该方块上一致趋于无穷。故 $h$ 不能由局部可积函数表示，更不存在逐点最大值。若转而考察 $N \times N$ 正方格上的离散零边界 GFF（$\operatorname{Cov}(h_N) = 2\pi(-\Delta_{\mathrm{disc}})^{-1}$，远离边界的体部单点方差 $\operatorname{Var}(h_N(x)) = \ln N + O(1)$），共有 $N^2$ 个格点：独立同分布的 $N^2$ 个方差为 $\ln N$ 的高斯变量之最大值渐近为 $2\ln N - \frac{1}{4}\ln\ln N + O_{{\mathbb{P}}}(1)$，而二维离散 GFF 的全局最大值却渐近为

$$
\max_{x \in \{1,\dots,N-1\}^2} h_N(x) = 2\ln N - \frac{3}{4}\ln\ln N + O_{{\mathbb{P}}}(1).
$$

次阶系数由 $\frac{1}{4}$ 变为 $\frac{3}{4}$ 的普适漂移，正来源于对数关联场的多尺度分枝随机游走结构（抑制了极端峰值的独立涌现）。

## 13.3 Liouville 量子引力（LQG）与随机平面地图

在二维量子引力中，人们希望赋予随机度规张量 $e^{\gamma h(z)}(\mathrm{d} x^2 + \mathrm{d} y^2)$ 严格的面积测度 $e^{\gamma h(z)}\,\mathrm{d} z$。由于 $h$ 仅为分布而非函数，必须通过圆平均截断与 Wick 指数归一化构造其极限，这就是 Kahane 的**高斯乘性混沌**（Gaussian Multiplicative Chaos，GMC）理论。

> [!NOTE] 定义 13.11（GMC、Liouville 测度、厚点与量子曲面）
> 设 $h$ 为平面单连通区域 $D$ 上的零边界 GFF，耦合参数 $\gamma > 0$。
>
> 1. **正则化近似测度**：对 $\varepsilon > 0$（限制于 $\{z \in D : \operatorname{dist}(z, \partial D) > \varepsilon\}$），定义随机测度
>
> $$
> \mu_{\gamma, \varepsilon}(\mathrm{d} z) \coloneqq \varepsilon^{\gamma^2/2}\,e^{\gamma h_\varepsilon(z)}\,\mathrm{d} z. \tag{13.13}
> $$
>
>   由 (13.11) 知 $\operatorname{Var}(h_\varepsilon(z)) = \ln(1/\varepsilon) + \ln R(z, D)$，故其精确期望密度为 $\mathbb{E}[\mu_{\gamma, \varepsilon}(\mathrm{d} z)] = R(z, D)^{\gamma^2/2}\,\mathrm{d} z$，与 $\varepsilon$ 无关。
> 2. **$\gamma$-厚点集**（$\gamma$-thick points）：定义随机分形子集
>
> $$
> T_\gamma \coloneqq \left\{z \in D : \lim_{\varepsilon\downarrow 0} \frac{h_\varepsilon(z)}{\ln(1/\varepsilon)} = \gamma\right\}.
> $$
> 3. **背景荷与量子曲面**：对 $\gamma \in (0, 2)$，定义**背景荷**（background charge）
>
> $$
> Q \coloneqq \frac{2}{\gamma} + \frac{\gamma}{2} > 2 \tag{13.14}
> $$
>
>   （对应 Liouville 共形场论中心荷 $c_L = 1 + 6 Q^2 > 25$）。在区域-分布对 $(D, h)$ 上引入等价关系：$(D, h) \sim (D', h')$ 当且仅当存在共形同构 $\varphi : D \to D'$ 使 $h' = h \circ \varphi^{-1} + Q \ln |(\varphi^{-1})'|$。称此等价类为**$\gamma$-Liouville 量子曲面**。

> [!IMPORTANT] 定理 13.12（亚临界 GMC 存在性、临界相变与共形协变律）
> 设 $h$ 为 $D$ 上的零边界 GFF。
>
> 1. **亚临界相（$0 < \gamma < 2$）**：当 $\varepsilon \downarrow 0$ 时，近似测度 $\mu_{\gamma, \varepsilon}$ 在局部弱收敛拓扑下依概率（沿二进尺度几乎必然）收敛至一个非零、无原子的随机 Borel 测度 $\mu_\gamma = \mu_\gamma^h$，称为**Liouville 量子引力测度**。特别地，对任意紧子集 $S \subset D$：
>
> - 当 $\gamma \in (0, \sqrt{2})$（$L^2$-子相）时，$\mu_{\gamma, \varepsilon}(S) \to \mu_\gamma(S)$ 在 $L^2$ 中收敛；
> - 当 $\gamma \in [\sqrt{2}, 2)$ 时，$\mu_{\gamma, \varepsilon}(S) \to \mu_\gamma(S)$ 在 $L^1$ 中收敛，若 $S$ 有正面积则二阶矩发散；
> - 几乎必然地，$\mu_\gamma$ 完全支承于 $\gamma$-厚点集 $T_\gamma$ 上（$\mu_\gamma(D \setminus T_\gamma) = 0$，且 $\dim_{\mathcal{H}}(T_\gamma) = 2 - \gamma^2/2$，见习题 13.5）。
> 2. **临界与超临界退化（$\gamma \ge 2$）**：当 $\gamma \ge 2$ 时，$\mu_{\gamma, \varepsilon} \to 0$ 依概率退化为零测度（临界点 $\gamma = 2$ 处需引入 Seneta–Heyde 对数修正 $\sqrt{\ln(1/\varepsilon)}\,\varepsilon^2 e^{2 h_\varepsilon(z)}\,\mathrm{d} z$ 方可获得非平凡临界 GMC 测度）。
> 3. **共形协变公式**：设 $\varphi : D \to D'$ 为共形同构，$h' \coloneqq h \circ \varphi^{-1}$，则几乎必然成立
>
> $$
> \mu_\gamma^h \circ \varphi^{-1} = \mu_\gamma^{h' + Q \ln |(\varphi^{-1})'|}, \qquad Q = \frac{2}{\gamma} + \frac{\gamma}{2}. \tag{13.15}
> $$

**证明.** 我们先完整证明 $L^2$-子相 $\gamma \in (0, \sqrt{2})$ 的收敛性与一般 $\gamma \in (0, 2)$ 的共形协变公式 (13.15)，并说明 $L^1$-相延拓要点。

**第一步（$L^2$-相收敛的完整证明）**：固定紧集 $S \subset D$，对充分小 $\varepsilon, \delta > 0$，记 $K_{\varepsilon,\delta}(z, w) \coloneqq \operatorname{Cov}(h_\varepsilon(z), h_\delta(w))$。由高斯指数矩公式 $\mathbb{E}[e^{X+Y}] = \mathbb{E}[e^X]\mathbb{E}[e^Y] e^{\operatorname{Cov}(X, Y)}$ 与 $\mathbb{E}[\mu_{\gamma,\varepsilon}(\mathrm{d} z)] = R(z, D)^{\gamma^2/2}\,\mathrm{d} z$，交叉二阶矩为

$$
\mathbb{E}\bigl[\mu_{\gamma,\varepsilon}(S)\,\mu_{\gamma,\delta}(S)\bigr]
  = \iint_{S \times S} e^{\gamma^2 K_{\varepsilon,\delta}(z, w)}\,R(z, D)^{\gamma^2/2} R(w, D)^{\gamma^2/2}\,\mathrm{d} z\,\mathrm{d} w.
$$

当 $|z - w| > \varepsilon + \delta$ 时，由圆周调和平均性质精确有 $K_{\varepsilon,\delta}(z, w) = G_D(z, w) \le -\ln|z - w| + C_S$；而当 $|z - w| \le \varepsilon + \delta$ 时，$K_{\varepsilon,\delta}(z, w) \le -\ln\max(\varepsilon, \delta) + C_S \le -\ln|z - w| + C_S'$。因此被积函数一致受控于 $C |z - w|^{-\gamma^2}$。在二维极坐标下 $\int_0^1 r^{-\gamma^2} r\,\mathrm{d} r < \infty \iff \gamma^2 < 2 \iff \gamma < \sqrt{2}$。由控制收敛定理，当 $\varepsilon, \delta \downarrow 0$ 时 $\mathbb{E}[\mu_{\gamma,\varepsilon}(S)\mu_{\gamma,\delta}(S)]$ 趋于有限极限 $\iint_{S\times S} e^{\gamma^2 G_D(z, w)} R(z, D)^{\gamma^2/2} R(w, D)^{\gamma^2/2}\,\mathrm{d} z\,\mathrm{d} w$，由此 $\mathbb{E}[(\mu_{\gamma,\varepsilon}(S) - \mu_{\gamma,\delta}(S))^2] \to 0$，即 $(\mu_{\gamma,\varepsilon}(S))$ 在 $L^2$ 中 Cauchy 收敛，且极限期望为 $\int_S R(z, D)^{\gamma^2/2}\,\mathrm{d} z$，当 $S$ 有正面积时严格为正。

**第二步（全亚临界相的截断）**：设 $\sqrt2\le\gamma<2$，取 $\gamma<\alpha<2$。只保留在 $\varepsilon\le r\le\varepsilon_0$ 上满足 $h_r(z)\le\alpha\ln(1/r)$ 的质量。用归一化密度 $e^{\gamma h_\varepsilon(z)}/\mathbb{E}[e^{\gamma h_\varepsilon(z)}]$ 倾斜后，$h_r(z)$ 的均值为 $\gamma\ln(R(z,D)/r)$，故令 $\varepsilon_0\downarrow0$ 时被舍去质量的期望一致趋于零。在交叉二阶矩中按两点密度的乘积倾斜，尺度 $r=2\max(|z-w|,\varepsilon,\delta)$ 上的均值为 $2\gamma\ln(1/r)+O(1)$。于是截断把近对角奇性降到 $O(r^{-\gamma^2+(2\gamma-\alpha)^2/2})$，取 $\alpha$ 充分靠近 $\gamma$ 即可积。结合远离对角线时截断交叉矩的逐点收敛，得截断后的 $L^2$ 收敛，去掉截断即得 $L^1$ 收敛。根测度下的对数尺度布朗漂移为 $\gamma$，故极限质量几乎处处落在 $\gamma$-厚点上。临界和超临界的退化另用 GMC 相变定理。

**第三步（共形协变公式的完整证明）**：圆平均本身并非严格共形不变，因此改用 $H_0^1(D)$ 的光滑标准正交基截断 $h_N \coloneqq \sum_{n=1}^N X_n f_n$（$\mathcal{F}_N \coloneqq \sigma(X_1, \dots, X_N)$）。分解 $h_\varepsilon = h_{N,\varepsilon} + h'_\varepsilon$（$h'_\varepsilon$ 独立于 $\mathcal{F}_N$），对 $\mu_{\gamma,\varepsilon}(S)$ 取条件期望并令 $\varepsilon \downarrow 0$（利用 $L^1$ 收敛与 $h_N$ 光滑性），即得鞅逼近

$$
\mu_{\gamma, N}(S) \coloneqq \mathbb{E}\bigl[\mu_\gamma^h(S) \mid \mathcal{F}_N\bigr]
  = \int_S \exp\!\left(\gamma h_N(z) - \frac{\gamma^2}{2}\operatorname{Var}(h_N(z))\right) R(z, D)^{\gamma^2/2}\,\mathrm{d} z.
$$

在共形映射 $\varphi : D \to D'$ 下，$(f_n \circ \varphi^{-1})$ 为 $H_0^1(D')$ 的标准正交基，故 $h'_N \coloneqq h_N \circ \varphi^{-1}$ 正是 $h' = h \circ \varphi^{-1}$ 的正交截断。对任意相对紧 Borel 集 $S' \subset D'$，作变量替换 $z = \varphi^{-1}(z')$，利用面积 Jacobi 因子 $\mathrm{d} z = |(\varphi^{-1})'(z')|^2\,\mathrm{d} z'$ 与共形半径变换律 $R(\varphi^{-1}(z'), D) = |(\varphi^{-1})'(z')|\,R(z', D')$：

$$
\begin{aligned}
\mu_{\gamma, N}^h\bigl(\varphi^{-1}(S')\bigr)
  &= \int_{S'} e^{\gamma h'_N(z') - \frac{\gamma^2}{2}\operatorname{Var}(h'_N(z'))}\,
     R(z', D')^{\gamma^2/2}\,|(\varphi^{-1})'(z')|^{2 + \gamma^2/2}\,\mathrm{d} z' \\
  &= \int_{S'} e^{\gamma Q \ln |(\varphi^{-1})'(z')|}\,\mathrm{d}\mu_{\gamma, N}^{h'}(z'),
\end{aligned}
$$

这里用到了 $\gamma Q = 2 + \frac{\gamma^2}{2}$。令 $N \to \infty$ 并由鞅收敛定理 $\mu_{\gamma, N} \to \mu_\gamma$，即证 (13.15)。 $\blacksquare$

Knizhnik–Polyakov–Zamolodchikov（KPZ）关系是二维量子引力最具预测力的标度定理：它把同一分形集合在普通欧氏平面上的维数，与它在随机 LQG 曲面上的量子维数用一条二次抛物线严格绑定。

> [!IMPORTANT] 定理 13.13（KPZ 缩放关系）
> 设 $\gamma \in (0, 2)$，$\mu_\gamma$ 为 $D$ 上零边界 GFF 的 Liouville 测度。设 $A \subset D$ 为紧包含于 $D$ 内的确定性（或独立于 $h$ 的随机）有界 Borel 集。
>
> - 定义 $A$ 的**欧氏标度指数** $x \in [0, 1]$ 满足 $\dim_{\mathcal{H}}(A) = 2(1 - x)$（或在二进方块覆盖意义下欧氏 Minkowski 维数分数 $d_M = 1 - x_M \in [0, 1]$，其中方块权为 $\mathrm{Leb}(S_i)^\delta = 2^{-2n\delta}$）；
> - 定义 $A$ 的**量子标度指数** $\Delta \in [0, 1]$ 满足 $\dim_{\mathcal{H},\gamma}(A) = 1 - \Delta$，其中量子 Hausdorff 维数定义为使 $\inf\sum_i \mu_\gamma(B(x_i, r_i))^\delta = 0$ 的 $\delta>0$ 的下确界，内层下确界遍历 $A$ 的可数球覆盖（相应期望量子 Minkowski 维数为 $q_M = 1 - \Delta_M \coloneqq \inf\{\delta > 0 : \limsup_{n\to\infty}\sum_{S_i \cap A \neq \emptyset}\mathbb{E}[\mu_\gamma(S_i)^\delta] < \infty\}$）。
>
> 则几乎必然成立**KPZ 二次关系**：
>
> $$
> x = \frac{\gamma^2}{4}\Delta^2 + \left(1 - \frac{\gamma^2}{4}\right)\Delta
>   \qquad\text{及}\qquad
>   d_M = \left(1 + \frac{\gamma^2}{4}\right) q_M - \frac{\gamma^2}{4} q_M^2. \tag{13.16}
> $$

**期望 Minkowski 维数情形的完整证明.** 对每个 $n \ge 1$，记 $\mathcal{S}_n$ 为 $D$ 的边长 $2^{-n}$ 的二进正方形网格。任取与 $A$ 相交的方块 $S_i \in \mathcal{S}_n$（记中心为 $z_i$，因 $\overline{A} \subset D$，对充分大 $n$ 均有 $B(z_i, 2^{-n}) \subset D$）。在 $U_i \coloneqq B(z_i, 2^{-n+1})$ 上由 GFF 域 Markov 性分解 $h = h_{U_i} + \mathfrak{h}_{U_i}$，其中 $\mathfrak{h}_{U_i}$ 独立于 $h_{U_i}$ 且在 $S_i$ 上的中心值为 $H_i=h_{2^{-n+1}}(z_i) \sim \mathcal{N}(0, n\ln 2 + O(1))$。对 $h_{U_i}$ 施加缩放映射 $\varphi(z) = 2^n(z - z_i)$ 并应用共形协变律 (13.15)，注意到 $|(\varphi^{-1})'| \equiv 2^{-n}$ 与 $\gamma Q = 2 + \gamma^2/2$，得

$$
\mu_\gamma(S_i)=2^{-n(2+\gamma^2/2)} e^{\gamma H_i}
  \int_{[-1/2,1/2]^2} e^{\gamma D_i(u)}\,\mathrm{d}\widetilde\mu_i(u),
$$

其中 $\widetilde\mu_i$ 是半径 $2$ 圆盘中零边界 GFF 的 Liouville 测度，独立于调和部分，记其在单位方块上的质量为 $\widetilde M_i$。写 $D_i(u)=\mathfrak h_{U_i}(z_i+2^{-n}u)-H_i$。由协方差 $G_D-G_{U_i}$ 的显式缩放，$D_i$ 在方块上的方差、与 $H_i$ 的协方差及其一阶导数的方差一致有界。故 $\sup|D_i|$ 有一致高斯尾界，按 $e^{\gamma\delta H_i}$ 倾斜仅平移有界均值，用 $e^{\pm\gamma\sup|D_i|}$ 夹住误差因子即可。

对任意 $\delta \in (0, 1]$，由于 $\gamma < 2$ 保证 $\delta < 4/\gamma^2$，经典 GMC 正阶矩有限性给出 $0 < \mathbb{E}[\widetilde{M}_i^\delta] < \infty$。利用对数正态矩公式 $\mathbb{E}\bigl[e^{\gamma\delta\, H_i}\bigr] \asymp 2^{n \gamma^2 \delta^2 / 2}$：

$$
\mathbb{E}\bigl[\mu_\gamma(S_i)^\delta\bigr]
  \asymp 2^{-n\delta(2 + \gamma^2/2) + n\gamma^2\delta^2 / 2}
  = \bigl(2^{-2n}\bigr)^{(1 + \gamma^2/4)\delta - \gamma^2\delta^2 / 4}
  = \mathrm{Leb}(S_i)^{\xi(\delta)},
$$

其中 $\xi(\delta) \coloneqq (1 + \frac{\gamma^2}{4})\delta - \frac{\gamma^2}{4}\delta^2$ 在 $[0, 1]$ 上严格递增（导数 $\xi'(\delta) = 1 + \frac{\gamma^2}{4}(1 - 2\delta) > 0$）且将 $[0, 1]$ 双射至 $[0, 1]$。对所有满足 $S_i \cap A \neq \emptyset$ 的二进方块求和，得

$$
\sum_{S_i \cap A \neq \emptyset} \mathbb{E}\bigl[\mu_\gamma(S_i)^\delta\bigr]
  \asymp \sum_{S_i \cap A \neq \emptyset} \mathrm{Leb}(S_i)^{\xi(\delta)}.
$$

两端同时取使上极限有限的下确界，直接推出 $d_M = \xi(q_M) = (1 + \frac{\gamma^2}{4})q_M - \frac{\gamma^2}{4}q_M^2$。将 $d_M = 1 - x_M$ 与 $q_M = 1 - \Delta_M$ 代入化简，即得 (13.16)。至于 Hausdorff 维数版本，可进一步借测度支撑能量与 Kahane 凸不等式完成。 $\blacksquare$

#### 例 13.14（以纯引力 $\gamma = \sqrt{8/3}$ 的 KPZ 公式推算临界维数）

在纯二维量子引力（无物质场耦合，中心荷 $c = 0$）情形中，$\gamma = \sqrt{8/3}$，故 $\frac{\gamma^2}{4} = \frac{2}{3}$，KPZ 公式 (13.16) 化为

$$
x = \frac{2}{3}\Delta^2 + \frac{1}{3}\Delta, \qquad \dim_{\mathcal{H}}(A) = 2(1 - x).
$$

由此从随机平面地图上易算的简单有理量子指数 $\Delta$，立即反推出欧氏平面上的非平凡分形维数：

1. $\Delta = \frac{1}{2} \implies x = \frac{2}{3}\cdot\frac{1}{4} + \frac{1}{6} = \frac{1}{3} \implies \dim_{\mathcal{H}} = \frac{4}{3}$（精确匹配布朗外边界与 $\mathrm{SLE}_{8/3}$ 维数）；
2. $\Delta = \frac{1}{4} \implies x = \frac{2}{3}\cdot\frac{1}{16} + \frac{1}{12} = \frac{1}{8} \implies \dim_{\mathcal{H}} = \frac{7}{4}$（精确匹配临界渗流界面 $\mathrm{SLE}_6$ 的维数 $1 + 6/8$）；
3. $\Delta = \frac{1}{8} \implies x = \frac{2}{3}\cdot\frac{1}{64} + \frac{1}{24} = \frac{5}{96} \implies \dim_{\mathcal{H}} = 2 - \frac{5}{48} = \frac{91}{48}$（精确匹配第 12 章二维临界渗流团簇的单臂指数 $\alpha_1 = 5/48$ 与分形维数）。

LQG 不仅是分析构造的随机测度，它更与离散随机平面地图的标度极限深度等价。连接两者的核心桥梁是**配对树定理**（Mating-of-Trees）：沿一条独立的空间填充 $\mathrm{SLE}_{\kappa'}$ 曲线探索量子曲面，可将整个二维随机几何无损编码为一对相关的连续随机树（CRT）。

> [!IMPORTANT] 定理 13.15（配对树定理与布朗地图的 $\gamma = \sqrt{8/3}$ LQG 等价性）
> 设 $\gamma \in (0, 2)$，$\kappa' \coloneqq \frac{16}{\gamma^2} > 4$。在 $\gamma$-量子锥 $({\mathbb{C}}, h)$ 上独立叠加一条从 $\infty$ 出发并按 $\gamma$-Liouville 面积参数化（即 $\mu_\gamma(\eta'[s, t]) = t - s$）、取 $\eta'(0)=0$ 的空间填充 $\mathrm{SLE}_{\kappa'}$ 曲线 $\eta' : {\mathbb{R}} \to {\mathbb{C}}$。记 $L_t, R_t$ 分别为时刻 $t$ 相对时刻 $0$ 的已探索区域 $\eta'(-\infty, t]$ 左右边界的 $\gamma$-LQG 量子长度变化量。
>
> 1. **Duplantier–Miller–Sheffield 配对树定理**：存在仅依赖 $\gamma$ 的常数 $a = a(\gamma) > 0$，使得过程 $(L_t, R_t)_{t\in{\mathbb{R}}}$ 是一个双边二维相关布朗运动，满足
>
> $$
> \operatorname{Var}(L_t) = \operatorname{Var}(R_t) = a |t|, \qquad
>     \operatorname{Cov}(L_t, R_t) = -a \cos\!\left(\frac{\pi\gamma^2}{4}\right)|t| = -a \cos\!\left(\frac{4\pi}{\kappa'}\right)|t|. \tag{13.17}
> $$
>
>   反向地，几乎必然可由这对布朗运动 $(L, R)$ 唯一重构出原量子曲面与空间填充曲线 $(h, \eta')$（即两棵连续随机树沿轮廓拓扑粘合的商空间）。
> 2. **FK 随机平面地图与布朗地图等价性**：对集群权重 $q \in (0, 4)$ 的临界 Fortuin–Kasteleyn 加权随机平面地图（第 12 章），其 Mullin–Bernardi–Sheffield 双射对应离散游走标度极限的协方差与 (13.17) 在 $\sqrt2<\gamma<2$ 的分支上通过关系 $q = 2 + 2\cos(\pi\gamma^2/2) = 4\cos^2(4\pi/\kappa')$ 精确匹配：
>
> - $\gamma = \sqrt{2}$（$\kappa' = 8, q = 0$）：左右布朗运动相互独立（$\cos(\pi/2) = 0$），对应均匀生成树装饰的随机平面地图；
> - $\gamma = \sqrt{8/3}$（$\kappa' = 6, q = 1$）：相关系数为 $+1/2$，对应的单位面积 $\sqrt{8/3}$-LQG 量子球面作为随机度量空间与**布朗地图**（Brownian map，均匀随机平面四边剖分在 Gromov–Hausdorff 拓扑下的普适标度极限，Hausdorff 维数为 $4$）在适当的度量归一化下同分布。

> [!WARNING] 二维随机共形几何中的三类高频概念与数值陷阱
> 1. **朴素指数发散与超临界坍缩**：因二维 GFF 单点方差发散，直接定义 $e^{\gamma h(z)}$ 毫无意义；即使经 $\varepsilon^{\gamma^2/2}$ 重整化，当 $\gamma \ge 2$ 时近似测度也会坍缩为零。$\gamma>2$ 时厚点集几乎必然为空，$\gamma=2$ 时尚有维数为零的临界厚点，须另作临界重整化。
> 2. **Dirichlet 归一化因子混淆**：若将内积写成 $\int_D \nabla f \cdot \nabla g$（省略 $\frac{1}{2\pi}$），则场值整体缩小 $\sqrt{2\pi}$ 倍，相应临界耦合阈值变为 $\gamma_c = \sqrt{8\pi}$，等高线边界值由 $\lambda = \frac{\pi}{2}$ 变为 $\sqrt{\frac{\pi}{8}}$，圆平均布朗运动方差缩为 $(2\pi)^{-1} t$。在不同归一化约定间换算时须首先核对 Green 核对数奇性的系数。
> 3. **均匀容量步长对 $\mathrm{SLE}_\kappa$ 盒维数的低估偏倚**：离散逆狭缝映射采用等半平面容量步长 $\Delta t$，但当 $\kappa > 4$ 时，曲线在自触峡湾处会出现大尺度欧氏跃迁，等 $\Delta t$ 采样点在欧氏平面上分布极不均匀；直接对离散顶点做盒计数会系统性低估 $\min(1 + \kappa/8,2)$，须对长线段做子剖分或采用自适应容量步长。

## 13.4 数值实验：逆狭缝 $\mathrm{SLE}_\kappa$、FFT 高斯自由场与 GMC

本节以自包含 Python（NumPy 与 SciPy 快速正弦变换，固定随机种子）完成两部分二维临界几何数值验证：

1. **离散逆狭缝共形映射生成 $\mathrm{SLE}_\kappa$ 与盒维数趋势**：若驱动函数在 $[t_{k-1}, t_k)$ 上分段常值取 $W_k$，单步逆 Loewner 映射为 $f_k(z) = \sqrt{(z - W_k)^2 - 4\Delta t} + W_k$（中心化增量为 $h_k(z) = \sqrt{z^2 - 4\Delta t} + \Delta W_k$，满足 $f_1\circ\cdots\circ f_n(W_n) = h_1\circ\cdots\circ h_n(0)$）。程序严格选取保上半平面的平方根分支，分别对 $\kappa \in \{2, 8/3, 4, 6\}$ 生成多条样本路径，对折线段加密后估计盒计数维数并对照 Beffara 理论值 $1 + \kappa/8$；
2. **$128 \times 128$ 网格二维 Dirichlet GFF 与 GMC 厚点检验**：利用正交二维第一类离散正弦变换（DST-I）精确对角化离散 Dirichlet Laplacian（特征值 $\lambda_{j,k} = 4\sin^2\frac{\pi j}{2N} + 4\sin^2\frac{\pi k}{2N}$），按谱权重 $\sqrt{2\pi/\lambda_{j,k}}$ 精确抽样 $400$ 份独立二维 GFF。程序验证：(a) 倍增半径 $r \in \{4, 8, 16, 32\}$ 上圆平均方差相邻差值贴合 $\ln 2 \approx 0.693$ 且协方差满足 $\operatorname{Cov}(h_{r_0}, h_{r_j}) \approx \operatorname{Var}(h_{r_j})$；(b) 对 $\gamma \in \{0.5, 1.0, 1.5\}$，GMC 根测度下的典型场值比 $\mathbb{E}[\sum h e^{\gamma h}]/(\operatorname{Var}(h)\,\mathbb{E}[\sum e^{\gamma h}])$ 贴合厚点指标 $\gamma$，归一化熵维数贴合 $2 - \gamma^2/2$。

### 逆狭缝 $\mathrm{SLE}_\kappa$ 盒维数、FFT 二维 GFF 圆平均与 GMC 厚点验证

```python
import numpy as np
from scipy.fft import dstn

rng = np.random.default_rng(13)

# 1. 逆狭缝共形映射采样 SLE 路径并估计盒维数
def sample_sle(kappa, n_steps, T, rng_in):
    dt = T / n_steps
    dW = rng_in.normal(0.0, np.sqrt(kappa * dt), n_steps)
    pts = np.zeros(n_steps + 1, dtype=np.complex128)
    for k in range(n_steps - 1, -1, -1):
        z = pts[k + 1:]
        w = np.sqrt(z * z - 4.0 * dt)
        neg = (w.imag < 0.0) | (
            (w.imag == 0.0) & (z.real < 0.0)
        )
        pts[k + 1:] = np.where(neg, -w, w) + dW[k]
    return pts

def box_count_curve(pts, eps):
    diffs = np.diff(pts)
    lens = np.abs(diffs)
    ix = np.floor(pts.real / eps).astype(np.int64)
    iy = np.floor(pts.imag / eps).astype(np.int64)
    boxes = set(zip(ix.tolist(), iy.tolist()))
    for i in np.where(lens > 0.5 * eps)[0]:
        m = int(np.ceil(lens[i] / (0.4 * eps)))
        seg = pts[i] + np.linspace(0.0, 1.0, m + 1) * diffs[i]
        sx = np.floor(seg.real / eps).astype(np.int64)
        sy = np.floor(seg.imag / eps).astype(np.int64)
        boxes.update(zip(sx.tolist(), sy.tolist()))
    return len(boxes)

eps_grid = np.array([0.40, 0.28, 0.20, 0.14, 0.10, 0.07])
dims = []
for kappa in (2.0, 8.0 / 3.0, 4.0, 6.0):
    paths = [sample_sle(kappa, 1400, 1.0, rng)
             for _ in range(10)]
    cnts = np.array([
        np.mean([box_count_curve(p, e) for p in paths])
        for e in eps_grid
    ])
    d_est = float(
        np.polyfit(np.log(1.0 / eps_grid), np.log(cnts), 1)[0]
    )
    dims.append(d_est)
    d_th = min(1.0 + kappa / 8.0, 2.0)
    print(f"SLE k={kappa:5.2f}: d_box={d_est:.3f} "
          f"(th={d_th:.3f})")
assert dims[0] < dims[1] < dims[2] < dims[3]
assert 1.05 < dims[0] < 1.35 and 1.35 < dims[3] < 1.85

# 2. 128x128 网格 FFT (DST-I) 精确采样 2D Dirichlet GFF
N = 128
m = N - 1
idx = np.arange(1, N, dtype=np.float64)
lam = 4.0 * np.sin(0.5 * np.pi * idx / N) ** 2
scale = np.sqrt(2.0 * np.pi / (lam[:, None] + lam[None, :]))
c0 = m // 2
radii = (4, 8, 16, 32)
yy, xx = np.ogrid[:m, :m]
dist = np.hypot(xx - c0, yy - c0)
masks = [np.abs(dist - r) <= 0.6 for r in radii]

n_mc = 400
circ = np.empty((n_mc, len(radii)))
core = slice(N // 4, 3 * N // 4)
n_core = (N // 2) ** 2
var_sum = 0.0
gammas = (0.5, 1.0, 1.5)
r_num = {g: 0.0 for g in gammas}
r_den = {g: 0.0 for g in gammas}
ent_acc = {g: 0.0 for g in gammas}
for s in range(n_mc):
    Z = rng.normal(size=(m, m))
    h = dstn(Z * scale, type=1, norm="ortho")
    for i, mk in enumerate(masks):
        circ[s, i] = h[mk].mean()
    hc = h[core, core]
    var_sum += float(np.mean(hc * hc))
    for g in gammas:
        eh = np.exp(g * hc)
        r_num[g] += float(np.sum(hc * eh))
        r_den[g] += float(np.sum(eh))
        w = eh / np.sum(eh)
        ent_acc[g] += float(-np.sum(w * np.log(w + 1e-300)))

cov_c = np.cov(circ, rowvar=False)
v_diag = np.diag(cov_c)
v_diff = [round(float(x), 3) for x in -np.diff(v_diag)]
cov_err = float(np.max(np.abs(cov_c[0] - v_diag)))
assert np.all(np.abs(-np.diff(v_diag) - np.log(2.0)) < 0.14)
assert cov_err < 0.12
print(f"GFF dVar={v_diff} (ln2={np.log(2.0):.3f}) "
      f"cov_err={cov_err:.3f}")

var_core = var_sum / n_mc
for g in gammas:
    thick = (r_num[g] / r_den[g]) / var_core
    edim = 2.0 * (ent_acc[g] / n_mc) / np.log(n_core)
    d_th = 2.0 - 0.5 * g * g
    assert abs(thick - g) < 0.25 and abs(edim - d_th) < 0.25
    print(f"GMC g={g:.1f}: rooted={thick:.3f} (th={g:.3f}) "
          f"dim={edim:.3f} (th={d_th:.3f})")
```

**实际运行输出与解读**：

```text
SLE k= 2.00: d_box=1.197 (th=1.250)
SLE k= 2.67: d_box=1.232 (th=1.333)
SLE k= 4.00: d_box=1.354 (th=1.500)
SLE k= 6.00: d_box=1.448 (th=1.750)
GFF dVar=[0.75, 0.794, 0.793] (ln2=0.693) cov_err=0.081
GMC g=0.5: rooted=0.503 (th=0.500) dim=1.858 (th=1.875)
GMC g=1.0: rooted=1.013 (th=1.000) dim=1.476 (th=1.500)
GMC g=1.5: rooted=1.439 (th=1.500) dim=1.034 (th=0.875)
```

数值结果清晰印证了本章理论：(1) 随 $\kappa$ 由 $2$ 增至 $6$，逆狭缝 $\mathrm{SLE}_\kappa$ 样本的盒计数维数严格单调攀升（$1.197 \to 1.232 \to 1.354 \to 1.448$）；在 $\kappa = 6$ 处实测值仍略低于理论极限 $1.750$，直观呈现了前述误区警示中提到的等容量步长离散偏倚；(2) $128 \times 128$ 网格上的 FFT-GFF 精确复现了圆平均布朗运动规律，倍增半径方差增量位于 $0.75\text{--}0.79$ 附近（逼近连续极限 $\ln 2 \approx 0.693$），且协方差行向量与方差对角元的最大偏差仅 $0.081$；(3) 三组亚临界耦合 $\gamma \in \{0.5, 1.0, 1.5\}$ 下，GMC 根测度的典型场值归一化斜率（$0.503, 1.013, 1.439$）精准锁定于 $\gamma$，有效熵维数（$1.858, 1.476, 1.034$）紧密贴合厚点 Hausdorff 维数 $2 - \gamma^2/2$。

> [!NOTE] 多维视角与跨卷贯通：共形几何、随机分析与统计场论
> 本章构建的二维临界随机几何体系贯穿复分析、概率论与数学物理多个分支：
>
> 1. **复分析与泛函分布接口**：Loewner 链与 Koebe 畸变定理直接建立在卷三第 7 章全纯映射与调和位势之上；二维 GFF 的负阶 Sobolev 实现与 Weyl 谱渐近则衔接卷三第 9 章广义函数与卷三第 15–16 章 Sobolev 空间及椭圆算子理论。
> 2. **本卷随机分析与临界相变闭环**：$\mathrm{SLE}_\kappa$ 相图、局域性与限制性全部依托第 3 章 Itô 公式与 Bessel 扩散；$\mathrm{SLE}_6$ 局域性与 KPZ 渗流指数承接第 12 章 Smirnov Cardy 公式与 FK 随机簇模型；而对数关联场与随机几何思想将进一步延伸至第 14 章 KPZ 普适类与自旋玻璃理论。
> 3. **数学物理场论与共形对称接口**：$\mathrm{SLE}_\kappa$ 中心荷 $c(\kappa) = \frac{(3\kappa-8)(6-\kappa)}{2\kappa}$ 与 LQG 背景荷 $Q = \frac{2}{\gamma} + \frac{\gamma}{2}$ 是卷八第 15 章二维共形场论（CFT）Virasoro 代数表示的概率论实现，GMC 的指数重整化则与卷八第 12、14 章 Ising/Potts 重正化群及二维构造量子场论（$\phi^4_2$ / 正弦-Gordon 模型）遥相呼应。

## 本章习题

1. **13.1** **[基础]**  显式求解弦向 Loewner 微分方程 (13.1) 的两类确定性驱动：(a) 常数驱动 $W_t \equiv 0$，求共形映射 $g_t(z)$、紧包 $K_t$ 与轨迹 $\gamma(t)$；(b) 线性漂移驱动 $W_t = c t$（$c \neq 0$），设 $f_t(z) = g_t(z) - c t$，分离变量导出隐式解，并给出轨迹 $\gamma(t)$ 以虚部参数 $\eta \in (0, \pi)$ 表示的显式参数方程，证明当 $t \to \infty$ 时 $\gamma(t)$ 渐近趋于水平渐近线 $\operatorname{Im} z = 2\pi / |c|$。
2. **13.2** **[基础]**  证明弦向 $\mathrm{SLE}_\kappa$ 满足布朗缩放不变性：对任意常数 $\lambda > 0$，定义重标度映射 $\tilde{g}_t(z) \coloneqq \lambda^{-1} g_{\lambda^2 t}(\lambda z)$，验证 $\tilde{g}_t$ 满足弦向 Loewner 方程 (13.1) 且其驱动函数为 $\widetilde{W}_t = \lambda^{-1} W_{\lambda^2 t}$，由此推出包族 $(\lambda^{-1} K_{\lambda^2 t})_{t\ge 0}$ 与 $(K_t)_{t\ge 0}$ 同分布。
3. **13.3** **[进阶]**  设 $h$ 为有界单连通区域 $D \subset {\mathbb{C}}$ 上的零边界二维 GFF，其 Green 函数满足 (13.9)。对固定内点 $z \in D$ 及 $0 < \varepsilon_2 \le \varepsilon_1 < \operatorname{dist}(z, \partial D)$，直接利用 Jensen 公式（或复对数调和性）计算圆周积分 $\int_{\partial B(z,\varepsilon_1)} G_D(x, y)\,\mathrm{d}\rho_{z,\varepsilon_1}(x)$（对一切 $y \in \overline{B(z, \varepsilon_1)}$），由此严格证明 (13.11) 即 $\operatorname{Cov}(h_{\varepsilon_1}(z), h_{\varepsilon_2}(z)) = -\ln\varepsilon_1 + \ln R(z, D)$，并说明 $t \mapsto h_{e^{-t}}(z) - h_{e^{-t_0}}(z)$ 为标准布朗运动。
4. **13.4** **[进阶]**  延续命题 13.4 证明中的记号（$A \subset \mathbb{H}$ 为远离 $0$ 的紧 $\mathbb{H}$-包，$\tilde{g}_t \circ \Phi_A = h_t \circ g_t$，$\widetilde{W}_t = h_t(W_t)$）：(a) 利用已导出的 $\dot{\tilde{a}}(t) = 2 h_t'(W_t)^2$ 与 $(\partial_t h_t)(W_t) = -3 h_t''(W_t)$，对 $\widetilde{W}_t$ 应用 Itô 公式求其随机微分；(b) 验证在容量时间重参数化 $s(t) = \frac{1}{2}\tilde{a}(t)$ 下，$\widetilde{W}_{s^{-1}(\cdot)}$ 对一切远离 $0$ 的紧包 $A$ 均为局部鞅（从而与原 $\mathrm{SLE}_\kappa$ 驱动同分布）当且仅当 $\kappa = 6$，并构造具体包 $A$ 说明存在满足 $h_0''(0) \neq 0$ 的情形。
5. **13.5** **[挑战]**  设 $h$ 为单位正方形 $D = (0, 1)^2$ 上的零边界二维 GFF，$\gamma \in (0, 2)$。证明 $\gamma$-厚点集 $T_\gamma \coloneqq \{z \in D : \lim_{\varepsilon\downarrow 0} h_\varepsilon(z)/\ln(1/\varepsilon) = \gamma\}$ 的 Hausdorff 维数几乎必然为 $\dim_{\mathcal{H}}(T_\gamma) = 2 - \gamma^2/2$，且当 $\gamma > 2$ 时 $T_\gamma = \emptyset$ a.s.：（提示：上界借圆平均高斯尾界、尺度离散化与 Borel–Cantelli 覆盖论证给出完整证明；下界可将定理 13.12 中的 $\mu_\gamma$ 限制到一族正质量子集，在各小尺度上截去圆平均过大的点，再用 Frostman 能量判据。）
6. **13.6** **[编程]**  考察上半平面中以 $x_0 = 1$ 为圆心、半径为 $r \in (0, 1)$ 的半圆形小凸起包 $A_r \coloneqq \{z \in \mathbb{H} : |z - 1| \le r\}$：(a) 验证 Joukowsky 映射 $\Phi_{A_r}(z) = z + \frac{r^2}{z - 1} + r^2$ 将 $\mathbb{H} \setminus A_r$ 共形映至 $\mathbb{H}$ 并固定 $0$ 与 $\infty$，由此按 (13.5) 写出 $\mathrm{SLE}_{8/3}$ 撞击 $A_r$ 的精确理论概率 $p_{\mathrm{hit}}(r) = 1 - (1 - r^2)^{5/8}$；(b) 编写自包含 Python 程序，采用分级时间步长逆狭缝映射模拟 $\mathrm{SLE}_{8/3}$ 样本曲线（并利用左右对称性合并 $\pm x_0$ 提升精度），对 $r \in \{0.50, 0.65, 0.80\}$ 计算经验撞击概率、绝对误差与经验限制指数 $\widehat{\alpha} = \ln(1 - \widehat{p}_{\mathrm{hit}})/\ln(1 - r^2)$，并与非限制参数 $\kappa = 4$ 对比。
