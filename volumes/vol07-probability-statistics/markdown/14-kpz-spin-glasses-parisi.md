# 第 14 章 KPZ 普适类与自旋玻璃：SK 模型与 Parisi 公式

> [!TIP] 非平衡界面生长与无序阻挫系统中的普适极值统计
> 经典中心极限定理描述弱相关随机量之和在 $O(t^{1/2})$ 尺度上的高斯涨落；然而当系统引入非线性界面增长或长程竞争性无序耦合时，宏观极值与自由能的涨落结构发生本质跃迁。本章聚焦现代概率统计物理中两大非高斯普适范式：
>
> 1. **Kardar–Parisi–Zhang（KPZ）$1:2:3$ 普适类**：在一维非平衡随机界面生长、全非对称简单排斥过程（TASEP）与二维最后通过渗流（LPP）中，高度涨落按时间 $t^{1/3}$、横向关联长度按 $t^{2/3}$ 标度，在窄楔型初值和相应中心化与缩放下，单点分布收敛至第 11 章的 Tracy–Widom 律 $F_2$；多曲线耦合则导出具 $H$-布朗 Gibbs 重采样不变性的 KPZ 与 Airy 线系综，以及刻画任意初值演化的 KPZ 固定点；
> 2. **平均场自旋玻璃与 Parisi 理论**：在 Sherrington–Kirkpatrick（SK）全连接无序模型中，正负随机耦合引发严重阻挫，使退火估计与复本对称（RS）解在充分低温下因负熵矛盾而失效。借助 Guerra 高斯分部积分插值、Ruelle 概率级联（RPC）与复本对称破缺（RSB），可严格建立自由能极限的 Parisi 变分公式；而微扰诱发的 Ghirlanda–Guerra 恒等式进而迫使重叠矩阵满足超度量不等式 $R_{1,3} \ge \min(R_{1,2}, R_{2,3})$，揭示低温纯态空间的树状层级几何。

## 14.1 KPZ 方程、TASEP 与 Airy 线系综

### 14.1.1 KPZ 方程、$1:2:3$ 标度律与 Cole–Hopf 变换

在 $(1+1)$ 维随机界面生长中，高度场 $h(t, x)$ 同时受表面张力平滑项、斜率依赖的局部横向生长非线性项以及时空白噪声驱动。

> [!NOTE] 定义 14.1（KPZ 方程与 Cole–Hopf 解）
> 设 $\xi(t, x)$ 为 ${\mathbb{R}}_+ \times {\mathbb{R}}$ 上的高斯时空白噪声，形式协方差满足 $\mathbb{E}[\xi(t,x)\xi(s,y)] = \delta(t-s)\delta(x-y)$。**Kardar–Parisi–Zhang（KPZ）方程**（KPZ equation）形式写作
>
> $$
> \partial_t h = \frac{1}{2}\partial_x^2 h + \frac{1}{2}(\partial_x h)^2 + \xi. \tag{14.1}
> $$
>
> 由于白噪声使解的空间正则性局部接近布朗运动（Hölder 指数仅低于 $1/2$），导数 $\partial_x h$ 为负阶广义分布，二次项 $(\partial_x h)^2$ 在逐点意义下发散。通过**Cole–Hopf 变换**（Cole–Hopf transformation）$Z(t, x) \coloneqq e^{h(t, x)}$，方程 (14.1) 形式化归为具乘性白噪声的**随机热方程**（stochastic heat equation, SHE）：
>
> $$
> \partial_t Z = \frac{1}{2}\partial_x^2 Z + Z\xi. \tag{14.2}
> $$
>
> 在 Itô 温和解（Duhamel）意义下，对非零非负初值测度 $Z_0$（对每个 $a>0$ 满足 $\int e^{-a x^2}Z_0(\mathrm{d} x)<\infty$），(14.2) 在 $t>0$ 具有唯一严格正的连续解
>
> $$
> Z(t,x) = \int_{\mathbb{R}} p_t(x-y) Z_0(\mathrm{d} y)
>   + \int_0^t \int_{\mathbb{R}} p_{t-s}(x-y) Z(s,y)\,\xi(\mathrm{d} s,\mathrm{d} y),
> $$
>
> 其中 $p_t(z) \coloneqq (2\pi t)^{-1/2} e^{-z^2/(2t)}$ 为一维热核。由此定义的 $h(t,x) \coloneqq \ln Z(t,x)$ 称为 KPZ 方程的**Cole–Hopf 解**（Cole–Hopf solution）。两类典范初值分别为：**窄楔初值**（narrow wedge）$Z_0 = \delta_0$，以及**平坦初值**（flat）$Z_0 \equiv 1$（即 $h_0 \equiv 0$）。

从第 9 章奇异随机偏微分方程的正则性结构视角看，若仅将噪声沿空间卷积光滑化为 $\xi_\varepsilon$ 并求解重整化方程 $\partial_t h_\varepsilon = \frac{1}{2}\partial_x^2 h_\varepsilon + \frac{1}{2}\bigl((\partial_x h_\varepsilon)^2 - C_\varepsilon\bigr) + \xi_\varepsilon$，其中发散常数 $C_\varepsilon \asymp \varepsilon^{-1}$ 取磨光核的 $L^2$ 范数平方，对应对数变换中的 Itô 修正，则 $h_\varepsilon$ 在 $\varepsilon \downarrow 0$ 时的重整化极限恰与 Cole–Hopf 解 $h = \ln Z$ 一致。

> [!IMPORTANT] 命题 14.2（KPZ 方程的重整化标度分析与 $1:2:3$ 指数）
> 对实参数 $b, z \in {\mathbb{R}}$ 与 $\varepsilon > 0$，定义伸缩后的高度场
>
> $$
> h_{\varepsilon; b, z}(t, x) \coloneqq \varepsilon^b\, h(\varepsilon^{-z} t,\; \varepsilon^{-1} x).
> $$
>
> 则在分布意义下，$h_{\varepsilon; b, z}$ 满足带标度系数的 KPZ 方程
>
> $$
> \partial_t h_{\varepsilon; b, z}
>   = \frac{1}{2}\varepsilon^{2-z}\partial_x^2 h_{\varepsilon; b, z}
>   + \frac{1}{2}\varepsilon^{2-z-b}(\partial_x h_{\varepsilon; b, z})^2
>   + \varepsilon^{b - z/2 + 1/2}\tilde{\xi}, \tag{14.3}
> $$
>
> 其中 $\tilde{\xi}$ 与 $\xi$ 同分布。特别地，没有任何非平凡实数对 $(b, z)$ 能同时固定方程全部三项，但存在三类基本标度机制：
>
> 1. **Edwards–Wilkinson（EW）高斯标度**（$1:2:4$）：令非线性项为零并取 $b = 1/2, z = 2$，扩散项与噪声项保持不变；
> 2. **弱非线性与弱噪声标度**：分别在非线性项前乘 $\lambda_\varepsilon = \varepsilon^{1/2}$（配 $b=1/2, z=2$），或在噪声项前乘 $\beta_\varepsilon = \varepsilon^{1/2}$（配 $b=0, z=2$），KPZ 方程自身在标度变换下保持不变；
> 3. **KPZ 临界标度**（$1:2:3$）：取 $b = 1/2, z = 3/2$，令 $\mathcal{R}_\varepsilon h(t, x) \coloneqq \varepsilon^{1/2} h(\varepsilon^{-3/2} t, \varepsilon^{-1} x)$，此时空间布朗稳态（粗糙度指数 $b = 1/2$）与非线性斜率项系数同时不变，而方程化为
>
> $$
> \partial_t (\mathcal{R}_\varepsilon h)
>     = \frac{1}{2}\bigl(\partial_x (\mathcal{R}_\varepsilon h)\bigr)^2
>     + \frac{1}{2}\varepsilon^{1/2}\partial_x^2(\mathcal{R}_\varepsilon h)
>     + \varepsilon^{1/4}\tilde{\xi}. \tag{14.4}
> $$

**证明.** 由链式法则，$\partial_t h_{\varepsilon; b, z}(t, x) = \varepsilon^{b-z}(\partial_t h)(\varepsilon^{-z} t, \varepsilon^{-1} x)$，$\partial_x h_{\varepsilon; b, z} = \varepsilon^{b-1}\partial_x h$，$\partial_x^2 h_{\varepsilon; b, z} = \varepsilon^{b-2}\partial_x^2 h$。另一方面，对任意测试函数 $\varphi \in C_c^\infty({\mathbb{R}}_+ \times {\mathbb{R}})$，时空白噪声的协方差缩放满足

$$
\mathbb{E}\Bigl[\bigl\langle \xi(\varepsilon^{-z}\cdot, \varepsilon^{-1}\cdot), \varphi \bigr\rangle^2\Bigr]
  = \varepsilon^{z+1} \iint \varphi(t, x)^2\,\mathrm{d} t\,\mathrm{d} x,
$$

故 $\xi(\varepsilon^{-z} t, \varepsilon^{-1} x) \stackrel{d}{=} \varepsilon^{(z+1)/2}\tilde{\xi}(t, x)$。将上述四项代入 (14.1) 并整体乘以 $\varepsilon^{b-z}$，立即得到

$$
\partial_t h_{\varepsilon;b,z}
  = \frac{1}{2}\varepsilon^{2-z}\partial_x^2 h_{\varepsilon;b,z}
  + \frac{1}{2}\varepsilon^{2-z-b}(\partial_x h_{\varepsilon;b,z})^2
  + \varepsilon^{b-z/2+1/2}\tilde{\xi}.
$$

若要求三项指数同时为零，则需 $2-z=0$、$2-z-b=0$ 且 $b-z/2+1/2=0$，前两式推出 $z=2, b=0$，代入第三式得 $-1/2 \neq 0$，无解。分别核对 (1)–(3) 的指数代换即证：在 $b=1/2, z=3/2$ 时，非线性项指数 $2 - 3/2 - 1/2 = 0$，扩散项指数 $2 - 3/2 = 1/2$，噪声项指数 $1/2 - 3/4 + 1/2 = 1/4$。记时间尺度 $T \coloneqq \varepsilon^{-3/2}$，则空间尺度为 $\varepsilon^{-1} = T^{2/3}$、高度涨落尺度为 $\varepsilon^{-1/2} = T^{1/3}$，构成 $1:2:3$ 标度律（涨落 $T^{1/3}$、关联长度 $T^{2/3}$、时间 $T^1$）。 $\blacksquare$

### 14.1.2 TASEP、最后通过渗流（LPP）、RSK 对应与 Johansson 定理

KPZ 普适类的核心可积离散模型源于交互粒子系统与格点极值路径之间的精确耦合。

> [!NOTE] 定义 14.3（TASEP 与二维最后通过渗流（LPP））
> 1. **全非对称简单排斥过程**（totally asymmetric simple exclusion process, TASEP）：构型空间为 $\{0, 1\}^{\mathbb{Z}}$（$\eta_t(x)=1$ 表示格点 $x$ 有粒子，$0$ 表示空位）。每个粒子携带独立的速率 $1$ 指数时钟，时钟响起时若右邻格点 $x+1$ 为空则向右跳一步，否则跳跃被抑制。取**阶梯初值**（step initial condition）：$\eta_0(x) = \mathbf{1}_{\{x \le 0\}}$，自右向左将粒子编号为 $x_k(0) = 1 - k$（$k \ge 1$），定义时刻 $t$ 位于位置 $x$ 严格右侧的**积分粒子流**（integrated current）为 $N_t(x) \coloneqq \sum_{y > x} \eta_t(y)$。
> 2. **最后通过渗流**（last passage percolation, LPP）：在格点 ${\mathbb{Z}}_{>0}^2$ 上赋予独立同分布的非负随机权 $(w_{i,j})_{i,j\ge 1}$（典型取指数分布 $\mathrm{Exp}(1)$ 或几何分布 $\mathrm{Geom}(1-q)$）。对任意 $(M, N) \in {\mathbb{Z}}_{>0}^2$，记 $\Pi_{M,N}$ 为从 $(1,1)$ 到 $(M,N)$ 仅允许向右或向上步进的定向格点路径集合，定义**最后通过时间**为
>
> $$
> L(M, N) \coloneqq \max_{\pi \in \Pi_{M,N}} \sum_{(i,j)\in\pi} w_{i,j}. \tag{14.5}
> $$

LPP 的动态规划递推 $L(m, n) = \max\bigl(L(m-1, n), L(m, n-1)\bigr) + w_{m,n}$（边界取 $L(0, \cdot) = L(\cdot, 0) = 0$）与阶梯初值 TASEP 具有完全相同的等待时间逻辑：记 $T(m, n)$ 为第 $m$ 号粒子完成第 $n$ 次向右跳跃（从而抵达格点 $n + 1 - m$）的时刻，该跳跃必须在第 $m$ 号粒子完成第 $n-1$ 次跳跃且前驱第 $m-1$ 号粒子腾出目标格点（即完成第 $n$ 次跳跃）之后，再等待独立 $\mathrm{Exp}(1)$ 时钟 $w_{m,n}$ 方能发生。因此 $T(m, n) = L_{\mathrm{Exp}}(m, n)$ 逐样本精确成立。由此对任意 $x \in {\mathbb{Z}}$ 与 $t \ge 0$，恰有精确耦合恒等式

$$
N_t(x) = \max(0, -x) + \sum_{k \ge \max(1, 1-x)} \mathbf{1}\bigl\{L_{\mathrm{Exp}}(k, k+x) \le t\bigr\}, \tag{14.6}
$$

即对任何满足 $m > \max(0, -x)$ 的整数，事件 $\{N_t(x) \ge m\}$ 与 $\{L_{\mathrm{Exp}}(m, m+x) \le t\}$ 完全等价。

借助卷四第 19 章的 Robinson–Schensted–Knuth（RSK）对应，几何与指数 LPP 可精确映射到随机矩阵极值谱，从而给出 KPZ $1:2:3$ 标度与 Tracy–Widom 普适分布的首个严格证明。

> [!IMPORTANT] 定理 14.4（RSK 对应、极限形状与 Johansson 定理）
> 设 $(w_{i,j})_{i,j\ge 1}$ 独立同分布于 $\mathrm{Exp}(1)$，$L(M, N)$ 为 (14.5) 定义的指数最后通过时间。
>
> 1. **与复 Wishart 矩阵最大特征值的精确同分布**：对任意正整数 $M, N$，设 $X$ 为 $M \times N$ 标准复高斯矩阵（矩阵元独立，实部与虚部独立服从 $\mathcal{N}(0, 1/2)$，从而 $\mathbb{E}|X_{ij}|^2 = 1$），则
>
> $$
> L(M, N) \stackrel{d}{=} \lambda_{\max}(X^* X), \tag{14.7}
> $$
>
>   其中 $X^* X$ 属于 Laguerre 酉系综（$\mathrm{LUE}_{M,N}$）。
> 2. **Rost 极限形状（大数律）**：对任意实数 $x, y > 0$，几乎必然成立
>
> $$
> \lim_{n\to\infty} \frac{L(\lfloor x n \rfloor, \lfloor y n \rfloor)}{n} = (\sqrt{x} + \sqrt{y})^2. \tag{14.8}
> $$
> 3. **Johansson 涨落定理**：对任意固定纵横比 $\gamma = M/N \in (0, \infty)$，记
>
> $$
> \mu(\gamma) \coloneqq (1 + \sqrt{\gamma})^2, \qquad
>     \sigma(\gamma) \coloneqq \gamma^{-1/6}(1 + \sqrt{\gamma})^{4/3}.
> $$
>
>   则当 $N \to \infty$ 时，按 $N^{1/3}$ 归一化的涨落弱收敛至第 11 章的 $\mathrm{GUE}$ Tracy–Widom 分布 $F_2$：
>
> $$
> \lim_{N\to\infty}{\mathbb{P}}\!\left(\frac{L(\lfloor \gamma N\rfloor, N) - \mu(\gamma) N}{\sigma(\gamma) N^{1/3}} \le s\right) = F_2(s) \qquad (\forall s \in {\mathbb{R}}). \tag{14.9}
> $$
>
>   特别地，沿主对角线 $\gamma = 1$ 有 $\mu(1) = 4$ 与 $\sigma(1) = 2^{4/3}$，即 $(L(N,N) - 4N)/(2^{4/3} N^{1/3}) \xrightarrow{d} \chi_2 \sim F_2$。

**证明要点.** 先考虑离散的几何权 $w_{i,j}^{(q)} \stackrel{\text{i.i.d.}}{\sim} \mathrm{Geom}(1-q)$（${\mathbb{P}}(w_{i,j}^{(q)} = k) = (1-q) q^k$，$k \ge 0$，$q \in (0,1)$）。将 $M \times N$ 非负整数矩阵 $W = (w_{i,j}^{(q)})$ 经由卷四第 19 章的 RSK 算法双射为一对同形状 $\lambda = (\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_r \ge 0)$（$r = \min(M, N)$）的半标准杨表 $(P, Q)$。由 Greene 定理，杨图首行长度精确等于最后通过时间：$\lambda_1 = L_q(M, N)$。由于矩阵 $W$ 的概率权 $(1-q)^{MN} q^{\sum w_{i,j}} = (1-q)^{MN} q^{|\lambda|}$ 仅依赖总和 $|\lambda| = \sum \lambda_k$，对所有同形状的 $(P, Q)$ 求和即导出 $\lambda$ 服从**Schur 测度**（Schur measure）：

$$
{\mathbb{P}}(\lambda) = (1-q)^{MN}\, s_\lambda(\underbrace{\sqrt{q},\dots,\sqrt{q}}_{M})\, s_\lambda(\underbrace{\sqrt{q},\dots,\sqrt{q}}_{N}),
$$

其中 $s_\lambda$ 为 Schur 对称多项式。利用 Weyl 特征标公式将 $s_\lambda$ 写成 Vandermonde 行列式之比，立得粒子坐标 $\ell_j \coloneqq \lambda_j + r - j$ 构成基于 Meixner 离散正交多项式的行列式点过程（关联核满足 Christoffel–Darboux 公式）。

取连续缩放极限 $q = e^{-\varepsilon}$ 并令 $\varepsilon \downarrow 0$，则 $\varepsilon w_{i,j}^{(q)} \xrightarrow{d} \mathrm{Exp}(1)$，而上述离散 Meixner 联合测度收敛至连续粒子密度

$$
p_{M,N}(x_1,\dots,x_r)
  = \frac{1}{Z_{M,N}}\prod_{1\le i < j \le r}(x_j - x_i)^2 \prod_{k=1}^r x_k^{|M-N|} e^{-x_k},
$$

这正是 复 Wishart 矩阵 $X^* X$ 的 $r$ 个非零特征值联合密度（Laguerre 酉系综），从而最大坐标 $\max_k x_k = \lambda_{\max}(X^* X)$ 与 $L(M,N)$ 精确同分布，证得 (1)。

利用 Laguerre 多项式构成的关联核 $K_{M,N}^{\mathrm{Lag}}$ 与第 11 章的 Fredholm 行列式空隙公式，有 ${\mathbb{P}}(L(M,N) \le t) = \det\bigl(I - K_{M,N}^{\mathrm{Lag}}\big|_{[t,\infty)}\bigr)$。当 $M = \lfloor \gamma N\rfloor \to \infty$ 时，Marchenko–Pastur 谱右边缘给出主项 $\mu(\gamma) N = (1 + \sqrt{\gamma})^2 N$；由 Plancherel–Rotach 鞍点渐近分析，在软边缘 $x = \mu(\gamma) N + \sigma(\gamma) N^{1/3} u$ 处，重标度后的 Laguerre 核在迹类范数下收敛至 Airy 核 $K_{\mathrm{Ai}}(u, v)$，从而 Fredholm 行列式收敛至 $\det(I - K_{\mathrm{Ai}}|_{[s,\infty)}) = F_2(s)$，同时 $N^{1/3} \ll N$ 的大偏差尾界经 Borel–Cantelli 引理立即导出强大数律 (2)。 $\blacksquare$

#### 例 14.5（阶梯初值 TASEP 的 Burgers 稀疏波与流涨落）

在阶梯初值 TASEP 中考察宏观射线 $x = \lfloor u t \rfloor$（$|u| < 1$）。由耦合式 (14.6) 与极限形状 (14.8)，$N_t(\lfloor u t \rfloor) \approx \alpha t$ 满足临界方程 $L(\alpha t, (\alpha + u)t) \approx t$，即 $\sqrt{\alpha} + \sqrt{\alpha + u} = 1$（要求 $\alpha > \max(0, -u)$）。两侧平方并化简得

$$
\alpha(u) = \frac{(1 - u)^2}{4}, \qquad |u| \le 1.
$$

极限流剖面在 $u\le -1$ 和 $u\ge1$ 上分别为 $-u$ 和 $0$。对该剖面关于 $u$ 求负导数即得宏观粒子密度 $\rho(t,x)=-\alpha'(x/t)= \frac{1 - x/t}{2}\,\mathbf{1}_{|x|\le t} + \mathbf{1}_{x < -t}$，恰好是无粘 Burgers 守恒律 $\partial_t \rho + \partial_x\bigl(\rho(1-\rho)\bigr) = 0$ 在初值 $\mathbf{1}_{x \le 0}$ 下的唯一熵解（稀疏波扇）。

进一步考察原点 $x = 0$ 处的粒子流涨落：对充分大的 $t$ 令 $k = \lceil \frac{t}{4} - 2^{-4/3} s t^{1/3} \rceil$，则 $4k = t - 2^{2/3} s t^{1/3} + O(1)$ 且 $2^{4/3} k^{1/3} = 2^{2/3} t^{1/3} + O(t^{-1/3})$。代入 (14.6) 与 (14.9) 得

$$
{\mathbb{P}}\!\left(\frac{t/4 - N_t(0)}{2^{-4/3} t^{1/3}} \le s\right)
  = {\mathbb{P}}\bigl(L(k, k) \le t\bigr)
  = {\mathbb{P}}\!\left(\frac{L(k, k) - 4k}{2^{4/3} k^{1/3}} \le s + o(1)\right)
  \xrightarrow{t\to\infty} F_2(s),
$$

即原点粒子流具有 $O(t^{1/3})$ 的非高斯 Tracy–Widom 涨落 $N_t(0) \approx \frac{t}{4} - 2^{-4/3} t^{1/3}\chi_2$。

### 14.1.3 KPZ / Airy 线系综的布朗 Gibbs 性与 KPZ 固定点

单点分布仅描述界面的边缘切片；要刻画整个随机空间剖面 $x \mapsto h(t, x)$ 的局部正则性与多点关联，需将顶层曲线嵌入无限条相互作用的随机曲线族中。

> [!NOTE] 定义 14.6（线系综与 $H$-布朗 Gibbs 性质）
> 设 $\Sigma \subseteq {\mathbb{Z}}$ 与 $\Lambda \subseteq {\mathbb{R}}$ 为区间，记 $C(\Sigma \times \Lambda, {\mathbb{R}})$ 为按紧集上一致收敛赋拓扑的连续函数空间。取值于该空间的随机过程 $\mathcal{L} = (\mathcal{L}_i(x))_{i\in\Sigma,\, x\in\Lambda}$ 称为**线系综**（line ensemble）。
>
> 给定连续递增的非负相互作用势 $H : {\mathbb{R}} \to [0, \infty]$（或硬核排斥 $H(u) = \infty\cdot\mathbf{1}_{\{u \ge 0\}}$），称线系综 $\mathcal{L}$ 具有**$H$-布朗 Gibbs 性质**（$H$-Brownian Gibbs property），若对任意有限指标区间 $K = \{k_1, \dots, k_2\} \subseteq \Sigma$ 与有界闭区间 $[a, b] \subseteq \Lambda$，在给定外部信息 $\mathcal{F}_{\mathrm{ext}}\bigl(K \times (a, b)\bigr) \coloneqq \sigma\bigl(\mathcal{L}_i(x) : (i,x) \notin K \times (a, b)\bigr)$ 的条件下，内部曲线族 $\bigl(\mathcal{L}_i\big|_{[a,b]}\bigr)_{i\in K}$ 的条件分布关于独立布朗桥测度 $\mathbb{P}_{\mathrm{free}}^{k_1, k_2; a, b; \vec{x}, \vec{y}}$（端点固定为 $x_i = \mathcal{L}_i(a), y_i = \mathcal{L}_i(b)$，给定扩散方差 $\sigma^2$）的 Radon–Nikodym 导数正比于 Boltzmann 权重
>
> $$
> W_H(\mathcal{L})
>   \coloneqq \exp\!\left(-\sum_{i=k_1-1}^{k_2} \int_a^b H\bigl(\mathcal{L}_{i+1}(x) - \mathcal{L}_i(x)\bigr)\,\mathrm{d} x\right) \tag{14.10}
> $$
>
> （其中边界项中超出 $\Sigma$ 的曲线取为 $+\infty$ 或 $-\infty$ 使其不施加作用）。当 $H(u) = \infty\cdot\mathbf{1}_{\{u \ge 0\}}$ 时，$W_H$ 退化为曲线严格互不相交 $\mathcal{L}_{k_1-1} > \mathcal{L}_{k_1} > \dots > \mathcal{L}_{k_2+1}$ 的指示函数，此时称为**非交布朗 Gibbs 性质**（non-intersecting Brownian Gibbs property）。

$H$-布朗 Gibbs 性质实质上是布朗运动 Markov 性在二维“曲线索引 $\times$ 空间位置”上的推广：只要固定某个矩形窗口的上下边界曲线与左右端点值，窗口内部的曲线便可通过带势能权重 $W_H$ 的布朗桥重采样精确复原。这一结构将单点紧性直接提升为整个空间过程的局部布朗绝对连续性，并与 KPZ 重整化固定点共同构成普适类理论的两大支柱。

> [!IMPORTANT] 定理 14.7（KPZ / Airy 线系综与 KPZ 固定点）
> 1. **KPZ 线系综与 Airy 线系综**：对每个 $t \ge 1$，存在 ${\mathbb{N}} \times {\mathbb{R}}$ 指标的连续线系综 $\mathcal{H}^t = (\mathcal{H}_n^t(x))_{n\ge 1}$ 满足：(a) 顶层曲线 $\mathcal{H}_1^t(x)$ 与窄楔初值 Cole–Hopf 解 $h(t, x) = \ln Z(t, x)$ 同分布；(b) $\mathcal{H}^t$ 关于势函数 $H_1(u) = e^u$ 满足 $H_1$-布朗 Gibbs 性质；(c) 经中心化与 $1:2:3$ 缩放的顶层增量过程
>
> $$
> \widetilde{\mathcal{H}}_1^t(x) \coloneqq (t/2)^{-1/3}\Bigl(\mathcal{H}_1^t\bigl(2(t/2)^{2/3} x\bigr) + \frac{t}{24}\Bigr)
> $$
>
>   在任意有限区间 $[a, b]$ 上减去连接两端点的直线后，相对于两端为零、扩散方差为 $2$ 的布朗桥具有对 $t \ge 1$ 一致紧的 Radon–Nikodym 导数。在 $t \to \infty$ 极限下，缩放线系综收敛至**抛物 Airy 线系综** $\mathcal{L}^{\mathrm{Airy}}_n(x) = \mathcal{A}^{(n)}(x) - x^2$（具有非交布朗 Gibbs 性质），其顶层平稳过程 $\mathcal{A}_2(x) \coloneqq \mathcal{A}^{(1)}(x)$ 即为**Airy$_2$ 过程**（单点边际为 $F_2$，小间距满足局部布朗规律 $\operatorname{Var}(\mathcal{A}_2(x+\delta)-\mathcal{A}_2(x)) \sim 2|\delta|$）。
> 2. **KPZ 固定点的变分表示与转移核**：存在四参数随机场——**时空 Airy 曲面**（space-time Airy sheet）$\mathcal{A}(u, y; t, x)$（$u < t$，关于固定一端时为缩放 Airy$_2$ 过程，满足不交时间区间上独立与 $1:2:3$ 伸缩不变性 $\mathcal{A}(0, y; t, x) \stackrel{d}{=} t^{1/3}\mathcal{A}(0, t^{-2/3} y; 1, t^{-2/3} x)$），使得在 $1:2:3$ 标度极限下，当重标度初值适当收敛至上半连续函数 $h_0$（不恒为 $-\infty$，有一致线性增长上界）时，中心化的 KPZ 演化收敛至函数值 Markov 过程——**KPZ 固定点**（KPZ fixed point），其转移半群具有热带（max-plus）变分公式
>
> $$
> h(t, x) = \sup_{y \in {\mathbb{R}}}\left\{h_0(y) - \frac{(x - y)^2}{t} + \mathcal{A}(0, y; t, x)\right\}. \tag{14.11}
> $$
>
>   同时，KPZ 固定点的固定时刻的有限维分布由 Fredholm 行列式转移核精确给出：对任意 $x_1 < \dots < x_m$ 与 $a_1, \dots, a_m \in {\mathbb{R}}$，
>
> $$
> {\mathbb{P}}_{h_0}\bigl(h(t, x_1) \le a_1, \dots, h(t, x_m) \le a_m\bigr)
>     = \det\Bigl(I - P_a\mathbf{K}_{t, \mathrm{ext}}^{\mathrm{hypo}(h_0)}P_a\Bigr)_{L^2(\{x_1,\dots,x_m\}\times{\mathbb{R}})}, \tag{14.12}
> $$
>
>   其中 $(P_af)(x_i,u)=\mathbf1_{\{u>a_i\}}f(x_i,u)$，核 $\mathbf{K}_{t, \mathrm{ext}}^{\mathrm{hypo}(h_0)}$ 由三阶 Airy 半群 $\mathbf{S}_{t,x} \coloneqq \exp(x\partial^2 + \frac{t}{3}\partial^3)$ 与布朗运动击中初值下半图 $\mathrm{hypo}(h_0)$ 的击中算子复合而成（与卷八第 3 章可积系统中的 Toda 格与 Bethe 拟设结构深度对应）。

**证明要点.** 对于 (1)，先从 O'Connell–Yor 半离散布朗定向聚合物出发，利用量子 Toda 格哈密顿量的 Doob $h$-变换，构造出 $N$ 条曲线的扩散线系综 $\mathcal{H}^{t,N}$：其顶层曲线精确分布为有限维聚合物自由能，整体满足 $H_1$-布朗 Gibbs 性质。当 $N \to \infty$ 经弱噪声标度缩放时，顶层曲线收敛至窄楔初值 KPZ 方程，且已有精确单点分布公式给出紧性控制。借助 $H_1$-布朗 Gibbs 性质的**单调耦合**（抬高外部边界曲线使重采样后的内部曲线按随机序单调上升）以及布朗桥极大值估计，可将顶层单点紧性自上而下归纳传递至全部曲线 $\mathcal{H}_n^{t,N}$ 的紧致性，从而取列紧子列得到 $\mathcal{H}^t$ 并保持 $H_1$-布朗 Gibbs 性与对 $t \ge 1$ 一致的 Radon–Nikodym 紧性。在 $t \to \infty$ 时，势能缩放为 $2(t/2)^{2/3}\exp\bigl((t/2)^{1/3}(\mathcal{L}_{i+1}-\mathcal{L}_i)\bigr)$，在曲线交叉区域趋于 $+\infty$、非交区域趋于 $0$，软排斥遂硬化为 Airy 线系综的非交布朗 Gibbs 性质。

对于 (2)，由随机热方程的线性叠加与 Feynman–Kac 表达，将窄楔初值解写成 $h(0, Y; T, X) = -\frac{T}{24} - \frac{(X-Y)^2}{2T} + \mathcal{A}_1(0, Y; T, X)$，对匹配 (1) 的规范缩放 $\widetilde{\mathcal{R}}_\varepsilon \bar{h}(t, x) \coloneqq \varepsilon^{1/2}\bigl(h(2\varepsilon^{-3/2} t,\, 2\varepsilon^{-1} x) + \frac{\varepsilon^{-3/2} t}{12}\bigr)$（对应 $\widetilde{\mathcal{R}}_\varepsilon h_0(y) \coloneqq \varepsilon^{1/2} h_0(2\varepsilon^{-1} y)$），以密度 $e^{h_0}$ 为初值时的中心化缩放解满足

$$
\widetilde{\mathcal{R}}_\varepsilon \bar{h}(t, x)
  = \varepsilon^{1/2}\ln\int_{\mathbb{R}} \exp\!\left(\varepsilon^{-1/2}\Bigl[-\frac{(x-y)^2}{t} + \mathcal{A}_\varepsilon(0, y; t, x) + \widetilde{\mathcal{R}}_\varepsilon h_0(y)\Bigr]\right)\mathrm{d} y + O(\varepsilon^{1/2}\ln\varepsilon^{-1}).
$$

当 $\varepsilon \downarrow 0$ 时，结合重标度点到点场的局部一致依分布收敛、抛物线尾部控制及初值收敛，由 Laplace 原理得到变分公式 (14.11)；而由 TASEP 的双正交多点转移核经 $1:2:3$ 标度极限与布朗击中表示即推出 Fredholm 行列式公式 (14.12)。 $\blacksquare$

在指数 LPP (14.5) 中，沿反对角线 $(N-u, N+u)$ 的极限形状展开为 $(\sqrt{N-u}+\sqrt{N+u})^2 = 4N - u^2/N + O(u^4/N^3)$，除以纵向标度 $2^{4/3} N^{1/3}$ 后恰出现抛物项 $-\tau^2$（$\tau = u/(2^{2/3} N^{2/3})$），故重标度剖面 $\bigl(L(N-u, N+u) - 4N\bigr)/(2^{4/3} N^{1/3})$ 弱收敛至 $\mathcal{A}_2(\tau) - \tau^2$，这正是横向空间关联长度服从 $N^{2/3}$ 标度律的几何根源。

> [!WARNING] 形式化 KPZ 方程与退化无粘 Burgers 极限的陷阱
> 直接对 KPZ 方程 (14.1) 或其缩放形式 (14.4) 作形式代数操作极易导出两类典型错误：(1) **忽略无限重整化漂移**：因为解的空间轨迹局部如同布朗运动，直接离散化 $(\partial_x h)^2$ 会随网格步长 $\Delta x \downarrow 0$ 按 $O(\Delta x^{-1})$ 发散；去除这个发散项后，窄楔 Cole–Hopf 解在长时间下仍有有限的线性增长项 $-t/24$。(2) **误判 $\varepsilon \downarrow 0$ 极限为确定性无粘 Burgers 方程**：在 (14.4) 中，尽管扩散项系数 $\varepsilon^{1/2}$ 与噪声系数 $\varepsilon^{1/4}$ 均形式趋于零，但两者在粗糙界面上形成精确平衡——若强行删去两项得到确定性方程 $\partial_t h = \frac{1}{2}(\partial_x h)^2$，将会推出窄楔初值具有确定性解且布朗运动不再是平稳测度等与真实 KPZ 固定点 (14.11) 完全矛盾的伪结论。

## 14.2 SK 自旋玻璃：Guerra 插值与 Parisi 公式

### 14.2.1 SK 哈密顿量、退火与淬火自由能及高斯分部积分

与铁磁 Ising 模型中所有自旋倾向一致排列不同，自旋玻璃中成对耦合强度随机取正负号，导致任意三个自旋构成的小环路都可能产生能量冲突，即**阻挫**（frustration），进而在构型超立方体上形成指数多个彼此分离的亚稳态极小谷。

> [!NOTE] 定义 14.8（Sherrington–Kirkpatrick（SK）模型与重叠）
> 设自旋构型空间为 $\Sigma_N \coloneqq \{-1, +1\}^N$，$(g_{ij})_{1 \le i, j \le N}$ 为独立同分布标准高斯随机变量 $\mathcal{N}(0, 1)$。定义**SK 模型哈密顿量**（Sherrington–Kirkpatrick Hamiltonian）为
>
> $$
> H_N(\sigma) \coloneqq \frac{1}{\sqrt{2N}} \sum_{i,j=1}^N g_{ij} \sigma_i \sigma_j \qquad (\sigma \in \Sigma_N). \tag{14.13}
> $$
>
> 给定逆温度 $\beta > 0$ 与外磁场 $h \in {\mathbb{R}}$，定义**配分函数**、**淬火自由能**（quenched free energy，文献亦称自由压）、**退火自由能**（annealed free energy）与随机**Gibbs 测度**分别为
>
> $$
> \begin{aligned}
> Z_N(\beta, h) &\coloneqq \sum_{\sigma \in \Sigma_N} \exp\!\Bigl(\beta H_N(\sigma) + h\sum_{i=1}^N \sigma_i\Bigr),  \\
>   F_N(\beta, h) &\coloneqq \frac{1}{N}\mathbb{E}\ln Z_N(\beta, h), \qquad
>   F_N^{\mathrm{ann}}(\beta, h) \coloneqq \frac{1}{N}\ln \mathbb{E}[Z_N(\beta, h)],  \\
>   G_N(\sigma) &\coloneqq \frac{1}{Z_N(\beta, h)}\exp\!\Bigl(\beta H_N(\sigma) + h\sum_{i=1}^N \sigma_i\Bigr).
> \end{aligned} \tag{14.14}
> $$
>
> 从同一实现 $G_N$ 独立抽取的构型序列 $(\sigma^\ell)_{\ell \ge 1}$ 称为**复本**（replicas），其积测度期望记作 $\langle \cdot \rangle$。两复本之间的归一化内积
>
> $$
> R_{\ell, \ell'} \coloneqq \frac{1}{N}\sum_{i=1}^N \sigma_i^\ell \sigma_i^{\ell'} \in [-1, 1] \tag{14.15}
> $$
>
> 称为**重叠**（overlap）。更一般地，混合 $p$-自旋模型由独立中心高斯场 $H_N(\sigma) = \sum_{p \ge 2, \text{偶}} \beta_p N^{-(p-1)/2} \sum_{i_1,\dots,i_p} g_{i_1\dots i_p}\sigma_{i_1}\cdots\sigma_{i_p}$ 定义（$\sum_p\beta_p^2<\infty$，逆温度已吸收进系数），其协方差精确由**特征函数** $\xi(q) \coloneqq \sum \beta_p^2 q^p$ 刻画：
>
> $$
> \mathbb{E}\bigl[H_N(\sigma^1) H_N(\sigma^2)\bigr] = N\,\xi(R_{1,2}), \tag{14.16}
> $$
>
> 其中标准 SK 模型对应 $\beta H_N$ 的协方差函数 $\xi(q) = \frac{\beta^2}{2} q^2$。

需要指出，若将 (14.13) 改写为不含对角项的经典形式 $\widetilde{H}_N(\sigma) \coloneqq \frac{1}{\sqrt{N}}\sum_{1\le i < j \le N} \tilde{g}_{ij} \sigma_i \sigma_j$（其中 $\tilde{g}_{ij} = (g_{ij}+g_{ji})/\sqrt{2} \sim \mathcal{N}(0,1)$），则因 $\sigma_i^2 \equiv 1$，两者仅相差一个与构型 $\sigma$ 完全无关的随机常数 $D_N = \frac{1}{\sqrt{2N}}\sum_{i=1}^N g_{ii} \sim \mathcal{N}(0, 1/2)$：故两者的 Gibbs 测度 $G_N$ 完全相同，淬火自由能 $F_N$ 完全相等（因 $\mathbb{E}[D_N]=0$），而退火自由能仅差 $\frac{\beta^2}{4N} \to 0$。采用 (14.13) 可使协方差 (14.16) 在所有有限 $N$ 下无 $O(1/N)$ 误差地精确成立。

由 Jensen 不等式恒有 $F_N(\beta, h) \le F_N^{\mathrm{ann}}(\beta, h)$。控制淬火自由能最锐利的工具是 Slepian–Kahane–Guerra 高斯插值恒等式。

> [!IMPORTANT] 引理 14.9（高斯分部积分与 Guerra 插值导数公式）
> 设 $A$ 为有限指标集，$(X_a)_{a\in A}$ 与 $(Y_a)_{a\in A}$ 为相互独立的中心高斯随机向量，协方差矩阵分别为 $C^X_{ab} = \mathbb{E}[X_a X_b]$ 与 $C^Y_{ab} = \mathbb{E}[Y_a Y_b]$。对任意非负确定性权 $(w_a)_{a\in A}$（不全为零）及 $t \in [0, 1]$，定义插值自由能
>
> $$
> \varphi(t) \coloneqq \mathbb{E} \ln \sum_{a \in A} w_a \exp\!\bigl(\sqrt{t}\,X_a + \sqrt{1-t}\,Y_a\bigr),
> $$
>
> 并记对应 Gibbs 概率测度下的双复本期望为 $\langle \cdot \rangle_t$。则对一切 $t \in (0, 1)$ 成立
>
> $$
> \varphi'(t)
>   = \frac{1}{2}\,\mathbb{E}\Bigl\langle \bigl(C^X_{a_1, a_1} - C^Y_{a_1, a_1}\bigr)
>   - \bigl(C^X_{a_1, a_2} - C^Y_{a_1, a_2}\bigr) \Bigr\rangle_t. \tag{14.17}
> $$

**证明.** 记 $Z(t) \coloneqq \sum_{a\in A} w_a e^{U_a(t)}$，其中 $U_a(t) \coloneqq \sqrt{t}\,X_a + \sqrt{1-t}\,Y_a$，对应 Gibbs 权 $p_a(t) \coloneqq w_a e^{U_a(t)}/Z(t)$。对 $t$ 在期望内求导（由高斯尾指数可积性允许控制收敛交换微积分次序）得

$$
\varphi'(t) = \frac{1}{2\sqrt{t}} \sum_{a\in A} \mathbb{E}\bigl[X_a p_a(t)\bigr]
  - \frac{1}{2\sqrt{1-t}} \sum_{a\in A} \mathbb{E}\bigl[Y_a p_a(t)\bigr].
$$

应用多元高斯分部积分公式（见习题 14.3）：对光滑缓增函数 $f$ 有 $\mathbb{E}[X_a f(X)] = \sum_{b\in A} C^X_{ab}\,\mathbb{E}[\partial_{X_b} f(X)]$。直接计算 Gibbs 权关于 $X_b$ 的偏导数：

$$
\frac{\partial p_a(t)}{\partial X_b} = \sqrt{t}\,\bigl(\delta_{ab}\, p_a(t) - p_a(t) p_b(t)\bigr).
$$

代入第一项恰好消去 $\sqrt{t}$：

$$
\frac{1}{2\sqrt{t}} \sum_{a\in A} \mathbb{E}\bigl[X_a p_a(t)\bigr]
  = \frac{1}{2}\sum_{a,b\in A} C^X_{ab}\,\mathbb{E}\bigl[\delta_{ab}\,p_a(t) - p_a(t) p_b(t)\bigr]
  = \frac{1}{2}\mathbb{E}\bigl\langle C^X_{a_1, a_1} - C^X_{a_1, a_2} \bigr\rangle_t.
$$

对 $Y$ 的第二项完全同理，因子 $\sqrt{1-t}$ 相消并带负号，合并即得 (14.17)。 $\blacksquare$

利用引理 14.9，只需两步短小插值便能同时解决平均场自旋玻璃的两大基础难题：自由能热力学极限的存在性与复本对称（RS）上界。

> [!IMPORTANT] 定理 14.10（Guerra–Toninelli 超可加性与复本对称上界）
> 考虑协方差满足 (14.16) 且 $\xi$ 在 $[-1, 1]$ 上为偶凸函数（如 SK 模型 $\xi(q) = \frac{\beta^2}{2}q^2$）的自旋玻璃模型。
>
> 1. **Guerra–Toninelli 超可加性**：对任意正整数 $N_1, N_2$ 与 $N = N_1 + N_2$，成立
>
> $$
> N\,F_N(\beta, h) \ge N_1\,F_{N_1}(\beta, h) + N_2\,F_{N_2}(\beta, h). \tag{14.18}
> $$
>
>   因而由 Fekete 次可加引理，淬火自由能的热力学极限 $F(\beta, h) \coloneqq \lim_{N\to\infty} F_N(\beta, h) = \sup_{N\ge 1} F_N(\beta, h)$ 必然存在。
> 2. **复本对称（RS）上界**：对 SK 模型（$\xi(q) = \frac{\beta^2}{2}q^2$），定义 **RS 试探泛函**
>
> $$
> \mathcal{P}_{\mathrm{RS}}(q)
>     \coloneqq \ln 2 + \mathbb{E}\ln\cosh\bigl(h + \beta\sqrt{q}\,z\bigr) + \frac{\beta^2}{4}(1 - q)^2
>     \qquad \bigl(z \sim \mathcal{N}(0, 1)\bigr). \tag{14.19}
> $$
>
>   则对任意 $N \ge 1$ 与 $q \in [0, 1]$ 均有 $F_N(\beta, h) \le \mathcal{P}_{\mathrm{RS}}(q)$，从而 $F(\beta, h) \le \inf_{q\in[0,1]} \mathcal{P}_{\mathrm{RS}}(q)$。其中极小点 $q_{\mathrm{RS}}$ 满足自洽方程 $q = \mathbb{E}\bigl[\tanh^2(h + \beta\sqrt{q}\,z)\bigr]$。

**证明.** (1) 将构型 $\sigma \in \Sigma_N$ 拆分为独立子块 $\sigma = (\sigma', \sigma'') \in \Sigma_{N_1} \times \Sigma_{N_2}$，取 $X_\sigma = H_N(\sigma)$ 与 $Y_\sigma = H_{N_1}(\sigma') + H_{N_2}(\sigma'')$（三者相互独立），令 $\varphi(t) = \frac{1}{N}\mathbb{E}\ln\sum_\sigma \exp(\sqrt{t} X_\sigma + \sqrt{1-t} Y_\sigma + h\sum_i \sigma_i)$。显然 $\varphi(1) = F_N$ 而 $\varphi(0) = \frac{N_1}{N} F_{N_1} + \frac{N_2}{N} F_{N_2}$。记块重叠 $R_{1,2}^{(1)} \coloneqq \frac{1}{N_1}\sigma'^{1}\cdot\sigma'^{2}$ 与 $R_{1,2}^{(2)} \coloneqq \frac{1}{N_2}\sigma''^{1}\cdot\sigma''^{2}$，则总重叠为凸组合 $R_{1,2} = \frac{N_1}{N} R_{1,2}^{(1)} + \frac{N_2}{N} R_{1,2}^{(2)}$。对角协方差均为 $N\xi(1) = N_1\xi(1) + N_2\xi(1)$，故在 (14.17) 中完全相消，仅余

$$
\varphi'(t) = -\frac{1}{2}\,\mathbb{E}\left\langle \xi\Bigl(\frac{N_1}{N}R_{1,2}^{(1)} + \frac{N_2}{N}R_{1,2}^{(2)}\Bigr)
  - \frac{N_1}{N}\xi(R_{1,2}^{(1)}) - \frac{N_2}{N}\xi(R_{1,2}^{(2)}) \right\rangle_t \ge 0,
$$

这里用到了 $\xi$ 的凸性。积分 $\varphi(1) - \varphi(0) = \int_0^1 \varphi'(t)\,\mathrm{d} t \ge 0$ 即得 (14.18)。注意由 Jensen 界 $F_N \le \ln 2 + |h| + \frac{1}{2}\xi(1) < \infty$，故 $\sup_N F_N$ 有限，极限存在。

(2) 固定 $q \in [0, 1]$，取独立标准高斯变量 $z_1, \dots, z_N \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$，令 $X_\sigma = \beta H_N(\sigma)$，$Y_\sigma = \beta\sqrt{q}\sum_{i=1}^N z_i \sigma_i$，构造 $\varphi(t) = \frac{1}{N}\mathbb{E}\ln\sum_\sigma \exp(\sqrt{t} X_\sigma + \sqrt{1-t} Y_\sigma + h\sum_i \sigma_i)$。计算端点与协方差：$\varphi(1) = F_N(\beta, h)$；在 $t=0$ 处各格点彻底退耦，$\varphi(0) = \ln 2 + \mathbb{E}\ln\cosh(h + \beta\sqrt{q}\,z)$；协方差为 $C^X_{1,2}/N = \frac{\beta^2}{2}R_{1,2}^2$ 与 $C^Y_{1,2}/N = \beta^2 q R_{1,2}$。代入引理 14.9 得

$$
\varphi'(t)
  = \frac{\beta^2}{4}\bigl(1 - 2q\bigr) - \frac{\beta^2}{4}\mathbb{E}\bigl\langle R_{1,2}^2 - 2q R_{1,2} \bigr\rangle_t
  = \frac{\beta^2}{4}(1 - q)^2 - \frac{\beta^2}{4}\mathbb{E}\bigl\langle (R_{1,2} - q)^2 \bigr\rangle_t. \tag{14.20}
$$

由于 $(R_{1,2} - q)^2 \ge 0$，立即有 $\varphi'(t) \le \frac{\beta^2}{4}(1-q)^2$，从 $0$ 积分至 $1$ 即得 $F_N(\beta, h) \le \mathcal{P}_{\mathrm{RS}}(q)$。最后对 (14.19) 关于 $q$ 求导并用一维高斯分部积分，得 $\mathcal{P}'_{\mathrm{RS}}(q) = \frac{\beta^2}{2}\bigl(q - \mathbb{E}[\tanh^2(h + \beta\sqrt{q}\,z)]\bigr)$，驻点即自洽方程。 $\blacksquare$

#### 例 14.11（退火与复本对称解的低温负熵矛盾）

对无外场（$h=0$）的 SK 模型，任意构型 $\sigma$ 的 $H_N(\sigma)$ 服从 $\mathcal{N}(0, N/2)$，故退火自由能精确为 $F_N^{\mathrm{ann}}(\beta, 0) = \ln 2 + \frac{\beta^2}{4}$。对离散有限态空间 $\Sigma_N$ 上的任意 Gibbs 测度 $G_N$，其归一化香农熵满足非负恒等式

$$
s_N(\beta) \coloneqq \frac{1}{N}\mathbb{E}\Bigl[-\sum_\sigma G_N(\sigma)\ln G_N(\sigma)\Bigr]
  = F_N(\beta, 0) - \beta\,\frac{\partial F_N}{\partial \beta}(\beta, 0) \ge 0.
$$

但若将 $F_N^{\mathrm{ann}}$ 当作真实自由能，则给出退火熵 $s_{\mathrm{ann}}(\beta) = \ln 2 - \frac{\beta^2}{4}$，一旦 $\beta > 2\sqrt{\ln 2} \approx 1.665$ 便严格为负，暴露出 Jensen 间隙必在低温严格拉开。

进一步检验 RS 试探解 $\mathcal{P}_{\mathrm{RS}}(q_{\mathrm{RS}})$ 的零温熵。当 $h=0$ 且 $\beta \to \infty$ 时，由 $1 - q_{\mathrm{RS}} = \mathbb{E}[\operatorname{sech}^2(\beta\sqrt{q_{\mathrm{RS}}}\,z)] \sim \frac{1}{\beta\sqrt{2\pi}}\int_{\mathbb{R}} \operatorname{sech}^2(y)\,\mathrm{d} y = \sqrt{\frac{2}{\pi}}\,\beta^{-1}$ 及 $\mathbb{E}[\ln(2\cosh y) - y\tanh y] = O(\beta^{-1})$，计算 RS 熵极限得

$$
s_{\mathrm{RS}}(\beta)
  = \mathcal{P}_{\mathrm{RS}}(q_{\mathrm{RS}}) - \beta\frac{\mathrm{d}}{\mathrm{d}\beta}\mathcal{P}_{\mathrm{RS}}(q_{\mathrm{RS}})
  \xrightarrow{\beta\to\infty} -\lim_{\beta\to\infty}\frac{\beta^2}{4}(1 - q_{\mathrm{RS}})^2
  = -\frac{1}{2\pi} \approx -0.159 < 0.
$$

因此 RS 解自身在低温相亦违反离散系统熵非负原理。更精确地，RS 解失稳的充分条件由**de Almeida–Thouless（AT）稳定性条件**刻画：一旦参数 $(\beta, h)$ 落入 AT 线以下，即

$$
\beta^2\,\mathbb{E}\Bigl[\operatorname{sech}^4\bigl(h + \beta\sqrt{q_{\mathrm{RS}}}\,z\bigr)\Bigr] > 1, \tag{14.21}
$$

重叠 $R_{1,2}$ 不再集中于单一常数 $q_{\mathrm{RS}}$，复本对称必然破缺（习题 14.5 将严格证明此时 $2$-RSB 插值严格优于 RS 上界）。

### 14.2.2 Ruelle 概率级联、Guerra RSB 上界与 Parisi 公式

为了在引理 14.9 的插值导数中匹配多峰乃至连续分布的重叠 $R_{1,2}$，不能再使用单一标量 $q$，而需要引入具树状层级结构的随机概率测度。

> [!NOTE] 定义 14.12（Ruelle 概率级联（RPC））
> 给定层级数 $k \ge 1$ 与严格递增参数序列 $0 = m_0 < m_1 < \dots < m_k < m_{k+1} = 1$。考虑深度为 $k$ 的无穷分支树，其叶节点指标集为 ${\mathbb{N}}^k = \{\alpha = (\alpha_1, \dots, \alpha_k)\}$，对任意两叶 $\alpha^1, \alpha^2 \in {\mathbb{N}}^k$ 记最长公共前缀长度为 $\alpha^1 \wedge \alpha^2 \in \{0, 1, \dots, k\}$。按如下步骤构造**Ruelle 概率级联**（Ruelle probability cascade, RPC）：
>
> 1. 在树的每个内部节点（深度 $\ell - 1$，$1 \le \ell \le k$）处，独立生成一个强度测度为 $m_\ell x^{-1-m_\ell}\,\mathrm{d} x$ 的 $(0, \infty)$ 上非齐次 Poisson 点过程，将其原子按降序排列并记为该节点下各子边对应的随机权 $(u_{\alpha_1,\dots,\alpha_\ell})_{\alpha_\ell \ge 1}$；
> 2. 将从根到叶 $\alpha = (\alpha_1, \dots, \alpha_k)$ 的路径边权相乘并归一化，定义随机概率权
>
> $$
> v_\alpha \coloneqq \frac{u_{\alpha_1} u_{\alpha_1,\alpha_2} \cdots u_{\alpha_1,\dots,\alpha_k}}{\sum_{\gamma \in {\mathbb{N}}^k} u_{\gamma_1} u_{\gamma_1,\gamma_2} \cdots u_{\gamma_1,\dots,\gamma_k}} \qquad (\alpha \in {\mathbb{N}}^k). \tag{14.22}
> $$
>
> 由于 $m_1 < \dots < m_k < 1$，分母几乎必然有限且严格正。RPC 满足两项基本特征性质（第一项的证明见习题 14.4）：
>
> - **台阶重叠律**：从 $(v_\alpha)$ 独立抽取两叶 $\alpha^1, \alpha^2$，其公共前缀深度满足 $\mathbb{E}\sum_{\alpha^1 \wedge \alpha^2 = \ell} v_{\alpha^1} v_{\alpha^2} = m_{\ell+1} - m_\ell$（$0 \le \ell \le k$）；
> - **层级叠加不变性（玻尔兹曼重整化）**：设 $X(\alpha) = \sum_{\ell=0}^k \eta_{\alpha_1,\dots,\alpha_\ell}$ 为沿树枝累加的独立随机场（第 $\ell$ 层分量条件独立同分布于 $\eta_\ell$，与级联权独立，$\mathbb{E}|\eta_0|<\infty$ 且 $\mathbb{E} e^{m_\ell\eta_\ell}<\infty$ 对 $\ell\ge1$ 成立），则自由能满足精确递推
>
> $$
> \mathbb{E}\ln \sum_{\alpha \in {\mathbb{N}}^k} v_\alpha\, e^{X(\alpha)} = X_0, \tag{14.23}
> $$
>
>   其中令 $X_{k+1} \coloneqq 0$，自叶向根依次递推 $X_\ell \coloneqq \frac{1}{m_\ell}\ln\mathbb{E}_{\eta_\ell}\bigl[e^{m_\ell (\eta_\ell + X_{\ell+1})}\bigr]$（$\ell = k, \dots, 1$），顶层取 $X_0 \coloneqq \mathbb{E}[\eta_0 + X_1]$。这是因为给 Poisson 原子乘上独立同分布的正标记 $Z$，所得点过程与原过程整体放大 $(\mathbb{E} Z^{m_\ell})^{1/m_\ell}$ 倍同分布。逐层应用此标记公式，也可把叶端总和 $X(\alpha)$ 换为沿途各层独立标记的函数，从最末层起依次对该函数作同样的对数矩递推。

将 RPC 与沿树枝生成的独立高斯场相乘，即可用 Guerra 插值在全温度区间建立对任意 $k$-RSB 台阶分布（进而对 $[0,1]$ 上任意概率测度）都成立的普适上界，而 Talagrand 证明了该下确界恰为淬火自由能的精确极限。

> [!IMPORTANT] 定理 14.13（Guerra RSB 上界与 Parisi 变分公式）
> 设偶凸函数 $\xi(q) = \sum_{p\ge 2, \text{偶}} \beta_p^2 q^p$（不恒为零且满足 $\sum 2^p \beta_p^2 < \infty$，如 SK 模型 $\xi(q) = \frac{\beta^2}{2}q^2$），外磁场 $h \in {\mathbb{R}}$。对 $[0, 1]$ 上任意概率测度 $\zeta \in \mathcal{M}_1([0, 1])$，定义**Parisi 泛函**（Parisi functional）
>
> $$
> \mathcal{P}(\zeta) \coloneqq \Phi_\zeta(0, h) - \frac{1}{2}\int_0^1 \zeta([0, q])\,q\,\xi''(q)\,\mathrm{d} q, \tag{14.24}
> $$
>
> 其中 $\Phi_\zeta : [0, 1] \times {\mathbb{R}} \to {\mathbb{R}}$ 是后向非线性抛物型**Parisi 偏微分方程**
>
> $$
> \partial_q \Phi_\zeta + \frac{\xi''(q)}{2}\Bigl(\partial_x^2 \Phi_\zeta + \zeta([0, q])(\partial_x \Phi_\zeta)^2\Bigr) = 0,
>   \qquad \Phi_\zeta(1, x) = \ln(2\cosh x) \tag{14.25}
> $$
>
> 的至多线性增长、关于空间变量光滑的唯一弱解。特别地，当 $\zeta = \sum_{\ell=0}^k (m_{\ell+1} - m_\ell)\delta_{q_\ell}$（$0 \le q_0 < \dots < q_k \le 1$，$0 = m_0 < m_1 < \dots < m_k < m_{k+1} = 1$）为离散 $k$-RSB 测度时，令 $\theta(q) \coloneqq q\xi'(q) - \xi(q)$，经由 Cole–Hopf 变换 $\Phi_\zeta(q_{\ell-1}, x) = \frac{1}{m_\ell}\ln \mathbb{E}\exp\bigl(m_\ell \Phi_\zeta(q_\ell, x + \sqrt{\xi'(q_\ell)-\xi'(q_{\ell-1})}\,z)\bigr)$（$1\le\ell\le k+1$，约定 $q_{k+1}\coloneqq 1$）递推求解后，(14.24) 化为显式离散表示
>
> $$
> \mathcal{P}(\zeta) = X_0(h) + \frac{1}{2}\Bigl(\xi(1) + \theta(q_k) - \xi'(q_k) - \sum_{\ell=1}^k m_\ell\bigl(\theta(q_\ell) - \theta(q_{\ell-1})\bigr)\Bigr), \tag{14.26}
> $$
>
> 其中 $X_{k+1}(x) = \ln(2\cosh x)$，$X_\ell(x) = \frac{1}{m_\ell}\ln\mathbb{E}_z \exp\bigl(m_\ell X_{\ell+1}(x + \sqrt{\xi'(q_\ell)-\xi'(q_{\ell-1})}\,z)\bigr)$（$1\le\ell\le k$），$X_0(x) = \mathbb{E}_z[X_1(x + \sqrt{\xi'(q_0)}\,z)]$。成立：
>
> 1. **Guerra RSB 上界**：对一切 $N \ge 1$ 与一切 $\zeta \in \mathcal{M}_1([0, 1])$，均有 $F_N(\beta, h) \le \mathcal{P}(\zeta)$；
> 2. **Parisi 公式（Talagrand 定理）**：热力学极限自由能精确满足
>
> $$
> \lim_{N\to\infty} F_N(\beta, h) = \inf_{\zeta \in \mathcal{M}_1([0, 1])} \mathcal{P}(\zeta), \tag{14.27}
> $$
>
>   且泛函 $\zeta \mapsto \mathcal{P}(\zeta)$ 在 $\mathcal{M}_1([0, 1])$ 上连续且严格凸，由紧性存在唯一的**Parisi 测度** $\zeta_*$ 达到下确界。

**上界完整证明与下界证明架构.** **上界证明**：先对任意离散 $k$-RSB 测度 $\zeta = \sum_{\ell=0}^k (m_{\ell+1} - m_\ell)\delta_{q_\ell}$ 证明 $F_N \le \mathcal{P}(\zeta)$，再由 $\mathcal{P}(\zeta)$ 关于 Wasserstein-$1$ 距离的 Lipschitz 连续性延拓至全体 $\mathcal{M}_1([0, 1])$。

取参数 $(m_1, \dots, m_k)$ 的 RPC 权 $(v_\alpha)_{\alpha \in {\mathbb{N}}^k}$。对每个格点 $i=1,\dots,N$ 独立构造树状高斯场

$$
z_i(\alpha)=\sqrt{\xi'(q_0)}\,\eta_i+
    \sum_{\ell=1}^k \sqrt{\xi'(q_\ell)-\xi'(q_{\ell-1})}\,\eta_{i;\alpha_1,\dots,\alpha_\ell}.
$$

再独立构造辅助高斯场

$$
Y(\alpha)=\sqrt{N\theta(q_0)}\,\tilde{\eta}+
    \sum_{\ell=1}^k \sqrt{N\bigl(\theta(q_\ell)-\theta(q_{\ell-1})\bigr)}\,\tilde{\eta}_{\alpha_1,\dots,\alpha_\ell}.
$$

由于 $\theta'(q)=q\xi''(q)\ge0$，方差增量均非负。两者的协方差分别为 $\mathbb{E}[z_i(\alpha^1) z_i(\alpha^2)] = \xi'(q_{\alpha^1\wedge\alpha^2})$ 与 $\mathbb{E}[Y(\alpha^1)Y(\alpha^2)] = N\theta(q_{\alpha^1\wedge\alpha^2})$。在乘积空间 $\Sigma_N \times {\mathbb{N}}^k$ 上构造 Guerra 插值

$$
\varphi(t) \coloneqq \frac{1}{N}\mathbb{E}\ln\sum_{\sigma\in\Sigma_N}\sum_{\alpha\in{\mathbb{N}}^k} v_\alpha
  \exp\!\left(\sqrt{t}\bigl(H_N(\sigma) + Y(\alpha)\bigr) + \sqrt{1-t}\sum_{i=1}^N \sigma_i z_i(\alpha) + h\sum_{i=1}^N \sigma_i\right).
$$

检验两个端点：

- 在 $t=1$ 处，$\sigma$ 与 $\alpha$ 完全分离：$\varphi(1) = F_N + \frac{1}{N}\mathbb{E}\ln\sum_\alpha v_\alpha e^{Y(\alpha)}$。利用 (14.23) 以及高斯矩母函数 $\frac{1}{m_\ell}\ln\mathbb{E}[e^{m_\ell \mathcal{N}(0,\sigma^2)}] = \frac{1}{2}m_\ell \sigma^2$，立得 $\varphi(1) = F_N + \frac{1}{2}\sum_{\ell=1}^k m_\ell\bigl(\theta(q_\ell) - \theta(q_{\ell-1})\bigr)$；
- 在 $t=0$ 处，对 $\sigma \in \Sigma_N$ 求和给出 $\prod_{i=1}^N 2\cosh(h + z_i(\alpha))$。由于 $N$ 个格点条件独立同分布，在 (14.23) 的每一层级求 $m_\ell$ 次幂期望时因子 $N$ 精确提至对数之外，故 $\varphi(0) = X_0(h)$。

对 $t \in (0, 1)$ 先条件于级联权，截取有限个叶节点后应用引理 14.9（取 $X_{\sigma,\alpha} = H_N(\sigma) + Y(\alpha)$，$Y_{\sigma,\alpha} = \sum_i \sigma_i z_i(\alpha)$），再由协方差有界及总权可和取极限：

$$
\varphi'(t) = \frac{1}{2}\bigl(\xi(1) + \theta(q_k) - \xi'(q_k)\bigr)
  - \frac{1}{2}\mathbb{E}\Bigl\langle \xi(R_{1,2}) + \theta(q_{\alpha^1\wedge\alpha^2}) - R_{1,2}\xi'(q_{\alpha^1\wedge\alpha^2}) \Bigr\rangle_t.
$$

代入 $\theta(q) = q\xi'(q) - \xi(q)$，括号内的余项化为

$$
\xi(R_{1,2}) - \xi(q_{\alpha^1\wedge\alpha^2}) - \xi'(q_{\alpha^1\wedge\alpha^2})\bigl(R_{1,2} - q_{\alpha^1\wedge\alpha^2}\bigr) \ge 0,
$$

非负性直接源于 $\xi$ 的凸性（对 SK 模型即 $\frac{\beta^2}{2}(R_{1,2} - q_{\alpha^1\wedge\alpha^2})^2 \ge 0$）。由此得 $\varphi'(t) \le \frac{1}{2}(\xi(1) + \theta(q_k) - \xi'(q_k))$，从 $0$ 积分至 $1$ 并移项即证 $F_N \le \mathcal{P}(\zeta)$（与 (14.26) 完全吻合）。若在 $q_{k+1} = 1$ 处增加权重为零的虚台阶，利用 $\ln\mathbb{E}_z[\cosh(x + \sqrt{\xi'(1)-\xi'(q_k)}\,z)] = \ln\cosh x + \frac{1}{2}(\xi'(1)-\xi'(q_k))$ 与分部求和，(14.26) 精确等同于 Parisi 偏微分方程表示 (14.24)。

**下界证明架构**：匹配下界 $\liminf_{N\to\infty} F_N \ge \inf_\zeta \mathcal{P}(\zeta)$ 有两条里程碑式严格路线：(a) **Talagrand 耦合双复本插值路线**：在 $\Sigma_N \times \Sigma_N$ 上限制两复本重叠 $R_{1,2}$ 落于给定微区间并构造高维耦合 Guerra 插值，结合 Parisi 泛函的端值分析证明余项积分 $\int_0^1 \mathbb{E}\langle(R_{1,2}-q_{\alpha^1\wedge\alpha^2})^2\rangle_t\,\mathrm{d} t$ 在极小测度处消融；(b) **腔方法与超度量性路线**：如第 14.3 节所展，先借助 Aizenman–Sims–Starr 单腔变分下界以极限自旋阵列泛函的下确界控制 $\liminf F_N$，再经由 Ghirlanda–Guerra 恒等式推出超度量性（定理 14.15），迫使所有极限重叠阵列必取自 RPC 族，从而直接收回下界 $\inf_\zeta \mathcal{P}(\zeta)$。 $\blacksquare$

## 14.3 Ghirlanda–Guerra 恒等式与超度量性

### 14.3.1 可交换阵列、随机稳定性与 Ghirlanda–Guerra 恒等式

Parisi 公式精确确定了一阶宏观自由能，但未能直接回答低温 Gibbs 测度的微观几何：从 $G_N$ 独立抽取的无穷多复本 $(\sigma^\ell)_{\ell \ge 1}$ 究竟如何排布？将全部格点与复本上的自旋组织为二维无穷随机阵列 $(\sigma_i^\ell)_{1 \le i \le N,\, \ell \ge 1}$，其退火乘积律 $\mu_N \coloneqq \mathbb{E} G_N^{\otimes \infty}$ 同时关于有限个复本指标 $\ell$ 的置换与格点指标 $i$ 的置换不变（位置对称性）。取弱收敛子列极限 $\mu$，由 **Aldous–Hoover 可交换阵列表示定理**，必存在可测函数 $s : [0,1]^4 \to \{-1, +1\}$，使极限自旋阵列同分布于 $s(w, u_\ell, v_i, x_{i,\ell})$（其中 $w, (u_\ell), (v_i), (x_{i,\ell})$ 独立服从 $\mathrm{Unif}([0,1])$）。对哑变量 $x$ 取平均得局部磁化函数 $\bar{\sigma}(w, u, v) \coloneqq \mathbb{E}_x[s(w, u, v, x)] \in [-1, 1]$，则全部极限两体与多体重叠阵列可表达为 $L^2([0,1], \mathrm{d} v)$ 上的内积：

$$
R_{\ell,\ell'}^\infty = \int_0^1 \bar{\sigma}(w, u_\ell, v)\,\bar{\sigma}(w, u_{\ell'}, v)\,\mathrm{d} v \qquad (\ell \neq \ell'). \tag{14.28}
$$

在随机哈密顿量上施加幅值趋于零的通用 $p$-自旋微扰，不改变宏观自由能极限，却能迫使任何极限重叠阵列满足极强的分布约束。

> [!IMPORTANT] 定理 14.14（Ghirlanda–Guerra 恒等式与随机稳定性）
> 设 $(H'_{N,p}(\sigma))_{p\ge 1}$ 为独立于 $H_N$ 的标准 $p$-自旋高斯场，协方差满足 $\mathbb{E}[H'_{N,p}(\sigma^1) H'_{N,p}(\sigma^2)] = N R_{1,2}^p$。在原始哈密顿量上叠加微扰项
>
> $$
> H_N^{\mathrm{pert}}(\sigma) \coloneqq H_N(\sigma) + \delta_N \sum_{p=1}^\infty x_p\, 2^{-p} H'_{N,p}(\sigma),
> $$
>
> 其中 $N^{-1/4} \ll \delta_N \ll 1$（例如 $\delta_N = N^{-1/16}$），参数 $(x_p)_{p\ge 1} \in [1, 2]^{\mathbb{N}}$。对任意参数，自由能极限与未微扰模型一致。可选取确定性参数序列 $(x_{N,p})_{p\ge1}$，使在微扰 Gibbs 测度下的任意极限重叠阵列 $\mathbf{R} = (R_{\ell,\ell'})_{\ell,\ell'\ge 1}$（记前 $n$ 个复本的重叠子阵为 $\mathbf{R}^n$）满足：
>
> 1. **Ghirlanda–Guerra（GG）恒等式**：对一切整数 $n \ge 2$、一切 $p \ge 1$ 及任意有界可测函数 $f(\mathbf{R}^n)$，
>
> $$
> \mathbb{E}\bigl[f(\mathbf{R}^n)\, R_{1, n+1}^p\bigr]
>     = \frac{1}{n}\,\mathbb{E}[f(\mathbf{R}^n)]\,\mathbb{E}[R_{1,2}^p]
>     + \frac{1}{n}\sum_{\ell=2}^n \mathbb{E}\bigl[f(\mathbf{R}^n)\, R_{1,\ell}^p\bigr]. \tag{14.29}
> $$
>
>   等价地，给定 $\mathbf{R}^n$ 时，新复本与首复本的重叠 $R_{1, n+1}$ 的条件分布恰为经验混合测度 $\frac{1}{n}\operatorname{Law}(R_{1,2}) + \frac{1}{n}\sum_{\ell=2}^n \delta_{R_{1,\ell}}$。
> 2. **Aizenman–Contucci 随机稳定性**：对每个 $p \ge 1$ 与任意 $t > 0$，设 $G_p$ 为协方差 $\mathbb{E}[G_p(\sigma^1)G_p(\sigma^2)] = R_{1,2}^p$ 的独立高斯过程，则以随机权 $\exp(t G_p(\sigma))$ 对 Gibbs 测度作腔倾斜后，所有有限维重叠分布保持不变：
>
> $$
> \lim_{N\to\infty} \bigl|\mathbb{E}\langle f(\mathbf{R}^n) \rangle_t - \mathbb{E}\langle f(\mathbf{R}^n) \rangle\bigr| = 0.
> $$

**证明.** 核心论证分两步完成（微扰集中性 + 高斯分部积分）。固定 $p \ge 1$，记参数 $x_p$ 对应的系数为 $s_N \coloneqq \delta_N 2^{-p} x_p$，微扰自由能对 $x_p$ 的一、二阶导数分别为 $\partial_{x_p} F_N = \frac{\delta_N 2^{-p}}{N}\mathbb{E}\langle H'_{N,p} \rangle$ 与 $\partial_{x_p}^2 F_N = \frac{\delta_N^2 4^{-p}}{N}\mathbb{E}\bigl[\langle (H'_{N,p})^2 \rangle - \langle H'_{N,p} \rangle^2\bigr] \ge 0$。高斯插值给出微扰前后的自由能之差为 $O(\delta_N^2)$，由分部积分得 $\partial_{x_p} F_N=O(\delta_N^2)$。由于 $F_N$ 关于 $x_p \in [1, 2]$ 凸且一致有界，利用凸函数的导数集聚控制与高斯 Poincaré 集中不等式（$\operatorname{Var}(\ln Z_N) = O(N)$），对 $x_p \in [1, 2]$ 积分可得能量密度的 $L^1$ 集中性：

$$
\lim_{N\to\infty}\int_1^2 s_N^{-1}\mathbb{E}\left\langle \left|\frac{H'_{N,p}(\sigma^1)}{N} - \mathbb{E}\left\langle\frac{H'_{N,p}(\sigma^1)}{N}\right\rangle\right| \right\rangle \mathrm{d} x_p = 0 \tag{14.30}
$$

（由上述凸性控制，热涨落与无序涨落的 $L^1$ 误差除以 $s_N$ 分别受控于 $O(N^{-1/2}\delta_N^{-1})$ 与 $O(N^{-1/4}\delta_N^{-1})$，在 $N^{-1/4}\ll \delta_N\ll 1$ 下均趋于 $0$）。对其余参数也积分，再用对角选取使每个固定 $p$ 的被积量沿同一确定性参数序列趋于零。于是对任意有界函数 $f(\mathbf{R}^n)$（$|f| \le 1$），(14.30) 意味着

$$
\frac{1}{N}\mathbb{E}\bigl\langle f(\mathbf{R}^n)\, H'_{N,p}(\sigma^1) \bigr\rangle
  - \frac{1}{N}\mathbb{E}\langle f(\mathbf{R}^n)\rangle\,\mathbb{E}\langle H'_{N,p}(\sigma^1)\rangle =o(s_N).
$$

对两项分别应用多元高斯分部积分（与引理 14.9 相同，注意 $\partial_{H'_{N,p}(\sigma)} G_N^{\otimes n}(\sigma^1,\dots,\sigma^n)$ 对每个复本 $\sigma^\ell$ 产生一项正项并从分母 $Z_N^n$ 产生 $n$ 项新复本 $\sigma^{n+1}$ 的负项）：

$$
\begin{aligned}
\frac{1}{N}\mathbb{E}\bigl\langle f(\mathbf{R}^n)\, H'_{N,p}(\sigma^1) \bigr\rangle
  &= s_N\,\mathbb{E}\left\langle f(\mathbf{R}^n)\Bigl(\sum_{\ell=1}^n R_{1,\ell}^p - n R_{1,n+1}^p\Bigr) \right\rangle, \\
  \frac{1}{N}\mathbb{E}\langle H'_{N,p}(\sigma^1)\rangle
  &= s_N\,\mathbb{E}\bigl\langle 1 - R_{1,2}^p \bigr\rangle.
\end{aligned}
$$

将第一式减去第二式与 $\mathbb{E}\langle f\rangle$ 的乘积，因 $R_{1,1}^p = 1$ 恰好抵消常数 $1$，再除以 $n s_N$，即得

$$
\mathbb{E}\bigl\langle f(\mathbf{R}^n)\, R_{1,n+1}^p \bigr\rangle
  - \frac{1}{n}\mathbb{E}\langle f(\mathbf{R}^n)\rangle\,\mathbb{E}\langle R_{1,2}^p\rangle
  - \frac{1}{n}\sum_{\ell=2}^n \mathbb{E}\bigl\langle f(\mathbf{R}^n)\, R_{1,\ell}^p \bigr\rangle \xrightarrow{N\to\infty} 0.
$$

先取多项式测试函数并沿弱收敛子列取极限，再由分布唯一性即证 (14.29)。对 (2)，独立高斯倾斜在分布上等价于把 $s_N$ 改为 $\sqrt{s_N^2+t^2/N}$，增量 $d_N=O(1/(Ns_N))$。有限体积重叠期望关于此系数的导数由 Gibbs 协方差给出，绝对值至多为 $2n\|f\|_\infty$ 乘以 $\mathbb{E}\langle|H'_{N,p}-\mathbb{E}\langle H'_{N,p}\rangle|\rangle$。在参数上积分时，平移长度至多为 $O((N\delta_N^2)^{-1})$，故在稍大区间上应用 (14.30) 得倾斜前后差的参数平均为 $o(1)$。对整数上界 $t\le j$ 用同一导数绝对值积分控制，纳入上述对角选取即可。 $\blacksquare$

### 14.3.2 Panchenko 超度量定理与 Parisi 公式的简洁重构

Ghirlanda–Guerra 恒等式表面上仅约束单个新复本的条件矩，但当对所有阶数 $p \ge 1$ 同时成立时，它以纯概率论的方式强制整个状态空间呈现树状超度量几何。

> [!IMPORTANT] 定理 14.15（Panchenko 超度量定理）
> 设 $\mathbf{R} = (R_{\ell,\ell'})_{\ell,\ell'\ge 1}$ 是取值于 $[-1, 1]$ 的对称正半定可交换无穷随机矩阵（$R_{\ell,\ell} = 1$）。若 $\mathbf{R}$ 对一切 $n \ge 2$ 与一切正整数 $p \ge 1$ 满足 Ghirlanda–Guerra 恒等式 (14.29)，则几乎必然成立**超度量不等式**（ultrametricity）：
>
> $$
> {\mathbb{P}}\Bigl(R_{1,3} \ge \min(R_{1,2},\, R_{2,3})\Bigr) = 1. \tag{14.31}
> $$
>
> 等价地，诱导伪距离 $d(\ell, \ell') \coloneqq \sqrt{2(1 - R_{\ell,\ell'})}$ 满足强三角不等式 $d(1, 3) \le \max\bigl(d(1, 2), d(2, 3)\bigr)$（三边中至少两条同为最长边）。进而，整个无穷矩阵 $\mathbf{R}$ 的联合分布由单重叠分布 $\zeta \coloneqq \operatorname{Law}(R_{1,2})$ 唯一确定，并可由 Ruelle 概率级联（或其连续极限）精确实现。

**证明要点.** 整体证明由三项紧密咬合的刚性结论构成：

1. **Talagrand 非负性**：首先由 GG 恒等式可推出 ${\mathbb{P}}(R_{1,2} \ge 0) = 1$。事实上，若 ${\mathbb{P}}(R_{1,2} < 0) > 0$，反复调用 (14.29) 计算所有复本两两重叠均落在负区间的概率，会导出任意大的 $n \times n$ 正半定矩阵其所有非对角元一致为负且严格远离零，这与矩阵和 $\sum_{\ell,\ell'=1}^n R_{\ell,\ell'} \ge 0$ 在 $n$ 充分大时直接矛盾。
2. **重叠阵列的复制性质**：由 Dovbysh–Sudakov 表示，非对角重叠可写为 Hilbert 空间随机概率测度的独立样本内积，且由 GG 恒等式可知样本的范数平方为 $q^*=\sup\operatorname{supp}(\zeta)$。这里用到 Panchenko 由 GG 不变性导出的复制引理：给定分布支集内的有限重叠阵，若某个复本与其余复本的最大重叠为 $c<q^*$，则可在支集内添一个复本，复制它与其余复本的重叠，且与原复本的重叠不超过 $c$（可先允许任意小误差，再用紧性取极限）。
3. **排除非超度量三元组**：若有违反强三角不等式的三元组，可在支集中选取 $R_{12}=a<R_{13}=b\le R_{23}=c$。此时 $c<q^*$，否则第二和第三个向量重合。反复使用复制引理，把每个复本扩成 $m$ 个，组间重叠不变，组内不同复本的重叠至多为 $c$。取三组向量的平均 $v_1,v_2,v_3$，由正半定性有 $\|v_i\|^2\le c+(1-c)/m$，而 $\langle v_2,v_3\rangle=c$。于是 $\|v_2-v_3\|\to0$，与 $\langle v_1,v_3-v_2\rangle=b-a>0$ 矛盾。

一旦 (14.31) 成立，对任意阈值 $q$ 关系 $\{R_{\ell,\ell'} \ge q\}$ 成为等价关系，将状态空间逐层嵌套划分为超度量树；结合 GG 恒等式对新复本落入已有树枝与新树枝的概率分配，归纳唯一锁定全阵列分布为 RPC 结构。 $\blacksquare$

> [!IMPORTANT] 推论 14.16（Aizenman–Sims–Starr 腔方法与 Parisi 公式重构）
> 对任意满足 (14.16) 的偶凸混合 $p$-自旋模型（含 SK 模型），将第 $N+1$ 个自旋作为腔坐标分离，记 $\mathcal{M}_{\mathrm{inv}}$ 为满足定理 14.15 条件的重叠阵列分布族。对其中的 $\mu$，设 $G$ 为其 Hilbert 空间表示中的随机测度，$q_*=\sup\operatorname{supp}\operatorname{Law}(R_{12})$，$\langle\cdot\rangle_\mu$ 表示对 $G$ 积分。定义单腔变分泛函
>
> $$
> \begin{aligned}
>   \mathcal{P}_{\mathrm{ASS}}(\mu)
>   &\coloneqq \ln 2 + \mathbb{E}\ln \bigl\langle \cosh\bigl(h + G_{\xi'}(\sigma)\bigr) \bigr\rangle_\mu
>   - \mathbb{E}\ln \bigl\langle \exp\bigl(G_\theta(\sigma)\bigr) \bigr\rangle_\mu \\
>   &\quad +\tfrac12\bigl[\xi'(1)-\xi'(q_*)-\theta(1)+\theta(q_*)\bigr],
>   \end{aligned} \tag{14.32}
> $$
>
> 其中 $G_{\xi'}, G_\theta$ 为独立高斯过程，协方差分别为 $\xi'(R_{1,2})$ 与 $\theta(R_{1,2}) = R_{1,2}\xi'(R_{1,2}) - \xi(R_{1,2})$。这里按向量内积计算协方差，方括号项将自重叠 $q_*$ 补至 $1$。则
>
> $$
> \lim_{N\to\infty} F_N(\beta, h)
>    \ge \liminf_{N\to\infty} \bigl(A_{N+1} - A_N\bigr)
>   \ge \inf_{\mu \in \mathcal{M}_{\mathrm{inv}}} \mathcal{P}_{\mathrm{ASS}}(\mu)
>   = \inf_{\zeta \in \mathcal{M}_1([0,1])} \mathcal{P}(\zeta).
> $$

**证明要点.** 取 $\delta_N=N^{-1/16}$，记 $A_N$ 为微扰模型的 $\mathbb{E}\ln Z_N$ 再对参数 $x_p$ 独立均匀平均所得的值。由微扰估计，$A_N/N\to F$，第一步不等式由望远镜求和得出。对相邻两项可统一用第 $N$ 个微扰系数，因高斯插值所给误差为 $O(N|\delta_{N+1}^2-\delta_N^2|)=o(1)$。记微扰后的协方差函数为 $\xi_N$，则公共体场的协方差可取 $(N+1)\xi_N(NR/(N+1))$。分离新自旋 $\varepsilon$ 后，$N+1$ 体的其余协方差为 $\varepsilon^1\varepsilon^2\xi'(R)+o(1)$，而 $N$ 体的补偿协方差为 $\theta(R)+o(1)$，误差一致，故高斯插值允许在对数配分函数之差中替换它们。

沿实现下极限的子列，公共体场也满足同样的参数平均集中估计。可选取使 GG 误差趋零且腔差不大于平均值加 $o(1)$ 的参数（腔差一致有界），再取重叠阵列的弱极限 $\mu$。由腔泛函关于重叠阵列分布的连续性，极限腔差为 (14.32)。其中有限体积自重叠恒为 $1$，在向量表示中须为各复本补独立的高斯方差；对 $\cosh$ 和指数作高斯平均，便得所列常数项。由定理 14.15，极限阵列可用 RPC 逼近。对 RPC 逐层用 (14.23)，连同常数项恰得 (14.26)。反过来各离散 RPC 均满足 GG 恒等式，故两个下确界相等。 $\blacksquare$

#### 例 14.17（稀释模型：随机 $k$-SAT、稀疏图极大割与 AMP 算法）

自旋玻璃的腔方法与超度量层级自然延伸至现代组合优化与高维统计推断中的稀疏无序系统：

1. **随机 $k$-SAT 与稀释 $p$-自旋模型**：在 $N$ 个布尔变量上独立均匀抽取 $\pi(\alpha N)$（子句密度 $\alpha > 0$）个 $k$-文字子句，其软约束哈密顿量写作 $H_N(\sigma) = \sum_{a \le \pi(\alpha N)} \theta_a(\sigma_{i_{1,a}}, \dots, \sigma_{i_{k,a}})$，其中 $\theta_a(\sigma_1,\dots,\sigma_k) = -\beta \prod_{\ell=1}^k \frac{1 + J_{\ell,a}\sigma_\ell}{2}$（$J_{\ell,a} \stackrel{\text{i.i.d.}}{\sim} \mathrm{Unif}\{\pm 1\}$）。腔方法预言对充分大的 $k$，当 $\alpha$ 递增时，解空间依次经历聚类相变 $\alpha_d$（解集碎裂为指数多个离散簇）、凝聚相变 $\alpha_c$（$1$-RSB 权重集中于少数主导簇）与可满足性相变 $\alpha_s$；在树状局域图上执行 $1$-RSB 腔方程即得到著名的**调查传播**（survey propagation）算法。
2. **稀疏图极大割与 Parisi 常数**：在平均度为 $d$ 的大型稀疏 Erdős–Rényi 随机图或 $d$-正则图上，将 SK 哈密顿量的基态能量与边割联系起来（借由稀疏图的局部树状腔插值），可严格证明极大割边占比的渐近展开满足

$$
\frac{\mathrm{MaxCut}(G_{N, d})}{d N / 2}
    = \frac{1}{2} + \frac{\mathsf{P}_*}{\sqrt{d}} + o(d^{-1/2}) \qquad (N\to\infty\text{ 后令 }d \to \infty),
$$

  其中 $\mathsf{P}_* \coloneqq \lim_{\beta\to\infty}\frac{1}{\beta}\inf_\zeta \mathcal{P}(\zeta) \approx 0.763167$ 正是 SK 模型零温基态能量的绝对值（Parisi 常数）。
3. **社区检测与近似消息传递（AMP）**：在稀疏随机块模型（SBM）或低秩尖峰矩阵恢复 $Y = \frac{\lambda}{\sqrt{N}} u u^T + W$ 中，后验分布等价于带植入信号（Nishimori 线）的平均场自旋玻璃。写下自旋局部磁化 $m_i = \langle \sigma_i \rangle$ 的 Thouless–Anderson–Palmer（TAP）腔方程 $m_i = \tanh\bigl(\beta\sum_j J_{ij} m_j - \beta^2(1 - q) m_i + h\bigr)$ 并转为迭代格式，即得高维统计推断中的**近似消息传递**（Approximate Message Passing, AMP）算法，其中 $-\beta^2(1-q) m_i$ 正是抵消记忆回声的 Onsager 反应项（衔接卷十第 15 章与第 11 章 BBP 谱阈值）。

## 14.4 代码与多维贯通

本节以纯 Python（NumPy，固定随机种子）完成两部分定量数值实验，将本章两大理论支柱落地为可复现的计算验证：

1. **2D 指数 LPP（$N=400$）与 1D TASEP 阶梯初值**：沿反对角波前向量化求解 $M=240$ 组独立 $400 \times 400$ 指数 LPP，检验 Rost 极限形状 $\sqrt{L(x,y)}/(\sqrt{x}+\sqrt{y}) \approx 1$、借由精确耦合 (14.6) 检验 $t=360$ 时的 TASEP 稀疏波流剖面 $N_t(ut)/t \approx (1-u)^2/4$，并核对涨落方差标度 $\operatorname{Var}(L(N,N))/N^{2/3} \to 2^{8/3}\operatorname{Var}(\chi_2) \approx 5.163$ 及重标度统计量的均值、标准差与正偏度与 Tracy–Widom 律 $F_2$（$\mu \approx -1.771, \sigma \approx 0.902, \mathrm{skew} \approx 0.224$）的一致性；
2. **$N=14$ 的 SK 自旋玻璃精确枚举**：遍历全部 $2^{14} = 16384$ 个自旋构型，在 $50$ 组独立无序实现上精确计算基态能量密度 $E_0/N$，对比高温相（$\beta = 0.5$）与低温自旋玻璃相（$\beta = 2.5$）的淬火/退火自由能间隙、Gibbs 重叠分布 $P(|R_{1,2}|)$ 的展宽迁移，以及三复本超度量不等式违背率 ${\mathbb{P}}\bigl(|R_{1,3}| < \min(|R_{1,2}|, |R_{2,3}|) - 0.15\bigr)$。

### 2D 指数 LPP / TASEP 的 KPZ 标度与 $N=14$ SK 自旋玻璃精确枚举

```python
import numpy as np

rng = np.random.default_rng(1414)

# (a) 2D 指数 LPP (N=400) 与 1D TASEP 阶梯初值模拟
N, M = 400, 240
grid0 = np.empty((N, N), dtype=np.float64)
dp = rng.exponential(1.0, size=(M, 1))
grid0[0, 0] = dp[0, 0]
L200 = None
for s in range(1, 2 * N - 1):
    i_lo = max(0, s - N + 1)
    i_hi = min(N - 1, s)
    k = i_hi - i_lo + 1
    w = rng.exponential(1.0, size=(M, k))
    if s < N:
        nxt = np.empty((M, k), dtype=np.float64)
        nxt[:, 0] = dp[:, 0] + w[:, 0]
        nxt[:, -1] = dp[:, -1] + w[:, -1]
        if k > 2:
            nxt[:, 1:-1] = (
                np.maximum(dp[:, :-1], dp[:, 1:])
                + w[:, 1:-1]
            )
    else:
        nxt = np.maximum(dp[:, :-1], dp[:, 1:]) + w
    dp = nxt
    ii = np.arange(i_lo, i_hi + 1)
    grid0[ii, s - ii] = dp[0]
    if s == 398:
        L200 = dp[:, 199].copy()

L400 = dp[:, 0]
pts = [(100, 400), (200, 400), (400, 400)]
ratios = [
    float(np.sqrt(grid0[x - 1, y - 1])
          / (np.sqrt(x) + np.sqrt(y)))
    for x, y in pts
]
assert all(abs(r - 1.0) < 0.05 for r in ratios)

# 通过 LPP-TASEP 精确耦合检验 t=360 时的流剖面
t_val = 360.0
tasep_res = []
for u in (-0.5, 0.0, 0.5):
    sh = int(round(u * t_val))
    ks = np.arange(max(1, 1 - sh), min(N, N - sh) + 1)
    hits = int(np.sum(grid0[ks - 1, ks + sh - 1] <= t_val))
    emp = (max(0, -sh) + hits) / t_val
    th = 0.25 * (1.0 - u) ** 2
    assert abs(emp - th) < 0.04
    tasep_res.append((u, round(emp, 3), round(th, 3)))

sc400 = (2.0 ** (4.0 / 3.0)) * (N ** (1.0 / 3.0))
chi = (L400 - 4.0 * N) / sc400
v200 = float(np.var(L200)) / (200.0 ** (2.0 / 3.0))
v400 = float(np.var(L400)) / (400.0 ** (2.0 / 3.0))
mu_tw, sd_tw = float(np.mean(chi)), float(np.std(chi))
sk_tw = float(np.mean(((chi - mu_tw) / sd_tw) ** 3))
assert abs(mu_tw + 1.771) < 0.20 and abs(sd_tw - 0.902) < 0.15
assert abs(v400 - 5.163) < 1.2 and sk_tw > 0.0
print("LPP shape:", [round(r, 3) for r in ratios])
print("TASEP t=360:", tasep_res)
print(f"Var/N^(2/3): N200={v200:.3f} N400={v400:.3f}")
print(f"TW2: mean={mu_tw:.3f} std={sd_tw:.3f} skew={sk_tw:.3f}")

# (b) N=14 的 SK 自旋玻璃精确枚举与重叠分布检验
N_sk = 14
st = np.arange(1 << N_sk, dtype=np.uint32)
bits = (st[:, None] >> np.arange(N_sk)) & 1
S = bits.astype(np.float64) * 2.0 - 1.0
n_dis = 50
e0_all = []
for beta in (0.5, 2.5):
    fq_list, z_list, r_list, v_list = [], [], [], []
    for _ in range(n_dis):
        G = rng.normal(size=(N_sk, N_sk))
        J = np.triu(G, 1)
        J = J + J.T
        H = 0.5 * np.sum((S @ J) * S, axis=1) / np.sqrt(N_sk)
        if beta > 1.0:
            e0_all.append(-float(np.max(H)) / N_sk)
        lw = beta * H
        m_lw = float(np.max(lw))
        w = np.exp(lw - m_lw)
        Z = float(np.sum(w))
        fq_list.append((m_lw + np.log(Z)) / N_sk)
        z_list.append(m_lw + np.log(Z))
        p = w / Z
        ix = rng.choice(len(S), size=(2500, 3), p=p)
        s1, s2, s3 = S[ix[:, 0]], S[ix[:, 1]], S[ix[:, 2]]
        r12 = np.abs(np.sum(s1 * s2, axis=1) / N_sk)
        r23 = np.abs(np.sum(s2 * s3, axis=1) / N_sk)
        r13 = np.abs(np.sum(s1 * s3, axis=1) / N_sk)
        r_list.append(r12)
        vr = float(np.mean(r13 < np.minimum(r12, r23) - 0.15))
        v_list.append(vr)
    rc = np.concatenate(r_list)
    hb, _ = np.histogram(rc, bins=[0.0, 0.25, 0.5, 0.75, 1.01])
    hb = hb / len(rc)
    fq = float(np.mean(fq_list))
    zm = max(z_list)
    f_ann_e = (zm + np.log(np.mean(np.exp(
        np.array(z_list) - zm
    )))) / N_sk
    f_ann = np.log(2.0) + 0.25 * beta ** 2 * (1.0 - 1.0 / N_sk)
    assert fq <= f_ann_e + 1e-12
    print(f"SK b={beta:.1f}: Fq={fq:.3f} ann={f_ann:.3f} "
          f"E|R|={np.mean(rc):.3f} viol={np.mean(v_list):.3f}")
    print("  P(|R|):", [round(float(x), 3) for x in hb])
e0_mean = float(np.mean(e0_all))
assert -0.78 < e0_mean < -0.58
print(f"SK N=14 E0/N={e0_mean:.3f} (Parisi=-0.763)")
```

**实际运行输出与解读**：

```text
LPP shape: [0.989, 0.997, 0.99]
TASEP t=360: [(-0.5, 0.578, 0.562), (0.0, 0.25, 0.25),
              (0.5, 0.061, 0.062)]
Var/N^(2/3): N200=4.439 N400=5.138
TW2: mean=-1.781 std=0.900 skew=0.382
SK b=0.5: Fq=0.752 ann=0.751 E|R|=0.240 viol=0.057
  P(|R|): [0.513, 0.39, 0.09, 0.006]
SK b=2.5: Fq=1.710 ann=2.144 E|R|=0.668 viol=0.037
  P(|R|): [0.113, 0.165, 0.271, 0.45]
SK N=14 E0/N=-0.634 (Parisi=-0.763)
```

数值结果清晰印证了本章理论：(1) 在 $N=400$ 指数 LPP 中，三个纵横比的极限形状比值 $\sqrt{L(x,y)}/(\sqrt{x}+\sqrt{y})$ 均贴近 $1$（$0.989$–$0.997$），TASEP 稀疏波流剖面在 $u\in\{-0.5, 0, 0.5\}$ 处分别实测 $0.578, 0.250, 0.061$，吻合理论曲线 $\frac{(1-u)^2}{4}$；$N=400$ 处方差标度比 $\operatorname{Var}(L)/N^{2/3} = 5.138$ 紧贴理论值 $5.163$，重标度均值 $-1.781$、标准差 $0.900$ 与 Tracy–Widom $F_2$ 的相应数值接近，偏度估计 $0.382$ 高于理论值 $0.224$。(2) 在 $N=14$ 的 SK 模型中，高温相 $\beta = 0.5$ 时淬火自由能的样本估计 $0.752$ 因抽样误差略高于理论退火值 $0.751$，重叠高度集中于零附近（$90.3\%$ 落入 $[0, 0.5)$）；低温相 $\beta = 2.5$ 时淬火自由能 $1.710$ 远低于退火值 $2.144$，$|R_{1,2}|$ 的均值跃升至 $0.668$ 并在 $[0,1]$ 上广泛延展（$45.0\%$ 落入 $[0.75, 1]$），而三元组超度量违背率降至 $3.7\%$；$N=14$ 的平均基态能量密度 $-0.634$ 仍高于热力学极限 $-0.763$。

> [!NOTE] 多维视角与跨卷贯通：可积概率、无序系统与高维推断的深层统一
> 本章的 KPZ 理论与自旋玻璃理论表面上分属非平衡动力学与平衡态统计物理，但在数学结构上深度交汇，并与全书多个核心分卷紧密呼应：
>
> 1. **奇异 SPDE、可积系统与对称函数接口**：KPZ 方程的 Cole–Hopf 重整化直接承接第 9 章正则性结构；LPP 至 Laguerre 酉系综的精确映射依托卷四第 19 章的 RSK 对应与 Schur 多项式，并直连第 11 章 Tracy–Widom $F_2$ 与 Airy 核；KPZ 线系综的量子 Toda 格生成元与 KPZ 固定点的双正交转移核则回调卷八第 3 章的可积系统理论。
> 2. **极值统计与树状级联的统一机制**：KPZ 定向聚合物在 $(1+1)$ 维受短程几何约束呈 $t^{1/3}$ 涨落，而平均场 SK 自旋玻璃在完全图上对应高维随机能量景观，其低温纯态权重由 Ruelle 概率级联（Poisson–Dirichlet 过程）支配——与第 8 章分枝布朗运动极值及 Derrida 随机能量模型（REM/GREM）共享同一套极值点过程和超度量树几何。
> 3. **高维统计推断与算法相变接口**：在带植入信号的矩阵估计、社区检测（SBM）与随机约束满足（$k$-SAT、极大割）中，Guerra 高斯插值与 Parisi/RSB 变分原理已成为计算互信息极限与信息–计算间隙的标准工具，而自旋玻璃腔方法（TAP 方程）直接化身为卷十第 15 章与第 11 章中的近似消息传递（AMP）算法及其状态演化理论。

## 本章习题

1. **14.1** **[基础]**  对一维乘性随机热方程 $\partial_t Z = \frac{1}{2}\partial_x^2 Z + Z\xi$ 作形式 Cole–Hopf 变换 $h \coloneqq \ln Z$，推导出 KPZ 方程 (14.1)；进一步对仅沿空间光滑化的白噪声 $\xi_\varepsilon$ 讨论 Itô 链式法则（二阶二次变差项），解释为何从 $\partial_t Z_\varepsilon = \frac{1}{2}\partial_x^2 Z_\varepsilon + Z_\varepsilon \xi_\varepsilon$ 过渡到 $h_\varepsilon = \ln Z_\varepsilon$ 时，在 $\varepsilon \downarrow 0$ 极限下必然出现发散的 Wick 减法漂移常数 $C_\varepsilon \to +\infty$。
2. **14.2** **[基础]**  对无外场（$h=0$）的 SK 模型 (14.13)：(a) 精确计算退火自由能 $F_N^{\mathrm{ann}}(\beta, 0) = \frac{1}{N}\ln\mathbb{E}[Z_N] = \ln 2 + \frac{\beta^2}{4}$，并指出不含对角项的版本相差精确修正项 $-\frac{\beta^2}{4N}$；(b) 计算二阶矩比 $\mathbb{E}[Z_N^2]/(\mathbb{E}[Z_N])^2$ 在 $\beta < 1$ 时的极限，借助 Paley–Zygmund 不等式与高斯集中说明高温区 $\beta < 1$ 满足 $\lim_{N\to\infty} F_N(\beta, 0) = \ln 2 + \frac{\beta^2}{4}$；(c) 计算退火热力学熵 $s_{\mathrm{ann}}(\beta) = F^{\mathrm{ann}} - \beta\partial_\beta F^{\mathrm{ann}}$，指出其在 $\beta > 2\sqrt{\ln 2}$ 出现负熵矛盾的必然意义。
3. **14.3** **[进阶]**  (a) 由一维标准高斯分部积分引理 $\mathbb{E}[g f(g)] = \mathbb{E}[f'(g)]$（$g\sim\mathcal{N}(0,1)$）出发，通过线性正交分解严格证明多元中心高斯向量的分部积分恒等式 $\mathbb{E}[X_a f(X)] = \sum_{b} \operatorname{Cov}(X_a, X_b)\,\mathbb{E}[\partial_b f(X)]$；(b) 据此严格推导 SK 模型复本对称 Guerra 插值自由能 $\varphi(t) = \frac{1}{N}\mathbb{E}\ln\sum_\sigma \exp\bigl(\sqrt{t}\beta H_N(\sigma) + \sqrt{1-t}\beta\sqrt{q}\sum_{i=1}^N z_i\sigma_i + h\sum_{i=1}^N \sigma_i\bigr)$ 的精确导数公式 (14.20)。
4. **14.4** **[进阶]**  设 $(v_\alpha)_{\alpha\in{\mathbb{N}}^k}$ 为定义 14.12 中参数为 $0 = m_0 < m_1 < \dots < m_k < m_{k+1} = 1$ 的 Ruelle 概率级联。(a) 对单层强度测度为 $m x^{-1-m}\,\mathrm{d} x$（$m\in(0,1)$）的 Poisson 点过程 $(u_j)_{j\ge 1}$ 与归一化权 $w_j = u_j / \sum_r u_r$（Poisson–Dirichlet 过程 $\mathrm{PD}(m, 0)$），利用恒等式 $S^{-2} = \int_0^\infty t e^{-t S}\,\mathrm{d} t$ 与 Laplace 泛函 $\mathbb{E}[e^{-t\sum u_j}] = \exp\bigl(-\Gamma(1-m) t^m\bigr)$ 证明两独立样本落于同一原子的概率为 $\mathbb{E}\sum_{j\ge 1} w_j^2 = 1 - m$；(b) 结合各层节点独立性，归纳证明两独立叶节点 $\alpha^1, \alpha^2$ 的公共前缀深度满足 $\mathbb{E}\sum_{\alpha^1\wedge\alpha^2 = \ell} v_{\alpha^1} v_{\alpha^2} = m_{\ell+1} - m_\ell$（$0\le\ell\le k$），即 RPC 的重叠分布恰为台阶分布 $\zeta = \sum_{\ell=0}^k (m_{\ell+1}-m_\ell)\delta_{q_\ell}$。
5. **14.5** **[挑战]**  设 $(\beta, h)$ 位于 SK 模型的 AT 线以下，即 RS 极小点 $q = q_{\mathrm{RS}} \in (0, 1)$ 满足 (14.21)：$\beta^2\,\mathbb{E}\bigl[\operatorname{sech}^4(h + \beta\sqrt{q}\,z)\bigr] > 1$。(a) 对任意 $m \in (0, 1)$ 与充分小的 $\varepsilon > 0$，令 $q_0 = q - (1-m)\varepsilon$、$q_1 = q + m\varepsilon$，通过四阶累积量展开严格证明 $1$-RSB 泛函满足

$$
\mathcal{P}_{1\text{-RSB}}(q_0, q_1; m) - \mathcal{P}_{\mathrm{RS}}(q)
    = \frac{m(1-m)\beta^2}{4}\,\varepsilon^2\Bigl(1 - \beta^2\,\mathbb{E}\bigl[\operatorname{sech}^4(h + \beta\sqrt{q}\,z)\bigr]\Bigr) + O(\varepsilon^3);
$$

  (b) 结合控制收敛定理证明 $2$-RSB 泛函在 $q_2 \downarrow q_1$ 时连续退化至 $1$-RSB 泛函，从而推出在 AT 线以下存在严格非退化的 $2$-RSB 参数（$0 < q_0 < q_1 < q_2 < 1$，$0 < m_1 < m_2 < 1$）使 $2$-RSB 高斯插值上界严格小于 RS 上界 $\inf_{q\in[0,1]} \mathcal{P}_{\mathrm{RS}}(q)$。
6. **14.6** **[编程]**  编写自包含 Python（NumPy）程序模拟 $N=200$（并与 $N=50$ 对照）的二维指数最后通过渗流（LPP），沿反对角线提取去抛物线化界面剖面 $h_N(u) = \bigl(L(N-u, N+u) - (\sqrt{N-u}+\sqrt{N+u})^2\bigr)/(2^{4/3} N^{1/3})$：验证不同尺寸在 Airy$_2$ 标度坐标 $\tau = u / (2^{2/3} N^{2/3})$ 下的空间自相关函数 $\operatorname{Corr}(h_N(0), h_N(u))$ 发生塌缩（而在扩散标度 $\Delta u \propto N^{1/2}$ 下出现显著漂移），并计算小间距增量方差比 $\operatorname{Var}(h_N(\Delta u)-h_N(0))/(2|\Delta\tau|)$ 以检验 Airy$_2$ 过程的局部布朗正则性。
