# 第 11 章 经典统计力学：Gibbs 测度、DLR 方程与相变存在性

> [!TIP] 在无限格点配置空间上通过条件分布相容性刻画宏观相变
> 对任意有限格点区域 $\Lambda \subset_{\mathrm{fin}} {\mathbb{Z}}^d$，经典统计力学的有限体配分函数 $Z_\Lambda(\beta, h) = \sum_{\sigma_\Lambda} e^{-\beta H_\Lambda(\sigma_\Lambda)}$ 是有限个正解析函数之和，因此有限体自由能密度 $|\Lambda|^{-1}\ln Z_\Lambda(\beta, h)$ 在参数空间处处实解析，绝不会出现导数奇异或热力学相变。真正的宏观相变只在热力学极限 $\Lambda \uparrow {\mathbb{Z}}^d$ 中涌现：随着体积趋于无穷，系统边界对内部的远距影响可能不再消失，使得同一个微观相互作用势在无限配置空间 $\Omega = E^{{\mathbb{Z}}^d}$ 上支撑多个不同的平衡态概率测度。
>
> 为避免对整个无限体积直接定义发散的 Hamilton 量，本章以局部条件概率的相容性取代全局 Boltzmann 权重：用**Dobrushin–Lanford–Ruelle（DLR）方程**定义无限体 Gibbs 测度集 $\mathcal{G}(\gamma)$，将宏观纯相严格等同于该 Choquet 单纯形的极端点，以 $|\mathcal{G}(\gamma)| > 1$ 刻画相共存。若共存的平移不变态对外场的共轭量有不同的均值，气压的相应一阶导数便发生跳跃。围绕“相变何时不存在、何时必然发生、连续对称性又施加何种维数约束”三条主线，本章依次建立 Lanford–Ruelle 变分原理、Dobrushin 高温唯一性与 Kotecký–Preiss 团簇展开解析性、二维 Ising 模型的 Peierls 低温相变证明（及 Pirogov–Sinai 非对称多基态框架）、二维连续对称性不可破缺的 Mermin–Wagner–Hohenberg 定理（与 BKT 涡旋准长程序），以及锁定铁磁 Ising 相变位置的 Lee–Yang 圆定理；最后通过 Swendsen–Wang 团簇蒙特卡洛与 $4\times 4$ 精确复零点开展数值实验。

## 11.1 无限体 Gibbs 规格、DLR 方程与变分原理

设 $d \ge 1$ 为空间维数，格点集为 ${\mathbb{Z}}^d$；记 $\Lambda \subset_{\mathrm{fin}} {\mathbb{Z}}^d$ 表示 ${\mathbb{Z}}^d$ 的有限非空子集，记 $\Lambda^c \coloneqq {\mathbb{Z}}^d\setminus\Lambda$。设单格点状态空间 $(E, \mathcal{E})$ 为紧致可度量空间（如 Ising 模型 $E=\{-1,+1\}$、经典 XY 模型 $E=\mathbb{S}^1$、Heisenberg 模型 $E=\mathbb{S}^2$），配以参考概率测度 $\lambda_0$（离散情形取均匀测度，球面情形取归一化 Haar 测度）。无限格点**配置空间**（configuration space）$\Omega \coloneqq E^{{\mathbb{Z}}^d}$ 赋予乘积拓扑（由 Tychonoff 定理知其紧致可度量）与乘积 $\sigma$-代数 $\mathcal{F} \coloneqq \bigotimes_{x\in{\mathbb{Z}}^d}\mathcal{E}$，参考乘积测度记作 $\nu \coloneqq \lambda_0^{\otimes{\mathbb{Z}}^d}$。对 $S\subset{\mathbb{Z}}^d$，记 $\mathcal{F}_S$ 为由坐标 $\{\sigma\mapsto\sigma_x : x\in S\}$ 生成的子 $\sigma$-代数；称依赖有限个坐标的有界可测函数为**局域函数**（local function），称 $\mathcal{T} \coloneqq \bigcap_{\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d} \mathcal{F}_{\Lambda^c}$ 为**尾 $\sigma$-代数**（tail $\sigma$-algebra），它刻画与任意有限区域内部构型无关的宏观渐近事件。对 $\sigma,\eta\in\Omega$，记 $\sigma_\Lambda\eta_{\Lambda^c}\in\Omega$ 表示在 $\Lambda$ 内取 $\sigma$、在 $\Lambda^c$ 上取 $\eta$ 的拼接配置。

> [!NOTE] 定义 11.1（可和相互作用势、Gibbs 规格与 DLR 方程）
> 一族连续函数 $\Phi = (\Phi_A)_{A\subset_{\mathrm{fin}}{\mathbb{Z}}^d}$ 称为**一致绝对可和相互作用势**（uniformly absolutely summable interaction potential），若每个 $\Phi_A$ 为 $\mathcal{F}_A$-可测，且
>
> $$
> \|\Phi\| \coloneqq \sup_{x\in{\mathbb{Z}}^d} \sum_{A\subset_{\mathrm{fin}}{\mathbb{Z}}^d:\, A\ni x} \|\Phi_A\|_\infty < \infty. \tag{11.1}
> $$
>
> 给定逆温度 $\beta > 0$、有限区域 $\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 与边界条件 $\eta\in\Omega$，定义**有限体 Hamilton 量**与**配分函数**为
>
> $$
> \begin{align*}
> H_\Lambda^\Phi(\sigma_\Lambda \mid \eta)
>   &\coloneqq \sum_{A\subset_{\mathrm{fin}}{\mathbb{Z}}^d:\, A\cap\Lambda\neq\emptyset} \Phi_A(\sigma_\Lambda\eta_{\Lambda^c}), \tag{11.2}\\
>   Z_\Lambda^{\beta,\Phi}(\eta)
>   &\coloneqq \int_{E^\Lambda} \exp\bigl(-\beta H_\Lambda^\Phi(\sigma_\Lambda\mid\eta)\bigr)\,\lambda_0^{\otimes\Lambda}(\mathrm{d}\sigma_\Lambda). \tag{11.3}
> \end{align*}
> $$
>
> 由式 (11.1) 知级数 (11.2) 一致绝对收敛，故 $H_\Lambda^\Phi$ 连续有界且 $Z_\Lambda^{\beta,\Phi}(\eta)\in(0,\infty)$。定义概率核族 $\gamma = (\gamma_\Lambda)_{\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d}$ 为
>
> $$
> \gamma_\Lambda(f \mid \eta)
>   \coloneqq \frac{1}{Z_\Lambda^{\beta,\Phi}(\eta)}
>   \int_{E^\Lambda} f(\sigma_\Lambda\eta_{\Lambda^c})\,e^{-\beta H_\Lambda^\Phi(\sigma_\Lambda\mid\eta)}\,\lambda_0^{\otimes\Lambda}(\mathrm{d}\sigma_\Lambda), \tag{11.4}
> $$
>
> 称为势 $\Phi$ 在逆温度 $\beta$ 下的**Gibbs 规格**（Gibbs specification）。它自动满足三条公理：(1) **可测性**：$\eta\mapsto\gamma_\Lambda(B\mid\eta)$ 为 $\mathcal{F}_{\Lambda^c}$-可测；(2) **真性**（properness）：对一切 $B\in\mathcal{F}_{\Lambda^c}$，$\gamma_\Lambda(B\mid\eta) = \mathbf{1}_B(\eta)$；(3) **相容性**（consistency）：对任意 $\Lambda\subset\Delta\subset_{\mathrm{fin}}{\mathbb{Z}}^d$，核复合满足 $\gamma_\Delta\gamma_\Lambda = \gamma_\Delta$，即 $\int \gamma_\Lambda(f\mid\xi)\,\gamma_\Delta(\mathrm{d}\xi\mid\eta) = \gamma_\Delta(f\mid\eta)$。
>
> 设 $\mathcal{M}_1(\Omega)$ 为 $(\Omega,\mathcal{F})$ 上的全体 Borel 概率测度。若 $\mu\in\mathcal{M}_1(\Omega)$ 对所有 $\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 与有界可测函数 $f$ 满足**DLR 方程**（Dobrushin–Lanford–Ruelle equation）
>
> $$
> \mu\gamma_\Lambda = \mu
>   \quad\Longleftrightarrow\quad
>   \mathbb{E}_\mu\bigl[f \mid \mathcal{F}_{\Lambda^c}\bigr](\eta) = \gamma_\Lambda(f \mid \eta)
>   \quad (\text{$\mu$-a.s.}), \tag{11.5}
> $$
>
> 则称 $\mu$ 为规格 $\gamma$ 的**Gibbs 测度**（Gibbs measure），全体解记作 $\mathcal{G}(\gamma)$。若 $|\mathcal{G}(\gamma)| > 1$，则称系统在参数 $(\beta,\Phi)$ 处发生**相变**（phase transition，或称多相共存）。

注记：当 $E$ 为有限集且参考测度 $\lambda_0$ 取计数测度而非均匀概率测度时，配分函数 $Z_\Lambda^{\beta,\Phi}(\eta)$ 仅多出常数因子 $|E|^{|\Lambda|}$，Gibbs 规格 $\gamma_\Lambda$ 与方程 (11.5) 完全不变，而下文热力学气压仅平移常数 $\ln|E|$。对任意 $f\in C(\Omega)$，由 $H_\Lambda^\Phi$ 的一致连续性可知 $\gamma_\Lambda f\in C(\Omega)$，称为规格 $\gamma$ 的**准局域性**（quasilocality，又称 Feller 性质）。

> [!IMPORTANT] 定理 11.2（$\mathcal{G}(\gamma)$ 的 Choquet 单纯形结构与极端 Gibbs 态刻画）
> 设 $E$ 紧致可度量，$\Phi$ 满足式 (11.1)，则：
>
> 1. $\mathcal{G}(\gamma)$ 是 $\mathcal{M}_1(\Omega)$ 中非空、凸且弱-$*$ 紧致的子集；进一步，$\mathcal{G}(\gamma)$ 构成 Choquet 单纯形，即每个 $\mu\in\mathcal{G}(\gamma)$ 可唯一表示为极端点集 $\mathrm{ex}\,\mathcal{G}(\gamma)$ 上的重心积分 $\mu = \int_{\mathrm{ex}\,\mathcal{G}(\gamma)} \rho\,w_\mu(\mathrm{d}\rho)$。
> 2. 对任意 $\mu\in\mathcal{G}(\gamma)$，以下三条等价：(a) $\mu\in\mathrm{ex}\,\mathcal{G}(\gamma)$（称作**极端 Gibbs 态**（extremal Gibbs state）或宏观纯相）；(b) $\mu$ 在尾 $\sigma$-代数 $\mathcal{T}$ 上平凡：对一切 $A\in\mathcal{T}$ 均有 $\mu(A)\in\{0,1\}$；(c) $\mu$ 具有**空间短程混合性**（short-range correlations）：对任意有界可测函数 $f$，
>
> $$
> \lim_{\Lambda\uparrow{\mathbb{Z}}^d} \sup_{B\in\mathcal{F}_{\Lambda^c}} \bigl|\mu(f\mathbf{1}_B) - \mu(f)\mu(B)\bigr| = 0. \tag{11.6}
> $$

**证明.** (1) 取递增方块序列 $\Lambda_n \coloneqq [-n,n]^d\cap{\mathbb{Z}}^d$ 与固定边界 $\eta\in\Omega$。因 $\Omega$ 紧致可度量，$\mathcal{M}_1(\Omega)$ 弱-$*$ 序列紧，存在子列使 $\gamma_{\Lambda_{n_k}}(\cdot\mid\eta) \Rightarrow \mu\in\mathcal{M}_1(\Omega)$。任取 $\Delta\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 与 $f\in C(\Omega)$，当 $n_k$ 充分大时 $\Delta\subset\Lambda_{n_k}$，由相容性得 $\gamma_{\Lambda_{n_k}}(\gamma_\Delta f\mid\eta) = \gamma_{\Lambda_{n_k}}(f\mid\eta)$。由准局域性 $\gamma_\Delta f\in C(\Omega)$，令 $k\to\infty$ 即得 $\mu(\gamma_\Delta f) = \mu(f)$；由单调类定理推广至一切有界可测 $f$，故 $\mu\in\mathcal{G}(\gamma)$ 非空。同理，$\mu\mapsto\mu\gamma_\Delta$ 线性且弱-$*$ 连续，故 $\mathcal{G}(\gamma)$ 凸且弱-$*$ 闭（从而紧致）。

(2) 先证 (a) $\Leftrightarrow$ (b)。($\Rightarrow$) 设 $\mu\in\mathrm{ex}\,\mathcal{G}(\gamma)$，若存在 $A\in\mathcal{T}$ 使 $0 < \mu(A) < 1$，令 $\mu_1(\cdot)\coloneqq\mu(\cdot\mid A)$、$\mu_2(\cdot)\coloneqq\mu(\cdot\mid A^c)$。对任意 $\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d$，因 $A\in\mathcal{T}\subset\mathcal{F}_{\Lambda^c}$，由真性与 $\mu\gamma_\Lambda=\mu$ 得 $\int (\gamma_\Lambda f)\mathbf{1}_A\,\mathrm{d}\mu = \int \gamma_\Lambda(f\mathbf{1}_A)\,\mathrm{d}\mu = \int f\mathbf{1}_A\,\mathrm{d}\mu$，故 $\mu_1,\mu_2\in\mathcal{G}(\gamma)$。由 $\mu = \mu(A)\mu_1 + \mu(A^c)\mu_2$ 且 $\mu_1(A)=1\neq 0=\mu_2(A)$，与极端性矛盾。

($\Leftarrow$) 设 $\mu$ 在 $\mathcal{T}$ 上平凡，且 $\mu = t\nu_1 + (1-t)\nu_2$（$t\in(0,1)$，$\nu_1,\nu_2\in\mathcal{G}(\gamma)$）。因 $\nu_1 \ll \mu$，记 $g \coloneqq \frac{\mathrm{d}\nu_1}{\mathrm{d}\mu}\in L^1(\mu)$。对任意 $\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 与有界可测 $f$，反复利用 $\nu_1,\mu\in\mathcal{G}(\gamma)$ 及 $\gamma_\Lambda f$ 为 $\mathcal{F}_{\Lambda^c}$-可测：

$$
\int f\,g\,\mathrm{d}\mu = \int \gamma_\Lambda f\,\mathrm{d}\nu_1
  = \int (\gamma_\Lambda f)\,\mathbb{E}_\mu[g\mid\mathcal{F}_{\Lambda^c}]\,\mathrm{d}\mu
  = \int f\,\mathbb{E}_\mu[g\mid\mathcal{F}_{\Lambda^c}]\,\mathrm{d}\mu.
$$

故 $g = \mathbb{E}_\mu[g\mid\mathcal{F}_{\Lambda^c}]$（$\mu$-a.s.）对一切 $\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 成立，即 $g$ 关于 $\mathcal{T}$ 可测（差一零测集）。由尾平凡性知 $g$ 几乎处处为常数，结合 $\int g\,\mathrm{d}\mu = 1$ 得 $g\equiv 1$，即 $\nu_1=\mu$。为说明重心分解的唯一性，在 $C(\Omega)$ 中取可数稠密族 $\{f_j\}$。由逆向鞅收敛定理，对每个极端态 $\rho$，在 $\rho$ 几乎处处有 $\lim_n\gamma_{\Lambda_n}(f_j\mid\eta)=\rho(f_j)$ 同时对所有 $j$ 成立。因此由 Choquet 定理得到的任一极端态分解 $w_\mu$，经单射 $\rho\mapsto(\rho(f_j))_j$ 的像均为上述极限序列在 $\mu$ 下的分布。该映射在紧集 $\mathcal G(\gamma)$ 上连续，故 $w_\mu$ 唯一。

再证 (b) $\Leftrightarrow$ (c)。记 $X_\Lambda \coloneqq \mathbb{E}_\mu[f\mid\mathcal{F}_{\Lambda^c}] - \mu(f)$。因 $\int X_\Lambda\,\mathrm{d}\mu=0$，取 $B = \{X_\Lambda\ge 0\}\in\mathcal{F}_{\Lambda^c}$ 给出精确等式 $\sup_{B\in\mathcal{F}_{\Lambda^c}} |\mu(f\mathbf{1}_B) - \mu(f)\mu(B)| = \sup_{B\in\mathcal{F}_{\Lambda^c}}|\int_B X_\Lambda\,\mathrm{d}\mu| = \frac{1}{2}\|X_\Lambda\|_{L^1(\mu)}$。沿 $\Lambda_n\uparrow{\mathbb{Z}}^d$，由逆向鞅收敛定理知 $\mathbb{E}_\mu[f\mid\mathcal{F}_{\Lambda_n^c}] \to \mathbb{E}_\mu[f\mid\mathcal{T}]$ 于 $L^1(\mu)$，故式 (11.6) 成立当且仅当对一切有界可测 $f$ 皆有 $\mathbb{E}_\mu[f\mid\mathcal{T}] = \mu(f)$（$\mu$-a.s.），等价于 $\mathcal{T}$ 在 $\mu$ 下平凡。 $\blacksquare$

现假定 $\Phi$ 具**平移不变性**（translation invariance），即对平移算子 $(\theta_x\sigma)_y \coloneqq \sigma_{x+y}$ 均有 $\Phi_{A+x}(\sigma) = \Phi_A(\theta_x\sigma)$。记 $\mathcal{M}_{1,\theta}(\Omega)$ 为平移不变概率测度全体，$\mathcal{G}_\theta(\gamma) \coloneqq \mathcal{G}(\gamma)\cap\mathcal{M}_{1,\theta}(\Omega)$。对有限盒 $B_L \coloneqq \{0,1,\dots,L-1\}^d$，定义自由边界 Hamilton 量 $H_\Lambda^{\mathrm{free}}(\sigma_\Lambda) \coloneqq \sum_{A\subset\Lambda}\Phi_A(\sigma_\Lambda)$、自由边界配分函数 $Z_\Lambda^{\mathrm{free}} \coloneqq \int e^{-\beta H_\Lambda^{\mathrm{free}}}\,\mathrm{d}\nu_\Lambda$，及单格点平均能量函数

$$
f_\Phi(\sigma) \coloneqq \sum_{A\subset_{\mathrm{fin}}{\mathbb{Z}}^d:\, A\ni 0} \frac{\Phi_A(\sigma)}{|A|} \in C(\Omega),
  \qquad
  u_\Phi(\mu) \coloneqq \int_\Omega f_\Phi\,\mathrm{d}\mu. \tag{11.7}
$$

对 $\mu\in\mathcal{M}_1(\Omega)$ 与 $\Lambda\subset_{\mathrm{fin}}{\mathbb{Z}}^d$，记边缘分布为 $\mu_\Lambda,\nu_\Lambda$，有限体相对熵为 $H_\Lambda(\mu\mid\nu) \coloneqq \int \ln\frac{\mathrm{d}\mu_\Lambda}{\mathrm{d}\nu_\Lambda}\,\mathrm{d}\mu_\Lambda$（若 $\mu_\Lambda\ll\nu_\Lambda$，否则 $+\infty$）。称序列 $(\Lambda_n)$ 按**van Hove 意义**趋于 ${\mathbb{Z}}^d$（记作 $\Lambda_n \uparrow_{\mathrm{vH}} {\mathbb{Z}}^d$），若 $|\Lambda_n|\to\infty$ 且对每个 $R>0$，$R$-边界 $\partial_R\Lambda_n \coloneqq \{x\in\Lambda_n:\dist_\infty(x,\Lambda_n^c)\le R\}$ 满足 $|\partial_R\Lambda_n|/|\Lambda_n|\to 0$。

> [!IMPORTANT] 命题 11.3（气压热力学极限与比相对熵的次/超可加性）
> 设 $\Phi$ 平移不变且 $\|\Phi\| = \sum_{A\ni 0}\|\Phi_A\|_\infty < \infty$。
>
> 1. **气压热力学极限**：对任意 van Hove 序列 $\Lambda_n\uparrow_{\mathrm{vH}}{\mathbb{Z}}^d$ 与任意边界条件 $\eta\in\Omega$，极限
>
> $$
> \psi(\beta,\Phi) \coloneqq \lim_{n\to\infty} \frac{1}{|\Lambda_n|}\ln Z_{\Lambda_n}^{\beta,\Phi}(\eta)
>     = \lim_{L\to\infty} \frac{1}{L^d}\ln Z_{B_L}^{\mathrm{free}} \tag{11.8}
> $$
>
>   存在有限，与 $(\Lambda_n)$ 及 $\eta$ 的选取均无关，称为**热力学气压**（thermodynamic pressure，或自由能密度 $-\beta f$）。
> 2. **比相对熵**：对任意 $\mu\in\mathcal{M}_{1,\theta}(\Omega)$，有限体相对熵对不相交区域超可加：$H_{\Lambda_1\cup\Lambda_2}(\mu\mid\nu) \ge H_{\Lambda_1}(\mu\mid\nu) + H_{\Lambda_2}(\mu\mid\nu)$，因此**比相对熵**（specific relative entropy）
>
> $$
> h(\mu\mid\nu) \coloneqq \lim_{L\to\infty} \frac{1}{L^d} H_{B_L}(\mu\mid\nu)
>     = \sup_{L\ge 1} \frac{1}{L^d} H_{B_L}(\mu\mid\nu) \in [0,+\infty] \tag{11.9}
> $$
>
>   存在，且为 $\mathcal{M}_{1,\theta}(\Omega)$ 上的仿射、弱-$*$ 下半连续泛函。

**证明.** (1) 定义边界残差 $r(\Lambda) \coloneqq \sum_{x\in\Lambda}\sum_{A\ni x,\, A\cap\Lambda^c\neq\emptyset}\|\Phi_A\|_\infty$。对任意 $R>0$ 按 $x\in\partial_R\Lambda$ 与否拆分，得 $r(\Lambda)/|\Lambda| \le (|\partial_R\Lambda|/|\Lambda|)\|\Phi\| + \sum_{A\ni 0,\,\mathrm{diam}(A)>R}\|\Phi_A\|_\infty$。先令 $n\to\infty$ 再令 $R\to\infty$ 知 $r(\Lambda_n)/|\Lambda_n|\to 0$。由 $|H_\Lambda^\Phi(\cdot\mid\eta) - H_\Lambda^{\mathrm{free}}| \le r(\Lambda)$ 得 $|\ln Z_\Lambda^{\beta,\Phi}(\eta) - \ln Z_\Lambda^{\mathrm{free}}| \le \beta r(\Lambda)$，故极限与 $\eta$ 无关。固定 $L\ge 1$，对 $N = qL + s$（$0\le s < L$）用 $q^d$ 个不相交 $B_L$ 平移铺砌 $B_{qL}\subset B_N$。块间耦合与余块 $B_N\setminus B_{qL}$ 能量分别不超过 $q^d r(B_L)$ 与 $|B_N\setminus B_{qL}|\|\Phi\|$，而 $\nu_{B_N}$ 为乘积测度，故

$$
\left|\frac{\ln Z_{B_N}^{\mathrm{free}}}{N^d} - \frac{q^d L^d}{N^d}\frac{\ln Z_{B_L}^{\mathrm{free}}}{L^d}\right|
  \le \beta\frac{r(B_L)}{L^d} + \beta\left(1 - \frac{q^d L^d}{N^d}\right)\|\Phi\|.
$$

令 $N\to\infty$ 得上下极限之差不超过 $2\beta r(B_L)/L^d$，再令 $L\to\infty$ 证得收敛；对一般 van Hove 序列以 $B_L$ 网格铺砌内部并估计余边即得同一极限。

(2) 对不相交 $\Lambda_1,\Lambda_2\subset_{\mathrm{fin}}{\mathbb{Z}}^d$，由 $\nu_{\Lambda_1\cup\Lambda_2} = \nu_{\Lambda_1}\otimes\nu_{\Lambda_2}$ 直接展开对数密度比得 $H_{\Lambda_1\cup\Lambda_2}(\mu\mid\nu) = H_{\Lambda_1}(\mu\mid\nu) + H_{\Lambda_2}(\mu\mid\nu) + H(\mu_{\Lambda_1\cup\Lambda_2}\mid\mu_{\Lambda_1}\otimes\mu_{\Lambda_2})$。将 $B_N$ 拆为 $q^d$ 个 $B_L$ 平移及余集，利用非负性与平移不变性得 $H_{B_N}(\mu\mid\nu) \ge q^d H_{B_L}(\mu\mid\nu)$，除以 $N^d$ 令 $N\to\infty$ 并对 $L$ 取上确界即证 (11.9)。由对偶变分式 $H_\Lambda(\mu\mid\nu) = \sup_{g\in C(E^\Lambda)}\{\int g\,\mathrm{d}\mu_\Lambda - \ln\int e^g\,\mathrm{d}\nu_\Lambda\}$ 知 $H_{B_L}(\cdot\mid\nu)$ 弱-$*$ 下半连续，其上确界 $h(\cdot\mid\nu)$ 亦然；仿射性由凸性与 $H_\Lambda(t\mu_1+(1-t)\mu_2\mid\nu) \ge tH_\Lambda(\mu_1\mid\nu)+(1-t)H_\Lambda(\mu_2\mid\nu) - \ln 2$ 除以 $|\Lambda|\to\infty$ 立得。 $\blacksquare$

> [!IMPORTANT] 定理 11.4（Lanford–Ruelle 变分原理）
> 设 $\Phi$ 平移不变且 $\|\Phi\| < \infty$，则：
>
> 1. 热力学气压满足精确变分等式：
>
> $$
> \psi(\beta,\Phi) = \sup_{\mu\in\mathcal{M}_{1,\theta}(\Omega)} \bigl\{ -\beta u_\Phi(\mu) - h(\mu\mid\nu) \bigr\}. \tag{11.10}
> $$
> 2. 平移不变测度 $\mu\in\mathcal{M}_{1,\theta}(\Omega)$ 达到式 (11.10) 的上确界（称作**平衡态**（equilibrium state）），当且仅当 $\mu\in\mathcal{G}_\theta(\gamma)$。

**证明.** 记 $\gamma_\Lambda^{\mathrm{free}}$ 为自由边界 Gibbs 测度 $\mathrm{d}\gamma_\Lambda^{\mathrm{free}}/\mathrm{d}\nu_\Lambda = e^{-\beta H_\Lambda^{\mathrm{free}}}/Z_\Lambda^{\mathrm{free}}$。对任意 $\mu\in\mathcal{M}_{1,\theta}(\Omega)$ 与 $B_L$，展开相对熵得有限体 Gibbs 恒等式：

$$
0 \le H_{B_L}(\mu_{B_L}\mid\gamma_{B_L}^{\mathrm{free}})
  = H_{B_L}(\mu\mid\nu) + \beta\int H_{B_L}^{\mathrm{free}}\,\mathrm{d}\mu + \ln Z_{B_L}^{\mathrm{free}}. \tag{11.11}
$$

因 $|L^{-d}\int H_{B_L}^{\mathrm{free}}\,\mathrm{d}\mu - u_\Phi(\mu)| \le r(B_L)/L^d \to 0$，将式 (11.11) 除以 $L^d$ 令 $L\to\infty$ 立得 $-\beta u_\Phi(\mu) - h(\mu\mid\nu) \le \psi(\beta,\Phi)$。

反之，若 $\mu\in\mathcal{G}_\theta(\gamma)$，由 DLR 方程 $\mu_{B_L}(\cdot) = \int \gamma_{B_L}(\cdot\mid\eta)\,\mu(\mathrm{d}\eta)$ 与密度比界 $\mathrm{d}\gamma_{B_L}(\cdot\mid\eta)/\mathrm{d}\gamma_{B_L}^{\mathrm{free}} \le e^{2\beta r(B_L)}$，由凸性得 $H_{B_L}(\mu_{B_L}\mid\gamma_{B_L}^{\mathrm{free}}) \le 2\beta r(B_L)$；除以 $L^d$ 令 $L\to\infty$ 得等号。对任意 $\rho\in\mathcal{G}(\gamma)$ 取平移平均 $L^{-d}\sum_{x\in B_L}\theta_x^*\rho$ 的弱-$*$ 聚点知 $\mathcal{G}_\theta(\gamma)\neq\emptyset$，故式 (11.10) 成立。

现证逆命题：设 $\mu\in\mathcal{M}_{1,\theta}(\Omega)$ 满足 $h(\mu\mid\nu) + \beta u_\Phi(\mu) + \psi(\beta,\Phi) = 0$。固定块 $\Delta = B_k$ 与截断半径 $r\ge 1$，记 $\Phi^{(r)}$ 为仅保留 $\mathrm{diam}(A)\le r$ 项的截断势，残余界 $\varepsilon_r \coloneqq \sum_{A\ni 0,\,\mathrm{diam}(A)>r}\|\Phi_A\|_\infty\to 0$，记 $\Sigma_r \coloneqq \{x\in{\mathbb{Z}}^d:\dist_\infty(x,\Delta)\le r\}$。取整数 $r$ 及 $L > k + 2r$，令 $W \coloneqq \bigcup_{z\in L{\mathbb{Z}}^d}(\Delta+z)$。构造 $L{\mathbb{Z}}^d$-不变测度 $\tilde\mu$：保持 $\tilde\mu|_{W^c}=\mu|_{W^c}$，给定 $\sigma_{W^c}$ 时各块 $\Delta+z$ 独立依有限程核 $\gamma_{\Delta+z}^{(r)}(\cdot\mid\sigma_{W^c})$ 抽样（因块间距 $> 2r$，各块在 $\Phi^{(r)}$ 下互不耦合）。令 $\bar\mu \coloneqq L^{-d}\sum_{x\in B_L}\theta_x^*\tilde\mu \in \mathcal{M}_{1,\theta}(\Omega)$，按边长 $L$ 的格胞分块，对 $\tilde\mu$ 应用命题 11.3(2)。各平移的单位格点比熵相同（将平移后的大盒夹在边长相差 $2L$ 的整格胞盒之间），有限混合对总熵的修正至多为 $\ln L^d$。因此 $h(\bar\mu\mid\nu)$ 等于 $\tilde\mu$ 的单位格点比熵，而 $u_\Phi(\bar\mu)$ 等于 $\tilde\mu$ 在一个格胞内的平均能量密度。

取大盒 $D_m=\{-r,\ldots,mL-r-1\}^d$，使 $W\cap D_m$ 中的 $m^d$ 个块 $\Delta_j$ 连同各自的 $r$-邻域均落在盒内。令 $U_m=D_m\setminus W$，以下大盒和 $U_m$ 上的能量均取自由边界。于是

$$
H_{D_m}^{\Phi^{(r)}}(\sigma)=H_{U_m}^{\Phi^{(r)}}(\sigma_{U_m})+
 \sum_{j=1}^{m^d} H_{\Delta_j}^{\Phi^{(r)}}(\sigma_{\Delta_j}\mid\sigma_{U_m}).
$$

由相对熵链式法则，因 $\mu,\tilde\mu$ 在 $U_m$ 上边缘相同，所有 $U_m$ 项及 $\int\ln Z_{\Delta_j}^{(r)}(\sigma_{U_m})$ 悉数抵消，而 $\tilde\mu$ 在给定 $\sigma_{U_m}$ 后于 $W\cap D_m$ 上恰为乘积核 $\bigotimes_j\gamma_{\Delta_j}^{(r)}(\cdot\mid\sigma_{U_m})$，故

$$
\begin{aligned}
&\bigl[H_{D_m}(\mu\mid\nu) + \beta\textstyle\int H_{D_m}^\Phi\,\mathrm{d}\mu\bigr]
   - \bigl[H_{D_m}(\tilde\mu\mid\nu) + \beta\textstyle\int H_{D_m}^\Phi\,\mathrm{d}\tilde\mu\bigr] \\
  &\quad = \int H\Bigl(\mu_{W\cap D_m}(\cdot\mid\sigma_{U_m}) \,\Big|\, \bigotimes_{j=1}^{m^d}\gamma_{\Delta_j}^{(r)}(\cdot\mid\sigma_{U_m})\Bigr)\mathrm{d}\mu \\
  &\qquad + \beta\int\bigl(H_{D_m}^\Phi - H_{D_m}^{\Phi^{(r)}}\bigr)\,\mathrm{d}(\mu-\tilde\mu).
\end{aligned}
$$

第一项由相对熵对乘积测度的超可加性不小于 $\sum_{j=1}^{m^d}\int H(\mu_{\Delta_j}(\cdot\mid\mathcal{F}_{U_m})\mid\gamma_{\Delta_j}^{(r)})\,\mathrm{d}\mu$；对每个块，因 $\Sigma_r+z_j\setminus\Delta_j\subset U_m$ 且 $\gamma_{\Delta_j}^{(r)}$ 仅依赖 $\Sigma_r+z_j\setminus\Delta_j$，由条件相对熵在粗化 $\sigma$-代数下的单调下降性与平移不变性，每块均不小于 $\int H(\mu_\Delta(\cdot\mid\mathcal{F}_{\Sigma_r\setminus\Delta})\mid\gamma_\Delta^{(r)})\,\mathrm{d}\mu$。第二项中凡 $A\subset U_m$ 精确抵消，仅剩与 $W$ 相交且 $\mathrm{diam}(A)>r$ 诸项，绝对值至多 $2\beta m^d |\Delta|\varepsilon_r$。全式除以 $(mL)^d$ 令 $m\to\infty$，由 $\mu$ 的极小性（左端极限 $\le 0$）并同乘 $L^d$，得

$$
\int H\bigl(\mu_\Delta(\cdot\mid\mathcal{F}_{\Sigma_r\setminus\Delta}) \,\big|\, \gamma_\Delta^{(r)}(\cdot\mid\cdot)\bigr)\,\mathrm{d}\mu
  \le 2\beta|\Delta|\,\varepsilon_r.
$$

应用 Pinsker 不等式 $\|p-q\|_{\mathrm{TV}}\le\sqrt{2H(p\mid q)}$ 与 Cauchy–Schwarz 不等式，得 $\int \|\mu_\Delta(\cdot\mid\mathcal{F}_{\Sigma_r\setminus\Delta}) - \gamma_\Delta^{(r)}(\cdot\mid\cdot)\|_{\mathrm{TV}}\,\mathrm{d}\mu \le 2\sqrt{\beta|\Delta|\,\varepsilon_r} \to 0$（$r\to\infty$）。由 Lévy 鞅收敛定理 $\mu_\Delta(f\mid\mathcal{F}_{\Sigma_r\setminus\Delta})\to\mu_\Delta(f\mid\mathcal{F}_{\Delta^c})$ 于 $L^1(\mu)$，且由式 (11.1) 知 $\gamma_\Delta^{(r)}(f\mid\eta)\to\gamma_\Delta(f\mid\eta)$ 一致成立，故 $\mu_\Delta(f\mid\mathcal{F}_{\Delta^c})=\gamma_\Delta(f\mid\cdot)$（$\mu$-a.s.），即 $\mu\in\mathcal{G}_\theta(\gamma)$。 $\blacksquare$

从大偏差视角（卷七第 7 章）观之，在独立参考测度 $\nu$ 下，经验场 $R_L \coloneqq L^{-d}\sum_{x\in B_L}\delta_{\theta_x\sigma}$ 满足以比相对熵 $h(\mu\mid\nu)$ 为速率函数的 Sanov 大偏差原理；经指数倾斜 $e^{-\beta H_{B_L}^{\mathrm{free}}}$ 后，由 Varadhan 引理，自由边界 Gibbs 测度 $\gamma_{B_L}^{\mathrm{free}}$ 满足以 $I_\Phi(\mu) \coloneqq h(\mu\mid\nu) + \beta u_\Phi(\mu) + \psi(\beta,\Phi) \ge 0$ 为速率函数的大偏差原理，其零点集恰为平移不变 Gibbs 测度集 $\mathcal{G}_\theta(\gamma)$。

## 11.2 高温唯一性、团簇展开与低温 Peierls 相变

建立 DLR 框架后，核心问题是判定给定规格 $\gamma$ 何时仅有唯一解（单相区）、何时存在多个解（多相共存区）。高温区有两大工具：纯概率耦合的 Dobrushin 唯一性判准与组合解析的 Kotecký–Preiss 团簇展开；低温区则以二维 Ising 模型的 Peierls 等高线论证为典范。

> [!IMPORTANT] 定理 11.5（Dobrushin 相互影响矩阵、高温唯一性与关联指数衰减）
> 对准局域 Gibbs 规格 $\gamma$，定义**Dobrushin 相互影响矩阵**（Dobrushin interdependence matrix）$C = (C_{ij})_{i,j\in{\mathbb{Z}}^d}$ 及其收缩系数 $\alpha$ 为
>
> $$
> C_{ij} \coloneqq \sup_{\eta\equiv\zeta\text{ 于 }\{j\}^c} d_{\mathrm{TV}}\bigl(\gamma_{\{i\}}(\sigma_i\in\cdot\mid\eta),\,\gamma_{\{i\}}(\sigma_i\in\cdot\mid\zeta)\bigr),
>   \qquad
>   \alpha \coloneqq \sup_{i\in{\mathbb{Z}}^d}\sum_{j\in{\mathbb{Z}}^d} C_{ij}, \tag{11.12}
> $$
>
> 以下单点核的全变差均只比较被更新的自旋 $\sigma_i$ 的分布。记 $d_{\mathrm{TV}}(p,q) \coloneqq \sup_{A}|p(A)-q(A)|$，显然 $C_{ii}=0$。若满足**Dobrushin 唯一性条件** $\alpha < 1$，记 $D \coloneqq \sum_{n=0}^\infty C^n = (I - C)^{-1}$，则：
>
> 1. **唯一性**：$|\mathcal{G}(\gamma)| = 1$。
> 2. **规格比较界**：设 $\mu\in\mathcal{G}(\gamma)$、$\tilde\mu\in\mathcal{G}(\tilde\gamma)$，记 $b_j \coloneqq \sup_\eta d_{\mathrm{TV}}(\gamma_{\{j\}}(\cdot\mid\eta),\tilde\gamma_{\{j\}}(\cdot\mid\eta))$；对任意局域函数 $f$，令单点振幅 $\delta_i(f) \coloneqq \sup_{\sigma\equiv\tau\text{ 于 }\{i\}^c}|f(\sigma)-f(\tau)|$，则
>
> $$
> |\mu(f) - \tilde\mu(f)| \le \sum_{i,j\in{\mathbb{Z}}^d} \delta_i(f)\,D_{ij}\,b_j. \tag{11.13}
> $$
> 3. **关联指数衰减**：若相互作用具有有限程 $R$（即 $\|i-j\|_1 > R$ 时 $C_{ij}=0$），则对支于不相交有限集 $A,B\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 的有界局域函数 $f,g$（记 $\mathrm{osc}(g)\coloneqq \sup g - \inf g$），
>
> $$
> \bigl|\operatorname{Cov}_\mu(f,g)\bigr|
>     \le \frac{1}{2}\,\mathrm{osc}(g)\Bigl(\sum_{i\in A}\delta_i(f)\Bigr)
>         \frac{\alpha^{\lceil \dist_1(A,B)/R\rceil}}{1-\alpha}. \tag{11.14}
> $$

**证明.** (1)–(2) 设 $\mathcal{C}(\mu,\tilde\mu)$ 为 $\mu$ 与 $\tilde\mu$ 在 $\Omega\times\Omega$ 上的全体弱-$*$ 紧致耦合测度，记失配概率 $\rho_i(\pi) \coloneqq \pi(\{\sigma_i\neq\tau_i\})\in[0,1]$。取正可和权 $w_i > 0$（$\sum_i w_i < \infty$）；因 $\{(\sigma,\tau):\sigma_i\neq\tau_i\}$ 为开集，$\pi\mapsto\sum_{i} w_i\rho_i(\pi)$ 弱-$*$ 下半连续，故在 $\mathcal{C}(\mu,\tilde\mu)$ 上达到极小值，记极小化耦合为 $\pi^*$。

固定 $i\in{\mathbb{Z}}^d$，从 $(\sigma,\tau)\sim\pi^*$ 出发仅重抽第 $i$ 坐标：给定 $(\sigma_{\{i\}^c},\tau_{\{i\}^c})$，用最大耦合联合抽取 $(\sigma_i',\tau_i')$ 使其边缘分别为 $\gamma_{\{i\}}(\cdot\mid\sigma)$ 与 $\tilde\gamma_{\{i\}}(\cdot\mid\tau)$，失配概率恰为 $d_{\mathrm{TV}}(\gamma_{\{i\}}(\cdot\mid\sigma),\tilde\gamma_{\{i\}}(\cdot\mid\tau))$。由 DLR 方程知新测度 $\pi^{*(i)}\in\mathcal{C}(\mu,\tilde\mu)$，且对一切 $k\neq i$ 有 $\rho_k(\pi^{*(i)}) = \rho_k(\pi^*)$。由 $\pi^*$ 的极小性得 $\rho_i(\pi^*) \le \rho_i(\pi^{*(i)})$。再由三角不等式与准局域性逐坐标插值：

$$
d_{\mathrm{TV}}\bigl(\gamma_{\{i\}}(\cdot\mid\sigma),\tilde\gamma_{\{i\}}(\cdot\mid\tau)\bigr)
  \le \sum_{j\in{\mathbb{Z}}^d} C_{ij}\,\mathbf{1}_{\{\sigma_j\neq\tau_j\}} + b_i.
$$

对 $\pi^*$ 积分得逐分量不等式 $\rho_i(\pi^*) \le b_i + \sum_j C_{ij}\rho_j(\pi^*)$。迭代 $N$ 次并利用 $C_{ij}\ge 0$ 与 $\|C^N\rho\|_\infty \le \alpha^N\to 0$，得 $\rho_i(\pi^*) \le \sum_j D_{ij} b_j$。对任意局域函数 $f$，望远镜展开 $|f(\sigma)-f(\tau)| \le \sum_i \delta_i(f)\mathbf{1}_{\{\sigma_i\neq\tau_i\}}$ 积分即证 (11.13)。当 $\tilde\gamma=\gamma$ 时 $b_j\equiv 0$，故 $\mu=\tilde\mu$，证毕 (1)。

(3) 改写 $\operatorname{Cov}_\mu(f,g) = \frac{1}{2}\iint (g(\eta)-g(\zeta))\bigl(\mu(f\mid\mathcal{F}_B)(\eta) - \mu(f\mid\mathcal{F}_B)(\zeta)\bigr)\,\mu(\mathrm{d}\eta)\mu(\mathrm{d}\zeta)$。在 ${\mathbb{Z}}^d\setminus B$ 上，$\mu(\cdot\mid\sigma_B=\eta_B)$ 与 $\mu(\cdot\mid\sigma_B=\zeta_B)$ 是不同固定外部边界对应的限制规格的唯一 Gibbs 测度，它们在 $j\notin B$ 处的单点差异满足 $b_j(\eta_B,\zeta_B) \le \sum_{k\in B} C_{jk}$。由于限制矩阵 $C|_{{\mathbb{Z}}^d\setminus B}$ 逐元不大于 $C$，应用 (11.13) 得

$$
\bigl|\mu(f\mid\mathcal{F}_B)(\eta) - \mu(f\mid\mathcal{F}_B)(\zeta)\bigr|
  \le \sum_{i\in A}\delta_i(f)\sum_{k\in B} (DC)_{ik}.
$$

因 $DC = \sum_{n=1}^\infty C^n$ 且单步范围不超过 $R$，当 $n < m \coloneqq \lceil\dist_1(A,B)/R\rceil$ 时 $(C^n)_{ik}=0$（$i\in A,k\in B$），故 $\sum_{k\in B}(DC)_{ik} \le \sum_{n=m}^\infty \alpha^n = \frac{\alpha^m}{1-\alpha}$。结合 $|g(\eta)-g(\zeta)|\le\mathrm{osc}(g)$ 即证 (11.14)。 $\blacksquare$

#### 例 11.6（一维 Ising 转移矩阵与二维 Ising 的 Dobrushin 高温阈值）

考虑最近邻铁磁 Ising 模型 $H_\Lambda = -J\sum_{\langle x,y\rangle}\sigma_x\sigma_y - h\sum_x\sigma_x$（$J>0$，$\sigma_x\in\{-1,+1\}$）。
(1) 在 $d=1$ 周期链 ${\mathbb{Z}}/N{\mathbb{Z}}$ 上，零场配分函数可用 $2\times 2$ 严格正转移矩阵 $T = \left(\begin{smallmatrix}e^{\beta J}&e^{-\beta J}\\e^{-\beta J}&e^{\beta J}\end{smallmatrix}\right)$ 写成 $Z_N = \operatorname{Tr}(T^N) = \lambda_+^N + \lambda_-^N$，其中 $\lambda_+ = 2\cosh(\beta J) > \lambda_- = 2\sinh(\beta J) > 0$。故热力学气压 $\psi(\beta,0) = \ln(\cosh\beta J)$（相对均匀测度 $\lambda_0$）对一切 $\beta\in(0,\infty)$ 实解析，且热力学极限中的两点关联 $\langle\sigma_0\sigma_r\rangle = (\tanh\beta J)^r = e^{-r/\xi(\beta)}$ 具非零有限关联长度 $\xi(\beta) = -1/\ln\tanh(\beta J)$，一维短程 Ising 模型在任意正温度下无相变（含外场解见习题 11.1）。

(2) 在 ${\mathbb{Z}}^2$ 上，单点条件分布为 $\gamma_{\{i\}}(\sigma_i=+1\mid\eta) = \frac{1}{2}\bigl[1 + \tanh\bigl(\beta J S_i(\eta) + \beta h\bigr)\bigr]$（$S_i(\eta) = \sum_{k\sim i}\eta_k$）。翻转单个邻点 $\eta_j$ 使 $S_i$ 改变 $2$，由 $\tanh'(t) = \operatorname{sech}^2(t)$ 的偶对称单调性，对一切 $h\in{\mathbb{R}}$ 均有 $C_{ij}\le\tanh(\beta J)$（$i\sim j$），从而 $4\tanh(\beta J)<1 \iff \beta J < \operatorname{artanh}(1/4)\approx 0.2554$ 保证全外场唯一性；当 $h=0$ 时，其余三个邻点之和为奇数，极大值在 $|s|=1$ 处取到，得精确值 $C_{ij}|_{h=0} = \frac{1}{2}\tanh(2\beta J)$，对应锐化阈值 $\beta J < \frac{1}{4}\ln 3 \approx 0.2747$（见习题 11.2）。

Dobrushin 判准仅给出唯一性与关联指数衰减，尚不能直接证明自由能的高温实解析性；为此引入抽象聚合物模型与**团簇展开**（cluster expansion）。设 $\mathcal{P}$ 为可数**聚合物**（polymer）集合，配以对称自反的**不相容关系** $\gamma\not\perp\gamma'$（相容记作 $\gamma\perp\gamma'$）及复权 $w:\mathcal{P}\to{\mathbb{C}}$。对有限 $\Lambda\subset\mathcal{P}$，定义聚合物配分函数

$$
\Xi(\Lambda) \coloneqq 1 + \sum_{n=1}^\infty \frac{1}{n!}
  \sum_{(\gamma_1,\dots,\gamma_n)\in\Lambda^n}
  \prod_{i=1}^n w(\gamma_i) \prod_{1\le i<j\le n}\mathbf{1}_{\{\gamma_i\perp\gamma_j\}}. \tag{11.15}
$$

令 $\zeta(\gamma,\gamma') \coloneqq -\mathbf{1}_{\{\gamma\not\perp\gamma'\}}$，将 $\prod_{i<j}(1+\zeta(\gamma_i,\gamma_j))$ 按图展开并按连通分支取形式对数（组合指数公式），即得 Mayer 团簇展开形式级数

$$
\ln\Xi(\Lambda) = \sum_{n=1}^\infty \frac{1}{n!}
    \sum_{(\gamma_1,\dots,\gamma_n)\in\Lambda^n} \phi^T(\gamma_1,\dots,\gamma_n)\prod_{i=1}^n w(\gamma_i), \tag{11.16}
$$

其中**Ursell 截断函数**（Ursell function）定义为 $\phi^T(\gamma_1)\coloneqq 1$，对 $n\ge 2$ 有 $\phi^T(\gamma_1,\dots,\gamma_n) \coloneqq \sum_{G\in\mathcal{C}(H(\gamma_1,\dots,\gamma_n))} (-1)^{|E(G)|}$，这里 $H(\gamma_1,\dots,\gamma_n)$ 是顶点集 $\{1,\dots,n\}$ 上以 $\{i,j\}:\gamma_i\not\perp\gamma_j$ 为边的图，$\mathcal{C}(H)$ 为其连通生成子图全体。

> [!IMPORTANT] 引理 11.7（Penrose 树图不等式）
> 对任意有限图 $H = (V,E)$，记 $\mathcal{T}(H)$ 为 $H$ 的生成树全体，则
>
> $$
> \Bigl|\sum_{G\in\mathcal{C}(H)} (-1)^{|E(G)|}\Bigr| \le \#\mathcal{T}(H). \tag{11.17}
> $$

**证明.** 标号 $V = \{0,1,\dots,n\}$ 并以 $0$ 为根。对每个 $G\in\mathcal{C}(H)$ 从 $0$ 执行广度优先搜索（BFS），记深度 $d_G(v)$，为每个 $v\neq 0$ 取深度 $d_G(v)-1$ 且标号最小的邻点为父节点 $p_G(v)$，得到规范生成树 $T = \tau(G)\in\mathcal{T}(H)$。对给定生成树 $T$，$\tau(G)=T$ 当且仅当 $T\subset G\subset T^{\max}$，其中 $T^{\max}$ 是在 $T$ 中添加全部不改变深度与最小父节点的容许边——即同层边 $d_T(u)=d_T(v)$ 以及跨层边 $d_T(u)=d_T(v)-1$ 且 $u > p_T(v)$——所成的最大图。故纤维 $\tau^{-1}(T)$ 为布尔区间 $[T, T^{\max}]$，其交错和为 $\sum_{G\in\tau^{-1}(T)} (-1)^{|E(G)|} = (-1)^{|E(T)|}\sum_{F\subset E(T^{\max})\setminus E(T)} (-1)^{|F|} = (-1)^n\,\mathbf{1}_{\{T^{\max}=T\}}$。对所有 $T\in\mathcal{T}(H)$ 求和并取绝对值即证式 (11.17)。 $\blacksquare$

> [!IMPORTANT] 定理 11.8（Kotecký–Preiss 团簇展开收敛判准与高温解析性）
> 若存在非负函数 $a:\mathcal{P}\to[0,\infty)$ 使对每个聚合物 $\gamma\in\mathcal{P}$ 皆有
>
> $$
> \sum_{\gamma'\in\mathcal{P}:\,\gamma'\not\perp\gamma} |w(\gamma')|\,e^{a(\gamma')} \le a(\gamma), \tag{11.18}
> $$
>
> 则对任意有限 $\Lambda\subset\mathcal{P}$：(1) $\Xi(\Lambda) \neq 0$ 且团簇展开级数 (11.16) 绝对收敛；(2) 对每个 $\gamma_0\in\Lambda$，固定根聚合物的绝对级数满足一致界
>
> $$
> 1 + \sum_{n=1}^\infty \frac{1}{n!}
>   \sum_{(\gamma_1,\dots,\gamma_n)\in\Lambda^n}
>   \bigl|\phi^T(\gamma_0,\gamma_1,\dots,\gamma_n)\bigr|\prod_{i=1}^n |w(\gamma_i)|
>   \le e^{a(\gamma_0)}. \tag{11.19}
> $$
>
> 特别地，若平移不变格点模型的聚合物权 $w_\beta(\gamma)$ 在复参数 $\beta$ 的某开邻域内全纯，聚合物有有限支集且按支集相交判为不相容，并在每个紧子集上用 $|w_\beta|$ 的上确界一致满足 (11.18)，则该模型的无限体自由能密度在该邻域内解析（高温自由能实解析性）。

**证明.** 对 $N\ge 0$ 与 $\gamma_0\in\Lambda$，定义高度 $\le N$ 的有根标号生成树加权和

$$
T_N(\gamma_0) \coloneqq 1 + \sum_{n=1}^\infty \frac{1}{n!}
  \sum_{(\gamma_1,\dots,\gamma_n)\in\Lambda^n}
  \#\mathcal{T}_{\le N}\bigl(H(\gamma_0,\gamma_1,\dots,\gamma_n)\bigr) \prod_{i=1}^n |w(\gamma_i)|.
$$

按根 $0$ 的子节点数 $k\ge 0$ 分类：先对有序非空块大小 $n_1+\cdots+n_k=n$ 求和，每组有 $\frac{n!}{n_1!\cdots n_k!}$ 种标号分配，最后除以子树排序数 $k!$；每块选 $1$ 个顶点作根的子节点（$n_r$ 种选法），其余 $n_r-1$ 个顶点构成高度 $\le N-1$ 的子树。因子 $\frac{1}{n!}\cdot\frac{n!}{k! n_1!\cdots n_k!}\prod_{r=1}^k n_r = \frac{1}{k!}\prod_{r=1}^k\frac{1}{(n_r-1)!}$ 精确约简，给出树递归恒等式：

$$
T_0(\gamma_0) = 1,
  \qquad
  T_N(\gamma_0) = \exp\Biggl(\sum_{\gamma'\in\Lambda:\,\gamma'\not\perp\gamma_0} |w(\gamma')|\,T_{N-1}(\gamma')\Biggr).
$$

对 $N$ 归纳：$T_0(\gamma)=1\le e^{a(\gamma)}$；若 $T_{N-1}\le e^a$，由条件 (11.18) 立得 $T_N(\gamma_0) \le \exp\bigl(\sum_{\gamma'\not\perp\gamma_0}|w(\gamma')|e^{a(\gamma')}\bigr) \le e^{a(\gamma_0)}$。令 $N\to\infty$ 并结合引理 11.7 即证式 (11.19)。

将 $w(\gamma)$ 换为 $tw(\gamma)$（$|t|\le 1$）。由 $\frac{1}{(n+1)!}\le\frac{1}{n!}$ 与 (11.19) 知级数 $F(t)$ 在闭盘 $|t|\le 1$ 上绝对一致收敛，且 $|F(t)| \le \sum_{\gamma_0\in\Lambda}|w(\gamma_0)|e^{a(\gamma_0)}$。在 $|t|$ 充分小时由组合指数公式有 $\exp(F(t)) = \Xi_\Lambda(t)$，由解析延拓与闭盘连续性在 $t=1$ 处得 $\Xi(\Lambda) = e^{F(1)}\neq 0$ 与 $\ln\Xi(\Lambda)=F(1)$。若 $w_\beta(\gamma)$ 在复邻域 $U$ 内全纯且一致满足 (11.18)，则对平移不变格点聚合物模型（如高温 Ising 展开中取偶度连通边子图为聚合物、权 $w(\gamma)=(\tanh\beta J)^{|\gamma|}$、顶点集相交为不相容），将每个团簇的贡献在其支集上均分。由 (11.19)，每格点的绝对和不超过 $\sum_{\gamma\ni0}|w_\beta(\gamma)|e^{a(\gamma)}$，此和由任一含原点聚合物的 (11.18) 控制。每个固定团簇在盒内的平移数与盒体积之比趋于 $1$，故以格点体积归一化的对数配分函数在 $U$ 上局部一致收敛至全纯极限，从而证得高温自由能的实解析性。 $\blacksquare$

与高温唯一性相对，低温下短程相互作用的能量壁垒足以压制无序熵涨落，从而产生自发对称破缺。以二维零场铁磁 Ising 模型为例，给出 Peierls 等高线存在性证明。

> [!IMPORTANT] 定理 11.9（二维 Ising 模型的低温 Peierls 相变存在性）
> 考虑 ${\mathbb{Z}}^2$ 上零外场最近邻铁磁 Ising 模型 $H_\Lambda^\eta(\sigma) = -J\sum_{\{x,y\}\cap\Lambda\neq\emptyset,\, x\sim y}\sigma_x\sigma_y$（$J>0$），记全 $+$ 与全 $-$ 边界条件对应的有限体 Gibbs 测度为 $\mu_\Lambda^+$ 与 $\mu_\Lambda^-$，并令 $\mu^\pm\in\mathcal{G}(\gamma)$ 分别为沿 $\Lambda_n=[-n,n]^2\cap{\mathbb{Z}}^2$ 的任意弱-$*$ 聚点。则存在显式阈值 $\beta_0 J \le \frac{1}{4}\ln 15 \approx 0.6770$（精确求解计数界给出 $\beta_0 J \approx 0.6586$），使得当 $\beta > \beta_0$ 时：
>
> $$
> \mu^+(\sigma_0) > 0 > \mu^-(\sigma_0) = -\mu^+(\sigma_0), \tag{11.20}
> $$
>
> 因而 $\mu^+ \neq \mu^-$、$|\mathcal{G}(\gamma)| \ge 2$，且自由能（气压）在 $h=0$ 处呈现一级相变：$\partial_h^+\psi(\beta,0) \ge \beta\mu^+(\sigma_0) > 0 > \beta\mu^-(\sigma_0) \ge \partial_h^-\psi(\beta,0)$。

**证明.** 引入对偶格点 $({\mathbb{Z}}^2)^* \coloneqq {\mathbb{Z}}^2 + (\frac{1}{2},\frac{1}{2})$。对任意满足 $\sigma_{\Lambda^c}\equiv +1$ 的配置 $\sigma$，将每条异号边（$\sigma_x\neq\sigma_y$）所垂直平分的对偶边涂黑，每个对偶顶点的度必为偶数（$0,2$ 或 $4$）。在 $4$ 度顶点处统一采用东北–西南圆角拆分规则（北边配东边、南边配西边），使边集唯一分解为若干无公共边、互不穿越的闭合多边形，称为**Peierls 等高线**（Peierls contours），记作集合 $\Gamma(\sigma)$。

若 $\sigma_0 = -1$，因 $\Lambda$ 外皆为 $+1$，原点必被至少一条等高线 $\gamma\in\Gamma(\sigma)$ 包围（记作 $\gamma\odot 0$）。对固定等高线 $\gamma$（周长 $|\gamma| = L\in\{4,6,8,\dots\}$），在事件 $\{\gamma\in\Gamma(\sigma)\}$ 上定义翻转映射 $\tau_\gamma(\sigma)$：将 $\gamma$ 内部所有格点自旋取反，外部保持不变。该操作消除跨过 $\gamma$ 的全部 $L$ 条异号边（每条能量降 $2J$），而内外任意边的同异号关系不变，故 $\Gamma(\tau_\gamma(\sigma)) = \Gamma(\sigma)\setminus\{\gamma\}$ 且 $H_\Lambda^+(\tau_\gamma(\sigma)) = H_\Lambda^+(\sigma) - 2JL$。因 $\tau_\gamma$ 在 $\{\gamma\in\Gamma(\sigma)\}$ 上单射，缩小配分函数分母至 $\tau_\gamma$ 像集即得**Peierls 能量界**：

$$
\mu_\Lambda^+\bigl(\gamma\in\Gamma(\sigma)\bigr)
  = \frac{\sum_{\sigma:\gamma\in\Gamma(\sigma)} e^{-\beta H_\Lambda^+(\sigma)}}{Z_\Lambda^+}
  \le \frac{\sum_{\sigma:\gamma\in\Gamma(\sigma)} e^{-\beta H_\Lambda^+(\tau_\gamma(\sigma)) - 2\beta JL}}{\sum_{\sigma:\gamma\in\Gamma(\sigma)} e^{-\beta H_\Lambda^+(\tau_\gamma(\sigma))}}
  = e^{-2\beta JL}. \tag{11.21}
$$

其次估计包围原点且周长为 $L$ 的等高线总数 $N(L)$。由于 $\gamma\odot 0$，射线 $\{(t,0):t>0\}$ 必与 $\gamma$ 相交；取最右交点对应的竖直对偶边，横坐标为 $k-\frac{1}{2}$。因 $\gamma$ 须跨过负半轴并闭合，水平跨度至少 $k$ 且至少含两条竖直边，故 $2k + 2 \le L$，即 $k\in\{1,\dots,\frac{L}{2}-1\}$ 至多有 $\frac{L}{2}-1 < \frac{L}{2}$ 种选择。自该边向上出发固定第一步后，中间 $L-2$ 步每步均不能原路折返（至多 $3$ 种选择），最后一步由闭合条件唯一确定，因此

$$
N(L) \le \frac{L}{2}\cdot 3^{L-2} < L\cdot 3^{L-1} \qquad (L = 4,6,8,\dots). \tag{11.22}
$$

联合式 (11.21)–(11.22) 并令 $q \coloneqq 9 e^{-4\beta J} < 1$（即 $\beta J > \frac{1}{2}\ln 3$），对一切含原点的有限盒 $\Lambda$ 一致成立：

$$
\mu_\Lambda^+(\sigma_0 = -1)
  \le \sum_{\gamma\odot 0}\mu_\Lambda^+(\gamma\in\Gamma(\sigma))
  \le \frac{1}{9}\sum_{k=2}^\infty k\,q^k
  = \frac{2q^2 - q^3}{9(1-q)^2}.
$$

当 $q \le \frac{3}{5}$（即 $\beta J \ge \frac{1}{4}\ln 15 \approx 0.6770$）时，右端不超过 $\frac{7}{20} < \frac{1}{2}$（精确求解 $< \frac{1}{2}$ 得 $q<\sqrt{7}-2$，即 $\beta J>\tfrac14\ln\frac{9}{\sqrt{7}-2}$）。在 $q\le 3/5$ 时，对一切 $\Lambda_n\ni 0$ 一致有 $\mu_{\Lambda_n}^+(\sigma_0) = 1 - 2\mu_{\Lambda_n}^+(\sigma_0=-1) \ge \frac{3}{10} > 0$。一般地，对每个固定的 $q<\sqrt{7}-2$，上式给出与体积无关的严格正下界。沿弱-$*$ 聚点取极限即得 $\mu^+(\sigma_0) > 0$；由 ${\mathbb{Z}}_2$ 自旋翻转对称性得 $\mu^-(\sigma_0) = -\mu^+(\sigma_0) < 0$，证毕式 (11.20)。

最后，由定理 11.4，对任意 $h\in{\mathbb{R}}$ 与 $\mu\in\mathcal{G}_\theta(\gamma|_{\beta,0})$ 有 $\psi(\beta, h) \ge \psi(\beta,0) + \beta h\,\mu(\sigma_0)$，故 $\beta\mu(\sigma_0)$ 属于凸函数 $h\mapsto\psi(\beta,h)$ 在 $h=0$ 处的次微分 $[\partial_h^-\psi(\beta,0), \partial_h^+\psi(\beta,0)]$。取平移平均后的 $\bar\mu^\pm\in\mathcal{G}_\theta(\gamma|_{\beta,0})$（由 FKG 单调性实际上 $\mu^\pm$ 本身即平移不变极端态），立得 $\partial_h^+\psi(\beta,0) > \partial_h^-\psi(\beta,0)$，外场导数在 $h=0$ 处发生跳跃。 $\blacksquare$

> **注 11.10（Pirogov–Sinai 低温理论与非对称多基态）**：
Peierls 证明的关键依赖 ${\mathbb{Z}}_2$ 翻转对称性：$\tau_\gamma$ 在消除等高线时不改变内外体相的自由能密度。对缺乏内禀对称性的多基态模型（如带晶体场的三态 Blume–Capel 模型 $E=\{-1,0,+1\}$，或高温无序相与低温有序相共存的 $q$-态 Potts 模型），不同基态在有限温度下的微扰涨落给出互异的自由能修正，单纯翻转映射不再成立。**Pirogov–Sinai 理论**（Pirogov–Sinai theory）系统解决了这一问题：设有限程格点模型具有有限个周期基态 $g_1,\dots,g_r$，且分隔不同基态的等高线满足 Peierls 能量下界 $E(\gamma)\ge\tau|\gamma|$（$\tau>0$）。对每个基态 $q$ 引入截断等高线聚合物模型，利用 Kotecký–Preiss 团簇展开（定理 11.8）构造**亚稳自由能密度**（metastable free energy）$f_q(\beta,\lambda)$；仅当 $f_q = \min_{1\le p\le r} f_p$ 时基态 $q$ 对应的低温纯相稳定存在。若参数能独立调节 $r-1$ 个基态能量差且 $\beta\gg 1$，在 $(r-1)$ 维微扰耦合空间 $\lambda$ 中，低温相图是 $T=0$ 基态相图的光滑形变，恰好在 $m$ 个亚稳自由能共同取最小值的余维 $(m-1)$ 流形上发生 $m$ 相共存。

## 11.3 连续对称性与配分函数复零点

二维 Ising 模型具有离散 ${\mathbb{Z}}_2$ 对称性，产生尺寸 $L$ 的反转畴壁需耗 $O(L)$ 表面能，在低温下战胜畴壁熵。然而当单格点自旋具有连续旋转对称性（如 $O(N)$ 群，$N\ge 2$）时，可用缓慢渐变的自旋波（Goldstone 模）将核心区域旋转有限角度 $\alpha$ 而无需形成尖锐畴壁。在 $d \le 2$ 维中，慢转自旋波的能量代价随尺度趋于零，阻断了任何正温度下的连续对称性自发破缺。

考虑 ${\mathbb{Z}}^d$ 上的经典 $O(N)$ 自旋模型（$N\ge 2$，含 $N=2$ 的经典 XY 模型 $S_x\in\mathbb{S}^1$ 与 $N=3$ 的经典 Heisenberg 模型 $S_x\in\mathbb{S}^2$）：单格点状态空间 $E = \mathbb{S}^{N-1}$ 配归一化 Haar 测度 $\lambda_0$，相互作用为

$$
H_\Lambda^\eta(S) \coloneqq -\sum_{\{x,y\}\cap\Lambda\neq\emptyset} J(x-y)\, S_x\cdot S_y, \tag{11.23}
$$

其中 $J(x) = J(-x)\in{\mathbb{R}}$ 满足有限二阶矩条件 $\sum_{x\in{\mathbb{Z}}^d}|J(x)|\,\|x\|_2^2 < \infty$。对 $R\in SO(N)$，记全局同时旋转 $(\mathcal{R}_R S)_x \coloneqq R S_x$。

> [!IMPORTANT] 定理 11.11（Mermin–Wagner–Hohenberg 定理）
> 设 $d \le 2$，$N \ge 2$，且耦合核满足 $\sum_{x\in{\mathbb{Z}}^d}|J(x)|\,\|x\|_2^2 < \infty$。则在任意逆温度 $\beta \in (0,\infty)$ 下，经典 $O(N)$ 模型 (11.23) 的每个 Gibbs 测度 $\mu\in\mathcal{G}(\gamma)$ 都严格保持全局连续旋转不变性：
>
> $$
> \mu \circ \mathcal{R}_R^{-1} = \mu \qquad (\forall\, R\in SO(N)). \tag{11.24}
> $$
>
> 特别地，自发磁化强度恒为零：对一切 $\mu\in\mathcal{G}(\gamma)$ 与 $x\in{\mathbb{Z}}^d$ 均有 $\mu(S_x) = 0$。

**证明.** 因 $SO(N)$ 由单参数子群 $R_\alpha = \exp(\alpha A)$（$A^\top = -A$ 且 $\|A\|_{\mathrm{op}}=1$）生成，仅需对任意 $\alpha\in{\mathbb{R}}$ 与有限区域 $\Delta\subset_{\mathrm{fin}}{\mathbb{Z}}^d$ 证明 $\mu|_{\mathcal{F}_\Delta} = (\mu\circ\mathcal{R}_{R_\alpha}^{-1})|_{\mathcal{F}_\Delta}$。

取 $r_0 \ge 2$ 使 $\Delta \subset \{x:\|x\|_2 \le r_0\}$。对充分大的 $L > r_0$，令 $\Lambda_L \coloneqq \{x\in{\mathbb{Z}}^d:\|x\|_2 \le L\}$，构造**慢转自旋波角函数** $\varphi_L : {\mathbb{Z}}^d\to{\mathbb{R}}$：

$$
\varphi_L(x) \coloneqq
  \begin{cases}
    \alpha, & \|x\|_2 \le r_0, \\
    \alpha\,\dfrac{\ln(L/\|x\|_2)}{\ln(L/r_0)}\text{（$d=2$）或 }\alpha\,\dfrac{L-|x|}{L-r_0}\text{（$d=1$）}, & r_0 < \|x\|_2 < L, \\
    0, & \|x\|_2 \ge L.
  \end{cases} \tag{11.25}
$$

定义局域扭转 $T_{\pm\varphi_L}:\Omega\to\Omega$ 为 $(T_{\pm\varphi_L}S)_x \coloneqq R_{\pm\varphi_L(x)} S_x$。它固定 $\Lambda_L^c$ 并在 $\Delta$ 上与 $\mathcal{R}_{R_{\pm\alpha}}$ 重合，且保持 $\lambda_0^{\otimes\Lambda_L}$ 不变，故密度比满足 $\frac{\mathrm{d}\gamma_{\Lambda_L}(\cdot\mid\eta)}{\mathrm{d}(\gamma_{\Lambda_L}\circ T_{\varphi_L}^{-1})(\cdot\mid\eta)}(S) = \exp\bigl(\beta[H_{\Lambda_L}^\eta(T_{-\varphi_L}S) - H_{\Lambda_L}^\eta(S)]\bigr)$。由 DLR 方程与相对熵联合凸性得

$$
H\bigl(\mu \mid \mu\circ T_{\varphi_L}^{-1}\bigr)
  \le \beta \int \bigl[H_{\Lambda_L}(T_{-\varphi_L}S) - H_{\Lambda_L}(S)\bigr]\,\mu(\mathrm{d} S).
$$

以 $-\varphi_L$ 替换 $\varphi_L$ 写出对偶式并与上式相加，一阶项抵消，结合 $H(\mu\mid\mu\circ T_{-\varphi_L}^{-1})\ge 0$ 得

$$
H\bigl(\mu \mid \mu\circ T_{\varphi_L}^{-1}\bigr)
  \le \beta \int \bigl[H_{\Lambda_L}(T_{\varphi_L}S) + H_{\Lambda_L}(T_{-\varphi_L}S) - 2 H_{\Lambda_L}(S)\bigr]\,\mu(\mathrm{d} S). \tag{11.26}
$$

对每对 $\{x,y\}$，记 $\delta_{xy} \coloneqq \varphi_L(x) - \varphi_L(y)$。由内积旋转不变性得 $(R_{\pm\varphi_L(x)}S_x)\cdot(R_{\pm\varphi_L(y)}S_y) = S_x\cdot R_{\mp\delta_{xy}}S_y$。因反对称矩阵 $A$ 的特征值为 $\pm i\lambda_k$（$|\lambda_k|\le 1$），对称矩阵 $R_\delta + R_{-\delta} - 2I$ 的特征值均为 $2(\cos(\lambda_k\delta)-1)\in[-\delta^2,0]$，故 $|S_x\cdot(R_{\delta_{xy}} + R_{-\delta_{xy}} - 2I)S_y| \le \delta_{xy}^2$。代入式 (11.26) 得核心熵–能量不等式：

$$
H\bigl(\mu \mid \mu\circ T_{\varphi_L}^{-1}\bigr)
  \le \beta \sum_{\{x,y\}} |J(x-y)|\,\bigl(\varphi_L(x) - \varphi_L(y)\bigr)^2. \tag{11.27}
$$

在 $d=2$ 中，按步长 $h=y-x\in{\mathbb{Z}}^2$ 改写右端为 $\frac{\beta}{2}\sum_h |J(h)|\sum_x (\varphi_L(x+h)-\varphi_L(x))^2$。对给定 $h\neq 0$，记 $M \coloneqq \max(r_0,\|h\|_2)$。核心区 $\|x\|_2 \le 2M$ 上 $\|x+h\|_2 \le 3M$，故 $|\varphi_L(x+h)-\varphi_L(x)| \le \frac{|\alpha|}{\ln(L/r_0)}\bigl(\ln\frac{3M}{\max(\|x\|_2,1)} + \ln\frac{3M}{\max(\|x+h\|_2,1)}\bigr)$，平方求和贡献 $O(M^2(\ln(L/r_0))^{-2})$，而 $M^2 \le r_0^2\|h\|_2^2$；在环形主区 $2M \le \|x\|_2 \le L+\|h\|_2$ 上，中值定理给出 $|\varphi_L(x+h)-\varphi_L(x)| \le \frac{2|\alpha|\,\|h\|_2}{\|x\|_2\ln(L/r_0)}$，在二维格点上对 $\|x\|_2^{-2}$ 求和为 $O(\ln(L/r_0))$，故 $\sum_{x\in{\mathbb{Z}}^2}(\varphi_L(x+h)-\varphi_L(x))^2 \le C\alpha^2\|h\|_2^2/\ln(L/r_0)$。由控制收敛与 $\sum_h|J(h)|\,\|h\|_2^2 < \infty$，式 (11.27) 右端以 $O((\ln L)^{-1})\to 0$（$d=1$ 以 $O(L^{-1})\to 0$）。在 $\mathcal{F}_\Delta$ 上 $T_{\varphi_L} = \mathcal{R}_{R_\alpha}$，由相对熵限制单调性与 Pinsker 不等式得 $\frac{1}{2}\|\mu|_{\mathcal{F}_\Delta} - (\mu\circ\mathcal{R}_{R_\alpha}^{-1})|_{\mathcal{F}_\Delta}\|_{\mathrm{TV}}^2 \le H(\mu\mid\mu\circ T_{\varphi_L}^{-1}) \to 0$，证毕式 (11.24)；由 $R_\alpha\mu(S_x)=\mu(S_x)$ 立推 $\mu(S_x)=0$。 $\blacksquare$

> **注 11.12（二维 XY 模型的 BKT 拓扑相变与准长程序）**：
定理 11.11 禁止了二维最近邻铁磁 XY 模型（$N=2$，$J>0$）在任意 $T>0$ 出现非零自发磁化（真长程序），但不意味着系统无相变。高温区（$\beta\ll 1$）由 Dobrushin 判准知两点关联指数衰减 $\langle S_0\cdot S_x\rangle \le Ce^{-|x|/\xi(\beta)}$；而在低温区（$\beta\gg 1$），系统发生**Berezinskii–Kosterlitz–Thouless（BKT）拓扑相变**，关联转为代数幂律衰减（**准长程序**（quasi-long-range order））：高斯自旋波近似 $\beta H \approx \frac{\beta J}{2}\sum|\nabla\theta|^2$ 预言 $\langle\cos(\theta_0-\theta_x)\rangle \sim |x|^{-1/(2\pi\beta J)}$，Fröhlich–Spencer 严格证明了低温下确实存在下界 $\langle S_0\cdot S_x\rangle \ge c|x|^{-\eta(\beta)}$。其物理机制为拓扑涡旋的熵–能量竞争：卷绕数 $n=\pm 1$ 的孤立涡旋具角梯度 $|\nabla\theta|\sim r^{-1}$，在尺寸 $L$、格距 $a$ 的盒子中能量为 $E_{\mathrm{vortex}}\approx\pi J\ln(L/a)$，而涡旋核心可置于 $(L/a)^2$ 个对偶方格，熵为 $S_{\mathrm{vortex}}\approx 2\ln(L/a)$，故孤立涡旋自由能 $F_{\mathrm{vortex}} = (\pi J - 2T)\ln(L/a)$ 在 $T_{\mathrm{BKT}}\approx \frac{\pi J}{2}$ 处变号——低于 $T_{\mathrm{BKT}}$ 时正反涡旋束缚成中性偶极对，高于 $T_{\mathrm{BKT}}$ 时涡旋解离为二维库仑等离子体，将幂律关联屏蔽为指数衰减。相比之下，三维及以上（$d\ge 3$）中球体电容为正，慢转自旋波梯度能量在 $L\to\infty$ 下保持严格正下界，连续对称性可在低温自发破缺（见第 12 章反射正性与红外界）。

转向复分析视角：尽管有限体配分函数在实参数轴永不为零，它在复外场平面上拥有丰富的复零点；当热力学极限 $\Lambda\uparrow{\mathbb{Z}}^d$ 令复零点夹逼实轴时，自由能失去解析性而发生相变。设有限图 $G=(V,E)$（$V=\{1,\dots,n\}$）赋予铁磁耦合 $J_{ij}=J_{ji}\ge 0$ 及复外场 $h_i\in{\mathbb{C}}$，Hamilton 量为 $H_V(\sigma) = -\sum_{\{i,j\}\in E}J_{ij}\sigma_i\sigma_j - \sum_{i\in V}h_i\sigma_i$。令复逸度 $z_i \coloneqq e^{-2\beta h_i}\in{\mathbb{C}}$、边权 $a_{ij} \coloneqq e^{-2\beta J_{ij}}\in(0,1]$，以 $S \coloneqq \{i\in V:\sigma_i=-1\}$ 标记配置并抽离非零因子 $\exp(\beta\sum_{e\in E}J_e + \beta\sum_{i\in V}h_i)$，配分函数化为多线性多项式：

$$
P_V(z_1,\dots,z_n) \coloneqq \sum_{S\subset V}
  \Bigl(\prod_{i\in S} z_i\Bigr)\Bigl(\prod_{\{i,j\}\in E:\, |S\cap\{i,j\}|=1} a_{ij}\Bigr). \tag{11.28}
$$

> [!IMPORTANT] 引理 11.13（Asano 收缩引理）
> 设双线性多项式 $Q(u,v) = A + Bu + Cv + Duv$（$A,B,C,D\in{\mathbb{C}}$）在开双圆盘 $\{|u|<1,\,|v|<1\}$ 上处处非零，则其**Asano 收缩**（Asano contraction）$(\mathcal{A}Q)(w) \coloneqq A + Dw$ 在开单位圆盘 $\{|w|<1\}$ 上处处非零。

**证明.** 取 $u=v=0$ 知 $A = Q(0,0) \neq 0$。反证：若存在 $|w| < 1$ 使 $A + Dw = 0$，则 $D\neq 0$ 且 $|A/D| = |w| < 1$。二次方程 $Q(u,u) = Du^2 + (B+C)u + A = 0$ 的两复根满足 $|u_1|\cdot|u_2| = |A/D| = |w| < 1$，故至少有一根（不妨设 $u_1$）满足 $|u_1| < 1$；此时 $(u_1,u_1)$ 落入开双圆盘且 $Q(u_1,u_1)=0$，矛盾。 $\blacksquare$

> [!IMPORTANT] 定理 11.14（Lee–Yang 圆定理）
> 设对一切边 $\{i,j\}\in E$ 皆有 $a_{ij}\in[-1,1]$（特别地，任意铁磁耦合 $J_{ij}\ge 0$ 对应 $a_{ij}=e^{-2\beta J_{ij}}\in(0,1]$）。若所有复变量满足 $|z_1|<1,\dots,|z_n|<1$（或全部满足 $|z_1|>1,\dots,|z_n|>1$），则 $P_V(z_1,\dots,z_n) \neq 0$。特别地，在均匀外场 $z_1=\cdots=z_n=z=e^{-2\beta h}$ 下，一元配分多项式 $P_V(z)$ 的全部复零点严格落在单位圆 $|z|=1$（即纯虚外场 $\operatorname{Re} h = 0$）上。

**证明.** 第一步（单边基例）：对单边 $e=\{i,j\}$ 与权 $a\in[-1,1]$，考察 $q_e(u,v) \coloneqq 1 + au + av + uv$。若 $|u|<1$ 且 $q_e(u,v)=0$：当 $a+u=0$ 时得 $1-a^2=0$，推出 $|u|=|a|=1$，矛盾；否则 $v = -(1+au)/(a+u)$，直接计算得 $|1+au|^2 - |a+u|^2 = (1 - a^2)(1 - |u|^2) \ge 0$，故 $|v| \ge 1$，可见 $q_e(u,v)$ 在 $\{|u|<1,\,|v|<1\}$ 上永不为零；孤立顶点因子 $1+z_k$ 同样在 $|z_k|<1$ 上非零。

第二步（Asano 收缩拼接）：对每条边 $e=\{i,j\}\in E$ 引入独立副本变量 $u_{e,i},u_{e,j}$，构造乘积多项式 $Q_0(\{u_{e,i}\}) \coloneqq \prod_{e=\{i,j\}\in E} q_e(u_{e,i}, u_{e,j}) \prod_{\deg(k)=0}(1+z_k)$，它在所有变量模小于 $1$ 的开多圆盘上非零。对每个度数 $d\ge 2$ 的顶点 $i\in V$（关联边 $e_1,\dots,e_d$），依次将副本变量 $(u_{e_1,i},u_{e_2,i})\mapsto w_2$、$(w_2,u_{e_3,i})\mapsto w_3,\dots$ 逐步作 Asano 收缩，直至融合为单一变量 $z_i$。每次收缩恰好剔除交叉项、仅保留两副本同时缺席（乘 $1$）或同时出现（乘新变量）的项，故对全部顶点完成收缩后所得多项式恰为式 (11.28) 的 $P_V(z_1,\dots,z_n)$。每次收缩固定其余模小于 $1$ 的变量并应用引理 11.13，归纳即证 $P_V(z_1,\dots,z_n)\neq 0$ 对一切 $|z_i|<1$ 成立。

第三步（回文对称性）：在式 (11.28) 中作补集替换 $S\mapsto V\setminus S$，因边界边集不变，得 $P_V(z_1,\dots,z_n) = (\prod_{i=1}^n z_i)\,P_V(z_1^{-1},\dots,z_n^{-1})$。故当所有 $|z_i|>1$ 时亦有 $P_V\neq 0$。令 $z_1=\cdots=z_n=z$，一元多项式 $P_V(z)$ 在 $|z|<1$ 与 $|z|>1$ 均无零点，故全部零点必落于单位圆 $|z|=1$。 $\blacksquare$

> [!IMPORTANT] 推论 11.15（非零外场自由能的实解析性）
> 设 ${\mathbb{Z}}^d$ 上平移不变铁磁 Ising 模型满足 $J(x)\ge 0$ 且 $\sum_{x\neq 0} J(x) < \infty$。则在任意 $\beta > 0$ 下，热力学气压 $h\mapsto\psi(\beta,h)$ 在 ${\mathbb{R}}\setminus\{0\}$ 上实解析（且全纯延拓至右半平面 $D_+ \coloneqq \{\operatorname{Re}h > 0\}$ 与左半平面 $D_-$）。特别地，铁磁 Ising 模型在非零外场处绝不发生相变，一切相变必发生于 $h=0$。

**证明.** 对 $h\in D_+$，$|z| = e^{-2\beta\operatorname{Re}h} < 1$。由定理 11.14，沿盒列 $\Lambda_n = B_n$，多项式 $P_{\Lambda_n}(z) = \prod_{k=1}^{|\Lambda_n|}(1 - z/\zeta_k)$（$|\zeta_k|=1$）在单连通域 $D_+$ 上处处非零，故 $f_n(h) \coloneqq |\Lambda_n|^{-1}\ln Z_{\Lambda_n}^{\mathrm{free}}(\beta,h)$（在 ${\mathbb{R}}_+$ 上取实分支）在 $D_+$ 上全纯。对任意紧集 $K\subset D_+$，令 $r_K \coloneqq \sup_{h\in K} e^{-2\beta\operatorname{Re}h} < 1$，每个因子满足 $1-r_K \le |1-z/\zeta_k| \le 1+r_K$ 且 $|\arg(1-z/\zeta_k)| \le \arcsin(r_K) < \frac{\pi}{2}$，从而

$$
\frac{1}{|\Lambda_n|}\bigl|\ln P_{\Lambda_n}(z)\bigr|
  \le \max\bigl(|\ln(1-r_K)|,\,\ln(1+r_K)\bigr) + \frac{\pi}{2}.
$$

于是 $\{f_n\}$ 在 $D_+$ 上构成局部一致有界的正规族。由命题 11.3 知 $f_n$ 在 ${\mathbb{R}}_+\subset D_+$ 上逐点收敛至 $\psi(\beta,h)$；依 Montel–Vitali 定理，$f_n$ 在 $D_+$ 上局部一致收敛于全纯极限，其在 ${\mathbb{R}}_+$ 上限制恰为 $\psi(\beta,h)$。结合偶对称性 $\psi(\beta,-h)=\psi(\beta,h)$ 即证 ${\mathbb{R}}\setminus\{0\}$ 上的实解析性。由 FKG 单调性，全 $+$ 与全 $-$ 边界的极限态平移不变，且在随机序下夹住一切 Gibbs 态。气压可微时，两极限态由变分原理在每一点有相同的磁化。取有序耦合，则两自旋之差非负且期望为零，故逐点几乎处处相等，唯一性得证。 $\blacksquare$

#### 例 11.16（$2\times 2$ 铁磁 Ising 方格配分函数的精确 Lee–Yang 零点）

考察 $4$-圈图 $C_4$（均匀铁磁耦合 $J>0$，$a = e^{-2\beta J}\in(0,1]$）。按 $|S|=0,1,2,3,4$ 清点割边数（$|S|=2$ 时含 $4$ 对相邻顶点各具 $2$ 条割边、$2$ 对对角顶点各具 $4$ 条割边），得回文多项式 $P_{C_4}(z) = 1 + 4a^2 z + (4a^2 + 2a^4)z^2 + 4a^2 z^3 + z^4$。除以 $z^2$ 并令 $u \coloneqq z + z^{-1}$，化为 $u^2 + 4a^2 u + (4a^2 + 2a^4 - 2) = 0$，判别式恰为完全平方 $8(1-a^2)^2$，解得两实根

$$
u_+ = \sqrt{2} - (2+\sqrt{2})a^2, \qquad u_- = -\sqrt{2} - (2-\sqrt{2})a^2.
$$

当 $a$ 由 $0$ 增至 $1$ 时，$u_\pm$ 分别由 $\pm\sqrt{2}$ 单调降至 $-2$，恒有 $u_\pm\in[-2,2]$，故全部 $4$ 个根 $z = \frac{1}{2}(u_\pm \pm i\sqrt{4-u_\pm^2})$ 严格位于单位圆 $|z|=1$。高温极限 $a\to 1$ 时四根汇聚于 $z=-1$；降温时零点沿单位圆向 $z=1$ 逼近，在无限体低温下最终夹逼正实轴 $z=1$ 而诱发 $h=0$ 处的一级相变。

## 11.4 数值实验：团簇蒙特卡洛、双峰相共存与复零点

在临界温度 $T_c$ 与低温相共存区，传统单自旋翻转 Metropolis 算法面临严重的**临界慢化**（critical slowing down，自关联时间 $\tau\sim L^z$，$z\approx 2.17$）与跨越相间自由能垒的指数滞留时间 $\tau\sim e^{c\beta L}$。借助卷七第 12 章的 Fortuin–Kasteleyn 随机簇表示，可将局部翻转升级为全局团簇翻转。

> [!IMPORTANT] 命题 11.17（Edwards–Sokal 耦合与 Swendsen–Wang 细致平衡）
> 对有限图 $G=(V,E)$ 上的零场铁磁 Ising 模型（耦合 $J>0$），令键激活概率 $p \coloneqq 1 - e^{-2\beta J}\in(0,1)$，在 $\{-1,+1\}^V\times\{0,1\}^E$ 上定义**Edwards–Sokal 联合分布**：
>
> $$
> \mu_{\mathrm{ES}}(\sigma,\omega) \coloneqq \frac{1}{Z_{\mathrm{ES}}}
>   \prod_{e=\{x,y\}\in E} \Bigl[(1-p)\,\mathbf{1}_{\{\omega_e=0\}} + p\,\mathbf{1}_{\{\omega_e=1,\,\sigma_x=\sigma_y\}}\Bigr]. \tag{11.29}
> $$
>
> 则：(1) $\mu_{\mathrm{ES}}$ 关于自旋 $\sigma$ 的边缘分布恰为 Ising Gibbs 测度 $\mu_G(\sigma)\propto\exp(\beta J\sum_{e}\sigma_x\sigma_y)$；关于键配置 $\omega$ 的边缘分布恰为 $q=2$ 随机簇测度 $\phi_{p,2}(\omega)\propto p^{|\omega|}(1-p)^{|E|-|\omega|} 2^{k(\omega)}$（$k(\omega)$ 为连通分支数）。(2) 交替对 $\omega\mid\sigma$ 与 $\sigma\mid\omega$ 作条件抽样的**Swendsen–Wang 团簇算法**（先对每条同号边以概率 $p$ 独立激活成键，再将各连通团簇独立以概率 $1/2$ 统一赋值为 $\pm 1$；固定 $\pm$ 边界时，与边界相连的团簇锁定为边界自旋）对 $\mu_G$ 严格满足细致平衡并具遍历性。

**证明.** 对式 (11.29) 关于 $\omega$ 求和：同号边给出 $(1-p)+p=1$，异号边给出 $1-p=e^{-2\beta J}$，正比于 $\exp(\beta J\sum_e(\sigma_x\sigma_y-1))$，即 Ising 测度。对给定 $\omega$ 关于 $\sigma$ 求和，约束 $\omega_e=1\Rightarrow\sigma_x=\sigma_y$ 使每个连通分支上自旋常值，共有 $2^{k(\omega)}$ 个容许构型，得 $\phi_{p,2}(\omega)$。交替条件抽样即 $\mu_{\mathrm{ES}}$ 上的两步块 Gibbs 采样器，转移核满足

$$
\mu_G(\sigma)\sum_\omega \mu_{\mathrm{ES}}(\omega\mid\sigma)\mu_{\mathrm{ES}}(\sigma'\mid\omega)
  = \sum_\omega \frac{\mu_{\mathrm{ES}}(\sigma,\omega)\mu_{\mathrm{ES}}(\sigma',\omega)}{\phi_{p,2}(\omega)},
$$

关于 $(\sigma,\sigma')$ 对称，故满足细致平衡；又因 $1-p > 0$，全断键构型 $\omega\equiv 0$ 具正概率，任意两构型一步可达，遍历性成立。 $\blacksquare$

#### 例 11.18（低温下固定 $\pm$ 边界纯相选择与周期边界双峰相混合）

在二维 Ising 临界温度 $T_c = 2J/\ln(1+\sqrt{2}) \approx 2.2692 J$（取 $J=1$）以下的低温区（如 $T=1.8$），固定全 $+$ 与全 $-$ 边界的 Swendsen–Wang 模拟分别将系统锁定于极端 Gibbs 态 $\mu^+$ 与 $\mu^-$（$\langle m\rangle_+ \approx +0.96$、$\langle m\rangle_- \approx -0.96$）；而周期边界严格保持 ${\mathbb{Z}}_2$ 对称性，整体均值 $\langle m\rangle_{\mathrm{per}}\approx 0$，但样本磁化呈对称双峰直方图（近半数落于 $m > 0.7$、近半数落于 $m < -0.7$，中央 $|m|<0.3$ 概率近零），体现热力学极限下的混合态 $\frac{1}{2}\mu^+ + \frac{1}{2}\mu^-$。进一步，在 $T_c$ 附近，无量纲**Binder 四阶累积量** $U_L(T) \coloneqq 1 - \frac{\langle m^4\rangle_L}{3\langle m^2\rangle_L^2}$ 在低温有序相趋于 $2/3$、在高温高斯无序相趋于 $0$，而在临界点具有限尺寸标度不变性，故不同尺寸 $L$ 的曲线 $U_L(T)$ 在 $T=T_c$ 处近似相交（习题 11.6）。

### 2D Ising Swendsen–Wang 团簇模拟与 $4\times 4$ Lee–Yang 单位圆复零点

下面程序以 NumPy 与 SciPy 稀疏图连通分支实现二维 Ising Swendsen–Wang 团簇算法（兼支持周期边界与固定 $\pm$ 边界虚拟节点），定量对比 $T=1.8 < T_c$ 下的固定 $\pm$ 纯相选择与周期双峰直方图；随后以按行转移矩阵精确计算 $4\times 4$ 周期铁磁 Ising 配分多项式 $P_{4\times 4}(z)$，验证全部 $16$ 个复零点以机器精度落在单位圆 $|z|=1$ 上，且降温时最小辐角向正实轴 $z=1$ 逼近。

```python
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

def sw_2d_ising(L, beta, n_burn, n_meas, bc="periodic", seed=42):
    rng = np.random.default_rng(seed)
    p = 1.0 - np.exp(-2.0 * beta)
    if bc == "plus":
        spins = np.ones((L, L), dtype=np.int8)
    elif bc == "minus":
        spins = -np.ones((L, L), dtype=np.int8)
    else:
        spins = rng.choice(np.array([-1, 1], dtype=np.int8), size=(L, L))
    N = L * L
    idx = np.arange(N).reshape(L, L)
    mags = np.empty(n_meas)
    for step in range(n_burn + n_meas):
        if bc == "periodic":
            ha = (spins == np.roll(spins, -1, 1)) & (rng.random((L, L)) < p)
            va = (spins == np.roll(spins, -1, 0)) & (rng.random((L, L)) < p)
            u = np.concatenate([idx[ha], idx[va]])
            v = np.concatenate([np.roll(idx, -1, 1)[ha], np.roll(idx, -1, 0)[va]])
            adj = csr_matrix((np.ones(len(u), dtype=np.int8), (u, v)), shape=(N, N))
            nc, lab = connected_components(adj, directed=False)
            flips = rng.choice(np.array([-1, 1], dtype=np.int8), size=nc)
            spins = flips[lab].reshape(L, L)
        else:
            bs = 1 if bc == "plus" else -1
            ha = (spins[:, :-1] == spins[:, 1:]) & (rng.random((L, L - 1)) < p)
            va = (spins[:-1, :] == spins[1:, :]) & (rng.random((L - 1, L)) < p)
            # 虚拟边界节点 N 统一连接同号边格点
            bn = np.concatenate([
                idx[0, :][(spins[0, :] == bs) & (rng.random(L) < p)],
                idx[-1, :][(spins[-1, :] == bs) & (rng.random(L) < p)],
                idx[:, 0][(spins[:, 0] == bs) & (rng.random(L) < p)],
                idx[:, -1][(spins[:, -1] == bs) & (rng.random(L) < p)],
            ])
            u = np.concatenate([idx[:, :-1][ha], idx[:-1, :][va], bn])
            v = np.concatenate([idx[:, 1:][ha], idx[1:, :][va], np.full(len(bn), N)])
            adj = csr_matrix((np.ones(len(u), dtype=np.int8), (u, v)), shape=(N + 1, N + 1))
            nc, lab = connected_components(adj, directed=False)
            flips = rng.choice(np.array([-1, 1], dtype=np.int8), size=nc)
            flips[lab[N]] = bs
            spins = flips[lab[:N]].reshape(L, L)
        if step >= n_burn:
            mags[step - n_burn] = float(np.mean(spins))
    return mags

# 1. 低温 T = 1.8 下对比固定 +/- 边界纯相与周期边界双峰分布
beta_lo = 1.0 / 1.8
m_p = sw_2d_ising(16, beta_lo, 80, 400, bc="plus", seed=11)
m_m = sw_2d_ising(16, beta_lo, 80, 400, bc="minus", seed=12)
m_per = sw_2d_ising(16, beta_lo, 80, 600, bc="periodic", seed=13)
assert m_p.mean() > 0.90 and m_m.mean() < -0.90
assert np.abs(m_per).mean() > 0.90 and abs(m_per.mean()) < 0.12
assert np.mean(m_per > 0.7) > 0.35 and np.mean(m_per < -0.7) > 0.35
assert np.mean(np.abs(m_per) < 0.3) < 0.02

# 2. 按行转移矩阵精确计算 4x4 周期铁磁 Ising 配分多项式与 Lee-Yang 零点
def lee_yang_poly_4x4(beta):
    n_st = 16
    st = np.array([[(s >> k) & 1 for k in range(4)] for s in range(n_st)])
    a = np.exp(-2.0 * beta)
    hw = sum(st[:, k] != st[:, (k + 1) % 4] for k in range(4))
    nm = st.sum(axis=1)
    vw = np.sum(st[:, None, :] != st[None, :, :], axis=2)
    dp = np.zeros((n_st, n_st, 17), dtype=np.float64)
    for s0 in range(n_st):
        dp[s0, s0, nm[s0]] = a ** hw[s0]
    for _ in range(3):
        nxt = np.zeros_like(dp)
        for s1 in range(n_st):
            for s2 in range(n_st):
                w = a ** (vw[s1, s2] + hw[s2])
                dm = nm[s2]
                if dm == 0:
                    nxt[:, s2, :] += dp[:, s1, :] * w
                else:
                    nxt[:, s2, dm:] += dp[:, s1, :-dm] * w
        dp = nxt
    coeffs = np.zeros(17, dtype=np.float64)
    for s0 in range(n_st):
        for s_end in range(n_st):
            coeffs += dp[s0, s_end, :] * (a ** vw[s_end, s0])
    return coeffs

r_hi = np.roots(lee_yang_poly_4x4(0.25)[::-1])
r_lo = np.roots(lee_yang_poly_4x4(0.60)[::-1])
assert np.max(np.abs(np.abs(r_hi) - 1.0)) < 1e-11
assert np.max(np.abs(np.abs(r_lo) - 1.0)) < 1e-11
assert np.min(np.abs(np.angle(r_lo))) < np.min(np.abs(np.angle(r_hi)))
```

> [!WARNING] 经典统计力学相变理论中的三类典型误区
> 1. **将“一维 Ising 无相变”误推广至长程相互作用**：一维最近邻（及任意有限程或满足 $\sum_{r\ge 1} r|J(r)|<\infty$）Ising 模型无相变，源于有限维严格正转移矩阵的 Perron–Frobenius 唯一主特征值（或单个畴壁仅耗有限能量、必被 $T\ln L$ 位置熵摧毁）。然而对长程幂律铁磁势 $J(r) = J_0 r^{-\alpha}$：当 $1<\alpha<2$ 时 Dyson 证明系统在低温存在相变；在临界指数 $\alpha=2$（一维长程 $1/r^2$ Ising 模型）处，两畴壁间距 $R$ 产生对数吸引能 $\sim 4J_0\ln R$ 与位置熵精确抗衡，Fröhlich–Spencer 严格证明其存在相变，Aizenman–Chayes–Chayes–Newman 进而证明磁化强度在 $\beta_c$ 处出现不连续跳跃 $m(\beta_c^+)>0$（**Thouless 跳跃效应**）。
> 2. **以周期边界 $\langle\sigma_0\rangle_{\mathrm{per}}=0$ 或有限体光滑性否定相变**：有限体配分函数恒实解析，且保持 ${\mathbb{Z}}_2$ 对称的边界条件下有限体均值 $\langle\sigma_0\rangle_{\mathrm{per}}$ 恒为零。自发对称破缺必须在热力学极限下借边界条件敏感性（$\mu^+\neq\mu^-$）、非零远距关联 $\lim_{|x|\to\infty}\langle\sigma_0\sigma_x\rangle > 0$ 或双重极限 $\lim_{h\to 0^+}\lim_{\Lambda\uparrow{\mathbb{Z}}^d}\langle\sigma_0\rangle_{\Lambda,h} > 0$ 探测。
> 3. **将 Mermin–Wagner–Hohenberg 定理误解为“二维连续对称系统无任何相变”**：该定理仅排除连续旋转对称性的自发破缺（保证一切 Gibbs 态皆 $SO(N)$-不变、真长程序为零），并不排除缺乏局域序参量的拓扑相变——二维 XY 模型的 BKT 相变即在保持完全 $SO(2)$ 对称性的前提下，完成关联函数从指数衰减到幂律准长程序的转变。

> [!NOTE] 经典相变理论的数学架构与跨卷坐标
> 本章建立的经典平衡态统计力学严格体系，由条件相容性、热力学变分、高温解析性与对称性竞争四条主干交织而成：
>
> ![矢量示意图](./figures/tikz-2e4a5ab91a.svg)
>
> 在全套体系中，这一框架与前后多卷紧密衔接：(1) 第 11.1 节的经典 DLR 方程与 Choquet 单纯形分解，恰是第 10 章量子准局域 $C^*$-代数 $\beta$-KMS 平衡态的交换对偶，二者共用纯相即极端态的凸几何框架；(2) 定理 11.4 的比相对熵与 Lanford–Ruelle 变分原理直接对接卷七第 7 章的 Sanov 大偏差理论，将平衡态刻画为经验场大偏差速率函数的零点集；(3) 第 11.4 节的 Edwards–Sokal 耦合与 Swendsen–Wang 算法依托卷七第 12 章的 Fortuin–Kasteleyn 随机簇渗流模型与 FKG 单调性；(4) 本章二维连续对称性不可破缺（定理 11.11）将在第 12 章与反射正性及 Fröhlich–Simon–Spencer 红外界形成对照——后者严格确立三维及以上连续对称模型的低温长程有序，并结合 Kramers–Wannier 对偶、Kac–Ward 精确解与 Wilson 重正化群深入临界普适性。

## 本章习题

1. **11.1** **[基础]**  考虑带均匀外场 $h\in{\mathbb{R}}$ 的一维周期最近邻铁磁 Ising 链 $H_N(\sigma) = -J\sum_{i=1}^N \sigma_i\sigma_{i+1} - h\sum_{i=1}^N \sigma_i$（$\sigma_{N+1}\equiv\sigma_1$，$J>0$）。写出对应的 $2\times 2$ 转移矩阵 $T$ 并求出其特征值 $\lambda_+ > \lambda_-$，据此计算热力学极限气压 $\psi(\beta,h)$（相对计数测度）与平衡磁化强度 $m(\beta,h) = \beta^{-1}\partial_h\psi(\beta,h)$；再求零场（$h=0$）下的两点关联函数 $\langle\sigma_0\sigma_r\rangle$ 与关联长度 $\xi(\beta)$，并结合 Perron–Frobenius 定理说明为何任意 $\beta > 0$ 均无相变。
2. **11.2** **[基础]**  对 $d$ 维立方格 ${\mathbb{Z}}^d$ 上的最近邻铁磁 Ising 模型（耦合 $J>0$，外场 $h\in{\mathbb{R}}$），精确计算单点 Gibbs 核对应的 Dobrushin 相互影响矩阵元 $C_{ij}$（$i\sim j$）。分别在一般外场 $h\in{\mathbb{R}}$ 与零外场 $h=0$ 两种情形下，推导二维（$d=2$）保证唯一 Gibbs 测度的逆温度上界 $\beta J < \operatorname{artanh}(1/4)$ 与 $\beta J < \frac{1}{4}\ln 3$，并与 Onsager 精确临界点 $\beta_c J = \frac{1}{2}\ln(1+\sqrt{2})$ 作出数值比较。
3. **11.3** **[进阶]**  补全二维零场 Ising 模型低温 Peierls 论点中的组合计数与阈值估计：对采用东北–西南圆角规则分解的对偶格点 Peierls 等高线，严格证明包围原点的长度为 $L$（$L\ge 4$ 为偶数）的闭合等高线总数满足 $N(L) \le L\cdot 3^{L-1}$（并说明如何进一步收紧至 $N(L) \le \frac{L}{2}\cdot 3^{L-2}$）。直接用 $N(L)\le L\cdot 3^{L-1}$ 求和，给出保证 $\mu^+(\sigma_0) > 0$ 的显式逆温度充分条件。
4. **11.4** **[进阶]**  设 ${\mathbb{Z}}^d$ 上平移不变可和势 $H_\Lambda = H_\Lambda^0 - h\sum_{x\in\Lambda}\sigma_x$（$|\sigma_x|\le 1$），记热力学气压为 $\psi(\beta, h)$。利用 Hölder 不等式证明：$\psi(\beta, h)$ 关于逆温度 $\beta$ 与外场 $h$ 分别凸，且关于正则共轭变量对 $(\beta, \tilde h)\coloneqq(\beta,\beta h)$ 联合凸；由此推出对固定 $\beta > 0$（或固定 $h\in{\mathbb{R}}$），一元函数 $h\mapsto\psi(\beta, h)$（及 $\beta\mapsto\psi(\beta, h)$）的不可微点集至多可数。进一步结合 Lanford–Ruelle 变分原理证明：对任意 $h_0\in{\mathbb{R}}$，左右导数满足 $\partial_h^+\psi(\beta, h_0) = \beta\sup_{\mu\in\mathcal{G}_\theta(\gamma_{h_0})}\mu(\sigma_0)$ 与 $\partial_h^-\psi(\beta, h_0) = \beta\inf_{\mu\in\mathcal{G}_\theta(\gamma_{h_0})}\mu(\sigma_0)$，故 $\psi(\beta,\cdot)$ 在 $h_0$ 可微当且仅当所有平移不变 Gibbs 测度具有相同的平均磁化强度。
5. **11.5** **[挑战]**  考虑 ${\mathbb{Z}}^2$ 上最近邻经典 XY 模型，自旋 $S_x = (\cos\theta_x,\sin\theta_x)\in\mathbb{S}^1$，相互作用 $H_\Lambda^\eta(\theta) = -J\sum_{\{x,y\}\cap\Lambda\neq\emptyset,\,x\sim y}\cos(\theta_x-\theta_y)$（$J>0$）。对任意有限域 $\Delta\subset\{x:\|x\|_2\le r_0\}$、任意旋转角 $\alpha\in{\mathbb{R}}$ 与大半径 $L > r_0$，使用对数慢转自旋波角函数 $\varphi_L(x) = \alpha\bigl(1 - \frac{\ln(\|x\|_2\vee r_0) - \ln r_0}{\ln(L/r_0)}\bigr)_+$ 构造扭转变换 $(T_{\pm\varphi_L}\theta)_x \coloneqq \theta_x \pm \varphi_L(x)$，直接利用相对熵的对称化估计与余弦和差化积恒等式，严格证明熵–能量竞争不等式

$$
H\bigl(\mu|_{\mathcal{F}_\Delta} \mid (\mu\circ\mathcal{R}_\alpha^{-1})|_{\mathcal{F}_\Delta}\bigr)
    \le \frac{C\beta J\alpha^2}{\ln(L/r_0)},
$$

  其中 $C > 0$ 为仅依赖格点几何的绝对常数，并由此推出任意 $\beta > 0$ 下一切 Gibbs 测度皆 $SO(2)$-不变且 $\mu(S_0) = 0$。
6. **11.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，利用 Swendsen–Wang 团簇蒙特卡洛（并采用团簇尺寸 Rao–Blackwell 改进估计量 $\mathbb{E}[m^2\mid\{c_r\}] = \sum_r c_r^2$、$\mathbb{E}[m^4\mid\{c_r\}] = 3(\sum_r c_r^2)^2 - 2\sum_r c_r^4$）模拟二维周期铁磁 Ising 模型在尺寸 $L=16, 32, 64$ 下的热平衡态，在临界温度 $T_c = 2/\ln(1+\sqrt{2}) \approx 2.269185$ 邻域内计算 Binder 四阶累积量 $U_L(T) = 1 - \frac{\langle m^4\rangle_L}{3\langle m^2\rangle_L^2}$。求取三条曲线两两线性插值交点并取平均作为数值估计 $\widehat{T}_c$，以断言验证 $|\widehat{T}_c - T_c|/T_c < 0.01$，且低温端满足 $U_{64} > U_{32} > U_{16} > 0.60$、高温端满足 $U_{64} < U_{32} < U_{16}$。
