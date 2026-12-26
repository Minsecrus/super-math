# 第 18 章 生存分析、鞅残差估计与非参数贝叶斯（Dirichlet 过程）

> [!TIP] 删失计数过程的连续时间鞅推断与无限维概率测度先验
> 现代统计推断在离开“完整独立样本 + 有限维欧氏参数”的舒适区后，沿着两条代表性的无限维路径向前延展。第一条路径面对随访截断与中途失访带来的**右删失观测**：个体失效时间未能完整观测，传统的经验分布与似然展开不再直接适用；然而一旦把样本事件流改写为连续时间计数过程，借助第 2 章的 Doob–Meyer 分解，事件跳跃减去累积风险补偿子恰好构成零均值鞅，于是 Nelson–Aalen 累加风险估计、Kaplan–Meier 乘积限估计、Greenwood 方差、Log-rank 检验与 Cox 半参数偏似然均化为统一的鞅积分与 Rebolledo 中心极限定理推论。第二条路径将先验分布直接安置于无限维概率测度空间或函数空间之上：Dirichlet 过程通过有限维 Dirichlet 边际相容性、断棍构造与中餐馆聚簇机制，使后验更新保持封闭共轭，却又因几乎必然离散性而无法直接作为连续密度的先验；进一步，无限维先验在 Doob 意义下虽具先验几乎必然一致性，仍可能在特定真分布处彻底失效，必须借助 Schwartz 的 KL 支撑与指数检验机制、Ghosal–Ghosh–van der Vaart（GGV）度量熵收缩率定理以及高斯过程 RKHS 集中函数（衔接卷十第 6 章）建立严格的频率派大样本担保。本章将这两套工具并置展开：
>
> 1. **计数过程鞅与右删失生存分析**：建立独立右删失下的补偿子与鞅残差分解，经 Duhamel 恒等式、Rebolledo 鞅 CLT 与 Andersen–Gill 理论完整推导 KM、Greenwood、Log-rank 与 Cox 偏似然推断；
> 2. **Dirichlet 过程与完全随机测度**：建立 Ferguson 公理、Gamma 完全随机测度归一化、后验共轭性、Sethuraman 断棍构造、Pólya 坛/中餐馆过程、DP 混合模型与 Pitman–Yor 幂律推广；
> 3. **非参数贝叶斯后验一致性与收缩率**：证明 Doob 定理与 Schwartz 定理，剖析 Freedman 不一致反例，建立 Le Cam Hellinger 检验引理、GGV 收缩率定理、高斯过程 RKHS 集中函数及无限维 Bernstein–von Mises 失效边界。

## 18.1 计数过程鞅与右删失生存分析

设 $n$ 个相互独立的个体具有正实值潜在失效时间 $T_i > 0$（具有公共生存函数 $S(t)\coloneqq {\mathbb{P}}(T_i > t)$ 与分布函数 $F(t) = 1 - S(t)$）以及右删失时间 $C_i > 0$。实际随访仅观测到截断时间与事件示性对

$$
\widetilde{T}_i \coloneqq T_i \wedge C_i, \qquad \Delta_i \coloneqq \mathbf{1}_{\{T_i \le C_i\}}, \qquad i=1,\dots,n.
$$

将每个个体的失效记录编码为连续时间跳跃过程，便把删失数据结构无缝纳入第 2 章的滤子鞅框架。

> [!NOTE] 定义 18.1（风险函数、计数过程与独立右删失）
> 设 $T > 0$ 为失效时间，分布函数为 $F$，生存函数 $S(t) = {\mathbb{P}}(T > t)$ 右连续且满足 $S(0)=1$。
>
> 1. 定义**累加风险函数**（cumulative hazard function）为右连续递增函数
>
> $$
> H(t) \coloneqq \int_{(0,t]} \frac{\mathrm{d} F(s)}{S(s-)}, \qquad t \ge 0.
> $$
>
>   当 $F$ 具密度 $f$ 时，称 $h(t) \coloneqq f(t)/S(t) = -\frac{\mathrm{d}}{\mathrm{d} t}\ln S(t)$ 为**风险函数**（hazard function），此时 $H(t)=\int_0^t h(s)\,\mathrm{d} s$ 且 $S(t) = e^{-H(t)}$；对一般含离散跳跃的 $H$，生存函数由乘积积分 $S(t) = \prod_{(0,t]}(1 - \mathrm{d} H(s))$ 确定。
> 2. 对个体 $i\in\{1,\dots,n\}$，定义**计数过程**（counting process）与**风险集示性过程**（at-risk process）：
>
> $$
> N_i(t) \coloneqq \mathbf{1}_{\{\widetilde{T}_i \le t,\,\Delta_i = 1\}}, \qquad
>     Y_i(t) \coloneqq \mathbf{1}_{\{\widetilde{T}_i \ge t\}},
> $$
>
>   并记总体计数与风险集规模为 $N(t)\coloneqq \sum_{i=1}^n N_i(t)$、$Y(t)\coloneqq \sum_{i=1}^n Y_i(t)$。令自然滤子 $\mathcal{F}_t \coloneqq \sigma\{N_i(s),\, \mathbf{1}_{\{\widetilde{T}_i \le s,\,\Delta_i=0\}} : 0\le s\le t,\, 1\le i\le n\}$ 完备化并右连续化。
> 3. 本节以 $T_i\perp C_i$ 为**独立右删失**（independent right censoring）的基本情形。若 $T_i$ 有连续风险率 $h$，则在满足 ${\mathbb{P}}(\widetilde T_i\ge t)>0$ 的时刻有
>
> $$
> \lim_{\delta\downarrow 0}\frac{1}{\delta}{\mathbb{P}}\bigl(t\le T_i < t+\delta \mid \widetilde{T}_i \ge t,\,\mathcal{F}_{t-}\bigr) = h(t)
> $$
>
>   更一般地，若给定可观测历史后，在险者的失效风险仍等于模型所指定的条件风险，则称删失机制为**非信息性**的。

注意 $Y_i(t) = \mathbf{1}_{\{\widetilde{T}_i \ge t\}}$ 路径左连续且 $(\mathcal{F}_t)$-适应，因而为**可预测过程**（predictable process）：在时刻 $t$ 的瞬时风险仅依赖 $t-$ 之前仍在随访中的个体。下面的定理将计数过程的鞅残差结构严格化。

> [!IMPORTANT] 定理 18.2（计数过程的 Doob–Meyer 补偿子与可预测二次变差）
> 在独立右删失下，设公共累加风险 $H$ 连续且对一切 $t\in[0,\tau]$ 有 $H(t)<\infty$。定义单个与总体**补偿子**（compensator）与**鞅残差**（martingale residual）：
>
> $$
> A_i(t) \coloneqq \int_0^t Y_i(s)\,\mathrm{d} H(s), \qquad
>   M_i(t) \coloneqq N_i(t) - A_i(t), \tag{18.1}
> $$
>
> 并令 $A(t) \coloneqq \sum_{i=1}^n A_i(t) = \int_0^t Y(s)\,\mathrm{d} H(s)$、$M(t) \coloneqq N(t) - A(t)$。则：
>
> 1. 每个 $M_i$ 均为 $(\mathcal{F}_t)$-零均值平方可积鞅；
> 2. $M_1,\dots,M_n$ 两两正交，其可预测二次协变差满足
>
> $$
> \langle M_i, M_j \rangle(t) = \delta_{ij} A_i(t), \qquad
>     \langle M \rangle(t) = A(t) = \int_0^t Y(s)\,\mathrm{d} H(s). \tag{18.2}
> $$
>
>   若 $H$ 含离散跳跃 $\Delta H(s)$，则 $\langle M_i\rangle(t) = \int_{(0,t]} Y_i(s)(1 - \Delta H(s))\,\mathrm{d} H(s)$。

**证明.** 由样本独立性，仅需对单个个体 $(T, C)$（记 $N=N_1, Y=Y_1, A=A_1, M=M_1$）在滤子 $\mathcal{F}_t = \sigma\{N(s),\, \mathbf{1}_{\{\widetilde{T}\le s,\Delta=0\}} : s\le t\}$ 上证明，并设 $T \perp C$ 且 $H$ 连续（一般可预测删失类似）。对任意 $0 \le s < t$，按事件 $\{\widetilde{T}\le s\}$ 与 $\{\widetilde{T} > s\}$ 分解条件期望。在 $\{\widetilde{T}\le s\} \in \mathcal{F}_s$ 上，$N(t)-N(s)=0$ 且 $A(t)-A(s)=0$，故 $\mathbb{E}[M(t)-M(s)\mid\mathcal{F}_s]\mathbf{1}_{\{\widetilde{T}\le s\}} = 0$。

在 $\{\widetilde{T} > s\} = \{T > s,\, C > s\}$ 上，信息 $\mathcal{F}_s$ 仅告知个体尚未失效也未被删失，故只需验证无条件等式 $\mathbb{E}[(N(t)-N(s))\mathbf{1}_{\{\widetilde{T}>s\}}] = \mathbb{E}[(A(t)-A(s))\mathbf{1}_{\{\widetilde{T}>s\}}]$。记删失生存函数 $G(u)\coloneqq {\mathbb{P}}(C \ge u)$，利用 $T\perp C$ 与 $H(u) = \int_0^u \frac{\mathrm{d} F(v)}{S(v)}$ 计算左端：

$$
\begin{aligned}
\mathbb{E}\bigl[(N(t)-N(s))\mathbf{1}_{\{\widetilde{T}>s\}}\bigr]
  &= {\mathbb{P}}(s < T \le t,\, C \ge T) \\
  &= \int_{(s,t]} G(u)\,\mathrm{d} F(u)
   = \int_{(s,t]} G(u) S(u)\,\mathrm{d} H(u).
\end{aligned}
$$

另一方面，利用 Fubini 定理与 ${\mathbb{P}}(\widetilde{T}\ge u) = {\mathbb{P}}(T\ge u){\mathbb{P}}(C\ge u) = S(u)G(u)$（由 $H$ 连续知 $S(u-)=S(u)$）计算右端：

$$
\begin{aligned}
\mathbb{E}\bigl[(A(t)-A(s))\mathbf{1}_{\{\widetilde{T}>s\}}\bigr]
  &= \mathbb{E}\!\left[\int_{(s,t]} \mathbf{1}_{\{\widetilde{T}\ge u\}}\,\mathrm{d} H(u)\right] \\
  &= \int_{(s,t]} {\mathbb{P}}(\widetilde{T}\ge u)\,\mathrm{d} H(u)
   = \int_{(s,t]} S(u)G(u)\,\mathrm{d} H(u).
\end{aligned}
$$

两式精确相等，故 $M$ 为鞅。进一步，$A(t) = H(\widetilde{T}\wedge t) \le H(t) < \infty$ 且 $N(t)\in\{0,1\}$，故 $M(t)$ 平方可积。

为求 $\langle M\rangle$，对右连续有界变差过程 $M$ 应用 Stieltjes 分部积分：

$$
M(t)^2 = 2\int_{(0,t]} M(s-)\,\mathrm{d} M(s) + \sum_{s\le t}(\Delta M(s))^2.
$$

因 $A$ 连续，跳跃仅来自 $N$，故 $\Delta M(s) = \Delta N(s)\in\{0,1\}$，从而 $\sum_{s\le t}(\Delta M(s))^2 = N(t) = M(t) + A(t)$。移项得 $M(t)^2 - A(t) = 2\int_{(0,t]} M(s-)\,\mathrm{d} M(s) + M(t)$。右侧两项均为零均值鞅（$M(s-)$ 有界可预测），而 $A$ 为连续递增可预测过程，由第 2 章 Doob–Meyer 分解的唯一性即得 $\langle M\rangle(t) = A(t)$。对 $i\neq j$，由独立性得 $M_i M_j$ 为鞅（且 $N_i, N_j$ 几乎必然不同时跳跃），故 $\langle M_i, M_j\rangle \equiv 0$。 $\blacksquare$

有了分解 $\mathrm{d} N(s) = Y(s)\,\mathrm{d} H(s) + \mathrm{d} M(s)$，估计累加风险 $H(t)$ 只需在 $Y(s)>0$ 时除以可预测过程 $Y(s)$；再将其代入乘积积分 $S(t)=\prod_{(0,t]}(1-\mathrm{d} H(s))$，便导出整个生存分析的两大基石估计量。

> [!IMPORTANT] 定理 18.3（Nelson–Aalen、Kaplan–Meier 估计与 Duhamel 鞅积分表示）
> 记示性过程 $J(s)\coloneqq \mathbf{1}_{\{Y(s)>0\}}$，停时 $\tau_n \coloneqq \max_{1\le i\le n}\widetilde{T}_i$（故 $J(s)=1 \iff s\le \tau_n$），约定 $0/0\coloneqq 0$。设样本中的互异失效时刻为 $t_1 < t_2 < \cdots < t_m$，在 $t_j$ 处风险集规模为 $n_j \coloneqq Y(t_j)$、失效数为 $d_j \coloneqq \Delta N(t_j)$。
>
> 1. **Nelson–Aalen 累加风险估计**定义为
>
> $$
> \widehat{H}_{\mathrm{NA}}(t) \coloneqq \int_{(0,t]} \frac{J(s)}{Y(s)}\,\mathrm{d} N(s) = \sum_{t_j \le t} \frac{d_j}{n_j}. \tag{18.3}
> $$
>
>   令 $H^*(t)\coloneqq \int_0^t J(s)\,\mathrm{d} H(s) = H(t\wedge\tau_n)$，则残差 $\widehat{H}_{\mathrm{NA}}(t) - H^*(t) = \int_{(0,t]} \frac{J(s)}{Y(s)}\,\mathrm{d} M(s)$ 为零均值平方可积鞅，在连续 $H$ 下其可预测二次变差为 $\int_0^t \frac{J(s)}{Y(s)}\,\mathrm{d} H(s)$。
> 2. **Kaplan–Meier（KM）乘积限估计**定义为乘积积分
>
> $$
> \widehat{S}_{\mathrm{KM}}(t) \coloneqq \prod_{s\le t}\bigl(1 - \Delta\widehat{H}_{\mathrm{NA}}(s)\bigr) = \prod_{t_j \le t}\left(1 - \frac{d_j}{n_j}\right). \tag{18.4}
> $$
> 3. **Duhamel 鞅积分恒等式**：对一切满足 $S(t) > 0$ 的 $t \ge 0$，成立精确路径恒等式
>
> $$
> \frac{\widehat{S}_{\mathrm{KM}}(t\wedge\tau_n)}{S(t\wedge\tau_n)} - 1
>     = -\int_{(0,t]} \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\frac{J(s)}{Y(s)}\,\mathrm{d} M(s). \tag{18.5}
> $$
>
>   从而对固定 $\tau$（满足 $S(\tau)>0$），左侧过程是 $[0,\tau]$ 上的零均值平方可积鞅。

**证明.** (1) 将 $\mathrm{d} N(s) = Y(s)\,\mathrm{d} H(s) + \mathrm{d} M(s)$ 代入 (18.3) 立即得 $\widehat{H}_{\mathrm{NA}}(t) - H^*(t) = \int_{(0,t]}\frac{J(s)}{Y(s)}\,\mathrm{d} M(s)$。由于 $J(s)/Y(s)$ 有界（被 $1$ 控制）且左连续适应（可预测），该随机积分保持零均值鞅性，且在连续 $H$ 下可预测二次变差为 $\int_0^t \frac{J(s)^2}{Y(s)^2}\,\mathrm{d}\langle M\rangle(s) = \int_0^t \frac{J(s)}{Y(s)}\,\mathrm{d} H(s)$。

(3) 考察右连续有界变差过程 $U(s) \coloneqq \widehat{S}_{\mathrm{KM}}(s)$ 与确定性函数 $V(s) \coloneqq 1/S(s)$（在 $[0, t\wedge\tau_n]$ 上有限）。由 (18.4)，阶梯函数 $\widehat{S}_{\mathrm{KM}}$ 的微分满足 $\mathrm{d}\widehat{S}_{\mathrm{KM}}(s) = -\widehat{S}_{\mathrm{KM}}(s-)\frac{\mathrm{d} N(s)}{Y(s)}$（对 $s\le\tau_n$）。对 $1/S(s)$，在连续部分有 $\mathrm{d}(1/S)^c(s) = \frac{\mathrm{d} H^c(s)}{S(s)}$，在跳跃点有 $\frac{1}{S(s)} - \frac{1}{S(s-)} = \frac{S(s-)-S(s)}{S(s)S(s-)} = \frac{\Delta H(s)}{S(s)}$，故恒有 $\mathrm{d}\bigl(\frac{1}{S(s)}\bigr) = \frac{\mathrm{d} H(s)}{S(s)}$。对右连续有界变差函数应用 Stieltjes 分部积分公式 $U(r)V(r) - U(0)V(0) = \int_{(0,r]} U(s-)\,\mathrm{d} V(s) + \int_{(0,r]} V(s)\,\mathrm{d} U(s)$（取 $r = t\wedge\tau_n$，且 $U(0)V(0)=1$）：

$$
\begin{aligned}
\frac{\widehat{S}_{\mathrm{KM}}(t\wedge\tau_n)}{S(t\wedge\tau_n)} - 1
  &= \int_{(0,t\wedge\tau_n]} \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\,\mathrm{d} H(s)
   - \int_{(0,t\wedge\tau_n]} \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\frac{\mathrm{d} N(s)}{Y(s)} \\
  &= -\int_{(0,t]} \frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\frac{J(s)}{Y(s)}\bigl(\mathrm{d} N(s) - Y(s)\,\mathrm{d} H(s)\bigr),
\end{aligned}
$$

即证 (18.5)。被积函数是左连续适应过程与确定性 Borel 函数 $1/S(s)$ 的乘积，因而可预测，且在 $[0,\tau]$ 上被 $1/S(\tau)$ 一致有界，故积分必为零均值平方可积鞅。 $\blacksquare$

由 (18.5) 可直接获得 KM 估计的大样本分布：其关键引擎是针对连续时间局部平方可积鞅的泛函中心极限定理。

> [!IMPORTANT] 定理 18.4（Rebolledo 鞅 CLT、Greenwood 方差与 Log-rank 检验）
> 设样本独立同分布（两样本情形在各组内分别假设），时间截断 $\tau > 0$ 满足风险集在尾端非退化：$\pi(s)\coloneqq {\mathbb{P}}(\widetilde{T}_1 \ge s) > 0$（$\forall s\in[0,\tau]$），且公共累加风险 $H$ 连续。
>
> 1. **Rebolledo 鞅中心极限定理**：设 $M^{(n)} = (M^{(n)}_1,\dots,M^{(n)}_p)^T$ 为 $[0,\tau]$ 上从零出发的局部平方可积鞅列，令 $L^{(n)}_\varepsilon(t)$ 为大跳平方和 $\sum_{s\le t}|\Delta M^{(n)}(s)|^2\mathbf 1_{\{|\Delta M^{(n)}(s)|>\varepsilon\}}$ 的可预测补偿子。若存在确定性连续对称半正定矩阵值函数 $\Sigma(t)$（$\Sigma(0)=0$，增量半正定）使对一切 $t\in[0,\tau]$ 与 $\varepsilon > 0$ 均有
>
> $$
> \langle M^{(n)}\rangle(t) \xrightarrow{\;{\mathbb{P}}\;} \Sigma(t), \qquad
>     L^{(n)}_\varepsilon(t) \xrightarrow{\;{\mathbb{P}}\;} 0,
> $$
>
>   则在 Skorokhod 空间 $D([0,\tau];{\mathbb{R}}^p)$ 中 $M^{(n)} \xrightarrow{d} G$，其中 $G$ 为独立增量零均值连续高斯鞅，协方差函数为 $\operatorname{Cov}(G(s), G(t)) = \Sigma(s\wedge t)$。
> 2. **KM 过程弱收敛与 Greenwood 方差**：$\sqrt{n}\bigl(\widehat{S}_{\mathrm{KM}}(\cdot) - S(\cdot)\bigr)$ 在 $D[0,\tau]$ 上弱收敛至零均值高斯过程 $-S(\cdot) W\bigl(\sigma^2(\cdot)\bigr)$，其中 $W$ 为标准布朗运动，$\sigma^2(t) \coloneqq \int_0^t \frac{\mathrm{d} H(s)}{\pi(s)}$。相应的有限样本**Greenwood 方差估计**（Greenwood variance estimator）在 $n_j>d_j$ 时为
>
> $$
> \widehat{\operatorname{Var}}\bigl(\widehat{S}_{\mathrm{KM}}(t)\bigr)
>     = \widehat{S}_{\mathrm{KM}}(t)^2 \sum_{t_j \le t} \frac{d_j}{n_j(n_j - d_j)}. \tag{18.6}
> $$
>
>   若末次失效恰好耗尽风险集，则约定自该时刻起将方差估计按连续延拓取为 $0$。
> 3. **两样本 Log-rank 检验**：设两组样本 $g\in\{0,1\}$ 独立，风险集与计数过程分别为 $(Y_g, N_g)$，记总风险集 $Y = Y_0 + Y_1$、总计数 $N = N_0 + N_1$。定义加权鞅统计量
>
> $$
> U(\tau) \coloneqq \int_{(0,\tau]} \frac{Y_0(s)Y_1(s)}{Y(s)}\left(\frac{\mathrm{d} N_1(s)}{Y_1(s)} - \frac{\mathrm{d} N_0(s)}{Y_0(s)}\right)
>     = \int_{(0,\tau]} \left(\mathrm{d} N_1(s) - \frac{Y_1(s)}{Y(s)}\,\mathrm{d} N(s)\right), \tag{18.7}
> $$
>
>   及其条件超几何方差估计 $V(\tau) \coloneqq \int_{(0,\tau]} \mathbf{1}_{\{Y(s)>1\}}\frac{Y_0(s)Y_1(s)}{Y(s)^2}\bigl(1 - \frac{\Delta N(s)-1}{Y(s)-1}\bigr)\mathrm{d} N(s)$。在零假设 $H_0: H_1(t) = H_0(t)$（$\forall t\in[0,\tau]$）下，若两组在 $\tau$ 时仍有正的在险概率且 $H_0(\tau)>0$，则当两组比例 $n_g/n \to \rho_g\in(0,1)$ 时，
>
> $$
> \frac{U(\tau)^2}{V(\tau)} \xrightarrow{\;d\;} \chi_1^2.
> $$

**证明要点.** (1) 为 Rebolledo 对连续时间局部鞅建立的泛函极限定理：可预测二次变差收敛至连续函数 $\Sigma(t)$ 与 Lindeberg 跳跃消失条件保证极限过程连续且二次变差恰为 $\Sigma(t)$，再由第 2 章 Lévy 鞅特征定理（的向量高斯鞅推广）唯一锁定其分布为高斯鞅 $G$。

(2) 考察归一化鞅 $Z_n(t) \coloneqq \sqrt{n}\bigl(\frac{\widehat{S}_{\mathrm{KM}}(t\wedge\tau_n)}{S(t\wedge\tau_n)} - 1\bigr)$。由 Glivenko–Cantelli 定理，$\sup_{s\in[0,\tau]}|n^{-1}Y(s) - \pi(s)| \to 0$ a.s.，从而 ${\mathbb{P}}(\tau_n < \tau) \to 0$ 。在 $Y(s)<n\pi(\tau)/2$ 时停止 Duhamel 积分，该停止前右端鞅的可预测二次变差为 $O(1/n)$（此处指未乘 $\sqrt n$ 的积分）。由 Doob 极大不等式与提前停止概率趋零，得 $\widehat{S}_{\mathrm{KM}}(s-) \to S(s)$ 一致依概率成立。由 (18.5)，

$$
\langle Z_n\rangle(t)
  = \int_0^t \left(\frac{\widehat{S}_{\mathrm{KM}}(s-)}{S(s)}\right)^2 \frac{n J(s)}{Y(s)}\,\mathrm{d} H(s)
  \xrightarrow{\;{\mathbb{P}}\;} \int_0^t \frac{\mathrm{d} H(s)}{\pi(s)} = \sigma^2(t).
$$

又每次跳跃幅值满足 $|\Delta Z_n(s)| \le \frac{\sqrt{n}}{S(\tau) Y(s)} \le \frac{2}{S(\tau)\pi(\tau)\sqrt{n}} \to 0$（高概率一致成立），故对任意 $\varepsilon > 0$ 可在上述停止前排除大跳，因而满足跳跃条件。由 Rebolledo 定理，$Z_n \xrightarrow{d} -W(\sigma^2(\cdot))$；两端同乘确定性连续函数 $S(t)$ 即得 KM 过程的弱收敛。将 $\sigma^2(t)/n$ 的增量 $\mathrm{d} H(s)/(n\pi(s))$ 先近似为 $\mathrm{d} H(s)/Y(s)$，再 以离散二项方差修正式 $\frac{d_j}{n_j(n_j-d_j)}$（与 $\frac{d_j}{n_j^2}$ 一阶等价且精确兼容无删失二项方差，见习题 18.1）代换，即得 Greenwood 公式 (18.6)。

(3) 在 $H_0: H_1 = H_0 \eqqcolon H$ 下，将 $\mathrm{d} N_g = Y_g\,\mathrm{d} H + \mathrm{d} M_g$ 代入 (18.7)，漂移项 $\frac{Y_0 Y_1}{Y}(\mathrm{d} H - \mathrm{d} H)$ 精确抵消，化为

$$
U(t) = \int_{(0,t]} \frac{Y_0(s)}{Y(s)}\,\mathrm{d} M_1(s) - \int_{(0,t]} \frac{Y_1(s)}{Y(s)}\,\mathrm{d} M_0(s).
$$

因 $M_0 \perp M_1$ 且系数可预测有界，$n^{-1/2} U(t)$ 为零均值鞅，其可预测二次变差为

$$
\left\langle n^{-1/2} U\right\rangle(t)
  = \frac{1}{n}\int_0^t \frac{Y_0(s)^2 Y_1(s) + Y_1(s)^2 Y_0(s)}{Y(s)^2}\,\mathrm{d} H(s)
  = \frac{1}{n}\int_0^t \frac{Y_0(s)Y_1(s)}{Y(s)}\,\mathrm{d} H(s),
$$

其依概率收敛至 $\sigma_{\mathrm{LR}}^2(t)\coloneqq \int_0^t \frac{\rho_0\pi_0(s)\rho_1\pi_1(s)}{\rho_0\pi_0(s)+\rho_1\pi_1(s)}\,\mathrm{d} H(s)$，且跳跃幅值 $O(n^{-1/2})\to 0$。由 Rebolledo 定理 $n^{-1/2} U(\tau) \xrightarrow{d} \mathcal{N}(0, \sigma_{\mathrm{LR}}^2(\tau))$。同理 $n^{-1} V(\tau) \xrightarrow{{\mathbb{P}}} \sigma_{\mathrm{LR}}^2(\tau)$，由 Slutsky 定理即证 $U(\tau)^2 / V(\tau) \xrightarrow{d} \chi_1^2$。 $\blacksquare$

实际构造生存率逐点置信区间时，直接取 $\widehat{S}_{\mathrm{KM}}(t) \pm z_{1-\alpha/2}\widehat{\mathrm{SE}}$ 可能越出 $[0,1]$；利用 Delta 方法对互补对数-对数变换 $g(s) = \ln(-\ln s)$ 构造区间并反变换回 $[0,1]$，可同时保证区间严格落在 $(0,1)$ 内且小样本覆盖更优。

当个体携带一致有界的多维可预测协变量 $X_i(t)\in{\mathbb{R}}^p$ 时，半参数 **Cox 比例风险模型**（proportional hazards model）假设条件风险率按乘积分离：

$$
h_i(t \mid X_i) = h_0(t)\exp\!\bigl(\beta^T X_i(t)\bigr), \tag{18.8}
$$

其中非参数基准风险 $h_0(t)\ge 0$ 完全未知，有限维回归系数 $\beta\in{\mathbb{R}}^p$ 刻画对数风险比。以下假设给定协变量历史后删失非信息性，随访截至 $\tau$，仅使用该时刻及以前的事件。为消去无限维干扰函数 $h_0(t)$，在每次失效时刻计算当前风险集中恰由该个体失效的条件概率并连乘，即得 **Cox 偏似然**（partial likelihood）：

$$
L_p(\beta) \coloneqq \prod_{i=1}^n \left(\frac{\exp(\beta^T X_i(\widetilde{T}_i))}{\sum_{j=1}^n Y_j(\widetilde{T}_i)\exp(\beta^T X_j(\widetilde{T}_i))}\right)^{\Delta_i\mathbf{1}_{\{\widetilde T_i\le \tau\}}}.
$$

虽然 $L_p(\beta)$ 并非严格意义上的全似然，计数过程鞅论揭示了其得分函数在真值 $\beta_0$ 处依然保持精确鞅性，从而直接导出一致性与渐近正态性。

> [!IMPORTANT] 定理 18.5（Cox 偏似然得分鞅与 Andersen–Gill 渐近定理）
> 对 $r\in\{0,1,2\}$ 定义经验加权矩过程 $S^{(r)}(\beta, t) \coloneqq \frac{1}{n}\sum_{i=1}^n Y_i(t) X_i(t)^{\otimes r} e^{\beta^T X_i(t)}$（其中 $x^{\otimes 0}=1,\, x^{\otimes 1}=x,\, x^{\otimes 2}=x x^T$），并定义风险集加权均值与协方差：
>
> $$
> \bar{X}(\beta, t) \coloneqq \frac{S^{(1)}(\beta, t)}{S^{(0)}(\beta, t)}, \qquad
>   V(\beta, t) \coloneqq \frac{S^{(2)}(\beta, t)}{S^{(0)}(\beta, t)} - \bar{X}(\beta, t)^{\otimes 2}.
> $$
>
> 记对数偏似然为 $\ell_p(\beta) \coloneqq \ln L_p(\beta)$，其梯度与负 Hessian（观测信息阵）为
>
> $$
> \begin{aligned}
> U(\beta, \tau) &\coloneqq \nabla \ell_p(\beta) = \sum_{i=1}^n \int_0^\tau \bigl(X_i(s) - \bar{X}(\beta, s)\bigr)\,\mathrm{d} N_i(s), \\
>   \mathcal{I}_n(\beta, \tau) &\coloneqq -\nabla^2 \ell_p(\beta) = \int_0^\tau V(\beta, s)\,\mathrm{d} N(s).
> \end{aligned}
> $$
>
>
> 1. **得分鞅恒等式**：在真值 $\beta_0$ 处，过程 $U(\beta_0, t) = \sum_{i=1}^n \int_0^t \bigl(X_i(s) - \bar{X}(\beta_0, s)\bigr)\,\mathrm{d} M_i(s)$ 为 $[0,\tau]$ 上的零均值向量鞅，其可预测二次协变差矩阵为
>
> $$
> \langle U(\beta_0)\rangle(t) = n\int_0^t V(\beta_0, s) S^{(0)}(\beta_0, s) h_0(s)\,\mathrm{d} s. \tag{18.9}
> $$
> 2. **Andersen–Gill 一致性与渐近正态性**：若在 $\beta_0$ 的某邻域 $\mathcal{B}$ 上 $S^{(r)}(\beta, t)$（$r=0,1,2$）关于 $(\beta, t)\in\mathcal{B}\times[0,\tau]$ 一致依概率收敛至连续确定性函数 $s^{(r)}(\beta, t)$，满足 $s^{(0)}$ 在 $\mathcal{B}\times[0,\tau]$ 上严格正有下界、$\int_0^\tau h_0(s)\,\mathrm{d} s < \infty$，且极限信息矩阵
>
> $$
> \Sigma(\beta_0) \coloneqq \int_0^\tau \left(\frac{s^{(2)}(\beta_0, s)}{s^{(0)}(\beta_0, s)} - \left(\frac{s^{(1)}(\beta_0, s)}{s^{(0)}(\beta_0, s)}\right)^{\otimes 2}\right) s^{(0)}(\beta_0, s) h_0(s)\,\mathrm{d} s
> $$
>
>   正定，则极大偏似然估计 $\widehat\beta_n = \operatorname*{arg\,max}_{\beta} \ell_p(\beta)$ 满足 $\widehat\beta_n \xrightarrow{{\mathbb{P}}} \beta_0$，并且
>
> $$
> \sqrt{n}\bigl(\widehat\beta_n - \beta_0\bigr) \xrightarrow{\;d\;} \mathcal{N}\bigl(0,\, \Sigma(\beta_0)^{-1}\bigr), \qquad
>     \frac{1}{n}\mathcal{I}_n(\widehat\beta_n, \tau) \xrightarrow{\;{\mathbb{P}}\;} \Sigma(\beta_0). \tag{18.10}
> $$

**证明.** (1) 将 $N_i$ 的 Doob–Meyer 分解 $\mathrm{d} N_i(s) = Y_i(s) e^{\beta_0^T X_i(s)} h_0(s)\,\mathrm{d} s + \mathrm{d} M_i(s)$ 代入 $U(\beta_0, t)$，观察补偿子漂移项的精确代数相消：

$$
\begin{aligned}
&\sum_{i=1}^n \bigl(X_i(s) - \bar{X}(\beta_0, s)\bigr) Y_i(s) e^{\beta_0^T X_i(s)} h_0(s) \\
  &\qquad = n\bigl(S^{(1)}(\beta_0, s) - \bar{X}(\beta_0, s) S^{(0)}(\beta_0, s)\bigr) h_0(s) \equiv 0.
\end{aligned}
$$

因此 $U(\beta_0, t) = \sum_{i=1}^n \int_0^t (X_i(s) - \bar{X}(\beta_0, s))\,\mathrm{d} M_i(s)$。因被积函数有界可预测，$U(\beta_0, t)$ 为零均值鞅。利用 $M_i$ 两两正交（$\langle M_i, M_j\rangle = \delta_{ij} A_i$），其可预测二次协变差为

$$
\begin{aligned}
\langle U(\beta_0)\rangle(t)
  &= \sum_{i=1}^n \int_0^t \bigl(X_i(s) - \bar{X}(\beta_0, s)\bigr)^{\otimes 2} Y_i(s) e^{\beta_0^T X_i(s)} h_0(s)\,\mathrm{d} s \\
  &= n\int_0^t V(\beta_0, s) S^{(0)}(\beta_0, s) h_0(s)\,\mathrm{d} s,
\end{aligned}
$$

精确证得 (18.9)。

(2) **一致性（凹过程收敛）**：考察归一化对数偏似然差 $X_n(\beta) \coloneqq \frac{1}{n}\bigl(\ell_p(\beta) - \ell_p(\beta_0)\bigr)$。由于 $-\nabla^2 \ell_p(\beta) = \int_0^\tau V(\beta, s)\,\mathrm{d} N(s) \succeq 0$（每个 $V(\beta,s)$ 均为加权协方差阵），$X_n(\beta)$ 是随机凹函数。拆分为补偿子主部与鞅余项：

$$
X_n(\beta) = \underbrace{\int_0^\tau \left[(\beta - \beta_0)^T S^{(1)}(\beta_0, s) - \ln\frac{S^{(0)}(\beta, s)}{S^{(0)}(\beta_0, s)} S^{(0)}(\beta_0, s)\right] h_0(s)\,\mathrm{d} s}_{A_n(\beta)} + R_n(\beta),
$$

其中 $R_n(\beta)$ 为零均值鞅，其可预测二次变差为 $O_{\mathbb{P}}(n^{-1})$，由 Lenglart 不等式知对每个固定 $\beta\in\mathcal{B}$ 有 $R_n(\beta) \xrightarrow{{\mathbb{P}}} 0$。于是 $X_n(\beta) \xrightarrow{{\mathbb{P}}} A(\beta)$（将 $S^{(r)}$ 换为 $s^{(r)}$）。直接求导得 $\nabla A(\beta_0) = 0$ 且 $-\nabla^2 A(\beta_0) = \Sigma(\beta_0) \succ 0$，故 $\beta_0$ 是凹函数 $A(\beta)$ 的唯一严格极大值点。由凹函数逐点依概率收敛蕴含在紧集上一致收敛的经典凸分析引理，极大值点必满足 $\widehat\beta_n \xrightarrow{{\mathbb{P}}} \beta_0$。

**渐近正态性**：对得分方程 $0 = U(\widehat\beta_n, \tau)$ 沿线段 $\beta_u \coloneqq \beta_0 + u(\widehat\beta_n - \beta_0)$（$u\in[0,1]$）应用积分中值公式，记 $\widetilde{\mathcal{I}}_n(\tau) \coloneqq \int_0^1 \mathcal{I}_n(\beta_u, \tau)\,\mathrm{d} u$，则精确有

$$
\frac{1}{\sqrt{n}} U(\beta_0, \tau) = \left(\frac{1}{n}\widetilde{\mathcal{I}}_n(\tau)\right) \sqrt{n}(\widehat\beta_n - \beta_0).
$$

由 (18.9) 知 $\langle n^{-1/2} U(\beta_0)\rangle(\tau) \xrightarrow{{\mathbb{P}}} \Sigma(\beta_0)$，且由协变量一致有界知归一化得分的跳幅为 $O(n^{-1/2})$，满足跳跃 Lindeberg 条件；由 Rebolledo 定理得 $n^{-1/2} U(\beta_0, \tau) \xrightarrow{d} \mathcal{N}(0, \Sigma(\beta_0))$。另一方面，由 $\widehat\beta_n \xrightarrow{{\mathbb{P}}} \beta_0$、一致收敛性与 $\frac{1}{n}\mathrm{d} N(s)$ 的补偿子极限 $s^{(0)}(\beta_0, s)h_0(s)\,\mathrm{d} s$，得 $\frac{1}{n}\widetilde{\mathcal{I}}_n(\tau) \xrightarrow{{\mathbb{P}}} \Sigma(\beta_0)$，取逆应用 Slutsky 定理即证 (18.10)。基准累加风险随之可由 **Breslow 估计** $\widehat{H}_0(t) \coloneqq \int_0^t \frac{\mathrm{d} N(s)}{n S^{(0)}(\widehat\beta_n, s)}$ 一致估计。 $\blacksquare$

#### 例 18.6（删失误删偏倚与未观测脆弱性诱导的风险比交叉）

(1) **忽略删失的向下偏倚**：考察离散两期随访，设真实生存概率每期均为 $0.9$（即 $S(1)=0.9$、$S(2)=0.81$），但在 $t=1$ 存活者中随机有 $50\%$ 失访右删失（${\mathbb{P}}(C>1\mid T>1)=0.5$）。若错误地以“全程未删失且存活至 $t=2$ 的样本占比”估计 $S(2)$，得到的是联合概率 ${\mathbb{P}}(T>2,\, C>1) = 0.9\times 0.5\times 0.9 = 0.405$，仅为真值 $0.81$ 的一半；而 KM 估计按条件概率相乘 $0.9\times 0.9 = 0.81$，精确消除独立删失偏倚。

(2) **风险比的内生选择偏倚与不可塌缩性**：设两臂随机化试验（治疗 $A\in\{0,1\}$ 与未观测**脆弱性** $U\in\{0,1\}$ 独立，${\mathbb{P}}(U=1)=\frac{1}{2}$）在离散时刻 $t=1,2$ 满足：低风险亚群 $U=1$ 无论是否治疗在 $t=1$ 的死亡风险均为 $0.2$、$t=2$ 为 $0.2$；而对高脆弱性亚群 $U=0$，治疗仅降低 $t=1$ 风险（${\mathbb{P}}(T=1\mid A=1,U=0)=0.1$，对照组为 $0.5$），但对 $t=2$ 无任何直接效应（${\mathbb{P}}(T=2\mid T>1, A, U=0)=0.6$）。此时 $t=1$ 的边际风险比小于 $1$，但在 $t=1$ 的存活者中，治疗组保留了更高比例的高脆弱性 $U=0$ 亚群（比例由 $0.5$ 升至 $\frac{0.9}{0.9+0.8}=\frac{9}{17}$，对照组仅 $\frac{0.5}{0.5+0.8}=\frac{5}{13}$），导致 $t=2$ 的边际风险率在治疗组为 $\frac{9}{17}\cdot 0.6 + \frac{8}{17}\cdot 0.2 \approx 0.412$，高于对照组的 $\frac{5}{13}\cdot 0.6 + \frac{8}{13}\cdot 0.2 \approx 0.354$，边际风险比反转为 $1.16 > 1$。尽管两亚群内条件风险比在 $t=2$ 均恒等于 $1$，但对存活事件 $\{T>1\}$（$A$ 与 $U$ 的共同后果，即第 15 章的碰撞节点）取条件打开了伪关联路径，造成边际风险交叉。

> [!WARNING] 生存分析中的三类核心误区：删失机制、风险比解释与违背比例风险
> 1. **直接剔除删失样本或忽略信息性删失**：删失个体已贡献“至少存活至 $C_i$”的信息，直接剔除会系统性低估生存曲线；而若失访概率依赖未观测病情恶化（$T_i \not\perp C_i$），则补偿子可能偏离模型假设，KM 与 Cox 估计可能不一致。若给定可观测历史后删失非信息性且满足正性条件，可采用逆概率删失加权（IPCW）。若删失仍依赖未观测因素，仅凭观测历史加权通常无法消除偏倚。
> 2. **将边际风险比误解为直接因果效应**：如例 18.6(2) 所示，风险函数以“活过此前时刻”为条件，在存在未观测异质性时具内生选择偏倚与不可塌缩性；因果对比应优先报告边际生存曲线差 $S_1(t)-S_0(t)$ 或限制平均生存时间（RMST）$\int_0^\tau S(t)\,\mathrm{d} t$。
> 3. **风险交叉时盲用 Cox 与 Log-rank**：当两组风险比随时间跨过 $1$ 时，常系数 Cox 估计出的 $\widehat\beta$ 仅反映随访期内的加权平均效应，预测生存曲线在交叉前后会出现显著方向相反的偏倚，且单权 Log-rank 检验中早晚期正负残差相互抵消，功效大幅丧失（见习题 18.6）。

## 18.2 Dirichlet 过程、断棍构造与完全随机测度

转向无限维贝叶斯推断：设 $(\mathcal{X}, \mathcal{B})$ 为 Polish 空间（如 ${\mathbb{R}}^d$），$\mathcal{P}(\mathcal{X})$ 为其上全体 Borel 概率测度空间。为在 $\mathcal{P}(\mathcal{X})$ 上定义既具宽广拓扑支集又便于后验计算的先验，需要一类在任意有限剖分下退化为经典 Dirichlet 分布的随机概率测度。

> [!NOTE] 定义 18.7（Ferguson Dirichlet 过程与完全随机测度构造）
> 设 $\alpha > 0$ 为**集中度参数**（concentration parameter），$G_0 \in \mathcal{P}(\mathcal{X})$ 为**基概率测度**（base measure）。
>
> 1. **有限维边际公理**：称随机概率测度 $P$ 服从 **Dirichlet 过程**（Dirichlet process），记作 $P \sim \mathrm{DP}(\alpha, G_0)$，若对 $\mathcal{X}$ 的任意有限可测划分 $(A_1,\dots,A_k)$ 均有
>
> $$
> \bigl(P(A_1),\dots,P(A_k)\bigr) \sim \mathrm{Dir}\bigl(\alpha G_0(A_1),\dots,\alpha G_0(A_k)\bigr) \tag{18.11}
> $$
>
>   （约定当某 $G_0(A_j)=0$ 时对应分量 $P(A_j)=0$ a.s.）。
> 2. **完全随机测度（CRM）归一化构造**：设 $\mu$ 为 $(\mathcal{X},\mathcal{B})$ 上的**完全随机测度**（completely random measure），即对任意互不相交的可测集 $A_1,\dots,A_k$，随机变量 $\mu(A_1),\dots,\mu(A_k)$ 相互独立。特别地，取独立增量 Gamma 过程 $\Gamma \sim \mathrm{GaP}(\alpha G_0)$，满足对任意 $A\in\mathcal{B}$ 有 $\Gamma(A)\sim\mathrm{Gamma}(\alpha G_0(A), 1)$（对应 Lévy 强度测度 $\nu(\mathrm{d} s,\mathrm{d} x) = s^{-1} e^{-s}\,\mathrm{d} s\,\alpha G_0(\mathrm{d} x)$，衔接第 9–10 章 Poisson 点过程），并令总质量 $T \coloneqq \Gamma(\mathcal{X}) \sim \mathrm{Gamma}(\alpha, 1)$。则归一化随机概率测度
>
> $$
> P(A) \coloneqq \frac{\Gamma(A)}{\Gamma(\mathcal{X})}
> $$
>
>   精确服从 $\mathrm{DP}(\alpha, G_0)$，且 $P$ 与总质量 $T$ 相互独立。

由标准 Dirichlet 分布的合并性（若 $Z_j\sim\mathrm{Gamma}(a_j, 1)$ 独立，则 $(Z_1/\sum Z_l,\dots,Z_k/\sum Z_l)\sim\mathrm{Dir}(a_1,\dots,a_k)$ 且与总和 $\sum Z_l$ 独立），上述 CRM 归一化立刻证实了 $\mathrm{DP}(\alpha, G_0)$ 的存在性，并给出对任意 $A\in\mathcal{B}$ 的一、二阶矩：

$$
\mathbb{E}[P(A)] = G_0(A), \qquad
  \operatorname{Var}(P(A)) = \frac{G_0(A)(1 - G_0(A))}{\alpha + 1}. \tag{18.12}
$$

因此 $G_0$ 为先验中心，$\alpha$ 控制围绕 $G_0$ 的聚集紧密度：$\alpha\to\infty$ 时 $P$ 坍缩至确定性测度 $G_0$；$\alpha\to 0$ 时 $P$ 趋向于在 $G_0$ 中随机抽一点的单点 Dirac 测度 $\delta_\theta$。更重要的是，Dirichlet 过程在独立同分布抽样下具精确非参数共轭性。

> [!IMPORTANT] 定理 18.8（Dirichlet 过程的非参数共轭后验更新）
> 设 $P \sim \mathrm{DP}(\alpha, G_0)$，给定 $P$ 后 $X_1,\dots,X_n \mid P \stackrel{\mathrm{i.i.d.}}{\sim} P$。记经验概率测度 ${\mathbb{P}}_n \coloneqq \frac{1}{n}\sum_{i=1}^n \delta_{X_i}$，则后验分布仍为 Dirichlet 过程：
>
> $$
> P \mid X_1,\dots,X_n \sim \mathrm{DP}\!\left(\alpha + n,\; \frac{\alpha}{\alpha + n} G_0 + \frac{n}{\alpha + n}{\mathbb{P}}_n\right). \tag{18.13}
> $$

**证明.** 由归纳法与序贯贝叶斯更新，仅需证明 $n=1$ 的情形。任取 $\mathcal{X}$ 的有限可测划分 $(A_1,\dots,A_k)$ 与任意可测集 $B \in \mathcal{B}$。为计算联合条件期望，可细化划分使 $B$ 为若干划分块之并，从而不失一般性设 $B = A_r$。对划分向量 $p = (P(A_1),\dots,P(A_k)) \sim \mathrm{Dir}(a_1,\dots,a_k)$（其中 $a_j \coloneqq \alpha G_0(A_j)$），在事件 $\{X_1 \in A_r\}$ 下条件概率密度正比于

$$
{\mathbb{P}}(X_1 \in A_r \mid p)\,\pi(p)
  \propto p_r \cdot \prod_{j=1}^k p_j^{a_j - 1}
  = p_r^{(a_r + 1) - 1} \prod_{j\neq r} p_j^{a_j - 1},
$$

即 $p \mid \{X_1 \in A_r\} \sim \mathrm{Dir}(a_1,\dots,a_r+1,\dots,a_k)$。记正则条件分布 $\Pi_1(\cdot \mid x) \coloneqq \mathrm{DP}\bigl(\alpha+1, \frac{\alpha G_0 + \delta_x}{\alpha+1}\bigr)$。对任意有界可测函数 $g:\Delta^{k-1}\to{\mathbb{R}}$ 与 $A_r$，利用上述 Dirichlet–多项共轭得

$$
\begin{aligned}
\mathbb{E}\bigl[g(P(A_1),\dots,P(A_k))\mathbf{1}_{\{X_1\in A_r\}}\bigr]
  &= {\mathbb{P}}(X_1\in A_r)\,\mathbb{E}_{\mathrm{Dir}(a + e_r)}[g] \\
  &= G_0(A_r)\int g\bigl(P(A_1),\dots,P(A_k)\bigr)\,\mathrm{d}\Pi_1(P\mid x)\big|_{x\in A_r} \\
  &= \int_{A_r} \left(\int g\bigl(P(A_1),\dots,P(A_k)\bigr)\,\mathrm{d}\Pi_1(P\mid x)\right) \mathrm{d} G_0(x),
\end{aligned}
$$

其中用到 ${\mathbb{P}}(X_1\in A_r) = \mathbb{E}[P(A_r)] = G_0(A_r)$ 且对 $x\in A_r$ 有 $\alpha G_0(A_j) + \delta_x(A_j) = a_j + \delta_{jr}$ 与 $x$ 无关。由 $\pi$-$\lambda$ 单调类定理，上式推广至一切 $B\in\mathcal{B}$ 与圆柱函数 $g$，故 $\Pi_1(\cdot\mid X_1)$ 确为 $P$ 给定 $X_1$ 的正则条件分布。逐次吸收 $X_2,\dots,X_n$ 即证 (18.13)。 $\blacksquare$

由于 Gamma 过程 $\Gamma(\alpha G_0)$ 是纯原子跳跃过程，归一化后的 $P \sim \mathrm{DP}(\alpha, G_0)$ 几乎必然是离散概率测度。下面的断棍构造给出了其原子与权重的显式采样算法，并揭示了其自相似结构。

> [!IMPORTANT] 定理 18.9（Sethuraman 断棍构造与几乎必然离散性）
> 设 $V_1, V_2, \dots \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Beta}(1, \alpha)$ 与 $\theta_1, \theta_2, \dots \stackrel{\mathrm{i.i.d.}}{\sim} G_0$ 彼此相互独立，定义**断棍权重**（stick-breaking weights）
>
> $$
> w_1 \coloneqq V_1, \qquad w_k \coloneqq V_k \prod_{j=1}^{k-1}(1 - V_j) \quad (k \ge 2). \tag{18.14}
> $$
>
> 则 $\sum_{k=1}^\infty w_k = 1$ a.s.，且随机离散概率测度 $P \coloneqq \sum_{k=1}^\infty w_k \delta_{\theta_k}$ 精确服从 $\mathrm{DP}(\alpha, G_0)$。特别地，即便 $G_0$ 为连续无原子分布（如标准高斯），$\mathrm{DP}(\alpha, G_0)$ 的实现仍以概率 $1$ 集中于可数个离散点上。

**证明.** **步骤 1（总权重和为 $1$）**：剩余棍长满足 $1 - \sum_{k=1}^m w_k = \prod_{j=1}^m (1 - V_j) \eqqcolon R_m$。因 $V_j \sim \mathrm{Beta}(1,\alpha)$ 独立，有 $\mathbb{E}[1 - V_j] = \frac{\alpha}{\alpha+1}$，故 $\mathbb{E}[R_m] = \bigl(\frac{\alpha}{\alpha+1}\bigr)^m \to 0$。又 $R_m$ 单调递减非负，故 $R_m \to 0$ a.s.，即 $\sum_{k=1}^\infty w_k = 1$ a.s.。

**步骤 2（自相似分布不动点方程）**：首先验证若 $P' \sim \mathrm{DP}(\alpha, G_0)$ 独立于 $V \sim \mathrm{Beta}(1,\alpha)$ 与 $\theta\sim G_0$，则随机测度 $Q \coloneqq V\delta_\theta + (1-V)P'$ 也服从 $\mathrm{DP}(\alpha, G_0)$。固定 $\theta = x\in A_r$ 及任意有限划分 $(A_1,\dots,A_k)$，记 $a_j = \alpha G_0(A_j)$。由 Gamma 表示，写 $P'(A_j) = \gamma_j / S$（$\gamma_j\sim\mathrm{Gamma}(a_j, 1)$ 独立，$S = \sum_{j=1}^k \gamma_j \sim \mathrm{Gamma}(\alpha, 1)$ 独立于 $P'$），另取独立 $\gamma_0 \sim \mathrm{Gamma}(1,1)$ 使 $V \stackrel{d}{=} \frac{\gamma_0}{\gamma_0+S}$ 独立于 $P'$。则条件于 $\theta=x$：

$$
Q(A_j) = V\delta_{jr} + (1-V)P'(A_j) \stackrel{d}{=} \frac{\gamma_0\delta_{jr} + \gamma_j}{\gamma_0 + S}.
$$

因 $\gamma_0 + \gamma_r \sim \mathrm{Gamma}(a_r + 1, 1)$ 且各分子相互独立，此向量精确服从 $\mathrm{Dir}(a_1,\dots,a_r+1,\dots,a_k)$。由此对一切固定 $x$ 有 $Q\mid(\theta=x) \sim \mathrm{DP}(\alpha+1, \frac{\alpha G_0 + \delta_x}{\alpha+1})$，与定理 18.8 中的后验分布 $P\mid(X_1=x)$ 完全一致。对 $\theta\sim G_0$（恰与边际分布 $X_1\sim G_0$ 相同）取全期望，即得无条件分布 $Q \sim \mathrm{DP}(\alpha, G_0)$。

**步骤 3（迭代唯一性）**：对随机测度 $P \sim \mathrm{DP}(\alpha, G_0)$ 反复展开自相似方程 $P \stackrel{d}{=} V_1\delta_{\theta_1} + (1-V_1)P^{(1)}$ 共 $m$ 次，得

$$
P \stackrel{d}{=} \sum_{k=1}^m w_k \delta_{\theta_k} + R_m P^{(m)}, \qquad P^{(m)} \sim \mathrm{DP}(\alpha, G_0).
$$

对任意有界可测函数 $f:\mathcal{X}\to{\mathbb{R}}$，余项满足 $\bigl|R_m \int f\,\mathrm{d} P^{(m)}\bigr| \le \|f\|_\infty R_m \to 0$ a.s.，从而在依分布收敛意义下 $\int f\,\mathrm{d} P \stackrel{d}{=} \sum_{k=1}^\infty w_k f(\theta_k)$。取 $f$ 为任意有限划分示性函数的线性组合，由特征函数唯一性即证 $\sum_{k=1}^\infty w_k \delta_{\theta_k} \sim \mathrm{DP}(\alpha, G_0)$。 $\blacksquare$

将共轭更新 (18.13) 中的潜在随机测度 $P$ 积分消去，便得到观测序列的边际预测律与聚簇划分过程；再将其与光滑核卷积，即可化解几乎必然离散性障碍，构建连续密度估计的核心模型。

> [!IMPORTANT] 命题 18.10（Blackwell–MacQueen Pólya 坛、CRP、DPMM 与 Pitman–Yor 推广）
> 1. **Pólya 坛预测律与中餐馆过程（CRP）**：设 $P\sim\mathrm{DP}(\alpha, G_0)$ 且 $X_1,\dots,X_n \mid P \stackrel{\mathrm{i.i.d.}}{\sim} P$。消去 $P$ 后的序贯预测分布满足 $X_1 \sim G_0$ 且
>
> $$
> X_{n+1} \mid X_1,\dots,X_n \sim \frac{\alpha}{\alpha + n} G_0 + \frac{1}{\alpha + n}\sum_{i=1}^n \delta_{X_i}. \tag{18.15}
> $$
>
>   当 $G_0$ 无原子时，取值重合在 $\{1,\dots,n\}$ 上诱导的随机等价划分恰为第 8 章的**中餐馆过程**（Chinese restaurant process，$\mathrm{CRP}(\alpha)$），其联合分布服从 Ewens 抽样公式：设已形成 $K$ 个非空簇，规模分别为 $n_1,\dots,n_K$，则第 $n+1$ 个样本并入第 $c$ 簇的概率为 $\frac{n_c}{\alpha+n}$，开启新簇的概率为 $\frac{\alpha}{\alpha+n}$，期望簇数呈对数增长 $\mathbb{E}[K_n]\sim \alpha\ln n$。
> 2. **Dirichlet 过程混合模型（DPMM）与塌缩 Gibbs 采样**：给定参数核族 $\{k(y\mid\theta)\}$，定义层次密度先验
>
> $$
> P \sim \mathrm{DP}(\alpha, G_0), \qquad
>     \theta_i \mid P \stackrel{\mathrm{i.i.d.}}{\sim} P, \qquad
>     Y_i \mid \theta_i \sim k(\cdot \mid \theta_i),
> $$
>
>   等价于无穷混合密度 $f_P(y) = \int k(y\mid\theta)\,\mathrm{d} P(\theta) = \sum_{k=1}^\infty w_k k(y\mid\theta_k^*)$。当 $G_0$ 与 $k(y\mid\theta)$ 共轭时，将簇参数 $\theta_c^*$ 解析积分消去，记 $z_i$ 为样本 $i$ 的簇编号、$n_{-i,c}$ 为剔除样本 $i$ 后第 $c$ 簇的样本数、$y_{-i,c}$ 为该簇其余观测，则利用可交换性可得**塌缩 Gibbs 采样**（collapsed Gibbs sampling）的条件转移律：
>
> $$
> {\mathbb{P}}(z_i = c \mid z_{-i}, y_{1:n}) \propto
>     \begin{cases}
>       n_{-i,c}\, p(y_i \mid y_{-i,c}), & c \text{ 为已有簇}, \\
>       \alpha\, p_0(y_i), & c \text{ 为新建簇},
>     \end{cases} \tag{18.16}
> $$
>
>   其中 $p_0(y_i) = \int k(y_i\mid\theta)\,\mathrm{d} G_0(\theta)$ 为先验预测密度，$p(y_i\mid y_{-i,c}) = \int k(y_i\mid\theta)\,\mathrm{d}\Pi(\theta\mid y_{-i,c})$ 为簇内后验预测密度。
> 3. **Pitman–Yor 过程 $\mathrm{PY}(d, \alpha, G_0)$**：取折扣参数 $d\in[0,1)$ 与 $\alpha > -d$，将断棍变量推广为独立 $V_k \sim \mathrm{Beta}(1-d,\, \alpha + k d)$，相应 CRP 转移律为并入已有簇概率 $\frac{n_c - d}{\alpha + n}$、开启新簇概率 $\frac{\alpha + K d}{\alpha + n}$。当 $d=0$ 时退化为 $\mathrm{DP}(\alpha, G_0)$；当 $d\in(0,1)$ 时，簇数按幂律增长 $K_n / n^d \to S_{d,\alpha} > 0$ a.s.（$S_{d,\alpha}$ 服从广义 Mittag–Leffler 分布），可刻画自然语言与网络度分布中的重尾幂律聚簇。

**要点验证.** 由定理 18.8 与 (18.12)，${\mathbb{P}}(X_{n+1}\in A\mid X_{1:n}) = \mathbb{E}[P(A)\mid X_{1:n}] = \frac{\alpha}{\alpha+n}G_0(A) + \frac{1}{\alpha+n}\sum_{i=1}^n \delta_{X_i}(A)$，即证 (18.15)。对 DPMM，由 $X_1,\dots,X_n$ 的可交换性，可将待更新个体 $i$ 视为最后入座的顾客：其先验入座概率由 CRP 给出（正比于 $n_{-i,c}$ 或 $\alpha$），再乘以在给定其余观测 $y_{-i,c}$ 下该簇（或新簇）对 $y_i$ 的边际似然，即得 (18.16)。对 Pitman–Yor 过程，剩余棍长均值因子满足 $\mathbb{E}[1-V_k] = 1 - \frac{1-d}{\alpha+1+(k-1)d}$，由级数 $\sum_{k=1}^\infty \frac{1-d}{\alpha+1+(k-1)d}=\infty$（$0\le d<1$）知 $\prod_{k=1}^m \mathbb{E}[1-V_k]\to 0$，故总权重仍几乎必然求和为 $1$，且在 $0<d<1$ 时，$\mathbb{E}[K_n] \asymp n^d$ 反映折扣 $d$ 使大簇的边际吸引力递减、为新簇留出持续的幂律概率质量。 $\blacksquare$

#### 例 18.11（共轭正态–正态 DPMM 预测密度与 DP/PY 聚簇标度对比）

设 $k(y\mid\theta) = \mathcal{N}(y\mid \theta, \sigma^2)$（方差 $\sigma^2$ 已知），基测度 $G_0 = \mathcal{N}(\mu_0, \tau_0^2)$。若某簇当前含 $m$ 个样本且样本和为 $S = \sum_{j\in c} y_j$，则簇均值后验为 $\mathcal{N}(m_{\mathrm{post}}, v_{\mathrm{post}})$，其中

$$
v_{\mathrm{post}} = \left(\frac{1}{\tau_0^2} + \frac{m}{\sigma^2}\right)^{-1}, \qquad
  m_{\mathrm{post}} = v_{\mathrm{post}}\left(\frac{\mu_0}{\tau_0^2} + \frac{S}{\sigma^2}\right).
$$

由此后验预测密度精确闭式化为 $p(y_i\mid y_{-i,c}) = \mathcal{N}\bigl(y_i \mid m_{\mathrm{post}},\, v_{\mathrm{post}} + \sigma^2\bigr)$，而新簇预测密度对应 $m=0$，即 $\mathcal{N}(\mu_0, \tau_0^2 + \sigma^2)$，使 (18.16) 中每个候选簇的权重计算仅需 $O(1)$ 次算术运算，遍历 $K$ 个现有簇则需 $O(K)$ 次。记 $m_n=\mathbb{E}[K_n]$，由开新簇的概率可知 $m_1=1$，$m_{n+1}=m_n+(\alpha+d m_n)/(\alpha+n)$。取 $n=10^4$、$\alpha=2$，递推得到 DP（$d=0$）的期望簇数约为 $17.58$，而 Pitman–Yor 过程（$d=0.5$）约为 $296.93$，体现了对数增长与幂律增长的差别。

## 18.3 非参数贝叶斯后验一致性与收缩率理论

设观测 $X_1,\dots,X_n \stackrel{\mathrm{i.i.d.}}{\sim} P_0$（对某参考测度 $\mu$ 具密度 $p_0$），参数空间 $\mathcal{P}$ 为密度族并赋以先验概率测度 $\Pi$。由 Bayes 公式，后验分布对任意可测集 $B \subseteq \mathcal{P}$ 写为

$$
\Pi_n(B \mid X_{1:n})
  = \frac{\int_B \prod_{i=1}^n \frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\Pi(p)}{\int_{\mathcal{P}} \prod_{i=1}^n \frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\Pi(p)}. \tag{18.17}
$$

给定 $\mathcal{P}$ 上某种拓扑或度量 $d$（如弱拓扑、全变差 $\mathrm{TV}$ 或 Hellinger 距离 $d_H$），若对 $p_0$ 的每个邻域 $U$ 均有 $\Pi_n(U^c \mid X_{1:n}) \to 0$（依 $P_0^\infty$-概率或 $P_0^\infty$-a.s.），称后验在 $p_0$ 处具**后验一致性**（posterior consistency）。

一个看似乐观的经典结论是：只要模型可识别，后验几乎处处一致。然而这一“几乎处处”针对的是先验 $\Pi$，在无限维空间中存在根本局限。

> [!IMPORTANT] 定理 18.12（Doob 后验一致性定理）
> 设参数空间 $(\Theta, \mathcal{B})$ 为 Polish 空间，统计模型 $\{P_\theta : \theta\in\Theta\}$ 满足可测性且存在可测映射 $\psi : \mathcal{X}^\infty \to \Theta$ 使对一切 $\theta\in\Theta$ 均有 $\psi(X_1, X_2, \dots) = \theta$（$P_\theta^\infty$-a.s.）。则对任意先验 $\Pi$，存在可测集 $\Theta_0 \subseteq \Theta$ 满足 $\Pi(\Theta_0) = 1$，使得对一切 $\theta_0 \in \Theta_0$ 与 $\theta_0$ 的每个开邻域 $U$，均有
>
> $$
> \Pi_n(U \mid X_1,\dots,X_n) \xrightarrow{n\to\infty} 1 \qquad (P_{\theta_0}^\infty\text{-a.s.}).
> $$

**证明.** 在乘积空间 $\Theta\times\mathcal{X}^\infty$ 上构造联合概率测度 $\mathbb{Q}(\mathrm{d}\theta, \mathrm{d} x) \coloneqq \Pi(\mathrm{d}\theta)\, P_\theta^\infty(\mathrm{d} x)$，记 $\mathcal{G}_n \coloneqq \sigma(X_1,\dots,X_n)$ 与 $\mathcal{G}_\infty \coloneqq \sigma(X_1,X_2,\dots)$。对任意有界连续函数 $g : \Theta \to {\mathbb{R}}$，过程

$$
M_n \coloneqq \mathbb{E}_{\mathbb{Q}}[g(\theta) \mid \mathcal{G}_n] = \int_\Theta g(\theta)\,\mathrm{d}\Pi_n(\theta \mid X_{1:n})
$$

是一致有界的 Doob 闭鞅。由第 2 章 Doob 鞅收敛定理，$M_n \to \mathbb{E}_{\mathbb{Q}}[g(\theta) \mid \mathcal{G}_\infty]$（$\mathbb{Q}$-a.s.）。由可识别性假设，$\theta = \psi(X_1, X_2, \dots)$ 为 $\mathcal{G}_\infty$-可测（$\mathbb{Q}$-a.s.），故 $\mathbb{E}_{\mathbb{Q}}[g(\theta)\mid\mathcal{G}_\infty] = g(\theta)$（$\mathbb{Q}$-a.s.）。

由于 $\Theta$ 为 Polish 空间，存在可数族有界连续函数 $\{g_k\}_{k=1}^\infty$ 决定测度的弱收敛（即 $\int g_k\,\mathrm{d}\nu_n \to \int g_k\,\mathrm{d}\nu$ 对一切 $k$ 成立蕴含 $\nu_n \Rightarrow \nu$）。取可数交集知事件 $E \coloneqq \{\forall k,\, \int g_k\,\mathrm{d}\Pi_n(\cdot\mid X_{1:n}) \to g_k(\theta)\}$ 满足 $\mathbb{Q}(E) = 1$。由 Fubini 定理，$\int_\Theta P_\theta^\infty(E_\theta)\,\mathrm{d}\Pi(\theta) = 1$，故存在 $\Theta_0\subseteq\Theta$ 使 $\Pi(\Theta_0)=1$ 且对每个 $\theta_0\in\Theta_0$ 均有 $P_{\theta_0}^\infty$-a.s. 成立 $\Pi_n(\cdot\mid X_{1:n}) \Rightarrow \delta_{\theta_0}$；由 Portmanteau 定理立得对一切含 $\theta_0$ 的开集 $U$ 有 $\Pi_n(U\mid X_{1:n}) \to 1$（$P_{\theta_0}^\infty$-a.s.）。 $\blacksquare$

#### 例 18.13（无限维后验不一致反例：DP 强不一致与 Freedman 现象）

定理 18.12 的核心局限在于“$\Pi$-零测集”在无限维空间中可以拓扑稠密甚至占据全部合理真分布：

1. **Dirichlet 过程的强拓扑不一致**：设真分布 $P_0 = \mathrm{Unif}[0,1]$ 为连续分布，取先验 $\Pi = \mathrm{DP}(\alpha, \mathrm{Unif}[0,1])$。由定理 18.8 与大数律，后验在弱拓扑下一致（见习题 18.3）；但由定理 18.9，先验与任意有限样本后验均以概率 $1$ 赋予纯离散测度，而任意离散测度 $P$ 与连续 $P_0$ 均相互奇异，故 $\mathrm{TV}(P, P_0) = 1$ 且 $d_H(P, P_0) = 1$。于是 $\Pi_n(\{P : \mathrm{TV}(P, P_0) = 1\}\mid X_{1:n}) \equiv 1$，强一致性彻底失效——全部连续分布集合恰好落入 $\mathrm{DP}$ 的先验零测集之中。
2. **Freedman 弱不一致与对称位置混合反例**：在离散空间 ${\mathbb{N}}$ 的概率测度空间 $\mathcal{P}({\mathbb{N}})$（赋以弱/$\ell^1$ 拓扑）上，Freedman 构造了如下反例。真分布为参数 $1/4$ 的几何分布，先验对其每个开邻域都赋予正概率，但后验几乎必然收敛到集中在参数 $3/4$ 的几何分布上的点质量。在真分布与先验组成的乘积空间中，后验一致的配对集合甚至是第一纲集。另一个例子来自 Diaconis 与 Freedman 的对称位置模型 $X_i=\theta+\varepsilon_i$，其中噪声分布 $F$ 关于 $0$ 对称。给 $\theta$ 取独立的标准正态先验，给 $F$ 取以标准 Cauchy 分布为基测度的对称化 Dirichlet 过程先验。即使真位置为 $0$，仍有光滑、对称且具有紧支集的三峰噪声密度使位置的后验均值以各约一半的概率接近两个非零值 $\pm\gamma$，其中 $\gamma$ 由真实密度决定。

要对*预先指定的固定真密度* $p_0$ 确立严格一致性，不能仅依赖拓扑支集，而必须借助 Kullback–Leibler（KL）邻域的正先验质量控制 Bayes 分母下界，并辅以一致指数检验压制备择集上的分子。

> [!IMPORTANT] 定理 18.14（Schwartz 后验一致性定理）
> 设 $X_1, X_2, \dots \stackrel{\mathrm{i.i.d.}}{\sim} P_0$（密度 $p_0$），先验 $\Pi$ 与可测邻域 $U\ni p_0$ 满足：
>
> 1. **KL 支撑条件**（KL support）：对一切 $\varepsilon > 0$，均有
>
> $$
> \Pi\bigl(\{p \in \mathcal{P} : \mathrm{KL}(p_0 \| p) < \varepsilon\}\bigr) > 0;
> $$
> 2. **一致指数检验存在性**：存在检验函数列 $\phi_n(X_{1:n}) \in [0,1]$ 与常数 $C, c > 0$，使对充分大的 $n$ 有
>
> $$
> \mathbb{E}_{P_0^n}[\phi_n] \le C e^{-c n}, \qquad
>     \sup_{p \in U^c} \mathbb{E}_{P^n}[1 - \phi_n] \le C e^{-c n}.
> $$
>
> 则后验在邻域 $U$ 上几乎必然一致：$\Pi_n(U^c \mid X_{1:n}) \to 0$（$P_0^\infty$-a.s.）。

**证明.** 记 (18.17) 的分母为 $D_n \coloneqq \int_{\mathcal{P}} \prod_{i=1}^n \frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\Pi(p)$，分子为 $N_n \coloneqq \int_{U^c} \prod_{i=1}^n \frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\Pi(p)$。

**步骤 1（分母的指数下界）**：任取 $\delta > 0$，令 $K_{\delta/2} \coloneqq \{p : \mathrm{KL}(p_0\|p) < \delta/2\}$，由假设 (1) 有 $\Pi(K_{\delta/2}) > 0$。对每个固定 $p\in K_{\delta/2}$，随机变量 $\ln\frac{p(X_i)}{p_0(X_i)}$ 在 $P_0$ 下独立同分布且期望为 $-\mathrm{KL}(p_0\|p) > -\delta/2$，由强大数律得

$$
\frac{1}{n}\sum_{i=1}^n \ln\frac{p(X_i)}{p_0(X_i)} + \delta \xrightarrow{n\to\infty} \delta - \mathrm{KL}(p_0\|p) > \frac{\delta}{2} > 0 \quad (P_0^\infty\text{-a.s.}).
$$

由 Fubini 定理，对 $P_0^\infty$-a.e. 样本轨迹，上式对 $\Pi$-a.e. $p\in K_{\delta/2}$ 均成立，从而被积函数 $e^{n\delta}\prod_{i=1}^n\frac{p(X_i)}{p_0(X_i)} \to +\infty$。应用 Fatou 引理：

$$
\liminf_{n\to\infty} e^{n\delta} D_n
  \ge \int_{K_{\delta/2}} \liminf_{n\to\infty} \exp\!\left(n\delta + \sum_{i=1}^n \ln\frac{p(X_i)}{p_0(X_i)}\right)\mathrm{d}\Pi(p) = +\infty.
$$

因此对一切 $\delta > 0$，几乎必然存在随机阈值 $n_0(\omega)$ 使 $n\ge n_0$ 时 $D_n \ge e^{-n\delta}$。

**步骤 2（检验分裂与分子的指数上界）**：利用 $\Pi_n(U^c\mid X_{1:n}) \le 1$ 将后验分裂为

$$
\Pi_n(U^c \mid X_{1:n}) \le \phi_n + \frac{(1 - \phi_n) N_n}{D_n}.
$$

对分子项取 $P_0^n$-期望并由 Tonelli/Fubini 定理交换积分次序。若 $p_0$ 在部分区域为零，换测度后只在 $\{p_0>0\}^n$ 上积分，故有

$$
\mathbb{E}_{P_0^n}\bigl[(1-\phi_n) N_n\bigr]
  \le \int_{U^c} \mathbb{E}_{P^n}[1 - \phi_n]\,\mathrm{d}\Pi(p)
  \le \sup_{p\in U^c} \mathbb{E}_{P^n}[1-\phi_n] \le C e^{-c n}.
$$

取 $\delta = c/4$。由 Markov 不等式，${\mathbb{P}}_{P_0^n}\bigl((1-\phi_n)N_n > e^{-c n / 2}\bigr) \le C e^{-c n / 2}$ 关于 $n$ 可加；同理 $\sum_{n=1}^\infty {\mathbb{P}}_{P_0^n}(\phi_n > e^{-c n / 2}) \le C\sum_{n=1}^\infty e^{-c n / 2} < \infty$。由 Borel–Cantelli 引理，对 $P_0^\infty$-a.e. 样本轨迹，充分大 $n$ 同时满足 $\phi_n \le e^{-c n / 2}$、$(1-\phi_n)N_n \le e^{-c n / 2}$ 与 $D_n \ge e^{-c n / 4}$，于是

$$
\Pi_n(U^c \mid X_{1:n}) \le e^{-c n / 2} + \frac{e^{-c n / 2}}{e^{-c n / 4}} = e^{-c n / 2} + e^{-c n / 4} \xrightarrow{n\to\infty} 0,
$$

即证后验在 $U$ 上 $P_0^\infty$-a.s. 一致。 $\blacksquare$

将 Schwartz 定理的邻域半径从固定常数收缩为样本量依赖序列 $\varepsilon_n \to 0$，便得到非参数贝叶斯收缩率理论。定义**Hellinger 距离**（Hellinger distance）与**Hellinger 亲和度**（Hellinger affinity）：

$$
d_H(p, q) \coloneqq \left(\frac{1}{2}\int \bigl(\sqrt{p}-\sqrt{q}\bigr)^2\,\mathrm{d}\mu\right)^{1/2}, \qquad
  \rho(p, q) \coloneqq \int \sqrt{p q}\,\mathrm{d}\mu = 1 - d_H^2(p, q).
$$

构建覆盖数检验的基石是针对单个 Hellinger 凸球的 Le Cam 指数检验引理。

> [!IMPORTANT] 引理 18.15（Le Cam 凸 Hellinger 球指数检验引理）
> 设 $p_0, p_1 \in \mathcal{P}$ 满足 $d_H(p_0, p_1) > \varepsilon > 0$，考察 Hellinger 球 $\mathcal{Q} \coloneqq \{q\in\mathcal{P} : d_H(q, p_1) \le \varepsilon/2\}$。则对任意 $n\ge 1$，存在检验 $\phi_n(X_{1:n}) \in \{0,1\}$ 同时满足
>
> $$
> \mathbb{E}_{P_0^n}[\phi_n] \le e^{-n\varepsilon^2 / 4}, \qquad
>   \sup_{q \in \mathcal{Q}} \mathbb{E}_{Q^n}[1 - \phi_n] \le e^{-n\varepsilon^2 / 4}. \tag{18.18}
> $$

**证明.** 将 $\mathcal{Q}$ 扩大为全体密度中同心同半径的球，仍记为 $\mathcal{Q}$。它是凸集：对任意 $q_1, q_2 \in \mathcal{Q}$ 与 $\lambda\in[0,1]$，由凹函数 $\sqrt{\cdot}$ 的 Jensen 不等式有 $\sqrt{(\lambda q_1 + (1-\lambda)q_2)p_1} \ge \lambda\sqrt{q_1 p_1} + (1-\lambda)\sqrt{q_2 p_1}$，积分即得 $d_H^2(\lambda q_1 + (1-\lambda)q_2, p_1) \le \lambda d_H^2(q_1, p_1) + (1-\lambda)d_H^2(q_2, p_1) \le (\varepsilon/2)^2$。再由三角不等式，对一切 $q\in\mathcal{Q}$ 有 $d_H(p_0, q) \ge d_H(p_0, p_1) - d_H(q, p_1) > \varepsilon/2$，故最大亲和度满足

$$
\rho^* \coloneqq \sup_{q\in\mathcal{Q}} \rho(p_0, q) = 1 - \inf_{q\in\mathcal{Q}} d_H^2(p_0, q) \le 1 - \frac{\varepsilon^2}{4} < e^{-\varepsilon^2 / 4}.
$$

可在平方根密度的单位球面上直接构造检验。令 $u=\sqrt{p_0}$，$v=\sqrt{p_1}$。在从 $v$ 到 $u$ 的短圆弧上取单位向量 $w=a v+b u$（$a,b>0$），使 $\langle w,v\rangle=1-\varepsilon^2/4$。这样的点存在，因为 $\langle u,v\rangle<1-\varepsilon^2$。于是 $w^2\in\mathcal Q$，$\langle u,w\rangle\le\rho^*$。令 $\tilde f=w/u$（在 $u=0$ 处取 $+\infty$），并约定 $w=0$ 时 $v/w=0$。对 $q\in\mathcal Q$，由 Cauchy–Schwarz 不等式，

$$
\int q\,\frac{v}{w}\,\mathrm{d}\mu
 \ge \frac{\langle \sqrt q,v\rangle^2}{\langle w,v\rangle}
 \ge \langle w,v\rangle.
$$

故 $\int \tilde f^{-1}\,\mathrm{d} Q\le (1-a\langle w,v\rangle)/b=\langle w,u\rangle=\int\tilde f\,\mathrm{d} P_0$。取检验 $\phi_n=\mathbf 1\{\prod_{i=1}^n\tilde f(X_i)\ge 1\}$，由 Markov 不等式和独立性得

$$
\mathbb{E}_{P_0^n}[\phi_n] \le \left(\int \tilde{f}\,\mathrm{d} P_0\right)^n \le e^{-n\varepsilon^2 / 4}, \quad
  \mathbb{E}_{Q^n}[1-\phi_n] \le \left(\int \tilde{f}^{-1}\,\mathrm{d} Q\right)^n \le e^{-n\varepsilon^2 / 4},
$$

对一切 $q\in\mathcal{Q}$ 一致成立，证毕。 $\blacksquare$

引入度量空间 $(\mathcal{P}_n, d_H)$ 的 $\varepsilon$-覆盖数 $N(\varepsilon, \mathcal{P}_n, d_H)$（衔接第 6 章经验过程度量熵）以及二阶 KL 邻域

$$
B_{\mathrm{KL}}(p_0, \varepsilon) \coloneqq \left\{p\in\mathcal{P} : \mathrm{KL}(p_0\|p) \le \varepsilon^2,\; V_2(p_0\|p) \coloneqq \int p_0\Bigl(\ln\frac{p_0}{p}\Bigr)^2\mathrm{d}\mu \le \varepsilon^2\right\},
$$

便建立现代非参数贝叶斯的支柱性收缩率定理。

> [!IMPORTANT] 定理 18.16（Ghosal–Ghosh–van der Vaart（GGV）后验收缩率定理）
> 设 $X_1,\dots,X_n \stackrel{\mathrm{i.i.d.}}{\sim} P_0$（密度 $p_0$），序列 $\varepsilon_n \to 0$ 满足 $n\varepsilon_n^2 \to \infty$。若存在筛集列（sieves）$\mathcal{P}_n \subseteq \mathcal{P}$ 与常数 $C, C_1 > 0$，使对充分大的 $n$ 同时成立：
>
> 1. **筛集度量熵上界**：$\ln N(\varepsilon_n / 2,\, \mathcal{P}_n,\, d_H) \le C_1 n\varepsilon_n^2$；
> 2. **筛集补集指数小先验质量**：$\Pi(\mathcal{P}_n^c) \le \exp\bigl(-(C + 4)n\varepsilon_n^2\bigr)$；
> 3. **KL 球先验质量下界**：$\Pi\bigl(B_{\mathrm{KL}}(p_0, \varepsilon_n)\bigr) \ge \exp(-C n\varepsilon_n^2)$。
>
> 则存在仅依赖 $(C, C_1)$ 的常数 $M > 0$，使得后验在 Hellinger 距离下以速率 $\varepsilon_n$ 收缩：
>
> $$
> \mathbb{E}_{P_0^n}\Bigl[\Pi_n\bigl(\{p\in\mathcal{P} : d_H(p, p_0) > M\varepsilon_n\} \mid X_{1:n}\bigr)\Bigr] \xrightarrow{n\to\infty} 0. \tag{18.19}
> $$

**证明要点.** 将后验概率拆分为三个受控事件（具体分母概率下界与显式常数 $M$ 的定量推导详见习题 18.5）：

1. **高概率分母下界**：定义事件 $\mathcal{A}_n \coloneqq \{D_n \ge \Pi(B_{\mathrm{KL}}(p_0,\varepsilon_n)) e^{-2 n\varepsilon_n^2}\}$。对受限归一化先验应用 $\ln$ 的 Jensen 不等式，再利用 $B_{\mathrm{KL}}(p_0,\varepsilon_n)$ 上的均值 $-\varepsilon_n^2$ 与二阶矩 $\varepsilon_n^2$ 界配 Chebyshev 不等式，可得 ${\mathbb{P}}_{P_0^n}(\mathcal{A}_n^c) \le (n\varepsilon_n^2)^{-1} \to 0$；而在 $\mathcal{A}_n$ 上由条件 (3) 有 $D_n \ge e^{-(C+2)n\varepsilon_n^2}$。
2. **筛集补集截断**：在 $\mathcal{A}_n$ 上利用 Fubini 定理与条件 (2) 得

$$
\mathbb{E}_{P_0^n}\bigl[\Pi_n(\mathcal{P}_n^c\mid X_{1:n})\mathbf{1}_{\mathcal{A}_n}\bigr]
    \le e^{(C+2)n\varepsilon_n^2}\Pi(\mathcal{P}_n^c) \le e^{-2 n\varepsilon_n^2} \to 0.
$$
3. **筛集内多球并集检验**：取 $M \ge 2$，将 $\mathcal{P}_n$ 的每个与 $E_n \coloneqq \mathcal{P}_n\cap\{d_H(p,p_0) > M\varepsilon_n\}$ 相交的 $\varepsilon_n/2$-覆盖球重定中心于交点 $p_k\in E_n$ 并扩径至 $M\varepsilon_n/2$，可得至多 $N \le \exp(C_1 n\varepsilon_n^2)$ 个凸 Hellinger 球 $B_H(p_k, M\varepsilon_n/2)$ 覆盖 $E_n$。对每个球应用引理 18.15（取 $\varepsilon = M\varepsilon_n$）得检验 $\phi_{n,k}$，令最大检验 $\phi_n \coloneqq \max_{1\le k\le N}\phi_{n,k}$。于是第一类错误受控于 $N e^{-M^2 n\varepsilon_n^2/4} \le e^{(C_1 - M^2/4)n\varepsilon_n^2}$，且对一切 $p\in E_n$ 第二类错误 $\mathbb{E}_{P^n}[1-\phi_n] \le e^{-M^2 n\varepsilon_n^2/4}$。取 $M > 2\sqrt{\max(C_1, C+2)}$，在 $\mathcal{A}_n$ 上做检验分裂并取期望即得 (18.19)。 $\blacksquare$

当先验选为函数空间上的中心化高斯过程时，GGV 定理的三大抽象条件（度量熵、筛集补集与小邻域先验质量）可由单一解析对象——与卷十第 6 章再生核 Hilbert 空间（RKHS）紧密相连的**集中函数**——一次性完全刻画。

> [!IMPORTANT] 命题 18.17（高斯过程先验与 RKHS 集中函数收缩率）
> 设 $W$ 为可分 Banach 空间 $(\mathbb{B}, \|\cdot\|)$（如 $C([0,1]^d)$ 配上确界范数）中的中心化 Borel 高斯随机元，其关联的再生核 Hilbert 空间（卷十第 6 章）为 $(\mathbb{H}, \|\cdot\|_{\mathbb{H}})$。对目标函数 $w_0 \in \overline{\mathbb{H}}$ 与 $\varepsilon > 0$，定义**集中函数**（concentration function）：
>
> $$
> \varphi_{w_0}(\varepsilon) \coloneqq \inf_{h\in\mathbb{H}:\,\|h - w_0\| < \varepsilon} \frac{1}{2}\|h\|_{\mathbb{H}}^2 - \ln{\mathbb{P}}(\|W\| < \varepsilon). \tag{18.20}
> $$
>
>
> 1. **移位小球概率双侧控制**：对一切 $\varepsilon > 0$，成立
>
> $$
> \exp\bigl(-\varphi_{w_0}(\varepsilon / 2)\bigr) \le {\mathbb{P}}\bigl(\|W - w_0\| < \varepsilon\bigr) \le \exp\bigl(-\varphi_{w_0}(\varepsilon)\bigr).
> $$
> 2. **收缩率判据**：在紧域上取上确界范数。对指数族密度模型 $p_w(x) \propto e^{w(x)}$ 或固定设计、独立同方差高斯噪声回归中，若 $\varepsilon_n \to 0$ 满足 $n\varepsilon_n^2\to\infty$ 且 $\varphi_{w_0}(\varepsilon_n) \le n\varepsilon_n^2$，则由 Borell 高斯等周不等式（第 4 章的无穷维推广）可构造筛集 $B_n = M_n \mathbb{H}_1 + \varepsilon_n \mathbb{B}_1$ 在常数倍尺度下满足 GGV 定理或其独立非同分布推广的三项条件，从而后验分别在 Hellinger 距离或设计点的经验均方根距离下以速率 $\varepsilon_n$ 收缩。特别地，对 $[0,1]^d$ 上的 Matérn-$\alpha$ 高斯过程先验与 $w_0\in C^\beta([0,1]^d)$，集中函数导出的收缩率为
>
> $$
> \varepsilon_n \asymp n^{-\min(\alpha,\beta) / (2\alpha + d)},
> $$
>
>   当且仅当先验光滑度与真函数匹配（$\alpha = \beta$）时达到第 6 章的非参数极小极大最优速率 $n^{-\beta/(2\beta+d)}$。

**(1) 的完整证明与 (2) 的筛集构造要点.** 先证下界：任取 $h\in\mathbb{H}$ 满足 $\|h - w_0\| < \varepsilon/2$。由三角不等式，$\{\|W - h\| < \varepsilon/2\} \subseteq \{\|W - w_0\| < \varepsilon\}$。由 Cameron–Martin 测度平移定理（第 3 章 Girsanov 定理的高斯过程形式），$W + h$ 关于 $W$ 绝对连续，Radon–Nikodym 导数为 $\exp(\langle h, W\rangle_{\mathbb{H}} - \frac{1}{2}\|h\|_{\mathbb{H}}^2)$，这里 $\langle h,W\rangle_{\mathbb H}$ 表示 Cameron–Martin 公式中的高斯线性泛函，并不要求 $W\in\mathbb H$。利用 $W \stackrel{d}{=} -W$ 的对称性与 $\cosh u \ge 1$ 得

$$
\begin{aligned}
{\mathbb{P}}(\|W - h\| < \varepsilon/2)
  &= e^{-\frac{1}{2}\|h\|_{\mathbb{H}}^2}\mathbb{E}\bigl[\mathbf{1}_{\{\|W\|<\varepsilon/2\}} e^{\langle h, W\rangle_{\mathbb{H}}}\bigr] \\
  &= e^{-\frac{1}{2}\|h\|_{\mathbb{H}}^2}\mathbb{E}\bigl[\mathbf{1}_{\{\|W\|<\varepsilon/2\}} \cosh(\langle h, W\rangle_{\mathbb{H}})\bigr] \\
  &\ge e^{-\frac{1}{2}\|h\|_{\mathbb{H}}^2}{\mathbb{P}}(\|W\| < \varepsilon/2).
\end{aligned}
$$

对所有 $\|h - w_0\| < \varepsilon/2$ 取上确界即得下界 $\exp(-\varphi_{w_0}(\varepsilon/2))$；对上界，设 $r$ 为 $\|h-w_0\|<\varepsilon$ 的 $h\in\mathbb H$ 的 Hilbert 范数下确界。对 $0<s<r$，分离 $s\mathbb H_1$ 与开球 $D=\{w:\|w-w_0\|<\varepsilon\}$，可取连续线性泛函 $L$ 使 $\operatorname{Var} L(W)=1$ 且 $\inf_D L\ge s$。对高斯律以 $e^{s L(W)-s^2/2}$ 作指数倾斜，所得为均值平移的高斯律。由 Anderson 不等式，${\mathbb{P}}(W\in D)\le e^{-s^2/2}{\mathbb{P}}(\|W\|<\varepsilon)$，令 $s\uparrow r$ 即得上界（$r=0$ 时直接用 Anderson 不等式）。

对 (2)，Borell 不等式给出 ${\mathbb{P}}(W\notin B_n) \le 1 - \Phi(\alpha_n + M_n)$，其中 $\Phi(\alpha_n)={\mathbb{P}}(\|W\|<\varepsilon_n)$。取 $M_n$ 为 $\sqrt n\varepsilon_n$ 的充分大常数倍即可压低筛集外的先验质量。在 $M_n\mathbb H_1$ 中取间距大于 $2\varepsilon_n$ 的极大点集，各中心的 $\varepsilon_n$ 球互不相交，且由移位下界每个球的概率至少为 $\exp(-M_n^2/2-\varphi_0(\varepsilon_n))$。因此点数的对数为 $O(n\varepsilon_n^2)$，相应的 $3\varepsilon_n$ 球覆盖 $B_n$。 $\blacksquare$

> [!WARNING] 无限维 Bernstein–von Mises（BvM）定理失效与可信球覆盖崩塌
> 第 5 章指出，在有限维正则模型中后验以总变差距离逼近以 MLE 为中心的高斯分布，贝叶斯可信集同时构成渐近有效频率置信集。然而在无限维 Hilbert 空间（如高斯序列模型 $Y_k = \theta_k + n^{-1/2}Z_k,\, k\ge 1$）中，这一渐近等价性会根本失效：
>
> 1. **无紧极限障碍**：标准高斯白噪声 $(Z_k)_{k\ge 1}$ 几乎必然不落入 $\ell^2$，故在 $L^2$ 范数下既无紧的 MLE 极限分布，也不存在强 $L^2$-BvM 定理。
> 2. **可信集频率覆盖率归零**：设独立高斯先验 $\theta_k \sim \mathcal{N}(0, \tau_k^2)$（$\tau_k = k^{-1/2-\alpha}$），真值 $\theta_0$ 属于 Sobolev 椭球 $\sum_k k^{2\beta}\theta_{0,k}^2 \le R^2$。后验均值为压缩估计 $\widehat\theta_k = \frac{n\tau_k^2}{1+n\tau_k^2}Y_k$，产生高频收缩偏倚 $b_k = -\frac{\theta_{0,k}}{1+n\tau_k^2}$。平方偏倚阶为 $O(n^{-2\min(\beta,\,2\alpha+1)/(2\alpha+1)})$，而后验半径平方阶为 $\sum_k \frac{\tau_k^2}{1+n\tau_k^2} \asymp n^{-2\alpha/(2\alpha+1)}$。该偏倚上界本身不能推出欠覆盖。例如当 $\theta_0=0$ 时偏倚为零。若 $\alpha>\beta>0$，取 $\theta_{0,k}=c\,k^{-1/2-\beta}/\ln(k+1)$，令 $c>0$ 充分小即可满足椭球约束。对 $k\ge m=\lceil n^{1/(2\alpha+1)}\rceil$ 有 $|b_k|\ge |\theta_{0,k}|/2$，故平方偏倚至少为常数倍的 $m^{-2\beta}/\ln^2 m$，严格主导后验半径平方。后验均值的抽样方差之和不超过后验方差之和，因此这个例子中名义 $95\%$ 的 $L^2$-可信球的频率覆盖概率趋于 $0$。

## 18.4 数值实验：右删失生存推断与 DPMM 塌缩 Gibbs 采样

本节给出两段完全自包含的 Python 数值实验（固定随机种子，纯 NumPy/SciPy）：第一段在两样本独立右删失比例风险数据上实现 Kaplan–Meier 曲线、Greenwood 标准误与对数-对数 $95\%$ 置信区间、两样本 Log-rank 检验以及 Cox 偏似然 Newton–Raphson 求解器；第二段基于 (18.16) 与例 18.11 实现正态–正态共轭 DPMM 塌缩 Gibbs 采样器，在不预设簇数的前提下由数据自动推断出 $3$ 个真实主簇。

### 右删失 KM/Greenwood/Log-rank/Cox 求解器与 DPMM 塌缩 Gibbs 采样

```python
import numpy as np
from scipy.stats import chi2

rng = np.random.default_rng(1801)

# 1. 生成两样本独立右删失比例风险生存数据
n0, n1 = 400, 400
beta_true = 0.65
x = np.concatenate([np.zeros(n0), np.ones(n1)])
h_rate = 0.5 * np.exp(beta_true * x)
T_true = rng.exponential(scale=1.0 / h_rate)
C_cens = rng.exponential(scale=1.0 / 0.35, size=n0 + n1)
Y_obs = np.minimum(T_true, C_cens)
delta = (T_true <= C_cens).astype(int)

# 2. Kaplan-Meier 曲线与 Greenwood 标准误
def km_greenwood(time, event):
    ut = np.sort(np.unique(time[event == 1]))
    s_hat = np.empty(len(ut))
    var_s = np.empty(len(ut))
    s_cur, g_sum = 1.0, 0.0
    for k, t in enumerate(ut):
        n_risk = int(np.sum(time >= t))
        d_ev = int(np.sum((time == t) & (event == 1)))
        s_cur *= (1.0 - d_ev / n_risk)
        if n_risk > d_ev:
            g_sum += d_ev / (n_risk * (n_risk - d_ev))
        s_hat[k] = s_cur
        var_s[k] = (s_cur ** 2) * g_sum
    return ut, s_hat, np.sqrt(var_s)

t0, s0, se0 = km_greenwood(Y_obs[x == 0], delta[x == 0])
t1, s1, se1 = km_greenwood(Y_obs[x == 1], delta[x == 1])
i0 = np.searchsorted(t0, 1.0, side="right") - 1
i1 = np.searchsorted(t1, 1.0, side="right") - 1
s0_tr = float(np.exp(-0.5))
s1_tr = float(np.exp(-0.5 * np.exp(beta_true)))
# 对数-对数变换构造严格落于 (0,1) 的 0.95 置信区间
g0 = np.log(-np.log(s0[i0]))
se_g0 = se0[i0] / (s0[i0] * abs(np.log(s0[i0])))
ci_lo = float(np.exp(-np.exp(g0 + 1.96 * se_g0)))
ci_hi = float(np.exp(-np.exp(g0 - 1.96 * se_g0)))
assert ci_lo <= s0_tr <= ci_hi
assert abs(s0[i0] - s0_tr) < 0.06
assert abs(s1[i1] - s1_tr) < 0.06

# 3. 两样本 Log-rank 检验
ev_t = np.sort(np.unique(Y_obs[delta == 1]))
U_lr, V_lr = 0.0, 0.0
for t in ev_t:
    r0 = np.sum((Y_obs >= t) & (x == 0))
    r1 = np.sum((Y_obs >= t) & (x == 1))
    rt = r0 + r1
    d1 = np.sum((Y_obs == t) & (delta == 1) & (x == 1))
    dt = np.sum((Y_obs == t) & (delta == 1))
    if rt > 1:
        U_lr += d1 - dt * (r1 / rt)
        V_lr += (r0 * r1 * dt * (rt - dt)
                 / (rt ** 2 * (rt - 1.0)))
stat_lr = float((U_lr ** 2) / V_lr)
pval_lr = float(chi2.sf(stat_lr, df=1))
assert stat_lr > 20.0 and pval_lr < 1e-5

# 4. Cox 偏似然 Newton-Raphson 求解器 (连续时刻无结值)
order = np.argsort(-Y_obs)
ys, ds, xs = Y_obs[order], delta[order], x[order]
beta = 0.0
for _ in range(15):
    w = np.exp(beta * xs)
    s0c = np.cumsum(w)
    s1c = np.cumsum(w * xs)
    s2c = np.cumsum(w * xs * xs)
    ev = ds == 1
    mu = s1c[ev] / s0c[ev]
    var = s2c[ev] / s0c[ev] - mu ** 2
    grad = float(np.sum(xs[ev] - mu))
    info = float(np.sum(var))
    step = grad / info
    beta += step
    if abs(step) < 1e-10:
        break
se_b = float(1.0 / np.sqrt(info))
assert abs(beta - beta_true) < 2.5 * se_b
print(f"cens_rate={1.0 - delta.mean():.3f}")
print(f"KM(1.0) g0={s0[i0]:.3f} [{ci_lo:.3f},{ci_hi:.3f}] "
      f"(true={s0_tr:.3f})")
print(f"KM(1.0) g1={s1[i1]:.3f} (true={s1_tr:.3f})")
print(f"LogRank: chi2={stat_lr:.2f} p={pval_lr:.2e}")
print(f"Cox: beta={beta:.3f}+-{se_b:.3f} (true={beta_true:.2f})")
```

```python
import numpy as np

rng = np.random.default_rng(1802)

# 由 3 个分离高斯簇生成 150 个一维观测 (真实簇数未知)
means_true = (-4.0, 0.0, 4.5)
y = np.concatenate([
    rng.normal(m, 0.7, size=50) for m in means_true
])
n = len(y)

# 共轭正态-正态 DPMM 塌缩 Gibbs 采样器 (基于 CRP)
alpha = 0.5
mu0, tau0, sig = 0.0, 5.0, 0.7
tau0_sq, sig_sq = tau0 ** 2, sig ** 2

z = np.zeros(n, dtype=int)
counts = {0: n}
sums = {0: float(np.sum(y))}
next_id = 1

def log_pred(yi, cnt, s_val):
    prec = 1.0 / tau0_sq + cnt / sig_sq
    v_post = 1.0 / prec
    m_post = v_post * (mu0 / tau0_sq + s_val / sig_sq)
    v_tot = v_post + sig_sq
    return -0.5 * (np.log(2.0 * np.pi * v_tot)
                   + (yi - m_post) ** 2 / v_tot)

k_trace, maj_trace = [], []
for it in range(120):
    for i in range(n):
        c_old = z[i]
        counts[c_old] -= 1
        sums[c_old] -= y[i]
        if counts[c_old] == 0:
            del counts[c_old]
            del sums[c_old]
        c_list = list(counts.keys())
        log_w = np.empty(len(c_list) + 1)
        for j, c in enumerate(c_list):
            log_w[j] = (np.log(counts[c])
                        + log_pred(y[i], counts[c], sums[c]))
        log_w[-1] = np.log(alpha) + log_pred(y[i], 0, 0.0)
        log_w -= np.max(log_w)
        probs = np.exp(log_w)
        probs /= np.sum(probs)
        ch = int(rng.choice(len(log_w), p=probs))
        if ch == len(c_list):
            c_new = next_id
            next_id += 1
            counts[c_new] = 1
            sums[c_new] = float(y[i])
        else:
            c_new = c_list[ch]
            counts[c_new] += 1
            sums[c_new] += float(y[i])
        z[i] = c_new
    if it >= 40:
        k_trace.append(len(counts))
        maj_trace.append(
            sum(1 for c in counts.values() if c >= 10)
        )

major = sorted(
    [(float(sums[c] / counts[c]), counts[c])
     for c in counts if counts[c] >= 10]
)
k_mean = float(np.mean(k_trace))
maj_mean = float(np.mean(maj_trace))
assert len(major) == 3 and 2.8 <= maj_mean <= 3.6
for (m_hat, cnt), m_tr in zip(major, means_true):
    assert abs(m_hat - m_tr) < 0.15 and 45 <= cnt <= 55
print(f"DPMM: mean_K={k_mean:.2f}, major_K={maj_mean:.2f}")
print("clusters:", [(round(m, 2), c) for m, c in major])
```

**实际运行输出与解读**：

```text
cens_rate=0.364
KM(1.0) g0=0.612 [0.557,0.662] (true=0.607)
KM(1.0) g1=0.384 (true=0.384)
LogRank: chi2=48.58 p=3.18e-12
Cox: beta=0.623+-0.091 (true=0.65)
DPMM: mean_K=4.28, major_K=3.29
clusters: [(-3.97, 50), (0.01, 49), (4.49, 49)]
```

两组实验定量印证了本章核心理论：(1) 在 $36.4\%$ 独立右删失下，对照组与处理组 $t=1.0$ 处的 KM 生存估计 $0.612$、$0.384$ 紧贴真值 $0.607$、$0.384$，Greenwood 对数-对数 $95\%$ 区间 $[0.557, 0.662]$ 精确覆盖真值；Log-rank 检验高度拒绝同风险零假设（$\chi^2=48.58,\, p=3.18\times 10^{-12}$），Cox 偏似然 Newton 求解器迅速收敛至 $\widehat\beta=0.623\pm 0.091$，与真值 $0.65$ 在 $0.3$ 个标准误内吻合。(2) DPMM 塌缩 Gibbs 采样器从单一初始簇出发，在 $120$ 轮迭代后自发识别出 $3$ 个主簇 $(-3.97, 50)$、$(0.01, 49)$、$(4.49, 49)$，几乎无偏还原真实中心 $(-4.0, 0.0, 4.5)$ 并覆盖 $148/150$ 个观测；同时总活跃簇均值 $4.28$ 略高于 $3$，正反映出 Dirichlet 过程尾部持续生成零星单点微簇的对数增长特征。

> [!NOTE] 多维视角与跨卷贯通：鞅微积分、随机划分与无穷维统计几何
> 本章的两条主线在全书概率统计与计算数学架构中交汇出四条清晰接口：
>
> 1. **随机分析与点过程接口**：计数过程补偿子 $A(t)=\int_0^t Y h\,\mathrm{d} s$ 直接调用第 2 章 Doob–Meyer 分解，而 Gamma 完全随机测度则源自第 9–10 章的 Lévy–Itô 跳跃测度与 Poisson 点过程构造；
> 2. **可交换组合与随机树接口**：Blackwell–MacQueen 抽样诱导的中餐馆过程与 Pitman–Yor 两参数划分直接衔接第 8 章 Kingman 合并过程的 Ewens 抽样公式，将群体遗传学中的等位基因谱与现代贝叶斯聚类合为一体；
> 3. **因果推断接口**：生存分析中的独立删失假设与风险比内生选择偏倚（碰撞节点效应）直接呼应第 15 章 DAG 识别理论与逆概率加权（IPCW），为动态时间依赖处理下的结构因果模型提供数学底座；
> 4. **极小极大理论与计算数学接口**：GGV 定理中的 Hellinger 度量熵条件与第 6 章非参数极小极大下界互为镜像，高斯过程 RKHS 集中函数直接调用卷十第 6 章核空间与本卷第 4 章高斯等周不等式，而塌缩 Gibbs 采样与无限维后验算法则由卷十第 15 章 MCMC 与变分推断工具承接。

## 本章习题

1. **18.1** **[基础]**  设样本 $T_1,\dots,T_n$ 完全无右删失（所有 $\Delta_i = 1$），允许存在并列结值（ties），互异观测时刻记为 $t_1 < \cdots < t_m$，各时刻发生事件数为 $d_j$、风险集规模为 $n_j$。证明：(1) Kaplan–Meier 乘积限估计 (18.4) 精确退化为经验生存函数 $\widehat{S}_n(t) = 1 - \widehat{F}_n(t) = \frac{1}{n}\sum_{i=1}^n \mathbf{1}_{\{T_i > t\}}$；(2) Greenwood 方差公式 (18.6) 亦经望远镜相消精确退化为二项抽样方差估计 $\widehat{S}_n(t)\bigl(1 - \widehat{S}_n(t)\bigr)/n$。
2. **18.2** **[基础]**  设 $P\sim\mathrm{DP}(\alpha, G_0)$（基测度 $G_0$ 无原子），$X_1,\dots,X_n \mid P \stackrel{\mathrm{i.i.d.}}{\sim} P$，记前 $n$ 个观测中出现的互异取值个数为 $K_n$。利用 Blackwell–MacQueen 预测律 (18.15) 写出 $K_n = \sum_{i=1}^n \xi_i$ 的独立 Bernoulli 分解，计算精确期望 $\mathbb{E}[K_n] = \sum_{i=1}^n \frac{\alpha}{\alpha+i-1}$ 与方差 $\operatorname{Var}(K_n) = \sum_{i=1}^n \frac{\alpha(i-1)}{(\alpha+i-1)^2}$，并证明 $\mathbb{E}[K_n] = \alpha\ln n + O(1)$ 及 $K_n / \ln n \xrightarrow{{\mathbb{P}}} \alpha$。
3. **18.3** **[进阶]**  设 $P\sim\mathrm{DP}(\alpha, G_0)$，$X_1,\dots,X_n \mid P \stackrel{\mathrm{i.i.d.}}{\sim} P$。由定理 18.8 与 (18.12) 证明：(1) 对任意可测集 $A\in\mathcal{B}$，后验均值 $\mathbb{E}[P(A)\mid X_{1:n}]$ 为先验 $G_0(A)$ 与经验测度 ${\mathbb{P}}_n(A)$ 的精确凸组合，并给出后验方差 $\operatorname{Var}(P(A)\mid X_{1:n})$ 的显式公式；(2) 若观测实际来自真概率测度 $P_0$（$\operatorname{supp}(P_0)\subseteq\operatorname{supp}(G_0)$），证明在后验分布下均方误差满足 $\mathbb{E}_{P_0^n}\bigl[\mathbb{E}[(P(A)-P_0(A))^2 \mid X_{1:n}]\bigr] = O(n^{-1})$，从而 $\Pi_n(\{|P(A)-P_0(A)| > \varepsilon\}\mid X_{1:n}) \xrightarrow{{\mathbb{P}}} 0$。
4. **18.4** **[进阶]**  针对连续累加风险函数 $H(t)$（$S(t)=e^{-H(t)} > 0$）与独立右删失样本，利用 Stieltjes 分部积分直接推导 Duhamel 鞅积分恒等式 (18.5)，进而求出过程 $Z_n(t) \coloneqq \widehat{S}_{\mathrm{KM}}(t\wedge\tau_n)/S(t\wedge\tau_n) - 1$ 的精确可预测二次变差 $\langle Z_n\rangle(t)$；结合离散步长下的二项方差增量解释 Greenwood 公式 (18.6) 中权重因子 $d_j / [n_j(n_j - d_j)]$ 的统计含义。
5. **18.5** **[挑战]**  （GGV 后验收缩率定理核心定量步骤）设 $X_1,\dots,X_n \stackrel{\mathrm{i.i.d.}}{\sim} P_0$（密度 $p_0$），$B_n \coloneqq B_{\mathrm{KL}}(p_0, \varepsilon_n)$ 满足 $\Pi(B_n)\ge e^{-C n\varepsilon_n^2}$（$n\varepsilon_n^2\to\infty$）。(1) 利用 Jensen 不等式与 Chebyshev 不等式证明：对任意 $K > 0$，贝叶斯分母 $D_n = \int_{\mathcal{P}}\prod_{i=1}^n \frac{p(X_i)}{p_0(X_i)}\,\mathrm{d}\Pi(p)$ 满足

$$
{\mathbb{P}}_{P_0^n}\!\left(D_n \le \Pi(B_n)\,e^{-(1+K)n\varepsilon_n^2}\right) \le \frac{1}{K^2 n\varepsilon_n^2};
$$

  (2) 进一步设筛集 $\mathcal{P}_n$ 满足 $\ln N(\varepsilon_n/2, \mathcal{P}_n, d_H) \le C_1 n\varepsilon_n^2$ 与 $\Pi(\mathcal{P}_n^c) \le e^{-(C+3)n\varepsilon_n^2}$，取 $K=1$ 并结合引理 18.15 构造覆盖检验 $\phi_n$，给出显式常数 $M(C, C_1)$ 并导出 $\mathbb{E}_{P_0^n}\bigl[\Pi_n(d_H(p,p_0) > M\varepsilon_n \mid X_{1:n})\bigr]$ 的非渐近上界（证其趋于 $0$）。
6. **18.6** **[编程]**  编写自包含 Python 程序，在违背比例风险假设的右删失数据上比较 KM 曲线与 Cox 模型的预测误差，考察早晚期效应抵消对 Log-rank 统计量的影响：设对照组（$X=0$，$n_0=800$）失效时间服从指数分布 $\mathrm{Exp}(1)$（$h_0(t)\equiv 1$），处理组（$X=1$，$n_1=800$）服从 Weibull 分布（形状 $k=2.5$、尺度 $\lambda=1.2$，风险 $h_1(t)=(k/\lambda)(t/\lambda)^{k-1}$ 与 $h_0(t)$ 在 $t^* = \lambda(\lambda/k)^{1/(k-1)}$ 处交叉），独立右删失 $C\sim\mathrm{Exp}(0.3)$。分别计算两组 KM 曲线、Cox 偏似然系数 $\widehat\beta$ 与 Breslow 基准累加风险给出的生存预测 $\widehat{S}_{\mathrm{Cox}}(t\mid X=1) = \exp(-\widehat{H}_0(t) e^{\widehat\beta})$，在交叉前后时刻 $t=0.4$ 与 $t=1.6$ 对比 KM 与 Cox 预测相对真值 $S_1(t)=\exp(-(t/\lambda)^k)$ 的误差，并对比全程 Log-rank 检验与截断至 $t\le t^*$ 早期 Log-rank 检验的统计量与 $p$-值。
