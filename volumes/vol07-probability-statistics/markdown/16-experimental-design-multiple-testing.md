# 第 16 章 实验设计、自适应推断与多重假设检验（FDR）

> [!TIP] 有限样本预算下的发现率控制、序贯有效性与无分布预测
> 经典渐近统计通常假设样本量预先固定、待检假设仅有一条且参数模型设定无误。然而现代科学实验与大规模数据筛选面临三重结构性约束：(1) 实验预算有限，如何在随机化分配与观测点选取上压低估计方差、避免模型偏倚；(2) 同时检验成千上万个相关假设时，单次检验的 $5\%$ 显著性水平将催生大量虚假发现；(3) 实际试验常按数据流持续监测（可选窥探）或在异方差、重尾噪声下输出预测区间，固定样本 $p$-值与正态误差假设均会失效。本章沿三条脉络建立有限样本精确理论：
>
> 1. **随机化与最优实验设计**：在 Neyman 有限总体潜在结果框架下推导完全随机化与分层区组设计的精确方差与保守估计，并借凸对偶证明 Kiefer–Wolfowitz 一般等价定理；
> 2. **多重假设检验与 Knockoff 筛选**：系统覆盖 FWER（Bonferroni、Holm、Simes）、FDR（Benjamini–Hochberg 倒向停时鞅、Benjamini–Yekutieli 任意相依修正与 Storey 自适应过程）以及 Barber–Candès Knockoff 超鞅精确控制；
> 3. **随时有效推断与无分布预测**：由 Ville 极大不等式将 e-值与非负超鞅转化为随时有效置信序列、e-BH 与在线 LORD 过程，并以可交换性建立分裂保形预测的精确覆盖上下界。

## 16.1 随机化实验与最优实验设计

与第 15 章在观测数据中依赖未观测混杂假设不同，随机对照实验通过人为控制处理分配机制，在设计层面强制实现处理分配与潜在结果之间的独立性。本节先考察不依赖超总体抽样假设的有限总体随机化推断，再研究线性回归模型下最优观测点配置的凸优化理论。

> [!NOTE] 定义 16.1（有限总体潜在结果与完全/分层随机化设计）
> 设有限总体含 $N$ 个个体 $i=1,\dots,N$，每个个体在实验前即具有确定的潜在结果对 $(Y_i(1), Y_i(0))\in{\mathbb{R}}^2$ 与个体处理效应 $\tau_i \coloneqq Y_i(1)-Y_i(0)$。记有限总体平均处理效应与各潜在结果有限总体方差为
>
> $$
> \tau \coloneqq \bar{Y}(1)-\bar{Y}(0)
>   = \frac{1}{N}\sum_{i=1}^N \tau_i,
>   \qquad
>   S_a^2 \coloneqq \frac{1}{N-1}\sum_{i=1}^N \bigl(Y_i(a)-\bar{Y}(a)\bigr)^2,
> $$
>
> 以及效应异质性方差 $S_\tau^2 \coloneqq \frac{1}{N-1}\sum_{i=1}^N(\tau_i-\tau)^2$（$a\in\{0,1\}$）。记二元处理分配向量 $W=(W_1,\dots,W_N)\in\{0,1\}^N$，在一致性假设下仅观测到 $Y_i = W_i Y_i(1) + (1-W_i) Y_i(0)$。
>
> 1. ****完全随机化实验**（completely randomized experiment, CRE）**：给定整数 $N_1\ge 2$ 与 $N_0 \coloneqq N - N_1 \ge 2$，$W$ 在集合 $\{w\in\{0,1\}^N : \sum_{i=1}^N w_i = N_1\}$ 上均匀分布。由此边缘可交换性 $Y_i(a)\perp W_i$ 严格成立（注意当存在非零效应时，观测结果 $Y_i$ 并不独立于 $W_i$）。
> 2. ****分层/区组随机化设计**（stratified / block randomized design）**：按处理前协变量将总体划分为 $H$ 个互不相交的区组 $\{1,\dots,N\} = \bigsqcup_{h=1}^H \mathcal{S}_h$（$N_h \coloneqq |\mathcal{S}_h|$），在各层 $\mathcal{S}_h$ 内相互独立地执行处理组规模为 $N_{h,1}\ge 2$、对照组规模为 $N_{h,0}\coloneqq N_h - N_{h,1}\ge 2$ 的 CRE。层内满足条件可交换性 $Y_i(a)\perp W_i \mid i\in\mathcal{S}_h$。

在 CRE 中，观测均值差 $\widehat{\tau} \coloneqq \widehat{Y}_1 - \widehat{Y}_0$（其中 $\widehat{Y}_1 \coloneqq \frac{1}{N_1}\sum_{i=1}^N W_i Y_i$，$\widehat{Y}_0 \coloneqq \frac{1}{N_0}\sum_{i=1}^N (1-W_i) Y_i$）与组内样本方差

$$
s_1^2 \coloneqq \frac{1}{N_1-1}\sum_{W_i=1}(Y_i-\widehat{Y}_1)^2,
  \qquad
  s_0^2 \coloneqq \frac{1}{N_0-1}\sum_{W_i=0}(Y_i-\widehat{Y}_0)^2
$$

的随机性完全来自处理分配 $W$。下面的 Neyman 定理给出有限总体精确方差及其保守估计，并精确量化分层区组带来的方差缩减。

> [!IMPORTANT] 定理 16.2（Neyman 有限总体方差公式、保守估计与分层降方差）
> 1. **CRE 无偏性与精确方差**：在完全随机化设计下，$\mathbb{E}[\widehat{\tau}] = \tau$，且
>
> $$
> \operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau})
>     = \frac{S_1^2}{N_1} + \frac{S_0^2}{N_0} - \frac{S_\tau^2}{N}. \tag{16.1}
> $$
> 2. **Neyman 保守方差估计**：统计量 $\widehat{V}_{\mathrm{N}} \coloneqq \frac{s_1^2}{N_1} + \frac{s_0^2}{N_0}$ 满足
>
> $$
> \mathbb{E}[\widehat{V}_{\mathrm{N}}]
>     = \frac{S_1^2}{N_1} + \frac{S_0^2}{N_0}
>     = \operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau}) + \frac{S_\tau^2}{N}
>     \ge \operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau}),
> $$
>
>   等号成立当且仅当个体处理效应为常数（$\tau_1 = \cdots = \tau_N = \tau$）。由于同一个体的 $Y_i(1)$ 与 $Y_i(0)$ 无法同时观测，通常不能从观测数据中直接求得 $S_\tau^2$。Neyman 估计相当于在方差公式中用下界 $0$ 代替 $S_\tau^2$。
> 3. **等比例分层随机化的精确方差分解**：设各层采用相同处理比例 $p \coloneqq N_{h,1}/N_h \in (0,1)$（故 $N_1 = pN$，$N_0 = (1-p)N$），定义标准化分层估计量 $\widehat{\tau}_{\mathrm{strat}} \coloneqq \sum_{h=1}^H \frac{N_h}{N}\widehat{\tau}_h$ 与复合潜在结果 $u_i \coloneqq \frac{Y_i(1)}{p} + \frac{Y_i(0)}{1-p}$。记全局均值 $\bar{u}$、层均值 $\bar{u}_h$ 与层内方差 $S_{u,h}^2 \coloneqq \frac{1}{N_h-1}\sum_{i\in\mathcal{S}_h}(u_i-\bar{u}_h)^2$，则 $\mathbb{E}[\widehat{\tau}_{\mathrm{strat}}] = \tau$，且
>
> $$
> \begin{aligned}
>     &\operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau}) - \operatorname{Var}_{\mathrm{strat}}(\widehat{\tau}_{\mathrm{strat}}) \\
>     &= \frac{p(1-p)}{N(N-1)}\left[
>       \sum_{h=1}^H N_h (\bar{u}_h - \bar{u})^2
>       - \sum_{h=1}^H \left(1 - \frac{N_h}{N}\right) S_{u,h}^2
>     \right].
>   \end{aligned} \tag{16.2}
> $$

**证明.** (1) 因 $\mathbb{E}[W_i] = N_1/N$，直接取期望立得 $\mathbb{E}[\widehat{\tau}] = \tau$。将 $\widehat{\tau}$ 改写为关于 $W$ 的线性函数：

$$
\widehat{\tau}
  = -\frac{1}{N_0}\sum_{i=1}^N Y_i(0)
    + \sum_{i=1}^N W_i a_i,
  \qquad
  a_i \coloneqq \frac{Y_i(1)}{N_1} + \frac{Y_i(0)}{N_0}.
$$

在 CRE 下，令 $p = N_1/N$，对任意 $i$ 有 $\operatorname{Var}(W_i) = p(1-p)$；由 $\operatorname{Var}(\sum_{i=1}^N W_i)=0$ 与对称性知，对任意 $i\neq j$ 有 $\operatorname{Cov}(W_i, W_j) = -\frac{p(1-p)}{N-1}$。因此对任意常数序列 $(a_i)$ 成立

$$
\begin{aligned}
\operatorname{Var}\!\left(\sum_{i=1}^N W_i a_i\right)
  &= p(1-p)\left[\sum_{i=1}^N a_i^2 - \frac{1}{N-1}\sum_{i\neq j} a_i a_j\right] \\
  &= \frac{N p(1-p)}{N-1}\sum_{i=1}^N (a_i - \bar{a})^2
   = \frac{N_1 N_0}{N} S_a^2.
\end{aligned}
$$

记有限总体协方差 $S_{10} \coloneqq \frac{1}{N-1}\sum_{i=1}^N (Y_i(1)-\bar{Y}(1))(Y_i(0)-\bar{Y}(0))$，展开 $S_a^2$ 并利用恒等式 $2 S_{10} = S_1^2 + S_0^2 - S_\tau^2$：

$$
\begin{aligned}
\operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau})
  &= \frac{N_1 N_0}{N}\left(\frac{S_1^2}{N_1^2} + \frac{S_0^2}{N_0^2} + \frac{2 S_{10}}{N_1 N_0}\right) \\
  &= \frac{N_0}{N N_1} S_1^2 + \frac{N_1}{N N_0} S_0^2 + \frac{S_1^2 + S_0^2 - S_\tau^2}{N}
   = \frac{S_1^2}{N_1} + \frac{S_0^2}{N_0} - \frac{S_\tau^2}{N}.
\end{aligned}
$$

(2) 观测样本 $\{Y_i : W_i = 1\}$ 是从 $\{Y_1(1),\dots,Y_N(1)\}$ 中不放回抽取的容量为 $N_1$ 的简单随机样本。利用恒等式 $s_1^2 = \frac{1}{2 N_1(N_1-1)}\sum_{i\neq j} W_i W_j (Y_i(1)-Y_j(1))^2$ 与 $\mathbb{E}[W_i W_j] = \frac{N_1(N_1-1)}{N(N-1)}$（$i\neq j$），即得 $\mathbb{E}[s_1^2] = S_1^2$。同理 $\mathbb{E}[s_0^2] = S_0^2$，代入 $\widehat{V}_{\mathrm{N}}$ 即证保守性。

(3) 注意 $a_i = u_i / N$，由 (1) 的证明立得 $\operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau}) = \frac{p(1-p)}{N(N-1)}\sum_{i=1}^N (u_i-\bar{u})^2$。在等比例分层设计下，各层相互独立且每层满足 $\operatorname{Var}(\widehat{\tau}_h) = \frac{p(1-p)}{N_h(N_h-1)}\sum_{i\in\mathcal{S}_h}(u_i-\bar{u}_h)^2 = \frac{p(1-p)}{N_h} S_{u,h}^2$，从而

$$
\operatorname{Var}_{\mathrm{strat}}(\widehat{\tau}_{\mathrm{strat}})
  = \sum_{h=1}^H \frac{N_h^2}{N^2}\operatorname{Var}(\widehat{\tau}_h)
  = \frac{p(1-p)}{N^2}\sum_{h=1}^H N_h S_{u,h}^2.
$$

利用方差分析总平方和分解 $\sum_{i=1}^N (u_i-\bar{u})^2 = \sum_{h=1}^H (N_h-1) S_{u,h}^2 + \sum_{h=1}^H N_h(\bar{u}_h-\bar{u})^2$，整理 $\operatorname{Var}_{\mathrm{CRE}}(\widehat{\tau}) - \operatorname{Var}_{\mathrm{strat}}(\widehat{\tau}_{\mathrm{strat}})$ 中 $S_{u,h}^2$ 的系数：

$$
\frac{N_h-1}{N(N-1)} - \frac{N_h}{N^2}
  = -\frac{N - N_h}{N^2(N-1)}
  = -\frac{1 - N_h/N}{N(N-1)},
$$

即得精确分解式 (16.2)。 $\blacksquare$

式 (16.2) 揭示了分层区组的精确权衡：第一项组间平方和在协变量具预测力时为 $O(N)$，除以 $N(N-1)$ 贡献 $O(1/N)$ 的显著降方差收益；第二项为 $O(H/N^2)$ 的有限总体自由度修正，若盲目按与结果无关的噪声变量过度分层（$\bar{u}_h \approx \bar{u}$），分层反而会略微增大方差。

接下来考虑参数回归中的**最优实验设计**：当实验者可在紧设计域 $\mathcal{X}$ 上主动选择观测点时，如何配置样本比例以最大化 Fisher 信息阵？

> [!NOTE] 定义 16.3（近似实验设计、信息阵与 D/G/A/E-最优准则）
> 考虑线性回归模型 $y = f(x)^T \theta + \varepsilon$，其中 $\theta\in{\mathbb{R}}^p$ 为待估参数，$f:\mathcal{X}\to{\mathbb{R}}^p$ 在紧致设计空间 $\mathcal{X}$ 上连续，误差满足 $\mathbb{E}[\varepsilon]=0$、$\operatorname{Var}(\varepsilon)=\sigma^2$ 且各次观测独立。一个**近似实验设计**（approximate experimental design）定义为 $\mathcal{X}$ 上的概率测度 $\xi\in\mathcal{P}(\mathcal{X})$（离散情形对应有限支撑点 $\{x_1,\dots,x_k\}$ 及其权重 $w_i\ge 0,\,\sum_{i=1}^k w_i = 1$）。定义归一化**信息阵**（information matrix）与**标准化预测方差**（standardized prediction variance）：
>
> $$
> M(\xi) \coloneqq \int_{\mathcal{X}} f(x) f(x)^T\,\mathrm{d}\xi(x) \in \mathbb{S}_+^p,
>   \qquad
>   d(x, \xi) \coloneqq f(x)^T M(\xi)^{-1} f(x)
> $$
>
> （后者对 $M(\xi)\succ 0$ 定义）。针对参数估计与预测精度的四大经典凸最优准则如下：
>
> 1. **D-最优**：极小化 $\Phi_D(\xi) \coloneqq -\ln\det M(\xi)$（等价于极大化 $\det M(\xi)$，极小化 $\theta$ 置信椭球的广义方差体积）；
> 2. **G-最优**：极小化全局最坏预测方差 $\sup_{x\in\mathcal{X}} d(x, \xi)$；
> 3. **A-最优**：极小化平均参数方差 $\operatorname{Tr}\bigl(M(\xi)^{-1}\bigr)$；
> 4. **E-最优**：极大化最小特征值 $\lambda_{\min}(M(\xi))$（等价于极小化置信椭球最长主轴长度的平方，其与  $\|M(\xi)^{-1}\|_{\mathrm{op}}$ 成正比）。

由于对称阵空间 $\mathbb{S}^p$ 维数为 $p(p+1)/2$，由 Carathéodory 定理可知，任意信息阵 $M(\xi)$ 都可由支撑点不超过 $p(p+1)/2 + 1$ 个的离散设计实现。更重要的是，看似目标迥异的参数体积准则（D-最优）与全局预测极小极大准则（G-最优）在凸对偶下完全等价。

> [!IMPORTANT] 定理 16.4（Kiefer–Wolfowitz 一般等价定理）
> 设 $\mathcal{X}$ 紧致、$f:\mathcal{X}\to{\mathbb{R}}^p$ 连续，且 $\mathrm{span}\{f(x) : x\in\mathcal{X}\} = {\mathbb{R}}^p$。对任意满足 $M(\xi^*)\succ 0$ 的近似设计 $\xi^*\in\mathcal{P}(\mathcal{X})$，以下三个命题等价：
>
> 1. $\xi^*$ 为 **D-最优**设计：$\det M(\xi^*) = \max_{\xi\in\mathcal{P}(\mathcal{X})} \det M(\xi)$；
> 2. $\xi^*$ 为 **G-最优**设计：$\sup_{x\in\mathcal{X}} d(x, \xi^*) = \inf_{\xi\in\mathcal{P}(\mathcal{X})} \sup_{x\in\mathcal{X}} d(x, \xi)$；
> 3. **极值预测方差恒等**：$\sup_{x\in\mathcal{X}} d(x, \xi^*) = p$。
>
> 此外，任何 D/G-最优设计 $\xi^*$ 的支集必满足 $\operatorname{supp}(\xi^*) \subseteq \{x\in\mathcal{X} : d(x,\xi^*) = p\}$，即在 $\xi^*$ 的全部支撑点上标准化预测方差精确等于参数维数 $p$。

**证明.** 记可行信息阵集合 $\mathcal{M} \coloneqq \{M(\xi) : \xi\in\mathcal{P}(\mathcal{X})\} = \mathrm{conv}\{f(x)f(x)^T : x\in\mathcal{X}\}$。因 $\mathcal{X}$ 紧致且 $f$ 连续，$\mathcal{M}$ 为 $\mathbb{S}_+^p$ 中的紧凸集；由满秩假设知存在非奇异设计，故 $\mathcal{M}\cap\mathbb{S}_{++}^p\neq\emptyset$，且连续函数 $\det M$ 在 $\mathcal{M}$ 上必达到正的最大值，从而 D-最优设计存在。

首先，对任意满足 $M(\xi)\succ 0$ 的设计 $\xi$，利用迹的线性与循环性得平均预测方差恒等式：

$$
\int_{\mathcal{X}} d(x, \xi)\,\mathrm{d}\xi(x)
  = \int_{\mathcal{X}} \operatorname{Tr}\bigl(M(\xi)^{-1} f(x) f(x)^T\bigr)\,\mathrm{d}\xi(x)
  = \operatorname{Tr}\bigl(M(\xi)^{-1} M(\xi)\bigr) = p. \tag{16.3}
$$

由此立得对一切非奇异设计 $\xi$ 均有普遍下界 $\sup_{x\in\mathcal{X}} d(x,\xi) \ge p$。

其次，函数 $\phi(M) \coloneqq -\ln\det M$ 在正定锥 $\mathbb{S}_{++}^p$ 上严格凸，其 Fréchet 梯度为 $\nabla\phi(M) = -M^{-1}$。对任意 $\eta\in\mathcal{P}(\mathcal{X})$ 与 $\alpha\in(0,1)$，令 $\xi_\alpha \coloneqq (1-\alpha)\xi^* + \alpha\eta$，则沿方向 $M(\eta) - M(\xi^*)$ 的右方向导数为

$$
\left.\frac{\mathrm{d}}{\mathrm{d}\alpha}\phi\bigl(M(\xi_\alpha)\bigr)\right|_{\alpha=0^+}
  = -\operatorname{Tr}\bigl(M(\xi^*)^{-1}(M(\eta) - M(\xi^*))\bigr)
  = p - \operatorname{Tr}\bigl(M(\xi^*)^{-1} M(\eta)\bigr).
$$

回调卷十第 11 章凸规划的一阶 KKT 最优性充要条件：$\xi^*$ 全局极小化凸函数 $\phi(M(\xi))$ 当且仅当对一切可行测度 $\eta\in\mathcal{P}(\mathcal{X})$ 均有方向导数非负，即 $\operatorname{Tr}(M(\xi^*)^{-1} M(\eta)) \le p$。

**(1) $\implies$ (3)**：若 $\xi^*$ 是 D-最优，对任意 $x\in\mathcal{X}$ 取 Dirac 测度 $\eta = \delta_x$，代入一阶条件得 $d(x, \xi^*) = \operatorname{Tr}(M(\xi^*)^{-1} f(x)f(x)^T) \le p$。结合下界 $\sup_x d(x,\xi^*)\ge p$，即得 $\sup_{x\in\mathcal{X}} d(x,\xi^*) = p$。

**(3) $\implies$ (1)**：若对一切 $x\in\mathcal{X}$ 成立 $d(x,\xi^*)\le p$，则对任意 $\eta\in\mathcal{P}(\mathcal{X})$ 积分得 $\operatorname{Tr}(M(\xi^*)^{-1} M(\eta)) = \int_{\mathcal{X}} d(x,\xi^*)\,\mathrm{d}\eta(x) \le p$，由凸规划一阶充分性即知 $\xi^*$ 为 D-最优。

**(3) $\implies$ (2)**：因所有非奇异设计均满足 $\sup_x d(x,\xi)\ge p$，达到下界 $p$ 的 $\xi^*$ 自动为 G-最优。

**(2) $\implies$ (3)**：因 D-最优设计 $\xi_D$ 存在，由 (1) $\implies$ (3) 知 $\inf_\xi \sup_x d(x,\xi) \le \sup_x d(x,\xi_D) = p$，结合普遍下界即得极小极大值精确等于 $p$，故任何 G-最优设计 $\xi^*$ 必满足 $\sup_x d(x,\xi^*) = p$。

最后，在 D/G-最优设计 $\xi^*$ 处，非负连续函数 $x \mapsto p - d(x,\xi^*)$ 由 (16.3) 满足 $\int_{\mathcal{X}} (p - d(x,\xi^*))\,\mathrm{d}\xi^*(x) = 0$，故闭集 $\{x\in\mathcal{X} : d(x,\xi^*) = p\}$ 具有全 $\xi^*$-测度，从而必包含 $\operatorname{supp}(\xi^*)$。 $\blacksquare$

#### 例 16.5（一阶线性回归上的 D-最优设计与均匀设计对比）

考虑 $\mathcal{X} = [-1,1]$ 上的一元线性回归 $f(x)=(1,x)^T$（$p=2$）。在两点等权设计 $\xi^* = \frac{1}{2}\delta_{-1} + \frac{1}{2}\delta_1$ 下，信息阵为 $M(\xi^*) = I_2$（$\det M(\xi^*)=1$），标准化预测方差 $d(x,\xi^*) = 1 + x^2$ 在 $[-1,1]$ 上处处不超过 $2$ 且仅在端点 $\pm 1$ 处取到 $2$，由定理 16.4 立知 $\xi^*$ 兼具 D-最优与 G-最优性。相比之下，连续均匀设计 $\xi_{\mathrm{unif}} = \mathrm{Unif}[-1,1]$ 的信息阵为 $\operatorname{diag}(1, 1/3)$，广义方差放大至 $\det M(\xi_{\mathrm{unif}})^{-1} = 3$，且端点处最大预测方差达 $d(\pm 1,\xi_{\mathrm{unif}}) = 1 + 3 = 4$，是 G-最优值的两倍。将设计点推向边界虽会牺牲检验模型高次失拟的能力，却在给定线性模型类下达到 Fisher 信息的几何极限。

## 16.2 多重假设检验：FWER、FDR 与 Knockoff

从单个处理效应转向同时筛选 $m$ 个候选假设 $H_{0,1},\dots,H_{0,m}$（如基因组关联位点、特征子集或大规模在线实验臂），核心问题是在维持高统计功效的同时严格控制错误发现比例。记真零假设指标集为 $\mathcal{H}_0 \subseteq \{1,\dots,m\}$，真零个数 $m_0 \coloneqq |\mathcal{H}_0|$，真零比例 $\pi_0 \coloneqq m_0 / m$。设每个假设对应 $p$-值 $p_i\in[0,1]$，称其满足**超均匀性**（super-uniformity），若对一切 $i\in\mathcal{H}_0$ 与 $t\in[0,1]$ 均有 ${\mathbb{P}}(p_i\le t)\le t$。

> [!NOTE] 定义 16.6（族错误率（FWER）与错误发现率（FDR））
> 设多重检验过程输出拒绝集合 $\mathcal{R}\subseteq\{1,\dots,m\}$，记总发现数 $R \coloneqq |\mathcal{R}|$，虚假发现数 $V \coloneqq |\mathcal{R}\cap\mathcal{H}_0|$。定义：
>
> 1. ****族错误率**（family-wise error rate, FWER）**：至少犯一次第一类错误的概率 $\mathrm{FWER} \coloneqq {\mathbb{P}}(V \ge 1)$；
> 2. ****错误发现比例**（FDP）与**错误发现率**（FDR）**：
>
> $$
> \mathrm{FDP} \coloneqq \frac{V}{R \vee 1},
>     \qquad
>     \mathrm{FDR} \coloneqq \mathbb{E}[\mathrm{FDP}] = \mathbb{E}\!\left[\frac{V}{R \vee 1}\right].
> $$

显然 $\mathrm{FDR} \le \mathrm{FWER}$ 恒成立，且在全局零假设（$m_0 = m$）下两者精确重合（因 $V = R$，故 $V/(R\vee 1) = \mathbf{1}_{\{R\ge 1\}}$）。在经典 FWER 与全局检验框架下，Bonferroni、Holm 与 Simes 构成了由保守到锐利的递进谱系。

> [!IMPORTANT] 命题 16.7（Bonferroni、Holm 逐步降序法与 Simes 全局检验）
> 将 $m$ 个 $p$-值按升序排列为 $p_{(1)} \le p_{(2)} \le \cdots \le p_{(m)}$，对应假设记作 $H_{0,(1)},\dots,H_{0,(m)}$，并设真零 $p$-值超均匀。给定目标水平 $\alpha\in(0,1)$：
>
> 1. **Bonferroni 校正**：拒绝所有满足 $p_i \le \alpha/m$ 的假设。在*任意相依结构*下均有 $\mathrm{FWER} \le \frac{m_0}{m}\alpha \le \alpha$。
> 2. **Holm 逐步降序法**（step-down procedure）：找最小指标 $j\in\{1,\dots,m\}$ 使 $p_{(j)} > \frac{\alpha}{m-j+1}$（若不存在则令 $j=m+1$），拒绝 $H_{0,(1)},\dots,H_{0,(j-1)}$。在*任意相依结构*下，Holm 严格占优 Bonferroni（$\mathcal{R}_{\mathrm{Bonf}}\subseteq\mathcal{R}_{\mathrm{Holm}}$）且仍满足 $\mathrm{FWER}\le \alpha$。
> 3. **Simes 全局检验**：针对全局零假设 $H_0 = \bigcap_{i=1}^m H_{0,i}$，若在 $H_0$ 下 $p_1,\dots,p_m$ 相互独立（或满足 PRDS 正相依），当且仅当 $\min_{1\le k\le m}\frac{m}{k} p_{(k)} \le \alpha$ 时拒绝 $H_0$，则 ${\mathbb{P}}_{H_0}(\text{拒绝 } H_0) \le \alpha$（当 $p_i\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Unif}[0,1]$ 时精确取等）。

**证明.** (1) 由并界与超均匀性，

$$
{\mathbb{P}}(V\ge 1) \le \sum_{i\in\mathcal{H}_0}{\mathbb{P}}\!\left(p_i\le\frac{\alpha}{m}\right) \le \frac{m_0}{m}\alpha \le \alpha.
$$

(2) 若 $m_0 = 0$ 则 $V=0$ 显然成立。否则设 $i^* \in \mathcal{H}_0$ 为真零假设中 $p$-值最小者，记其在全部排序中的位次为 $r$（即 $p_{(r)} = p_{i^*}$）。排在 $p_{(r)}$ 之前的至多只有全部 $m - m_0$ 个假零假设，故 $r - 1 \le m - m_0$，从而 $m - r + 1 \ge m_0$。若 Holm 过程产生至少一个虚假发现（$V\ge 1$），则必已跨越位次 $r$ 而拒绝 $H_{0,(r)}$，这意味着 $p_{i^*} = p_{(r)} \le \frac{\alpha}{m-r+1} \le \frac{\alpha}{m_0}$。再由并界得

$$
{\mathbb{P}}(V\ge 1) \le {\mathbb{P}}\!\left(\min_{i\in\mathcal{H}_0} p_i \le \frac{\alpha}{m_0}\right)
  \le \sum_{i\in\mathcal{H}_0}{\mathbb{P}}\!\left(p_i\le\frac{\alpha}{m_0}\right) \le \alpha.
$$

因 $\frac{\alpha}{m-k+1} \ge \frac{\alpha}{m}$ 对一切 $k\ge 1$ 成立，Bonferroni 拒绝的每个假设均会被 Holm 拒绝。
(3) 注意 Simes 拒绝事件恰等价于下面定理 16.8 中水平 $q=\alpha$ 的 BH 过程在全局零假设 $m_0=m$ 下至少产生一次拒绝（$\{R_{\mathrm{BH}}\ge 1\}$），而此时 $\mathrm{FDR} = {\mathbb{P}}_{H_0}(R_{\mathrm{BH}}\ge 1)$，故直接由定理 16.8(1) 推出（独立均匀情形取等）。 $\blacksquare$

当 $m$ 达到数千乃至数万且存在大量真实信号时，控制 FWER 过于严苛。第 5 章已通过留一法简述了 Benjamini–Hochberg（BH）过程；下面在统一的倒向停时鞅框架下同时建立独立情形 BH、任意相依修正 BY 以及 Storey 自适应估计的有限样本严格控制。

> [!IMPORTANT] 定理 16.8（BH 倒向停时鞅控制、BY 任意相依修正与 Storey–BH 过程）
> 给定目标水平 $q\in(0,1)$，设真零 $p$-值满足超均匀性。
>
> 1. **Benjamini–Hochberg（BH）过程**：令 $k^* \coloneqq \max\{k\in\{1,\dots,m\} : p_{(k)} \le \frac{k}{m}q\}$（若集合为空则 $k^* = 0$），拒绝最小的 $k^*$ 个 $p$-值对应假设。若 $\{p_i : i\in\mathcal{H}_0\}$ 相互独立且独立于非零假设 $p$-值 $\{p_j : j\notin\mathcal{H}_0\}$，则
>
> $$
> \mathrm{FDR}_{\mathrm{BH}} \le \frac{m_0}{m}\,q \le q \tag{16.4}
> $$
>
>   （当真零 $p$-值均服从 $\mathrm{Unif}[0,1]$ 时，$\mathrm{FDR}_{\mathrm{BH}} = \frac{m_0}{m}q$ 精确取等；此外在正回归相依 PRDS 条件下 (16.4) 依然成立）。
> 2. **Benjamini–Yekutieli（BY）任意相依修正**：记调和数 $H_m \coloneqq \sum_{k=1}^m \frac{1}{k}$。在 $p_1,\dots,p_m$ 具有*任意未知相依结构*时，以缩放水平 $q' \coloneqq q / H_m$ 执行 BH 过程，仍有 $\mathrm{FDR}_{\mathrm{BY}} \le \frac{m_0}{m} q \le q$。
> 3. **Storey 自适应零比例估计与 Storey–BH**：固定阈值 $\lambda\in(0,1)$（常取 $\lambda = 1/2$），定义带 $+1$ 偏置修正的 Storey 估计量
>
> $$
> \widehat{\pi}_0(\lambda)
>     \coloneqq \frac{1 + \sum_{i=1}^m \mathbf{1}_{\{p_i > \lambda\}}}{m(1-\lambda)}.
> $$
>
>   在独立均匀真零条件下，以自适应水平 $\widehat{q} \coloneqq q / \widehat{\pi}_0(\lambda)$ 且仅在 $[0,\lambda]$ 内拒绝（即取 $k_{\mathrm{S}}^* \coloneqq \max\{k : p_{(k)} \le \min(\lambda,\, \frac{k\widehat{q}}{m})\}$），则严格满足 $\mathrm{FDR}_{\mathrm{Storey}} \le q(1 - \lambda^{m_0}) \le q$。

**证明.** (1) **倒向停时鞅核心机制**（一般超均匀情形的离散网格完整验证见习题 16.3）：记计数过程 $V(t) \coloneqq \sum_{i\in\mathcal{H}_0}\mathbf{1}_{\{p_i\le t\}}$ 与 $R(t) \coloneqq \sum_{i=1}^m \mathbf{1}_{\{p_i\le t\}}$，以及离散网格 $t_k \coloneqq kq/m$（$k=0,1,\dots,m$）。容易验证 BH 拒绝阈值恰落在网格点 $t_{k^*}$ 上，且在 $\{k^*\ge 1\}$ 上必有 $R(t_{k^*}) = k^*$（若 $R(t_{k^*})\ge k^*+1$ 则 $p_{(k^*+1)}\le t_{k^*} < t_{k^*+1}$，与 $k^*$ 极大性矛盾）。

对 $r = 0,1,\dots,m-1$ 令倒向滤子 $\widetilde{\mathcal{F}}_r \coloneqq \sigma\bigl(V(t_m),\dots,V(t_{m-r}), \{p_j : j\notin\mathcal{H}_0\}\bigr)$（并令 $\widetilde{\mathcal{F}}_m$ 为全代数）。因为事件 $\{k^* = m-r\} = \{R(t_{m-r})\ge m-r\}\cap\bigcap_{j=m-r+1}^m \{R(t_j)<j\}\in\widetilde{\mathcal{F}}_r$，故 $\tau \coloneqq m - k^* \in \{0,\dots,m\}$ 是有界停时。在真零 $p_i\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Unif}[0,1]$ 情形下，给定 $\widetilde{\mathcal{F}}_r$ 时落入 $[0, t_{m-r}]$ 的 $V(t_{m-r})$ 个真零 $p$-值在该区间上独立均匀分布，故 $V(t_{m-r-1})\mid\widetilde{\mathcal{F}}_r \sim \mathrm{Binomial}\bigl(V(t_{m-r}),\, t_{m-r-1}/t_{m-r}\bigr)$，从而 $M_r \coloneqq V(t_{m-r})/t_{m-r}$（$r\le m-1$）与 $M_m \coloneqq 0$ 构成非负上鞅（且因 $k^*=0$ 必有 $V(t_1)=0$，停止过程 $M_{r\wedge\tau}$ 为精确鞅）。在全样本空间上成立 $\mathrm{FDP} = \frac{q}{m} M_\tau$，调用第 2 章 Doob 可选停时定理立得 $\mathrm{FDR} = \frac{q}{m}\mathbb{E}[M_\tau] = \frac{q}{m}\mathbb{E}[M_0] = \frac{m_0}{m} q$。

对 PRDS 情形，记 $R=k^*$。对真零指标 $i$，事件 $\{R\le j\}$ 关于各 $p$-值单调递增，故由 PRDS，$G_j(t)={\mathbb{P}}(R\le j\mid p_i\le t)$ 在条件概率有定义时随 $t$ 不减。设 $a$ 是使 ${\mathbb{P}}(p_i\le t_a)>0$ 的最小正网格指标，若不存在则该项贡献为零。由超均匀性，

$$
\sum_{k=a}^m\frac{{\mathbb{P}}(p_i\le t_k,R=k)}{k}
  \le \frac qm\sum_{k=a}^m\bigl[G_k(t_k)-G_{k-1}(t_k)\bigr]
  \le \frac qm G_m(t_m)=\frac qm,
$$

其中末步用了 $G_{k-1}(t_k)\ge G_{k-1}(t_{k-1})$（$k>a$）。对真零指标求和即得所需界。

(2) 令 $c_j \coloneqq j q'/m$（$j=0,1,\dots,m$），对每个真零 $i\in\mathcal{H}_0$ 记分布函数 $F_i(t) \coloneqq {\mathbb{P}}(p_i\le t) \le t$（$F_i(0^-) \coloneqq 0$）。按总拒绝数 $R=k$ 及区间片 $p_i\in(c_{j-1}, c_j]$（$j=1$ 时含端点 $0$）分解：

$$
\begin{aligned}
\mathbb{E}\!\left[\frac{\mathbf{1}_{\{i\in\mathcal{R}\}}}{R\vee 1}\right]
  &= \sum_{k=1}^m \frac{1}{k}{\mathbb{P}}(p_i \le c_k,\, R=k) \\
  &= \sum_{j=1}^m \sum_{k=j}^m \frac{1}{k}{\mathbb{P}}\bigl(p_i\in(c_{j-1}, c_j],\, R=k\bigr) \\
  &\le \sum_{j=1}^m \frac{1}{j}\bigl(F_i(c_j) - F_i(c_{j-1})\bigr).
\end{aligned}
$$

对末式执行 Abel 分部求和并代入超均匀性 $F_i(c_j)\le c_j = j q'/m$：

$$
\begin{aligned}
\sum_{j=1}^m \frac{F_i(c_j) - F_i(c_{j-1})}{j}
  &= \frac{F_i(c_m)}{m} + \sum_{j=1}^{m-1} F_i(c_j)\left(\frac{1}{j} - \frac{1}{j+1}\right) \\
  &\le \frac{q'}{m} + \sum_{j=1}^{m-1} \frac{j q'}{m}\cdot\frac{1}{j(j+1)}
   = \frac{q'}{m} H_m = \frac{q}{m}.
\end{aligned}
$$

无需任何独立假设，对 $i\in\mathcal{H}_0$ 求和即证 $\mathrm{FDR}_{\mathrm{BY}} \le \frac{m_0}{m} q$。

(3) 记 $W(\lambda) \coloneqq \sum_{i=1}^m \mathbf{1}_{\{p_i > \lambda\}} \ge W_0(\lambda) \coloneqq \sum_{i\in\mathcal{H}_0}\mathbf{1}_{\{p_i > \lambda\}}$，则 $V(\lambda) = m_0 - W_0(\lambda)$。给定 $\mathcal{G}_\lambda \coloneqq \sigma\bigl(\{\mathbf{1}_{\{p_i > \lambda\}} : i\in\mathcal{H}_0\},\, \{p_j : j\notin\mathcal{H}_0\}\bigr)$ 后，自适应水平 $\widehat{q} = q/\widehat{\pi}_0(\lambda)$ 已确定，而落入 $[0,\lambda]$ 的 $V(\lambda)$ 个真零 $p$-值相互独立且均匀分布于 $[0,\lambda]$。自 $t=\lambda$ 向下应用与 (1) 相同的倒向停时鞅（起始值为 $V(\lambda)/\lambda$），得条件界

$$
\mathbb{E}\bigl[\mathrm{FDP} \mid \mathcal{G}_\lambda\bigr]
  \le \frac{\widehat{q}}{m}\cdot\frac{V(\lambda)}{\lambda}
  = \frac{q(1-\lambda)}{\lambda}\cdot\frac{m_0 - W_0(\lambda)}{1 + W(\lambda)}
  \le \frac{q(1-\lambda)}{\lambda}\cdot\frac{m_0 - W_0(\lambda)}{1 + W_0(\lambda)}.
$$

注意到 $X \coloneqq W_0(\lambda) \sim \mathrm{Binomial}(m_0, 1-\lambda)$，利用二项逆矩恒等式

$$
\mathbb{E}\!\left[\frac{1}{1+X}\right]
  = \sum_{k=0}^{m_0} \frac{\binom{m_0+1}{k+1}(1-\lambda)^{k+1}\lambda^{m_0-k}}{(m_0+1)(1-\lambda)}
  = \frac{1 - \lambda^{m_0+1}}{(m_0+1)(1-\lambda)},
$$

立得 $\mathbb{E}\bigl[\frac{m_0-X}{1+X}\bigr] = (m_0+1)\mathbb{E}\bigl[\frac{1}{1+X}\bigr] - 1 = \frac{\lambda(1-\lambda^{m_0})}{1-\lambda}$。代回条件界取全期望即证 $\mathrm{FDR}_{\mathrm{Storey}} \le q(1-\lambda^{m_0}) \le q$。 $\blacksquare$

在高维回归变量选择中，特征之间往往存在复杂相关性，此时经典 $p$-值难以计算（$p > n$ 时最小二乘不可逆），而 BY 修正的 $\ln m$ 惩罚又会大幅损毁功效。Barber–Candès 提出的 **Knockoff 滤波器**绕开了 $p$-值构造，通过人工合成“镜像假特征”与反对称统计量，在任意协变量相关性下实现精确有限样本 FDR 控制。

> [!NOTE] 定义 16.9（Fixed-X 与 Model-X Knockoff 构造及反对称统计量）
> 设响应向量 $Y\in{\mathbb{R}}^n$，特征矩阵 $X=(X_1,\dots,X_p)\in{\mathbb{R}}^{n\times p}$，随机设计的零假设为条件独立性 $H_{0,j} : Y \perp X_j \mid X_{-j}$。固定设计下考虑 $Y=X\beta+\varepsilon$，$\varepsilon\sim\mathcal N(0,\sigma^2 I_n)$，检验 $H_{0,j}:\beta_j=0$。
>
> 1. **Fixed-X Knockoff**（固定设计，需 $n\ge 2p$）：设归一化 Gram 阵 $\Sigma \coloneqq X^T X$，独立于噪声构造合成矩阵 $\widetilde{X}\in{\mathbb{R}}^{n\times p}$，满足
>
> $$
> \widetilde{X}^T \widetilde{X} = \Sigma,
>     \qquad
>     X^T \widetilde{X} = \Sigma - \operatorname{diag}(s),
> $$
>
>   其中非负对角向量 $s\in{\mathbb{R}}_+^p$ 满足 $2\Sigma - \operatorname{diag}(s) \succeq 0$（可取等权 $s_j = \min(1,\, 2\lambda_{\min}(\Sigma))$ 或半定规划最优解）。
> 2. **Model-X Knockoff**（随机设计，支持任意维数 $p$ 乃至 $p > n$ 与任意非线性 $Y\mid X$）：设随机特征 $X\sim P_X$，构造随机向量 $\widetilde{X} = (\widetilde{X}_1,\dots,\widetilde{X}_p)$ 满足：(a) **条件独立性** $\widetilde{X}\perp Y \mid X$；(b) **成对可交换性**：对任意子集 $S\subseteq\{1,\dots,p\}$ 均有
>
> $$
> (X, \widetilde{X})_{\mathrm{swap}(S)} \stackrel{d}{=} (X, \widetilde{X}),
> $$
>
>   其中 $\mathrm{swap}(S)$ 将所有 $j\in S$ 对应的坐标 $X_j$ 与 $\widetilde{X}_j$ 互换。
> 3. **反对称特征统计量**（flip-sign property）：基于增广矩阵 $[X, \widetilde{X}]$ 与 $Y$ 计算统计量 $W = (W_1,\dots,W_p) = w([X,\widetilde{X}], Y)$，要求互换列 $X_j$ 与 $\widetilde{X}_j$ 仅使 $W_j$ 变号（$W_j \mapsto -W_j$）而其余分量 $W_k$（$k\neq j$）保持不变。对 Fixed-X 还要求充分性，即令 $A=[X,\widetilde X]$，统计量仅通过 $A^TA$ 与 $A^TY$ 依赖数据。典型构造为在增广矩阵上拟合 具有唯一解的 Lasso 或岭回归系数 $(\widehat{\theta}, \widehat{\widetilde{\theta}})$ 后取差值 $W_j \coloneqq |\widehat{\theta}_j| - |\widehat{\widetilde{\theta}}_j|$。

Knockoff 滤波器将高维变量选择的 FDR 控制归结为两个透明模块：零特征统计量的独立抛硬币对称性，以及排序后错误比例的倒向超鞅性质。

> [!IMPORTANT] 引理 16.10（Knockoff 符号对称性与超鞅引理）
> 在定义 16.9 的 Model-X Knockoff 条件（或线性高斯模型下的 Fixed-X Knockoff 条件）及反对称统计量 $W$ 下：
>
> 1. **零特征符号独立对称**（coin-flip property）：给定全体幅值 $|W| = (|W_1|,\dots,|W_p|)$ 与全部非零特征符号 $\{\mathrm{sign}(W_j) : j\notin\mathcal{H}_0\}$，非退化真零特征的符号 $\{\mathrm{sign}(W_j) : j\in\mathcal{H}_0,\, W_j\neq 0\}$ 相互独立且服从均匀 Rademacher 分布 $\mathrm{Unif}\{-1,+1\}$。
> 2. **Knockoff 超鞅引理**：将所有 $W_j\neq 0$ 的指标按幅值严格降序排为 $|W_{(1)}| > |W_{(2)}| > \cdots > |W_{(m)}| > 0$（无平局情形），记前 $k$ 个指标中真零正/负统计量个数分别为 $V^+(k) \coloneqq \#\{r\le k : (r)\in\mathcal{H}_0,\, W_{(r)} > 0\}$ 与 $V^-(k) \coloneqq \#\{r\le k : (r)\in\mathcal{H}_0,\, W_{(r)} < 0\}$，并定义倒向滤子
>
> $$
> \mathcal{F}_k \coloneqq \sigma\Bigl(V^+(k),\, V^-(k),\, \{W_{(r)} : r > k\},\, \{\mathrm{sign}(W_j) : j\notin\mathcal{H}_0\},\, |W|\Bigr).
> $$
>
>   则按 $k = m, m-1, \dots, 1$ 倒向运行的比值过程
>
> $$
> M_k \coloneqq \frac{V^+(k)}{1 + V^-(k)} \quad (k\ge 1), \qquad M_0 \coloneqq 0 \tag{16.5}
> $$
>
>   关于 $(\mathcal{F}_k)_{k=m,\dots,0}$ 为非负倒向超鞅（$\mathbb{E}[M_{k-1}\mid\mathcal{F}_k]\le M_k$），且满足 $\mathbb{E}[M_m] \le 1$。

**(1) 的证明（(2) 的完整证明见习题 16.5）.** 在 Model-X 条件下，任取真零子集 $S\subseteq\mathcal{H}_0$。首先证明 $(X,\widetilde{X})_{\mathrm{swap}(S)}$ 与 $(X,\widetilde{X})$ 在给定 $Y$ 后仍同分布，即 $\bigl((X,\widetilde{X})_{\mathrm{swap}(S)}, Y\bigr) \stackrel{d}{=} \bigl((X,\widetilde{X}), Y\bigr)$。对单个元素 $j\in\mathcal{H}_0$，因 $\widetilde{X}\perp Y\mid X$ 且 $Y\perp X_j \mid X_{-j}$，联合条件分布满足

$$
P\bigl(Y\mid X,\widetilde{X}\bigr) = P(Y\mid X) = P(Y\mid X_{-j}),
$$

它既不依赖 $X_j$ 也不依赖 $\widetilde{X}_j$，故互换 $X_j$ 与 $\widetilde{X}_j$ 不改变 $Y\mid(X,\widetilde{X})$ 的条件分布；结合边缘成对可交换性 $(X,\widetilde{X})_{\mathrm{swap}(\{j\})}\stackrel{d}{=}(X,\widetilde{X})$，联合分布保持不变。逐个对 $j\in S$ 复合即得对任意 $S\subseteq\mathcal{H}_0$ 成立联合分布不变性。再应用反对称性 $w([X,\widetilde{X}]_{\mathrm{swap}(S)}, Y) = (\varepsilon_1 W_1,\dots,\varepsilon_p W_p)$（其中 $j\in S$ 时 $\varepsilon_j = -1$，否则 $\varepsilon_j = +1$），可知对任意确定性符号翻转 $S\subseteq\mathcal{H}_0$，向量 $W$ 的联合分布完全不变，这就等价于真零特征符号在给定 $|W|$ 及非零符号条件下相互独立且等概率取 $\pm 1$。

对 Fixed-X，给定增广设计 $A$ 后，$A^TY$ 服从均值为 $A^TA(\beta^T,0^T)^T$、协方差为 $\sigma^2 A^TA$ 的高斯分布。交换任意真零特征与其镜像时，Gram 阵在相应的行列同时置换下不变，向量 $(\beta^T,0^T)^T$ 也不变。因此 $(A^TA,A^TY)$ 的联合分布不变，结合充分性与反对称性即得相同的符号结论。 $\blacksquare$

> [!IMPORTANT] 定理 16.11（Barber–Candès Knockoff+ 滤波器有限样本精确 FDR 控制）
> 在引理 16.10 的条件下，给定目标水平 $q\in(0,1)$，定义 **Knockoff+ 阈值**
>
> $$
> T_+ \coloneqq \min\left\{t \in \{|W_j| : W_j\neq 0\} :
>     \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}\vee 1} \le q\right\} \tag{16.6}
> $$
>
> （集合为空时取 $T_+ = +\infty$），并输出选择集 $\mathcal{R}_+ \coloneqq \{j : W_j \ge T_+\}$。则在任意维度 $p$、任意协变量相关性与任意信号强度下，Knockoff+ 均严格满足有限样本控制
>
> $$
> \mathrm{FDR}
>   = \mathbb{E}\!\left[\frac{\#\{j\in\mathcal{H}_0 : W_j \ge T_+\}}{\#\{j : W_j \ge T_+\}\vee 1}\right]
>   \le q.
> $$

**证明.** 按引理 16.10(2) 将非零统计量降序排列（幅值相同者按原指标排序，超鞅论证仍成立，扫描时只在每组相同幅值的末位检验阈值条件）。因 $|W_{(k)}|$ 随 $k$ 递减，(16.6) 中最小阈值 $T_+$ 恰对应从 $k=m$ 向 $1$ 倒向扫描时首次满足条件的极大位次 $k_+$（若集合为空则 $k_+=0$）。记前 $k$ 项中总正、负统计量个数为 $R^+(k) \coloneqq \#\{r\le k : W_{(r)} > 0\}$ 与 $R^-(k) \coloneqq \#\{r\le k : W_{(r)} < 0\}$。在滤子 $\mathcal{F}_k$ 中已知 $V^\pm(k)$ 及全部非零符号，故 $R^\pm(r)$ 对一切 $r\ge k$ 均 $\mathcal{F}_k$-可测，从而 $\tau \coloneqq m - k_+ \in \{0,\dots,m\}$ 是倒向滤子 $(\mathcal{F}_k)$ 的有界停时。

在 $\{k_+ \ge 1\}$ 上，利用 $V^-(k_+) \le R^-(k_+)$ 与阈值定义 (16.6)：

$$
\begin{aligned}
\mathrm{FDP}
  &= \frac{V^+(k_+)}{R^+(k_+)\vee 1}
   = \frac{V^+(k_+)}{1 + V^-(k_+)}\cdot\frac{1 + V^-(k_+)}{R^+(k_+)\vee 1} \\
  &\le M_{k_+}\cdot\frac{1 + R^-(k_+)}{R^+(k_+)\vee 1}
   \le q\, M_{k_+}.
\end{aligned}
$$

在 $\{k_+ = 0\}$ 上 $\mathrm{FDP} = 0 = q M_0$ 亦成立。对非负倒向超鞅 $(M_k)$ 在有界停时 $k_+$ 上应用第 2 章 Doob 可选停时定理，结合 $\mathbb{E}[M_m]\le 1$ 立得 $\mathrm{FDR} = \mathbb{E}[\mathrm{FDP}] \le q\,\mathbb{E}[M_{k_+}] \le q\,\mathbb{E}[M_m] \le q$。 $\blacksquare$

若将 (16.6) 分子中的 $+1$ 去掉，所得标准 Knockoff 阈值在有限样本下仅严格控制修正错误率 $\mathrm{mFDR} \coloneqq \mathbb{E}\bigl[\frac{V}{R + q^{-1}}\bigr]\le q$；保留 $+1$ 则付出极小保守代价（需至少 $\lceil 1/q\rceil$ 个发现才能触发拒绝）以换取精确 $\mathrm{FDR}\le q$。

#### 例 16.12（高斯 Model-X Knockoff 的显式条件采样）

设特征向量 $X\sim\mathcal{N}(0,\Sigma)$（$\Sigma\succ 0$）。选取对角阵 $S = \operatorname{diag}(s)\succ 0$ 满足 $2\Sigma - S \succeq 0$（例如等权构造 $s_j = \min(1,\, 2\lambda_{\min}(\Sigma))$），构造联合高斯分布

$$
\begin{pmatrix} X \\ \widetilde{X} \end{pmatrix}
  \sim \mathcal{N}\!\left(0,\;
    \begin{pmatrix} \Sigma & \Sigma - S \\ \Sigma - S & \Sigma \end{pmatrix}
  \right).
$$

块矩阵正半定性等价于 Schur 补 $2S - S\Sigma^{-1} S = S^{1/2}(2I - S^{1/2}\Sigma^{-1} S^{1/2})S^{1/2} \succeq 0$，恰即 $2\Sigma - S \succeq 0$。由多元正态条件分布公式立得精确抽样规则：

$$
\widetilde{X}\mid X \sim \mathcal{N}\Bigl((I_p - S\Sigma^{-1}) X,\; 2S - S\Sigma^{-1} S\Bigr),
$$

抽样仅需 $X$ 而完全不接触 $Y$，天然满足 $\widetilde{X}\perp Y\mid X$；且联合协方差在任意子集 $S_0$ 互换 $X_j\leftrightarrow \widetilde{X}_j$ 下保持不变，因对角块均为 $\Sigma$ 而非对角块对角元以外与 $\Sigma$ 完全一致。

## 16.3 e-值/e-过程、随时有效推断与保形预测

前两节处理固定样本规模下的空间分配与多重检验；然而在临床试验中期分析、在线 A/B 测试与流式监测中，实验者常在数据逐批到达时反复检查检验结果并在“显著”时刻随时叫停。传统基于固定样本量设计的 $p$-值无法承受这种**可选窥探**（optional peeking）。以独立同分布零假设 $H_0 : X_i\sim\mathcal{N}(0,1)$ 为例，标准化样本均值 $Z_t \coloneqq \frac{1}{\sqrt{t}}\sum_{i=1}^t X_i$ 由重对数律满足 $\limsup_{t\to\infty} |Z_t|/\sqrt{2\ln\ln t} = 1$ 几乎必然成立，故反复检验固定水平双侧 $p$-值 $p_t = 2(1-\Phi(|Z_t|)) \le \alpha$ 必然以概率 $1$ 产生虚假拒绝：${\mathbb{P}}_{H_0}(\exists t\ge 1 : p_t \le \alpha) = 1$。

现代序贯推断将**似然比鞅**思想从 Wald 序贯概率比检验（SPRT）推广至任意复合非参数零假设，以**e-值**与**e-过程**彻底解决任意停时下的有效性问题。

> [!NOTE] 定义 16.13（e-值、检验超鞅与 e-过程）
> 设 $(\Omega, \mathcal{F}, (\mathcal{F}_t)_{t\ge 0})$ 为带滤子的可测空间，$\mathcal{P}_0$ 为（可能复合、非参数的）零假设分布族。
>
> 1. ****e-值**（e-value）**：非负随机变量 $E\ge 0$，满足 $\sup_{P\in\mathcal{P}_0}\mathbb{E}_P[E] \le 1$。
> 2. ****e-过程**（e-process）**：非负适应过程 $(E_t)_{t\ge 0}$（$E_0 = 1$），使对每个 $P\in\mathcal{P}_0$ 与每个 $(\mathcal{F}_t)$-停时 $\tau$ 均有 $\mathbb{E}_P[E_\tau] \le 1$（约定 $E_\infty \coloneqq \limsup_{t\to\infty} E_t$）。
> 3. ****检验超鞅**（test supermartingale）**：满足 $E_0 = 1$、$E_t \ge 0$ 且对一切 $P\in\mathcal{P}_0$ 均为 $P$-超鞅的适应过程 $(E_t)_{t\ge 0}$。由第 2 章 Doob 可选停时定理与 Fatou 引理，任何检验超鞅必为 e-过程。

从博弈视角看，检验超鞅 $E_t$ 是以单位初始资本针对零假设 $\mathcal{P}_0$ 进行一系列公平或不利下注后的实时财富；若零假设为真，资本在任意停时下都不大可能暴涨至 $1/\alpha$ 倍以上。这一直觉由 Ville 极大不等式精确刻画，并直接导出 Wald SPRT 与高斯混合随时有效置信序列。

> [!IMPORTANT] 定理 16.14（Ville 极大不等式、Wald SPRT 与随时有效置信序列）
> 1. **Ville 极大不等式**：若 $(M_t)_{t\ge 0}$ 为非负超鞅且 $M_0 = 1$，则对任意 $\alpha\in(0,1)$ 成立
>
> $$
> {\mathbb{P}}\!\left(\exists t\ge 1 : M_t \ge \frac{1}{\alpha}\right)
>     \le {\mathbb{P}}\!\left(\sup_{t\ge 1} M_t \ge \frac{1}{\alpha}\right)
>     \le \alpha. \tag{16.7}
> $$
>
>   由此 $p_t^{\mathrm{av}} \coloneqq \inf_{1\le s\le t} M_s^{-1} \wedge 1$ 构成**随时有效 $p$-值**（anytime-valid $p$-value），对一切任意停时 $\tau$ 均满足 ${\mathbb{P}}(p_\tau^{\mathrm{av}}\le \alpha)\le \alpha$。
> 2. **Wald 序贯概率比检验（SPRT）**：对简单假设 $H_0: P = P_0$ vs $H_1: P = P_1$（$P_1\ll P_0$） 与独立同分布样本流 $X_1, X_2, \dots$，似然比过程 $L_t \coloneqq \prod_{i=1}^t \frac{\mathrm{d} P_1}{\mathrm{d} P_0}(X_i)$ 在 $H_0$ 下为非负鞅（$L_0 = 1$）。取阈值 $0 < B < 1 < A$，停时 $\tau \coloneqq \inf\{t\ge 1 : L_t \notin (B, A)\}$ 几乎必然有限（当 $P_0\neq P_1$），当 $L_\tau \ge A$ 时拒绝 $H_0$、当 $L_\tau \le B$ 时接受 $H_0$，则第一、二类错误率满足
>
> $$
> \alpha_{\mathrm{I}} \coloneqq {\mathbb{P}}_0(L_\tau \ge A) \le \frac{1 - \beta_{\mathrm{II}}}{A} \le \frac{1}{A},
>     \qquad
>     \beta_{\mathrm{II}} \coloneqq {\mathbb{P}}_1(L_\tau \le B) \le B(1 - \alpha_{\mathrm{I}}) \le B.
> $$
> 3. **亚高斯混合鞅随时有效置信序列（Anytime-Valid CS）**：设 $X_1,X_2,\dots$ 为均值 $\mu$ 的独立 $\sigma$-亚高斯变量（$X_i-\mu\in\mathrm{SG}(\sigma^2)$，第 4 章），记 $S_t(\mu) \coloneqq \sum_{i=1}^t (X_i - \mu)$。对任意先验方差参数 $\rho^2 > 0$，高斯混合过程
>
> $$
> M_t(\mu) \coloneqq \frac{1}{\sqrt{1 + t\rho^2\sigma^2}}
>       \exp\!\left(\frac{\rho^2 S_t(\mu)^2}{2(1 + t\rho^2\sigma^2)}\right)
> $$
>
>   是满足 $M_0(\mu) = 1$ 的非负超鞅。反演 $\{M_t(\mu) < 1/\alpha\}$ 所得区间序列 $C_t \coloneqq [\bar{X}_t - r_t,\, \bar{X}_t + r_t]$，其中半径
>
> $$
> r_t \coloneqq \frac{1}{t}\sqrt{
>       \frac{1 + t\rho^2\sigma^2}{\rho^2}
>       \ln\!\left(\frac{1 + t\rho^2\sigma^2}{\alpha^2}\right)
>     }, \tag{16.8}
> $$
>
>   构成全时域一致有效的 $(1-\alpha)$-置信序列：${\mathbb{P}}(\forall t\ge 1 : \mu\in C_t) \ge 1 - \alpha$，其宽度仅按 $O(\sigma\sqrt{\ln t / t})$ 衰减。

**证明.** (1) 定义停时 $\tau \coloneqq \inf\{t\ge 1 : M_t \ge 1/\alpha\}$（$\inf\emptyset = +\infty$）。对任意有限整数 $T\ge 1$，$\tau\wedge T$ 为有界停时，由第 2 章 Doob 可选停时定理得 $\mathbb{E}[M_{\tau\wedge T}] \le \mathbb{E}[M_0] = 1$。在事件 $\{\tau\le T\}$ 上有 $M_{\tau\wedge T} = M_\tau \ge 1/\alpha$，结合 $M_{\tau\wedge T} \ge 0$ 得

$$
\frac{1}{\alpha}{\mathbb{P}}(\tau\le T)
  \le \mathbb{E}\bigl[M_{\tau\wedge T}\mathbf{1}_{\{\tau\le T\}}\bigr]
  \le \mathbb{E}[M_{\tau\wedge T}] \le 1
  \implies {\mathbb{P}}(\tau\le T)\le \alpha.
$$

令 $T\to\infty$，由概率测度下连续性得 ${\mathbb{P}}(\exists t\ge 1 : M_t \ge c) \le 1/c$（对一切 $c>0$）；取 $c\uparrow 1/\alpha$ 并由测度上连续性即得 ${\mathbb{P}}(\sup_{t\ge 1} M_t \ge 1/\alpha) = \lim_{c\uparrow 1/\alpha}{\mathbb{P}}(\exists t\ge 1 : M_t \ge c) \le \alpha$，证毕 (16.7)。

(2) 由测度变换（$\mathrm{d} P_1 = L_t\,\mathrm{d} P_0$ 于 $\mathcal{F}_t$ 上）与停时分解 $\{L_\tau\ge A\} = \bigsqcup_{t=1}^\infty \{\tau=t,\, L_t\ge A\}$，得

$$
1 - \beta_{\mathrm{II}}
  = {\mathbb{P}}_1(L_\tau \ge A)
  = \sum_{t=1}^\infty \mathbb{E}_0\bigl[L_t \mathbf{1}_{\{\tau=t,\, L_t\ge A\}}\bigr]
  \ge A\,{\mathbb{P}}_0(L_\tau \ge A) = A\alpha_{\mathrm{I}},
$$

即 $\alpha_{\mathrm{I}} \le (1-\beta_{\mathrm{II}})/A$。同理在 $\{L_\tau\le B\}$ 上以 $L_t\le B$ 得 $\beta_{\mathrm{II}} = {\mathbb{P}}_1(L_\tau\le B) \le B\,{\mathbb{P}}_0(L_\tau\le B) = B(1-\alpha_{\mathrm{I}})$。

(3) 对每个固定 $\lambda\in{\mathbb{R}}$，由亚高斯定义知 $\mathbb{E}[\exp(\lambda(X_t-\mu) - \frac{1}{2}\lambda^2\sigma^2)\mid\mathcal{F}_{t-1}] \le 1$，故指数过程 $Z_t(\lambda) \coloneqq \exp(\lambda S_t(\mu) - \frac{1}{2} t\lambda^2\sigma^2)$ 为非负超鞅且 $Z_0(\lambda)=1$。以高斯测度 $\nu = \mathcal{N}(0,\rho^2)$ 对 $\lambda$ 积分并利用非负函数 Tonelli 定理，混合过程 $M_t(\mu) \coloneqq \int_{{\mathbb{R}}} Z_t(\lambda)\,\mathrm{d}\nu(\lambda)$ 仍为非负超鞅且 $M_0(\mu)=1$。完成高斯配方（令 $a \coloneqq \rho^{-2} + t\sigma^2$）：

$$
\begin{aligned}
M_t(\mu)
  &= \frac{1}{\sqrt{2\pi\rho^2}}
     \int_{{\mathbb{R}}} \exp\!\left(-\frac{a}{2}\left(\lambda - \frac{S_t(\mu)}{a}\right)^2
     + \frac{S_t(\mu)^2}{2a}\right)\mathrm{d}\lambda \\
  &= \frac{1}{\sqrt{\rho^2 a}}\exp\!\left(\frac{S_t(\mu)^2}{2a}\right)
   = \frac{1}{\sqrt{1 + t\rho^2\sigma^2}}
     \exp\!\left(\frac{\rho^2 S_t(\mu)^2}{2(1 + t\rho^2\sigma^2)}\right).
\end{aligned}
$$

由 (1) 的 Ville 不等式知 ${\mathbb{P}}(\forall t\ge 1 : M_t(\mu) < 1/\alpha) \ge 1-\alpha$；两边取对数解出 $|S_t(\mu)|/t < r_t$ 即得 (16.8)。 $\blacksquare$

e-值不仅支持任意停时，其在多重检验与在线数据流中展现出远超 $p$-值的代数稳健性：由于期望的线性性不要求独立性，**e-BH 过程**无需 BY 的调和因子惩罚即可在任意相依下严控 FDR；而在假设无限续至的**在线 FDR**场景中，广义 $\alpha$-投资（如 LORD++）则借过去发现补充检验预算。

> [!IMPORTANT] 命题 16.15（任意相依下的 e-BH 过程与在线 FDR 控制（LORD++））
> 1. **e-BH 过程**：设 $E_1,\dots,E_m$ 为具有*任意未知相依结构*的 $m$ 个 e-值（$i\in\mathcal{H}_0$ 时 $\mathbb{E}[E_i]\le 1$），按降序排为 $E_{(1)} \ge \cdots \ge E_{(m)}$。令 $k^* \coloneqq \max\{k : E_{(k)} \ge \frac{m}{k q}\}$（空集取 $0$）并拒绝前 $k^*$ 个假设。则无需任何调和因子修正，必有 $\mathrm{FDR}_{\mathrm{e\text{-}BH}} \le \frac{m_0}{m} q \le q$。
> 2. **在线 FDR 与 LORD++ 规则**：设假设流 $H_{0,1}, H_{0,2}, \dots$ 逐一到达，时刻 $t$ 必须不可逆地以可预测水平 $\alpha_t\in\mathcal{F}_{t-1}$ 做出拒绝决策 $R_t = \mathbf{1}_{\{p_t\le \alpha_t\}}$；记 $R(t) \coloneqq \sum_{j=1}^t R_j$、$V(t) \coloneqq \sum_{j\le t,\, j\in\mathcal{H}_0} R_j$ 及第 $k$ 次发现时刻 $\tau_k$。取非负折扣序列 $\gamma_m\ge 0$（$\sum_{m=1}^\infty \gamma_m = 1$）与初始财富 $w_0\in(0, q)$，定义 LORD++ 水平
>
> $$
> \alpha_t \coloneqq w_0\gamma_t
>       + (q - w_0)\gamma_{t-\tau_1}\mathbf{1}_{\{\tau_1 < t\}}
>       + q\sum_{k\ge 2 : \tau_k < t} \gamma_{t-\tau_k}.
> $$
>
>   若每个真零 $p$-值 $p_t$ 独立于其余 $p$-值且超均匀，则对一切时刻 $t\ge 1$ 严格成立在线错误发现率控制 $\mathrm{FDR}(t) \coloneqq \mathbb{E}\bigl[\frac{V(t)}{R(t)\vee 1}\bigr] \le q$。

**证明.** (1) 若 $i\in\mathcal{R}$（此时 $R = k^* \ge 1$），则必有 $E_i \ge \frac{m}{Rq}$，即 $\frac{\mathbf{1}_{\{i\in\mathcal{R}\}}}{R\vee 1} \le \frac{q}{m} E_i$；该不等式在 $i\notin\mathcal{R}$ 时亦平凡成立（$0 \le \frac{q}{m} E_i$）。对 $i\in\mathcal{H}_0$ 求和并由期望线性性（不依赖任何独立假设）得

$$
\mathrm{FDR}_{\mathrm{e\text{-}BH}}
  = \mathbb{E}\!\left[\sum_{i\in\mathcal{H}_0}\frac{\mathbf{1}_{\{i\in\mathcal{R}\}}}{R\vee 1}\right]
  \le \frac{q}{m}\sum_{i\in\mathcal{H}_0}\mathbb{E}[E_i]
  \le \frac{m_0}{m} q \le q.
$$

(2) 首先验证累积预算恒等界：若 $R(t)=0$，则 $\sum_{j=1}^t \alpha_j = w_0\sum_{j=1}^t \gamma_j \le w_0 < q = q(R(t)\vee 1)$；若 $R(t) = r \ge 1$，则对每个 $k\le r$ 有 $\sum_{j=\tau_k+1}^t \gamma_{j-\tau_k} \le 1$，故

$$
\sum_{j=1}^t \alpha_j
  \le w_0 + (q - w_0) + q(r - 1)
  = q r = q(R(t)\vee 1).
$$

其次，固定 $j\in\mathcal{H}_0\cap\{1,\dots,t\}$，记将 $p_j$ 强行替换为 $0$（强制 $R_j=1$）而保持其余分量 $p_{-j}$ 不变时截至时刻 $t$ 的总发现数为 $\widetilde{R}^{(j)}(t)\ge 1$。注意到 $\alpha_s$ 是过往拒绝指示 $(R_1,\dots,R_{s-1})$ 的逐坐标单调不减函数：在 $\{p_j\le\alpha_j\}$ 上原流程与替换流程完全一致，故 $R(t)=\widetilde{R}^{(j)}(t)$；而在 $\{p_j > \alpha_j\}$ 上按 $s=j+1,\dots,t$ 归纳可得 $\widetilde{R}^{(j)}(t)\ge R(t)\vee 1$。因 $\alpha_j$ 与 $\widetilde{R}^{(j)}(t)$ 均仅依赖 $p_{-j}$ 而独立于 $p_j$，得

$$
\mathbb{E}\!\left[\frac{\mathbf{1}_{\{p_j\le\alpha_j\}}}{R(t)\vee 1}\right]
  = \mathbb{E}\!\left[\frac{{\mathbb{P}}(p_j\le\alpha_j\mid p_{-j})}{\widetilde{R}^{(j)}(t)}\right]
  \le \mathbb{E}\!\left[\frac{\alpha_j}{\widetilde{R}^{(j)}(t)}\right]
  \le \mathbb{E}\!\left[\frac{\alpha_j}{R(t)\vee 1}\right].
$$

对所有 $j\in\mathcal{H}_0\cap\{1,\dots,t\}$ 求和并代入预算界 $\sum_{j=1}^t\alpha_j \le q(R(t)\vee 1)$，即证 $\mathrm{FDR}(t)\le q$。 $\blacksquare$

本章最后转向无分布假设的有限样本不确定性量化——**Vovk 分裂保形预测**（split conformal prediction）。设在独立训练集 $\mathcal{D}_{\mathrm{tr}}$ 上已拟合任意黑盒预测器 $\widehat{\mu}$ 及对应的非一致性得分函数 $s : \mathcal{X}\times\mathcal{Y}\to{\mathbb{R}}$（得分越大表示候选标签 $y$ 与模型预测越不相容）。设校准集 $(X_1,Y_1),\dots,(X_n,Y_n)$ 与测试点 $(X_{n+1}, Y_{n+1})$ 在给定 $\mathcal{D}_{\mathrm{tr}}$ 后满足**可交换性**（exchangeability），即其联合分布在全部 $(n+1)!$ 个置换下不变（严格弱于独立同分布假设）。计算校准得分 $S_i \coloneqq s(X_i, Y_i)$（$i=1,\dots,n$），对 $\alpha\in[\frac{1}{n+1}, 1)$ 令

$$
k \coloneqq \lceil (n+1)(1-\alpha)\rceil,
  \qquad
  \widehat{q}_{1-\alpha} \coloneqq S_{(k)},
$$

其中 $S_{(1)}\le\cdots\le S_{(n)}$ 为校准得分顺序统计量，定义**分裂保形预测集**

$$
C(x) \coloneqq \bigl\{y\in\mathcal{Y} : s(x, y) \le \widehat{q}_{1-\alpha}\bigr\}. \tag{16.9}
$$

> [!IMPORTANT] 定理 16.16（分裂保形预测的有限样本精确边缘覆盖上下界）
> 设给定训练集 $\mathcal{D}_{\mathrm{tr}}$ 后，$(X_1,Y_1),\dots,(X_{n+1},Y_{n+1})$ 可交换，且 $\alpha\in[\frac{1}{n+1}, 1)$。则对任意预测模型 $\widehat{\mu}$ 与任意非一致性得分 $s$（无需任何参数分布或模型正确性假设）：
>
> 1. **精确分布无关下界**（允许任意平局）：
>
> $$
> {\mathbb{P}}\bigl(Y_{n+1} \in C(X_{n+1})\bigr) \ge 1 - \alpha. \tag{16.10}
> $$
> 2. **连续无平局锐利上界**：若 $S_1,\dots,S_{n+1}$ 几乎必然两两互异，则覆盖率精确等于 $\frac{\lceil (n+1)(1-\alpha)\rceil}{n+1}$，从而严格夹逼于
>
> $$
> 1 - \alpha \le {\mathbb{P}}\bigl(Y_{n+1}\in C(X_{n+1})\bigr) < 1 - \alpha + \frac{1}{n+1}.
> $$

**证明要点（含任意平局与无平局上界的完整证明见习题 16.4）.** 因得分映射 $s$ 仅依赖独立训练集 $\mathcal{D}_{\mathrm{tr}}$，随机向量 $(S_1,\dots,S_{n+1})$ 继承可交换性。记全集 $\{S_1,\dots,S_{n+1}\}$ 排序为 $v_1\le\cdots\le v_{n+1}$，校准集排序为 $u_1\le\cdots\le u_n$。核心确定性等价关系在于：无论是否存在平局，总有 $S_{n+1} \le u_k \iff S_{n+1} \le v_k$。给定无序多重集 $\{v_1,\dots,v_{n+1}\}$ 后，由可交换性知 $S_{n+1}$ 等概率落于 $n+1$ 个位置，满足 $v_j\le v_k$ 的位置至少有 $k$ 个（无平局时恰有 $k$ 个），从而覆盖概率至少为 $k/(n+1)\ge 1-\alpha$，无平局时精确等于 $k/(n+1) < 1-\alpha + \frac{1}{n+1}$。 $\blacksquare$

#### 例 16.17（异方差重尾回归中的标准与局部加权保形预测）

考虑异方差回归 $Y = \mu(X) + \sigma(X)\varepsilon$（误差 $\varepsilon$ 可重尾如 $t_4$ 分布）。若选用绝对残差得分 $s_1(x,y) = |y - \widehat{\mu}(x)|$，则 $C_1(x) = [\widehat{\mu}(x)-\widehat{q}_{1-\alpha},\, \widehat{\mu}(x)+\widehat{q}_{1-\alpha}]$ 虽严格保证边缘覆盖率 $\ge 1-\alpha$，却具有恒定半宽：在噪声小的区域过度保守，而在高噪声尾部严重欠覆盖。若在训练集上同时拟合残差尺度估计 $\widehat{\sigma}(x) > 0$ 并改用**局部加权得分** $s_2(x,y) = |y - \widehat{\mu}(x)| / \widehat{\sigma}(x)$，所得区间 $C_2(x) = [\widehat{\mu}(x)-\widehat{q}_{1-\alpha}\widehat{\sigma}(x),\, \widehat{\mu}(x)+\widehat{q}_{1-\alpha}\widehat{\sigma}(x)]$ 不仅保持定理 16.16 的精确有限样本边缘覆盖，而且宽度随局部噪声自适应伸缩，在尺度估计准确时有望改善局部覆盖，但不保证条件覆盖或平均区间长度一定改善。

> [!WARNING] 可选窥探的假阳性陷阱与保形预测的边缘/条件覆盖之辨
> 在实验推断与不确定性量化实践中有两类高频概念误区：
>
> 1. **反复使用固定样本量的检验**：以本节正态均值检验为例，若在首次出现 $p_t\le 0.05$ 时停止并报告显著，则即使零假设为真，随监测时长趋于无穷，假阳性率也会趋于 $100\%$。有限次监测的错误率取决于检验及监测方案。可用 e-过程或随时有效置信序列控制任意停时下的第一类错误率。
> 2. **边缘覆盖不等价于逐点条件覆盖**：定理 16.16 保证的是对测试点 $(X_{n+1}, Y_{n+1})$ 联合分布平均的*边缘覆盖* ${\mathbb{P}}(Y_{n+1}\in C(X_{n+1}))\ge 1-\alpha$，而非对每个 $x$ 成立的*条件覆盖* ${\mathbb{P}}(Y_{n+1}\in C(x)\mid X_{n+1}=x)\ge 1-\alpha$（对连续特征无分布假设下非平凡有限宽条件覆盖已被证明不可实现）。此外，若测试分布偏离校准分布（协变量或概念漂移），可交换性破坏可能使覆盖保证失效，需借助似然比加权保形或在线保形校准加以修正。

## 16.4 数值实验：可选窥探、Knockoff 筛选与保形回归

本节以自包含 Python（NumPy/SciPy，固定随机种子）一次性完成三大核心现象的定量验证：(a) 模拟 $1000$ 条零假设样本流上的可选窥探（$t=10,\dots,500$），对比固定水平双侧 $t$-检验与 Ville 高斯混合鞅 e-过程的假阳性率；(b) 在 AR(1) 相关高斯设计矩阵（$n=300, p=60, \rho=0.60, s=12, q=0.20$）下对比全模型 OLS 的 BH、BY 与基于 FISTA Lasso 的 Model-X Knockoff+ 的经验 FDR 与功效；(c) 在异方差重尾（$t_4$ 误差）回归上对比标准与局部加权分裂保形预测的边缘覆盖率、高噪尾部覆盖率及平均区间长度。

### 可选窥探 e-过程、相关特征 Knockoff+ 与异方差保形预测

```python
import numpy as np
from scipy import stats

rng = np.random.default_rng(16)

# (a) 可选窥探: 1000 次零假设路径比较固定 t 检验与 Ville e 过程
M_sim, T_max, alpha, rho2 = 1000, 500, 0.05, 0.05
X_seq = rng.normal(0.0, 1.0, size=(M_sim, T_max))
cs = np.cumsum(X_seq, axis=1)
cs2 = np.cumsum(X_seq ** 2, axis=1)
idx = np.arange(9, T_max)
ts = (idx + 1).astype(float)
mu_t = cs[:, idx] / ts
s2_t = (cs2[:, idx] - ts * mu_t ** 2) / (ts - 1.0)
t_stat = np.abs(mu_t) / np.sqrt(s2_t / ts)
t_crit = stats.t.ppf(1.0 - alpha / 2.0, df=ts - 1.0)
fpr_t = float(np.mean(np.any(t_stat > t_crit, axis=1)))
den = 1.0 + ts * rho2
log_e = -0.5 * np.log(den) + 0.5 * rho2 * (
    cs[:, idx] ** 2
) / den
fpr_e = float(np.mean(np.any(
    log_e >= np.log(1.0 / alpha), axis=1
)))
assert fpr_t > 0.25 and fpr_e <= alpha
print(f"(a) Peeking FPR: t-test={fpr_t:.3f} "
      f"e-proc={fpr_e:.3f}")

# (b) 相关设计下 BH, BY 与 Model-X Knockoff+ 对比
n, p, s_tr, q, trials = 300, 60, 12, 0.20, 60
ii, jj = np.indices((p, p))
Sig = 0.60 ** np.abs(ii - jj)
L_sig = np.linalg.cholesky(Sig)
Sig_inv = np.linalg.inv(Sig)
sv = min(1.0, 1.98 * float(np.linalg.eigvalsh(Sig)[0]))
S_v = np.full(p, sv)
P_ko = np.eye(p) - Sig_inv * S_v
V_ko = 2.0 * np.diag(S_v) - (
    S_v[:, None] * Sig_inv * S_v[None, :]
)
L_ko = np.linalg.cholesky(
    0.5 * (V_ko + V_ko.T) + 1e-10 * np.eye(p)
)

def fista_lasso(Z, y, lam, n_it=60):
    G = (Z.T @ Z) / len(y)
    c = (Z.T @ y) / len(y)
    step = 1.0 / (float(np.linalg.eigvalsh(G)[-1]) + 1e-8)
    thr = lam * step
    x = np.zeros(Z.shape[1])
    z, tf = x.copy(), 1.0
    for _ in range(n_it):
        u = z - step * (G @ z - c)
        xn = np.sign(u) * np.maximum(np.abs(u) - thr, 0.0)
        tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * tf * tf))
        z = xn + ((tf - 1.0) / tn) * (xn - x)
        x, tf = xn, tn
    return x

def bh_sel(pvals, q_eff):
    m = len(pvals)
    ord_i = np.argsort(pvals)
    grid_q = (np.arange(1, m + 1) / m) * q_eff
    hits = np.where(pvals[ord_i] <= grid_q)[0]
    sel = np.zeros(m, dtype=bool)
    if len(hits) > 0:
        sel[ord_i[: hits[-1] + 1]] = True
    return sel

def ko_plus(W, q_lvl):
    nz = np.abs(W[W != 0.0])
    for t in np.sort(np.unique(nz)):
        ratio = (1 + int(np.sum(W <= -t))) / max(
            int(np.sum(W >= t)), 1
        )
        if ratio <= q_lvl:
            return W >= t
    return np.zeros(len(W), dtype=bool)

beta = np.zeros(p)
beta[:s_tr] = 0.30
is_null = beta == 0.0
H_p = float(np.sum(1.0 / np.arange(1, p + 1)))
stat = {"BH": [], "BY": [], "KO+": []}
for _ in range(trials):
    X = rng.normal(size=(n, p)) @ L_sig.T
    y = X @ beta + rng.normal(size=n)
    XtXi = np.linalg.inv(X.T @ X)
    bh = XtXi @ (X.T @ y)
    s2 = float(np.sum((y - X @ bh) ** 2) / (n - p))
    se = np.sqrt(s2 * np.diag(XtXi))
    pv = 2.0 * stats.t.sf(np.abs(bh) / se, df=n - p)
    Xk = X @ P_ko + rng.normal(size=(n, p)) @ L_ko.T
    th = fista_lasso(np.hstack([X, Xk]), y, lam=0.08)
    W = np.abs(th[:p]) - np.abs(th[p:])
    for nm, sel in (
        ("BH", bh_sel(pv, q)),
        ("BY", bh_sel(pv, q / H_p)),
        ("KO+", ko_plus(W, q)),
    ):
        r = int(np.sum(sel))
        fdp = int(np.sum(sel & is_null)) / max(r, 1)
        pwr = int(np.sum(sel & (~is_null))) / s_tr
        stat[nm].append((fdp, pwr))

for nm in ("BH", "BY", "KO+"):
    arr = np.array(stat[nm])
    fdr_h, pwr_h = float(arr[:, 0].mean()), float(
        arr[:, 1].mean()
    )
    assert fdr_h <= q + 0.03
    print(f"(b) {nm:3s}: empFDR={fdr_h:.3f} "
          f"power={pwr_h:.3f}")

# (c) 异方差重尾回归上的分裂保形预测覆盖率检验
a_cp, n_tr, n_cal, n_te, n_rep = 0.10, 300, 300, 600, 60

def gen_het(m_pts):
    x = rng.uniform(-2.0, 2.0, size=m_pts)
    sig = 0.25 + 0.65 * np.abs(x)
    eps = rng.standard_t(df=4, size=m_pts) / np.sqrt(2.0)
    return x, np.sin(1.5 * x) + sig * eps

def feat(x):
    return np.column_stack(
        [np.ones_like(x), x, x ** 2, x ** 3, np.sin(x)]
    )

c_s, c_l, t_s, t_l, w_s, w_l = [], [], [], [], [], []
for _ in range(n_rep):
    xtr, ytr = gen_het(n_tr)
    Phi = feat(xtr)
    wm = np.linalg.lstsq(Phi, ytr, rcond=None)[0]
    rtr = np.abs(ytr - Phi @ wm)
    As = np.column_stack([np.ones_like(xtr), np.abs(xtr)])
    ws = np.linalg.lstsq(As, rtr, rcond=None)[0]
    xc, yc = gen_het(n_cal)
    xt, yt = gen_het(n_te)
    rc = np.abs(yc - feat(xc) @ wm)
    rt = np.abs(yt - feat(xt) @ wm)
    sc = np.maximum(0.1, ws[0] + ws[1] * np.abs(xc))
    st = np.maximum(0.1, ws[0] + ws[1] * np.abs(xt))
    k_i = int(np.ceil((n_cal + 1) * (1.0 - a_cp))) - 1
    qs = float(np.sort(rc)[k_i])
    ql = float(np.sort(rc / sc)[k_i])
    ins, inl = rt <= qs, rt <= ql * st
    hi = np.abs(xt) > 1.3
    c_s.append(float(ins.mean()))
    c_l.append(float(inl.mean()))
    t_s.append(float(ins[hi].mean()))
    t_l.append(float(inl[hi].mean()))
    w_s.append(2.0 * qs)
    w_l.append(float(np.mean(2.0 * ql * st)))

assert abs(np.mean(c_s) - 0.90) < 0.02
assert abs(np.mean(c_l) - 0.90) < 0.02
assert np.mean(t_l) > np.mean(t_s) + 0.08
print(f"(c) StdCP: cov={np.mean(c_s):.3f} "
      f"tail={np.mean(t_s):.3f} len={np.mean(w_s):.2f}")
print(f"    LocCP: cov={np.mean(c_l):.3f} "
      f"tail={np.mean(t_l):.3f} len={np.mean(w_l):.2f}")
```

**实际运行输出与解读**：

```text
(a) Peeking FPR: t-test=0.416 e-proc=0.018
(b) BH : empFDR=0.171 power=0.878
(b) BY : empFDR=0.031 power=0.683
(b) KO+: empFDR=0.153 power=0.993
(c) StdCP: cov=0.902 tail=0.806 len=3.01
    LocCP: cov=0.900 tail=0.899 len=2.82
```

三组实验定量印证了本章理论：(a) 在 $500$ 步可选窥探下，传统 $5\%$ 水平 $t$-检验的假阳性率膨胀至 $41.6\%$，而 Ville 高斯混合鞅 e-过程严守 $1.8\% \le 5\%$；(b) 在 AR(1) 相关特征下，BY 受调和惩罚 $H_{60}\approx 4.68$ 拖累，功效降至 $0.683$，而 Model-X Knockoff+ 的经验 FDR 为 $0.153$，并达到 $0.993$ 的最高功效；(c) 异方差重尾回归上，两种保形预测的经验覆盖率（$0.902$ 与 $0.900$）均接近无平局时的理论边缘覆盖率 $271/301$，而局部加权得分将高噪尾部 $|X|>1.3$ 的覆盖率由 $0.806$ 修复至 $0.899$，同时还将平均区间宽度由 $3.01$ 缩减至 $2.82$。

> [!NOTE] 多维视角与跨卷贯通：凸对偶、鞅论停时与统计学习接口
> 本章表面横跨古典实验设计、高维多重检验与现代序贯/保形推断，实则由三条深层数学主线贯穿：
>
> 1. **凸对偶与锥规划视角**：Kiefer–Wolfowitz 等价定理是卷十第 11 章对数行列式凸规划 KKT 条件的直接化身，D/A/E-最优设计与 Knockoff 等权/SDP 对角矩阵 $2\Sigma-\operatorname{diag}(s)\succeq 0$ 的求解均落入半定规划框架，并与卷十第 11 章凸共轭和第 5 章信息几何中的 Fisher 信息阵遥相呼应。
> 2. **可选停时鞅的统一结构**：第 2 章的 Doob 可选停时定理在本章以三种形态反复登场——BH 过程与 Storey–BH 借*倒向停时鞅*从 $t=q$ 退扫至 $0$，Knockoff+ 借*符号对称倒向超鞅*从弱特征退扫至强特征，而 Ville 极大不等式与 e-过程借*正向非负超鞅*护航任意在线早停。
> 3. **因果设计与在线决策接口**：有限总体随机化设计与分层降方差向上承接第 15 章潜在结果因果推断，向下延伸至卷十第 14 章多臂老虎机与自适应试验分配；分裂保形预测与第 4 章亚高斯集中、第 6 章分布无关泛化界共同构成现代机器学习可靠性认证的理论基石。

## 本章习题

1. **16.1** **[基础]**  考虑设计区间 $\mathcal{X}=[-1,1]$ 上的二次多项式回归模型 $f(x)=(1, x, x^2)^T$（$p=3$）。利用定理 16.4（Kiefer–Wolfowitz 一般等价定理），计算设计 $\xi^* = \frac{1}{3}\delta_{-1} + \frac{1}{3}\delta_0 + \frac{1}{3}\delta_1$ 的信息阵 $M(\xi^*)$ 与标准化预测方差 $d(x,\xi^*)$，验证 $\xi^*$ 是 $[-1,1]$ 上唯一的 D-最优（亦即 G-最优）设计。
2. **16.2** **[基础]**  设 $\mathcal{P}_0$ 为零假设分布族。(a) 证明任意 e-值 $E$ 对任意 $\alpha\in(0,1)$ 均满足 $\sup_{P\in\mathcal{P}_0}{\mathbb{P}}_P(E\ge 1/\alpha)\le \alpha$；(b) 证明相互独立（或更一般地，序贯条件满足 $\mathbb{E}_P[E_k\mid\mathcal{F}_{k-1}]\le 1$）的 e-值乘积 $\prod_{k=1}^K E_k$ 仍为 e-值；(c) 证明在任意相依结构下 e-值的凸组合 $\sum_{k=1}^K w_k E_k$（$w_k\ge 0, \sum w_k = 1$）仍为 e-值，并构造具体反例说明两个 $\mathrm{Unif}[0,1]$ 的相依 $p$-值取算术平均 $\frac{p_1+p_2}{2}$ 可使 ${\mathbb{P}}(\frac{p_1+p_2}{2}\le \alpha) = 2\alpha > \alpha$（$\alpha\in(0,1/2]$）。
3. **16.3** **[进阶]**  设 $p_1,\dots,p_m$ 中真零 $p$-值 $\{p_i : i\in\mathcal{H}_0\}$ 相互独立、独立于 $\{p_j : j\notin\mathcal{H}_0\}$ 且满足超均匀性 $F_i(t)\coloneqq{\mathbb{P}}(p_i\le t)\le t$。在离散网格 $t_k = kq/m$（$k=1,\dots,m$）上构造完整倒向滤子 $\mathcal{H}_k \coloneqq \sigma(\{\mathbf{1}_{\{p_i\le t_j\}} : j\ge k,\, 1\le i\le m\})$ 与归一化过程 $\widetilde{M}_r \coloneqq \sum_{i\in\mathcal{H}_0} \mathbf{1}_{\{p_i\le t_{m-r}\}}/F_i(t_{m-r})$（规定 $F_i(t_{m-r})=0$ 时该项为 $0$，且 $\widetilde{M}_m \coloneqq 0$），完整证明：$\tau = m - k^*$ 为有界停时、$(\widetilde{M}_r)_{r=0}^m$ 为非负超鞅、BH 过程控制 $\mathrm{FDR}\le \frac{m_0}{m} q$，且当全部真零 $p_i\sim\mathrm{Unif}[0,1]$ 时等号精确成立。
4. **16.4** **[进阶]**  完整证明定理 16.16：设校准得分 $S_1,\dots,S_n$ 与测试得分 $S_{n+1}$ 可交换，$k = \lceil (n+1)(1-\alpha)\rceil \in \{1,\dots,n\}$，记校准集顺序统计量为 $u_1\le\cdots\le u_n$，全集 $\{S_1,\dots,S_{n+1}\}$ 顺序统计量为 $v_1\le\cdots\le v_{n+1}$。(a) 证明即使存在任意平局，等价关系 $S_{n+1}\le u_k \iff S_{n+1}\le v_k$ 恒成立，并由此导出有限样本下界 ${\mathbb{P}}(S_{n+1}\le u_k)\ge 1-\alpha$；(b) 证明当 $S_1,\dots,S_{n+1}$ 几乎必然两两互异时，覆盖概率精确等于 $\frac{k}{n+1}$，从而严格满足上界 ${\mathbb{P}}(S_{n+1}\le u_k) < 1-\alpha + \frac{1}{n+1}$。
5. **16.5** **[挑战]**  完整证明引理 16.10(2)（Barber–Candès Knockoff 超鞅引理）：在真零符号给定 $|W|$ 及非零符号后独立服从 $\mathrm{Unif}\{-1,+1\}$ 且 $|W_j|$ 无平局的假设下，分 $(k)\notin\mathcal{H}_0$、$(k)\in\mathcal{H}_0$ 且 $V^-(k)=0$、$(k)\in\mathcal{H}_0$ 且 $V^-(k)\ge 1$ 三种情形严格验证 $\mathbb{E}[M_{k-1}\mid\mathcal{F}_k] \le M_k$，并利用二项逆矩恒等式证明 $\mathbb{E}[M_m] = 1 - \mathbb{E}[2^{-N_0}] \le 1$（其中 $N_0 \coloneqq V^+(m) + V^-(m)$）。
6. **16.6** **[编程]**  编写自包含 Python 程序（仅用 NumPy），对多项式回归 $f(x)=(1, x, \dots, x^{p-1})^T$ 在 $[-1,1]$ 的离散网格 $\mathcal X$ 上（$p=3, 4, 5$）实现顶点交换结合乘性权迭代算法求解 D-最优设计 $\xi^*$，验证 Kiefer–Wolfowitz 定理的数值精度：最大标准化预测方差 $\max_{x\in\mathcal X} d(x,\xi^*)$ 与每个正权重支撑点处预测方差均收敛至参数维数 $p$（误差 $< 10^{-5}$），且在 $p=3$ 时精确重现习题 16.1 的支撑 $\{-1,0,1\}$ 与等权 $(1/3,1/3,1/3)$。
