# 第 10 章 高维数值积分、方差缩减、QMC 与不确定性量化（UQ）

> [!TIP] 克服维数灾难：从方差缩减到序贯贝叶斯同化
> 要对一个 $20$ 维单位超立方体上的物理响应函数求数值积分，即便在每个坐标轴上只取 $5$ 个高斯求积节点，张量积网格仍需要 $5^{20} \approx 9.5\times 10^{13}$ 次函数求值——即便每次计算仅耗 $1$ 微秒，总耗时仍以年计。相反，朴素 Monte Carlo 随机抽样的均方根误差按 $\sigma/\sqrt{N}$ 衰减，收敛阶与维数 $d$ 无关；但 $O(N^{-1/2})$ 意味着精度每提高 $10$ 倍样本量便需增加 $100$ 倍，若每次求值本身就是一次精细网格 PDE 或随机微分方程模拟，成本依然过高。
>
> 本章系统构建面向高维数值积分、随机仿真与不确定性量化（UQ）的现代计算体系：
>
> 1. **方差缩减与多层耦合**：建立重要性采样、控制变量、分层抽样与多层蒙特卡洛（MLMC）的统一理论，完整证明将总计算复杂度从 $O(\varepsilon^{-3})$ 压降至 $O(\varepsilon^{-2})$ 的多层复杂度定理；
> 2. **准 Monte Carlo**（QMC）：以星差异度与 Hardy–Krause 变差证明一维 Koksma–Hlawka 不等式，并用 Sobol 低差异序列与随机置乱在光滑高维积分上突破 $O(N^{-1/2})$ 屏障；
> 3. **代理模型与序贯数据同化**：推导高斯过程（GP）后验与多项式混沌展开（PCE）的闭式统计量，再剖析粒子滤波的高维权重退化与集合卡尔曼滤波（EnKF）的协方差一致更新机制。

## 10.1 维数灾难、Monte Carlo、方差缩减与 MLMC 复杂度定理

考虑计算期望积分 $I \coloneqq \mathbb{E}_{X\sim p}[f(X)] = \int_{{\mathbb{R}}^d} f(x) p(x)\,\mathrm{d} x$，其中 $p$ 为 $d$ 维概率密度（或 $[0,1]^d$ 上均匀分布），$f\in L^2(p)$。若单位立方体上各方向的一维求积规则对 $C^r$ 光滑类有 $r$ 阶精度（如复合梯形取 $r=2$），则固定维数下张量积求积误差为 $O(m^{-r}) = O(N^{-r/d})$（$N = m^d$ 为总节点数）：当 $d$ 增大时，达到精度 $\varepsilon$ 所需的求值次数呈指数增长 $N = O(\varepsilon^{-d/r})$，称为**维数灾难**。

> [!NOTE] 定义 10.1（Monte Carlo 估计量与均方误差分解）
> 独立同分布抽取 $X_1,\dots,X_N \sim p$，定义**朴素 Monte Carlo 估计量** $\widehat{I}_N \coloneqq \frac{1}{N}\sum_{i=1}^N f(X_i)$。对任意（可能有偏的）随机估计量 $\widehat{I}$，其**均方误差**（MSE）精确分解为偏差平方与**抽样方差**之和：
>
> $$
> \mathrm{MSE}(\widehat{I}) \coloneqq \mathbb{E}\bigl[(\widehat{I} - I)^2\bigr]
>   = \bigl(\mathbb{E}[\widehat{I}] - I\bigr)^2 + \operatorname{Var}(\widehat{I}). \tag{10.1}
> $$
>
> 对无偏估计量 $\widehat{I}_N$，有 $\mathrm{MSE}(\widehat{I}_N) = \sigma^2 / N$（其中 $\sigma^2 \coloneqq \operatorname{Var}_p(f(X))$），从而均方根误差 $\mathrm{RMSE} = \sigma N^{-1/2}$ 的收敛阶独立于维数 $d$（但隐含常数 $\sigma$ 仍可能随 $d$ 迅速增长）。

既然 $N^{-1/2}$ 阶由中心极限定理锁定，降低 Monte Carlo 成本的核心途径便是大幅压低分子中的方差常数 $\sigma^2$。

> [!IMPORTANT] 命题 10.2（重要性采样（IS）与最优提议密度）
> 设提议概率密度 $q(x)$ 满足绝对连续支集条件：$q(x) > 0$ 对几乎处处满足 $f(x)p(x) \neq 0$ 的 $x$ 成立。记重要性权重 $w(x) \coloneqq p(x)/q(x)$，抽取 $Y_1,\dots,Y_N \stackrel{\mathrm{i.i.d.}}{\sim} q$，构造**重要性采样估计量**
>
> $$
> \widehat{I}_N^{\mathrm{IS}} \coloneqq \frac{1}{N}\sum_{i=1}^{N} f(Y_i)\,w(Y_i).
> $$
>
> 则：
>
> 1. $\widehat{I}_N^{\mathrm{IS}}$ 严格无偏，其单样本方差为 $\sigma_q^2 \coloneqq \int \frac{f(x)^2 p(x)^2}{q(x)}\,\mathrm{d} x - I^2$；
> 2. 当 $\mathbb{E}_p[|f(X)|]>0$ 时，在所有合法提议密度中极小化 $\sigma_q^2$ 的**唯一最优提议密度**为
>
> $$
> q^*(x) = \frac{|f(x)|\,p(x)}{\int |f(t)|\,p(t)\,\mathrm{d} t}, \tag{10.2}
> $$
>
>   对应的最小方差为 $\sigma_{q^*}^2 = \bigl(\mathbb{E}_p[|f(X)|]\bigr)^2 - I^2$；特别地，当 $f \ge 0$ 时 $\sigma_{q^*}^2 = 0$（单样本零方差估计）。

**证明.** (1) 由支集条件直接换元积分：

$$
\mathbb{E}_q\bigl[f(Y)w(Y)\bigr]
  = \int f(x)\frac{p(x)}{q(x)} q(x)\,\mathrm{d} x
  = \int f(x) p(x)\,\mathrm{d} x = I.
$$

同理二阶矩为 $\mathbb{E}_q[(f(Y)w(Y))^2] = \int \frac{f(x)^2 p(x)^2}{q(x)}\,\mathrm{d} x$，减去 $I^2$ 即得 $\sigma_q^2$。

(2) 对任意合法提议密度 $q$（$\int q(x)\,\mathrm{d} x = 1$），应用 Cauchy–Schwarz 不等式：

$$
\begin{aligned}
\left(\int |f(x)| p(x)\,\mathrm{d} x\right)^2
  &= \left(\int \frac{|f(x)|p(x)}{\sqrt{q(x)}}\cdot\sqrt{q(x)}\,\mathrm{d} x\right)^2 \\
  &\le \left(\int \frac{f(x)^2 p(x)^2}{q(x)}\,\mathrm{d} x\right)\left(\int q(x)\,\mathrm{d} x\right)
   = \mathbb{E}_q\bigl[(f(Y)w(Y))^2\bigr].
\end{aligned}
$$

两边同减 $I^2$ 即得 $\sigma_q^2 \ge (\mathbb{E}_p[|f|])^2 - I^2$。等号成立当且仅当 $\frac{|f(x)|p(x)}{\sqrt{q(x)}}$ 与 $\sqrt{q(x)}$ 几乎处处成比例，即 $q(x) \propto |f(x)|p(x)$，归一化后唯一给出 (10.2)。当 $f \ge 0$ 时 $\mathbb{E}_p[|f|] = I$，下界精确归零（当然计算 $q^*$ 的归一化常数恰等于原积分 $I$，故实际中需选取与 $|f|p$ 形状贴近且尾部更重的解析密度 $q$）。 $\blacksquare$

使用重要性采样需注意尾部与尺度匹配：若提议分布 $q$ 的尾部比目标 $p$ 更轻，或者在高维空间中仅有轻微尺度失配，权重方差也可能极大乃至无穷。

#### 例 10.3（反例：高维重要性采样的有效样本量（ESS）指数衰减）

在 $p$ 对 $q$ 绝对连续时，为衡量带权样本 $\{w_i = w(Y_i)\}_{i=1}^N$（归一化权重 $\tilde{w}_i \coloneqq w_i / \sum_{j=1}^N w_j$）的实际信息量，定义**有效样本量**（effective sample size）：

$$
\mathrm{ESS} \coloneqq \frac{\bigl(\sum_{i=1}^N w_i\bigr)^2}{\sum_{i=1}^N w_i^2}
  = \frac{1}{\sum_{i=1}^N \tilde{w}_i^2},
  \qquad \frac{\mathrm{ESS}}{N} \xrightarrow{N\to\infty} \frac{1}{\mathbb{E}_q[w(Y)^2]}.
$$

考虑 $d$ 维标准高斯目标 $p = \mathcal{N}(0, I_d)$ 与各向同性缩放提议 $q = \mathcal{N}(0, \sigma^2 I_d)$。直接计算权重二阶矩积分：

$$
\mathbb{E}_q\bigl[w(Y)^2\bigr]
  = \int_{{\mathbb{R}}^d} \frac{p(x)^2}{q(x)}\,\mathrm{d} x
  = \left[\frac{\sigma}{\sqrt{2\pi}} \int_{{\mathbb{R}}}
    \exp\!\left(-\frac{2\sigma^2 - 1}{2\sigma^2} x^2\right)\mathrm{d} x\right]^d.
$$

当 $\sigma^2 \le \frac{1}{2}$ 时指数系数非正，积分发散为 $+\infty$（权重方差无穷大）；当 $\sigma^2 > \frac{1}{2}$ 时，高斯积分给出精确闭式

$$
\mathbb{E}_q\bigl[w(Y)^2\bigr] = \left(\frac{\sigma^4}{2\sigma^2 - 1}\right)^{d/2},
  \qquad
  \frac{\mathrm{ESS}}{N} \approx \left(\frac{2\sigma^2 - 1}{\sigma^4}\right)^{d/2}. \tag{10.3}
$$

由于不等式 $\sigma^4 - (2\sigma^2 - 1) = (\sigma^2 - 1)^2 > 0$（对一切 $\sigma \neq 1$），底数严格小于 $1$，有效样本占比的大样本极限随维数 $d$ **指数衰减**。例如仅 $20\%$ 的标准差偏差（$\sigma = 1.2$），在 $d=100$ 维下即有 $\frac{\mathrm{ESS}}{N} \approx (1.88/2.0736)^{50} \approx 7.4\times 10^{-3}$；若 $\sigma = 1.5$、$d=100$，则 $\frac{\mathrm{ESS}}{N} \approx 9.7\times 10^{-9}$。把这一极限比例直接乘以一亿会得到不足 $1$ 的数，而有限样本总有 $\mathrm{ESS}\ge1$。这说明极度失配时不能把大样本近似外推到这样的样本量。

与改变抽样分布的重要性采样不同，**控制变量**、**对偶变量**与**分层抽样**在不改变目标分布的前提下利用先验解析信息与对称性安全降噪。

> [!IMPORTANT] 命题 10.4（控制变量、对偶采样与分层抽样方差缩减）
> 设目标随机变量 $X = f(U)$ 具有有限非零方差 $\operatorname{Var}(X)$。
>
> 1. **控制变量**：若存在与 $X$ 相关且精确均值 $\mu_Z \coloneqq \mathbb{E}[Z]$ 已知的随机变量 $Z$（$\operatorname{Var}(Z)>0$），定义无偏控制估计 $X_c \coloneqq X - c(Z - \mu_Z)$。当系数取最优值 $c^* \coloneqq \operatorname{Cov}(X,Z)/\operatorname{Var}(Z)$ 时，方差达最小：
>
> $$
> \operatorname{Var}(X_{c^*}) = \bigl(1 - \rho_{XZ}^2\bigr)\operatorname{Var}(X),
>     \qquad \rho_{XZ} \coloneqq \frac{\operatorname{Cov}(X,Z)}{\sqrt{\operatorname{Var}(X)\operatorname{Var}(Z)}}.
> $$
> 2. **对偶采样**：若 $(X, \tilde{X})$ 同分布（如 $U\sim\mathrm{Unif}(0,1)^d$ 对应 $\tilde{U}=\mathbf{1}-U$），则配对均值 $\frac{1}{2}(X+\tilde{X})$ 的方差为 $\frac{1}{2}(\operatorname{Var}(X)+\operatorname{Cov}(X,\tilde{X}))$；只要 $\operatorname{Cov}(X,\tilde{X}) < 0$（例如一维均匀变量配 $1-U$ 且 $f$ 单调、方差非零时），即严格优于两次独立抽样。
> 3. **分层抽样**：将样本空间划分为互不相交的 $K$ 层 $A_1,\dots,A_K$（概率 $p_k=\mathbb{P}(U\in A_k)$，层内条件均值 $\mu_k$、条件方差 $\sigma_k^2$），在第 $k$ 层独立抽取 $N_k$ 个样本。按比例分配 $N_k = p_k N$ 时，分层估计 $\widehat{I}_{\mathrm{strat}} \coloneqq \sum_{k=1}^K p_k \overline{X}_k$ 的方差严格不超过朴素 MC：
>
> $$
> \operatorname{Var}(\widehat{I}_{\mathrm{strat}})
>     = \frac{1}{N}\sum_{k=1}^{K} p_k \sigma_k^2
>     = \frac{\operatorname{Var}(X) - \sum_{k=1}^K p_k (\mu_k - I)^2}{N}
>     \le \frac{\operatorname{Var}(X)}{N};
> $$
>
>   进一步，设各层方差非零并暂不考虑整数约束，按 Neyman 最优分配 $N_k \propto p_k \sigma_k$ 可使方差降至 $\frac{1}{N}\bigl(\sum_{k=1}^K p_k \sigma_k\bigr)^2$。

**证明.** (1) 展开二次函数 $\operatorname{Var}(X_c) = \operatorname{Var}(X) - 2c\operatorname{Cov}(X,Z) + c^2\operatorname{Var}(Z)$，配方得

$$
\operatorname{Var}(X_c) = \operatorname{Var}(Z)\Bigl(c - \frac{\operatorname{Cov}(X,Z)}{\operatorname{Var}(Z)}\Bigr)^2
  + \operatorname{Var}(X)\bigl(1 - \rho_{XZ}^2\bigr),
$$

立见 $c=c^*$ 唯一极小化方差。实际中用独立预抽样估计 $c^*$ 以避免引入微小相关偏差。

(2) 由 $\operatorname{Var}(\frac{X+\tilde{X}}{2}) = \frac{1}{4}(\operatorname{Var}(X)+\operatorname{Var}(\tilde{X})+2\operatorname{Cov}(X,\tilde{X})) = \frac{1}{2}(\operatorname{Var}(X)+\operatorname{Cov}(X,\tilde{X}))$ 直接得出。

(3) 记分层指标随机变量 $S\in\{1,\dots,K\}$（$\mathbb{P}(S=k)=p_k$）。由全方差定律（条件方差分解）：

$$
\operatorname{Var}(X) = \mathbb{E}[\operatorname{Var}(X\mid S)] + \operatorname{Var}(\mathbb{E}[X\mid S])
  = \sum_{k=1}^{K} p_k \sigma_k^2 + \sum_{k=1}^{K} p_k (\mu_k - I)^2.
$$

由于层间独立，$\operatorname{Var}(\widehat{I}_{\mathrm{strat}}) = \sum_{k=1}^K p_k^2 \frac{\sigma_k^2}{N_k}$。代入 $N_k = p_k N$ 恰消去层间方差 $\operatorname{Var}(\mathbb{E}[X\mid S]) \ge 0$；对一般分配 $\sum_k N_k = N$ 应用 Cauchy–Schwarz 不等式 $\bigl(\sum_k p_k\sigma_k\bigr)^2 \le \bigl(\sum_k \frac{p_k^2\sigma_k^2}{N_k}\bigr)\bigl(\sum_k N_k\bigr)$ 即得 Neyman 最优分配 $N_k \propto p_k \sigma_k$。 $\blacksquare$

在随机微分方程（SDE）或含随机系数的 PDE 仿真中，样本 $P$ 本身需要以离散步长 $h_\ell = M^{-\ell} h_0$（$\ell=0,1,\dots,L$）数值近似为 $P_\ell$。若只在最细层 $L$ 上直接做单层 Monte Carlo，既需要足够小的 $h_L$ 控制离散偏差，又需要 $N = O(\varepsilon^{-2})$ 条昂贵细网格样本控制抽样方差，总成本往往高达 $O(\varepsilon^{-3})$。**多层蒙特卡洛**（MLMC）将控制变量递归推广到网格层级，显著降低了达到目标精度所需的总计算复杂度。

> [!NOTE] 定义 10.5（多层蒙特卡洛（MLMC）耦合估计量）
> 对逐步加密的近似序列 $P_0, P_1, \dots, P_L$，利用期望的线性望远镜恒等式：
>
> $$
> \mathbb{E}[P_L] = \mathbb{E}[P_0] + \sum_{\ell=1}^{L} \mathbb{E}\bigl[P_\ell - P_{\ell-1}\bigr].
> $$
>
> 置 $Y_0 \coloneqq P_0$，$Y_\ell \coloneqq P_\ell - P_{\ell-1}$（$\ell \ge 1$），关键要求在**同一层 $\ell$ 内部用同一随机样本（如相同布朗路径或相同随机介质场）强耦合计算 $P_\ell$ 与 $P_{\ell-1}$**，而在不同层之间独立抽样。在第 $\ell$ 层独立抽取 $N_\ell$ 个耦合样本构成 **MLMC 估计量**：
>
> $$
> \widehat{P}_{\mathrm{ML}} \coloneqq \sum_{\ell=0}^{L} \frac{1}{N_\ell}\sum_{i=1}^{N_\ell} Y_\ell^{(i)}.
> $$
>
> 其均方误差满足 $\mathrm{MSE}(\widehat{P}_{\mathrm{ML}}) = \bigl(\mathbb{E}[P_L - P]\bigr)^2 + \sum_{\ell=0}^L \frac{V_\ell}{N_\ell}$（$V_\ell \coloneqq \operatorname{Var}(Y_\ell)$），总期望计算成本为 $C_{\mathrm{tot}} = \sum_{\ell=0}^L N_\ell C_\ell$（$C_\ell$ 为第 $\ell$ 层单样本成本）。

> [!IMPORTANT] 定理 10.6（多层蒙特卡洛复杂度定理）
> 设近似序列 $\{P_\ell\}_{\ell\ge 0}$ 与耦合差值 $Y_\ell = P_\ell - P_{\ell-1}$ 满足存在常数 $\alpha, \beta, \gamma > 0$（$\alpha \ge \frac{1}{2}\min(\beta, \gamma)$）与 $c_1, c_2, c_3 > 0$，使得对所有层 $\ell \ge 0$（步长 $h_\ell = 2^{-\ell}$）：
>
> 1. 弱收敛偏差界：$\bigl|\mathbb{E}[P_\ell - P]\bigr| \le c_1 2^{-\alpha \ell}$；
> 2. 层差方差衰减：$V_\ell \coloneqq \operatorname{Var}(Y_\ell) \le c_2 2^{-\beta \ell}$；
> 3. 单样本计算成本：$C_\ell \le c_3 2^{\gamma \ell}$。
>
> 则对任意容差 $\varepsilon \in (0, e^{-1})$，存在总层数 $L$ 与整数样本量 $\{N_\ell\}_{\ell=0}^L$，使 $\mathrm{MSE}(\widehat{P}_{\mathrm{ML}}) \le \varepsilon^2$，且总计算成本满足精确的三区态复杂度界：
>
> $$
> C_{\mathrm{tot}} \le c_4
>   \begin{cases}
>     \varepsilon^{-2}, & \beta > \gamma, \\[2pt]
>     \varepsilon^{-2}(\log \varepsilon)^2, & \beta = \gamma, \\[2pt]
>     \varepsilon^{-2 - (\gamma - \beta)/\alpha}, & \beta < \gamma.
>   \end{cases} \tag{10.4}
> $$
>
> 特别地，当单层精度为 $1$ 阶（$\alpha=1$）、单样本成本反比于步长（$\gamma=1$）时：单层 MC 成本为 $O(\varepsilon^{-2-\gamma/\alpha}) = O(\varepsilon^{-3})$；而采用强 $1$ 阶耦合格式（如 Milstein 格式满足 $\beta = 2 > \gamma = 1$）时，MLMC 直接将总复杂度从 $O(\varepsilon^{-3})$ 降至与无离散偏差 MC 同阶的最优 $O(\varepsilon^{-2})$。

**证明.** 将总均方误差预算 $\varepsilon^2$ 平分为偏差平方 $\le \frac{1}{2}\varepsilon^2$ 与抽样方差 $\le \frac{1}{2}\varepsilon^2$ 两半。

**第一步：确定最细层数 $L$**。选最小非负整数 $L$ 使 $c_1 2^{-\alpha L} \le \varepsilon/\sqrt{2}$，即

$$
L \coloneqq \max\!\left\{0,\ \left\lceil \frac{\log_2(\sqrt{2} c_1 \varepsilon^{-1})}{\alpha} \right\rceil\right\},
$$

由此立得 $(\mathbb{E}[P_L - P])^2 \le \frac{1}{2}\varepsilon^2$，且由 $\varepsilon<e^{-1}<1$ 有 $2^{\alpha L} \le \max(1,\, 2^\alpha \sqrt{2} c_1)\,\varepsilon^{-1}$。

**第二步：最优样本分配**。先将 $N_\ell$ 放宽为正实数，极小化成本 $\sum_{\ell=0}^L N_\ell C_\ell$ 且满足 $\sum_{\ell=0}^L V_\ell / N_\ell \le \frac{1}{2}\varepsilon^2$。由 Cauchy–Schwarz 不等式：

$$
\left(\sum_{\ell=0}^{L} \sqrt{V_\ell C_\ell}\right)^2
  = \left(\sum_{\ell=0}^{L} \sqrt{\frac{V_\ell}{N_\ell}}\sqrt{N_\ell C_\ell}\right)^2
  \le \left(\sum_{\ell=0}^{L} \frac{V_\ell}{N_\ell}\right)
      \left(\sum_{\ell=0}^{L} N_\ell C_\ell\right),
$$

对 $V_\ell, C_\ell > 0$，等号成立当且仅当 $N_\ell$ 正比于 $\sqrt{V_\ell / C_\ell}$。为避免个别层出现 $V_\ell = 0$ 导致 $N_\ell = 0$ 或除零，改用严格正上界 $\widetilde{V}_\ell \coloneqq c_2 2^{-\beta\ell}$、$\widetilde{C}_\ell \coloneqq c_3 2^{\gamma\ell}$ 并记 $S_L \coloneqq \sum_{j=0}^L \sqrt{\widetilde{V}_j \widetilde{C}_j} > 0$，取向上取整的正整数样本量

$$
N_\ell \coloneqq \left\lceil 2\varepsilon^{-2} S_L \sqrt{\frac{\widetilde{V}_\ell}{\widetilde{C}_\ell}} \right\rceil \ge 1.
$$

代入抽样方差立得 $\sum_{\ell=0}^L \frac{V_\ell}{N_\ell} \le \sum_{\ell=0}^L \frac{\widetilde{V}_\ell}{N_\ell} \le \frac{\varepsilon^2}{2 S_L}\sum_{\ell=0}^L \sqrt{\widetilde{V}_\ell \widetilde{C}_\ell} = \frac{1}{2}\varepsilon^2$，故总均方误差 $\mathrm{MSE} \le \frac{1}{2}\varepsilon^2 + \frac{1}{2}\varepsilon^2 = \varepsilon^2$。

**第三步：三区态总成本估计**。由 $\lceil x \rceil \le x + 1$ 与 $C_\ell \le \widetilde{C}_\ell$，总成本上界为

$$
C_{\mathrm{tot}} = \sum_{\ell=0}^{L} N_\ell C_\ell
  \le 2\varepsilon^{-2} S_L^2 + \sum_{\ell=0}^{L} C_\ell.
$$

先估计取整余项 $\sum_{\ell=0}^L C_\ell \le c_3 \sum_{\ell=0}^L 2^{\gamma\ell} = O(2^{\gamma L}) = O(\varepsilon^{-\gamma/\alpha})$；因题设 $\alpha \ge \frac{1}{2}\min(\beta,\gamma)$，容易验证 $\gamma/\alpha \le 2 + \max(0, \gamma-\beta)/\alpha$，故取整余项永远不超过主项 $2\varepsilon^{-2} S_L^2$ 的阶数。现估计关键几何级数 $S_L = \sqrt{c_2 c_3}\sum_{\ell=0}^L 2^{(\gamma - \beta)\ell / 2}$：

- 当 $\beta > \gamma$ 时，公比 $2^{-(\beta-\gamma)/2} < 1$，级数一致有界 $S_L \le \frac{\sqrt{c_2 c_3}}{1 - 2^{-(\beta-\gamma)/2}} = O(1)$，故 $C_{\mathrm{tot}} = O(\varepsilon^{-2})$；
- 当 $\beta = \gamma$ 时，每项为 $1$，故 $S_L \le \sqrt{c_2 c_3}(L+1) = O(\log \varepsilon^{-1})$，平方得 $C_{\mathrm{tot}} = O(\varepsilon^{-2}(\log\varepsilon)^2)$；
- 当 $\beta < \gamma$ 时，几何级数由末项主导：$S_L = O\bigl(2^{(\gamma-\beta)L/2}\bigr) = O\bigl(\varepsilon^{-(\gamma-\beta)/(2\alpha)}\bigr)$，平方乘 $\varepsilon^{-2}$ 即得 $C_{\mathrm{tot}} = O\bigl(\varepsilon^{-2-(\gamma-\beta)/\alpha}\bigr)$。

综上完整证得 (10.4)。 $\blacksquare$

> [!WARNING] MLMC 失去耦合与重要性采样过偏的隐蔽失效
> 1. **独立粗细样本使 MLMC 失效**：望远镜恒等式 $\mathbb{E}[P_L] = \mathbb{E}[P_0] + \sum_{\ell=1}^L \mathbb{E}[P_\ell - P_{\ell-1}]$ 仅靠期望线性性即可成立，但若在层 $\ell$ 内用*独立*随机数分别模拟 $P_\ell$ 与 $P_{\ell-1}$，则层差方差变为 $\operatorname{Var}(P_\ell)+\operatorname{Var}(P_{\ell-1}) = O(1)$（即 $\beta = 0$），不仅没有加速效果，反而慢于单层 MC。对第 7 章的 SDE 路径，正确耦合方式是先生成细步布朗增量 $\delta W_k$，再把相邻两步增量相加作为粗步布朗增量 $\Delta W = \delta W_{2k} + \delta W_{2k+1}$，严格保持边缘分布且使路径强贴合。
> 2. **稀有事件过度平移提议分布**：对标准正态尾概率 $\mathbb{P}(X>5)$ 采用平移提议 $\mathcal{N}(\mu,1)$ 时，取 $\mu=5$ 可将方差压缩约 $61.45$ 万倍；但若过度取 $\mu=10$ 追求近 $100\%$ 命中率，反而把权重最大的临界区 $x\approx 5^+$ 推入提议分布遥远的左尾，导致权重出现大幅尖峰、方差剧烈反弹逾 $2\times 10^5$ 倍。

## 10.2 准 Monte Carlo：星差异、Sobol 序列与 Koksma–Hlawka 不等式

朴素 Monte Carlo 的独立随机点不可避免地产生局部团簇与空洞，导致经验分布与均匀分布的偏差停留在 $O(N^{-1/2})$。**准 Monte Carlo**（QMC）以精心构造的确定性**低差异点集** $x_1,\dots,x_N \in [0,1)^d$ 替代伪随机数，削弱团簇空洞的影响，对固定维数、有限变差的被积函数可将收敛阶提升至近 $O(N^{-1})$。

> [!NOTE] 定义 10.7（局部差异、星差异度与 Hardy–Krause 变差）
> 给定点集 $\mathcal{P}_N = \{x_1,\dots,x_N\} \subset [0,1)^d$。对任意 anchored 长方体 $[0, a) \coloneqq \prod_{j=1}^d [0, a_j)$（$a\in[0,1]^d$），定义**局部差异函数**与**星差异度**（star discrepancy）为
>
> $$
> \delta_N(a) \coloneqq \frac{1}{N}\sum_{i=1}^{N} \mathbf{1}_{[0,a)}(x_i) - \prod_{j=1}^{d} a_j,
>   \qquad
>   D_N^*(\mathcal{P}_N) \coloneqq \sup_{a \in [0,1]^d} \bigl|\delta_N(a)\bigr|.
> $$
>
> 一维下 $D_N^*$ 恰是经验分布与均匀分布之间的 Kolmogorov–Smirnov 距离。对函数 $f:[0,1]^d\to{\mathbb{R}}$，一维总变差为 $V(f) = \int_0^1 |f'(x)|\,\mathrm{d} x$（若 $f\in C^1$）；高维下将 $f$ 沿所有非空坐标子集 $u \subseteq \{1,\dots,d\}$（其余坐标锚定在 $1$）的混合偏导数绝对积分求和，定义 **Hardy–Krause 变差**（当 $f$ 混合偏导连续时）：
>
> $$
> V_{\mathrm{HK}}(f) \coloneqq \sum_{\emptyset \neq u \subseteq \{1,\dots,d\}}
>   \int_{[0,1]^{|u|}} \left|\frac{\partial^{|u|} f(x_u : \mathbf{1}_{-u})}{\partial x_u}\right|\mathrm{d} x_u.
> $$

下面的经典误差界将数值积分误差完全解耦为“点集的几何均匀度 $D_N^*$”与“被积函数的光滑波动度 $V_{\mathrm{HK}}(f)$”两个独立因子的乘积。

> [!IMPORTANT] 定理 10.8（Koksma–Hlawka 不等式）
> 设 $\mathcal{P}_N = \{x_1,\dots,x_N\} \subset [0,1)^d$，被积函数 $f:[0,1]^d\to{\mathbb{R}}$ 具有有限 Hardy–Krause 变差 $V_{\mathrm{HK}}(f) < \infty$。则准 Monte Carlo 积分误差满足确定性最坏情况上界：
>
> $$
> \left|\frac{1}{N}\sum_{i=1}^{N} f(x_i) - \int_{[0,1]^d} f(x)\,\mathrm{d} x\right|
>   \le V_{\mathrm{HK}}(f)\,D_N^*(\mathcal{P}_N). \tag{10.5}
> $$
>
> 特别地，当 $d=1$ 且 $f\in C^1([0,1])$ 时，精确成立积分恒等式
>
> $$
> \frac{1}{N}\sum_{i=1}^{N} f(x_i) - \int_0^1 f(x)\,\mathrm{d} x
>   = -\int_0^1 \delta_N(x)\,f'(x)\,\mathrm{d} x. \tag{10.6}
> $$

**证明.** 下面证明一维 $C^1$ 情形（高维情形通过沿各维依次应用分部积分与包含排斥恒等式归纳可得）。不妨按升序重排节点：$0 \eqqcolon x_0 \le x_1 \le x_2 \le \dots \le x_N \le x_{N+1} \coloneqq 1$。首先对精确积分分部积分：

$$
\int_0^1 f(x)\,\mathrm{d} x
  = \bigl[x f(x)\bigr]_0^1 - \int_0^1 x f'(x)\,\mathrm{d} x
  = f(1) - \int_0^1 x f'(x)\,\mathrm{d} x.
$$

其次对样本平均应用离散**分部求和**（Abel 变换，利用 $x_{N+1}=1$ 且 $0\cdot(f(x_1)-f(x_0))=0$）：

$$
\frac{1}{N}\sum_{i=1}^{N} f(x_i)
  = f(1) - \sum_{i=0}^{N} \frac{i}{N}\bigl(f(x_{i+1}) - f(x_i)\bigr).
$$

将两式相减，常数项 $f(1)$ 精确抵消：

$$
\frac{1}{N}\sum_{i=1}^{N} f(x_i) - \int_0^1 f(x)\,\mathrm{d} x
  = \int_0^1 x f'(x)\,\mathrm{d} x - \sum_{i=0}^{N} \frac{i}{N}\int_{x_i}^{x_{i+1}} f'(x)\,\mathrm{d} x.
$$

观察每个半开子区间 $(x_i, x_{i+1}]$（$i=0,\dots,N$）：对任意 $x \in (x_i, x_{i+1}]$，落在 $[0, x)$ 内的节点恰为 $x_1,\dots,x_i$ 共 $i$ 个，故经验分布函数 $\widehat{F}_N(x) \coloneqq \frac{1}{N}\sum_{k=1}^N \mathbf{1}_{[0,x)}(x_k) = \frac{i}{N}$ 在 $(x_i, x_{i+1}]$ 上取常值（仅在至多有限个重合点处测度为零不影响 Lebesgue 积分）。从而第二项精确等于 $\int_0^1 \widehat{F}_N(x) f'(x)\,\mathrm{d} x$。合并两积分，利用 $\delta_N(x) = \widehat{F}_N(x) - x$ 立得恒等式 (10.6)。最后两端取绝对值并应用 $L^\infty$–$L^1$ Hölder 不等式：

$$
\left|\int_0^1 \delta_N(x) f'(x)\,\mathrm{d} x\right|
  \le \sup_{x\in[0,1]} |\delta_N(x)| \int_0^1 |f'(x)|\,\mathrm{d} x
  = D_N^*(\mathcal{P}_N)\,V(f).
$$ $\blacksquare$

> [!IMPORTANT] 命题 10.9（Sobol 低差异数字序列与随机置乱 QMC）
> 1. **低差异阶**：对任意固定维数 $d$，存在显式构造的无穷序列（如互素进制数字反射的 Halton 序列，以及基于 $\mathbb{F}_2$ 本原多项式方向数按二进制位异或构造的 **Sobol 序列**），其前 $N$ 点满足星差异度上界
>
> $$
> D_N^* = O\!\left(\frac{(\log N)^d}{N}\right).
> $$
>
>   Sobol 序列构成二进制 $(t,m,d)$-网，因此使用时应按 $2$ 的整数次幂 $N = 2^m$ 整块取点，以保持每个基本二进超矩形内精确的点数均衡性。
> 2. **随机置乱 QMC**（RQMC）：纯确定性 QMC 难以估计单次积分误差（Koksma–Hlawka 界过松且 $V_{\mathrm{HK}}(f)$ 难以计算）。对 Sobol 序列的数字位施加独立的随机嵌套置乱（scrambling），得到 $R$ 组独立随机点集 $\mathcal{P}_N^{(1)},\dots,\mathcal{P}_N^{(R)}$：每组内所有点保持低差异结构且单点严格服从 $\mathrm{Unif}([0,1]^d)$，因此各组均值 $\widehat{I}_N^{(r)}$ 严格无偏且可由组间样本方差估计标准误，独立重复次数充分大时可据此构造近似置信区间；对足够光滑的被积函数，随机置乱 Sobol 序列的 RMSE 甚至能从 $O(N^{-1+\epsilon})$ 进一步提升至 $O(N^{-3/2+\epsilon})$。

#### 例 10.10（四点中点集的星差异度与 Koksma–Hlawka 界的紧性）

考察一维 $N=4$ 等距中点集 $x_i = \frac{2i-1}{8}$（$i=1,2,3,4$）。在每个节点 $x_i$ 处，经验分布函数 $\widehat{F}_4(x)$ 跳跃 $+\frac{1}{4}$，在跳跃前后与均匀分布 $x$ 的偏差分别恰为 $-\frac{1}{8}$ 与 $+\frac{1}{8}$，其余区间内线性变化，故星差异度精确为 $D_4^* = \frac{1}{8}$（顺便注意，一维任何 $N$ 点集均满足下界 $D_N^* \ge \frac{1}{2N}$，中点集恰好达到该极小值）。

- 对光滑函数 $f(x)=x^2$（$V(f)=1$），Koksma–Hlawka 界给出误差 $\le \frac{1}{8} = 0.125$，而实际中点平均 $\frac{1+9+25+49}{256}=\frac{21}{64}$ 与精确值 $\frac{1}{3}$ 仅差 $\frac{1}{192} \approx 0.0052$（远小于最坏界）；
- 若取指示函数 $f(x)=\mathbf{1}_{[0,1/8)}(x)$（$V(f)=1$），四点全部落在该半开区间之外，样本均值为 $0$ 而真值为 $\frac{1}{8}$，误差恰等于 $\frac{1}{8} = V(f)D_4^*$，说明不等式 (10.5) 的常数 $1$ 不可再缩小。

## 10.3 不确定性量化与数据同化：GP、PCE、粒子滤波与 EnKF

当昂贵的物理仿真器 $u(\xi)$ 含随机输入参数 $\xi$（如不确定材料参数或边界条件）时，**不确定性量化**（UQ）旨在高效传播输入分布至输出统计量（前向 UQ），或在获得实时含噪观测流后动态更新系统状态后验（**数据同化**）。

> [!IMPORTANT] 定理 10.11（高斯过程（GP）后验预测分布与对数边缘似然）
> 称随机函数 $f:\mathcal{X}\to{\mathbb{R}}$ 服从均值为 $0$、正定协方差核函数为 $k(\cdot,\cdot)$ 的**高斯过程** $f \sim \mathcal{GP}(0, k)$，若对任意有限点集 $X=(x_1,\dots,x_n)$，函数值向量 $f(X)\sim \mathcal{N}(0, K)$（其中 $K_{ij} = k(x_i,x_j)$）。设观测数据满足 $y_i = f(x_i) + \varepsilon_i$（$\varepsilon_i \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, \sigma_n^2)$，噪声与 $f$ 独立），并记 $K_y \coloneqq K + \sigma_n^2 I_n\succ0$。则：
>
> 1. 在任意新测试点 $x_* \in \mathcal{X}$ 处，令 $k_* \coloneqq (k(x_1,x_*),\dots,k(x_n,x_*))^T$，后验条件预测分布精确为高斯分布 $f(x_*)\mid X, y \sim \mathcal{N}\bigl(\mu_*(x_*),\, \sigma_*^2(x_*)\bigr)$，其中
>
> $$
> \begin{align*}
> \mu_*(x_*) &= k_*^T K_y^{-1} y, \tag{10.7} \\
>     \sigma_*^2(x_*) &= k(x_*, x_*) - k_*^T K_y^{-1} k_*. \tag{10.8}
> \end{align*}
> $$
>
>   后验方差等于**先验方差** $k(x_*,x_*)$ 减去数据提供的二次型信息增益，严格非负且不直接依赖观测值 $y$；当 $x_*$ 远离训练点使 $k_* \to 0$ 时，预测自动平滑回归先验分布 $\mathcal{N}(0, k(x_*,x_*))$。
> 2. 观测数据的**对数边缘似然**（用于经梯度优化自动标定核超参数 $\theta$）具有闭式表达：
>
> $$
> \log p(y\mid X, \theta)
>     = -\frac{1}{2} y^T K_y^{-1} y - \frac{1}{2}\log\det K_y - \frac{n}{2}\log(2\pi), \tag{10.9}
> $$
>
>   前两项天然实现“数据拟合项”与“奥卡姆复杂度惩罚项”的自动平衡。

**证明.** (1) 由高斯过程定义及独立噪声假设，观测向量 $y$ 与待测值 $f_* \coloneqq f(x_*)$ 服从联合多元高斯分布

$$
\begin{pmatrix} y \\ f_* \end{pmatrix}
  \sim \mathcal{N}\!\left(0,\ \Sigma\right),
  \qquad
  \Sigma \coloneqq \begin{pmatrix} K_y & k_* \\ k_*^T & k_{**} \end{pmatrix},
  \quad k_{**} \coloneqq k(x_*, x_*).
$$

对块矩阵 $\Sigma$ 做上三角块消元（Schur 补分解）：定义 $s^2 \coloneqq k_{**} - k_*^T K_y^{-1} k_*$（由 $\Sigma \succeq 0$ 且 $K_y \succ 0$ 知 $s^2 \ge 0$），则

$$
\begin{pmatrix} I_n & 0 \\ -k_*^T K_y^{-1} & 1 \end{pmatrix}
  \begin{pmatrix} K_y & k_* \\ k_*^T & k_{**} \end{pmatrix}
  \begin{pmatrix} I_n & -K_y^{-1} k_* \\ 0 & 1 \end{pmatrix}
  = \begin{pmatrix} K_y & 0 \\ 0 & s^2 \end{pmatrix}.
$$

由此可见线性变换 $f_* - k_*^T K_y^{-1} y$ 与 $y$ 协方差为零，因联合高斯故两者**相互独立**，且 $f_* - k_*^T K_y^{-1} y \sim \mathcal{N}(0, s^2)$。在给定 $y$ 条件下，立得 $f_* \mid y \sim \mathcal{N}(k_*^T K_y^{-1} y,\, s^2)$，精确证出 (10.7)–(10.8)。

(2) 由于边缘分布为 $y \sim \mathcal{N}(0, K_y)$，直接取多元高斯密度函数 $(2\pi)^{-n/2}(\det K_y)^{-1/2}\exp(-\frac{1}{2}y^T K_y^{-1} y)$ 的自然对数即得 (10.9)。计算中对 $K_y = L L^T$ 作第 2 章的 Cholesky 分解，即可在 $O(n^3)$ 代价下稳定求得 $K_y^{-1} y$ 与 $\log\det K_y = 2\sum_{i=1}^n \log L_{ii}$。 $\blacksquare$

若独立随机输入 $\xi = (\xi_1,\dots,\xi_d)$ 的各分量概率分布满足矩唯一决定条件，例如具有紧支集或有限指数矩，则可在 $L^2(\mathbb{P})$ 空间中构造与输入分布正交的完备多项式基，对足够光滑的响应可实现谱精度的前向 UQ 代理。

> [!IMPORTANT] 命题 10.12（广义多项式混沌展开（PCE）与全局敏感度）
> 设独立随机输入 $\xi=(\xi_1,\dots,\xi_d)$ 的各分量具有各阶有限矩，且其边缘分布由矩序列唯一决定——例如紧支集分布或满足 Carleman 条件的分布，典型如高斯分布配 Hermite 多项式、均匀分布配 Legendre 多项式，见第 5 章。将各分量匹配其概率测度的标准正交多项式族作张量积，便在 $L^2(\mathbb{P})$ 中构成完备的多指标标准正交基 $\{\Psi_\alpha(\xi)\}$，满足 $\mathbb{E}[\Psi_\alpha(\xi)\Psi_\beta(\xi)] = \delta_{\alpha\beta}$ 且 $\Psi_0 \equiv 1$。将响应 $Y = g(\xi)\in L^2(\mathbb{P})$ 截断展开为 $Y_P \coloneqq \sum_{|\alpha|\le P} c_\alpha \Psi_\alpha(\xi)$，其中系数 $c_\alpha = \mathbb{E}[g(\xi)\Psi_\alpha(\xi)]$ 可由稀疏求积或回归求得。则截断代理 $Y_P$ 的均值、方差，以及当 $\operatorname{Var}(Y_P)>0$ 时第 $j$ 个输入变量的一阶 Sobol 敏感度指标，均可直接由展开系数解析给出：
>
> $$
> \mathbb{E}[Y_P] = c_0, \qquad
>   \operatorname{Var}(Y_P) = \sum_{0 < |\alpha| \le P} c_\alpha^2, \qquad
>   S_j = \frac{1}{\operatorname{Var}(Y_P)} \sum_{\substack{0<|\alpha|\le P\\ \operatorname{supp}(\alpha)=\{j\}}} c_\alpha^2.
> $$

**证明.** 利用标准正交性 $\mathbb{E}[\Psi_\alpha] = \mathbb{E}[\Psi_\alpha\Psi_0] = \delta_{\alpha 0}$，直接取期望得 $\mathbb{E}[Y_P] = c_0$。再计算方差：

$$
\operatorname{Var}(Y_P) = \mathbb{E}\bigl[(Y_P - c_0)^2\bigr]
  = \sum_{0<|\alpha|,|\beta|\le P} c_\alpha c_\beta \mathbb{E}[\Psi_\alpha\Psi_\beta]
  = \sum_{0<|\alpha|\le P} c_\alpha^2.
$$

进一步，由输入分量独立性，对 $\xi_j$ 取条件期望将所有含其他变量的多项式消去：$\mathbb{E}[Y_P\mid \xi_j] - c_0 = \sum_{\operatorname{supp}(\alpha)=\{j\}} c_\alpha \Psi_\alpha(\xi_j)$，其方差 $\operatorname{Var}(\mathbb{E}[Y_P\mid \xi_j])$ 恰为所有仅含 $\xi_j$ 的非零项系数平方和，当 $\operatorname{Var}(Y_P)>0$ 时除以总方差即得一阶 Sobol 敏感度 $S_j$。需要说明的是，上述关于有限截断 $Y_P$ 的均值、方差与 Sobol 指标公式仅依赖多项式族的标准正交性；而矩唯一决定条件保证 $\{\Psi_\alpha\}$ 在 $L^2(\mathbb{P})$ 中完备，从而使 $Y_P$ 随 $P\to\infty$ 在均方意义下收敛至原响应 $Y$。相反，像对数正态分布虽各阶矩有限并存在正交多项式族，却不满足矩唯一性，其正交多项式在 $L^2(\mathbb{P})$ 中并不完备。 $\blacksquare$

转向动态时间演化系统的**序贯数据同化**：考虑状态空间模型 $x_t = \mathcal{M}(x_{t-1}) + \eta_t$（动力学演化）与含噪观测 $y_t = \mathcal{H}(x_t) + \varepsilon_t$（$\varepsilon_t \sim \mathcal{N}(0, R)$，$R\succ0$，各时刻动力学噪声与观测噪声彼此独立且独立于初值），目标是在每个时刻 $t$ 递归更新滤波后验分布 $p(x_t \mid y_{1:t})$。下面剖析两类现代非线性滤波方法。

> [!IMPORTANT] 命题 10.13（粒子滤波（SIR）、有效样本量界与高维退化）
> **序贯重要性重采样（SIR）粒子滤波**用 $M$ 个带权粒子 $\{(x_t^{(i)}, w_t^{(i)})\}_{i=1}^M$（$\sum_{i=1}^M w_t^{(i)} = 1,\ w_t^{(i)} \ge 0$）逼近滤波后验 $\widehat{p}_t = \sum_i w_t^{(i)}\delta_{x_t^{(i)}}$：先按前向动力学传播粒子 $x_t^{(i)} \sim p(\cdot\mid x_{t-1}^{(i)})$，再按观测似然更新并归一化权重 $w_t^{(i)} \propto w_{t-1}^{(i)} p(y_t\mid x_t^{(i)})$。
>
> 1. **有效样本量严格界**：有效样本量 $\mathrm{ESS} \coloneqq \bigl(\sum_{i=1}^M (w_t^{(i)})^2\bigr)^{-1}$ 恒满足 $1 \le \mathrm{ESS} \le M$，上界在等权（$w_t^{(i)}=1/M$）时取到，下界在单一粒子独占全部权重时取到。
> 2. **无偏重采样**：当 $\mathrm{ESS}$ 低于阈值（如 $M/2$）时，按多项分布（或低方差系统重采样）依概率 $w_t^{(i)}$ 重抽 $M$ 个粒子并重置等权 $1/M$，对任意测试函数 $\varphi$ 保持条件无偏 $\mathbb{E}[\frac{1}{M}\sum_{j=1}^M \varphi(\tilde{x}_t^{(j)})\mid \{x_t^{(i)},w_t^{(i)}\}] = \sum_{i=1}^M w_t^{(i)}\varphi(x_t^{(i)})$。
> 3. **高维权重退化**：若预测粒子独立同分布，且似然分解为 $d$ 个独立同分布的正因子 $L_j$（方差有限且非零），则固定 $d$ 时，大样本极限 $\lim_{M\to\infty}\mathrm{ESS}/M$ 随 $d$ 指数衰减。若新增分量不影响似然，则单纯增加状态维数未必造成退化。

**证明.** (1) 一方面，由 $0 \le w_i \le 1$ 得 $w_i^2 \le w_i$，求和得 $\sum_{i=1}^M w_i^2 \le \sum_{i=1}^M w_i = 1$，取倒数即 $\mathrm{ESS} \ge 1$（等号当且仅当某一项为 $1$、其余为 $0$）。另一方面，由 Cauchy–Schwarz 不等式 $1 = \bigl(\sum_{i=1}^M w_i \cdot 1\bigr)^2 \le \bigl(\sum_{i=1}^M w_i^2\bigr)\cdot M$，整理即 $\mathrm{ESS} \le M$（等号当且仅当全部 $w_i$ 相等为 $1/M$）。

(2) 记重采样后原粒子 $x_t^{(i)}$ 被复制的总次数为 $N_i$，满足 $\sum_{i=1}^M N_i = M$，则重采样经验平均可改写为 $\frac{1}{M}\sum_{j=1}^M \varphi(\tilde{x}_t^{(j)}) = \frac{1}{M}\sum_{i=1}^M N_i\,\varphi(x_t^{(i)})$，于是只需验证条件期望复制数满足 $\mathbb{E}[N_i\mid \{w_k\}] = M w_t^{(i)}$。对多项重采样，每次独立按权重 $w_t$ 抽样，故 $N_i \sim \mathrm{Binomial}(M, w_t^{(i)})$，直接有 $\mathbb{E}[N_i\mid \{w_k\}] = M w_t^{(i)}$。对低方差系统重采样，记累积权重 $F_0 \coloneqq 0$、$F_i \coloneqq \sum_{k=1}^i w_t^{(k)}$，抽取单一均匀随机变量 $U\sim\mathrm{Unif}(0,1)$ 并置网格点 $u_j = (U+j-1)/M$（其中 $j=1,\dots,M$），令落入区间 $(F_{i-1}, F_i]$ 的网格点数作为 $N_i$。尽管此时单个位置 $j$ 的抽中索引并不服从边缘分布 $w_t$，但对总复制数作变量代换 $v = (u+j-1)/M$ 立得

$$
\begin{aligned}
\mathbb{E}[N_i\mid \{w_k\}]
  &= \sum_{j=1}^{M} \int_0^1 \mathbf{1}_{(F_{i-1}, F_i]}\!\left(\frac{u+j-1}{M}\right)\mathrm{d} u \\
  &= M\sum_{j=1}^{M} \int_{(j-1)/M}^{j/M} \mathbf{1}_{(F_{i-1}, F_i]}(v)\,\mathrm{d} v
   = M(F_i - F_{i-1}) = M w_t^{(i)}.
\end{aligned}
$$

代入经验平均取条件期望，立证两种重采样方案皆严格无偏。

(3) 设初始等权，每个粒子的未归一化权重为 $W=\prod_{j=1}^d L_j$。由大数定律，$\mathrm{ESS}/M$ 几乎必然趋于 $(\mathbb{E} W)^2/\mathbb{E}[W^2]=((\mathbb{E} L_1)^2/\mathbb{E}[L_1^2])^d$，底数严格小于 $1$。 $\blacksquare$

为缓解粒子滤波的维数灾难，地球物理、气象预报与高维 PDE 同化广泛采用**集合卡尔曼滤波**（EnKF）：不再为粒子赋标量权重，而是通过样本集合估计协方差并对每个集合成员施加仿射卡尔曼平移校正。

> [!IMPORTANT] 命题 10.14（集合卡尔曼滤波（EnKF）与随机扰动观测的协方差一致性）
> 设 $M$ 个预测集合成员 $\{x_f^{(i)}\}_{i=1}^M$ 经非线性模型传播得到，其预测观测为 $y_f^{(i)} = \mathcal{H}(x_f^{(i)})$（线性情形 $\mathcal{H}(x) = H x$）。以集合均值 $\bar{x}_f, \bar{y}_f$ 计算样本互协方差 $\widehat{P}_{xy}$ 与观测协方差 $\widehat{P}_{yy}$，构造集合卡尔曼增益
>
> $$
> \widehat{K} \coloneqq \widehat{P}_{xy}\bigl(\widehat{P}_{yy} + R\bigr)^{-1}.
> $$
>
> 对每个成员独立抽取人工观测扰动 $\varepsilon^{(i)} \sim \mathcal{N}(0, R)$，执行**随机扰动观测 EnKF 更新**：
>
> $$
> x_a^{(i)} = x_f^{(i)} + \widehat{K}\bigl(y_{\mathrm{obs}} + \varepsilon^{(i)} - y_f^{(i)}\bigr),
>   \qquad i = 1,\dots,M. \tag{10.10}
> $$
>
> 在线性高斯极限下（$x_f \sim \mathcal{N}(\mu_f, P_f)$，令固定增益 $K = P_f H^T(H P_f H^T + R)^{-1}$）：
>
> 1. 若**省略**观测扰动而取 $\varepsilon^{(i)} \equiv 0$，更新后集合协方差退化为 $(I - K H) P_f (I - K H)^T$，相比精确后验协方差严格缺少正半定项 $K R K^T$，从而系统性低估后验不确定度；在多步序贯同化中，这种持续低估会使滤波过度信任先验预测、逐步削弱新观测权重，进而极易诱发滤波发散；
> 2. 加入与 $x_f$ 独立的随机扰动 $\varepsilon \sim \mathcal{N}(0, R)$ 后，更新状态的真实协方差精确恢复为最优卡尔曼后验协方差 $P_a = (I - K H) P_f$。

**证明.** 对 (10.10) 在线性观测 $y_f = H x_f$ 下重写偏差形式（固定观测 $y_{\mathrm{obs}}$ 是常数不贡献方差）：

$$
x_a - \mathbb{E}[x_a] = (I - K H)(x_f - \mu_f) + K \varepsilon.
$$

若省略 $\varepsilon$，直接取协方差得 $\operatorname{Cov}(x_a^{\mathrm{no\text{-}pert}}) = (I - K H) P_f (I - K H)^T$。加入独立扰动 $\varepsilon \sim \mathcal{N}(0, R)$ 后，交叉项消失，协方差精确变为 Joseph 形式：

$$
\begin{aligned}
\operatorname{Cov}(x_a)
  &= (I - K H) P_f (I - K H)^T + K R K^T \\
  &= (I - K H) P_f - (I - K H) P_f H^T K^T + K R K^T \\
  &= (I - K H) P_f - \bigl(P_f H^T - K(H P_f H^T + R)\bigr) K^T.
\end{aligned}
$$

代入增益定义 $K(H P_f H^T + R) = P_f H^T$，括号内项精确归零，故 $\operatorname{Cov}(x_a) = (I - K H) P_f = P_a$。因为 EnKF 只需维护几十至数百个集合成员，并在实践中配合小幅协方差膨胀与局地化压制有限样本伪相关，它能在百万维大气海洋 PDE 上稳定运行。但须注意，EnKF 仅依托预测状态与预测观测的前二阶联合矩构造线性仿射更新；一旦先验显著非高斯或观测算子非线性，即便在无限集合极限下，更新后的集合一般也无法精确匹配真实后验的均值与协方差，在对称多峰后验下甚至可能完全丧失校正能力，具体反例见习题 10.4。 $\blacksquare$

#### 例 10.15（一维标量高斯同化的扰动观测方差检验）

设先验 $X \sim \mathcal{N}(2, 4)$，观测 $Y = X + \varepsilon$（$\varepsilon\sim\mathcal{N}(0,1)$），实测 $y_{\mathrm{obs}} = 5$。卡尔曼增益 $K = \frac{4}{4+1} = 0.8$，精确后验均值 $\mu_a = 2 + 0.8(5-2) = 4.4$，精确后验方差 $P_a = (1-0.8)\cdot 4 = 0.8$。若不扰动观测直接做 $X_a^{\mathrm{det}} = X + 0.8(5-X) = 0.2 X + 4$，更新后方差仅剩 $0.2^2\cdot 4 = 0.16$（低估了 $80\%$）；而加入独立扰动 $\varepsilon'\sim\mathcal{N}(0,1)$ 改为 $X_a = X + 0.8(5+\varepsilon'-X)$，恰补回 $0.8^2 \cdot 1 = 0.64$ 的方差，总方差 $0.16 + 0.64 = 0.80$ 与精确后验完全一致。

### 10.3.1 变分数据同化：3D-Var 与 4D-Var 伴随优化

除 EnKF 与粒子滤波这类序贯采样滤波范式外，现代数值天气预报与海洋同化的另一大支柱是**变分数据同化**（variational data assimilation）：直接将贝叶斯后验众数（MAP）求解转化为高维 PDE 约束优化问题，从而把第 9 章的伴随状态法与本章的滤波同化理论紧密统一起来。

> [!IMPORTANT] 定理 10.16（3D-Var、4D-Var 伴随回扫及与 Kalman / EnKF 的等价桥接）
> 1. **三维变分同化（3D-Var）**：在单一分析时刻，给定先验背景场分布 $x\sim\mathcal{N}(x_b, B)$（$B\succ 0$）与独立高斯观测 $y = \mathcal{H}(x) + \varepsilon$（$\varepsilon\sim\mathcal{N}(0, R),\ R\succ 0$），**3D-Var** 通过极小化负对数后验目标泛函求 MAP 分析场：
>
> $$
> J_{\mathrm{3D}}(x)
>     \coloneqq \frac{1}{2}(x - x_b)^T B^{-1}(x - x_b)
>       + \frac{1}{2}\bigl(y - \mathcal{H}(x)\bigr)^T R^{-1}\bigl(y - \mathcal{H}(x)\bigr). \tag{10.11}
> $$
>
>   当观测算子线性（$\mathcal{H}(x) = H x$）时，(10.11) 的唯一全局极小解 $x_a$ 与卡尔曼滤波分析均值（即命题 10.14 的线性高斯极限均值）精确重合：
>
> $$
> x_a = x_b + K(y - H x_b),
>     \qquad
>     K = B H^T(H B H^T + R)^{-1}.
> $$
> 2. **四维变分同化（4D-Var）与伴随回扫**：在同化时间窗口 $[t_0, t_K]$ 内同时融合全部观测序列 $\{y_k\}_{k=0}^K$（噪声独立 $\varepsilon_k\sim\mathcal{N}(0, R_k)$）。**强约束 4D-Var** 假设离散动力学模型 $x_{k+1} = \mathcal{M}_k(x_k)$ 无误差，优化窗口初值 $x_0$ 极小化
>
> $$
> J_{\mathrm{4D}}(x_0)
>     \coloneqq \frac{1}{2}\|x_0 - x_b\|_{B^{-1}}^2
>       + \frac{1}{2}\sum_{k=0}^{K} \bigl\|y_k - \mathcal{H}_k(x_k)\bigr\|_{R_k^{-1}}^2,
>     \qquad x_{k+1} = \mathcal{M}_k(x_k) \tag{10.12}
> $$
>
>   （若允许模型误差 $\eta_k\sim\mathcal{N}(0, Q_k)$，则在目标中添加惩罚项 $\frac{1}{2}\sum_{k=0}^{K-1}\|x_{k+1}-\mathcal{M}_k(x_k)\|_{Q_k^{-1}}^2$ 并联合优化整条轨线 $x_{0:K}$，称为**弱约束 4D-Var**）。记切线性矩阵 $M_k \coloneqq D\mathcal{M}_k(x_k)$ 与 $H_k \coloneqq D\mathcal{H}_k(x_k)$，应用第 9 章定理 9.19 的离散伴随状态法，仅需一次前向积分与一次逆时**伴随回扫**：
>
> $$
> \begin{aligned}
> \lambda_K &= -H_K^T R_K^{-1}\bigl(y_K - \mathcal{H}_K(x_K)\bigr), \\
>     \lambda_k &= M_k^T \lambda_{k+1} - H_k^T R_k^{-1}\bigl(y_k - \mathcal{H}_k(x_k)\bigr)
>       \qquad (k = K-1,\dots,0),
> \end{aligned} \tag{10.13}
> $$
>
>   即以 $O(1)$ 次模型求解代价得出精确梯度 $\nabla J_{\mathrm{4D}}(x_0) = B^{-1}(x_0 - x_b) + \lambda_0$，交由 L-BFGS 或增量 Gauss–Newton（外循环非线性更新、内循环线性 CG 求解）迭代优化。
> 3. **线性高斯等价性**：当模型 $\mathcal{M}_k$ 与观测 $\mathcal{H}_k$ 均线性且无模型误差时，强约束 4D-Var 最优轨线在窗口末端 $t_K$ 的状态 $x_K^*$ 与从相同背景 $\mathcal{N}(x_b, B)$ 出发顺序吸收 $y_0,\dots,y_K$ 的卡尔曼滤波分析均值严格相等（而整条轨线 $x_{0:K}^*$ 等价于卡尔曼平滑器后验众数）。

**证明.** (1) 对线性观测 $\mathcal{H}(x)=Hx$，令式 (10.11) 的梯度为零：$B^{-1}(x_a - x_b) - H^T R^{-1}(y - H x_a) = 0$。整理得 $(B^{-1} + H^T R^{-1} H)(x_a - x_b) = H^T R^{-1}(y - H x_b)$。利用恒等式

$$
(B^{-1} + H^T R^{-1} H)\,B H^T
  = H^T + H^T R^{-1}(H B H^T)
  = H^T R^{-1}(R + H B H^T),
$$

两边左乘 $(B^{-1}+H^T R^{-1}H)^{-1}$、右乘 $(H B H^T + R)^{-1}$ 立得 $(B^{-1}+H^T R^{-1}H)^{-1} H^T R^{-1} = B H^T(H B H^T + R)^{-1} = K$，即证 $x_a = x_b + K(y - H x_b)$。

(2) 构造强约束 4D-Var 的离散 Lagrange 泛函：

$$
\mathcal{L}(x_{0:K}, \lambda_{1:K})
  \coloneqq \frac{1}{2}\|x_0-x_b\|_{B^{-1}}^2
    + \frac{1}{2}\sum_{k=0}^{K}\|y_k - \mathcal{H}_k(x_k)\|_{R_k^{-1}}^2
    + \sum_{k=0}^{K-1} \lambda_{k+1}^T\bigl(\mathcal{M}_k(x_k) - x_{k+1}\bigr).
$$

分别令 $\partial_{x_K}\mathcal{L}=0$ 与 $\partial_{x_k}\mathcal{L}=0$（$k=K-1,\dots,1$）得

$$
\lambda_K = -H_K^T R_K^{-1}\bigl(y_K - \mathcal{H}_K(x_K)\bigr),
  \qquad
  \lambda_k = M_k^T \lambda_{k+1} - H_k^T R_k^{-1}\bigl(y_k - \mathcal{H}_k(x_k)\bigr),
$$

再对 $x_0$ 求偏导得 $\nabla J_{\mathrm{4D}}(x_0) = \partial_{x_0}\mathcal{L} = B^{-1}(x_0-x_b) + M_0^T\lambda_1 - H_0^T R_0^{-1}(y_0-\mathcal{H}_0(x_0)) = B^{-1}(x_0-x_b) + \lambda_0$，证得 (10.13)。

(3) 在线性无模型误差情形下，联合后验 $p(x_0 \mid y_{0:K})$ 仍为高斯分布，其后验均值与众数重合，而式 (10.12) 恰为 $-\log p(x_0\mid y_{0:K})$（差常数）；又由确定性线性映射 $x_K = M_{K-1}\cdots M_0 x_0$，高斯分布线性像的均值等于均值的像，故 4D-Var 末端状态 $x_K^*$ 精确等于 $p(x_K\mid y_{0:K})$ 的均值，即序贯卡尔曼滤波在 $t_K$ 处的最优估计。工程上，4D-Var 擅长跨时间窗口处理强非线性耦合动力学但需维护昂贵的切线性与伴随代码且背景协方差 $B$ 多为静态；EnKF 无需伴随代码且自然演化流依赖协方差，但仅在单步作高斯仿射近似——现代气象业务常将两者融合为**集合–变分混合同化**（Hybrid En4D-Var），用 EnKF 集合为 4D-Var 提供动态流依赖背景协方差 $B$。 $\blacksquare$

表 10.1 汇总了本章高维积分、UQ 与数据同化核心方法的理论复杂度与适用条件。




**表 10.1：高维积分、不确定性量化与序贯数据同化核心方法对比**


| 方法类别 | 误差 / 成本阶 | 核心机制与适用边界 |
| --- | --- | --- |
| MC / CV / IS | $O(\sigma N^{-1/2})$ | 维数无关；IS 在高维须严防权重方差发散与 ESS 衰减 |
| MLMC | $O(\varepsilon^{-2})$（$\beta>\gamma$） | 粗细强耦合削减高频模拟成本，不依赖输入低维 |
| 置乱 Sobol | 近 $O(N^{-1}\!\sim\!N^{-3/2})$ | 低差异消除空洞，适合有效维数适中的光滑积分 |
| GP / PCE | 代理快速求值 | 闭式后验不确定度与 Sobol 敏感度；高维需降维 |
| PF vs EnKF | PF 非高斯，EnKF 高维 | PF 大样本相容但易退化；EnKF 抗高维但高斯仿射近似 |

## 10.4 数值实验：高维积分方差缩减/QMC/MLMC 与 Lorenz-63 数据同化

本节用纯 Python（NumPy / SciPy，固定随机种子）完成三合一数值实证：

1. **$8$ 维积分对比**：对 $I = \int_{[0,1]^8} \exp(-\frac{1}{2}\sum_{j=1}^8 u_j)\,\mathrm{d} u$（精确解析值 $I = (2(1-e^{-1/2}))^8$），在样本数 $N=2^8, 2^{10}, 2^{12}$ 上经 $64$ 次独立重复比较朴素 MC、线性控制变量 MC（以 $Z=\sum u_j$ 为控制变量）与随机置乱 `scipy.stats.qmc.Sobol` 的均方根误差（RMSE）及收敛阶；
2. **MLMC 期权定价复杂度验证**：对几何布朗运动欧式看涨期权（Black–Scholes 解析真值已知），用 Milstein 强 $1$ 阶路径耦合检验层差方差衰减率 $\beta \approx 2$，并按相同最细层与抽样方差目标估算单层 MC 与 MLMC 的时间步数比；
3. **混沌 Lorenz-63 系统 EnKF 与粒子滤波同化对比**：在经典混沌 Lorenz-63 吸引子上，以相同含噪观测流对比 $M=40$ 成员随机扰动 EnKF 与 $M=40$ / $M=400$ 粒子 SIR 粒子滤波的跟踪误差的欧氏范数时间平均 与平均有效样本量 $\overline{\mathrm{ESS}}$。

### 高维 MC/CV/Sobol 积分、MLMC 加速与 Lorenz-63 EnKF/PF 同化

```python
import math
import numpy as np
from scipy.stats import qmc, norm

# 1. 8D 积分: Plain MC vs Control Variate vs Scrambled Sobol
d = 8
I_true = (2.0 * (1.0 - math.exp(-0.5))) ** d
a = math.exp(-0.5)
c_opt = 12 * (3 - 5 * a) * (2 * (1 - a)) ** (d - 1)
def f_8d(u):
    return np.exp(-0.5 * u.sum(axis=1))

rng = np.random.default_rng(10)
print("8D Integral RMSE (64 reps):")
rms_mc, rms_cv, rms_qmc = [], [], []
for m in (8, 10, 12):
    N = 1 << m
    e_mc, e_cv, e_q = [], [], []
    for r in range(64):
        u = rng.random((N, d))
        fx = f_8d(u)
        z = u.sum(axis=1) - 0.5 * d
        # 由积分求得最优控制系数，独立于本轮样本
        e_mc.append(fx.mean() - I_true)
        e_cv.append((fx - c_opt * z).mean() - I_true)
        sob = qmc.Sobol(d, scramble=True, seed=100 * m + r)
        e_q.append(f_8d(sob.random_base2(m)).mean() - I_true)
    rm = float(np.sqrt(np.mean(np.square(e_mc))))
    rc = float(np.sqrt(np.mean(np.square(e_cv))))
    rq = float(np.sqrt(np.mean(np.square(e_q))))
    rms_mc.append(rm); rms_cv.append(rc); rms_qmc.append(rq)
    print(f"N={N:4d} MC={rm:.2e} CV={rc:.2e} Sobol={rq:.2e}")
r_mc = math.log(rms_mc[0] / rms_mc[-1]) / math.log(16.0)
r_q  = math.log(rms_qmc[0] / rms_qmc[-1]) / math.log(16.0)
print(f"Rates: MC={r_mc:.2f} Sobol={r_q:.2f}")
assert rms_qmc[-1] < rms_cv[-1] < rms_mc[-1] and r_q > 0.9

# 2. MLMC 期权定价 (Milstein 耦合, 检验方差衰减 beta ~ 2)
S0, K_str, r_rate, sig, T = 100.0, 100.0, 0.05, 0.2, 1.0
disc = math.exp(-r_rate * T)
sT = sig * math.sqrt(T)
d1 = (math.log(S0 / K_str) + (r_rate + 0.5 * sig**2) * T) / sT
bs_exact = (S0 * norm.cdf(d1)
            - K_str * disc * norm.cdf(d1 - sT))

def milstein_step(S, dt, dw):
    return S + r_rate * S * dt + sig * S * dw + (
        0.5 * sig * sig * S * (dw * dw - dt))

def mlmc_level(ell, n_s, rng_l, fine_only=False):
    nf = 2 ** (ell + 1)
    dtf = T / nf
    dWf = rng_l.normal(0.0, math.sqrt(dtf), size=(n_s, nf))
    Sf = np.full(n_s, S0)
    for k in range(nf):
        Sf = milstein_step(Sf, dtf, dWf[:, k])
    Pf = disc * np.maximum(Sf - K_str, 0.0)
    if ell == 0 or fine_only:
        return Pf
    nc = nf // 2
    dtc = 2.0 * dtf
    dWc = dWf.reshape(n_s, nc, 2).sum(axis=2)
    Sc = np.full(n_s, S0)
    for k in range(nc):
        Sc = milstein_step(Sc, dtc, dWc[:, k])
    Pc = disc * np.maximum(Sc - K_str, 0.0)
    return Pf - Pc

rng_m = np.random.default_rng(7)
Vs = [float(np.var(mlmc_level(l, 8000, rng_m), ddof=1))
      for l in range(5)]
beta_est = math.log2(Vs[2] / Vs[4]) / 2.0
Cs = [2**(l + 1) + (0 if l == 0 else 2**l) for l in range(5)]
S_sum = sum(math.sqrt(v * c) for v, c in zip(Vs, Cs))
eps_t = 0.04
Ns = [max(200, int(math.ceil(
          2.0 * S_sum * math.sqrt(v / c) / (eps_t ** 2))))
      for v, c in zip(Vs, Cs)]
p_ml = sum(mlmc_level(l, Ns[l], rng_m).mean()
           for l in range(5))
cost_ml = sum(n * c for n, c in zip(Ns, Cs))
# 同一最细层的单层方差另作预估；两边均不计预抽样成本
Vfine = np.var(mlmc_level(4, 8000, rng_m, fine_only=True), ddof=1)
cost_mc = int(math.ceil(2.0 * Vfine / eps_t**2)) * (2 ** 5)
err_ml = abs(p_ml - bs_exact)
print(f"MLMC beta={beta_est:.2f} err={err_ml:.3f} "
      f"step_ratio={cost_mc/cost_ml:.1f}x")
assert beta_est > 1.7 and abs(p_ml - bs_exact) < 0.15
assert cost_mc / cost_ml > 5.0

# 3. 混沌 Lorenz-63 数据同化: EnKF (M=40) vs PF (M=40, 400)
def l63_rk4(x, dt=0.01):
    def f(s):
        return np.array([10.0 * (s[1] - s[0]),
                         s[0] * (28.0 - s[2]) - s[1],
                         s[0] * s[1] - (8.0 / 3.0) * s[2]])
    k1 = f(x); k2 = f(x + 0.5 * dt * k1)
    k3 = f(x + 0.5 * dt * k2); k4 = f(x + dt * k3)
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

rng_l = np.random.default_rng(123)
n_cyc, sub, r_std = 60, 10, 1.5
truth = np.zeros((n_cyc + 1, 3))
truth[0] = np.array([1.0, 1.0, 1.0])
for t in range(n_cyc):
    s = truth[t].copy()
    for _ in range(sub):
        s = l63_rk4(s)
    truth[t + 1] = s
obs = truth[1:] + rng_l.normal(0.0, r_std, size=(n_cyc, 3))

# EnKF (M=40, 随机扰动观测 + 轻度膨胀 1.05)
M_e = 40
X_e = truth[0][:, None] + rng_l.normal(0.0, 2.0, (3, M_e))
R_mat = (r_std ** 2) * np.eye(3)
err_enkf = []
for t in range(n_cyc):
    for _ in range(sub):
        X_e = l63_rk4(X_e)
    xm = X_e.mean(axis=1, keepdims=True)
    A_e = 1.05 * (X_e - xm)
    X_e = xm + A_e
    P = (A_e @ A_e.T) / (M_e - 1)
    K_g = P @ np.linalg.inv(P + R_mat)
    y_p = obs[t][:, None] + rng_l.normal(0.0, r_std, (3, M_e))
    X_e = X_e + K_g @ (y_p - X_e)
    err_enkf.append(
        np.linalg.norm(X_e.mean(axis=1) - truth[t + 1]))

def run_pf(M_p, seed_p):
    rp = np.random.default_rng(seed_p)
    X_p = truth[0][:, None] + rp.normal(0.0, 2.0, (3, M_p))
    w = np.full(M_p, 1.0 / M_p)
    errs, ess_list = [], []
    for t in range(n_cyc):
        for _ in range(sub):
            X_p = l63_rk4(X_p)
        X_p += rp.normal(0.0, 0.35, size=(3, M_p))
        diff = X_p - obs[t][:, None]
        sq = np.sum(diff ** 2, axis=0) / (r_std ** 2)
        logw = np.log(w + 1e-300) - 0.5 * sq
        logw -= logw.max()
        w = np.exp(logw); w /= w.sum()
        ess = 1.0 / float(np.sum(w ** 2))
        ess_list.append(ess)
        mean_p = X_p @ w
        errs.append(np.linalg.norm(mean_p - truth[t + 1]))
        if ess < 0.5 * M_p:
            u0 = (rp.random() + np.arange(M_p)) / M_p
            idx = np.searchsorted(np.cumsum(w), u0)
            X_p = X_p[:, np.clip(idx, 0, M_p - 1)]
            w.fill(1.0 / M_p)
    return float(np.mean(errs)), float(np.mean(ess_list))

e_pf40, ess40 = run_pf(40, 21)
e_pf400, ess400 = run_pf(400, 22)
e_enkf = float(np.mean(err_enkf))
print(f"L63 EnKF={e_enkf:.2f} PF40={e_pf40:.2f}"
      f"(ESS={ess40:.1f}) PF400={e_pf400:.2f}(ESS={ess400:.1f})")
assert e_enkf < 1.5 and e_enkf < e_pf40
```

**实际运行输出与解读**：

```text
8D Integral RMSE (64 reps):
N= 256 MC=3.87e-03 CV=1.00e-03 Sobol=1.37e-04
N=1024 MC=1.96e-03 CV=5.49e-04 Sobol=2.25e-05
N=4096 MC=9.01e-04 CV=2.63e-04 Sobol=5.75e-06
Rates: MC=0.53 Sobol=1.15
MLMC beta=1.96 err=0.040 step_ratio=14.7x
L63 EnKF=0.48 PF40=0.79(ESS=23.0) PF400=0.63(ESS=232.3)
```

(1) 在 $8$ 维积分上，朴素 MC 与随机置乱 Sobol 的实测收敛阶分别为 $0.53$ 与 $1.15$。令 $a=e^{-1/2}$，由 $\int_0^1(u-1/2)e^{-u/2}\,\mathrm{d} u=3-5a$ 得线性控制变量的最优系数 $12(3-5a)[2(1-a)]^{d-1}$，使 RMSE 约降低到原来的 $1/3.4$ 至 $1/3.9$。在 $N=4096$ 时，Sobol 的 RMSE 约为朴素 MC 的 $1/156$；(2) Milstein 路径耦合实测层差方差衰减率 $\beta=1.96$，本次 MLMC 定价绝对误差为 $0.040$。对同一最细层和抽样方差目标，按预抽样方差估计，单层 MC 所需时间步数约为 MLMC 的 $14.7$ 倍。该比值不含预抽样成本，单次误差也不能验证均方误差界；(3) Lorenz-63 同化的平均误差依次为 $0.48,0.79,0.63$，两组粒子滤波的平均 $\mathrm{ESS}$ 分别为 $23.0,232.3$。这里 EnKF 采用集合膨胀，粒子滤波在传播后另加标准差 $0.35$ 的随机扰动，结果只比较本次配置。

> [!NOTE] 多维视角与跨卷贯通：高维概率、函数逼近与贝叶斯推断的汇流
> 本章架起了经典数值分析（第 5–9 章）与高维随机计算（第 15–17 章）之间的核心桥梁：
>
> 1. **逼近论与微分方程接口**：多项式混沌展开将第 5 章正交多项式与第 9 章 PDE 求解器耦合，实现随机偏微分方程的谱精度不确定性传播；多层蒙特卡洛的布朗增量耦合则直接依托第 7 章的强收敛随机微分方程数值格式。
> 2. **高斯过程与核方法接口**：定理 10.11 的后验均值 $\mu_*(x_*) = k_*^T(K+\sigma_n^2 I)^{-1} y$ 与第 6 章的再生核 Hilbert 空间（RKHS）核岭回归完全等价，且与第 9 章的 Tikhonov–MAP 等价性同构。
> 3. **高维采样与贝叶斯优化接口**：例 10.3 揭示的高维静态重要性采样退化问题，直接引出了第 15 章的 Markov 链蒙特卡洛（MCMC / HMC / Langevin 动力学）；而高斯过程闭式后验均值与方差，则是第 13 章贝叶斯优化采集函数的直接计算基座。

## 本章习题

1. **10.1** **[基础]**  设 $U\sim\mathrm{Unif}(0,1)$，欲估计积分 $I = \mathbb{E}[U^2] = \frac{1}{3}$。（a）计算对偶随机变量 $U^2$ 与 $(1-U)^2$ 的精确协方差，求出对偶配对平均的方差并与 $2$ 次独立抽样对比；（b）以 $Z=U$ 作为控制变量，求最优系数 $c^*$、相关系数平方 $\rho^2$ 与最优控制变量估计量的单样本方差。
2. **10.2** **[基础]**  考虑两层 MLMC 估计量：粗层与层差的方差分别为 $V_0 = 4, V_1 = 1$，单次样本成本分别为 $C_0 = 1, C_1 = 4$，总计算预算 $B = 80$。用定理 10.6 的最优分配比例求 $(N_0, N_1)$ 及所能达到的最小抽样方差，并与仅在细层直接抽样（$V=4, C=4$）对比方差缩减倍数。
3. **10.3** **[进阶]**  设 $X\sim\mathcal{N}(0,1)$，欲用平移正态提议分布 $q_\mu = \mathcal{N}(\mu, 1)$（$\mu > 0$）通过重要性采样估计稀有事件概率 $p = \mathbb{P}(X > 5)$。推导无偏重要性权重 $W(Y) = \mathbf{1}_{\{Y>5\}}\exp(-\mu Y + \mu^2/2)$（$Y\sim q_\mu$）的精确二阶矩闭式 $\mathbb{E}_{q_\mu}[W^2] = e^{\mu^2}\mathbb{P}(X > 5+\mu)$；据此说明为何取 $\mu = 5$ 时方差大幅缩减，而继续增大至 $\mu = 10$ 时方差反而显著反弹。
4. **10.4** **[进阶]**  在一维非线性观测模型 $y = x^2 + \varepsilon$（$\varepsilon\sim\mathcal{N}(0, 0.01)$）下，考察先验集合 $x = (-3,-2,-1,0,1,2,3)$。（a）计算样本互协方差 $\widehat{P}_{xy}$ 与集合卡尔曼增益 $\widehat{K} = \widehat{P}_{xy}/(\widehat{P}_{yy}+R)$，解释为何观测到 $y=4$ 时该对称集合完全不做更新；（b）将集合整体右移 $1$ 变为 $x+1$，重新计算 $\widehat{P}_{xy}$ 与增益 $\widehat{K}$，据此说明 EnKF 对称多峰后验的局限性。
5. **10.5** **[挑战]**  设 MLMC 近似序列在层 $\ell=0,1,\dots,L$ 上满足偏差上界 $|\mathbb{E}[P_L-P]| \le 2^{-L}$、层差方差 $V_\ell \le 2^{-\ell}$、单样本成本 $C_\ell = 2^\ell$，对应临界参数 $\alpha=\beta=\gamma=1$。对给定容差 $\varepsilon\in(0,e^{-1})$，显式构造最细层数 $L$ 与各层整数样本量 $N_\ell$，完整证明 $\mathrm{MSE} \le \varepsilon^2$ 且总计算成本为 $O(\varepsilon^{-2}(\log \varepsilon)^2)$。进一步假设该近似族满足下界匹配条件：存在常数 $c_0, v_0 > 0$ 使离散偏差满足 $|\mathbb{E}[P_L - P]| \ge c_0 2^{-L}$ 且单层方差满足 $\operatorname{Var}(P_L) \ge v_0$，证明在此条件下任何仅在单一层 $L$ 上独立抽样的朴素 MC 达到同等均方误差至少耗费 $\Omega(\varepsilon^{-3})$ 成本。
6. **10.6** **[编程]**  编写自包含 Python（NumPy / SciPy）程序完成两项数值诊断：（a）验证例 10.3 的高维重要性采样 ESS 衰减：取 $p=\mathcal{N}(0,I_d)$、$q=\mathcal{N}(0,1.2^2 I_d)$，在 $d\in\{2, 10, 40, 100\}$ 上抽取 $N=20000$ 个样本（固定随机种子），比较实测 $\mathrm{ESS}/N$ 与理论闭式 (10.3)；（b）对带噪正弦数据 $y_i = \sin(2\pi x_i) + \varepsilon_i$（$n=10$ 个训练点位于 $[0,0.8]$，$\sigma_n=0.1$）从零实现 RBF 核高斯过程后验预测与对数边缘似然计算，用 `scipy.optimize.minimize` 极大化对数边缘似然标定长度尺度 $\ell$，并验证在远离训练区的外推点 $x_* = 2.0$ 处后验方差高度逼近先验方差。
