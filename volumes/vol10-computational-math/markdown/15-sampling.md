# 第 15 章 Markov 链采样、扩散动力学与变分推断

> [!TIP] 高维后验推断的两大陷阱：模式困锁与渐近偏差
> 考虑从相距甚远的双峰高维后验分布 $\pi(x) \propto e^{-U(x)}$ 中计算期望 $\mathbb{E}_\pi[f(X)]$，其中归一化常数 $Z = \int e^{-U(x)}\,\mathrm{d} x$ 不可解析求值。若直接用局部随机游走采样，Markov 链可能在一侧高密度峰内平稳游走数万步却从未跨越低密度谷地，所有诊断指标看似收敛，实则仅估计了局部条件均值；反之，若为了加速混合而采用大步长离散化 Langevin 动力学，样本彼此几乎独立、有效样本量极高，但链的极限平稳分布会系统性偏离真实目标 $\pi$。
>
> 面对高维复杂概率分布的近似推断，现代计算数学发展出“Markov 链采样”与“变分优化”两条互补路径，并在 Wasserstein 测度几何中实现了统一。本章沿着三条主线展开：
>
> 1. **离散 MCMC 与谱混合理论**：证明 Metropolis–Hastings 的细致平衡与归一化常数消去机制，引入 Gibbs 采样与切片采样，建立谱隙对总变差混合时间的定量控制，以及电导（Cheeger 常数）刻画跨峰瓶颈的几何界；
> 2. **连续扩散动力学、辛采样与粒子流**：推导过阻尼/欠阻尼 Langevin 方程（ULA/MALA）、保体积 HMC、无回转采样器（NUTS）与 Stein 变分梯度下降（SVGD），用对数 Sobolev 不等式（LSI）证明连续 KL 指数衰减与离散 ULA 的非渐近 $O(d/\varepsilon)$ 复杂度界；
> 3. **变分推断、概率图模型与统计物理推断**：证明 ELBO 恒等式、平均场 CAVI/EM 单调性与 JKO Wasserstein 梯度流等价性，并建立贝叶斯网络、Markov 随机场与 Hammersley–Clifford 定理、置信传播（BP）与 Bethe 自由能、Ising 相变以及近似消息传递（AMP）与状态演化。

## 15.1 MCMC 细致平衡、Metropolis–Hastings 与谱隙混合时间

Markov 链蒙特卡洛（MCMC）的核心思想是构造以目标分布 $\pi$ 为唯一平稳分布的遍历 Markov 链，使时间平均依大数定律收敛至空间期望。

> [!NOTE] 定义 15.1（转移核、细致平衡与总变差混合时间）
> 设有限状态空间 $\mathcal{X}$ 上的**转移矩阵** $P = (P(x,y))_{x,y\in\mathcal{X}}$ 为行随机矩阵，$\pi$ 为 $\mathcal{X}$ 上处处严格正的概率分布。
>
> 1. 若 $\pi P = \pi$（即 $\sum_x \pi(x)P(x,y)=\pi(y)$），称 $\pi$ 为 $P$ 的**平稳分布**。
> 2. 若对所有 $x,y\in\mathcal{X}$ 成立**细致平衡条件**（可逆性）
>
> $$
> \pi(x)\,P(x,y) = \pi(y)\,P(y,x),
> $$
>
>   称链关于 $\pi$ 可逆。两边对 $x$ 求和立得 $\pi P = \pi$，故细致平衡是平稳性的充分条件。
> 3. 定义两概率分布 $\mu,\nu$ 间的**总变差距离**为
>
> $$
> \|\mu - \nu\|_{\mathrm{TV}}
>     \coloneqq \sup_{A\subseteq\mathcal{X}}|\mu(A)-\nu(A)|
>     = \frac{1}{2}\sum_{x\in\mathcal{X}}|\mu(x)-\nu(x)|.
> $$
>
>   对给定容差 $\varepsilon\in(0,1)$，定义链的**混合时间**为最坏初态达到 $\varepsilon$-近似所需的最少步数：
>
> $$
> t_{\mathrm{mix}}(\varepsilon)
>     \coloneqq \min\Bigl\{t\ge 0 : \max_{x\in\mathcal{X}}\|P^t(x,\cdot)-\pi\|_{\mathrm{TV}} \le \varepsilon\Bigr\}.
> $$

在贝叶斯统计与统计物理中，目标分布往往只知未归一化权重 $\widetilde{\pi}(x) = Z\pi(x)$，直接计算配分函数 $Z=\sum_x\widetilde{\pi}(x)$ 在高维是指数级困难的。Metropolis–Hastings 算法通过构造对称平稳流，消去了对 $Z$ 的依赖。

> [!IMPORTANT] 命题 15.2（Metropolis–Hastings 算法的细致平衡性）
> 给定严格正目标分布 $\pi(x) = \widetilde{\pi}(x)/Z$ 与任意提议转移矩阵 $Q(x,y)$（要求支集对称：$Q(x,y)>0 \iff Q(y,x)>0$）。**Metropolis–Hastings（MH）算法**在当前状态 $x$ 按 $Q(x,\cdot)$ 抽样候选 $y$，并以接受概率
>
> $$
> \alpha(x,y)
>   \coloneqq \min\!\left(1,\; \frac{\pi(y)\,Q(y,x)}{\pi(x)\,Q(x,y)}\right)
>    = \min\!\left(1,\; \frac{\widetilde{\pi}(y)\,Q(y,x)}{\widetilde{\pi}(x)\,Q(x,y)}\right) \tag{15.1}
> $$
>
> 转移至 $y$；若拒绝则停留原处 $x$。由此诱导的转移核 $P$ 严格满足关于 $\pi$ 的细致平衡条件，故 $\pi$ 为其平稳分布，且计算 (15.1) 完全无需知晓归一化常数 $Z$。

**证明.** 对任意 $x=y$，细致平衡平凡成立。对任意 $x\neq y$，若 $Q(x,y)=0$ 则 $Q(y,x)=0$，两端皆为零；若 $Q(x,y)>0$，则 $P(x,y) = Q(x,y)\alpha(x,y)$，于是单向平稳流为

$$
\begin{aligned}
\pi(x)\,P(x,y)
  &= \pi(x)\,Q(x,y)\min\!\left(1,\; \frac{\pi(y)\,Q(y,x)}{\pi(x)\,Q(x,y)}\right) \\
  &= \min\!\bigl\{\pi(x)\,Q(x,y),\; \pi(y)\,Q(y,x)\bigr\}.
\end{aligned}
$$

右端关于 $(x,y)$ 完全对称，故精确等于 $\pi(y)\,P(y,x)$。对 $x$ 求和即得 $\pi P = \pi$。当提议对称（$Q(x,y)=Q(y,x)$）时，(15.1) 退化为经典的 Metropolis 接受率 $\min(1,\widetilde{\pi}(y)/\widetilde{\pi}(x))$。 $\blacksquare$

在高维多元状态空间中，若各坐标的条件分布可解析抽样，或希望避免人工调节提议方差，Metropolis–Hastings 框架自然衍生出 Gibbs 采样与切片采样两类无拒绝（或自适应尺度）算法。

> [!IMPORTANT] 命题 15.3（Gibbs 采样与切片采样）
> 设多元目标分布为 $\pi(x) = \widetilde{\pi}(x)/Z$（$x=(x_1,\dots,x_d)\in\mathcal{X}_1\times\cdots\times\mathcal{X}_d$）。
>
> 1. **Gibbs 采样**（Gibbs sampling）：在第 $i$ 步固定其余坐标 $x_{-i}$，令提议核直接为精确全条件分布 $Q_i(x, y) \coloneqq \pi(y_i\mid x_{-i})\,\mathbf{1}_{\{y_{-i}=x_{-i}\}}$。代入式 (15.1) 得 MH 接受率恒为 $1$：
>
> $$
> \begin{aligned}
> \alpha(x,y)
>     &= \min\!\left(1,\; \frac{\pi(y_i, x_{-i})\,\pi(x_i\mid x_{-i})}{\pi(x_i, x_{-i})\,\pi(y_i\mid x_{-i})}\right) \\
>     &= \min\!\left(1,\; \frac{\pi(x_{-i})}{\pi(x_{-i})}\right) = 1.
> \end{aligned}
> $$
>
>   由此，无论按随机扫描（随机选 $i$）还是系统扫描（依次扫过 $i=1,\dots,d$），Gibbs 转移核均严格保持 $\pi$ 为平稳分布（前者关于 $\pi$ 可逆，后者一般非可逆但仍保平稳性）。
> 2. **切片采样**（slice sampling）：引入辅助变量 $u\in{\mathbb{R}}_{>0}$，构造扩展联合密度 $\bar{\pi}(x, u) \coloneqq Z^{-1}\mathbf{1}_{\{0 < u \le \widetilde{\pi}(x)\}}$，其关于 $x$ 的边缘密度恰好为 $\int_0^{\widetilde{\pi}(x)} Z^{-1}\,\mathrm{d} u = \pi(x)$。对 $\bar{\pi}(x,u)$ 执行两步交替 Gibbs 更新：
>
> $$
> u \sim \mathrm{Unif}\bigl(0,\, \widetilde{\pi}(x)\bigr),
>     \qquad
>     x' \sim \mathrm{Unif}\bigl\{y : \widetilde{\pi}(y) \ge u\bigr\}.
> $$
>
>   该转移核严格满足关于 $\pi$ 的细致平衡，无需知晓归一化常数 $Z$，且水平切片 $\{y : \widetilde{\pi}(y)\ge u\}$ 的宽度随局部密度几何自动伸缩，避免了全局提议步长的手工微调。

**证明.** (1) 对单坐标更新 $P_i = Q_i$，已证其为接受率恒为 $1$ 的 MH 核，故对每个 $i$ 皆有 $\pi P_i = \pi$。系统扫描转移核 $P_{\mathrm{sys}} = P_1 P_2 \cdots P_d$ 满足 $\pi P_{\mathrm{sys}} = \pi$，随机扫描 $P_{\mathrm{rand}} = \frac{1}{d}\sum_{i=1}^d P_i$ 由线性性关于 $\pi$ 可逆。(2) 对切片采样，记切片测度（体积）$V(u) \coloneqq \mathrm{Vol}(\{y : \widetilde{\pi}(y) \ge u\})$，则从 $x$ 到 $x'$ 的边际转移密度为

$$
p(x, x') = \int_0^{\min(\widetilde{\pi}(x), \widetilde{\pi}(x'))} \frac{1}{\widetilde{\pi}(x)}\cdot\frac{1}{V(u)}\,\mathrm{d} u.
$$

两端同乘 $\pi(x) = \widetilde{\pi}(x)/Z$，即得 $\pi(x)p(x,x') = Z^{-1}\int_0^{\min(\widetilde{\pi}(x),\widetilde{\pi}(x'))} V(u)^{-1}\,\mathrm{d} u$，关于 $(x,x')$ 完全对称，故满足细致平衡。 $\blacksquare$

可逆链的转移算子在加权空间 $L^2(\pi)$（内积 $\langle f,g\rangle_\pi \coloneqq \sum_x \pi(x) f(x) g(x)$）上自伴，从而可借助谱分解与几何瓶径（电导）精确量化混合速率。

> [!IMPORTANT] 定理 15.4（谱隙控制总变差混合时间与 Cheeger 电导界）
> 设有限不可约非周期链 $P$ 关于 $\pi$ 可逆，其特征值全为实数并排为 $1 = \lambda_1 > \lambda_2 \ge \cdots \ge \lambda_n > -1$。令绝对谱半径 $\lambda_\star \coloneqq \max(\lambda_2, |\lambda_n|) < 1$，绝对**谱隙** $\gamma_\star \coloneqq 1 - \lambda_\star$，弛豫时间 $t_{\mathrm{rel}} \coloneqq 1/\gamma_\star$，最小平稳质量 $\pi_{\min} \coloneqq \min_x \pi(x)$。
>
> 1. **谱隙混合时间上界**：对任意初态 $x\in\mathcal{X}$ 与 $t\ge 0$ 成立
>
> $$
> \|P^t(x,\cdot) - \pi\|_{\mathrm{TV}}
>     \le \frac{1}{2}\,\lambda_\star^t \sqrt{\frac{1}{\pi(x)} - 1}, \tag{15.2}
> $$
>
>   从而对任意 $\varepsilon\in(0,1)$ 有 $t_{\mathrm{mix}}(\varepsilon) \le \max\bigl\{0,\,\bigl\lceil t_{\mathrm{rel}}\ln\bigl(\frac{1}{2\varepsilon\sqrt{\pi_{\min}}}\bigr)\bigr\rceil\bigr\}$。
> 2. **Cheeger 电导不等式**：定义集合 $S\subset\mathcal{X}$ 的边界流 $Q(S,S^c) \coloneqq \sum_{x\in S, y\in S^c}\pi(x)P(x,y)$，链的**电导**（瓶颈比）为
>
> $$
> \Phi_\star \coloneqq \min_{0 < \pi(S)\le 1/2} \frac{Q(S, S^c)}{\pi(S)}.
> $$
>
>   则第二特征值谱隙 $\gamma \coloneqq 1 - \lambda_2$ 满足双侧几何界：
>
> $$
> \frac{\Phi_\star^2}{2} \le \gamma \le 2\Phi_\star. \tag{15.3}
> $$
>
>   （注：卷九第 6 章按升序排列归一化图 Laplacian $\mathcal{L}=I-D^{-1/2}AD^{-1/2}$ 的特征值，与本节降序排列的 $P$ 精确满足 $1-\lambda_2(P)=\lambda_2(\mathcal{L})$，式 (15.3) 即卷九第 6 章定理 6.9 在一般可逆测度上的推广。）

**证明.** (1) 由细致平衡，对任意 $f,g\in L^2(\pi)$ 有

$$
\langle Pf, g\rangle_\pi = \sum_{x,y}\pi(x)P(x,y)f(y)g(x) = \sum_{x,y}\pi(y)P(y,x)f(y)g(x) = \langle f, Pg\rangle_\pi,
$$

故 $P$ 在 $L^2(\pi)$ 上自伴，存在关于 $\langle\cdot,\cdot\rangle_\pi$ 的标准正交特征基 $\{f_1,\dots,f_n\}$，其中 $f_1 \equiv \mathbf{1}$ 对应 $\lambda_1=1$。

固定初态 $x$，定义第 $t$ 步相对密度偏差 $h_t(y) \coloneqq \frac{P^t(x,y)}{\pi(y)} - 1$。验证一步递推：由可逆性 $\pi(y)P(y,z)=\pi(z)P(z,y)$，

$$
(P h_t)(y) = \sum_z P(y,z)\frac{P^t(x,z)}{\pi(z)} - 1
  = \frac{1}{\pi(y)}\sum_z P^t(x,z)P(z,y) - 1
  = h_{t+1}(y),
$$

故 $h_t = P^t h_0$。因 $\langle h_0, \mathbf{1}\rangle_\pi = \sum_y P^0(x,y) - 1 = 0$，$h_0$ 正交于 $f_1$，按特征基展开得 $h_t = \sum_{j=2}^n \lambda_j^t \langle h_0, f_j\rangle_\pi f_j$，于是

$$
\|h_t\|_{L^2(\pi)}^2
  = \sum_{j=2}^n \lambda_j^{2t} \langle h_0, f_j\rangle_\pi^2
  \le \lambda_\star^{2t}\|h_0\|_{L^2(\pi)}^2.
$$

直接计算初值范数：$\|h_0\|_{L^2(\pi)}^2 = \sum_y \pi(y)\bigl(\frac{\mathbf{1}_{\{y=x\}}}{\pi(y)}-1\bigr)^2 = \frac{1}{\pi(x)} - 1$。再由 Cauchy–Schwarz 不等式，

$$
\|P^t(x,\cdot)-\pi\|_{\mathrm{TV}}
  = \frac{1}{2}\sum_y \pi(y)|h_t(y)|
  \le \frac{1}{2}\|h_t\|_{L^2(\pi)}
  \le \frac{1}{2}\lambda_\star^t\sqrt{\frac{1}{\pi(x)}-1},
$$

即证 (15.2)。利用 $\lambda_\star = 1 - \gamma_\star \le e^{-\gamma_\star}$ 与 $\sqrt{\pi_{\min}^{-1}-1} \le \pi_{\min}^{-1/2}$，令 $\frac{1}{2}e^{-\gamma_\star t}\pi_{\min}^{-1/2} \le \varepsilon$ 并取最小非负整数 $t$ 即得混合时间上界。

(2) 仅完整证明几何瓶颈上界 $\gamma \le 2\Phi_\star$（下界 $\Phi_\star^2/2\le\gamma$ 由余面积公式与切比雪夫截断类似卷九第 6 章定理 6.9 的图谱 Cheeger 论证给出）。由 Rayleigh 商变分刻画，

$$
\gamma = 1 - \lambda_2
  = \inf_{\substack{f\neq\mathrm{const}}}\frac{\mathcal{E}(f,f)}{\operatorname{Var}_\pi(f)},
  \qquad
  \mathcal{E}(f,f) \coloneqq \frac{1}{2}\sum_{x,y}\pi(x)P(x,y)\bigl(f(x)-f(y)\bigr)^2.
$$

对任意满足 $0<\pi(S)\le\frac{1}{2}$ 的子集 $S$，取测试函数 $f = \mathbf{1}_S$，则 $\operatorname{Var}_\pi(\mathbf{1}_S) = \pi(S)(1-\pi(S))$，而 Dirichlet 型 $\mathcal{E}(\mathbf{1}_S,\mathbf{1}_S) = \frac{1}{2}\bigl(Q(S,S^c)+Q(S^c,S)\bigr) = Q(S,S^c)$。代入并利用 $1-\pi(S)\ge\frac{1}{2}$：

$$
\gamma \le \frac{Q(S,S^c)}{\pi(S)(1-\pi(S))} \le 2\,\frac{Q(S,S^c)}{\pi(S)},
$$

对所有满足 $\pi(S)\le\frac{1}{2}$ 的集合 $S$ 取下确界即证 $\gamma \le 2\Phi_\star$。 $\blacksquare$

双峰困锁取决于相对于峰质量的流量。若 $0<\pi(S)\le 1/2$，令 $\Phi(S)=Q(S,S^c)/\pi(S)$。从 $\pi(\cdot\mid S)$ 出发，前 $t$ 步内离开 $S$ 的概率至多为 $t\Phi(S)$（在平稳链中对各步跨出事件取并集界，再条件于 $X_0\in S$）。故此时第 $t$ 步的总变差距离至少为 $1-\pi(S)-t\Phi(S)$。若 $\Phi(S)$ 指数小，则谱隙 $\gamma\le 2\Phi(S)$ 指数小，最坏初态混合时间（固定 $\varepsilon<1/2$）至少指数增长。为防止负特征值 $\lambda_n\approx -1$（近周期振荡）拖慢收敛，实用中常构造**懒惰链**。

> [!IMPORTANT] 推论 15.5（懒惰 Markov 链的谱非负性与电导混合时间界）
> 对任意有限不可约且关于 $\pi$ 可逆的转移矩阵 $P$（$|\mathcal{X}|\ge 2$），定义其**懒惰化链** $P_{\mathrm{lazy}} \coloneqq \frac{1}{2}(I + P)$（每步以概率 $\frac{1}{2}$ 留在原地）。则 $P_{\mathrm{lazy}}$ 不可约非周期、关于 $\pi$ 可逆且所有特征值落于 $[0,1]$，从而绝对谱隙恒等于第二特征值谱隙 $\gamma_\star(P_{\mathrm{lazy}}) = \frac{1}{2}\gamma(P) \ge \frac{1}{4}\Phi_\star(P)^2 > 0$，且对任意 $\varepsilon\in(0,1)$ 混合时间满足
>
> $$
> t_{\mathrm{mix}}^{(P_{\mathrm{lazy}})}(\varepsilon)
>   \le \max\!\left\{0,\;\left\lceil \frac{4}{\Phi_\star(P)^2}\ln\!\left(\frac{1}{2\varepsilon\sqrt{\pi_{\min}}}\right)\right\rceil\right\}.
> $$
>
> （懒惰化将谱移入 $[0,1]$ 以消除近周期负特征值振荡的机制与卷九第 6 章习题 6.5 对应。）

**证明.** 由 $P$ 为可逆的行随机阵知其特征值满足 $\lambda_j(P)\in[-1,1]$，故 $P_{\mathrm{lazy}} = \frac{1}{2}(I+P)$ 的特征值为 $\mu_j = \frac{1+\lambda_j(P)}{2}\in[0,1]$。因此 $\lambda_\star(P_{\mathrm{lazy}}) = \mu_2 = 1 - \frac{1}{2}(1-\lambda_2(P))$，即 $\gamma_\star(P_{\mathrm{lazy}}) = \frac{1}{2}\gamma(P)$。因 $P_{\mathrm{lazy}}$ 对角元至少为 $\frac{1}{2}$ 且继承 $P$ 的不可约性，故 $P_{\mathrm{lazy}}$ 自动不可约非周期；结合 Cheeger 下界 $\gamma(P)\ge\Phi_\star(P)^2/2>0$ 与定理 15.4(1) 的谱隙混合时间界立证。 $\blacksquare$

#### 例 15.6（不对称提议失衡与双态链有效样本量（ESS））

1. **遗漏 Hastings 修正项的稳态偏倚**：三态直线图 $1\text{---}2\text{---}3$ 上目标分布为 $\pi=(0.2, 0.3, 0.5)$，提议 $Q$ 在当前态的邻居中均匀选点（$Q_{12}=Q_{32}=1$，$Q_{21}=Q_{23}=0.5$）。若错误地沿用对称 Metropolis 接受率 $\min(1,\pi_j/\pi_i)$ 而遗漏 $Q_{ji}/Q_{ij}$，则转移率变为 $P_{ij} = \frac{1}{d_i}\min(1,\pi_j/\pi_i)$，令 $d_i\pi_i$ 取代 $\pi_i$ 成为细致平衡权重，真实平稳分布畸变为正比于 $(1\times 2,\, 2\times 3,\, 1\times 5)=(2,6,5)$（中态概率由 $0.3$ 膨胀至 $6/13\approx 0.4615$）；补回比率 $Q_{ji}/Q_{ij}$ 后即严格恢复 $\pi$。
2. **混合时间与有效样本量**（ESS）：对处于平稳态的标量观测量 $f(X_t)$，记滞后 $k$ 自相关为 $\rho_k$，长链均值 $\bar{f}_N = \frac{1}{N}\sum_{t=1}^N f(X_t)$ 的渐近方差为 $\frac{\operatorname{Var}_\pi(f)}{N}\tau_{\mathrm{int}}$，其中积分自相关时间 $\tau_{\mathrm{int}} \coloneqq 1 + 2\sum_{k=1}^\infty \rho_k$，**有效样本量**定义为 $\mathrm{ESS} \coloneqq N/\tau_{\mathrm{int}}$。若两峰压缩为二态链，转移率 $P_{LR}=0.01, P_{RL}=0.03$，则 $\pi=(3/4,1/4)$、$\lambda_2=0.96$，自相关 $\rho_k=0.96^k$，故 $\tau_{\mathrm{int}} = \frac{1+0.96}{1-0.96}=49$——每 $49$ 步抽样仅等价于 $1$ 个独立样本。

## 15.2 Langevin 动力学、HMC 与强对数凹采样界（LSI）

在连续高维空间 ${\mathbb{R}}^d$ 上，若目标密度 $\pi(x) \propto e^{-U(x)}$ 光滑可微，单纯随机游走 MH 不利用势能梯度 $\nabla U(x)$。对标准高斯等乘积目标，各坐标独立高斯提议的标准差通常须缩为 $O(d^{-1/2})$ 才能使平稳平均接受率不趋于零。借助随机微分方程与 Hamilton 力学引入梯度漂移与动量，能显著提升高维扩展性。

> [!NOTE] 定义 15.7（过阻尼/欠阻尼 Langevin 动力学、ULA/MALA 与 HMC）
> 设目标密度 $\pi(x) \propto e^{-U(x)}$（$U\in C^2({\mathbb{R}}^d)$），$W_t$ 为 $d$ 维标准布朗运动。
>
> 1. **过阻尼 Langevin 扩散与 ULA/MALA**：连续过程满足 SDE
>
> $$
> \mathrm{d} X_t = -\nabla U(X_t)\,\mathrm{d} t + \sqrt{2}\,\mathrm{d} W_t. \tag{15.4}
> $$
>
>   对其作步长 $h>0$ 的 Euler–Maruyama 离散得**未校正 Langevin 算法（ULA）**：$X_{k+1} = X_k - h\nabla U(X_k) + \sqrt{2h}\,\xi_k$（$\xi_k\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,I_d)$）。若将 ULA 一步作为 MH 提议核 $Q_h(x,\cdot)=\mathcal{N}(x-h\nabla U(x), 2h I_d)$ 并附加接受/拒绝检验，即得精确保持 $\pi$ 不变的 **Metropolis 校正 Langevin 算法（MALA）**。
> 2. **欠阻尼 Langevin 动力学**：引入速度（动量）$V_t\in{\mathbb{R}}^d$ 与摩擦系数 $\gamma > 0$：
>
> $$
> \mathrm{d} X_t = V_t\,\mathrm{d} t,
>     \qquad
>     \mathrm{d} V_t = -\nabla U(X_t)\,\mathrm{d} t - \gamma V_t\,\mathrm{d} t + \sqrt{2\gamma}\,\mathrm{d} W_t,
> $$
>
>   其相空间平稳密度为联合测度 $\bar{\pi}(x,v) \propto \exp\!\bigl(-U(x)-\frac{1}{2}\|v\|_2^2\bigr)$。
> 3. **Hamilton 蒙特卡洛**（HMC）：在扩展相空间定义总能量 $H(x,p) \coloneqq U(x) + \frac{1}{2}\|p\|_2^2$。每步刷新独立动量 $p\sim\mathcal{N}(0,I_d)$，用 $L$ 步步长为 $\varepsilon$ 的辛**蛙跳积分**（第 7 章）：
>
> $$
> p \gets p - \tfrac{\varepsilon}{2}\nabla U(x),\quad
>     x \gets x + \varepsilon p,\quad
>     p \gets p - \tfrac{\varepsilon}{2}\nabla U(x),
> $$
>
>   到达 $(x',p')$ 后翻转动量 $(x',-p')$ 以满足时间可逆性。因蛙跳映射严格保相空间体积（Jacobian 行列式恒为 $1$），MH 接受率简化为 $\min\!\bigl(1, \exp(H(x,p)-H(x',p'))\bigr)$。

> [!IMPORTANT] 命题 15.8（HMC 蛙跳提议的体积保持与联合平稳性）
> 记单步蛙跳映射为 $\Phi_\varepsilon:{\mathbb{R}}^{2d}\to{\mathbb{R}}^{2d}$，动量翻转为 $R(x,p)\coloneqq(x,-p)$，复合映射 $\Psi \coloneqq R\circ\Phi_\varepsilon^L$。则 $\Psi$ 为保体积对合映射（$\Psi\circ\Psi=\mathrm{id}$ 且 $|\det D\Psi|\equiv 1$），从而带接受率 $\alpha\bigl((x,p),\Psi(x,p)\bigr) = \min\bigl(1, e^{H(x,p)-H(\Psi(x,p))}\bigr)$ 的 HMC 转移步严格保持联合密度 $\bar{\pi}(x,p)\propto e^{-H(x,p)}$ 及边际目标 $\pi(x)$ 不变。

**证明.** 单步蛙跳可分解为三个剪切映射的复合：$(x,p)\mapsto (x, p-\frac{\varepsilon}{2}\nabla U(x))$、$(x,p)\mapsto (x+\varepsilon p, p)$ 与 $(x,p)\mapsto (x, p-\frac{\varepsilon}{2}\nabla U(x))$。每个剪切的 Jacobian 均为单位三角矩阵，行列式恒为 $1$；动量翻转 $R$ 满足 $|\det DR|=1$，故由链式法则 $|\det D\Psi|\equiv 1$（相空间体积保持）。由蛙跳对称性直接验证 $R\circ\Phi_\varepsilon\circ R = \Phi_\varepsilon^{-1}$，递推 $L$ 次得 $R\circ\Phi_\varepsilon^L\circ R = \Phi_\varepsilon^{-L}$，即 $\Psi^2 = R\circ\Phi_\varepsilon^L\circ R\circ\Phi_\varepsilon^L = \mathrm{id}$。对任意相空间区域 $A,B$，因 $\Psi$ 对合且保体积、$H(x,-p)=H(x,p)$，变量替换 $z'=\Psi(z)$ 给出

$$
\begin{aligned}
&\int_A \mathbf{1}_B(\Psi(z))\,\bar{\pi}(z)\min\!\left(1, \frac{\bar{\pi}(\Psi(z))}{\bar{\pi}(z)}\right)\mathrm{d} z \\
  &\qquad = \int_{\Psi(A)\cap B} \min\!\bigl\{\bar{\pi}(\Psi(z')),\,\bar{\pi}(z')\bigr\}\,\mathrm{d} z',
\end{aligned}
$$

关于 $(A,B)$ 完全对称，故联合密度 $\bar{\pi}$ 满足细致平衡。又因动量刷新独立抽自 $\mathcal{N}(0,I_d)$ 且保持 $\bar{\pi}$ 不变，两步复合仍以 $\bar{\pi}$ 为平稳分布，对 $p$ 积分即得边际平稳性。 $\blacksquare$

标准 HMC 的实际效率高度依赖蛙跳步数 $L$：步数过短会退化为随机游走，步数过长则轨道绕回起点白耗梯度计算。另一方面，若放弃随机抽样而用一族确定性粒子直接在函数空间沿最速方向驱动分布逼近 $\pi$，便得到连接 MCMC 与变分推断的 Stein 粒子流方法。

> [!IMPORTANT] 命题 15.9（无回转采样器（NUTS）与 Stein 变分梯度下降（SVGD））
> 1. **无回转采样器**（No-U-Turn Sampler, NUTS）：为自动确定 HMC 的积分步数 $L$，NUTS 从当前相点 $(x_0,p_0)$ 出发，沿正向（$+\varepsilon$）与反向（$-\varepsilon$）每次随机选取一个方向倍增构造递归二叉树蛙跳轨道；记当前轨道的左、右端点相状态为 $(x^-,p^-)$ 与 $(x^+,p^+)$，一旦触发**回转判据**
>
> $$
> \langle x^+ - x^-,\, p^-\rangle < 0
>     \qquad\text{或}\qquad
>     \langle x^+ - x^-,\, p^+\rangle < 0
> $$
>
>   （相应方向上端点间距开始缩短），便停止扩张。此判据也须递归检查平衡子树。原始切片版 NUTS 只在满足切片约束、且从任一候选起步都能以相同概率重建同一树与候选集的点中均匀抽样，从而保持 $\bar{\pi}$ 不变。单靠端点停止规则没有这个保证。
> 2. **Stein 变分梯度下降**（SVGD）：设 $k:{\mathbb{R}}^d\times{\mathbb{R}}^d\to{\mathbb{R}}$ 为光滑正定核，对应向量值再生核 Hilbert 空间（RKHS）$\mathcal{H}_k^d$。对光滑向量场 $\phi\in\mathcal{H}_k^d$，定义**Langevin Stein 算子** $(\mathcal{A}_\pi \phi)(x) \coloneqq \phi(x)\nabla\ln\pi(x)^T + \nabla\phi(x)$。考虑无穷小推前变换 $T_\varepsilon(x) \coloneqq x + \varepsilon\phi(x)$ 将当前分布 $\rho$ 映为 $\rho_\varepsilon = (T_\varepsilon)_\#\rho$，设 $\rho$ 有光滑密度且相对熵有限，$T_\varepsilon$ 在小扰动下为微分同胚，各期望存在且可在积分下求导。则相对熵在 $\varepsilon=0$ 处的方向导数满足
>
> $$
> \left.\frac{\mathrm{d}}{\mathrm{d}\varepsilon}\mathrm{KL}\bigl((T_\varepsilon)_\#\rho \Vert \pi\bigr)\right|_{\varepsilon=0}
>     = -\mathbb{E}_{X\sim\rho}\bigl[\operatorname{Tr}(\mathcal{A}_\pi\phi(X))\bigr]
>     = -\langle \phi,\, \phi_{\rho,\pi}^*\rangle_{\mathcal{H}_k^d}, \tag{15.5}
> $$
>
>   其中沿单位球 $\|\phi\|_{\mathcal{H}_k^d}\le 1$ 使 KL 下降最快的闭式方向（非零时归一化为 $\phi_{\rho,\pi}^*/\|\phi_{\rho,\pi}^*\|_{\mathcal{H}_k^d}$ 即达单位球极小）为
>
> $$
> \phi_{\rho,\pi}^*(x)
>     = \mathbb{E}_{y\sim\rho}\!\bigl[k(y,x)\nabla\ln\pi(y) + \nabla_y k(y,x)\bigr]. \tag{15.6}
> $$
>
>   用 $N$ 个粒子的经验均值近似式 (15.6) 中的期望，即得确定性迭代 $x_i^{(\ell+1)} = x_i^{(\ell)} + \varepsilon_\ell\,\phi_{\hat\rho_\ell,\pi}^*(x_i^{(\ell)})$，其中 $\hat\rho_\ell=N^{-1}\sum_j\delta_{x_j^{(\ell)}}$。这是对速度场的近似，经验测度相对于连续目标的 KL 本身为无穷大。对高斯核，第一项为加权得分，第二项使不同位置的粒子相互排斥，但完全重合的粒子仍会同步移动。当 $N=1$ 时算法退化为最大后验 MAP 梯度上升。

**(2) 的变分导数推导.** 由变量替换公式，$\rho_\varepsilon(T_\varepsilon(x))|\det(I_d + \varepsilon D\phi(x))| = \rho(x)$，取对数展开得 $\ln\rho_\varepsilon(T_\varepsilon(x)) = \ln\rho(x) - \varepsilon\operatorname{div}\phi(x) + O(\varepsilon^2)$。同理 $\ln\pi(T_\varepsilon(x)) = \ln\pi(x) + \varepsilon\langle\nabla\ln\pi(x), \phi(x)\rangle + O(\varepsilon^2)$。相减后关于 $X\sim\rho$ 求期望，立得 $\left.\frac{\mathrm{d}}{\mathrm{d}\varepsilon}\mathrm{KL}(\rho_\varepsilon\Vert\pi)\right|_{\varepsilon=0} = -\mathbb{E}_\rho[\operatorname{div}\phi(X) + \langle\nabla\ln\pi(X), \phi(X)\rangle] = -\mathbb{E}_\rho[\operatorname{Tr}(\mathcal{A}_\pi\phi(X))]$。利用 RKHS 的再生性质 $\phi_r(y) = \langle \phi_r, k(y,\cdot)\rangle_{\mathcal{H}_k}$ 与导数再生性质 $\partial_{y_r}\phi_r(y) = \langle \phi_r, \partial_{y_r} k(y,\cdot)\rangle_{\mathcal{H}_k}$，将期望移入内积即证 (15.5) 与 (15.6)（其最大下降率 $\|\phi_{\rho,\pi}^*\|_{\mathcal{H}_k^d}$ 即**核化 Stein 差异**，KSD）。 $\blacksquare$

在连续时间下，过阻尼 Langevin 扩散 (15.4) 的边际密度 $\rho_t = \operatorname{Law}(X_t)$ 满足 **Fokker–Planck 方程**

$$
\partial_t \rho_t
  = \operatorname{div}(\rho_t \nabla U) + \Delta \rho_t
  = \operatorname{div}\!\left(\rho_t\,\nabla\ln\frac{\rho_t}{\pi}\right). \tag{15.7}
$$

当目标分布满足对数 Sobolev 不等式（特别地，强对数凹目标满足 Bakry–Émery 判据）时，(15.7) 沿**相对熵**（KL 散度）$\mathrm{KL}(\rho\Vert\pi) \coloneqq \int \rho\ln(\rho/\pi)\,\mathrm{d} x$ 呈严格指数收敛。

> [!IMPORTANT] 定理 15.10（对数 Sobolev 不等式（LSI）与 Langevin 扩散 KL 指数衰减）
> 定义分布 $\rho$ 相对于 $\pi$ 的**相对 Fisher 信息**为 $I(\rho\Vert\pi) \coloneqq \int \rho\,\bigl\|\nabla\ln(\rho/\pi)\bigr\|_2^2\,\mathrm{d} x$。称目标测度 $\pi$ 满足常数为 $C_{\mathrm{LSI}}>0$ 的**对数 Sobolev 不等式（LSI）**，若对一切光滑正概率密度 $\rho$ 均有
>
> $$
> \mathrm{KL}(\rho\Vert\pi) \le \frac{C_{\mathrm{LSI}}}{2}\,I(\rho\Vert\pi). \tag{15.8}
> $$
>
> （作振幅代换 $f\coloneqq\sqrt{\rho/\pi}$ 后，(15.8) 化为 $\int f^2\ln f^2\,\mathrm{d}\pi - (\int f^2\,\mathrm{d}\pi)\ln\int f^2\,\mathrm{d}\pi \le 2C_{\mathrm{LSI}}\int\|\nabla f\|_2^2\,\mathrm{d}\pi$，与卷五第 6 章习题 6.5 的高斯对数 Sobolev 振幅形式精确等价。）
>
> 1. **KL 指数收敛**：若 $\pi$ 满足常数为 $C_{\mathrm{LSI}}$ 的 LSI，则过阻尼 Langevin 扩散 (15.4) 的律 $\rho_t$ 对一切 $t\ge 0$ 满足
>
> $$
> \mathrm{KL}(\rho_t\Vert\pi) \le \exp\!\left(-\frac{2t}{C_{\mathrm{LSI}}}\right)\mathrm{KL}(\rho_0\Vert\pi). \tag{15.9}
> $$
> 2. **Bakry–Émery 强对数凹判据**：若势能 $U$ 为 $m$-强凸函数（即对一切 $x\in{\mathbb{R}}^d$ 有 $\nabla^2 U(x) \succeq m I_d$，$m>0$），则 $\pi\propto e^{-U}$ 必满足 LSI 且 $C_{\mathrm{LSI}} \le 1/m$，从而 $\mathrm{KL}(\rho_t\Vert\pi)\le e^{-2mt}\mathrm{KL}(\rho_0\Vert\pi)$，且结合 Pinsker 不等式得 $\|\rho_t-\pi\|_{\mathrm{TV}}\le \sqrt{\frac{1}{2}\mathrm{KL}(\rho_0\Vert\pi)}\,e^{-mt}$。

**证明.** 重点完整证明 (1)。假设 $\rho_t$ 光滑且在无穷远足够快衰减使分部积分边界项消失。首先推导 **de Bruijn 耗散恒等式**：对 $\mathrm{KL}(\rho_t\Vert\pi) = \int_{{\mathbb{R}}^d} \rho_t \ln\frac{\rho_t}{\pi}\,\mathrm{d} x$ 关于时间 $t$ 求导，利用 $\int \partial_t\rho_t\,\mathrm{d} x = \frac{\mathrm{d}}{\mathrm{d} t}\int\rho_t\,\mathrm{d} x = 0$，代入 Fokker–Planck 方程 (15.7) 并施行分部积分：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\mathrm{KL}(\rho_t\Vert\pi)
  &= \int_{{\mathbb{R}}^d} \left(\ln\frac{\rho_t}{\pi} + 1\right)\partial_t\rho_t\,\mathrm{d} x
   = \int_{{\mathbb{R}}^d} \ln\frac{\rho_t}{\pi}\,\operatorname{div}\!\left(\rho_t\nabla\ln\frac{\rho_t}{\pi}\right)\mathrm{d} x \\
  &= -\int_{{\mathbb{R}}^d} \left\langle \nabla\ln\frac{\rho_t}{\pi},\; \rho_t\nabla\ln\frac{\rho_t}{\pi}\right\rangle\mathrm{d} x
   = -I(\rho_t\Vert\pi).
\end{aligned}
$$

将 LSI 条件 (15.8)（即 $-I(\rho_t\Vert\pi)\le -\frac{2}{C_{\mathrm{LSI}}}\mathrm{KL}(\rho_t\Vert\pi)$）代入上述等式，得微分不等式

$$
\frac{\mathrm{d}}{\mathrm{d} t}\mathrm{KL}(\rho_t\Vert\pi)
  \le -\frac{2}{C_{\mathrm{LSI}}}\mathrm{KL}(\rho_t\Vert\pi).
$$

两边同乘积分因子 $e^{2t/C_{\mathrm{LSI}}}$，得 $\frac{\mathrm{d}}{\mathrm{d} t}\bigl(e^{2t/C_{\mathrm{LSI}}}\mathrm{KL}(\rho_t\Vert\pi)\bigr) \le 0$，从 $0$ 积分至 $t$ 即证 (15.9)。注意该衰减率 $2/C_{\mathrm{LSI}}$ 对任意维数 $d$ 均无显式维数依赖；强对数凹下的 $C_{\mathrm{LSI}}\le 1/m$ 亦可通过对相对 Fisher 信息再次求导（$\frac{\mathrm{d}}{\mathrm{d} t}I(\rho_t\Vert\pi)\le -2m I(\rho_t\Vert\pi)$）并积分至 $t\to\infty$ 直接导出。 $\blacksquare$

> [!IMPORTANT] 引理 15.11（LSI 严格蕴含 Poincaré（谱隙）不等式）
> 若概率测度 $\pi$ 满足常数为 $C_{\mathrm{LSI}}$ 的对数 Sobolev 不等式 (15.8)，则它必满足常数 $C_{\mathrm{PI}} \le C_{\mathrm{LSI}}$ 的 **Poincaré 不等式**：对一切光滑测试函数 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 有
>
> $$
> \operatorname{Var}_\pi(f) \le C_{\mathrm{LSI}}\,\mathbb{E}_\pi\bigl[\|\nabla f\|_2^2\bigr].
> $$

**证明.** 不妨设 $f$ 光滑有界且 $\mathbb{E}_\pi[f]=0$。对充分小的 $|\varepsilon|$，取光滑正概率密度 $\rho_\varepsilon \coloneqq (1 + \varepsilon f)\pi$（满足 $\int\rho_\varepsilon\,\mathrm{d} x = 1$）。按 $\varepsilon\to 0$ 作二阶 Taylor 展开：由 $(1+u)\ln(1+u) = u + \frac{1}{2}u^2 + O(u^3)$ 与 $\mathbb{E}_\pi[f]=0$ 得

$$
\mathrm{KL}(\rho_\varepsilon\Vert\pi)
  = \mathbb{E}_\pi\!\bigl[(1+\varepsilon f)\ln(1+\varepsilon f)\bigr]
  = \frac{\varepsilon^2}{2}\mathbb{E}_\pi[f^2] + O(\varepsilon^3).
$$

另一方面，因 $\nabla\ln(\rho_\varepsilon/\pi) = \frac{\varepsilon\nabla f}{1+\varepsilon f}$，相对 Fisher 信息展开为

$$
I(\rho_\varepsilon\Vert\pi)
  = \mathbb{E}_\pi\!\left[\frac{\varepsilon^2 \|\nabla f\|_2^2}{1+\varepsilon f}\right]
  = \varepsilon^2 \mathbb{E}_\pi\bigl[\|\nabla f\|_2^2\bigr] + O(\varepsilon^3).
$$

将两式代入 (15.8)，两边同除以 $\varepsilon^2/2$ 并令 $\varepsilon\to 0$，立得 $\operatorname{Var}_\pi(f) = \mathbb{E}_\pi[f^2] \le C_{\mathrm{LSI}}\,\mathbb{E}_\pi[\|\nabla f\|_2^2]$。 $\blacksquare$

在上述 LSI 条件下，连续时间 Langevin 扩散以指数速度收敛至 $\pi$。但若用固定步长 $h>0$ 的 ULA 离散化，即使在标准高斯目标上也会留下无法靠增加步数消除的偏差。以下例子中，稳态方差误差为 $O(h)$，而 KL 散度为 $O(dh^2)$。

> [!IMPORTANT] 命题 15.12（反例：高斯目标上 ULA 的精确平稳分布与步长渐近偏差）
> 对 $d$ 维标准高斯目标 $\pi = \mathcal{N}(0,I_d)$（$U(x)=\frac{1}{2}\|x\|_2^2$），步长 $h>0$ 的 ULA 递推为 $X_{k+1} = (1-h)X_k + \sqrt{2h}\,\xi_k$（$\xi_k\sim\mathcal{N}(0,I_d)$）。
>
> 1. 当且仅当 $0 < h < 2$ 时链稳定遍历，其唯一平稳分布为各向同性高斯 $\pi_h = \mathcal{N}\bigl(0, v_h I_d\bigr)$，其中精确平稳方差为
>
> $$
> v_h = \frac{1}{1 - h/2} > 1.
> $$
> 2. 无论运行多少步，ULA 平稳分布与真实目标之间始终残留非零渐近偏差：
>
> $$
> \mathrm{KL}(\pi_h\Vert\pi) = \frac{d}{2}\left(\frac{1}{1 - h/2} - 1 + \ln\Bigl(1 - \frac{h}{2}\Bigr)\right)
>     = \frac{d h^2}{16} + O(d h^3).
> $$

**证明.** 记 $a=1-h$。独立高斯噪声使 $X_k$ 的特征函数等于 $\varphi_0(a^k u)\exp(-h\|u\|_2^2\sum_{j=0}^{k-1}a^{2j})$。若 $|a|\ge 1$，则对每个 $u\ne 0$ 该式趋于零，与任何平稳分布的特征函数在原点连续矛盾。若 $|a|<1$，则从任意初态收敛到 $\mathcal{N}(0,v_h I_d)$，其中 $v_h=2h/(1-a^2)=(1-h/2)^{-1}$，代回递推即知此分布平稳。代入两中心高斯分布的精确 KL 公式 $\mathrm{KL}(\mathcal{N}(0,v_h I_d)\Vert\mathcal{N}(0,I_d)) = \frac{d}{2}(v_h - 1 - \ln v_h)$，将 $v_h = (1-h/2)^{-1}$ 展开 $\frac{1}{1-u} - 1 + \ln(1-u) = (u+u^2+\cdots) - (u+\frac{1}{2}u^2+\cdots) = \frac{u^2}{2}+O(u^3)$（$u=h/2$），即得 $\frac{d h^2}{16} + O(d h^3)$。 $\blacksquare$

对一般目标，下面给出的偏差上界可以比这一特例更宽。将定理 15.10 的连续时间耗散论证与分段常漂移插值相结合，即可在 $L$-光滑势能与 $\alpha$-LSI 条件下严格建立离散时间 ULA 的非渐近 KL 收敛与步长复杂度界。

> [!IMPORTANT] 定理 15.13（离散时间 ULA 的非渐近 KL 收敛与 $O(d/\varepsilon)$ 复杂度界）
> 设目标分布 $\pi(x) \propto e^{-U(x)}$ 满足两项条件：(1) 势能 $U\in C^2({\mathbb{R}}^d)$ 为 $L$-光滑函数（$\|\nabla U(x)-\nabla U(y)\|_2 \le L\|x-y\|_2$，等价于 $-L I_d\preceq \nabla^2 U\preceq L I_d$）；(2) $\pi$ 满足常数为 $C_{\mathrm{LSI}} = 1/\alpha$ 的对数 Sobolev 不等式（$\alpha > 0$，记条件数 $\kappa \coloneqq L/\alpha \ge 1$）。记步长为 $h$ 的 ULA 第 $k$ 步边际分布为 $\rho_k = \operatorname{Law}(X_k)$。设起始相对熵 $K_0=\mathrm{KL}(\rho_0\Vert\pi)<\infty$。
>
> 1. **单步 KL 递推与 $k$ 步非渐近界**：只要步长满足 $0 < h \le \frac{\alpha}{4 L^2}$，对一切 $k\ge 0$ 成立
>
> $$
> \mathrm{KL}(\rho_{k+1}\Vert\pi)
>     \le e^{-\alpha h}\,\mathrm{KL}(\rho_k\Vert\pi) + 2 d L^2 h^2, \tag{15.10}
> $$
>
>   展开 $k$ 步即得显式收敛与离散化偏差分解：
>
> $$
> \mathrm{KL}(\rho_k\Vert\pi)
>     \le e^{-\alpha h k}\,\mathrm{KL}(\rho_0\Vert\pi) + \frac{8 d L^2 h}{3\alpha}. \tag{15.11}
> $$
> 2. **步数复杂度**：欲使 $\mathrm{KL}(\rho_k\Vert\pi) \le \varepsilon$，当 $K_0\le\varepsilon$ 时无需迭代。否则选取步长 $h \coloneqq \min\!\left(\frac{\alpha}{4 L^2},\, \frac{3\alpha\varepsilon}{16 d L^2}\right)$，则在迭代步数
>
> $$
> k \ge \left\lceil \frac{1}{\alpha h}\ln\frac{2\,\mathrm{KL}(\rho_0\Vert\pi)}{\varepsilon}\right\rceil
>     = O\!\left(\frac{d \kappa^2}{\varepsilon}\ln\frac{\mathrm{KL}(\rho_0\Vert\pi)}{\varepsilon}\right)
> $$
>
>   后即可保证 $\mathrm{KL}(\rho_k\Vert\pi) \le \varepsilon$（结合 Pinsker 不等式，若要求总变差误差 $\|\rho_k-\pi\|_{\mathrm{TV}}\le\varepsilon_{\mathrm{TV}}$，则取 $\varepsilon = 2\varepsilon_{\mathrm{TV}}^2$，复杂度为 $\widetilde{O}(d\kappa^2/\varepsilon_{\mathrm{TV}}^2)$）。

**证明.** 考察单步 ULA 的连续时间线性插值 $X_t \coloneqq X_0 - t\nabla U(X_0) + \sqrt{2} W_t$（$t\in[0,h]$，$W_t$ 为独立标准布朗运动），记 $\rho_t \coloneqq \operatorname{Law}(X_t)$，则 $\rho_h = \rho_1$。给定 $X_0$ 时条件密度 $\rho_{t|0}$ 满足常漂移 Fokker–Planck 方程 $\partial_t\rho_{t|0} = \operatorname{div}(\rho_{t|0}\nabla U(X_0)) + \Delta\rho_{t|0}$；对 $X_0$ 取期望边际化并配凑 $\Delta\rho_t + \operatorname{div}(\rho_t\nabla U) = \operatorname{div}(\rho_t\nabla\ln\frac{\rho_t}{\pi})$，得

$$
\partial_t\rho_t
  = \operatorname{div}\!\left(\rho_t\Bigl(\nabla\ln\frac{\rho_t}{\pi} + \mathbb{E}\bigl[\nabla U(X_0)-\nabla U(X_t)\mid X_t\bigr]\Bigr)\right).
$$

沿 $t\in[0,h]$ 对 $\mathrm{KL}(\rho_t\Vert\pi)$ 求导并分部积分，再对交叉内积应用 Young 不等式 $\langle a,b\rangle \le \frac{1}{4}\|a\|_2^2 + \|b\|_2^2$ 与 $L$-光滑性：

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\mathrm{KL}(\rho_t\Vert\pi)
  &= -I(\rho_t\Vert\pi)
     + \mathbb{E}\!\left[\left\langle \nabla\ln\frac{\rho_t(X_t)}{\pi(X_t)},\; \nabla U(X_t) - \nabla U(X_0)\right\rangle\right] \\
  &\le -\frac{3}{4} I(\rho_t\Vert\pi) + L^2\,\mathbb{E}\bigl[\|X_t - X_0\|_2^2\bigr].
\end{aligned}
$$

因为 $W_t$ 独立于 $X_0$，有 $\mathbb{E}[\|X_t - X_0\|_2^2] = t^2\mathbb{E}[\|\nabla U(X_0)\|_2^2] + 2 d t$。下估计 $\mathbb{E}[\|\nabla U(X_0)\|_2^2]$：取 $(X_0,Y)$ 为 $\rho_0$ 与 $\pi$ 的 2-Wasserstein 最优耦合（第 16 章），先由分部积分得平稳态梯度二阶矩界 $\mathbb{E}_\pi[\|\nabla U(Y)\|_2^2] = \mathbb{E}_\pi[\Delta U(Y)] \le d L$；再由 Otto–Villani 定理（$\alpha$-LSI 蕴含 Talagrand 传输熵不等式 $W_2^2(\rho_0,\pi) \le \frac{2}{\alpha}\mathrm{KL}(\rho_0\Vert\pi)$），

$$
\begin{aligned}
\mathbb{E}\bigl[\|\nabla U(X_0)\|_2^2\bigr]
  &\le 2\,\mathbb{E}\bigl[\|\nabla U(X_0)-\nabla U(Y)\|_2^2\bigr] + 2\,\mathbb{E}_\pi\bigl[\|\nabla U(Y)\|_2^2\bigr] \\
  &\le 2 L^2W_2^2(\rho_0,\pi) + 2 d L
   \le \frac{4 L^2}{\alpha}\mathrm{KL}(\rho_0\Vert\pi) + 2 d L.
\end{aligned}
$$

结合 $\alpha$-LSI（$-I(\rho_t\Vert\pi)\le -2\alpha\mathrm{KL}(\rho_t\Vert\pi)$），记 $f(t)\coloneqq\mathrm{KL}(\rho_t\Vert\pi)$，得微分不等式

$$
f'(t) \le -\frac{3}{2}\alpha f(t) + \frac{4 L^4}{\alpha} t^2 f(0) + 2 d L^2 t + 2 d L^3 t^2.
$$

同乘积分因子 $e^{\frac{3}{2}\alpha t}$ 并在 $[0,h]$ 积分（利用 $e^{\frac{3}{2}\alpha t}\le e^{\frac{3}{2}\alpha h}$），整理得

$$
f(h)
  \le \left(e^{-\frac{3}{2}\alpha h} + \frac{4 L^4 h^3}{3\alpha}\right) f(0)
    + d L^2 h^2 + \frac{2}{3} d L^3 h^3.
$$

当 $0 < h \le \frac{\alpha}{4 L^2}$ 时，由 $\alpha\le L$ 知 $\alpha h \le \frac{1}{4}$ 且 $L h \le \frac{1}{4}$。直接核验：(a) $e^{-\alpha h} - e^{-\frac{3}{2}\alpha h} = e^{-\alpha h}(1 - e^{-\frac{1}{2}\alpha h}) \ge e^{-1/4}\cdot\frac{7}{16}\alpha h > \frac{1}{3}\alpha h$，而 $\frac{4 L^4 h^3}{3\alpha} \le \frac{1}{12}\alpha h < \frac{1}{3}\alpha h$，故 $f(0)$ 系数不超过 $e^{-\alpha h}$；(b) 偏差项满足 $(1 + \frac{2}{3}Lh) d L^2 h^2 \le \frac{7}{6}d L^2 h^2 \le 2 d L^2 h^2$。即证单步递推 (15.10)。反复迭代 $k$ 次，对几何级数求和并利用 $1 - e^{-\alpha h} \ge \frac{3}{4}\alpha h$（$\alpha h\le\frac{1}{4}$），得

$$
\mathrm{KL}(\rho_k\Vert\pi)
  \le e^{-\alpha h k}\mathrm{KL}(\rho_0\Vert\pi) + \frac{2 d L^2 h^2}{1 - e^{-\alpha h}}
  \le e^{-\alpha h k}\mathrm{KL}(\rho_0\Vert\pi) + \frac{8 d L^2 h}{3\alpha},
$$

即证 (15.11)。最后令两项分别不超过 $\varepsilon/2$ 即得 (2) 的步长与复杂度界。 $\blacksquare$

MALA、HMC 与 NUTS 正确校正后精确保持目标分布，因而没有 ULA 这样的离散化稳态偏差。若还可证明相应误差以固定几何速率衰减，达到精度 $\varepsilon$ 的步数对 $1/\varepsilon$ 仅呈对数增长。平稳性本身并不保证这样的混合速度。表 15.1 汇总主要方法，其中维数缩放指适当光滑的独立同分布乘积目标上的典型标度。




**表 15.1：高维分布采样、粒子流与变分/图模型推断方法核心特征对比**


| 方法 | 梯度 / 条件需求 | 渐近偏差 | 高维与多峰特征 |
| --- | --- | --- | --- |
| 随机游走 MH | 无需 $\nabla U$ | 无偏 | 步长缩为 $O(d^{-1/2})$，易困单峰 |
| Gibbs / 切片 | 全条件或密度值 | 无偏 | 无拒绝率调参；强相关坐标慢混合 |
| ULA | 需 $\nabla U$ | $O(d\kappa L h)$ | $\widetilde O(d\kappa^2/\varepsilon)$ 步达到 KL 精度 $\varepsilon$；高 ESS 易掩偏差 |
| MALA | 需 $\nabla U$ | 无偏 | 时间步长 $h=O(d^{-1/3})$（空间尺度 $O(d^{-1/6})$） |
| HMC / NUTS | 需 $\nabla U$ | 无偏 | 辛动量长步探索，NUTS 自动选步数 |
| SVGD | 需 $\nabla U$ + 核 $k$ | 有限粒子有偏 | 确定性粒子流，排斥项有助于保持多样性 |
| 平均场 CAVI | 闭式/期望 | 有结构偏差 | 快速优化，低估方差且漏多峰 |
| 置信传播 BP | 局部因子势函数 | 树精确/环近似 | 对应 Bethe 自由能驻点；支持分布式 |

> [!WARNING] 高有效样本量掩盖 ULA 渐近偏差的诊断幻觉
> 在命题 15.12 的一维标准高斯模型中，若取大步长 $h=1$，ULA 退化为 $X_{k+1} = \sqrt{2}\,\xi_k$：样本彼此完全独立（$\rho_k=0$，$\mathrm{ESS}=N$），轨迹图与自相关诊断呈现混合良好的假象。然而其真实平稳方差为 $v_1 = 2$，方差相对偏差高达 $100\%$。在评估采样器品质时，必须同时报告混合相关性（ESS）与稳态偏差（或启用 MALA/HMC 校正）。

## 15.3 变分推断、概率图模型与统计物理推断

### 15.3.1 变分推断（ELBO、CAVI、EM）与 JKO 梯度流

当数据规模庞大、运行长链 MCMC 代价过高时，**变分推断（VI）**放弃渐近无偏采样，改为在易于处理的分布族 $\mathcal{Q}$ 中通过显式优化寻找距真实后验 $p(z\mid x)$ 最近（最小化反向 KL 散度）的近似分布 $q^*$。

> [!IMPORTANT] 定理 15.14（ELBO 恒等式、平均场 CAVI 单调性与 EM 统一）
> 设联合概率密度为 $p(x,z) = p(x)\,p(z\mid x)$，变分密度 $q(z)$ 关于后验 $p(z\mid x)$ 绝对连续。设 $0<p(x)<\infty$，以下相对熵及所需对数期望有限，坐标更新可归一化。定义**证据下界（ELBO）**为
>
> $$
> \mathrm{ELBO}(q) \coloneqq \mathbb{E}_{z\sim q}\!\left[\ln p(x,z) - \ln q(z)\right].
> $$
>
>
> 1. **ELBO 分解恒等式**：对数边际证据满足精确恒等式
>
> $$
> \ln p(x) = \mathrm{ELBO}(q) + \mathrm{KL}\bigl(q(z)\Vert p(z\mid x)\bigr). \tag{15.12}
> $$
>
>   因为 $\mathrm{KL} \ge 0$，故 $\mathrm{ELBO}(q)\le \ln p(x)$，且最大化 $\mathrm{ELBO}(q)$ 严格等价于极小化 $\mathrm{KL}(q\Vert p(\cdot\mid x))$。
> 2. **平均场 CAVI 最优坐标更新与单调性**：在平均场乘积族 $q(z) = \prod_{j=1}^m q_j(z_j)$ 中，固定其余因子 $q_{-j} \coloneqq \prod_{\ell\neq j} q_\ell$，关于 $q_j$ 唯一最大化 $\mathrm{ELBO}(q)$ 的闭式更新为
>
> $$
> q_j^*(z_j) \propto \exp\!\Bigl(\mathbb{E}_{q_{-j}}\bigl[\ln p(z_j, z_{-j}, x)\bigr]\Bigr). \tag{15.13}
> $$
>
>   逐坐标交替执行 (15.13) 构成的**坐标上升变分推断（CAVI）**保证 $\mathrm{ELBO}(q^{(t)})$ 每步单调不降。
> 3. **EM 算法作为交替 ELBO 极大化**：对含参数模型 $p_\theta(x,z)$，记 $\mathcal{F}(q,\theta)\coloneqq\mathbb{E}_q[\ln p_\theta(x,z)-\ln q(z)]$。E 步令 $q^{(t)} = \operatorname*{arg\,max}_q \mathcal{F}(q,\theta^{(t)}) = p_{\theta^{(t)}}(z\mid x)$ 使下界贴紧 $\ln p_{\theta^{(t)}}(x)$；M 步令 $\theta^{(t+1)} = \operatorname*{arg\,max}_\theta \mathbb{E}_{q^{(t)}}[\ln p_\theta(x,z)]$，从而必满足对数似然单调不降 $\ln p_{\theta^{(t+1)}}(x) \ge \ln p_{\theta^{(t)}}(x)$。

**证明.** (1) 将联合密度写为 $p(x,z) = p(x)p(z\mid x)$ 代入 $\mathrm{ELBO}(q)$ 定义：

$$
\begin{aligned}
\mathrm{ELBO}(q)
  &= \int q(z)\ln\frac{p(x)p(z\mid x)}{q(z)}\,\mathrm{d} z \\
  &= \ln p(x)\int q(z)\,\mathrm{d} z - \int q(z)\ln\frac{q(z)}{p(z\mid x)}\,\mathrm{d} z \\
  &= \ln p(x) - \mathrm{KL}\bigl(q(z)\Vert p(z\mid x)\bigr),
\end{aligned}
$$

移项即证 (15.12)。

(2) 将 $q(z)=q_j(z_j)q_{-j}(z_{-j})$ 代入 $\mathrm{ELBO}(q)$，分离含 $q_j$ 的项（其余项记作与 $q_j$ 无关的常数 $C_{-j}$）：

$$
\mathrm{ELBO}(q)
  = \int q_j(z_j)\left(\mathbb{E}_{q_{-j}}[\ln p(z_j,z_{-j},x)] - \ln q_j(z_j)\right)\mathrm{d} z_j + C_{-j}.
$$

定义归一化概率密度 $\widetilde{q}_j(z_j) \coloneqq Z_j^{-1}\exp\bigl(\mathbb{E}_{q_{-j}}[\ln p(z_j,z_{-j},x)]\bigr)$，则上式精确化简为

$$
\mathrm{ELBO}(q)
  = -\mathrm{KL}\bigl(q_j \Vert \widetilde{q}_j\bigr) + \ln Z_j + C_{-j}.
$$

由 KL 散度非负且仅在 $q_j = \widetilde{q}_j$ 处取零，(15.13) 为唯一全局极大值点，故每次坐标更新使 $\mathrm{ELBO}$ 严格单调不降（增量为 $\mathrm{KL}(q_j^{\mathrm{old}}\Vert q_j^*)\ge 0$）。

(3) 由 (15.12) 立得链式不等式 $\ln p_{\theta^{(t+1)}}(x) \ge \mathcal{F}(q^{(t)},\theta^{(t+1)}) \ge \mathcal{F}(q^{(t)},\theta^{(t)}) = \ln p_{\theta^{(t)}}(x)$。 $\blacksquare$

变分推断将采样化为快速优化，但平均场分解与反向 KL 散度天然带有两类结构性系统偏差。

#### 例 15.15（反例：平均场 VI 低估相关方差与遗漏多峰模式）

1. **强相关高斯的方差严重低估**：设二维零均值目标 $p = \mathcal{N}(0,\Sigma)$，边际方差皆为 $1$、相关系数为 $\rho\in(-1,1)$，精度矩阵 $\Lambda = \Sigma^{-1} = \frac{1}{1-\rho^2}\bigl(\begin{smallmatrix} 1 & -\rho \\ -\rho & 1 \end{smallmatrix}\bigr)$。应用 CAVI 公式 (15.13) 对 $q(z_1,z_2)=q_1(z_1)q_2(z_2)$ 求不动点：

$$
\ln q_1^*(z_1)
    = -\frac{1}{2(1-\rho^2)}\bigl(z_1^2 - 2\rho z_1 \mathbb{E}_{q_2}[z_2]\bigr) + \mathrm{const},
$$

  故 $q_1^*$ 为高斯分布，精确方差为 $\sigma_1^2 = \Lambda_{11}^{-1} = 1 - \rho^2$（对称地 $\sigma_2^2 = 1-\rho^2$，均值不动点 $\mu_1=\mu_2=0$）。当 $\rho=0.9$ 时，真实边际方差为 $1$，而平均场最优解的方差仅为 $1-0.81 = \mathbf{0.19}$，低估不确定性达 $81\%$。
2. **双峰目标的寻峰退化**（mode-seeking）：设 $p = \frac{1}{2}\mathcal{N}(-\mu, \sigma^2 I) + \frac{1}{2}\mathcal{N}(+\mu, \sigma^2 I)$（$\|\mu\|_2\gg\sigma$）。在反向 KL $\int q\ln(q/p)$ 中，若单峰高斯 $q$ 横跨两峰，则在中央谷地 $p\approx 0$ 处 $q/p$ 极大导致惩罚急剧增大；故优化迫使 $q$ 集中于单个峰内，忽略了另一半后验质量。

如果取消平均场限制，直接在全体有限二阶矩概率测度空间 $\mathcal{P}_2({\mathbb{R}}^d)$ 上以 2-Wasserstein 距离 $W_2$（第 16 章）为度量极小化 $\mathrm{KL}(\cdot\Vert\pi)$，变分优化与 Langevin 采样在几何上实现了统一。

> [!IMPORTANT] 定理 15.16（采样即优化：JKO 格式与 Wasserstein 空间 KL 梯度流）
> 设目标密度 $\pi(x) = Z^{-1}e^{-U(x)}$ 满足光滑与增长条件。对初始分布 $\rho_0\in\mathcal{P}_2({\mathbb{R}}^d)$ 与时间步长 $h>0$，定义 **Jordan–Kinderlehrer–Otto（JKO）近端格式**：
>
> $$
> \rho_{k+1}^{(h)}
>   \coloneqq \operatorname*{arg\,min}_{\rho\in\mathcal{P}_2({\mathbb{R}}^d)}
>      \left\{\mathrm{KL}(\rho\Vert\pi) + \frac{1}{2h}\,W_2^2\bigl(\rho,\, \rho_k^{(h)}\bigr)\right\}. \tag{15.14}
> $$
>
> 记分段常数插值 $\rho^{(h)}(t) \coloneqq \rho_{\lfloor t/h\rfloor}^{(h)}$。当 $h\to 0^+$ 时，$\rho^{(h)}(t)$ 弱收敛至 Fokker–Planck 方程 (15.7) $\partial_t\rho = \operatorname{div}(\rho\nabla U) + \Delta\rho$ 的唯一弱解。换言之，过阻尼 Langevin 扩散的分布演化正是相对熵泛函 $\rho\mapsto\mathrm{KL}(\rho\Vert\pi)$ 在 $(\mathcal{P}_2({\mathbb{R}}^d),W_2)$ 几何下的最速下降梯度流。

#### 例 15.17（高斯族中的精确 JKO 近端步与隐式 Euler 等价性）

取一维标准高斯目标 $\pi=\mathcal{N}(0,1)$ 与中心高斯初态 $\rho_0 = \mathcal{N}(0, s_0^2)$（$s_0>0$），将 (15.14) 限制在中心高斯族 $\rho = \mathcal{N}(0, s^2)$ 上求解。由单调耦合（第 16 章），$W_2^2(\mathcal{N}(0,s^2), \mathcal{N}(0,s_0^2)) = (s - s_0)^2$，且 $\mathrm{KL}(\rho\Vert\pi) = \frac{1}{2}(s^2 - 1 - 2\ln s)$。令目标函数 $J(s) = \frac{1}{2}(s^2 - 1 - 2\ln s) + \frac{1}{2h}(s - s_0)^2$ 对 $s$ 求导为零：

$$
s - \frac{1}{s} + \frac{s - s_0}{h} = 0
  \iff \frac{s - s_0}{h} = \frac{1}{s} - s.
$$

注意连续 Fokker–Planck 方程的方差满足 $\dot{v} = 2 - 2v$，换作标准差 $s=\sqrt{v}$ 恰为 $\dot{s} = \frac{1}{s} - s$。故高斯 JKO 近端步精确等价于该常微分方程的隐式 Euler 步，正根为 $s = \frac{s_0 + \sqrt{s_0^2 + 4h(1+h)}}{2(1+h)}$（如 $s_0=2, h=1$ 时得 $s = \frac{1+\sqrt{3}}{2}\approx 1.366$，对比连续解 $\sqrt{1+3e^{-2}}\approx 1.186$）。

### 15.3.2 概率图模型、置信传播与统计物理推断

在大量实际高维推断问题（如纠错码译码、图像分割、基因调控与统计力学自旋系统）中，随机变量之间的直接相互作用具有稀疏图结构。利用图上的条件独立性将联合分布分解为局部因子，不仅极大降低表示复杂度，更催生了超越平均场近似的置信传播与消息传递算法。

> [!NOTE] 定义 15.18（贝叶斯网络与 Markov 随机场）
> 设随机向量 $X = (X_v)_{v\in V}$ 索引于有限图 $G=(V,E)$。
>
> 1. **贝叶斯网络**（Bayesian network）：当 $G$ 为有向无环图（DAG），记节点 $v$ 的父节点集为 $\mathrm{pa}(v)$。若联合分布按拓扑序分解为条件分布之积
>
> $$
> p(x) = \prod_{v\in V} p\bigl(x_v \mid x_{\mathrm{pa}(v)}\bigr),
> $$
>
>   称 $(G,p)$ 为贝叶斯网络（该有向分解也是卷七第 5 章结构因果模型与 $d$-分离的图论基础）。
> 2. **Markov 随机场**（Markov random field, MRF）：当 $G$ 为无向图，记 $v$ 的邻域为 $N(v)$。若对任意不相邻顶点对 $(u,v)\notin E$ 满足**成对 Markov 性** $X_u \perp X_v \mid X_{V\setminus\{u,v\}}$，对任意节点满足**局部 Markov 性** $X_v \perp X_{V\setminus(\{v\}\cup N(v))} \mid X_{N(v)}$，以及对任意被集合 $S$ 图分离的两子集 $A,B$ 满足**全局 Markov 性** $X_A \perp X_B \mid X_S$，称 $p$ 为无向图 $G$ 上的 Markov 随机场。

对于严格正的概率分布，无向图上的条件独立性（Markov 性）与统计物理中的 Gibbs 团势能分解完全等价。

> [!IMPORTANT] 定理 15.19（Hammersley–Clifford 定理）
> 设有限状态空间上的联合分布 $p(x)$ 处处严格为正（$p(x)>0$）。则 $p$ 关于无向图 $G=(V,E)$ 满足成对（进而局部与全局）Markov 性，当且仅当 $p$ 可表示为 $G$ 上全部极大团（maximal cliques）集合 $\mathcal{C}(G)$ 的正势函数乘积（**Gibbs 分布**）：
>
> $$
> p(x)
>   = \frac{1}{Z}\prod_{C\in\mathcal{C}(G)} \psi_C(x_C)
>   = \frac{1}{Z}\exp\!\left(-\sum_{C\in\mathcal{C}(G)} E_C(x_C)\right), \tag{15.15}
> $$
>
> 其中 $\psi_C(x_C) > 0$ 仅依赖团 $C$ 内的变量，$Z = \sum_x \prod_C \psi_C(x_C)$ 为配分函数。

**证明.** （充分性）若 $p$ 满足 (15.15) 且 $S$ 分离 $A,B$，将删去 $S$ 后与 $A$ 相交的连通分量合并为 $A'$，其余分量合并为 $B'$，则 $B\subseteq B'$。每个团均包含于 $A'\cup S$ 或 $B'\cup S$，故给定 $X_S$ 后乘积分解给出 $X_{A'}\perp X_{B'}\mid X_S$。边缘化即得 $X_A\perp X_B\mid X_S$。

（必要性，Möbius 反演证明）任取固定参考配置 $x^*$。对任意子集 $A\subseteq V$，记 $x_A$ 为在 $A$ 上取 $x$、在 $V\setminus A$ 上取 $x^*$ 的配置，令 $g(x_A) \coloneqq \ln\frac{p(x_A)}{p(x^*)}$。利用子集布尔格上的 Möbius 反演（卷九第 1 章），定义典范势函数

$$
\Phi_C(x_C) \coloneqq \sum_{B\subseteq C} (-1)^{|C\setminus B|} g(x_B),
$$

则反演恒等式精确还原 $g(x) = \sum_{C\subseteq V} \Phi_C(x_C)$，从而 $p(x) = p(x^*)\exp\bigl(\sum_{C\subseteq V}\Phi_C(x_C)\bigr)$。关键在于证明：若子集 $C$ 不是 $G$ 的团，则 $\Phi_C(x_C)\equiv 0$。事实上，若 $C$ 非团，必存在不相邻两点 $u,v\in C$（$(u,v)\notin E$）。将 $B\subseteq C$ 按与 $\{u,v\}$ 的交集配成四元组，合并各项得

$$
\Phi_C(x_C)
  = \sum_{D\subseteq C\setminus\{u,v\}} (-1)^{|C|-|D|}
    \ln\frac{p(x_{D\cup\{u,v\}})\, p(x_D)}{p(x_{D\cup\{u\}})\, p(x_{D\cup\{v\}})}.
$$

由成对 Markov 性 $X_u \perp X_v \mid X_{V\setminus\{u,v\}}$，固定 $V\setminus\{u,v\}$ 为 $x_D$ 的其余坐标后，$X_u$ 的条件分布与 $X_v$ 的取值无关，故 $\frac{p(x_{D\cup\{u,v\}})}{p(x_{D\cup\{v\}})} = \frac{p(x_{D\cup\{u\}})}{p(x_D)}$，对数内比值恒为 $1$，从而 $\Phi_C(x_C)\equiv 0$。仅余团上的势函数非零，将每个团并入包含它的极大团即证 (15.15)。 $\blacksquare$

平均场变分推断以完全独立乘积 $q(x)=\prod_i q_i(x_i)$ 逼近 Gibbs 分布，丢失了全部相邻耦合；在成对 MRF 上保留边联合边缘并采用树型熵近似，便引出**置信传播**（belief propagation, BP）与 **Bethe 自由能**。

> [!IMPORTANT] 命题 15.20（置信传播（BP）与 Bethe 自由能驻点等价性）
> 考察有限状态、各势函数严格为正的成对 MRF $p(x) = \frac{1}{Z}\prod_{i\in V}\phi_i(x_i)\prod_{(i,j)\in E}\psi_{ij}(x_i,x_j)$。
>
> 1. **和–积置信传播**（sum-product BP）：沿每条有向边 $(i\to j)$ 迭代传递局部消息
>
> $$
> m_{i\to j}(x_j)
>     \propto \sum_{x_i} \phi_i(x_i)\,\psi_{ij}(x_i, x_j)\prod_{k\in N(i)\setminus\{j\}} m_{k\to i}(x_i), \tag{15.16}
> $$
>
>   并由收敛消息合成节点置信度与边置信度：
>
> $$
> \begin{aligned}
> b_i(x_i) &\propto \phi_i(x_i)\prod_{k\in N(i)} m_{k\to i}(x_i), \\
>     b_{ij}(x_i,x_j) &\propto \phi_i(x_i)\phi_j(x_j)\psi_{ij}(x_i,x_j)
>       \prod_{k\in N(i)\setminus\{j\}} m_{k\to i}(x_i)
>       \prod_{\ell\in N(j)\setminus\{i\}} m_{\ell\to j}(x_j).
> \end{aligned}
> $$
>
>   当图 $G$ 为**树**时，BP 在等于树直径的步数内收敛，且 $(b_i, b_{ij})$ 精确等于真实单点与边边缘分布。
> 2. **Bethe 自由能变分刻画**：记节点 $i$ 的度为 $d_i$。在满足局部边缘一致性（$\sum_{x_j}b_{ij}(x_i,x_j)=b_i(x_i)$，$\sum_{x_i}b_i(x_i)=1$）的伪边缘多面体上，定义 **Bethe 自由能**（Bethe free energy）为
>
> $$
> \begin{aligned}
>     F_{\mathrm{Bethe}}(\{b_i\},\{b_{ij}\})
>     &\coloneqq \sum_{(i,j)\in E}\sum_{x_i,x_j} b_{ij}(x_i,x_j)\ln\frac{b_{ij}(x_i,x_j)}{\psi_{ij}(x_i,x_j)} \\
>     &\quad - \sum_{i\in V}\sum_{x_i} b_i(x_i)\bigl[\ln\phi_i(x_i) + (d_i - 1)\ln b_i(x_i)\bigr].
>   \end{aligned} \tag{15.17}
> $$
>
>   在一般含环图上，**有环置信传播**（loopy BP）的严格正不动点（各条消息归一化后）与 Bethe 自由能 (15.17) 在局部一致性约束下的内点驻点一一对应（Yedidia–Freeman–Weiss 定理）；且当 $G$ 为树时，$F_{\mathrm{Bethe}}$ 对树分布 $q(x)=\prod_{(i,j)\in E}b_{ij}(x_i,x_j)\prod_i b_i(x_i)^{1-d_i}$ 精确等于真实变分自由能 $\mathrm{KL}(q\Vert p)-\ln Z$。

**驻点对应验证.** 引入 Lagrange 乘子 $\lambda_{j\to i}(x_i)$ 对应边一致性约束 $\sum_{x_j}b_{ij}(x_i,x_j)=b_i(x_i)$，构造 Lagrangian 对 $b_{ij}$ 与 $b_i$ 分别求偏导为零，得 $\ln\frac{b_{ij}(x_i,x_j)}{\psi_{ij}(x_i,x_j)} = \lambda_{j\to i}(x_i)+\lambda_{i\to j}(x_j)+\mathrm{const}$ 以及 $\ln\phi_i(x_i) + (d_i-1)\ln b_i(x_i) = \sum_{j\in N(i)}\lambda_{j\to i}(x_i)+\mathrm{const}$。令 $m_{j\to i}(x_i)\propto b_i(x_i)\exp(-\lambda_{j\to i}(x_i))$。由第二式，$\prod_{j\in N(i)}m_{j\to i}(x_i)\propto b_i(x_i)/\phi_i(x_i)$，此式对叶节点也成立。故 $\exp(\lambda_{j\to i})\propto\phi_i\prod_{k\in N(i)\setminus\{j\}}m_{k\to i}$，代回第一式即得边置信度的乘积形式。再代入边缘一致性条件并消去公共因子，恰得 BP 消息不动点方程 (15.16)。反向取 $\lambda_{j\to i}=\ln(b_i/m_{j\to i})$ 即可验证驻点条件。归一化消息由置信度唯一确定，因为 $b_{ij}/\psi_{ij}$ 的两个正乘积因子各自只差常数倍。 $\blacksquare$

#### 例 15.21（Ising 模型、相变与采样/推断的临界慢化）

设无向图 $G=(V,E)$ 上每个顶点取自旋 $x_i\in\{-1,+1\}$，铁磁 **Ising 模型**定义为成对 Gibbs 分布

$$
p_\beta(x) = \frac{1}{Z(\beta)}\exp\!\left(\beta\sum_{(i,j)\in E} x_i x_j + h\sum_{i\in V} x_i\right)
$$

（$\beta>0$ 为逆温度，$h\in{\mathbb{R}}$ 为外磁场）。

1. **Curie–Weiss 平均场模型**：在完全图 $K_n$ 上取缩放耦合 $\beta/n$ 与外场 $h$。当零外场 $h=0$ 且顶点数 $n$ 有限时，由自旋反转对称性 $p_\beta(-x)=p_\beta(x)$，精确期望磁化强度 $\mathbb{E}[\bar{X}_n] = \frac{1}{n}\sum_{i=1}^n \mathbb{E}[X_i]$ 对任意 $\beta>0$ 恒严格为零。然而在大规模极限下，以独立乘积族近似所得的平均场变分不动点，以及在热力学极限中先令 $n\to\infty$ 再令外场 $h\to 0^\pm$ 所得的纯相自发磁化强度 $m = \lim_{h\to 0^\pm}\lim_{n\to\infty}\mathbb{E}_{\beta,h}[\bar{X}_n]$，均满足自洽方程 $m = \tanh(\beta m)$。当 $\beta \le \beta_c = 1$ 处于高温无序相时，方程仅有唯一解 $m=0$；一旦 $\beta > 1$ 进入低温铁磁相，除不稳定解 $m=0$ 外还出现一对对称非零稳态 $\pm m^*(\beta)$，零外场经验磁化强度 $\bar{X}_n$ 的分布渐近集中于两纯相的等权混合 $\frac{1}{2}\delta_{-m^*(\beta)} + \frac{1}{2}\delta_{+m^*(\beta)}$，出现自发对称破缺。
2. **二维方格点阵与 MCMC 电导瓶颈**：在二维格点 ${\mathbb{Z}}^2$ 的零外场情形 $h=0$ 下，Onsager 精确临界逆温度为 $\beta_c = \frac{1}{2}\ln(1+\sqrt{2}) \approx 0.4407$。将模型限制在含 $n=L^2$ 个顶点的有限方块 $\Lambda_L\subset{\mathbb{Z}}^2$ 上并配自由或周期边界条件：当 $\beta < \beta_c$ 时，系统满足强空间混合性，有限状态链上的单点 Gibbs（Glauber）动力学实现 $O(n\log n)$ 快速混合；相比之下，Dobrushin 唯一性判据仅覆盖 $\beta < \frac{1}{4}\ln 3 \approx 0.2747$，而在四正则的周期方格上，有环 BP 在 Bethe 阈值 $\beta < \frac{1}{2}\ln 2 \approx 0.3466$ 内收敛至唯一顺磁解，越过该阈值即提前分岔出伪铁磁不动点。一旦 $\beta > \beta_c$，在自由或周期边界条件下，正负两宏观相之间隔着能量代价正比于界面周长 $\Theta(L)=\Theta(\sqrt{n})$ 的自由能势垒，导致有限链在定理 15.4 中的电导满足 $\Phi_\star \le e^{-\Omega(\sqrt{n})}$，Glauber 采样器的混合时间随之呈 $e^{\Omega(\sqrt{n})}$ 指数级发散。

当因子图不是稀疏树、而是高维稠密随机线性测量图（每个观测与全部 $d$ 个未知量弱耦合）时，直接运行 BP 需维护 $O(nd)$ 条连续密度消息。借助中心极限定理将消息高斯化并精确保留二阶记忆修正，便得到高维统计物理推断的核心算法——**近似消息传递**（AMP）。

> [!IMPORTANT] 命题 15.22（近似消息传递（AMP）与状态演化）
> 考虑高维线性观测模型 $y = A x^* + w$，其中设计矩阵 $A\in{\mathbb{R}}^{n\times d}$ 的元素独立同分布于 $\mathcal{N}(0, 1/n)$，独立噪声 $w\sim\mathcal{N}(0,\sigma^2 I_n)$，采样比 $n/d \to \delta\in(0,\infty)$。设与设计矩阵及噪声独立的真信号 $x^*\in{\mathbb{R}}^d$ 的坐标经验分布 $\frac{1}{d}\sum_{j=1}^d \delta_{x_j^*}$ 在 $2$-Wasserstein 距离 $W_2$ 下收敛至具有有限二阶矩的先验分布 $X^*$，即同时满足弱收敛与二阶矩收敛 $\frac{1}{d}\|x^*\|_2^2 \to \mathbb{E}[(X^*)^2] < \infty$。给定一列逐坐标作用的 Lipschitz 连续去噪器 $\eta_t:{\mathbb{R}}\to{\mathbb{R}}$，例如对应 $\ell_1$ 稀疏回归的软阈值函数或满足该光滑性要求的贝叶斯最优后验均值 $\eta_t(r)=\mathbb{E}[X^*\mid X^*+\tau_t Z = r]$，其导数 $\eta'_t$ 几乎处处存在；**近似消息传递（AMP）算法**自 $x^0=0,\, z^0=y$ 起按如下递推更新：
>
> $$
> \begin{aligned}
>   x^{t+1} &= \eta_t\bigl(x^t + A^T z^t\bigr), \\
>   z^t &= y - A x^t + \frac{1}{\delta}\, z^{t-1}\bigl\langle \eta'_{t-1}\bigl(x^{t-1} + A^T z^{t-1}\bigr)\bigr\rangle,
> \end{aligned} \tag{15.18}
> $$
>
> 其中 $\langle u\rangle \coloneqq \frac{1}{d}\sum_{j=1}^d u_j$，附加项 $\frac{1}{\delta} z^{t-1}\langle\eta'_{t-1}\rangle$ 称为 **Onsager 反应项**（Onsager reaction term）。在 $n,d\to\infty$ 极限下，对任意固定迭代步 $t\ge 0$，Onsager 项校正重复使用 $A$ 引起的反馈，使真信号 $x^*$ 与有效观测向量 $r^t \coloneqq x^t + A^T z^t$ 的坐标经验联合分布按 $W_2$ 收敛至加性高斯噪声模型 $(X^*, X^* + \tau_t Z)$（$Z\sim\mathcal{N}(0,1)$ 独立于 $X^*$），其有效噪声方差严格遵循一维确定性**状态演化**（state evolution）方程：
>
> $$
> \tau_{t+1}^2 = \sigma^2 + \frac{1}{\delta}\,\mathbb{E}\!\left[\bigl(\eta_t(X^* + \tau_t Z) - X^*\bigr)^2\right],
>   \qquad
>   \tau_0^2 = \sigma^2 + \frac{1}{\delta}\,\mathbb{E}[(X^*)^2]. \tag{15.19}
> $$

状态演化 (15.19) 将 $d$ 维非线性迭代的精确均方误差动态压缩为标量不动点方程：若忽略 Onsager 反应项（对软阈值去噪器即单位步长的 ISTA 形式），$A$ 与残差间相关性的累积可能破坏高斯解耦甚至导致发散；相反，结合贝叶斯最优去噪器的 AMP 在许多无计算–统计间隙（卷七第 6 章）的高维问题中能够直接达到信息论最优均方误差。

## 15.4 数值实验：2D 相关/双峰分布上五类推断方法同台对比

本节以纯 Python（NumPy，固定随机种子）在两个经典二维基准分布上同台量化评测五类核心算法：

1. **二维强相关高斯（$\rho=0.9$，均值 $0$，边际方差 $1$）**：同台对比随机游走 MH、ULA（$h=0.12$）、MALA（$h=0.12$）、HMC（$\varepsilon=0.16, L=8$）与平均场 CAVI（精确迭代解），统计均值误差 $\|\widehat{\mu}\|_2$、协方差 Frobenius 误差 $\|\widehat{\Sigma}-\Sigma\|_F$、接受率与估计有效样本量（ESS）；
2. **二维坐标耦合双峰高斯混合（对角峰心 $(-1.6,-1.6)$ 与 $(+1.6,+1.6)$，$\sigma=0.75$，等权重 $0.5/0.5$）**：因为两坐标强耦合，对比窄步长 MH（困锁于单峰）、HMC（跨越能量谷地）与在网格上直接执行式 (15.13) 的平均场 CAVI（$q(x_1,x_2)=q_1(x_1)q_2(x_2)$ 塌缩至单一模态），数值计算各自左半平面概率 $p_{\mathrm{left}}=\mathbb{P}(X_1<0)$ 与均值误差。

### 2D 相关高斯与双峰混合分布上 MH、ULA、MALA、HMC 与 CAVI 对比

```python
import numpy as np

rng = np.random.default_rng(16)

def ess_1d(x, max_lag=120):
    xc = x - x.mean()
    v = np.dot(xc, xc)
    if v <= 1e-15:
        return 1.0
    n = len(x)
    s = 0.0
    for k in range(1, min(max_lag, n // 2)):
        rk = float(np.dot(xc[:-k], xc[k:]) / v)
        if rk <= 0.0:
            break
        s += rk
    return n / (1.0 + 2.0 * s)

# --- 基准 1: 2D 强相关高斯 (rho = 0.9) ---
rho = 0.9
Sig = np.array([[1.0, rho], [rho, 1.0]])
Prec = np.linalg.inv(Sig)
U_g = lambda x: 0.5 * float(x @ Prec @ x)
gU_g = lambda x: Prec @ x

def run_mh(U, x0, step, N):
    x = x0.copy()
    Ux = U(x)
    out = np.empty((N, 2))
    acc = 0
    for t in range(N):
        y = x + step * rng.normal(size=2)
        Uy = U(y)
        if np.log(rng.random()) < Ux - Uy:
            x, Ux, acc = y, Uy, acc + 1
        out[t] = x
    return out, acc / N

def run_ula(gU, x0, h, N):
    x = x0.copy()
    out = np.empty((N, 2))
    sd = np.sqrt(2.0 * h)
    for t in range(N):
        x = x - h * gU(x) + sd * rng.normal(size=2)
        out[t] = x
    return out

def run_mala(U, gU, x0, h, N):
    x = x0.copy()
    Ux, gx = U(x), gU(x)
    out = np.empty((N, 2))
    acc = 0
    sd = np.sqrt(2.0 * h)
    for t in range(N):
        mx = x - h * gx
        y = mx + sd * rng.normal(size=2)
        Uy, gy = U(y), gU(y)
        my = y - h * gy
        qxy = -np.sum((y - mx) ** 2) / (4.0 * h)
        qyx = -np.sum((x - my) ** 2) / (4.0 * h)
        if np.log(rng.random()) < (Ux - Uy) + (qyx - qxy):
            x, Ux, gx, acc = y, Uy, gy, acc + 1
        out[t] = x
    return out, acc / N

def run_hmc(U, gU, x0, eps, L, N):
    x = x0.copy()
    Ux = U(x)
    out = np.empty((N, 2))
    acc = 0
    for t in range(N):
        p0 = rng.normal(size=2)
        q, p = x.copy(), p0.copy()
        p -= 0.5 * eps * gU(q)
        for j in range(L):
            q += eps * p
            if j < L - 1:
                p -= eps * gU(q)
        p -= 0.5 * eps * gU(q)
        Uq = U(q)
        H_new = Uq + 0.5 * np.dot(p, p)
        H_old = Ux + 0.5 * np.dot(p0, p0)
        if np.log(rng.random()) < H_old - H_new:
            x, Ux, acc = q, Uq, acc + 1
        out[t] = x
    return out, acc / N

N, burn = 6000, 1000
x0 = np.array([1.0, -1.0])
s_mh, a_mh = run_mh(U_g, x0, 0.7, N)
s_ula = run_ula(gU_g, x0, 0.12, N)
s_ma, a_ma = run_mala(U_g, gU_g, x0, 0.12, N)
s_hm, a_hm = run_hmc(U_g, gU_g, x0, 0.16, 8, N)

# 平均场 CAVI 坐标上升 (2D 高斯精确更新)
m_vi = np.array([1.0, -1.0])
v_vi = np.array([1.0, 1.0])
for _ in range(40):
    for j in (0, 1):
        k = 1 - j
        m_vi[j] = -Prec[j, k] / Prec[j, j] * m_vi[k]
        v_vi[j] = 1.0 / Prec[j, j]
Sig_vi = np.diag(v_vi)

print("--- 2D Correlated Gaussian (rho=0.9) ---")
for name, arr, ac in (
    ("MH  ", s_mh[burn:], a_mh),
    ("ULA ", s_ula[burn:], 1.0),
    ("MALA", s_ma[burn:], a_ma),
    ("HMC ", s_hm[burn:], a_hm),
):
    mu_e = np.linalg.norm(arr.mean(axis=0))
    cov_e = np.linalg.norm(np.cov(arr.T) - Sig)
    es = ess_1d(arr[:, 0])
    print(f"{name}: muE={mu_e:.3f} covE={cov_e:.3f} "
          f"acc={ac:.2f} ESS={es:5.0f}")
vi_ce = np.linalg.norm(Sig_vi - Sig)
hm_ce = np.linalg.norm(np.cov(s_hm[burn:].T) - Sig)
print(f"CAVI: var={v_vi[0]:.2f} covE={vi_ce:.3f} (no corr)")
assert v_vi[0] < 0.20 and hm_ce < 0.15

# --- 基准 2: 2D 耦合双峰 (+-1.6, +-1.6), sd=0.75 ---
sd_m = 0.75
iv = 1.0 / (sd_m ** 2)
mL, mR = np.array([-1.6, -1.6]), np.array([1.6, 1.6])

def U_bi(x):
    a = -0.5 * iv * np.sum((x - mL) ** 2)
    b = -0.5 * iv * np.sum((x - mR) ** 2)
    m = max(a, b)
    s = 0.5 * (np.exp(a - m) + np.exp(b - m))
    return -(m + np.log(s))

def gU_bi(x):
    a = -0.5 * iv * np.sum((x - mL) ** 2)
    b = -0.5 * iv * np.sum((x - mR) ** 2)
    wL = 1.0 / (1.0 + np.exp(np.clip(b - a, -50.0, 50.0)))
    return iv * (wL * (x - mL) + (1.0 - wL) * (x - mR))

xb0 = mR.copy()
b_mh, _ = run_mh(U_bi, xb0, 0.25, 5000)
b_hm, _ = run_hmc(U_bi, gU_bi, xb0, 0.35, 10, 5000)

# 真实平均场 CAVI (16.13): 网格迭代 q1(x1)q2(x2)
grid = np.linspace(-6.0, 6.0, 240)
X1, X2 = np.meshgrid(grid, grid, indexing="ij")
a2 = -0.5 * iv * ((X1 - mL[0]) ** 2 + (X2 - mL[1]) ** 2)
b2 = -0.5 * iv * ((X1 - mR[0]) ** 2 + (X2 - mR[1]) ** 2)
m2 = np.maximum(a2, b2)
logP = m2 + np.log(
    0.5 * (np.exp(a2 - m2) + np.exp(b2 - m2))
)
q2 = np.exp(-0.5 * (grid - 0.5) ** 2)
q2 /= q2.sum()
for _ in range(30):
    lq1 = logP @ q2
    lq1 -= lq1.max()
    q1 = np.exp(lq1); q1 /= q1.sum()
    lq2 = logP.T @ q1
    lq2 -= lq2.max()
    q2 = np.exp(lq2); q2 /= q2.sum()
cavi_mx = float(grid @ q1)
cavi_pL = float(q1[grid < 0.0].sum())

print("--- 2D Coupled Bimodal (modes +-1.6) ---")
pairs = (
    ("MH-narrow", b_mh[1000:]),
    ("HMC      ", b_hm[1000:]),
)
for name, arr in pairs:
    pL = float(np.mean(arr[:, 0] < 0.0))
    mx = float(arr[:, 0].mean())
    print(f"{name}: mean_x={mx:+.3f} p_left={pL:.3f}")
print(f"CAVI-MF  : mean_x={cavi_mx:+.3f} p_left={cavi_pL:.3f}")
assert abs(b_hm[1000:, 0].mean()) < 0.45
assert cavi_mx > 1.5 and 0.01 < cavi_pL < 0.03
```

**实际运行输出与解读**：

```text
--- 2D Correlated Gaussian (rho=0.9) ---
MH  : muE=0.068 covE=0.017 acc=0.41 ESS=  106
ULA : muE=0.049 covE=0.159 acc=1.00 ESS=  171
MALA: muE=0.084 covE=0.110 acc=0.73 ESS=  143
HMC : muE=0.017 covE=0.060 acc=0.98 ESS= 1365
CAVI: var=0.19 covE=1.712 (no corr)
--- 2D Coupled Bimodal (modes +-1.6) ---
MH-narrow: mean_x=+1.707 p_left=0.024
HMC      : mean_x=+0.079 p_left=0.471
CAVI-MF  : mean_x=+1.591 p_left=0.019
```

实验结果量化展示了五类方法在强相关性与多峰性下的差异：(1) 在 $\rho=0.9$ 的强相关高斯上，HMC 借助辛动量沿狭长等高线长步滑行，以 $0.98$ 接受率取得 $1365$ 的最高有效样本量（超过 MH 的 $12$ 倍），均值误差低至 $0.017$、协方差误差仅 $0.060$；MALA（接受率 $0.73$，协方差误差 $0.110$）经 MH 校正消除了同步长 ULA（协方差误差 $0.159$）的渐近偏差；而平均场 CAVI 边际方差低估至 $0.19$ 且丢失全部非对角相关性，协方差误差达 $1.712$；(2) 在对角耦合双峰混合分布上，坐标 $x_1$ 与 $x_2$ 强烈关联，在网格上直接按式 (15.13) 迭代平均场因子 $q_1(x_1)q_2(x_2)$ 时，即便从温和偏右初态启动仍塌缩至右峰，数值积分给出均值 $+1.591$、左半平面尾概率 $0.019$（与单峰右支高斯左尾 $\Phi(-1.6/0.75)\approx 0.016$ 同量级，远偏离真实值 $0.500$）；窄步长 MH 同样困锁在右峰附近（均值 $+1.707$，左半平面占比仅 $0.024$），而 HMC 频繁越过势垒将左半平面占比恢复至 $0.471$、均值拉回 $+0.079$。

> [!NOTE] 多维视角与跨卷贯通：随机动力学、辛几何与最优传输的汇流
> 本章综合运用了概率论、微分方程与最优化方法，与全书前后章节紧密衔接：
>
> 1. **图谱与算法接口**：定理 15.4 的可逆链谱隙与 Cheeger 电导界，正是卷九第 6 章扩展图谱论在一般加权平稳测度上的推广，也是卷九第 13 章随机近似计数（MCMC 体积与积和式估计）的核心复杂度引擎。
> 2. **数值微分方程与随机分析接口**：HMC 依赖第 7 章辛蛙跳积分器的保体积性与近能量守恒；过阻尼/欠阻尼 Langevin 方程源自卷七第 3 章 Itô SDE 与 Fokker–Planck 偏微分方程，并直接支撑第 16 章得分匹配与扩散生成模型（score-based diffusion）的反向采样动力学。
> 3. **最优传输与统计推断接口**：定理 15.16 的 JKO 近端格式把过阻尼 Langevin 扩散刻画为第 16 章 2-Wasserstein 空间上的 KL 梯度流；贝叶斯网络、置信传播、ELBO 与平均场 CAVI 则直接对接卷七第 5 章结构因果模型与指数族推断，而 AMP 的状态演化与卷七第 6 章高维信息极限相呼应。

## 本章习题

1. **15.1** **[基础]**  （a）说明为何恒等转移矩阵 $P=I$ 对任意严格正分布 $\pi$ 都满足细致平衡，却无法保证分布收敛至 $\pi$，并指出定理 15.4 中哪项前提失效；（b）对二态空间目标分布 $\pi=(\frac{1}{4},\frac{3}{4})$ 与确定性切换提议 $Q = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)$，计算 MH 接受概率、完整转移矩阵 $P$、第二特征值 $\lambda_2$ 与双向平稳流。
2. **15.2** **[基础]**  考虑例 15.6 的二态亚稳链 $P = \bigl(\begin{smallmatrix} 0.99 & 0.01 \\ 0.03 & 0.97 \end{smallmatrix}\bigr)$。（a）由细致平衡求出平稳分布 $\pi$ 与精确的 $t$ 步分布递推式；（b）若从右态（状态 $2$）出发，求出使总变差距离 $\|P^t(2,\cdot)-\pi\|_{\mathrm{TV}}\le 0.05$ 所需的精确最小步数 $t$；（c）计算平稳态下左态指示函数的积分自相关时间 $\tau_{\mathrm{int}}$，并说明为何烧入期 $t_{\mathrm{mix}}$ 与方差放大因子 $\tau_{\mathrm{int}}$ 虽均由 $1/(1-\lambda_2)$ 主导但含义不可互换。
3. **15.3** **[进阶]**  考察一维标准高斯目标 $\pi=\mathcal{N}(0,1)$ 上步长 $h\in(0,2)$ 的 ULA 链 $X_{k+1}=(1-h)X_k+\sqrt{2h}\,\xi_k$。（a）推导其平稳滞后 $k$ 自相关函数 $\rho_k = (1-h)^k$ 与积分自相关时间 $\tau_{\mathrm{int}} = \frac{2-h}{h}$；（b）当取大步长 $h=1.5$ 时，求平稳方差 $v_h$ 与 $\tau_{\mathrm{int}}$，解释为何有效样本量 $\mathrm{ESS} = 3N$ 大于实际步数 $N$（反相关超效率），但其平稳分布仍严重偏离目标分布。
4. **15.4** **[进阶]**  设二维零均值目标分布 $p=\mathcal{N}(0,\Sigma)$ 的边际方差均为 $1$、相关系数为 $\rho = 0.8$，考虑独立高斯平均场族 $q(z_1,z_2) = \mathcal{N}(0,v_1)\otimes\mathcal{N}(0,v_2)$。（a）显式写出反向 KL 散度 $\mathrm{KL}(q\Vert p)$ 关于 $(v_1,v_2)$ 的表达式，求唯一极小点 $v_1^*=v_2^*=1-\rho^2=0.36$；（b）将方向对调，证明前向 KL 满足分解 $\mathrm{KL}(p\Vert q_1 q_2) = \mathrm{KL}(p\Vert p_1 p_2) + \sum_{i=1}^2 \mathrm{KL}(p_i\Vert q_i)$，从而极小化 $\mathrm{KL}(p\Vert q)$ 给出真实边际方差 $v_1^*=v_2^*=1$。
5. **15.5** **[挑战]**  设势能 $U\in C^2({\mathbb{R}}^d)$ 为 $m$-强凸函数（$\nabla^2 U(x)\succeq m I_d$，$m>0$）。令两条过阻尼 Langevin 扩散轨线 $(X_t, Y_t)$ 分别从任意初分布 $(\rho_0, \nu_0)$ 的最优 $W_2$-耦合出发，并*共享同一布朗运动* $W_t$（同步耦合）：$\mathrm{d} X_t = -\nabla U(X_t)\,\mathrm{d} t + \sqrt{2}\,\mathrm{d} W_t$，$\mathrm{d} Y_t = -\nabla U(Y_t)\,\mathrm{d} t + \sqrt{2}\,\mathrm{d} W_t$。证明几乎必然成立 $\frac{\mathrm{d}}{\mathrm{d} t}\|X_t - Y_t\|_2^2 \le -2m\|X_t - Y_t\|_2^2$，进而导出 2-Wasserstein 距离的指数收缩界

$$
W_2(\rho_t, \nu_t) \le e^{-m t}\,W_2(\rho_0, \nu_0).
$$
6. **15.6** **[编程]**  编写自包含 Python 程序定量验证两个关键现象：（a）在例 15.6 的三态直线图上，分别装配未加与加入 Hastings 比率的转移矩阵 $P_{\mathrm{bad}}, P_{\mathrm{ok}}$，经矩阵 $200$ 次幂 $P^{200}$ 精确核对稳态分布 $(2,6,5)/13$ 与 $(2,3,5)/10$，并检验细致平衡流对称性；（b）对一维标准高斯 ULA 在 $h\in\{0.1, 1.0, 1.5\}$ 下各运行 $4000$ 条并行链（每链 $500$ 步），实测平稳方差与积分自相关时间 $\tau_{\mathrm{int}}$，验证与理论公式 $v_h=(1-h/2)^{-1}$ 及 $\tau_{\mathrm{int}}=(2-h)/h$（尤其 $h=1.5$ 时 $v_h=4,\ \tau_{\mathrm{int}}=1/3$）在统计误差范围内相符。
