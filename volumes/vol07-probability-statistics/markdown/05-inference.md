# 第 5 章 现代数理统计推断、高维估计与信息几何

> [!TIP] 从参数坐标依赖性到高维几何与收缩估计
> 估计一枚硬币的正面概率时，既可用概率 $p\in(0,1)$ 参数化，也可用对数胜算 $\theta=\log\frac{p}{1-p}\in{\mathbb{R}}$ 参数化。当 $p$ 靠近 $0$ 时，$p$ 的微小变动对应 $\theta$ 的剧烈跃迁；若直接按欧氏步长作梯度下降，优化轨迹会随参数写法剧烈变形。与此同时，现代统计学在维度 $d$ 远超样本量 $n$ 时，以及在经典欧氏多维均值估计（$d\ge 3$）中，均偏离了低维直觉：在 $d\gg n$ 的线性回归里，全局设计阵秩亏却不妨碍 $\ell_1$ 正则（Lasso）以接近神谕速率恢复稀疏真值；而在三维以上各向同性高斯均值估计中，样本均值在全部参数空间上均被一个带有偏差的非线性收缩估计量严格占优。
>
> 本章系统构建现代数理统计学的完整理论体系，涵盖经典参数推断、信息几何、分布无关不确定性量化、高维估计、因果推断与应用建模桥梁：
>
> 1. **经典参数推断、假设检验与线性/广义线性模型**：以指数族对数配分函数的 Legendre–Bregman 凸对偶统一极大似然与 M-估计，证明 Rao–Blackwell 与 Lehmann–Scheffé 一致最小方差无偏估计（UMVUE）、Neyman–Pearson 基本引理、三大渐近检验（Wilks 似然比、Wald、Rao 得分）、置信集对偶、Gauss–Markov BLUE 与广义线性模型（GLM / IRLS）；
> 2. **信息几何、重采样、保形预测与多重检验**：建立多元 Cramér–Rao 精度极限、Fisher–Rao 度规与 $\alpha$-联络自然梯度，并系统展开 Bootstrap/Jackknife、基于可交换性的有限样本分布无关分裂保形预测，以及控制错误发现率（FDR）的 Benjamini–Hochberg 过程；
> 3. **高维估计、因果推断与现代统计建模桥梁**：证明限制特征值（RE）下的 Lasso 非渐近界、核范数低秩补全与 James–Stein 严格占优定理，统一 Pearl 结构因果模型（$d$-分离与 $do$-演算）与 Rubin 潜在结果框架（倾向得分、双重稳健 AIPW、工具变量与去偏机器学习 DML），并贯通时间序列与空间统计、生存分析、贝叶斯渐近与 Dirichlet 过程、稳健统计及极值理论。

## 5.1 经典参数推断：指数族、UMVUE、假设检验与广义线性模型

### 5.1.1 指数族、充分统计量、凸对偶与 M-估计渐近

指数族囊括了高斯、Bernoulli、Poisson、Gamma 与多项分布等绝大多数参数统计模型，其解析简洁性源于对数配分函数的凸几何结构。

> [!NOTE] 定义 5.1（指数族、充分统计量与对数配分函数）
> 设样本空间 $\mathcal{X}$ 赋予基测度 $\nu$，映射 $T:\mathcal{X}\to{\mathbb{R}}^d$ 为特征统计量，非负函数 $h:\mathcal{X}\to[0,\infty)$ 为基密度。由**自然参数** $\theta\in\Theta\subseteq{\mathbb{R}}^d$ 索引的**指数族**定义为密度族
>
> $$
> p_\theta(x) = h(x)\exp\bigl(\langle\theta, T(x)\rangle - A(\theta)\bigr), \tag{5.1}
> $$
>
> 其中**对数配分函数**（累积量生成函数）定义为
>
> $$
> A(\theta) \coloneqq \log \int_{\mathcal{X}} h(x)\exp\bigl(\langle\theta, T(x)\rangle\bigr)\,\mathrm{d}\nu(x),
> $$
>
> 自然参数域为 $\Theta \coloneqq \{\theta\in{\mathbb{R}}^d : A(\theta) < \infty\}$。若 $\Theta$ 为非空开集，称该族为**正则指数族**；若不存在非零向量 $u\in{\mathbb{R}}^d$ 使 $\langle u, T(X)\rangle$ 几乎处处为常数，称该族为**最小表示**。对独立同分布样本 $X_1,\dots,X_n\sim p_\theta$，联合密度分解为 $p_\theta(x_{1:n}) = \bigl(\prod_{i=1}^n h(x_i)\bigr)\exp\bigl(\langle\theta, S_n\rangle - n A(\theta)\bigr)$，其中含参数 $\theta$ 的因子仅通过样本和 $S_n \coloneqq \sum_{i=1}^n T(X_i)$ 依赖数据，故由 Fisher–Neyman 因子分解定理，$S_n$ 及其等价缩放样本均值 $\bar{T}_n \coloneqq \frac{1}{n}S_n$ 均为关于 $\theta$ 的**充分统计量**。映射 $\theta\mapsto \eta(\theta)\coloneqq\mathbb{E}_\theta[T(X)]$ 给出指数族的**均值坐标**。

> [!IMPORTANT] 定理 5.2（指数族矩生成、凸对偶与 Bregman 散度恒等式）
> 设 $\{p_\theta\}_{\theta\in\Theta}$ 为正则指数族。则：
>
> 1. $A(\theta)$ 在 $\Theta$ 上无穷次可微且凸，其一阶与二阶导数精确生成充分统计量的均值与协方差：
>
> $$
> \nabla A(\theta) = \mathbb{E}_\theta[T(X)] = \eta, \qquad
>     \nabla^2 A(\theta) = \operatorname{Cov}_\theta\bigl(T(X)\bigr) \succeq 0. \tag{5.2}
> $$
>
>   且 $A$ 在 $\Theta$ 上严格凸当且仅当该指数族为最小表示。
> 2. 记 $A^*(\eta) \coloneqq \sup_{\theta\in\Theta}\{\langle\theta,\eta\rangle - A(\theta)\}$ 为 $A$ 的 Legendre 共轭函数。在最小正则情形下，$\theta\mapsto\eta=\nabla A(\theta)$ 是 $\Theta$ 到均值参数开集 $\mathcal{M}^\circ$ 的微分同胚，其逆映射为 $\theta(\eta)=\nabla A^*(\eta)$，且对任意 $\theta,\theta'\in\Theta$ 精确成立 **KL–Bregman 恒等式**：
>
> $$
> \mathrm{KL}(p_\theta \| p_{\theta'})
>     = D_A(\theta', \theta)
>     = D_{A^*}(\eta, \eta'), \tag{5.3}
> $$
>
>   其中 $D_h(u,v) \coloneqq h(u) - h(v) - \langle\nabla h(v), u-v\rangle$ 为凸函数 $h$ 诱导的 Bregman 散度。

**证明.** (1) 因为 $\theta$ 为 $\Theta$ 的内点，在局部闭球内控制收敛定理允许在积分号下任意阶求导。对归一化恒等式 $\int h(x)e^{\langle\theta,T(x)\rangle - A(\theta)}\,\mathrm{d}\nu(x) \equiv 1$ 关于 $\theta$ 求一阶梯度，得

$$
0 = \int \bigl(T(x) - \nabla A(\theta)\bigr)p_\theta(x)\,\mathrm{d}\nu(x) = \mathbb{E}_\theta[T(X)] - \nabla A(\theta),
$$

即证 $\nabla A(\theta)=\mathbb{E}_\theta[T(X)]$。对上式再次关于 $\theta$ 求导：

$$
\begin{aligned}
0 &= \int \Bigl[-\nabla^2 A(\theta) + \bigl(T(x)-\nabla A(\theta)\bigr)\bigl(T(x)-\nabla A(\theta)\bigr)^T\Bigr]p_\theta(x)\,\mathrm{d}\nu(x) \\
    &= -\nabla^2 A(\theta) + \operatorname{Cov}_\theta\bigl(T(X)\bigr),
\end{aligned}
$$

故 $\nabla^2 A(\theta) = \operatorname{Cov}_\theta(T(X))\succeq 0$，从而 $A$ 为凸函数。进而，对任意非零向量 $u\in{\mathbb{R}}^d$，$u^T\nabla^2 A(\theta)u = \operatorname{Var}_\theta(\langle u,T(X)\rangle)$；该方差恒正（即 $\nabla^2 A(\theta)\succ 0$、$A$ 严格凸）当且仅当 $\langle u,T(X)\rangle$ 几乎处处非常数，这正是最小表示的定义。

(2) 当 $A$ 严格凸且正则时，$\nabla A$ 为局部微分同胚（由 $\nabla^2 A\succ 0$ 及反函数定理）且全局单射（因 $\langle\nabla A(\theta_1)-\nabla A(\theta_2),\theta_1-\theta_2\rangle>0$）。对偶关系 $\eta=\nabla A(\theta) \iff \theta=\nabla A^*(\eta)$ 与 Fenchel–Young 取等式 $A(\theta) + A^*(\eta) = \langle\theta,\eta\rangle$ 直接来自卷十第 11 章凸共轭理论。计算两分布的相对熵：

$$
\begin{aligned}
\mathrm{KL}(p_\theta\|p_{\theta'})
  &= \mathbb{E}_\theta\bigl[\langle\theta-\theta', T(X)\rangle - A(\theta) + A(\theta')\bigr] \\
  &= A(\theta') - A(\theta) - \langle\nabla A(\theta), \theta'-\theta\rangle
   = D_A(\theta', \theta).
\end{aligned}
$$

再利用 $A(\theta')=\langle\theta',\eta'\rangle-A^*(\eta')$、$A(\theta)=\langle\theta,\eta\rangle-A^*(\eta)$ 与 $\theta'=\nabla A^*(\eta')$ 代换上式：

$$
\begin{aligned}
D_A(\theta',\theta)
  &= \bigl(\langle\theta',\eta'\rangle-A^*(\eta')\bigr) - \bigl(\langle\theta,\eta\rangle-A^*(\eta)\bigr) - \langle\eta,\theta'-\theta\rangle \\
  &= A^*(\eta) - A^*(\eta') - \langle\nabla A^*(\eta'), \eta-\eta'\rangle
   = D_{A^*}(\eta,\eta').
\end{aligned}
$$ $\blacksquare$

依据定理 5.2，独立同分布样本上的负平均对数似然 $-\frac{1}{n}\sum_{i=1}^n\log p_\theta(X_i) = A(\theta) - \langle\theta,\bar{T}_n\rangle + \text{const}$ 恒为凸函数。在最小正则表示下，当 $\bar{T}_n\in\mathcal{M}^\circ$ 时，内点**极大似然解** $\widehat\theta_n$ 唯一存在，且满足**矩匹配方程** $\nabla A(\widehat\theta_n) = \bar{T}_n$（即令模型均值坐标精确等于样本充分统计量均值）。将极大似然推广至任意光滑经验风险极小化，便得到 M-估计理论。

> [!IMPORTANT] 命题 5.3（M-估计的渐近正态性与三明治协方差）
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} P$，损失函数 $\ell(\theta;x)$ 关于 $\theta\in\Theta\subseteq{\mathbb{R}}^d$ 二阶连续可微，总体真值 $\theta_0 \coloneqq \operatorname*{arg\,min}_\theta \mathbb{E}[\ell(\theta;X)]$ 为 $\Theta$ 的内点，满足一阶条件 $\mathbb{E}[\nabla\ell(\theta_0;X)]=0$。定义 M-估计量 $\widehat\theta_n \coloneqq \operatorname*{arg\,min}_\theta \frac{1}{n}\sum_{i=1}^n \ell(\theta;X_i)$。假设 $\widehat\theta_n\xrightarrow{{\mathbb{P}}}\theta_0$，总体 Hessian $H(\theta) \coloneqq \mathbb{E}[\nabla^2\ell(\theta;X)]$ 在 $\theta_0$ 处连续且 $H \coloneqq H(\theta_0)$ 正定，得分协方差 $V \coloneqq \operatorname{Cov}(\nabla\ell(\theta_0;X))$ 有限，且局部经验 Hessian $H_n(\theta)$ 在 $\theta_0$ 的邻域内依概率一致收敛至 $H(\theta)$。则
>
> $$
> \sqrt{n}(\widehat\theta_n - \theta_0)
>   = -H^{-1}\frac{1}{\sqrt{n}}\sum_{i=1}^n \nabla\ell(\theta_0;X_i) + o_{{\mathbb{P}}}(1)
>   \xrightarrow{d} \mathcal{N}\bigl(0,\, H^{-1} V H^{-T}\bigr). \tag{5.4}
> $$
>
> 特别地，当模型正确设定且取负对数似然 $\ell(\theta;x)=-\log p_\theta(x)$ 时，由下节 Bartlett 恒等式有 $H=V=I(\theta_0)$，**渐近协方差** $H^{-1}VH^{-T}$ 退化为逆 Fisher 信息阵 $I(\theta_0)^{-1}$。

**证明.** 记 $g_n(\theta) \coloneqq \frac{1}{n}\sum_{i=1}^n \nabla\ell(\theta;X_i)$ 与 $H_n(\theta)\coloneqq\frac{1}{n}\sum_{i=1}^n \nabla^2\ell(\theta;X_i)$。当 $\widehat\theta_n$ 落入 $\theta_0$ 邻域（概率趋于 $1$）时，$g_n(\widehat\theta_n)=0$。沿线段 $\theta_t \coloneqq \theta_0 + t(\widehat\theta_n-\theta_0)$（$t\in[0,1]$）应用微积分基本定理：

$$
0 = g_n(\widehat\theta_n) = g_n(\theta_0) + \widetilde{H}_n (\widehat\theta_n - \theta_0),
  \qquad \widetilde{H}_n \coloneqq \int_0^1 H_n(\theta_t)\,\mathrm{d} t.
$$

由 $\widehat\theta_n\xrightarrow{{\mathbb{P}}}\theta_0$、$H_n$ 在 $\theta_0$ 邻域一致收敛至 $H(\theta)$ 以及 $H(\theta)$ 在 $\theta_0$ 处的连续性，有 $\widetilde{H}_n\xrightarrow{{\mathbb{P}}} H$，从而以趋于 $1$ 的概率 $\widetilde{H}_n$ 可逆且 $\widetilde{H}_n^{-1}\xrightarrow{{\mathbb{P}}} H^{-1}$。两边左乘 $\sqrt{n}\,\widetilde{H}_n^{-1}$ 得 $\sqrt{n}(\widehat\theta_n-\theta_0) = -\widetilde{H}_n^{-1}\sqrt{n}\,g_n(\theta_0)$。而由多维中心极限定理，$\sqrt{n}\,g_n(\theta_0)\xrightarrow{d}\mathcal{N}(0,V)$；最后由 Slutsky 引理立得 (5.4)。 $\blacksquare$

#### 例 5.4（Bernoulli、多元高斯与不等时长 Poisson 计数的充分统计量效率）

(1) **Bernoulli 族**：$p_\theta(x)=\exp(\theta x - \log(1+e^\theta))$（$x\in\{0,1\}$），其中 $\theta=\log\frac{p}{1-p}$、$A(\theta)=\log(1+e^\theta)$。求导得均值坐标 $\eta=A'(\theta)=p$，方差 $A''(\theta)=p(1-p)$，共轭对偶恰为负二元熵 $A^*(p)=p\log p + (1-p)\log(1-p)$。若 $n=10$ 次观测全为 $1$，则 $\bar{T}_n=1\notin\mathcal{M}^\circ=(0,1)$，对数胜算 MLE 发散至 $+\infty$。
(2) **已知协方差的多元高斯族**：$X\sim\mathcal{N}(\mu,\Sigma)$（$\Sigma\succ 0$ 固定），取 $T(x)=\Sigma^{-1}x$、自然参数 $\theta=\mu$，则 $A(\mu)=\frac{1}{2}\mu^T\Sigma^{-1}\mu$，故 $\nabla^2 A(\mu)=\Sigma^{-1}$ 且 $\mathrm{KL}(\mathcal{N}(\mu,\Sigma)\|\mathcal{N}(\mu',\Sigma)) = \frac{1}{2}(\mu-\mu')^T\Sigma^{-1}(\mu-\mu')$。
(3) **不等时长 Poisson 计数**：独立观测 $Y_k\sim\mathrm{Poisson}(t_k\lambda)$（固定曝光时长 $t_k>0$，$k=1,\dots,m$），总时长 $T=\sum_k t_k$。联合对数似然 $\ell(\lambda)=\bigl(\sum_k Y_k\bigr)\log\lambda - T\lambda + \text{const}$ 仅通过总计数 $S=\sum_k Y_k$ 依赖数据，故汇总估计 $\widehat\lambda_{\mathrm{MLE}}=S/T$ 为充分统计量函数，其方差 $\lambda/T$ 精确达到 Cramér–Rao 下界；若误用各段速率等权平均 $\widetilde\lambda = \frac{1}{m}\sum_k Y_k/t_k$，虽仍无偏，方差却膨胀为 $\frac{\lambda}{m^2}\sum_k t_k^{-1} \ge \lambda/T$（由 Cauchy–Schwarz 不等式，仅当各 $t_k$ 相等时取等）。

### 5.1.2 Rao–Blackwell 与 Lehmann–Scheffé 一致最小方差无偏估计

例 5.4(3) 展示了充分统计量在方差缩减中的决定性作用。在有限样本下，如何从任意粗糙无偏估计构造出在全体参数空间上方差一致最小的**一致最小方差无偏估计**（UMVUE）？关键概念是充分统计量的**完备性**。

> [!NOTE] 定义 5.5（完备充分统计量）
> 设参数分布族 $\{P_\theta : \theta\in\Theta\}$ 下统计量 $T = T(X)$ 为充分统计量。称 $T$ 为**完备统计量**（complete statistic），若对任意可测函数 $g$，只要对一切 $\theta\in\Theta$ 皆有 $\mathbb{E}_\theta[g(T)] = 0$，必推出对一切 $\theta\in\Theta$ 成立 $P_\theta(g(T)=0)=1$（即 $T$ 不存在非平凡零期望无偏估计）。

> [!IMPORTANT] 定理 5.6（Rao–Blackwell 定理与 Lehmann–Scheffé UMVUE 定理）
> 设统计量 $T = T(X)$ 是参数 $\theta\in\Theta$ 的充分统计量，$\delta(X)$ 是可估函数 $\gamma(\theta)\in{\mathbb{R}}$ 的任一有限方差无偏估计量（$\mathbb{E}_\theta[\delta(X)]=\gamma(\theta)$）。定义条件期望 $\delta^*(T) \coloneqq \mathbb{E}[\delta(X)\mid T]$。则：
>
> 1. **Rao–Blackwell 方差缩减**：$\delta^*(T)$ 与 $\theta$ 无关（是合法统计量）、仍是 $\gamma(\theta)$ 的无偏估计，且对一切 $\theta\in\Theta$ 与任意凸损失函数 $L(\cdot,\gamma(\theta))$ 成立
>
> $$
> \begin{aligned}
>     \operatorname{Var}_\theta\bigl(\delta^*(T)\bigr) &\le \operatorname{Var}_\theta\bigl(\delta(X)\bigr), \\
>     \mathbb{E}_\theta\bigl[L(\delta^*(T),\gamma(\theta))\bigr] &\le \mathbb{E}_\theta\bigl[L(\delta(X),\gamma(\theta))\bigr],
>   \end{aligned} \tag{5.5}
> $$
>
>   方差等号成立当且仅当 $\delta(X)=\delta^*(T)$ 几乎必然成立。
> 2. **Lehmann–Scheffé 唯一性**：若 $T$ 进一步是**完备充分统计量**，则 $\delta^*(T)$（以及任意基于 $T$ 构造的 $\gamma(\theta)$ 的无偏估计量）是 $\gamma(\theta)$ 几乎必然唯一的**一致最小方差无偏估计量（UMVUE）**。
> 3. **满秩指数族的完备性**：若正则指数族 (5.1) 的自然参数空间 $\Theta\subseteq{\mathbb{R}}^d$ 包含一个非空 $d$ 维开球，则对独立同分布样本，充分统计量 $S_n = \sum_{i=1}^n T(X_i)$ 必为完备充分统计量。

**证明.** (1) 因 $T$ 充分，给定 $T$ 时 $X$ 的条件分布不依赖 $\theta$，故 $\delta^*(T)=\mathbb{E}[\delta(X)\mid T]$ 为与 $\theta$ 无关的统计量。由条件期望塔性质，$\mathbb{E}_\theta[\delta^*(T)] = \mathbb{E}_\theta[\mathbb{E}[\delta(X)\mid T]] = \mathbb{E}_\theta[\delta(X)] = \gamma(\theta)$。由全方差公式，

$$
\operatorname{Var}_\theta\bigl(\delta(X)\bigr)
  = \operatorname{Var}_\theta\bigl(\mathbb{E}[\delta(X)\mid T]\bigr) + \mathbb{E}_\theta\bigl[\operatorname{Var}_\theta(\delta(X)\mid T)\bigr]
  \ge \operatorname{Var}_\theta\bigl(\delta^*(T)\bigr),
$$

取等当且仅当 $\operatorname{Var}_\theta(\delta(X)\mid T)=0$ a.s.，即 $\delta(X)=\delta^*(T)$ a.s.。对一般凸损失 $L$，直接应用条件 Jensen 不等式 $L(\mathbb{E}[\delta(X)\mid T],\gamma(\theta)) \le \mathbb{E}[L(\delta(X),\gamma(\theta))\mid T]$ 并取外层期望即得 (5.5)。

(2) 设 $\widetilde\delta(X)$ 为 $\gamma(\theta)$ 的任一其他有限方差无偏估计量，作 Rao–Blackwell 化得 $\widetilde\delta^*(T)\coloneqq\mathbb{E}[\widetilde\delta(X)\mid T]$。因 $\mathbb{E}_\theta[\delta^*(T)-\widetilde\delta^*(T)] = \gamma(\theta)-\gamma(\theta) = 0$ 对一切 $\theta\in\Theta$ 成立，由 $T$ 的完备性立得 $\delta^*(T) = \widetilde\delta^*(T)$（$P_\theta$-a.s.），结合 (1) 便有 $\operatorname{Var}_\theta(\delta^*(T)) = \operatorname{Var}_\theta(\widetilde\delta^*(T)) \le \operatorname{Var}_\theta(\widetilde\delta(X))$，故 $\delta^*(T)$ 为唯一 UMVUE。

(3) 设 $S_n$ 诱导测度为 $p_\theta(s) = \exp(\langle\theta, s\rangle - n A(\theta))\,\mathrm{d}\nu_S(s)$。若 $\mathbb{E}_\theta[g(S_n)]=0$ 对 $\Theta$ 内开球 $B(\theta_0, r)$ 中所有 $\theta$ 成立，则将 $g = g^+ - g^-$ 拆为正负部，立知两个非负有限测度 $e^{\langle\theta_0,s\rangle}g^\pm(s)\,\mathrm{d}\nu_S(s)$ 的双边 Laplace 变换在原点邻域上处处相等；由 Laplace 变换唯一性知两测度相等，即 $g(S_n)=0$ a.s.。 $\blacksquare$

### 5.1.3 假设检验理论、三大渐近检验与置信集对偶

除点估计外，统计推断的另一大支柱是对参数假设 $H_0:\theta\in\Theta_0$（零假设）与 $H_1:\theta\in\Theta_1$（备择假设）作出决策。一个**随机化检验函数**（randomized test）为可测映射 $\phi:\mathcal{X}\to[0,1]$，观测到 $x$ 时以概率 $\phi(x)$ 拒绝 $H_0$。记**功效函数**（power function）为 $\beta_\phi(\theta) \coloneqq \mathbb{E}_\theta[\phi(X)]$：当 $\theta\in\Theta_0$ 时 $\beta_\phi(\theta)$ 为第一类错误概率（拒真），若 $\sup_{\theta\in\Theta_0}\beta_\phi(\theta)\le\alpha$ 则称 $\phi$ 为水平（level）$\alpha$ 检验；当 $\theta\in\Theta_1$ 时 $1-\beta_\phi(\theta)$ 为第二类错误概率（纳伪）。若水平 $\alpha$ 检验 $\phi^*$ 对一切水平 $\alpha$ 检验 $\phi$ 及一切 $\theta\in\Theta_1$ 均满足 $\beta_{\phi^*}(\theta)\ge\beta_\phi(\theta)$，称 $\phi^*$ 为**一致最大功效（UMP）检验**。

> [!IMPORTANT] 定理 5.7（Neyman–Pearson 基本引理）
> 考虑简单零假设 $H_0: X\sim P_0$ 对简单备择假设 $H_1: X\sim P_1$，记 $f_0,f_1$ 为关于支配测度 $\mu$（如 $\mu=P_0+P_1$）的密度函数。对任意显著性水平 $\alpha\in(0,1)$：
>
> 1. **存在性**：存在临界阈值 $k\ge 0$ 与边界随机化概率 $\gamma\in[0,1]$，使**似然比检验**
>
> $$
> \phi^*(x) \coloneqq \begin{cases}
>       1, & f_1(x) > k\, f_0(x), \\
>       \gamma, & f_1(x) = k\, f_0(x), \\
>       0, & f_1(x) < k\, f_0(x)
>     \end{cases} \tag{5.6}
> $$
>
>   精确达到大小（size）$\mathbb{E}_{P_0}[\phi^*(X)] = \alpha$。
> 2. **最优性**：若检验 $\phi^*$ 具形式 (5.6) 且满足 $\mathbb{E}_{P_0}[\phi^*] = \alpha$，则对一切满足 $\mathbb{E}_{P_0}[\phi]\le\alpha$ 的检验 $\phi$，必有功效占优 $\mathbb{E}_{P_1}[\phi^*] \ge \mathbb{E}_{P_1}[\phi]$。

**证明.** (1) 定义生存函数 $G(t) \coloneqq P_0\bigl(f_1(X) > t f_0(X)\bigr)$（$t\ge 0$）。$G(t)$ 单调非增、右连续且 $\lim_{t\to\infty} G(t) = P_0(f_0(X)=0, f_1(X)>0) = 0$。令 $k \coloneqq \inf\{t\ge 0 : G(t) \le \alpha\} \in [0,\infty)$。当 $k>0$ 时左极限 $G(k^-) = P_0(f_1(X)\ge k f_0(X)) \ge \alpha \ge G(k)$；当 $k=0$ 时约定 $G(0^-)\coloneqq 1 \ge \alpha \ge G(0) = P_0(f_1(X)>0)$。记边界质量 $p_k \coloneqq G(k^-) - G(k) = P_0(f_1(X) = k f_0(X))$：若 $p_k = 0$ 取 $\gamma=0$，否则取 $\gamma \coloneqq \frac{\alpha - G(k)}{p_k} \in [0,1]$。则直接计算得 $\mathbb{E}_{P_0}[\phi^*] = G(k) + \gamma\, p_k = \alpha$。

(2) 任取满足 $\mathbb{E}_{P_0}[\phi]\le\alpha$ 的检验 $\phi:\mathcal{X}\to[0,1]$。逐点核验乘积 $(\phi^*(x)-\phi(x))(f_1(x)-k f_0(x))$ 的符号：

- 当 $f_1(x) > k f_0(x)$ 时，$\phi^*(x)=1\ge\phi(x)$，两因子皆非负；
- 当 $f_1(x) < k f_0(x)$ 时，$\phi^*(x)=0\le\phi(x)$，两因子皆非正；
- 当 $f_1(x) = k f_0(x)$ 时，第二因子为零。

因此对一切 $x\in\mathcal{X}$ 恒有 $\bigl(\phi^*(x)-\phi(x)\bigr)\bigl(f_1(x)-k f_0(x)\bigr) \ge 0$。两端关于 $\mu$ 积分：

$$
\mathbb{E}_{P_1}[\phi^*] - \mathbb{E}_{P_1}[\phi]
  \ge k\bigl(\mathbb{E}_{P_0}[\phi^*] - \mathbb{E}_{P_0}[\phi]\bigr)
  = k\bigl(\alpha - \mathbb{E}_{P_0}[\phi]\bigr)
  \ge 0,
$$

其中最后一步用到 $k\ge 0$ 与 $\mathbb{E}_{P_0}[\phi]\le\alpha$。即证 $\phi^*$ 具有最大功效。 $\blacksquare$

当一维参数族具有**单调似然比**（MLR）性质（例如任意单参数正则指数族）时，**Karlin–Rubin 定理**将 Neyman–Pearson 引理直接推广至单侧复合假设 $H_0:\theta\le\theta_0$ 对 $H_1:\theta>\theta_0$，给出关于充分统计量 $T(X)$ 的单侧 UMP 检验。对于高维参数与一般光滑约束的复合假设检验，经典渐近统计给出了互为等价的三大检验统计量。

> [!IMPORTANT] 命题 5.8（三大渐近检验：Wilks 似然比、Wald 与 Rao 得分检验）
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} p_\theta$ 为可识别正则参数族，其中 $\theta\in\Theta\subseteq{\mathbb{R}}^d$ 满足定义 5.12 的正则条件，Fisher 信息阵 $I(\theta)\succ 0$ 在真值内点 $\theta_0\in\Theta$ 附近连续，且局部经验 Hessian $-\frac{1}{n}\nabla^2\ell_n(\theta)$ 在 $\theta_0$ 的邻域内依概率一致收敛至在 $\theta_0$ 处连续的 $H(\theta) \coloneqq -\mathbb{E}_{\theta_0}[\nabla^2\log p_\theta(X)]$（其中 $H(\theta_0)=I(\theta_0)$），这里总对数似然记为 $\ell_n(\theta) \coloneqq \sum_{i=1}^n \log p_\theta(X_i)$。考虑连续可微等式约束零假设 $H_0: g(\theta) = 0$，其中 $g:{\mathbb{R}}^d\to{\mathbb{R}}^r$（$1\le r\le d$）在真值 $\theta_0$ 处的 Jacobian $J_g(\theta_0)\in{\mathbb{R}}^{r\times d}$ 行满秩。设无约束极大似然估计 $\widehat\theta_n$ 与约束 $g(\theta)=0$ 下的极大似然估计 $\widetilde\theta_n$ 在 $H_0$ 下皆相合，即 $\widehat\theta_n\xrightarrow{{\mathbb{P}}}\theta_0$ 且 $\widetilde\theta_n\xrightarrow{{\mathbb{P}}}\theta_0$。定义三大检验统计量：
>
> 1. **Wilks 似然比统计量**（LRT）：$\Lambda_n \coloneqq 2\bigl[\ell_n(\widehat\theta_n) - \ell_n(\widetilde\theta_n)\bigr]$；
> 2. **Wald 统计量**（仅需无约束解 $\widehat\theta_n$）：$W_n \coloneqq n\, g(\widehat\theta_n)^T \bigl[J_g(\widehat\theta_n) I(\widehat\theta_n)^{-1} J_g(\widehat\theta_n)^T\bigr]^{-1} g(\widehat\theta_n)$；
> 3. **Rao 得分统计量**（Lagrange 乘子检验，仅需约束解 $\widetilde\theta_n$）：$S_n \coloneqq \frac{1}{n}\nabla\ell_n(\widetilde\theta_n)^T I(\widetilde\theta_n)^{-1} \nabla\ell_n(\widetilde\theta_n)$。
>
> 则在零假设 $H_0$ 成立时，三者渐近等价且均依分布收敛于自由度为 $r$ 的卡方分布：
>
> $$
> \Lambda_n,\, W_n,\, S_n \xrightarrow{d} \chi_r^2,
>   \qquad
>   \Lambda_n - W_n = o_{{\mathbb{P}}}(1),
>   \qquad
>   \Lambda_n - S_n = o_{{\mathbb{P}}}(1). \tag{5.7}
> $$

**二次局部渐近正态展开论证.** 在真值 $\theta_0$ 处记标准化得分 $Z_n \coloneqq n^{-1/2} I(\theta_0)^{-1/2}\nabla\ell_n(\theta_0) \xrightarrow{d} \mathcal{N}(0, I_d)$，并定义白化坐标 $u \coloneqq n^{1/2} I(\theta_0)^{1/2}(\theta - \theta_0)$ 与约束矩阵 $A \coloneqq J_g(\theta_0) I(\theta_0)^{-1/2} \in {\mathbb{R}}^{r\times d}$（行满秩）。记向 $A$ 的行空间正交投影的秩-$r$ 投影阵为 $P_A \coloneqq A^T(A A^T)^{-1} A$。由命题 5.3，二阶 Taylor 展开给出局部二次近似 $\ell_n(\theta) - \ell_n(\theta_0) = \langle Z_n, u\rangle - \frac{1}{2}\|u\|_2^2 + o_{{\mathbb{P}}}(1)$，线性化约束化为 $A u = 0$。于是：

- 无约束极大值点为 $\widehat u_n = Z_n + o_{{\mathbb{P}}}(1)$，目标值 $\frac{1}{2}\|Z_n\|_2^2 + o_{{\mathbb{P}}}(1)$；
- 约束极大值点为 $Z_n$ 在 $\ker(A)$ 上的正交投影 $\widetilde u_n = (I_d - P_A) Z_n + o_{{\mathbb{P}}}(1)$，目标值 $\frac{1}{2}\|(I_d - P_A) Z_n\|_2^2 + o_{{\mathbb{P}}}(1)$。

直接核对三大统计量，并结合 $\widehat\theta_n,\widetilde\theta_n\xrightarrow{{\mathbb{P}}}\theta_0$ 及 $I(\theta),J_g(\theta)$ 在 $\theta_0$ 处的连续性与 Slutsky 引理：(1) $\Lambda_n = \|Z_n\|_2^2 - \|(I_d - P_A)Z_n\|_2^2 + o_{{\mathbb{P}}}(1) = \|P_A Z_n\|_2^2 + o_{{\mathbb{P}}}(1)$；(2) 由 Delta 方法 $n^{1/2} g(\widehat\theta_n) = A \widehat u_n + o_{{\mathbb{P}}}(1) = A Z_n + o_{{\mathbb{P}}}(1)$，代入得 $W_n = (A Z_n)^T (A A^T)^{-1}(A Z_n) + o_{{\mathbb{P}}}(1) = \|P_A Z_n\|_2^2 + o_{{\mathbb{P}}}(1)$；(3) 约束点得分满足 $n^{-1/2} I(\theta_0)^{-1/2}\nabla\ell_n(\widetilde\theta_n) = Z_n - \widetilde u_n + o_{{\mathbb{P}}}(1) = P_A Z_n + o_{{\mathbb{P}}}(1)$，故 $S_n = \|P_A Z_n\|_2^2 + o_{{\mathbb{P}}}(1)$。因为 $Z_n\xrightarrow{d}\mathcal{N}(0,I_d)$ 且 $P_A$ 为秩-$r$ 正交投影，故 $\|P_A Z_n\|_2^2 \xrightarrow{d} \chi_r^2$，证毕。 $\blacksquare$

假设检验与区间估计构成精确对偶：接受域的集合反演即是置信集，而枢轴量则为构造精确有限样本置信区间提供直接途径。

> [!IMPORTANT] 命题 5.9（置信集、枢轴量与检验–置信集对偶）
> 1. **检验与置信集的精确对偶**：对每个 $\theta_0\in\Theta$，设 $A(\theta_0)\subseteq\mathcal{X}$ 为检验 $H_0:\theta=\theta_0$ 的水平 $\alpha$ 接受域（即 $P_{\theta_0}(X\in A(\theta_0)) \ge 1-\alpha$）。定义随机集 $C(X) \coloneqq \{\theta_0\in\Theta : X\in A(\theta_0)\}$，则 $C(X)$ 是覆盖概率至少为 $1-\alpha$ 的**置信集**（$\inf_{\theta\in\Theta} P_\theta(\theta\in C(X))\ge 1-\alpha$）。反之，给定任意 $1-\alpha$ 置信集 $C(X)$，令 $A(\theta_0) \coloneqq \{x : \theta_0\in C(x)\}$ 即得一族水平 $\alpha$ 检验的接受域。
> 2. **枢轴量法**（pivotal quantity）：若函数 $Q(X,\theta)$ 的概率分布完全不依赖未知参数 $\theta$，选取该已知分布的上下分位点 $q_1, q_2$ 使 ${\mathbb{P}}(q_1 \le Q(X,\theta) \le q_2) = 1-\alpha$，则反解集合 $\{\theta : q_1 \le Q(X,\theta) \le q_2\}$ 直接给出精确的 $1-\alpha$ 置信集。

**证明.** 对任意 $\theta\in\Theta$，由定义事件 $\{\theta\in C(X)\}$ 与 $\{X\in A(\theta)\}$ 恒等，故 $P_\theta(\theta\in C(X)) = P_\theta(X\in A(\theta)) \ge 1-\alpha$，反之亦然；(2) 为取 $A(\theta_0)=\{x : q_1\le Q(x,\theta_0)\le q_2\}$ 的直接特例。 $\blacksquare$

### 5.1.4 经典线性模型与广义线性模型（GLM）

线性回归及其向非高斯指数族响应变量的推广——广义线性模型，是应用统计建模的核心支柱。

> [!IMPORTANT] 定理 5.10（Gauss–Markov BLUE 定理与正态线性模型的精确 $t$/$F$ 分布）
> 考察经典线性模型 $y = X\beta + \varepsilon$，其中设计矩阵 $X\in{\mathbb{R}}^{n\times p}$ 列满秩（$n > p$），误差向量满足零均值与同方差不相关假设 $\mathbb{E}[\varepsilon]=0$、$\operatorname{Cov}(\varepsilon)=\sigma^2 I_n$。记普通最小二乘（OLS）估计为 $\widehat\beta \coloneqq (X^T X)^{-1} X^T y$，投影阵 $P_X \coloneqq X(X^T X)^{-1} X^T$，残差平方和 $\mathrm{RSS} \coloneqq \|(I_n - P_X)y\|_2^2$ 与无偏方差估计 $\widehat\sigma^2 \coloneqq \frac{\mathrm{RSS}}{n-p}$。
>
> 1. **Gauss–Markov 定理**：无需任何分布正态性假设，$\widehat\beta$ 是**最佳线性无偏估计量（BLUE）**——对任意线性无偏估计 $\widetilde\beta = C y$（满足 $\mathbb{E}[Cy]=\beta\ \forall\beta\iff CX=I_p$），在半正定序下恒有
>
> $$
> \operatorname{Cov}(\widetilde\beta) \succeq \operatorname{Cov}(\widehat\beta) = \sigma^2 (X^T X)^{-1}. \tag{5.8}
> $$
> 2. **正态误差下的精确 $t$/$F$ 枢轴推断**：若进一步假定 $\varepsilon\sim\mathcal{N}(0,\sigma^2 I_n)$，则 $\widehat\beta \sim \mathcal{N}(\beta, \sigma^2(X^T X)^{-1})$ 与 $\mathrm{RSS}/\sigma^2 \sim \chi_{n-p}^2$ 相互独立，从而每个系数对应精确 Student-$t$ 枢轴量：
>
> $$
> T_j \coloneqq \frac{\widehat\beta_j - \beta_j}{\widehat\sigma\sqrt{[(X^T X)^{-1}]_{jj}}} \sim t_{n-p}.
> $$
>
>   更一般地，对线性零假设 $H_0: R\beta = r_0$（$R\in{\mathbb{R}}^{q\times p}$ 行满秩，记约束最小二乘残差平方和为 $\mathrm{RSS}_0$），$F$ 检验统计量精确服从 $F$ 分布：
>
> $$
> F \coloneqq \frac{(\mathrm{RSS}_0 - \mathrm{RSS})/q}{\mathrm{RSS}/(n-p)} \sim F_{q,\, n-p}.
> $$

**证明.** (1) 令 $D \coloneqq C - (X^T X)^{-1} X^T \in {\mathbb{R}}^{p\times n}$。由无偏条件 $CX=I_p$ 得 $DX = CX - (X^T X)^{-1}X^T X = 0$。从而交叉项 $D\bigl((X^T X)^{-1}X^T\bigr)^T = D X (X^T X)^{-1} = 0$，直接展开协方差：

$$
\operatorname{Cov}(\widetilde\beta)
  = \sigma^2 C C^T
  = \sigma^2 (X^T X)^{-1} + \sigma^2 D D^T
  \succeq \sigma^2 (X^T X)^{-1},
$$

取等当且仅当 $D=0$ 即 $\widetilde\beta = \widehat\beta$。

(2) 令 $e \coloneqq (I_n - P_X) y = (I_n - P_X)\varepsilon$。因 $(X^T X)^{-1} X^T (I_n - P_X) = 0$，联合高斯向量 $(\widehat\beta, e)$ 互不相关故相互独立。投影阵 $I_n - P_X$ 对称幂等且迹为 $n - p$，故 $\mathrm{RSS}/\sigma^2 = \|(I_n-P_X)\varepsilon/\sigma\|_2^2 \sim \chi_{n-p}^2$，立得 $T_j\sim t_{n-p}$。对 $H_0: R\beta = r_0$，约束子空间与无约束列空间之正交补维数为 $q$，由 Cochran 正交分解，$(\mathrm{RSS}_0 - \mathrm{RSS})/\sigma^2 \sim \chi_q^2$ 且独立于 $\mathrm{RSS}/\sigma^2\sim\chi_{n-p}^2$，比值即服从 $F_{q,n-p}$。 $\blacksquare$

当响应变量 $Y_i$ 为二值分类、计数或正偏态分布时，线性高斯假设不再适用。广义线性模型将线性预测子通过单调连接函数嵌入离散型或连续型指数族。

> [!IMPORTANT] 命题 5.11（广义线性模型（GLM）：典范连接、偏差与 IRLS / Fisher 得分迭代）
> 设独立观测 $Y_1,\dots,Y_n$ 服从单参数分散指数族
>
> $$
> p(y_i;\theta_i,\phi) = \exp\!\left(\frac{y_i\theta_i - b(\theta_i)}{a(\phi)} + c(y_i,\phi)\right),
> $$
>
> 其中 $a(\phi)>0$，其均值与方差由定理 5.2 给出：$\mu_i = b'(\theta_i)$、$\operatorname{Var}(Y_i) = a(\phi) b''(\theta_i) \eqqcolon a(\phi) V(\mu_i) > 0$。设设计矩阵 $X = [x_1,\dots,x_n]^T\in{\mathbb{R}}^{n\times p}$ 列满秩，光滑严格单调**连接函数**（link function）$g$（$g'$ 处处非零）将均值连结至线性预测子 $\eta_i \coloneqq x_i^T\beta = g(\mu_i)$：
>
> 1. **典范连接**（canonical link）：当选取 $g = (b')^{-1}$ 使自然参数直接等于线性预测子 $\theta_i = \eta_i = x_i^T\beta$（如高斯取恒等、Bernoulli 取 logit、Poisson 取对数）时，$X^T y$ 为 $\beta$ 的充分统计量，对数似然 $\ell(\beta)$ 严格凹，得分方程化为残差正交条件 $X^T(y - \mu(\beta)) = 0$，且观测负 Hessian 与期望 Fisher 信息阵精确相等。
> 2. **偏差与 Bregman 散度**：定义**偏差**（deviance）为拟合模型与饱和模型（$\widetilde\mu_i = y_i$）两倍缩放对数似然差，由式 (5.3) 恰等于 Bregman 散度和：
>
> $$
> D(y;\widehat\mu)
>     \coloneqq 2 a(\phi)\bigl[\ell_{\mathrm{sat}}(y) - \ell(\widehat\mu;y)\bigr]
>     = 2\sum_{i=1}^n D_{b^*}(y_i, \widehat\mu_i).
> $$
> 3. **Fisher 得分法与迭代重加权最小二乘（IRLS）**：对一般连接函数 $g$，记工作权重对角阵 $W_{ii}(\beta) \coloneqq \bigl[V(\mu_i) g'(\mu_i)^2\bigr]^{-1}$ 与工作响应 $z_i^{(t)} \coloneqq \eta_i^{(t)} + g'(\mu_i^{(t)})(y_i - \mu_i^{(t)})$。则得分梯度为 $\nabla\ell(\beta) = \frac{1}{a(\phi)} X^T W \operatorname{diag}(g'(\mu))(y-\mu)$，期望 Fisher 信息阵为 $\mathcal{I}(\beta) = \frac{1}{a(\phi)} X^T W X$，故 Fisher 得分一步更新 $\beta^{(t+1)} = \beta^{(t)} + \mathcal{I}(\beta^{(t)})^{-1}\nabla\ell(\beta^{(t)})$ 精确化为加权最小二乘步（**IRLS**）：
>
> $$
> \beta^{(t+1)} = \bigl(X^T W^{(t)} X\bigr)^{-1} X^T W^{(t)} z^{(t)}. \tag{5.9}
> $$
>
>   在典范连接下 $W_{ii} = V(\mu_i)$，IRLS 与 Newton–Raphson 法完全重合。

**(3) 的链式法则验证.** 由链式法则，$\frac{\partial\ell}{\partial\beta_j} = \sum_{i=1}^n \frac{y_i-\mu_i}{a(\phi)}\frac{\mathrm{d}\theta_i}{\mathrm{d}\mu_i}\frac{\mathrm{d}\mu_i}{\mathrm{d}\eta_i} x_{ij} = \sum_{i=1}^n \frac{y_i-\mu_i}{a(\phi) V(\mu_i) g'(\mu_i)} x_{ij}$。因 $W_{ii} g'(\mu_i) = [V(\mu_i)g'(\mu_i)]^{-1}$，写成矩阵形式即 $\nabla\ell(\beta) = a(\phi)^{-1} X^T W \operatorname{diag}(g'(\mu))(y-\mu)$。利用 $\operatorname{Cov}(y) = a(\phi)\operatorname{diag}(V(\mu_i))$ 计算得分协方差即得 $\mathcal{I}(\beta) = a(\phi)^{-1} X^T W X$。代入 $\beta^{(t+1)} = \beta^{(t)} + (X^T W^{(t)} X)^{-1} X^T W^{(t)} \operatorname{diag}(g'(\mu^{(t)}))(y-\mu^{(t)})$ 并提出 $(X^T W^{(t)} X)^{-1} X^T W^{(t)}$（利用 $\eta^{(t)} = X\beta^{(t)}$）即证 (5.9)。 $\blacksquare$

## 5.2 信息几何、重采样推断、保形预测与多重检验

### 5.2.1 Fisher 信息、Cramér–Rao 下界与信息几何

在正则条件下，$n$ 个独立同分布样本对参数 $\theta$ 的无偏估计具有协方差下界 $I(\theta)^{-1}/n$，而单样本 Fisher 信息阵 $I(\theta)$ 正定时赋予参数空间自然的黎曼度规。

> [!NOTE] 定义 5.12（得分函数与 Fisher 信息矩阵）
> 设正则参数密度族 $\{p_\theta\}_{\theta\in\Theta}$（$\Theta\subseteq{\mathbb{R}}^d$ 开集）具有与 $\theta$ 无关的公共支集，且对每个 $x$，$\theta\mapsto p_\theta(x)$ 二阶可微并允许对参数求导与关于 $x$ 积分交换。定义**得分函数**（score function）与**Fisher 信息矩阵**为
>
> $$
> s_\theta(X) \coloneqq \nabla_\theta \log p_\theta(X), \qquad
>   I(\theta) \coloneqq \mathbb{E}_\theta\bigl[s_\theta(X) s_\theta(X)^T\bigr] \in {\mathbb{R}}^{d\times d}. \tag{5.10}
> $$

在积分号下可微条件下，对 $\int p_\theta = 1$ 求导即得得分零均值 $\mathbb{E}_\theta[s_\theta(X)] = \int \nabla_\theta p_\theta = \nabla_\theta(1) = 0$。对其再次求导，利用 $\nabla^2_\theta\log p_\theta = \frac{\nabla^2_\theta p_\theta}{p_\theta} - s_\theta s_\theta^T$ 与 $\int \nabla^2_\theta p_\theta = 0$，立即推出 **Bartlett 二阶恒等式**：

$$
I(\theta) = \operatorname{Cov}_\theta\bigl(s_\theta(X)\bigr) = -\mathbb{E}_\theta\bigl[\nabla^2_\theta \log p_\theta(X)\bigr].
$$

特别地，对 $n$ 个独立同分布样本，总得分 $S_n(\theta) \coloneqq \sum_{i=1}^n s_\theta(X_i)$ 满足 $\mathbb{E}_\theta[S_n(\theta)]=0$ 且信息量满足严格可加性 $I_n(\theta)=\operatorname{Cov}_\theta(S_n(\theta))=n I(\theta)$。对指数族 (5.1)，更有 $I(\theta)=\nabla^2 A(\theta)=\operatorname{Cov}_\theta(T(X))$。

> [!IMPORTANT] 定理 5.13（多元 Cramér–Rao 信息下界）
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} p_\theta$ 满足定义 5.12 的正则条件且单样本 Fisher 信息阵 $I(\theta)\succ 0$。设统计量 $\widehat{g}(X_1,\dots,X_n)\in{\mathbb{R}}^m$ 具有有限二阶矩，是可微函数 $g:\Theta\to{\mathbb{R}}^m$ 的无偏估计（$\mathbb{E}_\theta[\widehat{g}] = g(\theta)$），且允许对 $\int \widehat{g}(x)\prod_i p_\theta(x_i)\,\mathrm{d} x$ 在积分号下求导。记 $J_g(\theta) \coloneqq \partial_\theta g(\theta)\in{\mathbb{R}}^{m\times d}$，则在半正定序下恒有
>
> $$
> \operatorname{Cov}_\theta(\widehat{g}) \succeq \frac{1}{n}\, J_g(\theta)\, I(\theta)^{-1}\, J_g(\theta)^T. \tag{5.11}
> $$
>
> 特别地，当 $m=1$ 时，$\operatorname{Var}_\theta(\widehat{g}) \ge \frac{1}{n}\nabla g(\theta)^T I(\theta)^{-1}\nabla g(\theta)$；取等号当且仅当 $\widehat{g}-g(\theta)$ 几乎处处是总得分 $S_n(\theta)$ 的线性组合。

**证明.** 记 $Z \coloneqq \widehat{g} - g(\theta)\in{\mathbb{R}}^m$ 与总得分 $S \coloneqq S_n(\theta) = \sum_{i=1}^n \nabla_\theta\log p_\theta(X_i)\in{\mathbb{R}}^d$，则 $\mathbb{E}_\theta[Z]=0$、$\mathbb{E}_\theta[S]=0$ 且 $\mathbb{E}_\theta[SS^T] = n I(\theta)$。对无偏恒等式 $\int \widehat{g}(x) p_\theta^{(n)}(x)\,\mathrm{d} x = g(\theta)$ 两端关于 $\theta$ 求 Jacobian 并利用 $\nabla_\theta p_\theta^{(n)} = p_\theta^{(n)} S$，得交叉协方差恒等式

$$
\mathbb{E}_\theta[Z S^T]
  = \mathbb{E}_\theta[\widehat{g} S^T] - g(\theta)\mathbb{E}_\theta[S]^T
  = \int \widehat{g}(x)\bigl(\nabla_\theta p_\theta^{(n)}(x)\bigr)^T\,\mathrm{d} x
  = J_g(\theta).
$$

构造联合随机向量 $W \coloneqq (Z^T, S^T)^T\in{\mathbb{R}}^{m+d}$，其分块协方差矩阵必半正定：

$$
\operatorname{Cov}_\theta(W) = \begin{pmatrix} \operatorname{Cov}_\theta(\widehat{g}) & J_g(\theta) \\ J_g(\theta)^T & n I(\theta) \end{pmatrix} \succeq 0.
$$

对任意向量 $u\in{\mathbb{R}}^m$，选取测试向量 $w \coloneqq \bigl(u^T,\ -u^T J_g(\theta)(n I(\theta))^{-1}\bigr)^T\in{\mathbb{R}}^{m+d}$，代入非负二次型 $w^T\operatorname{Cov}_\theta(W)w \ge 0$ 并展开化简（即取右下块 $nI(\theta)\succ 0$ 的 Schur 补）：

$$
\begin{aligned}
0 &\le \mathbb{E}_\theta\Bigl[\Bigl(u^T Z - \frac{1}{n} u^T J_g(\theta) I(\theta)^{-1} S\Bigr)^2\Bigr] \\
    &= u^T \operatorname{Cov}_\theta(\widehat{g}) u - \frac{2}{n} u^T J_g(\theta) I(\theta)^{-1} J_g(\theta)^T u + \frac{1}{n} u^T J_g(\theta) I(\theta)^{-1} J_g(\theta)^T u \\
    &= u^T \Bigl(\operatorname{Cov}_\theta(\widehat{g}) - \frac{1}{n} J_g(\theta) I(\theta)^{-1} J_g(\theta)^T\Bigr) u.
\end{aligned}
$$

因 $u\in{\mathbb{R}}^m$ 任意，立得矩阵不等式 (5.11)。当 $m=1$ 时取等当且仅当上述平方期望为 $0$，即 $\widehat{g}-g(\theta) = \frac{1}{n}\nabla g(\theta)^T I(\theta)^{-1} S_n(\theta)$ 几乎处处成立。 $\blacksquare$

若将参数密度族 $\mathcal{S} = \{p_\theta : \theta\in\Theta\}$ 视作光滑流形（称为**统计流形**），对微小位移 $\mathrm{d}\theta$ 展开相对熵即得 $\mathrm{KL}(p_\theta \| p_{\theta+\mathrm{d}\theta}) = \frac{1}{2}\mathrm{d}\theta^T I(\theta)\mathrm{d}\theta + O(\|\mathrm{d}\theta\|^3)$。由此可知 $I(\theta)$ 是分布空间上与参数坐标选择无关的内蕴黎曼度规。

> [!NOTE] 定义 5.14（Fisher–Rao 度规、$\alpha$-联络与自然梯度）
> 设 $\mathcal{S}=\{p_\theta : \theta\in\Theta\}$ 为正则统计流形（$I(\theta)\succ 0$），记 $\ell_\theta(x)\coloneqq\log p_\theta(x)$。
>
> 1. **Fisher–Rao 黎曼度规**：在切空间 $T_\theta\mathcal{S}$ 上定义内积 $g_{ij}(\theta) \coloneqq I_{ij}(\theta) = \mathbb{E}_\theta[\partial_i\ell_\theta\,\partial_j\ell_\theta]$。
> 2. **Amari–Chentsov $\alpha$-联络**：定义对称三阶协变张量 $T_{ijk}(\theta) \coloneqq \mathbb{E}_\theta[\partial_i\ell_\theta\,\partial_j\ell_\theta\,\partial_k\ell_\theta]$。对任意 $\alpha\in{\mathbb{R}}$，定义**$\alpha$-联络**的 Christoffel 符号为
>
> $$
> \Gamma_{ij,k}^{(\alpha)}(\theta)
>     \coloneqq \Gamma_{ij,k}^{(0)}(\theta) - \frac{\alpha}{2} T_{ijk}(\theta)
>      = \mathbb{E}_\theta\!\left[\Bigl(\partial_i\partial_j\ell_\theta + \frac{1-\alpha}{2}\partial_i\ell_\theta\,\partial_j\ell_\theta\Bigr)\partial_k\ell_\theta\right], \tag{5.12}
> $$
>
>   其中 $\Gamma_{ij,k}^{(0)}$ 为 Fisher–Rao 度规的 Levi-Civita 联络（$\alpha=0$）。特别地，$\alpha=+1$ 称为**指数联络**（$e$-联络），$\alpha=-1$ 称为**混合联络**（$m$-联络）；两者关于 Fisher–Rao 度规互为对偶联络：$\partial_k g_{ij} = \Gamma_{ki,j}^{(\alpha)} + \Gamma_{kj,i}^{(-\alpha)}$。
> 3. **自然梯度**：给定可微目标 $L:\Theta\to{\mathbb{R}}$，其在 Fisher–Rao 流形上的黎曼梯度称为**自然梯度**：
>
> $$
> \widetilde{\nabla} L(\theta) \coloneqq I(\theta)^{-1}\nabla L(\theta). \tag{5.13}
> $$

> [!IMPORTANT] 命题 5.15（自然梯度的 KL 信赖域刻画、协变性与镜像等价）
> 1. **最速下降刻画**：若 $\nabla L(\theta)\ne0$，则对任意半径 $\delta>0$，二次 KL 约束问题 $\min_{\frac{1}{2}v^T I(\theta) v \le \delta^2}\langle\nabla L(\theta), v\rangle$ 的唯一解沿负自然梯度方向：$v^* \propto -I(\theta)^{-1}\nabla L(\theta)$。
> 2. **重参数化协变性**：设 $\theta=\phi(\xi)$ 为光滑微分同胚，Jacobian 矩阵 $J=\partial_\xi\phi(\xi)$ 可逆。则在新坐标 $\xi$ 下的 Fisher 信息阵为 $\widetilde{I}(\xi) = J^T I(\theta) J$，且自然梯度流 $\dot\xi = -\widetilde{I}(\xi)^{-1}\nabla_\xi \widetilde{L}(\xi)$ 推前至原坐标后与 $\dot\theta = -I(\theta)^{-1}\nabla_\theta L(\theta)$ 精确重合。
> 3. **指数族镜像等价**：在最小指数族自然坐标 $\theta$ 中，以 $A$ 作势函数的自然梯度一步更新 $\theta_{k+1} = \theta_k - \tau I(\theta_k)^{-1}\nabla_\theta L(\theta_k)$ 与在均值坐标下对偶镜像下降 $\eta_{k+1} = \eta_k - \tau \nabla_\theta L(\theta_k)$ 在一阶（$O(\tau^2)$ 误差内）完全等价；同时指数族的自然坐标 $\theta$ 使 $e$-联络系数 $\Gamma_{ij,k}^{(+1)}\equiv 0$（$e$-平坦），均值坐标 $\eta$ 使 $m$-联络系数 $\Gamma_{ij,k}^{(-1)}\equiv 0$（$m$-平坦）。

**证明.** (1) 引入 Lagrange 乘子 $\lambda>0$，一阶条件 $\nabla L(\theta) + \lambda I(\theta) v = 0$ 直接给出 $v^* = -\lambda^{-1} I(\theta)^{-1}\nabla L(\theta)$，由约束取等确定唯一的 $\lambda$。若梯度为零，则任意可行向量均为最优解。
(2) 由链式法则，$\nabla_\xi\log p_{\phi(\xi)} = J^T\nabla_\theta\log p_\theta$ 与 $\nabla_\xi\widetilde{L}(\xi) = J^T\nabla_\theta L(\theta)$，故 $\widetilde{I}(\xi) = J^T I(\theta) J$。推前切向量：

$$
J\dot\xi = -J\bigl(J^T I(\theta) J\bigr)^{-1} J^T \nabla_\theta L(\theta) = -J J^{-1} I(\theta)^{-1} J^{-T} J^T \nabla_\theta L(\theta) = -I(\theta)^{-1}\nabla_\theta L(\theta).
$$

(3) 在指数族 (5.1) 中，$\partial_i\partial_j\ell_\theta = -\partial_i\partial_j A(\theta)$ 为确定性常数，而 $\mathbb{E}_\theta[\partial_k\ell_\theta]=0$，代入 (5.12) 取 $\alpha=+1$ 立得 $\Gamma_{ij,k}^{(+1)}(\theta) = -\partial_i\partial_j A(\theta)\mathbb{E}_\theta[\partial_k\ell_\theta] = 0$（同理在混合坐标下 $\Gamma_{ij,k}^{(-1)}=0$）。至于镜像更新，由 $\eta(\theta)=\nabla A(\theta)$ 与 $\partial_\theta\eta = \nabla^2 A(\theta) = I(\theta)$，对 $\eta(\theta_k - \tau I(\theta_k)^{-1}\nabla_\theta L)$ 作 Taylor 展开即得 $\eta_k - \tau I(\theta_k) I(\theta_k)^{-1}\nabla_\theta L + O(\tau^2) = \eta_k - \tau\nabla_\theta L + O(\tau^2)$。 $\blacksquare$

指数族的自然坐标 $\theta$ 与均值坐标 $\eta$ 在对偶平坦流形上构成如下 Legendre 微分同胚结构，并支撑起信息几何中最著名的广义勾股定理：

![矢量示意图](./figures/tikz-e868e6e05e.svg)

> [!IMPORTANT] 推论 5.16（信息几何广义勾股定理与 $m$-投影唯一性）
> 在最小正则指数族的对偶平坦流形上，对任意三点 $P=p_{\theta_P},\, Q=p_{\theta_Q},\, R=p_{\theta_R}$，恒成立三点恒等式
>
> $$
> \mathrm{KL}(P\|R)
>   = \mathrm{KL}(P\|Q) + \mathrm{KL}(Q\|R) - \langle \eta_P - \eta_Q,\, \theta_R - \theta_Q\rangle. \tag{5.14}
> $$
>
> 因此，当连接 $P,Q$ 的 $m$-测地线（$\eta$ 坐标直线）与连接 $Q,R$ 的 $e$-测地线（$\theta$ 坐标直线）在 $Q$ 处关于 Fisher–Rao 度规正交（即 $\langle \eta_P - \eta_Q,\, \theta_R - \theta_Q\rangle = 0$）时，精确满足**信息勾股定理** $\mathrm{KL}(P\|R) = \mathrm{KL}(P\|Q) + \mathrm{KL}(Q\|R)$。

**证明.** 利用定理 5.2 的 KL–Bregman 恒等式 $\mathrm{KL}(p_\theta\|p_{\theta'}) = A(\theta') - A(\theta) - \langle\eta, \theta'-\theta\rangle$，直接相减即得

$$
\begin{aligned}
&\mathrm{KL}(P\|R) - \mathrm{KL}(P\|Q) - \mathrm{KL}(Q\|R) \\
  &\quad = \bigl[A(\theta_R)-A(\theta_P)-\langle\eta_P,\theta_R-\theta_P\rangle\bigr]
         - \bigl[A(\theta_Q)-A(\theta_P)-\langle\eta_P,\theta_Q-\theta_P\rangle\bigr] \\
  &\quad\quad - \bigl[A(\theta_R)-A(\theta_Q)-\langle\eta_Q,\theta_R-\theta_Q\rangle\bigr]
   = -\langle\eta_P - \eta_Q,\, \theta_R - \theta_Q\rangle.
\end{aligned}
$$ $\blacksquare$

在有限离散样本空间上的概率单纯形中，若经验分布 $\widehat{P}_n$ 落于单纯形内部，则它与任意严格正的离散指数族子流形同处于该单纯形大环境指数族内，由推论 5.16 立即可见，最大似然矩匹配正是把 $\widehat{P}_n$ 沿 $m$-测地线向该 $e$-平坦子流形作正交 KL 信息投影。对于一般连续型最小正则指数族，离散经验测度 $\widehat{P}_n=\frac{1}{n}\sum_{i=1}^n\delta_{X_i}$ 关于连续模型密度并不绝对连续，因而 $\mathrm{KL}(\widehat{P}_n\|p_\theta)\equiv+\infty$；此时应在均值坐标下借由式 (5.3) 改以 Bregman 散度陈述：只要样本充分统计量均值 $\bar{T}_n$ 落入 $\mathcal{M}^\circ$，对任意 $e$-平坦指数子族的约束极大似然拟合严格等价于最小化 $D_{A^*}(\bar{T}_n,\eta)$，即把均值坐标 $\bar{T}_n$ 沿 $m$-测地线向该子流形作正交信息投影。

> [!WARNING] 奇异统计模型与可变支集的 Fisher 信息失效反例
> 定理 5.13 与命题 5.3 中逆 Fisher 信息形式的极大似然渐近结论依赖公共支集与 $I(\theta)\succ 0$ 两项前提，一旦失效便出现截然不同的统计速率：
>
> - **可变支集打破 $O(n^{-1})$ 界**：设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Unif}[0,\theta]$（$\theta>0$）。密度 $p_\theta(x)=\theta^{-1}\mathbf{1}_{[0,\theta]}(x)$ 的支集随 $\theta$ 移动，对积分 $\int_0^\theta p_\theta(x)\,\mathrm{d} x=1$ 求导必须计入上限边界项，盲目忽略边界得 $\partial_\theta\log p_\theta = -1/\theta$（期望非零）。事实上，修正极大似然估计 $\widehat\theta_n = \frac{n+1}{n}\max_i X_i$ 严格无偏，而其方差为 $\frac{\theta^2}{n(n+2)} = O(n^{-2})$，快于经典正则模型的 $O(n^{-1})$。
> - **奇异模型 Fisher 退化**：考察对称双高斯混合 $p_\mu(x) = \frac{1}{2}\phi(x) + \frac{1}{2}\phi(x-\mu)$（$\phi$ 为标准正态密度）。在 $\mu=0$ 处，$\partial_\mu p_\mu(x)|_{\mu=0} = \frac{1}{2}x\phi(x)$；若再加权重参数 $(w,\mu)$，当 $w=0$ 时 $\mu$ 完全不可辨识，信息矩阵在边界退化奇异（$\det I = 0$）；甚至在对称混合 $\frac{1}{2}\phi(x-\mu)+\frac{1}{2}\phi(x+\mu)$ 中，$\partial_\mu p_\mu(x)|_{\mu=0}\equiv 0$，导致 $I(0)=0$，极大似然估计的收敛速率从 $n^{-1/2}$ 退化为 $n^{-1/4}$。

### 5.2.2 重采样推断：Bootstrap、Jackknife 与保形预测

经典渐近推断依赖解析推导信息矩阵与正态极限；当统计量复杂（如中位数、特征值或黑箱机器学习预测器）或样本量有限时，基于数据再抽样与样本可交换性的非参数不确定性量化方法发挥关键作用。

> [!IMPORTANT] 命题 5.17（Efron 自助法（Bootstrap）与刀切法（Jackknife））
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} F$，经验分布 $\widehat{F}_n \coloneqq \frac{1}{n}\sum_{i=1}^n \delta_{X_i}$，目标统计泛函为 $\theta = T(F)$，代入估计为 $\widehat\theta = T(\widehat{F}_n)$。
>
> 1. **非参数自助法**（Efron bootstrap）：以经验分布 $\widehat{F}_n$ 替代未知总体 $F$，有放回抽取自助样本 $X_1^*,\dots,X_n^*\stackrel{\mathrm{i.i.d.}}{\sim}\widehat{F}_n$（经验分布 $\widehat{F}_n^*$），用条件分布 $\operatorname{Law}\bigl(\sqrt{n}(T(\widehat{F}_n^*)-T(\widehat{F}_n))\mid X_{1:n}\bigr)$ 逼近真实抽样分布 $\operatorname{Law}\bigl(\sqrt{n}(T(\widehat{F}_n)-T(F))\bigr)$。若经验过程及其自助版本具有相同的高斯弱极限（后者为依概率的条件弱收敛），且 $T$ 在 $F$ 处沿相应切空间 Hadamard 可微，则由泛函 Delta 方法，自助分布与原抽样分布具有相同的高斯极限。例子包括有限方差下的光滑均值函数以及目标分位点附近密度连续且严格为正的分位数。对非退化的一维正态极限，百分位与基本自助置信区间均有一阶渐近覆盖保证。要进一步确保自助方差估计相合，还须补充平方一致可积性等矩控制条件；若要使学生化自助在覆盖误差上达到二阶精度的 $O(n^{-1})$ 改进，则依赖 Edgeworth 展开，须要求统计量为均值类光滑函数并满足高阶矩与 Cramér 非格点条件。相反，在边界奇异统计量如 $\mathrm{Unif}[0,\theta]$ 的样本最大值 $\max_i X_i$ 上，自助样本以概率 $1-(1-1/n)^n\to 1-e^{-1}$ 重复命中原最大值，自助法随之失效。
> 2. **刀切法**（Jackknife）：记删去第 $i$ 个样本后的留一估计为 $\widehat\theta_{(-i)}$，均值 $\bar\theta_{(\cdot)} \coloneqq \frac{1}{n}\sum_{i=1}^n \widehat\theta_{(-i)}$。定义刀切偏差校正与方差估计：
>
> $$
> \widehat{\mathrm{Bias}}_{\mathrm{jack}} \coloneqq (n-1)\bigl(\bar\theta_{(\cdot)} - \widehat\theta\bigr),
>     \qquad
>     \widehat{V}_{\mathrm{jack}} \coloneqq \frac{n-1}{n}\sum_{i=1}^n \bigl(\widehat\theta_{(-i)} - \bar\theta_{(\cdot)}\bigr)^2.
> $$
>
>   当估计量期望具有光滑二阶渐近展开 $\mathbb{E}[\widehat\theta_n] = \theta + \frac{c_1}{n} + \frac{c_2}{n^2} + o(n^{-2})$ 时，刀切校正估计 $\widehat\theta - \widehat{\mathrm{Bias}}_{\mathrm{jack}}$ 精确消去一阶 $c_1/n$ 偏差并将剩余偏差降至 $o(n^{-1})$；若余项进一步为 $O(n^{-3})$，则剩余偏差降至 $O(n^{-2})$。此外，对任意 $(n-1)$ 样本对称统计量 $\widehat\theta_{n-1}$，由 Efron–Stein 不等式恒有期望保守界 $\frac{n}{n-1}\mathbb{E}[\widehat{V}_{\mathrm{jack}}] = \mathbb{E}\bigl[\sum_{i=1}^n(\widehat\theta_{(-i)}-\bar\theta_{(\cdot)})^2\bigr] \ge \operatorname{Var}(\widehat\theta_{n-1})$，该方差估计在光滑统计量上渐近无偏，而在非光滑中位数等统计量上可能不一致。

自助法与刀切法仍依赖大样本渐近一致性；相反，**分裂保形预测**（split conformal prediction）对预测模型的结构与底层数据分布不作任何参数假设，仅凭样本可交换性即可提供精确的有限样本覆盖保证。

> [!IMPORTANT] 定理 5.18（分裂保形预测的有限样本分布无关覆盖定理）
> 设预先在独立训练集 $\mathcal{D}_{\mathrm{tr}}$ 上拟合了任意预测模型 $\widehat{f}$ 并定义非一致性得分函数 $s(x,y)\in{\mathbb{R}}$（例如回归残差 $s(x,y) = |y - \widehat{f}(x)|$）。设校准集 $\mathcal{D}_{\mathrm{cal}} = \{(X_1,Y_1),\dots,(X_n,Y_n)\}$ 与待测点 $(X_{n+1},Y_{n+1})$ 联合满足**可交换性**（exchangeability，即任意置换不改变联合分布，弱于独立同分布假设）。记校准得分 $S_i \coloneqq s(X_i,Y_i)$（$i=1,\dots,n$），对任意目标误覆盖率 $\alpha\in(0,1)$，令 $k \coloneqq \lceil(1-\alpha)(n+1)\rceil$，定义阈值 $\widehat{q}_{1-\alpha}$ 为 $\{S_1,\dots,S_n\}$ 的第 $k$ 小顺序统计量 $S_{(k)}$（当 $k > n$ 时令 $\widehat{q}_{1-\alpha}\coloneqq +\infty$），并构造预测集合
>
> $$
> \widehat{C}(x) \coloneqq \bigl\{y : s(x,y) \le \widehat{q}_{1-\alpha}\bigr\}. \tag{5.15}
> $$
>
> 则对任意样本量 $n\ge 1$、任意联合分布与任意预测器 $\widehat{f}$，精确成立有限样本覆盖下界：
>
> $$
> {\mathbb{P}}\bigl(Y_{n+1} \in \widehat{C}(X_{n+1})\bigr) \ge 1 - \alpha. \tag{5.16}
> $$
>
> 进一步，若得分 $(S_1,\dots,S_{n+1})$ 几乎必然两两互异（例如联合分布具有密度），则同时成立紧上界：
>
> $$
> 1 - \alpha \le {\mathbb{P}}\bigl(Y_{n+1} \in \widehat{C}(X_{n+1})\bigr) < 1 - \alpha + \frac{1}{n+1}.
> $$

**证明.** 若 $k > n$ 则 $\widehat{q}_{1-\alpha}=+\infty$，覆盖概率为 $1 \ge 1-\alpha$。下设 $1\le k\le n$。记全部 $n+1$ 个得分 $\{S_1,\dots,S_n,S_{n+1}\}$ 排序后的顺序统计量为 $\widetilde{S}_{(1)}\le\cdots\le\widetilde{S}_{(n+1)}$，校准集 $n$ 个得分排序后为 $S_{(1)}\le\cdots\le S_{(n)}$。先证一个对含结（重值）情形亦严格成立的确定性等价关系：

$$
S_{n+1} \le S_{(k)} \iff S_{n+1} \le \widetilde{S}_{(k)}.
$$

事实上，若 $S_{n+1} \le \widetilde{S}_{(k)}$，从全体 $n+1$ 个数中删去 $S_{n+1}$ 后，剩余 $n$ 个数的第 $k$ 小值必为 $\widetilde{S}_{(k+1)} \ge \widetilde{S}_{(k)} \ge S_{n+1}$，即 $S_{n+1}\le S_{(k)}$；反之，若 $S_{n+1} > \widetilde{S}_{(k)}$，则 $\widetilde{S}_{(1)},\dots,\widetilde{S}_{(k)}$ 均严格小于 $S_{n+1}$，因而全落于 $\{S_1,\dots,S_n\}$ 中，故 $S_{(k)} = \widetilde{S}_{(k)} < S_{n+1}$。

由定义，$Y_{n+1}\in\widehat{C}(X_{n+1}) \iff S_{n+1}\le S_{(k)} \iff S_{n+1}\le\widetilde{S}_{(k)}$。因得分函数固定且 $(X_1,Y_1),\dots,(X_{n+1},Y_{n+1})$ 可交换，得分向量 $(S_1,\dots,S_{n+1})$ 亦严格可交换。给定无序多重集 $\mathcal{M} = \{\!\{S_1,\dots,S_{n+1}\}\!\}$ 时，$S_{n+1}$ 等可能取 $\mathcal{M}$ 中的任意一个元素。而 $\mathcal{M}$ 中至少有 $k$ 个元素不超过 $\widetilde{S}_{(k)}$，故条件概率满足

$$
{\mathbb{P}}\bigl(S_{n+1}\le\widetilde{S}_{(k)} \mid \mathcal{M}\bigr)
  \ge \frac{k}{n+1}
  = \frac{\lceil(1-\alpha)(n+1)\rceil}{n+1}
  \ge 1 - \alpha.
$$

对 $\mathcal{M}$ 取期望即证 (5.16)。当得分几乎必然无重值时，$\mathcal{M}$ 中*恰好*有 $k$ 个元素不超过 $\widetilde{S}_{(k)}$，故覆盖概率精确等于 $\frac{k}{n+1} < \frac{(1-\alpha)(n+1)+1}{n+1} = 1 - \alpha + \frac{1}{n+1}$。 $\blacksquare$

### 5.2.3 多重假设检验与 Benjamini–Hochberg 错误发现率控制

在基因组学、高维特征筛选与大规模实验评估中，常需同时检验成千上万个假设 $H_{0,1},\dots,H_{0,m}$。记真实零假设指标集为 $\mathcal{H}_0$（基数 $m_0 \coloneqq |\mathcal{H}_0|$），拒绝总数为 $R$，误拒数（假阳性数）为 $V \coloneqq |\{i\in\mathcal{H}_0 : H_{0,i}\text{ 被拒绝}\}|$。经典 Bonferroni 校正控制**族系错误率**（FWER $\coloneqq {\mathbb{P}}(V\ge 1)\le\alpha$）要求单次阈值低至 $\alpha/m$，在大规模检验中功效急剧丧失。现代大规模多重检验转而控制**错误发现比例** $\mathrm{FDP} \coloneqq \frac{V}{\max(R,1)}$ 的期望——**错误发现率**（False Discovery Rate, FDR）：

$$
\mathrm{FDR} \coloneqq \mathbb{E}[\mathrm{FDP}] = \mathbb{E}\!\left[\frac{V}{\max(R, 1)}\right].
$$

> [!IMPORTANT] 定理 5.19（Benjamini–Hochberg（BH）过程与严格 FDR 控制）
> 设 $m$ 个检验对应的 $p$-值排序为 $p_{(1)} \le p_{(2)} \le \cdots \le p_{(m)}$，给定目标水平 $q\in(0,1)$。**Benjamini–Hochberg（BH）过程**求最大指标
>
> $$
> k^* \coloneqq \max\left\{k\in\{1,\dots,m\} : p_{(k)} \le \frac{k}{m}\, q\right\} \tag{5.17}
> $$
>
> （若集合为空则令 $k^*=0$），并拒绝对应最小 $k^*$ 个 $p$-值的全部零假设（故 $R = k^*$）。假设全部真实零假设的 $p$-值 $\{p_i : i\in\mathcal{H}_0\}$ 满足超均匀性（${\mathbb{P}}(p_i\le t)\le t$，$\forall t\in[0,1]$），且每个 $p_i$（$i\in\mathcal{H}_0$）独立于其余全部 $p$-值 $p_{-i}$。则 BH 过程严格满足有限样本控制：
>
> $$
> \mathrm{FDR} \le \frac{m_0}{m}\, q \le q. \tag{5.18}
> $$

**证明.** 将 FDR 拆解为全部真实零假设的逐项贡献：

$$
\mathrm{FDR}
  = \sum_{i\in\mathcal{H}_0} \mathbb{E}\!\left[\frac{\mathbf{1}\{H_{0,i}\text{ 被拒绝}\}}{\max(R, 1)}\right].
$$

固定任意 $i\in\mathcal{H}_0$，构造留一向量 $p^{(i\to 0)}$——将第 $i$ 位 $p_i$ 强行替换为 $0$ 而保持其余分量 $p_{-i}$ 不变，记在 $p^{(i\to 0)}$ 上运行 BH 过程所得的拒绝总数为 $R_i \coloneqq R(p^{(i\to 0)}) \ge 1$（因第 $i$ 项为 $0\le \frac{1}{m}q$，必至少拒绝 $1$ 个）。

关键确定性观察：若在原向量 $p$ 上 $H_{0,i}$ 被 BH 拒绝（从而 $R\ge 1$ 且 $p_i \le \frac{R}{m} q$），则必有 $R = R_i$。理由如下：将 $p_i$ 减至 $0$ 只会使顺序统计量非增，故 $R_i \ge R$；反之若 $R_i = k > R$，则 $p^{(i\to 0)}$ 中至少有 $k$ 个分量不超过 $\frac{k}{m}q$（含 $p_i^{(i\to 0)}=0$ 及 $p_{-i}$ 中至少 $k-1$ 个分量），而原值亦满足 $p_i \le \frac{R}{m}q < \frac{k}{m}q$，这意味着原向量 $p$ 中也有至少 $k$ 个分量不超过 $\frac{k}{m}q$，与 (5.17) 中 $R$ 的极大性矛盾。因此事件 $\{H_{0,i}\text{ 被拒绝}\}$ 蕴含 $R = R_i$ 与 $p_i \le \frac{R_i}{m}q$。

注意到 $R_i$ 仅是 $p_{-i}$ 的函数，故与 $p_i$ 相互独立。对 $p_{-i}$ 取条件期望并利用超均匀性：

$$
\begin{aligned}
\mathbb{E}\!\left[\frac{\mathbf{1}\{H_{0,i}\text{ 被拒绝}\}}{\max(R, 1)}\right]
  &\le \mathbb{E}\!\left[\frac{\mathbf{1}\{p_i \le \frac{R_i}{m}q\}}{R_i}\right]
   = \mathbb{E}\!\left[\frac{{\mathbb{P}}(p_i \le \frac{R_i}{m}q \mid p_{-i})}{R_i}\right] \\
  &\le \mathbb{E}\!\left[\frac{(R_i q/m)}{R_i}\right]
   = \frac{q}{m}.
\end{aligned}
$$

对全部 $m_0$ 个 $i\in\mathcal{H}_0$ 求和即证 (5.18)。 $\blacksquare$

需要补充的是：BH 过程在正相依（PRDS）条件下依然保持 (5.18) 有效；而在任意未知相依结构下，将阈值 $q$ 替换为 $q / H_m$（$H_m \coloneqq \sum_{k=1}^m k^{-1}\approx \ln m$）即可由 Benjamini–Yekutieli 过程保证无条件 FDR 控制。

## 5.3 高维估计、因果推断与现代统计建模桥梁

### 5.3.1 高维估计：Lasso 限制特征值界、低秩补全与 James–Stein 收缩

当特征维数 $d$ 远大于样本数 $n$ 时，线性模型 $y = X\beta^* + \xi$ 的经验 Gram 矩阵 $\frac{1}{n}X^T X\in{\mathbb{R}}^{d\times d}$ 秩至多为 $n < d$，全局最小特征值必为 $0$，普通最小二乘不再唯一可解。然而若真参数 $\beta^*$ 具有低维结构（如仅有 $s\ll n$ 个非零坐标），我们只需在误差实际落入的低维锥上保证曲率非退化即可。

> [!NOTE] 定义 5.20（高维 Lasso 与限制特征值（RE）条件）
> 考虑高维线性回归模型 $y = X\beta^* + \xi$（$X\in{\mathbb{R}}^{n\times d}$，$\xi\sim\mathcal{N}(0,\sigma^2 I_n)$），真参数支集 $S \coloneqq \operatorname{supp}(\beta^*)$ 满足 $|S|=s\ll n$。给定正则参数 $\lambda>0$，**Lasso 估计量**定义为凸优化解
>
> $$
> \widehat\beta \in \operatorname*{arg\,min}_{\beta\in{\mathbb{R}}^d} \left\{\frac{1}{2n}\|y - X\beta\|_2^2 + \lambda\|\beta\|_1\right\}. \tag{5.19}
> $$
>
> 对指标集 $S\subseteq\{1,\dots,d\}$ 与常数 $\gamma>0$，定义**稀疏误差锥** $\mathcal{C}(S,\gamma) \coloneqq \{v\in{\mathbb{R}}^d : \|v_{S^c}\|_1 \le \gamma\|v_S\|_1\}$。若存在 $\kappa > 0$ 使
>
> $$
> \frac{1}{n}\|X v\|_2^2 \ge \kappa^2 \|v\|_2^2, \qquad \forall v \in \mathcal{C}(S, 3), \tag{5.20}
> $$
>
> 则称设计矩阵 $X$ 在 $S$ 上满足参数为 $\kappa$ 的**限制特征值条件**（$\mathrm{RE}(S,3)$）。

> [!IMPORTANT] 定理 5.21（高维 Lasso 在 RE 条件下的非渐近误差界）
> 在定义 5.20 设定下，假设设计矩阵各列归一化满足 $\max_{1\le j\le d}\frac{1}{\sqrt{n}}\|X_{\cdot j}\|_2 \le M$，且满足 $\mathrm{RE}(S,3)$ 条件 (5.20)。对任意置信参数 $\delta\in(0,1)$，选取正则系数
>
> $$
> \lambda \coloneqq 2 M \sigma \sqrt{\frac{2\log(2d/\delta)}{n}}.
> $$
>
> 则以至少 $1-\delta$ 的概率，误差向量 $\Delta \coloneqq \widehat\beta - \beta^*$ 落入锥 $\mathcal{C}(S,3)$ 中，并且同时满足精确的 $\ell_2$ 估计误差界、$\ell_1$ 误差界与预测误差界：
>
> $$
> \|\widehat\beta - \beta^*\|_2 \le \frac{3\sqrt{s}\,\lambda}{\kappa^2}
>   = \frac{6 M \sigma}{\kappa^2}\sqrt{\frac{2 s\log(2d/\delta)}{n}},
>   \qquad
>   \frac{1}{n}\|X(\widehat\beta - \beta^*)\|_2^2 \le \frac{9 s\lambda^2}{\kappa^2}. \tag{5.21}
> $$

**证明.** **第一步（基本最优性不等式）**：由 $\widehat\beta$ 是 (5.19) 的极小点，比较 $\widehat\beta$ 与真值 $\beta^*$ 的目标值：

$$
\frac{1}{2n}\|y - X\widehat\beta\|_2^2 + \lambda\|\widehat\beta\|_1
  \le \frac{1}{2n}\|y - X\beta^*\|_2^2 + \lambda\|\beta^*\|_1.
$$

代入 $y - X\widehat\beta = \xi - X\Delta$ 与 $y - X\beta^* = \xi$ 并展开左端平方，消去 $\frac{1}{2n}\|\xi\|_2^2$ 得

$$
\frac{1}{2n}\|X\Delta\|_2^2
  \le \frac{1}{n}\langle X^T\xi, \Delta\rangle + \lambda\bigl(\|\beta^*\|_1 - \|\beta^*+\Delta\|_1\bigr). \tag{5.22}
$$

**第二步（高概率噪声事件与误差锥推导）**：对每个列坐标 $j\in\{1,\dots,d\}$，随机变量 $Z_j \coloneqq \frac{1}{n}X_{\cdot j}^T\xi$ 服从均值为 $0$、方差 $\frac{\sigma^2}{n^2}\|X_{\cdot j}\|_2^2 \le \frac{M^2\sigma^2}{n}$ 的高斯分布。由高斯尾界 ${\mathbb{P}}(|Z_j| > t) \le 2\exp\bigl(-\frac{n t^2}{2 M^2\sigma^2}\bigr)$ 并对 $j=1,\dots,d$ 取并集，令 $t = \frac{\lambda}{2} = M\sigma\sqrt{\frac{2\log(2d/\delta)}{n}}$ 即得事件 $\mathcal{E} \coloneqq \bigl\{\|\frac{1}{n}X^T\xi\|_\infty \le \frac{\lambda}{2}\bigr\}$ 的概率满足

$$
{\mathbb{P}}(\mathcal{E}^c) \le 2d \exp\!\left(-\frac{n(\lambda/2)^2}{2 M^2\sigma^2}\right) = \delta.
$$

下文均在事件 $\mathcal{E}$ 上成立。一方面，由 Hölder 不等式有 $\frac{1}{n}\langle X^T\xi,\Delta\rangle \le \|\frac{1}{n}X^T\xi\|_\infty\|\Delta\|_1 \le \frac{\lambda}{2}(\|\Delta_S\|_1 + \|\Delta_{S^c}\|_1)$。另一方面，因 $\beta^*_{S^c}=0$，由三角不等式

$$
\|\beta^*+\Delta\|_1 = \|\beta^*_S + \Delta_S\|_1 + \|\Delta_{S^c}\|_1 \ge \|\beta^*_S\|_1 - \|\Delta_S\|_1 + \|\Delta_{S^c}\|_1,
$$

从而 $\|\beta^*\|_1 - \|\beta^*+\Delta\|_1 \le \|\Delta_S\|_1 - \|\Delta_{S^c}\|_1$。将两界代入 (5.22) 并同乘 $2$：

$$
\frac{1}{n}\|X\Delta\|_2^2 + \lambda\|\Delta_{S^c}\|_1 \le 3\lambda\|\Delta_S\|_1. \tag{5.23}
$$

舍去非负的 $\frac{1}{n}\|X\Delta\|_2^2$ 即得 $\|\Delta_{S^c}\|_1 \le 3\|\Delta_S\|_1$，故 $\Delta\in\mathcal{C}(S,3)$。

**第三步（结合 RE 条件完成误差界）**：既然 $\Delta\in\mathcal{C}(S,3)$，应用 $\mathrm{RE}(S,3)$ 条件 (5.20) 与 Cauchy–Schwarz 不等式 $\|\Delta_S\|_1 \le \sqrt{s}\|\Delta_S\|_2 \le \sqrt{s}\|\Delta\|_2$，结合 (5.23)（舍去 $\lambda\|\Delta_{S^c}\|_1\ge 0$）得

$$
\kappa^2 \|\Delta\|_2^2 \le \frac{1}{n}\|X\Delta\|_2^2 \le 3\lambda\|\Delta_S\|_1 \le 3\sqrt{s}\,\lambda\,\|\Delta\|_2.
$$

消去 $\|\Delta\|_2$ 立得 $\|\Delta\|_2 \le \frac{3\sqrt{s}\lambda}{\kappa^2}$；再代回 $\frac{1}{n}\|X\Delta\|_2^2 \le 3\sqrt{s}\lambda\|\Delta\|_2$ 即得预测误差界 $\frac{9s\lambda^2}{\kappa^2}$（并且顺带给出 $\|\Delta\|_1 \le 4\|\Delta_S\|_1 \le \frac{12 s\lambda}{\kappa^2}$）。 $\blacksquare$

定理 5.21 的关键性质在于维数 $d$ 仅以*对数* $\log d$ 进入误差界。若 $M$ 一致有界且 $\kappa$ 一致远离零，只要样本量满足 $n \gg s\log d$，即比值 $\frac{s\log d}{n}\to 0$，即便处于高维区 $d \gg n$，在固定噪声水平下仍可依概率一致恢复稀疏信号；而在临界门槛 $n \asymp s\log d$ 处，估计误差则仅受控于常数阶 $O(\sigma)$。将向量稀疏性自然推广到矩阵空间，便得到低秩矩阵补全的凸松弛理论。

> [!IMPORTANT] 命题 5.22（低秩矩阵补全的核范数松弛与非相干性）
> 设未知矩阵 $M^*\in{\mathbb{R}}^{n_1\times n_2}$ 具有低秩 $r\ll \min(n_1,n_2)$，仅观测到其随机索引子集 $\Omega$ 上的元素 $P_\Omega(M^*)$。矩阵的**核范数**（迹范数）定义为奇异值之和 $\|M\|_* \coloneqq \sum_{i=1}^{\min(n_1,n_2)}\sigma_i(M)$，它是谱范数单位球上秩函数的紧凸包络。相应的凸松弛程序为
>
> $$
> \min_{M\in{\mathbb{R}}^{n_1\times n_2}} \|M\|_* \qquad\text{s.t.}\quad P_\Omega(M) = P_\Omega(M^*).
> $$
>
> 若真矩阵 $M^* = U\Sigma V^T$ 的奇异子空间满足**非相干条件**，即 $\max_i\|U^T e_i\|_2^2 \le \frac{\mu_0 r}{n_1}$ 且 $\max_j\|V^T e_j\|_2^2 \le \frac{\mu_0 r}{n_2}$，以排除诸如 $e_1 e_1^T$ 这类能量高度集中在单个条目上、在均匀随机欠采样 $m\ll n_1 n_2$ 下大概率未被观测的稀疏低秩矩阵，则当均匀随机采样数满足 $m = |\Omega| \gtrsim \mu_0 r (n_1+n_2)\log^2(n_1+n_2)$ 时，核范数极小化以高概率精确恢复 $M^*$。

回到最基础的高斯均值估计问题 $X\sim\mathcal{N}(\theta,\sigma^2 I_d)$：人们曾长期相信样本均值（即单样本 $X$）是最优的无偏与极大似然估计。下面的 James–Stein 定理证明，只要维度 $d\ge 3$，向原点适度收缩即可在*每一点 $\theta\in{\mathbb{R}}^d$* 严格降低总均方风险。

> [!IMPORTANT] 定理 5.23（Stein 引理与 $d\ge 3$ James–Stein 严格占优定理）
> 设 $X\sim\mathcal{N}(\theta, \sigma^2 I_d)$（$\sigma>0$ 已知）。
>
> 1. **Stein 引理**：若 $g:{\mathbb{R}}^d\to{\mathbb{R}}^d$ 几乎处处可微、在各坐标上绝对连续且 $\mathbb{E}[\|\nabla g(X)\|_F]<\infty$、边界增长满足 $\lim_{|x_j|\to\infty}g_j(x)p_\theta(x)=0$，则
>
> $$
> \mathbb{E}_\theta\bigl[(X - \theta)^T g(X)\bigr] = \sigma^2\,\mathbb{E}_\theta\bigl[\operatorname{div} g(X)\bigr]. \tag{5.24}
> $$
> 2. **James–Stein 严格占优**：当 $d\ge 3$ 时，定义 **James–Stein 收缩估计量**
>
> $$
> \widehat\theta_{\mathrm{JS}}(X) \coloneqq \left(1 - \frac{(d-2)\sigma^2}{\|X\|_2^2}\right) X. \tag{5.25}
> $$
>
>   则对*所有*参数 $\theta\in{\mathbb{R}}^d$，其总平方风险满足精确恒等式
>
> $$
> \mathbb{E}_\theta\bigl\|\widehat\theta_{\mathrm{JS}}(X) - \theta\bigr\|_2^2
>     = d\sigma^2 - (d-2)^2\sigma^4\,\mathbb{E}_\theta\!\left[\frac{1}{\|X\|_2^2}\right]
>     < d\sigma^2
>     = \mathbb{E}_\theta\|X - \theta\|_2^2. \tag{5.26}
> $$
>
>   因此，当 $d\ge 3$ 时，极大似然估计 $\widehat\theta_{\mathrm{MLE}}=X$ 在平方损失下**不可容许**（inadmissible）。

**证明.** (1) 固定除第 $j$ 维外的其余坐标 $x_{-j}$，记一维高斯密度 $\phi_j(x_j) \coloneqq (2\pi\sigma^2)^{-1/2}\exp\bigl(-\frac{(x_j-\theta_j)^2}{2\sigma^2}\bigr)$，它满足关键微分恒等式 $(x_j-\theta_j)\phi_j(x_j) = -\sigma^2 \phi_j'(x_j)$。对第 $j$ 维作分部积分：

$$
\int_{-\infty}^{+\infty} (x_j-\theta_j) g_j(x)\phi_j(x_j)\,\mathrm{d} x_j
  = -\sigma^2 \Bigl[g_j(x)\phi_j(x_j)\Bigr]_{-\infty}^{+\infty} + \sigma^2\int_{-\infty}^{+\infty}\frac{\partial g_j}{\partial x_j}(x)\phi_j(x_j)\,\mathrm{d} x_j.
$$

边界项为 $0$，对其余坐标取期望并对 $j=1,\dots,d$ 求和，即证 (5.24)。

(2) 写 $\widehat\theta_c(X) \coloneqq X + g_c(X)$，其中 $g_c(x) \coloneqq -\frac{c\sigma^2}{\|x\|_2^2}x$（常数 $c>0$）。直接展开平方风险差：

$$
\begin{aligned}
\mathbb{E}_\theta\bigl\|\widehat\theta_c(X)-\theta\bigr\|_2^2 - \mathbb{E}_\theta\|X-\theta\|_2^2
  &= \mathbb{E}_\theta\|g_c(X)\|_2^2 + 2\,\mathbb{E}_\theta\bigl[(X-\theta)^T g_c(X)\bigr].
\end{aligned}
$$

在 ${\mathbb{R}}^d\setminus\{0\}$ 上计算散度：由 $\partial_j\bigl(\frac{x_j}{\|x\|_2^2}\bigr) = \frac{1}{\|x\|_2^2} - \frac{2x_j^2}{\|x\|_2^4}$，对 $j=1,\dots,d$ 求和得

$$
\operatorname{div} g_c(x) = -c\sigma^2\left(\frac{d}{\|x\|_2^2} - \frac{2\|x\|_2^2}{\|x\|_2^4}\right) = -\frac{c(d-2)\sigma^2}{\|x\|_2^2}.
$$

因为 $d\ge 3$，极坐标体积元 $r^{d-1}\mathrm{d} r$ 使得 $\int_{\|x\|\le 1} \frac{1}{\|x\|_2^2}\,\mathrm{d} x \propto \int_0^1 r^{d-3}\,\mathrm{d} r < \infty$，故 $\mathbb{E}_\theta[\|X\|_2^{-2}] < \infty$ 有限。对原点挖去半径 $\varepsilon>0$ 的小球 $B_\varepsilon(0)$，在 ${\mathbb{R}}^d\setminus B_\varepsilon(0)$ 上应用散度定理得边界积分

$$
\left|\int_{\partial B_\varepsilon(0)} g_c(x)\cdot n(x)\, p_\theta(x)\,\mathrm{d} S\right|
  \le \frac{c\sigma^2}{\varepsilon} \cdot \max p_\theta \cdot \mathrm{Area}(\partial B_\varepsilon(0))
  = O(\varepsilon^{d-2}) \xrightarrow{\varepsilon\downarrow 0} 0
$$

（恰在 $d\ge 3$ 时 $\varepsilon^{d-2}\to 0$ 成立）。由此 Stein 恒等式对 $g_c$ 严格成立，代入风险差并利用 $\|g_c(X)\|_2^2 = \frac{c^2\sigma^4}{\|X\|_2^2}$ 得

$$
\mathbb{E}_\theta\|\widehat\theta_c(X)-\theta\|_2^2 - d\sigma^2
  = \bigl(c^2 - 2c(d-2)\bigr)\sigma^4\,\mathbb{E}_\theta\!\left[\frac{1}{\|X\|_2^2}\right].
$$

二次函数 $c^2 - 2c(d-2)$ 在 $c = d-2 > 0$ 处达到唯一最小值 $-(d-2)^2 < 0$，且 $\mathbb{E}_\theta[\|X\|_2^{-2}] > 0$ 对一切 $\theta\in{\mathbb{R}}^d$ 严格为正，立得 (5.26)。 $\blacksquare$

#### 例 5.24（正部 James–Stein 改进与互相关性 RE 下界）

(1) **正部收缩与维数临界点**：当 $d=1$ 或 $d=2$ 时，$d-2\le 0$ 使上式退化，样本均值实际上是可容许的；当 $d\ge 3$ 时，注意到在 $\|X\|_2^2 < (d-2)\sigma^2$ 的小球内，式 (5.25) 会把观测向量反向拉过原点。将收缩因子截断为非负即得**正部 James–Stein 估计** $\widehat\theta_{\mathrm{JS}+}(X) \coloneqq \bigl(1 - \frac{(d-2)\sigma^2}{\|X\|_2^2}\bigr)_+ X$，其在全部 $\theta\in{\mathbb{R}}^d$ 上比 $\widehat\theta_{\mathrm{JS}}$ 具有更低的风险；在 $\theta=0$ 处，由 $\mathbb{E}[\chi_d^{-2}]=\frac{1}{d-2}$ 可知 $\widehat\theta_{\mathrm{JS}}$ 风险从 $d\sigma^2$ 降至 $2\sigma^2$（风险降低比例为 $\frac{d-2}{d}$）。
(2) **从列互相关性验证 RE 常数**：设设计阵 $X$ 各列满足 $\frac{1}{n}\|X_{\cdot j}\|_2^2 = 1$ 且不同列最大互相关性 $\mu \coloneqq \max_{j\neq k}\frac{1}{n}|X_{\cdot j}^T X_{\cdot k}|$。对任意 $v\in\mathcal{C}(S,3)$，有 $\|v\|_1 \le 4\|v_S\|_1 \le 4\sqrt{s}\|v\|_2$，展开二次型得

$$
\frac{1}{n}\|Xv\|_2^2
  \ge \|v\|_2^2 - \mu\sum_{j\neq k}|v_j||v_k|
  = (1+\mu)\|v\|_2^2 - \mu\|v\|_1^2
  \ge \bigl(1 - (16s - 1)\mu\bigr)\|v\|_2^2.
$$

只要 $\mu < \frac{1}{16s-1}$，即可显式取 $\kappa^2 = 1 - (16s-1)\mu > 0$。

### 5.3.2 因果推断统一框架：结构因果模型、潜在结果与去偏机器学习

以上统计推断均围绕观测分布 $P(Y\mid X)$ 展开，但“相关性不等同于因果性”：预测在自然观测 $X=x$ 下 $Y$ 的条件均值，与主动施加外部干预将变量强制设为 $X=x$ 后 $Y$ 的分布截然不同。现代因果推断由 **Pearl 结构因果模型（SCM）**与 **Rubin 潜在结果框架**两大支柱构成，两者在数学上完全相容并共同支撑起高维去偏机器学习。

> [!NOTE] 定义 5.25（Pearl 结构因果模型、干预与 $d$-分离）
> 1. **结构因果模型**（Structural Causal Model, SCM）：四元组 $\mathcal{M} = (U, V, F, P(U))$，其中 $U$ 为外生隐变量，内生变量 $V = (V_1,\dots,V_m)$ 按有向无环图（因果 DAG）$G=(V,E)$ 的拓扑序由确定性结构方程生成：$V_i = f_i(\mathrm{pa}_i, U_i)$。当外生噪声 $U_i$ 相互独立（Markovian 模型）时，联合分布分解为 $p(v) = \prod_{i=1}^m p(v_i\mid \mathrm{pa}_i)$。
> 2. **$do$-干预与截断因子分解**：在上述 Markovian 模型中，施加干预 $\mathrm{do}(X=x)$（$X\subseteq V$）对应将 $X$ 的结构方程替换为常数 $X \coloneqq x$、删去 $G$ 中所有指向 $X$ 的入边得到截断图 $G_{\overline{X}}$。在离散情形下，干预分布为
>
> $$
> p\bigl(v \mid \mathrm{do}(X=x)\bigr)
>     = \begin{cases}
>       \displaystyle \prod_{V_i\notin X} p(v_i \mid \mathrm{pa}_i), & v_X = x, \\
>       0, & v_X \neq x.
>     \end{cases} \tag{5.27}
> $$
> 3. **$d$-分离**（$d$-separation）：设 $\pi$ 是 $G$ 中连接节点 $a,b$ 的一条无向路径，$Z\subseteq V\setminus\{a,b\}$。称路径 $\pi$ 被 $Z$ **阻断**（blocked），若 $\pi$ 上存在节点 $w$ 满足以下两者之一：(a) $w$ 为非对撞点（链 $u\to w\to v$ 或分叉 $u\leftarrow w\to v$）且 $w\in Z$；(b) $w$ 为**对撞点**（collider，$u\to w\leftarrow v$），且 $w$ 本身及其全部后代节点均不属于 $Z$。若 $A,B$ 间所有路径均被 $Z$ 阻断，称 $Z$ 在 $G$ 中 $d$-分离 $A$ 与 $B$，记作 $(A\perp B\mid Z)_G$；当联合分布按图 $G$ 分解时，它蕴含条件独立性 $A\perp B\mid Z$。

借助 $d$-分离与图截断操作（记 $G_{\overline{X}}$ 为删去指向 $X$ 的所有入边之图，$G_{\underline{X}}$ 为删去自 $X$ 出发的所有出边之图），Pearl 建立了从纯观测数据识别干预分布的完备公理体系。

> [!IMPORTANT] 定理 5.26（后门准则、前门准则与 $do$-演算三条规则）
> 设因果图 $G$ 包含相关潜在共同原因，分布按该图分解，且下列调整公式涉及的条件概率在所需取值上均满足正性要求。记 $Z(W)$ 为 $Z$ 中在 $G_{\overline{X}}$ 里不是 $W$ 任意节点祖先的子集。
>
> 1. **$do$-演算三条规则**（对任意互不相交子集 $X,Y,Z,W\subseteq V$）：
>
> - **规则 1（观测插入/删除）**：若 $(Y\perp Z\mid X,W)_{G_{\overline{X}}}$，则 $p(y\mid\mathrm{do}(x),z,w) = p(y\mid\mathrm{do}(x),w)$；
> - **规则 2（干预与观测互换）**：若 $(Y\perp Z\mid X,W)_{G_{\overline{X}\underline{Z}}}$，则 $p(y\mid\mathrm{do}(x),\mathrm{do}(z),w) = p(y\mid\mathrm{do}(x),z,w)$；
> - **规则 3（干预插入/删除）**：若 $(Y\perp Z\mid X,W)_{G_{\overline{X}\overline{Z(W)}}}$，则 $p(y\mid\mathrm{do}(x),\mathrm{do}(z),w) = p(y\mid\mathrm{do}(x),w)$。
> 2. **后门准则与调整公式**（Backdoor Criterion）：若变量集 $Z$ 不含 $X$ 的任何后代，且阻断了 $X$ 与 $Y$ 间所有含指向 $X$ 箭头的路径（后门路径），则因果效应可由观测分布识别：
>
> $$
> p\bigl(y\mid\mathrm{do}(x)\bigr) = \sum_z p(y\mid x, z)\, p(z). \tag{5.28}
> $$
> 3. **前门准则与调整公式**（Frontdoor Criterion）：即便 $X$ 与 $Y$ 间存在未观测混杂 $U$，若中介变量集 $M$ 拦截了所有 $X\to\cdots\to Y$ 的有向路径、$X$ 到 $M$ 无未阻断后门路径且 $X$ 阻断了 $M$ 到 $Y$ 的全部后门路径，则
>
> $$
> p\bigl(y\mid\mathrm{do}(x)\bigr) = \sum_m p(m\mid x)\sum_{x'} p(y\mid m, x')\, p(x'). \tag{5.29}
> $$

**由 $do$-演算导出后门与前门调整公式.** (2) 由全概率公式 $p(y\mid\mathrm{do}(x)) = \sum_z p(y\mid\mathrm{do}(x),z)p(z\mid\mathrm{do}(x))$。因 $Z$ 不含 $X$ 的后代，$(Z\perp X)_{G_{\overline{X}}}$，由规则 3 得 $p(z\mid\mathrm{do}(x))=p(z)$；又因 $Z$ 阻断 $X,Y$ 间全部后门路径，删去 $X$ 出边后 $(Y\perp X\mid Z)_{G_{\underline{X}}}$，由规则 2 得 $p(y\mid\mathrm{do}(x),z)=p(y\mid x,z)$，即证 (5.28)。
(3) 类似地，$p(y\mid\mathrm{do}(x)) = \sum_m p(m\mid\mathrm{do}(x)) p(y\mid\mathrm{do}(x), m)$。由规则 2 得 $p(m\mid\mathrm{do}(x))=p(m\mid x)$ 及 $p(y\mid\mathrm{do}(x),m)=p(y\mid\mathrm{do}(x),\mathrm{do}(m))$；因 $M$ 拦截所有 $X\to Y$ 有向路，由规则 3 消去 $\mathrm{do}(x)$ 得 $p(y\mid\mathrm{do}(m))$；最后以 $X$ 为 $M\to Y$ 的后门调整集套用 (5.28) 即得 $p(y\mid\mathrm{do}(m)) = \sum_{x'}p(y\mid m,x')p(x')$，证得 (5.29)。 $\blacksquare$

在随机对照试验与观测研究统计推断中，**Rubin 潜在结果框架**（Neyman–Rubin Potential Outcomes）直接将反事实结果定义为随机变量，与 SCM 精确对应（$Y(a) \equiv Y_{\mathrm{do}(A=a)}$）。

> [!NOTE] 定义 5.27（潜在结果、SUTVA、可忽略性与倾向得分）
> 设每个个体对应二元处理 $A\in\{0,1\}$、协变量 $X\in{\mathbb{R}}^p$ 及一对潜在结果 $(Y(0), Y(1))$，目标因果量为**平均处理效应**（ATE）$\tau \coloneqq \mathbb{E}[Y(1) - Y(0)]$。建立如下三项核心识别假设：
>
> 1. **稳定个体处理值假设**（SUTVA）：个体间无干扰且处理版本唯一，故观测结果满足一致性 $Y = A Y(1) + (1-A) Y(0) = Y(A)$；
> 2. **条件可忽略性**（无未观测混杂，ignorability）：$(Y(0), Y(1)) \perp A \mid X$；
> 3. **重叠性 / 正性**（positivity）：定义**倾向得分**（propensity score）$e(x) \coloneqq {\mathbb{P}}(A=1\mid X=x)$，存在常数 $\eta > 0$ 使 $\eta \le e(X) \le 1-\eta$ 几乎必然成立。

在观测数据中当协变量 $X$ 维数较高时，直接按 $X$ 分层调整面临维数灾难。Rosenbaum–Rubin 定理指出，一维标量倾向得分 $e(X)$ 足以平衡全部混杂协变量；而将结果回归模型与逆概率加权结合，便得到具有二阶偏差抵消性质的双重稳健估计量。

> [!IMPORTANT] 定理 5.28（Rosenbaum–Rubin 倾向得分定理与双重稳健 AIPW 估计）
> 在定义 5.27 的三项假设下，记真实条件结果回归函数 $\mu_a(x) \coloneqq \mathbb{E}[Y\mid A=a, X=x]$（$a\in\{0,1\}$），观测样本 $W_i=(X_i,A_i,Y_i)\stackrel{\mathrm{i.i.d.}}{\sim} P$。
>
> 1. **倾向得分平衡与降维识别**：条件独立性 $(Y(0),Y(1))\perp A\mid X$ 严格蕴含 $(Y(0),Y(1))\perp A\mid e(X)$。由此 $\tau$ 可经一维倾向得分或**逆概率加权（IPW）**识别：
>
> $$
> \tau
>     = \mathbb{E}\!\left[\frac{A Y}{e(X)} - \frac{(1-A)Y}{1-e(X)}\right].
> $$
> 2. **增广逆概率加权（AIPW）与双重稳健性**：对任意确定性或独立于观测 $W$ 的候选干扰函数 $\widetilde\mu = (\widetilde\mu_0,\widetilde\mu_1)$ 与有界远离 $0$ 和 $1$ 的倾向得分候选函数 $\widetilde e$，定义 AIPW 影响得分：
>
> $$
> \begin{aligned}
>     \psi_{\mathrm{AIPW}}(W;\widetilde\mu,\widetilde e)
>     &\coloneqq \widetilde\mu_1(X) - \widetilde\mu_0(X) \\
>     &\quad + \frac{A\bigl(Y - \widetilde\mu_1(X)\bigr)}{\widetilde e(X)}
>       - \frac{(1-A)\bigl(Y - \widetilde\mu_0(X)\bigr)}{1 - \widetilde e(X)}.
>   \end{aligned} \tag{5.30}
> $$
>
>   其期望偏差满足精确的**乘积误差恒等式**：
>
> $$
> \begin{aligned}
>     \mathbb{E}\bigl[\psi_{\mathrm{AIPW}}(W;\widetilde\mu,\widetilde e)\bigr] - \tau
>     &= \mathbb{E}\!\left[\frac{\widetilde e(X) - e(X)}{\widetilde e(X)}\bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr)\right] \\
>     &\quad + \mathbb{E}\!\left[\frac{\widetilde e(X) - e(X)}{1 - \widetilde e(X)}\bigl(\widetilde\mu_0(X) - \mu_0(X)\bigr)\right].
>   \end{aligned} \tag{5.31}
> $$
>
>   因此，对固定或由独立辅助样本拟合的干扰函数，只要 $\widetilde\mu = \mu$ 或 $\widetilde e = e$ 二者之一精确成立，式 (5.31) 右端的期望偏差即严格为零。实际推断中若直接在同一份样本上同时拟合与评估 $(\widehat\mu,\widehat e)$，干扰估计与样本 $(A_i,Y_i)$ 的相关性一般会破坏有限样本严格无偏性，高度过拟合甚至插值的 $\widehat\mu$ 还会令残差修正项退化为零而破坏一致性；采用样本分裂或命题 5.29(2) 中的 $K$-折交叉拟合，以第 $k$ 折外训练的干扰估计 $(\widehat\mu^{(-k)},\widehat e^{(-k)})$ 构造 $\widehat\tau_{\mathrm{AIPW}} \coloneqq \frac{1}{n}\sum_{k=1}^K \sum_{i\in I_k} \psi_{\mathrm{AIPW}}(W_i;\widehat\mu^{(-k)},\widehat e^{(-k)})$，在 $K$ 固定、各折大小同阶、$\mathbb{E}[Y^2]<\infty$ 且拟合倾向得分一致远离 $0,1$ 时，只要两干扰估计均在 $L^2$ 中依概率收敛且至少其一的极限为真值，$\widehat\tau_{\mathrm{AIPW}}$ 即保持一致性，这称为**双重稳健性**（double robustness）；当两者均一致且误差乘积满足 $\|\widehat\mu-\mu\|_{L^2}\|\widehat e-e\|_{L^2}=o_{{\mathbb{P}}}(n^{-1/2})$ 时，它进一步达到半参数有效方差下界。

**证明.** (1) 利用塔性质与可忽略性直接计算条件处理概率：

$$
\begin{aligned}
{\mathbb{P}}\bigl(A=1\mid Y(0),Y(1),e(X)\bigr)
  &= \mathbb{E}\bigl[{\mathbb{P}}(A=1\mid Y(0),Y(1),X)\mid Y(0),Y(1),e(X)\bigr] \\
  &= \mathbb{E}\bigl[{\mathbb{P}}(A=1\mid X)\mid Y(0),Y(1),e(X)\bigr] \\
  &= \mathbb{E}\bigl[e(X)\mid Y(0),Y(1),e(X)\bigr] = e(X),
\end{aligned}
$$

同理 ${\mathbb{P}}(A=1\mid e(X)) = e(X)$，故 $(Y(0),Y(1))\perp A\mid e(X)$。再由一致性和可忽略性，$\mathbb{E}[\frac{A Y}{e(X)}] = \mathbb{E}\bigl[\frac{1}{e(X)}\mathbb{E}[A Y(1)\mid X]\bigr] = \mathbb{E}\bigl[\frac{e(X)\mathbb{E}[Y(1)\mid X]}{e(X)}\bigr] = \mathbb{E}[Y(1)]$，对 $a=0$ 同理即证 IPW 识别式。

(2) 由 (1) 知 $\tau = \mathbb{E}[\mu_1(X)-\mu_0(X)]$。对处理组（$a=1$）项先关于 $X$ 取条件期望，利用 $\mathbb{E}[A Y\mid X] = e(X)\mu_1(X)$ 与 $\mathbb{E}[A\mid X]=e(X)$：

$$
\begin{aligned}
\mathbb{E}\!\left[\widetilde\mu_1(X) + \frac{A(Y-\widetilde\mu_1(X))}{\widetilde e(X)} - \mu_1(X)\right]
  &= \mathbb{E}\!\left[\bigl(\widetilde\mu_1(X)-\mu_1(X)\bigr)\!\left(1 - \frac{e(X)}{\widetilde e(X)}\right)\right] \\
  &= \mathbb{E}\!\left[\frac{\widetilde e(X) - e(X)}{\widetilde e(X)}\bigl(\widetilde\mu_1(X)-\mu_1(X)\bigr)\right].
\end{aligned}
$$

对称地，对对照组（$a=0$）减去项计算得

$$
\begin{aligned}
&-\mathbb{E}\!\left[\widetilde\mu_0(X) + \frac{(1-A)(Y-\widetilde\mu_0(X))}{1-\widetilde e(X)} - \mu_0(X)\right] \\
  &\qquad = -\mathbb{E}\!\left[\frac{e(X)-\widetilde e(X)}{1-\widetilde e(X)}\bigl(\widetilde\mu_0(X)-\mu_0(X)\bigr)\right],
\end{aligned}
$$

合并两项即证乘积恒等式 (5.31)。 $\blacksquare$

当存在未观测混杂（可忽略性失效）时，可考虑借助**工具变量**（IV）；而当混杂协变量高维非线性、必须用机器学习拟合 $(\widehat\mu,\widehat e)$ 时，如何消除正则化偏差并恢复经典 $\sqrt{n}$-渐近正态推断？答案正是基于 Neyman 正交性的**双重/去偏机器学习**（DML）。

> [!IMPORTANT] 命题 5.29（工具变量（IV）与去偏机器学习（DML））
> 1. **工具变量识别**（Instrumental Variables, IV）：设存在未观测混杂 $\varepsilon$ 使线性结构方程 $Y = \tau A + \varepsilon$ 满足 $\operatorname{Cov}(A,\varepsilon)\neq 0$（OLS 有偏）。若随机变量 $Z$ 满足**相关性**（$\operatorname{Cov}(Z,A)\neq 0$）与**正交条件**（$\operatorname{Cov}(Z,\varepsilon)=0$），则因果效应可由 Wald / IV 比值精确识别：
>
> $$
> \tau = \frac{\operatorname{Cov}(Z, Y)}{\operatorname{Cov}(Z, A)}.
> $$
>
>   在二元工具变量与二元处理的非参数模型中，设 $0<{\mathbb{P}}(Z=1)<1$，$Z$ 独立于全部潜在处理和结果，满足排他限制与一致性 $A=A(Z),\, Y=Y(A)$，且 $A(1)\ge A(0)$、${\mathbb{P}}(A(1)>A(0))>0$。此时Wald 比值 $\frac{\mathbb{E}[Y\mid Z=1]-\mathbb{E}[Y\mid Z=0]}{\mathbb{E}[A\mid Z=1]-\mathbb{E}[A\mid Z=0]}$ 精确识别依从者的**局部平均处理效应**（LATE）；在多元线性情形中，用第一阶段投影 $\widehat A = P_Z A$ 替换 $A$ 即得**两阶段最小二乘**（2SLS）估计 $\widehat\tau_{\mathrm{2SLS}} = (A^T P_Z A)^{-1} A^T P_Z Y$。
> 2. **去偏机器学习**（Double/Debiased Machine Learning, DML）：设目标参数 $\tau_0$ 由零均值矩方程 $\mathbb{E}[\psi(W;\tau_0,\eta_0)] = 0$ 确定，其中 $\eta_0$ 为高维或非参数干扰函数。典型例子包括两类：一是在满足 $\mathbb{E}[\varepsilon\mid X,A]=0$ 的部分线性模型 $Y = \tau_0 A + g_0(X) + \varepsilon$ 中，取 $\ell_0(x)=\mathbb{E}[Y\mid X=x]$ 与 $m_0(x)=\mathbb{E}[A\mid X=x]$ 构成 Robinson 消去得分 $\psi(W;\tau,(\ell,m)) \coloneqq \bigl(Y - \ell(X) - \tau(A - m(X))\bigr)(A - m(X))$；二是将式 (5.30) 中心化得到的零均值 AIPW 得分 $\psi(W;\tau,(\mu,e)) \coloneqq \psi_{\mathrm{AIPW}}(W;\mu,e) - \tau$。若得分满足 **Neyman 正交性**，即一阶 Gateaux 导数为零：
>
> $$
> \left.\partial_r \mathbb{E}\bigl[\psi\bigl(W;\,\tau_0,\, \eta_0 + r(\eta - \eta_0)\bigr)\bigr]\right|_{r=0} = 0, \tag{5.32}
> $$
>
>   并采用 $K$-折**交叉拟合**（cross-fitting），在第 $k$ 折外训练机器学习干扰估计 $\widehat\eta^{(-k)}$ 并在第 $k$ 折上评估得分以消除过拟合相关性，则由 (5.32)，干扰估计误差的一阶项精确消去，仅余关于干扰误差的*二阶*余项：具体而言，中心化 AIPW 得分的期望余项为式 (5.31) 给出的交叉乘积 $O\bigl(\|\widehat\mu-\mu\|_{L^2}\|\widehat e-e\|_{L^2}\bigr)$，而 Robinson 得分直接展开得 $\mathbb{E}[\psi(W;\tau_0,(\ell,m))] = \mathbb{E}[(\ell-\ell_0)(m-m_0)] - \tau_0\mathbb{E}[(m-m_0)^2]$，除交叉乘积项外还包含处理回归误差的平方项 $-\tau_0\|m-m_0\|_{L^2}^2$。只要两个机器学习干扰估计量的 $L^2$ 收敛速率均达到较慢的 $o_{{\mathbb{P}}}(n^{-1/4})$，上述全部二阶余项均为 $o_{{\mathbb{P}}}(n^{-1/2})$，这控制了偏差。若样本独立同分布、折数固定且各折大小同阶，真得分方差有限，拟合得分在 $\tau_0$ 处依概率 $L^2$ 收敛至真得分，且样本矩对 $\tau$ 的导数依概率收敛至非零常数，则交叉拟合使中心化的得分误差均值也为 $o_{{\mathbb{P}}}(n^{-1/2})$。对上述两种线性矩方程，由中心极限定理即得 DML 估计量的 $\sqrt n$-一致性与渐近正态性。

### 5.3.3 应用统计建模桥梁：时间序列、生存分析、贝叶斯渐近、稳健统计与极值理论

现实观测数据往往突破独立同分布、完全观测、轻尾或有限维参数假设：时间与空间相关、右删失事件时间、无限维贝叶斯先验、重尾异常值以及极端最大值分别对应五个核心统计分支。本小节以紧凑的定理结构建立通往这些分支的数学桥梁。

> [!IMPORTANT] 命题 5.30（时间序列谱分析与空间统计 Kriging）
> 1. **弱平稳 ARMA、Yule–Walker 方程与 Whittle 谱似然**：实时间序列 $\{X_t\}_{t\in{\mathbb{Z}}}$ 称为**弱平稳**（weakly stationary）的，若 $\mathbb{E}[X_t]\equiv\mu$ 且自协方差 $\gamma(h)\coloneqq\operatorname{Cov}(X_{t+h},X_t)$ 仅依赖滞后 $h$。自回归滑动平均过程 $\mathrm{ARMA}(p,q)$ 定义为 $\phi(B)X_t = \theta(B)\varepsilon_t$（$B X_t \coloneqq X_{t-1}$ 为滞后算子，$\varepsilon_t\sim\mathrm{WN}(0,\sigma^2)$）；当特征多项式 $\phi(z)=1-\sum_{j=1}^p\phi_j z^j$ 的根全在复单位圆外时，过程存在因果平稳解。对纯 $\mathrm{AR}(p)$ 过程，两端乘 $X_{t-k}$（$k=1,\dots,p$）取期望立得 Toeplitz 线性系统——**Yule–Walker 方程** $\Gamma_p \phi = \gamma_p$（$(\Gamma_p)_{jk} = \gamma(j-k)$，$(\gamma_p)_k = \gamma(k)$）。由 Herglotz 定理，若 $\sum_h|\gamma(h)|<\infty$，过程具非负**谱密度** $f(\omega) \coloneqq \frac{1}{2\pi}\sum_{h\in{\mathbb{Z}}}\gamma(h)e^{-\mathrm{i}h\omega}$（$\omega\in[-\pi,\pi]$）；借助周期图 $I_n(\omega_j) \coloneqq \frac{1}{2\pi n}\bigl|\sum_{t=1}^n X_t e^{-\mathrm{i}t\omega_j}\bigr|^2$（Fourier 频率 $\omega_j = 2\pi j/n$），高斯对数似然在频域渐近对角化为 **Whittle 近似对数似然** $-\frac{1}{2}\sum_j \bigl[\log f_\theta(\omega_j) + \frac{I_n(\omega_j)}{f_\theta(\omega_j)}\bigr]$，将 $O(n^3)$ 协方差求逆降为 $O(n\log n)$ FFT 复杂度。
> 2. **空间统计与 Kriging 最优线性无偏预测**：设空间随机场 $\{Z(s) : s\in D\subseteq{\mathbb{R}}^d\}$ 具有常均值 $\mu$ 与半变异函数 $\gamma_Z(h) \coloneqq \frac{1}{2}\mathbb{E}[(Z(s+h)-Z(s))^2]$（平稳时满足 $\gamma_Z(h)=k(0)-k(h)$，$k$ 为正定协方差核）。给定观测 $Z = (Z(s_1),\dots,Z(s_n))^T$ 与协方差阵 $K_{ij}=k(s_i,s_j)$、向量 $k_0 = (k(s_0,s_1),\dots,k(s_0,s_n))^T$，在新位置 $s_0$ 处使均方预测误差最小的仿射预测器，即**简单 Kriging 预测器**（已知 $\mu$）为 $\widehat{Z}_{\mathrm{SK}}(s_0) = \mu + k_0^T K^{-1}(Z - \mu\mathbf{1})$；当 $\mu$ 未知而施加无偏约束 $\sum_i w_i = 1$ 时即得**普通 Kriging**（BLUP）。在相同协方差核的高斯模型中，已知均值时后验预测均值为简单 Kriging，对未知常均值取平坦先验时对应普通 Kriging。

> [!IMPORTANT] 命题 5.31（生存分析：Kaplan–Meier 估计与 Cox 比例风险部分似然）
> 设真实事件时间 $T_i^* > 0$（生存函数 $S(t)\coloneqq{\mathbb{P}}(T^* > t)$，风险函数 $\lambda(t)\coloneqq -\frac{\mathrm{d}}{\mathrm{d} t}\log S(t)$）受独立右删失时间 $C_i$ 截断，仅观测到 $(T_i, \Delta_i)$，其中 $T_i \coloneqq \min(T_i^*, C_i)$、指示变量 $\Delta_i \coloneqq \mathbf{1}\{T_i^* \le C_i\}$。记风险集 $\mathcal{R}(t) \coloneqq \{i : T_i \ge t\}$。
>
> 1. **Kaplan–Meier 乘积极限估计**：设互异观测事件时刻为 $t_1 < t_2 < \cdots < t_m$，在 $t_j$ 时刻处于风险集的个体数为 $n_j \coloneqq |\mathcal{R}(t_j)|$，发生事件的个体数为 $d_j$。独立右删失下的非参数极大似然估计由条件生存概率连乘给出：
>
> $$
> \widehat{S}_{\mathrm{KM}}(t) \coloneqq \prod_{j : t_j \le t}\left(1 - \frac{d_j}{n_j}\right),
> $$
>
>   其渐近方差由 Greenwood 公式 $\widehat{\operatorname{Var}}(\widehat{S}_{\mathrm{KM}}(t)) = \widehat{S}_{\mathrm{KM}}(t)^2 \sum_{t_j\le t}\frac{d_j}{n_j(n_j-d_j)}$ 估计。
> 2. **Cox 比例风险模型与部分似然**：给定协变量 $x_i\in{\mathbb{R}}^p$，假设条件风险函数按乘积分解为 $\lambda(t\mid x_i) = \lambda_0(t)\exp(\beta^T x_i)$，其中非参数基准风险 $\lambda_0(t) > 0$ 完全未知。若个体独立、给定协变量后删失独立且无并列事件时刻，则在 $T_i$（$\Delta_i=1$），风险集 $\mathcal{R}(T_i)$ 中恰由个体 $i$ 发生事件的条件概率精确消去无限维干扰函数 $\lambda_0(T_i)$，连乘即得 **Cox 部分似然**：
>
> $$
> L_{\mathrm{part}}(\beta)
>     \coloneqq \prod_{i : \Delta_i = 1} \frac{\exp(\beta^T x_i)}{\sum_{j\in\mathcal{R}(T_i)} \exp(\beta^T x_j)}.
> $$
>
>   在有效信息非奇异等正则条件下，极大化 $\log L_{\mathrm{part}}(\beta)$ 所得估计 $\widehat\beta$ 仍满足半参数 $\sqrt{n}$-渐近正态性与有效性。

> [!IMPORTANT] 定理 5.32（贝叶斯渐近（Bernstein–von Mises）与 Dirichlet 过程非参数先验）
> 1. **Bernstein–von Mises 定理**：在满足正则局部渐近正态（LAN）条件与一致检验存在性的参数模型 $\{P_\theta : \theta\in\Theta\subseteq{\mathbb{R}}^d\}$ 中，设先验密度 $\pi(\theta)$ 在真值 $\theta_0$ 的邻域内连续且严格正（$\pi(\theta_0) > 0$），记后验分布为 $\Pi_n(\cdot\mid X_{1:n})$，并设极大似然估计 $\widehat\theta_n$ 渐近有效。则当 $n\to\infty$ 时，后验分布与以 $\widehat\theta_n$ 为中心、$(n I(\theta_0))^{-1}$ 为协方差的高斯分布在总变差距离下依概率趋零：
>
> $$
> \Bigl\|\Pi_n(\cdot \mid X_{1:n}) - \mathcal{N}\bigl(\widehat\theta_n,\, (n I(\theta_0))^{-1}\bigr)\Bigr\|_{\mathrm{TV}} \xrightarrow{{\mathbb{P}}_{\theta_0}} 0. \tag{5.33}
> $$
>
>   该定理揭示了频率派与贝叶斯派在大样本正则模型下的渐近融合：随着样本量增大，先验影响被数据淹没，按极限正态分布构造的椭球与一维等尾分位数区间等 $1-\alpha$ 贝叶斯可信集渐近具有精确的 $1-\alpha$ 频率覆盖率。
> 2. **Dirichlet 过程（DP）及其折棍构造**：给定集中度参数 $\alpha > 0$ 与基概率测度 $G_0$，称随机概率测度 $G\sim\mathrm{DP}(\alpha, G_0)$ 为 **Dirichlet 过程**，若对样本空间的任意有限可测划分 $(A_1,\dots,A_k)$ 均有 $(G(A_1),\dots,G(A_k))\sim\mathrm{Dir}(\alpha G_0(A_1),\dots,\alpha G_0(A_k))$。由 Sethuraman **折棍表示**（stick-breaking representation），$G$ 几乎必然是离散随机测度：
>
> $$
> \begin{aligned}
> G &= \sum_{k=1}^\infty w_k\,\delta_{\theta_k},
>     \qquad
>     w_k \coloneqq v_k \prod_{j=1}^{k-1}(1 - v_j), \\
>     v_k &\stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Beta}(1,\alpha),
>     \qquad
>     \theta_k \stackrel{\mathrm{i.i.d.}}{\sim} G_0.
> \end{aligned}
> $$
>
>   而且 DP 具有精确非参数共轭性：若 $X_1,\dots,X_n\mid G \stackrel{\mathrm{i.i.d.}}{\sim} G$，则后验仍为 Dirichlet 过程 $G\mid X_{1:n} \sim \mathrm{DP}\bigl(\alpha + n,\, \frac{\alpha G_0 + \sum_{i=1}^n \delta_{X_i}}{\alpha + n}\bigr)$（边际抽样过程对应中国餐馆过程聚簇机制，用于无须预设簇数的贝叶斯非参数混合模型）。

> [!IMPORTANT] 定理 5.33（稳健统计、均值中位数（MoM）与 Fisher–Tippett–Gnedenko 极值定理）
> 1. **Huber M-估计与崩溃点**：有限样本**崩溃点**（breakdown point）$\varepsilon^*(\widehat\theta;X)$ 定义为使估计量 $\widehat\theta$ 偏离至无穷大所需污染的最小样本比例（样本均值 $\varepsilon^*=1/n\to 0$，样本中位数 $\varepsilon^*=\lfloor (n+1)/2\rfloor/n \to 1/2$）。为兼顾高斯下的高效率与对抗异常值的稳健性，**Huber M-估计**极小化分段二次–线性损失 $\sum_{i=1}^n \rho_\delta(X_i - \theta)$（其中 $|r|\le\delta$ 时 $\rho_\delta(r)=\frac{1}{2}r^2$，$|r|>\delta$ 时 $\rho_\delta(r)=\delta(|r|-\frac{\delta}{2})$），其影响函数正比于截断得分 $\psi_\delta(r)=\mathrm{clip}(r,-\delta,\delta)$ 一致有界。
> 2. **均值中位数（Median-of-Means, MoM）重尾亚高斯界**：设 $X_1,\dots,X_n$ 独立同分布，仅假设均值 $\mu$ 与方差 $\sigma^2 < \infty$ 有限，不要求任何指数矩或亚高斯尾条件。给定失败概率 $\delta\in(0,1)$，取块数 $K \coloneqq \lceil 8\ln(1/\delta)\rceil$ 并设 $n\ge 2K$，从样本中划分出 $K$ 个互不相交且每组恰含 $m = \lfloor n/K\rfloor$ 个样本的子块，计算各组均值 $\bar{X}_1,\dots,\bar{X}_K$ 并输出其中位数 $\widehat\mu_{\mathrm{MoM}} \coloneqq \mathrm{median}(\bar{X}_1,\dots,\bar{X}_K)$。则以至少 $1-\delta$ 的概率成立亚高斯型偏差界：
>
> $$
> \bigl|\widehat\mu_{\mathrm{MoM}} - \mu\bigr|
>     \le \frac{2\sigma}{\sqrt{m}}
>     \le 2\sigma\sqrt{\frac{2\lceil 8\ln(1/\delta)\rceil}{n}}
>     = O\!\left(\sigma\sqrt{\frac{1 + \ln(1/\delta)}{n}}\right), \tag{5.34}
> $$
>
>   当 $\delta \le e^{-1/8}$ 时右侧化简为 $O\bigl(\sigma\sqrt{\frac{\ln(1/\delta)}{n}}\bigr)$。
>   在 $d$ 维重尾均值估计（$\operatorname{Cov}(X)=\Sigma$）中，将中位数推广为高维竞赛中位数（Lugosi–Mendelson 估计）即可在仅有限二阶矩下实现最优亚高斯速率 $O\bigl(\sqrt{\frac{\operatorname{Tr}\Sigma}{n}} + \sqrt{\frac{\|\Sigma\|_{\mathrm{op}}\ln(1/\delta)}{n}}\bigr)$。
> 3. **极值理论（Fisher–Tippett–Gnedenko 定理）**：设 $X_1,\dots,X_n$ 独立同分布，记样本最大值 $M_n \coloneqq \max_{1\le i\le n} X_i$。若存在归一化常数列 $a_n>0, b_n\in{\mathbb{R}}$ 使 $a_n^{-1}(M_n - b_n) \xrightarrow{d} G$（$G$ 为非退化分布），则 $G$ 在仿射位置–尺度变换下必属于**广义极值分布（GEV）**族：
>
> $$
> G_\xi(x) = \exp\!\left(-(1 + \xi x)_+^{-1/\xi}\right) \tag{5.35}
> $$
>
>   （$\xi=0$ 按极限理解为 $\exp(-e^{-x})$），按形状参数 $\xi$ 精确归为三类吸引域：**Gumbel 型**（$\xi=0$，指数/高斯轻尾）、**Fréchet 型**（$\xi>0$，Pareto/Student-$t$ 多项式重尾）与 **Weibull 型**（$\xi<0$，均匀/Beta 有界右端点）。

**(2) 的重尾均值中位数证明.** 记 $\epsilon \coloneqq 2\sigma/\sqrt{m}$。对每一独立分组 $b\in\{1,\dots,K\}$，因 $\operatorname{Var}(\bar{X}_b) = \sigma^2/m$，由 Chebyshev 不等式得 $p \coloneqq {\mathbb{P}}(|\bar{X}_b - \mu| > \epsilon) \le \frac{\sigma^2/m}{4\sigma^2/m} = \frac{1}{4}$。令独立示性变量 $B_b \coloneqq \mathbf{1}\{|\bar{X}_b-\mu| > \epsilon\}$。若中位数越界 $|\widehat\mu_{\mathrm{MoM}}-\mu| > \epsilon$，则至少有一半（$\ge K/2$）组均值越界，即 $\sum_{b=1}^K (B_b - \mathbb{E}[B_b]) \ge \frac{K}{2} - \frac{K}{4} = \frac{K}{4}$。直接套用第 4 章 Hoeffding 不等式 (4.1)（$B_b\in[0,1]$）：

$$
\begin{aligned}
{\mathbb{P}}\bigl(|\widehat\mu_{\mathrm{MoM}}-\mu| > \epsilon\bigr)
  &\le {\mathbb{P}}\!\left(\sum_{b=1}^K (B_b - \mathbb{E}[B_b]) \ge \frac{K}{4}\right) \\
  &\le \exp\!\left(-\frac{2(K/4)^2}{K}\right)
   = e^{-K/8} \le \delta.
\end{aligned}
$$

又因 $n\ge 2K$ 时 $m=\lfloor n/K\rfloor \ge \frac{n}{2K}$，即证 (5.34)。 $\blacksquare$




**表 5.1：经典参数推断、分布无关不确定性、高维与因果推断核心范式对比**


| 范式 | 核心对象与条件 | 误差 / 理论保证 | 典型局限 |
| --- | --- | --- | --- |
| 指数族 / GLM | $\nabla A(\widehat\theta)=\bar{T}_n$、UMVUE、IRLS | $\sqrt{n}$-渐近正态，$I(\theta_0)^{-1}$ | 边界无内点解；$d\gg n$ 秩亏失效 |
| 检验与置信集 | NP 引理、LRT/Wald/Score | UMP 最优；$\chi_r^2$ 渐近等价 | 依赖模型正则性与正确设定 |
| 保形与 BH | 可交换性、排序 $p$-值 | 有限样本 $1-\alpha$ 覆盖与 $\mathrm{FDR}\le q$ | 分布偏移破坏可交换性 |
| 自然梯度 | $I(\theta)^{-1}\nabla L$、$\pm 1$ 联络 | 连续梯度流重参数化协变 | 高维 $I(\theta)$ 求逆代价高 |
| Lasso / JS | $\mathrm{RE}(S,3)$、正部收缩 | $O(\sigma\sqrt{s\log d/n})$；$d\ge 3$ 占优 | 共线违背 RE；JS 依赖总风险 |
| 因果与 DML | $do$-演算、AIPW、Neyman 正交 | 双重稳健；$o(n^{-1/4})$ 干扰下 $\sqrt{n}$ | 未观测混杂需前门或有效 IV |

## 5.4 数值实验：自然梯度加速、高维 Lasso 标度律与 James–Stein 风险占优

本节用纯 Python（NumPy 与 SciPy，固定随机种子）设计三组数值实验：

1. **高斯族的两种梯度**：取非对角协方差矩阵 $\Sigma$，条件数为 $100$。在二维高斯均值族上最小化 $\mathrm{KL}(\mathcal{N}(\mu,\Sigma)\|\mathcal{N}(\mu^*,\Sigma))$，对比欧氏梯度下降与 Fisher–Rao 自然梯度的收敛步数并验证后者在单步 $\tau=1$ 下直接抵达精确解；
2. **高维 Lasso 误差标度律与锥条件验证**：用自包含坐标下降法求解 $s=5$ 稀疏高维回归（扫描 $(n,d)$ 从 $(120,200)$ 到 $(480,800)$），验证 $\ell_2$ 误差与 $\sigma\sqrt{\frac{s\log d}{n}}$ 成稳定线性标度且误差严格落入锥 $\|\Delta_{S^c}\|_1 \le 3\|\Delta_S\|_1$；
3. **$d=10$ James–Stein vs MLE 风险占优**：在 $d=10,\,\sigma=1$ 下对不同信号强度 $\|\theta\|_2\in\{0,2,5,10\}$ 各模拟 $8000$ 次，对比 MLE、James–Stein 与正部 James–Stein 的均方风险并核对式 (5.26) 的理论 Stein 风险恒等式。

### 自然梯度加速、高维 Lasso 标度验证与 James–Stein 占优实验

```python
import numpy as np

rng = np.random.default_rng(18)

# 1. 非对角病态高斯族: 欧氏梯度 vs Fisher-Rao 自然梯度
Q, _ = np.linalg.qr(np.array([[1.0, 2.0], [2.0, -1.0]]))
Sig = Q @ np.diag([1.0, 100.0]) @ Q.T
I_F = np.linalg.inv(Sig)
mu_star = np.array([3.0, -2.0])

def grad_kl(m):
    return I_F @ (m - mu_star)

m_euc, m_nat = np.zeros(2), np.zeros(2)
# 欧氏步长受最大曲率限制, 沿大方差特征方向收敛极慢
for _ in range(30):
    m_euc = m_euc - 0.8 * grad_kl(m_euc)
    m_nat = m_nat - 0.5 * (Sig @ grad_kl(m_nat))
e_euc = float(np.linalg.norm(m_euc - mu_star))
e_nat = float(np.linalg.norm(m_nat - mu_star))
e_one = float(np.linalg.norm(
    np.zeros(2) - Sig @ grad_kl(np.zeros(2)) - mu_star))
print(f"GD 30 steps: euc={e_euc:.3e} nat={e_nat:.3e}")
print(f"NatGrad tau=1 exact step err={e_one:.2e}")
assert e_euc > 1.0 and e_nat < 1e-8 and e_one < 1e-14

# 2. 高维 Lasso 误差标度 (坐标下降) 与锥条件检验
def solve_lasso_cd(X, y, lam, iters=180):
    n, d = X.shape
    b = np.zeros(d)
    r = y.copy()
    col2 = np.sum(X * X, axis=0) / n
    for _ in range(iters):
        for j in range(d):
            old = b[j]
            rho = np.dot(X[:, j], r) / n + col2[j] * old
            if rho > lam:
                b[j] = (rho - lam) / col2[j]
            elif rho < -lam:
                b[j] = (rho + lam) / col2[j]
            else:
                b[j] = 0.0
            if b[j] != old:
                r -= X[:, j] * (b[j] - old)
    return b

s, sigma = 5, 0.25
for n, d in ((120, 200), (240, 400), (480, 800)):
    errs, cones = [], []
    scale = sigma * np.sqrt(s * np.log(d) / n)
    lam = 1.15 * sigma * np.sqrt(2.0 * np.log(d) / n)
    for _ in range(8):
        X = rng.normal(size=(n, d))
        X /= np.linalg.norm(X, axis=0) / np.sqrt(n)
        b_true = np.zeros(d)
        b_true[:s] = np.array([2.0, -1.8, 1.5, -1.2, 1.0])
        y = X @ b_true + rng.normal(0.0, sigma, size=n)
        bh = solve_lasso_cd(X, y, lam)
        diff = bh - b_true
        errs.append(np.linalg.norm(diff))
        cones.append(np.sum(np.abs(diff[s:])) /
                     np.sum(np.abs(diff[:s])))
    me, mc = float(np.mean(errs)), float(np.mean(cones))
    print(f"n={n:3d} d={d:3d} err={me:.4f} "
          f"err/sc={me/scale:.2f} cone={mc:.2f}")
    assert max(cones) < 3.0 and 1.0 < me / scale < 4.5

# 3. d=10 高斯均值估计: MLE vs James-Stein vs 正部 JS
d_js, M = 10, 8000
for norm_th in (0.0, 2.0, 5.0, 10.0):
    th = np.zeros(d_js)
    th[0] = norm_th
    X = th + rng.normal(size=(M, d_js))
    n2 = np.sum(X * X, axis=1, keepdims=True)
    fac = 1.0 - (d_js - 2.0) / n2
    js = fac * X
    jsp = np.maximum(0.0, fac) * X
    r_mle = float(np.mean(np.sum((X - th) ** 2, axis=1)))
    r_js = float(np.mean(np.sum((js - th) ** 2, axis=1)))
    r_jsp = float(np.mean(np.sum((jsp - th) ** 2, axis=1)))
    inv_n2 = float(np.mean(1.0 / n2))
    r_thy = d_js - (d_js - 2.0) ** 2 * inv_n2
    print(f"|th|={norm_th:4.1f} MLE={r_mle:5.2f} "
          f"JS={r_js:5.2f} JS+={r_jsp:5.2f} th={r_thy:5.2f}")
    assert r_jsp <= r_js + 1e-12 and r_js < r_mle - 0.1
    assert abs(r_js - r_thy) < 0.25
```

**实际运行输出与解读**：

```text
GD 30 steps: euc=2.812e+00 nat=3.358e-09
NatGrad tau=1 exact step err=5.77e-15
n=120 d=200 err=0.2003 err/sc=1.71 cone=0.01
n=240 d=400 err=0.1610 err/sc=1.82 cone=0.01
n=480 d=800 err=0.1054 err/sc=1.60 cone=0.00
|th|= 0.0 MLE=10.01 JS= 2.02 JS+= 1.26 th= 1.99
|th|= 2.0 MLE= 9.92 JS= 4.37 JS+= 3.95 th= 4.34
|th|= 5.0 MLE= 9.94 JS= 7.93 JS+= 7.93 th= 7.96
|th|=10.0 MLE= 9.94 JS= 9.34 JS+= 9.34 th= 9.40
```

实验结果从三方面定量印证了本章理论：(1) 在条件数为 $100$ 的非对角高斯族上，欧氏梯度经 $30$ 步后误差仍高达 $2.812$，而自然梯度经 $30$ 步已降至 $3.358\times 10^{-9}$，步长 $\tau=1$ 更在单步内以 $5.77\times 10^{-15}$ 机器精度收敛至真值；(2) 高维 Lasso 在 $(n,d)=(120,200),(240,400),(480,800)$ 三档尺度下，归一化误差比 $\|\widehat\beta-\beta^*\|_2 / (\sigma\sqrt{s\log d/n})$ 稳定保持在 $1.60\text{--}1.82$ 之间，平均锥比 $\|\Delta_{S^c}\|_1/\|\Delta_S\|_1\le 0.01\ll 3$；(3) 在 $d=10$ 高斯均值估计中，无论 $\|\theta\|_2$ 为 $0,2,5$ 还是 $10$，James–Stein（风险 $2.02,4.37,7.93,9.34$）与正部收缩估计（$1.26,3.95,7.93,9.34$）均严格占优 MLE（约 $10.0$），其中未截断的 James–Stein 风险与按式 (5.26) 估算的数值（$1.99,4.34,7.96,9.40$）吻合。

> [!NOTE] 多维视角与跨卷贯通：参数几何、分布无关保证与因果推断的汇流
> 本章构建了贯穿经典与当代数理统计的统一理论框架，与前后各卷紧密衔接：
>
> 1. **凸分析与优化接口**：定理 5.2 的对数配分函数与负熵互为卷十第 11 章意义下的 Legendre 凸共轭，GLM 偏差恰为 Bregman 散度和；命题 5.15 则表明，指数族上的自然梯度本质上是卷十第 12 章镜像下降在信息流形上的黎曼对应。
> 2. **微分几何与图模型接口**：Fisher–Rao 度规与 Amari–Chentsov $\alpha$-联络直接接入卷五第 4 章的黎曼联络理论；Pearl 结构因果模型的 DAG 与 $d$-分离承接卷十第 15 章的贝叶斯网络分解，而相同均值假设和协方差核下的 Kriging 与卷十第 10 章高斯过程回归的预测均值相符。
> 3. **高维概率与信息极限接口**：定理 5.21 的高斯最大值界与定理 5.33 的均值中位数重尾界均直接调用第 4 章集中不等式；而如何刻画稀疏回归、高斯均值估计和非参数光滑函数估计的最优速率，正是下一章（第 6 章）信息论极小极大下界与经验过程理论的主题。

## 本章习题

1. **5.1** **[基础]**  对 Bernoulli 分布 $p(x)=p^x(1-p)^{1-x}$（$x\in\{0,1\},\,p\in(0,1)$），分别在概率坐标 $p$ 与自然对数胜算坐标 $\theta=\log\frac{p}{1-p}$ 下计算得分函数与单样本 Fisher 信息量 $I_p(p)$、$I_\theta(\theta)$，并验证坐标变换法则 $I_\theta(\theta) = (\frac{\mathrm{d} p}{\mathrm{d}\theta})^2 I_p(p)$ 及样本比例 $\bar{X}_n$ 达到 Cramér–Rao 下界。
2. **5.2** **[基础]**  设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Poisson}(\lambda)$（$\lambda>0$）。将其写成标准指数族形式 (5.1)，求出自然参数 $\theta$、对数配分函数 $A(\theta)$、共轭对偶函数 $A^*(\eta)$ 与两 Poisson 分布间的 $\mathrm{KL}(\mathrm{Poisson}(\lambda_1)\|\mathrm{Poisson}(\lambda_2))$，并验证其恰为 Bregman 散度 $D_{A^*}(\lambda_1,\lambda_2)$。
3. **5.3** **[进阶]**  考察单样本位置-尺度一元高斯族 $\mathcal{N}(\mu,\sigma^2)$（参数 $\theta=(\mu,\sigma)\in{\mathbb{R}}\times{\mathbb{R}}_{>0}$）。显式计算 $2\times 2$ Fisher 信息矩阵 $I(\mu,\sigma)$，说明其诱导的 Fisher–Rao 度规与常负曲率双曲上半平面（Poincaré 度规）相差仅常数尺度，并求出三阶张量 $T_{ijk}$ 的非零分量。
4. **5.4** **[进阶]**  推广定理 5.21 的锥条件：若将正则参数放松为仅满足 $\|\frac{1}{n}X^T\xi\|_\infty \le c\lambda$（常数 $0\le c < 1$），推导修正后的基本不等式与误差锥系数 $\gamma(c)=\frac{1+c}{1-c}$；分析当无噪声（$c=0$）、真参数 $\beta^*=0$ 以及临界点 $c\uparrow 1$ 时的几何退化含义。
5. **5.5** **[挑战]**  对单样本非退化多元高斯均值估计 $X\sim\mathcal{N}(\theta,\sigma^2 I_d)$（$d\ge 3$），证明：\ (i) 对任意已知目标中心 $m\in{\mathbb{R}}^d$，中心化收缩估计 $\widehat\theta_m(X) \coloneqq m + (1 - \frac{(d-2)\sigma^2}{\|X-m\|_2^2})(X-m)$ 亦处处严格占优 $X$；(ii) 利用 $\mathbb{E}[\chi_d^{-2}]=\frac{1}{d-2}$ 计算 $\widehat\theta_{\mathrm{JS}}$ 在 $\theta=0$ 处的精确风险，并给出在一般 $\theta$ 处满足风险显式上界 $\mathbb{E}_\theta\|\widehat\theta_{\mathrm{JS}}-\theta\|_2^2 \le d\sigma^2 - \frac{(d-2)^2\sigma^4}{d\sigma^2 + \|\theta\|_2^2}$ 的 Jensen 不等式证明。
6. **5.6** **[编程]**  编写自包含 Python 程序，利用奇异值软阈值（SVT）与交替方向乘子法（ADMM）求解核范数低秩补全程序 $\min_M \|M\|_*$ s.t. $P_\Omega(M)=P_\Omega(M^*)$：构造 $40\times 40$ 秩 $r=2$ 的低相干低秩矩阵与单元素尖峰矩阵 $e_1 e_1^T$，在 $45\%$ 独立随机观测率下重复抽取多组随机掩码并运行求解器，统计两者的恢复成功率、相对误差与有效秩，对比 $e_1 e_1^T$ 在条目 $(0,0)$ 命中与漏观两种情形下的截然不同表现，从而说明均匀随机欠采样下单靠低秩假设无法保证高概率恢复。
