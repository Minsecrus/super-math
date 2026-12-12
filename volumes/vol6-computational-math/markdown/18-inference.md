# 第 18 章 现代数理统计推断、高维估计与信息几何

> [!TIP] 从参数坐标依赖性到高维几何与收缩估计
> 估计一枚硬币的正面概率时，既可用概率 $p\in(0,1)$ 参数化，也可用对数胜算 $\theta=\log\frac{p}{1-p}\in{\mathbb{R}}$ 参数化。当 $p$ 靠近 $0$ 时，$p$ 的微小变动对应 $\theta$ 的剧烈跃迁；若直接按欧氏步长作梯度下降，优化轨迹会随参数写法剧烈变形。与此同时，现代统计学在维度 $d$ 远超样本量 $n$ 时，以及在经典欧氏多维均值估计（$d\ge 3$）中，均偏离了低维直觉：在 $d\gg n$ 的线性回归里，全局设计阵秩亏却不妨碍 $\ell_1$ 正则（Lasso）以接近神谕速率恢复稀疏真值；而在三维以上各向同性高斯均值估计中，样本均值在全部参数空间上均被一个带有偏差的非线性收缩估计量严格占优。
>
> 本章围绕三条核心主线建立现代数理统计的几何与非渐近骨架：
>
> 1. **指数族与渐近理论**：以充分统计量与对数配分函数的 Legendre–Bregman 凸对偶统一极大似然估计，并刻画一般 M-估计的渐近线性化与三明治协方差；
> 2. **信息下界与信息几何**：建立多元 Cramér–Rao 精度极限，引入 Fisher–Rao 黎曼度规、$\alpha$-联络对偶平坦几何与重参数化协变的自然梯度法；
> 3. **高维估计与收缩现象**：严格证明限制特征值（RE）条件下的高维 Lasso 非渐近误差界、核范数低秩补全机制，以及 $d\ge 3$ 时的 James–Stein 严格占优定理。

## 18.1 指数族、充分统计量、凸对偶与 M-估计渐近

指数族囊括了高斯、Bernoulli、Poisson、Gamma 与多项分布等绝大多数参数统计模型，其解析简洁性源于对数配分函数的凸几何结构。

> [!NOTE] 定义 18.1（指数族、充分统计量与对数配分函数）
> 设样本空间 $\mathcal{X}$ 赋予基测度 $\nu$，映射 $T:\mathcal{X}\to{\mathbb{R}}^d$ 为特征统计量，非负函数 $h:\mathcal{X}\to[0,\infty)$ 为基密度。由**自然参数** $\theta\in\Theta\subseteq{\mathbb{R}}^d$ 索引的**指数族**定义为密度族
>
> $$
> p_\theta(x) = h(x)\exp\bigl(\langle\theta, T(x)\rangle - A(\theta)\bigr), \tag{18.1}
> $$
>
> 其中**对数配分函数**（累积量生成函数）定义为
>
> $$
> A(\theta) \coloneqq \log \int_{\mathcal{X}} h(x)\exp\bigl(\langle\theta, T(x)\rangle\bigr)\,\mathrm{d}\nu(x),
> $$
>
> 自然参数域为 $\Theta \coloneqq \{\theta\in{\mathbb{R}}^d : A(\theta) < \infty\}$。若 $\Theta$ 为非空开集，称该族为**正则指数族**；若不存在非零向量 $u\in{\mathbb{R}}^d$ 使 $\langle u, T(X)\rangle$ 几乎处处为常数，称该族为**最小表示**。对独立同分布样本 $X_1,\dots,X_n\sim p_\theta$，联合密度仅通过样本和 $S_n \coloneqq \sum_{i=1}^n T(X_i)$ 依赖数据，故由 Fisher–Neyman 因子分解定理，$S_n$（或样本均值 $\bar{T}_n \coloneqq \frac{1}{n}S_n$）是关于 $\theta$ 的**充分统计量**。映射 $\theta\mapsto \eta(\theta)\coloneqq\mathbb{E}_\theta[T(X)]$ 给出指数族的**均值坐标**。

> [!IMPORTANT] 定理 18.2（指数族矩生成、凸对偶与 Bregman 散度恒等式）
> 设 $\{p_\theta\}_{\theta\in\Theta}$ 为正则指数族。则：
>
> 1. $A(\theta)$ 在 $\Theta$ 上无穷次可微且凸，其一阶与二阶导数精确生成充分统计量的均值与协方差：
>
> $$
> \nabla A(\theta) = \mathbb{E}_\theta[T(X)] = \eta, \qquad
>     \nabla^2 A(\theta) = \operatorname{Cov}_\theta\bigl(T(X)\bigr) \succeq 0. \tag{18.2}
> $$
>
>   且 $A$ 在 $\Theta$ 上严格凸当且仅当该指数族为最小表示。
> 2. 记 $A^*(\eta) \coloneqq \sup_{\theta\in\Theta}\{\langle\theta,\eta\rangle - A(\theta)\}$ 为 $A$ 的 Legendre 共轭函数。在最小正则情形下，$\theta\mapsto\eta=\nabla A(\theta)$ 是 $\Theta$ 到均值参数开集 $\mathcal{M}^\circ$ 的微分同胚，其逆映射为 $\theta(\eta)=\nabla A^*(\eta)$，且对任意 $\theta,\theta'\in\Theta$ 精确成立 **KL–Bregman 恒等式**：
>
> $$
> \mathrm{KL}(p_\theta \| p_{\theta'})
>     = D_A(\theta', \theta)
>     = D_{A^*}(\eta, \eta'), \tag{18.3}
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

(2) 当 $A$ 严格凸且正则时，$\nabla A$ 为局部微分同胚（由 $\nabla^2 A\succ 0$ 及反函数定理）且全局单射（因 $\langle\nabla A(\theta_1)-\nabla A(\theta_2),\theta_1-\theta_2\rangle>0$）。对偶关系 $\eta=\nabla A(\theta) \iff \theta=\nabla A^*(\eta)$ 与 Fenchel–Young 取等式 $A(\theta) + A^*(\eta) = \langle\theta,\eta\rangle$ 直接来自第 11 章凸共轭理论。计算两分布的相对熵：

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

依据定理 18.2，独立同分布样本上的负平均对数似然 $-\frac{1}{n}\sum_{i=1}^n\log p_\theta(X_i) = A(\theta) - \langle\theta,\bar{T}_n\rangle + \text{const}$ 恒为凸函数。当 $\bar{T}_n\in\mathcal{M}^\circ$ 时，内点**极大似然解** $\widehat\theta_n$ 唯一存在，且满足**矩匹配方程** $\nabla A(\widehat\theta_n) = \bar{T}_n$（即令模型均值坐标精确等于样本充分统计量均值）。将极大似然推广至任意光滑经验风险极小化，便得到 M-估计理论。

> [!IMPORTANT] 命题 18.3（M-估计的渐近正态性与三明治协方差）
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} P$，损失函数 $\ell(\theta;x)$ 关于 $\theta\in\Theta\subseteq{\mathbb{R}}^d$ 二阶连续可微，总体真值 $\theta_0 \coloneqq \operatorname*{arg\,min}_\theta \mathbb{E}[\ell(\theta;X)]$ 为 $\Theta$ 的内点，满足一阶条件 $\mathbb{E}[\nabla\ell(\theta_0;X)]=0$。定义 M-估计量 $\widehat\theta_n \coloneqq \operatorname*{arg\,min}_\theta \frac{1}{n}\sum_{i=1}^n \ell(\theta;X_i)$。假设 $\widehat\theta_n\xrightarrow{\mathbb{P}}\theta_0$，总体 Hessian $H \coloneqq \mathbb{E}[\nabla^2\ell(\theta_0;X)]$ 正定，得分协方差 $V \coloneqq \operatorname{Cov}(\nabla\ell(\theta_0;X))$ 有限，且局部经验 Hessian 依概率一致收敛至 $H$。则
>
> $$
> \sqrt{n}(\widehat\theta_n - \theta_0)
>   = -H^{-1}\frac{1}{\sqrt{n}}\sum_{i=1}^n \nabla\ell(\theta_0;X_i) + o_{\mathbb{P}}(1)
>   \xrightarrow{d} \mathcal{N}\bigl(0,\, H^{-1} V H^{-T}\bigr). \tag{18.4}
> $$
>
> 特别地，当模型正确设定且取负对数似然 $\ell(\theta;x)=-\log p_\theta(x)$ 时，由下节 Bartlett 恒等式有 $H=V=I(\theta_0)$，**渐近协方差** $H^{-1}VH^{-T}$ 退化为逆 Fisher 信息阵 $I(\theta_0)^{-1}$。

**证明.** 记 $g_n(\theta) \coloneqq \frac{1}{n}\sum_{i=1}^n \nabla\ell(\theta;X_i)$ 与 $H_n(\theta)\coloneqq\frac{1}{n}\sum_{i=1}^n \nabla^2\ell(\theta;X_i)$。当 $\widehat\theta_n$ 落入 $\theta_0$ 邻域（概率趋于 $1$）时，$g_n(\widehat\theta_n)=0$。沿线段 $\theta_t \coloneqq \theta_0 + t(\widehat\theta_n-\theta_0)$（$t\in[0,1]$）应用微积分基本定理：

$$
0 = g_n(\widehat\theta_n) = g_n(\theta_0) + \widetilde{H}_n (\widehat\theta_n - \theta_0),
  \qquad \widetilde{H}_n \coloneqq \int_0^1 H_n(\theta_t)\,\mathrm{d} t.
$$

由 $\widehat\theta_n\xrightarrow{\mathbb{P}}\theta_0$ 及 $H_n$ 在 $\theta_0$ 邻域的一致收敛性，有 $\widetilde{H}_n\xrightarrow{\mathbb{P}} H$，从而以趋于 $1$ 的概率 $\widetilde{H}_n$ 可逆且 $\widetilde{H}_n^{-1}\xrightarrow{\mathbb{P}} H^{-1}$。两边左乘 $\sqrt{n}\,\widetilde{H}_n^{-1}$ 得 $\sqrt{n}(\widehat\theta_n-\theta_0) = -\widetilde{H}_n^{-1}\sqrt{n}\,g_n(\theta_0)$。而由多维中心极限定理，$\sqrt{n}\,g_n(\theta_0)\xrightarrow{d}\mathcal{N}(0,V)$；最后由 Slutsky 引理立得 (18.4)。 $\blacksquare$

#### 例 18.4（Bernoulli、多元高斯与不等时长 Poisson 计数的充分统计量效率）

(1) **Bernoulli 族**：$p_\theta(x)=\exp(\theta x - \log(1+e^\theta))$（$x\in\{0,1\}$），其中 $\theta=\log\frac{p}{1-p}$、$A(\theta)=\log(1+e^\theta)$。求导得均值坐标 $\eta=A'(\theta)=p$，方差 $A''(\theta)=p(1-p)$，共轭对偶恰为负二元熵 $A^*(p)=p\log p + (1-p)\log(1-p)$。若 $n=10$ 次观测全为 $1$，则 $\bar{T}_n=1\notin\mathcal{M}^\circ=(0,1)$，对数胜算 MLE 发散至 $+\infty$。
(2) **已知协方差的多元高斯族**：$X\sim\mathcal{N}(\mu,\Sigma)$（$\Sigma\succ 0$ 固定），取 $T(x)=\Sigma^{-1}x$、自然参数 $\theta=\mu$，则 $A(\mu)=\frac{1}{2}\mu^T\Sigma^{-1}\mu$，故 $\nabla^2 A(\mu)=\Sigma^{-1}$ 且 $\mathrm{KL}(\mathcal{N}(\mu,\Sigma)\|\mathcal{N}(\mu',\Sigma)) = \frac{1}{2}(\mu-\mu')^T\Sigma^{-1}(\mu-\mu')$。
(3) **不等时长 Poisson 计数**：独立观测 $Y_k\sim\mathrm{Poisson}(t_k\lambda)$（固定曝光时长 $t_k>0$，$k=1,\dots,m$），总时长 $T=\sum_k t_k$。联合对数似然 $\ell(\lambda)=\bigl(\sum_k Y_k\bigr)\log\lambda - T\lambda + \text{const}$ 仅通过总计数 $S=\sum_k Y_k$ 依赖数据，故汇总估计 $\widehat\lambda_{\mathrm{MLE}}=S/T$ 为充分统计量函数，其方差 $\lambda/T$ 精确达到 Cramér–Rao 下界；若误用各段速率等权平均 $\widetilde\lambda = \frac{1}{m}\sum_k Y_k/t_k$，虽仍无偏，方差却膨胀为 $\frac{\lambda}{m^2}\sum_k t_k^{-1} \ge \lambda/T$（由 Cauchy–Schwarz 不等式，仅当各 $t_k$ 相等时取等）。

## 18.2 Fisher 信息、Cramér–Rao 下界与信息几何

渐近协方差 $I(\theta_0)^{-1}$ 并非偶然出现的极限，而是所有正则无偏估计量在有限样本下都无法逾越的精度下界，同时它赋予参数空间以自然的黎曼度规。

> [!NOTE] 定义 18.5（得分函数与 Fisher 信息矩阵）
> 设正则参数密度族 $\{p_\theta\}_{\theta\in\Theta}$（$\Theta\subseteq{\mathbb{R}}^d$ 开集）具有与 $\theta$ 无关的公共支集，且对每个 $x$，$\theta\mapsto p_\theta(x)$ 二阶可微并允许对参数求导与关于 $x$ 积分交换。定义**得分函数**（score function）与**Fisher 信息矩阵**为
>
> $$
> s_\theta(X) \coloneqq \nabla_\theta \log p_\theta(X), \qquad
>   I(\theta) \coloneqq \mathbb{E}_\theta\bigl[s_\theta(X) s_\theta(X)^T\bigr] \in {\mathbb{R}}^{d\times d}. \tag{18.5}
> $$

在积分号下可微条件下，对 $\int p_\theta = 1$ 求导即得得分零均值 $\mathbb{E}_\theta[s_\theta(X)] = \int \nabla_\theta p_\theta = \nabla_\theta(1) = 0$。对其再次求导，利用 $\nabla^2_\theta\log p_\theta = \frac{\nabla^2_\theta p_\theta}{p_\theta} - s_\theta s_\theta^T$ 与 $\int \nabla^2_\theta p_\theta = 0$，立即推出 **Bartlett 二阶恒等式**：

$$
I(\theta) = \operatorname{Cov}_\theta\bigl(s_\theta(X)\bigr) = -\mathbb{E}_\theta\bigl[\nabla^2_\theta \log p_\theta(X)\bigr].
$$

特别地，对 $n$ 个独立同分布样本，总得分 $S_n(\theta) \coloneqq \sum_{i=1}^n s_\theta(X_i)$ 满足 $\mathbb{E}_\theta[S_n(\theta)]=0$ 且信息量满足严格可加性 $I_n(\theta)=\operatorname{Cov}_\theta(S_n(\theta))=n I(\theta)$。对指数族 (18.1)，更有 $I(\theta)=\nabla^2 A(\theta)=\operatorname{Cov}_\theta(T(X))$。

> [!IMPORTANT] 定理 18.6（多元 Cramér–Rao 信息下界）
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} p_\theta$ 满足定义 18.5 的正则条件且单样本 Fisher 信息阵 $I(\theta)\succ 0$。设统计量 $\widehat{g}(X_1,\dots,X_n)\in{\mathbb{R}}^m$ 具有有限二阶矩，是可微函数 $g:\Theta\to{\mathbb{R}}^m$ 的无偏估计（$\mathbb{E}_\theta[\widehat{g}] = g(\theta)$），且允许对 $\int \widehat{g}(x)\prod_i p_\theta(x_i)\,\mathrm{d} x$ 在积分号下求导。记 $J_g(\theta) \coloneqq \partial_\theta g(\theta)\in{\mathbb{R}}^{m\times d}$，则在半正定序下恒有
>
> $$
> \operatorname{Cov}_\theta(\widehat{g}) \succeq \frac{1}{n}\, J_g(\theta)\, I(\theta)^{-1}\, J_g(\theta)^T. \tag{18.6}
> $$
>
> 特别地，当 $m=1$ 时，$\operatorname{Var}_\theta(\widehat{g}) \ge \frac{1}{n}\nabla g(\theta)^T I(\theta)^{-1}\nabla g(\theta)$；取等号当且仅当 $\widehat{g}-g(\theta)$ 几乎处处是总得分 $S_n(\theta)$ 的线性组合。

**证明.** 记 $Z \coloneqq \widehat{g} - g(\theta)\in{\mathbb{R}}^m$ 与总得分 $S \coloneqq S_n(\theta) = \sum_{i=1}^n \nabla_\theta\log p_\theta(X_i)\in{\mathbb{R}}^d$，则 $\mathbb{E}_\theta[Z]=0$、$\mathbb{E}_\theta[S]=0$ 且 $\mathbb{E}_\theta[SS^T] = n I(\theta)$。对无偏恒等式 $\int \widehat{g}(x) p_\theta^{(n)}(x)\,\mathrm{d} x = g(\theta)$ 两端关于 $\theta$ 求 Jacobian 并利用 $\nabla_\theta p_\theta^{(n)} = p_\theta^{(n)} S^T$，得交叉协方差恒等式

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

因 $u\in{\mathbb{R}}^m$ 任意，立得矩阵不等式 (18.6)。当 $m=1$ 时取等当且仅当上述平方期望为 $0$，即 $\widehat{g}-g(\theta) = \frac{1}{n}\nabla g(\theta)^T I(\theta)^{-1} S_n(\theta)$ 几乎处处成立。 $\blacksquare$

若将参数密度族 $\mathcal{S} = \{p_\theta : \theta\in\Theta\}$ 视作光滑流形（称为**统计流形**），对微小位移 $\mathrm{d}\theta$ 展开相对熵即得 $\mathrm{KL}(p_\theta \| p_{\theta+\mathrm{d}\theta}) = \frac{1}{2}\mathrm{d}\theta^T I(\theta)\mathrm{d}\theta + O(\|\mathrm{d}\theta\|^3)$。由此可知 $I(\theta)$ 是分布空间上与参数坐标选择无关的内蕴黎曼度规。

> [!NOTE] 定义 18.7（Fisher–Rao 度规、$\alpha$-联络与自然梯度）
> 设 $\mathcal{S}=\{p_\theta : \theta\in\Theta\}$ 为正则统计流形（$I(\theta)\succ 0$），记 $\ell_\theta(x)\coloneqq\log p_\theta(x)$。
>
> 1. **Fisher–Rao 黎曼度规**：在切空间 $T_\theta\mathcal{S}$ 上定义内积 $g_{ij}(\theta) \coloneqq I_{ij}(\theta) = \mathbb{E}_\theta[\partial_i\ell_\theta\,\partial_j\ell_\theta]$。
> 2. **Amari–Chentsov $\alpha$-联络**：定义对称三阶协变张量 $T_{ijk}(\theta) \coloneqq \mathbb{E}_\theta[\partial_i\ell_\theta\,\partial_j\ell_\theta\,\partial_k\ell_\theta]$。对任意 $\alpha\in{\mathbb{R}}$，定义**$\alpha$-联络**的 Christoffel 符号为
>
> $$
> \Gamma_{ij,k}^{(\alpha)}(\theta)
>     \coloneqq \Gamma_{ij,k}^{(0)}(\theta) - \frac{\alpha}{2} T_{ijk}(\theta)
>      = \mathbb{E}_\theta\!\left[\Bigl(\partial_i\partial_j\ell_\theta + \frac{1-\alpha}{2}\partial_i\ell_\theta\,\partial_j\ell_\theta\Bigr)\partial_k\ell_\theta\right], \tag{18.7}
> $$
>
>   其中 $\Gamma_{ij,k}^{(0)}$ 为 Fisher–Rao 度规的 Levi-Civita 联络（$\alpha=0$）。特别地，$\alpha=+1$ 称为**指数联络**（$e$-联络），$\alpha=-1$ 称为**混合联络**（$m$-联络）；两者关于 Fisher–Rao 度规互为对偶联络：$\partial_k g_{ij} = \Gamma_{ki,j}^{(\alpha)} + \Gamma_{kj,i}^{(-\alpha)}$。
> 3. **自然梯度**：给定可微目标 $L:\Theta\to{\mathbb{R}}$，其在 Fisher–Rao 流形上的黎曼梯度称为**自然梯度**：
>
> $$
> \widetilde{\nabla} L(\theta) \coloneqq I(\theta)^{-1}\nabla L(\theta). \tag{18.8}
> $$

> [!IMPORTANT] 命题 18.8（自然梯度的 KL 信赖域刻画、协变性与镜像等价）
> 1. **最速下降刻画**：对任意半径 $\delta>0$，二次 KL 约束问题 $\min_{\frac{1}{2}v^T I(\theta) v \le \delta^2}\langle\nabla L(\theta), v\rangle$ 的唯一解沿负自然梯度方向：$v^* \propto -I(\theta)^{-1}\nabla L(\theta)$。
> 2. **重参数化协变性**：设 $\theta=\phi(\xi)$ 为光滑微分同胚，Jacobian 矩阵 $J=\partial_\xi\phi(\xi)$ 可逆。则在新坐标 $\xi$ 下的 Fisher 信息阵为 $\widetilde{I}(\xi) = J^T I(\theta) J$，且自然梯度流 $\dot\xi = -\widetilde{I}(\xi)^{-1}\nabla_\xi \widetilde{L}(\xi)$ 推前至原坐标后与 $\dot\theta = -I(\theta)^{-1}\nabla_\theta L(\theta)$ 精确重合。
> 3. **指数族镜像等价**：在最小指数族自然坐标 $\theta$ 中，以 $A$ 作势函数的自然梯度一步更新 $\theta_{k+1} = \theta_k - \tau I(\theta_k)^{-1}\nabla_\theta L(\theta_k)$ 与在均值坐标下对偶镜像下降 $\eta_{k+1} = \eta_k - \tau \nabla_\theta L(\theta_k)$ 在一阶（$O(\tau^2)$ 误差内）完全等价；同时指数族的自然坐标 $\theta$ 使 $e$-联络系数 $\Gamma_{ij,k}^{(+1)}\equiv 0$（$e$-平坦），均值坐标 $\eta$ 使 $m$-联络系数 $\Gamma_{ij,k}^{(-1)}\equiv 0$（$m$-平坦）。

**证明.** (1) 引入 Lagrange 乘子 $\lambda>0$，一阶条件 $\nabla L(\theta) + \lambda I(\theta) v = 0$ 直接给出 $v^* = -\lambda^{-1} I(\theta)^{-1}\nabla L(\theta)$（由 $I(\theta)\succ 0$ 唯一）。
(2) 由链式法则，$\nabla_\xi\log p_{\phi(\xi)} = J^T\nabla_\theta\log p_\theta$ 与 $\nabla_\xi\widetilde{L}(\xi) = J^T\nabla_\theta L(\theta)$，故 $\widetilde{I}(\xi) = J^T I(\theta) J$。推前切向量：

$$
J\dot\xi = -J\bigl(J^T I(\theta) J\bigr)^{-1} J^T \nabla_\theta L(\theta) = -J J^{-1} I(\theta)^{-1} J^{-T} J^T \nabla_\theta L(\theta) = -I(\theta)^{-1}\nabla_\theta L(\theta).
$$

(3) 在指数族 (18.1) 中，$\partial_i\partial_j\ell_\theta = -\partial_i\partial_j A(\theta)$ 为确定性常数，而 $\mathbb{E}_\theta[\partial_k\ell_\theta]=0$，代入 (18.7) 取 $\alpha=+1$ 立得 $\Gamma_{ij,k}^{(+1)}(\theta) = -\partial_i\partial_j A(\theta)\mathbb{E}_\theta[\partial_k\ell_\theta] = 0$（同理在混合坐标下 $\Gamma_{ij,k}^{(-1)}=0$）。至于镜像更新，由 $\eta(\theta)=\nabla A(\theta)$ 与 $\partial_\theta\eta = \nabla^2 A(\theta) = I(\theta)$，对 $\eta(\theta_k - \tau I(\theta_k)^{-1}\nabla_\theta L)$ 作 Taylor 展开即得 $\eta_k - \tau I(\theta_k) I(\theta_k)^{-1}\nabla_\theta L + O(\tau^2) = \eta_k - \tau\nabla_\theta L + O(\tau^2)$。 $\blacksquare$

指数族的自然坐标 $\theta$ 与均值坐标 $\eta$ 在对偶平坦流形上构成如下 Legendre 微分同胚结构，并支撑起信息几何中最著名的广义勾股定理：

```mermaid
flowchart LR
    n0_0["(\Theta,  \nabla^(+1),  A)"]
    n0_1["(M^∘,  \nabla^(-1),  A^*)"]
    n0_0 -->|"\eta = \nabla A(\theta)"| n0_1
    n0_1 -->|"\theta = \nabla A^*(\eta)"| n0_0
```

> [!IMPORTANT] 推论 18.9（信息几何广义勾股定理与 $m$-投影唯一性）
> 在最小正则指数族的对偶平坦流形上，对任意三点 $P=p_{\theta_P},\, Q=p_{\theta_Q},\, R=p_{\theta_R}$，恒成立三点恒等式
>
> $$
> \mathrm{KL}(P\|R)
>   = \mathrm{KL}(P\|Q) + \mathrm{KL}(Q\|R) - \langle \eta_P - \eta_Q,\, \theta_R - \theta_Q\rangle. \tag{18.9}
> $$
>
> 因此，当连接 $P,Q$ 的 $m$-测地线（$\eta$ 坐标直线）与连接 $Q,R$ 的 $e$-测地线（$\theta$ 坐标直线）在 $Q$ 处关于 Fisher–Rao 度规正交（即 $\langle \eta_P - \eta_Q,\, \theta_R - \theta_Q\rangle = 0$）时，精确满足**信息勾股定理** $\mathrm{KL}(P\|R) = \mathrm{KL}(P\|Q) + \mathrm{KL}(Q\|R)$。

**证明.** 利用定理 18.2 的 KL–Bregman 恒等式 $\mathrm{KL}(p_\theta\|p_{\theta'}) = A(\theta') - A(\theta) - \langle\eta, \theta'-\theta\rangle$，直接相减即得

$$
\begin{aligned}
&\mathrm{KL}(P\|R) - \mathrm{KL}(P\|Q) - \mathrm{KL}(Q\|R) \\
  &\quad = \bigl[A(\theta_R)-A(\theta_P)-\langle\eta_P,\theta_R-\theta_P\rangle\bigr]
         - \bigl[A(\theta_Q)-A(\theta_P)-\langle\eta_P,\theta_Q-\theta_P\rangle\bigr] \\
  &\quad\quad - \bigl[A(\theta_R)-A(\theta_Q)-\langle\eta_Q,\theta_R-\theta_Q\rangle\bigr]
   = -\langle\eta_P - \eta_Q,\, \theta_R - \theta_Q\rangle.
\end{aligned}
$$ $\blacksquare$

由推论 18.9 立即可见，最大似然矩匹配正是把经验分布沿 $m$-测地线向 $e$-平坦指数族子流形作正交信息投影。

> [!WARNING] 奇异统计模型与可变支集的 Fisher 信息失效反例
> 定理 18.6 与命题 18.3 依赖公共支集与 $I(\theta)\succ 0$ 两项前提，一旦失效便出现截然不同的统计速率：
>
> - **可变支集打破 $O(n^{-1})$ 界**：设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Unif}[0,\theta]$（$\theta>0$）。密度 $p_\theta(x)=\theta^{-1}\mathbf{1}_{[0,\theta]}(x)$ 的支集随 $\theta$ 移动，对积分 $\int_0^\theta p_\theta(x)\,\mathrm{d} x=1$ 求导必须计入上限边界项，盲目忽略边界得 $\partial_\theta\log p_\theta = -1/\theta$（期望非零）。事实上，修正极大似然估计 $\widehat\theta_n = \frac{n+1}{n}\max_i X_i$ 严格无偏，而其方差为 $\frac{\theta^2}{n(n+2)} = O(n^{-2})$，快于经典正则模型的 $O(n^{-1})$。
> - **奇异模型 Fisher 退化**：考察对称双高斯混合 $p_\mu(x) = \frac{1}{2}\phi(x) + \frac{1}{2}\phi(x-\mu)$（$\phi$ 为标准正态密度）。在 $\mu=0$ 处，$\partial_\mu p_\mu(x)|_{\mu=0} = \frac{1}{2}x\phi(x)$；若再加权重参数 $(w,\mu)$，当 $w=0$ 时 $\mu$ 完全不可辨识，信息矩阵在边界退化奇异（$\det I = 0$）；甚至在对称混合 $\frac{1}{2}\phi(x-\mu)+\frac{1}{2}\phi(x+\mu)$ 中，$\partial_\mu p_\mu(x)|_{\mu=0}\equiv 0$，导致 $I(0)=0$，极大似然估计的收敛速率从 $n^{-1/2}$ 退化为 $n^{-1/4}$。

## 18.3 高维估计：Lasso 限制特征值界、低秩补全与 James–Stein 收缩

当特征维数 $d$ 远大于样本数 $n$ 时，线性模型 $y = X\beta^* + \xi$ 的经验 Gram 矩阵 $\frac{1}{n}X^T X\in{\mathbb{R}}^{d\times d}$ 秩至多为 $n < d$，全局最小特征值必为 $0$，普通最小二乘不再唯一可解。然而若真参数 $\beta^*$ 具有低维结构（如仅有 $s\ll n$ 个非零坐标），我们只需在误差实际落入的低维锥上保证曲率非退化即可。

> [!NOTE] 定义 18.10（高维 Lasso 与限制特征值（RE）条件）
> 考虑高维线性回归模型 $y = X\beta^* + \xi$（$X\in{\mathbb{R}}^{n\times d}$，$\xi\sim\mathcal{N}(0,\sigma^2 I_n)$），真参数支集 $S \coloneqq \operatorname{supp}(\beta^*)$ 满足 $|S|=s\ll n$。给定正则参数 $\lambda>0$，**Lasso 估计量**定义为凸优化解
>
> $$
> \widehat\beta \in \operatorname*{arg\,min}_{\beta\in{\mathbb{R}}^d} \left\{\frac{1}{2n}\|y - X\beta\|_2^2 + \lambda\|\beta\|_1\right\}. \tag{18.10}
> $$
>
> 对指标集 $S\subseteq\{1,\dots,d\}$ 与常数 $\gamma>0$，定义**稀疏误差锥** $\mathcal{C}(S,\gamma) \coloneqq \{v\in{\mathbb{R}}^d : \|v_{S^c}\|_1 \le \gamma\|v_S\|_1\}$。若存在 $\kappa > 0$ 使
>
> $$
> \frac{1}{n}\|X v\|_2^2 \ge \kappa^2 \|v\|_2^2, \qquad \forall v \in \mathcal{C}(S, 3), \tag{18.11}
> $$
>
> 则称设计矩阵 $X$ 在 $S$ 上满足参数为 $\kappa$ 的**限制特征值条件**（$\mathrm{RE}(S,3)$）。

> [!IMPORTANT] 定理 18.11（高维 Lasso 在 RE 条件下的非渐近误差界）
> 在定义 18.10 设定下，假设设计矩阵各列归一化满足 $\max_{1\le j\le d}\frac{1}{\sqrt{n}}\|X_{\cdot j}\|_2 \le M$，且满足 $\mathrm{RE}(S,3)$ 条件 (18.11)。对任意置信参数 $\delta\in(0,1)$，选取正则系数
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
>   \frac{1}{n}\|X(\widehat\beta - \beta^*)\|_2^2 \le \frac{9 s\lambda^2}{\kappa^2}. \tag{18.12}
> $$

**证明.** **第一步（基本最优性不等式）**：由 $\widehat\beta$ 是 (18.10) 的极小点，比较 $\widehat\beta$ 与真值 $\beta^*$ 的目标值：

$$
\frac{1}{2n}\|y - X\widehat\beta\|_2^2 + \lambda\|\widehat\beta\|_1
  \le \frac{1}{2n}\|y - X\beta^*\|_2^2 + \lambda\|\beta^*\|_1.
$$

代入 $y - X\widehat\beta = \xi - X\Delta$ 与 $y - X\beta^* = \xi$ 并展开左端平方，消去 $\frac{1}{2n}\|\xi\|_2^2$ 得

$$
\frac{1}{2n}\|X\Delta\|_2^2
  \le \frac{1}{n}\langle X^T\xi, \Delta\rangle + \lambda\bigl(\|\beta^*\|_1 - \|\beta^*+\Delta\|_1\bigr). \tag{18.13}
$$

**第二步（高概率噪声事件与误差锥推导）**：对每个列坐标 $j\in\{1,\dots,d\}$，随机变量 $Z_j \coloneqq \frac{1}{n}X_{\cdot j}^T\xi$ 服从均值为 $0$、方差 $\frac{\sigma^2}{n^2}\|X_{\cdot j}\|_2^2 \le \frac{M^2\sigma^2}{n}$ 的高斯分布。由高斯尾界 $\mathbb{P}(|Z_j| > t) \le 2\exp\bigl(-\frac{n t^2}{2 M^2\sigma^2}\bigr)$ 并对 $j=1,\dots,d$ 取并集，令 $t = \frac{\lambda}{2} = M\sigma\sqrt{\frac{2\log(2d/\delta)}{n}}$ 即得事件 $\mathcal{E} \coloneqq \bigl\{\|\frac{1}{n}X^T\xi\|_\infty \le \frac{\lambda}{2}\bigr\}$ 的概率满足

$$
\mathbb{P}(\mathcal{E}^c) \le 2d \exp\!\left(-\frac{n(\lambda/2)^2}{2 M^2\sigma^2}\right) = \delta.
$$

下文均在事件 $\mathcal{E}$ 上成立。一方面，由 Hölder 不等式有 $\frac{1}{n}\langle X^T\xi,\Delta\rangle \le \|\frac{1}{n}X^T\xi\|_\infty\|\Delta\|_1 \le \frac{\lambda}{2}(\|\Delta_S\|_1 + \|\Delta_{S^c}\|_1)$。另一方面，因 $\beta^*_{S^c}=0$，由三角不等式

$$
\|\beta^*+\Delta\|_1 = \|\beta^*_S + \Delta_S\|_1 + \|\Delta_{S^c}\|_1 \ge \|\beta^*_S\|_1 - \|\Delta_S\|_1 + \|\Delta_{S^c}\|_1,
$$

从而 $\|\beta^*\|_1 - \|\beta^*+\Delta\|_1 \le \|\Delta_S\|_1 - \|\Delta_{S^c}\|_1$。将两界代入 (18.13) 并同乘 $2$：

$$
\frac{1}{n}\|X\Delta\|_2^2 + \lambda\|\Delta_{S^c}\|_1 \le 3\lambda\|\Delta_S\|_1. \tag{18.14}
$$

舍去非负的 $\frac{1}{n}\|X\Delta\|_2^2$ 即得 $\|\Delta_{S^c}\|_1 \le 3\|\Delta_S\|_1$，故 $\Delta\in\mathcal{C}(S,3)$。

**第三步（结合 RE 条件完成误差界）**：既然 $\Delta\in\mathcal{C}(S,3)$，应用 $\mathrm{RE}(S,3)$ 条件 (18.11) 与 Cauchy–Schwarz 不等式 $\|\Delta_S\|_1 \le \sqrt{s}\|\Delta_S\|_2 \le \sqrt{s}\|\Delta\|_2$，结合 (18.14)（舍去 $\lambda\|\Delta_{S^c}\|_1\ge 0$）得

$$
\kappa^2 \|\Delta\|_2^2 \le \frac{1}{n}\|X\Delta\|_2^2 \le 3\lambda\|\Delta_S\|_1 \le 3\sqrt{s}\,\lambda\,\|\Delta\|_2.
$$

消去 $\|\Delta\|_2$ 立得 $\|\Delta\|_2 \le \frac{3\sqrt{s}\lambda}{\kappa^2}$；再代回 $\frac{1}{n}\|X\Delta\|_2^2 \le 3\sqrt{s}\lambda\|\Delta\|_2$ 即得预测误差界 $\frac{9s\lambda^2}{\kappa^2}$（并且顺带给出 $\|\Delta\|_1 \le 4\|\Delta_S\|_1 \le \frac{12 s\lambda}{\kappa^2}$）。 $\blacksquare$

定理 18.11 的关键性质在于维数 $d$ 仅以*对数* $\log d$ 进入误差界。只要样本量满足 $n \gtrsim s\log d$，即便 $d \gg n$ 仍可一致恢复稀疏信号。将向量稀疏性自然推广到矩阵空间，便得到低秩矩阵补全的凸松弛理论。

> [!IMPORTANT] 命题 18.12（低秩矩阵补全的核范数松弛与非相干性）
> 设未知矩阵 $M^*\in{\mathbb{R}}^{n_1\times n_2}$ 具有低秩 $r\ll \min(n_1,n_2)$，仅观测到其随机索引子集 $\Omega$ 上的元素 $P_\Omega(M^*)$。矩阵的**核范数**（迹范数）定义为奇异值之和 $\|M\|_* \coloneqq \sum_{i=1}^{\min(n_1,n_2)}\sigma_i(M)$，它是谱范数单位球上秩函数的紧凸包络。相应的凸松弛程序为
>
> $$
> \min_{M\in{\mathbb{R}}^{n_1\times n_2}} \|M\|_* \qquad\text{s.t.}\quad P_\Omega(M) = P_\Omega(M^*).
> $$
>
> 若真矩阵 $M^* = U\Sigma V^T$ 的奇异子空间满足**非相干条件**（$\max_i\|U^T e_i\|_2^2 \le \frac{\mu_0 r}{n_1},\,\max_j\|V^T e_j\|_2^2 \le \frac{\mu_0 r}{n_2}$，排除诸如 $e_1 e_1^T$ 这类能量高度集中在单个未观测条目的稀疏低秩矩阵），则当均匀随机采样数满足 $m = |\Omega| \gtrsim \mu_0 r (n_1+n_2)\log^2(n_1+n_2)$ 时，核范数极小化以高概率精确恢复 $M^*$。

回到最基础的高斯均值估计问题 $X\sim\mathcal{N}(\theta,\sigma^2 I_d)$：人们曾长期相信样本均值（即单样本 $X$）是最优的无偏与极大似然估计。下面的 James–Stein 定理证明，只要维度 $d\ge 3$，向原点适度收缩即可在*每一点 $\theta\in{\mathbb{R}}^d$* 严格降低总均方风险。

> [!IMPORTANT] 定理 18.13（Stein 引理与 $d\ge 3$ James–Stein 严格占优定理）
> 设 $X\sim\mathcal{N}(\theta, \sigma^2 I_d)$（$\sigma>0$ 已知）。
>
> 1. **Stein 引理**：若 $g:{\mathbb{R}}^d\to{\mathbb{R}}^d$ 几乎处处可微、在各坐标上绝对连续且 $\mathbb{E}[\|\nabla g(X)\|_F]<\infty$、边界增长满足 $\lim_{|x_j|\to\infty}g_j(x)p_\theta(x)=0$，则
>
> $$
> \mathbb{E}_\theta\bigl[(X - \theta)^T g(X)\bigr] = \sigma^2\,\mathbb{E}_\theta\bigl[\operatorname{div} g(X)\bigr]. \tag{18.15}
> $$
> 2. **James–Stein 严格占优**：当 $d\ge 3$ 时，定义 **James–Stein 收缩估计量**
>
> $$
> \widehat\theta_{\mathrm{JS}}(X) \coloneqq \left(1 - \frac{(d-2)\sigma^2}{\|X\|_2^2}\right) X. \tag{18.16}
> $$
>
>   则对*所有*参数 $\theta\in{\mathbb{R}}^d$，其总平方风险满足精确恒等式
>
> $$
> \mathbb{E}_\theta\bigl\|\widehat\theta_{\mathrm{JS}}(X) - \theta\bigr\|_2^2
>     = d\sigma^2 - (d-2)^2\sigma^4\,\mathbb{E}_\theta\!\left[\frac{1}{\|X\|_2^2}\right]
>     < d\sigma^2
>     = \mathbb{E}_\theta\|X - \theta\|_2^2. \tag{18.17}
> $$
>
>   因此，当 $d\ge 3$ 时，极大似然估计 $\widehat\theta_{\mathrm{MLE}}=X$ 在平方损失下**不可容许**（inadmissible）。

**证明.** (1) 固定除第 $j$ 维外的其余坐标 $x_{-j}$，记一维高斯密度 $\phi_j(x_j) \coloneqq (2\pi\sigma^2)^{-1/2}\exp\bigl(-\frac{(x_j-\theta_j)^2}{2\sigma^2}\bigr)$，它满足关键微分恒等式 $(x_j-\theta_j)\phi_j(x_j) = -\sigma^2 \phi_j'(x_j)$。对第 $j$ 维作分部积分：

$$
\int_{-\infty}^{+\infty} (x_j-\theta_j) g_j(x)\phi_j(x_j)\,\mathrm{d} x_j
  = -\sigma^2 \Bigl[g_j(x)\phi_j(x_j)\Bigr]_{-\infty}^{+\infty} + \sigma^2\int_{-\infty}^{+\infty}\frac{\partial g_j}{\partial x_j}(x)\phi_j(x_j)\,\mathrm{d} x_j.
$$

边界项为 $0$，对其余坐标取期望并对 $j=1,\dots,d$ 求和，即证 (18.15)。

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

二次函数 $c^2 - 2c(d-2)$ 在 $c = d-2 > 0$ 处达到唯一最小值 $-(d-2)^2 < 0$，且 $\mathbb{E}_\theta[\|X\|_2^{-2}] > 0$ 对一切 $\theta\in{\mathbb{R}}^d$ 严格为正，立得 (18.17)。 $\blacksquare$

#### 例 18.14（正部 James–Stein 改进与互相关性 RE 下界）

(1) **正部收缩与维数临界点**：当 $d=1$ 或 $d=2$ 时，$d-2\le 0$ 使上式退化，样本均值实际上是可容许的；当 $d\ge 3$ 时，注意到在 $\|X\|_2^2 < (d-2)\sigma^2$ 的小球内，式 (18.16) 会把观测向量反向拉过原点。将收缩因子截断为非负即得**正部 James–Stein 估计** $\widehat\theta_{\mathrm{JS}+}(X) \coloneqq \bigl(1 - \frac{(d-2)\sigma^2}{\|X\|_2^2}\bigr)_+ X$，其在全部 $\theta\in{\mathbb{R}}^d$ 上比 $\widehat\theta_{\mathrm{JS}}$ 具有更低的风险；在 $\theta=0$ 处，由 $\mathbb{E}[\chi_d^{-2}]=\frac{1}{d-2}$ 可知 $\widehat\theta_{\mathrm{JS}}$ 风险从 $d\sigma^2$ 降至 $2\sigma^2$（风险降低比例为 $\frac{d-2}{d}$）。
(2) **从列互相关性验证 RE 常数**：设设计阵 $X$ 各列满足 $\frac{1}{n}\|X_{\cdot j}\|_2^2 = 1$ 且不同列最大互相关性 $\mu \coloneqq \max_{j\neq k}\frac{1}{n}|X_{\cdot j}^T X_{\cdot k}|$。对任意 $v\in\mathcal{C}(S,3)$，有 $\|v\|_1 \le 4\|v_S\|_1 \le 4\sqrt{s}\|v\|_2$，展开二次型得

$$
\frac{1}{n}\|Xv\|_2^2
  \ge \|v\|_2^2 - \mu\sum_{j\neq k}|v_j||v_k|
  = (1+\mu)\|v\|_2^2 - \mu\|v\|_1^2
  \ge \bigl(1 - (16s - 1)\mu\bigr)\|v\|_2^2.
$$

只要 $\mu < \frac{1}{16s-1}$，即可显式取 $\kappa^2 = 1 - (16s-1)\mu > 0$。




**表 18.1：低维渐近推断、信息几何与高维估计核心范式对比**


| 范式 | 核心对象与条件 | 误差 / 收敛性质 | 典型局限 |
| --- | --- | --- | --- |
| 指数族 MLE | $\nabla A(\widehat\theta)=\bar{T}_n$、$D_{A^*}$ | $\sqrt{n}$-渐近正态，$I(\theta_0)^{-1}$ | 边界无内点解；$d\gg n$ 秩亏失效 |
| 自然梯度 | $I(\theta)^{-1}\nabla L$、$\pm 1$ 联络 | 重参数化协变；条件数无关 | 高维 $I(\theta)$ 求逆代价高 |
| Lasso 回归 | $\ell_1$ 正则 + $\mathrm{RE}(S,3)$ | $\ell_2$ 误差 $O(\sigma\sqrt{s\log d/n})$ | 高度共线特征违背 RE |
| 核范数补全 | $\\|M\\|_*$ + 非相干条件 | $m\gtrsim \mu_0 r n\log^2 n$ 精确恢复 | 尖峰稀疏低秩矩阵不可恢复 |
| James–Stein | $(1-\frac{(d-2)\sigma^2}{\\|X\\|^2})_+ X$ | $d\ge 3$ 处处严格占优 MLE | 依赖总风险，单坐标可增大 |

## 18.4 数值镜像：自然梯度加速、高维 Lasso 标度律与 James–Stein 风险占优

本节用纯 Python（NumPy 与 SciPy，固定随机种子）设计三组数值镜像实验：

1. **高斯族自然梯度 vs 欧氏梯度**：在条件数 $\kappa=100$ 的非对角二维高斯均值族上最小化 $\mathrm{KL}(\mathcal{N}(\mu,\Sigma)\|\mathcal{N}(\mu^*,\Sigma))$，对比欧氏梯度下降与 Fisher–Rao 自然梯度的收敛步数并验证后者在单步 $\tau=1$ 下直接抵达精确解；
2. **高维 Lasso 误差标度律与锥条件验证**：用自包含坐标下降法求解 $s=5$ 稀疏高维回归（扫描 $(n,d)$ 从 $(120,200)$ 到 $(480,800)$），验证 $\ell_2$ 误差与 $\sigma\sqrt{\frac{s\log d}{n}}$ 成稳定线性标度且误差严格落入锥 $\|\Delta_{S^c}\|_1 \le 3\|\Delta_S\|_1$；
3. **$d=10$ James–Stein vs MLE 风险占优**：在 $d=10,\,\sigma=1$ 下对不同信号强度 $\|\theta\|_2\in\{0,2,5,10\}$ 各模拟 $8000$ 次，对比 MLE、James–Stein 与正部 James–Stein 的均方风险并核对式 (18.17) 的理论 Stein 风险恒等式。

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
    assert mc < 3.0 and 1.0 < me / scale < 4.5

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

实验结果从三方面定量印证了本章理论：(1) 在条件数为 $100$ 的非对角高斯族上，欧氏梯度经 $30$ 步后误差仍高达 $2.812$，而自然梯度经 $30$ 步已降至 $3.358\times 10^{-9}$，步长 $\tau=1$ 更在单步内以 $5.77\times 10^{-15}$ 机器精度收敛至真值；(2) 高维 Lasso 在 $(n,d)=(120,200),(240,400),(480,800)$ 三档尺度下，归一化误差比 $\|\widehat\beta-\beta^*\|_2 / (\sigma\sqrt{s\log d/n})$ 稳定保持在 $1.60\text{--}1.82$ 之间，平均锥比 $\|\Delta_{S^c}\|_1/\|\Delta_S\|_1\le 0.01\ll 3$；(3) 在 $d=10$ 高斯均值估计中，无论 $\|\theta\|_2$ 为 $0,2,5$ 还是 $10$，James–Stein（风险 $2.02,4.37,7.93,9.34$）与正部收缩估计（$1.26,3.95,7.93,9.34$）均严格占优 MLE（约 $10.0$），且与定理 18.13 的 Stein 理论风险（$1.99,4.34,7.96,9.40$）精确吻合。

> [!NOTE] 多维视角与跨卷贯通：凸对偶、黎曼几何与高维统计的汇流
> 本章的核心结构衔接了前五卷与本卷前文的多条主线：
>
> 1. **凸分析与优化接口**：定理 18.2 的对数配分函数与负熵互为第 11 章意义下的 Legendre 凸共轭；命题 18.8 则表明，指数族上的自然梯度本质上是第 12 章 Bregman 镜像下降在信息流形上的黎曼对应。
> 2. **微分几何接口**：Fisher–Rao 度规与 Amari–Chentsov $\alpha$-联络直接接入卷四·第 4 章的黎曼联络理论，并通过互为对偶的 $(\pm 1)$-平坦联络将 KL 散度与广义勾股定理几何化。
> 3. **高维概率与信息论接口**：定理 18.11 的高斯最大值并集界与亚高斯设计阵高概率满足 RE 条件，直接承接第 15 章的高维集中不等式；而如何证明 $O(\sigma\sqrt{s\log d/n})$ 与 $d\sigma^2/n$ 是*任何*算法都无法突破的极限，正是下一章（第 19 章）信息论极小极大下界的主题。

## 本章习题

1. **18.1** **[基础]**  对 Bernoulli 分布 $p(x)=p^x(1-p)^{1-x}$（$x\in\{0,1\},\,p\in(0,1)$），分别在概率坐标 $p$ 与自然对数胜算坐标 $\theta=\log\frac{p}{1-p}$ 下计算得分函数与单样本 Fisher 信息量 $I_p(p)$、$I_\theta(\theta)$，并验证坐标变换法则 $I_\theta(\theta) = (\frac{\mathrm{d} p}{\mathrm{d}\theta})^2 I_p(p)$ 及样本比例 $\bar{X}_n$ 达到 Cramér–Rao 下界。
2. **18.2** **[基础]**  设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Poisson}(\lambda)$（$\lambda>0$）。将其写成标准指数族形式 (18.1)，求出自然参数 $\theta$、对数配分函数 $A(\theta)$、共轭对偶函数 $A^*(\eta)$ 与两 Poisson 分布间的 $\mathrm{KL}(\mathrm{Poisson}(\lambda_1)\|\mathrm{Poisson}(\lambda_2))$，并验证其恰为 Bregman 散度 $D_{A^*}(\lambda_1,\lambda_2)$。
3. **18.3** **[进阶]**  考察单样本位置-尺度一元高斯族 $\mathcal{N}(\mu,\sigma^2)$（参数 $\theta=(\mu,\sigma)\in{\mathbb{R}}\times{\mathbb{R}}_{>0}$）。显式计算 $2\times 2$ Fisher 信息矩阵 $I(\mu,\sigma)$，说明其诱导的 Fisher–Rao 度规与常负曲率双曲上半平面（Poincaré 度规）相差仅常数尺度，并求出三阶张量 $T_{ijk}$ 的非零分量。
4. **18.4** **[进阶]**  推广定理 18.11 的锥条件：若将正则参数放松为仅满足 $\|\frac{1}{n}X^T\xi\|_\infty \le c\lambda$（常数 $0\le c < 1$），推导修正后的基本不等式与误差锥系数 $\gamma(c)=\frac{1+c}{1-c}$；分析当无噪声（$c=0$）、真参数 $\beta^*=0$ 以及临界点 $c\uparrow 1$ 时的几何退化含义。
5. **18.5** **[挑战]**  对单样本非退化多元高斯均值估计 $X\sim\mathcal{N}(\theta,\sigma^2 I_d)$（$d\ge 3$），证明：\ (i) 对任意已知目标中心 $m\in{\mathbb{R}}^d$，中心化收缩估计 $\widehat\theta_m(X) \coloneqq m + (1 - \frac{(d-2)\sigma^2}{\|X-m\|_2^2})(X-m)$ 亦处处严格占优 $X$；(ii) 利用 $\mathbb{E}[\chi_d^{-2}]=\frac{1}{d-2}$ 计算 $\widehat\theta_{\mathrm{JS}}$ 在 $\theta=0$ 处的精确风险，并给出在一般 $\theta$ 处满足风险显式上界 $\mathbb{E}_\theta\|\widehat\theta_{\mathrm{JS}}-\theta\|_2^2 \le d\sigma^2 - \frac{(d-2)^2\sigma^4}{d\sigma^2 + \|\theta\|_2^2}$ 的 Jensen 不等式证明。
6. **18.6** **[编程]**  编写自包含 Python 程序，利用奇异值软阈值（SVT）与交替方向乘子法（ADMM）求解核范数低秩补全程序 $\min_M \|M\|_*$ s.t. $P_\Omega(M)=P_\Omega(M^*)$：构造 $40\times 40$ 秩 $r=2$ 的非相干低秩矩阵与单元素尖峰矩阵 $e_1 e_1^T$，在 $45\%$ 随机观测率下分别运行求解器，定量比较两者的相对恢复误差与最终有效秩，印证命题 18.12 中非相干条件的必要性。
