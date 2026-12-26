# 第 6 章 信息论极小极大下界与统计学习理论

> [!TIP] 不可区分性极限与有限样本下的泛化保证
> 第 5 章构造出样本均值与高维 Lasso 等具体估计量，并给出了它们的误差上界（如 $O(\sigma^2 d/n)$ 与 $O(\sigma\sqrt{s\log d/n})$）。一个更根本的问题随之而来：是否存在任何算法能够突破这些速率？反过来，在统计学习中，当我们从庞大的函数族 $\mathcal{H}$ 里挑出在 $n$ 个训练样本上经验损失极小的假设 $\widehat{h}$ 时，如何保证它在未知新样本上的总体风险同样低？
>
> 本章用信息论与经验过程理论同时回答“算法不可能做到多好”与“算法保证能做到多好”这一对偶问题：
>
> 1. **信息散度与不可逆性**：以 Shannon 熵、$f$-散度、Pinsker 不等式与数据处理不等式（DPI）量化分布之间的统计可区分度；
> 2. **极小极大下界、非参数速率与计算–统计间隙**：证明 Le Cam 两点法、Fano 多元下界与 Assouad 超立方体引理，推导高维高斯均值率 $\Theta(\sigma^2 d/n)$ 及 Hölder/Sobolev 非参数估计（KDE 与局部多项式回归）的极小极大最优率 $\Theta(n^{-2\beta/(2\beta+d)})$，并剖析植入团与低次多项式硬度所刻画的计算–统计间隙；
> 3. **经验过程、泛化复杂度与算法稳定性**：建立 Rademacher 复杂度、Sauer–Shelah VC 界、Glivenko–Cantelli 与 Donsker 类、Dudley 熵积分链化、局部 Rademacher 快收敛率、PAC–Bayes 变分界及 Bousquet–Elisseeff 一致稳定性理论，并剖析一致收敛在过参数化插值区的失效机制。

## 6.1 Shannon 熵、$f$-散度、Pinsker 与数据处理不等式

所有信息论下界的共同逻辑在于：任何基于观测数据的统计推断本质上都是一次数据压缩或信道处理；若两个候选模型诱导的数据分布过于接近，便没有任何估计器能够稳定区分它们。下文统一采用自然对数 $\log$（单位为奈特 $\mathrm{nat}$，区别于卷九第 17 章以 $\log_2$ 为底的比特 $\mathrm{bit}$ 约定）。

> [!NOTE] 定义 6.1（Shannon 熵、互信息与 $f$-散度）
> 1. 对离散随机变量 $X\sim P$，其**Shannon 熵**为 $H(X) \coloneqq -\sum_x P(x)\log P(x)$；给定另一离散变量 $Y$，条件熵为 $H(X\mid Y) \coloneqq \mathbb{E}_Y[H(X\mid Y=y)]$。若 $H(X)<\infty$，**互信息**可写为 $I(X;Y) \coloneqq H(X) - H(X\mid Y) = \mathrm{KL}(P_{X,Y}\|P_X\otimes P_Y)$（一般情形取相对熵为定义）。
> 2. 设 $f:(0,\infty)\to{\mathbb{R}}$ 为凸函数且 $f(1)=0$（约定 $f(0)\coloneqq\lim_{t\downarrow 0}f(t)$ 与 $0\cdot f(0/0)\coloneqq0$）。对概率测度 $P\ll Q$，记**似然比** $L \coloneqq \frac{\mathrm{d} P}{\mathrm{d} Q}$，定义 **$f$-散度**为
>
> $$
> D_f(P\|Q) \coloneqq \mathbb{E}_Q\bigl[f(L)\bigr] = \int f\!\left(\frac{\mathrm{d} P}{\mathrm{d} Q}\right)\mathrm{d} Q. \tag{6.1}
> $$
>
>   常见特例包括：$f(t)=t\log t$ 给出 KL 散度 $\mathrm{KL}(P\|Q)$；$f(t)=\frac{1}{2}|t-1|$ 给出总变差距离 $\mathrm{TV}(P,Q) = \sup_A |P(A)-Q(A)|$；$f(t)=(t-1)^2$ 给出 Pearson $\chi^2$-散度；$f(t)=(\sqrt{t}-1)^2$ 给出平方 Hellinger 距离 $2 H^2(P,Q)$。

由 Jensen 不等式与 $f(1)=0$ 立刻知 $D_f(P\|Q) \ge f(\mathbb{E}_Q[L]) = f(1) = 0$（当 $f$ 在 $1$ 处严格凸时取等当且仅当 $P=Q$）。下面定理证明信息散度的两条核心公理：随机处理永不增加区分度，且总变差距离总受 KL 散度的平方根控制。

> [!IMPORTANT] 定理 6.2（数据处理不等式（DPI）与 Pinsker 不等式）
> 1. **数据处理不等式**（DPI）：设 $K(\cdot\mid x)$ 是从 $\mathcal{X}$ 到 $\mathcal{Y}$ 的**随机通道**（Markov 转移核），将输入分布 $P,Q$ 分别映为输出边缘 $KP, KQ$。对任意定义 6.1 中的凸函数 $f$ 恒有
>
> $$
> D_f(KP \| KQ) \le D_f(P \| Q). \tag{6.2}
> $$
>
>   特别地，对任意 Markov 链 $U\to X\to Y$，必有 $I(U;Y)\le I(U;X)$。
> 2. **Pinsker 不等式**：在自然对数（奈特）约定下，对任意概率测度 $P,Q$，总变差距离与相对熵满足
>
> $$
> \mathrm{TV}(P, Q)^2 \le \frac{1}{2}\,\mathrm{KL}(P \| Q) \tag{6.3}
> $$
>
>   （与卷九第 17 章以 $\log_2$ 为底的比特约定 $\mathrm{KL}_2(P\|Q)=\mathrm{KL}(P\|Q)/\ln 2$ 对应，彼处常数为 $\frac{\ln 2}{2}$，即 $\mathrm{TV}(P,Q)^2 \le \frac{\ln 2}{2}\,\mathrm{KL}_2(P\|Q)$）。

**证明.** (1) 不妨设 $P\ll Q$（否则若 $f$ 在无穷处线性增长需取支配测度，此处按绝对连续情形证），记 $L(X)\coloneqq\frac{\mathrm{d} P}{\mathrm{d} Q}(X)$。设 $(X,Y)$ 在 $Q$-联合分布下满足 $X\sim Q,\, Y\mid X\sim K(\cdot\mid X)$，其 $P$-联合分布仅改变 $X$ 的边缘而共享同一通道 $K$，故联合似然比仍为 $L(X)$。对任意可测输出事件 $B\subseteq\mathcal{Y}$，利用条件期望的拉回性质：

$$
(KP)(B) = \mathbb{E}_Q\bigl[L(X)\,\mathbf{1}_B(Y)\bigr]
  = \mathbb{E}_Q\Bigl[\mathbb{E}_Q\bigl[L(X)\mid Y\bigr]\,\mathbf{1}_B(Y)\Bigr].
$$

由此得输出似然比精确等于条件期望：$\frac{\mathrm{d}(KP)}{\mathrm{d}(KQ)}(Y) = \mathbb{E}_Q[L(X)\mid Y]$（$KQ$-a.s.）。对凸函数 $f$ 应用条件 Jensen 不等式再取外层期望：

$$
\begin{aligned}
D_f(KP\|KQ) &= \mathbb{E}_Q\Bigl[f\bigl(\mathbb{E}_Q[L(X)\mid Y]\bigr)\Bigr] \\
  &\le \mathbb{E}_Q\Bigl[\mathbb{E}_Q\bigl[f(L(X))\mid Y\bigr]\Bigr]
   = \mathbb{E}_Q[f(L(X))] = D_f(P\|Q).
\end{aligned}
$$

对 Markov 链 $U\to X\to Y$，将输入 $(U,X)$ 经通道 $(u,x)\mapsto (u,Y)$ 映射，对 $P=P_{U,X}$ 与 $Q=P_U\otimes P_X$ 应用 $D_{\mathrm{KL}}$ 的 (6.2) 立得 $I(U;Y)\le I(U;X)$。

(2) 先对有限离散支集概率向量 $p,q\in\Delta_m^+$ 证明 $\mathrm{KL}(p\|q)\ge \frac{1}{2}\|p-q\|_1^2 = 2\mathrm{TV}(p,q)^2$。考虑负熵函数 $h(r)\coloneqq\sum_{i=1}^m r_i\log r_i$，其梯度 $(\nabla h(r))_i = \log r_i + 1$，Hessian 为对角阵 $\nabla^2 h(r)=\operatorname{diag}(1/r_1,\dots,1/r_m)$。由二阶 Taylor 中值定理，存在 $\tilde{r}=(1-\theta)q+\theta p\in\Delta_m^+$（$\theta\in[0,1]$）使

$$
\mathrm{KL}(p\|q) = h(p) - h(q) - \langle\nabla h(q), p-q\rangle
  = \frac{1}{2}(p-q)^T \nabla^2 h(\tilde{r})(p-q)
  = \frac{1}{2}\sum_{i=1}^m \frac{(p_i - q_i)^2}{\tilde{r}_i}.
$$

应用 Cauchy–Schwarz 不等式并利用 $\sum_{i=1}^m \tilde{r}_i = 1$：

$$
\|p - q\|_1^2 = \left(\sum_{i=1}^m \sqrt{\tilde{r}_i}\,\frac{|p_i-q_i|}{\sqrt{\tilde{r}_i}}\right)^2
  \le \left(\sum_{i=1}^m \tilde{r}_i\right)\left(\sum_{i=1}^m \frac{(p_i-q_i)^2}{\tilde{r}_i}\right)
  = 2\,\mathrm{KL}(p\|q).
$$

由于 $\mathrm{TV}(p,q)=\frac{1}{2}\|p-q\|_1$，即得 $\mathrm{TV}(p,q)^2\le \frac{1}{2}\mathrm{KL}(p\|q)$。对一般测度 $P,Q$，任取可测事件 $A$ 并令二值通道 $T(x)=\mathbf{1}_A(x)$，由刚证的有限情形与 (1) 的 DPI 得

$$
|P(A) - Q(A)|^2 = \mathrm{TV}(T_\# P,\, T_\# Q)^2 \le \frac{1}{2}\mathrm{KL}(T_\# P \| T_\# Q) \le \frac{1}{2}\mathrm{KL}(P\|Q),
$$

对所有可测集 $A$ 取上确界即证 (6.3)。 $\blacksquare$

#### 例 6.3（KL 张量化与等方差高斯闭式散度）

对独立乘积测度 $P^{\otimes n}$ 与 $Q^{\otimes n}$，似然比化为乘积，取对数后化为求和，故 KL 散度具有**精确可加（张量化）性质**：

$$
\mathrm{KL}\bigl(P^{\otimes n} \| Q^{\otimes n}\bigr) = n\,\mathrm{KL}(P\|Q).
$$

（相反，总变差距离 $\mathrm{TV}$ 对乘积测度并无简洁闭式，因此实践中总是先用 Pinsker 不等式 (6.3) 把 $\mathrm{TV}(P^{\otimes n}, Q^{\otimes n})$ 转化为 $\sqrt{\frac{n}{2}\mathrm{KL}(P\|Q)}$。）特别地，对两个同协方差多元高斯分布 $P_k=\mathcal{N}(\mu_k, \sigma^2 I_d)$（$k=1,2$），直接求期望得

$$
\mathrm{KL}(P_1^{\otimes n} \| P_2^{\otimes n})
  = n\,\mathbb{E}_{P_1}\!\left[\frac{\|X-\mu_2\|_2^2 - \|X-\mu_1\|_2^2}{2\sigma^2}\right]
  = \frac{n\|\mu_1 - \mu_2\|_2^2}{2\sigma^2}.
$$

当 $\mathrm{KL}(P\|Q)$ 较大（如超过 $2$）时，Pinsker 界 $\sqrt{\mathrm{KL}/2}$ 超过 $1$ 而失去意义；此时借助 Hellinger 亲和度与 Bretagnolle–Huber 不等式在 KL 散度有限时可获得严格小于 $1$ 的总变差控制。

> [!IMPORTANT] 命题 6.4（Hellinger 张量化与 Bretagnolle–Huber 不等式）
> 对任意具有公共支配测度 $\mu$（密度 $p,q$）的概率测度 $P,Q$，记 Hellinger 亲和度 $A(P,Q)\coloneqq\int\sqrt{p q}\,\mathrm{d}\mu = 1 - H^2(P,Q)$。则：
>
> 1. $A(P^{\otimes n}, Q^{\otimes n}) = A(P,Q)^n$，且 $H^2(P,Q) \le \mathrm{TV}(P,Q) \le \sqrt{1 - A(P,Q)^2}$；
> 2. **Bretagnolle–Huber 不等式**：$1 - \mathrm{TV}(P,Q) \ge \frac{1}{2}\exp\bigl(-\mathrm{KL}(P\|Q)\bigr)$。

**证明.** (1) 亲和度在乘积空间上按 Fubini 定理拆分为 $n$ 重一维积分之积即得 $A(P^{\otimes n}, Q^{\otimes n}) = A(P,Q)^n$。由 $(\sqrt p-\sqrt q)^2\le|p-q|$ 积分得 $H^2(P,Q)\le\mathrm{TV}(P,Q)$。再由 Cauchy–Schwarz 不等式，

$$
\begin{aligned}
\mathrm{TV}(P,Q) &= \frac{1}{2}\int |\sqrt{p}-\sqrt{q}|\,(\sqrt{p}+\sqrt{q})\,\mathrm{d}\mu \\
  &\le \frac{1}{2}\left(\int(\sqrt{p}-\sqrt{q})^2\,\mathrm{d}\mu\right)^{1/2}\left(\int(\sqrt{p}+\sqrt{q})^2\,\mathrm{d}\mu\right)^{1/2}
   = \sqrt{1 - A(P,Q)^2}.
\end{aligned}
$$

(2) 利用 $\min(p,q)+\max(p,q)=p+q$ 与 $\max(p,q)-\min(p,q)=|p-q|$，积分得 $\int\min(p,q)\,\mathrm{d}\mu = 1-\mathrm{TV}(P,Q)$ 及 $\int\max(p,q)\,\mathrm{d}\mu = 1+\mathrm{TV}(P,Q)$。由 $\min(p,q)\max(p,q)=pq$ 与 Cauchy–Schwarz 不等式，立得 $A(P,Q)^2 \le (1-\mathrm{TV}(P,Q))(1+\mathrm{TV}(P,Q)) = 1 - \mathrm{TV}(P,Q)^2$。再对凹函数 $\log$ 与随机变量 $\sqrt{q/p}$ 应用 Jensen 不等式：

$$
2\log A(P,Q) = 2\log\mathbb{E}_P\bigl[\sqrt{q/p}\bigr] \ge 2\,\mathbb{E}_P\bigl[\log\sqrt{q/p}\bigr] = -\mathrm{KL}(P\|Q),
$$

即 $A(P,Q)^2 \ge \exp(-\mathrm{KL}(P\|Q))$。结合初等不等式 $\sqrt{1-x}\le 1-\frac{x}{2}$（$x\in[0,1]$），得 $\mathrm{TV}(P,Q)\le \sqrt{1-e^{-\mathrm{KL}(P\|Q)}} \le 1-\frac{1}{2}e^{-\mathrm{KL}(P\|Q)}$，移项即证。 $\blacksquare$

## 6.2 极小极大下界、非参数统计与计算–统计间隙

### 6.2.1 Le Cam、Fano 与 Assouad 极小极大下界

设统计模型族为 $\{P_\theta : \theta\in\Theta\}$，参数空间配半度量 $\rho$，观测样本 $X\sim P_\theta$（例如 $n$ 个独立同分布观测的联合分布 $P_\theta^{\otimes n}$）。

> [!NOTE] 定义 6.5（极小极大风险）
> 以平方距离为损失，定义该统计估计问题的**极小极大风险**为
>
> $$
> \mathfrak{M}(\Theta, \rho^2)
>   \coloneqq \inf_{\widehat\theta}\ \sup_{\theta\in\Theta}\ \mathbb{E}_{P_\theta}\bigl[\rho(\widehat\theta(X), \theta)^2\bigr], \tag{6.4}
> $$
>
> 其中外层下确界遍历一切可测估计量 $\widehat\theta$。若从 $\Theta$ 中抽取两两间距至少为 $2a$ 的有限离散假设集 $\{\theta_1,\dots,\theta_M\}$，对任一估计量 $\widehat\theta$ 定义最近邻检验器 $\Psi(X) \coloneqq \operatorname*{arg\,min}_{j}\rho(\widehat\theta(X),\theta_j)$，则只要检验出错（$\Psi(X)\neq j$），由三角不等式必有 $\rho(\widehat\theta(X),\theta_j)\ge a$，从而由 Markov 不等式立得**估计到检验的归约不等式**：
>
> $$
> \mathfrak{M}(\Theta, \rho^2)
>   \ge a^2 \inf_{\Psi}\ \frac{1}{M}\sum_{j=1}^{M} P_{\theta_j}\bigl(\Psi(X)\neq j\bigr), \tag{6.5}
> $$
>
> 其中右端平均值即均匀先验下的最小**识别错误率**。

基于式 (6.5)，按候选假设的几何排布方式（两点、多点包装与符号超立方体），分别诞生了统计信息论的三大下界定理。

> [!IMPORTANT] 定理 6.6（Le Cam 两点法与 Fano 多元极小极大下界）
> 1. **Le Cam 两点法**：若存在 $\theta_0,\theta_1\in\Theta$ 满足 $\rho(\theta_0,\theta_1)\ge 2a$，则
>
> $$
> \mathfrak{M}(\Theta, \rho^2) \ge \frac{a^2}{2}\Bigl(1 - \mathrm{TV}(P_{\theta_0}, P_{\theta_1})\Bigr). \tag{6.6}
> $$
> 2. **Fano 不等式与多元下界**：设 $J\sim\mathrm{Unif}\{1,\dots,M\}$（$M\ge 2$），给定 $J=j$ 时观测 $X\sim P_{\theta_j}$，且两两满足 $\rho(\theta_j,\theta_k)\ge 2a$（$j\neq k$）。则任意检验器 $\Psi(X)$ 的错误率 $p_e \coloneqq {\mathbb{P}}(\Psi(X)\neq J)$ 满足
>
> $$
> p_e \ge 1 - \frac{I(J; X) + \log 2}{\log M},
>     \qquad
>     \mathfrak{M}(\Theta, \rho^2) \ge a^2\left(1 - \frac{I(J;X) + \log 2}{\log M}\right). \tag{6.7}
> $$
>
>   进一步，对任意支配所有 $P_{\theta_j}$ 的参考测度 $Q$，互信息满足如下两条便于计算的上界（后者由特取 $Q=\bar{P}\coloneqq\frac{1}{M}\sum_{k=1}^M P_{\theta_k}$ 得到）：
>
> $$
> \begin{aligned}
>     I(J; X) &\le \frac{1}{M}\sum_{j=1}^{M} \mathrm{KL}(P_{\theta_j} \| Q), \\
>     I(J; X) &\le \frac{1}{M^2}\sum_{j,k=1}^{M}\mathrm{KL}(P_{\theta_j}\|P_{\theta_k})
>     \le \max_{j,k}\mathrm{KL}(P_{\theta_j}\|P_{\theta_k}).
>   \end{aligned} \tag{6.8}
> $$

**证明.** (1) 在归约式 (6.5) 中取 $M=2$。对任一二元检验器 $\Psi$，记判为 $1$ 的区域为 $A \coloneqq \{x : \Psi(x)=1\}$，则两类错误概率之和为

$$
P_{\theta_0}(A) + P_{\theta_1}(A^c)
  = 1 - \bigl(P_{\theta_1}(A) - P_{\theta_0}(A)\bigr)
  \ge 1 - \sup_B |P_{\theta_1}(B) - P_{\theta_0}(B)|
  = 1 - \mathrm{TV}(P_{\theta_0}, P_{\theta_1}).
$$

乘以 $\frac{a^2}{2}$ 即得 (6.6)。

(2) 引入错误指示变量 $E \coloneqq \mathbf{1}\{\Psi(X)\neq J\}\in\{0,1\}$，则 ${\mathbb{P}}(E=1)=p_e$。令 $\widehat{J}\coloneqq\Psi(X)$，对三元组 $(J,E,\widehat{J})$ 应用条件熵链式法则两次：

$$
H(J\mid \widehat{J}) + H(E\mid J,\widehat{J}) = H(J,E\mid\widehat{J}) = H(E\mid\widehat{J}) + H(J\mid E,\widehat{J}).
$$

一方面，给定 $(J,\widehat{J})$ 后 $E$ 完全确定，故 $H(E\mid J,\widehat{J})=0$；另一方面，条件作用不增熵，$H(E\mid\widehat{J})\le H(E)\le \log 2$。再按 $E\in\{0,1\}$ 展开 $H(J\mid E,\widehat{J})$：当 $E=0$ 时必有 $J=\widehat{J}$，条件熵为 $0$；当 $E=1$ 时 $J$ 至多在剩余 $M-1$ 个指标中取值，故条件熵至多为 $\log(M-1)\le \log M$。于是

$$
H(J\mid \widehat{J}) \le H(E) + p_e\log(M-1) \le \log 2 + p_e\log M.
$$

结合 $J\to X\to\widehat{J}$ 的数据处理不等式 $I(J;\widehat{J})\le I(J;X)$（即 $H(J\mid\widehat{J}) = H(J) - I(J;\widehat{J}) \ge \log M - I(J;X)$），整理移项立得 (6.7)。

最后证 (6.8)：记混合边缘分布 $\bar{P} \coloneqq \frac{1}{M}\sum_{j=1}^M P_{\theta_j}$。展开对数似然比 $\log\frac{\mathrm{d} P_{\theta_j}}{\mathrm{d} Q} = \log\frac{\mathrm{d} P_{\theta_j}}{\mathrm{d}\bar{P}} + \log\frac{\mathrm{d}\bar{P}}{\mathrm{d} Q}$ 并对 $j=1,\dots,M$ 求平均：

$$
\frac{1}{M}\sum_{j=1}^M \mathrm{KL}(P_{\theta_j}\|Q)
  = \frac{1}{M}\sum_{j=1}^M \mathrm{KL}(P_{\theta_j}\|\bar{P}) + \mathrm{KL}(\bar{P}\|Q)
  = I(J;X) + \mathrm{KL}(\bar{P}\|Q) \ge I(J;X).
$$

而取 $Q=\bar{P}$ 并对凸函数 $Q'\mapsto \mathrm{KL}(P_{\theta_j}\|Q')$ 用 Jensen 不等式即得第二条上界。 $\blacksquare$

对于按坐标可加的高维参数空间（如 ${\mathbb{R}}^d$ 中的欧氏平方损失），Assouad 方法将 $d$ 维估计直接拆解为 $d$ 个平行的一维 Le Cam 两点检验，简洁地导出精确维数依赖。

> [!IMPORTANT] 定理 6.7（Assouad 超立方体引理与高维高斯均值极小极大率）
> 1. **Assouad 引理**：设参数子集 $\{\theta_v : v\in\{-1,+1\}^d\}\subseteq\Theta$ 满足按坐标加性分离条件：对一切 $u,v\in\{-1,+1\}^d$ 有 $\rho(\theta_u,\theta_v)^2 \ge 2\tau\sum_{j=1}^d \mathbf{1}\{u_j\neq v_j\}$（$\tau>0$）。记 $u\sim_j v$ 表示 $u,v$ 仅在第 $j$ 个坐标符号相反，则
>
> $$
> \mathfrak{M}(\Theta, \rho^2)
>     \ge \frac{d\tau}{4}\,\min_{1\le j\le d}\ \min_{u\sim_j v} \Bigl(1 - \mathrm{TV}(P_{\theta_u}, P_{\theta_v})\Bigr). \tag{6.9}
> $$
> 2. **高维高斯均值极小极大最优率**：设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(\theta, \sigma^2 I_d)$（$\theta\in{\mathbb{R}}^d$），则平方误差极小极大风险满足双边紧界
>
> $$
> \frac{\sigma^2 d}{16 n}
>     \le \inf_{\widehat\theta}\sup_{\theta\in{\mathbb{R}}^d}\mathbb{E}_\theta\|\widehat\theta - \theta\|_2^2
>     \le \frac{\sigma^2 d}{n}. \tag{6.10}
> $$

**证明.** (1) 任取估计量 $\widehat\theta$，定义其投影超立方体顶点 $\widehat{v}(X) \coloneqq \operatorname*{arg\,min}_{v\in\{-1,+1\}^d}\rho(\widehat\theta(X),\theta_v)$。对任意真顶点 $u$，三角不等式给出 $\rho(\theta_{\widehat{v}},\theta_u) \le \rho(\theta_{\widehat{v}},\widehat\theta) + \rho(\widehat\theta,\theta_u) \le 2\rho(\widehat\theta,\theta_u)$，故 $\rho(\widehat\theta,\theta_u)^2 \ge \frac{1}{4}\rho(\theta_{\widehat{v}},\theta_u)^2 \ge \frac{\tau}{2}\sum_{j=1}^d\mathbf{1}\{\widehat{v}_j(X)\neq u_j\}$。用均匀先验平均控制上确界，并交换关于 $u$ 与坐标 $j$ 的求和次序：

$$
\begin{aligned}
\sup_{\theta\in\Theta}\mathbb{E}_\theta[\rho(\widehat\theta,\theta)^2]
  &\ge \frac{\tau}{2}\sum_{j=1}^d \frac{1}{2^d}\sum_{u\in\{-1,+1\}^d} P_{\theta_u}\bigl(\widehat{v}_j(X)\neq u_j\bigr) \\
  &= \frac{\tau}{2}\sum_{j=1}^d \frac{1}{2^{d-1}}\sum_{u_{-j}} \frac{P_{\theta_{u^{+j}}}(\widehat{v}_j=-1) + P_{\theta_{u^{-j}}}(\widehat{v}_j=+1)}{2},
\end{aligned}
$$

其中 $u^{\pm j}$ 为固定其余坐标 $u_{-j}$ 而第 $j$ 位取 $\pm 1$ 的相邻顶点对（$u^{+j}\sim_j u^{-j}$）。对每一对相邻顶点应用 Le Cam 两点检验错误和下界 $1-\mathrm{TV}(P_{\theta_{u^{+j}}},P_{\theta_{u^{-j}}})$，立得 (6.9)。

(2) 上界直接由**样本均值** $\bar{X}_n=\frac{1}{n}\sum_{i=1}^n X_i$ 给出：$\mathbb{E}_\theta\|\bar{X}_n-\theta\|_2^2 = \frac{\sigma^2 d}{n}$。下界令 $\theta_v \coloneqq \delta v$（$v\in\{-1,+1\}^d$，$\delta>0$ 待定），则 $\|\theta_u-\theta_v\|_2^2 = 4\delta^2\sum_{j=1}^d\mathbf{1}\{u_j\neq v_j\}$，对应 $\tau = 2\delta^2$。对任一对相邻顶点 $u\sim_j v$，结合 Pinsker 不等式 (6.3) 与例 6.3 的张量化公式：

$$
\mathrm{TV}\bigl(P_{\theta_u}^{\otimes n},\, P_{\theta_v}^{\otimes n}\bigr)
  \le \sqrt{\frac{n}{2}\,\mathrm{KL}(P_{\theta_u}\|P_{\theta_v})}
  = \sqrt{\frac{n}{2}\cdot\frac{(2\delta)^2}{2\sigma^2}}
  = \frac{\delta\sqrt{n}}{\sigma}.
$$

取 $\delta \coloneqq \frac{\sigma}{2\sqrt{n}}$ 使 $\mathrm{TV}\le \frac{1}{2}$，代入 (6.9) 即得 $\mathfrak{M}_n \ge \frac{d(2\delta^2)}{4}\bigl(1-\frac{1}{2}\bigr) = \frac{d\delta^2}{4} = \frac{\sigma^2 d}{16 n}$，证得 (6.10)。 $\blacksquare$

#### 例 6.8（$16$ 次抛币的精确极小极大估计与最不利先验）

对 $S\sim\mathrm{Binomial}(16,p)$（$p\in[0,1]$），样本比例 $\widehat{p}=S/16$ 的最大平方风险为 $\max_p\frac{p(1-p)}{16}=\frac{1}{64}=0.015625$。考察平滑估计 $\delta_a(S)=\frac{S+a}{16+2a}$，其风险为 $\frac{16p(1-p)+a^2(1-2p)^2}{(16+2a)^2}$。利用恒等式 $(1-2p)^2=1-4p(1-p)$，令 $a=2$ 即得处处恒定的风险 $R(p,\delta_2)\equiv \frac{4}{20^2}=\frac{1}{100}$。进一步，取 $\mathrm{Beta}(2,2)$ 先验 $\pi(p)=6p(1-p)$，其 Bayes 后验均值恰好是 $\mathbb{E}[p\mid S=s]=\frac{s+2}{20}=\delta_2(s)$。因此任何估计量的最坏风险均至少等于其在该先验下的 Bayes 平均风险，后者又至少为 $\delta_2$ 的常数风险 $\frac{1}{100}$——由此确定整个问题的极小极大值恰为 $0.01$。

### 6.2.2 非参数统计与 Hölder / Sobolev 类上的极小极大最优率

当未知密度或回归函数不再落于有限维参数族，而仅假定属于某种无限维光滑函数空间时，误差收敛率不再是经典参数速率 $O(n^{-1})$，而是由光滑阶数 $\beta$ 与输入维数 $d$ 共同决定的非参数极小极大速率。

> [!NOTE] 定义 6.9（Hölder 光滑类与 Sobolev 函数类）
> 设 $\beta > 0$，记 $s \coloneqq \lfloor\beta\rfloor$（当 $\beta\in{\mathbb{N}}$ 时取 $s = \beta - 1$），$L > 0$。
>
> 1. **Hölder 类** $\Sigma(\beta, L)$：由 $[0,1]^d$ 上所有 $s$ 阶连续可微、各阶偏导一致有界且最高阶偏导满足 $(\beta-s)$-Hölder 条件的函数构成：对任意多重指标 $|\alpha|\le s$ 与 $x\in[0,1]^d$ 皆有 $\bigl|D^\alpha f(x)\bigr| \le L$，且对任意 $|\alpha|=s$ 与 $x,y\in[0,1]^d$ 皆有
>
> $$
> \bigl|D^\alpha f(x) - D^\alpha f(y)\bigr| \le L\|x - y\|_2^{\beta - s}.
> $$
> 2. **$L^2$-Sobolev 椭球** $W^{\beta,2}(L)$：在周期域 $[0,1]^d$ 上，由 Fourier 系数满足加权平方和有界 $\sum_{k\in{\mathbb{Z}}^d} (1 + \|k\|_2^{2\beta})|\widehat{f}_k|^2 \le L^2$ 的函数构成（对接卷三第 15 章与本卷卷十第 9 章 Sobolev 空间）。

核密度估计与局部多项式回归分别针对密度估计与非参数回归给出了匹配下界的最优上界构造。

> [!IMPORTANT] 命题 6.10（核密度估计（KDE）与局部多项式回归）
> 1. **核密度估计**（Kernel Density Estimation, KDE）：设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} f$，其中密度 $f$ 在 ${\mathbb{R}}^d$ 上满足与定义 6.9(1) 相同的 $\Sigma(\beta, L)$ 光滑与有界条件。选取带宽 $h > 0$ 与满足 $\int_{{\mathbb{R}}^d} K(u)\,\mathrm{d} u = 1$、$\int_{{\mathbb{R}}^d} K(u)^2\,\mathrm{d} u < \infty$、$\beta$ 阶绝对矩有限 $\int_{{\mathbb{R}}^d}\|u\|_2^\beta |K(u)|\,\mathrm{d} u < \infty$ 且 $1\le |\alpha|\le s$ 阶矩全为零的 $s$ 阶核函数 $K$，其中 $s = \lceil\beta\rceil - 1$ 如定义 6.9 所示，构造估计量
>
> $$
> \widehat{f}_h(x) \coloneqq \frac{1}{n h^d}\sum_{i=1}^n K\!\left(\frac{x - X_i}{h}\right).
> $$
>
>   作 $s$ 阶 Taylor 展开并用 Hölder 条件控制余项得 $\bigl|\mathbb{E}[\widehat{f}_h(x)] - f(x)\bigr| = O(L h^\beta)$，独立同分布方差满足 $\operatorname{Var}(\widehat{f}_h(x)) = O\bigl((n h^d)^{-1}\bigr)$。平衡平方偏差与方差 $h^{2\beta} \asymp (n h^d)^{-1}$ 得最优带宽 $h^* \asymp n^{-1/(2\beta+d)}$，从而逐点均方误差达到
>
> $$
> \mathbb{E}\bigl[(\widehat{f}_{h^*}(x) - f(x))^2\bigr] = O\!\left(n^{-\frac{2\beta}{2\beta + d}}\right)
> $$
>
>   （若 $f$ 与 $K$ 均具紧支集，积分均方误差 $\mathbb{E}\bigl[\|\widehat{f}_{h^*} - f\|_{L^2}^2\bigr]$ 亦达同阶速率）。
> 2. **局部多项式回归**（Local Polynomial Regression）：设 $[0,1]^d$ 上的独立同分布回归观测 $(X_i, Y_i)_{i=1}^n$ 满足 $Y_i = f(X_i) + \varepsilon_i$，其中 $f\in\Sigma(\beta,L)$，噪声满足 $\mathbb{E}[\varepsilon_i\mid X_i]=0$ 与 $\operatorname{Var}(\varepsilon_i\mid X_i)\le\sigma^2$，且设计点 $X_i$ 的边缘密度 $p_X$ 在 $[0,1]^d$ 上满足一致双边正界 $0 < p_{\min} \le p_X(x) \le p_{\max} < \infty$。选取紧支有界且在原点某球邻域内一致为正的非负核函数 $K$，如箱核或 Epanechnikov 核，在每个查询点 $x\in[0,1]^d$ 处用核权重 $K_h(X_i - x) \coloneqq h^{-d} K\bigl(\frac{X_i - x}{h}\bigr)$ 拟合 $s$ 阶局部加权多项式：
>
> $$
> \begin{aligned}
> \widehat{a}(x)
>     &\coloneqq \operatorname*{arg\,min}_{a} \sum_{i=1}^n \left(Y_i - \sum_{|\alpha|\le s} a_\alpha (X_i - x)^\alpha\right)^2 K_h(X_i - x), \\
>     \widehat{f}_h(x) &\coloneqq \widehat{a}_0(x).
> \end{aligned}
> $$
>
>   为使各阶尺度可比，以 $u_i=(X_i-x)/h$ 的单项式向量 $b(u_i)=(u_i^\alpha)_{|\alpha|\le s}$ 作基，常数项不变。若归一化设计阵 $n^{-1}\sum_i K_h(X_i-x)b(u_i)b(u_i)^T$ 的最小特征值低于一个充分小的固定正阈值，便令估计值为零。当 $s=0$ 时得到带此保护的 **Nadaraya–Watson 核回归**，其在边界处对 $\beta\le1$ 的函数仍有 $O(h^\beta)$ 偏差。对更光滑的函数，局部常数拟合在边界处通常有一阶偏差；采用相应的 $s\ge1$ 阶多项式可消去至 $s$ 阶的 Taylor 项，使偏差保持为 $O(h^\beta)$。取 $h^*\asymp n^{-1/(2\beta+d)}$，积分均方误差为 $O(n^{-2\beta/(2\beta+d)})$。

运用本节已证的 Assouad 超立方体引理（定理 6.7），即可证明 $n^{-2\beta/(2\beta+d)}$ 在极小极大意义下不可逾越。

> [!IMPORTANT] 定理 6.11（Hölder 光滑类上的非参数极小极大最优率）
> 考虑 $[0,1]^d$ 上的非参数高斯回归模型 $Y_i = f(X_i) + \varepsilon_i$（$X_i\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Unif}([0,1]^d)$，$\varepsilon_i\stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(0,\sigma^2)$ 独立于 $X_i$，$f\in\Sigma(\beta,L)$）。存在仅依赖于 $(\beta,d,L,\sigma)$ 的正常数 $c_1, c_2 > 0$，使对所有样本量 $n\ge 1$，$L^2$ 平方损失下的极小极大风险均满足双边紧界
>
> $$
> c_1\, n^{-\frac{2\beta}{2\beta + d}}
>   \le \inf_{\widehat{f}}\ \sup_{f\in\Sigma(\beta, L)}\ \mathbb{E}_f\bigl[\|\widehat{f} - f\|_{L^2([0,1]^d)}^2\bigr]
>   \le c_2\, n^{-\frac{2\beta}{2\beta + d}}. \tag{6.11}
> $$
>
> （对 $L^2$-Sobolev 椭球 $W^{\beta,2}(L)$ 以及 $[0,1]^d$ 上相应光滑类中的密度估计（密度类取 $L>1$，使其包含均匀密度的非平凡扰动），同样成立精确极小极大率 $\Theta\bigl(n^{-2\beta/(2\beta+d)}\bigr)$。）

**利用 Assouad 引理的完整下界证明.** 上界由命题 6.10(2) 的截断局部多项式回归给出：均匀设计满足 $p_X\equiv 1$，对每个固定查询点，归一化的局部加权设计阵以 $1 - O(e^{-c n h^d})$ 的概率一致良态，极小概率病态事件上借助 $\Sigma(\beta,L)$ 的一致界 $\|f\|_\infty\le L$ 仅贡献 $O(L^2 e^{-c n h^d}) = o(n^{-2\beta/(2\beta+d)})$；而对有界小样本量，零估计量 $\widehat{f}\equiv 0$ 亦直接具有有限风险上界 $L^2$。下证匹配下界。固定光滑紧支隆起函数 $\phi\in C_c^\infty\bigl((-\frac{1}{2},\frac{1}{2})^d\bigr)$（非恒为零），并令分辨率整数 $m\ge 1$ 待定。将单位超立方体 $[0,1]^d$ 均匀划分为 $M \coloneqq m^d$ 个边长为 $1/m$ 的互不相交小立方体，记其中心为 $x_1,\dots,x_M$。在每个小块上构造缩放置位隆起函数

$$
\psi_j(x) \coloneqq c_0\, m^{-\beta}\, \phi\bigl(m(x - x_j)\bigr), \qquad j = 1,\dots,M.
$$

对任意符号顶点 $\omega\in\{-1,+1\}^M$，定义候选函数 $f_\omega(x) \coloneqq \sum_{j=1}^M \omega_j \psi_j(x)$。因为各 $\psi_j$ 支集互不相交，对一切 $|\alpha|\le s$ 有 $|D^\alpha\psi_j(x)| \le c_0 m^{-(\beta-|\alpha|)}\|D^\alpha\phi\|_\infty \le c_0\|D^\alpha\phi\|_\infty$，且对任意 $|\alpha|=s$ 其 $(\beta-s)$-Hölder 半范数由 $c_0 m^{-(\beta-s)}\cdot m^{\beta-s}\|\phi\|_{\Sigma(\beta)} = c_0\|\phi\|_{\Sigma(\beta)}$ 一致控制；故取充分小的常数 $c_0 = c_0(\beta,d,L) > 0$ 即保证全部 $2^M$ 个函数 $f_\omega \in \Sigma(\beta, L)$。

计算任意两顶点 $\omega,\omega'\in\{-1,+1\}^M$ 的 $L^2$ 距离平方：由支集不相交与变量替换 $u = m(x - x_j)$（$\mathrm{d} x = m^{-d}\mathrm{d} u$），

$$
\begin{aligned}
\|f_\omega - f_{\omega'}\|_{L^2}^2
  &= \sum_{j=1}^M 4\mathbf{1}\{\omega_j\neq\omega'_j\}\int_{[0,1]^d}\psi_j(x)^2\,\mathrm{d} x \\
  &= 4 c_0^2 \|\phi\|_{L^2}^2\, m^{-2\beta - d} \sum_{j=1}^M \mathbf{1}\{\omega_j\neq\omega'_j\},
\end{aligned}
$$

故满足定理 6.7(1) 的加性分离条件，参数 $\tau = 2 c_0^2 \|\phi\|_{L^2}^2\, m^{-2\beta-d}$。另一方面，对仅在第 $j$ 位不同的相邻顶点 $\omega\sim_j\omega'$，由例 6.3（对设计点 $X_{1:n}$ 取条件期望）算得 $n$ 样本联合分布的 KL 散度为

$$
\mathrm{KL}\bigl(P_{f_\omega}^{\otimes n} \Vert P_{f_{\omega'}}^{\otimes n}\bigr)
  = \frac{n}{2\sigma^2}\,\mathbb{E}\bigl[(f_\omega(X) - f_{\omega'}(X))^2\bigr]
  = \frac{2 n c_0^2 \|\phi\|_{L^2}^2}{\sigma^2}\, m^{-2\beta - d}.
$$

选取分辨率 $m \coloneqq \bigl\lceil \bigl(\frac{4 n c_0^2 \|\phi\|_{L^2}^2}{\sigma^2}\bigr)^{\frac{1}{2\beta+d}} \bigr\rceil \asymp n^{\frac{1}{2\beta+d}}$，则上述 KL 散度至多为 $\frac{1}{2}$，由 Pinsker 不等式 (6.3) 得 $\mathrm{TV}(P_{f_\omega}^{\otimes n}, P_{f_{\omega'}}^{\otimes n}) \le \sqrt{\frac{1}{2}\cdot\frac{1}{2}} = \frac{1}{2}$。代入 Assouad 下界 (6.9)（维度替换为 $M = m^d$）立得

$$
\begin{aligned}
\mathfrak{M}_n\bigl(\Sigma(\beta,L), \|\cdot\|_{L^2}^2\bigr)
  &\ge \frac{M \tau}{4}\!\left(1 - \frac{1}{2}\right)
   = \frac{c_0^2 \|\phi\|_{L^2}^2}{4}\, m^d \cdot m^{-2\beta - d} \\
  &= \frac{c_0^2 \|\phi\|_{L^2}^2}{4}\, m^{-2\beta}
   \asymp n^{-\frac{2\beta}{2\beta + d}},
\end{aligned}
$$

（亦可由 Varshamov–Gilbert 引理抽取间距 $\ge M/4$ 的指数级子集直接套用定理 6.6 的 Fano 不等式导出同阶下界）。 $\blacksquare$

式 (6.11) 定量揭示了高维非参数统计中的**维数灾难**：当维数 $d$ 增大时，指数 $\frac{2\beta}{2\beta+d}$ 急剧趋近于零，若无额外低维结构假设（如第 5 章的稀疏性、低秩性或卷十第 17 章的多指标特征结构），任何算法都需要随维数指数级增长的样本量。

### 6.2.3 计算–统计间隙与低次多项式硬度

极小极大风险 (6.4) 的外层下确界遍历*所有*可测估计量，而不限制其计算时间。然而在高维结构化推断中，常存在一个介于“信息论可解”与“多项式时间算法可解”之间的显著鸿沟——**计算–统计间隙**（computational–statistical gap）。

> [!IMPORTANT] 命题 6.12（植入团、稀疏 PCA 间隙与低次多项式硬度判据）
> 1. **植入团（Planted Clique）与稀疏 PCA 间隙**：在随机图 $\mathbb{Q}=G(N,1/2)$ 中均匀抽取 $k$ 个顶点并补齐其间所有边，记所得分布为 $\mathbb{P}$。当 $k>2\log_2 N$ 时，零假设下 $k$ 阶团的期望数 $\binom Nk 2^{-\binom k2}$ 趋于零，故枚举即可高概率区分两种分布。谱方法在 $k$ 达到充分大常数倍的 $\sqrt N$ 时可行，而对 $k=N^{1/2-\epsilon}$（固定 $0<\epsilon<1/2$），不存在能强区分两者的多项式时间算法仍是猜想。类似的计算与统计差距也见于**稀疏主成分分析**：在高斯尖峰模型 $\Sigma=I_d+\theta vv^T$（$\|v\|_2=1,\ \|v\|_0\le s$）中，穷举支集可以利用稀疏结构；基于植入团的条件性计算下界则依赖具体的维数、稀疏度和信号强度范围。
> 2. **低次多项式似然比方法**（Low-Degree Polynomial Method）：对高维假设检验 $H_0:\mathbb{Q}$ 对 $H_1:\mathbb{P}$，记似然比 $L \coloneqq \frac{\mathrm{d}\mathbb{P}}{\mathrm{d}\mathbb{Q}}\in L^2(\mathbb{Q})$，并将 $L$ 正交投影至次数不超过 $D$ 的多元多项式子空间得到 $L^{\le D} \coloneqq \operatorname{Proj}_{\le D}(L)$。由 Hilbert 空间对偶，其去中心化范数精确刻画全部 $D$ 次以下多项式检验统计量的最优信噪比：
>
> $$
> \bigl\|L^{\le D} - 1\bigr\|_{L^2(\mathbb{Q})}
>     = \sup_{\substack{\deg(f)\le D \\ \mathbb{E}_{\mathbb{Q}}[f]=0 \\ 0<\mathbb{E}_{\mathbb{Q}}[f^2]<\infty}}
>       \frac{\mathbb{E}_{\mathbb{P}}[f]}{\sqrt{\mathbb{E}_{\mathbb{Q}}[f^2]}}. \tag{6.12}
> $$
>
>   这个恒等式只对多项式统计量的均值差作出断言，由此推测一般算法的计算难度还需额外假设。以植入团为例，将边编码为 $A_e\in\{\pm1\}$，存在的边取 $+1$。对非空边集 $H$，令 $v$ 为其端点总数，则正交 Fourier 基函数 $\chi_H=\prod_{e\in H}A_e$ 的期望恰为所有端点同时被选入团的概率 $\binom{k}{v}/\binom{N}{v}$。设 $a_{v,D}$ 为 $v$ 个标号顶点上无孤立点且边数至多 $D$ 的简单图数，于是
>
> $$
> \|L^{\le D}-1\|_{L^2(\mathbb Q)}^2
>     =\sum_{v=2}^{\min(2D,N)}a_{v,D}\,\frac{\binom{k}{v}^2}{\binom{N}{v}}.
> $$
>
>   对固定 $D$，当 $k=o(\sqrt N)$ 时各项均趋零。若 $D=O(\log N)$，则由 $a_{v,D}\le\min(2^{v^2/2},(1+v^2)^D)$ 得 $\log a_{v,D}=O(v\sqrt D\log(2D))$（按 $v\le\sqrt D$ 与否分开估计）。故在 $k\le N^{1/2-\epsilon}$ 时，总和由公比为 $N^{-2\epsilon+o(1)}$ 的几何级数控制，仍趋于零。

## 6.3 经验过程、复杂度链化、PAC–Bayes 与算法稳定性

### 6.3.1 Rademacher 复杂度、VC 维与经验过程核心

转向统计学习理论：给定独立同分布样本 $S=(Z_1,\dots,Z_n)\sim P^{\otimes n}$ 与有界损失函数类 $\mathcal{F} \subseteq [0,1]^{\mathcal{Z}}$，记总体风险 $P f \coloneqq \mathbb{E}[f(Z)]$，**经验风险** $P_n f \coloneqq \frac{1}{n}\sum_{i=1}^n f(Z_i)$。经验风险极小化（ERM）算法 $\widehat{f}\in\operatorname*{arg\,min}_{f\in\mathcal{F}} P_n f$ 的超额风险受**一致偏差** 的两倍 $2\sup_{f\in\mathcal{F}}|P f - P_n f|$ 控制。

> [!NOTE] 定义 6.13（Rademacher 复杂度、增长函数与 VC 维）
> 1. 设 $\sigma_1,\dots,\sigma_n$ 为独立均匀取自 $\{-1,+1\}$ 的 Rademacher 随机符号。函数类 $\mathcal{F}$ 在样本 $S=(z_1,\dots,z_n)$ 上的**经验 Rademacher 复杂度**定义为
>
> $$
> \widehat{\mathfrak{R}}_n(\mathcal{F}; S)
>     \coloneqq \mathbb{E}_\sigma\!\left[\sup_{f\in\mathcal{F}} \frac{1}{n}\sum_{i=1}^n \sigma_i f(z_i)\right],
>     \qquad
>     \mathfrak{R}_n(\mathcal{F}) \coloneqq \mathbb{E}_S\bigl[\widehat{\mathfrak{R}}_n(\mathcal{F}; S)\bigr]. \tag{6.13}
> $$
> 2. 对二值分类假设类 $\mathcal{H}\subseteq\{0,1\}^{\mathcal{X}}$ 与集合 $C=\{x_1,\dots,x_m\}\subseteq\mathcal{X}$，记限制集 $\mathcal{H}_C \coloneqq \{(h(x_1),\dots,h(x_m)) : h\in\mathcal{H}\}$。若 $|\mathcal{H}_C|=2^m$，称 $\mathcal{H}$ **打散** $C$。定义**增长函数** $\Pi_{\mathcal{H}}(m) \coloneqq \max_{|C|=m}|\mathcal{H}_C|$，以及**VC 维** $\operatorname{VC}(\mathcal{H}) \coloneqq \sup\{m\in{\mathbb{N}} : \Pi_{\mathcal{H}}(m)=2^m\}$。

Rademacher 复杂度直观度量函数族拟合纯随机噪声的能力。下面的核心定理借助鬼样本对称化与 Talagrand 收缩引理将其转化为有限样本高概率泛化界。

> [!IMPORTANT] 定理 6.14（对称化、Talagrand 收缩引理与 Rademacher 泛化界）
> 设 $\mathcal{F}\subseteq[0,1]^{\mathcal{Z}}$（可数或满足可测性条件），样本 $S=(Z_1,\dots,Z_n)\sim P^{\otimes n}$。
>
> 1. **对称化不等式与高概率泛化界**：期望一致偏差满足 $\mathbb{E}_S[\sup_{f\in\mathcal{F}}(Pf - P_n f)] \le 2\mathfrak{R}_n(\mathcal{F})$；进一步，对任意 $\delta\in(0,1)$，以至少 $1-\delta$ 的概率对*所有* $f\in\mathcal{F}$ 一致成立
>
> $$
> P f \le P_n f + 2\,\widehat{\mathfrak{R}}_n(\mathcal{F}; S) + 3\sqrt{\frac{\log(2/\delta)}{2n}}. \tag{6.14}
> $$
> 2. **Talagrand 收缩引理**：若 $\phi:{\mathbb{R}}\to{\mathbb{R}}$ 为 $L$-Lipschitz 函数（$|\phi(a)-\phi(b)|\le L|a-b|$），则对任意实值函数类 $\mathcal{G}$ 及样本 $S$ 皆有 $\widehat{\mathfrak{R}}_n(\phi\circ\mathcal{G}; S) \le L\,\widehat{\mathfrak{R}}_n(\mathcal{G}; S)$。

**证明.** (1) 引入独立同分布鬼样本 $S'=(Z'_1,\dots,Z'_n)\sim P^{\otimes n}$，记 $P'_n f \coloneqq \frac{1}{n}\sum_{i=1}^n f(Z'_i)$。因为 $Pf = \mathbb{E}_{S'}[P'_n f]$，先将上确界移入内层期望（Jensen 不等式）：

$$
\mathbb{E}_S\!\left[\sup_{f\in\mathcal{F}}(Pf - P_n f)\right]
  = \mathbb{E}_S\!\left[\sup_{f}\mathbb{E}_{S'}[P'_n f - P_n f]\right]
  \le \mathbb{E}_{S,S'}\!\left[\sup_{f}\frac{1}{n}\sum_{i=1}^n\bigl(f(Z'_i)-f(Z_i)\bigr)\right].
$$

对每个 $i$ 独立抛 Rademacher 符号 $\sigma_i\in\{\pm 1\}$：按 $\sigma_i=-1$ 交换 $(Z_i,Z'_i)$ 不改变 $(S,S')$ 的联合分布，同时使每项差值乘以 $\sigma_i$。于是右端等于

$$
\begin{aligned}
&\mathbb{E}_{S,S',\sigma}\!\left[\sup_{f\in\mathcal{F}}\frac{1}{n}\sum_{i=1}^n \sigma_i\bigl(f(Z'_i)-f(Z_i)\bigr)\right] \\
  &\quad \le \mathbb{E}_{S',\sigma}\!\left[\sup_f \frac{1}{n}\sum_{i=1}^n \sigma_i f(Z'_i)\right]
     + \mathbb{E}_{S,\sigma}\!\left[\sup_f \frac{1}{n}\sum_{i=1}^n (-\sigma_i) f(Z_i)\right]
   = 2\,\mathfrak{R}_n(\mathcal{F})
\end{aligned}
$$

（最后利用了 $-\sigma_i$ 与 $\sigma_i$ 同分布）。最后，注意到改变单个样本 $Z_k$ 时，$\Phi(S)\coloneqq\sup_f(Pf-P_n f)$ 与 $\widehat{\mathfrak{R}}_n(\mathcal{F};S)$ 的变动幅均不超过 $1/n$（因 $f\in[0,1]$）；分别对两者应用第 4 章的 McDiarmid 有界差分不等式（置信度各取 $1-\delta/2$）合并即得 (6.14)。

(2) 对 $n$ 个坐标逐次消去 $\phi$（只需证对最后一个坐标 $n$ 成立，其余依次递推）。固定 $\sigma_1,\dots,\sigma_{n-1}$ 与任意 $g\in\mathcal{G}$，令 $u(g) \coloneqq \sum_{i=1}^{n-1}\sigma_i \phi(g(z_i))$。对 $\sigma_n\in\{\pm 1\}$ 展开期望：

$$
\begin{aligned}
\mathbb{E}_{\sigma_n}\!\left[\sup_{g\in\mathcal{G}}\bigl(u(g) + \sigma_n \phi(g(z_n))\bigr)\right]
  &= \frac{1}{2}\sup_{g_1,g_2\in\mathcal{G}}\Bigl(u(g_1)+u(g_2)+\phi(g_1(z_n))-\phi(g_2(z_n))\Bigr) \\
  &\le \frac{1}{2}\sup_{g_1,g_2\in\mathcal{G}}\Bigl(u(g_1)+u(g_2)+L|g_1(z_n)-g_2(z_n)|\Bigr).
\end{aligned}
$$

因 $(g_1,g_2)$ 对称，绝对值可去掉（若 $g_1(z_n)<g_2(z_n)$ 则互换 $g_1,g_2$ 而不减右端），故右端恰好等于 $\mathbb{E}_{\sigma_n}[\sup_{g\in\mathcal{G}}(u(g) + \sigma_n L g(z_n))]$。依次对坐标 $n-1,\dots,1$ 重复上述步骤即得 $\widehat{\mathfrak{R}}_n(\phi\circ\mathcal{G};S)\le L\,\widehat{\mathfrak{R}}_n(\mathcal{G};S)$。 $\blacksquare$

> [!IMPORTANT] 引理 6.15（Massart 有限类引理）
> 设有限向量集 $A\subset{\mathbb{R}}^n$ 满足 $\max_{a\in A}\|a\|_2 \le R$，则其经验 Rademacher 复杂度满足
>
> $$
> \widehat{\mathfrak{R}}_n(A) \coloneqq \frac{1}{n}\,\mathbb{E}_\sigma\!\left[\max_{a\in A}\sum_{i=1}^n \sigma_i a_i\right]
>   \le \frac{R\sqrt{2\log |A|}}{n}.
> $$

**证明.** 对任意 $\lambda>0$，对凸函数 $\exp$ 应用 Jensen 不等式并将最大值放大为有限和：

$$
\begin{aligned}
\exp\!\left(\lambda\,\mathbb{E}_\sigma\max_{a\in A}\langle\sigma,a\rangle\right)
  &\le \mathbb{E}_\sigma\!\left[\max_{a\in A} e^{\lambda\langle\sigma,a\rangle}\right]
   \le \sum_{a\in A} \prod_{i=1}^n \mathbb{E}_{\sigma_i}\bigl[e^{\lambda \sigma_i a_i}\bigr] \\
  &= \sum_{a\in A} \prod_{i=1}^n \cosh(\lambda a_i)
   \le \sum_{a\in A} \exp\!\left(\frac{\lambda^2}{2}\|a\|_2^2\right)
   \le |A|\,e^{\lambda^2 R^2/2},
\end{aligned}
$$

此处使用了初等不等式 $\cosh(t)\le e^{t^2/2}$。两端取对数并除以 $\lambda$ 得 $\mathbb{E}_\sigma[\max_{a\in A}\langle\sigma,a\rangle] \le \frac{\log|A|}{\lambda} + \frac{\lambda R^2}{2}$；取最优 $\lambda = \frac{\sqrt{2\log|A|}}{R}$ 并除以 $n$ 即证。 $\blacksquare$

当函数族是无穷二分类假设族（如 ${\mathbb{R}}^d$ 中的线性半空间）时，Sauer–Shelah 引理表明只要 VC 维有限，增长函数就发生从指数 $2^m$ 到多项式 $m^V$ 的相变。

> [!IMPORTANT] 定理 6.16（Sauer–Shelah–Perles 引理与 VC 复杂度界）
> 设二分类假设类 $\mathcal{H}\subseteq\{0,1\}^{\mathcal{X}}$ 满足 $\operatorname{VC}(\mathcal{H}) \le V < \infty$。则对一切样本量 $m\ge 1$ 皆有
>
> $$
> \Pi_{\mathcal{H}}(m) \le \sum_{i=0}^{V} \binom{m}{i}, \tag{6.15}
> $$
>
> 且当 $m\ge V\ge 1$ 时有 $\sum_{i=0}^V\binom{m}{i}\le \bigl(\frac{em}{V}\bigr)^V$。结合 Massart 有限类引理，立得经验 Rademacher 复杂度上界 $\widehat{\mathfrak{R}}_n(\mathcal{H}; S) \le \sqrt{\frac{2 V\log(en/V)}{n}}$（$n\ge V\ge 1$）。

**证明.** 我们用对点数 $m$ 的数学归纳法证明更强的组合命题（Pajor 引理）：对任意有限集 $C=\{x_1,\dots,x_m\}$ 与任意假设类 $\mathcal{H}$，总有

$$
|\mathcal{H}_C| \le \bigl|\{B\subseteq C : \mathcal{H}\text{ 打散 }B\}\bigr| \tag{6.16}
$$

（约定空集 $\emptyset$ 恒被任意非空 $\mathcal{H}$ 打散）。当 $m=1$ 时：若 $|\mathcal{H}_C|=1$ 则至少打散 $\emptyset$；若 $|\mathcal{H}_C|=2$ 则同时打散 $\emptyset$ 与 $C$，故 (6.16) 成立。

设 (6.16) 对 $m-1$ 点成立，考察 $C=\{x_1,\dots,x_m\}$ 并令 $C'\coloneqq\{x_2,\dots,x_m\}$。将 $\mathcal{H}_C$ 按在 $x_1$ 上是否同时出现 $0$ 和 $1$ 拆为两个投影集合：

$$
\begin{aligned}
Y_0 &\coloneqq \bigl\{y'\in\{0,1\}^{m-1} : (0,y')\in\mathcal{H}_C \text{ 或 } (1,y')\in\mathcal{H}_C\bigr\} = \mathcal{H}_{C'}, \\
  Y_1 &\coloneqq \bigl\{y'\in\{0,1\}^{m-1} : (0,y')\in\mathcal{H}_C \text{ 且 } (1,y')\in\mathcal{H}_C\bigr\}.
\end{aligned}
$$

显然每个只出现一次的 $y'$ 贡献 $1$，成对出现的 $y'\in Y_1$ 贡献 $2$，故精确有 $|\mathcal{H}_C| = |Y_0| + |Y_1|$。对 $Y_0=\mathcal{H}_{C'}$ 直接套用归纳假设：

$$
|Y_0| \le \bigl|\{B\subseteq C' : \mathcal{H}\text{ 打散 }B\}\bigr|
  = \bigl|\{B\subseteq C : x_1\notin B,\ \mathcal{H}\text{ 打散 }B\}\bigr|.
$$

对 $Y_1$，构造子族 $\mathcal{H}' \coloneqq \{h\in\mathcal{H} : \exists h'\in\mathcal{H}\text{ 在 }C'\text{ 上与 }h\text{ 一致且 }h'(x_1)=1-h(x_1)\}$，则 $Y_1 = \mathcal{H}'_{C'}$。关键在于：若 $\mathcal{H}'$ 打散某子集 $B\subseteq C'$，则因 $\mathcal{H}'$ 内任意标记在 $x_1$ 上均可自由取 $0$ 或 $1$，故 $\mathcal{H}'$（从而 $\mathcal{H}$）必同时打散 $B\cup\{x_1\}$。对 $\mathcal{H}'$ 与 $C'$ 应用归纳假设：

$$
|Y_1| = |\mathcal{H}'_{C'}|
  \le \bigl|\{B\subseteq C' : \mathcal{H}'\text{ 打散 }B\}\bigr|
  \le \bigl|\{B\subseteq C : x_1\in B,\ \mathcal{H}\text{ 打散 }B\}\bigr|.
$$

将两不等式相加即得 $|\mathcal{H}_C| = |Y_0| + |Y_1| \le |\{B\subseteq C : \mathcal{H}\text{ 打散 }B\}|$，归纳完毕。既然 $\operatorname{VC}(\mathcal{H})\le V$，任何被 $\mathcal{H}$ 打散的 $B\subseteq C$ 必满足 $|B|\le V$，故此类子集总数至多为 $\sum_{i=0}^V\binom{m}{i}$，证得 (6.15)。对 $m\ge V\ge 1$，因 $(\frac{V}{m})^V\sum_{i=0}^V\binom{m}{i} \le \sum_{i=0}^m\binom{m}{i}(\frac{V}{m})^i = (1+\frac{V}{m})^m \le e^V$，即得 $(\frac{em}{V})^V$。最后由引理 6.15，有限集 $A=\mathcal{H}_S\subseteq [0,1]^n$ 满足 $R\le\sqrt{n}$ 与 $|A|\le (\frac{en}{V})^V$，故 $\widehat{\mathfrak{R}}_n(\mathcal{H};S)\le \frac{\sqrt{n}}{n}\sqrt{2 V\log(en/V)} = \sqrt{\frac{2 V\log(en/V)}{n}}$。 $\blacksquare$

#### 例 6.17（大间隔线性分类器的维数无关泛化界）

考虑 ${\mathbb{R}}^d$ 上的线性分类器 $x\mapsto\operatorname{sign}(\langle w,x\rangle)$（$\|w\|_2\le B$，样本满足 $\|x_i\|_2\le R$）与斜坡（ramp）间隔损失 $\phi_\gamma(u) \coloneqq \min\bigl(1,\max(0, 1 - u/\gamma)\bigr)$（间隔参数 $\gamma>0$）。一方面，$\phi_\gamma(y\langle w,x\rangle)\ge \mathbf{1}\{y\langle w,x\rangle \le 0\}$ 控制 $0\text{--}1$ 分类误差；另一方面，$\phi_\gamma$ 是 $\frac{1}{\gamma}$-Lipschitz 函数。联合定理 6.14（收缩引理）与题6.2 的单位球复杂度界 $\frac{BR}{\sqrt{n}}$，立得以至少 $1-\delta$ 概率一致成立的**大间隔泛化界**：

$$
{\mathbb{P}}\bigl(Y\langle w,X\rangle \le 0\bigr)
  \le \frac{1}{n}\sum_{i=1}^n \phi_\gamma(Y_i\langle w,X_i\rangle) + \frac{2 B R}{\gamma\sqrt{n}} + 3\sqrt{\frac{\log(2/\delta)}{2n}}.
$$

与 VC 维界 $O(\sqrt{d/n})$ 截然不同，该界完全不含环境维数 $d$，解释了支持向量机与核方法在高维乃至无穷维空间中的稳健泛化。

Rademacher 复杂度与 VC 维是现代**经验过程理论**（empirical process theory）在有限样本下的体现。从渐近一致大数定律到中心极限定理，以及从粗尺度并界到多尺度链化与局部化快收敛率，构成经验过程分析的四大核心支柱。

> [!NOTE] 定义 6.18（Glivenko–Cantelli 类与 Donsker 类）
> 设 $Z_1,\dots,Z_n\stackrel{\mathrm{i.i.d.}}{\sim} P$，对实值函数类 $\mathcal{F}$ 定义**经验过程** $\mathbb{G}_n(f) \coloneqq \sqrt{n}(P_n f - P f)$（$f\in\mathcal{F}$）。
>
> 1. **$P$-Glivenko–Cantelli（GC）类**：若一致大数定律成立，即 $\sup_{f\in\mathcal{F}}|P_n f - P f| \to 0$（依概率或几乎必然），称 $\mathcal{F}$ 为 $P$-GC 类。对有界函数类，$\mathcal{F}$ 是 $P$-GC 类当且仅当 $\mathfrak{R}_n(\mathcal{F})\to 0$（由对称化与反对称化界）。
> 2. **$P$-Donsker 类**：若函数空间过程 $\mathbb{G}_n$ 在有界函数空间 $\ell^\infty(\mathcal{F})$ 上弱收敛（$\mathbb{G}_n \rightsquigarrow \mathbb{G}_P$）至一个紧（tight）的零均值高斯过程 $\mathbb{G}_P$，其协方差核为 $\operatorname{Cov}(\mathbb{G}_P(f), \mathbb{G}_P(g)) = \operatorname{Cov}_P(f(Z), g(Z))$，称 $\mathcal{F}$ 为 $P$-Donsker 类。经典特例是实轴指示函数类 $\mathcal{F} = \{\mathbf{1}_{(-\infty,t]} : t\in{\mathbb{R}}\}$：GC 性质即经典 Glivenko–Cantelli 定理（$\sup_t|\widehat{F}_n(t)-F(t)|\to 0$），而 Donsker 性质给出经验分布过程的极限为时间变换布朗桥 $\mathbb{B}(F(t))$。

对连续参数或无限维函数类，直接套用单尺度 $\varepsilon$-网与 Massart 引理会引入多余的 $\sqrt{\log n}$ 因子（如定理 6.16 中的 $\sqrt{V\log(en/V)/n}$）。**Dudley 多尺度链化**（chaining）通过沿二进尺度级联逼近函数，用覆盖数的积分精确刻画经验过程的上确界。

> [!IMPORTANT] 定理 6.19（Dudley 熵积分与多尺度链化不等式）
> 设样本 $S=(z_1,\dots,z_n)$ 诱导经验 $L^2(P_n)$ 伪度量 $d_n(f,g) \coloneqq \bigl(\frac{1}{n}\sum_{i=1}^n (f(z_i)-g(z_i))^2\bigr)^{1/2}$。记 $N(\varepsilon, \mathcal{F}, d_n)$ 为 $\mathcal{F}$ 在 $d_n$ 下的最小 $\varepsilon$-覆盖数（其对数 $\log N(\varepsilon, \mathcal{F}, d_n)$ 称为**度量熵**）。假设 $0\in\mathcal{F}$ 且经验半径 $D \coloneqq \sup_{f\in\mathcal{F}} d_n(f,0) < \infty$。则经验 Rademacher 复杂度满足 **Dudley 熵积分界**：
>
> $$
> \widehat{\mathfrak{R}}_n(\mathcal{F}; S)
>   \le \inf_{\alpha \ge 0} \left\{4\alpha + \frac{12}{\sqrt{n}}\int_\alpha^D \sqrt{\log N(\varepsilon, \mathcal{F}, d_n)}\,\mathrm{d}\varepsilon\right\}. \tag{6.17}
> $$

**证明.** 对 $\alpha \ge D/4$，由 Cauchy–Schwarz 不等式直接有 $\widehat{\mathfrak{R}}_n(\mathcal{F}; S) \le \sup_{f\in\mathcal{F}} d_n(f,0) = D \le 4\alpha$，结论平凡成立。下设 $0 < \alpha < D/4$。构造二进尺度序列 $\varepsilon_k \coloneqq D\, 2^{-k}$（$k=0,1,\dots,K$），因 $2\alpha < D/2 = \varepsilon_1$，必存在整数 $K\ge 1$ 使 $\varepsilon_{K+1} \in [\alpha, 2\alpha)$（故 $\varepsilon_K = 2\varepsilon_{K+1} < 4\alpha$）。对每个尺度 $k=1,\dots,K$，取 $\mathcal{F}$ 的最小 $\varepsilon_k$-网 $V_k$（基数 $|V_k| = N(\varepsilon_k, \mathcal{F}, d_n)$），并令 $V_0 \coloneqq \{0\}$。对每个 $f\in\mathcal{F}$，选取 $\pi_k(f)\in V_k$ 满足 $d_n(f, \pi_k(f))\le \varepsilon_k$（$\pi_0(f)=0$），展开伸缩链：

$$
f = \bigl(f - \pi_K(f)\bigr) + \sum_{k=1}^K \bigl(\pi_k(f) - \pi_{k-1}(f)\bigr).
$$

代入经验 Rademacher 复杂度并利用上确界次可加性：

$$
\begin{aligned}
\widehat{\mathfrak{R}}_n(\mathcal{F}; S)
  &\le \mathbb{E}_\sigma\!\left[\sup_{f\in\mathcal{F}}\frac{1}{n}\sum_{i=1}^n \sigma_i\bigl(f(z_i)-\pi_K(f)(z_i)\bigr)\right] \\
  &\quad + \sum_{k=1}^K \mathbb{E}_\sigma\!\left[\sup_{f\in\mathcal{F}}\frac{1}{n}\sum_{i=1}^n \sigma_i\bigl(\pi_k(f)(z_i)-\pi_{k-1}(f)(z_i)\bigr)\right].
\end{aligned}
$$

对首项残差应用 Cauchy–Schwarz 不等式，受控于 $\sup_f d_n(f,\pi_K(f)) \le \varepsilon_K \le 4\alpha$。对第 $k$ 级差分集 $A_k \coloneqq \{(\pi_k(f)(z_i)-\pi_{k-1}(f)(z_i))_{i=1}^n : f\in\mathcal{F}\}\subset{\mathbb{R}}^n$：由三角不等式，每条向量欧氏范数不超过 $\sqrt{n}\,d_n(\pi_k(f),\pi_{k-1}(f)) \le \sqrt{n}(\varepsilon_k + \varepsilon_{k-1}) = 3\sqrt{n}\,\varepsilon_k$；且集合基数满足 $|A_k| \le |V_k|\cdot|V_{k-1}| \le |V_k|^2$。套用 Massart 有限类引理（引理 6.15）得第 $k$ 项上界为

$$
\frac{3\sqrt{n}\,\varepsilon_k\sqrt{2\log(|V_k|^2)}}{n}
  = \frac{6\varepsilon_k}{\sqrt{n}}\sqrt{\log N(\varepsilon_k, \mathcal{F}, d_n)}.
$$

利用 $\varepsilon_k = 2(\varepsilon_k - \varepsilon_{k+1})$ 及覆盖数关于 $\varepsilon$ 单调非增性，将离散和放大为积分：

$$
\begin{aligned}
\sum_{k=1}^K \frac{6\varepsilon_k}{\sqrt{n}}\sqrt{\log N(\varepsilon_k,\mathcal{F},d_n)}
  &= \frac{12}{\sqrt{n}}\sum_{k=1}^K (\varepsilon_k - \varepsilon_{k+1})\sqrt{\log N(\varepsilon_k,\mathcal{F},d_n)} \\
  &\le \frac{12}{\sqrt{n}}\int_{\varepsilon_{K+1}}^{\varepsilon_1}\sqrt{\log N(\varepsilon,\mathcal{F},d_n)}\,\mathrm{d}\varepsilon.
\end{aligned}
$$

因 $\varepsilon_{K+1}\ge\alpha$ 且 $\varepsilon_1 < D$，合并首项残差并关于 $\alpha$ 取下确界即证 (6.17)。 $\blacksquare$

Dudley 熵积分立即带来两项推论：(1) 结合 Haussler 覆盖数界 $\log N(\varepsilon, \mathcal{H}, d_n) = O(V\log(1/\varepsilon))$（对 $\operatorname{VC}(\mathcal{H})=V$），取 $\alpha=0$ 积分收敛得 $\mathfrak{R}_n(\mathcal{H}) = O(\sqrt{V/n})$，成功消除了定理 6.16 中的多余因子 $\sqrt{\log n}$；(2) 若函数类 $\mathcal{F}$（具平方可积包络 $F$）满足**一致熵积分条件** $\int_0^\infty \sup_Q \sqrt{\log N(\varepsilon\|F\|_{L^2(Q)}, \mathcal{F}, L^2(Q))}\,\mathrm{d}\varepsilon < \infty$，则 $\mathcal{F}$ 必为 $P$-Donsker 类。

另一方面，全局 Rademacher 泛化界 (6.14) 只能给出 $O(n^{-1/2})$ 慢速率；当损失函数满足方差受期望控制的几何曲率时，只需在最优假设附近的小邻域内评估复杂度，在局部复杂度增长足够慢时可获得接近 $O(1/n)$ 的快收敛率。

> [!IMPORTANT] 命题 6.20（局部 Rademacher 复杂度与快收敛率）
> 设损失函数类 $\mathcal{L} \subseteq [0,1]^{\mathcal{Z}}$ 具有最优解 $f^*\in\operatorname*{arg\,min}_{f\in\mathcal{L}} Pf$，记超额损失类 $\mathcal{G} \coloneqq \{g_f = f - f^* : f\in\mathcal{L}\}$。假设满足 **Bernstein 方差–期望条件**：存在常数 $B > 0$ 使对一切 $f\in\mathcal{L}$ 均有 $P(f - f^*)^2 \le B\, P(f - f^*)$（例如有界回归中凸预测类上的平方损失，或假设类包含 Bayes 分类器且满足 Massart 间隔条件的分类问题）。定义方差截断局部类 $\mathcal{G}_r \coloneqq \{g\in\mathcal{G} : P g^2 \le r\}$，设非恒为零的非负次根（sub-root）函数 $\psi(r)$（单调非减且 $\psi(r)/\sqrt{r}$ 单调非增）控制局部复杂度：$\psi(r) \ge B\,\mathfrak{R}_n(\mathcal{G}_r)$，记其唯一正不动点为 $r^*$（$\psi(r^*) = r^*$）。则以至少 $1-\delta$ 的概率，经验风险极小化器 $\widehat{f}_n$ 满足快收敛超额风险界：
>
> $$
> P(\widehat{f}_n - f^*) \le C_1\, r^* + C_2\,\frac{\log(1/\delta)}{n}, \tag{6.18}
> $$
>
> 其中 $C_1, C_2$ 为仅依赖 $B$ 的绝对常数。特别地，对于 $V$ 维线性函数类，半径 $\sqrt{r}$ 的 $L^2$ 球覆盖数满足齐次缩放 $\log N(\varepsilon,\mathcal{G}_r,L^2)\lesssim V\log(2\sqrt{r}/\varepsilon)$。取该线性空间的 $L^2(P)$ 正交归一基 $(e_j)_{j=1}^V$，由 Cauchy–Schwarz 不等式得 $\mathfrak{R}_n(\mathcal{G}_r)\le\sqrt{r\sum_j\mathbb{E}[(n^{-1}\sum_i\sigma_i e_j(Z_i))^2]}=\sqrt{Vr/n}$，解不动点方程 $B\sqrt{\frac{Vr^*}{n}}=r^*$ 得 $r^*\asymp\frac{B^2 V}{n}$，从而将泛化速率提升至 $O(V/n)$。而对于一般的 VC 维为 $V$ 的函数类，Haussler 覆盖数界 $\log N(\varepsilon,\mathcal{G}_r,L^2)\lesssim V\log(2/\varepsilon)$ 在 $[0,\sqrt{r}]$ 上积分保留了对数因子，经局部化链化得到 $\mathfrak{R}_n(\mathcal{G}_r)\lesssim\sqrt{\frac{Vr\log(2/r)}{n}} + \frac{V\log(2/r)}{n}$；当 $n\ge 2V$ 时对应不动点为 $r^*\asymp\frac{B^2 V\log(n/V)}{n}$，使 ERM 超额风险达到带对数因子的快收敛率 $O\bigl(\frac{V\log(n/V)}{n}\bigr)$，且该对数因子对一般 VC 类不可消除。

### 6.3.2 PAC–Bayes 泛化界与算法稳定性

经典 VC 与 Rademacher 界要求对整个函数族作与数据无关的一致控制。PAC–Bayes 理论则允许学习器根据数据选出一个参数后验分布 $Q$，仅按后验偏离先验 $\pi$ 的相对熵 $\mathrm{KL}(Q\|\pi)$ 计入复杂度项。

> [!IMPORTANT] 定理 6.21（Donsker–Varadhan 变分原理与 PAC–Bayes 泛化定理）
> 1. **Donsker–Varadhan 变分公式**：设 $\pi$ 为假设空间 $\mathcal{H}$ 上的概率测度，$g:\mathcal{H}\to{\mathbb{R}}$ 可测且 $\mathbb{E}_\pi[e^g]<\infty$。则对一切满足 $Q\ll\pi$、$\mathrm{KL}(Q\|\pi)<\infty$ 且 $g\in L^1(Q)$ 的概率测度 $Q$ 恒有
>
> $$
> \mathbb{E}_Q[g(h)] - \mathrm{KL}(Q\|\pi) \le \log\mathbb{E}_\pi\bigl[e^{g(h)}\bigr]. \tag{6.19}
> $$
>
>   当进一步满足 $\mathbb{E}_\pi[|g|e^g]<\infty$ 时，Gibbs 测度 $\frac{\mathrm{d} Q^*}{\mathrm{d}\pi}(h) = \frac{e^{g(h)}}{\mathbb{E}_\pi[e^g]}$ 满足 $\mathrm{KL}(Q^*\|\pi)<\infty$ 与 $g\in L^1(Q^*)$，并精确取到上式等号。
> 2. **PAC–Bayes 泛化界**：设损失 $\ell(h,z)\in[0,1]$，固定与样本 $S$ 无关的**先验分布** $\pi\in\mathcal{P}(\mathcal{H})$ 与参数 $\lambda>0$。则对任意 $\delta\in(0,1)$，以至少 $1-\delta$ 的样本概率，对*所有*（可任意依赖样本 $S$ 选取的）**后验分布** $Q\in\mathcal{P}(\mathcal{H})$ 一致成立
>
> $$
> \mathbb{E}_{h\sim Q}[L(h)]
>     \le \mathbb{E}_{h\sim Q}[\widehat{L}_n(h)] + \frac{\mathrm{KL}(Q\|\pi) + \log(1/\delta)}{\lambda} + \frac{\lambda}{8n}. \tag{6.20}
> $$

**证明.** (1) 在 $\mathrm{KL}(Q\|\pi)<\infty$ 与 $g\in L^1(Q)$ 条件下，式 (6.19) 左端两项均有限，避免了 $\infty-\infty$ 不定式。记 $q(h)\coloneqq\frac{\mathrm{d} Q}{\mathrm{d}\pi}(h)$，在集合 $\{q>0\}$ 上对严格凹函数 $\log$ 应用 Jensen 不等式：

$$
\begin{aligned}
\mathbb{E}_Q[g(h)] - \mathrm{KL}(Q\|\pi)
  &= \mathbb{E}_Q\!\left[\log\frac{e^{g(h)}}{q(h)}\right]
   \le \log \mathbb{E}_Q\!\left[\frac{e^{g(h)}}{q(h)}\right] \\
  &= \log \int_{\{q>0\}} e^{g(h)}\,\mathrm{d}\pi(h)
   \le \log \mathbb{E}_\pi\bigl[e^{g(h)}\bigr].
\end{aligned}
$$

当 $\mathbb{E}_\pi[|g|e^g]<\infty$ 时，直接验证 Gibbs 测度 $Q^*$ 满足 $\mathbb{E}_{Q^*}[|g|] = \mathbb{E}_\pi[|g|e^g]/\mathbb{E}_\pi[e^g] < \infty$ 与 $\mathrm{KL}(Q^*\|\pi) = \mathbb{E}_{Q^*}[g] - \log\mathbb{E}_\pi[e^g] < \infty$，代入左端即精确取等。

(2) 对任一固定假设 $h\in\mathcal{H}$，记泛化差 $G(h,S) \coloneqq L(h) - \widehat{L}_n(h) = \frac{1}{n}\sum_{i=1}^n \bigl(\mathbb{E}[\ell(h,Z)] - \ell(h,Z_i)\bigr)$。由于每一项均值为 $0$ 且取值于长度为 $1$ 的区间内，由第 4 章 Hoeffding 引理得矩母函数界 $\mathbb{E}_S\bigl[e^{\lambda G(h,S)}\bigr] \le e^{\lambda^2/(8n)}$。因为先验 $\pi$ 不依赖样本 $S$，由 Tonelli/Fubini 定理交换期望次序：

$$
\mathbb{E}_S\Bigl[\mathbb{E}_{h\sim\pi}\bigl[e^{\lambda G(h,S)}\bigr]\Bigr]
  = \mathbb{E}_{h\sim\pi}\Bigl[\mathbb{E}_S\bigl[e^{\lambda G(h,S)}\bigr]\Bigr]
  \le e^{\lambda^2/(8n)}.
$$

对非负随机变量 $U(S) \coloneqq \mathbb{E}_{h\sim\pi}[e^{\lambda G(h,S)}]$ 应用 Markov 不等式：以至少 $1-\delta$ 的样本概率有 $U(S) \le \frac{1}{\delta}e^{\lambda^2/(8n)}$，取对数即

$$
\log\mathbb{E}_{h\sim\pi}\bigl[e^{\lambda G(h,S)}\bigr] \le \log\frac{1}{\delta} + \frac{\lambda^2}{8n}.
$$

在该高概率事件上，对任意后验分布 $Q$（可任意依赖样本 $S$）：若 $\mathrm{KL}(Q\|\pi)=\infty$，则 (6.20) 右端为 $+\infty$ 而平凡成立；若 $\mathrm{KL}(Q\|\pi)<\infty$，因 $g(h)=\lambda G(h,S)$ 一致有界故自动满足 $g\in L^1(Q)$，将其代入变分不等式 (6.19) 得 $\lambda\mathbb{E}_Q[G(h,S)] - \mathrm{KL}(Q\|\pi) \le \log(1/\delta) + \frac{\lambda^2}{8n}$；两边同除以 $\lambda>0$ 并移项立得 (6.20)。 $\blacksquare$

除 PAC–Bayes 之外，另一条绕开函数族一致收敛、直接刻画具体优化算法泛化能力的基石理论是 **Bousquet–Elisseeff 算法稳定性**：只要替换训练集中单个样本对算法输出预测损失的影响足够小，算法便自动具有良好的泛化能力。

> [!IMPORTANT] 定理 6.22（Bousquet–Elisseeff 一致稳定性与泛化界）
> 设确定性学习算法 $\mathcal{A}$ 将 $n$ 样本训练集 $S=(Z_1,\dots,Z_n)\sim P^{\otimes n}$ 映为假设 $\mathcal{A}(S)\in\mathcal{H}$，损失函数 $\ell(h,z)\in[0,M]$。记 $S^{(i)}$ 为将 $S$ 中第 $i$ 个样本 $Z_i$ 替换为独立同分布新样本 $Z'_i$ 后所得的相邻数据集。称算法 $\mathcal{A}$ 具有**$\beta$-一致稳定性**（$\beta$-uniform stability），若对一切相邻数据集 $(S, S^{(i)})$ 与一切测试点 $z\in\mathcal{Z}$ 均满足
>
> $$
> \bigl|\ell(\mathcal{A}(S), z) - \ell(\mathcal{A}(S^{(i)}), z)\bigr| \le \beta. \tag{6.21}
> $$
>
> 记总体风险 $L(\mathcal{A}(S)) \coloneqq \mathbb{E}_{Z\sim P}[\ell(\mathcal{A}(S), Z)]$ 与经验风险 $\widehat{L}_n(\mathcal{A}(S)) \coloneqq \frac{1}{n}\sum_{i=1}^n \ell(\mathcal{A}(S), Z_i)$。则：
>
> 1. **期望泛化界**：$\mathbb{E}_S\bigl[L(\mathcal{A}(S)) - \widehat{L}_n(\mathcal{A}(S))\bigr] \le \beta$；
> 2. **高概率泛化界**：对任意 $\delta\in(0,1)$，以至少 $1-\delta$ 的样本概率成立
>
> $$
> L(\mathcal{A}(S))
>     \le \widehat{L}_n(\mathcal{A}(S)) + \beta
>         + (2 n\beta + M)\sqrt{\frac{\log(1/\delta)}{2 n}}. \tag{6.22}
> $$
>
>   （若 $\mathcal{A}$ 为随机算法且对内部随机性取期望后满足期望一致稳定性 $|\mathbb{E}_{\mathcal{A}}[\ell(\mathcal{A}(S), z)] - \mathbb{E}_{\mathcal{A}}[\ell(\mathcal{A}(S^{(i)}), z)]| \le \beta$，则上述两界对 $\mathbb{E}_{\mathcal{A}}[L(\mathcal{A}(S))]$ 与 $\mathbb{E}_{\mathcal{A}}[\widehat{L}_n(\mathcal{A}(S))]$ 原样成立。）

**证明.** (1) 引入独立同分布鬼样本 $S'=(Z'_1,\dots,Z'_n)\sim P^{\otimes n}$。由样本同分布对称性，对每个 $i=1,\dots,n$，$(S, Z'_i)$ 与 $(S^{(i)}, Z_i)$ 具有完全相同的联合分布，故 $\mathbb{E}_{S,S'}[\ell(\mathcal{A}(S), Z'_i)] = \mathbb{E}_{S,S'}[\ell(\mathcal{A}(S^{(i)}), Z_i)]$。于是

$$
\begin{aligned}
\mathbb{E}_S\bigl[L(\mathcal{A}(S)) - \widehat{L}_n(\mathcal{A}(S))\bigr]
  &= \frac{1}{n}\sum_{i=1}^n \mathbb{E}_{S,S'}\bigl[\ell(\mathcal{A}(S), Z'_i) - \ell(\mathcal{A}(S), Z_i)\bigr] \\
  &= \frac{1}{n}\sum_{i=1}^n \mathbb{E}_{S,S'}\bigl[\ell(\mathcal{A}(S^{(i)}), Z_i) - \ell(\mathcal{A}(S), Z_i)\bigr]
   \le \beta.
\end{aligned}
$$

(2) 考察泛化间隙函数 $\Phi(S) \coloneqq L(\mathcal{A}(S)) - \widehat{L}_n(\mathcal{A}(S))$。将第 $i$ 个样本由 $Z_i$ 换为 $Z'_i$ 得到 $S^{(i)}$：一方面，由 (6.21) 对 $Z$ 取期望得 $|L(\mathcal{A}(S)) - L(\mathcal{A}(S^{(i)}))| \le \beta$；另一方面，经验风险变化满足

$$
\begin{aligned}
\bigl|\widehat{L}_n(\mathcal{A}(S)) - \widehat{L}_n(\mathcal{A}(S^{(i)}))\bigr|
  &\le \frac{1}{n}\sum_{j\neq i}\bigl|\ell(\mathcal{A}(S), Z_j) - \ell(\mathcal{A}(S^{(i)}), Z_j)\bigr| \\
  &\quad + \frac{1}{n}\bigl|\ell(\mathcal{A}(S), Z_i) - \ell(\mathcal{A}(S^{(i)}), Z'_i)\bigr| \\
  &\le \frac{n-1}{n}\beta + \frac{M}{n} \le \beta + \frac{M}{n}.
\end{aligned}
$$

因此 $\Phi(S)$ 的单坐标有界差分常数至多为 $c_i \coloneqq 2\beta + \frac{M}{n}$。直接应用第 4 章 McDiarmid 不等式（命题 4.3）得 ${\mathbb{P}}\bigl(\Phi(S) - \mathbb{E}[\Phi(S)] \ge t\bigr) \le \exp\bigl(-\frac{2 t^2}{n(2\beta + M/n)^2}\bigr)$。令右端等于 $\delta$ 解出 $t = (2n\beta + M)\sqrt{\frac{\log(1/\delta)}{2n}}$，并结合 (1) 的 $\mathbb{E}[\Phi(S)]\le\beta$ 即证 (6.22)。 $\blacksquare$

> **注 6.23（算法稳定性的三大现代接口：强凸正则、随机梯度下降与差分隐私）**：
定理 6.22 表明只要稳定性满足 $\beta = O(1/n)$，无需任何假设空间维数或 Rademacher 复杂度限制即可获得 $O(n^{-1/2})$ 泛化保证：(1) 对 $G$-Lipschitz 凸损失施加 $\frac{\lambda}{2}\|w\|_2^2$ Tikhonov 正则化的经验风险极小化，其一致稳定性精确满足 $\beta \le \frac{2 G^2}{\lambda n}$；(2) 对 $G$-Lipschitz、$L$-光滑凸损失运行步长 $\eta_t \le 2/L$ 的 $T$ 步随机梯度下降（SGD），由于每步梯度更新非扩张，单样本扰动仅在抽中该样本的步中累积，导出期望稳定性界 $\beta \le \frac{2 G^2}{n}\sum_{t=1}^T \eta_t$，从理论上证明了**早停（early stopping）本身即隐式正则化**；(3) 若随机算法满足 **$\varepsilon$-差分隐私**（differential privacy，即对任意相邻数据集 $S,S^{(i)}$ 与可测输出集 $E$ 满足 ${\mathbb{P}}(\mathcal{A}(S)\in E) \le e^\varepsilon {\mathbb{P}}(\mathcal{A}(S^{(i)})\in E)$），则算法天然具备期望稳定性 $\beta \le (e^\varepsilon - 1) M$，从而防止自适应数据分析中的重复查询过拟合。

> [!WARNING] 反例：一致收敛无法解释过参数化模型的良性过拟合
> 经典 VC 维与 Rademacher 泛化界 (6.14) 依赖**算法无关的一致收敛**（即要求整个假设族上 $\sup_{f\in\mathcal{F}}|Pf - P_n f|\to 0$），但在现代过参数化机器学习中这一前提不再成立。考察带 $15\%$ 标签翻转噪声的二分类问题：假设高维过参数化分类器族 $\mathcal{H}\subseteq\{\pm 1\}^{\mathcal{X}}$ 足够丰富，能够以*零训练误差*精确插值任意随机标记（正如深层神经网络或高维核插值器在随机标签实验中所表现的那样）。一方面，经验风险 $\widehat{L}_n(\widehat{h})=0$ 而任意模型的贝叶斯最优总体风险至少为 $0.15$，甚至插值函数在噪声之外仍可取得接近 $0.15$ 的良好泛化（良性过拟合）；另一方面，既然 $\mathcal{H}$ 能插值任意 Rademacher 符号 $\sigma\in\{\pm 1\}^n$，其复杂度达 $\widehat{\mathfrak{R}}_n(\mathcal{H};S)=\mathbb{E}_\sigma[\sup_{h\in\mathcal{H}}\frac{1}{n}\sum_i\sigma_i h(x_i)]=1$，从而诱导的 $0\text{--}1$ 损失类 $\mathcal{F}\coloneqq\{(x,y)\mapsto\frac{1-yh(x)}{2}:h\in\mathcal{H}\}\subseteq\{0,1\}^{\mathcal{Z}}$ 复杂度退化至平凡最大值 $\widehat{\mathfrak{R}}_n(\mathcal{F};S)=\frac{1}{2}$，使 (6.14) 给出平凡的 $>1$ 泛化上界。这一反例说明仅靠一致收敛框架不足以刻画过参数化学习，需要转向依赖优化轨迹与数据分布的 PAC–Bayes 界及卷十第 17 章的隐式偏置与良性过拟合理论。




**表 6.1：极小极大下界方法与统计学习泛化工具核心特性对比**


| 方法 / 界 | 核心数学工具 | 典型输出量级 | 适用场景与局限 |
| --- | --- | --- | --- |
| Le Cam 两点法 | 二元检验 + $\mathrm{TV}$/Pinsker | $a^2(1-\mathrm{TV})/2$ | 1 维参数或泛函估计；难捕捉维数 $d$ |
| Fano 多元法 | 条件熵 + 包装集 $M$ | $a^2(1-\frac{I+\log 2}{\log M})$ | 高维稀疏与非参数估计；需构造包装 |
| Assouad 引理 | 超立方体 + 逐坐标配对 | $\frac{d\tau}{4}(1-\max\mathrm{TV})$ | 加性高维与非参数率 $n^{-2\beta/(2\beta+d)}$ |
| 低次多项式 | 投影 $\\|L^{\le D}-1\\|_{L^2(\mathbb{Q})}$ | $D=\Omega(\log N)$ 阶有界 | 刻画植入团/稀疏 PCA 计算–统计间隙 |
| VC / Dudley | 对称化 + 多尺度链化 | $\sqrt{V/n}$；局部快率 $O(V/n)$ | 一致收敛框架；过参数化插值区失效 |
| PAC–Bayes | Donsker–Varadhan 变分 | $\sqrt{\mathrm{KL}(Q\\|\pi)/(2n)}$ | 依赖先验与后验算法；可刻画平坦极小 |
| 算法稳定性 | $\beta$-一致稳定 + McDiarmid | $\beta + (2n\beta+M)\sqrt{\frac{\log(1/\delta)}{2n}}$ | 无维数依赖；桥接 SGD 早停与差分隐私 |

## 6.4 数值实验：高维均值极小极大斜率、Rademacher 复杂度与 PAC–Bayes 界

本节用纯 Python（NumPy 与 SciPy，固定随机种子）设计三组数值实验，实证本章的极小极大下界与泛化复杂度理论：

1. **高维均值风险 vs Assouad / Fano 下界对数斜率**：在 $d=16,\sigma=1$ 下扫描 $n\in\{20,40,80,160,320\}$，实测样本均值平方风险并与 Assouad 理论下界（$\frac{\sigma^2 d}{16n}$）及 Fano 正交稀疏包装下界同台比较，最小二乘拟合双对数斜率以验证 $-1.00$ 的极小极大缩放律；
2. **Rademacher 复杂度上界与插值区失效演示**：对 $\ell_2$ 单位球线性族对比经验 Rademacher 复杂度 $\widehat{\mathfrak{R}}_n$ 与 Frobenius 理论界 $\|X\|_F/n$，并对比欠参数（$d=10\ll n=100$）与过参数化（$d=400\gg n=100$）二分类线性插值器的符号拟合能力；
3. **PAC–Bayes 泛化界实测**：在合成四维逻辑回归二分类任务上，取标准高斯先验 $\pi=\mathcal{N}(0,I_d)$ 与数据训练后验 $Q=\mathcal{N}(\widehat w, \tau^2 I_d)$，解析计算 $\mathrm{KL}(Q\|\pi)$ 与式 (6.20) 在样本无关预设参数 $\lambda=5\sqrt{n}$ 下的泛化界，对比经验风险、测试误差与 Rademacher 界。对 $x\ne0$、$y\in\{0,1\}$，后验平均错误率为 $\Phi(-(2y-1)\langle\widehat w,x\rangle/(\tau\|x\|_2))$。将带符号的特征归一化，并预先取 $\|\widehat w\|_2\le2$，便可对同一损失用 Lipschitz 常数 $1/(\tau\sqrt{2\pi})$ 应用收缩引理。

### 高维均值极小极大斜率、Rademacher 复杂度与 PAC–Bayes 泛化界

```python
import numpy as np
from scipy.special import expit, ndtr

rng = np.random.default_rng(19)

# 1. d=16 高斯均值估计风险 vs Assouad / Fano 下界对数斜率
d = 16
ns = np.array([20, 40, 80, 160, 320])
emp_r = []
for n in ns:
    err = rng.normal(size=(4000, d)) / np.sqrt(n)
    emp_r.append(float(np.mean(np.sum(err * err, axis=1))))
emp_r = np.array(emp_r)
assouad_lb = d / (16.0 * ns)
# 沿 16 个坐标轴各取一个长度为 sqrt(2 log(2) / n) 的候选，参考分布取零均值
# 此时 a*a = log(2)/n，互信息至多 log(2)，故错误率至少 1/2
fano_lb = np.log(2.0) / (2.0 * ns)
slope_e = float(np.polyfit(np.log(ns), np.log(emp_r), 1)[0])
slope_a = float(
    np.polyfit(np.log(ns), np.log(assouad_lb), 1)[0])
for n, er, al in zip(ns, emp_r, assouad_lb):
    print(f"n={n:3d} emp={er:.4f} Assouad={al:.4f} "
          f"ratio={er/al:.2f}")
print(f"Log-log slope: emp={slope_e:.3f} "
      f"Assouad={slope_a:.3f}")
assert np.all(emp_r > assouad_lb)
assert np.all(assouad_lb > fano_lb)
assert abs(slope_e + 1.0) < 0.04
assert abs(slope_a + 1.0) < 1e-12

# 2. 线性族 Rademacher 复杂度上界 + 过参数化插值坍缩演示
n_r = 100
for d_r in (10, 400):
    X = rng.normal(size=(n_r, d_r)) / np.sqrt(d_r)
    sigs = rng.choice([-1.0, 1.0], size=(400, n_r))
    # L2 单位球线性族经验 Rademacher 复杂度
    rad_emp = float(
        np.mean(np.linalg.norm(sigs @ X, axis=1)) / n_r)
    rad_bnd = float(np.linalg.norm(X, "fro") / n_r)
    # 无约束线性符号拟合能力 (过参数化时可精确拟合纯随机符号)
    P_col = X @ np.linalg.pinv(X)
    fit_rand = float(np.mean(np.sign(sigs @ P_col.T) == sigs))
    print(f"d={d_r:3d} Rad={rad_emp:.4f} bnd={rad_bnd:.4f} "
          f"rand_acc={fit_rand:.3f}")
    assert rad_emp <= rad_bnd * 1.03
assert fit_rand > 0.999

# 3. 高斯先验/后验 PAC-Bayes 泛化界实测 (合成二分类, 0-1 损失)
n_pb, d_pb, delta = 400, 4, 0.05
B_pb, tau = 2.0, 0.25  # 预先固定后验均值的范数上界和标准差
w_true = np.array([1.8, -1.2, 0.8, -0.5])
X_tr = rng.normal(size=(n_pb, d_pb))
y_tr = (rng.random(n_pb) < expit(X_tr @ w_true)).astype(float)
X_te = rng.normal(size=(4000, d_pb))
y_te = (rng.random(4000) < expit(X_te @ w_true)).astype(float)

# 用 L2 正则逻辑回归求后验均值参数 w
w = np.zeros(d_pb)
for _ in range(120):
    p = expit(X_tr @ w)
    g = (X_tr.T @ (p - y_tr)) / n_pb + 0.05 * w
    w -= 0.8 * g

assert np.linalg.norm(w) <= B_pb
# 高斯后验对标准高斯先验的精确 KL 散度
kl_qp = 0.5 * (float(w @ w) + d_pb * (tau ** 2 - 1.0
               - np.log(tau ** 2)))
# 对后验解析积分，计算随机分类器在每个数据集上的平均错误率
def gibbs_err(X, y):
    margin = (2.0 * y - 1.0) * (X @ w)
    return float(np.mean(ndtr(-margin / (tau * np.linalg.norm(X, axis=1)))))
emp_q = gibbs_err(X_tr, y_tr)
test_q = gibbs_err(X_te, y_te)
# 按 PAC-Bayes 定理须在观测样本前固定 lambda (此处预设 5*sqrt(n))
lam_pb = 5.0 * np.sqrt(n_pb)
pb_gap = float(
    (kl_qp + np.log(1.0 / delta)) / lam_pb
    + lam_pb / (8.0 * n_pb))
pb_bnd = emp_q + pb_gap
# 同一后验平均损失作用于归一化带符号特征 y*x/||x||
lip_pb = 1.0 / (tau * np.sqrt(2.0 * np.pi))
rad_lin = lip_pb * B_pb / np.sqrt(n_pb)
rad_gap = (2.0 * rad_lin
           + 3.0 * np.sqrt(np.log(2.0 / delta) / (2 * n_pb)))
print(f"PAC-Bayes: emp={emp_q:.3f} test={test_q:.3f} "
      f"KL={kl_qp:.2f}")
print(f"Bounds   : PB={pb_bnd:.3f} (gap={pb_gap:.3f}) "
      f"Rad_gap={rad_gap:.3f}")
assert emp_q <= test_q + 0.06 and test_q <= pb_bnd
assert pb_gap < rad_gap
```

**实际运行输出与解读**：

```text
n= 20 emp=0.7968 Assouad=0.0500 ratio=15.94
n= 40 emp=0.3995 Assouad=0.0250 ratio=15.98
n= 80 emp=0.2003 Assouad=0.0125 ratio=16.02
n=160 emp=0.1001 Assouad=0.0063 ratio=16.01
n=320 emp=0.0494 Assouad=0.0031 ratio=15.82
Log-log slope: emp=-1.002 Assouad=-1.000
d= 10 Rad=0.0967 bnd=0.0995 rand_acc=0.627
d=400 Rad=0.0995 bnd=0.0996 rand_acc=1.000
PAC-Bayes: emp=0.204 test=0.216 KL=4.69
Bounds   : PB=0.312 (gap=0.108) Rad_gap=0.523
```

实验结果从三个维度精确印证了本章理论：(1) 在 $d=16$ 高维高斯均值估计中，样本均值风险与 Assouad 理论下界 $\frac{d}{16n}$ 之比稳定保持在 $15.82\text{--}16.02$（精确理论比值 $16$），两者双对数斜率分别为 $-1.002$ 与 $-1.000$，印证了 $\Theta(\sigma^2 d/n)$ 极小极大最优率；(2) 在单位球线性族中，经验 Rademacher 复杂度（$0.0967,\,0.0995$）紧贴 Frobenius 理论界（$0.0995,\,0.0996$），但当维数增至过参数化区 $d=400>n=100$ 时，无约束线性模型拟合纯随机符号的准确率跃升至 $1.000$，直观呈现了一致收敛界在插值区的失效；(3) 在合成二分类任务中，高斯后验（$\mathrm{KL}=4.69$）在预设 $\lambda=5\sqrt{n}$ 下的 PAC–Bayes 上界 $0.312$（泛化间隙 $0.108$）高于独立测试集上的误差 $0.216$，其间隙项小于同一损失的全局 Rademacher 间隙 $0.523$。

> [!NOTE] 多维视角与跨卷贯通：信息不可逆性、统计极限与泛化理论的桥梁
> 本章构成了计算数学中“信息—统计—学习”三角的理论中枢：
>
> 1. **信息论与概率接口**：数据处理不等式与 Pinsker 不等式根植于卷七第 2 章的条件期望与卷九第 17 章的 Shannon 信息论（本卷采用自然对数奈特制，故 Pinsker 常数为 $\frac{1}{2}$，对应卷九比特制下的 $\frac{\ln 2}{2}$）；第 4 章的 Hoeffding 引理与 McDiarmid 有界差分不等式则是 Rademacher 与 PAC–Bayes 有限样本高概率界的直接基石。
> 2. **统计推断接口**：本章用 Assouad 方法证明高斯均值估计和 Hölder 回归的极小极大平方风险分别为 $\Theta(\sigma^2d/n)$ 和 $\Theta(n^{-2\beta/(2\beta+d)})$。习题 6.4 再用 Fano 方法分析一稀疏高斯均值模型。
> 3. **深度学习接口**：本章警示盒指出的一致收敛在过参数化插值区的失效，以及算法稳定性揭示的 SGD 优化路径依赖性与非参数谱速率，正是下一章（卷十第 17 章）转向神经切线核（NTK）、隐式偏置、双下降、稳定性边缘与神经标度律分析的直接动因。

## 本章习题

1. **6.1** **[基础]**  验证若两个距离为正的不同参数 $\theta_0\neq\theta_1$ 对应完全相同的观测分布（$P_{\theta_0}=P_{\theta_1}$，即模型不可辨识），Le Cam 两点法 (6.6) 给出何种极小极大下界？再利用 Le Cam 两点法与 Pinsker 不等式，证明估算一元 Bernoulli 均值 $p\in[0,1]$ 在平方损失下的极小极大下界为 $\Omega(1/n)$。
2. **6.2** **[基础]**  证明 $\ell_2$ 范数有界线性函数族 $\mathcal{F}_B \coloneqq \{x\mapsto \langle w, x\rangle : \|w\|_2\le B\}$ 在样本 $X=[x_1,\dots,x_n]^T\in{\mathbb{R}}^{n\times d}$ 上的经验 Rademacher 复杂度满足紧界 $\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X) \le \frac{B\|X\|_F}{n}$；当所有样本满足 $\|x_i\|_2\le R$ 时，指出其对维数 $d$ 的独立性。
3. **6.3** **[进阶]**  证明：(i) 一维实轴上的单边阈值分类器族 $\mathcal{H}_{\mathrm{thr}} \coloneqq \{x\mapsto \mathbf{1}\{x\ge t\} : t\in{\mathbb{R}}\}$ 的 VC 维恰为 $1$；(ii) ${\mathbb{R}}^d$ 中的仿射半空间分类器族 $\mathcal{H}_{\mathrm{lin}} \coloneqq \{x\mapsto \mathbf{1}\{\langle w,x\rangle + b\ge 0\}\}$ 的 VC 维恰为 $d+1$（利用 Radon 定理证明任何 $d+2$ 个点均无法被打散）。
4. **6.4** **[进阶]**  结合 Fano 不等式 (6.7) 与参考分布互信息上界 (6.8)，考察 $d$ 维 $1$-稀疏高斯均值估计问题 $\Theta_1 \coloneqq \{\theta\in{\mathbb{R}}^d : \|\theta\|_0\le 1\}$（$X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(\theta,\sigma^2 I_d)$，$d\ge 4$）。取候选集 $\theta_j = r e_j$（$j=1,\dots,d$）与参考分布 $Q=\mathcal{N}(0,\sigma^2 I_d)^{\otimes n}$，选取合适的半径 $r$ 证明极小极大下界 $\mathfrak{M}_n(\Theta_1,\|\cdot\|_2^2) = \Omega\bigl(\frac{\sigma^2 \log d}{n}\bigr)$，并与第 5 章 $s=1$ 时的 Lasso 上界作速率对比，阐明该高斯序列模型与稀疏回归以及期望下界与高概率上界之间的衔接关系。
5. **6.5** **[挑战]**  证明精细化 Fano 不等式：对均匀指标 $J\sim\mathrm{Unif}\{1,\dots,M\}$ 与错误率 $p_e={\mathbb{P}}(\Psi(X)\neq J)$，严格成立 $\log M - I(J;X) \le h_2(p_e) + p_e\log(M-1)$，其中 $h_2(t)\coloneqq-t\log t-(1-t)\log(1-t)$ 为二元熵。进一步证明：(i) 对 $M=2$ 且 $X$ 与 $J$ 独立时，该精细界精确还原随机猜测下界 $p_e\ge 1/2$（而放缩为 $\log 2$ 的粗界退化为 $0$）；(ii) 证明函数 $\varphi(t)\coloneqq h_2(t)+t\log(M-1)$ 在 $(0,1-\frac{1}{M})$ 上严格单调递增，从而可通过反演 $\varphi$ 数值求解紧确错误率下界。
6. **6.6** **[编程]**  编写自包含 Python 程序，实证例 6.8 中 $n=16$ 次抛币的精确极小极大估计与精细 Fano 下界反演：（a）精确枚举二项分布全部 $17$ 种观测，比较样本比例 $S/16$ 与平滑估计 $(S+2)/20$ 在 $p\in[0,1]$ 上的风险曲线，并用 Gauss–Legendre 积分验证在 $\mathrm{Beta}(2,2)$ 先验下 $(S+2)/20$ 的 Bayes 平均风险精确等于 $0.01$ 且任何偏移均严格增大平均风险；（b）用二分法反演题6.5 的精细 Fano 方程，对比 $M\in\{2,8,32\}$ 下精细界与粗界的紧致度差距。
