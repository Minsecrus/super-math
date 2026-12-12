# 第 19 章 信息论极小极大下界与统计学习理论

> [!TIP] 不可区分性极限与有限样本下的泛化保证
> 第 18 章构造出样本均值与高维 Lasso 等具体估计量，并给出了它们的误差上界（如 $O(\sigma^2 d/n)$ 与 $O(\sigma\sqrt{s\log d/n})$）。一个更根本的问题随之而来：是否存在任何算法能够突破这些速率？反过来，在统计学习中，当我们从庞大的函数族 $\mathcal{H}$ 里挑出在 $n$ 个训练样本上经验损失极小的假设 $\widehat{h}$ 时，如何保证它在未知新样本上的总体风险同样低？
>
> 本章用信息论与经验过程理论同时回答“算法不可能做到多好”与“算法保证能做到多好”这一对偶问题：
>
> 1. **信息散度与不可逆性**：以 Shannon 熵、$f$-散度、Pinsker 不等式与数据处理不等式（DPI）量化分布之间的统计可区分度；
> 2. **极小极大下界的三类核心方法**：严格证明 Le Cam 两点法、Fano 多元检验下界与 Assouad 超立方体引理，将估计难度归约为假设检验错误率，确立高维高斯均值估计的 $\Omega(\sigma^2 d/n)$ 下界；
> 3. **泛化复杂度与 PAC–Bayes**：经由对称化、Talagrand 收缩引理、Sauer–Shelah 归纳证明与 Donsker–Varadhan 变分原理，建立 Rademacher 复杂度、VC 维与 PAC–Bayes 泛化界，并剖析一致收敛在过参数化插值区的失效机制。

## 19.1 Shannon 熵、$f$-散度、Pinsker 与数据处理不等式

所有信息论下界的共同逻辑在于：任何基于观测数据的统计推断本质上都是一次数据压缩或信道处理；若两个候选模型诱导的数据分布过于接近，便没有任何估计器能够稳定区分它们。下文统一采用自然对数 $\log$（单位为奈特 $\mathrm{nat}$，区别于卷五·第 18 章以 $\log_2$ 为底的比特 $\mathrm{bit}$ 约定）。

> [!NOTE] 定义 19.1（Shannon 熵、互信息与 $f$-散度）
> 1. 对离散随机变量 $X\sim P$，其**Shannon 熵**为 $H(X) \coloneqq -\sum_x P(x)\log P(x)$；给定另一离散变量 $Y$，条件熵为 $H(X\mid Y) \coloneqq \mathbb{E}_Y[H(X\mid Y=y)]$，**互信息**定义为 $I(X;Y) \coloneqq H(X) - H(X\mid Y) = \mathrm{KL}(P_{X,Y}\|P_X\otimes P_Y)$（连续或一般测度下以后者为定义）。
> 2. 设 $f:(0,\infty)\to{\mathbb{R}}$ 为凸函数且 $f(1)=0$（约定 $f(0)\coloneqq\lim_{t\downarrow 0}f(t)$ 与 $0\cdot f(0/0)\coloneqq0$）。对概率测度 $P\ll Q$，记**似然比** $L \coloneqq \frac{\mathrm{d} P}{\mathrm{d} Q}$，定义 **$f$-散度**为
>
> $$
> D_f(P\|Q) \coloneqq \mathbb{E}_Q\bigl[f(L)\bigr] = \int f\!\left(\frac{\mathrm{d} P}{\mathrm{d} Q}\right)\mathrm{d} Q. \tag{19.1}
> $$
>
>   常见特例包括：$f(t)=t\log t$ 给出 KL 散度 $\mathrm{KL}(P\|Q)$；$f(t)=\frac{1}{2}|t-1|$ 给出总变差距离 $\mathrm{TV}(P,Q) = \sup_A |P(A)-Q(A)|$；$f(t)=(t-1)^2$ 给出 Pearson $\chi^2$-散度；$f(t)=(\sqrt{t}-1)^2$ 给出平方 Hellinger 距离 $2 H^2(P,Q)$。

由 Jensen 不等式与 $f(1)=0$ 立刻知 $D_f(P\|Q) \ge f(\mathbb{E}_Q[L]) = f(1) = 0$（当 $f$ 在 $1$ 处严格凸时取等当且仅当 $P=Q$）。下面定理证明信息散度的两条核心公理：随机处理永不增加区分度，且总变差距离总受 KL 散度的平方根控制。

> [!IMPORTANT] 定理 19.2（数据处理不等式（DPI）与 Pinsker 不等式）
> 1. **数据处理不等式**（DPI）：设 $K(\cdot\mid x)$ 是从 $\mathcal{X}$ 到 $\mathcal{Y}$ 的**随机通道**（Markov 转移核），将输入分布 $P,Q$ 分别映为输出边缘 $KP, KQ$。对任意定义 19.1 中的凸函数 $f$ 恒有
>
> $$
> D_f(KP \| KQ) \le D_f(P \| Q). \tag{19.2}
> $$
>
>   特别地，对任意 Markov 链 $U\to X\to Y$，必有 $I(U;Y)\le I(U;X)$。
> 2. **Pinsker 不等式**：在自然对数（奈特）约定下，对任意概率测度 $P,Q$，总变差距离与相对熵满足
>
> $$
> \mathrm{TV}(P, Q)^2 \le \frac{1}{2}\,\mathrm{KL}(P \| Q) \tag{19.3}
> $$
>
>   （与卷五·第 18 章以 $\log_2$ 为底的比特约定 $\mathrm{KL}_2(P\|Q)=\mathrm{KL}(P\|Q)/\ln 2$ 对应，彼处常数为 $\frac{\ln 2}{2}$，即 $\mathrm{TV}(P,Q)^2 \le \frac{\ln 2}{2}\,\mathrm{KL}_2(P\|Q)$）。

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

对 Markov 链 $U\to X\to Y$，将输入 $(U,X)$ 经通道 $(u,x)\mapsto (u,Y)$ 映射，对 $P=P_{U,X}$ 与 $Q=P_U\otimes P_X$ 应用 $D_{\mathrm{KL}}$ 的 (19.2) 立得 $I(U;Y)\le I(U;X)$。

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

对所有可测集 $A$ 取上确界即证 (19.3)。 $\blacksquare$

#### 例 19.3（KL 张量化与等方差高斯闭式散度）

对独立乘积测度 $P^{\otimes n}$ 与 $Q^{\otimes n}$，似然比化为乘积，取对数后化为求和，故 KL 散度具有**精确可加（张量化）性质**：

$$
\mathrm{KL}\bigl(P^{\otimes n} \| Q^{\otimes n}\bigr) = n\,\mathrm{KL}(P\|Q).
$$

（相反，总变差距离 $\mathrm{TV}$ 对乘积测度并无简洁闭式，因此实践中总是先用 Pinsker 不等式 (19.3) 把 $\mathrm{TV}(P^{\otimes n}, Q^{\otimes n})$ 转化为 $\sqrt{\frac{n}{2}\mathrm{KL}(P\|Q)}$。）特别地，对两个同协方差多元高斯分布 $P_k=\mathcal{N}(\mu_k, \sigma^2 I_d)$（$k=1,2$），直接求期望得

$$
\mathrm{KL}(P_1^{\otimes n} \| P_2^{\otimes n})
  = n\,\mathbb{E}_{P_1}\!\left[\frac{\|X-\mu_2\|_2^2 - \|X-\mu_1\|_2^2}{2\sigma^2}\right]
  = \frac{n\|\mu_1 - \mu_2\|_2^2}{2\sigma^2}.
$$

当 $\mathrm{KL}(P\|Q)$ 较大（如超过 $2$）时，Pinsker 界 $\sqrt{\mathrm{KL}/2}$ 超过 $1$ 而失去意义；此时借助 Hellinger 亲和度与 Bretagnolle–Huber 不等式可获得始终严格小于 $1$ 的总变差控制。

> [!IMPORTANT] 命题 19.4（Hellinger 张量化与 Bretagnolle–Huber 不等式）
> 对任意具有公共支配测度 $\mu$（密度 $p,q$）的概率测度 $P,Q$，记 Hellinger 亲和度 $A(P,Q)\coloneqq\int\sqrt{p q}\,\mathrm{d}\mu = 1 - H^2(P,Q)$。则：
>
> 1. $A(P^{\otimes n}, Q^{\otimes n}) = A(P,Q)^n$，且 $H^2(P,Q) \le \mathrm{TV}(P,Q) \le \sqrt{1 - A(P,Q)^2}$；
> 2. **Bretagnolle–Huber 不等式**：$1 - \mathrm{TV}(P,Q) \ge \frac{1}{2}\exp\bigl(-\mathrm{KL}(P\|Q)\bigr)$。

**证明.** (1) 亲和度在乘积空间上按 Fubini 定理拆分为 $n$ 重一维积分之积即得 $A(P^{\otimes n}, Q^{\otimes n}) = A(P,Q)^n$。而由 Cauchy–Schwarz 不等式，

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

## 19.2 极小极大下界：Le Cam、Fano 与 Assouad 方法

设统计模型族为 $\{P_\theta : \theta\in\Theta\}$，参数空间配半度量 $\rho$，观测样本 $X\sim P_\theta$（例如 $n$ 个独立同分布观测的联合分布 $P_\theta^{\otimes n}$）。

> [!NOTE] 定义 19.5（极小极大风险）
> 以平方距离为损失，定义该统计估计问题的**极小极大风险**为
>
> $$
> \mathfrak{M}(\Theta, \rho^2)
>   \coloneqq \inf_{\widehat\theta}\ \sup_{\theta\in\Theta}\ \mathbb{E}_{P_\theta}\bigl[\rho(\widehat\theta(X), \theta)^2\bigr], \tag{19.4}
> $$
>
> 其中外层下确界遍历一切可测估计量 $\widehat\theta$。若从 $\Theta$ 中抽取两两间距至少为 $2a$ 的有限离散假设集 $\{\theta_1,\dots,\theta_M\}$，对任一估计量 $\widehat\theta$ 定义最近邻检验器 $\Psi(X) \coloneqq \operatorname*{arg\,min}_{j}\rho(\widehat\theta(X),\theta_j)$，则只要检验出错（$\Psi(X)\neq j$），由三角不等式必有 $\rho(\widehat\theta(X),\theta_j)\ge a$，从而由 Markov 不等式立得**估计到检验的归约不等式**：
>
> $$
> \mathfrak{M}(\Theta, \rho^2)
>   \ge a^2 \inf_{\Psi}\ \frac{1}{M}\sum_{j=1}^{M} P_{\theta_j}\bigl(\Psi(X)\neq j\bigr), \tag{19.5}
> $$
>
> 其中右端平均值即均匀先验下的最小**识别错误率**。

基于式 (19.5)，按候选假设的几何排布方式（两点、多点包装与符号超立方体），分别诞生了统计信息论的三大下界定理。

> [!IMPORTANT] 定理 19.6（Le Cam 两点法与 Fano 多元极小极大下界）
> 1. **Le Cam 两点法**：若存在 $\theta_0,\theta_1\in\Theta$ 满足 $\rho(\theta_0,\theta_1)\ge 2a$，则
>
> $$
> \mathfrak{M}(\Theta, \rho^2) \ge \frac{a^2}{2}\Bigl(1 - \mathrm{TV}(P_{\theta_0}, P_{\theta_1})\Bigr). \tag{19.6}
> $$
> 2. **Fano 不等式与多元下界**：设 $J\sim\mathrm{Unif}\{1,\dots,M\}$（$M\ge 2$），给定 $J=j$ 时观测 $X\sim P_{\theta_j}$，且两两满足 $\rho(\theta_j,\theta_k)\ge 2a$（$j\neq k$）。则任意检验器 $\Psi(X)$ 的错误率 $p_e \coloneqq \mathbb{P}(\Psi(X)\neq J)$ 满足
>
> $$
> p_e \ge 1 - \frac{I(J; X) + \log 2}{\log M},
>     \qquad
>     \mathfrak{M}(\Theta, \rho^2) \ge a^2\left(1 - \frac{I(J;X) + \log 2}{\log M}\right). \tag{19.7}
> $$
>
>   进一步，对任意支配所有 $P_{\theta_j}$ 的参考测度 $Q$，互信息均满足便于计算的上界
>
> $$
> I(J; X) \le \frac{1}{M}\sum_{j=1}^{M} \mathrm{KL}(P_{\theta_j} \| Q)
>     \le \max_{j,k}\mathrm{KL}(P_{\theta_j}\|P_{\theta_k}). \tag{19.8}
> $$

**证明.** (1) 在归约式 (19.5) 中取 $M=2$。对任一二元检验器 $\Psi$，记判为 $1$ 的区域为 $A \coloneqq \{x : \Psi(x)=1\}$，则两类错误概率之和为

$$
P_{\theta_0}(A) + P_{\theta_1}(A^c)
  = 1 - \bigl(P_{\theta_1}(A) - P_{\theta_0}(A)\bigr)
  \ge 1 - \sup_B |P_{\theta_1}(B) - P_{\theta_0}(B)|
  = 1 - \mathrm{TV}(P_{\theta_0}, P_{\theta_1}).
$$

乘以 $\frac{a^2}{2}$ 即得 (19.6)。

(2) 引入错误指示变量 $E \coloneqq \mathbf{1}\{\Psi(X)\neq J\}\in\{0,1\}$，则 $\mathbb{P}(E=1)=p_e$。令 $\widehat{J}\coloneqq\Psi(X)$，对三元组 $(J,E,\widehat{J})$ 应用条件熵链式法则两次：

$$
H(J\mid \widehat{J}) + H(E\mid J,\widehat{J}) = H(J,E\mid\widehat{J}) = H(E\mid\widehat{J}) + H(J\mid E,\widehat{J}).
$$

一方面，给定 $(J,\widehat{J})$ 后 $E$ 完全确定，故 $H(E\mid J,\widehat{J})=0$；另一方面，条件作用不增熵，$H(E\mid\widehat{J})\le H(E)\le \log 2$。再按 $E\in\{0,1\}$ 展开 $H(J\mid E,\widehat{J})$：当 $E=0$ 时必有 $J=\widehat{J}$，条件熵为 $0$；当 $E=1$ 时 $J$ 至多在剩余 $M-1$ 个指标中取值，故条件熵至多为 $\log(M-1)\le \log M$。于是

$$
H(J\mid \widehat{J}) \le H(E) + p_e\log(M-1) \le \log 2 + p_e\log M.
$$

结合 $J\to X\to\widehat{J}$ 的数据处理不等式 $I(J;\widehat{J})\le I(J;X)$（即 $H(J\mid\widehat{J}) = H(J) - I(J;\widehat{J}) \ge \log M - I(J;X)$），整理移项立得 (19.7)。

最后证 (19.8)：记混合边缘分布 $\bar{P} \coloneqq \frac{1}{M}\sum_{j=1}^M P_{\theta_j}$。展开对数似然比 $\log\frac{\mathrm{d} P_{\theta_j}}{\mathrm{d} Q} = \log\frac{\mathrm{d} P_{\theta_j}}{\mathrm{d}\bar{P}} + \log\frac{\mathrm{d}\bar{P}}{\mathrm{d} Q}$ 并对 $j=1,\dots,M$ 求平均：

$$
\frac{1}{M}\sum_{j=1}^M \mathrm{KL}(P_{\theta_j}\|Q)
  = \frac{1}{M}\sum_{j=1}^M \mathrm{KL}(P_{\theta_j}\|\bar{P}) + \mathrm{KL}(\bar{P}\|Q)
  = I(J;X) + \mathrm{KL}(\bar{P}\|Q) \ge I(J;X).
$$

而取 $Q=\bar{P}$ 并对凸函数 $Q'\mapsto \mathrm{KL}(P_{\theta_j}\|Q')$ 用 Jensen 不等式即得第二重不等式。 $\blacksquare$

对于按坐标可加的高维参数空间（如 ${\mathbb{R}}^d$ 中的欧氏平方损失），Assouad 方法将 $d$ 维估计直接拆解为 $d$ 个平行的一维 Le Cam 两点检验，简洁地导出精确维数依赖。

> [!IMPORTANT] 定理 19.7（Assouad 超立方体引理与高维高斯均值极小极大率）
> 1. **Assouad 引理**：设参数子集 $\{\theta_v : v\in\{-1,+1\}^d\}\subseteq\Theta$ 满足按坐标加性分离条件：对一切 $u,v\in\{-1,+1\}^d$ 有 $\rho(\theta_u,\theta_v)^2 \ge 2\tau\sum_{j=1}^d \mathbf{1}\{u_j\neq v_j\}$（$\tau>0$）。记 $u\sim_j v$ 表示 $u,v$ 仅在第 $j$ 个坐标符号相反，则
>
> $$
> \mathfrak{M}(\Theta, \rho^2)
>     \ge \frac{d\tau}{4}\,\min_{1\le j\le d}\ \min_{u\sim_j v} \Bigl(1 - \mathrm{TV}(P_{\theta_u}, P_{\theta_v})\Bigr). \tag{19.9}
> $$
> 2. **高维高斯均值极小极大最优率**：设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(\theta, \sigma^2 I_d)$（$\theta\in{\mathbb{R}}^d$），则平方误差极小极大风险满足双边紧界
>
> $$
> \frac{\sigma^2 d}{16 n}
>     \le \inf_{\widehat\theta}\sup_{\theta\in{\mathbb{R}}^d}\mathbb{E}_\theta\|\widehat\theta - \theta\|_2^2
>     \le \frac{\sigma^2 d}{n}. \tag{19.10}
> $$

**证明.** (1) 任取估计量 $\widehat\theta$，定义其投影超立方体顶点 $\widehat{v}(X) \coloneqq \operatorname*{arg\,min}_{v\in\{-1,+1\}^d}\rho(\widehat\theta(X),\theta_v)$。对任意真顶点 $u$，三角不等式给出 $\rho(\theta_{\widehat{v}},\theta_u) \le \rho(\theta_{\widehat{v}},\widehat\theta) + \rho(\widehat\theta,\theta_u) \le 2\rho(\widehat\theta,\theta_u)$，故 $\rho(\widehat\theta,\theta_u)^2 \ge \frac{1}{4}\rho(\theta_{\widehat{v}},\theta_u)^2 \ge \frac{\tau}{2}\sum_{j=1}^d\mathbf{1}\{\widehat{v}_j(X)\neq u_j\}$。用均匀先验平均控制上确界，并交换关于 $u$ 与坐标 $j$ 的求和次序：

$$
\begin{aligned}
\sup_{\theta\in\Theta}\mathbb{E}_\theta[\rho(\widehat\theta,\theta)^2]
  &\ge \frac{\tau}{2}\sum_{j=1}^d \frac{1}{2^d}\sum_{u\in\{-1,+1\}^d} P_{\theta_u}\bigl(\widehat{v}_j(X)\neq u_j\bigr) \\
  &= \frac{\tau}{2}\sum_{j=1}^d \frac{1}{2^{d-1}}\sum_{u_{-j}} \frac{P_{\theta_{u^{+j}}}(\widehat{v}_j=-1) + P_{\theta_{u^{-j}}}(\widehat{v}_j=+1)}{2},
\end{aligned}
$$

其中 $u^{\pm j}$ 为固定其余坐标 $u_{-j}$ 而第 $j$ 位取 $\pm 1$ 的相邻顶点对（$u^{+j}\sim_j u^{-j}$）。对每一对相邻顶点应用 Le Cam 两点检验错误和下界 $1-\mathrm{TV}(P_{\theta_{u^{+j}}},P_{\theta_{u^{-j}}})$，立得 (19.9)。

(2) 上界直接由**样本均值** $\bar{X}_n=\frac{1}{n}\sum_{i=1}^n X_i$ 给出：$\mathbb{E}_\theta\|\bar{X}_n-\theta\|_2^2 = \frac{\sigma^2 d}{n}$。下界令 $\theta_v \coloneqq \delta v$（$v\in\{-1,+1\}^d$，$\delta>0$ 待定），则 $\|\theta_u-\theta_v\|_2^2 = 4\delta^2\sum_{j=1}^d\mathbf{1}\{u_j\neq v_j\}$，对应 $\tau = 2\delta^2$。对任一对相邻顶点 $u\sim_j v$，结合 Pinsker 不等式 (19.3) 与例 19.3 的张量化公式：

$$
\mathrm{TV}\bigl(P_{\theta_u}^{\otimes n},\, P_{\theta_v}^{\otimes n}\bigr)
  \le \sqrt{\frac{n}{2}\,\mathrm{KL}(P_{\theta_u}\|P_{\theta_v})}
  = \sqrt{\frac{n}{2}\cdot\frac{(2\delta)^2}{2\sigma^2}}
  = \frac{\delta\sqrt{n}}{\sigma}.
$$

取 $\delta \coloneqq \frac{\sigma}{2\sqrt{n}}$ 使 $\mathrm{TV}\le \frac{1}{2}$，代入 (19.9) 即得 $\mathfrak{M}_n \ge \frac{d(2\delta^2)}{4}\bigl(1-\frac{1}{2}\bigr) = \frac{d\delta^2}{4} = \frac{\sigma^2 d}{16 n}$，证得 (19.10)。 $\blacksquare$

#### 例 19.8（$16$ 次抛币的精确极小极大估计与最不利先验）

对 $S\sim\mathrm{Binomial}(16,p)$（$p\in[0,1]$），样本比例 $\widehat{p}=S/16$ 的最大平方风险为 $\max_p\frac{p(1-p)}{16}=\frac{1}{64}=0.015625$。考察平滑估计 $\delta_a(S)=\frac{S+a}{16+2a}$，其风险为 $\frac{16p(1-p)+a^2(1-2p)^2}{(16+2a)^2}$。利用恒等式 $(1-2p)^2=1-4p(1-p)$，令 $a=2$ 即得处处恒定的风险 $R(p,\delta_2)\equiv \frac{4}{20^2}=\frac{1}{100}$。进一步，取 $\mathrm{Beta}(2,2)$ 先验 $\pi(p)=6p(1-p)$，其 Bayes 后验均值恰好是 $\mathbb{E}[p\mid S=s]=\frac{s+2}{20}=\delta_2(s)$。因此任何估计量的最坏风险均至少等于其在该先验下的 Bayes 平均风险，后者又至少为 $\delta_2$ 的常数风险 $\frac{1}{100}$——由此确定整个问题的极小极大值恰为 $0.01$。

## 19.3 经验过程、Rademacher 复杂度、VC 维与 PAC–Bayes 泛化界

转向统计学习理论：给定独立同分布样本 $S=(Z_1,\dots,Z_n)\sim P^{\otimes n}$ 与有界损失函数类 $\mathcal{F} \subseteq [0,1]^{\mathcal{Z}}$，记总体风险 $P f \coloneqq \mathbb{E}[f(Z)]$，**经验风险** $P_n f \coloneqq \frac{1}{n}\sum_{i=1}^n f(Z_i)$。经验风险极小化（ERM）算法 $\widehat{f}\in\operatorname*{arg\,min}_{f\in\mathcal{F}} P_n f$ 的超额风险受**一致偏差** $\sup_{f\in\mathcal{F}}(P f - P_n f)$ 直接控制。

> [!NOTE] 定义 19.9（Rademacher 复杂度、增长函数与 VC 维）
> 1. 设 $\sigma_1,\dots,\sigma_n$ 为独立均匀取自 $\{-1,+1\}$ 的 Rademacher 随机符号。函数类 $\mathcal{F}$ 在样本 $S=(z_1,\dots,z_n)$ 上的**经验 Rademacher 复杂度**定义为
>
> $$
> \widehat{\mathfrak{R}}_n(\mathcal{F}; S)
>     \coloneqq \mathbb{E}_\sigma\!\left[\sup_{f\in\mathcal{F}} \frac{1}{n}\sum_{i=1}^n \sigma_i f(z_i)\right],
>     \qquad
>     \mathfrak{R}_n(\mathcal{F}) \coloneqq \mathbb{E}_S\bigl[\widehat{\mathfrak{R}}_n(\mathcal{F}; S)\bigr]. \tag{19.11}
> $$
> 2. 对二值分类假设类 $\mathcal{H}\subseteq\{0,1\}^{\mathcal{X}}$ 与集合 $C=\{x_1,\dots,x_m\}\subseteq\mathcal{X}$，记限制集 $\mathcal{H}_C \coloneqq \{(h(x_1),\dots,h(x_m)) : h\in\mathcal{H}\}$。若 $|\mathcal{H}_C|=2^m$，称 $\mathcal{H}$ **打散** $C$。定义**增长函数** $\Pi_{\mathcal{H}}(m) \coloneqq \max_{|C|=m}|\mathcal{H}_C|$，以及**VC 维** $\operatorname{VC}(\mathcal{H}) \coloneqq \sup\{m\in{\mathbb{N}} : \Pi_{\mathcal{H}}(m)=2^m\}$。

Rademacher 复杂度直观度量函数族拟合纯随机噪声的能力。下面的核心定理借助鬼样本对称化与 Talagrand 收缩引理将其转化为有限样本高概率泛化界。

> [!IMPORTANT] 定理 19.10（对称化、Talagrand 收缩引理与 Rademacher 泛化界）
> 设 $\mathcal{F}\subseteq[0,1]^{\mathcal{Z}}$（可数或满足可测性条件），样本 $S=(Z_1,\dots,Z_n)\sim P^{\otimes n}$。
>
> 1. **对称化不等式与高概率泛化界**：期望一致偏差满足 $\mathbb{E}_S[\sup_{f\in\mathcal{F}}(Pf - P_n f)] \le 2\mathfrak{R}_n(\mathcal{F})$；进一步，对任意 $\delta\in(0,1)$，以至少 $1-\delta$ 的概率对*所有* $f\in\mathcal{F}$ 一致成立
>
> $$
> P f \le P_n f + 2\,\widehat{\mathfrak{R}}_n(\mathcal{F}; S) + 3\sqrt{\frac{\log(2/\delta)}{2n}}. \tag{19.12}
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

（最后利用了 $-\sigma_i$ 与 $\sigma_i$ 同分布）。最后，注意到改变单个样本 $Z_k$ 时，$\Phi(S)\coloneqq\sup_f(Pf-P_n f)$ 与 $\widehat{\mathfrak{R}}_n(\mathcal{F};S)$ 的变动幅均不超过 $1/n$（因 $f\in[0,1]$）；分别对两者应用第 15 章的 McDiarmid 有界差分不等式（置信度各取 $1-\delta/2$）合并即得 (19.12)。

(2) 对 $n$ 个坐标逐次消去 $\phi$（只需证对最后一个坐标 $n$ 成立，其余依次递推）。固定 $\sigma_1,\dots,\sigma_{n-1}$ 与任意 $g\in\mathcal{G}$，令 $u(g) \coloneqq \sum_{i=1}^{n-1}\sigma_i \phi(g(z_i))$。对 $\sigma_n\in\{\pm 1\}$ 展开期望：

$$
\begin{aligned}
\mathbb{E}_{\sigma_n}\!\left[\sup_{g\in\mathcal{G}}\bigl(u(g) + \sigma_n \phi(g(z_n))\bigr)\right]
  &= \frac{1}{2}\sup_{g_1,g_2\in\mathcal{G}}\Bigl(u(g_1)+u(g_2)+\phi(g_1(z_n))-\phi(g_2(z_n))\Bigr) \\
  &\le \frac{1}{2}\sup_{g_1,g_2\in\mathcal{G}}\Bigl(u(g_1)+u(g_2)+L|g_1(z_n)-g_2(z_n)|\Bigr).
\end{aligned}
$$

因 $(g_1,g_2)$ 对称，绝对值可去掉（若 $g_1(z_n)<g_2(z_n)$ 则互换 $g_1,g_2$ 而不减右端），故右端恰好等于 $\mathbb{E}_{\sigma_n}[\sup_{g\in\mathcal{G}}(u(g) + \sigma_n L g(z_n))]$。依次对坐标 $n-1,\dots,1$ 重复上述步骤即得 $\widehat{\mathfrak{R}}_n(\phi\circ\mathcal{G};S)\le L\,\widehat{\mathfrak{R}}_n(\mathcal{G};S)$。 $\blacksquare$

> [!IMPORTANT] 引理 19.11（Massart 有限类引理）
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

> [!IMPORTANT] 定理 19.12（Sauer–Shelah–Perles 引理与 VC 复杂度界）
> 设二分类假设类 $\mathcal{H}\subseteq\{0,1\}^{\mathcal{X}}$ 满足 $\operatorname{VC}(\mathcal{H}) \le V < \infty$。则对一切样本量 $m\ge 1$ 皆有
>
> $$
> \Pi_{\mathcal{H}}(m) \le \sum_{i=0}^{V} \binom{m}{i}, \tag{19.13}
> $$
>
> 且当 $m\ge V\ge 1$ 时有 $\sum_{i=0}^V\binom{m}{i}\le \bigl(\frac{em}{V}\bigr)^V$。结合 Massart 有限类引理，立得经验 Rademacher 复杂度上界 $\widehat{\mathfrak{R}}_n(\mathcal{H}; S) \le \sqrt{\frac{2 V\log(en/V)}{n}}$（$n\ge V$）。

**证明.** 我们用对点数 $m$ 的数学归纳法证明更强的组合命题（Pajor 引理）：对任意有限集 $C=\{x_1,\dots,x_m\}$ 与任意假设类 $\mathcal{H}$，总有

$$
|\mathcal{H}_C| \le \bigl|\{B\subseteq C : \mathcal{H}\text{ 打散 }B\}\bigr| \tag{19.14}
$$

（约定空集 $\emptyset$ 恒被任意非空 $\mathcal{H}$ 打散）。当 $m=1$ 时：若 $|\mathcal{H}_C|=1$ 则至少打散 $\emptyset$；若 $|\mathcal{H}_C|=2$ 则同时打散 $\emptyset$ 与 $C$，故 (19.14) 成立。

设 (19.14) 对 $m-1$ 点成立，考察 $C=\{x_1,\dots,x_m\}$ 并令 $C'\coloneqq\{x_2,\dots,x_m\}$。将 $\mathcal{H}_C$ 按在 $x_1$ 上是否同时出现 $0$ 和 $1$ 拆为两个投影集合：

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

将两不等式相加即得 $|\mathcal{H}_C| = |Y_0| + |Y_1| \le |\{B\subseteq C : \mathcal{H}\text{ 打散 }B\}|$，归纳完毕。既然 $\operatorname{VC}(\mathcal{H})\le V$，任何被 $\mathcal{H}$ 打散的 $B\subseteq C$ 必满足 $|B|\le V$，故此类子集总数至多为 $\sum_{i=0}^V\binom{m}{i}$，证得 (19.13)。对 $m\ge V$，因 $(\frac{V}{m})^V\sum_{i=0}^V\binom{m}{i} \le \sum_{i=0}^m\binom{m}{i}(\frac{V}{m})^i = (1+\frac{V}{m})^m \le e^V$，即得 $(\frac{em}{V})^V$。最后由引理 19.11，有限集 $A=\mathcal{H}_S\subseteq [0,1]^n$ 满足 $R\le\sqrt{n}$ 与 $|A|\le (\frac{en}{V})^V$，故 $\widehat{\mathfrak{R}}_n(\mathcal{H};S)\le \frac{\sqrt{n}}{n}\sqrt{2 V\log(en/V)} = \sqrt{\frac{2 V\log(en/V)}{n}}$。 $\blacksquare$

#### 例 19.13（大间隔线性分类器的维数无关泛化界）

考虑 ${\mathbb{R}}^d$ 上的线性分类器 $x\mapsto\operatorname{sign}(\langle w,x\rangle)$（$\|w\|_2\le B$，样本满足 $\|x_i\|_2\le R$）与斜坡（ramp）间隔损失 $\phi_\gamma(u) \coloneqq \min\bigl(1,\max(0, 1 - u/\gamma)\bigr)$（间隔参数 $\gamma>0$）。一方面，$\phi_\gamma(y\langle w,x\rangle)\ge \mathbf{1}\{y\langle w,x\rangle \le 0\}$ 控制 $0\text{--}1$ 分类误差；另一方面，$\phi_\gamma$ 是 $\frac{1}{\gamma}$-Lipschitz 函数。联合定理 19.10（收缩引理）与题19.2 的单位球复杂度界 $\frac{BR}{\sqrt{n}}$，立得以至少 $1-\delta$ 概率一致成立的**大间隔泛化界**：

$$
\mathbb{P}\bigl(Y\langle w,X\rangle \le 0\bigr)
  \le \frac{1}{n}\sum_{i=1}^n \phi_\gamma(Y_i\langle w,X_i\rangle) + \frac{2 B R}{\gamma\sqrt{n}} + 3\sqrt{\frac{\log(2/\delta)}{2n}}.
$$

与 VC 维界 $O(\sqrt{d/n})$ 截然不同，该界完全不含环境维数 $d$，解释了支持向量机与核方法在高维乃至无穷维空间中的稳健泛化。

经典 VC 与 Rademacher 界要求对整个函数族作与数据无关的一致控制。PAC–Bayes 理论则允许学习器根据数据选出一个参数后验分布 $Q$，仅按后验偏离先验 $\pi$ 的相对熵 $\mathrm{KL}(Q\|\pi)$ 计入复杂度项。

> [!IMPORTANT] 定理 19.14（Donsker–Varadhan 变分原理与 PAC–Bayes 泛化定理）
> 1. **Donsker–Varadhan 变分公式**：设 $\pi$ 为假设空间 $\mathcal{H}$ 上的概率测度，$g:\mathcal{H}\to{\mathbb{R}}$ 可测且 $\mathbb{E}_\pi[e^g]<\infty$。则对一切满足 $Q\ll\pi$ 的概率测度 $Q$ 恒有
>
> $$
> \mathbb{E}_Q[g(h)] - \mathrm{KL}(Q\|\pi) \le \log\mathbb{E}_\pi\bigl[e^{g(h)}\bigr], \tag{19.15}
> $$
>
>   等号在 Gibbs 测度 $\frac{\mathrm{d} Q^*}{\mathrm{d}\pi}(h) = \frac{e^{g(h)}}{\mathbb{E}_\pi[e^g]}$ 处取到。
> 2. **PAC–Bayes 泛化界**：设损失 $\ell(h,z)\in[0,1]$，固定与样本 $S$ 无关的**先验分布** $\pi\in\mathcal{P}(\mathcal{H})$ 与参数 $\lambda>0$。则对任意 $\delta\in(0,1)$，以至少 $1-\delta$ 的样本概率，对*所有*（可任意依赖样本 $S$ 选取的）**后验分布** $Q\in\mathcal{P}(\mathcal{H})$ 一致成立
>
> $$
> \mathbb{E}_{h\sim Q}[L(h)]
>     \le \mathbb{E}_{h\sim Q}[\widehat{L}_n(h)] + \frac{\mathrm{KL}(Q\|\pi) + \log(1/\delta)}{\lambda} + \frac{\lambda}{8n}. \tag{19.16}
> $$

**证明.** (1) 若 $\mathrm{KL}(Q\|\pi)=\infty$ 则 (19.15) 平凡成立。设 $\mathrm{KL}(Q\|\pi)<\infty$，记 $q(h)\coloneqq\frac{\mathrm{d} Q}{\mathrm{d}\pi}(h)$，在集合 $\{q>0\}$ 上对严格凹函数 $\log$ 应用 Jensen 不等式：

$$
\begin{aligned}
\mathbb{E}_Q[g(h)] - \mathrm{KL}(Q\|\pi)
  &= \mathbb{E}_Q\!\left[\log\frac{e^{g(h)}}{q(h)}\right]
   \le \log \mathbb{E}_Q\!\left[\frac{e^{g(h)}}{q(h)}\right] \\
  &= \log \int_{\{q>0\}} e^{g(h)}\,\mathrm{d}\pi(h)
   \le \log \mathbb{E}_\pi\bigl[e^{g(h)}\bigr].
\end{aligned}
$$

将 $Q^*$ 直接代入左端即验证取等。

(2) 对任一固定假设 $h\in\mathcal{H}$，记泛化差 $G(h,S) \coloneqq L(h) - \widehat{L}_n(h) = \frac{1}{n}\sum_{i=1}^n \bigl(\mathbb{E}[\ell(h,Z)] - \ell(h,Z_i)\bigr)$。由于每一项均值为 $0$ 且取值于长度为 $1$ 的区间内，由第 15 章 Hoeffding 引理得矩母函数界 $\mathbb{E}_S\bigl[e^{\lambda G(h,S)}\bigr] \le e^{\lambda^2/(8n)}$。因为先验 $\pi$ 不依赖样本 $S$，由 Tonelli/Fubini 定理交换期望次序：

$$
\mathbb{E}_S\Bigl[\mathbb{E}_{h\sim\pi}\bigl[e^{\lambda G(h,S)}\bigr]\Bigr]
  = \mathbb{E}_{h\sim\pi}\Bigl[\mathbb{E}_S\bigl[e^{\lambda G(h,S)}\bigr]\Bigr]
  \le e^{\lambda^2/(8n)}.
$$

对非负随机变量 $U(S) \coloneqq \mathbb{E}_{h\sim\pi}[e^{\lambda G(h,S)}]$ 应用 Markov 不等式：以至少 $1-\delta$ 的样本概率有 $U(S) \le \frac{1}{\delta}e^{\lambda^2/(8n)}$，取对数即

$$
\log\mathbb{E}_{h\sim\pi}\bigl[e^{\lambda G(h,S)}\bigr] \le \log\frac{1}{\delta} + \frac{\lambda^2}{8n}.
$$

在该高概率事件上，对*任意*后验分布 $Q$（可任意依赖样本 $S$）将 $g(h)=\lambda G(h,S)$ 代入变分不等式 (19.15) 得 $\lambda\mathbb{E}_Q[G(h,S)] - \mathrm{KL}(Q\|\pi) \le \log(1/\delta) + \frac{\lambda^2}{8n}$；两边同除以 $\lambda>0$ 并移项立得 (19.16)。 $\blacksquare$

> [!WARNING] 反例：一致收敛无法解释过参数化模型的良性过拟合
> 经典 VC 维与 Rademacher 泛化界 (19.12) 依赖**算法无关的一致收敛**（即要求整个假设族上 $\sup_{f\in\mathcal{F}}|Pf - P_n f|\to 0$），但在现代过参数化机器学习中这一前提不再成立。考察带 $15\%$ 标签翻转噪声的二分类问题：假设一个高维过参数化函数族 $\mathcal{F}$ 足够丰富，能够以*零训练误差*精确插值任意随机标记（正如深层神经网络或高维核插值器在随机标签实验中所表现的那样）。一方面，经验风险 $\widehat{L}_n(\widehat{f})=0$ 而任意模型的贝叶斯最优总体风险至少为 $0.15$，甚至插值函数在噪声之外仍可取得接近 $0.15$ 的良好泛化（良性过拟合）；另一方面，既然 $\mathcal{F}$ 能插值任意 Rademacher 符号 $\sigma\in\{\pm 1\}^n$，其经验 Rademacher 复杂度直接退化至平凡上界 $\widehat{\mathfrak{R}}_n(\mathcal{F};S) = \mathbb{E}_\sigma[\sup_f\frac{1}{n}\sum_i\sigma_i f(x_i)] = 1$，使 (19.12) 给出平凡的 $>2$ 泛化上界。这一反例说明仅靠一致收敛框架不足以刻画过参数化学习，需要转向依赖优化轨迹与数据分布的 PAC–Bayes 界及第 20 章的隐式偏置与良性过拟合理论。




**表 19.1：极小极大下界方法与统计学习泛化工具核心特性对比**


| 方法 / 界 | 核心数学工具 | 典型输出量级 | 适用场景与局限 |
| --- | --- | --- | --- |
| Le Cam 两点法 | 二元检验 + $\mathrm{TV}$/Pinsker | $a^2(1-\mathrm{TV})/2$ | 1 维参数或泛函估计；难捕捉维数 $d$ |
| Fano 多元法 | 条件熵 + 包装集 $M$ | $a^2(1-\frac{I+\log 2}{\log M})$ | 高维稀疏与非参数估计；需构造包装 |
| Assouad 引理 | 超立方体 + 逐坐标配对 | $\frac{d\tau}{2}(1-\max\mathrm{TV})$ | 加性损失高维估计（如 $\Omega(\sigma^2 d/n)$） |
| VC / Rademacher | 对称化 + Sauer–Shelah | $O(\sqrt{V\log n / n})$ | 算法无关一致界；过参数化插值失效 |
| PAC–Bayes 界 | Donsker–Varadhan 变分 | $\sqrt{\mathrm{KL}(Q\\|\pi)/(2n)}$ | 依赖先验与后验算法；可刻画平坦极小 |

## 19.4 数值镜像：高维均值极小极大斜率、Rademacher 复杂度与 PAC–Bayes 界

本节用纯 Python（NumPy 与 SciPy，固定随机种子）设计三组数值实验，实证本章的极小极大下界与泛化复杂度理论：

1. **高维均值风险 vs Assouad / Fano 下界对数斜率**：在 $d=16,\sigma=1$ 下扫描 $n\in\{20,40,80,160,320\}$，实测样本均值平方风险并与 Assouad 理论下界（$\frac{\sigma^2 d}{16n}$）及 Fano 正交稀疏包装下界同台比较，最小二乘拟合双对数斜率以验证 $-1.00$ 的极小极大缩放律；
2. **Rademacher 复杂度上界与插值区失效演示**：对 $\ell_2$ 单位球线性族对比经验 Rademacher 复杂度 $\widehat{\mathfrak{R}}_n$ 与 Frobenius 理论界 $\|X\|_F/n$，并对比欠参数（$d=10\ll n=100$）与过参数化（$d=400\gg n=100$）二分类线性插值器的符号拟合能力；
3. **PAC–Bayes 泛化界实测**：在合成二维线性可分带噪二分类任务上，取标准高斯先验 $\pi=\mathcal{N}(0,I_d)$ 与数据训练后验 $Q=\mathcal{N}(\widehat w, \tau^2 I_d)$，解析计算 $\mathrm{KL}(Q\|\pi)$ 与式 (19.16) 的最优 $\lambda$ 泛化界，对比经验风险、真实测试风险与 Rademacher 界。

### 高维均值极小极大斜率、Rademacher 复杂度与 PAC–Bayes 泛化界

```python
import numpy as np
from scipy.special import expit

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
# 局部 Fano (16 维正交稀疏信号包装 M=16)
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

tau = 0.25
# 高斯后验对标准高斯先验的精确 KL 散度
kl_qp = 0.5 * (float(w @ w) + d_pb * (tau ** 2 - 1.0
               - np.log(tau ** 2)))
W_q = w + tau * rng.normal(size=(400, d_pb))
emp_q = float(np.mean((X_tr @ W_q.T > 0.0) != y_tr[:, None]))
test_q = float(np.mean((X_te @ W_q.T > 0.0) != y_te[:, None]))
# 最优 lambda 使 KL/lam + lam/(8n) 取最小值 sqrt((KL+log(1/d))/(2n))
pb_gap = float(
    np.sqrt((kl_qp + np.log(1.0 / delta)) / (2.0 * n_pb)))
pb_bnd = emp_q + pb_gap
# 对比有界线性族 Rademacher 界 (范数 B=||w||, 1-Lipschitz 代理)
rad_lin = float(
    np.linalg.norm(w) * np.linalg.norm(X_tr, "fro") / n_pb)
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
PAC-Bayes: emp=0.204 test=0.217 KL=4.69
Bounds   : PB=0.302 (gap=0.098) Rad_gap=0.486
```

实验结果从三个维度精确印证了本章理论：(1) 在 $d=16$ 高维高斯均值估计中，样本均值风险与 Assouad 理论下界 $\frac{d}{16n}$ 之比稳定保持在 $15.82\text{--}16.02$（精确理论比值 $16$），两者双对数斜率分别为 $-1.002$ 与 $-1.000$，印证了 $\Theta(\sigma^2 d/n)$ 极小极大最优率；(2) 在单位球线性族中，经验 Rademacher 复杂度（$0.0967,\,0.0995$）紧贴 Frobenius 理论界（$0.0995,\,0.0996$），但当维数增至过参数化区 $d=400>n=100$ 时，无约束线性模型拟合纯随机符号的准确率跃升至 $1.000$，直观呈现了一致收敛界在插值区的失效；(3) 在合成二分类任务中，高斯后验（$\mathrm{KL}=4.69$）的 PAC–Bayes 上界 $0.302$（泛化间隙 $0.098$）严格且紧凑地包住真实测试风险 $0.217$，显著优于全局 Rademacher 间隙 $0.486$。

> [!NOTE] 多维视角与跨卷贯通：信息不可逆性、统计极限与泛化理论的桥梁
> 本章构成了计算数学中“信息—统计—学习”三角的理论中枢：
>
> 1. **信息论与概率接口**：数据处理不等式与 Pinsker 不等式根植于卷二·第 20 章的条件期望与卷五·第 18 章的 Shannon 信息论（本卷采用自然对数奈特制，故 Pinsker 常数为 $\frac{1}{2}$，对应卷五比特制下的 $\frac{\ln 2}{2}$）；第 15 章的 Hoeffding 引理与 McDiarmid 有界差分不等式则是 Rademacher 与 PAC–Bayes 有限样本高概率界的直接基石。
> 2. **统计推断接口**：第 18 章给出的样本均值 $O(\sigma^2 d/n)$ 与高维 Lasso $O(\sigma^2 s\log d/n)$ 上界，在本章经由 Assouad 与 Fano 方法被证明在极小极大意义下阶数不可改进；而第 17 章的 $W_1$ 对偶与总变差、KL 散度共同构成了概率分布度量谱系。
> 3. **深度学习接口**：本章警示盒指出的一致收敛在过参数化插值区的失效，正是下一章（第 20 章）转向神经切线核（NTK）、隐式偏置、双下降与良性过拟合分析的直接动因。

## 本章习题

1. **19.1** **[基础]**  验证若两个不同参数 $\theta_0\neq\theta_1$ 对应完全相同的观测分布（$P_{\theta_0}=P_{\theta_1}$，即模型不可辨识），Le Cam 两点法 (19.6) 给出何种极小极大下界？再利用 Le Cam 两点法与 Pinsker 不等式，证明估算一元 Bernoulli 均值 $p\in[0,1]$ 在平方损失下的极小极大下界为 $\Omega(1/n)$。
2. **19.2** **[基础]**  证明 $\ell_2$ 范数有界线性函数族 $\mathcal{F}_B \coloneqq \{x\mapsto \langle w, x\rangle : \|w\|_2\le B\}$ 在样本 $X=[x_1,\dots,x_n]^T\in{\mathbb{R}}^{n\times d}$ 上的经验 Rademacher 复杂度满足紧界 $\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X) \le \frac{B\|X\|_F}{n}$；当所有样本满足 $\|x_i\|_2\le R$ 时，指出其对维数 $d$ 的独立性。
3. **19.3** **[进阶]**  证明：(i) 一维实轴上的单边阈值分类器族 $\mathcal{H}_{\mathrm{thr}} \coloneqq \{x\mapsto \mathbf{1}\{x\ge t\} : t\in{\mathbb{R}}\}$ 的 VC 维恰为 $1$；(ii) ${\mathbb{R}}^d$ 中的仿射半空间分类器族 $\mathcal{H}_{\mathrm{lin}} \coloneqq \{x\mapsto \mathbf{1}\{\langle w,x\rangle + b\ge 0\}\}$ 的 VC 维恰为 $d+1$（利用 Radon 定理证明任何 $d+2$ 个点均无法被打散）。
4. **19.4** **[进阶]**  结合 Fano 不等式 (19.7) 与参考分布互信息上界 (19.8)，考察 $d$ 维 $1$-稀疏高斯均值估计问题 $\Theta_1 \coloneqq \{\theta\in{\mathbb{R}}^d : \|\theta\|_0\le 1\}$（$X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathcal{N}(\theta,\sigma^2 I_d)$，$d\ge 4$）。取候选集 $\theta_j = r e_j$（$j=1,\dots,d$）与参考分布 $Q=\mathcal{N}(0,\sigma^2 I_d)^{\otimes n}$，选取合适的半径 $r$ 证明极小极大下界 $\mathfrak{M}_n(\Theta_1,\|\cdot\|_2^2) = \Omega\bigl(\frac{\sigma^2 \log d}{n}\bigr)$，并与第 18 章 $s=1$ 时的 Lasso 上界对比。
5. **19.5** **[挑战]**  证明精细化 Fano 不等式：对均匀指标 $J\sim\mathrm{Unif}\{1,\dots,M\}$ 与错误率 $p_e=\mathbb{P}(\Psi(X)\neq J)$，严格成立 $\log M - I(J;X) \le h_2(p_e) + p_e\log(M-1)$，其中 $h_2(t)\coloneqq-t\log t-(1-t)\log(1-t)$ 为二元熵。进一步证明：(i) 对 $M=2$ 且 $X$ 与 $J$ 独立时，该精细界精确还原随机猜测下界 $p_e\ge 1/2$（而放缩为 $\log 2$ 的粗界退化为 $0$）；(ii) 证明函数 $\varphi(t)\coloneqq h_2(t)+t\log(M-1)$ 在 $(0,1-\frac{1}{M})$ 上严格单调递增，从而可通过反演 $\varphi$ 数值求解紧确错误率下界。
6. **19.6** **[编程]**  编写自包含 Python 程序，实证例 19.8 中 $n=16$ 次抛币的精确极小极大估计与精细 Fano 下界反演：（a）精确枚举二项分布全部 $17$ 种观测，比较样本比例 $S/16$ 与平滑估计 $(S+2)/20$ 在 $p\in[0,1]$ 上的风险曲线，并用 Gauss–Legendre 积分验证在 $\mathrm{Beta}(2,2)$ 先验下 $(S+2)/20$ 的 Bayes 平均风险精确等于 $0.01$ 且任何偏移均严格增大平均风险；（b）用二分法反演题19.5 的精细 Fano 方程，对比 $M\in\{2,8,32\}$ 下精细界与粗界的紧致度差距。
