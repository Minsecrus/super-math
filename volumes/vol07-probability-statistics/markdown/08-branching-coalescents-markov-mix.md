# 第 8 章 分枝过程、Kingman 合并过程与可逆 Markov 链截断

> [!TIP] 时间前向繁殖、时间后向谱系与高维随机游走的锐利阈值
> 设想规模为 $N$ 的生物种群历经世代更替：沿时间**前向**追踪祖先的后代总数，独立同分布随机繁殖在临界点 $m=1$ 两侧呈现灭绝—爆发相变，临界存续种群的谱系树经标度收敛于连续随机树；沿时间**后向**回溯当下 $n$ 个样本的祖先谱系，任意两条谱系成对汇聚，即便初始样本趋于无穷，谱系树仍能在任意正时间内塌缩为有限条支路。而在高维组合空间（如超立方体或扑克牌排列群）上运行可逆 Markov 链时，全变差距离常在某个精确时刻附近以极窄窗口由近 $1$ 骤降至近 $0$。
>
> 本章将第 2 章鞅论与离散 Markov 链及第 3 章布朗运动推向三个相互呼应的方向：
>
> 1. **前向分枝与随机树**：建立 Galton–Watson 灭绝准则、超临界 Kesten–Stigum $L\log L$ 定理、临界 Kolmogorov 灭绝速率与 Yaglom 指数极限，以及 Aldous 连续随机树（CRT）与超布朗运动；
> 2. **后向合并与可交换划分**：由 Moran/Wright–Fisher 模型导出 Kingman 合并过程、“从无穷坠落”与 Watterson 树长公式，经中性突变导出 Ewens 抽样公式、中国餐馆过程（CRP）、Poisson–Dirichlet 分布及 $\Lambda$-合并；
> 3. **高维混合与截断阈值**：建立耦合引理、强平稳时、Bubley–Dyer 路径耦合、谱隙与对数 Sobolev 常数，并严格证明超立方体游走与 Bayer–Diaconis 鸽尾洗牌的锐利截断（Cutoff）现象。

## 8.1 Galton–Watson 分枝过程与连续随机树

> [!NOTE] 定义 8.1（Galton–Watson 分枝过程与概率生成函数）
> 设 $\{\xi_{n,i} : n\ge 0,\, i\ge 1\}$ 为独立同分布非负整数值随机变量，其公共分布 $\{p_k\}_{k\ge 0}$（$p_k\coloneqq{\mathbb{P}}(\xi_{0,1}=k)$）称为**后代分布**（offspring distribution），均值 $m\coloneqq\mathbb{E}[\xi_{0,1}]\in[0,\infty]$，方差 $\sigma^2\coloneqq\operatorname{Var}(\xi_{0,1})$。递推定义 $Z_0\coloneqq 1$、$Z_{n+1}\coloneqq\sum_{i=1}^{Z_n}\xi_{n,i}$（空和为 $0$），称 $(Z_n)_{n\ge 0}$ 为 **Galton–Watson 分枝过程**（Galton–Watson branching process）。其**概率生成函数**（PGF）为 $f(s)\coloneqq\mathbb{E}[s^{\xi_{0,1}}]=\sum_{k=0}^\infty p_k s^k$（$s\in[0,1]$），记 $f_0(s)\coloneqq s$，$f_{n+1}(s)\coloneqq f(f_n(s))$。

对 $Z_n$ 取条件期望并利用条件独立性得 $\mathbb{E}[s^{Z_{n+1}}\mid Z_n] = f(s)^{Z_n}$，归纳即得基本迭代恒等式

$$
\mathbb{E}[s^{Z_n}] = f_n(s), \qquad \mathbb{E}[Z_n] = m^n \quad (n\ge 0). \tag{8.1}
$$

由于事件 $\{Z_n=0\}\subseteq\{Z_{n+1}=0\}$ 单调递增，**灭绝概率**（extinction probability）满足 $q\coloneqq{\mathbb{P}}(\exists\, n\ge 1,\, Z_n=0) = \lim_{n\to\infty} f_n(0)$。

> [!IMPORTANT] 定理 8.2（灭绝概率的最小不动点定理）
> 设 $(Z_n)_{n\ge 0}$ 为 Galton–Watson 分枝过程，排除平凡情形 $p_1 = 1$。则：(1) 灭绝概率 $q$ 是 $f(s)=s$ 在 $[0,1]$ 上的最小非负根；(2) $q=1 \iff m\le 1$（亚临界 $m<1$ 或临界 $m=1$），$q\in[0,1) \iff m>1$（超临界）。

**证明.** (1) 记 $q_n\coloneqq f_n(0)$，则 $0=q_0\le q_1=p_0\le 1$。由 $f$ 在 $[0,1]$ 上非降连续，归纳知 $q_n$ 单调非降收敛于 $q\in[0,1]$，对 $q_{n+1}=f(q_n)$ 取极限得 $f(q)=q$。若 $r\in[0,1]$ 满足 $f(r)=r$，则由 $0\le r$ 归纳得 $q_n=f_n(0)\le f_n(r)=r$，故 $q\le r$。

(2) 若 $p_0=0$，则 $q=0$ 且排除 $p_1=1$ 后 $m>1$；若 $p_0+p_1=1$ 且 $p_0>0$，则 $f(s)=p_0+(1-p_0)s$ 仅有不动点 $1$ 且 $m=1-p_0<1$。其余情形满足 $p_0>0$ 与 $p_0+p_1<1$，故 $f''(s)>0$（$s\in(0,1)$），即 $g(s)\coloneqq f(s)-s$ 在 $[0,1]$ 上严格凸，且 $g(0)=p_0>0$，$g(1)=0$，$g'(1-)=m-1$。若 $m\le 1$，则 $g'(s)<g'(1-)\le 0$ 于 $(0,1)$，故 $g$ 严格递减，在 $[0,1)$ 上 $g(s)>0$，唯一根为 $q=1$；若 $m>1$，则 $g'(1-)>0$，存在 $s_\ast\in(0,1)$ 使 $g(s_\ast)<0$，由介值定理与严格凸性知 $g$ 在 $(0,1)$ 内有唯一根 $q<1$。 $\blacksquare$

在超临界情形 $1<m<\infty$ 下，记 $\mathcal{F}_n\coloneqq\sigma(Z_0,\dots,Z_n)$，则 $W_n\coloneqq Z_n / m^n$ 为满足 $\mathbb{E}[W_n]=1$ 的非负鞅。由第 2 章 Doob 鞅收敛定理，$W_n\to W\ge 0$ a.s. 且 $\mathbb{E}[W]\le 1$。然而非负鞅未必一致可积，下述定理给出 $W$ 非退化的精确阈值。

> [!IMPORTANT] 定理 8.3（超临界 Kesten–Stigum $L\log L$ 定理）
> 设 $(Z_n)_{n\ge 0}$ 为超临界 Galton–Watson 过程（$1<m<\infty$），$W\coloneqq\lim_{n\to\infty} Z_n/m^n$ a.s.。则下列条件等价：
>
> 1. $\mathbb{E}[\xi\ln^+\xi] < \infty$（其中 $\ln^+ x\coloneqq\max(\ln x,0)$）；
> 2. $W_n\to W$ 于 $L^1$（等价于 $\mathbb{E}[W]=1$）；
> 3. ${\mathbb{P}}(W>0)>0$（此时必有 ${\mathbb{P}}(W=0)=q$）。
>
> 若 $\mathbb{E}[\xi\ln^+\xi]=\infty$，则尽管存续概率 $1-q>0$，仍有 $W=0$ a.s.。

**证明与脊柱分解要点.** **有限方差的 $L^2$ 充分性与不动点结构**：由 $Z_{n+1}=\sum_{i=1}^{Z_1} Z_n^{(i)}$ 除以 $m^{n+1}$ 并令 $n\to\infty$，得分布方程

$$
W \stackrel{d}{=} \frac{1}{m}\sum_{i=1}^{Z_1} W^{(i)}, \tag{8.2}
$$

其中 $W^{(i)}$ 与 $W$ 同分布且彼此并独立于 $Z_1$。取事件 $\{W=0\}$ 的概率得 ${\mathbb{P}}(W=0)=f({\mathbb{P}}(W=0))$，故 ${\mathbb{P}}(W=0)\in\{q,1\}$，从而 ${\mathbb{P}}(W>0)>0 \iff {\mathbb{P}}(W=0)=q$。又由非负变量列的 Scheffé 引理，$W_n\to W$ 于 $L^1 \iff \mathbb{E}[W]=1$。特别地，若 $\sigma^2<\infty$，条件方差展开得 $\operatorname{Var}(W_{n+1})-\operatorname{Var}(W_n)=\mathbb{E}[\operatorname{Var}(W_{n+1}\mid\mathcal{F}_n)]=\sigma^2 m^{-n-2}$，累加知 $\sup_n\operatorname{Var}(W_n)=\frac{\sigma^2}{m(m-1)}<\infty$，故 $W_n$ 为 $L^2$ 有界鞅，立即推出 (2) 与 (3)。

**一般 $L\log L$ 阈值的脊柱分解**：在带根平面树空间上以鞅 $W_n$ 为 Radon–Nikodym 导数对 Galton–Watson 树测度 $\mu$ 作倾斜，得**规模偏置树**（size-biased tree）测度 $\widehat{\mu}$：它含有一条无限**脊柱**（spine）$(v_0,v_1,\dots)$，脊柱节点 $v_k$ 的后代数 $\widehat{\xi}_k$ 独立服从 $\widehat{p}_j\coloneqq j p_j/m$，从中均匀选一子女作下一代脊柱节点 $v_{k+1}$，其余 $\widehat{\xi}_k-1$ 个旁支节点独立生长为普通 Galton–Watson 子树。

在 $\widehat{\mu}$ 下，对不记录脊柱的有限代树所生成的滤过，$1/W_n$ 是非负上鞅（换回 $\mu$ 时须乘上 $\mathbf{1}_{\{W_n>0\}}$），故 $W_n$ 几乎必然有极限，允许取值 $+\infty$。由独立性、Borel–Cantelli 引理及对数矩的尾和判据，对任意 $b>1$ 几乎必然有

$$
\{\widehat{\xi}_k>b^k\}\ \text{发生无穷多次}
  \iff \sum_{k=0}^\infty {\mathbb{P}}(\widehat{\xi}_k > b^k) = \infty
  \iff \mathbb{E}[\ln^+\widehat{\xi}_0] = \infty.
$$

由于 $\mathbb{E}[\ln^+\widehat{\xi}_0]=m^{-1}\mathbb{E}[\xi\ln^+\xi]$，若此矩无穷，取 $b=m^2$，由 $W_{k+1}\ge\widehat{\xi}_k/m^{k+1}$ 知 $W_n\to\infty$ $\widehat{\mu}$-a.s.，故 $\widehat{\mu}\perp\mu$，由测度分解得 $\mathbb{E}_\mu[W]=0$。若此矩有限，取 $1<b<m$，则最终 $\widehat{\xi}_k\le b^k$。条件于脊柱各代后代数，$W_n$ 的期望为 $m^{-n}+\sum_{k<n}m^{-k-1}(\widehat{\xi}_k-1)$，对 $n$ 一致有界。条件 Fatou 引理遂给出 $\lim W_n<\infty$ $\widehat{\mu}$-a.s.，从而 $\widehat{\mu}\ll\mu$ 且 $\mathbb{E}_\mu[W]=1$。结合前述不动点结构即得结论。 $\blacksquare$

#### 例 8.4（反例：超临界存续却满足 $W = 0$ a.s.）

取 $c>0$ 使 $p_k\coloneqq \frac{c}{k^2(\ln k)^2}$（$k\ge 3$）满足 $\sum_{k=3}^\infty p_k < 1$ 且 $m = c\sum_{k=3}^\infty \frac{1}{k(\ln k)^2} > 1$（余量置于 $p_0>0$，$p_1=p_2=0$）。由定理 8.2 知 $q<1$，种群以正概率存续且 $Z_n\to\infty$；但 $\mathbb{E}[\xi\ln^+\xi] = c\sum_{k=3}^\infty \frac{1}{k\ln k} = \infty$，故由定理 8.3 必有 $Z_n/m^n\to 0$ a.s.，其真实增长严格慢于 $m^n$（须用 Seneta–Heyde 慢变归一化序列 $c_n$ 使 $c_{n+1}/c_n\to m$）。

> [!IMPORTANT] 定理 8.5（临界分枝的 Kolmogorov 灭绝速率与 Yaglom 指数极限定理）
> 设临界 Galton–Watson 过程满足 $m=1$ 且 $0<\sigma^2=\operatorname{Var}(\xi)<\infty$。则：
>
> $$
> \lim_{n\to\infty} n\,{\mathbb{P}}(Z_n > 0) = \frac{2}{\sigma^2},
>   \qquad
>   \frac{Z_n}{n}\,\Big|\,\{Z_n > 0\} \xrightarrow{\;d\;} \mathrm{Exp}\!\left(\frac{2}{\sigma^2}\right). \tag{8.3}
> $$

**证明.** 由 $f(1)=f'(1-)=1$ 与 $f''(1-)=\sigma^2\in(0,\infty)$，当 $s\uparrow 1$ 时有 $1-f(s) = (1-s) - \frac{\sigma^2}{2}(1-s)^2 + o((1-s)^2)$。定义 $\Delta(s)\coloneqq\frac{1}{1-f(s)}-\frac{1}{1-s}$（$s\in[0,1)$），则

$$
\Delta(s) = \frac{f(s)-s}{(1-s)(1-f(s))}
  = \frac{\frac{\sigma^2}{2}+o(1)}{1-\frac{\sigma^2}{2}(1-s)+o(1-s)}
  \xrightarrow{s\uparrow 1} \frac{\sigma^2}{2}.
$$

因 $f_k(0)\le f_k(s)<1$ 且 $f_k(0)\uparrow q=1$，故 $f_k(s)\uparrow 1$ 关于 $s\in[0,1)$ 一致成立。对伸缩和取平均：

$$
\frac{1}{n}\left(\frac{1}{1-f_n(s)} - \frac{1}{1-s}\right)
  = \frac{1}{n}\sum_{k=0}^{n-1} \Delta\bigl(f_k(s)\bigr). \tag{8.4}
$$

结合 $\Delta$ 在 $[0,1)$ 上有界与 Cesàro 平均，式 (8.4) 左端关于 $s\in[0,1)$ 一致收敛于 $\sigma^2/2$。代入 $s=0$（注意到 $1-f_n(0)={\mathbb{P}}(Z_n>0)$）即得 Kolmogorov 速率 $\lim_{n\to\infty} n\,{\mathbb{P}}(Z_n>0) = 2/\sigma^2$。

进一步固定 $\lambda>0$ 并取 $s_n\coloneqq e^{-\lambda/n}$，则 $n(1-s_n)\to\lambda$，由 (8.4) 的一致收敛得 $\frac{1}{n(1-f_n(s_n))} \to \frac{1}{\lambda} + \frac{\sigma^2}{2}$。从而条件 Laplace 变换满足

$$
\begin{aligned}
\mathbb{E}\bigl[e^{-\lambda Z_n/n}\mid Z_n>0\bigr]
  &= 1 - \frac{n\bigl(1-f_n(s_n)\bigr)}{n\bigl(1-f_n(0)\bigr)} \\
  &\xrightarrow{n\to\infty} 1 - \frac{(\lambda^{-1}+\sigma^2/2)^{-1}}{2/\sigma^2}
   = \frac{1}{1+\frac{\sigma^2}{2}\lambda},
\end{aligned}
$$

右端恰为 $\mathrm{Exp}(2/\sigma^2)$ 的 Laplace 变换，由 Lévy 连续性定理证毕。 $\blacksquare$

> [!NOTE] 定义 8.6（Aldous 连续随机树（CRT）与超布朗运动概览）
> 1. **连续游程编码的实树与 CRT**：对连续函数 $g:[0,1]\to[0,\infty)$（$g(0)=g(1)=0$），定义伪度量 $d_g(s,t)\coloneqq g(s)+g(t)-2\inf_{u\in[s\wedge t,s\vee t]}g(u)$，商空间 $(\mathcal{T}_g,d_g)\coloneqq([0,1]/\{d_g=0\},d_g)$ 为紧测地实树。设 $T_k$ 为临界 Galton–Watson 树（$m=1, 0<\sigma^2<\infty$）条件于总节点数 $\#T_k=k$ 时的随机树，$C_k:[0,2(k-1)]\to[0,\infty)$ 为其深度优先轮廓函数。沿条件事件概率为正的 $k$ 令 $k\to\infty$，则 $\bigl(\frac{\sigma}{2\sqrt{k}} C_k(2(k-1)t)\bigr)_{t\in[0,1]} \xrightarrow{d} (\mathbf{e}_t)_{t\in[0,1]}$ 于 $C([0,1])$，其中 $\mathbf{e}$ 为标准布朗游程（第 3 章）。随机实树 $(\mathcal{T}_{2\mathbf{e}}, d_{2\mathbf{e}})$ 称为 **Aldous 连续随机树**（continuum random tree, CRT），其 Hausdorff 维数几乎必然为 $2$。
> 2. **Feller 扩散与超布朗运动**：同样设 $0<\sigma^2<\infty$。临界过程按宏观规模 $N$ 标度（$Z_0^{(N)}=\lfloor N x_0\rfloor$）得 $\bigl(N^{-1}Z_{\lfloor Nt\rfloor}^{(N)}\bigr)_{t\ge 0} \xrightarrow{d} X_t$，后者满足 **Feller 分枝扩散** $\mathrm{d} X_t = \sqrt{\sigma^2 X_t}\,\mathrm{d} B_t$（第 3 章 Yamada–Watanabe 路径唯一，有限时间吸收于 $0$）。若粒子同时在 ${\mathbb{R}}^d$ 中作独立布朗运动，标度经验测度收敛于测度值 Markov 过程 **Dawson–Watanabe 超布朗运动** $(\mu_t)_{t\ge 0}$，其对数 Laplace 泛函 $\mathbb{E}_{\mu_0}[e^{-\langle\mu_t,\varphi\rangle}] = e^{-\langle\mu_0,u(t,\cdot)\rangle}$ 满足半线性偏微分方程 $\partial_t u = \frac{1}{2}\Delta u - \frac{\sigma^2}{2} u^2$（$u(0,\cdot)=\varphi\ge 0$）。

## 8.2 Kingman 合并过程与可交换随机划分

> [!NOTE] 定义 8.7（Kingman $n$-合并与 $\infty$-合并过程）
> 记 $\mathcal{P}_n$（resp. $\mathcal{P}_\infty$）为 $[n]$（resp. ${\mathbb{N}}_{>0}$）的全体集合划分之集。
>
> 1. **Kingman $n$-合并过程**（Kingman $n$-coalescent）是 $\mathcal{P}_n$ 上的连续时间 Markov 链 $(\Pi^{(n)}(t))_{t\ge 0}$，初态为单点划分 $\{\{1\},\dots,\{n\}\}$，每对无序不同块独立以速率 $1$ 合并（无多重合并）。当块数为 $k\ge 2$ 时总跳率为 $\binom{k}{2}$，跳跃时均匀选取一对块合并，直至吸收于 $\{[n]\}$。
> 2. 对任意 $m>n$，$\Pi^{(m)}(t)$ 在 $[n]$ 上的限制仍具相同合并速率（射影相容性）。由 Kolmogorov 扩张定理，存在 $\mathcal{P}_\infty$ 上分布唯一的 Markov 过程 $(\Pi(t))_{t\ge 0}$ 使各有限限制均为 Kingman $n$-合并，称为 **Kingman 合并过程**（Kingman coalescent）。

> [!IMPORTANT] 命题 8.8（Moran 与 Wright–Fisher 模型的 Kingman 谱系极限）
> 在规模为 $N\ge n$ 的中性单倍体种群中追踪 $n$ 个样本的后向祖先划分过程 $\Pi_N^{(n)}$：
>
> 1. **Moran 模型**（连续时间）：每个个体独立以速率 $1$ 繁殖并均匀替换其余 $N-1$ 个个体之一。则 $\bigl(\Pi_N^{(n)}(\frac{N-1}{2}t)\bigr)_{t\ge 0}$ 在有限 $N$ 下即*精确*服从 Kingman $n$-合并过程。
> 2. **Wright–Fisher 模型**（离散世代）：每代 $N$ 个子代各自独立均匀选取上一代亲代。记 $\Pi_N^{(n)}(r)$ 为回溯 $r$ 代后的祖先划分，则当 $N\to\infty$ 时，$\bigl(\Pi_N^{(n)}(\lfloor Nt\rfloor)\bigr)_{t\ge 0}$ 在 $D([0,\infty),\mathcal{P}_n)$ 中弱收敛于 Kingman $n$-合并过程。

**证明.** (1) Moran 模型中两指定谱系 $u,v$ 合并当且仅当 $u$ 替换 $v$ 或 $v$ 替换 $u$，速率恰为 $\frac{2}{N-1}$，且连续时间无同时跳跃，乘以时间因子 $\frac{N-1}{2}$ 即得每对速率 $1$。

(2) Wright–Fisher 模型中 $k$ 条谱系回溯一代互不合并的概率为 $\prod_{j=1}^{k-1}(1-j/N) = 1 - \binom{k}{2}N^{-1} + O(N^{-2})$，指定一对合并而其余不合并的概率为 $N^{-1} + O(N^{-2})$，三体或双对同时合并概率均为 $O(N^{-2})$。记 Kingman $n$-合并生成元为 $Q$，则一步转移矩阵 $P_N = I + N^{-1}Q + O(N^{-2})$，在有限空间 $\mathcal{P}_n$ 上立得 $P_N^{\lfloor Nt\rfloor}\to e^{tQ}$，从而路径弱收敛。 $\blacksquare$

> [!IMPORTANT] 定理 8.9（“从无穷坠落”与 Watterson 树长公式）
> 设 $(\Pi(t))_{t\ge 0}$ 为 Kingman 合并过程，$N_t\coloneqq\#\Pi(t)$，$T_k\sim\mathrm{Exp}(\binom{k}{2})$（$k\ge 2$）为各块数独立停留时间。则：
>
> 1. **从无穷坠落**（Coming Down from Infinity, CDI）：几乎必然地对*一切* $t>0$ 均有 $N_t<\infty$，且最近共同祖先时间 $T_{\mathrm{MRCA}}\coloneqq\inf\{t>0:N_t=1\}=\sum_{k=2}^\infty T_k$ 满足
>
> $$
> \mathbb{E}[T_{\mathrm{MRCA}}] = \sum_{k=2}^\infty \binom{k}{2}^{-1} = 2 < \infty; \tag{8.5}
> $$
> 2. **总树长与 Watterson 估计**：Kingman $n$-合并树总枝长 $L_n\coloneqq\sum_{k=2}^n k T_k$ 满足
>
> $$
> \mathbb{E}[L_n] = 2\sum_{j=1}^{n-1}\frac{1}{j} = 2 H_{n-1}, \qquad
>     \operatorname{Var}(L_n) = 4\sum_{j=1}^{n-1}\frac{1}{j^2} \xrightarrow{n\to\infty} \frac{2\pi^2}{3}. \tag{8.6}
> $$
>
>   若中性突变以速率 $\theta/2$ 沿各枝按独立 Poisson 过程发生（无限位点模型），分离位点数 $S_n$ 对应的 Watterson 估计量 $\widehat{\theta}_W\coloneqq S_n / H_{n-1}$ 无偏且均方相合。

**证明.** (1) 对 $m\ge 1$，块数降至 $m$ 的停时 $S_m\coloneqq\sum_{k=m+1}^\infty T_k$ 满足裂项期望 $\mathbb{E}[S_m] = 2\sum_{k=m+1}^\infty(\frac{1}{k-1}-\frac{1}{k}) = \frac{2}{m}$。取 $m=1$ 得 (8.5)（方差详见习题 8.2）。对任意固定 $t>0$，由 Markov 不等式得 ${\mathbb{P}}(N_t=\infty) = \lim_{m\to\infty}{\mathbb{P}}(S_m>t) \le \lim_{m\to\infty}\frac{2}{mt} = 0$；结合 $t\mapsto N_t$ 单调性对有理数 $q\in{\mathbb{Q}}_{>0}$ 取可数交即证 ${\mathbb{P}}(\forall\, t>0,\, N_t<\infty)=1$。

(2) 由 $T_k$ 独立性及 $\mathbb{E}[T_k]=\frac{2}{k(k-1)}$、$\operatorname{Var}(T_k)=\frac{4}{k^2(k-1)^2}$，立即算出 $\mathbb{E}[L_n]=\sum_{k=2}^n\frac{2}{k-1}=2 H_{n-1}$ 与 $\operatorname{Var}(L_n)=4\sum_{j=1}^{n-1} j^{-2}\to\frac{2\pi^2}{3}$。给定 $L_n$ 后 $S_n\mid L_n\sim\mathrm{Poisson}(\frac{\theta}{2}L_n)$，故 $\mathbb{E}[\widehat{\theta}_W]=\theta$，且由全方差公式得

$$
\operatorname{Var}(\widehat{\theta}_W)
  = \frac{\theta H_{n-1} + \frac{\theta^2}{4}\operatorname{Var}(L_n)}{H_{n-1}^2}
  = \frac{\theta}{H_{n-1}} + \frac{\theta^2\sum_{j=1}^{n-1} j^{-2}}{H_{n-1}^2}
  = O\!\left(\frac{1}{\ln n}\right)\to 0.
$$ $\blacksquare$

> [!IMPORTANT] 定理 8.10（Ewens 抽样公式、中国餐馆过程与 Poisson–Dirichlet 分布）
> 在 Kingman $n$-合并谱系上以每枝速率 $\theta/2>0$ 叠加无限等位基因中性突变（每次突变产生全新基因型），按基因型诱导 $[n]$ 上随机可交换划分 $\Pi_\theta^{(n)}$。则：
>
> 1. **中国餐馆过程**（$\mathrm{CRP}(\theta)$）：$\Pi_\theta^{(n)}$ 可逐次加入 $1,\dots,n$ 递归生成——第 $1$ 个元素自成一桌；给定前 $k-1$ 个元素形成规模 $n_1,\dots,n_r$ 的 $r$ 桌，第 $k$ 个元素以概率 $\frac{n_j}{\theta+k-1}$ 加入第 $j$ 桌，以概率 $\frac{\theta}{\theta+k-1}$ 新开一桌。其可交换划分概率函数（EPPF）为
>
> $$
> p(n_1,\dots,n_r) = \frac{\theta^r}{\theta_{(n)}}\prod_{i=1}^r (n_i-1)!,
>     \qquad \theta_{(n)}\coloneqq\prod_{j=0}^{n-1}(\theta+j). \tag{8.7}
> $$
> 2. **Ewens 抽样公式**（ESF）：记 $A_j$ 为恰含 $j$ 个个体的等位基因类数。对任意满足 $\sum_{j=1}^n j a_j=n$ 的 $(a_1,\dots,a_n)\in{\mathbb{N}}^n$，
>
> $$
> {\mathbb{P}}(A_1=a_1,\dots,A_n=a_n)
>     = \frac{n!}{\theta_{(n)}}\prod_{j=1}^n \left(\frac{\theta}{j}\right)^{a_j}\frac{1}{a_j!}. \tag{8.8}
> $$
>
>   总基因型数 $K_n\coloneqq\sum_{j=1}^n A_j \stackrel{d}{=} \sum_{i=1}^n \mathrm{Bernoulli}\bigl(\frac{\theta}{\theta+i-1}\bigr)$（独立和），故 $\mathbb{E}[K_n]\sim\theta\ln n$。
> 3. **Poisson–Dirichlet 分布与第 18 章接口**：延拓至 ${\mathbb{N}}_{>0}$ 后，由 Kingman 漆盒表示定理，各块渐近相对频率降序排列 $(P_1\ge P_2\ge\cdots)$ 服从 **Poisson–Dirichlet 分布** $\mathrm{PD}(\theta)$，恰为断棍分布 $\mathrm{GEM}(\theta)$（$W_k\coloneqq V_k\prod_{i=1}^{k-1}(1-V_i)$，$V_i\stackrel{\text{i.i.d.}}{\sim}\mathrm{Beta}(1,\theta)$）的排序，当 $G_0$ 无原子时直接给出第 18 章 Dirichlet 过程 $\mathrm{DP}(\theta,G_0)$ 的原子权重。

**证明.** (1) 对样本数 $n$ 归纳，$n=1$ 时显然。固定一个划分，记式 (8.7) 右端为 $p$。沿谱系向后追溯，首次事件只能是某个单元素块发生突变，或同一块中的两条谱系合并。总速率为 $n(\theta+n-1)/2$。指定一个单元素块，其突变概率为 $\theta/[n(\theta+n-1)]$，删去该块后由归纳假设，余下划分的概率为 $p(\theta+n-1)/\theta$，故贡献 $p/n$。对大小 $n_j\ge2$ 的块，块内首次合并的概率为 $2\binom{n_j}{2}/[n(\theta+n-1)]$，合并后所需划分的概率为 $p(\theta+n-1)/(n_j-1)$，故贡献 $n_jp/n$。相加恰得 $p$。取相邻样本数的划分概率之比，即得新样本开新桌的概率 $\theta/(\theta+n)$ 与加入第 $j$ 桌的概率 $n_j/(\theta+n)$。

(2) $[n]$ 上具块大小分布 $(a_1,\dots,a_n)$ 的划分共有 $\frac{n!}{\prod_{j=1}^n (j!)^{a_j}a_j!}$ 个，乘以式 (8.7) 并约去 $\frac{(j-1)!}{j!}=\frac{1}{j}$ 即得 (8.8)；$K_n$ 的独立 Bernoulli 分解由每步新开一桌事件独立直接成立。(3) 式 (8.7) 保证可交换性，首桌频率 $\mathrm{Beta}(1,\theta)$ 的自相似剩余性质直接导出 $\mathrm{GEM}(\theta)$ 与 $\mathrm{PD}(\theta)$。 $\blacksquare$

> **注 8.11（$\Lambda$-合并过程与从无穷坠落相变）**：
给定 $[0,1]$ 上有限测度 $\Lambda$，**$\Lambda$-合并过程**（$\Lambda$-coalescent）允许在有 $b$ 块时任意指定 $k$ 块（$2\le k\le b$）以速率 $\lambda_{b,k}\coloneqq\int_{[0,1]} x^{k-2}(1-x)^{b-k}\,\Lambda(\mathrm{d} x)$ 同时合并。$\Lambda=\delta_0$ 退化为 Kingman 合并；$\Lambda=\mathrm{Beta}(2-\alpha,\alpha)$（$0<\alpha<2$）给出 Beta-合并。记 $\gamma_b\coloneqq\sum_{k=2}^b(k-1)\binom{b}{k}\lambda_{b,k}$，则 $\Lambda$-合并满足 CDI 当且仅当 $\sum_{b=2}^\infty\gamma_b^{-1}<\infty$：Beta-合并仅在 $\alpha\in(1,2)$ 时具 CDI，而 $\alpha=1$（$\Lambda=\mathrm{Unif}[0,1]$）即 **Bolthausen–Sznitman 合并过程**（不具 CDI，与第 14 章自旋玻璃 Ruelle 概率级联对偶）。

## 8.3 Markov 链混合时间、耦合与 Cutoff 截断现象

设有限状态空间 $\mathcal{X}$ 上不可约非周期 Markov 链 $(P,\pi)$ 的**全变差距离**为 $\|\mu-\nu\|_{\mathrm{TV}}\coloneqq\sup_{A\subseteq\mathcal{X}}|\mu(A)-\nu(A)| = \frac{1}{2}\sum_x|\mu(x)-\nu(x)|$，记 $d(t)\coloneqq\max_{x\in\mathcal{X}}\|P^t(x,\cdot)-\pi\|_{\mathrm{TV}}$、**混合时间** $t_{\mathrm{mix}}(\varepsilon)\coloneqq\min\{t\ge 0:d(t)\le\varepsilon\}$ 及 $t_{\mathrm{mix}}\coloneqq t_{\mathrm{mix}}(1/4)$（衔接卷十第 15 章）。称 $(\mathcal{F}_t)$-停时 $\tau$ 为从 $x$ 出发的**强平稳时**（strong stationary time, SST），若对一切 $t,y$ 有 ${\mathbb{P}}_x(\tau=t,\,X_\tau=y)={\mathbb{P}}_x(\tau=t)\pi(y)$（即 $X_\tau\sim\pi$ 且 $X_\tau\perp\tau$）；记**分离距离** $s_x(t)\coloneqq\max_{y\in\mathcal{X}}\bigl(1 - P^t(x,y)/\pi(y)\bigr)$。

> [!IMPORTANT] 命题 8.12（耦合引理与强平稳时混合界）
> 1. **耦合引理**：对任意分布 $\mu,\nu$，
>
> $$
> \|\mu-\nu\|_{\mathrm{TV}} = \inf\bigl\{{\mathbb{P}}(X\neq Y) : (X,Y)\text{ 耦合 }(\mu,\nu)\bigr\}, \tag{8.9}
> $$
>
>   且下确界由极大耦合达到。若 Markov 耦合 $(X_t,Y_t)$ 相遇后保持重合且 $\tau_c\coloneqq\inf\{t:X_t=Y_t\}$，则 $d(t)\le\max_{x,y}{\mathbb{P}}_{x,y}(\tau_c>t)$。
> 2. **强平稳时界**：若 $\tau$ 为从 $x$ 出发的强平稳时，则对一切 $t\ge 0$，
>
> $$
> \|P^t(x,\cdot)-\pi\|_{\mathrm{TV}} \le s_x(t) \le {\mathbb{P}}_x(\tau > t). \tag{8.10}
> $$

**证明.** (1) 对任意耦合与 $A\subseteq\mathcal{X}$，$\mu(A)-\nu(A)\le{\mathbb{P}}(X\in A,Y\notin A)\le{\mathbb{P}}(X\neq Y)$，取上确界得“$\le$”。令 $p\coloneqq\sum_z\min(\mu(z),\nu(z))=1-\|\mu-\nu\|_{\mathrm{TV}}$：以概率 $p$ 按 $\min(\mu,\nu)/p$ 抽公共值 $X=Y$，以概率 $1-p$ 独立按余量 $\frac{(\mu-\nu)_+}{1-p}$ 与 $\frac{(\nu-\mu)_+}{1-p}$ 抽 $X,Y$，恰实现 ${\mathbb{P}}(X\neq Y)=\|\mu-\nu\|_{\mathrm{TV}}$。由凸性得 $d(t)\le\max_{x,y}{\mathbb{P}}_{x,y}(\tau_c>t)$。

(2) 由强 Markov 性与 $\pi P^{t-s}=\pi$，

$$
{\mathbb{P}}_x(\tau\le t,X_t=y)
  = \sum_{s=0}^t\sum_z {\mathbb{P}}_x(\tau=s)\pi(z)P^{t-s}(z,y)
  = {\mathbb{P}}_x(\tau\le t)\pi(y).
$$

于是 $1 - P^t(x,y)/\pi(y) \le 1 - {\mathbb{P}}_x(\tau\le t,X_t=y)/\pi(y) = {\mathbb{P}}_x(\tau>t)$，取最大得 $s_x(t)\le{\mathbb{P}}_x(\tau>t)$；又 $\|P^t(x,\cdot)-\pi\|_{\mathrm{TV}} = \sum_{P^t(x,y)<\pi(y)}\pi(y)(1-P^t(x,y)/\pi(y))\le s_x(t)$。 $\blacksquare$

#### 例 8.13（顶牌随机插入洗牌与强平稳时）

在 $S_n$ 上每步取顶牌等概率插入 $n$ 个空位之一（平稳分布均匀）。记原底牌首次升至牌顶后的*下一步*为 $\tau_{\mathrm{top}}$。对时间归纳可知：当原底牌下方有 $k$ 张牌时，其全部 $k!$ 种相对顺序等概率出现（因插入下方时等概率落入 $k+1$ 个空位，保持均匀性）。原底牌登顶后经最后一步随机插入全部 $n$ 个空位之一，整副牌精确均匀且独立于耗时 $\tau_{\mathrm{top}}$，故 $\tau_{\mathrm{top}}$ 为强平稳时，由此推出 $t_{\mathrm{mix}}(\varepsilon)\le\lceil n\ln n + n\ln(1/\varepsilon)\rceil$（见习题 8.4）。

> [!IMPORTANT] 定理 8.14（Bubley–Dyer 路径耦合定理）
> 设 $\mathcal{X}$ 赋予连通图 $G=(\mathcal{X},E_0)$，边长 $\ell(x,y)\ge 1$ 诱导最短路径度量 $\rho$，并定义 Kantorovich 传输度量 $W_\rho(\mu,\nu)\coloneqq\inf_{(X,Y)}\mathbb{E}[\rho(X,Y)]$。若存在 $\alpha>0$ 使每条边 $\{x,y\}\in E_0$ 均有 $P(x,\cdot)$ 与 $P(y,\cdot)$ 的一步耦合 $(X_1,Y_1)$ 满足
>
> $$
> \mathbb{E}\bigl[\rho(X_1,Y_1)\bigr] \le e^{-\alpha}\rho(x,y), \tag{8.11}
> $$
>
> 则对一切 $\mu,\nu$ 成立 $W_\rho(\mu P,\nu P)\le e^{-\alpha}W_\rho(\mu,\nu)$。从而 $P$ 具唯一平稳分布 $\pi$，且
>
> $$
> d(t) \le e^{-\alpha t}\operatorname{diam}_\rho(\mathcal{X}), \qquad
>   t_{\mathrm{mix}}(\varepsilon) \le \left\lceil\frac{\ln\bigl(\operatorname{diam}_\rho(\mathcal{X})/\varepsilon\bigr)}{\alpha}\right\rceil. \tag{8.12}
> $$

**证明.** 对任意 $x,y\in\mathcal{X}$，取最短路径 $x=x_0,x_1,\dots,x_r=y$。由 $W_\rho$ 三角不等式与 (8.11)，

$$
W_\rho\bigl(P(x,\cdot),P(y,\cdot)\bigr)
  \le \sum_{i=1}^r W_\rho\bigl(P(x_{i-1},\cdot),P(x_i,\cdot)\bigr)
  \le e^{-\alpha}\sum_{i=1}^r \ell(x_{i-1},x_i)
  = e^{-\alpha}\rho(x,y).
$$

对每对 $(x,y)$ 取达到此界的耦合 $\theta_{x,y}$，与 $(\mu,\nu)$ 的 $W_\rho$-最优耦合 $\eta$ 混合得 $\theta\coloneqq\sum_{x,y}\eta(x,y)\theta_{x,y}$，其边缘为 $(\mu P,\nu P)$ 且 $W_\rho(\mu P,\nu P)\le\sum_{x,y}\eta(x,y)e^{-\alpha}\rho(x,y)=e^{-\alpha}W_\rho(\mu,\nu)$。迭代 $t$ 次取 $\mu=\delta_x,\nu=\pi$，并由 $\ell\ge 1\implies\|\mu-\nu\|_{\mathrm{TV}}\le W_\rho(\mu,\nu)$ 立得 $d(t)\le e^{-\alpha t}\operatorname{diam}_\rho(\mathcal{X})$ 与 (8.12)。 $\blacksquare$

> **注 8.15（路径耦合与图 $q$-着色 Glauber 动力学）**：
对 $n$ 顶点、最大度 $\Delta$ 的图 $G=(V,E)$，将正常 $q$-着色 Glauber 动力学延拓至全空间 $\mathcal{X}=\{1,\dots,q\}^V$（每次均匀选顶点 $w$ 从邻点未用色集 $A_w(x)$ 中均匀重染）。当 $q>2\Delta$ 时，在 Hamming 图上仅对单点不同的构型对验证局部收缩因子 $1-\frac{q-2\Delta}{n(q-\Delta)}$，由定理 8.14 即得 $t_{\mathrm{mix}}(\varepsilon)\le\bigl\lceil\frac{q-\Delta}{q-2\Delta}n\ln(n/\varepsilon)\bigr\rceil = O(n\ln n)$（完整构造见习题 8.3）。

> [!IMPORTANT] 命题 8.16（谱隙松弛时间、$\ell^2$ 谱界与对数 Sobolev 常数）
> 设可逆链 $(P,\pi)$ 不可约非周期，特征值为 $1=\lambda_1>\lambda_2\ge\cdots\ge\lambda_{|\mathcal{X}|}>-1$，$\ell^2(\pi)$-标准正交特征基为 $\{f_j\}$（$f_1\equiv 1$）。记绝对谱隙 $\gamma_\star\coloneqq 1-\max_{j\ge 2}|\lambda_j|$，谱隙 $\gamma\coloneqq 1-\lambda_2$，**松弛时间** $t_{\mathrm{rel}}\coloneqq 1/\gamma_\star$，Dirichlet 型 $\mathcal{E}(f,f)\coloneqq\frac{1}{2}\sum_{x,y}\pi(x)P(x,y)(f(x)-f(y))^2$。则：
>
> 1. **$\ell^2$ 谱界**：$4\|P^t(x,\cdot)-\pi\|_{\mathrm{TV}}^2 \le \|P^t(x,\cdot)/\pi-1\|_{2,\pi}^2 = \sum_{j=2}^{|\mathcal{X}|} f_j(x)^2\lambda_j^{2t}$（顶点传递链简化为 $\sum_{j=2}^{|\mathcal{X}|}\lambda_j^{2t}$）；
> 2. **松弛时间双侧界**：记 $\pi_{\min}\coloneqq\min_x\pi(x)$，则对任意 $\varepsilon\in(0,1/2]$，
>
> $$
> (t_{\mathrm{rel}}-1)\ln\frac{1}{2\varepsilon}
>     \le t_{\mathrm{mix}}(\varepsilon)
>     \le \left\lceil t_{\mathrm{rel}}\left(\frac{1}{2}\ln\frac{1}{\pi_{\min}}+\ln\frac{1}{2\varepsilon}\right)\right\rceil; \tag{8.13}
> $$
> 3. **对数 Sobolev 常数**（衔接卷十第 15 章）：记 $\mathrm{Ent}_\pi(g)\coloneqq\mathbb{E}_\pi[g\ln g]-\mathbb{E}_\pi[g]\ln\mathbb{E}_\pi[g]$ 与 $\alpha_{\mathrm{LS}}\coloneqq\inf_{\mathrm{Ent}_\pi(f^2)>0}\mathcal{E}(f,f)/\mathrm{Ent}_\pi(f^2)$，则 $\alpha_{\mathrm{LS}}\le\gamma/2$；在连续时间 $P_t=e^{t(P-I)}$ 下，超压缩性给出 $t_{\mathrm{mix}}(\varepsilon)=O\bigl(\alpha_{\mathrm{LS}}^{-1}(\ln\ln\pi_{\min}^{-1}+\ln\varepsilon^{-1})\bigr)$，将 $\ln\pi_{\min}^{-1}$ 指数缩减为 $\ln\ln\pi_{\min}^{-1}$。

**证明.** (1) 可逆展开 $P^t(x,y)/\pi(y)-1 = \sum_{j\ge 2}\lambda_j^t f_j(x)f_j(y)$ 结合 Cauchy–Schwarz 与 Parseval 恒等式立得；顶点传递时对 $x\sim\pi$ 求平均并利用 $\|f_j\|_{2,\pi}=1$ 消去 $f_j(x)^2$。

(2) 由 $\sum_{j=1}^{|\mathcal{X}|}f_j(x)^2=\pi(x)^{-1}$，(1) 给出 $4d(t)^2\le\pi_{\min}^{-1}e^{-2\gamma_\star t}$，即得上界。下界：取 $Pf=\lambda f$（$|\lambda|=1-\gamma_\star>0$），因 $\mathbb{E}_\pi[f]=0$，在 $|f(x)|=\|f\|_\infty$ 处有 $|\lambda|^t\|f\|_\infty = |P^t f(x)|\le 2\|f\|_\infty d(t)$，故 $|\lambda|^{t_{\mathrm{mix}}(\varepsilon)}\le 2\varepsilon$，结合 $\ln(1/|\lambda|)\le\frac{1}{|\lambda|}-1=\frac{1}{t_{\mathrm{rel}}-1}$ 即证。

(3) 令 $f=1+\delta h$（$\mathbb{E}_\pi[h]=0$，$\delta\to 0$），Taylor 展开得 $\mathrm{Ent}_\pi(f^2)=2\delta^2\operatorname{Var}_\pi(h)+O(\delta^3)$ 与 $\mathcal{E}(f,f)=\delta^2\mathcal{E}(h,h)$，取 $\delta\to 0$ 及下确界即证 $\alpha_{\mathrm{LS}}\le\gamma/2$。 $\blacksquare$

以下设 $t_{\mathrm{mix}}^{(n)}\to\infty$，离散时间取整。称一族链 $(P_n,\pi_n)$ 在 $t_n$ 处以窗宽 $w_n=o(t_n)$ 呈现 **Cutoff 截断现象**（cutoff phenomenon），若

$$
\lim_{\alpha\to-\infty}\liminf_{n\to\infty} d_n(t_n+\alpha w_n)=1,
  \qquad
  \lim_{\alpha\to+\infty}\limsup_{n\to\infty} d_n(t_n+\alpha w_n)=0, \tag{8.14}
$$

存在这样的截断时刻和窗宽等价于对任意 $\varepsilon\in(0,1)$ 有 $t_{\mathrm{mix}}^{(n)}(\varepsilon)/t_{\mathrm{mix}}^{(n)}(1-\varepsilon)\to 1$。由 (8.13) 的下界立得可逆链存在截断的**必要乘积条件**：

$$
\text{存在 Cutoff} \implies \lim_{n\to\infty}\frac{t_{\mathrm{mix}}^{(n)}}{t_{\mathrm{rel}}^{(n)}-1}=\infty
  \quad\bigl(\text{当 }t_{\mathrm{mix}}^{(n)}\to\infty\text{ 时等价于 }\gamma_\star^{(n)} t_{\mathrm{mix}}^{(n)}\to\infty\bigr). \tag{8.15}
$$

事实上若沿子列有 $(t_{\mathrm{rel}}^{(n)}-1)/t_{\mathrm{mix}}^{(n)}\ge c_0>0$，则 $t_{\mathrm{mix}}^{(n)}(\varepsilon)/t_{\mathrm{mix}}^{(n)}\ge c_0\ln(1/(2\varepsilon))\to\infty$（$\varepsilon\to 0$），与截断矛盾。

#### 例 8.17（无截断对照：环图 ${\mathbb{Z}}_n$ 懒惰游走）

在 ${\mathbb{Z}}_n$ 上懒惰游走的特征值为 $\frac{1}{2}+\frac{1}{2}\cos(2\pi j/n)$，故 $t_{\mathrm{rel}}^{(n)}\asymp n^2$，而反射耦合亦给出 $t_{\mathrm{mix}}^{(n)}\asymp n^2$。因 $t_{\mathrm{mix}}^{(n)}/t_{\mathrm{rel}}^{(n)}=O(1)$ 违背 (8.15)，环图游走无 Cutoff，按尺度 $t/n^2$ 平滑衰减。

> [!WARNING] 乘积条件仅是 Cutoff 的必要条件而非充分条件
> 不可将 (8.15) 误作充要条件。任取具 Cutoff 的可逆链 $P_n$（如超立方体游走），令 $L_n\coloneqq\sqrt{t_{\mathrm{rel}}^{(n)}t_{\mathrm{mix}}^{(n)}}$，构造带罕见重置的链 $\widetilde{P}_n\coloneqq(1-L_n^{-1})P_n+L_n^{-1}\Pi_n$（$\Pi_n(x,y)=\pi_n(y)$）。由首次重置几何时可得精确式 $\widetilde{d}_n(t)=(1-L_n^{-1})^t d_n(t)$。因 $L_n=o(t_{\mathrm{mix}}^{(n)})$ 故 $d_n(\lfloor\beta L_n\rfloor)\to 1$，从而 $\widetilde{d}_n(\lfloor\beta L_n\rfloor)\to e^{-\beta}$，新链在尺度 $L_n$ 上平稳指数衰减而*无*截断；但非平凡特征值仅缩放 $(1-L_n^{-1})$，故 $\widetilde{t}_{\mathrm{rel}}^{(n)}\sim t_{\mathrm{rel}}^{(n)}=o(L_n)$，乘积条件 $\widetilde{t}_{\mathrm{mix}}^{(n)}/\widetilde{t}_{\mathrm{rel}}^{(n)}\to\infty$ 依然成立。

> [!IMPORTANT] 定理 8.18（超立方体 $Q_n$ 随机游走的截断定理）
> 在 $Q_n\coloneqq\{0,1\}^n$ 上设 $K$ 为每步均匀翻转一坐标的转移核，$\pi\equiv 2^{-n}$。
>
> 1. $K$ 的 $\ell^2(\pi)$-标准正交特征基为 Fourier 特征标 $\chi_S(x)\coloneqq(-1)^{\sum_{i\in S}x_i}$（$S\subseteq[n]$），特征值 $1-2|S|/n$；懒惰核 $P_\alpha\coloneqq\alpha I+(1-\alpha)K$ 的特征值为 $\lambda_S(\alpha)=1-\frac{2(1-\alpha)|S|}{n}$。
> 2. **连续时间与极小停留游走（$\frac{1}{4}n\ln n$ 截断）**：连续时间速率-$1$ 游走 $P_t\coloneqq e^{t(K-I)}$（特征值 $e^{-2|S|t/n}$）及极小停留链 $P_{1/(n+1)}$ 均在 $t_n=\frac{1}{4}n\ln n$ 处以窗宽 $n$ 呈现 Cutoff；特别对连续时间游走 $P_t$ 与一切 $c>0$（下界要求 $c\le\frac{1}{4}\ln n$），
>
> $$
> d_n\!\left(\tfrac{1}{4}n\ln n+cn\right) \le \frac{1}{2}\sqrt{\exp(e^{-4c})-1},
>     \quad
>     d_n\!\left(\tfrac{1}{4}n\ln n-cn\right) \ge 1 - 8 e^{-4c}.
> $$
> 3. **半懒惰离散游走（$\frac{1}{2}n\ln n$ 截断）**：取 $\alpha=1/2$（每步均匀选坐标并以公平硬币刷新），特征值 $\lambda_S=1-|S|/n$，翻转率减半，Cutoff 精确位于 $t_n=\frac{1}{2}n\ln n$（窗宽 $O(n)$）。

**证明.** (1) 记 $x^{\oplus i}$ 为翻转第 $i$ 位后的顶点，则 $(K\chi_S)(x) = \frac{1}{n}\sum_{i=1}^n\chi_S(x^{\oplus i}) = (1-2|S|/n)\chi_S(x)$，且 $\langle\chi_S,\chi_T\rangle_\pi=\delta_{S,T}$，立得特征分解。

(2) 完整证明 $P_t=e^{t(K-I)}$（$P_{1/(n+1)}$ 类似，其负特征值尾段贡献 $O(1/n)$）。*上界*：由顶点传递性与命题 8.16(1)，在 $t=\frac{1}{4}n\ln n+cn$ 处，

$$
4 d_n(t)^2
  \le \sum_{k=1}^n\binom{n}{k}e^{-4kt/n}
  = \left(1+\frac{e^{-4c}}{n}\right)^n - 1
  \le \exp(e^{-4c}) - 1.
$$

*下界*：从全 $1$ 态 $\mathbf{1}$ 出发，各坐标独立以速率 $1/n$ 翻转，时刻 $t$ 仍为 $1$ 的概率为 $p_t\coloneqq\frac{1+e^{-2t/n}}{2}$，故 Hamming 权重 $W(X_t)\sim\mathrm{Bin}(n,p_t)$ 满足 $\mu_t\coloneqq\mathbb{E}_{\mathbf{1}}[W(X_t)]=\frac{n}{2}(1+e^{-2t/n})$ 与 $\operatorname{Var}_{\mathbf{1}}(W(X_t))\le n/4$，而平稳下 $W\sim\mathrm{Bin}(n,1/2)$ 具方差 $n/4$。取 $t=\frac{1}{4}n\ln n-cn$（$\mu_t-\frac{n}{2}=\frac{1}{2}e^{2c}\sqrt{n}$）与测试集 $A\coloneqq\{W(x)>\frac{n}{2}+\frac{1}{4}e^{2c}\sqrt{n}\}$，对两端应用 Chebyshev 不等式均得尾界 $\frac{n/4}{\frac{1}{16}e^{4c}n}=4e^{-4c}$，故 $d_n(t)\ge{\mathbb{P}}_{\mathbf{1}}(X_t\in A)-\pi(A)\ge 1-8e^{-4c}$。(3) 的完整离散证明见习题 8.5。 $\blacksquare$

最后证明 **Gilbert–Shannon–Reeds（GSR）鸽尾洗牌**（riffle shuffle）的精确分布与 $\frac{3}{2}\log_2 n$ 截断：一次 GSR 洗牌按 $\mathrm{Bin}(n,1/2)$ 切为两叠，再按两叠当前余牌比例交替落下。记 $\sigma\in S_n$ 的上升序列数（编号连续、在牌堆中依序出现的极大子序列数，位置不必相邻）为 $r(\sigma)$，它等于 $\sigma^{-1}$ 的下降数 $\mathrm{des}(\sigma^{-1})\coloneqq\#\{j:\sigma^{-1}(j)>\sigma^{-1}(j+1)\}$ 加 $1$；具 $r-1$ 个下降的置换个数即 **Eulerian 数** $A(n,r)$（递推 $A(n,r)=r A(n-1,r)+(n-r+1)A(n-1,r-1)$，$A(1,1)=1$）。

> [!IMPORTANT] 定理 8.19（Bayer–Diaconis 鸽尾洗牌精确分布与 $\frac{3}{2}\log_2 n$ 截断）
> 记 $Q_a$ 为 $S_n$ 上的 $a$-重鸽尾洗牌（$k$ 次独立 GSR 洗牌卷积为 $Q_{2^k}$），$U_{S_n}$ 为均匀分布。则：
>
> 1. **精确分布与全变差公式**：对每个 $\sigma\in S_n$，
>
> $$
> Q_a(\sigma) = \frac{\binom{a+n-r(\sigma)}{n}}{a^n},
>     \quad
>     d_{\mathrm{GSR}}^{(n)}(k)
>     = \frac{1}{2}\sum_{r=1}^n A(n,r)\left|\frac{\binom{2^k+n-r}{n}}{2^{kn}} - \frac{1}{n!}\right|. \tag{8.16}
> $$
> 2. **$\frac{3}{2}\log_2 n$ 截断与极限轮廓**：令正整数 $a_n\sim c n^{3/2}$，其中 $c>0$，则
>
> $$
> \|Q_{a_n}-U_{S_n}\|_{\mathrm{TV}}
>     \xrightarrow{n\to\infty} 1 - 2\Phi\!\left(-\frac{1}{4\sqrt{3}\,c}\right)
>     = \operatorname{erf}\!\left(\frac{1}{4\sqrt{6}\,c}\right). \tag{8.17}
> $$
>
>   对于整数次洗牌 $k$，该极限适用于 $2^k/n^{3/2}\to c$ 的子列。由轮廓在 $c\downarrow0$ 和 $c\to\infty$ 时分别趋于 $1$ 和 $0$，可知 GSR 洗牌在 $\frac{3}{2}\log_2 n$ 处呈常数窗宽 $O(1)$ 的 Cutoff（对 $n=52$ 张牌，$\frac{3}{2}\log_2 52\approx 8.55$，全变差距离在第 $6,7,8$ 次洗牌附近由 $0.614$ 骤降至 $0.334$ 与 $0.167$）。

**证明.** (1) $Q_2$ 的时间反转（逆洗牌）给每张牌独立赋等概率比特 $0/1$ 并稳定排序，故 $k$ 次逆洗牌等价于给每张牌独立赋 $\{0,\dots,a-1\}$（$a=2^k$）均匀标签后稳定升序排列得 $\pi=\sigma^{-1}$。标签 $(d_{\pi_1},\dots,d_{\pi_n})$ 生成 $\pi$（具 $r-1$ 个下降）当且仅当 $0\le d_{\pi_1}\le\cdots\le d_{\pi_n}\le a-1$ 且全部 $r-1$ 个下降位处取严格不等号。在每个强制严格不等号后将后续各项递减 $1$，即与无约束非降序列 $0\le z_1\le\cdots\le z_n\le a-r$ 一一对应，共有 $\binom{a+n-r}{n}$ 种，除以 $a^n$ 并按 $r$ 合并即得 (8.16)。

(2) 取 $a=a_n$，对 $\Pi\sim U_{S_n}$ 记 $R\coloneqq\mathrm{des}(\Pi)+1$ 与似然比 $L_n\coloneqq\frac{n!}{a^n}\binom{a+n-R}{n}=\prod_{j=0}^{n-1}(1+\frac{n-R-j}{a})$，则 $\|Q_{a_n}-U_{S_n}\|_{\mathrm{TV}}=\frac{1}{2}\mathbb{E}|L_n-1|$。由 Eulerian 分布与 Irwin–Hall 和等价性，$R-1\stackrel{d}{=}\lfloor\sum_{i=1}^n U_i\rfloor$（$U_i\stackrel{\text{i.i.d.}}{\sim}\mathrm{Unif}(0,1)$），故由中心极限定理，$Z_n\coloneqq\frac{R-(n+1)/2}{\sqrt{n/12}}\xrightarrow{d}Z\sim\mathcal{N}(0,1)$。利用 $a\sim cn^{3/2}$ 对 $\ln L_n$ 作二阶展开：

$$
\begin{aligned}
\ln L_n
  &= \sum_{j=0}^{n-1}\left[\frac{n-R-j}{a} - \frac{(n-R-j)^2}{2a^2} + O\!\left(\frac{n^3}{a^3}\right)\right] \\
  &= \frac{n(\frac{n+1}{2}-R)}{cn^{3/2}}
     - \frac{1}{2c^2 n^3}\sum_{j=0}^{n-1}\left(\frac{n}{2}-j\right)^2 + o_{{\mathbb{P}}}(1) \\
  &= -\sigma_c Z_n - \frac{1}{2}\sigma_c^2 + o_{{\mathbb{P}}}(1),
  \qquad \sigma_c \coloneqq \frac{1}{2\sqrt{3}\,c}.
\end{aligned}
$$

故 $L_n\xrightarrow{d} L\coloneqq\exp(-\sigma_c Z-\frac{1}{2}\sigma_c^2)$。由于 $L_n\ge 0$ 且 $\mathbb{E}[L_n]=1=\mathbb{E}[L]$，可在 $[0,\infty)$ 上使用有界连续函数 $x\mapsto(1-x)_+$，得 $\frac12\mathbb{E}|L_n-1|=\mathbb{E}[(1-L_n)_+]\to\mathbb{E}[(1-L)_+]=1-2\Phi(-\sigma_c/2)$，式 (8.17) 得证。 $\blacksquare$

## 8.4 数值实验：Kingman 谱系树长、超立方体与鸽尾洗牌截断

以下纯 Python 程序（NumPy 与标准库，固定种子）完成三项数值验证：(1) 模拟 $2000$ 棵 Kingman $n=500$ 合并树，核对 MRCA 均值 $2(1-1/n)$、总树长 $2H_{n-1}$ 及中性突变率 $\theta=5.0$ 的 Watterson 估计；(2) 利用 Hamming 权重可集总性精确计算 $Q_n$（$n=10,20,40$）半懒惰游走在统一标度 $t/t_{\mathrm{cut}}\in\{0.5,0.8,1.0,1.3,1.6\}$（$t_{\mathrm{cut}}=\frac{1}{2}n\ln n$）下的全变差阶跃曲线；(3) 用精确整数 Eulerian 数与有理数算术计算 $52$ 张牌 GSR 洗牌在 $k=5,\dots,9$ 步的精确全变差距离。

### Kingman 树长、超立方体与鸽尾洗牌精确截断曲线

```python
import math
from fractions import Fraction
import numpy as np

rng = np.random.default_rng(8)

# 1. Kingman $n=500$ 合并谱系与 Watterson 估计
n_k, trials, theta = 500, 2000, 5.0
k_arr = np.arange(2, n_k + 1, dtype=float)
T = rng.exponential(2.0 / (k_arr * (k_arr - 1.0)),
                    size=(trials, n_k - 1))
mrca = T.sum(axis=1)
tree_len = (T * k_arr).sum(axis=1)
h_nm1 = float(np.sum(1.0 / np.arange(1, n_k)))
exp_mrca, exp_len = 2.0 * (1.0 - 1.0 / n_k), 2.0 * h_nm1
th_hat = rng.poisson(0.5 * theta * tree_len) / h_nm1
assert abs(mrca.mean() - exp_mrca) < 0.08
assert abs(tree_len.mean() - exp_len) < 0.25
assert abs(th_hat.mean() - theta) < 0.15
print(f"Kingman n={n_k}: MRCA={mrca.mean():.3f} "
      f"(th={exp_mrca:.3f})")
print(f"  L={tree_len.mean():.3f} (th={exp_len:.3f}) "
      f"theta={th_hat.mean():.3f}")

# 2. 超立方体 $Q_n$ ($n=10, 20, 40$) 精确全变差曲线
def hypercube_tv(n, t_list):
    P = np.zeros((n + 1, n + 1))
    for w in range(n + 1):
        P[w, w] = 0.5
        if w > 0:
            P[w, w - 1] = 0.5 * w / n
        if w < n:
            P[w, w + 1] = 0.5 * (n - w) / n
    pi = np.array([math.comb(n, w) for w in range(n + 1)],
                  dtype=float) / (2.0 ** n)
    v, t_set, out = np.eye(1, n + 1)[0], set(t_list), {}
    for t in range(1, max(t_list) + 1):
        v = v @ P
        if t in t_set:
            out[t] = float(0.5 * np.sum(np.abs(v - pi)))
    return out

ratios, tv_map = (0.5, 0.8, 1.0, 1.3, 1.6), {}
for n_q in (10, 20, 40):
    tc = 0.5 * n_q * math.log(n_q)
    ts = [max(1, int(round(r * tc))) for r in ratios]
    tvs = hypercube_tv(n_q, ts)
    vals = [tvs[t] for t in ts]
    tv_map[n_q] = vals
    assert vals[0] > vals[2] > vals[-1]
    print(f"Q_{n_q:2d} (tc={tc:4.1f}): "
          + " ".join(f"{x:.3f}" for x in vals))
assert tv_map[40][0] > tv_map[10][0]
assert tv_map[40][-1] < tv_map[10][-1]

# 3. 52 张牌 GSR 鸽尾洗牌精确全变差距离 (Eulerian 数)
row = [0, 1]
for m in range(2, 53):
    row = [0] + [r * (row[r] if r < m else 0)
                 + (m - r + 1) * row[r - 1]
                 for r in range(1, m + 1)]
eul52, nf52 = row[1:], math.factorial(52)
assert sum(eul52) == nf52
gsr = {}
for k in (5, 6, 7, 8, 9):
    a = 1 << k
    an = a ** 52
    num = sum(cnt * abs(nf52 * (math.comb(a + 52 - r, 52)
              if a + 52 - r >= 52 else 0) - an)
              for r, cnt in enumerate(eul52, 1))
    gsr[k] = float(Fraction(num, 2 * an * nf52))
assert gsr[5] > 0.92 and abs(gsr[7] - 0.3341) < 1e-3
assert gsr[8] < 0.17 and gsr[9] < 0.09
print("GSR52:", " ".join(f"k={k}:{gsr[k]:.3f}"
                         for k in (5, 6, 7, 8, 9)))
```

**实际运行输出与解读**：

```text
Kingman n=500: MRCA=2.058 (th=1.996)
  L=13.694 (th=13.582) theta=5.060
Q_10 (tc=11.5): 0.671 0.484 0.365 0.267 0.193
Q_20 (tc=30.0): 0.755 0.510 0.373 0.243 0.154
Q_40 (tc=73.8): 0.818 0.536 0.380 0.221 0.128
GSR52: k=5:0.924 k=6:0.614 k=7:0.334 k=8:0.167 k=9:0.085
```

实验结果清晰验证了本章核心理论：(1) $n=500$ 的 Kingman 谱系树中，MRCA 均值 $2.058$ 贴近极限 $2$，总树长 $13.694$ 吻合 $2 H_{499}\approx 13.582$，Watterson 估计均值 $5.060$ 吻合真值 $5.0$；(2) 随 $Q_n$ 维数由 $10$ 升至 $40$，$0.5\,t_{\mathrm{cut}}$ 处距离由 $0.671$ 升至 $0.818$，$1.6\,t_{\mathrm{cut}}$ 处由 $0.193$ 降至 $0.128$，而中心 $t_{\mathrm{cut}}$ 处趋近 $\operatorname{erf}(1/(2\sqrt{2}))\approx 0.383$，直观呈现 Cutoff 阶跃变陡；(3) 52 张牌鸽尾洗牌在第 $6$ 至 $8$ 步发生陡降（$0.614\to 0.334\to 0.167$），随后每多洗一次近似减半。

> [!NOTE] 多维视角与跨卷贯通：谱系对偶、随机几何与计算采样
> 1. **鞅论、扩散与自旋玻璃接口**：Galton–Watson 归一化鞅 $W_n$ 与脊柱测度倾斜承接第 2 章 Doob 鞅论；临界轮廓与 Feller 扩散直连第 3 章布朗游程与 Itô SDE；而不具 CDI 的 Bolthausen–Sznitman 合并过程恰与第 14 章自旋玻璃的 Ruelle 概率级联对偶。
> 2. **可交换性与非参数贝叶斯接口**：Kingman 合并叠加中性突变导出的 Ewens 抽样公式、$\mathrm{CRP}(\theta)$ 与 $\mathrm{GEM}(\theta)$/$\mathrm{PD}(\theta)$ 权重，正是第 18 章 Dirichlet 过程 $\mathrm{DP}(\theta,G_0)$ 先验离散原子与折棍构造的组合根源。
> 3. **组合计数与高维采样接口**：Eulerian 数与上升序列呼应卷九第 1 章枚举组合；Bubley–Dyer 路径耦合、谱隙与对数 Sobolev 常数构成了卷十第 15 章 MCMC 采样、图着色近似计数与 Langevin 扩散收敛率分析的核心框架。

## 本章习题

1. **8.1** **[基础]**  设 Galton–Watson 分枝过程的后代分布为几何分布 $p_k=(1-p)p^k$（$k=0,1,2,\dots$，$0<p<1$，均值 $m=\frac{p}{1-p}$）。求概率生成函数 $f(s)$，用线性分式变换求 $n$ 阶迭代 $f_n(s)$ 的显式表达式（区分 $m\neq 1$ 与临界 $m=1$），并求灭绝概率 $q$ 与临界情形精确存续概率 ${\mathbb{P}}(Z_n>0)$，核对与定理 8.5 一致。
2. **8.2** **[基础]**  在 Kingman 合并过程 $(\Pi(t))_{t\ge 0}$ 中，各块数停留时间 $T_k\sim\mathrm{Exp}\bigl(\binom{k}{2}\bigr)$（$k\ge 2$）相互独立。(a) 证明从 $n$ 个样本汇聚至 $1$ 个共同祖先的期望时间为 $\mathbb{E}[T_{\mathrm{MRCA}}^{(n)}]=2(1-1/n)$，从而令 $n\to\infty$ 得从无穷块到 $1$ 个祖先的总期望时间 $\mathbb{E}[T_{\mathrm{MRCA}}]=2$；(b) 利用恒等式 $\frac{1}{k^2(k-1)^2}=\frac{1}{(k-1)^2}+\frac{1}{k^2}-\frac{2}{k-1}+\frac{2}{k}$ 证明 $\operatorname{Var}(T_{\mathrm{MRCA}})=4(\frac{\pi^2}{3}-3)<\infty$。
3. **8.3** **[进阶]**  设有限简单图 $G=(V,E)$ 有 $n$ 个顶点、最大度 $\Delta$。在延拓空间 $\mathcal{X}=\{1,\dots,q\}^V$ 上运行图 $q$-着色的随机扫描 Glauber 动力学（每步均匀选顶点 $w\in V$，从邻点未占用色集 $A_w(x)$ 中均匀重染）。当 $q>2\Delta$ 时，在 Hamming 度量 $\rho(x,y)=\sum_{v\in V}\mathbf{1}_{\{x(v)\neq y(v)\}}$ 下对仅在单顶点 $v$ 处不同的邻近构型对 $(x,y)$ 构造显式一步耦合，并用定理 8.14 证明 $t_{\mathrm{mix}}(\varepsilon)\le\bigl\lceil\frac{q-\Delta}{q-2\Delta}\,n\ln(n/\varepsilon)\bigr\rceil = O(n\ln n)$。
4. **8.4** **[进阶]**  考虑例 8.13 中的 $n$ 张牌顶牌随机插入洗牌及其强平稳时 $\tau_{\mathrm{top}}$。(a) 证明 $\tau_{\mathrm{top}}=\sum_{k=0}^{n-1} G_k$，其中 $G_k\sim\mathrm{Geom}\bigl(\frac{k+1}{n}\bigr)$ 相互独立（与赠券收集时间同分布）；(b) 利用事件并界与 $1-x\le e^{-x}$ 证明对任意 $c>0$ 有 ${\mathbb{P}}\bigl(\tau_{\mathrm{top}}>\lceil n\ln n+cn\rceil\bigr)\le e^{-c}$；(c) 结合命题 8.12 证明 $t_{\mathrm{mix}}(\varepsilon)\le\lceil n\ln n + n\ln(1/\varepsilon)\rceil$。
5. **8.5** **[挑战]**  证明超立方体 $Q_n=\{0,1\}^n$ 上的半懒惰游走 $P=\frac{1}{2}I+\frac{1}{2}K$（每步均匀选坐标并以公平硬币刷新）在 $t_n=\frac{1}{2}n\ln n$ 处呈现窗宽 $O(n)$ 的 Cutoff：(a) 用命题 8.16 的 $\ell^2$ 谱界与特征值 $\lambda_S=1-|S|/n$，证明对 $c>0$ 有 $d_n\bigl(\lceil\frac{1}{2}n\ln n+cn\rceil\bigr)\le\frac{1}{2}\sqrt{\exp(e^{-2c})-1}$；(b) 从全 $1$ 态 $\mathbf{1}$ 出发，以 Hamming 权重 $W(X_t)=\sum_{i=1}^n X_t^{(i)}$ 与未刷新坐标数 $R_t$ 为工具，证明 $\mathbb{E}_{\mathbf{1}}[W(X_t)]=\frac{n}{2}(1+(1-1/n)^t)$ 与 $\operatorname{Var}_{\mathbf{1}}(W(X_t))\le n/4$，并结合中心极限定理证明对一切 $c>0$ 有 $\liminf_{n\to\infty} d_n\bigl(\lfloor\frac{1}{2}n\ln n-cn\rfloor\bigr)\ge 1-2\Phi(-e^c/2)\xrightarrow{c\to+\infty} 1$。
6. **8.6** **[编程]**  编写自包含 Python 程序，利用定理 8.19 的精确 Eulerian 数公式（采用精确整数与有理数算术避免浮点溢出），计算 $n=52$ 张扑克牌在 $k=5,6,7,8,9$ 次 GSR 鸽尾洗牌后的精确全变差距离 $d_{\mathrm{GSR}}^{(52)}(k)$，与渐近截断轮廓 $\operatorname{erf}\bigl(\frac{1}{4\sqrt{6}\,c}\bigr)$（$c=2^k/n^{3/2}$）逐项对比；同时通过 $2000$ 次逆鸽尾洗牌 Monte Carlo 模拟验证平均上升序列数与理论期望的一致性。
