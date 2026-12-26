# 第 4 章 概率方法与随机图相变

> [!TIP] 用随机性证明必然存在：从非构造下界到算法化相变
> 如何证明一定存在不含单色 $k$-团的红蓝完全图着色，或同时具有任意大围长与任意大色数的有限图？直接显式构造往往极其困难，甚至至今缺乏匹配的确定性代数方案。概率方法提供了一条非构造性的有效途径：在全体候选对象上赋予适当的概率测度，若满足性质的对象出现的概率严格大于零，则这样的对象必然存在。
>
> 本章沿三条逐级深化的主线展开概率组合与随机图理论：
>
> 1. **一阶矩、删除法与二阶矩**：当坏结构期望数小于 $1$ 时，一阶矩立刻证明存在性；即便坏结构期望较大，只要低于对象规模，删除法也能剔除全部瑕疵；而当需证明某结构“以高概率出现”时，可借二阶矩控制相对方差。
> 2. **局部依赖与算法化重采样**：当数以百万计的坏事件各自概率微小、整体并界却大于 $1$ 时，只要坏事件之间仅具稀疏局部依赖，Lovász 局部引理便保证全部避开的概率仍为正；Moser–Tardos 重采样算法更借见证树分析将这一存在性转化为多项式期望时间内的构造算法。
> 3. **随机图的急剧相变**：在 Erdős–Rényi 随机图 $G(n,p)$ 中，随着平均度 $c=np$ 穿过临界点 $1$，最大连通分量从 $O(\ln n)$ 跃变为占据正比例顶点的唯一巨分支；而当 $p$ 穿过 $\frac{\ln n}{n}$ 时，最后一批孤立点消失并同步触发整图连通。

## 4.1 期望存在性、删除法与一阶/二阶矩方法

设 $(\Omega,\mathbb{P})$ 为有限概率空间。最常用的计数型随机变量是若干坏事件或见证事件的指示函数之和 $X=\sum_{i=1}^M \mathbf{1}_{A_i}$，其期望线性性 $\mathbb{E}[X]=\sum_{i=1}^M \mathbb{P}(A_i)$ 不依赖事件之间的任何独立性。

> [!NOTE] 定义 4.1（Erdős–Rényi 随机图与阈值函数）
> 给定顶点集 $[n]$ 与边概率 $p\in[0,1]$，**Erdős–Rényi 随机图** $G(n,p)$ 是将 $\binom{n}{2}$ 对无序顶点各自独立地以概率 $p$ 连边所得的随机图分布。称递增图性质 $\mathcal{Q}$ 以**阈值函数** $p^*(n)$ 发生相变，若
>
> $$
> \lim_{n\to\infty} \mathbb{P}\bigl(G(n,p)\in\mathcal{Q}\bigr)
>   = \begin{cases}
>     0, & p(n) = o\bigl(p^*(n)\bigr), \\
>     1, & p^*(n) = o\bigl(p(n)\bigr).
>   \end{cases}
> $$
>
> 若对任意固定 $\varepsilon>0$，当 $p\le (1-\varepsilon)p^*$ 时概率趋于 $0$ 且 $p\ge (1+\varepsilon)p^*$ 时概率趋于 $1$，则称 $p^*(n)$ 为**锐阈值**（sharp threshold）。

> [!IMPORTANT] 命题 4.2（一阶矩与二阶矩方法）
> 设 $X$ 为取非负整数值的随机变量，记 $\mu\coloneqq\mathbb{E}[X]$。
>
> 1. **一阶矩方法**（Markov 界）：$\mathbb{P}(X\ge 1) \le \mathbb{E}[X]$。特别地，若 $\mathbb{E}[X]<1$，则必有 $\mathbb{P}(X=0)>0$；若 $\mu\to 0$，则 $\mathbb{P}(X\ge 1)\to 0$。
> 2. **二阶矩方法**（Chebyshev / Paley–Zygmund 界）：当 $\mu>0$ 且 $\mathbb{E}[X^2]<\infty$ 时，
>
> $$
> \mathbb{P}(X=0) \le \frac{\operatorname{Var}(X)}{\mu^2},
>     \qquad
>     \mathbb{P}(X>0) \ge \frac{\mu^2}{\mathbb{E}[X^2]} = \frac{1}{1 + \operatorname{Var}(X)/\mu^2}. \tag{4.1}
> $$
>
>   因此若**相对方差** $\frac{\operatorname{Var}(X)}{\mu^2}\to 0$，则 $\mathbb{P}(X>0)\to 1$。对和式 $X=\sum_{i=1}^M \mathbf{1}_{A_i}$，记 $i\sim j$ 表示 $i\neq j$ 且 $A_i,A_j$ 不独立，令 $\Delta\coloneqq\sum_{i\sim j}\mathbb{P}(A_i\cap A_j)$，则 $\operatorname{Var}(X)\le \mu + \Delta$，故只需 $\mu\to\infty$ 且 $\Delta = o(\mu^2)$ 即可推出 $\mathbb{P}(X>0)\to 1$。

**证明.** (1) 因 $X$ 取非负整数值，恒有 $\mathbf{1}_{X\ge 1} \le X$，取期望立得 $\mathbb{P}(X\ge 1)\le\mathbb{E}[X]$。

(2) 由 Chebyshev 不等式，$\mathbb{P}(X=0)\le \mathbb{P}(|X-\mu|\ge\mu) \le \frac{\operatorname{Var}(X)}{\mu^2}$。更紧地，由 Cauchy–Schwarz 不等式，

$$
\mu^2 = \bigl(\mathbb{E}[X\mathbf{1}_{X>0}]\bigr)^2 \le \mathbb{E}[X^2]\,\mathbb{E}[\mathbf{1}_{X>0}^2] = \mathbb{E}[X^2]\,\mathbb{P}(X>0),
$$

代入 $\mathbb{E}[X^2]=\operatorname{Var}(X)+\mu^2$ 即得 (4.1) 右式。对于指示变量之和，展开方差

$$
\begin{aligned}
\operatorname{Var}(X) &= \sum_i \bigl(\mathbb{P}(A_i)-\mathbb{P}(A_i)^2\bigr)
             + \sum_{i\neq j}\bigl(\mathbb{P}(A_i\cap A_j)-\mathbb{P}(A_i)\mathbb{P}(A_j)\bigr) \\
          &\le \sum_i \mathbb{P}(A_i) + \sum_{i\sim j}\mathbb{P}(A_i\cap A_j) = \mu + \Delta,
\end{aligned}
$$

因为相互独立对满足 $\mathbb{P}(A_i\cap A_j)-\mathbb{P}(A_i)\mathbb{P}(A_j)=0$。除以 $\mu^2$ 得 $\operatorname{Var}(X)/\mu^2 \le \frac{1}{\mu} + \frac{\Delta}{\mu^2}\to 0$。 $\blacksquare$

作为一阶矩方法的经典应用，我们补全第 3 章留下的对角 Ramsey 数指数下界。

> [!IMPORTANT] 定理 4.3（Erdős 的 Ramsey 数指数下界）
> 对一切整数 $k\ge 3$，对角 Ramsey 数满足 $R(k,k) > \lfloor 2^{k/2}\rfloor$；更精确地，当 $k\to\infty$ 时有 $R(k,k)\ge \bigl(\frac{1}{e\sqrt{2}}-o(1)\bigr) k\,2^{k/2}$。

**证明.** 将完全图 $K_n$ 的每条边独立等概率地染为红色或蓝色（各 $1/2$）。对每个 $k$-元顶点子集 $S\in\binom{[n]}{k}$，令 $A_S$ 为“$S$ 构成单色 $K_k$”的事件，则 $\mathbb{P}(A_S) = 2\cdot 2^{-\binom{k}{2}} = 2^{1-\binom{k}{2}}$。记单色 $k$-团总数为 $X=\sum_{|S|=k}\mathbf{1}_{A_S}$，由期望线性性与 $\binom{n}{k} < \frac{n^k}{k!}$ 得

$$
\mathbb{E}[X] = \binom{n}{k} 2^{1-\binom{k}{2}}
  < \frac{n^k}{k!}\cdot 2^{1+k/2}\cdot 2^{-k^2/2}
  = \frac{2^{1+k/2}}{k!}\left(\frac{n}{2^{k/2}}\right)^k.
$$

取 $n=\lfloor 2^{k/2}\rfloor$，括号内 $\le 1$；当 $k=3$ 时 $\frac{2^{5/2}}{6}=\frac{4\sqrt{2}}{6}<1$，且对 $k\ge 3$ 因子 $\frac{2^{1+k/2}}{k!}$ 随 $k$ 严格递减，故恒有 $\mathbb{E}[X]<1$。由命题 4.2(1)，$\mathbb{P}(X=0)>0$，即存在不含单色 $K_k$ 的 $K_n$ 二着色，从而 $R(k,k) > \lfloor 2^{k/2}\rfloor$。若代入第 2 章 Stirling 公式 $k!\sim \sqrt{2\pi k}(k/e)^k$，同样由 $\mathbb{E}[X]<1$ 解出渐近下界 $n\sim \frac{k}{e\sqrt{2}}2^{k/2}$。 $\blacksquare$

许多情形下，初始随机对象的坏事件期望大于 $1$，无法直接令 $\mathbb{E}[X]<1$。此时只需先放宽容忍少量瑕疵，再通过确定性的“局部修剪”把瑕疵全部清除——这便是**删除法**（alteration / deletion method）。下面的经典定理否定了“色数大必然源于局部含三角形或大团”的直觉。

> [!IMPORTANT] 定理 4.4（高围长高色数图的存在性）
> 对任意给定的整数 $g\ge 3$ 与 $k\ge 3$，都存在有限简单图 $H$，其围长（最短圈长度）严格大于 $g$，且色数严格大于 $k$。

**证明.** 固定常数 $\theta\in(0, 1/g)$，考察随机图 $G\sim G(n,p)$，其中边概率取为 $p\coloneqq n^{\theta-1}$（当 $n$ 充分大时 $p\in(0,1)$）。同时控制两类坏事件：

1. **短圈总数不多于 $n/2$**：记 $X$ 为 $G$ 中长度 $\ell\in\{3,4,\dots,g\}$ 的简单圈总数。长度为 $\ell$ 的无向简单圈在 $[n]$ 中共有 $\frac{(n)_\ell}{2\ell} < n^\ell$ 个可能位置，每个出现概率为 $p^\ell$，故

$$
\mathbb{E}[X] \le \sum_{\ell=3}^{g} n^\ell p^\ell = \sum_{\ell=3}^{g} n^{\ell\theta} \le g\,n^{g\theta}.
$$

  由于 $g\theta < 1$，当 $n$ 充分大时 $\mathbb{E}[X] = o(n)$，由 Markov 不等式得 $\mathbb{P}(X \ge n/2) \le \frac{2\mathbb{E}[X]}{n} < \frac{1}{2}$。
2. **最大独立集足够小**：令 $s \coloneqq \bigl\lceil \frac{3}{p}\ln n\bigr\rceil = \bigl\lceil 3 n^{1-\theta}\ln n\bigr\rceil$。对任意 $s$-元顶点子集，其内部全无边的概率为 $(1-p)^{\binom{s}{2}}\le e^{-p s(s-1)/2}$，故由并界与 $\binom{n}{s}\le n^s$ 得

$$
\mathbb{P}\bigl(\alpha(G)\ge s\bigr)
    \le \binom{n}{s}(1-p)^{\binom{s}{2}}
    \le \Bigl(n\,e^{-p(s-1)/2}\Bigr)^s.
$$

  因 $p(s-1)/2 \ge \frac{3}{2}\ln n - \frac{p}{2} > \frac{5}{4}\ln n$（对充分大 $n$），括号内 $\le n^{-1/4}\to 0$，故对充分大 $n$ 有 $\mathbb{P}(\alpha(G)\ge s) < \frac{1}{2}$。

由两事件的并界，$\mathbb{P}\bigl(X<n/2\text{ 且 }\alpha(G)<s\bigr) > 1 - \frac{1}{2} - \frac{1}{2} = 0$，故必存在一张 $n$-顶点确定图 $G$ 同时满足 $X < n/2$ 与 $\alpha(G) < s$。现在实施删除操作：从 $G$ 的每一个长度 $\le g$ 的短圈中任意删去 $1$ 个顶点，得到诱导子图 $H$。由于删去顶点数至多 $X < n/2$，故 $v(H) > n/2$；所有短圈已被消除，故 $H$ 的围长 $>g$；而删点不会增大最大独立集，故 $\alpha(H)\le \alpha(G) < s$。由于任一正常着色中每个颜色类都是独立集，色数必满足

$$
\chi(H) \ge \frac{v(H)}{\alpha(H)}
  > \frac{n/2}{3 n^{1-\theta}\ln n + 1}
  = \Omega\!\left(\frac{n^\theta}{\ln n}\right).
$$

取 $n$ 充分大便使 $\chi(H) > k$，证毕。 $\blacksquare$

下面用一阶矩与二阶矩精确锁定 $G(n,p)$ 中两个标志性阈值：三角形的出现（粗阈值 $1/n$）与孤立点的消失（锐阈值 $\frac{\ln n}{n}$）。

> [!IMPORTANT] 命题 4.5（$G(n,p)$ 的三角形与孤立点阈值）
> 1. **三角形阈值**：$G(n,p)$ 含三角形的阈值函数为 $p^*(n)=1/n$：当 $np\to 0$ 时 $\mathbb{P}(G\text{ 含 }K_3)\to 0$；当 $np\to\infty$ 时 $\mathbb{P}(G\text{ 含 }K_3)\to 1$。
> 2. **孤立点锐阈值**：设 $p = \frac{\ln n + c_n}{n}$ 且 $|c_n|=o(\ln n)$，记 $X$ 为 $G(n,p)$ 中的孤立顶点数。当 $c_n\to+\infty$ 时 $\mathbb{P}(X>0)\to 0$；当 $c_n\to-\infty$ 时 $\mathbb{P}(X>0)\to 1$。

**证明.** **(1)** 记 $X_3=\sum_{T\in\binom{[n]}{3}} \mathbf{1}_{A_T}$ 为三角形数，则 $\mu = \mathbb{E}[X_3] = \binom{n}{3}p^3 \sim \frac{(np)^3}{6}$。若 $np\to 0$，由一阶矩得 $\mathbb{P}(X_3\ge 1)\le\mu\to 0$。若 $np\to\infty$，两个不同三角形 $T_1,T_2$ 仅在共享恰一条边（即 $|T_1\cap T_2|=2$，共 $4$ 点 $5$ 边）时事件不独立，这类有序对共有 $\binom{n}{3}\cdot 3(n-3)\le n^4$ 对，每对联合概率为 $p^5$。因此

$$
\frac{\Delta}{\mu^2}
  \le \frac{n^4 p^5}{\bigl(\binom{n}{3}p^3\bigr)^2}
  = O\!\left(\frac{1}{n^2 p}\right)
  = O\!\left(\frac{1}{n\cdot np}\right) \to 0.
$$

又 $\mu\to\infty$，由命题 4.2(2) 立得 $\mathbb{P}(X_3>0)\to 1$。

**(2)** 记 $q\coloneqq1-p$。每个顶点孤立的概率为 $q^{n-1}$，因 $np^2 = O\bigl(\frac{\ln^2 n}{n}\bigr)\to 0$ 且 $\ln(1-p) = -p + O(p^2)$，故期望孤立点数满足

$$
\mu = n(1-p)^{n-1}
  = n\exp\!\bigl(-(n-1)p + O(np^2)\bigr)
  = e^{-c_n}\bigl(1 + o(1)\bigr).
$$

当 $c_n\to+\infty$ 时 $\mu\to 0$，一阶矩立得 $\mathbb{P}(X>0)\to 0$。当 $c_n\to-\infty$ 时 $\mu\to+\infty$；对任意两互异顶点 $u,v$，二者同时孤立需缺少 $2(n-2)+1 = 2n-3$ 条边（边 $uv$ 只计一次），故 $\mathbb{P}(A_u\cap A_v) = q^{2n-3} = \frac{1}{q}\mathbb{P}(A_u)\mathbb{P}(A_v)$。直接计算相对方差：

$$
\begin{aligned}
\frac{\operatorname{Var}(X)}{\mu^2}
  &= \frac{\mathbb{E}[X^2]}{\mu^2} - 1
   = \frac{\mu + n(n-1)q^{2n-3}}{\mu^2} - 1 \\
  &= \frac{1}{\mu} + \frac{1 - 1/n}{1-p} - 1
   \le \frac{1}{\mu} + \frac{p}{1-p} \to 0.
\end{aligned}
$$

由命题 4.2(2) 即得 $\mathbb{P}(X>0)\to 1$。 $\blacksquare$

> [!WARNING] 反例：一阶矩趋于无穷但几乎必然不存在
> 不能由 $\mathbb{E}[X]\to+\infty$ 直接推断 $\mathbb{P}(X>0)\to 1$。下列两个反例从“全局强相关”与“局部高密核瓶颈”两面揭示一阶矩的根本局限：
>
> 1. **随机图不平衡子图反例（$\mathbb{E}[X]\to\infty$ 而 $\mathbb{P}(X>0)\to 0$）**：设 $H$ 为一个 $4$-团 $K_4$ 外加一条悬挂边构成的 $5$-顶点 $7$-边图。在 $G(n,p)$ 中取 $p \coloneqq n^{-7/10}$，记 $X_H$ 为 $G$ 中 $H$ 的副本数。直接计算期望：
>
> $$
> \mathbb{E}[X_H] = \Theta(n^5 p^7) = \Theta(n^{5 - 49/10}) = \Theta(n^{1/10}) \to +\infty.
> $$
>
>   然而任何 $H$ 的副本必先包含其稠密核 $K_4$，而 $K_4$ 的期望数满足
>
> $$
> \mathbb{P}(X_H > 0) \le \mathbb{P}(G\text{ 含 }K_4) \le \mathbb{E}[X_{K_4}] = \binom{n}{4}p^6 = O(n^{4 - 42/10}) = O(n^{-1/5}) \to 0.
> $$
>
>   原因是：在罕见的出现 $K_4$ 的事件上（概率仅 $O(n^{-1/5})$），一旦出现一个 $K_4$，它就能挂出 $\Theta(np)=\Theta(n^{3/10})$ 条悬挂边，把条件均值提高至 $\Theta(n^{3/10})$，从而使总均值发散而该子图实际几乎必然不存在。
> 2. **相对方差非零反例**：若投掷一枚公平硬币 $B\in\{0,1\}$，令 $X\coloneqq n B$，则 $\mathbb{E}[X]=n/2\to\infty$，但相对方差 $\operatorname{Var}(X)/\mu^2 \equiv 1$ 不趋于零，恒有 $\mathbb{P}(X>0)=1/2$。

#### 例 4.6（条件期望法去随机化：最大割 $\ge \tfrac{1}{2}|E|$ 的确定性构造）

给定任意无自环带非负边权图 $G=(V,E,w)$，将每个顶点独立等概率地分入 $0$ 号或 $1$ 号侧。每条边 $e=uv$ 被割断的概率为 $1/2$，故随机割权期望 $\mathbb{E}[W]=\frac{1}{2}\sum_{e\in E} w(e)$，由此存在割权 $\ge \frac{1}{2}\sum w(e)$ 的划分。把这一存在性直接转化为确定性线性时间算法：按编号 $v_1,\dots,v_n$ 依次固定顶点所属侧，在已定前缀 $s=(x_1,\dots,x_{k-1})$ 下，条件期望 $F(s)\coloneqq\mathbb{E}[W\mid s]$ 等于已跨侧边权和加上至少一端未定边权和的一半。因 $F(s)=\frac{1}{2}\bigl(F(s0)+F(s1)\bigr)$，每步只需比较 $v_k$ 连向已定 $0$-侧与 $1$-侧的边权和，选放入较轻一侧，就能保证 $F(x_1,\dots,x_n)\ge \dots \ge F(\emptyset) = \frac{1}{2}\sum w(e)$。

## 4.2 Lovász 局部引理与 Moser–Tardos 算法化构造

当存在 $m$ 个坏事件 $A_1,\dots,A_m$，即便每个 $\mathbb{P}(A_i)$ 极小，只要 $m$ 极大以致 $\sum_{i=1}^m \mathbb{P}(A_i) \gg 1$，一阶矩并界就会失效。如果这些坏事件之间完全相互独立，则 $\mathbb{P}\bigl(\bigcap_{i=1}^m \overline{A_i}\bigr)=\prod_{i=1}^m(1-\mathbb{P}(A_i))>0$。Lovász 局部引理表明：若事件概率与局部依赖程度满足适当的定量关系，全部避开的概率依然严格为正。

> [!NOTE] 定义 4.7（依赖图）
> 设 $A_1,\dots,A_m$ 为概率空间中的一组事件。称无向图 $\Gamma=([m], E_\Gamma)$ 为这组事件的**依赖图**（dependency graph），若对每个 $i\in[m]$，事件 $A_i$ 与事件族 $\{A_j : j\notin \Gamma(i)\cup\{i\}\}$ 相互独立（即 $A_i$ 独立于所有非邻接事件生成的 $\sigma$-代数），其中 $\Gamma(i)\coloneqq\{j\in[m] : ij\in E_\Gamma\}$ 为 $i$ 在依赖图中的开邻域，并记闭邻域 $\Gamma^+(i)\coloneqq\Gamma(i)\cup\{i\}$。

> [!IMPORTANT] 定理 4.8（非对称 Lovász 局部引理（LLL））
> 设 $A_1,\dots,A_m$ 为一组事件，依赖图为 $\Gamma$。若存在实数 $x_1,\dots,x_m\in[0,1)$ 使得对所有 $i\in[m]$ 均满足
>
> $$
> \mathbb{P}(A_i) \le x_i \prod_{j\in\Gamma(i)} (1 - x_j), \tag{4.2}
> $$
>
> 则全部坏事件同时避免的概率严格为正，且满足下界
>
> $$
> \mathbb{P}\!\Bigl(\bigcap_{i=1}^{m} \overline{A_i}\Bigr) \ge \prod_{i=1}^{m} (1 - x_i) > 0. \tag{4.3}
> $$

**证明.** 我们用对集合基数 $|S|$ 的归纳法证明更强的条件概率界：对任意下标子集 $S\subseteq[m]$ 与任意 $i\notin S$，恒有

$$
\mathbb{P}\!\Bigl(A_i \;\Big|\; \bigcap_{j\in S} \overline{A_j}\Bigr) \le x_i \tag{4.4}
$$

（同时由归纳保证条件事件 $\bigcap_{j\in S}\overline{A_j}$ 概率严格为正）。

当 $|S|=0$（即 $S=\emptyset$）时，$\mathbb{P}(A_i)\le x_i\prod_{j\in\Gamma(i)}(1-x_j) \le x_i$，显然成立。现设 $|S|\ge 1$ 且 (4.4) 对一切基数严格小于 $|S|$ 的子集成立。将 $S$ 拆为 $S_1 \coloneqq S\cap\Gamma(i)$（与 $i$ 邻接）与 $S_2 \coloneqq S\setminus\Gamma(i)$（与 $i$ 非邻接），记 $E_1 \coloneqq \bigcap_{j\in S_1}\overline{A_j}$、$E_2 \coloneqq \bigcap_{j\in S_2}\overline{A_j}$。先验证条件事件概率为正：任取 $S=\{j_1,\dots,j_r\}$，按链式展开并调用归纳假设得 $\mathbb{P}\bigl(\bigcap_{j\in S}\overline{A_j}\bigr) = \prod_{t=1}^r \bigl(1-\mathbb{P}(A_{j_t}\mid \bigcap_{u<t}\overline{A_{j_u}})\bigr)\ge \prod_{t=1}^r(1-x_{j_t})>0$。

若 $S_1=\emptyset$，因 $A_i$ 与 $E_2$ 独立，直接得 $\mathbb{P}(A_i\mid E_2)=\mathbb{P}(A_i)\le x_i$。若 $S_1\neq\emptyset$，展开条件概率：

$$
\mathbb{P}(A_i \mid E_1\cap E_2)
  = \frac{\mathbb{P}(A_i\cap E_1 \mid E_2)}{\mathbb{P}(E_1 \mid E_2)}
  \le \frac{\mathbb{P}(A_i \mid E_2)}{\mathbb{P}(E_1 \mid E_2)}.
$$

对分子，由依赖图定义知 $A_i$ 与 $E_2$ 独立，故 $\mathbb{P}(A_i\mid E_2)=\mathbb{P}(A_i)\le x_i\prod_{j\in\Gamma(i)}(1-x_j)$。对分母，设 $S_1=\{k_1,\dots,k_r\}$（$r\ge 1$）；因对每个 $t\in[r]$，集合 $S_2\cup\{k_1,\dots,k_{t-1}\}$ 的大小至多为 $|S|-1$，调用归纳假设 (4.4) 得

$$
\mathbb{P}(E_1\mid E_2)
  = \prod_{t=1}^{r} \Bigl(1 - \mathbb{P}\bigl(A_{k_t}\;\big|\; E_2\cap\bigcap_{u=1}^{t-1}\overline{A_{k_u}}\bigr)\Bigr)
  \ge \prod_{t=1}^{r} (1 - x_{k_t})
  \ge \prod_{j\in\Gamma(i)} (1 - x_j).
$$

分子除以分母后 $\prod_{j\in\Gamma(i)}(1-x_j)$ 恰好消去，得 $\mathbb{P}(A_i\mid E_1\cap E_2)\le x_i$，完成 (4.4) 的归纳。最后对全集 $[m]$ 按链式法则展开 $\mathbb{P}\bigl(\bigcap_{i=1}^m\overline{A_i}\bigr) = \prod_{i=1}^m\bigl(1-\mathbb{P}(A_i\mid\bigcap_{j<i}\overline{A_j})\bigr)\ge \prod_{i=1}^m(1-x_i)$ 即证 (4.3)。 $\blacksquare$

> [!IMPORTANT] 推论 4.9（对称 LLL 与有界依赖 $k$-SAT 可满足性）
> 若每个事件满足 $\mathbb{P}(A_i)\le p$ 且依赖图最大度不超过 $d\ge 1$，当 $e\,p\,(d+1)\le 1$ 时必有 $\mathbb{P}\bigl(\bigcap_{i=1}^m \overline{A_i}\bigr)>0$。特别地，若一个 $k$-CNF 公式的每个子句含 $k$ 个互异变元，且每个子句至多与 $d$ 个其他子句共享变元，只要 $e(d+1)\le 2^k$，该公式必可满足。

**证明.** 取统一参数 $x_i \coloneqq \frac{1}{d+1}\in(0,1)$。利用熟知不等式 $(1-\frac{1}{d+1})^d = (1+\frac{1}{d})^{-d} > e^{-1}$，得

$$
x_i \prod_{j\in\Gamma(i)}(1-x_j) \ge \frac{1}{d+1}\left(1-\frac{1}{d+1}\right)^d > \frac{1}{e(d+1)} \ge p \ge \mathbb{P}(A_i),
$$

代入定理 4.8 即证。对 $k$-CNF，均匀随机赋值使每条子句为假的概率恰为 $p=2^{-k}$，共享变元的子句间连边即构成合法依赖图。 $\blacksquare$

经典 LLL 保证解存在，但全局重抽的期望次数可能随 $m$ 指数增长。例如，若 $m$ 个坏事件彼此独立且概率均为常数 $p\in(0,1)$，每轮成功的概率就只有 $(1-p)^m$。在变量模型下，Moser–Tardos 提出的局部重采样算法克服了这一障碍。

> [!NOTE] 定义 4.10（变量模型下的 Moser–Tardos 重采样算法与见证树）
> 设 $\mathcal{P}=\{P_1,\dots,P_n\}$ 为一族相互独立的离散随机变量，坏事件族 $\mathcal{A}=\{A_1,\dots,A_m\}$ 中每个事件 $A$ 仅由其依赖变量子集 $\mathrm{vbl}(A)\subseteq\mathcal{P}$ 决定。定义依赖邻域 $\Gamma(A)\coloneqq\{B\in\mathcal{A}\setminus\{A\} : \mathrm{vbl}(A)\cap\mathrm{vbl}(B)\neq\emptyset\}$ 与 $\Gamma^+(A)\coloneqq\Gamma(A)\cup\{A\}$。
>
> **Moser–Tardos 重采样算法**：先独立采样 $\mathcal{P}$ 的全部变量；只要当前赋值下仍有坏事件发生，按任意固定或随机规则选出一个已发生的坏事件 $A$，仅将 $\mathrm{vbl}(A)$ 内的变量独立重新采样，重复直至无任何坏事件发生并输出当前赋值。
>
> 记算法运行过程中依次被重采样的事件日志为序列 $C=(C_1, C_2, \dots)$。对日志中第 $t$ 步（设 $C_t=A$），如下构造对应的有根标号树——**见证树** $\tau_C(t)$：先建根节点标为 $C_t$；然后按时间倒序 $s=t-1, t-2, \dots, 1$ 依次考察 $C_s$，若当前树中存在节点 $v$ 满足 $\mathrm{vbl}(C_s)\cap\mathrm{vbl}(A_v)\neq\emptyset$（即 $C_s\in\Gamma^+(A_v)$），则选出深度最大的此类节点 $v$（同深度任按固定编号打破平局），在 $v$ 下新增子节点标为 $C_s$；否则跳过 $C_s$。称一棵有根标号树 $\tau$ 为**合规见证树**，若任意父节点 $u$ 的各子节点标号互不相同且皆属于 $\Gamma^+(A_u)$。

注意见证树构造的两条决定性组合性质：(i) $\tau_C(t)$ 中同一深度的任意两个节点所对应的事件标号必不共享变量（否则后插入者本应挂在更深一层），因此同一父节点的子节点标号必然两两互异，从而 $\tau_C(t)$ 必为合规见证树；(ii) 对同一事件 $A$ 的不同重采样步 $t_1 < t_2$，在构造 $\tau_C(t_2)$ 扫描至 $s=t_1$ 时，$A$ 与已有标号 $A$ 必然相交，故 $\tau_C(t_2)$ 中标号为 $A$ 的节点数严格大于 $\tau_C(t_1)$，从而同一执行日志中不会出现两棵完全相同的见证树。

> [!IMPORTANT] 引理 4.11（见证树出现概率的随机表耦合界）
> 对任意固定合规见证树 $\tau$，称“$\tau$ 在执行中出现”，若存在某步 $t$ 使 $\tau_C(t)=\tau$。则
>
> $$
> \mathbb{P}(\tau\text{ 在执行中出现}) \le \prod_{v\in V(\tau)} \mathbb{P}(A_v).
> $$

**证明.** 采用预先采样耦合模型：在算法启动前，为每个随机变量 $P\in\mathcal{P}$ 预先独立生成一张无穷样本序列 $P^{(0)}, P^{(1)}, P^{(2)}, \dots$，初始赋值读入第 $0$ 项，每当某变量被重采样时按顺序读取下一项。显然该随机表实现与在线重采样同分布。

固定一棵合规见证树 $\tau$。若 $\tau$ 中存在同深度的两节点共享某个变量，则由前述性质 (i) 知 $\mathbb{P}(\tau\text{ 在执行中出现})=0$，结论平凡成立；故不妨设 $\tau$ 中任意同深度两节点均不共享变量。按节点深度从大到小（同层按节点顺序，即反推时间顺序）遍历 $\tau$ 的所有节点 $v\in V(\tau)$，检查事件 $A_v$ 在其对应变量“各自当前最新表槽”上是否成立（称为 $\tau$-校验）：每检查一个节点 $v$，对每个 $P\in\mathrm{vbl}(A_v)$ 读入 $P$ 尚未被更深节点消耗的下一个槽位；因同深度节点两两不共享变量，每个节点 $v$ 在树中的严格更深层节点唯一决定了它消耗的槽号 $k(v,P)$。关键在于：若存在步数 $t$ 使 $\tau_C(t)=\tau$，则在真实的执行日志 $C$ 中，对 $\tau$ 的每个节点 $v$ 及其每个变量 $P\in\mathrm{vbl}(A_v)$，日志中在 $v$ 之前触发过含 $P$ 的重采样事件，*恰好就是* $\tau$ 中比 $v$ 更深且依赖 $P$ 的那些节点（若存在未纳入 $\tau$ 的更早含 $P$ 事件，倒序扫描时它必因与 $v$ 共享 $P$ 而被挂入 $\tau$ 中比 $v$ 更深处，矛盾）。

由此推出：若 $\tau$ 在执行中出现，则每个节点 $v\in V(\tau)$ 在预设的各自互不重叠的独立样本槽位 $\{P^{(k(v,P))}\}_{P\in\mathrm{vbl}(A_v)}$ 上必然同时触发事件 $A_v$。因不同节点读取的槽位两两独立，所有 $A_v$ 在各自槽位上同时发生的概率恰好等于 $\prod_{v\in V(\tau)} \mathbb{P}(A_v)$，证毕。 $\blacksquare$

> [!IMPORTANT] 定理 4.12（Moser–Tardos 期望重采样上界）
> 在定义 4.10 的变量模型下，若存在 $x_A\in(0,1)$（$A\in\mathcal{A}$）满足 LLL 条件 (4.2)，即 $\mathbb{P}(A)\le x_A\prod_{B\in\Gamma(A)}(1-x_B)$，则 Moser–Tardos 算法以概率 $1$ 停机，且每个坏事件 $A$ 的期望重采样次数 $N_A$ 满足
>
> $$
> \mathbb{E}[N_A] \le \frac{x_A}{1 - x_A},
>   \qquad
>   \mathbb{E}\!\Bigl[\sum_{A\in\mathcal{A}} N_A\Bigr] \le \sum_{A\in\mathcal{A}} \frac{x_A}{1 - x_A}. \tag{4.5}
> $$

**证明.** 固定 $A\in\mathcal{A}$。因同一次运行中不同重采样步产生的见证树两两互异，故 $N_A = \sum_{\tau\in\mathcal{T}(A)} \mathbf{1}_{\{\tau\text{ 出现}\}}$，其中 $\mathcal{T}(A)$ 为所有根标号为 $A$ 的合规见证树之集。

为给 $\sum_{\tau\in\mathcal{T}(A)} \prod_{v\in V(\tau)} \mathbb{P}(A_v)$ 求和，构造辅助的随机 Galton–Watson 树生成过程 $\mathcal{W}_A$：从标号为 $A$ 的根节点 $r$ 出发；对已生成的每个节点 $v$（设标号为 $B$），对所有 $C\in\Gamma^+(B)$（注意包含 $B$ 自身），独立地以概率 $x_C$ 为 $v$ 生成一个标号为 $C$ 的子节点（以概率 $1-x_C$ 不生成）。对任意固定合规见证树 $\tau\in\mathcal{T}(A)$，记节点 $v$ 的子节点标号集合为 $\mathrm{ch}(v)\subseteq \Gamma^+(A_v)$，直接计算 $\mathcal{W}_A$ 恰好生成 $\tau$ 的概率：

$$
\begin{aligned}
\mathbb{P}(\mathcal{W}_A = \tau)
  &= \Bigl(\prod_{v\in V(\tau)\setminus\{r\}} x_{A_v}\Bigr)
     \prod_{v\in V(\tau)} \prod_{C\in\Gamma^+(A_v)\setminus\mathrm{ch}(v)} (1 - x_C) \\
  &= \frac{1 - x_A}{x_A}\prod_{v\in V(\tau)} \left(\frac{x_{A_v}}{1 - x_{A_v}}\prod_{C\in\Gamma^+(A_v)}(1 - x_C)\right),
\end{aligned}
$$

第二步利用了 $\tau$ 中每个非根节点 $u$ 恰作为其唯一父节点的子节点出现一次，从而分母 $\prod_{v}\prod_{u\in\mathrm{ch}(v)}(1-x_{A_u}) = \prod_{u\neq r}(1-x_{A_u})$，再对根节点补乘 $\frac{1-x_A}{x_A}\cdot\frac{x_A}{1-x_A}$。注意到 $\Gamma^+(B)=\{B\}\cup\Gamma(B)$，括号内因子 $(1-x_{A_v})$ 恰好约去，得精确恒等式

$$
\mathbb{P}(\mathcal{W}_A = \tau)
  = \frac{1 - x_A}{x_A} \prod_{v\in V(\tau)} \Bigl(x_{A_v}\prod_{C\in\Gamma(A_v)}(1-x_C)\Bigr).
$$

结合 LLL 条件 (4.2) 与引理 4.11，对每棵 $\tau\in\mathcal{T}(A)$ 均有

$$
\mathbb{P}(\tau\text{ 在执行中出现})
  \le \prod_{v\in V(\tau)} \mathbb{P}(A_v)
  \le \frac{x_A}{1 - x_A}\,\mathbb{P}(\mathcal{W}_A = \tau).
$$

对全部 $\tau\in\mathcal{T}(A)$ 求和（各树在随机过程 $\mathcal{W}_A$ 中两两互斥，总概率和 $\le 1$）：

$$
\mathbb{E}[N_A] = \sum_{\tau\in\mathcal{T}(A)} \mathbb{P}(\tau\text{ 在执行中出现})
  \le \frac{x_A}{1 - x_A} \sum_{\tau\in\mathcal{T}(A)} \mathbb{P}(\mathcal{W}_A = \tau)
  \le \frac{x_A}{1 - x_A}.
$$

对全体 $A\in\mathcal{A}$ 求和即得 (4.5)；期望总步数有限自动保证算法几乎必然在有限步内停机。 $\blacksquare$

## 4.3 Erdős–Rényi 随机图 $G(n,p)$ 连通性与巨分支相变

现在将概率工具聚焦于 $G(n,p)$ 的两个全局拓扑相变：连通性阈值 $p=\frac{\ln n}{n}$ 与巨分支涌现阈值 $p=\frac{1}{n}$。命题 4.5(2) 已确定孤立点消失于 $\frac{\ln n}{n}$，要将其推进为整图连通的精确极限定理，必须排除大小介于 $2$ 与 $\lfloor n/2\rfloor$ 之间的中等连通分量。

> [!IMPORTANT] 引理 4.13（中等连通分量的生成树与割排除界）
> 设 $p = \frac{\ln n + c}{n}$（其中 $c\in{\mathbb{R}}$ 为任意固定常数或满足 $c=c_n=o(\ln n)$ 且 $c_n\ge -\frac{1}{5}\ln n$）。则 $G(n,p)$ 中存在顶点数 $k\in[2, \lfloor n/2\rfloor]$ 的连通分量的概率趋于 $0$。

**证明.** 若 $G(n,p)$ 存在大小为 $k$ 的连通分量，该 $k$-元点集内部必至少包含一棵**生成树**（由第 2 章，标号生成树共有 $k^{k-2}$ 棵），且该 $k$ 点与其余 $n-k$ 点之间全部 $k(n-k)$ 条跨边必须缺失。记 $p_k$ 为存在大小 $k$ 分量的概率，由一阶矩并界得

$$
p_k \le \binom{n}{k} k^{k-2} p^{k-1} (1-p)^{k(n-k)}
  \le \left(\frac{en}{k}\right)^k k^{k-2} p^{k-1} e^{-pk(n-k)}.
$$

分两段估计（因假设 $c_n\ge -\frac{1}{5}\ln n$，对充分大 $n$ 有 $np\ge \frac{4}{5}\ln n$）：

1. **小分量 $2\le k\le n/4$**：此时 $n-k\ge \frac{3}{4}n$，代入得 $p_k \le p^{-1} (e n p\, e^{-3np/4})^k$。令 $b \coloneqq e n p\, e^{-3np/4} \le e\ln n\cdot n^{-3/5} = o(n^{-1/2})$，于是

$$
\sum_{2\le k\le n/4} p_k
    \le \frac{1}{p}\sum_{k=2}^{\infty} b^k
    = \frac{b^2}{p(1-b)}
    = O\!\left(\frac{n}{\ln n}\cdot (\ln n)^2 n^{-6/5}\right)
    = O(n^{-1/5}\ln n) \to 0.
$$
2. **大割分量 $n/4 < k\le n/2$**：直接忽略内部连通性，仅计全部跨边缺失概率，总选法不超过 $2^n$，且 $k(n-k)\ge \frac{3}{16}n^2 > \frac{1}{8}n^2$：

$$
\sum_{n/4 < k\le n/2} p_k
    \le 2^n e^{-p n^2/8}
    \le \exp\!\left(n\ln 2 - \frac{1}{10}n\ln n\right) \to 0.
$$ $\blacksquare$

> [!IMPORTANT] 定理 4.14（$G(n,p)$ 连通性临界窗极限定理）
> 固定实数 $c\in{\mathbb{R}}$，取 $p = \frac{\ln n + c}{n}$。则当 $n\to\infty$ 时，
>
> $$
> \lim_{n\to\infty} \mathbb{P}\bigl(G(n,p)\text{ 连通}\bigr) = e^{-e^{-c}}. \tag{4.6}
> $$

**证明.** 由引理 4.13，以 $1-o(1)$ 的概率 $G(n,p)$ 不含大小在 $[2,\lfloor n/2\rfloor]$ 的连通分量；因而图连通当且仅当孤立点数 $X=0$（差一个 $o(1)$ 事件）。下证 $\mathbb{P}(X=0)\to e^{-\lambda}$，其中 $\lambda\coloneqq e^{-c}$。

固定任意正整数 $r$，计算 $X$ 的 $r$ 阶组合矩 $\mathbb{E}\bigl[\binom{X}{r}\bigr]$：任选 $r$ 个顶点同时孤立需缺去 $r(n-r)+\binom{r}{2} = rn - \frac{r(r+1)}{2}$ 条边，故

$$
\mathbb{E}\binom{X}{r} = \binom{n}{r}(1-p)^{rn - r(r+1)/2}.
$$

因 $r$ 固定且 $np^2\to 0$，当 $n\to\infty$ 时 $\binom{n}{r}\sim \frac{n^r}{r!}$，而 $(1-p)^{rn-r(r+1)/2} = \exp\bigl(-r(\ln n+c)+o(1)\bigr) \sim n^{-r} e^{-rc} = n^{-r}\lambda^r$，于是

$$
\lim_{n\to\infty} \mathbb{E}\binom{X}{r} = \frac{\lambda^r}{r!}.
$$

对任意非负整数 $x$ 与截断阶数 $m$，利用恒等式 $\sum_{r=0}^m (-1)^r\binom{x}{r} = (-1)^m\binom{x-1}{m}$（$x\ge 1$；$x=0$ 时左端恒为 $1$），可知偶数阶 $m=2s$ 给出指示函数 $\mathbf{1}_{X=0}$ 的上界，奇数阶 $m=2s+1$ 给出下界：

$$
\sum_{r=0}^{2s+1} (-1)^r \mathbb{E}\binom{X}{r}
  \le \mathbb{P}(X=0)
  \le \sum_{r=0}^{2s} (-1)^r \mathbb{E}\binom{X}{r}.
$$

先固定 $s$ 令 $n\to\infty$，两侧分别收敛至 $e^{-\lambda}$ 的 $2s+1$ 阶与 $2s$ 阶 Taylor 部分和；再令 $s\to\infty$，夹逼立得 $\lim_{n\to\infty}\mathbb{P}(X=0) = e^{-\lambda} = e^{-e^{-c}}$。 $\blacksquare$

比连通性阈值 $\frac{\ln n}{n}$ 稀疏一个对数因子的尺度是稀疏随机图 $G(n, c/n)$（平均度常数 $c>0$）。在这一尺度下，尽管仍有 $\approx e^{-c}n$ 个孤立点（图远未连通），但在 $c=1$ 处发生着统计物理式的二阶相变：全图最大的连通分量大小 $L_1(G)$ 从 $O(\ln n)$ 突变至 $\Theta(n)$。刻画这一相变的核心工具是 Galton–Watson 分支过程。

> [!NOTE] 定义 4.15（Poisson($c$) 分支过程与灭绝概率）
> 设从单个根节点开始，每个节点独立产生服从 $\mathrm{Poisson}(c)$ 分布的子节点数（概率母函数 $g(s)=\sum_{k\ge 0} e^{-c}\frac{c^k}{k!}s^k = e^{c(s-1)}$）。称该分支过程在有限代内终止的概率 $q=q(c)\in(0,1]$ 为**灭绝概率**（extinction probability），它恰好是不动点方程
>
> $$
> q = e^{c(q-1)} \tag{4.7}
> $$
>
> 在 $[0,1]$ 上的最小非负根；定义存活概率 $\zeta(c) \coloneqq 1 - q(c)$。

检查凸函数 $\phi(s)\coloneqq e^{c(s-1)}-s$：$\phi(0)=e^{-c}>0$，$\phi(1)=0$，$\phi'(1)=c-1$。当 $c\le 1$ 时 $\phi(s)$ 在 $[0,1)$ 严格为正，唯一根为 $q=1$（必然灭绝，$\zeta(c)=0$）；当 $c>1$ 时 $\phi'(1)>0$，在 $(0,1)$ 内存在唯一灭绝根 $q(c)<1$，从而 $\zeta(c)>0$。

> [!IMPORTANT] 定理 4.16（Erdős–Rényi 巨分支相变定理）
> 设 $c>0$ 为固定常数，记 $L_1(G)\ge L_2(G)$ 分别为 $G(n, c/n)$ 中最大与第二大连通分量的顶点数。以概率 $1-o(1)$（即渐近几乎必然）成立：
>
> 1. **亚临界相（$c<1$）**：所有连通分量均很小，存在常数 $A(c)>0$ 使得 $L_1(G)\le A(c)\ln n$。
> 2. **超临界相（$c>1$）**：存在唯一占据正比例顶点的**巨分支**，满足
>
> $$
> L_1(G) = \bigl(\zeta(c) + o(1)\bigr)n,
>     \qquad
>     L_2(G) = O(\ln n),
> $$
>
>   其中 $\zeta(c)=1-q(c)>0$ 为定义 4.15 的存活概率。
>
> （在临界窗口 $c=1$ 处，$L_1(G)=\Theta_p(n^{2/3})$。）

**证明.** 采用广度优先（BFS）探索随机游走刻画单个顶点 $v$ 所在连通分量 $C(v)$ 的规模：初始活跃队列 $Q_0=\{v\}$、已探索集 $E_0=\emptyset$。第 $t\ge 1$ 步若 $Q_{t-1}\neq\emptyset$，弹出队首点 $u_t$，将 $u_t$ 在未访问点集 $U_{t-1}\coloneqq V\setminus(E_{t-1}\cup Q_{t-1})$ 中的全部新邻点入队，记新增数为 $X_t$；条件于前 $t-1$ 步的历史 $\mathcal{F}_{t-1}$，$X_t\sim \mathrm{Bin}(|U_{t-1}|, p)$。在队列尚未清空前，队列大小满足递推 $|Q_t| = |Q_{t-1}| + X_t - 1$，探索恰在首次归零时刻 $T=\inf\{t\ge 1 : |Q_t|=0\}$ 终止，且 $|C(v)| = T$。由此可见，事件 $\{|C(v)|\ge k\}=\{T\ge k\}$ 上 $X_1,\dots,X_k$ 皆有定义，它等价于对所有 $1\le t\le k-1$ 均有 $\sum_{j=1}^t X_j \ge t$，并且必有 $\sum_{j=1}^k X_j = |Q_k|+k-1\ge k-1$；特别地，在事件 $\{|C(v)|=k\}$ 上恰有 $\sum_{j=1}^k X_j = k-1$。

**预备（乘法 Chernoff 界）**。先给出一组供本证明调用的自洽尾界：设 $Y_1,\dots,Y_N\in\{0,1\}$ 相互独立且 $\mathbb{P}(Y_i=1)=p_i$，记 $Z=\sum_{i=1}^N Y_i$ 与 $\mu=\mathbb{E}[Z]=\sum_{i=1}^N p_i>0$。对任意 $t\in{\mathbb{R}}$，由 $1+u\le e^u$ 得 $\mathbb{E}[e^{tY_i}]=1+(e^t-1)p_i\le\exp((e^t-1)p_i)$，独立性给出 $\mathbb{E}[e^{tZ}]\le\exp((e^t-1)\mu)$。对上尾（$\delta>0$），取 $e^t=1+\delta$（$t>0$），由 Markov 不等式及初等界 $(1+\delta)\ln(1+\delta)-\delta\ge \frac{\delta^2}{2+\delta}$（求二阶导易验非负）得

$$
\begin{aligned}
\mathbb{P}\bigl(Z\ge (1+\delta)\mu\bigr)
  &\le \frac{\mathbb{E}[e^{tZ}]}{(1+\delta)^{(1+\delta)\mu}} \\
  &\le \exp\!\Bigl(-\bigl((1+\delta)\ln(1+\delta)-\delta\bigr)\mu\Bigr) \\
  &\le \exp\!\left(-\frac{\delta^2}{2+\delta}\mu\right).
\end{aligned}
$$

对下尾（$\delta\in(0,1)$），取 $e^t=1-\delta$（$t<0$），同理由 Markov 不等式及 $(1-\delta)\ln(1-\delta)+\delta\ge \frac{\delta^2}{2}$ 得 $\mathbb{P}\bigl(Z\le (1-\delta)\mu\bigr)\le \exp\bigl(-\frac{\delta^2}{2}\mu\bigr)$。

**(1) 亚临界相（$c<1$）**。构造独立同分布耦合上界序列 $\widetilde{X}_1,\widetilde{X}_2,\dots\sim\mathrm{Bin}(n,c/n)$：在 $t\le T$ 时将 $X_t$ 补足 $n-|U_{t-1}|$ 次独立 $\mathrm{Bern}(c/n)$ 试验使 $X_t\le\widetilde{X}_t$，在 $t>T$ 时继续独立采样。记 $Z_k\coloneqq\sum_{j=1}^k\widetilde{X}_j\sim\mathrm{Bin}(kn, c/n)$，其均值 $\mathbb{E}[Z_k]=ck$，且事件 $\{|C(v)|\ge k\}$ 蕴含 $Z_k\ge\sum_{j=1}^k X_j\ge k-1$。应用乘法 Chernoff 上界（$\mathbb{P}(Z_k\ge (1+\delta)ck)\le \exp(-\frac{\delta^2}{2+\delta}ck)$，对充分大的 $k$ 取 $\delta=\frac{k-1}{ck}-1>0$）：

$$
\mathbb{P}\bigl(|C(v)|\ge k\bigr)
  \le \mathbb{P}(Z_k\ge k-1)
  \le \exp\!\left(-\frac{(1-c)^2}{2c + (1-c)}k + O(1)\right)
  = \exp\bigl(-\eta(c) k + O(1)\bigr),
$$

其中 $\eta(c)\coloneqq\frac{(1-c)^2}{1+c}>0$。取 $k \coloneqq \lceil \frac{2}{\eta(c)}\ln n\rceil$，对全部 $n$ 个顶点作并界得 $\mathbb{P}(L_1(G)\ge k) \le n\cdot O(n^{-2}) = O(n^{-1})\to 0$。

**(2) 超临界相（$c>1$）的耦合与巨分支唯一性**。记 $k_- \coloneqq \lceil B\ln n\rceil$（$B$ 充分大）与 $k_+ \coloneqq \lceil n^{2/3}\rceil$，分三步建立相变骨架：

- **第一步（排除中间规模分量）**：令 $m\coloneqq n-k_+$，当 $n$ 充分大时 $c'\coloneqq c m/n = c(1-k_+/n) > 1$。对固定顶点 $v$ 与 $k\in[k_-, k_+]$，按历史 $\mathcal{F}_{t-1}$ 逐步构造独立同分布下界序列 $Y_1,\dots,Y_k\sim\mathrm{Bin}(m, c/n)$：在第 $t$ 步，若 $Q_{t-1}\neq\emptyset$ 且 $|U_{t-1}|\ge m$，则从 $U_{t-1}$ 中确定性地选取大小为 $m$ 的子集 $W_{t-1}$，令 $Y_t$ 为 $u_t$ 连向 $W_{t-1}$ 的边数，于是 $Y_t\le X_t$ 且条件于 $\mathcal{F}_{t-1}$ 服从 $\mathrm{Bin}(m,c/n)$；若 $Q_{t-1}=\emptyset$ 或 $|U_{t-1}|<m$，则直接独立采样 $Y_t\sim\mathrm{Bin}(m,c/n)$。因为两种分支的条件分布相同，故 $Y_1,\dots,Y_k$ 严格独立同分布，其和 $S_k^-\coloneqq\sum_{t=1}^k Y_t\sim\mathrm{Bin}(km, c/n)$ 且 $\mathbb{E}[S_k^-]=c'k$。若事件 $\{|C(v)|=k\}$ 发生，则对一切 $1\le t\le k$ 均有 $Q_{t-1}\neq\emptyset$ 且 $|E_{t-1}\cup Q_{t-1}|\le |C(v)|=k\le k_+$，从而 $|U_{t-1}|\ge m$ 恒成立，迫使每步皆有 $Y_t\le X_t$，因此 $S_k^-\le \sum_{t=1}^k X_t = k-1$。这给出无条件事件包含 $\{|C(v)|=k\}\subseteq\{S_k^-\le k-1\}$。对 $S_k^-$ 应用下尾 Chernoff 界（取 $\delta=(c'-1)/c'$），立得 $\mathbb{P}(|C(v)|=k)\le \mathbb{P}(S_k^-\le k)\le \exp\bigl(-\frac{(c'-1)^2}{2c'}k\bigr)$；取 $B$ 充分大便使 $n\sum_{k=k_-}^{k_+}\mathbb{P}(|C(v)|=k) = o(1)$。因此以 $1-o(1)$ 概率，全图*没有任何*规模落于 $[k_-, k_+]$ 的分量。
- **第二步（“洒边”保证大分量唯一）**：将 $G(n,p)$ 视为 $G_1\cup G_2$，其中 $G_1\sim G(n,p_1)$ 取 $p_1 = \frac{c-\varepsilon_n}{n}$（$\varepsilon_n=n^{-1/4}$），再独立洒入极稀疏边集 $G_2\sim G(n,p_2)$（$p_2\approx \frac{\varepsilon_n}{n}$）使 $1-(1-p_1)(1-p_2)=p$。由第一步，$G_1$ 的大分量均至少含 $k_+=n^{2/3}$ 个顶点（至多 $n^{1/3}$ 个大分量）。任意两个不相交大分量在 $G_2$ 中完全无边相连的概率至多为 $(1-p_2)^{k_+^2} \le \exp\bigl(-n^{-5/4}\cdot n^{4/3}\bigr) = \exp(-n^{1/12})$。对至多 $\binom{n^{1/3}}{2}$ 对大分量作并界，以 $1-o(1)$ 概率 $G_1$ 的所有大分量被 $G_2$ 合并为同一个连通分量。同时，将 $G_1$ 的每个小分量（大小 $<k_-$，至多 $n$ 个）视作超顶点，任意两超顶点间在 $G_2$ 中连边的概率至多为 $k_-^2 p_2=O\bigl((\ln n)^2 n^{-5/4}\bigr)$ 且不同无序超顶点对连边相互独立，故 $G_2$ 将任意 $6$ 个小分量连成生成树的期望数至多 $\binom{n}{6}\cdot 6^4(k_-^2 p_2)^5=O\bigl((\ln n)^{10}n^{-1/4}\bigr)\to 0$；由此以 $1-o(1)$ 概率，任意不含 $G_1$ 大分量的 $G$-分量至多由 $5$ 个 $G_1$ 小分量拼成，规模不超过 $5k_- < k_+$。再对 $G$ 自身应用第一步排除 $[k_-,k_+]$ 分量，即证 $G$ 至多含一个规模超过 $k_-$ 的大分量，余下分量全不超过 $k_-=O(\ln n)$。
- **第三步（锁定巨分支比例 $\zeta(c)$）**：记 $W$ 为属于小分量（$|C(v)|\le k_-$）的顶点数。从 $v$ 开始探索，一旦队列清空或已发现的顶点数超过 $k_-$ 即停止。这样至多探索 $k_-$ 步，且每步开始时只发现了 $O(\ln n)$ 个顶点。因此，每步二项分布 $\mathrm{Bin}(n-O(\ln n), c/n)$ 与 $\mathrm{Poisson}(c)$ 的总变差距离为 $O(\frac{\ln n}{n})$，步内总耦合误差 $O(\frac{\ln^2 n}{n})\to 0$，从而每个顶点属于小分量的概率 $\mathbb{P}(|C(v)|\le k_-)\to q(c)$，即 $\mathbb{E}[W] = (q(c)+o(1))n$。对两个不同顶点 $u,v$，以 $|C(u)|\le k_-$ 为条件，则由对称性，$v\in C(u)$ 的概率至多为 $k_-/(n-1)$。给定这个小分量后，余下 $n-|C(u)|$ 个顶点间的边仍各自独立以概率 $c/n$ 出现，故对其上的 $v$ 应用同一耦合，属于小分量的概率仍为 $q(c)+o(1)$。于是 $\mathbb{E}[W^2] = \bigl(q(c)^2 + o(1)\bigr)n^2$，即 $\operatorname{Var}(W)=o(n^2)$。由 Chebyshev 不等式即证 $W=(q(c)+o_p(1))n$。因 $q(c)<1$，以高概率有 $n-W>0$，结合第二步的唯一性得 $L_1(G)=n-W = \bigl(1-q(c)+o_p(1)\bigr)n = \bigl(\zeta(c)+o_p(1)\bigr)n$。 $\blacksquare$

#### 例 4.17（连通性临界窗标定与超临界存活概率数值对照）

在定理 4.14 中，当 $c=0$（即恰取 $p=\frac{\ln n}{n}$）时，极限连通概率仅约为 $e^{-1}\approx 0.3679$，远未达到高概率连通；要使极限连通概率恰为 $1/2$，需取 $c = -\ln(\ln 2)\approx 0.3665$，仅比 $c=0$ 高出 $\frac{0.3665}{n}$ 的微小窗口。另一方面，在定理 4.16 中对 (4.7) 作不动点迭代 $q_{t+1}=e^{c(q_t-1)}$：当 $c=1.2$ 时得 $\zeta(1.2)\approx 0.3137$；当 $c=1.5$ 时 $\zeta(1.5)\approx 0.5828$；当 $c=2.0$ 时 $\zeta(2.0)\approx 0.7968$——平均度刚翻倍至 $2$，巨分支便已包含全图近 $80\%$ 的顶点。

## 4.4 算法实现：Rust 实现 Moser–Tardos 求解器与随机图相变扫描

本节用零外部依赖的 Rust 2021 实现本章两大算法与相变核心，全程使用确定性 `xorshift64` 伪随机源以确保每次运行逐字节复现：

1. **Moser–Tardos 局部重采样求解 $k$-SAT**：在 $n=60$ 个布尔变量上构造 $m=60$ 条循环滑动窗口 $5$-SAT 子句（第 $i$ 条子句覆盖变量 $i,\dots,i+4\bmod 60$，符号随机固定），每条子句恰与 $d=8$ 条其他子句共享变量。验证对称 LLL 条件 $e\cdot 2^{-5}\cdot 9 \approx 0.764 < 1$，定理 4.12 给出总期望重采样上界 $60\cdot\frac{1/9}{8/9}=7.5$ 次；独立执行 $200$ 轮求解，统计实测平均重采样步数与 $100\%$ 满足率。
2. **精确几何跳跃采样 + 并查集扫描 $G(n,c/n)$ 巨分支相变**：在 $n=4000$ 顶点上，用精确几何跳跃法以 $O(cn)$ 复杂度生成稀疏 $G(n,c/n)$，经带路径压缩的并查集读出 $L_1(G)/n$ 与 $L_2(G)$，并与数值求解 $q=e^{c(q-1)}$ 所得理论曲线 $\zeta(c)=1-q$ 逐点核验。

### Rust Moser–Tardos k-SAT 求解器与 G(n, c/n) 巨分支相变

```rust
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn f64(&mut self) -> f64 {
        // 生成严格落于 (0, 1) 的双精度随机数
        let v = (self.next_u64() >> 12) as f64;
        (v + 0.5) / ((1u64 << 52) as f64)
    }
    fn bit(&mut self) -> bool {
        (self.next_u64() & 1) == 1
    }
}

struct Dsu {
    parent: Vec<usize>,
    size: Vec<usize>,
}

impl Dsu {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect(), size: vec![1; n] }
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let p = self.parent[x];
            self.parent[x] = self.parent[p];
            x = p;
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) {
        let (mut ra, mut rb) = (self.find(a), self.find(b));
        if ra == rb { return; }
        if self.size[ra] < self.size[rb] {
            std::mem::swap(&mut ra, &mut rb);
        }
        self.parent[rb] = ra;
        self.size[ra] += self.size[rb];
    }
}

fn moser_tardos_demo() {
    let (n, k, trials) = (60usize, 5usize, 200usize);
    let mut rng = Rng(20250401);
    // 生成 60 条滑动窗口 5-SAT 子句, 每条依赖度 d=8
    let mut clauses = Vec::with_capacity(n);
    for i in 0..n {
        let mut lits = [(0usize, false); 5];
        for j in 0..k {
            lits[j] = ((i + j) % n, rng.bit());
        }
        clauses.push(lits);
    }
    let lll_lhs = std::f64::consts::E * 9.0 / 32.0;
    let theo_ub = (n as f64) * (1.0 / 9.0) / (8.0 / 9.0);
    assert!(lll_lhs < 1.0);

    let mut total_resamples = 0usize;
    let mut max_resamples = 0usize;
    for _ in 0..trials {
        let mut val = vec![false; n];
        for x in &mut val { *x = rng.bit(); }
        let mut steps = 0usize;
        loop {
            let mut bad = None;
            for (ci, cl) in clauses.iter().enumerate() {
                if cl.iter().all(|&(v, s)| val[v] != s) {
                    bad = Some(ci);
                    break;
                }
            }
            match bad {
                None => break,
                Some(ci) => {
                    for &(v, _) in &clauses[ci] {
                        val[v] = rng.bit();
                    }
                    steps += 1;
                }
            }
        }
        // 核验停机输出确为满足赋值
        for cl in &clauses {
            assert!(cl.iter().any(|&(v, s)| val[v] == s));
        }
        total_resamples += steps;
        max_resamples = max_resamples.max(steps);
    }
    let avg = (total_resamples as f64) / (trials as f64);
    assert!(avg < theo_ub);
    println!("=== Moser-Tardos 5-SAT (n=60, d=8) ===");
    println!(
        "avg_resamp={:.2}, max={}, MT_ub={:.2}",
        avg, max_resamples, theo_ub
    );
}

fn theoretical_zeta(c: f64) -> f64 {
    if c <= 1.0 { return 0.0; }
    let mut q = 0.05f64;
    for _ in 0..200 { q = (c * (q - 1.0)).exp(); }
    1.0 - q
}

fn scan_giant_component() {
    let (n, reps) = (4000usize, 8usize);
    let total_pairs = n * (n - 1) / 2;
    let mut rng = Rng(20250402);
    println!("=== G(n, c/n) Giant Phase (n=4000) ===");
    println!("  c  |  L1/n  | zeta(c) |  L2_avg");
    for &c in &[0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0] {
        let p = c / (n as f64);
        let log1p = (1.0 - p).ln();
        let (mut l1_sum, mut l2_sum) = (0.0, 0.0);
        for _ in 0..reps {
            let mut dsu = Dsu::new(n);
            // 精确几何跳跃采样稀疏 G(n,p)
            let mut idx = 0usize;
            let mut u = 0usize;
            let mut row_start = 0usize;
            loop {
                let gap = (rng.f64().ln() / log1p).floor();
                idx += (gap as usize) + 1;
                if idx > total_pairs { break; }
                let pos = idx - 1;
                while row_start + (n - 1 - u) <= pos {
                    row_start += n - 1 - u;
                    u += 1;
                }
                let v = u + 1 + (pos - row_start);
                dsu.union(u, v);
            }
            let (mut b1, mut b2) = (0usize, 0usize);
            for i in 0..n {
                if dsu.parent[i] == i {
                    let s = dsu.size[i];
                    if s > b1 { b2 = b1; b1 = s; }
                    else if s > b2 { b2 = s; }
                }
            }
            l1_sum += (b1 as f64) / (n as f64);
            l2_sum += b2 as f64;
        }
        let emp = l1_sum / (reps as f64);
        let l2 = l2_sum / (reps as f64);
        let zeta = theoretical_zeta(c);
        if c <= 0.8 { assert!(emp < 0.03); }
        if c >= 1.5 { assert!((emp - zeta).abs() < 0.03); }
        println!(
            "{:4.1} | {:6.4} | {:7.4} | {:7.1}",
            c, emp, zeta, l2
        );
    }
}

fn main() {
    moser_tardos_demo();
    scan_giant_component();
}
```

**实际运行输出与解读**：

```text
=== Moser-Tardos 5-SAT (n=60, d=8) ===
avg_resamp=2.26, max=7, MT_ub=7.50
=== G(n, c/n) Giant Phase (n=4000) ===
  c  |  L1/n  | zeta(c) |  L2_avg
 0.5 | 0.0039 |  0.0000 |    12.8
 0.8 | 0.0132 |  0.0000 |    35.6
 1.0 | 0.0452 |  0.0000 |    87.6
 1.2 | 0.3213 |  0.3137 |    55.2
 1.5 | 0.5757 |  0.5828 |    21.5
 2.0 | 0.8023 |  0.7968 |     8.6
 3.0 | 0.9427 |  0.9405 |     3.6
```

实测结果与理论断言高度贴合：在 Moser–Tardos $5$-SAT 实验中，$200$ 次独立运行 $100\%$ 迅速收敛至满足赋值，实测平均重采样次数仅 $2.26$ 次（最大 $7$ 次），严格低于定理 4.12 的理论期望上界 $7.50$；在 $n=4000$ 的随机图相变扫描中，$c=0.5, 0.8$ 时最大分量占比微乎其微，$c=1.0$ 处出现临界涨落（且第二大分量 $L_2$ 同步达峰 $87.6$），而跨过 $c=1$ 后 $L_1/n$ 精确贴合分支存活曲线 $\zeta(c)$（$c=1.5, 2.0, 3.0$ 误差均低于 $10^{-2}$），同时 $L_2$ 迅速回落至 $O(\ln n)$，直观见证了巨分支的唯一性。

> [!NOTE] 多维视角与跨卷贯通：概率方法在图论、算法与伪随机中的辐射
> 本章的概率方法与本书其他章节存在紧密联系：
>
> 1. **随机化算法与去随机化接口**：例 4.6 的条件期望法展示了将一阶矩存在性转为确定性算法的通用模板，而 Moser–Tardos 算法将非构造性的 LLL 转化为局部重采样算法；第 5 章性质检测与第 14 章的随机复杂度类 $\mathsf{BPP}/\mathsf{RP}$ 与局部可检验证明（PCP）将进一步量化随机比特的节省与伪随机替代。
> 2. **谱图论与扩展图接口**：第 6 章将揭示随机 $d$-正则图以高概率成为近乎最优的谱扩展图，并与这里 $G(n,p)$ 的连通性、割集中现象共享同一套 Chernoff 与并界技术。
> 3. **统计物理与相变接口**：随机图 $G(n,c/n)$ 在 $c=1$ 的巨分支涌现，正是渗流理论与平均场相变的离散原型，而临界窗 $p=\frac{\ln n+c}{n}$ 的双指数极值分布 $e^{-e^{-c}}$（Gumbel 分布）与卷七第 1 章的大数律及 Poisson 逼近遥相呼应。

## 本章习题

1. **4.1** **[基础]**  设 $X$ 为 $G(n,p)$ 中孤立顶点的个数（$0<p<1$）。验证任意两互异顶点 $u,v$ 的孤立指示变量 $\mathbf{1}_{A_u}, \mathbf{1}_{A_v}$ 呈严格正相关，计算精确协方差 $\operatorname{Cov}(\mathbf{1}_{A_u}, \mathbf{1}_{A_v})$ 与相对方差 $\operatorname{Var}(X)/(\mathbb{E}[X])^2$。
2. **4.2** **[基础]**  求 $G(n,p)$ 中 $4$-团 $K_4$ 的期望数 $\mathbb{E}[X_{K_4}]$，并运用一阶矩与二阶矩方法证明 $G(n,p)$ 包含 $K_4$ 的阈值函数为 $p^*(n)=n^{-2/3}$（需按两个 $K_4$ 共享 $2$ 点或 $3$ 点两种重叠情形分别控制 $\Delta/\mu^2$）。
3. **4.3** **[进阶]**  设 $G(n, c/n)$ 中 $c>0$ 为固定常数，记 $X$ 为孤立顶点数。用二阶矩方法严格证明孤立顶点占比 $X/n$ 依概率收敛至 $e^{-c}$（即对任意 $\varepsilon>0$ 有 $\mathbb{P}(|X/n - e^{-c}| > \varepsilon)\to 0$）。
4. **4.4** **[进阶]**  利用删除法改进定理 4.3 的 Ramsey 下界：在 $K_n$ 的均匀红蓝边着色中，从每一个单色 $k$-团里任意删去 $1$ 个顶点，证明对任意正整数 $n$ 均有 $R(k,k) > n - \binom{n}{k} 2^{1-\binom{k}{2}}$，并对 $n$ 优化以确定所得下界较一阶矩改进的常数倍因子。
5. **4.5** **[挑战]**  证明图着色的 LLL 局部条件：设图 $G$ 的每个顶点 $v$ 附带一个大小为 $L$ 的颜色列表 $C(v)$，且每种颜色 $c\in C(v)$ 至多在 $v$ 的 $D$ 个邻点的列表中出现（不限制图的最大度 $\Delta$）。利用推论 4.9 证明：只要 $L \ge 2e D$，便存在从每个列表 $C(v)$ 中选出一色的合法列表着色（进而当每个顶点独立均匀随机选色时，Moser–Tardos 重采样算法可在 $O(|E|)$ 期望步内找出该着色）。
6. **4.6** **[编程]**  编写自包含 Rust 2021 程序（使用确定性 `xorshift64` 伪随机源与并查集）：(1) 在 $n=400$ 顶点上扫描连通性临界窗 $p=(\ln n + c)/n$（$c\in\{-2,-1,0,1,2,3\}$），每个 $c$ 独立采样 $250$ 张随机图，统计实测连通概率并与定理 4.14 的理论极限 $e^{-e^{-c}}$ 对比；(2) 计算 $p=\frac{\ln n}{n}$ 下两顶点孤立分量的精确期望 $\binom{n}{2}p(1-p)^{2n-4}$（对 $n=2^8, 2^{10}, 2^{12}, 2^{14}$），用 `assert` 验证其按 $O(\frac{\ln n}{n})$ 单调衰减至零。
