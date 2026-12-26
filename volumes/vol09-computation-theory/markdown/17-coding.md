# 第 17 章 信息论、信源/信道编码与现代纠错码

> [!TIP] 冗余的压缩与重构：通信数学的双重极限
> 可靠通信面临一对表面矛盾的工程诉求：信源编码旨在去除消息中的统计冗余，将表示长度压至极限；信道编码则主动引入受控的代数或图结构冗余，使接收端能在噪声干扰后还原原文。信息论与编码理论沿三条互补主线刻画了这两类极限：
>
> 1. **随机噪声下的信息论极限**（Shannon 范式）：无记忆信源的不可压缩下界由 Shannon 熵 $H(X)$ 决定，而无记忆信道可靠传输的速率上界由互信息最大值——信道容量 $C=\max I(X;Y)$——精确刻画。高维大数定律（渐近均分性）保证随机典型序列几乎占满全部概率质量。
> 2. **最坏对抗噪声下的代数几何**（Hamming 范式）：当错误由最坏敌手而非随机噪声注入时，纠错能力受最小距离 $d$ 支配。Reed–Solomon 码借有限域多项式求值达到 Singleton 上界；Berlekamp–Welch 线性化在 $d/2$ 半径内高效唯一译码，而 Guruswami–Sudan 二元重数插值以允许输出有界候选列表为代价，突破 $d/2$ 半径限制并达到 $1-\sqrt{R}$。
> 3. **逼近容量的现代图码与极化构造**：LDPC 稀疏奇偶校验码借助 Tanner 图上的局部信念传播逼近 Shannon 极限；Polar 码则利用递归线性变换诱导的鞅极化现象，首次给出可严格证明达容且 $O(N\log N)$ 译码的显式构造；而局部可译码进一步追问“仅读常数个坐标能否恢复单个信息位”。
>
> 本章贯通信息论与现代代数、图论纠错码，并在 Python (NumPy) 中实现 $\mathbb{F}_{257}$ Reed–Solomon 满载译码与 LDPC 信念传播实验。

## 17.1 Shannon 熵、无损压缩与信道容量编码定理

信息论以概率分布的不确定度为核心不变量。约定本章所有对数 $\log$ 均以 $2$ 为底（单位：比特，与卷七第 6 章的自然对数 $\ln$／奈特口径相差 $\ln 2$ 倍，故 Pinsker 不等式等常数须相应换算），且连续延拓 $0\log 0 \coloneqq 0$。

> [!NOTE] 定义 17.1（Shannon 熵、相对熵与互信息）
> 设离散随机变量 $X,Y$ 取值于有限集 $\mathcal{X},\mathcal{Y}$，联合分布为 $p(x,y)$，边缘分布为 $p(x), p(y)$。定义 $X$ 的**Shannon 熵**、条件熵、相对熵（Kullback–Leibler 散度）与**互信息**分别为
>
> $$
> \begin{aligned}
> H(X) &\coloneqq -\sum_{x\in\mathcal{X}} p(x)\log p(x), \\
>   H(X\mid Y) &\coloneqq -\sum_{x,y} p(x,y)\log p(x\mid y), \\
>   D_{\mathrm{KL}}(p\|q) &\coloneqq \sum_{x\in\mathcal{X}} p(x)\log\frac{p(x)}{q(x)}, \\
>   I(X;Y) &\coloneqq H(X) - H(X\mid Y) = D_{\mathrm{KL}}\bigl(p(x,y)\,\|\,p(x)p(y)\bigr).
> \end{aligned}
> $$
>
> 对 $p\in[0,1]$，记二元熵函数 $h_2(p)\coloneqq-p\log p-(1-p)\log(1-p)$；对 $q\ge 2$ 元字母表与 $x\in[0,1]$，记 $q$-元熵函数 $H_q(x) \coloneqq x\log_q(q-1) - x\log_q x - (1-x)\log_q(1-x)$。

由 $\ln u \le u-1$（$u>0$，当且仅当 $u=1$ 取等），立得 Gibbs 不等式 $D_{\mathrm{KL}}(p\|q) = -\frac{1}{\ln 2}\sum_{p(x)>0} p(x)\ln\frac{q(x)}{p(x)} \ge \frac{1}{\ln 2}\sum_{p(x)>0}\bigl(p(x)-q(x)\bigr) \ge 0$，从而 $I(X;Y)\ge 0$ 且 $H(X)\le \log|\mathcal{X}|$。无损定长或变长压缩要求拼接后的比特流可无歧义切分，其中最简明的一类是**前缀码**（prefix code）：没有任何码字是另一码字的真前缀（等价于将各码字置于完全二叉树的互不为祖先的叶节点上）。

> [!IMPORTANT] 定理 17.2（Kraft 不等式与 Shannon 信源编码定理）
> 设信源符号集 $\mathcal{X}=\{1,\dots,m\}$（$m\ge 2$）的概率分布为 $p=(p_1,\dots,p_m)$（$p_i>0$）。
>
> 1. **Kraft 不等式**：存在码长为 $(\ell_1,\dots,\ell_m)\in{\mathbb{N}}_+^m$ 的二元前缀码，当且仅当
>
> $$
> \sum_{i=1}^{m} 2^{-\ell_i} \le 1. \tag{17.1}
> $$
> 2. **无损压缩极限**：任意二元前缀码的平均码长 $L \coloneqq \sum_{i=1}^m p_i \ell_i$ 满足 $L \ge H(X)$；且存在二元前缀码满足 $H(X) \le L < H(X) + 1$。对 $N$ 个独立同分布符号联合编码，最优平均每符号码长 $L_N/N$ 满足 $H(X)\le L_N/N < H(X)+1/N\to H(X)$。

**证明.** (1) 设存在二元前缀码，记最大码长 $\ell_{\max}=\max_i \ell_i$。在深度 $\ell_{\max}$ 的完全二叉树（共有 $2^{\ell_{\max}}$ 个底层叶）中，长为 $\ell_i$ 的码字节点恰覆盖 $2^{\ell_{\max}-\ell_i}$ 个底层叶。前缀性质保证各码字覆盖的底层叶两两不相交，故 $\sum_{i=1}^m 2^{\ell_{\max}-\ell_i}\le 2^{\ell_{\max}}$，两端除以 $2^{\ell_{\max}}$ 即得 (17.1)。反之，若 (17.1) 成立，将码长升序排列 $\ell_1\le\dots\le\ell_m$，令 $c_i \coloneqq \sum_{j=1}^{i-1} 2^{-\ell_j}\in[0,1)$；因 $2^{\ell_i} c_i$ 为整数，取 $c_i$ 的前 $\ell_i$ 位二进制小数作为第 $i$ 个码字，它们对应 $[0,1)$ 中两两不相交的二进区间 $[c_i, c_i+2^{-\ell_i})$，故构成合法前缀码。

(2) 设 $K \coloneqq \sum_{i=1}^m 2^{-\ell_i}\le 1$，定义辅助分布 $q_i \coloneqq 2^{-\ell_i}/K$。则 $\ell_i = -\log q_i - \log K$，于是

$$
L - H(X) = \sum_{i=1}^m p_i \log\frac{p_i}{q_i} - \log K
  = D_{\mathrm{KL}}(p\|q) + \log\frac{1}{K} \ge 0.
$$

对可达性，取 Shannon 码长 $\ell_i \coloneqq \lceil -\log p_i \rceil$，则 $2^{-\ell_i}\le p_i$，故 $\sum_i 2^{-\ell_i}\le \sum_i p_i = 1$，由 (1) 存在对应前缀码；且 $\ell_i < -\log p_i + 1$ 推出 $L < H(X)+1$。对 $N$ 联符号块 $X^N$，$H(X^N)=N H(X)$，除以 $N$ 即得渐近极限。 $\blacksquare$

> [!IMPORTANT] 命题 17.3（Huffman 贪心编码的最优性）
> 设信源概率按降序排列为 $p_1\ge p_2\ge\dots\ge p_m > 0$（$m\ge 2$）。将最轻两符号合并为权 $p_{m-1}+p_m$ 的新符号，递归构造 $m-1$ 元最优前缀码树，再把合并叶分裂为原两符号的一对兄弟叶（码长各增 $1$），所得二元前缀码在所有 $m$ 元前缀码中使平均码长 $\sum_{i=1}^m p_i\ell_i$ 达到全局最小。

**证明.** 对 $m$ 归纳；$m=2$ 时 $\{0,1\}$ 显然最优。设 $m\ge 3$，任取一棵最优前缀码树 $T^*$：

1. $T^*$ 必无仅含单子的内部节点（否则将该子节点上提一层，所有后代叶深度减 $1$，总平均码长严格下降）。故最深层 $\ell_{\max}$ 至少有一对兄弟叶，设为符号 $u,v$。
2. 若 $\{u,v\}\neq\{m-1,m\}$，则有 $p_u\ge p_{m-1}, p_v\ge p_m$（必要时互换 $u,v$）且 $\ell_u=\ell_v=\ell_{\max}\ge \max(\ell_{m-1},\ell_m)$。将 $u$ 与 $m-1$、$v$ 与 $m$ 在树中互换位置，平均码长变化量 $(p_{m-1}-p_u)(\ell_{\max}-\ell_{m-1}) + (p_m-p_v)(\ell_{\max}-\ell_m)\le 0$，故存在一棵最优树 $T^{**}$ 使 $m-1$ 与 $m$ 恰为最深层的兄弟叶。
3. 将 $T^{**}$ 中 $m-1$ 与 $m$ 的公共父节点收缩为权 $p_{m-1}+p_m$ 的新叶，得 $m-1$ 元树 $T'$，其平均码长满足 $L(T^{**}) = L(T') + (p_{m-1}+p_m)$。由于常数项 $p_{m-1}+p_m$ 与树形无关，由归纳假设 $T'$ 为 $m-1$ 元最优树即迫使展开后的树全局最优。 $\blacksquare$

#### 例 17.4（三符号信源的单符号与双符号分块 Huffman 压缩）

设独立同分布信源取值 $\{A,B,C\}$，概率为 $(0.6, 0.3, 0.1)$，信源熵为 $H(X) = -0.6\log 0.6 - 0.3\log 0.3 - 0.1\log 0.1 \approx 1.2955\text{ bit}$。单符号最优 Huffman 码为 $A\mapsto 0, B\mapsto 10, C\mapsto 11$，平均码长 $1.40\text{ bit}$（冗余 $0.1045\text{ bit}$）。若每两个符号合并编码，全部 $9$ 个符号对的百分权重依次为 $(36, 18, 6, 18, 9, 3, 6, 3, 1)$；Huffman 反复合并两最小权，历次产生的内部节点权依次为 $4, 7, 12, 16, 28, 36, 64, 100$，总加权码长为各内部节点权和 $267$（即每对平均 $2.67\text{ bit}$），折合单符号平均码长降至 $1.335\text{ bit}$，单符号冗余已削减逾六成。

转向含噪信道。一个**离散无记忆信道**（DMC）由输入字母表 $\mathcal{X}$、输出字母表 $\mathcal{Y}$ 与转移概率矩阵 $W(y\mid x)$ 定义，其 $n$ 次独立使用满足 $W^n(y^n\mid x^n)=\prod_{i=1}^n W(y_i\mid x_i)$。最核心的两类二元信道是：以概率 $p\in[0,1/2)$ 独立翻转每比特的**二元对称信道** $\mathrm{BSC}_p$，以及以概率 $\varepsilon\in[0,1)$ 独立将每比特变为未知符号 $\perp$（**擦除**，erasure）的二元擦除信道 $\mathrm{BEC}_\varepsilon$。高维独立随机序列的测度集中由下述引理刻画。

> [!IMPORTANT] 引理 17.5（渐近均分性（AEP）与典型集）
> 设 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} p$，$H=H(X_1)$。对任意 $\varepsilon>0$，定义 $\varepsilon$-典型集
>
> $$
> A_\varepsilon^{(n)} \coloneqq \Bigl\{x^n\in\mathcal{X}^n : 2^{-n(H+\varepsilon)} \le p(x^n) \le 2^{-n(H-\varepsilon)}\Bigr\}.
> $$
>
> 则当 $n\to\infty$ 时：(1) $\mathbb{P}(X^n\in A_\varepsilon^{(n)})\to 1$；(2) $|A_\varepsilon^{(n)}|\le 2^{n(H+\varepsilon)}$；(3) 对充分大的 $n$ 有 $|A_\varepsilon^{(n)}|\ge (1-\varepsilon)2^{n(H-\varepsilon)}$。

**证明.** 记 $Z_i \coloneqq -\log p(X_i)$，则 $Z_1,\dots,Z_n$ 独立同分布且 $\mathbb{E}[Z_i]=H$、$\operatorname{Var}(Z_i)<\infty$。由弱大数定律，$-\frac{1}{n}\log p(X^n) = \frac{1}{n}\sum_{i=1}^n Z_i \xrightarrow{\mathbb{P}} H$，等价于 $\mathbb{P}\bigl(\bigl|-\frac{1}{n}\log p(X^n)-H\bigr|\le\varepsilon\bigr)\to 1$，即 (1)。对于 (2)，$1 \ge \sum_{x^n\in A_\varepsilon^{(n)}} p(x^n) \ge |A_\varepsilon^{(n)}|\cdot 2^{-n(H+\varepsilon)}$，立得 $|A_\varepsilon^{(n)}|\le 2^{n(H+\varepsilon)}$。对充分大的 $n$ 使 $\mathbb{P}(A_\varepsilon^{(n)})\ge 1-\varepsilon$，同理 $1-\varepsilon \le \sum_{x^n\in A_\varepsilon^{(n)}} p(x^n) \le |A_\varepsilon^{(n)}|\cdot 2^{-n(H-\varepsilon)}$，即得 (3)。 $\blacksquare$

AEP 揭示出：尽管噪声空间共有 $2^n$ 个二元串，但 $\mathrm{BSC}_p$ 产生的错误向量 $e^n$ 几乎必然落在以发送码字为中心、体积约 $2^{n h_2(p)}$ 的典型球壳内。只要码字总数 $2^{Rn}$ 远小于总空间与噪声球体积之比 $2^{n(1-h_2(p))}$，随机接收字同时落入另一条码字的典型球的概率便趋于零。

> [!IMPORTANT] 定理 17.6（Shannon 信道编码定理（$\mathrm{BSC}_p$ 随机编码可达性））
> 设 $\mathrm{BSC}_p$ 的翻转概率满足 $0\le p < 1/2$，其信道容量为 $C = 1 - h_2(p)$。
>
> 1. **可达性**：对任意速率 $R < 1-h_2(p)$，存在 $\gamma>0$ 与块长趋于无穷的编码-译码对 $(E_n:\{0,1\}^{\lfloor Rn\rfloor}\to\{0,1\}^n,\, D_n:\{0,1\}^n\to\{0,1\}^{\lfloor Rn\rfloor})$，使得对*每一个*消息 $m$，最大译码错误率满足 $\mathbb{P}_{e\sim\mathrm{BSC}_p}\bigl(D_n(E_n(m)\oplus e)\neq m\bigr)\le 2^{-\gamma n}$。
> 2. **逆定理**：对任意 DMC，其容量为 $C = \max_{p_X} I(X;Y)$（对 $\mathrm{BSC}_p$ 恰为 $1-h_2(p)$，对 $\mathrm{BEC}_\varepsilon$ 为 $1-\varepsilon$）。若速率 $R > C$，则任意编码方案的平均译码错误率下界有正数常数，不可能随 $n\to\infty$ 趋于 $0$。

**证明.** 这里给出 $\mathrm{BSC}_p$ 可达性的完整随机编码与剔除证明。因 $R < 1-h_2(p)$ 且 $h_2$ 在 $[0,1/2]$ 连续严增，可取 $\eta>0$ 使 $p+\eta < 1/2$ 且 $R' \coloneqq R + \frac{1}{n}$ 满足 $\delta \coloneqq 1 - h_2(p+\eta) - R > 0$。令 $M \coloneqq 2^{\lfloor Rn\rfloor}$。

**第一步（随机码本与典型球译码）**：独立均匀地从 $\{0,1\}^n$ 中抽取 $2M$ 个码字构成随机码本 $\mathcal{C}=\{c_1,\dots,c_{2M}\}$。给定接收字 $y\in\{0,1\}^n$，译码器 $D$ 检查半径 $r \coloneqq \lfloor (p+\eta)n \rfloor$ 的 Hamming 球 $B_2(y, r)$ 内是否恰好落有唯一码字 $c_j$；若是则输出 $j$，否则报错。

**第二步（计算期望平均错误率）**：固定消息 $j$，设发送 $c_j$ 后叠加噪声 $e\sim\mathrm{BSC}_p$ 得 $y=c_j\oplus e$。译码失败仅有两种可能：事件 $F_1 \coloneqq \{\mathrm{wt}(e) > r\}$（真实码字落出典型球），或事件 $F_2 \coloneqq \{\exists i\neq j,\ c_i\in B_2(y, r)\}$（另一随机码字撞入该球）。由 Hoeffding 不等式，$\mathbb{P}(F_1) \le e^{-2\eta^2 n}$。对于 $F_2$，因 $c_i$（$i\neq j$）与 $y=c_j\oplus e$ 相互独立且均匀分布于 $\{0,1\}^n$，结合标准熵界 $|B_2(y, r)| = \sum_{w=0}^r \binom{n}{w} \le 2^{n h_2(p+\eta)}$（验证：$1 = (q+1-q)^n \ge \sum_{w=0}^r \binom{n}{w} q^w(1-q)^{n-w} \ge q^r(1-q)^{n-r}|B_2(y,r)|$，取 $q=r/n\le p+\eta$ 即得），联合界给出

$$
\mathbb{P}(F_2) \le \sum_{i\neq j}\frac{|B_2(y,r)|}{2^n}
  < 2M \cdot 2^{n(h_2(p+\eta)-1)}
  \le 2\cdot 2^{-\delta n}.
$$

于是随机码本关于均匀消息的平均错误率期望满足

$$
\mathbb{E}_{\mathcal{C}}\!\left[\frac{1}{2M}\sum_{j=1}^{2M} P_{\mathrm{err}}(j;\mathcal{C})\right]
  \le e^{-2\eta^2 n} + 2\cdot 2^{-\delta n} \eqqcolon \varepsilon_n.
$$

**第三步（存在性与剔除转最坏消息界）**：由概率方法，必存在某个确定性码本 $\mathcal{C}^*$ 使平均错误率 $\frac{1}{2M}\sum_{j=1}^{2M} P_{\mathrm{err}}(j;\mathcal{C}^*)\le \varepsilon_n$。按 $P_{\mathrm{err}}(j;\mathcal{C}^*)$ 从小到大排序并仅保留前半部分共 $M$ 个最佳码字：若其中最大错误率超过 $2\varepsilon_n$，则后半部分全部 $M$ 个码字错误率皆超过 $2\varepsilon_n$，导致总平均大于 $\frac{1}{2}\cdot 2\varepsilon_n=\varepsilon_n$，矛盾。故留下的 $M=2^{\lfloor Rn\rfloor}$ 个码字满足对*每个*消息 $j$ 均有 $P_{\mathrm{err}}(j)\le 2\varepsilon_n \le 2^{-\gamma n}$（取 $\gamma < \min(\delta, 2\eta^2/\ln 2)$ 即可）。

一般 DMC 的可达性将 Hamming 球替换为联合典型集。对于逆定理，设均匀消息 $M\in\mathcal{M}$（$|\mathcal{M}|=2^{\lfloor Rn\rfloor}$）经编码映射为码字 $X^n$，再经无记忆信道得输出 $Y^n$，构成马尔可夫链 $M\to X^n\to Y^n$。由卷七第 6 章的数据处理不等式（换算至本卷 $\log_2$ 比特口径）先得 $I(M;Y^n)\le I(X^n;Y^n)$；尽管码字各分量 $X_1,\dots,X_n$ 一般彼此相关，但无记忆性 $W^n(y^n\mid x^n)=\prod_{i=1}^n W(y_i\mid x_i)$ 保证在给定 $X_i$ 时 $Y_i$ 条件独立于 $(Y^{i-1}, X_{\setminus i})$，结合链式法则与条件化不增熵即完成单字母化分解：

$$
\begin{aligned}
I(X^n; Y^n)
  &= H(Y^n) - H(Y^n\mid X^n) \\
  &= \sum_{i=1}^{n}\bigl(H(Y_i\mid Y^{i-1}) - H(Y_i\mid X_i)\bigr) \\
  &\le \sum_{i=1}^{n}\bigl(H(Y_i) - H(Y_i\mid X_i)\bigr)
   = \sum_{i=1}^{n} I(X_i; Y_i) \le n C.
\end{aligned}
$$

再联立卷七第 6 章的 Fano 不等式 $H(M\mid Y^n)\le h_2(P_e)+P_e\log|\mathcal{M}|$ 与恒等式 $\log|\mathcal{M}|=H(M)=I(M;Y^n)+H(M\mid Y^n)$，推出

$$
(1 - P_e)\,\frac{\log|\mathcal{M}|}{n} \le C + \frac{h_2(P_e)}{n}.
$$

当 $R > C$ 时，令 $n\to\infty$ 立得 $\liminf_{n\to\infty} P_e \ge 1 - C/R > 0$，平均译码错误率不可能趋于 $0$。 $\blacksquare$

点对点无损压缩与可靠通信之外，Shannon 信息论还向两个方向延伸：一是允许有界误差的**有损压缩**（率失真理论），二是多终端协同或含窃听者的**网络信息论**。

> [!IMPORTANT] 定理 17.7（Shannon 率失真定理（有损压缩极限））
> 设离散无记忆信源 $X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim} p(x)$ 取值于 $\mathcal{X}$，重构字母表为有限集 $\widehat{\mathcal{X}}$，单符号失真度量 $d:\mathcal{X}\times\widehat{\mathcal{X}}\to{\mathbb{R}}_{\ge 0}$ 有界，对长 $n$ 序列定义平均失真 $d(x^n,\hat{x}^n)\coloneqq\frac{1}{n}\sum_{i=1}^n d(x_i,\hat{x}_i)$。称速率—失真对 $(R, D)$ 可达，若存在编码—译码族 $(f_n:\mathcal{X}^n\to[2^{\lfloor Rn\rfloor}],\, g_n:[2^{\lfloor Rn\rfloor}]\to\widehat{\mathcal{X}}^n)$ 使 $\limsup_{n\to\infty}\mathbb{E}[d(X^n, g_n(f_n(X^n)))]\le D$。则可行失真上限 $D$ 对应的可达码率下确界（**率失真函数**，rate-distortion function）精确等于
>
> $$
> R(D) = \min_{p(\hat{x}\mid x):\ \mathbb{E}[d(X,\widehat{X})]\le D} I(X; \widehat{X}). \tag{17.2}
> $$
>
> 特别地，对均匀二元信源 $\mathrm{Ber}(1/2)$ 与 Hamming 失真 $d(x,\hat{x})=\mathbf{1}_{x\neq\hat{x}}$，有闭式解 $R(D)=1-h_2(D)$（$0\le D\le \tfrac12$；当 $D>\tfrac12$ 时 $R(D)=0$）。

**证明.** **逆定理证明**：设码率 $R$ 的编码器输出消息 $M=f_n(X^n)\in\{1,\dots,2^{\lfloor Rn\rfloor}\}$，重构序列为 $\widehat{X}^n=g_n(M)$ 。给定任意 $\eta>0$，对充分大的 $n$ 有 $\mathbb{E}[d(X^n,\widehat{X}^n)]\le D+\eta$。由数据处理不等式与 $X_i$ 的独立性，利用条件化不增熵得

$$
\begin{aligned}
n R &\ge H(M) \ge I(X^n; \widehat{X}^n) = H(X^n) - H(X^n\mid \widehat{X}^n) \\
      &= \sum_{i=1}^{n}\bigl(H(X_i) - H(X_i\mid \widehat{X}^n, X^{i-1})\bigr) \\
      &\ge \sum_{i=1}^{n}\bigl(H(X_i) - H(X_i\mid \widehat{X}_i)\bigr)
       = \sum_{i=1}^{n} I(X_i; \widehat{X}_i)
       \ge \sum_{i=1}^{n} R\bigl(\mathbb{E}[d(X_i,\widehat{X}_i)]\bigr).
\end{aligned}
$$

注意到式 (17.2) 的可行域是条件分布空间上的凸集，且互信息 $I(X;\widehat{X})$ 在固定 $p(x)$ 时是 $p(\hat{x}\mid x)$ 的凸函数，故 $R(D)$ 关于 $D$ 非增且凸。应用 Jensen 不等式：

$$
R \ge \frac{1}{n}\sum_{i=1}^{n} R\bigl(\mathbb{E}[d(X_i,\widehat{X}_i)]\bigr)
    \ge R\!\left(\frac{1}{n}\sum_{i=1}^{n}\mathbb{E}[d(X_i,\widehat{X}_i)]\right)
    = R\bigl(\mathbb{E}[d(X^n,\widehat{X}^n)]\bigr)
    \ge R(D+\eta).
$$

由有限字母表下条件分布空间的紧性和互信息的连续性，$\eta\downarrow0$ 时极小值趋于 $R(D)$，故 $R\ge R(D)$。

**可达性思路（随机覆盖引理）**：取达到 (17.2) 极小的检验信道 $p^*(\hat{x}\mid x)$ 及其输出边缘分布 $p^*(\hat{x})$，按 $(p^*)^{\otimes n}$ 独立随机抽取 $2^{nR}$ 条重构码字。对任意典型信源序列 $X^n$，单条随机重构码字与其联合典型的概率约为 $2^{-n I(X;\widehat{X})}$；只要 $R > I(X;\widehat{X})$，全码本未覆盖该 $X^n$ 的概率近似为 $(1-2^{-n I(X;\widehat{X})})^{2^{nR}}\approx \exp(-2^{n(R-I(X;\widehat{X}))})\to 0$，恰与信道编码的球装填论证互为组合对偶。对 $\mathrm{Ber}(1/2)$ 与 Hamming 失真，在 $0\le D\le 1/2$ 时有 $I(X;\widehat{X})=H(X)-H(X\oplus\widehat{X}\mid\widehat{X})\ge 1-h_2(\mathbb{P}(X\neq\widehat{X}))\ge 1-h_2(D)$，且反向 $\mathrm{BSC}_D$ 检验信道严格取等。若 $D>1/2$，恒输出 $0$ 即可。 $\blacksquare$

> [!IMPORTANT] 定理 17.8（网络信息论三大定理：Slepian–Wolf、多址接入与窃听信道）
> 1. **Slepian–Wolf 分布式无损压缩**：设相关离散无记忆信源对 $(X_i,Y_i)\stackrel{\mathrm{i.i.d.}}{\sim} p(x,y)$ 由两个*互不通信*的编码器分别以码率 $R_1, R_2$ 独立压缩，发往同一联合译码器无损恢复 $(X^n, Y^n)$。渐近可达速率域精确为
>
> $$
> R_1 \ge H(X\mid Y), \qquad R_2 \ge H(Y\mid X), \qquad R_1 + R_2 \ge H(X,Y). \tag{17.3}
> $$
>
>   总和速率与两信源联合编码所需的 $H(X,Y)$ 完全相同。其核心构造为双侧**随机分箱**（random binning）：两编码器分别将每个 $x^n$ 独立均匀映射至 $2^{n R_1}$ 个桶之一、将每个 $y^n$ 独立均匀映射至 $2^{n R_2}$ 个桶之一，并仅发送各自桶号；联合译码器在收到的桶对内寻找唯一一对联合典型序列 $(\hat{x}^n,\hat{y}^n)$。消除译码碰撞须同时压制三类坏事件：其一，固定真实 $y^n$ 时约有 $2^{n H(X\mid Y)}$ 条与其联合典型的异序列 $\hat{x}^n\neq x^n$，落入 $x^n$ 所在桶的概率为 $2^{-n R_1}$，需 $R_1 > H(X\mid Y)$；其二，对称地，固定 $x^n$ 时排除 $\hat{y}^n\neq y^n$ 碰撞需 $R_2 > H(Y\mid X)$；其三，两分量均错时约有 $2^{n H(X,Y)}$ 对联合典型序列，同时命中对应桶对的概率为 $2^{-n(R_1+R_2)}$，需 $R_1+R_2 > H(X,Y)$。三项条件同时成立时，联合译码错误率随 $n\to\infty$ 趋于零。
> 2. **多址接入信道（MAC）容量五边形**：两名互不通信的发送者同时经无记忆信道 $W(y\mid x_1, x_2)$ 向同一接收者发送独立消息。对任意固定乘积输入分布 $p(x_1)p(x_2)$，可达速率对 $(R_1, R_2)$ 构成一个**五边形区域**：
>
> $$
> R_1 \le I(X_1;Y\mid X_2),\quad
>     R_2 \le I(X_2;Y\mid X_1),\quad
>     R_1+R_2 \le I(X_1,X_2;Y), \tag{17.4}
> $$
>
>   总容量域为全体乘积分布对应五边形之并的凸包（两非平凡拐点通过**连续干扰抵消**（SIC）先将另一用户视作噪声译码、再减除其贡献译出第二用户而达到，边界斜线段则由时间共享扫出）。
> 3. **Wyner 窃听信道保密容量**（Wiretap Channel）：发送者经无记忆信道 $W(y,z\mid x)$ 向合法接收者输出 $Y$、同时向窃听者泄露输出 $Z$。若要求合法端错误率趋零且窃听端满足信息论保密 $\frac{1}{n}I(M; Z^n)\to 0$，则在物理退化信道 $X\to Y\to Z$ 下，最大可达保密传输速率（**保密容量**，secrecy capacity）精确为
>
> $$
> C_s = \max_{p(x)}\bigl[I(X;Y) - I(X;Z)\bigr]_+ \tag{17.5}
> $$
>
>   （一般非退化窃听信道经辅助变量 $U\to X\to(Y,Z)$ 推广为 $C_s=\max[I(U;Y)-I(U;Z)]_+$；构造本质是将每条消息映射至一个含约 $2^{n I(X;Z)}$ 条码字的随机子码本，用局部随机性使单位符号泄露量趋于零，同时令合法端能联合译出消息与随机索引）。

## 17.2 线性码、经典界、Reed–Solomon 译码与代数几何码

Shannon 定理刻画了随机噪声极限，却无法直接防范最坏对抗错误，也不提供高效构造性译码器。代数编码理论以组合距离与有限域结构直面最坏错误模型。

> [!NOTE] 定义 17.9（分组码、最小距离与线性码）
> 设 $\Sigma$ 为 $q$ 元字母表。块长 $n$ 的**分组码**是子集 $C\subseteq \Sigma^n$，其**码率**为 $R(C)\coloneqq\frac{\log_q |C|}{n}$。两字 $u,v\in\Sigma^n$ 的**Hamming 距离**为不同坐标数 $\Delta(u,v)\coloneqq|\{i : u_i\neq v_i\}|$；码 $C$ 的**最小距离**为 $d(C)\coloneqq\min_{c\neq c'\in C}\Delta(c,c')$，相对距离为 $\delta(C)\coloneqq d(C)/n$。当 $\Sigma=\mathbb{F}_q$ 且 $C\le \mathbb{F}_q^n$ 是 $k$ 维线性子空间时，称 $C$ 为 $[n,k,d]_q$ **线性码**；若行满秩矩阵 $G\in\mathbb{F}_q^{k\times n}$ 的行空间为 $C$，称 $G$ 为**生成矩阵**；若行满秩矩阵 $H\in\mathbb{F}_q^{(n-k)\times n}$ 满足 $C=\operatorname{ker}(H)$，称 $H$ 为**校验矩阵**（且 $GH^\top = 0$）。线性码的最小距离等于非零码字的最小 Hamming 重量 $\mathrm{wt}(c)\coloneqq\Delta(c,0)$。

在最坏错误模型下，码率 $R$ 与相对距离 $\delta$ 的权衡由下述三大经典界框定。

> [!IMPORTANT] 定理 17.10（唯一译码半径、Hamming 界、Singleton 界与 GV 存在界）
> 设 $C\subseteq\Sigma^n$（$|\Sigma|=q$）最小距离为 $d$，记 $q$ 元 Hamming 球体积 $V_q(n,r)\coloneqq\sum_{j=0}^r \binom{n}{j}(q-1)^j$。
>
> 1. **唯一译码与 Hamming 界**：令 $t \coloneqq \lfloor (d-1)/2\rfloor$，则码 $C$ 能唯一纠正任意至多 $t$ 个最坏错误（同时能唯一恢复任意至多 $d-1$ 处已知擦除），且满足球装填界 $|C|\cdot V_q(n,t)\le q^n$（渐近形式 $R \le 1 - H_q(\delta/2)$）。
> 2. **Singleton 界**：$|C|\le q^{n-d+1}$（对线性码即 $k \le n - d + 1$，渐近形式 $R + \delta \le 1$）。取等的码称为**极大距离可分码**（MDS 码）。
> 3. **Gilbert–Varshamov（GV）界**：对任意 $0\le \delta < 1-1/q$，存在码率满足 $R \ge 1 - H_q(\delta) - o(1)$、相对距离至少为 $\delta$ 的 $q$ 元码（当 $q$ 为素数幂时存在线性码）。

**证明.** (1) 若某接收字 $y$ 同时落入两不同码字 $c,c'$ 的半径 $t$ 闭球，由三角不等式得 $\Delta(c,c')\le \Delta(c,y)+\Delta(y,c')\le 2t < d$，矛盾。故所有半径 $t$ 球两两不相交，体积之和不超过总空间 $q^n$。类似地，删去任意 $d-1$ 个擦除位后，两不同码字在剩余 $n-d+1$ 位上必有至少一处不同，故可唯一区分。

(2) 将每个码字向其前 $n-d+1$ 个坐标投影 $\pi:\Sigma^n\to\Sigma^{n-d+1}$。因不同码字至少在 $d$ 处相异，删去后 $d-1$ 位后投影仍严格不同，故 $\pi|_C$ 单射，立得 $|C|\le q^{n-d+1}$。

(3) 当 $\delta=0$ 时取全空间即可。以下设 $\delta>0$，令 $d=\lceil\delta n\rceil$。贪心构造从 $C=\emptyset$ 出发，只要存在 $v\in\Sigma^n$ 满足对一切 $c\in C$ 皆有 $\Delta(v,c)\ge d$，便将 $v$ 并入 $C$。终止时任意 $v\in\Sigma^n$ 必与某 $c\in C$ 距离至多 $d-1$，即 $\Sigma^n = \bigcup_{c\in C} B_q(c, d-1)$，从而 $|C|\cdot V_q(n, d-1)\ge q^n$。利用 $q$ 元球体积熵上界 $V_q(n, \delta n)\le q^{n H_q(\delta)}$（对 $\delta \le 1-1/q$），立得 $|C|\ge q^{n(1-H_q(\delta))}$，即 $R\ge 1-H_q(\delta)$。对于线性码：均匀随机抽取 $G\in\mathbb{F}_q^{k\times n}$（$k=\lfloor n(1-H_q(\delta)-\varepsilon)\rfloor$），对任一非零消息 $m\in\mathbb{F}_q^k\setminus\{0\}$，码字 $mG$ 在 $\mathbb{F}_q^n$ 中均匀分布，故 $\mathbb{P}(\mathrm{wt}(mG) < \delta n) = V_q(n,d-1)/q^n \le q^{-n(1-H_q(\delta))}$；对全部 $q^k-1$ 个非零消息取联合界，失败概率至多 $q^k \cdot q^{-n(1-H_q(\delta))} \le q^{-\varepsilon n} < 1$，故高概率得到满足 GV 界的线性码。 $\blacksquare$

在小字母表（如二元 $q=2$）大相对距离区间，Hamming 界与 Singleton 界仍较为宽松，此时需借助双重计数与 Johnson 列表半径导出更紧的 Plotkin 界与 Elias–Bassalygo 界；此外，线性码与其对偶码之间的重量分布由 MacWilliams 恒等式通过离散 Fourier 变换精确耦合。

> [!IMPORTANT] 命题 17.11（Plotkin 界与 Elias–Bassalygo 界）
> 设 $C\subseteq\Sigma^n$（$|\Sigma|=q$）为最小距离 $d=\delta n$ 的分组码。
>
> 1. **Plotkin 界**：若 $d > (1-\frac{1}{q})n$，则码字总数满足下式（当相对距离固定且严格超过该阈值时为常数界）：
>
> $$
> |C| \le \frac{d}{d - (1-\frac{1}{q})n}. \tag{17.6}
> $$
>
>   由此对任意 $\delta\in[0, 1-\frac{1}{q}]$（取前 $n-\ell$ 位前缀缩短码长至 $\ell$ 使 $d>(1-\frac{1}{q})\ell$），渐近码率满足 $R \le 1 - \frac{q}{q-1}\delta + o(1)$（特别对二元码，$\delta\ge \tfrac12$ 时必有 $R\to 0$）。
> 2. **Elias–Bassalygo 界**：记 $q$ 元 **Johnson 半径** $J_q(\delta)\coloneqq (1-\frac{1}{q})\bigl(1-\sqrt{1-\frac{q}{q-1}\delta}\bigr)$（当 $q=2$ 时为 $\frac{1-\sqrt{1-2\delta}}{2}$）。则对一切 $\delta\in(0, 1-\frac{1}{q})$，成立渐近上界
>
> $$
> R \le 1 - H_q\bigl(J_q(\delta)\bigr) + o(1), \tag{17.7}
> $$
>
>   它在全区间 $(0, 1-\frac{1}{q})$ 内严格优于 Hamming 界 $1-H_q(\delta/2)$（并在 $q\in\{2,3\}$ 时全区间严格优于 Plotkin 界 $1-\frac{q}{q-1}\delta$）。

**证明.** (1) 记 $M\coloneqq|C|$，对全部有序互异码字对的 Hamming 距离总和 $S\coloneqq\sum_{c\neq c'\in C}\Delta(c,c')$ 作双重计数。一方面因最小距离为 $d$，有 $S\ge M(M-1)d$。另一方面按坐标 $j=1,\dots,n$ 拆分，记符号 $a\in\Sigma$ 在第 $j$ 位上出现 $m_{j,a}$ 次（$\sum_{a\in\Sigma} m_{j,a}=M$）。由 Cauchy–Schwarz 不等式得 $\sum_{a\in\Sigma} m_{j,a}^2 \ge M^2/q$，故第 $j$ 位对 $S$ 的贡献为 $M^2-\sum_a m_{j,a}^2 \le (1-\frac{1}{q})M^2$。对 $j=1,\dots,n$ 求和得 $M(M-1)d \le (1-\frac{1}{q})n M^2$，约去 $M$ 并移项立得 (17.6)。若 $\delta \le 1-\frac{1}{q}$，令 $\ell\coloneqq\bigl\lfloor \frac{d-1}{1-1/q}\bigr\rfloor$，将所有码字按前 $n-\ell$ 位分组，必存在某一组至少含 $|C|/q^{n-\ell}$ 个码字；删去其相同的前 $n-\ell$ 位得长 $\ell$、两两距离至少为 $d>(1-\frac{1}{q})\ell$ 的码，应用 (17.6) 得 $|C|/q^{n-\ell}\le q d = O(n)$，取对数除以 $n$ 即得 $R\le 1-\frac{q}{q-1}\delta+o(1)$。

(2) 由平均计数论证，对任意整数半径 $r$，存在中心 $v\in\Sigma^n$ 使 Hamming 闭球 $B_q(v, r)$ 内至少落有 $|C|\cdot V_q(n,r)/q^n$ 个码字。另一方面，**Johnson 列表译码组合界**（将球内码字平移至原点后对坐标频率作与 (1) 类似的二次方差估计）表明：只要相对半径 $r/n < J_q(\delta)$，任意半径 $r$ 球内至多包含 $O(qn^2)$ 个两两距离 $\ge \delta n$ 的码字。联立不等式 $|C|\cdot V_q(n, r)/q^n \le O(qn^2)$，取 $r/n \to J_q(\delta)^-$ 并利用球体积下界 $V_q(n, r) = q^{n(H_q(r/n)-o(1))}$，两端取 $\log_q$ 除以 $n$ 即证 (17.7)。 $\blacksquare$

> [!IMPORTANT] 定理 17.12（MacWilliams 恒等式）
> 设 $C\le\mathbb{F}_q^n$ 为 $[n,k]_q$ 线性码，定义其**对偶码**（dual code）$C^\perp\coloneqq\{u\in\mathbb{F}_q^n : \langle u,v\rangle=0,\ \forall v\in C\}$（维数为 $n-k$），以及**重量枚举多项式**（weight enumerator）
>
> $$
> W_C(X, Y) \coloneqq \sum_{v\in C} X^{n-\mathrm{wt}(v)} Y^{\mathrm{wt}(v)}
>   = \sum_{w=0}^{n} A_w X^{n-w} Y^w,
> $$
>
> 其中 $A_w$ 为 $C$ 中重量恰为 $w$ 的码字数。则 $C$ 与 $C^\perp$ 的重量枚举多项式满足精确对偶恒等式：
>
> $$
> W_{C^\perp}(X, Y) = \frac{1}{|C|}\, W_C\bigl(X + (q-1)Y,\ X - Y\bigr). \tag{17.8}
> $$

**证明.** 取有限域加法群 $(\mathbb{F}_q, +)$ 的一个非平凡特征 $\chi:\mathbb{F}_q\to{\mathbb{C}}^\times$（设 $q=p^r$，可显式取 $\chi(a)\coloneqq\exp\bigl(\frac{2\pi i}{p}\operatorname{Tr}_{\mathbb{F}_q/\mathbb{F}_p}(a)\bigr)$），其满足正交性 $\sum_{a\in\mathbb{F}_q}\chi(a)=0$。在函数空间 ${\mathbb{C}}^{\mathbb{F}_q^n}$ 上考察单坐标乘积函数 $f(u)\coloneqq X^{n-\mathrm{wt}(u)}Y^{\mathrm{wt}(u)}=\prod_{j=1}^n g(u_j)$（其中 $g(0)=X$，对所有 $a\neq 0$ 有 $g(a)=Y$），定义其离散 Fourier 变换为 $\widehat{f}(v)\coloneqq\sum_{u\in\mathbb{F}_q^n} f(u)\chi(\langle u, v\rangle)$。按各坐标因式分解：

$$
\widehat{f}(v) = \prod_{j=1}^{n}\sum_{a\in\mathbb{F}_q} g(a)\chi(a v_j).
$$

对每个坐标 $j$ 分两种情形计算内层和：若 $v_j=0$，则 $\chi(0)=1$，内层和恰为 $X + (q-1)Y$；若 $v_j\neq 0$，则当 $a$ 遍历 $\mathbb{F}_q^\times$ 时 $a v_j$ 遍历 $\mathbb{F}_q^\times$，由 $\sum_{b\neq 0}\chi(b)=-1$ 得内层和为 $X + Y(-1) = X - Y$。因此

$$
\widehat{f}(v) = \bigl(X + (q-1)Y\bigr)^{n-\mathrm{wt}(v)}(X - Y)^{\mathrm{wt}(v)}.
$$

最后将 $\widehat{f}(v)$ 对全部 $v\in C$ 求和并交换求和次序，利用子空间特征正交性 $\sum_{v\in C}\chi(\langle u,v\rangle) = |C|\cdot\mathbf{1}_{u\in C^\perp}$（因为 $v\mapsto\chi(\langle u,v\rangle)$ 是线性子空间 $C$ 上的加法特征，当且仅当 $u\in C^\perp$ 时平凡，否则求和为零）：

$$
\begin{aligned}
W_C\bigl(X+(q-1)Y,\, X-Y\bigr)
  &= \sum_{v\in C}\widehat{f}(v)
   = \sum_{u\in\mathbb{F}_q^n} f(u)\sum_{v\in C}\chi(\langle u, v\rangle) \\
  &= |C|\sum_{u\in C^\perp} f(u) = |C|\,W_{C^\perp}(X, Y).
\end{aligned}
$$

两端除以 $|C|=q^k$ 即证 (17.8)。 $\blacksquare$

MacWilliams 恒等式在量子信息论中同样具有核心作用：第 15 章的 CSS 量子纠错码由嵌套经典码 $C_2\subseteq C_1$（满足 $C_1^\perp\subseteq C_2^\perp$，例如 Steane $[[7,1,3]]$ 码取二元 $[7,4,3]_2$ Hamming 码及其对偶 $[7,3,4]_2$）构造，$X$-型与 $Z$-型稳定子的重量分布直接受式 (17.8) 及相应量子 MacWilliams 恒等式制约，由此可导出量子纠错码的线性规划上界。

有限域多项式求值提供了最著名的一族显式 MDS 码，其代数结构直接衔接第 16 章的求值变换。

> [!NOTE] 定义 17.13（Reed–Solomon 码）
> 设 $q$ 为素数幂，$1\le k\le n\le q$，选定 $\mathbb{F}_q$ 中 $n$ 个互异求值点 $\alpha_1,\dots,\alpha_n$。定义**Reed–Solomon 码** $\mathrm{RS}_q[n,k]$ 为次数小于 $k$ 的多项式在这些点上的求值像：
>
> $$
> \mathrm{RS}_q[n,k] \coloneqq \Bigl\{\bigl(f(\alpha_1),\dots,f(\alpha_n)\bigr) : f\in\mathbb{F}_q[X],\ \deg f < k\Bigr\}.
> $$
>
> 因任意非零次数小于 $k$ 的多项式至多有 $k-1$ 个根，故非零码字至少有 $n-(k-1)=n-k+1$ 个非零坐标；结合 Singleton 界，必有 $d = n-k+1$，即 $\mathrm{RS}_q[n,k]$ 精确达到 MDS 界。

Reed–Solomon 码在至多 $e = \lfloor (n-k)/2\rfloor$ 个未知错误下的高效唯一译码，可由 Berlekamp–Welch 线性化算法高效完成。

> [!IMPORTANT] 定理 17.14（Berlekamp–Welch 唯一译码算法）
> 在 $\mathrm{RS}_q[n,k]$ 上发送码字 $\bigl(f(\alpha_i)\bigr)_{i=1}^n$（$\deg f < k$），收到字 $y=(y_1,\dots,y_n)$ 且错误数 $\Delta(y, f)\le e$，其中 $e < (n-k+1)/2$（等价于 $n \ge k + 2e$）。考虑关于多项式对 $(E, Q)$ 的线性方程组：要求 $E(X)$ 为首一（最高次系数为 $1$）$e$ 次多项式，$\deg Q \le k + e - 1$，且满足
>
> $$
> Q(\alpha_i) = y_i E(\alpha_i), \qquad i = 1, 2, \dots, n. \tag{17.9}
> $$
>
> 则：(1) 方程组 (17.9) 必存在非平凡解；(2) 对其*任意*解 $(E, Q)$，必有 $E(X)\mid Q(X)$ 且商多项式恰好满足 $Q(X)/E(X) = f(X)$。整个算法在 $O(n^3)$ 次 $\mathbb{F}_q$ 运算内完成（利用快速算法可进一步降至 $\widetilde{O}(n)$）。

**证明.** (1) **真实解的存在性**：设真实错误位置集合为 $S\coloneqq\{i : y_i\neq f(\alpha_i)\}$，令 $t \coloneqq |S|\le e$。构造**错误定位多项式**（error locator polynomial）

$$
E^*(X) \coloneqq X^{e-t}\prod_{i\in S}(X - \alpha_i), \qquad Q^*(X) \coloneqq f(X)E^*(X).
$$

显然 $E^*$ 为首一 $e$ 次多项式且 $\deg Q^* \le (k-1)+e = k+e-1$。对任意 $i\in\{1,\dots,n\}$：若 $i\in S$，则 $E^*(\alpha_i)=0$，故 $Q^*(\alpha_i)=0=y_i E^*(\alpha_i)$；若 $i\notin S$，则 $y_i=f(\alpha_i)$，仍有 $Q^*(\alpha_i)=f(\alpha_i)E^*(\alpha_i)=y_i E^*(\alpha_i)$。故 $(E^*, Q^*)$ 满足 (17.9)。

(2) **任意解的比值唯一性**：设 $(E, Q)$ 为 (17.9) 的任意解，考察多项式 $R(X) \coloneqq Q(X)E^*(X) - Q^*(X)E(X)$。一方面，其次数上界为

$$
\deg R \le \max(\deg Q + \deg E^*,\, \deg Q^* + \deg E) \le k + 2e - 1.
$$

另一方面，对每个 $i=1,\dots,n$，代入 (17.9) 得

$$
R(\alpha_i) = Q(\alpha_i)E^*(\alpha_i) - Q^*(\alpha_i)E(\alpha_i)
  = y_i E(\alpha_i)E^*(\alpha_i) - y_i E^*(\alpha_i)E(\alpha_i) = 0.
$$

即 $R(X)$ 在 $n$ 个互异点 $\alpha_1,\dots,\alpha_n$ 处全为零。由于条件 $n \ge k + 2e > \deg R$，非零多项式的根数不能超过次数，迫使 $R(X)\equiv 0$。由此 $Q(X)E^*(X) = Q^*(X)E(X) = f(X)E^*(X)E(X)$。因为 $\mathbb{F}_q[X]$ 是整环且 $E^*(X)\neq 0$，两边消去 $E^*(X)$ 立得 $Q(X) = f(X)E(X)$，即 $E(X)\mid Q(X)$ 且 $Q(X)/E(X)=f(X)$。 $\blacksquare$

若错误数越过唯一译码半径 $\lfloor (d-1)/2\rfloor$，单个接收字可能同时靠近多个合法码字，唯一译码在信息论意义上已不可能。此时放宽要求，允许译码器输出包含真实消息的小规模候选列表（**列表译码**，list decoding），便有可能超越唯一译码的渐近相对半径 $(1-R)/2$。

> [!IMPORTANT] 定理 17.15（Guruswami–Sudan 列表译码与 $1-\sqrt{R}$ 半径）
> 对码率 $R = k/n$ 的 $\mathrm{RS}_q[n,k]$ 码（$2\le k\le n$），给定接收字 $y=(y_1,\dots,y_n)$ 与重数参数 $r\ge 1$，令加权次数界 $D \coloneqq \bigl\lfloor\sqrt{(k-1)nr(r+1)}\bigr\rfloor$。执行两步：
>
> 1. **重数二元插值**：求非零二元多项式 $Q(X,Y)=\sum_{i+(k-1)j\le D} c_{i,j} X^i Y^j\in\mathbb{F}_q[X,Y]$，使其在每个点 $(\alpha_m, y_m)$ 处以至少 $r$ 重消失（即平移展开 $Q(X+\alpha_m, Y+y_m)$ 中所有满足 $u+v < r$ 的单项式 $X^u Y^v$ 系数均为 $0$）。
> 2. **因式分解筛选**：求 $Q(X,Y)$ 的全部形如 $Y-f(X)$（$\deg f < k$）的因式，输出其中满足 $\Delta(y, f)\le n-t$ 的所有 $f$。
>
> 只要正确吻合点数 $t > D/r$，该算法可在关于 $n,r,\log q$ 的期望多项式时间内输出包含全部满足 $\Delta(y,f)\le n-t$ 的码字之列表。当取 $r=1$ 时（Sudan 算法），在 $R<1/2$ 时可纠错误比例渐近达到 $1-\sqrt{2R}$（在 $R<3-2\sqrt{2}\approx 0.1716$ 时已超越唯一译码界 $(1-R)/2$；若直接按小 $Y$-次数 $L=2$ 离散优化，则在 $R<1/3$ 时即可超越）；当取 $r = 2(k-1)n$ 时，可纠错误比例达到 Johnson 界 $1 - \sqrt{R}$，对任意 $R\in(0,1)$ 严格优于 $(1-R)/2$。

**证明.** 设 $Q(X,Y)$ 的待定系数总数为 $N \coloneqq |\{(i,j)\in{\mathbb{N}}^2 : i+(k-1)j\le D\}|$，令 $L \coloneqq \lfloor D/(k-1)\rfloor$（$L$ 亦是 $Q$ 关于 $Y$ 的次数上界，从而控制输出列表大小至多 $L$）。直接求和得

$$
\begin{aligned}
N &= \sum_{j=0}^{L} \bigl(D - (k-1)j + 1\bigr)
     = \frac{L+1}{2}\bigl(2D + 2 - (k-1)L\bigr) \\
    &\ge \frac{L+1}{2}(D + 2) > \frac{D(D+2)}{2(k-1)}.
\end{aligned}
$$

另一方面，在单个点 $(\alpha_m, y_m)$ 处施加 $r$ 重消失约束，等价于令 $Q(X+\alpha_m, Y+y_m)$ 中总次数 $u+v<r$ 的 $\binom{r+1}{2}=r(r+1)/2$ 个系数全为零，对全部 $n$ 个点共产生 $M = \frac{1}{2}nr(r+1)$ 个齐次线性方程。因 $D+1>\sqrt{(k-1)nr(r+1)}$，利用两边平方后均为整数可知

$$
N > \frac{(D+1)^2-1}{2(k-1)} \ge \frac{nr(r+1)}{2} = M.
$$

未知数个数严格大于线性方程数，故齐次线性系统必存在非零解 $Q(X,Y)$。

下证根因式性质：任取次数小于 $k$ 的多项式 $f(X)$，记 $g(X) \coloneqq Q(X, f(X))$。因 $Q$ 的每个单项式 $X^i Y^j$ 代入 $Y=f(X)$ 后次数至多 $i + (k-1)j \le D$，故 $\deg g \le D$。若 $f(\alpha_m) = y_m$，则写 $f(X+\alpha_m) = y_m + X h(X)$，代入平移式 $Q(X+\alpha_m, Y+y_m)$：由于其中所有保留单项式 $X^u Y^v$ 均满足 $u+v\ge r$，替换 $Y = X h(X)$ 后每项至少含因子 $X^{u+v}$ 从而被 $X^r$ 整除；换回原变量即 $(X-\alpha_m)^r \mid g(X)$。若 $f$ 在 $t$ 个互异位置与 $y$ 吻合，则 $g(X)$ 计重数至少有 $rt$ 个根。当 $rt > D$ 时，必有 $g(X)\equiv 0$，即在多项式环 $\mathbb{F}_q[X][Y]$ 中 $Y-f(X)$ 必整除 $Q(X,Y)$。取 $r=1$ 时 $D=\lfloor\sqrt{2(k-1)n}\rfloor$，需 $t > \sqrt{2(k-1)n}$，当 $R<1/2$ 时最大允许错误率趋于 $1-\sqrt{2R}$；取 $r=2(k-1)n$ 时，$D/r \le \sqrt{(k-1)n+1/2}<\sqrt{kn}$，故 $t\ge\sqrt{kn}$ 即足够，错误率达 $1-\sqrt{R}$。 $\blacksquare$

Reed–Solomon 码的短板在于码长受限 $n\le q$（大码长迫使字母表同步膨胀）。为在小字母表 $\mathbb{F}_q$ 上构造长码，两条经典代数推广分别是取扩域连续零点的 BCH 码与将求值域从仿射直线推广至光滑射影曲线的代数几何码。

> [!IMPORTANT] 命题 17.16（BCH 设计距离与代数几何码的 Riemann–Roch 参数界）
> 1. **BCH 设计距离**：设 $\gcd(n,q)=1$，$\alpha$ 为某扩域 $\mathbb{F}_{q^m}$ 中的本原 $n$ 次单位根。定义**BCH 码**（取 $b=1$ 时称窄义 BCH 码）为所有满足 $c(\alpha^b)=c(\alpha^{b+1})=\dots=c(\alpha^{b+\delta-2})=0$ 的多项式 $c(X)=\sum_{j=0}^{n-1} c_j X^j\in\mathbb{F}_q[X]$ 构成的子空间（其中 $2\le\delta\le n$）。则任意非零码字重量均不小于 $\delta$（故非零码最小距离 $d \ge \delta$）。
> 2. **代数几何（Goppa）码**：设 $\mathcal{X}/\mathbb{F}_q$ 为亏格 $g$ 的光滑射影代数曲线（见卷四第 12 章），$P_1,\dots,P_n$ 为其上 $n$ 个互异 $\mathbb{F}_q$-有理点，$G$ 为支撑与 $\{P_1,\dots,P_n\}$ 不交且满足 $2g-2 < \deg G < n$、$\deg G\ge 0$ 的除子。定义求值码 $C_{\mathcal{L}}(P_1,\dots,P_n; G) \coloneqq \bigl\{\bigl(f(P_1),\dots,f(P_n)\bigr) : f\in\mathcal{L}(G)\bigr\}$，则其维数与最小距离满足
>
> $$
> k = \deg G + 1 - g, \qquad d \ge n - \deg G, \qquad R + \delta \ge 1 - \frac{g-1}{n}.
> $$

**证明.** (1) 反设存在非零码字 $c$ 其 Hamming 重量 $w \coloneqq \mathrm{wt}(c) \le \delta-1$，记其非零位置为 $0\le j_1 < \dots < j_w < n$，令 $x_r \coloneqq \alpha^{j_r}$（因 $\alpha$ 阶为 $n$，各 $x_r$ 非零且两两互异）。取前 $w$ 条校验方程 $c(\alpha^{b+t})=0$（$t=0,\dots,w-1$），写成矩阵形式 $V D v = 0$，其中 $v=(c_{j_1},\dots,c_{j_w})^\top\neq 0$，$D=\mathrm{diag}(x_1^b,\dots,x_w^b)$ 可逆，而 $V=(x_r^t)_{0\le t<w,\, 1\le r\le w}$ 为 Vandermonde 矩阵，$\det V = \prod_{1\le u<r\le w}(x_r-x_u)\neq 0$。故 $VD$ 可逆，迫使 $v=0$，矛盾。从而 $d\ge\delta$。

(2) 直接调用卷四第 12 章（例 13.18 与 Riemann–Roch 定理）：对任一 $f\in\mathcal{L}(G)\setminus\{0\}$，有效除子 $(f)+G$ 的次数为 $\deg G$，且 $G$ 避开全部求值点。因此 $f$ 在这些求值点中的零点总重数至多为 $\deg G < n$，线性求值映射 $\operatorname{ev}:\mathcal{L}(G)\to\mathbb{F}_q^n$ 单射且最小距离 $d\ge n-\deg G$；又由 $\deg G > 2g-2$ 与 Riemann–Roch 定理立得维数 $k=\dim\mathcal{L}(G)=\deg G + 1 - g$，相加即得 $R+\delta \ge 1-(g-1)/n$。对平方素数幂 $q=p^{2m}$，沿 Drinfeld–Vlăduţ 最优曲线塔使 $g/n\to(\sqrt{q}-1)^{-1}$，当 $q\ge 49$ 时可在一段相对距离区间内显式超越 GV 界。 $\blacksquare$

若保持仿射空间而把单变元多项式推广为*多元低次多项式*，便得到在二元与有限域上均兼具优美递归结构、多数决译码与局部可译性的 Reed–Muller 码家族。

> [!IMPORTANT] 命题 17.17（Reed–Muller 多元多项式码及其参数与对偶性）
> 设 $q$ 为素数幂，$m\ge 1$，次数上限 $0\le r\le m(q-1)$。定义 **$q$-元 Reed–Muller 码**（Reed–Muller code）$\mathrm{RM}_q(r, m)$ 为全部总次数不超过 $r$、单变元次数不超过 $q-1$ 的 $m$ 元多项式 $f\in\mathbb{F}_q[X_1,\dots,X_m]$ 在全空间 $\mathbb{F}_q^m$ 上的求值集合（码长 $n=q^m$）。则：
>
> 1. **二元情形（$q=2$，$0\le r\le m$）**：$\mathrm{RM}_2(r, m)$ 是参数为
>
> $$
> n = 2^m, \qquad k = \sum_{j=0}^{r}\binom{m}{j}, \qquad d = 2^{m-r}
> $$
>
>   的线性码，且对 $0\le r < m$ 其对偶码满足 $\mathrm{RM}_2(r, m)^\perp = \mathrm{RM}_2(m - r - 1, m)$（$r=m$ 时对偶为零码 $\{0\}$；特别地，$\mathrm{RM}_2(1, m)$ 恰为增广 Hadamard 码）。
> 2. **一般有限域情形（$r < q$）**：维数为 $\binom{m+r}{r}$，最小相对距离至少为 $1 - r/q$；且任一码字限制在 $\mathbb{F}_q^m$ 的任意仿射直线 $\{a + t b : t\in\mathbb{F}_q\}$ 上皆退化为一元 Reed–Solomon 码字 $\mathrm{RS}_q[q, r+1]$。

**证明.** (1) 在 $\mathbb{F}_2$ 上 $X_i^2=X_i$，每个码字由次数至多 $r$ 的多线性单项式唯一线性组合给出，故维数 $k=\sum_{j=0}^r \binom{m}{j}$。对任意 $f\in\mathrm{RM}_2(r,m)$ 按末变元拆分写作 $f(x', x_m) = f_0(x') + x_m f_1(x')$，其中 $f_0\in\mathrm{RM}_2(r, m-1)$、$f_1\in\mathrm{RM}_2(r-1, m-1)$，对应码字拼接为 $(u \mid u+v)$（Plotkin 构造）。对 $m$ 归纳证 $d(r,m)=2^{m-r}$：基例 $r=0$（重复码 $d=2^m$）与 $r=m$（全空间 $d=1$）显然；一般情形若 $v\equiv 0$ 则 $u\neq 0$ 给出 $\mathrm{wt}(u\mid u)=2\mathrm{wt}(u)\ge 2\cdot 2^{(m-1)-r}=2^{m-r}$；若 $v\neq 0$，由三角不等式 $\mathrm{wt}(u)+\mathrm{wt}(u+v)\ge \mathrm{wt}(v)\ge d(r-1, m-1)=2^{m-r}$，且单项式 $X_1\cdots X_r$ 恰达 $2^{m-r}$。关于对偶性，任意 $f\in\mathrm{RM}_2(r,m)$ 与 $g\in\mathrm{RM}_2(m-r-1,m)$ 之积 $fg$ 总次数至多 $m-1$，故不含最高次项 $X_1\cdots X_m$，在全超立方体 $\mathbb{F}_2^m$ 上求和必为 $0$（各较低次单项式必缺某变元从而正反两半配对抵消），即 $\mathrm{RM}_2(m-r-1,m)\subseteq\mathrm{RM}_2(r,m)^\perp$；比较维数之和 $\sum_{j=0}^r\binom{m}{j}+\sum_{j=0}^{m-r-1}\binom{m}{j}=2^m$ 即得等号。

(2) 维数直接为 $m$ 元次数 $\le r$ 单项式数 $\binom{m+r}{r}$；相对距离下界 $1-r/q$ 直接由第 13 章 Schwartz–Zippel 引理给出；代入 $X=a+tb$ 后 $f(a+tb)\in\mathbb{F}_q[t]$ 的次数仍至多 $r$，当 $r\le q-2$ 时可由同一直线上的其余点插值恢复一个坐标。在 $r/q$ 与 $1$ 保持常数间隔且错误比例充分小时，随机选线配合 Reed–Solomon 纠错可用 $O(q)$ 次查询实现局部恢复。 $\blacksquare$

#### 例 17.18（超越 $d/2$ 时唯一译码的必然失效）

考察 $\mathbb{F}_5$ 上的 $\mathrm{RS}_5[5,2]$ 码（求值点 $0,1,2,3,4$，最小距离 $d=5-2+1=4$，唯一译码半径 $t=\lfloor(4-1)/2\rfloor=1$）。取两个一次多项式 $f_1(X)=X$ 与 $f_2(X)=2X+1$，其码字分别为 $c_1=(0,1,2,3,4)$ 与 $c_2=(1,3,0,2,4)$，距离恰为 $4$。若信道注入 $2 = d/2$ 个错误得到接收字 $y=(0,1,0,2,4)$，则 $\Delta(y,c_1)=2$（第 $2,3$ 位错）且 $\Delta(y,c_2)=2$（第 $0,1$ 位错）。此时没有任何唯一译码算法能从 $y$ 区分发送的是 $f_1$ 还是 $f_2$；而列表译码算法则能合法地将 $\{f_1, f_2\}$ 一并返回。

> [!WARNING] 擦除与错误混淆及最坏/随机模型错位
> 1. **混淆擦除纠错与未知错误纠错**：最小距离 $d=3$ 的码能无歧义恢复 $2$ 处已知位置的擦除，却只能保证纠正 $1$ 个未知位置的翻转错误。一旦出现 $2$ 个未知错误，对一般非完美 $d=3$ 码，部分错误图样会落入半径 $1$ 球隙而被有界距离译码器检出报错，但最坏错误图样仍会越过中垂面落入另一合法码字的半径 $1$ 球内，使译码器将其“纠正”到错误码字；而在 $[7,4,3]_2$ Hamming 码这类半径 $1$ 球恰好铺满全空间的完美码中，任何 $2$ 位翻转都必然落入另一码字的半径 $1$ 球并触发误纠。
> 2. **把最坏距离界当作随机信道容量**：$\mathrm{BSC}_p$ 的 Shannon 容量为 $1-h_2(p)$，而二元码的 GV 相对距离仅允许约 $\delta/2$（唯一译码）的错误比例，对应速率远低于 $1-h_2(p)$；二者的鸿沟并非编码低效，而是对抗噪声（可专挑两码字中点攻击）与随机独立噪声（高维正交集中）在数学模型上的本质差异。

## 17.3 LDPC 稀疏图码、Polar 极化码与局部可译码

为了在二元小字母表下既逼近 Shannon 容量又保持近线性译码复杂度，现代编码理论发展出三条结构路线。

**LDPC 码与 Tanner 图信念传播**：低密度奇偶校验码（Low-Density Parity-Check, LDPC）是以极稀疏二元校验矩阵 $H\in\mathbb{F}_2^{m\times n}$（每行、每列非零元个数为常数 $d_c, d_v$）定义的线性码。将 $H$ 译为二分图——**Tanner 图** $G=(V, C, E)$，其中左部 $n$ 个**变量节点** $v\in V$ 对应码字比特，右部 $m$ 个**校验节点** $c\in C$ 对应奇偶约束，边 $(v,c)\in E \iff H_{c,v}=1$。在对称信道下，记变量 $v$ 的初始对数似然比（LLR）为 $L_v \coloneqq \ln\frac{\mathbb{P}(y_v\mid x_v=0)}{\mathbb{P}(y_v\mid x_v=1)}$（对 $\mathrm{BSC}_p$ 即 $L_v = (-1)^{y_v}\ln\frac{1-p}{p}$）。**和积信念传播**（Sum-Product Belief Propagation）在边上迭代交换外在信息：

$$
\begin{aligned}
  m_{v\to c}^{(t)} &= L_v + \sum_{c'\in N(v)\setminus\{c\}} m_{c'\to v}^{(t-1)}, \\
  m_{c\to v}^{(t)} &= 2\operatorname{artanh}\!\left(\prod_{v'\in N(c)\setminus\{v\}} \tanh\!\left(\frac{m_{v'\to c}^{(t)}}{2}\right)\right).
\end{aligned} \tag{17.10}
$$

当 Tanner 图无环（为树）时，(17.10) 精确计算每个比特的后验边缘概率；当随机稀疏图具有较大围长（无短 $4$-圈）时，局部邻域近似为树，每轮迭代仅需 $O(|E|)=O(n)$ 运算。逼近容量还依赖度分布和信道等条件。类似地，在 $\mathrm{BEC}_\varepsilon$ 上信念传播退化为“剥洋葱”算法：凡仅剩一个未知邻居的校验立即解出该位，直至译码成功或陷入无度-$1$ 校验的**停止集**（stopping set）。

更进一步，若直接要求二分 Tanner 图具备第 6 章的**无损顶点扩张性**，则无须借助随机信道假设，便可在最坏对抗错误模型下同时证明常数相对距离与严格线性时间 $O(n)$ 确定性译码——这便是 Sipser–Spielman 扩图码。

> [!IMPORTANT] 定理 17.19（Sipser–Spielman 扩图码与线性时间比特翻转译码）
> 设二分 Tanner 图 $G=(L, R, E)$ 满足 $|L|=n,\ |R|=m<n$，左侧正则度为常数 $d_L$ 且右侧最大度为常数 $d_R$，定义其对应二元线性码 $C\coloneqq\operatorname{ker}(H)\le\mathbb{F}_2^n$（码率 $R(C)\ge 1-m/n$）。称 $G$ 为**$(\alpha,\gamma)$-左顶点扩图**，若对任意满足 $1\le |S|\le \alpha n$ 的非空左部子集 $S\subseteq L$，其右部邻域满足 $|N(S)| > \gamma d_L |S|$。若扩张系数满足 $\gamma > \frac{3}{4}$，则：
>
> 1. **线性最小距离**：$d(C) > \alpha n$；
> 2. **线性时间比特翻转译码**：定义贪心**比特翻转算法**（Flip）：输入接收字 $y\in\mathbb{F}_2^n$，只要存在左部变量节点 $v\in L$ 关联的*不满足*校验数严格超过 $d_L/2$，便翻转位 $y_v$，重复直至不存在此类节点。则对任意最坏错误数 $|E_0| < (2\gamma - 1)\lfloor\alpha n\rfloor$（因 $\gamma>\frac{3}{4}$，容错比例严格大于 $\frac{\alpha}{2}$），算法在至多 $O(n)$ 次翻转内必收敛回唯一正确码字；因每步至多更新 $d_L d_R=O(1)$ 个相邻变量计数，维护待翻转队列时总时间为严格线性 $O(n)$。

**证明.** 首先建立**唯一邻域引理**：对任意非空子集 $S\subseteq L$ 且 $|S|\le \alpha n$，记 $U(S)\subseteq N(S)$ 为在 $S$ 中恰有唯一邻居的右部节点集合。所有从 $S$ 出发的 $d_L|S|$ 条边中，指向 $U(S)$ 的各占 $1$ 条，指向 $N(S)\setminus U(S)$ 的每个节点至少占 $2$ 条，故

$$
d_L|S| \ge |U(S)| + 2\bigl(|N(S)| - |U(S)|\bigr) = 2|N(S)| - |U(S)|.
$$

代入左扩张条件 $|N(S)| > \gamma d_L|S|$，移项立得

$$
|U(S)| \ge 2|N(S)| - d_L|S| > (2\gamma - 1)d_L|S|. \tag{17.11}
$$

(1) 任取非零向量 $x\in\mathbb{F}_2^n$，记支集 $S\coloneqq\operatorname{supp}(x)$。若 $1\le |S|\le \alpha n$，因 $\gamma>\frac{3}{4}>\frac{1}{2}$，由 (17.11) 有 $|U(S)| > 0$。任取 $c\in U(S)$，因 $c$ 在 $S$ 中仅连有唯一非零位，校验节点 $c$ 的模 $2$ 奇偶和必为 $1$（不满足），故 $x\notin C$，证得 $d(C) > \alpha n$。

(2) 由线性性不妨设发送全零码字，记第 $t$ 步后受损坐标集合为 $S_t\subseteq L$（初始 $|S_0|=|E_0|<(2\gamma-1)\lfloor\alpha n\rfloor$），当前不满足校验数为 $u_t$。每执行一次翻转，所选节点关联的不满足校验数 $>d_L/2$ 而满足校验数 $<d_L/2$，翻转后二者互换，故 $u_{t+1}\le u_t - 1$ 严格递减。由此算法至多运行 $u_0 \le d_L|S_0| = O(n)$ 步必然终止（每次翻转切换至多 $d_L$ 个邻校验状态，并更新其关联的至多 $d_L d_R=O(1)$ 个相邻变量节点计数，维护待翻转队列的总代价为 $O(n)$）。

现证全过程始终保持 $|S_t| < \lfloor\alpha n\rfloor$：

- **在 $0 < |S_t|\le\alpha n$ 时必不卡死**：每个唯一邻居 $c\in U(S_t)$ 仅连到 $S_t$ 中一点，故必为不满足校验；从而全部不满足校验与 $S_t$ 之间的边数至少为 $|U(S_t)| > (2\gamma-1)d_L|S_t| > \frac{1}{2}d_L|S_t|$（因 $\gamma>\frac{3}{4}\implies 2\gamma-1>\frac{1}{2}$）。由平均原理，$S_t$ 中必存在至少一个顶点关联严格多于 $d_L/2$ 个不满足校验，算法必继续推进。
- **永不越界**：因单步翻转至多使 $|S_t|$ 增大 $1$，反设存在首次达到 $|S_{t^*}|=\lfloor\alpha n\rfloor$ 的时刻 $t^*$。一方面由 (17.11)，此时不满足校验数满足 $u_{t^*}\ge |U(S_{t^*})| > (2\gamma-1)d_L\lfloor\alpha n\rfloor$；另一方面由 $u_t$ 严格单调递减，有 $u_{t^*} \le u_0 \le d_L|S_0| < (2\gamma-1)d_L\lfloor\alpha n\rfloor$，直接矛盾。

因此整个过程始终满足 $|S_t| < \lfloor\alpha n\rfloor$，算法终止时不可能停在 $0<|S_t|<\lfloor\alpha n\rfloor$，故必有 $S_t=\emptyset$，精确复原原始码字。 $\blacksquare$

**Polar 极化码与鞅极化定理**：尽管稀疏图码实测逼近容量，但首个在任意二元对称无记忆信道上*严格证明*达到容量且具备显式构造与 $O(N\log N)$ 译码的家族是极化码。对两份独立信道 $W$，施加 $2\times 2$ 核变换 $(u_1,u_2)\mapsto (u_1\oplus u_2, u_2)$ 并通过两路 $W$ 发送得到 $(y_1, y_2)$。按先后顺序译码诱导出两个合成信道：$W^-(y_1,y_2\mid u_1)$（将 $u_2$ 视作噪声先译 $u_1$）与 $W^+(y_1,y_2,u_1\mid u_2)$（利用已知 $u_1$ 再译 $u_2$）。由互信息链式法则，$I(W^-)+I(W^+) = I(u_1,u_2; y_1,y_2) = 2I(W)$，总容量守恒而两条信道一劣一优分化。

> [!IMPORTANT] 定理 17.20（$\mathrm{BEC}_\varepsilon$ 上的 Polar 鞅极化定理）
> 设初始信道为 $\mathrm{BEC}_\varepsilon$（$\varepsilon\in(0,1)$）。对递归核变换定义的合成擦除信道，其擦除率按映射 $z\mapsto 2z-z^2$（对应 $W^-$）与 $z\mapsto z^2$（对应 $W^+$）演化。定义随机过程 $\{Z_n\}_{n\ge 0}$：$Z_0=\varepsilon$，且给定 $Z_n$ 后以各 $1/2$ 概率独立转移为
>
> $$
> Z_{n+1} =
>   \begin{cases}
>     2 Z_n - Z_n^2 = Z_n + Z_n(1-Z_n), & \text{概率 } 1/2, \\
>     Z_n^2 = Z_n - Z_n(1-Z_n), & \text{概率 } 1/2.
>   \end{cases}
> $$
>
> 则 $\{Z_n\}$ 为 $[0,1]$ 上的有界鞅，且对任意固定阈值 $\delta\in(0,1/2)$，成立极化极限：
>
> $$
> \lim_{n\to\infty} \mathbb{P}\bigl(Z_n \in [\delta, 1-\delta]\bigr) = 0,
>   \qquad
>   \lim_{n\to\infty} \mathbb{P}(Z_n < \delta) = 1-\varepsilon. \tag{17.12}
> $$

**证明.** 对任意 $n\ge 0$，直接算条件期望得 $\mathbb{E}[Z_{n+1}\mid Z_n] = \tfrac12(2Z_n-Z_n^2) + \tfrac12 Z_n^2 = Z_n$，故 $\{Z_n\}$ 是有界鞅，特别地 $\mathbb{E}[Z_n]=\varepsilon$ 恒成立（对应深度 $n$ 全部 $2^n$ 条合成信道的平均容量恒等于 $1-\varepsilon$）。

令非负随机变量 $V_n \coloneqq Z_n(1-Z_n)$。将 $Z_{n+1} = Z_n \pm V_n$ 平方并取条件期望，交叉项 $\pm 2 Z_n V_n$ 恰好抵消：

$$
\mathbb{E}[Z_{n+1}^2 \mid Z_n] = Z_n^2 + V_n^2
  \implies
  \mathbb{E}[Z_{n+1}^2] - \mathbb{E}[Z_n^2] = \mathbb{E}[V_n^2].
$$

对 $n=0,1,\dots,N-1$ 裂项求和得 $\sum_{n=0}^{N-1} \mathbb{E}[V_n^2] = \mathbb{E}[Z_N^2] - \varepsilon^2 \le 1$。因非负级数部分和有界，必有 $\lim_{n\to\infty}\mathbb{E}[V_n^2]=0$。

对任意 $\delta\in(0,1/2)$，若 $Z_n\in[\delta,1-\delta]$，则 $V_n = Z_n(1-Z_n) \ge \delta(1-\delta)$。由 Markov 不等式：

$$
\mathbb{P}\bigl(Z_n\in[\delta,1-\delta]\bigr)
  \le \frac{\mathbb{E}[V_n^2]}{\delta^2(1-\delta)^2} \longrightarrow 0
  \qquad (n\to\infty).
$$

为确定两端质量分配，令示性变量 $B_n \coloneqq \mathbf{1}_{\{Z_n > 1/2\}}$。逐点检查可知：若 $Z_n\le 1/2$，则 $|Z_n-B_n|=Z_n\le 2Z_n(1-Z_n)=2V_n$；若 $Z_n>1/2$，则 $|Z_n-B_n|=1-Z_n\le 2Z_n(1-Z_n)=2V_n$。结合 Cauchy–Schwarz 不等式得

$$
\bigl|\mathbb{E}[Z_n] - \mathbb{P}(Z_n > 1/2)\bigr|
  \le \mathbb{E}\bigl|Z_n - B_n\bigr|
  \le 2\mathbb{E}[V_n] \le 2\sqrt{\mathbb{E}[V_n^2]} \longrightarrow 0.
$$

因 $\mathbb{E}[Z_n]=\varepsilon$ 且中段 $[\delta,1-\delta]$ 概率趋零，立得 $\mathbb{P}(Z_n > 1-\delta)\to\varepsilon$ 及 $\mathbb{P}(Z_n < \delta)\to 1-\varepsilon$。 $\blacksquare$

要从固定阈值的极化推出块误码率，还需引用快速极化定理。记 $N=2^n$，取 $0<\beta<\beta'<1/2$，则擦除率低于 $2^{-N^{\beta'}}$ 的合成信道比例趋于 $1-\varepsilon$。在这些信道上按任意固定码率 $R<1-\varepsilon$ 传输信息位，将其余位置冻结为 $0$。逐次抵消译码需 $O(N\log N)$ 时间，按首次出错的位置取并集界，块误码率至多为 $N2^{-N^{\beta'}}=O(2^{-N^\beta})$。

**局部可译码**（LDC）：前文全部译码器均需读取整个长为 $n$ 的接收字。若只需恢复原始消息的*某单个坐标* $x_i$，能否只查询极少数随机位置？称编码 $E:\Sigma^k\to\Sigma^n$ 为 $(q,\delta,\varepsilon)$-**局部可译码**，若存在随机化算法，在任意满足 $\Delta(y, E(x))\le \delta n$ 的受损字 $y$ 上，对每个 $i\in[k]$ 至多查询 $y$ 的 $q$ 个坐标，便以至少 $1-\varepsilon$ 概率输出正确 $x_i$。

> [!IMPORTANT] 命题 17.21（Hadamard 码是 $2$-查询局部可译码）
> 二元 Hadamard 码 $E:\mathbb{F}_2^k\to\mathbb{F}_2^{2^k}$ 将 $x\in\mathbb{F}_2^k$ 映为全体线性函数值 $E(x)_u \coloneqq \langle x, u\rangle\bmod 2$（$u\in\mathbb{F}_2^k$）。它是一个 $(2, \delta, 2\delta)$-局部可译码（对任意 $\delta\in[0,1/2)$）。

**证明.** 欲恢复 $x_i = \langle x, e_i\rangle$（$e_i$ 为第 $i$ 个标准基向量），译码器从 $\mathbb{F}_2^k$ 均匀随机抽取 $u$，仅查询接收字 $y$ 的两个坐标 $y(u)$ 与 $y(u\oplus e_i)$，输出 $y(u)\oplus y(u\oplus e_i)$。因 $u$ 与 $u\oplus e_i$ 各自边际分布皆在 $\mathbb{F}_2^k$ 上严格均匀，而受损位置比例至多 $\delta$，故 $\mathbb{P}\bigl(y(u)\neq E(x)_u\bigr)\le\delta$ 且 $\mathbb{P}\bigl(y(u\oplus e_i)\neq E(x)_{u\oplus e_i}\bigr)\le\delta$。由联合界，两查询点全未受损的概率至少 $1-2\delta$；此时 $y(u)\oplus y(u\oplus e_i) = \langle x, u\rangle \oplus \langle x, u\oplus e_i\rangle = \langle x, e_i\rangle = x_i$。 $\blacksquare$

Hadamard 码虽仅需 $2$ 次查询，但块长 $2^k$ 呈指数增长；借助低次多元多项式的 Reed–Muller 码（在随机直线上做单变量插值）可把块长压至多项式级（同时查询数升至多对数或亚多项式级），这正是第 14 章概率可检验证明（PCP）的核心构造构件。

#### 例 17.22（两级极化分裂与 Hadamard 局部恢复）

对 $\mathrm{BEC}_{1/2}$，一级极化得 $(W^-, W^+) = (3/4, 1/4)$；二级极化得四条合成信道擦除率 $(15/16, 9/16, 7/16, 1/16)$，均值仍精确守恒于 $1/2$，而两端已分别靠近完全擦除与几乎无噪。对 $k=3$ 的 Hadamard 码（块长 $8$），消息 $x=(1,0,1)$ 编码为按字典序索引的 $8$ 比特字 $(0,1,0,1,1,0,1,0)$；即使 $u=(0,1,0)$ 处遭篡改，恢复 $x_1$ 时只要随机 $u$ 避开 $(0,1,0)$ 与 $(1,1,0)$（概率 $6/8=3/4$），$y(u)\oplus y(u\oplus e_1)$ 仍准确输出 $1$。

## 17.4 算法实现：Python $\mathbb{F}_{257}$ Reed–Solomon 满载译码与 LDPC 译码

本节用 Python（标准库与 NumPy，固定随机种子）实现两类现代译码算法：

1. 在素域 $\mathbb{F}_{257}$ 上构造 $\mathrm{RS}_{257}[16, 6]$ 码（最小距离 $d=11$，满载纠错半径 $e=5$），完整实现定理 17.14 的 Berlekamp–Welch 线性化译码器（有限域高斯消元解 $(E, Q)$ 与多项式长除 $Q/E$），对 $40$ 组随机消息与满载 $5$ 错图样全部实现 $100\%$ 精确复原。
2. 构造无 $4$-圈的准循环 $(3,6)$-正则 LDPC 码（校验矩阵 $H\in\mathbb{F}_2^{24\times 48}$ 的二元秩为 $22$，实际码率 $R=(48-22)/48=13/24$），利用线性与信道对称性在全零码字与 $\mathrm{BSC}_p$（$p\in\{0.03, 0.05, 0.07\}$）下对比裸信道误比特率与式 (17.10) Tanner 图和积信念传播译码后的误比特率与帧成功率。

### Python $\mathbb{F}_{257}$ Reed–Solomon 满载译码与 LDPC Tanner 图和积实验

```python
import numpy as np

P = 257  # prime field GF(257)

def poly_eval(c, x):
    val = 0
    for coef in reversed(c):
        val = (val * x + coef) % P
    return val

def poly_div(num, den):
    # Polynomial long division over GF(257)
    a = list(num)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    b = list(den)
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    db, inv_lead = len(b) - 1, pow(b[-1], P - 2, P)
    q = [0] * max(1, len(a) - db)
    while len(a) - 1 >= db and any(a):
        shift = len(a) - 1 - db
        fac = a[-1] * inv_lead % P
        q[shift] = fac
        for j, bj in enumerate(b):
            a[shift + j] = (a[shift + j] - fac * bj) % P
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return q, a

def solve_mod_p(A, b):
    m, n = len(A), len(A[0])
    M = [row[:] + [bi % P] for row, bi in zip(A, b)]
    piv_cols, r = [], 0
    for col in range(n):
        if r == m:
            break
        piv = next((i for i in range(r, m) if M[i][col]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][col], P - 2, P)
        M[r] = [x * inv % P for x in M[r]]
        for i in range(m):
            if i != r and M[i][col]:
                f = M[i][col]
                M[i] = [(x - f * y) % P
                        for x, y in zip(M[i], M[r])]
        piv_cols.append(col)
        r += 1
    x = [0] * n
    for row_i, pc in enumerate(piv_cols):
        x[pc] = M[row_i][n]
    return x

def bw_decode(xs, ys, k, e):
    # Solve $Q(x_i) - y_i E_{low}(x_i) = y_i x_i^e$
    nq = k + e
    A, rhs = [], []
    for x, y in zip(xs, ys):
        row = [pow(x, j, P) for j in range(nq)]
        row += [(-y * pow(x, j, P)) % P for j in range(e)]
        A.append(row)
        rhs.append((y * pow(x, e, P)) % P)
    sol = solve_mod_p(A, rhs)
    Q = sol[:nq]
    E = sol[nq:] + [1]
    f, rem = poly_div(Q, E)
    assert all(r == 0 for r in rem)
    return (f + [0] * k)[:k]

def make_qc_ldpc():
    # 24x48 (3,6)-regular quasi-cyclic LDPC, 4-cycle free
    L = 8
    shifts = [
        [0, 0, 0, 0, 0, 0],
        [0, 1, 2, 3, 4, 5],
        [0, 2, 5, 1, 6, 4],
    ]
    H = np.zeros((3 * L, 6 * L), dtype=int)
    for bi in range(3):
        for bj in range(6):
            s = shifts[bi][bj]
            for r in range(L):
                H[bi * L + r, bj * L + (r + s) % L] = 1
    return H

def bp_decode_bsc(H, y, p, iters=20):
    m, n = H.shape
    llr0 = np.where(y == 0, np.log((1 - p) / p),
                    -np.log((1 - p) / p))
    v_adj = [np.flatnonzero(H[:, v]) for v in range(n)]
    c_adj = [np.flatnonzero(H[c, :]) for c in range(m)]
    m_c2v = np.zeros((m, n))
    m_v2c = np.zeros((m, n))
    for _ in range(iters):
        for v in range(n):
            tot = llr0[v] + m_c2v[v_adj[v], v].sum()
            for c in v_adj[v]:
                m_v2c[c, v] = tot - m_c2v[c, v]
        for c in range(m):
            nb = c_adj[c]
            th = np.tanh(np.clip(m_v2c[c, nb] / 2.0, -18, 18))
            for idx, v in enumerate(nb):
                prod = np.prod(np.delete(th, idx))
                prod = np.clip(prod, -1 + 1e-12, 1 - 1e-12)
                m_c2v[c, v] = 2.0 * np.arctanh(prod)
        post = llr0 + m_c2v.sum(axis=0)
        xhat = (post < 0).astype(int)
        if np.all((H @ xhat) % 2 == 0):
            return xhat
    return (llr0 + m_c2v.sum(axis=0) < 0).astype(int)

rng = np.random.default_rng(2026)

# 1. RS[16, 6] over GF(257) full-load (e=5) test
n_rs, k_rs, e_rs = 16, 6, 5
xs = list(range(1, n_rs + 1))
ok_rs = 0
for _ in range(40):
    msg = rng.integers(0, P, size=k_rs).tolist()
    cw = [poly_eval(msg, x) for x in xs]
    rx = cw[:]
    for pos in rng.choice(n_rs, size=e_rs, replace=False):
        rx[pos] = (rx[pos] + int(rng.integers(1, P))) % P
    rec = bw_decode(xs, rx, k_rs, e_rs)
    if rec == msg:
        ok_rs += 1
assert ok_rs == 40
print(f"RS_257[16,6] e=5 BW decoded: {ok_rs}/40")

# 2. LDPC [48,26] sum-product BP experiment on BSC
H = make_qc_ldpc()
basis = {}
for row in H:
    bits = sum(int(x) << j for j, x in enumerate(row))
    while bits:
        pivot = bits.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = bits
            break
        bits ^= basis[pivot]
assert len(basis) == 22
n_ld = H.shape[1]
trials = 200
for p in (0.03, 0.05, 0.07):
    raw_err, bp_err, frame_ok = 0, 0, 0
    for _ in range(trials):
        noise = (rng.random(n_ld) < p).astype(int)
        raw_err += int(noise.sum())
        xhat = bp_decode_bsc(H, noise, p)
        e_cnt = int(xhat.sum())
        bp_err += e_cnt
        if e_cnt == 0:
            frame_ok += 1
    r_ber = raw_err / (trials * n_ld)
    b_ber = bp_err / (trials * n_ld)
    print(f"BSC p={p:.2f}: raw={r_ber:.4f} BP={b_ber:.4f} "
          f"ok={frame_ok}/{trials}")
```

**实际运行输出与解读**：

```text
RS_257[16,6] e=5 BW decoded: 40/40
BSC p=0.03: raw=0.0268 BP=0.0051 ok=190/200
BSC p=0.05: raw=0.0507 BP=0.0180 ok=168/200
BSC p=0.07: raw=0.0723 BP=0.0436 ok=123/200
```

在 $\mathbb{F}_{257}$ 上，Berlekamp–Welch 算法在满载 $e=5=\lfloor (16-6)/2\rfloor$ 个随机未知错误下实现 $40/40$ 零失误译码；在仅 $48$ 比特短块长的无 $4$-圈 $(3,6)$-正则 LDPC 码上（本实验固定发送全零码字），Tanner 图和积译码在 $p=0.03$ 处将误比特率从 $0.0268$ 降至 $0.0051$（$190/200$ 帧完全无误），在 $p=0.05$ 与 $p=0.07$ 处亦显著压低误码率。

> [!NOTE] 多维视角与跨卷贯通：从多项式求值到密码、隐私与统计下界
> 本章的信息论不变量与纠错码结构在全书多个核心领域反复涌现：
>
> 1. **代数与算法接口**：在适当选取求值点时，Reed–Solomon 码的编码和伴随式计算可调用第 16 章的有限域 NTT；BCH 码与代数几何码依托卷四第 7 章分圆陪集与卷四第 12 章 Riemann–Roch 定理；LDPC 码的扩展图分析与第 6 章谱图论、扩张图紧密耦合。
> 2. **密码与零知识接口**：第 18 章的 Shamir 门限秘密共享在数学上恰好是 Reed–Solomon 码的擦除恢复（同时借随机高次系数换取信息论完美隐私）；基于 FRI 的透明零知识证明（STARK）则直接依赖 Reed–Solomon 码的列表译码邻近性界 $1-\sqrt{R}$；McEliece 码密码则以一般随机线性码的译码困难性构造后量子加密。
> 3. **复杂度与统计接口**：Hadamard 与 Reed–Muller 局部可译码是第 14 章 PCP 定理与硬核放大（第 18 章 Goldreich–Levin 定理本质上即 Hadamard 列表译码）的骨架；而在卷七第 6 章统计决策论中，完全相同的互信息、数据处理不等式与 Fano 不等式（该卷取自然对数 $\ln$／奈特，与本卷 $\log_2$／比特相差 $\ln 2$ 倍，Pinsker 常数亦相应换算）被用来证明任何学习算法在样本不足时的极小极大估计下界。

## 本章习题

1. **17.1** **[基础]**  设无记忆信源的四个符号概率依次为 $(1/2, 1/4, 1/8, 1/8)$，求其 Shannon 熵 $H(X)$、最优二元前缀码及 Kraft 和，并说明为何平均码长恰等于 $H(X)$。再说明 $[7,4,3]_2$ 二元码最多可纠正多少个未知错误、最多可恢复多少个已知擦除。
2. **17.2** **[基础]**  设 $C\subseteq\mathbb{F}_q^n$ 为 $[n,k,d]_q$ 线性码，校验矩阵为 $H\in\mathbb{F}_q^{(n-k)\times n}$。证明：(1) $d(C)=\min_{c\in C\setminus\{0\}}\mathrm{wt}(c)$；(2) $d(C)$ 恰好等于 $H$ 中线性相关列向量的最小个数。
3. **17.3** **[进阶]**  利用定理 17.10 的 Hamming 界证明任意二元、块长 $n=7$、最小距离 $d=3$ 的码（不限线性）至多含 $16$ 个码字；显式写出 $[7,4,3]_2$ Hamming 码的校验矩阵 $H$，并解释如何通过单次伴随式（syndrome）$s=Hy^\top$ 在 $O(n)$ 步内纠正任意 $1$ 位翻转错误。
4. **17.4** **[进阶]**  对翻转概率 $p\in[0,1/2]$ 的 $\mathrm{BSC}_p$ 与擦除概率 $\varepsilon\in[0,1]$ 的 $\mathrm{BEC}_\varepsilon$，由互信息定义直接证明二者的信道容量分别为 $C(\mathrm{BSC}_p)=1-h_2(p)$ 与 $C(\mathrm{BEC}_\varepsilon)=1-\varepsilon$，并指明达到容量的最优输入分布。
5. **17.5** **[挑战]**  证明 Guruswami–Sudan 列表译码（定理 17.15）中的重数平移引理：对二元多项式 $Q(X,Y)=\sum_{i,j} c_{i,j} X^i Y^j\in\mathbb{F}_q[X,Y]$，将平移多项式展开为 $Q(X+\alpha, Y+\beta)=\sum_{u,v\ge 0} Q^{(u,v)}(\alpha,\beta) X^u Y^v$，推导 Hasse 偏导系数 $Q^{(u,v)}(\alpha,\beta)=\sum_{i\ge u, j\ge v} \binom{i}{u}\binom{j}{v} c_{i,j}\alpha^{i-u}\beta^{j-v}$；证明若所有 $u+v<r$ 的系数为零且 $f(\alpha)=\beta$，则 $(X-\alpha)^r \mid Q(X, f(X))$，并解释为何令 $r\to\infty$ 能把可纠错误率从 $1-\sqrt{2R}$ 推升至 $1-\sqrt{R}$。
6. **17.6** **[编程]**  编写自包含 Python（NumPy）程序，在素域 $\mathbb{F}_{17}$ 上对 $\mathrm{RS}_{17}[16, 2]$ 码（最小距离 $d=15$，唯一译码上限 $e_{\mathrm{uniq}}=7$）实现 Sudan 列表译码（重数 $r=1$，加权次数 $D=5$）：构造两条互异一次多项式 $f_1(X)=3X+2$ 与 $f_2(X)=7X+5$，合成一个与 $f_1$ 恰错 $9$ 位（吻合 $7$ 位）、与 $f_2$ 恰错 $8$ 位（吻合 $8$ 位）的接收字 $y$（两者皆超过唯一译码界 $7$），通过求解 $\mathbb{F}_{17}$ 齐次线性系统找到非零插值多项式 $Q(X,Y)$ 并抽取全部满足 $Q(X,f(X))\equiv 0$ 且吻合数 $\ge 6$ 的候选项，验证列表同时精确还原 $f_1$ 与 $f_2$。
