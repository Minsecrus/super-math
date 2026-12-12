# 第 3 章 极值图论、图结构与线性代数/熵方法

> [!TIP] 局部禁忌如何制约全局结构：极值、正则性与代数/熵方法
> 如果在 $10$ 位参会者之间安排单对单会谈，并禁止出现任意 $3$ 人两两会面（无三角形），最多能安排多少场会谈？直觉上把参会者均分为 $5$ 人两组、只安排跨组会谈，可得 $25$ 场；事实上，这一简单构造已经达到所有无三角形图边数的上界。更一般地，极值图论研究的核心问题是：当一张大图禁止出现某种局部模式 $H$ 时，其全局边数、结构与对称性会被压缩到什么程度？
>
> 本章按三条互补的思想脉络展开极值与结构图论：
>
> 1. **极值与 Ramsey 刚性**：由局部鸽巢递推导出 Ramsey 数上界，再用归纳、Zykov 对称化与概率三种截然不同的证法确立 Tur\'an 定理，并经 Erd\H{o}s–Stone–Simonovits 定理将任意非二部禁图的渐近边密度完全化归为色数。
> 2. **正则分解与结构骨架**：Szemerédi 正则性引理揭示任何稠密图无论多么杂乱，都可划分为常数个类随机块，从而借三角形移除引理把“局部稀有”转化为“整体可删”；在稀疏侧，平面图 Euler 公式、五色定理与树宽则给出清晰的拓扑-树状骨架。
> 3. **线性代数与信息论压缩**：当组合双计数触及瓶颈时，将集合族映入有限域向量空间（奇偶城、Frankl–Wilson 多项式方法）或引入随机变量的 Shannon 熵（Shearer 不等式），能以简洁的维数与熵的次可加性直接给出组合规模上界。

## 3.1 Ramsey 上下界、Tur\'an 定理与 Erd\H{o}s–Stone–Simonovits

约定本章讨论的图 $G=(V,E)$ 均为有限简单无向图，记顶点数 $v(G)=|V|$、边数 $e(G)=|E|$，补图为 $\overline{G}$。

> [!NOTE] 定义 3.1（邻域、子图、独立集与极值数）
> 设 $G=(V,E)$ 为简单图。顶点 $v\in V$ 的**开邻域**（open neighborhood）定义为 $N_G(v)\coloneqq\{u\in V : uv\in E\}$，度为 $d_G(v)\coloneqq|N_G(v)|$。称 $H=(V',E')$ 为 $G$ 的**子图**，若 $V'\subseteq V$ 且 $E'\subseteq E$；若 $E'$ 恰为 $E$ 中两端均落于 $V'$ 的全部边，则称 $H=G[V']$ 为由 $V'$ 张成的**诱导子图**（induced subgraph）。若 $I\subseteq V$ 内部无边，则称 $I$ 为**独立集**（independent set），最大独立集大小记为 $\alpha(G)$；若 $K\subseteq V$ 两两相邻，则称 $K$ 为团，最大团大小记为 $\omega(G)$。
>
> 给定禁图 $H$，称不含 $H$ 作为子图的图是 **$H$-自由**（$H$-free）的，并定义**极值数**（Tur\'an 数）为
>
> $$
> \mathrm{ex}(n, H) \coloneqq \max\bigl\{e(G) : v(G)=n,\ G\text{ 为 }H\text{-自由}\bigr\}.
> $$

在极值图论中，另一端的基本问题是保证必然出现同色子结构的最小规模。

> [!NOTE] 定义 3.2（Ramsey 数与 Tur\'an 图）
> 1. 对正整数 $s,t\ge 1$，定义**Ramsey 数** $R(s,t)$ 为最小的正整数 $N$，使得对完全图 $K_N$ 的边作任意红蓝二着色，必存在红团 $K_s$ 或蓝团 $K_t$。
> 2. 对整数 $n\ge 1$ 与 $r\ge 1$，定义 **Tur\'an 图** $T_{n,r}$ 为将 $n$ 个顶点尽可能均匀划分为 $r$ 个独立部（各部大小相差至多 $1$，即 $\lfloor n/r\rfloor$ 或 $\lceil n/r\rceil$）后，在所有不同部顶点间连满边所得的完全 $r$-部图。特别地，当 $r=2$ 时 $T_{n,2}=K_{\lfloor n/2\rfloor,\lceil n/2\rceil}$ 为平衡**完全二部图**。

> [!IMPORTANT] 定理 3.3（Ramsey 递推上界与对角二项界）
> 对所有整数 $s,t\ge 2$，Ramsey 数 $R(s,t)$ 存在且满足递推不等式
>
> $$
> R(s,t) \le R(s-1, t) + R(s, t-1), \tag{3.1}
> $$
>
> 且当 $R(s-1,t)$ 与 $R(s,t-1)$ 同为偶数时，上界可严格改进 $1$（即 $R(s,t)\le R(s-1,t)+R(s,t-1)-1$）。由此推出闭式上界
>
> $$
> R(s,t) \le \binom{s+t-2}{s-1},
>   \qquad
>   R(k,k) \le \binom{2k-2}{k-1} < 4^{k-1}.
> $$

**证明.** 对 $s+t$ 作归纳。边界情形 $R(1,t)=R(s,1)=1$ 与 $R(2,t)=t, R(s,2)=s$ 显然成立且满足 $\binom{s+t-2}{s-1}$。设 $s,t\ge 2$ 且 $a\coloneqq R(s-1,t), b\coloneqq R(s,t-1)$ 均有限。在 $N=a+b$ 顶点的红蓝边着色 $K_N$ 中任取一点 $v$，其余 $N-1=a+b-1$ 条关联边分为红邻域 $N_R(v)$ 与蓝邻域 $N_B(v)$。由鸽巢原理，必有 $|N_R(v)|\ge a$ 或 $|N_B(v)|\ge b$：若 $|N_R(v)|\ge a=R(s-1,t)$，则 $N_R(v)$ 内部或含红 $K_{s-1}$（连同 $v$ 构成红 $K_s$），或含蓝 $K_t$；若 $|N_B(v)|\ge b=R(s,t-1)$，则对称地产生红 $K_s$ 或蓝 $K_t$。此即 (3.1)。

进一步，若 $a,b$ 同为偶数，考虑 $N=a+b-1$（奇数）顶点的任意着色。若每个顶点红度均 $\le a-1$ 且蓝度均 $\le b-1$，因总度为 $N-1=(a-1)+(b-1)$，迫使每个顶点的红度恰好等于奇数 $a-1$；然而在奇数个顶点上红度之和 $N(a-1)$ 为奇数，违背握手引理（边数两倍必为偶数），矛盾。故必存在一点满足 $|N_R(v)|\ge a$ 或 $|N_B(v)|\ge b$，从而 $R(s,t)\le a+b-1$。最后由 Pascal 恒等式 $\binom{s+t-3}{s-2}+\binom{s+t-3}{s-1}=\binom{s+t-2}{s-1}$ 归纳即得二项式上界。 $\blacksquare$

作为对比，第 4 章将用概率一阶矩给出指数下界 $R(k,k) > 2^{k/2}$（对 $k\ge 3$），将对角 Ramsey 数夹在 $[2^{k/2}, 4^k]$ 之间。

下面转入极值图论的核心结果——Tur\'an 定理。我们用三种不同方法给出完整证明，分别体现结构归纳、局部对称化与概率方法的思路。

> [!IMPORTANT] 定理 3.4（Tur\'an 定理）
> 对任意整数 $n,r\ge 1$，任意 $n$-顶点 $K_{r+1}$-自由图 $G$ 满足
>
> $$
> e(G) \le e(T_{n,r}) \le \left(1 - \frac{1}{r}\right)\frac{n^2}{2}, \tag{3.2}
> $$
>
> 且第一处等号成立当且仅当 $G \cong T_{n,r}$（特别地，$r=2$ 即 Mantel 定理：$e(G)\le \lfloor n^2/4\rfloor$）。

**证明.** 先说明完全 $r$-部图中的最值：设完全 $r$-部图各部大小为 $n_1,\dots,n_r$（$\sum n_i=n$），其边数为 $\frac{1}{2}(n^2-\sum_{i=1}^r n_i^2)$。若存在两部满足 $n_a\ge n_b+2$，将一大部顶点移至小部使 $n_a^2+n_b^2$ 严格减小 $2(n_a-n_b-1)\ge 2$，边数严格增大。因此 $T_{n,r}$ 在全部 $r$-部图中唯一最大化边数；由 Cauchy–Schwarz 不等式 $\sum_{i=1}^r n_i^2 \ge n^2/r$ 立得 $e(T_{n,r})\le (1-1/r)n^2/2$。以下给出 $e(G)\le e(T_{n,r})$ 的三种独立证明：

**证法一（最大度邻域归纳法，含唯一性）**。对 $r$ 归纳。当 $r=1$ 时 $G$ 无边，结论平凡。设 $r\ge 2$ 且命题对 $r-1$ 成立。取 $G$ 中一个最大度顶点 $v$（记 $d\coloneqq d_G(v)$），令 $A\coloneqq N_G(v)$、$B\coloneqq V\setminus A$（含 $v$）。因 $G$ 不含 $K_{r+1}$，诱导子图 $G[A]$ 必不含 $K_r$，由归纳假设有 $e(G[A])\le e(T_{d, r-1})$。按 $B$ 中顶点度数分解全图边数：

$$
e(G) = e(G[A]) + e(A,B) + e(G[B])
  = e(G[A]) + \sum_{x\in B} d_G(x) - e(G[B]).
$$

因对每个 $x\in B$ 均有 $d_G(x)\le d$ 且 $e(G[B])\ge 0$，得

$$
e(G) \le e(T_{d, r-1}) + (n-d)d \le e(T_{n,r}),
$$

最后一步是因为 $e(T_{d,r-1}) + (n-d)d$ 恰为将 $A$ 均分 $r-1$ 部、$B$ 作为独立第 $r$ 部的完全 $r$-部图之边数。若取等，则必有 $e(G[B])=0$（$B$ 独立）、每个 $x\in B$ 度恰为 $d$（$A$ 与 $B$ 间全连）、$G[A]\cong T_{d,r-1}$，且 $r$ 部大小均衡，故 $G\cong T_{n,r}$。

**证法二**（Zykov 对称化）。在所有 $n$-顶点 $K_{r+1}$-自由图中选取边数最大者 $G$。断言 $G$ 中“不相邻”关系 $u\not\sim v$ 是等价关系（即 $G$ 必为完全多部图）。否则存在三个顶点 $u,v,w$ 满足 $u\not\sim v, v\not\sim w$ 但 $uw\in E(G)$。分两种情形：

- 若 $d(u)>d(v)$ 或 $d(w)>d(v)$（不妨设 $d(u)>d(v)$），删去 $v$ 的所有关联边，并将 $v$ 连向 $N_G(u)$ 的全部顶点（称为把 $v$ **克隆**为 $u$）。新图 $G'$ 中 $u,v$ 仍不相邻，故任何团至多含 $u,v$ 之一，从而 $G'$ 仍为 $K_{r+1}$-自由，而边数净增 $d(u)-d(v)>0$，与 $G$ 边数极大矛盾。
- 若 $d(v)\ge d(u)$ 且 $d(v)\ge d(w)$，则同时将 $u$ 与 $w$ 都克隆为 $v$。因新图中 $\{u,v,w\}$ 为独立集，$G'$ 仍为 $K_{r+1}$-自由；原有边 $uw$ 被删去后避免重复扣减，净增边数为 $(d(v)-d(u)) + (d(v)-d(w)) + 1 \ge 1 > 0$，同样矛盾。

因此不相邻关系必具传递性，$V(G)$ 划分为若干独立部且不同部之间全连。因不含 $K_{r+1}$，部数至多为 $r$，从而 $G\cong T_{n,r}$。

**证法三（随机排列概率证法，直接导出二次上界）**。均匀随机选取 $V(G)$ 的一个全排列 $\pi$，定义随机顶点子集

$$
S \coloneqq \bigl\{v\in V(G) : \text{在 }\pi\text{ 中 }v\text{ 排在所有与 }v\text{ 不相邻的顶点之前}\bigr\}.
$$

显然 $S$ 中任意两点必然相邻（否则靠后者违背定义），故 $S$ 构成 $G$ 的一个团。因 $G$ 不含 $K_{r+1}$，恒有 $|S|\le r$。另一方面，对每个固定顶点 $v$，其非邻点（含自身）共有 $n-d_G(v)$ 个，在均匀随机排列中 $v$ 排在这 $n-d_G(v)$ 个点最前的概率恰为 $\frac{1}{n-d_G(v)}$。由期望线性性得

$$
r \ge \mathbb{E}[|S|] = \sum_{v\in V(G)} \frac{1}{n - d_G(v)}.
$$

由 Cauchy–Schwarz 不等式，

$$
n^2
  \le \Bigl(\sum_{v\in V}(n - d_G(v))\Bigr)\Bigl(\sum_{v\in V}\frac{1}{n - d_G(v)}\Bigr)
  \le \bigl(n^2 - 2e(G)\bigr)\cdot r,
$$

整理即得 $e(G)\le \left(1-\frac{1}{r}\right)\frac{n^2}{2}$。 $\blacksquare$

若禁图 $H$ 不再是完全图，而是任意一般简单图，其渐近极值密度如何？当 $H$ 为二部图（$\chi(H)=2$）时，边数为次二次阶；当 $\chi(H)\ge 3$ 时，色数唯一决定渐近密度。

> [!IMPORTANT] 定理 3.5（K\H{o}v\'ari–S\'os–Tur\'an 与 Erd\H{o}s–Stone–Simonovits 定理）
> 1. **KST 二部图上界**：对任意正整数 $2\le s\le t$，存在仅依赖 $s,t$ 的常数使
>
> $$
> \mathrm{ex}(n, K_{s,t}) \le \frac{1}{2}(t-1)^{1/s} n^{2-1/s} + \frac{s-1}{2}n.
> $$
>
>   特别地，对 $4$-圈 $C_4=K_{2,2}$ 有精确界 $\mathrm{ex}(n, C_4) \le \frac{n}{4}\bigl(1+\sqrt{4n-3}\bigr)$。
> 2. **Erd\H{o}s–Stone–Simonovits 定理**：对任意含至少一条边的固定图 $H$，
>
> $$
> \mathrm{ex}(n, H) = \left(1 - \frac{1}{\chi(H)-1} + o(1)\right)\frac{n^2}{2}, \qquad n\to\infty. \tag{3.3}
> $$

**证明.** **(1) 双计数证 KST**。设 $G$ 为 $n$-顶点 $K_{s,t}$-自由图，统计形如 $(v, A)$ 的“$s$-爪”个数（其中 $A\subseteq N_G(v)$ 且 $|A|=s$）。按中心顶点 $v$ 求和恰为 $\sum_{v\in V}\binom{d(v)}{s}$；按 $s$-元子集 $A\in\binom{V}{s}$ 求和，每个 $A$ 至多有 $t-1$ 个公共邻点（否则构成 $K_{s,t}$），故

$$
\sum_{v\in V} \binom{d(v)}{s} \le (t-1)\binom{n}{s}.
$$

利用凸函数 $f(x)\coloneqq\binom{x}{s}$（在 $x\ge s-1$ 上为凸，且在 $[0,s-1]$ 置 $0$）的 Jensen 不等式，记平均度 $\bar{d}=2e(G)/n$：

$$
n\frac{(\bar{d}-s+1)^s}{s!} \le n\binom{\bar{d}}{s} \le \sum_{v\in V}\binom{d(v)}{s} \le (t-1)\frac{n^s}{s!},
$$

取 $s$ 次方根即得 $\bar{d} \le (t-1)^{1/s} n^{1-1/s} + s-1$，乘以 $n/2$ 即证。对 $s=t=2$，直接展开 $\sum_v \binom{d(v)}{2} \ge \frac{n}{2}\bar{d}(\bar{d}-1)$ 与上界 $\binom{n}{2}$ 解二次不等式立得 $\mathrm{ex}(n,C_4)\le \frac{n}{4}(1+\sqrt{4n-3})$。

**(2) 由 Erd\H{o}s–Stone 扩张定理推导 ESS**。记 $r\coloneqq\chi(H)-1\ge 1$。下界立得：Tur\'an 图 $T_{n,r}$ 色数为 $r<\chi(H)$，不可能包含 $H$ 作为子图，故 $\mathrm{ex}(n,H)\ge e(T_{n,r})=(1-\frac{1}{r}-o(1))\frac{n^2}{2}$。上界调用经典的 Erd\H{o}s–Stone 定理（亦可用第 3.2 节的正则性引理加 Tur\'an 计数直接导出）：对任意固定 $r\ge 1, t\ge 1$ 与 $\varepsilon>0$，当 $n$ 充分大时，任何边数超过 $(1-\frac{1}{r}+\varepsilon)\frac{n^2}{2}$ 的 $n$-顶点图必含完全 $(r+1)$-部扩张图 $K_{r+1}(t)$（每部大小 $t$）。令 $t\coloneqq v(H)$，则 $H$ 必是 $K_{\chi(H)}(t)=K_{r+1}(t)$ 的子图，故 $\mathrm{ex}(n,H)\le \mathrm{ex}(n, K_{r+1}(t)) \le (1-\frac{1}{r}+\varepsilon)\frac{n^2}{2}$。结合上下界即证 (3.3)。 $\blacksquare$

#### 例 3.6（精确 Ramsey 值 $R(3,3)=6$、$R(3,4)=9$ 与 Fano 无 $C_4$ 极值构造）

1. **$R(3,3)=6$ 与 $R(3,4)=9$**：由定理 3.3，$R(3,3)\le R(2,3)+R(3,2)=3+3=6$，而 $5$-圈 $C_5$ 与其补图均无三角形，故 $R(3,3)=6$。进而在 $R(3,4)$ 中，因 $R(2,4)=4$ 与 $R(3,3)=6$ 同为偶数，奇偶改进项给出 $R(3,4)\le 4+6-1=9$；下界取循环图 $M_8$（顶点 ${\mathbb{Z}}_8$，红边连差集 $\{1,4,7\}\bmod 8$）：差集中任意两元之和为 $\{0,2,3,5,6\}$ 与 $\{1,4,7\}$ 不交故无红 $K_3$，而 $C_8$ 中唯二 $4$-独立集 $\{0,2,4,6\}$ 与 $\{1,3,5,7\}$ 皆含主对角线（差 $4$）红边，故无蓝 $K_4$，证得 $R(3,4)=9$。
2. **Fano 射影平面无 $C_4$ 二部图**：在 $7\times 7$ 二部图上将左部点标为 ${\mathbb{Z}}_7$，右部第 $j$ 点连接左部平移集 $D+j$（$D=\{0,1,3\}\bmod 7$）。因 $D$ 的全部 $6$ 个非零差覆盖 ${\mathbb{Z}}_7\setminus\{0\}$ 恰一次，任意两左部点恰共享 $1$ 个右部邻点，故图不含 $C_4$ 且边数达 $21$，恰好达到双计数上界 $\sum_{j=0}^6\binom{d_j}{2}\le \binom{7}{2}=21$。

## 3.2 Szemerédi 正则性引理、三角形移除与图结构骨架

当图的边数为 $\Theta(n^2)$ 阶时，Szemerédi 正则性引理提供了一个普适的结构定理：任意大图都能在允许极少例外对的前提下，分解为有限个几乎均匀的类随机二部图。

> [!NOTE] 定义 3.7（边密度、$\varepsilon$-正则对与划分能量）
> 设 $X,Y\subseteq V(G)$ 为两个非空顶点子集，记 $e_G(X,Y)$ 为一端在 $X$、另一端在 $Y$ 的有序边数（若 $X\cap Y=\emptyset$ 即跨部无向边数），定义**边密度** $d(X,Y) \coloneqq \frac{e_G(X,Y)}{|X||Y|}\in[0,1]$。给定 $\varepsilon>0$，称 $(X,Y)$ 为 **$\varepsilon$-正则对**，若对一切满足 $|A|\ge \varepsilon|X|$ 与 $|B|\ge \varepsilon|Y|$ 的子集 $A\subseteq X, B\subseteq Y$ 均有
>
> $$
> \bigl|d(A,B) - d(X,Y)\bigr| \le \varepsilon.
> $$
>
> 对 $V(G)$ 的一个划分 $\mathcal{P}=\{V_1,\dots,V_k\}$，定义其**均方密度（能量）**为
>
> $$
> q(\mathcal{P}) \coloneqq \sum_{i=1}^{k}\sum_{j=1}^{k} \frac{|V_i||V_j|}{n^2}\, d(V_i, V_j)^2 \in [0, 1].
> $$
>
> 称划分 $\mathcal{P}$ 为 **$\varepsilon$-正则划分**，若所有不满足 $\varepsilon$-正则性的有序对 $(V_i,V_j)$ 所占总权重满足 $\sum_{(V_i,V_j)\text{ 不正则}} \frac{|V_i||V_j|}{n^2} \le \varepsilon$。

正则性引理的核心驱动力是“能量增量”：细化划分永不降能，而只要非正则对占比超标，就能通过一次显式细化使能量至少增加 $\varepsilon^5$。

> [!IMPORTANT] 引理 3.8（划分细化能量增量引理）
> 设 $\mathcal{P}=\{V_1,\dots,V_k\}$ 为 $n$-顶点图 $G$ 的一个顶点划分。
>
> 1. **细化单调性**：若划分 $\mathcal{Q}$ 细化 $\mathcal{P}$，则 $q(\mathcal{Q})\ge q(\mathcal{P})$。
> 2. **单对能量跃升**：若 $(U,W)$ 不是 $\varepsilon$-正则对，且由 $A\subseteq U, B\subseteq W$（$|A|\ge\varepsilon|U|, |B|\ge\varepsilon|W|$，$|d(A,B)-d(U,W)|>\varepsilon$）见证，则将 $U$ 剖为 $\{A,U\setminus A\}$、$W$ 剖为 $\{B,W\setminus B\}$ 使该对能量净增至少 $\varepsilon^4\frac{|U||W|}{n^2}$。
> 3. **全局细化跃升**：若 $\mathcal{P}$ 不是 $\varepsilon$-正则划分，则存在细化划分 $\mathcal{Q}$，使每块 $V_i$ 被细分为至多 $2^k$ 块（总块数 $\le k\cdot 2^k$），且满足 $q(\mathcal{Q}) > q(\mathcal{P}) + \varepsilon^5$。

**证明.** **(1)** 固定一对块 $(U,W)$ 及其各自细化 $\{U_a\}, \{W_b\}$。独立均匀随机抽取 $(x,y)\in U\times W$，令随机变量 $Z\coloneqq d(U_a,W_b)$（当 $x\in U_a, y\in W_b$）。直接计算得 $\mathbb{E}[Z]=d(U,W)$ 且 $\mathbb{E}[Z^2]=\sum_{a,b}\frac{|U_a||W_b|}{|U||W|}d(U_a,W_b)^2$。由方差非负性 $\mathbb{E}[Z^2]-\mathbb{E}[Z]^2 = \operatorname{Var}(Z)\ge 0$，两端乘以 $\frac{|U||W|}{n^2}$ 并对全部块对 $(V_i,V_j)$ 求和即证 $q(\mathcal{Q})\ge q(\mathcal{P})$。

**(2)** 在上述证明中取 $\mathcal{P}_U=\{A,U\setminus A\}$ 与 $\mathcal{P}_W=\{B,W\setminus B\}$。因事件 $\{x\in A, y\in B\}$ 概率为 $\frac{|A||B|}{|U||W|}\ge\varepsilon^2$ 且此时 $|Z-\mathbb{E}[Z]|=|d(A,B)-d(U,W)|>\varepsilon$，故

$$
\frac{n^2}{|U||W|}\bigl(q(\mathcal{P}_U,\mathcal{P}_W) - q(U,W)\bigr)
  = \operatorname{Var}(Z)
  \ge \frac{|A||B|}{|U||W|}\bigl(d(A,B)-d(U,W)\bigr)^2
  > \varepsilon^4.
$$

**(3)** 对每个非 $\varepsilon$-正则对 $(V_i,V_j)$，选取见证子集 $A_{i,j}\subseteq V_i$ 与 $B_{i,j}\subseteq V_j$。对每个 $i\in[k]$，用涉及 $V_i$ 的至多 $k$ 个见证子集（每个将 $V_i$ 一分为二）共同把 $V_i$ 切分为至多 $2^k$ 个原子块，形成全局共同细化 $\mathcal{Q}$。对每对 $(V_i,V_j)$，因 $\mathcal{Q}$ 细化了 $(V_i,V_j)$ 对应的见证二分划，结合 (1) 与 (2) 可知每个非正则对贡献能量增量 $> \varepsilon^4\frac{|V_i||V_j|}{n^2}$，正则对贡献 $\ge 0$。对所有 $(i,j)$ 求和：

$$
q(\mathcal{Q}) - q(\mathcal{P})
  > \sum_{(V_i,V_j)\text{ 不正则}} \varepsilon^4\frac{|V_i||V_j|}{n^2}
  > \varepsilon^4\cdot \varepsilon = \varepsilon^5.
$$ $\blacksquare$

> [!IMPORTANT] 定理 3.9（Szemerédi 正则性引理）
> 对任意 $\varepsilon>0$，存在仅依赖 $\varepsilon$ 的常数 $M(\varepsilon)$，使得任意有限图 $G$ 都存在一个块数 $k\le M(\varepsilon)$ 的 $\varepsilon$-正则划分 $\mathcal{P}=\{V_1,\dots,V_k\}$。（进一步可在代价为 $O(\varepsilon^{-5})$ 层指数塔的 $M'(\varepsilon,m_0)$ 内使块数满足 $m_0\le k\le M'$ 且各块大小几乎相等，相差至多 $1$。）

**证明.** 从平凡划分 $\mathcal{P}_0=\{V(G)\}$（块数 $k_0=1$，能量 $q(\mathcal{P}_0)\ge 0$）出发，迭代执行如下过程：若当前划分 $\mathcal{P}_t$ 已经是 $\varepsilon$-正则划分，立即停止；否则由引理 3.8(3) 构造细化 $\mathcal{P}_{t+1}$，其块数至多为 $k_{t+1}\le k_t\cdot 2^{k_t}$，且能量严格增加 $q(\mathcal{P}_{t+1}) > q(\mathcal{P}_t) + \varepsilon^5$。

由于对任何划分均有 $0\le q(\mathcal{P}_t)\le 1$，该迭代至多执行 $T \coloneqq \lfloor \varepsilon^{-5}\rfloor$ 步即终止。于是输出划分的块数受控于将映射 $x\mapsto x 2^x$ 复合 $T$ 次的常数上界 $M(\varepsilon)$（量级为高 $O(\varepsilon^{-5})$ 的 $2$-指数塔）。若需均分各块，可在每步细化后再将各原子块切为相同大小的小块，将不足整块的残余顶点重新均分（仅带来可控的微小能量损失 $\le \varepsilon^5/2$，仍保证有限步终止）。 $\blacksquare$

> [!IMPORTANT] 引理 3.10（三角形计数引理）
> 设 $X,Y,Z$ 为图 $G$ 中两两 $\varepsilon$-正则的顶点子集，且三对边密度 $d(X,Y), d(X,Z), d(Y,Z)$ 均不小于 $2\varepsilon$。则跨 $X,Y,Z$ 的三角形个数至少为
>
> $$
> (1-2\varepsilon)\bigl(d(X,Y)-\varepsilon\bigr)\bigl(d(X,Z)-\varepsilon\bigr)\bigl(d(Y,Z)-\varepsilon\bigr)\,|X||Y||Z|.
> $$

**证明.** 记 $A_Y \coloneqq \{x\in X : |N(x)\cap Y| < (d(X,Y)-\varepsilon)|Y|\}$。则 $d(A_Y, Y) < d(X,Y)-\varepsilon$，由 $(X,Y)$ 的 $\varepsilon$-正则性迫使 $|A_Y| < \varepsilon|X|$。同理，在 $Z$ 中邻点数低于 $(d(X,Z)-\varepsilon)|Z|$ 的点集 $A_Z\subseteq X$ 满足 $|A_Z|<\varepsilon|X|$。因此子集 $X' \coloneqq X\setminus(A_Y\cup A_Z)$ 满足 $|X'|\ge (1-2\varepsilon)|X|$。对每个 $x\in X'$，令 $N_Y\coloneqq N(x)\cap Y$ 与 $N_Z\coloneqq N(x)\cap Z$，则 $|N_Y|\ge (d(X,Y)-\varepsilon)|Y|\ge \varepsilon|Y|$ 且 $|N_Z|\ge \varepsilon|Z|$。调用 $(Y,Z)$ 的 $\varepsilon$-正则性得 $e(N_Y, N_Z)\ge (d(Y,Z)-\varepsilon)|N_Y||N_Z|$。对所有 $x\in X'$ 求和即得所证下界。 $\blacksquare$

> [!IMPORTANT] 定理 3.11（三角形移除引理）
> 对任意 $\varepsilon>0$，存在仅依赖 $\varepsilon$ 的常数 $\delta=\delta(\varepsilon)>0$，使得任意 $n$-顶点图 $G$ 若含少于 $\delta n^3$ 个三角形，则可删去至多 $\varepsilon n^2$ 条边使其成为无三角形图。

**证明.** 取正则参数 $\eta \coloneqq \varepsilon/4$，对 $G$ 应用定理 3.9（均分版，要求最小块数 $m_0\ge 4/\varepsilon$）得到均分 $\eta$-正则划分 $\mathcal{P}=\{V_1,\dots,V_k\}$，其中 $m_0\le k\le M'(\eta, m_0)$。执行三类删边清理：

1. 删去所有块内部边（至多 $k\cdot\binom{\lceil n/k\rceil}{2} \le \frac{n^2}{2k} \le \frac{\varepsilon}{8}n^2$ 条）；
2. 删去所有非 $\eta$-正则对 $(V_i,V_j)$ 之间的全部边（至多 $\eta n^2 = \frac{\varepsilon}{4}n^2$ 条）；
3. 删去所有密度 $d(V_i,V_j) < 2\eta$ 的块对之间的全部边（至多 $2\eta\binom{n}{2} < \frac{\varepsilon}{2}n^2$ 条）。

总删边数严格少于 $(\frac{1}{8}+\frac{1}{4}+\frac{1}{2})\varepsilon n^2 < \varepsilon n^2$。若清理后的剩余图 $G'$ 仍含一个三角形（其三顶点必落入三个互异块 $V_a,V_b,V_c$），则 $(V_a,V_b), (V_a,V_c), (V_b,V_c)$ 必两两 $\eta$-正则且密度均 $\ge 2\eta$。由引理 3.10，原图 $G$ 中跨 $V_a,V_b,V_c$ 的三角形数至少为

$$
(1-2\eta)\eta^3 |V_a||V_b||V_c|
  \ge (1-2\eta)\eta^3\left(\frac{n}{2M'}\right)^3 \eqqcolon \delta(\varepsilon)\,n^3,
$$

与假设 $G$ 含少于 $\delta n^3$ 个三角形矛盾。故 $G'$ 必为无三角形图。 $\blacksquare$

> [!WARNING] 正则性引理的塔式增长界与例外对不可消除反例
> 1. **塔式界并非证明粗糙，而是本质下界**：在定理 3.9 的证明中，$M(\varepsilon)$ 是高度 $O(\varepsilon^{-5})$ 的 $2$-指数塔；事实上，已有严格结果证明存在一族稠密图，其任意 $\varepsilon$-正则划分的块数下界至少为高 $\Omega(\varepsilon^{-1/16})$ 的指数塔（Gowers 塔式下界）。因此移除引理中的 $\delta(\varepsilon)$ 极其微小，切不可误以为 $\delta(\varepsilon)$ 是 $\varepsilon$ 的多项式。
> 2. **反例：半图 $H_n$ 迫使例外非正则对必然存在**：考虑 $2n$-顶点二部**半图** $H_n$，左右部为 $\{a_1,\dots,a_n\}, \{b_1,\dots,b_n\}$，边为 $\{a_i b_j : i\le j\}$。在任意均分 $k$-划分中，总有 $\Omega(k)$ 对跨越阶梯对角线的块对 $(V_i, V_j)$ 在右上半全连（密度 $1$）、左下半无边（密度 $0$），故绝不可能是 $\varepsilon$-正则对。这证明正则性引理中“允许 $\varepsilon$ 比例例外对”的条款无法去掉。

在稀疏图与拓扑结构一侧，着色、平面性与树宽构成了组合优化与参数化算法的结构骨架。

> [!NOTE] 定义 3.12（图着色、平面图与树宽）
> 1. 图 $G$ 的**色数** $\chi(G)$ 是使相邻顶点异色所需的最小颜色数；**边色数** $\chi'(G)$ 是使共端点边异色所需的最小颜色数。若最大度为 $\Delta$，贪心着色立得 $\chi(G)\le \Delta+1$（Brooks 定理指出除奇圈与完全图外连通图满足 $\chi(G)\le\Delta$）；Vizing 定理断言简单图满足 $\Delta\le \chi'(G)\le\Delta+1$。
> 2. 若图 $G$ 可嵌入欧氏平面使边仅在公共端点相交，称 $G$ 为**平面图**（planar graph）。Kuratowski–Wagner 定理刻画平面图等价于不含 $K_5$ 与 $K_{3,3}$ 作为图子式（通过删点、删边与缩边可达之图）。
> 3. 图 $G=(V,E)$ 的一个**树分解**由一棵树 $T$ 及每个节点 $t\in V(T)$ 对应的顶点袋 $B_t\subseteq V$ 构成，满足：(i) $\bigcup_t B_t = V$；(ii) 每条边 $uv\in E$ 至少共现于某个袋 $B_t$；(iii) 对每个顶点 $v\in V$，包含 $v$ 的所有袋构成 $T$ 的一棵连通子树。该分解的宽度为 $\max_t |B_t|-1$，所有树分解宽度的最小值称为 $G$ 的**树宽**（treewidth），记作 $\mathrm{tw}(G)$。

例如，所有非空树的树宽为 $1$；长 $n\ge 3$ 的圈 $C_n$ 固定一点 $v_1$ 后依次将三元组 $\{v_1,v_i,v_{i+1}\}$ 连成路径树分解，袋大小至多 $3$，故 $\mathrm{tw}(C_n)=2$；而 $K_r$ 必整体落于某袋，故 $\mathrm{tw}(K_r)=r-1$。第 13 章将把有界树宽直接转化为线性时间动态规划。对平面图，Euler 示性数与 Kempe 链立刻给出经典的五色定理。

> [!IMPORTANT] 定理 3.13（平面图五色定理）
> 任意有限简单平面图 $G$ 均满足 $\chi(G)\le 5$。

**证明.** 先由连通平面嵌入的 Euler 公式 $v - e + f = 2$（当 $v\ge 3$ 时每个面边界至少含 $3$ 条边，故 $2e\ge 3f$）推出 $e\le 3v-6$；对非连通平面图逐分量相加仍成立 $e\le 3v-6$。从而平均度 $\frac{2e}{v} < 6$，即任何非空平面图必含一个度数 $\le 5$ 的顶点。

下对顶点数 $n$ 作归纳。当 $n\le 5$ 时结论平凡。设 $n\ge 6$，取 $G$ 中一个度数 $\le 5$ 的顶点 $v$，由归纳假设对平面图 $G-v$ 存在一个合法 $5$-着色 $c:V\setminus\{v\}\to\{1,2,3,4,5\}$。若 $N(v)$ 中未用满 $5$ 种颜色，将空缺色直接赋给 $v$ 即毕。否则 $d(v)=5$，且按平面嵌入中围绕 $v$ 的顺时针次序，五个邻点 $v_1,v_2,v_3,v_4,v_5$ 依次染有互异颜色 $1,2,3,4,5$。

考察由所有染颜色 $1$ 或 $3$ 的顶点张成的诱导子图 $H_{1,3}$：

- 若 $v_1$ 与 $v_3$ 位于 $H_{1,3}$ 的不同连通分量，将 $v_1$ 所在连通分量内的颜色 $1$ 与 $3$ 互换（称为 **Kempe 链反转**）。此操作保持 $G-v$ 的合法着色，且把 $v_1$ 改染为 $3$，而 $v_3$ 仍为 $3$，腾出颜色 $1$ 给 $v$。
- 若 $v_1$ 与 $v_3$ 在 $H_{1,3}$ 中由一条 $1$-$3$ 交替路径 $P$ 相连，则 $P$ 连同边 $v v_1, v v_3$ 在平面上形成一条 Jordan 闭曲线，将 $v_2$ 与 $v_4$ 严格分隔在闭曲线内外两侧。此时考察 $2$-$4$ 诱导子图 $H_{2,4}$：由于 $P$ 上全为色 $1,3$ 顶点，$H_{2,4}$ 的任意路径不能穿越 $P$，故 $v_2$ 与 $v_4$ 必属于 $H_{2,4}$ 的不同连通分量。对 $v_2$ 所在分量作 $2$-$4$ 色互换，腾出颜色 $2$ 赋给 $v$，归纳完成。 $\blacksquare$

## 3.3 线性代数方法、多项式方法与 Shearer 熵计数

当组合计数对象满足带模奇偶约束或受限交集大小时，把集合编码为有限域向量或低次多项式，往往能绕过复杂的容斥与图论归约，一行读出精确维数界。

> [!IMPORTANT] 定理 3.14（奇偶城定理与模素数 Frankl–Wilson 交集定理）
> 设底层全集为 $[n]=\{1,\dots,n\}$，集合族 $\mathcal{F}=\{A_1,\dots,A_m\}\subseteq 2^{[n]}$。
>
> 1. **奇偶城定理**（Oddtown）：若对一切 $i$ 均有 $|A_i|\equiv 1\pmod 2$，且对一切 $i\neq j$ 均有 $|A_i\cap A_j|\equiv 0\pmod 2$，则 $m\le n$。
> 2. **模素数 Frankl–Wilson 定理**：设 $p$ 为素数，$L\subseteq \{0,1,\dots,p-1\}$ 满足 $|L|=s$。若对一切 $A\in\mathcal{F}$ 均有 $|A|\bmod p \notin L$，且对一切互异 $A,B\in\mathcal{F}$ 均有 $|A\cap B|\bmod p\in L$，则
>
> $$
> |\mathcal{F}| \le \sum_{i=0}^{s} \binom{n}{i}. \tag{3.4}
> $$

**证明.** **(1)** 对每个 $A_i\in\mathcal{F}$ 赋特征向量 $v_i\in\mathbb{F}_2^n$（第 $k$ 坐标为 $\mathbf{1}_{k\in A_i}$）。按标准模 $2$ 双线性型 $\langle x,y\rangle \coloneqq \sum_{k=1}^n x_k y_k \in \mathbb{F}_2$，题设等价于 $\langle v_i, v_j\rangle = \delta_{ij}$。若存在标量 $c_1,\dots,c_m\in\mathbb{F}_2$ 使 $\sum_{j=1}^m c_j v_j = 0$，与 $v_i$ 作内积即得 $c_i = \sum_j c_j\langle v_i,v_j\rangle = 0$。故 $v_1,\dots,v_m$ 在 $n$ 维空间 $\mathbb{F}_2^n$ 中线性无关（等价于关联矩阵 $M$ 满足 $M M^\top = I_m \pmod 2$，故 $\operatorname{rank}_{\mathbb{F}_2}(M)=m$），从而 $m\le \dim\mathbb{F}_2^n = n$。

**(2)** 对每个 $A\in\mathcal{F}$，记其特征向量 $v_A\in\{0,1\}^n\subseteq \mathbb{F}_p^n$，在多元多项式环 $\mathbb{F}_p[x_1,\dots,x_n]$ 中构造次数至多为 $s=|L|$ 的多项式

$$
f_A(x_1,\dots,x_n) \coloneqq \prod_{\ell\in L}\Bigl(\sum_{k\in A} x_k - \ell\Bigr).
$$

在布尔超立方体 $\{0,1\}^n$ 上恒有 $x_k^2 = x_k$。将 $f_A$ 展开并反复以 $x_k$ 替换一切 $x_k^r$（$r\ge 2$），得到唯一的次数 $\le s$ 的**多线性多项式** $\tilde{f}_A(x)$，它在 $\{0,1\}^n$ 上与 $f_A$ 逐点同值。检验估值：对任意 $B\in\mathcal{F}$，$\sum_{k\in A}(v_B)_k = |A\cap B|\bmod p$，故当 $B\neq A$ 时 $|A\cap B|\bmod p\in L$ 迫使 $\tilde{f}_A(v_B)=0$，而当 $B=A$ 时 $|A|\bmod p\notin L$ 保证 $\tilde{f}_A(v_A)\neq 0$。若 $\sum_{A\in\mathcal{F}} c_A \tilde{f}_A = 0$，代入 $x=v_B$ 立得 $c_B\tilde{f}_B(v_B)=0\Rightarrow c_B=0$。因此 $\{\tilde{f}_A\}_{A\in\mathcal{F}}$ 在次数 $\le s$ 的多线性多项式子空间中线性无关；该空间的单项式基为 $\{\prod_{k\in S} x_k : S\subseteq [n], |S|\le s\}$，维数恰为 $\sum_{i=0}^s \binom{n}{i}$，即证 (3.4)。 $\blacksquare$

在线性代数之外，信息论中的 Shannon 熵也是估计组合规模的有力工具。对取值于有限集 $S$ 的随机变量 $X$，定义其（二进）**Shannon 熵**为 $H(X) \coloneqq -\sum_{s\in S} \mathbb{P}(X=s)\log_2\mathbb{P}(X=s)$（约定 $0\log_2 0 = 0$）。由 Jensen 不等式知 $0\le H(X)\le \log_2|S|$（均匀分布取等），条件熵满足链式法则 $H(X_1,\dots,X_n) = \sum_{i=1}^n H(X_i\mid X_1,\dots,X_{i-1})$，且增加条件永不增熵：$H(X\mid Y,Z)\le H(X\mid Y)$。

> [!IMPORTANT] 定理 3.15（Shearer 熵不等式）
> 设 $X=(X_1,\dots,X_n)$ 为联合离散随机向量，$\mathcal{A}$ 为 $[n]$ 的若干子集组成的多重族，且每个坐标 $i\in[n]$ 至少被 $\mathcal{A}$ 中的 $r$ 个子集覆盖。记 $X_A \coloneqq (X_i)_{i\in A}$，则
>
> $$
> \sum_{A\in\mathcal{A}} H(X_A) \ge r\, H(X). \tag{3.5}
> $$

**证明.** 对每个 $A=\{i_1 < i_2 < \dots < i_k\}\in\mathcal{A}$，按坐标自然升序展开链式法则，再把条件集 $A\cap[i-1]$ 扩充为全前缀 $[i-1]$（增加条件不增熵）：

$$
H(X_A)
  = \sum_{i\in A} H\bigl(X_i \mid X_{A\cap[i-1]}\bigr)
  \ge \sum_{i\in A} H\bigl(X_i \mid X_1,\dots,X_{i-1}\bigr).
$$

对全部 $A\in\mathcal{A}$ 求和并交换求和顺序。因每个 $i\in[n]$ 至少落入 $r$ 个集合 $A\in\mathcal{A}$ 且条件熵恒非负，得

$$
\begin{aligned}
\sum_{A\in\mathcal{A}} H(X_A)
  &\ge \sum_{i=1}^{n} \bigl|\{A\in\mathcal{A} : i\in A\}\bigr|\cdot H(X_i \mid X_1,\dots,X_{i-1}) \\
  &\ge r\sum_{i=1}^{n} H(X_i \mid X_1,\dots,X_{i-1})
   = r\,H(X).
\end{aligned}
$$ $\blacksquare$

> [!IMPORTANT] 推论 3.16（Shearer 熵法推导三角形上界与正则图独立集界）
> 1. **三角形数上界**：任意含 $m$ 条边的简单图 $G$，其无序三角形总数 $T(G)$ 满足
>
> $$
> T(G) \le \frac{(2m)^{3/2}}{6}. \tag{3.6}
> $$
> 2. **正则图独立集上界**：任意含 $n$ 个顶点的 $d$-正则图（$d\ge 1$），其独立集总数 $i(G)$ 满足 $i(G)\le 3^{n/2}$。

**证明.** **(1)** 若 $T(G)=0$ 结论平凡。设 $T(G)\ge 1$，从 $G$ 的全部 $6T(G)$ 个有序三角形 $(x,y,z)$（三顶点两两相邻）中均匀随机抽取一个 $(X,Y,Z)$，则 $H(X,Y,Z)=\log_2(6T(G))$。取坐标覆盖族 $\mathcal{A}=\{\{1,2\},\{2,3\},\{1,3\}\}$，每个坐标恰被覆盖 $r=2$ 次。由定理 3.15 得

$$
2\log_2\bigl(6T(G)\bigr) = 2 H(X,Y,Z) \le H(X,Y) + H(Y,Z) + H(X,Z).
$$

每个二维边缘 $(X,Y),(Y,Z),(X,Z)$ 都只取值于 $G$ 的全部 $2m$ 条有向边上，故其熵皆 $\le \log_2(2m)$。由此得 $2\log_2(6T(G))\le 3\log_2(2m)$，两端取以 $2$ 为底的指数并开方即证 (3.6)。

**(2)** 从 $G$ 的全体独立集中均匀随机抽取一个独立集 $I$，记其指示向量 $X=(X_v)_{v\in V}\in\{0,1\}^n$，则 $H(X)=\log_2 i(G)$。取覆盖族 $\mathcal{A}=E(G)$（每条边视为两元坐标集）：因 $G$ 是 $d$-正则图，每个顶点恰好出现在 $r=d$ 条边中，而总边数为 $nd/2$。对任意边 $e=uv\in E(G)$，$(X_u,X_v)$ 不能同时为 $1$，故至多取 $(0,0),(0,1),(1,0)$ 这 $3$ 个状态，从而 $H(X_u,X_v)\le \log_2 3$。调用定理 3.15 得

$$
d\log_2 i(G) = d\,H(X) \le \sum_{uv\in E(G)} H(X_u,X_v) \le \frac{nd}{2}\log_2 3,
$$

除以 $d$ 即证 $i(G)\le 3^{n/2}$。 $\blacksquare$

#### 例 3.17（Eventown 偶交反例与 Frankl–Wilson 维度对照）

把奇偶城定理中的“$|A_i|$ 为奇数”改为“$|A_i|$ 为偶数”，同时保持两两偶交 $|A_i\cap A_j|\equiv 0\pmod 2$（称为 **Eventown**），线性界 $n$ 立即放宽为指数界 $2^{\lfloor n/2\rfloor}$：将 $[n]$ 划分为 $\lfloor n/2\rfloor$ 个两两不相交的二元对（奇数时弃去末点），取任意若干个二元对之并构成的族大小为 $2^{\lfloor n/2\rfloor}$，其任意成员与任意交集均为偶数大小。此时所有特征向量均落在自正交子空间 $W\subseteq W^\perp\subset\mathbb{F}_2^n$ 中，模 $2$ Gram 矩阵退化为零矩阵 $M M^\top \equiv 0\pmod 2$，线性无关性不再成立；反过来，因为 $\dim W + \dim W^\perp = n$ 且 $W\subseteq W^\perp$ 迫使 $\dim W\le \lfloor n/2\rfloor$，故任何 Eventown 族大小也绝不超过 $|W|\le 2^{\lfloor n/2\rfloor}$。

## 3.4 算法镜像：Rust 极值图局部搜索与 Ramsey 界核验

本节用零依赖 Rust 2021（使用确定性 `xorshift64` 伪随机源确保结果完全复现）将本章的极值与 Ramsey 理论转化为可执行验证器，包含三部分：

1. **Ramsey 精确界核验**：用邻接位掩码（`u16`）穷举验证 $C_5$（无红蓝 $K_3$）及 $6$-顶点图无一能同时避开红蓝 $K_3$（实证 $R(3,3)=6$）；显式构造例 3.6(1) 的 $8$-顶点循环图 $M_8$（差集 $\{1,4,7\}$）并逐子集检验其无红 $K_3$、无蓝 $K_4$（实证 $R(3,4)>8$）。
2. **确定性局部搜索构造极值图**：基于位集快速判定无 $K_4$ 与无 $C_4$（对无 $C_4$，只需任意两顶点的公共邻点数 $\texttt{(adj[u] \& adj[v]).count\_ones()} \le 1$），通过随机删边-加边局部搜索在 $n=10$ 顶点上构造出边数达 $33 = e(T_{10,3})$ 的无 $K_4$ 极值图与边数达 $16 = \mathrm{ex}(10,C_4)$ 的无 $C_4$ 极值图（对照 KST 上界 $17$）。
3. **Fano 无 $C_4$ 二部极值检验**：构造 $7\times 7$ 平移差集 $\{0,1,3\}\bmod 7$ 二部图，验证其恰有 $21$ 条边、无 $C_4$，且补入任意一条缺边都会产生 $C_4$。

### Rust 极值无 K4/无 C4 构造与 Ramsey 数位集验证

```rust
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn usize(&mut self, m: usize) -> usize {
        (self.next() as usize) % m
    }
}

fn has_k3(adj: &[u16]) -> bool {
    let n = adj.len();
    for u in 0..n {
        for v in (u + 1)..n {
            if (adj[u] >> v) & 1 == 1
                && (adj[u] & adj[v]) != 0
            {
                return true;
            }
        }
    }
    false
}

fn has_k4(adj: &[u16]) -> bool {
    let n = adj.len();
    for u in 0..n {
        for v in (u + 1)..n {
            if (adj[u] >> v) & 1 == 0 { continue; }
            let mut cm = adj[u] & adj[v];
            while cm != 0 {
                let w = cm.trailing_zeros() as usize;
                cm &= cm - 1;
                if w > v && (adj[u] & adj[v] & adj[w]) != 0 {
                    return true;
                }
            }
        }
    }
    false
}

fn has_c4(adj: &[u16]) -> bool {
    let n = adj.len();
    for u in 0..n {
        for v in (u + 1)..n {
            if (adj[u] & adj[v]).count_ones() >= 2 {
                return true;
            }
        }
    }
    false
}

fn edge_count(adj: &[u16]) -> usize {
    let deg_sum: usize = adj
        .iter()
        .map(|&x| x.count_ones() as usize)
        .sum();
    deg_sum / 2
}

fn search_extremal(
    n: usize,
    forbid_c4: bool,
    restarts: usize,
    seed: u64,
) -> usize {
    let mut rng = Rng(seed);
    let mut pairs = Vec::new();
    for u in 0..n {
        for v in (u + 1)..n { pairs.push((u, v)); }
    }
    let m = pairs.len();
    let mut best = 0usize;
    for _ in 0..restarts {
        let mut adj = vec![0u16; n];
        // 随机洗牌后贪心加边得极大禁图
        let mut ord = pairs.clone();
        for i in (1..m).rev() {
            ord.swap(i, rng.usize(i + 1));
        }
        for &(u, v) in &ord {
            adj[u] |= 1 << v;
            adj[v] |= 1 << u;
            let bad = if forbid_c4 {
                has_c4(&adj)
            } else {
                has_k4(&adj)
            };
            if bad {
                adj[u] ^= 1 << v;
                adj[v] ^= 1 << u;
            }
        }
        // 局部扰动: 删 1 条边后尝试补入 >=2 条合法边
        for _ in 0..120 {
            let mut present = Vec::new();
            for &(u, v) in &pairs {
                if (adj[u] >> v) & 1 == 1 {
                    present.push((u, v));
                }
            }
            if present.is_empty() { break; }
            let (du, dv) = present[rng.usize(present.len())];
            let saved = adj.clone();
            adj[du] ^= 1 << dv;
            adj[dv] ^= 1 << du;
            let mut added = 0usize;
            for i in (1..m).rev() {
                ord.swap(i, rng.usize(i + 1));
            }
            for &(u, v) in &ord {
                if (adj[u] >> v) & 1 == 1 { continue; }
                adj[u] |= 1 << v;
                adj[v] |= 1 << u;
                let bad = if forbid_c4 {
                    has_c4(&adj)
                } else {
                    has_k4(&adj)
                };
                if bad {
                    adj[u] ^= 1 << v;
                    adj[v] ^= 1 << u;
                } else {
                    added += 1;
                }
            }
            if added == 0 { adj = saved; }
        }
        best = best.max(edge_count(&adj));
    }
    best
}

fn main() {
    // 1. 穷举 6 点全部 32768 张图验证 R(3,3)=6
    let mut r33_avoid = 0usize;
    for mask in 0u32..(1 << 15) {
        let (mut red, mut blu) = ([0u16; 6], [0u16; 6]);
        let mut bit = 0;
        for u in 0..6 {
            for v in (u + 1)..6 {
                if (mask >> bit) & 1 == 1 {
                    red[u] |= 1 << v; red[v] |= 1 << u;
                } else {
                    blu[u] |= 1 << v; blu[v] |= 1 << u;
                }
                bit += 1;
            }
        }
        if !has_k3(&red) && !has_k3(&blu) { r33_avoid += 1; }
    }
    assert_eq!(r33_avoid, 0);

    // 2. 验证 8 点循环图 M8 无红 K3 且无蓝 K4 (R(3,4)>8)
    let (mut red8, mut blu8) = ([0u16; 8], [0u16; 8]);
    for u in 0..8 {
        for v in (u + 1)..8 {
            let d = (v - u) % 8;
            if d == 1 || d == 4 || d == 7 {
                red8[u] |= 1 << v; red8[v] |= 1 << u;
            } else {
                blu8[u] |= 1 << v; blu8[v] |= 1 << u;
            }
        }
    }
    assert!(!has_k3(&red8) && !has_k4(&blu8));
    println!("R(3,3)=6 verified (avoid=0), M8: R(3,4)>8");

    // 3. 局部搜索 10 点无 K4 与无 C4 极值边数
    let k4_best = search_extremal(10, false, 60, 202503);
    let c4_best = search_extremal(10, true, 120, 202504);
    assert_eq!(k4_best, 33);
    assert_eq!(c4_best, 16);
    println!(
        "n=10 K4-free max edges: {} (Turan=33)",
        k4_best
    );
    println!("n=10 C4-free max edges: {} (KST<=17)", c4_best);

    // 4. 7x7 Fano 射影平面无 C4 二部图及极大性检验
    let mut fano = [0u16; 14];
    for j in 0..7 {
        for &a in &[0usize, 1, 3] {
            let u = (a + j) % 7;
            let v = 7 + j;
            fano[u] |= 1 << v;
            fano[v] |= 1 << u;
        }
    }
    assert!(!has_c4(&fano) && edge_count(&fano) == 21);
    let mut all_blocked = true;
    for u in 0..7 {
        for v in 7..14 {
            if (fano[u] >> v) & 1 == 0 {
                let mut g = fano;
                g[u] |= 1 << v; g[v] |= 1 << u;
                all_blocked &= has_c4(&g);
            }
        }
    }
    assert!(all_blocked);
    println!("Fano 7x7 C4-free: 21 edges, maximal=true");
}
```

**实际运行输出与解读**：

```text
R(3,3)=6 verified (avoid=0), M8: R(3,4)>8
n=10 K4-free max edges: 33 (Turan=33)
n=10 C4-free max edges: 16 (KST<=17)
Fano 7x7 C4-free: 21 edges, maximal=true
```

程序在毫秒级内完成了四项独立验证：遍历 $K_6$ 全部 $2^{15}=32\,768$ 种二着色后避免单色三角形的构型数为 $0$；$8$-点循环图 $M_8$ 同时避开红 $K_3$ 与蓝 $K_4$；在 $n=10$ 上局部搜索精准找到边数为 $33$ 的无 $K_4$ 图（恰等于 Tur\'an 图 $T_{10,3}=K_{4,3,3}$ 的精确极值）以及边数为 $16$ 的无 $C_4$ 图（精确值 $\mathrm{ex}(10,C_4)=16$，紧贴 KST 上界 $\lfloor\frac{10}{4}(1+\sqrt{37})\rfloor=17$）；最后 Fano $7\times 7$ 二部图补入任意一条缺边都会触发 $C_4$，直观展现了代数组合构造的饱和刚性。

> [!NOTE] 多维视角与跨卷贯通：极值结构与算法复杂度的双向桥接
> 本章的极值、正则性与代数/熵方法在全书中承上启下：
>
> 1. **代数与线性空间接口**：奇偶城与 Frankl–Wilson 定理将卷三·第 1 章的有限域矩阵秩与多线性多项式维数转化为紧致的组合上界，同一多项式方法亦将驱动第 14 章的 Schwartz–Zippel 检验与第 18 章的 Reed–Muller 码构造。
> 2. **概率与随机图接口**：Tur\'an 定理的随机排列证法（Caro–Wei 型界）预演了第 4 章的概率方法；而 $R(k,k)$ 的指数下界与无短圈高色数图的存在性将在第 4 章通过一阶矩与删除法给出证明。
> 3. **性质检验与参数化算法接口**：三角形移除引理是第 5 章稠密图性质检验（常数次采样区分无三角形与远离无三角形）的直接理论基石；平面图结构与树宽 $\mathrm{tw}(G)$ 则为第 13 章的动态规划与固定参数可解（$\mathsf{FPT}$）算法提供结构参数。

## 本章习题

1. **3.1** **[基础]**  计算 $n=11$ 顶点无 $K_4$ 简单图的最大边数 $\mathrm{ex}(11, K_4)$ 及 $n=7$ 顶点无三角形图的最大边数 $\mathrm{ex}(7, K_3)$，给出唯一的极值图结构并核对二次上界 $(1-1/r)n^2/2$ 的余差。
2. **3.2** **[基础]**  证明任意 $n\ge 3$ 顶点的简单二部平面图满足 $e\le 2n-4$，由此推出 $K_{3,3}$ 非平面；并计算五圈 $C_5$ 与 Petersen 图的色数 $\chi$ 及边色数 $\chi'$。
3. **3.3** **[进阶]**  设图 $G$ 为 $n$ 顶点 $K_{r+1}$-自由图，用数学归纳法（对 $n$ 每次删去一个 $r$-团 $K_r$，而非正文对 $r$ 的归纳）重新给出 Tur\'an 定理 $e(G)\le e(T_{n,r})$ 的完整证明。
4. **3.4** **[进阶]**  证明任意不含 $K_3$ 的 $n$ 顶点图满足边数 $m\le\lfloor n^2/4\rfloor$ 的另类 Cauchy–Schwarz 证法（对每条边 $uv$ 利用 $d(u)+d(v)\le n$），并严格证明当 $n=2k$ 为偶数时取等图在同构意义下唯一为 $K_{k,k}$。
5. **3.5** **[挑战]**  证明三色三角形 Ramsey 数满足递推上界 $R(3,3,3)\le 17$（即对 $K_{17}$ 的边作红、蓝、绿三着色必现单色三角形）；并利用有限域 $\mathbb{F}_{16}$ 乘法群中的三次剩余陪集划分构造 $K_{16}$ 的三着色，说明 $R(3,3,3)=17$。
6. **3.6** **[编程]**  编写自包含 Python（NumPy）程序实现两项代数与信息论核验：(1) 在 $\mathbb{F}_2$ 上编写高斯消元求秩函数，验证奇偶城满秩构造（$m=n$ 时 $MM^\top\equiv I_n\pmod 2$）与 Eventown 指数族（$n=8$ 时 $2^4=16$ 个偶交偶大小子集满足 $MM^\top\equiv 0\pmod 2$ 且 $\operatorname{rank}_{\mathbb{F}_2}(M)=4$）；(2) 在完全图 $K_n$、Tur\'an 图 $T_{n,3}$ 及伪随机稠密图上统计精确三角形数 $T(G)$，核对推论 3.16 的 Shearer 上界 $T(G)\le (2m)^{3/2}/6$ 并输出比值表（含 `assert` 核验）。
