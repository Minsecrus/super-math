# 第 3 章 极值图论、图结构与线性代数/熵方法

> [!TIP] 局部禁忌如何制约全局结构：极值、正则性与代数/熵方法
> 如果在 $10$ 位参会者之间安排单对单会谈，并禁止出现任意 $3$ 人两两会面（无三角形），最多能安排多少场会谈？直觉上把参会者均分为 $5$ 人两组、只安排跨组会谈，可得 $25$ 场；事实上，这一简单构造已经达到所有无三角形图边数的上界。更一般地，极值图论研究的核心问题是：当一张大图禁止出现某种局部模式 $H$ 时，其全局边数、结构与对称性会被压缩到什么程度？
>
> 本章按三条互补的思想脉络展开极值与结构图论：
>
> 1. **极值与 Ramsey 刚性**：由局部鸽巢递推导出 Ramsey 数上界，再用归纳、Zykov 对称化与概率三种截然不同的证法确立 Turán 定理，并经 Erdős–Stone–Simonovits 定理将任意非二部禁图的渐近边密度完全化归为色数。
> 2. **正则分解与结构骨架**：Szemerédi 正则性引理揭示任何稠密图无论多么杂乱，都可划分为常数个类随机块，从而借三角形移除引理把“局部稀有”转化为“整体可删”；在稀疏侧，平面图 Euler 公式、五色定理与树宽则给出清晰的拓扑-树状骨架。
> 3. **线性代数与信息论压缩**：当组合双计数触及瓶颈时，将集合族映入有限域向量空间（奇偶城、Frankl–Wilson 多项式方法）或引入随机变量的 Shannon 熵（Shearer 不等式），能以简洁的维数与熵的次可加性直接给出组合规模上界。

## 3.1 Ramsey 上下界、Turán 定理与 Erdős–Stone–Simonovits

约定本章讨论的图 $G=(V,E)$ 均为有限简单无向图，记顶点数 $v(G)=|V|$、边数 $e(G)=|E|$，补图为 $\overline{G}$。

> [!NOTE] 定义 3.1（邻域、子图、独立集与极值数）
> 设 $G=(V,E)$ 为简单图。顶点 $v\in V$ 的**开邻域**（open neighborhood）定义为 $N_G(v)\coloneqq\{u\in V : uv\in E\}$，度为 $d_G(v)\coloneqq|N_G(v)|$。称 $H=(V',E')$ 为 $G$ 的**子图**，若 $V'\subseteq V$ 且 $E'\subseteq E$；若 $E'$ 恰为 $E$ 中两端均落于 $V'$ 的全部边，则称 $H=G[V']$ 为由 $V'$ 张成的**诱导子图**（induced subgraph）。若 $I\subseteq V$ 内部无边，则称 $I$ 为**独立集**（independent set），最大独立集大小记为 $\alpha(G)$；若 $K\subseteq V$ 两两相邻，则称 $K$ 为团，最大团大小记为 $\omega(G)$。
>
> 给定禁图 $H$，称不含 $H$ 作为子图的图是 **$H$-自由**（$H$-free）的，并定义**极值数**（Turán 数）为
>
> $$
> \mathrm{ex}(n, H) \coloneqq \max\bigl\{e(G) : v(G)=n,\ G\text{ 为 }H\text{-自由}\bigr\}.
> $$

在极值图论中，另一端的基本问题是保证必然出现同色子结构的最小规模。

> [!NOTE] 定义 3.2（Ramsey 数与 Turán 图）
> 1. 对正整数 $s,t\ge 1$，定义**Ramsey 数** $R(s,t)$ 为最小的正整数 $N$，使得对完全图 $K_N$ 的边作任意红蓝二着色，必存在红团 $K_s$ 或蓝团 $K_t$。
> 2. 对整数 $n\ge 1$ 与 $r\ge 1$，定义 **Turán 图** $T_{n,r}$ 为将 $n$ 个顶点尽可能均匀划分为 $r$ 个独立部（各部大小相差至多 $1$，即 $\lfloor n/r\rfloor$ 或 $\lceil n/r\rceil$）后，在所有不同部顶点间连满边所得的完全 $r$-部图。特别地，当 $r=2$ 时 $T_{n,2}=K_{\lfloor n/2\rfloor,\lceil n/2\rceil}$ 为平衡**完全二部图**。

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

下面转入极值图论的核心结果——Turán 定理。我们用三种不同方法给出完整证明，分别体现结构归纳、局部对称化与概率方法的思路。

> [!IMPORTANT] 定理 3.4（Turán 定理）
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

**证法三（随机排列与整数舍入）**。均匀随机选取 $V(G)$ 的一个全排列 $\pi$，定义随机顶点子集

$$
S \coloneqq \bigl\{v\in V(G) : \text{在 }\pi\text{ 中 }v\text{ 排在所有其他与 }v\text{ 不相邻的顶点之前}\bigr\}.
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

这给出二次上界。为得到精确界，写 $n=qr+s$，$0\le s<r$。每个正整数 $x$ 都满足 $(x-q)(x-q-1)\ge0$，即 $x\ge 2q+1-q(q+1)/x$。取 $x=n-d_G(v)$ 并对 $v$ 求和，得

$$
n^2-2e(G)\ge n(2q+1)-rq(q+1)=(r-s)q^2+s(q+1)^2.
$$

右端正是 $T_{n,r}$ 各部大小的平方和，故 $e(G)\le e(T_{n,r})$。 $\blacksquare$

若禁图 $H$ 不再是完全图，而是任意一般简单图，其渐近极值密度如何？当 $H$ 为二部图（$\chi(H)=2$）时，边数为次二次阶；当 $\chi(H)\ge 3$ 时，色数唯一决定渐近密度。

> [!IMPORTANT] 定理 3.5（Kővári–Sós–Turán 与 Erdős–Stone–Simonovits 定理）
> 1. **KST 二部图上界**：对任意正整数 $2\le s\le t$，存在仅依赖 $s,t$ 的常数使
>
> $$
> \mathrm{ex}(n, K_{s,t}) \le \frac{1}{2}(t-1)^{1/s} n^{2-1/s} + \frac{s-1}{2}n.
> $$
>
>   特别地，对 $4$-圈 $C_4=K_{2,2}$ 有精确界 $\mathrm{ex}(n, C_4) \le \frac{n}{4}\bigl(1+\sqrt{4n-3}\bigr)$。
> 2. **Erdős–Stone–Simonovits 定理**：对任意含至少一条边的固定图 $H$，
>
> $$
> \mathrm{ex}(n, H) = \left(1 - \frac{1}{\chi(H)-1} + o(1)\right)\frac{n^2}{2}, \qquad n\to\infty. \tag{3.3}
> $$

**证明.** **(1) 双计数证 KST**。设 $G$ 为 $n$-顶点 $K_{s,t}$-自由图，统计形如 $(v, A)$ 的“$s$-爪”个数（其中 $A\subseteq N_G(v)$ 且 $|A|=s$）。按中心顶点 $v$ 求和恰为 $\sum_{v\in V}\binom{d(v)}{s}$；按 $s$-元子集 $A\in\binom{V}{s}$ 求和，每个 $A$ 至多有 $t-1$ 个公共邻点（否则构成 $K_{s,t}$），故

$$
\sum_{v\in V} \binom{d(v)}{s} \le (t-1)\binom{n}{s}.
$$

记平均度 $\bar{d}=2e(G)/n$。若 $\bar{d}\le s-1$，则所证上界平凡成立；故不妨设 $\bar{d}>s-1$。利用凸函数 $f(x)$（在 $x\ge s-1$ 上取 $\frac{x(x-1)\cdots(x-s+1)}{s!}$，在 $[0,s-1]$ 置 $0$）的 Jensen 不等式：

$$
n\frac{(\bar{d}-s+1)^s}{s!} \le n f(\bar{d}) \le \sum_{v\in V}\binom{d(v)}{s} \le (t-1)\frac{n^s}{s!},
$$

取 $s$ 次方根即得 $\bar{d} \le (t-1)^{1/s} n^{1-1/s} + s-1$，乘以 $n/2$ 即证。对 $s=t=2$，直接展开 $\sum_v \binom{d(v)}{2} \ge \frac{n}{2}\bar{d}(\bar{d}-1)$ 与上界 $\binom{n}{2}$ 解二次不等式立得 $\mathrm{ex}(n,C_4)\le \frac{n}{4}(1+\sqrt{4n-3})$。

**(2) 由 Erdős–Stone 扩张定理推导 ESS**。记 $r\coloneqq\chi(H)-1\ge 1$。下界立得：Turán 图 $T_{n,r}$ 色数为 $r<\chi(H)$，不可能包含 $H$ 作为子图，故 $\mathrm{ex}(n,H)\ge e(T_{n,r})=(1-\frac{1}{r}-o(1))\frac{n^2}{2}$。上界调用经典的 Erdős–Stone 定理（亦可用第 3.2 节的正则性引理加 Turán 计数直接导出）：对任意固定 $r\ge 1, t\ge 1$ 与 $\varepsilon>0$，当 $n$ 充分大时，任何边数超过 $(1-\frac{1}{r}+\varepsilon)\frac{n^2}{2}$ 的 $n$-顶点图必含完全 $(r+1)$-部扩张图 $K_{r+1}(t)$（每部大小 $t$）。令 $t\coloneqq v(H)$，则 $H$ 必是 $K_{\chi(H)}(t)=K_{r+1}(t)$ 的子图，故 $\mathrm{ex}(n,H)\le \mathrm{ex}(n, K_{r+1}(t)) \le (1-\frac{1}{r}+\varepsilon)\frac{n^2}{2}$。结合上下界即证 (3.3)。 $\blacksquare$

#### 例 3.6（精确 Ramsey 值 $R(3,3)=6$、$R(3,4)=9$ 与 Fano 无 $C_4$ 极值构造）

1. **$R(3,3)=6$ 与 $R(3,4)=9$**：由定理 3.3，$R(3,3)\le R(2,3)+R(3,2)=3+3=6$，而 $5$-圈 $C_5$ 与其补图均无三角形，故 $R(3,3)=6$。进而在 $R(3,4)$ 中，因 $R(2,4)=4$ 与 $R(3,3)=6$ 同为偶数，奇偶改进项给出 $R(3,4)\le 4+6-1=9$；下界取循环图 $M_8$（顶点 ${\mathbb{Z}}_8$，红边连差集 $\{1,4,7\}\bmod 8$）：差集中任意两元之和为 $\{0,2,3,5,6\}$ 与 $\{1,4,7\}$ 不交故无红 $K_3$，而 $C_8$ 中唯二 $4$-独立集 $\{0,2,4,6\}$ 与 $\{1,3,5,7\}$ 皆含主对角线（差 $4$）红边，故无蓝 $K_4$，证得 $R(3,4)=9$。
2. **Fano 射影平面无 $C_4$ 二部图**：在 $7\times 7$ 二部图上将左部点标为 ${\mathbb{Z}}_7$，右部第 $j$ 点连接左部平移集 $D+j$（$D=\{0,1,3\}\bmod 7$）。因 $D$ 的全部 $6$ 个非零差覆盖 ${\mathbb{Z}}_7\setminus\{0\}$ 恰一次，任意两左部点恰共享 $1$ 个右部邻点，故图不含 $C_4$ 且边数达 $21$，恰好达到双计数上界 $\sum_{j=0}^6\binom{d_j}{2}\le \binom{7}{2}=21$。

有限 Ramsey 现象在高维与无限集上呈现更强的结构刚性：不仅无穷完全图的有限染色必然含无穷同色团，高维组合立方体的染色也会强制出现同色组合直线，并直接蕴含整数上的等差数列染色定理。

> [!IMPORTANT] 定理 3.7（无穷 Ramsey、Hales–Jewett 与 van der Waerden 定理）
> 1. **无穷 Ramsey 定理**：对任意正整数 $k,r\ge 1$，将无穷可数集 ${\mathbb{N}}$ 的全部 $k$-元子集 $\binom{{\mathbb{N}}}{k}$ 作任意 $r$-染色，必存在无穷子集 $M\subseteq{\mathbb{N}}$，使得 $\binom{M}{k}$ 全为同色。
> 2. **Hales–Jewett 定理**：在字母表 $[t]=\{1,\dots,t\}$ 的 $N$-维立方体 $[t]^N$ 中，一条**组合直线**（combinatorial line）由非空通配符坐标集 $W\subseteq[N]$ 与固定坐标值 $a_i\in[t]$（$i\notin W$）决定，由点列 $\{x^{(c)}\}_{c=1}^t$ 组成，其中 $x^{(c)}_i=c$（$i\in W$）且 $x^{(c)}_i=a_i$（$i\notin W$）。对任意 $t,r\ge 1$，存在常数 $\mathrm{HJ}(t,r)$，使得只要 $N\ge\mathrm{HJ}(t,r)$，对 $[t]^N$ 的任意 $r$-染色都包含一条同色组合直线。
> 3. **van der Waerden 定理**：对任意 $k,r\ge 1$，存在常数 $W(k,r)$，使得对整数区间 $\{1,2,\dots,W(k,r)\}$ 的任意 $r$-染色都包含长为 $k$ 的非平凡同色等差数列。

**证明.** (1) 仅证 $k=2$（一般 $k$ 可按 $k$ 归纳）。设 $c:\binom{{\mathbb{N}}}{2}\to[r]$ 为 $r$-染色。令 $S_0\coloneqq{\mathbb{N}}$；递归第 $m\ge 1$ 步，取 $v_m\coloneqq\min S_{m-1}$。将剩余无穷集 $S_{m-1}\setminus\{v_m\}$ 按边 $\{v_m,u\}$ 的颜色划分为 $r$ 类，由无穷鸽笼原理必存在某颜色 $c_m\in[r]$ 与无穷子集 $S_m\subseteq S_{m-1}\setminus\{v_m\}$，使得对一切 $u\in S_m$ 均有 $c(\{v_m,u\})=c_m$。对无穷颜色序列 $(c_1,c_2,\dots)\in[r]^{\mathbb{N}}$ 再用无穷鸽笼原理，存在某色 $c^*$ 与严格递增指标列 $m_1<m_2<\dots$ 使 $c_{m_j}=c^*$。因 $j<\ell$ 时 $v_{m_\ell}\in S_{m_j}$，故 $c(\{v_{m_j},v_{m_\ell}\})=c_{m_j}=c^*$，无穷子集 $M\coloneqq\{v_{m_1},v_{m_2},\dots\}$ 即为同色团。（由卷二第 1 章紧致性或 König 无穷引理，无穷 Ramsey 定理亦直接推出任意多色超图有限 Ramsey 数的存在性。）

(2)–(3) Hales–Jewett 定理通过对 $t$ 归纳、结合聚焦同色直线扇（Shelah 组合论证给出原始递归上界）获证。现由 (2) 一行推出 (3)：取 $N\coloneqq\mathrm{HJ}(k,r)$ 及字母表 $\{0,1,\dots,k-1\}$，考虑单射 $k$-进制编码 $\iota:\{0,1,\dots,k-1\}^N\to\{0,1,\dots,k^N-1\}$，定义为 $\iota(x_1,\dots,x_N)\coloneqq\sum_{i=1}^N x_i k^{i-1}$。将 $\{1,\dots,k^N\}$ 的任意 $r$-染色拉回至 $\{0,\dots,k-1\}^N$（平移 $1$ 位），由 Hales–Jewett 定理必存在一条同色组合直线 $\{x^{(c)}\}_{c=0}^{k-1}$（非空通配符集 $W\subseteq[N]$）。其在 $\iota$ 下的像为

$$
\iota(x^{(c)}) = \sum_{i\notin W} a_i k^{i-1} + c\sum_{i\in W} k^{i-1}, \qquad c=0,1,\dots,k-1,
$$

因 $W\neq\emptyset$ 故公差 $d=\sum_{i\in W}k^{i-1}>0$，恰为长 $k$ 的非平凡同色等差数列，于是 $W(k,r)\le k^{\mathrm{HJ}(k,r)}$。 $\blacksquare$

将图的边（$2$-元子集）推广至 $k$-一致超图（即集合族 $\mathcal{F}\subseteq\binom{[n]}{k}$），便进入**极值集合论**（extremal set theory）的核心领域，以下三大定理分别刻画相交约束、影子压缩与无交花瓣结构。

> [!IMPORTANT] 定理 3.8（Erdős–Ko–Rado（EKR）相交族定理）
> 设整数 $n\ge 2k\ge 2$，$\mathcal{F}\subseteq\binom{[n]}{k}$ 为**相交族**（即对任意 $A,B\in\mathcal{F}$ 均有 $A\cap B\neq\emptyset$）。则
>
> $$
> |\mathcal{F}| \le \binom{n-1}{k-1}, \tag{3.4}
> $$
>
> 且上界由固定某一点 $x_0\in[n]$ 的星族 $\{A\in\binom{[n]}{k} : x_0\in A\}$ 达到（当 $n>2k$ 时星族是唯一极值族）。

**Katona 圆周双计数证明.** 考虑 $[n]$ 的全部 $(n-1)!$ 个定向圆周排列 $\sigma$。称一个 $k$-元子集 $A\subseteq[n]$ 为 $\sigma$ 上的**连续弧**，若 $A$ 的元素在圆周 $\sigma$ 上连续排列。

**断言**：对任意固定圆周排列 $\sigma$，$\mathcal{F}$ 至多包含 $\sigma$ 上的 $k$ 条连续弧。若 $\mathcal{F}$ 不含 $\sigma$ 的任何连续弧，结论平凡；否则任取一条属于 $\mathcal{F}$ 的连续弧 $A_0$，沿圆周将其顺次标为位置 $1,2,\dots,k$。任何其他与 $A_0$ 相交的连续弧，要么以位置 $j\in\{2,\dots,k\}$ 为起点（记为 $B_j=\{j,\dots,j+k-1\}\bmod n$），要么以位置 $j-1$ 为终点（记为 $C_j=\{j-k,\dots,j-1\}\bmod n$）。由于 $n\ge 2k$，对每个 $j\in\{2,\dots,k\}$，两条长 $k$ 的弧 $B_j$ 与 $C_j$ 沿圆周互不相交。因 $\mathcal{F}$ 为相交族，每对 $\{B_j,C_j\}$ 中至多一条落入 $\mathcal{F}$。加上 $A_0$ 本身，$\mathcal{F}$ 在 $\sigma$ 上至多含 $1+(k-1)=k$ 条连续弧，断言得证。

现对二元组 $(\sigma,A)$（$\sigma$ 为圆周排列，$A\in\mathcal{F}$ 为 $\sigma$ 的连续弧）作双计数：

- 先选 $\sigma$（共 $(n-1)!$ 种），由断言每个 $\sigma$ 对应至多 $k$ 个 $A\in\mathcal{F}$，总数 $\le k(n-1)!$；
- 先选 $A\in\mathcal{F}$，将 $A$ 视作整体块与其余 $n-k$ 个元素排成圆周有 $(n-k)!$ 种排法，再对块内 $k$ 个元素内部排列有 $k!$ 种，故每个 $A$ 恰是 $k!(n-k)!$ 个圆周排列的连续弧。

比较两端立得 $|\mathcal{F}|\cdot k!(n-k)!\le k(n-1)!$，整理即证 $|\mathcal{F}|\le \frac{(n-1)!}{(k-1)!(n-k)!}=\binom{n-1}{k-1}$。 $\blacksquare$

> [!IMPORTANT] 定理 3.9（Kruskal–Katona 影子定理与 Erdős–Rado 向日葵引理）
> 1. **Kruskal–Katona 影子定理**：对 $k$-一致集合族 $\mathcal{F}\subseteq\binom{[n]}{k}$，定义其**下影子**（lower shadow）为 $\partial\mathcal{F}\coloneqq\{B\in\binom{[n]}{k-1} : \exists A\in\mathcal{F},\ B\subset A\}$。将 $|\mathcal{F}|$ 唯一表为 $k$-级联和 $|\mathcal{F}|=\binom{a_k}{k}+\binom{a_{k-1}}{k-1}+\dots+\binom{a_t}{t}$（$a_k>a_{k-1}>\dots>a_t\ge t\ge 1$），则
>
> $$
> |\partial\mathcal{F}| \ge \binom{a_k}{k-1}+\binom{a_{k-1}}{k-2}+\dots+\binom{a_t}{t-1},
> $$
>
>   等号在反字典序（colex）初始段处取到。其光滑实数形式（Lovász 形式）为：若 $|\mathcal{F}|=\binom{x}{k}\coloneqq\frac{x(x-1)\cdots(x-k+1)}{k!}$（实数 $x\ge k$），则 $|\partial\mathcal{F}|\ge \binom{x}{k-1}$。
> 2. **向日葵引理（Sunflower Lemma）**：称 $p$ 个互异集合 $S_1,\dots,S_p$ 构成一朵**$p$-向日葵**（$p$-sunflower），若存在公共**花芯** $Y$ 使一切 $i\neq j$ 均满足 $S_i\cap S_j=Y$（即花瓣 $S_i\setminus Y$ 两两不相交）。任意满足 $|\mathcal{F}| > k!\,(p-1)^k$ 的 $k$-一致集合族 $\mathcal{F}$ 必包含一朵 $p$-向日葵。

**证明.** (1) Kruskal–Katona 定理的核心证法是**压缩移位**（shifting / compression）：反复用小指标替换集合中的大指标以把 $\mathcal{F}$ 推向左压缩族而不增大 $|\partial\mathcal{F}|$，再对维数作归纳。

(2) 对 $k\ge 1$ 归纳证明向日葵引理。当 $k=1$ 时，$|\mathcal{F}|>p-1$ 意味着 $\mathcal{F}$ 含至少 $p$ 个互异单点集，它们构成以 $Y=\emptyset$ 为花芯的 $p$-向日葵。设结论对 $k-1$ 成立（$k\ge 2$）。在 $\mathcal{F}$ 中任取一个极大两两不相交子族 $\mathcal{M}\subseteq\mathcal{F}$：

- 若 $|\mathcal{M}|\ge p$，则 $\mathcal{M}$ 本身即构成花芯为空集的 $p$-向日葵；
- 若 $|\mathcal{M}|\le p-1$，记 $U\coloneqq\bigcup_{M\in\mathcal{M}} M$，则 $|U|\le k(p-1)$。由 $\mathcal{M}$ 的极大性，$\mathcal{F}$ 中每个集合都至少与 $U$ 交于一点。由鸽笼原理，必存在某元素 $x\in U$ 至少属于

$$
\frac{|\mathcal{F}|}{|U|} > \frac{k!\,(p-1)^k}{k(p-1)} = (k-1)!\,(p-1)^{k-1}
$$

  个 $\mathcal{F}$ 中的集合。令 $\mathcal{F}_x\coloneqq\{S\setminus\{x\} : S\in\mathcal{F},\ x\in S\}$，这是规模超过 $(k-1)!\,(p-1)^{k-1}$ 的 $(k-1)$-一致族。由归纳假设，$\mathcal{F}_x$ 含一朵 $p$-向日葵 $\{T_1,\dots,T_p\}$（花芯 $Y'$），将 $x$ 添回即得 $\mathcal{F}$ 中以 $Y'\cup\{x\}$ 为花芯的 $p$-向日葵 $\{T_1\cup\{x\},\dots,T_p\cup\{x\}\}$。

（注：现代延展测度方法已将上述界 $k!(p-1)^k$ 大幅改进至 $(C p\log(pk))^k$，向日葵引理也是第 12 章单调电路下界证明的经典组合引擎。） $\blacksquare$

## 3.2 Szemerédi 正则性引理、三角形移除与图结构骨架

当图的边数为 $\Theta(n^2)$ 阶时，Szemerédi 正则性引理提供了一个普适的结构定理：任意大图都能在允许极少例外对的前提下，分解为有限个几乎均匀的类随机二部图。

> [!NOTE] 定义 3.10（边密度、$\varepsilon$-正则对与划分能量）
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

> [!IMPORTANT] 引理 3.11（划分细化能量增量引理）
> 设 $\mathcal{P}=\{V_1,\dots,V_k\}$ 为 $n$-顶点图 $G$ 的一个顶点划分。
>
> 1. **细化单调性**：若划分 $\mathcal{Q}$ 细化 $\mathcal{P}$，则 $q(\mathcal{Q})\ge q(\mathcal{P})$。
> 2. **单对能量跃升**：若 $(U,W)$ 不是 $\varepsilon$-正则对，且由 $A\subseteq U, B\subseteq W$（$|A|\ge\varepsilon|U|, |B|\ge\varepsilon|W|$，$|d(A,B)-d(U,W)|>\varepsilon$）见证，则将 $U$ 剖为 $\{A,U\setminus A\}$、$W$ 剖为 $\{B,W\setminus B\}$ 使该对能量净增至少 $\varepsilon^4\frac{|U||W|}{n^2}$。
> 3. **全局细化跃升**：若 $\mathcal{P}$ 不是 $\varepsilon$-正则划分，则存在细化划分 $\mathcal{Q}$，使每块 $V_i$ 被细分为至多 $2^{k+1}$ 块（总块数 $\le k\cdot 2^{k+1}$），且满足 $q(\mathcal{Q}) > q(\mathcal{P}) + \varepsilon^5$。

**证明.** **(1)** 固定一对块 $(U,W)$ 及其各自细化 $\{U_a\}, \{W_b\}$。独立均匀随机抽取 $(x,y)\in U\times W$，令随机变量 $Z\coloneqq d(U_a,W_b)$（当 $x\in U_a, y\in W_b$）。直接计算得 $\mathbb{E}[Z]=d(U,W)$ 且 $\mathbb{E}[Z^2]=\sum_{a,b}\frac{|U_a||W_b|}{|U||W|}d(U_a,W_b)^2$。由方差非负性 $\mathbb{E}[Z^2]-\mathbb{E}[Z]^2 = \operatorname{Var}(Z)\ge 0$，两端乘以 $\frac{|U||W|}{n^2}$ 并对全部块对 $(V_i,V_j)$ 求和即证 $q(\mathcal{Q})\ge q(\mathcal{P})$。

**(2)** 在上述证明中取 $\mathcal{P}_U=\{A,U\setminus A\}$ 与 $\mathcal{P}_W=\{B,W\setminus B\}$。因事件 $\{x\in A, y\in B\}$ 概率为 $\frac{|A||B|}{|U||W|}\ge\varepsilon^2$ 且此时 $|Z-\mathbb{E}[Z]|=|d(A,B)-d(U,W)|>\varepsilon$，故

$$
\frac{n^2}{|U||W|}\bigl(q(\mathcal{P}_U,\mathcal{P}_W) - q(U,W)\bigr)
  = \operatorname{Var}(Z)
  \ge \frac{|A||B|}{|U||W|}\bigl(d(A,B)-d(U,W)\bigr)^2
  > \varepsilon^4.
$$

**(3)** 对每个非 $\varepsilon$-正则对 $(V_i,V_j)$（$i\le j$）选取见证子集 $A_{i,j}\subseteq V_i$ 与 $B_{i,j}\subseteq V_j$（对 $i<j$ 令 $(V_j,V_i)$ 共用见证对 $(B_{i,j},A_{i,j})$）。对每个 $i\in[k]$，来自非对角对的见证子集至多 $k-1$ 个，来自对角对 $(V_i,V_i)$ 的见证子集 $A_{i,i},B_{i,i}$ 至多 $2$ 个，合计至多 $k+1$ 个见证子集共同把 $V_i$ 切分为至多 $2^{k+1}$ 个原子块，形成全局共同细化 $\mathcal{Q}$。对每对 $(V_i,V_j)$，因 $\mathcal{Q}$ 细化了 $(V_i,V_j)$ 对应的见证二分划，结合 (1) 与 (2) 可知每个非正则对贡献能量增量 $> \varepsilon^4\frac{|V_i||V_j|}{n^2}$，正则对贡献 $\ge 0$。对所有 $(i,j)$ 求和：

$$
q(\mathcal{Q}) - q(\mathcal{P})
  > \sum_{(V_i,V_j)\text{ 不正则}} \varepsilon^4\frac{|V_i||V_j|}{n^2}
  > \varepsilon^4\cdot \varepsilon = \varepsilon^5.
$$ $\blacksquare$

> [!IMPORTANT] 定理 3.12（Szemerédi 正则性引理）
> 对任意 $\varepsilon>0$，存在仅依赖 $\varepsilon$ 的常数 $M(\varepsilon)$，使得任意非空有限图 $G$ 都存在一个块数 $k\le M(\varepsilon)$ 的 $\varepsilon$-正则划分 $\mathcal{P}=\{V_1,\dots,V_k\}$。进一步地，对任意给定的最小块数 $m_0\ge 1$，存在仅依赖 $\varepsilon$ 与 $m_0$ 且量级为 $O(\varepsilon^{-5})$ 层指数塔的常数 $M'(\varepsilon,m_0)$，使得任意顶点数满足 $|V(G)|\ge m_0$ 的有限图 $G$ 均存在块数满足 $m_0\le k\le M'(\varepsilon,m_0)$ 的 $\varepsilon$-正则均分划分，且任意两块的大小相差至多 $1$。

**证明.** 从平凡划分 $\mathcal{P}_0=\{V(G)\}$（块数 $k_0=1$，能量 $q(\mathcal{P}_0)\ge 0$）出发，迭代执行如下过程：若当前划分 $\mathcal{P}_t$ 已经是 $\varepsilon$-正则划分，立即停止；否则由引理 3.11(3) 构造细化 $\mathcal{P}_{t+1}$，其块数至多为 $k_{t+1}\le k_t\cdot 2^{k_t+1}$，且能量严格增加 $q(\mathcal{P}_{t+1}) > q(\mathcal{P}_t) + \varepsilon^5$。

由于对任何划分均有 $0\le q(\mathcal{P}_t)\le 1$，该迭代至多执行 $T \coloneqq \lfloor \varepsilon^{-5}\rfloor$ 步即终止。于是输出划分的块数受控于将映射 $x\mapsto x 2^{x+1}$ 复合 $T$ 次的常数上界 $M(\varepsilon)$（量级为高 $O(\varepsilon^{-5})$ 的 $2$-指数塔）。若需满足 $m_0\le k\le M'(\varepsilon,m_0)$ 的均分划分，当 $|V(G)|\le M'(\varepsilon,m_0)$ 时直接取全体单点块即可得到 $0$-正则均分划分；当 $|V(G)|$ 充分大时，可从将 $V(G)$ 均分为 $m_0$ 块的初始划分出发，在每步细化后再将各原子块切为相同大小的小块并将不足整块的残余顶点重新均分，每步带来的微小能量损失可控制在 $\varepsilon^5/2$ 以内，从而仍保证有限步终止。 $\blacksquare$

> [!IMPORTANT] 引理 3.13（三角形计数引理）
> 设 $X,Y,Z$ 为图 $G$ 中两两不相交且两两 $\varepsilon$-正则的顶点子集，且三对边密度 $d(X,Y), d(X,Z), d(Y,Z)$ 均不小于 $2\varepsilon$。则跨 $X,Y,Z$ 的三角形个数至少为
>
> $$
> (1-2\varepsilon)\bigl(d(X,Y)-\varepsilon\bigr)\bigl(d(X,Z)-\varepsilon\bigr)\bigl(d(Y,Z)-\varepsilon\bigr)\,|X||Y||Z|.
> $$

**证明.** 记 $A_Y \coloneqq \{x\in X : |N(x)\cap Y| < (d(X,Y)-\varepsilon)|Y|\}$。则 $d(A_Y, Y) < d(X,Y)-\varepsilon$，由 $(X,Y)$ 的 $\varepsilon$-正则性迫使 $|A_Y| < \varepsilon|X|$。同理，在 $Z$ 中邻点数低于 $(d(X,Z)-\varepsilon)|Z|$ 的点集 $A_Z\subseteq X$ 满足 $|A_Z|<\varepsilon|X|$。因此子集 $X' \coloneqq X\setminus(A_Y\cup A_Z)$ 满足 $|X'|\ge (1-2\varepsilon)|X|$。对每个 $x\in X'$，令 $N_Y\coloneqq N(x)\cap Y$ 与 $N_Z\coloneqq N(x)\cap Z$，则 $|N_Y|\ge (d(X,Y)-\varepsilon)|Y|\ge \varepsilon|Y|$ 且 $|N_Z|\ge \varepsilon|Z|$。调用 $(Y,Z)$ 的 $\varepsilon$-正则性得 $e(N_Y, N_Z)\ge (d(Y,Z)-\varepsilon)|N_Y||N_Z|$。对所有 $x\in X'$ 求和即得所证下界。 $\blacksquare$

> [!IMPORTANT] 定理 3.14（三角形移除引理）
> 对任意 $\varepsilon>0$，存在仅依赖 $\varepsilon$ 的常数 $\delta=\delta(\varepsilon)>0$，使得任意 $n$-顶点图 $G$ 若含少于 $\delta n^3$ 个三角形，则可删去至多 $\varepsilon n^2$ 条边使其成为无三角形图。

**证明.** 不妨设 $\varepsilon\in(0,1)$（若 $\varepsilon\ge 1$，删去全部至多 $\binom{n}{2}\le\varepsilon n^2$ 条边即平凡成立）。取正则参数 $\eta \coloneqq \varepsilon/4\in(0,1/4)$ 与最小块数 $m_0\coloneqq\lceil 4/\varepsilon\rceil$，记定理 3.12 均分版给出的块数上界为 $M'\coloneqq M'(\eta, m_0)$，并令 $\delta(\varepsilon)\coloneqq (1-2\eta)\eta^3(2M')^{-3}>0$。因 $\delta(\varepsilon)<(2M')^{-3}$，当 $n<2M'$ 时条件“少于 $\delta n^3<1$ 个三角形”意味着 $G$ 已无三角形，结论平凡；故下设 $n\ge 2M'$。对 $G$ 应用定理 3.12（均分版）得到均分 $\eta$-正则划分 $\mathcal{P}=\{V_1,\dots,V_k\}$，满足 $m_0\le k\le M'$ 且每块大小 $|V_i|\ge\lfloor n/k\rfloor\ge\frac{n}{M'}-1\ge\frac{n}{2M'}$。执行三类删边清理：

1. 删去所有块内部边（由均分性每块均满足 $|V_i|-1\le\lfloor n/k\rfloor\le n/k$，故至多 $\sum_{i=1}^k\binom{|V_i|}{2} \le \frac{1}{2}\sum_{i=1}^k |V_i|\frac{n}{k} = \frac{n^2}{2k} \le \frac{\varepsilon}{8}n^2$ 条）；
2. 删去所有非 $\eta$-正则对 $(V_i,V_j)$ 之间的全部边（至多 $\eta n^2 = \frac{\varepsilon}{4}n^2$ 条）；
3. 删去所有密度 $d(V_i,V_j) < 2\eta$ 的块对之间的全部边（至多 $2\eta\binom{n}{2} < \frac{\varepsilon}{2}n^2$ 条）。

总删边数严格少于 $(\frac{1}{8}+\frac{1}{4}+\frac{1}{2})\varepsilon n^2 < \varepsilon n^2$。若清理后的剩余图 $G'$ 仍含一个三角形（其三顶点必落入三个互异块 $V_a,V_b,V_c$），则 $(V_a,V_b), (V_a,V_c), (V_b,V_c)$ 必两两 $\eta$-正则且密度均 $\ge 2\eta$。由引理 3.13，原图 $G$ 中跨 $V_a,V_b,V_c$ 的三角形数至少为

$$
(1-2\eta)\eta^3 |V_a||V_b||V_c|
  \ge (1-2\eta)\eta^3\left(\frac{n}{2M'}\right)^3 = \delta(\varepsilon)\,n^3,
$$

与假设 $G$ 含少于 $\delta n^3$ 个三角形矛盾。故 $G'$ 必为无三角形图。 $\blacksquare$

> [!WARNING] 正则性引理的塔式增长界与例外对不可消除反例
> 1. **塔式界并非证明粗糙，而是本质下界**：在定理 3.12 的证明中，$M(\varepsilon)$ 是高度 $O(\varepsilon^{-5})$ 的 $2$-指数塔；事实上，已有严格结果证明存在一族稠密图，其任意 $\varepsilon$-正则划分的块数下界至少为高 $\Omega(\varepsilon^{-1/16})$ 的指数塔（Gowers 塔式下界）。上述移除引理的证明因而只给出极小的 $\delta(\varepsilon)$。
> 2. **反例：半图 $H_n$ 迫使例外非正则对必然存在**：考虑 $2n$-顶点二部**半图** $H_n$，左右部为 $A=\{a_1,\dots,a_n\}$ 与 $B=\{b_1,\dots,b_n\}$，边集为 $\{a_i b_j : i\le j\}$。当容差 $\varepsilon\in(0,1/64)$ 固定且顶点数 $n$ 相对于块数 $k$ 充分大时，即对任意由常数界定的块数 $k\le M(\varepsilon)$ 令 $n\to\infty$，从而排除 $k=2n$ 时每个单点自成一块导致所有块对平凡 $0$-正则的退化情形，在 $H_n$ 的任意均分 $k$-划分中总有 $\Omega(k)$ 个块对 $(V_i,V_j)$ 在下标序上发生交错：其各自包含占块大小至少 $\varepsilon$ 比例的子集对，一组之间全连而密度为 $1$，另一组之间无边而密度为 $0$，故绝不可能是 $\varepsilon$-正则对。具体地，在每块 $V_i$ 内分别将左右部顶点按下标排列，每列两端各去掉 $\lceil\varepsilon |V_i|\rceil$ 项（不足则清空）。至多去掉 $8\varepsilon n+4k$ 个顶点，故仍有 $\Omega(n)$ 个下标 $t$ 的 $a_t,b_t$ 同时保留。若它们分属 $V_i,V_j$（允许 $i=j$），则取两列一前一后的端段即可得到上述两种密度。每对块至多对应 $\lceil2n/k\rceil$ 个这样的下标，故至少有 $\Omega(k)$ 个非正则块对。这证明正则性引理中“允许至多 $\varepsilon$ 比例例外对”的条款无法去掉。

在稀疏图与拓扑结构一侧，着色、平面性与树宽构成了组合优化与参数化算法的结构骨架。

> [!NOTE] 定义 3.15（图着色、平面图与树宽）
> 1. 图 $G$ 的**色数** $\chi(G)$ 是使相邻顶点异色所需的最小颜色数；**边色数** $\chi'(G)$ 是使共端点边异色所需的最小颜色数。若最大度为 $\Delta$，贪心着色立得 $\chi(G)\le \Delta+1$（Brooks 定理指出除奇圈与完全图外连通图满足 $\chi(G)\le\Delta$）；Vizing 定理断言简单图满足 $\Delta\le \chi'(G)\le\Delta+1$。
> 2. 若图 $G$ 可嵌入欧氏平面使边仅在公共端点相交，称 $G$ 为**平面图**（planar graph）。Kuratowski–Wagner 定理刻画平面图等价于不含 $K_5$ 与 $K_{3,3}$ 作为图子式（通过删点、删边与缩边可达之图）。
> 3. 图 $G=(V,E)$ 的一个**树分解**由一棵树 $T$ 及每个节点 $t\in V(T)$ 对应的顶点袋 $B_t\subseteq V$ 构成，满足：(i) $\bigcup_t B_t = V$；(ii) 每条边 $uv\in E$ 至少共现于某个袋 $B_t$；(iii) 对每个顶点 $v\in V$，包含 $v$ 的所有袋构成 $T$ 的一棵连通子树。该分解的宽度为 $\max_t |B_t|-1$，所有树分解宽度的最小值称为 $G$ 的**树宽**（treewidth），记作 $\mathrm{tw}(G)$。

例如，所有至少含一条边的树的树宽为 $1$（单点树 $K_1$ 的树宽为 $0$）；长 $n\ge 3$ 的圈 $C_n$ 固定一点 $v_1$ 后依次将三元组 $\{v_1,v_i,v_{i+1}\}$ 连成路径树分解，袋大小至多 $3$，故 $\mathrm{tw}(C_n)=2$；而 $K_r$ 必整体落于某袋，故 $\mathrm{tw}(K_r)=r-1$。第 12 章将把有界树宽直接转化为线性时间动态规划。对平面图，Euler 示性数与 Kempe 链立刻给出经典的五色定理。

> [!IMPORTANT] 定理 3.16（平面图五色定理）
> 任意有限简单平面图 $G$ 均满足 $\chi(G)\le 5$。

**证明.** 先由连通平面嵌入的 Euler 公式 $v - e + f = 2$（当 $v\ge 3$ 时每个面边界闭游走至少含 $3$ 条边，桥边两侧各计一次，故 $2e\ge 3f$）推出 $e\le 3v-6$；对 $v\ge 3$ 的非连通平面图，可在不同连通分量间补加桥边使其连通并保持简单平面性，从而仍有 $e\le 3v-6$。故当 $v\ge 3$ 时平均度 $\frac{2e}{v} < 6$（$v\le 2$ 时各点度数 $\le 1$），即任何非空平面图必含一个度数 $\le 5$ 的顶点。

下对顶点数 $n$ 作归纳。当 $n\le 5$ 时结论平凡。设 $n\ge 6$，取 $G$ 中一个度数 $\le 5$ 的顶点 $v$，由归纳假设对平面图 $G-v$ 存在一个合法 $5$-着色 $c:V\setminus\{v\}\to\{1,2,3,4,5\}$。若 $N(v)$ 中未用满 $5$ 种颜色，将空缺色直接赋给 $v$ 即毕。否则 $d(v)=5$，且按平面嵌入中围绕 $v$ 的顺时针次序，五个邻点 $v_1,v_2,v_3,v_4,v_5$ 依次染有互异颜色 $1,2,3,4,5$。

考察由所有染颜色 $1$ 或 $3$ 的顶点张成的诱导子图 $H_{1,3}$：

- 若 $v_1$ 与 $v_3$ 位于 $H_{1,3}$ 的不同连通分量，将 $v_1$ 所在连通分量内的颜色 $1$ 与 $3$ 互换（称为 **Kempe 链反转**）。此操作保持 $G-v$ 的合法着色，且把 $v_1$ 改染为 $3$，而 $v_3$ 仍为 $3$，腾出颜色 $1$ 给 $v$。
- 若 $v_1$ 与 $v_3$ 在 $H_{1,3}$ 中由一条 $1$-$3$ 交替路径 $P$ 相连，则 $P$ 连同边 $v v_1, v v_3$ 在平面上形成一条 Jordan 闭曲线，将 $v_2$ 与 $v_4$ 严格分隔在闭曲线内外两侧。此时考察 $2$-$4$ 诱导子图 $H_{2,4}$：由于 $P$ 上全为色 $1,3$ 顶点，$H_{2,4}$ 的任意路径不能穿越 $P$，故 $v_2$ 与 $v_4$ 必属于 $H_{2,4}$ 的不同连通分量。对 $v_2$ 所在分量作 $2$-$4$ 色互换，腾出颜色 $2$ 赋给 $v$，归纳完成。 $\blacksquare$

在更宏观的结构图论层面，平面图对偶性、图子式良拟序理论与完美图理论构成了刻画稀疏与结构化图类的三大支柱。

> **注 3.17（平面图对偶与圈—割对偶）**：
给定连通平面图嵌入 $G=(V,E)$，将其每个面化作顶点、每条分隔两侧面 $f_1,f_2$ 的边 $e\in E$ 化作连接 $f_1,f_2$ 的对偶边 $e^*$，便得**平面图对偶**（planar dual）$G^*$（允许自环与重边），满足 $(G^*)^*\cong G$ 以及 $v(G^*)=f(G), e(G^*)=e(G), f(G^*)=v(G)$。在代数组合上，$G$ 中的简单圈精确对应 $G^*$ 中的极小边割，$G$ 的生成树恰对应 $G^*$ 中互补边集构成的生成树——这一对偶正是第 8 章图拟阵与余图拟阵对偶的几何原型，也在第 15 章二维表面码（Surface Code）中分别充当 $Z$-型与 $X$-型稳定子格。

> [!IMPORTANT] 定理 3.18（Robertson–Seymour 图子式定理与网格子式定理）
> 记 $H\preceq_{\mathrm{m}} G$ 表示 $H$ 是 $G$ 的**图子式**（graph minor，即 $H$ 可由 $G$ 经删点、删边与缩边获得）。
>
> 1. **图子式良拟序（WQO）定理**：有限图全体在子式偏序 $\preceq_{\mathrm{m}}$ 下构成**良拟序**（well-quasi-ordering）：任意无穷图序列 $G_1,G_2,\dots$ 中必存在 $i<j$ 使得 $G_i\preceq_{\mathrm{m}} G_j$。由此直接推出：任意对取子式封闭的图族 $\mathcal{F}$ 仅具有*有限个*极小禁子式（推广了平面图的 Kuratowski–Wagner 禁子式 $\{K_5,K_{3,3}\}$），且由于固定图 $H$ 的子式判定存在 $O(v(G)^3)$ 多项式时间算法，任意子式封闭图族均存在多项式时间判定算法。
> 2. **网格子式定理（排除网格定理）**：存在函数 $f:{\mathbb{N}}\to{\mathbb{N}}$（现已优化至多项式界 $f(k)=O(k^9\,\operatorname{polylog} k)$），使得任意满足树宽 $\mathrm{tw}(G)\ge f(k)$ 的图 $G$ 必包含 $k\times k$ 平面网格图 $\boxplus_k$ 作为图子式；因此不含 $\boxplus_k$ 子式的图必有 $\mathrm{tw}(G)<f(k)$。反之，若 $k\ge2$ 且 $G$ 含 $\boxplus_k$ 子式，则由树宽的子式单调性有 $\mathrm{tw}(G)\ge\mathrm{tw}(\boxplus_k)=k$。这一对偶直接奠定了第 12 章参数化复杂度中“大树宽即含大网格、小树宽即可动态规划”的双分支范式。

另一类与树宽并行、却可包含任意稠密图的核心结构图类是完美图，其研究在组合结构与凸优化（半定规划）之间架起了直接桥梁。

> [!NOTE] 定义 3.19（完美图、奇洞与 Lovász $\vartheta$ 函数）
> 1. 对任意图 $G$ 恒有 $\omega(G)\le \chi(G)$。若对 $G$ 的每一个诱导子图 $H$ 均满足等式 $\chi(H)=\omega(H)$，则称 $G$ 为**完美图**（perfect graph）。例如二部图、弦图与比较图（可比偏序图）均为完美图，而长 $2k+1\ge 5$ 的诱导奇圈称为**奇洞**（odd hole），其补图称为**奇反洞**（odd antihole），二者皆不完美（$\omega(C_{2k+1})=2<3=\chi(C_{2k+1})$）。
> 2. 对 $n$ 顶点图 $G=(V,E)$，称单位向量族 $\{u_v\}_{v\in V}\subset{\mathbb{R}}^d$ 为 $G$ 的**标准正交表示**，若任意不相邻两顶点 $v\not\sim w$ 满足 $u_v^\top u_w=0$。定义 **Lovász $\vartheta$ 函数**为
>
> $$
> \begin{aligned}
>     \vartheta(G)
>     &\coloneqq \min_{\{u_v\},\,\|c\|_2=1} \max_{v\in V} \frac{1}{(c^\top u_v)^2} \\
>     &= \max\!\bigl\{\langle J, X\rangle : X\succeq 0,\ \operatorname{Tr}(X)=1,\ X_{ij}=0\ (\forall ij\in E)\bigr\},
>   \end{aligned} \tag{3.5}
> $$
>
>   其中 $J=\mathbf{1}\mathbf{1}^\top$，右端等价表述为标准半定规划（SDP，参见卷十第 11 章）。

> [!IMPORTANT] 定理 3.20（强完美图定理与 Lovász 三明治定理）
> 1. **强完美图定理（SPGT）**：图 $G$ 为完美图当且仅当 $G$ 是 Berge 图，即 $G$ 既不含奇洞也不含奇反洞作为诱导子图（特别蕴含 Lovász 弱完美图定理：$G$ 完美当且仅当其补图 $\overline{G}$ 完美）。
> 2. **Lovász $\vartheta$ 三明治定理**：对任意有限简单图 $G$，成立夹逼不等式
>
> $$
> \omega(G) \le \vartheta(\overline{G}) \le \chi(G)
>     \qquad\bigl(\text{等价地 }\alpha(G)\le \vartheta(G)\le \chi(\overline{G})\bigr). \tag{3.6}
> $$
>
>   特别地，在完美图上两端重合为 $\omega(G)=\vartheta(\overline{G})=\chi(G)$，从而尽管一般图上求 $\omega(G),\alpha(G),\chi(G)$ 均为 $\mathsf{NP}$-难，利用半定规划（卷十第 11 章）可在多项式时间内精确求出任意完美图的团数、独立数与色数。

**证明.** 仅证三明治不等式 (3.6) 的等价形式 $\alpha(G)\le\vartheta(G)\le\chi(\overline{G})$。

- **下界 $\alpha(G)\le\vartheta(G)$**：设 $I\subseteq V$ 为大小为 $\alpha(G)$ 的最大独立集。在 (3.5) 的 SDP 形式中取半正定矩阵 $X\coloneqq \frac{1}{|I|}\mathbf{1}_I\mathbf{1}_I^\top$：显然 $X\succeq 0$、$\operatorname{Tr}(X)=1$，且因 $I$ 为独立集，所有边 $ij\in E$ 均满足 $X_{ij}=0$，故 $X$ 可行；其目标值为 $\langle J,X\rangle = \frac{1}{|I|}(\mathbf{1}^\top\mathbf{1}_I)^2 = |I| = \alpha(G)$，因此 $\vartheta(G)\ge \alpha(G)$。
- **上界 $\vartheta(G)\le\chi(\overline{G})$**：设 $\overline{G}$ 可用 $k=\chi(\overline{G})$ 色正常着色，即 $V(G)$ 可划分为 $k$ 个团 $K_1,\dots,K_k$。取 ${\mathbb{R}}^k$ 的标准正交基 $e_1,\dots,e_k$，将 $K_r$ 中所有顶点均赋予向量 $u_v\coloneqq e_r$，并取句柄向量 $c\coloneqq \frac{1}{\sqrt{k}}(e_1+\dots+e_k)$。若 $v,w$ 在 $G$ 中不相邻，则必落于不同团 $K_r\neq K_s$，故 $u_v^\top u_w = e_r^\top e_s = 0$，即 $\{u_v\}$ 是合法标准正交表示。每个顶点满足 $(c^\top u_v)^2=1/k$，代入 (3.5) 的极小化定义立得 $\vartheta(G)\le k=\chi(\overline{G})$。

将 $G$ 换为补图 $\overline{G}$ 即得 (3.6)。 $\blacksquare$

## 3.3 线性代数方法、多项式方法与 Shearer 熵计数

当组合计数对象满足带模奇偶约束或受限交集大小时，把集合编码为有限域向量或低次多项式，往往能绕过复杂的容斥与图论归约，一行读出精确维数界。

> [!IMPORTANT] 定理 3.21（奇偶城定理与模素数 Frankl–Wilson 交集定理）
> 设底层全集为 $[n]=\{1,\dots,n\}$，集合族 $\mathcal{F}=\{A_1,\dots,A_m\}\subseteq 2^{[n]}$。
>
> 1. **奇偶城定理**（Oddtown）：若对一切 $i$ 均有 $|A_i|\equiv 1\pmod 2$，且对一切 $i\neq j$ 均有 $|A_i\cap A_j|\equiv 0\pmod 2$，则 $m\le n$。
> 2. **模素数 Frankl–Wilson 定理**：设 $p$ 为素数，$L\subseteq \{0,1,\dots,p-1\}$ 满足 $|L|=s$。若对一切 $A\in\mathcal{F}$ 均有 $|A|\bmod p \notin L$，且对一切互异 $A,B\in\mathcal{F}$ 均有 $|A\cap B|\bmod p\in L$，则
>
> $$
> |\mathcal{F}| \le \sum_{i=0}^{s} \binom{n}{i}. \tag{3.7}
> $$

**证明.** **(1)** 对每个 $A_i\in\mathcal{F}$ 赋特征向量 $v_i\in\mathbb{F}_2^n$（第 $k$ 坐标为 $\mathbf{1}_{k\in A_i}$）。按标准模 $2$ 双线性型 $\langle x,y\rangle \coloneqq \sum_{k=1}^n x_k y_k \in \mathbb{F}_2$，题设等价于 $\langle v_i, v_j\rangle = \delta_{ij}$。若存在标量 $c_1,\dots,c_m\in\mathbb{F}_2$ 使 $\sum_{j=1}^m c_j v_j = 0$，与 $v_i$ 作内积即得 $c_i = \sum_j c_j\langle v_i,v_j\rangle = 0$。故 $v_1,\dots,v_m$ 在 $n$ 维空间 $\mathbb{F}_2^n$ 中线性无关（等价于关联矩阵 $M$ 满足 $M M^\top = I_m \pmod 2$，故 $\operatorname{rank}_{\mathbb{F}_2}(M)=m$），从而 $m\le \dim\mathbb{F}_2^n = n$。

**(2)** 对每个 $A\in\mathcal{F}$，记其特征向量 $v_A\in\{0,1\}^n\subseteq \mathbb{F}_p^n$，在多元多项式环 $\mathbb{F}_p[x_1,\dots,x_n]$ 中构造次数至多为 $s=|L|$ 的多项式

$$
f_A(x_1,\dots,x_n) \coloneqq \prod_{\ell\in L}\Bigl(\sum_{k\in A} x_k - \ell\Bigr).
$$

在布尔超立方体 $\{0,1\}^n$ 上恒有 $x_k^2 = x_k$。将 $f_A$ 展开并反复以 $x_k$ 替换一切 $x_k^r$（$r\ge 2$），得到唯一的次数 $\le s$ 的**多线性多项式** $\tilde{f}_A(x)$，它在 $\{0,1\}^n$ 上与 $f_A$ 逐点同值。检验估值：对任意 $B\in\mathcal{F}$，$\sum_{k\in A}(v_B)_k = |A\cap B|\bmod p$，故当 $B\neq A$ 时 $|A\cap B|\bmod p\in L$ 迫使 $\tilde{f}_A(v_B)=0$，而当 $B=A$ 时 $|A|\bmod p\notin L$ 保证 $\tilde{f}_A(v_A)\neq 0$。若 $\sum_{A\in\mathcal{F}} c_A \tilde{f}_A = 0$，代入 $x=v_B$ 立得 $c_B\tilde{f}_B(v_B)=0\Rightarrow c_B=0$。因此 $\{\tilde{f}_A\}_{A\in\mathcal{F}}$ 在次数 $\le s$ 的多线性多项式子空间中线性无关；该空间的单项式基为 $\{\prod_{k\in S} x_k : S\subseteq [n], |S|\le s\}$，维数恰为 $\sum_{i=0}^s \binom{n}{i}$，即证 (3.7)。 $\blacksquare$

线性代数秩方法同样是**组合设计理论**（combinatorial design theory）的基石。在实验设计、纠错码与有限几何中，人们要求子集族（区组）均匀覆盖全部点对，其基本对象如下。

> [!NOTE] 定义 3.22（平衡不完全区组设计（BIBD）、Steiner 系与正交拉丁方）
> 1. **BIBD**：设 $v>k\ge 2$ 且 $\lambda\ge 1$。有限点集 $X$（$|X|=v$）上的 $b$ 个 $k$-元子集（称为**区组**）$\mathcal{B}=\{B_1,\dots,B_b\}$ 称为一个 **$(v,k,\lambda)$-平衡不完全区组设计**（balanced incomplete block design，亦称 $2$-$(v,k,\lambda)$ 设计），若 $X$ 中任意两个互异点恰好同时出现在 $\lambda$ 个区组中。由双计数立得每个点所属的区组数恒为同一常数 $r$，且参数满足两条必要恒等式：
>
> $$
> v r = b k, \qquad \lambda(v-1) = r(k-1). \tag{3.8}
> $$
> 2. **Steiner 系**：当 $t$-元子集恰被覆盖 $\lambda=1$ 次时称为 **Steiner 系** $S(t,k,v)$。特别地，$2$-$(v,3,1)$ 设计即 **Steiner 三元系** $\mathrm{STS}(v)$（由 (3.8) 得必要条件 $v\equiv 1\text{ 或 }3\pmod 6$，且 Kirkman 证明该条件亦充分；例 3.6(2) 中的 Fano 平面即最小的非平凡 Steiner 三元系 $\mathrm{STS}(7)$，也是 $2$-$(7,3,1)$ 对称设计）。
> 3. **正交拉丁方（MOLS）**：$q$ 阶**拉丁方**（Latin square）是 $[q]$ 上每行每列恰含每个符号一次的 $q\times q$ 矩阵。两个 $q$ 阶拉丁方 $A,B$ 称为**正交**的，若有序对 $(A_{ij},B_{ij})$ 随 $(i,j)$ 遍历 $[q]^2$ 时恰覆盖 $[q]^2$ 中全部 $q^2$ 对各一次。至多存在 $q-1$ 个两两正交的 $q$ 阶拉丁方（MOLS），且达到上界 $q-1$ 等价于存在 $q$ 阶有限仿射/射影平面——后者恰好是一个 $2$-$(q^2+q+1,q+1,1)$ 对称 BIBD（当 $q$ 为素数幂时可由有限域 $\mathbb{F}_q$ 上的线性映射 $A^{(c)}_{xy}=c x+y$ 显式构造）。

一个自然的问题是：在非平凡 $(v,k,\lambda)$-BIBD 中，区组数 $b$ 能否少于点数 $v$？经典的 Fisher 不等式通过关联矩阵的实秩给出了简洁否定的回答。

> [!IMPORTANT] 定理 3.23（Fisher 不等式）
> 对任意非平凡 $(v,k,\lambda)$-BIBD（$2\le k < v$，$\lambda\ge 1$），区组数必不少于点数：
>
> $$
> b \ge v. \tag{3.9}
> $$

**证明.** 构造 $v\times b$ 点—区组关联矩阵 $N\in\{0,1\}^{v\times b}$，其中 $N_{x,j}\coloneqq\mathbf{1}_{x\in B_j}$。计算实对称矩阵 $M\coloneqq N N^\top\in{\mathbb{R}}^{v\times v}$：每个对角元 $(N N^\top)_{x,x}$ 为包含点 $x$ 的区组数 $r$，每个非对角元 $(N N^\top)_{x,y}$（$x\neq y$）为同时包含 $x,y$ 的区组数 $\lambda$，故

$$
N N^\top = (r-\lambda) I_v + \lambda J_v,
$$

其中 $J_v=\mathbf{1}\mathbf{1}^\top$ 为全 $1$ 矩阵。由 (3.8) 与 $k<v$，有

$$
r = \lambda\frac{v-1}{k-1} > \lambda,
$$

故 $r-\lambda>0$。由于 $J_v$ 的特征值为 $v$（重数 $1$，对应 $\mathbf{1}$）与 $0$（重数 $v-1$，对应 $\mathbf{1}^\perp$），$N N^\top$ 的全部特征值为 $r+(v-1)\lambda=rk>0$（重数 $1$）与 $r-\lambda>0$（重数 $v-1$），均严格为正。因此 $N N^\top$ 满秩可逆（行列式为 $rk(r-\lambda)^{v-1}>0$），从而

$$
v = \operatorname{rank}(N N^\top) \le \operatorname{rank}(N) \le b.
$$ $\blacksquare$

当 (3.9) 取等号（$b=v$，等价于 $r=k$）时，设计称为**对称 BIBD**（如 Fano 平面与任意素数幂阶射影平面），此时不仅任意两点共现于 $\lambda$ 个区组，对偶地任意两区组亦恰交于 $\lambda$ 个点。

在线性代数之外，信息论中的 Shannon 熵也是估计组合规模的有力工具。对取值于有限集 $S$ 的随机变量 $X$，定义其（二进）**Shannon 熵**为 $H(X) \coloneqq -\sum_{s\in S} \mathbb{P}(X=s)\log_2\mathbb{P}(X=s)$（约定 $0\log_2 0 = 0$）。由 Jensen 不等式知 $0\le H(X)\le \log_2|S|$（均匀分布取等），条件熵满足链式法则 $H(X_1,\dots,X_n) = \sum_{i=1}^n H(X_i\mid X_1,\dots,X_{i-1})$，且增加条件永不增熵：$H(X\mid Y,Z)\le H(X\mid Y)$。

> [!IMPORTANT] 定理 3.24（Shearer 熵不等式）
> 设 $X=(X_1,\dots,X_n)$ 为联合离散随机向量，$\mathcal{A}$ 为 $[n]$ 的若干子集组成的多重族，且每个坐标 $i\in[n]$ 至少被 $\mathcal{A}$ 中的 $r$ 个子集覆盖。记 $X_A \coloneqq (X_i)_{i\in A}$，则
>
> $$
> \sum_{A\in\mathcal{A}} H(X_A) \ge r\, H(X). \tag{3.10}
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

> [!IMPORTANT] 推论 3.25（Shearer 熵法推导三角形上界与正则图独立集界）
> 1. **三角形数上界**：任意含 $m$ 条边的简单图 $G$，其无序三角形总数 $T(G)$ 满足
>
> $$
> T(G) \le \frac{(2m)^{3/2}}{6}. \tag{3.11}
> $$
> 2. **正则图独立集上界**：任意含 $n$ 个顶点的 $d$-正则图（$d\ge 1$），其独立集总数 $i(G)$ 满足 $i(G)\le 3^{n/2}$。

**证明.** **(1)** 若 $T(G)=0$ 结论平凡。设 $T(G)\ge 1$，从 $G$ 的全部 $6T(G)$ 个有序三角形 $(x,y,z)$（三顶点两两相邻）中均匀随机抽取一个 $(X,Y,Z)$，则 $H(X,Y,Z)=\log_2(6T(G))$。取坐标覆盖族 $\mathcal{A}=\{\{1,2\},\{2,3\},\{1,3\}\}$，每个坐标恰被覆盖 $r=2$ 次。由定理 3.24 得

$$
2\log_2\bigl(6T(G)\bigr) = 2 H(X,Y,Z) \le H(X,Y) + H(Y,Z) + H(X,Z).
$$

每个二维边缘 $(X,Y),(Y,Z),(X,Z)$ 都只取值于 $G$ 的全部 $2m$ 条有向边上，故其熵皆 $\le \log_2(2m)$。由此得 $2\log_2(6T(G))\le 3\log_2(2m)$，两端取以 $2$ 为底的指数并开方即证 (3.11)。

**(2)** 从 $G$ 的全体独立集中均匀随机抽取一个独立集 $I$，记其指示向量 $X=(X_v)_{v\in V}\in\{0,1\}^n$，则 $H(X)=\log_2 i(G)$。取覆盖族 $\mathcal{A}=E(G)$（每条边视为两元坐标集）：因 $G$ 是 $d$-正则图，每个顶点恰好出现在 $r=d$ 条边中，而总边数为 $nd/2$。对任意边 $e=uv\in E(G)$，$(X_u,X_v)$ 不能同时为 $1$，故至多取 $(0,0),(0,1),(1,0)$ 这 $3$ 个状态，从而 $H(X_u,X_v)\le \log_2 3$。调用定理 3.24 得

$$
d\log_2 i(G) = d\,H(X) \le \sum_{uv\in E(G)} H(X_u,X_v) \le \frac{nd}{2}\log_2 3,
$$

除以 $d$ 即证 $i(G)\le 3^{n/2}$。 $\blacksquare$

#### 例 3.26（Eventown 偶交反例与 Frankl–Wilson 维度对照）

把奇偶城定理中的“$|A_i|$ 为奇数”改为“$|A_i|$ 为偶数”，同时保持两两偶交 $|A_i\cap A_j|\equiv 0\pmod 2$（称为 **Eventown**），线性界 $n$ 立即放宽为指数界 $2^{\lfloor n/2\rfloor}$：将 $[n]$ 划分为 $\lfloor n/2\rfloor$ 个两两不相交的二元对（奇数时弃去末点），取任意若干个二元对之并构成的族大小为 $2^{\lfloor n/2\rfloor}$，其任意成员与任意交集均为偶数大小。此时所有特征向量均落在自正交子空间 $W\subseteq W^\perp\subset\mathbb{F}_2^n$ 中，模 $2$ Gram 矩阵退化为零矩阵 $M M^\top \equiv 0\pmod 2$，线性无关性不再成立；反过来，因为 $\dim W + \dim W^\perp = n$ 且 $W\subseteq W^\perp$ 迫使 $\dim W\le \lfloor n/2\rfloor$，故任何 Eventown 族大小也绝不超过 $|W|\le 2^{\lfloor n/2\rfloor}$。

## 3.4 算法实现：Rust 极值图局部搜索与 Ramsey 界核验

本节用零依赖 Rust 2021（使用确定性 `xorshift64` 伪随机源确保结果完全复现）将本章的极值与 Ramsey 理论转化为可执行验证器，包含三部分：

1. **Ramsey 精确界核验**：结合 $C_5$ 给出的下界，用邻接位掩码（`u16`）穷举验证 $6$-顶点图无一能同时避开红蓝 $K_3$（实证 $R(3,3)=6$）；显式构造例 3.6(1) 的 $8$-顶点循环图 $M_8$（差集 $\{1,4,7\}$）并逐子集检验其无红 $K_3$、无蓝 $K_4$（实证 $R(3,4)>8$）。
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
    println!("n=10 C4-free best found: {} (KST<=17)", c4_best);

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
n=10 C4-free best found: 16 (KST<=17)
Fano 7x7 C4-free: 21 edges, maximal=true
```

程序在毫秒级内完成了四项独立验证：遍历 $K_6$ 全部 $2^{15}=32\,768$ 种二着色后避免单色三角形的构型数为 $0$；$8$-点循环图 $M_8$ 同时避开红 $K_3$ 与蓝 $K_4$；在 $n=10$ 上局部搜索精准找到边数为 $33$ 的无 $K_4$ 图（恰等于 Turán 图 $T_{10,3}=K_{4,3,3}$ 的精确极值）以及边数为 $16$ 的无 $C_4$ 图（精确值 $\mathrm{ex}(10,C_4)=16$，紧贴 KST 上界 $\lfloor\frac{10}{4}(1+\sqrt{37})\rfloor=17$）；最后 Fano $7\times 7$ 二部图补入任意一条缺边都会触发 $C_4$，直观展现了代数组合构造的饱和刚性。

> [!NOTE] 多维视角与跨卷贯通：极值结构与算法复杂度的双向桥接
> 本章的极值、正则性与代数/熵方法在全书中承上启下：
>
> 1. **代数与线性空间接口**：奇偶城与 Frankl–Wilson 定理将卷四第 1 章的有限域矩阵秩与多线性多项式维数转化为紧致的组合上界，同一多项式方法亦将驱动第 13 章的 Schwartz–Zippel 检验与第 17 章的 Reed–Muller 码构造。
> 2. **概率与随机图接口**：Turán 定理的随机排列证法（Caro–Wei 型界）预演了第 4 章的概率方法；而 $R(k,k)$ 的指数下界与无短圈高色数图的存在性将在第 4 章通过一阶矩与删除法给出证明。
> 3. **性质检验与参数化算法接口**：三角形移除引理是第 5 章稠密图性质检验（常数次采样区分无三角形与远离无三角形）的直接理论基石；平面图结构与树宽 $\mathrm{tw}(G)$ 则为第 12 章的动态规划与固定参数可解（$\mathsf{FPT}$）算法提供结构参数。

## 本章习题

1. **3.1** **[基础]**  计算 $n=11$ 顶点无 $K_4$ 简单图的最大边数 $\mathrm{ex}(11, K_4)$ 及 $n=7$ 顶点无三角形图的最大边数 $\mathrm{ex}(7, K_3)$，给出唯一的极值图结构并核对二次上界 $(1-1/r)n^2/2$ 的余差。
2. **3.2** **[基础]**  证明任意 $n\ge 3$ 顶点的简单二部平面图满足 $e\le 2n-4$，由此推出 $K_{3,3}$ 非平面；设 Petersen 图 $P$ 以 $\{1,2,3,4,5\}$ 的全部 $2$-元子集为顶点，两顶点相邻当且仅当对应子集不相交，分别求五圈 $C_5$ 与 $P$ 的色数 $\chi$ 及边色数 $\chi'$。
3. **3.3** **[进阶]**  设图 $G$ 为 $n$ 顶点 $K_{r+1}$-自由图，用数学归纳法（对 $n$ 每次删去一个 $r$-团 $K_r$，而非正文对 $r$ 的归纳）重新给出 Turán 定理 $e(G)\le e(T_{n,r})$ 的完整证明。
4. **3.4** **[进阶]**  证明任意不含 $K_3$ 的 $n$ 顶点图满足边数 $m\le\lfloor n^2/4\rfloor$ 的另类 Cauchy–Schwarz 证法（对每条边 $uv$ 利用 $d(u)+d(v)\le n$），并严格证明当 $n=2k$ 为偶数时取等图在同构意义下唯一为 $K_{k,k}$。
5. **3.5** **[挑战]**  证明三色三角形 Ramsey 数满足递推上界 $R(3,3,3)\le 17$（即对 $K_{17}$ 的边作红、蓝、绿三着色必现单色三角形）；并利用有限域 $\mathbb{F}_{16}$ 乘法群中的三次剩余陪集划分构造 $K_{16}$ 的三着色，说明 $R(3,3,3)=17$。
6. **3.6** **[编程]**  编写自包含 Python（NumPy）程序实现两项代数与信息论核验：(1) 在 $\mathbb{F}_2$ 上编写高斯消元求秩函数，验证奇偶城满秩构造（$m=n$ 时 $MM^\top\equiv I_n\pmod 2$）与 Eventown 指数族（$n=8$ 时 $2^4=16$ 个偶交偶大小子集满足 $MM^\top\equiv 0\pmod 2$ 且 $\operatorname{rank}_{\mathbb{F}_2}(M)=4$）；(2) 在完全图 $K_n$、Turán 图 $T_{n,3}$ 及伪随机稠密图上统计精确三角形数 $T(G)$，核对推论 3.25 的 Shearer 上界 $T(G)\le (2m)^{3/2}/6$ 并输出比值表（含 `assert` 核验）。
