# 第 7 章 图论算法、网络流与匹配对偶

> [!TIP] 对偶证书与可撤销增广：组合优化的统一结构
> 假设甲可胜任任务 $A,B$，乙只能胜任任务 $A$。若贪心先把任务 $A$ 分给甲，乙便无事可做；必须允许沿反向边“撤销”甲的旧指派、改派至任务 $B$，才能把任务 $A$ 腾给乙并将总匹配数从 $1$ 增至 $2$。这一简单现象折射出本章全部核心算法的共同骨架：
>
> 1. **势能与三角不等式**：面对含负权边的有向图，引入顶点势函数 $h:V\to{\mathbb{R}}$ 将边权平移为非负重权 $w(u,v)+h(u)-h(v)\ge 0$，既不改变任何同起终点路径的相对优劣，又把负环存在性化为差分约束系统的不可行性（Johnson 重权与 Bellman–Ford 判别）。
> 2. **剩余网络与强对偶**：网络流通过剩余反向弧精确编码“可撤销的流量”；当且仅当剩余图中再无源汇增广路时，源可达集给出容量恰等于当前流值的最小割，从而用组合构造同时证明了流与割的强对偶性及整数容量下整数最优解的存在性；分层阻塞流更把最坏复杂度压至强多项式 $O(V^2 E)$ 与单位网络上的 $O(E\sqrt{V})$。
> 3. **奇环障碍与带花树收缩**：二分图的匹配对偶（Hall/König）可直接归约为单位容量网络流；但一般图中的奇圈破坏了单调二部性，唯有通过 Tutte–Berge 奇分量亏缺公式与 Edmonds 带花树收缩，方能把奇圈折叠为单一超顶点并在多项式时间内求解最大匹配。

## 7.1 最短路、Johnson 势能重权与负环判别

设 $G=(V,E,w)$ 为带实边权 $w:E\to{\mathbb{R}}$ 的有限有向图（$|V|=n, |E|=m$）。顶点对 $(u,v)$ 的最短路距离 $\operatorname{dist}_w(u,v)$ 定义为从 $u$ 到 $v$ 的全部有向步行权值之和的下确界；若从 $u$ 可达某负权有向环且由该环可达 $v$，则下确界为 $-\infty$，若从 $u$ 不可达 $v$，则记为 $+\infty$。

> [!NOTE] 定义 7.1（可行顶点势与 Johnson 边权平移）
> 称函数 $h:V\to{\mathbb{R}}$ 为 $G=(V,E,w)$ 的**可行势函数**（feasible potential），若对每条有向弧 $(u,v)\in E$ 均满足差分约束
>
> $$
> h(v) \le h(u) + w(u,v).
> $$
>
> 给定任意势函数 $h:V\to{\mathbb{R}}$，定义**重权函数**（reweighting）为
>
> $$
> \widetilde{w}(u,v) \coloneqq w(u,v) + h(u) - h(v), \qquad (u,v)\in E. \tag{7.1}
> $$
>
> 称有向闭步行 $C=(v_0,v_1,\dots,v_k=v_0)$ 为**负权环**（negative cycle），若其总权 $w(C)\coloneqq\sum_{j=0}^{k-1} w(v_j,v_{j+1})<0$。

对任意从 $a$ 到 $b$ 的有向路径 $P=(v_0=a, v_1,\dots,v_k=b)$，重权和产生首尾相消的望远镜求和：

$$
\widetilde{w}(P)
  = \sum_{j=0}^{k-1}\bigl(w(v_j,v_{j+1}) + h(v_j) - h(v_{j+1})\bigr)
  = w(P) + h(a) - h(b). \tag{7.2}
$$

由于差项 $h(a)-h(b)$ 仅依赖起终点而与中间路径无关，重权不改变任意两顶点间最短路的集合，且任意有向环的权值保持不变（$\widetilde{w}(C)=w(C)$）。

> [!IMPORTANT] 定理 7.2（势能存在性、Bellman–Ford 负环判别与 Johnson 算法）
> 设 $G=(V,E,w)$ 为含 $n$ 个顶点的带权有向图。向 $G$ 添加超级源 $s_0\notin V$ 及 $n$ 条零权弧 $(s_0,v)$（$v\in V$），初始化 $d_0(s_0)=0$、$d_0(v)=+\infty$（$v\in V$），按如下 Bellman–Ford 递推执行 $n$ 轮全弧松弛：
>
> $$
> d_k(v) \coloneqq \min\Bigl(d_{k-1}(v),\;\min_{(u,v)\in E\cup(\{s_0\}\times V)}\bigl(d_{k-1}(u)+w(u,v)\bigr)\Bigr).
> $$
>
> 则以下三项等价：
>
> 1. $G$ 不含负权环；
> 2. 存在可行势函数 $h:V\to{\mathbb{R}}$ 使重权 $\widetilde{w}\ge 0$ 处处非负；
> 3. 第 $n+1$ 轮松弛不再严格降低任何顶点的 $d$-值（即 $d_{n+1}=d_n$，记 $h(v)\coloneqq d_n(v)$ 即为可行势）。
>
> 当无负权环时，先将各点距离初始化为零，以 $O(V+VE)$ 运行一次 Bellman–Ford 求得势能 $h$，再用非负权 $\widetilde{w}$ 对每个源点各跑一次二叉堆 Dijkstra 算法，即在 $O\bigl(V(E+V)\log V\bigr)$ 时间内求得全部顶点对最短路（稀疏图下远优于 Floyd–Warshall 的 $O(V^3)$）。

**证明.** **(2)$\Rightarrow$(1)**：若存在可行势 $h$，则 $\widetilde{w}(e)\ge 0$ 对所有弧成立；对任意有向环 $C$，由 (7.2) 得 $w(C)=\widetilde{w}(C)\ge 0$，故无负权环。

**(1)$\Rightarrow$(3)**：易对 $k$ 归纳验证，$d_k(v)$ 恰等于增广图中从 $s_0$ 到 $v$ 且至多含 $k$ 条弧的有向步行最小权。当 $G$ 无负权环时，任意从 $s_0$ 到 $v$ 的有向步行若重复经过某顶点，删去其间非负权子环不增加总权，故最短步行必可在至多含 $n$ 条弧的简单路径（首步由 $s_0$ 进入 $V$，其后在 $V$ 内至多走 $n-1$ 步）上达到。因此对一切 $v\in V$ 均有 $d_{n+1}(v)=d_n(v)$，且由第 $n+1$ 轮松弛定义立刻推出 $d_n(v)\le d_n(u)+w(u,v)$ 对全部 $(u,v)\in E$ 成立。

**(3)$\Rightarrow$(2)**：若 $d_{n+1}=d_n$，所有 $d_n(v)\le 0$ 均有限（因存在单弧 $s_0\to v$ 权为 $0$），且满足 $d_n(v)\le d_n(u)+w(u,v)$，故 $h\coloneqq d_n$ 恰使 $\widetilde{w}(u,v)=w(u,v)+h(u)-h(v)\ge 0$。最后，在非负权 $\widetilde{w}$ 上 Dijkstra 算法正确性由贪心出队不变式保证，还原原距离仅需 $\operatorname{dist}_w(a,b)=\operatorname{dist}_{\widetilde{w}}(a,b)-h(a)+h(b)$。 $\blacksquare$

#### 例 7.3（Johnson 势能重权与负环判别手算算例）

在顶点集 $\{0,1,2,3\}$ 上取有向弧 $(0,1):2$、$(1,2):-3$、$(0,2):1$、$(2,3):2$、$(3,0):1$。图含负权边 $(1,2)$，但有向圈 $0\to 1\to 2\to 3\to 0$ 权和为 $2-3+2+1=2>0$，另圈 $0\to 2\to 3\to 0$ 权和为 $4>0$，故无负环。以超级源 $s_0$ 作零初值松弛：$h(0)=0, h(1)=0, h(2)=-3, h(3)=-1$（第 $4$ 轮无变化）。代入 (7.1) 得全非负重权：

$$
\widetilde{w}(0,1)=2,\quad \widetilde{w}(1,2)=0,\quad \widetilde{w}(0,2)=4,\quad \widetilde{w}(2,3)=0,\quad \widetilde{w}(3,0)=0.
$$

从 $0$ 跑 Dijkstra 立得 $\operatorname{dist}_{\widetilde{w}}(0,3)=2$，还原原距 $\operatorname{dist}_w(0,3)=2-h(0)+h(3)=1$（对应最短路 $0\to 1\to 2\to 3$，原权 $2-3+2=1$）。若把弧 $(3,0)$ 权值由 $1$ 改为 $-2$，则圈 $0\to 1\to 2\to 3\to 0$ 权和变为 $-1<0$，第 $5$ 轮松弛将严格更新顶点势从而立即检出负环。

定理 7.2 的 $O\bigl(V(E+V)\log V\bigr)$ 界基于普通二叉堆；若改用支持摊还 $O(1)$ 降键操作的 Fibonacci 堆，Dijkstra 复杂度可进一步降至 $O(E+V\log V)$，Johnson 全源最短路则降至 $O(VE+V^2\log V)$。支撑这类高效动态结构的核心分析框架是**摊还分析**（amortized analysis）。

> [!NOTE] 定义 7.4（摊还分析的势能法）
> 对经历操作序列 $\mathrm{op}_1,\dots,\mathrm{op}_T$ 的数据结构，记初始状态为 $D_0$、第 $i$ 步操作后的状态为 $D_i$，实际耗时为 $c_i$。引入非负**势能函数**（potential function）$\Phi:\mathcal{D}\to{\mathbb{R}}_{\ge 0}$ 并令 $\Phi(D_0)=0$，定义第 $i$ 步的**摊还代价**为
>
> $$
> \hat{c}_i \coloneqq c_i + \Phi(D_i) - \Phi(D_{i-1}). \tag{7.3}
> $$
>
> 对 $i=1,\dots,T$ 望远镜求和，立即得到最坏总代价的上界：$\sum_{i=1}^T c_i = \sum_{i=1}^T \hat{c}_i - \Phi(D_T) \le \sum_{i=1}^T \hat{c}_i$。

> [!IMPORTANT] 命题 7.5（三类核心动态数据结构：Fibonacci 堆、伸展树与动态树）
> 1. **Fibonacci 堆**：由一组满足堆序的树构成，维护树根数 $t(H)$ 与已失去过一个子节点的**标记节点**数 $m(H)$，取势能 $\Phi(H)\coloneqq t(H)+2m(H)$。通过惰性合并与**级联剪枝**（cascading cut）：当某节点降键违背堆序时将其切出为新根，若其父节点为根则停止，若为未标记的非根节点则置标，若已标记则继续切出父节点并取消标记，沿祖先链递归。设单次降键触发 $k\ge 0$ 次级联剪枝，则实际代价为 $O(k+1)$、新增 $k+1$ 棵树、净减少至少 $k-1$ 个标记节点（被剪出的 $k$ 个祖先均取消标记，仅最终父节点可能新增 $1$ 个标记），故势能变化 $\Delta\Phi\le (k+1)-2(k-1)=3-k$，摊还代价仅为 $O(1)$；而 `extract-min` 通过同度树合并保证最大度数 $D(n)=O(\log n)$，摊还代价 $O(\log n)$。由此 Dijkstra 最短路达到时间界 $O(E+V\log V)$。
> 2. **伸展树（Splay Tree）**：自调整二叉搜索树，每次访问节点 $x$ 后通过 `Zig`、`Zig-Zig` 与 `Zig-Zag` 旋转将 $x$ 提升至树根。记节点 $v$ 的子树大小为 $s(v)$、秩为 $r(v)\coloneqq\log_2 s(v)$，取势能 $\Phi(T)\coloneqq\sum_{v\in T} r(v)$。由访问引理，单次伸展操作 $\mathrm{splay}(x)$ 的摊还旋转次数不超过 $3\bigl(r(\mathrm{root})-r(x)\bigr)+1=O(\log n)$，且自动具备静态最优性与工作集局部性。
> 3. **Link–Cut 动态树**：通过重轻偏爱路径剖分将动态森林拆为若干不相交路径，每条路径用按深度为键的辅助伸展树维护。核心操作 `access`$(v)$ 沿实虚边切换将根到 $v$ 的路径整体暴露为一棵辅助伸展树，借助势能分析摊还耗时仅 $O(\log n)$，从而在 $O(\log n)$ 摊还时间内支持加边 `link`、断边 `cut` 与根到点路径最小容量查询/整路减流。将其嵌入第 7.2 节的 Dinic 算法，单轮阻塞流由 $O(VE)$ 加速至 $O(E\log V)$，使一般网络最大流总时间降至 $O(VE\log V)$。

## 7.2 最大流最小割定理、LP 对偶、Edmonds–Karp 与 Dinic 复杂度

网络流是组合优化的核心模型：它既是一类具有全幺模约束的线性规划，又能通过纯图论增广在强多项式时间内同时产出原始最优解与对偶最优证书。

> [!NOTE] 定义 7.6（流网络、可行流、剩余网络与 $s$-$t$ 割）
> **流网络**是一个四元组 $(G,c,s,t)$，其中 $G=(V,E)$ 为有限有向图，$s,t\in V$（$s\neq t$）为源点与汇点，$c:E\to{\mathbb{R}}_{\ge 0}$ 为容量函数（不失一般性假设无反向平行弧，否则可插中点拆分）。
>
> 1. 称 $f:E\to{\mathbb{R}}$ 为**可行流**，若满足容量限制 $0\le f(e)\le c(e)$（$\forall e\in E$）及所有中间顶点 $v\in V\setminus\{s,t\}$ 处的**流守恒** $\sum_{e\in\delta^+(v)} f(e)=\sum_{e\in\delta^-(v)} f(e)$。流的值定义为源点净流出 $|f|\coloneqq\sum_{e\in\delta^+(s)} f(e)-\sum_{e\in\delta^-(s)} f(e)$。
> 2. 给定可行流 $f$，定义**剩余网络** $G_f=(V,E_f)$：对每条原弧 $e=(u,v)\in E$，若 $c_f(u,v)\coloneqq c(e)-f(e)>0$ 则置正向剩余弧 $(u,v)$；若 $c_f(v,u)\coloneqq f(e)>0$ 则置反向剩余弧 $(v,u)$。$G_f$ 中的有向 $s$-$t$ 简单路径称为**增广路**（augmenting path），其瓶颈容量为 $\Delta\coloneqq\min_{a\in P} c_f(a)>0$。
> 3. 称顶点划分 $(S,T)$（$s\in S, t\in T, S\sqcup T=V$）为**$s$-$t$ 割**，其容量定义为出割弧容量之和 $c(S,T)\coloneqq\sum_{u\in S,v\in T,(u,v)\in E} c(u,v)$。

> [!IMPORTANT] 引理 7.7（割流恒等式与弱对偶）
> 对任意可行流 $f$ 与任意 $s$-$t$ 割 $(S,T)$，成立
>
> $$
> |f| = \sum_{\substack{u\in S, v\in T\\(u,v)\in E}} f(u,v)
>       - \sum_{\substack{u\in T, v\in S\\(u,v)\in E}} f(u,v)
>       \le c(S,T), \tag{7.4}
> $$
>
> 等号成立当且仅当全部出割弧饱和（$f(e)=c(e)$）且全部入割弧为零流（$f(e)=0$）。

**证明.** 将流守恒方程在 $v\in S$ 上求和（仅 $v=s$ 净流出等于 $|f|$，其余皆为 $0$）：所有两端皆在 $S$ 内部的弧一正一负精确抵消，余下恰好为从 $S$ 指向 $T$ 的出割流减去从 $T$ 指向 $S$ 的入割流。再利用 $f(e)\le c(e)$ 与 $f(e)\ge 0$ 立得 (7.4) 及等号条件。 $\blacksquare$

> [!IMPORTANT] 定理 7.8（最大流最小割定理与整性定理）
> 设 $(G,c,s,t)$ 为流网络，$f$ 为可行流。则以下三款等价：
>
> 1. $f$ 是最大流；
> 2. 剩余网络 $G_f$ 中不存在 $s$-$t$ 增广路；
> 3. 存在 $s$-$t$ 割 $(S,T)$ 使得 $|f|=c(S,T)$。
>
> 进一步，最大流值恒等于**最小割**容量 $\max_f |f|=\min_{(S,T)} c(S,T)$；且若所有容量均为非负整数 $c(e)\in{\mathbb{Z}}_{\ge 0}$，则必存在全整数取值的最大流。

**证明.** (3) $\Rightarrow$(1) 直接由引理 7.7 给出：任何可行流 $f'$ 均满足 $|f'|\le c(S,T)=|f|$。

(1) $\Rightarrow$(2) 用反证法：若 $G_f$ 中存在瓶颈容量 $\Delta>0$ 的 $s$-$t$ 增广路 $P$，沿 $P$ 的正向弧加 $\Delta$、反向弧减 $\Delta$，所得 $f'$ 仍满足容量限制与流守恒，且 $|f'|=|f|+\Delta>|f|$，与 $f$ 最大矛盾。

(2) $\Rightarrow$(3)：设 $G_f$ 无 $s$-$t$ 增广路，令 $S\coloneqq\{v\in V : G_f\text{ 中存在 }s\text{ 到 }v\text{ 的有向路径}\}$、$T\coloneqq V\setminus S$。则 $s\in S$ 且 $t\in T$，故 $(S,T)$ 是 $s$-$t$ 割。对任意跨割原弧 $e=(u,v)\in E$：若 $u\in S,v\in T$，必有 $f(e)=c(e)$（否则正向剩余弧 $(u,v)\in E_f$ 迫使 $v\in S$）；若 $u\in T,v\in S$，必有 $f(e)=0$（否则反向剩余弧 $(v,u)\in E_f$ 迫使 $u\in S$）。由引理 7.7 的等号条件立得 $|f|=c(S,T)$。

为证最大流存在性，注意到全体可行流构成的**可行域** $\mathcal{F}\subseteq \prod_{e\in E}[0,c(e)]\subset{\mathbb{R}}^{|E|}$ 是非空有界闭凸多面体（含零流 $f\equiv 0$），线性目标 $f\mapsto |f|$ 在紧集 $\mathcal{F}$ 上必达最大值，故由 (1) $\Rightarrow$(3) 即得 $\max_f |f|=\min_{(S,T)} c(S,T)$。当 $c(e)\in{\mathbb{Z}}_{\ge 0}$ 时，从零流开始反复沿任意增广路增广（Ford–Fulkerson 过程）：每步瓶颈 $\Delta\ge 1$ 皆为正整数，流值严格递增至少 $1$ 且受限于整数上界 $c(\{s\},V\setminus\{s\})$，故有限步内终止于无增广路的整数可行流，由 (2) $\Rightarrow$(1) 其恰为整数最大流。 $\blacksquare$

> [!IMPORTANT] 推论 7.9（Menger 路径-割对偶定理）
> 在有限有向图 $G=(V,E)$ 中（$s,t\in V$ 且 $(s,t)\notin E$）：
>
> 1. $s$ 到 $t$ 的最多边不相交有向路径条数，等于断开所有 $s$-$t$ 路径所需删去的最少弧数；
> 2. $s$ 到 $t$ 的最多内部顶点不相交有向路径条数，等于断开所有 $s$-$t$ 路径所需删去的最少内部顶点数。

**证明.** 对 (1)，赋每条弧单位容量 $c(e)=1$：由定理 7.8 的整性定理，最大整数流去除环流后分解为边不相交 $s$-$t$ 路径，其最大条数等于最小 $s$-$t$ 割的出弧数。对 (2)，将每个中间顶点 $v\in V\setminus\{s,t\}$ 拆分为入点 $v^-$ 与出点 $v^+$ 并连单位容量弧 $(v^-,v^+)$，原弧 $(u,v)$ 改为 $(u^+,v^-)$ 赋容量 $+\infty$；有限容量最小割仅能切在内部顶点弧 $(v^-,v^+)$ 上，从而精确对应最小 $s$-$t$ 点割集。 $\blacksquare$

> [!IMPORTANT] 命题 7.10（最大流–最小割的线性规划强对偶与互补松弛）
> 在流网络 $(G,c,s,t)$ 上，最大流问题可写为线性规划
>
> $$
> \max \sum_{e\in\delta^+(s)} f_e - \sum_{e\in\delta^-(s)} f_e
>   \quad\text{s.t.}\quad
>   0\le f_e\le c_e,\ \sum_{e\in\delta^+(v)} f_e = \sum_{e\in\delta^-(v)} f_e\ (v\neq s,t).
> $$
>
> 其线性规划对偶（引入边对偶变量 $y_e\ge 0$ 与顶点势 $p_v\in{\mathbb{R}}$，归一化 $p_s=1,p_t=0$）为
>
> $$
> \min \sum_{e\in E} c_e y_e
>   \quad\text{s.t.}\quad
>   y_{uv} \ge p_u - p_v\ (\forall (u,v)\in E),\quad y_e\ge 0,\quad p_s=1,\ p_t=0. \tag{7.5}
> $$
>
> 则原始最优值等于对偶最优值，且存在全 $0$-$1$ 取值的整数最优对偶解 $p=\mathbf{1}_S, y=\mathbf{1}_{\partial^+(S)}$（对应最小 $s$-$t$ 割 $(S,T)$）。

**证明.** 对任意原始可行流 $f$ 与对偶可行解 $(p,y)$，由 $f_e\ge 0$、$y_{uv}\ge p_u-p_v$ 与流守恒（中间点处 $p_v$ 系数抵消）直接验证弱对偶：

$$
\begin{aligned}
\sum_{e\in E} c_e y_e
  &\ge \sum_{e=(u,v)\in E} f_e (p_u - p_v) \\
  &= p_s|f| - p_t|f| + \sum_{v\neq s,t} p_v\!\Bigl(\sum_{e\in\delta^+(v)}f_e - \sum_{e\in\delta^-(v)}f_e\Bigr) = |f|.
\end{aligned}
$$

另一方面，取定理 7.8 产出的最大流 $f^*$ 与最小割 $(S,T)$，置 $p_u\coloneqq\mathbf{1}_{u\in S}$ 与 $y_{uv}\coloneqq\mathbf{1}_{u\in S,v\in T}$。显然 $p_s=1,p_t=0$ 且对所有弧满足 $y_{uv}\ge p_u-p_v$，目标值 $\sum_e c_e y_e = c(S,T)=|f^*|$ 精确达到下界，故 $(p,y)$ 为 $0$-$1$ 对偶最优解且强对偶成立；等号条件恰对应互补松弛：$y_e>0\Rightarrow f_e=c_e$，且 $f_e>0\Rightarrow y_{uv}=p_u-p_v$。 $\blacksquare$

#### 例 7.11（指派问题的对偶势能证书与灵敏度阈值）

设 $3$ 名实验员承接 $3$ 项检测，费用矩阵为 $C(t)=\begin{pmatrix}4 & 1+t & 3\\ 2 & 0 & 5\\ 3 & 2 & 2\end{pmatrix}$（$t\ge 0$ 为第 $(0,1)$ 格的涨价幅度）。最小权完美匹配（指派问题）的对偶要求寻找行势 $u=(u_0,u_1,u_2)$ 与列势 $v=(v_0,v_1,v_2)$ 满足 $u_i+v_j\le c_{ij}$（$\forall i,j$），此时任意排列 $\pi\in S_3$ 的总费用均不低于 $\sum_i u_i+\sum_j v_j$，且等号当且仅当所选三格均满足互补松弛 $c_{i,\pi(i)}=u_i+v_{\pi(i)}$。考察排列 $\pi_0=(1,0,2)$（总费用 $(1+t)+2+2=5+t$），构造随 $t$ 线性平移的对偶势证书

$$
u(t) = (3,\, 2-t,\, 2),
  \qquad
  v(t) = (t,\, t-2,\, 0).
$$

逐格检验剩余费用矩阵 $c_{ij}-u_i-v_j$，按行依次为 $(1-t,0,0)$、$(0,0,3+t)$、$(1-t,2-t,0)$：只要 $0\le t\le 1$，全部 $9$ 格均非负，且 $\pi_0$ 的三格剩余费用恒为 $0$，故 $\sum u_i+\sum v_j=5+t$ 证明 $\pi_0$ 在区间 $[0,1]$ 上始终最优；当 $t=1$ 时出现三个费用均为 $6$ 的最优解 $(1,0,2),(0,1,2),(2,1,0)$；而当 $t>1$ 时固定使用 $t=1$ 的证书 $u(1)=(3,1,2), v(1)=(1,-1,0)$ 依然可行，且排列 $(0,1,2)$ 总费用恒等于下界 $6<5+t$，因而 $t=1$ 恰为必须改派的精确临界点。

不过，若放弃整数容量而允许无理容量，朴素 Ford–Fulkerson 算法即使每步只选合法增广路，也可能永不终止，且收敛到远小于最大流的极限值。

#### 例 7.12（反例：无理容量网络上 Ford–Fulkerson 永不终止（Zwick 构造））

构造含 $6$ 个顶点 $\{s, v_1, v_2, v_3, v_4, t\}$ 与 $9$ 条弧的有向网络：令黄金分割倒数 $\phi\coloneqq\frac{\sqrt{5}-1}{2}\approx 0.6180$（满足 $1-\phi=\phi^2$ 及 $\phi^k-\phi^{k+1}=\phi^{k+2}$），取大整数 $X\ge 10$。$6$ 条外围弧 $(s,v_1),(s,v_3),(s,v_4),(v_1,t),(v_2,t),(v_4,t)$ 容量均为 $X$；$3$ 条核心弧 $e_1=(v_1,v_2)$、$e_2=(v_3,v_2)$、$e_3=(v_3,v_4)$ 容量依次为 $1, 1, \phi$。取割 $S=\{s,v_3,v_4\}$ 可见最大流恰为 $2X+1$（$s\to v_1\to t$ 与 $s\to v_4\to t$ 各送 $X$，$s\to v_3\to v_2\to t$ 送 $1$）。

现按如下策略选取增广路：第 $0$ 步沿 $s\to v_3\xrightarrow{e_2}v_2\to t$ 增广 $1$，使 $(e_1,e_2,e_3)$ 的正向剩余容量变为 $(1,0,\phi)=(\phi^0,0,\phi^1)$。设第 $k$ 阶段（$k\ge 1$ 奇）正向剩余容量为 $(\phi^{k-1},0,\phi^k)$ 且 $e_2$ 反向剩余为 $1$，依序执行 $4$ 次增广：

1. 路径 $B: s\to v_1\xrightarrow{e_1} v_2\xrightarrow{e_2^R} v_3\xrightarrow{e_3} v_4\to t$（增广 $\phi^k$），剩余容量化为 $(\phi^{k+1},\phi^k,0)$；
2. 路径 $C: s\to v_4\xrightarrow{e_3^R} v_3\xrightarrow{e_2} v_2\to t$（增广 $\phi^k$），剩余容量化为 $(\phi^{k+1},0,\phi^k)$；
3. 再沿路径 $B$（增广 $\phi^{k+1}$），剩余容量化为 $(0,\phi^{k+1},\phi^{k+2})$；
4. 路径 $A: s\to v_3\xrightarrow{e_2} v_2\xrightarrow{e_1^R} v_1\to t$（增广 $\phi^{k+1}$），剩余容量化为 $(\phi^{k+1},0,\phi^{k+2})$。

归纳可见该过程无穷循环永不终止，总流值收敛于

$$
1 + 2\sum_{j=1}^{\infty}\phi^j
  = 1 + \frac{2\phi}{1-\phi}
  = 1 + \frac{2}{\phi}
  = 2 + \sqrt{5} \approx 4.236 \ll 2X+1,
$$

期间每条 $X$-弧总流量始终小于 $5<X$，从未耗尽。

消除上述病理只需规范增广路的长度选择：每次只沿最短剩余路增广（Edmonds–Karp），或在整张最短路分层网络中一次性推满阻塞流（Dinic）。

> [!IMPORTANT] 引理 7.13（最短路分层距离单调性）
> 记 $\ell_f(v)\coloneqq\operatorname{dist}_{G_f}(s,v)$ 为从 $s$ 沿剩余网络 $G_f$ 执行**广度优先搜索**（BFS）所得的最短弧数距离。定义**分层网络** $L_f\coloneqq(V, E_L)$，其中 $E_L\coloneqq\{(u,v)\in E_f : \ell_f(u)<\infty,\ \ell_f(v)=\ell_f(u)+1\}$。若 $g$ 是 $L_f$ 中的任意可行流（即仅沿 $E_L$ 增广，记更新后流为 $f'=f+g$），则：
>
> 1. 对一切 $v\in V$ 均有 $\ell_{f'}(v)\ge \ell_f(v)$；
> 2. 若 $g$ 是 $L_f$ 的**阻塞流**（blocking flow，即 $L_f$ 中删去被 $g$ 饱和的弧后不存在 $s$-$t$ 路径），则严格增层 $\ell_{f'}(t)\ge \ell_f(t)+1$。

**证明.** (1) 考察 $G_{f'}$ 中任意弧 $(u,v)\in E_{f'}$。若 $(u,v)$ 原已属于 $E_f$，则由最短路三角不等式有 $\ell_f(v)\le \ell_f(u)+1$；若 $(u,v)$ 为增广 $g$ 新产生的反向弧，则其原向弧 $(v,u)\in E_L$ 满足 $\ell_f(u)=\ell_f(v)+1$，从而 $\ell_f(v)=\ell_f(u)-1 < \ell_f(u)+1$。故对 $G_{f'}$ 中任意长为 $k$ 的有向路 $s=v_0\to v_1\to\dots\to v_k=v$，逐弧累加得 $\ell_f(v)=\sum_{j=0}^{k-1}(\ell_f(v_{j+1})-\ell_f(v_j))\le k$。取遍全部 $s$-$v$ 路即得 $\ell_{f'}(v)\ge \ell_f(v)$。

(2) 设 $P=(v_0=s,\dots,v_k=t)$ 是 $G_{f'}$ 中的最短 $s$-$t$ 路，由 (1) 知 $k\ge \ell_f(t)$。若 $k=\ell_f(t)$，则累加式 $\sum_{j=0}^{k-1}(\ell_f(v_{j+1})-\ell_f(v_j))=\ell_f(t)=k$ 迫使每条弧 $(v_j,v_{j+1})$ 均满足 $\ell_f(v_{j+1})=\ell_f(v_j)+1$。这既排除了一切新反向弧（其层差为 $-1$），也说明每条弧均属未饱和的旧分层弧 $E_L$，从而 $P$ 是 $L_f$ 中残存的 $s$-$t$ 路径，与 $g$ 为阻塞流矛盾。故必有 $\ell_{f'}(t)\ge \ell_f(t)+1$。 $\blacksquare$

由引理 7.13(1) 立刻可得 **Edmonds–Karp 算法**的强多项式复杂度：每次沿单条最短路增广至少饱和一条瓶颈弧；同一弧 $(u,v)$ 若再次成为瓶颈，期间必曾被反向使用，其时 $\ell'(u)=\ell'(v)+1\ge \ell(v)+1=\ell(u)+2$，层数至少增 $2$，故每条弧至多饱和 $|V|/2$ 次，总增广轮数 $O(VE)$、总时间 $O(VE^2)$（完全不依赖容量数值）。Dinic 算法通过整轮阻塞流进一步削去一个 $|E|/|V|$ 因子，并在单位容量网络上实现平方根级加速。

> [!IMPORTANT] 定理 7.14（Dinic 算法复杂度：一般网络与单位容量网络）
> 在每轮执行 BFS 构建分层网络 $L_f$，再以带**当前弧指针**的深度优先搜索求阻塞流（当某条出弧已饱和或其终点无法到达 $t$ 时永久推进该顶点指针），记 $V=|V|, E=|E|$（无孤立点）。则 Dinic 算法求得最大流的时间复杂度为：
>
> 1. **一般实容量网络**：至多 $V-1$ 轮，每轮 $O(VE)$，总时间 $O(V^2 E)$；
> 2. **单位网络（各弧容量均为 $1$，每个中间点的入度或出度为 $1$，如二分图匹配的单位容量构造）**：总时间 $O(E\sqrt{V})$；
> 3. **单位边容量简单有向图**：总时间 $O\bigl(E\cdot\min(V^{2/3}, E^{1/2})\bigr)$。

**证明.** (1) 由引理 7.13(2)，每轮阻塞流使 $\ell_f(t)$ 至少加 $1$；因简单路至多含 $V-1$ 条弧，算法至多执行 $V-1$ 轮。在单轮分层图 $L_f$ 中，弧只删不增，故无法抵达 $t$ 的死胡同分支永无须回溯重探；所有推进当前弧指针的失败尝试合计 $O(E)$；而每次成功沿一条长至多 $V-1$ 的路推送流量时至少饱和 $1$ 条分层弧（最多发生 $E$ 次），总耗时 $O(VE)$。乘以 $V-1$ 轮即得 $O(V^2 E)$。

(2) 当所有边容量均为 $1$ 时，单轮阻塞流中每条经过的弧一旦推流即立即饱和并被永久越过，故单轮 BFS+DFS 耗时仅为 $O(E)$。设 $k\coloneqq\lceil\sqrt{V}\rceil$，前 $k$ 轮总耗时 $O(kE)=O(E\sqrt{V})$。若第 $k$ 轮后尚未终止，则 $\ell_f(t)\ge k+1$。令 $f^*$ 为整数最大流。每个中间点若已有流通过，恰有一条入弧和一条出弧反向，故在剩余图中入度或出度仍为 $1$。差流 $h\coloneqq f^*-f$ 满足 $|h|=|f^*|-|f|\eqqcolon r$ ，在 $G_f$ 中按正负分别取正向或反向弧，去掉环流后可分解为 $r$ 条内部顶点两两不相交的 $s$-$t$ 路径。每条路径长至少 $\ell_f(t)\ge k+1$，故至少占 $k$ 个内部顶点，于是 $rk\le V-2\implies r\le \sqrt{V}$。此后每轮至少使流值加 $1$，故剩余轮数至多 $\sqrt{V}$，总轮数为 $O(\sqrt{V})$，总时间 $O(E\sqrt{V})$。

(3) 对一般单位边容量简单图（允许任意顶点度），单轮仍为 $O(E)$。一方面，取 $k_1\coloneqq\lceil\sqrt{E}\rceil$，经过 $k_1$ 轮后 $r$ 条边不相交 $s$-$t$ 路径总弧数满足 $r(k_1+1)\le E\implies r<\sqrt{E}$，总轮数 $O(\sqrt{E})$，耗时 $O(E^{3/2})$。另一方面，取 $k_2\coloneqq\lceil V^{2/3}\rceil$：经过 $k_2$ 轮后 $L\coloneqq\ell_f(t)\ge k_2+1$，将顶点按层分为 $V_j\coloneqq\{v : \ell_f(v)=j\}$（$0\le j\le L$）。因 $\sum_{j=0}^{L-1}(|V_j|+|V_{j+1}|)\le 2V$，由鸽笼原理必存在某层 $j$ 使 $|V_j|+|V_{j+1}|\le 2V/L$；由算术-几何平均不等式，跨层割 $(V_{\le j}, V_{>j})$ 在简单图中的剩余弧数至多为

$$
|V_j|\cdot |V_{j+1}| \le \left(\frac{|V_j|+|V_{j+1}|}{2}\right)^2 \le \frac{V^2}{L^2} \le V^{2/3}.
$$

由弱对偶，剩余可增流量 $r\le V^{2/3}$，故剩余轮数至多 $V^{2/3}$，总时间 $O(E V^{2/3})$。综合得 $O(E\min(V^{2/3},E^{1/2}))$。 $\blacksquare$

除了分层增广路框架，网络流理论另有两大支柱：引入弧费用后的**最小费用流**（minimum-cost flow）与抛弃全局最短路、仅靠局部高度差推流的**推进–重贴标签**（push–relabel）预流算法。

> [!IMPORTANT] 定理 7.15（最小费用流的负圈最优性准则与势能互补松弛）
> 在流网络 $(G,c,s,t)$ 上附加弧费用 $a:E\to{\mathbb{R}}$，定义可行流 $f$ 的总费用为 $a(f)\coloneqq\sum_{e\in E} a(e)f(e)$。在剩余网络 $G_f$ 中，正向剩余弧 $(u,v)$ 继承费用 $a(u,v)$，反向剩余弧 $(v,u)$ 赋费用 $a(v,u)\coloneqq -a(u,v)$。则对任意流值为 $|f|=F$ 的可行流 $f$，以下三款等价：
>
> 1. $f$ 在全部流值为 $F$ 的可行流中总费用最小；
> 2. 剩余网络 $G_f$ 不含负费用有向环；
> 3. 存在顶点势函数 $\pi:V\to{\mathbb{R}}$，使得所有剩余弧 $(u,v)\in E_f$ 的约化费用均非负：
>
> $$
> a_\pi(u,v) \coloneqq a(u,v) + \pi(u) - \pi(v) \ge 0. \tag{7.6}
> $$

**证明.** **(2)$\Leftrightarrow$(3)** 直接由定理 7.2 对带权图 $(G_f,a)$ 的势能存在性等价给出（注意 (7.6) 恰等价于线性规划互补松弛条件：$f(u,v)<c(u,v)\Rightarrow a_\pi(u,v)\ge 0$ 且 $f(u,v)>0\Rightarrow a_\pi(u,v)\le 0$）。

**(1)$\Rightarrow$(2)**：若 $G_f$ 含总费用 $a(C)<0$ 的有向环 $C$，记瓶颈容量 $\Delta\coloneqq\min_{e\in C} c_f(e)>0$。沿 $C$ 推送环流 $\Delta$ 得新可行流 $f'$，流值 $|f'|=|f|=F$ 不变，但总费用严格下降 $a(f')=a(f)+\Delta\cdot a(C)<a(f)$，与 $f$ 最优矛盾。

**(2)$\Rightarrow$(1)**：任取流值同为 $F$ 的可行流 $f^*$，考察差流 $g\coloneqq f^*-f$。由 $f^*$ 与 $f$ 同值且在 $V\setminus\{s,t\}$ 处均流守恒，$g$ 在全部顶点（含 $s,t$）处净流量皆为零，是一条存在于 $G_f$ 内的循环流（正向对应 $f^*>f$，反向对应 $f^*<f$）。反复在 $g$ 的支撑弧中抽取有向环并剥离其瓶颈流，可将 $g$ 分解为有限条 $G_f$ 中的有向环 $C_1,\dots,C_k$ 及正环流 $\delta_1,\dots,\delta_k>0$，满足 $a(f^*)-a(f)=\sum_{j=1}^k \delta_j a(C_j)$。因 $G_f$ 无负费用环，每项 $a(C_j)\ge 0$，故 $a(f^*)\ge a(f)$。 $\blacksquare$

依据定理 7.15，最小费用流有两类基本算法：(i) **连续最短路法**（SSP）：维持 $G_f$ 无负环不变式，每步用当前势能 $\pi$ 给出非负约化费用 $a_\pi\ge 0$，运行一次 Dijkstra 求从 $s$ 出发的距离 $d$。若 $t$ 不可达则停止，否则更新势能 $\pi(v)\leftarrow\pi(v)+\min\{d(v),d(t)\}$（保持约化费用非负且最短路上约化费用为零）并沿该路增广，特别适用于例 7.11 的最小权二分图匹配；(ii) **最小平均费消圈法**：反复沿平均费用最小的负环消圈，可在强多项式时间内收敛。

> [!IMPORTANT] 命题 7.16（推进–重贴标签（Push–Relabel）预流算法）
> 将流守恒松弛为非负**超额流**（excess）：称满足容量限制且对一切 $v\in V\setminus\{s\}$ 均有 $e_f(v)\coloneqq\sum_{\delta^-(v)}f-\sum_{\delta^+(v)}f\ge 0$ 的函数 $f$ 为**预流**（preflow），$e_f(v)>0$ 且 $v\neq s,t$ 的顶点称为**活跃顶点**。称整数标号 $h:V\to{\mathbb{Z}}_{\ge 0}$ 为**合法高度函数**，若 $h(s)=n, h(t)=0$，且对一切剩余弧 $(u,v)\in E_f$ 均有 $h(u)\le h(v)+1$。初始化将 $s$ 的所有出弧推满并置 $h(s)=n$、其余 $h(v)=0$，循环执行两类局部操作直至无活跃顶点：
>
> - **推进（Push）**：若活跃顶点 $u$ 存在满足 $h(u)=h(v)+1$ 的剩余弧 $(u,v)\in E_f$，沿该弧推送流量 $\Delta=\min(e_f(u), c_f(u,v))$；
> - **重贴标签（Relabel）**：若活跃顶点 $u$ 无可推进出弧，置 $h(u)\leftarrow 1+\min_{(u,v)\in E_f} h(v)$。
>
> 则算法终止时 $f$ 必为最大流，总重贴标签次数 $O(n^2)$、饱和推进 $O(nm)$、非饱和推进一般为 $O(n^2 m)$；若每次优先选取高度最大的活跃顶点，非饱和推进降至 $O(n^2\sqrt{m})$，给出 $O(n^2\sqrt{m})$ 最大流算法。

**证明.** 直接验证合法高度不变式在每次 Push 与 Relabel 后恒保持。因每条剩余弧最多降低高度 $1$，而 $h(s)=n, h(t)=0$，故 $G_f$ 中永远不存在长为至多 $n-1$ 的 $s$-$t$ 路径；一旦再无活跃顶点，预流退化为可行流且 $G_f$ 无 $s$-$t$ 路，由定理 7.8 必为最大流。对任意活跃顶点 $v$，由超额流的来源可在 $G_f$ 中逆向找到从 $v$ 到 $s$ 的简单路径（长 $\le n-1$），故 $h(v)\le h(s)+n-1 = 2n-1$。每个顶点高度单调不减且 $<2n$，因此总重贴标签次数 $<2n^2$。同一弧两次饱和之间至少有一端点高度增加 $2$，故总饱和推进次数 $O(nm)$。取势能 $\Phi\coloneqq\sum_{v\text{ 活跃}} h(v)\ge 0$：每次重贴标签使 $\Phi$ 增幅之和 $<2n^2$；每次饱和推进至多新增一个高度 $<2n$ 的活跃点（总增量 $O(n^2 m)$）；每次非饱和推进耗尽 $u$ 的超额并至多激活低一层的 $v$，必使 $\Phi$ 严格减少至少 $1$，从而非饱和推进总数不超过 $O(n^2 m)$。 $\blacksquare$

## 7.3 二分图匹配（Hall/König）与一般图 Tutte–Berge / Edmonds 带花树

设 $G=(V,E)$ 为无向简单图，边子集 $M\subseteq E$ 称为**匹配**（matching），若其中任意两条边无公共端点；最大匹配基数记作 $\nu(G)$。顶点子集 $C\subseteq V$ 称为**点覆盖**（vertex cover），若每条边至少有一个端点落在 $C$ 中；最小点覆盖基数记作 $\tau(G)$。显然对任意图恒有 $\nu(G)\le \tau(G)$（每条匹配边至少消耗 $C$ 中一个顶点）。在二分图中，网络流整性定理使两者精确相等。

> [!IMPORTANT] 定理 7.17（König 极小极大定理与 Hall 婚配定理）
> 设 $G=(L\sqcup R, E)$ 为二分图。
>
> 1. **König 定理**：最大匹配数等于最小点覆盖数，即 $\nu(G)=\tau(G)$。
> 2. **Hall 定理与亏缺公式**：记 $N(U)\coloneqq\{r\in R : \exists u\in U,\ ur\in E\}$。$G$ 的最大匹配大小满足
>
> $$
> \nu(G) = |L| - \max_{U\subseteq L}\bigl(|U| - |N(U)|\bigr). \tag{7.7}
> $$
>
>   特别地，$G$ 存在覆盖全部左侧顶点的匹配（$\nu(G)=|L|$）当且仅当对一切子集 $U\subseteq L$ 均有 $|N(U)|\ge |U|$。

**证明.** (1) 构造流网络：添源 $s$、汇 $t$，连弧 $(s,u)$（$u\in L$）与 $(v,t)$（$v\in R$）容量均为 $1$，将每条原边 $uv\in E$ 定向为 $(u,v)$ 并赋容量 $+\infty$（取 $|L|+1$ 即可）。整数可行流与 $G$ 的匹配一一对应，由定理 7.8，最大流值等于 $\nu(G)$ 且等于最小 $s$-$t$ 割 $(S,T)$ 的容量 $c(S,T)$。因 $c(S,T)\le |L|<\infty$，必不存在任何原弧从 $S\cap L$ 指向 $T\cap R$，故每条边 $uv\in E$ 要么 $u\in T\cap L$、要么 $v\in S\cap R$。于是集合 $C\coloneqq(T\cap L)\cup(S\cap R)$ 是点覆盖，且其大小为

$$
|C| = |T\cap L| + |S\cap R| = c(S,T) = \nu(G).
$$

结合弱对偶 $\nu(G)\le\tau(G)\le |C|=\nu(G)$，立得 $\nu(G)=\tau(G)$。

(2) 对任意点覆盖 $C\subseteq L\cup R$，记 $U\coloneqq L\setminus C$。因为 $U$ 与 $R\setminus C$ 之间无边，必有 $N(U)\subseteq R\cap C$，从而 $|C| = (|L|-|U|) + |R\cap C| \ge |L| - (|U|-|N(U)|)$。反之，对任意 $U\subseteq L$，取 $C_U\coloneqq(L\setminus U)\cup N(U)$ 恰为点覆盖，大小为 $|L|-(|U|-|N(U)|)$。取最小值并应用 König 定理即得 $\nu(G)=\tau(G)=\min_{U\subseteq L}(|L|-|U|+|N(U)|)$，此即 (7.7)；取 $U=\emptyset$ 可见亏缺非负，故 $\nu(G)=|L|\iff \forall U\subseteq L,\ |N(U)|\ge |U|$。 $\blacksquare$

Hall 婚配定理的一个经典凸几何推论，是将二分图完美匹配直接刻画为双随机矩阵多面体的全部极点，构成了组合匹配与连续最优传输（卷十第 16 章）之间的桥梁。

> [!IMPORTANT] 定理 7.18（Birkhoff–von Neumann 双随机多面体定理）
> 称非负方阵 $X=(x_{ij})\in{\mathbb{R}}_{\ge 0}^{n\times n}$ 为**双随机矩阵**（doubly stochastic matrix），若其每行之和与每列之和皆为 $1$（即 $\sum_{j=1}^n x_{ij}=1$ 且 $\sum_{i=1}^n x_{ij}=1$），记全体 $n\times n$ 双随机矩阵构成的凸多面体（**Birkhoff 多面体**）为 $\mathcal{B}_n$。则：
>
> 1. 任意双随机矩阵 $X\in\mathcal{B}_n$ 都可表示为有限个置换矩阵 $P_\pi$（$\pi\in S_n$）的凸组合：$X=\sum_{k=1}^r \lambda_k P_{\pi_k}$（$\lambda_k>0,\ \sum_k \lambda_k=1$）；
> 2. $\mathcal{B}_n$ 的极点（顶点）集合恰好是全部 $n!$ 个置换矩阵。

**证明.** 对 $X\in\mathcal{B}_n$ 的非零元素个数 $\mathrm{nnz}(X)$ 作归纳。基础情形 $\mathrm{nnz}(X)=n$ 时，每行每列恰含一个 $1$，$X$ 本身即是置换矩阵。设 $\mathrm{nnz}(X)>n$，构造 $n\times n$ 二分图 $G_X=(L\sqcup R,E)$：连边 $(i,j)\in E$ 当且仅当 $x_{ij}>0$。对任意左部子集 $U\subseteq L$，利用每行和为 $1$、列元素非负及每列和为 $1$，有

$$
|U| = \sum_{i\in U}\sum_{j=1}^n x_{ij}
      = \sum_{i\in U}\sum_{j\in N(U)} x_{ij}
      \le \sum_{j\in N(U)}\sum_{i=1}^n x_{ij}
      = |N(U)|.
$$

由定理 7.17(2)（Hall 定理），$G_X$ 必存在完美匹配 $\pi\in S_n$（对应置换矩阵 $P_\pi$），使得对一切 $i\in[n]$ 均有 $x_{i,\pi(i)}>0$。令 $\alpha\coloneqq\min_{1\le i\le n} x_{i,\pi(i)}$。因为 $\mathrm{nnz}(X)>n$，必有 $0<\alpha<1$。于是矩阵

$$
X' \coloneqq \frac{X - \alpha P_\pi}{1-\alpha}
$$

仍是非负矩阵，每行每列之和均为 $\frac{1-\alpha}{1-\alpha}=1$（即 $X'\in\mathcal{B}_n$），且至少在取得最小值 $\alpha$ 的位置 $(i^*,\pi(i^*))$ 处变为零，故 $\mathrm{nnz}(X')\le\mathrm{nnz}(X)-1$。由归纳假设，$X'$ 是置换矩阵的凸组合，从而 $X=\alpha P_\pi+(1-\alpha)X'$ 亦是置换矩阵的凸组合（且因 $\mathcal{B}_n$ 仿射维数为 $(n-1)^2$，由 Carathéodory 定理至多需要 $n^2-2n+2$ 个置换矩阵）。最后，任意置换矩阵仅取 $0,1$ 端点，不能写成其余双随机矩阵的非平凡凸组合，故全部极点恰为 $n!$ 个置换矩阵。 $\blacksquare$

一旦离开二分图，König 定理立即失效：三角形 $K_3$ 仅有 $\nu(K_3)=1$，却需要 $\tau(K_3)=2$ 个顶点才能覆盖全部边（分数匹配松弛在每条边取 $1/2$ 给出不紧的上界 $3/2$）。一般图最大匹配的精确极小极大对偶，由奇数阶连通分量的奇偶障碍刻画。

> [!IMPORTANT] 定理 7.19（Tutte–Berge 匹配对偶公式）
> 对任意无向简单图 $G=(V,E)$，记 $o(H)$ 为图 $H$ 中含奇数个顶点的连通分量个数。则
>
> $$
> \nu(G) = \min_{U\subseteq V} \frac{|V| + |U| - o(G-U)}{2}. \tag{7.8}
> $$
>
> 特别地，$G$ 存在完美匹配（$\nu(G)=|V|/2$）当且仅当对一切 $U\subseteq V$ 均有 $o(G-U)\le |U|$（Tutte $1$-因子定理）。

**证明.** **上界（$\le$）**：对任意 $U\subseteq V$ 与任意匹配 $M$，在 $G-U$ 的每个奇数阶连通分量 $K$ 中，至少有 $1$ 个顶点无法在 $K$ 内部配对，因而要么未被 $M$ 覆盖、要么通过 $M$ 与 $U$ 中某个顶点相连。由于 $U$ 至多匹配 $|U|$ 个奇分量，至少有 $o(G-U)-|U|$ 个顶点未被 $M$ 覆盖，即 $|V|-2|M|\ge o(G-U)-|U|$，整理得 $|M|\le \frac{1}{2}(|V|+|U|-o(G-U))$。

**下界（$\ge$，对 $|V|$ 归纳）**：当 $V=\emptyset$ 时平凡成立。若 $G$ 不连通，对各连通分量分别用归纳假设并相加即得。下设 $G$ 连通，分两种情形：

- **情形一**：存在顶点 $v\in V$ 被 $G$ 的*每一个*最大匹配所覆盖。则 $\nu(G-v)=\nu(G)-1$。由归纳假设，存在 $U'\subseteq V\setminus\{v\}$ 使 $\nu(G-v)=\frac{1}{2}\bigl(|V|-1+|U'|-o(G-v-U')\bigr)$。令 $U\coloneqq U'\cup\{v\}$，则

$$
\nu(G) = \nu(G-v)+1 = \frac{|V|+|U|-o(G-U)}{2}.
$$
- **情形二**：不存在被所有最大匹配共同覆盖的顶点（特别地 $\nu(G)<|V|/2$）。我们断言必有 $\nu(G)=\frac{|V|-1}{2}$——此时 $G$ 必有奇数个顶点，$o(G)=1$，取 $U=\emptyset$ 即达等号。用反证法：设每个最大匹配均漏掉至少 $2$ 个顶点。在所有最大匹配 $M$ 及相异漏点对 $(u,v)$ 中，选定使图距离 $\operatorname{dist}_G(u,v)$ 最小的一组 $(M,u,v)$。若 $\operatorname{dist}_G(u,v)=1$，则 $uv\in E$，可将 $M$ 增广为 $M\cup\{uv\}$，矛盾。故 $\operatorname{dist}_G(u,v)\ge 2$，在一条最短 $u$-$v$ 路径上任取一个内部顶点 $t$（满足 $\operatorname{dist}_G(u,t)<\operatorname{dist}_G(u,v)$ 且 $\operatorname{dist}_G(t,v)<\operatorname{dist}_G(u,v)$）。由情形二假设，存在漏掉 $t$ 的最大匹配 $N$；在所有漏掉 $t$ 的最大匹配中，取使交集 $|M\cap N|$ 最大的一个。由 $\operatorname{dist}_G(u,v)$ 的极小性，$N$ 必同时覆盖 $u$ 与 $v$。因 $|M|=|N|$ 且 $N$ 覆盖了至少 $2$ 个被 $M$ 漏掉的顶点（$u,v$），故 $M$ 也必覆盖至少 $2$ 个被 $N$ 漏掉的顶点，其中至少有 $1$ 个顶点 $x\neq t$。设 $e=xy\in M$。此时 $y$ 必被某条边 $f\in N$ 覆盖（否则 $N\cup\{e\}$ 是比 $N$ 更大的匹配，矛盾），从而 $y\neq t$ 且 $f\notin M$。令 $N'\coloneqq(N\setminus\{f\})\cup\{e\}$，则 $N'$ 仍是漏掉 $t$ 的最大匹配，却满足 $|M\cap N'|=|M\cap N|+1$，与 $N$ 的选取矛盾。 $\blacksquare$

> [!IMPORTANT] 引理 7.20（Berge 交替增广路准则）
> 图 $G=(V,E)$ 的匹配 $M$ 是最大匹配，当且仅当 $G$ 中不存在以两个相异未覆盖顶点（漏点）为端点的**$M$-交替增广路**（路径上边交替属于 $E\setminus M$ 与 $M$）。

**证明.** 若存在 $M$-增广路 $P$，取对称差 $M\triangle E(P)$ 仍是合法匹配且基数增 $1$，故 $M$ 非最大。反之，若 $M$ 非最大，任取匹配 $M'$ 满足 $|M'|>|M|$，考察对称差子图 $H\coloneqq(V, M\triangle M')$。$H$ 中每个顶点至多关联 $M$ 与 $M'$ 各一条边，故最大度不超过 $2$，从而 $H$ 的每个连通分量必为偶长交替圈或交替路径。每条偶圈含相同条数的 $M$-边与 $M'$-边；因 $|M'|>|M|$，必存在至少一条路径分量所含 $M'$-边比 $M$-边多 $1$ 条，其两端点均被 $M$ 漏掉，恰为一条 $M$-增广路。 $\blacksquare$

由引理 7.20，寻找最大匹配归结为从漏点集 $W$ 生长**$M$-交替森林**（偶层点沿未匹配边探出、奇层点沿匹配边推进）。但在一般图中，若同一棵交替树的两个偶层点间出现未匹配边，便闭合为一个奇圈——直接标为“已访问”会漏掉反向穿圈的增广路。Edmonds 的洞见是将其收缩为单个超顶点。

> [!IMPORTANT] 定理 7.21（Edmonds 带花树收缩定理）
> 设 $M$ 为图 $G$ 的匹配，奇圈 $C=(v_0,v_1,\dots,v_{2k},v_{2k+1}=v_0)$ 称为**$M$-花朵**（blossom），若 $v_0$ 未被 $M$ 覆盖（或由一条仅在 $v_0$ 与 $C$ 相交的偶长 $M$-交替花茎连至某漏点；沿花茎翻转在原图和收缩图中均不改变匹配大小 故可归约至 $v_0$ 为漏点），且 $C$ 恰含 $k$ 条匹配边 $v_1v_2,v_3v_4,\dots,v_{2k-1}v_{2k}$。将 $C$ 收缩为单个顶点 $c$ 得商图 $G/C$ 与匹配 $M/C\coloneqq M\setminus E(C)$。则 $M$ 在 $G$ 中最大当且仅当 $M/C$ 在 $G/C$ 中最大（等价地，$G$ 存在 $M$-增广路当且仅当 $G/C$ 存在 $(M/C)$-增广路）。

**证明.** （$\Rightarrow$，投射增广路）设 $P$ 是 $G$ 中的一条 $M$-增广路。因其两端为两个相异漏点，反转方向（如必要）可令 $P$ 的起点 $w\neq v_0$。若 $P$ 不经过 $C$，则 $P$ 直接是 $G/C$ 中的 $(M/C)$-增广路。若 $P$ 碰到 $C$，截取 $P$ 从 $w$ 出发首次抵达 $C$ 的前缀 $Q$（终点为 $v_i\in C$）。因为 $P$ 沿 $Q$ 从外部进入 $C$，且 $C$ 内除 $v_0$ 外的顶点皆已在 $C$ 内配对、$v_0$ 本身未匹配，故 $Q$ 的末边必为未匹配边。将末点 $v_i$ 替换为缩点 $c$（在 $M/C$ 中 $c$ 为漏点），即得 $G/C$ 中从 $w$ 到 $c$ 的 $(M/C)$-增广路。

（$\Leftarrow$，提升增广路）设 $P'$ 是 $G/C$ 中的 $(M/C)$-增广路。若 $P'$ 不经过 $c$，则其本身即是 $G$ 中的 $M$-增广路。若 $P'$ 经过 $c$，因 $c$ 在 $M/C$ 中未匹配，$c$ 必为 $P'$ 的一个端点（不妨设为终点）。把 $P'$ 末尾进入 $c$ 的未匹配边还原为 $G$ 中连向某顶点 $v_i\in C$ 的未匹配边，得前缀路 $Q$：

- 若 $i=0$，则 $Q$ 已抵达漏点 $v_0$，直接成为 $G$ 的 $M$-增广路；
- 若 $i$ 为奇数，沿顺向弧 $v_i\to v_{i+1}\to\dots\to v_{2k}\to v_0$ 延伸（首边 $v_iv_{i+1}\in M$，末边 $v_{2k}v_0\notin M$）；
- 若 $i\ge 2$ 为偶数，沿逆向弧 $v_i\to v_{i-1}\to\dots\to v_1\to v_0$ 延伸（首边 $v_iv_{i-1}\in M$，末边 $v_1v_0\notin M$）。

由于奇圈从 $v_i$ 到 $v_0$ 的两条弧长度奇偶相反，恰有一条以匹配边起首并保持简单交替，由此提升出 $G$ 中完整的 $M$-增广路。 $\blacksquare$

在每一轮寻找增广路的过程中，每次收缩一朵花至少使顶点数减少 $2$，故单轮至多收缩 $O(V)$ 次。若每次收缩后显式重构商图并重启搜索，则单轮寻路耗时 $O(VE)$，乘以至多 $V/2$ 轮增广即得 $O(V^2 E)$ 的基础多项式时间界；进一步在单轮搜索中动态维护花基指针而不重启遍历，每次收缩仅需 $O(V)$ 时间更新花基且每条边至多扫描常数次，便可将单轮寻路降至 $O(V^2)$，从而得到 Edmonds 带花树算法在一般图上 $O(V^3)$ 求最大匹配的经典实现，而结合多路最短增广的 Micali–Vazirani 算法更可将其优化至 $O(E\sqrt{V})$。

#### 例 7.22（三叶星 Tutte–Berge 亏缺与五元花朵收缩实例）

1. **三叶星 $K_{1,3}$ 的 Tutte–Berge 对偶**：记中心顶点为 $u_0$，三片叶为 $v_1,v_2,v_3$。取 $U=\{u_0\}$，删去 $U$ 后余下 $3$ 个孤立奇分量，故 $o(G-U)=3$，定理 7.19 给出上界 $\frac{4+1-3}{2}=1$，与任意单边匹配 $\nu(K_{1,3})=1$ 吻合；而孤立奇圈 $C_5$ 须取 $U=\emptyset$，得 $o(C_5)=1$ 与 $\nu(C_5)=\frac{5+0-1}{2}=2$。
2. **五元奇圈花朵与交替提升**：考虑 $6$ 顶点图 $G$：五圈 $C=(v_0,v_1,v_2,v_3,v_4,v_0)$ 并在 $v_1$ 外挂一条边 $v_1 w$。设当前匹配为 $M=\{v_1v_2, v_3v_4\}$，漏点为 $v_0, w$。若从 $v_0$ 做朴素 BFS 交替标记：$v_0$ 标偶，$v_1,v_4$ 标奇，再沿匹配边标 $v_2,v_3$ 为偶；若将 $v_1$ 锁定为奇点，便不会从它沿未匹配边探到 $w$。按定理 7.21，当发现偶点 $v_2,v_3$ 由未匹配边相连时，将花朵 $C$ 缩为漏点 $c$，商图 $G/C$ 中单边 $cw$ 即是 $(M/C)$-增广路；还原进圈点 $v_1$（下标 $i=1$ 为奇数），沿顺向弧展开，立得完整 $M$-增广路 $w-v_1-v_2-v_3-v_4-v_0$（翻转后得完美匹配 $\{wv_1,v_2v_3,v_4v_0\}$）。

> [!WARNING] 网络流与匹配中的两类关键陷阱
> 1. **遗漏剩余反向弧或单轮阻塞流误作最大流**：仅沿正向弧增广会如章首例子般停滞于非最大的局部极大流；另一方面，在 Dinic 单轮分层图 $L_f$ 中若追求“分层最大流”而非阻塞流，既不降低渐近轮数，也无法绕开跨轮反向回退弧的必要性。
> 2. **在一般图上套用二分图 BFS 交替标记**：在含奇圈的一般图里，若简单以偶/奇层单色标记顶点而不收缩花朵，同一顶点可能按一条路径为奇点、按绕奇圈的另一路径为偶点，过早剪枝将导致漏掉合法的 $M$-增广路。

## 7.4 算法实现：Rust Dinic 最大流、最小割证书与 König 匹配对偶

本节以零外部依赖的 Rust 2021 实现完整的 Dinic 最大流算法（含 BFS 分层图与当前弧指针 DFS）、基于最终剩余图可达集的最小割证书提取器，以及二分图最大匹配与 König 最小点覆盖/Hall 亏缺双对偶核验器，在两张典型网络上交叉检验定理 7.8、定理 7.14 与定理 7.17。

### Rust Dinic 最大流、最小割证书与 König/Hall 对偶核验

```rust
use std::collections::VecDeque;

#[derive(Clone)]
struct Edge { to: usize, rev: usize, cap: i64 }

struct Dinic {
    g: Vec<Vec<Edge>>,
    lvl: Vec<i32>,
    cur: Vec<usize>,
}

impl Dinic {
    fn new(n: usize) -> Self {
        Self {
            g: vec![vec![]; n],
            lvl: vec![0; n],
            cur: vec![0; n],
        }
    }
    fn add_edge(&mut self, u: usize, v: usize, cap: i64) {
        let (ru, rv) = (self.g[v].len(), self.g[u].len());
        self.g[u].push(Edge { to: v, rev: ru, cap });
        self.g[v].push(Edge { to: u, rev: rv, cap: 0 });
    }
    fn bfs(&mut self, s: usize, t: usize) -> bool {
        self.lvl.fill(-1);
        let mut q = VecDeque::new();
        self.lvl[s] = 0;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            for e in &self.g[u] {
                if e.cap > 0 && self.lvl[e.to] < 0 {
                    self.lvl[e.to] = self.lvl[u] + 1;
                    q.push_back(e.to);
                }
            }
        }
        self.lvl[t] >= 0
    }
    fn dfs(&mut self, u: usize, t: usize, lim: i64) -> i64 {
        if u == t || lim == 0 { return lim; }
        while self.cur[u] < self.g[u].len() {
            let i = self.cur[u];
            let (v, cap, rev) = {
                let e = &self.g[u][i];
                (e.to, e.cap, e.rev)
            };
            if cap > 0 && self.lvl[v] == self.lvl[u] + 1 {
                let tr = self.dfs(v, t, lim.min(cap));
                if tr > 0 {
                    self.g[u][i].cap -= tr;
                    self.g[v][rev].cap += tr;
                    return tr;
                }
            }
            self.cur[u] += 1;
        }
        0
    }
    fn max_flow(&mut self, s: usize, t: usize)
        -> (i64, usize)
    {
        let (mut flow, mut phases) = (0i64, 0usize);
        while self.bfs(s, t) {
            phases += 1;
            self.cur.fill(0);
            loop {
                let p = self.dfs(s, t, i64::MAX / 4);
                if p == 0 { break; }
                flow += p;
            }
        }
        (flow, phases)
    }
    // 最终剩余图从 s 的可达集即为最小割 S 侧
    fn reachable(&self, s: usize) -> Vec<bool> {
        let mut vis = vec![false; self.g.len()];
        let mut q = VecDeque::new();
        vis[s] = true;
        q.push_back(s);
        while let Some(u) = q.pop_front() {
            for e in &self.g[u] {
                if e.cap > 0 && !vis[e.to] {
                    vis[e.to] = true;
                    q.push_back(e.to);
                }
            }
        }
        vis
    }
}

fn main() {
    // 1. 6-顶点有向容量网络: Dinic 最大流与最小割强对偶核验
    let mut net = Dinic::new(6);
    let arcs = [
        (0,1,16), (0,2,13), (1,2,10), (2,1,4), (1,3,12),
        (3,2,9),  (2,4,14), (4,3,7),  (3,5,20), (4,5,4),
    ];
    for &(u, v, c) in &arcs { net.add_edge(u, v, c); }
    let (mf, ph) = net.max_flow(0, 5);
    let s_side = net.reachable(0);
    let cut_cap: i64 = arcs.iter()
        .filter(|&&(u, v, _)| s_side[u] && !s_side[v])
        .map(|&(_, _, c)| c).sum();
    assert_eq!(mf, cut_cap);
    let s_nodes: Vec<usize> = (0..6)
        .filter(|&u| s_side[u]).collect();
    println!("Net: max_flow={}, cut={}, phases={}, S={:?}",
             mf, cut_cap, ph, s_nodes);

    // 2. 6x6 非对称二分图 (含 Hall 亏缺 1): 匹配 + Konig 点覆盖
    let (nl, nr) = (6usize, 6usize);
    let (s, t) = (0usize, nl + nr + 1);
    let mut bp = Dinic::new(nl + nr + 2);
    // 左点 0,1,2 仅连右点 0,1 (|U|=3 > |N(U)|=2, 亏缺=1)
    let edges = [
        (0,0), (0,1), (1,0), (1,1), (2,0), (2,1),
        (3,1), (3,2), (3,3), (4,3), (4,4), (5,4), (5,5),
    ];
    for u in 0..nl { bp.add_edge(s, 1 + u, 1); }
    for v in 0..nr { bp.add_edge(1 + nl + v, t, 1); }
    for &(u, v) in &edges {
        bp.add_edge(1 + u, 1 + nl + v, 100);
    }

    let (nu, bph) = bp.max_flow(s, t);
    let reach = bp.reachable(s);
    // Konig 最小点覆盖: 左部不可达点并右部可达点
    let cov_l: Vec<usize> = (0..nl)
        .filter(|&u| !reach[1 + u]).collect();
    let cov_r: Vec<usize> = (0..nr)
        .filter(|&v| reach[1 + nl + v]).collect();
    assert_eq!(cov_l.len() + cov_r.len(), nu as usize);
    for &(u, v) in &edges {
        assert!(cov_l.contains(&u) || cov_r.contains(&v));
    }
    // Hall 亏缺见证子集 U: 左部可达点集
    let hall_u: Vec<usize> = (0..nl)
        .filter(|&u| reach[1 + u]).collect();
    let mut hall_nu: Vec<usize> = edges.iter()
        .filter(|&&(u, _)| hall_u.contains(&u))
        .map(|&(_, v)| v).collect();
    hall_nu.sort_unstable();
    hall_nu.dedup();
    let defic = hall_u.len() - hall_nu.len();
    assert_eq!(defic, nl - nu as usize);
    println!("Bip: nu={}, cover={}, phases={}",
             nu, cov_l.len() + cov_r.len(), bph);
    println!("Konig L={:?}, R={:?}", cov_l, cov_r);
    println!("Hall witness U={:?}, N(U)={:?}",
             hall_u, hall_nu);
}
```

**实际运行输出与解读**：

```text
Net: max_flow=23, cut=23, phases=2, S=[0, 1, 2, 4]
Bip: nu=5, cover=5, phases=1
Konig L=[3, 4, 5], R=[0, 1]
Hall witness U=[0, 1, 2], N(U)=[0, 1]
```

两项实验均与本章对偶定理完全一致：第一张 $6$-顶点有向网络仅用 $2$ 轮 Dinic 分层阻塞流即达最大流 $23$，剩余图可达集 $S=\{0,1,2,4\}$ 切出弧 $(1,3),(4,3),(4,5)$，容量和 $12+7+4=23$ 验证了最大流最小割定理；第二张 $6\times 6$ 二分图在单轮分层内求得最大匹配 $\nu=5$，由剩余可达集自动读出大小为 $5$ 的 König 最小点覆盖 $L_{\mathrm{cov}}\cup R_{\mathrm{cov}}=\{3,4,5\}\cup\{0,1\}$（程序逐边验证覆盖全部 $13$ 条边），并同步导出 Hall 亏缺见证子集 $U=\{0,1,2\}$ 与 $N(U)=\{0,1\}$（满足 $|U|-|N(U)|=3-2=1=6-\nu$）。

> [!NOTE] 多维视角与跨卷贯通：从强对偶、偏序链覆盖到拟阵交与近似算法
> 本章的势能、网络流与匹配对偶构成了组合优化与算法设计的核心中枢：
>
> 1. **组合与线性规划接口**：第 1 章的 Dilworth 偏序集最小链覆盖定理等价于可比二分图上的 König 定理（定理 7.17）；而最大流最小割、最短路势能以及一般图匹配多面体（含奇集割约束 $|M\cap E(U)|\le\frac{|U|-1}{2}$）则是卷十第 11 章线性规划强对偶在全幺模与全对偶整数（TDI）系统上的典范实现。
> 2. **拟阵与更高阶算法接口**：二分图匹配是两个划分拟阵的公共独立集，第 8 章将把交替增广路与 König 极小极大推广至一般拟阵交与近似算法（原始-对偶法），而第 6 章的 Laplacian 线性系统求解器更催生了基于内点法与电气流的近线性时间最大流算法。
> 3. **复杂度接口**：虽然单商品最大流与一般图最大匹配均属 $\mathsf{P}$，但多商品整数流与 $3$-维匹配（3DM）则属于第 11 章的经典 $\mathsf{NP}$-完全问题，清晰划出了多项式可解对偶与计算难解性之间的边界。

## 本章习题

1. **7.1** **[基础]**  设 $G=(V,E,w)$ 为带权有向图，$h:V\to{\mathbb{R}}$ 为任意顶点势函数。证明重权 $\widetilde{w}(u,v)=w(u,v)+h(u)-h(v)$ 严格保持一切有向环的权值不变，且两顶点间任意有向路的重权与原权之差仅依赖于起终点。
2. **7.2** **[基础]**  在 $4$ 个顶点串联链 $s\xrightarrow{3} a\xrightarrow{5} b\xrightarrow{2} t$ 中，若再添一条由 $b$ 指向 $a$ 容量为 $4$ 的反向弧与一条 $s\xrightarrow{4} b$ 的跨接弧，求最大流值与最小 $s$-$t$ 割，并验证引理 7.7 的等号条件。
3. **7.3** **[进阶]**  设 $G=(L\sqcup R, E)$ 为 $d$-正则二分图（$d\ge 1$，每个顶点度均为 $d$）。利用 Hall 婚配定理证明 $|L|=|R|$ 且 $G$ 必存在完美匹配；进而证明 $G$ 的边集可分解为 $d$ 个两两不相交的完美匹配。
4. **7.4** **[进阶]**  证明 Edmonds–Karp 最短增广路算法中，任意一条固定弧 $(u,v)$ 成为增广路瓶颈弧的总次数至多为 $|V|/2$，由此严格推导出 $O(VE)$ 增广轮数与 $O(VE^2)$ 总时间界。
5. **7.5** **[挑战]**  利用 Tutte–Berge 公式（定理 7.19）证明 **Petersen $1$-因子定理**：任意无桥的 $3$-正则无向简单图 $G$ 必存在完美匹配。（提示：对任意 $U\subseteq V$，统计连接 $U$ 与 $G-U$ 的各奇分量之间的边数，并利用奇分量中顶点数与度数奇偶性证明每个奇分量至少向 $U$ 发出 $3$ 条边。）
6. **7.6** **[编程]**  编写自包含 Rust 2021 程序，实现 Bellman–Ford 势能计算、Johnson 重权与二叉堆 Dijkstra 全源最短路算法：在含负权边（但无负环）的 $5$-顶点有向图上核验全部重权边非负，并与 Floyd–Warshall 算法逐对交叉核验 $5\times 5$ 距离矩阵；随后添入一条制造负权环的新边，验证算法准确检测到负环。
