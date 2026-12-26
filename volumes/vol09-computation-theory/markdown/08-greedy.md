# 第 8 章 拟阵、次模优化、近似算法与在线竞争

> [!TIP] 何时局部贪心足够，何时必须松弛与对偶？
> 在组合优化中，贪心策略总是按某种局部收益指标逐步扩充可行解，但它的表现呈现剧烈分化：
>
> 1. **精确结构（拟阵与拟阵交）**：求无向图的最大权生成森林时，Kruskal 算法只需将边按权降序一次扫描即可得到全局最优解；若叠加颜色互异约束求“彩虹生成树”，单步贪心就会陷入局部最优而无法改进，但借由交换有向图上的最短增广路仍可在多项式时间内求得精确最优解及对偶极小截证书。
> 2. **边际递减（次模优化）**：选址覆盖问题中，两个站点各自覆盖 $10$ 户，若覆盖高度重合，建完第一站后第二站的边际贡献显著下降。这类集合函数不再具备线性可加性，但只要满足边际递减（次模性），一方面其连续化延拓恰为凸函数（从而极小化可多项式求解），另一方面在非负单调且有基数约束时，贪心算法能保证至少 $1-1/e$ 倍的最优值。
> 3. **困难与未知（松弛舍入与在线竞争）**：面对 $\mathsf{NP}$-难的顶点覆盖与最大割问题，线性规划原始-对偶与半正定规划随机超平面舍入将离散组合目标嵌入连续几何空间，给出可证明的常数近似比；当输入随时间逐项到达且未来未知时，则须以离线最优解为标尺，通过势能法与随机化对抗最坏序列。
>
> 本章以拟阵、次模函数、松弛舍入与在线竞争四条主线，建立组合优化中精确算法、近似界与竞争比的统一分析框架。

## 8.1 拟阵公理、Rado–Edmonds 贪心定理与拟阵交极小极大定理

图论中的无圈边集（森林）与线性代数中的线性无关向量组共享同一套抽象独立性公理，这一抽象对象称为拟阵。

> [!NOTE] 定义 8.1（拟阵、秩函数与两类典型实例）
> 设 $E$ 为有限基集，$\mathcal{I}\subseteq 2^E$ 为非空子集族。称二元组 $M=(E,\mathcal{I})$ 为**拟阵**（matroid），若满足：
>
> 1. **遗传性（向下封闭）**：若 $J\in\mathcal{I}$ 且 $I\subseteq J$，则 $I\in\mathcal{I}$；
> 2. **增广公理**：若 $I,J\in\mathcal{I}$ 且 $|I|<|J|$，则存在 $e\in J\setminus I$ 使得 $I\cup\{e\}\in\mathcal{I}$。
>
> $\mathcal{I}$ 中的成员称为**独立集**，其余子集称为相关集；极大独立集称为**基**（basis），极小相关集称为**圈**（circuit）。定义 $M$ 的**秩函数** $r_M:2^E\to{\mathbb{Z}}_{\ge 0}$ 为
>
> $$
> r_M(A) \coloneqq \max\{\,|I| : I\subseteq A,\ I\in\mathcal{I}\,\},
>   \qquad A\subseteq E,
> $$
>
> 并定义集合 $A$ 的**闭包**（张成）为 $\mathrm{cl}_M(A)\coloneqq\{e\in E : r_M(A\cup\{e\})=r_M(A)\}$。
> 三类核心实例依次为：
>
> - **线性拟阵**：取域 $\mathbb{F}$ 上向量空间中的有限向量组 $E$，$\mathcal{I}$ 为线性无关子集族；
> - **图拟阵** $M(G)$：取无向图 $G=(V,E)$ 的边集为基集，$\mathcal{I}$ 为不含圈的森林边集，其秩 $r(A)=|V|-c(V,A)$（$c(V,A)$ 为生成子图 $(V,A)$ 的连通分量数）；
> - **划分拟阵**（partition matroid）：将 $E$ 划分为两两不交的块 $E_1\sqcup\dots\sqcup E_q$ 并赋予容量 $k_1,\dots,k_q\in{\mathbb{Z}}_{\ge 0}$，令 $\mathcal{I}=\{I\subseteq E : |I\cap E_j|\le k_j,\ \forall j\}$，其秩为 $r(A)=\sum_{j=1}^q \min(|A\cap E_j|,k_j)$。

由增广公理立知，若 $I\in\mathcal{I}$ 且 $e\notin I$ 使 $I\cup\{e\}\notin\mathcal{I}$，则 $I\cup\{e\}$ 必包含唯一的圈 $C_M(I,e)$（称为 $e$ 关于 $I$ 的**基本圈**）：若存在两个不同圈 $C_1,C_2\subseteq I\cup\{e\}$，必均有 $e\in C_1\cap C_2$；取 $x\in C_1\setminus C_2$，则 $I\cup\{e\}\setminus\{x\}$ 仍含 $C_2$ 从而相关，而对独立集 $C_1\setminus\{x\}$ 反复增广至 $I$ 的大小会导出矛盾。秩函数更具有关键的次模结构。

> [!IMPORTANT] 命题 8.2（拟阵基的等基数性与秩函数次模性）
> 设 $M=(E,\mathcal{I})$ 为拟阵。则：
>
> 1. 对任意子集 $A\subseteq E$，包含于 $A$ 的所有极大独立集具有相同基数 $r_M(A)$；特别地，$M$ 的所有基等大。
> 2. 秩函数 $r_M$ 满足归一性 $r_M(\emptyset)=0$、单调有界性 $r_M(A)\le r_M(A\cup\{e\})\le r_M(A)+1$，以及次模不等式：对任意 $A,B\subseteq E$，
>
> $$
> r_M(A\cup B) + r_M(A\cap B) \le r_M(A) + r_M(B). \tag{8.1}
> $$

**证明.** (1) 若 $I_1,I_2\subseteq A$ 均为 $A$ 中极大独立集且 $|I_1|<|I_2|$，由增广公理存在 $e\in I_2\setminus I_1\subseteq A$ 使 $I_1\cup\{e\}\in\mathcal{I}$，与 $I_1$ 在 $A$ 中的极大性矛盾。

(2) 归一性与单调性显然；若 $I\subseteq A\cup\{e\}$ 独立，则 $I\setminus\{e\}\subseteq A$ 独立，故 $|I|\le r_M(A)+1$。为证 (8.1)，先取 $A\cap B$ 的一个极大独立集 $I_0$（故 $|I_0|=r_M(A\cap B)$）。因 $I_0\subseteq A$，将 $I_0$ 反复增广为 $A$ 的极大独立集 $I_A\supseteq I_0$，于是 $|I_A|=r_M(A)$。再将 $I_A$ 反复增广为 $A\cup B$ 的极大独立集 $I_{AB}\supseteq I_A$，于是 $|I_{AB}|=r_M(A\cup B)$。考察 $I_{AB}\cap B$：作为 $I_{AB}$ 的子集它属于 $\mathcal{I}$ 且含于 $B$，故 $|I_{AB}\cap B|\le r_M(B)$。注意到 $I_{AB}\setminus I_A\subseteq (A\cup B)\setminus A = B\setminus A$ 且 $I_0\subseteq I_A\cap B$，两块无交地落入 $I_{AB}\cap B$ 中，因此

$$
r_M(A\cup B) - r_M(A)
  = |I_{AB}\setminus I_A|
  \le |(I_{AB}\cap B)\setminus I_0|
  = |I_{AB}\cap B| - |I_0|
  \le r_M(B) - r_M(A\cap B).
$$

移项即得 (8.1)。 $\blacksquare$

给定含遗传性的非空独立系统 $(E,\mathcal{I})$ 与非负权函数 $w:E\to{\mathbb{R}}_{\ge 0}$，**最大权贪心算法**将 $E$ 按权降序排为 $w(e_1)\ge w(e_2)\ge\dots\ge w(e_m)\ge 0$，置 $I_g\leftarrow\emptyset$，依次对 $j=1,\dots,m$ 检验：若 $I_g\cup\{e_j\}\in\mathcal{I}$ 则置 $I_g\leftarrow I_g\cup\{e_j\}$。下面的经典定理揭示：拟阵恰是使贪心算法对一切非负权函数均精确最优的唯一组合结构。

> [!IMPORTANT] 定理 8.3（Rado–Edmonds 贪心定理）
> 设 $(E,\mathcal{I})$ 为非空遗传集族（即 $\emptyset\in\mathcal{I}$ 且向下封闭）。则对任意权函数 $w:E\to{\mathbb{R}}_{\ge 0}$，最大权贪心算法均输出最大权独立集，当且仅当 $(E,\mathcal{I})$ 是拟阵。

**证明.** **充分性（$\Leftarrow$）**：设 $M=(E,\mathcal{I})$ 为拟阵。记前缀集 $E_j\coloneqq\{e_1,\dots,e_j\}$（$1\le j\le m$）并约定 $w(e_{m+1})\coloneqq0$。对任意集合 $A\subseteq E$，用 Abel 分部求和改写其总权：

$$
w(A) = \sum_{j=1}^{m} w(e_j)\,\mathbf{1}_{e_j\in A}
       = \sum_{j=1}^{m} \bigl(w(e_j)-w(e_{j+1})\bigr)\,|A\cap E_j|.
$$

考察贪心算法的输出 $I_g$。对每个前缀 $E_j$，算法在第 $1,\dots,j$ 步逐一尝试了 $E_j$ 的全部元素，凡未入选者皆与当时已选子集（含于 $I_g\cap E_j$）构成相关集；故 $I_g\cap E_j$ 是 $E_j$ 中的极大独立集。由命题 8.2(1)，对任意独立集 $A\in\mathcal{I}$ 均有 $|I_g\cap E_j| = r_M(E_j) \ge |A\cap E_j|$。因各差分系数 $w(e_j)-w(e_{j+1})\ge 0$，逐项加权求和立得 $w(I_g)\ge w(A)$。

**必要性（$\Rightarrow$）**：反设 $(E,\mathcal{I})$ 违背增广公理，即存在 $I,J\in\mathcal{I}$ 满足 $|I|<|J|$，但对一切 $z\in J\setminus I$ 均有 $I\cup\{z\}\notin\mathcal{I}$。记 $k\coloneqq|I|\ge 0$，构造非负权函数

$$
w(e) \coloneqq \begin{cases}
    k+2, & e\in I, \\
    k+1, & e\in J\setminus I, \\
    0,   & e\in E\setminus (I\cup J).
  \end{cases}
$$

由于 $I\in\mathcal{I}$ 且 $I$ 中所有元素权重严格最大，贪心算法的前 $k$ 步必将 $I$ 全部收入。随后扫描 $J\setminus I$ 中每个权为 $k+1$ 的元素 $z$ 时，因 $I\cup\{z\}\notin\mathcal{I}$ 皆被拒绝；余下元素权全为 $0$。因此贪心输出的总权恰为 $w(I)=k(k+2)$。然而 $J\in\mathcal{I}$ 的总权满足

$$
w(J) \ge |J|(k+1) \ge (k+1)^2 = k^2+2k+1 > k(k+2) = w(I),
$$

与贪心算法对一切非负权皆最优的假设矛盾。故 $(E,\mathcal{I})$ 必为拟阵。 $\blacksquare$

#### 例 8.4（非拟阵系统的贪心失效与匹配交集）

在四点三边路径图 $P_4$（边依次为 $e_1,e_2,e_3$）上，令 $\mathcal{I}$ 为全体匹配（无公共端点的边集）。虽然 $\mathcal{I}$ 满足遗传性，但 $I=\{e_2\}$ 与 $J=\{e_1,e_3\}$ 均属 $\mathcal{I}$ 且 $|I|<|J|$，却无法从 $J\setminus I$ 向 $I$ 增广任何边。按定理 8.3 必要性构造赋权 $w(e_2)=3$、$w(e_1)=w(e_3)=2$（对应 $k=1$），贪心选出 $\{e_2\}$ 得权 $3$，严格劣于最优匹配 $\{e_1,e_3\}$ 的总权 $4$。值得注意的是，二分图匹配恰好是两个划分拟阵（按左端点与右端点各限度 $\le 1$）的交集 $\mathcal{I}_1\cap\mathcal{I}_2$。一般地，两个拟阵的交集不再是拟阵，却依然拥有简洁的极小极大对偶与多项式时间增广路算法。

为证明拟阵交定理，我们需要一个关于交换二部图唯一完美匹配的关键结构引理。对拟阵 $M=(E,\mathcal{I})$ 与独立集 $I\in\mathcal{I}$，定义**交换二部图** $B_M(I)$：左部为 $I$，右部为 $E\setminus I$，连无向边 $(y,x)$ 当且仅当 $(I\setminus\{y\})\cup\{x\}\in\mathcal{I}$（等价地，要么 $I\cup\{x\}\in\mathcal{I}$，要么 $y\in C_M(I,x)$）。

> [!IMPORTANT] 引理 8.5（唯一匹配交换引理）
> 设 $M=(E,\mathcal{I})$ 为拟阵，$I\in\mathcal{I}$，$A\subseteq I$ 且 $B\subseteq E\setminus I$ 满足 $|A|=|B|=t$。若交换二部图 $B_M(I)$ 在 $A\cup B$ 上的导出子图存在*唯一*的完美匹配，则 $(I\setminus A)\cup B\in\mathcal{I}$。

**证明.** 记该唯一完美匹配为 $N=\{(y_1,x_1),\dots,(y_t,x_t)\}$（$y_j\in A, x_j\in B$；$t=0$ 时平凡）。在顶点集 $\{1,\dots,t\}$ 上构造辅助有向图：对 $i\neq j$，当且仅当 $(y_i,x_j)\in E(B_M(I))$ 时连有向弧 $i\to j$。该图必无有向圈，否则沿有向圈将匹配边替换为对应的非匹配边，立得 $A\cup B$ 上的另一个完美匹配，与唯一性矛盾。于是可对指标作拓扑重排，使一切非匹配边 $(y_i,x_j)$ 均满足 $i<j$；换言之，对一切 $i>j$ 均有 $(y_i,x_j)\notin E(B_M(I))$。

对每个 $j\in\{1,\dots,t-1\}$，因存在 $i>j$ 使 $(y_i,x_j)$ 非边，故必有 $I\cup\{x_j\}\notin\mathcal{I}$（否则 $x_j$ 将与全部 $y\in I$ 连边）。因此基本圈 $C_M(I,x_j)$ 存在，且一方面因 $(y_j,x_j)\in E(B_M(I))$ 而含 $y_j$，另一方面因 $i>j$ 时非边而不含 $y_{j+1},\dots,y_t$。由此得

$$
C_M(I,x_j)\setminus\{y_j\} \subseteq (I\setminus A)\cup\{y_1,\dots,y_{j-1},x_j\},
$$

从而 $y_j\in\mathrm{cl}_M\bigl((I\setminus A)\cup\{y_1,\dots,y_{j-1},x_j\}\bigr)$。对 $j=1,\dots,t-1$ 依次归纳，利用闭包的单调性与幂等性得

$$
\{y_1,\dots,y_j\} \subseteq \mathrm{cl}_M\bigl((I\setminus A)\cup\{x_1,\dots,x_j\}\bigr).
$$

取 $j=t-1$ 并记 $K\coloneqq(I\setminus A)\cup\{x_1,\dots,x_{t-1}\}$（$t=1$ 时 $K=I\setminus\{y_1\}$），则 $I\setminus\{y_t\}\subseteq \mathrm{cl}_M(K)$。因 $|K|=|I|-1=r_M(I\setminus\{y_t\})\le r_M(K)\le |K|$，故 $K\in\mathcal{I}$ 且 $\mathrm{cl}_M(K)=\mathrm{cl}_M(I\setminus\{y_t\})$。最后，由 $(y_t,x_t)\in E(B_M(I))$ 知 $(I\setminus\{y_t\})\cup\{x_t\}\in\mathcal{I}$，即 $x_t\notin\mathrm{cl}_M(I\setminus\{y_t\})=\mathrm{cl}_M(K)$，于是 $(I\setminus A)\cup B = K\cup\{x_t\}\in\mathcal{I}$。 $\blacksquare$

> [!IMPORTANT] 定理 8.6（Edmonds 拟阵交极小极大定理）
> 设 $M_1=(E,\mathcal{I}_1)$ 与 $M_2=(E,\mathcal{I}_2)$ 是同一有限集 $E$ 上的两个拟阵，秩函数分别为 $r_1,r_2$。则最大公共独立集的基数满足极小极大恒等式
>
> $$
> \max_{I\in\mathcal{I}_1\cap\mathcal{I}_2} |I|
>   = \min_{U\subseteq E} \bigl(r_1(U) + r_2(E\setminus U)\bigr), \tag{8.2}
> $$
>
> 且借助独立性神谕可在多项式时间内同时求得最大公共独立集 $I^*$ 与达到等号的对偶截 $U^*$。

**证明.** **弱对偶（$\le$）**：对任意 $I\in\mathcal{I}_1\cap\mathcal{I}_2$ 与 $U\subseteq E$，因 $I\cap U\in\mathcal{I}_1$ 且 $I\setminus U\in\mathcal{I}_2$，立即有

$$
|I| = |I\cap U| + |I\setminus U| \le r_1(U) + r_2(E\setminus U).
$$

**强对偶与增广路算法（$\ge$）**：给定当前公共独立集 $I\in\mathcal{I}_1\cap\mathcal{I}_2$，构造有向**交换图** $D(I)=(E,A(I))$：

- 若 $y\in I, x\in E\setminus I$ 且 $(I\setminus\{y\})\cup\{x\}\in\mathcal{I}_1$，连弧 $y\to x$；
- 若 $x\in E\setminus I, y\in I$ 且 $(I\setminus\{y\})\cup\{x\}\in\mathcal{I}_2$，连弧 $x\to y$。

再定义源集 $X_1\coloneqq\{x\in E\setminus I : I\cup\{x\}\in\mathcal{I}_1\}$ 与汇集 $X_2\coloneqq\{x\in E\setminus I : I\cup\{x\}\in\mathcal{I}_2\}$。考察 $D(I)$ 中是否存在从 $X_1$ 到 $X_2$ 的有向路径，分两种情形：

**情形一（存在增广路）**：取 $D(I)$ 中边数最少的 $X_1$–$X_2$ 有向路径

$$
P = (x_0 \to y_1 \to x_1 \to y_2 \to \dots \to y_t \to x_t),
$$

其中 $x_0\in X_1$、$x_t\in X_2$、$y_1,\dots,y_t\in I$、$x_0,\dots,x_t\in E\setminus I$（若 $X_1\cap X_2\neq\emptyset$ 则 $t=0$，直接取 $I'=I\cup\{x_0\}$）。一般置 $I'\coloneqq(I\setminus\{y_1,\dots,y_t\})\cup\{x_0,\dots,x_t\}$，显然 $|I'|=|I|+1$。下证 $I'\in\mathcal{I}_1\cap\mathcal{I}_2$：

1. 证 $I'\in\mathcal{I}_1$：在 $B_{M_1}(I)$ 中取 $A=\{y_1,\dots,y_t\}$ 与 $B_1=\{x_1,\dots,x_t\}$。因 $P$ 是最短路，对任何 $1\le i<j\le t$ 不存在跨步弧 $y_i\to x_j$，于是 $\{(y_j,x_j)\}_{j=1}^t$ 构成 $B_{M_1}(I)[A\cup B_1]$ 的唯一完美匹配（任何其他匹配都必含某条 $i<j$ 的跨步边，矛盾）。由引理 8.5 得 $I_1^*\coloneqq(I\setminus A)\cup B_1\in\mathcal{I}_1$。又因最短路保证 $x_1,\dots,x_t\notin X_1$，故 $B_1\subseteq\mathrm{cl}_{M_1}(I)$，从而 $\mathrm{cl}_{M_1}(I_1^*)\subseteq\mathrm{cl}_{M_1}(I)$。而 $x_0\in X_1$ 意味着 $x_0\notin\mathrm{cl}_{M_1}(I)$，因此 $x_0\notin\mathrm{cl}_{M_1}(I_1^*)$，推出 $I'=I_1^*\cup\{x_0\}\in\mathcal{I}_1$。
2. 证 $I'\in\mathcal{I}_2$：对称地，在 $B_{M_2}(I)$ 中取 $A=\{y_1,\dots,y_t\}$ 与 $B_2=\{x_0,\dots,x_{t-1}\}$。最短路性质禁止任何满足 $i+1<j$ 的弧 $x_i\to y_j$，故 $\{(y_j,x_{j-1})\}_{j=1}^t$ 为唯一完美匹配，由引理 8.5 得 $I_2^*\coloneqq(I\setminus A)\cup B_2\in\mathcal{I}_2$。因 $x_0,\dots,x_{t-1}\notin X_2$ 而 $x_t\in X_2$，同理由闭包蕴含 $x_t\notin\mathrm{cl}_{M_2}(I_2^*)$，故 $I'=I_2^*\cup\{x_t\}\in\mathcal{I}_2$。

**情形二（无增广路）**：令 $R\subseteq E$ 为 $D(I)$ 中从 $X_1$ 出发有向可达的全体顶点集（含 $X_1$），则 $R\cap X_2=\emptyset$，且无有向弧从 $R$ 指向 $U\coloneqq E\setminus R$。

- 对任意 $x\in U\setminus I$，由于 $x\notin R\supseteq X_1$，有 $I\cup\{x\}\notin\mathcal{I}_1$；对其基本圈 $C_{M_1}(I,x)$ 中任一 $y\neq x$，均存在弧 $y\to x$。因 $x\notin R$ 且 $R$ 对出弧封闭，必有 $y\notin R$，即 $y\in U$。故 $C_{M_1}(I,x)\subseteq (I\cap U)\cup\{x\}$，于是 $U\subseteq\mathrm{cl}_{M_1}(I\cap U)$，推出 $r_1(U)=|I\cap U|$。
- 对任意 $x\in R\setminus I$，由于 $x\notin X_2$，有 $I\cup\{x\}\notin\mathcal{I}_2$；对其基本圈 $C_{M_2}(I,x)$ 中任一 $y\neq x$，均存在弧 $x\to y$。因 $x\in R$ 且 $R$ 对出弧封闭，必有 $y\in R$。故 $C_{M_2}(I,x)\subseteq (I\cap R)\cup\{x\}$，推出 $r_2(E\setminus U)=r_2(R)=|I\cap R|$。

两式相加得 $r_1(U)+r_2(E\setminus U)=|I\cap U|+|I\cap R|=|I|$，达到弱对偶下界。从 $I=\emptyset$ 出发至多增广 $|E|$ 轮，每轮建图与广度优先搜索调用 $O(|E|^2)$ 次独立性神谕，全程多项式时间终止。 $\blacksquare$

当 $M_1,M_2$ 分别为二分图左、右端点的划分拟阵时，式 (8.2) 立刻退化为第 7 章的 König 最大匹配—最小点覆盖定理；当 $M_1$ 为图拟阵、$M_2$ 为按边色划分且每色限选 $1$ 条的划分拟阵时，式 (8.2) 给出边着色图存在**彩虹生成树**的精确充要条件，这正是第 8.4 节 Rust 求解器的理论基石。不过一旦将两个拟阵增至*三个*拟阵之交（例如有向图 Hamilton 路可视作图拟阵、出度划分拟阵与入度划分拟阵之交），判定问题即成为 $\mathsf{NP}$-完全问题。

除了组合优化，拟阵还通过二元多项式不变量将图着色、生成树计数、网络可靠度与统计物理模型统一在同一递归框架之中。

> [!NOTE] 定义 8.7（拟阵的 Tutte 多项式）
> 设 $M=(E,r)$ 为有限基集 $E$ 上的拟阵，秩函数为 $r$。定义 $M$ 的 **Tutte 多项式**（Tutte polynomial）为二元多项式
>
> $$
> T_M(x,y) \coloneqq \sum_{A\subseteq E} (x-1)^{r(E)-r(A)} (y-1)^{|A|-r(A)}. \tag{8.3}
> $$
>
> 称元素 $e\in E$ 为**环**（loop）若 $r(\{e\})=0$，称为**桥**（coloop / isthmus）若 $r(E\setminus\{e\})=r(E)-1$。删去 $e$ 得删元拟阵 $M\setminus e$（秩函数限制在 $E\setminus\{e\}$），收缩 $e$ 得缩元拟阵 $M/e$（秩函数 $r_{M/e}(A)\coloneqq r(A\cup\{e\})-r(\{e\})$）。

> [!IMPORTANT] 命题 8.8（Tutte 多项式的删缩递推与图论特化）
> 1. **删缩递推与对偶性**：$T_\emptyset(x,y)=1$；对任意 $e\in E$，
>
> $$
> T_M(x,y) = \begin{cases}
>       x\,T_{M\setminus e}(x,y), & e\text{ 为桥}, \\
>       y\,T_{M\setminus e}(x,y), & e\text{ 为环}, \\
>       T_{M\setminus e}(x,y) + T_{M/e}(x,y), & e\text{ 既非桥也非环}.
>     \end{cases}
> $$
>
>   记 $M^*$ 为 $M$ 的对偶拟阵（秩 $r^*(A)=|A|+r(E\setminus A)-r(E)$），则 $T_{M^*}(x,y)=T_M(y,x)$。
> 2. **图拟阵特化**：设 $G=(V,E)$ 为无向图（连通分量数 $c(G)$），记 $T_G\coloneqq T_{M(G)}$。则：
>
> - **生成结构计数**：$T_G(1,1)$ 等于 $G$ 的极大生成森林（连通时即生成树）总数；$T_G(2,1)$ 为全部无圈森林子图数；$T_G(1,2)$ 为与 $G$ 具有相同连通分量数的生成子图数（连通时即全部连通生成子图数）；$T_G(2,0)$ 为 $G$ 的无环定向总数。
> - **色多项式**：$G$ 的合法 $k$-着色数满足 $P_G(k) = (-1)^{|V|-c(G)} k^{c(G)}\,T_G(1-k,0)$。
> - **全端网络可靠度**：连通图 $G$ 中每条边独立以概率 $p\in(0,1)$ 存活，剩余子图仍连通的概率为 $R_G(p)=p^{|V|-1}(1-p)^{|E|-|V|+1}\,T_G\bigl(1,(1-p)^{-1}\bigr)$。

**证明.** 将 (8.3) 按 $e\notin A$ 与 $e\in A$ 拆成两项。当 $e$ 既非桥也非环时，$r(E\setminus\{e\})=r(E)$ 且 $r(\{e\})=1$：对 $A\subseteq E\setminus\{e\}$，首项精确等于 $T_{M\setminus e}(x,y)$；对 $A=B\cup\{e\}$（$B\subseteq E\setminus\{e\}$），有 $r(E)-r(B\cup\{e\})=r_{M/e}(E\setminus\{e\})-r_{M/e}(B)$ 且 $|A|-r(A)=|B|-r_{M/e}(B)$，故次项精确等于 $T_{M/e}(x,y)$。若 $e$ 为桥，则对所有 $B\subseteq E\setminus\{e\}$ 有 $r(B\cup\{e\})=r(B)+1$，两项合并提取因子 $(x-1)+1=x$；若 $e$ 为环，则 $r(B\cup\{e\})=r(B)$，合并提取因子 $1+(y-1)=y$。对偶性直接由 $A\mapsto E\setminus A$ 代换检验。图拟阵各项特化只需把具体 $(x,y)$ 代入 (8.3)（例如 $(1,1)$ 处仅 $r(A)=r(E)$ 且 $|A|=r(A)$ 的基留存；色多项式对删边与缩边满足 $P_G(k)=P_{G\setminus e}(k)-P_{G/e}(k)$，由归纳即证；可靠度将每连通生成子图 $A$ 按 $p^{|A|}(1-p)^{|E|-|A|}$ 整理立得）。（在双曲线 $(x-1)(y-1)=q$ 上，Tutte 多项式等价于统计物理 $q$-态 Potts 模型配分函数，亦与卷五第 13 章交替链环的 Jones 多项式直接相通。） $\blacksquare$

## 8.2 次模函数、Lovász 延拓与 $(1-1/e)$ 贪心近似

命题 8.2 表明拟阵秩函数满足次模不等式。在更广泛的组合优化中，次模函数扮演着“离散凸/凹函数”的双重角色：其最小化对应连续凸优化，其单调最大化则允许简洁的贪心近似。

> [!NOTE] 定义 8.9（次模函数与边际增益）
> 设 $E$ 为有限集，集合函数 $f:2^E\to{\mathbb{R}}$ 在 $S\subseteq E$ 处加入 $e\in E$ 的**边际增益**记作 $\Delta_e(S)\coloneqq f(S\cup\{e\})-f(S)$。称 $f$ 为**次模函数**（submodular function），若满足如下等价条件之一：
>
> 1. **交并次加性**：对一切 $A,B\subseteq E$，$f(A)+f(B)\ge f(A\cup B)+f(A\cap B)$；
> 2. **边际递减性**：对一切 $S\subseteq T\subseteq E$ 与 $e\in E\setminus T$，$\Delta_e(S)\ge \Delta_e(T)$。
>
> 若对 $S\subseteq T$ 恒有 $f(S)\le f(T)$，称 $f$ **单调**；若 $f(\emptyset)=0$，称 $f$ **归一化**。

上述两条件的等价性易验：由 (1) 取 $A=S\cup\{e\}, B=T$ 立得 (2)；反之，对 $A\setminus B=\{e_1,\dots,e_r\}$ 逐项伸缩求和并反复套用 (2) 即得 (1)。拟阵秩函数、最大覆盖函数 $f(S)=\bigl|\bigcup_{i\in S} U_i\bigr|$ 以及非负边权无向图的割函数 $f(S)=w(\delta(S))$ 都是经典次模函数（前二者单调，割函数非单调但对称）。将归一化集合函数 $f$ 延拓到连续单位超立方体 $[0,1]^E$ 上，便出现离散次模性与连续凸性之间的直接联系。

> [!NOTE] 定义 8.10（Lovász 延拓与基多面体）
> 设 $f:2^E\to{\mathbb{R}}$ 归一化（$f(\emptyset)=0$），记 $n=|E|$。定义 $f$ 的**Lovász 延拓** $\hat{f}:[0,1]^E\to{\mathbb{R}}$ 为水平集积分（Choquet 积分）：
>
> $$
> \hat{f}(x) \coloneqq \int_{0}^{1} f\bigl(\{i\in E : x_i \ge t\}\bigr)\,\mathrm{d} t,
>   \qquad x\in [0,1]^E. \tag{8.4}
> $$
>
> 进一步，定义 $f$ 的**基多面体**（base polyhedron）为
>
> $$
> B(f) \coloneqq \bigl\{y\in{\mathbb{R}}^E : y(S)\le f(S)\ \forall S\subseteq E,\text{ 且 } y(E)=f(E)\bigr\},
> $$
>
> 其中 $y(S)\coloneqq\sum_{i\in S} y_i$。

对任意 $x\in [0,1]^E$，选取排列 $\pi$ 使 $1\ge x_{\pi(1)}\ge x_{\pi(2)}\ge\dots\ge x_{\pi(n)}\ge 0$，记前缀集 $S_j^\pi\coloneqq\{\pi(1),\dots,\pi(j)\}$（$S_0^\pi=\emptyset$）并约定 $x_{\pi(n+1)}\coloneqq0$。将积分区间 $[0,1]$ 按坐标断点切分，立即得到 $\hat{f}(x)$ 的显式分段线性表达式：

$$
\hat{f}(x)
  = \sum_{j=1}^{n} \bigl(x_{\pi(j)} - x_{\pi(j+1)}\bigr) f(S_j^\pi)
  = \sum_{j=1}^{n} x_{\pi(j)} \bigl(f(S_j^\pi) - f(S_{j-1}^\pi)\bigr). \tag{8.5}
$$

特别地，对任意子集指示向量 $\mathbf{1}_S\in\{0,1\}^E$ 均有 $\hat{f}(\mathbf{1}_S)=f(S)$，且 $\hat{f}(x)$ 是前缀集函数值 $f(S_j^\pi)$ 的凸组合（加 $1-x_{\pi(1)}$ 份 $f(\emptyset)=0$），故恒有 $\min_{x\in[0,1]^E}\hat{f}(x)=\min_{S\subseteq E} f(S)$。

> [!IMPORTANT] 定理 8.11（Lovász 延拓凸性等价定理）
> 归一化集合函数 $f:2^E\to{\mathbb{R}}$ 为次模函数，当且仅当其 Lovász 延拓 $\hat{f}:[0,1]^E\to{\mathbb{R}}$ 是凸函数。此时对一切 $x\in [0,1]^E$ 成立支撑函数表示
>
> $$
> \hat{f}(x) = \max_{y\in B(f)} \langle y, x\rangle. \tag{8.6}
> $$

**证明.** **必要性（$\hat{f}$ 凸 $\Rightarrow$ $f$ 次模）**：任取 $A,B\subseteq E$，注意到恒等式 $\mathbf{1}_A + \mathbf{1}_B = \mathbf{1}_{A\cup B} + \mathbf{1}_{A\cap B}$。考察中点向量 $z\coloneqq\tfrac12(\mathbf{1}_A+\mathbf{1}_B)\in[0,1]^E$：其坐标在 $A\cap B$ 上取 $1$，在 $A\triangle B$ 上取 $1/2$，其余取 $0$。代入 (8.4) 得

$$
\hat{f}(z) = \int_0^{1/2} f(A\cup B)\,\mathrm{d} t + \int_{1/2}^{1} f(A\cap B)\,\mathrm{d} t
             = \frac{1}{2}\bigl(f(A\cup B) + f(A\cap B)\bigr).
$$

由 $\hat{f}$ 的凸性及延拓性 $\hat{f}(\mathbf{1}_S)=f(S)$，有

$$
\frac{1}{2}\bigl(f(A\cup B)+f(A\cap B)\bigr)
  = \hat{f}\!\left(\frac{\mathbf{1}_A+\mathbf{1}_B}{2}\right)
  \le \frac{1}{2}\hat{f}(\mathbf{1}_A) + \frac{1}{2}\hat{f}(\mathbf{1}_B)
  = \frac{1}{2}\bigl(f(A)+f(B)\bigr),
$$

两端乘以 $2$ 即证 $f$ 次模。

**充分性（$f$ 次模 $\Rightarrow$ (8.6) 成立，从而 $\hat{f}$ 凸）**：对任意排列 $\pi$，定义边际向量 $y^\pi\in{\mathbb{R}}^E$ 为 $y^\pi_{\pi(j)} \coloneqq f(S_j^\pi) - f(S_{j-1}^\pi)$（$1\le j\le n$）。显然 $y^\pi(E)=f(E)-f(\emptyset)=f(E)$。对任意子集 $A\subseteq E$，将 $y^\pi(A)$ 按 $\pi$ 的顺序展开，并因 $A\cap S_{j-1}^\pi\subseteq S_{j-1}^\pi$ 且 $\pi(j)\notin S_{j-1}^\pi$ 逐项应用边际递减性：

$$
\begin{aligned}
y^\pi(A)
  &= \sum_{j:\,\pi(j)\in A} \bigl(f(S_j^\pi) - f(S_{j-1}^\pi)\bigr) \\
  &\le \sum_{j:\,\pi(j)\in A} \bigl(f(A\cap S_j^\pi) - f(A\cap S_{j-1}^\pi)\bigr)
   = f(A) - f(\emptyset) = f(A).
\end{aligned}
$$

故 $y^\pi\in B(f)$。另一方面，任取 $x\in [0,1]^E$ 并按 $x_{\pi(1)}\ge\dots\ge x_{\pi(n)}\ge 0=x_{\pi(n+1)}$ 排序。对任意 $y\in B(f)$ 作 Abel 分部求和：

$$
\langle y, x\rangle
  = \sum_{j=1}^{n} \bigl(x_{\pi(j)}-x_{\pi(j+1)}\bigr) y(S_j^\pi)
  \le \sum_{j=1}^{n} \bigl(x_{\pi(j)}-x_{\pi(j+1)}\bigr) f(S_j^\pi)
  = \hat{f}(x).
$$

而由 (8.5) 可知 $y=y^\pi\in B(f)$ 恰使上式取等号。于是 (8.6) 成立。作为一族线性函数的逐点最大值，$\hat{f}$ 必为凸函数（且每次排序即以 $O(n\log n)$ 给出 $x$ 处的一个次梯度 $y^\pi\in\partial\hat{f}(x)$）。 $\blacksquare$

定理 8.11 立即揭示了次模优化的不对称性：极小化任意次模函数等价于极小化凸函数 $\hat{f}$。若值神谕给出位长有多项式界的有理数，可借助椭球法在多项式时间内精确求解。加入基数约束后，极大化次模函数（即使单调非负，如最大 $k$-覆盖）是 $\mathsf{NP}$-难的，但边际递减性赋予朴素贪心算法精确而紧致的近似保证。

> [!IMPORTANT] 定理 8.12（单调次模最大化 $(1-1/e)$ 贪心近似定理）
> 设 $f:2^E\to{\mathbb{R}}_{\ge 0}$ 为归一化单调次模函数，$|E|\ge k\ge 1$。考虑基数约束贪心算法：置 $S_0=\emptyset$，对 $i=0,\dots,k-1$ 选取 $e_{i+1}\in\arg\max_{e\in E\setminus S_i}\Delta_e(S_i)$ 并令 $S_{i+1}=S_i\cup\{e_{i+1}\}$。记 $\mathrm{OPT}\coloneqq\max_{|S|\le k} f(S)$，则必有
>
> $$
> f(S_k) \ge \left(1 - \left(1 - \frac{1}{k}\right)^k\right)\mathrm{OPT}
>          \ge \left(1 - \frac{1}{e}\right)\mathrm{OPT}. \tag{8.7}
> $$

**证明.** 任取达到最优值的集合 $O=\{o_1,\dots,o_r\}$（由单调性可补足使 $r=k$）。固定步数 $i\in\{0,\dots,k-1\}$，依次利用单调性、伸缩和、次模边际递减性以及贪心步的极大选取性质：

$$
\begin{aligned}
f(O) &\le f(S_i\cup O)
        = f(S_i) + \sum_{j=1}^{k} \Delta_{o_j}\bigl(S_i\cup\{o_1,\dots,o_{j-1}\}\bigr) \\
       &\le f(S_i) + \sum_{j=1}^{k} \Delta_{o_j}(S_i)
        \le f(S_i) + k\,\Delta_{e_{i+1}}(S_i)
        = f(S_i) + k\bigl(f(S_{i+1}) - f(S_i)\bigr).
\end{aligned}
$$

记残差 $\delta_i \coloneqq f(O) - f(S_i)$，上式改写为 $\delta_i - \delta_{i+1} \ge \frac{1}{k}\delta_i$，即 $\delta_{i+1}\le (1-\frac{1}{k})\delta_i$。从 $\delta_0=f(O)-f(\emptyset)=\mathrm{OPT}$ 迭代 $k$ 步得 $\delta_k \le (1-\frac{1}{k})^k \mathrm{OPT}$，结合初等严格不等式 $(1-\frac{1}{k})^k < e^{-1}$ 即得 (8.7)（且当 $\mathrm{OPT}>0$ 时末处不等式严格成立）。 $\blacksquare$

这一 $1-1/e\approx 0.6321$ 常数在两种意义下均不可改进：在值神谕模型下，任何达到 $(1-1/e+\varepsilon)$-近似的算法都需要指数次查询；在计算复杂度层面，对最大 $k$-覆盖问题实现 $(1-1/e+\varepsilon)$-近似将导致 $\mathsf{P}=\mathsf{NP}$。

#### 例 8.13（图割函数的 Lovász 延拓与次模总变差）

设无向图 $G=(V,E)$ 具有非负边权 $w_{uv}\ge 0$，其割函数 $f(S)\coloneqq\sum_{uv\in E(S,V\setminus S)} w_{uv}$ 满足归一化与次模性。对任意 $x\in[0,1]^V$，记边 $uv$ 在阈值 $t\in[0,1]$ 处被水平集 $S_t=\{i : x_i\ge t\}$ 割开当且仅当 $\min(x_u,x_v)<t\le\max(x_u,x_v)$，其测度恰好为 $|x_u-x_v|$。代入式 (8.4) 并交换求和与积分，立得割函数的 Lovász 延拓为带权图总变差（graph total variation）：

$$
\hat{f}(x)
  = \int_0^1 \sum_{uv\in E} w_{uv}\,\mathbf{1}_{uv\in E(S_t,V\setminus S_t)}\,\mathrm{d} t
  = \sum_{uv\in E} w_{uv}\,|x_u - x_v|.
$$

该函数显然关于 $x$ 凸且分段线性，印证了定理 8.11；在最小 $s$–$t$ 割问题中固定 $x_s=1, x_t=0$ 极小化 $\hat{f}(x)$，其最优连续解在任一阈值 $0<t\le 1$ 的水平集皆给出精确最小割。类似地，若取 $E=\{1,2,3\}$ 上的单调覆盖函数 $A_1=\{1,2,3,4\}, A_2=\{1,2,5\}, A_3=\{3,4,6\}$（$k=2$），贪心先选 $A_1$ 后只能再增 $1$ 户得 $5$ 户，而最优取 $\{A_2,A_3\}$ 得 $6$ 户，清晰展示了次模边际递减造成的严格近似间隙。

## 8.3 LP/SDP 舍入、原始-对偶法、UGC 与在线竞争分析

当目标问题既无拟阵结构也非单调次模极大化时，现代近似算法的两种基本方法是将整数规划松弛为线性规划（LP）或半正定规划（SDP），再借助对偶证书或几何随机舍入恢复可行解。

### 原始-对偶法与半正定随机超平面舍入

考虑加权最小顶点覆盖问题：给定无向图 $G=(V,E)$ 与非负顶点权 $w_v\ge 0$，求权和最小的点集 $S\subseteq V$ 覆盖全部边。其 LP 松弛与对偶问题分别为

$$
\begin{aligned}
\text{(P)}\quad &\min \sum_{v\in V} w_v x_v \quad\text{s.t.}\quad x_u+x_v\ge 1\ (\forall uv\in E),\ x_v\ge 0; \\
  \text{(D)}\quad &\max \sum_{e\in E} y_e \quad\text{s.t.}\quad \sum_{e\in\delta(v)} y_e \le w_v\ (\forall v\in V),\ y_e\ge 0.
\end{aligned}
$$

**原始-对偶法**（primal-dual method）无须求解 LP，而是同步构造整数可行解与对偶可行解，以松弛互补松弛条件直接锚定近似比。

> [!IMPORTANT] 定理 8.14（加权顶点覆盖的原始-对偶 $2$-近似定理）
> 执行如下原始-对偶过程：初始置 $y\equiv 0$、$S=\{v:w_v=0\}$；当存在未被 $S$ 覆盖的边 $e=(u,v)\in E$ 时，连续增大 $y_e$ 直至 $u$ 或 $v$ 的对偶约束率先取紧（即 $\sum_{e'\in\delta(z)} y_{e'}=w_z$），将所有新取紧顶点并入 $S$。算法在线性时间内终止，输出顶点覆盖 $S$ 满足 $w(S)\le 2\,\mathrm{OPT}_{\mathrm{LP}}\le 2\,\mathrm{OPT}$。

**证明.** 算法每步至少使一个不在 $S$ 中的顶点取紧并加入 $S$，故至多执行 $|V|$ 步，终止时不存在未覆盖边且 $y$ 保持对偶可行。因为 $S$ 中每个顶点 $v$ 均满足紧对偶等式 $w_v=\sum_{e\in\delta(v)} y_e$，交换求和次序并注意到每条边 $e\in E$ 至多有 $2$ 个端点落入 $S$，立得

$$
w(S) = \sum_{v\in S} w_v
       = \sum_{v\in S}\sum_{e\in\delta(v)} y_e
       = \sum_{e\in E} |e\cap S|\,y_e
       \le 2\sum_{e\in E} y_e
       \le 2\,\mathrm{OPT}_{\mathrm{LP}}
       \le 2\,\mathrm{OPT},
$$

其中倒数第二个不等式来自 LP 弱对偶。 $\blacksquare$

若改用 LP 阈值舍入（取 $S=\{v : x_v^*\ge 1/2\}$），同样给出 $2$-近似，且在完全图 $K_n$（单位权）上 $x_v\equiv 1/2$ 表明该 LP 的整性间隙（integrality gap）为 $2(1-1/n)\to 2$。欲突破线性松弛的几何局限，须升维至半正定规划。

> [!IMPORTANT] 定理 8.15（最大割的半正定随机超平面舍入定理）
> 给定带非负边权 $w_{uv}\ge 0$ 的无向图 $G=(V,E)$，**最大割**问题求划分 $(S,V\setminus S)$ 最大化割权 $\sum_{uv\in E(S,V\setminus S)} w_{uv}$。将离散自旋 $z_u\in\{-1,+1\}$ 松弛为单位球面向量 $v_u\in S^{n-1}\subseteq{\mathbb{R}}^n$（对应半正定 Gram 矩阵 $X_{uv}=\langle v_u,v_v\rangle\succeq 0,\ X_{uu}=1$），求解 SDP
>
> $$
> \mathrm{OPT}_{\mathrm{SDP}}
>   \coloneqq \max_{\|v_u\|_2=1} \sum_{uv\in E} w_{uv}\,\frac{1 - \langle v_u,v_v\rangle}{2}.
> $$
>
> 独立抽取标准高斯随机向量 $g\sim\mathcal{N}(0,I_n)$ 并按超平面两侧取割 $S\coloneqq\{u\in V : \langle g,v_u\rangle\ge 0\}$，则所得随机割的期望权重满足
>
> $$
> \begin{aligned}
>   \mathbb{E}\bigl[w(E(S,V\setminus S))\bigr]
>   &\ge \alpha_{\mathrm{MC}}\,\mathrm{OPT}_{\mathrm{SDP}}
>    \ge \alpha_{\mathrm{MC}}\,\mathrm{OPT}, \\
>   \alpha_{\mathrm{MC}}
>   &\coloneqq \min_{\theta\in(0,\pi]} \frac{2\theta}{\pi(1-\cos\theta)}
>    \approx 0.87856.
> \end{aligned} \tag{8.8}
> $$

**证明.** 显然任意整数割取 $v_u=(\pm 1,0,\dots,0)$ 皆为 SDP 可行解，故 $\mathrm{OPT}_{\mathrm{SDP}}\ge\mathrm{OPT}$。对固定边 $uv\in E$，记两单位向量夹角 $\theta_{uv}\coloneqq\arccos\langle v_u,v_v\rangle\in[0,\pi]$。因标准高斯分布具有正交旋转不变性，将 $g$ 投影至 $\mathrm{span}\{v_u,v_v\}$ 后，其平面方位角在 $[0,2\pi)$ 上均匀分布；超平面法向落在总弧长 $2\theta_{uv}$ 的两个对顶扇区内时恰好将 $v_u$ 与 $v_v$ 分隔于两侧（落于边界概率为 $0$）。于是边 $uv$ 被割的概率为

$$
\mathbb{P}\bigl(\mathrm{sgn}\langle g,v_u\rangle \neq \mathrm{sgn}\langle g,v_v\rangle\bigr)
  = \frac{\theta_{uv}}{\pi}.
$$

对 $\theta\in(0,\pi]$ 由 $\alpha_{\mathrm{MC}}$ 定义有 $\frac{\theta}{\pi}\ge \alpha_{\mathrm{MC}}\cdot\frac{1-\cos\theta}{2}$（$\theta=0$ 时两端同为 $0$）。按非负边权线性加总，由期望线性性立得

$$
\mathbb{E}\bigl[w(E(S,V\setminus S))\bigr]
  = \sum_{uv\in E} w_{uv}\,\frac{\theta_{uv}}{\pi}
  \ge \alpha_{\mathrm{MC}} \sum_{uv\in E} w_{uv}\,\frac{1-\cos\theta_{uv}}{2}
  = \alpha_{\mathrm{MC}}\,\mathrm{OPT}_{\mathrm{SDP}}.
$$

求导易验最小值在 $\theta^*\approx 2.3311\text{ rad}$（约 $133.56^\circ$）处取得，$\alpha_{\mathrm{MC}}\approx 0.878567$。 $\blacksquare$

#### 例 8.16（五圈 $C_5$ 的精确 SDP 松弛间隙与加权顶点覆盖原始-对偶轨迹）

1. **五圈 $C_5$ 上的最大割 SDP**：单位权 $5$-圈 $C_5$ 的最大割为 $\mathrm{OPT}=4$。将其 $5$ 个顶点按五角星次序嵌入单位圆周：$v_k=(\cos\frac{4\pi k}{5},\sin\frac{4\pi k}{5})$，每条边相邻向量夹角均为 $\theta=\frac{4\pi}{5}=144^\circ$，内积为 $\cos\frac{4\pi}{5}=-\frac{1+\sqrt{5}}{4}$。一方面该嵌入给出的目标值为 $5\cdot\frac{1-\cos(4\pi/5)}{2}=\frac{25+5\sqrt{5}}{8}\approx 4.5225$；另一方面 $C_5$ 邻接矩阵的最小特征值为 $2\cos\frac{4\pi}{5}$，故对任意半正定矩阵 $X\succeq 0$（对角元为 $1$）均有 $\sum_{uv\in E} X_{uv}=\tfrac12\operatorname{Tr}(AX)\ge 5\cos\frac{4\pi}{5}$，从而 $\mathrm{OPT}_{\mathrm{SDP}}=\frac{25+5\sqrt{5}}{8}$ 精确成立。整性间隙为 $\frac{\mathrm{OPT}}{\mathrm{OPT}_{\mathrm{SDP}}}=\frac{32}{25+5\sqrt{5}}\approx 0.8845$，随机超平面舍入以概率 $\frac{4\pi/5}{\pi}=\frac{4}{5}$ 切开每条边，期望割数恰为 $4$，紧贴 $\alpha_{\mathrm{MC}}\approx 0.8786$。
2. **加权三角形上的原始-对偶过程**：设三角形 $K_3$ 顶点权为 $w_1=2, w_2=3, w_3=4$（显然最优顶点覆盖为 $\{1,2\}$，总权 $5$）。按定理 8.14 先增大边 $e_{12}$ 的对偶变量至 $y_{12}=2$，顶点 $1$ 率先取紧并入 $S=\{1\}$；此时仅余未覆盖边 $e_{23}$，增大 $y_{23}$ 至 $1$ 使顶点 $2$ 取紧（$y_{12}+y_{23}=3=w_2$），并入 $S=\{1,2\}$ 并终止。对偶总和 $y_{12}+y_{23}=3$，输出权和 $5\le 2\times 3=6$，精确命中最优解。

上述 $2$（顶点覆盖）与 $0.87856$（最大割）两个看似偶然的常数，在现代近似难度理论中却由同一个核心猜想统一刻画为最优近似阈值。

> [!NOTE] 定义 8.17（唯一博弈猜想（UGC））
> 一个**唯一博弈**实例由图 $G=(V,E)$、字母表 $[q]$ 及每条边 $e=(u,v)$ 上的双射约束 $\pi_e:[q]\to[q]$ 构成，目标是找赋值 $\ell:V\to[q]$ 最大化满足 $\pi_e(\ell(u))=\ell(v)$ 的边比例。**唯一博弈猜想**（Unique Games Conjecture, UGC）断言：对任意满足 $\varepsilon,\delta>0$ 且 $\varepsilon+\delta<1$ 的参数，存在字母表大小 $q=q(\varepsilon,\delta)$，使得区分“存在赋值满足至少 $1-\varepsilon$ 比例约束”与“任何赋值至多满足 $\delta$ 比例约束”的承诺问题是 $\mathsf{NP}$-难的。

借助第 14 章的 PCP 与第 5 章的布尔函数噪声稳定性（多数最稳原理），可以证明：若 UGC 成立且 $\mathsf{P}\ne\mathsf{NP}$，则对任意 $\varepsilon>0$，最小顶点覆盖不存在多项式时间的 $(2-\varepsilon)$-近似算法，最大割亦不存在多项式时间的 $(\alpha_{\mathrm{MC}}+\varepsilon)$-近似算法——换言之，简单原始-对偶与随机超平面 SDP 舍入已达到多项式时间可近似性的最优界限。

### 在线算法、分页竞争比与随机滑雪租赁

在许多实时场景中，算法必须在看到完整输入之前作出不可撤销的决策。

> [!NOTE] 定义 8.18（在线算法与竞争比）
> 面对依次到达的请求序列 $\sigma=(\sigma_1,\dots,\sigma_N)$，在线算法 $\mathrm{ALG}$ 在第 $t$ 步仅依前缀 $(\sigma_1,\dots,\sigma_t)$ 作出决策并付出代价，离线最优算法 $\mathrm{OPT}$ 则预知完整序列 $\sigma$。称允许随机化的在线算法 $\mathrm{ALG}$ 在**盲对手**（oblivious adversary，即序列 $\sigma$ 不依赖算法内部随机比特）下为**$c$-竞争的**，若存在与 $\sigma$ 无关的常数 $b$，使得对一切输入序列 $\sigma$ 均有
>
> $$
> \mathbb{E}\bigl[\mathrm{ALG}(\sigma)\bigr] \le c\cdot\mathrm{OPT}(\sigma) + b.
> $$
>
> 当进一步要求 $b=0$，即对一切输入序列 $\sigma$ 均成立 $\mathbb{E}[\mathrm{ALG}(\sigma)] \le c\cdot\mathrm{OPT}(\sigma)$ 时，称 $\mathrm{ALG}$ 为**严格 $c$-竞争的**。

对最优代价可随请求长度无界增长的问题（如分页与 $k$-服务器），允许加性常数 $b$ 可吸收初始配置差异而不影响渐近竞争力；而在固定买价 $B$ 的滑雪租赁等最优代价一致有界的问题中，若允许任意加性常数 $b$，立即购买策略满足 $\mathrm{ALG}(T)=B\le 0\cdot\mathrm{OPT}(T)+B$ 便会退化为 $0$-竞争，因此此类问题的竞争分析一概采用不带加性项的严格竞争比口径。

> [!IMPORTANT] 定理 8.19（在线分页的确定性 $k$-竞争下界与 LRU 上界）
> 设缓存容量为 $k\ge 1$，每次缺页代价为 $1$，命中代价为 $0$。
>
> 1. 在含 $k+1$ 个页面的页面集上，任何确定性在线分页算法的竞争比至少为 $k$。
> 2. 最近最少使用策略（`LRU`）与先进先出策略（`FIFO`）均为 $k$-竞争算法。

**证明.** (1) 设确定性在线算法 $\mathrm{ALG}$ 初始缓存与 $\mathrm{OPT}$ 相同（装满前 $k$ 页）。在含 $k+1$ 个页面的集合中，每步必恰有 $1$ 个页面不在 $\mathrm{ALG}$ 的缓存中。对手在每一步总是请求这个恰好缺失的页面，迫使 $\mathrm{ALG}$ 在长为 $N$ 的序列上发生 $N$ 次缺页。另一方面，离线最优策略（Belady 最远未来淘汰法）每当缺页时，从当前缓存中淘汰下一次请求时刻最靠后的页面。因为缓存有 $k$ 页而全集仅 $k+1$ 页，被淘汰页面之后至少须经过 $k-1$ 个其他页面才可能再次出现（最坏每 $k$ 步才再出现一次），故 $\mathrm{OPT}$ 至多发生 $\lceil N/k\rceil$ 次缺页。令 $N\to\infty$，对任意加性常数 $b$ 均有 $\mathrm{ALG}(\sigma)/\mathrm{OPT}(\sigma)\ge k - o(1)$。

(2) 从首次缺页起，将请求序列贪心地划分为若干极大连续阶段 $P_1,P_2,\dots,P_m$，使每个阶段 $P_i$ 内至多出现 $k$ 个互异页面，且除末段外每段的下一请求 $p_{i+1}$ 均不在 $P_i$ 中。分别证明 `LRU` 与 `FIFO` 在每个阶段 $P_i$ 内均至多缺页 $k$ 次：

- 对 `LRU`，任一页面在 $P_i$ 中首次被访问后即成为最近使用页，其后在 $P_i$ 内至多再出现 $k-1$ 个其他不同页面，因此 `LRU` 绝不会在本阶段内将其淘汰，每个互异页面在 $P_i$ 内至多缺页 $1$ 次，故每阶段至多缺页 $k$ 次。
- 对 `FIFO`，阶段内命中缓存中已有旧页并不会刷新队列次序，因而旧页可能先命中后被换出并在本阶段缺页一次；但同一页面在 $P_i$ 内绝不可能*缺页两次*。反设存在页面在 $P_i$ 内发生第二次缺页，取 $P_i$ 中最早发生第二次缺页的时刻 $t_2$ 及其对应页面 $x$，记 $x$ 在 $P_i$ 中的首次缺页时刻为 $t_1<t_2$。在时刻 $t_1$ 载入 $x$ 后，设此时队列长度为 $r\le k$ 且 $x$ 位于队尾第 $r$ 位。因 `FIFO` 仅在缺页时推进队列，须再经历 $k-r$ 次缺页填满缓存、再经 $r$ 次缺页方能将 $x$ 从队首挤出，故在严格区间 $(t_1,t_2)$ 内必至少发生 $k$ 次缺页。由 $t_2$ 的极小性，这至少 $k$ 次缺页涉及的页面必两两互异且均不同于 $x$，连同 $x$ 在内迫使 $P_i$ 含有至少 $k+1$ 个互异页面，矛盾。因此 `FIFO` 对 $P_i$ 中每个互异页面同样至多缺页 $1$ 次，每阶段至多缺页 $k$ 次。

由此两种算法的总缺页数均不超过 $km$。对 $\mathrm{OPT}$ 而言，考察每个 $i\in\{1,\dots,m-1\}$：在 $P_i$ 首个请求 $p_i$ 刚被服务完后，$p_i$ 位于 $\mathrm{OPT}$ 的缓存中；随后在 $P_i$ 剩余部分连同 $P_{i+1}$ 首请求 $p_{i+1}$ 之间，共出现 $k$ 个不同于 $p_i$ 的互异页面，而 $\mathrm{OPT}$ 缓存仅有 $k-1$ 个其余槽位，故在此半开区间内 $\mathrm{OPT}$ 至少缺页 $1$ 次。各区间互不相交，从而 $\mathrm{OPT}(\sigma)\ge m-1$，立得 $\mathrm{ALG}(\sigma)\le k\,\mathrm{OPT}(\sigma)+k$。 $\blacksquare$

确定性下界 $k$ 与缓存容量呈线性关系，而随机化在盲对手下可将其改进至对数阶：对分页问题，随机标记算法（`Marking`）的竞争比降至 $2H_k=\Theta(\ln k)$（习题 8.6 将作数值实测）；在最经典的租买权衡模型——**滑雪租赁问题**中，随机化则将确定性最优严格竞争比 $2$ 精确压低至 $\frac{e}{e-1}\approx 1.582$。

> [!IMPORTANT] 定理 8.20（连续随机滑雪租赁的严格 $\frac{e}{e-1}$-竞争定理）
> 设滑雪总时长 $T>0$ 未知，单位时间租金为 $1$，一次性购置装备费用为 $B=1$，故离线最优代价为 $\mathrm{OPT}(T)=\min(T,1)$。若在线算法在 $[0,1]$ 上按概率密度
>
> $$
> p(x) \coloneqq \frac{e^x}{e-1}, \qquad x\in [0,1],
> $$
>
> 随机抽取购买时刻 $X$（在时刻 $X$ 之前持续租赁，若 $T\ge X$ 则在时刻 $X$ 购买），则对一切 $T>0$ 均有
>
> $$
> \mathbb{E}\bigl[\mathrm{ALG}(T)\bigr] = \frac{e}{e-1}\,\mathrm{OPT}(T) \approx 1.5820\,\mathrm{OPT}(T). \tag{8.9}
> $$

**证明.** 首先验证归一化：$\int_0^1 p(x)\,\mathrm{d} x = \frac{e^1 - e^0}{e-1} = 1$。再注意到原函数关系 $\frac{\mathrm{d}}{\mathrm{d} x}(x e^x) = (x+1)e^x$。分两种情形计算期望代价：

- 当 $0<T\le 1$ 时，$\mathrm{OPT}(T)=T$。若 $X\le T$，算法先租时长 $X$ 再以 $1$ 购买，总代价 $X+1$；若 $X>T$，全程租赁，总代价 $T$。于是

$$
\begin{aligned}
\mathbb{E}\bigl[\mathrm{ALG}(T)\bigr]
    &= \int_0^T (x+1)\frac{e^x}{e-1}\,\mathrm{d} x + \int_T^1 T\,\frac{e^x}{e-1}\,\mathrm{d} x \\
    &= \frac{1}{e-1}\Bigl(\bigl[x e^x\bigr]_0^T + T(e - e^T)\Bigr)
     = \frac{T e^T + T e - T e^T}{e-1}
     = \frac{e}{e-1}\,T.
\end{aligned}
$$
- 当 $T>1$ 时，$\mathrm{OPT}(T)=1$。算法必然在时刻 $X\le 1$ 购买，故

$$
\mathbb{E}\bigl[\mathrm{ALG}(T)\bigr]
    = \int_0^1 (x+1)\frac{e^x}{e-1}\,\mathrm{d} x
    = \frac{\bigl[x e^x\bigr]_0^1}{e-1}
    = \frac{e}{e-1}\cdot 1.
$$

两种情形下比值恒精确等于 $\frac{e}{e-1}$，此即 (8.9)。 $\blacksquare$

由 Yao 极小极大原理对 $T$ 构造对偶分布，可以进一步证明在严格竞争比口径下 $\frac{e}{e-1}$ 也是任意随机滑雪租赁算法的精确下界；离散日租版本见习题 8.5。

分页问题是更一般的度量空间在线调度模型——**$k$-服务器问题**（$k$-server problem）——在一致度量 $d(u,v)=\mathbf{1}_{u\neq v}$ 下的特例。给定度量空间 $(X,d)$（$|X|\ge k+1$）及 $k$ 台初始停靠于某 $k$ 点的服务器，面对依次到达的请求点列 $\sigma=(r_1,\dots,r_N)$，每步须移动至少一台服务器至 $r_t$ 并付出移动距离之和作为代价。

> [!IMPORTANT] 定理 8.21（$k$-服务器问题：下界 $k$、直线双覆盖算法与工作函数算法）
> 1. **确定性竞争比下界 $k$**：在任意含至少 $k+1$ 个点的度量空间 $(X,d)$ 上，任何确定性在线 $k$-服务器算法的竞争比至少为 $k$。
> 2. **直线与树度量上的双覆盖算法（DC）**：在实数轴 ${\mathbb{R}}$ 上，若请求 $r$ 位于全部服务器之外，移动最近的一台至 $r$；若 $r$ 位于相邻两台服务器 $s_i<r<s_{i+1}$ 之间，则令 $s_i$ 与 $s_{i+1}$ 以相同速率相向移动直至较近者抵达 $r$（树度量上推广为：令所有到 $r$ 路径上无其他服务器遮挡的相邻服务器等速向 $r$ 推进）。则双覆盖算法是 $k$-竞争的，达到由 (1) 给出的最优竞争比下界。
> 3. **一般度量上的工作函数算法（WFA）**：记 $w_t(C)$ 为服务完前缀 $(\sigma_1,\dots,\sigma_t)$ 并停驻于 $k$-配置 $C$ 的离线最小总代价（称为**工作函数**）。第 $t$ 步从 $C_{t-1}$ 移至满足 $r_t\in C_t$ 且极小化 $w_t(C_t)+d(C_{t-1},C_t)$ 的配置 $C_t$（此处 $d(C,C')$ 为两配置间最小权匹配距离）。Koutsoupias–Papadimitriou 定理断言 WFA 在任意度量空间上均为 $(2k-1)$-竞争的。

**证明.** (1) 在 $X$ 中取一个包含初始 $k$-配置 $C_0$ 的 $(k+1)$-元子集 $S$，并令对手仅请求 $S$ 中的点。首先通过**惰性算法归约**消去多余移动：给定任意确定性在线算法 $\mathrm{ALG}$，构造与其同步起步的惰性在线算法 $\mathrm{ALG}'$，记第 $t$ 步后 $\mathrm{ALG}$ 与 $\mathrm{ALG}'$ 的第 $j$ 台服务器位置分别为 $p_j^{(t)}$ 与 $q_j^{(t)}$，初始满足 $q_j^{(0)}=p_j^{(0)}$。每当请求 $r_t\in S$ 到达时，$\mathrm{ALG}'$ 在内部模拟 $\mathrm{ALG}$ 服务 $r_t$，任取一台落于 $p_{j_t}^{(t)}=r_t$ 的服务器编号 $j_t$，若请求点已被自己覆盖则不动，否则仅将自己的第 $j_t$ 台服务器从 $q_{j_t}^{(t-1)}$ 直接移至 $r_t$，其余 $k-1$ 台保持不动。对每台服务器 $j\in[k]$，其在 $\mathrm{ALG}'$ 中除去停留后的轨迹是 $\mathrm{ALG}$ 轨迹 $(p_j^{(0)},\dots,p_j^{(N)})$ 的一个子列，由整条序列上的三角不等式立即得到 $\mathrm{ALG}'(\sigma)\le\mathrm{ALG}(\sigma)$。

进而，由于 $\mathrm{ALG}'$ 仅将单台服务器移向 $S$ 中的当前请求点，归纳可见每步前 $\mathrm{ALG}'$ 始终占据 $S$ 中某 $k$-元子集 $C_{t-1}\subset S$。对手在第 $t$ 步总是请求 $S$ 中唯一未被 $\mathrm{ALG}'$ 覆盖的点 $r_t=x_{t-1}\in S\setminus C_{t-1}$；$\mathrm{ALG}'$ 将单台服务器从某 $u_t\in C_{t-1}$ 移至 $x_{t-1}$，新未覆盖点变为 $x_t=u_t\neq x_{t-1}$，该步代价恰为 $d(x_t,x_{t-1})$。同时维护 $k$ 个离线算法 $\mathcal{A}_1,\dots,\mathcal{A}_k$，使第 $t-1$ 步后它们恰好分别停驻于 $k$ 个不同配置 $\{S\setminus\{y\} : y\in C_{t-1}\}$。当请求 $r_t=x_{t-1}$ 到来时，因 $x_{t-1}\notin C_{t-1}$，全部 $k$ 个配置都已覆盖 $r_t$，服务代价为 $0$；随后为使这 $k$ 个配置更新为 $\{S\setminus\{y\} : y\in C_t\}$（其中 $C_t=(C_{t-1}\setminus\{x_t\})\cup\{x_{t-1}\}$），其余 $k-1$ 个离线算法不动，唯有停驻在 $S\setminus\{x_t\}$ 的那 $1$ 台离线算法将其位于 $x_{t-1}$ 的服务器移至 $x_t$，付出恰好 $d(x_{t-1},x_t)$。计入初始就位的常代价 $C_{\mathrm{init}}$ 后对 $t=1,\dots,N$ 累加，得 $\sum_{j=1}^k \mathrm{cost}(\mathcal{A}_j)\le \mathrm{ALG}'(\sigma)+C_{\mathrm{init}}$，取平均知 $\mathrm{OPT}(\sigma)\le \min_j\mathrm{cost}(\mathcal{A}_j)\le \frac{1}{k}\mathrm{ALG}'(\sigma)+\frac{C_{\mathrm{init}}}{k}$。若 $\mathrm{ALG}$ 是 $c$-竞争的，即存在常数 $b$ 使 $\mathrm{ALG}(\sigma)\le c\,\mathrm{OPT}(\sigma)+b$，则

$$
\mathrm{ALG}'(\sigma) \le \mathrm{ALG}(\sigma) \le c\,\mathrm{OPT}(\sigma)+b
  \le \frac{c}{k}\mathrm{ALG}'(\sigma) + \frac{c\,C_{\mathrm{init}}}{k} + b.
$$

因 $S$ 有限且每步 $x_t\neq x_{t-1}$，有 $\mathrm{ALG}'(\sigma)\ge N\min_{u\neq v\in S} d(u,v)\to\infty$（$N\to\infty$），两端同除以 $\mathrm{ALG}'(\sigma)$ 并令 $N\to\infty$ 即得 $c\ge k$。

(2) 证直线 ${\mathbb{R}}$ 上 DC 的 $k$-竞争性。记 DC 与 $\mathrm{OPT}$ 的服务器坐标按升序分别排为 $s_1\le\dots\le s_k$ 与 $o_1\le\dots\le o_k$，引入势能

$$
\Phi \coloneqq k\cdot M_{\min} + \Sigma,
  \qquad
  M_{\min}\coloneqq\sum_{j=1}^k |s_j - o_j|,
  \qquad
  \Sigma\coloneqq\sum_{1\le a<b\le k} (s_b - s_a)
$$

（在直线上按序配对恰为两配置间最小权匹配）。每步先让 $\mathrm{OPT}$ 移动服务 $r$，再让 DC 移动服务 $r$：

- $\mathrm{OPT}$ 移动距离 $\delta$ 时，$\Sigma$ 不变、$M_{\min}$ 至多增 $\delta$，故 $\Delta\Phi\le k\delta$。
- 随后 $\mathrm{OPT}$ 已有某台服务器位于 $r$。若 $r<s_1$（$r>s_k$ 对称），必有 $o_1\le r<s_1$，DC 将 $s_1$ 左移 $\delta=s_1-r$：$\Delta M_{\min}=-\delta$，$\Delta\Sigma=(k-1)\delta$，于是 $\Delta\mathrm{DC}+\Delta\Phi=\delta-k\delta+(k-1)\delta=0$。
- 若 $s_i<r<s_{i+1}$，DC 同时将 $s_i$ 右移 $\delta$、$s_{i+1}$ 左移 $\delta$（$\Delta\mathrm{DC}=2\delta$）。因存在 $m$ 使 $o_m=r$，若 $m\le i$ 则 $o_i\ge r$（$s_i$ 移向 $o_i$ 使 $|s_i-o_i|$ 减 $\delta$），若 $m\ge i+1$ 则 $o_{i+1}\le r$（$s_{i+1}$ 移向 $o_{i+1}$ 使 $|s_{i+1}-o_{i+1}|$ 减 $\delta$）；另一台至多增 $\delta$，故 $\Delta M_{\min}\le 0$。同时对所有 $j<i$ 或 $j>i+1$，$(s_i,s_{i+1})$ 与 $s_j$ 的距离和不变，而 $s_{i+1}-s_i$ 严格减少 $2\delta$，故 $\Delta\Sigma=-2\delta$。从而 $\Delta\mathrm{DC}+\Delta\Phi\le 2\delta+0-2\delta=0$。

累加全程即得 $\mathrm{DC}(\sigma)\le k\,\mathrm{OPT}(\sigma)+\Phi_0$，其中 $\Phi_0$ 仅依赖初始服务器配置而与请求序列 $\sigma$ 无关，故双覆盖算法是 $k$-竞争的。当初始服务器位置互异时 $\Phi_0=\Sigma_0>0$，该加性常数一般不能省去：例如在实数轴上取 $k=2$、初始配置 $(0,10)$ 与请求序列 $\sigma=(1,10)$，离线最优仅移动左端服务器至 $1$ 而付出 $\mathrm{OPT}(\sigma)=1$，但双覆盖算法先相向移至 $(1,9)$ 再右移至 $(1,10)$ 而付出 $\mathrm{DC}(\sigma)=3>2\,\mathrm{OPT}(\sigma)$。 $\blacksquare$

在更广泛的在线覆盖与装箱问题中，将第 8.3 节开头的原始-对偶思想与乘法权重更新（第 9 章）结合，便形成统一的**在线原始-对偶框架**（online primal-dual framework）。

> [!IMPORTANT] 命题 8.22（在线覆盖规划的原始-对偶 $O(\log n)$-竞争框架）
> 考虑在线分数覆盖线性规划（$c_j>0,\ a_{ij}\ge 0$）：
>
> $$
> \text{(P)}\ \min \sum_{j=1}^n c_j x_j\ \text{s.t.}\ \sum_{j=1}^n a_{ij} x_j\ge 1,\ x\ge 0;
>   \qquad
>   \text{(D)}\ \max \sum_{i=1}^m y_i\ \text{s.t.}\ \sum_{i=1}^m a_{ij} y_i\le c_j,\ y\ge 0,
> $$
>
> 其中各行至少含一个正系数，第 $i$ 条覆盖约束逐一在线到达，且原始变量 $x_j$ 一旦增大不得回调。初始置 $x=0, y=0$。当新约束 $\sum_j a_{ij} x_j\ge 1$ 到达且尚未满足时，连续增大对偶变量 $y_i$，保持 $a_{ij}=0$ 的变量不变，对 $a_{ij}>0$ 的变量同步按指数乘法律提升：
>
> $$
> \frac{\mathrm{d} x_j}{\mathrm{d} y_i} = \frac{a_{ij}}{c_j}\Bigl(x_j + \frac{1}{n\,a_j^{\max}}\Bigr)
>   \qquad\Bigl(a_j^{\max}\coloneqq \max_{i'\le i} a_{i'j}\text{；对 }0\text{-}1\text{ 覆盖即 }x_j+\frac{1}{n}\Bigr),
> $$
>
> 直至约束 $\sum_j a_{ij} x_j=1$ 取紧为止。在 $0$-$1$ 集合覆盖（$a_{ij}\in\{0,1\}$）情形下，该算法全程维持原始可行，且：
>
> 1. **原始-对偶增量比**：每微步 $\mathrm{d}\mathrm{P}=\sum_{j:a_{ij}=1} c_j\mathrm{d} x_j=\sum_{j:a_{ij}=1}(x_j+\frac{1}{n})\mathrm{d} y_i\le (1+1)\mathrm{d} y_i = 2\,\mathrm{d}\mathrm{D}$；
> 2. **近似对偶可行性**：解微分方程得 $x_j = \frac{1}{n}\bigl(\exp(\frac{1}{c_j}\sum_{i:a_{ij}=1} y_i)-1\bigr)$；一旦 $x_j\ge 1$ 便不再需要增长，故终止时对一切 $j$ 均有 $\sum_{i:a_{ij}=1} y_i \le c_j\ln(n+1)$。
>
> 将 $y$ 整体除以 $\ln(n+1)$ 即得合法对偶解，由弱对偶立得 $O(\log n)$-竞争分数解（该框架亦以统一方式推导出滑雪租赁 $\frac{e}{e-1}$、加权分页 $O(\log k)$ 与在线广告匹配 $1-1/e$ 等紧致界）。

### 度量嵌入与流式草图算法

将复杂组合度量空间近似嵌入欧氏空间或随机树度量，是连接几何分析、近似算法与在线竞争的通用桥梁；而当海量数据流无法整体存入内存时，流式草图算法则在亚线性对数空间内维持核心频率矩与点查询统计量。

> [!IMPORTANT] 定理 8.23（Bourgain 欧氏嵌入定理与 FRT 概率树嵌入定理）
> 称有限度量空间之间的映射 $f:(X,d)\to (Y,d')$ 具有**畸变度**（distortion）$\alpha\ge 1$，若存在缩放常数 $s>0$ 使一切 $u,v\in X$ 满足 $s\cdot d(u,v)\le d'(f(u),f(v))\le \alpha s\cdot d(u,v)$。设 $|X|=n$。
>
> 1. **Bourgain 欧氏嵌入定理**：任意 $n$ 点有限度量空间 $(X,d)$ 均可嵌入欧氏空间 $\ell_2^{O(\log^2 n)}$（结合卷七第 4 章 Johnson–Lindenstrauss 降维可进一步压至 $O(\log n)$ 维），畸变度不超过 $O(\log n)$。该阶数不可改进：第 6 章常数度扩图的最短路径度量嵌入 $\ell_2$ 的畸变度下界为 $\Omega(\log n)$。
> 2. **FRT（Fakcharoenphol–Rao–Talwar）概率树嵌入定理**：任意 $n$ 点有限度量空间 $(X,d)$ 上都存在一个关于**占优树度量**（dominating tree metric，即满足 $d_T(u,v)\ge d(u,v)$ 对一切 $u,v\in X$ 成立的带权树 $T$）的概率分布 $\mathcal{D}$，使得对任意两点 $u,v\in X$ 成立期望畸变界
>
> $$
> \mathbb{E}_{T\sim\mathcal{D}}\bigl[d_T(u,v)\bigr] \le O(\log n)\,d(u,v). \tag{8.10}
> $$

**证明.** (1) **Bourgain 构造骨架**：令 $L\coloneqq\lceil\log_2 n\rceil$、$K\coloneqq\lceil C\log n\rceil$。对每个尺度 $j\in[L]$ 与重复序号 $t\in[K]$，独立以概率 $2^{-j}$ 抽取随机子集 $A_{j,t}\subseteq X$，并定义嵌入坐标 $f_{j,t}(x)\coloneqq d(x,A_{j,t})$（若 $A_{j,t}=\emptyset$ 置 $0$）。由三角不等式 $|d(u,A)-d(v,A)|\le d(u,v)$，立得一致上界 $\|f(u)-f(v)\|_2\le \sqrt{LK}\,d(u,v)$。在下界侧，对任意固定点对 $(u,v)$，令 $r_j$ 为使闭球 $B(u,r)$ 与 $B(v,r)$ 均至少含 $2^j$ 个点的最小半径（不足 $2^j$ 个点时视为 $+\infty$，再统一截断于 $d(u,v)/2$，记 $r_0=0$）。只考虑 $r_j>r_{j-1}$ 的尺度，此时，必有一侧的开球 $B^\circ(\cdot,r_j)$ 含少于 $2^j$ 个点，而另一侧的闭球 $B(\cdot,r_{j-1})$ 含至少 $2^{j-1}$ 个点且二者互不相交，于是 $A_{j,t}$ 以常数概率恰好命中后者而避开前者，贡献 $|f_{j,t}(u)-f_{j,t}(v)|\ge r_j - r_{j-1}$。经 Chernoff 集中并对所有 $\binom{n}{2}$ 点对取并界，再对 $\sum_j (r_j-r_{j-1})\ge d(u,v)/2$ 施 Cauchy–Schwarz 后给出 $\|f(u)-f(v)\|_2\ge \Omega(\sqrt{K/L})\,d(u,v)$，上界与下界之比恰为 $O(L)=O(\log n)$。

(2) **FRT 随机层级剖分骨架**：缩放度量使最小非零距离 $>1$、直径 $\Delta\le 2^m$。先均匀随机抽取 $X$ 的一个全排列 $\pi$ 与缩放因子 $\beta\in[1,2)$。对层级 $i=m,m-1,\dots,0$，令半径 $r_i\coloneqq \beta\cdot 2^{i-1}$：在每个当前簇内，将各点 $x$ 按排列 $\pi$ 中首个满足 $d(x,w)\le r_i$ 的中心 $w\in X$ 分组，中心本身可以在簇外，从而构成一棵直径逐层折半的层次分解树 $T$（叶子为 $X$，第 $i$ 层边权取 $2^{i+1}$）。若 $u,v$ 在第 $i$ 层首次分离，则其在上层必同属半径 $r_{i+1}=\beta\cdot 2^i$ 的簇，故 $d(u,v)\le 2r_{i+1}<4\cdot 2^i\le d_T(u,v)=O(2^i)$，恒有 $d_T(u,v)\ge d(u,v)$。为算期望树距，将全部点按到 $\{u,v\}$ 的较近距离 $\min(d(u,w),d(v,w))$ 升序排为 $w_1,\dots,w_n$。点 $w_s$ 在某层首次成为分离 $u,v$ 的中心，仅当：(i) 该层半径 $r_i$ 落入两距离之间长为 $|d(u,w_s)-d(v,w_s)|\le d(u,v)$ 的临界区间 $I_s$，且 (ii) 在距 $\{u,v\}$ 不远于 $w_s$ 的前 $s$ 个点中，$w_s$ 在随机排列 $\pi$ 中排第一（概率恰为 $1/s$）。因 $\beta$ 与 $\pi$ 独立且 $r_i$ 在 $J_i=[2^{i-1},2^i)$ 上均匀，固定 $s$ 的各层贡献之和至多为 $\sum_i O(2^i)\,|I_s\cap J_i|/(s\,2^{i-1})=O(|I_s|/s)$，这里用到了各 $J_i$ 互不相交。对 $s$ 求和得 $\mathbb{E}[d_T(u,v)] \le O(d(u,v))\sum_{s=1}^n \frac{1}{s} = O(\log n)\,d(u,v)$。 $\blacksquare$

若解的代价是点对距离的非负加权和，且可行集不依赖度量，则在随机占优树上求 $\alpha$-近似解，按原度量计费可得期望 $O(\alpha\log n)$-近似。事实上，树上最优值至多为原最优解在树上的代价，对后者逐对应用 (8.10) 即可。

最后考察**数据流与草图算法**（streaming and sketching algorithms）：面对依次到达的海量更新流，维护有界整数频率向量 $f\in{\mathbb{Z}}^n$，初始为 $f=0$，第 $t$ 步执行更新 $f_{i_t}\leftarrow f_{i_t}+\Delta_t$（$\Delta_t\in{\mathbb{Z}}$），并假定累计更新规模满足 $\sum_t |\Delta_t|\le\operatorname{poly}(n)$，从而任意中间计数值均可以 $O(\log n)$ 比特精确存储；其中允许正负增删的流称为**增删流**（turnstile 流），而全部更新满足 $\Delta_t\ge 0$、元素只增不删的流称为**仅插入流**（insertion-only 流）。目标是在 $O(\operatorname{polylog} n)$ 比特空间内近似计算核心统计量，与卷七第 4 章的 Count-Sketch 直接衔接。

> [!IMPORTANT] 定理 8.24（三大核心流式草图：AMS $F_2$、Flajolet–Martin/HyperLogLog 与 Count-Min 草图）
> 设流式有界整数频率向量 $f=(f_1,\dots,f_n)\in{\mathbb{Z}}^n$ 满足累计更新规模 $\sum_t|\Delta_t|\le\operatorname{poly}(n)$，记第 $k$ 阶频率矩 $F_k\coloneqq\sum_{i:f_i\neq 0}|f_i|^k$，特别地 $F_0=|\mathrm{supp}(f)|$ 为不同元素数，$F_1=\|f\|_1$，$F_2=\|f\|_2^2$。
>
> 1. **AMS（Alon–Matias–Szegedy）$F_2$ 估计器**：在任意有界整数增删流上，取 $4$-重独立 Rademacher 哈希函数 $\sigma:[n]\to\{-1,+1\}$（仅需 $O(\log n)$ 比特随机种子，如有限域上三次随机多项式），在线维护占 $O(\log n)$ 比特的线性草图 $Z\coloneqq\sum_{i=1}^n \sigma(i)f_i\in{\mathbb{Z}}$。则 $X\coloneqq Z^2$ 满足
>
> $$
> \mathbb{E}[X] = F_2, \qquad \operatorname{Var}(X) \le 2\,F_2^2. \tag{8.11}
> $$
>
>   并行维护 $t=O(\varepsilon^{-2})$ 组独立副本取均值、再对 $r=O(\log(1/\delta))$ 组均值取中位数，即以 $O(\varepsilon^{-2}\log(1/\delta)\log n)$ 比特空间在概率 $1-\delta$ 下给出 $F_2$ 的 $(1\pm\varepsilon)$-近似。
> 2. **Flajolet–Martin 与 HyperLogLog（$F_0$ 基数估计）**：在元素只增不删的仅插入流上，取输出位宽 $L\ge\lceil\log_2 n\rceil$、$L=O(\log n)$ 的理想均匀随机哈希函数 $h:[n]\to\{0,1\}^L$，维护流中出现元素的最大前导零位数 $M\coloneqq\max_{i:f_i>0}\rho(h(i))\in\{0,\dots,L\}$；由于最大值操作不可逆，该寄存器仅适用于仅插入流而不能处理将频率删回零的一般增删流。因 $F_0$ 个独立均匀二进制串的最大前导零期望约为 $\log_2 F_0$，故 $2^M$ 粗略刻画 $F_0$。**HyperLogLog** 将流按哈希前缀分入 $m$ 个桶，各桶记录剩余位串中首个 $1$ 的最大位置 $M_j$（从 $1$ 起数，余串全零时取余串长度加一，空桶记 $0$），以调和平均 $\widehat{F}_0\coloneqq\alpha_m m^2\bigl(\sum_{j=1}^m 2^{-M_j}\bigr)^{-1}$ 抑制极端值方差，每个寄存器仅需 $\lceil\log_2(L+1)\rceil=O(\log\log n)$ 比特，在桶数足够大、$F_0$ 远大于桶数且远小于哈希空间大小时，寄存器共占 $O(m\log\log n)$ 比特，相对标准误差约为 $1.04/\sqrt{m}$。
> 3. **Count-Min 草图（非负频次流点查询与重击者）**：设流在查询时刻的频率向量非负，即 $f\in{\mathbb{Z}}_{\ge 0}^n$，例如仅插入流或严格增删流。选取宽度 $w\coloneqq\lceil e/\varepsilon\rceil$、深度 $d\coloneqq\lceil\ln(1/\delta)\rceil$ 的二维整数计数表 $C\in{\mathbb{Z}}^{d\times w}$（共占 $O(\varepsilon^{-1}\log(1/\delta)\log n)$ 比特）及 $d$ 个独立两两独立哈希函数 $h_1,\dots,h_d:[n]\to[w]$；更新 $(i,\Delta)$ 时对每行 $r\in[d]$ 执行 $C[r,h_r(i)]\leftarrow C[r,h_r(i)]+\Delta$；查询 $f_i$ 时输出 $\hat{f}_i\coloneqq\min_{1\le r\le d} C[r,h_r(i)]$。则恒有 $\hat{f}_i\ge f_i$，且
>
> $$
> \mathbb{P}\!\bigl[\hat{f}_i \le f_i + \varepsilon\|f\|_1\bigr] \ge 1 - \delta. \tag{8.12}
> $$

**证明.** (1) 展开 $X=Z^2=\sum_i \sigma(i)^2 f_i^2 + \sum_{i\neq j}\sigma(i)\sigma(j)f_i f_j$。由 $\sigma(i)^2=1$ 及两两独立性 $\mathbb{E}[\sigma(i)\sigma(j)]=0$（$i\neq j$），得 $\mathbb{E}[X]=\sum_i f_i^2=F_2$。再展开四阶矩 $X^2=\sum_{i,j,k,\ell}\sigma(i)\sigma(j)\sigma(k)\sigma(\ell)f_i f_j f_k f_\ell$：由 $4$-重独立性，凡含奇数次某下标的项期望皆为零，唯留 $i=j=k=\ell$（和为 $\sum_i f_i^4$）及下标两两配对的 $3$ 种方式（和为 $3\sum_{i\neq j}f_i^2 f_j^2$）。故

$$
\begin{aligned}
\operatorname{Var}(X) &= \mathbb{E}[X^2] - (\mathbb{E}[X])^2 \\
  &= \Bigl(\sum_i f_i^4 + 3\sum_{i\neq j}f_i^2 f_j^2\Bigr)
    - \Bigl(\sum_i f_i^4 + \sum_{i\neq j}f_i^2 f_j^2\Bigr) \\
  &= 2\sum_{i\neq j} f_i^2 f_j^2 \le 2\,F_2^2.
\end{aligned}
$$

对 $t=\lceil 8/\varepsilon^2\rceil$ 份独立副本取平均使方差降至 $\le \frac{1}{4}\varepsilon^2 F_2^2$，由 Chebyshev 不等式单组误差超 $\varepsilon F_2$ 概率至多 $1/4$；再取 $r=O(\log(1/\delta))$ 组中位数并用 Chernoff 界即将失败概率压至 $\le\delta$。

(3) 因全部 $f_j\ge 0$，每行计数 $C[r,h_r(i)] = f_i + \sum_{j\neq i} f_j\mathbf{1}_{h_r(j)=h_r(i)}\ge f_i$，故 $\hat{f}_i\ge f_i$ 恒成立。记第 $r$ 行碰撞误差 $E_r\coloneqq C[r,h_r(i)]-f_i\ge 0$。由两两独立性 $\mathbb{P}[h_r(j)=h_r(i)]=1/w$，有 $\mathbb{E}[E_r]=\frac{1}{w}\sum_{j\neq i} f_j \le \frac{\|f\|_1}{w}\le \frac{\varepsilon}{e}\|f\|_1$。由 Markov 不等式，$\mathbb{P}[E_r > \varepsilon\|f\|_1] \le \frac{\mathbb{E}[E_r]}{\varepsilon\|f\|_1} \le e^{-1}$。各行独立，故 $\mathbb{P}[\hat{f}_i > f_i+\varepsilon\|f\|_1] = \prod_{r=1}^d \mathbb{P}[E_r>\varepsilon\|f\|_1] \le e^{-d}\le \delta$。（若频率可为负，可改用卷七第 4 章的 Count-Sketch。每行宽度取足够大的常数倍 $\varepsilon^{-2}$，更新与查询都乘以该行对应的随机符号 $\sigma_r(i)$，再对各行估计取中位数，可将点查询误差控制在 $\varepsilon\|f_{\mathrm{tail}}\|_2$ 内，其中尾部去掉了绝对值最大的 $\lceil\varepsilon^{-2}\rceil$ 项。） $\blacksquare$

> [!WARNING] 拟阵交与在线随机化的两类常见误区
> 1. **误将拟阵交当作拟阵而直接套用贪心**：单个图拟阵或划分拟阵上贪心精确最优，但二者的交集一般丧失增广公理（如例 8.4 的三边路径匹配，以及第 8.4 节中顺序贪心卡在 $4$ 条边的彩虹森林）。必须引入交换有向图中的最短增广路才能恢复全局最优性。
> 2. **混淆盲对手与自适应对手**：定理 8.20 的 $\frac{e}{e-1}$ 界以及随机分页的 $O(\ln k)$ 界仅对*盲对手*成立；若对手可实时观察算法的随机淘汰结果再发出下一请求（自适应在线对手），则随机分页无法突破确定性下界 $k$。

## 8.4 算法实现：Rust 拟阵交彩虹生成树与对偶截检验

本节用零外部依赖的 Rust 2021 实现定理 8.6 的 Edmonds 拟阵交算法，求边着色无向图 $G=(V,E)$ 的最大彩虹森林（图拟阵 $M_1$ 与颜色划分拟阵 $M_2$ 之交），并同步输出无增广路时的对偶截 $U=E\setminus R$，逐项核验强对偶恒等式 $|I^*|=r_1(U)+r_2(E\setminus U)$，再以全子集暴力枚举交叉验证。程序同时测试两张 $6$ 顶点图：

1. **实例 A（存在彩虹生成树）**：顺序贪心因先选走关键色边而卡在大小 $4$，拟阵交通过交换图增广路找到大小 $5$ 的完整彩虹生成树；
2. **实例 B（不存在彩虹生成树）**：最大彩虹森林仅含 $4$ 条边，算法自动给出阻塞截 $U$（恰为内部三角形 $3$ 条边），满足 $r_1(U)=2$、$r_2(E\setminus U)=2$，给出“不可能存在 $5$-边彩虹生成树”的机器可验证证书。

### Rust Edmonds 拟阵交求解器：彩虹生成树与对偶截证书

```rust
use std::collections::VecDeque;

#[derive(Clone, Copy)]
struct Edge { u: usize, v: usize, color: usize }

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x { p[x] = p[p[x]]; x = p[x]; }
    x
}

// 图拟阵 $M_1$ 秩函数: 森林最大边数 = 点数 - 连通分量数
fn rank_graphic(n: usize, edges: &[Edge], mask: &[bool])
    -> usize
{
    let mut p: Vec<usize> = (0..n).collect();
    let mut r = 0usize;
    for (i, e) in edges.iter().enumerate() {
        if mask[i] {
            let ru = find(&mut p, e.u);
            let rv = find(&mut p, e.v);
            if ru != rv { p[ru] = rv; r += 1; }
        }
    }
    r
}

// 划分拟阵 $M_2$ 秩函数: 选中边集含有的不同颜色数
fn rank_color(nc: usize, edges: &[Edge], mask: &[bool])
    -> usize
{
    let mut seen = vec![false; nc];
    for (i, e) in edges.iter().enumerate() {
        if mask[i] { seen[e.color] = true; }
    }
    seen.into_iter().filter(|&b| b).count()
}

fn in_m1(n: usize, es: &[Edge], sel: &[bool]) -> bool {
    let cnt = sel.iter().filter(|&&b| b).count();
    rank_graphic(n, es, sel) == cnt
}

fn in_m2(nc: usize, es: &[Edge], sel: &[bool]) -> bool {
    let cnt = sel.iter().filter(|&&b| b).count();
    rank_color(nc, es, sel) == cnt
}

// Edmonds 拟阵交: 返回 (最大公共独立集, 对偶截 $U$)
fn matroid_intersection(n: usize, nc: usize, es: &[Edge])
    -> (Vec<bool>, Vec<bool>)
{
    let m = es.len();
    let mut cur = vec![false; m];
    loop {
        let mut x1 = vec![false; m];
        let mut x2 = vec![false; m];
        for i in 0..m {
            if !cur[i] {
                cur[i] = true;
                x1[i] = in_m1(n, es, &cur);
                x2[i] = in_m2(nc, es, &cur);
                cur[i] = false;
            }
        }
        let mut adj = vec![Vec::<usize>::new(); m];
        for y in 0..m {
            if !cur[y] { continue; }
            for x in 0..m {
                if cur[x] { continue; }
                cur[y] = false;
                cur[x] = true;
                if in_m1(n, es, &cur) { adj[y].push(x); }
                if in_m2(nc, es, &cur) { adj[x].push(y); }
                cur[x] = false;
                cur[y] = true;
            }
        }
        // 从 $X_1$ 出发多源 BFS 寻找最短增广路至 $X_2$
        let mut vis = vec![false; m];
        let mut prev = vec![None::<usize>; m];
        let mut q = VecDeque::new();
        for i in 0..m {
            if x1[i] { vis[i] = true; q.push_back(i); }
        }
        let mut target = None;
        while let Some(u) = q.pop_front() {
            if x2[u] { target = Some(u); break; }
            for &v in &adj[u] {
                if !vis[v] {
                    vis[v] = true;
                    prev[v] = Some(u);
                    q.push_back(v);
                }
            }
        }
        if let Some(mut v) = target {
            loop {
                cur[v] = !cur[v];
                match prev[v] {
                    Some(u) => v = u,
                    None => break,
                }
            }
        } else {
            let u = vis.iter().map(|&b| !b).collect();
            return (cur, u);
        }
    }
}

fn greedy_order(n: usize, nc: usize, es: &[Edge]) -> usize {
    let mut sel = vec![false; es.len()];
    for i in 0..es.len() {
        sel[i] = true;
        if !(in_m1(n, es, &sel) && in_m2(nc, es, &sel)) {
            sel[i] = false;
        }
    }
    sel.into_iter().filter(|&b| b).count()
}

fn brute_max(n: usize, nc: usize, es: &[Edge]) -> usize {
    let m = es.len();
    let mut best = 0usize;
    let mut sel = vec![false; m];
    for mask in 0..(1usize << m) {
        let cnt = mask.count_ones() as usize;
        if cnt <= best { continue; }
        for i in 0..m { sel[i] = ((mask >> i) & 1) == 1; }
        if in_m1(n, es, &sel) && in_m2(nc, es, &sel) {
            best = cnt;
        }
    }
    best
}

fn run_case(name: &str, n: usize, nc: usize, es: &[Edge]) {
    let (sol, cut_u) = matroid_intersection(n, nc, es);
    let cmp: Vec<bool> = cut_u.iter().map(|&b| !b).collect();
    let sz = sol.iter().filter(|&&b| b).count();
    let r1 = rank_graphic(n, es, &cut_u);
    let r2 = rank_color(nc, es, &cmp);
    let gr = greedy_order(n, nc, es);
    let bf = brute_max(n, nc, es);
    assert!(in_m1(n, es, &sol) && in_m2(nc, es, &sol));
    assert_eq!(sz, r1 + r2);
    assert_eq!(sz, bf);
    let ids: Vec<usize> = (0..es.len())
        .filter(|&i| sol[i]).collect();
    let u_ids: Vec<usize> = (0..es.len())
        .filter(|&i| cut_u[i]).collect();
    println!("{}: |I*|={}, greedy={}, brute={}",
             name, sz, gr, bf);
    println!("  I*={:?}", ids);
    println!("  U={:?}", u_ids);
    println!("  r1(U)={} + r2(E\\U)={} = {}",
             r1, r2, r1 + r2);
}

fn mk(u: usize, v: usize, c: usize) -> Edge {
    Edge { u, v, color: c }
}

fn main() {
    let case_a = [
        mk(0, 1, 0), mk(1, 2, 1), mk(0, 2, 2),
        mk(2, 3, 3), mk(3, 4, 0), mk(4, 5, 4),
        mk(0, 3, 1), mk(1, 4, 3), mk(2, 5, 4),
    ];
    let case_b = [
        mk(0, 1, 0), mk(1, 2, 1), mk(0, 2, 2),
        mk(2, 3, 3), mk(3, 4, 4), mk(4, 5, 3),
        mk(1, 3, 4), mk(0, 4, 3), mk(2, 5, 4),
    ];
    run_case("CaseA", 6, 5, &case_a);
    run_case("CaseB", 6, 5, &case_b);
}
```

**实际运行输出与解读**：

```text
CaseA: |I*|=5, greedy=4, brute=5
  I*=[1, 2, 3, 4, 5]
  U=[0, 1, 2, 3, 4, 5, 6, 7, 8]
  r1(U)=5 + r2(E\U)=0 = 5
CaseB: |I*|=4, greedy=4, brute=4
  I*=[0, 1, 3, 4]
  U=[0, 1, 2]
  r1(U)=2 + r2(E\U)=2 = 4
```

在实例 A 中，朴素顺序贪心先拿走色 $0$ 的边 $0$ 导致无路可换、仅得 $4$ 条边，而 Edmonds 拟阵交通过增广路换出边 $0$、补入边 $2$ 与边 $4$，精确求得 $5$-边彩虹生成树 $[1,2,3,4,5]$ 并与全量暴力枚举一致。在实例 B 中，算法终止时自动抽出对偶截 $U=\{0,1,2\}$（恰好是前 $3$ 个顶点上的三角形边集）：其图拟阵秩为 $r_1(U)=2$，而补集 $E\setminus U$ 虽然含 $6$ 条边却仅用到颜色 $3,4$ 从而 $r_2(E\setminus U)=2$，因此 $r_1(U)+r_2(E\setminus U)=4=|I^*|$ 严密证明了任何算法都不可能在该图上构造出 $5$-边彩虹生成树。

> [!NOTE] 多维视角与跨卷贯通：从独立性公理到连续凸化与在线博弈
> 本章将离散组合结构与连续几何方法紧密结合：
>
> 1. **代数与图论接口**：拟阵抽离了卷四向量空间线性无关与第 7 章图论无圈性的共同公理骨架；Edmonds 拟阵交定理将第 7 章的 König 定理与二分图增广路推广为任意两类独立性约束的统一对偶框架。
> 2. **凸分析与优化接口**：Lovász 延拓把离散次模性精确刻画为连续凸性，使得卷十第 11–12 章的凸优化与次梯度工具可直接用于离散组合极小化；而最大割 SDP 松弛与随机超平面舍入则与卷十第 11 章的半正定规划一脉相承。
> 3. **难度理论与博弈接口**：UGC 通过第 14 章的 PCP 定理和第 5 章的布尔函数 Fourier 分析刻画了顶点覆盖与最大割的精确近似阈值；而在线竞争分析中的最坏序列标尺，将在第 9 章与卷十第 12 章中进一步演化为面向固定最优专家的“无悔学习”标尺。

## 本章习题

1. **8.1** **[基础]**  设有限全域 $U$ 上给定子集族 $A_1,\dots,A_m\subseteq U$，定义覆盖函数 $f(S)\coloneqq\bigl|\bigcup_{i\in S} A_i\bigr|$（$S\subseteq [m]$）。证明 $f$ 是归一化单调次模函数；进而构造一个 $m=3, k=2$ 的具体算例，使基数贪心所得覆盖数为最优值的 $5/6$，并与定理 8.12 在 $k=2$ 处的保证 $1-(1-1/2)^2=3/4$ 对照。
2. **8.2** **[基础]**  设 $E=\{1,2\}$，归一化集合函数 $f$ 满足 $f(\emptyset)=0,\ f(\{1\})=a,\ f(\{2\})=b,\ f(\{1,2\})=c$。显式写出其 Lovász 延拓 $\hat{f}(x_1,x_2)$ 在 $[0,1]^2$ 上的分段线性表达式，并直接检验：$\hat{f}$ 在 $[0,1]^2$ 上凸当且仅当 $a+b\ge c$。
3. **8.3** **[进阶]**  考虑单位时长截止期排程问题：有 $n$ 个任务 $J=\{1,\dots,n\}$，每个任务占用 $1$ 个时段，具有截止时刻 $d_j\in{\mathbb{N}}_+$ 与收益 $w_j\ge 0$。记 $D_t\coloneqq\{j\in J : d_j\le t\}$，称任务子集 $S\subseteq J$ 可行当且仅当对一切 $t\ge 1$ 均有 $|S\cap D_t|\le t$。证明全体可行子集族 $\mathcal{I}$ 构成 $J$ 上的拟阵（重点验证增广公理），并说明为何按收益降序贪心必得最大总收益。
4. **8.4** **[进阶]**  将定理 8.14 推广至**加权集合覆盖**问题：给定元素集 $U$ 与带非负权 $w_j\ge 0$ 的子集族 $S_1,\dots,S_m\subseteq U$，满足 $\bigcup_j S_j=U$，且每个元素 $e\in U$ 至多属于 $f$ 个子集。写出 LP 松弛与对偶，设计原始-对偶算法，并证明其输出覆盖的总权不超过 $f\cdot\mathrm{OPT}$。
5. **8.5** **[挑战]**  考虑离散滑雪租赁问题：每日租金 $1$，购买价格为正整数 $B\ge 2$，按定义 8.18 的严格竞争比衡量性能。(1) 证明确定性策略“前 $B-1$ 天租赁，第 $B$ 天购买”的严格竞争比恰为 $2-1/B$，且任何确定性在线策略的严格竞争比均不小于 $2-1/B$；(2) 设随机策略以概率 $p_j = c\left(1-\frac{1}{B}\right)^{B-j}$（$j=1,\dots,B$）在第 $j$ 天购买，求出归一化常数 $c$ 并证明该随机策略在盲对手下的严格竞争比恰为 $\bigl(1-(1-1/B)^B\bigr)^{-1}\xrightarrow{B\to\infty}\frac{e}{e-1}$。
6. **8.6** **[编程]**  编写自包含 Python 程序（固定随机种子），实现缓存容量 $k$ 下的确定性 `LRU`、`FIFO`、随机标记算法 `Marking` 以及离线最优 Belady 策略 `OPT`。分别在：(a) $k+1$ 页循环对抗序列，(b) 阶段性局部突发随机序列（全域 $2k$ 页）上，对 $k=4$ 与 $k=8$ 实测各算法缺页数与经验竞争比，验证确定性 $k$ 下界与随机标记算法的对数级优势。
