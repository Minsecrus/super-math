# 第 13 章 计数复杂度与代数复杂度

> [!TIP] 从判定存在性到精确计数与代数结构
> 在经典计算复杂度中，判定问题只追问“是否存在至少一个合法解”，而计数问题追问“合法解究竟有多少个”。二者之间的鸿沟远超直观预期，并自然引出三条贯通组合、随机化与代数的理论主线：
>
> 1. **判定易而计数难**：判断二分图是否存在完美匹配属于 $\mathsf{P}$（第 7 章的增广路算法即可在多项式时间解决），但计算其完美匹配总数——即零一矩阵的积和式——是 $\sharpP$-完全的。进一步地，Toda 定理表明单次计数预言机查询即足以判定整个多项式层级 $\mathsf{PH}$ 中的任意语言。
> 2. **精确困难与近似可解**：精确计数虽与 $\mathsf{PH}$ 匹敌，许多组合计数问题却允许完全多项式时间随机近似方案（FPRAS）。通过自归约树上的伸缩乘积，近似计数与几乎均匀采样在多项式时间内彼此等价；对析取范式（DNF）计数，巧妙的并集覆盖采样可直接突破指数级稀疏障碍。
> 3. **行列式与积和式的代数分野**：将组合计数的布尔量词替换为域上的形式加法与乘法，便进入算术电路世界。行列式 $\det$ 属于多项式规模代数类 $\mathsf{VP}$，而在特征不为 $2$ 的域上，积和式 $\operatorname{perm}$ 是 $\mathsf{VNP}$-完全的；二者的唯一形式差别仅在于符号因子 $\mathrm{sgn}(\pi)$。借助 Schwartz–Zippel 引理与 Tutte 矩阵，随机多项式恒等检验反过来为一般图完美匹配提供了简洁的随机与并行算法。

## 13.1 $\sharpP$、Valiant 积和式完全性与 Toda 定理

判定类 $\mathsf{NP}$ 关注验证者是否接受至少一个见证串，而将“存在量词”改为“对全部见证求和”，便得到计数复杂度类 $\sharpP$。

> [!NOTE] 定义 13.1（$\sharpP$ 复杂度类、计数预言机与归约）
> 函数 $f:\{0,1\}^*\to{\mathbb{N}}$ 属于**计数类 $\sharpP$**，若存在多项式 $p$ 与确定性多项式时间图灵机（验证者）$V$，使得对任意输入 $x\in\{0,1\}^*$ 均有
>
> $$
> f(x) = \bigl|\bigl\{y\in\{0,1\}^{p(|x|)} : V(x,y)=1\bigr\}\bigr|.
> $$
>
> 这里强制见证串取固定长度 $p(|x|)$，以杜绝填充导致的重复计数。
>
> 1. 称函数 $f$ **保数归约**（parsimonious reduction）至 $g$，若存在多项式时间可计算函数 $h$ 使 $f(x)=g(h(x))$。
> 2. 记 $\mathsf{P}^{\sharpP}$ 为配备**计数预言机**（每步可向某个 $\sharpP$ 函数提问并读取精确整数值）的多项式时间确定性判定类；类似地，记 $\mathsf{FP}^{\sharpP}$ 为对应的函数类。称 $g\in\sharpP$ 为**$\sharpP$-完全**的，若对一切 $f\in\sharpP$ 均有 $f\in\mathsf{FP}^{g}$（即多项式时间图灵归约）。

将确定性验证器在固定输入 $x$ 上的计算展开为电路，保留完整见证串 $y$ 作为输入变量。对每个门施加双向等价的 Tseitin 约束，并强制输出为真。这样，每个合法见证恰有一种辅助变量赋值，无效见证则没有。取扇入至多为 $2$ 的与、或、非门，所得子句宽度至多为 $3$，短子句可重复文字补齐。因此计算布尔公式满足赋值个数的问题 $\mathsf{\#SAT}$ 乃至 $\mathsf{\#3SAT}$ 在保数归约下均是 $\sharpP$-完全的。然而 $\sharpP$-完全性并不要求对应的判定问题本身困难，矩阵的积和式便是最著名的例证。

> [!NOTE] 定义 13.2（积和式、有向圈覆盖与完美匹配）
> 设 $R$ 为含幺交换环，$A=(a_{ij})_{1\le i,j\le n}\in R^{n\times n}$。定义 $A$ 的**积和式**（permanent）为
>
> $$
> \operatorname{perm}(A) \coloneqq \sum_{\pi\in S_n} \prod_{i=1}^{n} a_{i,\pi(i)}.
> $$
>
> 若将 $A$ 视作二分图 $G=(L,R,E)$（$|L|=|R|=n$）的双邻接零一矩阵，则 $\operatorname{perm}(A)$ 恰好等于 $G$ 的**完美匹配**总数。等价地，若将 $A$ 视作带权有向图 $D=(V,E,w)$（允许自环）的加权邻接矩阵，则每个置换 $\pi\in S_n$ 对应一个入度与出度均为 $1$ 的生成子图（即不相交有向圈的并，称为**圈覆盖**，cycle cover），其权定义为各边权之积 $\prod_{i=1}^n a_{i,\pi(i)}$，故 $\operatorname{perm}(A)$ 等于 $D$ 全部圈覆盖的权之和。

按定义直接展开积和式需要 $O(n\cdot n!)$ 次算术运算。借助第 1 章的布尔子集格容斥原理，可将阶乘代价压缩至单指数级。

> [!IMPORTANT] 定理 13.3（Ryser 容斥公式）
> 对任意含幺交换环 $R$ 上的 $n\times n$ 矩阵 $A=(a_{ij})$，成立
>
> $$
> \operatorname{perm}(A)
>   = \sum_{S\subseteq [n]} (-1)^{n-|S|}
>     \prod_{i=1}^{n}\Bigl(\sum_{j\in S} a_{ij}\Bigr). \tag{13.1}
> $$
>
> 按 Gray 码顺序遍历全部非空子集 $S\subseteq [n]$，可用 $O(n 2^n)$ 次环上加乘法精确计算 $\operatorname{perm}(A)$。

**证明.** 对每个子集 $S\subseteq [n]$，将内层乘积按分配律完全展开为全部映射 $f:[n]\to S$ 之和：

$$
\prod_{i=1}^{n}\Bigl(\sum_{j\in S} a_{ij}\Bigr)
  = \sum_{f:[n]\to S} \prod_{i=1}^{n} a_{i,f(i)}.
$$

代入 (13.1) 右端并交换求和顺序，对任意函数 $f:[n]\to [n]$ 记其像集为 $T\coloneqq\mathrm{im}(f)\subseteq [n]$。则单项式 $\prod_{i=1}^n a_{i,f(i)}$ 的总系数为

$$
\sum_{T\subseteq S\subseteq [n]} (-1)^{n-|S|}
  = \sum_{k=0}^{n-|T|} \binom{n-|T|}{k} (-1)^{n-|T|-k}
  = (1-1)^{n-|T|}.
$$

当 $T\subsetneq [n]$ 时，上式恒为 $0$；仅当 $T=[n]$（即 $f$ 为满射，等价于 $f\in S_n$）时，上式等于 $1$。由此右端精确化简为 $\sum_{\pi\in S_n}\prod_{i=1}^n a_{i,\pi(i)}=\operatorname{perm}(A)$。

至于复杂度优化，沿 $n$ 位反射二进制 Gray 码遍历 $2^n-1$ 个非空子集时，相邻两步仅插入或删除唯一一列 $j^*$。维护长度 $n$ 的行和数组 $r_i=\sum_{j\in S} a_{ij}$，每步只需用 $n$ 次加减更新 $r_i\leftarrow r_i\pm a_{i,j^*}$，再用 $n-1$ 次乘法求出 $\prod_{i=1}^n r_i$，总算术代价为 $O(n 2^n)$。 $\blacksquare$

尽管零一积和式的判定问题（二分图完美匹配）可在多项式时间内求解，其计数问题却处于 $\sharpP$ 的最难顶端。

> [!IMPORTANT] 定理 13.4（Valiant 积和式完全性定理）
> 计算零一矩阵的积和式 $\operatorname{perm}$ 是 $\sharpP$-完全问题。

**证明.** 显然给定零一矩阵 $A$ 与候选置换 $\pi\in S_n$，验证 $\prod_i a_{i,\pi(i)}=1$ 只需多项式时间，故零一 $\operatorname{perm}\in\sharpP$。下将 $\mathsf{\#3SAT}$ 多项式时间图灵归约至零一 $\operatorname{perm}$，分两阶段构造。

*第一阶段：归约至小整数权有向图圈覆盖*。给定含 $n$ 个变量与 $m$ 个子句的 3CNF 公式 $\varphi$（不失一般性设每子句恰含 $3$ 个文字），构造带权有向图 $G'$（边权取自 $\{-1,0,1,2,3\}$），使 $\operatorname{perm}(G') = 4^{3m}\cdot\#\varphi$。该图由三类部件拼装：

- **变量部件**由两个有向圈组成，它们只共享一个无自环的基点。真圈与假圈各有至少一个专属顶点，每个专属顶点都带自环，所有弧权均为 $1$。将变量 $x_i$ 的正文字各次出现分别标在真圈的不同圈弧上，负文字各次出现同理标在假圈上，这些标记弧称为外边。覆盖基点必须选定一个完整的圈，另一圈的专属顶点只能走自环。因此两种圈覆盖分别表示 $x_i=1$ 和 $x_i=0$，各有权 $+1$。
- **子句部件**：每个 3-文字子句对应一个由 $4$ 个顶点 $\{v_1,v_2,v_3,v_4\}$ 构成的权 $+1$ 有向小图：三个顶点 $v_1,v_2,v_3$ 各带一条*外边*自环 $e_j=(v_j,v_j)$（逐一对应子句的 $3$ 个文字），枢纽点 $v_4$ 不带自环；内部有向弧由双向星边 $(v_4,v_j),(v_j,v_4)$（$j\in\{1,2,3\}$）以及严格递增弧 $(v_1,v_2),(v_1,v_3),(v_2,v_3)$ 组成。下面逐一核验外边选中子集 $S\subseteq\{e_1,e_2,e_3\}$ 的全部 $2^3=8$ 种情形：记未被外边覆盖的顶点集为 $T\coloneqq\{v_j : e_j\notin S\}$。若 $S=\{e_1,e_2,e_3\}$，则 $T=\emptyset$，余下孤立点 $v_4$ 无自环，不存在任何圈覆盖；若 $S$ 为任意真子集，则 $T=\{v_{i_1},\dots,v_{i_k}\}$（$i_1<\cdots<i_k,\ 1\le k\le 3$）非空。因 $T$ 内部仅有下标严格递增的弧而无环，任何覆盖 $T\cup\{v_4\}$ 的有向圈必经 $v_4$，而 $v_4$ 出入度均为 $1$，故只存在唯一一个沿递增序穿过 $T$ 的单圈 $v_4\to v_{i_1}\to\cdots\to v_{i_k}\to v_4$，其权精确为 $+1$。
- **异或（XOR）耦合部件**：对子句中每个文字出现，用异或部件将对应变量轨道的外边 $(u,u')$ 与子句部件的外边 $(v,v')$ 耦合；对上述子句自环外边 $e_j=(v_j,v_j)$ 即取 $v=v'=v_j$，将原自环替换为入弧 $v_j\to 4$ 与出弧 $1\to v_j$。该部件由 $4$ 个内部顶点构成，加权邻接矩阵为

$$
W = \begin{pmatrix}
      0 & 1 & -1 & -1 \\
      1 & -1 & 1 & 1 \\
      0 & 1 & 1 & 2 \\
      0 & 1 & 3 & 0
    \end{pmatrix}, \tag{13.2}
$$

  其中路径 $u\to 1\rightsquigarrow 4\to u'$ 对应原边 $(u,u')$，路径 $v\to 4\rightsquigarrow 1\to v'$ 对应原边 $(v,v')$。直接核验 $W$ 的 $6$ 个关键子式积和式（记 $W_{-I,-J}$ 为删去行集 $I$ 与列集 $J$ 后的子阵）：

$$
\begin{aligned}
\operatorname{perm}(W) &= 0, &
    \operatorname{perm}(W_{-\{1,4\},-\{1,4\}}) &= 0, \\
    \operatorname{perm}(W_{-1,-1}) &= 0, &
    \operatorname{perm}(W_{-4,-4}) &= 0, \\
    \operatorname{perm}(W_{-4,-1}) &= 4, &
    \operatorname{perm}(W_{-1,-4}) &= 4.
\end{aligned}
$$

  这意味着：跨接伪路径以及两条边全选或全不选的圈覆盖总权皆精确抵消为 $0$；仅当两条耦合边中*恰有一条*被选用时，对总圈覆盖权贡献因子 $4$。

由此，按异或部件的外部接法汇总后，总权非零的接法必在每个文字耦合处满足“子句外边未选 $\iff$ 变量对应文字取真”。结合子句部件必须至少漏掉一条外边的性质，这些接法连同变量圈的选择与 $\varphi$ 的满足赋值一一对应，且因共有 $3m$ 个异或耦合部件，每个满足赋值恰好贡献 $4^{3m}$，故 $\operatorname{perm}(G')=4^{3m}\cdot\#\varphi$。

*第二阶段：化为非负零一矩阵*。设 $G'$ 有 $N$ 个顶点（$N=\operatorname{poly}(n,m)$）。先将权为 $2,3$ 的正边替换为对应条数的平行边；对每条平行边插入一个带权 $1$ 自环的细分顶点即可消除重边而不改变圈覆盖总权。为消去权 $-1$，注意 $G'$ 边权绝对值至多为 $3$，故 $|\operatorname{perm}(G')|\le 3^N N! < 2^{L-1}$（取 $L\coloneqq N^2+2$ 即可对所有 $N\ge 2$ 成立）。将图中每条权 $-1$ 的边替换为权 $2^L$ 的边，再把每条权 $2^L$ 的边拆成 $L$ 条串联的权 $2$ 边（每个中间串联顶点附权 $1$ 自环），并将每条权 $2$ 边化为两条细分平行边，便在多项式规模内得到无权简单有向图（即零一矩阵）$A$。因为 $2^L\equiv -1\pmod{2^L+1}$，有

$$
\operatorname{perm}(A) \equiv \operatorname{perm}(G') \pmod{2^L+1}.
$$

向零一积和式预言机查询 $\operatorname{perm}(A)$，将其模 $2^L+1$ 归约到对称剩余系 $[-2^{L-1}, 2^{L-1}]$ 即唯一恢复 $\operatorname{perm}(G')$，再除以 $4^{3m}$ 便得 $\#\varphi$。 $\blacksquare$

#### 例 13.5（判定易而计数难的反差：匹配与 $\mathsf{2SAT}$）

1. **二分图完美匹配**：判定是否存在完美匹配可在 $O(|E|\sqrt{|V|})$ 时间内解决（$\in\mathsf{P}$），但由定理 13.4，计算一般二分图的完美匹配数 $\operatorname{perm}(A)$ 是 $\sharpP$-完全的，而计算行列式 $\det(A)$ 仅需多项式时间。以去对角全一阵 $A=J_n-I_n$ 为例，尽管该特例的积和式对应错排数 $D_n=n!\sum_{k=0}^n(-1)^k/k!$ 且仍可借简短递推高效求出，但其阶乘级增长已与行列式 $\det(J_n-I_n)=(-1)^{n-1}(n-1)$ 的线性量级形成鲜明对照。
2. **2-可满足性**：判定 2CNF 公式可满足性仅需在蕴涵图中求强连通分量（线性时间，$\in\mathsf{P}$）；但 $\mathsf{\#2SAT}$ 乃至单调 $\mathsf{\#2SAT}$（等价于计算一般无向图的独立集个数）均是 $\sharpP$-完全的。

对任意 $L\in\mathsf{NP}$，令 $f(x)$ 为其验证者在输入 $x$ 上接受的见证串数。则 $f\in\sharpP$，且 $x\in L$ 当且仅当 $f(x)>0$。因此一次计数查询就能判定 $L$，即 $\mathsf{NP}\subseteq\mathsf{P}^{\sharpP}$。Toda 定理将这一包含关系推广到整个多项式层级 $\mathsf{PH}=\bigcup_{c\ge 1}\Sigma_c^p$（见第 11 章）。证明的关键是奇偶计数类 $\oplus\mathsf{P}$ 与随机唯一化技术。

> [!NOTE] 定义 13.6（奇偶类 $\oplus\mathsf{P}$ 与奇偶量词）
> 语言 $L$ 属于**$\oplus\mathsf{P}$**（Parity-$\mathsf{P}$），若存在非确定性多项式时间图灵机 $M$，使 $x\in L$ 当且仅当 $M(x)$ 的接受路径数为奇数。对布尔公式 $\phi(x)$（$x\in\{0,1\}^n$），定义**奇偶量词** $\bigoplus_{x}\phi(x)$ 为真当且仅当 $\#\phi$ 为奇数；相应完全问题记为 $\oplus\mathsf{SAT}$。

$\oplus\mathsf{P}$ 具有极佳的代数封闭性：对变量不相交的公式 $\phi(x),\psi(y)$，定义

$$
(\phi\cdot\psi)(x,y) \coloneqq \phi(x)\land\psi(y),
$$

$$
(\phi+\psi)(z_0,z) \coloneqq \bigl(\neg z_0\land \phi(z)\bigr)\lor\bigl(z_0\land\psi(z)\bigr)
$$

（不足位处用固定赋值对齐），则 $\#(\phi\cdot\psi)=\#\phi\cdot\#\psi$ 且 $\#(\phi+\psi)=\#\phi+\#\psi$；特别地，令 $\phi+1$ 表示加一个恰有唯一解的平凡公式，有 $\#(\phi+1)=\#\phi+1$。于是 $\oplus$ 量词下的合取、否定与析取分别可合并为单一 $\oplus$ 量词：

$$
\Bigl(\bigoplus_x\phi\Bigr)\land\Bigl(\bigoplus_y\psi\Bigr) \iff \bigoplus_{x,y}(\phi\cdot\psi),
  \qquad
  \neg\Bigl(\bigoplus_x\phi\Bigr) \iff \bigoplus_{x,z}(\phi+1).
$$

> [!IMPORTANT] 引理 13.7（Valiant–Vazirani 唯一化引理）
> 设 $\mathcal{H}_{n,k}$ 为从 $\{0,1\}^n$ 到 $\{0,1\}^k$ 的两两独立哈希函数族（例如 $\mathbb{F}_2$ 上仿射映射 $h_{A,b}(x)=Ax+b$，$A\in\mathbb{F}_2^{k\times n}, b\in\mathbb{F}_2^k$）。对任意非空子集 $S\subseteq\{0,1\}^n$，若 $k\in\{2,\dots,n+1\}$ 满足 $2^{k-2}\le |S|\le 2^{k-1}$，则
>
> $$
> \mathbb{P}_{h\sim\mathcal{H}_{n,k}}\!\Bigl[\bigl|\{x\in S : h(x)=0^k\}\bigr|=1\Bigr]
>   \ge \frac{3}{16} > \frac{1}{8}. \tag{13.3}
> $$

**证明.** 记 $p\coloneqq2^{-k}$，对每个 $x\in S$ 令示性事件 $E_x\coloneqq\{h(x)=0^k\}$，记 $N\coloneqq\sum_{x\in S}\mathbf{1}_{E_x}$。由两两独立性，对一切 $x\in S$ 有 $\mathbb{P}(E_x)=p$，对一切 $x\neq x'$ 有 $\mathbb{P}(E_x\cap E_{x'})=p^2$。由 Bonferroni 容斥下界与并集上界，

$$
\mathbb{P}(N\ge 1) \ge \sum_{x\in S}\mathbb{P}(E_x) - \sum_{\{x,x'\}\subseteq S}\mathbb{P}(E_x\cap E_{x'})
  = |S|p - \binom{|S|}{2}p^2,
$$

$$
\mathbb{P}(N\ge 2) \le \sum_{\{x,x'\}\subseteq S}\mathbb{P}(E_x\cap E_{x'})
  = \binom{|S|}{2}p^2.
$$

两式相减并记 $\mu\coloneqq|S|p\in\bigl[\tfrac14, \tfrac12\bigr]$，得

$$
\begin{aligned}
\mathbb{P}(N=1)
  &= \mathbb{P}(N\ge 1) - \mathbb{P}(N\ge 2) \\
  &\ge |S|p - 2\binom{|S|}{2}p^2
   = |S|p - |S|(|S|-1)p^2 \\
  &\ge \mu(1-\mu)
   \ge \frac{1}{4}\cdot\frac{3}{4} = \frac{3}{16}.
\end{aligned}
$$

（当 $|S|=1$ 时，$\binom{1}{2}=0$ 且 $\mu\in\{\tfrac14,\tfrac12\}$，不等式同样成立。） $\blacksquare$

由于任何非空解集 $S\subseteq\{0,1\}^n$ 必对某个 $k\in\{2,\dots,n+1\}$ 满足 $2^{k-2}\le |S|\le 2^{k-1}$，均匀随机猜测 $k$ 并附加线性约束 $h(x)=0^k$，即可使不可满足公式解数保持为 $0$，而可满足公式以至少 $\frac{3}{16n}>\frac{1}{8n}$ 的概率化为解数恰为 $1$（从而为奇数）的公式。借此将 $\exists$ 逐层替换为随机 $\oplus$，再以多项式放大将模 $2$ 奇偶性提纯为模 $2^{m+1}$ 整数信号，即得 Toda 定理。

> [!IMPORTANT] 定理 13.8（Toda 定理）
> 多项式层级完全包含于配备计数预言机的多项式时间类：
>
> $$
> \mathsf{PH} \subseteq \mathsf{P}^{\sharpP}.
> $$
>
> 更强地，每个 $L\in\mathsf{PH}$ 均可通过对 $\mathsf{\#SAT}$ 预言机的*单次*查询在多项式时间内判定。

**证明.** 任取 $L\in\Sigma_c^p\subseteq\mathsf{PH}$，其输入 $x$ 可多项式时间规约为带 $c$ 层交替量词的布尔公式 $\Psi$（设各层变量总长 $\le n$）。证明分两步完成。

*第一步：随机归约 $\mathsf{PH}$ 至 $\oplus\mathsf{P}$（双侧有界误差归约）*。对存在量词子式 $\exists y\in\{0,1\}^\ell\,\phi(z,y)$，每轮 $j$ 对所有 $k=2,\ldots,\ell+1$ 分别独立抽取 $h_{j,k}\sim\mathcal{H}_{\ell,k}$，只需固定长度的随机带。若 $S_z\coloneqq\{y:\phi(z,y)=1\}$ 非空，由引理 13.7 至少有一个 $k$ 以不低于 $3/16$ 的概率孤立一个解。独立重复 $t$ 轮，令

$$
\theta(z) \coloneqq \bigvee_{j=1}^{t}\bigvee_{k=2}^{\ell+1}\bigoplus_{y}\bigl(\phi(z,y)\land (h_{j,k}(y)=0^k)\bigr).
$$

当 $S_z=\emptyset$ 时 $\theta(z)$ 恒为假；当 $S_z\neq\emptyset$ 时，全部 $t$ 次试验皆失败的概率至多 $(1-\frac{3}{16})^t \le e^{-3t/16}$。取 $t=\lceil \frac{16}{3}(n+\ln(10c))\rceil=\operatorname{poly}(n)$，按并集界可知以至少 $1-\frac{1}{10c}$ 的概率，对*所有* $z\in\{0,1\}^n$ 同时成立 $\theta(z)\equiv\exists y\,\phi(z,y)$。利用 $\oplus\mathsf{P}$ 对 $\neg,\land,\lor$ 的代数封闭性，可将 $t\ell$ 路析取 $\theta(z)$ 改写为单个 $\oplus$ 量词，进而把内层 $\forall$（经由 $\forall=\neg\exists\neg$，取反使单侧误差的方向反转）或 $\exists$ 逐层消去。对 $c$ 层交替量词归纳 $c$ 次后（$c$ 为常数，每次放大规模仅增多项式倍，总错误率至多 $c\cdot\frac{1}{10c}=\frac{1}{10}<\frac13$），得到多项式时间随机算法 $M(x,r)$（使用 $m=\operatorname{poly}(n)$ 个随机比特 $r\in\{0,1\}^m$）输出无量词公式 $\psi_{x,r}$，满足：

- 若 $x\in L$，则 $\mathbb{P}_r[\#\psi_{x,r}\equiv 1\pmod 2]\ge \tfrac23$；
- 若 $x\notin L$，则 $\mathbb{P}_r[\#\psi_{x,r}\equiv 1\pmod 2]\le \tfrac13$。

*第二步：Toda 多项式模幂放大与去随机化*。考察整系数正系数多项式

$$
P(y) \coloneqq 3y^4 + 4y^3. \tag{13.4}
$$

直接因式分解立得 $P(y)=y^3(3y+4)$ 与

$$
P(y)+1 = 3y^4+4y^3+1 = (y+1)^2(3y^2-2y+1).
$$

由此对任意整数 $k\ge 1$ 均成立倍增同余：

$$
y\equiv 0\pmod{2^k} \implies P(y)\equiv 0\pmod{2^{2k}},
$$

$$
y\equiv -1\pmod{2^k} \implies P(y)\equiv -1\pmod{2^{2k}}.
$$

对任意布尔公式 $\tau$，利用公式和与积运算定义 $\mathcal{T}(\tau)\coloneqq3\tau^4+4\tau^3$，则 $\#\mathcal{T}(\tau)=P(\#\tau)$，且 $\mathcal{T}(\tau)$ 的规模至多为 $|\tau|$ 的常数倍（设 $\le C|\tau|$）。从 $\psi_0\coloneqq\psi_{x,r}$ 出发迭代 $s\coloneqq\lceil\log_2(m+1)\rceil$ 次得 $\psi^*_{x,r}\coloneqq\mathcal{T}^s(\psi_{x,r})$，其规模至多 $C^s|\psi_{x,r}|=\operatorname{poly}(m)|\psi_{x,r}|=\operatorname{poly}(n)$，且因初始奇偶性等价于模 $2^1$ 落在 $\{0,-1\}$，经 $s$ 次平方放大后满足：

$$
\begin{aligned}
\#\psi_{x,r}\equiv 0\pmod 2 &\implies \#\psi^*_{x,r}\equiv 0\pmod{2^{m+1}}, \\
  \#\psi_{x,r}\equiv 1\pmod 2 &\implies \#\psi^*_{x,r}\equiv -1\pmod{2^{m+1}}.
\end{aligned}
$$

最后，把赋值串 $u$ 补齐到统一长度并检查所有补位为零，将“输入 $(r,u)$ 并求值 $\psi^*_{x,r}(u)$”这一确定性多项式时间过程经保数 Cook–Levin 变换编码为单个公式 $\Theta_x(r,u,v)$（每个满足的 $(r,u)$ 对应唯一辅助串 $v$），使其总解数等于

$$
\#\Theta_x = \sum_{r\in\{0,1\}^m} \#\psi^*_{x,r}.
$$

记 $K \coloneqq \bigl|\{r\in\{0,1\}^m : \#\psi_{x,r}\equiv 1\pmod 2\}\bigr|\in\{0,1,\dots,2^m\}$，则无论 $x\in L$ 否皆有

$$
\#\Theta_x \equiv -K \pmod{2^{m+1}}.
$$

由于 $0\le K\le 2^m < 2^{m+1}$，只需向 $\mathsf{\#SAT}$ 预言机查询一次 $\#\Theta_x$，取 $-\#\Theta_x$ 模 $2^{m+1}$ 在 $\{0,1,\dots,2^{m+1}-1\}$ 中的唯一代表元即精确还原整数 $K$。当 $x\in L$ 时 $K\ge\frac23\cdot 2^m$，当 $x\notin L$ 时 $K\le\frac13\cdot 2^m$，故检验 $K > 2^{m-1}$ 即可确定性判定 $x\in L$。 $\blacksquare$

## 13.2 近似计数、自归约采样等价与 DNF 计数

既然 $\sharpP$-完全问题的精确计算极大概率不存在多项式时间算法，一个自然退路是允许以高概率输出受控的相对误差估计。

> [!NOTE] 定义 13.9（FPRAS 与 FPAUS）
> 设 $f:\{0,1\}^*\to{\mathbb{N}}$ 为计数函数，对应关系 $R\subseteq\{0,1\}^*\times\{0,1\}^*$ 的见证集记作 $W(x)\coloneqq\{y : (x,y)\in R\}$，即 $f(x)=|W(x)|$。
>
> 1. 称随机算法 $\mathcal{A}$ 为 $f$ 的**完全多项式时间随机近似方案**（FPRAS），若对任意输入 $x$ 与误差参数 $\varepsilon>0$，$\mathcal{A}(x,\varepsilon)$ 在 $\operatorname{poly}(|x|, 1/\varepsilon)$ 时间内输出 $\widehat{Z}$ 并满足
>
> $$
> \mathbb{P}\Bigl[(1-\varepsilon)f(x) \le \widehat{Z} \le (1+\varepsilon)f(x)\Bigr] \ge \frac{3}{4}.
> $$
>
>   （注：若只需将失败率压至 $\delta$，独立运行 $O(\log(1/\delta))$ 次取中位数即可，参见第 14 章的 Chernoff 放大；当 $f(x)=0$ 时成功意味着输出 $0$。）
> 2. 称随机算法 $\mathcal{S}$ 为 $R$ 的**完全多项式时间几乎均匀采样器**（FPAUS），若对任意满足 $W(x)\neq\emptyset$ 的输入 $x$ 及 $\varepsilon>0$，$\mathcal{S}(x,\varepsilon)$ 在 $\operatorname{poly}(|x|, \log(1/\varepsilon))$ 时间内输出见证或失败符号 $\bot$，输出分布 $\mu$ 与 $W(x)$ 上均匀分布 $U_{W(x)}$ 的全变差距离满足
>
> $$
> d_{\mathrm{TV}}(\mu, U_{W(x)}) \coloneqq \frac{1}{2}\Bigl(\mu(\bot)+\sum_{y\in W(x)}\Bigl|\mu(y)-\frac{1}{|W(x)|}\Bigr|\Bigr) \le \varepsilon.
> $$

在众多组合计数问题中（如 $\mathsf{\#SAT}$、图着色、二分图完美匹配、$\mathsf{\#DNF}$），解集结构天然具备按变量或边逐步展开的树状递归分解。

> [!NOTE] 定义 13.10（自归约关系）
> 多项式平衡且多项式时间可验证的关系 $R$ 称为**自归约**（self-reducible）的，若存在多项式时间可计算规则：对每个非平凡实例 $x$（深度 $m(x)\le\operatorname{poly}(|x|)$），能将其见证集无交划分为 $k\le\operatorname{poly}(|x|)$ 个子问题实例的见证集（常取二元分支 $k=2$，对应固定某变量为 $0$ 或 $1$），即
>
> $$
> W(x) \cong \bigsqcup_{b=1}^{k} W(x_b),
> $$
>
> 其中见证对应关系可双向多项式时间计算，子实例深度严格递减，树上各实例长度均受原输入长度的多项式所界。深度为 $0$ 时可在多项式时间内判空或给出唯一见证。

对自归约问题，近似计数与几乎均匀采样本质上是同一枚硬币的两面。

> [!IMPORTANT] 定理 13.11（Jerrum–Valiant–Vazirani（JVV）等价定理）
> 设关系 $R$ 是自归约的（为简明计设二元分支 $k=2$，深度至多 $m=\operatorname{poly}(|x|)$）。则 $|W(x)|$ 存在 FPRAS 当且仅当 $R$ 存在 FPAUS。

**证明.** *方向一：近似计数 $\implies$ 几乎均匀采样*。给定 FPRAS $\mathcal{A}$ 与目标偏差 $\varepsilon\in(0,1)$，设非空见证集 $W(x)$ 对应自归约树深度 $m\ge 1$（若 $m=0$ 则直接输出唯一见证）。若提前到达叶，可把单支延长至第 $m$ 层。估计值统一截断到非负数。关键在于仅向 $\mathcal{A}$ 请求与 $\varepsilon$ 无关的相对精度 $\eta\coloneqq\frac{1}{8m}$，而将 $\varepsilon$ 仅放入对数级的失败率与独立重复轮数中，配合叶端拒绝采样抵消路径权值偏差。

首先以相对精度 $\eta=\frac{1}{8m}$、失败率 $\delta_0\coloneqq\frac{\varepsilon}{4}$ 调用放大后的 $\mathcal{A}(x)$ 得根节点估计 $\widehat{Z}_{\mathrm{root}}$，并设定全局阈值 $M\coloneqq\frac{1}{2\widehat{Z}_{\mathrm{root}}}$（若 $\widehat{Z}_{\mathrm{root}}\le 0$ 则输出 $\bot$）。单次*路径—拒绝试验*按如下步骤执行：从根 $x^{(0)}=x$ 出发，维护路径分支概率累乘值 $P\leftarrow 1$；在第 $t$ 层面对子实例 $x^{(t)}_0, x^{(t)}_1$，以相对精度 $\eta=\frac{1}{8m}$、失败率 $\delta'\coloneqq\frac{\varepsilon}{8m}$ 调用放大后的 $\mathcal{A}$ 得估计值 $\widehat{Z}_0, \widehat{Z}_1$（若 $\widehat{Z}_0+\widehat{Z}_1=0$ 则本轮拒绝并返回 $\bot$），以概率 $\widehat{q}_b\coloneqq\widehat{Z}_b/(\widehat{Z}_0+\widehat{Z}_1)$ 选定分支 $b_t\in\{0,1\}$，更新 $x^{(t+1)}\coloneqq x^{(t)}_{b_t}$ 与 $P\leftarrow P\cdot\widehat{q}_{b_t}$。抵达深度 $0$ 的叶节点后，若其不含合法见证则返回 $\bot$；否则记该唯一见证为 $y\in W(x)$，若 $P\ge M$ 则以精确概率 $M/P\in(0,1]$ 接受并输出 $y$，若 $P<M$ 则拒绝并返回 $\bot$。

分析单次试验的输出分布：固定根估计在好事件内的任一取值，记该事件为 $E_{\mathrm{root}}\coloneqq\{\widehat{Z}_{\mathrm{root}}\in[(1-\eta)|W(x)|,(1+\eta)|W(x)|]\}$（其概率至少为 $1-\frac{\varepsilon}{4}$）。固定任意叶解 $y\in W(x)$，将沿通向 $y$ 的唯一路径上全部至多 $2m$ 次 $\mathcal{A}$ 调用的随机带记作 $\omega$，则条件于 $\omega$ 时该轮抵达 $y$ 的概率恰为路径累乘值 $P_\omega(y)$，经拒绝步骤后输出 $y$ 的条件概率为 $M\cdot\mathbf{1}_{P_\omega(y)\ge M}$。对 $\omega$ 取期望立得

$$
p_y \coloneqq \mathbb{P}\bigl[\text{单次试验输出 }y\bigr]
  = M\cdot\mathbb{P}_\omega\bigl[P_\omega(y)\ge M\bigr] \le M.
$$

另一方面，记 $\mathcal{G}_y$ 为沿通向 $y$ 的至多 $2m$ 次估计同时落在 $(1\pm\eta)$ 相对误差带内的好事件；由并集界有 $\mathbb{P}_\omega(\mathcal{G}_y)\ge 1-2m\delta'=1-\frac{\varepsilon}{4}$。在 $\mathcal{G}_y$ 上，每步真实转移概率 $q_{b_t}=|W(x^{(t+1)})|/|W(x^{(t)})|$ 满足 $\widehat{q}_{b_t}\ge \frac{1-\eta}{1+\eta}\,q_{b_t}$，沿至多 $m$ 步作望远镜乘积并由 Bernoulli 不等式得

$$
\begin{aligned}
P_\omega(y)
  &\ge \left(\frac{1-\eta}{1+\eta}\right)^m \frac{1}{|W(x)|} \\
  &\ge (1 - 2m\eta)\frac{1}{|W(x)|}
   = \frac{3}{4\,|W(x)|}.
\end{aligned}
$$

而在 $E_{\mathrm{root}}$ 上有 $M = \frac{1}{2\widehat{Z}_{\mathrm{root}}} \le \frac{1}{2(1-\eta)|W(x)|}\le\frac{4}{7\,|W(x)|} < \frac{3}{4\,|W(x)|}$，故 $\mathcal{G}_y$ 必然蕴含 $P_\omega(y)\ge M$，从而对每个 $y\in W(x)$ 均有 $M(1-\frac{\varepsilon}{4})\le p_y\le M$。由此单轮接受总概率满足

$$
\begin{aligned}
p_{\mathrm{acc}} \coloneqq \sum_{y\in W(x)} p_y
  &\ge |W(x)|M\Bigl(1-\frac{\varepsilon}{4}\Bigr) \\
  &\ge \frac{1}{2(1+\eta)}\cdot\frac{3}{4}
   \ge \frac{4}{9}\cdot\frac{3}{4} = \frac{1}{3}.
\end{aligned}
$$

记条件于接受时的输出分布为 $\tilde{\mu}(y)\coloneqq p_y/p_{\mathrm{acc}}$。因 $p_{\mathrm{acc}}\le |W(x)|M$，对一切 $y\in W(x)$ 皆有 $\tilde{\mu}(y)\ge\frac{1-\varepsilon/4}{|W(x)|}$，故其全变差距离满足

$$
\begin{aligned}
d_{\mathrm{TV}}(\tilde{\mu}, U_{W(x)})
  &= \sum_{y\in W(x)}\max\!\Bigl(0,\ \frac{1}{|W(x)|}-\tilde{\mu}(y)\Bigr) \\
  &\le \frac{\varepsilon}{4}.
\end{aligned}
$$

最后独立重复上述试验至多 $K\coloneqq\lceil 3\ln(4/\varepsilon)\rceil$ 次并输出首次接受的见证（全部拒绝则输出 $\bot$）：在 $E_{\mathrm{root}}$ 下全部拒绝的概率至多 $(1-p_{\mathrm{acc}})^K\le e^{-K/3}\le\frac{\varepsilon}{4}$。累加根失败、全部拒绝与条件分布偏差三项贡献，总全变差距离至多 $\frac{\varepsilon}{4}+\frac{\varepsilon}{4}+\frac{\varepsilon}{4}=\frac{3}{4}\varepsilon<\varepsilon$。要用有限随机位实现上述有理概率，可将每个二选一决策中第一项的概率向下截到小数点后 $\lceil\log_2(4K(m+1)/\varepsilon)\rceil$ 个二进制位，仍用原概率计算 $P$。至多 $K(m+1)$ 次决策与理想过程可共用随机数，发生分歧的概率至多 $\varepsilon/4$。因所有 FPRAS 调用均取精度 $\eta=\frac{1}{8m}=\operatorname{poly}(|x|)^{-1}$ ，指定的失败概率上界为 $\varepsilon/4$ 或 $\varepsilon/(8m)$，单次调用耗时 $\operatorname{poly}(|x|,\log(1/\varepsilon))$，总轮数 $K=O(\log(1/\varepsilon))$，故全算法在 $\operatorname{poly}(|x|,\log(1/\varepsilon))$ 时间内运行，构成严格的 FPAUS。

*方向二：几乎均匀采样 $\implies$ 近似计数*。给定 FPAUS $\mathcal{S}$ 与目标相对误差 $\varepsilon\in(0,1)$。若 $m=0$，直接返回叶计数。记定义 13.9(2) 对非空实例保证的多项式运行时间上界为 $T(|x|,\log(1/\eta))$。首先进行*判空检测*：独立运行 $3$ 次 $\mathcal{S}(x, 1/4)$，每次若超过时间界 $T(|x|,\log 4)$ 则强制截断中止，并用关系 $R$ 的多项式时间验证器检验输出 $y$ 是否满足 $(x,y)\in R$。若 $3$ 次均未获合法见证则直接返回 $0$。若 $W(x)=\emptyset$，任何输出皆无法通过验证，算法以概率 $1$ 返回精确值 $0$；若 $W(x)\neq\emptyset$，单次运行返回合法见证的概率至少 $1-1/4=3/4$，故误判为空的概率至多 $(1/4)^3=\frac{1}{64}$。

当判空检测找到合法见证（从而确知 $W(x)\neq\emptyset$）后，沿自归约树向下构造一条“重分支”链 $x=x^{(0)}, x^{(1)},\dots,x^{(m)}$，使终叶 $|W(x^{(m)})|=1$。记 $p_t \coloneqq |W(x^{(t+1)})|/|W(x^{(t)})|$，由望远镜恒等式立得

$$
|W(x)| = \prod_{t=0}^{m-1} \frac{|W(x^{(t)})|}{|W(x^{(t+1)})|} = \prod_{t=0}^{m-1} p_t^{-1}. \tag{13.5}
$$

关键难点在于：若某步选入极小分支（$p_t\ll 1$），用随机采样估计 $p_t$ 的相对方差将显著增大。为此在每层 $t$ 以时间界 $T(|x^{(t)}|,\log(1/\eta))$ 截断调用精度 $\eta\coloneqq\frac{\varepsilon}{16m}$ 的 $\mathcal{S}(x^{(t)}, \eta)$ 独立抽取 $N\coloneqq\lceil 1200\,m^2\varepsilon^{-2}\ln(32m)\rceil=\operatorname{poly}(m,1/\varepsilon)$ 个样本，经自归约分解规则与验证器统计落入左支 $W(x^{(t)}_0)$ 与右支 $W(x^{(t)}_1)$ 的合法样本频率 $\widehat{p}_{t,0}, \widehat{p}_{t,1}$，分母均为 $N$。若本层没有合法样本则输出 $0$，否则*主动选择频率较大者*作为下一节点 $x^{(t+1)}$（记 $\widehat{p}_t\coloneqq\max(\widehat{p}_{t,0},\widehat{p}_{t,1})$）。在条件 $W(x^{(t)})\neq\emptyset$ 下，采样分布落入两支的真实概率 $p'_{t,b}$ 满足 $|p'_{t,b}-p_{t,b}|\le\eta=\frac{\varepsilon}{16m}$；由 Hoeffding 不等式与并集界，以至少 $1-4\exp\!\bigl(-2N(\frac{\varepsilon}{48m})^2\bigr)\ge 1-\frac{1}{8m}$ 的概率，两支同时满足 $|\widehat{p}_{t,b}-p'_{t,b}|\le\frac{\varepsilon}{48m}$，从而 $|\widehat{p}_{t,b}-p_{t,b}|\le\frac{\varepsilon}{12m}$。由此较大经验分支的真实比例必满足 $p_t\ge\frac12-\frac{\varepsilon}{6m}\ge\frac13>0$（保证下一层 $W(x^{(t+1)})\neq\emptyset$ 归纳成立），且 $\frac{\varepsilon}{12m}\le\frac{\varepsilon}{4m}p_t$，即 $(1-\frac{\varepsilon}{4m})p_t\le\widehat{p}_t\le(1+\frac{\varepsilon}{4m})p_t$。对判空检测与全部 $m$ 层取并集界，全过程同时成功的概率至少为 $1-\frac{1}{64}-m\cdot\frac{1}{8m}=\frac{55}{64}>\frac34$，此时

$$
\widehat{Z} \coloneqq \prod_{t=0}^{m-1} \widehat{p}_t^{-1}
  \in \Bigl[\Bigl(1+\frac{\varepsilon}{4m}\Bigr)^{-m}|W(x)|,\ \Bigl(1-\frac{\varepsilon}{4m}\Bigr)^{-m}|W(x)|\Bigr],
$$

利用 $(1\pm\frac{\varepsilon}{4m})^{-m}\in [1-\varepsilon, 1+\varepsilon]$ 即证 $\widehat{Z}$ 为 FPRAS。 $\blacksquare$

尽管 $\mathsf{\#SAT}$ 连常数因子近似都是 $\mathsf{NP}$-困难的（若能将 $0$ 与 $\ge 1$ 区分开即解 $\mathsf{SAT}$），析取范式（DNF）的可满足性判定却平凡属于 $\mathsf{P}$，而其精确计数 $\mathsf{\#DNF}$ 在多项式时间图灵归约下仍是 $\sharpP$-完全的（因为 $\neg\text{DNF}=\text{CNF}$，故 $\#\text{DNF}(\Phi)=2^n-\#\text{CNF}(\neg\Phi)$）。针对 $\mathsf{\#DNF}$，Karp–Luby–Madras 算法巧妙绕过了直接均匀采样的稀疏陷阱。

> [!IMPORTANT] 定理 13.12（Karp–Luby–Madras DNF 计数 FPRAS）
> 设 $\Phi = C_1\lor C_2\lor\cdots\lor C_m$ 是 $n$ 个布尔变量上的 DNF 公式，每个合取子句 $C_i$ 不含互补文字且恰含 $\ell_i$ 个互异文字。对任意 $\varepsilon\in(0,1)$ 与 $\delta\in(0,1/2]$，存在时间复杂度 $O\!\bigl(n m^2 \varepsilon^{-2}\log(1/\delta)\bigr)$（以随机整数抽样和字运算计）的 FPRAS，以至少 $1-\delta$ 的概率输出 $|\mathrm{Sat}(\Phi)|$ 的 $(1\pm\varepsilon)$-近似值。

**证明.** 记 $S_i\coloneqq\{a\in\{0,1\}^n : a\models C_i\}$，则 $|S_i|=2^{n-\ell_i}$ 可精确算出，而目标是估计并集大小 $|\mathrm{Sat}(\Phi)|=\bigl|\bigcup_{i=1}^m S_i\bigr|$。若直接在全空间 $\{0,1\}^n$ 均匀抽样，当 $|\mathrm{Sat}(\Phi)|/2^n = 2^{-\Omega(n)}$ 时，样本命中率为指数级小，无法多项式收敛。

转而构造带标号的不交并空间

$$
U \coloneqq \bigl\{(i,a) : 1\le i\le m,\ a\in S_i\bigr\},
  \qquad
  |U| = \sum_{i=1}^{m} |S_i| = \sum_{i=1}^{m} 2^{n-\ell_i},
$$

以及其中由每个满足赋值的*最小满足子句编号*所构成的规范子集

$$
S \coloneqq \bigl\{(i,a)\in U : \forall j < i,\ a\notin S_j\bigr\}.
$$

显然每个 $a\in\mathrm{Sat}(\Phi)$ 唯一对应其首次被满足的 $(i^*(a), a)\in S$，故 $|S|=|\mathrm{Sat}(\Phi)|$。更重要的是，每个满足赋值至多属于全部 $m$ 个子句，从而 $|U|\le m|S|$，即命中率

$$
\rho \coloneqq \frac{|S|}{|U|} \in \Bigl[\frac{1}{m},\ 1\Bigr]
$$

获得了多项式倒数级下界。

算法独立执行 $N \coloneqq \bigl\lceil \frac{3m}{\varepsilon^2}\ln\frac{2}{\delta}\bigr\rceil$ 轮采样：每轮先按离散分布 $p_i = |S_i|/|U|$ 抽取子句编号 $i$，再将 $C_i$ 中的 $\ell_i$ 个文字置真、其余 $n-\ell_i$ 个变量独立均匀赋 $0/1$，得均匀样本 $(i,a)\in U$；随后检验是否对一切 $j<i$ 均有 $a\not\models C_j$，记示性结果为 $Y_t\in\{0,1\}$。令 $\widehat{\rho}\coloneqq\frac{1}{N}\sum_{t=1}^N Y_t$ 并输出 $\widehat{Z}\coloneqq|U|\widehat{\rho}$。因 $Y_t$ 独立同分布且 $\mathbb{E}[Y_t]=\rho\ge 1/m$，由乘性 Chernoff 界得

$$
\mathbb{P}\bigl(|\widehat{Z}-|S|| > \varepsilon|S|\bigr)
  = \mathbb{P}\bigl(|\widehat{\rho}-\rho| > \varepsilon\rho\bigr)
  \le 2\exp\!\left(-\frac{\varepsilon^2 N\rho}{3}\right)
  \le 2\exp\!\left(-\frac{\varepsilon^2 N}{3m}\right)
  \le \delta.
$$

单轮采样与检验代价为 $O(nm)$，总时间 $O(n m^2\varepsilon^{-2}\log(1/\delta))$。 $\blacksquare$

#### 例 13.13（自归约树的加权与无权采样偏差及 DNF 并集增益）

1. 考虑公式 $\psi(x,y,z)=(x\lor y)\land(\neg x\lor z)\land y$，它共有 $3$ 个满足赋值：$(0,1,0),(0,1,1)$（在 $x=0$ 支，计 $2$ 个）与 $(1,1,1)$（在 $x=1$ 支，计 $1$ 个）。按定理 13.11 的计数比例，第一步须以概率 $2/3$ 选 $x=0$（再等概率选 $z$）、以概率 $1/3$ 选 $x=1$（必选 $z=1$），三解概率均为 $1/3$。若误在两可满足分支间公平抛币，则 $(1,1,1)$ 的抽样概率升为 $1/2$，而另两解仅各占 $1/4$，产生无法通过加大样本量消除的系统偏差。
2. 考虑 $n=50$ 变量的 DNF 公式，含 $m=10$ 个宽度为 $40$ 的子句。全空间命中率至多 $10\cdot 2^{-40}\approx 9.1\times 10^{-12}$，朴素蒙特卡洛采样完全失效；而 KLM 算法在并集空间 $U$ 上的命中率 $\rho\ge 1/10$，取 $\delta=0.05$，上述界给出 $N=\lceil12000\ln 40\rceil=44267$ 次采样便可保证以至少 $95\%$ 的概率达到 $5\%$ 相对误差。

> [!WARNING] 保数归约失效与有限域形式零点混淆
> 1. **保持可满足性的归约未必保持解数**：经典 $\mathsf{NP}$-完全性归约常引入自由辅助变量或冗余分支，这虽不改变“解数是否非零”，却会使解数成倍扭曲甚至非单调变化。同样，对 $\mathsf{\#SAT}$ 这类判定本身 $\mathsf{NP}$-完全的问题，任何乘性近似比（哪怕 $2^n$ 倍）仍须区分 $0$ 与 $\ge 1$，故其不存在 FPRAS（除非 $\mathsf{NP}=\mathsf{RP}$）。
> 2. **形式零多项式不同于函数处处为零**：在有限域 $\mathbb{F}_q$ 上，多项式 $f(x)=x^q-x$ 在全部 $q$ 个域元素上取值均为 $0$，但作为形式多项式环 $\mathbb{F}_q[x]$ 中的元素非零。因此进行代数恒等检验时，采样点集 $S$ 的大小必须严格大于多项式总次数（必要时扩域至 $\mathbb{F}_{q^r}$）。

## 13.3 算术电路、恒等检验与 $\mathsf{VP}$ vs.\ $\mathsf{VNP}$

将布尔电路的 $\land,\lor,\neg$ 门替换为域 $\mathbb{F}$ 上的乘法 $\times$ 与加法 $+$ 门，便从布尔复杂度迈入代数复杂度。

> [!NOTE] 定义 13.14（算术电路与多项式恒等检验（PIT））
> 域 $\mathbb{F}$ 上的**算术电路** $\Phi$ 是一个有限有向无环图：入度为 $0$ 的节点标以变元 $x_1,\dots,x_n$ 或域常数 $c\in\mathbb{F}$；内部节点标以 $+$ 或 $\times$（可允许入边带域标量权）；唯一的出度为 $0$ 节点为输出门。电路的**规模** $s(\Phi)$ 为门与边总数，输出门按形式代数规则递归定义多元多项式 $f_\Phi\in\mathbb{F}[x_1,\dots,x_n]$。
>
> **多项式恒等检验**（PIT）问题给定算术电路 $\Phi$，判定 $f_\Phi$ 是否为*形式零多项式*（即所有单项式系数皆为 $0$）。若算法仅能将 $\Phi$ 视作求值黑盒，称为黑盒 PIT；若可读取电路内部拓扑，称为白盒 PIT。

由于反复平方 $d$ 次就能得到次数高达 $2^d$ 的多项式，例如特征零域上的 $(1+x)^{2^d}$ 已有 $2^d+1$ 项，直接展开系数完全不可行。然而只需在足够大的点集上作一次随机求值，即可高效判定多项式是否恒零。

> [!IMPORTANT] 引理 13.15（Schwartz–Zippel 引理）
> 设 $\mathbb{F}$ 为域，$P\in\mathbb{F}[x_1,\dots,x_n]$ 为总次数至多 $d$ 的非零多项式，$S\subseteq\mathbb{F}$ 为任意有限子集。若 $r_1,\dots,r_n$ 独立均匀地取自 $S$，则
>
> $$
> \mathbb{P}\bigl[P(r_1,\dots,r_n)=0\bigr] \le \frac{d}{|S|}. \tag{13.6}
> $$

**证明.** 对变元个数 $n$ 归纳。当 $n=1$ 时，域上次数 $\le d$ 的非零一元多项式至多有 $d$ 个根，故 $\mathbb{P}[P(r_1)=0]\le d/|S|$。

设结论对 $n-1$ 成立。将 $P$ 按末变量 $x_n$ 的幂次整理为

$$
P(x_1,\dots,x_n) = \sum_{j=0}^{k} P_j(x_1,\dots,x_{n-1})\,x_n^j,
$$

其中 $k=\deg_{x_n}(P)\ge 0$ 且首项系数 $P_k\in\mathbb{F}[x_1,\dots,x_{n-1}]$ 非零。因为 $P_k x_n^k$ 的总次数至多 $d$，必有 $\deg(P_k)\le d-k$。定义事件 $E_1\coloneqq\{P_k(r_1,\dots,r_{n-1})=0\}$ 与 $E_2\coloneqq\{P(r_1,\dots,r_n)=0\}$。由归纳假设，$\mathbb{P}(E_1)\le \frac{d-k}{|S|}$。条件于 $\neg E_1$，固定 $(r_1,\dots,r_{n-1})$ 后所得的 $x_n$ 一元多项式 $P(r_1,\dots,r_{n-1},x_n)$ 非零且次数恰为 $k$，由 $r_n$ 与先前抽样的独立性，它在 $S$ 中命中零点的概率满足 $\mathbb{P}(E_2\mid\neg E_1)\le \frac{k}{|S|}$。由全概率公式即得

$$
\mathbb{P}(E_2)
  \le \mathbb{P}(E_1) + \mathbb{P}(E_2\mid\neg E_1)\,\mathbb{P}(\neg E_1)
  \le \frac{d-k}{|S|} + \frac{k}{|S|}
  = \frac{d}{|S|}.
$$

归纳完成。 $\blacksquare$

若电路计算的多项式总次数 $\le d$，且抽样和各步域运算均可在多项式时间内完成，只需在大小 $|S|\ge 2d$ 的子集（或扩域）中随机抽点求值，便立得 PIT 的单侧误差 $\mathsf{coRP}$ 算法（恒零式必通过，非零式误判率 $\le 1/2$）。这一引理在图论中有重要应用：尽管将邻接矩阵的零一积和式直接换为行列式会因符号抵消漏掉匹配，但若为每条边赋予独立形式变元，反对称结构则能消去含奇圈的项，留下的每个偶圈覆盖都给出一个完美匹配。

> [!IMPORTANT] 定理 13.16（Tutte 矩阵刻画与随机完美匹配）
> 设 $G=(V,E)$ 为 $n$ 顶点简单无向图（$V=[n]$）。对每条边 $e=\{i,j\}\in E$（$i<j$）引入独立形式变元 $x_{ij}$，定义反对称的**Tutte 矩阵** $T_G(x)=(t_{ij})_{n\times n}$：
>
> $$
> t_{ij} \coloneqq \begin{cases}
>     x_{ij}, & \{i,j\}\in E \text{ 且 } i<j, \\
>     -x_{ji}, & \{i,j\}\in E \text{ 且 } i>j, \\
>     0, & \text{其他}.
>   \end{cases}
> $$
>
> 则作为 ${\mathbb{Z}}[\{x_e\}]$ 中的形式多项式，
>
> $$
> \det T_G(x) \not\equiv 0 \iff G \text{ 存在完美匹配}.
> $$
>
> 特别地，在特征不为 $2$ 且满足 $q\ge 2n$ 的有限域 $\mathbb{F}_q$ 上独立均匀代入边权并用高斯消元计算 $\det T_G(r)$，可给出一般图完美匹配判定的单侧误差随机多项式时间（乃至随机并行 $\mathsf{RNC}$）算法，漏检率至多 $n/q$。

**证明.** （$\Leftarrow$）若 $G$ 存在完美匹配 $M$（此时 $n$ 必为偶数），令 $x_e=1$（$e\in M$）而其余 $x_e=0$。适当同时置换行列后，$T_G$ 化为 $n/2$ 个 $2\times 2$ 块 $\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ 组成的分块对角阵，其行列式为 $1^{n/2}=1\neq 0$，故形式多项式 $\det T_G(x)\not\equiv 0$。

（$\Rightarrow$）按定义展开 $\det T_G(x)=\sum_{\pi\in S_n}\mathrm{sgn}(\pi)\prod_{i=1}^n t_{i,\pi(i)}$，每一项对应有向圈覆盖。若 $\pi$ 含不动点（$1$-圈），因对角元恒为 $0$，该项为 $0$。设 $\pi$ 含有长度 $\ge 3$ 的奇圈；选取包含最小顶点编号的奇圈 $C=(v_1\to v_2\to\cdots\to v_k\to v_1)$（$k$ 为奇数），定义对合映射 $\pi\mapsto\pi'$：仅将 $C$ 反向为 $(v_1\to v_k\to\cdots\to v_2\to v_1)$，其余圈保持不变。由于奇圈与其逆圈分解为相同奇偶性的对换乘积，故 $\mathrm{sgn}(\pi')=\mathrm{sgn}(\pi)$；但因 $T_G$ 反对称，反向该奇圈上的全部 $k$ 条有向边会引入符号因子 $(-1)^k=-1$。故 $\pi$ 与 $\pi'$ 对应的两项精确相消。

由此，展开式中仅余下全部由偶圈构成的置换 $\pi$。若 $\det T_G(x)\not\equiv 0$，必存在至少一个非零偶圈覆盖 $\pi$。在每个偶圈中交替选取奇数位置边，即得 $G$ 的一个完美匹配。最后，因 $\det T_G(x)$ 的总次数至多 $n$，且在 $\mathrm{char}(\mathbb{F}_q)\neq 2$ 上取上述 $0/1$ 赋值仍得 $1\neq 0$，由引理 13.15 立知随机代入后误判为 $0$ 的概率至多 $n/q$。 $\blacksquare$

若 $G=(L,R,E)$ 是 $|L|=|R|=n$ 的二分图，更可直接用 $n\times n$ **Edmonds 矩阵** $A_G(x)$（$(i,j)\in E$ 处填独立变元 $x_{ij}$，无边处填 $0$）：不同置换对应互异单项式，故甚至在特征 $2$ 下亦恒有 $\det A_G(x)\not\equiv 0\iff G$ 存在完美匹配。

以算术电路规模与多项式次数作为资源标尺，Valiant 建立了与 $\mathsf{P}$ vs.\ $\mathsf{NP}$ 平行的代数复杂度框架。

> [!NOTE] 定义 13.17（代数复杂度类 $\mathsf{VP}$、$\mathsf{VNP}$ 与 $p$-投影）
> 固定域 $\mathbb{F}$。考察多元多项式族 $f=\{f_n\}_{n\ge 1}$（$f_n\in\mathbb{F}[x_1,\dots,x_{v(n)}]$）：
>
> 1. 称 $f\in\mathsf{VP}_{\mathbb{F}}$，若存在多项式 $t(n)$ 使对一切 $n$，变元数 $v(n)$、总次数 $\deg(f_n)$ 及计算 $f_n$ 的最小算术电路规模均不超过 $t(n)$。
> 2. 称 $f\in\mathsf{VNP}_{\mathbb{F}}$，若存在多项式 $t(n)$ 与多项式族 $g=\{g_n\}\in\mathsf{VP}_{\mathbb{F}}$，使对一切 $n$ 均有
>
> $$
> f_n(x_1,\dots,x_{v(n)})
>     = \sum_{w\in\{0,1\}^{t(n)}} g_n(x_1,\dots,x_{v(n)}, w_1,\dots,w_{t(n)}).
> $$
> 3. 称多项式 $h$ 是 $f$ 的**投影**（projection），若 $h$ 可由 $f$ 将变元替换为域常数或 $h$ 的变元得到；若所需规模为 $n$ 的多项式界，称 $h$ 可通过**$p$-投影**归约到 $f$。

> [!IMPORTANT] 命题 13.18（行列式与积和式的代数定位）
> 固定域 $\mathbb{F}$，记 $\det_n(X)$ 与 $\operatorname{perm}_n(X)$ 分别为 $n\times n$ 形式变元矩阵的行列式与积和式族。则：
>
> 1. $\det\in\mathsf{VP}_{\mathbb{F}}$（无除法算术电路规模 $O(n^4)$），且 $\det$ 在拟多项式投影（规模 $n^{O(\log n)}$）下是 $\mathsf{VP}_{\mathbb{F}}$-难的；
> 2. $\operatorname{perm}\in\mathsf{VNP}_{\mathbb{F}}$，且当 $\mathrm{char}(\mathbb{F})\neq 2$ 时，$\operatorname{perm}$ 在 $p$-投影下是 $\mathsf{VNP}_{\mathbb{F}}$-完全的；
> 3. 当 $\mathrm{char}(\mathbb{F})=2$ 时，$-1=1$ 使符号因子消失，故 $\operatorname{perm}_n=\det_n\in\mathsf{VP}_{\mathbb{F}}$。

**证明.** (1) 对 $\det\in\mathsf{VP}_{\mathbb{F}}$，尽管经典高斯消元使用除法，但可利用闭步道（clow sequence）动态规划或 Samuelson–Berkowitz 特征多项式展开构造规模 $O(n^4)$ 的无除法算术电路。至于拟多项式投影的结论，引用算术电路平衡化定理和算术公式到行列式的投影定理。多项式规模、多项式次数的电路平衡后可展开为拟多项式规模的公式，再投影到相应规模的行列式。
(2) 为证 $\operatorname{perm}\in\mathsf{VNP}_{\mathbb{F}}$，可取 $t(n)=n$ 并借助 Ryser 公式 (13.1)，将列子集 $S$ 的示性向量记作 $w=(w_1,\dots,w_n)\in\{0,1\}^n$，写出

$$
\begin{aligned}
\operatorname{perm}_n(X) &= \sum_{w\in\{0,1\}^n} g_n(X, w), \\
  g_n(X, w) &\coloneqq \Bigl(\prod_{j=1}^n (2w_j - 1)\Bigr)
    \prod_{i=1}^n \Bigl(\sum_{j=1}^n x_{ij} w_j\Bigr).
\end{aligned}
$$

当 $w_j=0$ 时 $2w_j-1=-1$，当 $w_j=1$ 时 $2w_j-1=1$，故 $\prod_{j=1}^n(2w_j-1)=(-1)^{n-|S|}$，上式逐项还原 Ryser 公式。关于全部变元 $(X,w)$，内部多项式 $g_n(X,w)$ 显然具 $O(n^2)$ 规模算术电路：当 $\mathrm{char}(\mathbb{F})\neq 2$ 时，前积关于 $w$ 次数为 $n$、后积关于 $X$ 与 $w$ 次数各为 $n$，故 $g_n$ 总次数为 $3n$；当 $\mathrm{char}(\mathbb{F})=2$ 时前积恒为 $1$，总次数降为 $2n$。两种情形下总次数均不超过 $3n$，从而 $\{g_n\}\in\mathsf{VP}_{\mathbb{F}}$ 且 $\operatorname{perm}\in\mathsf{VNP}_{\mathbb{F}}$。进一步，当 $\mathrm{char}(\mathbb{F})\neq 2$ 时，这里直接引用 Valiant 的积和式完全性定理，它保证任意 $\mathsf{VNP}_{\mathbb{F}}$ 族都可通过 $p$-投影归约到 $\operatorname{perm}$。
(3) 在特征 $2$ 域上，$\mathrm{sgn}(\pi)\equiv 1$，故 $\operatorname{perm}_n$ 与 $\det_n$ 逐项相等。 $\blacksquare$

布尔复杂度与代数复杂度之间的结构对偶可概括为如下对照图：

![矢量示意图](./figures/tikz-1c17579b62.svg)

Kabanets–Impagliazzo 定理把去随机化与电路下界联系起来。若整数算术电路的 PIT 可在确定性多项式时间内解决，则 $\mathsf{NEXP}\not\subseteq\mathsf{P}/\mathsf{poly}$，或积和式没有多项式规模的整数算术电路。

#### 例 13.19（$K_{2,2}$ 随机行列式检验的精确漏检率）

对完全二分图 $K_{2,2}$，其 Edmonds 矩阵 $A=\left(\begin{smallmatrix}x_{11}&x_{12}\\x_{21}&x_{22}\end{smallmatrix}\right)$ 的行列式为 $x_{11}x_{22}-x_{12}x_{21}$（总次数 $d=2$）。在 $\mathbb{F}_q$ 上独立均匀填数时，矩阵可逆当且仅当第一列非零（$q^2-1$ 种）且第二列与第一列线性无关（$q^2-q$ 种），故非零概率恰为 $(1-q^{-2})(1-q^{-1})$。取 $q=5$ 时，全部 $5^4=625$ 种赋值中有 $480$ 种非零，精确漏检率为 $145/625=29/125=0.232$，严格低于引理 13.15 给出的通用上界 $2/5=0.4$。

## 13.4 算法实现：Rust Gray 码 Ryser 积和式与 Valiant 部件核验

本节以零外部依赖的 Rust 2021 实现定理 13.3 的 $O(n 2^n)$ Gray 码 Ryser 积和式算法，并在同一程序中完成三项交叉核验：

1. 与 $O(n!)$ 全排列展开在 $n\le 7$ 的错排矩阵上逐项比对，随后快速计算 $n=1,\dots,12$ 阶错排矩阵 $J_n-I_n$ 的积和式 $D_n$；
2. 精确检验定理 13.4 中 $4\times 4$ 异或部件矩阵 $W$（见 (13.2)）的全部 $6$ 个关键子式积和式，确认非合法配置精确抵消为 $0$ 而单边通过恰好贡献因子 $4$；
3. 计算 $6\times 6$ 行权为 $3$ 的循环零一矩阵的积和式（$\operatorname{perm}=20$，而其行列式 $\det=0$），演示二者在零一矩阵上的本质分歧。

### Rust Gray 码 Ryser 积和式与 Valiant 异或部件检验

```rust
// Gray 码 $O(n 2^n)$ Ryser 积和式(定理 14.3)
fn perm_ryser(a: &[Vec<i128>]) -> i128 {
    let n = a.len();
    if n == 0 { return 1; }
    let mut row_sum = vec![0i128; n];
    let mut prev_gray: usize = 0;
    let mut total: i128 = 0;
    let limit = 1usize << n;
    for step in 1..limit {
        let gray = step ^ (step >> 1);
        let diff = gray ^ prev_gray;
        let col = diff.trailing_zeros() as usize;
        let add = (gray & diff) != 0;
        let mut prod: i128 = 1;
        for i in 0..n {
            if add { row_sum[i] += a[i][col]; }
            else { row_sum[i] -= a[i][col]; }
            prod *= row_sum[i];
        }
        let k = gray.count_ones() as usize;
        if (n - k) % 2 == 0 { total += prod; }
        else { total -= prod; }
        prev_gray = gray;
    }
    total
}

// 暴力全排列积和式(用于小规模交叉验证)
fn perm_brute(a: &[Vec<i128>]) -> i128 {
    fn rec(a: &[Vec<i128>], r: usize, used: usize) -> i128 {
        let n = a.len();
        if r == n { return 1; }
        let mut s = 0i128;
        for c in 0..n {
            if (used >> c) & 1 == 0 && a[r][c] != 0 {
                s += a[r][c] * rec(a, r + 1, used | (1 << c));
            }
        }
        s
    }
    rec(a, 0, 0)
}

fn submatrix(
    a: &[Vec<i128>], drop_r: &[usize], drop_c: &[usize]
) -> Vec<Vec<i128>> {
    let mut out = Vec::new();
    for (i, row) in a.iter().enumerate() {
        if drop_r.contains(&i) { continue; }
        let r: Vec<i128> = row.iter().enumerate()
            .filter(|(j, _)| !drop_c.contains(j))
            .map(|(_, &v)| v).collect();
        out.push(r);
    }
    out
}

fn main() {
    // 1. 错排矩阵 J - I 的积和式与递推 D(n) 核对
    let mut der_rec = vec![1i128, 0];
    for n in 2..=12 {
        let prev = der_rec[n - 1] + der_rec[n - 2];
        der_rec.push((n as i128 - 1) * prev);
    }
    let mut der_ryser = Vec::new();
    for n in 1..=12 {
        let mat: Vec<Vec<i128>> = (0..n).map(|i| {
            (0..n).map(|j| i128::from(i != j)).collect()
        }).collect();
        let p = perm_ryser(&mat);
        assert_eq!(p, der_rec[n]);
        if n <= 7 { assert_eq!(p, perm_brute(&mat)); }
        der_ryser.push(p);
    }
    println!("D(1..8): {:?}", &der_ryser[..8]);
    println!("D(9..12): {:?}", &der_ryser[8..]);

    // 2. Valiant 4x4 异或部件矩阵全部 6 个关键子式核验
    let w: Vec<Vec<i128>> = vec![
        vec![0,  1, -1, -1],
        vec![1, -1,  1,  1],
        vec![0,  1,  1,  2],
        vec![0,  1,  3,  0],
    ];
    let p_none = perm_ryser(&w);
    let p_both = perm_ryser(&submatrix(&w, &[0, 3], &[0, 3]));
    let p_c1 = perm_ryser(&submatrix(&w, &[0], &[0]));
    let p_c2 = perm_ryser(&submatrix(&w, &[3], &[3]));
    let p_e1 = perm_ryser(&submatrix(&w, &[3], &[0]));
    let p_e2 = perm_ryser(&submatrix(&w, &[0], &[3]));
    assert_eq!((p_none, p_both, p_c1, p_c2), (0, 0, 0, 0));
    assert_eq!((p_e1, p_e2), (4, 4));
    println!("XOR none={} both={} cross=({},{})",
             p_none, p_both, p_c1, p_c2);
    println!("XOR only_e1={} only_e2={}", p_e1, p_e2);

    // 3. 3-正则 6 阶二分图(K33 扩为 C12 弦图)对比
    let g: Vec<Vec<i128>> = (0..6).map(|i| {
        (0..6).map(|j| {
            let d = (j + 6 - i) % 6;
            if d <= 2 { 1 } else { 0 }
        }).collect()
    }).collect();
    let pg = perm_ryser(&g);
    assert_eq!(pg, perm_brute(&g));
    println!("3-reg 6x6 circulant perm={}", pg);
}
```

**实际运行输出与解读**：

```text
D(1..8): [0, 1, 2, 9, 44, 265, 1854, 14833]
D(9..12): [133496, 1334961, 14684570, 176214841]
XOR none=0 both=0 cross=(0,0)
XOR only_e1=4 only_e2=4
3-reg 6x6 circulant perm=20
```

Gray 码更新使 $n=12$ 阶错排矩阵只需 $2^{12}-1=4095$ 步便精确算出 $D_{12}=176\,214\,841$（而暴力展开需考察 $12!=479\,001\,600$ 个置换）。更重要的是，对矩阵 (13.2) 的 $6$ 组子式检验直观验证了 Valiant 异或部件的符号抵消性质：不选边、双选边与两条跨接伪路径的积和式皆精确为 $0$，而仅选单边时恰好给出权重 $4$。至于行权为 $3$ 的 $6\times 6$ 循环零一阵（每行在 $j\equiv i, i+1, i+2\pmod 6$ 处取 $1$），其完美匹配数为 $20$，而容易验证其行列式恰为 $0$（第 $1,4$ 行与第 $2,5$ 行和相等），再次凸显行列式与积和式在零一矩阵上的本质分歧。

> [!NOTE] 多维视角与跨卷贯通：容斥、抽样与代数恒等
> 1. **与组合反演和谱图论的贯通**：Ryser 公式是第 1 章布尔格 Möbius 反演在矩阵上的直接体现；而 $\operatorname{perm}$ 的随机近似计数（非负矩阵积和式的 Jerrum–Sinclair–Vigoda FPRAS）依赖第 6 章的图谱导率与卷十第 15 章的 Markov 链快速混合技术，经定理 13.11 将几乎均匀匹配采样转化为多项式近似计数。
> 2. **与交互证明和去随机化的贯通**：第 14 章将展示，尽管精确计算 $\operatorname{perm}$ 是 $\sharpP$-完全的，验证者却能利用和校验（Sum-Check）协议与多项式自校正特性，在多项式时间内交互式核验无界证明者宣称的 $\operatorname{perm}(A)$ 数值；而 PIT 的确定性去随机化（寻找显式命中集）正是证明 $\mathsf{VP}\neq\mathsf{VNP}$ 下界的关键突破口。

## 本章习题

1. **13.1** **[基础]**  计算 $n$ 阶全一阵 $J_n$ 的积和式，并验证任意 $2\times 2$ 矩阵满足 $\operatorname{perm}(A)-\det(A)=2a_{12}a_{21}$；由此说明在特征 $2$ 域上为何 $\operatorname{perm}(A)=\det(A)$。
2. **13.2** **[基础]**  证明分块对角矩阵满足 $\operatorname{perm}(\mathrm{diag}(A,B))=\operatorname{perm}(A)\operatorname{perm}(B)$，且交换两行或两列不改变 $\operatorname{perm}(A)$；给出反例说明“将某行的常数倍加到另一行”会破坏 $\operatorname{perm}(A)$，从而解释为何高斯消元不能用于求积和式。
3. **13.3** **[进阶]**  详细验证 Toda 多项式 $P(y)=3y^4+4y^3$ 满足模幂平方放大性质；进而构造一个*三次*整系数多项式 $Q(y)$ 使其同样满足 $y\equiv 0\pmod{2^k}\Rightarrow Q(y)\equiv 0\pmod{2^{2k}}$ 与 $y\equiv -1\pmod{2^k}\Rightarrow Q(y)\equiv -1\pmod{2^{2k}}$，并解释在定理 13.8 的布尔公式计数构造中为何选用四次式 $P(y)$ 而非三次式 $Q(y)$。
4. **13.4** **[进阶]**  证明若自归约问题配备精确计数预言机，则可在期望多项式时间内实现*严格均匀*采样（需明确给出仅用均匀随机比特精确模拟任意有理概率 $a/b$ 的拒绝抽样方案及期望比特数）；结合例 13.13 检验公式 $(x\lor y)\land(\neg x\lor z)\land y$。
5. **13.5** **[挑战]**  证明 Schwartz–Zippel 上界 (13.6) 是紧的（对任意 $d\le |S|$ 构造非零多项式使等号成立）；并证明若域 $\mathbb{F}_q$ 上多元多项式 $P\in\mathbb{F}_q[x_1,\dots,x_n]$ 在每个变元上的单独次数皆严格小于 $q$ 且在 $\mathbb{F}_q^n$ 上处处取值为 $0$，则 $P$ 必为形式零多项式。
6. **13.6** **[编程]**  编写自包含 Python 程序，固定随机种子完成两项实验：(a) 在有限域 $\mathbb{F}_p$（$p=1009$）上构造一般无向图的 Tutte 矩阵并经模 $p$ 高斯消元判定完美匹配（验证 Petersen 图存在完美匹配、无完美匹配的失衡二分图 $K_{2,4}$ 行列式恒零），同时在 $\mathbb{F}_5$ 上枚举验证 $K_{2,2}$ 的精确漏检率 $29/125$；(b) 实现定理 13.12 的 Karp–Luby–Madras DNF 近似计数算法，在一个 $12$ 变量、$8$ 子句的显式 DNF 公式上与暴力精确计数对比样本量 $N\in\{200,1000,5000\}$ 下的相对误差收敛性。
