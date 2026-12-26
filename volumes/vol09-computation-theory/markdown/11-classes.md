# 第 11 章 经典时间空间复杂度与描述复杂度

> [!TIP] 时间、空间、量词与逻辑表达的四重刻度
> 跨越第 10 章的可判定边界之后，真正决定算法能否落地的是计算资源的增长阶。经典复杂度理论围绕以下四个核心问题展开：
>
> 1. **求解与验证之差（$\mathsf{P}$ 与 $\mathsf{NP}$）**：寻找一张图的 $3$-着色可能需要指数级搜索，而检验一份给定着色却只需线性扫描每条边；Cook–Levin 定理揭示布尔可满足性 $\mathrm{SAT}$ 吸收了全部此类验证问题的最坏难度。
> 2. **可重用的空间与不可逆的时间**：时间流逝无法回收，工作带格却可以擦除复用。Savitch 定理正是利用空间复用，以中点二分递归将非确定空间模拟压至平方级；Immerman–Szelepcsényi 定理更通过归纳计数证明非确定空间对补运算封闭（$\mathsf{NL}=\mathsf{coNL}$）。
> 3. **机器无关的逻辑刻画**：Fagin 定理表明，$\mathsf{NP}$ 恰好等于有限结构上存在二阶逻辑 $\exists\mathrm{SO}$ 可定义的性质族——复杂度类可由纯粹的逻辑表达力层级刻画。
> 4. **对角化的极限**：时间与空间层级定理能严格区分同类资源的计算能力，但 Baker–Gill–Solovay 相对化障碍证明，任何不触及计算局部结构的黑盒对角化论证都无法决断 $\mathsf{P}$ 与 $\mathsf{NP}$。

## 11.1 时间与空间层级定理、$\mathsf{P}/\mathsf{NP}$ 与多项式归约

按输入位长 $n=|x|$ 计价计算资源。为测度亚线性空间（如 $S(n)=O(\log n)$），约定空间受限图灵机配备一条有左右端标的只读输入带与一条可读写工作带，空间开销仅计工作带上访问过的带格数。满足 $T(n)\ge n$ 的函数 $T:{\mathbb{N}}\to{\mathbb{N}}$ 称为**时间可构造的**，若存在图灵机在输入 $1^n$ 上恰以 $O(T(n))$ 时间输出 $T(n)$ 的二进制表示（常见函数 $n\log n, n^c, 2^n$ 均满足）；类似定义**空间可构造的** $S(n)\ge\log n$。

> [!NOTE] 定义 11.1（时间与空间复杂度类、格局图与多项式归约）
> 1. 记 $\mathsf{DTIME}(T(n))$（分别 $\mathsf{NTIME}(T(n))$）为可由确定（分别非确定）多带图灵机在 $O(T(n))$ 步内判定的语言类；$\mathsf{DSPACE}(S(n))$ 与 $\mathsf{NSPACE}(S(n))$ 类似按工作带格数定义。核心时间与空间类定义为
>
> $$
> \mathsf{P} \coloneqq \bigcup_{c\ge 1}\mathsf{DTIME}(n^c),
>     \qquad
>     \mathsf{PSPACE} \coloneqq \bigcup_{c\ge 1}\mathsf{DSPACE}(n^c),
> $$
>
>   以及 $\mathsf{EXP}\coloneqq\bigcup_{c\ge 1}\mathsf{DTIME}(2^{n^c})$。语言 $L\in\mathsf{NP}$，若存在多项式 $p$ 与多项式时间确定验证器 $V$，使对任意 $x\in\{0,1\}^*$，
>
> $$
> x\in L \iff \exists y\in\{0,1\}^{p(|x|)},\quad V(x,y) = 1,
> $$
>
>   其中 $y$ 称为 $x\in L$ 的**证书**（certificate）；等价地，$\mathsf{NP}=\bigcup_{c\ge 1}\mathsf{NTIME}(n^c)$。记 $\mathsf{coNP} \coloneqq \{L : \overline{L}\in\mathsf{NP}\}$。
> 2. 固定空间界 $S(n)\ge\log n$ 的机器 $M$ 与输入 $x$（$|x|=n$），将 $M$ 的全部合法格局（含控制态、输入头位置、工作带内容及工作头位置）作为顶点，单步转移作为有向边，所得有向图 $G_{M,x}$ 称为**配置图**（格局图）。其顶点数至多为 $2^{O(S(n))}$。
> 3. 若存在多项式时间可计算函数 $f:\{0,1\}^*\to\{0,1\}^*$ 使 $x\in A\iff f(x)\in B$，称 $A$**多项式时间多对一归约**至 $B$，记作 $A\le_p B$。若对一切 $A\in\mathcal{C}$ 均有 $A\le_p B$，称 $B$ 为 $\mathcal{C}$-困难的；若同时 $B\in\mathcal{C}$，则称 $B$ 为 $\mathcal{C}$-完全的。

给同类计算模型提供严格更多的渐近时间或空间，确实能严格扩大可判定语言族。这由带显式资源时钟的对角化方法确立。

> [!IMPORTANT] 定理 11.2（确定性时间与空间层级定理）
> 1. **时间层级定理**：若 $g:{\mathbb{N}}\to{\mathbb{N}}$ 时间可构造（$g(n)\ge n$）且 $f:{\mathbb{N}}\to{\mathbb{N}}_+$ 满足 $f(n)\log f(n) = o(g(n))$，则 $\mathsf{DTIME}(f(n)) \subsetneq \mathsf{DTIME}(g(n))$。
> 2. **空间层级定理**：若 $g:{\mathbb{N}}\to{\mathbb{N}}$ 空间可构造（$g(n)\ge\log n$）且 $f(n) = o(g(n))$，则 $\mathsf{DSPACE}(f(n)) \subsetneq \mathsf{DSPACE}(g(n))$。

**证明.** (1) 构造配备只读输入带的确定多带对角化机 $D$：在输入 $x\in\{0,1\}^*$（设 $|x|=n$）上，$D$ 先用 $O(n)\le O(g(n))$ 步扫描输入带，将 $x$ 解析为 $\langle M\rangle 10^k$（把末尾的 $10^k$ 视作任意长度填充，若格式不合则拒绝），把候选转移表 $\langle M\rangle$ 抄入专用表带（详细的合法性检查计入后续模拟预算）并将只读输入带读写头复位至 $x$ 首位，同时在 $O(g(n))$ 时间内算出步数预算 $B \coloneqq g(n)$。随后 $D$ 调用定理 10.12 中带按需懒读输入带的多带通用模拟机，在以二进制时钟计数不超过 $B$ 步的前提下模拟 $M(x)$：每步递减时钟均摊仅耗 $O(1)$ 步，且仅当 $M$ 实际访问到 $x$ 的新位置时才懒读该位，避免在预算内预先重写长为 $n$ 的整串输入。若 $M(x)$ 在预算内停机并输出 $b\in\{0,1\}$，则 $D$ 翻转输出 $1-b$；若预算耗尽仍未停机，$D$ 直接输出 $0$。预处理与受限模拟均耗时 $O(g(n))$，故 $L(D)\in\mathsf{DTIME}(g(n))$。

反设 $L(D)\in\mathsf{DTIME}(f(n))$，则存在确定多带机 $M$ 在不超过 $c_M f(n)$ 步内判定 $L(D)$。按定理 10.12，懒读模拟 $M(x)$ 的总步数开销至多为 $c_U c_M\bigl(f(n)+1\bigr)\log\bigl(f(n)+2\bigr)$，其中常数 $c_U$ 仅依赖 $\langle M\rangle$ 的带数、字母表与状态数，不含 $\Theta(n)$ 项。因 $g(n)\ge n\to\infty$ 且 $f(n)\log f(n)=o(g(n))$，分 $f(n)=1$ 与 $f(n)\ge 2$ 即知 $\bigl(f(n)+1\bigr)\log\bigl(f(n)+2\bigr)=o(g(n))$；只要填充 $0^k$ 足够长使 $n=|\langle M\rangle 10^k|$ 满足 $c_U c_M\bigl(f(n)+1\bigr)\log\bigl(f(n)+2\bigr) < g(n)$，则 $D$ 在输入 $x^*\coloneqq\langle M\rangle 10^k$ 上必在预算内完整模拟 $M(x^*)$ 并翻转其答案，即 $D(x^*)=1-M(x^*)$，与 $L(M)=L(D)$ 矛盾。

(2) 空间情形的构造完全平行：机 $D$ 先用 $O(g(n))$ 空间在工作带上标出 $g(n)$ 个格子的界标，在此界内保存转移表及模拟格局，超界则输出 $0$。固定 $M$ 后，工作带的每个带符仅需常数位，故所需格数至多为 $c_M(f(n)+1)$；同时需另设长 $O(g(n))$ 位的步数计数器以防 $M(x)$ 陷入死循环（超过 $2^{c' g(n)}$ 步必已重复格局，直接强停输出 $0$）。取充分长填充使 $c_M(f(n)+1) < g(n)$，在 $x^*=\langle M\rangle 10^k$ 上再次推出 $D(x^*)=1-M(x^*)$ 的矛盾。 $\blacksquare$

由此立得 $\mathsf{P}\subsetneq\mathsf{EXP}$ 与 $\mathsf{L}\subsetneq\mathsf{PSPACE}$。既然对角化能严格分离同类资源层级，能否直接用它分离 $\mathsf{P}$ 与 $\mathsf{NP}$？带**神谕机**（oracle TM，可在单步内向固定集合 $O\subseteq\{0,1\}^*$ 询问 $q\in O$ 否）的计算模型给出了否定的方法论判决。

> [!IMPORTANT] 定理 11.3（Baker–Gill–Solovay 相对化障碍）
> 存在两个神谕语言 $A, B\subseteq\{0,1\}^*$，使得
>
> $$
> \mathsf{P}^A = \mathsf{NP}^A \qquad\text{且}\qquad \mathsf{P}^B \neq \mathsf{NP}^B.
> $$

**证明.** **构造神谕 $A$ 使 $\mathsf{P}^A=\mathsf{NP}^A$**：取 $\mathsf{EXP}$-完全语言

$$
A \coloneqq \bigl\{\langle M,x,1^t\rangle : M\text{ 为确定机且在 }2^t\text{ 步内接受 }x\bigr\}.
$$

显然 $\mathsf{P}^A\subseteq\mathsf{NP}^A$。反之，任取 $L\in\mathsf{NP}^A$，设非确定神谕机 $N^A$ 在时间 $n^c$ 内判定 $L$。构造确定机 $D$ 模拟 $N^A(x)$：依次穷举全部至多 $2^{n^c}$ 条非确定计算分支；每当分支向 $A$ 询问长为 $m\le n^c$ 的串 $\langle M',y,1^t\rangle$（故 $t\le n^c$），$D$ 通用模拟 $M'(y)$ 至多 $2^t$ 个原机步骤，在 $2^{O(n^c)}$ 时间内算出答案。整个模拟耗时 $2^{O(n^c)}$，故 $L\in\mathsf{EXP}$。既然 $A$ 是 $\mathsf{EXP}$-完全的，只需一次多项式归约再询问 $A$ 即可判定 $L$，因此 $\mathsf{NP}^A\subseteq\mathsf{EXP}\subseteq\mathsf{P}^A$。

**构造神谕 $B$ 使 $\mathsf{P}^B\neq\mathsf{NP}^B$**：对任意集合 $B$，定义一元语言

$$
U_B \coloneqq \{1^n : \exists x\in\{0,1\}^n,\ x\in B\}.
$$

显然对任何 $B$ 均有 $U_B\in\mathsf{NP}^B$（非确定猜一个 $x\in\{0,1\}^n$ 并一次查询确认 $x\in B$）。下面按阶段 $i=1,2,\dots$ 枚举全部神谕图灵机 $M_1, M_2, \dots$，并约定每台神谕图灵机均在序列中出现无穷多次（因每阶段所选 $n_i$ 严格递增，对任意多项式时间界 $p(n)$ 必存在该机出现的某阶段满足 $p(n_i)\le 2^{n_i/10}$）：

初始 $B=\emptyset$，维护已定性（确定入 $B$ 或永不入 $B$）的有限串集。在第 $i$ 阶段，选取严格大于所有已定性串长且满足 $2^{n_i/10} < 2^{n_i}$ 的整数 $n_i$，在输入 $1^{n_i}$ 上模拟 $M_i$ 至多 $2^{n_i/10}$ 步：

- 若 $M_i$ 询问已定性串，按既定归属作答；若询问未定性串 $q$，一律答“否”并将 $q$ 永久标记为不在 $B$ 中。
- 模拟结束后，若 $M_i$ 在步限内*接受* $1^{n_i}$，则将全部长度为 $n_i$ 的串标记为不在 $B$ 中（确保 $1^{n_i}\notin U_B$）；若 $M_i$*拒绝*或超时，注意到 $M_i$ 至多查询了 $2^{n_i/10} < 2^{n_i}$ 个长为 $n_i$ 的串，必存在未被查询过的 $x^*\in\{0,1\}^{n_i}$，将 $x^*$ 放入 $B$（确保 $1^{n_i}\in U_B$）。

对任意多项式时间神谕机 $M^B$（运行时间 $p(n)$），取其出现的满足 $p(n_i)\le 2^{n_i/10}$ 的阶段 $i$，则 $M^B(1^{n_i})$ 必在步限内停机且输出与 $U_B(1^{n_i})$ 相反，故 $U_B\notin\mathsf{P}^B$，即 $\mathsf{P}^B\neq\mathsf{NP}^B$。 $\blacksquare$

定理 11.2 以及后文 Savitch 与 Immerman–Szelepcsényi 定理的证明在查询带计入相应资源、查询内容包含在格局中的模型下对任意神谕 $O$ 仍成立（称为**相对化**技术）；定理 11.3 表明，任何能相对化的证明策略都不可能解决 $\mathsf{P}$ 与 $\mathsf{NP}$ 问题——真正突破必须像 Cook–Levin 定理那样深入剖析计算的局部代数或组合结构。

## 11.2 Cook–Levin 定理、经典归约网络与 Fagin 定理

$\mathrm{SAT}$ 判定给定合取范式（CNF）布尔公式是否存在满足真值赋值；$\mathrm{3SAT}$ 进一步限制每个子句至多含 $3$ 个文字。Cook–Levin 定理的核心洞见是**计算局部性**：图灵机的全局接受计算完全由相邻时刻 $2\times 3$ 窗口内的局部合法性刻画。

> [!IMPORTANT] 定理 11.4（Cook–Levin 定理）
> $\mathrm{SAT}$ 与 $\mathrm{3SAT}$ 均为 $\mathsf{NP}$-完全语言。

**证明.** 显然 $\mathrm{SAT},\mathrm{3SAT}\in\mathsf{NP}$（以真值赋值为证书，线性时间核验各子句）。下证对任意 $L\in\mathsf{NP}$ 均有 $L\le_p\mathrm{SAT}$。设单带非确定图灵机 $M=(Q,\Sigma,\Gamma,\delta,q_0,q_{\mathrm{acc}},q_{\mathrm{rej}})$ 在至多 $T(n)\coloneqq n^k+c$（$k,c\ge 1$，故恒有 $T(n)\ge n+1$）步内判定 $L$（不妨令停机态 $q_{\mathrm{acc}},q_{\mathrm{rej}}$ 原地自环，使停机后格局保持至末行）。

给定输入 $w=w_1\cdots w_n$，令 $m\coloneqq T(n)+3$，将 $M$ 的一次计算铺展为 $m\times m$ 的**格局表**（tableau）：第 $i$ 行（$0\le i\le m-1$）记录第 $i$ 步的完整格局，第 $0$ 列与第 $m-1$ 列固定为边界哨兵 $\#$。表内每格取值于常数大小的扩展符号集 $C \coloneqq \Gamma \cup (Q\times\Gamma) \cup \{\#\}$，其中 $(q,a)$ 表示读写头当前位于该格、状态为 $q$ 且带符为 $a$。引入 $m^2|C|=O(n^{2k})$ 个布尔变元 $x_{i,j,s}$（$0\le i,j<m,\ s\in C$），意为“格 $(i,j)$ 填入符号 $s$”。构造合取公式 $\Phi_{M,w} \coloneqq \phi_{\mathrm{cell}}\land\phi_{\mathrm{start}}\land\phi_{\mathrm{acc}}\land\phi_{\mathrm{move}}$：

1. **单值约束 $\phi_{\mathrm{cell}}$**：保证每格恰填一个符号，

$$
\phi_{\mathrm{cell}} \coloneqq \bigwedge_{0\le i,j < m}\!\Biggl[\Bigl(\bigvee_{s\in C} x_{i,j,s}\Bigr) \land \bigwedge_{\substack{s,t\in C \\ s\neq t}} (\neg x_{i,j,s}\lor\neg x_{i,j,t})\Biggr].
$$
2. **初格局约束 $\phi_{\mathrm{start}}$**：固定第 $0$ 行为 $\#,(q_0,w_1),w_2,\dots,w_n,\sqcup,\dots,\sqcup,\#$（空串 $n=0$ 时首格为 $(q_0,\sqcup)$），由 $m$ 个单文字子句构成。
3. **接受约束 $\phi_{\mathrm{acc}}$**：要求末行出现接受态，

$$
\phi_{\mathrm{acc}} \coloneqq \bigvee_{j=1}^{m-2}\bigvee_{a\in\Gamma} x_{m-1,j,(q_{\mathrm{acc}},a)}.
$$
4. **局部转移约束 $\phi_{\mathrm{move}}$**：考察格局表中每个以 $(i,j)$ 为顶行中心的 $2\times 3$ 窗口

$$
W_{i,j} = \begin{pmatrix} a_1 & a_2 & a_3 \\ a_4 & a_5 & a_6 \end{pmatrix} \in C^6 \qquad (0\le i\le m-2,\ 1\le j\le m-2).
$$

  由单带图灵机的局部性，行 $i+1$ 是行 $i$ 按转移关系 $\delta$ 演化一步的合法后继，当且仅当全部 $(m-1)(m-2)$ 个 $2\times 3$ 窗口皆为合法窗口（例如若顶行不含读写头，则底行中央 $a_5=a_2$；若顶行中央为 $(q,b)$ 且 $\delta(q,b)\ni(q',c,\mathrm{R})$，则底行对应变为 $c$ 与 $(q',a_3)$）。记全部非法 $6$-元组集合为 $\mathcal{B}\subseteq C^6$（$|\mathcal{B}|\le |C|^6 = O(1)$），令

$$
\phi_{\mathrm{move}} \coloneqq \bigwedge_{i=0}^{m-2}\bigwedge_{j=1}^{m-2}\bigwedge_{(a_1,\dots,a_6)\in\mathcal{B}}
    \bigl(\neg x_{i,j-1,a_1}\lor\cdots\lor\neg x_{i+1,j+1,a_6}\bigr).
$$

**正确性与规模**：因 $|C|$ 为与 $n$ 无关的常数，$\Phi_{M,w}$ 的子句总数与总长均为 $O(m^2)=O(n^{2k})$，可在多项式时间内显式输出。若 $M$ 接受 $w$，对应的接受计算格局表按定义满足全部四组子句；反之，若 $\Phi_{M,w}$ 可满足，$\phi_{\mathrm{cell}}$ 唯一决定每格符号，$\phi_{\mathrm{start}}$ 锁定第 $0$ 行，对行号 $i$ 归纳并检查全部 $2\times 3$ 窗口（注意第 $0$ 行仅含一个读写头，每个合法转移步保持读写头唯一性）即得每行均为合法单步后继，$\phi_{\mathrm{acc}}$ 保证末行接受。故 $w\in L\iff\Phi_{M,w}\in\mathrm{SAT}$。

最后由 $\mathrm{SAT}\le_p\mathrm{3SAT}$：对任意长 $r\ge 4$ 的子句 $(\ell_1\lor\ell_2\lor\cdots\lor\ell_r)$，引入 $r-3$ 个全新辅助变元 $y_1,\dots,y_{r-3}$，将其替换为等价可满足的 $r-2$ 个 $3$-子句链

$$
(\ell_1\lor\ell_2\lor y_1)\land(\neg y_1\lor\ell_3\lor y_2)\land\cdots\land(\neg y_{r-3}\lor\ell_{r-1}\lor\ell_r).
$$

（若原文字全假则 $y_1,\dots,y_{r-3}$ 被迫依次取真，末子句矛盾；若某 $\ell_t$ 为真，则对 $1\le j\le r-3$ 取 $y_j=\mathbf{1}_{j\le t-2}$，即可满足全部子句。）多项式规模保持，故 $\mathrm{3SAT}$ 亦 $\mathsf{NP}$-完全。 $\blacksquare$

有了 $\mathrm{3SAT}$ 作为锚点，一张由多项式归约织成的网络便将图论、组合优化与整数算术中的大量核心问题同时锁定为 $\mathsf{NP}$-完全：

![矢量示意图](./figures/tikz-11c20fe716.svg)

> [!IMPORTANT] 命题 11.5（经典 $\mathsf{NP}$-完全归约网络）
> 团问题 $\mathrm{CLIQUE}$、独立集 $\mathrm{IS}$、顶点覆盖 $\mathrm{VC}$ 与图 $3$-着色 $\mathrm{3COL}$ 均是 $\mathsf{NP}$-完全语言。

**证明.** 四者均显然在 $\mathsf{NP}$ 中（直接以子集或着色映射为证书）。

1. **$\mathrm{3SAT}\le_p\mathrm{CLIQUE}\le_p\mathrm{IS}\le_p\mathrm{VC}$**：给定含 $m$ 个子句 $C_1,\dots,C_m$ 的 $3$-CNF $\varphi$，为每个子句 $C_r$ 中的每个文字位置 $(r,j)$ 建一个顶点；在不同子句的顶点 $(r,j)$ 与 $(s,k)$（$r\neq s$）之间连边，当且仅当二者对应的文字不互补（非 $x$ 与 $\neg x$）。若 $\varphi$ 可满足，在每子句取一个真文字即得无冲突的 $m$-团；反之任何 $m$-团因同子句无边必每子句恰选一点，且两两不互补，直接扩充为满足赋值。随后，图 $G$ 含 $k$-团当且仅当补图 $\overline{G}$ 含 $k$-独立集；对 $|S|=k$ 的点集 $S\subseteq V$，$S$ 是独立集当且仅当 $V\setminus S$ 是大小 $|V|-k$ 的顶点覆盖。
2. **$\mathrm{3SAT}\le_p\mathrm{3COL}$**：先建三色基准三角形 $\{T,F,B\}$（分别代表真、假、基底色）。对每个变元 $x_i$ 建两个相邻顶点 $x_i,\neg x_i$ 并皆连向 $B$，迫使二者恰取 $T,F$ 之一且互反。对每个子句 $(\ell_1\lor\ell_2\lor\ell_3)$（不足三个文字时重复末文字，若有空子句则直接输出 $K_4$），加入五个新顶点 $a,b,c,d,e$ 组成**或门构件**。连成两个三角形 $abc$ 和 $deT$，再连 $a\ell_1,b\ell_2,dc,e\ell_3$。若前两个输入同色，$c$ 只能取该色，若异色，$c$ 可任选三色之一。第二个三角形对 $c,\ell_3$ 同理，但输出已固定为 $T$。因此全假时无解，其余情形取 $c$ 为前两文字的逻辑或即可完成着色。由此 $\varphi$ 可满足当且仅当所构图可 $3$-着色。 $\blacksquare$

#### 例 11.6（$\mathrm{3SAT}\le_p\mathrm{SUBSET\text{-}SUM}$ 的无进位十进制列编码）

给定含 $n$ 个变元 $x_1,\dots,x_n$ 与 $m$ 个子句 $C_1,\dots,C_m$ 的 $3$-CNF $\varphi$，构造 $2n+2m$ 个 $n+m$ 位十进制正整数与目标和 $t$：前 $n$ 列对应各变元（目标位均为 $1$），后 $m$ 列对应各子句（目标位均为 $4$）。对每个变元 $x_i$ 造两数 $v_i, v_i'$：二者第 $i$ 列均填 $1$，各子句列中 $v_i$ 填正文字 $x_i$ 的出现次数，$v_i'$ 填负文字 $\neg x_i$ 的出现次数；再为每个子句 $C_j$ 增设两个松弛数 $s_j, s_j'$，仅在第 $n+j$ 列分别填 $1$ 与 $2$。由于每列至多叠加 $2$（变元列）或 $3+1+2=6<10$（子句列），*任何子集求和皆不发生十进制进位*。于是前 $n$ 列迫使每对 $\{v_i,v_i'\}$ 恰选其一（给出真值赋值）；对每个子句 $C_j$，若其真文字数为 $r\in\{0,1,2,3\}$，需借松弛数 $\{0,1,2,3\}$ 补齐至 $4$，当且仅当 $r\ge 1$ 可行。例如 $3$ 变元 $2$ 子句公式 $(x\lor y\lor\neg z)\land(\neg x\lor y\lor z)$ 对应十个数 $10001,10010,01000,01011,00110,00101,10,20,1,2$ 与目标 $11144$，恰有 $6$ 个子集和解一一对应 $6$ 组满足赋值。整数位数线性于 $n+m$，但数值 $t\approx 10^{n+m}$ 呈指数级。

若不依赖图灵机、纸带与步数时钟，而仅用数理逻辑（卷二第 1 章）的表达力衡量计算难度，仍能精确刻画经典复杂度类——这便是**描述复杂度**（descriptive complexity）的核心结果。

> [!NOTE] 定义 11.7（有限关系结构、存在二阶逻辑与最小不动点逻辑）
> 设 $\tau=(R_1,\dots,R_r)$ 为有限关系词表（如图的邻接关系 $E$）。一个有限 $\tau$-结构 $\mathcal{A}=(A,R_1^{\mathcal{A}},\dots,R_r^{\mathcal{A}})$ 由有限论域 $A=[n]$ 及各关系的真值表给出（自然编码为 $O(n^a)$ 位二进制串）。
>
> 1. **存在二阶逻辑**（$\exists\mathrm{SO}$）语句形如 $\exists P_1\cdots\exists P_s\,\psi(P_1,\dots,P_s)$，其中 $P_j$ 为新增有限元关系变元，$\psi$ 为不含二阶量词的一阶逻辑（$\mathrm{FO}$）语句。
> 2. **最小不动点逻辑** $\mathrm{FO}(\mathrm{LFP})$ 在 $\mathrm{FO}$ 中引入正出现关系算子 $\varphi(R,\vec{x})$ 的最小不动点 $[\mathrm{lfp}_{R,\vec{x}}\,\varphi](\vec{t})$，语义定义为从 $R^{(0)}=\emptyset$ 迭代 $R^{(i+1)}=\{\vec{a} : \mathcal{A}\models\varphi(R^{(i)},\vec{a})\}$ 在至多 $n^k$ 步后达到的稳定关系。

> [!IMPORTANT] 定理 11.8（Fagin 定理）
> 有限 $\tau$-结构类 $\mathcal{K}$（在同构下封闭）属于 $\mathsf{NP}$，当且仅当存在一条 $\exists\mathrm{SO}$ 语句 $\Phi$ 使得 $\mathcal{K}=\{\mathcal{A} : \mathcal{A}\models\Phi\}$。简记为 $\mathsf{NP} = \exists\mathrm{SO}$。

**证明.** （$\Leftarrow$）设 $\Phi = \exists P_1\cdots\exists P_s\,\psi$，其中 $P_j$ 元数为 $a_j$，$\psi$ 含 $q$ 个一阶量词。给定论域大小为 $n$ 的结构 $\mathcal{A}$，非确定图灵机只需猜出各 $P_j\subseteq A^{a_j}$ 的真值表（总长 $\sum n^{a_j}=\operatorname{poly}(n)$ 比特），随后通过 $q$ 层嵌套枚举检验固定一阶公式 $\psi$ 是否在 $(\mathcal{A},P_1,\dots,P_s)$ 上成立，共需考察 $O(n^q)$ 组赋值，每次查表耗时至多为多项式。故 $\mathcal{K}\in\mathsf{NP}$。

（$\Rightarrow$）设 $\mathcal{K}\in\mathsf{NP}$ 由单带非确定机 $M$ 在时间 $n^k - 1$ 内判定（$n=|A|\ge 2$；$n=1$ 的有限情形单列处理）。利用存在二阶量词，先存在量化一个二元关系 $<$ 并用一阶句 $\psi_{\mathrm{ord}}(<)$ 断言 $<$ 是论域 $A$ 上的严格线性序（反自反、传递、完全）。该线序在 $k$-元组 $A^k$ 上通过字典序诱导出 $[0, n^k-1]$ 的一阶可定义编号（零元 $\vec{0}$、末元 $\vec{m}$ 与后继谓词 $\mathrm{Succ}(\vec{u},\vec{v})$ 均可由固定 $\mathrm{FO}$ 公式写出）。

接着仿照 Cook–Levin 格局表（定理 11.4），对扩展符号集 $C$ 中的每个符号 $s$ 存在量化一个 $2k$-元关系 $T_s(\vec{t},\vec{p})$，解释为“时刻 $\vec{t}\in A^k$、带格 $\vec{p}\in A^k$ 填入符号 $s$”。现在四项格局表合法性条件全部可写为固定 $\mathrm{FO}$ 语句：

- $\forall\vec{t}\,\forall\vec{p}$ 每格恰属唯一一个 $T_s$；
- $\vec{t}=\vec{0}$ 时初行按线序 $<$ 精确编码输入结构 $\mathcal{A}$ 的关系真值表；
- 对所有 $\mathrm{Succ}(\vec{t},\vec{t}')$ 及相邻三格 $\mathrm{Succ}(\vec{p}_1,\vec{p}_2)\land\mathrm{Succ}(\vec{p}_2,\vec{p}_3)$，禁止全部非法 $2\times 3$ 窗口，另在带首、带尾用虚拟哨兵补齐窗口；
- $\exists\vec{p}$ 在末行 $\vec{m}$ 满足某接受符 $T_{(q_{\mathrm{acc}},a)}(\vec{m},\vec{p})$。

将上述二阶存在量词与一阶合取封装即得 $\Phi\in\exists\mathrm{SO}$ 精确刻画 $\mathcal{K}$。 $\blacksquare$

> **注 11.9（Immerman–Vardi 定理与顺序的微妙角色）**：
Fagin 定理无需输入自带线序（因 $\exists\mathrm{SO}$ 可以自己猜出一个线序）。然而在多项式时间层面，**Immerman–Vardi 定理**表明：在*自带内置线性序*的有限结构上，$\mathsf{P} = \mathrm{FO}(\mathrm{LFP})$；若撤去内置线序，无序 $\mathrm{FO}(\mathrm{LFP})$ 甚至无法表达“集合基数为偶数”这一平凡 $\mathsf{P}$ 性质。这也使逻辑层面重写 $\mathsf{P}\stackrel{?}{=}\mathsf{NP}$ 等价于问有序结构上 $\mathrm{FO}(\mathrm{LFP})\stackrel{?}{=}\exists\mathrm{SO}$。

## 11.3 $\mathsf{L},\mathsf{NL},\mathsf{PSPACE}$、Savitch/Immerman–Szelepcsényi 定理、$\mathsf{PH}$ 与并行复杂度

将目光转向空间受限计算与量词交替层级，我们首先定义对数空间类与多项式层级。

> [!NOTE] 定义 11.10（对数空间类 $\mathsf{L},\mathsf{NL}$ 与多项式层级 $\mathsf{PH}$）
> 1. 定义确定与非确定对数空间类 $\mathsf{L}\coloneqq\mathsf{DSPACE}(\log n)$、$\mathsf{NL}\coloneqq\mathsf{NSPACE}(\log n)$。有向图可达性问题 $\mathrm{PATH}\coloneqq\{\langle G,s,t\rangle : G\text{ 存在从 }s\text{ 到 }t\text{ 的有向路径}\}$ 是 $\mathsf{NL}$-完全问题（在对数空间归约下）。
> 2. 对每个 $k\ge 1$，语言 $L\in\Sigma_k^{\mathsf{P}}$ 当且仅当存在多项式 $p$ 与多项式时间判定器 $V$，使得
>
> $$
> x\in L \iff \exists y_1\,\forall y_2\,\cdots\,Q_k y_k\ V(x,y_1,\dots,y_k)=1
> $$
>
>   （所有 $y_i\in\{0,1\}^{p(|x|)}$，存在量词与**全称量词**交替 $k$ 层）。对偶地，令 $\Pi_k^{\mathsf{P}}\coloneqq\{\overline{L} : L\in\Sigma_k^{\mathsf{P}}\}$（以 $\forall y_1$ 起首），特别 $\Sigma_1^{\mathsf{P}}=\mathsf{NP}$、$\Pi_1^{\mathsf{P}}=\mathsf{coNP}$。定义**多项式层级** $\mathsf{PH} \coloneqq \bigcup_{k\ge 1} \Sigma_k^{\mathsf{P}}$。

时间资源下确定与非确定之差（$\mathsf{P}\stackrel{?}{=}\mathsf{NP}$）迄今悬而未决，而空间资源下二者至多相差平方，其关键在于空间可沿递归分支擦除复用。

> [!IMPORTANT] 定理 11.11（Savitch 定理）
> 对任意空间可构造的函数 $s(n)\ge\log n$，有
>
> $$
> \mathsf{NSPACE}(s(n)) \subseteq \mathsf{DSPACE}\bigl(s(n)^2\bigr).
> $$
>
> 特别地，$\mathsf{NL}\subseteq\mathsf{DSPACE}(\log^2 n)$ 且 $\mathsf{NPSPACE}=\mathsf{PSPACE}$。

**证明.** 设非确定机 $M$ 在 $s(n)$ 空间内判定语言 $L$。对输入 $x$（$|x|=n$），格局编码长度为 $O(s(n))$，故配置图 $G_{M,x}$ 的顶点数 $N\le 2^{c s(n)}$（常数 $c$ 仅依赖 $M$）。不妨在机器停机前清空工作带并移头归零，使 $G_{M,x}$ 存在唯一的**接受配置** $c_{\mathrm{acc}}$（一般情形只需在最外层枚举全部接受配置）。若从初格局 $c_{\mathrm{start}}$ 可达 $c_{\mathrm{acc}}$，消去环路后存在长度不超过 $N-1 < 2^{\lceil c s(n)\rceil}$ 的简单路径。

定义确定性递归过程 $\mathrm{Reach}(u,v,k)$，判定 $G_{M,x}$ 中是否存在从 $u$ 到 $v$ 长度*至多* $2^k$ 步的有向路径：

- **基例 $k=0$**：检查 $u=v$ 或 $(u,v)$ 为 $M$ 的合法单步转移（仅需 $O(s(n))$ 空间）。
- **中点二分 $k\ge 1$**：顺序枚举 $G_{M,x}$ 中的全部可能格局 $w$（长 $O(s(n))$ 比特），先调用 $\mathrm{Reach}(u,w,k-1)$；待其返回后*回收并复用同一块工作带空间*再调用 $\mathrm{Reach}(w,v,k-1)$。若对某个 $w$ 两半均返回真，则输出真；遍历完所有 $w$ 仍无匹配则输出假。

调用 $\mathrm{Reach}(c_{\mathrm{start}},c_{\mathrm{acc}},\lceil c s(n)\rceil)$ 即可正确判定 $x\in L$。因两半调用串行复用空间，任意时刻递归栈深度至多为 $\lceil c s(n)\rceil+1$，每层仅保留当前 $(u,v,w,k)$ 占 $O(s(n))$ 格，故总空间严格为 $O(s(n)^2)$。 $\blacksquare$

此外，非确定空间类对补运算封闭——只需用对数空间便能为“图中无路可达”提供可验证证书。

> [!IMPORTANT] 定理 11.12（Immerman–Szelepcsényi 定理）
> 对任意空间可构造的 $s(n)\ge\log n$，有 $\mathsf{NSPACE}(s(n))=\mathsf{coNSPACE}(s(n))$；特别地，$\mathsf{NL}=\mathsf{coNL}$。

**证明.** 因 $\mathrm{PATH}$ 是 $\mathsf{NL}$-完全的（一般 $s(n)$ 情形只需直接作用于顶点数 $N\le 2^{O(s(n))}$ 的配置图 $G_{M,x}$），证 $\overline{\mathrm{PATH}}\in\mathsf{NL}$ 即足。给定 $n$ 顶点有向图 $G=(V,E)$（设 $V=\{1,\dots,n\}$）及起终点 $s,t$，对 $0\le i\le n-1$ 定义距 $s$ 至多 $i$ 步可达的顶点集 $C_i\coloneqq\{v\in V : \operatorname{dist}_G(s,v)\le i\}$，并记 $c_i\coloneqq|C_i|$。显然 $c_0=1$，且 $t$ 不可达当且仅当 $t\notin C_{n-1}$。我们用**归纳计数**（inductive counting）在对数空间内逐步算出精确值 $c_0,c_1,\dots,c_{n-1}$：

1. **验证 $u\in C_i$ 的非确定子程**：从 $v_0=s$ 开始最多猜 $i$ 步沿边前移，每步只记当前点与步数计数器（$O(\log n)$ 空间），若到达 $u$ 则通过。
2. **已知精确值 $c_i$，验证 $v\notin C_{i+1}$**：维护计数器 $\mathrm{seen}\leftarrow 0$，按升序确定性遍历每个顶点 $u=1,\dots,n$：非确定猜测 $u\in C_i$ 否；若猜是，则调用子程 1 核验 $u\in C_i$（验证失败则当前分支立即拒绝），令 $\mathrm{seen}\leftarrow\mathrm{seen}+1$，同时检查是否 $u=v$ 或 $(u,v)\in E$（若是则 $v\in C_{i+1}$，立即拒绝）。扫完所有 $u$ 后，检查是否恰有 $\mathrm{seen}=c_i$，否则拒绝。

  *可靠性分析*：因不存在针对 $u\notin C_i$ 的合法路径，任何分支都不可能产生假阳性，故 $\mathrm{seen}\le c_i$；若分支漏掉哪怕一个真正的 $u\in C_i$，则最终 $\mathrm{seen} < c_i$ 被拒绝。因此*凡能通过的分支必然不重不漏地枚举了全部 $C_i$ 顶点*，且确认 $v$ 既不在 $C_i$ 中也无来自 $C_i$ 的入边，严格证实 $v\notin C_{i+1}$。
3. **由 $c_i$ 计算 $c_{i+1}$**：置 $c_{\mathrm{next}}\leftarrow 0$，确定性遍历 $v=1,\dots,n$：非确定猜测 $v\in C_{i+1}$ 否；若猜是则用子程 1 核验 $v\in C_{i+1}$ 并令 $c_{\mathrm{next}}\leftarrow c_{\mathrm{next}}+1$，若猜否则调用子程 2 核验 $v\notin C_{i+1}$。全部 $v$ 通过后输出 $c_{i+1}=c_{\mathrm{next}}$。

从 $c_0=1$ 出发循环迭代步骤 3 共 $n-1$ 轮求得 $c_{n-1}$，最后再用步骤 2 的无边检查版（给定 $c_{n-1}$ 扫遍全部 $u\in C_{n-1}$ 确认 $u\neq t$）核验 $t\notin C_{n-1}$。全过程任意时刻仅需常数个顶点索引与计数器，总工作空间 $O(\log n)$，且存在接受分支当且仅当 $t$ 不可达。 $\blacksquare$

若将多项式层级 $\mathsf{PH}$ 的常数层交替放宽为多项式层交替，便得到完全刻画 $\mathsf{PSPACE}$ 的经典完全问题。

> [!IMPORTANT] 定理 11.13（$\mathrm{TQBF}$ 的 $\mathsf{PSPACE}$-完全性）
> 真量化布尔公式语言
>
> $$
> \mathrm{TQBF} \coloneqq \bigl\{\psi = Q_1 x_1\,Q_2 x_2\cdots Q_n x_n\,\phi(x_1,\dots,x_n) : \psi\text{ 为真}\bigr\}
> $$
>
> （其中 $Q_i\in\{\exists,\forall\}$，$\phi$ 为无量词布尔公式）是 $\mathsf{PSPACE}$-完全的。

**证明.** **成员性 $\mathrm{TQBF}\in\mathsf{PSPACE}$**：设计递归求值器 $\mathrm{Eval}(\psi)$，在全局共享的 $n$ 位部分赋值数组上执行深度优先遍历。对当前最外层变元 $x_i$，依次赋 $x_i=0$ 递归求解（收回空间仅保留 $1$ 位返回值），再赋 $x_i=1$ 递归求解，最后按 $Q_i=\exists$ 取逻辑或、$Q_i=\forall$ 取逻辑与。无量词基例耗时与空间均线性于 $|\phi|$，总空间 $O(n+|\phi|)$。

**困难性 $L\le_p\mathrm{TQBF}$**：设 $L\in\mathsf{DSPACE}(s(n))$ 由确定机 $M$ 判定，$s(n)=\operatorname{poly}(n)$。输入 $x$ 的配置图 $G_{M,x}$ 格局编为 $m=O(s(n))$ 比特串。如 Cook–Levin 局部窗口构造，易得多项式大小无量词公式 $\psi_0(C,C')$ 当且仅当 $C=C'$ 或 $C\to C'$ 为一步合法转移。我们希望递归构造量词公式 $\psi_k(C,C')$ 表示“$C$ 在至多 $2^k$ 步内可达 $C'$”，最终令 $\psi\coloneqq\psi_m(C_{\mathrm{start}},C_{\mathrm{acc}})$。

若直接模仿 Savitch 写成 $\exists C''(\psi_{k-1}(C,C'')\land\psi_{k-1}(C'',C'))$，公式规模每层翻倍，导致 $|\psi_m|=\Omega(2^m)$ 呈指数增长。解决办法是利用全称量词合并两份递归调用：

$$
\begin{aligned}
  \psi_k(C,C') &\coloneqq \exists C''\,\forall D_1\,\forall D_2\,\Bigl[
    \bigl((D_1=C\land D_2=C'') \\
    &\quad \lor (D_1=C''\land D_2=C')\bigr) \to \psi_{k-1}(D_1,D_2)\Bigr].
\end{aligned} \tag{11.1}
$$

这里 $D_1=C$ 是 $\bigwedge_{j=1}^m (D_{1,j}\leftrightarrow C_j)$ 的简写。直接检查逻辑等价性：(11.1) 要求对选定的中点 $C''$，不论 $(D_1,D_2)$ 取 $(C,C'')$ 还是 $(C'',C')$，均须满足 $\psi_{k-1}(D_1,D_2)$。由于 $\psi_{k-1}$ 仅出现*一次*，每层仅增加 $O(m)$ 符号，故总规模 $|\psi_m|=|\psi_0|+O(m^2)=\operatorname{poly}(n)$，多项式时间即可化为前束范式并完成归约。 $\blacksquare$

> [!IMPORTANT] 命题 11.14（$\mathsf{PH}$ 坍缩准则与经典复杂度包含链）
> 若存在整数 $k\ge 1$ 使 $\Sigma_k^{\mathsf{P}}=\Pi_k^{\mathsf{P}}$（特别地，若 $\mathsf{P}=\mathsf{NP}$ 或 $\mathsf{NP}=\mathsf{coNP}$），则多项式层级坍缩至第 $k$ 层：$\mathsf{PH}=\Sigma_k^{\mathsf{P}}$。此外恒成立总体包含链
>
> $$
> \mathsf{L} \subseteq \mathsf{NL} = \mathsf{coNL} \subseteq \mathsf{P} \subseteq \mathsf{NP} \subseteq \mathsf{PH} \subseteq \mathsf{PSPACE} = \mathsf{NPSPACE} \subseteq \mathsf{EXP}.
> $$

**证明.** 设 $\Sigma_k^{\mathsf{P}}=\Pi_k^{\mathsf{P}}$。对任意 $L\in\Sigma_{k+1}^{\mathsf{P}}$，存在多项式判定器 $V$ 使 $x\in L\iff \exists y_1\,\forall y_2\cdots Q_{k+1} y_{k+1}\,V(x,y_1,\dots,y_{k+1})=1$。将内层 $k$ 个交替量词视作关于配对 $(x,y_1)$ 的语言 $L'\in\Pi_k^{\mathsf{P}}$；由假设 $L'\in\Sigma_k^{\mathsf{P}}$，故内层可改写为 $\exists z_1\,\forall z_2\cdots Q'_k z_k\,V'(x,y_1,z_1,\dots,z_k)=1$。将相邻两个存在量词 $\exists y_1\,\exists z_1$ 合并为单个多项式长度存在量词 $\exists(y_1,z_1)$，立得 $L\in\Sigma_k^{\mathsf{P}}$。取补即得 $\Pi_{k+1}^{\mathsf{P}}=\Sigma_k^{\mathsf{P}}$，对 $j\ge k$ 归纳立知 $\mathsf{PH}=\Sigma_k^{\mathsf{P}}$。

包含链中，$\mathsf{NL}\subseteq\mathsf{P}$ 来自在 $N=\operatorname{poly}(n)$ 顶点的配置图上作多项式时间 BFS；$\mathsf{PH}\subseteq\mathsf{PSPACE}$ 来自将常数层交替视为 $\mathrm{TQBF}$ 的特例；$\mathsf{PSPACE}\subseteq\mathsf{EXP}$ 来自配置图至多 $2^{\operatorname{poly}(n)}$ 个顶点；其余包含已由定义与定理 11.11、定理 11.12 证毕。 $\blacksquare$

在时间与空间两大经典维度之外，第三类基本计算资源是**并行深度**（parallel depth）：哪些多项式时间问题可以通过多项式数量处理器在多对数时间内高速并行求解，哪些则具有“本质串行”的依赖瓶颈？并行复杂度类 $\mathsf{NC}$、PRAM 工作量—跨度模型与 $\mathsf{P}$-完全性理论补齐了时间、空间与并行的三维坐标。

> [!NOTE] 定义 11.15（并行复杂度类 $\mathsf{NC}$、PRAM 工作量—跨度与 $\mathsf{P}$-完全性）
> 1. **并行电路层级 $\mathsf{NC}$**（Nick's Class）：对每个整数 $k\ge 1$，语言 $L\in\mathsf{NC}^k$ 当且仅当存在对数空间一致的扇入至多 $2$ 布尔电路族 $\{C_n\}_{n\ge 1}$（即存在确定性对数空间图灵机在输入 $1^n$ 上输出 $C_n$ 的描述），其规模为 $\operatorname{poly}(n)$、深度为 $O(\log^k n)$，且在一切 $x\in\{0,1\}^n$ 上计算 $L(x)$。定义高效并行可解类为
>
> $$
> \mathsf{NC} \coloneqq \bigcup_{k\ge 1} \mathsf{NC}^k.
> $$
>
>   （若允许无界扇入的 $\land,\lor$ 门，相应多对数深度类记为 $\mathsf{AC}^k$；因单层无界扇入门可用深度 $O(\log n)$ 的二叉树展开，恒有 $\mathsf{NC}^k\subseteq \mathsf{AC}^k\subseteq \mathsf{NC}^{k+1}$。）
> 2. **PRAM 工作量—跨度模型**（Work–Span Model）：并行随机存取机（PRAM）由 $p$ 台共享内存的同步处理器构成。将一次并行计算的算子依赖表示为有向无环图（DAG）：总操作数称为**工作量**（work）$W$，最长依赖路径长度称为**跨度**（span）或关键路径深度 $D$。
> 3. **$\mathsf{P}$-完全性**（$\mathsf{P}$-completeness）：称语言 $B\in\mathsf{P}$ 是 $\mathsf{P}$-完全的，若对任意 $A\in\mathsf{P}$ 均存在对数空间可计算的多对一归约 $A\le_L B$（或 $\mathsf{NC}$-归约）。

并行计算 DAG 的内在参数 $(W, D)$ 与实际 $p$-处理器运行时间 $T_p$ 之间存在紧致的调度定量关系；同时，并行深度与对数空间类在复杂度谱系中紧密交错。

> [!IMPORTANT] 命题 11.16（Brent 调度定理与 $\mathsf{NC}$–空间交错包含链）
> 1. **Brent 调度定理**（Brent's Scheduling Theorem）：任意工作量为 $W$、跨度为 $D$ 的并行计算 DAG，在 $p\ge 1$ 台同步处理器上均可在运行时间
>
> $$
> \max\!\left(\frac{W}{p},\, D\right) \le T_p \le \frac{W - D}{p} + D < \frac{W}{p} + D \tag{11.2}
> $$
>
>   内完成（贪心分层调度距理论下界至多差 $2$ 倍因子）。
> 2. **并行与空间包含链**：
>
> $$
> \mathsf{NC}^1 \subseteq \mathsf{L} \subseteq \mathsf{NL} \subseteq \mathsf{NC}^2 \subseteq \mathsf{NC} \subseteq \mathsf{P}.
> $$

**证明.** (1) 下界 $T_p\ge W/p$（每步至多完成 $p$ 个操作）与 $T_p\ge D$（关键路径必须顺序执行）显然。为证上界，将 DAG 中每个节点按以该节点为终点的最长有向路径长度分层，记第 $i$ 层（$1\le i\le D$）的节点数为 $w_i\ge 1$，则 $\sum_{i=1}^D w_i = W$ 且同层节点两两无依赖。按层序 $i=1,\dots,D$ 依次执行：第 $i$ 层的 $w_i$ 个任务在 $p$ 台处理器上并行耗时 $\lceil w_i/p \rceil \le \frac{w_i - 1}{p} + 1$ 步。对全部 $D$ 层求和即得

$$
T_p \le \sum_{i=1}^{D} \left\lceil\frac{w_i}{p}\right\rceil
  \le \sum_{i=1}^{D} \left(\frac{w_i - 1}{p} + 1\right)
  = \frac{W - D}{p} + D.
$$

（该定理表明，一旦算法具备多项式工作量 $W=\operatorname{poly}(n)$ 与多对数跨度 $D=\operatorname{polylog}(n)$，在 $\operatorname{poly}(n)$ 处理器 PRAM 上即可实现多对数并行时间，从而与一致电路类 $\mathsf{NC}$ 等价。）

(2) 逐段验证包含关系：

- $\mathsf{NC}^1\subseteq\mathsf{L}$：对深度 $d\le c\log_2 n$、扇入至多 $2$ 的一致电路 $C_n$，使用深度优先递归求值器从输出门向下计算；每个递归层级仅需记录当前走左输入还是右输入（$1$ 比特）以及求得的布尔值（$1$ 比特），工作带总空间 $O(d)=O(\log n)$（配合对数空间一致性动态查询门连接）。
- $\mathsf{NL}\subseteq\mathsf{NC}^2$：对 $\mathsf{NL}$-完全问题 $\mathrm{PATH}$，设 $n$ 顶点有向图的带自环邻接布尔矩阵为 $A\in\{0,1\}^{n\times n}$，则 $s$ 可达 $t$ 当且仅当布尔矩阵幂 $(A^{2^{\lceil\log_2 n\rceil}})_{s,t}=1$。单次 $n\times n$ 布尔矩阵乘法 $(M^2)_{i,j}=\bigvee_{r=1}^n (M_{i,r}\land M_{r,j})$ 可用深度 $1+\lceil\log_2 n\rceil$、规模 $O(n^3)$ 的二叉树电路并行完成；串联 $\lceil\log_2 n\rceil$ 次反复平方即得深度 $O(\log^2 n)$、规模 $O(n^3\log n)$ 的对数空间一致电路，故 $\mathrm{PATH}\in\mathsf{NC}^2$。对任意固定的非确定对数空间机，直接对其多项式规模的配置图做同一构造即可。每个邻接位只需核验两格局及输入头所指的一个输入位，故仍满足深度与一致性要求。
- $\mathsf{NC}\subseteq\mathsf{P}$：由对数空间一致性可在多项式时间内显式生成电路 $C_n$（规模 $\operatorname{poly}(n)$），再按拓扑序线性扫描逐门求值即可在多项式时间内判定。 $\blacksquare$

与 $\mathsf{NP}$-完全性刻画 $\mathsf{NP}$ 最难问题相呼应，**电路求值问题**（Circuit Value Problem, $\mathrm{CVP}$）刻画了 $\mathsf{P}$ 中最难并行化的“本质串行”核心。

> [!IMPORTANT] 定理 11.17（电路求值问题 $\mathrm{CVP}$ 的 $\mathsf{P}$-完全性）
> 定义语言
>
> $$
> \mathrm{CVP} \coloneqq \bigl\{\langle C, x\rangle : C\text{ 为拓扑有序的扇入 }2\text{ 布尔电路且 }C(x)=1\bigr\}.
> $$
>
> 则 $\mathrm{CVP}$ 在对数空间归约下是 $\mathsf{P}$-完全的。特别地，若 $\mathrm{CVP}\in\mathsf{NC}$，则 $\mathsf{P}=\mathsf{NC}$。

**证明.** 显然 $\mathrm{CVP}\in\mathsf{P}$（按输入给定的拓扑序逐门计算真值）。为证对数空间困难性，任取 $L\in\mathsf{P}$，设确定性单带图灵机 $M$ 在至多 $T(n)\coloneqq n^k+c$（$k,c\ge 1$，故 $T(n)\ge n+1$）步内判定 $L$（停机态原地自环）。与定理 11.4 平行，将 $M$ 在长 $n$ 输入 $x$ 上的唯一确定性计算展开为 $m\times m$（$m\coloneqq T(n)+3$）格局表，每格符号取自常数集 $C$ 并以固定长度 $b=\lceil\log_2|C|\rceil$ 位二进制编码。

因 $M$ 是确定性的，第 $i+1$ 行第 $j$ 格的 $b$ 位编码完全由第 $i$ 行三邻格 $(i,j-1),(i,j),(i,j+1)$ 的 $3b$ 位编码唯一决定，故存在一个仅依赖 $M$、规模为常数 $O(1)$ 的组合布尔子电路 $G_{\mathrm{step}}:\{0,1\}^{3b}\to\{0,1\}^b$ 精确实现单步局部转移。构造全局电路 $C_{M,x}$：第 $0$ 行的 $m b$ 个门由常值输入门直接编码初格局（含 $x$）；对 $i=0,\dots,m-2$ 与 $j=1,\dots,m-2$ 逐格实例化拷贝 $G_{\mathrm{step}}^{(i,j)}$ 并接至上行三邻格输出；最后用深度 $O(\log m)$ 的 $\lor$ 门树检测末行是否存在接受态编码。整个电路规模为 $O(m^2)=\operatorname{poly}(n)$；由于连接结构完全规则，归约机器仅需维护常数个位长 $O(\log m)=O(\log n)$ 的行列计数器 $(i,j)$ 即可按拓扑序流式输出 $\langle C_{M,x}, x\rangle$，严格属于对数空间归约，且显然 $x\in L\iff C_{M,x}(x)=1$。 $\blacksquare$

进一步地，借助对偶轨线编码消去非门，单调电路求值问题 $\mathrm{MCVP}$ 同样是 $\mathsf{P}$-完全的；深度优先搜索次序、线性规划可行性及最大流值判定亦均为 $\mathsf{P}$-完全问题。学界普遍猜想 $\mathsf{NC}\subsetneq\mathsf{P}$，即这些核心问题不存在多对数时间的多项式处理器并行加速。

尽管 $\mathrm{SAT}$ 在最坏情形下是 $\mathsf{NP}$-完全的，现代工业级 SAT 求解器借由**冲突驱动子句学习**（CDCL）在百万变元实例上仍能高效求解。下面通过一个小型手算算例说明其核心机制——1-UIP 学习与非时序回跳。

#### 例 11.18（CDCL 的 1-UIP 冲突归结与非时序回跳）

考察四个子句：$C_1=(\neg p\lor u)$，$C_2=(\neg p\lor v)$，$C_3=(\neg u\lor\neg v\lor\neg q)$，$C_4=(r\lor s)$。

1. 第 $1$ 决策层决定 $q=1$；第 $2$ 决策层决定 $r=1$（满足 $C_4$）；第 $3$ 决策层决定 $p=1$。
2. 在第 $3$ 层，单元传播由 $C_1$ 迫使 $u=1$（理由 $C_1$）、由 $C_2$ 迫使 $v=1$（理由 $C_2$），随即 $C_3$ 的三个文字全假，触发冲突。
3. **1-UIP 冲突归结**：当前第 $3$ 层文字有 $u,v,p$。将冲突子句 $C_3=(\neg u\lor\neg v\lor\neg q)$ 先与 $v$ 的理由 $C_2=(\neg p\lor v)$ 归结消去 $v$，得 $(\neg u\lor\neg q\lor\neg p)$；再与 $u$ 的理由 $C_1=(\neg p\lor u)$ 归结消去 $u$ 并去重，得

$$
C_{\mathrm{learn}} = (\neg q \lor \neg p).
$$

  此时 $C_{\mathrm{learn}}$ 中仅剩*唯一*一个当前层（第 $3$ 层）文字 $\neg p$（称 $p$ 为第一唯一蕴含点 1-UIP），其余文字最高所在层为第 $1$ 层（$\neg q$）。
4. **非时序回跳**：将 $C_{\mathrm{learn}}$ 加入子句库后，直接回跳至第 $1$ 层（跳过无关的第 $2$ 层决策 $r=1$），此时 $q=1$ 立即令 $C_{\mathrm{learn}}$ 成为单元子句并断言 $p=0$，无须穷举 $r$ 的另一分支。

> [!WARNING] 伪多项式陷阱与归约方向混淆
> 1. **将伪多项式时间误当多项式时间**：对例 11.6 的 $\mathrm{SUBSET\text{-}SUM}$，按目标和 $W$ 建表的动态规划耗时 $O(nW)$。但输入中 $W$ 采用二进制编码，仅占 $b=\lceil\log_2(W+1)\rceil$ 位，故 $O(nW)=O(n\cdot 2^b)$ 相对于输入位长仍是*指数时间*，绝不意味着 $\mathsf{P}=\mathsf{NP}$。
> 2. **颠倒归约方向或遗漏规模控制**：欲证新问题 $B$ 为 $\mathsf{NP}$-困难，必须构造*已知完全问题 $\le_p B$*（如 $\mathrm{3SAT}\le_p B$），而非反向将 $B$ 归约至 $\mathrm{3SAT}$；此外如定理 11.13 所示，即便逻辑等价，归约输出公式的位长也必须严格受控于输入的多项式。

## 11.4 算法实现：Rust 迷你 CDCL SAT 求解器与鸽笼原理实证

本节用零外部依赖的 Rust 2021 实现一台完整的迷你 CDCL SAT 求解器，集成三大现代 SAT 核心机制：

1. **两监视文字（2WL）单元传播**：每条长度 $\ge 2$ 的子句仅监视其前两个文字 `cl[0], cl[1]`；仅当被监视文字置假时才扫描该子句尝试迁移监视指针，避免回溯时维护监视链表。
2. **1-UIP 冲突分析与子句学习**：从冲突子句沿赋值轨迹 `trail` 逆向归结理由子句，直至当前决策层仅剩单个文字（1-UIP 断言文字），将其置于学习子句首位，次高层文字置于次位。
3. **非时序回跳**：依据次高层文字直接回跳至对应决策层并立即传播断言文字。

随后在两类经典基准上实测：将 Petersen 图与 $K_4$ 归约为 $3$-着色 SAT 实例验证可满足/不可满足性，并对鸽笼原理 $\mathrm{PHP}_n^{n+1}$（$n=3,4,5,6$）作 UNSAT 验证并观测冲突数与学习子句数的急剧增长。

### Rust 迷你 CDCL SAT 求解器（2WL + 1-UIP + 非时序回跳）

```rust
struct Cdcl {
    n: usize,
    clauses: Vec<Vec<usize>>,
    watches: Vec<Vec<usize>>,
    val: Vec<i8>,             // -1 未赋, 0 假, 1 真
    level: Vec<usize>,
    reason: Vec<Option<usize>>,
    trail: Vec<usize>,
    trail_lim: Vec<usize>,
    qhead: usize,
    unsat: bool,
    decisions: usize,
    conflicts: usize,
}

impl Cdcl {
    fn new(n: usize) -> Self {
        Self {
            n, clauses: vec![], watches: vec![vec![]; 2 * n],
            val: vec![-1; n], level: vec![0; n],
            reason: vec![None; n], trail: vec![],
            trail_lim: vec![], qhead: 0, unsat: false,
            decisions: 0, conflicts: 0,
        }
    }

    fn lval(&self, lit: usize) -> i8 {
        let v = self.val[lit >> 1];
        if v < 0 { -1 } else { v ^ ((lit & 1) as i8) }
    }

    fn enqueue(&mut self, lit: usize, rsn: Option<usize>) {
        let v = lit >> 1;
        self.val[v] = if lit & 1 == 0 { 1 } else { 0 };
        self.level[v] = self.trail_lim.len();
        self.reason[v] = rsn;
        self.trail.push(lit);
    }

    fn add_clause(&mut self, mut cl: Vec<usize>) {
        cl.sort_unstable();
        cl.dedup();
        for w in cl.windows(2) {
            if (w[0] ^ 1) == w[1] { return; } // 永真重言式
        }
        if cl.is_empty() { self.unsat = true; return; }
        if cl.len() == 1 {
            let lv = self.lval(cl[0]);
            if lv == 0 { self.unsat = true; }
            else if lv < 0 { self.enqueue(cl[0], None); }
            return;
        }
        let ci = self.clauses.len();
        self.watches[cl[0]].push(ci);
        self.watches[cl[1]].push(ci);
        self.clauses.push(cl);
    }

    // 两监视文字单元传播, 冲突时返回冲突子句编号
    fn propagate(&mut self) -> Option<usize> {
        while self.qhead < self.trail.len() {
            let flit = self.trail[self.qhead] ^ 1;
            self.qhead += 1;
            let wlist =
                std::mem::take(&mut self.watches[flit]);
            for i in 0..wlist.len() {
                let ci = wlist[i];
                if self.clauses[ci][0] == flit {
                    self.clauses[ci].swap(0, 1);
                }
                let first = self.clauses[ci][0];
                if self.lval(first) == 1 {
                    self.watches[flit].push(ci);
                    continue;
                }
                let mut moved = false;
                for k in 2..self.clauses[ci].len() {
                    if self.lval(self.clauses[ci][k]) != 0 {
                        self.clauses[ci].swap(1, k);
                        let nw = self.clauses[ci][1];
                        self.watches[nw].push(ci);
                        moved = true;
                        break;
                    }
                }
                if moved { continue; }
                self.watches[flit].push(ci);
                if self.lval(first) == 0 {
                    for &rem in &wlist[i + 1..] {
                        self.watches[flit].push(rem);
                    }
                    self.qhead = self.trail.len();
                    return Some(ci);
                }
                self.enqueue(first, Some(ci));
            }
        }
        None
    }

    // 1-UIP 冲突分析: 返回学习子句与非时序回跳层
    fn analyze(&self, confl: usize) -> (Vec<usize>, usize) {
        let dl = self.trail_lim.len();
        let mut seen = vec![false; self.n];
        let mut learnt = vec![0usize];
        let mut cnt = 0usize;
        let mut idx = self.trail.len();
        let mut cur = confl;
        let mut p: usize;
        loop {
            for &lit in &self.clauses[cur] {
                let v = lit >> 1;
                if !seen[v] && self.level[v] > 0 {
                    seen[v] = true;
                    if self.level[v] == dl { cnt += 1; }
                    else { learnt.push(lit); }
                }
            }
            loop {
                idx -= 1;
                p = self.trail[idx];
                if seen[p >> 1] { break; }
            }
            cnt -= 1;
            if cnt == 0 { break; }
            cur = self.reason[p >> 1].unwrap();
        }
        learnt[0] = p ^ 1;
        if learnt.len() == 1 { return (learnt, 0); }
        let mut bi = 1usize;
        for i in 2..learnt.len() {
            if self.level[learnt[i] >> 1]
                > self.level[learnt[bi] >> 1]
            {
                bi = i;
            }
        }
        learnt.swap(1, bi);
        let bt = self.level[learnt[1] >> 1];
        (learnt, bt)
    }

    fn backtrack(&mut self, target: usize) {
        while self.trail_lim.len() > target {
            let lim = self.trail_lim.pop().unwrap();
            while self.trail.len() > lim {
                let v = self.trail.pop().unwrap() >> 1;
                self.val[v] = -1;
                self.reason[v] = None;
            }
        }
        self.qhead = self.trail.len();
    }

    fn solve(&mut self) -> bool {
        if self.unsat { return false; }
        loop {
            if let Some(confl) = self.propagate() {
                self.conflicts += 1;
                if self.trail_lim.is_empty() { return false; }
                let (learnt, bt) = self.analyze(confl);
                self.backtrack(bt);
                if learnt.len() == 1 {
                    self.enqueue(learnt[0], None);
                } else {
                    let ci = self.clauses.len();
                    let assert_lit = learnt[0];
                    self.watches[learnt[0]].push(ci);
                    self.watches[learnt[1]].push(ci);
                    self.clauses.push(learnt);
                    self.enqueue(assert_lit, Some(ci));
                }
            } else {
                let next_v = (0..self.n)
                    .find(|&v| self.val[v] < 0);
                match next_v {
                    None => return true,
                    Some(v) => {
                        self.decisions += 1;
                        self.trail_lim.push(self.trail.len());
                        self.enqueue(2 * v, None);
                    }
                }
            }
        }
    }
}

fn build_3col(nv: usize, edges: &[(usize, usize)]) -> Cdcl {
    let mut s = Cdcl::new(3 * nv);
    let pos = |v: usize, c: usize| 2 * (3 * v + c);
    for v in 0..nv {
        s.add_clause(vec![pos(v, 0), pos(v, 1), pos(v, 2)]);
        for c1 in 0..3 {
            for c2 in (c1 + 1)..3 {
                s.add_clause(
                    vec![pos(v, c1) ^ 1, pos(v, c2) ^ 1],
                );
            }
        }
    }
    for &(u, v) in edges {
        for c in 0..3 {
            s.add_clause(vec![pos(u, c) ^ 1, pos(v, c) ^ 1]);
        }
    }
    s
}

fn build_php(holes: usize) -> Cdcl {
    let pigs = holes + 1;
    let mut s = Cdcl::new(pigs * holes);
    let lit = |i: usize, j: usize| 2 * (i * holes + j);
    for i in 0..pigs {
        s.add_clause((0..holes).map(|j| lit(i, j)).collect());
    }
    for j in 0..holes {
        for i1 in 0..pigs {
            for i2 in (i1 + 1)..pigs {
                s.add_clause(
                    vec![lit(i1, j) ^ 1, lit(i2, j) ^ 1],
                );
            }
        }
    }
    s
}

fn main() {
    // 1. Petersen 图 (10 点 15 边) 3-着色 SAT 验证
    let pet = [
        (0,1),(1,2),(2,3),(3,4),(4,0),(0,5),(1,6),(2,7),
        (3,8),(4,9),(5,7),(7,9),(9,6),(6,8),(8,5),
    ];
    let mut sp = build_3col(10, &pet);
    assert!(sp.solve());
    for &(u, v) in &pet {
        let cu = (0..3)
            .find(|&c| sp.val[3 * u + c] == 1).unwrap();
        let cv = (0..3)
            .find(|&c| sp.val[3 * v + c] == 1).unwrap();
        assert_ne!(cu, cv);
    }
    println!(
        "3COL Petersen: SAT (dec={}, conf={})",
        sp.decisions, sp.conflicts
    );

    // 2. K4 (4 点 6 边) 3-着色 UNSAT 验证
    let k4 = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)];
    let mut sk = build_3col(4, &k4);
    assert!(!sk.solve());
    println!(
        "3COL K4: UNSAT (dec={}, conf={})",
        sk.decisions, sk.conflicts
    );

    // 3. 鸽笼原理 PHP(n+1 -> n) UNSAT 验证与冲突增长观测
    for h in 3..=6 {
        let mut sh = build_php(h);
        assert!(!sh.solve());
        println!(
            "PHP({}->{}): UNSAT (dec={}, conf={})",
            h + 1, h, sh.decisions, sh.conflicts
        );
    }
}
```

**实际运行输出与解读**：

```text
3COL Petersen: SAT (dec=6, conf=0)
3COL K4: UNSAT (dec=5, conf=6)
PHP(4->3): UNSAT (dec=8, conf=9)
PHP(5->4): UNSAT (dec=36, conf=37)
PHP(6->5): UNSAT (dec=148, conf=149)
PHP(7->6): UNSAT (dec=589, conf=590)
```

CDCL 求解器借两监视文字单元传播仅经 $6$ 次决策、零次冲突便求出 Petersen 图的合法 $3$-着色并经逐边校验无误，经 $6$ 次冲突即证伪 $K_4$ 的 $3$-可着色性。更值得深思的是鸽笼原理 $\mathrm{PHP}_n^{n+1}$ 的冲突曲线：$n=3,4,5,6$ 时冲突数从 $9$ 依次增至 $37, 149, 590$，每增一洞几乎增长约 $4$ 倍。原因并非求解器实现低效，而是 CDCL 的每次冲突学习都能展开为一段多项式长度的归结推导，最终根层冲突给出完整的**归结反驳**；第 12 章的 Haken 定理将严格证明，任何针对 $\mathrm{PHP}_n^{n+1}$ 的归结证明都必然付出指数级步数。

> [!NOTE] 多维视角与跨卷贯通：从逻辑归结、计算局部性到证明复杂度与交互证明
> 本章的资源复杂度与逻辑刻画为后续计算理论诸章奠定了直接枢纽：
>
> 1. **逻辑完备性与 SAT 求解**：卷二第 1 章的命题归结完备性确保任何不可满足 CNF 必存在归结反驳；本章 CDCL 通过 2WL 传播与 1-UIP 冲突学习将静态归结规则工程化为高效搜索，同时第 12 章将从证明复杂度角度标定归结系统的指数极限。
> 2. **从非一致电路到计数与随机证明**：第 12 章将在本章多项式层级 $\mathsf{PH}$ 基础上证明 Karp–Lipton 定理（若 $\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}$ 则 $\mathsf{PH}$ 坍缩至 $\Sigma_2^{\mathsf{P}}$）；第 13 章把 $\mathsf{NP}$ 的“存在解”推广为“统计解的个数” $\sharpP$（Toda 定理给出 $\mathsf{PH}\subseteq\mathsf{P}^{\sharpP}$）；第 14 章则通过算术化打破定理 11.3 的相对化障碍，证明 $\mathsf{IP}=\mathsf{PSPACE}$。

## 本章习题

1. **11.1** **[基础]**  证明包含链 $\mathsf{P}\subseteq\mathsf{NP}\cap\mathsf{coNP}\subseteq\mathsf{PSPACE}$；并证明若 $\mathsf{NP}\neq\mathsf{coNP}$，则必有 $\mathsf{P}\neq\mathsf{NP}$。
2. **11.2** **[基础]**  严格验证例 11.6 中 $\mathrm{3SAT}\le_p\mathrm{SUBSET\text{-}SUM}$ 的归约正确性与多项式时间开销，并解释为何 $\mathrm{SUBSET\text{-}SUM}$ 存在 $O(nW)$ 时间的动态规划算法并不违背 $\mathsf{P}\neq\mathsf{NP}$ 猜想。
3. **11.3** **[进阶]**  证明有向图可达性问题 $\mathrm{PATH}$ 在对数空间归约下是 $\mathsf{NL}$-完全的；并解释定理 11.11（Savitch 定理）中 $\mathrm{Reach}(u,v,k)$ 的基例 $k=0$ 为何必须允许 $0$ 步（即 $u=v$），再推导中点二分法的确定性最坏时间上界 $2^{O(s(n)^2)}$。
4. **11.4** **[进阶]**  独立给出命题 11.14 中“若 $\mathsf{NP}=\mathsf{coNP}$ 则 $\mathsf{PH}=\mathsf{NP}$”的完整证明，并进一步证明：若 $\mathsf{P}=\mathsf{PSPACE}$，则对于一切 $k\ge 1$ 均有 $\Sigma_k^{\mathsf{P}}=\Pi_k^{\mathsf{P}}=\mathsf{P}$。
5. **11.5** **[挑战]**  证明对任意固定整数 $k\ge 1$，有限无向图的“$k$-可着色性”可由一条 $\exists\mathrm{SO}$ 语句定义；再针对有限无向图类证明“图连通性”不能由任何纯一阶逻辑（$\mathrm{FO}$）语句定义，说明为何卷二第 1 章的一阶紧致性定理无法直接否定有限图上的 $\mathrm{FO}$ 可定义性，并借助卷二第 1 章的 Ehrenfeucht–Fraïssé 博弈在单圈与双不交圈之间构造复制者的显式必胜策略；最后证明图连通性可在无需内置线序的最小不动点逻辑 $\mathrm{FO}(\mathrm{LFP})$ 中定义。
6. **11.6** **[编程]**  编写自包含 Rust 2021 程序实现两项空间算法验证：(1) 实现 Savitch 中点递归 `reach(u,v,k)` 并统计递归调用次数，在 $5$ 顶点有向链加入回边 $(4,1)$ 后检验反向可达性与调用树膨胀；(2) 按定理 11.12 模拟 Immerman–Szelepcsényi 归纳计数，在含两个分量（$0\to 1\to 2\to 3\to 1$ 与 $4\to 5$）的有向图上逐轮算出精确可达点数序列 $c_0,\dots,c_5$，认证 $5$ 不可达并与 BFS 交叉核验。
