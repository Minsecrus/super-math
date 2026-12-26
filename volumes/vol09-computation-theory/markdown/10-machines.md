# 第 10 章 形式语言、时序逻辑、可计算性与 Kolmogorov 复杂度

> [!TIP] 记忆层级、无限迹与不可判定边界
> 计算能力的本质差异，取决于机器在处理输入时可调用的记忆结构与控制自由度。一条从弱到强的谱系贯穿着整个理论计算机科学：
>
> 1. **有限记忆与商结构**：判断二进制整数能否被 $3$ 整除，只需在逐位读取时维护当前余数 $r\in\{0,1,2\}$，所有产生相同余数的前缀对未来后缀完全不可区分；商掉这种等价关系即得唯一的最小确定有限自动机。
> 2. **栈、无限运行与模型检验**：检验任意深度嵌套括号需要一个后进先出的栈；而验证并发协议“每次请求最终必有响应”则必须考察无限执行迹，此时将系统状态图与否定性质的 Büchi 自动机作乘积，把无限反例规约为有限图上的可达接受环。
> 3. **通用计算与不可压缩极限**：一旦赋予机器可读写且无界延伸的纸带，单台通用图灵机即可解释一切程序；但自指与对角线法随之给出不可判定的界限——停机问题、一切非平凡语义性质以及字符串的最短程序描述长度，均无法由算法判定。
>
> 本章系统建立这条从自动机到可计算性与算法信息论的完整骨架；第 11 章将在此通用计算模型上施加时间与空间预算，展开复杂度理论的定量刻画。

## 10.1 正则语言、Chomsky 谱系与时序逻辑模型检验

固定有限字母表 $\Sigma$，记 $\Sigma^*$ 为 $\Sigma$ 上全体有限字符串（含空串 $\varepsilon$）在拼接运算下构成的自由幺半群，子集 $L\subseteq \Sigma^*$ 称为一个**形式语言**。

> [!NOTE] 定义 10.1（确定有限自动机与 Myhill–Nerode 右同余）
> 一台**确定有限自动机**（DFA）是五元组 $M=(Q,\Sigma,\delta,q_0,F)$，其中 $Q$ 为有限状态集，$q_0\in Q$ 为初态，$F\subseteq Q$ 为接受态集，$\delta:Q\times\Sigma\to Q$ 为**转移函数**（其有限查表表示称为转移表）。将 $\delta$ 递归扩张为 $\hat{\delta}:Q\times\Sigma^*\to Q$：$\hat{\delta}(q,\varepsilon)\coloneqq q$，$\hat{\delta}(q,wa)\coloneqq\delta(\hat{\delta}(q,w),a)$（$w\in\Sigma^*, a\in\Sigma$）。称 $L(M)\coloneqq\{w\in\Sigma^* : \hat{\delta}(q_0,w)\in F\}$ 为 $M$ 识别的语言；若语言 $L$ 可被某台 DFA 识别，则称 $L$ 为**正则语言**。
>
> 对任意语言 $L\subseteq\Sigma^*$，在 $\Sigma^*$ 上定义**右同余**等价关系 $\sim_L$：对 $u,v\in\Sigma^*$，
>
> $$
> u \sim_L v \iff \forall w\in\Sigma^*,\quad (uw\in L \iff vw\in L).
> $$
>
> 若 $u\not\sim_L v$，则存在 $w\in\Sigma^*$ 使 $uw$ 与 $vw$ 恰有一者属于 $L$，称此 $w$ 为 $u$ 与 $v$ 的**可区分后缀**。关系 $\sim_L$ 具有**右不变性**：若 $u\sim_L v$，则对任意 $a\in\Sigma$ 均有 $ua\sim_L va$（因对任意后缀 $w$，$u(aw)\in L\iff v(aw)\in L$）。等价类之集 $\Sigma^*/{\sim_L}$ 的基数称为 $\sim_L$ 的**指数**（index），记作 $\mathrm{ind}(\sim_L)$。

> [!IMPORTANT] 定理 10.2（Myhill–Nerode 最小自动机定理）
> 对任意语言 $L\subseteq\Sigma^*$，以下三个命题等价：
>
> 1. $L$ 是正则语言；
> 2. $L$ 是 $\Sigma^*$ 上某个有限指数右不变等价关系的若干等价类之并；
> 3. 右同余 $\sim_L$ 具有有限指数 $k = \mathrm{ind}(\sim_L) < \infty$。
>
> 而且当 $L$ 正则时，任何识别 $L$ 的 DFA 至少有 $k$ 个状态；存在恰有 $k$ 个状态的商自动机 $M_L$ 识别 $L$，且所有状态数为 $k$ 的极小 DFA 均与 $M_L$ 同构（仅差状态重命名）。

**证明.** $(1)\Rightarrow(2)$：设 DFA $M=(Q,\Sigma,\delta,q_0,F)$ 识别 $L$。在 $\Sigma^*$ 上定义 $u\equiv_M v \iff \hat{\delta}(q_0,u)=\hat{\delta}(q_0,v)$。显然 $\equiv_M$ 是等价关系，其等价类数不超过 $|Q|<\infty$；对任意 $a\in\Sigma$，$\hat{\delta}(q_0,ua)=\delta(\hat{\delta}(q_0,u),a)$ 表明 $\equiv_M$ 右不变；且 $L=\bigcup_{q\in F}\{u : \hat{\delta}(q_0,u)=q\}$ 是若干等价类之并。

$(2)\Rightarrow(3)$：设 $\equiv$ 为有限指数的右不变等价关系且 $L$ 是其若干类之并。若 $u\equiv v$，对任意 $w\in\Sigma^*$ 反复应用右不变性得 $uw\equiv vw$，因 $L$ 由 $\equiv$-类拼成，故 $uw\in L\iff vw\in L$，从而 $u\sim_L v$。这表明 $\equiv$ 细化 $\sim_L$（每个 $\sim_L$-类是若干 $\equiv$-类之并），因此 $\mathrm{ind}(\sim_L)\le \mathrm{ind}(\equiv) < \infty$。特别地，取 $\equiv$ 为任意识别 $L$ 的 DFA 所诱导的 $\equiv_M$，立得 $|Q|\ge \mathrm{ind}(\equiv_M)\ge \mathrm{ind}(\sim_L)=k$。

$(3)\Rightarrow(1)$：设 $\mathrm{ind}(\sim_L)=k<\infty$。构造商自动机 $M_L = (Q_L,\Sigma,\delta_L,[\varepsilon],F_L)$，其中 $Q_L \coloneqq \Sigma^*/{\sim_L}$，$F_L \coloneqq \{[u] : u\in L\}$，转移定义为 $\delta_L([u],a) \coloneqq [ua]$。由 $\sim_L$ 的右不变性，$u\sim_L v\Rightarrow ua\sim_L va$，故 $\delta_L$ 良定义；取空后缀 $w=\varepsilon$ 可见 $u\sim_L v \Rightarrow (u\in L\iff v\in L)$，故 $F_L$ 良定义。对串长作归纳立得 $\hat{\delta}_L([\varepsilon],w)=[w]$，因此 $w\in L(M_L)\iff [w]\in F_L\iff w\in L$。

最后证极小 DFA 的同构唯一性。设 $M=(Q,\Sigma,\delta,q_0,F)$ 识别 $L$ 且 $|Q|=k$。因 $|Q|=k=\mathrm{ind}(\sim_L)$，每个状态必从 $q_0$ 可达（否则删去不可达态将得到状态数 $<k$ 的 DFA，矛盾），且对任意 $u,v\in\Sigma^*$，$\hat{\delta}(q_0,u)=\hat{\delta}(q_0,v)\iff u\sim_L v$（因映射 $\phi:\hat{\delta}(q_0,u)\mapsto [u]$ 是 $k$ 元集间的满射，必为双射）。直接验证 $\phi(q_0)=[\varepsilon]$，$\phi(\delta(\hat{\delta}(q_0,u),a))=[ua]=\delta_L(\phi(\hat{\delta}(q_0,u)),a)$，且 $q\in F\iff \phi(q)\in F_L$，故 $\phi$ 是 $M\to M_L$ 的自动机同构。 $\blacksquare$

Myhill–Nerode 定理是正则性的*充要*判准，而常见的泵引理仅仅是必要条件。下面并置一个精确极小化算例与一个经典的泵引理逆命题反例。

#### 例 10.3（二进制模 $3$ 极小自动机与满足泵引理的非正则反例）

1. **二进制模 $3$ 整除语言**：设 $\Sigma=\{0,1\}$，$L_3$ 为将空串视为 $0$、其余串按高位在前解释为无符号二进制整数且能被 $3$ 整除的语言。状态集 $Q=\{0,1,2\}$ 记录当前余数，初态 $0$，接受态 $F=\{0\}$，转移 $\delta(r,b)=(2r+b)\bmod 3$。三个前缀 $\varepsilon, 1, 10$ 的余数依次为 $0,1,2$：后缀 $\varepsilon$ 区分 $0$ 与 $1,2$；后缀 $1$ 使余数 $1$ 变为 $(2\cdot 1+1)\bmod 3=0$ 而使余数 $2$ 变为 $(2\cdot 2+1)\bmod 3=2$，从而区分 $1$ 与 $2$。因此 $\mathrm{ind}(\sim_{L_3})=3$，该 $3$ 状态 DFA 唯一极小。
2. **反例：满足泵引理的非正则语言**：在 $\Sigma=\{a,b,c\}$ 上考虑

$$
L_{\mathrm{pump}} \coloneqq \{b^j c^k : j,k\ge 0\} \cup \{a^i b^n c^n : i\ge 1,\ n\ge 0\}.
$$

  首先验证 $L_{\mathrm{pump}}$ 满足泵引理（取泵长度 $p=1$）：对任意 $w\in L_{\mathrm{pump}}$ 且 $|w|\ge 1$，令 $x=\varepsilon$、$y$ 为 $w$ 的首字符、$z$ 为其余部分，则 $|xy|=1\le p$ 且 $|y|=1\ge 1$。若 $w=b^j c^k$，则 $y\in\{b,c\}$，对一切 $m\ge 0$ 仍有 $xy^m z\in b^*c^*\subseteq L_{\mathrm{pump}}$；若 $w=a^i b^n c^n$（$i\ge 1$），则 $y=a$，当 $m=0$ 且 $i=1$ 时 $xy^0 z=b^n c^n\in b^*c^*\subseteq L_{\mathrm{pump}}$，当 $m=0,i\ge 2$ 或 $m\ge 1$ 时 $xy^m z=a^{i+m-1}b^n c^n\in L_{\mathrm{pump}}$。然而 $L_{\mathrm{pump}}$ *不是正则语言*：考察无穷前缀族 $\{a b^m\}_{m\ge 1}$；对任意 $m\neq m'$，后缀 $c^m$ 满足 $ab^m c^m\in L_{\mathrm{pump}}$ 而 $ab^{m'} c^m\notin L_{\mathrm{pump}}$，故 $\mathrm{ind}(\sim_{L_{\mathrm{pump}}})=\infty$，由定理 10.2 知 $L_{\mathrm{pump}}$ 非正则。

突破有限记忆后，为自动机配备无限深度的后进先出栈便得到**下推自动机**（PDA），它精确识别由上下文无关文法（CFG，产生式形如 $A\to\alpha$）生成的语言，例如 $L_{\mathrm{eq}}=\{a^n b^n : n\ge 0\}$（文法 $S\to aSb\mid\varepsilon$）。进一步允许在线性输入带界内自由读写，则进入上下文有关语言；取消带长限制，便抵达图灵机可识别语言。这四个嵌套语言类构成**Chomsky 谱系**，总结于表 10.1（严格包含 $\mathcal{L}_3\subsetneq\mathcal{L}_2\subsetneq\mathcal{L}_1\subsetneq\mathcal{L}_0$）。



**表 10.1：Chomsky 谱系四类形式语言与等价计算模型**



| 层级 | 语言类 | 识别自动机 | 典型分离语言 |
| --- | --- | --- | --- |
| 3 型 | 正则语言 | DFA / NFA | $(0+1)^* 00$ |
| 2 型 | 上下文无关 | 非确定 PDA | $\{a^n b^n : n\ge 0\}$ |
| 1 型 | 上下文有关 | 线性有界自动机 | $\{a^n b^n c^n : n\ge 0\}$ |
| 0 型 | 递归可枚举 | 图灵机（TM） | 停机语言 $\mathrm{HALT}_{\mathrm{TM}}$ |

上述自动机均处理有限字符串，而操作系统、协议与硬件电路旨在永不停机地响应外部事件，其一次执行对应无穷序列（$\omega$-字）$\pi = s_0 s_1 s_2\cdots\in S^\omega$。为对这类反应式系统的性质作形式化规约与自动检验，引入**时序逻辑**与 $\omega$-自动机。

> [!NOTE] 定义 10.4（Kripke 结构、LTL/CTL 与 Büchi 自动机）
> 固定有限原子命题集 $\mathrm{AP}$。一个**Kripke 结构**是四元组 $K=(S,S_0,R,\ell)$，其中 $S$ 为有限状态集，$S_0\subseteq S$ 为初态集，$R\subseteq S\times S$ 为全转移关系（每状态至少有一条出边），$\ell:S\to 2^{\mathrm{AP}}$ 标出各状态成立的命题集合。
>
> 1. **线性时序逻辑**（LTL）在单条无限路径 $\pi=s_0 s_1\cdots$ 上递归解释，记 $\pi^i\coloneqq s_i s_{i+1}\cdots$：原子命题 $\pi\models p\iff p\in\ell(s_0)$；下一时刻 $\pi\models \mathrm{X}\varphi\iff \pi^1\models\varphi$；直到算子 $\pi\models \varphi\,\mathrm{U}\,\psi\iff \exists j\ge 0,\ \pi^j\models\psi\text{ 且 }\forall 0\le i<j,\ \pi^i\models\varphi$。由此派生“最终” $\mathrm{F}\varphi \coloneqq \top\,\mathrm{U}\,\varphi$ 与“恒常” $\mathrm{G}\varphi \coloneqq \neg\mathrm{F}\neg\varphi$。称 $K\models\varphi$，若从 $S_0$ 出发的每条无限路径均满足 $\varphi$。
> 2. **计算树逻辑**（CTL）在状态处解释，每个时序算子前必须紧跟路径量词 $\mathrm{A}$（所有路径）或 $\mathrm{E}$（存在路径），例如 $s\models \mathrm{AF}\,p$ 意为从 $s$ 出发的每条路径最终到达 $p$，$s\models \mathrm{AG}\,\mathrm{EF}\,p$ 意为沿任意路径到达的任意状态仍存在一条通往 $p$ 的出路。
> 3. **非确定 Büchi 自动机**（NBA）是五元组 $\mathcal{A}=(Q,\Sigma,\Delta,Q_0,F)$，其中 $\Delta\subseteq Q\times\Sigma\times Q$ 为转移关系，$Q_0,F\subseteq Q$ 为初态集与接受态集。对无限字 $w=a_0 a_1\cdots\in\Sigma^\omega$，若存在状态序列 $\rho=q_0 q_1\cdots\in Q^\omega$ 满足 $q_0\in Q_0$、$(q_i,a_i,q_{i+1})\in\Delta$（$\forall i\ge 0$）且 $\{i\ge 0 : q_i\in F\}$ *无穷*（无穷多次访问 $F$），则称 $\mathcal{A}$ 接受 $w$。

LTL 与 CTL 的表达力互不包含。例如在一个允许无限重试的打印任务模型 $0\to 1$、$1\to\{2,3\}$、$2\to 1$、$3\to 3$（仅状态 $3$ 满足完成命题 $p$）中，从初态 $0$ 出发成立 CTL 公式 $\mathrm{AG}\,\mathrm{EF}\,p$（随时还有机会完成），但 $\mathrm{AF}\,p$ 与 LTL 公式 $\mathrm{F}\,p$ 均被无限重试路径 $0,1,2,1,2,\dots$ 证伪。要自动判定 $K\models\varphi$（LTL 模型检验），核心工具正是 Büchi 自动机。

任何 LTL 公式 $\psi$ 均可有效编译为识别其全部满足迹的 NBA $\mathcal{A}_\psi$（规模至多 $2^{O(|\psi|)}$）。检验 $K\models\varphi$ 等价于判断是否存在路径违反 $\varphi$，即检验语言交 $L(K)\cap L(\mathcal{A}_{\neg\varphi})$ 是否非空。为此构造有限有向**乘积图** $G = K\times\mathcal{A}_{\neg\varphi}$：顶点集 $V=S\times Q$，初始点集 $V_0=\{(s,q) : s\in S_0,\ \exists q_0\in Q_0,\ (q_0,\ell(s),q)\in\Delta\}$，有向边 $(s,q)\to (s',q')$ 存在当且仅当 $(s,s')\in R$ 且 $(q,\ell(s'),q')\in\Delta$，接受点集 $F_\times \coloneqq S\times F$。

> [!IMPORTANT] 定理 10.5（Büchi 可达接受环判准（Lasso 判据））
> 设 $G=(V,E,V_0,F_\times)$ 为有限 Kripke 结构与否定性质 NBA $\mathcal{A}_{\neg\varphi}$ 的乘积图。则 $K\not\models\varphi$ 当且仅当存在 $v_0\in V_0$ 与 $v^*\in F_\times$，使得 $G$ 中存在从 $v_0$ 到 $v^*$ 的有向路径（前缀 $\alpha$）以及从 $v^*$ 出发回到 $v^*$ 的*非空*有向闭路（环 $\beta$）。等价地，$G$ 中存在从 $V_0$ 可达、包含至少一个接受顶点且至少含一条有向边的**强连通分量**（SCC）。

**证明.** （$\Rightarrow$）若 $K\not\models\varphi$，则乘积图 $G$ 存在从某 $v_0\in V_0$ 出发的无限路径 $u_0\to u_1\to u_2\to\cdots$，其中无限多个下标 $i$ 满足 $u_i\in F_\times$。因为接受集 $F_\times\subseteq V$ 有限，由鸽笼原理必存在某个接受顶点 $v^*\in F_\times$ 在路径中出现至少两次：记 $u_j=u_k=v^*$（$0\le j < k$）。于是子路径 $u_0\to\cdots\to u_j$ 给出从 $v_0$ 到 $v^*$ 的可达路径，而 $u_j\to u_{j+1}\to\cdots\to u_k$ 是一条长 $k-j\ge 1$ 的非空有向闭路。特别地，$v^*$ 所在 SCC 至少包含边 $(u_j,u_{j+1})$ 且从 $v_0$ 可达。

（$\Leftarrow$）若存在 $v_0\in V_0$ 至 $v^*\in F_\times$ 的路径 $\alpha$ 及过 $v^*$ 的非空闭路 $\beta$（等价地，若某可达 SCC 含 $v^*\in F_\times$ 且至少含一条边 $(x,y)$，则因 SCC 强连通存在 $v^*\rightsquigarrow x\to y\rightsquigarrow v^*$ 构成非空闭路 $\beta$），则无限套索（lasso）路径 $\alpha\beta^\omega$ 无穷多次访问 $v^*\in F_\times$；将其投影至第一分量 $S$ 即得满足 $\neg\varphi$ 的合法系统执行迹，故 $K\not\models\varphi$。 $\blacksquare$

在算法实现上，除 Tarjan 线性时间求 SCC 外，还可采用**嵌套深度优先搜索**（Nested DFS）：外层 DFS 按后序退出每个顶点，一旦退出一个接受顶点 $v^*\in F_\times$，立即启动内层 DFS 检查 $v^*$ 是否可达自身。内层访问标记可在全图共享。事实上，设 $v^*$ 是按退出次序首个在非空闭路上的接受顶点。若此前某次内层搜索已标记该闭路上的点，则其起点能到达尚未退出的 $v^*$。这条路径必经过当时外层搜索栈上的祖先，否则外层搜索早已完成对 $v^*$ 的访问。于是此前的起点本身也在非空闭路上，矛盾。因此内层搜索不会漏掉首条接受闭路，从而在 $O(|V|+|E|)$ 时间与极低内存下直接输出具体套索反例 $\alpha\beta^\omega$。

#### 例 10.6（请求-响应性质 $\mathrm{G}(r\to\mathrm{F}a)$ 的否定自动机）

考虑活性性质 $\varphi=\mathrm{G}(r\to\mathrm{F}a)$（每次请求 $r$ 在当前或未来必有应答 $a$），其否定为 $\neg\varphi\equiv \mathrm{F}(r\land\mathrm{G}\neg a)$（某次请求后永无应答）。用 $2$ 状态 NBA $\mathcal{A}_{\neg\varphi}$ 识别它：初态 $q_{\mathrm{seek}}$ 读任意字母均可自环等待，当读到含 $r$ 且不含 $a$ 的字母时可非确定跳转至接受态 $q_{\mathrm{wait}}$；状态 $q_{\mathrm{wait}}$ 仅在读到不含 $a$ 的字母时维持自环。任何接受运行必无穷次经过 $q_{\mathrm{wait}}$，而进入 $q_{\mathrm{wait}}$ 后无法返回，故首次跳转时刻恰好见证一次永未获答的请求。注意：在乘积图中，孤立无自环的接受顶点虽然自成平凡 SCC，但不含非空闭路，不能作为无限反例。

将有限自动机从线性词推广至树结构与更一般的无穷接受条件，同时从时序逻辑上升至不动点演算与程序逻辑，便构成形式化验证的完整理论谱系。

> [!IMPORTANT] 定理 10.7（树与奇偶自动机及 Büchi–Elgot–Trakhtenbrot 定理（$\mathrm{MSO}=\mathrm{Reg}$））
> 1. **树自动机与奇偶自动机**：在有限标号树上，自底向上或自顶向下非确定有限树自动机识别正则树语言，例如上下文无关文法的全部语法分析树集合恰构成正则树语言。在无穷字与无穷树上，**奇偶自动机**（parity automaton）为每个状态赋予有限整数优先级 $\Omega:Q\to\{0,1,\dots,d\}$，要求接受运行中无穷次出现状态的最小优先级为*偶数*（也可统一改用最大优先级约定）；对无穷树则要求运行树的每条无穷分支均满足该偶条件。奇偶条件严格统一了 Büchi（优先级 $\{0,1\}$）与余 Büchi（优先级 $\{1,2\}$）条件。在求补方面，无穷字上的转移完备的确定奇偶自动机仅须将所有优先级加 $1$ 即可线性时间求补；而在无穷树上，自顶向下确定奇偶树自动机要求全部分支同时满足偶条件，其补语言要求存在至少一条分支满足奇条件，故仅把优先级加 $1$ 无法得到补自动机，必须同时将优先级加 $1$ 并对分支转移条件作对偶化——将全称合取 $\land$ 与存在析取 $\lor$ 互换，从而在交替奇偶树自动机框架内实现线性时间求补。这一对偶求补性质直接源于双人无穷**奇偶博弈**的无记忆位置决定性，并构成 Rabin 无穷树理论 $\mathrm{S2S}$ 可判定性的核心支柱。
> 2. **Büchi–Elgot–Trakhtenbrot 定理（$\mathrm{MSO}=\mathrm{Reg}$）**：将非空有限字 $w=a_1\cdots a_n\in\Sigma^+$ 视作有限关系结构 $\mathcal{M}_w\coloneqq(\{1,\dots,n\}, <, \{P_a\}_{a\in\Sigma})$（$P_a(i)\iff a_i=a$）。记**一元二阶逻辑**（$\mathrm{MSO}$）为一阶逻辑添入对位置子集的量化 $\exists X,\forall X$。则语言 $L\subseteq\Sigma^+$ 是正则语言，当且仅当存在 $\mathrm{MSO}$ 句子 $\varphi$ 使得 $L=\{w\in\Sigma^+ : \mathcal{M}_w\models\varphi\}$（在无穷字上同理有 $\mathrm{MSO}=\omega\text{-}\mathrm{Reg}$）。

**证明.** 简述 $\mathrm{MSO}=\mathrm{Reg}$ 的双向核心论证：（$\mathrm{Reg}\Rightarrow\mathrm{MSO}$）给定识别 $L$ 的 DFA $M=(Q,\Sigma,\delta,q_0,F)$，引入 $|Q|$ 个一元集合变元 $\{X_q\}_{q\in Q}$ 表示运行中处于状态 $q$ 的位置集合，用 $\exists X_{q_0}\cdots\exists X_{q_m}$ 断言 $\{X_q\}$ 构成位置集的划分、首位置按 $q_0$ 与 $a_1$ 进入正确状态、相邻位置遵循转移表 $\delta$ 且末位置落入 $\bigcup_{q\in F} X_q$，该 $\mathrm{MSO}$ 句子精确定义 $L(M)$。（$\mathrm{MSO}\Rightarrow\mathrm{Reg}$）将含自由变元的公式编码为扩张字母表 $\Sigma\times\{0,1\}^k$ 上的语言，对公式结构作归纳：原子公式显然正则，布尔联结词对应正则语言的并、补封闭性，存在量词 $\exists X\,\psi$ 对应删除新比特轨的同态投影（非确定化后由子集构造仍正则）。 $\blacksquare$

> [!NOTE] 定义 10.8（互模拟与模态 $\mu$-演算）
> 1. **互模拟（Bisimulation）**：设 $K_1=(S_1,R_1,\ell_1)$ 与 $K_2=(S_2,R_2,\ell_2)$ 为 Kripke 结构。二元关系 $Z\subseteq S_1\times S_2$ 称为**互模拟**，若对一切 $(s,t)\in Z$ 均满足：(i) $\ell_1(s)=\ell_2(t)$；(ii) *正向模拟*：若 $(s,s')\in R_1$，则存在 $t'$ 使 $(t,t')\in R_2$ 且 $(s',t')\in Z$；(iii) *逆向模拟*：若 $(t,t')\in R_2$，则存在 $s'$ 使 $(s,s')\in R_1$ 且 $(s',t')\in Z$。互模拟状态满足完全相同的模态、CTL 与 $\mu$-演算公式；van Benthem 定理进一步刻画了基本模态逻辑恰是一阶逻辑中对互模拟保持不变的片段。
> 2. **模态 $\mu$-演算（Modal $\mu$-Calculus，$L_\mu$）**：在模态逻辑中引入针对*正出现*集合变元 $X$ 的最小不动点算子 $\mu X.\,\varphi(X)$ 与最大不动点算子 $\nu X.\,\varphi(X)$。因为正出现保证状态集算子 $\Phi_\varphi:2^S\to 2^S$ 单调，由完备格上的 Knaster–Tarski 不动点定理，最小与最大不动点总唯一存在且分别为 $\bigcap\{T : \Phi_\varphi(T)\subseteq T\}$ 与 $\bigcup\{T : T\subseteq\Phi_\varphi(T)\}$。所有常规时序逻辑均可嵌入 $L_\mu$，例如 $\mathrm{EF}\,p \equiv \mu X.\,(p\lor\Diamond X)$（可达性为最小不动点）与 $\mathrm{AG}\,p \equiv \nu X.\,(p\land\Box X)$（不变性为最大不动点），其模型检验问题精确等价于求解有限奇偶博弈。

除了对反应式状态机作模型检验，验证指令式与堆内存程序的经典演绎系统分别是 Hoare 逻辑与分离逻辑。

> [!NOTE] 定义 10.9（Hoare 逻辑与分离逻辑（Separation Logic））
> 1. **Hoare 逻辑**：核心判断为部分正确性 **Hoare 三元组** $\{P\}\,C\,\{Q\}$，意为“若执行前满足前置条件 $P$ 且程序 $C$ 终止，则终止状态必满足后置条件 $Q$”。其推理系统由赋值公理 $\{P[e/x]\}\,x\coloneqq e\,\{P\}$、顺序复合、条件分支、强化前件、弱化后件的后果规则，以及刻画循环的核心**循环不变式规则**构成：
>
> $$
> \frac{\{I\land B\}\,C\,\{I\}}{\{I\}\,\mathbf{while}\;B\;\mathbf{do}\;C\,\{I\land\neg B\}},
> $$
>
>   （若再证明循环体在 $I\land B$ 下必终止，并配以在良基序上严格递减的循环变体，则升级为保证终止的完全正确性证明；在断言语言表达力充分且可用全部真断言时，部分正确性系统相对完备，即 Cook 相对完备性）。
> 2. **分离逻辑**：面对指针别名（aliasing）与动态堆内存修改，在断言语言中引入**分离合取**（separating conjunction）$P * Q$：堆 $h$ 满足 $P*Q$ 当且仅当 $h$ 可拆为两个定义域不相交的子堆 $h=h_1\uplus h_2$ 使 $h_1\models P$ 且 $h_2\models Q$（并配以伴随蕴含魔杖 $P\mathrel{-\!*}Q$）。分离合取赋予程序验证局部模块化的**框架规则**（Frame Rule）：
>
> $$
> \frac{\{P\}\,C\,\{Q\}}{\{P * R\}\,C\,\{Q * R\}}
>     \qquad\bigl(\text{要求 }C\text{ 修改的变量与 }R\text{ 的自由变元不相交}\bigr),
> $$
>
>   使只需在程序触及的最小足迹（footprint）上验证局部规约，即可自动组合到全局内存状态。

## 10.2 图灵机、通用图灵机与计算模型的等价性

为了刻画最一般的算法概念，将有限控制与单向延伸（或双向无界）的可读写纸带结合，得到图灵机模型。

> [!NOTE] 定义 10.10（确定单带图灵机与可判定性）
> 一台**确定单带图灵机**是七元组 $M=(Q,\Sigma,\Gamma,\delta,q_0,q_{\mathrm{acc}},q_{\mathrm{rej}})$，其中 $Q$ 为有限状态集，$q_0,q_{\mathrm{acc}},q_{\mathrm{rej}}\in Q$ 互异；$\Sigma\subsetneq\Gamma$ 为不含空白符 $\sqcup\in\Gamma\setminus\Sigma$ 的输入字母表；转移函数 $\delta:(Q\setminus\{q_{\mathrm{acc}},q_{\mathrm{rej}}\})\times\Gamma \to Q\times\Gamma\times\{\mathrm{L},\mathrm{R}\}$ 依据当前状态与读写头下带符，指定下一状态、写入符号及读写头左移或右移一格。图灵机的**格局**（configuration）记录当前状态、纸带非空有限段内容及读写头位置。输入 $w\in\Sigma^*$ 初始置于带首，其余全为 $\sqcup$；若从初格局出发经有限步到达 $q_{\mathrm{acc}}$ 或 $q_{\mathrm{rej}}$，称 $M$ 在 $w$ 上**停机**。称语言 $L\subseteq\Sigma^*$：
>
> - **图灵可识别**（递归可枚举，记 $L\in\mathsf{RE}$），若存在图灵机 $M$ 使 $w\in L\iff M(w)$ 到达 $q_{\mathrm{acc}}$（当 $w\notin L$ 时允许永不停机）；
> - **图灵可判定**（递归，记 $L\in\mathsf{R}$），若存在在一切输入上均停机的图灵机 $M$（称为判定器）使 $L(M)=L$。

图灵机模型对结构细节高度稳健：增加有限多条独立纸带或改为双向无限带，均不改变可识别与可判定语言类，仅引入多项式时间开销。

> [!IMPORTANT] 命题 10.11（多带模拟与 Post 判定准则）
> 1. 任意 $k$ 带图灵机 $M$ 在时间 $T(n)\ge n$ 与总空间 $S(n)$（计入全部 $k$ 条纸带，满足 $n\le S(n)=O(T(n))$）内完成的计算，均可由单带图灵机 $M'$ 在 $O(T(n)S(n))\subseteq O(T(n)^2)$ 时间与 $O(S(n))$ 空间内模拟。
> 2. 语言 $L\subseteq\Sigma^*$ 可判定（$L\in\mathsf{R}$），当且仅当 $L$ 与其补语言 $\overline{L}\coloneqq\Sigma^*\setminus L$ 均图灵可识别（$L\in\mathsf{RE}\cap\mathsf{coRE}$）。

**证明.** (1) 将 $M$ 的 $k$ 条纸带内容用分隔符 $\#$ 依次拼接在 $M'$ 的单条纸带上，并对字母表扩充“带点副本” $\dot{a}$（$a\in\Gamma$）以标记各条带当前读写头所在位置（初始化拼接输入带耗时 $O(n)$）。因 $M$ 的活跃区总长始终不超过 $S(n)+k+1=O(S(n))$，故 $M'$ 总空间为 $O(S(n))$。每模拟 $M$ 的一步，$M'$ 从左至右扫描全部活跃区读出 $k$ 个带点符号并暂存于有限控制状态，再回扫更新写入符号与移动标记；若某条带需扩张则将右侧区段整体右移一格。单步模拟耗时 $O(S(n))$，连同初始化总时间为 $O(n+T(n)S(n))=O(T(n)S(n))\subseteq O(T(n)^2)$。

(2) 若 $L\in\mathsf{R}$，翻转判定器的接受与拒绝态即得 $\overline{L}$ 的判定器，故 $L,\overline{L}\in\mathsf{RE}$。反之，设 $M_1, M_2$ 分别识别 $L$ 与 $\overline{L}$。构造判定器 $D$：在输入 $w$ 上交替模拟 $M_1(w)$ 与 $M_2(w)$ 各走一步（双带并行，再按 (1) 化为单带）。因对每个 $w\in\Sigma^*$ 恰有 $w\in L$ 或 $w\in\overline{L}$ 之一成立，$M_1$ 与 $M_2$ 必有一者在有限步内接受；若 $M_1$ 先接受则 $D$ 接受，若 $M_2$ 先接受则 $D$ 拒绝，从而 $D$ 总停机并判定 $L$。 $\blacksquare$

图灵机最深刻的突破在于“程序即数据”：每一台具体图灵机的转移表都是有限离散对象，可以编码为二进制串，并由一台固定不变的机器解释执行。

> [!IMPORTANT] 定理 10.12（通用图灵机定理）
> 存在一台固定的图灵机 $U$（称为**通用图灵机**，UTM），对任意图灵机 $M$ 及其二进制编码 $\langle M\rangle\in\{0,1\}^*$ 与任意输入 $w\in\{0,1\}^*$，均有 $U(\langle M,w\rangle)$ 精确模拟 $M(w)$ 的行为：即 $U(\langle M,w\rangle)$ 接受、拒绝或永不停机，分别当且仅当 $M(w)$ 接受、拒绝或永不停机。若 $M(w)$ 在 $T$ 步内停机，则配备独立只读输入带的多带通用机可按需懒读输入，在 $O\bigl(c_M(T+1)\log(T+2)\bigr)$ 步内完成对任意多带机 $M$ 的模拟，并在 $O\bigl(c_M(T+1)\bigr)$ 步内完成对单带机 $M$ 的模拟；而单向单带通用机可在 $O\bigl(c_M(T+|w|)^2\bigr)$ 步内完成模拟，当 $T\ge |w|$ 时即为 $O(c_M T^2)$，其中常数 $c_M$ 仅依赖 $\langle M\rangle$。

**证明.** 首先固定一种前缀无歧义的二进制编码方案：将 $M$ 的状态编号为 $0,1,\dots,|Q|-1$（约定 $0$ 为初态、$1$ 为接受态、$2$ 为拒绝态），带字母表编号为 $0,1,\dots,|\Gamma|-1$（$0$ 为空白符），每条转移 $\delta(q,a)=(q',b,d)$ 编为固定分隔符界定的五元组二进制串，整张转移表按字典序拼接为 $\langle M\rangle$，再用自界定前缀（将 $\langle M\rangle$ 的每位复写两遍后接 $01$）把配对编码为 $\langle M,w\rangle = \overline{\langle M\rangle}\,01\,w$。

先就单带被模拟机 $M$ 构造带只读输入带的多带通用机 $U_{\mathrm{m}}$：除存放 $\overline{\langle M\rangle}\,01\,w$ 的只读输入带外，设带 $1$ 模拟 $M$ 的工作纸带（每格用等长 $b=\lceil\log_2|\Gamma|\rceil$ 比特块存放一个带符），带 $2$ 静态存放解析后的转移表 $\langle M\rangle$，带 $3$ 保存 $M$ 当前状态的二进制编号。$U_{\mathrm{m}}$ 仅扫描只读输入带上的自界定前缀 $\overline{\langle M\rangle}\,01$（耗时 $O(|\langle M\rangle|)$，与 $|w|$ 无关），检验前缀合法性并将 $\langle M\rangle$ 写入带 $2$、在带 $3$ 置初态 $0$，此时输入带读写头恰好停在 $w$ 的首位。模拟过程中采用**按需懒读**策略而不预先改写整串 $w$：在带 $1$ 右端记录已从输入带读入的最高带格界标，仅当 $M$ 的读写头首次向右越过该界标时，才从只读输入带读取下一位输入符号（若遇空白则补记空白符），按 $b$ 比特编码写入带 $1$ 并将输入头右移一格。每模拟 $M$ 一步，读取带 $1$ 当前 $b$ 比特块与带 $3$ 状态号，扫描带 $2$ 查表定位转移 $(q',b',d)$，改写带 $1$ 当前块并移动 $b$ 格、更新带 $3$；一旦带 $3$ 变为 $1$ 或 $2$ 即接受或拒绝。因 $T$ 步内至多懒读 $T+1$ 个输入符号，总耗时为 $O\bigl(|\langle M\rangle|(T+1)\bigr)$。对任意固定多带机 $M$，同样按需懒读输入带并借助 Hennie–Stearns 两工作带分块移位技巧维持全部纸带的读写头同步，总步数为 $O\bigl(c_M(T+1)\log(T+2)\bigr)$。单向单带通用机 $U$ 可直接按命题 10.11(1) 的方式串接被模拟机 $M$ 的各条带，并保留转移表和带头符号区。初始化与每个原机步骤各需 $O(c_M(T+|w|))$ 时间，故总模拟时间为 $O\bigl(c_M(T+|w|)^2\bigr)$。 $\blacksquare$

与此同时，逻辑学家从完全不同的起点提出了另外两套刻画“机械可计算”的纯数学形式系统：基于数论递推的**$\mu$-递归函数**与基于纯函数抽象替换的**无类型 $\lambda$-演算**。

> [!NOTE] 定义 10.13（$\mu$-递归函数与无类型 $\lambda$-演算）
> 1. **部分 $\mu$-递归函数**（partial $\mu$-recursive functions）是包含零函数 $Z(x)=0$、后继 $S(x)=x+1$ 与投影 $\pi_i^k(x_1,\dots,x_k)=x_i$，且在以下三种运算下封闭的最小部分函数族 ${\mathbb{N}}^k\rightharpoonup{\mathbb{N}}$：
>
> - *复合*：$h(\vec{x})=f(g_1(\vec{x}),\dots,g_m(\vec{x}))$；
> - *原始递归*：$h(\vec{x},0)=f(\vec{x})$，$h(\vec{x},y+1)=g(\vec{x},y,h(\vec{x},y))$；
> - *无界极小化*：$h(\vec{x})=\mu y\,[g(\vec{x},y)=0]$，定义为满足 $g(\vec{x},y)=0$ 且对所有 $z<y$ 均有 $g(\vec{x},z)$ 良定义并非零的最小自然数 $y$（若不存在此类 $y$ 则 $h(\vec{x})$ 无定义）。
>
>   仅用前两种运算封闭得到的全函数称为**原始递归函数**。
> 2. **无类型 $\lambda$-演算**的项由语法 $e :\coloneqq x \mid (\lambda x.\,e) \mid (e_1\,e_2)$ 生成，核心归约规则为避捕获**$\beta$-归约** $(\lambda x.\,e_1)\,e_2 \to_\beta e_1[x\coloneqq e_2]$（必要时先作绑定变量 $\alpha$-改名）。定义 **Church 自然数** $\underline{n}\coloneqq\lambda f.\lambda x.\,f^n x$ 与**不动点组合子**
>
> $$
> Y \coloneqq \lambda f.\,(\lambda x.\,f(x\,x))(\lambda x.\,f(x\,x)),
> $$
>
>   直接展开即得 $Y f \to_\beta (\lambda x.\,f(xx))(\lambda x.\,f(xx)) \to_\beta f\bigl((\lambda x.\,f(xx))(\lambda x.\,f(xx))\bigr) \leftarrow_\beta f(Yf)$，即 $Yf =_\beta f(Yf)$，从而在无命名语法下实现一般递归。

卷一第 9 章表明，简单类型 $\lambda$-演算禁止给自应用 $x\,x$ 指派有限简单类型，因而具有强规范化性质（所有归约必终止，无法表达一切可计算函数）；放开类型约束后，无类型 $\lambda$-演算立刻获得与图灵机完全同等的图灵完备性。

> [!IMPORTANT] 定理 10.14（三类计算模型的等价性）
> 对任意部分数论函数 $f:{\mathbb{N}}^k\rightharpoonup{\mathbb{N}}$，以下三者等价：
>
> 1. $f$ 是图灵机可计算的；
> 2. $f$ 是部分 $\mu$-递归函数；
> 3. $f$ 是无类型 $\lambda$-演算可定义的（即存在闭 $\lambda$-项 $F$，当 $f(n_1,\dots,n_k)=m$ 时 $F\,\underline{n_1}\cdots\underline{n_k}$ 经 $\beta$-归约至范式 $\underline{m}$，当 $f(n_1,\dots,n_k)$ 无定义时无 $\beta$-范式）。

**证明.** 采用闭环路线 $(2)\Rightarrow(1)\Rightarrow(2)$ 与 $(2)\Rightarrow(3)\Rightarrow(1)$ 证之。

$(2)\Rightarrow(1)$：对 $\mu$-递归函数的构造深度归纳。零、后继与投影显然可由单带图灵机直接计算；复合对应子机串接；原始递归对应在辅助带上维持计数器的有界循环；无界极小化 $\mu y\,[g(\vec{x},y)=0]$ 则由外层循环依次测试 $y=0,1,2,\dots$，每轮调用 $g$ 的子机，若 $g(\vec{x},y)$ 停机且输出 $0$ 即停机输出 $y$，若某步 $g(\vec{x},z)$ 不停机或结果恒非零则自然永不停机，严格吻合语义。

$(1)\Rightarrow(2)$（算术化与 Kleene 范式）：给定图灵机 $M$（编号为 $e$），利用原始递归配对函数与素数幂 Gödel 编码（卷二第 1 章），可将单步格局与长为 $t$ 的完整格局序列 $\langle c_0,c_1,\dots,c_t\rangle$ 编为单个自然数 $s$。检验 $s$ 是否编码了 $M$ 在输入 $\vec{x}$ 上从初格局出发、每步均遵从转移表 $\delta$ 且末格局停机的合法计算，仅涉及有界量词与有限算术检验，故**Kleene $T$-谓词** $T_k(e,\vec{x},s)$ 以及从末格局读取输出纸带值的**输出提取函数** $U(s)$ 皆为原始递归函数。于是 $M$ 计算的部分函数恰为

$$
\varphi_e(\vec{x}) = U\!\bigl(\mu s\,[\,T_k(e,\vec{x},s) = 0\,]\bigr),
$$

仅使用了一次无界极小化即归入部分 $\mu$-递归函数类。

$(2)\Rightarrow(3)$：在 $\lambda$-演算中，布尔值 $\mathrm{T}\coloneqq\lambda x.\lambda y.x$、$\mathrm{F}\coloneqq\lambda x.\lambda y.y$、有序对 $\langle a,b\rangle\coloneqq\lambda z.zab$、后继 $\mathrm{succ}\coloneqq\lambda n.\lambda f.\lambda x.f(nfx)$ 与前驱（利用对偶移位 $\langle a,b\rangle\mapsto\langle b,b+1\rangle$ 迭代 $n$ 次取第一分量）均易直接写为闭项。原始递归由有序对迭代实现，故所有原始递归函数均可表示。对部分 $\mu$-递归函数，利用已证的 $(2)\Rightarrow(1)$ 及 Kleene 范式，只需搜索原始递归谓词 $T_k$ 的首个零点。设 $G$ 表示 $s\mapsto T_k(e,\vec{x},s)$，用 $Y$-组合子定义

$$
R\coloneqq Y(\lambda r.\lambda s.\,\mathrm{isZero}\,(G\,s)\,(U\,s)\,(r\,(\mathrm{succ}\,s))),
$$

其中 $U$ 表示输出提取函数。对 $R\,\underline{0}$ 作最左最外归约，若有见证便返回首个见证对应的输出，否则逐次测试永不终止，由标准化定理知无范式。对输入变元作抽象即得所求闭项。

$(3)\Rightarrow(1)$：将 $\lambda$-项编码为有限语法树，设计图灵机不断寻找当前项中*最左最外*的可约红式（redex）$(\lambda x.e_1)e_2$ 并执行避捕获 $\beta$-替换（必要时生成新变量名作 $\alpha$-改名）。由 Church–Rosser 合流定理与标准化定理，只要 $F\,\underline{n_1}\cdots\underline{n_k}$ 存在 $\beta$-范式 $\underline{m}$，最左最外归约策略必在有限步内终止于该唯一范式；若无范式则机器永不停机。这就闭合了三模型的等价循环。 $\blacksquare$

> **注 10.15（Church–Turing 论题与 Kleene 范式）**：
定理 10.14 证明了所有已知合理计算形式体系外延一致，这构成了 **Church–Turing 论题**（一切直观上有效可计算的函数皆可由图灵机计算）的强力技术支撑；该论题本身连接非形式直觉与形式定义，属于可证伪的科学论断而非数学定理。证明中顺带得到的 Kleene 范式 $\varphi_e(\vec{x})=U(\mu s\,[T_k(e,\vec{x},s)=0])$ 表明一个基本事实：任意多层嵌套循环皆可压平为*至多一次*无界 `while` 搜索加上原始递归核查。

在前述图灵机转移表的标准 Gödel 编号 $\{\varphi_e\}_{e\in{\mathbb{N}}}$（即由通用图灵机索引的全部一元或多元部分可计算函数）下，程序的部分求值与自引用由递归论的两条基础元定理刻画。

> [!IMPORTANT] 定理 10.16（$s$-$m$-$n$ 参数定理与 Kleene 第二递归定理）
> 1. **$s$-$m$-$n$ 定理（参数固化定理）**：对任意正整数 $m,n\ge 1$，存在全可计算（且原始递归、单射）函数 $s^m_n:{\mathbb{N}}^{m+1}\to{\mathbb{N}}$，使得对一切程序编号 $e$ 及参数 $\vec{y}\in{\mathbb{N}}^m,\ \vec{x}\in{\mathbb{N}}^n$ 成立部分函数恒等式（两边同有定义且相等，或同无定义）：
>
> $$
> \varphi_{s^m_n(e, y_1,\dots,y_m)}(x_1,\dots,x_n)
>     \simeq \varphi_e(y_1,\dots,y_m, x_1,\dots,x_n). \tag{10.1}
> $$
> 2. **Kleene 递归定理（程序不动点定理）**：对任意全可计算函数 $f:{\mathbb{N}}\to{\mathbb{N}}$，存在程序编号 $e^*\in{\mathbb{N}}$，使得
>
> $$
> \varphi_{e^*} \simeq \varphi_{f(e^*)}. \tag{10.2}
> $$

**证明.** (1) 给定编号 $e$ 与具体常量 $(y_1,\dots,y_m)$，纯语法地构造一台新图灵机编码：它先在输入 $\vec{x}$ 前写入固定常数串 $(y_1,\dots,y_m)$，再转入编号 $e$ 的转移表执行。还可在不可达状态中按固定格式保留 $(e,\vec y)$ 的完整编码，使不同输入产生不同程序。该编码与转移表的重编号、拼接均是原始递归运算，即得单射 $s^m_n$。

(2) 考察二元部分可计算函数 $\psi(u,x) \simeq \varphi_{f(s^1_1(u,u))}(x)$：因为 $s^1_1$ 与 $f$ 皆为全可计算函数，对任意输入 $(u,x)$ 可先有效算出指标 $k\coloneqq f(s^1_1(u,u))$，再调用通用图灵机模拟 $\varphi_k(x)$。记 $\psi$ 的某个程序编号为 $a$，则对一切 $u,x\in{\mathbb{N}}$ 有 $\varphi_a(u,x)\simeq \varphi_{f(s^1_1(u,u))}(x)$。令不动点指标为 $e^*\coloneqq s^1_1(a,a)$，由 (10.1) 对一切 $x\in{\mathbb{N}}$ 立即算出

$$
\varphi_{e^*}(x)
  = \varphi_{s^1_1(a,a)}(x)
  \simeq \varphi_a(a,x)
  \simeq \varphi_{f(s^1_1(a,a))}(x)
  = \varphi_{f(e^*)}(x),
$$

式 (10.2) 获证。 $\blacksquare$

Kleene 递归定理说明任何程序在语法上皆可“获取自身源码”并对其作任意可计算变换：直接推论包括自打印程序（quine：存在 $e^*$ 使 $\varphi_{e^*}(x)\equiv e^*$），以及 Rice 定理的极简反证（若非平凡语义性质 $L_{\mathcal{P}}$ 可判定，任取 $a\in L_{\mathcal{P}}, b\notin L_{\mathcal{P}}$ 并定义 $f(e)=b$ 当 $e\in L_{\mathcal{P}}$ 否则 $a$，则不动点 $\varphi_{e^*}\simeq\varphi_{f(e^*)}$ 立即导出矛盾）。

## 10.3 对角线法、停机问题、Rice 定理与 Kolmogorov 复杂度

既然全体图灵机可由有限二进制串可数枚举，而全体语言 $\mathcal{P}(\Sigma^*)$ 不可数，从基数比较立知绝大多数语言不可判定。对角线法进一步给出具体、自然且处于软件工程核心的不可判定问题。

> [!IMPORTANT] 定理 10.17（停机问题的不可判定性）
> 定义**停机语言** $\mathrm{HALT}_{\mathrm{TM}} \coloneqq \{\langle M,w\rangle : M\text{ 在输入 } w\text{ 上停机}\}$ 与**接受语言** $A_{\mathrm{TM}} \coloneqq \{\langle M,w\rangle : M\text{ 接受 } w\}$。则 $\mathrm{HALT}_{\mathrm{TM}}$ 与 $A_{\mathrm{TM}}$ 均属于 $\mathsf{RE}\setminus\mathsf{R}$（图灵可识别但不可判定），且其补语言 $\overline{\mathrm{HALT}_{\mathrm{TM}}}$ 与 $\overline{A_{\mathrm{TM}}}$ 甚至不可图灵识别（$\notin\mathsf{RE}$）。

**证明.** 通用图灵机 $U$ 在输入 $\langle M,w\rangle$ 上直接模拟 $M(w)$，一旦 $M(w)$ 停机（或接受）即转入接受态，故 $\mathrm{HALT}_{\mathrm{TM}}, A_{\mathrm{TM}}\in\mathsf{RE}$。

下用对角线法证 $\mathrm{HALT}_{\mathrm{TM}}\notin\mathsf{R}$。反设存在判定器 $H$ 判定 $\mathrm{HALT}_{\mathrm{TM}}$。构造新图灵机 $D$：在输入 $x\in\{0,1\}^*$ 上，$D$ 先复制输入构造 $\langle x,x\rangle$，再调用 $H(\langle x,x\rangle)$。若 $H$ 接受，则 $D$ 主动进入死循环；若 $H$ 拒绝，则 $D$ 立即停机并接受。考察 $D$ 在自身编码 $\langle D\rangle$ 上的运行：

$$
\begin{aligned}
D(\langle D\rangle)\text{ 停机}
  &\iff H(\langle D,\langle D\rangle\rangle)\text{ 接受} \qquad(\text{因 }H\text{ 判定 }\mathrm{HALT}_{\mathrm{TM}}) \\
  &\iff D(\langle D\rangle)\text{ 进入死循环} \qquad(\text{由 }D\text{ 的构造}),
\end{aligned}
$$

产生直接矛盾。故 $\mathrm{HALT}_{\mathrm{TM}}$ 不可判定。若 $A_{\mathrm{TM}}$ 可由判定器 $A$ 判定，则可在 $D$ 中改为“若 $A(\langle x,x\rangle)$ 接受则拒绝，否则接受”，在 $\langle D\rangle$ 处同样得矛盾，故 $A_{\mathrm{TM}}\notin\mathsf{R}$。最后由命题 10.11(2)（Post 准则），既然 $\mathrm{HALT}_{\mathrm{TM}}\in\mathsf{RE}\setminus\mathsf{R}$，必有 $\overline{\mathrm{HALT}_{\mathrm{TM}}}\notin\mathsf{RE}$（$\overline{A_{\mathrm{TM}}}$ 同理）。 $\blacksquare$

停机问题并非孤立的病态构造。事实上，程序的*任何*非平凡输入-输出语义性质都不可判定——这构成了自动程序分析的根本理论限制。

> [!IMPORTANT] 定理 10.18（Rice 定理）
> 设 $\mathcal{P}\subseteq\mathsf{RE}$ 为图灵可识别语言族的一个**非平凡**子族（即 $\mathcal{P}\neq\emptyset$ 且 $\mathcal{P}\neq\mathsf{RE}$）。则对应的**语义性质指标语言**
>
> $$
> L_{\mathcal{P}} \coloneqq \{\langle M\rangle : L(M)\in\mathcal{P}\}
> $$
>
> 是不可判定的。

**证明.** 首先不妨假设空语言 $\emptyset\notin\mathcal{P}$：否则改考察补性质 $\overline{\mathcal{P}}\coloneqq\mathsf{RE}\setminus\mathcal{P}$，它同样非平凡且满足 $\emptyset\notin\overline{\mathcal{P}}$，而 $L_{\overline{\mathcal{P}}}$（在合法编码集上）与 $L_{\mathcal{P}}$ 的可判定性完全等价。

因 $\mathcal{P}\neq\emptyset$，可固定一台具体图灵机 $Q$ 满足 $L(Q)\in\mathcal{P}$。反设存在判定器 $R_{\mathcal{P}}$ 判定 $L_{\mathcal{P}}$，我们构造 $\mathrm{HALT}_{\mathrm{TM}}$ 的判定器 $H$。给定任意输入 $\langle M,w\rangle$，先通过纯语法拼接有效构造（并不运行）一台新图灵机 $M_{M,w}$ 的编码 $\langle M_{M,w}\rangle$，其工作流程为：在任意输入 $x$ 上，

1. 先忽略 $x$，在辅助带上模拟 $M$ 在固定输入 $w$ 上的计算；
2. 若 $M(w)$ 停机，则擦除辅助带并转而运行 $Q(x)$，直接返回 $Q(x)$ 的接受或拒绝结果。

分析 $M_{M,w}$ 识别的语言：

- 若 $\langle M,w\rangle\in\mathrm{HALT}_{\mathrm{TM}}$，则第 1 步总在有限步内结束，对一切 $x$ 均有 $M_{M,w}(x)=Q(x)$，故 $L(M_{M,w})=L(Q)\in\mathcal{P}$，即 $\langle M_{M,w}\rangle\in L_{\mathcal{P}}$；
- 若 $\langle M,w\rangle\notin\mathrm{HALT}_{\mathrm{TM}}$，则第 1 步对一切 $x$ 永不停机，故 $L(M_{M,w})=\emptyset\notin\mathcal{P}$，即 $\langle M_{M,w}\rangle\notin L_{\mathcal{P}}$。

因此判定器 $H(\langle M,w\rangle)$ 只需生成 $\langle M_{M,w}\rangle$ 并返回 $R_{\mathcal{P}}(\langle M_{M,w}\rangle)$ 的答案，便判定了 $\mathrm{HALT}_{\mathrm{TM}}$，与定理 10.17 矛盾。 $\blacksquare$

由 Rice 定理直接推出：判定一台给定程序“识别的语言是否为空 / 有限 / 正则 / 上下文无关 / 全集 $\Sigma^*$”或者“两台程序是否等价”全皆不可判定。与之紧密相关的另一个极端现象是**忙碌海狸函数**（Busy Beaver）：在全部拥有 $n$ 个工作态（外加停机态）、二元带字母表 $\{0,1\}$ 且从全 $0$ 空白带出发最终*停机*的单带图灵机中，记最大运行步数为 $S(n)$、停机时纸带上最多 $1$ 的个数为 $\Sigma(n)$。

> [!IMPORTANT] 命题 10.19（忙碌海狸函数的不可计算与超递归增长）
> 忙碌海狸步数函数 $S(n)$ 不可计算，且对任意全可计算函数 $f:{\mathbb{N}}\to{\mathbb{N}}$，存在 $N_0\in{\mathbb{N}}$ 使对一切 $n\ge N_0$ 均有 $S(n)>f(n)$。

**证明.** 首先，若存在全可计算函数 $h(n)\ge S(n)$ 对一切 $n$ 给出上界（特别地若 $S$ 可计算），则判定一台 $n$ 状态机是否在空白带上停机只需模拟至多 $h(n)$ 步，这将直接判定空带停机问题（由 $\mathrm{HALT}_{\mathrm{TM}}$ 归约易知其不可判定），矛盾；故 $S(n)$ 不可计算。进一步地，对任意全可计算函数 $f:{\mathbb{N}}\to{\mathbb{N}}$，令单调非降全可计算函数 $g(k)\coloneqq\max_{j\le k} f(j)$。构造含 $n+c_f$ 个状态的单带机（常数 $c_f\ge 1$ 仅依赖 $f$）：先用 $n$ 个状态在空白带上写下 $1^n$，再接入固定状态数 $c_f$ 的子机将 $1^n$ 翻倍为 $1^{2n}$ 并执行超过 $g(2n)$ 步后停机，立得 $S(n+c_f)>g(2n)$ 对所有 $n\ge 1$ 成立。取 $N_0\coloneqq 2c_f$，对一切 $m\ge N_0$ 令 $n\coloneqq m-c_f\ge c_f\ge 1$，则 $2n=2m-2c_f\ge m$，从而 $S(m)=S(n+c_f)>g(2n)\ge g(m)\ge f(m)$。已知精确小值有 $S(1)=1, S(2)=6, S(3)=21$（此时 $\Sigma(3)=6$ 在 $13$ 或 $14$ 步达成）与 $S(4)=107$（$\Sigma(4)=13$）。 $\blacksquare$

停机问题远非不可判定性的终点，而是通向无穷阶不可计算谱系的第一级台阶。**递归论**（computability / recursion theory）通过算术与解析层级、图灵度及优先权方法精细刻画不可计算问题的相对难度。

> [!NOTE] 定义 10.20（算术层级、解析层级、图灵度与图灵跳跃）
> 1. **算术层级（Arithmetical Hierarchy）**：集合 $A\subseteq{\mathbb{N}}$ 属于 $\Sigma^0_0=\Pi^0_0=\Delta^0_0$，若 $A$ 可计算；对 $n\ge 1$，称 $A\in\Sigma^0_n$（分别 $\Pi^0_n$），若 $A$ 可由带 $n$ 个交替无界自然数量词且首量词为 $\exists$（分别 $\forall$）的可计算关系定义：
>
> $$
> x\in A \iff \exists y_1\,\forall y_2\cdots Q_n y_n\,R(x,y_1,\dots,y_n),
> $$
>
>   记 $\Delta^0_n\coloneqq\Sigma^0_n\cap\Pi^0_n$（特别地，$\Sigma^0_1=\mathsf{RE}$、$\Delta^0_1=\mathsf{R}$）。若进一步允许对实数/集合变元 $\alpha\in{\mathbb{N}}^{\mathbb{N}}$ 作二阶交替量化（如 $\exists\alpha_1\forall\alpha_2\cdots$），则得到**解析层级**（Analytical Hierarchy）$\Sigma^1_n, \Pi^1_n, \Delta^1_n$（衔接卷二第 1 章逆向数学中的 $\Pi^1_1\text{-CA}_0$ 与可计算良基树判定）。
> 2. **图灵归约、图灵度与图灵跳跃**：称 $A$ **图灵归约**于 $B$（记作 $A\le_T B$），若存在带神谕 $B$ 的图灵机判定 $A$。等价关系 $A\equiv_T B\iff(A\le_T B\land B\le_T A)$ 的等价类 $\deg_T(A)$ 称为**图灵度**（Turing degree），全体图灵度在 $\le_T$ 下构成具最小元 $\mathbf{0}=\deg_T(\emptyset)$ 与并运算 $\mathbf{a}\oplus\mathbf{b}$ 的上半格。对任意 $A\subseteq{\mathbb{N}}$，定义其**图灵跳跃**（Turing jump）为相对化停机集
>
> $$
> A' \coloneqq \bigl\{e\in{\mathbb{N}} : \varphi_e^A(e)\text{ 停机}\bigr\},
> $$
>
>   迭代记作 $\emptyset^{(0)}\coloneqq\emptyset$、$\emptyset^{(n+1)}\coloneqq(\emptyset^{(n)})'$，对应严格递增的图灵度链 $\mathbf{0} <_T \mathbf{0}' <_T \mathbf{0}'' <_T \cdots$。

> [!IMPORTANT] 定理 10.21（Post 算术层级定理与 Friedberg–Muchnik 优先权定理）
> 1. **Post 定理**：对一切 $n\ge 0$，$A\in\Sigma^0_{n+1}$ 当且仅当 $A$ 相对 $\emptyset^{(n)}$ 递归可枚举，$A\in\Delta^0_{n+1}$ 当且仅当 $A\le_T \emptyset^{(n)}$；且对每个 $n\ge 1$，$\emptyset^{(n)}$ 均是 $\Sigma^0_n$-完全集（例如全部停机程序集 $\mathrm{TOT}=\{e : \forall x\,\varphi_e(x)\downarrow\}$ 是 $\Pi^0_2$-完全的，余有限集 $\mathrm{COF}$ 是 $\Sigma^0_3$-完全的），从而算术层级在每层均严格扩张：$\Sigma^0_n\subsetneq\Delta^0_{n+1}\subsetneq\Sigma^0_{n+1}$。
> 2. **Friedberg–Muchnik 定理（Post 问题的解决）**：存在两个图灵不可比的递归可枚举集合 $A,B\in\mathsf{RE}$（即 $A\not\le_T B$ 且 $B\not\le_T A$）；特别地，二者的图灵度均严格介于可计算度与停机度之间：$\mathbf{0} <_T \deg_T(A), \deg_T(B) <_T \mathbf{0}'$。

**证明.** (1) 对 $n$ 归纳：相对化对角线法证 $A<_T A'$（且 $A'$ 相对 $A$ 为 $\Sigma^0_1$-完全），而存在量词前缀与相对化 Kleene $T$-谓词恰好将量词交替层数与图灵跳跃次数一一对齐。

(2) **有限损伤优先权构造（finite-injury priority method）骨架**：分阶段 $s=0,1,2,\dots$ 同时枚举集合 $A=\bigcup_s A_s$ 与 $B=\bigcup_s B_s$，使之逐一满足全部对角化需求（按优先级从高到低排为 $R_0 > R_1 > R_2 > \dots$）：

$$
R_{2e}:\ \varphi_e^B \neq \mathbf{1}_A,
  \qquad
  R_{2e+1}:\ \varphi_e^A \neq \mathbf{1}_B.
$$

在阶段 $s$，先为每个尚未分配当前见证元的需求 $R_k$（$k\le s$）分配一个全新且互不重复的见证元 $x_k$，要求 $x_k$ 严格大于此前出现过的一切见证元、当前 $A_s\cup B_s$ 中的全部元素以及所有更高优先级需求 $R_j$（$j<k$）的约束门槛 $r(j,s)$。随后考察全部尚未标记满足的需求 $R_k$（$k\le s$）：对 $k=2e$ 检查运行 $s$ 步神谕模拟是否满足 $\varphi_{e,s}^{B_s}(x_k)\downarrow=0$，对 $k=2e+1$ 对称检查 $\varphi_{e,s}^{A_s}(x_k)\downarrow=0$。若存在此类需求，取其中优先级最高（下标 $k$ 最小）者**采取行动**：以 $k=2e$ 为例，将 $x_k$ 放入 $A_{s+1}$（使 $\mathbf{1}_A(x_k)=1\neq 0$），标记 $R_k$ 为已满足，并设**约束门槛** $r(k,s+1)$ 严格大于本次收敛计算中对神谕 $B_s$ 的最大查询位；同时**初始化（重置）**一切低优先级需求 $R_m$（$m>k$）——清除其已满足标记与约束门槛并废弃其旧见证元（此即 $R_m$ 遭受一次**损伤**，injury），从而无论 $R_m$ 此前是否行动过，下阶段都会获得严格高于 $r(k,s+1)$ 与所有更高优先级门槛的新见证元，绝不会被新抬高的门槛永久挡住。对优先级序号 $k$ 归纳可知：每个需求在两次重置之间至多行动一次，故 $R_k$ 至多行动 $2^k$ 次、至多被高于它的需求重置损伤 $\sum_{j<k}2^j = 2^k-1$ 次。在高于 $R_k$ 的所有需求停止行动之后，$R_k$ 获得永久见证元 $x_k$ 且高于全部更高优先级门槛，不再受任何其他需求干扰：若 $\varphi_e^B(x_k)\downarrow=0$，则 $R_k$ 必在某阶段行动使 $x_k\in A$ 且其约束门槛永久保护该计算；否则 $R_k$ 永不行动，保持 $x_k\notin A$ 而 $\mathbf{1}_A(x_k)=0\neq\varphi_e^B(x_k)$。由此全部需求皆获满足，$A\not\le_T B$ 且 $B\not\le_T A$。 $\blacksquare$

> **注 10.22（连续实数计算的两种模型：BSS 模型与第二类可计算分析）**：
经典图灵机处理离散有限符号串；将可计算性理论桥接至卷三连续分析与卷十科学计算时，存在两套互补的实数计算范式：

1. **Blum–Shub–Smale（BSS）代数计算模型**：在实数 BSS 机中，每个实数占据一个原子寄存器，单步允许精确四则运算与序分支判断 $x\ge 0$，由此定义实数复杂度类 $\mathsf{P}_{\mathbb{R}}, \mathsf{NP}_{\mathbb{R}}$，其中判断四次实多项式方程组有无实根的 $\mathrm{4\text{-}FEAS}$ 是 $\mathsf{NP}_{\mathbb{R}}$-完全问题；而在复数域 ${\mathbb{C}}$ 上不存在与域运算相容的全序，因此复数 BSS 机的分支判断只能是判零测试 $x=0$，对应复杂度类 $\mathsf{P}_{\mathbb{C}}, \mathsf{NP}_{\mathbb{C}}$ 与可构造集。因实数 BSS 机的停机集必为半代数集的可数并，Mandelbrot 集等分形集在实数 BSS 模型下亦不可判定。
2. **第二类有效性理论（TTE / 可计算分析）**：忠实于离散比特实现，将实数 $x\in{\mathbb{R}}$ 编码为快速收敛的有理 Cauchy 逼近流 $(q_n)_{n\ge 0}$（满足 $|x-q_n|\le 2^{-n}$），由读写无限流的第二类图灵机逐步吐出输出实数的逼近流。其核心元定理指出：*凡 TTE 可计算的实函数 $f:{\mathbb{R}}\to{\mathbb{R}}$ 必连续*（因为输出任意有限精度 $2^{-k}$ 仅能读取输入流的有限前缀，无法在 $x=0$ 处精确区分 $0$ 与任意小的正数）。这一“可计算必连续”原则不仅在理论上区分了理想代数模型与比特流模型，也解释了卷十第 1 章浮点数值分析中条件数与后向稳定性的根本必要性。

现在我们把“最短程序”的视角聚焦到单个有限字符串本身，建立**Kolmogorov 复杂度**理论。

> [!NOTE] 定义 10.23（Kolmogorov 复杂度与最优不变性）
> 对任意用作解压器的图灵机 $V$，定义字符串 $x\in\{0,1\}^*$ 关于 $V$ 的**普通 Kolmogorov 复杂度**为
>
> $$
> C_V(x) \coloneqq \min\bigl\{|p| : p\in\{0,1\}^*,\ V(p)=x\bigr\},
> $$
>
> 若无程序输出 $x$ 则置 $C_V(x)=+\infty$。（若要求合法程序集为前缀无歧义码，则得前缀复杂度 $K_V(x)$。）

> [!IMPORTANT] 命题 10.24（Kolmogorov 不变性定理）
> 存在一台**加法最优通用机** $U$，使得对任意图灵机 $V$，存在仅依赖 $V$（与 $x$ 无关）的常数 $c_V\in{\mathbb{N}}$，满足
>
> $$
> \forall x\in\{0,1\}^*,\qquad C_U(x) \le C_V(x) + c_V.
> $$
>
> 特别地，任意两台最优通用机 $U_1, U_2$ 所定义的复杂度仅差一个全局加性常数：$|C_{U_1}(x)-C_{U_2}(x)|\le c$。

**证明.** 构造通用机 $U$，令其解析形如 $p = \overline{\langle V\rangle}\,01\,q$ 的输入，其中 $\overline{s}$ 表示把二进制串 $s$ 的每一位复写两遍（$0\mapsto 00, 1\mapsto 11$），随后以分隔标志 $01$ 终止前缀，并将余串 $q$ 作为输入交给被模拟机 $V$ 执行，返回 $V(q)$。因前缀 $\overline{\langle V\rangle}\,01$ 自界定且长度为 $c_V \coloneqq 2|\langle V\rangle|+2$，对任意 $x\in\{0,1\}^*$ 与 $V$ 的最短程序 $q^*$（$|q^*|=C_V(x)$），串 $\overline{\langle V\rangle}\,01\,q^*$ 均使 $U$ 输出 $x$，故 $C_U(x)\le |q^*|+c_V = C_V(x)+c_V$。对称应用于 $U_1,U_2$ 立得加性常数不变性。 $\blacksquare$

固定一台最优通用机 $U$，简记 $C(x)\coloneqq C_U(x)$。恒等机给出平凡上界 $C(x)\le |x|+c_{\mathrm{id}}$。下面证明几乎所有长字符串都不可压缩，并且 $C(x)$ 本身不可计算——并利用不可压缩性给出素数无穷性的信息论证明。

> [!IMPORTANT] 定理 10.25（不可压缩性存在定理与 $C(x)$ 的不可计算性）
> 1. **不可压缩字符串的存在性与高密度**：对任意长度 $n\ge 1$ 与整数 $c\ge 1$，长度为 $n$ 的 $2^n$ 个二进制串中至少有 $(1 - 2^{-c})2^n$ 个满足 $C(x)\ge n-c$；特别地，对每个 $n\ge 1$ 均存在满足 $C(x)\ge n$ 的**不可压缩串**。
> 2. **$C(x)$ 不可计算**：不存在任何图灵机能对一切输入 $x\in\{0,1\}^*$ 计算出精确值 $C(x)$（事实上，甚至不存在满足 $\sup_x g(x)=\infty$ 的全可计算下界函数 $g:\{0,1\}^*\to{\mathbb{N}}$ 使对所有 $x$ 有 $g(x)\le C(x)$）。

**证明.** (1) 当 $c>n$ 时结论由 $C(x)\ge0$ 立得。对 $0\le c\le n$，令 $m=n-c$，长度严格小于 $m$ 的全部二进制程序总数为 $\sum_{k=0}^{m-1} 2^k = 2^m - 1 < 2^m$。因为确定机 $U$ 在每个程序上至多产生一个输出串，故 $C(x) < n-c$ 的 $n$ 位串至多有 $2^{n-c}-1$ 个。余下至少 $2^n - (2^{n-c}-1) > (1-2^{-c})2^n$ 个串必满足 $C(x)\ge n-c$。取 $c=0$（长度 $<n$ 的程序至多 $2^n-1$ 个），立知至少有一个 $n$ 位串满足 $C(x)\ge n$。

(2) 这正是 Berry 悖论的严格化。反设存在全可计算函数 $g:\{0,1\}^*\to{\mathbb{N}}$ 满足对所有 $x$ 有 $g(x)\le C(x)$ 且 $g$ 无界（特别包括 $g=C$ 情形）。构造机器 $V$：给定正整数 $m$ 的二进制表示（长 $\lfloor\log_2 m\rfloor+1$ 位），$V$ 按长度-字典序依次枚举全体 $x\in\{0,1\}^*$，计算 $g(x)$ 并输出首个满足 $g(x) > m$ 的字符串 $x_m$。因 $g$ 无界，该搜索必然停机。由不变性定理（命题 10.24），存在与 $m$ 无关的常数 $c_V$ 使

$$
m < g(x_m) \le C(x_m) \le \lfloor\log_2 m\rfloor + 1 + c_V.
$$

当 $m$ 充分大时 $\log_2 m + 1 + c_V < m$，导出矛盾。故不仅 $C(x)$ 不可计算，任何可计算的无界下界亦不存在。 $\blacksquare$

> [!IMPORTANT] 定理 10.26（素数无穷性的 Kolmogorov 复杂度证明）
> 素数有无穷多个；更定量地，不超过 $N$ 的素数个数 $\pi(N)$ 满足 $\pi(N)=\Omega(\frac{\log N}{\log\log N})$（对无穷多 $N$ 成立）。

**证明.** 将正整数 $N\ge 2$ 等同于其无前导零的二进制表示（长度为 $\lfloor\log_2 N\rfloor+1$）。设不超过 $N$ 的素数按升序排列为 $p_1 < p_2 < \dots < p_k$（其中 $k=\pi(N)$）。由算术基本定理，存在唯一非负指数向量 $(e_1,\dots,e_k)$ 使

$$
N = \prod_{i=1}^{k} p_i^{e_i}, \qquad 0 \le e_i \le \log_2 N.
$$

设每个指数 $e_i$ 用等宽 $w \coloneqq \lceil\log_2(\lfloor\log_2 N\rfloor + 1)\rceil \le \log_2\log_2 N + 2$ 位二进制串表示。设计固定解码机 $V$：它读取自界定的 $(k,w)$ 头部（长至多 $2\lceil\log_2 k\rceil + 2\lceil\log_2 w\rceil + 6$ 位），再用埃拉托斯特尼筛法生成前 $k$ 个素数 $p_1,\dots,p_k$，按块每 $w$ 位读出 $e_1,\dots,e_k$ 并乘积还原 $N$。由命题 10.24，对所有 $N\ge 4$ 均有

$$
C(N) \le k(\log_2\log_2 N + 2) + 2\log_2 k + 2\log_2\log_2\log_2 N + c_0, \tag{10.3}
$$

其中 $c_0$ 为与 $N$ 无关的常数。

另一方面，对任意充分大整数 $m$，考察区间 $[2^{m-1}, 2^m)$ 内恰有 $m$ 位二进制串（首比特固定为 $1$，余下 $m-1$ 位任意，共 $2^{m-1}$ 个整数）。由定理 10.25(1) 的计数论证（长度 $< m-1$ 的程序仅 $2^{m-1}-1$ 个），必存在 $N\in [2^{m-1}, 2^m)$ 满足 $C(N) \ge m-1 \ge \log_2 N - 1$。若素数仅有有限个 $k_0$（即 $\pi(N)\le k_0$ 恒成立），则对上述不可压缩整数 $N$ 代入 (10.3) 得

$$
\log_2 N - 1 \le C(N) \le k_0 \log_2\log_2 N + O(\log\log\log N),
$$

当 $m\to\infty$（即 $N\to\infty$）时左端线性增长于 $\log_2 N$ 而右端仅为 $O(\log\log N)$，矛盾。这就证明素数必有无穷多个。同时将一般 $k=\pi(N)$ 代回 (10.3)，对任意足够大的不可压缩 $N$ 立得 $\pi(N)\cdot(\log_2\log_2 N + 3) \ge \tfrac12 \log_2 N$，即 $\pi(N)=\Omega(\frac{\log N}{\log\log N})$。 $\blacksquare$

> [!WARNING] 自动机、可计算性与不可压缩性的两类经典误区
> 1. **误将语法性质套用 Rice 定理，或把有限步仿真当成停机证据**：Rice 定理仅适用于依赖*所识别语言 $L(M)$* 的语义性质；诸如“图灵机状态数 $\le 10$”“在空输入上于 $10^6$ 步内访问某状态”均属于可判定的语法或有界资源性质。反之，若在有限步（如 $10^6$ 步）内未观测到停机，绝不能据此断言图灵机永不停机——即便仅 $5$ 个状态的忙碌海狸也需运行 $47\,176\,870$ 步才停机。
> 2. **误把泵引理当作正则性的充分条件**：例 10.3(2) 中的 $L_{\mathrm{pump}}$ 满足泵引理却非正则。要正面证明语言正则，必须显式构造 DFA/NFA/正则表达式或证明 $\mathrm{ind}(\sim_L)<\infty$；要反面证明非正则，Myhill–Nerode 寻找无穷两两可区分前缀往往比泵引理更直接且无须分类讨论子串位置。

## 10.4 算法实现：Rust 通用图灵机与 Büchi 嵌套 DFS 模型检验

本节用零外部依赖的 Rust 2021 实现本章两类核心算法并在同一程序中完成实证验证：

1. **通用单带图灵机模拟器**：以显式转移表与双向动态纸带（`BTreeMap`）模拟任意单带图灵机，在同一解释器上分别验证两台 $3$ 状态忙碌海狸冠军（步数冠军 $S(3)=21$ 与写 $1$ 冠军 $\Sigma(3)=6$）以及 $4$ 状态冠军（$S(4)=107, \Sigma(4)=13$）。
2. **迷你 LTL/Büchi 乘积图嵌套 DFS 模型检验器**：针对活性公式 $\varphi=\mathrm{G}(r\to\mathrm{F}a)$ 及其否定 NBA $\mathcal{A}_{\neg\varphi}$（例 10.6），构造 Kripke 乘积图并运行嵌套 DFS，分别在带缺应答自环的故障协议上检出具体套索反例，在修复自环后的协议上证明无接受环。

### Rust 通用单带图灵机与 LTL/Büchi 嵌套 DFS 反例检测

```rust
use std::collections::{BTreeMap, HashSet};

#[derive(Clone, Copy)]
struct Rule { write: u8, dir: isize, next: Option<usize> }

struct TuringMachine {
    table: Vec<[Rule; 2]>, // table[state][sym]
}

impl TuringMachine {
    fn run(&self, limit: usize) -> Option<(usize, usize)> {
        let mut tape: BTreeMap<isize, u8> = BTreeMap::new();
        let (mut head, mut st) = (0isize, 0usize);
        for step in 1..=limit {
            let sym = *tape.get(&head).unwrap_or(&0) as usize;
            let r = self.table[st][sym];
            tape.insert(head, r.write);
            head += r.dir;
            match r.next {
                Some(ns) => st = ns,
                None => {
                    let ones = tape.values()
                        .filter(|&&v| v == 1).count();
                    return Some((step, ones));
                }
            }
        }
        None
    }
}

// 否定 NBA: F(r and G not a), 状态 0=seek, 1=wait(接受态)
fn nba_step(q: usize, r: bool, a: bool) -> Vec<usize> {
    match q {
        0 => if r && !a { vec![0, 1] } else { vec![0] },
        1 => if !a { vec![1] } else { vec![] },
        _ => vec![],
    }
}

struct Kripke {
    adj: Vec<Vec<usize>>,
    labels: Vec<(bool, bool)>, // (r, a)
}

type ProdNode = (usize, usize); // (系统态, 自动机态)

fn build_product(
    k: &Kripke,
) -> (Vec<ProdNode>, Vec<Vec<usize>>) {
    let n = k.adj.len();
    let idx = |s: usize, q: usize| s * 2 + q;
    let mut edges = vec![vec![]; n * 2];
    for s in 0..n {
        for &ns in &k.adj[s] {
            let (r, a) = k.labels[ns];
            for q in 0..2 {
                for nq in nba_step(q, r, a) {
                    edges[idx(s, q)].push(idx(ns, nq));
                }
            }
        }
    }
    let (r0, a0) = k.labels[0];
    let inits = nba_step(0, r0, a0)
        .into_iter().map(|q| (0, q)).collect();
    (inits, edges)
}

fn find_lasso(
    k: &Kripke,
) -> Option<(Vec<usize>, Vec<usize>)> {
    let (inits, edges) = build_product(k);
    let m = edges.len();
    let mut vis1 = vec![false; m];
    let mut vis2 = vec![false; m];
    let mut stack1 = Vec::new();

    fn dfs2(
        u: usize, target: usize, edges: &[Vec<usize>],
        vis2: &mut [bool], cyc: &mut Vec<usize>,
    ) -> bool {
        vis2[u] = true;
        cyc.push(u / 2);
        for &v in &edges[u] {
            if v == target { cyc.push(v / 2); return true; }
            if !vis2[v] && dfs2(v, target, edges, vis2, cyc) {
                return true;
            }
        }
        cyc.pop();
        false
    }

    fn dfs1(
        u: usize, edges: &[Vec<usize>], vis1: &mut [bool],
        vis2: &mut [bool], stack1: &mut Vec<usize>,
    ) -> Option<(Vec<usize>, Vec<usize>)> {
        vis1[u] = true;
        stack1.push(u / 2);
        for &v in &edges[u] {
            if !vis1[v] {
                let res = dfs1(v, edges, vis1, vis2, stack1);
                if res.is_some() { return res; }
            }
        }
        if u % 2 == 1 { // 接受态 q=1: 启动内层搜索闭路
            let mut cyc = Vec::new();
            if dfs2(u, u, edges, vis2, &mut cyc) {
                return Some((stack1.clone(), cyc));
            }
        }
        stack1.pop();
        None
    }

    for (s0, q0) in inits {
        let u0 = s0 * 2 + q0;
        if !vis1[u0] {
            if let Some(res) = dfs1(
                u0, &edges, &mut vis1, &mut vis2, &mut stack1,
            ) {
                return Some(res);
            }
        }
    }
    None
}

fn main() {
    let r = |w, d, n| Rule { write: w, dir: d, next: n };
    // 1. 三状态 Busy Beaver 步数冠军 S(3)=21 (写 5 个 1)
    let bb3_steps = TuringMachine { table: vec![
        [r(1, 1, Some(1)), r(1, 1, None)],
        [r(1, -1, Some(1)), r(0, 1, Some(2))],
        [r(1, -1, Some(2)), r(1, -1, Some(0))],
    ]};
    // 2. 三状态 Busy Beaver 写 1 冠军 Sigma(3)=6 (14 步)
    let bb3_ones = TuringMachine { table: vec![
        [r(1, 1, Some(1)), r(1, 1, None)],
        [r(0, 1, Some(2)), r(1, 1, Some(1))],
        [r(1, -1, Some(2)), r(1, -1, Some(0))],
    ]};
    // 3. 四状态 Busy Beaver 冠军 S(4)=107, Sigma(4)=13
    let bb4 = TuringMachine { table: vec![
        [r(1, 1, Some(1)), r(1, -1, Some(1))],
        [r(1, -1, Some(0)), r(0, -1, Some(2))],
        [r(1, 1, None), r(1, -1, Some(3))],
        [r(1, 1, Some(3)), r(0, 1, Some(0))],
    ]};
    let res3s = bb3_steps.run(500).unwrap();
    let res3o = bb3_ones.run(500).unwrap();
    let res4 = bb4.run(500).unwrap();
    assert_eq!(res3s, (21, 5));
    assert_eq!(res3o, (14, 6));
    assert_eq!(res4, (107, 13));
    println!(
        "BB(3) max-step: steps={}, ones={}", res3s.0, res3s.1
    );
    println!(
        "BB(3) max-ones: steps={}, ones={}", res3o.0, res3o.1
    );
    println!(
        "BB(4) champion: steps={}, ones={}", res4.0, res4.1
    );

    // 4. LTL 模型检验: 含自环故障协议 vs 无自环修复协议
    let labels = vec![
        (false, false), (true, false), (false, true),
    ];
    let buggy = Kripke {
        adj: vec![vec![1], vec![1, 2], vec![0]],
        labels: labels.clone(),
    };
    let fixed = Kripke {
        adj: vec![vec![1], vec![2], vec![0]],
        labels,
    };
    let cex = find_lasso(&buggy).expect("expected lasso");
    let ok = find_lasso(&fixed);
    assert!(ok.is_none());
    let seen: HashSet<_> = cex.1.iter().copied().collect();
    assert!(seen.contains(&1));
    println!(
        "Buggy Kripke lasso: pref={:?}, cyc={:?}",
        cex.0, cex.1
    );
    println!("Fixed Kripke check: safe={}", ok.is_none());
}
```

**实际运行输出与解读**：

```text
BB(3) max-step: steps=21, ones=5
BB(3) max-ones: steps=14, ones=6
BB(4) champion: steps=107, ones=13
Buggy Kripke lasso: pref=[0, 1, 1], cyc=[1, 1]
Fixed Kripke check: safe=true
```

同一台通用单带解释器按转移表分别精确复现了 $S(3)=21$、$\Sigma(3)=6$ 与 $S(4)=107,\Sigma(4)=13$；而在 LTL 活性检验中，嵌套 DFS 在故障协议上直接输出套索反例前缀 $[0,1,1]$ 与无限循环 $[1,1]$（即执行迹 $0\,1^\omega$，状态 $1$ 收到请求后永无应答），删去自环 $1\to 1$ 后乘积图不再含可达接受环，从而以纯有限算法证明了无限迹上的性质 $\mathrm{G}(r\to\mathrm{F}a)$。

> [!NOTE] 多维视角与跨卷贯通：从商构造、类型约束到不完备性与资源界
> 本章的四条核心主线将数理逻辑、抽象代数与计算复杂度联系起来：
>
> 1. **范畴商构造与最小自动机**：Myhill–Nerode 右同余正是卷一第 5 章余等化子与商对象思想在自动机范畴中的体现——右不变性确保状态转移与商投影自然交换，而可区分后缀构成唯一的终端观测映射。
> 2. **类型系统与停机边界**：卷一第 9 章中的简单类型 $\lambda$-演算强制所有项强规范化，从而无法定义任意递归；本章撤除类型约束后，$Y$-组合子带来图灵完备性，同时也导致停机不可判定与 Rice 障碍。
> 3. **不完备性与算法信息论**：卷二第 1 章的 Gödel 第一不完备定理可直接由 Kolmogorov 复杂度导出——对任何一致、可有效公理化且包含足够初等算术的理论 $T$，均有常数 $c_T$，使 $L>c_T$ 时 $T$ 无法证明任何形如“$C(x)>L$”的命题。否则可从 $L$ 出发枚举证明并输出找到的首个这样的 $x$，仅需 $\log_2 L+O_T(1)$ 位描述。若存在长度不超过 $L$ 的程序输出 $x$，具体的有限计算又能在 $T$ 内验证，违反一致性，这正是 Chaitin 不完备定理的信息论版本。
> 4. **从可计算走向复杂度**：定理 10.12 给出带时间开销的通用模拟；第 11 章将在此通用机上引入显式时钟与空间计数器，考察 $\mathsf{P},\mathsf{NP},\mathsf{PSPACE}$ 的包含关系，并用资源受限对角化证明时间与空间层级定理。

## 本章习题

1. **10.1** **[基础]**  设 $L_5\subseteq\{0,1\}^*$ 为按高位在前解释为无符号二进制整数且能被 $5$ 整除的字符串语言（约定空串代表 $0$）。利用 Myhill–Nerode 定理证明识别 $L_5$ 的极小 DFA 恰有 $5$ 个状态，并为任意两个不同余数状态显式构造长度不超过 $3$ 的可区分后缀。
2. **10.2** **[基础]**  利用 Myhill–Nerode 定理证明语言 $L_{\mathrm{eq}}=\{a^n b^n : n\ge 0\}$ 不是正则语言，并显式给出生成 $L_{\mathrm{eq}}$ 的上下文无关文法（CFG）以及一台识别 $L_{\mathrm{eq}}$ 的确定下推自动机（DPDA）。
3. **10.3** **[进阶]**  称一台带专用输出带的图灵机为语言 $L$ 的**规范枚举器**，若它按严格递增的长度-字典序依次打印 $L$ 的全部字符串（有限语言打印完毕即停机）。证明：语言 $L\subseteq\Sigma^*$ 图灵可判定，当且仅当 $L$ 存在规范枚举器（注意分别处理 $L$ 有限与无限两种情形）。
4. **10.4** **[进阶]**  判定以下两个关于图灵机编码的语言是否可判定，并分别给出严格证明（若不可判定请同时说明能否直接套用 Rice 定理并给出从 $\mathrm{HALT}_{\mathrm{TM}}$ 的显式归约）：
  (a) $L_{\mathrm{reg}} \coloneqq \{\langle M\rangle : L(M)\text{ 是正则语言}\}$；
  (b) $L_{100} \coloneqq \{\langle M\rangle : M\text{ 在空输入 }\varepsilon\text{ 上前 }100\text{ 步内访问过指定状态 }q^*\}$。
5. **10.5** **[挑战]**  设 $U$ 为命题 10.24 中的加法最优通用机，构造非最优通用机 $V$：仅接受每个比特均成对重复的输入程序 $p_1 p_1 p_2 p_2\cdots p_k p_k$，解码出 $p=p_1\cdots p_k$ 后模拟 $U(p)$（其余输入均不停机）。证明 $C_V(x)=2C_U(x)$，并证明差值 $C_V(x)-C_U(x)$ 在 $x\in\{0,1\}^*$ 上无界。进一步证明：若 $S(n)$ 为忙碌海狸步数函数，则对任意正整数值全可计算函数 $f:{\mathbb{N}}\to{\mathbb{N}}_+$，存在常数 $c_f$ 使对所有 $n\ge 1$ 有 $S(n+c_f) > f(n)$（且由此推出 $\lim_{n\to\infty} S(n)/f(n)=\infty$）。
6. **10.6** **[编程]**  编写自包含 Rust 程序完成两项验证：(1) 用 Moore 分划细化算法对二进制模 $5$ 与一个故意冗余的 $10$ 状态模 $5$ DFA 作极小化，实测二者均化简为 $5$ 个等价类并验证可区分后缀；(2) 扩展本节嵌套 DFS 模型检验器，在 $4$ 状态打印任务模型（$0$ 等待 $\to 1$ 处理 $\to \{2\text{ 缺纸},3\text{ 完成}\}$，$2\to 1$，$3\to 3$）上检出 $\mathrm{G}(\text{start}\to\mathrm{F}\,\text{done})$ 的无限重试套索反例，再将重试上限改为至多 $1$ 次（增设状态 $4$，$2\to 4\to 3$）并验证反例消失。
