# 第 12 章 电路、通信、证明复杂度与细粒度/参数化硬度

> [!TIP] 绕开图灵机：从非一致门数、对话位数到细粒度与结构参数
> 面对第 11 章中 Baker–Gill–Solovay 相对化障碍对经典对角化方法的封锁，现代复杂度理论发展出以下几类互补的组合下界与算法方法：
>
> 1. **非一致电路与证明复杂度**：对每个固定输入长度 $n$ 允许专属布尔电路，将“计算步骤”摊平为静态有向无环图。Shannon 计数立刻证明几乎所有函数需要指数级门数，Hå{}stad 切换引理给出了常深度电路类 $\mathsf{AC}^0$ 的指数下界，Haken 定理给出了鸽笼原理在归结系统中的指数证明下界——但 Razborov–Rudich 自然证明障碍再次警示，常规大测度组合性质难以直接突破 $\mathsf{P}/\mathsf{poly}$。
> 2. **双人通信复杂度**：剥离本地计算代价，仅统计甲乙两方交换的比特数。协议树的每片叶子诱导输入矩阵上的单色矩形，愚弄集与矩阵秩立即可给出不可压缩的信息流下界，而公开随机性将等值判定的通信复杂度从 $n$ 位降至 $O(1)$ 位。
> 3. **细粒度硬度与参数化算法**：在多项式时间内部，$\mathsf{ETH}/\mathsf{SETH}$ 经正交向量（$\mathrm{OV}$）归约建立了平方级条件时间下界；而在 $\mathsf{NP}$-困难问题内部，若以解预算 $k$ 或图树宽 $w$ 为结构参数，核化与优美树分解动态规划可将指数级开销隔离在参数函数 $f(k)$ 之内。

## 12.1 非一致电路、$\mathsf{AC}^0$ 切换引理、归结证明下界与三大障碍

图灵机以同一份有限代码处理一切长度的输入（一致计算）；若允许为每个长度 $n$ 独立定制逻辑电路，便进入非一致电路复杂度世界。

> [!NOTE] 定义 12.1（布尔电路、$\mathsf{P}/\mathsf{poly}$ 与常深度电路类 $\mathsf{AC}^0$）
> 一个 $n$ 输入**布尔电路** $C$ 是有向无环图（DAG），源点标为输入变元 $x_1,\dots,x_n$ 或常数 $0,1$，内部节点为取自基 $\{\land,\lor,\neg\}$ 的逻辑门，指定唯一输出门；$C$ 的**规模**（size）为门总数，**深度**（depth）为从输入到输出的最长有向路径边数。
>
> 1. 语言 $L\subseteq\{0,1\}^*$ 属于**多项式规模电路类** $\mathsf{P}/\mathsf{poly}$，若存在多项式 $p(n)$ 及一族扇入至多 $2$ 的布尔电路 $\{C_n\}_{n\ge 1}$，使 $|C_n|\le p(n)$ 且对一切 $x\in\{0,1\}^n$ 有 $C_n(x)=\mathbf{1}_{x\in L}$。（等价地，$\mathsf{P}/\mathsf{poly}$ 是多项式时间图灵机配备仅依赖输入长度 $n$ 的多项式长建议串 $\alpha_n$ 所能判定的语言类。）
> 2. 语言 $L$ 属于常深度电路类 $\mathsf{AC}^0$，若存在常数深度 $d\ge 1$ 与多项式规模电路族 $\{C_n\}$，其中 $\land,\lor$ 门允许*无界扇入*，计算 $L$。

虽然非一致电路甚至能判定部分不可判定的一元语言，但简单的计数论证立刻揭示：绝大多数布尔函数都需要指数规模的电路。

> [!IMPORTANT] 定理 12.2（Shannon 电路计数下界）
> 对一切 $n\ge 9$，在全部 $2^{2^n}$ 个 $n$ 元布尔函数 $f:\{0,1\}^n\to\{0,1\}$ 中，至少有 $1 - 2^{-2^n/2}$ 比例的函数需要规模严格大于 $\frac{2^n}{4n}$ 的二元扇入布尔电路。

**证明.** 取阈值 $S_0 \coloneqq \lfloor 2^n / (4n) \rfloor$。当 $n\ge 9$ 时，$S_0\ge\lfloor 512/36\rfloor = 14$，且 $S_0\ge n+2$（对 $n\ge9$ 归纳易见 $2^n/(4n)\ge n+2$）。设布尔函数 $f$ 的*最小*电路规模为 $S\in\{0,1,\dots,S_0\}$：当 $S=0$ 时 $f$ 必为 $n+2$ 个源点（输入变元 $x_1,\dots,x_n$ 与常数 $0,1$）之一，至多 $n+2$ 个函数。对 $1\le S\le S_0$，取计算 $f$ 的一个极小电路 $C$（末门标为输出门 $S$，其余内部门标为 $1,\dots,S-1$）：由极小性，任意两个不同内部门计算的布尔函数必互异（否则将拓扑序靠后者重定向至前者并删去，得更小电路），沿拓扑序归纳立知任意重排前 $S-1$ 个内部门编号所得的 $(S-1)!$ 个标号图两两互异。因总节点数 $n+2+S\le n+2+S_0\le 2S_0$，每个内部门有至多 $3$ 种类型（$\land,\lor,\neg$）及至多 $(2S_0)^2$ 种入边选法，即单个门至多 $12 S_0^2$ 种选择。结合 Stirling 下界 $S_0!\ge (S_0/e)^{S_0}$ 与数列 $\frac{(12 S_0^2)^S}{S!}$ 在 $1\le S\le S_0$ 上严格递增（相邻项比 $\frac{12 S_0^2}{S}\ge 12 S_0 > 1$），最小规模恰为 $S$ 的布尔函数个数满足

$$
\begin{aligned}
N_{\min}(S)
  &\le \frac{(12 S_0^2)^S}{(S-1)!}
   = S\cdot\frac{(12 S_0^2)^S}{S!} \\
  &\le S_0\cdot\frac{(12 S_0^2)^{S_0}}{S_0!}
   \le S_0\,(12 e S_0)^{S_0}.
\end{aligned}
$$

当 $n\ge 9$ 时有 $3e < 8.16 < 9 \le n$，故

$$
12 e S_0 \le \frac{3e}{n}\cdot 2^n < 2^n.
$$

于是规模不超过 $S_0$ 的全部电路所能计算的布尔函数总数满足（利用 $n+2\le S_0$ 与 $S_0(S_0+1)<2^{2n}$）

$$
\begin{aligned}
(n+2) + \sum_{S=1}^{S_0} N_{\min}(S)
  &\le S_0(S_0+1)\,(12 e S_0)^{S_0} \\
  &< 2^{2n + 2^n / 4} < 2^{2^n / 2}
\end{aligned}
$$

（因 $n\ge 9$ 时 $2n + 2^n/4 < 2^n/2$）。用 $2^{2^n}$ 去除即知，至多 $2^{-2^n/2}$ 比例的布尔函数可由规模 $\le \frac{2^n}{4n}$ 的电路计算，余下绝大多数均需 $\Omega(2^n/n)$ 规模。 $\blacksquare$

尽管随机函数几乎必然需要指数规模电路，显式证明 $\mathsf{NP}\not\subseteq\mathsf{P}/\mathsf{poly}$ 仍是理论计算机科学的核心公开难题。若 $\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}$，则会引发多项式层级的坍缩。

> [!IMPORTANT] 定理 12.3（Karp–Lipton 定理）
> 若 $\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}$，则多项式层级坍缩至第二层：$\mathsf{PH} = \Sigma_2^{\mathsf{P}}$。

**证明.** 由第 11 章的 $\mathsf{PH}$ 坍缩准则，只需证明 $\Pi_2^{\mathsf{P}}\subseteq\Sigma_2^{\mathsf{P}}$，进而只需将 $\Pi_2^{\mathsf{P}}$-完全语言

$$
\Pi_2\mathrm{SAT} \coloneqq \bigl\{\forall u\in\{0,1\}^n\,\exists v\in\{0,1\}^n\;\phi(u,v)=1\bigr\}
$$

（其中 $\phi$ 为无量词布尔公式）纳入 $\Sigma_2^{\mathsf{P}}$。

由假设 $\mathrm{SAT}\in\mathsf{P}/\mathsf{poly}$，存在多项式规模判定电路族 $\{C_m\}$ 判定 $\mathrm{SAT}$。利用 $\mathrm{SAT}$ 的**搜索-判定自归约**，可由 $\{C_m\}$ 构造规模仍为多项式 $q(m)$ 的**见证输出电路族** $\{C'_m\}$：在输入 $(\phi,u)$ 上，按 $j=1,\dots,n$ 依次调用相应长度的判定电路（各次询问可用等价可满足的 CNF 并填充到统一的多项式长度），询问将变元 $v_j$ 置 $1$（前 $j-1$ 位按已定值代入）后的剩余公式是否可满足；若是则定 $v_j=1$，否则定 $v_j=0$。只要存在满足 $\phi(u,v)=1$ 的 $v$，电路 $C'_m(\phi,u)$ 必输出一个合法满足解 $v$。

现用下述 $\Sigma_2^{\mathsf{P}}$ 谓词等价改写 $\Psi \coloneqq \forall u\,\exists v\,\phi(u,v)=1$：

$$
\exists\, C'\text{（描述长 }\le p(|\phi|)\text{ 的电路）}\;\forall u\in\{0,1\}^n,\quad
  \phi\bigl(u, C'(\phi,u)\bigr) = 1. \tag{12.1}
$$

核查双向等价：若 $\Psi$ 为真，则上述保证存在的见证电路 $C'_{|\phi|}$ 使 (12.1) 成立；反之，若存在*任意*小电路 $C'$ 使 (12.1) 成立，则对每个 $u$，值 $v\coloneqq C'(\phi,u)$ 直接充当 $\phi(u,v)=1$ 的具体见证，故 $\Psi$ 必真。由于给定电路 $C'$ 与 $u$ 后计算 $\phi(u,C'(\phi,u))$ 仅需确定多项式时间，(12.1) 严格属于 $\Sigma_2^{\mathsf{P}}$。 $\blacksquare$

若将电路深度限制为常数（$\mathsf{AC}^0$），我们便能突破一般电路的困境，用**随机限制**（random restriction）证明具体的指数规模下界。给定参数 $p\in(0,1)$，一个 $p$-随机限制 $\rho\in\{0,1,*\}^n$ 将每个变元独立地以概率 $p$ 保留自由（$*$），以概率 $\frac{1-p}{2}$ 固定为 $0$，以概率 $\frac{1-p}{2}$ 固定为 $1$；记限制后的函数为 $f|_\rho$，其最小决策树深度记作 $\mathrm{DT}(f|_\rho)$。

> [!IMPORTANT] 定理 12.4（Hå{}stad 切换引理与 $\mathrm{PARITY}\notin\mathsf{AC}^0$）
> 1. **Hå{}stad 切换引理**：设 $f:\{0,1\}^n\to\{0,1\}$ 可由宽度不超过 $k$ 的 $k$-DNF（或 $k$-CNF）计算，$\rho$ 为 $p$-随机限制。则对任意整数 $s\ge 1$，
>
> $$
> \mathbb{P}_\rho\bigl[\mathrm{DT}(f|_\rho) \ge s\bigr] \le (5 p k)^s. \tag{12.2}
> $$
>
>   特别地，凡满足 $\mathrm{DT}(f|_\rho)<s$ 的函数，按决策树叶路径展开即可同时写成 $s$-CNF 与 $s$-DNF（实现了底层析取/合取范式的“切换”）。
> 2. **$\mathsf{AC}^0$ 指数下界**：任何深度为 $d\ge 2$ 计算奇偶函数 $\mathrm{PARITY}_n(x)\coloneqq x_1\oplus\cdots\oplus x_n$ 的无界扇入电路，其规模必满足 $M = 2^{\Omega(n^{1/(d-1)})}$；特别地，$\mathrm{PARITY}\notin\mathsf{AC}^0$。

**证明.** （引理 (1) 的 Razborov 编码核心思路：对任何使“规范决策树”深度 $\ge s$ 的坏限制 $\rho$，沿规范树走向首个深达 $s$ 的路径，按每条被触及子句中的相对文字索引（至多 $k$ 种）及取值构造几乎单射的压缩编码，将 $\rho$ 映射至仅比 $\rho$ 多固定 $s$ 个变量的更短限制并附带 $O(s\log k)$ 辅助比特，计数比值即得 $(5pk)^s$。）

下由 (1) 严格推导 (2)。给定固定深度 $d\ge 2$、规模 $M_0$ 计算 $\mathrm{PARITY}_n$ 的电路。将它展开为公式树，用 De Morgan 律把 $\neg$ 推到文字层，展平同类相邻门，在较短分支上补单扇入门，使各层 $\lor$ 与 $\land$ 严格交替。所得公式仍至多 $d$ 层，补齐至 $d$ 层后的规模 $M\le(n+M_0+2)^{O(d)}$。不妨设第 $1$ 层为 $\lor$ 门——每个第 $1$ 层门视为宽度 $k_1=1$ 的 $1$-DNF。取切换深度参数 $s \coloneqq \lceil\log_2(8 M d)\rceil$，逐轮施加 $d-1$ 次独立随机限制 $\rho_1,\dots,\rho_{d-1}$：

- **第 $1$ 轮（压低底层扇入）**：取 $p_1 \coloneqq \frac{1}{10}$。对每个第 $1$ 层门 $g$（$1$-DNF），由 (12.2) 有 $\mathbb{P}[\mathrm{DT}(g|_{\rho_1})\ge s]\le (5\cdot\tfrac{1}{10}\cdot 1)^s = 2^{-s} \le \frac{1}{8Md}$。因第 $1$ 层至多 $2M$ 个门，由并界以至少 $1-\frac{1}{4d}$ 的概率，全部第 $1$ 层门同时切换为 $s$-CNF，其顶层 $\land$ 与第 $2$ 层 $\land$ 门直接合并；此时电路深度仍为 $d$，但每个第 $2$ 层门变为宽度 $\le s$ 的 $s$-CNF。
- **第 $i$ 轮（$2\le i\le d-1$，逐轮降深）**：对当前次底层至多 $2M$ 个原逻辑门，其下两层构成宽度 $\le s$ 的 $s$-CNF（或 $s$-DNF）。取 $p_i \coloneqq \frac{1}{10s}$，再由 (12.2)，每个此类门失败概率至多 $(5\cdot\frac{1}{10s}\cdot s)^s = 2^{-s}\le \frac{1}{8Md}$。由并界，以至少 $1-\frac{1}{4d}$ 的概率，它们集体切换为对偶的 $s$-DNF（或 $s$-CNF）并把顶层门并入上一层，电路深度严格减 $1$ 而新底层宽度仍受控于 $s$。

复合这 $d-1$ 轮限制得总限制 $\rho=\rho_1\circ\cdots\circ\rho_{d-1}$，等价于单次参数 $p_{\mathrm{tot}} \coloneqq p_1 p_2\cdots p_{d-1} = \frac{1}{10}(10s)^{-(d-2)}$ 的随机限制。经 $d-2$ 次降深后，由并界至少以概率 $1 - (d-1)\cdot\frac{1}{4d} > \frac{3}{4}$，限制后电路化为深度 $2$ 的 $s$-CNF 或 $s$-DNF（每条子句或合取项宽度均不超过 $s$）。

另一方面，幸存自由变元数 $N_*$ 服从二项分布 $\mathrm{Bin}(n, p_{\mathrm{tot}})$，均值 $\mu = n p_{\mathrm{tot}}$。只要 $M \le 2^{\frac{1}{50} n^{1/(d-1)}}$（对充分大 $n$），就有 $s \le \frac{1}{45} n^{1/(d-1)}$，从而对一切 $d\ge 2$ 皆有 $\mu = \frac{n}{10(10s)^{d-2}} \ge \frac{1}{10}\bigl(\frac{9}{2}\bigr)^{d-2} n^{1/(d-1)} \ge \frac{1}{10} n^{1/(d-1)} > 4s$。由 Chebyshev 不等式，$\mathbb{P}[N_* \le s] \le \frac{\mu}{(\mu-s)^2} < \frac{16}{9\mu} < \frac{1}{4}$（对充分大 $n$）。故必存在具体限制 $\rho$ 同时满足：(a) 限制后电路为宽度 $\le s$ 的 $s$-DNF 或 $s$-CNF；(b) 幸存自由变元数 $N_* > s$。然而 $\mathrm{PARITY}_n|_\rho$ 是全部 $N_*$ 个幸存变元的异或（或其取反）：若电路为 $s$-DNF，任取一被满足的合取项（宽度 $\le s < N_*$），翻转其未包含的任一幸存变元仍使该项及整个 DNF 为 $1$，却反转了奇偶性，矛盾（$s$-CNF 情形对偶，取被证伪的子句翻转漏变元同理矛盾）。故必有 $M = 2^{\Omega(n^{1/(d-1)})}$，由 $d$ 固定，原规模 $M_0$ 也满足同阶指数下界。 $\blacksquare$

在常深度无模门电路 $\mathsf{AC}^0$ 与一般多项式电路 $\mathsf{P}/\mathsf{poly}$ 之间，存在着一片结构丰富的电路复杂度“中间地带”：一方面放宽门基（引入模门 $\mathrm{MOD}_m$ 或取消非门得到单调电路）或改用有界宽分支程序，可借助多项式法、向日葵引理、非可解群对称性与算法到下界桥梁获得一系列标志性精确刻画与下界。

> [!IMPORTANT] 定理 12.5（电路复杂度中间地带的四大标志性定理）
> 记 $\mathsf{AC}^0[m]$ 为在 $\mathsf{AC}^0$ 基础上增配无界扇入模 $m$ 门（当输入和不被 $m$ 整除时输出 $1$）的常深度多项式电路类，令 $\mathsf{ACC}^0 \coloneqq \bigcup_{m\ge 2}\mathsf{AC}^0[m]$。成立以下四项结果：
>
> 1. **Smolensky 多项式法（$\mathsf{AC}^0[p]$ 下界）**：对任意两个互异素数 $p\neq q$，有 $\mathrm{MOD}_q \notin \mathsf{AC}^0[p]$；具体地，任意计算 $\mathrm{MOD}_q$ 的深度-$d$ $\mathsf{AC}^0[p]$ 电路规模必为 $2^{\Omega(n^{1/(2d)})}$。
> 2. **Razborov 单调电路下界**：仅含 $\{\land,\lor\}$（无 $\neg$ 门）的单调布尔电路判定 $n$ 顶点图是否含 $k$-团（取 $k=\lfloor n^{1/3}\rfloor$）至少需要规模 $2^{\Omega(n^{1/6})}$（经 Alon–Boppana 强化，这里限制的是单调电路）。
> 3. **Barrington 定理（$\mathsf{NC}^1 = \mathrm{BWBP}$）**：在非一致约定下，语言 $L$ 属于 $\mathsf{NC}^1$，当且仅当它可由*固定宽度 $5$*、多项式长度的分层**分支程序**（bounded-width branching program, $\mathrm{BWBP}$）计算。
> 4. **Williams 算法到下界定理（$\mathsf{NEXP}\not\subseteq\mathsf{ACC}^0$）**：存在属于 $\mathsf{NEXP}$ 的语言不能由任何非一致 $\mathsf{ACC}^0$ 电路族计算。

**证明.** 下面逐项给出核心证明结构（重点展示多项式法与非可解群对易子构造的完整机制）：

(1) **Smolensky 多项式法**：设深度为 $d$、规模为 $S$ 的 $\mathsf{AC}^0[p]$ 电路 $C$ 计算 $\mathrm{MOD}_q$。第一步（低次概率逼近）：在 $\mathbb{F}_p$ 上将每个 $\mathrm{MOD}_p$ 门精确写为 $(p-1)$ 次多项式 $(\sum y_i)^{p-1}$；对每个无界扇入 $\lor(y_1,\dots,y_m)$ 门，独立均匀抽取 $r$ 个子集 $I_1,\dots,I_r\subseteq[m]$，构造 $r(p-1)$ 次多项式 $1-\prod_{j=1}^r\bigl(1-(\sum_{i\in I_j} y_i)^{p-1}\bigr)$——若全零则恒出 $0$，若至少有一位为 $1$ 则每组随机模 $p$ 和非零概率至少 $1/2$，故单门失误率至多 $2^{-r}$。取 $r=\lceil\log_2(10 q S)\rceil$ 沿 $d$ 层复合，令原电路的输入数为 $n+q-1$，保留 $n$ 个自由变元。可对全部 $q$ 个平移电路 $C_a(x)\coloneqq 1-C(x,1^a,0^{q-1-a})$（$a=0,\dots,q-1$，分别指示 $\sum x_i\equiv -a\pmod q$）构造次数 $D\le (r(p-1))^d = O((\log S)^d)$ 的多项式 $P_a\in\mathbb{F}_p[x_1,\dots,x_n]$，使每个 $P_a$ 的误差率至多 $\frac{1}{10q}$。第二步（维数上界矛盾）：取含本原 $q$ 次单位根 $\omega$ 的扩域 $\mathbb{F}_{p^s}$（因 $p\neq q$ 必存在），作线性换元 $z_i\coloneqq 1+(\omega-1)x_i\in\{1,\omega\}$，于是单片乘积 $z_1\cdots z_n = \omega^{\sum x_i} = \sum_{a=0}^{q-1}\omega^{-a} C_a(x)$ 在至少 $\frac{9}{10}$ 比例的集合 $U\subseteq\{1,\omega\}^n$ 上与次数 $\le D$ 的线性组合多项式 $\widetilde{P}(z)\coloneqq\sum_{a=0}^{q-1}\omega^{-a} P_a(x(z))$ 一致。由于在 $\{1,\omega\}$ 上恒有仿射逆关系 $z_i^{-1}=1+\omega^{-1}-\omega^{-1}z_i$，在 $U$ 上任何次数 $>n/2$ 的多线性单项式 $z_S$ 均可写为 $\widetilde{P}(z)\prod_{i\notin S} z_i^{-1}$，把全部函数 $g:U\to\mathbb{F}_{p^s}$ 的次数压低至 $n/2+D$。故 $|U|$ 不超过次数 $\le n/2+D$ 的多线性单项式总数 $\sum_{j=0}^{\lfloor n/2+D\rfloor}\binom{n}{j}$；但 $|U|\ge \frac{9}{10}\cdot 2^n$ 结合中心二项分布尾部迫使 $D=\Omega(\sqrt{n})$，即 $(\log S)^d = \Omega(\sqrt{n}) \implies S=2^{\Omega(n^{1/(2d)})}$。

(2) **Razborov 近似法与向日葵引理**：对单调电路按拓扑序逐门用“少量小顶点集对应的成团条件之析取”近似每个门计算的单调函数。遇到 $\lor$ 或 $\land$ 合并导致族规模超限时，反复调用组合极值中的**Erdős–Rado 向日葵引理**（任意含超过 $\ell!(w-1)^\ell$ 个大小 $\le \ell$ 集合的族中必含 $w$ 个两两交集相同的“向日葵”），将 $w$ 片花瓣收缩为公共花心。每步在两类测试分布——随机 $k$-团（正例）与随机完全 $(k-1)$-部图（负例）——上引入的误差极小，而最终经收缩得到的近似器无法同时接受高比例 $k$-团并拒绝高比例完全 $(k-1)$-部图，迫使总门数至少 $2^{\Omega(n^{1/6})}$。

(3) **Barrington 定理**：反向 $\mathrm{BWBP}\subseteq\mathsf{NC}^1$ 只需将长度 $L=\operatorname{poly}(n)$ 的 $5\times 5$ 布尔转移矩阵按二叉树作 $O(\log L)=O(\log n)$ 深度并行乘积即得。正向核心在于利用非可解群 $S_5$（其交错子群 $A_5$ 为最小非阿贝尔单群）中 $5$-轮换的对易子闭合性：取两个 $5$-轮换 $\sigma_1\coloneqq(1\,2\,3\,4\,5)$ 与 $\sigma_2\coloneqq(1\,3\,5\,4\,2)$，按分支程序自左向右复合直接计算其对易子得

$$
[\sigma_1,\sigma_2] \coloneqq \sigma_1\sigma_2\sigma_1^{-1}\sigma_2^{-1} = (1\,3\,2\,5\,4),
$$

仍为一个 $5$-轮换，且 $S_5$ 中任意两个 $5$-轮换彼此共轭。称一个宽度 $5$、长度为 $L$ 的置换分支程序 $P$ *$\tau$-计算*布尔函数 $f$（$\tau$ 为 $5$-轮换），若 $f(x)=0$ 时 $P(x)=e$（恒等置换）而 $f(x)=1$ 时 $P(x)=\tau$。对电路深度 $d$ 归纳证明长度上界 $L\le 4^d$：

- $d=0$（单变量 $x_i$）：单条指令读 $x_i$，取 $0$ 映 $e$、取 $1$ 映 $\tau$（长度 $1$）。
- $\neg f$：将 $\tau^{-1}$-计算 $f$ 的程序末层置换全部右乘 $\tau$，即得 $\tau$-计算 $\neg f$（长度不变）。
- $f_1\land f_2$：由共轭性可任取 $5$-轮换 $\alpha,\beta$ 使 $[\alpha,\beta]=\tau$。顺序拼接四段递归子程序 $P_1^{(\alpha)},\ P_2^{(\beta)},\ P_1^{(\alpha^{-1})},\ P_2^{(\beta^{-1})}$：若 $f_1(x)=f_2(x)=1$，总置换为 $\alpha\beta\alpha^{-1}\beta^{-1}=\tau$；若 $f_1(x)=0$，总置换为 $e\cdot\beta^{f_2}\cdot e\cdot\beta^{-f_2}=e$；若 $f_2(x)=0$，总置换为 $\alpha^{f_1}\cdot e\cdot\alpha^{-f_1}\cdot e=e$。深度增 $1$ 长度乘 $4$，故深度 $O(\log n)$ 对应多项式长度 $4^{O(\log n)}=\operatorname{poly}(n)$。

(4) **Williams 算法到下界框架**：对 $\mathsf{ACC}^0$ 等满足所需封闭性的电路类 $\mathcal{C}$，若对每个固定的多项式规模界，其电路可满足性问题都存在 $O(2^n/n^{\omega(1)})$ 时间非平凡算法，则 $\mathsf{NEXP}\not\subseteq\mathcal{C}$（反设 $\mathsf{NEXP}\subseteq\mathcal{C}$，则简洁见证电路存在，结合 $\mathcal{C}\text{-}\mathrm{SAT}$ 提速可压垮非确定时间层级定理 $\mathsf{NTIME}(2^n)\subsetneq\mathsf{NTIME}(2^n\cdot n)$）。对 $\mathsf{ACC}^0$，利用 Beigel–Tarui 定理将其化为亚指数规模的 $\mathrm{SYM}\circ\mathrm{AND}$ 电路，再用快速偏序卷积/Walsh 变换批量求值给出 $2^n/2^{n^\delta}$ 时间的 $\mathsf{ACC}^0\text{-}\mathrm{SAT}$ 算法，从而无条件推出 $\mathsf{NEXP}\not\subseteq\mathsf{ACC}^0$。 $\blacksquare$

与电路下界相对应，**证明复杂度**追问：在固定推理规则下，反驳一个不可满足命题公式（如 $\mathrm{PHP}_n^{n+1}$）的最短证明究竟有多长？由 Cook–Reckhow 框架，$\mathrm{UNSAT}$ 存在多项式规模命题证明系统当且仅当 $\mathsf{NP}=\mathsf{coNP}$。最基础且直接支配 CDCL SAT 求解器性能的系统是**归结证明**。

> [!NOTE] 定义 12.6（归结证明与鸽笼原理公式 $\mathrm{PHP}_n^{n+1}$）
> 1. **归结证明**（Resolution）从一组初始子句 $\mathcal{F}$ 出发，反复应用唯一推导规则：由 $C\lor x$ 与 $D\lor\neg x$ 推出归结式 $C\lor D$。若推导序列以空子句 $\square$ 终结，称其为 $\mathcal{F}$ 的一个**归结反驳**；序列总子句数称为**规模**（size），最大子句文字数称为**宽度**（width）。
> 2. **鸽笼原理公式** $\mathrm{PHP}_n^{n+1}$ 含 $n(n+1)$ 个变元 $p_{i,j}$（$i\in[n+1], j\in[n]$，意为“鸽子 $i$ 入洞 $j$”），由两族子句组成：
>
> $$
> P_i \coloneqq \bigvee_{j=1}^{n} p_{i,j}\quad (\forall i\in[n+1]),
>     \qquad
>     H_{i,i',j} \coloneqq (\neg p_{i,j}\lor\neg p_{i',j})\quad (\forall i<i',\ j).
> $$

> [!IMPORTANT] 定理 12.7（Haken 鸽笼原理归结下界）
> 对任意 $n\ge 1$，任何针对 $\mathrm{PHP}_n^{n+1}$ 的归结反驳，其规模至少为 $2^{\Omega(n)}$（具体地 $\Omega(2^{n/20})$）。

**证明.** 先看 $m+1$ 只鸽子、$m$ 个洞的情形。用部分单射给全部变元赋值，恰在已配对的位置置 $1$，其余位置置 $0$。对任一子句 $C$，令 $\mu(C)$ 为使下述条件成立的鸽子集 $I$ 的最小大小：每个定义域包含 $I$ 的部分单射均满足 $C$。初始子句的 $\mu$ 至多为 $1$，空子句的 $\mu$ 为 $m+1$。归结式的 $\mu$ 不超过两前提的 $\mu$ 之和，因为可取两个见证集的并。把子句加上新文字的弱化操作也不会增加 $\mu$。故当 $m\ge4$ 时，任何反驳中第一条 $\mu\ge m/3$ 的子句都满足 $m/3\le \mu<2m/3$。

称配对 $(i,j)$ 能满足 $C$，若把 $p_{i,j}$ 置 $1$、同行同列其余变元置 $0$ 后，$C$ 中已有真文字。取上述子句的最小见证集 $I$，记 $h=|I|$。对每个 $i\in I$，由极小性存在覆盖 $I\setminus\{i\}$ 且证伪 $C$ 的部分单射，它没有给 $i$ 配洞。任选一个未被 $I\setminus\{i\}$ 占用的洞 $j$，将 $i$ 放入其中，必要时先移走占用它的鸽子。新单射覆盖 $I$，必使 $C$ 为真。改变的变元均在第 $j$ 列，故配对 $(i,j)$ 本身就能满足 $C$。这样的配对至少有 $h(m-h+1)\ge 2m^2/9$ 个。

回到原反驳，依次从剩余鸽子与洞中均匀随机选取一对并如上固定其行列，共作 $r=\lfloor n/3\rfloor$ 次，令 $m=n-r$。删去已满足的子句和其余子句中的假文字，得到小鸽笼公式的反驳，允许弱化（若归结变元已固定，保留下来的结论由未满足的前提弱化得到）。因而必有某条原子句存活且仍有至少 $2m^2/9$ 个配对能使它满足。对每条固定的原子句，此类配对数随限制只减不增。只要仍达此门槛，下一步就至少以 $2m^2/(9n(n+1))$ 的概率令它满足并删去。因此若原反驳规模为 $L$，并界给出

$$
1\le L\left(1-\frac{2m^2}{9n(n+1)}\right)^r,
  \qquad
  \log_2 L\ge \frac n3\log_2\frac{81}{73}-O(1).
$$

由 $\frac13\log_2(81/73)>1/20$ 即得结论。 $\blacksquare$

这一指数下界直接解释了第 11 章 CDCL 求解器在 $\mathrm{PHP}_n^{n+1}$ 上冲突数呈指数增长的现象：CDCL 的每次 1-UIP 学习都是在生成归结子句。反之，若改用允许整数线性不等式加法的**割平面证明系统**（Cutting Planes），可先推出每洞的 $\sum_i p_{i,j}\le 1$。固定一个洞，把前 $k$ 只的和至多为 $1$ 乘以 $k-1$，加上第 $k+1$ 只与前 $k$ 只的 $k$ 条两两互斥约束。除以 $k$ 并将右端 $2-1/k$ 向下取整，即得前 $k+1$ 只的和至多为 $1$。再将各洞的上界与每只鸽子的 $\sum_j p_{i,j}\ge 1$ 分别求和，仅需 $O(n^3)$ 步即可推出 $n+1\le n$ 的矛盾。

为何 Hå{}stad 切换引理适用于 $\mathsf{AC}^0$，却难以推广到一般电路类 $\mathsf{P}/\mathsf{poly}$？Razborov 与 Rudich 给出了如下元障碍定理。

> [!IMPORTANT] 定理 12.8（Razborov–Rudich 自然证明障碍）
> 称 $n$ 元布尔函数族的一组组合性质 $\mathcal{C}=\{\mathcal{C}_n\}$ 是针对电路类 $\Lambda$ 的**自然性质**，若满足：
>
> 1. **可构造性**：给定 $f$ 的真值表（长 $N=2^n$），可在 $\operatorname{poly}(N)$ 时间内判定 $f\in\mathcal{C}_n$；
> 2. **大测度性**：均匀随机布尔函数 $f$ 满足 $\mathbb{P}_f[f\in\mathcal{C}_n] \ge 2^{-O(n)}$；
> 3. **有用性**：对 $\Lambda$ 中的任意布尔函数族 $\{f_n\}_{n\ge 1}$，当 $n$ 充分大时均有 $f_n\notin\mathcal{C}_n$。当 $\Lambda=\mathsf{P}/\mathsf{poly}$ 时，这一渐近条件等价于对任意固定多项式 $p(n)$，只要 $n$ 充分大，$\mathcal{C}_n$ 便不含任何可由规模不超过 $p(n)$ 的电路计算的 $n$ 元布尔函数。
>
> 若 $\mathsf{P}/\mathsf{poly}$ 中存在抗次指数时间攻击的伪随机函数族（PRF），则*不存在*任何针对 $\mathsf{P}/\mathsf{poly}$ 的自然证明。

**证明.** 反设存在针对 $\mathsf{P}/\mathsf{poly}$ 的自然性质 $\mathcal{C}=\{\mathcal{C}_n\}$。将可构造性判定算法视作区分器 $D$：输入某个待测函数 $f:\{0,1\}^n\to\{0,1\}$ 的完整真值表，耗时 $2^{c_1 n}$ 输出 $1$ 当且仅当 $f\in\mathcal{C}_n$。设 $\{f_k\}$ 是安全参数 $\kappa$ 下抗 $2^{\kappa^\varepsilon}$-时间攻击、可由 $\operatorname{poly}(\kappa)$ 规模电路计算的伪随机函数族，并取输入长度 $n \coloneqq \lceil \kappa^{\varepsilon/(2 c_1)}\rceil$。令 $f_k$ 仅在前 $n$ 位输入变化而将其余输入位固定为零，则对每个密钥 $k$ 所得 $n$ 元函数均可由规模不超过同一多项式 $p(n)=\operatorname{poly}(\kappa)$ 的电路计算。当 $\kappa$ 与 $n$ 充分大时，大测度性对真随机函数 $R$ 给出 $\mathbb{P}[D(R)=1]\ge 2^{-c_2 n}$，而有用性强制对全部密钥 $k$ 皆有 $f_k\notin\mathcal{C}_n$，即 $\mathbb{P}_k[D(f_k)=1]=0$。于是 $D$ 在次指数时间 $2^{c_1 n} \ll 2^{\kappa^\varepsilon}$ 内以显著优势 $\ge 2^{-c_2 n}$ 区分了 $f_k$ 与真随机函数，与伪随机函数族的密码学安全性矛盾。 $\blacksquare$

Hå{}stad 切换引理本质上属于自然证明（随机函数在随机限制下高概率不简化为浅决策树，具有大测度与可构造性），它之所以不触发矛盾，恰恰因为 $\mathsf{AC}^0$ 弱到无法计算伪随机函数；而欲证 $\mathsf{NP}\not\subseteq\mathsf{P}/\mathsf{poly}$，证明技术必须绕开相对化障碍、自然证明障碍以及下文刻画的**代数化障碍**——三者合称复杂度下界理论的**三大障碍**。

> [!IMPORTANT] 定理 12.9（Aaronson–Wigderson 代数化障碍）
> 对任意神谕语言 $A\subseteq\{0,1\}^*$（在长度 $n$ 上记特征函数 $A_n:\{0,1\}^n\to\{0,1\}$），称一族有限域低次多元多项式 $\widetilde{A}=\{\widetilde{A}_{n,q}:\mathbb{F}_q^n\to\mathbb{F}_q\}$（单变元次数受限于常数或 $\operatorname{poly}(n)$）为 $A$ 的**代数扩张**（algebraic extension），若对一切 $x\in\{0,1\}^n$ 均有 $\widetilde{A}_{n,q}(x)=A_n(x)$。称包含关系 $\mathcal{C}_1\subseteq\mathcal{C}_2$ **代数化**（algebrizes），若对一切神谕 $A$ 及其任意低次代数扩张 $\widetilde{A}$ 皆有 $\mathcal{C}_1^A\subseteq\mathcal{C}_2^{\widetilde{A}}$；称分离关系 $\mathcal{C}_1\not\subseteq\mathcal{C}_2$ 代数化，若对一切 $A$ 与 $\widetilde{A}$ 皆有 $\mathcal{C}_1^{\widetilde{A}}\not\subseteq\mathcal{C}_2^A$。则：
>
> 1. 第 14 章基于算术化的非相对化定理（如 $\mathsf{PSPACE}\subseteq\mathsf{IP}$，其带扩张神谕形式为 $\mathsf{PSPACE}^A\subseteq\mathsf{IP}^{\widetilde{A}}$）均属于代数化技术；
> 2. 存在神谕 $A$ 与低次代数扩张 $\widetilde{A}$ 使 $\mathsf{NP}^{\widetilde{A}}\subseteq\mathsf{P}^A\subseteq\mathsf{P}/\mathsf{poly}^A$，亦存在神谕 $B$ 使其低次代数扩张 $\widetilde{B}$ 满足 $\mathsf{NP}^B\not\subseteq\mathsf{P}^{\widetilde{B}}$（乃至 $\mathsf{NP}^B\not\subseteq\mathsf{P}/\mathsf{poly}^{\widetilde{B}}$）。因此，任何能够代数化的证明技术（包括纯算术化与和校验方法）既无法证明分离 $\mathsf{P}\neq\mathsf{NP}$ 或 $\mathsf{NP}\not\subseteq\mathsf{P}/\mathsf{poly}$，也无法证明包含 $\mathsf{P}=\mathsf{NP}$ 或 $\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}$。

**证明.** （证明要点）(1) 在 Shamir 协议的算术化中，将神谕 $A$ 的布尔查询用低次代数扩张 $\widetilde{A}$ 表示，并在需要时逐变量降次，从而验证者可在 $\mathbb{F}_q^n$ 任意点查询 $\widetilde{A}$ 并沿用原有和校验证明，故其自然代数化。
(2) 令神谕 $A$ 取为 $\mathsf{PSPACE}$-完全语言 $\mathrm{TQBF}$，并取其可在 $\mathsf{PSPACE}$ 内直接计算的多线性扩张 $\widetilde{A}$，立得 $\mathsf{NP}^{\widetilde{A}}\subseteq\mathsf{PSPACE}=\mathsf{P}^A\subseteq\mathsf{P}/\mathsf{poly}^A$，故任何代数化分离都无法证得 $\mathsf{P}\neq\mathsf{NP}$ 或 $\mathsf{NP}\not\subseteq\mathsf{P}/\mathsf{poly}$。反之，利用双人通信复杂度中的集合不相交问题 $\mathrm{DISJ}_{2^n}$ 构造神谕 $B$ 及其多线性扩张 $\widetilde{B}$：首先，对一致类 $\mathsf{P}^{\widetilde{B}}$，在每个长度 $n$ 上将一对布尔向量 $X_n, Y_n\in\{0,1\}^{2^n}$ 分别编码为 $B(1^n,y,0)=X_n(y)$ 与 $B(1^n,y,1)=Y_n(y)$，定义 $L_B\coloneqq\{1^n : \exists y\in\{0,1\}^n,\, B(1^n,y,0)=B(1^n,y,1)=1\}\in\mathsf{NP}^B$。因多线性扩张关于末位坐标呈线性组合，甲乙双方仅交换 $O(\log q)=\operatorname{poly}(n)$ 比特即可精确模拟对 $\widetilde{B}$ 在 $\mathbb{F}_q$ 上的一次查询，故任何 $\mathsf{P}^{\widetilde{B}}$ 算法在其余长度的神谕回答固定时，均诱导一个多项式比特通信协议。由定理 12.13，它必在某对向量上出错。逐阶段对带多项式时钟的机器取足够大的新长度，选定这对向量并固定该机可能查询的所有长度，即可使每台机器至少出错一次。其次，为将分离推进至非一致类 $\mathsf{P}/\mathsf{poly}^{\widetilde{B}}$，单个一元实例 $1^n$ 不再奏效——依赖神谕 $B$ 的建议串 $\alpha_n$ 仅需 $1$ 比特即可硬编码该实例答案。为此须在每个长度 $n$ 上对全部 $2^n$ 个输入 $x\in\{0,1\}^n$ 独立编码一份由 $\mathrm{DISJ}_{2^n}$ 困难分布抽得的稀疏随机实例 $(X_x,Y_x)$，定义 $L_B\coloneqq\{x\in\{0,1\}^n : \exists y\in\{0,1\}^n,\, B(x,y,0)=B(x,y,1)=1\}\in\mathsf{NP}^B$。对任意固定规模 $s=\operatorname{poly}(n)$ 的神谕电路 $C$，在全部 $2^n$ 个输入上模拟 $C^{\widetilde{B}}$ 仅耗总通信量 $O(2^n s^2)\ll 2^n\cdot 2^n$；固定其余长度的神谕后，由 $\mathrm{DISJ}_{2^n}$ 的强直积通信下界，单个固定电路同时答对全部 $2^n$ 个实例的概率至多为 $2^{-\Omega(2^n)}$。对固定多项式规模界下的 $2^{\operatorname{poly}(n)}$ 个电路取并界，有电路全部答对的概率上界为 $2^{\operatorname{poly}(n)-\Omega(2^n)}$，对 $n$ 可求和。由 Borel–Cantelli 引理，对每个固定规模界，几乎必然仅有有限多个长度能全部答对。再对所有整数次幂规模界取可数交，即得满足 $\mathsf{NP}^B\not\subseteq\mathsf{P}/\mathsf{poly}^{\widetilde{B}}$ 的神谕 $B$，故任何代数化包含也无法证得 $\mathsf{P}=\mathsf{NP}$ 或 $\mathsf{NP}\subseteq\mathsf{P}/\mathsf{poly}$。定理 12.5(4) 的 Williams 证明之所以成功突破，正是因为其依赖了图灵机非确定时间层级与具体电路可满足性算法的非代数化组合。 $\blacksquare$

> **注 12.10（元复杂度与最小电路规模问题（$\mathrm{MCSP}$））**：
自然证明障碍（定理 12.8）促使理论界直接把“判定一个函数的电路复杂度”本身作为核心研究对象，形成**元复杂度**（meta-complexity）方向。定义**最小电路规模问题**（Minimum Circuit Size Problem, $\mathrm{MCSP}$）：输入为 $n$ 元布尔函数 $f:\{0,1\}^n\to\{0,1\}$ 的完整真值表（长度 $N=2^n$）与阈值 $s$（一元编码），判定 $f$ 是否可由规模不超过 $s$ 的布尔电路计算。显然 $\mathrm{MCSP}\in\mathsf{NP}$（以电路为证书并在全部 $N$ 个输入上核验），但其是否属于 $\mathsf{P}$ 或 $\mathsf{NP}$-完全至今仍是重大公开问题：一方面，若 $\mathrm{MCSP}\in\mathsf{P}$，则“电路规模 $>s$”本身即构成针对 $\mathsf{P}/\mathsf{poly}$ 的自然性质，从而直接攻破一切拟多项式安全伪随机函数；另一方面，近期关于 $\mathrm{MCSP}$ 及第 10 章时间有界 Kolmogorov 复杂度 $K^t$ 的平均情形困难性研究证明，密码学单向函数的存在性与 $K^t$ 的平均情形难解性严格等价（见第 18 章）。

## 12.2 双人通信复杂度：单色矩形、愚弄集、秩下界与随机通信

现在将视角转向分布式信息交换：甲（Alice）与乙（Bob）各持私有输入 $x\in\mathcal{X}$、$y\in\mathcal{Y}$，拥有无限本地算力，目标是以最少的双向通信比特协同算出 $f(x,y)\in\{0,1\}$。

> [!NOTE] 定义 12.11（确定性通信协议、单色矩形与随机通信）
> 1. 一个计算 $f:\mathcal{X}\times\mathcal{Y}\to\{0,1\}$ 的**确定性协议**是一棵有限满二叉树 $T$：每个内节点指定当前发言者（甲或乙）及该发言者仅依赖自身输入的一比特发送函数；每片叶子标有双方共同知晓的输出值 $0$ 或 $1$。协议的**通信代价**定义为树深；$f$ 的**确定性通信复杂度** $D(f)$ 是正确计算 $f$ 的所有协议中的最小树深。
> 2. 定义函数矩阵 $M_f\in\{0,1\}^{|\mathcal{X}|\times|\mathcal{Y}|}$，其 $(x,y)$ 元为 $f(x,y)$。形如 $A\times B$（$A\subseteq\mathcal{X}, B\subseteq\mathcal{Y}$）的子集称为**组合矩形**；若 $f$ 在 $A\times B$ 上取常值，则称为**单色矩形**（monochromatic rectangle）。
> 3. 在**公开随机币**协议中，双方共享无限长均匀随机串 $r$；允许至多 $\epsilon$ 错误概率的最小最坏通信位数记为 $R_\epsilon^{\mathrm{pub}}(f)$。

> [!IMPORTANT] 引理 12.12（协议叶的单色矩形剖分引理）
> 若协议树 $T$ 正确计算 $f$ 且含 $L$ 片叶子，则每片叶子 $\ell$ 对应的兼容输入集 $R_\ell\coloneqq\{(x,y) : (x,y)\text{ 沿 }T\text{ 抵达 }\ell\}$ 都是单色矩形，且 $\{R_\ell\}$ 构成 $\mathcal{X}\times\mathcal{Y}$ 的一个不交剖分。特别地，将 $M_f$ 剖分为单色矩形所需的最少矩形数 $\chi(f)$ 满足 $D(f)\ge \lceil\log_2 \chi(f)\rceil$。

**证明.** 对节点深度作归纳证明任意节点 $v$ 的兼容输入集 $R_v$ 皆为矩形：根节点对应全集 $\mathcal{X}\times\mathcal{Y}$，显然为矩形。设内节点 $v$ 对应矩形 $A\times B$ 且由甲发言（发送函数 $a:A\to\{0,1\}$），则走左子分支 $0$ 的输入集为 $\{x\in A : a(x)=0\}\times B$，走右子分支 $1$ 的输入集为 $\{x\in A : a(x)=1\}\times B$，二者皆为矩形且互不相交；乙发言时对 $B$ 作对称划分。到达叶子 $\ell$ 时协议输出常数 $b_\ell\in\{0,1\}$，由协议正确性必有 $f(x,y)=b_\ell$ 对所有 $(x,y)\in R_\ell$ 成立，故 $R_\ell$ 为单色矩形。因树深 $d$ 至多有 $2^d$ 片叶子，故 $\chi(f)\le L\le 2^d$，取最优协议便有 $d=D(f)$。 $\blacksquare$

由矩形剖分可直接导出两种常用的下界方法：组合视角的**愚弄集**与线性代数视角的**矩阵秩**。

> [!IMPORTANT] 定理 12.13（愚弄集方法与集合不相交下界）
> 设 $S=\{(x_1,y_1),\dots,(x_m,y_m)\}\subseteq\mathcal{X}\times\mathcal{Y}$ 为 $f$ 的一个**愚弄集**（fooling set）：存在常值 $b\in\{0,1\}$ 使对一切 $i$ 有 $f(x_i,y_i)=b$，且对任意 $i\neq j$，交叉输入 $(x_i,y_j)$ 与 $(x_j,y_i)$ 中至少有一个的函数值不等于 $b$。则
>
> $$
> D(f) \ge \lceil\log_2 m\rceil.
> $$
>
> 特别地，对集合不相交函数 $\mathrm{DISJ}_n(A,B)\coloneqq\mathbf{1}_{A\cap B=\emptyset}$（$A,B\subseteq[n]$），有 $D(\mathrm{DISJ}_n) \ge n+1$（当 $n\ge 1$ 且双方均需知晓输出）。

**证明.** 任取愚弄集中两个不同点 $(x_i,y_i)$ 与 $(x_j,y_j)$。若二者落入同一单色矩形 $A\times B$，则由笛卡尔积闭包性 $(x_i,y_j)$ 与 $(x_j,y_i)$ 亦必属于 $A\times B$，迫使 $f(x_i,y_j)=f(x_j,y_i)=b$，与愚弄集定义矛盾。故任意 $b$-单色矩形至多包含 $S$ 中的 $1$ 个元素，协议至少需 $m$ 片标 $b$ 的叶子，从而 $D(f)\ge\lceil\log_2 m\rceil$。

对 $\mathrm{DISJ}_n$，构造补集配对族 $S\coloneqq\{(A,\overline{A}) : A\subseteq[n]\}$，大小 $m=2^n$，每对均不相交（$b=1$）。对任意 $A\neq B$，必有 $A\setminus B\neq\emptyset$ 或 $B\setminus A\neq\emptyset$，即 $A\cap\overline{B}\neq\emptyset$ 或 $B\cap\overline{A}\neq\emptyset$，故 $(A,\overline{B})$ 与 $(B,\overline{A})$ 至少一者取值为 $0$。于是 $S$ 是大小 $2^n$ 的 $1$-愚弄集，协议至少有 $2^n$ 片 $1$-叶子；又当 $n\ge 1$ 时 $(\{1\},\{1\})$ 取值为 $0$，至少还需 $1$ 片 $0$-叶子，总叶数 $\ge 2^n+1$，故 $D(\mathrm{DISJ}_n)\ge\lceil\log_2(2^n+1)\rceil = n+1$（甲发 $n$ 位指示向量、乙回传 $1$ 位答案恰好达界）。 $\blacksquare$

> [!IMPORTANT] 定理 12.14（通信矩阵的对数秩下界）
> 对任意数域 $\mathbb{F}$（常见 $\mathbb{F}={\mathbb{R}}$ 或 $\mathbb{F}_2$），记函数矩阵 $M_f$ 在域 $\mathbb{F}$ 上的秩为 $\mathrm{rank}_{\mathbb{F}}(M_f)$。则
>
> $$
> D(f) \ge \log_2 \mathrm{rank}_{\mathbb{F}}(M_f). \tag{12.3}
> $$

**证明.** 由引理 12.12，令 $\mathcal{L}_1$ 为最优确定协议中全部标 $1$ 的叶子集合，则 $\mathcal{L}_1$ 对应的单色矩形 $\{A_\ell\times B_\ell\}_{\ell\in\mathcal{L}_1}$ 互不相交地精确覆盖 $M_f$ 中全部 $1$-位置，于是矩阵分解为

$$
M_f = \sum_{\ell\in\mathcal{L}_1} \mathbf{1}_{A_\ell}\,\mathbf{1}_{B_\ell}^\top.
$$

每个外积 $\mathbf{1}_{A_\ell}\mathbf{1}_{B_\ell}^\top$ 的秩恒为 $1$（见卷四第 1 章），由矩阵秩的次可加性立得 $\mathrm{rank}_{\mathbb{F}}(M_f)\le |\mathcal{L}_1|\le 2^{D(f)}$，取对数即得 (12.3)。（注：将矩阵改为 $\pm 1$ 相位阵 $H_{x,y}=(-1)^{f(x,y)}$ 时，同理有 $\mathrm{rank}_{\mathbb{F}}(H)\le 2^{D(f)}$。） $\blacksquare$

由此直接得出：等值函数 $\mathrm{EQ}_n(x,y)\coloneqq\mathbf{1}_{x=y}$ 的矩阵是 $2^n$ 阶单位阵 $I_{2^n}$，秩为 $2^n$，故 $D(\mathrm{EQ}_n)\ge n$；模 $2$ 内积 $\mathrm{IP}_n(x,y)\coloneqq\langle x,y\rangle\bmod 2$ 的相位矩阵为 $2^n$ 阶 Hadamard 阵 $H_n$，满足 $H_n H_n^\top = 2^n I_{2^n}$，满秩 $2^n$，故 $D(\mathrm{IP}_n)\ge n$。相比之下，只要允许公开随机性与任意小的错误率，$\mathrm{EQ}_n$ 的通信复杂度便从线性 $n$ 位降至常数。

> [!IMPORTANT] 命题 12.15（公开随机指纹与 $\mathrm{EQ}_n$ 的指数分离）
> 在定义 12.11 双方均知晓输出的标准模型下，对任意错误率 $\epsilon\in(0,1)$ 与任意输入长度 $n\ge 1$，等值问题的公开随机通信复杂度满足
>
> $$
> R_\epsilon^{\mathrm{pub}}(\mathrm{EQ}_n) \le \lceil\log_2(1/\epsilon)\rceil + 1,
> $$
>
> 独立于输入长度 $n$；若仅要求乙单方输出，则上界进一步降为 $\lceil\log_2(1/\epsilon)\rceil$。相比之下，集合不相交即便允许双边随机误差仍需 $R_{1/3}^{\mathrm{pub}}(\mathrm{DISJ}_n)=\Omega(n)$。

**证明.** 取 $k\coloneqq\lceil\log_2(1/\epsilon)\rceil$。甲乙利用公开随机串取出 $k$ 个独立均匀随机向量 $r_1,\dots,r_k\in\mathbb{F}_2^n$。甲计算 $k$ 位指纹 $h(x)\coloneqq(\langle x,r_1\rangle,\dots,\langle x,r_k\rangle)\bmod 2$ 并发送给乙，乙比对 $h(x)=h(y)$ 并将 $1$ 位判定结果回传给甲，使双方共同获知输出，总通信为 $k+1$ 位；若仅要求乙单方输出，则省去末位回传，通信量为 $k$ 位。若 $x=y$ 则必输出 $1$（零误差）。若 $x\neq y$，记非零差向量 $\Delta\coloneqq x\oplus y$ 并固定一个使 $\Delta_j=1$ 的坐标 $j$；对任意向量 $r\in\mathbb{F}_2^n$，将其与翻转第 $j$ 位的 $r'\coloneqq r\oplus e_j$ 配对，由于 $\langle \Delta, r'\rangle = \langle \Delta, r\rangle \oplus 1$，每对中恰有一者使 $\langle \Delta, r\rangle=0$，故单次碰撞概率精确为 $\frac12$。$k$ 次独立重复的误判概率为 $2^{-k}\le\epsilon$。 $\blacksquare$

#### 例 12.16（单向查表的 Hamming 压缩与矩阵秩的数域敏感性）

1. **单向 $7$ 位查表与容错压缩**：甲持 $x\in\{0,1\}^7$，乙持索引 $i\in[7]$ 欲获 $x_i$，仅允许甲发一条 $m$ 位消息。严格无错时不同输入须映射至不同消息，故 $m\ge 7$。若放宽为“每串至多允许错 $1$ 位”，乙恢复的每条码字可覆盖半径 $1$ 的 Hamming 球（含 $1+7=8$ 个串），故需 $8\cdot 2^m\ge 2^7=128\Rightarrow m\ge 4$。利用 $(7,4)$ Hamming 校验码（第 17 章），全空间恰被 $16$ 个互不相交的 $8$ 元球不重不漏地覆盖：甲计算 $3$ 位伴随式 $s=\bigoplus_{x_i=1} i$，若 $s\ne0$ 则翻转第 $s$ 位，随后发送对应 $4$ 位码字编号，恰达下界 $m=4$。
2. **数域敏感性**：设 $3\times 3$ 矩阵 $M=J_3-I_3$（对角为 $0$、非对角为 $1$），其行列式 $\det(M)=2$。在实数域 ${\mathbb{R}}$ 上 $\mathrm{rank}_{\mathbb{R}}(M)=3$（给出 $D\ge\lceil\log_2 3\rceil=2$），而在二元域 $\mathbb{F}_2$ 上 $2\equiv 0$ 且三行之和为零，降秩为 $\mathrm{rank}_{\mathbb{F}_2}(M)=2$。因此应用定理 12.14 时必须明确所选数域。

## 12.3 细粒度复杂度（$\mathsf{ETH}/\mathsf{SETH}/\mathrm{OMv}$）与参数化复杂度（$\mathsf{FPT}$、$\mathsf{W}$-层级与树宽 DP）

传统的 $\mathsf{P}\neq\mathsf{NP}$ 仅区分多项式与超多项式，既无法解释为何诸多 $\mathsf{P}$ 内问题（如编辑距离、直径计算）长期未能突破 $O(n^2)$，也无法辨识哪些 $\mathsf{NP}$-困难问题在结构参数受限时其实高效可解。细粒度复杂度与参数化复杂度正从这两端给出精确标尺。

> [!NOTE] 定义 12.17（$\mathsf{ETH}/\mathsf{SETH}$、稀疏化引理与正交向量问题 $\mathrm{OV}$）
> 对每个 $k\ge 3$，记 $s_k \coloneqq \inf\{\delta > 0 : k\text{-}\mathrm{SAT}\text{ 可在 }O(2^{\delta n})\text{ 时间内判定}\}$。
>
> 1. **指数时间假设（$\mathsf{ETH}$）**断言 $s_3 > 0$（即 $\mathrm{3SAT}$ 不存在 $2^{o(n)}$ 时间算法）；**强指数时间假设（$\mathsf{SETH}$）**进一步断言 $\lim_{k\to\infty} s_k = 1$（即对任意 $\delta>0$，总存在充分大 $k$ 使 $k$-$\mathrm{SAT}$ 不能在 $O(2^{(1-\delta)n})$ 时间内求解）。
> 2. **稀疏化引理**（Sparsification Lemma）：对任意 $k\ge 3$ 与任意 $\varepsilon > 0$，存在常数 $c(k,\varepsilon)$，使得任意 $n$ 变元 $k$-CNF $\varphi$ 均可在 $O(2^{\varepsilon n})$ 时间内等价分解为至多 $2^{\varepsilon n}$ 个 $k$-CNF $\varphi_1,\dots,\varphi_t$ 之析取，其中每个 $\varphi_r$ 至多含 $c(k,\varepsilon)\cdot n$ 条子句。
> 3. **正交向量问题（$\mathrm{OV}$）**：给定两个各含 $N$ 个 $d$ 维布尔向量的列表 $A,B$（向量可重复），判定是否存在 $a\in A, b\in B$ 满足内积 $\sum_{j=1}^d a_j b_j = 0$。

朴素求解 $\mathrm{OV}$ 耗时 $O(N^2 d)$。下面用中间相遇（split-and-list）归约证明：只要能在真正亚二次时间内解决 $\mathrm{OV}$，强指数时间假设 $\mathsf{SETH}$ 即不成立。

> [!IMPORTANT] 定理 12.18（$\mathsf{SETH} \implies \mathrm{OV}$ 二次时间下界）
> 若存在常数 $\delta > 0$ 与算法，对维数 $d=\omega(\log N)$ 的 $\mathrm{OV}$ 实例在 $O(N^{2-\delta}\,\operatorname{poly}(d))$ 时间内求解，则 $\mathsf{SETH}$ 不成立。

**证明.** 不妨设 $0<\delta\le1$。假设存在以 $O(N^{2-\delta} d^c)$ 时间求解 $\mathrm{OV}$ 的算法 $\mathcal{A}$。任取固定宽度 $k\ge 3$ 与任意 $n$ 变元 $k$-CNF $\varphi$。先令 $\varepsilon \coloneqq \delta/4$ 应用稀疏化引理，在 $O(2^{\varepsilon n})$ 时间内将 $\varphi$ 化为至多 $2^{\varepsilon n}$ 个 $k$-CNF $\varphi_r$，每个公式的子句数满足 $m\le C(k,\varepsilon) n$。

对单个稀疏公式 $\varphi_r$（子句为 $C_1,\dots,C_m$），将 $n$ 个变元平分为左右两半 $X_1$（$\lfloor n/2\rfloor$ 个）与 $X_2$（$\lceil n/2\rceil$ 个）。

- 对 $X_1$ 的每组部分赋值 $\alpha\in\{0,1\}^{|X_1|}$，构造 $m$ 维向量 $v(\alpha)\in\{0,1\}^m$：第 $j$ 维置 $0$ 当且仅当 $\alpha$ 已令子句 $C_j$ 为真，否则置 $1$（表示“左侧尚未满足 $C_j$”）。如此构成集合 $A$，大小 $N_1 = 2^{\lfloor n/2\rfloor}$。
- 对称地，由 $X_2$ 的全部部分赋值 $\beta$ 构造向量集 $B=\{w(\beta)\}\subseteq\{0,1\}^m$，大小 $N_2 = 2^{\lceil n/2\rceil}\le 2 N_1$。

核查等价性：对任意 $(\alpha,\beta)$，

$$
\begin{aligned}
\langle v(\alpha), w(\beta)\rangle = 0
  &\iff \forall j\in[m],\ \bigl(v(\alpha)_j = 0 \lor w(\beta)_j = 0\bigr) \\
  &\iff \text{每条子句 }C_j\text{ 均被 }\alpha\text{ 或 }\beta\text{ 满足}
   \iff (\alpha,\beta)\models\varphi_r.
\end{aligned}
$$

令 $N\coloneqq N_1 = 2^{\lfloor n/2\rfloor}$（当 $n$ 为奇数时将大小为 $2N$ 的 $B$ 均分为两个大小恰为 $N$ 的子集分别调用 $\mathcal{A}$），并将所有向量末尾补零扩维至 $d\coloneqq\max(m,\lceil n\log_2(n+2)\rceil)=\omega(\log N)$（补零不改变内积）。调用 $\mathcal{A}$ 至多两次判定 $\varphi_r$ 可满足性耗时 $O(N^{2-\delta} d^c) = O(2^{(1-\delta/2)n} (n\log n)^c)$。遍历全部至多 $2^{\varepsilon n}$ 个稀疏分支的总时间为

$$
O\bigl(2^{\varepsilon n}\cdot 2^{(1-\delta/2)n} (n\log n)^c\bigr)
  = O\bigl(2^{(1-\delta/4)n} (n\log n)^c\bigr).
$$

因 $\delta/4 > 0$ 与 $k$ 无关，对一切 $k\ge 3$ 均有 $s_k\le 1-\delta/4 < 1$，与 $\mathsf{SETH}$ 矛盾。 $\blacksquare$

$\mathsf{ETH}/\mathsf{SETH}$ 主要用于确立静态图论与字符串问题（如编辑距离、直径计算）的多项式下界；针对边或点随时间实时增删的*动态图数据结构*，细粒度复杂度进一步引入了**在线矩阵—向量乘法猜想**（$\mathrm{OMv}$ Conjecture）。

> [!IMPORTANT] 命题 12.19（在线矩阵—向量乘法猜想（$\mathrm{OMv}$）与动态图条件时间下界）
> 1. **$\mathrm{OMv}$ 问题与猜想**：先给定 $n\times n$ 布尔矩阵 $M\in\{0,1\}^{n\times n}$ 并允许任意 $\operatorname{poly}(n)$ 时间预处理；随后在线逐个到达 $n$ 个布尔向量 $v_1,\dots,v_n\in\{0,1\}^n$，算法必须在收到 $v_{t+1}$ 之前先输出布尔半环乘积 $M v_t\in\{0,1\}^n$（其中 $(Mv_t)_i \coloneqq \bigvee_{j=1}^n (M_{i,j}\land (v_t)_j)$）。**$\mathrm{OMv}$ 猜想**断言：对任意常数 $\varepsilon > 0$，不存在以多项式预处理与总在线时间 $O(n^{3-\varepsilon})$ 解决 $\mathrm{OMv}$ 的算法（即便离线矩阵乘 $M[v_1\cdots v_n]$ 可在 $O(n^\omega)$ 内完成，在线依赖阻断了批量加速）。
> 2. **动态 $s$-$t$ 可达性下界**：假设 $\mathrm{OMv}$ 猜想成立，则不存在任何动态有向图数据结构同时实现多项式预处理、单次边插入/删除均摊时间 $O(n^{1-\varepsilon})$ 与两点可达性查询时间 $O(n^{1-\varepsilon})$（其中 $n$ 为顶点数）。

**证明.** 仅需证 (2) 的归约。反设存在预处理 $\operatorname{poly}(n)$、更新与查询均摊时间均为 $O(n^{1-\varepsilon})$ 的动态有向图可达性数据结构 $\mathcal{D}$。给定 $\mathrm{OMv}$ 实例矩阵 $M\in\{0,1\}^{n\times n}$，在预处理阶段构造 $2n+1$ 顶点的有向图 $G=(V,E)$：顶点集分为左部 $L=\{l_1,\dots,l_n\}$、右部 $R=\{r_1,\dots,r_n\}$ 与源点 $s$；在 $L$ 与 $R$ 之间连有向边 $l_j\to r_i$ 当且仅当 $M_{i,j}=1$（源点 $s$ 初始无出边），并用 $\mathcal{D}$ 预处理 $G$。

当第 $t$ 个在线向量 $v_t\in\{0,1\}^n$ 抵达时：

- 对全部 $j\in[n]$，按 $(v_t)_j=1$ 插入有向边 $s\to l_j$（共至多 $n$ 次插入）；
- 对全部 $i\in[n]$，调用 $\mathcal{D}$ 查询 $s$ 能否到达 $r_i$（共 $n$ 次查询）——显然 $s$ 经两步可达 $r_i$ 当且仅当存在 $j$ 使 $(v_t)_j=1$ 且 $M_{i,j}=1$，即精确等于 $(M v_t)_i$；
- 删去本轮插入的全部 $s$ 的出边（至多 $n$ 次删除），恢复原图以迎接 $v_{t+1}$。

全部 $n$ 轮共执行 $O(n^2)$ 次边更新与 $n^2$ 次可达性查询，总在线耗时 $O(n^2\cdot n^{1-\varepsilon})=O(n^{3-\varepsilon})$，与 $\mathrm{OMv}$ 猜想矛盾。 $\blacksquare$

另一方面，面对 $\mathsf{NP}$-困难问题，若关注除输入总规模 $n$ 之外的附加**结构参数** $k$（如解的大小或图的树宽），许多难题便展现出高效结构。

> [!NOTE] 定义 12.20（$\mathsf{FPT}$、多项式核与优美树分解）
> 1. 参数化问题 $L\subseteq\Sigma^*\times{\mathbb{N}}$ 称为**固定参数可解**（$\mathsf{FPT}$），若存在可计算函数 $f$、常数 $c$ 与算法在 $f(k)\cdot |x|^c$ 时间内判定 $(x,k)\in L$。
> 2. **核化**（kernelization）是多项式时间预处理算法，将 $(x,k)$ 映为等价实例 $(x',k')$ 使 $|x'|+k'\le g(k)$；当 $g(k)=\operatorname{poly}(k)$ 时称其为**多项式核**。
> 3. 无向图 $G=(V,E)$ 的一个**树分解**是二元组 $(T,\{X_t\}_{t\in V(T)})$，其中 $T$ 为树、每个袋 $X_t\subseteq V$，满足：(a) 顶点覆盖 $\bigcup_t X_t = V$；(b) 边覆盖：对每条边 $uv\in E$ 存在 $t$ 使 $\{u,v\}\subseteq X_t$；(c) 连通交集性：对每个 $v\in V$，诱导子图 $T[\{t : v\in X_t\}]$ 连通。分解的**宽度**为 $\max_t |X_t|-1$，所有树分解中的最小宽度称为 $G$ 的**树宽** $\mathrm{tw}(G)$。
> 4. 任一宽 $w$ 树分解均可在多项式时间内化为**优美树分解**（nice tree decomposition）：$T$ 为有根树且每个节点仅属四类之一——**叶节点**（$X_t=\emptyset$）、**引入节点**（单子 $c$，$X_t=X_c\cup\{v\}$）、**遗忘节点**（单子 $c$，$X_t=X_c\setminus\{v\}$）与**汇合节点**（双子 $c_1,c_2$，$X_t=X_{c_1}=X_{c_2}$），总节点数 $O(w|V|)$。

#### 例 12.21（$k$-顶点覆盖的 $2^k$ 分支树与 Buss $2k^2$ 多项式核）

给定无向图 $G=(V,E)$ 与预算 $k$，判定是否存在大小 $\le k$ 的顶点覆盖。

1. **有界搜索树（$\mathsf{FPT}$）**：任取未覆盖边 $uv\in E$，任何合法顶点覆盖必包含 $u$ 或 $v$，分两支分别删去 $u$ 或 $v$ 并将预算 $k\leftarrow k-1$。递归树深度 $\le k$、叶数 $\le 2^k$，总时间 $O(2^k(n+m))$。
2. **Buss 多项式核**：反复执行两条规约规则：(a) 若某顶点 $v$ 的度 $\deg(v) > k$，则不选 $v$ 就必须选入其全部超过 $k$ 个邻居，故 $v$ 必入选——删去 $v$ 并令 $k\leftarrow k-1$；(b) 删除全部孤立点。若 $k<0$ 立即否决。规约稳定后设 $k\ge0$；此时每个剩余顶点度至多为 $k$，故 $k$ 个顶点至多覆盖 $k^2$ 条边。若剩余边数 $|E'| > k^2$ 直接否决；否则所有非孤立点总数 $|V'|\le 2|E'|\le 2k^2$，立得 $O(k^2)$ 多项式核。

与 $k$-顶点覆盖落入 $\mathsf{FPT}$ 形成鲜明对照，另一些经典参数化问题（如 $k$-团与 $k$-支配集）虽对每个固定 $k$ 均可暴力在 $O(n^k)$ 多项式时间内解决，却似乎无法将指数中的 $k$ 从底数 $n$ 上剥离。刻画这类参数化不可解性的标准框架是 Downey–Fellows 的**$\mathsf{W}$-层级**（$\mathsf{W}$-hierarchy）。

> [!NOTE] 定义 12.22（$\mathsf{FPT}$ 归约、$\mathsf{XP}$ 类、电路纬数与 $\mathsf{W}$-层级）
> 1. **$\mathsf{FPT}$ 归约**（parameterized reduction）：称参数化问题 $A$ 可 $\mathsf{FPT}$ 归约至 $B$（记作 $A\le_{\mathsf{FPT}} B$），若存在可计算函数 $f, g$、常数 $c$ 与算法 $\mathcal{R}$，对任意 $(x,k)$ 在时间 $f(k)\cdot |x|^c$ 内输出 $(x', k')$，满足：(a) $(x,k)\in A\iff (x',k')\in B$；(b) 新参数仅受原参数控制：$k'\le g(k)$。显然若 $A\le_{\mathsf{FPT}} B$ 且 $B\in\mathsf{FPT}$，则 $A\in\mathsf{FPT}$。
> 2. **切片多项式类 $\mathsf{XP}$**：参数化问题 $L\in\mathsf{XP}$，若存在可计算函数 $f$ 与算法在 $O(|x|^{f(k)})$ 时间内判定 $(x,k)\in L$。
> 3. **电路纬数与 $\mathsf{W}[t]$ 类**：考察由输入变元（及非门）、扇入至多 $2$ 的*小门*与无界扇入的*大门*（$\land,\lor$）构成的布尔电路 $C$。从任意输入到输出门的所有有向路径中，所经大门个数的最大值称为 $C$ 的**纬数**（weft）。定义**加权电路可满足性问题** $\mathrm{WCS}[t,d]$：给定纬数至多 $t$、深度至多 $d$ 的电路 $C$ 与参数 $k$，判定是否存在 Hamming 重量恰为 $k$ 的输入赋值使 $C(x)=1$。对每个整数 $t\ge 1$，定义类 $\mathsf{W}[t]$ 为所有能 $\mathsf{FPT}$ 归约至某个常数深度 $d$ 的 $\mathrm{WCS}[t,d]$ 之参数化问题集合。由此形成参数化复杂度层级：
>
> $$
> \mathsf{FPT} \subseteq \mathsf{W}[1] \subseteq \mathsf{W}[2] \subseteq \cdots \subseteq \mathsf{W}[t] \subseteq \cdots \subseteq \mathsf{XP}.
> $$

$\mathsf{W}[1]$ 与 $\mathsf{W}[2]$ 在参数化复杂度中的地位恰如 $\mathsf{NP}$ 在经典复杂度中的地位，其两大最核心的代表完全问题分别是 $k$-团与 $k$-支配集。

> [!IMPORTANT] 定理 12.23（$k$-$\mathrm{CLIQUE}$ 的 $\mathsf{W}\lbrack 1\rbrack$-完全性与 $k$-$\mathrm{DOMINATING\text{-}SET}$ 的 $\mathsf{W}\lbrack 2\rbrack$-完全性）
> 以目标顶点子集大小 $k$ 为参数：
>
> 1. $k$-团问题（$k$-$\mathrm{CLIQUE}$）与 $k$-独立集问题（$k$-$\mathrm{IS}$）均为 $\mathsf{W}[1]$-完全问题；
> 2. $k$-支配集问题（$k$-$\mathrm{DOMINATING\text{-}SET}$：判定图 $G=(V,E)$ 是否存在大小至多 $k$ 的子集 $D\subseteq V$ 使每个 $v\in V\setminus D$ 均至少有一邻居在 $D$ 中）为 $\mathsf{W}[2]$-完全问题。

**证明.** **成员性**：(1) 对 $k$-$\mathrm{IS}$，给定图 $G=(V,E)$，为每个顶点设变元 $x_v$，构造深度 $2$、纬数 $1$ 的反单调 $2$-CNF 电路

$$
C_G(x) \coloneqq \bigwedge_{uv\in E} (\neg x_u \lor \neg x_v).
$$

该电路顶层仅有 $1$ 个无界扇入 $\bigwedge$ 大门，下层全部为扇入 $2$ 的小门，故属 $\mathrm{WCS}[1,2]$；其重量恰为 $k$ 的满足赋值与 $G$ 的 $k$-独立集一一对应。在补图 $\overline{G}$ 上即得 $k$-$\mathrm{CLIQUE}\in\mathsf{W}[1]$。

(2) 对 $k$-$\mathrm{DOMINATING\text{-}SET}$（设 $|V|\ge k$，否则平凡可解），记 $N[v]\coloneqq\{v\}\cup\{u : uv\in E\}$ 为闭邻域，构造深度 $2$、纬数 $2$ 的单调 CNF 电路

$$
C_{\mathrm{DS}}(x) \coloneqq \bigwedge_{v\in V}\Bigl(\bigvee_{u\in N[v]} x_u\Bigr).
$$

该电路含两层无界扇入门（$\bigwedge\circ\bigvee$），属 $\mathrm{WCS}[2,2]$；任意大小 $\le k$ 的支配集可任意增补顶点至大小恰为 $k$ 而不破坏支配性，故 $G$ 存在大小 $\le k$ 的支配集当且仅当 $C_{\mathrm{DS}}$ 存在重量恰为 $k$ 的满足赋值，因此 $k$-$\mathrm{DOMINATING\text{-}SET}\in\mathsf{W}[2]$。

**困难性**：(1) 固定深度 $d$，令 $b=2^d$。对 $\mathrm{WCS}[1,d]$，从输出向下展开小门，至多遇到 $b$ 个大门或输入。枚举使输出为真的这些端点的取值。要求大合取门为真或大析取门为假时，逐个约束其输入，反向要求则枚举一个见证输入。由于大门下方只有小门，各项约束至多涉及 $b$ 个变元，按真值表可写成宽度至多 $b$ 的 CNF。由此得到多项式个分支，原问题等价于至少一个分支有重量 $k$ 的满足赋值。

对每个分支，按递增顺序列出取真变元的编号 $1\le a_1<\dots<a_k\le n$，附加固定哨兵 $a_0=0,\ a_{k+1}=n+1$。对每个大小至多 $2b$ 的位置子集 $J\subseteq[k]$（含空集），建立一类顶点，枚举这些位置上的递增取值。若已知 $a_i=u$，就能认定 $x_u$ 为真，若已知相邻位置 $a_i<u<a_{i+1}$，就能认定 $x_u$ 为假。删去按此规则能证伪某个子句的顶点。不同类间恰在两份取值可合并成同一份递增的部分取值时连边。同一分支的各类各选一点成团，便由单位置类得到一致的完整序列，任何假子句都可用至多 $2b$ 个位置见证，与删点规则矛盾。反之，满足赋值在各类上的限制必组成团。将各分支的图作不交并，目标团大小为 $\sum_{j=0}^{\min(k,2b)}\binom{k}{j}$，仅依赖参数及固定的 $d$，每类至多 $n^{2b}$ 个顶点，故为 $\mathsf{FPT}$ 归约。取补图即得独立集的困难性。

(2) **$k$-$\mathrm{DOMINATING\text{-}SET}$ 的 $\mathsf{W}[2]$-困难性**：经纬数 $2$ 规范化，$\mathrm{WCS}[2,d]$ 可 $\mathsf{FPT}$ 归约至**$k$-击中集问题**（$k$-$\mathrm{HITTING\text{-}SET}$：给定全集 $U$ 与集族 $\mathcal{F}=\{S_1,\dots,S_m\}\subseteq 2^U$，判定是否存在大小为 $k$ 的子集 $H\subseteq U$ 使 $\forall j\in[m],\ H\cap S_j\neq\emptyset$，即单调 CNF 的权-$k$ 满足性）。由 $(U,\mathcal{F},k)$ 构造无向图 $G$：

- 取 $U$ 中全部元素为顶点，并在 $U$ 内部两两连边使 $U$ 构成完全团 $K_{|U|}$；
- 为每个集合 $S_j\in\mathcal{F}$ 建一个顶点 $s_j$，连边 $u s_j$ 当且仅当 $u\in S_j$（所有 $s_j$ 之间无边）；
- 额外增设两个互不相邻的辅助顶点 $z_1, z_2$，并将 $z_1, z_2$ 各自与 $U$ 中全部顶点相连。

检验等价性（空集合、$k=0$ 或 $k>|U|$ 的情形先直接判定，其余情形参数保持 $k'=k$）：若 $H\subseteq U$ 为大小 $k$ 的击中集，因 $H$ 非空且 $U$ 为团并连遍 $z_1,z_2$，$H$ 自动支配 $U\cup\{z_1,z_2\}$，又击中全部 $S_j$ 而支配全部 $s_j$，故 $H$ 是大小 $k$ 的支配集。反之，设 $D$ 是 $G$ 中大小至多 $k$ 的支配集。若 $D\cap U = \emptyset$，则为了支配无其他邻居的 $z_1,z_2$ 必有 $\{z_1,z_2\}\subseteq D$，此时将 $z_1,z_2$ 替换为 $U$ 中任意单个顶点 $u_0$，大小严格减小且仍支配 $U\cup\{z_1,z_2\}$；此后因已有 $D\cap U\neq\emptyset$，若 $D$ 中仍含 $z_1$ 或 $z_2$ 则直接删去，若仍含某集合顶点 $s_j$（不妨设 $S_j\neq\emptyset$，空集情形直接判否），将 $s_j$ 替换为任意 $u\in S_j\subseteq U$，因 $N[s_j]=\{s_j\}\cup S_j\subseteq N[u]$，支配范围不减。经有限步替换即得 $D'\subseteq U$（$|D'|\le k$）支配全部 $s_j$，再任意补足到 $k$ 个元素即为合法击中集。归约耗时多项式且 $k'=k$，证毕。 $\blacksquare$

若 $\mathsf{FPT}=\mathsf{W}[1]$，则可推出指数时间假设 $\mathsf{ETH}$ 失败（事实上在 $\mathsf{ETH}$ 下，$k$-$\mathrm{CLIQUE}$ 与 $k$-$\mathrm{DOMINATING\text{-}SET}$ 均不存在 $f(k)\cdot n^{o(k)}$ 时间算法），因此证明一个参数化问题是 $\mathsf{W}[1]$-或 $\mathsf{W}[2]$-困难的，构成了排除其存在 $\mathsf{FPT}$ 算法的标准证据。

在有界树宽图上，大量 $\mathsf{NP}$-困难图问题皆可沿优美树分解自底向上动态规划求解，下面给出最大独立集（$\mathrm{MIS}$）的完整转移与证明。

> [!IMPORTANT] 定理 12.24（树宽 $w$ 最大独立集的 $O(2^w w n)$ 动态规划）
> 给定 $n$ 顶点图 $G=(V,E)$ 及其宽度为 $w$ 的优美树分解 $(T,\{X_t\})$，可在 $O(2^w\cdot w\, n)$ 时间内精确求出 $G$ 的最大独立集大小。

**证明.** 对每个树节点 $t\in V(T)$，记 $V_t \coloneqq \bigcup_{s\text{ 在 }t\text{ 的子树中}} X_s$。对每个子集 $S\subseteq X_t$（每袋至多 $2^{w+1}$ 个状态），定义状态值

$$
\mathrm{dp}[t,S] \coloneqq \max\bigl\{|I| : I\subseteq V_t\text{ 是 }G[V_t]\text{ 的独立集且 }I\cap X_t = S\bigr\}
$$

（若 $S$ 在 $G[X_t]$ 中本身非独立集则置 $-\infty$）。按 $T$ 后序自底向上计算四类节点转移：

1. **叶节点**（$X_t=\emptyset$）：$\mathrm{dp}[t,\emptyset] \coloneqq 0$。
2. **引入节点**（$X_t = X_c\cup\{v\},\ v\notin X_c$）：由连通交集性与边覆盖性，$v$ 在 $V_c\setminus X_c$ 中*绝无邻居*（任何与 $v$ 相邻且已出现在子树 $c$ 中的顶点必与 $v$ 共袋，进而必仍在当前袋 $X_c$ 中）。于是对独立集 $S\subseteq X_t$，

$$
\mathrm{dp}[t,S] = \begin{cases}
      \mathrm{dp}[c, S], & v\notin S,\\
      \mathrm{dp}[c, S\setminus\{v\}] + 1, & v\in S.
    \end{cases}
$$
3. **遗忘节点**（$X_t = X_c\setminus\{v\},\ v\in X_c$）：此时 $V_t=V_c$，合法独立集 $I$ 在遗忘 $v$ 前要么不含 $v$ 要么含 $v$，故

$$
\mathrm{dp}[t,S] = \max\bigl(\mathrm{dp}[c,S],\ \mathrm{dp}[c, S\cup\{v\}]\bigr).
$$
4. **汇合节点**（$X_t = X_{c_1} = X_{c_2}$）：由连通交集性，$V_{c_1}\cap V_{c_2}=X_t$，且 $V_{c_1}\setminus X_t$ 与 $V_{c_2}\setminus X_t$ 之间*无任何跨边*。因此任一满足 $I\cap X_t=S$ 的独立集 $I\subseteq V_t$ 唯一分解为独立集 $I_1=I\cap V_{c_1}$ 与 $I_2=I\cap V_{c_2}$ 之并，且 $|I|=|I_1|+|I_2|-|S|$（$S$ 恰好被两分支各计一次），故

$$
\mathrm{dp}[t,S] = \mathrm{dp}[c_1,S] + \mathrm{dp}[c_2,S] - |S|. \tag{12.4}
$$

对子树高度归纳即证每步精确保持 $\mathrm{dp}[t,S]$ 语义；根节点 $r$（$X_r=\emptyset$）处 $\mathrm{dp}[r,\emptyset]$ 即为 $\alpha(G)$。优美树分解有 $O(wn)$ 个节点，每节点枚举至多 $2^{w+1}$ 个子集（引入节点可用位运算 $O(1)$ 检查独立性），总时间为 $O(2^w\cdot w\,n)$。 $\blacksquare$

> [!WARNING] 参数化归约与下界模型的两类隐蔽误区
> 1. **把经典 $\mathsf{NP}$-完全归约误用于参数化问题**：尽管图 $G$ 含大小 $k$ 的独立集当且仅当含大小 $n-k$ 的顶点覆盖，但该归约把参数 $k$ 变为 $n-k$（依赖总顶点数 $n$），因此不能由 $k$-$\mathrm{VC}\in\mathsf{FPT}$ 推出 $k$-$\mathrm{IS}\in\mathsf{FPT}$。事实上按目标大小参数化的 $k$-$\mathrm{IS}$ 与 $k$-$\mathrm{CLIQUE}$ 是 $\mathsf{W}[1]$-完全的（在 $\mathsf{ETH}$ 下不存在 $n^{o(k)}$ 算法）。
> 2. **混淆通信输出约定与秩下界数域**：如定理 12.13 所示，若双方均需输出，则 $D(\mathrm{DISJ}_n)=n+1$；若仅要求乙输出，则甲发 $n$ 位即止（下界降为 $n$），此时同一叶子的输出可随乙的本地输入而变化。同样，应用对数秩下界前必须确认矩阵秩所在数域（例 12.16(2)）。

## 12.4 算法实现：Python 切换引理化简、通信矩阵秩与树宽 $\mathsf{FPT}$ 动态规划

本节用 Python 与 NumPy（固定随机种子 `2026`）在同一脚本中完成本章三大下界与算法主题的实证检验：

1. **随机限制下 $3$-CNF 决策树化简实测**：构造一个 $12$ 变元 $20$ 子句的 $3$-CNF，分别在留存率 $p\in\{0.50, 0.30, 0.15\}$ 下抽样 $300$ 次随机限制，用带记忆化的精确极小决策树深度算法实测 $\mathbb{P}[\mathrm{DT}(f|_\rho)\ge 3]$ 与平均深度衰减。
2. **通信矩阵实秩与 $\mathbb{F}_2$-秩核验**：对 $n=4$（$16\times 16$）构造 $\mathrm{EQ}_4$、$\mathrm{DISJ}_4$ 与 Hadamard 内积相位阵 $H_4$，同时核验 $3\times 3$ 矩阵 $J_3-I_3$ 在 ${\mathbb{R}}$ 与 $\mathbb{F}_2$ 上的秩分裂（$3$ vs $2$）。
3. **优美树分解最大独立集 $\mathsf{FPT}$ 动态规划**：在一张 $10$ 顶点、树宽 $w=2$ 的双分支三角链图上，按含叶/引入/遗忘/汇合四类节点的优美树分解运行定理 12.24 的动态规划，并与全量 $2^{10}=1024$ 子集暴力枚举严格核对。

### Python 切换引理化简、通信矩阵秩与树宽最大独立集 DP

```python
import numpy as np

def simplify_cnf(clauses, assign):
    out = []
    for cl in clauses:
        new_cl = []
        sat = False
        for v, sign in cl:
            if v in assign:
                if assign[v] == sign:
                    sat = True
                    break
            else:
                new_cl.append((v, sign))
        if not sat:
            if not new_cl:
                return None  # 产生空子句: 恒假 0
            out.append(tuple(sorted(new_cl)))
    return tuple(sorted(set(out)))

def exact_dt_depth(clauses, memo):
    if clauses is None:
        return (0, 0)
    if len(clauses) == 0:
        return (0, 1)
    if clauses in memo:
        return memo[clauses]
    vs = sorted({v for cl in clauses for v, _ in cl})
    v0 = vs[0]
    d0, c0 = exact_dt_depth(
        simplify_cnf(clauses, {v0: 0}), memo
    )
    d1, c1 = exact_dt_depth(
        simplify_cnf(clauses, {v0: 1}), memo
    )
    if c0 is not None and c0 == c1:
        memo[clauses] = (0, c0)
        return (0, c0)
    best = 1 + max(d0, d1)
    for v in vs[1:]:
        if best == 1:
            break
        a, _ = exact_dt_depth(
            simplify_cnf(clauses, {v: 0}), memo
        )
        if 1 + a >= best:
            continue
        b, _ = exact_dt_depth(
            simplify_cnf(clauses, {v: 1}), memo
        )
        best = min(best, 1 + max(a, b))
    memo[clauses] = (best, None)
    return (best, None)

def rank_gf2(mat):
    a = (mat.copy() % 2).astype(np.int64)
    rows, cols = a.shape
    r = 0
    for c in range(cols):
        piv = next(
            (i for i in range(r, rows) if a[i, c]), None
        )
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        for i in range(rows):
            if i != r and a[i, c]:
                a[i] ^= a[r]
        r += 1
    return r

def nice_tw_mis(nodes, edges):
    adj = [set() for _ in range(10)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    def indep(sub):
        for i in range(len(sub)):
            for j in range(i + 1, len(sub)):
                if sub[j] in adj[sub[i]]:
                    return False
        return True

    def solve(tid):
        kind, bag, ch = nodes[tid]
        if kind == "leaf":
            return {(): 0}
        if kind == "intro":
            sub_dp = solve(ch[0])
            v = (set(bag) - set(nodes[ch[0]][1])).pop()
            dp = {}
            for mask in range(1 << len(bag)):
                s = tuple(bag[i] for i in range(len(bag))
                          if (mask >> i) & 1)
                if not indep(s):
                    continue
                if v in s:
                    prev = tuple(x for x in s if x != v)
                    dp[s] = sub_dp[prev] + 1
                else:
                    dp[s] = sub_dp[s]
            return dp
        if kind == "forget":
            sub_dp = solve(ch[0])
            v = (set(nodes[ch[0]][1]) - set(bag)).pop()
            dp = {}
            for s, val in sub_dp.items():
                proj = tuple(x for x in s if x != v)
                dp[proj] = max(dp.get(proj, -1), val)
            return dp
        dp1, dp2 = solve(ch[0]), solve(ch[1])
        return {s: dp1[s] + dp2[s] - len(s) for s in dp1}

    return solve(0)[()]

def main():
    rng = np.random.default_rng(2026)
    # 1. 随机限制下 3-CNF 决策树深度化简实测
    n_var = 12
    cnf = []
    for _ in range(20):
        vs = rng.choice(n_var, size=3, replace=False)
        signs = rng.integers(0, 2, size=3)
        cnf.append(tuple(sorted(
            (int(vs[i]), int(signs[i])) for i in range(3)
        )))
    cnf = tuple(sorted(set(cnf)))
    for p in (0.50, 0.30, 0.15):
        depths = []
        for _ in range(300):
            assign = {}
            for v in range(n_var):
                if rng.random() >= p:
                    assign[v] = int(rng.integers(0, 2))
            sub = simplify_cnf(cnf, assign)
            d, _ = exact_dt_depth(sub, {})
            depths.append(d)
        arr = np.array(depths)
        ge3 = float(np.mean(arr >= 3))
        print(
            f"p={p:.2f}: meanDT={arr.mean():.2f}, "
            f"P(>=3)={ge3:.3f}"
        )

    # 2. 通信矩阵实秩与 F2 秩核验
    m_eq = np.eye(16, dtype=int)
    m_disj = np.array([
        [1 if (x & y) == 0 else 0 for y in range(16)]
        for x in range(16)
    ])
    h4 = np.array([
        [(-1) ** ((x & y).bit_count()) for y in range(16)]
        for x in range(16)
    ])
    assert np.array_equal(h4 @ h4.T, 16 * m_eq)
    m_ji = np.ones((3, 3), dtype=int) - np.eye(3, dtype=int)
    rk_eq = (int(np.linalg.matrix_rank(m_eq)), rank_gf2(m_eq))
    rk_dj = (
        int(np.linalg.matrix_rank(m_disj)), rank_gf2(m_disj)
    )
    rk_ji = (int(np.linalg.matrix_rank(m_ji)), rank_gf2(m_ji))
    assert rk_eq == (16, 16) and rk_dj == (16, 16)
    assert rk_ji == (3, 2)
    print(f"Rank(R,F2): EQ4={rk_eq}, DISJ4={rk_dj}")
    print(f"Rank(R,F2): J3-I3={rk_ji}, H4*H4T=16*I")

    # 3. 10 顶点树宽 2 双分支图: 优美树分解 DP vs 暴力枚举
    edges = [
        (0,1),(0,2),(1,2),(1,3),(2,3),(2,4),(3,4),(3,5),(4,5),
        (4,6),(5,6),(5,7),(6,7),(6,8),(7,8),(7,9),(8,9),
    ]
    nodes = {
        0: ("forget", (), [1]), 1: ("forget", (4,), [2]),
        2: ("join", (4,5), [3, 13]),
        3: ("forget", (4,5), [4]), 4: ("intro", (3,4,5), [5]),
        5: ("forget", (3,4), [6]), 6: ("intro", (2,3,4), [7]),
        7: ("forget", (2,3), [8]), 8: ("intro", (1,2,3), [9]),
        9: ("forget", (1,2), [10]),
        10: ("intro", (0,1,2), [11]),
        11: ("intro", (0,1), [12]), 12: ("intro", (0,), [23]),
        23: ("leaf", (), []),
        13: ("forget", (4,5), [14]),
        14: ("intro", (4,5,6), [15]),
        15: ("forget", (5,6), [16]),
        16: ("intro", (5,6,7), [17]),
        17: ("forget", (6,7), [18]),
        18: ("intro", (6,7,8), [19]),
        19: ("forget", (7,8), [20]),
        20: ("intro", (7,8,9), [21]),
        21: ("intro", (8,9), [22]), 22: ("intro", (9,), [24]),
        24: ("leaf", (), []),
    }
    dp_ans = nice_tw_mis(nodes, edges)
    brute = 0
    for mask in range(1 << 10):
        if all(not (((mask >> u) & 1) and ((mask >> v) & 1))
               for u, v in edges):
            brute = max(brute, mask.bit_count())
    assert dp_ans == brute
    print(
        f"Nice TW-DP MIS (n=10, w=2): "
        f"dp={dp_ans}, brute={brute}"
    )

if __name__ == "__main__":
    main()
```

**实际运行输出与解读**：

```text
p=0.50: meanDT=2.95, P(>=3)=0.520
p=0.30: meanDT=1.00, P(>=3)=0.207
p=0.15: meanDT=0.29, P(>=3)=0.057
Rank(R,F2): EQ4=(16, 16), DISJ4=(16, 16)
Rank(R,F2): J3-I3=(3, 2), H4*H4T=16*I
Nice TW-DP MIS (n=10, w=2): dp=4, brute=4
```

随机限制实验清晰展示了切换引理的化简效应：当变元留存率 $p$ 从 $0.50$ 降至 $0.30$ 再到 $0.15$，该 $3$-CNF 经限制后的平均最小决策树深度从 $2.95$ 降至 $1.00$ 与 $0.29$，深度 $\ge 3$ 的尾部概率从 $0.520$ 降至 $0.057$；通信矩阵检验印证 $\mathrm{EQ}_4$ 与 $\mathrm{DISJ}_4$ 在 ${\mathbb{R}}$ 与 $\mathbb{F}_2$ 上皆满秩 $16$（下界 $4$ 位），而 $J_3-I_3$ 在 $\mathbb{F}_2$ 上降秩至 $2$；优美树分解动态规划精确整合叶、引入、遗忘与汇合四类转移，算得该 $10$ 顶点树宽 $2$ 图的最大独立集为 $4$，与全部 $1024$ 子集暴力核验完全吻合。

> [!NOTE] 多维视角与跨卷贯通：从线性代数、信息熵到现代密码与代数下界
> 本章揭示了“下界方法”与“算法构造”的深刻互偶：
>
> 1. **线性代数与编码论接口**：定理 12.14 将通信协议的组合剖分译为卷四第 1 章的秩-$1$ 矩阵分解；例 12.16(1) 的容错单向查表协议直接对接第 17 章的 Hamming 完美码（球装填纠错码）。
> 2. **布尔谱分析与代数电路接口**：第 5 章的布尔 Fourier 分析把 Hå{}stad 切换引理转化为 $\mathsf{AC}^0$ 函数的低阶谱集中性（LMN 定理）；第 13 章将把本章布尔电路拓展为有限域上的算术电路（$\mathsf{VP}$ 与 $\mathsf{VNP}$），直面行列式与积和式的分离。
> 3. **密码学与随机交互接口**：定理 12.8 说明下界障碍本身源于第 19、20 章的伪随机函数困难性；第 14 章的交互证明与局部核查（PCP）则通过公开随机性将不可压缩性转化为可高效检验的证明。

## 本章习题

1. **12.1** **[基础]**  显式构造一个属于 $\mathsf{P}/\mathsf{poly}$ 的*不可判定*一元语言，并解释为何 $\mathsf{P}/\mathsf{poly}$ 的非一致性使其与第 10 章的可判定语言类 $\mathsf{R}$ 互不包含。
2. **12.2** **[基础]**  证明归结规则 $\frac{C\lor x,\ D\lor\neg x}{C\lor D}$ 的可靠性（即任意满足两前提的真值赋值必满足结论）；并为 $\mathrm{PHP}_2^3$（$3$ 只鸽子放入 $2$ 个洞，变元 $p_{i,j}$）写出一条不超过 $10$ 步推导的显式归结反驳。
3. **12.3** **[进阶]**  在不借助矩阵秩的前提下，直接利用引理 12.12（单色矩形剖分）证明：当 $n\ge 1$ 且甲乙双方均需知晓输出时，$D(\mathrm{EQ}_n)\ge n+1$，并给出匹配上界的 $(n+1)$ 位协议；再说明若仅要求乙输出，下界为何降为 $n$。
4. **12.4** **[进阶]**  严格证明例 12.21 中 $k$-顶点覆盖的 Buss 规约构成有效多项式核（至多 $2k^2$ 顶点与 $k^2$ 条边，且保持是非等价）；并说明为何传统归约 $(G,k)\text{-IS}\mapsto (G,n-k)\text{-VC}$ 无法导出 $k$-独立集的 $\mathsf{FPT}$ 算法。
5. **12.5** **[挑战]**  证明任何精确计算 $n$ 元奇偶函数 $\mathrm{PARITY}_n$ 的 DNF 必包含至少 $2^{n-1}$ 个合取项，且其中每个可满足的合取项均须包含全部 $n$ 个变元；对偶地，任何精确计算 $\mathrm{PARITY}_n$ 的 CNF 必包含至少 $2^{n-1}$ 个析取子句，且每个非恒真的子句均须包含全部 $n$ 个变元，故化简去重后每条有效项的宽度恰为 $n$。再结合第 11 章与定理 12.3 探讨：若仅假设 $\mathrm{SAT}$ 存在多项式规模*判定*电路，搜索-判定自归约如何将其升级为见证输出电路？
6. **12.6** **[编程]**  编写自包含 Python（NumPy）程序完成两项实验：(1) 实现 $k$-顶点覆盖的 Buss 多项式核化与 $O(2^k)$ 有界搜索树，在一张 $12$ 顶点无向图上求最小顶点覆盖并与全量 $2^{12}$ 暴力枚举核验；(2) 实现定理 12.18 的 $\mathrm{3SAT}\to\mathrm{OV}$ 中间相遇归约，将一个 $6$ 变元 $3$-CNF 拆为两组各 $N=8$ 个向量，核验正交向量对集合与全部满足真值赋值严格一一对应。
