# 第 9 章 算法博弈论、机制设计与分布式共识导引

> [!TIP] 多主体博弈、机制设计与容错共识的三个层面
> 传统算法假设所有计算单元听从中央调度，但在互联网路由、在线拍卖与分布式账本中，每个参与者拥有私有目标甚至恶意动机。本章从三个递进层面刻画多主体交互的数学法则：
>
> 1. **自私均衡与效率损失**：考虑一条时耗等于流量 $x$ 的直路与一条恒耗时 $1$ 的旁路（总需求 $1$）。自私出行者全走直路构成均衡，总耗时为 $1$；而中央调度分流一半可降至 $3/4$。借助拓扑不动点、$(\lambda,\mu)$-平滑性与无悔学习，我们既能证明均衡存在性，也能以简洁代数不等式精确界定“无政府代价”。
> 2. **逆向博弈（机制设计）**：与其被动分析既有规则下的效率损失，不如主动设计分配与支付规则，使“如实申报私有估值”成为每个参与者的占优策略（DSIC）。VCG 机制通过外部性定价最大化社会福利，Myerson 理论则用虚拟估值给出收益最大化的精确解析解，Gale–Shapley 算法在无货币转移下实现稳定匹配。
> 3. **恶意节点与异步共识边界**：当部分参与者不仅自私而且任意作恶（拜占庭故障），或网络消息延迟毫无上界（完全异步）时，协作的底线在哪里？FLP 不可能性证明单次崩溃足以阻止异步确定性共识，而拜占庭裂脑论证则确定了容错阈值 $n\ge 3f+1$。

## 9.1 策略博弈、Nash 均衡、$\mathsf{PPAD}$ 与平滑性无悔框架

> [!NOTE] 定义 9.1（有限策略博弈、Nash 均衡、相关均衡与粗相关均衡）
> 一个有限 $n$ 人**策略式博弈**由参与者集 $[n]$、有限纯策略集 $A_1,\dots,A_n$（记 $A=\prod_{i=1}^n A_i$）与收益函数 $u_i:A\to{\mathbb{R}}$（或代价函数 $c_i:A\to{\mathbb{R}}_{\ge 0}$）构成。参与者 $i$ 的**混合策略**是 $A_i$ 上的概率分布 $x_i\in\Delta(A_i)$，收益按乘积分布线性延拓为 $u_i(x)\coloneqq\mathbb{E}_{a\sim\prod_j x_j}[u_i(a)]$。
>
> 1. 称乘积分布 $x=(x_1,\dots,x_n)$ 为**混合 Nash 均衡**，若对一切 $i\in[n]$ 及偏离行动 $a_i'\in A_i$ 均有 $u_i(x_i,x_{-i})\ge u_i(a_i',x_{-i})$。
> 2. 称联合分布 $\sigma\in\Delta(A)$ 为**相关均衡**（Aumann correlated equilibrium，CE），若由可信协调者按 $\sigma$ 抽取行动组合 $a=(a_1,\dots,a_n)$ 并仅向参与者 $i$ 私下建议 $a_i$ 时，任何参与者在看到建议 $a_i$ 后均无动机按任意条件偏离映射 $\delta_i:A_i\to A_i$ 改换行动，即对一切 $i\in[n]$ 与 $a_i,a_i'\in A_i$ 成立
>
> $$
> \sum_{a_{-i}\in A_{-i}} \sigma(a_i,a_{-i})\,u_i(a_i,a_{-i})
>     \ge \sum_{a_{-i}\in A_{-i}} \sigma(a_i,a_{-i})\,u_i(a_i',a_{-i}). \tag{9.1}
> $$
> 3. 称联合分布 $\sigma\in\Delta(A)$ 为**$\varepsilon$-粗相关均衡**（$\varepsilon$-CCE，$\varepsilon\ge 0$），若对一切 $i\in[n]$ 及*观测建议之前*的固定偏离行动 $a_i'\in A_i$ 均有
>
> $$
> \mathbb{E}_{a\sim\sigma}\bigl[u_i(a)\bigr]
>     \ge \mathbb{E}_{a\sim\sigma}\bigl[u_i(a_i', a_{-i})\bigr] - \varepsilon.
> $$
>
>   当 $\varepsilon=0$ 时称为**粗相关均衡**（CCE）。上述解概念满足包含链 $\mathrm{Pure\ NE}\subseteq\mathrm{Mixed\ NE}\subseteq\mathrm{CE}\subseteq\mathrm{CCE}$：在显式列出有理收益表时，式 (9.1) 关于 $\sigma$ 是一组多项式规模线性不等式，故相关均衡不仅总存在且可在多项式时间内借线性规划求得，无交换遗憾学习则给出近似解。

每个有限策略博弈都存在混合 Nash 均衡，其拓扑根基是组合奇偶性原理——Sperner 引理。

> [!IMPORTANT] 引理 9.2（二维 Sperner 引理与 Brouwer 不动点）
> 设大三角形 $T=v_1 v_2 v_3$ 被三角剖分为有限个小三角形（任意两小三角形或无交，或共一顶点，或共一整边）。对剖分的全部顶点赋予颜色 $c(v)\in\{1,2,3\}$，满足**Sperner 着色条件**：$c(v_j)=j$（$j=1,2,3$），且落在边 $v_j v_k$ 上的顶点仅取色 $j$ 或 $k$。则必存在奇数个（从而至少一个）三顶点异色的**全色小三角形**。

**证明.** 对三角剖分的对偶图作奇偶双计数：把每个小三角形视作节点，在大三角形外部添一个虚拟节点 $v_{\mathrm{out}}$；每当两相邻区域共有一条端点着 $\{1,2\}$ 两色的“门边”时，在对应两节点间连一条边。考察每个内部小三角形 $t$ 在该图中的度数 $\deg(t)$：

- 若 $t$ 是全色三角形（顶点色 $\{1,2,3\}$），它恰有 $1$ 条 $\{1,2\}$-门边，故 $\deg(t)=1$；
- 若 $t$ 顶点色含 $\{1,2\}$ 但不含 $3$（即两顶一色、一顶另一色），它恰有 $2$ 条 $\{1,2\}$-门边，故 $\deg(t)=2$；
- 若 $t$ 顶点色不含 $1$ 或不含 $2$，则 $\deg(t)=0$。

再考察虚拟外部节点 $v_{\mathrm{out}}$ 的度数，即大三角形边界上的 $\{1,2\}$-门边总数。在边界 $v_1 v_3$ 与 $v_2 v_3$ 上不含 $\{1,2\}$-边；在底边 $v_1 v_2$ 上，顶点序列起于色 $1$、终于色 $2$，每经过一条 $\{1,2\}$-边颜色恰在 $1$ 与 $2$ 间切换一次，因此底边上 $\{1,2\}$-门边数必为奇数，即 $\deg(v_{\mathrm{out}})$ 为奇数。由握手引理，全体节点的度数和为偶数，而奇度节点恰为 $v_{\mathrm{out}}$ 与全部全色小三角形，故全色小三角形的个数必为奇数。 $\blacksquare$

对维数 $d$ 归纳即得一般 $d$-维 Sperner 引理；令网格直径趋于 $0$ 并利用紧致性即推出卷五第 1、3、9、10 章（及卷一第 3 章）的 Brouwer 不动点定理：紧凸集 $K\subset{\mathbb{R}}^d$ 到自身的连续映射必有不动点。由此立证 Nash 均衡存在性。

> [!IMPORTANT] 定理 9.3（Nash 均衡存在性定理）
> 任意有限 $n$ 人策略博弈至少存在一个混合 Nash 均衡。

**证明.** 令 $K\coloneqq\prod_{i=1}^n \Delta(A_i)$，它是有限维欧氏空间中的非空紧凸集。对策略组合 $x\in K$、参与者 $i$ 及纯行动 $a\in A_i$，定义正向偏离增益 $g_{i,a}(x)\coloneqq\max\bigl(0,\ u_i(a,x_{-i})-u_i(x)\bigr)$，并构造映射 $F:K\to K$ 为

$$
F_i(x)_a \coloneqq \frac{x_{i,a} + g_{i,a}(x)}{1 + \sum_{b\in A_i} g_{i,b}(x)},
  \qquad a\in A_i.
$$

因 $g_{i,a}$ 关于 $x$ 连续且非负，分母恒 $\ge 1$，故 $F$ 连续且映 $K$ 入 $K$。由 Brouwer 不动点定理，存在 $x^*\in K$ 使 $F(x^*)=x^*$。固定任一参与者 $i$，记 $S_i\coloneqq\sum_{b\in A_i} g_{i,b}(x^*)\ge 0$。若 $S_i>0$，则由不动点方程 $x^*_{i,a}(1+S_i)=x^*_{i,a}+g_{i,a}(x^*)$ 得 $x^*_{i,a} S_i = g_{i,a}(x^*)$。于是对一切支集内行动 $a$（即 $x^*_{i,a}>0$）均有 $g_{i,a}(x^*)>0$，即 $u_i(a,x^*_{-i})>u_i(x^*)$。将其按分布 $x^*_i$ 加权平均立得 $u_i(x^*)=\sum_a x^*_{i,a} u_i(a,x^*_{-i}) > u_i(x^*)$，矛盾。因此必有 $S_i=0$，即对所有 $i,a$ 均有 $g_{i,a}(x^*)=0$，故 $x^*$ 为混合 Nash 均衡。 $\blacksquare$

> **注 9.4（从 Sperner 奇偶路到复杂度类 $\mathsf{PPAD}$）**：
引理 9.2 的证明天然揭示了搜索复杂度类 $\mathsf{PPAD}$（Polynomial Parity Arguments on Directed graphs）的本质：将每个小三角形的门边赋以定向，形成一个入度、出度皆不超过 $1$ 的指数级隐式有向图，已知一个起点（入度 $0$、出度 $1$），求另一端汇点或源点（End-of-the-Line 问题）。虽然解保证存在，但双人一般和博弈求精确（乃至多项式精度）混合 Nash 均衡已被证明是 $\mathsf{PPAD}$-完全问题，若能在多项式时间内求解，则整个 $\mathsf{PPAD}$ 类的问题都能在多项式时间内求解。

面对求精确 Nash 均衡的计算壁垒，现代算法博弈论转向两条更具操作性的路径：一是通过**无政府代价**（Price of Anarchy）评估均衡的全局效率下界，二是通过分布式**无悔学习**在线收敛至粗相关均衡。

> [!NOTE] 定义 9.5（$(\lambda,\mu)$-平滑博弈与无政府代价）
> 在代价最小化博弈中，设社会总代价为 $C(s)\coloneqq\sum_{i=1}^n c_i(s)$，记社会最优策略组合 $s^*\in\arg\min_{s\in A} C(s)$。博弈的**无政府代价**（PoA）定义为最坏均衡代价与社会最优代价之比。称该博弈为**$(\lambda,\mu)$-平滑的**（其中 $\lambda>0,\ \mu<1$），若对任意策略组合 $s, s'\in A$ 均成立
>
> $$
> \sum_{i=1}^{n} c_i(s'_i, s_{-i}) \le \lambda\,C(s') + \mu\,C(s). \tag{9.2}
> $$

> [!IMPORTANT] 定理 9.6（平滑性拓展定理与仿射路由 $4/3$ 界）
> 1. 若代价最小化博弈是 $(\lambda,\mu)$-平滑的，则对任意 $\varepsilon$-粗相关均衡 $\sigma\in\Delta(A)$ 均有
>
> $$
> \mathbb{E}_{s\sim\sigma}\bigl[C(s)\bigr]
>     \le \frac{\lambda}{1-\mu}\,C(s^*) + \frac{n\varepsilon}{1-\mu}. \tag{9.3}
> $$
>
>   特别地，任意纯 Nash 均衡、混合 Nash 均衡乃至精确 CCE 的无政府代价均不超过 $\frac{\lambda}{1-\mu}$。
> 2. 在非原子自私路由网络中，若每条边 $e$ 的延迟函数均为非负仿射函数 $\ell_e(x)=a_e x + b_e$（$a_e,b_e\ge 0$），则任意 Wardrop 均衡流 $x$ 与社会最优流 $y$ 满足 $C(x)\le \frac{4}{3} C(y)$，且该 $4/3$ 上界紧致。

**证明.** (1) 在 $\varepsilon$-CCE 定义中令每位参与者 $i$ 考虑固定偏离至社会最优分量 $s^*_i$，对 $i=1,\dots,n$ 求和并代入平滑条件 (9.2)（取 $s'=s^*$）：

$$
\begin{aligned}
\mathbb{E}_{s\sim\sigma}\bigl[C(s)\bigr]
  &= \sum_{i=1}^{n} \mathbb{E}_{s\sim\sigma}\bigl[c_i(s)\bigr]
   \le \sum_{i=1}^{n} \mathbb{E}_{s\sim\sigma}\bigl[c_i(s^*_i, s_{-i})\bigr] + n\varepsilon \\
  &\le \lambda\,C(s^*) + \mu\,\mathbb{E}_{s\sim\sigma}\bigl[C(s)\bigr] + n\varepsilon.
\end{aligned}
$$

将 $\mu\,\mathbb{E}[C(s)]$ 移至左侧并除以 $1-\mu>0$，即得 (9.3)。

(2) 在非原子路由中，每个无穷小出行者在 Wardrop 均衡流 $x$ 下均选用最短时耗路径，故冻结各边延迟为 $\ell_e(x_e)$ 时，将流量改为任意可行流 $y$ 不会降低加权总延迟，即变分不等式 $C(x)=\sum_e x_e\ell_e(x_e)\le \sum_e y_e\ell_e(x_e)$。对任意 $u,v\ge 0$，展开 $(v-u/2)^2\ge 0$ 得 $uv\le v^2+\tfrac14 u^2$；两边乘以 $a_e\ge 0$ 并加 $b_e v$（再用 $b_e u\ge 0$）得逐边平滑不等式（对应 $\lambda=1,\ \mu=1/4$）：

$$
y_e\ell_e(x_e)
  = a_e y_e x_e + b_e y_e
  \le a_e y_e^2 + b_e y_e + \frac{1}{4}\bigl(a_e x_e^2 + b_e x_e\bigr)
  = y_e\ell_e(y_e) + \frac{1}{4}\,x_e\ell_e(x_e).
$$

对所有边 $e$ 求和即得 $C(x)\le C(y)+\tfrac14 C(x)$，移项立得 $C(x)\le \frac{4}{3}C(y)$。章首两路网络（$\ell_1(x)=x, \ell_2(x)=1$）在均衡 $x=1$（代价 $1$）与最优 $y=1/2$（代价 $3/4$）处精确达到 $4/3$。 $\blacksquare$

#### 例 9.7（反例：Braess 悖论——修筑零耗时捷径反而加剧拥堵）

设总需求 $1$ 从起点 $s$ 流向终点 $t$，原路网由两条对称路径构成：上路径 $s\to u\to t$（边时耗依次为 $x, 1$）与下路径 $s\to v\to t$（边时耗依次为 $1, x$）。对称性决定唯一均衡为上下各分流 $1/2$，每位出行者耗时 $1/2+1=3/2$。现从 $u$ 向 $v$ 新建一条恒耗时 $0$ 的单向高架桥，新增路径 $s\to u\to v\to t$。此时若有任何正流量留在旧路 $s\to u\to t$ 或 $s\to v\to t$ 上，则两条可变边中至少有一条流量 $<1$，从而走新路耗时严格小于旧路。因此唯一新均衡是全部流量涌入 $s\to u\to v\to t$，每人耗时增至 $1+0+1=2$。新路网中旧的 $3/2$ 方案依然可行，自私均衡却令社会总耗时恰好恶化 $4/3$ 倍。

在原子拥塞博弈（例如有限名出行者各自携带单位整数流量选择一条路径，边 $e$ 负载为 $f_e$ 时延迟为 $\ell_e(f_e)$）中，尽管一般策略博弈未必存在纯 Nash 均衡，拥塞结构却拥有精确势函数，自动保证纯策略均衡存在。

> [!IMPORTANT] 命题 9.8（Rosenthal 势函数与原子拥塞博弈纯均衡存在性）
> 在有限原子拥塞博弈中，令策略组合 $s=(s_1,\dots,s_n)$ 下资源（边）$e\in E$ 的使用人数为 $f_e(s)\coloneqq|\{i\in[n] : e\in s_i\}|$。定义**Rosenthal 势函数**
>
> $$
> \Phi(s) \coloneqq \sum_{e\in E} \sum_{k=1}^{f_e(s)} \ell_e(k).
> $$
>
> 则对任意参与者 $i$ 将策略单方由 $s_i$ 改为 $s'_i$，势函数的变化精确等于该参与者的个人代价变化：$\Phi(s'_i,s_{-i})-\Phi(s)=c_i(s'_i,s_{-i})-c_i(s)$。因此 $\Phi$ 在有限策略空间 $A$ 上的全局极小点必为纯 Nash 均衡。

**证明.** 参与者 $i$ 从 $s_i$ 换为 $s'_i$ 后，仅对 $e\in s'_i\setminus s_i$ 负载由 $f_e(s)$ 增至 $f_e(s)+1$（势函数新增项 $\ell_e(f_e(s)+1)$），仅对 $e\in s_i\setminus s'_i$ 负载由 $f_e(s)$ 减至 $f_e(s)-1$（势函数减少项 $\ell_e(f_e(s))$），其余边负载不变。相减即得

$$
\Phi(s'_i,s_{-i}) - \Phi(s)
  = \sum_{e\in s'_i\setminus s_i}\ell_e\bigl(f_e(s)+1\bigr)
  - \sum_{e\in s_i\setminus s'_i}\ell_e\bigl(f_e(s)\bigr)
  = c_i(s'_i,s_{-i}) - c_i(s).
$$

因 $A$ 有限，$\Phi$ 必在某 $s^*$ 处取全局最小值；任何单方偏离都无法降低 $\Phi$，从而无法降低个人代价，$s^*$ 即为纯 Nash 均衡。 $\blacksquare$

与求解混合 Nash 均衡的 $\mathsf{PPAD}$ 困难形成鲜明对比，粗相关均衡可以通过简单的分布式在线学习快速逼近（其基于 Bregman 散度的镜像下降异路证法另见卷十第 12 章）。

> [!IMPORTANT] 定理 9.9（乘法权重无悔学习收敛至粗相关均衡）
> 在有限代价博弈的 $T$ 轮重复博弈中，设每轮代价归一化至 $[0,1]$。若参与者 $i$（纯策略数 $m_i=|A_i|\ge 2$；$m_i=1$ 时遗憾恒为 $0$）运行**乘法权重更新**（MWU）：初置 $w_a^{(1)}=1$，第 $t$ 轮采用混合策略 $p_{i,a}^{(t)}=w_a^{(t)}/\sum_b w_b^{(t)}$，观测各行动相对其余参与者当前混合策略的期望损失 $\ell_a^{(t)}\coloneqq c_i(a,p_{-i}^{(t)})=\mathbb{E}_{a_{-i}\sim\prod_{j\neq i}p_j^{(t)}}[c_i(a,a_{-i})]\in[0,1]$ 后按 $w_a^{(t+1)}=w_a^{(t)} e^{-\eta\ell_a^{(t)}}$ 更新（取 $\eta=\sqrt{2\ln m_i/T}$），则：
>
> 1. 参与者 $i$ 的外部遗憾满足
>
> $$
> R_i(T) \coloneqq \sum_{t=1}^{T}\langle p_i^{(t)},\ell^{(t)}\rangle
>               - \min_{a^*\in A_i}\sum_{t=1}^{T}\ell_{a^*}^{(t)}
>     \le \sqrt{2 T \ln m_i}.
> $$
> 2. 若全体参与者均运行无悔策略使 $R_i(T)/T\le \varepsilon$，则各轮乘积分布的时间平均——**经验联合分布** $\bar{\sigma}\coloneqq\frac{1}{T}\sum_{t=1}^T \prod_{i=1}^n p_i^{(t)}$——必为 $\varepsilon$-粗相关均衡。

**证明.** (1) 记势函数 $\Phi_t\coloneqq\sum_{a\in A_i} w_a^{(t)}$（$\Phi_1=m_i$）。对任意 $u\ge 0$ 有初等不等式 $e^{-u}\le 1-u+\tfrac12 u^2$（求导易验），且 $\ell_a^{(t)}\in[0,1]\implies (\ell_a^{(t)})^2\le 1$，故结合 $1+z\le e^z$ 得

$$
\begin{aligned}
\Phi_{t+1}
  &= \sum_{a\in A_i} w_a^{(t)} e^{-\eta\ell_a^{(t)}}
   \le \Phi_t \sum_{a\in A_i} p_{i,a}^{(t)}
       \Bigl(1 - \eta\ell_a^{(t)} + \frac{\eta^2}{2}\Bigr) \\
  &= \Phi_t\Bigl(1 - \eta\langle p_i^{(t)},\ell^{(t)}\rangle + \frac{\eta^2}{2}\Bigr)
   \le \Phi_t \exp\!\Bigl(-\eta\langle p_i^{(t)},\ell^{(t)}\rangle + \frac{\eta^2}{2}\Bigr).
\end{aligned}
$$

连乘 $t=1,\dots,T$，并与任意固定行动 $a^*\in A_i$ 的末轮权重作下界夹逼：

$$
\exp\!\Bigl(-\eta\sum_{t=1}^T \ell_{a^*}^{(t)}\Bigr)
  = w_{a^*}^{(T+1)} \le \Phi_{T+1}
  \le m_i \exp\!\Bigl(-\eta\sum_{t=1}^T\langle p_i^{(t)},\ell^{(t)}\rangle
      + \frac{\eta^2 T}{2}\Bigr).
$$

两边取对数并除以 $\eta>0$，得 $R_i(T)\le \frac{\ln m_i}{\eta} + \frac{\eta T}{2}$。代入 $\eta=\sqrt{2\ln m_i/T}$ 立得 $R_i(T)\le\sqrt{2T\ln m_i}$。

(2) 按经验联合分布 $\bar{\sigma}$ 抽取行动等价于先均匀随机抽一轮次 $t\in\{1,\dots,T\}$ 再按 $\prod_j p_j^{(t)}$ 独立采样。对任意固定偏离 $a'\in A_i$，

$$
\mathbb{E}_{a\sim\bar{\sigma}}\bigl[c_i(a)\bigr]
  - \mathbb{E}_{a\sim\bar{\sigma}}\bigl[c_i(a',a_{-i})\bigr]
  = \frac{1}{T}\sum_{t=1}^T \Bigl(\langle p_i^{(t)},\ell^{(t)}\rangle - \ell_{a'}^{(t)}\Bigr)
  \le \frac{R_i(T)}{T} \le \varepsilon,
$$

故 $\bar{\sigma}$ 为 $\varepsilon$-CCE。若博弈是 $(\lambda,\mu)$-平滑的，由 (9.3) 知，前 $T$ 轮的平均期望社会代价至多为 $\frac{\lambda}{1-\mu}C(s^*)+\frac{n\varepsilon}{1-\mu}$。在无悔学习下，可取 $\varepsilon$ 随 $T$ 增大而趋于零。 $\blacksquare$

策略式博弈假设参与者同时一次性行动、知晓全部收益矩阵且追求静态最优化。放宽这三项假设，便自然衍生出博弈论的三大延伸分支：动态序贯博弈、不完全信息博弈与演化博弈动力学。

> [!NOTE] 定义 9.10（扩展式博弈（SPE）、贝叶斯博弈与演化稳定策略）
> 1. **扩展式博弈与子博弈精炼均衡（SPE）**：用博弈树刻画多阶段序贯决策，并将行动者无法区分的决策节点归为同一**信息集**（information set）。若每个信息集都只含一个节点，则称博弈具有**完美信息**（perfect information）。若一个策略组合在*每一个子博弈*上都诱导出 Nash 均衡，则称其为**子博弈精炼均衡**（subgame perfect equilibrium，SPE）。这一要求排除了依赖不可置信威胁的 Nash 均衡。在有限完美信息博弈中，自叶向根的**逆向归纳法**（backward induction）总能构造出纯策略 SPE（Zermelo–Kuhn 定理）。
> 2. **贝叶斯博弈（Harsanyi 框架）**：当参与者拥有私有信息时，为每位参与者 $i$ 赋予**类型空间** $\Theta_i$ 及公共先验分布 $F\in\Delta(\prod_j\Theta_j)$，策略为从类型到行动的映射 $s_i:\Theta_i\to\Delta(A_i)$。称 $s=(s_1,\dots,s_n)$ 为**贝叶斯–Nash 均衡**（Bayes–Nash equilibrium，BNE），若对每个 $i$ 与每种类型 $\theta_i\in\Theta_i$，$s_i(\theta_i)$ 均最大化关于条件后验分布 $F(\theta_{-i}\mid\theta_i)$ 的条件期望收益 $\mathbb{E}_{\theta_{-i}\mid\theta_i}[u_i(s_i(\theta_i),s_{-i}(\theta_{-i});\theta_i,\theta_{-i})]$。
> 3. **演化稳定策略（ESS）与复制者动力学**：考虑由对称收益矩阵 $A\in{\mathbb{R}}^{m\times m}$ 刻画的大群体随机配对博弈，群体策略占比为 $x\in\Delta(m)$。称 $x^*\in\Delta(m)$ 为**演化稳定策略**（evolutionarily stable strategy，ESS），若：(i) $x^*$ 为对称 Nash 均衡，即对一切 $y\in\Delta(m)$ 有 $(x^*)^\top A x^* \ge y^\top A x^*$；(ii) 对一切使上式取等的突变策略 $y\neq x^*$，严格成立 $(x^*)^\top A y > y^\top A y$（保证小比例 $\varepsilon$ 的突变体入侵 $(1-\varepsilon)x^*+\varepsilon y$ 时，原住民适应度严格高于突变体）。连续时间群体占比演化遵循**复制者动力学**（replicator dynamics）：
>
> $$
> \dot{x}_i = x_i\bigl((Ax)_i - x^\top A x\bigr), \qquad i=1,\dots,m. \tag{9.4}
> $$

> [!IMPORTANT] 命题 9.11（内点 ESS 在复制者动力学下的全局渐近稳定性）
> 在复制者动力学 (9.4) 下，单纯形 $\Delta(m)$ 及其内部 $\mathrm{int}(\Delta(m))$ 均为正向不变集，每个对称 Nash 均衡皆为不动点；进一步，若 $x^*\in\mathrm{int}(\Delta(m))$ 是一个内点演化稳定策略，则从任意内部初值 $x(0)\in\mathrm{int}(\Delta(m))$ 出发的轨迹均收敛至 $x^*$。

**证明.** 求和 $\sum_i\dot{x}_i = x^\top Ax - (\sum_i x_i)x^\top Ax = 0$ 且 $x_i=0\Rightarrow\dot{x}_i=0$，故 $\Delta(m)$ 与 $\mathrm{int}(\Delta(m))$ 保持不变。设 $x^*\in\mathrm{int}(\Delta(m))$ 为内点 ESS：由对称 Nash 均衡无差异条件，所有纯策略对 $x^*$ 收益相同，故对任意 $x\in\Delta(m)$ 均有 $x^\top A x^*=(x^*)^\top A x^*$；代入 ESS 条件 (ii) 立得对一切 $x\neq x^*$ 严格成立 $(x^*)^\top A x > x^\top A x$。在 $\mathrm{int}(\Delta(m))$ 上取相对熵（KL 散度）作为 Lyapunov 函数 $V(x)\coloneqq\sum_{i=1}^m x_i^*\ln(x_i^*/x_i)\ge 0$（仅在 $x=x^*$ 处取零），沿 (9.4) 求时间导数：

$$
\frac{\mathrm{d}}{\mathrm{d} t} V\bigl(x(t)\bigr)
  = -\sum_{i=1}^{m} x_i^*\,\frac{\dot{x}_i}{x_i}
  = -\sum_{i=1}^{m} x_i^*\bigl((Ax)_i - x^\top Ax\bigr)
  = -\bigl((x^*)^\top A x - x^\top A x\bigr) < 0
$$

对全部 $x\in\mathrm{int}(\Delta(m))\setminus\{x^*\}$ 严格成立。因 $x^*$ 各坐标皆为正，趋近单纯形边界时 $V(x)\to+\infty$，故初值所在的次水平集是内部的紧集。由 Lyapunov 稳定性定理，$x^*$ 在 $\mathrm{int}(\Delta(m))$ 上全局渐近稳定。 $\blacksquare$

## 9.2 机制设计：DSIC、VCG 机制、Myerson 最优拍卖与稳定匹配

当每位参与者 $i\in[n]$ 持有私有估值函数 $v_i:\Omega\to{\mathbb{R}}$（$\Omega$ 为可行分配结果集），机制设计者须规定分配规则 $x$ 与支付规则 $p$，将报价向量 $b=(b_1,\dots,b_n)$ 映至结果 $x(b)\in\Omega$ 及各人支付 $p_i(b)\in{\mathbb{R}}$。在**准线性效用**假设下，参与者 $i$ 的净效用为 $u_i(b)=v_i(x(b))-p_i(b)$。称机制 $(x,p)$ 是**占优策略激励相容的**（DSIC），若对一切参与者 $i$、真实估值 $v_i$、虚假报价 $b_i$ 及他人任意报价 $b_{-i}$，诚实报价 $b_i=v_i$ 均为**弱占优策略**：

$$
v_i\bigl(x(v_i,b_{-i})\bigr) - p_i(v_i,b_{-i})
  \ge v_i\bigl(x(b_i,b_{-i})\bigr) - p_i(b_i,b_{-i}).
$$

> [!IMPORTANT] 定理 9.12（VCG 机制的激励相容性与个体理性）
> 在一般社会福利最大化问题中，定义**Vickrey–Clarke–Groves（VCG）机制**：
>
> $$
> \begin{aligned}
> x^*(b) &\in \arg\max_{\omega\in\Omega} \sum_{j=1}^{n} b_j(\omega), \\
>   p_i(b) &\coloneqq \max_{\omega\in\Omega}\sum_{j\neq i} b_j(\omega)
>             - \sum_{j\neq i} b_j\bigl(x^*(b)\bigr).
> \end{aligned}
> $$
>
> 则 VCG 机制满足：(1) DSIC（诚实报价弱占优）与社会福利最大化；(2) 若所有估值非负，则满足个体理性（诚实参与者净效用非负）与无正转移（$p_i(b)\ge 0$）。

**证明.** (1) 固定参与者 $i$ 的真实估值 $v_i$ 与他人任意报价 $b_{-i}$。记 $h_i(b_{-i})\coloneqq\max_{\omega\in\Omega}\sum_{j\neq i} b_j(\omega)$，它完全独立于 $b_i$。当参与者 $i$ 申报 $b_i$ 使机制选定结果 $\omega=x^*(b_i,b_{-i})$ 时，其净效用为

$$
u_i(b_i,b_{-i})
  = v_i(\omega) - p_i(b_i,b_{-i})
  = \Bigl(v_i(\omega) + \sum_{j\neq i} b_j(\omega)\Bigr) - h_i(b_{-i}).
$$

上式括号内恰是诚实报价 $b_i=v_i$ 时机制所要最大化的目标函数 $\sum_{j=1}^n b_j(\omega)$。因此申报 $b_i=v_i$ 使 $x^*(v_i,b_{-i})$ 恰好最大化 $u_i(\cdot,b_{-i})$，任何虚假报价都不可能提高 $i$ 的效用，故满足 DSIC。全员诚实报价时，$x^*(v)$ 自然最大化真实社会福利。

(2) 对 $p_i(b)$ 的两项由最大值定义立得 $p_i(b)=h_i(b_{-i})-\sum_{j\neq i}b_j(x^*(b))\ge 0$。诚实报价时，记 $\omega_{-i}^*\in\arg\max_{\omega}\sum_{j\neq i} b_j(\omega)$，因估值非负有 $v_i(\omega_{-i}^*)\ge 0$，结合 $x^*(v_i,b_{-i})$ 的最优性得

$$
u_i(v_i,b_{-i})
  = \Bigl(v_i(x^*) + \sum_{j\neq i} b_j(x^*)\Bigr) - \sum_{j\neq i} b_j(\omega_{-i}^*)
  \ge v_i(\omega_{-i}^*) \ge 0.
$$

（Clarke 枢轴定价 $p_i(b)$ 具有清晰经济学含义：参与者 $i$ 恰好支付其参与给其他所有参与者带来的社会福利外部性损失。） $\blacksquare$

VCG 机制最大化社会总福利，却未必最大化卖方收益（例如仅 $1$ 名买家时 VCG 永远免费送出物品）。在单参数环境中（每人私有估值是标量 $v_i\ge 0$，获得概率/份额为 $x_i(b)\in[0,1]$），Myerson 完整刻画了全体 DSIC 机制与卖方收益最优拍卖。

> [!IMPORTANT] 定理 9.13（Myerson 支付引理与虚拟估值最优拍卖定理）
> 在单参数环境中：
>
> 1. **Myerson 支付引理**：分配规则 $x$ 存在配套支付规则 $p$ 使 $(x,p)$ 成为 DSIC 机制，当且仅当对每位参与者 $i$ 与固定他人报价 $b_{-i}$，函数 $z\mapsto x_i(z,b_{-i})$ 单调不减。在零报价零支付规范 $p_i(0,b_{-i})=0$ 下，支付规则唯一确定为
>
> $$
> p_i(b_i,b_{-i})
>     = b_i\,x_i(b_i,b_{-i}) - \int_{0}^{b_i} x_i(z,b_{-i})\,\mathrm{d} z. \tag{9.5}
> $$
> 2. **虚拟福利等价与最优拍卖**：设各估值 $v_i$ 独立服从 $[0,\bar{v}_i]$ 上具有连续正密度 $f_i$ 与分布函数 $F_i$ 的分布，定义**虚拟估值**（virtual valuation）为
>
> $$
> \varphi_i(v) \coloneqq v - \frac{1 - F_i(v)}{f_i(v)}.
> $$
>
>   则任何规范化 DSIC 机制的期望总收益恒等于期望虚拟社会福利：
>
> $$
> \mathbb{E}_v\!\left[\sum_{i=1}^n p_i(v)\right]
>     = \mathbb{E}_v\!\left[\sum_{i=1}^n \varphi_i(v_i)\,x_i(v)\right]. \tag{9.6}
> $$
>
>   特别地，若分布**正则**，即每个 $\varphi_i$ 单调不减，则按逐点最大化 $\sum_i \varphi_i(v_i)x_i(v)$ 分配（平局按固定的分配优先序打破），配以 (1) 的支付即得规范化 DSIC 机制中收益最优的拍卖；当 $n$ 名买家独立同分布且正则时，由 $\varphi(0)=-1/f(0)<0<\bar{v}=\varphi(\bar{v})$ 与连续性知零点集 $\varphi^{-1}(\{0\})$ 为非空闭区间，任取其中一点作为**最优保留价** $r^*\in\varphi^{-1}(\{0\})$，例如取 $r^*=\inf\{v\in[0,\bar{v}]:\varphi(v)\ge 0\}$，附加保留价 $r^*$ 的二价密封拍卖即为单物品最优拍卖；当 $\varphi$ 严格递增时该保留价唯一。

**证明.** (1) 固定 $i$ 与 $b_{-i}$，简记 $x(z)\coloneqq x_i(z,b_{-i})$ 与 $p(z)\coloneqq p_i(z,b_{-i})$。若 $(x,p)$ 为 DSIC，则对任意 $0\le z<y$，真实估值为 $z$ 不愿虚报 $y$ 且真实估值为 $y$ 不愿虚报 $z$，写出两条激励相容不等式并整理得“支付差夹逼式”：

$$
z\bigl(x(y) - x(z)\bigr) \le p(y) - p(z) \le y\bigl(x(y) - x(z)\bigr). \tag{9.7}
$$

两端比较直接推出 $(y-z)(x(y)-x(z))\ge 0$，即 $x$ 必单调不减。将区间 $[0,b]$ 均匀分割为 $0=t_0<t_1<\dots<t_m=b$，对每段 $[t_{k-1},t_k]$ 应用 (9.7) 并求和：

$$
\sum_{k=1}^m t_{k-1}\bigl(x(t_k)-x(t_{k-1})\bigr)
  \le p(b) - p(0)
  \le \sum_{k=1}^m t_k\bigl(x(t_k)-x(t_{k-1})\bigr).
$$

当最大步长趋于 $0$ 时，单调有界函数 $x$ 的上下 Riemann–Stieltjes 和收敛至同一极限 $\int_0^b z\,\mathrm{d} x(z)$，分部积分即得唯一公式 $p(b)=b x(b)-\int_0^b x(z)\,\mathrm{d} z$（取 $p(0)=0$）。反之，给定任意单调不减的 $x$ 与由 (9.5) 定义的 $p$，对真实估值 $v$ 与任意报价 $b$ 有

$$
\begin{aligned}
  \bigl(v\,x(v) - p(v)\bigr) - \bigl(v\,x(b) - p(b)\bigr)
  &= -(v-b)x(b) + \int_b^v x(z)\,\mathrm{d} z \\
  &= \int_b^v \bigl(x(z) - x(b)\bigr)\,\mathrm{d} z \ge 0,
\end{aligned}
$$

（无论 $v\ge b$ 还是 $v<b$，被积函数与积分方向同号），故 $(x,p)$ 确为 DSIC。

(2) 固定 $v_{-i}$，对 (9.5) 关于 $v_i\sim F_i$ 求期望并由 Fubini 定理交换二重积分次序：

$$
\begin{aligned}
\mathbb{E}_{v_i}\bigl[p_i(v_i,v_{-i})\bigr]
  &= \int_0^{\bar{v}_i} v_i x_i(v) f_i(v_i)\,\mathrm{d} v_i
   - \int_0^{\bar{v}_i}\!\left(\int_0^{v_i} x_i(z,v_{-i})\,\mathrm{d} z\right) f_i(v_i)\,\mathrm{d} v_i \\
  &= \int_0^{\bar{v}_i} v_i x_i(v) f_i(v_i)\,\mathrm{d} v_i
   - \int_0^{\bar{v}_i} x_i(z,v_{-i})\bigl(1-F_i(z)\bigr)\,\mathrm{d} z \\
  &= \int_0^{\bar{v}_i} \Bigl(v_i - \frac{1-F_i(v_i)}{f_i(v_i)}\Bigr)
     x_i(v) f_i(v_i)\,\mathrm{d} v_i
   = \mathbb{E}_{v_i}\bigl[\varphi_i(v_i)\,x_i(v)\bigr].
\end{aligned}
$$

对 $v_{-i}$ 取期望并对 $i=1,\dots,n$ 求和即得 (9.6)。固定其他报价，将 $i$ 的报价从 $z$ 提高到 $y$。将新旧两项最优性不等式相加，得 $(\varphi_i(y)-\varphi_i(z))(x_i(y)-x_i(z))\ge0$。在正则条件下，若虚拟估值升高，分配量不会降低，若虚拟估值不变，固定的破平规则保证分配不变。故由 (1) 可用 DSIC 支付实现；特别地，当买家独立同分布时，$\varphi_i=\varphi$ 相同且在 $[0,\bar{v}]$ 上连续单调不减，由 $\varphi(0)<0<\varphi(\bar{v})$ 可任取零点 $r^*\in\varphi^{-1}(\{0\})$，此时将物品授予报价最高且不低于 $r^*$ 的买家总能逐点最大化非负虚拟估值 $\max(0,\max_j\varphi(v_j))$，支付式 (9.5) 给出跳变点 $\max\bigl(r^*,\max_{j\neq i} b_j\bigr)$，正是带保留价 $r^*$ 的二价拍卖。 $\blacksquare$

#### 例 9.14（VCG 组合拍卖外部性定价与 Myerson 保留价收益提升）

1. **双物品 VCG 组合拍卖**：拍卖两件互补物品 $\{A,B\}$。买家 $0$ 仅对套装 $AB$ 估值 $10$（单件估值为 $0$）；买家 $1$ 仅需 $A$（估值 $6$）；买家 $2$ 仅需 $B$（估值 $7$）。社会福利最大化将 $A$ 授买家 $1$、$B$ 授买家 $2$，总福利 $13>10$。按定理 9.12 计算 Clarke 支付：若买家 $1$ 缺席，最大福利由买家 $0$ 独得 $AB$ 达到 $10$，而实际分配中其余人仅得 $7$，故 $p_1=10-7=3$；同理 $p_2=10-6=4$、$p_0=0$。三人支付和为 $7$，买家 $1,2$ 诚实净效用均为 $3\ge 0$。
2. **均匀分布 Myerson 最优保留价**：设 $2$ 名买家对单件物品的估值独立同分布于 $U[0,1]$（$F(v)=v,\ f(v)=1$）。其虚拟估值 $\varphi(v)=2v-1$ 严格递增，零点给出最优保留价 $r^*=1/2$。若不设保留价（二价拍卖），期望收益为 $\mathbb{E}[\min(v_1,v_2)]=\frac{1}{3}\approx 0.3333$。引入保留价 $r^*=1/2$ 后：两估值皆 $<1/2$（概率 $1/4$）流拍；恰一人 $\ge 1/2$（概率 $1/2$）胜者付 $1/2$；二人皆 $\ge 1/2$（概率 $1/4$）胜者付 $\min(v_1,v_2)$（条件期望 $1/2+\frac{1}{3}\cdot\frac{1}{2}=2/3$）。总期望收益为

$$
\mathbb{E}[\mathrm{Rev}]
    = \frac{1}{2}\cdot\frac{1}{2} + \frac{1}{4}\cdot\frac{2}{3}
    = \frac{5}{12} \approx 0.4167,
$$

  仅凭允许 $1/4$ 概率流拍便将卖方收益精确提升 $25\%$。

在无货币转移的配对市场（如住院医师匹配、大学录取）中，激励相容与全局均衡的经典典范是稳定匹配。

> [!IMPORTANT] 定理 9.15（Gale–Shapley 稳定匹配定理）
> 设两个等大有限集 $M, W$（$|M|=|W|=n$）中每个主体对异性全体具有严格全序偏好。称完美匹配 $\mu$ **稳定**，若不存在**阻塞对** $(m,w)$ 使 $m$ 较 $\mu(m)$ 更偏好 $w$ 且 $w$ 较 $\mu(w)$ 更偏好 $m$。**延迟接受算法**（每轮任取未匹配的 $m\in M$ 向尚未拒绝过他的最优 $w\in W$ 提议，$w$ 仅暂留所有已收提议中最优者并拒绝其余）必在至多 $n^2$ 次提议内终止，输出一个对所有提议方 $M$ 同时最优的稳定完美匹配。

**证明.** **终止与完美性**：每个 $m\in M$ 向每个 $w\in W$ 至多提议一次，故至多 $n^2$ 步终止。一旦某 $w\in W$ 收到提议便始终保持暂配状态且伴侣偏好单调递增。若终止时存在未匹配的 $m\in M$，则 $m$ 必已向全部 $n$ 位 $w\in W$ 提议并遭拒，故所有 $n$ 位 $w\in W$ 均已与其余 $n-1$ 位提议者配对，由鸽笼原理矛盾。因此输出必为完美匹配。

**稳定性**：假设存在 $m\in M$ 与 $w\in W$ 满足 $m$ 较 $\mu(m)$ 更偏好 $w$。按提议次序，$m$ 在向 $\mu(m)$ 提议之前必然已向 $w$ 提议且最终被 $w$ 拒绝；这意味着被拒之时 $w$ 已持有比 $m$ 更优的伴侣，而 $w$ 的暂配对象只会越换越好，故最终伴侣 $\mu(w)$ 严格优于 $m$，$(m,w)$ 不是阻塞对。

**提议方最优性**：称 $w$ 是 $m$ 的**有效伴侣**，若存在至少一个稳定匹配将 $(m,w)$ 配对。反设算法中曾有提议者被其有效伴侣拒绝，取*首次*发生此类拒绝的时刻：$w$ 为暂留 $m'$ 而拒绝了其有效伴侣 $m$（即 $w$ 偏好 $m'$ 胜过 $m$）。设 $\mu^*$ 为包含 $(m,w)$ 的某个稳定匹配，记 $w'=\mu^*(m')$。因 $w'$ 是 $m'$ 的有效伴侣且此前尚无任何有效伴侣拒绝发生，故 $m'$ 必未曾被 $w'$ 拒绝，这意味着 $m'$ 先向 $w$ 提议，即 $m'$ 偏好 $w$ 胜过 $w'=\mu^*(m')$。于是 $(m',w)$ 构成 $\mu^*$ 的阻塞对，矛盾。故算法中无人被有效伴侣拒绝，每位 $m\in M$ 均获得其最优有效伴侣（相应地，每位接收方得到最差有效伴侣）。 $\blacksquare$

VCG 与 Myerson 机制高度依赖准线性货币转移；一旦取消货币转移，一般无限制偏好域上的防策略社会选择将面临与第 5 章 Arrow 定理相呼应的不可能性壁垒。与此同时，在资源切分与结盟合作场景下，拓扑组合与线性规划对偶分别提供了强有力的公平分配与收益分摊机制。

> [!IMPORTANT] 定理 9.16（Gibbard–Satterthwaite 定理与无嫉妒切蛋糕定理）
> 1. **Gibbard–Satterthwaite 不可能性定理**：设有限候选结果集满足 $|\Omega|\ge 3$，确定性社会选择函数 $f:\mathcal{L}(\Omega)^n\to\Omega$ 将 $n$ 名参与者的严格全序偏好组合映至单一获胜结果，满足满射性（$\Omega$ 中每个结果均可被选出）与**防策略性**（strategy-proof，即诚实申报真实偏好对所有参与者为弱占优策略）。则 $f$ 必为**独裁函数**：存在固定参与者 $k\in[n]$，使得 $f$ 恒输出 $k$ 最偏好的结果。
> 2. **无嫉妒公平切蛋糕定理（Stromquist–Su）**：将连续区间蛋糕 $[0,1]$ 经 $n-1$ 刀切为 $n$ 块相连切片，设 $n$ 名参与者的偏好满足连续性与**饥饿性**（永远严格偏好任意非空切片胜过零长空切片）。则必存在一种切分与分配，使得每位参与者均认为自己分得的切片不劣于其他任何一块（**无嫉妒分配**，envy-free division）。

**证明.** (1) 防策略性蕴含如下单调性。若 $a$ 已当选，逐人改变偏好，只要每人原先排在 $a$ 之下的结果仍在其下，$a$ 就继续当选。否则首次改选为 $b$ 的那个人，在新旧偏好之一下一定可借虚报获益。由满射性，把 $a$ 提至全体首位必使 $a$ 当选。因此若人人偏好 $b$ 胜过 $a$，则 $a$ 不能当选，否则把 $b,a$ 依次提到前两位会得到矛盾。

将任意一对 $a,b$ 按各人的原相对次序提至前两位，以当选者为社会偏好中较优的一方。由上段，当选者必在这两者中，且只取决于两者的相对次序。对任意三者作同样的提升，胜者必在三者中，再将它和任一对手提至前两位仍胜，故无三循环。这就给出满足全体一致与 IIA 的严格社会排序。由第 5 章定理 5.23，每个三元组上的排序均为独裁排序。共享一对选项的两个三元组必有同一位独裁者，否则令二人在这对选项上意见相反即得矛盾。逐一替换选项可连通任意两个三元组，故全体选项共有一位独裁者。原当选者与任意对手提到前两位后仍胜，因而恰是这位独裁者的首选。

(2) 以 $n=3$ 为例演示引理 9.2（Sperner 引理）的拓扑构造（一般 $n$ 维完全平行）。将切分长度组合 $(x_1,x_2,x_3)\in\Delta^2\coloneqq\{x\in{\mathbb{R}}_{\ge 0}^3 : x_1+x_2+x_3=1\}$ 对应标准二维单纯形：将 $\Delta^2$ 作任意细的对称三角剖分（如 Kuhn / 重心细化剖分），使得每个小三角形的三个顶点恰可分别指派给 $3$ 名互异参与者 $\{1,2,3\}$（称为**所有者标记**）。对剖分中的每个顶点 $v=(x_1,x_2,x_3)$，询问其所有者在该切分下最偏好的某块非空切片编号 $c(v)\in\{1,2,3\}$。由饥饿性，落在边 $x_j=0$ 上的顶点第 $j$ 块长度为 $0$，绝不会染颜色 $j$；这恰好满足标准的 Sperner 着色条件（大三角形顶点 $e_j$ 必染 $j$，且对边 $x_j=0$ 上仅出现其余两顶点之色）。直接应用引理 9.2，存在至少一个全色小三角形 $T_m$，其三个顶点分别由参与者 $1,2,3$ 持有，且分别最偏好互异的三块切片 $\{1,2,3\}$。令剖分网格直径 $\delta_m\to 0$，由单纯形 $\Delta^2$ 的紧致性，取收敛子列得极限切分点 $x^*\in\Delta^2$（同时子列中各参与者与所选切片编号的对应关系保持恒定）；由偏好连续性，在 $x^*$ 处每位参与者对所分配的切片均不劣于其余切片，即得无嫉妒切蛋糕方案。 $\blacksquare$

若参与者不仅竞争，还能组成联盟共同创造收益，便进入**合作博弈论**（cooperative game theory）的范畴，其两大基石是刻画联盟稳定性的“核”与刻画公平边际贡献的“Shapley 值”。

> [!NOTE] 定义 9.17（可转移效用合作博弈、核与平衡族）
> 一个 $n$ 人**可转移效用（TU）合作博弈**由参与者集 $N=[n]$ 与**特征函数** $v:2^N\to{\mathbb{R}}$（满足 $v(\emptyset)=0$）构成，$v(S)$ 表示联盟 $S$ 合作可得总收益。
>
> 1. 收益分配向量 $x\in{\mathbb{R}}^N$ 的全体稳定解构成博弈的**核**（core）：
>
> $$
> \mathrm{Core}(N,v) \coloneqq \bigl\{x\in{\mathbb{R}}^N : x(N)=v(N),\ \forall S\subseteq N,\ x(S)\ge v(S)\bigr\}, \tag{9.8}
> $$
>
>   其中 $x(S)\coloneqq\sum_{i\in S} x_i$（约束 $x(S)\ge v(S)$ 保证任何子联盟均无动机脱离大联盟单干）。
> 2. 称非负权函数 $\delta:2^N\setminus\{\emptyset\}\to{\mathbb{R}}_{\ge 0}$ 为**平衡权系统**，若对每个参与者 $i\in N$ 均满足 $\sum_{S\ni i}\delta_S = 1$。

> [!IMPORTANT] 定理 9.18（Bondareva–Shapley 核非空定理与 Shapley 值公理唯一性）
> 1. **Bondareva–Shapley 定理**：$\mathrm{Core}(N,v)\neq\emptyset$，当且仅当对一切平衡权系统 $\delta$ 均成立平衡不等式
>
> $$
> \sum_{\emptyset\neq S\subseteq N} \delta_S\,v(S) \le v(N).
> $$
> 2. **Shapley 值公理唯一性定理**：在全体 $n$ 人 TU 博弈空间上，存在唯一满足**效率性**（$\sum_{i=1}^n \phi_i(v)=v(N)$）、**对称性**（等价参与者获同值）、**哑元性**（若 $\forall S,\,v(S\cup\{i\})=v(S)$ 则 $\phi_i(v)=0$）与**可加性**（$\phi(v+w)=\phi(v)+\phi(w)$）的值映射 $\phi$，称为 **Shapley 值**（Shapley value），其显式公式为随机入盟次序下的平均边际贡献：
>
> $$
> \phi_i(v)
>     = \sum_{S\subseteq N\setminus\{i\}}
>       \frac{|S|!\,(n-|S|-1)!}{n!}\bigl(v(S\cup\{i\}) - v(S)\bigr). \tag{9.9}
> $$

**证明.** (1) 考察线性规划 $\text{(P)}\ \min_{x\in{\mathbb{R}}^N} x(N)$，约束条件为 $x(S)\ge v(S)$（$\forall \emptyset\neq S\subseteq N$）。显然 (P) 可行且目标值有下界（$\ge v(N)$），且 $\mathrm{Core}(N,v)\neq\emptyset$ 当且仅当 (P) 的最优值恰好等于 $v(N)$（因满足 $x(S)\ge v(S)$ 且 $x(N)\le v(N)$ 即迫使 $x(N)=v(N)$）。写出 (P) 的线性规划对偶（卷十第 11 章）：

$$
\text{(D)}\quad \max_{\delta\ge 0} \sum_{\emptyset\neq S\subseteq N} \delta_S v(S)
  \quad\text{s.t.}\quad
  \sum_{S\ni i} \delta_S = 1\quad (\forall i\in N).
$$

(D) 的可行域恰为全体平衡权系统；由 LP 强对偶性，$\min\text{(P)}\le v(N)\iff \max\text{(D)}\le v(N)$，定理获证。

(2) **存在性**：易直接验证公式 (9.9) 满足对称性、哑元性与可加性；由于随机排列 $\pi\in S_n$ 中依次入盟的边际贡献之望远镜和恒等于 $v(N)-v(\emptyset)=v(N)$，取期望立得效率性。
**唯一性**：对每个非空子集 $T\subseteq N$ 定义**一致博弈** $u_T(S)\coloneqq\mathbf{1}_{T\subseteq S}$。由第 1 章布尔格 $B_n$ 的 Möbius 反演，任意特征函数 $v$ 均可唯一展开为 $v=\sum_{\emptyset\neq T\subseteq N} c_T u_T$（其中 $c_T=\sum_{R\subseteq T}(-1)^{|T\setminus R|}v(R)$）。对单项博弈 $c_T u_T$：任意 $i\notin T$ 皆为哑元故 $\phi_i(c_T u_T)=0$；所有 $i\in T$ 彼此对称，结合效率性唯一迫使 $\phi_i(c_T u_T)=c_T/|T|$。再由可加性即唯一确定全体博弈上的 $\phi_i(v)=\sum_{T\ni i}\frac{c_T}{|T|}$。 $\blacksquare$

## 9.3 分布式共识：FLP 异步不可能性与 BFT $n\ge 3f+1$ 下界

在分布式系统中，节点间不仅缺乏全局时钟，还可能发生停机崩溃甚至拜占庭恶意篡改。

> [!NOTE] 定义 9.19（二值分布式共识问题）
> 设 $n\ge 2$ 个进程 $p_1,\dots,p_n$ 各持初始输入 $v_i\in\{0,1\}$，通过点对点消息通信，各自至多执行一次不可撤销的写决定操作 $d_i\in\{0,1\}$。一个**共识协议**须同时满足：
>
> 1. **一致性**（Safety）：任意两个正常进程若作出决定，必决定相同的值；
> 2. **有效性**（Validity）：若所有正常进程初始输入同为 $v\in\{0,1\}$，则每个正常进程的决定值必为 $v$；
> 3. **终止性**（Liveness）：在一切容许执行中，每个正常进程都在有限步内作出决定。

在**完全异步模型**下，消息传递延迟有限但无上界（可被调度器任意重排延迟），进程本地执行速度也无界，因此外部无法用超时区分“崩溃”与“慢节点”。这一看似温和的弱异步假设却导致了分布式计算最著名的不可能性定理。

> [!IMPORTANT] 定理 9.20（FLP 异步共识不可能性定理）
> 在完全异步消息传递模型中，不存在任何确定性共识协议，能够在容忍哪怕单个进程随时崩溃（$f=1$）的前提下同时满足一致性、有效性与终止性。

**证明.** 记系统全局**配置**（configuration）$C$ 为全部进程内部状态与在途消息池的快照，单步事件 $e=(p,m)$ 表示进程 $p$ 收到消息 $m$（或空消息 $\varnothing$）并按确定性转移函数更新状态与发出有限条新消息。称配置 $C$ 为**$v$-单价的**（$v\in\{0,1\}$），若从 $C$ 出发的所有可达决定配置均决定 $v$；称 $C$ 为**双价的**（bivalent），若从 $C$ 出发既可达决定 $0$ 的配置、也可达决定 $1$ 的配置。反设存在满足三性质的 $1$-容错确定性协议。

**第一步：存在双价初始配置**。依次构造初始输入配置 $I_0=(0,\dots,0), I_1=(1,0,\dots,0),\dots,I_n=(1,\dots,1)$，相邻两配置 $I_{k-1}$ 与 $I_k$ 仅在进程 $p_k$ 的输入上不同。由有效性，$I_0$ 为 $0$-单价、$I_n$ 为 $1$-单价。若所有 $I_j$ 皆单价，必存在 $k\in[n]$ 使 $I_{k-1}$ 为 $0$-单价而 $I_k$ 为 $1$-单价。此时令进程 $p_k$ 在时刻 $0$ 即崩溃静默；由 $1$-容错终止性，其余 $n-1$ 个进程从 $I_{k-1}$ 出发存在一段不含 $p_k$ 步骤的有限决定执行 $\tau$，必决定 $0$。因其余进程在 $I_{k-1}$ 与 $I_k$ 中的初始状态完全相同，$\tau$ 亦是 $I_k$ 的合法执行并决定 $0$，与 $I_k$ 为 $1$-单价矛盾。故必存在双价初始配置 $C_0$。

**第二步：双价保持引理**。断言：对任意双价配置 $C$ 与任意在 $C$ 中可执行的待投递事件 $e=(p,m)$，存在有限事件序列 $\sigma$（不含 $e$）使配置 $e(\sigma(C))$ 仍为双价。

反设不然：记 $\mathcal{S}$ 为从 $C$ 出发不执行 $e$ 可达的全部配置之集，记 $\mathcal{D}\coloneqq\{e(S) : S\in\mathcal{S}\}$。假设 $\mathcal{D}$ 中全部配置均为单价。首先，$\mathcal{D}$ 必同时包含 $0$-单价与 $1$-单价配置：因 $C$ 双价，存在执行 $\rho$ 到达某 $0$-单价配置 $E_0$；若 $\rho$ 含事件 $e$，则紧随 $e$ 之后的配置属 $\mathcal{D}$ 且必为 $0$-单价（若它双价或 $1$-单价则矛盾）；若 $\rho$ 不含 $e$，则 $E_0\in\mathcal{S}$ 且 $e(E_0)\in\mathcal{D}$ 为 $0$-单价。同理 $\mathcal{D}$ 含 $1$-单价配置。由 $\mathcal{S}$ 的步进连通性，必存在一步相邻配置 $S_0, S_1\in\mathcal{S}$（$S_1=e'(S_0)$，$e'=(p',m')\neq e$），使得不失一般性 $D_0\coloneqq e(S_0)$ 为 $0$-单价而 $D_1\coloneqq e(S_1)$ 为 $1$-单价。分两种情形导出矛盾：

- **情形一（$p'\neq p$）**：两个不同进程的事件互相独立且可交换，故 $D_1 = e(e'(S_0)) = e'(e(S_0)) = e'(D_0)$。于是 $1$-单价配置 $D_1$ 从 $0$-单价配置 $D_0$ 可达，矛盾。
- **情形二（$p'=p$）**：令进程 $p$ 在配置 $S_0$ 处崩溃停机。由 $1$-容错终止性，存在一段完全不含进程 $p$ 步骤的有限执行 $\tau$ 从 $S_0$ 到达某个已作出决定 $v\in\{0,1\}$ 的配置 $A=\tau(S_0)$。因为 $\tau$ 与进程 $p$ 的所有事件完全互不干扰而可交换，故 $\tau$ 在 $D_0=e(S_0)$ 与 $D_1=e(e'(S_0))$ 上皆可执行，分别抵达配置 $\tau(D_0)=e(A)$ 与 $\tau(D_1)=e(e'(A))$。前者自 $0$-单价 $D_0$ 可达故决定 $0$，后者自 $1$-单价 $D_1$ 可达故决定 $1$，但二者均延伸自已决定 $v$ 的配置 $A$，迫使 $0=v=1$，矛盾。

**第三步：构造永不终止的公平执行**。从双价初始配置 $C_0$ 出发，按固定顺序循环选取进程。每轮令 $e$ 为给当前进程投递其最早的一条待收消息的事件（若无消息则取空消息），调用第二步执行有限步 $\sigma$ 后投递 $e$，使新配置仍保持双价。由此构造的无穷执行中零个进程崩溃、每条在途消息都在有限步内送达，是完全合法的公平容许执行，但系统永久停留在双价态，永远无法作出决定，与终止性矛盾。 $\blacksquare$

面对 FLP 壁垒，现实分布式协议通过引入随机化（Ben-Or 等概率终止协议）或部分同步假设（存在未知全局稳定时间 GST 后消息有界送达，如 Raft、PBFT 与 HotStuff）绕开不可能性。然而一旦允许至多 $f$ 个节点呈现任意恶意行为（**拜占庭故障**），即便在部分同步模型下仍存在严格的节点数阈值。

> [!IMPORTANT] 定理 9.21（拜占庭容错共识的 $n\ge 3f+1$ 下界与法定人数交集）
> 在部分同步（或异步）网络中容忍至多 $f\ge 1$ 个拜占庭故障节点的共识协议：
>
> 1. **裂脑下界**：当总节点数 $n\le 3f$ 时，不存在任何协议同时满足一致性、有效性与终止性。
> 2. **法定人数充分条件**：当 $n=3f+1$ 时，取证书法定人数（quorum）大小为 $q=2f+1$，既保证 $f$ 个恶意节点静默时其余 $n-f=2f+1$ 个诚实节点在人数上足以组成证书，又保证任意两个法定人数 $Q_1,Q_2$ 的交集 $|Q_1\cap Q_2|\ge f+1$ 中至少含 $1$ 个诚实节点，因而只要诚实节点同轮不重复签署冲突提议，同轮就不能形成冲突证书。

**证明.** (1) 反设存在 $n\le 3f$ 的正确协议。将全体节点划分为三个无交子集 $A,B,C$，使 $A,B$ 非空且 $|A|,|B|,|C|\le f$（对 $2\le n\le 3f$ 恒可行：当 $n\ge 3$ 时三者皆非空，当 $n=2$ 时取 $A=\{p_1\}, B=\{p_2\}, C=\emptyset$）。构造三个场景：

- **场景 $\mathcal{E}_0$**：$A\cup C$ 诚实且输入全为 $0$，$B$ 全部静默崩溃（$|B|\le f$）。由有效性（或结合 $B$ 初始亦为 $0$ 的不可区分性）与终止性，$A$ 在有限时间内决定 $0$。
- **场景 $\mathcal{E}_1$**：$B\cup C$ 诚实且输入全为 $1$，$A$ 全部静默崩溃（$|A|\le f$）。对称地，$B$ 在有限时间内决定 $1$。
- **场景 $\mathcal{E}_{\mathrm{split}}$（裂脑攻击）**：$A$ 诚实输入 $0$，$B$ 诚实输入 $1$，$C$ 为拜占庭恶意集合（$|C|\le f$）。网络延迟 $A$ 与 $B$ 之间的全部消息，同时 $C$ 对 $A$ 完整模拟 $\mathcal{E}_0$ 中的诚实行为，对 $B$ 完整模拟 $\mathcal{E}_1$ 中的诚实行为。在 $A$ 与 $B$ 间的消息抵达之前，$A$ 的本地视图与 $\mathcal{E}_0$ 无法区分，必决定 $0$；$B$ 的本地视图与 $\mathcal{E}_1$ 无法区分，必决定 $1$。两个诚实组作出矛盾决定，破坏一致性。

(2) 当 $n=3f+1$ 且 $q=2f+1$ 时，至多 $f$ 个节点有故障，故诚实节点数至少为 $n-f=2f+1=q$，足以组成法定人数。同时，对任意两个大小均为 $2f+1$ 的子集 $Q_1,Q_2\subseteq [n]$，容斥不等式给出

$$
|Q_1\cap Q_2| = |Q_1| + |Q_2| - |Q_1\cup Q_2|
  \ge 2(2f+1) - (3f+1) = f+1.
$$

由于拜占庭节点至多 $f$ 个，交集 $Q_1\cap Q_2$ 中必至少包含 $1$ 个诚实节点；只要诚实节点遵守“同一轮次（视图）绝不对两个冲突提议签名”的局部约束，同轮内绝不可能同时形成两份冲突的 $q$-签名证书（跨轮次一致性则由 PBFT/HotStuff 的锁定时序规则进一步保障）。 $\blacksquare$

#### 例 9.22（四节点容错 $f=1$ 与三节点裂脑的鲜明对比）

设 $f=1$（允许 $1$ 个节点任意作恶）。当 $n=3$（节点 $\{A,B,C\}$）时，每个法定人数至多取 $q=2$（否则 $1$ 节点离线即停摆）；若恶意节点 $C$ 同时向 $A$ 签名确认值 $0$、向 $B$ 签名确认值 $1$，并阻断 $A,B$ 间通信，则 $\{A,C\}$ 与 $\{B,C\}$ 各自形成合法 $2$-证书，交集仅含恶意节点 $C$，系统发生不可逆裂脑。一旦扩充至 $n=4$（$3f+1=4$）并取 $q=3$（$2f+1=3$）：任意 $1$ 节点停机时其余 $3$ 个诚实节点仍可出块；任意两个 $3$-证书的交集至少含 $3+3-4=2$ 个节点，其中至少 $1$ 个必为诚实节点，同轮内不可能同时签出两个矛盾证书。

### 差分隐私：抗推断的定量隐私边界

分布式多方数据发布与聚合不仅面临节点故障，还面临对手通过聚合查询反推单条个体记录的隐私威胁。**差分隐私**（differential privacy，DP）以严谨的概率不可区分性定义，为统计查询的隐私保护与精度极限建立了精确的数学框架。

> [!NOTE] 定义 9.23（$(\varepsilon,\delta)$-差分隐私与全局敏感度）
> 设数据库空间为 $\mathcal{X}^n$，称两个数据库 $D,D'\in\mathcal{X}^n$ **相邻**（记作 $D\sim D'$），若它们至多在一条个体记录上不同（Hamming 距离 $\le 1$）。
>
> 1. 给定隐私预算 $\varepsilon\ge 0$ 与失效率 $\delta\in[0,1)$，称随机化算法 $\mathcal{M}:\mathcal{X}^n\to\mathcal{R}$ 满足**$(\varepsilon,\delta)$-差分隐私**，若对任意相邻数据库 $D\sim D'$ 及任意可测输出事件 $S\subseteq\mathcal{R}$ 均成立
>
> $$
> \mathbb{P}\bigl[\mathcal{M}(D)\in S\bigr]
>     \le e^\varepsilon\,\mathbb{P}\bigl[\mathcal{M}(D')\in S\bigr] + \delta. \tag{9.10}
> $$
>
>   当 $\delta=0$ 时称为**纯 $\varepsilon$-差分隐私**。
> 2. 对确定性查询函数 $f:\mathcal{X}^n\to{\mathbb{R}}^d$，定义其**$\ell_p$-全局敏感度**（$p\in\{1,2\}$）为 $\Delta_p f \coloneqq \max_{D\sim D'}\|f(D)-f(D')\|_p$。

> [!IMPORTANT] 定理 9.24（Laplace 与高斯机制、后处理不变性与组合定理）
> 1. **Laplace 机制（纯 $\varepsilon$-DP）**：对 $\varepsilon>0$ 与查询 $f:\mathcal{X}^n\to{\mathbb{R}}^d$（若 $\Delta_1 f=0$ 则直接无噪输出 $f(D)$），当 $\Delta_1 f>0$ 时输出 $\mathcal{M}_{\mathrm{Lap}}(D)\coloneqq f(D)+(\eta_1,\dots,\eta_d)$，其中 $\eta_j\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Lap}(b)$（密度 $\frac{1}{2b}e^{-|z|/b}$）且尺度 $b\coloneqq \Delta_1 f/\varepsilon$。则 $\mathcal{M}_{\mathrm{Lap}}$ 满足 $(\varepsilon,0)$-差分隐私。
> 2. **高斯机制（近似 $(\varepsilon,\delta)$-DP）**：对 $\varepsilon,\delta\in(0,1)$，输出 $\mathcal{M}_{\mathrm{G}}(D)\coloneqq f(D)+\mathcal{N}(0,\sigma^2 I_d)$，其中 $\sigma\ge \frac{\Delta_2 f}{\varepsilon}\sqrt{2\ln(1.25/\delta)}$，则 $\mathcal{M}_{\mathrm{G}}$ 满足 $(\varepsilon,\delta)$-差分隐私（高维下 $\Delta_2 f$ 较 $\Delta_1 f$ 可节省 $\sqrt{d}$ 因子）。
> 3. **后处理不变性**：若 $\mathcal{M}$ 满足 $(\varepsilon,\delta)$-DP，则对任意不依赖原始数据的（可随机化）后处理映射 $g$，复合算法 $g\circ\mathcal{M}$ 依然满足 $(\varepsilon,\delta)$-DP。
> 4. **基础组合与高级组合**：自适应顺序执行 $k$ 个机制，若对每个固定的先前输出，第 $j$ 个机制均满足 $(\varepsilon_j,\delta_j)$-DP，整体输出满足 $(\sum_{j=1}^k\varepsilon_j,\ \sum_{j=1}^k\delta_j)$-DP（基础组合）。进一步，若全部 $k$ 个机制均为 $(\varepsilon,\delta)$-DP，则对任意额外容差 $\delta'\in(0,1)$，联合机制满足 $(\varepsilon_{\mathrm{tot}},\ k\delta+\delta')$-DP，其中
>
> $$
> \varepsilon_{\mathrm{tot}}
>     = \varepsilon\sqrt{2k\ln(1/\delta')} + k\varepsilon(e^\varepsilon - 1)
>     = O\!\bigl(\varepsilon\sqrt{k\ln(1/\delta')}\bigr) \quad (\varepsilon\ll 1/\sqrt{k}). \tag{9.11}
> $$

**证明.** 仅证 (1)、(3) 及 (2)、(4) 的核心步骤。(1) $\Delta_1 f=0$ 时 $f$ 为常值查询结论平凡；当 $\Delta_1 f>0$ 时，对任意相邻 $D\sim D'$ 与任意 $z\in{\mathbb{R}}^d$，由三角不等式 $\|z-f(D')\|_1-\|z-f(D)\|_1\le \|f(D)-f(D')\|_1\le\Delta_1 f$，密度比满足

$$
\frac{p_{\mathcal{M}_{\mathrm{Lap}}(D)}(z)}{p_{\mathcal{M}_{\mathrm{Lap}}(D')}(z)}
  = \exp\!\left(\frac{\|z-f(D')\|_1 - \|z-f(D)\|_1}{b}\right)
  \le \exp\!\left(\frac{\Delta_1 f}{b}\right) = e^\varepsilon,
$$

在任意可测集 $S$ 上积分立得 (9.10)（$\delta=0$）。

(2) 对高斯机制，沿向量 $v=f(D)-f(D')$ 旋转坐标系，隐私损失随机变量 $L(z)\coloneqq\ln\frac{p_D(z)}{p_{D'}(z)}$ 服从 $\mathcal{N}(\frac{\|v\|_2^2}{2\sigma^2},\frac{\|v\|_2^2}{\sigma^2})$，利用标准高斯尾界保证 $\mathbb{P}[L>\varepsilon]\le\delta$ 即可。

(3) 对确定性 $g$，直接对原像 $g^{-1}(S)$ 应用 (9.10)；随机化 $g$ 视为确定性映射的凸组合，线性叠加不等式即得。

(4) 记相邻数据库在给定历史下第 $j$ 步的条件密度为 $p_j,q_j$（相对于两分布之和），隐私损失为 $L_j\coloneqq\ln(p_j(y_j)/q_j(y_j))$：在纯 $\varepsilon$-DP 情形下 $|L_j|\le\varepsilon$ 且由 $D_{\mathrm{KL}}(p_j\|q_j)\le\int (p_j-q_j)\ln(p_j/q_j)\le\varepsilon(e^\varepsilon-1)$ 有 $\mathbb{E}[L_j\mid y_{<j}]\le \varepsilon(e^\varepsilon-1)$；于是 $\sum_{j=1}^k(L_j-\mathbb{E}[L_j\mid y_{<j}])$ 构成条件取值区间长度不超过 $2\varepsilon$ 的鞅差之和，应用 Azuma–Hoeffding 集中不等式（卷七第 4 章）立得 (9.11)。若各步参数不同，直接累加 $L_j\le\varepsilon_j$ 就得到纯隐私的基础组合。

一般情形下，固定某步及历史，简记两密度为 $p,q$，令 $a=e^{\varepsilon_j}$。由双向隐私不等式，$\min(p,aq)$ 与 $\min(q,ap)$ 的积分都至少为 $1-\delta_j$，且二者互不超过对方的 $a$ 倍。将积分较大的一方与另一方的 $1/a$ 倍作凸组合，使两积分相等，再同比缩至 $1-\delta_j$。由此两原分布各含权重 $1-\delta_j$ 的一个分量，两个分量满足纯隐私的似然比界。沿各步展开，两联合分布各有权重 $\prod_j(1-\delta_j)$ 的分量适用上述纯隐私论证，其余质量至多 $\sum_j\delta_j$，计入失效率即得两种组合界。 $\blacksquare$

> **注 9.25（Rényi 差分隐私（RDP）与重构下界直觉）**：
在迭代优化与随机梯度下降（如 DP-SGD）中追踪数千轮高斯机制的累积隐私损失时，直接使用 (9.11) 仍有常数松弛。引入阶为 $\alpha>1$ 的 Rényi 散度 $D_\alpha(P\|Q)\coloneqq\frac{1}{\alpha-1}\ln\mathbb{E}_{y\sim Q}[(P(y)/Q(y))^\alpha]$，称机制满足 **$(\alpha,\gamma)$-Rényi 差分隐私（RDP）**，若一切 $D\sim D'$ 均有 $D_\alpha(\mathcal{M}(D)\|\mathcal{M}(D'))\le\gamma$。RDP 在自适应组合下可取上界 $\gamma_{\mathrm{tot}}=\sum_j\gamma_j$，高斯机制具有简洁解析值 $\gamma=\frac{\alpha(\Delta_2 f)^2}{2\sigma^2}$，且任何 $(\alpha,\gamma)$-RDP 机制自动满足 $\bigl(\gamma+\frac{\ln(1/\delta)}{\alpha-1},\,\delta\bigr)$-DP。组合界给出的是隐私保证的上界。特定查询族的精度下界需另行证明，例如 Dinur–Nissim 的重构下界针对子集和查询，不能据此断言每一种重复查询都需要同样大的噪声。

> [!WARNING] 均衡概念与分布式安全性的两类经典混淆
> 1. **将粗相关均衡（CCE）误当作相关均衡或边缘乘积均衡**：CCE 仅要求参与者在*看到随机建议之前*不愿换为固定行动；在习题 9.3 的剪刀石头布联合分布中，一旦允许看到建议后再按条件改换行动，双方皆可严格获利，而边缘分布的独立乘积恰为混合 Nash 均衡，双方期望收益仍为零。
> 2. **仅凭同轮法定人数交集即误以为解决跨轮 BFT 共识**：定理 9.21(2) 的 $|Q_1\cap Q_2|\ge f+1$ 仅保证同一视图内不出现冲突证书；若视图超时切换时未记录“已锁定（locked）高视图证书”，新主节点仍可能推翻上一视图已被部分节点提交的值。

## 9.4 算法实现：Python 机制设计、Braess 路由与无悔博弈实验

本节用 Python 与 NumPy 在同一自包含脚本中验证本章四大核心定理：(1) 含两件物品、三名买家的 VCG 组合拍卖与 Clarke 外部性定价，并穷举虚报检验 DSIC；(2) $2$ 名独立同分布 $U[0,1]$ 买家的 Myerson 最优保留价 $r^*=0.5$ 收益提升（对比精确解析值 $1/3$ 与 $5/12$）；(3)Braess 路网加边前后的 Wardrop 均衡求解与耗时恶化；(4) 非对称 $3\times 3$ 博弈上双方运行 MWU 无悔学习 $T=4000$ 轮后外部遗憾与经验联合分布 CCE 误差实测。

### Python VCG、Myerson 保留价、Braess 路由与 MWU 无悔收敛

```python
import numpy as np

# 1. VCG 组合拍卖: 两件物品 A 与 B 的最优分配与定价
def eval_val(i, got_a, got_b, vals):
    return vals[i][(got_a, got_b)]

def vcg_solve(vals, skip=None):
    best_w, best_alloc = -1, None
    owners = [i for i in range(len(vals)) if i != skip]
    for oa in owners:
        for ob in owners:
            w = sum(eval_val(i, i == oa, i == ob, vals)
                    for i in owners)
            if w > best_w:
                best_w, best_alloc = w, (oa, ob)
    return best_w, best_alloc

# 买家0 只要套装 AB(10); 买家1 要 A(6); 买家2 要 B(7)
vals = [
    {(0, 0): 0, (1, 0): 0, (0, 1): 0, (1, 1): 10},
    {(0, 0): 0, (1, 0): 6, (0, 1): 0, (1, 1): 6},
    {(0, 0): 0, (1, 0): 0, (0, 1): 7, (1, 1): 7},
]
tot_w, alloc = vcg_solve(vals)
pays = []
for i in range(3):
    w_no_i, _ = vcg_solve(vals, skip=i)
    others = tot_w - eval_val(
        i, i == alloc[0], i == alloc[1], vals)
    pays.append(w_no_i - others)
# 检验买家 1 任意虚报 A 的估值均无法超越诚实效用 6 - 3 = 3
u_true = 6 - pays[1]
for bid in range(13):
    v2 = [dict(d) for d in vals]
    v2[1] = {(0, 0): 0, (1, 0): bid, (0, 1): 0, (1, 1): bid}
    w2, a2 = vcg_solve(v2)
    w_no1, _ = vcg_solve(v2, skip=1)
    v1_got = eval_val(1, a2[0] == 1, a2[1] == 1, v2)
    p1 = w_no1 - (w2 - v1_got)
    u_bid = (6 if a2[0] == 1 else 0) - p1
    assert u_bid <= u_true
print(f"VCG: alloc={alloc} W={tot_w} pays={pays}")

# 2. Myerson 保留价对比: 2 名独立同分布 U(0,1) 买家
rng = np.random.default_rng(2026)
v = rng.random((200_000, 2))
hi = np.max(v, axis=1)
lo = np.min(v, axis=1)
revs = {}
for r in (0.0, 0.3, 0.5, 0.7):
    pay = np.where(hi >= r, np.maximum(lo, r), 0.0)
    revs[r] = float(np.mean(pay))
assert revs[0.5] > revs[0.0] and revs[0.5] > revs[0.7]
print(f"Myerson r=0.0:{revs[0.0]:.4f} r=0.3:{revs[0.3]:.4f}")
print(f"Myerson r=0.5:{revs[0.5]:.4f} r=0.7:{revs[0.7]:.4f}")

# 3. Braess 路由均衡: Frank-Wolfe 法极小化势函数
def braess_eq(shortcut):
    # 路径流 f = [上旧路, 下旧路, 捷径], 总和为 1
    f = np.array([0.5, 0.5, 0.0])
    for t in range(1, 400):
        # 各路径延迟: s->u 流量 f0+f2, v->t 流量 f1+f2
        c = np.array([
            (f[0] + f[2]) + 1.0,
            1.0 + (f[1] + f[2]),
            (f[0] + f[1] + 2 * f[2]) if shortcut else 9.0,
        ])
        best = int(np.argmin(c))
        e = np.zeros(3); e[best] = 1.0
        f = f + (2.0 / (t + 2.0)) * (e - f)
    c = np.array([(f[0] + f[2]) + 1.0, 1.0 + (f[1] + f[2]),
                  (f[0] + f[2]) + (f[1] + f[2])])
    return float(np.dot(f, c)), f

t_old, _ = braess_eq(False)
t_new, _ = braess_eq(True)
assert abs(t_old - 1.5) < 1e-3 and abs(t_new - 2.0) < 1e-3
print(f"Braess: old={t_old:.4f} new={t_new:.4f} "
      f"ratio={t_new/t_old:.4f}")

# 4. MWU 无悔学习收敛至粗相关均衡 (非对称双人代价博弈)
C1 = np.array([[0.2, 0.9, 0.4],
               [0.8, 0.1, 0.6],
               [0.3, 0.7, 0.5]])
C2 = np.array([[0.6, 0.2, 0.8],
               [0.3, 0.9, 0.1],
               [0.7, 0.4, 0.5]])
T = 4000
eta = np.sqrt(2.0 * np.log(3.0) / T)
w1, w2 = np.ones(3), np.ones(3)
joint = np.zeros((3, 3))
for _ in range(T):
    p1, p2 = w1 / w1.sum(), w2 / w2.sum()
    joint += np.outer(p1, p2)
    l1, l2 = C1 @ p2, C2.T @ p1
    w1 *= np.exp(-eta * l1)
    w2 *= np.exp(-eta * l2)
joint /= T
reg1 = float(np.sum(joint * C1) - np.min(C1 @ joint.sum(0)))
reg2 = float(np.sum(joint * C2) - np.min(C2.T @ joint.sum(1)))
bnd = float(np.sqrt(2.0 * np.log(3.0) / T))
assert reg1 <= bnd + 1e-9 and reg2 <= bnd + 1e-9
print(f"MWU T={T}: eps1={reg1:.4f} eps2={reg2:.4f} "
      f"bnd={bnd:.4f}")
```

**实际运行输出与解读**：

```text
VCG: alloc=(1, 2) W=13 pays=[0, 3, 4]
Myerson r=0.0:0.3321 r=0.3:0.3863
Myerson r=0.5:0.4155 r=0.7:0.3636
Braess: old=1.5000 new=2.0000 ratio=1.3333
MWU T=4000: eps1=0.0049 eps2=0.0072 bnd=0.0234
```

四组数值结果与理论预测精确吻合：VCG 将两件物品分给买家 $1,2$（福利 $13$），二人分别支付外部性损失 $3$ 与 $4$（合 $7$），买家 $1$ 在 $0$ 至 $12$ 的整数报价中无法通过虚报获益；在 $20$ 万次独立采样下，二价拍卖加入 Myerson 最优保留价 $r^*=0.5$ 使卖方期望收益从无保留价的 $0.3321$（理论 $1/3\approx 0.3333$）提升至 $0.4155$（理论 $5/12\approx 0.4167$），显著优于 $r=0.3$（$0.3863$）与 $r=0.7$（$0.3636$）；Braess 路网加入零耗时捷径后，均衡延迟精确从 $1.5000$ 恶化至 $2.0000$（比值 $1.3333=4/3$）；而在非对称双人博弈中，$T=4000$ 轮 MWU 产生的经验联合分布以 $\varepsilon_1=0.0049, \varepsilon_2=0.0072$（远低于理论最坏界 $\sqrt{2\ln 3/T}=0.0234$）收敛为粗相关均衡。

> [!NOTE] 多维视角与跨卷贯通：从拓扑不动点到优化对偶与容错边界
> 本章将博弈、经济与分布式系统纳入同一套严谨数学工具之中：
>
> 1. **拓扑与复杂度接口**：Sperner 奇偶性引理连接卷五第 1、3、9、10 章（及卷一第 3 章）的 Brouwer 不动点定理与本章（注 9.4）的搜索复杂度类 $\mathsf{PPAD}$（与第 11 章经典复杂度谱系相呼应），说明解的存在性可由奇偶性保证，而高效求解仍是另一个问题。
> 2. **在线学习与近似接口**：MWU 无悔学习是卷十第 12 章在线凸优化与镜像下降的离散特例；它与 $(\lambda,\mu)$-平滑性相结合，将第 8 章的静态最坏分析推广为分布式自私动态的全局效率保证。
> 3. **组合与逻辑接口**：Gale–Shapley 稳定匹配增加了第 7 章二分图匹配中没有的偏好约束，稳定匹配按提议方偏好组成格；而 FLP 异步双价论证与拜占庭裂脑构造，本质上是通过不可区分性（indistinguishability）构造对抗模型，与卷二第 1 章的模型论及第 18 章密码协议不可区分性一脉相承。

## 本章习题

1. **9.1** **[基础]**  在两条平行路的非原子路由网络中，设总需求为 $1$，边延迟分别为 $\ell_1(x)=x^p$（$p\ge 1$）与 $\ell_2(x)=1$。求唯一 Wardrop 均衡流 $x$ 与社会最优流 $y$，并给出无政府代价 $\mathrm{PoA}(p)$ 的闭式表达式（检验 $p=1$ 时退化为 $4/3$，以及 $p\to\infty$ 时的渐近阶）。
2. **9.2** **[基础]**  考虑单件物品、$n$ 名买家的 VCG 拍卖，报价按降序排为 $b_1\ge b_2\ge\dots\ge b_n\ge 0$。由定理 9.12 直接计算所有买家的 Clarke 枢轴支付 $p_i(b)$，并验证它与 Vickrey 二价密封拍卖完全一致。
3. **9.3** **[进阶]**  在双人零和剪刀石头布博弈（策略 $0,1,2$，胜得 $+1$、负得 $-1$、平得 $0$）中，考虑在三个结果 $(0,1),(1,0),(2,2)$ 上各取概率 $1/3$ 的联合分布 $\sigma$。证明 $\sigma$ 是精确粗相关均衡（CCE），但不是相关均衡，并分别求出单信号下的最大条件偏离增益与使用最优替换规则时的最大事前期望交换增益。
4. **9.4** **[进阶]**  分别对指数分布 $F(v)=1-e^{-\lambda v}$（$v\ge 0,\ \lambda>0$）与 Pareto 分布 $F(v)=1-(1+v)^{-\alpha}$（$v\ge 0,\ \alpha>1$）计算虚拟估值 $\varphi(v)$，验证其正则性，求出 Myerson 最优保留价 $r^*$，并给出单件物品在 $1$ 名买家时的最优期望收益。
5. **9.5** **[挑战]**  考虑**原子拥塞博弈**：每名参与者 $i\in[n]$ 携带单位整数流量选择一条路径，边 $e$ 承接整数流量 $k$ 时的延迟为仿射函数 $\ell_e(k)=a_e k+b_e$（$a_e,b_e\ge 0$）。先证明对一切非负整数 $x,y\in{\mathbb{Z}}_{\ge 0}$ 成立不等式 $y(x+1)\le \frac{5}{3} y^2 + \frac{1}{3} x^2$（并指出取等点）；进而证明该博弈为 $(\frac{5}{3},\frac{1}{3})$-平滑的，从而任意粗相关均衡与混合 Nash 均衡的无政府代价均不超过 $5/2$。
6. **9.6** **[编程]**  编写自包含 Python 程序实现 Gale–Shapley 延迟接受算法（分别以 $M$ 方与 $W$ 方作提议方）。在 $4\times 4$ 偏好表（$M_0:[0,1,2,3], M_1:[1,0,3,2], M_2:[2,3,0,1], M_3:[3,2,1,0]$；$W_0:[1,0,3,2], W_1:[0,1,2,3], W_2:[3,2,1,0], W_3:[2,3,0,1]$）上穷举全部 $4!=24$ 个完美匹配，找出全体稳定匹配，并核验 $M$-提议最优解与 $W$-提议最优解分别对应偏好格的顶元与底元。
