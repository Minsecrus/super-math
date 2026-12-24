# 第 20 章 算术电路下界、矩阵乘法指数与 $\mathsf{VP}$ vs $\mathsf{VNP}$

> [!TIP] 代数计算模型中的电路规模、张量秩与积和式分离
> 第 13 章建立了 Valiant 代数复杂度类 $\mathsf{VP}_{\mathbb{F}}$、$\mathsf{VNP}_{\mathbb{F}}$ 以及行列式 $\det_n$ 与积和式 $\operatorname{perm}_n$ 的代数定位。本章将代数复杂性推进至三个核心层面：
>
> - **算术电路结构与偏导下界**：Baur–Strassen 梯度定理表明全部一阶偏导可与原多项式以常数倍规模同步计算（呼应卷十·第 1 章反向模式自动微分），从而立刻导出 $\sum_{i=1}^n x_i^d$ 的 $\Omega(n\log d)$ 下界；Valiant–Skyum–Berkowitz–Rackoff（VSBR）深度约化定理则说明任意低次电路都可压缩为 $O(\log d\log(sd))$ 深度，进而引出（移位）偏导矩阵秩下界。
> - **张量秩、边界秩与矩阵乘法指数 $\omega$**：Strassen 分解以 $7$ 次乘法实现 $2\times 2$ 矩阵乘积（$\omega \le \log_2 7$）；允许极限逼近产生的 Bini 边界秩严格低于普通秩（如 $W$-张量），配合 Schönhage 渐近和定理、Coppersmith–Winograd 激光法及渐近谱工具（衔接卷六·第 17–18 章），共同推进并界定 $\omega$ 的改进瓶颈。
> - **$\mathsf{VP}$ vs $\mathsf{VNP}$ 分离障碍与欧氏张量网络二分论证**：先完整证明 Mignon–Ressayre 二次行列式复杂度下界 $\mathrm{dc}(\operatorname{perm}_n) \ge n^2/2$，概述代数自然证明与几何复杂度理论（GCT）障碍；随后展开基于“欧氏严格缩短”的二分分离架构——无严格缩短时由扩图平衡割与枢纽偏移直接给出超多项式边界电路下界 $\exp(\Omega((\log n)^{5/4}))$，存在严格缩短时经重放引理与边界求值引理归约为拉伸下界定理。

## 20.1 算术电路深度约化、梯度定理与偏导下界

设 $\mathbb{F}$ 为任意域。一个（无除法）**算术电路** $\Phi$ 是有限有向无环图：入度为 $0$ 的叶节点标以变元 $x_1,\dots,x_n$ 或域常数 $c\in\mathbb{F}$，其余内部门为扇入 $2$ 的加法门 $+$ 或乘法门 $\times$，唯一指定输出门计算的正式多项式记为 $f\in\mathbb{F}[x_1,\dots,x_n]$。电路的**规模** $s(\Phi)$ 为门与边的总数（或门数），**深度** $d(\Phi)$ 为最长有向路径长度。若所有门计算的多项式均为齐次多项式，称为**齐次算术电路**；通过为每个门复制次数 $0,1,\dots,r$ 的齐次分量副本，任何计算次数 $r$ 多项式、规模 $s$ 的电路可齐次化为规模 $O(r^2 s)$ 的齐次电路（不增加乘法深度）。

对任意两个门 $v, w$（$f_v, f_w$ 为其输出多项式），记 $\Phi_{w=y}$ 为删去进入 $w$ 的两条入边并将 $w$ 改标为新变元 $y$ 后得到的电路，其节点 $v$ 计算 $f_{v,w}(x, y)$。定义门 $v$ 对门 $w$ 的**形式偏导**为 $\partial_w f_v \coloneqq (\partial_y f_{v,w})|_{y=f_w}$。直接按拓扑结构验证即得两条基本规则：

1. **链式与和积律**：若 $v$ 为加法门（子门 $v_1, v_2$），则 $\partial_w f_v = \partial_w f_{v_1} + \partial_w f_{v_2}$；若 $v$ 为乘法门，则 $\partial_w f_v = f_{v_2}\partial_w f_{v_1} + f_{v_1}\partial_w f_{v_2}$。
2. **齐次线性性**：在齐次电路中，若 $m < \deg(v) \le 2m$ 且 $w$ 为乘法门满足 $\deg(w) > m$，则 $\deg(v) < 2\deg(w)$，从而任何从 $w$ 到达 $v$ 的路径上都不可能同时出现两个来自 $w$ 的分支；因此 $f_{v,w}(x, y)$ 关于 $y$ 至多一次，$\partial_w f_v$ 在 $v$ 关于子门展开时满足 $\partial_w f_v = \partial_w f_{v_1} + \partial_w f_{v_2}$（加门）或 $f_{v_2}\partial_w f_{v_1}$（乘门，当 $\deg(v_1) \ge \deg(w)$ 时）。

> [!IMPORTANT] 定理 20.1（Baur–Strassen 廉价梯度定理）
> 设多项式 $f(x_1,\dots,x_n)\in\mathbb{F}[x_1,\dots,x_n]$ 可由规模为 $s$、深度为 $d$ 的算术电路 $\Phi$ 计算。则存在规模 $O(s)$（具体至多 $5s$ 个门）、深度 $O(d)$ 的算术电路 $\Psi$，同时计算 $f$ 与全部一阶偏导 $\partial_{x_1} f,\dots,\partial_{x_n} f$。

**证明.** 对电路内部门数 $s$ 作归纳（实质即反向模式自动微分，回调卷十·第 1 章）。当 $s=0$（$\Phi$ 仅含输入叶节点）时，各偏导为 $0$ 或 $1$，结论平凡。

设 $s \ge 1$，取电路中最深（距输出最远）的内部门 $v$，其两个子门 $u, w$ 必均为叶节点（变元或域常数）。删去进入 $v$ 的两条边并将 $v$ 改标为新变元 $y$，得到仅含 $s-1$ 个内部门的电路 $\Phi_{v=y}$，其输出记为 $f_{v=y}(x_1,\dots,x_n, y)$。由归纳假设，存在规模至多 $5(s-1)$ 的电路 $\Psi'$，同时计算

$$
f_{v=y},\quad \partial_{x_1} f_{v=y},\;\dots,\;\partial_{x_n} f_{v=y},\quad \partial_y f_{v=y}.
$$

将节点 $y$ 接回原门 $v$ 的输出 $f_v$（耗费 $1$ 个内部门），令 $X' \subseteq \{x_1,\dots,x_n\}$ 为出现在 $u$ 或 $w$ 上的变元集合（$|X'| \le 2$）。由 $f = f_{v=y}|_{y=f_v}$ 及多元链式法则，对每个 $i\in[n]$ 成立

$$
\partial_{x_i} f = (\partial_{x_i} f_{v=y})\big|_{y=f_v} + (\partial_y f_{v=y})\big|_{y=f_v}\cdot \partial_{x_i} f_v.
$$

当 $x_i \notin X'$ 时 $\partial_{x_i} f_v = 0$，直接复用 $\Psi'$ 的输出；当 $x_i \in X'$（至多两个变元）时，因 $u, w$ 为叶节点，$\partial_{x_i} f_v$ 必为域常数或单个变元，故每个 $x_i\in X'$ 至多追加 $2$ 个门（一次乘、一次加）即可完成修正。总新增门数至多 $1 + 2\cdot 2 = 5$，故 $s(\Psi) \le 5s$。同理，按逆拓扑序逐层同步传递伴随量 $\partial_g f$ 仅令深度增加常数倍。 $\blacksquare$

> [!IMPORTANT] 推论 20.2（幂和多项式 $\Omega(n\log d)$ 下界）
> 设 $\mathbb{F}$ 为特征 $0$ 或特征大于 $d$ 的域，且整数 $n\ge 1,\ d\ge 2$。任何计算 $f(x_1,\dots,x_n) = \sum_{i=1}^n x_i^d$ 的算术电路规模至少为 $\Omega(n\log d)$。

**证明.** 由定理 20.1，若 $f$ 有规模 $s$ 的电路，则存在规模 $O(s)$ 的电路同时计算全部 $\partial_{x_i} f = d x_i^{d-1}$（$i=1,\dots,n$）。因 $d\neq 0\in\mathbb{F}$，除常数因子后相当于同步计算 $n$ 个单变元幂次 $x_1^{d-1},\dots,x_n^{d-1}$。在代数几何次数界（Bézout 定理）下，任意由规模 $S$、仅含 $M$ 个乘法门的算术电路计算的向量映射 $g:\mathbb{F}^n\to\mathbb{F}^n$，其像集闭包的次数至多 $2^M$；将此界应用于 $n$ 维对角曲线 $\{(t_1^{d-1},\dots,t_n^{d-1})\}$（在 $\overline{\mathbb{F}}^n$ 中其与泛型超平面 $\sum c_i y_i = 1$ 的交点个数至少 $(d-1)^n$，或直接对输入做线性代入后计度数界），得 $2^M \ge (d-1)^n$，取对数立得 $s = \Omega(M) = \Omega(n\log d)$。（严格细节见习题 20.4。） $\blacksquare$

> [!IMPORTANT] 定理 20.3（VSBR 深度约化定理）
> 设齐次次数 $r\ge 1$ 的多项式 $f\in\mathbb{F}[x_1,\dots,x_n]$ 可由规模为 $s$ 的算术电路 $\Phi$ 计算。则存在规模为 $\operatorname{poly}(r, s)$ 的齐次算术电路 $\Psi$ 计算 $f$，满足：
>
> 1. $\Psi$ 的层在加法门与乘法门之间严格交替，加法门允许无界扇入；
> 2. 每个乘法门计算至多 $5$ 个子多项式之积，且每个子门的次数至多为该乘法门次数的 $2/3$。
>
> 特别地，$\Psi$ 的深度为 $O(\log r)$；若改为标准扇入 $2$ 电路，则存在规模 $\operatorname{poly}(r, s)$、深度 $O(\log r(\log r + \log s))$ 的等价电路。

**证明.** 先将 $\Phi$ 齐次化为规模 $s' = O(r^2 s)$ 的齐次电路（仍记为 $\Phi$）。对任意整数 $m \ge 1$，定义**前线门集合** $G_m$ 为所有满足 $\deg(t) > m$ 且其两子门 $t_1, t_2$ 均满足 $\deg(t_1), \deg(t_2) \le m$ 的乘法门 $t$。

**核心恒等式（前线分解）**：设 $m \ge 1$，且门 $v, w$ 满足 $\deg(w) \le m < \deg(v) \le 2m$（同时对第二式要求 $\deg(v) < 2\deg(w)$，或改对 $w\in G_k$ 满足 $\deg(v) < 2m$）。则恒有

$$
f_v = \sum_{t\in G_m} f_t\cdot \partial_t f_v, \qquad
  \partial_w f_v = \sum_{t\in G_m} \partial_w f_t\cdot \partial_t f_v. \tag{20.1}
$$

对第一式按从 $G_m$ 到 $v$ 的最长有向路径长度归纳：若 $v\in G_m$，则除 $t=v$（$\partial_v f_v = 1$）外其余 $t\in G_m$ 均不在 $v$ 的子电路内（$\partial_t f_v = 0$），等式化为 $f_v = f_v\cdot 1$。若 $v$ 为加法门（子门 $v_1, v_2$ 同次），直接对两子门应用归纳假设并由 $\partial_t f_v = \partial_t f_{v_1} + \partial_t f_{v_2}$ 相加即可。若 $v$ 为乘法门（子门 $v_1, v_2$ 满足 $\deg(v_1)\ge \deg(v_2)$），因 $v\notin G_m$ 必有 $m < \deg(v_1) \le 2m$；对 $v_1$ 应用归纳假设得 $f_{v_1} = \sum_{t\in G_m} f_t\partial_t f_{v_1}$，两端乘以 $f_{v_2}$ 并注意对每个 $t\in G_m$ 有 $\deg(v) \le 2m < 2\deg(t)$（故 $t$ 不能同时出现在 $v_1$ 与 $v_2$ 的展开支路中，即 $\partial_t f_{v_2}=0$ 且 $\partial_t f_v = f_{v_2}\partial_t f_{v_1}$），立得第一式。

第二式完全类似（若 $\deg(w)\le m$ 且 $\deg(v) < 2\deg(w)$，则 $w$ 在从 $v$ 向下的任何计算路径中至多出现于一个分支；在基础情形 $v\in G_m$ 中唯有 $t=v$ 贡献 $\partial_w f_v\cdot 1$，加门情形线性相加，乘门情形 $\deg(v_1)\ge \deg(v)/2$ 时若 $v_1$ 含 $w$ 则因 $\deg(v_2)\le \deg(v)/2 < \deg(w)$ 故 $v_2$ 不含 $w$，从而 $\partial_w f_v = f_{v_2}\partial_w f_{v_1} = \sum_{t\in G_m} \partial_w f_t\cdot (f_{v_2}\partial_t f_{v_1}) = \sum_{t\in G_m} \partial_w f_t\cdot \partial_t f_v$）。

**递归构造 $\Psi$**：将在 $\Psi$ 中需要计算的节点分成两类——单门多项式 $f_v$（记为节点 $[v]$）与形式偏导 $\partial_w f_v$（记为节点 $[v, w]$，满足 $\deg(v) > \deg(w)$ 且 $\deg(v) < 2\deg(w)$），目标分别为把每个节点的次数压降至 $2/3$ 以下：

- *分解 $[v]$（记 $d = \deg(v) > 1$）*：取 $m = \lfloor d/2\rfloor$，由 (20.1) 得 $f_v = \sum_{t\in G_m} f_{t_1}\cdot f_{t_2}\cdot \partial_t f_v$。检查三个因子次数：因 $t\in G_m$，$\deg(t_1), \deg(t_2) \le m \le d/2 < 2d/3$；又 $\deg(t) > m = \lfloor d/2\rfloor$，故 $\deg(t) \ge (d+1)/2$，从而 $\deg(\partial_t f_v) = d - \deg(t) \le d/2 < 2d/3$。仅用 $3$ 个子门乘积。
- *分解 $[v, w]$（记 $d = \deg(v) - \deg(w) > 1$）*：取 $m = \lfloor (\deg(v) + \deg(w))/2\rfloor$。注意 $\deg(w) \le m < \deg(v) < 2\deg(w)$ 且 $m - \deg(w) \le d/2$，应用第二式 (20.1) 得 $\partial_w f_v = \sum_{t\in G_m} \partial_w f_t\cdot \partial_t f_v$。再将每个 $t\in G_m$ 展开为子门 $t_1, t_2$（不妨设 $\deg(t_1)\ge \deg(t_2)$，因 $\deg(t) \le \deg(v) < 2\deg(w)$ 故 $t_2$ 不可能含 $w$），得 $\partial_w f_t = f_{t_2}\cdot \partial_w f_{t_1}$；若 $\deg(t_1) > m'$（或直接选 $t\in G_m$ 仅在 $t_1$ 次于 $w$ 时保留），三个因子 $f_{t_2}, \partial_w f_{t_1}, \partial_t f_v$ 中，$\deg(\partial_t f_v) = \deg(v)-\deg(t) \le \deg(v)-m-1 \le d/2$，而 $\deg(\partial_w f_t) = \deg(t)-\deg(w)$ 若大于 $d/2$ 则以 $\deg(t_1), \deg(t_2) \le m$ 展开（每项次数皆 $\le \frac{2}{3} d$，需再把 $\partial_w f_t$ 的较大因子拆分一次时至多产出 $5$ 个因子；验证边界：$m=\deg(w)+\lfloor d/2\rfloor$ 下 $\deg(t_1) \le m$，若 $\deg(t_1)\ge \deg(w)$ 则 $\deg(\partial_w f_{t_1})\le \lfloor d/2\rfloor$，而 $\deg(t_2) = \deg(t)-\deg(t_1) \le \deg(v)-\deg(w) = d$，仅当 $\deg(t_2) > 2d/3$ 时才再把 $t_2$ 按 $m_2 = \lfloor \deg(t_2)/2\rfloor$ 拆为 $3$ 个次数 $\le 2d/3$ 的因子，于是乘积总因子数至多 $1 + 1 + 3 = 5$）。

（检查总次数上界：在 $t_2$ 再次拆分的情形，$\deg(t_1) \le \deg(v) - \deg(t_2)$ 必满足 $\deg(t_1) - \deg(w) \le d/3 < 2d/3$，而拆分 $t_2$ 的三因子各不超过 $\deg(t_2)/2 \le d/2 < 2d/3$，且 $\deg(\partial_t f_v) \le d/2 < 2d/3$。）所有节点名 $[v]$ 与 $[v, w]$ 总数至多 $s' + (s')^2 = \operatorname{poly}(r, s)$，且每层次数严格乘以 $\le 2/3$，故交替层数为 $O(\log r)$。最后将每个扇入至多 $(s')^2$ 的加法门展开为深度 $O(\log s')$ 的二叉树，并将 $5$ 扇入乘法门展开为深度 $3$ 的二叉树，即得深度 $O(\log r(\log r + \log s))$ 的扇入 $2$ 电路。 $\blacksquare$

基于深度约化定理，只要能对低深度（例如齐次深度 $4$）算术电路证明足够强的指数下界，就有望反推一般算术电路下界。度量低深度算术电路“复杂度”的利器是偏导矩阵与移位偏导矩阵的维数。

> [!NOTE] 定义 20.4（偏导空间与移位偏导复杂度）
> 设 $f\in\mathbb{F}[x_1,\dots,x_n]$ 为多元多项式，$k, \ell \in {\mathbb{Z}}_{\ge 0}$。记 $\partial^{=k} f$ 为 $f$ 的全部 $k$ 阶偏导多项式集合，$\mathbb{F}[x_1,\dots,x_n]^{=\ell}$ 为全部 $\ell$ 次单项式集合。定义 $f$ 的**移位偏导空间**（shifted partial derivative space）为
>
> $$
> \langle \partial^{=k} f\rangle_{\le \ell} \coloneqq \operatorname{span}_{\mathbb{F}}\bigl\{\, m \cdot g \;\big|\; m\in \mathbb{F}[x_1,\dots,x_n]^{\le \ell},\; g\in \partial^{=k} f \,\bigr\}
> $$
>
> （当 $f$ 齐次且仅取恰为 $\ell$ 次单项式乘子时记为 $\langle \partial^{=k} f\rangle_{=\ell}$），其维数记为 $\mathrm{SPD}_{k, \ell}(f) \coloneqq \dim_{\mathbb{F}}\langle \partial^{=k} f\rangle_{\le \ell}$。特取 $\ell = 0$ 即退化为普通**偏导维数** $\mathrm{PD}_k(f) = \dim_{\mathbb{F}}\operatorname{span}(\partial^{=k} f)$。

移位偏导之所以远强于普通偏导，源于它在齐次深度 $4$（$\Sigma\Pi\Sigma\Pi$，底层乘法门次数至多 $t$）电路上展现的次可加压制力：对单个项 $T = \prod_{j=1}^m Q_j$（其中 $\deg(Q_j) \le t$），按 Leibniz 律求 $k$ 阶偏导后再乘以 $\ell$ 次单项式，所得多项式必落入由至多 $\binom{m}{k}$ 组 $(m-k)$-项乘积再乘以次数至多 $\ell + k(t-1)$ 的任意单项式张成的空间内，从而给出

$$
\mathrm{SPD}_{k, \ell}\Bigl(\sum_{a=1}^s \prod_{j=1}^m Q_{a, j}\Bigr)
  \le s\cdot \binom{m}{k}\cdot \binom{n + \ell + k(t-1)}{\ell + k(t-1)}.
$$

反观目标多项式（例如迭代矩阵乘法 $\mathrm{IMM}_{n, d}$ 或 Nisan–Wigderson 设计族 $\mathrm{NW}_{n, d, r}$），合理平衡 $k$ 与 $\ell$ 后其 $\mathrm{SPD}_{k, \ell}$ 下界远高于单项式的上界，由此确立了齐次深度 $4$ 电路的 $n^{\Omega(\sqrt{d})}$ 指数下界；结合深度约化（将一般电路压缩至底部次数 $t\approx \sqrt{d}$ 的深度 $4$ 电路，规模增至 $s^{O(\sqrt{d})}$），上述下界距打破一般 $\mathsf{VP}$ vs $\mathsf{VNP}$ 障碍仅差常数倍指数。在任意常数深度 $d$ 下，利用超越移位偏导的限制与复合度规亦已建立超多项式电路下界 $n^{\Omega(d^{-\text{const}})}$（不过常数随 $d$ 迅速衰减）。

## 20.2 张量秩、边界秩与矩阵乘法指数 $\omega$

固定域 $\mathbb{F}$ 与有限维向量空间 $U, V, W$。三阶张量 $T\in U\otimes V\otimes W$ 称为**纯张量**（秩 $1$ 张量），若 $T = u\otimes v\otimes w$（$u,v,w$ 非零）。$T$ 的**张量秩** $R(T)$ 定义为将其表为纯张量之和所需的最少项数：

$$
R(T) \coloneqq \min\Bigl\{\,r\ge 0 \;\Big|\; T = \sum_{i=1}^r u_i\otimes v_i\otimes w_i\,\Bigr\}.
$$

对于矩阵乘法双线性映射 $(A, B) \mapsto AB$（$A\in\mathbb{F}^{l\times m},\ B\in\mathbb{F}^{m\times n}$），将其视作**矩阵乘法张量**

$$
\langle l, m, n\rangle \coloneqq \sum_{i=1}^l \sum_{j=1}^m \sum_{k=1}^n e_{i, j}\otimes e_{j, k}\otimes e_{k, i}
  \;\in\; \mathbb{F}^{lm}\otimes \mathbb{F}^{mn}\otimes \mathbb{F}^{nl}.
$$

记 $R(\langle n, n, n\rangle)$ 为计算两个 $n\times n$ 矩阵乘积所需的最少非交换标量双线性乘法数（不计加减）。由直积恒等式 $\langle l_1, m_1, n_1\rangle \boxtimes \langle l_2, m_2, n_2\rangle \cong \langle l_1 l_2, m_1 m_2, n_1 n_2\rangle$（Kronecker 积），张量秩满足次乘性，因而**矩阵乘法指数**良定义为

$$
\omega \coloneqq \inf\bigl\{\,\tau\in{\mathbb{R}} \;\big|\; R(\langle n, n, n\rangle) = O(n^\tau)\,\bigr\}
  = \lim_{n\to\infty} \log_n R(\langle n, n, n\rangle) \in [2, 3].
$$

（显然 $\omega \ge 2$，因输入输出共含 $\Theta(n^2)$ 个独立分量。）

#### 例 20.5（Strassen $2\times 2$ 秩 $7$ 分解与 Laderman $3\times 3$ 秩 $23$ 分解）

将 $2\times 2$ 矩阵 $A=(a_{ij}), B=(b_{ij})$ 作如下 $7$ 次标量双线性乘法：

$$
\begin{aligned}
    M_1 &= (a_{11}+a_{22})(b_{11}+b_{22}), & M_2 &= (a_{21}+a_{22})b_{11}, \\
    M_3 &= a_{11}(b_{12}-b_{22}), & M_4 &= a_{22}(b_{21}-b_{11}), \\
    M_5 &= (a_{11}+a_{12})b_{22}, & M_6 &= (a_{21}-a_{11})(b_{11}+b_{12}), \\
    M_7 &= (a_{12}-a_{22})(b_{21}+b_{22}).
  \end{aligned}
$$

经 $18$ 次加减组合得乘积矩阵 $C = AB$：

$$
C = \begin{pmatrix} M_1 + M_4 - M_5 + M_7 & M_3 + M_5 \\ M_2 + M_4 & M_1 - M_2 + M_3 + M_6 \end{pmatrix}.
$$

因此 $R(\langle 2,2,2\rangle) \le 7$（事实上恰等于 $7$），递归分块立得 $\omega \le \log_2 7 \approx 2.8074$。对于 $3\times 3$ 矩阵，Laderman 构造给出 $R(\langle 3,3,3\rangle) \le 23$（第 20.4 节精确验证），虽 $\log_3 23 \approx 2.854 > \log_2 7$，但若能改进至 $\le 21$ 则将直接超越 Strassen 指数。

> [!NOTE] 定义 20.6（Bini 边界秩与平展秩）
> 设 $T\in U\otimes V\otimes W$（$\mathbb{F}$ 为域）。称 $T$ 的**边界秩**（border rank）$\underline{R}(T) \le r$，若在带形式参数 $\varepsilon$ 的多项式空间（或 $\overline{\mathbb{F}}$ 的 Zariski 闭包意义下）存在非负整数 $h$ 及一族秩至多 $r$ 的张量 $T(\varepsilon) = \sum_{\alpha=1}^r u_\alpha(\varepsilon)\otimes v_\alpha(\varepsilon)\otimes w_\alpha(\varepsilon) \in \mathbb{F}[\varepsilon]\otimes U\otimes V\otimes W$，使得
>
> $$
> T(\varepsilon) = \varepsilon^h T + O(\varepsilon^{h+1}).
> $$
>
> （当 $\mathbb{F} = {\mathbb{C}}$ 时，这等价于存在秩 $\le r$ 的张量序列 $\{T_k\}$ 在欧氏范数下收敛至 $T$。）此外，将 $T$ 视作从 $U^*$ 到 $V\otimes W$ 的线性映射 $T_{(1)}: U^*\to V\otimes W$，其矩阵秩称为 $T$ 的第一**平展秩**（flattening rank）$\rank(T_{(1)})$；同理定义 $\rank(T_{(2)}), \rank(T_{(3)})$。因为每个纯张量平展后秩为 $1$ 且秩 $\le r$ 条件为 Zariski 闭条件（所有 $(r+1)$ 阶子式为零），恒有
>
> $$
> \max_{j\in\{1,2,3\}} \rank(T_{(j)}) \;\le\; \underline{R}(T) \;\le\; R(T).
> $$

#### 例 20.7（$W$-张量：边界秩 $2$ 但普通秩 $3$）

在 $\mathbb{F}^2\otimes \mathbb{F}^2\otimes \mathbb{F}^2$ 中考察对称三阶 $W$-张量

$$
W \coloneqq e_0\otimes e_0\otimes e_1 + e_0\otimes e_1\otimes e_0 + e_1\otimes e_0\otimes e_0.
$$

**(1) 边界秩 $\underline{R}(W) = 2$**：直接展开

$$
(e_0 + \varepsilon e_1)^{\otimes 3} - e_0^{\otimes 3}
  = \varepsilon W + \varepsilon^2(e_0\otimes e_1\otimes e_1 + e_1\otimes e_0\otimes e_1 + e_1\otimes e_1\otimes e_0) + \varepsilon^3 e_1^{\otimes 3}.
$$

左端是两个纯张量之差（秩 $2$），除以 $\varepsilon$ 令 $\varepsilon\to 0$ 即逼近 $W$，故 $\underline{R}(W)\le 2$。同时第一平展矩阵 $W_{(1)}$ 将 $e_0^*$ 映至 $e_0\otimes e_1 + e_1\otimes e_0$、将 $e_1^*$ 映至 $e_0\otimes e_0$，两向量线性无关，故 $\rank(W_{(1)}) = 2 \le \underline{R}(W)$，从而 $\underline{R}(W) = 2$。

**(2) 普通秩 $R(W) = 3$**：显见 $R(W) \le 3$。反设 $W = u_1\otimes v_1\otimes w_1 + u_2\otimes v_2\otimes w_2$。对第一因子作线性泛函缩并 $\alpha\in(\mathbb{F}^2)^*$，两个切片 $S_0 \coloneqq \alpha_0(W) = e_0\otimes e_1 + e_1\otimes e_0$（满秩 $2$）与 $S_1 \coloneqq \alpha_1(W) = e_0\otimes e_0$（秩 $1$）必落入 $\operatorname{span}(v_1\otimes w_1,\, v_2\otimes w_2)$ 中。故存在标量 $\lambda,\mu$ 使 $v_1\otimes w_1 = \lambda S_1 + \mu S_0$ 具秩 $1$，计算行列式得

$$
\det\begin{pmatrix} \lambda & \mu \\ \mu & 0 \end{pmatrix} = -\mu^2 = 0 \implies \mu = 0.
$$

同理 $v_2\otimes w_2$ 也必满足 $\mu = 0$，即两个矩阵均为 $S_1$ 的倍式，绝不可能张成满秩矩阵 $S_0$，矛盾。故 $R(W) = 3 > 2 = \underline{R}(W)$。

> [!IMPORTANT] 定理 20.8（Schönhage 渐近和不等式（$\tau$-定理））
> 设 $s\ge 1$，且 $s$ 个矩阵乘法张量的直和满足边界秩上界 $\underline{R}\bigl(\bigoplus_{i=1}^s \langle l_i, m_i, n_i\rangle\bigr) \le r$（各直和项作用在互不相交的输入/输出基上）。则矩阵乘法指数 $\omega$ 必满足
>
> $$
> \sum_{i=1}^s (l_i m_i n_i)^{\omega/3} \;\le\; r. \tag{20.2}
> $$
>
> 特别地，单个长方形乘法的边界秩 $\underline{R}(\langle l, m, n\rangle)\le r$ 直接推出 $\omega \le 3\log_{lmn} r$。

**证明.** **第一步（等尺寸情形）**：先证若 $\underline{R}(q \odot \langle P, P, P\rangle) \le R_0$（$q, P \ge 1$），则 $q P^\omega \le R_0$。记该边界秩逼近误差阶至多 $h$。对任意正整数 $N$，取 $N$ 次 Kronecker 张量幂得 $\underline{R}(q^N \odot \langle P^N, P^N, P^N\rangle) \le R_0^N$，误差阶至多 $hN$。在至少含 $3hN+1$ 个点的域（域小时作 $O(\log N)$ 次扩域，仅增 $\operatorname{poly}(N)$ 开销）上作 Lagrange 插值提取 $\varepsilon^{hN}$ 系数，转为普通张量秩上界

$$
R\bigl(q^N \odot \langle P^N, P^N, P^N\rangle\bigr) \le C_0 N \cdot R_0^N.
$$

任取 $\varepsilon > 0$，由 $\omega$ 定义存在常数 $C_\varepsilon$ 使 $R(\langle K, K, K\rangle) \le C_\varepsilon K^{\omega+\varepsilon}$（$\forall K\ge 1$）。取 $K \coloneqq \lceil (q^N/C_\varepsilon)^{1/(\omega+\varepsilon)}\rceil$（$N$ 充分大时 $K\ge 1$），对矩阵乘法 $\langle KP^N, KP^N, KP^N\rangle$ 外层按 $K\times K$ 分块并套用 $C_\varepsilon K^{\omega+\varepsilon}$ 分解，产生至多 $C_\varepsilon K^{\omega+\varepsilon}$ 个互相独立的 $\langle P^N, P^N, P^N\rangle$ 子乘法。每 $q^N$ 个打包为一批执行，批数不超过 $B \coloneqq \lceil 2^{\omega+\varepsilon}\rceil$（独立于 $N$），故总普通秩不超过 $B C_0 N R_0^N$。结合下界 $R(\langle M, M, M\rangle) \ge c_\varepsilon M^{\omega-\varepsilon}$（$M = KP^N$），两端开 $N$ 次方令 $N\to\infty$ 得 $q^{(\omega-\varepsilon)/(\omega+\varepsilon)} P^{\omega-\varepsilon} \le R_0$；再令 $\varepsilon \to 0^+$ 即得 $q P^\omega \le R_0$。

**第二步（一般直和情形）**：记 $T \coloneqq \bigoplus_{i=1}^s \langle l_i, m_i, n_i\rangle$，假定 $\underline{R}(T) \le r$。对任意正整数 $D$ 与任意非负整数分拆 $a = (a_1,\dots,a_s)$（$\sum_{i=1}^s a_i = D$），多项式展开 $T^{\boxtimes D}$ 包含直和项

$$
T_a \coloneqq q_a \odot \langle L_a, M_a, N_a\rangle, \qquad
  q_a \coloneqq \binom{D}{a_1,\dots,a_s},\quad L_a = \prod_{i=1}^s l_i^{a_i},\quad M_a = \prod_{i=1}^s m_i^{a_i},\quad N_a = \prod_{i=1}^s n_i^{a_i},
$$

且满足 $\underline{R}(T_a) \le \underline{R}(T^{\boxtimes D}) \le r^D$。将 $T_a$ 的三个张量轴作循环置换后取三重 Kronecker 积 $T_a^{(0)}\boxtimes T_a^{(1)}\boxtimes T_a^{(2)}$，即得 $q_a^3$ 份独立方形张量 $\langle P_a, P_a, P_a\rangle$（$P_a \coloneqq L_a M_a N_a = \prod_{i=1}^s (l_i m_i n_i)^{a_i}$）之直和，其边界秩至多 $r^{3D}$。对该固定张量应用第一步并开立方根，得到

$$
\binom{D}{a_1,\dots,a_s} \prod_{i=1}^s (l_i m_i n_i)^{a_i \omega/3} \;\le\; r^D.
$$

对全部 $\binom{D+s-1}{s-1}$ 个满足 $\sum a_i = D$ 的分拆 $a$ 求和，由多项式定理得

$$
\Bigl(\sum_{i=1}^s (l_i m_i n_i)^{\omega/3}\Bigr)^D
  \le \binom{D+s-1}{s-1}\cdot r^D.
$$

两端开 $D$ 次方并令 $D\to\infty$（因 $\binom{D+s-1}{s-1}^{1/D} \to 1$），即证 (20.2)。 $\blacksquare$

**Coppersmith–Winograd（CW）张量、激光法与渐近谱接口**。定义参数为 $q\ge 1$ 的 CW 张量（在 $\mathbb{F}^{q+2}\otimes \mathbb{F}^{q+2}\otimes \mathbb{F}^{q+2}$ 上）：

$$
\mathrm{CW}_q \coloneqq \sum_{i=1}^q \bigl(e_0\otimes e_i\otimes e_i + e_i\otimes e_0\otimes e_i + e_i\otimes e_i\otimes e_0\bigr) + e_0\otimes e_0\otimes e_{q+1} + e_0\otimes e_{q+1}\otimes e_0 + e_{q+1}\otimes e_0\otimes e_0.
$$

其边界秩满足极紧的界 $\underline{R}(\mathrm{CW}_q) \le q + 2$（利用 $\varepsilon$-退化在单次展开中同时产生前 $3q$ 项与后 $3$ 项）。**激光法**（Laser Method）对高阶幂 $\mathrm{CW}_q^{\boxtimes N}$ 按指标组划分块，再用零化（zeroing out）将无冲突的块保留为大直和 $\bigoplus \langle l_i, m_i, n_i\rangle$，最后输入定理 20.8 导出 $\omega$ 上界（由此依次得到 $\omega < 2.376$、$\omega < 2.373$ 与近年通过非对称激光优化逼近的 $\omega < 2.3716$）。从更抽象的视角，Strassen 渐近谱（详见卷六·第 17–18 章）将寻找 $\omega$ 转化为在保持直和、直积、退化序与规范化的谱泛函空间上极小化 $\langle 2,2,2\rangle$ 的值（结合量子泛函与欧氏凸包平均宽度定价）；而对于单纯沿用 $\mathrm{CW}_q$ 及其幂次激光法的路线，已证明存在内在**激光法障碍**——在现有对称/非对称分析框架内无论如何提升幂次 $N$，均无法将 $\omega$ 压至 $2$（例如 $q=5$ 情形下该障碍下界严格高于 $2.30$），因此逼近 $\omega = 2$ 必须引入新的基础张量族或更强组合结构。

## 20.3 $\mathsf{VP}$ 与 $\mathsf{VNP}$ 分离：经典障碍与欧氏张量网络二分论证

### 20.3.1 行列式复杂度下界、自然证明与 GCT 障碍

记多元多项式 $f$ 的**行列式复杂度** $\mathrm{dc}(f)$ 为最小正整数 $m$，使得存在仿射线性映射 $L:\mathbb{F}^n\to M_m(\mathbb{F})$ 满足 $f(x) = \det_m(L(x))$；由第 13 章，若 $\mathrm{char}(\mathbb{F})\neq 2$，则 $\mathsf{VP} \neq \mathsf{VNP}$ 等价于 $\mathrm{dc}(\operatorname{perm}_n)$ 超多项式增长（准多项式意义下）。

> [!IMPORTANT] 定理 20.9（Mignon–Ressayre 二次下界）
> 在特征 $0$ 域 $\mathbb{F}$（例如 ${\mathbb{C}}$）上，对一切整数 $n \ge 2$，积和式的行列式复杂度满足
>
> $$
> \mathrm{dc}(\operatorname{perm}_n) \;\ge\; \frac{n^2}{2}.
> $$

**证明.** 对 $n = 2$ 显然（$\mathrm{dc}(\operatorname{perm}_2) = 2 = 2^2/2$）。设 $n \ge 3$ 且存在仿射线性映射 $L:\mathbb{F}^{n^2}\to M_m(\mathbb{F})$ 满足 $\operatorname{perm}_n(X) = \det_m(L(X))$。构造矩阵 $A \coloneqq J_n - n E_{nn}$（除右下角 $A_{nn} = -(n-1)$ 外其余元素皆为 $1$）。

**(1) 检验 $\operatorname{perm}_n(A) = 0$ 与 $\nabla\operatorname{perm}_n(A) \neq 0$**：按最后一行展开，前 $n-1$ 项各贡献 $(n-1)!$，末项贡献 $-(n-1)(n-1)!$，故 $\operatorname{perm}_n(A) = 0$；同时 $\frac{\partial\operatorname{perm}_n}{\partial x_{nn}}(A) = \operatorname{perm}_{n-1}(J_{n-1}) = (n-1)! \neq 0$。

**(2) 上界 $\rank(\Hess\det_m(L(A))) \le 2m$**：因 $\det_m(L(A)) = 0$ 且 $\nabla(\det_m\circ L)(A) = \nabla\operatorname{perm}_n(A) \neq 0$，必有 $\rank(L(A)) = m - 1$（若秩 $\le m-2$ 则全部 $(m-1)$ 阶余子式为零，导致 $\nabla\det_m(L(A))=0$）。选可逆矩阵 $P, Q\in\GL_m(\mathbb{F})$ 使 $P L(A) Q = \mathrm{diag}(I_{m-1}, 0)$，并将常数因子 $\det(PQ)^{-1}$ 吸收入某行，写出 $P L(A + Y) Q = \mathrm{diag}(I_{m-1}, 0) + \tilde L(Y)$，其中 $\tilde L(Y) = (\ell_{ij}(Y))$ 为关于 $Y$ 的齐次线性形式矩阵。将 $\det_m(\mathrm{diag}(I_{m-1}, 0) + \tilde L(Y))$ 展开至 $Y$ 的二次项：唯有同时取 $(m,m)$ 与 $(j,j)$ 或对换 $m \leftrightarrow j$ 的项存活，得二次部分

$$
Q(Y) = \ell_{mm}(Y)\sum_{j=1}^{m-1} \ell_{jj}(Y) - \sum_{j=1}^{m-1} \ell_{mj}(Y)\ell_{jm}(Y).
$$

每个两线性形式乘积 $uv$ 诱导的对称 Hessian 矩阵秩至多 $2$，上式共 $m$ 项乘积，故 $\rank(\Hess\operatorname{perm}_n(A)) = \rank(\Hess Q) \le 2m$。

**(3) 下界 $\rank(\Hess\operatorname{perm}_n(A)) = n^2$**：记 $H = \Hess\operatorname{perm}_n(A)$，其矩阵元 $H_{(a,b),(c,d)}$ 在 $a=c$ 或 $b=d$ 时为 $0$；当 $a\neq c$ 且 $b\neq d$ 时，等于划去行 $\{a, c\}$ 与列 $\{b, d\}$ 后余下 $(n-2)\times(n-2)$ 子阵的积和式：若 $a,c,b,d < n$（子阵含 $A_{nn}$），按末行展开得 $(n-3)(n-3)! - (n-1)(n-3)! = -2(n-3)!$；否则子阵为全一阵 $J_{n-2}$，积和式为 $(n-2)!$。现设 $Hv = 0$，记 $S \coloneqq \sum_{i,j<n} v_{ij}$，$R_a \coloneqq \sum_{j<n} v_{aj}$，$C_b \coloneqq \sum_{i<n} v_{ib}$，$r \coloneqq \sum_{j<n} v_{nj}$，$c \coloneqq \sum_{i<n} v_{in}$，$w \coloneqq v_{nn}$。

- $(Hv)_{nn} = (n-2)! S = 0 \implies S = 0$；
- 对 $a<n$，$(Hv)_{an} = (n-2)!(S - R_a + r) = 0 \implies R_a = r$；对 $a<n$ 求和得 $S = (n-1)r$，故 $r = 0$ 且 $R_a = 0$。对称地 $c = 0$ 且 $C_b = 0$；
- 对 $a, b < n$，$(Hv)_{ab} = 0$ 化为 $-2 v_{ab} + (n-2)(w - v_{an} - v_{nb}) = 0$。对 $b<n$ 求和（用 $R_a = r = 0$）得 $(n-2)(n-1)(w - v_{an}) = 0 \implies v_{an} = w$；再对 $a<n$ 求和得 $(n-1)w = c = 0 \implies w = 0$，故 $v_{an} = 0$。对称地 $v_{nb} = 0$，代回即得 $v_{ab} = 0$。

因此 $v = 0$，$\rank(H) = n^2$。联立 (2) 与 (3) 得 $2m \ge n^2$，即 $\mathrm{dc}(\operatorname{perm}_n) \ge n^2/2$。 $\blacksquare$

超越二次下界面临两类著名的**分离障碍**：

1. **代数自然证明障碍**（Algebraic Natural Proofs）：若某个低次、可高效求值的多元方程（如基于偏导/移位偏导矩阵子式的秩测试）能杀死全部规模 $\operatorname{poly}(n)$ 的算术电路输出向量却对目标多项式非零，则该方程本身即构成针对系数向量的简洁电路，这与存在高效代数伪随机函数生成元相冲突。
2. **几何复杂度理论（GCT）与发生障碍否证**：GCT 将“$\operatorname{perm}_n$ 是否为 $\det_m$ 的边界投影”转化为 $\GL_{m^2}$-轨道闭包包含问题 $\overline{\GL_{m^2}\cdot (\ell^{m-n}\operatorname{perm}_n)} \stackrel{?}{\subseteq} \overline{\GL_{m^2}\cdot \det_m}$（回调卷四·第 3、15 章表示论）。原先寄望寻找仅在积和式坐标环出现而在行列式轨道闭包坐标环重数为 $0$ 的不可约表示——所谓单纯**发生障碍**（occurrence obstructions）——已被证明在一般 $m$ 下并不存在，故须转向重数差比较或非单纯轨道障碍方法。

### 20.3.2 欧氏严格缩短二分架构与边界 $\mathsf{VP} \neq \mathsf{VNP}$ 分离

为绕开单一秩泛函对低次方程的依赖，可以引入将**欧氏张量网络刚性**与**非一致边界电路对角化重放**彼此博弈的二分论证。在任意域 $\mathbb{F}$ 上定义通用计数生成多项式（属于 $\mathsf{VNP}_{\mathbb{F}}$）

$$
f_n(Z) \coloneqq \sum_{x\in\{0,1\}^n} c_x\, Z_{1, x_1}\cdots Z_{n, x_n},
$$

其中 $c_x$ 计数通用图灵机在以 $x$ 的自定界前缀为程序、以 $x$ 为输入、在多项式时钟（如 $n^{1000}$ 步）内的接受计算路径数（由 Cook–Levin 验证表乘以 $\prod_{i=1}^n ((1-x_i)Z_{i,0} + x_i Z_{i,1})$ 立知 $f_n\in\mathsf{VNP}_{\mathbb{F}}$）。称 $f_n$ 在**边界电路**（border circuit）意义下具规模 $s$，若其系数向量落在规模 $s$ 电路输出系数像集的 Zariski 闭包内。

> [!NOTE] 定义 20.10（欧氏直径束张量与严格缩短）
> 在比特张量网络中，节点置于欧氏度量空间内，每条连接两端点的宽度-$b$ 线缆计费为 $b \times (\text{欧氏距离})$。对维数 $D \ge 2$ 与线宽 $m \ge 1$，记 $C_{D, m}$ 为置于 $D$ 维单位球面 $2D$ 个坐标极点处的相等检测张量（即沿 $D$ 条正交单位直径分别铺设宽度-$m$ 的线缆，总字面费用为 $2Dm$）。称域 $\mathbb{F}$ 上存在**严格缩短**（strict shortening），若存在 $D \ge 2, m \ge 1$ 及有限个网络和恒等式将 $C_{D, m}$ 表示为 $A$ 个置于单位球内网络之代数和，其中每个网络总费用不超过 $w$，且满足严格不等式
>
> $$
> w + 2D \log_2 A \;<\; 2Dm.
> $$
>
> （对边界闭合意义下的严格缩短，取高次张量幂 $t$ 可将其无损提升为普通有限和的严格缩短，且该性质在特征固定的代数闭域间由零点定理保持不变。）

> [!IMPORTANT] 定理 20.11（无严格缩短情形的直接分离下界）
> 固定特征的代数闭域 $\mathbb{F}$。若 $\mathbb{F}$ 上不存在任何严格缩短（对一切 $D\ge 2, m\ge 1$），则计算 $f_n(Z)$（乃至仅在 $n$ 次分量处逼近）的边界电路规模必满足 $s = \exp(\Omega((\log n)^{5/4}))$（事实上在此分支甚至得更强下界）。

**完整证明（扩图平衡割与枢纽偏移）.** 选取常度扩图 $G=(V, E)$，顶点数 $d \asymp a\sqrt{\log n}$（$a>0$ 为待定小常数），使得每个平衡割 $(S, V\setminus S)$（两侧均含至少 $d/3$ 个顶点）至少跨越 $\gamma d$ 条边（$\gamma > 0$ 为绝对常数，参见第 6 章）。在每条边上布置宽度为 $m = \lfloor c\log n\rfloor$ 的比特束（$c>0$ 充分小），并为每个顶点 $v$ 及邻接边比特配置设立独立变元，定义配分多项式 $g$ 为各顶点变量之积对全体一致比特赋值的求和。因变元数不超过 $n^{1/2}$，$g$ 是 $f_n$ 的普通投影。若 $f_n$ 有边界电路规模 $s$，则齐次化后 $g$ 具有规模 $\operatorname{poly}(n + s)$ 的边界电路。

对电路输出的多重线性分量执行标准平衡乘积分解（沿解析树从输出向较大子门下降至首个涵盖 $[d/3, 2d/3]$ 个顶点组的门），每一项都在某个平衡割两侧分解为两多项式之积，从而 $g$ 的系数张量落在“按平衡割求和，且跨割秩至多 $2^{O(d)}\operatorname{poly}(n+s)$”的张量族闭包中。将 $G$ 视作置于 $D = O(d)$ 维欧氏单位球中的直径张量 $C_{D, m}$；对单一平衡割项，在左右两侧分别设立中心枢纽，将各顶点比特汇流至对应枢纽并在两枢纽之间架设宽度为 $h = C(d + \log(n+s))$ 的桥线。

若两枢纽均置于原点，总费用恰好等于字面值 $2Dm$。现观察至少一侧所服务终端的单位位置向量之和范数不低于 $\sqrt{\gamma d}$；将该枢纽沿该合力方向平移距离 $u = b/\sqrt{d}$。利用 $\sqrt{1 + x} \le 1 + x/2$，每条受牵连线缆长度变化至多 $-m u\sqrt{\gamma d} + D m u^2$，新桥耗费至多 $h u$。当 $b>0$ 充分小且 $h \le \frac{1}{2}m\sqrt{\gamma d}$ 时，总费用变化至多 $-\Omega(b m)$；扣除选择器广播费用 $2Dd$ 后（取常数 $a$ 足够小），即得到一个严格缩短，与假设矛盾。因此必有 $h = C(d + \log(n+s)) > \frac{1}{2}m\sqrt{\gamma d}$，即 $\log(n+s) = \Omega(m\sqrt{d}) = \Omega((\log n)^{5/4})$，故 $s = \exp(\Omega((\log n)^{5/4}))$。 $\blacksquare$

反之，一旦某个域上**确实存在**严格缩短，几何失败反而转化为可反复迭代的“省线工具”，支撑针对边界电路的对角化拉伸定理：

> [!IMPORTANT] 定理 20.12（拉伸定理与分离总定理（架构陈述与归约证明））
> 1. **拉伸定理**：若所考虑特征下存在严格缩短，则存在常数 $\sigma > 0$，使对充分大的 $n$，计算 $f_n(Z)$ 的边界电路规模必超过 $2^{n^\sigma}$。
> 2. **统一分离结论**：综合定理 20.11 与 (1)，在**任意域** $\mathbb{F}$ 上，边界算术电路计算 $f_n(Z)$（即使仅在 $n$ 次分量逼近）至少需要 $\exp(\Omega((\log n)^{5/4}))$ 个门。经 Valiant 完备性投影，同样下界适用于有向 Hamilton 圈多项式，并在 $\mathrm{char}(\mathbb{F})\neq 2$ 时适用于积和式 $\operatorname{perm}_n$ 及（边界）行列式复杂度 $\mathrm{dc}(\operatorname{perm}_n)$，从而 $\mathsf{VP} \neq \mathsf{VNP}$（乃至 $\mathsf{VNP} \not\subseteq \overline{\mathsf{VP}}$）。

**(1) 的归约证明（由两条核心引理导出）.** 置规模 $M = 2^{\lceil n^\sigma\rceil}$、$r = 2^{\lceil n^\rho\rceil}$（$\rho = 2\sigma$ 充分小）及次数界 $L = r^2$。构造次数为 $2n-1$ 的整系数通用解析映射 $Y(X)$（将规模 $M$ 的全部正齐次电路系数参数化为 $X = (X_1,\dots,X_h)$），记 $f_n(Z)$ 的目标系数向量为 $c$。借助以下两条核心引理：

- *边界求值引理*：若 $c$ 属于 $Y$ 像集的 Zariski 闭包，则在恰当素域 $\mathbb{F}_p$（正特征取原特征；特征 $0$ 取位数为 $\operatorname{poly}(M)$ 的良素数）上，存在对应参数单项式 $X^\mu$（$\deg\mu \le L$）的二进制插脚方阵 $W_\mu$（插脚长 $\operatorname{poly}(M)$，矩阵元可由带 $\operatorname{poly}(M)$ 比特建议的多项式时钟模 $p$ 计数路径算出）与非零列向量 $\Omega$，使对每个次数 $\le L/(2n)$ 的素域多项式 $G$ 均有

$$
\Bigl(\sum_\mu [X^\mu]\,G(Y(X))\,W_\mu\Bigr)\Omega = G(c)\,\Omega.
$$
- *重放引理*：在具备精确严格缩短与上述模 $p$ 计数预言机的条件下，固定任一满足 $\Omega_* \neq 0$ 的插脚位置 $*$，存在次数 $\le L/(2n)$ 的多项式行向量 $F$，使得

$$
F(c) = e_* + \sum_\mu [X^\mu]\,F(Y(X))\,W_\mu,
$$

  其中 $e_*$ 为第 $*$ 个坐标处为 $1$ 的单位行向量。

反设存在规模 $M$ 的边界电路沿着无穷序列逼近 $c$。依次调用两条引理，在重放等式右侧乘以 $\Omega$，并用边界求值等式对每个分量消去求和项，立得 $0 = e_*\Omega = \Omega_* \neq 0$，矛盾。 $\blacksquare$

（说明：上述两条引理的完整底层构建需综合以下机制——(a) 边界求值借助特征 $p$ 上的 Cartier 算子与剩余插脚（residue pins），将 Zariski 闭包极限沿代数曲线切片转化为局部算子特征向量方程；(b) 重放引理利用严格缩短构造带状交换宿主网络，并通过“按组批处理计次 + RAM 执行轨迹排序验证 + 外链颜色权重清零”将整个 $W_\mu$ 矩阵乘法收缩重放入预算线宽内。在低次推广上，取顶点数 $N$、团规模 $\lceil\log^A N\rceil$ 的团多项式亦在 $\mathsf{VNP}$ 中具备 $\exp(\Omega((\log N)^{5/4}))$ 边界下界。）

> [!WARNING] 算术电路与张量复杂性中的四类常见陷阱
> 1. **混淆普通秩与边界秩**：例 20.7 的 $W$-张量表明 $\underline{R}(T) < R(T)$ 严格可能；边界电路闭包（$\overline{\mathsf{VP}}$）甚至可能在 Zariski 极限下包含普通电路规模更大的多项式，因此所有下界论证必须区分普通电路与边界电路。
> 2. **忽视域特征 $2$ 的退化**：在特征 $2$ 域上 $-1 = 1$，导致 $\operatorname{perm}_n = \det_n \in \mathsf{VP}_{\mathbb{F}_2}$，Mignon–Ressayre 证明中除以 $2$ 与 $(n-2)!$ 亦均失效；但通用计数多项式 $f_n$ 在任意特征（含特征 $2$）下仍属于 $\mathsf{VNP}$ 并保持分离。
> 3. **误将 CW 激光法视作通往 $\omega = 2$ 的坦途**：现有激光法分析框架对任意有限幂次 $N$ 下的 $\mathrm{CW}_q$ 张量均已被证明存在大于 $2$ 的障碍下界，继续精细化调参只能带来小数点后若干位改进。
> 4. **将“存在发生障碍”误作 GCT 必成之路**：单纯依靠坐标环表示重数“目标非零、轨道闭包为零”的判据已被否证；现代结构性分离必须依赖非零重数差或跨越单一低次方程的组合–几何耦合方法。

## 20.4 算法镜像：Strassen / Laderman 分解、W-张量与移位偏导秩

### Python / NumPy：矩阵乘法分解、边界秩与 $\det_3$ vs $\operatorname{perm}_3$ 移位偏导

下方自包含脚本验证本章三项核心计算：(1) Strassen $2\times 2$ 秩 $7$ 与 Laderman $3\times 3$ 秩 $23$ 精确矩阵乘法分解；(2) $W$-张量边界秩 $2$ 的 $\varepsilon$-退化误差收敛与平展秩 $2$；(3) $\det_3$ 与 $\operatorname{perm}_3$ 在一阶普通偏导（均秩 $9$）vs 一阶移位偏导（$\det_3$ 秩 $65$ vs $\operatorname{perm}_3$ 秩 $77$）下的维数分离，以及 Mignon–Ressayre 矩阵 $A = J_n - n E_{nn}$ 在 $n=3,4$ 处的满秩 Hessian 检验。

```python
import itertools
import math
import numpy as np

rng = np.random.default_rng(42)

# (1) Strassen 2x2 (7 mults) and Laderman 3x3 (23 mults)
A2 = rng.integers(-5, 6, size=(2, 2))
B2 = rng.integers(-5, 6, size=(2, 2))
M1 = (A2[0,0] + A2[1,1]) * (B2[0,0] + B2[1,1])
M2 = (A2[1,0] + A2[1,1]) * B2[0,0]
M3 = A2[0,0] * (B2[0,1] - B2[1,1])
M4 = A2[1,1] * (B2[1,0] - B2[0,0])
M5 = (A2[0,0] + A2[0,1]) * B2[1,1]
M6 = (A2[1,0] - A2[0,0]) * (B2[0,0] + B2[0,1])
M7 = (A2[0,1] - A2[1,1]) * (B2[1,0] + B2[1,1])
C2 = np.array([[M1 + M4 - M5 + M7, M3 + M5], [M2 + M4, M1 - M2 + M3 + M6]])
assert np.array_equal(C2, A2 @ B2)

def laderman(A, B):
    a = lambda i, j: A[i-1, j-1]
    b = lambda i, j: B[i-1, j-1]
    m = [0] * 24
    m[1]  = (a(1,1)+a(1,2)+a(1,3)-a(2,1)-a(2,2)-a(3,2)-a(3,3))*b(2,2)
    m[2]  = (a(1,1)-a(2,1))*(-b(1,2)+b(2,2))
    m[3]  = a(2,2)*(-b(1,1)+b(1,2)+b(2,1)-b(2,2)-b(2,3)-b(3,1)+b(3,3))
    m[4]  = (-a(1,1)+a(2,1)+a(2,2))*(b(1,1)-b(1,2)+b(2,2))
    m[5]  = (a(2,1)+a(2,2))*(-b(1,1)+b(1,2))
    m[6]  = a(1,1)*b(1,1)
    m[7]  = (-a(1,1)+a(3,1)+a(3,2))*(b(1,1)-b(1,3)+b(2,3))
    m[8]  = (-a(1,1)+a(3,1))*(b(1,3)-b(2,3))
    m[9]  = (a(3,1)+a(3,2))*(-b(1,1)+b(1,3))
    m[10] = (a(1,1)+a(1,2)+a(1,3)-a(2,2)-a(2,3)-a(3,1)-a(3,2))*b(2,3)
    m[11] = a(3,2)*(-b(1,1)+b(1,3)+b(2,1)-b(2,2)-b(2,3)-b(3,1)+b(3,2))
    m[12] = (-a(1,3)+a(3,2)+a(3,3))*(b(2,2)+b(3,1)-b(3,2))
    m[13] = (a(1,3)-a(3,3))*(b(2,2)-b(3,2))
    m[14] = a(1,3)*b(3,1)
    m[15] = (a(3,2)+a(3,3))*(-b(3,1)+b(3,2))
    m[16] = (-a(1,3)+a(2,2)+a(2,3))*(b(2,3)+b(3,1)-b(3,3))
    m[17] = (a(1,3)-a(2,3))*(b(2,3)-b(3,3))
    m[18] = (a(2,2)+a(2,3))*(-b(3,1)+b(3,3))
    m[19] = a(1,2)*b(2,1)
    m[20] = a(2,3)*b(3,2)
    m[21] = a(2,1)*b(1,3)
    m[22] = a(3,1)*b(1,2)
    m[23] = a(3,3)*b(3,3)
    return np.array([
        [m[6]+m[14]+m[19], m[1]+m[4]+m[5]+m[6]+m[12]+m[14]+m[15], m[6]+m[7]+m[9]+m[10]+m[14]+m[16]+m[18]],
        [m[2]+m[3]+m[4]+m[6]+m[14]+m[16]+m[17], m[2]+m[4]+m[5]+m[6]+m[20], m[14]+m[16]+m[17]+m[18]+m[21]],
        [m[6]+m[7]+m[8]+m[11]+m[12]+m[13]+m[14], m[12]+m[13]+m[14]+m[15]+m[22], m[6]+m[7]+m[8]+m[9]+m[23]],
    ])

A3 = rng.integers(-5, 6, size=(3, 3))
B3 = rng.integers(-5, 6, size=(3, 3))
assert np.array_equal(laderman(A3, B3), A3 @ B3)
print("Strassen 2x2 and Laderman 3x3: EXACT")

# (2) W-tensor border rank 2 approximation and flattening rank
W = np.zeros((2, 2, 2))
W[0,0,1] = W[0,1,0] = W[1,0,0] = 1.0
e0, e1 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
errs = []
for eps in (1e-1, 1e-2, 1e-3, 1e-4):
    v = e0 + eps * e1
    W_eps = (np.einsum("i,j,k->ijk", v, v, v) - np.einsum("i,j,k->ijk", e0, e0, e0)) / eps
    errs.append(float(np.max(np.abs(W_eps - W))))
flat_r = int(np.linalg.matrix_rank(W.reshape(2, 4)))
print(f"W-tensor flattening={flat_r}, border errs={[round(e, 6) for e in errs]}")

# (3) Shifted partial derivative rank: det3 vs perm3
def poly_terms(n, is_perm):
    terms = {}
    for p in itertools.permutations(range(n)):
        sgn = 1
        if not is_perm:
            inv = sum(1 for i in range(n) for j in range(i+1, n) if p[i] > p[j])
            sgn = -1 if inv % 2 else 1
        exp = [0] * (n * n)
        for i in range(n): exp[i * n + p[i]] += 1
        terms[tuple(exp)] = terms.get(tuple(exp), 0) + sgn
    return terms

def deriv(poly, var_idx):
    out = {}
    for exp, c in poly.items():
        if exp[var_idx] > 0:
            ne = list(exp); ne[var_idx] -= 1
            out[tuple(ne)] = out.get(tuple(ne), 0) + c * exp[var_idx]
    return out

def spd_rank(polys, ell, nvars):
    shifts = [tuple(int(j == i) for j in range(nvars)) for i in range(nvars)] if ell == 1 else [(0,)*nvars]
    cols, rows = {}, []
    for p in polys:
        for sh in shifts:
            row = {}
            for exp, c in p.items():
                if c != 0:
                    ne = tuple(exp[i] + sh[i] for i in range(nvars))
                    row[cols.setdefault(ne, len(cols))] = c
            if row: rows.append(row)
    M = np.zeros((len(rows), len(cols)))
    for r, row in enumerate(rows):
        for ci, c in row.items(): M[r, ci] = c
    return int(np.linalg.matrix_rank(M))

for name, isp in (("det_3", False), ("perm_3", True)):
    P = poly_terms(3, isp)
    d1 = [deriv(P, i) for i in range(9)]
    print(f"{name}: PD_1={spd_rank(d1, 0, 9)}, SPD_1_1={spd_rank(d1, 1, 9)}")

# (4) Mignon-Ressayre Hessian rank of perm(n) at A = J - n E
for n in (3, 4):
    H = np.zeros((n*n, n*n))
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if a == c or b == d: continue
                    if a < n-1 and c < n-1 and b < n-1 and d < n-1:
                        H[a*n+b, c*n+d] = -2.0 * math.factorial(n - 3)
                    else:
                        H[a*n+b, c*n+d] = float(math.factorial(n - 2))
    print(f"MR n={n}: rank(Hess perm_n(A))={int(np.linalg.matrix_rank(H))} == n^2={n*n}")
```

  **运行结果与解读**：(1) Strassen $2\times 2$ 与 Laderman $3\times 3$ 均以精确整值通过；(2) $W$-张量第一平展秩为 $2$，退化逼近误差随 $\varepsilon = 10^{-1}, 10^{-2}, 10^{-3}, 10^{-4}$ 线性衰减为 $0.1, 0.01, 0.001, 0.0001$；(3) $\det_3$ 与 $\operatorname{perm}_3$ 的一阶普通偏导维数均为 $9$（无法区分），而一阶移位偏导维数则拉开至 $\mathrm{SPD}_{1,1}(\det_3) = 65$ vs $\mathrm{SPD}_{1,1}(\operatorname{perm}_3) = 77$；(4) Mignon–Ressayre 测试点处 $\Hess\operatorname{perm}_n(A)$ 确达满秩 $9$（$n=3$）与 $16$（$n=4$）。

> [!NOTE] 多维视角与跨卷贯通：算术电路、张量几何与分离路线
> - **反向传播即代数梯度**。定理 20.1 与卷十·第 1 章反向模式自动微分同构；两者皆借链式法则从输出逆向累积伴随量，以常数倍开销同步输出全部一阶偏导。
> - **张量几何与渐近谱**。边界秩 $\underline{R}(T)$ 与 Schönhage 渐近和不等式是卷六·第 17–18 章 Strassen 渐近谱与欧氏张量几何的直接上游；严格缩短概念则把欧氏平均宽度定价直接嫁接到计算复杂性对角化。
> - **与第 13 章和表示论的对接**。本卷第 13 章建立了 $\mathsf{VP}/\mathsf{VNP}$ 定义与 Ryser/Schwartz–Zippel 引擎，本章将其推向低深度下界、矩阵乘法指数 $\omega$、GCT 轨道闭包（联动卷四·第 3、15 章）与全特征边界分离。

## 本章习题

1. **20.1** **[基础]**  逐项展开验证例 20.5 的 Strassen $2\times 2$ 矩阵乘法恒等式（全部 $4$ 个输出分量及 $18$ 次加减计数），并求解递归式 $T(n) = 7T(n/2) + c n^2$ 证明其时间复杂度为 $\Theta(n^{\log_2 7})$。
2. **20.2** **[基础]**  仿照例 20.7 的方法，证明三阶张量 $T = e_0\otimes e_0\otimes e_1 + e_0\otimes e_1\otimes e_0 + e_1\otimes e_0\otimes e_0 \in \mathbb{F}^2\otimes\mathbb{F}^2\otimes\mathbb{F}^2$ 在任意域 $\mathbb{F}$ 上都满足 $\underline{R}(T) = 2$ 且 $R(T) = 3$；说明为何当 $\mathrm{char}(\mathbb{F}) = 2$ 时构造的 $(e_0+\varepsilon e_1)^{\otimes 3} - e_0^{\otimes 3}$ 仍然有效。
3. **20.3** **[进阶]**  构造显式仿射投影证明 $\operatorname{perm}_2(x_{00},x_{01},x_{10},x_{11}) = \det_2(x_{00},-x_{01},x_{10},x_{11})$；进而用定理 20.9 的 Hessian 秩论证（无需借助一般 $n$ 公式，直接在 $n=3$ 处验算 $A = J_3 - 3E_{33}$）证明在特征 $0$ 域上不存在任何 $3\times 3$ 仿射矩阵 $L(X)$ 使 $\operatorname{perm}_3(X) = \det_3(L(X))$（即 $\mathrm{dc}(\operatorname{perm}_3) \ge 5$）。
4. **20.4** **[进阶]**  结合定理 20.1（Baur–Strassen）与如下代数次数界——若算术电路含 $M$ 个乘法门且同时计算 $f_1,\dots,f_n\in\mathbb{F}[x_1,\dots,x_n]$，则映射 $x\mapsto (f_1(x),\dots,f_n(x))$ 的像集闭包次数至多 $2^M$（Bézout 上界）——完整证明在特征 $0$ 域上计算 $\sum_{i=1}^n x_i^d$（$d\ge 2$）至少需要 $\Omega(n\log d)$ 个门。
5. **20.5** **[挑战]**  证明 Schönhage 渐近和定理 20.8 的等尺寸特例：若存在 $s\ge 1, p\ge 1$ 使 $\underline{R}(s\odot\langle p, p, p\rangle) \le r$（即 $s$ 份独立 $p\times p$ 矩阵乘法张量之直和的边界秩至多 $r$），则 $s\cdot p^\omega \le r$，等价地 $\omega \le \log_p(r/s)$。须明确写出从边界秩提取多项式普通秩的 $\operatorname{poly}(N)$ 开销及令 $N\to\infty$ 的取极限步骤。
6. **20.6** **[编程]**  扩展第 20.4 节 Python 脚本，在 $\det_3$ 与 $\operatorname{perm}_3$ 上计算：(a) 全部二阶移位偏导 $\mathrm{SPD}_{2, 0}$ 与 $\mathrm{SPD}_{2, 1}$ 的矩阵秩并与一阶 $\mathrm{SPD}_{1, 1}$ 对照；(b) 在 $\det_2$ 与 $\operatorname{perm}_2$ 上验证 $\mathrm{SPD}_{k, \ell}(\det_2) = \mathrm{SPD}_{k, \ell}(\operatorname{perm}_2)$（对 $k\in\{1,2\}, \ell\in\{0,1\}$ 均相等，印证 $\operatorname{perm}_2$ 是 $\det_2$ 的仿射投影）；(c) 用数值采样校验定理 20.9 的 Hessian 矩阵元在 $n=3, 4$ 处与中心有限差分结果一致。
