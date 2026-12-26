# 第 11 章 描述集合论：Borel/射影层级与决定性公理

> [!TIP] 用可定义复杂度刻画实数子集的正则性
> 经典测度论与拓扑学（卷三第 2、4 章）中，选择公理制造出 Vitali 不可测集与缺乏 Baire 性质的集合。描述集合论（descriptive set theory）转而研究 Polish 空间中*可明确定义*的子集：从 Borel 集、解析集 $\boldsymbol{\Sigma}^1_1$ 攀登到射影层级 $\boldsymbol{\Sigma}^1_n / \boldsymbol{\Pi}^1_n$。核心发现是：Borel 与解析集在 ZFC 内即满足全部良好正则性；高阶射影集的正则性却独立于 ZFC（在 $V=L$ 中失败，而在无穷多 Woodin 基数与决定性公理 AD 下全面成立）。

## 11.1 Polish 空间、Borel 层级与解析集

### 11.1.1 Baire 空间、Cantor 空间与超限 Borel 层级

称拓扑空间 $X$ 为 **Polish 空间**，若其可分且可完全度量化（即存在生成该拓扑的完备度量）。除 ${\mathbb{R}}$ 与 $[0,1]$ 外，描述集合论的两大原型空间是：

- **Baire 空间** $\omega^\omega$：自然数序列空间配以乘积离散拓扑，基本开集形如 $N_s\coloneqq\{x\in\omega^\omega : s\subset x\}$（$s\in\omega^{<\omega}$）；$\omega^\omega$ 同胚于无理数空间 ${\mathbb{R}}\setminus{\mathbb{Q}}$；
- **Cantor 空间** $2^\omega$：紧致完全不连通的二元序列空间。

任意非空 Polish 空间皆是 $\omega^\omega$ 的连续像；且 Baire 空间中的每个闭集 $F\subseteq\omega^\omega$ 恰等于某修剪树（无死胡同节点）$T\subseteq\omega^{<\omega}$ 的全体无限分枝集 $[T]\coloneqq\{x\in\omega^\omega : \forall n,\,x\upharpoonright n\in T\}$（习题 11.1）。

在任意 Polish 空间 $X$ 上，按超限递归 $1\le\alpha<\omega_1$ 定义黑体 **Borel 层级**（boldface Borel hierarchy）：

- $\boldsymbol{\Sigma}^0_1(X) \coloneqq$ 全部开集；$\boldsymbol{\Pi}^0_\alpha(X) \coloneqq \{X\setminus A : A\in\boldsymbol{\Sigma}^0_\alpha(X)\}$；
- 对 $\alpha>1$，$\boldsymbol{\Sigma}^0_\alpha(X) \coloneqq \bigl\{\bigcup_{n<\omega} A_n : \forall n,\, A_n\in\bigcup_{\beta<\alpha}\boldsymbol{\Pi}^0_\beta(X)\bigr\}$；
- $\boldsymbol{\Delta}^0_\alpha(X) \coloneqq \boldsymbol{\Sigma}^0_\alpha(X)\cap\boldsymbol{\Pi}^0_\alpha(X)$。

全体 Borel 集满足 $\mathbf{B}(X) = \bigcup_{1\le\alpha<\omega_1}\boldsymbol{\Sigma}^0_\alpha(X)$。对每个不可数 Polish 空间 $X$ 与每个 $1\le\alpha<\omega_1$，均可构造在 $2^\omega\times X$（或 $\omega^\omega\times X$）中的通用 $\boldsymbol{\Sigma}^0_\alpha$ 集合 $U_\alpha$（即一切 $\boldsymbol{\Sigma}^0_\alpha(X)$ 集合皆形如截面 $(U_\alpha)_c$），经 Cantor 对角线论证立即推出层级**严格递增**：$\boldsymbol{\Sigma}^0_\alpha(X)\neq\boldsymbol{\Pi}^0_\alpha(X)$ 且 $\boldsymbol{\Sigma}^0_\alpha(X)\subsetneq\boldsymbol{\Delta}^0_{\alpha+1}(X)$。

### 11.1.2 解析集、Lusin 第一分离与 Suslin 定理

称 Polish 空间 $X$ 的子集 $A$ 为**解析集**（analytic set），记作 $A\in\boldsymbol{\Sigma}^1_1(X)$，若 $A=\emptyset$ 或 $A$ 为 $\omega^\omega$ 的连续像（等价地：存在闭集 $F\subseteq X\times\omega^\omega$ 使 $A=\operatorname{proj}_X(F)$，亦等价于通过 **Suslin 方案** $\mathcal{A}(\{F_s\}_{s\in\omega^{<\omega}}) = \bigcup_{x\in\omega^\omega}\bigcap_{n<\omega} F_{x\upharpoonright n}$ 由闭集生成）。所有 Borel 集皆为解析集；然而历史上 Lebesgue 曾误以为“Borel 集的投影仍是 Borel 集”，Suslin（1917）发现 $\boldsymbol{\Sigma}^1_1(\omega^\omega)\setminus\mathbf{B}(\omega^\omega)\neq\emptyset$（习题 11.3），由此催生了解析集理论。

> [!IMPORTANT] 定理 11.1（Lusin 第一分离定理）
> 设 $X$ 为 Polish 空间，$A, B\in\boldsymbol{\Sigma}^1_1(X)$ 且 $A\cap B=\emptyset$。则存在 Borel 集 $C\in\mathbf{B}(X)$ 分离二者，即 $A\subseteq C$ 且 $C\cap B=\emptyset$。

**证明.** 若 $A=\emptyset$ 取 $C=\emptyset$，若 $B=\emptyset$ 取 $C=X$。否则写为连续像 $A=f[\omega^\omega]$ 与 $B=g[\omega^\omega]$（$f,g:\omega^\omega\to X$ 连续）。称一对集合 $(P,Q)$ 为*Borel 不可分离的*，若不存在 Borel 集 $C$ 使 $P\subseteq C$ 且 $C\cap Q=\emptyset$。

  先验观察：若 $P=\bigcup_{m<\omega} P_m$、$Q=\bigcup_{n<\omega} Q_n$ 且 $(P,Q)$ 是 Borel 不可分离的，则必存在一对 $(m,n)$ 使 $(P_m,Q_n)$ 仍 Borel 不可分离。否则对每对 $(m,n)$ 存在 Borel 集 $C_{m,n}$ 分离 $P_m$ 与 $Q_n$，则 $C\coloneqq\bigcup_{m<\omega}\bigcap_{n<\omega} C_{m,n}$ 仍是 Borel 集且 $P\subseteq C$、$C\cap Q=\emptyset$，矛盾。

  反设 $(A,B)$ 是 Borel 不可分离的。利用上述观察递归构造无限序列 $x, y\in\omega^\omega$，使对每个 $k<\omega$，$(f[N_{x\upharpoonright k}], g[N_{y\upharpoonright k}])$ 均 Borel 不可分离（从 $k=0$ 处的 $(A,B)$ 出发，每步分解 $N_s=\bigcup_{m<\omega} N_{s^\frown m}$）。因 $A\cap B=\emptyset$，故 $f(x)\neq g(y)$；由 $X$ 为 Hausdorff 空间，取不相交开邻域 $U\ni f(x)$ 与 $V\ni g(y)$。由 $f,g$ 连续，存在足够大的 $k<\omega$ 使得 $f[N_{x\upharpoonright k}]\subseteq U$ 且 $g[N_{y\upharpoonright k}]\subseteq V$。于是开集（故 Borel 集）$U$ 分离 $f[N_{x\upharpoonright k}]$ 与 $g[N_{y\upharpoonright k}]$，矛盾。 $\blacksquare$

> [!IMPORTANT] 推论 11.2（Suslin 定理）
> 在任意 Polish 空间 $X$ 中，双解析集恰好等于 Borel 集：$\boldsymbol{\Delta}^1_1(X) \coloneqq \boldsymbol{\Sigma}^1_1(X)\cap\boldsymbol{\Pi}^1_1(X) = \mathbf{B}(X)$。

**证明.** 若 $A\in\boldsymbol{\Delta}^1_1(X)$，则 $A$ 与 $X\setminus A$ 均为两两不交的 $\boldsymbol{\Sigma}^1_1(X)$ 集合；由定理 11.1 取 Borel 集 $C$ 使 $A\subseteq C$ 且 $C\cap(X\setminus A)=\emptyset$，即得 $A=C\in\mathbf{B}(X)$。反向由 $\mathbf{B}(X)\subseteq\boldsymbol{\Sigma}^1_1(X)$ 及 Borel 对补封闭给出。 $\blacksquare$

此外，所有解析集 $\boldsymbol{\Sigma}^1_1(X)$ 在 ZFC 内均满足三大**正则性**：普遍 Lebesgue 可测、具有 Baire 性质（与某开集之对称差为贫集），以及完美集性质（不可数则必含同胚于 $2^\omega$ 的闭子集，故满足局部连续统假设，无反例基数 $\aleph_1 < 2^{\aleph_0}$）。

## 11.2 射影层级、树结构与一致化

从 Borel 集出发交替施加投影与取补，定义**射影层级**（projective hierarchy）：

$$
\boldsymbol{\Sigma}^1_1 = \text{解析集},\qquad \boldsymbol{\Pi}^1_n = \{X\setminus A : A\in\boldsymbol{\Sigma}^1_n\},\qquad \boldsymbol{\Sigma}^1_{n+1} = \{\operatorname{proj}_X(B) : B\in\boldsymbol{\Pi}^1_n(X\times\omega^\omega)\},
$$

并记 $\boldsymbol{\Delta}^1_n \coloneqq \boldsymbol{\Sigma}^1_n\cap\boldsymbol{\Pi}^1_n$。若将底层开集限定为可计算枚举开集（即不使用任意实参数），则得到与可计算性理论（第 13 章）紧密相连的**光面层级**（lightface / effective hierarchy）$\Sigma^1_n, \Pi^1_n, \Delta^1_n$，并有 **Kleene 范式**：$A\in\Pi^1_1 \iff \exists$ 可计算树映射 $x\mapsto T_x$ 使 $x\in A \iff T_x$ 良基（即 $\Pi^1_1$ 完备集由全体良序编码 $\mathrm{WO}\subseteq\omega^\omega$ 刻画）。

**一致化**（uniformization）问：给定平面子集 $P\subseteq X\times Y$，能否在同一复杂度类内挑出一张函数图像 $P^*\subseteq P$ 覆盖相同投影 $\operatorname{proj}_X(P^*)=\operatorname{proj}_X(P)$？通过良基树上的秩函数（**量阶**，scale 性质），**Kondô 一致化定理**在 ZFC 内证明：每个 $\boldsymbol{\Pi}^1_1$ 集合（进而每个 $\boldsymbol{\Sigma}^1_2$ 集合）均可被某个 $\boldsymbol{\Pi}^1_1$（分别 $\boldsymbol{\Sigma}^1_2$）集合一致化。

然而到达第 2 层 $\boldsymbol{\Delta}^1_2$ 与 $\boldsymbol{\Sigma}^1_2$ 时，ZFC 便再也无法断言正则性：在 Gödel 可构造宇宙 $V=L$ 中，第 8 章的典范良序 $<_L$ 限制到实数上是一个 $\Delta^1_2$ 良序关系，据此利用 Fubini 论证立得存在**不可测**的 $\Delta^1_2$ 实数集（以及缺乏完美集性质的不可数 $\Pi^1_1$ 集）。相反，大基数或决定性公理却让全部射影集重获完美正则性。

## 11.3 无限博弈、Borel 决定性与 AD

### 11.3.1 Gale–Stewart 博弈与 Martin Borel 决定性定理

给定报酬集 $A\subseteq\omega^\omega$，定义二人完全信息无限博弈 $G(A)$：玩家 I 与玩家 II 交替选取自然数 $a_0, a_1, a_2, \dots\in\omega$（I 选偶数位，II 选奇数位），形成无限序列 $x=(a_0,a_1,\dots)\in\omega^\omega$。若 $x\in A$ 则 I 胜，否则 II 胜。称**策略**（strategy）为把已走有限历史映射为下一步动作的函数；若存在必胜策略（无论对手如何出招均获胜），称博弈 $G(A)$（或集合 $A$）是**决定的**（determined）。

**Gale–Stewart 定理**（1953）证明：一切开集与闭集均为决定的（习题 11.2）。在此基础上，Martin 完成了纯 ZFC 内最具技巧性的定理之一：

> [!IMPORTANT] 定理 11.3（Martin Borel 决定性定理, 1975）
> 在 ZFC 中，Baire 空间 $\omega^\omega$ 的每个 Borel 子集 $A\in\mathbf{B}(\omega^\omega)$ 都是决定的。

**证明主干（覆盖解开法 Unraveling）.** 在任意修剪树 $T\subseteq\omega^{<\omega}$ 上定义博弈 $G(T, A)$（$A\subseteq[T]$）。称一个三元组 $(T^*, \pi, \varphi)$ 为 $G(T, A)$ 的**覆盖**（covering），若：(i) $T^*$ 为新树，$\pi:T^*\to T$ 保长单调（诱导出连续映射 $\pi:[T^*]\to[T]$）；(ii) $\varphi$ 将 $T^*$ 上的策略拉回为 $T$ 上的策略，满足若 $\sigma^*$ 为某方在 $T^*$ 中的策略且对手在 $T$ 中按任一合法对局对抗，均存在 $T^*$ 中对应局使 $\pi$ 投影一致。关键特性：*若 $G(T^*, \pi^{-1}(A))$ 决定，则 $G(T, A)$ 亦决定*。

  构造所谓 *$k$-覆盖*（$k\in\omega$）：强制要求 $\pi$ 在前 $k$ 层是同构（不改动前 $k$ 步），且只要某方承诺将来进入闭集 $F$（或避开开集 $U$），它就在展开树 $T^*$ 的第 $k+1$ 步额外披露“一棵承诺子树”（保证未来全盘走在该闭集内，或由对手提供有限步反证）。核心引理：对任何闭集 $F\subseteq[T]$ 与任意 $k<\omega$，存在 $G(T,F)$ 的一个 $k$-覆盖 $(T^*,\pi,\varphi)$ 使得 $\pi^{-1}(F)$ 在 $[T^*]$ 中竟是**既开又闭的**（clopen）。

  按 Borel 层级 $\alpha<\omega_1$ 超限归纳证明“一切 $\boldsymbol{\Sigma}^0_\alpha$ 博弈均可被解开成既开又闭的博弈”：基本步 $\alpha=1$ 由闭集补集给出；极限与可数并步取可数列 $(T^*_n, \pi_n, \varphi_n)$ 的逆向极限（由于第 $n$ 层覆盖保证前 $k+n$ 层不变，逆向极限树良好定义），此时 $\pi^{-1}(A)$ 成为开集，再用一次核心引理即变为既开又闭。最终，任意 Borel 集 $A$ 被一个 $k$-覆盖解开为既开又闭集合 $\pi^{-1}(A)$，而既开又闭博弈显然是开博弈从而由 Gale–Stewart 定理决定，拉回即得 $G(T, A)$ 决定。 $\blacksquare$

### 11.3.2 决定性公理（AD）与二分定理

**决定性公理**（Axiom of Determinacy, **AD**）断言：$\omega^\omega$ 的*每一个*子集都是决定的。如习题 11.5 所示，在 ZF 之上 AD 推出全部实数子集皆 Lebesgue 可测、具有 Baire 性质与完美集性质，并且 $\omega$ 与 ${\mathbb{R}}$ 上不存在任何自由超滤子——因此 AD 与完全选择公理 AC 直接矛盾（但与依赖选择 DC 协调，可存于 $L({\mathbb{R}})$ 内）。

借助 Martin–Steel 与 Woodin 的里程碑工作，决定性公理与大基数建立了精确等相容桥梁：

$$
\mathrm{Con}\bigl(\mathrm{ZFC} + \text{无穷多 Woodin 基数}\bigr) \;\iff\; \mathrm{Con}\bigl(\mathrm{ZF} + \mathrm{AD}\bigr).
$$

只要求所有射影集决定，便得到**射影决定性**（PD）。其相容性强度对应于对每个 $n\in{\mathbb{N}}$ 各取一条“存在 $n$ 个 Woodin 基数”所成的公理模式。在 PD 下，所有射影集都具有普遍可测性、Baire 性质和完美集性质。对每个 $k\ge 0$，$\boldsymbol{\Pi}^1_{2k+1}$ 与 $\boldsymbol{\Sigma}^1_{2k+2}$ 中的关系都可在各自的复杂度类内一致化。

最后，现代描述集合论深入研究了 Polish 空间上的 **Borel 等价关系**（与卷三第 19 章遍历论和算子代数紧扣）：**Silver 二分定理**指出，任何 $\boldsymbol{\Pi}^1_1$（特别地 Borel）等价关系 $E$ 要么至多有 $\aleph_0$ 个等价类，要么存在一个不可数完美集 $P\subseteq X$ 使两两不同点 $E$-不等价（记作 $\mathrm{id}_{2^\omega}\le_B E$）；更精细的 **Glimm–Effros 二分定理**刻画了何种 Borel 等价关系是“光滑的”（可用实数作完全不变量分类），恰好以 Cantor 空间上的尾等价关系 $E_0$ 为唯一极小障碍。

## 11.4 代码：有限博弈树与 Kleene–Brouwer 序

下面 Python 脚本实现：(1) 有限深度 Gale–Stewart 博弈树的极小极大逆向归纳与必胜策略提取；(2) 有限树上的 **Kleene–Brouwer 线性序**（$<_{\mathrm{KB}}$：真扩展在前，否则按首个不同位置数值从小到大）构造器与拓扑良基性检验。

```python
# Finite Gale-Stewart game solver (backward induction)
# Players alternate choosing moves from {0, 1}; Player I moves at even depth.
def solve_game(depth, win_set_I):
    # win-set-I: set of bitstrings of length `depth` where Player I wins
    memo = {}
    strat = {}
    def minimax(hist):
        if len(hist) == depth:
            return hist in win_set_I
        if hist in memo:
            return memo[hist]
        is_I = (len(hist) % 2 == 0)
        if is_I:
            for m in ("0", "1"):
                if minimax(hist + m):
                    memo[hist] = True
                    strat[hist] = m
                    return True
            memo[hist] = False
            return False
        else:
            for m in ("0", "1"):
                if not minimax(hist + m):
                    memo[hist] = False
                    strat[hist] = m
                    return False
            memo[hist] = True
            return True
    winner = "I" if minimax("") else "II"
    return winner, strat

# Example: depth-4 game where I wins iff count of '1' is 2 (balanced)
win_I = {format(i, "04b") for i in range(16) if format(i, "04b").count("1") == 2}
winner, strat = solve_game(4, win_I)
print(f"Balanced depth-4 game winner: Player {winner}; sample move at '': {strat.get('')}")

# Kleene-Brouwer linear order on finite sequences (trees)
# s <-{KB} t iff t is a proper prefix of s, OR at the first differing index i, s[i] < t[i]
from functools import cmp_to_key

def kb_cmp(s, t):
    if s == t:
        return 0
    if len(s) > len(t) and s[:len(t)] == t:
        return -1  # proper extension is smaller in KB order
    if len(t) > len(s) and t[:len(s)] == s:
        return 1
    for a, b in zip(s, t):
        if a != b:
            return -1 if a < b else 1
    return 0

tree_nodes = [(), (0,), (1,), (0, 0), (0, 1), (1, 0)]
kb_sorted = sorted(tree_nodes, key=cmp_to_key(kb_cmp))
print("Kleene-Brouwer order:", kb_sorted)
```

## 本章习题

1. **11.1** **[基础]**  证明：Baire 空间 $\omega^\omega$ 的子集 $F$ 是闭集，当且仅当存在修剪树 $T\subseteq\omega^{<\omega}$ 使得 $F = [T] \coloneqq \{x\in\omega^\omega : \forall n,\,x\upharpoonright n\in T\}$。
2. **11.2** **[基础]**  完整证明 Gale–Stewart 开/闭博弈决定性定理：若 $A\subseteq\omega^\omega$ 是开集（或闭集），则博弈 $G(A)$ 必有一方拥有必胜策略。
3. **11.3** **[进阶]**  构造 $\omega^\omega\times\omega^\omega$ 上的通用解析集 $U\in\boldsymbol{\Sigma}^1_1(\omega^\omega\times\omega^\omega)$（使得任意 $A\in\boldsymbol{\Sigma}^1_1(\omega^\omega)$ 均等于某截面 $U_c$），并由此用对角线法严格证明 $\boldsymbol{\Sigma}^1_1(\omega^\omega)\setminus\mathbf{B}(\omega^\omega)\neq\emptyset$。
4. **11.4** **[进阶]**  在 Baire 空间 $\omega^\omega$ 的 Banach–Mazur 博弈 $G^{**}(A)$ 中，玩家 I 与 II 交替给出严格延伸的有限序列 $s_0\subsetneq s_1\subsetneq s_2\subsetneq\cdots$，最终确定唯一序列 $x=\bigcup_n s_n\in\omega^\omega$，II 胜当且仅当 $x\in A$。证明：玩家 II 在 $G^{**}(A)$ 中有必胜策略，当且仅当 $A$ 是**来集**（comeager，即包含某个稠密 $G_\delta$ 子集）。
5. **11.5** **[挑战]**  证明在 $\mathrm{ZF}+\mathrm{AD}$ 下：(a) $\omega$ 上不存在任何非主（自由）超滤子（进而 ${\mathbb{R}}$ 上也不存在任何非主超滤子）；(b) 解释并证明 AD 保证任意 $A\subseteq\omega^\omega$ 具有 Baire 性质且 ${\mathbb{R}}$ 上不存在 Vitali 不可测集（提示：(a) 将 $\mathcal{P}(\omega)$ 视为 $2^\omega$ 利用比特翻转 $x\mapsto\mathbf{1}-x$ 与 Baire 零一律；将 ${\mathbb{R}}$ 上非主超滤子按有界区间/二分逼近前推到 $\omega$）。
6. **11.6** **[编程]**  编写 Python 脚本检验有限有向树（允许输入含环图作为非法非良基输入）的 Kleene–Brouwer 线性序构造：验证真延伸总排在前缀之前，且对于任意不含无限下降链的有限树，其 KB 序满足传递性与反对称性；再通过注入一条回边检验非良基环检测。
