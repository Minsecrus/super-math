# 第 13 章 图灵度、算术/解析层级与逆向数学五大系统

> [!TIP] 测定经典数学定理各自所需的最小公理强度
> 在卷九·第 10 章停机问题不可判定性之上，可计算性理论进一步剖析不可解集之间的精细度结构（Post 问题、Friedberg–Muchnik 有限伤害优先法与 Jockusch–Soare 低基定理）。在此根基上，**逆向数学**（reverse mathematics）反其道而行之：固定弱基理论 $\mathrm{RCA}_0$，将分析、拓扑、代数与组合定理一一精确校准到“五大基准系统”（$\mathrm{RCA}_0 < \mathrm{WKL}_0 < \mathrm{ACA}_0 < \mathrm{ATR}_0 < \Pi^1_1\text{-}\mathrm{CA}_0$）及超出线性序列的逆向数学“动物园”中。

## 13.1 算术层级、图灵跳跃与优先法

### 13.1.1 Post 定理与图灵跳跃

自然数子集 $A\subseteq{\mathbb{N}}$ 称为**可计算枚举的**（c.e.），若 $A$ 为某图灵机的定义域（$\Sigma^0_1$ 集）。借助交错量词定义**算术层级**：$\Sigma^0_0=\Pi^0_0=\Delta^0_0$ 为可计算集；$\Sigma^0_{n+1}$ 为 $\exists y\,R(\vec x, y)$（$R\in\Pi^0_n$）；$\Pi^0_{n+1}$ 为其补集；$\Delta^0_n\coloneqq\Sigma^0_n\cap\Pi^0_n$。对任意神谕 $A\subseteq{\mathbb{N}}$，定义其**图灵跳跃**（Turing jump）：

$$
A' \;\coloneqq\; \{e\in{\mathbb{N}} : \Phi_e^A(e)\downarrow\},
$$

并递推记 $\emptyset^{(0)}=\emptyset,\,\emptyset^{(n+1)}=(\emptyset^{(n)})'$。著名的 **Post 定理**精确连接了算术层级与图灵归约 $\le_T$：

$$
A\in\Sigma^0_{n+1} \iff A\le_1 \emptyset^{(n+1)}\;(\text{对 }n\ge 0\text{ 更是 }\Sigma^0_{n+1}\text{ 相对 }\emptyset^{(n)}\text{ c.e.}),\qquad
  A\in\Delta^0_{n+1} \iff A\le_T \emptyset^{(n)}.
$$

### 13.1.2 Post 问题、Friedberg–Muchnik 定理与低基定理

Post（1944）提问：是否存在非可计算且严格低于停机问题的 c.e. 集合（即 $\emptyset <_T A <_T \emptyset'$）？Friedberg（1957）与 Muchnik（1956）独立发明**有限伤害优先法**（finite-injury priority method）给出了肯定回答，同时造出一对图灵不可比的 c.e. 集：

> [!IMPORTANT] 定理 13.1（Friedberg–Muchnik 定理）
> 存在两个可计算枚举集合 $A, B\subseteq{\mathbb{N}}$，使得 $A\not\le_T B$ 且 $B\not\le_T A$（从而自动有 $\emptyset <_T A, B <_T \emptyset'$）。

**构造与伤害上界.** 按优先顺序排列无穷多需求 $R_0 > R_1 > R_2 > \cdots$：

$$
R_{2e} : A \neq \Phi_e^B,\qquad R_{2e+1} : B \neq \Phi_e^A.
$$

  按阶段 $s=0,1,2,\dots$ 逐步枚举 $A_s, B_s$（初值皆空），为每个需求维护一个**见证元** $x_k(s)$（初始未定）与一个**约束值**（restraint）$r_k(s)$（初始为 $0$）。阶段 $s+1$ 选取下标最小（优先级最高）且*需要关注*的需求 $R_k$：

- 若 $x_k(s)$ 未定义，取一个高于此前一切出现过数字与约束值的全新大数设为 $x_k(s+1)$；
- 若 $x_k(s)$ 已定义且 $x_k(s)\notin A_s$（设 $k=2e$），运行神谕计算 $\Phi_{e,s}^{B_s}(x_k(s))$；若在 $s$ 步内停机且输出 $0$，则令 $R_k$ **行动**：将 $x_k(s)$ 枚举入 $A_{s+1}$，将约束 $r_k(s+1)$ 设为此次计算查询 $B_s$ 的最大下标加 $1$（即 use 值），以冻结 $B$ 在该段上的变化；并**伤害**所有低优先级需求 $R_j$（$j>k$），清除它们的见证元与约束（置 $r_j=0$）。（$k=2e+1$ 对称处理 $B$ 与 $A$。）

  *有限伤害引理*（详见习题 13.4）：$R_k$ 至多被伤害 $2^k-1$ 次，从而存在阶段 $s_k$ 使此后不再受伤害，见证元稳定为 $x_k$；此时若 $\Phi_e^B(x_k)\downarrow = 0$ 则必在某阶段将 $x_k$ 放入 $A$ 且受约束保护不再被低优先级修改，故 $A(x_k)=1\neq 0=\Phi_e^B(x_k)$；若 $\Phi_e^B(x_k)$ 不停机或输出非 $0$，则 $x_k$ 永不入 $A$，故 $A(x_k)=0\neq\Phi_e^B(x_k)$。因此全部需求均获满足，且 $A,B$ 显然是 c.e. 集。 $\blacksquare$

此后 **Sacks 密度定理**证明 c.e. 图灵度构成稠密偏序。另一项支撑逆向数学的递归论基石是 **Jockusch–Soare 低基定理**：称集合 $P$ 为**低的**（low），若 $P'\le_T\emptyset'$。低基定理断言：*每一棵无限可计算二元树 $T\subseteq 2^{<\omega}$ 均存在一条低无限路径 $P\in[T]$*（证明按 $e=0,1,\dots$ 递减子树 $T_0\supseteq T_1\supseteq\cdots$：询问 $\Pi^0_1$ 语句“子树 $\{s\in T_e : \Phi_e^s(e)\uparrow\}$ 是否仍无限”，借助 $\emptyset'$ 可判定答案，若无限则收缩到此子树迫使 $\Phi_e^P(e)\uparrow$，否则每个路径均停机故直接决定 $\Phi_e^P(e)\downarrow$）。

## 13.2 二阶算术编码与前两大系统（$\mathrm{RCA}_0, \mathrm{WKL}_0$）

二阶算术语言 $\mathcal{L}_2$ 同时含自然数变量（小写 $n,m,x$）与自然数集合变量（大写 $X,Y,Z$）。全部五大系统均建立在有限基本有序半环公理 $P^-$ 与集合归纳之上，区别在于所允许的**概括公理**（comprehension）$\exists X\,\forall n\,(n\in X\leftrightarrow\varphi(n))$ 复杂度：

- **$\mathrm{RCA}_0$（递归概括公理）**：包含 $\Delta^0_1$-概括（可计算概括）与 $\Sigma^0_1$-归纳模式。它恰好对应“可计算数学”：在 $\mathrm{RCA}_0$ 内可编码有理数 ${\mathbb{Q}}$、实数 ${\mathbb{R}}$（快速收敛 Cauchy 序列）、可分完备度量空间与连续函数（模连续码）。
- **$\mathrm{WKL}_0$（弱 König 引理）**：在 $\mathrm{RCA}_0$ 基础上仅添加一条公理 $\mathrm{WKL}$——*每一棵无限二元树 $T\subseteq 2^{<\omega}$ 必存在一条无限路径*。注意它严格强于 $\mathrm{RCA}_0$（因存在无限可计算二元树无任何可计算路径，见习题 13.1），却对所有 $\Pi^1_1$ 句子相对于 $\mathrm{RCA}_0$ **保守**（**Harrington 定理**：任何 $\mathrm{WKL}_0$ 证出的 $\Pi^1_1$ 语句亦可在 $\mathrm{RCA}_0$ 内证出；证明对 $\mathrm{RCA}_0$ 的任一可数模型反复用树力迫添加路径，扩张成 $\mathrm{WKL}_0$ 的模型而不改变其自然数部分）。

> [!IMPORTANT] 定理 13.2（$\mathrm{WKL}_0$ 经典等价群）
> 在 $\mathrm{RCA}_0$ 之上，下列陈述两两等价于 $\mathrm{WKL}_0$：
>
> 1. Heine–Borel 紧致性：闭区间 $[0,1]$ 的任意可数开覆盖均有有限子覆盖；
> 2. 极值定理：任意 $[0,1]$ 上连续实函数均有界并达到最大值（见习题 13.3）；
> 3. Brouwer 不动点定理：任意 $[0,1]^n$ 到自身的连续映射必有不动点；
> 4. Peano ODE 局部存在定理（回调第 7 章非标准证明与卷三·第 14 章）；
> 5. 可分 Banach 空间上的 Hahn–Banach 延拓定理；
> 6. 任意可数非平凡交换环存在**素理想**（见习题 13.5）。

（值得注意的是，一阶逻辑完备性定理与命题逻辑紧致性亦皆等价于 $\mathrm{WKL}_0$。）

## 13.3 三大强系统与逆向数学“动物园”

高于 $\mathrm{WKL}_0$ 的三大基准系统逐级跃升，几乎囊括了经典分析与代数的核心支柱：

1. **$\mathrm{ACA}_0$（算术概括公理）**：允许任意不含集合量词的一阶公式 $\varphi$ 作概括（等价于对每个集合 $X$ 存在其图灵跳跃 $X'$，在 $\mathrm{RCA}_0$ 上严格强于 $\mathrm{WKL}_0$，证明论序数仍与 PA 相同，为 $\varepsilon_0$）。等价定理：

- 单调有界实数列收敛（习题 13.2）与 Bolzano–Weierstrass 定理；
- Arzelà–Ascoli 定理与一般 König 引理（有限分支，但不要求分支数有预先给定的界）；
- 任意可数域上的可数向量空间都有基、任意可数非平凡交换环存在**极大理想**（注意与素理想 $\mathrm{WKL}_0$ 之精确区分）。相比之下，可数域代数闭包的存在性在 $\mathrm{RCA}_0$ 中已可证，Hilbert 基定理则等价于“$\omega^\omega$ 良序”，不在这五个系统之列。
2. **$\mathrm{ATR}_0$（算术超限递归）**：允许沿任意良序集 $X$ 迭代施加算术概括（证明论序数为第 12 章的 Feferman–Schütte 序数 $\Gamma_0$）。等价定理：任意两良序可比性、Lusin $\boldsymbol{\Sigma}^1_1$ 第一分离定理（第 11 章）、可数阿贝尔 $p$-群 Ulm 分类定理、以及开集（乃至既开又闭集）博弈的决定性。
3. **$\Pi^1_1\text{-}\mathrm{CA}_0$（$\Pi^1_1$-概括公理）**：允许一切 $\Pi^1_1$ 公式（含一个全称集合量词）作概括，是五大系统中最强者（对应可计算树良基性判定）。等价定理：Cantor–Bendixson 闭集分解定理（闭集分解为完美核与可数集之并）、Silver 补分析等价关系定理、每个可数阿贝尔群可拆为可除群与约化群之直和。

五大系统呈现严格的线性强度链：$\mathrm{RCA}_0 < \mathrm{WKL}_0 < \mathrm{ACA}_0 < \mathrm{ATR}_0 < \Pi^1_1\text{-}\mathrm{CA}_0$。然而自 1990 年代起，研究者发现众多自然定理并非落在这条主线上，构成错综复杂的逆向数学“动物园”（RM Zoo）。最著名的代表即二元二色无限 Ramsey 定理 $\mathrm{RT}^2_2$：**Seetapun 定理**证明 $\mathrm{RT}^2_2\not\vdash\mathrm{ACA}_0$（事实上 $\mathrm{RT}^2_2$ 严格弱于 $\mathrm{ACA}_0$），而 **Liu 定理**（2012）证明 $\mathrm{RT}^2_2\not\vdash\mathrm{WKL}_0$（反向亦不成立），故 $\mathrm{RT}^2_2$ 与 $\mathrm{WKL}_0$ 在 $\mathrm{RCA}_0$ 上完全**不可比较**。

## 13.4 代码镜像：优先法伤害模拟器与算术层级分类器

下面 Python 脚本完成两项演示：(1) 模拟 Friedberg–Muchnik 优先法阶段表（对给定模拟神谕动作序列实时统计需求 $R_k$ 受伤次数并检验上界 $\le 2^k-1$）；(2) 实现前束算术公式量词前缀（$\Sigma^0_n / \Pi^0_n$）自动分类器。

```python
# (a) Friedberg-Muchnik finite-injury priority simulation
# We simulate 6 requirements R-0..R-5 where R-k asks for attention when witness ready
def simulate_priority(num_reqs=6):
    witness = [None] * num_reqs
    restraint = [0] * num_reqs
    acted = [False] * num_reqs
    injuries = [0] * num_reqs
    actions = [0] * num_reqs
    next_fresh = 1
    # Synthetic deterministic trigger: each requirement fires once after acquiring witness
    # (worst-case injury cascade when every higher-priority req acts after lower ones)
    def trigger(k, stage):
        nonlocal next_fresh
        if witness[k] is None:
            witness[k] = next_fresh
            next_fresh += 1
        if not acted[k]:
            acted[k] = True
            actions[k] += 1
            restraint[k] = next_fresh + 2
            next_fresh += 3
            for j in range(k + 1, num_reqs):
                if acted[j] or witness[j] is not None:
                    injuries[j] += 1
                witness[j] = None
                restraint[j] = 0
                acted[j] = False

    # Iterative worst-case simulation using binary-tree ordering of actions:
    # A requirement R-k gets injured every time any R-j (j < k) acts after R-k prepares.
    stage = 0
    def run_from(k):
        nonlocal stage
        if k >= num_reqs:
            return
        run_from(k + 1)
        trigger(k, stage)
        stage += 1
        run_from(k + 1)

    run_from(0)
    for k in range(num_reqs):
        bound = (1 << k) - 1
        assert injuries[k] <= bound, f"R_{k} exceeded injury bound: {injuries[k]} > {bound}"
        print(f"R_{k}: actions={actions[k]:2d}, injuries={injuries[k]:2d} (bound 2^{k}-1 = {bound:2d})")

simulate_priority(5)

# (b) Arithmetic hierarchy prenex prefix classifier
def classify_prenex(quants):
    # quants: string of 'E' (exists) and 'A' (forall), e.g. "EAE"
    if not quants:
        return "Delta^0_0 (computable)"
    blocks = [quants[0]]
    for q in quants[1:]:
        if q != blocks[-1]:
            blocks.append(q)
    n = len(blocks)
    kind = "Sigma" if blocks[0] == "E" else "Pi"
    return f"{kind}^0_{n}"

for q in ("", "E", "A", "EA", "AE", "EAE", "AEEAA"):
    print(f"prefix={q!r:8s} -> {classify_prenex(q)}")
```

## 本章习题

1. **13.1** **[基础]**  构造一棵具体的无限可计算二元树 $T\subseteq 2^{<\omega}$（即著名的 Kleene 树，依托一对递归不可分离的 c.e. 集），证明 $T$ 无任何可计算无限路径（从而 $\mathrm{WKL}_0$ 严格强于 $\mathrm{RCA}_0$）。
2. **13.2** **[基础]**  证明：在 $\mathrm{RCA}_0$ 之上，单调有界实数列收敛定理蕴含 $\mathrm{ACA}_0$（提示：对任意单射 $f:{\mathbb{N}}\to{\mathbb{N}}$，构造递增有界级数 $a_n = \sum_{k=0}^n 2^{-f(k)}$，证明其极限之二进制展开可计算地判定 $\operatorname{ran}(f)$）。
3. **13.3** **[进阶]**  完整证明（定理 13.2(2)）：在 $\mathrm{RCA}_0$ 之上，$\mathrm{WKL}_0$ 等价于“$[0,1]$ 上每个连续实函数均达到最大值”（给出两方向严格归约）。
4. **13.4** **[进阶]**  在 Friedberg–Muchnik 有限伤害优先构造（定理 13.1）中，用数学归纳法严格核验：需求 $R_k$ 至多行动 $2^k$ 次，至多被高优先级需求伤害 $2^k - 1$ 次（进而全部需求均会最终稳定并获满足）。
5. **13.5** **[挑战]**  完整证明（定理 13.2(6)）：在 $\mathrm{RCA}_0$ 之上，“每个可数非平凡交换环（含 $1\neq 0$）存在素理想”等价于 $\mathrm{WKL}_0$（提示：反向把“$\sigma$ 的哪一侧子树先枯竭”编码为可数环中的幂零关系，再由素理想读出树路径；正向将素理想条件编码为命题理论，验证有限子集满足性并调用 $\mathrm{WKL}_0$ 的紧致性）。
6. **13.6** **[编程]**  编写 Python 脚本模拟带有有限阶段“计算停机检验”的 Kleene 树构造（使用通用模拟的停机对立集 $A_0, A_1$ 剪枝），在有限深度 $d=8$ 内输出存活节点数，并演示 Jockusch–Soare 低基定理的“左/右子树无限性启发式分支选择”。
