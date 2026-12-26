# 第 9 章 Cohen 力迫法、连续统假设独立性与 Martin 公理

> [!TIP] 构造泛型扩张宇宙以证明独立性
> 可构造宇宙 $L$ 给出了 $\mathrm{Con}(\mathrm{ZFC})\implies\mathrm{Con}(\mathrm{ZFC}+\mathrm{CH})$ 的“向内收缩”基准；要反驳连续统假设或 Suslin 假设，则需要反向“向外扩张”集合论宇宙。力迫法（forcing）从基模型 $M$ 内部的偏序集 $\mathbb{P}$ 出发，用 $\mathbb{P}$-名字编码扩张宇宙 $M[G]$ 中的潜在集合，并借助 $M$ 内部可定义的力迫关系 $\Vdash$ 精准控制 $M[G]$ 的一阶真理与基数结构。由此不仅证明 $\mathrm{Con}(\mathrm{ZFC}+\neg\mathrm{CH})$，更通过迭代力迫得到 Martin 公理与力迫模态逻辑。

## 9.1 力迫偏序、$\mathbb{P}$-名字与真理引理

### 9.1.1 可数传递模型、偏序条件与泛型滤子

本章采取集合论标准约定：偏序集 $(\mathbb{P},\le,\mathbf{1})$ 以 $\mathbf{1}$ 为最大元（最弱条件），且 $q\le p$ 表示条件 $q$ **强于**（提供更多信息于）$p$。两个条件 $p,q\in\mathbb{P}$ 称**相容**（compatible，记 $p\parallel q$），若存在共同加强 $r\le p, q$；否则称**不相容**（$p\perp q$）。子集 $D\subseteq\mathbb{P}$ 称**稠密的**（dense），若 $\forall p\in\mathbb{P}\,\exists q\in D\,(q\le p)$；称 $F\subseteq\mathbb{P}$ 为**滤子**（filter），若 $F$ 非空、向上封闭（$p\in F,\,p\le q\implies q\in F$）且任意两点在 $F$ 内相容。

给定 ZFC 的一个**可数传递模型**（countable transitive model, CTM）$M$ 以及 $\mathbb{P}\in M$，称滤子 $G\subseteq\mathbb{P}$ 为**$M$-泛型滤子**，若 $G$ 与 $M$ 中*每个*稠密子集 $D\subseteq\mathbb{P}$（$D\in M$）均相交。

> [!IMPORTANT] 引理 9.1（Rasiowa–Sikorski 泛型存在引理）
> 若 $M$ 为可数传递模型，$\mathbb{P}\in M$ 为偏序集，则对任意条件 $p\in\mathbb{P}$，均存在 $M$-泛型滤子 $G\subseteq\mathbb{P}$ 使得 $p\in G$。

**证明.** 因 $M$ 可数，将其内全体属于 $\mathbb{P}$ 的稠密子集枚举为 $\{D_n\}_{n<\omega}$。递归取条件序列：令 $p_0\coloneqq p$，给定 $p_n$ 由 $D_n$ 稠密取 $p_{n+1}\in D_n$ 使 $p_{n+1}\le p_n$。置 $G\coloneqq\{q\in\mathbb{P} : \exists n<\omega\,(p_n\le q)\}$。显然 $G$ 含 $p$、向上封闭、任意两点因 $\{p_n\}$ 递减而有共同下界 $p_{\max(m,n)}\in G$，且 $p_{n+1}\in G\cap D_n$ 对一切 $n$ 成立。 $\blacksquare$

> [!WARNING] 相对相容性与“元理论假设”陷阱
> 严格而言，$\mathrm{ZFC}$ 自身无法证明“存在 $\mathrm{ZFC}$ 的可数传递模型”（否则导出 $\mathrm{Con}(\mathrm{ZFC})$）。为使 $\mathrm{Con}(\mathrm{ZFC})\implies\mathrm{Con}(\mathrm{ZFC}+\neg\mathrm{CH})$ 成为纯粹的初等有穷论结论，标准做法是：对任意有限公理片段 $T\subset\mathrm{ZFC}$，由反射原理（定理 8.3）与向下 Löwenheim–Skolem 定理加上 Mostowski 坍缩，在 ZFC 内确实可以造出满足 $T$ 的 CTM $M$，随后构造泛型扩张 $M[G]\models T_1$（对任意预先指定的目标有限片段 $T_1$）；再由紧致性即得 $\mathrm{Con}(\mathrm{ZFC}+\neg\mathrm{CH})$。此外必须区分“$M$ 内 $p$ 力迫 $\varphi$”与“在元宇宙 $V$ 中 $\varphi$ 成立”；对任意无原子偏序 $\mathbb{P}\in M$，其泛型滤子 $G$ 绝不属于 $M$（习题 9.1）。

### 9.1.2 $\mathbb{P}$-名字与泛型扩张 $M[G]$

在 $M$ 内按良基秩超限递归定义 **$\mathbb{P}$-名字**（$\mathbb{P}$-name）的类 $M^{\mathbb{P}}$：集合 $\tau$ 是 $\mathbb{P}$-名字，当且仅当 $\tau$ 为一个关系，其每个元素形如 $(\sigma, p)$，其中 $\sigma$ 是（秩更低的）$\mathbb{P}$-名字且 $p\in\mathbb{P}$。特别地：

- 每个基模型集合 $x\in M$ 有规范**核对名字**（check name）：$\check{x}\coloneqq\{(\check{y}, \mathbf{1}) : y\in x\}$；
- 泛型滤子本身由名字 $\dot{G}\coloneqq\{(\check{p}, p) : p\in\mathbb{P}\}$ 指称。

给定 $M$-泛型滤子 $G$，按递归定义名字的**赋值**（valuation）$\tau_G\coloneqq\{\sigma_G : \exists p\in G,\,(\sigma,p)\in\tau\}$，并定义**泛型扩张** $M[G]\coloneqq\{\tau_G : \tau\in M^{\mathbb{P}}\}$。显然 $\check{x}_G = x$、$\dot{G}_G = G$，故 $M\subseteq M[G]$ 且 $G\in M[G]$；又每个 $\tau_G$ 的元素仍是某个 $\sigma_G\in M[G]$，故 $M[G]$ 传递。因递归赋值的秩不增（$\operatorname{rank}(\tau_G)\le\operatorname{rank}(\tau)$），故 $M[G]$ 与 $M$ 具有完全相同的序数：$M[G]\cap\mathrm{Ord} = M\cap\mathrm{Ord}$。

### 9.1.3 力迫关系、真理引理与最大原理

在基模型 $M$ 内部，先递归定义**力迫关系** $p\Vdash^*\varphi(\tau_1,\dots,\tau_n)$（仅用原子 $=, \in$ 以及 $\neg,\land,\exists$）：

1. $p\Vdash^* (\tau\in\sigma)$ 当且仅当集合 $\{q\le p : \exists (\pi,r)\in\sigma\,(q\le r \land q\Vdash^* \tau=\pi)\}$ 在 $p$ 下方稠密；
2. $p\Vdash^* (\tau=\sigma)$ 当且仅当对一切 $(\pi,r)\in\tau$ 与 $q\le p,r$ 有 $q\Vdash^* \pi\in\sigma$，且对称地对一切 $(\pi,r)\in\sigma$ 与 $q\le p,r$ 有 $q\Vdash^* \pi\in\tau$（此处对 $(\operatorname{rank}(\tau),\operatorname{rank}(\sigma))$ 联合良基递归）；
3. $p\Vdash^* (\varphi\land\psi)$ 当且仅当 $p\Vdash^*\varphi$ 且 $p\Vdash^*\psi$；
4. $p\Vdash^* (\neg\varphi)$ 当且仅当不存在 $q\le p$ 使 $q\Vdash^*\varphi$；
5. $p\Vdash^* (\exists x\,\varphi(x,\vec\tau))$ 当且仅当集合 $\{q\le p : \exists\sigma\in M^{\mathbb{P}}\,(q\Vdash^*\varphi(\sigma,\vec\tau))\}$ 在 $p$ 下方稠密。

由于 (1)、(5) 采用“稠密”条款，$p\Vdash^*\varphi$ 与 $p\Vdash^*\neg\neg\varphi$ 等价，$\Vdash^*$ 与语义力迫一致。

> [!IMPORTANT] 定理 9.2（可定义性引理、真理引理与最大原理）
> 设 $M$ 为 CTM，$\mathbb{P}\in M$，$G$ 为 $M$-泛型滤子，$\varphi(\vec x)$ 为 $\mathcal{L}_\in$ 公式，$\vec\tau\in M^{\mathbb{P}}$。
>
> 1. **可定义性**：对每条固定公式 $\varphi$，关系 $\{(p,\vec\tau) : p\Vdash^*\varphi(\vec\tau)\}$ 在 $M$ 内一阶可定义（参数为 $\mathbb{P}$）。
> 2. **真理引理**：$M[G]\models\varphi(\vec\tau_G) \iff \exists p\in G,\; (p\Vdash^*\varphi(\vec\tau))$。
> 3. **最大原理**：若 $p\Vdash^*\exists x\,\varphi(x,\vec\tau)$，则存在单个名字 $\dot{a}\in M^{\mathbb{P}}$ 使 $p\Vdash^*\varphi(\dot{a},\vec\tau)$。
> 4. **ZFC 保持**：若 $M\models\mathrm{ZFC}$，则 $M[G]\models\mathrm{ZFC}$。

**证明要点.** (1) 由力迫关系的递归定义直接得出（原子公式由 $\mathbb{P}$-名字秩上的良基递归在 $M$ 内定义，复合公式按外层结构归纳）。(2) 对公式结构归纳：原子情形用 $\in$-递归与 $G$ 的滤子及泛型性；合取用滤子有共同下界；否定情形中，$D_\varphi\coloneqq\{q : q\Vdash^*\varphi \text{ 或 } q\Vdash^*\neg\varphi\}$ 显然在 $M$ 中稠密，故 $G\cap D_\varphi\neq\emptyset$，若 $M[G]\models\neg\varphi$ 则不可能有 $p\in G$ 力迫 $\varphi$（归纳假设），从而 $G$ 必命中某 $q\Vdash^*\neg\varphi$；存在情形由 $D_{\exists}\coloneqq\{q : q\Vdash^*\neg\exists x\,\varphi \text{ 或 } \exists\sigma\,(q\Vdash^*\varphi(\sigma))\}$ 稠密给出。

  (3) 在 $p$ 下方选取极大反链 $A\subseteq\{q\le p : \exists\sigma\,(q\Vdash^*\varphi(\sigma,\vec\tau))\}$，用 AC 为每个 $q\in A$ 选定见证名 $\sigma_q$。构造*混合名*（mixing name）：

$$
\dot{a} \;\coloneqq\; \bigl\{(\pi, r) : \exists q\in A\,\exists(\pi, s)\in\sigma_q\,(r\le q \land r\le s)\bigr\}.
$$

  因 $A$ 反链，对任意含 $q\in A$ 的泛型滤子 $G$ 有 $\dot{a}_G = (\sigma_q)_G$，故由真理引理与 $A$ 在 $p$ 下方极大立得 $p\Vdash^*\varphi(\dot{a},\vec\tau)$。

  (4) 外延与基础由 $M[G]$ 传递性保证；对、并、无穷直接由名字构造（如 $\mathrm{up}(\tau,\sigma)=\{(\tau,\mathbf{1}),(\sigma,\mathbf{1})\}$）；分离与替换利用可定义性引理、最大原理及 $M$ 中的分离/替换收集见证名；幂集利用下节的 **Nice Name** 在 $M$ 内把所有可能子集的名字限制在一个集合 $\mathcal{N}\in M$ 中；选择公理利用 $M$ 中存在覆盖某名字集合的良序映射 $f:\check{\alpha}\to\mathcal{N}$ 传递到 $M[G]$。 $\blacksquare$

## 9.2 基数保持、Cohen 实数与 CH 独立性

### 9.2.1 反链、c.c.c. 与 $\Delta$-系统引理

称子集 $A\subseteq\mathbb{P}$ 为**反链**（antichain），若 $A$ 中任意两不同元素不相容。若 $\mathbb{P}$ 中所有反链皆至多可数，称 $\mathbb{P}$ 满足**可数链条件**（countable chain condition, **c.c.c.**）。

> [!IMPORTANT] 定理 9.3（c.c.c. 基数与共尾性保持）
> 设 $M\models\mathrm{ZFC}$，$\mathbb{P}\in M$ 在 $M$ 内满足 c.c.c.，$G$ 为 $M$-泛型滤子。则 $M$ 与 $M[G]$ 拥有完全相同的共尾性函数与基数：对一切序数 $\beta\in M$，$\operatorname{cf}^{M[G]}(\beta) = \operatorname{cf}^M(\beta)$。

**证明.** 只需证对任意序数 $\alpha,\beta\in M$，若 $M[G]\models f:\alpha\to\beta$，则在 $M$ 内存在函数 $F:\alpha\to\mathcal{P}^M(\beta)$，满足对每个 $\xi<\alpha$ 均有 $f(\xi)\in F(\xi)$ 且 $|F(\xi)|^M \le \aleph_0$。事实上，取名 $\dot{f}\in M^{\mathbb{P}}$ 与 $p\in G$ 使 $p\Vdash^*\text{“}\dot{f}:\check{\alpha}\to\check{\beta}\text{”}$，在 $M$ 内定义

$$
F(\xi) \;\coloneqq\; \bigl\{\eta<\beta : \exists q\le p\,(q\Vdash^*\dot{f}(\check{\xi})=\check{\eta})\bigr\}.
$$

  由真理引理必有 $f(\xi)\in F(\xi)$。对每个 $\eta\in F(\xi)$ 挑一个见证 $q_\eta\le p$；不同 $\eta_1\neq\eta_2$ 对应之 $q_{\eta_1}, q_{\eta_2}$ 必不相容（否则共同下界同时力迫 $\dot{f}(\check{\xi})$ 等于两个不同序数）。故 $\{q_\eta:\eta\in F(\xi)\}$ 是反链，由 c.c.c. 得 $|F(\xi)|^M\le\aleph_0$。现在设 $\gamma = \operatorname{cf}^{M[G]}(\beta)<\beta$ 且 $f:\gamma\to\beta$ 共尾；若 $\gamma$ 有限，则 $\beta$ 为 $0$ 或后继序数，两边共尾性相同；若 $\gamma$ 无限，则 $\bigcup_{\xi<\gamma} F(\xi)\in M$ 在 $\beta$ 中共尾且基数 $\le \gamma\cdot\aleph_0 = \gamma$（在 $M$ 内计算），故 $\operatorname{cf}^M(\beta)\le\gamma\le\operatorname{cf}^{M[G]}(\beta)$（反向显然）。于是 $M$ 的正则基数在 $M[G]$ 中仍正则，故仍是基数；奇异基数是更小的正则基数之上确界，因而也得以保持。 $\blacksquare$

> [!IMPORTANT] 引理 9.4（$\Delta$-系统引理）
> 设 $\mathcal{A}$ 为不可数个有限集合组成的集族。则存在不可数子族 $\mathcal{B}\subseteq\mathcal{A}$ 及一个有限集合 $r$（称为**根**，root），使得对任意不同的 $a,b\in\mathcal{B}$ 均有 $a\cap b = r$。

**证明.** 按集合大小鸽巢收缩：存在某个 $n\in\omega$ 使 $\mathcal{A}_n=\{a\in\mathcal{A}:|a|=n\}$ 不可数。对 $n$ 作归纳：$n=0$ 时唯一空集不可能不可数，$n=1$ 时两两不交取 $r=\emptyset$。设对 $n-1$ 成立。若存在某个元素 $x$ 属于不可数多个 $a\in\mathcal{A}_n$，则把该子族全部去掉 $x$ 后应用归纳假设得根 $r'$，复原得根 $r'\cup\{x\}$。否则每个 $x\in\bigcup\mathcal{A}_n$ 至多出现在可数多个 $a\in\mathcal{A}_n$ 中；此时按超限递归挑选长度为 $\omega_1$ 的两两不交序列 $\{a_\alpha\}_{\alpha<\omega_1}$（选定 $\{a_\xi:\xi<\alpha\}$ 后，其并集至多可数，每个元素只碰到可数个成员，合起来至多禁用可数个成员，故必有新的 $a_\alpha$ 与此前全不相交），得到根为 $r=\emptyset$ 的 $\Delta$-系统。 $\blacksquare$

### 9.2.2 Cohen 力迫与 $\mathrm{Con}(\mathrm{ZFC}+\neg\mathrm{CH})$

对任意集合 $I$，定义 **Cohen 力迫偏序** $\mathrm{Fn}(I, 2)$ 为从 $I$ 到 $\{0,1\}$ 的全体有限偏函数之集，按逆包含排序：$q\le p \iff p\subseteq q$（最大元 $\emptyset$）。直接由 $\Delta$-系统引理得 $\mathrm{Fn}(I, 2)$ 必满足 c.c.c.：设 $A\subseteq\mathrm{Fn}(I,2)$ 不可数，取其定义域族 $\{\operatorname{dom}(p):p\in A\}$（若有不可数个 $p$ 共享同一有限域，则在有限函数 $2^{\operatorname{dom}(p)}$ 中必有重复，矛盾），对定义域套用引理 9.4 得不可数子族 $B\subseteq A$ 及有限根 $r$；因 $\{p\upharpoonright r : p\in B\}\subseteq 2^r$ 有限，必有不同 $p,q\in B$ 满足 $p\upharpoonright r = q\upharpoonright r$，从而 $p\cup q\in\mathrm{Fn}(I,2)$ 为共同加强，与反链矛盾。

> [!IMPORTANT] 定理 9.5（Cohen, 1963：$\neg\mathrm{CH}$ 的相对相容性）
> 设 $M$ 为满足 $\mathrm{ZFC}$ 的 CTM，在 $M$ 中取 $\mathbb{P}=\mathrm{Fn}(\omega_2\times\omega, 2)$。若 $G$ 为 $M$-泛型滤子，则 $M[G]\models\mathrm{ZFC}+2^{\aleph_0}\ge\aleph_2$；若进一步 $M\models\mathrm{GCH}$，则 $M[G]\models 2^{\aleph_0}=\aleph_2$。从而 $\mathrm{Con}(\mathrm{ZFC})\implies\mathrm{Con}(\mathrm{ZFC}+\neg\mathrm{CH})$。

**证明.** 由定理 9.3，c.c.c. 保持 $\omega_1^M=\omega_1^{M[G]}$ 与 $\omega_2^M=\omega_2^{M[G]}$。记 $g\coloneqq\bigcup G : \omega_2\times\omega\to 2$，为每个 $\alpha<\omega_2$ 定义新实数（特征函数）$r_\alpha:\omega\to 2$ 为 $r_\alpha(n)\coloneqq g(\alpha,n)$。显然所有 $r_\alpha$ 均在 $M[G]$ 中。对任意不同的 $\alpha\neq\beta<\omega_2$，集合

$$
D_{\alpha,\beta} \;\coloneqq\; \bigl\{p\in\mathbb{P} : \exists n\in\omega,\; (\alpha,n),(\beta,n)\in\operatorname{dom}(p) \land p(\alpha,n)\neq p(\beta,n)\bigr\}
$$

  属于 $M$ 且稠密（对任何 $p$，因 $\operatorname{dom}(p)$ 有限，选取未被占用的 $n$ 分别赋 $0,1$ 即可）。由泛型性 $G\cap D_{\alpha,\beta}\neq\emptyset$，故 $r_\alpha\neq r_\beta$。因此 $M[G]$ 内存在 $\omega_2$ 个互不相同的实数，即 $M[G]\models 2^{\aleph_0}\ge\aleph_2$。

  上界 $2^{\aleph_0}=\aleph_2$（在 $M\models\mathrm{GCH}$ 下）利用 **Nice Names** 计数完成，详见习题 9.4。 $\blacksquare$

### 9.2.3 $\kappa$-闭偏序与经典力迫变体

称偏序集 $\mathbb{P}$ 是 **$\kappa$-闭的**（$\kappa$-closed），若对任意序数 $\gamma<\kappa$ 与任意递减链 $p_0\ge p_1\ge\cdots\ge p_\xi\ge\cdots$（$\xi<\gamma$），总存在共同下界 $q\in\mathbb{P}$ 使 $\forall\xi<\gamma,\,q\le p_\xi$。$\kappa$-闭偏序不会添加任何新的 $<\kappa$-序列，因而保持一切 $\le\kappa$ 的基数与共尾性（习题 9.3）。代表应用包括：

- **Lévy 坍缩** $\mathrm{Col}(\omega, <\kappa)$（把某大基数 $\kappa$ 以下的基数坍缩为可数，使 $\kappa$ 成为 $\omega_1$）与 **Easton 定理**（利用乘积力迫证明：除 König 定理与单调性约束外，正则基数上的连续统函数 $\kappa\mapsto 2^\kappa$ 几乎可任意指定）；
- **随机实数（Random forcing）**：正 Lebesgue 测度 Borel 集按几乎处处包含排序，满足 c.c.c. 但不增加无界实数；
- **Sacks 力迫**：Cantor 空间上的完美树按包含排序，不坍缩 $\omega_1$ 且添加极小可构造度实数；
- **Prikry 力迫**：对可测基数 $\kappa$（第 10 章）配以非主、正规且 $\kappa$-完备的超滤子，保持全部基数却将 $\kappa$ 的共尾性从 $\kappa$ 改为 $\omega$。

## 9.3 迭代力迫、Martin 公理与力迫模态逻辑

### 9.3.1 两步迭代、有限支撑迭代与 Martin 公理

设 $\mathbb{P}\in M$ 为偏序集，$\dot{\mathbb{Q}}\in M^{\mathbb{P}}$ 为满足 $\mathbf{1}_{\mathbb{P}}\Vdash^*\text{“}\dot{\mathbb{Q}}\text{ 是偏序集”}$ 的名字。定义**两步迭代** $\mathbb{P}*\dot{\mathbb{Q}}$ 的元素为有序对 $(p,\dot{q})$（$p\in\mathbb{P}$，$p\Vdash^*\dot{q}\in\dot{\mathbb{Q}}$），排序为

$$
(p_1,\dot{q}_1) \le (p_0,\dot{q}_0) \iff p_1\le p_0 \;\land\; p_1\Vdash^*(\dot{q}_1\le_{\dot{\mathbb{Q}}}\dot{q}_0).
$$

可以证明：若 $\mathbb{P}$ 是 c.c.c. 且 $\mathbf{1}_{\mathbb{P}}\Vdash^*\text{“}\dot{\mathbb{Q}}\text{ 是 c.c.c.”}$，则 $\mathbb{P}*\dot{\mathbb{Q}}$ 仍满足 c.c.c.。更一般地，沿任意序数 $\delta$ 做**有限支撑迭代**（finite-support iteration, 每次极限阶段只允许有限个坐标非 $\mathbf{1}$），利用 $\Delta$-系统引理可归纳证明：每一步都保持 c.c.c. 时，整个 $\delta$-步迭代 $\mathbb{P}_\delta$ 仍满足 c.c.c.。

**Martin 公理** $\mathrm{MA}(\kappa)$ 断言：对任意满足 c.c.c. 的偏序集 $\mathbb{P}$ 与任意基数 $\le\kappa$ 的稠密子集族 $\mathcal{D}$，存在滤子 $G\subseteq\mathbb{P}$ 与每个 $D\in\mathcal{D}$ 均相交。而 $\mathrm{MA}$ 表示 $\forall\kappa < 2^{\aleph_0},\;\mathrm{MA}(\kappa)$（注意 $\mathrm{MA}(\aleph_0)$ 就是 Rasiowa–Sikorski 引理，故在 CH 下 $\mathrm{MA}$ 毫无额外信息，通常研究 $\mathrm{MA}+\neg\mathrm{CH}$）。

> [!IMPORTANT] 定理 9.6（Solovay–Tennenbaum, 1971）
> 若 $\mathrm{ZFC}$ 相容，则 $\mathrm{ZFC} + \mathrm{MA} + (2^{\aleph_0}=\aleph_2)$ 亦相容。由于 $\mathrm{MA}(\aleph_1)$ 蕴含 Suslin 假设 $\mathrm{SH}$，$\mathrm{ZFC}+\mathrm{SH}$ 随之相容。

**构造轮廓.** 从 $M\models\mathrm{ZFC}+\mathrm{GCH}$ 出发，执行长度为 $\omega_2$ 的有限支撑 c.c.c. 迭代 $\{\mathbb{P}_\alpha, \dot{\mathbb{Q}}_\alpha\}_{\alpha<\omega_2}$。在 $M[G_{\omega_2}]$ 中，通过 c.c.c. 与反射论证可知：$\mathrm{MA}(\aleph_1)$ 只需对所有基数 $\le\aleph_1$ 的 c.c.c. 偏序（从而可置其底层集合为 $\omega_1$ 的某个子集）成立即可。利用 $M\models 2^{\aleph_1}=\aleph_2$ 与账本枚举（bookkeeping），在 $\omega_2$ 个阶段内遍历全部中间模型中定义在 $\omega_1$ 上的 c.c.c. 偏序名字 $\dot{\mathbb{Q}}_\alpha$ 并逐一力迫加入泛型滤子。因 $\mathbb{P}_{\omega_2}$ 保持 c.c.c.，任意 $\le\aleph_1$ 个稠密子集都在某中间阶段 $\alpha<\omega_2$ 就已全部落入 $M[G_\alpha]$（因为 $\operatorname{cf}(\omega_2)=\omega_2>\omega_1$），故被后续某一步 $\dot{\mathbb{Q}}_\beta$ 击中。同时每步 Nice Name 计数控制住 $2^{\aleph_0}=\aleph_2$。结合习题 9.5 得 SH 独立于 ZFC（对比第 8 章 $\diamondsuit$ 构造 Suslin 树）。 $\blacksquare$

### 9.3.2 布尔值模型与力迫模态逻辑

每个偏序集 $\mathbb{P}$ 均存在唯一的完备布尔代数完备化 $\mathbb{B}=\mathrm{RO}(\mathbb{P})$（取 $\mathbb{P}$ 上以向下闭集为开集的拓扑的全部**正则开集**，即满足 $\operatorname{int}(\overline{U})=U$ 的开集），其中 $p\mapsto\operatorname{int}(\overline{p\downarrow})$ 为稠密同态，当 $\mathbb{P}$ 可分离时为嵌入。据此也可绕开 CTM，直接在任意布尔完备代数 $\mathbb{B}$ 上构造布尔值模型 $V^{\mathbb{B}}$，将每条句子赋予真值 $[\![\varphi]\!]_{\mathbb{B}}\in\mathbb{B}$。

回到第 3 章的模态逻辑，**力迫模态逻辑**把 $\Box\varphi$ 解释为“在一切集合力迫扩张中 $\varphi$ 都成立”，把 $\Diamond\varphi$ 解释为“在某个集合力迫扩张中 $\varphi$ 成立”。**Hamkins–Löwe 定理**断言，ZFC 可证的普遍有效力迫模态原则恰好组成系统 $\mathbf{S4.2}$，即在 $\mathbf{K}$ 上加入 $\mathbf{T}$、$\mathbf{4}$ 与合流公理 $.2:\Diamond\Box\varphi\to\Box\Diamond\varphi$。

自反性来自平凡力迫，传递性来自两步迭代。为验证 $.2$，设 $M\models\Diamond\Box\varphi$，取 $\mathbb{P}\in M$ 与条件 $p\in\mathbb{P}$ 使 $p\Vdash\Box\varphi$。给定任意 $\mathbb{Q}$-泛型扩张 $M[H]$，再取含 $p$ 的 $M[H]$-泛型滤子 $G\subseteq\mathbb{P}$。由积力迫，$G\times H$ 对 $M$ 泛型，故 $M[H][G]=M[G][H]$。因 $M[G]\models\Box\varphi$，该共同扩张满足 $\varphi$，从而 $M[H]\models\Diamond\varphi$。反向证明利用彼此独立的“按钮”与“开关”。按钮一经力迫便永真，例如“$\omega_n^L$ 被坍缩”。开关可反复改变，例如 $\mathrm{CH}$。

## 9.4 代码：有限偏序正则开集与 $\Delta$-系统

下面 Python 脚本对任意有限偏序集 $(\mathbb{P},\le)$（下集为开集）自动计算其完备布尔代数 $\mathrm{RO}(\mathbb{P})$ 的全部正则开集（验证 $\operatorname{int}(\overline{U})=U$），并给出一个有限族 $\Delta$-系统查找函数。

```python
# Finite poset regular open algebra RO(P) and finite Delta-system finder
def downset(poset_le, S):
    return frozenset(q for q, p in poset_le if p in S)

def interior(nodes, poset_le, S):
    # q in int(S) iff every r <= q belongs to S
    return frozenset(q for q in nodes if all(r in S for r in nodes if (r, q) in poset_le))

def closure(nodes, poset_le, S):
    # q in cl(S) iff every open nbhd of q meets S, i.e., exists r <= q with r in S
    return frozenset(q for q in nodes if any(r in S for r in nodes if (r, q) in poset_le))

def reg_open_algebra(nodes, edges_le):
    # edges-le: pairs (q, p) meaning q <= p (reflexive-transitive closure computed)
    le = {(x, x) for x in nodes} | set(edges_le)
    changed = True
    while changed:
        changed = False
        new = {(a, c) for (a, b) in le for (b2, c) in le if b == b2}
        if not new.issubset(le):
            le |= new
            changed = True
    ro = set()
    # Enumerate all downsets (open sets in order topology)
    n = len(nodes)
    for mask in range(1 << n):
        S = frozenset(nodes[i] for i in range(n) if (mask >> i) & 1)
        if not all(q in S for p in S for q in nodes if (q, p) in le):
            continue
        reg = interior(nodes, le, closure(nodes, le, S))
        if reg == S:
            ro.add(S)
    # Check dense subsets and maximal antichains
    def is_dense(D):
        return all(any((q, p) in le for q in D) for p in nodes)
    def compat(a, b):
        return any((r, a) in le and (r, b) in le for r in nodes)
    return sorted(ro, key=lambda s: (len(s), sorted(s))), is_dense, compat

# Example: 4-element poset: top 1, middle a, b, bottom 0 below both (not separative)
nodes = ["1", "a", "b", "0"]
edges = [("a", "1"), ("b", "1"), ("0", "a"), ("0", "b")]
ro, is_dense, compat = reg_open_algebra(nodes, edges)
print("RO(P) size:", len(ro), "elements:", [sorted(u) for u in ro])
print("Is {0} dense?", is_dense({"0"}), "| Is {a,b} dense?", is_dense({"a", "b"}))
print("a compat b?", compat("a", "b"))

# Find largest Delta-system of size >= 3 in a small family of finite sets
from itertools import combinations
def find_delta_system(family, k=3):
    for sub in combinations(family, k):
        root = set.intersection(*sub)
        if all(a & b == root for a, b in combinations(sub, 2)):
            return root, sub
    return None

fam = [{1, 2}, {1, 3}, {1, 4}, {2, 3}]
print("Delta-system (k=3):", find_delta_system(fam, 3))
```

## 本章习题

1. **9.1** **[基础]**  设 $M$ 为 CTM，$\mathbb{P}\in M$ 为**无原子**偏序集（即任意 $p\in\mathbb{P}$ 下方均存在两个不相容条件 $q_1, q_2\le p$）。证明任意 $M$-泛型滤子 $G\subseteq\mathbb{P}$ 必不满足 $G\in M$。
2. **9.2** **[基础]**  证明在 Cohen 力迫 $\mathrm{Fn}(\omega_1, 2)$ 中，两个条件 $p,q$ 相容当且仅当 $\forall\alpha\in\operatorname{dom}(p)\cap\operatorname{dom}(q),\; p(\alpha)=q(\alpha)$；并验证 $\mathrm{Fn}(\omega_1, 2)$ 无原子。
3. **9.3** **[进阶]**  设 $\kappa$ 为 $M$ 中的无限正则基数，$\mathbb{P}\in M$ 在 $M$ 内是 $\kappa$-闭偏序集。证明：若 $G$ 为 $M$-泛型滤子，则 $M[G]$ 不包含任何新的从序数 $\gamma<\kappa$ 到 $M$ 的函数，进而 $\mathbb{P}$ 保持一切 $\le\kappa$ 的基数与共尾性（并举反例说明 $\kappa^+$ 未必保持）。
4. **9.4** **[进阶]**  延续定理 9.5：设 $M\models\mathrm{ZFC}+\mathrm{GCH}$，$\mathbb{P}=\mathrm{Fn}(\omega_2\times\omega, 2)$。利用 **Nice Names** 定义与 c.c.c.，严格证明 $M[G]\models 2^{\aleph_0} = \aleph_2$。
5. **9.5** **[挑战]**  证明 $\mathrm{ZFC}+\mathrm{MA}(\aleph_1)$ 蕴含：(a) 不存在 Suslin 树（提示：将树裁剪为每个节点均有任意高后继的子树后反向力迫）；(b) ${\mathbb{R}}$ 中任意 $\aleph_1$ 个 Lebesgue 零测集之并仍为 Lebesgue 零测集（提示：对每个 $\varepsilon>0$ 取测度 $<\varepsilon$ 的开集按逆包含力迫，用有限有理区间逼近证 c.c.c.）。
6. **9.6** **[编程]**  编写 Python 脚本对有三个叶节点的五元树偏序（顶 $1$，左支 $a, a_0, a_1$，右支 $b$，按向下为强）构建其正则开集代数 $\mathrm{RO}(\mathbb{P})$：逐一验证每个元素均满足双重伪补等式 $U^{\perp\perp} = \operatorname{int}(\overline{U}) = U$，确认 $|\mathrm{RO}(\mathbb{P})|$ 为 $2$ 的幂（有限完备布尔代数），并枚举所有极大反链。
