# 第 3 章 模态逻辑、直觉主义逻辑与亚结构逻辑

> [!TIP] 放松经典结构规则与引入可能世界语义
> 从经典一阶与命题演算出发，两条正交的推广路径打开了非经典逻辑的广阔图景：(1) **可能世界语义（模态逻辑）**——保留经典布尔底座，增添算子 $\Box,\Diamond$ 刻画可达关系上的必然性与可能性，涵盖 $\mathbf{S4}/\mathbf{S5}$ 及精确刻画 Peano 算术可证性的 $\mathbf{GL}$；(2) **约束结构规则（直觉主义与亚结构逻辑）**——将 $\mathbf{LK}$ 右端限制为至多一公式得到建设性的直觉主义逻辑 **LJ**（Heyting 代数与 Topos 内语言），进一步撤去弱化与收缩规则则催生资源敏感的线性逻辑与证明网。

## 3.1 正规模态逻辑与 Kripke 框架

### 3.1.1 公理谱系、框架对应与 Sahlqvist 理论

在命题逻辑中添入一元必然算子 $\Box$（并将可能算子缩写为 $\Diamond\varphi \coloneqq \neg\Box\neg\varphi$）。**Kripke 框架** $\mathcal{F}=(W,R)$ 由非空可能世界集 $W$ 与二元可达关系 $R\subseteq W\times W$ 构成；附加赋值 $V:\mathrm{Prop}\to\mathcal{P}(W)$ 得 Kripke 模型 $\mathcal{M}=(W,R,V)$，递归满足关系为：

$$
\mathcal{M},w\models\Box\varphi \iff \forall u\in W\,(wRu \implies \mathcal{M},u\models\varphi),
$$

从而 $\mathcal{M},w\models\Diamond\varphi \iff \exists u\in W\,(wRu \land \mathcal{M},u\models\varphi)$。若公式 $\varphi$ 在框架 $\mathcal{F}$ 的*一切*赋值与一切世界上为真，称 $\varphi$ 在 $\mathcal{F}$ 上**有效**（valid），记作 $\mathcal{F}\models\varphi$。

最小正规模态逻辑 $\mathbf{K}$ 由经典命题重言式、分配公理 $\mathbf{K}:\Box(\varphi\to\psi)\to(\Box\varphi\to\Box\psi)$ 及分离规则 `MP`、必然化规则 $\mathrm{Nec}: (\vdash\varphi \implies \vdash\Box\varphi)$ 生成。在 $\mathbf{K}$ 上添入不同公理，恰刻画可达关系的一阶几何性质：




**表 3.1：正规模态公理、系统命名与 Kripke 框架一阶对应**


| 公理名 | 公理模式 | 对应框架条件（$R$） | 典型逻辑系统 |
| --- | --- | --- | --- |
| $\mathbf{D}$ | $\Box p \to \Diamond p$ | 串行性：$\forall w\,\exists u\,(wRu)$ | $\mathbf{KD}$（道义逻辑） |
| $\mathbf{T}$ | $\Box p \to p$ | 自反性：$\forall w\,(wRw)$ | $\mathbf{KT}$ |
| $\mathbf{4}$ | $\Box p \to \Box\Box p$ | 传递性：$\forall w,u,v\,(wRu\land uRv\to wRv)$ | $\mathbf{S4}=\mathbf{KT4}$ |
| $\mathbf{B}$ | $p \to \Box\Diamond p$ | 对称性：$\forall w,u\,(wRu\to uRw)$ | $\mathbf{KTB}$ |
| $\mathbf{5}$ | $\Diamond p \to \Box\Diamond p$ | 欧几里得性：$\forall w,u,v\,(wRu\land wRv\to uRv)$ | $\mathbf{S5}=\mathbf{KT5}=\mathbf{KTB4}$ |
| $\mathbf{GL}$ | $\Box(\Box p\to p)\to\Box p$ | 传递且逆良基（无无穷上升 $R$-链） | $\mathbf{GL}$（可证性逻辑） |

例如验证 $\mathcal{F}\models\mathbf{T} \iff R$ 自反：若 $R$ 自反，在任意世界 $w$ 若 $w\models\Box p$，因 $wRw$ 故 $w\models p$；反之若存在 $w_0$ 使 $\neg(w_0 R w_0)$，取赋值 $V(p)=\{u\in W : w_0 R u\}$，则 $w_0\models\Box p$ 却 $w_0\not\models p$，故 $\mathcal{F}\not\models\mathbf{T}$。同理验证 $\mathbf{4}$ 对应传递性：反设 $wRu, uRv$ 但 $\neg(wRv)$，取 $V(p)=\{z : wRz\}$ 即可在 $w$ 证伪 $\Box p\to\Box\Box p$。上述“正命题赋值极小化”技巧被统一推广为 **Sahlqvist 对应定理**：所有 Sahlqvist 模态公式不仅在框架上对应显式一阶条件，而且其附加在 $\mathbf{K}$ 上的正规模态系统自动对所对应框架类强完备（即*典范的*，canonical）。注意 Löb 公理 $\mathbf{GL}$ 并不属于 Sahlqvist 类，其对应性质（逆良基）甚至不可一阶定义。

### 3.1.2 典范模型完备性、滤过有限模型性质与互模拟

> [!IMPORTANT] 定理 3.1（$\mathbf{K}$ 的典范模型完备性与滤过可判定性）
> 1. 令 $W^c$ 为全部极大 $\mathbf{K}$-一致公式集之集合，定义 $w R^c u \iff \forall\varphi\,(\Box\varphi\in w \implies \varphi\in u)$，以及 $V^c(p)\coloneqq\{w\in W^c : p\in w\}$。则对一切模态公式 $\varphi$ 与 $w\in W^c$，有**真值引理** $\mathcal{M}^c,w\models\varphi \iff \varphi\in w$，故 $\mathbf{K}$ 对全体 Kripke 框架强可靠且强完备（且 $\mathbf{D},\mathbf{T},\mathbf{B},\mathbf{4},\mathbf{5}$ 在各自框架类上皆由其典范模型直接证得强完备）。
> 2. **滤过法（Filtration）与有限模型性质**：对任意模型 $\mathcal{M}=(W,R,V)$ 与对子公式封闭的有限公式集 $\Sigma$，在 $W$ 上定义等价关系 $w\sim_\Sigma u \iff \forall\varphi\in\Sigma\,(\mathcal{M},w\models\varphi \iff \mathcal{M},u\models\varphi)$。商集 $W_\Sigma \coloneqq W/{\sim_\Sigma}$ 大小至多 $2^{|\Sigma|}$。取最小滤过关系 $[w] R_\Sigma [u] \iff \exists w'\in[w], u'\in[u]\,(w'Ru')$（或适当闭包保留传递性），则对一切 $\varphi\in\Sigma$ 有 $\mathcal{M}_\Sigma,[w]\models\varphi \iff \mathcal{M},w\models\varphi$。因此 $\mathbf{K},\mathbf{T},\mathbf{S4},\mathbf{S5}$ 均具有**有限模型性质**（FMP）且**可判定**。

**证明.** (1) 对 $\varphi$ 结构归纳。原子与布尔联结词由极大一致性直接传递。关键在 $\varphi=\Box\psi$：若 $\Box\psi\in w$，由 $R^c$ 定义对一切 $w R^c u$ 有 $\psi\in u$，归纳假设得 $u\models\psi$，故 $w\models\Box\psi$。反之设 $\Box\psi\notin w$，则需寻找极大一致集 $u$ 使 $\{\alpha : \Box\alpha\in w\} \cup \{\neg\psi\}$ 含于 $u$。只需证该集合 $\mathbf{K}$-一致：反设存在有限子集 $\alpha_1,\dots,\alpha_m$ 使 $\mathbf{K}\vdash(\alpha_1\land\dots\land\alpha_m)\to\psi$。依次施以 $\mathrm{Nec}$ 与公理 $\mathbf{K}$ 的分配律（并用 $\Box(\alpha\land\beta)\leftrightarrow\Box\alpha\land\Box\beta$），得 $\mathbf{K}\vdash(\Box\alpha_1\land\dots\land\Box\alpha_m)\to\Box\psi$。因各 $\Box\alpha_i\in w$ 且 $w$ 演绎封闭，推出 $\Box\psi\in w$，矛盾。由 Lindenbaum 引理将该一致集扩为 $u\in W^c$，即得 $w R^c u$ 且 $\psi\notin u$，从而 $w\not\models\Box\psi$。

  (2) 对 $\varphi\in\Sigma$ 归纳。若 $\Box\psi\in\Sigma$（因 $\Sigma$ 子公式封闭故 $\psi\in\Sigma$），当 $\mathcal{M},w\models\Box\psi$ 时，对任意 $[w] R_\Sigma [u]$ 取见证 $w'Ru'$，因 $w'\sim_\Sigma w$ 有 $\mathcal{M},w'\models\Box\psi$，故 $\mathcal{M},u'\models\psi$，由 $u'\sim_\Sigma u$ 得 $\mathcal{M},u\models\psi$；反向由 $wRu \implies [w] R_\Sigma [u]$ 立得。若需保持传递性（如 $\mathbf{S4}$），改取最大传递滤过关系 $[w] R_\Sigma^{\mathrm{tr}} [u] \iff \forall\Box\psi\in\Sigma\,(\mathcal{M},w\models\Box\psi \implies \mathcal{M},u\models\Box\psi\land\psi)$。由于系统有限公理化且具备 FMP（非定理必在至多 $2^{|\Sigma|}$ 节点模型上证伪），同时枚举推导与有限模型即得判定算法。 $\blacksquare$

> [!NOTE] 定义 3.2（互模拟与 van Benthem 刻画定理）
> 给定两个 Kripke 模型 $\mathcal{M}=(W,R,V)$ 与 $\mathcal{M}'=(W',R',V')$，非空关系 $Z\subseteq W\times W'$ 称为**互模拟**（bisimulation），若凡 $(w,w')\in Z$ 均满足：
>
> 1. **原子一致**：对一切 $p\in\mathrm{Prop}$，$w\in V(p) \iff w'\in V'(p)$；
> 2. **前向（Forth）**：若 $wRu$，则存在 $u'\in W'$ 使 $w'R'u'$ 且 $(u,u')\in Z$；
> 3. **后向（Back）**：若 $w'R'u'$，则存在 $u\in W$ 使 $wRu$ 且 $(u,u')\in Z$。

对公式结构归纳立知：互模拟世界满足完全相同的模态公式（例如将任意有向环展开为无穷树后，原世界与树根互模拟，故模态逻辑无法区分“自环”与“无穷前向链”）。将模态公式通过标准翻译 $\mathrm{ST}_x(\Box\varphi)=\forall y\,(R(x,y)\to\mathrm{ST}_y(\varphi))$ 嵌入含一个二元谓词 $R$ 与一元谓词族 $P_i$ 的一阶逻辑后，**van Benthem 刻画定理**断言：一阶公式 $\alpha(x)$ 等价于某个模态公式的标准翻译，当且仅当 $\alpha(x)$ **在互模拟下保持真值**（模态逻辑恰为一阶逻辑的互模拟不变片段）。

### 3.1.3 可证性逻辑 $\mathbf{GL}$ 与 Solovay 定理

在 $\mathbf{K}$ 上加入 Löb 公理 $\mathbf{GL}:\Box(\Box p\to p)\to\Box p$ 即得**可证性逻辑** $\mathbf{GL}$。如第 1 章定理 1.23 所述，$\mathbf{GL}$ 拒绝 $\mathbf{T}$（因 $\mathbf{GL}+\mathbf{T}$ 推出任意公式，不相容）却自动推出传递公理 $\mathbf{4}:\Box p\to\Box\Box p$（见习题 3.3）。通过将模态公式对有限反自反传递框架（即有限严格偏序集）执行针对性滤过，可证 $\mathbf{GL}$ 对有限严格偏序框架可靠且完备；**Solovay 算术完备性定理**进一步将 $\mathbf{GL}$ 精确等同于 Peano 算术可证性谓词 $\mathrm{Prov}_{\mathrm{PA}}$ 的全部普遍有效模式（并在第 9 章与 Hamkins–Löwe 的力迫模态逻辑 $\mathbf{S4.2}$ 形成鲜明对照）。

## 3.2 直觉主义逻辑、BHK 解释与双否定翻译

### 3.2.1 BHK 解释、系统 **LJ** 与双否定翻译

直觉主义逻辑将“真”改写为“有构造性证据”（**BHK 解释**）：$A\land B$ 的证据是证据偶对；$A\lor B$ 的证据是标明了来自哪一侧的证据；$A\to B$ 的证据是将 $A$ 的证据变换为 $B$ 的证据之有效方法；$\bot$ 无任何证据，$\neg A\coloneqq A\to\bot$。由此自然拒绝无条件排中律 $A\lor\neg A$ 与双重否定消去 $\neg\neg A\to A$。

在 Gentzen 矢列框架中，只需对 $\mathbf{LK}$ 施加一项极简限制——**每个矢列右端至多包含一个公式**（$\Gamma\Rightarrow\Delta$ 且 $|\Delta|\le 1$）——便得到直觉主义矢列演算 **LJ**（从而自动禁用右收缩 $(\mathrm{CR})$，恰好阻断第 2 章习题 2.2 中 Peirce 定律的推导）。**LJ** 同样满足切消定理与子公式性质。

经典逻辑与直觉主义逻辑虽在表面断言上分歧，却由两条精确翻译紧密相连：

1. **Gödel–McKinsey–Tarski 翻译（$\mathbf{IPC}\hookrightarrow\mathbf{S4}$）**：在每个子公式前插 $\Box$（如 $T(p)=\Box p$、$T(A\to B)=\Box(T(A)\to T(B))$、$T(\neg A)=\Box\neg T(A)$、$T(A\land B)=T(A)\land T(B)$、$T(A\lor B)=T(A)\lor T(B)$），则 $\vdash_{\mathbf{IPC}}\varphi \iff \vdash_{\mathbf{S4}} T(\varphi)$。
2. **Gödel–Gentzen 双否定翻译**：递归定义 $(-)^N$ 如下：

$$
p^N \coloneqq \neg\neg p,\quad \bot^N \coloneqq \bot,\quad
    (A\land B)^N \coloneqq A^N\land B^N,\quad
    (A\to B)^N \coloneqq A^N\to B^N,
$$


$$
(A\lor B)^N \coloneqq \neg(\neg A^N\land\neg B^N),\quad
    (\forall x\,A)^N \coloneqq \forall x\,A^N,\quad
    (\exists x\,A)^N \coloneqq \neg\forall x\,\neg A^N.
$$

  易证对任意公式 $\varphi$ 有 $\vdash_{\mathbf{IPC}}\neg\neg\varphi^N \leftrightarrow \varphi^N$，且 $\Gamma\vdash_{\mathbf{CPC}}\varphi \iff \Gamma^N\vdash_{\mathbf{IPC}}\varphi^N$。由于 Peano 算术 $\mathrm{PA}$ 的原子等式 $s=t$ 在直觉主义算术（Heyting 算术 $\mathrm{HA}$）中本就可判定（故 $\mathrm{HA}\vdash\neg\neg(s=t)\leftrightarrow s=t$），立即得出重大结论：**$\mathrm{PA}$ 与 $\mathrm{HA}$ 等相容**（$\mathrm{Con}(\mathrm{HA})\implies\mathrm{Con}(\mathrm{PA})$）。

### 3.2.2 Kripke 遗传语义、Heyting 代数与析取/存在性质

> [!NOTE] 定义 3.3（直觉主义 Kripke 模型与 Heyting 代数）
> 1. **遗传 Kripke 模型**：$(W,\le,V)$ 其中 $(W,\le)$ 为偏序（信息增进态），赋值满足**单调遗传性**：$w\in V(p)\land w\le u \implies u\in V(p)$。力迫满足关系规定：$w\Vdash\bot$ 永假；$\land,\lor$ 逐世界解释；蕴含与否定则为前瞻全称：
>
> $$
> w\Vdash A\to B \iff \forall u\ge w\,(u\Vdash A \implies u\Vdash B),
>       \qquad
>       w\Vdash\neg A \iff \forall u\ge w\,(u\not\Vdash A).
> $$
> 2. **Heyting 代数**：含顶元 $\top$ 与底元 $\bot$ 的有界格 $(H,\le,\land,\lor)$，若对任意 $a,b\in H$ 存在最大元 $a\Rightarrow b$ 满足伴随关系 $c\land a \le b \iff c \le (a\Rightarrow b)$，则称其为**Heyting 代数**（回调卷一·第 11 章：任意拓扑空间的开集格 $\mathcal{O}(X)$ 及任意 Topos 的子对象分类子 $\Omega$ 皆构成 Heyting 代数；布尔代数恰为满足 $a\lor\neg a=\top$ 的特例）。

通过将 $\mathbf{IPC}$ 的一致素理论（对推演封闭且具析取性，按包含排序；不可只取极大者，否则退化为经典逻辑）作为偏序世界，可证 $\mathbf{IPC}$ 对偏序遗传 Kripke 框架可靠且完备；借助林登鲍姆–塔斯基商代数亦对全体 Heyting 代数完备。在语法与语义双侧均可证明直觉主义核心构造性特征——**析取性质**（DP）：$\vdash_{\mathbf{IPC}} A\lor B \implies \vdash_{\mathbf{IPC}} A$ 或 $\vdash_{\mathbf{IPC}} B$，以及一阶情形（设语言含常元）的**存在性质**（EP）：$\vdash_{\mathbf{IQC}} \exists x\,A(x) \implies$ 存在闭项 $t$ 使 $\vdash_{\mathbf{IQC}} A(t)$（Kripke 粘合证明见习题 3.5）。

## 3.3 线性逻辑、证明网与亚结构逻辑

### 3.3.1 资源敏感联结词与 **MLL** 证明网

若在 $\mathbf{LK}$ 中进一步**撤去弱化与收缩规则**，每个假设便从“可随意复用、可随意丢弃的永恒真理”转变为“**恰好消费一次**的计算资源”。由此得到 Girard 的**线性逻辑**（linear logic），经典合取与析取各自分裂为**乘法型**（分别分配资源）与**加法型**（共享资源选择）：

- **乘法联结词**：张量 $\otimes$（同时拥有 $A$ 与 $B$）、par $\mathbin{\wp}$、线性蕴含 $A \mathrel{-\mkern-4.5mu\circ} B \coloneqq A^\perp \mathbin{\wp} B$（消耗一个 $A$ 产出 $B$），单位元 $1,\bot$；
- **加法联结词**：with $\&$（可选取 $A$ 或 $B$，不可兼得）、plus $\oplus$（已知其一但由对方决定），单位元 $\top,0$；
- **指数模态**：$!A$（of course，标记 $A$ 可受控恢复弱化与收缩，允许无限次复制）与 $?A$（why not），从而把直觉主义蕴含精确嵌入为 $A\to B \coloneqq (!A) \mathrel{-\mkern-4.5mu\circ} B$。

线性否定 $(-)^\perp$ 满足严格对合性 $A^{\perp\perp}\equiv A$ 及 De Morgan 对偶：$(A\otimes B)^\perp = A^\perp \mathbin{\wp} B^\perp$、$(A\mathbin{\wp} B)^\perp = A^\perp\otimes B^\perp$。由此乘法片段 **MLL** 的单侧矢列规则极度对称：

$$
\frac{}{\vdash A, A^\perp}\;(\mathrm{Ax}),\qquad
  \frac{\vdash \Gamma, A \quad \vdash \Delta, B}{\vdash \Gamma, \Delta, A\otimes B}\;(\otimes),\qquad
  \frac{\vdash \Gamma, A, B}{\vdash \Gamma, A\mathbin{\wp} B}\;(\mathbin{\wp}),\qquad
  \frac{\vdash \Gamma, A \quad \vdash A^\perp, \Delta}{\vdash \Gamma, \Delta}\;(\mathrm{Cut}).
$$

矢列推导存在大量无意义的规则交错（如对互不干扰分支先做 $\otimes$ 还是先做 $\mathbin{\wp}$）。**证明网**（proof net）去掉顺序外壳，仅保留公式语法树（$\otimes,\mathbin{\wp}$ 节点）与公理连线（`axiom links`，$A$ 与 $A^\perp$ 相连）构成的图结构（**proof structure**）。并非每张合法连线图都来自真正的 **MLL** 证明，必须检验无死锁与连通性：

> [!IMPORTANT] 定理 3.4（Danos–Regnier 正确性判准）
> 给定一个 **MLL** 证明结构 $\mathcal{R}$。对 $\mathcal{R}$ 中的每一个 $\mathbin{\wp}$ 节点，任选保留其左前提边或右前提边（删去另一条），所得无向图称为 $\mathcal{R}$ 的一个**切换**（switching）。则 $\mathcal{R}$ 是对应于某个有效无切 **MLL** 推导的**证明网**，当且仅当 $\mathcal{R}$ 的**每一个切换都是连通且无环的图（即一棵树）**。

如卷一·第 12 章所述，线性逻辑在范畴论中精确对应**$*$-自治范畴**（symmetric monoidal closed category with a dualizing object $\bot$），证明网则是消除顺序语法冗余的弦图演算原型，直接连接线性类型系统与量子线路不可克隆定理（禁止对量子态做收缩复制与弱化丢弃）。

### 3.3.2 亚结构逻辑光谱：相干逻辑与 Lambek 演算

按保留/撤去的三条结构规则（交换 $\mathrm{X}$、弱化 $\mathrm{W}$、收缩 $\mathrm{C}$），可排布完整的亚结构逻辑谱系：

- **相干逻辑**（relevance logic）：保留 $\mathrm{X},\mathrm{C}$ 而撤去弱化 $\mathrm{W}$，确保前提必真正用于结论推导（拒绝爆炸原理与 $A\to(B\to A)$）；
- **仿射逻辑**（affine logic）：保留 $\mathrm{X},\mathrm{W}$ 而撤去收缩 $\mathrm{C}$（每项资源至多用一次，如 Rust 的所有权移动语义）；
- **Lambek 演算**（非交换线性逻辑）：同时撤去 $\mathrm{X},\mathrm{W},\mathrm{C}$，蕴含分裂为左除 $A\backslash B$ 与右除 $B/A$，广泛用于形式语法与范畴语法分析（语序不可随意交换）。

![矢量示意图](./figures/tikz-6168551be4.svg)

> [!WARNING] 模态逻辑与直觉主义逻辑中两处常见混淆
> (1) **混淆 $\mathbf{GL}$ 的“无无穷上升链”与 $\mathbf{S4}$ 传递性**：$\mathbf{GL}$ 框架必须是*反自反*的——只要某个世界出现自环 $wRw$，取 $V(p)=W\setminus\{w\}$，则 $w\models\Box(\Box p\to p)$ 而 $w\not\models\Box p$，Löb 公理即被证伪（自环给出无穷上升链 $wRwRw\cdots$）；
>   (2) **在直觉主义 Kripke 模型里将 $w\not\Vdash A$ 当成 $w\Vdash\neg A$**：前者仅表示当前信息态 $w$ 尚未证实 $A$（将来扩展 $u\ge w$ 仍可能证实 $A$），而后者要求在*所有未来世界* $u\ge w$ 中都永远不可能证实 $A$。

## 3.4 代码镜像：有限 Kripke 模型检验与互模拟商缩减

### Python：有限 Kripke 模型检验器与互模拟最小商模型构造

下方纯标准库脚本实现：(1) 对模态公式语法树在有限 Kripke 模型上做精确求值；(2) 通过分区细化算法计算给定模型上的最大互模拟等价关系并构造最小商模型，随后验证原世界与商世界在代表性模态公式上真值完全一致。

```python
# 模态公式 AST: ("p", name) | ("not", f) | ("and", f, g) | ("imp", f, g) | ("box", f)
def eval_modal(model, w, f):
    W, R, V = model
    op = f[0]
    if op == "p":
        return f[1] in V.get(w, set())
    if op == "not":
        return not eval_modal(model, w, f[1])
    if op == "and":
        return eval_modal(model, w, f[1]) and eval_modal(model, w, f[2])
    if op == "imp":
        return (not eval_modal(model, w, f[1])) or eval_modal(model, w, f[2])
    if op == "box":
        return all(eval_modal(model, u, f[1]) for u in R.get(w, set()))
    raise ValueError(op)

def bisim_quotient(model, props):
    W, R, V = model
    # 初始按原子真值签名分块
    cls = {}
    for w in W:
        sig = tuple(p in V.get(w, set()) for p in props)
        cls[w] = sig
    # 迭代分区细化直至不动点
    while True:
        new_cls = {}
        for w in W:
            succ_sigs = frozenset(cls[u] for u in R.get(w, set()))
            new_cls[w] = (cls[w], succ_sigs)
        # 压缩为整数编号
        uniq = {s: i for i, s in enumerate(sorted(set(new_cls.values()), key=str))}
        nxt = {w: uniq[new_cls[w]] for w in W}
        if len(set(nxt.values())) == len(set(cls.values())):
            cls = nxt
            break
        cls = nxt
    qW = sorted(set(cls.values()))
    qR = {c: set() for c in qW}
    qV = {c: set() for c in qW}
    for w in W:
        cw = cls[w]
        qV[cw] = set(V.get(w, set()))
        for u in R.get(w, set()):
            qR[cw].add(cls[u])
    return (qW, qR, qV), cls

# 构造 4 世界模型: w1 与 w2 互模拟 (均看得到 w3), w0 为根
W = [0, 1, 2, 3]
R = {0: {1, 2, 3}, 1: {3}, 2: {3}, 3: set()}
V = {0: set(), 1: {"p"}, 2: {"p"}, 3: {"q"}}
model = (W, R, V)

# 当前框架是有限严格偏序 (传递且反自反), 检验 Loeb 公理成立
box_p = ("box", ("p", "p"))
lob_f = ("imp", ("box", ("imp", ("box", ("p", "q")), ("p", "q"))), ("box", ("p", "q")))
print("GL valid on finite DAG:", all(eval_modal(model, w, lob_f) for w in W))

qmodel, cmap = bisim_quotient(model, ["p", "q"])
print("Original worlds:", len(W), "-> Quotient worlds:", len(qmodel[0]), "map:", cmap)
test_f = ("box", ("and", ("p", "p"), ("box", ("p", "q"))))
ok = all(eval_modal(model, w, test_f) == eval_modal(qmodel, cmap[w], test_f) for w in W)
print("Bisimulation preserves modal formula:", ok)
```

  **运行结果与观察**：在有限严格偏序 DAG 上 Löb 公理 $\mathbf{GL}$ 在全部 $4$ 个世界均成立（`True`）；分区细化自动识别出世界 $1$ 与世界 $2$ 互模拟，将 $4$ 世界模型无损压缩至 $3$ 世界商模型，测试公式真值完全一致。

> [!NOTE] 从非经典逻辑走向力迫、Topos 与线性量子
> 本章的模态框架在后续各卷反复登场：第 9 章将集合论力迫扩展视作可达关系确立 $\mathbf{S4.2}$ 力迫模态逻辑；第 11 章把直觉主义 Heyting 代数升级为 Topos 内部逻辑（呼应卷一·第 11 章）；而线性逻辑与 MLL 证明网则与卷一·第 12 章弦图演算及量子信息不可克隆原理一脉相承。

## 本章习题

1. **3.1** **[基础]**  (1) 证明 $\mathbf{S4}$ 公理 $\mathbf{T}$ 与 $\mathbf{4}$ 在任意自反且传递的 Kripke 框架上有效；(2) 构造一个 $2$-世界自反传递框架与赋值，严格证伪 $\mathbf{S5}$ 公理 $\mathbf{5}:\Diamond p\to\Box\Diamond p$ 与对称公理 $\mathbf{B}:p\to\Box\Diamond p$。
2. **3.2** **[基础]**  构造极简的直觉主义遗传 Kripke 模型，分别严格证伪排中律 $p\lor\neg p$ 与 Peirce 定律 $((p\to q)\to p)\to p$（列出可达偏序、赋值与反例世界）。
3. **3.3** **[进阶]**  (1) 证明 Kripke 框架 $\mathcal{F}=(W,R)$ 上 Löb 公理 $\Box(\Box p\to p)\to\Box p$ 有效，当且仅当 $R$ 传递且*逆良基*（不存在无穷上升链 $w_0 R w_1 R w_2 R \cdots$）；(2) 在语法系统 $\mathbf{GL}=\mathbf{K}+\Box(\Box\varphi\to\varphi)\to\Box\varphi$ 中仅用规则推导 Löb 规则（$\vdash\Box\varphi\to\varphi \implies \vdash\varphi$）以及传递公理 $\mathbf{4}:\Box p\to\Box\Box p$（提示：对 $q\coloneqq p\land\Box p$ 应用 $\mathbf{GL}$）。
4. **3.4** **[进阶]**  利用第 3.2 节 Gödel–Gentzen 双否定翻译 $(-)^N$，验证：(1) 经典 `MP` 在 **LJ** 中原样保持；(2) 经典排中律的双否定翻译 $(A\lor\neg A)^N$ 在直觉主义逻辑 **LJ** 中可导；(3) 经典双重否定消去 $(\neg\neg A\to A)^N$ 在 **LJ** 中可导。
5. **3.5** **[挑战]**  （**Kripke 粘合法证明直觉主义析取性质**）假设 $\not\vdash_{\mathbf{IPC}} A$ 且 $\not\vdash_{\mathbf{IPC}} B$。由遗传 Kripke 完备性分别取带根反模型 $(\mathcal{M}_1, r_1)$（$r_1\not\Vdash A$）与 $(\mathcal{M}_2, r_2)$（$r_2\not\Vdash B$），且不交。添入一个全新的根节点 $r_0$（令 $r_0 \le w$ 对一切世界成立，且 $r_0$ 不满足任何原子变元），证明合并模型 $\mathcal{M}$ 仍满足遗传性、对一切已有世界保留原力迫真值，且 $r_0\not\Vdash A\lor B$，从而 $\not\vdash_{\mathbf{IPC}} A\lor B$。
6. **3.6** **[编程]**  编写纯 Python 的 **MLL** 证明网 Danos–Regnier 正确性检查器：以节点表（原子叶、$\otimes$、$\mathbin{\wp}$、公理连边）表示证明结构，枚举全部 $2^{|\mathbin{\wp}|}$ 种切换，用并查集/DFS 验证每种切换均为连通无环树。分别测试：(a) 一张合法的 $(A\otimes B)\mathbin{\wp}(A^\perp\mathbin{\wp} B^\perp)$ 证明网（应通过）；(b) 一张含环的非法连线图（如在错误的 $\otimes/\mathbin{\wp}$ 配对下触发环或断连，应被拒绝）。
