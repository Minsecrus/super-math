# 第 10 章 一阶逻辑、证明论、SMT 与 Gödel 不完备定理

> [!TIP] 形式推演、语义模型与自指极限的三重边界
> 数理逻辑将“数学证明”本身变成了数学研究的对象，从而在语法（有限符号推导）与语义（抽象模型真值）之间建立精确对应，并刻画形式系统的内在局限：
>
> 1. **完备性与紧致性（逻辑的广度）**：若一张无限图的任意有限子图都可 $3$-着色，能否把这些局部涂法拼成整张图的 $3$-着色？随意拼接难免冲突，关键在于像 Henkin 构造那样逐步扩展并始终保留“一致可延拓性”。一阶逻辑的完备性定理将语义蕴含精确等价于有限形式证明，顺势推出紧致性与非标准模型的存在。
> 2. **切消、量词消去与自动求解（证明的算法化）**：Gentzen 的矢列演算切消定理消除了推导中的“外援引理”，赋予纯逻辑子公式性质；对 Presburger 算术与实闭域，量词消去给出完全判定算法；而现代 `DPLL(T)` 框架把布尔 SAT 搜索与差分逻辑、同余闭包等专门理论求解器耦合，使大规模约束自动化验证成为现实。
> 3. **算术编码与不完备性（公理化的局限）**：一旦理论足够强以表达自然数的加法与乘法（哪怕弱至 Robinson $Q$），符号串与有限证明便可编为自然数；对角引理由此催生“断言自身不可证”的句子，迫使任何一致、有效公理化的算术理论既不完备，也无法在内部证明自身一致性。

## 10.1 一阶语法语义、Henkin 完备性、紧致性与 Löwenheim–Skolem 定理

> [!NOTE] 定义 10.1（一阶语言、结构语义与语法可推性）
> 一个**一阶语言** $\mathcal{L}$ 由常元符号、函数符号与关系符号（附带元数）组成，逻辑联结词与量词取 $\neg,\land,\exists$ 与等号 $=$（其余联结词与 $\forall$ 作缩写）。由变元、常元与函数符号递归生成**项**；由原子公式 $t_1=t_2$ 及 $R(t_1,\dots,t_k)$ 经联结词与量词递归生成**公式**；不含自由变元的公式称为**句子**。
>
> 一个 $\mathcal{L}$-**结构** $\mathcal{M}=(M,\cdot^{\mathcal{M}})$ 给出非空论域 $M$ 及各常元、函数与关系符号在 $M$ 上的解释。按 Tarski 递归定义满足关系 $\mathcal{M}\models\varphi[\alpha]$（$\alpha$ 为变元赋值）；对句子集 $\Gamma$ 与句子 $\varphi$：
>
> - **语义蕴含** $\Gamma\models\varphi$：凡满足 $\Gamma$ 全部句子的结构 $\mathcal{M}$ 均满足 $\varphi$；
> - **语法可推性** $\Gamma\vdash\varphi$：在经典一阶带等号证明系统（如自然演绎或 Hilbert/Gentzen 演算）中，存在仅引用 $\Gamma$ 中有限条前提的有限形式证明导出 $\varphi$。称 $\Gamma$ **一致**（consistent），若 $\Gamma\not\vdash\bot$（其中 $\bot$ 为矛盾式）。
>
> **可靠性**（soundness）断言 $\Gamma\vdash\varphi\implies\Gamma\models\varphi$；**完备性**（completeness）断言其逆蕴含 $\Gamma\models\varphi\implies\Gamma\vdash\varphi$。

经典一阶逻辑最核心的元定理表明，语法一致性与语义可满足性完全等价。以下以可数语言为例给出完整的 Henkin 项模型构造证明（不可数语言只须将归纳替换为超限归纳）。

> [!IMPORTANT] 定理 10.2（Gödel 一阶逻辑完备性定理（Henkin 构造））
> 设 $\mathcal{L}$ 为可数一阶语言，$\Gamma$ 为 $\mathcal{L}$-句子集。则 $\Gamma$ 语法一致当且仅当 $\Gamma$ 存在一个至多可数论域的模型 $\mathcal{M}\models\Gamma$。由此立得强完备性：对任意句子 $\varphi$，$\Gamma\models\varphi \iff \Gamma\vdash\varphi$。

**证明.** **可靠性（$\Leftarrow$）**：对有限推导长度归纳，所有逻辑与等号公理在任意结构中恒真，分离规则与全称概括保持真值，故有模型必无矛盾推导。

**完备性（$\Rightarrow$，Henkin 模型存在性）**：设 $\Gamma$ 一致。向 $\mathcal{L}$ 添入可数无穷个全新常元符号 $C=\{c_0,c_1,c_2,\dots\}$，构成扩张语言 $\mathcal{L}'\coloneqq\mathcal{L}\cup C$。因 $\mathcal{L}'$ 仍可数，将全体至多含一个自由变元 $x$ 的 $\mathcal{L}'$-公式排成序列 $\{\varphi_k(x)\}_{k\ge 0}$。按递归定义句子集链 $\Gamma_0\subseteq\Gamma_1\subseteq\cdots$：置 $\Gamma_0\coloneqq\Gamma$；给定 $\Gamma_k$，选取尚未在 $\Gamma_k$ 与 $\varphi_k$ 中出现过的首个新常元 $c_{n_k}\in C$，令

$$
\Gamma_{k+1} \coloneqq \Gamma_k \cup \bigl\{\exists x\,\varphi_k(x)\to\varphi_k(c_{n_k})\bigr\}.
$$

验证每步保持一致性：若 $\Gamma_{k+1}\vdash\bot$，则由演绎定理与经典命题逻辑，$\Gamma_k\vdash\exists x\,\varphi_k(x)$ 且 $\Gamma_k\vdash\neg\varphi_k(c_{n_k})$。因 $c_{n_k}$ 是未在 $\Gamma_k$ 与 $\varphi_k$ 中出现的新常元，将证明中的 $c_{n_k}$ 替换为新自由变元并用全称概括，即得 $\Gamma_k\vdash\forall x\,\neg\varphi_k(x)$，即 $\Gamma_k\vdash\neg\exists x\,\varphi_k(x)$，与 $\Gamma_k$ 一致矛盾。令 $\Gamma_\omega\coloneqq\bigcup_{k\ge 0}\Gamma_k$。由于任意形式证明仅使用有限条前提，必落入某个 $\Gamma_k$ 内，故 $\Gamma_\omega$ 一致且具备**见证性质**（每个 $\exists x\,\varphi(x)$ 皆有对应常元见证公理）。

接着作 **Lindenbaum 极大一致扩张**：将全部 $\mathcal{L}'$-句子排为 $\{\psi_m\}_{m\ge 0}$，置 $\Delta_0\coloneqq\Gamma_\omega$；若 $\Delta_m\cup\{\psi_m\}$ 一致则置 $\Delta_{m+1}\coloneqq\Delta_m\cup\{\psi_m\}$，否则置 $\Delta_{m+1}\coloneqq\Delta_m\cup\{\neg\psi_m\}$（二者必至少其一一致，否则由反证法 $\Delta_m\vdash\bot$）。令 $\Gamma^*\coloneqq\bigcup_{m\ge 0}\Delta_m$，则 $\Gamma^*$ 极大一致：对每个 $\mathcal{L}'$-句子 $\psi$，恰有 $\psi\in\Gamma^*$ 或 $\neg\psi\in\Gamma^*$ 其一成立，且对语法推演封闭（$\Gamma^*\vdash\psi\implies\psi\in\Gamma^*$）。

最后构造**商项模型** $\mathcal{M}$：记 $T$ 为全体闭 $\mathcal{L}'$-项（不含自由变元）之集，显然 $T$ 可数非空。在 $T$ 上定义关系 $t_1\sim t_2 \iff (t_1=t_2)\in\Gamma^*$。由等号的自反、对称、传递公理，$\sim$ 是等价关系。取论域为商集 $M\coloneqq T/\!\sim$（至多可数），并定义解释：

$$
\begin{aligned}
c^{\mathcal{M}} &\coloneqq[c], \qquad
  f^{\mathcal{M}}([t_1],\dots,[t_k]) \coloneqq [f(t_1,\dots,t_k)], \\
  R^{\mathcal{M}}([t_1],\dots,[t_k]) &\iff R(t_1,\dots,t_k)\in\Gamma^*.
\end{aligned}
$$

等号替换公理确保上述定义不依赖代表元选取。对 $\mathcal{L}'$-句子 $\psi$ 的结构复杂度归纳证明**真值引理**：$\mathcal{M}\models\psi\iff \psi\in\Gamma^*$。

- 原子句由定义直接成立（闭项值易验 $t^{\mathcal{M}}=[t]$）；
- $\psi=\neg\theta$ 与 $\psi=\theta_1\land\theta_2$ 由 $\Gamma^*$ 的极大一致性直接传递；
- $\psi=\exists x\,\varphi(x)$：若 $\mathcal{M}\models\exists x\,\varphi(x)$，存在闭项 $t$ 使 $\mathcal{M}\models\varphi(t)$，归纳假设给 $\varphi(t)\in\Gamma^*$，由存在引入规则得 $\exists x\,\varphi(x)\in\Gamma^*$。反之若 $\exists x\,\varphi(x)\in\Gamma^*$，由见证公理 $\bigl(\exists x\,\varphi(x)\to\varphi(c)\bigr)\in\Gamma_\omega\subseteq\Gamma^*$ 及分离规则得 $\varphi(c)\in\Gamma^*$，归纳假设给 $\mathcal{M}\models\varphi(c)$，故 $\mathcal{M}\models\exists x\,\varphi(x)$。

将 $\mathcal{M}$ 遗忘新常元 $C$ 限制回原语言 $\mathcal{L}$，即得满足 $\Gamma$ 的至多可数模型。最后，若 $\Gamma\models\varphi$，则 $\Gamma\cup\{\neg\varphi\}$ 无模型，由模型存在性逆否必不一致，故 $\Gamma\vdash\varphi$。 $\blacksquare$

> [!IMPORTANT] 推论 10.3（一阶紧致性与 Löwenheim–Skolem 定理）
> 设 $\mathcal{L}$ 为可数一阶语言，$\Gamma$ 为 $\mathcal{L}$-句子集。
>
> 1. **紧致性定理**：$\Gamma$ 有模型当且仅当 $\Gamma$ 的每个有限子集均有模型。
> 2. **向下与向上 Löwenheim–Skolem 定理**：若 $\Gamma$ 有无限模型，则对任意无限基数 $\kappa$，$\Gamma$ 均存在基数恰为 $\kappa$ 的模型（特别地，恒有可数无限模型与不可数模型）。

**证明.** (1) 若 $\Gamma$ 无模型，由定理 10.2 有 $\Gamma\vdash\bot$。因形式证明仅使用有限条前提，存在有限子集 $\Gamma_0\subseteq\Gamma$ 使 $\Gamma_0\vdash\bot$；由可靠性，$\Gamma_0$ 无模型。逆向显然。

(2) 设 $\Gamma$ 有无限模型，则 $\Gamma$ 一致且不含有限大小上界句，加入新句族 $\{\exists x_1\dots\exists x_n\bigwedge_{i<j} x_i\neq x_j : n\ge 2\}$ 仍有限可满足，由定理 10.2 即得可数无限模型（向下部分）。对任意不可数基数 $\kappa$，向语言添入 $\kappa$ 个新常元 $\{d_\alpha : \alpha<\kappa\}$ 及公理集 $\Sigma\coloneqq\Gamma\cup\{d_\alpha\neq d_\beta : \alpha<\beta<\kappa\}$；任意有限子集仅涉及有限个 $d_\alpha$，可在原无限模型中赋予互异元素而满足，由（一般语言的）紧致性得基数 $\ge\kappa$ 的模型，再在带 $\kappa$ 个常元的语言中作 Henkin 项模型即可把基数精确控制在 $\kappa$。 $\blacksquare$

#### 例 10.4（紧致性的两个典型应用与二阶逻辑的反例）

1. **De Bruijn–Erd\H{o}s 无限图着色定理**：设无向图 $G=(V,E)$ 的每个有限导出子图均可 $k$-着色。为每点 $v\in V$ 与每色 $j\in[k]$ 引入命题变元（零元谓词）$P_{v,j}$，写入句子集 $\Gamma$：每点至少一色 $\bigvee_{j=1}^k P_{v,j}$，至多一色 $\neg(P_{v,j}\land P_{v,\ell})$（$j\neq\ell$），每条边 $uv\in E$ 两端异色 $\neg(P_{u,j}\land P_{v,j})$。任意有限子集 $\Gamma_0\subseteq\Gamma$ 仅涉及有限顶点集 $V_0$，由 $G[V_0]$ 的 $k$-着色即得模型。由紧致性，$\Gamma$ 有全局模型，直接读出整张无限图 $G$ 的 $k$-着色。
2. **非标准算术模型与二阶逻辑紧致性失效**：设 $\mathrm{Th}({\mathbb{N}})$ 为标准自然数结构 $({\mathbb{N}},0,S,+,\cdot,<)$ 上全体真一阶句子之集。引入新常元 $c$ 并令 $\Gamma\coloneqq\mathrm{Th}({\mathbb{N}})\cup\{c>\overline{n} : n\in{\mathbb{N}}\}$。任意有限子集 $\Gamma_0$ 仅含有限个不等式 $c>\overline{n_1},\dots,c>\overline{n_r}$，在 ${\mathbb{N}}$ 中将 $c$ 解释为 $1+\max n_j$ 即可满足。由紧致性，$\Gamma$ 存在模型 $\mathcal{M}$：它与 ${\mathbb{N}}$ 满足完全相同的一阶句子，却包含大于一切标准数码 $\overline{n}$ 的“非标准无穷大元”$c^{\mathcal{M}}$。相反，在*二阶逻辑*中允许对任意子集量化，二阶归纳公理在同构意义下唯一刻画 ${\mathbb{N}}$，故上述 $\Gamma$ 在二阶逻辑中虽有限可满足却无模型——这构成二阶逻辑丧失紧致性与完备性的经典反例。

完备性与紧致性构成了现代**模型论**（model theory）的起点。模型论进一步借助组合博弈刻画一阶语言的表达极限，通过超积给出紧致性的纯代数构造，并按完备理论在不同基数上的同构刚性（范畴性）与可定义集几何（稳定性与 $o$-极小性）对数学结构进行精细分类。

> [!NOTE] 定义 10.5（Ehrenfeucht–Fra\"issé 往返博弈与超积构造）
> 1. **Ehrenfeucht–Fra\"issé（EF）博弈**：设 $\mathcal{A},\mathcal{B}$ 为同一有限关系语言 $\mathcal{L}$ 的两个结构，$r\in{\mathbb{N}}$。$r$-轮 **EF 往返博弈** $\mathrm{EF}_r(\mathcal{A},\mathcal{B})$ 在破坏者（Spoiler）与复制者（Duplicator）之间进行：第 $k$ 轮（$1\le k\le r$），破坏者任选一结构并在其中挑选一元素（$a_k\in A$ 或 $b_k\in B$），复制者在另一结构中回应一元素。$r$ 轮结束后，复制者获胜当且仅当对应关系 $a_k\mapsto b_k$（$1\le k\le r$）构成**部分同构**（保持等号与全部关系符号）。
> 2. **超滤子与超积**：非空指标集 $I$ 上的**超滤子**（ultrafilter）$\mathcal{U}\subseteq 2^I$ 是满足 $\emptyset\notin\mathcal{U}$、向上封闭、对有限交封闭且对任意 $S\subseteq I$ 恰有 $S\in\mathcal{U}$ 或 $I\setminus S\in\mathcal{U}$ 其一成立的极大真滤子。给定 $\mathcal{L}$-结构族 $\{\mathcal{M}_i\}_{i\in I}$，在笛卡尔积 $\prod_{i\in I} M_i$ 上定义等价关系 $f\sim_{\mathcal{U}} g\iff \{i\in I : f(i)=g(i)\}\in\mathcal{U}$，商集 $M\coloneqq (\prod_i M_i)/{\sim_{\mathcal{U}}}$ 上按 $\mathcal{U}$-大集逐点定义函数与关系解释（如 $R^{\mathcal{M}}([f_1],\dots,[f_k])\iff \{i : \mathcal{M}_i\models R(f_1(i),\dots,f_k(i))\}\in\mathcal{U}$），所得结构称为**超积**（ultraproduct），记作 $\prod_{i\in I}\mathcal{M}_i/\mathcal{U}$。

> [!IMPORTANT] 定理 10.6（Ehrenfeucht–Fra\"issé 表达定理与 Ł{}o\'s 超积定理）
> 1. **EF 表达定理**：对有限关系语言 $\mathcal{L}$ 与任意 $r\in{\mathbb{N}}$，复制者在 $\mathrm{EF}_r(\mathcal{A},\mathcal{B})$ 中存在必胜策略，当且仅当 $\mathcal{A}$ 与 $\mathcal{B}$ 满足完全相同的量词嵌套深度（quantifier rank）不超过 $r$ 的一阶句子（记作 $\mathcal{A}\equiv_r\mathcal{B}$）。
> 2. **Ł{}o\'s 定理**：对超积 $\mathcal{M}=\prod_{i\in I}\mathcal{M}_i/\mathcal{U}$、任意一阶公式 $\varphi(x_1,\dots,x_k)$ 及 $[f_1],\dots,[f_k]\in M$，成立
>
> $$
> \mathcal{M}\models\varphi([f_1],\dots,[f_k])
>     \iff \bigl\{i\in I : \mathcal{M}_i\models\varphi(f_1(i),\dots,f_k(i))\bigr\}\in\mathcal{U}. \tag{10.1}
> $$
>
>   由此可不经语法证明系统直接给出紧致性定理的纯代数证明。

**证明.** (1) 对轮数 $r$ 作归纳。有限关系语言中给定自由变元个数与量词深度 $\le r$ 的公式在逻辑等价意义下仅有有限个（由有限个特征 Scott/Hintikka 句刻画）。当 $r=0$ 时，复制者获胜即空元组满足相同无量词句。从 $r$ 到 $r+1$：破坏者选取 $a\in A$（或 $b\in B$），复制者可回应 $b\in B$ 使 $(\mathcal{A},a)\equiv_r(\mathcal{B},b)$，恰等价于 $\mathcal{A}$ 与 $\mathcal{B}$ 对任意深度 $\le r$ 公式 $\psi(x)$ 的存在量化 $\exists x\,\psi(x)$ 具有相同真值。利用 EF 博弈可立即证明有限图的“连通性”与“顶点数为偶数”均不可用任何一阶句子定义（直接衔接第 12 章的描述复杂度与 Fagin 定理）。

(2) 对公式 $\varphi$ 的结构作归纳。原子公式由超积定义直接成立；合取 $\varphi_1\land\varphi_2$ 由超滤子对有限交封闭与向上封闭传递；否定 $\neg\varphi$ 由超滤子极大性（$S\notin\mathcal{U}\iff I\setminus S\in\mathcal{U}$）传递；存在量词 $\exists y\,\psi(\vec{x},y)$：若右端集合 $A\coloneqq\{i : \mathcal{M}_i\models\exists y\,\psi(\vec{f}(i),y)\}\in\mathcal{U}$，借助选择公理对每个 $i\in A$ 选取见证元 $g(i)\in M_i$ 使 $\mathcal{M}_i\models\psi(\vec{f}(i),g(i))$（对 $i\notin A$ 任取元素），则由归纳假设 $\mathcal{M}\models\psi([\vec{f}],[g])$，反向显然。

**紧致性的超积证明**：设句子集 $\Gamma$ 有限可满足。取指标集 $I\coloneqq\mathcal{P}_{\mathrm{fin}}(\Gamma)$（$\Gamma$ 的全部有限子集），对每个 $s\in I$ 任取模型 $\mathcal{M}_s\models s$。令 $U_\varphi\coloneqq\{s\in I : \varphi\in s\}$（$\varphi\in\Gamma$）。任意有限族 $U_{\varphi_1}\cap\dots\cap U_{\varphi_m}$ 均包含 $\{\varphi_1,\dots,\varphi_m\}$ 而非空，故族 $\{U_\varphi\}$ 具备有限交性质，由 Zorn 引理可扩张为 $I$ 上的超滤子 $\mathcal{U}$。对每个 $\varphi\in\Gamma$ 均有 $\{s\in I : \mathcal{M}_s\models\varphi\}\supseteq U_\varphi\in\mathcal{U}$，由 (10.1) 立得超积 $\prod_{s\in I}\mathcal{M}_s/\mathcal{U}\models\Gamma$。 $\blacksquare$

> [!IMPORTANT] 定理 10.7（Ryll–Nardzewski 可数范畴性、Morley 范畴性定理与稳定性/$o$-极小性）
> 设 $T$ 为可数一阶语言中的完备理论且无有限模型。称 $T$ 为**$\kappa$-范畴的**（$\kappa$-categorical），若 $T$ 的全部基数为 $\kappa$ 的模型彼此同构。记 $S_n(T)$ 为 $T$ 上全部极大一致 $n$-变元公式集（即**完备 $n$-型**，complete $n$-types）构成的空间。
>
> 1. **Ryll–Nardzewski 定理**：$T$ 是 $\aleph_0$-范畴的，当且仅当对一切 $n\ge 1$，完备 $n$-型空间 $S_n(T)$ 有限（等价地，每个 $n$ 上仅有有限个不等价的 $n$-元公式；典型范例是无端点稠密全序理论 $\mathrm{DLO}$，Cantor 往返论证给出其唯一可数模型 $({\mathbb{Q}},<)$）。
> 2. **Morley 范畴性定理**：若 $T$ 对*某一个*不可数基数 $\kappa$ 是 $\kappa$-范畴的，则 $T$ 对*一切*不可数基数 $\lambda$ 均为 $\lambda$-范畴的（例如特征 $p$ 代数闭域理论 $\mathrm{ACF}_p$ 并非 $\aleph_0$-范畴，但对任意不可数基数 $\kappa$ 均由超越次数唯一决定同构型，参见卷三·第 7 章）。
> 3. **稳定性与 $o$-极小性**：在 Shelah 分类理论中，称 $T$ 为**$\kappa$-稳定的**，若对任意模型 $\mathcal{M}\models T$ 及基数 $\le\kappa$ 的参数集 $A\subseteq M$，带参数 $1$-型空间满足 $|S_1(A)|\le\kappa$；若存在无限基数 $\kappa$ 使 $T$ 为 $\kappa$-稳定，则称 $T$ 为**稳定的**。稳定性等价于禁止**序性质**（即不存在一阶公式 $\varphi(\bar{x},\bar{y})$ 与模型 $\mathcal{M}\models T$ 中的无穷元组序列 $\{\bar{a}_i\}_{i<\omega}$ 使得 $\mathcal{M}\models\varphi(\bar{a}_i,\bar{a}_j)\iff i<j$；如 $\mathrm{ACF}_p$ 稳定，而 $\mathrm{DLO},\mathrm{PA}$ 以及不能一阶定义无限线性序的随机图理论均不稳定）。在不稳定的有序结构一侧，若稠密线性序结构 $(M,<,\dots)$ 中一切带参数一阶可定义的一元子集皆为有限个点与开区间之并，则称其为**$o$-极小结构**（$o$-minimal structure）：例如实闭域 $({\mathbb{R}},0,1,+,\cdot,<)$ 由 Tarski–Seidenberg 量词消去（命题 10.12(2)）具备 $o$-极小性，其全部高维可定义集享有胞腔分解与驯顺拓扑性质，彻底排除了 ${\mathbb{Z}}\subset{\mathbb{R}}$ 等病理离散集的出现。

## 10.2 Gentzen 矢列演算切消、量词消去与 `DPLL(T)` SMT

Hilbert 式公理系统虽便于元定理归纳，却极不适于逆向搜索证明。Gentzen 的矢列演算与现代 SMT 求解器为证明结构分析与自动判定奠定了算法基础。

> [!NOTE] 定义 10.8（Gentzen 矢列演算 $\mathbf{LK}$ 与切规则）
> 一个**矢列**（sequent）形如 $\Gamma\Rightarrow\Delta$，其中 $\Gamma,\Delta$ 为有限公式序列，语义上解释为 $\bigwedge\Gamma\to\bigvee\Delta$（空前件作 $\top$，空后件作 $\bot$）。演算 $\mathbf{LK}$ 由恒等公理 $A\Rightarrow A$、结构规则（弱化、收缩、交换）、逻辑左右引入规则（例如合取与全称规则
>
> $$
> \frac{A,\Gamma\Rightarrow\Delta}{A\land B,\Gamma\Rightarrow\Delta}\;(\land\mathrm{L}),\quad
>   \frac{\Gamma\Rightarrow\Delta,A \quad \Gamma\Rightarrow\Delta,B}{\Gamma\Rightarrow\Delta,A\land B}\;(\land\mathrm{R}),\quad
>   \frac{\Gamma\Rightarrow\Delta,A(y)}{\Gamma\Rightarrow\Delta,\forall x\,A(x)}\;(\forall\mathrm{R}^*)
> $$
>
> 其中 $(\forall\mathrm{R}^*)$ 要求特征变元 $y$ 不在结论中自由出现），以及拼接中间引理 $A$ 的**切规则**（Cut）组成：
>
> $$
> \frac{\Gamma\Rightarrow\Delta, A \qquad A,\Pi\Rightarrow\Lambda}{\Gamma,\Pi\Rightarrow\Delta,\Lambda}\;(\mathrm{Cut}).
> $$

切规则对应数学写作中“先证引理 $A$，再借 $A$ 推结论”的常规做法。Gentzen 发现，对于纯一阶逻辑，一切中间引理在理论上都可完全消除。

> [!IMPORTANT] 定理 10.9（Gentzen 切消定理（Hauptsatz））
> 任意在 $\mathbf{LK}$ 中可导的矢列 $\Gamma\Rightarrow\Delta$ 均存在一个完全不使用切规则的**无切推导**。由此立得：
>
> 1. **子公式性质**：无切推导中出现的每一个公式，皆是结论矢列 $\Gamma\Rightarrow\Delta$ 中某个公式的子公式（项替换意义下）；
> 2. **纯语法一致性**：空矢列 $\Rightarrow$ 在 $\mathbf{LK}$ 中不可导（因任何非切规则均至少在结论中保留一个公式，故无法由公理无切推出空矢列）。

**证明要点与推论推导.** 对切规则作关于“切公式复杂度 $d(A)$（逻辑联结词与量词总数）与两前提推导高度之和 $h$”的双重字典序归纳（更准确地，以**混合规则** `Mix` 一次性消除目标侧的所有 $A$ 副本以绕过收缩规则干扰）。若 $A$ 在左右前提中皆为主引入公式，则拆解主联结词将切降阶至复杂度严格小于 $d(A)$ 的子公式（如例 10.13）；否则将切向上推越另一侧的无关规则，保持 $d(A)$ 不变而严格减小高度 $h$，直至抵达恒等公理 $A\Rightarrow A$ 消去切。

(1) 在 $\mathbf{LK}$ 的全部非切规则中，前提里的每个公式均是结论里某个公式的子公式（量词规则允许以项代换约束变元），由对推导高度的归纳立得子公式性质。

(2) 空矢列 $\Rightarrow$ 不含任何公式，既不是公理 $A\Rightarrow A$，也不可能是任何逻辑引入规则或结构规则的结论（因为这些规则的结论至少在左部或右部保留一个公式）。结合切消定理，$\mathbf{LK}$ 中不存在空矢列的任何推导，从而得到纯语法的一致性证明。 $\blacksquare$

不过，消除切规则可能导致证明长度发生非初等（指数塔级）膨胀——引理虽不增加可证定理集合，却能以超指数级压缩证明体积。

> **注 10.10（切消与 Craig 插值定理）**：
对无切 $\mathbf{LK}$ 推导作结构归纳，还能直接证明 **Craig 插值定理**：若 $\models A\to B$，则必存在仅使用 $A$ 与 $B$ 公共非逻辑符号的公式 $I$（插值公式），使 $\models A\to I$ 且 $\models I\to B$。在现代软件模型检验与 SMT 求解中，理论冲突证明的 Craig 插值被广泛用于自动合成循环不变量与抽象精化谓词。

> **注 10.11（Gentzen $\varepsilon_0$ 序数分析与逆向数学五大系统）**：
将切消方法从纯一阶逻辑推进至含算术归纳公理的 Peano 算术 $\mathrm{PA}$ 时，普通有限归纳不足以消除归纳切。Gentzen 引入 Cantor 范式下的超限序数直至首个指数不动点

$$
\varepsilon_0 \coloneqq \sup\bigl\{\omega,\ \omega^\omega,\ \omega^{\omega^\omega},\ \dots\bigr\}
  \qquad (\omega^{\varepsilon_0}=\varepsilon_0),
$$

为每个 $\mathrm{PA}$ 推导指派小于 $\varepsilon_0$ 的序数（每次将切阶降 $1$ 伴随序数指数抬升 $\alpha\mapsto\omega^\alpha$），从而在极弱的原始递归算术 $\mathrm{PRA}$ 中仅借助至 $\varepsilon_0$ 的无量词超限归纳 $\mathrm{QF}\text{-}\mathrm{TI}(\varepsilon_0)$ 便证明了 $\mathrm{PA}$ 的一致性 $\mathrm{Con}_{\mathrm{PA}}$。结合第 10.3 节 Gödel 第二不完备定理，$\mathrm{PA}$ 可证每个严格小于 $\varepsilon_0$ 序数的超限归纳，却恰恰无法证明至 $\varepsilon_0$ 的超限归纳——$\varepsilon_0$ 因而被称为 $\mathrm{PA}$ 的**证明论序数**（并在组合上直接体现为 $\mathrm{PA}$ 不可证的 Goodstein 序列终止定理与 Paris–Harrington 强化 Ramsey 定理）。

在现代证明论的另一主线**逆向数学**（reverse mathematics）中，数学家在二阶算术框架下按公理强弱将经典数学定理与五套核心子系统（“五大系统”，Big Five）建立逻辑等价：

1. $\mathrm{RCA}_0$（递归概括与 $\Sigma^0_1$ 归纳，对应可计算数学）：介值定理、可数域的代数闭包存在性；
2. $\mathrm{WKL}_0$（$\mathrm{RCA}_0$ 加弱 König 引理：无限二叉树必有无限路径）：$[0,1]$ 的 Heine–Borel 紧性、Peano 常微分方程解存在性、可数一阶完备性定理与 Brouwer 不动点定理；
3. $\mathrm{ACA}_0$（算术概括公理）：Bolzano–Weierstrass 定理、单调有界数列收敛、一般有限分支树 König 引理与三元 Ramsey 定理；
4. $\mathrm{ATR}_0$（算术超限递归）：可数良序可比性、Luzin 解析集分离定理与开博弈决定性；
5. $\Pi^1_1\text{-CA}_0$（$\Pi^1_1$ 概括公理）：Cantor–Bendixson 闭集分解定理与 $\Sigma^0_1\land\Pi^0_1$ 博弈决定性。

上述语法与语义性质之间的对应关系可概括为如下交换图：

```mermaid
flowchart LR
    n0_0["Γ\modelsφ"]
    n0_1["Γ\vdash_LKφ"]
    n1_0["∃ Γ_0\subseteq_finΓ, Γ_0\modelsφ"]
    n1_1["Γ_0\vdash_LK\setminus\Cut\φ"]
    n0_0 -->|"Henkin 完备性"| n0_1
    n0_0 -->|"紧致性"| n1_0
    n0_1 -->|"Gentzen 切消"| n1_1
    n1_0 -->|"子公式展开"| n1_1
```

当研究对象从纯逻辑转向具体数学理论 $T$ 时，另一条核心算法路径是将带量词公式等价化简为无量词公式。

> [!IMPORTANT] 命题 10.12（量词消去与理论可判定性）
> 称一阶理论 $T$ 具有**有效量词消去**（quantifier elimination, QE），若存在算法对任意公式 $\varphi(\vec{y})$ 构造无量词公式 $\psi(\vec{y})$ 使 $T\vdash \forall\vec{y}\,(\varphi(\vec{y})\leftrightarrow\psi(\vec{y}))$。若一致理论 $T$ 具有有效量词消去，且对任意无变元原子句 $\alpha$ 均满足 $T\vdash\alpha$ 或 $T\vdash\neg\alpha$ 并可有效判定二者之一，则 $T$ 是完备且可判定的理论。两类经典范例为：
>
> 1. **Presburger 算术** $\mathrm{Th}({\mathbb{Z}},0,1,+,<)$：仅含整数加法与序，在语言扩充模同余谓词 $\{m\mid t\}_{m\ge 2}$ 后具备有效量词消去（Cooper/Presburger 算法），故可判定；加入模同余必不可少，因 $\exists x\,(2x=y)$ 刻画偶数集，无法用线性不等式的有限布尔组合表达。
> 2. **实闭域理论** $\mathrm{Th}({\mathbb{R}},0,1,+,\cdot,<)$：借助 Sturm 序列与圆柱代数分解具备有效量词消去（见卷三·第 19 章）；例如二次方程可解性 $\exists x\,(x^2+bx+c=0)$ 消去量词后等价于 $b^2-4c\ge 0$。

**证明.** 对任意句子 $\varphi$，由有效量词消去算法将其化为不含变元与量词的等价句子 $\psi$；$\psi$ 仅为有限个无变元原子句的布尔组合。因 $T$ 一致且每个无变元原子句在 $T$ 中可决断，逐一调用原子句判定器赋予唯一真值并按真值表求值，即可在有限步内判定 $T\vdash\psi$ 或 $T\vdash\neg\psi$（从而判定 $T\vdash\varphi$ 与否并证得 $T$ 完备）。 $\blacksquare$

#### 例 10.13（矢列切消一步降阶与二次判别式量词消去）

在矢列演算 $\mathbf{LK}$ 中，若左前提由右合取规则导得 $\Gamma\Rightarrow\Delta, A\land B$（前提为 $\Gamma\Rightarrow\Delta, A$ 与 $\Gamma\Rightarrow\Delta, B$），右前提由左合取规则导得 $A\land B,\Pi\Rightarrow\Lambda$（前提为 $A,\Pi\Rightarrow\Lambda$），则关于复合公式 $A\land B$ 的一次切可直接改写为关于更短子公式 $A$ 的一次切：

$$
\frac{\Gamma\Rightarrow\Delta, A \qquad A,\Pi\Rightarrow\Lambda}{\Gamma,\Pi\Rightarrow\Delta,\Lambda}\;(\mathrm{Cut}),
$$

从而严格降低切公式的逻辑复杂度。另一方面，在实闭域 $({\mathbb{R}},0,1,+,\cdot,<)$ 中，含参公式 $\exists x\,(ax^2+bx+c=0)$ 通过配方与分类讨论可精确消去存在量词，化为无量词等价式

$$
\bigl(a\neq 0 \land b^2 - 4ac \ge 0\bigr) \;\lor\; \bigl(a=0 \land (b\neq 0 \lor c=0)\bigr),
$$

使二次方程实根存在性归约为参数 $(a,b,c)$ 上的多项式符号检验。

实际程序验证与硬件形式化检查面对的无量词公式往往包含成千上万个布尔分支与算术/等式原子约束，这推动了现代**可满足性模理论**（Satisfiability Modulo Theories, SMT）求解架构的发展。

> [!NOTE] 定义 10.14（`DPLL(T)` 架构、差分逻辑与同余闭包）
> 在惰性 `DPLL(T)` 框架中，布尔 SAT 核心（DPLL/CDCL）将背景理论 $T$ 的每个原子公式 $A_i$ 抽象为命题变元 $p_i$ 并维护合取范式（CNF）子句库；每当布尔搜索形成部分或完整赋值 $\alpha$，理论求解器 $T$ 检验对应文字合取 $\bigwedge_{\alpha(p_i)=1} A_i \land \bigwedge_{\alpha(p_j)=0} \neg A_j$ 的理论可满足性：
>
> - 若一致，则继续布尔分支或在全赋值处返回模型；
> - 若冲突，则抽出极小不可满足子集 $\{l_1,\dots,l_k\}$ 并向布尔核心注入**理论冲突子句**（theory lemma）$\neg l_1\lor\dots\lor\neg l_k$，永久剪除整族同类冲突赋值并回溯。
>
> 两类最重要的可判定无量词背景理论为：
>
> 1. **整数差分逻辑（`QF_IDL`）**：原子形如 $x-y\le c$（$c\in{\mathbb{Z}}$），其否定 $\neg(x-y\le c)$ 等价于 $y-x\le -c-1$。将每条 $x-y\le c$ 编码为约束有向图中的加权弧 $y\xrightarrow{c} x$，由最短路势能理论，约束集可满足当且仅当该图不含总权为负的有向环；Bellman–Ford 算法在 $O(|V||E|)$ 内既可给出满足全部不等式的整数模型（最短路距离），又可在发现负环时直接回溯读出极小理论冲突子句。
> 2. **带未解释函数的等式逻辑（`EUF`）**：原子为项等式 $s=t$。在全部出现子项集上，先按所有正等式合并等价类，再反复执行**同余闭包**（congruence closure）：每当两函数应用项 $f(u_1,\dots,u_k)$ 与 $f(v_1,\dots,v_k)$ 对应参数皆等价（$u_j\sim v_j$），即合并二者的等价类，直至不动点。约束集可满足当且仅当没有任何负等式 $s\neq t$ 落入同一等价类（反方向直接以等价类商集作论域、由签名表解释各函数即得有限模型）。

工业界主流 SMT 求解器（例如 Z3）正是以 `CDCL(T)` 为骨架，结合差分逻辑、单纯形线性算术、同余闭包与 Nelson–Oppen 理论组合技术实现对多理论混合公式的高效自动求解。

> [!IMPORTANT] 命题 10.15（差分逻辑负环判准与同余闭包的可靠性与完备性）
> 1. 有限整数差分约束集 $C=\{x_k - y_k \le c_k\}_{k=1}^m$（$c_k\in{\mathbb{Z}}$）在 ${\mathbb{Z}}$ 上可满足，当且仅当对应加权有向图 $G_C$（弧 $y_k\xrightarrow{c_k} x_k$）不含总权为负的有向环。
> 2. 有限无量词 `EUF` 约束集 $E^+\cup E^-$（正等式集 $E^+$ 与负等式集 $E^-$）可满足，当且仅当子项全集 $T$ 上由 $E^+$ 生成的最小同余等价关系 $\sim$ 对每条 $(s\neq t)\in E^-$ 皆满足 $s\not\sim t$。

**证明.** (1) 若存在负环 $v_0\xrightarrow{w_1} v_1\to\dots\xrightarrow{w_r} v_0$（$\sum w_j<0$），将对应不等式 $v_j-v_{j-1}\le w_j$ 沿环相加得 $0\le\sum w_j<0$，故无解。反之若 $G_C$ 无负环，引入超级源点 $s_0$ 向每点连 $0$-权弧，由第 7 章最短路理论，各点最短路距离 $d(v)\in{\mathbb{Z}}$ 良定义且对每条弧 $y_k\xrightarrow{c_k} x_k$ 满足三角不等式 $d(x_k)\le d(y_k)+c_k$，即 $x_k\coloneqq d(x_k)$ 给出精确整数模型。

(2) 必要性由等号公理与函数良定义性立即成立。充分性仿照定理 10.2 构造有限商模型 $\mathcal{M}$：取论域 $M\coloneqq T/\!\sim$，对常元令 $a^{\mathcal{M}}\coloneqq[a]$；对 $k$-元函数符号 $f$，若存在子项 $f(t_1,\dots,t_k)\in T$ 使 $([t_1],\dots,[t_k])=(u_1,\dots,u_k)$，令 $f^{\mathcal{M}}(u_1,\dots,u_k)\coloneqq[f(t_1,\dots,t_k)]$，其余元组任取固定等价类。同余闭包条件恰保证 $f^{\mathcal{M}}$ 不依赖代表元选取而良定义；对项深度归纳得 $t^{\mathcal{M}}=[t]$（$\forall t\in T$），于是 $\mathcal{M}$ 满足全部 $E^+$ 且由假设满足全部 $E^-$。 $\blacksquare$

#### 例 10.16（差分负环冲突学习与同余闭包两轮归并）

1. **整数差分逻辑负环冲突**：设布尔骨架为 $(p_1\lor p_2)\land p_3\land p_4$，对应原子依次为 $p_1:(x-y\le -2)$、$p_2:(x-y\le 0)$、$p_3:(y-z\le 1)$、$p_4:(z-x\le 0)$。布尔核心先试探 $p_1=p_3=p_4=\top$；在约束有向图中，弧 $y\xrightarrow{-2} x\xrightarrow{0} z\xrightarrow{1} y$ 的总权为 $-2+0+1=-1<0$，即三条不等式相加得出矛盾 $0\le -1$。理论求解器立即返回极小冲突子句 $\neg p_1\lor\neg p_3\lor\neg p_4$，迫使布尔核心翻转 $p_1=\bot$（等价于 $y-x\le 1$）并改选 $p_2=\top$，此时全部有向环非负（例如 $(x,y,z)=(0,0,0)$ 满足所有约束）。
2. **未解释函数两轮同余闭包**：给定前提 $a=b$、$f(b)=c$ 与否定目标 $g(f(a),a)\neq g(c,b)$，涉及 $7$ 个子项 $\{a,b,c,f(a),f(b),g(f(a),a),g(c,b)\}$。初置等价类 $\{a,b\}$ 与 $\{f(b),c\}$。第一轮扫描签名：$f(a)$ 与 $f(b)$ 的参数同属 $\{a,b\}$，故合并为 $\{f(a),f(b),c\}$；此时外层 $g$ 尚未对齐。第二轮重算签名：$g(f(a),a)$ 与 $g(c,b)$ 的两参数已分别同属 $\{f(a),f(b),c\}$ 与 $\{a,b\}$，遂合并 $g(f(a),a)\sim g(c,b)$，立刻与不等式冲突，证伪可满足性。若删去前提 $a=b$，不动点处两项分属不同等价类，直接以等价类商集作论域便给出满足剩余前提的有限模型。

## 10.3 Robinson $Q$、Gödel 编码、对角引理与不完备定理

与 Presburger 算术（仅有加法）的可判定性形成鲜明对比，一旦自然数算术同时具备加法与乘法，任何有效公理化且一致的形式系统都将不可避免地遭遇不完备性与自证一致性壁垒。

> [!NOTE] 定义 10.17（Robinson $Q$、Peano 算术与可证性谓词）
> 在一阶算术语言 $\mathcal{L}_A=\{0,S,+,\cdot\}$ 中，对每个自然数 $n\in{\mathbb{N}}$ 定义其**数码**（numeral）$\overline{n}\coloneqq S^n(0)$。**Robinson 算术** $Q$ 是仅由 $7$ 条有限非逻辑公理构成的极弱算术理论：
>
> $$
> \begin{aligned}
> &\text{(Q1)}\ S(x)=S(y)\to x=y, && \text{(Q2)}\ S(x)\neq 0, \\
>   &\text{(Q3)}\ x\neq 0\to \exists y\,(x=S(y)), && \text{(Q4)}\ x+0=x, \\
>   &\text{(Q5)}\ x+S(y)=S(x+y), && \text{(Q6)}\ x\cdot 0=0, \\
>   &\text{(Q7)}\ x\cdot S(y)=x\cdot y+x,
> \end{aligned}
> $$
>
> 并作为定义缩写引入序关系 $x\le y\coloneqq \exists z\,(z+x=y)$ 与 $x<y\coloneqq (x\le y\land x\neq y)$；在 $Q$ 上添加对全部 $\mathcal{L}_A$-公式成立的一阶归纳模式 $\bigl(\varphi(0)\land\forall x\,(\varphi(x)\to\varphi(S(x)))\bigr)\to\forall x\,\varphi(x)$，即得**Peano 算术** $\mathrm{PA}$。
>
> 通过素数幂或配对编码，可将 $\mathcal{L}_A$ 中的每个符号、项、公式 $\varphi$ 与有限证明序列 $\pi$ 有效映射为唯一自然数（**Gödel 编码**），记作 $\ulcorner\varphi\urcorner\in{\mathbb{N}}$。借助仅用加乘即可定义的 Gödel $\beta$-函数 $\beta(c,d,i)\coloneqq\mathrm{rem}\bigl(c,\,1+(i+1)d\bigr)$ 及中国剩余定理，任意有限自然数序列 $(a_0,\dots,a_k)$ 均可由一对自然数 $(c,d)$ 精确编码（使 $\beta(c,d,i)=a_i$），从而所有可计算函数与递归关系均在 $Q$ 中**可表示**：对 $k$-元可计算函数 $f$ 存在公式 $F(\vec{x},y)$ 使对一切 $\vec{n}\in{\mathbb{N}}^k$ 有 $Q\vdash \forall y\,(F(\overline{\vec{n}},y)\leftrightarrow y=\overline{f(\vec{n})})$。特别地，对任意有效公理化理论 $T\supseteq Q$，二元原始递归关系“$y$ 是公式 $x$ 在 $T$ 中某个形式证明的编码”在 $Q$ 中可由公式 $\mathrm{Prf}_T(y,x)$ 表示；由此定义 $T$ 的**可证性谓词**
>
> $$
> \mathrm{Prov}_T(x) \coloneqq \exists y\,\mathrm{Prf}_T(y,x),
>   \qquad
>   \Box\varphi \coloneqq \mathrm{Prov}_T\bigl(\overline{\ulcorner\varphi\urcorner}\bigr).
> $$

#### 例 10.18（Gödel $\beta$-函数用两枚自然数编码任意有限序列）

欲在仅含加法与乘法的算术语言 $\mathcal{L}_A$ 中编码有限序列 $(a_0,a_1,a_2)=(2,1,3)$，取 $d\coloneqq3!=6$，令模数 $m_i\coloneqq1+(i+1)d$（$i=0,1,2$），依次得 $m_0=7, m_1=13, m_2=19$。任意 $m_i,m_j$（$i<j$）的公因子必整除 $(j-i)d$，而 $j-i\mid d$ 且 $\gcd(m_i,d)=1$，故 $m_0,m_1,m_2$ 两两互素且均严格大于各 $a_i$。由中国剩余定理，同余方程组 $c\equiv 2\pmod{7}$、$c\equiv 1\pmod{13}$、$c\equiv 3\pmod{19}$ 有最小正整数解 $c=79$（验算：$79=11\times 7+2=6\times 13+1=4\times 19+3$）。于是整条序列被精确压缩为一对自然数 $(79,6)$，解码关系 $\beta(c,d,i)=a$ 只需一阶公式 $\exists q\,(c = q\cdot(1+(i+1)d)+a \land a < 1+(i+1)d)$ 即可定义，完全无需引入指数运算符号。

不完备定理、Tarski 真理不可定义与 Löb 定理共同依赖于允许算术句子表达自身编码的对角引理（其范畴论统一抽象即卷一·第 9 章的 Lawvere 不动点定理）。

> [!IMPORTANT] 引理 10.19（对角引理（Carnap–Gödel 不动点引理））
> 设 $T$ 为扩张 Robinson $Q$ 的一阶理论。对任意含单个自由变元的 $\mathcal{L}_A$-公式 $\psi(x)$，存在 $\mathcal{L}_A$-句子 $\theta$ 使得
>
> $$
> T \vdash \theta \leftrightarrow \psi\bigl(\overline{\ulcorner\theta\urcorner}\bigr). \tag{10.2}
> $$

**证明.** 定义一元对角替换函数 $\mathrm{diag}:{\mathbb{N}}\to{\mathbb{N}}$：若 $n$ 恰好是某个单自由变元公式 $\alpha(v)$ 的 Gödel 编码 $\ulcorner\alpha(v)\urcorner$，则令 $\mathrm{diag}(n)\coloneqq\ulcorner\alpha(\overline{n})\urcorner$（把公式中的自由变元 $v$ 替换为它自己编码的数码 $\overline{n}$ 后所得句子的编码）；否则令 $\mathrm{diag}(n)\coloneqq0$。该纯语法替换操作显然是原始递归的，从而在 $Q$ 中可由某个公式 $D(x,y)$ 函数式表示：对一切 $n\in{\mathbb{N}}$，

$$
Q \vdash \forall y\,\Bigl(D(\overline{n}, y) \leftrightarrow y = \overline{\mathrm{diag}(n)}\Bigr).
$$

现给定 $\psi(x)$，构造含单自由变元 $x$ 的辅助公式

$$
\delta(x) \coloneqq \exists y\,\bigl(D(x,y) \land \psi(y)\bigr).
$$

记 $m \coloneqq \ulcorner\delta(x)\urcorner\in{\mathbb{N}}$，并定义目标句子为 $\theta \coloneqq \delta(\overline{m})$。按 $\mathrm{diag}$ 的定义立即读出关键自指等式：

$$
\mathrm{diag}(m) = \ulcorner\delta(\overline{m})\urcorner = \ulcorner\theta\urcorner.
$$

在 $Q$（从而在 $T$）中展开 $\theta$ 并代入 $D(\overline{m},y)\leftrightarrow y=\overline{\ulcorner\theta\urcorner}$，由等号替换立得

$$
T \vdash \theta
  \;\leftrightarrow\; \exists y\,\bigl(D(\overline{m},y)\land \psi(y)\bigr)
  \;\leftrightarrow\; \exists y\,\bigl(y=\overline{\ulcorner\theta\urcorner}\land \psi(y)\bigr)
  \;\leftrightarrow\; \psi\bigl(\overline{\ulcorner\theta\urcorner}\bigr),
$$

式 (10.2) 证毕。 $\blacksquare$

若直接把对角引理用于 $\neg\mathrm{Prov}_T(x)$，便先得到原始形式的 Gödel 句子；观察其对 $\omega$-一致性的依赖，恰好引出 Rosser 改良的深刻动机。

> [!IMPORTANT] 命题 10.20（经典 Gödel 句与 $\omega$-一致性）
> 设 $T\supseteq Q$ 为有效公理化理论，由引理 10.19 取 **Gödel 句子** $G$ 使 $T\vdash G\leftrightarrow\neg\Box G$。
>
> 1. 若 $T$ 一致，则 $T\not\vdash G$（故在标准模型 ${\mathbb{N}}$ 中，若 $T$ 可靠则 $G$ 为真却在 $T$ 中不可证）；
> 2. 若 $T$ **$\omega$-一致**（即不存在公式 $\alpha(y)$ 使 $T\vdash\exists y\,\alpha(y)$ 且对每个标准自然数 $n\in{\mathbb{N}}$ 皆有 $T\vdash\neg\alpha(\overline{n})$），则 $T\not\vdash\neg G$。

**证明.** (1) 若 $T\vdash G$，取其证明编码 $p\in{\mathbb{N}}$，由 $\mathrm{Prf}_T$ 的表示性得 $Q\vdash\mathrm{Prf}_T(\overline{p},\overline{\ulcorner G\urcorner})$，存在引入即得 $T\vdash\Box G$。结合对角等价式推出 $T\vdash\neg G$，与 $T$ 一致性矛盾。

(2) 设 $T$ $\omega$-一致（因而一致）。由 (1) 知 $T\not\vdash G$，故对每个自然数 $n\in{\mathbb{N}}$，$n$ 均非 $G$ 的证明编码，从而 $Q\vdash\neg\mathrm{Prf}_T(\overline{n},\overline{\ulcorner G\urcorner})$。反设 $T\vdash\neg G$，则由对角等价式得 $T\vdash\Box G$，即 $T\vdash\exists y\,\mathrm{Prf}_T(y,\overline{\ulcorner G\urcorner})$，与 $\omega$-一致性直接矛盾。 $\blacksquare$

事实上，$\omega$-一致性假设不能在命题 10.20(2) 中省去：由第二不完备定理，理论 $T'\coloneqq\mathrm{PA}\cup\{\neg\mathrm{Con}_{\mathrm{PA}}\}$ 是一致的，却在内部证明 $\exists y\,\mathrm{Prf}_{\mathrm{PA}}(y,\overline{\ulcorner\bot\urcorner})$（以及 $\neg G$），是典型的一致但 $\omega$-不一致理论。借助 Rosser 对可证性谓词的改进，仅靠最弱的纯语法一致性即可同时封堵独立句及其否定的可证性。

> [!IMPORTANT] 定理 10.21（Gödel–Rosser 第一不完备定理）
> 设 $T$ 为任意一致、有效公理化且扩张 Robinson $Q$ 的一阶理论。则 $T$ 必不完备：存在 $\mathcal{L}_A$-句子 $R$，使得 $T\not\vdash R$ 且 $T\not\vdash\neg R$。特别地，$T$ 与一切包含 $Q$ 的一致算术理论均不可判定。

**证明.** 记原始递归否定编码函数 $\mathrm{neg}(\ulcorner\varphi\urcorner)\coloneqq\ulcorner\neg\varphi\urcorner$（并在公式内由其在 $Q$ 中的表示简记），定义**Rosser 可证性谓词**

$$
\mathrm{Prov}_T^R(x)
  \coloneqq \exists y\,\Bigl(\mathrm{Prf}_T(y,x)\land
     \forall z\le y\,\neg\mathrm{Prf}_T\bigl(z,\mathrm{neg}(x)\bigr)\Bigr),
$$

意即“存在 $x$ 的 $T$-证明 $y$，且不存在编号 $\le y$ 的 $\neg x$ 之证明”。对 $\neg\mathrm{Prov}_T^R(x)$ 应用引理 10.19，获得**Rosser 句子** $R$ 满足 $T\vdash R\leftrightarrow \neg\mathrm{Prov}_T^R(\overline{\ulcorner R\urcorner})$。

**第一步：证 $T\not\vdash R$**。反设 $T\vdash R$，取 $R$ 的一个形式证明编码 $p\in{\mathbb{N}}$。由 $\mathrm{Prf}_T$ 的表示性有 $Q\vdash\mathrm{Prf}_T(\overline{p},\overline{\ulcorner R\urcorner})$。因 $T$ 一致，故 $T\not\vdash\neg R$，从而对每个 $k\in\{0,1,\dots,p\}$，$k$ 均不是 $\neg R$ 的证明编码，于是 $Q\vdash\neg\mathrm{Prf}_T(\overline{k},\overline{\ulcorner\neg R\urcorner})$。利用 $Q$ 中有界序的有限穷举定理 $Q\vdash z\le\overline{p}\leftrightarrow \bigvee_{k=0}^p z=\overline{k}$，合取立得 $Q\vdash\forall z\le\overline{p}\,\neg\mathrm{Prf}_T(z,\overline{\ulcorner\neg R\urcorner})$。取 $y=\overline{p}$ 作存在引入，推出 $T\vdash\mathrm{Prov}_T^R(\overline{\ulcorner R\urcorner})$，结合对角等价式得 $T\vdash\neg R$，与 $T$ 一致性矛盾。

**第二步：证 $T\not\vdash\neg R$**。反设 $T\vdash\neg R$，取 $\neg R$ 的一个形式证明编码 $q\in{\mathbb{N}}$，故 $Q\vdash\mathrm{Prf}_T(\overline{q},\overline{\ulcorner\neg R\urcorner})$。因 $T$ 一致，$T\not\vdash R$，故对每个 $k<q$ 皆有 $Q\vdash\neg\mathrm{Prf}_T(\overline{k},\overline{\ulcorner R\urcorner})$，合并得 $Q\vdash\forall y<\overline{q}\,\neg\mathrm{Prf}_T(y,\overline{\ulcorner R\urcorner})$。在 $Q$ 中对任意 $y$ 使用三分序定理 $Q\vdash y<\overline{q}\lor \overline{q}\le y$：若 $y<\overline{q}$ 则 $\neg\mathrm{Prf}_T(y,\overline{\ulcorner R\urcorner})$；若 $\overline{q}\le y$ 则 $z=\overline{q}$ 见证 $\exists z\le y\,\mathrm{Prf}_T(z,\overline{\ulcorner\neg R\urcorner})$。两种情形均否定 $\mathrm{Prov}_T^R(\overline{\ulcorner R\urcorner})$ 中的存在矩阵，故 $T\vdash\neg\mathrm{Prov}_T^R(\overline{\ulcorner R\urcorner})$。由对角等价式立即推出 $T\vdash R$，再与 $T$ 一致性矛盾。 $\blacksquare$

若将第一不完备定理的元数学论证本身在足够强（含 $\mathrm{PA}$）的理论内部形式化，便得到第二不完备定理及其一般化形式——Löb 定理。

> [!IMPORTANT] 定理 10.22（Hilbert–Bernays–Löb 条件、Löb 定理与第二不完备定理）
> 设 $T$ 是一致、有效公理化且扩张 $\mathrm{PA}$ 的一阶理论，其典范可证性谓词 $\Box\varphi\coloneqq\mathrm{Prov}_T(\overline{\ulcorner\varphi\urcorner})$ 满足三条 **Hilbert–Bernays–Löb 可导性条件**：
>
> - **(D1)** 若 $T\vdash\varphi$，则 $T\vdash\Box\varphi$；
> - **(D2)** $T\vdash\Box(\varphi\to\psi)\to(\Box\varphi\to\Box\psi)$；
> - **(D3)** $T\vdash\Box\varphi\to\Box\Box\varphi$。
>
> 记 $T$ 的一致性句子为 $\mathrm{Con}_T\coloneqq\neg\Box\bot$（其中 $\bot$ 取 $0=S(0)$）。则：
>
> 1. **Löb 定理**：对任意句子 $\varphi$，若 $T\vdash\Box\varphi\to\varphi$，则必有 $T\vdash\varphi$；
> 2. **Gödel 第二不完备定理**：$T\not\vdash\mathrm{Con}_T$，即一致的 $T$ 不能证明表达自身一致性的句子 $\mathrm{Con}_T$。

**证明.** (1) 设 $T\vdash\Box\varphi\to\varphi$。对公式 $\mathrm{Prov}_T(x)\to\varphi$ 调用引理 10.19，取得句子 $L$ 满足 $T\vdash L\leftrightarrow(\Box L\to\varphi)$。下在 $T$ 内逐步推演：

$$
\begin{aligned}
T &\vdash L \to (\Box L\to\varphi) && \text{（对角等价正向）} \\
  T &\vdash \Box\bigl(L \to (\Box L\to\varphi)\bigr) && \text{（应用 (D1)）} \\
  T &\vdash \Box L \to \Box(\Box L\to\varphi) && \text{（应用 (D2)）} \\
  T &\vdash \Box L \to (\Box\Box L \to \Box\varphi) && \text{（再对后件用 (D2)）} \\
  T &\vdash \Box L \to \Box\varphi. && \text{（结合 (D3) }\Box L\to\Box\Box L\text{）}
\end{aligned}
$$

将末行与前提 $T\vdash\Box\varphi\to\varphi$ 串联得 $T\vdash\Box L\to\varphi$。结合对角等价反向 $(\Box L\to\varphi)\to L$，立得 $T\vdash L$。再施以 (D1) 得 $T\vdash\Box L$，最后对 $\Box L\to\varphi$ 用分离规则即证 $T\vdash\varphi$。

(2) 在 Löb 定理中取 $\varphi\coloneqq\bot$：因 $\mathrm{Con}_T=\neg\Box\bot$ 与 $\Box\bot\to\bot$ 在经典逻辑下等价，若 $T\vdash\mathrm{Con}_T$，则由 (1) 立得 $T\vdash\bot$，与 $T$ 一致性矛盾。 $\blacksquare$

Hilbert–Bernays–Löb 条件 (D1)–(D3) 与 Löb 定理具有纯粹的模态结构，这催生了以**模态逻辑**（modal logic）精确定理化算术可证性的可证性逻辑分支。

> [!IMPORTANT] 定理 10.23（模态逻辑 Kripke 完备性与 Solovay 可证性逻辑 $\mathbf{GL}$ 完备定理）
> 在命题逻辑中添入一元必然算子 $\Box$（记 $\Diamond\varphi\coloneqq\neg\Box\neg\varphi$）。一个 **Kripke 框架** $(W,R)$ 由可能世界集 $W$ 与可达关系 $R\subseteq W\times W$ 构成；附加命题赋值 $V$ 得 Kripke 模型 $\mathcal{K}=(W,R,V)$，其模态语义定义为 $w\models\Box\varphi \iff \forall u\in W\,(w R u \Rightarrow u\models\varphi)$。正规模态逻辑 $\mathbf{K}$ 由命题重言式、分配公理 $\Box(\varphi\to\psi)\to(\Box\varphi\to\Box\psi)$ 及分离与必然化规则（$\vdash\varphi\Rightarrow\vdash\Box\varphi$）生成。
>
> 1. **Kripke 完备性与框架对应**：$\mathbf{K}$ 对全体 Kripke 框架可靠且完备，可由极大一致集构成的典范模型获证；在 $\mathbf{K}$ 上附加公理 $\mathbf{T}:\Box\varphi\to\varphi$ 对应自反框架，$\mathbf{4}:\Box\varphi\to\Box\Box\varphi$ 对应传递框架，组合 $\mathbf{K}+\mathbf{T}+\mathbf{4}$ 即得经典系统 $\mathbf{S4}$ 与预序框架；再添入对应欧几里得框架的公理 $\mathbf{5}:\Diamond\varphi\to\Box\Diamond\varphi$，或在 $\mathbf{S4}$ 上等价地添入对应对称框架的公理 $\mathbf{B}:\varphi\to\Box\Diamond\varphi$，便得经典系统 $\mathbf{S5}$ 与等价关系框架。
> 2. **Gödel–Löb 可证性逻辑 $\mathbf{GL}$ 与 Solovay 定理**：在 $\mathbf{K}$ 上添入 **Löb 公理** $\Box(\Box\varphi\to\varphi)\to\Box\varphi$ 得系统 $\mathbf{GL}$（可推出 $\mathbf{4}$ 但拒绝 $\mathbf{T}$）。$\mathbf{GL}$ 对一切*有限、反自反且传递*的 Kripke 框架（即有限严格偏序集；经展开亦对有限严格偏序树）可靠且完备；进一步，**Solovay 算术完备性定理**断言：模态公式 $A$ 在 $\mathbf{GL}$ 中可证，当且仅当对任意将命题变元映为 $\mathcal{L}_A$-句子、将 $\Box$ 解释为 $\mathrm{Prov}_{\mathrm{PA}}$ 的算术实现 $*$，均有 $\mathrm{PA}\vdash A^*$。

作为对角引理的另一项重要推论，算术语言不仅无法完备公理化自身定理，甚至无法在标准模型 ${\mathbb{N}}$ 中用任何一阶公式*定义*自身的“真句子集合”。

> [!IMPORTANT] 定理 10.24（Tarski 真理不可定义定理）
> 不存在任何单自由变元 $\mathcal{L}_A$-公式 $\mathrm{Tr}(x)$，使得对一切 $\mathcal{L}_A$-句子 $\varphi$ 均有 ${\mathbb{N}}\models\varphi \leftrightarrow \mathrm{Tr}(\overline{\ulcorner\varphi\urcorner})$。

**证明.** 反设存在此类真理谓词 $\mathrm{Tr}(x)$。对公式 $\neg\mathrm{Tr}(x)$ 在 $Q$ 中调用引理 10.19，得说谎者句子 $\lambda$ 使 $Q\vdash \lambda\leftrightarrow\neg\mathrm{Tr}(\overline{\ulcorner\lambda\urcorner})$。因为标准模型 ${\mathbb{N}}\models Q$，故 ${\mathbb{N}}\models\lambda\leftrightarrow\neg\mathrm{Tr}(\overline{\ulcorner\lambda\urcorner})$，与 $\mathrm{Tr}$ 定义所要求的 ${\mathbb{N}}\models\lambda\leftrightarrow\mathrm{Tr}(\overline{\ulcorner\lambda\urcorner})$ 直接矛盾。 $\blacksquare$

从算术转向整个现代数学的基础——公理化集合论 $\mathrm{ZFC}$（Zermelo–Fraenkel 集合论加选择公理 $\mathrm{AC}$）——不完备性不再局限于构造性的自指句子，而是直接触及实数连续统基数等核心数学命题：**连续统假设**（CH：$2^{\aleph_0}=\aleph_1$）与选择公理 $\mathrm{AC}$ 本身均独立于 $\mathrm{ZF}$。

> [!IMPORTANT] 定理 10.25（Gödel 可构造宇宙 $L$、Cohen 力迫法与 Borel 决定性）
> 1. **Gödel 可构造宇宙 $L$（相对一致性）**：沿全部序数超限递归定义**可构造层级**：$L_0\coloneqq\emptyset$，$L_{\alpha+1}\coloneqq\mathrm{Def}(L_\alpha)$（$L_\alpha$ 上全部一阶带参数可定义子集之族），对极限序数 $L_\lambda\coloneqq\bigcup_{\alpha<\lambda} L_\alpha$，记 $L\coloneqq\bigcup_{\alpha\in\mathrm{Ord}} L_\alpha$。$L$ 是满足 $\mathrm{ZF}$ 的最小内模型且在内部满足**可构造公理** $V=L$，由此推出 $L\models\mathrm{ZFC}+\mathrm{GCH}$（广义连续统假设 $2^{\aleph_\alpha}=\aleph_{\alpha+1}$）。从而 $\mathrm{Con}(\mathrm{ZF})\implies\mathrm{Con}(\mathrm{ZFC}+\mathrm{CH})$。
> 2. **Cohen 力迫法（Forcing）与 $\mathrm{CH}$ 的独立性**：设 $M$ 为 $\mathrm{ZFC}$ 的可数传递基模型，$(\mathbb{P},\le)\in M$ 为无原子的**力迫偏序集**，即对每个条件 $p\in\mathbb{P}$ 均存在互不相容的加强条件 $q,r\le p$。由 $M$ 的可数性必存在与 $M$ 中每个稠密子集相交的 **$M$-泛型滤子** $G\subseteq\mathbb{P}$；又因无原子性保证 $M$ 中任意滤子 $F$ 的补集 $\mathbb{P}\setminus F\in M$ 均稠密，故 $G\notin M$，进而经 $\mathbb{P}$-名字递归赋值生成严格扩张 $M$ 的**泛型扩张模型** $M[G]\models\mathrm{ZFC}$。核心**力迫定理**表明：对任意公式 $\varphi$，$M[G]\models\varphi[\tau_G]$ 当且仅当存在条件 $p\in G$ 使 $M\models(p\Vdash\varphi(\tau))$（力迫关系在基模型 $M$ 内一阶可定义）。取 $\mathbb{P}$ 为从 $\aleph_2^M\times\omega$ 到 $\{0,1\}$ 的有限部分函数偏序集，它满足**可数链条件**（c.c.c.：无不可数反链），从而保持 $M$ 的全部基数与共尾性不塌缩，却向 $M[G]$ 注入 $\aleph_2^M$ 个互异新实数，证得 $M[G]\models\mathrm{ZFC}+\neg\mathrm{CH}$（对称子模型进一步给出 $\mathrm{Con}(\mathrm{ZF}+\neg\mathrm{AC})$）。从范畴拓扑视角看，Cohen 力迫恰与卷一·第 11 章中的 Lawvere–Tierney 双重否定拓扑及层拓朴斯 $\mathrm{Sh}_{\neg\neg}(\mathbb{P})$ 精确对应。
> 3. **Martin Borel 决定性定理**：考察无穷双人完全信息博弈 $G(A)$（$A\subseteq\omega^\omega$）：甲、乙交替选取自然数 $n_0,n_1,n_2,\dots$，甲胜当且仅当所得无穷序列落入 $A$。尽管利用 $\mathrm{AC}$ 可构造非决定集合，但 Martin 在 $\mathrm{ZFC}$ 中证明：对赋予乘积拓扑的 Baire 空间 $\omega^\omega$ 中任意 **Borel 集合** $A$，博弈 $G(A)$ 均**决定**（必有一方存在必胜策略）。值得注意的是，Friedman 证明了建立高阶 Borel 决定性本质上需要超限多次迭代幂集公理（远超无替换公理的 Zermelo 集合论 $\mathrm{ZC}$），直观展示了高阶集合论公理对描述集合论的实质性支撑。

> [!WARNING] 关于完备性与不完备性的两类经典误解
> 1. **将“一阶逻辑完备性”与“算术理论完备性”混为一谈**：定理 10.2（逻辑完备性）针对的是在*所有*模型中恒真的逻辑有效句；定理 10.21（理论不完备性）指出固定有效公理集 $T\supseteq Q$ 无法判定所有算术句。二者不仅毫无矛盾，反而相辅相成：正因为 $T\not\vdash R$ 且 $T\not\vdash\neg R$，由一阶完备性必存在满足 $T\cup\{R\}$ 与满足 $T\cup\{\neg R\}$ 的不同算术模型（后者必为非标准模型）。
> 2. **以为任意外延等价的可证性谓词都适用第二不完备定理**：定理 10.22 强烈依赖 $\Box$ 满足内涵可导性条件 (D1)–(D3)。若把 $\Box$ 换作 Rosser 谓词 $\mathrm{Prov}_T^R$，尽管它在标准自然数上与 $\mathrm{Prov}_T$ 外延完全相同，$\mathrm{PA}$ 却能在内部证明 $\neg\mathrm{Prov}_{\mathrm{PA}}^R(\overline{\ulcorner\bot\urcorner})$（见习题 10.5）。

## 10.4 算法镜像：Python 迷你 `DPLL(T)` SMT 求解器

本节用纯 Python 标准库编写一个自包含的迷你 `DPLL(T)` SMT 求解器，完整实现：(1) 带单位传播与动态理论冲突学习的通用 `dpll_t` 布尔核心；(2) 基于 Bellman–Ford 负环回溯的整数差分逻辑（`QF_IDL`）理论求解器；(3) 基于迭代签名表不动点合并的未解释函数同余闭包（`EUF`）理论求解器。程序在四组代表性算例上运行，实测理论冲突引理学习与模型/不可满足判定。

### Python 纯标准库迷你 DPLL(T) SMT 求解器（IDL 负环 + EUF 同余闭包）

```python
# 通用 DPLL(T) 布尔核心: 单位传播 + 惰性理论冲突子句学习
def unit_prop(clauses, assign):
    changed = True
    while changed:
        changed = False
        for cl in clauses:
            unassigned, sat = [], False
            for lit in cl:
                v = abs(lit)
                if v in assign:
                    if assign[v] == (lit > 0):
                        sat = True; break
                else:
                    unassigned.append(lit)
            if sat:
                continue
            if not unassigned:
                return False
            if len(unassigned) == 1:
                u = unassigned[0]
                assign[abs(u)] = (u > 0)
                changed = True
    return True

def dpll_t(n_vars, init_clauses, check_theory):
    clauses = [list(c) for c in init_clauses]
    stats = {"lemmas": 0}
    def solve(assign):
        a = dict(assign)
        if not unit_prop(clauses, a):
            return None
        ok, info = check_theory(a)
        if not ok:
            # 注入极小理论冲突子句并剪枝回溯
            clauses.append([-lit for lit in info])
            stats["lemmas"] += 1
            return None
        if len(a) == n_vars:
            return (a, info)
        v = next(i for i in range(1, n_vars + 1)
                 if i not in a)
        for val in (True, False):
            a2 = dict(a); a2[v] = val
            res = solve(a2)
            if res is not None:
                return res
        return None
    return solve({}), stats["lemmas"]

# 理论求解器 1: 整数差分逻辑 (Bellman-Ford 负环抽取)
def make_idl_checker(atoms):
    # atoms[v] = (x, y, c) 表示 x - y <= c
    def check(assign):
        edges, vs = [], set()
        for v, val in assign.items():
            x, y, c = atoms[v]
            vs.add(x); vs.add(y)
            if val:
                edges.append((y, x, c, v))
            else:
                edges.append((x, y, -c - 1, -v))
        if not vs:
            return True, {}
        vs = sorted(vs)
        dist = {u: 0 for u in vs}
        par = {u: None for u in vs}
        last = None
        for _ in range(len(vs)):
            last = None
            for u, w, wt, lit in edges:
                if dist[u] + wt < dist[w]:
                    dist[w] = dist[u] + wt
                    par[w] = (u, lit)
                    last = w
            if last is None:
                return True, dist
        # 沿父指针回溯找到纯负环并提取冲突文字集
        cur = last
        for _ in range(len(vs)):
            cur = par[cur][0]
        cyc, node = [], cur
        while True:
            prev, lit = par[node]
            cyc.append(lit)
            node = prev
            if node == cur:
                break
        return False, cyc
    return check

# 理论求解器 2: 未解释函数等式同余闭包 (EUF)
def make_euf_checker(apps, atoms):
    # apps 元素为 (项编号, 函数名, 参数编号元组)
    n_t = max([i for i, _, _ in apps]
              + [a for p in atoms.values() for a in p]) + 1
    def check(assign):
        q = list(range(n_t))
        def join(a, b):
            ra, rb = q[a], q[b]
            if ra != rb:
                for k in range(n_t):
                    if q[k] == rb: q[k] = ra
        pos_lits = []
        for v, val in assign.items():
            if val:
                join(*atoms[v]); pos_lits.append(v)
        while True:
            old = q.copy()
            sig = {}
            for tid, fn, args in apps:
                key = (fn, tuple(q[j] for j in args))
                join(tid, sig.setdefault(key, tid))
            if q == old:
                break
        for v, val in assign.items():
            if not val:
                a, b = atoms[v]
                if q[a] == q[b]:
                    return False, pos_lits + [-v]
        return True, q
    return check

# 实验 A: IDL 可满足算例 (学习负环引理后转向无环分支)
# 1: x-y<=-2, 2: x-y<=0, 3: y-z<=1, 4: z-x<=0
idl_atoms = {1: ("x","y",-2), 2: ("x","y",0),
             3: ("y","z",1),  4: ("z","x",0)}
r1, lem1 = dpll_t(4, [[1, 2], [3], [4]],
                  make_idl_checker(idl_atoms))
assert r1 is not None and lem1 >= 1
m1 = r1[1]
assert m1["y"] - m1["z"] <= 1 and m1["z"] - m1["x"] <= 0
print(f"IDL-SAT: lemmas={lem1} model={m1}")

# 实验 B: IDL 不可满足算例 (两分支均触发负环)
idl_unsat = {1: ("x","y",-2), 2: ("x","y",-3),
             3: ("y","z",1),  4: ("z","x",0)}
r2, lem2 = dpll_t(4, [[1, 2], [3], [4]],
                  make_idl_checker(idl_unsat))
assert r2 is None and lem2 >= 2
print(f"IDL-UNSAT: res={r2} lemmas={lem2}")

# 实验 C 与 D: EUF 同余闭包不可满足与分支可满足算例
# 项 0:a, 1:b, 2:c, 3:d, 4:f(a), 5:f(b), 6:g(f(a),a), 7:g(c,b)
apps = [(4,"f",(0,)), (5,"f",(1,)),
        (6,"g",(4,0)), (7,"g",(2,1))]
# 1: a=b, 2: f(b)=c, 3: g(f(a),a)=g(c,b), 4: a=d
euf_atoms = {1: (0,1), 2: (5,2), 3: (6,7), 4: (0,3)}
r3, lem3 = dpll_t(3, [[1], [2], [-3]],
                  make_euf_checker(apps, euf_atoms))
assert r3 is None and lem3 == 1
r4, lem4 = dpll_t(4, [[1, 4], [2], [-3]],
                  make_euf_checker(apps, euf_atoms))
assert r4 is not None and lem4 == 1
print(f"EUF-UNSAT: res={r3} lemmas={lem3}")
print(f"EUF-SAT: lemmas={lem4} classes={len(set(r4[1]))}")
```

**实际运行输出与解读**：

```text
IDL-SAT: lemmas=1 model={'x': 0, 'y': 0, 'z': 0}
IDL-UNSAT: res=None lemmas=2
EUF-UNSAT: res=None lemmas=1
EUF-SAT: lemmas=1 classes=6
```

在 `IDL-SAT` 中，布尔核心首先尝试分支 $p_1=\top$（$x-y\le -2$），Bellman–Ford 立即在 $x\to z\to y\to x$ 上检测到总权 $-1$ 的负环并注入 $1$ 条冲突子句 $\neg p_1\lor\neg p_3\lor\neg p_4$，迫使求解器回溯至 $p_1=\bot, p_2=\top$ 并输出满足全部差分约束的整数模型 $(x,y,z)=(0,0,0)$；`IDL-UNSAT` 则通过学习 $2$ 条负环引理证伪全部布尔分支。在 `EUF` 算例中，同余闭包先合并 $f(a)\sim f(b)\sim c$，第二轮进而合并 $g(f(a),a)\sim g(c,b)$，与 $\neg p_3$ 冲突而仅学 $1$ 条引理即判定 `EUF-UNSAT`；放宽为析取 $(a=b)\lor(a=d)$ 后，求解器学习 $1$ 条同余冲突引理并自动切换至 $a=d$ 分支，构造出含 $6$ 个等价类的有限商集模型。

> [!NOTE] 多维视角与跨卷贯通：从语义模型到自动推理与计算极限
> 本章将数理逻辑的核心内容与全书各卷联系如下：
>
> 1. **范畴与代数接口**：卷一·第 9 章的 Lawvere 不动点定理用笛卡尔闭范畴中的点满射统一概括了 Cantor 对角论证、引理 10.19 的算术对角引理与停机不可判定性；实闭域量词消去则是卷三·第 19 章半代数几何的逻辑表达。
> 2. **算法与复杂度接口**：`DPLL(T)` 求解器把第 12 章 $\mathsf{NP}$-完全的布尔 SAT 搜索与第 7 章最短路负环检测及并查集等价类相结合，是现代软件验证与形式化定理证明（如卷三·第 20 章证明助手内核）的核心基础设施。
> 3. **可计算性接口**：Robinson $Q$ 中递归函数的可表示性与第 11 章图灵机通用模拟互为等价表述；Gödel–Rosser 不完备定理与第 11 章的停机问题不可判定性共同界定了机械形式推理的绝对边界。

## 本章习题

1. **10.1** **[基础]**  设 $\Gamma$ 为一阶句子集，$\varphi$ 为一阶句子。直接利用一阶紧致性定理证明：若 $\Gamma\models\varphi$，则必存在有限子集 $\Gamma_0\subseteq\Gamma$ 使得 $\Gamma_0\models\varphi$。
2. **10.2** **[基础]**  利用紧致性定理证明：(1) 不存在任何一阶句子集 $\Sigma$ 使其全部模型恰好构成所有有限结构之类；(2) 在图论语言 $\mathcal{L}=\{E\}$ 中，不存在一阶句子集恰好刻画全部连通无向图。
3. **10.3** **[进阶]**  (1) 在带整除谓词 $2\mid t$ 的 Presburger 算术语言 $({\mathbb{Z}},0,1,+,<,2\mid\cdot)$ 中，对公式 $\exists x\,(2x+y\ge 3 \land x\le z)$ 作显式量词消去；(2) 在实闭域 $({\mathbb{R}},0,1,+,\cdot,<)$ 中，对公式 $\exists x\,(x^2+bx+c=0 \land x>0)$ 作显式量词消去，写出仅含 $b,c$ 的无量词等价公式。
4. **10.4** **[进阶]**  不借助一阶逻辑完备性与紧致性，改用 König 无穷树引理（任意每个节点度数有限的无穷有根树必含一条无穷路径），直接证明可数无穷图上的 De Bruijn–Erd\H{o}s 定理：若可数图 $G=(V,E)$ 的每个有限导出子图均可 $k$-着色，则 $G$ 本身可 $k$-着色。
5. **10.5** **[挑战]**  设 $T\supseteq\mathrm{PA}$ 一致且有效公理化。(1) 利用 Löb 定理证明：满足 $T\vdash H\leftrightarrow\Box H$ 的 Henkin 句子 $H$ 在 $T$ 中*可证*（$T\vdash H$）；(2) 对定理 10.21 中的 Rosser 可证性谓词 $\mathrm{Prov}_T^R$，证明反而有 $T\vdash\neg\mathrm{Prov}_T^R(\overline{\ulcorner\bot\urcorner})$，并说明这与第二不完备定理并不矛盾：验证 (D1) 仍对 $\mathrm{Prov}_T^R$ 成立，并由此推出 (D2) 与 (D3) 至少有一条必然失效。
6. **10.6** **[编程]**  扩展本节纯标准库 Python `DPLL(T)` 求解器，求解如下 $4$-任务单机非抢占调度问题：任务 $0,1,2,3$ 耗时分别为 $d=(2,3,2,2)$，开始时刻 $t_i\ge 0$ 须满足优先约束 $t_0+2\le t_1$、$t_0+2\le t_2$ 与两两不重叠析取约束 $(t_i-t_j\le -d_i)\lor(t_j-t_i\le -d_j)$，同时全部任务在截止期 $M$ 内完工（$t_i+d_i\le M$）。引入零点基准变量 $t_{\mathrm{ref}}$ 将全部约束编码为 `QF_IDL`，实测验证 $M=8$ 不可满足而 $M=9$ 可满足（输出具体合法排程与学习到的负环引理数）。
