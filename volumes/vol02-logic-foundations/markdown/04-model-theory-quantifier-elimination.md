# 第 4 章 模型论基础：紧致性、量词消去与范畴性

> [!TIP] 用一阶公式刻画代数结构的可定义子集
> 模型论研究一阶理论与其模型类之间的双向字典：一方面，通过 Tarski–Vaught 判准、初等链与 Ehrenfeucht–Fraïssé 往返博弈刻画结构的初等等价与表达极限；另一方面，借助量词消去（QE）将 $\mathrm{DLO}$、$\mathrm{ACF}_p$、$\mathrm{RCF}$ 与 Presburger 算术中的高阶投影集化归为无量词代数/序条件（衔接卷四第 7–8 章）；最后，通过省略类型定理与 Ryll–Nardzewski 定理精准刻画可数范畴性理论。

## 4.1 初等嵌入、Löwenheim–Skolem 与 EF 博弈

### 4.1.1 初等子结构、Tarski–Vaught 判准与初等链

设 $\mathcal{A},\mathcal{B}$ 为同一语言 $\mathcal{L}$ 的结构。映射 $j:\mathcal{A}\to\mathcal{B}$ 称为**初等嵌入**（elementary embedding），若对一切 $\mathcal{L}$-公式 $\varphi(\vec{x})$ 与 $\vec{a}\in A^k$ 均有 $\mathcal{A}\models\varphi(\vec{a})\iff\mathcal{B}\models\varphi(j(\vec{a}))$。若 $\mathcal{A}\subseteq\mathcal{B}$ 且包含映射为初等嵌入，称 $\mathcal{A}$ 为 $\mathcal{B}$ 的**初等子结构**，记作 $\mathcal{A}\preceq\mathcal{B}$。

> [!IMPORTANT] 命题 4.1（Tarski–Vaught 判准与初等链并集定理）
> 1. **Tarski–Vaught 判准**：子集 $A\subseteq B$ 构成 $\mathcal{B}$ 的初等子结构（$A$ 上限制即为 $\mathcal{A}\preceq\mathcal{B}$），当且仅当对每个含参数 $\vec{a}\in A^k$ 的公式 $\exists y\,\varphi(y,\vec{a})$，若 $\mathcal{B}\models\exists y\,\varphi(y,\vec{a})$，则存在见证元素 $a_0\in A$ 使 $\mathcal{B}\models\varphi(a_0,\vec{a})$。
> 2. **初等链并集定理**：若 $\{\mathcal{M}_\alpha\}_{\alpha<\gamma}$ 为初等链（$\alpha<\beta\implies\mathcal{M}_\alpha\preceq\mathcal{M}_\beta$），则并集结构 $\mathcal{M}\coloneqq\bigcup_{\alpha<\gamma}\mathcal{M}_\alpha$ 满足对一切 $\alpha<\gamma$ 均有 $\mathcal{M}_\alpha\preceq\mathcal{M}$。

**证明.** (1) 对 $A$ 为子结构，常元与函数封闭性直接由存在见证公式 $\exists y\,(y=c)$ 与 $\exists y\,(y=f(\vec{a}))$ 保证；随后对公式结构归纳，原子、否定与合取自动保持，存在量词一步恰好就是判准条件。

  (2) 对公式 $\varphi(\vec{x})$ 的复杂度作归纳，证对一切 $\alpha<\gamma$ 与 $\vec{a}\in M_\alpha^k$ 有 $\mathcal{M}_\alpha\models\varphi(\vec{a})\iff\mathcal{M}\models\varphi(\vec{a})$。关键在存在步 $\exists y\,\psi(y,\vec{a})$：若 $\mathcal{M}_\alpha\models\psi(b,\vec{a})$（$b\in M_\alpha$），归纳假设得 $\mathcal{M}\models\psi(b,\vec{a})$；反之若 $\mathcal{M}\models\psi(b,\vec{a})$，必存在 $\beta<\gamma$ 使 $b\in M_\beta$。取 $\delta=\max(\alpha,\beta)$，则 $b,\vec{a}\in M_\delta$，由归纳假设得 $\mathcal{M}_\delta\models\psi(b,\vec{a})$，即 $\mathcal{M}_\delta\models\exists y\,\psi(y,\vec{a})$；因 $\mathcal{M}_\alpha\preceq\mathcal{M}_\delta$，立得 $\mathcal{M}_\alpha\models\exists y\,\psi(y,\vec{a})$。 $\blacksquare$

由 Tarski–Vaught 判准与选择公理直接得到**向下 Löwenheim–Skolem 定理**：对任意 $\mathcal{L}$-结构 $\mathcal{B}$ 与子集 $X\subseteq B$，存在初等子结构 $\mathcal{A}\preceq\mathcal{B}$ 满足 $X\subseteq A$ 且 $|A|\le \max(|X|,|\mathcal{L}|,\aleph_0)$（做法：从 $A_0=X$ 出发，每步为每个在 $\mathcal{B}$ 中成立且参数取自 $A_n$ 的存在句挑选一个见证元添入 $A_{n+1}$，取并集 $A=\bigcup_{n<\omega}A_n$ 即可；这正是 Skolem 壳）。

### 4.1.2 EF 往返博弈表达边界、模型完备性与 Lindström 定理

第 1 章定理 1.6 已建立 $r$-轮 Ehrenfeucht–Fraïssé 博弈 $\mathrm{EF}_r(\mathcal{A},\mathcal{B})$ 与量词深度 $\le r$ 等价 $\equiv_r$ 的充要对应。其典型威力体现在对有限线性序 $L_m=(\{0,\dots,m-1\},<)$ 的精确分类：

> [!IMPORTANT] 命题 4.2（有限线性序的 EF 等价阈值）
> 若两线性序 $L_m, L_n$ 的长度均至少为 $2^r - 1$（$r\ge 1$），则复制者在 $\mathrm{EF}_r(L_m, L_n)$ 中存在必胜策略，从而 $L_m\equiv_r L_n$。

**证明要点.** 对已进行的轮数 $k$ 归纳，复制者保持如下不变量：经过 $k$ 轮后，每对相邻被选点（含虚拟端点 $-\infty,+\infty$）所夹开的区间长度 $(d,d')$ 均满足“要么 $d=d'$，要么 $d\ge 2^{r-k}-1$ 且 $d'\ge 2^{r-k}-1$”。初始 $k=0$ 恰为题设。在下一轮若破坏者将长度均 $\ge 2^{r-k}-1$ 的对应区间劈开，若其一侧长度 $< 2^{r-k-1}-1$，复制者在另一侧照抄该确切距离；否则两侧长度均 $\ge 2^{r-k-1}-1$，复制者直接取中点附近使两半均 $\ge 2^{r-k-1}-1$。归纳终止于 $k=r$ 时相邻点严格同序，部分同构成立。 $\blacksquare$

由此立刻推出：无任何单一一阶句子区分所有偶长与奇长线性序（偶性不可一阶定义）；在无限结构上同样可证 $({\mathbb{N}},<)$ 与 $({\mathbb{N}}+{\mathbb{Z}},<)$ 初等等价（复制者在 ${\mathbb{Z}}$-拷贝与末端留足安全间距即可），而稠密性、无端点性等虽可定义，良序性却不可定义。

称理论 $T$ **模型完备**（model-complete），若任意两个模型 $\mathcal{A},\mathcal{B}\models T$ 间的嵌入 $\mathcal{A}\subseteq\mathcal{B}$ 皆自动为初等嵌入；由**Robinson 检验**，这等价于每个公式在 $T$ 下等价于某个存在公式 $\exists\vec{y}\,\psi(\vec{x},\vec{y})$。Robinson 的**联合相容性定理**断言：若 $T_1,T_2\supseteq T_0$ 均一致，且 $T_0$ 在 $T_1,T_2$ 的公共语言中完备，则 $T_1\cup T_2$ 一致。借助这些工具，模型论可以将抽象逻辑系统推向极值刻画：**Lindström 定理**指出，经典一阶逻辑是在满足**紧致性**与**向下可数 Löwenheim–Skolem 性质**的全部正则抽象逻辑中*表达力最强*的系统——任何真扩张（如二阶逻辑、$\mathcal{L}_{\omega_1,\omega}$ 或添入“有限多”量词 $Q_0$）必然破坏这两条基本性质之一。

## 4.2 量词消去（QE）四大经典范例

### 4.2.1 量词消去的语义判准

欲证一阶理论 $T$ 具有量词消去（QE），无需逐公式硬算，只需消除**最内层单存在量词** $\exists x\,\bigwedge_i \lambda_i(x,\vec{y})$（其中 $\lambda_i$ 为原子或否定原子公式）。模型论给出极优雅的语义判准：

> [!IMPORTANT] 引理 4.3（量词消去的子结构延拓判准）
> 理论 $T$ 具有量词消去，当且仅当对任意两个模型 $\mathcal{M},\mathcal{N}\models T$、它们的任意公共子结构 $\mathcal{A}\subseteq\mathcal{M},\mathcal{N}$、任意无量词公式 $\psi(x,\vec{y})$ 与 $\vec{a}\in A^k$，只要 $\mathcal{M}\models\exists x\,\psi(x,\vec{a})$，便必有 $\mathcal{N}\models\exists x\,\psi(x,\vec{a})$（等价地，存在 $\mathcal{N}$ 的初等扩张 $\mathcal{N}'\succeq\mathcal{N}$ 使 $\mathcal{A}$ 上某见证元可在 $\mathcal{N}'$ 中找到）。

**证明要点.** 必要性：$\exists x\,\psi(x,\vec{a})$ 等价于仅含参数 $\vec{a}\in A^k$ 的无量词公式，其真值由公共子结构 $\mathcal{A}$ 决定。充分性：固定存在公式 $\theta(\vec{y})=\exists x\,\psi(x,\vec{y})$（$\psi$ 无量词），记其全部无量词推论集合 $\Gamma(\vec{y})\coloneqq\{\chi(\vec{y}) \text{ 无量词} : T\vdash \theta(\vec{y})\to\chi(\vec{y})\}$。只需证 $T\cup\Gamma(\vec{c})\models\theta(\vec{c})$，随后由紧致性取有限合取，即得等价的无量词公式。取模型 $\mathcal{N}\models T\cup\Gamma(\vec{c})$，记 $\mathcal{A}$ 为 $\vec{c}$ 在 $\mathcal{N}$ 中生成的子结构；则理论 $T\cup\mathrm{Diag}(\mathcal{A})\cup\{\theta(\vec{c})\}$ 必一致：否则 $\mathrm{Diag}(\mathcal{A})$ 中有限条句子的合取 $\delta(\vec{c})$ 满足 $T\vdash\theta(\vec{y})\to\neg\delta(\vec{y})$，即 $\neg\delta\in\Gamma$，与 $\mathcal{N}\models\Gamma(\vec{c})$ 矛盾。取其模型 $\mathcal{M}\models T$，则 $\mathcal{A}$ 同构嵌入 $\mathcal{M}$ 与 $\mathcal{N}$ 且 $\mathcal{M}\models\exists x\,\psi(x,\vec{c})$，由判准即得 $\mathcal{N}\models\exists x\,\psi(x,\vec{c})$。 $\blacksquare$

### 4.2.2 四大核心理论：$\mathrm{DLO}$、$\mathrm{ACF}_p$、$\mathrm{RCF}$ 与 Presburger 算术

> [!IMPORTANT] 定理 4.4（四大经典理论的量词消去）
> 1. **无端点稠密线性序 $\mathrm{DLO}$**（语言 $\{<\}$）：任意有限子结构 $\mathcal{A}$ 的一个新见证元 $b\in\mathcal{M}$ 要么落在最大元右侧、最小元左侧，要么落在某对相邻元 $(a_i,a_{i+1})$ 之间。因 $\mathcal{N}$ 同样稠密无端点，必可找到同样位置的 $b'\in\mathcal{N}$。由引理 4.3，$\mathrm{DLO}$ 具有有效 QE 且完备（Cantor 往返证唯一可数模型 $({\mathbb{Q}},<)$）。
> 2. **代数闭域 $\mathrm{ACF}_p$**（特征 $0$ 或素数 $p$，语言 $\{0,1,+,-,\cdot\}$）：给定子环（整环）$\mathcal{A}\subseteq\mathcal{M},\mathcal{N}$，把无量词部分写成析取范式后，只需逐支检验有限个一元多项式等式与不等式的合取是否有解：$\bigwedge_i f_i(x)=0 \land \bigwedge_j g_j(x)\neq 0$。若存在等式非零，记其最大公因式 $d(x)\in\operatorname{Frac}(\mathcal{A})[x]$，条件等价于存在 $x$ 使 $d(x)=0$ 且 $\prod g_j(x)\neq 0$；因 $\mathcal{M},\mathcal{N}$ 均为代数闭域，$d$ 的根全是 $\prod g_j$ 的根当且仅当 $d\mid(\prod g_j)^{\deg d}$，故该条件等价于 $d\nmid (\prod g_j)^{\deg d}$，这纯属系数判定，与所在母域无关。若所有 $f_i\equiv 0$，因代数闭域无限，只要每个 $g_j$ 非零多项式，就总能避开有限个根找到 $x\in\mathcal{N}$。由引理 4.3，$\mathrm{ACF}_p$ 具有有效 QE 且完备。
> 3. **实闭域 $\mathrm{RCF}$**（语言 $\{0,1,+,-,\cdot,<\}$，**Tarski–Seidenberg 定理**）：将多项式符号约束（$=0, >0$）按一元多项式实根排序与 Sturm 序列（或代数闭包上根的局部符号判定）消去单个 $\exists x$，得出 $\mathrm{RCF}$ 具有有效 QE 且完备（衔接卷四第 8 章）。几何推论：半代数集在多项式映射下的像仍为半代数集。
> 4. **Presburger 算术** $\mathrm{Th}({\mathbb{Z}},0,1,+,<,\{m\mid\cdot\}_{m\ge 2})$：在 Cooper 算法中，将目标存在量词 $\exists x$ 中各处 $x$ 的系数缩放至最小公倍数 $L$ 后换元为 $x'$（并附加条件 $L\mid x'$），再把公式化为下界 $a_i < x'$、上界 $x' < b_j$ 与余数条件 $m_k \mid (x' + c_k)$ 的布尔组合；利用所有余数周期 $M=\operatorname{lcm}(m_k)$，存在性等价于检验有限组“极大下界偏移 $a_i + t$”（$1\le t\le M$）及 $-\infty$ 分支极限 $t\in\{1,\dots,M\}$，完全消去量词。

$\mathrm{ACF}_p$ 的量词消去立即催生代数几何中三大著名推论：(a) **Chevalley 定理**——代数闭域上可构造集（局部闭集有限并）在多项式映射下的像仍为可构造集；(b) **弱 Hilbert 零点定理**（见习题 4.2）——若多项式系在 ${\mathbb{C}}^n$ 上无共同零点，其生成理想必含 $1$；(c) **Ax–Grothendieck 定理**（见习题 4.5）——${\mathbb{C}}^n$ 上任意单射多项式映射必为满射。

## 4.3 省略类型、素模型与 $\aleph_0$-范畴性

设 $T$ 为可数语言上的完备理论。集合 $p(\vec{x})$ 称为**部分 $n$-型**，若它与 $T$ 一致（即存在模型 $\mathcal{M}\models T$ 及元组 $\vec{a}\in M^n$ 实现 $p$：$\mathcal{M}\models\varphi(\vec{a})$ 对一切 $\varphi\in p$）；若 $p$ 极大一致则称为**完备 $n$-型**，全体组成空间 $S_n(T)$。若存在单条公式 $\theta(\vec{x})$ 与 $T$ 一致且对每个 $\varphi\in p$ 皆有 $T\vdash\theta(\vec{x})\to\varphi(\vec{x})$，称 $p$ 为**主型**（isolated / principal type）；否则为**非主型**。

> [!IMPORTANT] 定理 4.5（省略类型定理与素模型）
> 设 $\mathcal{L}$ 可数，$T$ 完备且一致。若 $\{p_k(\vec{x}_k)\}_{k<\omega}$ 为可数族非主部分型，则存在 $T$ 的可数模型 $\mathcal{M}\models T$ 同时**省略**全部 $p_k$（即每个 $p_k$ 均无元组实现）。

**Henkin 强制构造.** 向 $\mathcal{L}$ 添加可数新常元 $C=\{c_0,c_1,\dots\}$，从 $\Gamma_0=T$ 出发，逐步构造一致扩张 $\Gamma_s=T\cup\Delta_s$，其中 $\Delta_s$ 有限且递增，同时穿插三类任务：(1) 决定每句 $\psi_m$ 或 $\neg\psi_m$；(2) 为每个存在句添见证元 $\exists x\,\alpha(x)\to\alpha(c)$；(3) 对每个非主型 $p_k(\vec{x})$ 与每个长度匹配的常元元组 $\vec{c}\in C^{n_k}$，确保最终省略。令 $\gamma(\vec{c},\vec{d})$ 为 $\Delta_s$ 的合取，$\vec{d}$ 为其余新常元。将 $\vec{d}$ 存在量化得 $\theta(\vec{x})\coloneqq\exists\vec{y}\,\gamma(\vec{x},\vec{y})$，其中 $\vec{c}$ 若有重复常元，另合取相应的坐标等式。因 $\Gamma_s$ 与 $T$ 一致，故 $\theta(\vec{x})$ 与 $T$ 一致；又因 $p_k$ 为非主型，$\theta$ 不能隔离 $p_k$，故必存在某个 $\varphi\in p_k$ 使 $T\not\vdash\theta(\vec{x})\to\varphi(\vec{x})$，即 $\Gamma_s\cup\{\neg\varphi(\vec{c})\}$ 仍一致。将该单句 $\neg\varphi(\vec{c})$ 添入 $\Gamma_{s+1}$ 即阻止 $\vec{c}$ 实现 $p_k$。取并集构成的 Henkin 项模型恰好满足 $T$ 且省略全部 $p_k$。（拓扑上这正是 Stone 空间 $S_n(T)$ 上 Baire 纲定理的语法镜像：非主型对应无内点闭集。） $\blacksquare$

若可数模型 $\mathcal{M}$ 中每个有限元组均实现主型，称 $\mathcal{M}$ 为**原子模型**（atomic model）；可证可数原子模型恰好是**素模型**（可初等嵌入 $T$ 的一切模型），且在同构意义下唯一。另一端则是尽可能丰富的**$\kappa$-饱和模型**：对任意基数 $<\kappa$ 的参数集 $A\subseteq M$，每个 $p\in S_1(A)$ 均在 $M$ 中实现。

> [!IMPORTANT] 定理 4.6（Ryll–Nardzewski 可数范畴性定理）
> 设 $T$ 为可数语言上的完备理论且无有限模型。则以下三条彼此等价：
>
> 1. $T$ 是 **$\aleph_0$-范畴的**（所有可数无限模型彼此同构）；
> 2. 对每个 $n\ge 1$，完备 $n$-型空间 $S_n(T)$ 是**有限**的；
> 3. 对每个 $n\ge 1$，在 $T$-等价意义下仅存在**有限多个**自由变元含于 $\{x_1,\dots,x_n\}$ 的公式。

**证明.** $(2)\iff(3)$：每个公式定义 $S_n(T)$ 的一个闭开集，两公式在 $T$ 下等价当且仅当它们定义同一集合。若 $S_n(T)$ 有限，至多有 $2^{|S_n(T)|}$ 个这样的集合。反之，若只有 $m$ 个不等价公式，则一个完备型由这 $m$ 个公式的真值决定，故至多有 $2^m$ 个完备型。

  $(2)\implies(1)$：每个有限拓扑 Hausdorff 空间均为离散空间，故每个 $p\in S_n(T)$ 皆为主型。从而 $T$ 的*每一个*可数模型都是原子模型。由可数原子模型的唯一性（标准往返构造：每次扩充一元组，新元与当前元组的主型在另一模型中必有实现），所有可数模型两两同构。

  $(1)\implies(2)$：反设存在某个 $n\ge 1$ 使 $S_n(T)$ 无限。先说明此时必存在一个非主型 $p\in S_n(T)$：若每个 $p\in S_n(T)$ 皆被闭开集 $U_p$ 孤立，则 $\{U_p\}_{p\in S_n(T)}$ 构成紧空间 $S_n(T)$ 的不相交开覆盖，由紧性只能有限，矛盾。取此非主型 $p\in S_n(T)$：一方面由紧致性存在可数模型 $\mathcal{M}_1\models T$ 实现 $p$；另一方面由省略类型定理 4.5 存在可数模型 $\mathcal{M}_2\models T$ 省略 $p$。因实现与省略非主型为初等同构不变量，$\mathcal{M}_1\not\cong\mathcal{M}_2$，与 $T$ 为 $\aleph_0$-范畴矛盾。 $\blacksquare$

由此顺带证得 **Vaught 非二定理**：设 $I(T,\aleph_0)$ 为 $T$ 的非同构可数模型个数，则 $I(T,\aleph_0)\neq 2$。反设恰有两个。每个型都在某个可数模型中实现，故各 $S_n(T)$ 可数，从而 $T$ 有素模型 $\mathcal{M}_0$ 与可数饱和模型 $\mathcal{M}_1$。因 $T$ 不是 $\aleph_0$-范畴的，存在非主型 $p$，它被 $\mathcal{M}_0$ 省略，而被 $\mathcal{M}_1$ 中某元组 $\vec{a}$ 实现。令 $T'\coloneqq\mathrm{Th}(\mathcal{M}_1,\vec{a})$。$(\mathcal{M}_1,\vec{a})$ 仍饱和，故 $T'$ 的各型空间可数，$T'$ 也有素模型 $(\mathcal{N},\vec{b})$；又限制映射 $S_n(T')\to S_n(T)$ 为满射，故 $T'$ 同样不是 $\aleph_0$-范畴的，有非主型 $q$ 被 $(\mathcal{N},\vec{b})$ 省略。于是 $\mathcal{N}$ 实现 $p$，故 $\mathcal{N}\not\cong\mathcal{M}_0$；$(\mathcal{N},\vec{b})$ 不饱和，故 $\mathcal{N}\not\cong\mathcal{M}_1$。这给出第三个可数模型，矛盾。结合 Morley 的计数定理，$I(T,\aleph_0)$ 只能取 $1,3,4,\dots,\aleph_0,\aleph_1,2^{\aleph_0}$；至于 $\aleph_1<2^{\aleph_0}$ 时能否取到 $\aleph_1$，即 **Vaught 猜想**，至今未决。

> [!WARNING] 量词消去与模型完备性的区别
> 模型完备性仅要求所有公式等价于*存在公式*（而非无量词公式）。典型反例是实闭域在无序语言 $\{0,1,+,-,\cdot\}$ 中：**它是模型完备的**（因 $x>0 \iff \exists y\,(y\neq 0\land x=y^2)$，且 $x\le 0$ 亦等价于 $\exists y\,(x=-y^2)$），却**不具备量词消去**（因不带 $<$ 时无量词公式仅能定义有限集或其补集，无法定义开射线 $(0,+\infty)$）。只有添入序符号 $<$ 后，实闭域才拥有完全的量词消去。

## 4.4 代码：Fourier–Motzkin 量词消去与有限 EF 博弈

### Python：Fourier–Motzkin 实线性不等式消元与 EF 博弈求解器

下方纯标准库脚本实现两项经典模型论算法：(1) **Fourier–Motzkin 消元**（对应 $\mathrm{Th}({\mathbb{R}},+,<,0,1)$ 线性实算术量词消去），消除多变量线性不等式组中的指定存在变量并核验投影可行性；(2) **有限线性序 EF 博弈极小极大判定器**，验证命题 4.2 中的阈值 $2^r - 1$。

```python
from fractions import Fraction

# 1) Fourier-Motzkin 消去: 每条不等式表示为 (a-0, ..., a-{k-1}, b) 含义为 sum a-i x-i <= b
def fm_eliminate(ineqs, var_idx):
    pos, neg, zero = [], [], []
    for row in ineqs:
        c = row[var_idx]
        if c > 0:
            # 归一化为 x-i <= rhs
            pos.append(tuple(Fraction(v, c) for v in row))
        elif c < 0:
            # 归一化为 lhs <= x-i (同除 -c > 0)
            neg.append(tuple(Fraction(v, -c) for v in row))
        else:
            zero.append(tuple(Fraction(v) for v in row))
    out = [r[:var_idx] + r[var_idx+1:] for r in zero]
    # 合并每一对 neg + pos: (neg-rest + pos-rest) <= 0
    for nr in neg:
        for pr in pos:
            comb = tuple(nr[j] + pr[j] for j in range(len(nr)))
            out.append(comb[:var_idx] + comb[var_idx+1:])
    # 过滤恒真不等式 (0 <= b 且 b >= 0) 并检测矛盾 (0 <= b 且 b < 0)
    cleaned = []
    for r in out:
        if all(v == 0 for v in r[:-1]):
            if r[-1] < 0:
                return [(Fraction(0),) * (len(r)-1) + (Fraction(-1),)]
            continue
        cleaned.append(r)
    return list(set(cleaned))

# 系统: x + y <= 4, -x + y <= 2, x - 2y <= 1, -x <= 0 (变量 0=x, 1=y)
sys1 = [
    (1, 1, 4),
    (-1, 1, 2),
    (1, -2, 1),
    (-1, 0, 0),
]
after_x = fm_eliminate(sys1, 0)
print("After eliminating x (y constraints):")
for r in sorted(after_x):
    print(f"  {float(r[0]):+.2f}*y <= {float(r[1]):.2f}")
after_xy = fm_eliminate(after_x, 0)
print("Feasible?", after_xy == [] or all(r[-1] >= 0 for r in after_xy))

# 再测不可行系统: x + y <= 1, x - y <= 1, -x <= -2
sys_bad = [(1, 1, 1), (1, -1, 1), (-1, 0, -2)]
bad_res = fm_eliminate(fm_eliminate(sys_bad, 0), 0)
print("Bad system feasible?", not (bad_res and bad_res[0][-1] < 0))

# 2) 有限线性序 EF 博弈 Duplicator 必胜判定器 (记忆化搜索)
from functools import lru_cache

def is_partial_iso(pairs):
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            a1, b1 = pairs[i]
            a2, b2 = pairs[j]
            if (a1 < a2) != (b1 < b2) or (a1 == a2) != (b1 == b2):
                return False
    return True

def ef_dup_wins(m, n, r):
    @lru_cache(maxsize=None)
    def win(rem, a_pts, b_pts):
        if rem == 0:
            return True
        cap = (1 << (rem - 1)) - 1
        def rep(pts, lim):
            ext = (-1,) + pts + (lim,)
            out = set()
            for i in range(len(ext) - 1):
                lo, hi = ext[i] + 1, ext[i + 1] - 1
                if lo > hi: continue
                out.add(lo); out.add(hi)
                for d in range(1, min(cap, hi - lo) + 1):
                    out.add(lo + d); out.add(hi - d)
                out.add((lo + hi) // 2)
            return out
        def ok(x, y):
            return all((x < pa) == (y < pb) and (x == pa) == (y == pb)
                       for pa, pb in zip(a_pts, b_pts))
        def ins(pts, v):
            i = 0
            while i < len(pts) and pts[i] < v: i += 1
            return pts[:i] + (v,) + pts[i:]
        for a in rep(a_pts, m):
            if not any(win(rem - 1, ins(a_pts, a), ins(b_pts, b)) for b in rep(b_pts, n) if ok(a, b)):
                return False
        for b in rep(b_pts, n):
            if not any(win(rem - 1, ins(a_pts, a), ins(b_pts, b)) for a in rep(a_pts, m) if ok(a, b)):
                return False
        return True
    return win(r, (), ())

print("EF_2(L_3, L_4):", ef_dup_wins(3, 4, 2))
print("EF_2(L_2, L_3):", ef_dup_wins(2, 3, 2))
print("EF_3(L_7, L_8):", ef_dup_wins(7, 8, 3))
```

  **运行结果与观察**：Fourier–Motzkin 精确消元将可行系统投影至关于 $y$ 的边界并判定可行（`True`），将不可行系统归约为 $0 \le -1$（`False`）；EF 博弈精确验证了 $r=2$ 阈值 $2^2 - 1 = 3$：$L_3 \equiv_2 L_4$（`True`），但 $L_2 \not\equiv_2 L_3$（`False`，破坏者只需在 $L_3$ 中选正中元迫使 $L_2$ 无空隙回应）。

> [!NOTE] 从基础模型论走向稳定理论、o-极小性与超积
> 本章的量词消去与类型空间是随后三章的直接地基：第 5 章在 Stone 类型空间 $S_n(T)$ 上引入 Morley 秩与 Shelah 分叉独立性；第 6 章将实闭域的区间并分解抽象为一般的 o-极小性与 NIP 理论；第 7 章则用超积构造为紧致性与 $\mathrm{ACF}_0/\overline{{\mathbb{F}}_p}$ 的 Lefschetz 原理提供纯代数视角。

## 本章习题

1. **4.1** **[基础]**  利用紧致性定理证明：(1) 算术理论 $\mathrm{Th}({\mathbb{N}},+,\cdot,0,1,<)$ 存在含无穷大元素的非标准模型；(2) 图论中不存在有限公理集（甚至不存在任何一阶句集）使全部模型恰好为所有有限或无限连通图。
2. **4.2** **[基础]**  （**从 $\mathrm{ACF}_0$ 量词消去推导弱 Hilbert 零点定理**）设 $f_1,\dots,f_m\in{\mathbb{C}}[x_1,\dots,x_n]$ 在 ${\mathbb{C}}^n$ 上无共同零点。说明为何 $1\in (f_1,\dots,f_m)$（提示：若 $1\notin I$，取极大理想 $\mathfrak{m}\supseteq I$ 并取域扩张 ${\mathbb{C}}[x]/\mathfrak{m}$ 的代数闭包 $K\models\mathrm{ACF}_0$，再用 $\mathrm{ACF}_0$ 的模型完备性将有解句子拉回 ${\mathbb{C}}$）。
3. **4.3** **[进阶]**  证明整数序理论 $\mathrm{Th}({\mathbb{Z}},<)$ 不具备量词消去（构造两对元素，满足完全相同的无量词公式，却可由某个存在公式区分），并验证在添加后继函数 $S(x)=x+1$ 与前驱函数 $P(x)=x-1$ 后，理论 $\mathrm{Th}({\mathbb{Z}},<,S,P,0)$ 具备量词消去。
4. **4.4** **[进阶]**  证明任意实闭域 $(R,0,1,+,-,\cdot,<)$ 的一阶带参数可定义一元子集 $D\subseteq R$ 必为有限个点与开区间之并（$o$-极小性）：利用定理 4.4(3) 的量词消去将定义公式化为有限个一元多项式符号条件的布尔组合，再由多项式有限根性质分析区间符号。
5. **4.5** **[挑战]**  （**Ax–Grothendieck 定理完整证明**）证明：任意单射多项式映射 $F:{\mathbb{C}}^n\to{\mathbb{C}}^n$ 必为满射。思路提示：(1) 先证明该定理在每个有限域代数闭包 $\overline{{\mathbb{F}}_p}$ 上显然成立（因多项式系仅涉及有限个系数，落在某有限域 ${\mathbb{F}}_q$ 中，映射限制在有限集合 ${\mathbb{F}}_q^n$ 上单射必满射）；(2) 对每个固定次数 $d$ 与维数 $n$，将“每个次数 $\le d$ 的单射多项式映射必满射”写成一个单一一阶句子 $\Phi_{n,d}$；(3) 由 $\mathrm{ACF}_p$ 完备性及 $\mathrm{ACF}_0$ 紧致性/转移原理将 $\Phi_{n,d}$ 传递至 ${\mathbb{C}}$。
6. **4.6** **[编程]**  扩充本节 Fourier–Motzkin 脚本，检验一个含 $4$ 变量 $(x_1,x_2,x_3,x_4)$ 的线性不等式系统并逐层打印每次消元后的不等式数（观察潜在二次膨胀 $O(m^2)$）；同时运行有限线性序 EF 博弈判定器核验 $r=2$ 时 $L_3\equiv_2 L_4$ 与 $r=3$ 时 $L_6\not\equiv_3 L_7$（$L_7$ 为临界阈值）。
