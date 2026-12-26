# 第 9 章 笛卡尔闭范畴与 Curry–Howard–Lambek 对应

> [!TIP] 把函数变成数据，让逻辑、程序与范畴合三为一
> 回顾普通集合与函数范畴 $\mathbf{Set}$，它拥有一项重要的封闭性质：两个集合 $A, B$ 之间的全体函数 $\operatorname{Hom}_{\mathbf{Set}}(A, B)$ 本身**依然是一个集合**——即 $\mathbf{Set}$ 内部的一个对象。在编程语言中，这一性质被称为**“函数是一等公民（first-class objects）”**：函数不仅能够作用于数据，还可以作为参数传入另一个高阶函数，或作为返回值被构造出来。形象地说，任何纯函数 $\mathbf{Bool} \to \mathbf{Int}$ 都完全等价于一对整数 $\mathbf{Int} \times \mathbf{Int} = \mathbf{Int}^2$，C++ 标准库中处理 `char` 的 `isupper` 甚至直接以 $256$-元组 $\mathbf{bool}^{256}$ 的查找表实现——函数与数据结构之间本无鸿沟，**指数对象 $B^A$ 就是把外在态射集内化为范畴内部对象的万有构造**。
>
> 然而在一般范畴中，$\operatorname{Hom}_{\mathcal{C}}(A, B)$ 只是“漂浮在范畴外部”的集合，并不一定对应范畴内的对象。当一个拥有有限积的范畴允许我们对任意对象 $A, B$ 将态射集内化为指数对象 $B^A$（等价于允许把二元函数 $C \times A \to B$ 柯里化为 $C \to B^A$），它便成为**笛卡尔闭范畴**（Cartesian Closed Category, CCC）。连接逻辑学、类型论与范畴论的重要对应——**Curry–Howard–Lambek 对应**——揭示出：
>
> **直觉主义命题逻辑（公式与证明）** $\;\longleftrightarrow\;$
> **简单类型 $\lambda$-演算（类型与程序）** $\;\longleftrightarrow\;$
> **笛卡尔闭范畴（对象与态射）**
>
> 这里取含 $\top,\wedge,\Rightarrow$ 的逻辑片段，并按相应的等式规则识别证明和程序。若再加入 $\bot,\vee$，则类型中须有空类型与和类型，范畴中须有有限余积。而在本章末尾，Lawvere 不动点定理与 $\omega$-CPO 语义还将进一步揭示：CCC 不仅支撑了强类型编程的静态安全，还用简短的对角线论证统一了 Cantor 定理、Gödel 不完备定理与递归计算的 $Y$-组合子。

## 9.1 笛卡尔闭范畴与指数算术律

### 9.1.1 定义与核心实例

> [!NOTE] 定义 9.1（笛卡尔闭范畴）
> 范畴 $\mathcal{C}$ 称为**笛卡尔闭范畴**（cartesian closed category, 简称 CCC），如果满足以下两条条件：
>
> 1. $\mathcal{C}$ 具有所有有限积（即存在终对象 $1$，且任意两对象 $A, B$ 均有二元积 $A \times B$ 及投影 $\pi_1, \pi_2$）；
> 2. 对任意对象 $A, B \in \mathcal{C}$，存在一个**指数对象**（exponential object，亦称内部 Hom） $B^A$（亦记作 $[A \to B]$ 或 $A \Rightarrow B$）以及**求值态射**（evaluation） $\operatorname{ev}_{A,B} \colon B^A \times A \to B$，满足如下泛性质：对任意对象 $C \in \mathcal{C}$ 及任意态射 $f \colon C \times A \to B$，存在**唯一**态射 $\lambda f = \operatorname{curry}(f) \colon C \to B^A$ 使得下图交换：
>
> ![矢量示意图](./figures/tikz-8398ac247e.svg)
>
> 用伴随函子的语言等价地表述：$\mathcal{C}$ 具有有限积，且对每个对象 $A \in \mathcal{C}$，乘积自函子 $(- \times A) \colon \mathcal{C} \to \mathcal{C}$ 存在右伴随 $(-)^A \colon \mathcal{C} \to \mathcal{C}$：
>
> $$
> \mathcal{C}(C \times A, B) \cong \mathcal{C}(C, B^A),
> $$
>
> 其伴随余单位恰好是 $\operatorname{ev}_{A,B} \colon B^A \times A \to B$，而伴随转置 $\operatorname{curry} \colon f \mapsto \lambda f$ 与其逆 $\operatorname{uncurry} \colon h \mapsto \operatorname{ev}_{A,B} \circ (h \times \mathrm{id}_A)$ 分别称为**柯里化**与**反柯里化**。若 $\mathcal{C}$ 还同时具有有限余积（始对象 $0$ 与二元和 $A + B$），则称为**双笛卡尔闭范畴**（bicartesian closed category）。

由伴随理论（或直接通过万有性验证），指派 $(A, B) \mapsto B^A$ 构成双函子 $\mathcal{C}^{\mathrm{op}} \times \mathcal{C} \to \mathcal{C}$：对态射 $f \colon B \to C$，协变作用 $[A \to f] = f^A \colon B^A \to C^A$ 定义为 $\lambda(f \circ \operatorname{ev}_{A,B})$；逆变作用 $[f \to A] = A^f \colon A^C \to A^B$ 定义为 $\lambda(\operatorname{ev}_{C,A} \circ (\mathrm{id}_{A^C} \times f))$。

#### 例 9.2（经典 CCC 与重要反例）

1. **集合范畴 $\mathbf{Set}$ 与小范畴范畴 $\mathbf{Cat}$**：在 $\mathbf{Set}$ 中 $B^A = \mathbf{Set}(A, B)$ 为函数集合，对有限集恰有 $|B^A| = |B|^{|A|}$；在 $\mathbf{Cat}$ 中，两小范畴 $\mathcal{A}, \mathcal{B}$ 的指数正是函子范畴 $\operatorname{Fun}(\mathcal{A}, \mathcal{B})$，对双变量函子 $F \colon \mathcal{C} \times \mathcal{A} \to \mathcal{B}$，$\lambda F$ 把对象 $c$ 映到函子 $F(c, -)$，把态射 $u \colon c \to c'$ 映到自然变换 $F(u, -)$。
2. **布尔代数与 Heyting 代数**：每个偏序集 $(P, \le)$ 都可视作范畴，其中终对象是最大元 $1$，二元积是最大下界 $\wedge$。若一个带有限交与有限并的偏序集构成 CCC，则称为 **Heyting 代数**——它正是直觉主义命题逻辑的代数模型。特别地，任意**布尔代数** $B$ 都是 CCC，其指数由实质蕴涵 $[a \to b] \coloneqq \neg a \vee b$ 给出：
  
- 求值态射存在即 $(\neg a \vee b) \wedge a = (\neg a \wedge a) \vee (b \wedge a) = 0 \vee (b \wedge a) \le b$；
- 柯里化存在即若 $c \wedge a \le b$，则 $c = c \wedge (a \vee \neg a) = (c \wedge a) \vee (c \wedge \neg a) \le b \vee \neg a = [a \to b]$（唯一性在偏序范畴中自动成立）。
3. **有向多重图范畴 $\mathbf{Grph}$ 与 $\omega$-CPO 范畴**：有向多重图与图同态范畴 $\mathbf{Grph} = [\mathbf{Par}^{\mathrm{op}}, \mathbf{Set}]$ 是 CCC（它正是预层范畴的特例，见下定理）；记 $\mathrm{No}$ 为单顶点无边图（即第 4 章的 $G_0$）、$\mathrm{Ar}$ 为单有向边图（即 $G_1$），则指数图 $[G \to H]$ 的顶点集是 $\operatorname{Hom}_{\mathbf{Grph}}(G \times \mathrm{No}, H)$（即从 $G$ 顶点集到 $H$ 顶点集的普通函数，而非图同态），边集是 $\operatorname{Hom}_{\mathbf{Grph}}(G \times \mathrm{Ar}, H)$。此外，用于编程语言指称语义的 $\omega$-完备偏序集（$\omega$-CPO）与连续映射范畴也是 CCC（尽管严格 $\omega$-CPO 与严格连续映射子范畴不是）。
4. **经典反例：$\mathbf{Vect}_k$ 不是笛卡尔闭范畴**：$\mathbf{Vect}_k$ 的有限积是直和 $\oplus$，终对象是零空间 $\{0\}$，同时 $\{0\}$ 也是始对象。假如 $\mathbf{Vect}_k$ 是 CCC，则对任意向量空间 $B$，左伴随 $(- \oplus B)$ 必保持始对象，导致 $\{0\} \oplus B \cong \{0\}$——对 $B \ne \{0\}$ 显然矛盾。虽然线性映射空间 $\operatorname{Hom}_k(V, W)$ 本身是向量空间，但它的左伴随是**张量积** $- \otimes_k V$ 而非笛卡尔积 $- \oplus V$，因此 $\mathbf{Vect}_k$ 是**幺半闭范畴**而非笛卡尔闭范畴。

> [!IMPORTANT] 定理 9.3（预层范畴是笛卡尔闭范畴）
> 对任意小范畴 $\mathcal{A}$，其预层范畴 $\widehat{\mathcal{A}} \coloneqq \operatorname{Fun}(\mathcal{A}^{\mathrm{op}}, \mathbf{Set})$ 是笛卡尔闭范畴，其中两预层 $Y, Z \in \widehat{\mathcal{A}}$ 的指数预层 $Z^Y$ 显式定义为：
>
> $$
> Z^Y(A) \coloneqq \widehat{\mathcal{A}}\bigl(\mathbf{y}(A) \times Y,\; Z\bigr) \qquad (A \in \mathcal{A}),
> $$
>
> 这里 $\mathbf{y}(A) = \mathcal{A}(-, A)$ 是 $A$ 的可表预层。

**证明.** 为什么必须这样定义 $Z^Y(A)$？先做一个米田思想实验：假如指数 $Z^Y$ 存在，则对任意 $A \in \mathcal{A}$，米田引理与伴随要求迫使

$$
Z^Y(A) \cong \widehat{\mathcal{A}}\bigl(\mathbf{y}(A), Z^Y\bigr) \cong \widehat{\mathcal{A}}\bigl(\mathbf{y}(A) \times Y, Z\bigr).
$$

（特别可见预层指数一般*不是*逐点计算 $Z(A)^{Y(A)}$。）现在按此式定义 $Z^Y$，它对态射 $f \colon A' \to A$ 的作用通过预复合 $\mathbf{y}(f) \times \mathrm{id}_Y$ 给出，显然成为预层且对 $Z$ 函子化。

下证 $(- \times Y) \dashv (-)^Y$。首先，因为 $\widehat{\mathcal{A}}$ 中的积与余极限均逐点计算，而 $\mathbf{Set}$ 中 $(- \times S)$ 有右伴随故保持一切余极限，因此 $\widehat{\mathcal{A}}$ 中的乘积函子 $(- \times Y)$ 也保持一切余极限。其次，由第 8 章稠密定理，任意预层 $X \in \widehat{\mathcal{A}}$ 都是其元素范畴 $\int X$ 上可表预层的余极限：$X \cong \operatorname{colim}_{(A, x) \in \int X} \mathbf{y}(A)$。于是对任意 $X, Z \in \widehat{\mathcal{A}}$，有如下自然同构链：

$$
\begin{aligned}
\widehat{\mathcal{A}}(X, Z^Y)
&\cong \widehat{\mathcal{A}}\!\left(\operatorname{colim}_{(A, x) \in \int X} \mathbf{y}(A),\; Z^Y\right) && \text{（稠密定理）} \\
&\cong \lim_{(A, x) \in (\int X)^{\mathrm{op}}} \widehat{\mathcal{A}}\bigl(\mathbf{y}(A), Z^Y\bigr) && \text{（逆变 Hom 变余极限为极限）} \\
&\cong \lim_{(A, x) \in (\int X)^{\mathrm{op}}} Z^Y(A) && \text{（米田引理）} \\
&= \lim_{(A, x) \in (\int X)^{\mathrm{op}}} \widehat{\mathcal{A}}\bigl(\mathbf{y}(A) \times Y,\; Z\bigr) && \text{（$Z^Y$ 的定义）} \\
&\cong \widehat{\mathcal{A}}\!\left(\operatorname{colim}_{(A, x) \in \int X} \bigl(\mathbf{y}(A) \times Y\bigr),\; Z\right) && \text{（逆变 Hom 性质）} \\
&\cong \widehat{\mathcal{A}}\!\left(\Bigl(\operatorname{colim}_{(A, x) \in \int X} \mathbf{y}(A)\Bigr) \times Y,\; Z\right) && \text{（$- \times Y$ 保持余极限）} \\
&\cong \widehat{\mathcal{A}}(X \times Y, Z) && \text{（稠密定理）}.
\end{aligned}
$$

每一步皆对 $X, Z$ 自然，证毕。 $\blacksquare$

### 9.1.2 指数算术律与分配律

> [!IMPORTANT] 定理 9.4（CCC 算术定律）
> 设 $\mathcal{C}$ 为笛卡尔闭范畴，$A, B, C \in \mathcal{C}$ 为任意对象。则下列自然同构成立（其中 (v)–(vii) 在所需始对象 $0$ 或有限余积 $+$ 存在时成立）：
>
> $$
> \begin{aligned}
> \text{(i)}\;& 1^A \cong 1, & \text{(ii)}\;& A^1 \cong A, \\
> \text{(iii)}\;& C^{A \times B} \cong (C^B)^A, & \text{(iv)}\;& (B \times C)^A \cong B^A \times C^A, \\
> \text{(v)}\;& A^0 \cong 1, & \text{(vi)}\;& C^{A + B} \cong C^A \times C^B, \\
> \text{(vii)}\;& 0 \times A \cong 0, & & (A + B) \times C \cong (A \times C) + (B \times C).
> \end{aligned}
> $$

**证明.** (1) **利用伴随保持极限与余极限证明 (i), (iv), (vii)**：因为 $(- \times A) \dashv (-)^A$，右伴随 $(-)^A$ 保持一切极限，特别保持终对象（空积）与二元积，立得 $1^A \cong 1$ 与 $(B \times C)^A \cong B^A \times C^A$。对偶地，左伴随 $(- \times C)$ 保持一切余极限，特别保持始对象（空余积）与二元余积，立得 $0 \times C \cong 0$ 与 $(A + B) \times C \cong (A \times C) + (B \times C)$——即任何含有限和的 CCC 自动是**分配范畴**。

(2) **用米田嵌入全忠实性证明 (ii), (iii), (v), (vi)**：对任意探测对象 $X \in \mathcal{C}$：

- (ii) $\mathcal{C}(X, A^1) \cong \mathcal{C}(X \times 1, A) \cong \mathcal{C}(X, A)$，故 $A^1 \cong A$。
- (iii) 利用积的结合律与两次柯里化伴随：
  
$$
\begin{aligned}
\mathcal{C}\bigl(X, C^{A \times B}\bigr)
  &\cong \mathcal{C}(X \times (A \times B), C) \cong \mathcal{C}((X \times A) \times B, C) \\
  &\cong \mathcal{C}(X \times A, C^B) \cong \mathcal{C}\bigl(X, (C^B)^A\bigr),
\end{aligned}
$$

  由米田引理立得 $C^{A \times B} \cong (C^B)^A$（相比仅用整体元素 $\operatorname{Hom}(1, -)$ 的证法，对任意探测对象 $X$ 应用米田引理在所有 CCC 中无需额外前提即可成立）。
- (v) 由 (vii) 知 $X \times 0 \cong 0$，故 $\mathcal{C}(X, A^0) \cong \mathcal{C}(X \times 0, A) \cong \mathcal{C}(0, A) \cong \{*\} \cong \mathcal{C}(X, 1)$，于是 $A^0 \cong 1$。
- (vi) 结合 (vii) 的分配律与余积万有性：
  
$$
\begin{aligned}
\mathcal{C}\bigl(X, C^{A + B}\bigr)
  &\cong \mathcal{C}\bigl(X \times (A + B), C\bigr) \cong \mathcal{C}\bigl((X \times A) + (X \times B), C\bigr) \\
  &\cong \mathcal{C}(X \times A, C) \times \mathcal{C}(X \times B, C) \\
  &\cong \mathcal{C}(X, C^A) \times \mathcal{C}(X, C^B) \cong \mathcal{C}(X, C^A \times C^B),
\end{aligned}
$$

  由米田引理立得 $C^{A + B} \cong C^A \times C^B$。 $\blacksquare$

## 9.2 简单类型 $\lambda$-演算与笛卡尔闭范畴的等价

$\lambda$-演算是函数式编程的形式语法基础，而带乘积与单位类型的简单类型 $\lambda$-演算在数学上完全等价于笛卡尔闭范畴。

### 9.2.1 简单类型 $\lambda$-演算的形式系统

> [!NOTE] 定义 9.5（简单类型 $\lambda$-演算（STLC））
> 一个（带乘积与单位类型的）**简单类型 $\lambda$-演算** $\mathcal{L}$ 由类型（types）、项（terms）、变量及带上下文的等式判断 $a =_X a'$（$X$ 为包含 $a, a'$ 中全部自由变量的有限变量集）组成，服从以下形成规则与等式公理：
>
> 1. **类型形成**：存在单位类型 $1$；若 $A, B$ 为类型，则有积类型 $A \times B$ 与函数类型 $[A \to B]$。
> 2. **项形成**：
>
> - 存在常量项 $* \colon 1$；对每个类型 $A$ 有可数多个变量 $x_i^A \colon A$；
> - 若 $a \colon A,\; b \colon B$，则有配对 $(a, b) \colon A \times B$；若 $c \colon A \times B$，则有投影 $\pi_1(c) \colon A,\; \pi_2(c) \colon B$；
> - **函数应用**：若 $f \colon [A \to B]$ 且 $a \colon A$，则有项 $f\,a \colon B$；
> - **$\lambda$-抽象**：若 $x \colon A$ 为变量且 $\varphi(x) \colon B$ 为项，则有项 $(\lambda x \in A.\,\varphi(x)) \colon [A \to B]$（其中 $x$ 成为约束变量）。
> 3. **核心等式公理**（除自反、对称、传递、上下文弱化、无捕获替换及合同律外）：
>
> $$
> \begin{aligned}
> (\text{1-}\eta) &\quad a =_X * && (a \colon 1), \\
>   (\times\text{-}\beta) &\quad \pi_1(a, b) =_X a,\quad \pi_2(a, b) =_X b && (a \colon A,\; b \colon B), \\
>   (\times\text{-}\eta) &\quad (\pi_1(c), \pi_2(c)) =_X c && (c \colon A \times B), \\
>   (\to\text{-}\beta) &\quad (\lambda x \in A.\,\varphi(x))\,a =_X \varphi(a) && (\text{$a$ 可安全代入 $x$}), \\
>   (\to\text{-}\eta) &\quad \lambda x \in A.\,(f\,x) =_X f && (x \notin X,\text{ 不在 $f$ 中自由}), \\
>   (\alpha) &\quad \lambda x \in A.\,\varphi(x) =_X \lambda x' \in A.\,\varphi(x') && (\text{约束变量重命名}).
> \end{aligned}
> $$

### 9.2.2 语法到范畴，范畴到内语言：Lambek 等价

> [!IMPORTANT] 定理 9.6（Lambek 等价定理）
> 1. **语法范畴 $\mathcal{C}(\mathcal{L})$**：给定任意简单类型 $\lambda$-演算 $\mathcal{L}$，以 $\mathcal{L}$ 的类型为对象，以“含至多一个自由变量 $x \colon A$ 的 $B$ 类型项 $\varphi(x)$ 在 $\alpha$-重命名与等式公理 $=_{\{x\}}$ 下的等价类 $[\varphi(x)]$”作为从 $A$ 到 $B$ 的态射；恒等态射为 $[x]$，态射 $[\varphi(x)] \colon A \to B$ 与 $[\psi(y)] \colon B \to C$ 的复合定义为替换 $[\psi(\varphi(x))]$。则 $\mathcal{C}(\mathcal{L})$ 是一个笛卡尔闭范畴。
> 2. **内语言 $\mathcal{L}(\mathcal{C})$**：反之，任意配备指定有限积与指数的 CCC $\mathcal{C}$ 都可构造其**内语言** $\mathcal{L}(\mathcal{C})$（以 $\mathcal{C}$ 的对象为类型，为每个态射引入相应的项，并把同一上下文中解释为相同态射的项视为相等），并且由内语言重构出的语法范畴与原范畴等价：
>
> $$
> \mathcal{C}\bigl(\mathcal{L}(\mathcal{C})\bigr) \simeq \mathcal{C}.
> $$

**核心验证（指数伴随与 $\beta/\eta$-公理的精确对应）.** 在 $\mathcal{C}(\mathcal{L})$ 中，终对象是 $1$（由 $(1\text{-}\eta)$，所有到 $1$ 的项都等于 $*$），乘积是 $A \times B$（由 $(\times\text{-}\beta)$ 与 $(\times\text{-}\eta)$ 分别保证投影相容与配对唯一），求值态射 $\operatorname{ev} \colon [A \to B] \times A \to B$ 由项 $[(\pi_1 u)\,(\pi_2 u)]$（$u \colon [A \to B] \times A$）给出。定义柯里化 $\Lambda$ 与反柯里化 $\Gamma$：

$$
\begin{aligned}
\Lambda &\colon \mathcal{C}(\mathcal{L})(C \times A, B) \to \mathcal{C}(\mathcal{L})(C, [A \to B]), \\
        &\qquad [\varphi(u)] \mapsto [\lambda x \in A.\,\varphi((z, x))], \\
\Gamma  &\colon \mathcal{C}(\mathcal{L})(C, [A \to B]) \to \mathcal{C}(\mathcal{L})(C \times A, B), \\
        &\qquad [\psi(z)] \mapsto [\psi(\pi_1 u)\,(\pi_2 u)].
\end{aligned}
$$

下面完整验证 $\Lambda$ 与 $\Gamma$ 互为逆映射，读者可清晰看见**每条 $\lambda$-演算公理如何精准驱动 CCC 的唯一性与交换性**：

$$
\begin{aligned}
\Lambda(\Gamma([\psi(z)]))
&= [\lambda x.\,\psi(\pi_1(z, x))\,(\pi_2(z, x))] \\
&= [\lambda x.\,\psi(z)\,x] && \text{（$(\times\text{-}\beta)$）} \\
&= [\psi(z)] && \text{（$(\to\text{-}\eta)$，$x$ 非自由）}; \\
\Gamma(\Lambda([\varphi(u)]))
&= [(\lambda x.\,\varphi((z, x)))[\pi_1 u / z]\,(\pi_2 u)] \\
&= [(\lambda x.\,\varphi((\pi_1 u, x)))\,(\pi_2 u)] \\
&= [\varphi((\pi_1 u, \pi_2 u))] && \text{（$(\to\text{-}\beta)$）} \\
&= [\varphi(u)] && \text{（$(\times\text{-}\eta)$）}.
\end{aligned}
$$

至于 $\mathcal{C}(\mathcal{L}(\mathcal{C})) \simeq \mathcal{C}$，将含单自由变量 $x \colon A$ 的项按结构递归解释为 $\mathcal{C}$ 中态射 $A \to B$（配对译为 $\langle f, g \rangle$，应用译为 $\operatorname{ev} \circ \langle f, a \rangle$，$\lambda$-抽象译为 $\operatorname{curry}$），即可得到良定义的本质满且全忠实的解释函子。 $\blacksquare$

> **注 9.7（箭矢 vs. 项：无变量（Point-free）编程的深层优势）**：
考虑自然数上的多项式函数 $f(x, y) = x^2 + 3xy$。在 $\lambda$-演算中写作 $\lambda x.\,\lambda y.\,x^2 + 3xy$；而在 CCC 的无变量箭矢语言中，它写成一条组合流水线：

$$
\mathbb{N} \times \mathbb{N} \xrightarrow{\;\langle p_1, p_1, p_1, p_2, 3\rangle\;} \mathbb{N}^5 \xrightarrow{\;* \times * \times \mathrm{id}\;} \mathbb{N}^3 \xrightarrow{\;\mathrm{id} \times *\;} \mathbb{N}^2 \xrightarrow{\;+\;} \mathbb{N}.
$$

虽然初看箭矢写法不如带变量公式直观，但它具备两项根本性优势：(1) **避免变量名冲突与捕获问题**——在 $\lambda$-演算中 $\alpha$-等价 $\lambda x.\,\varphi(x) = \lambda y.\,\varphi(y)$ 必须小心附带“$y$ 不自由”的繁琐侧条件，而在 CCC 中它就是恒等式 $\lambda f = \lambda f$；(2) **显式暴露数据流与并行性**——上面态射中的 $* \times *$ 清晰标明 $x \cdot x$ 与 $x \cdot y$ 两次乘法彼此独立，天然可并行执行；变量重复使用则显式体现为对角态射 $\Delta = \langle \mathrm{id}, \mathrm{id} \rangle \colon A \to A \times A$（这正是现代范畴硬件编译与可微编程框架的理论基础）。

## 9.3 Curry–Howard–Lambek 三位一体

一个**形式演绎系统**（deduction system）若以公式（命题）为对象，以“从前提 $A$ 推出结论 $B$ 的有效证明 $p \colon A \to B$”为态射，要求存在平凡证明 $\mathrm{id}_A \colon A \to A$ 且证明可满足结合律地串联拼接（三段论 / 切规则），它就已经构成了一个范畴。

- 引入真命题 $\top$（任何前提都唯一推出 $\top$）与合取 $A \wedge B$（带消除规则 $p_1 \colon A \wedge B \to A,\; p_2 \colon A \wedge B \to B$ 与引入规则 $\langle q_1, q_2 \rangle \colon X \to A \wedge B$），就得到了带有限积的范畴（亦称为**合取演算**）；
- 再引入析取 $A \vee B$ 与假命题 $\bot$（从假命题推出任意命题的爆炸原理 $\mathrm{absurd} \colon \bot \to A$），就得到了有限余积；
- 引入**逻辑蕴涵** $A \Rightarrow B$ 后，CCC 的指数公理直接对应自然演绎中蕴涵的两条核心推理规则：
  
1. 求值态射 $\operatorname{ev} \colon (A \Rightarrow B) \wedge A \to B$ 正是**肯定前件律**（Modus Ponens）：“若 $A \Rightarrow B$ 且 $A$ 成立，则 $B$ 成立”；
2. 柯里化对应 $\frac{f \colon C \wedge A \to B}{\lambda f \colon C \to (A \Rightarrow B)}$ 正是自然演绎的**蕴涵引入规则（演绎定理）**：“若在假设 $C$ 与 $A$ 下可证 $B$，则在假设 $C$ 下可证 $A \Rightarrow B$”。

由此建立起直觉主义命题逻辑、带空类型与和类型的简单类型 $\lambda$-演算与双笛卡尔闭范畴之间的 **Curry–Howard–Lambek 对应**：

| 直觉主义逻辑 | 简单类型 $\lambda$-演算 | 双笛卡尔闭范畴 |
| --- | --- | --- |
| 命题 $A, B$ | 类型 `A`, `B` | 对象 $A, B \in \mathcal{C}$ |
| 证明 $p \colon A \vdash B$ | 项 $t(x \colon A) \colon B$ | 态射 $f \colon A \to B$ |
| 假设 $A \vdash A$ | 恒等 `id` | 恒等态射 $\mathrm{id}_A$ |
| 三段论（切） | 复合 `g . f` | 态射复合 $g \circ f$ |
| 真命题 $\top$ | 单位 `()` / `void` | 终对象 $1$ |
| 假命题 $\bot$ | 空类型 `Void` / `never` | 始对象 $0$ |
| 合取 $A \wedge B$ | 积 `(a, b)` | 二元积 $A \times B$ |
| 析取 $A \vee B$ | 和 `Either a b` | 二元余积 $A + B$ |
| 蕴涵 $A \Rightarrow B$ | 函数 `a -> b` | 指数 $B^A = [A \to B]$ |
| 否定 $\neg A \coloneqq A \Rightarrow \bot$ | `a -> Void` | 指数对象 $0^A$ |
| 肯定前件律 | 应用 `eval (f, x)` | $\operatorname{ev} \colon B^A \times A \to B$ |
| 演绎定理 | $\lambda$-抽象 / `curry` | 伴随转置 $\lambda f$ |
| 爆炸原理 $\bot \Rightarrow A$ | `absurd :: Void -> a` | 唯一态射 $!_A \colon 0 \to A$ |
| 证明正规化 | $\beta$-归约求值 | 交换图等式化简 |

> **注 9.8（为何是*直觉主义*逻辑，而非经典布尔逻辑？）**：在一般双笛卡尔闭范畴中，我们永远可以构造态射 $A \to \neg\neg A = 0^{(0^A)}$（即 $\lambda a.\,\lambda k.\,k\,a$），却**一般无法构造反向态射 $\neg\neg A \to A$ 或排中律 $1 \to A + \neg A$**（在非布尔的 Heyting 代数如实直线开集格 $\mathcal{O}(\mathbb{R})$ 中，$\neg\neg U = \operatorname{int}(\overline{U}) \ne U$，排中律 $U \cup \neg U = \mathbb{R}$ 亦不成立）。进一步地，Joyal 定理指出：如果在一个双笛卡尔闭范畴中要求存在反证法同构 $\neg\neg A \cong A$（或存在关于 $A, B$ 自然的态射族 $(A \Rightarrow B) \to (\neg A \vee B)$），那么任意两对象间至多只有一条态射——整个范畴将**坍缩为布尔预序集**（等价于布尔代数），丧失了区分“同一命题的两个不同证明（同一类型的两个不同程序）”的能力。因此，**构造性（直觉主义）逻辑天然就是计算的逻辑**。

## 9.4 笛卡尔闭范畴中的不动点：Lawvere 定理与指称语义

在无类型 $\lambda$-演算中，Curry 的 $Y$-组合子 $Y \coloneqq \lambda f.\,(\lambda x.\,f(x\,x))\,(\lambda x.\,f(x\,x))$ 为*每个*函数 $f$ 产生不动点 $f(Y f) = Y f$，从而使一般递归成为可能。但在简单类型 $\lambda$-演算或 $\mathbf{Set}$ 中，这显然办不到：例如自然数后继函数 $\mathrm{succ} \colon \mathbb{N} \to \mathbb{N}$ 绝无不动点。为什么“自应用 $x\,x$”能造出 $Y$-组合子，在类型化 CCC 中却无法直接构造？下面的不动点定理在一般带有限积的范畴中给出了简洁的解释：

> [!IMPORTANT] 定理 9.9（Lawvere 不动点定理）
> 设 $\mathcal{C}$ 为具有有限积的范畴（特别地，任意笛卡尔闭范畴），$A, Y \in \mathcal{C}$ 为对象。称态射 $\tilde{g} \colon A \times A \to Y$ 是**点满射**（point-surjective）的，若对任意态射 $h \colon A \to Y$，都存在一个整体元素（点）$a \colon 1 \to A$ 使得对任意点 $x \colon 1 \to A$ 有 $\tilde{g} \circ \langle a, x \rangle = h \circ x$（更强地，在 CCC 中若 $g \colon A \to Y^A$ 满足对每个 $\ulcorner h \urcorner \colon 1 \to Y^A$ 皆存在 $a \colon 1 \to A$ 使 $g \circ a = \ulcorner h \urcorner$，则 $\tilde{g} = \operatorname{ev} \circ (g \times \mathrm{id}_A)$ 自动满足 $\tilde{g} \circ \langle a \circ !_A, \mathrm{id}_A \rangle = h$）。
>
> 若存在这样的点满射 $\tilde{g} \colon A \times A \to Y$，则对象 $Y$ 具有**不动点性质**：对任意自态射 $t \colon Y \to Y$，必存在点 $y \colon 1 \to Y$ 使得
>
> $$
> t \circ y = y.
> $$

**证明.** 任取自态射 $t \colon Y \to Y$。考虑对角态射 $\Delta_A \coloneqq \langle \mathrm{id}_A, \mathrm{id}_A \rangle \colon A \to A \times A$，构造复合态射

$$
h \coloneqq \Bigl(A \xrightarrow{\;\Delta_A\;} A \times A \xrightarrow{\;\tilde{g}\;} Y \xrightarrow{\;t\;} Y\Bigr).
$$

由点满射性取见证 $h$ 的点 $a \colon 1 \to A$，在定义中令 $x=a$ 即得

$$
\tilde{g} \circ \langle a, a \rangle = h \circ a.
$$

现在定义点 $y \coloneqq \tilde{g} \circ \langle a, a \rangle \colon 1 \to Y$。直接计算 $t \circ y$：

$$
t \circ y = t \circ \tilde{g} \circ \langle a, a \rangle = t \circ \tilde{g} \circ \Delta_A \circ a = h \circ a = \tilde{g} \circ \langle a, a \rangle = y.
$$

故 $y \colon 1 \to Y$ 正是 $t$ 的不动点。 $\blacksquare$

由定理 9.9 的**逆否命题**（若 $Y$ 上存在无不动点的自态射 $t \colon Y \to Y$，则不存在点满射 $A \to Y^A$）与**正向命题**，立得：

1. **Cantor 定理**：在 $\mathbf{Set}$ 中取 $Y = \mathbf{2} = \{0,1\}$ 与布尔否定 $t = \neg$（无不动点），故对任何集合 $A$ 均不存在满射 $A \twoheadrightarrow \mathbf{2}^A \cong \mathcal{P}(A)$。
2. **Russell 悖论与 Tarski 不可定义性 / Gödel 对角引理**：在形式逻辑中，若公式编码集 $A$ 允许通过“满足关系”$\tilde{g} \colon A \times A \to \Omega$ 表达自身全体谓词，那么逻辑否定 $\neg \colon \Omega \to \Omega$ 必有不动点 $P \leftrightarrow \neg P$（Russell 悖论或说谎者句）。Gödel 的对角论证则在公式编码上进行。设 $d(n)$ 是把编号为 $n$ 的一元公式作用于数码 $\bar n$ 所得句子的编码。在能表示这一代入运算的算术中，令 $\varphi(x)$ 表示 $\neg\mathrm{Prov}(d(x))$，取 $m=\ulcorner\varphi\urcorner$，则 $G=\varphi(\bar m)$ 的编码恰为 $d(m)$，从而可证 $G \leftrightarrow \neg \mathrm{Prov}(\ulcorner G \urcorner)$。
3. **停机问题不可判定性**：若有总能停机的程序 $H(p,x)$ 判断程序 $p$ 在输入 $x$ 上是否停机，就可构造程序 $D(x)$，当 $H(x,x)$ 答“是”时永远循环，答“否”时立即停机。令 $d$ 为 $D$ 的编码，则 $D(d)$ 停机当且仅当它不停机。
4. **正向解读——Scott 域与 $Y$-组合子**：若一个 CCC 中存在非平凡的**自反对象**（reflexive object） $D$（满足 $D^D$ 是 $D$ 的收缩，即存在分裂满态射 $g \colon D \twoheadrightarrow D^D$，伴随截面 $s \colon D^D \to D$ 使 $g \circ s = \mathrm{id}_{D^D}$，从而自动为点满射），那么 Lawvere 定理正向给出：**每个自态射 $t \colon D \to D$ 都有不动点**。把证明中的步骤翻译回 $\lambda$-演算：$h = \lambda x.\, t(\tilde{g}(x, x))$，$a = s \circ \ulcorner h \urcorner$，不动点 $y = \tilde{g}(a, a) = h(a) = (\lambda x.\, t(x\,x))\,(\lambda x.\, t(x\,x))$——**这个点 $y$ 正是 Curry 的 $Y$-组合子作用于 $t$ 的结果。**

那么，既然简单类型 $\lambda$-演算没有一般的自应用规则，真实的类型化函数式编程语言又该如何在 CCC 框架下获得合法的递归语义？Scott 域理论对此给出了经典解答——**只对 $\omega$-完备偏序（$\omega$-CPO）对象上的 $\omega$-连续算子取最小不动点**：

> [!IMPORTANT] 命题 9.10（CCC 中 $\omega$-CPO 对象的 Kleene 最小不动点定理）
> 在笛卡尔闭范畴 $\mathcal{C}$ 中，称对象 $D$ 为**严格 $\omega$-CPO 对象**，如果每个 $\operatorname{Hom}_{\mathcal{C}}(A, D)$ 都带有被预复合保持的偏序，其中任意可数递增链都有上确界，且存在最小整体元素 $\bot \colon 1 \to D$（对任意 $f \colon A \to D$ 有 $\bot \circ !_A \le f$）。若自态射 $f \colon D \to D$ 是 $\omega$-连续的（保持可数递增链的上确界），则存在最小不动点 $\operatorname{fix}(f) \colon 1 \to D$ 满足 $f \circ \operatorname{fix}(f) = \operatorname{fix}(f)$。

**证明.** 因 $\bot \colon 1 \to D$ 是最小元，必有 $\bot \le f \circ \bot$。由 $f$ 保序（任何 $\omega$-连续态射自动保序），归纳得递增链

$$
\bot \le f(\bot) \le f^2(\bot) \le \cdots \le f^n(\bot) \le f^{n+1}(\bot) \le \cdots
$$

在 $\operatorname{Hom}_{\mathcal{C}}(1, D)$ 中取其上确界 $\operatorname{fix}(f) \coloneqq \bigsqcup_{n \ge 0} f^n(\bot)$。由 $f$ 的 $\omega$-连续性：

$$
f \circ \operatorname{fix}(f) = f\!\left(\bigsqcup_{n \ge 0} f^n(\bot)\right) = \bigsqcup_{n \ge 0} f^{n+1}(\bot) = \operatorname{fix}(f)
$$

（因首项 $\bot \le f(\bot)$ 不影响上确界）。若另有不动点 $d \colon 1 \to D$（$f \circ d = d$），从 $\bot \le d$ 起归纳得对一切 $n$ 有 $f^n(\bot) \le f^n(d) = d$，故 $\operatorname{fix}(f) = \bigsqcup_n f^n(\bot) \le d$，确为最小不动点。 $\blacksquare$

在实际程序语义中，给任意基础数据类型 $D$ 添上代表“不终止/发散”的底元素 $\bot$ 形成平坦 CPO $D_\bot = D + \{\bot\}$；在 $\omega$-CPO 与连续映射构成的 CCC 中，函数对象 $[A \to D_\bot]$ 自动继承逐点 $\omega$-CPO 结构（偏序恰为偏函数定义域的延拓），于是像阶乘、循环等递归方程 $f = H(f)$ 便作为 $[A \to D_\bot]$ 上 $\omega$-连续泛函 $H$ 的最小不动点 $\operatorname{fix}(H)$ 获得了完全严谨的数学意义。

——

#### Curry–Howard 证明、指数律见证与不动点组合子

在 Haskell 与 TypeScript 中，定理 9.4 的代数指数律与直觉主义逻辑重言式均可直接实现为程序见证，而 Lawvere 证明则对应严格求值下的不动点 $Z$-组合子：

```haskell
{-# LANGUAGE EmptyCase #-}
import Data.Void (Void, absurd)

-- 1. Curry-Howard 对应: 肯定前件 (Modus Ponens) 与演绎定理 (Curry)
modusPonens :: ((a -> b), a) -> b
modusPonens (f, x) = f x               -- 对应 $\ev \colon B^A \times A \to B$

deduction :: ((c, a) -> b) -> (c -> (a -> b))
deduction f = \c -> \a -> f (c, a)     -- 对应 curry

exFalso :: Void -> a
exFalso = absurd                       -- 对应 $0 \to A$ (爆炸原理)

-- 2. 指数律同构见证: $C^{A+B} \iso C^A \times C^B$ 与 $(B \times C)^A \iso B^A \times C^A$
expSumTo :: (Either a b -> c) -> (a -> c, b -> c)
expSumTo f = (f . Left, f . Right)

expSumFrom :: (a -> c, b -> c) -> (Either a b -> c)
expSumFrom (fa, fb) = either fa fb

expProdTo :: (a -> (b, c)) -> (a -> b, a -> c)
expProdTo f = (fst . f, snd . f)

expProdFrom :: (a -> b, a -> c) -> (a -> (b, c))
expProdFrom (fb, fc) = \a -> (fb a, fc a)

-- 3. 直觉主义逻辑可证命题: $A \to \neg\neg A$ 与 $\neg\neg\neg A \to \neg A$
type Not a = a -> Void

doubleNegIntro :: a -> Not (Not a)
doubleNegIntro a = \notA -> notA a

tripleNegElim :: Not (Not (Not a)) -> Not a
tripleNegElim f = \a -> f (\notA -> notA a)

-- 4. Kleene / Haskell 不动点算子 (依赖域语义中的底元素 bottom)
fix :: (a -> a) -> a
fix f = let x = f x in x
```

在 TypeScript 中，`never` 对应始对象 $0$（$\bot$），`readonly [A, B]` 对应积 $A \times B$，可区分联合对应余积 $A + B$：

```typescript
type Not<A> = (a: A) => never;
type Either<A, B> = { tag: "L"; val: A } | { tag: "R"; val: B };

// 1. 肯定前件律与指数律 $C^{A+B} \iso C^A \times C^B$
const evalMP = <A, B>([f, x]: readonly [(a: A) => B, A]): B => f(x);

const expSumTo = <A, B, C>(
  f: (e: Either<A, B>) => C
): readonly [(a: A) => C, (b: B) => C] => [
  (a) => f({ tag: "L", val: a }),
  (b) => f({ tag: "R", val: b }),
];
const expSumFrom = <A, B, C>(
  [fa, fb]: readonly [(a: A) => C, (b: B) => C]
) => (e: Either<A, B>): C => (e.tag === "L" ? fa(e.val) : fb(e.val));

// 2. 直觉主义双重否定引入与逆否律: $(A \to B) \to (\neg B \to \neg A)$
const doubleNegIntro = <A>(a: A): Not<Not<A>> => (notA) => notA(a);
const contrapositive = <A, B>(f: (a: A) => B) =>
  (notB: Not<B>): Not<A> => (a) => notB(f(a));

// 3. 严格求值语言中的 Z-组合子 (用递归类型编码 Lawvere 定理中的 $D \iso Y^D$，其中 $Y = B^A$)
type Self<A, B> = (self: Self<A, B>) => (x: A) => B;
const Z = <A, B>(f: (rec: (x: A) => B) => (x: A) => B): ((x: A) => B) => {
  const step: Self<A, B> = (self) => f((x) => self(self)(x));
  return step(step);
};
const fact = Z<number, number>((rec) => (n) => (n <= 1 ? 1 : n * rec(n - 1)));
```

——

> [!WARNING] 编程语言的 $\bot$ 漏洞与“内化 Hom”的误判
> 1. **为什么 Haskell 与 TypeScript 不是可靠的定理证明器？**Haskell 的 `fix id :: a` 或 TypeScript 的 `const loop = (): never => loop()` 能够为*任何*类型（包括空类型 `Void`/`never`）提供“居民”，从而在逻辑上对应“证明了假命题 $\bot$”，导致系统不一致。因此，利用 Curry–Howard 对应做证明时，必须区分真正的构造与发散的程序。简单类型 $\lambda$-演算和 System F 的强规范化定理就排除了这种发散。
> 2. **切勿仅凭“能不能给 $\operatorname{Hom}(A,B)$ 赋予同种结构”判断是否 CCC**：在 $\mathbf{Vect}_k$ 中 $\operatorname{Hom}(V,W)$ 明明天然是向量空间，但 $\mathbf{Vect}_k$ *不是* CCC（因为直和不对空余积吸收）；相反，在有向多重图范畴 $\mathbf{Grph}$ 与一般预层范畴 $\widehat{\mathcal{A}}$ 中，指数预层在单个对象上的取值通常不同于 $\operatorname{Hom}(Y,Z)$，而其整体元素仍与 $\operatorname{Hom}(Y,Z)$ 自然一一对应。对有有限积的范畴，检验 CCC 的充要条件是对每个 $A$ 都有伴随 $(- \times A) \dashv (-)^A$。

> [!NOTE] 笛卡尔闭范畴的三重视角
> **形式语法与指称语义视角**从演绎系统的范畴化出发，严格建立内部 Hom 函子、指数律、简单类型 $\lambda$-演算及 Lambek 等价定理，以 $x^2+3xy$ 透视无变量箭矢与带变量项在变量捕获和并行性上的分歧，并以 $\omega$-CPO 最小不动点理论为递归计算奠基；**纯范畴伴随与米田视角**以伴随保始对象简明否定了 $\mathbf{Vect}_k$ 的 CCC 性，并用米田同构链证明全体预层范畴皆为 CCC，为第 11 章的 Topos 理论埋下伏笔；**编程与构造性逻辑视角**则借由查找表类比、代数数据类型指数法则与函数式程序，将“写程序即写构造性证明”的 Curry–Howard–Lambek 对应落到实处。

## 本章习题

1. **9.1** **[基础]**  在任意笛卡尔闭范畴 $\mathcal{C}$ 中证明以下三个基本恒等式：(a) $\lambda(\operatorname{ev}_{A,B}) = \mathrm{id}_{B^A}$；(b) 对任意 $g \colon C' \to C$ 与 $f \colon C \times A \to B$，有 $\lambda(f \circ (g \times \mathrm{id}_A)) = (\lambda f) \circ g$；(c) 指数对象 $B^A$ 的整体元素集 $\mathcal{C}(1, B^A)$ 与外在态射集 $\mathcal{C}(A, B)$ 存在自然双射。
2. **9.2** **[基础]**  详细验证小范畴范畴 $\mathbf{Cat}$ 是笛卡尔闭范畴：对任意双变量函子 $F \colon \mathcal{B} \times \mathcal{C} \to \mathcal{D}$ 与 $\mathcal{B}$ 中态射 $f \colon B \to B'$，验证 $\lambda F(f)_C \coloneqq F(f, \mathrm{id}_C)$ 确实构成从 $F(B, -)$ 到 $F(B', -)$ 的自然变换，并验证 $\operatorname{ev} \circ (\lambda F \times \mathrm{id}_{\mathcal{C}}) = F$ 与唯一性。
3. **9.3** **[进阶]**  在简单类型 $\lambda$-演算 $\mathcal{L}$ 构造的语法范畴 $\mathcal{C}(\mathcal{L})$ 中：(a) 证明求值态射 $\operatorname{ev}_{A,B} \colon [A \to B] \times A \to B$ 可取为项 $[(\pi_1 u)\,(\pi_2 u)]$（$u \colon [A \to B] \times A$）；(b) 严格写出 $\operatorname{ev} \circ (\Lambda([\varphi(u)]) \times \mathrm{id}_A) = [\varphi(u)]$ 的推导步骤，并标明每一步使用的定义 9.5 公理。
4. **9.4** **[进阶]**  设 $(H, \le)$ 为 Heyting 代数（即有有限交、有限并的偏序 CCC），定义伪补（否定）$\neg a \coloneqq (a \Rightarrow 0)$。利用伴随 $(-\wedge a) \dashv (a \Rightarrow -)$ 证明对任意 $a, b \in H$ 均有：(a) $a \le \neg\neg a$；(b) $\neg\neg\neg a = \neg a$；(c) $\neg(a \vee b) = \neg a \wedge \neg b$。并取实数集 $\mathbb{R}$ 的开集格 $\mathcal{O}(\mathbb{R})$（其中 $U \Rightarrow V = \operatorname{int}((\mathbb{R} \setminus U) \cup V)$）举例验证 $\neg\neg U \ne U$ 且 $U \cup \neg U \ne \mathbb{R}$。
5. **9.5** **[挑战]**  (a) 利用 Lawvere 不动点定理（定理 9.9）证明：若非平凡 CCC $\mathcal{C}$ 中存在两个不同整体元素 $t, f \colon 1 \to \mathbf{2}$ 及满足 $\neg \circ t = f,\; \neg \circ f = t$ 的无不动点自态射 $\neg \colon \mathbf{2} \to \mathbf{2}$，则对任意对象 $A \in \mathcal{C}$ 不存在点满射 $A \to \mathbf{2}^A$；(b) 证明在带有自然数对象 $(N, 0 \colon 1 \to N, s \colon N \to N)$ 的 CCC 中，利用柯里化可自动把无参数原始递归提升为带参数 $B$ 的原始递归（即对任意 $f_0 \colon B \to A$ 与 $t \colon A \to A$ 存在唯一 $f \colon B \times N \to A$ 满足 $f(b, 0) = f_0(b)$ 且 $f(b, s(n)) = t(f(b, n))$）。
6. **9.6** **[编程]**  使用 Haskell 或 TypeScript 完成以下 Curry–Howard 构造性证明与指数律验证：(a) 写出互逆函数对见证 $C^{A \times B} \cong (C^B)^A$、$A^1 \cong A$ 与 $A^0 \cong 1$；(b) 令 $\neg A \coloneqq (A \to \bot)$，用不含任何递归或异常的纯函数证明以下三条直觉主义重言式（含首条双向等价共四个函数）：$\neg(A \vee B) \leftrightarrow (\neg A \wedge \neg B)$、$(\neg A \vee \neg B) \to \neg(A \wedge B)$、$\neg\neg(A \vee \neg A)$（双重否定下的排中律），并解释为何最后一个命题在直觉主义逻辑中是可证的。
