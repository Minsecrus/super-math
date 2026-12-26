# 第 2 章 命题逻辑、自然演绎、矢列演算与切消定理

> [!TIP] 从语义真值表到结构化证明变换
> 第 1 章从宏观上贯通了一阶逻辑的完备性、切消与不完备性。本章下潜至证明演算的微观引擎，考察三条彼此交织的轴线：(1) **命题推理与归结**——用 Tseitin 变换、Tychonoff 紧致性与归结规则将语义可满足性转化为机械化子句消去；(2) **自然演绎与正规化**——引入/消去规则的和谐性使证明消除绕路“峰顶”，并精确对应简单类型 $\lambda$-演算的 $\beta$-归约；(3) **矢列演算与切消**——通过 Mix 双重归纳完全消除中间引理 Cut，换取子公式性质、语法一致性与 Herbrand 析取定理，同时揭示消切所付出的超指数证明长度代价。

## 2.1 命题演算、紧致性与归结完备性

### 2.1.1 功能完备基、Post 格预览与 Tseitin 等可满足变换

设命题变元集为 $\mathrm{Prop}=\{p_0,p_1,\dots\}$，真值取自 $\{0,1\}$。称联结词集合 $\mathcal{B}$ 为**功能完备的**（functionally complete），若任意布尔函数 $f:\{0,1\}^n\to\{0,1\}$ 均可由 $\mathcal{B}$ 中联结词复合表达。由析取范式（DNF）可知 $\{\neg,\land,\lor\}$ 功能完备，进而 $\{\neg,\land\}$、$\{\neg,\lor\}$ 与单联结词 $\{\uparrow\}$（NAND）均功能完备。

> [!IMPORTANT] 定理 2.1（Post 功能完备判准（五大封闭类））
> 布尔克隆（对复合封闭且含全部投影的函数类）构成著名的可数无限 **Post 格**。联结词集 $\mathcal{B}$ 功能完备，当且仅当 $\mathcal{B}$ 不完全落入以下五个极大真封闭类中的任何一个：
>
> 1. **保假类 $T_0$**：$f(0,\dots,0)=0$；
> 2. **保真类 $T_1$**：$f(1,\dots,1)=1$；
> 3. **自对偶类 $S$**：$f(\neg x_1,\dots,\neg x_n)=\neg f(x_1,\dots,x_n)$；
> 4. **单调类 $M$**：$\vec{x}\le\vec{y}\implies f(\vec{x})\le f(\vec{y})$（按分量序）；
> 5. **仿射（线性）类 $L$**：$f(x_1,\dots,x_n)=c_0\oplus c_1 x_1\oplus\dots\oplus c_n x_n\pmod{2}$。

**证明要点.** 必要性显然：每个极真封闭类对复合封闭且不含全部布尔函数（如 $\neg\notin M$、$\land\notin L$、$0\notin T_1$、$1\notin T_0$、$\land\notin S$）。充分性：设 $\mathcal{B}$ 分别包含不在 $T_0,T_1,S,M,L$ 中的函数 $f_0,f_1,f_S,f_M,f_L$。先将所有变元合并为单变元 $x$ 得一元函数：$f_0(x,\dots,x)$ 在 $0$ 取 $1$，要么恒为 $1$ 要么为 $\neg x$；同理 $f_1(x,\dots,x)$ 要么恒为 $0$ 要么为 $\neg x$。若二者都是常数，则已有 $0,1$，取破坏单调性的 $f_M$，沿某一条仅翻转单个变元的边将其他变元代入常数 $0/1$ 即合成 $\neg x$；若已得 $\neg x$，则取 $\vec{a}$ 使 $f_S(\vec{a})=f_S(\neg\vec{a})$，按 $a_i=0$ 或 $1$ 把第 $i$ 个变元代为 $x$ 或 $\neg x$，便得一个常数，再取否定即得另一个。至此 $0,1,\neg$ 均已齐备。最后在破坏仿射性的函数 $f_L$ 上，利用已有常数 $0,1$ 与否定 $\neg$ 固定无关变元，可提取出某对变元的二元非线性函数，经极性翻转即合成合取 $\land$；由 $\{\neg,\land\}$ 功能完备性知 $\mathcal{B}$ 功能完备。 $\blacksquare$

在自动推理中，将任意布尔公式经分配律强行展开为等价的合取范式（CNF）可能引发指数级体积膨胀。工程上普遍采用 **Tseitin 变换**：为每个复合子公式 $g$ 引入新命题变元 $z_g$，写出等价定义 $z_g \leftrightarrow g$ 的局部子句，并与顶层变元 $z_\varphi$ 合取。例如对与门 $z \leftrightarrow (x \land y)$，只需 $3$ 条长度至多为 $3$ 的子句：

$$
(\neg z \lor x) \;\land\; (\neg z \lor y) \;\land\; (\neg x \lor \neg y \lor z).
$$

对或门、否定门同理，每个语法节点仅新增 $O(1)$ 条子句。所得公式 $\varphi_{\mathrm{Ts}}$ 与原公式 $\varphi$ 虽然未必逻辑等价（因多了辅助变元），但严格**等可满足**（equisatisfiable）：原赋值按门定义唯一延拓为 $\varphi_{\mathrm{Ts}}$ 的模型，反之 $\varphi_{\mathrm{Ts}}$ 的模型限制回原变元必满足 $\varphi$，且规模保持线性 $O(|\varphi|)$。

### 2.1.2 命题紧致性、Craig 插值与 Beth 可定义性

对任意命题变元集合 $V$（可不可数），赋予 $\{0,1\}$ 离散拓扑，则全部赋值构成紧致 Hausdorff 乘积空间 $\{0,1\}^V$（Tychonoff 定理，卷三第 2 章）。每个公式 $\varphi$ 仅含有限个变元，其模型集 $U_\varphi=\{v\in\{0,1\}^V : v(\varphi)=1\}$ 既是开集又是闭集（闭开柱集）。句子集 $\Gamma$ 的每个有限子集均可满足，等价于闭集族 $\{U_\varphi\}_{\varphi\in\Gamma}$ 具备有限交性质；由空间紧致性立即推出 $\bigcap_{\varphi\in\Gamma} U_\varphi \neq \emptyset$，这就是**命题紧致性定理**（无需任何证明系统即可得到）。

> [!IMPORTANT] 定理 2.2（命题 Craig 插值与 Beth 可定义性）
> 记 $\mathrm{var}(\varphi)$ 为公式 $\varphi$ 出现的命题变元集。
>
> 1. **Craig 插值**：若 $\models A \to B$，则存在公式 $I$ 使 $\mathrm{var}(I) \subseteq \mathrm{var}(A) \cap \mathrm{var}(B)$，且 $\models A \to I$ 与 $\models I \to B$（允许使用常数 $\top,\bot$）。
> 2. **Beth 可定义性**：设理论 $\Gamma(P,\vec{q})$ 仅使用变元 $P$ 与 $\vec{q}$。若 $P$ 在 $\Gamma$ 中*隐式可定义*（即 $\Gamma(P,\vec{q}),\Gamma(P',\vec{q}) \models P \leftrightarrow P'$），则 $P$ 在 $\Gamma$ 中*显式可定义*（存在仅含 $\vec{q}$ 的公式 $\delta(\vec{q})$ 使 $\Gamma(P,\vec{q}) \models P \leftrightarrow \delta(\vec{q})$）。

**证明.** (1) 记 $\mathrm{var}(A)\setminus\mathrm{var}(B)=\{p_1,\dots,p_k\}$。对命题公式定义布尔存在量化消元 $\exists p\,\alpha \coloneqq \alpha[p\mapsto\top] \lor \alpha[p\mapsto\bot]$，令 $I \coloneqq \exists p_1\cdots\exists p_k\,A$。显然 $\mathrm{var}(I)\subseteq\mathrm{var}(A)\cap\mathrm{var}(B)$。任取赋值 $v$：若 $v\models A$，在相应分支取 $p_i=v(p_i)$ 得 $v\models I$，故 $\models A\to I$；反之若 $v\models I$，存在对 $p_1,\dots,p_k$ 的重新取值使修订赋值 $v'$ 满足 $v'\models A$，因 $\models A\to B$ 得 $v'\models B$，又各 $p_i\notin\mathrm{var}(B)$ 故 $v\models B$，从而 $\models I\to B$。

  (2) 由紧致性，存在 $\Gamma$ 的有限合取 $C(P,\vec{q})$ 使 $\models \bigl(C(P,\vec{q})\land P\bigr) \to \bigl(C(P',\vec{q})\to P'\bigr)$。对 (1) 应用插值公式，由于两端的公共变元仅包含 $\vec{q}$，必存在 $\delta(\vec{q})$ 满足 $\models (C(P,\vec{q})\land P)\to\delta(\vec{q})$ 且 $\models \delta(\vec{q})\to (C(P',\vec{q})\to P')$。将第二式中的 $P'$ 换回 $P$ 即得 $C(P,\vec{q})\models P\leftrightarrow\delta(\vec{q})$，故 $\Gamma\models P\leftrightarrow\delta(\vec{q})$。 $\blacksquare$

### 2.1.3 Hilbert 演绎定理与命题归结完备性

在经典 Hilbert 命题演算（公理模式 $\mathrm{K}:A\to(B\to A)$、$\mathrm{S}:(A\to(B\to C))\to((A\to B)\to(A\to C))$、$\mathrm{C}:(\neg B\to\neg A)\to(A\to B)$ 与分离规则 `MP`）中，**演绎定理**指出：$\Gamma\cup\{A\}\vdash B \iff \Gamma\vdash A\to B$（正向对证明长度归纳：若 $B=A$，用标准 $5$ 行证明导出 $A\to A$；若 $B\in\Gamma$ 或为公理，由 $\mathrm{K}$ 与 `MP` 得 $A\to B$；若由 $D, D\to B$ 经 `MP` 得到，由归纳假设与公理 $\mathrm{S}$ 合并出 $A\to B$）。

面向自动证明的 **Robinson 命题归结**（resolution）仅操作 CNF 子句集 $S$（子句视为文字集合，空子句记作 $\square$）。唯一推演规则是：从含正文字 $p$ 的子句 $C_1\lor p$ 与含负文字 $\neg p$ 的子句 $C_2\lor\neg p$ 推出**归结式**（resolvent）$C_1\lor C_2$。

> [!IMPORTANT] 定理 2.3（命题归结的可靠性与反驳完备性）
> 有限 CNF 子句集 $S$ 不可满足，当且仅当存在从 $S$ 出发仅用归结规则导出空子句 $\square$ 的有限归结推导。

**证明.** **可靠性**：若赋值 $v$ 满足 $C_1\lor p$ 与 $C_2\lor\neg p$，当 $v(p)=0$ 时必满足 $C_1$，当 $v(p)=1$ 时必满足 $C_2$，故 $v$ 必满足 $C_1\lor C_2$。若推出空子句 $\square$（恒假），则 $S$ 不可满足。

  **反驳完备性**（对 $S$ 中出现的变元数 $n=|\mathrm{var}(S)|$ 归纳）：当 $n=0$ 时，不可满足仅可能因为 $\square\in S$，显然可导。设对 $<n$ 个变元成立，且 $n\ge 1$。任选一变元 $p\in\mathrm{var}(S)$，将 $S$ 拆分为三组：含 $p$（不含 $\neg p$）的子句集 $S_+$、含 $\neg p$（不含 $p$）的子句集 $S_-$，以及既不含 $p$ 也不含 $\neg p$ 的子句集 $S_0$（同时含 $p$ 与 $\neg p$ 的重言子句可先丢弃）。定义消去 $p$ 后的新子句集：

$$
S' \coloneqq S_0 \;\cup\; \bigl\{C_1 \lor C_2 \;\big|\; (C_1\lor p)\in S_+,\; (C_2\lor\neg p)\in S_-\bigr\}.
$$

  （注意：归结式全部由 $S$ 经一步归结直接得出。）断言 $S'$ 不可满足：反设存在仅定义在 $\mathrm{var}(S)\setminus\{p\}$ 上的赋值 $v$ 满足 $S'$。若 $v$ 满足全部 $\{C_1 : (C_1\lor p)\in S_+\}$，则令 $v(p)=0$ 可同时满足 $S_+,S_-,S_0$，即满足 $S$，矛盾；否则存在 $(C_1^*\lor p)\in S_+$ 使 $v\not\models C_1^*$。由 $S'$ 构造，对一切 $(C_2\lor\neg p)\in S_-$ 均有 $v\models C_1^*\lor C_2$，迫使 $v\models C_2$，故令 $v(p)=1$ 即可满足全部 $S_+,S_-,S_0$，再矛盾。于是 $S'$ 不可满足且仅含至多 $n-1$ 个变元，由归纳假设可从 $S'$ 归结导出 $\square$；前置一步产生 $S'\setminus S_0$ 的归结步骤即得从 $S$ 到 $\square$ 的完整归结反驳。 $\blacksquare$

## 2.2 自然演绎与 Prawitz 正规化

### 2.2.1 引入/消去规则和谐性、局部约简与交换约简

Gentzen 的**自然演绎**（natural deduction）以假设管理为核心，为每个逻辑联结词配备一对**引入规则**（$\mathrm{I}$）与**消去规则**（$\mathrm{E}$）：

$$
\frac{\Gamma\vdash A \quad \Gamma\vdash B}{\Gamma\vdash A\land B}\;(\land\mathrm{I}),\qquad
  \frac{\Gamma\vdash A\land B}{\Gamma\vdash A}\;(\land\mathrm{E}_1),\qquad
  \frac{\Gamma\vdash A\land B}{\Gamma\vdash B}\;(\land\mathrm{E}_2),
$$

$$
\frac{\Gamma, A\vdash B}{\Gamma\vdash A\to B}\;(\to\mathrm{I}),\qquad
  \frac{\Gamma\vdash A\to B \quad \Gamma\vdash A}{\Gamma\vdash B}\;(\to\mathrm{E}),
$$

$$
\frac{\Gamma\vdash A}{\Gamma\vdash A\lor B}\;(\lor\mathrm{I}_1),\qquad
  \frac{\Gamma\vdash A\lor B \quad \Gamma, A\vdash C \quad \Gamma, B\vdash C}{\Gamma\vdash C}\;(\lor\mathrm{E}).
$$

引入与消去规则之间的**和谐性**（harmony）体现在：刚由引入规则制造出的公式立刻被对应消去规则拆解时（称为**局部峰**, detour），不会凭空获得额外信息，而是可直接绕开这一步——这就是**局部约简**（local reduction）：

$$
\begin{aligned}
(\land\mathrm{I})+(\land\mathrm{E}_1) &\;\rightsquigarrow\; \text{直接保留左子推导 }\pi_1 : \Gamma\vdash A, \\
  (\to\mathrm{I})+(\to\mathrm{E}) &\;\rightsquigarrow\; \text{将推导 }\pi_2 : \Gamma\vdash A\text{ 代入 }\pi_1 : \Gamma,A\vdash B\text{ 中被消解的假设位置}, \\
  (\lor\mathrm{I}_1)+(\lor\mathrm{E}) &\;\rightsquigarrow\; \text{将 }\pi_1 : \Gamma\vdash A\text{ 代入左分支 }\pi_2 : \Gamma,A\vdash C.
\end{aligned}
$$

此外，当 $(\lor\mathrm{E})$（或 $(\bot\mathrm{E})$）产出的公式 $C$ 紧接着成为另一个消去规则的主前提时，局部峰被遮挡在分支内部，须执行**交换约简**（permutative conversion）：把后续消去规则压入 $(\lor\mathrm{E})$ 的两个子分支，使隐蔽的局部峰暴露并消除。

不含任何局部峰与被阻塞峰的推导称为**正规推导**（normal derivation）。Prawitz 证明，直觉主义自然演绎（不含经典反证规则，或仅在原子公式上加经典规则）中的每个推导都满足**正规化**与**强正规化**（任意约简序列均在有限步后终止）。直觉主义片段的强正规化证明直接采用 Tait/Girard **可归约性谓词**（reducibility predicates）：按公式结构递归定义“可归约推导”集合（如 $A\to B$ 的推导可归约当且仅当将其作用在任意 $A$ 的可归约推导上均得 $B$ 的可归约推导），先证每个可归约推导必强正规化，再对推导结构归纳证代入任意可归约子推导后整篇推导仍可归约。

正规推导满足与无切矢列演算平行的**子公式性质**：主干分支从前提经一串消去规则直下至最小公式，再经一串引入规则直上至结论（“沙漏”形结构）。由此一行推出直觉主义逻辑的**析取性质**：若 $\vdash_{\mathrm{NJ}} A\lor B$，则正规推导末尾必为 $(\lor\mathrm{I}_1)$ 或 $(\lor\mathrm{I}_2)$，故 $\vdash_{\mathrm{NJ}} A$ 或 $\vdash_{\mathrm{NJ}} B$。

### 2.2.2 Curry–Howard 对应：正规化即 $\beta$-归约

如卷一第 9 章笛卡尔闭范畴（CCC）所示，直觉主义命题自然演绎（含 $\land,\to,\lor,\top,\bot$）与简单类型 $\lambda$-演算之间构成严格的语法与动力学同构：




**表 2.1：Curry–Howard 对应下的规则与归约字典**


| 逻辑概念（直觉主义自然演绎） | 程序语言概念（简单类型 $\lambda$-演算） | 范畴语义（双笛卡尔闭范畴） |
| --- | --- | --- |
| 命题 $A$ / 假设上下文 $\Gamma$ | 类型 $A$ / 变量环境 $\Gamma$ | 对象 $A$ / 有限积 $\prod \Gamma$ |
| 蕴含 $A\to B$、$(\to\mathrm{I})/(\to\mathrm{E})$ | 函数类型、$\lambda x:A.\,t$ 与应用 $t\,u$ | 指数对象 $B^A$、Currying 与求值 $\mathrm{ev}$ |
| 合取 $A\land B$、$(\land\mathrm{I})/(\land\mathrm{E})$ | 积类型 $A\times B$、配对 $\langle t,u\rangle$ 与投影 | 积对象、泛箭头与 $\pi_1,\pi_2$ |
| 析取 $A\lor B$、$(\lor\mathrm{I})/(\lor\mathrm{E})$ | 和类型 $A+B$、注入与 `case` 匹配 | 余积对象、余泛箭头与 $\iota_1,\iota_2$ |
| $(\to\mathrm{I})+(\to\mathrm{E})$ 局部约简 | $\beta$-归约 $(\lambda x.\,t)\,u \rightsquigarrow t[x\mapsto u]$ | $\mathrm{ev}\circ(\Lambda f\times\mathrm{id})=f$ |
| $(\to\mathrm{E})+(\to\mathrm{I})$ 膨胀约简 | $\eta$-等价 $\lambda x.\,(t\,x) =_\eta t$ | 伴随单位 $\Lambda(\mathrm{ev}\circ(g\times\mathrm{id}))=g$ |

在证明论中消除逻辑绕路的 Prawitz 正规化，正是程序语言中的求值归约；第 14 章将这一对应推向依值类型论与构造演算（CIC）。

## 2.3 Gentzen 矢列演算 **LK** 与切消定理（Hauptsatz）

自然演绎把证明写作单结论树，不对称且处理经典逻辑时略显笨拙；Gentzen 的经典**矢列演算** $\mathbf{LK}$ 允许左、右两侧同时列举有限公式序列 $\Gamma\Rightarrow\Delta$（语义为 $\bigwedge\Gamma \to \bigvee\Delta$），使全部连接词与量词呈现完全对偶的引入规则。

### 2.3.1 规则体系与结构规则

$\mathbf{LK}$ 包含恒等公理 $A\Rightarrow A$、以下三组**结构规则**：

$$
\frac{\Gamma\Rightarrow\Delta}{A,\Gamma\Rightarrow\Delta}\;(\mathrm{WL}),\quad
  \frac{A,A,\Gamma\Rightarrow\Delta}{A,\Gamma\Rightarrow\Delta}\;(\mathrm{CL}),\quad
  \frac{\Gamma,A,B,\Pi\Rightarrow\Delta}{\Gamma,B,A,\Pi\Rightarrow\Delta}\;(\mathrm{XL})
$$

（及对应的右规则 $\mathrm{WR},\mathrm{CR},\mathrm{XR}$），各联结词左右引入规则（以下列代表性规则，其中 $(\forall\mathrm{R}^*)$ 与 $(\exists\mathrm{L}^*)$ 要求特征变元 $y$ 不在结论中自由出现）：

$$
\begin{gathered}
\frac{\Gamma\Rightarrow\Delta,A}{\neg A,\Gamma\Rightarrow\Delta}\;(\neg\mathrm{L}),\qquad
  \frac{A,\Gamma\Rightarrow\Delta}{\Gamma\Rightarrow\Delta,\neg A}\;(\neg\mathrm{R}), \\
  \frac{\Gamma\Rightarrow\Delta,A \quad B,\Pi\Rightarrow\Lambda}{A\to B,\Gamma,\Pi\Rightarrow\Delta,\Lambda}\;(\to\mathrm{L}),\qquad
  \frac{A,\Gamma\Rightarrow\Delta,B}{\Gamma\Rightarrow\Delta,A\to B}\;(\to\mathrm{R}), \\
  \frac{A(t),\Gamma\Rightarrow\Delta}{\forall x\,A(x),\Gamma\Rightarrow\Delta}\;(\forall\mathrm{L}),\qquad
  \frac{\Gamma\Rightarrow\Delta,A(y)}{\Gamma\Rightarrow\Delta,\forall x\,A(x)}\;(\forall\mathrm{R}^*),
\end{gathered}
$$

以及拼接引理 $A$ 的**切规则**（Cut）：

$$
\frac{\Gamma\Rightarrow\Delta, A \qquad A,\Pi\Rightarrow\Lambda}{\Gamma,\Pi\Rightarrow\Delta,\Lambda}\;(\mathrm{Cut}).
$$

### 2.3.2 Mix 规则与 Gentzen 切消定理完整证明

直接对切公式做归纳会卡在收缩规则 $(\mathrm{CR})/(\mathrm{CL})$ 上：若把切向上推越收缩规则，会出现两个并联的同度切，推导高度增加。Gentzen 的关键技巧是将 Cut 推广为一次清除左右两端*全部* $A$ 副本的 **混合规则**（Mix）：

$$
\frac{\Gamma\Rightarrow\Delta \qquad \Pi\Rightarrow\Lambda}{\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda}\;(\mathrm{Mix}),
$$

其中要求 $A\in\Delta$ 且 $A\in\Pi$，$\Delta_A$（resp. $\Pi_A$）表示从 $\Delta$（resp. $\Pi$）中删去*所有*等于 $A$ 的出现。显然 $\mathrm{Cut}$ 是 $\mathrm{Mix}$ 的特例（配合弱化与交换，两者可互推）。

对任一以 $\mathrm{Mix}(A)$ 结尾、且两子推导均无 $\mathrm{Mix}$ 的推导，定义：

- **度**（degree）$d(A)$：$A$ 中逻辑联结词与量词的总个数；
- **左秩**（left rank）$r_L$：从左前提向上追溯（沿所有含 $A$ 于后件的连续矢列）的最长分支节点数；**右秩**（right rank）$r_R$ 同理定义于右前提的前件；总**秩** $r \coloneqq r_L + r_R \ge 2$。

> [!IMPORTANT] 定理 2.4（Gentzen 切消定理（Hauptsatz））
> 每个在 $\mathbf{LK}$ 中可导的矢列 $\Gamma\Rightarrow\Delta$，均存在完全不含 Cut（或 Mix）规则的推导。

**证明.** 只需证明一个核心引理：若一个推导仅在最后一步使用 $\mathrm{Mix}(A)$（两前提推导皆无 Mix），则存在等价的无 Mix 推导。之后按从顶至底的顺序，反复消除最顶端的 Mix，即可消除整个推导中的全部 Mix（从而消除全部 Cut）。

  对序偶 $\bigl(d(A),\, r\bigr)$ 施以**双重字典序归纳**：

1. **基础秩 $r = 2$（即 $r_L = r_R = 1$）**：这意味着左前提的 $A$ 要么出自公理/弱化，要么就是最后一步规则的主公式；右前提同理。

- 若左前提是公理 $A\Rightarrow A$，结论为 $A,\Pi_A\Rightarrow\Lambda$（注意 $\Delta=\{A\}$），仅需由右前提 $\Pi\Rightarrow\Lambda$ 经弱化、交换与收缩即可无 Mix 得出。右前提为公理同理。
- 若左前提最后一步是 $(\mathrm{WR})$ 引入 $A$（即前提 $\Gamma\Rightarrow\Delta'$ 且 $\Delta'=\Delta_A$，说明 $A$ 在 $\Delta'$ 中不再出现），直接对 $\Gamma\Rightarrow\Delta'$ 施以 $(\mathrm{WL})/(\mathrm{WR})$ 弱化即得 $\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda$。右前提为 $(\mathrm{WL})$ 同理。
- 若 $A$ 在左右前提中**同时为逻辑主引入公式**，则按主联结词拆解为度数严格更小的 Mix（关键代表分支如下）：

- $A = B\land C$：左前提由 $(\land\mathrm{R})$ 从 $\Gamma\Rightarrow\Delta',B$ 与 $\Gamma\Rightarrow\Delta',C$ 推出；右前提由 $(\land\mathrm{L}_1)$ 从 $B,\Pi'\Rightarrow\Lambda$ 推出。秩为 $2$ 保证 $\Delta',\Pi'$ 中不再含 $A$，故对 $\Gamma\Rightarrow\Delta',B$ 与 $B,\Pi'\Rightarrow\Lambda$ 作一次度为 $d(B)<d(A)$ 的 Mix，再经弱化与交换即得结论。
- $A = \forall x\,B(x)$：左前提由 $(\forall\mathrm{R}^*)$ 从 $\Gamma\Rightarrow\Delta',B(y)$ 推出（特征变元 $y$ 不在结论自由出现）；右前提由 $(\forall\mathrm{L})$ 从 $B(t),\Pi'\Rightarrow\Lambda$ 推出。先将左子推导中的自由特征变元 $y$ 全域代换为项 $t$（先做约束变元重命名避开捕获），得无 Mix 推导 $\Gamma\Rightarrow\Delta',B(t)$（度数 $d(B(t))=d(B)<d(A)$），再与右子推导作一次度为 $d(B)$ 的 Mix 完成消去。

        （$(\to)$ 与 $(\neg)$ 主分支见习题 2.4。）
2. **高秩 $r > 2$（不妨设 $r_L > 1$，则 $A$ 在左前提之上的某个或全部子前提中已出现）**：若 $A\in\Lambda$，则结论可由左前提 $\Gamma\Rightarrow\Delta$ 经弱化、收缩与交换直接得出，故设 $A\notin\Lambda$。对左前提的最后一步规则 $R$ 分类，将 $\mathrm{Mix}(A)$ 向上推越 $R$：

- 若 $R$ 是单前提规则且不以 $A$ 为主公式（例如 $(\land\mathrm{L}),(\mathrm{WL}),(\mathrm{CR}),(\forall\mathrm{R}^*)$ 等，必要时先将 $(\forall\mathrm{R}^*)$ 特征变元重命名使其不在 $\Pi,\Lambda$ 自由出现），先将左前提的子前提与右前提 $\Pi\Rightarrow\Lambda$ 作 $\mathrm{Mix}(A)$（此时左秩至少减 $1$、右秩不变、度不变），再施以规则 $R$ 并做交换/收缩，即得原结论。
- 若 $R$ 是双前提规则（如 $(\land\mathrm{R}),(\to\mathrm{L})$），将含 $A$ 于后件的那个或两个子前提分别与右前提作 $\mathrm{Mix}(A)$（秩严格下降），再重施 $R$ 并用收缩合并重复的 $\Pi_A,\Lambda$。
- 若 $R$ 以 $A$ 为主公式，而 $A$ 在其前提后件中另有副出现，则先如上对含 $A$ 的前提作 $\mathrm{Mix}(A)$ 消去副出现，再施以 $R$ 重新引入单个 $A$；此时左秩为 $1$，与右前提再作一次 $\mathrm{Mix}(A)$ 的总秩 $1+r_R<r$，仍可用归纳假设；若 $R$ 是作用于 $A$ 的弱化或收缩，对其前提作一次 $\mathrm{Mix}(A)$ 即得结论。

  由于 $\bigl(d(A), r\bigr)$ 所在的 ${\mathbb{N}}\times{\mathbb{N}}$ 按字典序良基，递归必终止，得出无 Mix 推导。 $\blacksquare$

### 2.3.3 三大推论与非初等证明膨胀下界

> [!IMPORTANT] 推论 2.5（子公式性质、一致性与 Herbrand 析取定理）
> 1. **子公式性质**：任意无切 $\mathbf{LK}$ 推导中的每一个公式，均为结论矢列中某公式的子公式（项替换意义下）。
> 2. **纯语法一致性**：空矢列 $\Rightarrow$ 在 $\mathbf{LK}$ 中不可导（无切规则结论至少含一公式）。
> 3. **Herbrand 析取定理（前束存在句）**：设 $\psi(\vec{x})$ 为无量词一阶公式。若纯逻辑导出 $\vdash_{\mathbf{LK}} \exists x_1\cdots\exists x_k\,\psi(\vec{x})$，则存在有限个项元组 $\vec{t}^{(1)},\dots,\vec{t}^{(m)}$，使得无量词析取 $\bigvee_{j=1}^m \psi\bigl(\vec{t}^{(j)}\bigr)$ 是命题重言式。

**(3) 证明要点（中矢列定理）.** 对结论仅含前束范式句子的无切 $\mathbf{LK}$ 推导，利用量词规则与命题规则的可交换性将全部量词引入规则统一下移至推导底部，形成一条纯由无量词公式构成的**中矢列**（midsequent）$\Rightarrow \psi(\vec{t}^{(1)}),\dots,\psi(\vec{t}^{(m)})$。中矢列之上完全由命题规则推得，故 $\bigvee_{j=1}^m \psi(\vec{t}^{(j)})$ 必为命题重言式。 $\blacksquare$

虽然切消保持可导定理集合不变，但在证明复杂度上付出极大代价：记 $2_0(n)=n$、$2_{k+1}(n)=2^{2_k(n)}$ 为指数塔函数。Statman 与 Orevkov 构造出一族仅需 $O(n)$ 步带切证明（通过反复复合自应用引理实现压缩）的一阶矢列，其任何无切推导的长度都至少为指数塔 $2_n(c)$ 量级，此即**非初等膨胀**（nonelementary blow-up）；命题片段的膨胀至多为单指数。这一现象在日常数学中对应直观事实：复用中间引理能够指数级缩短论证篇幅。

> [!WARNING] 切消、规则错误与 $(\forall\mathrm{R}^*)$ 特征变元陷阱
> (1) **遗忘特征变元限制导致伪证**：若在 $(\forall\mathrm{R}^*)$ 中允许 $y$ 在左端自由出现，便可从 $A(y)\Rightarrow A(y)$ 错误推出 $A(y)\Rightarrow \forall x\,A(x)$，进而在带切后导出 $A(t)\Rightarrow\forall x\,A(x)$；在切消推越 $(\forall\mathrm{R}^*)$ 时同样必须先对特征变元做 $\alpha$-重命名，避开右前提中所有自由变元。
>   (2) **混淆“无切可导”与“多项式搜索”**：无切推导虽有子公式性质，命题情形的无切搜索仍可能指数爆炸；一阶情形因收缩规则允许同一公式反复实例化不同的项，可证性更是不可判定的。

## 2.4 代码：命题 **LK** 切消重写器与 Lean 4 构造证明

### Python：带归约轨迹统计的命题 **LK** 切消重写器

下方脚本用语法树表示命题 **LK** 推导，省略交换步骤。它演示合取、蕴含和否定的主规则对消及合取规则上的切上移，保留未实现的切，并核对两个例子在消切前后的结论。

```python
from dataclasses import dataclass
from typing import Tuple, Optional

@dataclass(frozen=True)
class Form:
    op: str
    args: Tuple = ()
    def __repr__(self):
        if self.op == "atom": return self.args[0]
        if self.op == "neg": return f"(~{self.args[0]})"
        return f"({self.args[0]}{self.op}{self.args[1]})"

def atom(s): return Form("atom", (s,))
def conj(a, b): return Form("&", (a, b))
def imp(a, b): return Form("->", (a, b))
def neg(a): return Form("neg", (a,))

def deg(f: Form) -> int:
    if f.op == "atom": return 0
    if f.op == "neg": return 1 + deg(f.args[0])
    return 1 + deg(f.args[0]) + deg(f.args[1])

@dataclass
class Proof:
    rule: str
    lhs: Tuple[Form, ...]
    rhs: Tuple[Form, ...]
    subs: Tuple["Proof", ...] = ()
    cut_f: Optional[Form] = None

def height(p: Proof) -> int:
    return 1 if not p.subs else 1 + max(height(s) for s in p.subs)

def size(p: Proof) -> int:
    return 1 + sum(size(s) for s in p.subs)

def has_cut(p: Proof) -> bool:
    return p.rule == "Cut" or any(has_cut(s) for s in p.subs)

def elim_top_cut(left: Proof, right: Proof, A: Form) -> Proof:
    # 基础情形: 左或右是恒等公理
    if left.rule == "Ax":
        return right
    if right.rule == "Ax":
        return left
    # 主规则对消: ( and R) 与 ( and L1) / ( and L2)
    if left.rule == "&R" and right.rule == "&L1" and left.rhs[-1] == A and right.lhs[0] == A:
        return elim_top_cut(left.subs[0], right.subs[0], A.args[0])
    if left.rule == "&R" and right.rule == "&L2" and left.rhs[-1] == A and right.lhs[0] == A:
        return elim_top_cut(left.subs[1], right.subs[0], A.args[1])
    # 主规则对消: (->R) 与 (->L)
    if left.rule == "->R" and right.rule == "->L" and left.rhs[-1] == A and right.lhs[0] == A:
        B, C = A.args
        p_bc = elim_top_cut(right.subs[0], left.subs[0], B)
        return elim_top_cut(p_bc, right.subs[1], C)
    # 主规则对消: (negR) 与 (negL)
    if left.rule == "negR" and right.rule == "negL" and left.rhs[-1] == A and right.lhs[0] == A:
        return elim_top_cut(right.subs[0], left.subs[0], A.args[0])
    # 高秩情形: 将 Cut 沿左前提或右前提上移
    if left.rule in ("&L1", "&L2"):
        new_sub = elim_top_cut(left.subs[0], right, A)
        return Proof(left.rule, left.lhs + right.lhs[1:], new_sub.rhs, (new_sub,))
    if right.rule == "&R":
        s0 = elim_top_cut(left, right.subs[0], A)
        s1 = elim_top_cut(left, right.subs[1], A)
        return Proof("&R", left.lhs + right.lhs[1:],
                     left.rhs[:-1] + right.rhs, (s0, s1))
    # 其余情形保留占位 (完整 LK 含全部交换与弱化)
    return Proof("Cut", left.lhs + right.lhs[1:], left.rhs[:-1] + right.rhs, (left, right), A)

def cut_elim(p: Proof) -> Proof:
    subs = tuple(cut_elim(s) for s in p.subs)
    if p.rule == "Cut":
        return elim_top_cut(subs[0], subs[1], p.cut_f)
    return Proof(p.rule, p.lhs, p.rhs, subs, p.cut_f)

A, B, C = atom("A"), atom("B"), atom("C")
# 示范复合切: Cut on (A and B) with and-R and and-L1
axA = Proof("Ax", (A,), (A,))
axB = Proof("Ax", (B,), (B,))
weakA = Proof("WL", (A, B), (A,), (axA,))
weakB = Proof("WL", (A, B), (B,), (axB,))
left_and = Proof("&R", (A, B), (conj(A, B),), (weakA, weakB))
right_and = Proof("&L1", (conj(A, B),), (A,), (axA,))
proof_and = Proof("Cut", (A, B), (A,), (left_and, right_and), conj(A, B))

cf_and = cut_elim(proof_and)
print(f"Before: size={size(proof_and)}, height={height(proof_and)}, has_cut={has_cut(proof_and)}")
print(f"After : size={size(cf_and)}, height={height(cf_and)}, has_cut={has_cut(cf_and)}")
print(f"Result sequent: {cf_and.lhs} => {cf_and.rhs}")

# 嵌套切: Cut on ((A  and  B) -> (A  and  B))
id_ab = Proof("->R", (), (imp(conj(A, B), conj(A, B)),), (Proof("&R", (conj(A, B),), (conj(A, B),), (Proof("&L1", (conj(A, B),), (A,), (axA,)), Proof("&L2", (conj(A, B),), (B,), (axB,)))),))
elim_ab = Proof("->L", (imp(conj(A, B), conj(A, B)), A, B), (A,), (left_and, right_and))
nested = Proof("Cut", (A, B), (A,), (id_ab, elim_ab), imp(conj(A, B), conj(A, B)))
cf_nested = cut_elim(nested)
for p, q in [(proof_and, cf_and), (nested, cf_nested)]:
    assert (p.lhs, p.rhs) == (q.lhs, q.rhs) and not has_cut(q)
print(f"Nested before: size={size(nested)}, height={height(nested)}, has_cut={has_cut(nested)}")
print(f"Nested after : size={size(cf_nested)}, height={height(cf_nested)}, has_cut={has_cut(cf_nested)}")
```

  两棵树先用左弱化把 $A\Rightarrow A$ 与 $B\Rightarrow B$ 的前件统一为 $A,B$，再用 $(\land\mathrm{R})$ 合并。第一棵树有 $8$ 个节点、高度为 $4$，嵌套切的第二棵树有 $15$ 个节点、高度为 $5$。消切后两者都只需由 $A\Rightarrow A$ 作一次左弱化得到 $A,B\Rightarrow A$，节点数和高度均为 $2$。

### Lean 4：无 `Classical` 公理的构造性命题自然演绎证明

以下 Lean 4 代码完全停留在构造性直觉主义片段内，不调用任何经典排中律或 `Classical` 公理；`#print axioms` 可验证每条定理的公理依赖集合均为空。

```lean
-- Constructive propositional natural deduction in Lean 4 (zero axioms)
section ConstructiveND

variable {P Q R : Prop}

-- Implication K and S combinators (Hilbert basis)
theorem hilbert_K : P -> Q -> P :=
  fun hp _ => hp

theorem hilbert_S : (P -> Q -> R) -> (P -> Q) -> P -> R :=
  fun hpqr hpq hp => hpqr hp (hpq hp)

-- Conjunction commutativity (product swap)
theorem and_comm_nd : P /\ Q -> Q /\ P :=
  fun h => And.intro h.right h.left

-- Disjunction distributivity over conjunction
theorem or_and_distrib_nd : P \/ (Q /\ R) -> (P \/ Q) /\ (P \/ R) :=
  fun h => match h with
    | Or.inl hp => And.intro (Or.inl hp) (Or.inl hp)
    | Or.inr hqr => And.intro (Or.inr hqr.left) (Or.inr hqr.right)

-- Constructive contraposition and triple negation collapse
theorem contrapose_nd : (P -> Q) -> (Not Q -> Not P) :=
  fun hpq hnq hp => hnq (hpq hp)

theorem triple_neg_nd : Not (Not (Not P)) -> Not P :=
  fun hnnnp hp => hnnnp (fun hnp => hnp hp)

-- Verify no Classical axioms are used
#print axioms triple_neg_nd

end ConstructiveND
```

> [!NOTE] 从命题切消走向模态逻辑、序数分析与类型论
> 本章的命题归结与 Tseitin 变换构成第 1 章 `DPLL(T)` 布尔核心的算法前传；自然演绎正规化与 Curry–Howard 对应在第 14 章拓展为依值类型论与强正规化内核；而 **LK** 切消定理的 Mix 双重归纳框架则在第 3 章改造为直觉主义 **LJ** 与线性逻辑证明网，在第 12 章推广为面向 Peano 算术的无穷 $\omega$-规则超限切消（$\varepsilon_0$）。

## 本章习题

1. **2.1** **[基础]**  已知有限四色定理（任意有限平面图均可 $4$-着色）。利用命题紧致性定理证明：任意可数（或任意基数）无限平面图 $G=(V,E)$ 均可 $4$-着色。
2. **2.2** **[基础]**  (1) 在命题矢列演算 $\mathbf{LK}$ 中证明：由 $A\Rightarrow B$ 与 $\Rightarrow A$ 借助 Cut 规则可推出 $\Rightarrow B$（即 Cut 模拟分离规则 `MP`）；(2) 写出经典 Peirce 定律 $\Rightarrow ((P\to Q)\to P)\to P$ 的完整无切 $\mathbf{LK}$ 推导，并标明关键收缩规则的使用位置。
3. **2.3** **[进阶]**  （**Maehara 分区法证明命题 Craig 插值**）对无切命题 $\mathbf{LK}$ 推导的任意矢列分区 $(\Gamma_1;\Gamma_2 \Rightarrow \Delta_1;\Delta_2)$（即 $\Gamma=\Gamma_1\cup\Gamma_2$、$\Delta=\Delta_1\cup\Delta_2$），证明必存在插值公式 $I$ 使：(a) $\Gamma_1\Rightarrow\Delta_1, I$ 与 $I,\Gamma_2\Rightarrow\Delta_2$ 皆可导；(b) $\mathrm{var}(I)\subseteq \mathrm{var}(\Gamma_1\cup\Delta_1)\cap\mathrm{var}(\Gamma_2\cup\Delta_2)$。据此推导出 $\models A\to B$ 的 Craig 插值定理。
4. **2.4** **[进阶]**  补齐定理 2.4 基础秩 $r=2$ 情形下两个主规则对消分支的完整推导：(1) $A = B\to C$（左前提 $(\to\mathrm{R})$，右前提 $(\to\mathrm{L})$）；(2) $A = \neg B$（左前提 $(\neg\mathrm{R})$，右前提 $(\neg\mathrm{L})$）。明确指出每一步所调用的归纳假设是“降秩”还是“降度”。
5. **2.5** **[挑战]**  考察鸽巢原理公式 $\mathrm{PHP}_n^{n+1}$（将 $n+1$ 只鸽子放入 $n$ 个洞，断言“每鸽至少一洞，且无两鸽同洞”导致矛盾）。(1) 说明为何它在引入辅助定义（或允许 Cut）后存在多项式规模证明，而直接用命题归结/树形无切 $\mathbf{LK}$ 反驳时呈现指数级下界直觉；(2) 在纯逻辑推导中以 $A_0$ 为未解释的一元谓词，项按自然数加法和幂的恒等式化简，按推理步数计长。设 $A_0(0)$ 与 $\forall x\,(A_0(x)\to A_0(x+1))$，递归令 $A_{k+1}(x)\coloneqq\forall y\,\bigl(A_k(y)\to A_k(y+2^x)\bigr)$。证明每个 $A_k$ 也满足这两条，由此说明为何 $O(n)$ 步带切推导即可得到 $A_0(2_n(0))$，而无切推导至少需要 $2_n(0)$ 步。
6. **2.6** **[编程]**  用纯 Python 标准库编写完整命题归结（Resolution）证明搜索器（含重言子句过滤、子句去重与单位传播优先策略），在随机生成的 $3$-SAT 实例（变元数 $n=10$，子句密度 $m/n \in \{2.0, 4.3, 6.0\}$）上用逐变量归结消元法记录导出空子句或消去全部变元时的累计子句数，比较三组实例的搜索开销。
