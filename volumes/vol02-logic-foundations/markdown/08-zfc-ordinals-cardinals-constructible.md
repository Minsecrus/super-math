# 第 8 章 ZFC 公理、序数/基数算术与可构造宇宙 $L$

> [!TIP] 为经典数学建立累积层级与相对相容性基准
> ZFC 公理系统以纯粹隶属关系 $\in$ 构建起整个经典数学的语义宇宙。借助基础公理与替换公理，一切集合按良基秩逐层排布在累积层级 $V_\alpha$ 中；Mostowski 坍缩定理把任意良基外延结构刚性地拉回传递集合，而 Lévy–Montague 反射原理揭示了宇宙 $V$ 的不可有限公理化性。在超限基数侧，共尾性与 König 不等式刻画了连续统的约束，Club 集与 Fodor 压下引理构成组合集合论的核心工具。最终，Gödel 可构造宇宙 $L$ 通过 $\operatorname{Def}(M)$ 算子与凝聚引理，严格建立 $\mathrm{Con}(\mathrm{ZF})\implies\mathrm{Con}(\mathrm{ZFC}+\mathrm{GCH}+\diamondsuit)$。

## 8.1 ZFC 公理、良基关系与 Mostowski 坍缩

### 8.1.1 ZFC 公理系统与悖论消解

集合论的工作语言是一阶带等词语言 $\mathcal{L}_\in = \{\in\}$。ZFC 公理由 7 条单独公理与 2 条公理模式（分离与替换）组成：

1. **外延（Extensionality）**：$\forall x\,\forall y\,\bigl(\forall z\,(z\in x\leftrightarrow z\in y)\to x=y\bigr)$；
2. **分离模式（Separation）**：对不含自由变元 $y$ 的公式 $\varphi(z,\vec p)$，

$$
\forall\vec p\,\forall x\,\exists y\,\forall z\,\bigl(z\in y \leftrightarrow z\in x \land \varphi(z,\vec p)\bigr);
$$
3. **对（Pairing）**与**并（Union）**：对任意 $a,b$ 存在 $\{a,b\}$；对任意 $x$ 存在 $\bigcup x$；
4. **幂集（Power Set）**：对任意 $x$ 存在 $\mathcal{P}(x) = \{y : y\subseteq x\}$；
5. **无穷（Infinity）**：存在包含 $\emptyset$ 且对后继 $x\mapsto x\cup\{x\}$ 封闭的归纳集（空集 $\emptyset$ 可由无穷集与分离公式 $z\neq z$ 导出）；
6. **替换模式（Replacement）**：若公式 $\varphi(u,v,\vec p)$ 在集合 $x$ 上定义类函数（$\forall u\in x\,\exists! v\,\varphi(u,v,\vec p)$），则其像集 $\{v : \exists u\in x\,\varphi(u,v,\vec p)\}$ 是集合；
7. **基础/正则（Foundation）**：$\forall x\,\bigl(x\neq\emptyset \to \exists y\in x\,(y\cap x=\emptyset)\bigr)$；
8. **选择（AC）**：任意由非空两两不交集合构成的集族皆存在选择集（等价于 Zorn 引理与良序定理）。

去掉 AC 所得系统记为 ZF。Russell 悖论之所以被消除，是因为分离模式仅允许在*既有集合* $x$ 内按性质切割子集，而不能对全类做无限制概括：若假设存在“包含一切不含自身集合的集合 $R$”，则在任意给定集合 $x$ 上定义 $r_x = \{z\in x : z\notin z\}$ 只证明 $r_x\notin x$，即“一切集合都不包含全部集合”，从而确立真类（proper class）与集合的严格界限。同理，Burali-Forti 悖论转为“全体序数 $\mathrm{Ord}$ 是真类而非集合”的定理（若 $\mathrm{Ord}$ 为集合，则 $\mathrm{Ord}$ 本身是序数，导致 $\mathrm{Ord}\in\mathrm{Ord}$，与正则性矛盾）。

### 8.1.2 累积层级、秩函数与 Mostowski 坍缩

在 ZF 中利用超限递归定义 von Neumann **累积层级**（cumulative hierarchy）：

$$
V_0 \coloneqq \emptyset,\qquad V_{\alpha+1} \coloneqq \mathcal{P}(V_\alpha),\qquad V_\lambda \coloneqq \bigcup_{\alpha<\lambda} V_\alpha \quad (\lambda\text{ 为极限序数}).
$$

每个 $V_\alpha$ 皆为传递集（$y\in x\in V_\alpha\implies y\in V_\alpha$），且 $\alpha<\beta\implies V_\alpha\subsetneq V_\beta$。基础公理与 $V=\bigcup_{\alpha\in\mathrm{Ord}} V_\alpha$ 在其余公理下等价（证明：设存在 $x\notin V=\bigcup_\alpha V_\alpha$，取包含 $x$ 的传递闭包 $\operatorname{tc}(\{x\})$，其中不属于 $V$ 的非空子集按基础公理必有 $\in$-极小元 $y$，则 $y$ 的一切元素均在 $V$ 中，取它们秩的上确界加一 $\beta$ 得 $y\subseteq V_\beta\implies y\in V_{\beta+1}\subseteq V$，矛盾）。每个集合 $x$ 的**秩**（rank）定义为

$$
\operatorname{rank}(x) \;\coloneqq\; \min\{\alpha\in\mathrm{Ord} : x\in V_{\alpha+1}\} \;=\; \sup\{\operatorname{rank}(y)+1 : y\in x\}.
$$

设 $E$ 为集合 $A$ 上的二元关系。称 $(A,E)$ 是**良基的**（well-founded），若 $A$ 的任意非空子集 $S$ 均存在 $E$-极小元 $m\in S$（无 $a\in S$ 使 $a\mathrel{E} m$）；称其是**外延的**（extensional），若对任意 $a,b\in A$，只要 $\{x\in A : x\mathrel{E} a\} = \{x\in A : x\mathrel{E} b\}$，必有 $a=b$。

> [!IMPORTANT] 定理 8.1（Mostowski 坍缩引理）
> 设 $A$ 为集合，$E\subseteq A\times A$ 为良基且外延的关系。则存在**唯一**的传递集合 $M$ 与**唯一**的双射 $\pi:A\to M$，使得 $\pi$ 是 $(A,E)\cong (M,\in)$ 的同构，即 $\forall a,b\in A,\; (a\mathrel{E} b \iff \pi(a)\in\pi(b))$。

**证明.** 因 $E$ 良基，可按良基递归在 $A$ 上定义函数

$$
\pi(a) \;\coloneqq\; \{\pi(b) : b\in A,\; b\mathrel{E} a\},
$$

  并令 $M\coloneqq \pi[A]$（由替换公理确为集合）。

- **传递性**：若 $y\in x\in M$，则 $x=\pi(a)$ 对某 $a\in A$，从而 $y=\pi(b)$ 对某 $b\mathrel{E} a$，故 $y\in\pi[A]=M$。
- **单射性**：反设 $\pi$ 非单射。取集合 $S\coloneqq\{a\in A : \exists b\in A\,(b\neq a \land \pi(b)=\pi(a))\}$，因 $S\neq\emptyset$，由 $E$-良基性取 $E$-极小元 $a_0\in S$，并设 $b_0\neq a_0$ 满足 $\pi(b_0)=\pi(a_0)$。对任意 $x\mathrel{E} a_0$，有 $\pi(x)\in\pi(a_0)=\pi(b_0)$，故存在 $y\mathrel{E} b_0$ 使 $\pi(x)=\pi(y)$；因 $a_0$ 是 $S$ 中极小元，$x\notin S$，故必有 $x=y$，于是 $x\mathrel{E} b_0$。反之，对任意 $y\mathrel{E} b_0$，有 $\pi(y)\in\pi(b_0)=\pi(a_0)$，存在 $x\mathrel{E} a_0$ 使 $\pi(x)=\pi(y)$，再由 $x\notin S$ 得 $y=x\mathrel{E} a_0$。因此 $\{x : x\mathrel{E} a_0\} = \{y : y\mathrel{E} b_0\}$，由外延性得 $a_0=b_0$，矛盾。
- **同构与唯一性**：$a\mathrel{E} b\implies\pi(a)\in\pi(b)$ 由定义给出；反向由 $\pi(a)\in\pi(b)=\{\pi(c):c\mathrel{E} b\}$ 及 $\pi$ 单射性即得 $a\mathrel{E} b$。若另有传递集 $M'$ 与同构 $\pi':(A,E)\cong (M',\in)$，则对任意 $a\in A$，由传递性有 $\pi'(a)=\{y\in M':y\in\pi'(a)\}=\{\pi'(b):b\mathrel{E} a\}$；于是按 $E$-归纳立得 $\pi'(a)=\pi(a)$，进而 $M'=\pi'[A]=M$。 $\blacksquare$

> **注 8.2**：当 $(A,E)$ 是类关系且*类似集合的*（set-like，即对每个 $a\in A$ 前驱类 $\{b\in A:b\mathrel{E} a\}$ 是集合）时，同样的递归与证明依然成立，得到传递真类 $M$。

### 8.1.3 Lévy–Montague 反射原理与不可有限公理化

对于公式 $\varphi(x_1,\dots,x_n)$ 与类 $M$，记 $\varphi^M$ 为将 $\varphi$ 中全部量词相对化至 $M$ 后的公式。称 $M$ **反射**（reflect）$\varphi$，若

$$
\forall x_1,\dots,x_n\in M,\quad \bigl(\varphi^M(x_1,\dots,x_n) \leftrightarrow \varphi(x_1,\dots,x_n)\bigr).
$$

> [!IMPORTANT] 定理 8.3（Lévy–Montague 反射原理）
> 在 ZF 中，对任意有限个 $\mathcal{L}_\in$-公式 $\varphi_1,\dots,\varphi_m$ 以及任意序数 $\beta$，均存在极限序数 $\alpha > \beta$，使得 $V_\alpha$ 同时反射全部 $\varphi_1,\dots,\varphi_m$。

**证明.** 扩大公式集合 $\Phi$ 使其包含 $\varphi_1,\dots,\varphi_m$ 并对子公式封闭，且假定量词仅用 $\exists$ 与联结词 $\neg,\land$。利用第 4 章 Tarski–Vaught 判据的类版本：$V_\alpha$ 反射 $\Phi$ 中全部公式，当且仅当对每条存在公式 $\psi(y,\vec x)\equiv\exists y\,\theta(y,\vec x)\in\Phi$ 及任意 $\vec x\in V_\alpha$，若 $\exists y\,\theta(y,\vec x)$ 在 $V$ 中成立，则在 $V_\alpha$ 中已有见证元 $y\in V_\alpha$ 使 $\theta(y,\vec x)$ 成立。

  对每条 $\psi_j(\vec x)=\exists y\,\theta_j(y,\vec x)\in\Phi$ 与任意序数 $\gamma$，利用替换与基础公理定义阶跃函数 $h_j(\gamma)$：对所有 $\vec x\in V_\gamma$，若 $\exists y\,\theta_j(y,\vec x)$ 成立，则记 $r_j(\vec x)\coloneqq\min\{\operatorname{rank}(y) : \theta_j(y,\vec x)\}$；因 $V_\gamma$ 是集合，替换公理保证 $h_j(\gamma)\coloneqq \sup\{r_j(\vec x)+1 : \vec x\in V_\gamma\}$ 是序数（不满足者取 $0$）。取 $F(\gamma)\coloneqq\max\bigl(\{\gamma+1\}\cup\{h_j(\gamma) : \psi_j\in\Phi\}\bigr)$。构造严格递增序数序列 $\alpha_0=\beta$，$\alpha_{k+1}=F(\alpha_k)$，并令 $\alpha\coloneqq\sup_{k<\omega}\alpha_k$。显然 $\alpha>\beta$ 为极限序数且 $V_\alpha=\bigcup_{k<\omega} V_{\alpha_k}$。对任一 $\psi_j(\vec x)\in\Phi$ 与 $\vec x\in V_\alpha$，必存在 $k<\omega$ 使 $\vec x\in V_{\alpha_k}$；若 $\exists y\,\theta_j(y,\vec x)$ 在 $V$ 中成立，则最小秩见证元 $y$ 满足 $\operatorname{rank}(y) < h_j(\alpha_k) \le \alpha_{k+1} < \alpha$，故 $y\in V_\alpha$。按结构归纳完成证明。 $\blacksquare$

> [!IMPORTANT] 推论 8.4
> 若 ZF（或 ZFC）相容，则它不是有限可公理化的（也不存在任何仅含有限条公理的等价系统）。

**证明.** 反设存在有限句子集 $T_0$ 与 ZF 等价，记 $\Phi\coloneqq\bigwedge T_0$。由定理 8.3，在 ZF 内可证存在序数 $\alpha$ 使 $V_\alpha$ 反射 $\Phi$，即 $\Phi^{V_\alpha}$ 成立。故 ZF 证出“存在集合模型 $(V_\alpha,\in)\models T_0$”，从而证出 $\mathrm{Con}(T_0)$；因 $T_0$ 与 ZF 等价，$T_0\vdash\mathrm{Con}(T_0)$，与第 1 章 Gödel 第二不完备性定理矛盾。 $\blacksquare$

## 8.2 序数、基数算术、共尾性与驻留集

### 8.2.1 超限递归、Cantor 范式与序数算术

**序数**（ordinal）是按 $\in$ 严格良序的传递集合。任意良序集 $(W,<)$ 均唯一同构于某个序数 $\operatorname{otp}(W,<)$（其序型）。超限归纳与超限递归是序数理论的两大支柱：对任意可定义的类函数 $G$，存在唯一类函数 $F$ 满足 $F(\alpha)=G(F\upharpoonright\alpha)$（具体分 $0$、后继 $\alpha+1$、极限 $\lambda$ 三分支）。

序数算术由对右操作数的超限递归定义：

$$
\alpha+0=\alpha,\quad \alpha+(\beta+1)=(\alpha+\beta)+1,\quad \alpha+\lambda=\sup_{\beta<\lambda}(\alpha+\beta);
$$

乘法与幂运算同理（$\alpha\cdot(\beta+1)=\alpha\cdot\beta+\alpha$，$\alpha^{\beta+1}=\alpha^\beta\cdot\alpha$，极限处取上确界，且 $\alpha^0=1, 0^\beta=0$（$\beta>0$））。注意序数加法与乘法满足结合律及**左分配律** $\alpha\cdot(\beta+\gamma)=\alpha\cdot\beta+\alpha\cdot\gamma$，但一般不满足交换律（$1+\omega=\omega<\omega+1$）与右分配律（见习题 8.2）。

任意序数 $\alpha>0$ 均有**唯一的 Cantor 范式**（Cantor Normal Form, CNF）：

$$
\alpha \;=\; \omega^{\beta_1}\cdot k_1 + \omega^{\beta_2}\cdot k_2 + \cdots + \omega^{\beta_r}\cdot k_r,
$$

其中 $\alpha\ge \beta_1 > \beta_2 > \cdots > \beta_r \ge 0$ 且 $k_1,\dots,k_r\in\omega\setminus\{0\}$（当 $\alpha < \varepsilon_0 = \sup\{\omega, \omega^\omega, \omega^{\omega^\omega},\dots\}$ 时，指数严格小于 $\alpha$，递归终止，参见第 12 章序数分析）。

### 8.2.2 基数、共尾性与 König 不等式

在 ZFC 下，每个集合均可良序，故其**基数** $|X|$ 定义为与其等势的最小序数（即*初始序数*）。无限初始序数从小到大排列为 $\aleph_0=\omega, \aleph_1, \dots, \aleph_\alpha, \dots$（当视作序数时常写作 $\omega_\alpha$）。由 Hessenberg 配对良序（按 $\max(\alpha,\beta)$、$\alpha$、$\beta$ 字典序），对任意无限基数 $\kappa,\lambda$ 均有 $\kappa+\lambda = \kappa\cdot\lambda = \max(\kappa,\lambda)$。

基数幂运算 $\kappa^\lambda$ 则复杂得多。对极限序数 $\alpha$，其**共尾性**（cofinality）$\operatorname{cf}(\alpha)$ 是存在共尾映射 $f:\gamma\to\alpha$（即 $\sup f[\gamma]=\alpha$）的最小序数 $\gamma$（后继序数规定 $\operatorname{cf}(\alpha+1)=1$）。易见 $\operatorname{cf}(\alpha)$ 必为正则基数；无限基数 $\kappa$ 若满足 $\operatorname{cf}(\kappa)=\kappa$ 称为**正则的**（regular），否则称为**奇异的**（singular，例如 $\aleph_\omega$ 满足 $\operatorname{cf}(\aleph_\omega)=\omega<\aleph_\omega$）。在 AC 下，每个后继基数 $\kappa^+$ 皆为正则基数（$\le\kappa$ 个基数 $\le\kappa$ 之集并集基数仍 $\le\kappa$）。

> [!IMPORTANT] 定理 8.5（König 不等式）
> 在 ZFC 中，设 $\{\kappa_i\}_{i\in I}$ 与 $\{\lambda_i\}_{i\in I}$ 为基数族，满足对所有 $i\in I$ 均有 $\kappa_i < \lambda_i$。则
>
> $$
> \sum_{i\in I} \kappa_i \;<\; \prod_{i\in I} \lambda_i.
> $$
>
>   特别地，对任意无限基数 $\kappa$ 均有 $\kappa < \kappa^{\operatorname{cf}(\kappa)}$，进而对任意无限基数 $\lambda$ 有 $\operatorname{cf}(2^\lambda)>\lambda$。

**证明.** 先证 $\sum_i \kappa_i \le \prod_i \lambda_i$：由 $\kappa_i<\lambda_i$ 视 $\kappa_i\subsetneq\lambda_i$，取基点 $b_i\in\lambda_i\setminus\kappa_i$，把 $a\in\kappa_i$ 送到第 $i$ 坐标为 $a$、其余坐标为基点的序列，即得单射。再用对角线法排除满射：设存在映射 $F:\bigsqcup_{i\in I} A_i \to \prod_{i\in I} B_i$，其中 $|A_i|=\kappa_i, |B_i|=\lambda_i$。对每个 $i\in I$，集合 $\{F(a)(i) : a\in A_i\}\subseteq B_i$ 的基数 $\le\kappa_i < \lambda_i = |B_i|$，故由 AC 可选出 $g(i)\in B_i\setminus\{F(a)(i) : a\in A_i\}$。所得函数 $g\in\prod_{i\in I} B_i$ 对任意 $i\in I$ 与 $a\in A_i$ 皆在第 $i$ 坐标不同于 $F(a)$，故 $g\notin\operatorname{ran}(F)$。

  推论：取 $I=\operatorname{cf}(\kappa)$ 及共尾递增的序数序列 $\langle\alpha_i:i\in I\rangle$，其中 $\alpha_i<\kappa$。令 $\kappa_i=|\alpha_i|$，$\lambda_i=\kappa$。因 $\bigcup_{i\in I}\alpha_i=\kappa$，得 $\kappa \le \sum_i \kappa_i < \prod_i \kappa = \kappa^{\operatorname{cf}(\kappa)}$。若反设 $\operatorname{cf}(2^\lambda)\le\lambda$，则

$$
2^\lambda \;<\; (2^\lambda)^{\operatorname{cf}(2^\lambda)} \;\le\; (2^\lambda)^\lambda \;=\; 2^{\lambda\cdot\lambda} \;=\; 2^\lambda,
$$

  矛盾。 $\blacksquare$

### 8.2.3 Club 集、驻留集与 Fodor 压下引理

设 $\kappa$ 为不可数正则基数。子集 $C\subseteq\kappa$ 称为**闭无界集**（closed unbounded, Club），若：(i) $\sup C = \kappa$（无界）；(ii) 对任意极限序数 $\alpha<\kappa$，只要 $\sup(C\cap\alpha)=\alpha$ 即有 $\alpha\in C$（闭）。子集 $S\subseteq\kappa$ 称为**驻留集**（stationary），若对一切 Club 集 $C\subseteq\kappa$ 均有 $S\cap C\neq\emptyset$。

对族 $\{C_\alpha\}_{\alpha<\kappa}\subseteq\mathcal{P}(\kappa)$，其**对角交**定义为

$$
\triangle_{\alpha<\kappa} C_\alpha \;\coloneqq\; \bigl\{\beta<\kappa : \forall\alpha<\beta,\; \beta\in C_\alpha\bigr\}.
$$

Club 集对 $<\kappa$ 个交以及对角交封闭（见习题 8.3）。若函数 $f:S\to\kappa$ 满足对所有 $\alpha\in S\setminus\{0\}$ 均有 $f(\alpha)<\alpha$，称 $f$ 是**回归的**（regressive）。

> [!IMPORTANT] 引理 8.6（Fodor 压下引理）
> 设 $\kappa$ 为不可数正则基数，$S\subseteq\kappa$ 为驻留集，$f:S\to\kappa$ 回归。则存在 $\gamma<\kappa$，使得原像 $f^{-1}(\{\gamma\}) = \{\alpha\in S : f(\alpha)=\gamma\}$ 仍是 $\kappa$ 中的驻留集。

**证明.** 反设对每个 $\gamma<\kappa$，集合 $S_\gamma\coloneqq f^{-1}(\{\gamma\})$ 均非驻留，于是各自存在 Club 集 $C_\gamma\subseteq\kappa$ 使得 $S_\gamma\cap C_\gamma=\emptyset$。令 $C\coloneqq \triangle_{\gamma<\kappa} C_\gamma$，则 $C$ 仍为 Club 集。因 $S$ 驻留且 $C\setminus\{0\}$ 为 Club，可选出非零序数 $\beta\in S\cap C$。记 $\gamma\coloneqq f(\beta)$；因 $f$ 回归，有 $\gamma<\beta$。按对角交定义，由 $\beta\in C$ 且 $\gamma<\beta$ 立得 $\beta\in C_\gamma$，故 $\beta\in S_\gamma\cap C_\gamma$，矛盾。 $\blacksquare$

在此基础上，**Solovay 分裂定理**证明：每个不可数正则基数 $\kappa$ 上的任意驻留集 $S\subseteq\kappa$ 均可分裂为 $\kappa$ 个两两不交的驻留子集。而在奇异基数算术上，König 定理只限制共尾性，**Silver 定理**则揭示出令人意想不到的约束：若 $\kappa$ 为具不可数共尾性的奇异基数，且在 $\kappa$ 下方的某个驻留集上恒有 $2^\lambda = \lambda^+$，则必然 $2^\kappa = \kappa^+$（至于 $\operatorname{cf}(\kappa)=\omega$ 的情况，Shelah 的 PCF 理论给出了著名的 $2^{\aleph_\omega} < \aleph_{\omega_4}$ 边界，条件是 $\aleph_\omega$ 为强极限）。

## 8.3 绝对性、可构造宇宙 $L$ 与 GCH 相对相容性

### 8.3.1 Lévy 公式层级与传递模型绝对性

称公式 $\varphi$ 属于 **$\Delta_0$ 类**（有界量词公式），若其全部量词均形如 $\forall x\in y$ 或 $\exists x\in y$。类 $\Sigma_1$ 由形如 $\exists x\,\psi$（$\psi\in\Delta_0$）的公式构成；$\Pi_1$ 由形如 $\forall x\,\psi$（$\psi\in\Delta_0$）的公式构成。设 $M\subseteq N$ 为传递类（常取 $N=V$）。称 $\varphi(\vec x)$ 在 $M,N$ 间**绝对**，若 $\forall\vec x\in M,\,(\varphi^M(\vec x)\leftrightarrow\varphi^N(\vec x))$。直接归纳可得：

- 所有 $\Delta_0$ 公式在任意传递类 $M\subseteq N$ 间绝对；
- 所有 $\Sigma_1$ 公式*向上绝对*（$\varphi^M\implies\varphi^N$），所有 $\Pi_1$ 公式*向下绝对*（$\varphi^N\implies\varphi^M$）。

因此，“$x=\emptyset$”“$x$ 是传递集”“$x$ 是序数”“$x$ 是有序对”“$f$ 是函数”皆为 $\Delta_0$ 从而在所有传递模型中绝对；而“$x$ 是基数”（不存在从某 $\alpha<x$ 到 $x$ 的满射）是 $\Pi_1$ 公式，向下绝对但一般不向上绝对（第 9 章的力迫坍缩即利用此现象）。

### 8.3.2 可定义幂集 $\operatorname{Def}(M)$ 与凝聚引理

对任意集合 $M$，记 $\operatorname{Def}(M)$ 为所有可在结构 $(M,\in)$ 中用带 $M$-参数的一阶公式定义的子集之集：

$$
\operatorname{Def}(M) \;\coloneqq\; \bigl\{\{a\in M : (M,\in)\models \varphi(a,\vec p)\} : \varphi\in\mathcal{L}_\in,\; \vec p\in M^{<\omega}\bigr\}.
$$

因可满足性关系 $\models$ 可在 ZF 内通过有限公式编码递归定义，$\operatorname{Def}(M)$ 是 ZF 内的集合，满足 $\operatorname{Def}(M)\subseteq\mathcal{P}(M)$，且 $M$ 传递时 $M\subseteq\operatorname{Def}(M)$，对可良序的无限集 $M$，由公式与有限参数组的计数及单点集的可定义性得 $|\operatorname{Def}(M)| = |M|$。按超限递归定义 Gödel **可构造层级**（constructible hierarchy）：

$$
L_0 \coloneqq \emptyset,\qquad L_{\alpha+1} \coloneqq \operatorname{Def}(L_\alpha),\qquad L_\lambda \coloneqq \bigcup_{\alpha<\lambda} L_\alpha \quad (\lambda\text{ 极限}),\qquad L \coloneqq \bigcup_{\alpha\in\mathrm{Ord}} L_\alpha.
$$

易证每个 $L_\alpha$ 传递，$L_\alpha\subseteq V_\alpha$，$L_\alpha\cap\mathrm{Ord}=\alpha$，且对任意无限序数 $\alpha$ 有 $|L_\alpha|=|\alpha|$。进一步，在足够弱的有限公理片段 $\mathrm{BST}$（或 $\mathrm{ZF}^-$ 的某有限片段 $T_0$，包含外延、空、对、并、无穷、$\Delta_0$-分离、传递闭包存在以及 $\Sigma_1$ 递归定义映射 $\alpha\mapsto L_\alpha$ 的闭合条件）之上，关系 $y = L_\alpha$ 是 $\Delta_1$ 的，从而在所有满足 $T_0$ 的传递集合（或类）间绝对。

> [!IMPORTANT] 引理 8.7（Gödel 凝聚引理）
> 设 $T_0$ 为上述有限 ZF 片段，$\theta$ 为极限序数且 $L_\theta\models T_0$。若 $M\prec L_\theta$ 为 $(L_\theta,\in)$ 的初等子结构，则 $M$ 的 Mostowski 坍缩像必等于某个 $L_\alpha$（其中 $\alpha\le\theta$）。

**证明.** 因 $L_\theta$ 传递，隶属关系 $\in\upharpoonright M$ 良基且（因 $M\prec L_\theta\models\text{外延}$）外延。由定理 8.1，存在传递集 $N$ 与同构 $\pi:(M,\in)\cong (N,\in)$。因 $N\cong M\equiv L_\theta\models T_0$，故 $N\models T_0$。又 $L_\theta$ 满足“$V=L$”（即 $\forall x\,\exists\beta\,(x\in L_\beta)$），故 $N$ 也满足该句。取 $\alpha\coloneqq N\cap\mathrm{Ord}$；对任意 $x\in N$，在 $N$ 内存在 $\beta\in\alpha$ 使 $(x\in L_\beta)^N$；因 $T_0$ 保证 $\beta\mapsto L_\beta$ 在传递模型间绝对，得 $L_\beta^N = L_\beta$，从而 $x\in L_\beta\subseteq L_\alpha$。反之，对任意 $\beta<\alpha$，因 $\beta\in N$ 且 $N\models T_0$，$L_\beta = L_\beta^N\in N$，由 $N$ 传递性得 $L_\beta\subseteq N$，于是 $L_\alpha = \bigcup_{\beta<\alpha} L_\beta \subseteq N$。因此 $N=L_\alpha$。又因 $\pi(\beta)\le\beta$（序数归纳：$\pi(\beta)=\{\pi(\gamma):\gamma\in M\cap\beta\}$），有 $\alpha=\pi[M\cap\mathrm{Ord}]\le\theta$。 $\blacksquare$

### 8.3.3 $L\models\mathrm{ZFC}+\mathrm{GCH}+\diamondsuit$ 与相对相容性

> [!IMPORTANT] 定理 8.8（Gödel 可构造宇宙定理）
> 在 ZF 中，传递真类 $L$ 满足 $\mathrm{ZF} + (V=L)$；且在 $\mathrm{ZF} + (V=L)$ 下可以推出 $\mathrm{AC}$、$\mathrm{GCH}$（$\forall\kappa\ge\aleph_0,\; 2^\kappa=\kappa^+$）以及 Jensen 菱形原理 $\diamondsuit$。因此
>
> $$
> \mathrm{Con}(\mathrm{ZF}) \implies \mathrm{Con}(\mathrm{ZFC} + \mathrm{GCH} + \diamondsuit).
> $$

**证明主干.** **(1) $L\models\mathrm{ZF}+V=L$**：外延与基础由 $L$ 传递性及 $V$ 中基础公理直接获得；空、对、并、无穷由 $L_{\omega+1}$ 与 $\operatorname{Def}$ 封闭性直接验证。对*分离*：若 $a\in L_\alpha$ 且 $\varphi(z,\vec p)$ 含参数 $\vec p\in L_\alpha$，应用反射原理到层级 $\{L_\beta\}_{\beta\in\mathrm{Ord}}$ 选取 $\beta>\alpha$ 使 $L_\beta$ 反射 $\varphi$，则 $\{z\in a : \varphi^L(z,\vec p)\} = \{z\in a : (L_\beta,\in)\models\varphi(z,\vec p)\}\in\operatorname{Def}(L_\beta)=L_{\beta+1}\subseteq L$。对*幂集*：对 $x\in L$，集合 $\mathcal{P}(x)\cap L$ 是 $V$ 中集合，由替换公理存在 $\beta$ 使得 $\mathcal{P}(x)\cap L\subseteq L_\beta$，从而 $\mathcal{P}(x)\cap L = \{y\in L_\beta : y\subseteq x\}\in L_{\beta+1}\subseteq L$。对*替换*：给定 $a\in L$ 与在 $L$ 内定义的函数关系，在 $V$ 中用替换取 $\beta$ 使所有像元素落入 $L_\beta$，再对 $L_\beta\in L$ 用已证的分离，即得像集在 $L$ 中。最后由 $T_0$ 的绝对性，对每个 $\alpha$ 有 $L_\alpha^L = L_\alpha$，故 $L\models V=L$。

  **(2) $V=L\implies\mathrm{AC}$**：在每个后继阶段 $L_{\alpha+1}=\operatorname{Def}(L_\alpha)$，保留 $L_\alpha$ 的良序 $<_\alpha$ 作为初段，将新增元素按各自最小的定义代码排序（先比较公式编号，再按 $<_\alpha$ 字典序比较定长参数组），在极限步取并；由于全过程在 $L$ 内可定义，这给出一个覆盖整个宇宙 $L$ 的全局可定义良序 $<_L$，从而立即推出 AC。

  **(3) $V=L\implies\mathrm{GCH}$**：见习题 8.5 的完整证明（要点：设 $a\subseteq\kappa$，取足够大的极限序数 $\theta$ 使 $a\in L_\theta$ 且 $L_\theta\models T_0$，构造包含 $\kappa\cup\{a\}$ 的初等子结构 $M\prec L_\theta$ 且 $|M|=\kappa$，坍缩得 $L_\alpha$ 后必有 $a\in L_\alpha$ 且 $\alpha<\kappa^+$，故 $\mathcal{P}(\kappa)\subseteq L_{\kappa^+}$，从而 $2^\kappa\le|L_{\kappa^+}|=\kappa^+$）。

  **(4) $V=L\implies\diamondsuit$**：菱形原理 $\diamondsuit$ 断言存在序列 $\langle A_\alpha : \alpha<\omega_1\rangle$（$A_\alpha\subseteq\alpha$），使得对每个 $X\subseteq\omega_1$，集合 $\{\alpha<\omega_1 : X\cap\alpha = A_\alpha\}$ 都是 $\omega_1$ 中的驻留集。在 $V=L$ 下按超限递归定义：若存在 $A,C\subseteq\alpha$ 使 $C$ 为 $\alpha$ 中 Club 且 $\forall\gamma\in C\,(A\cap\gamma\neq A_\gamma)$，则取 $<_L$-最小的一对 $(A_\alpha, C_\alpha)$；否则置 $A_\alpha=\emptyset$。反设 $\diamondsuit$ 失败，取 $<_L$-最小反例 $(A,C)$，构造可数初等子结构 $M\prec L_{\omega_2}$ 含 $(A,C)$ 及其定义，坍缩 $\pi:M\cong L_\beta$ 并记 $\alpha=M\cap\omega_1<\omega_1$；则 $\alpha$ 是 $C$ 的极限点故 $\alpha\in C$，而由凝聚与最小性 $(A\cap\alpha, C\cap\alpha)=(A_\alpha, C_\alpha)$，与 $A\cap\alpha\neq A_\alpha$ 矛盾。进一步，由 $\diamondsuit$ 可逐步构造一棵高度为 $\omega_1$、无不可数链且无不可数反链的 **Suslin 树**。 $\blacksquare$

## 8.4 代码：Cantor 范式算术与 Mostowski 坍缩

下面 Python 脚本实现 $\varepsilon_0$ 以下序数的 Cantor 范式表示与加法/乘法运算（检验左分配律与右分配律反例），并实现 $V_\omega$（遗传有限集合）的 Ackermann 双射编码（$n = \sum_{x\in a} 2^{\mathrm{ack}(x)}$）与解码。

```python
# Cantor Normal Form (CNF) for ordinals < epsilon-0
# Representation: tuple of (exponent-cnf, coeff-pos-int), strictly descending exponents
# Zero is represented as ()

def cnf_cmp(a, b):
    for (ea, ca), (eb, cb) in zip(a, b):
        c = cnf_cmp(ea, eb)
        if c != 0:
            return c
        if ca != cb:
            return -1 if ca < cb else 1
    return -1 if len(a) < len(b) else (1 if len(a) > len(b) else 0)

def cnf_add(a, b):
    if not a: return b
    if not b: return a
    eb0, cb0 = b[0]
    prefix = [t for t in a if cnf_cmp(t[0], eb0) > 0]
    same = [t[1] for t in a if cnf_cmp(t[0], eb0) == 0]
    if same:
        return tuple(prefix) + ((eb0, same[0] + cb0),) + b[1:]
    return tuple(prefix) + b

def cnf_mul_term(a, eb, cb):
    if not a: return ()
    if not eb:  # finite multiplier cb
        ea0, ca0 = a[0]
        return ((ea0, ca0 * cb),) + a[1:]
    ea0 = a[0][0]
    return ((cnf_add(ea0, eb), cb),)

def cnf_mul(a, b):
    res = ()
    for eb, cb in b:
        res = cnf_add(res, cnf_mul_term(a, eb, cb))
    return res

def cnf_str(a):
    if not a: return "0"
    parts = []
    for e, c in a:
        if not e:
            parts.append(str(c))
        else:
            base = "w" if e == (((), 1),) else f"w^{{{cnf_str(e)}}}"
            parts.append(base if c == 1 else f"{base}*{c}")
    return " + ".join(parts)

ONE = (((), 1),)
OMEGA = ((ONE, 1),)
W_PLUS_1 = cnf_add(OMEGA, ONE)

print("(w + 1) * w =", cnf_str(cnf_mul(W_PLUS_1, OMEGA)))
print("w * (w + 1) =", cnf_str(cnf_mul(OMEGA, W_PLUS_1)))
print("w*w + 1*w   =", cnf_str(cnf_add(cnf_mul(OMEGA, OMEGA), cnf_mul(ONE, OMEGA))))

# Ackermann coding between hereditarily finite sets (V-omega) and N
def ack_decode(n):
    elems = []
    k = 0
    while (1 << k) <= n:
        if (n >> k) & 1:
            elems.append(ack_decode(k))
        k += 1
    return frozenset(elems)

def ack_encode(s):
    return sum(1 << ack_encode(x) for x in s)

for n in (0, 1, 2, 3, 7):
    s = ack_decode(n)
    assert ack_encode(s) == n
print("Ackermann check passed for n=0,1,2,3,7; decode(7) has rank size", len(ack_decode(7)))
```

以下 Lean 4 代码展示序数与基数的基本接口，编译版本为 `leanprover/lean4:v4.37.0-rc2`。

```lean
-- Lean 4 interface sketch for Ordinal and Cardinal (Mathlib style)
structure WellOrderSet where
  carrier : Type u
  lt : carrier -> carrier -> Prop
  tri : forall a b, lt a b \/ a = b \/ lt b a
  isWO : WellFounded lt

def IsInitial (_a : Nat) : Prop := True -- conceptual placeholder
-- In Mathlib: Ordinal.add-left-cancel, Ordinal.mul-add (left distrib),
-- Cardinal.aleph, Cardinal.cof, Cardinal.lt-power-cof (Konig)
```

## 本章习题

1. **8.1** **[基础]**  利用基础（正则）公理与替换公理，证明 ZF 中不存在无穷递降隶属链 $\cdots\in x_2\in x_1\in x_0$。
2. **8.2** **[基础]**  证明序数乘法满足左分配律 $\alpha\cdot(\beta+\gamma)=\alpha\cdot\beta+\alpha\cdot\gamma$，但一般不满足右分配律；具体计算 $(\omega+1)\cdot\omega$、$\omega\cdot(\omega+1)$ 与 $\omega\cdot\omega + 1\cdot\omega$ 的 Cantor 范式。
3. **8.3** **[进阶]**  证明：对任意不可数正则基数 $\kappa$（特别地 $\kappa=\omega_1$），(a) 任意 $<\kappa$ 个 Club 子集之交仍是 Club；(b) 任意 Club 集族 $\{C_\alpha\}_{\alpha<\kappa}$ 的对角交 $\triangle_{\alpha<\kappa} C_\alpha$ 仍是 Club。
4. **8.4** **[进阶]**  利用 König 不等式（定理 8.5）证明 $2^{\aleph_0}\neq\aleph_\omega$，并进一步说明 $2^{\aleph_0}$ 不能等于任何共尾性为 $\omega$ 的基数（如 $\aleph_{\omega_1+\omega}$）。
5. **8.5** **[挑战]**  结合凝聚引理（引理 8.7）与 Skolem 壳基数估计，完整证明在 $\mathrm{ZF} + (V=L)$ 下对一切无限基数 $\kappa$ 均有 $2^\kappa = \kappa^+$（即 $\mathrm{GCH}$）。提示：明确验证坍缩同构 $\pi$ 在 $\kappa$ 上为恒等映射，并说明为何 $\alpha<\kappa^+$。
6. **8.6** **[编程]**  编写 Python 函数 `mostowski_collapse(nodes, edges)`：输入有限有向图 $(A,E)$（边 $(u,v)$ 表示 $u\mathrel{E} v$），先检验良基性（无环）与外延性，再按拓扑顺序计算 Mostowski 坍缩，输出各节点的规范 von Neumann 集合记号以及其在 $V_\omega$ 中的 Ackermann 自然数编码；用包含 $4$ 个节点的有限链（对应序数 $4$）与非外延反例分别测试。
