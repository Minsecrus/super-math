# 第 7 章 单子、余单子与代数——从伴随到计算效应

> [!TIP] 伴随的投影、广义映射与代数结构
> 单子（monad）是范畴论中联系伴随函子、泛代数与计算效应的核心结构。直观上，单子以统一的方式刻画“带附加结构的映射之复合”，同时也刻画代数理论中的形式表达式及其求值规则。
>
> - **伴随投下的影子**：给定自由–遗忘伴随 $F \dashv U \colon \mathbf{Ab} \to \mathbf{Set}$，假如我们暂时忽略阿贝尔群范畴 $\mathbf{Ab}$，仅在集合范畴 $\mathbf{Set}$ 上能看见什么结构？我们仍能看见自函子 $T = UF$（取有限整系数形式线性组合）、单位嵌入 $\eta_S \colon S \to T S$（单元素形式和），以及把“形式和的形式和”展开合并的乘法 $\mu_S = U\varepsilon_{FS} \colon T^2 S \to T S$。
> - **空间的广义扩张与形式运算理论**：一方面，$TX$ 可看作在 $X$ 中加入“广义元素”（如子集、随机点、带成本的元素）的扩张空间，从而把普通函数推广为 $X \to TY$ 形式的广义映射（关系、随机核、带日志的函数）；另一方面，$TX$ 也可看作由 $X$ 生成的“形式表达式集合”，而允许对这些形式表达式真正求值的对象 $TA \to A$，正是代数结构本身。
>
> 本章从伴随出发推导单子与余单子，经由 Kleisli 范畴与 Eilenberg–Moore 范畴双向重构伴随，证明 Beck 单子性定理，并最终在 $F$-代数与 Lambek 引理中将通用代数与函数式递归方案统一起来。

## 7.1 单子的定义、伴随起源与幺半群本质

### 7.1.1 单子的公理与自函子范畴中的幺半群

> [!NOTE] 定义 7.1（单子）
> 范畴 $\mathcal{C}$ 上的一个**单子**（monad，早期文献亦称 triple）是一个三元组 $(T, \eta, \mu)$，包含：
>
> - 一个自函子 $T \colon \mathcal{C} \to \mathcal{C}$；
> - 一个称为**单位**（unit）的自然变换 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T$；
> - 一个称为**乘法**（multiplication）的自然变换 $\mu \colon T^2 \Rightarrow T$（其中 $T^2 = T \circ T$），
>
> 使得在自函子范畴 $\operatorname{End}(\mathcal{C}) = \operatorname{Fun}(\mathcal{C}, \mathcal{C})$ 中，如下**结合律方图**与**左右单位律三角图**交换：
>
> ```mermaid
flowchart LR
    n0_0["T^3"]
    n0_1["T^2"]
    n1_0["T^2"]
    n1_1["T \endtikzcd  \qquad  \begintikzcd[column sep=2.0em, row sep=2.0em] T"]
    n1_2["T^2"]
    n1_3["T"]
    n2_1["T"]
    n2_2["·"]
    n0_0 -->|"Tμ"| n0_1
    n0_0 -->|"μ T"| n1_0
    n0_1 -->|"μ"| n1_1
    n1_0 -->|"μ"| n1_1
    n1_1 -->|"η T"| n1_2
    n1_1 -->|"id_T"| n2_2
    n1_2 -->|"μ"| n2_2
    n1_3 -->|"Tη"| n1_2
    n1_3 -->|"id_T"| n2_2
```
>
> 展开到 $\mathcal{C}$ 的任意对象 $X$ 上，即要求 $\mu_X \circ T\mu_X = \mu_X \circ \mu_{TX}$ 且 $\mu_X \circ \eta_{TX} = \mathrm{id}_{TX} = \mu_X \circ T\eta_X$。

> **注 7.2（单子即自函子范畴中的幺半群对象）**：
观察定义 7.1 中的三个交换图，它们与抽象幺半群的结合律和单位律形式完全一致。为了精确表述这一联系，我们需要**幺半范畴**（monoidal category）的概念（详见第 12 章）：一个配备了双函子（张量积）$\otimes \colon \mathcal{V} \times \mathcal{V} \to \mathcal{V}$、单位对象 $I \in \mathcal{V}$ 以及相容的结合子 $\alpha$、左右单位子 $\lambda, \rho$ 的范畴。在幺半范畴 $(\mathcal{V}, \otimes, I)$ 中，一个**幺半群对象**（monoid object）是三元组 $(M, \mu \colon M \otimes M \to M, \eta \colon I \to M)$，满足：

$$
\mu \circ (\mathrm{id}_M \otimes \mu) \circ \alpha_{M,M,M} = \mu \circ (\mu \otimes \mathrm{id}_M), \qquad
\mu \circ (\eta \otimes \mathrm{id}_M) = \lambda_M, \qquad
\mu \circ (\mathrm{id}_M \otimes \eta) = \rho_M.
$$

现在取 $\mathcal{V} = \operatorname{End}(\mathcal{C})$ 为 $\mathcal{C}$ 上全体自函子与自然变换构成的范畴。以**函子复合** $\circ$ 作为张量积（其在自然变换上的双函子作用正是第 3 章的**水平复合**），以恒等自函子 $\mathrm{id}_{\mathcal{C}}$ 作为单位对象 $I$。因为函子复合严格满足结合律与单位律，结合子 $\alpha$ 与单位子 $\lambda, \rho$ 皆为恒等自然变换，故 $(\operatorname{End}(\mathcal{C}), \circ, \mathrm{id}_{\mathcal{C}})$ 是一个**严格幺半范畴**。于是，其中任意一个幺半群对象 $(T, \mu \colon T \circ T \Rightarrow T, \eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T)$ **恰好就是 $\mathcal{C}$ 上的一个单子**。

由此可见，“单子即自函子范畴中的幺半群”并非修辞比喻，而是以函子复合（及自然变换的水平复合）为张量积、以恒等自函子为单位对象时的精确代数刻画。

### 7.1.2 从伴随构造单子

> [!IMPORTANT] 定理 7.3（伴随诱导单子）
> 设 $F \colon \mathcal{C} \to \mathcal{D}$ 与 $U \colon \mathcal{D} \to \mathcal{C}$ 构成一对伴随函子 $F \dashv U$，其单位与余单位分别为 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow UF$ 和 $\varepsilon \colon FU \Rightarrow \mathrm{id}_{\mathcal{D}}$。则三元组
>
> $$
> T \coloneqq UF \colon \mathcal{C} \to \mathcal{C}, \qquad
> \eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow UF, \qquad
> \mu \coloneqq U\varepsilon F \colon UFUF \Rightarrow UF
> $$
>
> 构成范畴 $\mathcal{C}$ 上的一个单子。对偶地，$(K \coloneqq FU, \varepsilon, \delta \coloneqq F\eta U)$ 构成 $\mathcal{D}$ 上的一个余单子（见第 7.3 节）。

**证明.** 我们需要验证 $(UF, \eta, U\varepsilon F)$ 满足定义 7.1 的左右单位律和结合律。对任意对象 $X \in \mathcal{C}$：

1. **左单位律** $\mu_X \circ \eta_{TX} = \mathrm{id}_{TX}$：代入定义，左端为 $U\varepsilon_{FX} \circ \eta_{UFX}$。回忆伴随 $F \dashv U$ 的第二条三角恒等式为 $(U\varepsilon) \circ (\eta U) = \mathrm{id}_U$，将其在对象 $FX \in \mathcal{D}$ 处取值即得
  
$$
(U\varepsilon F)_X \circ (\eta UF)_X = U\varepsilon_{FX} \circ \eta_{U(FX)} = \mathrm{id}_{UFX} = \mathrm{id}_{TX}.
$$
2. **右单位律** $\mu_X \circ T\eta_X = \mathrm{id}_{TX}$：代入定义，左端为 $U\varepsilon_{FX} \circ UF\eta_X = U(\varepsilon_{FX} \circ F\eta_X)$。由伴随的第一条三角恒等式 $(\varepsilon F) \circ (F\eta) = \mathrm{id}_F$，括号内等于 $\mathrm{id}_{FX}$，再由 $U$ 的函子性得 $U(\mathrm{id}_{FX}) = \mathrm{id}_{UFX} = \mathrm{id}_{TX}$。
3. **结合律** $\mu_X \circ T\mu_X = \mu_X \circ \mu_{TX}$：写出两边在 $X$ 处的分量，我们需要验证下图交换：
  
```mermaid
flowchart LR
    n0_0["UFUFUFX"]
    n0_1["UFUFX"]
    n1_0["UFUFX"]
    n1_1["UFX"]
    n0_0 -->|"UF(Uε_FX)"| n0_1
    n0_0 -->|"Uε_FUFX"| n1_0
    n0_1 -->|"Uε_FX"| n1_1
    n1_0 -->|"Uε_FX"| n1_1
```

  考虑自然变换 $\varepsilon \colon FU \Rightarrow \mathrm{id}_{\mathcal{D}}$ 在态射 $\varepsilon_{FX} \colon FUFX \to FX$ 处的自然性方图：
  
```mermaid
flowchart LR
    n0_0["FUFUFX"]
    n0_1["FUFX"]
    n1_0["FUFX"]
    n1_1["FX"]
    n0_0 -->|"FU(ε_FX)"| n0_1
    n0_0 -->|"ε_FUFX"| n1_0
    n0_1 -->|"ε_FX"| n1_1
    n1_0 -->|"ε_FX"| n1_1
```

  该方图由 $\varepsilon$ 的自然性自动交换（实质上两条路径都等于水平复合 $\varepsilon * \varepsilon$ 在 $FX$ 处的分量）。对整个方图左施加函子 $U$，即得上面欲证的结合律方图。 $\blacksquare$

### 7.1.3 跨领域核心单子实例

#### 例 7.4（数学与计算中的经典单子）

1. **Maybe / 自由带基点集单子**：自由–遗忘伴随 $(-)^+ \dashv U \colon \mathbf{Set}_* \to \mathbf{Set}$ 诱导 $\mathbf{Set}$ 上的单子 $T(A) = A^+ \coloneqq A \sqcup \{*\}$。单位 $\eta_A \colon A \hookrightarrow A^+$ 是自然嵌入；乘法 $\mu_A \colon (A^+)^+ \to A^+$ 在 $A$ 上为恒等，并把两个新加的基点都坍缩到 $A^+$ 的唯一基点 $*$。在计算机科学中这就是处理可能失败计算的 `Maybe`（或 `Option`）单子。
2. **列表 / 自由幺半群单子**：伴随 $F \dashv U \colon \mathbf{Mon} \to \mathbf{Set}$ 诱导 $T(A) = \coprod_{n \ge 0} A^n$（有限列表或字符字集合）。$\eta_A(a) = [a]$ 生成单元素列表，$\mu_A \colon T^2 A \to TA$ 将“列表的列表”拼接展平（`concat`）。在“形式运算”的视角下，列表 $[x_1,\dots,x_n]$ 就是非交换形式乘积 $x_1\cdots x_n$，$\mu$ 就是“去掉内层括号”。类似地，自由阿贝尔群伴随诱导 $A \mapsto \mathbb{Z}[A]$，自由 $R$-模伴随诱导有限支撑形式 $R$-线性组合单子 $R[-]$。
3. **协变幂集单子与概率分布 / Giry 单子**：协变幂集函子 $\mathcal{P} \colon \mathbf{Set} \to \mathbf{Set}$（态射上取像集 $f_*$）以单点集 $\eta_A(a) = \{a\}$ 为单位，以并集 $\mu_A(\mathcal{A}) = \bigcup_{S \in \mathcal{A}} S$ 为乘法（去掉一层花括号）。更进一步，**有限支撑概率分布单子** $\mathcal{D} \colon \mathbf{Set} \to \mathbf{Set}$ 将集合 $X$ 映为 $X$ 上有限支撑概率测度的集合：单位 $\delta_X(x) = \delta_x$ 为 Dirac 确定性分布，乘法 $E_X \colon \mathcal{D}^2 X \to \mathcal{D} X$ 由全概率加权平均给出：
  
$$
E_X(\pi)(x) \coloneqq \sum_{p \in \mathcal{D} X} \pi(p)\, p(x).
$$

  想象口袋里有两枚硬币：一枚均匀（正反各 $1/2$），一枚双面为正（正为 $1$，反为 $0$）；先等概率随机抽一枚硬币再抛掷，这就定义了一个“分布上的分布” $\pi \in \mathcal{D}^2\{\text{正},\text{反}\}$，而乘法 $E$ 算出的正是总分布 $(3/4\text{ 正}, 1/4\text{ 反})$。将其推广到可测空间范畴 $\mathbf{Meas}$ 并用积分 $E(\pi)(A) = \int_{\operatorname{Prob}(X)} p(A)\,d\pi(p)$ 替换求和，便得到著名的 **Giry 单子**。
4. **Writer（日志/作用）单子与 State（状态）单子**：固定一个加法幺半群 $(M, +, 0)$，函子 $T_M(X) = X \times M$ 以 $\eta_X(x) = (x,0)$、$\mu_X(x,m,n) = (x, m+n)$ 构成单子，单子律直接归结于 $M$ 的幺半群律。另一方面，在 $\mathbf{Set}$（或任意笛卡尔闭范畴）中，固定状态对象 $S$，伴随 $S \times - \dashv (-)^S$ 通过定理 7.3 直接生成**状态单子**（State monad） $T(A) = (S \times A)^S$。
5. **续延单子、双对偶与 Stone–\v{C}ech 超滤子单子**：对任意固定集合 $S$，逆变伴随 $S^{(-)} \dashv S^{(-)} \colon \mathbf{Set}^{\mathrm{op}} \to \mathbf{Set}$ 诱导**续延单子**（continuation monad） $A \mapsto S^{S^A}$；当 $S = \Omega = \{0,1\}$ 时得双幂集单子 $\mathcal{P}^2$，将其限制在超滤子上即得紧 Hausdorff 空间伴随 $\mathbf{Set} \rightleftarrows \mathbf{Top} \rightleftarrows \mathbf{cHaus}$ 诱导的**超滤子单子** $\beta$；在 $\mathbf{Vect}_k$ 中以基域 $k$ 替代 $S$ 得双对偶单子 $(-)^{**}$。
6. **偏序集上的单子 = 闭包算子**：在偏序集 $(P, \le)$ 上，单子是一个保序映射 $T \colon P \to P$，满足扩张性 $p \le Tp$ 与 $T^2 p \le Tp$；由保序与反对称性立得幂等性 $T^2 p = Tp$，即**Moore 闭包算子**（如拓扑闭包 $A \mapsto \overline{A}$、欧氏空间凸包、向量空间线性张成）。推而广之，一般范畴中若 $\mu \colon T^2 \Rightarrow T$ 为自然同构，则称 $T$ 为**幂等单子**（如度量空间 Cauchy 完备化、群的阿贝尔化）。

## 7.2 从单子重构伴随：Kleisli 范畴与 Eilenberg–Moore 范畴

由定理 7.3，每个伴随都投下一个单子。一个自然而深刻的问题随之而来：**反之，任意给定一个单子 $(T, \eta, \mu)$（例如协变幂集单子或 Giry 单子），是否总存在某个伴随诱导它？** 答案不仅是肯定的，而且在所有诱导 $(T,\eta,\mu)$ 的伴随所构成的范畴中，存在一个**最紧凑的始解**（Kleisli 伴随）和一个**最完备的终解**（Eilenberg–Moore 伴随）。

### 7.2.1 Kleisli 范畴：广义映射与效应复合的舞台

> [!NOTE] 定义 7.5（Kleisli 范畴）
> 设 $(T, \eta, \mu)$ 为范畴 $\mathcal{C}$ 上的单子。其 **Kleisli 范畴** $\mathcal{C}_T$ 定义如下：
>
> - 对象与 $\mathcal{C}$ 相同：$\operatorname{Ob}(\mathcal{C}_T) \coloneqq \operatorname{Ob}(\mathcal{C})$；
> - 从 $A$ 到 $B$ 的态射（称为 **Kleisli 态射**，记作 $A \rightsquigarrow B$）是 $\mathcal{C}$ 中的态射 $f \colon A \to TB$；
> - 对象 $A$ 上的恒等态射由单子单位给出：$\mathrm{id}^{\mathrm{kl}}_A \coloneqq \eta_A \colon A \to TA$；
> - 两个 Kleisli 态射 $f \colon A \to TB$ 与 $g \colon B \to TC$ 的 **Kleisli 复合** $g \circ_{\mathrm{kl}} f \colon A \to TC$ 定义为：
>
> ```mermaid
flowchart LR
    n0_0["A"]
    n0_1["TB"]
    n0_2["T^2 C"]
    n0_3["TC."]
    n0_0 -->|"f"| n0_1
    n0_1 -->|"Tg"| n0_2
    n0_2 -->|"μ_C"| n0_3
```

> [!IMPORTANT] 命题 7.6（Kleisli 伴随定理）
> $\mathcal{C}_T$ 构成一个范畴，且存在一对伴随函子 $F_T \dashv U_T$：
>
> $$
> F_T \colon \mathcal{C} \to \mathcal{C}_T, \quad X \mapsto X,\quad (f \colon X \to Y) \mapsto (\eta_Y \circ f \colon X \to TY),
> $$
>
>
> $$
> U_T \colon \mathcal{C}_T \to \mathcal{C}, \quad Y \mapsto TY,\quad (k \colon X \to TY) \mapsto (\mu_Y \circ Tk \colon TX \to TY),
> $$
>
> 该伴随诱导的 $\mathcal{C}$ 上单子恰好就是 $(T, \eta, \mu)$。

**证明.** 首先检验 $\mathcal{C}_T$ 的范畴公理。对任意 $k \colon X \to TY$：

$$
\begin{aligned}
\eta_Y \circ_{\mathrm{kl}} k &= \mu_Y \circ T(\eta_Y) \circ k = \mathrm{id}_{TY} \circ k = k && \text{（右单位律）}, \\
k \circ_{\mathrm{kl}} \eta_X &= \mu_Y \circ Tk \circ \eta_X = \mu_Y \circ \eta_{TY} \circ k = \mathrm{id}_{TY} \circ k = k && \text{（$\eta$ 的自然性与左单位律）}.
\end{aligned}
$$

对三个可复合的 Kleisli 态射 $\ell \colon W \to TX$、$k \colon X \to TY$、$h \colon Y \to TZ$，对态射 $h \colon Y \to TZ$ 应用自然变换 $\mu \colon T^2 \Rightarrow T$ 的自然性得 $Th \circ \mu_Y = \mu_{TZ} \circ T^2 h$，再结合单子结合律 $\mu_Z \circ \mu_{TZ} = \mu_Z \circ T\mu_Z$ 与 $T$ 的函子性，有：

$$
\begin{aligned}
h \circ_{\mathrm{kl}} (k \circ_{\mathrm{kl}} \ell)
&= \mu_Z \circ Th \circ \mu_Y \circ Tk \circ \ell \\
&= \mu_Z \circ \mu_{TZ} \circ T^2 h \circ Tk \circ \ell && \text{（$\mu$ 自然性）} \\
&= \mu_Z \circ T\mu_Z \circ T^2 h \circ Tk \circ \ell && \text{（单子结合律）} \\
&= \mu_Z \circ T(\mu_Z \circ Th \circ k) \circ \ell = (h \circ_{\mathrm{kl}} k) \circ_{\mathrm{kl}} \ell.
\end{aligned}
$$

可见，单子的三条公理恰好等价于 Kleisli 范畴的结合律与单位律。

接着验证函子性与伴随。容易验证 $U_T F_T(X) = TX$，且对 $f \colon X \to Y$ 有 $U_T F_T(f) = \mu_Y \circ T(\eta_Y \circ f) = (\mu_Y \circ T\eta_Y) \circ Tf = Tf$，故 $U_T F_T = T$。而由 Kleisli 态射的定义本身，立刻有双射

$$
\mathcal{C}_T(F_T X, Y) = \mathcal{C}_T(X, Y) = \mathcal{C}(X, TY) = \mathcal{C}(X, U_T Y).
$$

检验自然性：对 $g \colon W \to X$ 与 $k \colon X \to TY$，

$$
k \circ_{\mathrm{kl}} F_T(g) = \mu_Y \circ Tk \circ \eta_X \circ g = \mu_Y \circ \eta_{TY} \circ k \circ g = k \circ g;
$$

对 $h \colon Y \to TZ$（视作 $\mathcal{C}_T$ 中 $Y \rightsquigarrow Z$），$h \circ_{\mathrm{kl}} k = \mu_Z \circ Th \circ k = U_T(h) \circ k$。故双射对 $X, Y$ 均自然，确立 $F_T \dashv U_T$。该伴随的单位正是 $\mathrm{id}^{\mathrm{kl}}_X = \eta_X$；其于 $Y \in \mathcal{C}_T$ 处的余单位 $\varepsilon_Y \colon F_T U_T Y = TY \rightsquigarrow Y$ 对应于 $\mathrm{id}_{TY} \in \mathcal{C}(TY, TY)$，从而诱导的单子乘法为 $U_T(\varepsilon_{F_T X}) = U_T(\mathrm{id}_{TX}) = \mu_X \circ T(\mathrm{id}_{TX}) = \mu_X$。 $\blacksquare$

#### 例 7.7（Kleisli 范畴的典型实例）

- Maybe 单子 $(-)^+$ 的 Kleisli 范畴正是**集合与偏函数范畴** $\mathbf{Set}_\partial$；
- 协变幂集单子 $\mathcal{P}$ 的 Kleisli 范畴恰好是**集合与二元关系范畴** $\mathbf{Rel}$，其 Kleisli 复合正是标准的关系合成；
- 概率分布单子 $\mathcal{D}$ 的 Kleisli 态射是随机转移矩阵 $p(y \mid x)$，其 Kleisli 复合给出概率论中的 **Chapman–Kolmogorov 方程**：
  
$$
(h \circ_{\mathrm{kl}} k)_x(z) = \sum_{y \in Y} h(y)(z)\, k(x)(y), \qquad \text{即}\quad p(z \mid x) = \sum_{y \in Y} p(z \mid y)\, p(y \mid x);
$$

  相应地，Giry 单子的 Kleisli 范畴就是可测空间与 Markov 核的范畴，其有限自态射即离散时间 Markov 链。
- 状态单子 $(S \times -)^S$ 的 Kleisli 态射 $A \to (S \times B)^S$ 经由伴随转置等价于 $A \times S \to B \times S$：读入输入与当前状态，返回输出与更新后的状态。

### 7.2.2 Eilenberg–Moore 范畴：单子的代数

如果说 Kleisli 范畴关注“带修饰的广义映射”，那么 Eilenberg–Moore 范畴则回答另一个核心问题：**哪些对象上能够把 $T$ 所构造的形式表达式真正“求值”回来？** **仿射空间**（affine space）提供了一个典型的几何引例：仿射空间是“忘记了原点的向量空间”，它不具有一般线性组合，但任意满足 $\sum \lambda_i = 1$ 的形式仿射组合 $\sum \lambda_i a_i \in \mathrm{Aff}_k(A)$ 都可以唯一求值回 $A$ 中；求值映射 $\mathrm{ev}_A \colon \mathrm{Aff}_k(A) \to A$ 需满足单点组合 $1 \cdot a$ 求值为 $a$，且“仿射组合的仿射组合”先分配展开再求值与先分别求值再组合结果一致。抽象出来，这就是 $T$-代数的全部内容。

> [!NOTE] 定义 7.8（Eilenberg–Moore 范畴（$T$-代数范畴））
> 设 $(T, \eta, \mu)$ 为 $\mathcal{C}$ 上的单子。其 **Eilenberg–Moore 范畴**（或 **$T$-代数范畴**）记作 $\mathcal{C}^T$：
>
> - 对象是二元组 $(A, a)$（称为 **$T$-代数**），其中 $A \in \mathcal{C}$ 称为载体，$a \colon TA \to A$ 称为**结构映射（求值映射）**，满足如下单位三角与结合方图交换：
>
> ```mermaid
flowchart LR
    n0_0["A"]
    n0_1["TA"]
    n1_1["A   \endtikzcd    \qquad    \begintikzcd[column sep=2.2em, row sep=2.0em]   T^2 A"]
    n1_2["TA"]
    n2_0["TA"]
    n2_1["A"]
    n2_2["·"]
    n0_0 -->|"η_A"| n0_1
    n0_0 -->|"id_A"| n1_1
    n0_1 -->|"a"| n1_1
    n1_1 -->|"Ta"| n1_2
    n1_1 -->|"μ_A"| n2_1
    n1_2 -->|"a"| n2_2
    n2_0 -->|"a"| n2_1
```
> - 从 $(A, a)$ 到 $(B, b)$ 的态射（**$T$-代数同态**）是 $\mathcal{C}$ 中满足 $f \circ a = b \circ Tf$ 的态射 $f \colon A \to B$：
>
> ```mermaid
flowchart LR
    n0_0["TA"]
    n0_1["TB"]
    n1_0["A"]
    n1_1["B"]
    n0_0 -->|"Tf"| n0_1
    n0_0 -->|"a"| n1_0
    n0_1 -->|"b"| n1_1
    n1_0 -->|"f"| n1_1
```
>
> 特别地，对任意对象 $X \in \mathcal{C}$，二元组 $(TX, \mu_X \colon T^2 X \to TX)$ 由单子公理自动成为一个 $T$-代数，称为 $X$ 上的**自由 $T$-代数**（free $T$-algebra）。

#### 例 7.9（常见单子的 Eilenberg–Moore 代数）

- **Maybe 单子 $(-)^+$**：结构映射 $a \colon A \sqcup \{*\} \to A$ 在 $A$ 上必须是恒等（单位律），唯一自由度是指定基点 $a(*) \in A$，且结合律自动成立。故 $\mathbf{Set}^{(-)^+} \cong \mathbf{Set}_*$（带基点集范畴）。
- **自由幺半群（列表）单子 $T(A) = \coprod_{n \ge 0} A^n$**：$a \colon \coprod_{n\ge 0} A^n \to A$ 的 $0$-元分量 $a_0 \colon 1 \to A$ 选出单位元，$2$-元分量 $a_2 \colon A^2 \to A$ 给出二元乘法，结合方图迫使 $a_2(a_2(x,y),z) = a_3(x,y,z) = a_2(x,a_2(y,z))$ 并验证单位律。故 $\mathbf{Set}^T \cong \mathbf{Mon}$。类似地，自由阿贝尔群单子的代数范畴同构于 $\mathbf{Ab}$，$\mathbf{Ab}$ 上单子 $R \otimes_{\mathbb{Z}} -$ 的代数范畴同构于左 $R$-模范畴 ${}_R\mathbf{Mod}$。
- **Writer（作用）单子 $T_M(A) = M \times A$**：结构映射 $e \colon M \times A \to A$ 记作 $(m,a) \mapsto m \cdot a$，两条代数公理正好写成 $1 \cdot a = a$ 与 $(mn) \cdot a = m \cdot (n \cdot a)$，因此 $\mathbf{Set}^{T_M}$ 恰好是**$M$-集合（带幺半群作用的集合）与等变映射的范畴** $\operatorname{Fun}(\mathbf{B}M, \mathbf{Set})$。
- **概率分布单子 $\mathcal{D}$**：其代数是可以实际计算有限加权平均的**凸空间**（如闭区间 $[0,1]$ 或向量空间中的任意凸子集，自由代数 $\mathcal{D} X$ 则是以 $X$ 为顶点的单纯形）。
- **拓扑闭包算子（偏序单子）**：$\overline{A} \subseteq A$ 即 $A = \overline{A}$，故其代数恰好是拓扑空间中的**闭集**。

> [!IMPORTANT] 命题 7.10（Eilenberg–Moore 伴随定理）
> 对任意单子 $(T, \eta, \mu)$，定义自由函子 $F^T \colon \mathcal{C} \to \mathcal{C}^T$ 为 $F^T(X) = (TX, \mu_X)$、$F^T(f) = Tf$，以及遗忘函子 $U^T \colon \mathcal{C}^T \to \mathcal{C}$ 为 $U^T(A, a) = A$、$U^T(f) = f$。则 $F^T \dashv U^T$，且该伴随诱导的 $\mathcal{C}$ 上单子恰好是 $(T, \eta, \mu)$。

**证明.** 首先，$F^T(f) = Tf$ 确为代数同态，因为 $\mu$ 的自然性给出 $Tf \circ \mu_X = \mu_Y \circ T^2 f$。显然 $U^T F^T = T$。我们通过单位与余单位直接确立伴随：

- 取伴随单位为单子单位 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T = U^T F^T$；
- 对任意 $T$-代数 $(A, a)$，注意 $F^T U^T(A, a) = (TA, \mu_A)$，定义余单位分量 $\varepsilon_{(A,a)} \coloneqq a \colon (TA, \mu_A) \to (A, a)$。它是一个 $T$-代数同态（正是定义 7.8 中的结合方图 $a \circ \mu_A = a \circ Ta$），且对任意代数同态 $f \colon (A,a) \to (B,b)$，$f \circ a = b \circ Tf$ 正保证了 $\varepsilon \colon F^T U^T \Rightarrow \mathrm{id}_{\mathcal{C}^T}$ 的自然性。

验证两条三角恒等式：

1. 对 $X \in \mathcal{C}$，$\varepsilon_{F^T X} \circ F^T \eta_X = \mu_X \circ T\eta_X = \mathrm{id}_{TX} = \mathrm{id}_{F^T X}$（单子右单位律）；
2. 对 $(A,a) \in \mathcal{C}^T$，$U^T \varepsilon_{(A,a)} \circ \eta_{U^T(A,a)} = a \circ \eta_A = \mathrm{id}_A = \mathrm{id}_{U^T(A,a)}$（$T$-代数的单位律）。

最后，诱导单子的乘法在 $X$ 处的分量为 $U^T(\varepsilon_{F^T X}) = U^T(\mu_X) = \mu_X$，故所诱导单子严格等于 $(T, \eta, \mu)$。 $\blacksquare$

### 7.2.3 伴随分解的万有性：Kleisli 始，Eilenberg–Moore 终

设 $\mathbf{Adj}_T$ 是由所有诱导 $\mathcal{C}$ 上同一单子 $(T, \eta, \mu)$ 的伴随 $F \dashv U \colon \mathcal{D} \to \mathcal{C}$ 组成的范畴，态射是满足 $KF = F'$ 与 $U'K = U$ 的严格伴随比较函子 $K \colon \mathcal{D} \to \mathcal{D}'$。

> [!IMPORTANT] 定理 7.11（比较函子的万有性）
> 在范畴 $\mathbf{Adj}_T$ 中，Kleisli 伴随 $F_T \dashv U_T$ 是**始对象**，Eilenberg–Moore 伴随 $F^T \dashv U^T$ 是**终对象**。即对任意诱导 $(T, \eta, \mu)$ 的伴随 $F \dashv U \colon \mathcal{D} \to \mathcal{C}$（余单位为 $\varepsilon$），存在唯一的比较函子 $J \colon \mathcal{C}_T \to \mathcal{D}$ 与 $K \colon \mathcal{D} \to \mathcal{C}^T$ 使得下图交换：
>
> ```mermaid
flowchart LR
    n0_0["C_T"]
    n0_1["D"]
    n0_2["C^T"]
    n1_1["C"]
    n0_0 -->|"J"| n0_1
    n0_0 -->|"U_T"| n1_1
    n0_1 -->|"K"| n0_2
    n0_1 -->|"U"| n1_1
    n0_2 -->|"U^T"| n1_1
    n1_1 -->|"F_T"| n0_0
    n1_1 -->|"F"| n0_1
    n1_1 -->|"F^T"| n0_2
```
>
> 此外，复合比较函子 $K \circ J \colon \mathcal{C}_T \to \mathcal{C}^T$ 是**全忠实嵌入**，其本质像恰好由全体自由 $T$-代数构成。

**证明.** (1) **构造与唯一性**（Kleisli 端）：条件 $J F_T = F$ 迫使对象上必有 $JX = FX$。对任意 Kleisli 态射 $f \colon X \to TY = UFY$，因严格伴随态射须保持伴随转置，且 $f$ 在 $F_T \dashv U_T$ 中本身是 $f \colon X \to U_T Y$ 的转置，故被迫令 $Jf$ 为 $f$ 在 $F \dashv U$ 下的转置：

$$
Jf \coloneqq \varepsilon_{FY} \circ Ff \colon FX \to FUFY \to FY.
$$

验证 $J$ 保持复合：对 $f \colon X \to UFY$ 与 $g \colon Y \to UFZ$，因 $U\varepsilon F = \mu$，有

$$
J(g \circ_{\mathrm{kl}} f) = \varepsilon_{FZ} \circ F(U\varepsilon_{FZ} \circ UFg \circ f)
= \varepsilon_{FZ} \circ FU\varepsilon_{FZ} \circ FUFg \circ Ff.
$$

对态射 $\varepsilon_{FZ} \circ Fg \colon FY \to FZ$ 应用 $\varepsilon \colon FU \Rightarrow \mathrm{id}_{\mathcal{D}}$ 的自然性得 $\varepsilon_{FZ} \circ FU(\varepsilon_{FZ} \circ Fg) = (\varepsilon_{FZ} \circ Fg) \circ \varepsilon_{FY}$，代入上式立得 $J(g \circ_{\mathrm{kl}} f) = (\varepsilon_{FZ} \circ Fg) \circ (\varepsilon_{FY} \circ Ff) = Jg \circ Jf$。显然 $J(\eta_X) = \varepsilon_{FX} \circ F\eta_X = \mathrm{id}_{FX}$，且 $UJ(f) = U\varepsilon_{FY} \circ UFf = \mu_Y \circ Tf = U_T(f)$，$JF_T(h) = \varepsilon_{FY} \circ F(\eta_Y \circ h) = Fh$。

(2) **构造与唯一性**（Eilenberg–Moore 端）：条件 $U^T K = U$ 要求对每个 $D \in \mathcal{D}$，$KD = (UD, a_D)$ 须赋予 $UD$ 一个 $T$-代数结构。因 $K$ 保持余单位（即 $K\varepsilon = \varepsilon^T K$），而 $\varepsilon^T_{(UD, a_D)}$ 的底层态射正是 $a_D$，故唯一可能的选择是

$$
KD \coloneqq (UD, U\varepsilon_D \colon UFUD \to UD), \qquad K(h \colon D \to D') \coloneqq Uh.
$$

由第二三角恒等式 $U\varepsilon_D \circ \eta_{UD} = \mathrm{id}_{UD}$ 满足代数单位律；对 $\varepsilon_D$ 施加 $\varepsilon$ 的自然性并左乘 $U$ 得 $U\varepsilon_D \circ UFU\varepsilon_D = U\varepsilon_D \circ U\varepsilon_{FUD} = U\varepsilon_D \circ \mu_{UD}$，满足代数结合律。由 $\varepsilon$ 的自然性，$Uh$ 确为代数同态，且 $KF(X) = (UFX, U\varepsilon_{FX}) = (TX, \mu_X) = F^T(X)$。

(3) **全忠实性**：特别取 $\mathcal{D} = \mathcal{C}_T$，比较函子 $\Phi \coloneqq K \circ J \colon \mathcal{C}_T \to \mathcal{C}^T$ 将 $X$ 映为自由代数 $(TX, \mu_X)$。对任意 $X, Y \in \mathcal{C}$，映射 $\Phi_{X,Y} \colon \mathcal{C}_T(X, Y) \to \mathcal{C}^T((TX, \mu_X), (TY, \mu_Y))$ 与伴随转置双射 $\mathcal{C}_T(X, Y) \cong \mathcal{C}(X, TY) \cong \mathcal{C}^T(F^T X, (TY, \mu_Y))$ 交换，因此 $\Phi_{X,Y}$ 是双射，即 $\Phi$ 全忠实。 $\blacksquare$

由此立刻可见：Kleisli 范畴与 Eilenberg–Moore 范畴等价，当且仅当所有 $T$-代数都是自由代数——例如域 $k$ 上每个向量空间都有基（都是自由模），于是自由向量空间单子的 Kleisli 范畴与 $\mathbf{Vect}_k$ 等价；又如 Maybe 单子的 Kleisli 范畴 $\mathbf{Set}_\partial$ 与其代数范畴 $\mathbf{Set}_*$ 等价。

### 7.2.4 单子性与 Beck 单子性定理概览

若伴随 $F \dashv U \colon \mathcal{D} \to \mathcal{C}$ 的比较函子 $K \colon \mathcal{D} \to \mathcal{C}^T$ 是**范畴等价**（或同构），则称右伴随 $U$ 是**单子性的**（monadic）（或严格单子性的）。这意味着 $\mathcal{D}$ 完全可以视作 $\mathcal{C}$ 上某种广义代数理论的模型范畴。如何不手算整个 $\mathcal{C}^T$ 就直接判别 $U$ 是否单子性？关键在于观察到任意 $T$-代数 $(A, a)$ 都有一个典范的“自由代数商展示”：

```mermaid
flowchart LR
    n0_0["(T^2 A, μ_TA)"]
    n0_1["(TA, μ_A)"]
    n0_2["(A, a)"]
    n0_0 -->|"μ_A"| n0_1
    n0_0 -->|"Ta"| n0_1
    n0_1 -->|"a"| n0_2
```

在底层范畴 $\mathcal{C}$ 中，这个叉图不仅是一个余等化子，而且带有一组截面（$\eta_A \colon A \to TA$ 与 $\eta_{TA} \colon TA \to T^2 A$）构成**分裂余等化子**（split coequalizer）：即形如 $f, g \colon x \rightrightarrows y$ 与 $h \colon y \to z$ 附带截面 $s \colon z \to y$、$t \colon y \to x$ 满足 $hf=hg$、$hs=\mathrm{id}_z$、$gt=\mathrm{id}_y$、$ft=sh$ 的图。分裂余等化子是**绝对余极限**——任何函子都保持它。

若 $\mathcal{D}$ 中平行对 $f, g \colon X \rightrightarrows Y$ 在 $U$ 下的像在 $\mathcal{C}$ 中可扩充为分裂余等化子，称 $(f,g)$ 为 **$U$-分裂对**。下述定理给出了判断右伴随是否为单子性的充要条件：

> [!IMPORTANT] 定理 7.12（Beck 单子性定理）
> 右伴随函子 $U \colon \mathcal{D} \to \mathcal{C}$ 是单子性的（相应地，严格单子性的），当且仅当 $U$ **创造（相应地，严格创造）所有 $U$-分裂对的余等化子**。

**证明核心思路.** 必要性由 $U^T \colon \mathcal{C}^T \to \mathcal{C}$ 严格创造 $U^T$-分裂对余等化子这一事实经等价 $K$ 传递即得：由于 $T$ 保持 $\mathcal{C}$ 中的分裂余等化子 $A \rightrightarrows B \xrightarrow{h} C$，故 $Th$ 仍是 $Tf, Tg$ 的余等化子，从而由 $h \circ b$ 的万有性唯一诱导出 $C$ 上的代数结构映射 $c \colon TC \to C$。

充分性：假设 $U$ 创造 $U$-分裂对余等化子，欲构造比较函子 $K \colon \mathcal{D} \to \mathcal{C}^T$ 的拟逆 $L \colon \mathcal{C}^T \to \mathcal{D}$。对任意 $T$-代数 $(A, a)$，它在 $\mathcal{C}^T$ 中表现为平行对 $(Ta, \mu_A)$ 的典范余等化子；据此我们在 $\mathcal{D}$ 中统一考察平行对 $Fa, \varepsilon_{FA} \colon FUFA \rightrightarrows FA$。该对经 $U$ 映出后恰为 $\mathcal{C}$ 中以 $a \colon TA \to A$ 为分裂余等化子的 $U$-分裂对 $(Ta, \mu_A)$，故按假设它在 $\mathcal{D}$ 中存在余等化子。为每个 $(A, a)$ 选定这样一个余等化子对象并统一记为 $L(A, a)$，再由余等化子的泛性质唯一诱导 $L$ 对代数同态的作用；特别在自由代数 $(TA, \mu_A)$ 处，由于 $F\mu_A, \varepsilon_{FTA} \rightrightarrows FTA \xrightarrow{\varepsilon_{FA}} FA$ 本身已是 $\mathcal{D}$ 中的分裂余等化子，自动有自然同构 $L(TA, \mu_A) \cong FA$。由于 $U$ 创造该余等化子，故 $UL(A, a) \cong A$ 且代数结构相容，从而得到自然同构 $KL \cong \mathrm{id}_{\mathcal{C}^T}$；另一方面，对任意 $D \in \mathcal{D}$，典范图 $FUFUD \rightrightarrows FUD \xrightarrow{\varepsilon_D} D$ 经 $U$ 后为分裂余等化子，故 $\varepsilon_D$ 自身已是 $(FU\varepsilon_D, \varepsilon_{FUD})$ 的余等化子，由此诱导自然同构 $LK \cong \mathrm{id}_{\mathcal{D}}$。若 $U$ 严格创造 $U$-分裂对余等化子，则按提升的唯一性，上述两个同构均升级为严格等式 $KL = \mathrm{id}_{\mathcal{C}^T}$ 与 $LK = \mathrm{id}_{\mathcal{D}}$。 $\blacksquare$

凭借 Beck 定理，我们可以统一证明 $\mathbf{Mon}, \mathbf{Grp}, \mathbf{Ab}, \mathbf{Ring}, {}_R\mathbf{Mod}, \mathbf{Vect}_k, \mathbf{Set}_*$ 在 $\mathbf{Set}$ 上皆为单子性的；进一步地，利用 Kuratowski 闭包公理与紧 Hausdorff 空间连续映射必为闭映射的性质，可以证明遗忘函子 $U \colon \mathbf{cHaus} \to \mathbf{Set}$ 也是单子性的（其单子正是超滤子单子 $\beta$）。这表明**紧 Hausdorff 拓扑空间可视为一种带有无穷元运算的代数结构**。相反，拓扑空间遗忘函子 $\mathbf{Top} \to \mathbf{Set}$ 和域范畴（甚至没有左伴随）都不是单子性的。

在实际验证单子性时，直接检验任意 $U$-分裂对的余等化子有时略显繁复。注意到定理 7.12 的证明只用到了典范自由展示 $(Ta, \mu_A)$ 与 $(Fa, \varepsilon_{FA})$ 的余等化子，而它们都自动拥有公共截面（$T\eta_A$ 与 $F\eta_A$）。称平行对 $f, g \colon X \rightrightarrows Y$ 为**自反平行对**（reflexive pair），若存在公共截面 $r \colon Y \to X$ 使 $f \circ r = \mathrm{id}_Y = g \circ r$；其余等化子称为**自反余等化子**（reflexive coequalizer）。由此可得到更易检验的充分判据：

> [!IMPORTANT] 定理 7.13（粗单子性定理（Crude Monadicity Theorem））
> 设 $U \colon \mathcal{D} \to \mathcal{C}$ 存在左伴随 $F \dashv U$，并且满足下列三条条件：
>
> 1. $U$ **反映同构**（即 $U$ 是保守函子：若 $U(h)$ 同构，则 $h$ 同构）；
> 2. $\mathcal{D}$ 存在所有自反平行对的余等化子；
> 3. $U$ 保持 $\mathcal{D}$ 中的所有自反余等化子。
>
> 则 $U$ 是单子性的。

**证明要点.** 对任意 $T$-代数 $(A, a)$，平行对 $Fa, \varepsilon_{FA} \colon FUFA \rightrightarrows FA$ 是自反平行对（公共截面为 $F\eta_A \colon FA \to FUFA$，因为 $Fa \circ F\eta_A = F(a \circ \eta_A) = \mathrm{id}_{FA}$ 且 $\varepsilon_{FA} \circ F\eta_A = \mathrm{id}_{FA}$）。按条件 (2)，该对在 $\mathcal{D}$ 中存在余等化子 $L(A, a)$；按条件 (3)，$U$ 保持此余等化子，而 $U(Fa, \varepsilon_{FA}) = (Ta, \mu_A)$ 在 $\mathcal{C}$ 中恰以 $a \colon TA \to A$ 为分裂余等化子，故自然诱导出同构 $KL(A, a) \cong (A, a)$。另一方面，对任意 $D \in \mathcal{D}$，典范对 $FUFUD \rightrightarrows FUD$ 亦为自反平行对，比较态射 $LKD \to D$ 经 $U$ 映射后为同构；由条件 (1) 推知 $LKD \xrightarrow{\cong} D$，故 $K \colon \mathcal{D} \simeq \mathcal{C}^T$ 为等价。 $\blacksquare$

在正则范畴（第 14 章）语境中，由于余等化子皆为正则满态射，上述条件常配以“$U$ 将正则满态射映为满态射并保持其核对余等化子”使用。需要留意：粗单子性定理仅为**充分非必要**条件——精确 Beck 定理（定理 7.12）严格更强。例如遗忘函子 $U \colon \mathbf{cHaus} \to \mathbf{Set}$ 是单子性的，但它并不保持所有自反余等化子（$\mathbf{cHaus}$ 中自反平行对生成的等价关系——特别是其传递闭包——未必在 $X \times X$ 中闭，余等化子需进一步取闭等价关系，故底层集合严格小于集合论商集）。

### 7.2.5 强单子、交换单子与计算效应语义

在计算机科学的程序语义中，表达式几乎总是在带有自由变元的**语境** $\Gamma$ 下求值。若单子 $T$ 仅作用于单一类型 $A \mapsto TA$，则 Kleisli 态射 $\Gamma \to TA$ 只能串行传递单一输出，无法在绑定新变量时同时保留外层环境 $\Gamma$。为解释带环境的 `let x = e1 in e2`，需要为单子配备**张量强度**。

> [!NOTE] 定义 7.14（强单子与交换单子）
> 设 $(\mathcal{C}, \otimes, I, \alpha, \lambda, \rho, \gamma)$ 为对称幺半范畴（典型情形为笛卡尔积范畴 $(\mathcal{C}, \times, 1)$）。
>
> 1. **强单子**（strong monad）是单子 $(T, \eta, \mu)$ 连同自然变换族（**张量强度**，tensorial strength）
>
> $$
> t_{A, B} \colon A \otimes TB \longrightarrow T(A \otimes B),
> $$
>
>   满足四条相干公理：单位相容 $T\lambda_B \circ t_{I, B} = \lambda_{TB}$、结合相容 $T\alpha_{A,B,C} \circ t_{A \otimes B, C} = t_{A, B \otimes C} \circ (\mathrm{id}_A \otimes t_{B, C}) \circ \alpha_{A, B, TC}$、与单子单位相容 $t_{A, B} \circ (\mathrm{id}_A \otimes \eta_B) = \eta_{A \otimes B}$，以及与单子乘法相容：
>
> $$
> t_{A, B} \circ (\mathrm{id}_A \otimes \mu_B) \;=\; \mu_{A \otimes B} \circ T(t_{A, B}) \circ t_{A, TB}.
> $$
> 2. 借助对称编织 $\gamma$ 定义**余强度** $t'_{A, B} \coloneqq T(\gamma_{B, A}) \circ t_{B, A} \circ \gamma_{TA, B} \colon TA \otimes B \to T(A \otimes B)$，由此可沿左右两种顺序将两项带效应计算合并为 $TA \otimes TB \to T(A \otimes B)$：
>
> $$
> \begin{aligned}
> \psi^{\ell}_{A, B} &\coloneqq \mu_{A \otimes B} \circ T(t_{A, B}) \circ t'_{A, TB}, \\
>     \psi^{r}_{A, B} &\coloneqq \mu_{A \otimes B} \circ T(t'_{A, B}) \circ t_{TA, B}.
> \end{aligned}
> $$
>
>   若恒有 $\psi^{\ell}_{A, B} = \psi^{r}_{A, B}$，则称 $(T, t)$ 为**交换单子**（commutative monad）。

> **注 7.15（Moggi 计算 $\lambda_c$-演算与效应求值顺序）**：
在 Moggi 的计算 $\lambda_c$-演算语义中，带语境的效应程序 $\Gamma \vdash e : A$ 解释为 Kleisli 态射 $[\![ e ]\!] \colon [\![ \Gamma ]\!] \to T[\![ A ]\!]$。给定 $\Gamma \vdash e_1 : A$ 与 $\Gamma, x : A \vdash e_2 : B$，求值 $\mathtt{let}\ x = e_1\ \mathtt{in}\ e_2$ 恰由张量强度与单子乘法串联而成：

$$
\Gamma \xrightarrow{\langle \mathrm{id}_\Gamma, [\![ e_1 ]\!] \rangle} \Gamma \times TA
  \xrightarrow{t_{\Gamma, A}} T(\Gamma \times A)
  \xrightarrow{T[\![ e_2 ]\!]} T^2 B
  \xrightarrow{\mu_B} TB.
$$

在 $\mathbf{Set}$（及理想化 $\mathbf{Hask}$）中，每个自函子自动携带唯一强度 $t_{A, B}(a, tb) = T(\lambda b.\, (a, b))(tb)$，但在一般非良点笛卡尔闭范畴中强度是实质额外结构。交换单子恰好等价于对称 Lax 幺半单子（见第 12 章）：`Maybe`、`Reader`、交换幺半群上的 `Writer` 以及概率分布单子 $\mathcal{D}$ 与 Giry 单子都是**交换单子**（对 $\mathcal{D}$ 而言，$\psi^{\ell} = \psi^{r}$ 正是乘积测度的 Fubini 定理，表明独立随机采样可交换顺序）；相反，状态单子 `State`、列表单子 `List` 与非交换日志单子均为**非交换单子**，$\psi^{\ell} \neq \psi^{r}$ 精确刻画了“先算左侧副作用还是先算右侧副作用”的求值顺序差异。

## 7.3 余单子与余代数：上下文计算与动力系统

依据范畴对偶原理，将单子的全部箭头反向，即可直接得到余单子（comonad）的完整理论。

> [!NOTE] 定义 7.16（余单子、余 Kleisli 态射与余代数）
> 范畴 $\mathcal{C}$ 上的**余单子**（comonad）是 $\mathcal{C}^{\mathrm{op}}$ 上的单子，即三元组 $(W, \varepsilon, \delta)$，包含自函子 $W \colon \mathcal{C} \to \mathcal{C}$、**余单位**（counit / extract） $\varepsilon \colon W \Rightarrow \mathrm{id}_{\mathcal{C}}$ 与**余乘法**（comultiplication / duplicate） $\delta \colon W \Rightarrow W^2$，满足余结合律与左右余单位律：
>
> ```mermaid
flowchart LR
    n0_0["W"]
    n0_1["W^2"]
    n1_0["W^2"]
    n1_1["W^3 \endtikzcd  \qquad  \begintikzcd[column sep=2.0em, row sep=2.0em] W"]
    n1_2["W^2"]
    n1_3["W"]
    n2_1["W"]
    n0_0 -->|"δ"| n0_1
    n0_0 -->|"δ"| n1_0
    n0_1 -->|"Wδ"| n1_1
    n1_0 -->|"δ W"| n1_1
    n1_2 -->|"ε W"| n1_1
    n1_2 -->|"Wε"| n1_3
    n2_1 -->|"id_W"| n1_0
    n2_1 -->|"δ"| n1_1
    n2_1 -->|"id_W"| n1_2
```
>
> 换言之，余单子是严格幺半范畴 $\operatorname{End}(\mathcal{C})$ 中的**余幺半群对象**。
>
> - **余 Kleisli 态射**是形如 $k \colon WX \to Y$ 的态射，恒等态射为 $\varepsilon_X$；两余 Kleisli 态射 $k \colon WX \to Y$ 与 $h \colon WY \to Z$ 的复合定义为
>
> $$
> h \circ_{\mathrm{ck}} k \coloneqq h \circ Wk \circ \delta_X \colon WX \to Z.
> $$
> - **$W$-余代数**（$W$-coalgebra）是二元组 $(A, i \colon A \to WA)$，满足余单位律 $\varepsilon_A \circ i = \mathrm{id}_A$ 与余结合律 $\delta_A \circ i = Wi \circ i$。

如果说单子模型化了“把纯值放入带效应的容器”（可 `return` 放入，却未必能取出），那么余单子则刻画了**上下文计算**（contextual computation）与**带初始焦点的演化过程**：容器永远预先装满数据，你可以用 $\varepsilon$（`extract`）读取当前焦点的值，却不能直接构造一个容器；余 Kleisli 态射 $WX \to Y$ 读取整个上下文来计算一个新值，而 $\delta$（`duplicate`）把“聚焦于当前位置的上下文”变成“聚焦于所有可能位置的上下文之上下文”。

#### 例 7.17（数学、物理与编程中的经典余单子）

1. **核算子（偏序集上的余单子）**：在拓扑空间子集偏序集 $\mathcal{P}(X)$ 上，取内部 $A \mapsto A^\circ$ 满足 $A^\circ \subseteq A$ 与 $(A^\circ)^\circ = A^\circ$，是典范余单子，其余代数恰好是**开集**。
2. **Product / Reader 余单子**：$W_E(X) = X \times E$，其中 $\varepsilon_X(x,e) = x$（丢弃环境），$\delta_X(x,e) = (x,e,e)$（复制环境）。余 Kleisli 态射 $X \times E \to Y$ 是依赖隐藏环境参数 $E$ 的实验或计算。在 $\mathbf{Set}$（及 $\mathbf{Hask}$）中，以笛卡尔积为张量积的余幺半群是平凡的——余单位律迫使 $\delta(x)=(x,x)$——但换到自函子范畴 $\operatorname{End}(\mathcal{C})$ 后，余幺半群（即余单子）就变得十分丰富。
3. **Stream（无限流）余单子与动力系统**：设 $S(X) = X^{\mathbb{N}}$ 为 $X$ 中无限序列 $\{x_0, x_1, x_2, \dots\}$ 的集合。定义 $\varepsilon(\{x_n\}) = x_0$（取当前值），$\delta(\{x_n\}_{n\in\mathbb{N}}) = \{\{x_{n+m}\}_{n\in\mathbb{N}}\}_{m\in\mathbb{N}}$（取所有向后位移的子流构成的流）。
  
- *信号处理视角*：余 Kleisli 态射 $S(X) \to Y$ 是数字滤波器（如计算前 $n$ 项的移动平均），`extend` 通过 $\delta$ 移动焦点得到滤波后的整条输出流；
- *动力系统视角*：容易验证，$S$-余代数 $(A, i \colon A \to A^{\mathbb{N}})$ 满足 $i_0(a) = a$ 且 $i_{n+m}(a) = i_n(i_m(a))$，由此推出 $i_n(a) = f^n(a)$（其中 $f = i_1 \colon A \to A$），故 **$S$-余代数范畴恰好同构于离散时间动力系统范畴**。
4. **Store（余状态）余单子与伴随对偶**：回顾伴随 $L = (-\times S) \dashv R = (S \Rightarrow -)$。复合 $RL$ 给出了 State 单子 $S \Rightarrow (A \times S)$，而反向复合 $LR$ 恰好给出 **Store 余单子**：
  
$$
\mathrm{Store}_S(A) = (S \Rightarrow A) \times S, \qquad
  \varepsilon(f, s) = f(s), \qquad
  \delta(f, s) = (\lambda s'.\, (f, s'),\; s).
$$

  它把“按坐标 $S$ 索引的容器 $S \to A$”与“当前光标位置 $s \in S$”配对。取 $S = \mathbb{Z} \times \mathbb{Z}$ 与 $A = \mathbf{Bool}$，即得 Conway 生命游戏（Conway's Game of Life）的网格模型；而一个满足余代数公理的映射 $A \to \mathrm{Store}_S(A)$ 恰好等价于一对满足 Lens 定律的 `get :: a -> s` 与 `set :: a -> s -> a`。
5. **万有覆叠余单子**：在道路连通局部可缩带基点空间范畴上，取万有覆叠 $U(X, x)$（以从 $x$ 出发道路的同伦类为点），覆叠投影 $p \colon UX \to X$ 为余单位，它构成幂等余单子，其余代数是单连通空间。复对数 $\log z = \int_1^z \frac{dz'}{z'}$ 和周期势中电子的 Bloch 波函数都不是普通函数，而是万有覆叠余单子的**余 Kleisli 态射**——因为结果依赖于“绕原点或晶胞走了多少圈”这一拓扑历史信息。

## 7.4 $F$-代数、Lambek 引理与递归方案

回到第 7.2 节的 $T$-代数 $(A, a \colon TA \to A)$。当我们关注代数结构（如群、环、幺半群）时，需要单子的 $\eta, \mu$ 来强加结合律等方程定律。若暂时**忘掉单子公理**，只保留任意自函子 $F \colon \mathcal{C} \to \mathcal{C}$ 和一个求值态射 $\alpha \colon FA \to A$，得到的正是**递归数据类型（归纳树与共归纳流）**和结构递归（`fold`/`unfold`）的范畴本质。

> [!NOTE] 定义 7.18（$F$-代数与 $F$-余代数）
> 设 $F \colon \mathcal{C} \to \mathcal{C}$ 为任意自函子。
>
> - 一个 **$F$-代数**是二元组 $(A, \alpha)$，其中 $A \in \mathcal{C}$ 称为载体，$\alpha \colon FA \to A$ 称为结构映射。从 $(A, \alpha)$ 到 $(B, \beta)$ 的同态是满足 $h \circ \alpha = \beta \circ Fh$ 的态射 $h \colon A \to B$。全体 $F$-代数与同态组成范畴 $\mathbf{Alg}_F$。$\mathbf{Alg}_F$ 中的始对象（若存在）称为**始 $F$-代数**（initial $F$-algebra），记作 $(\mu F, \mathrm{in} \colon F(\mu F) \to \mu F)$。
> - 对偶地，一个 **$F$-余代数**是二元组 $(A, \gamma \colon A \to FA)$，范畴 $\mathbf{Coalg}_F$ 中的终对象（若存在）称为**终 $F$-余代数**（terminal $F$-coalgebra），记作 $(\nu F, \mathrm{out} \colon \nu F \to F(\nu F))$。

例如，在 $\mathbf{Set}$ 中，取 $F(X) = 1 + X$，则 $F$-代数等价于配备了“零元 $1 \to X$ 与后继 $X \to X$”的集合，其始代数正是 Peano 自然数 $(\mathbb{N}, [0, \mathrm{succ}])$；取 $F_E(X) = 1 + E \times X$，其始代数是有限列表 $\mathrm{List}(E)$；取 $G_E(X) = E \times X$，其终余代数是无限流 $\mathrm{Stream}(E) = E^{\mathbb{N}}$。

> [!IMPORTANT] 定理 7.19（Lambek 引理）
> 设 $(I, j \colon FI \to I)$ 是范畴 $\mathbf{Alg}_F$ 中的始 $F$-代数。则结构映射 $j \colon FI \to I$ 是 $\mathcal{C}$ 中的同构，即 $FI \cong I$（$I$ 是函子 $F$ 的不动点）。对偶地，终 $F$-余代数 $(Z, u \colon Z \to FZ)$ 的结构映射 $u$ 亦为同构 $Z \cong FZ$。

**证明.** 对结构映射 $j \colon FI \to I$ 施加函子 $F$，得到一个新的 $F$-代数 $(FI, Fj \colon F(FI) \to FI)$。由于 $(I, j)$ 是 $\mathbf{Alg}_F$ 中的始对象，存在唯一的 $F$-代数同态 $m \colon (I, j) \to (FI, Fj)$，使下左方图交换。另一方面，下右方图两条路径完全相同从而平凡交换，表明 $j \colon (FI, Fj) \to (I, j)$ 也是一个 $F$-代数同态。将两个方图水平粘贴：

```mermaid
flowchart LR
    n0_0["FI"]
    n0_1["F(FI)"]
    n0_2["FI"]
    n1_0["I"]
    n1_1["FI"]
    n1_2["I"]
    n0_0 -->|"Fm"| n0_1
    n0_0 -->|"j"| n1_0
    n0_1 -->|"Fj"| n0_2
    n0_1 -->|"Fj"| n1_1
    n0_2 -->|"j"| n1_2
    n1_0 -->|"m"| n1_1
    n1_1 -->|"j"| n1_2
```

外围大矩形表明 $j \circ m \colon (I, j) \to (I, j)$ 是始代数到自身的同态。由始对象的唯一性，它必等于恒等态射：$j \circ m = \mathrm{id}_I$。再看左方图的交换性，利用 $F$ 保持复合与恒等，立即算出：

$$
m \circ j = Fj \circ Fm = F(j \circ m) = F(\mathrm{id}_I) = \mathrm{id}_{FI}.
$$

因此 $m$ 是 $j$ 的双边逆，$j \colon FI \xrightarrow{\cong} I$ 为同构。对偶情形只需在 $\mathcal{C}^{\mathrm{op}}$ 中应用上述结果。 $\blacksquare$

Lambek 引理直接催生了函数式编程中著名的**折合态射**（catamorphism）与**展开态射**（anamorphism）：对任意 $F$-代数 $(A, \mathrm{alg})$，从始代数 $(\mu F, \mathrm{in})$ 出发的唯一同态 $h = \operatorname{cata}(\mathrm{alg}) \colon \mu F \to A$ 满足 $h \circ \mathrm{in} = \mathrm{alg} \circ Fh$。由于 $\mathrm{in}$ 可逆（逆为 $\mathrm{in}^{-1} = \mathrm{unFix}$），立即得到通用结构递归公式：

$$
\operatorname{cata}(\mathrm{alg}) = \mathrm{alg} \circ F(\operatorname{cata}(\mathrm{alg})) \circ \mathrm{in}^{-1}.
$$

当 $F_E(X) = 1 + E \times X$ 时，$\operatorname{cata}$ 正是列表右折叠 `foldr`。对偶地，对任意 $F$-余代数 $(A, \mathrm{coalg})$，射向终余代数 $(\nu F, \mathrm{out})$ 的唯一同态 $\operatorname{ana}(\mathrm{coalg}) \colon A \to \nu F$ 满足 $\operatorname{ana}(\mathrm{coalg}) = \mathrm{out}^{-1} \circ F(\operatorname{ana}(\mathrm{coalg})) \circ \mathrm{coalg}$，当 $F(X) = 1 + E \times X$（或 $E \times X$）时正是列表生成器 `unfoldr`（或用 Eratosthenes 筛法生成素数无限流的余递归）。

Lambek 引理指出了始 $F$-代数一旦存在就必为不动点，但何时能够保证始 $F$-代数确实存在？当 $F$ 保持可数链余极限时，可以通过逐步迭代显式构造出来：

> [!IMPORTANT] 定理 7.20（Ad\'amek 始代数定理）
> 设范畴 $\mathcal{C}$ 具有始对象 $0$ 以及所有 $\omega$-链（$X_0 \to X_1 \to X_2 \to \cdots$）的余极限。对自函子 $F \colon \mathcal{C} \to \mathcal{C}$，归纳定义其**初始链**（initial chain）：
>
> $$
> 0 \xrightarrow{\;!\;} F0 \xrightarrow{\;F!\;} F^2 0 \xrightarrow{\;F^2!\;} \cdots \xrightarrow{\;F^n!\;} F^{n+1} 0 \longrightarrow \cdots
> $$
>
> 记该链的余极限为 $I \coloneqq \operatorname{colim}_{n < \omega} F^n 0$（配余极限注入 $\kappa_n \colon F^n 0 \to I$）。若 $F$ 是**$\omega$-余连续的**（$\omega$-cocontinuous，即保持一切 $\omega$-链余极限），则典范余锥 $(F\kappa_n \colon F^{n+1} 0 \to FI)_{n < \omega}$ 诱导同构 $\mathrm{in} \colon FI \xrightarrow{\cong} I$，且 $(I, \mathrm{in})$ 正是 $F$ 的**始 $F$-代数** $\mu F$。

**证明.** 首先，移位链 $F0 \to F^2 0 \to \cdots$ 在初始链中共尾，故与原链拥有相同的余极限对象 $I$（余锥为 $(\kappa_{n+1})_{n \ge 0}$）。因 $F$ 保持 $\omega$-链余极限，将 $F$ 作用到原余极限锥 $(\kappa_n)$ 上所得 $(FI, (F\kappa_n)_{n \ge 0})$ 也是移位链的余极限，从而存在唯一同构 $\mathrm{in} \colon FI \xrightarrow{\cong} I$ 使得对所有 $n \ge 0$ 有 $\mathrm{in} \circ F\kappa_n = \kappa_{n+1}$。

其次验证初始性：任给 $F$-代数 $(A, \alpha \colon FA \to A)$，归纳定义态射族 $h_n \colon F^n 0 \to A$：令 $h_0 \coloneqq {!_A} \colon 0 \to A$，$h_{n+1} \coloneqq \alpha \circ Fh_n$。对 $n$ 归纳易证 $h_{n+1} \circ F^n ! = h_n$（基步由 $0$ 的始对象唯一性成立），故 $(h_n)$ 构成初始链上的余锥，诱导唯一态射 $h \colon I \to A$ 使 $h \circ \kappa_n = h_n$。对每个 $n \ge 0$ 计算：

$$
h \circ \mathrm{in} \circ F\kappa_n = h \circ \kappa_{n+1} = h_{n+1} = \alpha \circ Fh_n = \alpha \circ Fh \circ F\kappa_n.
$$

因 $(F\kappa_n)$ 为余极限锥，联合消去即得 $h \circ \mathrm{in} = \alpha \circ Fh$，即 $h$ 是 $F$-代数同态。若另有同态 $h' \colon (I, \mathrm{in}) \to (A, \alpha)$，归纳得 $h' \circ \kappa_0 = {!_A} = h_0$ 且 $h' \circ \kappa_{n+1} = h' \circ \mathrm{in} \circ F\kappa_n = \alpha \circ F(h' \circ \kappa_n) = h_{n+1}$，由余极限唯一性必有 $h' = h$。 $\blacksquare$

例如，在 $\mathbf{Set}$ 中，一切由常对象、恒等、有限积与任意余积复合而成的**多项式自函子**（如 $F(X) = 1 + E \times X$）皆保持过滤余极限（详见第 14 章），因而必为 $\omega$-余连续的，其始代数由初始链并集给出（例如 $\mu(1 + E \times -) = \bigcup_{n \ge 0} \mathrm{List}_{\le n}(E)$），并且这正是第 15 章（定理 15.4）构造自由单子的基础。相反，协变幂集函子 $\mathcal{P} \colon \mathbf{Set} \to \mathbf{Set}$ 不保持 $\omega$-链余极限，由 Cantor 定理知它根本不存在始代数。对偶地，若 $\mathcal{C}$ 具终对象 $1$ 且 $F$ 保持 $\omega^{\mathrm{op}}$-链极限，则终链 $1 \leftarrow F1 \leftarrow F^2 1 \leftarrow \cdots$ 的极限给出终 $F$-余代数 $\nu F$。

——

#### 代码与类型镜像：单子、余单子与递归方案的 Haskell / TypeScript 实现

下面在 Haskell 中依次展示：(1) 由伴随 $\mathrm{Prod}\ s \dashv \mathrm{Reader}\ s$ 导出的 `State` 单子与 `Store` 余单子；(2) `Stream` 移动平均滤波器；(3) Lambek 引理驱动的 `Fix`、`cata` 与 `ana`。

```haskell
{-# LANGUAGE DeriveFunctor #-}

-- 1. 从伴随 (a, s) -| (s -> a) 同时导出 State 单子与 Store 余单子
newtype State s a = State { runState :: s -> (a, s) }

joinState :: State s (State s a) -> State s a
-- 对应 mu = R . eps . L: 用 uncurry runState 作为余单位 eps
joinState ssa = State (uncurry runState . runState ssa)

data Store s a = Store (s -> a) s deriving Functor

class Functor w => Comonad w where
  extract   :: w a -> a
  duplicate :: w a -> w (w a)
  extend    :: (w a -> b) -> w a -> w b
  extend f   = fmap f . duplicate

instance Comonad (Store s) where
  extract (Store f s)   = f s
  duplicate (Store f s) = Store (Store f) s  -- 对应 delta = L . eta . R

-- 2. 无限流余单子与数字滤波
data Stream a = Cons a (Stream a) deriving Functor

instance Comonad Stream where
  extract (Cons a _)     = a
  duplicate s@(Cons _ t) = Cons s (duplicate t)

sumS :: Num a => Int -> Stream a -> a
sumS n (Cons a as) = if n <= 0 then 0 else a + sumS (n - 1) as

movingAvg :: Fractional a => Int -> Stream a -> Stream a
movingAvg n = extend (\s -> sumS n s / fromIntegral n)

-- 3. F-代数不动点、折合态射 cata 与展开态射 ana
newtype Fix f = Fix { unFix :: f (Fix f) }

cata :: Functor f => (f a -> a) -> Fix f -> a
cata alg = alg . fmap (cata alg) . unFix

ana :: Functor f => (a -> f a) -> a -> Fix f
ana coalg = Fix . fmap (ana coalg) . coalg

-- 用 NatF 折合计算斐波那契数列
data NatF a = ZeroF | SuccF a deriving Functor
fibAlg :: NatF (Int, Int) -> (Int, Int)
fibAlg ZeroF          = (1, 1)
fibAlg (SuccF (m, n)) = (n, m + n)
```

在 TypeScript 中，我们同样可以清晰实现 Kleisli 鱼形复合（以 `Writer` 日志单子为例）、`Store` 余单子以及表达式树的 $F$-代数折合：

```typescript
// 1. Writer 单子与 Kleisli 复合 (>=>)
type Writer<A> = readonly [A, string];
const unitW = <A>(a: A): Writer<A> => [a, ""];
const kleisliW = <A, B, C>(
  f: (a: A) => Writer<B>,
  g: (b: B) => Writer<C>
) => (a: A): Writer<C> => {
  const [b, log1] = f(a);
  const [c, log2] = g(b);
  return [c, log1 + log2];
};

// 2. Store 余单子 (伴随对偶)
interface Store<S, A> { readonly peek: (s: S) => A; readonly pos: S; }
const extractS = <S, A>(st: Store<S, A>): A => st.peek(st.pos);
const extendS = <S, A, B>(
  f: (st: Store<S, A>) => B,
  st: Store<S, A>
): Store<S, B> => ({
  peek: (s) => f({ peek: st.peek, pos: s }),
  pos: st.pos,
});

// 3. 环表达式的 F-代数与非递归求值子
type RingF<A> =
  | { tag: "Zero" } | { tag: "One" }
  | { tag: "Add"; l: A; r: A } | { tag: "Mul"; l: A; r: A };
interface FixRing { readonly unFix: RingF<FixRing>; }

const mapRingF = <A, B>(f: (x: A) => B, r: RingF<A>): RingF<B> => {
  switch (r.tag) {
    case "Zero": case "One": return r;
    case "Add": return { tag: "Add", l: f(r.l), r: f(r.r) };
    case "Mul": return { tag: "Mul", l: f(r.l), r: f(r.r) };
  }
};
const cataRing = <A>(alg: (r: RingF<A>) => A) =>
  (expr: FixRing): A => alg(mapRingF(cataRing(alg), expr.unFix));
```

——

> [!WARNING] 单子代数 vs $F$-代数，以及 $\mathbf{Hask}$ 中的不动点幻觉
> 1. **切勿混淆“单子 $T$-代数”与“自函子 $F$-代数”**：两者都以映射 $FA \to A$ 出现，但 $T$-代数必须服从 $a \circ \eta_A = \mathrm{id}_A$ 与 $a \circ \mu_A = a \circ Ta$，刻画的是带有等式公理（如结合律、交换律）的代数系统；而一般自函子的 $F$-代数不带任何等式约束，刻画的是自由语法树与递归数据结构。前者对应 Eilenberg–Moore 范畴与 Beck 单子性，后者对应始代数、Lambek 引理与 `cata`/`ana`。
> 2. **最小不动点 $\mu F$ 与最大不动点 $\nu F$ 的混同**：在集合范畴 $\mathbf{Set}$ 中，$F_E(X) = 1 + E \times X$ 的始代数 $\mu F_E$ 是*有限*列表，而终余代数 $\nu F_E$ 是*有限或无限*列表，两者并不同构。在惰性求值的 Haskell 中，由于每个类型都包含发散值 $\bot$，最小与最大不动点在同一个 `Fix f` 中重合了。在做严谨语义推理（或使用 Agda/Coq 等全函数依赖类型语言）时，必须严格区分归纳（`data`）与共归纳（`codata`）。
> 3. **右伴随未必是单子性的**：许多自由–遗忘伴随（如 $\mathbf{Top} \to \mathbf{Set}$，或偏序集遗忘函子 $\mathbf{Pos} \to \mathbf{Set}$）虽然存在左伴随，但并非单子性的——因为单子性函子必然反映同构，而双射连续映射或双射保序映射未必是同构。

> [!NOTE] 单子与余单子的三重视角
> **伴随与单子性视角**将单子视为“伴随投下的影子”，借仿射空间等几何代数典范引出 Eilenberg–Moore 代数，最终凭借分裂余等化子与 Beck 单子性定理揭示紧 Hausdorff 空间等结构的代数本质；**空间扩张与形式运算视角**从 Kleisli 广义映射与形式求值双管齐下，把概率分布单子、Giry 单子、Chapman–Kolmogorov 方程、离散动力系统余代数与万有覆叠余单子串联为统一框架；**计算与递归视角**则将 Kleisli 复合、严格幺半范畴中的幺半群刻画、`Store` 余单子与 Lambek 引理贯通到 Lens 与折叠/展开递归方案之中。

## 本章习题

1. **7.1** **[基础]**  显式验证有限支撑概率分布三元组 $(\mathcal{D}, \delta, E)$ 满足单子的左单位律、右单位律与结合律；类似地，验证列表单子 $L(X) = \coprod_{n\ge 0} X^n$ 的 Eilenberg–Moore 范畴同构于幺半群范畴 $\mathbf{Mon}$。
2. **7.2** **[基础]**  补全命题 7.6 中 $F_T$ 与 $U_T$ 保持复合与恒等态射的细节，并验证 Eilenberg–Moore 伴随中伴随转置 $\mathcal{C}(X, A) \cong \mathcal{C}^T((TX, \mu_X), (A, a))$ 的显式公式为 $f \mapsto a \circ Tf$ 与 $g \mapsto g \circ \eta_X$。
3. **7.3** **[进阶]**  证明对 $\mathcal{C}$ 上的单子 $(T, \eta, \mu)$，以下三款等价：(i) $\mu \colon T^2 \Rightarrow T$ 是自然同构（$T$ 为幂等单子）；(ii) $\mu$ 是单态射；(iii) $\eta T = T\eta \colon T \Rightarrow T^2$。进一步证明：当 $T$ 幂等时，对象 $C \in \mathcal{C}$ 具有 $T$-代数结构当且仅当 $\eta_C$ 是同构，且此时 $\mathcal{C}^T \simeq \mathcal{C}_T$。
4. **7.4** **[进阶]**  证明：协变幂集单子 $(\mathcal{P}, \{-\}, \bigcup)$ 的 Eilenberg–Moore 代数恰好是**完备并半格**（任意子集都有最小上界的偏序集，结构映射 $a \colon \mathcal{P} A \to A$ 对应取上确界 $\bigvee$），且 $\mathcal{P}$-代数同态恰好是保任意并的映射。
5. **7.5** **[挑战]**  证明：任何分裂余等化子都是余等化子，且被任意函子保持（绝对余极限）。利用此结论证明有限积函子 $(-)^{\times 2} \colon \mathbf{Set} \to \mathbf{Set}$ 保持分裂余等化子，进而按 Beck 单子性定理（定理 7.12）证明遗忘函子 $U \colon \mathbf{Mon} \to \mathbf{Set}$ 是严格单子性的。
6. **7.6** **[编程]**  使用 Haskell 或 TypeScript：(a) 基于二维坐标上的 `Store (Int, Int) Bool` 余单子实现 Conway 生命游戏的一步演化函数 `step = extend rule`；(b) 定义流余代数函子 `StreamF e a`，利用展开态射 `ana` 分别生成自然数平方无限流与 Eratosthenes 筛法素数无限流。
