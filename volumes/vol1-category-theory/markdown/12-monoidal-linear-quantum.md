# 第 12 章 幺半范畴、弦图演算、线性逻辑与量子过程

> [!TIP] 从一维串行到二维并行：张量、资源与图形演算
> 回顾前十一章的旅程，我们几乎一直在一维时间轴上工作：态射只能首尾相接地串行复合（$g \circ f$），而当需要同时打包多个对象时，我们依赖的总是具有投影与复制能力的笛卡尔积 $(A \times B, 1)$。然而，一旦走出集合与经典逻辑的舒适区，无论是在线性代数（向量空间的张量积 $V \otimes_k W$）、资源敏感编程（Rust 的所有权与移动语义），还是在量子物理（不可克隆的量子态与纠缠电路）中，系统都要求我们同时具备**串行复合 $\circ$**与**并行张量 $\otimes$**，却又严禁随意“免费复制或丢弃”数据！
>
>   这正是**幺半范畴（monoidal category）**登场的时刻：它把“并行组合”抽象为公理化的张量双函子，借助 Mac Lane 相干定理催生了如电路般直观的**弦图（string diagrams）**；进一步添上闭结构、编织、对偶与匕首对合后，我们便在同一个范畴框架内一举贯通函数式编程的 `Applicative`、Girard 线性逻辑、Rust 线性类型与量子隐形传态协议。

## 12.1 幺半范畴、Mac Lane 相干定理与弦图演算

在普通集合或第 9 章的笛卡尔闭范畴中，我们常使用笛卡尔积 $(A \times B, 1)$ 来表述群、幺半群等代数结构。但仔细审视便会发现：定义幺半群的结合律与单位律根本不需要投影 $\pi_1, \pi_2$ 或对角复制 $\Delta$，只需要一个在同构意义下满足结合律与单位律的“并行配对”双函子 $\otimes$。

> [!NOTE] 定义 12.1（幺半范畴与对称幺半范畴）
> 一个**幺半范畴（monoidal category）** $(\mathcal{C}, \otimes, I, \alpha, \lambda, \rho)$ 由以下数据构成：
>
> - 范畴 $\mathcal{C}$、双函子 $\otimes : \mathcal{C} \times \mathcal{C} \to \mathcal{C}$（**张量积**）及单位对象 $I \in \operatorname{Ob}(\mathcal{C})$；
> - 三族自然同构——**结合子** $\alpha_{A,B,C} : (A \otimes B) \otimes C \xrightarrow{\cong} A \otimes (B \otimes C)$ 与**左、右单位子** $\lambda_A : I \otimes A \xrightarrow{\cong} A$、$\rho_A : A \otimes I \xrightarrow{\cong} A$，
>
>   满足**五边形公理（Pentagon Axiom）**与**三角形公理（Triangle Axiom）**：
>
> ```mermaid
flowchart LR
    n0_1["((A ⊗ B) ⊗ C) ⊗ D"]
    n1_0["(A ⊗ (B ⊗ C)) ⊗ D"]
    n1_2["(A ⊗ B) ⊗ (C ⊗ D)"]
    n2_0["A ⊗ ((B ⊗ C) ⊗ D)"]
    n2_2["A ⊗ (B ⊗ (C ⊗ D))"]
    n0_1 -->|"α_A,B,C ⊗ id_D"| n1_0
    n0_1 -->|"α_A⊗ B, C, D"| n1_2
    n1_0 -->|"α_A, B⊗ C, D"| n2_0
    n1_2 -->|"α_A, B, C⊗ D"| n2_2
    n2_0 -->|"id_A ⊗ α_B,C,D"| n2_2
```
>
>
> ```mermaid
flowchart LR
    n0_0["(A ⊗ I) ⊗ B"]
    n0_2["A ⊗ (I ⊗ B)"]
    n1_1["A ⊗ B"]
    n0_0 -->|"α_A,I,B"| n0_2
    n0_0 -->|"\rho_A ⊗ id_B"| n1_1
    n0_2 -->|"id_A ⊗ λ_B"| n1_1
```
>
>   若 $\alpha, \lambda, \rho$ 皆为恒等态射，称其为**严格幺半范畴**。若还配备自然同构 $\gamma_{A,B} : A \otimes B \xrightarrow{\cong} B \otimes A$ 满足对合律 $\gamma_{B,A} \circ \gamma_{A,B} = \mathrm{id}_{A \otimes B}$、单位相容 $\lambda_A \circ \gamma_{A,I} = \rho_A$ 与六边形公理（见第 12.4 节），则称为**对称幺半范畴（SMC）**。

> [!NOTE] 定义 12.2（内部幺半群对象与余幺半群对象）
> 在幺半范畴 $(\mathcal{C}, \otimes, I, \alpha, \lambda, \rho)$ 中，一个**幺半群对象（monoid object）**是三元组 $(M, \mu : M \otimes M \to M,\; \eta : I \to M)$，满足结合律与单位律：
>
> $$
> \begin{aligned}
> \mu \circ (\mu \otimes \mathrm{id}_M) &= \mu \circ (\mathrm{id}_M \otimes \mu) \circ \alpha_{M,M,M}, \\
>     \mu \circ (\eta \otimes \mathrm{id}_M) &= \lambda_M, \qquad \mu \circ (\mathrm{id}_M \otimes \eta) = \rho_M.
> \end{aligned}
> $$
>
>   幺半群同态 $h : M \to M'$ 满足 $h \circ \mu = \mu' \circ (h \otimes h)$ 与 $h \circ \eta = \eta'$。对偶地，**余幺半群对象** $(C, \Delta : C \to C \otimes C,\; \varepsilon : C \to I)$ 即 $\mathcal{C}^{\mathrm{op}}$ 中的幺半群对象。

#### 例 12.3（经典幺半范畴与“单子即自函子范畴中的幺半群”）

  
1. **笛卡尔与余笛卡尔幺半范畴**：任意具有限积的范畴 $(\mathcal{C}, \times, 1)$（如 $\mathbf{Set}, \mathbf{Top}, \mathbf{Cat}$）及具有限余积的 $(\mathcal{C}, \amalg, 0)$ 都是对称幺半范畴。$(\mathbf{Set}, \times, 1)$ 中的幺半群对象即普通幺半群，$(\mathbf{Top}, \times, 1)$ 中是拓扑幺半群，$(\mathbf{Cat}, \times, \mathbf{1})$ 中是严格幺半范畴。
2. **线性张量积**：$(\mathbf{Vect}_k, \otimes_k, k)$ 与对交换环 $R$ 的 $(\mathbf{Mod}_R, \otimes_R, R)$ 是非笛卡尔的对称幺半范畴；其内部幺半群对象分别是结合有单位的**$k$-代数**与**$R$-代数**（在 $(\mathbf{Ab}, \otimes_\mathbb{Z}, \mathbb{Z})$ 中即有单位环）。
3. **自函子范畴与单子**：对任意范畴 $\mathcal{C}$，自函子范畴 $([\mathcal{C}, \mathcal{C}], \circ, \mathrm{id}_{\mathcal{C}})$ 以函子复合 $\circ$ 为张量积（态射上即水平复合 $*$）、以 $\mathrm{id}_{\mathcal{C}}$ 为单位对象，构成**严格非对称**幺半范畴。将定义 12.2 套入其中：自函子 $T : \mathcal{C} \to \mathcal{C}$ 配备自然变换 $\mu : T \circ T \Rightarrow T$ 与 $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow T$，满足
    
$$
\mu \cdot (\mu * \mathrm{id}_T) = \mu \cdot (\mathrm{id}_T * \mu), \qquad
      \mu \cdot (\eta * \mathrm{id}_T) = \mathrm{id}_T = \mu \cdot (\mathrm{id}_T * \eta).
$$

    在分量 $X \in \mathcal{C}$ 上恰为 $\mu_X \circ \mu_{TX} = \mu_X \circ T(\mu_X)$ 与 $\mu_X \circ \eta_{TX} = \mathrm{id}_{TX} = \mu_X \circ T(\eta_X)$——这正是第 7 章的**单子（monad）**！由此得证 Mac Lane 的传世名言：**单子不过是自函子范畴中的幺半群对象**。

四重张量有 5 种加括号方式，五边形公理保证两条路径相等；那 5 个、100 个对象加括号与消去 $I$ 时，会不会冒出无穷多条新相干公理？1963 年 Mac Lane 与 Kelly 给出了堪称解放的回答。

> [!IMPORTANT] 定理 12.4（Mac Lane–Kelly 相干定理）
> 在任意幺半范畴中，凡是由结合子 $\alpha$、单位子 $\lambda, \rho$ 及其逆经 $\otimes$ 与 $\circ$ 构造出来的“形式交换图”必然自动交换。等价地，**每一个幺半范畴 $\mathcal{C}$ 都幺半等价于一个严格幺半范畴 $\mathcal{C}^{\mathrm{st}}$**。

**核心证明思路（米田式严格化）.** 将群论的 Cayley 嵌入 $m \mapsto (m \cdot -)$ 提升一维，考察**右 $\mathcal{C}$-模自函子**范畴 $\operatorname{End}_{\mathcal{C}}(\mathcal{C})$：对象为配对 $(F, \theta)$，其中 $F : \mathcal{C} \to \mathcal{C}$ 为函子，$\theta_{Y,Z} : F(Y) \otimes Z \xrightarrow{\cong} F(Y \otimes Z)$ 为自然同构，满足模结合相干图 $\theta_{Y, Z\otimes W} \circ \alpha_{FY,Z,W} = F(\alpha_{Y,Z,W}) \circ \theta_{Y\otimes Z, W} \circ (\theta_{Y,Z} \otimes \mathrm{id}_W)$。复合 $(F, \theta) \circ (G, \psi) := (F \circ G,\; F(\psi) \circ \theta_{G-, -})$ 满足**严格结合律与严格单位律**，故 $\operatorname{End}_{\mathcal{C}}(\mathcal{C})$ 为严格幺半范畴。

  定义左张量函子 $L : \mathcal{C} \to \operatorname{End}_{\mathcal{C}}(\mathcal{C})$，$L_X := (X \otimes -,\; \alpha_{X,-,-})$。五边形公理保证 $\alpha_{X,-,-}$ 满足模结合相干条件，且诱导强幺半结构：$\phi_{X,Y} = \alpha_{X,Y,-}^{-1} : L_X \circ L_Y \xrightarrow{\cong} L_{X \otimes Y}$（由五边形公理验证其为模态射并满足结合相干）以及 $\phi_0 = \lambda^{-1} : \mathrm{id}_{\mathcal{C}} \xrightarrow{\cong} L_I$（由五边形与三角形公理共同导出的 $\lambda_{Y\otimes Z}\circ\alpha_{I,Y,Z}=\lambda_Y\otimes\mathrm{id}_Z$ 保证模相容）。更关键的是 $L$ **全忠实**：任给模自然变换 $\tau : L_X \Rightarrow L_Y$，在 $I$ 处求值即得唯一态射 $f = \rho_Y \circ \tau_I \circ \rho_X^{-1} : X \to Y$，并由模自然性反推 $\tau_Z = f \otimes \mathrm{id}_Z$。取 $L$ 的本质像作为严格幺半子范畴 $\mathcal{C}^{\mathrm{st}} \subseteq \operatorname{End}_{\mathcal{C}}(\mathcal{C})$，便得强幺半等价 $\mathcal{C} \simeq \mathcal{C}^{\mathrm{st}}$。由于 $\mathcal{C}^{\mathrm{st}}$ 中一切形式结构图皆由恒等态射组成从而平凡交换，经由全忠实强幺半等价映回 $\mathcal{C}$，任意形式结构图必然交换。 $\blacksquare$

得益于相干定理，我们可以安全省去多重括号，自由书写 $A \otimes B \otimes C$，并引入普通交换图的 Poincaré 对偶——**弦图（string diagrams）**：**对象画成导线，态射画成方框，单位对象 $I$ 画成空白，复合 $\circ$ 画成左右串联，张量积 $\otimes$ 画成上下并联**。此时双函子互换律

$$
(g_1 \otimes g_2) \circ (f_1 \otimes f_2) = (g_1 \circ f_1) \otimes (g_2 \circ f_2)
$$

化为极简的拓扑直觉：**沿导线左右滑动互不相连的方框，保持拓扑连通性不变，即得完全相等的态射**。

```mermaid
flowchart LR
    inA((A)) --> f1["f1"]
    f1 -->|"B"| g1["g1"]
    g1 --> outC((C))
    inD((D)) --> f2["f2"]
    f2 -->|"E"| g2["g2"]
    g2 --> outF((F))
```

## 12.2 幺半函子与 `Applicative` 应用函子

幺半范畴之间保持张量结构的态射称为**幺半函子**。将结构同构放宽为单向态射所得的 **Lax 幺半函子**，竟然在函数式编程中化身为人尽皆知的 `Applicative`！

> [!NOTE] 定义 12.5（Lax、Oplax、强幺半函子与幺半自然变换）
> 设 $(\mathcal{C}, \otimes, I, \alpha, \lambda, \rho)$ 与 $(\mathcal{D}, \otimes', I', \alpha', \lambda', \rho')$ 为幺半范畴。一个**Lax 幺半函子** $(F, \phi, \phi_0) : \mathcal{C} \to \mathcal{D}$ 由函子 $F : \mathcal{C} \to \mathcal{D}$、单位态射 $\phi_0 : I' \to F(I)$ 与自然变换族 $\phi_{A,B} : F(A) \otimes' F(B) \to F(A \otimes B)$ 构成，满足结合相干六边形与左右单位相干方块：
>
> ```mermaid
flowchart LR
    n0_0["(FA ⊗' FB) ⊗' FC"]
    n0_1["FA ⊗' (FB ⊗' FC)"]
    n1_0["F(A ⊗ B) ⊗' FC"]
    n1_1["FA ⊗' F(B ⊗ C)"]
    n2_0["F((A ⊗ B) ⊗ C)"]
    n2_1["F(A ⊗ (B ⊗ C))"]
    n0_0 -->|"α'_FA,FB,FC"| n0_1
    n0_0 -->|"φ_A,B ⊗' id_FC"| n1_0
    n0_1 -->|"id_FA ⊗' φ_B,C"| n1_1
    n1_0 -->|"φ_A⊗ B, C"| n2_0
    n1_1 -->|"φ_A, B⊗ C"| n2_1
    n2_0 -->|"F(α_A,B,C)"| n2_1
```
>
>
>
> ```mermaid
flowchart LR
    n0_0["I' ⊗' FA"]
    n0_1["F(I) ⊗' FA"]
    n1_0["FA"]
    n1_1["F(I ⊗ A)    \endtikzcd   \hspace2.2em   \begintikzcd[column sep=3.0em, row sep=1.4em]     FA ⊗' I'"]
    n1_2["FA ⊗' F(I)"]
    n2_0["FA"]
    n2_1["F(A ⊗ I)"]
    n2_2["·"]
    n0_0 -->|"φ_0 ⊗' id"| n0_1
    n0_0 -->|"λ'_FA"| n1_0
    n0_1 -->|"φ_I,A"| n1_1
    n1_1 -->|"F(λ_A)"| n1_0
    n1_1 -->|"id ⊗' φ_0"| n1_2
    n1_1 -->|"\rho'_FA"| n2_1
    n1_2 -->|"φ_A,I"| n2_2
    n2_1 -->|"F(\rho_A)"| n2_0
```
>
>   若 $\phi_0, \phi_{A,B}$ 反向（$F(I) \to I'$、$F(A \otimes B) \to FA \otimes' FB$），称为 **Oplax 幺半函子**；若皆为同构，称为**强幺半函子**；若皆为恒等，称为**严格幺半函子**。对称情形下若满足 $\phi_{B,A} \circ \gamma'_{FA,FB} = F(\gamma_{A,B}) \circ \phi_{A,B}$，则称**对称 Lax 幺半函子**。两个 Lax 幺半函子间的**幺半自然变换** $\tau : F \Rightarrow G$ 要求 $\tau_I \circ \phi_0 = \psi_0$ 与 $\tau_{A\otimes B} \circ \phi_{A,B} = \psi_{A,B} \circ (\tau_A \otimes' \tau_B)$。

> [!IMPORTANT] 命题 12.6（Lax 幺半函子保持内部幺半群对象）
> 设 $(F, \phi, \phi_0) : \mathcal{C} \to \mathcal{D}$ 为 Lax 幺半函子。若 $(M, \mu, \eta)$ 是 $\mathcal{C}$ 中的幺半群对象，则 $(F(M), \mu_F, \eta_F)$ 是 $\mathcal{D}$ 中的幺半群对象，其中 $\mu_F := F(\mu) \circ \phi_{M,M}$、$\eta_F := F(\eta) \circ \phi_0$；且 $F$ 保持幺半群同态，诱导函子 $\mathbf{Mon}(F) : \mathbf{Mon}(\mathcal{C}) \to \mathbf{Mon}(\mathcal{D})$。

**证明.** 依次利用 $\phi$ 的自然性、$M$ 的结合律、$F$ 的结合相干六边形及 $\phi$ 的自然性验证结合律：
  
$$
\begin{aligned}
\mu_F \circ (\mu_F \otimes' \mathrm{id}_{FM})
    &= F(\mu \circ (\mu \otimes \mathrm{id}_M)) \circ \phi_{M\otimes M, M} \circ (\phi_{M,M} \otimes' \mathrm{id}_{FM}) \\
    &= F(\mu \circ (\mathrm{id}_M \otimes \mu) \circ \alpha_{M,M,M}) \circ \phi_{M\otimes M, M} \circ (\phi_{M,M} \otimes' \mathrm{id}_{FM}) \\
    &= F(\mu) \circ F(\mathrm{id}_M \otimes \mu) \circ \phi_{M, M\otimes M} \circ (\mathrm{id}_{FM} \otimes' \phi_{M,M}) \circ \alpha' \\
    &= F(\mu) \circ \phi_{M,M} \circ (\mathrm{id}_{FM} \otimes' F(\mu)) \circ (\mathrm{id}_{FM} \otimes' \phi_{M,M}) \circ \alpha' \\
    &= \mu_F \circ (\mathrm{id}_{FM} \otimes' \mu_F) \circ \alpha'_{FM,FM,FM}.
\end{aligned}
$$

  左单位律（右单位律对称）由 $\phi$ 的自然性、$M$ 的左单位律与 $F$ 的左单位方块立得：
  
$$
\begin{aligned}
\mu_F \circ (\eta_F \otimes' \mathrm{id}_{FM})
    &= F(\mu \circ (\eta \otimes \mathrm{id}_M)) \circ \phi_{I,M} \circ (\phi_0 \otimes' \mathrm{id}_{FM}) \\
    &= F(\lambda_M) \circ \phi_{I,M} \circ (\phi_0 \otimes' \mathrm{id}_{FM}) = \lambda'_{FM}.
\end{aligned}
$$

  对幺半群同态 $h : M \to M'$，由 $\phi$ 的自然性得 $F(h) \circ \mu_F = F(\mu' \circ (h \otimes h)) \circ \phi_{M,M} = \mu'_F \circ (Fh \otimes' Fh)$ 及 $F(h) \circ \eta_F = F(h \circ \eta) \circ \phi_0 = \eta'_F$。 $\blacksquare$

由此立刻看到：代数拓扑中带 Künneth 映射的同调函子自动把微分分次代数映为分次代数，而 Haskell 中的任意 `Applicative`（如 `Maybe`、`IO`）都能自动把 `Monoid a` 提升为 `Monoid (f a)`！背后正是下述核心定理。

> [!IMPORTANT] 定理 12.7（应用函子 `Applicative` 与（张量强）Lax 幺半函子的等价）
> 在笛卡尔闭范畴 $(\mathbf{Set}, \times, 1)$（及理想化类型范畴 $\mathbf{Hask}$）中，以下两种赋予自函子 $F : \mathbf{Set} \to \mathbf{Set}$ 的结构**一一对应且完全等价**：
>
> 1. **Lax 幺半结构** $(\mathrm{unit} : 1 \to F(1),\; \mathrm{mult}_{A,B} : FA \times FB \to F(A \times B))$，满足定义 12.5 的结合律与左右单位律；
> 2. **应用函子（`Applicative`）结构** $(\mathrm{pure}_A : A \to FA,\; \circledast_{A,B} : F(B^A) \times FA \to FB)$，满足函子相容律 $F(f)(v) = \mathrm{pure}(f) \circledast v$（等价于 $\mathrm{pure}$ 的自然性与 $\circledast$ 的自然/双自然性）及四条应用法则（记 $\circledast$ 左结合）：
>
> - 恒等律 $\mathrm{pure}(\mathrm{id}_A) \circledast v = v$， 同态律 $\mathrm{pure}(f) \circledast \mathrm{pure}(a) = \mathrm{pure}(f(a))$；
> - 互换律 $u \circledast \mathrm{pure}(a) = \mathrm{pure}(\lambda f.\, f(a)) \circledast u$；
> - 复合律 $\mathrm{pure}(\circ) \circledast u \circledast v \circledast w = u \circledast (v \circledast w)$。
>
>   （注：在一般对称闭幺半范畴 $\mathcal{V}$ 中，对应对象是**张量强 Lax 幺半函子**；在 $\mathbf{Set}$ 中，每个函子自动携带唯一张量强度 $\mathrm{st}_{A,B}(a, fb) = F(\lambda b.\,(a, b))(fb)$。）

**证明.** 记 $\mathrm{const}_a : 1 \to A$ 为 $* \mapsto a$，$\operatorname{ev} : B^A \times A \to B$ 为 $(f, a) \mapsto f(a)$，$\mathrm{pair} : A \to (A \times B)^B$ 为 $a \mapsto (\lambda b.\, (a, b))$。建立显式双向转换：
  
$$
\begin{aligned}
\mathrm{pure}_A(a) &:= F(\mathrm{const}_a)(\mathrm{unit}(*)), &
    ff \circledast fa &:= F(\operatorname{ev})(\mathrm{mult}(ff, fa)); \\
    \mathrm{unit}(*) &:= \mathrm{pure}_1(*), &
    \mathrm{mult}(fa, fb) &:= (\mathrm{pure}(\mathrm{pair}) \circledast fa) \circledast fb.
\end{aligned}
$$

  由函子相容律 $\mathrm{pure}(f) \circledast fa = F(f)(fa)$，立得 $\mathrm{mult}(fa, fb) = F(\mathrm{pair})(fa) \circledast fb$，且结合同态律与复合/互换律自动推出 $\mathrm{pure}$ 与 $\mathrm{mult}$ 的自然性。

  **第一步：互逆性。**由 $(\mathrm{unit}, \mathrm{mult})$ 转 $(\mathrm{pure}, \circledast)$ 再转回：$\mathrm{unit}'(*) = F(\mathrm{id}_1)(\mathrm{unit}(*)) = \mathrm{unit}(*)$；又由 $\mathrm{mult}$ 的自然性与 $\operatorname{ev} \circ (\mathrm{pair} \times \mathrm{id}_B) = \mathrm{id}_{A \times B}$：
  
$$
\mathrm{mult}'(fa, fb) = F(\operatorname{ev} \circ (\mathrm{pair} \times \mathrm{id}_B))(\mathrm{mult}(fa, fb)) = \mathrm{mult}(fa, fb).
$$

  反之，由 $(\mathrm{pure}, \circledast)$ 转回：由 $\mathrm{pure}$ 自然性得 $\mathrm{pure}'(a) = F(\mathrm{const}_a)(\mathrm{pure}_1(*)) = \mathrm{pure}_A(a)$；结合 $F(g)(x) = \mathrm{pure}(g) \circledast x$ 与复合律，
  
$$
\begin{aligned}
ff \circledast' fa
    &= \mathrm{pure}(\operatorname{ev}) \circledast (\mathrm{pure}(\mathrm{pair}) \circledast ff \circledast fa) \\
    &= \mathrm{pure}(\lambda f.\,\lambda a.\, \operatorname{ev}(f, a)) \circledast ff \circledast fa
     = \mathrm{pure}(\mathrm{id}_{B^A}) \circledast ff \circledast fa = ff \circledast fa.
\end{aligned}
$$

  **第二步：法则等价性。**记 $u_0 = \mathrm{unit}(*)$。由 Lax 幺半法则推 `Applicative`：
  
- *恒等律*：
    
$$
\begin{aligned}
\mathrm{pure}(\mathrm{id}_A) \circledast v
      &= F\bigl(\operatorname{ev} \circ (\mathrm{const}_{\mathrm{id}_A} \times \mathrm{id}_A)\bigr)\bigl(\mathrm{mult}(u_0, v)\bigr) \\
      &= F(\lambda_A)\bigl(\mathrm{mult}(u_0, v)\bigr) = v;
\end{aligned}
$$
- *同态律*：
    
$$
\begin{aligned}
\mathrm{pure}(f) \circledast \mathrm{pure}(a)
      &= F(\mathrm{const}_{f(a)} \circ \lambda_1)\bigl(\mathrm{mult}(u_0, u_0)\bigr) \\
      &= F(\mathrm{const}_{f(a)})(u_0) = \mathrm{pure}(f(a));
\end{aligned}
$$
- *函子相容律*、*互换律*与*复合律*分别直接由左右单位方块与结合六边形推出（详验见习题 12.3）。

  反向地，由 `Applicative` 推 Lax 幺半法则：例如左单位律为
  
$$
\begin{aligned}
F(\lambda_A)(\mathrm{mult}(\mathrm{pure}(*), fa))
    &= F(\lambda_A)(\mathrm{pure}(\lambda a.\,(*, a)) \circledast fa) \\
    &= F(\lambda_A \circ (\lambda a.\,(*, a)))(fa) = fa,
\end{aligned}
$$

  右单位律由互换律推出，结合六边形由复合律反复展开即得。 $\blacksquare$

这一等价道破了 `Applicative` 的本质：相比需要动态依赖前一步结果的 `Monad`，`Applicative` 捕捉的正是**静态可并行的效应张量汇总**（$\mathrm{mult} : FA \times FB \to F(A \times B)$）！

## 12.3 闭幺半范畴、线性逻辑与资源敏感类型

把第 9 章笛卡尔闭范畴中的积 $\times$ 替换为一般对称张量积 $\otimes$，便迈入**闭幺半范畴**与**线性逻辑**的疆域。

> [!NOTE] 定义 12.8（对称闭幺半范畴）
> 称对称幺半范畴 $(\mathcal{C}, \otimes, I, \gamma)$ 为**对称闭幺半范畴**，若对每个对象 $A \in \operatorname{Ob}(\mathcal{C})$，函子 $(- \otimes A) : \mathcal{C} \to \mathcal{C}$ 均存在右伴随 $[A, -] : \mathcal{C} \to \mathcal{C}$（**内部态射对象 internal hom**），即存在关于 $X, B$ 自然的**张量–Hom 伴随**双射：
>
> $$
> \mathcal{C}(X \otimes A, B) \;\cong\; \mathcal{C}(X, [A, B]).
> $$
>
>   该伴随的余单位称为**内部求值态射** $\operatorname{ev}_{A,B} : [A, B] \otimes A \to B$，转置态射 $\operatorname{curry}(f) : X \to [A, B]$ 称**线性柯里化**。（非对称情形下左右张量可分别配备左、右内部 Hom。）

#### 例 12.9（四大经典闭幺半范畴与“非笛卡尔性”）

  
1. **向量空间范畴 $(\mathbf{Vect}_k, \otimes_k, k, \operatorname{Hom}_k(-,-))$**：双线性映射 $U \times V \to W$ 同时对应线性映射 $U \otimes_k V \to W$ 与 $U \to \operatorname{Hom}_k(V, W)$，构成原型张量–Hom 伴随。
2. **阿贝尔群与模范畴**：$(\mathbf{Ab}, \otimes_\mathbb{Z}, \mathbb{Z}, \operatorname{Hom}_\mathbb{Z})$ 以及交换环 $R$ 上的模范畴 $(\mathbf{Mod}_R, \otimes_R, R, \operatorname{Hom}_R)$ 皆为对称闭幺半范畴。
3. **链复形范畴 $(\mathbf{Ch}_R, \otimes_R, R, \underline{\operatorname{Hom}}_R)$（对交换环 $R$）**：第 10 章同调代数与导出函子 $\otimes^{\mathbb{L}}, \mathbb{R}\operatorname{Hom}$ 的舞台。
4. **笛卡尔闭范畴**：$\otimes = \times$ 且 $I = 1$ 时的特例（第 9 章）。

  请留意 $(\mathbf{Vect}_k, \otimes_k, k)$ 与 CCC 的鸿沟：在 $\mathbf{Vect}_k$ 中**不存在**满足余单位律的自然对角复制 $\Delta_V : V \to V \otimes_k V$（因 $v \mapsto v \otimes v$ 是**二次映射而非线性映射**：$(\lambda v) \otimes (\lambda v) = \lambda^2(v \otimes v) \neq \lambda(v \otimes v)$），也**不存在**满足 $!_k = \mathrm{id}_k$ 的自然丢弃 $!_V : V \to k$。

1976 年 Thomas Fox 证明了一条深刻的刚性定理：一旦允许自然复制与丢弃，张量积就被迫退化为笛卡尔积！

> [!IMPORTANT] 命题 12.10（Fox 定理：自然余幺半群迫使张量退化为积）
> 设 $(\mathcal{C}, \otimes, I, \gamma)$ 为对称幺半范畴。则 $\otimes$ 为范畴积且 $I$ 为终对象，当且仅当每个对象 $A \in \mathcal{C}$ 均配备余交换余幺半群结构 $(A, \Delta_A : A \to A \otimes A,\; !_A : A \to I)$，满足：
>
> 1. **自然性**：任意态射 $f : A \to B$ 皆满足 $\Delta_B \circ f = (f \otimes f) \circ \Delta_A$ 与 $!_B \circ f = !_A$；
> 2. **幺半相容性**：$!_I = \mathrm{id}_I$、$!_{A\otimes B} = \lambda_I \circ (!_A \otimes !_B)$，且 $\Delta_{A \otimes B} = (\mathrm{id}_A \otimes \gamma_{A,B} \otimes \mathrm{id}_B) \circ (\Delta_A \otimes \Delta_B)$。

**证明.** ($\Rightarrow$) 当 $\otimes = \times,\; I = 1$ 时，$\Delta_A = \langle \mathrm{id}_A, \mathrm{id}_A \rangle$ 与唯一态射 $!_A : A \to 1$ 由泛性质自动满足上述条件。

  ($\Leftarrow$) 先证 $I$ 为终对象：对任意 $f : A \to I$，由 $!$ 自然性与 $!_I = \mathrm{id}_I$ 得 $f = !_I \circ f = !_A$，故唯一。定义投影 $\pi_1 := \rho_A \circ (\mathrm{id}_A \otimes !_B) : A \otimes B \to A$ 与 $\pi_2 := \lambda_B \circ (!_A \otimes \mathrm{id}_B) : A \otimes B \to B$。任给 $f : X \to A$、$g : X \to B$，令 $\langle f, g \rangle := (f \otimes g) \circ \Delta_X$。由 $!$ 与 $\rho$ 的自然性及右余单位律：
  
$$
\begin{aligned}
\pi_1 \circ \langle f, g \rangle
    &= \rho_A \circ (f \otimes (!_B \circ g)) \circ \Delta_X
     = \rho_A \circ (f \otimes !_X) \circ \Delta_X \\
    &= f \circ \rho_X \circ (\mathrm{id}_X \otimes !_X) \circ \Delta_X = f,
\end{aligned}
$$

  对称得 $\pi_2 \circ \langle f, g \rangle = g$。再证唯一性：若 $h : X \to A \otimes B$ 满足 $\pi_1 \circ h = f$ 与 $\pi_2 \circ h = g$，先由 $\Delta_{A\otimes B}$ 的幺半相容性与两个分量的余单位律（由 $\gamma$ 自然性与 $\gamma_{I,I}=\mathrm{id}_{I\otimes I}$ 得 $(!_B \otimes !_A)\circ\gamma_{A,B} = !_A \otimes !_B$）算出
  
$$
\begin{aligned}
(\pi_1 \otimes \pi_2) \circ \Delta_{A \otimes B}
    &= (\rho_A \circ (\mathrm{id}_A \otimes !_A) \circ \Delta_A) \otimes (\lambda_B \circ (!_B \otimes \mathrm{id}_B) \circ \Delta_B) \\
    &= \mathrm{id}_A \otimes \mathrm{id}_B = \mathrm{id}_{A \otimes B},
\end{aligned}
$$

  于是借助 $\Delta$ 的自然性 $\Delta_{A\otimes B} \circ h = (h \otimes h) \circ \Delta_X$ 立得
  
$$
\langle f, g \rangle = ((\pi_1 \circ h) \otimes (\pi_2 \circ h)) \circ \Delta_X = (\pi_1 \otimes \pi_2) \circ \Delta_{A\otimes B} \circ h = h.
$$

  故 $(A \otimes B, \pi_1, \pi_2)$ 确为 $A$ 与 $B$ 的范畴积。 $\blacksquare$

Fox 定理直击逻辑与类型系统的核心：在直觉主义逻辑中，**紧缩规则（$\Delta$）**允许随意复制前提，**弱化规则（$!$）**允许随意丢弃前提。1987 年 Girard 创立**线性逻辑（Linear Logic）**，删去无约束的紧缩与弱化，把命题重塑为**必须精确消费一次的资源**：

- **乘法连接词**：并行资源张量 $A \otimes B$、**线性蕴含 $A \mathrel{-\mkern-4.5mu\circ} B$**（即闭幺半范畴的内部态射对象 $[A, B]$：精确消耗一份 $A$ 产出一份 $B$）与单位 $I$；
- **加法连接词**：积 $A \mathbin{\&} B$（外部选择：任选其一消费，不可兼得）与余积 $A \oplus B$（内部选择）；
- **指数模态（Of-course 余单子）$!A$**：线性逻辑模型中的对称幺半余单子，使每个 $!A$ 携带典范余幺半群结构 $(\Delta : {!A} \to {!A} \otimes {!A},\; \varepsilon : {!A} \to I)$，对可复用数据**有控制地重启复制与丢弃**。Girard 翻译将直觉主义蕴含分解为 $(A \Rightarrow B) \equiv ({!A}) \mathrel{-\mkern-4.5mu\circ} B$（即 $!$ 的余 Kleisli 范畴重回笛卡尔闭范畴）。

这一理论在现代编程语言中直接落地：**Rust 所有权与移动语义**将默认非 `Copy` 值（如 `String`、`File`）建模为仿射线性资源（传值即消费所有权，编译期根除二次释放与悬垂指针），而显式的 `Copy`/`Clone` 扮演受控余单子 $!$；**Linear Haskell（`-XLinearTypes`）**则把线性函数箭头 `a %1 -> b`（即 $A \mathrel{-\mkern-4.5mu\circ} B$）与无约束包装 `Ur a`（即 $!A$）直接写进类型系统！

## 12.4 辫幺半范畴、刚性/紧闭范畴、匕首范畴与量子过程

当弦图导线进入三维空间，交叉需区分“上跨”与“下穿”，进而允许导线 U 形掉头与共轭转置，我们便步入辫幺半范畴、紧闭范畴与范畴量子力学。

> [!NOTE] 定义 12.11（辫幺半范畴）
> **辫幺半范畴（braided monoidal category）**是配备自然同构族（**编织**）$\sigma_{A,B} : A \otimes B \xrightarrow{\cong} B \otimes A$ 的幺半范畴，满足两条**六边形公理（Hexagon Axioms）**：
>
> ```mermaid
flowchart LR
    n0_0["(A ⊗ B) ⊗ C"]
    n0_1["A ⊗ (B ⊗ C)"]
    n1_0["(B ⊗ A) ⊗ C"]
    n1_1["(B ⊗ C) ⊗ A"]
    n2_0["B ⊗ (A ⊗ C)"]
    n2_1["B ⊗ (C ⊗ A)"]
    n0_0 -->|"α_A,B,C"| n0_1
    n0_0 -->|"σ_A,B ⊗ id_C"| n1_0
    n0_1 -->|"σ_A, B⊗ C"| n1_1
    n1_0 -->|"α_B,A,C"| n2_0
    n1_1 -->|"α_B,C,A"| n2_1
    n2_0 -->|"id_B ⊗ σ_A,C"| n2_1
```
>
>   以及对偶六边形公理 $\alpha^{-1}_{C,A,B} \circ \sigma_{A \otimes B, C} \circ \alpha^{-1}_{A,B,C} = (\sigma_{A,C} \otimes \mathrm{id}_B) \circ \alpha^{-1}_{A,C,B} \circ (\mathrm{id}_A \otimes \sigma_{B,C})$。

一般地 $\sigma_{B,A} \circ \sigma_{A,B} \neq \mathrm{id}_{A \otimes B}$，$n$ 股导线的编织生成满足 Yang–Baxter 方程（习题 12.4）的 Artin **辫群 $B_n$**，是纽结不变量、量子群表示与拓扑任意子（anyons）的代数骨架。仅当 $\sigma_{B,A} \circ \sigma_{A,B} = \mathrm{id}$ 时两条六边形重合，退化为**对称幺半范畴**（对称群 $S_n$）。

> [!NOTE] 定义 12.12（对偶对象、刚性范畴与紧闭范畴）
> 在对称幺半范畴 $(\mathcal{C}, \otimes, I, \gamma)$ 中，对象 $A$ 的**对偶对象**是三元组 $(A^*, \eta_A, \varepsilon_A)$，包含**杯（cup）** $\eta_A : I \to A \otimes A^*$ 与**帽（cap）** $\varepsilon_A : A^* \otimes A \to I$，满足两条**蛇形等式（snake / yanking equations）**：
>
> $$
> (\mathrm{id}_A \otimes \varepsilon_A) \circ (\eta_A \otimes \mathrm{id}_A) = \mathrm{id}_A, \qquad
>     (\varepsilon_A \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_{A^*} \otimes \eta_A) = \mathrm{id}_{A^*}.
> $$
>
>   若每个对象皆有对偶，称 $\mathcal{C}$ 为**紧闭范畴（compact closed category）**（非对称情形区分左右对偶，皆存在则称**刚性 / 自治范畴**）。

紧闭范畴自动闭且 $[A, B] \cong A^* \otimes B$。经典实例包括：**$\mathbf{FdVect}_k$**（$V^* = \operatorname{Hom}_k(V, k)$，$\eta_V(1) = \sum_i e_i \otimes e^i$，$\varepsilon_V(\varphi \otimes v) = \varphi(v)$；注意无穷维 $\mathbf{Vect}_k$ 非紧闭！）、**$(\mathbf{Rel}, \times, 1)$**（$X^* = X$，杯帽皆为对角关系），以及 $n$-维**配边范畴 $\mathbf{Cob}_n$**（其到 $\mathbf{FdVect}_k$ 的对称幺半函子即拓扑量子场论 TQFT）。在弦图中，蛇形等式就是把 S 形导线一拉就直：

```mermaid
flowchart LR
    inA((A)) --> bend1["杯 η_A (I → A⊗A*)"]
    bend1 -->|"A*"| bend2["帽 ε_A (A*⊗A → I)"]
    bend2 --> outA((A))
    eq["等价于拉直"] --- idA["id_A : A → A"]
```

> [!IMPORTANT] 命题 12.13（范畴迹、范畴维数与迹的循环性）
> 在紧闭范畴 $(\mathcal{C}, \otimes, I, \gamma)$ 中，对任意自态射 $f : A \to A$，定义其**范畴迹** $\operatorname{Tr}(f) \in \mathcal{C}(I, I)$ 与对象**范畴维数** $\dim(A)$ 为：
>
> $$
> \operatorname{Tr}(f) := \varepsilon_A \circ \gamma_{A, A^*} \circ (f \otimes \mathrm{id}_{A^*}) \circ \eta_A, \qquad
>     \dim(A) := \operatorname{Tr}(\mathrm{id}_A).
> $$
>
>   （在 $\mathbf{FdVect}_k$ 中，$\operatorname{Tr}(f) = \sum_i f_{ii}$ 且 $\dim(V) = \dim_k V \in k$。）对任意 $f : A \to B$ 与 $g : B \to A$，均成立**循环不变性** $\operatorname{Tr}(g \circ f) = \operatorname{Tr}(f \circ g)$。

**证明.** 为任意 $f : A \to B$ 定义其对偶态射 $f^* := (\varepsilon_B \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_{B^*} \otimes f \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_{B^*} \otimes \eta_A) : B^* \to A^*$。借助互换律与蛇形等式可立得两条**滑动引理**：（1）*帽滑动* $\varepsilon_A \circ (f^* \otimes \mathrm{id}_A) = \varepsilon_B \circ (\mathrm{id}_{B^*} \otimes f)$（因 $f$ 与 $\varepsilon_A$ 作用于不相交因子，换序后消去 $(\mathrm{id}_A \otimes \varepsilon_A) \circ (\eta_A \otimes \mathrm{id}_A) = \mathrm{id}_A$）；（2）*杯滑动* $(\mathrm{id}_B \otimes f^*) \circ \eta_B = (f \otimes \mathrm{id}_{A^*}) \circ \eta_A$（换序后消去 $B$ 的蛇形等式）。据此精确推导：
  
$$
\begin{aligned}
\operatorname{Tr}(g \circ f)
    &= \varepsilon_A \circ \gamma_{A, A^*} \circ (g \otimes \mathrm{id}_{A^*}) \circ (f \otimes \mathrm{id}_{A^*}) \circ \eta_A \\
    &= \varepsilon_A \circ \gamma_{A, A^*} \circ (g \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_B \otimes f^*) \circ \eta_B \\
    &= \varepsilon_A \circ (f^* \otimes \mathrm{id}_A) \circ (\mathrm{id}_{B^*} \otimes g) \circ \gamma_{B, B^*} \circ \eta_B \\
    &= \varepsilon_B \circ (\mathrm{id}_{B^*} \otimes (f \circ g)) \circ \gamma_{B, B^*} \circ \eta_B \\
    &= \varepsilon_B \circ \gamma_{B, B^*} \circ ((f \circ g) \otimes \mathrm{id}_{B^*}) \circ \eta_B = \operatorname{Tr}(f \circ g),
\end{aligned}
$$

  其中第二步用杯滑动，第三、五步用 $\gamma$ 的自然性，第四步用帽滑动（弦图上即把 $f$ 沿封闭迹环绕过杯帽滑到 $g$ 的另一侧）。 $\blacksquare$

> [!NOTE] 定义 12.14（匕首对称幺半范畴与 $\dagger$-紧闭范畴）
> **匕首对称幺半范畴（$\dagger$-SMC）**是配备恒等于对象的对合反变函子 $(-)^\dagger : \mathcal{C}^{\mathrm{op}} \to \mathcal{C}$（$(f^\dagger)^\dagger = f$、$(g \circ f)^\dagger = f^\dagger \circ g^\dagger$）的对称幺半范畴，要求 $(f \otimes g)^\dagger = f^\dagger \otimes g^\dagger$ 且 $\alpha, \lambda, \rho, \gamma$ 皆为幺正态射（$u^\dagger = u^{-1}$）。若它还紧闭且 $\varepsilon_A = \eta_A^\dagger \circ \gamma_{A^*, A}$，则称**$\dagger$-紧闭范畴**。

有限维复希尔伯特空间范畴 $\mathbf{FHilb}$ 是原型 $\dagger$-紧闭范畴：$f^\dagger$ 为共轭转置，态 $|\psi\rangle : \mathbb{C} \to H$，效应 $\langle \varphi| = |\varphi\rangle^\dagger : H \to \mathbb{C}$，内积即 $\langle \varphi | \psi \rangle \in \mathbb{C}$。

#### 例 12.15（弦图一秒看穿量子隐形传态协议与 ZX-演算）

  在 $\mathbf{FHilb}$ 中，对单量子比特 $H = \mathbb{C}^2$ 取计算基 $\{|0\rangle, |1\rangle\}$（$H^* \cong H$）。杯 $\eta = |00\rangle + |11\rangle : \mathbb{C} \to H \otimes H$ 是最大纠缠 Bell 态 $|\Phi^+\rangle$，帽 $\varepsilon = \eta^\dagger = \langle 00| + \langle 11|$ 是 Bell 投影测量。

  在**量子隐形传态**中，Alice 手持未知态 $|\psi\rangle : \mathbb{C} \to H$ 并与 Bob 共享归一化 Bell 态 $\frac{1}{\sqrt{2}}\eta$。Alice 实施 4 组 Bell 基联合测量，对应 4 个 Pauli 幺正门 $U_k \in \{I, X, Z, XZ\}$ 扭转的帽效应 $\frac{1}{\sqrt{2}}\varepsilon \circ (U_k \otimes \mathrm{id}_H)$。一旦测得结果 $k$（等概率 $1/4$），由蛇形等式，Bob 端状态立刻化为：
  
$$
\begin{aligned}
&\;\tfrac{1}{2}(\varepsilon \otimes \mathrm{id}_H) \circ (U_k \otimes \mathrm{id}_H \otimes \mathrm{id}_H) \circ (|\psi\rangle \otimes \eta) \\
    &= \tfrac{1}{2}\big((\varepsilon \otimes \mathrm{id}_H) \circ (\mathrm{id}_H \otimes \eta)\big) \circ U_k \circ |\psi\rangle = \tfrac{1}{2} U_k |\psi\rangle.
\end{aligned}
$$

  Alice 经经典信道告知 2 比特结果 $k$，Bob 施加幺正校正 $U_k^\dagger$ 即精确还原 $U_k^\dagger U_k |\psi\rangle = |\psi\rangle$！进一步，Coecke 与 Duncan 在紧闭弦图上引入一对互补的 Frobenius 蜘蛛代数（绿 $Z$-蜘蛛与红 $X$-蜘蛛），建立完备的**ZX-演算**，成为当代量子线路化简与纠错编译的核心形式系统。

> [!WARNING] 笛卡尔幻觉与“并非每个 `Applicative` 都是 `Monad`”
> 1. **把 $\otimes$ 误当成笛卡尔积 $\times$**：一般幺半范畴并无投影 $A \otimes B \to A$ 或复制 $\Delta : A \to A \otimes A$；Fox 定理表明，一旦所有对象拥有自然余幺半群，张量积便强制塌缩为积。
> 2. **混淆 `Applicative` 与 `Monad`**：任意 `Monad` 皆导出 `Applicative`，但反之不然！典型反例是按位配对的 `ZipList`（无法配备与其 `Applicative` 相容的 `Monad` 实例）以及当 $|W| \ge 2$ 时累积幺半群日志的 `Const w`（根本不存在任何满足单子定律的 `join`）：它们都是合法的 Lax 幺半函子，却不可提升为相容的单子。

> [!NOTE] 幺半结构的阶梯：一张蓝图统摄代数、逻辑、编程与物理
> **幺半范畴**（弦图、内部幺半群、单子与 `Applicative`）$\longrightarrow$ **辫 / 对称幺半范畴**（辫群 $B_n$、Yang–Baxter 方程）$\longrightarrow$ **对称闭幺半范畴**（$A \mathrel{-\mkern-4.5mu\circ} B$、线性逻辑、Rust 所有权与 Linear Haskell）$\longrightarrow$ **紧闭与 $\dagger$-紧闭范畴**（范畴迹、TQFT、量子隐形传态与 ZX-演算）；若反向加入自然余幺半群 $(\Delta, !)$，则由 Fox 定理回到**笛卡尔闭范畴**与无约束 $\lambda$ 演算。

——

#### 代码与类型镜像：`Applicative` 与 Lax 幺半函子等价、紧闭迹与量子隐形传态

**Haskell 实现**（Lax 幺半函子与 `Applicative` 双向转换及非单子实例）：

```haskell
class Functor f => LaxMonoidal f where
  unit :: f ()
  mult :: (f a, f b) -> f (a, b)

-- 方向一: LaxMonoidal 导出 Applicative (pure, ap)
pureFromLax :: LaxMonoidal f => a -> f a
pureFromLax a = fmap (const a) unit

apFromLax :: LaxMonoidal f => f (a -> b) -> f a -> f b
apFromLax ff fa = fmap (\(f, a) -> f a) (mult (ff, fa))

-- 方向二: Applicative 导出 LaxMonoidal (unit, mult)
unitFromApp :: Applicative f => f ()
unitFromApp = pure ()

multFromApp :: Applicative f => (f a, f b) -> f (a, b)
multFromApp (fa, fb) = (,) <$> fa <*> fb

-- 非 Monad 的 Lax 幺半函子 1: Const w (累积幺半群日志)
newtype Const w a = Const { getConst :: w } deriving (Show, Eq)
instance Functor (Const w) where fmap _ (Const w) = Const w
instance Monoid w => LaxMonoidal (Const w) where
  unit = Const mempty
  mult (Const w1, Const w2) = Const (w1 <> w2)

-- 非 Monad 的 Lax 幺半函子 2: ZipList (按位并行拉链)
newtype ZipList a = ZipList { getZip :: [a] } deriving (Show, Eq)
instance Functor ZipList where
  fmap g (ZipList xs) = ZipList (map g xs)
instance LaxMonoidal ZipList where
  unit = ZipList (repeat ())
  mult (ZipList xs, ZipList ys) = ZipList (zip xs ys)
```

  **TypeScript 实现**（$\mathbf{FHilb}$ 紧闭杯/帽、蛇形等式、范畴迹与量子隐形传态）：

```typescript
type Mat = number[][];
function matMul(A: Mat, B: Mat): Mat {
  const m = A.length, k = B.length, n = B[0].length;
  return Array.from({ length: m }, (_, i) =>
    Array.from({ length: n }, (_, j) => {
      let s = 0;
      for (let t = 0; t < k; t++) s += A[i][t] * B[t][j];
      return s;
    })
  );
}
function kron(A: Mat, B: Mat): Mat {
  const rA = A.length, cA = A[0].length;
  const rB = B.length, cB = B[0].length;
  const out: Mat = Array.from({ length: rA * rB }, () =>
    Array(cA * cB).fill(0)
  );
  for (let i = 0; i < rA; i++)
    for (let j = 0; j < cA; j++)
      for (let p = 0; p < rB; p++)
        for (let q = 0; q < cB; q++)
          out[i * rB + p][j * cB + q] = A[i][j] * B[p][q];
  return out;
}
const eye = (d: number): Mat =>
  Array.from({ length: d }, (_, i) =>
    Array.from({ length: d }, (_, j) => (i === j ? 1 : 0))
  );

// 紧闭结构: 杯 eta, 帽 eps, 对称 swap
function cup(d: number): Mat {
  const v: Mat = Array.from({ length: d * d }, () => [0]);
  for (let i = 0; i < d; i++) v[i * d + i][0] = 1;
  return v;
}
const cap = (d: number): Mat => [cup(d).map(r => r[0])];
function swap(d: number): Mat {
  const S: Mat = Array.from({ length: d * d }, () =>
    Array(d * d).fill(0)
  );
  for (let i = 0; i < d; i++)
    for (let j = 0; j < d; j++) S[j * d + i][i * d + j] = 1;
  return S;
}

// 1. 验证蛇形等式: (id x eps) o (eta x id) == id
const snake2 = matMul(kron(eye(2), cap(2)), kron(cup(2), eye(2)));
// 2. 范畴迹: Tr(f) = eps o swap o (f x id) o eta
function categoricalTrace(f: Mat): number {
  const d = f.length;
  const s1 = matMul(kron(f, eye(d)), cup(d));
  return matMul(cap(d), matMul(swap(d), s1))[0][0];
}
// 3. 量子隐形传态 (以 Pauli-Z 测量分支为例)
const psi: Mat = [[0.6], [0.8]]; // 待传送量子态 |psi>
const Z: Mat = [[1, 0], [0, -1]];
const rawBob = matMul(
  kron(cap(2), eye(2)),
  matMul(kron(kron(Z, eye(2)), eye(2)), kron(psi, cup(2)))
);
const recovered = matMul(Z, rawBob); // 幺正校正后精确恢复 [[0.6],[0.8]]
```

——

## 本章习题

1. **12.1** **[基础]**  **有限积诱导对称幺半范畴**：设范畴 $\mathcal{C}$ 具有终对象 $1$ 与所有二元积。利用积的泛性质典范构造自然同构 $\alpha_{A,B,C} : (A \times B) \times C \xrightarrow{\cong} A \times (B \times C)$、$\lambda_A : 1 \times A \xrightarrow{\cong} A$、$\rho_A : A \times 1 \xrightarrow{\cong} A$ 与 $\gamma_{A,B} : A \times B \xrightarrow{\cong} B \times A$，并验证五边形公理与三角形公理。
2. **12.2** **[基础]**  **对称闭幺半范畴中的内部复合与指数律**：在对称闭幺半范畴 $(\mathcal{C}, \otimes, I, [-,-])$ 中，仅利用伴随 $(- \otimes A) \dashv [A, -]$ 与余单位 $\operatorname{ev}_{A,B} : [A, B] \otimes A \to B$，典范构造内部复合态射 $\mathrm{comp}_{A,B,C} : [B, C] \otimes [A, B] \to [A, C]$ 与内部恒等 $u_A : I \to [A, A]$，并利用米田引理证明自然同构 $[I, A] \cong A$ 与 $[A \otimes B, C] \cong [A, [B, C]]$。
3. **12.3** **[进阶]**  **Lax 幺半函子与 `Applicative` 的法则深检**：设 $(F, \mathrm{unit}, \mathrm{mult})$ 是 $(\mathbf{Set}, \times, 1)$ 上的 Lax 幺半函子，按定理 12.7 定义 $(\mathrm{pure}, \circledast)$。（1）详细验证 `Applicative` 的互换律 $u \circledast \mathrm{pure}(a) = \mathrm{pure}(\lambda f.\, f(a)) \circledast u$ 与复合律 $\mathrm{pure}(\circ) \circledast u \circledast v \circledast w = u \circledast (v \circledast w)$；（2）设 $W$ 为至少含两个元素的幺半群，证明对常值函子 $\mathrm{Const}_W(A) = W$ 不可能定义出满足单子单位律（特别是 $\mathrm{join}_A \circ \eta_{TA} = \mathrm{id}_{TA}$）的 $\mathrm{join}_A : \mathrm{Const}_W(\mathrm{Const}_W(A)) \to \mathrm{Const}_W(A)$。
4. **12.4** **[进阶]**  **Yang–Baxter 方程与非克隆刚性**：（1）在严格辫幺半范畴中，仅用编织 $\sigma$ 的自然性与两条六边形公理（定义 12.11），证明对任意对象 $A, B, C$ 成立 Yang–Baxter 方程：
  
$$
(\sigma_{B,C} \otimes \mathrm{id}_A) \circ (\mathrm{id}_B \otimes \sigma_{A,C}) \circ (\sigma_{A,B} \otimes \mathrm{id}_C)
    = (\mathrm{id}_C \otimes \sigma_{A,B}) \circ (\sigma_{A,C} \otimes \mathrm{id}_B) \circ (\mathrm{id}_A \otimes \sigma_{B,C}).
$$

  （2）利用 Fox 定理（命题 12.10）解释为何 $(\mathbf{Vect}_k, \otimes_k, k)$ 上不存在满足全部自然性与幺半相容条件的余幺半群结构 $(\Delta_V, !_V)$。
5. **12.5** **[挑战]**  **紧闭范畴的迹乘法性与对偶不变性**：设 $(\mathcal{C}, \otimes, I, \gamma)$ 为紧闭范畴，范畴迹与维数如命题 12.13 所定义。首先证明 $(A \otimes B)^* \cong B^* \otimes A^*$（给出杯与帽的显式构造并验证蛇形等式），进而证明：（1）对任意 $f : A \to A$ 与 $g : B \to B$，成立 $\operatorname{Tr}(f \otimes g) = \operatorname{Tr}(f) \circ \operatorname{Tr}(g)$（在 $\mathcal{C}(I,I)$ 的复合乘法下），从而 $\dim(A \otimes B) = \dim(A) \cdot \dim(B)$；（2）对任意 $f : A \to A$ 成立 $\operatorname{Tr}(f^*) = \operatorname{Tr}(f)$，且任意同构 $h : A \xrightarrow{\cong} B$ 满足共轭不变性 $\operatorname{Tr}(h \circ f \circ h^{-1}) = \operatorname{Tr}(f)$。
6. **12.6** **[编程]**  **并集错误验证器与完整量子隐形传态仿真**：（1）在 Haskell 中为 `data Validation e a = Failure e | Success a`（要求 `Semigroup e` 或 `Monoid e`）实现 `LaxMonoidal` 实例，并通过本章 `pureFromLax`/`apFromLax` 自动导出 `Applicative` 实例，演示它如何在表单校验中一次并行收集多个错误（与 `Either e` 的单子短路对比）；（2）在 TypeScript 中将本章的紧闭矩阵引擎扩展到复数矩阵，验证全部 4 组 Pauli 测量分支 $\{I, X, Z, XZ\}$ 下的量子隐形传态都能精确恢复任意复量子比特 $|\psi\rangle = \alpha|0\rangle + \beta|1\rangle$，并编写自动测试断言蛇形等式与迹的循环性 $\operatorname{Tr}(AB) = \operatorname{Tr}(BA)$。
