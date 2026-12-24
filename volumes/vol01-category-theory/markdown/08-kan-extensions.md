# 第 8 章 Kan 扩张与端/余端演算

> [!TIP] 从 $2^x$ 的延拓到范畴论的微积分
> 数学中普遍存在**扩张问题**（extension problem）。一个初等引例来自指数函数：从自然数幂 $2^n$ 出发，按代数律依次延拓到整数 $\mathbb{Z}$ 和有理数 $\mathbb{Q}$，得到保序映射 $2^{(-)} \colon (\mathbb{Q}, \le) \to (\mathbb{R}_{>0}, \le)$。但如何将其进一步延拓为实数指数函数 $2^{(-)} \colon (\mathbb{R}, \le) \to (\mathbb{R}_{>0}, \le)$？此时已无有限算术公式可用，需依赖 $\mathbb{R}_{>0}$ 的完备性——从左侧用所有有理下界逼近（上确界 $\sup_{q \le x} 2^q$），或从右侧用所有有理上界逼近（下确界 $\inf_{x \le q} 2^q$）。
>
> 将这一思想提升到一般范畴中：给定函子 $F \colon \mathcal{C} \to \mathcal{E}$ 与 $K \colon \mathcal{C} \to \mathcal{D}$，在一般情形下沿着 $K$ 的“严格扩张”未必存在（例如 $K$ 可能把不同态射粘合在一起，或并非子范畴嵌入）。因此我们退一步，寻求“从左侧或右侧最贴近扩张的万有逼近”——即 **Kan 扩张**（Kan extension）。在范畴论中，Kan 扩张具有高度的统一性：极限、余极限、伴随、米田引理、单子以及同调代数中的导出函子，均可统一表述为 Kan 扩张的特例。
>
> 而若要高效地*计算* Kan 扩张，就需要一套类似于微积分的符号演算——**端（end）与余端（coend）演算**。借由积分记号 $\int_c$ 与 $\int^c$、Fubini 换序定理以及类似于 Dirac $\delta$ 函数的“忍者米田引理”，繁琐的图表追逐可在数行代数变形中化繁为简。

## 8.1 Kan 扩张的定义与逐点逗号公式

### 8.1.1 左、右 Kan 扩张的泛性质与伴随刻画

> [!NOTE] 定义 8.1（左、右 Kan 扩张）
> 设 $F \colon \mathcal{C} \to \mathcal{E}$ 与 $K \colon \mathcal{C} \to \mathcal{D}$ 为两个函子。
>
> - $F$ 沿 $K$ 的**左 Kan 扩张**（left Kan extension）是一个二元组 $(\operatorname{Lan}_K F \colon \mathcal{D} \to \mathcal{E},\; \eta \colon F \Rightarrow \operatorname{Lan}_K F \circ K)$，满足：对任意函子 $G \colon \mathcal{D} \to \mathcal{E}$ 及自然变换 $\gamma \colon F \Rightarrow G \circ K$，存在**唯一**自然变换 $\alpha \colon \operatorname{Lan}_K F \Rightarrow G$ 使得 $\gamma = (\alpha K) \circ \eta$（即下左粘贴图成立）。
> - 对偶地，$F$ 沿 $K$ 的**右 Kan 扩张**（right Kan extension）是一个二元组 $(\operatorname{Ran}_K F \colon \mathcal{D} \to \mathcal{E},\; \varepsilon \colon \operatorname{Ran}_K F \circ K \Rightarrow F)$，满足：对任意函子 $G \colon \mathcal{D} \to \mathcal{E}$ 及自然变换 $\delta \colon G \circ K \Rightarrow F$，存在**唯一**自然变换 $\beta \colon G \Rightarrow \operatorname{Ran}_K F$ 使得 $\delta = \varepsilon \circ (\beta K)$（即下右粘贴图成立）。
>
>
> ```mermaid
flowchart LR
    n0_0["C"]
    n0_1["E"]
    n1_0["D       \endtikzcd \quad \begintikzcd[column sep=4.0em, row sep=3.0em] C"]
    n1_1["E"]
    n2_0["D"]
    n0_0 -->|"F"| n0_1
    n0_0 -->|"K"| n1_0
    n1_0 -->|"Lan_K F"| n0_1
    n1_0 -->|"G"| n0_1
    n1_0 -->|"F"| n1_1
    n1_0 -->|"K"| n2_0
    n2_0 -->|"Ran_K F"| n1_1
    n2_0 -->|"G"| n1_1
```

自然变换 $\eta$ 与 $\varepsilon$ 分别称为左、右 Kan 扩张的**单位**与**余单位**。泛性质等价于对一切 $G \in \operatorname{Fun}(\mathcal{D}, \mathcal{E})$ 存在自然双射：

$$
\begin{aligned}
\operatorname{Fun}(\mathcal{D}, \mathcal{E})(\operatorname{Lan}_K F, G) &\cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(F, G \circ K), \\
\operatorname{Fun}(\mathcal{D}, \mathcal{E})(G, \operatorname{Ran}_K F) &\cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(G \circ K, F).
\end{aligned}
$$

> [!IMPORTANT] 命题 8.2（Kan 扩张作为预复合的伴随）
> 固定 $K \colon \mathcal{C} \to \mathcal{D}$ 与靶范畴 $\mathcal{E}$，设 $K^* \coloneqq (-) \circ K \colon \operatorname{Fun}(\mathcal{D}, \mathcal{E}) \to \operatorname{Fun}(\mathcal{C}, \mathcal{E})$ 为沿 $K$ 限制（预复合）的函子。若对所有 $F \in \operatorname{Fun}(\mathcal{C}, \mathcal{E})$ 左（或右）Kan 扩张均存在，则它们组装成 $K^*$ 的左伴随（或右伴随）：
>
> $$
> \operatorname{Lan}_K \dashv K^* \dashv \operatorname{Ran}_K.
> $$

**证明.** 对任意自然变换 $\varphi \colon F \Rightarrow F'$，将左 Kan 扩张的泛性质应用于 $\eta_{F'} \circ \varphi \colon F \Rightarrow (\operatorname{Lan}_K F') \circ K$ 即得唯一的 $\operatorname{Lan}_K \varphi \colon \operatorname{Lan}_K F \Rightarrow \operatorname{Lan}_K F'$，由唯一性保证函子性。定义中的双射 $\operatorname{Fun}(\mathcal{D}, \mathcal{E})(\operatorname{Lan}_K F, G) \cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(F, K^* G)$ 对 $F, G$ 均自然，遂确立 $\operatorname{Lan}_K \dashv K^*$，其伴随单位恰为 $\eta$；右伴随 $\operatorname{Ran}_K$ 完全对偶。 $\blacksquare$

#### 例 8.3（跨领域中的 Kan 扩张）

1. **实数指数的左右逼近**：沿有理数包含 $K \colon (\mathbb{Q}, \le) \hookrightarrow (\mathbb{R}, \le)$ 扩张 $F(q) = 2^q \in \mathbb{R}_{>0}$，左 Kan 扩张给出 $\operatorname{Lan}_K F(x) = \sup_{q \le x} 2^q$，右 Kan 扩张给出 $\operatorname{Ran}_K F(x) = \inf_{x \le q} 2^q$，因 $2^q$ 连续单调两者恰好重合，均等于 $2^x$。
2. **群表示论中的诱导与余诱导表示**：设 $H \le G$ 为子群，包含函子 $\mathbf{B}H \hookrightarrow \mathbf{B}G$ 诱导的预复合函子正是表示限制函子 $\operatorname{res}_H^G \colon \operatorname{Fun}(\mathbf{B}G, \mathbf{Vect}_k) \to \operatorname{Fun}(\mathbf{B}H, \mathbf{Vect}_k)$。其左伴随 $\operatorname{Lan} = \operatorname{ind}_H^G$ 为**诱导表示**（代数上为 $k[G] \otimes_{k[H]} V$），右伴随 $\operatorname{Ran} = \operatorname{coin}_H^G$ 为**余诱导表示**（$\operatorname{Hom}_{k[H]}(k[G], V)$）。当 $[G : H] < \infty$ 时，因 $\mathbf{Vect}_k$ 中有限积与有限余积同构，诱导表示与余诱导表示自然同构。
3. **严格扩张未必是 Kan 扩张**：考虑唯一函子 $! \colon \mathbf{1} \to \mathbf{B}G$，它把单对象选入 $G$ 的单对象范畴，从 $\mathbf{1}$ 到 $\mathcal{C}$ 的函子就是选出一个对象 $c \in \mathcal{C}$。给 $c$ 赋予*平凡 $G$-作用*的常值函子 $\Delta c \colon \mathbf{B}G \to \mathcal{C}$ 虽是 $c$ 沿 $!$ 的严格扩张（$\Delta c \circ ! = c$），但只要 $G$ 非平凡，它既不是 $\operatorname{Lan}_! c \cong \coprod_{g \in G} c$（自由左 $G$-作用），也不是 $\operatorname{Ran}_! c \cong \prod_{g \in G} c$（余自由左 $G$-作用）。
4. **拓扑层的茎**（Stalk of a Sheaf）：设 $i_p \colon \{p\} \hookrightarrow X$ 为拓扑空间一点的嵌入，诱导开集格之间的反像函子 $\mathcal{O}(i_p)^{\mathrm{op}} \colon \mathcal{O}(X)^{\mathrm{op}} \to \mathcal{O}(\{p\})^{\mathrm{op}}$。任意预层 $F \colon \mathcal{O}(X)^{\mathrm{op}} \to \mathbf{Set}$ 沿 $\mathcal{O}(i_p)^{\mathrm{op}}$ 的左 Kan 扩张在 $\{p\}$ 处的取值正是层论中经典的**茎**：$\operatorname{Lan}_{\mathcal{O}(i_p)^{\mathrm{op}}} F(\{p\}) \cong \operatorname{colim}_{U \ni p} F(U) = F_p$。

### 8.1.2 逗号范畴公式与逐点 Kan 扩张

要从左侧逼近 $d \in \mathcal{D}$，需收集所有从 $K$ 的像射向 $d$ 的箭矢 $f \colon Kc \to d$——这恰好构成**逗号范畴**（comma category） $(K \downarrow d)$，其态射 $(Kc \xrightarrow{f} d) \to (Kc' \xrightarrow{f'} d)$ 是满足 $f' \circ Kh = f$ 的 $\mathcal{C}$ 中态射 $h \colon c \to c'$。配备典范投影 $\Pi_d \colon (K \downarrow d) \to \mathcal{C}$ 后，每个左侧逼近 $f \colon Kc \to d$ 经 $F$ 映到 $Fc \in \mathcal{E}$，将其全部粘合取余极限便得 $\operatorname{Lan}_K F(d)$。

> [!IMPORTANT] 定理 8.4（Kan 扩张的逐点逗号公式）
> 设 $F \colon \mathcal{C} \to \mathcal{E}$ 与 $K \colon \mathcal{C} \to \mathcal{D}$ 为函子。若对每个 $d \in \mathcal{D}$，如下余极限在 $\mathcal{E}$ 中存在：
>
> $$
> \operatorname{Lan}_K F(d) \coloneqq \operatorname{colim}\Bigl((K \downarrow d) \xrightarrow{\Pi_d} \mathcal{C} \xrightarrow{F} \mathcal{E}\Bigr), \tag{8.1}
> $$
>
> 则它们组装成 $F$ 沿 $K$ 的左 Kan 扩张 $\operatorname{Lan}_K F \colon \mathcal{D} \to \mathcal{E}$，其单位分量 $\eta_c \colon Fc \to \operatorname{Lan}_K F(Kc)$ 为余极限余锥在对象 $\mathrm{id}_{Kc} \in (K \downarrow Kc)$ 处的腿 $\lambda^{Kc}_{\mathrm{id}_{Kc}}$。
>
> 对偶地，若对每个 $d \in \mathcal{D}$，极限
>
> $$
> \operatorname{Ran}_K F(d) \coloneqq \lim\Bigl((d \downarrow K) \xrightarrow{\Pi_d} \mathcal{C} \xrightarrow{F} \mathcal{E}\Bigr) \tag{8.2}
> $$
>
> 在 $\mathcal{E}$ 中存在，则它们组装成右 Kan 扩张 $\operatorname{Ran}_K F$，其余单位分量 $\varepsilon_c \colon \operatorname{Ran}_K F(Kc) \to Fc$ 为极限锥在 $\mathrm{id}_{Kc} \in (Kc \downarrow K)$ 处的腿。

**证明.** 我们完整证明左 Kan 扩张的情形（右 Kan 扩张完全对偶）。对每个 $d \in \mathcal{D}$，记式 (8.1) 的余极限余锥为 $\lambda^d = \{\lambda^d_{f \colon Kc \to d} \colon Fc \to \operatorname{Lan}_K F(d)\}$。

**第一步（函子性）**：对 $\mathcal{D}$ 中任意态射 $g \colon d \to d'$，后复合给出函子 $g_* \colon (K \downarrow d) \to (K \downarrow d')$，将 $(f \colon Kc \to d)$ 映为 $(gf \colon Kc \to d')$，且 $\Pi_{d'} \circ g_* = \Pi_d$。于是余锥 $\lambda^{d'}$ 沿 $g_*$ 限制成 $F\Pi_d$ 下的一个余锥，由 $\operatorname{Lan}_K F(d)$ 的余极限万有性存在唯一态射 $\operatorname{Lan}_K F(g) \colon \operatorname{Lan}_K F(d) \to \operatorname{Lan}_K F(d')$ 使下图对所有 $(f \colon Kc \to d)$ 交换：

```mermaid
flowchart LR
    n0_0["Fc"]
    n0_1["Lan_K F(d)"]
    n1_1["Lan_K F(d')"]
    n0_0 -->|"λ^d_f"| n0_1
    n0_0 -->|"λ^d'_gf"| n1_1
    n0_1 -->|"Lan_K F(g)"| n1_1
```

万有性的唯一性立刻保证 $\operatorname{Lan}_K F$ 保持恒等与复合，从而是函子。特别地，令 $d = Kc$、$f = \mathrm{id}_{Kc}$、$g = f' \colon Kc \to d'$，得到恢复全部余锥腿的重要恒等式：

$$
\lambda^{d'}_{f'} = \operatorname{Lan}_K F(f') \circ \eta_c \qquad (\text{其中 } \eta_c \coloneqq \lambda^{Kc}_{\mathrm{id}_{Kc}}). \tag{8.3}
$$

**第二步（$\eta$ 的自然性）**：对 $\mathcal{C}$ 中任意 $h \colon c \to c'$，因 $h$ 是 $(K \downarrow Kc')$ 中从 $Kh$ 到 $\mathrm{id}_{Kc'}$ 的态射，余锥相容性给出 $\lambda^{Kc'}_{Kh} = \lambda^{Kc'}_{\mathrm{id}_{Kc'}} \circ Fh = \eta_{c'} \circ Fh$。另一方面，取式 (8.3) 中 $f' = Kh$ 得 $\lambda^{Kc'}_{Kh} = \operatorname{Lan}_K F(Kh) \circ \eta_c$。两式相等即证明 $\eta \colon F \Rightarrow \operatorname{Lan}_K F \circ K$ 自然。

**第三步（万有性）**：任取函子 $G \colon \mathcal{D} \to \mathcal{E}$ 与自然变换 $\gamma \colon F \Rightarrow G \circ K$。对固定的 $d \in \mathcal{D}$，为每个 $(f \colon Kc \to d) \in (K \downarrow d)$ 定义态射 $Gf \circ \gamma_c \colon Fc \to GKc \to Gd$。若 $h \colon c \to c'$ 满足 $f' \circ Kh = f$，由 $\gamma$ 的自然性与 $G$ 的函子性得

$$
Gf' \circ \gamma_{c'} \circ Fh = Gf' \circ GKh \circ \gamma_c = G(f' \circ Kh) \circ \gamma_c = Gf \circ \gamma_c,
$$

故 $\{Gf \circ \gamma_c\}$ 构成 $F\Pi_d$ 下的余锥。由余极限万有性，存在唯一 $\alpha_d \colon \operatorname{Lan}_K F(d) \to Gd$ 使得对一切 $f \colon Kc \to d$ 有

$$
\alpha_d \circ \lambda^d_f = Gf \circ \gamma_c. \tag{8.4}
$$

检验 $\alpha$ 的自然性：对 $g \colon d \to d'$ 与任意 $f \colon Kc \to d$，

$$
(\alpha_{d'} \circ \operatorname{Lan}_K F(g)) \circ \lambda^d_f = \alpha_{d'} \circ \lambda^{d'}_{gf} = G(gf) \circ \gamma_c = Gg \circ Gf \circ \gamma_c = (Gg \circ \alpha_d) \circ \lambda^d_f,
$$

由余极限余锥的联合满性立得 $\alpha_{d'} \circ \operatorname{Lan}_K F(g) = Gg \circ \alpha_d$。取 $d = Kc$、$f = \mathrm{id}_{Kc}$ 代入式 (8.4) 得 $\alpha_{Kc} \circ \eta_c = G(\mathrm{id}_{Kc}) \circ \gamma_c = \gamma_c$，即 $(\alpha K) \circ \eta = \gamma$。最后证唯一性：若另有自然变换 $\alpha' \colon \operatorname{Lan}_K F \Rightarrow G$ 满足 $\alpha' K \circ \eta = \gamma$，则对任意 $f \colon Kc \to d$ 利用式 (8.3) 与 $\alpha'$ 的自然性必有

$$
\alpha'_d \circ \lambda^d_f = \alpha'_d \circ \operatorname{Lan}_K F(f) \circ \eta_c = Gf \circ \alpha'_{Kc} \circ \eta_c = Gf \circ \gamma_c,
$$

故 $\alpha'_d$ 满足式 (8.4)，由唯一性必有 $\alpha'_d = \alpha_d$。 $\blacksquare$

若 $\mathcal{C}$ 小、$\mathcal{D}$ 局部小，则所有逗号范畴 $(K \downarrow d)$ 与 $(d \downarrow K)$ 均为小范畴，因此只要 $\mathcal{E}$ 余完备（或完备），沿 $K$ 的所有左（或右）Kan 扩张均存在并由定理 8.4 给出。像这样能用式 (8.1)（或 (8.2)）逐点计算的 Kan 扩张称为**逐点 Kan 扩张**（pointwise Kan extension）。

> [!IMPORTANT] 推论 8.5（全忠实函子上的逐点 Kan 扩张是真扩张）
> 若 $K \colon \mathcal{C} \to \mathcal{D}$ 全忠实，则任意逐点左 Kan 扩张的单位 $\eta \colon F \Rightarrow \operatorname{Lan}_K F \circ K$ 必为**自然同构**（对偶地，逐点右 Kan 扩张的余单位 $\varepsilon \colon \operatorname{Ran}_K F \circ K \Rightarrow F$ 为自然同构）。此时 $\operatorname{Lan}_K$ 与 $\operatorname{Ran}_K$ 均全忠实。

**证明.** 对任意 $c \in \mathcal{C}$，因为 $K$ 全忠实，态射 $Kx \to Kc$ 与态射 $x \to c$ 一一对应，故 $K$ 诱导出切片范畴与逗号范畴的同构 $\mathcal{C}/c \xrightarrow{\cong} (K \downarrow Kc)$，且与到 $\mathcal{C}$ 的投影相容。而切片范畴 $\mathcal{C}/c$ 拥有终对象 $\mathrm{id}_c \colon c \to c$。任意带终对象的图表的余极限就在终对象处取值（即余极限余锥在终对象处的腿是同构）。对照式 (8.1)，该腿恰好就是 $\eta_c = \lambda^{Kc}_{\mathrm{id}_{Kc}} \colon Fc \xrightarrow{\cong} \operatorname{Lan}_K F(Kc)$。 $\blacksquare$

此外，逐点 Kan 扩张还具有深刻的保持性刻画：**左伴随保持一切左 Kan 扩张**；而在局部小范畴 $\mathcal{E}$ 中，右 Kan 扩张 $(\operatorname{Ran}_K F, \varepsilon)$ 是逐点的，当且仅当它被所有协变可表函子 $\mathcal{E}(e, -) \colon \mathcal{E} \to \mathbf{Set}$ 保持（对偶地，左 Kan 扩张是逐点的，当且仅当所有逆变可表函子 $\mathcal{E}(-, e) \colon \mathcal{E}^{\mathrm{op}} \to \mathbf{Set}$ 均将其映为 $\mathbf{Set}$ 中的右 Kan 扩张，亦即被 $\mathcal{E}(-, e) \colon \mathcal{E} \to \mathbf{Set}^{\mathrm{op}}$ 保持）。在绝大多数实际应用中，发挥实质作用的均为逐点 Kan 扩张。

## 8.2 端、余端与“忍者米田引理”

### 8.2.1 双自然变换、端与余端

为了将逗号范畴中的索引计算改写为简洁的代数积分形式，下面引入**端**（end）与**余端**（coend）演算。

考虑一个兼具逆变与协变分量的双函子（常称**副函子 / profunctor**）$P \colon \mathcal{C}^{\mathrm{op}} \times \mathcal{C} \to \mathcal{D}$。对于 $\mathcal{C}$ 中的态射 $f \colon c \to c'$，我们虽然无法直接把对角项 $P(c,c)$ 映到 $P(c',c')$，但总能通过“先协变 / 先逆变”把 $P(c,c)$ 和 $P(c',c')$ 同时连向非对角项 $P(c, c')$（或者从 $P(c',c)$ 出发连向两个对角项）。

> [!NOTE] 定义 8.6（双自然变换、楔与端/余端）
> 设 $P, Q \colon \mathcal{C}^{\mathrm{op}} \times \mathcal{C} \to \mathcal{D}$ 为双函子。
>
> - 一个**双自然变换**（dinatural transformation） $\alpha \colon P \ddot{\Rightarrow} Q$ 是一族态射 $\{\alpha_c \colon P(c,c) \to Q(c,c)\}_{c \in \mathcal{C}}$，使得对一切态射 $f \colon c \to c'$，如下六边形交换：
>
> ```mermaid
flowchart LR
    n0_1["P(c, c)"]
    n0_2["Q(c, c)"]
    n1_0["P(c', c)"]
    n1_3["Q(c, c')"]
    n2_1["P(c', c')"]
    n2_2["Q(c', c')"]
    n0_1 -->|"α_c"| n0_2
    n0_2 -->|"Q(id_c,  f)"| n1_3
    n1_0 -->|"P(f,  id_c)"| n0_1
    n1_0 -->|"P(id_c',  f)"| n2_1
    n2_1 -->|"α_c'"| n2_2
    n2_2 -->|"Q(f,  id_c')"| n1_3
```
> - 取 $P = \Delta D$ 为常值于 $D \in \mathcal{D}$ 的函子，双自然变换 $\omega \colon \Delta D \ddot{\Rightarrow} Q$ 称为 $Q$ 上的**楔**（wedge），即一族态射 $\omega_c \colon D \to Q(c,c)$ 满足对任意 $f \colon c \to c'$ 有 $Q(\mathrm{id}_c, f) \circ \omega_c = Q(f, \mathrm{id}_{c'}) \circ \omega_{c'}$。$Q$ 的**端**（end）是全体楔范畴中的**终楔**，记作带下标的积分符号：
>
> $$
> \int_{c \in \mathcal{C}} Q(c, c) \in \mathcal{D}, \qquad \text{配以万有投影}\quad \pi_c \colon \int_{x \in \mathcal{C}} Q(x,x) \to Q(c,c).
> $$
> - 对偶地，取 $Q = \Delta D$，双自然变换 $\tau \colon P \ddot{\Rightarrow} \Delta D$ 称为 $P$ 下的**余楔**（cowedge），满足 $\tau_c \circ P(f, \mathrm{id}_c) = \tau_{c'} \circ P(\mathrm{id}_{c'}, f)$。$P$ 的**余端**（coend）是全体余楔范畴中的**始余楔**，记作带上标的积分符号：
>
> $$
> \int^{c \in \mathcal{C}} P(c, c) \in \mathcal{D}, \qquad \text{配以万有嵌入}\quad \iota_c \colon P(c,c) \to \int^{x \in \mathcal{C}} P(x,x).
> $$

正如极限可化为积与等化子，端和余端也有实用的等化子/余等化子刻画：

$$
\begin{aligned}
\int_{c \in \mathcal{C}} P(c,c) &\cong \operatorname{eq}\!\left(\prod_{c \in \mathcal{C}} P(c,c) \rightrightarrows \prod_{f \colon c \to c'} P(c, c')\right), \\
\int^{c \in \mathcal{C}} P(c,c) &\cong \operatorname{coeq}\!\left(\coprod_{f \colon c \to c'} P(c', c) \rightrightarrows \coprod_{c \in \mathcal{C}} P(c, c)\right).
\end{aligned}
$$

在 $\mathbf{Set}$ 中，余端 $\int^{c} P(c,c)$ 就是不交并 $\coprod_c P(c,c)$ 商去等价关系 $P(f, \mathrm{id}_c)(x) \sim P(\mathrm{id}_{c'}, f)(x)$（对一切 $f \colon c \to c'$ 与 $x \in P(c', c)$）。更重要的是，由于端是极限（实为扭曲箭头范畴 $\mathrm{tw}(\mathcal{C})$ 上的极限）、余端是余极限，**连续函子保持端，余连续函子保持余端**；特别地，可表函子把端提到外面，逆变可表函子把余端变成端：

$$
\begin{gathered}
  \mathcal{D}\!\left(D,\, \int_{c} P(c,c)\right) \cong \int_{c} \mathcal{D}(D, P(c,c)), \\
  \mathcal{D}\!\left(\int^{c} P(c,c),\, D\right) \cong \int_{c} \mathcal{D}(P(c,c), D).
\end{gathered} \tag{8.5}
$$

#### 例 8.7（自然变换作为端，以及作为余楔的 Stokes 定理）

1. **自然变换集合是端**：对任意小范畴 $\mathcal{C}$ 上的两个函子 $F, G \colon \mathcal{C} \to \mathcal{D}$，考虑双函子 $(c, c') \mapsto \mathcal{D}(Fc, Gc')$。其端正是自然变换集合：
  
$$
\operatorname{Nat}(F, G) = \operatorname{Fun}(\mathcal{C}, \mathcal{D})(F, G) \cong \int_{c \in \mathcal{C}} \mathcal{D}(Fc, Gc). \tag{8.6}
$$

  *验证*：由等化子公式，右端恰好是从 $\prod_c \mathcal{D}(Fc, Gc)$ 中挑出所有满足对一切 $f \colon c \to c'$ 有 $Gf \circ \tau_c = \tau_{c'} \circ Ff$ 的族 $\{\tau_c\}$——这恰好就是自然变换的定义。
2. **微分几何中的 Stokes 定理即余楔条件**：固定光滑流形 $X$，考虑自然数偏序集 $\mathbb{N}$ 上的两个函子：逆变链复形 $C_\bullet \colon \mathbb{N}^{\mathrm{op}} \to \mathbf{Vect}_{\mathbb{R}}$（$C_n$ 为紧致定向带边 $n$-流形映射 $\phi \colon Y \to X$ 生成的向量空间，态射取边界 $\partial \colon C_{n+1} \to C_n$）以及协变 de Rham 复形 $\Omega^\bullet(X) \colon \mathbb{N} \to \mathbf{Vect}_{\mathbb{R}}$（态射为外微分 $d \colon \Omega^n \to \Omega^{n+1}$）。在双函子 $C_\bullet \otimes \Omega^\bullet(X) \colon \mathbb{N}^{\mathrm{op}} \times \mathbb{N} \to \mathbf{Vect}_{\mathbb{R}}$ 上，定义积分配对 $I_n(\phi \otimes \omega) \coloneqq \int_Y \phi^*\omega \in \mathbb{R}$。检验 $I_\bullet \colon C_\bullet \otimes \Omega^\bullet(X) \ddot{\Rightarrow} \Delta \mathbb{R}$ 为余楔的交换方图：
  
```mermaid
flowchart LR
    n0_0["C_n+1 ⊗ Ω^n(X)"]
    n0_1["C_n ⊗ Ω^n(X)"]
    n1_0["C_n+1 ⊗ Ω^n+1(X)"]
    n1_1["R"]
    n0_0 -->|"\partial ⊗ id"| n0_1
    n0_0 -->|"id ⊗ d"| n1_0
    n0_1 -->|"I_n"| n1_1
    n1_0 -->|"I_n+1"| n1_1
```

  这个方图交换所表达的正是 $\int_{\partial Y} \phi^*\omega = \int_Y \phi^*(d\omega)$——即 **Stokes 定理**。
3. **副函子（Profunctor）的复合**：两个副函子 $P \colon \mathcal{C}^{\mathrm{op}} \times \mathcal{D} \to \mathbf{Set}$ 与 $Q \colon \mathcal{D}^{\mathrm{op}} \times \mathcal{E} \to \mathbf{Set}$ 的复合正是通过余端“对中间对象求积分”定义的：$(Q \circ P)(c, e) \coloneqq \int^{d \in \mathcal{D}} P(c, d) \times Q(d, e)$。

### 8.2.2 Fubini 定理、忍者米田引理与 Kan 扩张的积分公式

> [!IMPORTANT] 定理 8.8（端与余端的 Fubini 定理）
> 设 $F \colon \mathcal{C}^{\mathrm{op}} \times \mathcal{C} \times \mathcal{E}^{\mathrm{op}} \times \mathcal{E} \to \mathcal{D}$ 为函子。若对一切 $c, c' \in \mathcal{C}$ 内层端 $\int_{e \in \mathcal{E}} F(c, c', e, e)$ 存在，且对一切 $e, e' \in \mathcal{E}$ 内层端 $\int_{c \in \mathcal{C}} F(c, c, e, e')$ 存在（特别地，当 $\mathcal{C}, \mathcal{E}$ 小且 $\mathcal{D}$ 完备时自动满足），则下式三个端只要有一个存在，其余亦存在且存在典范自然同构：
>
> $$
> \int_{c \in \mathcal{C}} \int_{e \in \mathcal{E}} F(c,c,e,e) \cong \int_{(c,e) \in \mathcal{C}\times\mathcal{E}} F(c,c,e,e) \cong \int_{e \in \mathcal{E}} \int_{c \in \mathcal{C}} F(c,c,e,e).
> $$
>
> 对偶地，若对应内层余端均存在（如 $\mathcal{C}, \mathcal{E}$ 小且 $\mathcal{D}$ 余完备），则下式三个余端只要有一个存在，其余亦存在且存在典范自然同构：
>
> $$
> \int^{c \in \mathcal{C}} \int^{e \in \mathcal{E}} F(c,c,e,e) \cong \int^{(c,e) \in \mathcal{C}\times\mathcal{E}} F(c,c,e,e) \cong \int^{e \in \mathcal{E}} \int^{c \in \mathcal{C}} F(c,c,e,e).
> $$

**证明思路.** 按端的泛性质，从任意对象 $D \in \mathcal{D}$ 到内层端函子 $(c, c') \mapsto \int_{e \in \mathcal{E}} F(c, c', e, e)$ 的楔族 $(\alpha_c \colon D \to \int_e F(c, c, e, e))_{c \in \mathcal{C}}$，经与投影 $\pi_e$ 复合，恰好一一对应于同时关于 $c$ 与 $e$ 满足双自然性的楔族 $(\beta_{c,e} \colon D \to F(c, c, e, e))$——即 $F$ 在 $\mathcal{C} \times \mathcal{E}$ 上的楔。因此二者的楔范畴同构，其终对象（端）同存且典范同构；对另一累次端对称即得（当 $\mathcal{C}, \mathcal{E}$ 小且 $\mathcal{D}$ 完备具余幂 $S \otimes D \coloneqq \coprod_{s \in S} D$ 时，亦可由取端函子的左伴随 $H_{\mathcal{C}}(D) = \mathcal{C}(-, -) \otimes D$ 与右伴随唯一性直接推出；余端完全对偶）。 $\blacksquare$

> [!IMPORTANT] 定理 8.9（忍者米田引理（Ninja Yoneda Lemma））
> 对局部小范畴 $\mathcal{C}$ 上任意逆变函子 $K \colon \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 与协变函子 $H \colon \mathcal{C} \to \mathbf{Set}$，存在关于 $x \in \mathcal{C}$ 自然的同构：
>
> $$
> \begin{align*}
> K(x) &\cong \int^{c \in \mathcal{C}} K(c) \times \mathcal{C}(x, c) \cong \int_{c \in \mathcal{C}} \mathbf{Set}(\mathcal{C}(c, x),\, K(c)), \tag{8.7} \\
> H(x) &\cong \int^{c \in \mathcal{C}} H(c) \times \mathcal{C}(c, x) \cong \int_{c \in \mathcal{C}} \mathbf{Set}(\mathcal{C}(x, c),\, H(c)). \tag{8.8}
> \end{align*}
> $$

**证明.** 右侧两个端公式不过是把经典米田引理 $\operatorname{Nat}(\mathcal{C}(-,x), K) \cong K(x)$ 与 $\operatorname{Nat}(\mathcal{C}(x,-), H) \cong H(x)$ 通过式 (8.6) 改写成端而已。下面我们用完整的端/余端演算证明式 (8.7) 中的余端公式（式 (8.8) 完全对偶）。对任意探测集合 $Y \in \mathbf{Set}$，计算：

$$
\begin{aligned}
&\mathbf{Set}\!\left(\int^{c \in \mathcal{C}} K(c) \times \mathcal{C}(x, c),\, Y\right) \\
&\quad \cong \int_{c \in \mathcal{C}} \mathbf{Set}\bigl(K(c) \times \mathcal{C}(x, c),\, Y\bigr) && \text{（式~(8.5)）} \\
&\quad \cong \int_{c \in \mathcal{C}} \mathbf{Set}\bigl(\mathcal{C}(x, c),\, \mathbf{Set}(K(c), Y)\bigr) && \text{（柯里化）} \\
&\quad \cong \operatorname{Fun}(\mathcal{C}, \mathbf{Set})\bigl(\mathcal{C}(x, -),\, \mathbf{Set}(K(-), Y)\bigr) && \text{（式~(8.6)）} \\
&\quad \cong \mathbf{Set}\bigl(K(x),\, Y\bigr) && \text{（协变米田引理）}.
\end{aligned}
$$

上述每一步都对 $Y \in \mathbf{Set}$ 自然；由米田嵌入的全忠实性，立得 $\int^{c} K(c) \times \mathcal{C}(x,c) \cong K(x)$（且显然对 $x$ 自然）。 $\blacksquare$

式 (8.7)–(8.8) 与数学物理中的 **Dirac $\delta$ 函数**恒等式具有直接的形式对应：

$$
\int_{-\infty}^{\infty} f(x)\, \delta(x - y)\, dx = f(y)
\qquad\longleftrightarrow\qquad
\int^{c \in \mathcal{C}} K(c) \times \mathcal{C}(x, c) \cong K(x).
$$

可表函子 $\mathcal{C}(x, -)$（或 $\mathcal{C}(-, x)$）扮演着聚焦于点 $x$ 的**范畴 Dirac $\delta$ 分布**的角色——与任意函子相乘并关于哑变量 $c$ 积分，便直接取出该函子在 $x$ 处的值。

对局部小且完备/余完备的范畴 $\mathcal{E}$，集合 $S$ 与对象 $E \in \mathcal{E}$ 的**张量（余幂）** $S \otimes E \coloneqq \coprod_{s \in S} E$ 与**余张量（幂）** $[S, E] \coloneqq \prod_{s \in S} E$（亦记作 $E^S$）满足双变量伴随：

$$
\mathcal{E}(S \otimes E, E') \cong \mathbf{Set}(S, \mathcal{E}(E, E')) \cong \mathcal{E}(E, [S, E']).
$$

当 $\mathcal{E} = \mathbf{Set}$ 时，$S \otimes E = S \times E$，$[S, E] = \mathbf{Set}(S, E) = E^S$。

> [!IMPORTANT] 定理 8.10（Kan 扩张的端/余端公式）
> 设 $F \colon \mathcal{C} \to \mathcal{E}$ 与 $K \colon \mathcal{C} \to \mathcal{D}$ 为函子。只要以下余端与张量（或端与余张量）对一切 $d \in \mathcal{D}$ 存在，它们就给出逐点左、右 Kan 扩张：
>
> $$
> \begin{gathered}
>   \operatorname{Lan}_K F(d) \cong \int^{c \in \mathcal{C}} \mathcal{D}(Kc, d) \otimes Fc, \\
>   \operatorname{Ran}_K F(d) \cong \int_{c \in \mathcal{C}} \bigl[\mathcal{D}(d, Kc),\, Fc\bigr].
> \end{gathered} \tag{8.9}
> $$
>
> 特别地，当 $\mathcal{E} = \mathbf{Set}$ 时，
>
> $$
> \begin{gathered}
> \operatorname{Lan}_K F(d) \cong \int^{c \in \mathcal{C}} \mathcal{D}(Kc, d) \times Fc, \\
>   \operatorname{Ran}_K F(d) \cong \int_{c \in \mathcal{C}} \mathbf{Set}(\mathcal{D}(d, Kc),\, Fc).
> \end{gathered}
> $$

**证明.** 记 $L(d) \coloneqq \int^{c \in \mathcal{C}} \mathcal{D}(Kc, d) \otimes Fc$。我们只需用端/余端微积分验证 $\operatorname{Fun}(\mathcal{D}, \mathcal{E})(L, G) \cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(F, GK)$ 对任意 $G \colon \mathcal{D} \to \mathcal{E}$ 自然成立：

$$
\begin{aligned}
\operatorname{Fun}(\mathcal{D}, \mathcal{E})(L, G)
&\cong \int_{d \in \mathcal{D}} \mathcal{E}\!\left(\int^{c \in \mathcal{C}} \mathcal{D}(Kc, d) \otimes Fc,\; Gd\right) && \text{（式~(8.6)）} \\
&\cong \int_{d \in \mathcal{D}} \int_{c \in \mathcal{C}} \mathcal{E}\bigl(\mathcal{D}(Kc, d) \otimes Fc,\; Gd\bigr) && \text{（式~(8.5)）} \\
&\cong \int_{d \in \mathcal{D}} \int_{c \in \mathcal{C}} \mathbf{Set}\bigl(\mathcal{D}(Kc, d),\; \mathcal{E}(Fc, Gd)\bigr) && \text{（张量伴随）} \\
&\cong \int_{c \in \mathcal{C}} \int_{d \in \mathcal{D}} \mathbf{Set}\bigl(\mathcal{D}(Kc, d),\; \mathcal{E}(Fc, Gd)\bigr) && \text{（定理~8.8）} \\
&\cong \int_{c \in \mathcal{C}} \mathcal{E}\bigl(Fc,\, G(Kc)\bigr) && \text{（定理~8.9）} \\
&\cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(F,\, G \circ K) && \text{（式~(8.6)）}.
\end{aligned}
$$

上述端/余端演算避免了繁琐的图表追逐。右 Kan 扩张公式的推导完全对偶（留作习题 8.4）。 $\blacksquare$

## 8.3 范畴论核心概念的 Kan 扩张表述

### 8.3.1 极限与余极限

> [!IMPORTANT] 命题 8.11（极限与余极限即沿终范畴的 Kan 扩张）
> 设 $! \colon \mathcal{C} \to \mathbf{1}$ 为到单对象终范畴 $\mathbf{1}$ 的唯一函子。则对任意图表 $F \colon \mathcal{C} \to \mathcal{E}$，其左 Kan 扩张 $\operatorname{Lan}_! F \colon \mathbf{1} \to \mathcal{E}$ 恰好选出余极限 $\operatorname{colim} F$，右 Kan 扩张 $\operatorname{Ran}_! F \colon \mathbf{1} \to \mathcal{E}$ 恰好选出极限 $\lim F$（二者存在性与彼此等价）。

**证明.** 函子 $e \colon \mathbf{1} \to \mathcal{E}$ 对应于选出对象 $e \in \mathcal{E}$，且复合 $e \circ !$ 正是常值函子 $\Delta e \colon \mathcal{C} \to \mathcal{E}$。于是左 Kan 扩张的泛性质 $\operatorname{Fun}(\mathbf{1}, \mathcal{E})(\operatorname{Lan}_! F, e) \cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(F, \Delta e)$ 逐字翻译为：$\mathcal{E}(\operatorname{Lan}_! F(*), e) \cong \operatorname{Cocone}(F, e)$，且该双射由与 $\eta \colon F \Rightarrow \Delta(\operatorname{Lan}_! F(*))$ 复合实现。这正是余极限与余极限余锥的定义，极限完全对偶。 $\blacksquare$

### 8.3.2 伴随函子

> [!IMPORTANT] 定理 8.12（伴随即被保持的恒等函子 Kan 扩张）
> 1. 若 $F \dashv G$（$F \colon \mathcal{C} \to \mathcal{D},\, G \colon \mathcal{D} \to \mathcal{C}$），单位为 $\eta$、余单位为 $\varepsilon$，则 $(G, \eta)$ 是 $\mathrm{id}_{\mathcal{C}}$ 沿 $F$ 的**绝对**左 Kan 扩张（被任何函子保持，自然也是逐点的），且 $(F, \varepsilon)$ 是 $\mathrm{id}_{\mathcal{D}}$ 沿 $G$ 的**绝对**右 Kan 扩张：
>
> $$
> G \cong \operatorname{Lan}_F \mathrm{id}_{\mathcal{C}}, \qquad F \cong \operatorname{Ran}_G \mathrm{id}_{\mathcal{D}}.
> $$
> 2. 反之，若 $(G, \eta)$ 是 $\mathrm{id}_{\mathcal{C}}$ 沿 $F$ 的左 Kan 扩张，且 $F$ 保持此左 Kan 扩张（即 $(FG, F\eta)$ 是 $F$ 沿 $F$ 的左 Kan 扩张），则必有伴随 $F \dashv G$ 且以 $\eta$ 为单位。

**证明.** (1) 由第 6 章（伴随诱导函子范畴上的对偶伴随），对任意范畴 $\mathcal{E}$，$F \dashv G$ 诱导出预复合伴随 $G^* \dashv F^* \colon \operatorname{Fun}(\mathcal{D}, \mathcal{E}) \to \operatorname{Fun}(\mathcal{C}, \mathcal{E})$。按命题 8.2 与左伴随唯一性，任意 $L \colon \mathcal{C} \to \mathcal{E}$ 沿 $F$ 的左 Kan 扩张都由 $(LG, L\eta)$ 给出。取 $L = \mathrm{id}_{\mathcal{C}}$ 得 $(G, \eta) = \operatorname{Lan}_F \mathrm{id}_{\mathcal{C}}$，而对一般 $L$ 均成立恰说明该 Kan 扩张被*任意*函子 $L$ 保持（即绝对 Kan 扩张）。右伴随情形对偶。

(2) 假设 $(G, \eta) = \operatorname{Lan}_F \mathrm{id}_{\mathcal{C}}$ 且被 $F$ 保持，故 $(FG, F\eta) = \operatorname{Lan}_F F$。考察恒等自然变换 $\mathrm{id}_F \colon F \Rightarrow \mathrm{id}_{\mathcal{D}} \circ F$，由 $(FG, F\eta)$ 的万有性存在唯一自然变换 $\varepsilon \colon FG \Rightarrow \mathrm{id}_{\mathcal{D}}$ 使 $(\varepsilon F) \circ (F\eta) = \mathrm{id}_F$——这直接给出了**第一条三角恒等式**。再检验第二条三角恒等式 $(G\varepsilon) \circ (\eta G) = \mathrm{id}_G$：将其右贴 $F$ 并与 $\eta$ 复合，利用 $\eta$ 的自然性与已证第一条三角恒等式计算：

$$
\begin{aligned}
\bigl((G\varepsilon) \circ (\eta G)\bigr)F \circ \eta
&= (G\varepsilon F) \circ (\eta GF) \circ \eta
= (G\varepsilon F) \circ (GF\eta) \circ \eta \\
&= G\bigl((\varepsilon F) \circ (F\eta)\bigr) \circ \eta
= G(\mathrm{id}_F) \circ \eta = \eta = (\mathrm{id}_G F) \circ \eta.
\end{aligned}
$$

可见 $(G\varepsilon) \circ (\eta G)$ 与 $\mathrm{id}_G$ 都把 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow GF$ 经由自身分解。由 $(G, \eta) = \operatorname{Lan}_F \mathrm{id}_{\mathcal{C}}$ 的唯一性，必有 $(G\varepsilon) \circ (\eta G) = \mathrm{id}_G$。两条三角恒等式皆成立，故 $F \dashv G$。 $\blacksquare$

### 8.3.3 米田引理、稠密定理与预层伴随

对任意函子 $F \colon \mathcal{C} \to \mathcal{E}$，显然 $(F, \mathrm{id}_F)$ 是 $F$ 沿 $\mathrm{id}_{\mathcal{C}}$ 的逐点左、右 Kan 扩张。将其代入定理 8.4，立即得到推广的**米田引理**与**余米田引理**：

$$
Fc \cong \lim\bigl((c / \mathcal{C}) \xrightarrow{\Pi} \mathcal{C} \xrightarrow{F} \mathcal{E}\bigr), \qquad
Fc \cong \operatorname{colim}\bigl((\mathcal{C} / c) \xrightarrow{\Pi} \mathcal{C} \xrightarrow{F} \mathcal{E}\bigr).
$$

进一步地，结合忍者米田公式 $X(c) \cong \int^{a \in \mathcal{C}} \mathcal{C}(c, a) \times X(a)$，得到预层范畴的基石——**稠密定理**（Density Theorem）：任意预层 $X \colon \mathcal{C}^{\mathrm{op}} \to \mathbf{Set}$ 都典范同构于其元素范畴 $\int X \cong (\mathbf{y} \downarrow X)$ 上可表预层的余极限，这等价于**米田嵌入 $\mathbf{y} \colon \mathcal{C} \hookrightarrow \operatorname{Fun}(\mathcal{C}^{\mathrm{op}}, \mathbf{Set})$ 沿自身的逐点左 Kan 扩张就是恒等函子**：

$$
\operatorname{Lan}_{\mathbf{y}} \mathbf{y} \cong \mathrm{id}_{\operatorname{Fun}(\mathcal{C}^{\mathrm{op}}, \mathbf{Set})}.
$$

因此，从任意小范畴 $\mathcal{C}$ 映入余完备局部小范畴 $\mathcal{E}$ 的函子 $F \colon \mathcal{C} \to \mathcal{E}$，沿米田嵌入做左 Kan 扩张立刻唯一产生一对伴随 $\operatorname{Lan}_{\mathbf{y}} F \dashv R$（其中 $R(e) = \mathcal{E}(F-, e)$）。拓扑学中的**单纯集几何实现与奇异复形伴随** $|\!-\!| \dashv \operatorname{Sing} \colon \mathbf{Top} \to \operatorname{Fun}(\Delta^{\mathrm{op}}, \mathbf{Set})$ 以及高阶范畴中的**同伦范畴与神经伴随** $\mathrm{ho} \dashv N \colon \mathbf{Cat} \to \operatorname{Fun}(\Delta^{\mathrm{op}}, \mathbf{Set})$，都只需分别取 $F = \Delta^\bullet \colon \Delta \to \mathbf{Top}$ 和 $\Delta \hookrightarrow \mathbf{Cat}$ 即可直接导出。

### 8.3.4 余稠密单子（Codensity Monad）与导出函子

如果一个函子 $G \colon \mathcal{D} \to \mathcal{C}$ 有左伴随 $F \dashv G$，我们知道 $GF$ 构成 $\mathcal{C}$ 上的单子。但如果 $G$ **没有左伴随**呢？Kan 扩张依然能够构造出一个单子。

> [!NOTE] 定义 8.13（余稠密单子）
> 设 $G \colon \mathcal{D} \to \mathcal{C}$ 为任意函子。若右 Kan 扩张 $(T^G \coloneqq \operatorname{Ran}_G G,\; \varepsilon \colon T^G G \Rightarrow G)$ 存在，则 $T^G \colon \mathcal{C} \to \mathcal{C}$ 构成 $\mathcal{C}$ 上的一个单子，称为 $G$ 的**余稠密单子**（codensity monad）：
>
> - 单位 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T^G$ 是 $\mathrm{id}_G \colon \mathrm{id}_{\mathcal{C}} \circ G \Rightarrow G$ 经由 $\varepsilon$ 的唯一分解（$\varepsilon \circ (\eta G) = \mathrm{id}_G$）；
> - 乘法 $\mu \colon T^G T^G \Rightarrow T^G$ 是复合 $\varepsilon \circ (T^G \varepsilon) \colon T^G T^G G \Rightarrow T^G G \Rightarrow G$ 经由 $\varepsilon$ 的唯一分解（$\varepsilon \circ (\mu G) = \varepsilon \circ (T^G \varepsilon)$）。
>
> 当 $\mathcal{C}$ 局部小且下述余张量与端对一切 $c \in \mathcal{C}$ 均存在时，定理 8.10 保证 $\operatorname{Ran}_G G$ 存在且为逐点右 Kan 扩张，并给出显式端公式 $T^G(c) \cong \int_{d \in \mathcal{D}} \bigl[\mathcal{C}(c, Gd),\, Gd\bigr]$。

当 $F \dashv G$ 存在时，$G$ 作为右伴随保持右 Kan 扩张，故 $\operatorname{Ran}_G G \cong G \circ \operatorname{Ran}_G \mathrm{id}_{\mathcal{D}} \cong GF$，恰好复原了第 7 章的伴随诱导单子。当左伴随不存在时，余稠密单子依然可以非平凡地存在：

- 域到交换环的嵌入 $I \colon \mathbf{Field} \hookrightarrow \mathbf{CRing}$ 没有左伴随（否则 $\mathbb{Z}$ 会有始域），但其余稠密单子存在且等于 $T^I(A) \cong \prod_{\mathfrak{p} \in \operatorname{Spec}(A)} \operatorname{Frac}(A/\mathfrak{p})$；
- 有限集嵌入 $I \colon \mathbf{FinSet} \hookrightarrow \mathbf{Set}$ 同样没有左伴随，但它的余稠密单子 $\operatorname{Ran}_I I$ 恰好是**Stone–\v{C}ech 超滤子单子 $\beta$**（其 Eilenberg–Moore 代数正是紧 Hausdorff 空间 $\mathbf{cHaus}$）。

同样地，同调代数与同伦论中的**总左/右导出函子** $\mathbf{L}F = \operatorname{Ran}_\gamma(\delta F)$ 与 $\mathbf{R}F = \operatorname{Lan}_\gamma(\delta F)$，本质上是沿着局部化函子 $\gamma \colon \mathcal{C} \to \operatorname{Ho}\mathcal{C}$ 所做的 Kan 扩张。

| 范畴论核心概念 | Kan 扩张表达式与 $F, K$ 选取 | 本章位置 |
| --- | --- | --- |
| 余极限 / 极限 | $\operatorname{Lan}_! F$ / $\operatorname{Ran}_! F$（$F \colon \mathcal{J} \to \mathcal{E},\; ! \colon \mathcal{J} \to \mathbf{1}$） | 命题 8.11 |
| 右伴随 / 左伴随 | $G \cong \operatorname{Lan}_F \mathrm{id}_{\mathcal{C}}$ / $F \cong \operatorname{Ran}_G \mathrm{id}_{\mathcal{D}}$（被保持） | 定理 8.12 |
| 可表函子 $\mathcal{C}(c,-)$ | $\operatorname{Lan}_c(*)$（$* \colon \mathbf{1} \to \mathbf{Set},\; c \colon \mathbf{1} \to \mathcal{C}$） | 定理 8.10 |
| 米田 / 余米田 | $\operatorname{Ran}_{\mathrm{id}} F \cong F \cong \operatorname{Lan}_{\mathrm{id}} F$（逐点公式） | 定理 8.4 |
| 预层稠密定理 | $\operatorname{Lan}_{\mathbf{y}} \mathbf{y} \cong \mathrm{id}_{\operatorname{Fun}(\mathcal{C}^{\mathrm{op}}, \mathbf{Set})}$（$F=K=\mathbf{y}$） | 第 8.3 节 |
| 余稠密单子 | $T^G = \operatorname{Ran}_G G$（$F=K=G \colon \mathcal{D} \to \mathcal{C}$） | 定义 8.13 |
| 诱导 / 余诱导表示 | $\operatorname{Lan}_{\iota} V$ / $\operatorname{Ran}_{\iota} V$（$\iota \colon \mathbf{B}H \hookrightarrow \mathbf{B}G$） | 例 8.3 |
| 总左 / 右导出函子 | $\mathbf{L}F = \operatorname{Ran}_\gamma(\delta F)$ / $\mathbf{R}F = \operatorname{Lan}_\gamma(\delta F)$ | 第 8.3 节 |

——

#### 代码与类型镜像：Haskell 与 TypeScript 中的 $\operatorname{Ran}$、$\operatorname{Lan}$、自由函子与 Codensity 优化

在 Haskell 中，借由参数多态性，端 $\int_c P(c,c)$ 对应全称量词 `forall c. p c c`，余端 $\int^c P(c,c)$ 对应存在量词 `exists c. p c c`（以 GADT 或存在构造子编码）。由此定理 8.10 的两个积分公式直接翻译为实用的程序库构造——不仅能自动为任意类型构造子生成“自由函子”（即 `Coyoneda`，可实现零开销的 `fmap` 融合），其特例 `Codensity m = Ran m m` 更能将左嵌套单子拼接的时间复杂度从 $O(n^2)$ 降至 $O(n)$。

```haskell
{-# LANGUAGE RankNTypes, ExistentialQuantification #-}

-- 1. 端 (Ran) 与余端 (Lan) 的直接类型编码
newtype Ran k d a = Ran { runRan :: forall i. (a -> k i) -> d i }
data    Lan k d a = forall i. Lan (k i -> a) (d i)

instance Functor (Ran k d) where
  fmap f (Ran r) = Ran (\g -> r (g . f))

instance Functor (Lan k d) where
  fmap f (Lan g di) = Lan (f . g) di

-- 2. 由 Ran 计算自由幺半群 (即列表的 Church 编码)
type FreeMonoid a = forall m. Monoid m => (a -> m) -> m
toFreeMonoid   :: [a] -> FreeMonoid a
toFreeMonoid xs = \f -> foldMap f xs
fromFreeMonoid :: FreeMonoid a -> [a]
fromFreeMonoid k = k (\x -> [x])

-- 3. 自由函子 (沿离散范畴嵌入 |C| -> C 的左 Kan 扩张, 即 Coyoneda)
data Coyoneda f a = forall i. Coyoneda (i -> a) (f i)
instance Functor (Coyoneda f) where
  fmap g (Coyoneda h fi) = Coyoneda (g . h) fi  -- O(1) 融合映射

-- 4. 余稠密单子 Codensity m = Ran m m: 甚至不要求 m 是 Monad
newtype Codensity m a = Codensity { runCod :: forall r. (a -> m r) -> m r }

instance Functor (Codensity m) where
  fmap f (Codensity c) = Codensity (\k -> c (k . f))

instance Applicative (Codensity m) where
  pure x = Codensity (\k -> k x)
  Codensity mf <*> Codensity mx = Codensity (\k -> mf (\f -> mx (k . f)))

instance Monad (Codensity m) where
  -- 将嵌套 bind 自动右结合化 (类似于差分列表 / CPS 变换)
  Codensity ma >>= f = Codensity (\k -> ma (\a -> runCod (f a) k))

liftCodensity  :: Monad m => m a -> Codensity m a
liftCodensity m = Codensity (m >>=)
lowerCodensity :: Monad m => Codensity m a -> m a
lowerCodensity (Codensity c) = c return
```

在 TypeScript 中，我们同样可以借助闭包与存在类型编码实现 `Coyoneda` 融合函子与 `Codensity` 单子加速：

```typescript
// 1. Coyoneda (Lan 自由函子): 把连续多次 map 融合为一次函数复合
interface Coyoneda<A> {
  // 通过续延消除存在量词: exists I. (I -> A, I[])
  readonly lower: <R>(f: <I>(proj: (i: I) => A, data: readonly I[]) => R) => R;
}
const liftCoyoneda = <A>(xs: readonly A[]): Coyoneda<A> => ({
  lower: (use) => use((x) => x, xs),
});
const mapCoyoneda = <A, B>(g: (a: A) => B, cy: Coyoneda<A>): Coyoneda<B> => ({
  lower: (use) => cy.lower((proj, data) => use((i) => g(proj(i)), data)),
});
const runCoyoneda = <A>(cy: Coyoneda<A>): A[] =>
  cy.lower((proj, data) => data.map(proj));

// 2. Codensity ($\Ran_M M$) 优化数组/单子的左嵌套 flatMap
type CodensityArr<A> = <R>(k: (a: A) => R[]) => R[];
const pureCod = <A>(a: A): CodensityArr<A> => (k) => k(a);
const bindCod = <A, B>(
  ma: CodensityArr<A>,
  f: (a: A) => CodensityArr<B>
): CodensityArr<B> => (k) => ma((a) => f(a)(k));
const lowerCod = <A>(ca: CodensityArr<A>): A[] => ca((a) => [a]);
```

——

> [!WARNING] 非逐点 Kan 扩张的反例、双自然复合陷阱与导出函子左右颠倒
> 1. **全忠实函子上的非逐点 Kan 扩张未必是真扩张**：设 $K \colon \mathbf{1} + \mathbf{1} \hookrightarrow (\ell \leftarrow m \to r)$ 把两个离散点嵌入跨度范畴的两端，令 $\mathcal{E}$ 为仅有五个对象与四条非恒等态射的锯齿范畴 $L \xrightarrow{f} L' \xleftarrow{g} M \xrightarrow{h} R' \xleftarrow{k} R$，函子 $F$ 将两点映到 $L, R$。可以验证 $G(\ell)=L', G(m)=M, G(r)=R'$ 与 $\eta = (f, k)$ 是唯一存在的一对 $(G, F \Rightarrow GK)$，因而自动满足定义 8.1 的左 Kan 扩张万有性。然而 $\eta$ 的分量 $f, k$ **并非同构**——根本原因在于 $(K \downarrow m)$ 为空且 $\mathcal{E}$ 没有始对象，故该左 Kan 扩张*不是逐点的*。
> 2. **双自然变换一般不能复合**：与普通自然变换不同，两个双自然变换 $P \ddot{\Rightarrow} Q$ 与 $Q \ddot{\Rightarrow} R$ 的逐对象复合未必满足双自然六边形公理，因此在高阶演算中常需借助外自然变换（extranaturality）或直接转为端/余端操作。
> 3. **导出函子与 Kan 扩张的“左右相反”**：在同调代数中，总**左**导出函子 $\mathbf{L}F$ 定义为**右** Kan 扩张 $\operatorname{Ran}_\gamma(\delta F)$，而总**右**导出函子 $\mathbf{R}F$ 定义为**左** Kan 扩张 $\operatorname{Lan}_\gamma(\delta F)$，切勿混淆：原因在于左导出函子从左侧逼近 $F$（存在自然变换 $\mathbf{L}F \circ \gamma \Rightarrow \delta F$），恰符合右 Kan 扩张余单位的方向。

> [!NOTE] Kan 扩张与端/余端的三重维度
> **万有结构与统一视角**从 $2^x$ 的左右逼近出发，用逗号范畴建立逐点公式与全忠实扩张定理，剖析逐点性与导出函子的绝对性，并将极限、伴随、米田引理、稠密定理与超滤子余稠密单子纳入 Kan 扩张的统一版图；**符号微积分视角**将端与余端化为积分演算引擎，借由 Fubini 换序、忍者米田引理（Dirac $\delta$ 类比）与 Stokes 定理、层茎等跨界实例，将冗长证明浓缩为几行同构链；**类型与算法视角**则将端对应全称量词 $\forall$、余端对应存在量词 $\exists$、自然变换对应参数多态函数，使 $\operatorname{Ran}/\operatorname{Lan}/\texttt{Coyoneda}/\texttt{Codensity}$ 直接成为函数式编程中的融合优化与复杂度加速技术。

## 本章习题

1. **8.1** **[基础]**  计算任意函子 $F \colon \mathcal{C} \to \mathcal{E}$ 沿恒等函子 $\mathrm{id}_{\mathcal{C}}$ 的左、右 Kan 扩张。进一步证明 Kan 扩张的传递性：给定可复合函子 $\mathcal{C} \xrightarrow{J} \mathcal{D} \xrightarrow{K} \mathcal{B}$ 及 $F \colon \mathcal{C} \to \mathcal{E}$，若 $(G, \zeta)$ 是 $F$ 沿 $J$ 的左 Kan 扩张，证明 $(H, \eta)$ 是 $G$ 沿 $K$ 的左 Kan 扩张当且仅当 $(H, (\eta J) \circ \zeta)$ 是 $F$ 沿 $KJ$ 的左 Kan 扩张。
2. **8.2** **[基础]**  将实数与有理数视作偏序范畴，给定单调递增函数 $f \colon (\mathbb{Q}, \le) \to (\mathbb{R}, \le)$。给出其沿包含 $\mathbb{Q} \hookrightarrow \mathbb{R}$ 的左 Kan 扩张与右 Kan 扩张同时存在且彼此相等的充要分析条件（提示：考虑有界性与在每个无理点处的左右极限）。
3. **8.3** **[进阶]**  设 $\mathbf{2} = (0 \to 2)$ 为“走路箭头”范畴，$\mathbf{3} = (0 \to 1 \to 2)$ 为可复合对范畴，令 $d^1 \colon \mathbf{2} \hookrightarrow \mathbf{3}$ 为将唯一非恒等箭头映到复合箭头 $0 \to 2$ 的嵌入函子。对任意范畴 $\mathcal{C}$ 和任意态射 $f \colon A \to B$（视作函子 $\mathbf{2} \to \mathcal{C}$），显式构造 $f$ 沿 $d^1$ 的左、右 Kan 扩张，并说明为何两者都是严格扩张却一般不同构。
4. **8.4** **[进阶]**  (a) 仿照定理 8.10 的证明，利用端/余端演算（Hom 保端、余张量伴随、Fubini 换序与忍者米田引理）完整证明右 Kan 扩张积分公式 $\operatorname{Ran}_K F(d) \cong \int_{c \in \mathcal{C}} \bigl[\mathcal{D}(d, Kc),\, Fc\bigr]$；(b) 构造具体反例说明两个双自然变换 $\alpha \colon P \ddot{\Rightarrow} Q$ 与 $\beta \colon Q \ddot{\Rightarrow} R$ 的逐分量复合未必仍是双自然变换。
5. **8.5** **[挑战]**  验证定义 8.13 中由 $T^G = \operatorname{Ran}_G G$ 构造的三元组 $(T^G, \eta, \mu)$ 满足单子的全部结合律与左右单位律公理；并证明：若 $G \colon \mathcal{D} \to \mathcal{C}$ 具有左伴随 $F \dashv G$，则余稠密单子 $\operatorname{Ran}_G G$ 必然存在且同构于伴随诱导单子 $GF$。
6. **8.6** **[编程]**  在 Haskell 或 TypeScript 中完成以下实验：(a) 对任意二叉树结构或自定义非函子类型构造子实现 `Coyoneda f a`，并验证将 $10^5$ 次连续 `fmap` 作用在其上时不会构造中间数据结构；(b) 用 `Codensity` 单子包装一个带左嵌套拼接操作（例如左结合的自由单子或列表构造）的递归程序，对比包装前后在规模 $n = 2000$ 时的运行时间差异，并用定义 8.13 解释加速背后的范畴原理。
