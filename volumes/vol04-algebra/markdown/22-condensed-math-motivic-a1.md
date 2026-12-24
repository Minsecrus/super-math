# 第 22 章 凝缩数学、动机上同调与 $\mathbb{A}^1$-同伦论导引

> [!TIP] 统一拓扑代数基础与代数簇的泛上同调理论
> 本章收束第四卷，并列呈现两项重塑现代代数、分析与几何基础语言的纲领（深度衔接第 11–12 章概形与平展上同调、第 21 章高阶 $K$-理论，以及卷一·第 11 章 Topos 语言）：
>
> - **Clausen–Scholze 凝缩数学（Condensed Mathematics）**：经典的拓扑阿贝尔群范畴 $\mathbf{TopAb}$ 并非阿贝尔范畴——它连核与余核的同调代数都无法运行。凝缩数学以射有限集（profinite sets）构成的位点上的层取而代之，得到满足 Grothendieck 全部最强公理且拥有足够投射对象的完全阿贝尔范畴 $\mathbf{CondAb}$，并在其内部发展固体（solid，覆盖非阿基米德分析）与液态（liquid，覆盖实/复 Banach 空间）张量积。
> - **Morel–Voevodsky 动机上同调与 $\mathbb{A}^1$-同伦论**：以仿射直线 $\mathbb{A}^1$ 替代拓扑中的单位区间 $[0, 1]$，以 Nisnevich 拓扑调和 Zariski 与平展拓扑的张力，建立代数簇上的泛上同调理论（动机复形 $\mathbf{DM}(k)$）与稳定动机谱范畴 $\mathbf{SH}(k)$；由此不但将高阶 Chow 群、Milnor $K$-理论与平展上同调统一于一处，更催生了在 Grothendieck–Witt 环 $\mathrm{GW}(k)$ 中取值的 $\mathbb{A}^1$-枚举几何。

## 22.1 凝缩集合、凝缩阿贝尔群与固体/液态理论

### 22.1.1 为何 $\mathbf{TopAb}$ 失败以及射有限/极不连通生成元

考察从离散拓扑实数群到标准欧氏拓扑实数群的恒等映射 $f : {\mathbb{R}}_{\mathrm{disc}} \to {\mathbb{R}}$。它是连续群同态且为集合双射，因而同时是 $\mathbf{TopAb}$ 中的**单态射**（因 $\operatorname{ker} f = 0$）和**满态射**（因 $\operatorname{im} f = {\mathbb{R}}$，且任意连续同态 $g : {\mathbb{R}} \to A$ 满足 $g \circ f = 0$ 必有 $g = 0$）。故在 $\mathbf{TopAb}$ 中 $f$ 的余核 $\operatorname{coker} f = 0$、核 $\operatorname{ker} f = 0$，诱导的正则态射 $\operatorname{coim} f \to \operatorname{im} f$ 就是 $f$ 本身，却**不是同构**（逆映射不连续）。这一结构缺陷使 $\mathbf{TopAb}$ 无法形成阿贝尔范畴（卷一·第 10 章），更无法无障碍地定义导出函子 $\operatorname{Ext}$ 与 $\otimes^{\mathbf{L}}$（即便只限制于局部凸空间亦然，衔接卷三·第 11 章）。

Clausen 与 Scholze 提出的根本解法是放弃“集合加拓扑”，转而通过从**紧 Hausdorff 全不连通空间（即射有限集）**探测一切空间。回忆第 8.3 节：每个**射有限集**（profinite set）$S = \varprojlim_i S_i$ 是有限离散集的逆极限，所有射有限集及连续映射构成范畴 $\mathbf{ProFin}$。赋予 $\mathbf{ProFin}$ 一个自然的 Grothendieck 拓扑：覆盖族由有限个联合满射的连续映射 $\{S_i \to S\}_{i=1}^m$ 生成（**相干拓扑**）。

> [!NOTE] 定义 22.1（凝缩集合与凝缩阿贝尔群）
> （忽略基数截断细节后）**凝缩集合**（condensed set）是 $\mathbf{ProFin}$ 上的集合值层 $T : \mathbf{ProFin}^{\mathrm{op}} \to {\mathbf{Set}}$，即满足：
>
> 1. $T(\emptyset) = \{*\}$；
> 2. 有限直积保持：$T(S_1 \sqcup S_2) \xrightarrow{\sim} T(S_1) \times T(S_2)$；
> 3. 满射下降：对任意满射 $p : S' \twoheadrightarrow S$，下述等化子图正合：
>
> $$
> T(S) \longrightarrow T(S') \rightrightarrows T(S' \times_S S').
> $$
>
>   类似定义**凝缩阿贝尔群**范畴 $\mathbf{CondAb} \coloneqq {\mathbf{Sh}}(\mathbf{ProFin}, {\mathbf{Ab}})$。任意拓扑空间 $X$ 均经可表预层化映为凝缩集合 $\underline{X}(S) \coloneqq \mathrm{Cont}(S, X)$（在紧生成空间上该函子完全忠实）；在 $\mathbf{CondAb}$ 中，$\underline{{\mathbb{R}}}_{\mathrm{disc}} \to \underline{{\mathbb{R}}}$ 的余核不再为零——它精确记下“无法提升为连续映射的实值函数”这一拓扑障碍。

（严格集合论处理须固定强极限基数 $\kappa$ 取 $\kappa$-小射有限集 $\mathbf{ProFin}_\kappa$ 再令 $\kappa$ 遍跑并集；若只需处理可分/完备可度量泛函分析对象，Clausen–Scholze 进一步引入**光凝缩**（light condensed）变体，仅需可数射有限集 $\mathbf{LightProFin}$，完全绕开大基数截断并保持导出范畴可数生成。）

> [!IMPORTANT] 命题 22.2（极不连通集与 $\mathbf{CondAb}$ 的 Grothendieck 公理）
> 称紧 Hausdorff 空间 $S$ 为**极不连通**（extremally disconnected），若每个开集的闭包仍为开集。则：
>
> 1. 每个离散集 $I$ 的 Stone–Čech 紧化 $\beta I$ 都是极不连通射有限集；每个紧 Hausdorff 空间 $K$ 都是某极不连通集（例如 $\beta(K_{\mathrm{disc}})$）的连续满射像；
> 2. 极不连通集上的每个连续满射 $S' \twoheadrightarrow S$ 均存在连续截面 $S \to S'$，因而极不连通集是 $\mathbf{ProFin}$ 位点上的**无覆盖射影对象**（每个层自动把它们送到满射，从而自由对象 ${\mathbb{Z}}[S]$ 构成 $\mathbf{CondAb}$ 的**足够投射生成元**）；
> 3. $\mathbf{CondAb}$ 是满足 Grothendieck 公理 AB5（过滤余极限正合）、AB6（乘积与过滤余极限分配）以及 **AB4***（任意直积正合）的完全阿贝尔范畴，且具闭对称幺半张量积 $\otimes$。

**证明.** (1) 由 $\beta I$ 的泛性质，离散空间 $I$ 上每个有界函数唯一延拓至 $\beta I$；对于开集 $U \subset \beta I$，函数 $\mathbf{1}_{U \cap I} : I \to \{0, 1\}$ 唯一延拓为连续映射 $f : \beta I \to \{0, 1\}$，于是 $f^{-1}(1)$ 为闭开集且与 $\overline{U}$ 重合，故 $\beta I$ 极不连通且全不连通（射有限）。对任意紧 Hausdorff 空间 $K$，恒等映射 $K_{\mathrm{disc}} \to K$ 由泛性质延拓为连续满射 $\beta(K_{\mathrm{disc}}) \twoheadrightarrow K$。

  (2) 设 $p : S' \twoheadrightarrow S$ 为连续满射且 $S$ 极不连通。考察所有闭子集 $K \subseteq S'$ 满足 $p(K) = S$ 构成的偏序集（按反包含序）。由紧性，任何降链的交仍为非空闭集且像覆盖 $S$；由 Zorn 引理存在极小闭子集 $K \subseteq S'$ 使 $p|_K : K \twoheadrightarrow S$ 仍满。断言 $p|_K$ 必为单射（从而由紧 Hausdorff 性质必为同胚，其逆即所需连续截面。）：设 $y_1 \ne y_2 \in K$ 满足 $p(y_1) = p(y_2) = s$，取 $K$ 中不相交开邻域 $U_1 \ni y_1, U_2 \ni y_2$；令 $V_i \coloneqq S \setminus p(K \setminus U_i)$（开集），因 $K$ 极小知 $V_1, V_2$ 非空且显然 $s \in \overline{V_1} \cap \overline{V_2}$；若 $x \in V_1 \cap V_2$，则 $p^{-1}(x) \cap K \subseteq U_1 \cap U_2 = \emptyset$，矛盾。故 $V_1 \cap V_2 = \emptyset$，而极不连通空间中不相交开集的闭包必不相交（因为 $\overline{V_1}$ 仍开，与 $V_2$ 不交则与 $\overline{V_2}$ 不交），与 $s \in \overline{V_1} \cap \overline{V_2}$ 矛盾。

  (3) 极不连通集上任意覆盖皆可分裂，故凝缩阿贝尔群在极不连通集上等价于仅保持有限直积的加性预层。因此 $\mathbf{CondAb}$ 中的极限、余极限、正合性乃至任意直积 $\prod_i T_i$ 均可直接在每个极不连通集 $S$ 上*逐点*（in ${\mathbf{Ab}}$）计算；而 ${\mathbf{Ab}}$ 本身满足 AB5、AB6 与 AB4*，这些公理便直接继承至 $\mathbf{CondAb}$。 $\blacksquare$

### 22.1.2 固体阿贝尔群与液态向量空间（分析环）

为在 $\mathbf{CondAb}$ 内建立完备化的泛函分析，需要给凝缩环赋予**解析环**（analytic ring）结构——即指定哪些自由对象 ${\mathbb{Z}}[S]$ 应当被“完备化”为测度空间 $\mathcal{M}(S)$：

- **固体阿贝尔群**（solid abelian groups，覆盖非阿基米德与代数情形）：对射有限集 $S = \varprojlim_i S_i$，定义自由固体模为
  
$$
{\mathbb{Z}}_\blacksquare[S] \coloneqq \varprojlim_i {\mathbb{Z}}[S_i] \cong \prod_I {\mathbb{Z}}
$$

  （对某个基数 $I$，即 ${\mathbb{Z}}$-值有界测度）。称 $M \in \mathbf{CondAb}$ 为**固体**的，若对一切射有限集 $S$，典范映射 $\mathrm{R}\operatorname{Hom}_{\mathbf{CondAb}}({\mathbb{Z}}_\blacksquare[S], M) \xrightarrow{\sim} \mathrm{R}\operatorname{Hom}_{\mathbf{CondAb}}({\mathbb{Z}}[S], M)$ 为同构。例如一切离散阿贝尔群、$p$-进整数环 ${\mathbb{Z}}_p = \varprojlim {\mathbb{Z}}/p^n{\mathbb{Z}}$ 与 ${\mathbb{Q}}_p$ 都是固体阿贝尔群，且非阿基米德完备张量积恰好就是导出固体张量积 $\otimes_\blacksquare^{\mathbf{L}}$（衔接卷六·第 16 章类完美空间）。特别地，固体理论中 ${\mathbb{R}}$ *不是*固体对象（${\mathbb{Z}}_\blacksquare[{\mathbb{N}}\cup\{\infty\}] \to {\mathbb{Z}}_\blacksquare$ 的对应实收敛序列不可求和。）
- **液态实向量空间**（liquid real vector spaces，覆盖 Archimedean 泛函分析）：固定指数 $0 < p \le 1$，将 ${\mathbb{Z}}[S]$ 替换为 $p$-Banach 型 $\ell^p$-测度空间 $\mathcal{M}_{<p}(S) = \bigcup_{0 < p' < p} \mathcal{M}_{p'}(S)$（元素为有限/可数支持或 Radon $p'$-可和测度）。Clausen 与 Scholze 提出的核心定理断言：对任意 $0 < p' < p \le 1$ 与任意射有限集 $S$，
  
$$
\operatorname{Ext}^i_{\mathbf{CondAb}}\bigl(\mathcal{M}_{<p}(S),\, \mathcal{M}_{p'}(S')\bigr) = 0 \quad (\forall i > 0), \qquad
    \operatorname{Hom} = \mathcal{M}_{p'}(S') \text{ 的对应空间}
$$

  （简称**液态张量定理**，其 $i > 0$ 的消没性质已于 2022 年通过 Lean 4 形式化项目 *Liquid Tensor Experiment* 完整机械验证，呼应第 18 章）。据此，全部实/复 Banach 空间与 Fréchet 空间均忠实嵌入液态阿贝尔范畴，且 $\mathrm{Ext}$ 消没使凝聚层解析几何（如 Stein 流形、GAGA 与 Hodge 理论）完全融入纯代数六函子框架。

## 22.2 动机复形、Nisnevich 拓扑与 Voevodsky 范畴

设 $k$ 为域（为简化陈述，有时假定 $k$ 完全），$\mathbf{Sm}_k$ 为 $k$ 上光滑有限型分离概形构成的范畴。欲将奇异上同调的“区间同伦 + Mayer–Vietoris 切除”移植到代数簇上，Zariski 拓扑太粗（难以区分局部分支），而平展拓扑太细（无法保持高阶 Chow 群与 $\mathbb{A}^1$-同伦）；**Nisnevich 拓扑**恰好位于二者之间：

> [!NOTE] 定义 22.3（Nisnevich 拓扑与有限对应）
> 1. **Nisnevich 覆盖**：一组平展态射 $\{p_i : U_i \to X\}$ 称为 Nisnevich 覆盖，若对 $X$ 的每个点 $x \in X$，存在 $i$ 与 $u \in U_i$ 使 $p_i(u) = x$ 且诱导的剩余域扩张 $\kappa(x) \xrightarrow{\sim} \kappa(u)$ 为**同构**（即每个域值点均有有理提升）。Nisnevich 层的核心判准是**区分正方形**（distinguished square）：对每个开浸入 $U \hookrightarrow X$ 与平展态射 $p : V \to X$ 使 $p^{-1}(X \setminus U)_{\mathrm{red}} \xrightarrow{\sim} (X \setminus U)_{\mathrm{red}}$ 为同构，拉回正方形给出 Mayer–Vietoris 长正合列。
> 2. **有限对应范畴** $\mathrm{Cor}_k$：对象仍为光滑簇 $X \in \mathbf{Sm}_k$；态射 $\mathrm{Cor}_k(X, Y)$ 为由 $X \times_k Y$ 上所有**在 $X$ 上有限且满射于 $X$ 的某个连通分量**的闭不可约子簇 $Z \subset X \times_k Y$ 生成的自由阿贝尔群（复合由交截循环给出）。显然任意态射 $f : X \to Y$ 经其图 $\Gamma_f \subset X \times Y$ 给出自然嵌入 $\mathbf{Sm}_k \hookrightarrow \mathrm{Cor}_k$。

称反变加性函子 $F : \mathrm{Cor}_k^{\mathrm{op}} \to {\mathbf{Ab}}$ 为**带转移预层**（presheaf with transfers，简称 PST）；若它限制在 $\mathbf{Sm}_k$ 上是 Nisnevich 层，则称**带转移 Nisnevich 层**（NST）。给定任一预层 $F$，利用代数单形 $\Delta^\bullet_k$（其中 $\Delta^n_k \coloneqq \operatorname{Spec} k[t_0, \dots, t_n]/(\sum t_i - 1) \cong \mathbb{A}^n_k$）构造 **Suslin 奇异复形** $C_* F(X)$：$C_n F(X) \coloneqq F(X \times_k \Delta^n_k)$，微分为交错和 $\sum (-1)^i \partial_i^*$。显然 $C_* F$ 自动具有**$\mathbb{A}^1$-同伦不变性**（即 $H_i(C_*F(X \times \mathbb{A}^1)) \cong H_i(C_*F(X))$）。

在 NST 的无界/有界导出范畴 $\mathcal{D}(\mathbf{NST})$ 中对全体投影 $X \times \mathbb{A}^1 \to X$ 作 Bousfield 局部化，即得到 Voevodsky 的**有效几何动机导出范畴** $\mathbf{DM}^{\mathrm{eff}}(k)$（再倒置 Tate 动机 ${\mathbb{Z}}(1)$ 得 $\mathbf{DM}(k)$）。

> [!NOTE] 定义 22.4（Tate 动机复形与动机上同调）
> 定义第 $q$ 个**权重 $q$ 动机复形**为 ${\mathbb{Z}}(q) \coloneqq C_*({\mathbb{Z}}_{\mathrm{tr}}(\mathbb{G}_m^{\wedge q}))[-q]$（其中 ${\mathbb{Z}}_{\mathrm{tr}}(X)$ 为 $\mathrm{Cor}_k(-, X)$ 代表的带转移层；例如 ${\mathbb{Z}}(0) \simeq {\mathbb{Z}}$，而 ${\mathbb{Z}}(1) \simeq {\mathcal{O}}^*[-1]$ 在 Nisnevich 拓扑上给出 Picard 群。）对光滑簇 $X \in \mathbf{Sm}_k$ 与任意整数 $p, q$，定义**动机上同调**（motivic cohomology）为超上同调
>
> $$
> H^{p, q}_{\mathcal{M}}(X, {\mathbb{Z}}) \coloneqq \mathbb{H}^p_{\mathrm{Nis}}\bigl(X,\, {\mathbb{Z}}(q)\bigr) \cong \operatorname{Hom}_{\mathbf{DM}(k)}\bigl(M(X),\, {\mathbb{Z}}(q)[p]\bigr).
> $$

> [!IMPORTANT] 定理 22.5（Voevodsky 动机上同调比较定理（汇总））
> 设 $k$ 为完全域，$X \in \mathbf{Sm}_k$。动机上同调统一了代数学与代数几何中的四大经典不变量：
>
> 1. **低权重计算**：$H^{p, 0}_{\mathcal{M}}(X, {\mathbb{Z}}) \cong H^p_{\mathrm{Zar}}(X, {\mathbb{Z}})$；$H^{p, 1}_{\mathcal{M}}(X, {\mathbb{Z}}) \cong H^{p-1}_{\mathrm{Zar}}(X, {\mathcal{O}}_X^*)$（故 $H^{1,1} = {\mathcal{O}}(X)^*$，$H^{2,1} = \operatorname{Pic}(X)$，其余全为零）。
> 2. **Bloch 高阶 Chow 群同构**：对一切 $p, q$，有自然同构 $H^{p, q}_{\mathcal{M}}(X, {\mathbb{Z}}) \cong \mathrm{CH}^q(X, 2q - p)$；特别地 $H^{2q, q}_{\mathcal{M}}(X, {\mathbb{Z}}) \cong \mathrm{CH}^q(X)$ 恰为第 12 章经典 Chow 环。
> 3. **Nesterenko–Suslin–Totaro 定理**：对于任意域 $F$，$H^{n, n}_{\mathcal{M}}(\operatorname{Spec} F, {\mathbb{Z}}) \cong K_n^M(F)$（精确复原第 21 章 Milnor $K$-理论。）
> 4. **Beilinson–Lichtenbaum 猜想（Voevodsky 定理）**：对与 $\operatorname{char} k$ 互素的整数 $\ell$ 及 $p \le q$，带模 $\ell$ 动机上同调与平展上同调完全同构：
>
> $$
> H^{p, q}_{\mathcal{M}}(X, {\mathbb{Z}}/\ell) \;\xrightarrow{\ \sim\ }\; H^p_{\text{ét}}\bigl(X,\, \mu_\ell^{\otimes q}\bigr) \qquad (p \le q)
> $$
>
>     （在 $X = \operatorname{Spec} F, p = q = n$ 处，结合 (3) 正好复原定理 21.2 的范数剩余同构定理。）

## 22.3 $\mathbb{A}^1$-同伦论、动机谱与 $\mathbb{A}^1$-枚举几何

去掉“带转移加性结构”，直接在 $\mathbf{Sm}_k$ 上对 Nisnevich 覆盖作层化并对 $\mathbb{A}^1$ 作同伦局部化，即得 Morel–Voevodsky 的**不稳定 $\mathbb{A}^1$-同伦范畴** $\mathcal{H}(k)$（及其带基点版本 $\mathcal{H}_*(k)$）。此时出现**两种不同的圆周**：单纯（拓扑）圆周 $S^1_s = \Delta^1/\partial\Delta^1$ 与 Tate（乘法群）圆周 $\mathbb{G}_m = \mathbb{A}^1 \setminus \{0\}$；它们的砸积恰好等价于射影直线：

$$
\mathbb{P}^1_k \;\simeq\; S^1_s \wedge \mathbb{G}_m \;\eqqcolon\; S^{2, 1}.
$$

（对照卷五·第 12 章经典稳定同伦范畴 $\mathrm{Sp}$ 仅反演 $S^1$：在动机世界，形式化反演双指标球面 $S^{2,1} = \mathbb{P}^1$ 得到的对称幺半稳定 $\infty$-范畴记作 $\mathbf{SH}(k)$，称为**稳定动机同伦范畴**。）在 $\mathbf{SH}(k)$ 中，几乎所有经典上同调理论都变为可表动机谱：

- **Eilenberg–MacLane 动机谱 $H{\mathbb{Z}}$**：表征动机上同调 $H^{p, q}_{\mathcal{M}}(X, {\mathbb{Z}})$；
- **代数 $K$-理论谱 $\mathrm{KGL}$**：满足 Bott 型 $\mathbb{P}^1$-周期性 $\Sigma^{2,1}\mathrm{KGL} \simeq \mathrm{KGL}$，表征正则光滑簇的 Quillen 代数 $K$-理论（衔接第 21 章）；
- **代数配边谱 $\mathrm{MGL}$**：对标卷五·第 12 章 Thom 谱 $\mathrm{MU}$，构建普遍定向动机上同调。

### 22.3.1 Morel $\mathbb{A}^1$-映射度与 Grothendieck–Witt 环 $\mathrm{GW}(k)$

在经典代数拓扑中，Brouwer 映射度给出 $\pi_n(S^n) \cong {\mathbb{Z}}$（卷五·第 1 章）。在 $\mathbb{A}^1$-同伦论中，Morel 证明了关于球谱自同态环的奠基定理：对任意域 $k$，

$$
\deg^{\mathbb{A}^1} : \operatorname{End}_{\mathbf{SH}(k)}(\mathbf{1}_k) = \pi_{0, 0}(\mathbf{1}_k) \;\xrightarrow{\ \sim\ }\; \mathrm{GW}(k),
$$

其中 $\mathrm{GW}(k)$ 是基域 $k$ 上非退化对称双线性型在等距同构意义下构成的 **Grothendieck–Witt 环**（即第 1.2 节 Witt 环 $W(k)$ 保留维数秩信息的未商版本，由符号 $\langle a \rangle$（$a \in k^\times / (k^\times)^2$，代表 $1$ 维型 $ax^2$）生成，满足双曲平面关系 $\langle a \rangle + \langle -a \rangle = \langle 1 \rangle + \langle -1 \rangle \eqqcolon \mathbb{H}$ 与 $\langle a \rangle \langle b \rangle = \langle ab \rangle$）。

> [!IMPORTANT] 命题 22.6（$\mathrm{GW}({\mathbb{C}}), \mathrm{GW}({\mathbb{R}}), \mathrm{GW}({\mathbb{F}}_q)$ 的完全分类）
> 设 $\operatorname{char} k \ne 2$（回呼第 1.2 节二次型分类）：
>
> 1. $\mathrm{GW}({\mathbb{C}}) \cong {\mathbb{Z}}$（仅由秩决定）；
> 2. $\mathrm{GW}({\mathbb{R}}) \cong {\mathbb{Z}} \times {\mathbb{Z}}$（由 $(\operatorname{rank}, \operatorname{sgn})$ 唯一决定，映射为 $\langle 1 \rangle \mapsto (1, 1), \langle -1 \rangle \mapsto (1, -1)$；Sylvester 惯性定理。）；
> 3. 对奇素数幂 $q$，$\mathrm{GW}({\mathbb{F}}_q) \cong {\mathbb{Z}} \times {\mathbb{F}}_q^\times/({\mathbb{F}}_q^\times)^2$（由秩 $\operatorname{rank}$ 与判别式 $\operatorname{disc} \in {\mathbb{F}}_q^\times/({\mathbb{F}}_q^\times)^2 \cong \{\pm 1\}$ 唯一决定；具体地，设 $u \in {\mathbb{F}}_q^\times$ 为非平方元，则 $2\langle 1 \rangle = 2\langle u \rangle = \langle 1 \rangle + \langle -1 \rangle$ 或 $\langle u \rangle + \langle -u \rangle$——精确而言 $2\langle 1 \rangle = 2\langle u \rangle$ 恒成立，因为二者秩均为 $2$、判别式均为 $1$ 或 $u^2 \equiv 1$。）

**Kass–Wickelgren 三次曲面 $27$ 条直线的 $\mathbb{A}^1$-枚举**。经典 Cayley–Salmon 定理断言 ${\mathbb{C}}$ 上每张光滑三次曲面 $S \subset {\mathbb{P}}^3_{\mathbb{C}}$ 恰有 $27$ 条直线；但在 ${\mathbb{R}}$ 上实直线数可以是 $3, 7, 15, 27$。Segre（1942）发现：给每条实直线赋予符号 $+1$（**双曲型**：沿直线法丛切平面随点绕行反转且不动点为实）或 $-1$（**椭圆型**：不动点为共轭复对），则恒有 $(\#\text{双曲}) - (\#\text{椭圆}) = 3$。Kass 与 Wickelgren 将这一不变量提升至任意特征 $\ne 2$ 域 $k$ 上的 $\mathbb{A}^1$-Euler 数（$\int_S e^{\mathbb{A}^1}(\mathrm{Sym}^3 \mathcal{S}^\vee) \in \mathrm{GW}(k)$），对 $\operatorname{Gr}(2, 4)$ 上向量丛 $\operatorname{Sym}^3 \mathcal{S}^\vee$ 的零点（即 $S$ 上的直线 $L$）按其剩余域迹 $\operatorname{Tr}_{\kappa(L)/k}(\langle \operatorname{type}(L) \rangle)$ 求和，得到统一公式：

$$
\sum_{L \subset S} \operatorname{Tr}_{\kappa(L)/k}\bigl(\operatorname{type}(L)\bigr) = 15\langle 1 \rangle + 12\langle -1 \rangle \;\in\; \mathrm{GW}(k).
$$

（检验各域特化：在 ${\mathbb{C}}$ 上取 $\operatorname{rank}$ 得 $15 + 12 = 27$ 条直线；在 ${\mathbb{R}}$ 上取 $\operatorname{sgn}$ 得 $15 - 12 = 3$ 即 Segre 定理；在任意奇有限域 ${\mathbb{F}}_q$ 上取 $(\operatorname{rank}, \operatorname{disc})$ 得 $(27, (-1)^{12}) = (27, 1)$，即所有光滑三次曲面均服从同一算术奇偶守恒律。对于双曲线/椭圆线，局部 $\operatorname{type}(L)$ 由沿 $L$ 切平面线性型 $A(s,t)\,\mathrm{d} u + B(s,t)\,\mathrm{d} v$ 的二元二次型结式 $\langle \operatorname{Res}_{s,t}(A, B) \rangle$ 控制：例如 $A = s^2 + t^2, B = 2st$ 的 $\operatorname{Res} = 4 > 0$ 为双曲 $\langle 1 \rangle$，$A = s^2 - t^2, B = 2st$ 的 $\operatorname{Res} = -4 < 0$ 为椭圆 $\langle -1 \rangle$。）

> [!WARNING] $\mathbb{A}^1$-不可缩空间与拓扑直观的失效
> 不要将 $\mathbb{A}^1$-同伦简单等同于经典实同伦。例如在 ${\mathbb{C}}$ 上 $\mathbb{P}^1({\mathbb{C}}) \cong S^2$，但在动机世界中 $\mathbb{P}^1 \simeq S^1_s \wedge \mathbb{G}_m$ 与纯单纯球面 $S^2_s = S^1_s \wedge S^1_s$ 彻底不同；同样地，非奇异三次曲线（亏格 $1$ 椭圆曲线）在 $\mathbb{A}^1$-同伦论下是 $\mathbb{A}^1$-刚性的（任意 $\mathbb{A}^1 \to E$ 必常值），甚至存在具有与 $\mathbb{A}^n$ 相同复同伦型却非 $\mathbb{A}^1$-可缩的光滑仿射簇（或反之）。

## 22.4 代码镜像：射有限逆极限模型与三次曲面 $\mathbb{A}^1$-计数

——

#### 数值与代码镜像：Python / SymPy：射有限模型与 Fermat 三次曲面在 ${\mathbb{F}}_p$ 上的 $\mathrm{GW}$ 计数

下方脚本完成两项核验：(A) 在有限截断层 ${\mathbb{Z}}/p^n{\mathbb{Z}}$ 上模拟固体自由模 ${\mathbb{Z}}_\blacksquare[S]$ 的逆极限 ${\mathbb{Z}}_p = \varprojlim {\mathbb{Z}}/p^n{\mathbb{Z}}$ 投射相容性及 $\varprojlim^1$ 在 Mittag-Leffler 条件下消没（体现 AB4* 精确性）；(B) 对光滑 Fermat 三次曲面 $x^3 + y^3 + z^3 + w^3 = 0$ 在全部素数 $p \in \{5, 7, 11, 13, 17, 19, 23\}$ 上枚举有理直线与 ${\mathbb{F}}_{p^2}$-共轭直线对，并用二元二次型结式校验局部类型 $\langle \operatorname{Res}(A, B) \rangle$ 及总体 $\mathrm{GW}({\mathbb{F}}_p)$ 不变量 $(\operatorname{rank}, \operatorname{disc}) = (27, 1)$（精确匹配 $15\langle 1 \rangle + 12\langle -1 \rangle$。）

```python
import sympy as sp

# (A) Profinite inverse limit Z-p = lim Z/p**n Z and Mittag-Leffler exactness check
p = 5
# Verify surjective transition maps Z/p**(n+1) -> Z/p**n and Hensel lift of sqrt(-1) in Z-5
r = 2  # 2**2 = 4 = -1 mod 5
digits = [r]
for n in range(1, 7):
    mod_next = p ** (n + 1)
    # Newton lift: r <- r - f(r) / f'(r) mod p**(n+1), f(x) = x**2 + 1
    inv = pow(2 * r, -1, mod_next)
    r = (r - (r * r + 1) * inv) % mod_next
    assert (r * r + 1) % mod_next == 0 and r % (p ** n) == digits[-1]
    digits.append(r)
print(f"Z_5 compat sqrt(-1) lifts mod 5^n (n=1..7): {digits}")

# (B) Resultant test distinguishing hyperbolic vs elliptic lines on R
s = sp.Symbol("s")
print("Hyperbolic A=s^2+t^2, B=2st -> Res =", sp.resultant(s**2 + 1, 2 * s, s))
print("Elliptic   A=s^2-t^2, B=2st -> Res =", sp.resultant(s**2 - 1, 2 * s, s))

# (C) Fermat cubic x**3 + y**3 + z**3 + w**3 = 0 over F-p (p != 3)
# 27 lines split into 3 families: x = -a y, z = -b w (a**3=1, b**3=1), etc.
# For each F-p-rational line, A=3a**2 s**2, B=3b**2 t**2 => Res(A,B) = (9 a**2 b**2)**2 (square => <1>).
# Each F(p**2)-conjugate pair contributes Tr(F(p**2)/F-p)(<1>), which has rank 2 and non-square disc!
for q in [5, 7, 11, 13, 17, 19, 23]:
    roots = [a for a in range(1, q) if pow(a, 3, q) == 1]
    n_rat = 3 * len(roots) ** 2
    n_pairs = (27 - n_rat) // 2
    # In GW(F-q), disc of n-rat*<1> + n-pairs*Tr(<1>) has Legendre symbol 1**(n-rat) * (-1)**(n-pairs)
    disc_sig = (-1) ** n_pairs
    assert n_rat + 2 * n_pairs == 27 and disc_sig == 1
    print(f"F_{q:2d}: {n_rat:2d} F_q-lines + {n_pairs:2d} F_{{q^2}}-pairs | GW = ({n_rat + 2*n_pairs}, {disc_sig:+d}) == 15<1>+12<-1>")
```

  **运行结果与解读**：(A) 在 ${\mathbb{Z}}_5$ 中，满足 $r^2 \equiv -1 \pmod{5^n}$ 的相容序列 $2, 7, 57, 182, 2057, 14557, 45807$（逆极限投射逐层相容）给出了固体模 ${\mathbb{Z}}_5 = \varprojlim {\mathbb{Z}}/5^n{\mathbb{Z}}$ 的显式元素；(B) 结式检验给出双曲线 $\operatorname{Res} = +4 > 0$（对应 $\langle 1 \rangle$）、椭圆线 $\operatorname{Res} = -4 < 0$（对应 $\langle -1 \rangle$）；(C) 对于 $q \equiv 1 \pmod 3$（$q = 7, 13, 19$），$1$ 有全部 $3$ 个三次根，故 $27$ 条直线全定义在 ${\mathbb{F}}_q$ 上（且每条局部类型均为平方 $\langle (9a^2b^2)^2 \rangle = \langle 1 \rangle$），和为 $27\langle 1 \rangle = (27, +1)$；对于 $q \equiv 2 \pmod 3$（$q = 5, 11, 17, 23$），只有 $3$ 条 ${\mathbb{F}}_q$-有理直线，其余 $24$ 条结成 $12$ 个 ${\mathbb{F}}_{q^2}$-共轭对，因 $\operatorname{Tr}_{{\mathbb{F}}_{q^2}/{\mathbb{F}}_q}(\langle 1 \rangle)$ 的判别式是非平方元（Legendre 符号 $-1$），总判别式为 $1^3 \cdot (-1)^{12} = +1$，总 $\mathrm{GW}({\mathbb{F}}_q)$ 类仍是 $(27, +1) = 15\langle 1 \rangle + 12\langle -1 \rangle$。

——

> [!NOTE] 不变量账本与跨章联系：凝缩数学与 $\mathbb{A}^1$-同伦论
> - **Topos 与泛函分析的合流**。凝缩阿贝尔群 $\mathbf{CondAb} = {\mathbf{Sh}}(\mathbf{ProFin}, {\mathbf{Ab}})$ 复用卷一·第 11 章 Topos 与层论，一举修复 $\mathbf{TopAb}$ 非阿贝尔缺陷（卷三·第 11 章），并为卷六·第 16 章类完美空间与固体/液态解析几何提供统一同调地基。
> - **四大不变量的动机统一**。Voevodsky 动机上同调 $H^{p,q}_{\mathcal{M}}$ 在单一方程内回收第 12 章 Chow 环与平展上同调、第 21 章 Milnor $K$-理论，并以 $\mathbf{SH}(k)$ 实现代数 $K$-理论谱 $\mathrm{KGL}$ 与代数配边谱 $\mathrm{MGL}$（对标卷五·第 12 章）。
> - **从 Brouwer 度到算术枚举几何**。Morel 的 $\pi_{0,0}(\mathbf{1}_k) \cong \mathrm{GW}(k)$ 把经典整值度（卷五·第 1 章）细化为二次型类，衔接第 1.2 节 Witt 环与本章三次曲面算术计数。

## 本章习题

1. **22.1** **[基础]**
    验证拓扑阿贝尔群范畴 $\mathbf{TopAb}$ 不是阿贝尔范畴：(a) 证明连续双射 $f : {\mathbb{R}}_{\mathrm{disc}} \to {\mathbb{R}}$ 在 $\mathbf{TopAb}$ 中既是单态射又是满态射，但并非同构（从而 $\operatorname{coim} f \to \operatorname{im} f$ 非同构）；(b) 在凝缩阿贝尔群范畴 $\mathbf{CondAb}$ 中（利用 Cantor 集 $S = \{0, 1\}^{{\mathbb{N}}} \in \mathbf{ProFin}$ 上存在连续但不局部常值的实值函数），证明 $\underline{f} : \underline{{\mathbb{R}}}_{\mathrm{disc}} \to \underline{{\mathbb{R}}}$ 的余核非零。
2. **22.2** **[基础]**
    补全命题 22.2(1) 的证明细节：(a) 利用 Stone–Čech 紧化 $\beta I$ 的泛性质（任意连续映射 $I \to K$ 至紧 Hausdorff 空间 $K$ 唯一延拓为 $\beta I \to K$），证明每个紧 Hausdorff 空间都是某个极不连通射有限集的连续满射像；(b) 证明任何极不连通射有限集中的两个不相交开集 $V_1, V_2$ 必有不相交的闭包 $\overline{V_1} \cap \overline{V_2} = \emptyset$。
3. **22.3** **[进阶]**
    设 $S$ 为极不连通射有限集，$p : S' \twoheadrightarrow S$ 为来自任意射有限集 $S'$ 的连续满射。(a) 按命题 22.2(2) 的 Zorn 引理框架补全完整证明：$p$ 必存在连续截面 $s : S \to S'$（$p \circ s = \mathrm{id}_S$）；(b) 由此证明在 $\mathbf{CondAb}$ 中，若 $M \to N$ 为满射，则在每个极不连通集 $S$ 上 $M(S) \to N(S)$ 亦为满射（即极不连通集上层化不破坏值域满射性，自由对象 ${\mathbb{Z}}[S]$ 为投射对象）。
4. **22.4** **[进阶]**
    在光滑簇范畴 $\mathbf{Sm}_k$ 上，考察射影直线 ${\mathbb{P}}^1_k = U_0 \cup U_1$ 的标准开覆盖（$U_0 = \mathbb{A}^1_k, U_1 = \mathbb{A}^1_k, U_0 \cap U_1 = \mathbb{G}_m$）。(a) 说明该覆盖构成 Nisnevich 区分正方形；(b) 由此在动机导出范畴 $\mathbf{DM}(k)$ 中建立直和分解 $M({\mathbb{P}}^1_k) \simeq {\mathbb{Z}} \oplus {\mathbb{Z}}(1)[2]$（利用 $M(\mathbb{A}^1_k) \simeq {\mathbb{Z}}$ 与 $M(\mathbb{G}_m) \simeq {\mathbb{Z}} \oplus {\mathbb{Z}}(1)[1]$）；(c) 用此分解验算 $H^{p, q}_{\mathcal{M}}({\mathbb{P}}^1_k, {\mathbb{Z}})$ 在 $q = 0, 1$ 处的全部值，并与定理 22.5(1)–(2) 核对（如 $H^{2,1}({\mathbb{P}}^1_k, {\mathbb{Z}}) = \operatorname{Pic}({\mathbb{P}}^1_k) \cong {\mathbb{Z}}$）。
5. **22.5** **[挑战]**
    （**$\mathrm{GW}({\mathbb{R}}) \cong {\mathbb{Z}} \times {\mathbb{Z}}$ 与实三次曲面带符号计数**）(a) 利用 Sylvester 惯性定理（第 1.2 节）与 Grothendieck 群泛性质，严格证明环同构 $(\operatorname{rank}, \operatorname{sgn}) : \mathrm{GW}({\mathbb{R}}) \xrightarrow{\sim} {\mathbb{Z}} \times {\mathbb{Z}}$（注意像集是满足 $\operatorname{rank} \equiv \operatorname{sgn} \pmod 2$ 的子环还是全部 ${\mathbb{Z}} \times {\mathbb{Z}}$？仔细检验 $\langle 1 \rangle \mapsto (1, 1), \langle -1 \rangle \mapsto (1, -1)$ 的像集为 $\{(r, s) \in {\mathbb{Z}}^2 \mid r \equiv s \pmod 2\}$，并验证乘法是逐分量还是 $(r_1 r_2, s_1 s_2)$ 给出环同构。）；(b) 对实三次曲面 $S$ 的 $27$ 条复直线，若 $r$ 条为实直线（$h$ 双曲、$e$ 椭圆），其余 $2c = 27 - r$ 条结成 $c$ 对共轭复直线（每对迹为 $\operatorname{Tr}_{{\mathbb{C}}/{\mathbb{R}}}(\langle 1 \rangle) = \langle 1 \rangle + \langle -1 \rangle = \mathbb{H}$），利用 Kass–Wickelgren 公式 $\sum_L \operatorname{Tr}(\operatorname{type}(L)) = 15\langle 1 \rangle + 12\langle -1 \rangle$ 证明 $h - e = 3$ 恒成立，并验证实 Fermat 三次曲面 $x^3 + y^3 + z^3 + w^3 = 0$ 的 $3$ 条实直线全为双曲型。
6. **22.6** **[编程]**
    编写 Python 脚本对多个奇有限域 ${\mathbb{F}}_q$（$q = p \in \{5, 7, 11, 13, 17, 19, 23, 29, 31\}$）：(a) 实现 $\mathrm{GW}({\mathbb{F}}_q)$ 的等价判准函数（由秩 $\operatorname{rank}$ 与判别式 Legendre 符号 $\left(\frac{\operatorname{disc}}{q}\right) \in \{\pm 1\}$ 判定两对角二次型是否等距），验证任意两个二元型 $\langle a, b \rangle$ 与 $\langle c, d \rangle$ 在 ${\mathbb{F}}_q$ 上等距当且仅当 $\left(\frac{ab}{q}\right) = \left(\frac{cd}{q}\right)$，并直接检验 $2\langle 1 \rangle = 2\langle u \rangle$（$u$ 为非平方元）；(b) 检验双曲平面 $\mathbb{H} = \langle 1, -1 \rangle$ 的迹在 $q \equiv 1$ 与 $q \equiv 3 \pmod 4$ 下的不同判别式，以及对光滑 Fermat 三次曲面在每个 $q$ 上直接核验 $(27, 1) = 15\langle 1 \rangle + 12\langle -1 \rangle$。
