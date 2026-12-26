# 第 14 章 向量丛、主 $G$-丛与分类空间

> [!TIP] 从局部乘积到整体扭转：四大标本上的丛拓扑
> 若一族线性空间或几何纤维随底流形上的点连续变动，局部上它只是直积 $U \times F$，整体却可能出现无法解开的拓扑扭转。四件基本标本即能说明其核心现象：在圆周 $S^1 \cong {\mathbb{RP}}^1$ 上，平凡圆柱 $S^1\times{\mathbb{R}}$ 与 Möbius 实线丛 $\gamma^1_{\mathbb{R}}$ 局部完全相同，但后者剥去零截面后仍连通，任何连续整体截面必在某处归零；然而将两份 Möbius 丛作直和后又化为平凡平面丛 $\gamma^1_{\mathbb{R}} \oplus \gamma^1_{\mathbb{R}} \cong \underline{{\mathbb{R}}}^2$。在环面 $T^2$ 上切丛 $TT^2 \cong \underline{{\mathbb{R}}}^2$ 平凡，而在二维球面 $S^2$ 上，毛球定理迫使 $TS^2$ 非平凡，却在添入一条平凡法线丛后立即变平：$TS^2 \oplus \underline{{\mathbb{R}}} \cong \underline{{\mathbb{R}}}^3$。一般射影空间 ${\mathbb{RP}}^n, {\mathbb{CP}}^n$ 上的重言线丛进一步暗示：所有扭转归根结底都来自拉回一个“万有丛”。本章将这一直觉系统化为向量丛、主 $G$-丛与分类空间 $BG$ 的严密理论，为第 15–16 章的规范场联络与示性类奠定全部架构。

## 14.1 纤维丛、向量丛、过渡函数与拉回丛

### 14.1.1 局部平凡纤维丛、向量丛与 1-上循环重构

> [!NOTE] 定义 14.1（纤维丛与向量丛）
> 设 $F$ 为拓扑空间（或光滑流形），群 $G$ 有效连续（或光滑）左作用于 $F$（记 $\rho: G \to \operatorname{Aut}(F)$）。一个以 $B$ 为**底空间**、$E$ 为**全空间**、$F$ 为**典型纤维**、$G$ 为**结构群**的**纤维丛** $(E,\pi,B,F)$ 是满连续（或光滑）映射 $\pi: E \to B$，满足**局部平凡性**：存在 $B$ 的开覆盖 $\{U_\alpha\}_{\alpha\in I}$ 及一族同胚（或微分同胚）$\varphi_\alpha: \pi^{-1}(U_\alpha) \xrightarrow{\sim} U_\alpha \times F$（称为**局部平凡化**），使 $\mathrm{pr}_1 \circ \varphi_\alpha = \pi$，且在非空交集 $U_{\alpha\beta} \coloneqq U_\alpha \cap U_\beta$ 上转换映射形如
>
> $$
> (\varphi_\alpha \circ \varphi_\beta^{-1})(x, v) = \bigl(x,\, \rho(g_{\alpha\beta}(x))\, v\bigr),
> $$
>
> 其中 $g_{\alpha\beta}: U_{\alpha\beta} \to G$ 连续（或光滑），称为**过渡函数**。
>
> 当 $F = \mathbb{K}^r$（$\mathbb{K} = {\mathbb{R}}$ 或 ${\mathbb{C}}$）、$G = \mathrm{GL}_r(\mathbb{K})$ 为自然线性作用且每条纤维 $E_x \coloneqq \pi^{-1}(x)$ 赋予与 $\varphi_\alpha$ 兼容的 $\mathbb{K}$-向量空间结构时，称 $\pi: E \to B$ 为秩 $r$ 实/复**向量丛**。底空间 $B$ 上两向量丛间的**丛态射**为覆盖 $\mathrm{id}_B$ 且在每条纤维上为线性映射的连续（光滑）映射；若纤维上均为线性同构，则由局部矩阵逆（Cramer 法则）的连续性自动知其为**丛同构**。记 $B$ 上秩 $r$ 实/复向量丛同构类集合为 $\operatorname{Vect}^r_{\mathbb{K}}(B)$，记秩 $r$ 平凡丛 $B \times \mathbb{K}^r$ 为 $\underline{\mathbb{K}}^r$。

局部平凡化 $\varphi_\alpha$ 所诱导的过渡函数族 $\{g_{\alpha\beta}: U_{\alpha\beta} \to G\}$（因 $G$ 作用有效）自动满足三条**1-上循环条件**：

$$
g_{\alpha\alpha} = e, \qquad g_{\alpha\beta} g_{\beta\alpha} = e, \qquad
  g_{\alpha\beta} g_{\beta\gamma} = g_{\alpha\gamma} \quad (\text{于 } U_{\alpha\beta\gamma}). \tag{14.1}
$$

若在同一开覆盖上更换局部平凡化 $\varphi'_\alpha = (x, h_\alpha(x)\cdot -)\circ\varphi_\alpha$（$h_\alpha: U_\alpha \to G$），过渡函数按共轭规则变换为

$$
g'_{\alpha\beta}(x) = h_\alpha(x)\, g_{\alpha\beta}(x)\, h_\beta(x)^{-1}. \tag{14.2}
$$

> [!IMPORTANT] 定理 14.2（1-上循环重构与 Čech 分类定理）
> 设 $\mathcal{U} = \{U_\alpha\}_{\alpha\in I}$ 为 $B$ 的开覆盖，$\{g_{\alpha\beta}: U_{\alpha\beta} \to \mathrm{GL}_r(\mathbb{K})\}$ 满足 1-上循环条件 (14.1)。则商空间
>
> $$
> E = \Bigl(\bigsqcup_{\alpha\in I} U_\alpha \times \mathbb{K}^r\Bigr)\Big/\!\sim, \quad
>   (x, v)_\beta \sim \bigl(x,\, g_{\alpha\beta}(x) v\bigr)_\alpha \;\; (x\in U_{\alpha\beta})
> $$
>
> 配备投影 $\pi([x,v]_\alpha) = x$ 构成 $B$ 上的秩 $r$ 向量丛，且其过渡函数恰为 $\{g_{\alpha\beta}\}$。此外，两个上循环定义同构向量丛当且仅当在某公共加细开覆盖 $\mathcal{W}$ 上满足上边缘关系 (14.2)，从而诱导自然双射（带基点集合，基点为平凡丛）：
>
> $$
> \operatorname{Vect}^r_{\mathbb{K}}(B) \xrightarrow{\;\sim\;} \check{H}^1\bigl(B;\, \mathrm{GL}_r(\mathbb{K})\bigr)
>   \coloneqq \varinjlim_{\mathcal{U}} \check{H}^1\bigl(\mathcal{U};\, \mathrm{GL}_r(\mathbb{K})\bigr).
> $$

**证明.** 上循环条件 (14.1) 的三条恰好对应关系 $\sim$ 的自反性、对称性与传递性，故 $\sim$ 为等价关系且 $\pi: E \to B$ 良定义。对每个 $\alpha$，自然商映射限制为 $\psi_\alpha: U_\alpha\times\mathbb{K}^r \to \pi^{-1}(U_\alpha)$。由于 $(x,v)_\alpha \sim (x,w)_\alpha \iff w = g_{\alpha\alpha}(x)v = v$，$\psi_\alpha$ 单射；对任意 $y \in \pi^{-1}(U_\alpha)$，若 $y = [x,u]_\beta$ 则 $x \in U_{\alpha\beta}$ 且 $y = [x, g_{\alpha\beta}(x)u]_\alpha$，故 $\psi_\alpha$ 满射。对任意开集 $V \subset U_\alpha \times \mathbb{K}^r$，其饱和原像在 $U_\beta \times \mathbb{K}^r$ 中的交集为 $\{(x,u) \in U_{\alpha\beta}\times\mathbb{K}^r \mid (x, g_{\alpha\beta}(x)u) \in V\}$，由 $g_{\alpha\beta}$ 连续知其开，故 $\psi_\alpha$ 为开映射从而同胚；令 $\varphi_\alpha = \psi_\alpha^{-1}$ 即得局部平凡化，且 $(\varphi_\alpha\circ\varphi_\beta^{-1})(x,u) = (x, g_{\alpha\beta}(x)u)$，在各纤维上线性同构。（若 $B$ 为 Hausdorff 空间，对不同点 $e_1, e_2 \in E$：若 $\pi(e_1)\neq\pi(e_2)$ 用底空间开邻域拉回分离，若同属一纤维 $\pi^{-1}(x)\subset \pi^{-1}(U_\alpha)$ 则由 $U_\alpha\times\mathbb{K}^r$ 的 Hausdorff 性分离。）

最后检验分类双射：任意两个向量丛 $E, E'$ 的平凡化覆盖有公共加细 $\mathcal{W} = \{U_\alpha \cap V_\beta\}$。若 $F: E \xrightarrow{\sim} E'$ 为丛同构，在每片 $W_i \in \mathcal{W}$ 上记 $h_i(x) = (\varphi'_i \circ F \circ \varphi_i^{-1})|_{\{x\}\times\mathbb{K}^r} \in \mathrm{GL}_r(\mathbb{K})$，则在 $W_i \cap W_j$ 上立即有

$$
g'_{ij} = \varphi'_i \circ (\varphi'_j)^{-1} = (\varphi'_i F \varphi_i^{-1})(\varphi_i \varphi_j^{-1})(\varphi_j F^{-1} (\varphi'_j)^{-1}) = h_i g_{ij} h_j^{-1}.
$$

反之，若 (14.2) 成立，则局部定义 $F_i(x,v)_i = (x, h_i(x)v)_i$ 满足 $F_i(x, g_{ij}(x)u)_i = (x, h_i g_{ij} u)_i = (x, g'_{ij} h_j u)_i \sim F_j(x, u)_j$，故良好胶合为全局丛同构。 $\blacksquare$

### 14.1.2 函子运算、拉回丛与经典标本

凡是对有限维向量空间有函子性（且对线性同构光滑/连续依赖）的线性代数构造，均可通过对过渡函数同步施行相应操作而提升到向量丛上。给定同底向量丛 $E, E'$（在同一公共平凡化覆盖上的过渡矩阵记为 $g_{\alpha\beta}, g'_{\alpha\beta}$）：

- **直和** $E \oplus E'$：纤维 $(E\oplus E')_x = E_x \oplus E'_x$，过渡矩阵 $g_{\alpha\beta} \oplus g'_{\alpha\beta}$；
- **张量积** $E \otimes E'$：纤维 $E_x \otimes E'_x$，过渡矩阵 $g_{\alpha\beta} \otimes g'_{\alpha\beta}$；
- **对偶丛** $E^*$：纤维 $(E_x)^*$，过渡矩阵 $(g_{\alpha\beta}^\top)^{-1}$；
- **外幂** $\Lambda^k E$ 与 **同态丛** $\operatorname{Hom}(E, E') \cong E^* \otimes E'$：过渡矩阵分别为 $\Lambda^k g_{\alpha\beta}$ 与 $A \mapsto g'_{\alpha\beta} A g_{\alpha\beta}^{-1}$；
- 对复向量丛，另有**共轭丛** $\overline{E}$（保持底层拓扑，标量乘法改为 $\lambda \cdot_{\overline{E}} v = \bar\lambda v$），过渡矩阵为 $\overline{g_{\alpha\beta}}$。

特别地，对于秩 $1$ 线丛，$1\times 1$ 矩阵乘法交换，张量积使 $\operatorname{Vect}^1_{\mathbb{K}}(B)$ 成为阿贝尔群（单位元为 $\underline{\mathbb{K}}$，逆元为 $L^*$，过渡函数 $g_{\alpha\beta}^{-1}$）。

> [!NOTE] 定义 14.3（拉回丛）
> 设 $\pi: E \to B$ 为向量丛，$f: A \to B$ 为连续（或光滑）映射。定义**拉回丛** $f^*E \to A$ 为纤维积
>
> $$
> f^*E = \{(a, e) \in A \times E \mid f(a) = \pi(e)\}, \qquad \pi'(a,e) = a,
> $$
>
> 附带投影 $\tilde f(a, e) = e$，使左方图表交换并在每条纤维 $(f^*E)_a = \{a\}\times E_{f(a)} \xrightarrow{\sim} E_{f(a)}$ 上为线性同构：
>
> ![矢量示意图](./figures/tikz-da32126dd0.svg)
>
> 若 $\{g_{\alpha\beta}\}$ 为 $E$ 在覆盖 $\{U_\alpha\}$ 上的过渡函数，则 $\{g_{\alpha\beta}\circ f\}$ 恰为 $f^*E$ 在覆盖 $\{f^{-1}(U_\alpha)\}$ 上的过渡函数。

从卷一第 16 章的范畴视角看，向量丛构成基空间范畴上的 Grothendieck 纤维化，而拉回 $f^*E$ 恰由笛卡尔态射泛性质唯一刻画：凡存在覆盖 $f$ 且逐纤维同构的丛映射 $E' \to E$，必通过 $e' \mapsto (\pi'(e'), \tilde f'(e'))$ 诱导丛同构 $E' \xrightarrow{\sim} f^*E$。由此直接验证 $(f\circ g)^*E \cong g^*f^*E$、$f^*(E_1\oplus E_2) \cong f^*E_1 \oplus f^*E_2$ 与 $f^*(E_1\otimes E_2) \cong f^*E_1 \otimes f^*E_2$。

#### 例 14.4（经典标本与贴合构造）

1. **重言线丛与 Möbius 丛**：在 ${\mathbb{RP}}^n$（或 ${\mathbb{CP}}^n$）上，**重言线丛** $\gamma^1_{\mathbb{K}}$ 的全空间为 $\{(\ell, v) \in {\mathbb{P}}^n(\mathbb{K})\times \mathbb{K}^{n+1} \mid v \in \ell\}$。当 $n=1, \mathbb{K}={\mathbb{R}}$ 时，${\mathbb{RP}}^1 \cong S^1$ 且 $\gamma^1_{\mathbb{R}}$ 即 Möbius 线丛（将 $[0,\pi]\times{\mathbb{R}}$ 两端按 $(0,t)\sim(\pi,-t)$ 粘合）。其正交补 $(\gamma^1_{\mathbb{R}})^\perp$ 满足 $\gamma^1_{\mathbb{R}} \oplus (\gamma^1_{\mathbb{R}})^\perp \cong \underline{{\mathbb{R}}}^{n+1}$；在 ${\mathbb{RP}}^1$ 上平面 $90^\circ$ 旋转给出 $(\gamma^1_{\mathbb{R}})^\perp \cong \gamma^1_{\mathbb{R}}$，故 $\gamma^1_{\mathbb{R}} \oplus \gamma^1_{\mathbb{R}} \cong \underline{{\mathbb{R}}}^2$。
2. **球面切丛的稳定平凡性**：将单位球面 $S^n \subset {\mathbb{R}}^{n+1}$ 的切丛 $TS^n = \{(x,v) \mid x\perp v\}$ 与法线丛 $NS^n = \{(x,tx)\} \cong \underline{{\mathbb{R}}}$ 做直和，映射 $(x,v,tx)\mapsto (x,v+tx)$ 给出 $TS^n \oplus \underline{{\mathbb{R}}} \cong \underline{{\mathbb{R}}}^{n+1}$。虽仅 $S^1, S^3, S^7$ 具有平凡切丛，但所有球面切丛皆**稳定平凡**。
3. **球面上的贴合构造**：将 $S^k = D^k_+ \cup_{S^{k-1}} D^k_-$ 分成南北半球，任给映射 $f: S^{k-1} \to \mathrm{GL}_n(\mathbb{K})$（称为**贴合函数**），在 $(D^k_+\times\mathbb{K}^n) \sqcup (D^k_-\times\mathbb{K}^n)$ 中按 $(x,v)_- \sim (x, f(x)v)_+$ 粘合即得向量丛 $E_f \to S^k$。例如，$TS^2$ 的赤道贴合函数为旋转矩阵 $R(2\theta) \in \mathrm{SO}(2)$（绕数 $2$），而 ${\mathbb{CP}}^1 \cong S^2$ 上重言复线丛 $\gamma^1_{\mathbb{C}} = {\mathcal{O}}(-1)$ 的贴合函数为 $z \mapsto z^{-1} \in \mathrm{GL}_1({\mathbb{C}})$（绕数 $-1$；其对偶超平面丛 ${\mathcal{O}}(1)$ 对应 $z \mapsto z$，绕数 $1$）。

### 14.1.3 纤维度规与短正合列分裂

> [!IMPORTANT] 定理 14.5（纤维度规存在性与短正合列分裂）
> 设底空间 $B$ 为仿紧 Hausdorff 空间（特别地，任意光滑流形或紧 Hausdorff 空间）。
>
> 1. $B$ 上任意实（resp.\ 复）向量丛 $E$ 均容许连续（光滑）黎曼（resp.\ Hermite）纤维度规 $\langle\cdot,\cdot\rangle$。
> 2. 若 $E_0 \subset E$ 为子向量丛，则存在正交补子丛 $E_0^\perp \subset E$ 使 $E \cong E_0 \oplus E_0^\perp$；等价地，任意向量丛短正合列 $0 \to E' \to E \to E'' \to 0$ 必分裂：$E \cong E' \oplus E''$。
> 3. 若 $B$ 紧致，则对任意向量丛 $E \to B$ 存在有限维补丛 $E'$ 与整数 $N$ 使 $E \oplus E' \cong \underline{\mathbb{K}}^N$。

**证明.** (1) 取平凡化开覆盖 $\{U_\alpha\}$ 与局部平凡化 $\varphi_\alpha: \pi^{-1}(U_\alpha) \xrightarrow{\sim} U_\alpha \times \mathbb{K}^r$，将 $\mathbb{K}^r$ 上的标准欧氏/Hermite 内积拉回至 $\pi^{-1}(U_\alpha)$ 记为 $\langle\cdot,\cdot\rangle_\alpha$。由 $B$ 仿紧，存在从属于 $\{U_\alpha\}$ 的单位分解 $\{\rho_\beta\}$（$\operatorname{supp}\rho_\beta \subset U_{\alpha(\beta)}$，局部有限且 $\sum_\beta \rho_\beta \equiv 1$）。定义

$$
\langle v, w \rangle_x = \sum_\beta \rho_\beta(x)\,\langle v, w \rangle_{\alpha(\beta), x}.
$$

因正定对称（Hermite）双线性型的非负非零线性组合仍正定，上式给出全局连续（光滑）纤维度规。

(2) 赋予 $E$ 纤维度规后，令 $E_0^\perp = \{v \in E \mid \forall u\in (E_0)_{\pi(v)},\; \langle u,v\rangle = 0\}$。只需验证 $E_0^\perp$ 的局部平凡性：在每点 $b_0$ 附近平凡化 $E|_U \cong U\times\mathbb{K}^r$，取 $E_0$ 的局部标架 $s_1,\dots,s_m$ 并用常向量 $s_{m+1},\dots,s_r$ 扩充为 $b_0$ 处纤维的基。由行列式连续性，缩小邻域 $U$ 使 $s_1,\dots,s_r$ 在 $U$ 上处处线性无关。逐纤维施行 Gram–Schmidt 正交化得到连续（光滑）正交标架 $s'_1,\dots,s'_r$，其中前 $m$ 个张成 $E_0|_U$，后 $r-m$ 个张成 $E_0^\perp|_U$，从而给出 $E_0^\perp$ 的局部平凡化；且 $(u,v) \mapsto u+v$ 逐纤维同构，故 $E_0 \oplus E_0^\perp \cong E$。对短正合列 $0\to E'\xrightarrow{i} E\xrightarrow{q} E''\to 0$，取 $E_0 = i(E')$，则 $q|_{E_0^\perp}: E_0^\perp \xrightarrow{\sim} E''$ 逐纤维同构，故 $E \cong E' \oplus E''$。

(3) $B$ 紧致时，存在有限平凡化覆盖 $\{U_j\}_{j=1}^m$ 及从属单位分解 $\{\rho_j\}_{j=1}^m$。定义 $\Phi: E \to \mathbb{K}^{mr}$ 为

$$
\Phi(v) = \bigl(\rho_1(\pi(v))\,\mathrm{pr}_2(\varphi_1(v)),\, \dots,\, \rho_m(\pi(v))\,\mathrm{pr}_2(\varphi_m(v))\bigr).
$$

在每点 $x \in B$ 必有某 $\rho_j(x) > 0$，故 $\Phi|_{E_x}$ 为线性单射。于是 $v \mapsto (\pi(v), \Phi(v))$ 将 $E$ 嵌入为平凡丛 $B \times \mathbb{K}^{mr}$ 的子向量丛（局部由第 $j$ 分量投影提供平凡化），由 (2) 取其正交补 $E'$ 即得 $E \oplus E' \cong \underline{\mathbb{K}}^{mr}$。 $\blacksquare$

## 14.2 主 $G$-丛、伴随丛构造与结构群约化

### 14.2.1 主 $G$-丛、标架丛与伴随丛

把纤维丛的纤维取作结构群 $G$ 本身（并忘掉群的单位元基点，只保留右乘对称性），便得到规范场论的核心对象。

> [!NOTE] 定义 14.6（主 $G$-丛）
> 设 $G$ 为拓扑群（或李群）。底空间 $B$ 上的**主 $G$-丛**是指连续（光滑）满射 $\pi: P \to B$ 配备连续（光滑）右 $G$-作用 $P \times G \to P$（记 $(p,g)\mapsto p\cdot g$），满足：
>
> 1. 右作用保纤维（$\pi(p\cdot g) = \pi(p)$）且在每条纤维上**自由且传递**（故 $B \cong P/G$）；
> 2. 存在开覆盖 $\{U_\alpha\}$ 及 $G$-等变局部平凡化 $\varphi_\alpha: \pi^{-1}(U_\alpha) \xrightarrow{\sim} U_\alpha \times G$，即 $\varphi_\alpha(p\cdot g) = (\pi(p),\, \mathrm{pr}_2(\varphi_\alpha(p))\,g)$。

对主 $G$-丛，局部平凡化与局部截面完全等价：给定局部截面 $s_\alpha: U_\alpha \to P$，映射 $(x, g) \mapsto s_\alpha(x)\cdot g$ 的逆恰为 $G$-等变局部平凡化；反之，取 $s_\alpha(x) = \varphi_\alpha^{-1}(x, e)$ 即得局部截面。由此立得一个关键判据：**主 $G$-丛平凡当且仅当它存在全局截面**（与向量丛恒有零截面不同）。在交集 $U_{\alpha\beta}$ 上，由 $G$-等变性知 $\varphi_\alpha(\varphi_\beta^{-1}(x, g)) = (x, g_{\alpha\beta}(x) g)$（左乘过渡函数 $g_{\alpha\beta}: U_{\alpha\beta} \to G$，满足 $s_\beta(x) = s_\alpha(x)\cdot g_{\alpha\beta}(x)$）。与定理 14.2 完全相同，主 $G$-丛同构类由第一 Čech 上同调集分类：$\operatorname{Prin}_G(B) \cong \check{H}^1(B; G)$。

向量丛与主丛通过两项互逆的典范构造紧密相连：

- **标架丛**：对秩 $r$ 向量丛 $E \to B$，令 $\mathrm{Fr}(E)_x = \operatorname{Iso}(\mathbb{K}^r, E_x)$ 为 $E_x$ 的全部有序基构成的集合，配备右 $\mathrm{GL}_r(\mathbb{K})$-作用 $(b \cdot g)(v) = b(gv)$，即得主 $\mathrm{GL}_r(\mathbb{K})$-丛 $\mathrm{Fr}(E) \to B$（过渡函数与 $E$ 相同）。例如，单位球面 $S^n$ 的标准正交标架丛恰为主 $\mathrm{O}(n)$-丛 $\mathrm{O}(n+1) \to S^n$（取矩阵末列为球面点），定向正交标架丛为 $\mathrm{SO}(n+1) \to S^n$。
- **伴随丛**：给定主 $G$-丛 $\pi: P \to B$ 及 $G$ 在空间 $F$ 上的左作用 $\rho: G \to \operatorname{Aut}(F)$，在 $P \times F$ 上作自由右 $G$-作用 $(p, f)\cdot g = (p\cdot g,\, \rho(g^{-1})f)$，定义商空间
  
$$
P \times_G F \coloneqq (P \times F) / G, \qquad \pi_F([p, f]) = \pi(p),
$$

  称为**伴随纤维丛**（当 $F$ 为线性表示空间时称为伴随向量丛）。

> [!IMPORTANT] 命题 14.7（向量丛-主丛等价性与等变映射双射）
> 1. 构造 $E \mapsto \mathrm{Fr}(E)$ 与 $P \mapsto P \times_{\mathrm{GL}_r(\mathbb{K})} \mathbb{K}^r$ 在 $\operatorname{Vect}^r_{\mathbb{K}}(B)$ 与 $\operatorname{Prin}_{\mathrm{GL}_r(\mathbb{K})}(B)$ 之间互为逆对应。
> 2. 设 $P \to B$ 为主 $G$-丛，$F$ 为左 $G$-空间，记 $G$-等变映射空间为
>
> $$
> C_G(P, F) = \bigl\{\tilde s\in C(P,F) \mid \tilde s(p\cdot g) = \rho(g^{-1})\,\tilde s(p)\bigr\}.
> $$
>
>   则存在典范双射 $\Psi: C_G(P, F) \xrightarrow{\sim} \Gamma(P\times_G F)$，由 $\Psi(\tilde s)(\pi(p)) = [p, \tilde s(p)]$ 给出。

**证明.** (1) 设 $E$ 在覆盖 $\{U_\alpha\}$ 上的过渡函数为 $\{g_{\alpha\beta}\}$，则 $\mathrm{Fr}(E)$ 具有同一过渡函数族；在 $P\times_G F$ 中，局部平凡化 $[s_\alpha(x)\cdot g, f] = [s_\alpha(x), \rho(g)f] \mapsto (x, \rho(g)f)$ 的转换公式为 $(x,f)_\beta = [s_\beta(x), f] = [s_\alpha(x)g_{\alpha\beta}(x), f] = [s_\alpha(x), \rho(g_{\alpha\beta}(x))f] = (x, \rho(g_{\alpha\beta}(x))f)_\alpha$，过渡函数仍为 $\{g_{\alpha\beta}\}$。具体而言，$\mathrm{Fr}(E)\times_{\mathrm{GL}_r}\mathbb{K}^r \xrightarrow{\sim} E$ 由 $[b, v] \mapsto b(v)$ 给出，而 $P \xrightarrow{\sim} \mathrm{Fr}(P\times_{\mathrm{GL}_r}\mathbb{K}^r)$ 将 $p$ 映至标架 $v \mapsto [p, v]$，两者皆良定义且逐纤维同构。

(2) 给定 $\tilde s \in C_G(P, F)$，若 $p' = p\cdot g$ 为同纤维另一点，则

$$
[p', \tilde s(p')] = [p\cdot g,\, \rho(g^{-1})\tilde s(p)] = [p, \tilde s(p)],
$$

故 $s(\pi(p)) \coloneqq [p, \tilde s(p)]$ 良定义且在局部截面下连续（光滑），构成 $P\times_G F$ 的截面。反之，任给截面 $s \in \Gamma(P\times_G F)$ 与 $p \in P$，因 $G$ 在纤维 $P_{\pi(p)}$ 上自由传递，$s(\pi(p))$ 可唯一写成 $[p, \tilde s(p)]$ 的形式；由 $[p\cdot g, \tilde s(p\cdot g)] = [p, \tilde s(p)] = [p\cdot g, \rho(g^{-1})\tilde s(p)]$ 得 $\tilde s(p\cdot g) = \rho(g^{-1})\tilde s(p)$，且在局部平凡化下 $\tilde s(s_\alpha(x)\cdot g) = \rho(g^{-1})f_\alpha(x)$ 光滑。显然两映射互逆。 $\blacksquare$

这一双射在下一章（第 15 章）至关重要：伴随向量丛上的截面（物质场）和伴随丛值微分形式（曲率场强）都可以等价地拉回为主丛 $P$ 上的水平 $G$-等变函数或微分形式进行无坐标微积分。

### 14.2.2 结构群约化与几何结构字典

> [!NOTE] 定义 14.8（结构群约化）
> 设 $H \le G$ 为闭李子群。主 $G$-丛 $\pi: P \to B$ 称为**可约化至结构群 $H$**，若存在主 $H$-丛 $Q \to B$ 与 $H$-等变嵌入 $\iota: Q \hookrightarrow P$ 覆盖 $\mathrm{id}_B$（等价地，$P$ 存在某平凡化覆盖使所有过渡函数 $g_{\alpha\beta}$ 取值于 $H$）。

> [!IMPORTANT] 定理 14.9（结构群约化的截面判据）
> 设 $H \le G$ 为闭李子群。主 $G$-丛 $\pi: P \to B$ 的结构群可约化至 $H$，当且仅当伴随商丛 $P \times_G (G/H) \to B$（其中 $G$ 左乘作用于齐性空间 $G/H$）存在全局截面 $\sigma \in \Gamma(P\times_G(G/H))$。

**证明.** （必要性）若 $\iota: Q \hookrightarrow P$ 为主 $H$-子丛，在每点 $x \in B$ 任取 $q \in Q_x$ 并定义 $\sigma(x) = [q, eH] \in P\times_G(G/H)$。若换取 $q\cdot h \in Q_x$（$h \in H$），则 $[q\cdot h, eH] = [q, h\cdot eH] = [q, eH]$，故 $\sigma$ 良定义且在 $Q$ 的局部截面上显然光滑。

（充分性）设 $\sigma \in \Gamma(P\times_G(G/H))$ 为全局截面。由命题 14.7(2)，$\sigma$ 对应唯一的光滑 $G$-等变映射 $\tilde\sigma: P \to G/H$，满足 $\tilde\sigma(p\cdot g) = g^{-1}\tilde\sigma(p)$。定义子集

$$
Q \coloneqq \tilde\sigma^{-1}(eH) = \{p \in P \mid \tilde\sigma(p) = eH\} \subset P.
$$

首先，$Q$ 保持右 $H$-作用：对 $p\in Q, h\in H$，$\tilde\sigma(p\cdot h) = h^{-1}(eH) = eH$。其次，对任意 $x\in B$，任取 $p \in P_x$ 设 $\tilde\sigma(p) = gH$，则 $p\cdot g \in P_x$ 满足 $\tilde\sigma(p\cdot g) = g^{-1}(gH) = eH$，故 $Q_x$ 非空；若 $p_1, p_2 \in Q_x$ 满足 $p_2 = p_1\cdot g$，则 $eH = \tilde\sigma(p_2) = g^{-1}(eH)$ 迫使 $g \in H$，从而 $H$ 在 $Q_x$ 上自由传递。最后验证局部平凡性：由于 $G \to G/H$ 为局部平凡主 $H$-丛，对任意 $x_0\in B$ 取 $P$ 的局部截面 $s: U \to P$；缩小邻域 $U$ 使复合 $\tilde\sigma\circ s: U \to G/H$ 落在 $G \to G/H$ 的局部截面 $c: W \to G$（$c(w)\in w$）的定义域内。令 $\hat s(x) \coloneqq s(x)\cdot c(\tilde\sigma(s(x))) \in P_x$，则

$$
\tilde\sigma(\hat s(x)) = c(\tilde\sigma(s(x)))^{-1}\,\tilde\sigma(s(x)) = eH,
$$

故 $\hat s: U \to Q$ 为 $Q$ 的局部光滑截面，赋予 $Q$ 主 $H$-子丛结构，过渡函数自动落入 $H$。 $\blacksquare$

借助定理 14.9，光滑流形 $M$ 上几乎一切经典几何结构都统一化归为切标架丛 $\mathrm{Fr}(TM)$ 的结构群约化（或覆盖提升），汇总如表 14.1。特别地，对正交标架丛 $\mathrm{O}(M) \to M$，正交矩阵行列式 $\det g_{\alpha\beta} \in \{\pm 1\} = {\mathbb{Z}}/2$ 定义了上同调类 $w_1(M) \in \check{H}^1(M;{\mathbb{Z}}/2)$（第一 Stiefel–Whitney 类），其为零当且仅当结构群可约化至 $\mathrm{SO}(n)$（定向）。更进一步，欲沿双重覆盖 $\mathrm{Spin}(n) \to \mathrm{SO}(n)$ 提升 $\mathrm{SO}(n)$-上循环 $\{g_{\alpha\beta}\}$ 至 $\tilde g_{\alpha\beta} \in \mathrm{Spin}(n)$，可先在好覆盖上逐片选取满足 $\tilde g_{\beta\alpha}=\tilde g_{\alpha\beta}^{-1}$ 的提升。三重点偏差 $f_{\alpha\beta\gamma} = \tilde g_{\alpha\beta}\tilde g_{\beta\gamma}\tilde g_{\gamma\alpha} \in \ker(\mathrm{Spin}(n)\to\mathrm{SO}(n)) \cong {\mathbb{Z}}/2$ 定义了第二 Stiefel–Whitney 类 $w_2(M) \in \check{H}^2(M;{\mathbb{Z}}/2)$——它恰是第 16 章旋量结构的全部拓扑障碍。

**表 14.1：切标架丛结构群约化与经典几何结构字典**

| 结构群约化 $G \rightsquigarrow H$ | 商纤维 $G/H$ | 对应几何结构与存在障碍 |
| --- | --- | --- |
| $\mathrm{GL}_n({\mathbb{R}}) \rightsquigarrow \mathrm{O}(n)$ | $\operatorname{Sym}^+_n({\mathbb{R}})$（可缩） | 黎曼度规；纤维可缩故恒存在 |
| $\mathrm{O}(n) \rightsquigarrow \mathrm{SO}(n)$ | ${\mathbb{Z}}/2$ | 定向；障碍 $w_1(M) \in H^1(M;{\mathbb{Z}}/2)$ |
| $\mathrm{O}(2m) \rightsquigarrow \mathrm{U}(m)$ | $\mathrm{O}(2m)/\mathrm{U}(m)$ | 兼容殆复结构 $J^2 = -\mathrm{id}$ |
| $\mathrm{GL}_{2m}({\mathbb{R}}) \rightsquigarrow \mathrm{Sp}_{2m}({\mathbb{R}})$ | $\mathrm{GL}/\mathrm{Sp}$ | 殆辛非退化 $2$-形式 $\omega$ |
| $\mathrm{SO}(n) \leftarrow \mathrm{Spin}(n)$（提升） | $\ker = {\mathbb{Z}}/2$ | Spin 结构；障碍 $w_2(M) \in H^2(M;{\mathbb{Z}}/2)$ |

## 14.3 万有丛 $EG \to BG$ 与同伦分类定理

### 14.3.1 拉回丛的同伦不变性

分类空间理论的基石是拉回丛仅依赖于映射的同伦类。

> [!IMPORTANT] 定理 14.10（拉回丛的同伦不变性）
> 设 $X$ 为仿紧 Hausdorff 空间，$\pi: E \to B$ 为向量丛（或主 $G$-丛）。若 $f_0, f_1: X \to B$ 同伦，则拉回丛同构：$f_0^*E \cong f_1^*E$。特别地，任意可缩仿紧空间上的向量丛与主 $G$-丛均平凡。

**证明.** 设 $F: X \times I \to B$（$I = [0,1]$）为 $f_0$ 到 $f_1$ 的同伦。由于 $(F^*E)|_{X\times\{t\}} \cong f_t^*E$（$t=0,1$），只需证明对任意 $X\times I$ 上的向量丛（主 $G$-丛论证逐字相同）$p: \widetilde E \to X \times I$，均有 $\widetilde E|_{X\times\{0\}} \cong \widetilde E|_{X\times\{1\}}$。分三步证明：

**步骤 1（区间拼接引理）**：若 $\widetilde E$ 限制在 $X\times[a,c]$ 与 $X\times[c,b]$ 上均平凡（设平凡化为 $h_1, h_2$），则 $\widetilde E$ 在 $X\times[a,b]$ 上平凡。事实上，在截面 $X\times\{c\}$ 上 $h_1\circ h_2^{-1}(x,c,v) = (x,c, \tau(x)v)$（$\tau: X\to\mathrm{GL}_r$）。用新平凡化 $\tilde h_2(e) \coloneqq (x, t, \tau(x)\,\mathrm{pr}_3(h_2(e)))$ 替换 $h_2$，则 $h_1$ 与 $\tilde h_2$ 在 $X\times\{c\}$ 上完全重合，遂胶合为 $X\times[a,b]$ 上的全局平凡化。

**步骤 2（柱状平凡化覆盖）**：对每点 $x\in X$，利用 $I = [0,1]$ 的紧性，存在有限剖分 $0 = t_0 < t_1 < \dots < t_k = 1$ 及 $x$ 的开邻域 $U_{x,1},\dots,U_{x,k}$ 使 $\widetilde E$ 在每个 $U_{x,j}\times[t_{j-1}, t_j]$ 上平凡。令 $U_x = \bigcap_{j=1}^k U_{x,j}$，反复应用步骤 1 即知 $\widetilde E$ 在整个柱面 $U_x \times I$ 上平凡。这样便得到 $X$ 的开覆盖 $\{U_\alpha\}$ 使 $\widetilde E|_{U_\alpha\times I}$ 均平凡。

**步骤 3（单位分解逐片推移）**：由 $X$ 仿紧（经由标准仿紧性引理：任何开覆盖可加细为可数开覆盖 $\{V_i\}_{i\ge 1}$，其中每个 $V_i = \bigsqcup_\lambda V_{i,\lambda}$ 为若干互不相交开集之并且每个 $V_{i,\lambda}$ 含于某 $U_\alpha$，故 $\widetilde E$ 在每个 $V_i \times I$ 上仍平凡。当 $X$ 紧致时直接取有限子覆盖 $\{V_1,\dots,V_m\}$ 即可），取从属于 $\{V_i\}$ 的局部有限单位分解 $\{\phi_i\}_{i\ge 1}$。对每个 $i \ge 0$ 记部分和 $\psi_i = \sum_{j=1}^i \phi_j$（约定 $\psi_0 \equiv 0$），记其图像为 $X_i = \{(x,\psi_i(x))\} \subset X\times I$，记限制丛 $E_i = \widetilde E|_{X_i}$。在 $V_i\times I$ 上取平凡化 $\theta_i: \widetilde E|_{V_i\times I} \xrightarrow{\sim} V_i \times I \times \mathbb{K}^r$，定义逐纤维同构 $h_i: E_i \to E_{i-1}$：在 $V_i$ 外令 $h_i$ 为恒等（该处 $\phi_i = 0$ 故 $\psi_i = \psi_{i-1}$），在 $V_i$ 上令

$$
h_i\bigl(\theta_i^{-1}(x, \psi_i(x), v)\bigr) = \theta_i^{-1}(x, \psi_{i-1}(x), v).
$$

在 $\operatorname{supp}\phi_i$ 之外两定义重合，故 $h_i$ 整体连续且逐纤维同构。由于 $\{\phi_i\}$ 局部有限，对任意 $x\in X$ 存在邻域 $W$ 仅与有限多个 $\operatorname{supp}\phi_i$ 相交，于是无穷复合

$$
h = h_1 \circ h_2 \circ h_3 \circ \cdots : \widetilde E|_{X\times\{1\}} \xrightarrow{\;\sim\;} \widetilde E|_{X\times\{0\}}
$$

在每点邻域内仅为有限步复合，从而构成良定义的全局丛同构。若 $X$ 可缩，则 $\mathrm{id}_X \simeq c_{x_0}$（常值映射），故 $E \cong \mathrm{id}_X^* E \cong c_{x_0}^* E \cong X \times E_{x_0}$ 平凡。 $\blacksquare$

### 14.3.2 Grassmannian、Stiefel 空间与可缩性

> [!NOTE] 定义 14.11（Grassmannian 与 Stiefel 空间）
> 设 $1 \le k \le N$。定义**实 Grassmannian** $\operatorname{Gr}_k({\mathbb{R}}^N)$ 为 ${\mathbb{R}}^N$ 中全部 $k$ 维线性子空间构成的光滑紧流形（维数 $k(N-k)$），定义**实 Stiefel 空间** $V_k({\mathbb{R}}^N)$ 为 ${\mathbb{R}}^N$ 中全部标准正交 $k$-标架 $(v_1,\dots,v_k)$ 构成的紧流形。投影 $\pi_N: V_k({\mathbb{R}}^N) \to \operatorname{Gr}_k({\mathbb{R}}^N)$ 将标架映至其张成的子空间，构成主 $\mathrm{O}(k)$-丛，其伴随秩 $k$ 向量丛为**重言丛** $\gamma^k_N = \{(W,v) \in \operatorname{Gr}_k({\mathbb{R}}^N)\times{\mathbb{R}}^N \mid v\in W\}$。
>
> 沿标准包含 ${\mathbb{R}}^N \hookrightarrow {\mathbb{R}}^{N+1}$（末位补零）取直极限（弱拓扑），定义无穷 Grassmannian 与无穷 Stiefel 空间：
>
> $$
> B\mathrm{O}(k) \coloneqq \operatorname{Gr}_k({\mathbb{R}}^\infty) = \varinjlim_N \operatorname{Gr}_k({\mathbb{R}}^N), \qquad
>   E\mathrm{O}(k) \coloneqq V_k({\mathbb{R}}^\infty) = \varinjlim_N V_k({\mathbb{R}}^N),
> $$
>
> 连同万有主 $\mathrm{O}(k)$-丛 $\pi: E\mathrm{O}(k) \to B\mathrm{O}(k)$ 与万有秩 $k$ 实向量丛 $\gamma^k_{\mathbb{R}} \to B\mathrm{O}(k)$。将 ${\mathbb{R}}$ 换为 ${\mathbb{C}}$ 同样得到 $E\mathrm{U}(k) = V_k({\mathbb{C}}^\infty) \to B\mathrm{U}(k) = \operatorname{Gr}_k({\mathbb{C}}^\infty)$。（等价的解析模型是以无穷维可分 Hilbert 空间 $\mathcal{H}$ 上的标准正交标架空间 $\mathrm{St}_k(\mathcal{H}) \to \operatorname{Gr}_k(\mathcal{H})$ 替代直极限，二者同伦等价。另参见卷四第 11 章中 $\operatorname{Gr}(k,N)$ 的射影簇与 Plücker 嵌入构造，以及卷十第 13 章中的黎曼流形优化——注意卷十以环境维数居前而记作 $\operatorname{Gr}(N,k)$ 与 $\operatorname{St}(N,k)$。）

> [!IMPORTANT] 定理 14.12（无穷 Stiefel 空间的可缩性）
> 对任意 $k \ge 1$，无穷 Stiefel 空间 $V_k({\mathbb{R}}^\infty)$（以及 $V_k({\mathbb{C}}^\infty)$）可缩。

**证明.** 在 ${\mathbb{R}}^\infty = \varinjlim {\mathbb{R}}^N$（仅有限个坐标非零的实序列空间）上定义偶数移位等距线性算子

$$
T_{\mathrm{ev}}(x_1, x_2, x_3, \dots) = (0, x_1, 0, x_2, 0, x_3, \dots).
$$

构造两段线性同伦，并在每步复合连续的 Gram–Schmidt 正交化算子 $\mathrm{GS}$（保持标准正交标架不变）：

**第一段同伦**：对 $t \in [0,1]$，定义线性映射 $L_t(v) = (1-t)v + t T_{\mathrm{ev}}(v)$。断言对任意 $t \in [0,1]$，$L_t: {\mathbb{R}}^\infty \to {\mathbb{R}}^\infty$ 均单射。确实，$t=0,1$ 时显然；对 $t\in(0,1)$，任取非零向量 $v = (x_1,x_2,\dots) \in {\mathbb{R}}^\infty$，令 $m = \min\{j \ge 1 \mid x_j \neq 0\}$ 为其首个非零分量指标。观察 $T_{\mathrm{ev}}(v)$ 的第 $m$ 个分量：若 $m$ 为奇数则该分量为 $0$；若 $m = 2q$ 为偶数则该分量为 $x_q$，由 $q < 2q = m$ 及极小性知 $x_q = 0$。故两种情形下 $L_t(v)$ 的第 $m$ 个分量均等于 $(1-t)x_m \neq 0$，证得 $L_t$ 单射。因而 $(v_1,\dots,v_k) \mapsto \mathrm{GS}(L_t(v_1),\dots,L_t(v_k))$ 良定义，在每个有限阶段连续映入 $V_k({\mathbb{R}}^{2N})$，由 $I$ 局部紧知其诱导 $V_k({\mathbb{R}}^\infty)\times I$ 上的连续同伦 $H_1$，将 $\mathrm{id}$ 形变至 $(T_{\mathrm{ev}})_*$（像全部落在偶坐标子空间 ${\mathbb{R}}^\infty_{\mathrm{ev}}$ 中）。

**第二段同伦**：取前 $k$ 个奇数标准基向量 $e_1, e_3, \dots, e_{2k-1} \in {\mathbb{R}}^\infty_{\mathrm{odd}}$。对任意 $(v_1,\dots,v_k) \in V_k({\mathbb{R}}^\infty)$ 与 $t\in[0,1]$，考察

$$
u_i(t) = (1-t) T_{\mathrm{ev}}(v_i) + t e_{2i-1} \qquad (i = 1,\dots,k).
$$

由于 ${\mathbb{R}}^\infty_{\mathrm{ev}} \perp {\mathbb{R}}^\infty_{\mathrm{odd}}$，任意线性组合满足

$$
\Bigl\|\sum_{i=1}^k c_i u_i(t)\Bigr\|^2 = (1-t)^2\Bigl\|\sum_{i=1}^k c_i v_i\Bigr\|^2 + t^2\sum_{i=1}^k c_i^2 = \bigl((1-t)^2 + t^2\bigr)\sum_{i=1}^k c_i^2.
$$

因 $(1-t)^2 + t^2 \ge \frac{1}{2} > 0$ 对所有 $t\in[0,1]$ 成立，向量组 $(u_1(t),\dots,u_k(t))$ 处处线性无关。令 $H_2 = \mathrm{GS}(u_1(t),\dots,u_k(t))$ 即把 $(T_{\mathrm{ev}})_*$ 连续形变至常值标架 $(e_1, e_3, \dots, e_{2k-1})$。连接 $H_1$ 与 $H_2$ 即证 $V_k({\mathbb{R}}^\infty)$ 可缩。复情形 $V_k({\mathbb{C}}^\infty)$ 论证完全一致。 $\blacksquare$

### 14.3.3 主 $G$-丛的同伦分类定理与分类空间表

> [!IMPORTANT] 定理 14.13（主 $G$-丛与向量丛同伦分类定理）
> 设 $\pi_{\mathrm{univ}}: EG \to BG$ 为主 $G$-丛，且全空间 $EG$ 弱可缩（对所有 $n\ge 0$ 有 $\pi_n(EG) = 0$，例如可缩空间）。则对任意 CW 复形 $M$，或更一般地任意具有 CW 复形同伦型的仿紧 Hausdorff 空间 $M$（特别地，任意光滑流形），拉回映射
>
> $$
> \Theta: [M, BG] \xrightarrow{\;\sim\;} \operatorname{Prin}_G(M), \qquad [f] \longmapsto [f^* EG]
> $$
>
> 是自然双射。特别地，取 $G = \mathrm{O}(k), \mathrm{U}(k)$ 得向量丛分类双射：
>
> $$
> \operatorname{Vect}^k_{\mathbb{R}}(M) \cong [M, \operatorname{Gr}_k({\mathbb{R}}^\infty)], \qquad
>   \operatorname{Vect}^k_{\mathbb{C}}(M) \cong [M, \operatorname{Gr}_k({\mathbb{C}}^\infty)].
> $$

**证明.** 由定理 14.10，$\Theta$ 良定义（同伦映射拉回同构的主 $G$-丛）。下面证明双射性。注意到主 $G$-丛 $P \to M$ 同构于 $f^*EG$ 当且仅当存在 $G$-等变映射 $\tilde f: P \to EG$ 覆盖 $f: M \to BG$；而由命题 14.7(2)，$G$-等变映射 $\tilde f: P \to EG$ 与伴随纤维丛 $P \times_G EG \to M$（将 $EG$ 的右作用改写为左作用 $g\cdot e=e g^{-1}$）的全局截面一一对应（覆盖映射 $f$ 恰为 $\tilde f$ 在 $G$-轨道商 $M = P/G \to EG/G = BG$ 上的诱导映射）。

**满射性**：给定主 $G$-丛 $P \to M$（不妨设 $M$ 为 CW 复形：若仿紧空间 $M$ 与 CW 复形 $K$ 同伦等价，由于 CW 复形仿紧，定理 14.10 说明沿同伦等价的拉回在 $\operatorname{Prin}_G(M)$ 与 $\operatorname{Prin}_G(K)$ 之间互逆，而 $[M, BG] \cong [K, BG]$ 显然；仿紧性在此不可省略），欲构造 $P \times_G EG \to M$ 的全局截面。按骨架 $M^{(0)} \subset M^{(1)} \subset \cdots$ 归纳：在每个 $0$-胞腔上任选纤维中一点；设已在 $(n-1)$-骨架 $M^{(n-1)}$ 上构造出连续截面 $s_{n-1}$。对每个特征映射 $\chi: (D^n, S^{n-1}) \to (M^{(n)}, M^{(n-1)})$，因 $D^n$ 可缩，拉回丛 $\chi^*(P\times_G EG) \cong D^n \times EG$ 平凡。此时将 $s_{n-1}\circ\chi|_{S^{n-1}}$ 延拓至 $D^n$ 等价于把连续映射 $S^{n-1} \to EG$ 延拓至 $D^n$，而由 $\pi_{n-1}(EG) = 0$ 该延拓必存在。因 CW 复形赋予弱拓扑，逐骨架延拓粘合为全局连续截面，对应 $G$-等变映射 $\tilde f: P \to EG$ 及其诱导分类映射 $f: M \to BG$，满足 $P \cong f^*EG$。

**单射性**：设 $f_0^*EG \cong f_1^*EG \cong P$，对应两条 $G$-等变映射 $\tilde f_0, \tilde f_1: P \to EG$，从而给出 $P\times_G EG \to M$ 的两个全局截面 $s_0, s_1$。考虑 $M \times I$ 上的柱面伴随丛 $(P\times I)\times_G EG \to M\times I$（纤维仍为 $EG$），$(s_0, s_1)$ 构成了子复形 $M\times\{0,1\}$ 上的已有截面。沿相对 CW 对 $(M\times I, M\times\{0,1\})$ 的各维胞腔逐阶延拓（每次障碍依然落在 $\pi_{n-1}(EG) = 0$ 中），即得全局截面 $S$，等价于 $G$-等变同伦 $\tilde F: P\times I \to EG$ 连接 $\tilde f_0$ 与 $\tilde f_1$。降到 $G$-轨道商即得同伦 $F: M\times I \to BG$ 连接 $f_0$ 与 $f_1$，故 $[f_0] = [f_1]$。

注记：对任意紧李群 $G$，由 Peter–Weyl 定理存在忠实表示 $G \hookrightarrow \mathrm{U}(k)$，只需取 $EG = V_k({\mathbb{C}}^\infty)$ 并置 $BG = V_k({\mathbb{C}}^\infty)/G$ 即显式实现万有主 $G$-丛；而对紧基空间上的秩 $k$ 实向量丛，也可直接将定理 14.5(3) 的纤维单射嵌入 $\Phi: E \hookrightarrow M\times{\mathbb{R}}^N$ 改写为具体的 Gauss 分类映射 $f(x) = \Phi(E_x) \in \operatorname{Gr}_k({\mathbb{R}}^N) \subset \operatorname{Gr}_k({\mathbb{R}}^\infty)$。 $\blacksquare$

由同伦长正合列 $\pi_{k}(EG) \to \pi_k(BG) \to \pi_{k-1}(G) \to \pi_{k-1}(EG)$ 及 $\pi_*(EG)=0$ 立得 $\pi_k(BG) \cong \pi_{k-1}(G)$（$k\ge 1$）。特别地，当 $G$ 离散时，$BG$ 是非球面空间 $K(G,1)$；当 $G = \mathrm{U}(1) \simeq S^1$ 时，$B\mathrm{U}(1) = {\mathbb{CP}}^\infty = K({\mathbb{Z}}, 2)$，由此立即得到复线丛的经典分类：$\operatorname{Vect}^1_{\mathbb{C}}(M) \cong [M, K({\mathbb{Z}},2)] \cong H^2(M;{\mathbb{Z}})$（即第一 Chern 类完全分类复线丛）。常见李群的分类空间汇总如表 14.2（表中 ${\mathbb{H}}{\mathbb{P}}^\infty$ 表无穷四元数射影空间）。

**表 14.2：经典群的万有主丛 $EG \to BG$ 与同伦分类**

| 结构群 $G$ | 万有全空间 $EG$ | 分类空间 $BG$ | 分类几何对象 |
| --- | --- | --- | --- |
| ${\mathbb{Z}}$ | ${\mathbb{R}}$ | $S^1 = K({\mathbb{Z}},1)$ | 主 ${\mathbb{Z}}$-覆盖，$H^1(M;{\mathbb{Z}})$ |
| ${\mathbb{Z}}/2$ | $S^\infty \subset {\mathbb{R}}^\infty$ | ${\mathbb{RP}}^\infty = K({\mathbb{Z}}/2,1)$ | 实线丛 / 2-叶覆盖，$H^1(M;{\mathbb{Z}}/2)$ |
| $\mathrm{U}(1)$ | $S^\infty \subset {\mathbb{C}}^\infty$ | ${\mathbb{CP}}^\infty = K({\mathbb{Z}},2)$ | 复线丛，$H^2(M;{\mathbb{Z}})$ |
| $\mathrm{SU}(2)$ | $S^\infty \subset {\mathbb{H}}^\infty$ | ${\mathbb{H}}{\mathbb{P}}^\infty$ | 带 $\mathrm{SU}(2)$ 结构的秩 $2$ 复丛（故 $c_1=0$）/ 四元数线丛 |
| $\mathrm{O}(k)$ | $V_k({\mathbb{R}}^\infty)$ | $\operatorname{Gr}_k({\mathbb{R}}^\infty)$ | 秩 $k$ 实向量丛 |
| $\mathrm{U}(k)$ | $V_k({\mathbb{C}}^\infty)$ | $\operatorname{Gr}_k({\mathbb{C}}^\infty)$ | 秩 $k$ 复向量丛 |

> [!WARNING] 向量丛中的三类常见误区
> 1. **稳定平凡 $\not\Rightarrow$ 平凡**：在 $S^2$ 上，$TS^2 \oplus \underline{{\mathbb{R}}} \cong \underline{{\mathbb{R}}}^2\oplus\underline{{\mathbb{R}}}$，而毛球定理说明 $TS^2\not\cong\underline{{\mathbb{R}}}^2$，故向量丛直和没有消去律。另须留意，虽有 $\gamma^1_{\mathbb{R}}\oplus\gamma^1_{\mathbb{R}}\cong\underline{{\mathbb{R}}}^2$，Möbius 丛本身却连稳定平凡也做不到：添入任意多条平凡线丛后，行列式丛仍为 $\gamma^1_{\mathbb{R}}$。
> 2. **非紧基空间上未必有有限秩补丛**：定理 14.5(3) 的紧性假设不可或缺。在非紧（无穷维）空间 ${\mathbb{RP}}^\infty$ 上，重言线丛 $\gamma^1_{\mathbb{R}}$ 没有任何有限秩补丛 $E'$ 使其直和平凡（否则全 Stiefel–Whitney 类 $(1+a)\smile w(E') = 1$ 将迫使 $w(E') = 1+a+a^2+\cdots$ 在无穷高维仍非零，与 $E'$ 有限秩矛盾）。
> 3. **实、复标架群连通性之别**：$\mathrm{GL}_n({\mathbb{C}})$ 道路连通，故 $S^1$ 上所有复向量丛皆平凡；而 $\mathrm{GL}_n({\mathbb{R}})$ 有两个连通分支（$\det > 0$ 与 $\det < 0$），故 $S^1$ 上每阶实向量丛恰有两类（可定向平凡丛与不可定向扭转丛）。

> [!NOTE] 从 Grothendieck 纤维化到规范场与示性类：纤维丛的三大视野
> 本章的分类定理 $[M, BG] \xrightarrow{\sim} \operatorname{Prin}_G(M)$ 将三个数学分支合为一炉：
>
> 1. **范畴视角（卷一第 4 章，拉回丛纤维化另见卷一第 16 章）**：逆变函子 $\operatorname{Prin}_G(-): \mathrm{hCW}^{\mathrm{op}} \to {\mathbf{Set}}_*$ 被对象 $BG$ **可表**（Yoneda 引理），万有主丛 $EG \to BG$ 恰是泛元素。
> 2. **微分几何视角（第 15 章）**：在主 $G$-丛上引入联络 $1$-形式 $A \in \Omega^1(P;{\mathfrak{g}})$ 与曲率 $F = \mathrm{d} A + \frac{1}{2}[A,A]$，局部联络形式 $A_\alpha=s_\alpha^*A$ 随截面变换 $s_\beta=s_\alpha g_{\alpha\beta}$ 而满足 $A_\beta=\operatorname{Ad}_{g_{\alpha\beta}^{-1}}A_\alpha+g_{\alpha\beta}^{-1}\mathrm{d} g_{\alpha\beta}$。
> 3. **代数拓扑视角（第 16 章）**：由于每个主 $G$-丛都由唯一同伦类 $f: M \to BG$ 拉回，万有上同调类 $c \in H^*(BG)$ 的拉回 $f^*(c) \in H^*(M)$ 自动给出自然**示性类**（Stiefel–Whitney 类、Chern 类、Pontryagin 类），其中 Chern 类与 Pontryagin 类的实系数像可由 Chern–Weil 理论用曲率多项式表示。

## 14.4 数值实验：开覆盖过渡函数、Möbius 线丛的二重直和平凡化与 ${\mathbb{RP}}^2$ 上循环检验

——

#### 过渡函数、截面零点扫描与 ${\mathbb{RP}}^2$ 三重点上循环数值验证

本节用纯 `numpy` 数值构建并检验三个核心对象：(1) 将 $S^1$ 覆以两片开弧 $U_0 = (-\frac{\pi}{4}, \frac{5\pi}{4})$ 与 $U_1 = (\frac{3\pi}{4}, \frac{9\pi}{4})$，比较平凡圆柱（$g_{01}\equiv +1$）与 Möbius 线丛 $\gamma^1_{\mathbb{R}}$（在 $\theta=0$ 邻域 $g_{01}=+1$，在 $\theta=\pi$ 邻域 $g_{01}=-1$）；验证 1-上循环相容性，并对 Möbius 丛的连续整体截面（等价于 $[0,2\pi]$ 上反周期函数 $s(2\pi) = -s(0)$）执行数值零点扫描，由介值定理印证任意整体截面必有零点；(2) 对直和 $\gamma^1_{\mathbb{R}} \oplus \gamma^1_{\mathbb{R}}$（反周期条件 $e(2\pi) = -e(0)$），构造显式全局标架 $e_1(\theta) = (\cos\frac{\theta}{2}, \sin\frac{\theta}{2})$ 与 $e_2(\theta) = (-\sin\frac{\theta}{2}, \cos\frac{\theta}{2})$，验证其行列式恒为 $1$（给出直和丛的平凡化）；(3) 在 ${\mathbb{RP}}^2 = S^2/\{\pm 1\}$ 的三片仿射图 $U_i = \{x_i\neq 0\}$ 上取局部标架 $s_i([x])=x_ix/\|x\|^2$，用偶函数 $g_{ij}([x]) = x_j/x_i$ 构造 $\gamma^1_{\mathbb{R}} \to {\mathbb{RP}}^2$，批量抽样验证三重点上循环 $g_{01}g_{12}g_{20}=1$、对径不变性，以及张量平方 $(\gamma^1_{\mathbb{R}})^{\otimes 2} \cong \underline{{\mathbb{R}}}$ 的显式 $0$-上链平凡化 $g_{ij}^2 = h_i / h_j$（其中 $h_i([x]) = \|x\|^2 / x_i^2$）。

——

```python
import numpy as np

# S1 两片开覆盖上 Mobius 线丛的过渡函数 g01
def g01_mob(th):
    t = th % (2.0 * np.pi)
    return 1.0 if (t < 0.5*np.pi or t > 1.5*np.pi) else -1.0

ov = np.array([0.0, 0.25, np.pi - 0.15, np.pi + 0.15])
c_err = max(abs(g01_mob(t) * g01_mob(t) - 1.0) for t in ov)
print(f"S1 Mobius cocycle max err: {c_err:.2e}")

# 扫描圆柱常截面与 Mobius 反周期整体截面的零点
th = np.linspace(0.0, 2.0 * np.pi, 1001)
s_cyl = np.ones_like(th)
s_mob = np.cos(0.5 * th) + 0.3 * np.sin(1.5 * th)
idx = np.where(s_mob[:-1] * s_mob[1:] <= 0.0)[0]
j = idx[0]
root = th[j] - s_mob[j] * (th[j+1]-th[j]) / (s_mob[j+1]-s_mob[j])
print(f"cyl min={s_cyl.min():.2f}; mob s(0)={s_mob[0]:.3f}, "
      f"s(2pi)={s_mob[-1]:.3f}, zero at th={root:.4f}")

# 验证 Mobius 直和两倍的全局线性无关二维标架
dets = [np.linalg.det(np.array([
    [np.cos(0.5 * t), -np.sin(0.5 * t)],
    [np.sin(0.5 * t),  np.cos(0.5 * t)]])) for t in th]
print(f"mob+mob frame det: [{min(dets):.6f}, {max(dets):.6f}]")

# RP2 三片仿射图上重言线丛的 1-上循环与平方平凡化检验
rng = np.random.default_rng(42)
pts = rng.normal(size=(600, 3))
pts = pts[np.all(np.abs(pts) > 0.1, axis=1)]
e_tri = e_ant = e_cob = 0.0
for x in pts:
    g01, g12, g20 = x[1] / x[0], x[2] / x[1], x[0] / x[2]
    e_tri = max(e_tri, abs(g01 * g12 * g20 - 1.0))
    e_ant = max(e_ant, abs((-x[1]) / (-x[0]) - g01))
    h = np.dot(x, x) / (x * x)
    e_cob = max(e_cob, abs(g01 * g01 - h[0] / h[1]))
print(f"RP2 cocycle={e_tri:.2e}, even={e_ant:.2e}, "
      f"L^2 cob={e_cob:.2e}")
```

实测运行输出如下：

```text
S1 Mobius cocycle max err: 0.00e+00
cyl min=1.00; mob s(0)=1.000, s(2pi)=-1.000, zero at th=2.6772
mob+mob frame det: [1.000000, 1.000000]
RP2 cocycle=2.22e-16, even=0.00e+00, L^2 cob=5.68e-14
```

输出清晰呈现几何本质：圆柱丛容许处处等于 $1.00$ 的无零截面，而 Möbius 丛的任一整体截面因反周期条件 $s(2\pi) = -s(0)$ 必在区间 $[0,2\pi]$ 内取到零值（示例中线性插值得 $\theta \approx 2.6772$）；但两份 Möbius 丛的直和存在行列式恒为 $1.000000$ 的全局二维标架，从数值上确证 $\gamma^1_{\mathbb{R}} \oplus \gamma^1_{\mathbb{R}} \cong \underline{{\mathbb{R}}}^2$。在 ${\mathbb{RP}}^2$ 的三重交叠上，重言线丛过渡函数以机器精度 $2.22\times 10^{-16}$ 满足 1-上循环恒等式，严格对径不变（偶性误差 $0$），且其张量平方 $g_{01}^2$ 精确分解为局部正函数之商 $h_0/h_1$（上边缘误差 $5.68\times 10^{-14}$），证实 $(\gamma^1_{\mathbb{R}})^{\otimes 2} \cong \underline{{\mathbb{R}}}$。

## 本章习题

1. **14.1** **[基础]**  设 $B$ 为仿紧 Hausdorff 空间。证明：(a) $\operatorname{Vect}^1_{\mathbb{R}}(B)$ 在张量积 $\otimes$ 下构成阿贝尔群，且每个元素 $L \in \operatorname{Vect}^1_{\mathbb{R}}(B)$ 满足 $L \otimes L \cong \underline{{\mathbb{R}}}$；(b) 对任意复线丛 $L \in \operatorname{Vect}^1_{\mathbb{C}}(B)$，利用 Hermite 度规证明 $L \otimes \overline{L} \cong \underline{{\mathbb{C}}}$ 且 $L^* \cong \overline{L}$。
2. **14.2** **[基础]**  利用单位球面 $S^n \subset {\mathbb{R}}^{n+1}$ 的切法分解 $TS^n \oplus NS^n \cong S^n \times {\mathbb{R}}^{n+1}$ 与对径商 $q: S^n \to {\mathbb{RP}}^n$，严格证明实射影空间切丛满足稳定分解

$$
T{\mathbb{RP}}^n \oplus \underline{{\mathbb{R}}} \cong (\gamma^1_{\mathbb{R}})^{\oplus (n+1)}.
$$

进而借助单位四元数在 $S^3$ 上构造的三个处处正交切向量场，推出 $T{\mathbb{RP}}^3$ 与 $(\gamma^1_{\mathbb{R}})^{\oplus 4} \to {\mathbb{RP}}^3$ 均平凡。
3. **14.3** **[进阶]**  考虑 Hopf 映射 $f: S^3 \to {\mathbb{CP}}^1$，$f(z_0,z_1) = [z_0:z_1]$（其中 $S^3 = \{(z_0,z_1)\in{\mathbb{C}}^2 \mid |z_0|^2+|z_1|^2=1\}$），以及 ${\mathbb{CP}}^1$ 上的重言复线丛 $\gamma^1_{\mathbb{C}} \to {\mathbb{CP}}^1$。(a) 显式构造拉回丛 $f^*\gamma^1_{\mathbb{C}} \to S^3$ 的处处非零全局截面，从而证明 $f^*\gamma^1_{\mathbb{C}} \cong \underline{{\mathbb{C}}}$ 平凡（拉回可“解扭”）；(b) 证明 $f: S^3 \to {\mathbb{CP}}^1$ 本身构成非平凡主 $\mathrm{U}(1)$-丛，并验证 $f^*S^3 \to S^3$ 平凡。
4. **14.4** **[进阶]**  设 $E \to M$ 为光滑流形 $M$ 上秩 $n$ 实向量丛，$\mathrm{Fr}(E) \to M$ 为其主 $\mathrm{GL}_n({\mathbb{R}})$-标架丛。(a) 证明：利用纤维度规将结构群约化至 $\mathrm{O}(n)$ 后，正交标架丛 $\mathrm{O}(E)$ 可进一步约化至 $\mathrm{SO}(n)$ 当且仅当由 $f_{\alpha\beta}(x) = \det g_{\alpha\beta}(x) \in \{\pm 1\}$ 定义的 ${\mathbb{Z}}/2$ 1-上循环在 $\check{H}^1(M;{\mathbb{Z}}/2)$ 中平凡；(b) 设 $M$ 单连通，说明为何 $\check{H}^1(M;{\mathbb{Z}}/2) = 0$，并由此推论任意单连通流形上的实向量丛均可定向。
5. **14.5** **[挑战]**  设 $S^k = D^k_+ \cup_{S^{k-1}} D^k_-$（$k \ge 1$）。(a) 利用 $\mathrm{GL}_n({\mathbb{C}})$ 的道路连通性与定理 14.10，完整证明贴合构造给出双射 $\Phi: [S^{k-1}, \mathrm{GL}_n({\mathbb{C}})] \xrightarrow{\sim} \operatorname{Vect}^n_{\mathbb{C}}(S^k)$，并推出 $S^1$ 上任意复向量丛皆平凡；(b) 对任意贴合函数 $f, g: S^{k-1} \to \mathrm{GL}_n({\mathbb{C}})$，在 $\mathrm{GL}_{2n}({\mathbb{C}})$ 中构造从 $I_{2n}$ 到分块置换矩阵 $S = \begin{pmatrix}0&-I_n\\I_n&0\end{pmatrix}$ 的连续道路 $\alpha_t$，用同伦 $H_t = (f\oplus I_n)\alpha_t(I_n\oplus g)\alpha_t^{-1}$ 证明 $E_f \oplus E_g \cong E_{fg} \oplus \underline{{\mathbb{C}}}^n$，进而导出 ${\mathbb{CP}}^1$ 上 $\gamma^1_{\mathbb{C}} \oplus \gamma^1_{\mathbb{C}} \cong (\gamma^1_{\mathbb{C}})^{\otimes 2} \oplus \underline{{\mathbb{C}}}$。
6. **14.6** **[编程]**  编写自包含 Python 程序：(a) 对 $S^2 = {\mathbb{CP}}^1$ 上的贴合函数同伦 $H(t,\theta) = \operatorname{diag}(e^{i\theta},1) R(t) \operatorname{diag}(1,e^{i\theta}) R(t)^\top$（$R(t)$ 为旋转角 $\frac{\pi}{2}t$ 的二维旋转矩阵），在网格 $(t,\theta) \in [0,1]\times[0,2\pi]$ 上验证 $|\det H| \equiv 1$ 及其两端点精确重合于 $\operatorname{diag}(e^{i\theta}, e^{i\theta})$ 与 $\operatorname{diag}(e^{2i\theta}, 1)$；(b) 在 $\operatorname{Gr}_2({\mathbb{R}}^4)$ 中验证正交投影矩阵 $P = QQ^\top$ 的幂等性、对称性与迹为 $2$，并在截断空间 ${\mathbb{R}}^{12}$ 中针对定理 14.12 证明里的两段正交化前线性插值标架 $L_t(V_0)$ 与 $U_t(V_0)$，数值验证二者在全部 $t\in[0,1]$ 上的最小奇异值严格大于零且后者的精确极小值为 $1/\sqrt{2}$，同时验证经 Gram–Schmidt 正交化所得标准正交标架 $H_1, H_2 \in V_2({\mathbb{R}}^{12})$ 的奇异值全程恒为 $1$。
