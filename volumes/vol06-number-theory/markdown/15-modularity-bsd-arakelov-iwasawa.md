# 第 15 章 模性定理、BSD 猜想、Arakelov 几何与 Iwasawa 理论

> [!TIP] 连接椭圆曲线算术不变量、模形式解析函数与阿基米德交截理论
> 本章将第 3 章与第 14 章的椭圆曲线与高度理论推向现代算术几何的四条主干，分别在 Galois 表示、解析 $L$-函数、阿基米德交截与分圆塔上建立定量桥梁：
>
> 1. **模性提升与费马大定理**：借助 Mazur 泛形变环 $R$ 与 Hecke 代数 $\mathbb{T}$，以 Wiles 数值判准与 Taylor–Wiles 辅助素数补丁法证明 $R \cong \mathbb{T}$，再联合 Langlands–Tunnell 基例、Frey–Hellegouarch 曲线与 Ribet 降水平定理收束费马大定理；
> 2. **BSD 猜想与 Euler 系统**：精确表述 Birch–Swinnerton-Dyer（BSD）定量公式与局部 Tamagawa 因子，通过 Heegner 点、Gross–Zagier 高度–导数公式与 Kolyvagin 上同调 Euler 系统证明解析秩 $\le 1$ 时的秩等式与 $\mathrm{III}$ 有限性；
> 3. **Arakelov 几何与算术交截**：以无穷位 Hermite 度量与容许 Green 函数完备化算术曲面，建立对称双线性算术交截、算术 Riemann–Roch 与算术 Hodge 指标定理，为第 19 章算术张量几何提供度规框架；
> 4. **Iwasawa 理论与主猜想**：在分圆 ${\mathbb{Z}}_p$-扩张塔上用 Iwasawa 代数 $\Lambda = {\mathbb{Z}}_p[[T]]$ 刻画类群增长公式 $|A_n| = p^{\mu p^n + \lambda n + \nu}$，并阐明分圆与良常约化椭圆曲线的 Iwasawa 主猜想及其数值实验。

## 15.1 Galois 形变、$R=\mathbb{T}$ 模性提升与费马大定理

承接第 3 章，设 $E/{\mathbb{Q}}$ 为导子 $N$ 的椭圆曲线，$p$ 为奇素数，$S$ 为包含 $p$ 与 $N$ 全部素因子的有限素数集，$G_{{\mathbb{Q}}, S} \coloneqq \operatorname{Gal}({\mathbb{Q}}_S/{\mathbb{Q}})$ 为在 $S$ 外非分歧的最大扩张的 Galois 群。$E$ 的 $p$-进 Tate 模 $T_p E \cong {\mathbb{Z}}_p^2$ 诱导连续表示 $\rho_{E,p}\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2({\mathbb{Z}}_p)$，其模 $p$ 约化 $\bar\rho_{E,p}\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2({\mathbb{F}}_p)$ 称为**剩余表示**（residual representation）。由 Weil 配对，$\det\rho_{E,p} = \chi_p$（$p$-进分圆特征），特别对复共轭 $c \in G_{{\mathbb{Q}},S}$ 有 $\det\bar\rho_{E,p}(c) = -1$，即 $\bar\rho_{E,p}$ 是**奇表示**。证明 $E$ 具有模性等价于证明 $\rho_{E,p}$ 源自权 $2$ 尖点新形式；模性提升纲领的核心策略是从已知模性的剩余表示 $\bar\rho$ 出发，将模性沿局部完备环逐层“提升”至全体满足局部条件的 $p$-进形变。

### 15.1.1 Mazur 泛形变环与 Hecke 代数

固定奇素数 $p$、有限扩张 $K/{\mathbb{Q}}_p$ 的整数环 ${\mathcal{O}}$（极大理想为 $\varpi{\mathcal{O}}$，剩余域 $k = {\mathcal{O}}/\varpi{\mathcal{O}}$ 为 ${\mathbb{F}}_p$ 的有限扩张），记 $\mathcal{C}_{{\mathcal{O}}}$ 为带剩余域 $k$ 的完备局部 Noether ${\mathcal{O}}$-代数范畴（态射为保持剩余域的局部 ${\mathcal{O}}$-代数同态）。

> [!NOTE] 定义 15.1（Galois 形变函子与 Mazur 泛形变环）
> 设连续剩余表示 $\bar\rho\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2(k)$ 绝对不可约（故 $\operatorname{End}_{k[G_{{\mathbb{Q}},S}]}(\bar\rho) = k$）。对 $A \in \mathcal{C}_{{\mathcal{O}}}$，称连续同态 $\rho\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2(A)$ 为 $\bar\rho$ 的一个**提升**（lifting），若 $\rho \bmod {\mathfrak{m}}_A = \bar\rho$。两个提升 $\rho_1, \rho_2$ 称为**严格等价**（strictly equivalent），若存在矩阵 $M \in \ker(\mathrm{GL}_2(A) \to \mathrm{GL}_2(k))$ 使 $\rho_1 = M \rho_2 M^{-1}$。一个严格等价类称为 $\bar\rho$ 到 $A$ 的**形变**（deformation）。
>
>   对给定局部条件族 $\mathcal{D} = \{\mathcal{D}_v\}_{v \in S}$（例如固定行列式 $\det\rho = \chi_p$、在 $p$ 处有限平坦或寻常、在 $q \in S\setminus\{p\}$ 处满足半稳定/极小分歧条件），定义形变函子 $\mathrm{Def}_{\mathcal{D}}\colon \mathcal{C}_{{\mathcal{O}}} \to {\mathbf{Set}}$ 将 $A$ 映为满足 $\mathcal{D}$ 的形变集合。由 Schlessinger 判准，当 $\bar\rho$ 绝对不可约且 $\mathcal{D}_v$ 可表时，$\mathrm{Def}_{\mathcal{D}}$ 由唯一的完备局部 Noether ${\mathcal{O}}$-代数 $R_{\mathcal{D}} \in \mathcal{C}_{{\mathcal{O}}}$ 与**泛形变**（universal deformation）$\rho_{\mathcal{D}}^{\mathrm{univ}}\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2(R_{\mathcal{D}})$ 所表出，称 $R_{\mathcal{D}}$ 为 **Mazur 泛形变环**（universal deformation ring）。

形变理论的无穷小结构由 Galois 上同调（卷四第 6 章）完全控制。取对偶数环 $k[\varepsilon]/(\varepsilon^2)$，任何到 $k[\varepsilon]$ 的提升皆写作 $\rho(g) = (1 + \varepsilon c(g))\bar\rho(g)$，其中 $c\colon G_{{\mathbb{Q}},S} \to \operatorname{ad}\bar\rho = \operatorname{End}_k(\bar\rho)$ 为连续 $1$-上循环；固定行列式将 $c$ 限制在无迹子模 $\operatorname{ad}^0\bar\rho \subset \operatorname{ad}\bar\rho$ 内，而严格等价恰好模去 $1$-上边缘。于是 Zariski 切空间同构于带局部条件 $\mathcal{D}$ 的伴随 Selmer 群：

$$
\operatorname{Hom}_{\mathcal{C}_{{\mathcal{O}}}}\!\bigl(R_{\mathcal{D}},\, k[\varepsilon]\bigr)
  \cong \bigl({\mathfrak{m}}_{R_{\mathcal{D}}}/(\varpi, {\mathfrak{m}}_{R_{\mathcal{D}}}^2)\bigr)^\vee
  \cong H^1_{\mathcal{D}}\!\bigl(G_{{\mathbb{Q}},S},\, \operatorname{ad}^0\bar\rho\bigr). \tag{15.1}
$$

现在转向模形式一侧。设 $\bar\rho$ 是**模的**（即源自某一水平的权 $2$ 尖点本征形式 $f_0$ 模 $\varpi$）。选定允许的半稳定分歧集合 $\Sigma$，相应扩大 $S$ 使之包含 $\Sigma$。令 $\mathbb{T}_{\mathcal{D}}$ 为作用在相应水平 $N_\Sigma$、权 $2$ 尖点形式空间上的约化 ${\mathcal{O}}$-系 Hecke 代数在对应于 $\bar\rho$ 的极大理想 ${\mathfrak{m}}$ 处的完备化。借助 Shimura–Deligne Galois 表示构造与 Eichler–Shimura 关系（$\operatorname{tr}\rho(\operatorname{Frob}_\ell) = T_\ell$，$\det\rho(\operatorname{Frob}_\ell) = \ell$，对 $\ell \nmid N_\Sigma p$），存在连续**模形变** $\rho_{\mathbb{T}}\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2(\mathbb{T}_{\mathcal{D}})$ 满足局部条件 $\mathcal{D}$。由 $R_{\mathcal{D}}$ 的泛性，唯一存在 $\mathcal{C}_{{\mathcal{O}}}$ 中的态射

$$
\varphi_{\mathcal{D}}\colon R_{\mathcal{D}} \longrightarrow \mathbb{T}_{\mathcal{D}},
  \qquad \varphi_{\mathcal{D}} \circ \rho_{\mathcal{D}}^{\mathrm{univ}} \sim \rho_{\mathbb{T}}. \tag{15.2}
$$

由于 $\mathbb{T}_{\mathcal{D}}$ 由全部良素数处的 Hecke 算子 $T_\ell = \operatorname{tr}\rho_{\mathbb{T}}(\operatorname{Frob}_\ell)$ 拓扑生成，且 $\operatorname{tr}\rho_{\mathcal{D}}^{\mathrm{univ}}(\operatorname{Frob}_\ell) \in R_{\mathcal{D}}$，态射 $\varphi_{\mathcal{D}}$ 自动是**满射**。于是，“每个满足 $\mathcal{D}$ 的 $p$-进形变皆模”这一算术断言便转化为交换代数命题：满同态 $\varphi_{\mathcal{D}}\colon R_{\mathcal{D}} \twoheadrightarrow \mathbb{T}_{\mathcal{D}}$ 是**同构**。

### 15.1.2 Wiles 数值判准与 Taylor–Wiles 补丁法

为检验 $\varphi\colon R \twoheadrightarrow \mathbb{T}$ 是否同构，Wiles 建立了一条纯交换代数的数值判准，将环同构归结为余切空间大小与同余模大小的不等式；而为在“极小分歧”情形验证此不等式（或直接证 $R \cong \mathbb{T}$），Taylor–Wiles 发明了辅助素数补丁法。

设 $\pi\colon \mathbb{T} \twoheadrightarrow {\mathcal{O}}$ 为对应于某个权 $2$ 新形式 $f$ 的增广同态，记 ${\mathfrak{p}}_{\mathbb{T}} \coloneqq \ker\pi$ 与 ${\mathfrak{p}}_R \coloneqq \ker(\pi\circ\varphi)$。定义**余切模** $\Phi_R \coloneqq {\mathfrak{p}}_R / {\mathfrak{p}}_R^2 \cong \Omega_{R/{\mathcal{O}}} \otimes_R {\mathcal{O}}$ 与**同余理想** $\eta_{\mathbb{T}} \coloneqq \pi\bigl(\mathrm{Ann}_{\mathbb{T}}({\mathfrak{p}}_{\mathbb{T}})\bigr) \subseteq {\mathcal{O}}$；后者度量新形式 $f$ 与同水平空间中其余新形式之间的同余深度。

> [!IMPORTANT] 定理 15.2（Wiles 数值判准与 $R=\mathbb{T}$ 模性提升定理）
> 1. **（Wiles–Lenstra 数值判准）** 设 $\varphi\colon R \twoheadrightarrow \mathbb{T}$ 为 $\mathcal{C}_{{\mathcal{O}}}$ 中满同态，$\pi\colon \mathbb{T} \twoheadrightarrow {\mathcal{O}}$ 为局部增广同态。假设 $\mathbb{T}$ 作为有限平坦 ${\mathcal{O}}$-模是自由的，$\eta_{\mathbb{T}} \ne 0$，且 $|\Phi_R| \le |{\mathcal{O}}/\eta_{\mathbb{T}}|$。则 $\varphi\colon R \cong \mathbb{T}$ 是同构，二者皆为完备局部完全交环，且等号 $|\Phi_R| = |{\mathcal{O}}/\eta_{\mathbb{T}}|$ 成立。
> 2. **（半稳定模性提升定理）** 设 $p \ge 3$ 为奇素数，$\bar\rho\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2(k)$ 为奇的模剩余表示，其限制 $\bar\rho|_{G_{{\mathbb{Q}}(\sqrt{(-1)^{(p-1)/2}p})}}$ 绝对不可约。设 $\rho\colon G_{{\mathbb{Q}},S} \to \mathrm{GL}_2({\mathcal{O}})$ 为 $\bar\rho$ 的提升，满足 $\det\rho = \chi_p$，在 $p$ 处为半稳定（有限平坦或寻常）表示，且在每个 $q \in S\setminus\{p\}$ 处为半稳定。则对对应形变问题 $\mathcal{D}$ 有 $R_{\mathcal{D}} \cong \mathbb{T}_{\mathcal{D}}$，从而 $\rho$ 必源自某个权 $2$ 尖点新形式。

**证明要点.** (1) 先将 $R$ 替换为带 $g$ 个生成元的幂级数环商 $A = {\mathcal{O}}[[X_1, \dots, X_g]]/I$，利用 Fitting 理想与 $\eta_{\mathbb{T}}$ 对 ${\mathcal{O}}$-挠模长度的控制，证明对任意完备交环 $B$ 与满射 $R \twoheadrightarrow \mathbb{T}$ 恒有 $|\Phi_R| \ge |\Phi_{\mathbb{T}}| \ge |{\mathcal{O}}/\eta_{\mathbb{T}}|$；反过来当 $|\Phi_R| \le |{\mathcal{O}}/\eta_{\mathbb{T}}|$ 时，诱导的切映射与 Fitting 理想长度同时取等，迫使 $\ker\varphi = 0$ 且 $I$ 由正则序列生成，故 $R \cong \mathbb{T}$ 为完全交环。

  (2) 分“极小情形”与“一般半稳定情形”两步推进。

  **第一步（Taylor–Wiles 补丁法证极小情形 $R_\varnothing \cong \mathbb{T}_\varnothing$）**：先限定形变问题 $\mathcal{D}_\varnothing$ 为不在任何额外素数处引入新分歧的极小问题。对每个正整数 $N \ge 1$，借助 Chebotarev 密度定理（第 10 章）选取大小为 $g$（与 $N$ 无关）的辅助素数集 $Q_N$，使每个 $q \in Q_N$ 满足 $q \equiv 1 \pmod{p^N}$ 且 $\bar\rho(\operatorname{Frob}_q)$ 拥有两个互异 $k$-特征值，且由 Poitou–Tate 全局对偶与局部 Euler 示性数公式在放宽局部条件后消去对偶 Selmer 群 $H^1_{\mathcal{D}_{Q_N}^*}({\mathbb{Q}}, \operatorname{ad}^0\bar\rho(1))$，从而压低扩张形变环 $R_{Q_N}$ 的极小生成元个数至 $g$。在 $Q_N$ 处允许通过所选商的驯分歧使 $R_{Q_N}$ 与 $\mathbb{T}_{Q_N}$ 皆成为群环 ${\mathcal{O}}[\Delta_{Q_N}]$（$\Delta_{Q_N} \cong ({\mathbb{Z}}/p^N{\mathbb{Z}})^g$ 为 $\prod_{q \in Q_N}({\mathbb{Z}}/q{\mathbb{Z}})^\times$ 逐因子取阶 $p^N$ 的商）上的代数，且模去增广理想 ${\mathfrak{a}}_{Q_N} \coloneqq \ker({\mathcal{O}}[\Delta_{Q_N}] \to {\mathcal{O}})$ 恰好分别降回 $R_\varnothing$ 与 $\mathbb{T}_\varnothing$：

![矢量示意图](./figures/tikz-52f08c7373.svg)

  在模形式一侧，相应模曲线上同调群 $M_{Q_N}$ 作为 ${\mathcal{O}}[\Delta_{Q_N}]$-模是自由的（这里用到非 Eisenstein 极大理想处局部化后的上同调自由性定理）。令 $N \to \infty$，利用鸽巢抽屉原则（紧性）把有限商 $(R_{Q_N}, \mathbb{T}_{Q_N}, M_{Q_N})$ 沿对角子列“补丁”为极限对象 $(R_\infty, \mathbb{T}_\infty, M_\infty)$，其上 $R_\infty$ 是至多 $g$ 个变量生成的 ${\mathcal{O}}$-代数（故有满射 ${\mathcal{O}}[[x_1,\dots,x_g]] \twoheadrightarrow R_\infty$，得 $\dim R_\infty \le g + 1$），而 $M_\infty$ 是非零有限自由 $S_\infty$-模（$\dim S_\infty = g + 1$）。于是 $\mathrm{depth}_{R_\infty}(M_\infty) \ge \mathrm{depth}_{S_\infty}(M_\infty) = g + 1 \ge \dim R_\infty$。故 $\dim R_\infty = g+1$。上述幂级数环为维数 $g+1$ 的整环，任意非零理想都会使商环降维，故 $R_\infty \cong {\mathcal{O}}[[x_1,\dots,x_g]]$ 为正则局部环。再由 Auslander–Buchsbaum 公式， $M_\infty$ 在 $R_\infty$ 上自由。由于 $R_\infty$ 经 $\mathbb{T}_\infty$ 忠实作用在自由模 $M_\infty$ 上，即得 $R_\infty \cong \mathbb{T}_\infty$。最后两侧同模去 $(y_1, \dots, y_g)$，立得极小情形同构 $R_\varnothing \cong \mathbb{T}_\varnothing$（且为完全交环）。

  **第二步（水平提升与数值判准推至一般 $\Sigma$）**：放宽至有限半稳定素数集 $\Sigma$ 时，固定极小水平的增广点 $f$，记 $\rho_f$ 为其 Galois 表示。在只增加原来不分歧的素数 $q\in\Sigma$（$q\ne p$）时，由局部 Galois 上同调计算可知 $|\Phi_{R_{\Sigma}}| / |\Phi_{R_\varnothing}| \le \prod_{q \in \Sigma} \bigl|{\mathcal{O}} / \bigl((q - 1)(\operatorname{tr}\rho_f(\operatorname{Frob}_q)^2 - (q+1)^2)\bigr)\bigr|$；另一方面，Ribet 水平提升定理与 Ihara 引理给出同余理想的精确增长 $|{\mathcal{O}}/\eta_{\mathbb{T}_\Sigma}| / |{\mathcal{O}}/\eta_{\mathbb{T}_\varnothing}|$ 至少达到同一乘积。由极小情形等式 $|\Phi_{R_\varnothing}| = |{\mathcal{O}}/\eta_{\mathbb{T}_\varnothing}|$ 推出 $|\Phi_{R_\Sigma}| \le |{\mathcal{O}}/\eta_{\mathbb{T}_\Sigma}|$，再调用 (1) 便完成全部半稳定情形的 $R_\Sigma \cong \mathbb{T}_\Sigma$。 $\blacksquare$

### 15.1.3 费马大定理、Serre 猜想与 Sato–Tate 猜想

欲将定理 15.2 运用于椭圆曲线 $E/{\mathbb{Q}}$，尚需确认初始剩余表示 $\bar\rho_{E,p}$ 自身是模的。当 $p = 3$ 时，射影群 $\mathrm{PGL}_2({\mathbb{F}}_3) \cong S_4$ 是可解群，并且 $\mathrm{GL}_2({\mathbb{F}}_3)$ 可忠实嵌入 $\mathrm{GL}_2({\mathbb{C}})$（提升为八面体复表示）。**Langlands–Tunnell 定理**（基于循环基变换与 $A_4/S_4$ 可解自守诱导）证明了任意奇不可约复表示 $\rho\colon G_{\mathbb{Q}} \to \mathrm{GL}_2({\mathbb{C}})$（若射影像为 $A_4$ 或 $S_4$）均源自权 $1$ 尖点本征形式；二面体像可用 theta 级数处理。将相应权 $1$ 形式乘以模 $3$ 同余于 $1$ 的权 $1$ Eisenstein 级数（允许改变水平）可得到权 $2$ 模形式，从而保证一切奇不可约 $\bar\rho\colon G_{\mathbb{Q}} \to \mathrm{GL}_2({\mathbb{F}}_3)$ 皆为模的。

> [!IMPORTANT] 定理 15.3（模性定理、降水平定理与费马大定理）
> 1. **（模性定理）** ${\mathbb{Q}}$ 上每条半稳定椭圆曲线 $E$ 均具有模性（即存在导子 $N = N(E)$ 的权 $2$ 尖点新形式 $f \in S_2(\Gamma_0(N))$ 使 $L(E, s) = L(f, s)$）；进一步地，完全模性定理（移除了半稳定限制）对 ${\mathbb{Q}}$ 上全部椭圆曲线成立。
> 2. **（Ribet 降水平定理）** 设 $p \ge 3$ 为奇素数，$\bar\rho\colon G_{\mathbb{Q}} \to \mathrm{GL}_2({\mathbb{F}}_p)$ 绝对不可约且源自平凡特征、水平 $Nq$（$q \nmid N$ 为素数）的权 $2$ 尖点新形式。若 $q \ne p$ 且 $\bar\rho$ 在 $q$ 处非分歧，或者 $q = p$ 且 $\bar\rho|_{G_{{\mathbb{Q}}_p}}$ 有限平坦，则 $\bar\rho$ 亦源自水平整除 $N$ 的权 $2$ 尖点新形式。
> 3. **（费马大定理）** 对任意整数 $n \ge 3$，不定方程 $x^n + y^n = z^n$ 不存在满足 $xyz \ne 0$ 的整数解。

**证明.** 我们先简述 (1) 的 $3$–$5$ 切换机制，再由 (1) 与 (2) 严格导出 (3)。

  对半稳定椭圆曲线 $E/{\mathbb{Q}}$，先检验 $\bar\rho_{E,3}$。若 $\bar\rho_{E,3}|_{G_{{\mathbb{Q}}(\sqrt{-3})}}$ 绝对不可约，则由 Langlands–Tunnell 定理知 $\bar\rho_{E,3}$ 模，直接由定理 15.2(2) 推出 $\rho_{E,3}$ 从而 $E$ 模。对半稳定椭圆曲线，模 $3$ 表示不可约时其在 $G_{{\mathbb{Q}}(\sqrt{-3})}$ 上的绝对不可约性由惯性分析保证。若 $\bar\rho_{E,3}$ 可约，则 $\bar\rho_{E,5}$ 必不可约（否则 $E$ 经同源会有 $15$ 阶有理子群，与半稳定情形结合 Mazur 有理同源分类不符；仅有极少数例外可直接检验）。此时构造扭曲模曲线 $X_E(5)$（参数化满足 $E'[5] \cong E[5]$ 为带辛配对的 $G_{\mathbb{Q}}$-模的椭圆曲线 $E'$）；它亏格为 $0$ 且带有一个有理点 $[E]$，故 $X_E(5) \cong {\mathbb{P}}^1_{\mathbb{Q}}$ 拥有稠密有理点。借 Hilbert 不可约性定理和局部逼近在 $X_E(5)({\mathbb{Q}})$ 中挑出半稳定曲线 $E'$，使 $\bar\rho_{E',3}$ 绝对不可约且 $\bar\rho_{E',5} \cong \bar\rho_{E,5}$。先对 $E'$ 用 $p=3$ 情形证得 $E'$ 模，故 $\bar\rho_{E',5} \cong \bar\rho_{E,5}$ 模，再对 $E$ 与 $p=5$ 调用定理 15.2(2) 即得 $E$ 模。

  现证 (3)：任意 $n \ge 3$ 必被 $4$ 或某个奇素数 $p \ge 3$ 整除；$n = 4$ 与 $n = 3$ 分别由 Fermat 无穷下降法（第 14 章）与 Euler 在 ${\mathbb{Z}}[\zeta_3]$ 中的唯一分解证毕，故只需设 $n = p \ge 5$ 为奇素数。反设存在两两互素的非零整数 $a, b, c$ 满足 $a^p + b^p + c^p = 0$。三数中恰有一偶数，适当重排并变号使 $2 \mid b$ 且 $a \equiv -1 \pmod 4$。构造 **Frey–Hellegouarch 曲线**（Frey–Hellegouarch curve）

$$
E_{a,b,c}\colon\; y^2 = x(x - a^p)(x + b^p).
$$

  由习题 15.5，经变换 $x = 4X,\ y = 8Y + 4X$ 得到全局极小整模型，其不变量为 $c_4 = a^{2p} + a^p b^p + b^{2p}$ 与 $\Delta_{\min} = 2^{-8}(abc)^{2p}$，对一切素数 $q \mid abc$（含 $q = 2$）均有 $v_q(c_4) = 0$（即 $\gcd(c_4, \Delta_{\min}) = 1$），故 $E_{a,b,c}$ 在全部素数处半稳定，导子 $N = \prod_{q \mid abc} q$ 无平方因子且为偶数。进一步地，因 $E_{a,b,c}$ 具有完全有理 $2$-挠，由 Mazur–Kenku 有理同源定理（具有完全有理 $2$-挠的 ${\mathbb{Q}}$ 上椭圆曲线不存在 $p \ge 5$ 阶有理同源，否则经 $2$-同源商曲线将产生 $4p \ge 20$ 阶循环有理同源，与有理同源阶分类矛盾）可证 $\bar\rho_{E,p}\colon G_{\mathbb{Q}} \to \mathrm{GL}_2({\mathbb{F}}_p)$ 必绝对不可约。同时，对任意坏素数 $q \ne 2, p$，由于 $p \mid v_q(\Delta_{\min}) = 2p v_q(abc)$，由 Tate 曲线一致化知 $\bar\rho_{E,p}$ 在 $q$ 处非分歧；在 $q = p$ 处同理有限平坦。

  依据 (1)，半稳定曲线 $E_{a,b,c}$ 模，故 $\bar\rho_{E,p}$ 源自水平 $N$ 的权 $2$ 新形式。反复对当前水平的奇素因子调用 Ribet 降水平定理 (2)，将水平逐步剥离至整除 $2$，从而断言 $\bar\rho_{E,p}$ 源自 $S_2(\Gamma_0(2))$ 中的非零权 $2$ 尖点本征形式。然而模曲线 $X_0(2)$ 亏格为 $0$，即 $\dim_{\mathbb{C}} S_2(\Gamma_0(2)) = 0$，不存在非零尖点形式，矛盾。故费马大定理成立。 $\blacksquare$

> **注 15.4（Serre 模性猜想与 Sato–Tate 猜想）**：
  $R = \mathbb{T}$ 补丁法催生了两项深远进展：(1) **Serre 模性猜想**（Khare–Wintenberger 证明）断言任意奇绝对不可约表示 $\bar\rho\colon G_{\mathbb{Q}} \to \mathrm{GL}_2(\overline{{\mathbb{F}}}_p)$ 皆源自精确预测的极小水平 $N(\bar\rho)$ 与权 $k(\bar\rho)$ 的尖点本征形式；其证明通过把 $\bar\rho$ 提升为特征零相容族、在多素数间切换并用模性提升与降水平对水平及权作双向归纳。(2) **Sato–Tate 猜想**（由 Taylor、Clozel、Harris、Barnet-Lamb、Geraghty 等完成）证明对 ${\mathbb{Q}}$（乃至全实域）上无复乘的椭圆曲线 $E$，归一化 Frobenius 迹 $\cos\theta_p \coloneqq a_p/(2\sqrt{p}) \in [-1, 1]$ 在 $\theta_p \in [0, \pi]$ 上按测度 $\frac{2}{\pi}\sin^2\theta\,\mathrm{d}\theta$ 等分布；核心步骤是借助潜在自守性与高维 $\mathrm{GL}_n$ 补丁法确立按幺正方式归一化的对称幂 $L$-函数 $L(\operatorname{Sym}^m E, s+m/2)$（$m\ge1$） 在 $\operatorname{Re}(s) \ge 1$ 上的解析非零性。

## 15.2 BSD 猜想、Gross–Zagier 公式与 Kolyvagin Euler 系统

由模性定理，对 ${\mathbb{Q}}$ 上任意导子为 $N$ 的椭圆曲线 $E$，其 Hasse–Weil $L$-函数 $L(E, s) = \sum_{n=1}^\infty a_n n^{-s} = \prod_p L_p(p^{-s})^{-1}$（$\operatorname{Re}(s) > 3/2$）可延拓为整函数，且完备化函数 $\Lambda(E, s) \coloneqq (\sqrt{N}/(2\pi))^s \Gamma(s) L(E, s)$ 满足函数方程

$$
\Lambda(E, s) = w_E\, \Lambda(E, 2 - s), \qquad w_E \in \{+1, -1\}. \tag{15.3}
$$

由此，中心点 $s = 1$ 处解析阶 $r_{\mathrm{an}} \coloneqq \operatorname{ord}_{s=1} L(E, s)$ 与函数方程符号满足奇偶关系 $(-1)^{r_{\mathrm{an}}} = w_E$。

### 15.2.1 Birch–Swinnerton-Dyer 精确定量猜想与局部 Tamagawa 因子

取 $E/{\mathbb{Q}}$ 的全局极小 Weierstrass 模型 $y^2 + a_1 xy + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6$，其全局极小不变微分为 $\omega_E \coloneqq \frac{\mathrm{d} x}{2y + a_1 x + a_3}$。定义**实周期**（real period）为在整个实轨迹（包含全部连通分支）上的积分 $\Omega_E \coloneqq \int_{E({\mathbb{R}})} |\omega_E| = c_\infty \omega_+$，其中 $\omega_+ > 0$ 为单位连通分支 $E({\mathbb{R}})^0$ 的基本实周期，当 $\Delta < 0$ 时 $c_\infty = 1$，当 $\Delta > 0$ 时 $c_\infty = 2$。沿用第 14 章的 Néron–Tate 典范高度并取二倍规范化 $\widehat{h}(P) \coloneqq 2\widehat{h}_{(O)}(P) = \lim_{k\to\infty} 4^{-k} h(x(2^k P))$（使对称双线性配对为 $\langle P, Q \rangle \coloneqq \frac{1}{2}(\widehat{h}(P+Q) - \widehat{h}(P) - \widehat{h}(Q))$ 且 $\langle P, P \rangle = \widehat{h}(P)$）。若 $P_1, \dots, P_r$ 为自由商群 $E({\mathbb{Q}})/E({\mathbb{Q}})_{\mathrm{tors}}$ 的一组 ${\mathbb{Z}}$-基（$r = r_{\mathrm{alg}} \coloneqq \operatorname{rank}_{\mathbb{Z}} E({\mathbb{Q}})$），定义**椭圆曲线调节子**（elliptic regulator）$\mathrm{Reg}_E \coloneqq \det(\langle P_i, P_j \rangle)_{1\le i,j\le r}$（$r = 0$ 时约定 $\mathrm{Reg}_E = 1$）。

> [!NOTE] 定义 15.5（局部 Tamagawa 因子与 BSD 精确定量猜想）
> 对每个素数 $p$，记 $E^0({\mathbb{Q}}_p) \subseteq E({\mathbb{Q}}_p)$ 为模 $p$ 约化落入极小模型光滑轨迹上的点构成的子群，定义 $p$ 处的**局部 Tamagawa 因子**（Tamagawa number）为有限指数
>
> $$
> c_p \coloneqq \bigl[E({\mathbb{Q}}_p) : E^0({\mathbb{Q}}_p)\bigr] = \#\Phi_p({\mathbb{F}}_p),
> $$
>
>   其中 $\Phi_p$ 为 $E$ 的 Néron 模型在 ${\mathbb{F}}_p$ 上特殊纤维的连通分支群（良约化时 $c_p = 1$）。
>
>   **Birch–Swinnerton-Dyer（BSD）猜想**断言：
>
> 1. **（弱 BSD / 秩等式）** $r_{\mathrm{an}} = \operatorname{ord}_{s=1} L(E, s) = \operatorname{rank}_{\mathbb{Z}} E({\mathbb{Q}}) = r_{\mathrm{alg}}$；
> 2. **（强 BSD / 首项精确定量公式）** Tate–Shafarevich 群 $\mathrm{III}(E/{\mathbb{Q}})$ 有限，且 Taylor 展开首项系数满足
>
> $$
> \frac{L^{(r)}(E, 1)}{r!}
>       = \frac{\Omega_E \cdot \mathrm{Reg}_E \cdot \bigl(\prod_{p \mid N} c_p\bigr) \cdot |\mathrm{III}(E/{\mathbb{Q}})|}{|E({\mathbb{Q}})_{\mathrm{tors}}|^2}. \tag{15.4}
> $$

从测度论看，公式 (15.4) 具有清晰的局部–整体结构：在良素数 $p$ 处 $\int_{E({\mathbb{Q}}_p)} |\omega_E|_p = \#\widetilde{E}({\mathbb{F}}_p)/p = L_p(p^{-1})$，在坏素数处该积分恰为 $c_p \cdot \#\widetilde{E}^{\mathrm{ns}}({\mathbb{F}}_p)/p = c_p L_p(p^{-1})$，因而 $\Omega_E\prod_{p\mid N}c_p$ 记录了用局部 Euler 因子归一化后的体积。BSD 猜想预言，中心首项再除以这组体积和 $\mathrm{Reg}_E$ 后，所得有理数为 $|\mathrm{III}|/|E({\mathbb{Q}})_{\mathrm{tors}}|^2$。

> [!IMPORTANT] 命题 15.6（Tate–Néron 局部 Tamagawa 因子与 Cassels 同源不变性）
> 1. 若极小模型在坏素数 $p$ 处具乘性约化（Kodaira 型 $\mathrm{I}_n$，$n = v_p(\Delta) \ge 1$）：当切线在 ${\mathbb{F}}_p$ 上分裂（**分裂乘性约化**，$a_p = +1$）时，分支群 $\Phi_p({\mathbb{F}}_p) \cong {\mathbb{Z}}/n{\mathbb{Z}}$，故 $c_p = n$；当切线在 ${\mathbb{F}}_{p^2}$ 上方分裂（**非分裂乘性约化**，$a_p = -1$）时，$c_p = 2$（若 $2 \mid n$）或 $c_p = 1$（若 $2 \nmid n$）。加性约化（$a_p = 0$）时 $c_p \le 4$，具体为 $\mathrm{II}$ 型 $c_p = 1$、$\mathrm{III}$ 型 $c_p = 2$、$\mathrm{IV}$ 型 $c_p \in \{1, 3\}$、$\mathrm{I}_n^*$ 型 $c_p \in \{1, 2, 4\}$。
> 2. **（Cassels 同源不变性）** 若 $\psi\colon E_1 \to E_2$ 为 ${\mathbb{Q}}$-同源，则 $L(E_1, s) = L(E_2, s)$，且精确定量 BSD 公式 (15.4) 对 $E_1$ 成立当且仅当对 $E_2$ 成立。

**证明要点.** (1) 乘性约化情形由 Tate $p$-进曲线一致化直接读出：对分裂乘性约化，$E({\mathbb{Q}}_p) \cong {\mathbb{Q}}_p^\times / q_E^{{\mathbb{Z}}}$ 且 $v_p(q_E) = n = v_p(\Delta)$；子群 $E^0({\mathbb{Q}}_p)$ 对应单位群 ${\mathbb{Z}}_p^\times$，于是赋值映射诱导同构 $E({\mathbb{Q}}_p)/E^0({\mathbb{Q}}_p) \cong {\mathbb{Z}}/n{\mathbb{Z}}$，得 $c_p = n$。非分裂情形为未分歧二次扭曲，Galois 群 $\operatorname{Gal}({\mathbb{Q}}_{p^2}/{\mathbb{Q}}_p)$ 在分支群 ${\mathbb{Z}}/n{\mathbb{Z}}$ 上以取负作用，不动点子群阶恰为 $\gcd(2, n)$。加性情形由 Tate 算法逐次爆破奇点读出分支群与 Frobenius 作用即可。

  (2) 同源诱导 Tate 模有理同构 $V_\ell E_1 \cong V_\ell E_2$，故 $L$-函数相等且 $\operatorname{rank} E_1({\mathbb{Q}}) = \operatorname{rank} E_2({\mathbb{Q}})$。设 $\hat\psi\colon E_2 \to E_1$ 为对偶同源。考察 $\psi$ 诱导的 Mordell–Weil 群、$\mathrm{III}$ 群与局部群上的正合列（蛇引理），再结合 Poitou–Tate 局部–整体对偶与微分拉回常数 $\psi^*\omega_{E_2} = \alpha \omega_{E_1}$，可证由 $\Omega_E \cdot \mathrm{Reg}_E \cdot \prod_p c_p \cdot |\mathrm{III}| / |E({\mathbb{Q}})_{\mathrm{tors}}|^2$ 构成的整体比值在同源下各项缩放因子精确相消，两条同源曲线相应表达式之比为 $1$。 $\blacksquare$

#### 例 15.7（导子 $11$ 同源族与秩 $0, 1, 2$ 典范曲线）

  考察三条经典极小曲线及一对 $5$-同源曲线的 BSD 数值结构（精确数值检验见第 15.4 节数值实验）：

1. **导子 $11$ 同源族（秩 $0$）**：模曲线 $X_0(11)$ 对应曲线 $11\mathrm{a}1\colon y^2 + y = x^3 - x^2 - 10x - 20$，其 $\Delta = -11^5$（分裂乘性 $\mathrm{I}_5$），故 $c_{11} = 5$，$|E({\mathbb{Q}})_{\mathrm{tors}}| = 5$，$\Omega_{11\mathrm{a}1} \approx 1.269209$，且 $L(E, 1)/\Omega_{11\mathrm{a}1} = \frac{1}{5} = \frac{5 \cdot 1}{5^2}$。与其 $5$-同源的曲线 $11\mathrm{a}3\colon y^2 + y = x^3 - x^2$（第 3 章算例）则有 $\Delta = -11$（$\mathrm{I}_1$），故 $c_{11} = 1$、$|E({\mathbb{Q}})_{\mathrm{tors}}| = 5$、$\Omega_{11\mathrm{a}3} = 5\Omega_{11\mathrm{a}1} \approx 6.346047$，$L(E, 1)/\Omega_{11\mathrm{a}3} = \frac{1}{25} = \frac{1 \cdot 1}{5^2}$。两者单个因子 $\Omega_E, c_{11}$ 均改变 $5$ 倍，而 BSD 右端完全不变，直观见证 Cassels 同源不变性。
2. **最小秩 $1$ 曲线 $37\mathrm{a}1$**：$y^2 + y = x^3 - x$，$\Delta = 37$（非分裂乘性 $\mathrm{I}_1$，$a_{37} = -1$，$w_E = -1$），故 $c_{37} = 1$，$|E({\mathbb{Q}})_{\mathrm{tors}}| = 1$，$E({\mathbb{Q}}) = {\mathbb{Z}}\cdot(0,0)$；实轨迹有两支（$\Omega_E \approx 5.986917$），$\widehat{h}((0,0)) \approx 0.05111141$，与 $L'(E, 1)/\Omega_E$ 吻合（按 BSD 公式预测 $|\mathrm{III}| = 1$）。
3. **最小秩 $2$ 曲线 $389\mathrm{a}1$**：$y^2 + y = x^3 + x^2 - 2x$，$\Delta = 389$（分裂乘性 $\mathrm{I}_1$，$a_{389} = +1$，$w_E = +1$），$c_{389} = 1$，$|E({\mathbb{Q}})_{\mathrm{tors}}| = 1$，生成元 $P_1 = (-1, 1)$ 与 $P_2 = (0, 0)$ 的调节子 $\mathrm{Reg}_E \approx 0.15246018$，实周期 $\Omega_E \approx 4.980425$，数值上得到 $\frac{1}{2}L''(E, 1)/(\Omega_E \mathrm{Reg}_E) \approx 1$。

### 15.2.2 Heegner 点、Gross–Zagier 公式与 Kolyvagin Euler 系统

由模性定理，每条导子为 $N$ 的椭圆曲线 $E/{\mathbb{Q}}$ 皆容许非恒定**模参数化**（modular parametrization）$\phi\colon X_0(N) \to E$（约定 $\phi(\infty)=O$，取强 Weil 曲线使 $\phi$ 不经由非平凡同源分解）。选取判别式 $D < -4$ 的虚二次域 $K = {\mathbb{Q}}(\sqrt{D})$ 满足 **Heegner 条件**（Heegner hypothesis）：$N$ 的每个素因子均在 $K$ 中分裂。于是存在理想 $\mathcal{N} \subset {\mathcal{O}}_K$ 使 ${\mathcal{O}}_K/\mathcal{N} \cong {\mathbb{Z}}/N{\mathbb{Z}}$。对每个与 $N$ 互素的正整数 $n$，记 ${\mathcal{O}}_n \coloneqq {\mathbb{Z}} + n{\mathcal{O}}_K$ 为导子 $n$ 的序，令 $\mathcal{N}_n \coloneqq \mathcal{N} \cap {\mathcal{O}}_n$，则复同源 ${\mathbb{C}}/{\mathcal{O}}_n \to {\mathbb{C}}/\mathcal{N}_n^{-1}$ 具循环 $N$-核，从而定义模曲线上的复乘点 $x_n \in X_0(N)(H_n)$（由复乘类域论，该点定义在导子 $n$ 的环类域 $H_n/K$ 上）。经由模参数化得 $y_n \coloneqq \phi(x_n) \in E(H_n)$；特别地，当 $n = 1$（$H_1$ 为 $K$ 的 Hilbert 类域）时，作迹得 **Heegner 点**（Heegner point）

$$
P_K \coloneqq \operatorname{Tr}_{H_1/K}(y_1) = \sum_{\sigma \in \operatorname{Gal}(H_1/K)} \sigma(y_1) \in E(K).
$$

在 $K$ 上基变换后的 $L$-函数按二次特征 $\chi_D$ 分解为 $L(E/K, s) = L(E/{\mathbb{Q}}, s)\, L(E^D/{\mathbb{Q}}, s)$，其中 $E^D$ 为 $E$ 的二次扭曲；由 Heegner 条件可算出函数方程符号 $w_{E/K} = -1$，故恒有 $L(E/K, 1) = 0$。

> [!IMPORTANT] 定理 15.8（Gross–Zagier 高度–导数公式）
> 设 $E/{\mathbb{Q}}$ 导子为 $N$，$f \in S_2(\Gamma_0(N))$ 为对应规范化新形式，$\phi\colon X_0(N) \to E$ 为强模参数化，虚二次域 $K$（判别式 $D < -4$，$u_K \coloneqq |{\mathcal{O}}_K^\times|/2 = 1$）满足 Heegner 条件。则
>
> $$
> L'(E/K, 1)
>     = \frac{8\pi^2 (f, f)_{\Gamma_0(N)}}{\sqrt{|D|}} \cdot \frac{\widehat{h}_K(P_K)}{\deg(\phi)}, \tag{15.5}
> $$
>
>   其中 $(f, f)_{\Gamma_0(N)} = \iint_{\Gamma_0(N)\backslash\mathfrak{H}} |f(z)|^2\,\mathrm{d} x\,\mathrm{d} y$ 为 Petersson 内积，$\widehat{h}_K(P_K) \coloneqq [K:{\mathbb{Q}}]\widehat{h}(P_K)$ 为 $K$ 上相对 Néron–Tate 高度。特别地，$L'(E/K, 1) \ne 0$ 当且仅当 Heegner 点 $P_K \in E(K)$ 为无限阶点。

Gross–Zagier 公式的证明通过把等式两端都分解为全纯核函数（Poincaré 级数与 Rankin–Selberg 卷积）的 Fourier 系数，再与 Arakelov 算术曲面 $X_0(N)$ 上复乘除子的有限位交数（Gross 局部交数公式）和无穷位 Green 函数值逐项比对而得。将公式 (15.5) 与 Kolyvagin 的上同调 Euler 系统合流，便获得了 BSD 猜想迄今最强的无条件结果。

> [!IMPORTANT] 定理 15.9（Kolyvagin Euler 系统与解析秩 $\le 1$ 的 BSD 定理）
> 1. **（Kolyvagin 定理）** 若在满足 Heegner 条件的虚二次域 $K$ 上，Heegner 点 $P_K \in E(K)$ 具有无限阶，则 $\operatorname{rank}_{\mathbb{Z}} E(K) = 1$ 且 $|\mathrm{III}(E/K)| < \infty$。
> 2. **（解析秩 $\le 1$ 情形的 BSD）** 对 ${\mathbb{Q}}$ 上任意椭圆曲线 $E$，若 $r_{\mathrm{an}}(E/{\mathbb{Q}}) \in \{0, 1\}$，则必有 $r_{\mathrm{alg}}(E/{\mathbb{Q}}) = r_{\mathrm{an}}(E/{\mathbb{Q}})$ 且 $|\mathrm{III}(E/{\mathbb{Q}})| < \infty$。

**证明要点.** (1) 先说明 $E[M](H_n)=0$ 时的下降机制。固定大素数幂 $M = p^k$，称不整除 $NDp$ 且在 $K$ 中惰性的素数 $\ell$ 为 **Kolyvagin 素数**，若 $M \mid (\ell + 1)$ 且 $M \mid a_\ell$。对无平方因子的 Kolyvagin 素数乘积 $n$，环类域塔 $H_n/H_1$ 具循环局部 Galois 群 $G_\ell \coloneqq \operatorname{Gal}(H_\ell/H_1) = \langle\sigma_\ell\rangle$（阶 $\ell+1$），且对 $\ell\nmid n$，Heegner 点满足 **Euler 系统相容关系**：

$$
\operatorname{Tr}_{H_{n\ell}/H_n}(y_{n\ell}) = a_\ell\, y_n,
    \qquad y_{n\ell} \equiv \operatorname{Frob}_{\ell}(y_n) \pmod{\lambda}
$$

  （其中 $\lambda\mid\ell$ 为 $H_{n\ell}$ 中素理想，$\operatorname{Frob}_\ell$ 表示约化后的 $\ell$ 次幂 Frobenius）。定义 Kolyvagin 导数算子 $D_\ell \coloneqq \sum_{i=1}^\ell i\,\sigma_\ell^i \in {\mathbb{Z}}[G_\ell]$ 与 $D_n \coloneqq \prod_{\ell \mid n} D_\ell$。由 $(\sigma_\ell - 1) D_\ell = (\ell + 1) - \operatorname{Tr}_{G_\ell}$ 及 $M \mid (\ell + 1, a_\ell)$，任取 $\operatorname{Gal}(H_1/K)$ 在 $\operatorname{Gal}(H_n/K)$ 中的陪集代表集 $S$，易验证 $P_n \coloneqq \sum_{\tau \in S} \tau(D_n y_n) \in E(H_n)$ 模 $M E(H_n)$ 与 $S$ 无关且在 $\operatorname{Gal}(H_n/K)$ 下不变。经 Kummer 序列与通胀–限制同构，每个 $P_n$ 诱导出全局上同调类 $c(n) \in H^1(K, E[M])$，它在 $\ell \nmid n$ 处局部落入 Kummer 像内，而在 $\ell \mid n$ 处的奇异投影由前一层 $c(n/\ell)$ 的局部值精确决定。

  任取 Selmer 类 $s \in \mathrm{Sel}^{(M)}(E/K)$。由局部 Tate 对偶与类域论 Brauer 群互反律，对任意 $n$ 均有 $\sum_{v} \operatorname{inv}_v \langle s, c(n) \rangle_v = 0$，且仅 $v \mid n$ 处可非零。当 $P_K$ 无限阶时，对固定 $p$ 和充分大的 $k$ 有 $c(1)\ne0$。利用 Chebotarev 密度定理选取辅助素数，并在复共轭的两个特征空间中比较局部限制，可控制 Selmer 群中超出 Heegner 点生成部分的指数。完整的 Euler 系统下降还要处理例外素数和扭点带来的核；其结论是 $E(K)$ 的秩为 $1$，$\mathrm{III}(E/K)$ 的每个 $p$-准素部分有限，且除有限多个 $p$ 外均为零。

  (2) 利用非零二次扭曲存在性定理（Bump–Friedberg–Hoffstein 与 Murty–Murty）：当 $r_{\mathrm{an}}(E/{\mathbb{Q}}) = 0$（即 $L(E, 1) \ne 0$）时，存在满足 Heegner 条件的虚二次域 $K$ 使 $\operatorname{ord}_{s=1} L(E^D/{\mathbb{Q}}, s) = 1$；当 $r_{\mathrm{an}}(E/{\mathbb{Q}}) = 1$ 时，存在满足 Heegner 条件的 $K$ 使 $L(E^D/{\mathbb{Q}}, 1) \ne 0$。两种情形皆有 $L'(E/K, 1) \ne 0$。由定理 15.8 知 $P_K$ 无限阶，由 (1) 知 $\operatorname{rank} E(K) = 1$ 且 $|\mathrm{III}(E/K)| < \infty$。最后按复共轭在 $E(K) \otimes {\mathbb{Q}} = (E({\mathbb{Q}})\otimes{\mathbb{Q}}) \oplus (E^D({\mathbb{Q}})\otimes{\mathbb{Q}})$ 上的特征值 $\pm 1$（由 Atkin–Lehner 符号 $-w_E$ 决定 $P_K$ 落入哪一特征空间）拆解，即在 $r_{\mathrm{an}} = 0$ 时得 $\operatorname{rank} E({\mathbb{Q}}) = 0$、在 $r_{\mathrm{an}} = 1$ 时得 $\operatorname{rank} E({\mathbb{Q}}) = 1$，且 $|\mathrm{III}(E/{\mathbb{Q}})| < \infty$。 $\blacksquare$

> **注 15.10（Bhargava–Shankar 平均秩上界与正比例 BSD）**：
  对解析秩 $r_{\mathrm{an}} \ge 2$ 尚无一般性无条件 BSD 定理，但算术统计方面取得重大突破。将全部有理椭圆曲线 $E_{A,B}\colon y^2 = x^3 + Ax + B$ 取整系数代表，要求不存在同时满足 $\ell^4\mid A,\ \ell^6\mid B$ 的素数 $\ell$，按朴素高度 $\max(4|A|^3, 27B^2)$ 排序，Bhargava 与 Shankar 借几何数论（第 7 章格点计数与轨道参数化）把 $n$-Selmer 群（$n = 2, 3, 4, 5$）等价类对应为二元四次型、三元三次型、一对四元二次型及 $5\times 5$ 反对称矩阵的五元组的整轨道，精确算出平均阶 $\operatorname{Avg}_E |\mathrm{Sel}^{(n)}(E/{\mathbb{Q}})| = \sigma_1(n)$（依次为 $3, 4, 7, 6$）。由 $|\mathrm{Sel}^{(5)}| \ge 5^{r_{\mathrm{alg}}}$ 结合 Selmer 秩的奇偶分布和额外统计估计，可得有理椭圆曲线平均代数秩严格小于 $0.885$；再结合 $p$-进 BSD 逆定理（Skinner 与张伟的 $p$-进 Gross–Zagier/Kolyvagin 逆定理），证得超过 $66\%$ 的正比例有理椭圆曲线满足 BSD 秩等式。

## 15.3 Arakelov 几何与算术交截理论

在数域 $K$ 上，代数几何中的紧曲线模型对应 Dedekind 谱 $B \coloneqq \operatorname{Spec} {\mathcal{O}}_K$，但非紧的仿射谱缺少“无穷远点”，致使主除子的有限位度数之和 $\sum_{\mathfrak{p}} v_{\mathfrak{p}}(f)\log\operatorname{N}({\mathfrak{p}})$ 不为零。Arakelov 的洞见是将 $K$ 的全部阿基米德嵌入 $\sigma\colon K \hookrightarrow {\mathbb{C}}$ 并入底空间构成完备算术曲线 $\overline{B}$，把每个代数线丛装备上无穷位光滑 Hermite 度量，从而把第 1 章的绝对值乘积公式升格为严密的算术交截理论。

### 15.3.1 算术曲线完备化、Hermite 线丛与算术除子群

> [!NOTE] 定义 15.11（Hermite 线丛、算术度数与算术 Picard 群）
> 1. 设 $\mathcal{M}$ 为 $\operatorname{Spec} {\mathcal{O}}_K$ 上的秩 $1$ 局部自由层（分式理想），为每个嵌入 $\sigma\colon K \hookrightarrow {\mathbb{C}}$ 赋予复共轭不变的 Hermite 范数 $\|\cdot\|_\sigma$ 于 $\mathcal{M}\otimes_{{\mathcal{O}}_K,\sigma}{\mathbb{C}}$，称二元组 $\overline{\mathcal{M}} = (\mathcal{M}, \{\|\cdot\|_\sigma\})$ 为 **Hermite 线丛**（Hermitian line bundle）。任取非零截面 $s \in \mathcal{M}\setminus\{0\}$，定义其**算术度数**（arithmetic degree）为
>
> $$
> \widehat{\deg}(\overline{\mathcal{M}})
>       \coloneqq \log\#(\mathcal{M}/{\mathcal{O}}_K s)
>       - \sum_{\sigma\colon K \hookrightarrow {\mathbb{C}}} \log\|s\|_\sigma. \tag{15.6}
> $$
>
>     若将 $s$ 换为 $a s$（$a \in K^\times$），由乘积公式 $\sum_{\mathfrak{p}} v_{\mathfrak{p}}(a)\log\operatorname{N}({\mathfrak{p}}) - \sum_\sigma \log|\sigma(a)| = 0$，算术度数严格不依赖截面选取。
> 2. 设 $\pi\colon \mathcal{X} \to \operatorname{Spec} {\mathcal{O}}_K$ 为射影平坦 ${\mathcal{O}}_K$-概形（特别关注正则二维**算术曲面**）。赋予复解析空间 $\mathcal{X}({\mathbb{C}}) = \bigsqcup_\sigma \mathcal{X}_\sigma({\mathbb{C}})$ 上带复共轭 $F_\infty$-不变光滑 Hermite 度量的线丛 $\overline{\mathcal{L}} = (\mathcal{L}, \|\cdot\|)$ 的等距同构类在张量积下构成**算术 Picard 群**（arithmetic Picard group）$\widehat{\operatorname{Pic}}(\mathcal{X})$，满足正合列
>
> $$
> \Gamma(\mathcal{X}, {\mathcal{O}}_{\mathcal{X}}^\times)
>       \longrightarrow C^\infty(\mathcal{X}({\mathbb{C}}), {\mathbb{R}})^{F_\infty}
>       \longrightarrow \widehat{\operatorname{Pic}}(\mathcal{X})
>       \longrightarrow \operatorname{Pic}(\mathcal{X}) \longrightarrow 0, \tag{15.7}
> $$
>
>     其中左态射送 $u \mapsto (-\log|u|_\sigma)_\sigma$，中间态射送 $\phi \mapsto ({\mathcal{O}}_{\mathcal{X}}, e^{-\phi}|\cdot|)$，右态射遗忘度量。
> 3. 在亏格 $g \ge 1$ 的正则算术曲面 $\mathcal{X} \to \operatorname{Spec} {\mathcal{O}}_K$ 上，对每个无穷位 $\sigma$ 固定**Arakelov 规范体积形式** $\mu_\sigma \coloneqq \frac{i}{2g}\sum_{j=1}^g \omega_j \wedge \bar\omega_j$（其中 $\{\omega_j\}$ 为 $H^0(\mathcal{X}_\sigma({\mathbb{C}}), \Omega^1)$ 关于内积 $\frac{i}{2}\int \alpha\wedge\bar\beta$ 的规范正交基）。对任意除子 $D$，存在唯一的**容许 Green 函数**（admissible Green function）$g_{D,\sigma}\colon \mathcal{X}_\sigma({\mathbb{C}})\setminus\operatorname{supp}(D_\sigma) \to {\mathbb{R}}$，它在 $D_\sigma$ 处具 $-\log|z|^2$ 型对数奇点，满足流方程与归一化条件
>
> $$
> \frac{i}{2\pi}\partial\bar\partial g_{D,\sigma} + \delta_{D_\sigma}
>       = (\deg D_\sigma)\,\mu_\sigma,
>       \qquad \int_{\mathcal{X}_\sigma({\mathbb{C}})} g_{D,\sigma}\,\mu_\sigma = 0. \tag{15.8}
> $$
>
>     固定均值为零即选定了一个标准 Green 函数。构造容许算术除子群时还须允许各无穷位加上与复共轭相容的常数，记所得算术除子为 $\widehat D=(D,\{g_{D,\sigma}+c_\sigma\})$。模去主算术除子 $\widehat{\operatorname{div}}(f)=(\operatorname{div}(f),\{-\log|\sigma(f)|^2\})$ 后得到容许算术类群 $\widehat{\operatorname{Pic}}_{\mathrm{Ar}}(\mathcal X)\subseteq\widehat{\operatorname{Pic}}(\mathcal X)$。

### 15.3.2 算术交截配对、算术 Riemann–Roch 与 Hodge 指标定理

> [!IMPORTANT] 定理 15.12（Arakelov 算术交截与高维 Gillet–Soulé 算术度数）
> 1. 在正则算术曲面 $\mathcal{X} \to \operatorname{Spec} {\mathcal{O}}_K$ 上，存在唯一的对称双线性配对 $\langle\cdot, \cdot\rangle\colon \widehat{\operatorname{Pic}}(\mathcal{X}) \times \widehat{\operatorname{Pic}}(\mathcal{X}) \to {\mathbb{R}}$，使任意两个无公共分支的算术除子 $\widehat{D}_1 = (D_1, g_1)$ 与 $\widehat{D}_2 = (D_2, g_2)$ 满足
>
> $$
> \langle \widehat{D}_1, \widehat{D}_2 \rangle
>       = \sum_{{\mathfrak{p}} \ne (0)} (D_1 \cdot D_2)_{\mathfrak{p}} \log\operatorname{N}({\mathfrak{p}})
>       + \frac{1}{2}\sum_{\sigma\colon K\hookrightarrow{\mathbb{C}}} \left[g_{1,\sigma}(D_{2,\sigma})+
>       \int_{\mathcal X_\sigma({\mathbb{C}})}g_{2,\sigma}\,\omega_{1,\sigma}\right], \tag{15.9}
> $$
>
>     其中 $(D_1 \cdot D_2)_{\mathfrak{p}}$ 为有限纤维上的经典局部交数，$g_{1,\sigma}(D_{2,\sigma})$ 为 $g_{1,\sigma}$ 在零维复循环 $D_{2,\sigma}$ 上的线性求值，$\omega_{1,\sigma}=\frac{i}{2\pi}\partial\bar\partial g_{1,\sigma}+\delta_{D_{1,\sigma}}$ 是光滑曲率形式。两者均取零均值的容许 Green 函数时，积分项为零。
> 2. **（高维 Gillet–Soulé 递推算术度数）** 设 $\mathcal{X}$ 为 $n$ 维射影平坦 ${\mathbb{Z}}$-概形，$\overline{\mathcal{L}}_1, \dots, \overline{\mathcal{L}}_n \in \widehat{\operatorname{Pic}}(\mathcal{X})$。对 $0 \le d \le n$，存在唯一关于 $\overline{\mathcal{L}}_j$ 对称多重线性的映射 $\widehat{\deg}(\widehat{c}_1(\overline{\mathcal{L}}_1)\cdots\widehat{c}_1(\overline{\mathcal{L}}_d)\mid \cdot)\colon Z_d(\mathcal{X}) \to {\mathbb{R}}$，由零维闭点 $\widehat{\deg}(z) = \log\#\kappa(z)$ 与递推关系（对任意 $d$ 维整闭子概形 $Z$ 及 $\mathcal{L}_d^{\otimes m}|_Z$ 的非零有理截面 $s$）
>
> $$
> \begin{aligned}
> m\,\widehat{\deg}\bigl(\widehat{c}_1(\overline{\mathcal{L}}_1)\cdots\widehat{c}_1(\overline{\mathcal{L}}_d)\mid Z\bigr)
>       &= \widehat{\deg}\bigl(\widehat{c}_1(\overline{\mathcal{L}}_1)\cdots\widehat{c}_1(\overline{\mathcal{L}}_{d-1})\mid \operatorname{div}(s)\bigr) \\
>       &\quad + \int_{Z({\mathbb{C}})} (-\log\|s\|)\, c_1(\overline{\mathcal{L}}_1)\wedge\cdots\wedge c_1(\overline{\mathcal{L}}_{d-1})
> \end{aligned}
> $$
>
>     唯一确定（其中 $c_1(\overline{\mathcal{L}}) = \frac{i}{2\pi}\partial\bar\partial(-\log\|s\|^2)$ 为曲率 $(1,1)$-形式，此处 $s$ 取局部无零标架）。特别地，对一般纤维上的 $d$ 维子簇 $Z_{\mathbb{Q}} \subset \mathcal{X}_{\mathbb{Q}}$（Zariski 闭包记为 $Z$），若 $\mathcal L_{\mathbb{Q}}$ 丰富，其**算术高度**
>
> $$
> h_{\overline{\mathcal{L}}}(Z_{\mathbb{Q}})
>       \coloneqq \frac{\widehat{\deg}\bigl(\widehat{c}_1(\overline{\mathcal{L}})^{d+1}\mid Z\bigr)}{(d + 1)\,\deg_{\mathcal{L}_{\mathbb{Q}}}(Z_{\mathbb{Q}})}
> $$
>
>     在零维点处严格化为第 14 章 Weil 高度的精确代表元，并在 Abel 簇上对称丰富线丛取所有位的典范度量（满足 $[2]^*\overline L\simeq\overline L^{\otimes4}$ 的等距同构）时，所得点高度为 Néron–Tate 典范高度。

**证明要点.** 核心在于验证配对 (15.9) 对主算术除子 $\widehat{\operatorname{div}}(f)$ 恒为零从而下降到 $\widehat{\operatorname{Pic}}(\mathcal{X})$。设 $D$ 为水平整曲线（即闭点 $P \in \mathcal{X}_K({\overline{\mathbb{Q}}})$ 的 Zariski 闭包，设 $P \in \mathcal{X}_K(K)$ 简化记号），且 $f$ 在 $D$ 的泛点处既无零点也无极点。将主算术除子放在配对的第一项，其曲率形式为零。一方面，由有限位交数的局部定义，$(D \cdot \operatorname{div}(f))_{\mathfrak{p}} = v_{\mathfrak{p}}(f(P))$；另一方面，无穷位处 $-\frac{1}{2}\log|\sigma(f(P))|^2 = -\log|\sigma(f(P))|$。两者相加恰为

$$
\sum_{\mathfrak{p}} v_{\mathfrak{p}}(f(P))\log\operatorname{N}({\mathfrak{p}}) - \sum_\sigma \log|\sigma(f(P))| = 0,
$$

  恰好由数域 $K$ 上的乘积公式精确抵消。若 $D$ 为垂直有限纤维分量 $F_{\mathfrak{p}}$，则有限位交数之和 $(F_{\mathfrak{p}} \cdot \operatorname{div}(f))_{\mathfrak{p}} = 0$ 而无穷位无贡献；至于对称性，在复纤维上由 Green 恒等式可知交换两个除子后求值项与积分项之和不变。对零均值的容许 Green 函数，这简化为 $g_{1,\sigma}(D_{2,\sigma}) = g_{2,\sigma}(D_{1,\sigma})$。高维递推的对称性与良定性类似，利用 Deligne 配对与 Poincaré–Lelong 方程 $\frac{i}{2\pi}\partial\bar\partial(-\log\|s\|^2) = c_1(\overline{\mathcal{L}}) - \delta_{\operatorname{div}(s)}$ 对维数 $d$ 归纳即得。 $\blacksquare$

#### 例 15.13（射影直线 ${\mathbb{P}}^1_{\mathbb{Z}}$ 上 Fubini–Study 线丛的算术自交）

  在 $\mathcal{X} = {\mathbb{P}}^1_{\mathbb{Z}}$ 上为 ${\mathcal{O}}(1)$ 赋予 Fubini–Study 度量：对线性型 $s_f = a_0 X_0 + a_1 X_1$，令 $\|s_f\|([x_0 : x_1]) \coloneqq |a_0 x_0 + a_1 x_1| / \sqrt{|x_0|^2 + |x_1|^2}$。取截面 $s = X_0$，其零除子为水平截面 $H_0 = \{[0 : 1]\} \cong \operatorname{Spec}{\mathbb{Z}}$。按定理 15.12(2) 递推：在 $H_0$ 上取非零截面 $X_1$，其范数 $\|X_1\|([0:1]) = 1$ 且无有限素因子，故 $\widehat{\deg}(\overline{{\mathcal{O}}}(1)|_{H_0}) = 0$。在仿射图卡 $z = x_1/x_0 \in {\mathbb{C}}$ 上，有 $-\log\|X_0\| = \frac{1}{2}\log(1 + |z|^2)$ 与曲率形式 $c_1(\overline{{\mathcal{O}}}(1)) = \frac{i}{2\pi}\frac{\mathrm{d} z \wedge \mathrm{d}\bar z}{(1 + |z|^2)^2}$。化为极坐标算得

$$
\widehat{\deg}\bigl(\widehat{c}_1(\overline{{\mathcal{O}}}(1))^2 \mid {\mathbb{P}}^1_{\mathbb{Z}}\bigr)
    = \int_0^\infty \frac{1}{2}\log(1 + r^2)\,\frac{2r\,\mathrm{d} r}{(1 + r^2)^2}
    = \frac{1}{2}\int_1^\infty \frac{\log u}{u^2}\,\mathrm{d} u = \frac{1}{2}.
$$

  由此立得 ${\mathbb{P}}^1_{\mathbb{Q}}$ 的 Fubini–Study 算术高度 $h_{\overline{{\mathcal{O}}}(1)}({\mathbb{P}}^1_{\mathbb{Q}}) = \frac{1}{2 \cdot 1}\cdot\frac{1}{2} = \frac{1}{4}$；而对既约有理点 $P = [a : b] \in {\mathbb{P}}^1({\mathbb{Q}})$（$\gcd(a,b)=1$），其闭包算术度数恰为 $\widehat{\deg}(\overline{{\mathcal{O}}}(1)|_{\overline{P}}) = \frac{1}{2}\log(a^2 + b^2)$，严格等于欧氏 $L^2$-对数高度。

> [!IMPORTANT] 定理 15.14（算术 Riemann–Roch、算术 Hodge 指标定理与算术 Miyaoka–Yau 猜想）
> 设 $\pi\colon \mathcal{X} \to \operatorname{Spec} {\mathcal{O}}_K$ 为亏格 $g \ge 1$ 的半稳定正则算术曲面，相对对偶化层 $\omega_{\mathcal{X}/{\mathcal{O}}_K}$ 配以容许 Arakelov 度量。对容许 Hermite 线丛 $\overline{\mathcal{L}}$，定义其**算术 Euler 示性数** $\chi_{\mathrm{Ar}}(\overline{\mathcal{L}}) \coloneqq \widehat{\deg}(\det R\pi_*\overline{\mathcal{L}})$（行列式上同调配 Faltings 度量，记 Faltings 局部奇异与解析不变量分别为 $\delta_{\mathrm{fin}}(\mathcal{X})$ 与 $\delta_\infty(\mathcal{X})$）。则：
>
> 1. **（Faltings 算术 Riemann–Roch 与 Noether 公式）**
>
> $$
> \begin{aligned}
> \chi_{\mathrm{Ar}}(\overline{\mathcal{L}})
>       &= \frac{1}{2}\bigl\langle \overline{\mathcal{L}},\, \overline{\mathcal{L}} \otimes \overline{\omega}_{\mathcal{X}/{\mathcal{O}}_K}^{-1} \bigr\rangle
>       + \chi_{\mathrm{Ar}}(\overline{{\mathcal{O}}}_{\mathcal{X}}), \\
>       12\,\chi_{\mathrm{Ar}}(\overline{{\mathcal{O}}}_{\mathcal{X}})
>       &= \langle \overline{\omega}_{\mathcal{X}/{\mathcal{O}}_K},\, \overline{\omega}_{\mathcal{X}/{\mathcal{O}}_K} \rangle
>       + \delta_{\mathrm{fin}}(\mathcal{X}) + \delta_\infty(\mathcal{X})
>       - 4g[K:{\mathbb{Q}}]\log(2\pi).
> \end{aligned}
> $$
>
>     高维情形下，Gillet–Soulé 算术 Riemann–Roch 定理将其推广为 $\widehat{\deg}\bigl(\widehat{c}_1(\det R\pi_*\overline{\mathcal{E}})\bigr) = \widehat{\deg}\bigl(\pi_*[\widehat{\operatorname{ch}}(\overline{\mathcal{E}})\,\widehat{\operatorname{Td}}(\overline{T}_{\mathcal{X}/{\mathbb{Z}}})]\bigr) + \text{解析挠率修正项}$。
> 2. **（Faltings–Hriljac 算术 Hodge 指标定理）** 若容许算术除子 $\widehat{D}$ 在一般纤维上度数为 $0$ 且与每个垂直有限纤维分量正交，则
>
> $$
> \langle \widehat{D}, \widehat{D} \rangle
>       = -2[K:{\mathbb{Q}}]\,\widehat{h}_{\mathrm{NT}}(D_K) \le 0,
> $$
>
>     其中 $\widehat h_{\mathrm{NT}}$ 按 Jacobian 的对称 Theta 除子归一化。等号成立当且仅当 $D_K$ 在 $\mathrm{Jac}(\mathcal{X}_K)$ 中为挠类（等价于 $\widehat{D}$ 在 $\widehat{\operatorname{Pic}}(\mathcal{X})\otimes{\mathbb{Q}}$ 中为垂直无穷位常除子）。
> 3. **（算术 Bogomolov–Miyaoka–Yau 猜想）** 对亏格 $g \ge 2$ 的半稳定算术曲面，猜想存在仅依赖 $g$ 的常数使 $\langle \overline{\omega}_{\mathcal{X}/{\mathcal{O}}_K}, \overline{\omega}_{\mathcal{X}/{\mathcal{O}}_K} \rangle$ 受判别式与分歧项的线性界控制（类比复代数曲面不等式 $c_1^2 \le 3 c_2$）。该猜想与椭圆曲线 Szpiro 猜想及数论 $abc$ 猜想密切相关；而通过把 Hermite 线丛推广为高维 Hermite 向量丛并定义斜率 $\widehat{\mu}(\overline{\mathcal{E}}) \coloneqq \widehat{\deg}(\overline{\mathcal{E}})/\operatorname{rank}(\mathcal{E})$ 与 Harder–Narasimhan 滤过，Arakelov 度规直接构成了第 19 章算术张量几何的底层工具。

## 15.4 Iwasawa 理论、主猜想与数值实验

Iwasawa 理论的核心思想是“上升至无限塔以看清有限层”：与其孤立地研究单个底域 $K$ 的理想类群或 Selmer 群，不如将它们沿一条 ${\mathbb{Z}}_p$-扩张塔整体打包为一个完备局部环 $\Lambda$ 上的有限生成模，用结构定理刻画其渐近增长，再通过主猜想把其特征理想与 $p$-进 $L$-函数生成的理想联系起来。

### 15.4.1 分圆 ${\mathbb{Z}}_p$-扩张、Iwasawa 代数与增长定理

> [!NOTE] 定义 15.15（分圆 ${\mathbb{Z}}_p$-扩张与 Iwasawa 代数）
> 设 $p$ 为素数，$K$ 为数域。记 $\mu_{p^\infty}$ 为全部 $p$-幂次单位根。因 $\operatorname{Gal}({\mathbb{Q}}(\mu_{p^\infty})/{\mathbb{Q}}) \cong {\mathbb{Z}}_p^\times \cong \Delta \times {\mathbb{Z}}_p$（$p$ 奇时 $\Delta \cong ({\mathbb{Z}}/p{\mathbb{Z}})^\times$，$p=2$ 时 $\Delta \cong \{\pm 1\}$），在 $K(\mu_{p^\infty})$ 中存在唯一子域 $K_\infty = \bigcup_{n=0}^\infty K_n$ 使 $\Gamma \coloneqq \operatorname{Gal}(K_\infty/K) \cong {\mathbb{Z}}_p$（且 $[K_n : K] = p^n$），称 $K_\infty/K$ 为 $K$ 的**分圆 ${\mathbb{Z}}_p$-扩张**（cyclotomic ${\mathbb{Z}}_p$-extension）。定义**Iwasawa 代数**（Iwasawa algebra）为完备群环
>
> $$
> \Lambda \coloneqq {\mathbb{Z}}_p[[\Gamma]] \coloneqq \varprojlim_{n} {\mathbb{Z}}_p[\operatorname{Gal}(K_n/K)].
> $$
>
>   固定拓扑生成元 $\gamma \in \Gamma$，映射 $\gamma \mapsto 1 + T$ 诱导连续环同构 $\Lambda \cong {\mathbb{Z}}_p[[T]]$（完备二维正则局部唯一分解整环，极大理想为 ${\mathfrak{m}} = (p, T)$）。

> [!IMPORTANT] 定理 15.16（Weierstrass 预备定理与有限生成 $\Lambda$-模结构定理）
> 1. **（Weierstrass 预备定理）** 任意非零幂级数 $f(T) \in {\mathbb{Z}}_p[[T]]$ 可唯一分解为
>
> $$
> f(T) = p^\mu\, P(T)\, u(T),
> $$
>
>     其中 $\mu = \mu(f) \in {\mathbb{Z}}_{\ge 0}$，$u(T) \in {\mathbb{Z}}_p[[T]]^\times$ 为可逆元，$P(T) = T^\lambda + c_{\lambda-1}T^{\lambda-1} + \cdots + c_0 \in {\mathbb{Z}}_p[T]$（$p \mid c_i$）为**区分多项式**（distinguished polynomial），称 $\lambda(f) \coloneqq \deg P(T)$（完整证明见习题 15.4）。
> 2. **（$\Lambda$-模结构定理）** 对任意有限生成 $\Lambda$-模 $M$，存在唯一非负整数 $r$ 及有限个 $p$-幂与不可约区分多项式幂，使得存在**伪同构**（pseudo-isomorphism，即核与余核均为有限阿贝尔群的 $\Lambda$-同态）
>
> $$
> M \;\sim\; \Lambda^r \oplus \bigoplus_{i=1}^s \Lambda/(p^{\mu_i}) \oplus \bigoplus_{j=1}^t \Lambda/\bigl(f_j(T)^{e_j}\bigr).
> $$
>
>     当 $M$ 为 $\Lambda$-挠模（$r = 0$）时，定义其**特征理想**（characteristic ideal）$\mathrm{char}_\Lambda(M) \coloneqq \bigl(\prod_{i=1}^s p^{\mu_i}\prod_{j=1}^t f_j(T)^{e_j}\bigr) \subseteq \Lambda$，以及 **Iwasawa 不变量** $\mu(M) \coloneqq \sum_{i=1}^s \mu_i$ 与 $\lambda(M) \coloneqq \sum_{j=1}^t e_j \deg f_j$。

> [!IMPORTANT] 定理 15.17（Iwasawa 类群增长公式）
> 设 $K_\infty/K$ 为数域 $K$ 的任意 ${\mathbb{Z}}_p$-扩张，$A_n \coloneqq \operatorname{Cl}(K_n)[p^\infty]$ 为第 $n$ 层理想类群的 $p$-Sylow 子群，记 $|A_n| = p^{e_n}$。则存在仅依赖 $K_\infty/K$ 的整数 $\mu \ge 0,\ \lambda \ge 0,\ \nu \in {\mathbb{Z}}$，使对一切充分大的 $n$ 均有
>
> $$
> e_n = \mu\, p^n + \lambda\, n + \nu. \tag{15.10}
> $$
>
>   特别地，当 $K/{\mathbb{Q}}$ 为有限 Abel 扩张且 $K_\infty/K$ 为分圆 ${\mathbb{Z}}_p$-扩张时，**Ferrero–Washington 定理**断言 $\mu = 0$。

**证明.** 我们给出最核心情形——$K$ 上方仅有唯一素理想 ${\mathfrak{p}} \mid p$ 且 ${\mathfrak{p}}$ 在 $K_\infty/K$ 中完全分歧（例如 $K = {\mathbb{Q}}(\zeta_p)$ 及其分圆塔）——的完整证明。对每个 $n \ge 0$，令 $L_n$ 为 $K_n$ 的最大非分歧 Abel $p$-扩张（$p$-Hilbert 类域），记 $L_\infty \coloneqq \bigcup_{n\ge 0} L_n$ 与 $X \coloneqq \operatorname{Gal}(L_\infty/K_\infty)$。由整体类域论（第 10 章），$A_n \cong \operatorname{Gal}(L_n/K_n)$，且 $G \coloneqq \operatorname{Gal}(L_\infty/K)$ 借共轭作用赋予 $X$ 连续 $\Lambda$-模结构（$T \cdot x = \tilde\gamma x \tilde\gamma^{-1} - x$）。

  因唯一素理想 ${\mathfrak{p}}$ 在 $K_\infty/K$ 中完全分歧而 $L_\infty/K_\infty$ 处处非分歧，${\mathfrak{p}}$ 在 $G$ 中的惯性子群 $I$ 与 $X$ 平凡相交且满射到 $\Gamma = \operatorname{Gal}(K_\infty/K)$，从而 $G = X \rtimes I$ 且可取提升 $\tilde\gamma \in I$ 对应 $\gamma \in \Gamma$。对任意 $n \ge 0$，令 $\Gamma_n \coloneqq \operatorname{Gal}(K_\infty/K_n) = \overline{\langle\gamma^{p^n}\rangle}$ 并记 $\omega_n(T) \coloneqq (1 + T)^{p^n} - 1 \in \Lambda$。在子群 $G_n \coloneqq \operatorname{Gal}(L_\infty/K_n) = X \rtimes \overline{\langle\tilde\gamma^{p^n}\rangle}$ 中，换位子群恰为 $[G_n, G_n] = (\gamma^{p^n} - 1)X = \omega_n(T) X$；故 $L_\infty/K_n$ 的最大 Abel 子扩张对应的 Galois 群是 $(X/\omega_n X) \times \Gamma_n$。再因惯性群 $\overline{\langle\tilde\gamma^{p^n}\rangle}$ 精确刻画唯一分歧素理想的分歧部分，商掉该惯性群即得最大非分歧 Abel $p$-扩张的 Galois 群：

$$
A_n \cong \operatorname{Gal}(L_n/K_n) \cong X / \omega_n(T) X \qquad (\forall\, n \ge 0).
$$

  取 $n = 0$ 得 $X/TX \cong A_0$ 为有限群，故 $X/{\mathfrak{m}} X = X/(p, T)X$ 有限。由完备局部环 $\Lambda$ 上的拓扑 Nakayama 引理，可知 $X$ 为有限生成 $\Lambda$-模。又因 $X/TX$ 有限，在素理想 $(T)$ 处局部化并用 Nakayama 引理得 $X_{(T)}=0$，故 $X$ 必为 $\Lambda$-挠模。由定理 15.16(2)，存在伪同构 $X \sim E \coloneqq \bigoplus_{i=1}^s \Lambda/(p^{\mu_i}) \oplus \bigoplus_{j=1}^t \Lambda/(f_j^{e_j})$。

  现逐项计算 $|E/\omega_n E|$（令 $n$ 充分大）：

- 对项 $\Lambda/(p^m)$：因 $\omega_n(T)$ 为 $p^n$ 次区分多项式，Weierstrass 除法给出 $\Lambda/\omega_n\Lambda \cong {\mathbb{Z}}_p^{p^n}$，故 $\Lambda/(p^m, \omega_n) \cong ({\mathbb{Z}}/p^m{\mathbb{Z}})^{p^n}$，其 $p$-进阶指数恰为 $m\, p^n$。
- 对项 $\Lambda/(P)$（其中 $P = f_j^{e_j}$ 为 $d = e_j\deg f_j$ 次区分多项式）：由 Weierstrass 除法，$\Lambda/(P) \cong {\mathbb{Z}}_p^d$。记 $p^{n+1}$ 次分圆多项式 $\nu_{n+1, n}(T) \coloneqq \omega_{n+1}(T)/\omega_n(T) = \sum_{k=0}^{p-1}(1+T)^{k p^n}$。注意到在 $\Lambda/(P)$ 中 $T^d \in p\,\Lambda/(P)$；取 $n_0$ 使 $p^{n_0} > d$，则对一切 $n \ge n_0$，在 $\Lambda/(P)$ 中有 $T^{p^n} \in p{\mathfrak{m}}$ 从而 $\omega_n(T) = (1+T)^{p^n} - 1 \in p{\mathfrak{m}}$，故 $\nu_{n+1,n}(T) = \sum_{k=0}^{p-1}(1+\omega_n(T))^k \equiv p \pmod{p{\mathfrak{m}}}$。因此存在单位 $u_n \in (\Lambda/(P))^\times$ 使 $\nu_{n+1,n}(T) = p u_n$。只要 $\omega_n(T)$ 在 $\Lambda/(P)$ 中非零因子（否则 $A_n$ 将无限，已排除），短正合列立即给出

$$
\bigl|\Lambda/(P, \omega_{n+1})\bigr|
      = \bigl|\Lambda/(P, \omega_n)\bigr| \cdot \bigl|\Lambda/(P, p)\bigr|
      = p^d\,\bigl|\Lambda/(P, \omega_n)\bigr| \quad (n \ge n_0),
$$

    递推即得 $\operatorname{ord}_p |\Lambda/(P, \omega_n)| = d\, n + c_P$。

  累加全部直和项，得到 $\operatorname{ord}_p |E/\omega_n E| = \mu(X)\, p^n + \lambda(X)\, n + \nu_E$。最后检查伪同构 $0 \to K_1 \to X \to E \to K_2 \to 0$（$K_1, K_2$ 有限）：由蛇引理，$|X/\omega_n X|$ 与 $|E/\omega_n E|$ 之比仅依赖 $|K_i[\omega_n]|$ 与 $|K_i/\omega_n K_i|$；因 $K_1, K_2$ 有限且 $\omega_n \in {\mathfrak{m}}^n$ 当 $n \gg 0$ 时完全零化 $K_1, K_2$，此比值对充分大的 $n$ 稳定为常数，并入 $\nu$ 即证公式 (15.10)。（若 $K$ 上方存在多个素理想整除 $p$，只需对 $n \ge n_0$ 用所有 $p$ 上素理想的惯性群生成的子模 $Y \subset X$ 替换，满足 $A_n \cong X/\nu_{n, n_0} Y$，同套结构论证仍导出 (15.10)。） $\blacksquare$

### 15.4.2 分圆与椭圆曲线 Iwasawa 主猜想

Iwasawa 理论最核心的桥接在于把上述纯代数对象（类群或 Selmer 群的 $\Lambda$-特征理想）与纯解析对象（插值临界 $L$-值的 $p$-进 $L$-函数）严格等同起来。

> [!IMPORTANT] 定理 15.18（分圆与椭圆曲线 Iwasawa 主猜想）
> 1. **（Mazur–Wiles 分圆主猜想）** 设 $p$ 为奇素数，$K = {\mathbb{Q}}(\zeta_p)$，$K_\infty = {\mathbb{Q}}(\mu_{p^\infty})$，$\Delta = \operatorname{Gal}(K/{\mathbb{Q}})$，$\omega\colon \Delta \to {\mathbb{Z}}_p^\times$ 为 Teichmüller 特征（满足 $\omega(a) \equiv a \pmod p$）。记 $X_\infty = \varprojlim A_n$，按幂等元拆分为特征空间 $X_\infty = \bigoplus_{i=0}^{p-2} X_\infty^{(\omega^i)}$。对每个奇数 $i \in \{3, 5, \dots, p-2\}$，有理想等式
>
> $$
> \mathrm{char}_\Lambda\bigl(X_\infty^{(\omega^i)}\bigr)
>       = \bigl(G_p(T, \omega^{1-i})\bigr), \tag{15.11}
> $$
>
>     其中 $G_p(T, \omega^{1-i}) \in \Lambda$ 为 Kubota–Leopoldt $p$-进 $L$-函数对应的 Iwasawa 幂级数（记 $\kappa$ 为分圆特征，取使 $T=\kappa(\gamma)^{k-1}-1$ 时幂级数值为下式的约定： $L_p(1-k, \omega^{1-i}) = -(1 - p^{k-1})\frac{B_k}{k}$，$k \equiv 1 - i \pmod{p-1}$），并与 Stickelberger 理想在有限层类群上的零化相容。由此立得 **Herbrand–Ribet 定理**：$A({\mathbb{Q}}(\zeta_p))^{(\omega^i)} \ne 0$ 当且仅当 $p \mid \operatorname{num}(B_{p-i})$。
> 2. **（椭圆曲线良常约化 Iwasawa 主猜想）** 设 $E/{\mathbb{Q}}$ 在奇素数 $p$ 处具有**良常约化**（good ordinary reduction，即 $p \nmid N$ 且 $p \nmid a_p$），记 $\alpha_p \in {\mathbb{Z}}_p^\times$ 为 $X^2 - a_p X + p$ 的单位根，$\mathrm{Sel}_{p^\infty}(E/{\mathbb{Q}}_\infty)$ 为分圆 ${\mathbb{Z}}_p$-扩张上的 $p$-准素 Selmer 群，$X_E({\mathbb{Q}}_\infty) \coloneqq \operatorname{Hom}_{\mathrm{cont}}(\mathrm{Sel}_{p^\infty}(E/{\mathbb{Q}}_\infty), {\mathbb{Q}}_p/{\mathbb{Z}}_p)$ 为其 Pontryagin 对偶。则：
>
> - **（Mazur 控制定理）** 自然限制同态 $\mathrm{Sel}_{p^\infty}(E/{\mathbb{Q}}_n) \to \mathrm{Sel}_{p^\infty}(E/{\mathbb{Q}}_\infty)^{\Gamma_n}$ 具有关于 $n$ 一致有界的有限核与余核；
> - **（Kato–Rohrlich 余挠定理）** $X_E({\mathbb{Q}}_\infty)$ 为有限生成挠 $\Lambda$-模；
> - **（主猜想等式，Kato 与 Skinner–Urban）** 在 $\bar\rho_{E,p}$ 不可约及温和局部条件下，代数特征理想精确等于 Mazur–Tate–Teitelbaum $p$-进 $L$-函数理想：
>
> $$
> \mathrm{char}_\Lambda\bigl(X_E({\mathbb{Q}}_\infty)\bigr)
>         = \bigl(\mathcal{L}_p(E, T)\bigr), \tag{15.12}
> $$
>
>       其中 $\mathcal{L}_p(E, T) \in \Lambda$ 满足插值公式 $\mathcal{L}_p(E, 0) = (1 - \alpha_p^{-1})^2 L(E, 1)/\Omega_E$。

**证明要点与结构桥梁.** (1) 分圆主猜想先由解析类数公式确定全部奇特征空间乘积的 $\Lambda$-特征理想阶与 $p$-进 $L$-函数乘积相等，故只需对每个分支证得一侧整除性；Mazur 与 Wiles 借助模曲线 $X_1(p^n)$ 雅可比上的尖点形式与 Eisenstein 理想同余构造出足够大的非分歧 $p$-扩张以控制下界（后又可由 Kolyvagin–Rubin 分圆单位 Euler 系统给出更直接的证明）。

  (2) 对良常约化椭圆曲线，Kato 构造了由模曲线上 Siegel 单位杯积组成的 Beilinson–Kato Zeta 元 Euler 系统，证明了 $X_E({\mathbb{Q}}_\infty)$ 的 $\Lambda$-挠性及单侧整除性 $\mathrm{char}_\Lambda(X_E({\mathbb{Q}}_\infty)) \mid (\mathcal{L}_p(E, T))$；而 Skinner 与 Urban 利用 $\mathrm{U}(2, 2)$ 上的 $p$-进 Hida 族自守形式与 Klingen Eisenstein 级数同余，构造出对应于 $\mathcal{L}_p(E, T)$ 零点的 Selmer 类，从而建立逆整除性完成 (15.12)。主猜想经由 Mazur 控制定理在 $T = 0$ 处的特化直通 BSD 公式的 $p$-进部分：

![矢量示意图](./figures/tikz-0671867b91.svg)

  特别地，若 $L(E, 1) \ne 0$，由上列插值式知 $\mathcal{L}_p(E, 0) \ne 0$，于是 $X_E({\mathbb{Q}}_\infty)/T X_E({\mathbb{Q}}_\infty)$ 有限，控制定理立即推出 $\mathrm{Sel}_{p^\infty}(E/{\mathbb{Q}})$ 有限。再结合 Selmer 群 Euler 示性数公式计入局部 Tamagawa 因子和挠群的贡献，才可得 $|\mathrm{III}(E/{\mathbb{Q}})[p^\infty]|$ 的 $p$-进赋值精确匹配 BSD 公式 (15.4)。 $\blacksquare$

#### 例 15.19（最小非正则素数 $p = 37$ 与分圆类群）

  若奇素数 $p$ 整除 $h({\mathbb{Q}}(\zeta_p))$（等价于 Kummer 判准：存在偶数 $2 \le 2k \le p - 3$ 使 $p \mid \operatorname{num}(B_{2k})$），称 $p$ 为**非正则素数**（irregular prime），满足该整除关系的偶指标个数称为**非正则指标** $i(p)$。对一切奇素数 $p < 37$ 均为正则素数，故 $A({\mathbb{Q}}(\zeta_p)) = 0$ 且分圆塔不变量 $\lambda = \mu = 0$。当 $p = 37$ 时，直接算得

$$
B_{32} = -\frac{7\,709\,321\,041\,217}{510},
    \qquad 7\,709\,321\,041\,217 = 37 \times 208\,360\,028\,141,
$$

  故 $37 \mid \operatorname{num}(B_{32})$ 且这是 $2 \le 2k \le 34$ 中唯一被 $37$ 整除的项（$i(37) = 1$）。由定理 15.18(1)，对应 $i = 37 - 32 = 5$ 的特征空间 $A({\mathbb{Q}}(\zeta_{37}))^{(\omega^5)} \ne0$。。要确定该分支的 $\lambda$，还需检查一次项。取 $\kappa(\gamma)=1+37$，令 $G(T)=G_{37}(T,\omega^{32})$，$t_j=(1+37)^j-1$。用 Bernoulli 递推和插值公式算得

$$
G(t_{31})\equiv1332,\qquad G(t_{67})\equiv555\pmod{37^2}.
$$

由于 $t_j\equiv37j\bmod 37^2$，相减得 $36G'(0)\equiv-21\bmod37$，故 $G'(0)\equiv21$，再代回得 $G(0)\equiv14\cdot37\bmod37^2$。因此该分支的区分多项式为一次，$\mu=0,\ \lambda=1$。这给出全类群的下界 $|A_0|\ge37$ 与 $\lambda(X_\infty)\ge1$。

### 15.4.3 数值实验：BSD $L$-导数与非正则素数

对导子为 $N$ 的模块化椭圆曲线 $E$，利用函数方程 (15.3) 的 Mellin 变换截断（Dokchitser 指数衰减级数，记 $x_n \coloneqq 2\pi n/\sqrt{N}$），各阶中心导数均可高效精确计算：

$$
\begin{aligned}
L(E, 1) &= 2\sum_{n=1}^\infty \frac{a_n}{n}\, e^{-x_n} && (w_E = +1), \\
  L'(E, 1) &= 2\sum_{n=1}^\infty \frac{a_n}{n}\, E_1(x_n) && (w_E = -1), \\
  \frac{L''(E, 1)}{2!} &= 2\sum_{n=1}^\infty \frac{a_n}{n}\int_1^\infty \frac{\ln t}{t}\, e^{-x_n t}\,\mathrm{d} t && (w_E = +1,\ L(E,1) = 0),
\end{aligned}
$$

其中 $E_1(x) = \int_x^\infty t^{-1} e^{-t}\,\mathrm{d} t$ 为指数积分。下述自包含脚本同时完成：(1) 对秩 $0$（$11\mathrm{a}1$）、秩 $1$（$37\mathrm{a}1$）与秩 $2$（$389\mathrm{a}1$）三条曲线实时数点生成 $a_n$，由算术–几何平均（AGM）计算实周期 $\Omega_E$，用射影加倍归一化计算典范高度与调节子，按 BSD 公式数值预测 $|\mathrm{III}(E/{\mathbb{Q}})| = 1$；(2) 用精确有理数计算 Bernoulli 数分子以检验 $p < 60$ 内的全部非正则素数。

### Python (`numpy`/`scipy`/`fractions`)：BSD 数值反推与非正则素数检验

```python
import math
from fractions import Fraction
import numpy as np
from scipy.special import exp1
from scipy.integrate import quad

def b_invs(c):
    a1, a2, a3, a4, a6 = c
    b2, b4, b6 = a1*a1 + 4*a2, 2*a4 + a1*a3, a3*a3 + 4*a6
    b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
    return b2, b4, b6, b8

def dirichlet_an(c, N, bad_ap, lim):
    a1, a2, a3, a4, a6 = c
    spf = list(range(lim + 1))
    for i in range(2, math.isqrt(lim) + 1):
        if spf[i] == i:
            for j in range(i * i, lim + 1, i):
                if spf[j] == j:
                    spf[j] = i
    a = [0] * (lim + 1)
    a[1] = 1
    for p in range(2, lim + 1):
        if spf[p] != p:
            continue
        if p in bad_ap:
            ap = bad_ap[p]
        else:
            pts = 1
            for x in range(p):
                rhs = (x*x*x + a2*x*x + a4*x + a6) % p
                b = (a1*x + a3) % p
                if p == 2:
                    pts += sum((y*y + b*y - rhs) % 2 == 0 for y in (0, 1))
                else:
                    d = (b*b + 4*rhs) % p
                    pts += 1 if d == 0 else (2 if pow(d, (p-1)//2, p) == 1 else 0)
            ap = p + 1 - pts
        a[p], pk = ap, p * p
        while pk <= lim:
            a[pk] = a[pk//p]*ap if N % p == 0 else ap*a[pk//p] - p*a[pk//(p*p)]
            pk *= p
    for n in range(2, lim + 1):
        p, m, pk = spf[n], n, 1
        while m % p == 0:
            m //= p
            pk *= p
        if m > 1:
            a[n] = a[pk] * a[m]
    return a

def real_period(c):
    b2, b4, b6, _ = b_invs(c)
    roots = np.roots([4.0, b2, 2.0 * b4, b6])
    rr = sorted(r.real for r in roots if abs(r.imag) < 1e-10)
    if len(rr) == 3:
        u, v = math.sqrt(rr[2] - rr[0]), math.sqrt(rr[2] - rr[1])
    else:
        al = [r for r in roots if abs(r.imag) >= 1e-10][0]
        rad = abs(rr[0] - al)
        u, v = 2.0 * math.sqrt(rad), math.sqrt(2.0 * rad + 2.0 * (rr[0] - al.real))
    for _ in range(25):
        u, v = 0.5 * (u + v), math.sqrt(u * v)
    return 2.0 * math.pi / u

def can_height(c, x_frac, steps=20):
    # Used only for 37a1 and 389a1, both with squarefree discriminant.
    b2, b4, b6, b8 = map(float, b_invs(c))
    u, v = float(x_frac.numerator), float(x_frac.denominator)
    M = max(abs(u), abs(v))
    X, Z, h = u / M, v / M, math.log(M)
    for k in range(1, steps + 1):
        X2, Z2 = X * X, Z * Z
        Xn = X2*X2 - b4*X2*Z2 - 2*b6*X*Z2*Z - b8*Z2*Z2
        Zn = 4*X2*X*Z + b2*X2*Z2 + 2*b4*X*Z2*Z + b6*Z2*Z2
        m = max(abs(Xn), abs(Zn))
        h += math.log(m) / (4 ** k)
        X, Z = Xn / m, Zn / m
    return h

# (a) BSD inference for 11a1 (r=0), 37a1 (r=1), 389a1 (r=2)
c11, c37, c389 = (0, -1, 1, -10, -20), (0, 0, 1, -1, 0), (0, 1, 1, -2, 0)
a11 = dirichlet_an(c11, 11, {11: 1}, 250)
L0 = 2.0 * sum((a11[n]/n) * math.exp(-2*math.pi*n / math.sqrt(11)) for n in range(1, 251))
om11 = real_period(c11)
sha11 = (L0 * 25.0) / (om11 * 5.0)
assert abs(sha11 - 1.0) < 1e-8
print(f"11a1 (r=0): L(E,1)={L0:.8f}, Omega={om11:.8f}, Sha={sha11:.6f}")

a37 = dirichlet_an(c37, 37, {37: -1}, 400)
L1 = 2.0 * sum((a37[n]/n) * float(exp1(2*math.pi*n / math.sqrt(37))) for n in range(1, 401))
om37, reg37 = real_period(c37), can_height(c37, Fraction(0))
sha37 = L1 / (om37 * reg37)
assert abs(sha37 - 1.0) < 1e-8
print(f"37a1 (r=1): L1={L1:.8f}, Omega={om37:.8f}, Reg={reg37:.8f}, Sha={sha37:.6f}")

a389 = dirichlet_an(c389, 389, {389: 1}, 450)
G2 = lambda x: 0.0 if x > 32 else quad(
    lambda t: math.log(t)/t * math.exp(-x*t), 1.0, np.inf, epsabs=1e-11)[0]
L2h = 2.0 * sum((a389[n]/n) * G2(2*math.pi*n / math.sqrt(389)) for n in range(1, 451))
om389 = real_period(c389)
# Generators P1=(-1,1), P2=(0,0) give P1+P2=(1,0) on 389a1
h1, h2, h12 = (can_height(c389, Fraction(x)) for x in (-1, 0, 1))
reg389 = h1 * h2 - (0.5 * (h12 - h1 - h2)) ** 2
sha389 = L2h / (om389 * reg389)
assert abs(sha389 - 1.0) < 1e-7
print(f"389a1 (r=2): L2/2={L2h:.8f}, Omega={om389:.8f}, Reg={reg389:.8f}, Sha={sha389:.6f}")

# (b) Bernoulli numbers and irregular primes p < 60
B = [Fraction(1)] + [Fraction(0)] * 59
for m in range(1, 60):
    B[m] = -sum(math.comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
irreg = [
    (p, [k for k in range(2, p - 2, 2) if B[k].numerator % p == 0])
    for p in range(3, 60, 2)
    if all(p % d != 0 for d in range(2, math.isqrt(p) + 1))
]
irreg = [(p, ks) for p, ks in irreg if ks]
assert irreg == [(37, [32]), (59, [44])]
print("Irregular primes < 60:", irreg)
```

> [!WARNING] 模性、BSD、Arakelov 与 Iwasawa 理论中的常见误区
> 1. **混淆同源曲线的 BSD 单项因子与实周期分支数**：同源曲线 $11\mathrm{a}1$ 与 $11\mathrm{a}3$ 共享完全相同的 $L(E, s)$，但 $c_{11}$ 与 $\Omega_E$ 各自不同，仅整体乘积保持不变；此外 $\Delta > 0$ 时 $E({\mathbb{R}})$ 有两个连通分支（如 $37\mathrm{a}1$ 与 $389\mathrm{a}1$），$\Omega_E = 2\omega_+$，若误用单分支周期 $\omega_+$ 会使反推的 $|\mathrm{III}|$ 出现因子 $2$ 偏差。
> 2. **误将 Gross–Zagier–Kolyvagin 外推至解析秩 $r_{\mathrm{an}} \ge 2$**：当 $r_{\mathrm{an}}(E/{\mathbb{Q}}) \ge 2$ 时，对任意满足 Heegner 条件的虚二次域 $K$ 均有 $\operatorname{ord}_{s=1} L(E/K, s) \ge 2$，从而 $L'(E/K, 1) = 0$，导致 Heegner 点 $P_K$ 恒为挠点，Kolyvagin Euler 系统无非平凡初始类启动。
> 3. **忽视超奇异约化对 Iwasawa 理论的改变**：Mazur 控制定理与 $X_E({\mathbb{Q}}_\infty)$ 的 $\Lambda$-挠性依赖 $p$ 处良常约化（$p \nmid a_p$）；在超奇异约化（$p \mid a_p$）时，古典 $\mathrm{Sel}_{p^\infty}(E/{\mathbb{Q}}_\infty)$ 具正 $\Lambda$-余秩，必须改用 Kobayashi 符号 Selmer 群 $\mathrm{Sel}^{\pm}$ 与双 $p$-进 $L$-函数。
> 4. **忽略 Arakelov 交截对无穷位度量的依赖**：与纯代数交截不同，Arakelov 算术自交数随复纤维上的 Hermite 度量改变；Faltings–Hriljac 公式须用容许度量，并使零度除子与所有垂直有限纤维分量正交，才能由算术自交读出 Néron–Tate 高度。

> [!NOTE] 多维视角与跨卷贯通：算术几何主干与后续章节接口
> 1. **向前回环**：第 1 章 Dedekind 整环与乘积公式、第 3 章椭圆曲线与模形式、第 10 章类域论以及第 14 章 Weil/Néron–Tate 高度与 Selmer/$\mathrm{III}$ 群在本章四节中全面汇合，将定性有限性提升为精确的环同构、中心导数公式与特征理想等式。
> 2. **向后输出**：本章的 Galois 形变与 $p$-进 $L$-函数将直接转入第 16 章的 $p$-进 Hodge 理论、类完美空间与 Shimura 簇；本章的 Hermite 线丛、Arakelov 算术度数与算术 Miyaoka–Yau 路线则为第 19 章算术张量几何（ATG）的 Adèle 度量与 Harder–Narasimhan 斜率滤过，以及第 20 章的 Schanuel/Vojta/$abc$/弱 BSD 路线奠定基础。

## 本章习题

1. **15.1** **[基础]**  证明 $p = 37$ 是最小非正则素数：计算（或用模 $37$ 递推核验）$B_{32} = -\frac{7\,709\,321\,041\,217}{510}$ 的分子被 $37$ 整除，并说明对一切奇素数 $3 \le p < 37$ 及偶数 $2 \le 2k \le p - 3$ 均有 $p \nmid \operatorname{num}(B_{2k})$（给出 $p \le 13$ 的显式 $B_{2k}$ 核验与 Von Staudt–Clausen 定理对分母的控制）。
2. **15.2** **[基础]**  考虑导子 $11$ 的模椭圆曲线 $E = 11\mathrm{a}1\colon y^2 + y = x^3 - x^2 - 10x - 20$。计算其 Weierstrass 不变量 $b_2, b_4, b_6, b_8, c_4, c_6$ 与判别式 $\Delta = -11^5$，由命题 15.6 确定其在 $p = 11$ 处的约化类型与 Tamagawa 因子 $c_{11} = 5$，并用良素数 $p = 2, 3$ 处的约化点数上界结合显式有理点 $(5, 5)$ 证明 $E({\mathbb{Q}})_{\mathrm{tors}} \cong {\mathbb{Z}}/5{\mathbb{Z}}$。
3. **15.3** **[进阶]**  对秩 $1$ 椭圆曲线 $E = 37\mathrm{a}1\colon y^2 + y = x^3 - x$，检验其判别式 $\Delta = 37$ 与非分裂乘性约化（$a_{37} = -1$），由局部根数导出函数方程符号 $w_E = -1$ 从而 $L(E, 1) = 0$；再从完备化函数 $\Lambda(E, s)$ 的 Mellin 积分推导一阶导数级数 $L'(E, 1) = 2\sum_{n=1}^\infty \frac{a_n}{n} E_1(2\pi n/\sqrt{37})$，结合生成元 $P = (0, 0)$ 与实周期 $\Omega_E$ 给出 $L'(E, 1)/\Omega_E = \widehat{h}(P)$ 的数值核验要点。
4. **15.4** **[进阶]**  证明 ${\mathbb{Z}}_p[[T]]$ 上的**Weierstrass 除法定理与预备定理**（定理 15.16(1)）：先证对任意 $f = \sum_{n=0}^\infty a_n T^n \in {\mathbb{Z}}_p[[T]]$（$p \nmid f$，$\lambda \coloneqq \min\{n : p \nmid a_n\}$）与任意 $g \in {\mathbb{Z}}_p[[T]]$，唯一存在 $q \in {\mathbb{Z}}_p[[T]]$ 与次数 $< \lambda$ 的多项式 $r \in {\mathbb{Z}}_p[T]$ 使 $g = q f + r$（提示：定义投影算子 $\alpha, \tau$ 并将问题化为 Banach/${\mathfrak{m}}$-进完备空间上的收缩映射）；由此取 $g = T^\lambda$ 导出唯一分解 $f = P u$，进而证明任意非零幂级数唯一分解为 $p^\mu P(T) u(T)$。
5. **15.5** **[挑战]**  设奇素数 $p \ge 5$，两两互素非零整数 $a, b, c$ 满足 $a^p + b^p + c^p = 0$，且 $2 \mid b,\ a \equiv -1 \pmod 4$。对 Frey–Hellegouarch 曲线 $E\colon y^2 = x(x - a^p)(x + b^p)$：(1) 证明初始模型判别式为 $\Delta_0 = 16(abc)^{2p}$；(2) 作坐标变换 $x = 4X,\ y = 8Y + 4X$，验证所得整 Weierstrass 模型具不变量 $c_4 = a^{2p} + a^p b^p + b^{2p}$ 与 $\Delta_{\min} = 2^{-8}(abc)^{2p}$；(3) 证明对一切素数 $q \mid abc$（含 $q = 2$）均有 $v_q(c_4) = 0$，从而 $\gcd(c_4, \Delta_{\min}) = 1$、该模型全局极小且 $E$ 处处半稳定；(4) 说明为何剩模表示 $\bar\rho_{E,p}$ 在 $q \ne 2, p$ 处非分歧并在 $p$ 处有限平坦。
6. **15.6** **[编程]**  编写自包含 Python 程序：用精确有理数递推算出全部偶数指标 Bernoulli 数 $B_{2k}$（$2 \le 2k \le 96$），扫描全部奇素数 $p \le 100$，找出全部非正则素数 $(37, 59, 67)$ 及其对应的偶指标集合 $\{2k : 2\le 2k\le p-3,\ p \mid \operatorname{num}(B_{2k})\}$ 与非正则指标 $i(p)$，打印每个非正则素数在 $\operatorname{Cl}({\mathbb{Q}}(\zeta_p))[p^\infty]$ 中对应的 Herbrand–Ribet 非平凡特征分支 $\omega^{p - 2k}$，并由 Kummer 判准与分圆主猜想输出类群 $p$-部分阶下界与 Iwasawa $\lambda$-不变量下界。
