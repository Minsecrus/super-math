# 第 10 章 类域论证明主干、Adèle/Idèle 环与 Tate 学位论文

> [!TIP] 以局部–整体调和分析与群上同调刻画数域的阿贝尔扩张
> 第 1 章概述了数域上的 Adèle 环、Idèle 群与 Artin 互反律的基本陈述。本章补全其中的核心证明主干，将解析、代数与局部–整体三条线索严密合流：
>
> 1. 建立 Adèle 环与 Idèle 群的限制直积拓扑、离散余紧性与强逼近定理，完整展开 Tate 论文的局部–整体调和分析，经由 Adèle Poisson 求和公式统一导出所有 Hecke $L$-函数与 Dedekind $\zeta$-函数的亚纯延拓、函数方程及解析类数公式；
> 2. 回调卷四第 4 章与卷四第 6 章的 Brauer 群和群上同调，通过非分歧扩张的局部 Hasse 不变量与 Tate–Nakayama 定理建立局部类域论主定理，并借助 Lubin–Tate 形式群显式构造局部域的最大阿贝尔扩张及局部 Kronecker–Weber 定理；
> 3. 证明 Idèle 类群上同调的第一不等式与第二不等式，确立整体 Artin 互反律、Albert–Brauer–Hasse–Noether（ABHN）正合列、Hilbert 类域与主理想定理，并利用 Artin $L$-函数与 Brauer 诱导定理完整证明 Chebotarev 密度定理。

## 10.1 Adèle 环、Idèle 群与 Tate 学位论文

设 $K$ 为次数 $n = [K:{\mathbb{Q}}] = r_1 + 2r_2$ 的数域，$M_K = M_K^\infty \sqcup M_K^0$ 为其全体位之集，其中 $M_K^\infty$ 包含 $r_1$ 个实位与 $r_2$ 个复共轭对位，$M_K^0$ 为 ${\mathcal{O}}_K$ 的全体非零素理想对应的非阿基米德位。对每个位 $v \in M_K$，记 $K_v$ 为 $K$ 在 $v$ 处的完备化；对有限位 $v \in M_K^0$，记 ${\mathcal{O}}_v$ 为赋值环、${\mathfrak{p}}_v$ 为极大理想、$\varpi_v$ 为一致化元、$q_v \coloneqq |{\mathcal{O}}_v/{\mathfrak{p}}_v|$ 为剩余域阶数。我们统一采用**正规化绝对值**（normalized absolute value）$|x|_v$：

- 若 $v$ 为实位，$|x|_v \coloneqq |x|_{\mathbb{R}}$；若 $v$ 为复位，$|x|_v \coloneqq |x|_{\mathbb{C}}^2 = x\bar{x}$；
- 若 $v \in M_K^0$，$|x|_v \coloneqq q_v^{-\operatorname{ord}_v(x)}$（约定 $|0|_v = 0$）。

这一正规化的几何含义在于：对任意 $a \in K_v^\times$，乘法 $x \mapsto ax$ 将 $K_v$ 上的任意加法 Haar 测度 $\mu_v$ 按精确因子 $|a|_v$ 伸缩，即 $\mu_v(a E) = |a|_v\,\mu_v(E)$。

> [!NOTE] 定义 10.1（Adèle 环、Idèle 群与 Idèle 类群）
> 数域 $K$ 的 **Adèle 环**（ring of adèles）定义为限制直积
>
> $$
> {\mathbb{A}}_K \coloneqq \prod\nolimits'_{v \in M_K} (K_v, {\mathcal{O}}_v)
>     = \Bigl\{(x_v)_v \in \prod_{v} K_v : x_v \in {\mathcal{O}}_v\ \text{对几乎一切}\ v \in M_K^0\Bigr\},
> $$
>
>   其**限制直积拓扑**（restricted product topology）以形如 $\prod_{v \in S} U_v \times \prod_{v \notin S} {\mathcal{O}}_v$（$S \supseteq M_K^\infty$ 有限，$U_v \subseteq K_v$ 开）的集合为拓扑基。$K$ 的 **Idèle 群**（idèle group）记作 $\mathbb{I}_K \coloneqq {\mathbb{A}}_K^\times$，定义为限制直积
>
> $$
> \mathbb{I}_K \coloneqq \prod\nolimits'_{v \in M_K} (K_v^\times, {\mathcal{O}}_v^\times),
> $$
>
>   赋予相应的限制直积拓扑（等价于令嵌入 $x \mapsto (x, x^{-1}) \in {\mathbb{A}}_K \times {\mathbb{A}}_K$ 成为到像上的同胚；该拓扑严格细于 $\mathbb{I}_K \subset {\mathbb{A}}_K$ 的子空间拓扑）。定义**Idèle 范数**（idèle norm）连续同态
>
> $$
> |\cdot|_{{\mathbb{A}}_K} : \mathbb{I}_K \to {\mathbb{R}}_{>0}, \qquad |x|_{{\mathbb{A}}_K} \coloneqq \prod_{v \in M_K} |x_v|_v,
> $$
>
>   其核记为 $\mathbb{I}_K^1 \coloneqq \ker(|\cdot|_{{\mathbb{A}}_K})$。在对角嵌入 $K^\times \hookrightarrow \mathbb{I}_K$ 下，称商群 $C_K \coloneqq \mathbb{I}_K/K^\times$ 为 **Idèle 类群**（idèle class group），并记 $C_K^1 \coloneqq \mathbb{I}_K^1/K^\times$。

由于每个局部因子 $K_v$ 局部紧且开子环 ${\mathcal{O}}_v$（以及 ${\mathcal{O}}_v^\times \subset K_v^\times$）紧，由 Tychonoff 定理，${\mathbb{A}}_K$ 是局部紧 Hausdorff 拓扑环，$\mathbb{I}_K$ 是局部紧 Hausdorff 拓扑群。

> [!IMPORTANT] 定理 10.2（乘积公式、离散余紧性与强逼近定理）
> 设 $K$ 为数域。
>
> 1. **（乘积公式）**对任意 $x \in K^\times$，有 $\prod_{v \in M_K} |x|_v = 1$，故 $K^\times \subseteq \mathbb{I}_K^1$。
> 2. **（离散性与紧性）**$K \hookrightarrow {\mathbb{A}}_K$ 为离散子群且商群 ${\mathbb{A}}_K/K$ 紧；$K^\times \hookrightarrow \mathbb{I}_K^1$ 为离散子群且商群 $C_K^1 = \mathbb{I}_K^1/K^\times$ 紧。
> 3. **（强逼近定理，Strong Approximation）**任取固定位 $v_0 \in M_K$，记去掉 $v_0$ 后的限制直积为 ${\mathbb{A}}_K^{v_0} \coloneqq \prod'_{v \neq v_0}(K_v, {\mathcal{O}}_v)$。则对角像 $K$ 在 ${\mathbb{A}}_K^{v_0}$ 中稠密。

**证明.** (1) 对 $K = {\mathbb{Q}}$，任意非零有理数 $x = \pm \prod_p p^{e_p}$ 满足 $|x|_\infty \prod_p |x|_p = (\prod_p p^{e_p})(\prod_p p^{-e_p}) = 1$。对一般数域 $K$，设 $v \in M_{\mathbb{Q}}$，则 $K \otimes_{\mathbb{Q}} {\mathbb{Q}}_v \cong \prod_{w \mid v} K_w$ 给出范数分解 $\operatorname{N}_{K/{\mathbb{Q}}}(x) = \prod_{w \mid v} \operatorname{N}_{K_w/{\mathbb{Q}}_v}(x)$。又对正规化绝对值恒有 $|x|_w = |\operatorname{N}_{K_w/{\mathbb{Q}}_v}(x)|_v$（对阿基米德位与有限位 $e_w f_w = [K_w : {\mathbb{Q}}_v]$ 均直接验证），故

$$
\prod_{w \in M_K} |x|_w
    = \prod_{v \in M_{\mathbb{Q}}} \prod_{w \mid v} |\operatorname{N}_{K_w/{\mathbb{Q}}_v}(x)|_v
    = \prod_{v \in M_{\mathbb{Q}}} |\operatorname{N}_{K/{\mathbb{Q}}}(x)|_v = 1.
$$

  (2) 先证 $K = {\mathbb{Q}}$：取开邻域 $W \coloneqq (-1, 1) \times \widehat{{\mathbb{Z}}} \subset {\mathbb{A}}_{\mathbb{Q}}$（其中 $\widehat{{\mathbb{Z}}} = \prod_p {\mathbb{Z}}_p$），若 $q \in {\mathbb{Q}} \cap W$，则 $q \in \bigcap_p {\mathbb{Z}}_p \cap {\mathbb{Q}} = {\mathbb{Z}}$ 且 $|q|_\infty < 1$，故 $q = 0$，从而 ${\mathbb{Q}}$ 离散。由部分分式分解，${\mathbb{A}}_{\mathbb{Q}} = {\mathbb{Q}} + ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$ 且 ${\mathbb{Q}} \cap ({\mathbb{R}} \times \widehat{{\mathbb{Z}}}) = {\mathbb{Z}}$（详见习题 10.1），故 ${\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}}$ 是紧集 $[0, 1] \times \widehat{{\mathbb{Z}}}$ 的连续满像，因而紧。对一般数域 $K$，取 ${\mathbb{Q}}$-基 $\{\omega_1, \dots, \omega_n\}$ 给出拓扑群同构 ${\mathbb{A}}_K \cong {\mathbb{A}}_{\mathbb{Q}} \otimes_{\mathbb{Q}} K \cong {\mathbb{A}}_{\mathbb{Q}}^n$，该同构将 $K$ 映至 ${\mathbb{Q}}^n$，立得 $K$ 离散且 ${\mathbb{A}}_K/K \cong ({\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}})^n$ 紧。

  对 $K^\times \hookrightarrow \mathbb{I}_K^1$，若 $x \in K^\times$ 满足 $|x - 1|_v < 1$（$v \in M_K^\infty$）且 $x \in {\mathcal{O}}_v^\times$（$v \in M_K^0$），则由乘积公式于 $x - 1$ 处（若 $x \neq 1$）得 $1 = \prod_v |x-1|_v < 1$，矛盾，故 $K^\times$ 离散。$C_K^1$ 的紧性将第 1 章的理想类数有限性与 Dirichlet 单位定理合一：记 $U_K \coloneqq \prod_{v \in M_K^\infty} K_v^\times \times \prod_{v \in M_K^0} {\mathcal{O}}_v^\times$ 及 $U_K^1 \coloneqq U_K \cap \mathbb{I}_K^1$，则满同态 $C_K^1 \twoheadrightarrow \mathbb{I}_K^1/(K^\times U_K^1) \cong \operatorname{Cl}(K)$ 有有限像，且其核为 $U_K^1/{\mathcal{O}}_K^\times$；对数映射将 $U_K^1/{\mathcal{O}}_K^\times$ 映到零和超平面模去满秩单位格的紧环面与紧群 $\bigl(\prod_{v \in M_K^0}{\mathcal{O}}_v^\times \times \{\pm 1\}^{r_1} \times (S^1)^{r_2}\bigr)/\mu_K$ 的扩张（$\mu_K$ 为 $K$ 中的单位根群），故 $C_K^1$ 紧。

  (3) 固定 $v_0 \in M_K$ 与 ${\mathbb{A}}_K$ 上任一非零 Haar 测度 $\mu$。因 ${\mathbb{A}}_K/K$ 紧，存在紧盒 $C = \prod_{v \in M_K} C_v \subset {\mathbb{A}}_K$（对有限集 $S_0$ 外的 $v$ 有 $C_v = {\mathcal{O}}_v$）满足 ${\mathbb{A}}_K = K + C$。任取 $x \in {\mathbb{A}}_K^{v_0}$ 与零元的对称基本开邻域 $U = \prod_{v \in S} U_v \times \prod_{v \notin S \cup \{v_0\}} {\mathcal{O}}_v \subset {\mathbb{A}}_K^{v_0}$，不妨扩大有限集 $S \not\ni v_0$ 使 $S \supseteq (S_0 \cup M_K^\infty) \setminus \{v_0\}$。对每个 $v \in S$，由 $C_v$ 紧性存在 $\delta_v > 0$ 使 $|a|_v < \delta_v \Rightarrow a C_v \subseteq U_v$；对 $v \notin S \cup \{v_0\}$，$C_v = {\mathcal{O}}_v = U_v$。构造可测盒

$$
B_R \coloneqq \prod_{v \in S} \bigl\{t \in K_v : |t|_v < \tfrac{\delta_v}{4}\bigr\}
    \times \prod_{v \notin S \cup \{v_0\}} {\mathcal{O}}_v
    \times \bigl\{t \in K_{v_0} : |t|_{v_0} < R\bigr\}.
$$

  选取足够大的 $R > 0$ 使 $\mu(B_R) > \mu({\mathbb{A}}_K/K)$。由鸽巢原理（投影 $B_R \to {\mathbb{A}}_K/K$ 不可能单射），存在相异两点 $y, z \in B_R$ 使 $c \coloneqq y - z \in K^\times$。检验各分量的绝对值：对实位 $|y_v - z_v|_v < \delta_v/2 < \delta_v$，对复位 $|y_v - z_v|_{\mathbb{C}} < \sqrt{\delta_v/4} + \sqrt{\delta_v/4} = \sqrt{\delta_v}$ 故 $|c|_v < \delta_v$，对有限位 $v \in S$ 有 $|c|_v < \delta_v/4$，对 $v \notin S \cup \{v_0\}$ 有 $c \in {\mathcal{O}}_v$。因此对一切 $v \neq v_0$ 恒有 $c C_v \subseteq U_v$。现把 $x$ 在 $v_0$ 处补零为 $\tilde{x} \in {\mathbb{A}}_K$，因 ${\mathbb{A}}_K = K + C$ 可写 $c^{-1}\tilde{x} = \beta + w$（$\beta \in K, w \in C$）。两边乘以 $c$ 得 $\tilde{x} - c\beta = cw$，故在一切 $v \neq v_0$ 处 $x_v - (c\beta)_v \in c C_v \subseteq U_v$，即 $c\beta \in K \cap (x + U)$。 $\blacksquare$

强逼近定理与常规的弱逼近定理有本质区别：它允许在有限多个位逼近的同时，在其余*几乎所有*有限位保持整性，而代偿仅需留出任意一个不受约束的位 $v_0$。接下来在局部紧阿贝尔群的 Pontryagin 对偶框架（卷三第 9 章）下展开 Tate 论文的局部与整体两部分。

先处理**局部理论**。设 $F = K_v$ 为局部域，固定非平凡连续加法特征 $\psi_v : F \to S^1$。配对 $(x, y) \mapsto \psi_v(xy)$ 给出 $F$ 与其 Pontryagin 对偶 $\widehat{F}$ 的拓扑群同构。在 $F$ 上存在唯一的**自对偶加法 Haar 测度**（self-dual Haar measure）$\mathrm{d} x$，使得对 Bruhat–Schwartz 空间 $\mathcal{S}(F)$（当 $F$ 阿基米德时为通常 Schwartz 速降函数空间；当 $F$ 非阿基米德时为紧支局部常值函数空间 $C_c^\infty(F)$）中的函数，定义**局部 Fourier 变换**（local Fourier transform）

$$
\widehat{f}(y) \coloneqq \int_F f(x)\,\psi_v(xy)\,\mathrm{d} x
$$

满足反演公式 $\widehat{\widehat{f}}(x) = f(-x)$。在 $F^\times$ 上取乘法 Haar 测度 $\mathrm{d}^\times x \coloneqq c_v \frac{\mathrm{d} x}{|x|_v}$（对非阿基米德位常取 $c_v = (1 - q_v^{-1})^{-1}\mu_v({\mathcal{O}}_v)^{-1}$ 使 $\operatorname{Vol}({\mathcal{O}}_v^\times) = 1$；对实位与复位分别取 $c_v = 1$）。对连续酉特征 $\chi_v : F^\times \to S^1$ 与复参数 $s \in {\mathbb{C}}$，定义**局部 $\zeta$-积分**（local zeta integral）

$$
Z_v(f, \chi_v, s) \coloneqq \int_{F^\times} f(x)\,\chi_v(x)\,|x|_v^s\,\mathrm{d}^\times x. \tag{10.1}
$$

按位类型定义标准**局部 $L$-因子**（local $L$-factor）$L_v(s, \chi_v)$：

- 若 $v \in M_K^0$ 且 $\chi_v$ *不分歧*（即 $\chi_v|_{{\mathcal{O}}_v^\times} = 1$），置 $L_v(s, \chi_v) \coloneqq (1 - \chi_v(\varpi_v) q_v^{-s})^{-1}$；若 $\chi_v$ 分歧，置 $L_v(s, \chi_v) \coloneqq 1$；
- 若 $F = {\mathbb{R}}$ 且 $\chi_v(x) = \operatorname{sgn}(x)^\delta |x|^{it_0}$（$\delta \in \{0, 1\}$），置 $L_v(s, \chi_v) \coloneqq \Gamma_{\mathbb{R}}(s + \delta + it_0)$，其中 $\Gamma_{\mathbb{R}}(s) \coloneqq \pi^{-s/2}\Gamma(s/2)$；
- 若 $F = {\mathbb{C}}$ 且 $\chi_v(z) = (z/|z|)^m |z|_v^{it_0}$（$m \in {\mathbb{Z}}$），置 $L_v(s, \chi_v) \coloneqq \Gamma_{\mathbb{C}}(s + \frac{|m|}{2} + it_0)$，其中 $\Gamma_{\mathbb{C}}(s) \coloneqq 2(2\pi)^{-s}\Gamma(s)$。

> [!IMPORTANT] 定理 10.3（Tate 局部调和分析与局部函数方程）
> 设 $F = K_v$ 为局部域，$\chi_v : F^\times \to S^1$ 为连续酉特征，$f \in \mathcal{S}(F)$。
>
> 1. 积分 $Z_v(f, \chi_v, s)$ 在 $\operatorname{Re} s > 0$ 上绝对收敛为全纯函数，且商 $Z_v(f, \chi_v, s)/L_v(s, \chi_v)$ 延拓为全平面 ${\mathbb{C}}$ 上的整函数（对非阿基米德位为 $q_v^{-s}$ 与 $q_v^s$ 的 Laurent 多项式）；且存在测试函数 $f_0 \in \mathcal{S}(F)$ 使 $Z_v(f_0, \chi_v, s) = L_v(s, \chi_v)$。
> 2. **（局部函数方程）**存在仅依赖 $(s, \chi_v, \psi_v)$ 而与 $f \in \mathcal{S}(F)$ 无关的亚纯函数 $\gamma(s, \chi_v, \psi_v)$，使得对一切 $f \in \mathcal{S}(F)$ 成立
>
> $$
> Z_v(\widehat{f}, \chi_v^{-1}, 1 - s) = \gamma(s, \chi_v, \psi_v)\,Z_v(f, \chi_v, s). \tag{10.2}
> $$
>
>     等价地，记**局部根数因子**（local $\varepsilon$-factor）
>
> $$
> \varepsilon(s, \chi_v, \psi_v) \coloneqq \gamma(s, \chi_v, \psi_v)\,\frac{L_v(s, \chi_v)}{L_v(1 - s, \chi_v^{-1})},
> $$
>
>     则 $\varepsilon(s, \chi_v, \psi_v)$ 为形式 $a q_v^{-ms}$（或阿基米德常数倍 $e^{bs}$）的指数型无零点整函数，且满足 $\varepsilon(s, \chi_v, \psi_v)\,\varepsilon(1-s, \chi_v^{-1}, \psi_v) = \chi_v(-1)$。

**证明.** (1) 对 $\operatorname{Re} s > 0$，由于 $f$ 在无穷远处速降（或紧支）且在原点附近有界，绝对值积分在原点附近由 $\int_{|x|_v \le 1} |x|_v^{\operatorname{Re} s - 1}\,\mathrm{d} x < \infty$ 控制，故绝对收敛。在非阿基米德情形，$f$ 是紧开子集的有限线性组合，按赋值分层求和：大 $n$（接近 $0$）时 $f$ 取常数 $f(0)$，给出 $\sum_{n \ge N} f(0)\int_{\varpi_v^n {\mathcal{O}}_v^\times} \chi_v(x) q_v^{-ns}\,\mathrm{d}^\times x$。若 $\chi_v$ 分歧，单位群积分恒为零，和为有限项 Laurent 多项式；若 $\chi_v$ 不分歧，尾和恰为等比级数 $f(0) \frac{(\chi_v(\varpi_v)q_v^{-s})^N}{1 - \chi_v(\varpi_v)q_v^{-s}}$，乘以 $L_v(s, \chi_v)^{-1}$ 即为 Laurent 多项式。阿基米德情形在 $x = 0$ 处按 Taylor 展开结合分部积分即可得极点与 $\Gamma$-因子完全抵消。非阿基米德位可取 $f_0=\mathbf{1}_{{\mathcal{O}}_v}$（不分歧）或 $f_0=\chi_v^{-1}\mathbf{1}_{{\mathcal{O}}_v^\times}$（分歧）。标准迹特征下实位取 $x^\delta e^{-\pi x^2}$，复位取 $\pi^{-1}|z|^{|m|}(z/|z|)^{-m}e^{-2\pi|z|^2}$（在原点连续补值），用极坐标及自对偶测度 $2\,\mathrm{d}\Re z\,\mathrm{d}\Im z$ 即得所需因子。改变加法特征后按测度之比调整常数。

  (2) 固定带状区域 $0 < \operatorname{Re} s < 1$。对任意 $f, g \in \mathcal{S}(F)$，积分 $Z_v(f, \chi_v, s)$ 与 $Z_v(\widehat{g}, \chi_v^{-1}, 1-s)$ 均绝对收敛。令 $I(f, g) \coloneqq Z_v(f, \chi_v, s)\,Z_v(\widehat{g}, \chi_v^{-1}, 1-s)$，通过 Fubini 定理与变量替换 $y = ux$（固定 $x$ 时 $\mathrm{d}^\times y = \mathrm{d}^\times u$，且 $|x|_v\,\mathrm{d}^\times x = c_v\,\mathrm{d} x$）化简：

$$
\begin{aligned}
I(f, g)
    &= \iint_{F^\times \times F^\times} f(x)\widehat{g}(y)\chi_v(xy^{-1})|x|_v^s |y|_v^{1-s}\,\mathrm{d}^\times x\,\mathrm{d}^\times y \\
    &= c_v \int_{F^\times} \chi_v(u)^{-1}|u|_v^{1-s}
       \Bigl(\int_F f(x)\widehat{g}(ux)\,\mathrm{d} x\Bigr)\mathrm{d}^\times u.
\end{aligned}
$$

  展开内层积分的 Fourier 变换定义并交换积分次序：

$$
\int_F f(x)\widehat{g}(ux)\,\mathrm{d} x
    = \iint_{F \times F} f(x)g(t)\psi_v(uxt)\,\mathrm{d} t\,\mathrm{d} x
    = \int_F g(t)\widehat{f}(ut)\,\mathrm{d} t.
$$

  右端关于 $f$ 与 $g$ 完全对称，因此 $I(f, g) = I(g, f)$，即

$$
Z_v(f, \chi_v, s)\,Z_v(\widehat{g}, \chi_v^{-1}, 1-s)
    = Z_v(g, \chi_v, s)\,Z_v(\widehat{f}, \chi_v^{-1}, 1-s).
$$

  选取使 $Z_v(g, \chi_v, s) \not\equiv 0$ 的 $g$，则商 $\gamma(s, \chi_v, \psi_v) \coloneqq Z_v(\widehat{g}, \chi_v^{-1}, 1-s)/Z_v(g, \chi_v, s)$ 与 $f$ 无关，由解析延拓在整个 ${\mathbb{C}}$ 上成立 (10.2)。连续两次应用 (10.2) 并代入 Fourier 反演 $\widehat{\widehat{f}}(x) = f(-x)$（导致因子 $\chi_v(-1)$），立即得到 $\gamma(s, \chi_v, \psi_v)\gamma(1-s, \chi_v^{-1}, \psi_v) = \chi_v(-1)$，故 $\varepsilon$ 因子满足相同乘积关系。取 (1) 中的 $f_0$，则 $\varepsilon(s,\chi_v,\psi_v)=Z_v(\widehat f_0,\chi_v^{-1},1-s)/L_v(1-s,\chi_v^{-1})$ 为整函数，乘积关系再排除零点。有限位上它是可逆 Laurent 多项式，故为单项式。阿基米德位上，标准迹特征下的高斯单项式经 Fourier 变换成为对偶特征的相应测试函数乘以常数，改用 $\psi_v(ax)$ 则另乘 $\chi_v(a)|a|_v^{s-1/2}$。 $\blacksquare$

#### 例 10.4（阿基米德位与 ${\mathbb{Q}}_p$ 上的局部 $\zeta$-积分与 $\varepsilon$-因子）


1. 设 $F = {\mathbb{R}}$、$\psi_\infty(x) = e^{-2\pi i x}$（自对偶测度为 Lebesgue 测度 $\mathrm{d} x$）。对 $\chi_\infty = \mathbf{1}$，取 $f_0(x) = e^{-\pi x^2}$，则 $\widehat{f}_0 = f_0$ 且

$$
Z_\infty(f_0, \mathbf{1}, s) = 2\int_0^\infty e^{-\pi x^2} x^{s-1}\,\mathrm{d} x = \pi^{-s/2}\Gamma\!\left(\frac{s}{2}\right) = \Gamma_{\mathbb{R}}(s),
$$

    故 $\varepsilon(s, \mathbf{1}, \psi_\infty) = 1$。对符号特征 $\chi_\infty = \operatorname{sgn}$，取 $f_1(x) = x e^{-\pi x^2}$，求导得 $\widehat{f}_1(y) = -i y e^{-\pi y^2} = -i f_1(y)$，且 $Z_\infty(f_1, \operatorname{sgn}, s) = \Gamma_{\mathbb{R}}(s+1)$，从而 $\varepsilon(s, \operatorname{sgn}, \psi_\infty) = -i$。
2. 设 $F = {\mathbb{Q}}_p$、$\psi_p(x) = e^{2\pi i \{x\}_p}$（$\{x\}_p \in {\mathbb{Q}}/{\mathbb{Z}}$ 为 $p$-进小数部分，其在 ${\mathbb{Z}}_p$ 上平凡而在 $p^{-1}{\mathbb{Z}}_p$ 上非平凡，故自对偶测度满足 $\mu_p({\mathbb{Z}}_p) = 1$）。对不分歧特征 $\chi_p$，取 $f_0 = \mathbf{1}_{{\mathbb{Z}}_p}$，则 $\widehat{f}_0 = \mathbf{1}_{{\mathbb{Z}}_p}$ 且 $Z_p(f_0, \chi_p, s) = (1 - \chi_p(p)p^{-s})^{-1} = L_p(s, \chi_p)$（参见习题 10.2），从而 $\varepsilon(s, \chi_p, \psi_p) = 1$。若 $\chi_p$ 导子为 $p^m$（$m \ge 1$），取 $f = \mathbf{1}_{1 + p^m{\mathbb{Z}}_p}$ 可算出 $\varepsilon(s, \chi_p, \psi_p)$ 恰为归一化局部 Gauss 和乘以 $p^{m(\frac{1}{2}-s)}$。

现在转向**整体理论**。在 ${\mathbb{A}}_{\mathbb{Q}}$ 上定义标准加法特征 $\psi_{\mathbb{Q}}((x_v)_v) \coloneqq e^{-2\pi i x_\infty}\prod_p e^{2\pi i \{x_p\}_p}$；因对每个 $q \in {\mathbb{Q}}$ 均有 $q \equiv \sum_p \{q\}_p \pmod{{\mathbb{Z}}}$，$\psi_{\mathbb{Q}}$ 在 ${\mathbb{Q}}$ 上恒为 $1$，是非平凡特征 ${\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}} \to S^1$。对一般数域 $K$，复合迹映射定义 $\psi_K \coloneqq \psi_{\mathbb{Q}} \circ \operatorname{Tr}_{K/{\mathbb{Q}}} : {\mathbb{A}}_K/K \to S^1$，它分解为局部特征之积 $\psi_K = \prod_{v \in M_K} \psi_v$。由于对几乎一切有限位 $v$，${\mathcal{O}}_v$ 恰为 $\psi_v$ 在其上平凡的最大分式理想（准确地说，在逆差理想 $\mathfrak{D}_K^{-1}$ 处，局部自对偶测度满足 $\mu_v({\mathcal{O}}_v) = |d_{K_v}|_p^{1/2}$，仅在有限个分歧素理想处异于 $1$），局部自对偶测度的乘积 $\mathrm{d} x = \prod_v \mathrm{d} x_v$ 在 ${\mathbb{A}}_K$ 上良定义且自对偶；由 Pontryagin 对偶下 $K^\perp = K$，商群体积自动正规化为 $\operatorname{Vol}({\mathbb{A}}_K/K) = 1$。本节在整体 Bruhat–Schwartz 空间中取由形如 $f(x) = \prod_v f_v(x_v)$（$f_v \in \mathcal{S}(K_v)$，且对几乎一切有限位 $f_v = \mathbf{1}_{{\mathcal{O}}_v}$）的纯张量线性张成的测试空间，纯张量的整体 Fourier 变换满足 $\widehat{f} = \prod_v \widehat{f}_v$。

设 $\chi : C_K = \mathbb{I}_K/K^\times \to S^1$ 为连续酉**Hecke 特征**（Hecke character，或 Idèle 类特征）。选定实轴嵌入 ${\mathbb{R}}_{>0} \hookrightarrow \mathbb{I}_K$（将 $t > 0$ 映至阿基米德分量全为 $t^{1/n}$、有限分量全为 $1$ 的 Idèle，故 $|t|_{{\mathbb{A}}_K} = t$），实现直积分解 $\mathbb{I}_K = {\mathbb{R}}_{>0} \times \mathbb{I}_K^1$ 与测度分解 $\mathrm{d}^\times x = \frac{\mathrm{d} t}{t}\,\mathrm{d}^\times_1 y$。通过平移 $s$，不妨正规化使 $\chi|_{{\mathbb{R}}_{>0}} = 1$。记全体局部因子之积为**完备 Hecke $L$-函数**（completed Hecke $L$-function）$\Lambda(s, \chi) \coloneqq \prod_{v \in M_K} L_v(s, \chi_v)$（对 $\operatorname{Re} s > 1$ 绝对收敛）。

> [!IMPORTANT] 定理 10.5（Adèle Poisson 求和与 Hecke $L$-函数的函数方程）
> 1. **（Adèle Poisson 求和公式）**对任意 $f \in \mathcal{S}({\mathbb{A}}_K)$ 与 $t \in \mathbb{I}_K$，级数均绝对收敛且满足
>
> $$
> \sum_{\alpha \in K} f(t\alpha)
>       = |t|_{{\mathbb{A}}_K}^{-1} \sum_{\alpha \in K} \widehat{f}(t^{-1}\alpha). \tag{10.3}
> $$
> 2. **（Iwasawa–Tate 整体 $\zeta$-积分与亚纯延拓）**对 $\operatorname{Re} s > 1$ 定义整体 $\zeta$-积分
>
> $$
> Z(f, \chi, s) \coloneqq \int_{\mathbb{I}_K} f(x)\,\chi(x)\,|x|_{{\mathbb{A}}_K}^s\,\mathrm{d}^\times x
>       = \prod_{v \in M_K} Z_v(f_v, \chi_v, s).
> $$
>
>     记 $\delta(\chi) = 1$（当 $\chi = \mathbf{1}$）或 $0$（当 $\chi \neq \mathbf{1}$），则 $Z(f, \chi, s)$ 延拓为全平面亚纯函数，且对一切 $s \in {\mathbb{C}}$ 有恒等式
>
> $$
> \begin{aligned}
>         Z(f, \chi, s)
>         &= \int_{|x|\ge 1} f(x)\chi(x)|x|_{{\mathbb{A}}_K}^s\,\mathrm{d}^\times x \\
>         &\quad + \int_{|x|\ge 1} \widehat{f}(x)\chi^{-1}(x)|x|_{{\mathbb{A}}_K}^{1-s}\,\mathrm{d}^\times x \\
>         &\quad + \delta(\chi)\,\operatorname{Vol}(C_K^1)\left(\frac{\widehat{f}(0)}{s-1} - \frac{f(0)}{s}\right),
>       \end{aligned} \tag{10.4}
> $$
>
>     从而满足整体函数方程 $Z(f, \chi, s) = Z(\widehat{f}, \chi^{-1}, 1 - s)$。
> 3. **（Hecke $L$-函数的函数方程与类数公式）**置 $\varepsilon(s, \chi) \coloneqq \prod_{v \in M_K} \varepsilon(s, \chi_v, \psi_v)$（有限乘积）。则 $\Lambda(s, \chi)$ 延拓为 ${\mathbb{C}}$ 上亚纯函数，满足
>
> $$
> \Lambda(s, \chi) = \varepsilon(s, \chi)\,\Lambda(1 - s, \chi^{-1}).
> $$
>
>     当 $\chi \neq \mathbf{1}$ 时 $\Lambda(s, \chi)$ 为整函数；当 $\chi = \mathbf{1}$ 时它仅在 $s = 0, 1$ 处有单极点，且 $s = 1$ 处留数恰导出第 1 章的 Dedekind $\zeta_K(s)$ 解析类数公式。

**证明.** (1) 先证 $t = 1$。对 $x \in {\mathbb{A}}_K$，置 $F(x) \coloneqq \sum_{\alpha \in K} f(x + \alpha)$，则 $F$ 是紧阿贝尔群 ${\mathbb{A}}_K/K$ 上的连续函数。计算 $F$ 在对偶群 $({\mathbb{A}}_K/K)^\wedge \cong K^\perp = K$ 上特征 $\alpha \in K$ 处的 Fourier 系数：

$$
\int_{{\mathbb{A}}_K/K} F(x)\,\psi_K(\alpha x)\,\mathrm{d} x
    = \int_{{\mathbb{A}}_K} f(x)\,\psi_K(\alpha x)\,\mathrm{d} x = \widehat{f}(\alpha).
$$

  因 $f, \widehat{f} \in \mathcal{S}({\mathbb{A}}_K)$，级数 $\sum_{\alpha \in K} |\widehat{f}(\alpha)| < \infty$，由紧群上的 Fourier 反演（且 $\operatorname{Vol}({\mathbb{A}}_K/K) = 1$）得 $F(0) = \sum_{\alpha \in K} \widehat{f}(\alpha)$。对一般 $t \in \mathbb{I}_K$，令 $f_t(x) \coloneqq f(tx)$，直接换元得 $\widehat{f}_t(y) = |t|_{{\mathbb{A}}_K}^{-1}\widehat{f}(t^{-1}y)$，代入 $t = 1$ 公式即得 (10.3)。

  (2) 在 $\operatorname{Re} s > 1$ 处，由局部积分计算知乘积 $\prod_v Z_v(f_v, \chi_v, s)$ 绝对收敛且等于整体积分 $Z(f, \chi, s)$。按 $|x|_{{\mathbb{A}}_K} \ge 1$ 与 $|x|_{{\mathbb{A}}_K} < 1$ 将积分拆为 $Z_+ + Z_-$。其中 $Z_+(f, \chi, s) = \int_{|x|\ge 1} f(x)\chi(x)|x|_{{\mathbb{A}}_K}^s\,\mathrm{d}^\times x$ 因 $f$ 速降而在 ${\mathbb{C}}$ 的任意紧子集上绝对一致收敛为整函数。对 $Z_-$ 利用分解 $\mathbb{I}_K = {\mathbb{R}}_{>0} \times \mathbb{I}_K^1$ 并按离散子群 $K^\times \subset \mathbb{I}_K^1$ 折叠积分，注意到 $\chi$ 在 $K^\times$ 与 ${\mathbb{R}}_{>0}$ 上均平凡：

$$
Z_-(f, \chi, s)
    = \int_0^1 t^s \left(\int_{C_K^1} \sum_{\alpha \in K^\times} f(t\alpha y)\chi(y)\,\mathrm{d}^\times_1 y\right)\frac{\mathrm{d} t}{t}.
$$

  由 (10.3) 及 $|y|_{{\mathbb{A}}_K} = 1$，内层求和等于

$$
\sum_{\alpha \in K^\times} f(t\alpha y)
    = t^{-1}\sum_{\alpha \in K^\times} \widehat{f}(t^{-1}\alpha y^{-1}) + t^{-1}\widehat{f}(0) - f(0).
$$

  由紧群 $C_K^1$ 上特征的正交性，$\int_{C_K^1}\chi(y)\,\mathrm{d}^\times_1 y = \delta(\chi)\operatorname{Vol}(C_K^1)$。在 $\operatorname{Re} s > 1$ 时对 $t \in (0, 1)$ 逐项积分：

- 常数项贡献 $\delta(\chi)\operatorname{Vol}(C_K^1)\bigl(\widehat{f}(0)\int_0^1 t^{s-2}\,\mathrm{d} t - f(0)\int_0^1 t^{s-1}\,\mathrm{d} t\bigr) = \delta(\chi)\operatorname{Vol}(C_K^1)\bigl(\frac{\widehat{f}(0)}{s-1} - \frac{f(0)}{s}\bigr)$；
- 剩余级数项作变量替换 $u = t^{-1} \in [1, \infty)$、$z = y^{-1} \in C_K^1$，恰还原为 $\int_{|x|\ge 1}\widehat{f}(x)\chi^{-1}(x)|x|_{{\mathbb{A}}_K}^{1-s}\,\mathrm{d}^\times x$。

  合并 $Z_+$ 与 $Z_-$ 即得 (10.4)。由于右端两个积分均为整函数，该式给出全平面亚纯延拓；在替换 $(f, \chi, s) \mapsto (\widehat{f}, \chi^{-1}, 1 - s)$ 下（利用 $\widehat{\widehat{f}}(0) = f(0)$），右端严格不变，立得 $Z(f, \chi, s) = Z(\widehat{f}, \chi^{-1}, 1-s)$。

  (3) 选取使所有位均满足 $Z_v(f_v, \chi_v, s) = L_v(s, \chi_v)$ 的可分测试函数 $f = \prod_v f_v$（在几乎所有不分歧有限位上 $f_v = \mathbf{1}_{{\mathcal{O}}_v}$ 且 $\varepsilon(s, \chi_v, \psi_v) = 1$）。于是 $Z(f, \chi, s) = \Lambda(s, \chi)$，而由定理 10.3(2)，$Z(\widehat{f}, \chi^{-1}, 1-s) = \varepsilon(s, \chi)\Lambda(1-s, \chi^{-1})$。代入整体函数方程即证 $\Lambda(s, \chi) = \varepsilon(s, \chi)\Lambda(1-s, \chi^{-1})$。特别地，当 $\chi = \mathbf{1}$ 时，在该测度归一化下 $\operatorname{Vol}(C_K^1) = \frac{2^{r_1}(2\pi)^{r_2} h_K R_K}{w_K}$ 且 $\widehat{f}(0) = \pi^{-r_2}|d_K|^{-1/2}$，与 $s = 1$ 处留数 $\widehat{f}(0)\operatorname{Vol}(C_K^1) = \Gamma_{\mathbb{R}}(1)^{r_1}\Gamma_{\mathbb{C}}(1)^{r_2}\operatorname{Res}_{s=1}\zeta_K(s)$ 比对即得解析类数公式。 $\blacksquare$

## 10.2 局部类域论、Brauer 群不变量与 Lubin–Tate 理论

本节转向非阿基米德局部域 $K$（剩余域 $\kappa_K = {\mathbb{F}}_q$，$q = p^r$，一致化元 $\varpi$），借助群上同调（卷四第 6 章）与 Brauer 群（卷四第 4 章）证明局部类域论，并用 Lubin–Tate 形式群给出最大阿贝尔扩张 $K^{\mathrm{ab}}$ 的显式生成元。记 $\widehat{H}^r(G, M)$（$r \in {\mathbb{Z}}$）为有限群 $G$ 作用于模 $M$ 上的**Tate 上同调群**（Tate cohomology group），满足 $\widehat{H}^r = H^r$（$r \ge 1$），$\widehat{H}^0(G, M) = M^G/\operatorname{N}_G(M)$，$\widehat{H}^{-1}(G, M) = {}_{\operatorname{N}}M/I_G M$，且 $\widehat{H}^{-2}(G, {\mathbb{Z}}) \cong H_1(G, {\mathbb{Z}}) \cong G^{\mathrm{ab}}$。回忆卷四第 4 章：对有限 Galois 扩张 $L/K$（$G = \operatorname{Gal}(L/K)$），由交叉积构造，相对 Brauer 群典范同构于 $\operatorname{Br}(L/K) \cong H^2(G, L^\times)$；取直极限得 $\operatorname{Br}(K) \cong H^2(\operatorname{Gal}(K^{\mathrm{sep}}/K), (K^{\mathrm{sep}})^\times)$。

> [!IMPORTANT] 命题 10.6（非分歧扩张的单位上同调与局部 Brauer 不变量）
> 设 $L/K$ 为非阿基米德局部域的有限非分歧扩张，次数为 $n$，Galois 群 $G = \operatorname{Gal}(L/K) = \langle \operatorname{Frob}_{L/K} \rangle$ 为循环群。
>
> 1. 对一切整数 $r \in {\mathbb{Z}}$，有 $\widehat{H}^r(G, {\mathcal{O}}_L^\times) = 0$；特别地，范数映射 $\operatorname{N}_{L/K} : {\mathcal{O}}_L^\times \to {\mathcal{O}}_K^\times$ 是满射。
> 2. 赋值映射诱导同构序列
>
> $$
> \operatorname{Br}(L/K) \cong H^2(G, L^\times) \xrightarrow[\sim]{\operatorname{ord}_L} H^2(G, {\mathbb{Z}})
>       \xleftarrow[\sim]{\delta} \operatorname{Hom}(G, {\mathbb{Q}}/{\mathbb{Z}}) \xrightarrow[\sim]{\operatorname{ev}_{\operatorname{Frob}}} \frac{1}{n}{\mathbb{Z}}/{\mathbb{Z}}. \tag{10.5}
> $$
>
>     取遍所有有限非分歧扩张得同构 $\operatorname{inv}_K : \operatorname{Br}(K^{\mathrm{un}}/K) \xrightarrow{\sim} {\mathbb{Q}}/{\mathbb{Z}}$。进而任意中心单 $K$-代数均在某个非分歧扩张上分裂，故**局部 Hasse 不变量**（local Hasse invariant）给出同构 $\operatorname{inv}_K : \operatorname{Br}(K) \xrightarrow{\sim} {\mathbb{Q}}/{\mathbb{Z}}$（而阿基米德情形为 $\operatorname{inv}_{\mathbb{R}} : \operatorname{Br}({\mathbb{R}}) \xrightarrow{\sim} \frac{1}{2}{\mathbb{Z}}/{\mathbb{Z}}$ 与 $\operatorname{Br}({\mathbb{C}}) = 0$）。

**证明.** (1) 因 $L/K$ 非分歧，可取 $K$ 的一致化元 $\varpi$ 同时作 $L$ 的一致化元，故 $L^\times \cong {\mathcal{O}}_L^\times \times \varpi^{\mathbb{Z}} \cong {\mathcal{O}}_L^\times \times {\mathbb{Z}}$ 作为 $G$-模（$G$ 平凡作用于 ${\mathbb{Z}}$）。由 Hilbert 定理 90（卷四第 6 章），$H^1(G, L^\times) = 0$，故其直和项 $H^1(G, {\mathcal{O}}_L^\times) = 0$。因 $G$ 循环，Tate 上同调周期为 $2$，只须再证 $\widehat{H}^0(G, {\mathcal{O}}_L^\times) = 0$，即 $\operatorname{N}_{L/K}({\mathcal{O}}_L^\times) = {\mathcal{O}}_K^\times$。考察高阶单位群滤过 $U_L^{(m)} \coloneqq 1 + \varpi^m {\mathcal{O}}_L$（$m \ge 1$）：

- ${\mathcal{O}}_L^\times / U_L^{(1)} \cong \kappa_L^\times$，且有限域扩张 $\kappa_L/\kappa_K$ 的范数 $\kappa_L^\times \to \kappa_K^\times$ 为满射（因 $|\kappa_L^\times| = q^n - 1$ 且范数为 $x \mapsto x^{(q^n-1)/(q-1)}$）；
- 对 $m \ge 1$，映射 $1 + a\varpi^m \mapsto \bar{a}$ 给出 $G$-模同构 $U_L^{(m)}/U_L^{(m+1)} \cong \kappa_L^+$，而范数在商上诱导迹映射 $\operatorname{Tr}_{\kappa_L/\kappa_K} : \kappa_L \to \kappa_K$，因有限域可分故迹映射亦为满射。

  给定任意 $u \in {\mathcal{O}}_K^\times$，逐阶选取 $x_0 \in {\mathcal{O}}_L^\times$ 与 $x_m \in U_L^{(m)}$ 使 $u \cdot \operatorname{N}(x_0\cdots x_m)^{-1} \in U_K^{(m+1)}$；由 $L$ 的完备性，乘积 $x = \prod_{m=0}^\infty x_m \in {\mathcal{O}}_L^\times$ 收敛且满足 $\operatorname{N}_{L/K}(x) = u$。

  (2) 由 $L^\times \cong {\mathcal{O}}_L^\times \times {\mathbb{Z}}$ 及 $\widehat{H}^r(G, {\mathcal{O}}_L^\times) = 0$，赋值 $\operatorname{ord}_L$ 诱导 $H^2(G, L^\times) \xrightarrow{\sim} H^2(G, {\mathbb{Z}})$。短正合列 $0 \to {\mathbb{Z}} \to {\mathbb{Q}} \to {\mathbb{Q}}/{\mathbb{Z}} \to 0$ 因 ${\mathbb{Q}}$ 唯一可除而给出连接同构 $\delta : H^1(G, {\mathbb{Q}}/{\mathbb{Z}}) = \operatorname{Hom}(G, {\mathbb{Q}}/{\mathbb{Z}}) \xrightarrow{\sim} H^2(G, {\mathbb{Z}})$；在生成元 $\operatorname{Frob}_{L/K}$ 处求值即得 $\frac{1}{n}{\mathbb{Z}}/{\mathbb{Z}}$。最后，任意中心除环 $D/K$（维数 $m^2$）均含一个次数为 $m$ 的非分歧极大子域。事实上延拓赋值的分歧指数 $e$ 由约化范数公式知至多为 $m$，剩余除环由 Wedderburn 小定理为有限域，剩余次数 $f$ 满足 $ef=m^2$。提升剩余域生成元至 $D$，所得交换子域次数至少为 $f$，又至多为 $m$，故 $e=f=m$ 且该子域非分歧，从而 $D$ 被非分歧扩张分裂，即 $\operatorname{Br}(K) = \operatorname{Br}(K^{\mathrm{un}}/K)$。 $\blacksquare$

由 Brauer 群直达互反映射的同调桥梁正是 Tate–Nakayama 定理。

> [!IMPORTANT] 定理 10.7（Tate–Nakayama 定理）
> 设 $G$ 为有限群，$M$ 为 $G$-模。假设存在类 $u \in H^2(G, M)$，使得对 $G$ 的每一个子群 $H \le G$（等价地，对每个素数 $p$ 的 $p$-Sylow 子群及其子群）：
>
> 1. $H^1(H, M) = 0$；
> 2. $H^2(H, M)$ 是阶为 $|H|$ 的循环群，且由限制类 $\operatorname{Res}^G_H(u)$ 生成。
>
>   则对一切 $r \in {\mathbb{Z}}$，与基本类 $u$ 的杯积（cup product）诱导同构
>
> $$
> \cup\, u : \widehat{H}^r(G, {\mathbb{Z}}) \xrightarrow{\ \sim\ } \widehat{H}^{r+2}(G, M).
> $$
>
>   特别地，取 $r = -2$ 给出典范同构
>
> $$
> G^{\mathrm{ab}} \cong \widehat{H}^{-2}(G, {\mathbb{Z}}) \xrightarrow[\sim]{\ \cup\, u\ } \widehat{H}^0(G, M) = M^G/\operatorname{N}_G(M). \tag{10.6}
> $$

**证明要点.** 核心方法是维度平移（dimension shifting）与上同调平凡性判准（卷四第 6 章）：先取代表 $u \in H^2(G, M)$ 的正规化 $2$-上循环 $f : G \times G \to M$，构造扩张 $G$-模 $M(f) \coloneqq M \oplus \bigoplus_{\sigma \neq 1} {\mathbb{Z}} x_\sigma$（约定 $x_1 = 0$），令群作用由 $\sigma x_\tau = x_{\sigma\tau} - x_\sigma + f(\sigma, \tau)$ 定义，从而得到短正合列 $0 \to M \to M(f) \to I_G \to 0$（其中 $I_G = \ker({\mathbb{Z}}[G] \to {\mathbb{Z}})$ 为增广理想）。在长正合列中，连接同态 $\delta : H^1(H, I_G) \cong \widehat{H}^0(H, {\mathbb{Z}}) \to H^2(H, M)$ 恰好对应与 $\operatorname{Res}^G_H(u)$ 的杯积。假设 (1)–(2) 表明对每个子群 $H \le G$，都有 $H^1(H, M(f)) = 0$ 且 $H^2(H, M(f)) = 0$。由 Tate 的上同调平凡性准则（若有限群 $G$ 的模 $C$ 对所有 $p$-Sylow 子群 $H$ 在相邻两阶满足 $\widehat{H}^q(H, C) = \widehat{H}^{q+1}(H, C) = 0$，则对一切 $r \in {\mathbb{Z}}$ 有 $\widehat{H}^r(H, C) = 0$），$M(f)$ 是上同调平凡模。于是在短正合列 $0 \to M \to M(f) \to I_G \to 0$ 与 $0 \to I_G \to {\mathbb{Z}}[G] \to {\mathbb{Z}} \to 0$ 引发的长正合列中，两次连接同态皆为同构，合成即给出 $\widehat{H}^r(G, {\mathbb{Z}}) \xrightarrow{\sim} \widehat{H}^{r+1}(G, I_G) \xrightarrow{\sim} \widehat{H}^{r+2}(G, M)$，恰好等于与 $u$ 的杯积。 $\blacksquare$

> [!IMPORTANT] 定理 10.8（局部类域论主定理与局部存在定理）
> 设 $K$ 为非阿基米德局部域。
>
> 1. **（局部互反律）**存在唯一的连续同态（具有稠密像）$\operatorname{rec}_K : K^\times \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$，满足：
>
> - 对任意有限非分歧扩张 $L/K$ 与任意一致化元 $\varpi \in K^\times$，$\operatorname{rec}_K(\varpi)|_L = \operatorname{Frob}_{L/K}$；
> - 对任意有限阿贝尔扩张 $L/K$，$\operatorname{rec}_K$ 诱导同构 $\operatorname{rec}_{L/K} : K^\times/\operatorname{N}_{L/K}(L^\times) \xrightarrow{\sim} \operatorname{Gal}(L/K)$。
> 2. **（函子性）**对有限扩张 $E/K$，有 $\operatorname{rec}_K \circ \operatorname{N}_{E/K} = \operatorname{res}_{E^{\mathrm{ab}}/K^{\mathrm{ab}}} \circ \operatorname{rec}_E$；对有限 Galois 扩张 $L/K$，$\operatorname{rec}_K$ 投影到 $\operatorname{Gal}((L\cap K^{\mathrm{ab}})/K)$ 后的核为 $\operatorname{N}_{L/K}(L^\times)$ 且 $K^\times/\operatorname{N}_{L/K}(L^\times) \cong \operatorname{Gal}(L/K)^{\mathrm{ab}}$。
> 3. **（局部存在定理）**映射 $L \mapsto \operatorname{N}_{L/K}(L^\times)$ 建立 $K$ 的有限阿贝尔扩张与 $K^\times$ 的有限指数开子群之间的反序双射（当 $\operatorname{char} K = 0$ 时，$K^\times$ 的每个有限指数子群自动是开子群）。

**证明.** 对有限 Galois 扩张 $L/K$（$G = \operatorname{Gal}(L/K)$），需要验证 $G$-模 $L^\times$ 满足定理 10.7 的条件。首先，对任意子群 $H = \operatorname{Gal}(L/E) \le G$，Hilbert 定理 90 给出 $H^1(H, L^\times) = 0$。其次，检验 Brauer 不变量的限制相容性：对任意中间域 $E/K$，有交换关系

$$
\operatorname{inv}_E(\operatorname{Res}^K_E \alpha) = [E : K]\,\operatorname{inv}_K(\alpha) \qquad (\alpha \in \operatorname{Br}(K)). \tag{10.7}
$$

  事实上，先对非分歧 $E/K$ 直接由 $\operatorname{Frob}_{E^{\mathrm{un}}/E} = \operatorname{Frob}_{K^{\mathrm{un}}/K}^{[E:K]}$ 与定义 (10.5) 得出；对一般有限扩张 $E/K$（分歧指数 $e$、剩余次数 $f$），由 $\operatorname{ord}_E|_{K^\times} = e\,\operatorname{ord}_K$ 及 Frobenius $f$ 次方，两者之积恰为 $ef = [E:K]$。由 (10.7) 及正合列 $0 \to \operatorname{Br}(L/E) \to \operatorname{Br}(E) \to \operatorname{Br}(L)$，$\operatorname{Br}(L/E) = H^2(H, L^\times)$ 恰为 $\operatorname{inv}_E^{-1}(\frac{1}{[L:E]}{\mathbb{Z}}/{\mathbb{Z}})$，是阶为 $|H| = [L:E]$ 的循环群。取**局部基本类**（local fundamental class）$u_{L/K} \coloneqq \operatorname{inv}_K^{-1}(\frac{1}{[L:K]} \bmod {\mathbb{Z}}) \in H^2(G, L^\times)$，则 $\operatorname{Res}^G_H(u_{L/K})$ 的不变量为 $\frac{[E:K]}{[L:K]} = \frac{1}{|H|}$，恰好生成 $H^2(H, L^\times)$。由此，定理 10.7 立即给出同构 (10.6)；定义 $\operatorname{rec}_{L/K}$ 为其逆映射，并经逆极限拼接成 $\operatorname{rec}_K : K^\times \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$。

  当 $L/K$ 非分歧时，显式计算杯积 $\operatorname{Frob}_{L/K} \cup u_{L/K}$ 可得 $\varpi \bmod \operatorname{N}(L^\times)$，故 $\operatorname{rec}_{L/K}(\varpi) = \operatorname{Frob}_{L/K}$。对局部存在定理 (3)：每个有限指数开子群 $N \le K^\times$ 必包含 $\varpi^{m{\mathbb{Z}}} \times U_K^{(r)}$（即下面 Lubin–Tate 构造的范数子群族 $U_{m, r} = \langle \varpi^m \rangle \times U_K^{(r)}$），只须证明每个 $U_{m, r}$ 均是某个有限阿贝尔扩张的范数群（亦可在含 $n$ 次单位根的情形借助 Kummer 理论与非退化 Hilbert 符号配对完成，参见习题 10.5）。 $\blacksquare$

上述非分歧不变量与局部互反映射的相容性由以下交换图概括：

![矢量示意图](./figures/tikz-b88ecb9aad.svg)

其中基本类 $u_{L/K} \in \operatorname{Br}(L/K)$ 在左侧取不变量 $1/[L:K]$，再通过与 $u_{L/K}$ 的杯积逆向定义 $\operatorname{rec}_{L/K}$。上同调方法优雅地证明了存在性与唯一性，但未给出最大阿贝尔扩张 $K^{\mathrm{ab}}$ 的显式生成元；**Lubin–Tate 理论**通过一维形式群补齐了显式构造。

> [!IMPORTANT] 定理 10.9（Lubin–Tate 形式群与 $K^{\mathrm{ab}}$ 的显式构造）
> 固定非阿基米德局部域 $K$（剩余域 ${\mathbb{F}}_q$）与一致化元 $\varpi \in {\mathcal{O}}_K$。记 $\mathcal{F}_\varpi$ 为满足下列两条件的幂级数 $f(X) \in {\mathcal{O}}_K[\![X]\!]$ 之集：
>
> $$
> f(X) \equiv \varpi X \pmod{\deg 2}, \qquad f(X) \equiv X^q \pmod{\varpi}.
> $$
>
>
> 1. 对每个 $f \in \mathcal{F}_\varpi$，存在唯一的交换一维**形式群律**（formal group law）$F_f(X, Y) \in {\mathcal{O}}_K[\![X, Y]\!]$，以 $f$ 为自同态（即 $f(F_f(X, Y)) = F_f(f(X), f(Y))$），且对每个 $a \in {\mathcal{O}}_K$ 存在唯一幂级数 $[a]_f(X) \in {\mathcal{O}}_K[\![X]\!]$ 满足 $[a]_f(X) \equiv aX \pmod{\deg 2}$ 与 $[a]_f \circ f = f \circ [a]_f$，使 $F_f$ 成为形式 ${\mathcal{O}}_K$-模。
> 2. 对每个 $n \ge 1$，记 $f^{(n)} \coloneqq f \circ \cdots \circ f$（$n$ 次复合），令 $\Lambda_{f, n} \coloneqq \{\alpha \in {\mathfrak{m}}_{\overline{K}} : f^{(n)}(\alpha) = 0\}$ 为 $\varpi^n$-挠点模（在 $F_f$ 的加法下同构于 ${\mathcal{O}}_K/\varpi^n{\mathcal{O}}_K$）。置 $K_{\varpi, n} \coloneqq K(\Lambda_{f, n})$ 与 $K_\varpi \coloneqq \bigcup_{n \ge 1} K_{\varpi, n}$。则：
>
> - $K_{\varpi, n}/K$ 为全分歧阿贝尔扩张，次数 $q^{n-1}(q-1)$，且对任意 $u \in {\mathcal{O}}_K^\times$ 存在唯一 $\sigma_u \in \operatorname{Gal}(K_{\varpi, n}/K)$ 使 $\sigma_u(\alpha) = [u]_f(\alpha)$（$\forall \alpha \in \Lambda_{f, n}$），诱导同构 $({\mathcal{O}}_K/\varpi^n{\mathcal{O}}_K)^\times \xrightarrow{\sim} \operatorname{Gal}(K_{\varpi, n}/K)$；
> - 域 $K_{\varpi, n}$ 与 $K_\varpi$ 仅依赖 $\varpi$ 而与 $f \in \mathcal{F}_\varpi$ 的选取无关，且 $\operatorname{N}_{K_{\varpi, n}/K}(K_{\varpi, n}^\times) = \langle \varpi \rangle \times U_K^{(n)}$；
> - $K^{\mathrm{ab}} = K_\varpi \cdot K^{\mathrm{un}}$（线性不交），且在 $\operatorname{rec}_K$ 下，对一切 $u \in {\mathcal{O}}_K^\times$ 与 $\alpha \in \Lambda_{f, n}$ 满足 $\operatorname{rec}_K(u)(\alpha) = [u^{-1}]_f(\alpha)$，而 $\operatorname{rec}_K(\varpi)$ 固定 $K_\varpi$ 并在 $K^{\mathrm{un}}$ 上充当 Frobenius。

**证明要点.** 核心代数引理是：对任意 $f, g \in \mathcal{F}_\varpi$ 与线性型 $L(X_1, \dots, X_m) = \sum c_i X_i \in {\mathcal{O}}_K[X_1, \dots, X_m]$，存在唯一幂级数 $\Phi \in {\mathcal{O}}_K[\![X_1, \dots, X_m]\!]$ 满足 $\Phi \equiv L \pmod{\deg 2}$ 且 $f(\Phi(X)) = \Phi(g(X_1), \dots, g(X_m))$。归纳逐次定系数即可：若已定到 $r$ 次，比较 $r+1$ 次齐次项，条件 $f \equiv X^q \pmod{\varpi}$ 迫使差项系数在模 $\varpi$ 下为零，除以 $\varpi - \varpi^{r+1} = \varpi(1 - \varpi^r)$（其中 $1 - \varpi^r \in {\mathcal{O}}_K^\times$）唯一确定 $r+1$ 次项。应用此引理：(i) 取 $g = f$、$L = X + Y$ 得形式群律 $F_f$（唯一性自动推出结合律与交换律）；(ii) 取 $L = aX$ 得 ${\mathcal{O}}_K$-作用 $[a]_f$；(iii) 对不同 $f, g \in \mathcal{F}_\varpi$ 取 $L = X$ 得形式群同构 $\theta : F_g \xrightarrow{\sim} F_f$，故 $K_{\varpi, n}$ 不依赖 $f$。选定多项式 $f(X) = \varpi X + X^q \in \mathcal{F}_\varpi$，由 Eisenstein 判准知 $f^{(n)}(X)/f^{(n-1)}(X)$ 为次数 $q^{n-1}(q-1)$ 的 Eisenstein 多项式，立得 $K_{\varpi, n}/K$ 全分歧，且一致化元 $\pi_n \in \Lambda_{f, n}\setminus \Lambda_{f, n-1}$ 满足 $\operatorname{N}_{K_{\varpi, n}/K}(-\pi_n) = \varpi$（由 Eisenstein 极小多项式 $f^{(n)}(X)/f^{(n-1)}(X)$ 的常数项为 $\varpi$ 立得）。因 $\pi_n$ 的零化理想为 $(\varpi^n)$，其生成的子模有 $q^n$ 个元素，已穷尽 $f^{(n)}$ 的根，故 $K_{\varpi,n}=K(\pi_n)$。于是 $\operatorname{Gal}(K_{\varpi,n}/K)$ 忠实作用于 $\Lambda_{f,n}$，比较阶数即得它与 $\operatorname{Aut}_{{\mathcal{O}}_K}(\Lambda_{f,n})\cong({\mathcal{O}}_K/\varpi^n{\mathcal{O}}_K)^\times$ 同构。单位群到该自同构群的映射核为 $U_K^{(n)}$。由 Lubin–Tate 显式互反律，$\operatorname{rec}_K(u)$ 在此模上作用为 $[u^{-1}]_f$，结合 $\varpi$ 是范数即得上述范数群。最后，因 $\langle \varpi^m \rangle \times U_K^{(n)} = \operatorname{N}(K_{\varpi, n} \cdot K^{\mathrm{un}}_m)$ 构成 $K^\times$ 的有限指数开子群余终族，结合定理 10.8 立得 $K^{\mathrm{ab}} = K_\varpi \cdot K^{\mathrm{un}}$。 $\blacksquare$

> [!IMPORTANT] 推论 10.10（局部 Kronecker–Weber 定理）
> 对任意素数 $p$，局部域 ${\mathbb{Q}}_p$ 的最大阿贝尔扩张由全体单位根生成：
>
> $$
> {\mathbb{Q}}_p^{\mathrm{ab}} = \bigcup_{m \ge 1} {\mathbb{Q}}_p(\mu_m).
> $$

**证明.** 对 $K = {\mathbb{Q}}_p$、$\varpi = p$，考察多项式 $f(X) \coloneqq (1 + X)^p - 1 = pX + \sum_{k=2}^{p-1}\binom{p}{k}X^k + X^p \in {\mathbb{Z}}_p[X]$。显然 $f(X) \equiv pX \pmod{\deg 2}$ 且 $f(X) \equiv X^p \pmod{p}$，故 $f \in \mathcal{F}_p$。其对应的形式群律恰为乘法形式群 $F_f(X, Y) = X + Y + XY = (1+X)(1+Y) - 1$，而 $f^{(n)}(X) = (1 + X)^{p^n} - 1$。于是挠点集为 $\Lambda_{f, n} = \{\zeta - 1 : \zeta \in \mu_{p^n}\}$，故 $({\mathbb{Q}}_p)_p = \bigcup_{n \ge 1} {\mathbb{Q}}_p(\mu_{p^n})$。另一方面，${\mathbb{Q}}_p^{\mathrm{un}} = \bigcup_{p \nmid k} {\mathbb{Q}}_p(\mu_k)$（非分歧扩张由与 $p$ 互素阶单位根生成）。由定理 10.9(2)，${\mathbb{Q}}_p^{\mathrm{ab}} = ({\mathbb{Q}}_p)_p \cdot {\mathbb{Q}}_p^{\mathrm{un}} = \bigcup_{m \ge 1} {\mathbb{Q}}_p(\mu_m)$。 $\blacksquare$

> **注 10.11（局部 Lubin–Tate 构造与全局 Hilbert 第十二问题）**：
  Lubin–Tate 定理彻底解决了任意局部域的最大阿贝尔扩张显式生成问题：在最大非分歧扩张上添入一致化元 $\varpi$ 对应的形式群挠点即可。与之形成鲜明对比的是数域上的 **Hilbert 第十二问题**（Hilbert's twelfth problem，“青春之梦”）：寻求解析函数的特殊值显式生成任意数域 $K$ 的最大阿贝尔扩张 $K^{\mathrm{ab}}$。目前仅在 $K = {\mathbb{Q}}$（指数函数 $e^{2\pi i z}$ 在有理点的值给出分圆域）与虚二次域 $K = {\mathbb{Q}}(\sqrt{-d})$（复乘椭圆曲线的 $j$-不变量与 Weber 函数挠点值，参见第 3 章与第 15 章）两类情形得到完全解答；对实二次域与一般数域仍是代数数论的核心悬案。

## 10.3 整体类域论、Artin 互反律与 Chebotarev 密度定理

现在将局部类域论拼装为数域 $K$ 上的整体理论。核心技术难关在于计算有限 Galois 扩张 $L/K$（$G = \operatorname{Gal}(L/K)$）的 Idèle 类群上同调 $H^r(G, C_L)$。当 $G$ 为循环群时，对满足 $\widehat{H}^0(G, M)$ 与 $\widehat{H}^1(G, M)$ 均有限的 $G$-模 $M$，定义**Herbrand 商**（Herbrand quotient）

$$
h(M) \coloneqq \frac{|\widehat{H}^0(G, M)|}{|\widehat{H}^1(G, M)|} \in {\mathbb{Q}}_{>0}.
$$

由循环群 Tate 上同调的 $2$-周期性，Herbrand 商具有两条基本性质：(a) 对短正合列 $0 \to M' \to M \to M'' \to 0$，若其中两个模的 Herbrand 商有定义，则第三个亦有定义且 $h(M) = h(M')h(M'')$；(b) 对任意有限 $G$-模 $F$，有 $h(F) = 1$。

> [!IMPORTANT] 命题 10.12（Idèle 类群上同调的第一不等式与第二不等式）
> 设 $L/K$ 为数域的有限循环扩张，次数为 $n = [L:K]$，$G = \operatorname{Gal}(L/K)$。
>
> 1. **（第一不等式）**Herbrand 商满足 $h(C_L) = n$，因而
>
> $$
> [C_K : \operatorname{N}_{L/K}(C_L)] = |\widehat{H}^0(G, C_L)| = n \cdot |\widehat{H}^1(G, C_L)| \ge n.
> $$
> 2. **（第二不等式）**$[C_K : \operatorname{N}_{L/K}(C_L)] \le n$。联立 (1) 立得 $|\widehat{H}^0(G, C_L)| = n$ 且 $H^1(G, C_L) = 0$。更一般地，对任意有限 Galois 扩张 $L/K$ 均有 $H^1(\operatorname{Gal}(L/K), C_L) = 0$，且 $|H^2(\operatorname{Gal}(L/K), C_L)|$ 整除 $[L:K]$。

**证明.** (1) 选取包含 $M_K^\infty$、全部在 $L/K$ 中分歧的位且充分大的有限位集 $S \subset M_K$，使得 $S$ 上方的位集 $S_L \subset M_L$ 生成理想类群 $\operatorname{Cl}(L)$。置 $S$-Idèle 群 $\mathbb{I}_{L, S} \coloneqq \prod_{w \in S_L} L_w^\times \times \prod_{w \notin S_L} {\mathcal{O}}_w^\times$ 与 $S$-单位群 $L_S^\times \coloneqq L^\times \cap \mathbb{I}_{L, S}$。由 $S_L$ 生成 $\operatorname{Cl}(L)$ 可得 $\mathbb{I}_L = L^\times \mathbb{I}_{L, S}$，故有 $G$-模同构 $C_L = \mathbb{I}_L/L^\times \cong \mathbb{I}_{L, S}/L_S^\times$，从而 $h(C_L) = h(\mathbb{I}_{L, S})/h(L_S^\times)$。分别计算分子与分母：

- *分子 $h(\mathbb{I}_{L, S})$*：对每个 $v \in M_K$，任选上方一个位 $w \mid v$ 并记分解群 $D_w = \operatorname{Gal}(L_w/K_v)$，则 $\prod_{w' \mid v} L_{w'}^\times \cong \operatorname{Ind}_{D_w}^G L_w^\times$。由 Shapiro 引理（卷四第 6 章），对 $v \notin S$（非分歧）由命题 10.6(1) 有 $\widehat{H}^r(D_w, {\mathcal{O}}_w^\times) = 0$，故所有 $v \notin S$ 的分量上同调为零；对 $v \in S$，由局部类域论（或局部 Herbrand 商，实/复情形直接验算）有 $h_{D_w}(L_w^\times) = |D_w| = [L_w : K_v]$。由此

$$
h(\mathbb{I}_{L, S}) = \prod_{v \in S} [L_w : K_v].
$$
- *分母 $h(L_S^\times)$*：对数映射 $\ell : L_S^\times \to {\mathbb{R}}^{S_L}$，$x \mapsto (\ln|x|_w)_{w \in S_L}$，其核为有限根群 $\mu_L$，且由广义 Dirichlet $S$-单位定理，像为满足 $\sum_{w \in S_L} y_w = 0$ 的超平面 $H_S \subset {\mathbb{R}}^{S_L}$ 中的满秩 $G$-不变格。另一方面，考察置换格 $Y_S \coloneqq \bigoplus_{v \in S} \operatorname{Ind}_{D_w}^G {\mathbb{Z}}$ 及其增广核 $Y_S^0 \coloneqq \ker(Y_S \to {\mathbb{Z}})$，易见 $Y_S^0 \otimes_{\mathbb{Z}} {\mathbb{R}} \cong H_S$ 作为 ${\mathbb{R}}[G]$-模。在有限群有理表示下，同构的 ${\mathbb{R}}[G]$-模包含互成有限指数的 $G$-稳定格；因有限模的 Herbrand 商为 $1$，立得

$$
h(L_S^\times) = h(Y_S^0) = \frac{h(Y_S)}{h({\mathbb{Z}})} = \frac{\prod_{v \in S} h_{D_w}({\mathbb{Z}})}{h_G({\mathbb{Z}})} = \frac{\prod_{v \in S} [L_w : K_v]}{n}
$$

    （这里用到循环群对平凡模 ${\mathbb{Z}}$ 的 Herbrand 商为 $h_H({\mathbb{Z}}) = |\widehat{H}^0(H, {\mathbb{Z}})|/|\widehat{H}^1(H, {\mathbb{Z}})| = |H|/1 = |H|$）。

  两式相除即得 $h(C_L) = n$。

  (2) 记 $X$ 为 $C_K/\operatorname{N}_{L/K}(C_L)$ 的特征群，阶为 $h$。此商由 (1) 有限，且范数像在 $C_K$ 中闭（范数一部分紧，正实因子上满射），故这些特征都是连续的。对完全分裂的有限位 $v$，局部范数满射，故每个 $\chi\in X$ 在该位都平凡。由特征正交性，其余不分歧位的一阶 Euler 项求和非负。于是当实数 $s\to1^+$ 时，取有限位 $L$-函数，有

$$
\log\left|\prod_{\chi\in X} L(s,\chi)\right|
    \ge h\sum_{v\ \text{完全分裂}} q_v^{-s}+O(1)
    =\frac hn\log\zeta_L(s)+O(1).
$$

  末式因非完全分裂的不分歧位的剩余次数至少为 $2$，高次项之和有界。由定理 10.5，左端至多为 $\log(1/(s-1))+O(1)$，而 $\zeta_L$ 在 $1$ 有单极点，故 $h\le n$。结合 (1) 得循环情形。对一般有限 Galois 群，先对各 Sylow 子群按循环商逐层用膨胀–限制正合列归纳（$C_L^H=C_{L^H}$ 由 Hilbert 定理 90 得出），再以限制与余限制控制各素数部分，即得 $H^1(G,C_L)=0$ 且 $|H^2(G,C_L)|\mid |G|$。 $\blacksquare$

由命题 10.12，对任意循环分圆扩张（进而一切有限 Galois 扩张）可把局部不变量之和拼合为整体基本类，一举确立 Brauer 群的局部–整体正合列与整体 Artin 互反律。

> [!IMPORTANT] 定理 10.13（整体 Artin 互反律、射类群翻译与 ABHN 正合列）
> 设 $K$ 为数域。
>
> 1. **（Albert–Brauer–Hasse–Noether 正合列）**对每个位 $v \in M_K$，限制映射 $\operatorname{Br}(K) \to \operatorname{Br}(K_v)$ 与局部不变量 $\operatorname{inv}_v : \operatorname{Br}(K_v) \hookrightarrow {\mathbb{Q}}/{\mathbb{Z}}$ 拼合为短正合列
>
> $$
> 0 \longrightarrow \operatorname{Br}(K) \longrightarrow \bigoplus_{v \in M_K} \operatorname{Br}(K_v)
>       \xrightarrow{\ \sum_v \operatorname{inv}_v\ } {\mathbb{Q}}/{\mathbb{Z}} \longrightarrow 0. \tag{10.8}
> $$
>
>     特别地，中心单 $K$-代数在 $K$ 上分裂当且仅当它在所有完备化 $K_v$ 上分裂（包含二次型与四元数代数的 Hasse 原理）。
> 2. **（整体 Idèle 互反律）**定义整体互反映射 $\operatorname{rec}_K : \mathbb{I}_K \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$ 为局部互反映射的乘积（在每个有限阿贝尔子扩张上仅有有限项非平凡） $\operatorname{rec}_K((x_v)_v) \coloneqq \prod_{v \in M_K} \operatorname{rec}_{K_v}(x_v)$。则 $\operatorname{rec}_K$ 在主 Idèle 群 $K^\times$ 上恒为 $1$（**互反律乘积公式**），从而诱导具有稠密像的连续同态 $\operatorname{rec}_K : C_K = \mathbb{I}_K/K^\times \to \operatorname{Gal}(K^{\mathrm{ab}}/K)$，对任意有限阿贝尔扩张 $L/K$ 给出同构
>
> $$
> \operatorname{rec}_{L/K} : C_K/\operatorname{N}_{L/K}(C_L) \xrightarrow{\ \sim\ } \operatorname{Gal}(L/K).
> $$
> 3. **（整体存在定理与古典射类群对应）**映射 $L \mapsto \operatorname{N}_{L/K}(C_L)$ 建立 $K$ 的有限阿贝尔扩张与 $C_K$ 的有限指数开子群之间的反序双射。具体地，对任意**模**（modulus）${\mathfrak{m}} = {\mathfrak{m}}_0 {\mathfrak{m}}_\infty$（${\mathfrak{m}}_0 \subseteq {\mathcal{O}}_K$ 为非零整理想，${\mathfrak{m}}_\infty$ 为若干实位之形式积），定义开子群
>
> $$
> U_{\mathfrak{m}} \coloneqq \prod_{v \mid {\mathfrak{m}}_\infty} {\mathbb{R}}_{>0} \times \prod_{\substack{v \in M_K^\infty \\ v \nmid {\mathfrak{m}}_\infty}} K_v^\times
>       \times \prod_{v \mid {\mathfrak{m}}_0} \bigl(1 + {\mathfrak{p}}_v^{v({\mathfrak{m}}_0)}{\mathcal{O}}_v\bigr)
>       \times \prod_{v \nmid {\mathfrak{m}}_0} {\mathcal{O}}_v^\times \subset \mathbb{I}_K.
> $$
>
>     则商群 $\mathbb{I}_K/(K^\times U_{\mathfrak{m}})$ 典范同构于**射类群**（ray class group）$C_{\mathfrak{m}} \coloneqq \mathcal{I}_K^{S({\mathfrak{m}})}/P_{{\mathfrak{m}}, 1}$（其中 $P_{{\mathfrak{m}}, 1}$ 由满足 $\alpha \equiv 1 \pmod{{\mathfrak{m}}_0}$ 且在 $v \mid {\mathfrak{m}}_\infty$ 处 $\alpha > 0$ 的主理想 $(\alpha)$ 构成），其对应扩张 $K_{\mathfrak{m}}/K$ 为模 ${\mathfrak{m}}$ 的**射类域**（ray class field），且对每个不整除 ${\mathfrak{m}}$ 的素理想 ${\mathfrak{p}}$，局部一致化元 $\varpi_{\mathfrak{p}}$ 在 $\operatorname{rec}_K$ 下的像恰为 Frobenius 元（Artin 符号）$({\mathfrak{p}}, K_{\mathfrak{m}}/K)$。

**证明要点.** (1) 与 (2) 通过短正合列 $1 \to L^\times \to \mathbb{I}_L \to C_L \to 1$ 的长上同调正合列一并导出：由 Hilbert 定理 90（$H^1(G, L^\times) = 0$）与命题 10.12(2)（$H^1(G, C_L) = 0$），取 $G = \operatorname{Gal}(L/K)$ 得正合列

$$
0 \to \operatorname{Br}(L/K) \to H^2(G, \mathbb{I}_L) \to H^2(G, C_L),
$$

  其中 $H^2(G, \mathbb{I}_L) \cong \bigoplus_{v \in M_K} \operatorname{Br}(L_w/K_v)$。首先对分圆扩张验证互反律乘积公式 $\prod_v \operatorname{rec}_{K_v}(x) = 1$（对 $x \in K^\times$），从而证明局部不变量之和映射 $\sum_v \operatorname{inv}_v : H^2(G, \mathbb{I}_L) \to {\mathbb{Q}}/{\mathbb{Z}}$ 在 $\operatorname{Br}(L/K)$ 上为零，并在 $H^2(G, C_L)$ 上诱导单射不变量 $\operatorname{inv}_{L/K} : H^2(G, C_L) \hookrightarrow \frac{1}{[L:K]}{\mathbb{Z}}/{\mathbb{Z}}$。先借分圆域压出 $H^2(G, C_L)$ 的阶下界等于 $[L:K]$，再与命题 10.12(2) 的整除性结合即得同构 $\operatorname{inv}_{L/K} : H^2(G, C_L) \xrightarrow{\sim} \frac{1}{[L:K]}{\mathbb{Z}}/{\mathbb{Z}}$。于是对 $C_L$ 亦可应用定理 10.7（Tate–Nakayama 定理），取**整体基本类** $u_{L/K} \coloneqq \operatorname{inv}_{L/K}^{-1}(1/[L:K])$，杯积逆映射给出全局同构 $C_K/\operatorname{N}_{L/K}(C_L) \xrightarrow{\sim} G^{\mathrm{ab}}$，且与局部杯积完全相容（由此立得整体乘积公式与 ABHN 正合列 (10.8)）。

  (3) 整体存在定理通过 Kummer 理论对素数指数子群构造范数核（同样借助 Hilbert 符号与上述正合列）证明每个 $K^\times U_{\mathfrak{m}}$ 均含某个有限阿贝尔扩张的范数群。至于同构 $\mathbb{I}_K/(K^\times U_{\mathfrak{m}}) \cong C_{\mathfrak{m}}$，由弱逼近定理，每个 Idèle 均可乘以某个 $x \in K^\times$ 使其在 $v \mid {\mathfrak{m}}$ 处落入 $U_{{\mathfrak{m}}, v}$，再经理想映射 $(y_v) \mapsto \prod_{{\mathfrak{p}} \nmid {\mathfrak{m}}_0} {\mathfrak{p}}^{v_{\mathfrak{p}}(y_{\mathfrak{p}})}$ 即诱导双向互逆的群同构。 $\blacksquare$

整体与局部的 Brauer 群及互反映射的关系可汇总为以下交换图：

![矢量示意图](./figures/tikz-a407636441.svg)

> [!IMPORTANT] 推论 10.14（Hilbert 类域、主理想定理与全局 Kronecker–Weber 定理）
> 1. **（Hilbert 类域）**取平凡模 ${\mathfrak{m}} = 1$，对应的射类域 $H/K$ 是 $K$ 的最大处处不分歧阿贝尔扩张（含所有实位不变为复位），称为 **Hilbert 类域**（Hilbert class field）。Artin 映射诱导同构 $\operatorname{Cl}(K) \xrightarrow{\sim} \operatorname{Gal}(H/K)$，且 ${\mathcal{O}}_K$ 的素理想 ${\mathfrak{p}}$ 在 $H$ 中完全分裂当且仅当 ${\mathfrak{p}}$ 为主理想。
> 2. **（主理想定理，Principal Ideal Theorem）**对数域 $K$ 的任意理想 ${\mathfrak{a}} \subseteq {\mathcal{O}}_K$，将其扩张到 Hilbert 类域 $H$ 的整数环中必为主理想：${\mathfrak{a}}{\mathcal{O}}_H = \alpha{\mathcal{O}}_H$（$\alpha \in {\mathcal{O}}_H$）。
> 3. **（全局 Kronecker–Weber 定理）**${\mathbb{Q}}$ 的每个有限阿贝尔扩张均包含在某个分圆域 ${\mathbb{Q}}(\zeta_m)$ 之中。

**证明.** (1) 当 ${\mathfrak{m}} = 1$ 时，$U_1 = \prod_{v \in M_K^\infty} K_v^\times \times \prod_{v \in M_K^0} {\mathcal{O}}_v^\times$，由局部类域论，扩张在位 $v$ 处不分歧当且仅当局部单位群（实位为 ${\mathbb{R}}^\times$）落入局部范数群，故 $K_1 = H$ 恰为最大处处不分歧阿贝尔扩张，且 $\operatorname{Gal}(H/K) \cong C_1 = \operatorname{Cl}(K)$。素理想 ${\mathfrak{p}}$ 在 $H$ 中完全分裂当且仅当 $({\mathfrak{p}}, H/K) = 1$，等价于 $[{\mathfrak{p}}] = 1 \in \operatorname{Cl}(K)$，即 ${\mathfrak{p}}$ 为主理想。

  (2) 设 $H_2$ 为 $H$ 的 Hilbert 类域。因 $H_2$ 是 $H$ 的最大处处不分歧阿贝尔扩张，它在 $K$ 上正规，故 $H_2/K$ 为有限 Galois 扩张，记 $G \coloneqq \operatorname{Gal}(H_2/K)$。由极大性知 $H$ 为 $H_2/K$ 的最大阿贝尔子扩张，故 $\operatorname{Gal}(H_2/H) = [G, G]$（换位子群），且 $\operatorname{Gal}(H/K) = G/[G, G] = G^{\mathrm{ab}}$，$\operatorname{Gal}(H_2/H) = [G, G]/[G, G]^{(1)} = [G, G]^{\mathrm{ab}}$（注意到 $[G, G]$ 本身已是阿贝尔群）。根据类域论对基域扩张的函子性（转移相容定理），理想扩张映射 $j : \operatorname{Cl}(K) \to \operatorname{Cl}(H)$（${\mathfrak{a}} \mapsto {\mathfrak{a}}{\mathcal{O}}_H$）在 Artin 同构下恰好对应有限群论中的**转移同态**（transfer / Verlagerung）

$$
\mathrm{Ver}_{G \to [G, G]} : G^{\mathrm{ab}} \longrightarrow [G, G]^{\mathrm{ab}},
$$

  其由左陪集代表系 $g_1, \dots, g_h \in G$ 定义为 $\mathrm{Ver}(\bar{\sigma}) \coloneqq \prod_{i=1}^h g_{\pi(i)}^{-1}\sigma g_i \bmod [[G, G], [G, G]]$。而 Furtwängler 的纯群论定理断言：对任意有限群 $G$，转移映射 $\mathrm{Ver} : G^{\mathrm{ab}} \to [G, G]^{\mathrm{ab}}$ 恒为零同态。因此 $j : \operatorname{Cl}(K) \to \operatorname{Cl}(H)$ 是零同态，即每个 ${\mathcal{O}}_K$-理想在 ${\mathcal{O}}_H$ 中成为主理想。

  (3) 由局部 Kronecker–Weber 定理（推论 10.10）拼合各分歧素数的局部导子并调用 Minkowski 定理（${\mathbb{Q}}$ 无非平凡处处不分歧扩张），完整步骤见习题 10.3。 $\blacksquare$

#### 例 10.15（${\mathbb{Q}}(\sqrt{-23})$ 的 Hilbert 类域与素理想主性判别）

  考察虚二次域 $K = {\mathbb{Q}}(\sqrt{-23})$，其整数环 ${\mathcal{O}}_K = {\mathbb{Z}}[\frac{1+\sqrt{-23}}{2}]$，类数 $h_K = 3$（三个约化二元二次型为主型 $x^2 + xy + 6y^2$ 与互逆非主型 $2x^2 \pm xy + 3y^2$）。取三次多项式 $f(x) = x^3 - x - 1$，判别式 $\operatorname{disc}(f) = -4(-1)^3 - 27(-1)^2 = -23$。设 $\theta$ 为 $f$ 的一根，则分裂域 $H = K(\theta)$ 是 ${\mathbb{Q}}$ 上的 $S_3$-扩张，且 $[H : K] = 3$。因 $\operatorname{disc}(f) = -23 = d_K$，故仅有 $23$ 在 $H/{\mathbb{Q}}$ 中分歧；在 ${\mathbb{Q}}(\theta)/{\mathbb{Q}}$ 中 $23$ 的分歧指数为 $2$（因 $x^3 - x - 1 \equiv (x - 10)^2(x - 3) \pmod{23}$），而在 $K/{\mathbb{Q}}$ 中 $23$ 的分歧指数亦为 $2$，故由 Abhyankar 引理（分歧指数在 $H/{\mathbb{Q}}$ 中为 $2$）知 $23$ 在 $H/K$ 中*不分歧*。因此 $H/K$ 是处处不分歧的 $3$ 次循环扩张，恰为 $K$ 的 Hilbert 类域。

  对任意素数 $p \neq 23$，按 $\operatorname{Frob}_p \in \operatorname{Gal}(H/{\mathbb{Q}}) \cong S_3$ 的轮换型立刻刻画素理想主性：

1. $\bigl(\frac{-23}{p}\bigr) = -1$：$\operatorname{Frob}_p$ 为对换，$f \bmod p$ 分解为一次乘不可约二次因子；$p$ 在 $K$ 中惰性，故 $(p)$ 为主理想且在 $H/K$ 中完全分裂。
2. $\bigl(\frac{-23}{p}\bigr) = +1$ 且 $p$ 上方素理想 ${\mathfrak{p}}$ 为主理想（等价于 $4p = u^2 + 23v^2$ 有整解，如 $p = 59$ 对应 $4\cdot 59 = 12^2 + 23\cdot 2^2$）：$\operatorname{Frob}_{{\mathfrak{p}}, H/K} = 1$，故 $\operatorname{Frob}_p = e \in S_3$，$f \bmod p$ 分解为三个互异一次因子。
3. $\bigl(\frac{-23}{p}\bigr) = +1$ 且 ${\mathfrak{p}}$ 非主理想（如 $p = 2, 3, 13$）：$\operatorname{Frob}_{{\mathfrak{p}}, H/K}$ 阶为 $3$，故 $\operatorname{Frob}_p$ 为 $3$-轮换，$f \bmod p$ 在 ${\mathbb{F}}_p[x]$ 中不可约。

最后，利用整体类域论将 $1$ 维 Galois 表示的 $L$-函数等同于 Hecke $L$-函数，并结合 Brauer 诱导定理与素理想密度论证明 Chebotarev 密度定理。对有限 Galois 扩张 $L/K$（$G = \operatorname{Gal}(L/K)$）的有限维复表示 $\rho : G \to \mathrm{GL}(V)$，定义**Artin $L$-函数**（Artin $L$-function，对 $\operatorname{Re} s > 1$ 收敛）：

$$
L(s, \rho) \coloneqq \prod_{{\mathfrak{p}} \in M_K^0}
  \det\Bigl(I - \rho(\operatorname{Frob}_{\mathfrak{P}})\,\operatorname{N}({\mathfrak{p}})^{-s}\,\Big|\,V^{I_{\mathfrak{P}}}\Bigr)^{-1},
$$

其中 ${\mathfrak{P}} \mid {\mathfrak{p}}$ 任取，$V^{I_{\mathfrak{P}}}$ 为惯性群不变子空间。若 $\rho$ 为 $1$ 维特征，由整体 Artin 互反律 $\rho \circ \operatorname{rec}_K$ 恰为一个有限阶 Hecke 特征 $\chi_\rho : C_K \to S^1$，且对所有素理想 ${\mathfrak{p}}$ 局部因子精确匹配，故 $L(s, \rho) = L(s, \chi_\rho)$。

> [!IMPORTANT] 定理 10.16（Brauer 诱导定理与 Chebotarev 密度定理）
> 设 $L/K$ 为数域的有限 Galois 扩张，$G = \operatorname{Gal}(L/K)$。
>
> 1. **（Brauer 诱导定理与 Artin $L$-函数亚纯延拓）**有限群 $G$ 的任意特征标 $\chi_\rho$ 均可写为整线性组合 $\chi_\rho = \sum_i n_i \operatorname{Ind}_{H_i}^G \psi_i$（$n_i \in {\mathbb{Z}}$），其中每个 $H_i \le G$ 为初等子群、$\psi_i$ 为 $H_i$ 的 $1$ 维特征。结合 Artin $L$-函数的可加性与诱导不变性 $L(s, \operatorname{Ind}_H^G \psi) = L(s, \psi)$，有
>
> $$
> L(s, \rho) = \prod_i L(s, \chi_{\psi_i})^{n_i},
> $$
>
>     从而由定理 10.5，任意 Artin $L$-函数均可亚纯延拓至全平面 ${\mathbb{C}}$ 并满足函数方程。
> 2. **（Chebotarev 密度定理）**对 $G$ 的任意共轭类 $C \subseteq G$，记在 $L/K$ 中不分歧且 Frobenius 共轭类 $\operatorname{Frob}_{\mathfrak{p}}$ 落入 $C$ 的素理想集合为 $T_C \coloneqq \{{\mathfrak{p}} \in M_K^0 : {\mathfrak{p}} \text{ 不分歧},\ \operatorname{Frob}_{\mathfrak{p}} \subseteq C\}$。则 $T_C$ 的 Dirichlet 密度（乃至自然密度）严格等于
>
> $$
> \delta(T_C) \coloneqq \lim_{s \to 1^+} \frac{\sum_{{\mathfrak{p}} \in T_C} \operatorname{N}({\mathfrak{p}})^{-s}}{\ln\frac{1}{s-1}} = \frac{|C|}{|G|}. \tag{10.9}
> $$

**证明.** (1) Brauer 诱导定理属于有限群特征标理论（卷四第 3 章），其由 $p$-初等子群的诱导刻画；将其代入 Artin 形式论的诱导不变性 $L(s, \operatorname{Ind}_H^G \psi) = L(s, \psi)$，并用 Artin 互反律将每个 $1$ 维因子 $L(s, \psi_i)$ 识别为中间域 $L^{H_i}$ 上的 Hecke $L$-函数，由定理 10.5(3) 立得全平面亚纯延拓与函数方程。

  (2) **第一步（阿贝尔情形）**：先设 $G$ 为阿贝尔群。由于正则表示分解给出 $\zeta_L(s) = \prod_{\chi \in \widehat{G}} L(s, \chi)$，而由定理 10.5(3)，$\zeta_L(s)$ 与 $\zeta_K(s) = L(s, \mathbf{1})$ 在 $s = 1$ 处均恰好有单极点，且每个非平凡 $1$ 维特征 $\chi \neq \mathbf{1}$ 对应的 Hecke $L$-函数 $L(s, \chi)$ 在 $s = 1$ 处全纯。若存在某个 $\chi_0 \neq \mathbf{1}$ 使 $L(1, \chi_0) = 0$，则该零点将抵消 $\zeta_K(s)$ 在 $s = 1$ 的极点，导致 $\zeta_L(s)$ 在 $s = 1$ 全纯，与 $\zeta_L(s)$ 在 $s = 1$ 有极点矛盾。故对一切 $\chi \neq \mathbf{1}$ 必有 $L(1, \chi) \neq 0$。取对数得当 $s \to 1^+$ 时：

$$
\sum_{{\mathfrak{p}} \notin S} \frac{\chi(\operatorname{Frob}_{\mathfrak{p}})}{\operatorname{N}({\mathfrak{p}})^s}
    = \ln L(s, \chi) + O(1)
    = \begin{cases}
      \ln\frac{1}{s-1} + O(1), & \chi = \mathbf{1}, \\
      O(1), & \chi \neq \mathbf{1}.
    \end{cases}
$$

  固定 $\sigma \in G$，对上式乘以 $\overline{\chi(\sigma)}$ 并对全部 $\chi \in \widehat{G}$ 求和，由特征正交性 $\frac{1}{|G|}\sum_{\chi} \overline{\chi(\sigma)}\chi(\operatorname{Frob}_{\mathfrak{p}}) = \mathbf{1}_{\operatorname{Frob}_{\mathfrak{p}} = \sigma}$ 即得

$$
\sum_{\operatorname{Frob}_{\mathfrak{p}} = \sigma} \frac{1}{\operatorname{N}({\mathfrak{p}})^s}
    = \frac{1}{|G|}\ln\frac{1}{s-1} + O(1),
$$

  从而阿贝尔情形下 $\delta(T_{\{\sigma\}}) = 1/|G|$。

  **第二步（一般非阿贝尔情形的循环归约）**：任取固定元 $\sigma \in C$，设其阶为 $f \coloneqq \operatorname{ord}(\sigma)$，取循环子群 $H \coloneqq \langle \sigma \rangle \le G$ 的固定域 $M \coloneqq L^H$。则 $L/M$ 是 $f$ 次循环扩张。记 $S$ 为在 $L/K$ 中分歧的素理想集。考察以下两个素理想集合：

$$
\begin{aligned}
T_{M, \sigma} &\coloneqq \bigl\{{\mathfrak{q}} \in M_M^0 : {\mathfrak{q}} \nmid S,\ ({\mathfrak{q}}, L/M) = \sigma,\ f({\mathfrak{q}}/{\mathfrak{p}}) = 1\bigr\}, \\
    T_{L, \sigma} &\coloneqq \bigl\{{\mathfrak{P}} \in M_L^0 : {\mathfrak{P}} \nmid S,\ \operatorname{Frob}_{{\mathfrak{P}}, L/K} = \sigma\bigr\},
\end{aligned}
$$

  其中 ${\mathfrak{p}} \coloneqq {\mathfrak{q}} \cap {\mathcal{O}}_K$。因所有剩余次数 $f({\mathfrak{q}}/{\mathfrak{p}}) \ge 2$ 的素理想 ${\mathfrak{q}}$ 满足 $\operatorname{N}({\mathfrak{q}}) \ge p^2$，其对 $\sum \operatorname{N}({\mathfrak{q}})^{-s}$ 的贡献在 $s \to 1^+$ 时有界（Dirichlet 密度为 $0$），故由第一步应用于阿贝尔扩张 $L/M$ 知 $T_{M, \sigma}$ 在 $M$ 中的 Dirichlet 密度恰为 $\frac{1}{f}$。

  现验证两点组合双射：(a) 限制映射 ${\mathfrak{P}} \mapsto {\mathfrak{q}} \coloneqq {\mathfrak{P}} \cap {\mathcal{O}}_M$ 是从 $T_{L, \sigma}$ 到 $T_{M, \sigma}$ 的双射。事实上，若 ${\mathfrak{P}} \in T_{L, \sigma}$，则分解群 $D_{\mathfrak{P}} = \langle \sigma \rangle = H$ 固定 $M$，故局部完备化满足 $M_{\mathfrak{q}} = K_{\mathfrak{p}}$ 即 $f({\mathfrak{q}}/{\mathfrak{p}}) = 1$，且 $({\mathfrak{q}}, L/M) = \operatorname{Frob}_{{\mathfrak{P}}, L/K}^{f({\mathfrak{q}}/{\mathfrak{p}})} = \sigma$；反之若 ${\mathfrak{q}} \in T_{M, \sigma}$，则位于 ${\mathfrak{q}}$ 上方的素理想满足 $f({\mathfrak{P}}/{\mathfrak{q}}) = \operatorname{ord}(\sigma) = f = [L : M]$，故唯一，且 $\operatorname{Frob}_{{\mathfrak{P}}, L/K} = ({\mathfrak{q}}, L/M) = \sigma$。注意由此亦得 $\operatorname{N}_{M/{\mathbb{Q}}}({\mathfrak{q}}) = \operatorname{N}_{K/{\mathbb{Q}}}({\mathfrak{p}})$。

  (b) 对每个 ${\mathfrak{p}} \in T_C$，任选一个位于 ${\mathfrak{p}}$ 上方的 ${\mathfrak{P}}_0 \in T_{L, \sigma}$。由于 $\operatorname{Frob}_{\tau {\mathfrak{P}}_0, L/K} = \tau \sigma \tau^{-1}$，$\tau {\mathfrak{P}}_0 \in T_{L, \sigma}$ 当且仅当 $\tau$ 落入中心化子 $C_G(\sigma)$。因为 $G$ 传递作用于 ${\mathfrak{p}}$ 上方的素理想且 ${\mathfrak{P}}_0$ 的稳定子为 $D_{{\mathfrak{P}}_0} = \langle \sigma \rangle$，故位于 ${\mathfrak{p}}$ 上方且落入 $T_{L, \sigma}$ 的素理想恰有

$$
[C_G(\sigma) : \langle \sigma \rangle] = \frac{|C_G(\sigma)|}{f} = \frac{|G|/|C|}{f}
$$

  个。由 (a) 与 (b)，$\sum_{{\mathfrak{q}} \in T_{M, \sigma}} \operatorname{N}({\mathfrak{q}})^{-s} = \frac{|G|}{|C| f}\sum_{{\mathfrak{p}} \in T_C} \operatorname{N}({\mathfrak{p}})^{-s}$。两边除以 $\ln\frac{1}{s-1}$ 并令 $s \to 1^+$，得 $\frac{1}{f} = \frac{|G|}{|C| f}\delta(T_C)$，即 $\delta(T_C) = |C|/|G|$。

  自然密度也可沿同一归约得到。阿贝尔情形下，$\zeta_L$ 在 $\operatorname{Re}s=1$ 上除单极点外无零点（第 2 章对 Euler 乘积使用 $3+4\cos t+\cos 2t\ge0$ 的论证同样适用）。由上述分解，各 $L(s,\chi)$ 在这条直线上也无零点。对固定 $\sigma$，由特征正交性，

$$
\sum_{\operatorname{Frob}_{\mathfrak{p}}=\sigma}\frac{\log\operatorname{N}({\mathfrak{p}})}{\operatorname{N}({\mathfrak{p}})^s}
    =-\frac1{|G|}\sum_\chi\overline{\chi(\sigma)}\frac{L'}{L}(s,\chi)+H(s),
$$

  其中 $H$ 仅涉及分歧位和高次幂，在 $\operatorname{Re}s>1/2$ 全纯。右端在直线 $\operatorname{Re}s=1$ 上仅有留数 $1/|G|$ 的单极点。由 Wiener–Ikehara 定理及分部求和，范数不超过 $X$ 的相应素理想数渐近于 $X/(|G|\log X)$。一般情形应用第二步的计数双射，略去的高剩余次数素理想仅有 $O(\sqrt X)$ 个，即得自然密度 $|C|/|G|$。 $\blacksquare$

#### 例 10.17（非阿贝尔 $S_3$ 分裂域 ${\mathbb{Q}}(\sqrt[3]{2}, \omega)/{\mathbb{Q}}$ 的素数分裂密度）

  设 $L = {\mathbb{Q}}(\sqrt[3]{2}, \omega)$（$\omega = e^{2\pi i/3}$）为 $x^3 - 2$ 的分裂域，则 $G = \operatorname{Gal}(L/{\mathbb{Q}}) \cong S_3$，仅有 $p = 2, 3$ 分歧。$S_3$ 有三个共轭类：

- 单位元 $\{e\}$（大小 $1$，密度 $1/6$）：$p \equiv 1 \pmod 3$ 且 $2$ 为模 $p$ 的三次剩余（$2^{(p-1)/3} \equiv 1 \pmod p$），此时 $x^3 - 2 \bmod p$ 完全分裂为三个一次因子；
- 对换类（大小 $3$，密度 $1/2$）：$p \equiv 2 \pmod 3$，此时 ${\mathbb{F}}_p^\times$ 上立方映射为双射，$x^3 - 2 \bmod p$ 恰有一个根（分解为一次乘二次）；
- $3$-轮换类（大小 $2$，密度 $1/3$）：$p \equiv 1 \pmod 3$ 且 $2^{(p-1)/3} \not\equiv 1 \pmod p$，此时 $x^3 - 2 \bmod p$ 不可约。

> **注 10.18（Artin 猜想与 $\mathrm{GL}_n$ Langlands 纲领接口）**：
  定理 10.16(1) 中 Brauer 诱导系数的负整数 $n_i < 0$ 使 $L(s, \rho)$ 仅自动保证亚纯延拓，可能出现潜在极点。**Artin 猜想**（Artin conjecture）断言：对任意非平凡不可约表示 $\rho$，$L(s, \rho)$ 实为全平面整函数。在 Langlands 纲领（第 3 章与第 13 章）视角下，整体类域论正是 $\mathrm{GL}_1$ 情形的 Langlands 互反律（$1$ 维 Galois 表示对应 $\mathrm{GL}_1({\mathbb{A}}_K) = \mathbb{I}_K$ 的自守表示即 Hecke 特征）；一般 $n$ 维 Artin 表示若对应 $\mathrm{GL}_n({\mathbb{A}}_K)$ 上的尖点自守表示，则其 $L$-函数的全纯性与函数方程将自然成立。

> [!WARNING] Adèle/Idèle 与类域论中的三类典型误区
> 1. **混淆 Idèle 群拓扑与 Adèle 子空间拓扑**：在 ${\mathbb{A}}_{\mathbb{Q}}$ 的子空间拓扑中，序列 $x^{(n)} \coloneqq (1, \dots, 1, p_n, 1, \dots)$（仅在第 $n$ 个素数 $p_n$ 处取 $p_n$，其余位全为 $1$）收敛于 $1$（对任意有限位集 $S$，当 $p_n \notin S$ 时 $p_n \in {\mathbb{Z}}_{p_n}$）；但逆序列 $(x^{(n)})^{-1}$ 在 $p_n$ 处取 $p_n^{-1} \notin {\mathbb{Z}}_{p_n}$，绝不收敛于 $1$。因此子空间拓扑无法使 $\mathbb{I}_{\mathbb{Q}}$ 成为拓扑群，必须采用限制直积拓扑 $\prod'(K_v^\times, {\mathcal{O}}_v^\times)$。
> 2. **混淆 Hilbert 类域与窄 Hilbert 类域**：Hilbert 类域要求在*所有*位（包括实位）均不分歧，对应普通理想类群 $\operatorname{Cl}(K)$；若允许实位分歧为复位（即取模 ${\mathfrak{m}} = \prod_{v \text{ 实}} v$），得到的**窄 Hilbert 类域**（narrow Hilbert class field）对应窄类群 $\operatorname{Cl}^+(K)$。例如 $K = {\mathbb{Q}}(\sqrt{3})$ 的类数 $h_K = 1$（基本单位 $2+\sqrt{3}$ 范数为 $+1$），故其 Hilbert 类域就是 $K$ 本身；但窄类数 $h_K^+ = 2$，其窄 Hilbert 类域为 ${\mathbb{Q}}(\sqrt{3}, i) = {\mathbb{Q}}(\zeta_{12})$，在所有有限素理想不分歧却在两个实位分歧。
> 3. **误将非阿贝尔素数分裂归结为模 $m$ 同余条件**：在 ${\mathbb{Q}}$ 的阿贝尔扩张中，Artin 互反律表明不分歧素数的分裂完全由模导子 $m$ 的同余类决定（如二次与分圆扩张）；但在例 10.17 的非阿贝尔 $S_3$ 扩张 ${\mathbb{Q}}(\sqrt[3]{2}, \omega)/{\mathbb{Q}}$ 中，$p \equiv 1 \pmod 3$ 能否使 $2$ 为模 $p$ 立方并非任何整数模 $m$ 的同余条件，而是等价于 $p = a^2 + 27b^2$（需上升至 ${\mathbb{Q}}(\omega)$ 上应用三次互反律或借助权 $1$ 模形式刻画）。

## 10.4 算法实现与跨卷贯通

以下自包含 Python 脚本同时检验例 10.15 中 ${\mathbb{Q}}(\sqrt{-23})$ 的 Hilbert 类域素理想分裂与主性对应，以及例 10.17 中非阿贝尔 $S_3$ 扩张的 Chebotarev 密度统计。

### Python：${\mathbb{Q}}(\sqrt{-23})$ Hilbert 类域分裂检验与 $S_3$ Chebotarev 密度统计

```python
import math

def primes_up_to(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i : n + 1 : i] = b"\x00" * len(sieve[i * i : n + 1 : i])
    return [i for i, v in enumerate(sieve) if v]

def kronecker_neg23(p):
    # Kronecker symbol (-23 / p) for prime p != 23
    if p == 2:
        return 1  # -23 == 1 mod 8
    r = pow((-23) % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r

def factor_type_hcf23(p):
    # Factor degrees of x3 - x - 1 over Fp
    roots = [x for x in range(p) if (x * x * x - x - 1) % p == 0]
    if len(roots) == 3:
        return (1, 1, 1)
    if len(roots) == 1:
        return (1, 2)
    assert len(roots) == 0
    return (3,)

def is_principal_in_q_sqrt_neg23(p):
    # Inert primes (p) are principal; split primes are principal iff 4p = u2 + 23 v2
    if kronecker_neg23(p) == -1:
        return True
    vmax = math.isqrt(4 * p // 23) + 1
    for v in range(1, vmax + 1):
        rem = 4 * p - 23 * v * v
        if rem >= 0:
            u = math.isqrt(rem)
            if u * u == rem:
                return True
    return False

# (a) Verify Q(sqrt(-23)) Hilbert class field x3 - x - 1 for all p <= 500
counts = {(1, 1, 1): 0, (1, 2): 0, (3,): 0}
split_principal = []
for p in primes_up_to(500):
    if p == 23:
        continue
    ft = factor_type_hcf23(p)
    counts[ft] += 1
    leg = kronecker_neg23(p)
    princ = is_principal_in_q_sqrt_neg23(p)
    if leg == -1:
        assert ft == (1, 2) and princ
    elif princ:
        assert ft == (1, 1, 1)
        split_principal.append(p)
    else:
        assert ft == (3,)

print("HCF of Q(sqrt(-23)), p <= 500 counts:", counts)
print("First split principal primes:", split_principal[:6])
assert split_principal[:4] == [59, 101, 167, 173]

# (b) Empirical Chebotarev density for S3 splitting field Q(cbrt(2), omega)
ps = [p for p in primes_up_to(50000) if p not in (2, 3)]
c_id = c_2 = c_3 = 0
for p in ps:
    if p % 3 == 2:
        c_2 += 1
    elif pow(2, (p - 1) // 3, p) == 1:
        c_id += 1
    else:
        c_3 += 1

tot = len(ps)
f_id, f_2, f_3 = c_id / tot, c_2 / tot, c_3 / tot
print(f"Chebotarev S3 (N={tot}): id={f_id:.4f}, (12)={f_2:.4f}, (123)={f_3:.4f}")
assert abs(f_id - 1.0 / 6.0) < 0.005
assert abs(f_2 - 0.5) < 0.005
assert abs(f_3 - 1.0 / 3.0) < 0.005
```

> [!NOTE] 多维视角与跨卷贯通：调和分析、群上同调与算术几何桥梁
> 1. **跨卷基础调用**：Tate 论文建立在卷三第 9 章的局部紧阿贝尔群 Pontryagin 对偶与 Fourier 分析之上；局部与整体类域论直接调用卷四第 4 章的中心单代数与 Brauer 群、卷四第 6 章的 Tate 群上同调与 Shapiro 引理，以及卷四第 8 章的无限 Galois 理论与 Kummer 理论，完整补齐了本卷第 1 章留下的核心证明主干，并与第 8 章的 Hilbert 符号和 Hasse–Minkowski 定理（对应 ABHN 正合列的 $2$-挠部分）无缝衔接。
> 2. **通往解析与自守前沿**：Tate 论文的局部 $\gamma/\varepsilon$-因子与整体 Poisson 拆分是第 11 章 Dirichlet $L$-函数解析理论与第 13 章 $\mathrm{GL}_n$ 自守表示及迹公式的 $\mathrm{GL}_1$ 原型；Lubin–Tate 形式群与 Iwasawa 分圆塔则是第 15 章 Iwasawa 理论、复乘椭圆曲线及第 16 章 $p$-进 Hodge 理论的直接起点。
> 3. **通往第 19 章算术张量几何**：本章建立的 Adèle 环乘积测度、局部–整体比较及乘积公式将在第 19 章算术张量几何（ATG）的 Adèle 比较与高度/Hodge 滤过框架中作为基本算术语言反复出现。

## 本章习题

1. **10.1** **[基础]**  证明有理数域的 Adèle 环满足分解 ${\mathbb{A}}_{\mathbb{Q}} = {\mathbb{Q}} + ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})$ 且 ${\mathbb{Q}} \cap ({\mathbb{R}} \times \widehat{{\mathbb{Z}}}) = {\mathbb{Z}}$（其中 $\widehat{{\mathbb{Z}}} \coloneqq \prod_p {\mathbb{Z}}_p$），由此导出拓扑群同构 ${\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}} \cong ({\mathbb{R}} \times \widehat{{\mathbb{Z}}})/{\mathbb{Z}}$，并证明在自对偶 Haar 测度（实位取 Lebesgue 测度，每个素数 $p$ 处取 $\mu_p({\mathbb{Z}}_p) = 1$）下基本域体积为 $\operatorname{Vol}({\mathbb{A}}_{\mathbb{Q}}/{\mathbb{Q}}) = 1$。
2. **10.2** **[基础]**  在局部域 ${\mathbb{Q}}_p$ 上取标准加法特征 $\psi_p(x) \coloneqq e^{2\pi i \{x\}_p}$ 及自对偶测度 $\mathrm{d} x$（$\mu_p({\mathbb{Z}}_p) = 1$），乘法测度取 $\mathrm{d}^\times x \coloneqq \frac{p}{p-1}\frac{\mathrm{d} x}{|x|_p}$。直接计算示性函数 $\mathbf{1}_{{\mathbb{Z}}_p}$ 的局部 Fourier 变换 $\widehat{\mathbf{1}}_{{\mathbb{Z}}_p}$，并在 $\operatorname{Re} s > 0$ 时计算局部 $\zeta$-积分 $Z_p(\mathbf{1}_{{\mathbb{Z}}_p}, \mathbf{1}, s)$，验证其等于 Euler 因子 $(1 - p^{-s})^{-1}$。
3. **10.3** **[进阶]**  结合局部 Kronecker–Weber 定理（推论 10.10）与 Minkowski 定理（${\mathbb{Q}}$ 不存在非平凡处处不分歧的有限扩张），给出全局 Kronecker–Weber 定理（推论 10.14(3)）的完整证明。
4. **10.4** **[进阶]**  设 $K = {\mathbb{Q}}(\sqrt{-5})$。证明 $H = {\mathbb{Q}}(\sqrt{-5}, i)$ 是 $K$ 的 Hilbert 类域（重点核验无限位与分歧素数 $2, 5$ 上方均不分歧，且 $\operatorname{Gal}(H/K) \cong \operatorname{Cl}(K) \cong {\mathbb{Z}}/2{\mathbb{Z}}$），进而逐一检验素数 $p = 2, 3, 7, 23$ 在 $K/{\mathbb{Q}}$ 与 $H/K$ 中的分解行为，并与主理想条件 $p = x^2 + 5y^2$ 核对。
5. **10.5** **[挑战]**  对任意素数 $p$（含 $p = 2$）与正整数 $n \ge 1$，计算商群 ${\mathbb{Q}}_p^\times/({\mathbb{Q}}_p^\times)^n$ 的精确阶：

$$
\bigl[{\mathbb{Q}}_p^\times : ({\mathbb{Q}}_p^\times)^n\bigr] = \frac{n \cdot |\mu_n({\mathbb{Q}}_p)|}{|n|_p}.
$$

  当 $n = 2$ 时，验证对每个 $a \in {\mathbb{Q}}_p^\times \setminus ({\mathbb{Q}}_p^\times)^2$，Hilbert 符号映射 $b \mapsto (a, b)_p \in \{\pm 1\}$ 的核恰为范数群 $\operatorname{N}_{{\mathbb{Q}}_p(\sqrt{a})/{\mathbb{Q}}_p}({\mathbb{Q}}_p(\sqrt{a})^\times)$ 且在 ${\mathbb{Q}}_p^\times$ 中指数为 $2$，从而显式核验局部类域论的二次情形。
6. **10.6** **[编程]**  利用定理 10.5 的 Tate 积分拆分导出二次 Dirichlet $L$-函数在 $s = 1$ 处的超指数收敛级数（对基本判别式 $D < 0$ 与 $D > 0$ 分别给出公式），并编写自包含 Python 脚本对虚二次判别式 $D \in \{-3, -4, -7, -8, -15, -20, -23, -163\}$ 与实二次判别式 $D \in \{5, 8, 12, 13, 21, 29, 40\}$ 数值计算 $L(1, \chi_D)$，高精度验证 Dirichlet 解析类数公式。
