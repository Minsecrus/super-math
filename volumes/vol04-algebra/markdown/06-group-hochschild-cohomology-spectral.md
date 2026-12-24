# 第 6 章 群上同调、Hochschild 上同调与谱序列

> [!TIP] 粘合的方式与障碍：把分类问题化为上链方程
> 代数中大量分类问题具有同一形状：已知“核”与“商”，问有多少种方式把它们粘合成整体，以及粘合何时不可能。给定群 $G$ 与 $G$-模 $M$，以 $M$ 为正规子群、商群为 $G$ 的群 $E$ 有多少种？给定代数 $A$，它的乘法能否沿参数 $t$ 形变？本章说明两类问题都归结为某个上链复形的上同调：$H^1$ 记录选择的自由度（补群的共轭类、外导子），$H^2$ 记录粘合方式（群扩张、无穷小形变），$H^3$ 容纳把粘合推进到下一阶的障碍。谱序列则把大对象的上同调拆成小块（正规子群与商群、滤过的各层）逐页计算。
>
>   在三大试水宇宙中，这些群各有具体面貌。*算术*：设 $L = {\mathbb{Q}}(\sqrt d)$，$G = \operatorname{Gal}(L/{\mathbb{Q}}) = \{1, \tau\}$ 作用于乘法群 $L^\times$。Hilbert 定理 90（第 8.2 节）即 $H^1(G, L^\times) = 0$；由循环群上同调的周期性（命题 6.8），$H^2(G, L^\times) \cong {\mathbb{Q}}^\times/\operatorname{N}_{L/{\mathbb{Q}}}(L^\times)$ 度量哪些有理数是范数。取 $d = -1$，范数 $a^2 + b^2$ 非负，故 $-1$ 不是范数，$H^2 \ne 0$；这一非零类对应 ${\mathbb{Q}}$ 上的 Hamilton 四元数代数，并通向第 4.2 节的 Brauer 群与卷六·第 1.3 节的类域论。*几何*：对 $A = k[x_1, \dots, x_n]$，$\mathit{HH}^1(A, A)$ 是向量场之模 $\operatorname{Der}_k(A)$，$\mathit{HH}^2(A, A)$ 是双向量场之模；$k[x, y]$ 上的双向量 $\partial_x \wedge \partial_y$ 把交换乘法形变为满足 $x \star y - y \star x = t$ 的 Weyl 代数。*非交换线性*：矩阵代数 $M_n(k)$ 是可分代数，对一切双模 $M$ 有 $\mathit{HH}^i(M_n(k), M) = 0$（$i \ge 1$），因而 $M_n(k)$ 的导子都是内导子，乘法没有非平凡形变；有限群 $G \subseteq \mathrm{GL}_n(k)$ 在 $\operatorname{char} k$ 不整除 $|G|$ 时满足 $H^i(G, k^n) = 0$（$i \ge 1$），而当 $p$ 为奇素数时，由 $u = \left(\begin{smallmatrix} 1 & 1 \\ 0 & 1 \end{smallmatrix}\right)$ 生成的 ${\mathbb{Z}}/p \subseteq \mathrm{GL}_2({\mathbb{F}}_p)$ 给出 $H^1({\mathbb{Z}}/p, {\mathbb{F}}_p^2) \cong {\mathbb{F}}_p$：模表示携带非零上同调。

## 6.1 群上同调

本节 $G$ 为群（除非另行说明，不要求有限），${\mathbb{Z}}[G]$ 为其整群环，模中的运算记为加法。

### 6.1.1 $G$-模、标准分解与非齐次上链

> [!NOTE] 定义 6.1（$G$-模与群上同调）
> **$G$-模**（$G$-module）是交换群 $M$ 连同映射 $G \times M \to M$，$(g, m) \mapsto gm$，满足 $g(m + m') = gm + gm'$、$(gh)m = g(hm)$、$1m = m$；等价地，是群同态 $G \to \operatorname{Aut}(M)$，或左 ${\mathbb{Z}}[G]$-模。$G$-模同态即 ${\mathbb{Z}}[G]$-线性映射。记 $M^G = \{m \in M \mid gm = m,\ \forall g \in G\}$；若 $M^G = M$，称作用**平凡**（trivial）。把 ${\mathbb{Z}}$ 视为平凡 $G$-模，定义 $G$ 以 $M$ 为系数的第 $n$ 个**上同调群**（cohomology group）为
>
> $$
> H^n(G, M) \coloneqq \operatorname{Ext}^n_{{\mathbb{Z}}[G]}({\mathbb{Z}}, M) \qquad (n \ge 0).
> $$

由于 $\operatorname{Hom}_{{\mathbb{Z}}[G]}({\mathbb{Z}}, M) \to M^G$，$\varphi \mapsto \varphi(1)$ 是同构，$H^n(G, -)$ 正是左正合函子 $M \mapsto M^G$ 的右导出函子（第 5.3 节）：$H^0(G, M) = M^G$；$G$-模短正合列 $0 \to M' \to M \to M'' \to 0$ 给出长正合列 $0 \to M'^G \to M^G \to M''^G \to H^1(G, M') \to \cdots$；内射模的高次上同调为零。具体计算需要 ${\mathbb{Z}}$ 的一个显式投射分解。

> [!IMPORTANT] 引理 6.2（标准分解）
> 对 $n \ge 0$，令 $P_n$ 为以 $G^{n+1}$ 为基的自由交换群，$G$ 按对角方式作用：$g(g_0, \dots, g_n) = (gg_0, \dots, gg_n)$。令
>
> $$
> d_n(g_0, \dots, g_n) = \sum_{i=0}^{n} (-1)^i (g_0, \dots, \widehat{g_i}, \dots, g_n), \qquad \varepsilon(g_0) = 1,
> $$
>
>   其中 $\widehat{g_i}$ 表示删去该项。则 $\cdots \to P_1 \to P_0 \xrightarrow{\varepsilon} {\mathbb{Z}} \to 0$ 是 ${\mathbb{Z}}$ 的自由 ${\mathbb{Z}}[G]$-分解，称为**标准分解**（standard resolution）；$P_n$ 有 ${\mathbb{Z}}[G]$-基 $[g_1 | \cdots | g_n] \coloneqq (1, g_1, g_1g_2, \dots, g_1g_2\cdots g_n)$，$g_i \in G$。

**证明.** 对角作用在 $G^{n+1}$ 上是自由的，且每个轨道恰含一个首项为 $1$ 的元组 $(1, h_1, \dots, h_n)$；令 $g_i = h_{i-1}^{-1}h_i$（$h_0 = 1$）即写成 $[g_1|\cdots|g_n]$，故 $P_n$ 是以这些元素为基的自由 ${\mathbb{Z}}[G]$-模。$d_{n-1}d_n = 0$ 的验证与单纯链复形相同：删去第 $i < j$ 两项的结果在两种删除顺序下符号相反。为证正合，定义 ${\mathbb{Z}}$-线性映射 $h_n\colon P_n \to P_{n+1}$，$h_n(g_0, \dots, g_n) = (1, g_0, \dots, g_n)$，以及 $h_{-1}\colon {\mathbb{Z}} \to P_0$，$1 \mapsto (1) $。直接计算
  
$$
d_{n+1}h_n(g_0, \dots, g_n) = (g_0, \dots, g_n) - \sum_{i=0}^{n} (-1)^{i} (1, g_0, \dots, \widehat{g_i}, \dots, g_n),
$$

  右端的和恰为 $h_{n-1}d_n(g_0, \dots, g_n)$（$n = 0$ 时为 $h_{-1}\varepsilon(g_0) = (1) $）。于是 $dh + hd = \mathrm{id}$：增广复形作为交换群的复形是可缩的，特别地正合。 $\blacksquare$

> [!IMPORTANT] 命题 6.3（非齐次上链）
> 令 $C^n(G, M)$ 为一切映射 $G^n \to M$ 构成的交换群（$C^0(G, M) = M$），定义 $d^n\colon C^n(G, M) \to C^{n+1}(G, M)$ 为
>
> $$
> \begin{aligned}
>       (d^n f)(g_1, \dots, g_{n+1}) &= g_1 f(g_2, \dots, g_{n+1}) \\
>       &\quad + \sum_{j=1}^{n} (-1)^j f(g_1, \dots, g_jg_{j+1}, \dots, g_{n+1}) \\
>       &\quad + (-1)^{n+1} f(g_1, \dots, g_n).
>     \end{aligned} \tag{6.1}
> $$
>
>   则 $d^{n+1}d^n = 0$；记 $Z^n(G, M) = \operatorname{ker} d^n$（$n$-**上循环**，cocycle）、$B^n(G, M) = \operatorname{im} d^{n-1}$（$n$-**上边缘**，coboundary），有 $H^n(G, M) \cong Z^n(G, M)/B^n(G, M)$。

**证明.** 由引理 6.2，$H^n(G, M)$ 是复形 $\operatorname{Hom}_{{\mathbb{Z}}[G]}(P_\bullet, M)$ 的上同调。$G$-线性映射 $\Phi\colon P_n \to M$ 由其在基 $[g_1|\cdots|g_n]$ 上的值决定，令 $f(g_1, \dots, g_n) = \Phi[g_1|\cdots|g_n]$，得同构 $\operatorname{Hom}_{{\mathbb{Z}}[G]}(P_n, M) \cong C^n(G, M)$。计算 $\Phi d_{n+1}$ 在 $(1, g_1, g_1g_2, \dots, g_1\cdots g_{n+1})$ 上的值：删去首项 $1$ 得 $g_1 \cdot [g_2|\cdots|g_{n+1}]$，贡献 $g_1 f(g_2, \dots, g_{n+1})$；删去分量 $g_1\cdots g_j$（$1 \le j \le n$）得 $[g_1|\cdots|g_jg_{j+1}|\cdots|g_{n+1}]$，贡献 $(-1)^j f(\dots, g_jg_{j+1}, \dots)$；删去末项得 $[g_1|\cdots|g_n]$，贡献 $(-1)^{n+1}f(g_1, \dots, g_n)$。故该同构把 $\Phi \mapsto \Phi d_{n+1}$ 变为 $d^n$。 $\blacksquare$

低次的微分为

$$
\begin{aligned}
    (d^0 m)(g) &= gm - m, \qquad (d^1 f)(g, h) = g f(h) - f(gh) + f(g), \\
    (d^2 c)(g, h, l) &= g c(h, l) - c(gh, l) + c(g, hl) - c(g, h).
  \end{aligned} \tag{6.2}
$$

称 2-上链 $c$ **正规化**（normalized），若 $c(1, g) = c(g, 1) = 0$。每个 2-上同调类都有正规化代表：对常值 1-上链 $b_m(g) = m$ 有 $(d^1 b_m)(g, h) = gm$，故 $c' = c - d^1 b_{c(1,1)}$ 满足 $c'(1, 1) = 0$；再把上循环条件用于 $(1, 1, g)$ 与 $(g, 1, 1)$ 得 $c'(1, g) = c'(1, 1) = 0$、$c'(g, 1) = g\,c'(1, 1) = 0$。

### 6.1.2 低次上同调：交叉同态、补群与群扩张

> [!NOTE] 定义 6.4（交叉同态）
> 映射 $f\colon G \to M$ 称为**交叉同态**（crossed homomorphism，又称导子），若 $f(gh) = f(g) + g f(h)$ 对一切 $g, h \in G$ 成立（取 $g = h = 1$ 得 $f(1) = 0$）；形如 $g \mapsto gm - m$ 的称为**主交叉同态**。由 (6.2)，$Z^1(G, M)$ 恰为交叉同态之群，$B^1(G, M)$ 为主交叉同态之群，于是 $H^1(G, M)$ 是二者之商。若作用平凡，交叉同态即同态，主交叉同态为零，$H^1(G, M) = \operatorname{Hom}(G, M)$。

> [!IMPORTANT] 定理 6.5（$H^1$ 与补群的共轭类）
> 设 $E = M \rtimes G$ 为集合 $M \times G$ 配以乘法 $(m, g)(m', g') = (m + gm', gg')$ 所成的半直积，把 $M$ 等同于 $\{(m, 1)\}$。称子群 $C \le E$ 为 $M$ 的**补群**（complement），若 $C \cap M = 0$ 且 $MC = E$。则：
>
> 1. $f \mapsto C_f = \{(f(g), g) \mid g \in G\}$ 是 $Z^1(G, M)$ 到 $M$ 的补群集合的双射；
> 2. $C_f$ 与 $C_{f'}$ 在 $E$ 中共轭当且仅当 $f - f' \in B^1(G, M)$。
>
>   因此 $H^1(G, M)$ 与 $M$ 在 $E$ 中补群的共轭类一一对应。

**证明.** (1) 投影 $\pi\colon E \to G$，$(m, g) \mapsto g$ 是以 $M$ 为核的同态。若 $C$ 是补群，则 $\pi|_C$ 单（核为 $C \cap M = 0$）且满（$E = MC$ 而 $\pi(M) = 1$），其逆 $s\colon G \to C$ 是同态，可写作 $s(g) = (f(g), g)$。反之，映射 $s(g) = (f(g), g)$ 是同态当且仅当 $(f(g), g)(f(h), h) = (f(g) + gf(h), gh)$ 等于 $(f(gh), gh)$，即 $f$ 为交叉同态；此时 $C_f = s(G)$ 满足 $C_f \cap M = 0$，且 $(m, 1)(f(g), g) = (m + f(g), g)$ 取遍 $E$，故 $C_f$ 是补群。两个构造互逆。

  (2) 由 $E = MC_f$，$E$ 中元素可写为 $(m, 1)c$，$c \in C_f$；以 $c$ 共轭保持 $C_f$，故 $C_f$ 的共轭恰为其被某个 $(m, 1)$ 共轭所得。计算 $(m, 1)(f(g), g)(-m, 1) = (m + f(g) - gm, g)$，即 $(m, 1)C_f(m, 1)^{-1} = C_{f - d^0 m}$。由 (1) 的双射性，$C_{f'}$ 与 $C_f$ 共轭当且仅当 $f' = f - d^0 m$ 对某个 $m$ 成立。 $\blacksquare$

例如对有限 Galois 扩张 $L/K$ 与 $G = \operatorname{Gal}(L/K)$，Hilbert 定理 90 断言 $H^1(G, L^\times) = 0$（第 8.2 节）；当 $G = \langle \sigma \rangle$ 循环时，结合命题 6.8 即得其经典形式：$\operatorname{N}_{L/K}(\alpha) = 1$ 蕴含 $\alpha = \beta/\sigma(\beta)$。

> [!NOTE] 定义 6.6（群扩张）
> 设 $M$ 为 $G$-模。$G$ 被 $M$ 的一个**扩张**（extension）是群的正合列 $1 \to M \xrightarrow{\iota} E \xrightarrow{\pi} G \to 1$（$E$ 的运算记为乘法），使 $E$ 在 $\iota(M)$ 上的共轭恰为给定作用：$e\,\iota(m)\,e^{-1} = \iota(\pi(e)m)$。两个扩张**等价**（equivalent），若存在群同态 $\varphi\colon E \to E'$ 使下图交换（由追图，$\varphi$ 必为同构）：
>
> ```mermaid
flowchart LR
    n0_0["1"]
    n0_1["M"]
    n0_2["E"]
    n0_3["G"]
    n0_4["1"]
    n1_0["1"]
    n1_1["M"]
    n1_2["E'"]
    n1_3["G"]
    n1_4["1"]
    n0_0 --> n0_1
    n0_1 -->|"ι"| n0_2
    n0_1 --- n1_1
    n0_2 -->|"π"| n0_3
    n0_2 -->|"φ"| n1_2
    n0_3 --> n0_4
    n0_3 --- n1_3
    n1_0 --> n1_1
    n1_1 -->|"ι'"| n1_2
    n1_2 -->|"π'"| n1_3
    n1_3 --> n1_4
```
>
>   记等价类之集为 $\mathcal{E}(G, M)$。若 $\pi$ 有作为群同态的截面，称扩张**可裂**（split）；半直积 $M \rtimes G$ 给出可裂扩张（参见第 2.2 节）。

> [!IMPORTANT] 定理 6.7（$H^2$ 分类群扩张）
> 对扩张 $E$ 取满足 $\pi s = \mathrm{id}$、$s(1) = 1$ 的映射 $s\colon G \to E$，由 $s(g)s(h) = \iota(c(g, h))\,s(gh)$ 定义 $c\colon G \times G \to M$。则 $c$ 是正规化 2-上循环，其类 $[c] \in H^2(G, M)$ 只依赖于 $E$ 的等价类，且 $E \mapsto [c]$ 是双射 $\mathcal{E}(G, M) \to H^2(G, M)$，把可裂扩张的类映为 $0$。

**证明.** **第一步（上循环条件）**。$s(g)s(h)$ 与 $s(gh)$ 在 $\pi$ 下的像相同，故 $c$ 有定义；$s(1) = 1$ 给出 $c(1, g) = c(g, 1) = 0$。利用 $s(g)\iota(m) = \iota(gm)s(g)$ 展开结合律的两端：
  
$$
\begin{aligned}
      (s(g)s(h))s(l) &= \iota\bigl(c(g, h) + c(gh, l)\bigr)\,s(ghl), \\
      s(g)(s(h)s(l)) &= \iota\bigl(g c(h, l) + c(g, hl)\bigr)\,s(ghl),
    \end{aligned}
$$

  比较得 $(d^2 c)(g, h, l) = 0$。

  **第二步（与截面无关）**。另一截面必形如 $s'(g) = \iota(b(g))s(g)$，$b \in C^1(G, M)$。计算
  
$$
s'(g)s'(h) = \iota\bigl(b(g) + gb(h) + c(g, h) - b(gh)\bigr)\,s'(gh),
$$

  故 $c' = c + d^1 b$，类不变。若 $\varphi\colon E \to E'$ 是等价，则 $\varphi s$ 是 $E'$ 的截面且给出同一个 $c$。于是得到良定义的映射 $\Phi\colon \mathcal{E}(G, M) \to H^2(G, M)$。

  **第三步（由上循环造扩张）**。设 $c$ 为正规化 2-上循环，在 $E_c = M \times G$ 上定义 $(m, g)(m', h) = (m + gm' + c(g, h), gh)$。三元乘积的两种结合方式在第一分量上分别为 $m + gm' + ghm'' + c(g, h) + c(gh, l)$ 与 $m + gm' + ghm'' + gc(h, l) + c(g, hl)$，由 $d^2 c = 0$ 相等。$(0, 1)$ 是单位元；把上循环条件用于 $(g, g^{-1}, g)$ 得 $g\,c(g^{-1}, g) = c(g, g^{-1})$，由此 $(-g^{-1}m - c(g^{-1}, g), g^{-1})$ 是 $(m, g)$ 的双边逆元。令 $\iota(m) = (m, 1)$、$\pi(m, g) = g$，则 $(0, g)(m, 1)(0, g)^{-1} = (gm, 1)$，故 $E_c$ 是扩张；截面 $s(g) = (0, g)$ 满足 $s(g)s(h) = (c(g, h), gh) = \iota(c(g, h))s(gh)$，即 $\Phi(E_c) = [c]$。

  **第四步（双射）**。若扩张 $E$ 的截面 $s$ 给出上循环 $c$，则 $\Theta\colon E_c \to E$，$(m, g) \mapsto \iota(m)s(g)$ 满足
  
$$
\iota(m)s(g)\,\iota(m')s(h) = \iota\bigl(m + gm' + c(g, h)\bigr)\,s(gh),
$$

  故为同态；它与 $\iota, \pi$ 相容，且每个 $e \in E$ 唯一地写成 $\iota(m)s(\pi(e))$，故 $\Theta$ 是等价。若 $\Phi(E) = \Phi(E')$，取截面得正规化上循环 $c, c'$ 且 $c' = c + d^1 b$；由 $(d^1 b)(1, 1) = b(1)$ 及 $c(1,1) = c'(1,1) = 0$ 知 $b(1) = 0$，于是 $E$ 的截面 $\iota(b)s$ 仍满足正规化条件并给出 $c'$，从而 $E \simeq E_{c'} \simeq E'$，$\Phi$ 为单射；由第三步及每个类都有正规化代表，$\Phi$ 为满射。最后，可裂扩张有同态截面，其上循环为 $0$；反之若 $c = d^1 b$，截面 $\iota(-b)s$ 的上循环为 $c - d^1 b = 0$，即它是同态。 $\blacksquare$

### 6.1.3 循环群的周期性

> [!IMPORTANT] 命题 6.8（循环群上同调的周期性）
> 设 $G = \langle \sigma \rangle$ 为 $n$ 阶循环群，$\operatorname{N} = 1 + \sigma + \cdots + \sigma^{n-1} \in {\mathbb{Z}}[G]$。则以下（各映射为乘以所标元素）是 ${\mathbb{Z}}$ 的自由 ${\mathbb{Z}}[G]$-分解：
>
> $$
> \cdots \xrightarrow{\ \operatorname{N}\ } {\mathbb{Z}}[G] \xrightarrow{\sigma - 1} {\mathbb{Z}}[G] \xrightarrow{\ \operatorname{N}\ } {\mathbb{Z}}[G] \xrightarrow{\sigma - 1} {\mathbb{Z}}[G] \xrightarrow{\ \varepsilon\ } {\mathbb{Z}} \to 0.
> $$
>
>   因此对任意 $G$-模 $M$ 与 $i \ge 1$，有 $H^0(G, M) = M^G$ 以及
>
> $$
> H^{2i-1}(G, M) \cong \frac{\operatorname{ker}(\operatorname{N}\colon M \to M)}{(\sigma - 1)M}, \qquad H^{2i}(G, M) \cong \frac{M^G}{\operatorname{N} M}.
> $$
>
>   特别地 $H^j(G, M) \cong H^{j+2}(G, M)$ 对一切 $j \ge 1$ 成立。

**证明.** $\operatorname{ker} \varepsilon$ 由 $\sigma^k - 1 = (\sigma - 1)(1 + \sigma + \cdots + \sigma^{k-1})$ 生成，故 $\operatorname{ker}\varepsilon = (\sigma - 1){\mathbb{Z}}[G]$。设 $x = \sum_i a_i\sigma^i$。$(\sigma - 1)x = 0$ 当且仅当诸 $a_i$ 全相等，即 $x \in {\mathbb{Z}}\operatorname{N} = \operatorname{N}\,{\mathbb{Z}}[G]$（因 $\operatorname{N}\sigma = \operatorname{N}$）；$\operatorname{N} x = (\sum_i a_i)\operatorname{N} = 0$ 当且仅当 $\sum_i a_i = 0$，即 $x \in \operatorname{ker}\varepsilon = (\sigma - 1){\mathbb{Z}}[G]$。故序列正合。用 $\operatorname{Hom}_{{\mathbb{Z}}[G]}({\mathbb{Z}}[G], M) \cong M$（$\varphi \mapsto \varphi(1)$）替换各项，乘以 $r \in {\mathbb{Z}}[G]$ 变为 $m \mapsto rm$，得上链复形 $M \xrightarrow{\sigma - 1} M \xrightarrow{\operatorname{N}} M \xrightarrow{\sigma - 1} M \to \cdots$，读出各上同调群。 $\blacksquare$

#### 例 6.9（循环群的典型计算）

  设 $G = \langle\sigma\rangle$ 为 $n$ 阶循环群。
  
1. 平凡模 ${\mathbb{Z}}$：$\sigma - 1$ 作用为 $0$，$\operatorname{N}$ 作用为乘以 $n$，故 $H^{2i-1}(G, {\mathbb{Z}}) = 0$，$H^{2i}(G, {\mathbb{Z}}) \cong {\mathbb{Z}}/n$（$i \ge 1$）。
2. 平凡模 ${\mathbb{F}}_p$ 且 $p \mid n$：$\sigma - 1$ 与 $\operatorname{N}$ 都作用为 $0$，故 $H^j(G, {\mathbb{F}}_p) \cong {\mathbb{F}}_p$ 对一切 $j \ge 0$ 成立。
3. 循环 Galois 扩张 $L/K$：$H^2(G, L^\times) \cong K^\times/\operatorname{N}_{L/K}(L^\times)$，即章首所述的范数商。
4. ${\mathbb{Z}}/p$ 被平凡模 ${\mathbb{F}}_p$ 的扩张：$H^2({\mathbb{Z}}/p, {\mathbb{F}}_p) \cong {\mathbb{F}}_p$。用 $\{0, 1, \dots, p - 1\}$ 表示 ${\mathbb{Z}}/p$，“进位”上链 $c(i, j) = 1$（$i + j \ge p$）、$c(i, j) = 0$（$i + j < p$）恰是扩张 $0 \to {\mathbb{Z}}/p \xrightarrow{\cdot p} {\mathbb{Z}}/p^2 \to {\mathbb{Z}}/p \to 0$ 关于截面 $i \mapsto i$ 的上循环，因为 $i + j = \bigl((i + j) \bmod p\bigr) + p\,c(i, j)$。${\mathbb{Z}}/p^2$ 不可裂（它只有一个 $p$ 阶子群），故 $[c] \ne 0$ 生成 $H^2$。把 $\iota$ 换成 $\iota \circ a$（$a \in {\mathbb{F}}_p^\times$）得到类 $a^{-1}[c]$，因此 $p - 1$ 个非零类都由群 ${\mathbb{Z}}/p^2$ 实现。

> [!WARNING] 扩张的等价类不是群的同构类
> $H^2({\mathbb{Z}}/p, {\mathbb{F}}_p)$ 有 $p$ 个元素，对应的群却只有 ${\mathbb{Z}}/p \times {\mathbb{Z}}/p$ 与 ${\mathbb{Z}}/p^2$ 两种：等价要求在 $M$ 与 $G$ 上都是恒等，而用 $\operatorname{Aut}(M)$ 或 $\operatorname{Aut}(G)$ 扭转 $\iota, \pi$ 会改变扩张类。同样，$H^2({\mathbb{Z}}/2 \times {\mathbb{Z}}/2, {\mathbb{F}}_2) \cong {\mathbb{F}}_2^3$（第 6.3 节）的 $8$ 个类只给出 $4$ 种群：$({\mathbb{Z}}/2)^3$（$1$ 个类）、${\mathbb{Z}}/4 \times {\mathbb{Z}}/2$（$3$ 个）、$8$ 阶二面体群 $D_4$（$3$ 个）、四元数群 $Q_8$（$1$ 个），第 6.4 节的脚本逐一验证了这一分布。另须注意，定理 6.7 只分类核为交换群、作用给定的扩张。核 $N$ 非交换时，给定外作用 $G \to \operatorname{Out}(N)$ 的扩张是否存在由 $H^3(G, Z(N))$ 中的一个障碍类决定；障碍为零时，这些扩张构成 $H^2(G, Z(N))$ 的主齐性空间（证明从略）。“$H^3$ 容纳障碍”的模式将在第 6.2 节的形变理论中再次出现。

### 6.1.4 限制、膨胀、Shapiro 引理与膨胀–限制正合列

设 $\alpha\colon G' \to G$ 为群同态，$M$ 为 $G$-模，$M'$ 为 $G'$-模，$\beta\colon M \to M'$ 为加法同态。若 $\beta(\alpha(g')m) = g'\beta(m)$，称 $(\alpha, \beta)$ **相容**（compatible）；此时 $f \mapsto \beta \circ f \circ (\alpha \times \cdots \times \alpha)$ 与 (6.1) 交换，诱导 $H^n(G, M) \to H^n(G', M')$。三种基本情形：

1. **限制**（restriction）$\operatorname{Res}\colon H^n(G, M) \to H^n(H, M)$：$H \le G$，$\alpha$ 为包含，$\beta = \mathrm{id}$；
2. **膨胀**（inflation）$\operatorname{Inf}\colon H^n(G/N, M^N) \to H^n(G, M)$：$N$ 为正规子群，$\alpha\colon G \to G/N$ 为商映射，$\beta\colon M^N \hookrightarrow M$ 为包含；
3. **共轭作用**（conjugation action）：$N$ 正规，$g \in G$，$\alpha(x) = g^{-1}xg$（$x \in N$），$\beta(m) = gm$。它给出 $G$ 在 $H^n(N, M)$ 上的左作用，$N$ 中元素作用平凡（次数为 $0$ 时，$H^0(N, M) = M^N$ 上 $N$ 的作用本来就平凡；一般次数可用维数移位证明，从略），故 $G/N$ 作用于 $H^n(N, M)$；限制映射 $H^n(G, M) \to H^n(N, M)$ 的像落在不变量 $H^n(N, M)^{G/N}$ 中（证明同样从略）。

> [!IMPORTANT] 引理 6.10（Shapiro 引理）
> 设 $H \le G$，$N$ 为 $H$-模，**余诱导模**（coinduced module）$\operatorname{Coind}_H^G N = \operatorname{Hom}_{{\mathbb{Z}}[H]}({\mathbb{Z}}[G], N)$ 带 $G$-作用 $(g\varphi)(x) = \varphi(xg)$。则对一切 $n \ge 0$，$H^n(G, \operatorname{Coind}_H^G N) \cong H^n(H, N)$。当 $[G : H] < \infty$ 时 $\operatorname{Coind}_H^G N \cong {\mathbb{Z}}[G] \otimes_{{\mathbb{Z}}[H]} N$。特别地（$H = 1$），$H^n(G, \operatorname{Hom}_{\mathbb{Z}}({\mathbb{Z}}[G], A)) = 0$ 对任意交换群 $A$ 与 $n \ge 1$ 成立。

**证明.** ${\mathbb{Z}}[G]$ 是自由左 ${\mathbb{Z}}[H]$-模（基为右陪集代表元），故标准分解 $P_\bullet \to {\mathbb{Z}}$ 也是 ${\mathbb{Z}}$ 的自由 ${\mathbb{Z}}[H]$-分解。由张量–同态伴随，$\operatorname{Hom}_{{\mathbb{Z}}[G]}(P_n, \operatorname{Hom}_{{\mathbb{Z}}[H]}({\mathbb{Z}}[G], N)) \cong \operatorname{Hom}_{{\mathbb{Z}}[H]}(P_n, N)$ 关于 $P_n$ 自然，故两个上链复形同构。有限指数时，映射 ${\mathbb{Z}}[G] \otimes_{{\mathbb{Z}}[H]} N \to \operatorname{Coind}_H^G N$，$g \otimes y \mapsto \varphi_{g, y}$，其中 $\varphi_{g,y}(x) = (xg)y$（若 $xg \in H$）、$\varphi_{g,y}(x) = 0$（若 $xg \notin H$），是 $G$-模同态；取左陪集代表元 $g_1, \dots, g_r$（$G = \bigsqcup_i g_iH$），则 $\varphi$ 由其在右陪集代表元 $g_1^{-1}, \dots, g_r^{-1}$ 上的值决定，而 $\sum_i g_i \otimes y_i$ 的像在 $g_j^{-1}$ 处取值 $y_j$，故该映射是同构。 $\blacksquare$

> [!IMPORTANT] 定理 6.11（有限群的上同调被群阶零化）
> 设 $G$ 有限。则对任意 $G$-模 $M$ 与 $n \ge 1$，$|G| \cdot H^n(G, M) = 0$。

**证明.** 设 $f \in Z^n(G, M)$，令 $u(g_1, \dots, g_{n-1}) = \sum_{s \in G} f(g_1, \dots, g_{n-1}, s) \in C^{n-1}(G, M)$。在 $(g_1, \dots, g_n, s)$ 处写出 $d^n f = 0$：
  
$$
\begin{aligned}
      0 &= g_1 f(g_2, \dots, g_n, s) + \sum_{j=1}^{n-1}(-1)^j f(\dots, g_jg_{j+1}, \dots, g_n, s) \\
      &\quad + (-1)^n f(g_1, \dots, g_{n-1}, g_ns) + (-1)^{n+1} f(g_1, \dots, g_n).
    \end{aligned}
$$

  对 $s \in G$ 求和；由于 $s \mapsto g_ns$ 是 $G$ 的置换，第三项之和为 $(-1)^n u(g_1, \dots, g_{n-1})$。于是 $0 = (d^{n-1}u)(g_1, \dots, g_n) + (-1)^{n+1}|G|f(g_1, \dots, g_n)$，即 $|G|f = d^{n-1}\bigl((-1)^n u\bigr) \in B^n(G, M)$。 $\blacksquare$

由此，若乘以 $|G|$ 是 $M$ 的双射（例如 $M$ 为 ${\mathbb{Q}}$-向量空间，或 $\operatorname{char} k$ 不整除 $|G|$ 时的 $k$-向量空间），则 $H^n(G, M) = 0$（$n \ge 1$）：$H^n(|G|\cdot)$ 既是零又是双射。若 $M$ 是有限生成交换群，则 $C^n(G, M)$ 有限生成，$H^n(G, M)$ 是被 $|G|$ 零化的有限生成交换群，从而有限。对有限指数子群还有余限制 $\operatorname{Cor}\colon H^n(H, M) \to H^n(G, M)$，满足 $\operatorname{Cor}\circ\operatorname{Res} = [G : H]$（证明从略）；于是到 Sylow $p$-子群的限制在 $p$-准素部分上单。

> [!IMPORTANT] 定理 6.12（膨胀–限制正合列）
> 设 $N$ 为 $G$ 的正规子群，$M$ 为 $G$-模。
>
> 1. $0 \to H^1(G/N, M^N) \xrightarrow{\operatorname{Inf}} H^1(G, M) \xrightarrow{\operatorname{Res}} H^1(N, M)$ 正合。
> 2. 若 $n \ge 2$ 且 $H^j(N, M) = 0$ 对 $1 \le j \le n - 1$ 成立，则 $0 \to H^n(G/N, M^N) \to H^n(G, M) \to H^n(N, M)$ 正合。

**证明.** (1) $\operatorname{Inf}$ 单：设 $f\colon G/N \to M^N$ 为交叉同态，且其拉回 $f\circ\pi$ 为主交叉同态：$f(\pi(g)) = gm - m$。取 $g \in N$ 得 $nm = m$ 对一切 $n \in N$ 成立，即 $m \in M^N$，故 $f$ 本身在 $Z^1(G/N, M^N)$ 中是主交叉同态。$\operatorname{Res} \circ \operatorname{Inf} = 0$ 是因为拉回的交叉同态在 $N$ 上取值 $f(1) = 0$。反之设 $f \in Z^1(G, M)$ 在 $N$ 上为主交叉同态：$f(n) = nm_0 - m_0$。令 $f' = f - d^0 m_0$，它与 $f$ 同类且 $f'|_N = 0$。于是 $f'(gn) = f'(g) + gf'(n) = f'(g)$，$f'$ 在陪集 $gN$ 上为常值；又 $ng \in gN$，故 $f'(g) = f'(ng) = f'(n) + nf'(g) = nf'(g)$，即 $f'(g) \in M^N$。因此 $f'$ 来自交叉同态 $G/N \to M^N$，即 $[f] \in \operatorname{im}\operatorname{Inf}$。

  (2) 将在第 6.3 节由 Lyndon–Hochschild–Serre 谱序列导出（推论 6.38）。 $\blacksquare$

### 6.1.5 群同调、Tate 上同调与杯积

与群上同调对偶的是群同调；对有限群，二者可经范数映射首尾拼接成双向无限的 Tate 上同调，而杯积则赋予上同调以分次环结构。

> [!NOTE] 定义 6.13（群同调）
> 设 $M$ 为左 ${\mathbb{Z}}[G]$-模，把 ${\mathbb{Z}}$ 视为平凡右 ${\mathbb{Z}}[G]$-模。定义 $G$ 以 $M$ 为系数的第 $n$ 个**群同调群**（group homology）为
>
> $$
> H_n(G, M) \coloneqq \operatorname{Tor}_n^{{\mathbb{Z}}[G]}({\mathbb{Z}}, M) \qquad (n \ge 0).
> $$
>
>   它是右正合的**余不变量**（coinvariants）函子 $M \mapsto M_G \coloneqq M/\langle gm - m : g \in G,\ m \in M \rangle \cong {\mathbb{Z}} \otimes_{{\mathbb{Z}}[G]} M$ 的左导出函子；将标准分解 $P_\bullet$ 经 $x \cdot g \coloneqq g^{-1}x$ 视为右 ${\mathbb{Z}}[G]$-模后，可用复形 $P_\bullet \otimes_{{\mathbb{Z}}[G]} M$ 的同调计算。

> [!IMPORTANT] 命题 6.14（低次群同调与 Hopf 公式）
> (1) $H_0(G, M) = M_G$。(2) $H_1(G, {\mathbb{Z}}) \cong G^{\mathrm{ab}} = G/[G, G]$。(3) 若 $G \cong F/R$（$F$ 为自由群），则有 **Hopf 公式** $H_2(G, {\mathbb{Z}}) \cong (R \cap [F, F])/[F, R]$；当 $G$ 有限时，由万有系数定理（第 5.3 节定理 5.35），Schur 乘子满足 $H^2(G, {\mathbb{C}}^\times) \cong \operatorname{Hom}(H_2(G, {\mathbb{Z}}), {\mathbb{C}}^\times) \cong H_2(G, {\mathbb{Z}})$（非典范）。

**证明要点.** (1) 由 $\operatorname{Tor}_0$ 的定义即得。(2) 记增广理想 $I_G \coloneqq \operatorname{ker}(\varepsilon \colon {\mathbb{Z}}[G] \to {\mathbb{Z}})$。对短正合列 $0 \to I_G \to {\mathbb{Z}}[G] \to {\mathbb{Z}} \to 0$ 施以 $-\otimes_{{\mathbb{Z}}[G]} {\mathbb{Z}}$，因 ${\mathbb{Z}}[G]$ 自由且 ${\mathbb{Z}} \otimes_{{\mathbb{Z}}[G]} {\mathbb{Z}} \cong {\mathbb{Z}}$，得 $H_1(G, {\mathbb{Z}}) = \operatorname{Tor}_1^{{\mathbb{Z}}[G]}({\mathbb{Z}}, {\mathbb{Z}}) \cong \operatorname{ker}(I_G \otimes_{{\mathbb{Z}}[G]} {\mathbb{Z}} \to {\mathbb{Z}}[G] \otimes_{{\mathbb{Z}}[G]} {\mathbb{Z}}) = I_G/I_G^2$。由恒等式 $(gh - 1) - (g - 1) - (h - 1) = (g - 1)(h - 1) \in I_G^2$ 知 $g \mapsto (g - 1) \bmod I_G^2$ 诱导群同态 $G^{\mathrm{ab}} \to I_G/I_G^2$，其逆由 $g - 1 \mapsto g \bmod [G, G]$ 给出。(3) Hopf 公式可对扩张 $1 \to R \to F \to G \to 1$ 应用同调型 LHS 五项正合列（利用自由群满足 $H_2(F, {\mathbb{Z}}) = 0$ 与 $H_1(F, {\mathbb{Z}}) = F^{\mathrm{ab}}$）直接推出；有限群的最后同构因 $H_2(G, {\mathbb{Z}})$ 有限且 ${\mathbb{C}}^\times$ 可除。 $\blacksquare$

有限指数子群 $H \le G$ 的同调转移（限制）映射 $\mathrm{tr} \colon H_1(G, {\mathbb{Z}}) \to H_1(H, {\mathbb{Z}})$（即下文 Tate 上同调中的限制映射 $\mathrm{Res} \colon \widehat{H}^{-2}(G, {\mathbb{Z}}) \to \widehat{H}^{-2}(H, {\mathbb{Z}})$）恰好就是第 2.1 节定义 2.15 的转移同态 $V_{G \to H} \colon G^{\mathrm{ab}} \to H^{\mathrm{ab}}$。

当 $G$ 有限时，范数元 $\operatorname{N}_G \coloneqq \sum_{g \in G} g \in {\mathbb{Z}}[G]$ 零化 $I_G M$ 且像落入 $M^G$，从而诱导出范数映射 $\overline{\operatorname{N}}_G \colon M_G \to M^G$。沿 $\overline{\operatorname{N}}_G$ 将群同调与群上同调拼接，便得到 Tate 上同调。

> [!NOTE] 定义 6.15（Tate 上同调）
> 设 $G$ 为有限群，$M$ 为 $G$-模。对任意整数 $n \in {\mathbb{Z}}$，定义 **Tate 上同调群**（Tate cohomology group）为
>
> $$
> \widehat{H}^n(G, M) \coloneqq \begin{cases}
>       H^n(G, M), & n \ge 1, \\
>       \operatorname{coker}(\overline{\operatorname{N}}_G) = M^G / \operatorname{N}_G M, & n = 0, \\
>       \operatorname{ker}(\overline{\operatorname{N}}_G) = \operatorname{ker}(\operatorname{N}_G \colon M \to M) / I_G M, & n = -1, \\
>       H_{-n-1}(G, M), & n \le -2.
>     \end{cases}
> $$

等价地，将 ${\mathbb{Z}}$ 的有限生成自由 ${\mathbb{Z}}[G]$-分解 $P_\bullet \to {\mathbb{Z}}$（例如标准分解）与其 ${\mathbb{Z}}$-对偶 ${\mathbb{Z}} \to P^\bullet = \operatorname{Hom}_{\mathbb{Z}}(P_\bullet, {\mathbb{Z}})$ 沿复合 $P_0 \xrightarrow{\varepsilon} {\mathbb{Z}} \xrightarrow{\varepsilon^*} P_0^*$ 拼接成覆盖一切整数次的无环自由 ${\mathbb{Z}}[G]$-复形（**完全分解**，complete resolution）$F_\bullet$，则 $\widehat{H}^n(G, M) \cong H^n(\operatorname{Hom}_{{\mathbb{Z}}[G]}(F_\bullet, M))$ 对一切 $n \in {\mathbb{Z}}$ 统一成立。于是每个 $G$-模短正合列 $0 \to M' \to M \to M'' \to 0$ 皆诱导双向无限长正合列 $\cdots \to \widehat{H}^{-1}(G, M'') \to \widehat{H}^0(G, M') \to \widehat{H}^0(G, M) \to \widehat{H}^0(G, M'') \to \widehat{H}^1(G, M') \to \cdots$。特别地，对有限循环群 $G = \langle\sigma\rangle$，命题 6.8 的周期性延拓到全体整数：$\widehat{H}^{k+2}(G, M) \cong \widehat{H}^k(G, M)$（$\forall\, k \in {\mathbb{Z}}$）。

在局部类域论（卷六·第 1.3 节）中，设 $L/K$ 为局部域的有限 Galois 扩张、$G = \operatorname{Gal}(L/K)$，局部基本类 $u_{L/K} \in H^2(G, L^\times)$（$H^2(G, L^\times) \cong \tfrac{1}{[L:K]}{\mathbb{Z}}/{\mathbb{Z}}$ 的生成元）经下述杯积诱导对一切 $n \in {\mathbb{Z}}$ 成立的 **Tate 同构** $\widehat{H}^n(G, {\mathbb{Z}}) \xrightarrow{\sim} \widehat{H}^{n+2}(G, L^\times)$；取 $n = -2$ 即得局部 Artin 互反同构：

$$
\begin{aligned}
    G^{\mathrm{ab}} &= H_1(G, {\mathbb{Z}}) = \widehat{H}^{-2}(G, {\mathbb{Z}}) \\
    &\xrightarrow{\;\sim\;} \widehat{H}^0(G, L^\times) = K^\times/\operatorname{N}_{L/K}(L^\times).
  \end{aligned}
$$

> [!NOTE] 定义 6.16（杯积）
> 设 $M, N$ 为 $G$-模，$M \otimes_{\mathbb{Z}} N$ 配备对角 $G$-作用 $g(m \otimes n) = gm \otimes gn$。对非齐次上链 $f \in C^p(G, M)$ 与 $h \in C^q(G, N)$，定义其**杯积**（cup product）$f \smile h \in C^{p+q}(G, M \otimes_{\mathbb{Z}} N)$ 为
>
> $$
> \begin{aligned}
>       &(f \smile h)(g_1, \dots, g_{p+q}) \\
>       &\quad \coloneqq f(g_1, \dots, g_p) \otimes (g_1 \cdots g_p)\, h(g_{p+1}, \dots, g_{p+q}).
>     \end{aligned}
> $$

> [!IMPORTANT] 命题 6.17（杯积的 Leibniz 法则与上同调环）
> (1) 对 $f \in C^p(G, M)$、$h \in C^q(G, N)$，有 $d(f \smile h) = (df) \smile h + (-1)^p f \smile (dh)$，故杯积下降为双线性配对
>
> $$
> \smile \colon H^p(G, M) \times H^q(G, N) \longrightarrow H^{p+q}(G, M \otimes_{\mathbb{Z}} N)
> $$
>
>   （有限群上并可一致延拓至全部整数次的 Tate 上同调）。
>   (2) 杯积满足结合律、以 $1 \in H^0(G, {\mathbb{Z}})$ 为单位元，且在交换因子 $M \otimes N \xrightarrow{\sim} N \otimes M$ 下**分次交换**：$a \smile b = (-1)^{pq} b \smile a$（$a \in H^p, b \in H^q$）。特别地，当 $R$ 为平凡 $G$-作用的交换环时，与乘法 $R \otimes_{\mathbb{Z}} R \to R$ 复合使 $H^\bullet(G, R) = \bigoplus_{n \ge 0} H^n(G, R)$ 成为分次交换 $R$-代数。

**证明要点.** (1) 由 (6.1) 展开 $(df) \smile h + (-1)^p f \smile (dh)$ 在 $(g_1, \dots, g_{p+q+1})$ 处的值：前一项的末项 $(-1)^{p+1} f(g_1, \dots, g_p) \otimes (g_1\cdots g_{p+1})h(g_{p+2}, \dots, g_{p+q+1})$ 与后一项的首项 $(-1)^p f(g_1, \dots, g_p) \otimes (g_1\cdots g_p)\bigl(g_{p+1}h(g_{p+2}, \dots, g_{p+q+1})\bigr)$ 恰好抵消，其余各项逐一拼成 $d(f \smile h)$。(2) 结合律直接由定义验证；分次交换性来自标准分解上对角逼近 $\Delta \colon P_\bullet \to P_\bullet \otimes_{\mathbb{Z}} P_\bullet$ 与其交换版本链同伦（比较定理，第 5.3 节引理 5.28）。 $\blacksquare$

例如：$H^\bullet({\mathbb{Z}}/n, {\mathbb{Z}}) \cong {\mathbb{Z}}[u]/(nu)$（$\deg u = 2$），与生成元 $u$ 作杯积恰给出有限循环群 Tate 上同调的 $2$-周期同构 $\widehat{H}^k \xrightarrow{\sim} \widehat{H}^{k+2}$；$H^\bullet({\mathbb{Z}}/2, {\mathbb{F}}_2) \cong {\mathbb{F}}_2[x]$（$\deg x = 1$）；而对奇素数 $p$，分次交换性迫使一次元平方为零，故 $H^\bullet({\mathbb{Z}}/p, {\mathbb{F}}_p) \cong \bigwedge_{{\mathbb{F}}_p}(y) \otimes_{{\mathbb{F}}_p} {\mathbb{F}}_p[x]$（$\deg y = 1, \deg x = 2$）。

## 6.2 Hochschild（上）同调

本节 $k$ 为域，$A$ 为含幺结合 $k$-代数，$\otimes = \otimes_k$。（若 $k$ 只是交换环而 $A$ 作为 $k$-模投射，下面关于 Bar 分解与 Hochschild 复形的结论仍成立，只需把“自由 $A^e$-模”改为“投射 $A^e$-模”。）$A$-双模 $M$ 总假定 $k$ 在两侧的作用一致。

### 6.2.1 包络代数与 Hochschild 复形

> [!NOTE] 定义 6.18（包络代数与 Hochschild（上）同调）
> $A$ 的**包络代数**（enveloping algebra）是 $A^e = A \otimes A^{\mathrm{op}}$。$A$-双模 $M$ 等同于左 $A^e$-模：$(a \otimes b)m = amb$；也等同于右 $A^e$-模：$m(a \otimes b) = bma$。乘法 $\mu\colon A^e \to A$，$a \otimes b \mapsto ab$ 是左 $A^e$-模满同态。定义 $A$ 以 $M$ 为系数的 **Hochschild 同调**与 **Hochschild 上同调**为
>
> $$
> \mathit{HH}_n(A, M) = \operatorname{Tor}^{A^e}_n(A, M), \qquad \mathit{HH}^n(A, M) = \operatorname{Ext}^n_{A^e}(A, M),
> $$
>
>   其中 $\operatorname{Tor}$ 的第一个变元 $A$ 按上述方式视为右 $A^e$-模：$x(a \otimes b) = bxa$。简记 $\mathit{HH}_n(A) = \mathit{HH}_n(A, A)$、$\mathit{HH}^n(A) = \mathit{HH}^n(A, A)$。

> [!IMPORTANT] 命题 6.19（$A$ 的 Bar 分解）
> 令 $B_n = A^{\otimes(n+2)}$，以外侧两个因子作为 $A$-双模，
>
> $$
> b'(a_0 \otimes \cdots \otimes a_{n+1}) = \sum_{i=0}^{n} (-1)^i a_0 \otimes \cdots \otimes a_ia_{i+1} \otimes \cdots \otimes a_{n+1}.
> $$
>
>   则 $\cdots \to B_1 \xrightarrow{b'} B_0 \xrightarrow{\mu} A \to 0$ 是 $A$ 的自由 $A^e$-分解，且 $B_n \cong A^e \otimes A^{\otimes n}$。

**证明.** $b'$ 是双模同态，$b'b' = 0$ 的验证与引理 6.2 相同（两次相邻收缩的符号抵消）。令 $s(a_0 \otimes \cdots \otimes a_{n+1}) = 1 \otimes a_0 \otimes \cdots \otimes a_{n+1}$（$k$-线性），$s(a) = 1 \otimes a$。$b's$ 的 $i = 0$ 项为恒等，其余各项恰为 $-sb'$，故 $b's + sb' = \mathrm{id}$（在 $B_0$ 上为 $b's + s\mu = \mathrm{id}$），且 $\mu s = \mathrm{id}$：增广复形作为 $k$-向量空间复形可缩，从而正合。$B_n = A \otimes A^{\otimes n} \otimes A$ 作为 $A^e$-模同构于 $A^e \otimes A^{\otimes n}$，而 $A^{\otimes n}$ 是自由 $k$-模，故 $B_n$ 是自由 $A^e$-模。 $\blacksquare$

> [!IMPORTANT] 命题 6.20（Hochschild 复形）
> 令 $C^n(A, M) = \operatorname{Hom}_k(A^{\otimes n}, M)$（$C^0 = M$），
>
> $$
> \begin{aligned}
>       (\delta f)(a_1, \dots, a_{n+1}) &= a_1 f(a_2, \dots, a_{n+1}) \\
>       &\quad + \sum_{i=1}^{n} (-1)^i f(a_1, \dots, a_ia_{i+1}, \dots, a_{n+1}) \\
>       &\quad + (-1)^{n+1} f(a_1, \dots, a_n)\,a_{n+1};
>     \end{aligned} \tag{6.3}
> $$
>
>   令 $C_n(A, M) = M \otimes A^{\otimes n}$，
>
> $$
> \begin{aligned}
>       b(m \otimes a_1 \otimes \cdots \otimes a_n) &= ma_1 \otimes a_2 \otimes \cdots \otimes a_n \\
>       &\quad + \sum_{i=1}^{n-1}(-1)^i m \otimes \cdots \otimes a_ia_{i+1} \otimes \cdots \\
>       &\quad + (-1)^n a_nm \otimes a_1 \otimes \cdots \otimes a_{n-1}.
>     \end{aligned}
> $$
>
>   则 $\mathit{HH}^n(A, M) = H^n(C^\bullet(A, M), \delta)$，$\mathit{HH}_n(A, M) = H_n(C_\bullet(A, M), b)$。

**证明.** $A^e$-线性映射 $F\colon A \otimes A^{\otimes n} \otimes A \to M$ 由 $f(a_1, \dots, a_n) = F(1 \otimes a_1 \otimes \cdots \otimes a_n \otimes 1)$ 决定，逆为 $F(a_0 \otimes \cdots \otimes a_{n+1}) = a_0 f(a_1, \dots, a_n)a_{n+1}$，故 $\operatorname{Hom}_{A^e}(B_n, M) \cong C^n(A, M)$。把 $b'$ 作用于 $1 \otimes a_1 \otimes \cdots \otimes a_{n+1} \otimes 1$：$i = 0$ 项给出 $a_1 \otimes a_2 \otimes \cdots \otimes 1$，对应 $a_1 f(a_2, \dots)$；$1 \le i \le n$ 项对应 $(-1)^i f(\dots, a_ia_{i+1}, \dots)$；$i = n + 1$ 项给出 $1 \otimes a_1 \otimes \cdots \otimes a_n \otimes a_{n+1}$，对应 $(-1)^{n+1}f(a_1, \dots, a_n)a_{n+1}$。这就是 (6.3)。同调情形同理：把 $B_\bullet$ 视为右 $A^e$-模的分解（$x(a \otimes b) = bxa$），用 $B_n \otimes_{A^e} M \cong M \otimes A^{\otimes n}$，$(a_0 \otimes x \otimes a_{n+1}) \otimes m \mapsto a_{n+1}ma_0 \otimes x$，$b'$ 变为 $b$。 $\blacksquare$

> **注 6.21（群代数）**：
  对群代数 $A = k[G]$，有 $\mathit{HH}^n(k[G], M) \cong H^n(G, M^{\mathrm{ad}})$，其中 $M^{\mathrm{ad}}$ 是 $M$ 配以共轭作用 $g \cdot m = gmg^{-1}$。证明要点：$k[G]^{\mathrm{op}} \cong k[G]$（$g \mapsto g^{-1}$），故 $k[G]^e \cong k[G \times G]$，双模 $M$ 成为 $G \times G$-模 $(g, h)m = gmh^{-1}$；$k[G]$ 作为 $k[G \times G]$-模是对角子群 $\Delta \cong G$ 上平凡模的诱导模 $k[G \times G] \otimes_{k[\Delta]} k$（$G \times G$ 在 $G$ 上传递作用，$1$ 的稳定子群为 $\Delta$），再由 Shapiro 引理的诱导模形式 $\operatorname{Ext}^n_{k[G \times G]}(k[G \times G] \otimes_{k[\Delta]} k, M) \cong \operatorname{Ext}^n_{k[\Delta]}(k, M)$（证明与引理 6.10 相同，用 $\otimes$–$\operatorname{Hom}$ 伴随）即得，$\Delta$ 在 $M$ 上的作用正是共轭。因此 Hochschild 上同调是群上同调在一般结合代数上的推广。

### 6.2.2 低次 Hochschild 上同调与形变

由 (6.3)，$(\delta m)(a) = am - ma$，$(\delta f)(a, b) = af(b) - f(ab) + f(a)b$，$(\delta\varphi)(a, b, c) = a\varphi(b, c) - \varphi(ab, c) + \varphi(a, bc) - \varphi(a, b)c$。立即得到：

> [!IMPORTANT] 命题 6.22（零次与一次）
> $\mathit{HH}^0(A, M) = \{m \in M \mid am = ma,\ \forall a\}$，特别地 $\mathit{HH}^0(A) = Z(A)$ 为中心；$\mathit{HH}^1(A, M) = \operatorname{Der}_k(A, M)/\operatorname{InnDer}(A, M)$ 为**外导子**（outer derivation）之群，其中 $\operatorname{InnDer}$ 由内导子 $a \mapsto am - ma$ 组成；$\mathit{HH}_0(A, M) = M/[A, M]$，特别地 $\mathit{HH}_0(A) = A/[A, A]$。若 $A$ 交换，则 $\mathit{HH}^1(A) = \operatorname{Der}_k(A)$。

> [!NOTE] 定义 6.23（无穷小形变）
> 记 $\mu(a, b) = ab$。$A$ 的**无穷小形变**（infinitesimal deformation）是 $A[t]/(t^2) = A \oplus tA$ 上形如 $\mu_t = \mu + t\mu_1$ 的 $k[t]/(t^2)$-双线性结合乘法，其中 $\mu_1 \in C^2(A, A)$。两个无穷小形变 $\mu + t\mu_1$ 与 $\mu + t\mu_1'$ **等价**，若存在 $k[t]/(t^2)$-线性映射 $\phi = \mathrm{id} + t\phi_1$（$\phi_1 \in C^1(A, A)$）使 $\phi(\mu_t'(a, b)) = \mu_t(\phi(a), \phi(b))$。

> [!IMPORTANT] 定理 6.24（$\mathit{HH}^2$ 分类无穷小形变）
> $\mu + t\mu_1$ 结合当且仅当 $\delta\mu_1 = 0$；两个无穷小形变等价当且仅当 $\mu_1' - \mu_1 \in \operatorname{im}\delta$。因此无穷小形变的等价类与 $\mathit{HH}^2(A)$ 一一对应，平凡形变对应 $0$。

**证明.** 模 $t^2$ 展开：$(a \ast b) \ast c = (ab)c + t\bigl(\mu_1(ab, c) + \mu_1(a, b)c\bigr)$，$a \ast (b \ast c) = a(bc) + t\bigl(\mu_1(a, bc) + a\mu_1(b, c)\bigr)$。二者相等当且仅当 $a\mu_1(b, c) - \mu_1(ab, c) + \mu_1(a, bc) - \mu_1(a, b)c = 0$，即 $\delta\mu_1 = 0$。对等价：$\phi$ 必可逆（逆为 $\mathrm{id} - t\phi_1$），且
  
$$
\begin{aligned}
      \phi(\mu_t'(a, b)) &= ab + t\bigl(\mu_1'(a, b) + \phi_1(ab)\bigr), \\
      \mu_t(\phi(a), \phi(b)) &= ab + t\bigl(\mu_1(a, b) + \phi_1(a)b + a\phi_1(b)\bigr),
    \end{aligned}
$$

  二者相等当且仅当 $\mu_1' - \mu_1 = a\phi_1(b) - \phi_1(ab) + \phi_1(a)b = \delta\phi_1$。 $\blacksquare$

与定理 6.7 平行，$\mathit{HH}^2(A, M)$ 还分类 $A$ 被双模 $M$ 的 **Hochschild 扩张**：$k$-代数满同态 $E \to A$，其核 $I$ 满足 $I^2 = 0$ 并作为 $A$-双模同构于 $M$；取 $k$-线性截面，乘法的偏差给出 2-上循环，证明与群的情形逐字平行，从略。

形变可以继续推进。**形式形变**（formal deformation）是 $A[[t]]$ 上的 $k[[t]]$-双线性结合乘法 $\mu_t = \mu + \sum_{i \ge 1} t^i\mu_i$（$\mu_i \in C^2(A, A)$）；两个形式形变的等价按定义 6.23 的方式定义，只是 $\phi = \mathrm{id} + \sum_{i \ge 1} t^i\phi_i$ 为 $k[[t]]$-线性映射（它自动可逆）。对 $f, g \in C^2(A, A)$ 令 $(f \circ g)(a, b, c) = f(g(a, b), c) - f(a, g(b, c))$。比较 $(a \ast b) \ast c - a \ast (b \ast c)$ 的 $t^n$ 系数，并把 $i = 0$ 或 $j = 0$ 的项归并为 $-\delta\mu_n$，得结合性等价于

$$
\delta\mu_n = \sum_{i + j = n,\ i, j \ge 1} \mu_i \circ \mu_j \qquad (n \ge 1). \tag{6.4}
$$

> [!IMPORTANT] 定理 6.25（Gerstenhaber 障碍理论）
> 设 $\mu_1, \dots, \mu_{n-1}$ 使 (6.4) 对 $1, \dots, n - 1$ 成立（即 $\mu + \sum_{i<n} t^i\mu_i$ 模 $t^n$ 结合）。则 $\mathrm{Ob}_n = \sum_{i+j=n,\, i,j\ge1} \mu_i \circ \mu_j$ 是 Hochschild 3-上循环，且存在 $\mu_n$ 使乘法模 $t^{n+1}$ 结合当且仅当 $[\mathrm{Ob}_n] = 0 \in \mathit{HH}^3(A)$。特别地：若 $\mathit{HH}^3(A) = 0$，每个 2-上循环 $\mu_1$ 都可延拓为形式形变；若 $\mathit{HH}^2(A) = 0$，每个形式形变都等价于平凡形变（称 $A$ **刚性**，rigid）。

**证明要点.** “当且仅当”直接来自 (6.4)。关键是 $\delta\mathrm{Ob}_n = 0$。Gerstenhaber 在 $C^\bullet(A, A)$ 上引入预李积 $f \circ g = \sum_i \pm f(\dots, g(\dots), \dots)$ 与括号 $[f, g] = f \circ g - (-1)^{(p-1)(q-1)}g \circ f$（$f \in C^p$，$g \in C^q$），它使 $C^{\bullet+1}(A, A)$ 成为分次李代数，且 $\delta f = (-1)^{p-1}[\mu, f]$；结合性等价于 $\mu_t \circ \mu_t = 0$（$\operatorname{char} k \ne 2$ 时即 $[\mu_t, \mu_t] = 0$）。于是 $\mathrm{Ob}_n$ 是各 $\mu_i \circ \mu_j$ 之和。Gerstenhaber 给出了用 $f \circ \delta g$、$\delta f \circ g$ 与杯积表示 $\delta(f \circ g)$ 的公式；对 $\mathrm{Ob}_n$ 求和时杯积项成对抵消，再代入低阶方程 $\delta\mu_j = \sum \mu_a \circ \mu_b$，$\delta\mathrm{Ob}_n$ 化为形如 $(\mu_a \circ \mu_b) \circ \mu_c - \mu_a \circ (\mu_b \circ \mu_c)$（$a + b + c = n$）的结合子之和，由分次预李恒等式（结合子关于后两个变元分次对称，对 2-上链即反对称）而相消。刚性的证明是对 $n$ 归纳：若形变的最低非零项为 $\mu_n$，则由 (6.4)，$\mu_n$ 是 2-上循环，$\mathit{HH}^2(A) = 0$ 给出 $\mu_n = \delta\psi$。重复定理 6.24 的计算可知，以 $\phi = \mathrm{id} - t^n\psi$ 作等价所得的形变 $\mu_t'$（即 $\phi(\mu_t'(a, b)) = \mu_t(\phi(a), \phi(b))$）的 $t^n$ 项为 $\mu_n - \delta\psi = 0$，最低非零项的次数升高；这些等价的无穷复合在 $t$-进拓扑下收敛，给出到平凡形变的等价。 $\blacksquare$

### 6.2.3 例子：多项式代数、可分代数与 HKR 定理

#### 例 6.26（多项式代数 $k[x]$）

  令 $A = k[x]$，则 $A^e = k[x] \otimes k[x] \cong k[x, y]$（$x \otimes 1 \mapsto x$，$1 \otimes x \mapsto y$），$\mu$ 为 $f(x, y) \mapsto f(x, x)$。$\operatorname{ker}\mu = (x - y)$：对 $y$ 作带余除法 $f(x, y) = (y - x)q(x, y) + f(x, x)$ 即见。又 $x - y$ 是整环 $k[x, y]$ 中的非零元，因而不是零因子，故
  
$$
0 \to A^e \xrightarrow{\ x \otimes 1 - 1 \otimes x\ } A^e \xrightarrow{\ \mu\ } A \to 0
$$

  是长度 $1$ 的自由分解。用它计算：$\mathit{HH}^0(A, M) = \{m \mid xm = mx\}$，$\mathit{HH}^1(A, M) = M/\{xm - mx\}$，$\mathit{HH}^n(A, M) = 0$（$n \ge 2$）。对 $M = A$：$\mathit{HH}^0(A) = \mathit{HH}^1(A) = k[x]$，后者即 $\operatorname{Der}_k(k[x]) = k[x]\,\frac{\mathrm{d}}{\mathrm{d} x}$；同理 $\mathit{HH}_0(A) = \mathit{HH}_1(A) = k[x]$，后者即 Kähler 微分 $k[x]\,\mathrm{d} x$。由 $\mathit{HH}^2(A) = 0$ 与定理 6.25，$k[x]$ 是刚性的。

#### 例 6.27（Weyl 代数作为 $k[x, y]$ 的形变）

  设 $\operatorname{char} k = 0$，$A = k[x, y]$。在 $A[t]$ 上定义
  
$$
f \star g = \sum_{n \ge 0} \frac{t^n}{n!}\,\partial_x^n f \cdot \partial_y^n g
$$

  （对多项式只有有限项）。记 $D_{ij}$ 为在三重张量积上对第 $i$ 个因子作 $\partial_x$、第 $j$ 个因子作 $\partial_y$ 的算子，由 Leibniz 法则，$(f \star g) \star h$ 与 $f \star (g \star h)$ 都等于对 $f \otimes g \otimes h$ 作用 $\exp\bigl(t(D_{12} + D_{13} + D_{23})\bigr)$ 后相乘（各 $D_{ij}$ 两两交换），故 $\star$ 结合。其一阶项 $\mu_1(f, g) = \partial_xf\,\partial_yg$ 因而是 2-上循环。它不是上边缘：$A$ 交换时一切 $\delta\phi(a, b) = a\phi(b) - \phi(ab) + \phi(a)b$ 关于 $a, b$ 对称，而 $\mu_1(x, y) = 1 \ne 0 = \mu_1(y, x)$。在 $t = 1$ 处 $x \star y - y \star x = 1$，得到 Weyl 代数。

> [!NOTE] 定义 6.28（可分代数）
> 若 $A$ 作为左 $A^e$-模投射，称 $A$ 为**可分代数**（separable algebra）。

> [!IMPORTANT] 命题 6.29（可分性的刻画与上同调消失）
> 下列条件等价：(i) $A$ 可分；(ii) $\mu\colon A^e \to A$ 作为 $A^e$-模同态可裂；(iii) 存在**可分幂等元**（separability idempotent）$e \in A \otimes A$，满足 $\mu(e) = 1$ 且 $ae = ea$（双模作用 $a(x \otimes y)b = ax \otimes yb$）对一切 $a \in A$ 成立。此时对一切双模 $M$ 与 $n \ge 1$，$\mathit{HH}^n(A, M) = 0$ 且 $\mathit{HH}_n(A, M) = 0$。

**证明.** (i)$\Rightarrow$(ii)：到投射模的满射可裂。(ii)$\Rightarrow$(iii)：若 $\sigma$ 是双模截面，令 $e = \sigma(1)$，则 $ae = \sigma(a) = ea$，$\mu(e) = 1$。(iii)$\Rightarrow$(i)：$\sigma(a) = ae$ 满足 $\sigma(abc) = ab(ce) = ab(ec) = a\sigma(b)c$，是双模截面，故 $A$ 是自由模 $A^e$ 的直和项。$A$ 投射时 $\operatorname{Ext}^n_{A^e}(A, -)$ 与 $\operatorname{Tor}_n^{A^e}(A, -)$ 在 $n \ge 1$ 时为零。 $\blacksquare$

例如：$M_n(k)$ 以 $e = \sum_i E_{i1} \otimes E_{1i}$ 为可分幂等元（$E_{pq}e = E_{p1} \otimes E_{1q} = eE_{pq}$，$\mu(e) = \sum_i E_{ii} = 1$），因此 $M_n(k)$ 到任意双模的导子都是内导子，乘法刚性，平方零扩张都可裂。$\operatorname{char} k$ 不整除 $|G|$ 时，$k[G]$ 以 $e = |G|^{-1}\sum_{g} g \otimes g^{-1}$ 为可分幂等元，这是 Maschke 定理的同调形式。有限可分域扩张 $L/K$ 也是可分 $K$-代数：$L \otimes_K L$ 是有限个域的直积，$\mu$ 是向其中一个直因子的投影。反之 $k[x]$ 与 $k[x]/(x^2)$ 都不可分（例 6.26 与习题 6.2）。

> [!IMPORTANT] 定理 6.30（Hochschild–Kostant–Rosenberg）
> 设 $k$ 为域，$A = k[x_1, \dots, x_n]$（更一般地，$A$ 为 $k$ 上有限生成光滑交换代数）。则反对称化映射 $a_0\,\mathrm{d} a_1 \wedge \cdots \wedge \mathrm{d} a_m \mapsto \sum_{\sigma \in S_m} \operatorname{sgn}(\sigma)\, a_0 \otimes a_{\sigma(1)} \otimes \cdots \otimes a_{\sigma(m)}$ 诱导同构 $\Omega^m_{A/k} \cong \mathit{HH}_m(A)$，并有 $\mathit{HH}^m(A) \cong \bigwedge^m_A \operatorname{Der}_k(A)$（$m$ 重多向量场）。对 $A = k[x_1, \dots, x_n]$，$\mathit{HH}^m(A)$ 是秩为 $\binom{n}{m}$ 的自由 $A$-模，基为 $\partial_{i_1} \wedge \cdots \wedge \partial_{i_m}$（$i_1 < \cdots < i_m$）。

**证明要点.** 多项式情形：$A^e \cong k[x_1, \dots, x_n, y_1, \dots, y_n]$，$\operatorname{ker}\mu$ 由正则序列 $x_1 - y_1, \dots, x_n - y_n$ 生成，故其 Koszul 复形 $A^e \otimes \bigwedge^\bullet k^n$ 是 $A$ 的自由 $A^e$-分解（例 6.26 是 $n = 1$ 的情形）。由于 $x_i - y_i$ 在 $A$ 上作用为 $x_i - x_i = 0$，$\operatorname{Hom}_{A^e}(A^e \otimes \bigwedge^m k^n, A) \cong A \otimes \bigwedge^m (k^n)^*$ 上的微分全为零，得 $\mathit{HH}^m(A)$ 为秩 $\binom{n}{m}$ 的自由模；同调情形同理得 $A \otimes \bigwedge^m k^n \cong \Omega^m_{A/k}$。与反对称化映射的比较及光滑情形证明从略。 $\blacksquare$

### 6.2.4 循环同调、Connes $B$-算子与 SBI 长正合列

定理 6.30 把光滑交换代数的 Hochschild 同调识别为微分形式 $\Omega^m_{A/k}$。要在非交换代数上进一步模拟 de Rham 外微分 $\mathrm{d} \colon \Omega^m \to \Omega^{m+1}$ 与 de Rham 上同调，需要引入 Connes 的循环同调。

设 $A$ 为含幺 $k$-代数，记约化 Hochschild 链复形 $\overline{C}_n(A) \coloneqq A \otimes \overline{A}^{\otimes n}$（$\overline{A} \coloneqq A/(k\cdot 1)$），微分仍为命题 6.20 的 $b$（它与 $C_\bullet(A, A)$ 拟同构，从而计算 $\mathit{HH}_n(A)$）。在 $C_n(A) = A^{\otimes(n+1)}$ 上定义带符号**循环置换算子** $t_n(a_0 \otimes \cdots \otimes a_n) \coloneqq (-1)^n a_n \otimes a_0 \otimes \cdots \otimes a_{n-1}$、范数算子 $N_n \coloneqq \sum_{i=0}^{n} t_n^i$ 与退化算子 $s(a_0 \otimes \cdots \otimes a_n) \coloneqq 1 \otimes a_0 \otimes \cdots \otimes a_n$。

> [!NOTE] 定义 6.31（Connes $B$-算子与循环同调）
> 定义 **Connes $B$-算子**（Connes's $B$-operator）$B \coloneqq (1 - t_{n+1})s N_n \colon C_n(A) \to C_{n+1}(A)$；它在约化复形 $\overline{C}_\bullet(A)$ 上简化为
>
> $$
> \begin{aligned}
>       &B(a_0 \otimes a_1 \otimes \cdots \otimes a_n) \\
>       &\quad = \sum_{i=0}^{n} (-1)^{ni}\, 1 \otimes a_i \otimes \cdots \otimes a_n \otimes a_0 \otimes \cdots \otimes a_{i-1}.
>     \end{aligned}
> $$
>
>   直接验证得 $b^2 = 0$、$B^2 = 0$ 且 $bB + Bb = 0$。构造第一象限 **$(b, B)$-双复形** $\mathcal{B}(A)$：对 $q \ge p \ge 0$ 令 $\mathcal{B}_{p,q}(A) \coloneqq \overline{C}_{q-p}(A)$（其余为零），竖直微分为 $b \colon \mathcal{B}_{p,q} \to \mathcal{B}_{p,q-1}$，水平微分为 $B \colon \mathcal{B}_{p,q} \to \mathcal{B}_{p-1,q}$。定义 $A$ 的**循环同调**（cyclic homology）为该双复形全复形的同调：
>
> $$
> HC_n(A) \coloneqq H_n\bigl(\mathrm{Tot}\,\mathcal{B}(A)\bigr) \qquad (n \ge 0).
> $$

当 $\operatorname{char} k = 0$ 时，$HC_n(A)$ 也可更简明地用 **Connes 商复形** $C^\lambda_n(A) \coloneqq C_n(A)/(1 - t_n)C_n(A)$（$b$ 下降至此商复形）的同调计算：$HC_n(A) \cong H_n(C^\lambda_\bullet(A), b)$。由定义立得 $HC_0(A) = \mathit{HH}_0(A) = A/[A, A]$；对基域 $k$，$\overline{C}_0(k) = k$ 且 $\overline{C}_{>0}(k) = 0$，故 $HC_{2m}(k) \cong k$、$HC_{2m+1}(k) = 0$。

> [!IMPORTANT] 定理 6.32（Connes SBI 长正合列）
> 对任意含幺 $k$-代数 $A$，存在自然长正合列（**SBI 长正合列**）
>
> $$
> \begin{gathered}
> \cdots \to \mathit{HH}_n(A) \xrightarrow{\,I\,} HC_n(A) \xrightarrow{\,S\,} HC_{n-2}(A) \\
>     \xrightarrow{\,B\,} \mathit{HH}_{n-1}(A) \xrightarrow{\,I\,} HC_{n-1}(A) \to \cdots,
> \end{gathered}
> $$
>
>   其中 $I$ 由 $p = 0$ 列嵌入诱导，$S$ 为次数 $-2$ 的周期性算子，连接同态 $B$ 由 Connes $B$-算子诱导。

**证明.** 在双复形 $\mathcal{B}(A)$ 中，第 $0$ 列 $\mathcal{B}_{0,\bullet}(A) = \overline{C}_\bullet(A)$ 是子双复形；商去第 $0$ 列后，剩余各列 $p \ge 1$ 与 $\mathcal{B}(A)$ 本身同构，但总次数 $p + q$ 向上平移了 $2$（第 $p$ 列变为第 $p - 1$ 列，第 $q$ 行变为第 $q - 1$ 行）。按同调分次平移约定 $C[2]_n \coloneqq C_{n-2}$（与第 16.1 节一致），全复形有短正合列
  
$$
0 \to \overline{C}_\bullet(A) \xrightarrow{\,I\,} \mathrm{Tot}\,\mathcal{B}(A) \xrightarrow{\,S\,} \mathrm{Tot}\,\mathcal{B}(A)[2] \to 0.
$$

  取其同调长正合列即得 SBI 正合列；由蛇引理，连接同态恰由水平微分 $B \colon \mathcal{B}_{1,q} \to \mathcal{B}_{0,q}$ 诱导。 $\blacksquare$

在 $\operatorname{char} k = 0$ 且 $A$ 为光滑交换 $k$-代数时，定理 6.30 将 $\mathit{HH}_n(A)$ 识别为 $\Omega^n_{A/k}$，而 Connes $B$-算子恰好对应外微分 $\mathrm{d} \colon \Omega^n_{A/k} \to \Omega^{n+1}_{A/k}$（例如 $B(a_0) = 1 \otimes a_0 \leftrightarrow \mathrm{d} a_0$）。由 $(b, B)$-双复形可得 Loday–Quillen 分解

$$
\begin{aligned}
    HC_n(A) &\cong \Omega^n_{A/k}/\mathrm{d}\Omega^{n-1}_{A/k} \\
    &\quad \oplus H^{n-2}_{\mathrm{dR}}(A) \oplus H^{n-4}_{\mathrm{dR}}(A) \oplus \cdots,
  \end{aligned}
$$

沿周期性算子 $S$ 取逆极限所得的周期循环同调 $HP_\bullet(A)$ 恰复原 $A$ 的代数 de Rham 上同调（按奇偶次折叠）。由此，循环同调成为非交换几何中的 de Rham 理论，并与代数 $K$-理论之间通过 Dennis 迹与 Chern 特征相连。

## 6.3 谱序列工具箱

### 6.3.1 滤过复形的谱序列与收敛

> [!NOTE] 定义 6.33（谱序列）
> （上同调型）**谱序列**（spectral sequence）是一族双分次对象 $E_r^{p,q}$（$r \ge r_0$）连同微分 $d_r\colon E_r^{p,q} \to E_r^{p+r,\, q-r+1}$，$d_r^2 = 0$，以及同构 $E_{r+1}^{p,q} \cong \operatorname{ker} d_r / \operatorname{im} d_r$（在 $(p, q)$ 处）。称第 $r$ 个双分次对象为第 $r$ **页**（page）。若 $E_r^{p,q} = 0$ 对 $p < 0$ 或 $q < 0$ 成立，称其为**第一象限**（first-quadrant）谱序列。

设 $C^\bullet$ 为阿贝尔群（或任意阿贝尔范畴中）的上链复形，带递减滤过 $\cdots \supseteq F^pC^\bullet \supseteq F^{p+1}C^\bullet \supseteq \cdots$，$d(F^pC^n) \subseteq F^pC^{n+1}$。它诱导 $H^n(C)$ 上的滤过 $F^pH^n(C) = \operatorname{im}\bigl(H^n(F^pC) \to H^n(C)\bigr)$。称滤过**有界**（bounded），若对每个 $n$ 存在 $a \le b$ 使 $F^aC^n = C^n$、$F^bC^n = 0$。令

$$
\begin{aligned}
    Z_r^{p,q} &= \{x \in F^pC^{p+q} \mid dx \in F^{p+r}C^{p+q+1}\}, \\
    E_r^{p,q} &= Z_r^{p,q} \big/ \bigl(Z_{r-1}^{p+1,\,q-1} + dZ_{r-1}^{p-r+1,\,q+r-2}\bigr),
  \end{aligned}
$$

其中约定 $Z_{-1}^{p,q} = F^pC^{p+q}$。

> [!IMPORTANT] 定理 6.34（滤过复形的谱序列）
> 上述 $E_r^{p,q}$ 连同由 $d$ 诱导的 $d_r$ 构成谱序列，且：
>
> 1. $E_0^{p,q} = \operatorname{gr}^pC^{p+q} = F^pC^{p+q}/F^{p+1}C^{p+q}$，$d_0$ 为诱导微分；$E_1^{p,q} = H^{p+q}(\operatorname{gr}^pC)$，$d_1$ 是短正合列 $0 \to \operatorname{gr}^{p+1}C \to F^pC/F^{p+2}C \to \operatorname{gr}^pC \to 0$ 的连接同态。
> 2. 若滤过有界，则对固定的 $(p, q)$，$E_r^{p,q}$ 在 $r$ 充分大时不再改变，记为 $E_\infty^{p,q}$，且 $E_\infty^{p,q} \cong F^pH^{p+q}(C)/F^{p+1}H^{p+q}(C)$。记作 $E_1^{p,q} \Rightarrow H^{p+q}(C)$，称谱序列**收敛**（converges）到 $H^\bullet(C)$。

**证明要点.** $d$ 把 $Z_r^{p,q}$ 映入 $Z_r^{p+r,\,q-r+1}$，并把分母映入目标的分母，故 $d_r$ 有定义且 $d_r^2 = 0$。(1) 由定义直接展开（$r = 0, 1$ 时分母分别是 $F^{p+1}C$ 与 $F^{p+1}C + dF^pC$）。$H(E_r) \cong E_{r+1}$ 的证明是把 $\operatorname{ker} d_r$ 与 $\operatorname{im} d_r$ 写成 $(Z_{r+1}^{p,q} + Z_{r-1}^{p+1,q-1})/(\cdots)$ 与 $(dZ_r^{p-r,\,q+r-1} + Z_{r-1}^{p+1,q-1})/(\cdots)$，再反复用模同构定理。(2) 当 $r$ 大于滤过长度时，$Z_r^{p,q} = F^pC \cap \operatorname{ker} d$，分母为 $(F^{p+1}C \cap \operatorname{ker} d) + (F^pC \cap \operatorname{im} d)$，其商正是 $F^pH/F^{p+1}H$。 $\blacksquare$

最常用的来源是**双复形**（double complex）：$K^{p,q}$ 带 $d_h\colon K^{p,q} \to K^{p+1,q}$、$d_v\colon K^{p,q} \to K^{p,q+1}$，$d_h^2 = d_v^2 = 0$，$d_hd_v + d_vd_h = 0$。全复形 $\mathrm{Tot}^n = \bigoplus_{p+q=n}K^{p,q}$，$d = d_h + d_v$。按列滤过 $F^p\mathrm{Tot}^n = \bigoplus_{i \ge p}K^{i,\,n-i}$ 得 $E_1^{p,q} = H_v^q(K^{p,\bullet})$、$E_2^{p,q} = H_h^pH_v^q(K)$；按行滤过得另一个谱序列，其 $E_2$ 页为先取水平上同调再取竖直上同调。$K$ 位于第一象限时两种滤过都有界，两个谱序列都收敛到 $H^\bullet(\mathrm{Tot})$。

#### 例 6.35（$\operatorname{Ext}$ 的平衡性）

  设 $P_\bullet \to M$ 为投射分解，$N \to I^\bullet$ 为内射分解，$K^{p,q} = \operatorname{Hom}(P_p, I^q)$（竖直微分适当加符号）。按列滤过：$\operatorname{Hom}(P_p, -)$ 正合，故 $E_1^{p,q}$ 只在 $q = 0$ 处非零，等于 $\operatorname{Hom}(P_p, N)$，于是 $E_2 = E_\infty$ 集中在一行，$H^n(\mathrm{Tot}) \cong H^n(\operatorname{Hom}(P_\bullet, N))$。按行滤过：$\operatorname{Hom}(-, I^q)$ 正合，同理 $H^n(\mathrm{Tot}) \cong H^n(\operatorname{Hom}(M, I^\bullet))$。因此用投射分解第一变元与用内射分解第二变元算出的 $\operatorname{Ext}^n(M, N)$ 一致（第 5.3 节）。原则是：$E_2$ 页集中在一行或一列时，谱序列直接给出全复形的上同调。

### 6.3.2 边缘映射与五项正合列

> [!IMPORTANT] 命题 6.36（边缘映射与五项正合列）
> 设 $E_2^{p,q} \Rightarrow H^{p+q}$ 为收敛的第一象限谱序列。则：
>
> 1. 有**边缘映射**（edge map）$E_2^{p,0} \twoheadrightarrow E_\infty^{p,0} \hookrightarrow H^p$ 与 $H^q \twoheadrightarrow E_\infty^{0,q} \hookrightarrow E_2^{0,q}$；
> 2. 有**五项正合列**（five-term exact sequence）$0 \to E_2^{1,0} \to H^1 \to E_2^{0,1} \xrightarrow{d_2} E_2^{2,0} \to H^2$；
> 3. 若 $n \ge 2$ 且 $E_2^{p,q} = 0$ 对 $1 \le q \le n - 1$ 成立，则 $E_2^{m,0} \cong H^m$（$m < n$），且 $0 \to E_2^{n,0} \to H^n \to E_2^{0,n}$ 正合。

**证明.** (1) 从 $E_r^{p,0}$ 出发的 $d_r$ 落在 $q = 1 - r < 0$ 处，为零，故 $E_{r+1}^{p,0}$ 是 $E_r^{p,0}$ 的商；进入 $E_r^{0,q}$ 的 $d_r$ 来自 $p = -r < 0$ 处，为零，故 $E_{r+1}^{0,q} \subseteq E_r^{0,q}$。在 $H^p$ 的滤过中 $F^{p+1}H^p$ 的各层 $E_\infty^{p+i,\,-i}$（$i \ge 1$）为零，故 $E_\infty^{p,0} = F^pH^p \subseteq H^p$；而 $H^q/F^1H^q = E_\infty^{0,q}$。

  (2) $H^1$ 的滤过只有两层，给出 $0 \to E_\infty^{1,0} \to H^1 \to E_\infty^{0,1} \to 0$。进入 $E^{1,0}$ 的微分都来自 $p < 0$ 处，故 $E_\infty^{1,0} = E_2^{1,0}$。从 $E^{0,1}$ 出发的 $d_r$（$r \ge 3$）落在 $q < 0$ 处，故 $E_\infty^{0,1} = \operatorname{ker}(d_2\colon E_2^{0,1} \to E_2^{2,0})$；进入 $E^{2,0}$ 的 $d_r$（$r \ge 3$）来自 $p < 0$ 处，故 $E_\infty^{2,0} = \operatorname{coker} d_2$，并由 (1) 嵌入 $H^2$。拼接即得五项正合列：$E_2^{0,1}$ 处的正合性来自 $\operatorname{im}(H^1 \to E_2^{0,1}) = E_\infty^{0,1} = \operatorname{ker} d_2$，$E_2^{2,0}$ 处来自 $\operatorname{ker}(E_2^{2,0} \to H^2) = \operatorname{im} d_2$。

  (3) 进入 $E^{m,0}$（$m \le n$）的 $d_r$ 来自第 $r - 1$ 行：$r \le n$ 时该行为零，$r > m$ 时来自 $p < 0$ 处，故 $E_\infty^{m,0} = E_2^{m,0}$。总次数 $m < n$ 时除 $E^{m,0}$ 外各项都在零行中，得 $E_2^{m,0} \cong H^m$；总次数 $n$ 时滤过的中间各层为零，底层为 $E_2^{n,0}$，顶层 $E_\infty^{0,n} \subseteq E_2^{0,n}$，即得所述正合列。 $\blacksquare$

### 6.3.3 Lyndon–Hochschild–Serre 谱序列

> [!IMPORTANT] 定理 6.37（Lyndon–Hochschild–Serre 谱序列）
> 设 $N$ 为 $G$ 的正规子群，$M$ 为 $G$-模，$G/N$ 按第 6.1 节所述的共轭作用作用于 $H^q(N, M)$。则存在收敛的第一象限谱序列
>
> $$
> E_2^{p,q} = H^p\bigl(G/N, H^q(N, M)\bigr) \Rightarrow H^{p+q}(G, M),
> $$
>
>   其边缘映射 $E_2^{p,0} = H^p(G/N, M^N) \to H^p(G, M)$ 为膨胀，$H^q(G, M) \to E_2^{0,q} = H^q(N, M)^{G/N}$ 为限制。

**证明要点.** 这是 Grothendieck 复合函子谱序列的特例：若 $\Phi\colon \mathcal{A} \to \mathcal{B}$、$\Psi\colon \mathcal{B} \to \mathcal{C}$ 为阿贝尔范畴间的左正合函子，$\mathcal{A}, \mathcal{B}$ 有足够内射对象，且 $\Phi$ 把内射对象映为 $\Psi$-零调对象，则有收敛谱序列 $R^p\Psi(R^q\Phi(X)) \Rightarrow R^{p+q}(\Psi\Phi)(X)$；它来自对复形 $\Phi(I^\bullet)$ 取 Cartan–Eilenberg 内射分解所得双复形的两种滤过（例 6.35 是同一思想的最简情形）。取 $\Phi = (-)^N\colon {\mathbf{Mod}}_{{\mathbb{Z}}[G]} \to {\mathbf{Mod}}_{{\mathbb{Z}}[G/N]}$，$\Psi = (-)^{G/N}$，则 $\Psi\Phi = (-)^G$。内射 ${\mathbb{Z}}[G]$-模限制为内射 ${\mathbb{Z}}[N]$-模（限制函子有正合左伴随 ${\mathbb{Z}}[G] \otimes_{{\mathbb{Z}}[N]} -$），故 $R^q\Phi(M) = H^q(N, M)$，其 $G/N$-作用与共轭作用一致（验证从略）。若 $I$ 为内射 $G$-模，则对 $G/N$-模 $X$ 有 $\operatorname{Hom}_{G/N}(X, I^N) = \operatorname{Hom}_G(X, I)$ 关于 $X$ 正合，故 $I^N$ 是内射 $G/N$-模。边缘映射的识别从略。 $\blacksquare$

> [!IMPORTANT] 推论 6.38（五项正合列与膨胀–限制）
> 在定理 6.37 的记号下有正合列
>
> $$
> \begin{aligned}
>       0 &\to H^1(G/N, M^N) \xrightarrow{\operatorname{Inf}} H^1(G, M) \xrightarrow{\operatorname{Res}} H^1(N, M)^{G/N} \\
>       &\xrightarrow{\operatorname{tg}} H^2(G/N, M^N) \xrightarrow{\operatorname{Inf}} H^2(G, M),
>     \end{aligned}
> $$
>
>   其中 $\operatorname{tg} = d_2$ 称为**超渡**（transgression）。若 $H^j(N, M) = 0$（$1 \le j \le n - 1$），则 $0 \to H^n(G/N, M^N) \to H^n(G, M) \to H^n(N, M)^{G/N}$ 正合。

**证明.** 对定理 6.37 的谱序列应用命题 6.36 (2) 与 (3)。后者也完成了定理 6.12 (2) 的证明。 $\blacksquare$

把 $G$ 视为离散群时，分类空间 $BG$ 是 $K(G,1)$（卷五·第 14 章）。此时 $H^n(G,{\mathbb{Z}})\cong H^n(BG;{\mathbb{Z}})$。纤维化 $BN \to BG \to B(G/N)$ 的 Serre 谱序列（卷五·第 11 章）给出 LHS 谱序列，其中要保留商群对纤维上同调的作用。

### 6.3.4 算例：${\mathbb{Z}}/p^2$ 与 ${\mathbb{Z}}/p \times {\mathbb{Z}}/p$

> [!IMPORTANT] 命题 6.39
> 设 $p$ 为素数，${\mathbb{F}}_p$ 为平凡模。则对一切 $j \ge 0$，$H^j({\mathbb{Z}}/p^2, {\mathbb{F}}_p) \cong {\mathbb{F}}_p$，$H^j({\mathbb{Z}}/p \times {\mathbb{Z}}/p, {\mathbb{F}}_p) \cong {\mathbb{F}}_p^{\,j+1}$。

**证明.** 第一式即例 6.9 (b)（$p \mid p^2$）。对第二式，设 $C = \langle\sigma\rangle$、$C' = \langle\sigma'\rangle$ 为 $p$ 阶循环群，$Q_\bullet, Q'_\bullet$ 为命题 6.8 的周期分解。全复形 $T = Q \otimes_{\mathbb{Z}} Q'$ 由自由 ${\mathbb{Z}}[C] \otimes {\mathbb{Z}}[C'] = {\mathbb{Z}}[C \times C']$-模组成；$Q, Q'$ 是自由交换群的复形且同调都只有零次的 ${\mathbb{Z}}$，由 ${\mathbb{Z}}$ 上的 Künneth 公式，$T$ 的同调也只有零次的 ${\mathbb{Z}}$，故 $T$ 是 ${\mathbb{Z}}$ 的自由 ${\mathbb{Z}}[C \times C']$-分解，$T_j$ 是 $j + 1$ 个 ${\mathbb{Z}}[C \times C']$ 的直和。$\operatorname{Hom}_{C \times C'}(T_j, {\mathbb{F}}_p) \cong {\mathbb{F}}_p^{\,j+1}$，其微分由乘以 $\sigma - 1$、$\operatorname{N}$、$\sigma' - 1$、$\operatorname{N}'$ 诱导，在 ${\mathbb{F}}_p$ 上依次作用为 $0, p, 0, p$，全为零。 $\blacksquare$

#### 例 6.40（相同的 $E_2$ 页，不同的微分）

  取 $G_1 = {\mathbb{Z}}/p \times {\mathbb{Z}}/p \supseteq N_1 = {\mathbb{Z}}/p \times 0$，$G_2 = {\mathbb{Z}}/p^2 \supseteq N_2 = p{\mathbb{Z}}/p^2$。两种情形下 $N \cong G/N \cong {\mathbb{Z}}/p$，且 $G$ 交换、系数平凡，故 $G/N$ 在 $H^b(N, {\mathbb{F}}_p)$ 上作用平凡。为避免与素数 $p$ 混淆，记双次数为 $(a, b)$：
  
$$
E_2^{a,b} = H^a\bigl({\mathbb{Z}}/p, H^b({\mathbb{Z}}/p, {\mathbb{F}}_p)\bigr) \cong {\mathbb{F}}_p \qquad (a, b \ge 0),
$$

  两个 $E_2$ 页完全相同。对 $G_1$，总次数 $j$ 的 $E_2$ 项维数之和为 $j + 1 = \dim H^j(G_1, {\mathbb{F}}_p)$，而 $E_\infty^{a,b}$ 是 $E_2^{a,b}$ 的子商，故 $E_\infty = E_2$，一切微分为零。对 $G_2$，$\dim H^j(G_2, {\mathbb{F}}_p) = 1 < j + 1$（$j \ge 1$），必有非零微分。五项正合列给出最低的一个：$H^1(G_2, {\mathbb{F}}_p) = \operatorname{Hom}({\mathbb{Z}}/p^2, {\mathbb{F}}_p) \cong {\mathbb{F}}_p$，单射 $\operatorname{Inf}\colon H^1(G_2/N_2, {\mathbb{F}}_p) \to H^1(G_2, {\mathbb{F}}_p)$ 在一维空间之间，因而是同构；于是 $\operatorname{Res} = 0$（任一同态 ${\mathbb{Z}}/p^2 \to {\mathbb{F}}_p$ 在 $p{\mathbb{Z}}/p^2$ 上为零），$\operatorname{tg} = d_2\colon E_2^{0,1} \to E_2^{2,0}$ 是同构，$\operatorname{Inf}\colon H^2(G_2/N_2, {\mathbb{F}}_p) \to H^2(G_2, {\mathbb{F}}_p)$ 为零。直观上，$E_2^{2,0}$ 的生成元是扩张 $0 \to N_2 \to {\mathbb{Z}}/p^2 \to {\mathbb{Z}}/p \to 0$ 的类（例 6.9 (d)），把它拉回到 $G_2$ 上后，对角映射 $g \mapsto (g, g)$ 给出拉回扩张的截面，故膨胀后变为零。取 $p = 2$ 得 $H^j({\mathbb{Z}}/2 \times {\mathbb{Z}}/2, {\mathbb{F}}_2)$ 的维数 $1, 2, 3, \dots$，与第 6.4 节的计算一致。

> [!WARNING] $E_\infty$ 只给出分次对象：扩张问题
> 谱序列收敛只说明 $H^n$ 有一个滤过，其分次块是 $E_\infty^{p,n-p}$；由分次块复原 $H^n$ 本身还需解扩张问题。以整系数为例：对 $G = {\mathbb{Z}}/4$ 与 $G = {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$，取 $N \cong {\mathbb{Z}}/2$，由例 6.9 (a)，$H^q({\mathbb{Z}}/2, {\mathbb{Z}}) = {\mathbb{Z}}, 0, {\mathbb{Z}}/2, 0, \dots$，两者在总次数 $2$ 处都有 $E_2^{2,0} = {\mathbb{Z}}/2$、$E_2^{1,1} = 0$、$E_2^{0,2} = {\mathbb{Z}}/2$，且相关微分的源或靶 $E_2^{0,1}, E_2^{2,1}, E_2^{3,0}$ 都为零，故 $E_\infty$ 相同，都给出 $0 \to {\mathbb{Z}}/2 \to H^2(G, {\mathbb{Z}}) \to {\mathbb{Z}}/2 \to 0$。但由 $0 \to {\mathbb{Z}} \to {\mathbb{Q}} \to {\mathbb{Q}}/{\mathbb{Z}} \to 0$ 及 $H^n(G, {\mathbb{Q}}) = 0$（定理 6.11）得 $H^2(G, {\mathbb{Z}}) \cong H^1(G, {\mathbb{Q}}/{\mathbb{Z}}) = \operatorname{Hom}(G, {\mathbb{Q}}/{\mathbb{Z}})$，它对 ${\mathbb{Z}}/4$ 是 ${\mathbb{Z}}/4$，对 ${\mathbb{Z}}/2 \times {\mathbb{Z}}/2$ 是 $({\mathbb{Z}}/2)^2$。系数为域时只需维数，扩张问题不出现，这正是例 6.40 用 ${\mathbb{F}}_p$ 系数的原因。

## 6.4 符号与形式化镜像

### 6.4.1 Python：在 ${\mathbb{F}}_p$ 上解上链方程

——

#### 数值与代码镜像：Python / NumPy：小群的 $H^1, H^2$ 与扩张的逐类识别

命题 6.3 把 $H^n(G, M)$ 化为有限维线性代数：当 $G$ 有限、$M = {\mathbb{F}}_p$ 时，$C^n(G, M) = {\mathbb{F}}_p^{|G|^n}$，$d^n$ 是一个 $|G|^{n+1} \times |G|^n$ 矩阵，$\dim H^n = \dim C^n - \operatorname{rank} d^n - \operatorname{rank} d^{n-1}$。脚本以乘法表表示群（$0$ 号元为单位元），以特征标 $\chi\colon G \to \{\pm 1\}$ 表示一维模 $g \cdot m = \chi(g)m$，按 (6.1) 组装 $d^0, d^1, d^2$，用模 $p$ 的 Gauss 消元求秩；再把 $\operatorname{ker} d^2$ 的向量逐个加入 $\operatorname{im} d^1$ 的张成组，挑出 $H^2$ 的一组上循环代表。对 $G = {\mathbb{Z}}/2 \times {\mathbb{Z}}/2$，脚本取遍 $H^2$ 的 $8$ 个类，用定理 6.7 第三步的乘法造出 $8$ 阶群 $E_c$，按满足 $x^2 = e$ 的元素个数判定其型（$({\mathbb{Z}}/2)^3$、${\mathbb{Z}}/4 \times {\mathbb{Z}}/2$、$D_4$、$Q_8$ 中依次有 $8, 4, 6, 2$ 个）。

```python
import itertools
from collections import Counter
import numpy as np
def rref(A, p):  # 模 p 的约化行阶梯形与主元列
    A = A.copy() % p; piv = []; r = 0
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0: continue
        i = r + nz[0]; A[[r, i]] = A[[i, r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        o = [k for k in np.nonzero(A[:, c])[0] if k != r]
        A[o] = (A[o] - np.outer(A[o, c], A[r])) % p
        piv.append(c); r += 1
        if r == A.shape[0]: break
    return A[:r], piv
rank = lambda A, p: len(rref(A, p)[1])
def kernel(A, p):  # 零空间的一组基
    R, piv = rref(A, p); out = []
    for f in [c for c in range(A.shape[1]) if c not in piv]:
        v = np.zeros(A.shape[1], dtype=np.int64); v[f] = 1
        for i, c in enumerate(piv): v[c] = -R[i, f] % p
        out.append(v)
    return out
def cobd(mul, chi, n, p):  # 非齐次上链微分 C(n) -> C(n+1)，系数为一维模 Fp，g 作用为乘 chi(g)
    N = len(mul); idx = lambda t: sum(x * N**(len(t) - 1 - i) for i, x in enumerate(t))
    D = np.zeros((N**(n + 1), N**n), dtype=np.int64)
    for g in itertools.product(range(N), repeat=n + 1):
        r = idx(g); D[r, idx(g[1:])] += chi[g[0]]; D[r, idx(g[:n])] += (-1)**(n + 1)
        for j in range(n):
            D[r, idx(g[:j] + (mul[g[j]][g[j + 1]],) + g[j + 2:])] += (-1)**(j + 1)
    return D % p
def cohomology(mul, chi, p):  # dim H1, dim H2 以及 H2 的一组上循环代表
    D0, D1, D2 = (cobd(mul, chi, n, p) for n in range(3))
    h1 = D1.shape[1] - rank(D1, p) - rank(D0, p)
    h2 = D2.shape[1] - rank(D2, p) - rank(D1, p)
    span, reps = D1.T.copy(), []
    for z in kernel(D2, p):
        if len(reps) < h2 and rank(np.vstack([span, z]), p) > rank(span, p):
            span = np.vstack([span, z]); reps.append(z)
    return h1, h2, reps
def ext_type(mul, c):  # 由 F2 值 2-上循环 c 造 8 阶扩张群，按满足 xx = e 的元素个数判型
    N = len(mul); E = [(a, g) for a in (0, 1) for g in range(N)]
    m = lambda x, y: ((x[0] + y[0] + c[x[1] * N + y[1]]) % 2, mul[x[1]][y[1]])
    e = next(x for x in E if m(x, x) == x)
    return {8: "C2^3", 4: "C4xC2", 6: "D4", 2: "Q8"}[sum(m(x, x) == e for x in E)]
Z4 = [[(i + j) % 4 for j in range(4)] for i in range(4)]
V4 = [[i ^ j for j in range(4)] for i in range(4)]  # 元素 2a+b 对应 (a,b)
P = list(itertools.permutations(range(3)))
S3 = [[P.index(tuple(s[t[i]] for i in range(3))) for t in P] for s in P]
sgn = [(-1)**sum(s[i] > s[j] for i in range(3) for j in range(i + 1, 3)) for s in P]
for name, mul, chi, p in [("Z/4, F2", Z4, [1]*4, 2), ("V4, F2", V4, [1]*4, 2),
                          ("S3, F2", S3, [1]*6, 2), ("S3, F3", S3, [1]*6, 3),
                          ("S3, F3(sgn)", S3, sgn, 3)]:
    h1, h2, _ = cohomology(mul, chi, p)
    print(f"{name:12s}: dim H1 = {h1}, dim H2 = {h2}")
carry = np.array([int(i + j >= 4) for i in range(4) for j in range(4)])
D1 = cobd(Z4, [1]*4, 1, 2)
print("Z/4 carry cocycle is a coboundary:", rank(np.vstack([D1.T, carry]), 2) == rank(D1.T, 2))
_, _, reps = cohomology(V4, [1]*4, 2)
cls = [sum(a * r for a, r in zip(co, reps)) % 2 for co in itertools.product((0, 1), repeat=3)]
cls = [(c - c[0]) % 2 for c in cls]  # 减去常值上边缘，化为正规化上循环
types = [ext_type(V4, c) for c in cls]
print("V4 extensions by F2:", dict(Counter(types)))
print("normalized Q8 cocycle:", cls[types.index("Q8")].reshape(4, 4).tolist())
```

  **运行结果**。前五行输出依次为 $(\dim H^1, \dim H^2) = (1, 1)$（${\mathbb{Z}}/4$，${\mathbb{F}}_2$）、$(2, 3)$（${\mathbb{Z}}/2 \times {\mathbb{Z}}/2$，${\mathbb{F}}_2$）、$(1, 1)$（$S_3$，${\mathbb{F}}_2$）、$(0, 0)$（$S_3$，平凡模 ${\mathbb{F}}_3$）、$(1, 1)$（$S_3$，符号模 ${\mathbb{F}}_3$）。前两行与例 6.9 (b)、命题 6.39 一致；平凡系数时 $H^1 = \operatorname{Hom}(G, {\mathbb{F}}_p)$，故 $S_3$ 对 ${\mathbb{F}}_2$ 给出 $1$（符号同态）、对 ${\mathbb{F}}_3$ 给出 $0$。$H^2(S_3, {\mathbb{F}}_3) = 0$ 与习题 6.5 的谱序列论证相符；而符号模给出 $H^2(S_3, {\mathbb{F}}_3^{\operatorname{sgn}}) \cong {\mathbb{F}}_3$，其非零类由 $18$ 阶二面体群 $D_9$ 实现：$D_9$ 的 $3$ 阶子群 $\langle r^3\rangle$ 正规，商为 $S_3$，反射作用为取逆，且 $D_9$ 的 $3$ 阶元都在 $\langle r^3\rangle$ 中，故没有补群。第六行 `Z/4 carry cocycle is a coboundary: False` 说明进位上循环（对应扩张 ${\mathbb{Z}}/8$）生成 $H^2({\mathbb{Z}}/4, {\mathbb{F}}_2)$。第七行 `{'C2\^{}3': 1, 'C4xC2': 3, 'D4': 3, 'Q8': 1}` 正是误区盒中所述的 $1 + 3 + 3 + 1$ 分布。最后一行给出 $Q_8$ 类的正规化代表；按 $2a + b \leftrightarrow (a, b)$ 编号读表，它是双线性型 $c((a, b), (a', b')) = aa' + ab' + bb'$，其对角 $c(g, g) = a^2 + ab + b^2$ 在三个非单位元上都等于 $1$，即每个非单位元的提升都是 $4$ 阶元，这刻画了 $Q_8$。

——

### 6.4.2 Lean 4：交叉同态与半直积的截面

——

#### 数值与代码镜像：Lean 4：交叉同态、主交叉同态与补群

Mathlib 的表示论部分另有以表示 $\mathrm{Rep}\,k\,G$ 为系数、由非齐次上链复形定义的群上同调 `groupCohomology`。这里为自足起见，只用 `Group`、`AddCommGroup` 与 `DistribMulAction` 三个结构类，从定义出发陈述三件事：交叉同态把单位元送到 $0$；主交叉同态是交叉同态（即 $B^1 \subseteq Z^1$）；在半直积 $M \rtimes G$（乘法 $(a, g)(b, h) = (a + gb, gh)$）中，截面 $g \mapsto (f(g), g)$ 保持乘法当且仅当 $f$ 是交叉同态，这正是定理 6.5 (1) 的核心等价。标量作用用 ASCII 形式 `HSMul.hSMul g m` 书写。

```lean
import Mathlib

variable {G M : Type} [Group G] [AddCommGroup M] [DistribMulAction G M]

-- 交叉同态（1-上循环）：f(gh) = f(g) + g f(h)
def IsCrossedHom (f : G -> M) : Prop :=
  forall g h : G, f (g * h) = f g + HSMul.hSMul g (f h)

-- 交叉同态必把单位元送到 0
theorem IsCrossedHom.map_one {f : G -> M} (hf : IsCrossedHom f) :
    f 1 = 0 := by
  have h : f 1 = f 1 + f 1 := by
    have h1 := hf 1 1
    rw [one_mul, one_smul] at h1
    exact h1
  calc f 1 = (f 1 + f 1) - f 1 := by abel
    _ = f 1 - f 1 := by rw [<- h]
    _ = 0 := sub_self (f 1)

-- 主交叉同态 g 映到 g m - m 是交叉同态，即 B1 包含于 Z1
theorem principal_isCrossedHom (m : M) :
    IsCrossedHom (fun g : G => HSMul.hSMul g m - m) := by
  intro g h
  simp only [smul_sub, mul_smul]
  abel

-- 半直积 M x G 的乘法：(a, g)(b, h) = (a + g b, g h)
def sdMul (x y : Prod M G) : Prod M G :=
  (x.1 + HSMul.hSMul x.2 y.1, x.2 * y.2)

-- 截面 g 映到 (f g, g) 保持乘法 当且仅当 f 是交叉同态
theorem section_hom_iff (f : G -> M) :
    (forall g h : G, sdMul (f g, g) (f h, h) = (f (g * h), g * h))
      <-> IsCrossedHom f := by
  constructor
  case mp =>
    intro H g h
    exact (congrArg Prod.fst (H g h)).symm
  case mpr =>
    intro H g h
    show (f g + HSMul.hSMul g (f h), g * h) = (f (g * h), g * h)
    rw [H g h]
```

  **代码说明**。第一个定理把 $f(1 \cdot 1) = f(1) + 1 \cdot f(1)$ 化为 $f(1) = f(1) + f(1)$，再在交换群中消去；第二个定理用 $g(hm - m) = ghm - gm$ 与 $(gh)m = g(hm)$ 展开后交给 `abel` 处理加法交换群中的恒等式；第三个定理的正方向取乘积等式的第一分量，反方向在把 `sdMul` 展开为具体有序对后用交叉同态条件改写。三者合起来是 $H^1$ 的补群解释在“上循环层面”的形式化；共轭类与上边缘的对应（定理 6.5 (2)）可仿照第二个定理继续陈述。

——

> [!NOTE] 分类不变量账本与跨章贯通
> - **群（上）同调、Tate 上同调与杯积**：交换核、作用给定的群扩张由 $H^2(G, M)$ 分类，补群共轭类由 $H^1(G, M)$ 分类；对偶的群同调满足 $H_1(G, {\mathbb{Z}}) \cong G^{\mathrm{ab}}$ 与 Hopf 公式 $H_2(G, {\mathbb{Z}}) \cong (R \cap [F, F])/[F, R]$（有限群时对应 Schur 乘子，第 3.2 节）。对有限群，Tate 上同调 $\widehat{H}^n(G, M)$ 沿范数映射统一正负次数；杯积赋予 $H^\bullet(G, R)$ 分次交换代数结构，并在局部类域论中借基本类诱导 Tate 同构与局部 Artin 互反律（卷六·第 1.3 节）。
> - **代数形变与循环同调**：无穷小形变由 $\mathit{HH}^2(A)$ 分类，障碍在 $\mathit{HH}^3(A)$，$\mathit{HH}^1$ 是外导子，$\mathit{HH}^0$ 是中心；可分代数满足 $\mathit{HH}^{\ge 1} = 0$；光滑交换代数的 $\mathit{HH}_\bullet$ 与 $\mathit{HH}^\bullet$ 由 HKR 定理给出为微分形式与多向量场。结合 Connes $B$-算子构造的循环同调 $HC_n(A)$ 经 SBI 长正合列与 $\mathit{HH}_n(A)$ 相连，在光滑交换情形复原 de Rham 上同调。交换代数的形变与余切复形见第 16 章。
> - **计算工具**：$H^n = \operatorname{Ext}^n$、$H_n = \operatorname{Tor}_n$（第 5.3 节）可由标准分解、周期分解或 Koszul 分解计算；循环群 Tate 上同调在全部整数次上 $2$-周期；有限群上同调被 $|G|$ 零化；LHS 谱序列与五项正合列把 $G$ 的上同调拆成 $N$ 与 $G/N$ 的上同调，但 $E_\infty$ 只确定分次对象。
> - **跨章接口**：$H^1(\operatorname{Gal}(L/K), L^\times) = 0$ 即 Hilbert 定理 90（第 8.2 节）；$H^2(\operatorname{Gal}(L/K), L^\times)$ 是相对 Brauer 群，循环情形化为范数商；导出函子与导出范畴分别见卷一·第 10、17 章；Serre 谱序列与分类空间 $BG$ 分别见卷五·第 11、14 章。

## 本章习题

1. **6.1** **[基础]**
    设 $G = \{1, \tau\}$ 为 $2$ 阶群，以 $\tau m = -m$ 作用于 ${\mathbb{Z}}$，记此模为 ${\mathbb{Z}}_-$。(a) 用命题 6.8 求出一切 $H^n(G, {\mathbb{Z}}_-)$（$n \ge 0$）。(b) 由定理 6.5 证明：无限二面体群 ${\mathbb{Z}}_- \rtimes G$ 中 ${\mathbb{Z}}_-$ 的补群恰好分成两个共轭类，分别以 $\{(0, 1), (0, \tau)\}$ 与 $\{(0, 1), (1, \tau)\}$ 为代表。
2. **6.2** **[基础]**
    设 $A = k[x]/(x^2)$。直接由定义求 $Z(A)$、$\operatorname{Der}_k(A)$、$\mathit{HH}^0(A)$、$\mathit{HH}^1(A)$ 与 $\mathit{HH}_0(A)$ 的 $k$-维数，并说明答案如何依赖于 $\operatorname{char} k$ 是否为 $2$。
3. **6.3** **[进阶]**
    设 $G$ 为有限群，$M$ 为有限 $G$-模，$\gcd(|G|, |M|) = 1$。(a) 证明 $H^n(G, M) = 0$ 对一切 $n \ge 1$ 成立。(b) 推出：若有限群 $E$ 有交换正规子群 $M$ 且 $|M|$ 与 $[E : M]$ 互素，则 $M$ 在 $E$ 中有补群，且任意两个补群共轭（Schur–Zassenhaus 定理的交换核情形）。
4. **6.4** **[进阶]**
    设 $A = k[x]/(x^2)$，$u = x \otimes 1 - 1 \otimes x$，$v = x \otimes 1 + 1 \otimes x \in A^e$。(a) 证明 $\cdots \xrightarrow{u} A^e \xrightarrow{v} A^e \xrightarrow{u} A^e \xrightarrow{\mu} A \to 0$ 是 $A$ 的自由 $A^e$-分解（提示：$A^e \cong k[x, y]/(x^2, y^2)$ 以 $1, x, y, xy$ 为基）。(b) 由此对一切 $n \ge 0$ 求 $\dim_k \mathit{HH}^n(A)$，分 $\operatorname{char} k = 2$ 与 $\operatorname{char} k \ne 2$ 两种情形，并与习题 6.2 对照。
5. **6.5** **[挑战]**
    （$S_3$ 的模 $3$ 上同调）设 $N = A_3 = \langle\sigma\rangle \cong {\mathbb{Z}}/3$，$S_3/N = \langle\bar\tau\rangle \cong {\mathbb{Z}}/2$，系数为平凡模 ${\mathbb{F}}_3$。(a) 用定理 6.37 与定理 6.11 证明 $H^n(S_3, {\mathbb{F}}_3) \cong H^n(N, {\mathbb{F}}_3)^{{\mathbb{Z}}/2}$。(b) $\tau$ 的共轭作用在 $N$ 上为 $\sigma \mapsto \sigma^{-1}$。在命题 6.8 的周期分解 $Q_\bullet$ 上构造满足 $\phi_n(\sigma x) = \sigma^{-1}\phi_n(x)$ 且提升 $\mathrm{id}_{\mathbb{Z}}$ 的链映射，验证可取 $\phi_n(1) = 1, -\sigma^{-1}, -1, \sigma^{-1}$（按 $n \bmod 4 = 0, 1, 2, 3$），并说明它计算了 $\bar\tau$ 在 $H^n(N, {\mathbb{F}}_3) \cong {\mathbb{F}}_3$ 上的作用。(c) 推出：$n \ge 1$ 时，$H^n(S_3, {\mathbb{F}}_3) \cong {\mathbb{F}}_3$ 当且仅当 $n \equiv 0, 3 \pmod 4$，否则为 $0$。
6. **6.6** **[编程]**
    (a) 把第 6.4 节的脚本推广到 $n = 3$，计算 $\dim H^3(S_3, {\mathbb{F}}_3)$ 与 $\dim H^3({\mathbb{Z}}/2 \times {\mathbb{Z}}/2, {\mathbb{F}}_2)$，分别与习题 6.5 和命题 6.39 对照；再计算 $\dim H^n(S_3, {\mathbb{F}}_2)$（$n \le 3$），并利用“到 Sylow $2$-子群的限制在 $2$-准素部分上单”这一事实，解释这些维数都不超过 $1$。(b) 对 $A = {\mathbb{F}}_p[x]/(x^2)$（$p = 2, 3$），以 $1, x$ 为基写出 Hochschild 上链复形 $C^n(A, A) = \operatorname{Hom}(A^{\otimes n}, A)$（$n \le 4$）的微分矩阵，计算 $\dim \mathit{HH}^n(A)$，并与习题 6.4 对照。
