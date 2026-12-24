# 配套习题全解（第 1–18 章全 108 题）

## 第 1 章

**1.1.** **(a) 积范畴的公理验证。**
按定义 1.9(2)，积范畴 $\mathcal{A} \times \mathcal{B}$ 的对象为有序对 $(A, B) \in \operatorname{Ob}(\mathcal{A}) \times \operatorname{Ob}(\mathcal{B})$，态射为有序对 $(f, g) : (A, B) \to (A', B')$，恒等态射为 $\mathrm{id}_{(A,B)} = (\mathrm{id}_A, \mathrm{id}_B)$，复合逐分量定义为 $(f', g') \circ (f, g) = (f' \circ f,\, g' \circ g)$。显然可复合性由两分量各自的可复合性保证。

1. **结合律**：任取 $\mathcal{A} \times \mathcal{B}$ 中三条可复合的态射
  
$$
(A_0, B_0) \xrightarrow{(f_1, g_1)} (A_1, B_1) \xrightarrow{(f_2, g_2)} (A_2, B_2) \xrightarrow{(f_3, g_3)} (A_3, B_3).
$$

  逐分量展开并分别应用 $\mathcal{A}$ 与 $\mathcal{B}$ 中的结合律，得
  
$$
\begin{aligned}
\bigl((f_3, g_3) \circ (f_2, g_2)\bigr) \circ (f_1, g_1)
    &= (f_3 \circ f_2,\, g_3 \circ g_2) \circ (f_1, g_1) \\
    &= \bigl((f_3 \circ f_2) \circ f_1,\, (g_3 \circ g_2) \circ g_1\bigr) \\
    &= \bigl(f_3 \circ (f_2 \circ f_1),\, g_3 \circ (g_2 \circ g_1)\bigr) \\
    &= (f_3, g_3) \circ (f_2 \circ f_1,\, g_2 \circ g_1) \\
    &= (f_3, g_3) \circ \bigl((f_2, g_2) \circ (f_1, g_1)\bigr).
\end{aligned}
$$
2. **单位律**：任取态射 $(f, g) : (A, B) \to (A', B')$，分别应用 $\mathcal{A}$ 与 $\mathcal{B}$ 中的单位律，得
  
$$
(f, g) \circ \mathrm{id}_{(A, B)} = (f, g) \circ (\mathrm{id}_A, \mathrm{id}_B) = (f \circ \mathrm{id}_A,\, g \circ \mathrm{id}_B) = (f, g),
$$

  
$$
\mathrm{id}_{(A', B')} \circ (f, g) = (\mathrm{id}_{A'}, \mathrm{id}_{B'}) \circ (f, g) = (\mathrm{id}_{A'} \circ f,\, \mathrm{id}_{B'} \circ g) = (f, g).
$$

故 $\mathcal{A} \times \mathcal{B}$ 满足范畴的全部公理。

**(b) 预序集中任意图皆交换。**
将预序集 $(P, \lesssim)$ 视作瘦范畴 $\mathcal{P}$，按定义对任意对象 $a, b \in \operatorname{Ob}(\mathcal{P})$ 均有 $|\mathcal{P}(a, b)| \le 1$。设 $D$ 为 $\mathcal{P}$ 中任意一个图，任取图中两个顶点 $x, y$（对应对象 $a, b \in \operatorname{Ob}(\mathcal{P})$）以及图中从 $x$ 到 $y$ 的任意两条有向路径 $p, q$。沿路径 $p$ 依次复合各边（若为空路径则取恒等态射 $\mathrm{id}_a$）得到某条态射 $f_p \in \mathcal{P}(a, b)$；沿路径 $q$ 复合得到某条态射 $f_q \in \mathcal{P}(a, b)$。由于 $|\mathcal{P}(a, b)| \le 1$，集合 $\mathcal{P}(a, b)$ 至多含有一个元素，因此必然有 $f_p = f_q$。由定义 1.4，图中任意两顶点间所有有向路径的复合全都相等，故 $D$ 必为交换图。

**1.2.** **(a) 全体同构构成极大子群胚（核）。**
设 $\mathcal{C}$ 为任意范畴，记 $\operatorname{Core}(\mathcal{C})$ 为保留 $\mathcal{C}$ 全部对象、仅保留 $\mathcal{C}$ 中全部同构态射的子结构。

- **包含所有恒等态射**：对任意对象 $A \in \operatorname{Ob}(\mathcal{C})$，由单位律有 $\mathrm{id}_A \circ \mathrm{id}_A = \mathrm{id}_A$，故 $\mathrm{id}_A$ 以自身为双边逆，即 $\mathrm{id}_A$ 是同构且 $(\mathrm{id}_A)^{-1} = \mathrm{id}_A$。
- **对复合封闭**：设 $f : X \to Y$ 与 $g : Y \to Z$ 均为同构，其双边逆分别为 $f^{-1} : Y \to X$ 与 $g^{-1} : Z \to Y$。考察态射 $f^{-1} \circ g^{-1} : Z \to X$，由结合律与单位律计算：
  
$$
(f^{-1} \circ g^{-1}) \circ (g \circ f) = f^{-1} \circ (g^{-1} \circ g) \circ f = f^{-1} \circ \mathrm{id}_Y \circ f = f^{-1} \circ f = \mathrm{id}_X,
$$

  
$$
(g \circ f) \circ (f^{-1} \circ g^{-1}) = g \circ (f \circ f^{-1}) \circ g^{-1} = g \circ \mathrm{id}_Y \circ g^{-1} = g \circ g^{-1} = \mathrm{id}_Z.
$$

  因此 $g \circ f$ 亦为同构，且 $(g \circ f)^{-1} = f^{-1} \circ g^{-1}$。
- **成为极大子群胚**：因 $\operatorname{Core}(\mathcal{C})$ 包含全部对象与恒等态射且对复合封闭，故它是 $\mathcal{C}$ 的子范畴。进一步，若 $f \in \operatorname{Core}(\mathcal{C})$ 是同构，其逆 $f^{-1}$ 满足 $f \circ f^{-1} = \mathrm{id}_Y$ 与 $f^{-1} \circ f = \mathrm{id}_X$，本身也是同构，从而也落在 $\operatorname{Core}(\mathcal{C})$ 中，故 $\operatorname{Core}(\mathcal{C})$ 是子群胚。对 $\mathcal{C}$ 的任意子群胚 $\mathcal{G} \subseteq \mathcal{C}$，$\mathcal{G}$ 中每条态射在 $\mathcal{G}$ 中存在双边逆，从而在 $\mathcal{C}$ 中亦为同构，故必有 $\mathcal{G} \subseteq \operatorname{Core}(\mathcal{C})$。因此 $\operatorname{Core}(\mathcal{C})$ 是 $\mathcal{C}$ 的唯一极大子群胚（核）。

**(b) 使 $\mathbb{R}$ 上凸函数对复合封闭的附加条件。**
附加条件为**单调不减**（non-decreasing）：考察以 $\mathbb{R}$ 为唯一对象（或以 $\mathbb{R}$ 的全体实区间为对象）、以全体**单调不减的凸函数**为态射的系统。

1. **恒等态射**：$\mathrm{id}_\mathbb{R}(x) = x$ 显然单调不减，且对任意 $x, y \in \mathbb{R}$ 与 $t \in [0, 1]$ 满足 $\mathrm{id}_\mathbb{R}(tx + (1-t)y) = t\mathrm{id}_\mathbb{R}(x) + (1-t)\mathrm{id}_\mathbb{R}(y)$，故是单调不减的凸函数。
2. **复合封闭性**：设 $f, g : \mathbb{R} \to \mathbb{R}$ 均为单调不减的凸函数。首先，若 $x \le y$，由 $g$ 单调不减得 $g(x) \le g(y)$，再由 $f$ 单调不减得 $f(g(x)) \le f(g(y))$，故 $f \circ g$ 单调不减。其次，对任意 $x, y \in \mathbb{R}$ 与 $t \in [0, 1]$，先利用 $g$ 的凸性得到
  
$$
g\bigl(tx + (1-t)y\bigr) \le t g(x) + (1-t) g(y),
$$

  再依次利用 $f$ 的**单调不减性**与 $f$ 的**凸性**，推得
  
$$
f\bigl(g(tx + (1-t)y)\bigr) \le f\bigl(t g(x) + (1-t) g(y)\bigr) \le t f(g(x)) + (1-t) f(g(y)).
$$

  因此 $f \circ g$ 仍是单调不减的凸函数。
3. **结合律与单位律**：作为普通函数复合的子体系，结合律与单位律自动成立。

由此即构成一个合法范畴（注：若改为“单调不增”则不可行，因为两个单调不增函数的复合会变为单调不减函数）。

**1.3.** 考虑 $\mathbf{Mon}$ 中的包含同态 $\iota : (\mathbb{N}, +, 0) \hookrightarrow (\mathbb{Z}, +, 0)$，$\iota(n) = n$。

- **证明 $\iota$ 是单态射**：设 $M \in \mathbf{Mon}$，$f, g : M \rightrightarrows \mathbb{N}$ 为幺半群同态且满足 $\iota \circ f = \iota \circ g$。对任意 $m \in M$，有 $f(m) = \iota(f(m)) = \iota(g(m)) = g(m)$，故 $f = g$。因此 $\iota$ 是单态射。
- **证明 $\iota$ 是满态射**：设 $(M, \cdot, e_M) \in \mathbf{Mon}$，$h, k : (\mathbb{Z}, +, 0) \rightrightarrows (M, \cdot, e_M)$ 为幺半群同态且满足 $h \circ \iota = k \circ \iota$，即对一切非负整数 $n \in \mathbb{N}$ 均有 $h(n) = k(n)$。现任取负整数 $-n$（$n \in \mathbb{N}_{>0}$）。因 $h$ 与 $k$ 保持运算与单位元，有
  
$$
h(-n) \cdot h(n) = h(-n + n) = h(0) = e_M = h(n + (-n)) = h(n) \cdot h(-n),
$$

  
$$
k(-n) \cdot k(n) = k(-n + n) = k(0) = e_M = k(n + (-n)) = k(n) \cdot k(-n).
$$

  因为 $h(n) = k(n)$，可见 $h(-n)$ 与 $k(-n)$ 都是元素 $h(n)$ 在幺半群 $M$ 中的双边逆元。由结合律与单位律（与命题 1.14 同理）直接推出两者相等：
  
$$
\begin{aligned}
h(-n) &= h(-n) \cdot e_M = h(-n) \cdot \bigl(h(n) \cdot k(-n)\bigr) \\
          &= \bigl(h(-n) \cdot h(n)\bigr) \cdot k(-n) = e_M \cdot k(-n) = k(-n).
\end{aligned}
$$

  从而对一切 $z \in \mathbb{Z}$ 均有 $h(z) = k(z)$，即 $h = k$。因此 $\iota$ 是 $\mathbf{Mon}$ 中的满态射。
- **证明 $\iota$ 不是同构**：反证，若存在幺半群同态 $r : (\mathbb{Z}, +, 0) \to (\mathbb{N}, +, 0)$ 满足 $r \circ \iota = \mathrm{id}_\mathbb{N}$ 且 $\iota \circ r = \mathrm{id}_\mathbb{Z}$，则对 $1, -1 \in \mathbb{Z}$ 有
  
$$
r(-1) + r(1) = r(-1 + 1) = r(0) = 0 \quad (\text{在 }\mathbb{N}\text{ 中}).
$$

  由于非负整数之和为 $0$ 必迫使两加数皆为 $0$，故 $r(1) = 0$。然而 $(r \circ \iota)(1) = r(1) = 0 \neq 1 = \mathrm{id}_\mathbb{N}(1)$，矛盾（实际上，从 $\mathbb{Z}$ 到 $\mathbb{N}$ 仅存在零同态）。故 $\iota$ 不是 $\mathbf{Mon}$ 中的同构。

**1.4.** **(a) 分裂满态射的可表刻画。**
设 $f : X \to Y$ 为局部小范畴 $\mathcal{C}$ 中的态射。

- ($\Rightarrow$) 若 $f$ 是分裂满态射，则存在截面（右逆）$s : Y \to X$ 使 $f \circ s = \mathrm{id}_Y$。任取对象 $C \in \mathcal{C}$ 及态射 $g \in \mathcal{C}(C, Y)$，令 $h \coloneqq s \circ g \in \mathcal{C}(C, X)$。计算得
  
$$
f_*(h) = f \circ (s \circ g) = (f \circ s) \circ g = \mathrm{id}_Y \circ g = g,
$$

  故 $f_* : \mathcal{C}(C, X) \to \mathcal{C}(C, Y)$ 是满射。
- ($\Leftarrow$) 若对一切 $C \in \mathcal{C}$，后复合映射 $f_* : \mathcal{C}(C, X) \to \mathcal{C}(C, Y)$ 均为满射，则特别取测试对象 $C = Y$。对恒等态射 $\mathrm{id}_Y \in \mathcal{C}(Y, Y)$，由 $f_*$ 的满射性知存在态射 $s \in \mathcal{C}(Y, X)$ 满足 $f_*(s) = \mathrm{id}_Y$，即 $f \circ s = \mathrm{id}_Y$。按定义 1.16(4)，$f$ 是分裂满态射。

**(b) 分裂单态射的对偶刻画。**
**陈述**：局部小范畴 $\mathcal{C}$ 中的态射 $f : X \to Y$ 是分裂单态射，当且仅当对一切对象 $C \in \mathcal{C}$，前复合映射

$$
f^* : \mathcal{C}(Y, C) \longrightarrow \mathcal{C}(X, C), \qquad k \longmapsto k \circ f
$$

均为满射。

**对偶推导**：将 (a) 应用于局部小范畴 $\mathcal{C}^{\mathrm{op}}$ 中的态射 $f^{\mathrm{op}} : Y \to X$。一方面，$f^{\mathrm{op}}$ 在 $\mathcal{C}^{\mathrm{op}}$ 中是分裂满态射，当且仅当存在态射 $r^{\mathrm{op}} : X \to Y$（即 $\mathcal{C}$ 中 $r : Y \to X$）满足

$$
(\mathrm{id}_X)^{\mathrm{op}} = f^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} r^{\mathrm{op}} = (r \circ_{\mathcal{C}} f)^{\mathrm{op}},
$$

即 $r \circ_{\mathcal{C}} f = \mathrm{id}_X$，这恰好等价于 $f$ 在 $\mathcal{C}$ 中是分裂单态射。另一方面，对任意 $C \in \mathcal{C}$，$\mathcal{C}^{\mathrm{op}}$ 中的后复合映射

$$
(f^{\mathrm{op}})_* : \mathcal{C}^{\mathrm{op}}(C, Y) \longrightarrow \mathcal{C}^{\mathrm{op}}(C, X), \qquad k^{\mathrm{op}} \longmapsto f^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} k^{\mathrm{op}} = (k \circ_{\mathcal{C}} f)^{\mathrm{op}}
$$

在认同 $\mathcal{C}^{\mathrm{op}}(C, Y) = \mathcal{C}(Y, C)$ 与 $\mathcal{C}^{\mathrm{op}}(C, X) = \mathcal{C}(X, C)$ 后，精确等同于前复合映射 $f^* : \mathcal{C}(Y, C) \to \mathcal{C}(X, C)$。故由 (a) 立得对偶陈述。

**1.5.** **(a) 商范畴 $\mathcal{C}/{\sim}$ 的构造与公理验证。**
定义商范畴 $\mathcal{C}/{\sim}$ 如下：

- 对象：$\operatorname{Ob}(\mathcal{C}/{\sim}) \coloneqq \operatorname{Ob}(\mathcal{C})$；
- 态射：对任意 $X, Y \in \operatorname{Ob}(\mathcal{C})$，$(\mathcal{C}/{\sim})(X, Y) \coloneqq \mathcal{C}(X, Y)/{\sim}$，记 $f : X \to Y$ 的等价类为 $[f]$；
- 恒等态射：对每个 $X \in \operatorname{Ob}(\mathcal{C})$，令 $\mathrm{id}^{\mathcal{C}/{\sim}}_X \coloneqq [\mathrm{id}_X]$；
- 复合：对 $[f] : X \to Y$ 与 $[g] : Y \to Z$，令 $[g] \circ [f] \coloneqq [g \circ f]$。

**复合的良定义性**：设 $[f] = [f']$（即 $f \sim f' : X \to Y$）且 $[g] = [g']$（即 $g \sim g' : Y \to Z$）。由同余关系被后复合保持（取 $k = \mathrm{id}_X,\; h = g$）得 $g \circ f \sim g \circ f'$；再由同余关系被前复合保持（取 $k = f',\; h = \mathrm{id}_Z$）得 $g \circ f' \sim g' \circ f'$。由等价关系的传递性得 $g \circ f \sim g' \circ f'$，即 $[g \circ f] = [g' \circ f']$，故复合不依赖代表元的选取。

**结合律与单位律**：对可复合的 $[f] : W \to X$、$[g] : X \to Y$、$[h] : Y \to Z$，直接由 $\mathcal{C}$ 的公理得

$$
\begin{aligned}
([h] \circ [g]) \circ [f] &= [h \circ g] \circ [f] = [(h \circ g) \circ f] \\
  &= [h \circ (g \circ f)] = [h] \circ [g \circ f] = [h] \circ ([g] \circ [f]),
\end{aligned}
$$

且对任意 $[f] : X \to Y$，

$$
[f] \circ [\mathrm{id}_X] = [f \circ \mathrm{id}_X] = [f] = [\mathrm{id}_Y \circ f] = [\mathrm{id}_Y] \circ [f].
$$

故 $\mathcal{C}/{\sim}$ 确为范畴。

**(b) 同伦关系是 $\mathbf{Top}$ 上的同余与同伦等价。**
回忆连续映射 $f, g : X \rightrightarrows Y$ 同伦（记 $f \simeq g$）意指存在连续映射 $H : X \times [0,1] \to Y$ 满足 $H(x, 0) = f(x)$ 与 $H(x, 1) = g(x)$（$\forall x \in X$）。

1. **等价关系**：自反性由常同伦 $H(x, t) = f(x)$ 见证；对称性由时间反转同伦 $\bar{H}(x, t) = H(x, 1-t)$ 见证；传递性方面，若 $H_1$ 见证 $f \simeq g$、$H_2$ 见证 $g \simeq f'$，则分段映射
  
$$
H(x, t) \coloneqq \begin{cases}
      H_1(x, 2t), & t \in [0, 1/2], \\
      H_2(x, 2t - 1), & t \in [1/2, 1]
    \end{cases}
$$

  在两个闭子集 $X \times [0, 1/2]$ 与 $X \times [1/2, 1]$ 上分别连续且在交集 $X \times \{1/2\}$ 上均取值 $g(x)$，由闭集粘贴引理知 $H$ 连续，从而见证 $f \simeq f'$。
2. **同余性**：设 $f \simeq g : X \to Y$ 由同伦 $H : X \times [0,1] \to Y$ 见证，任取连续映射 $k : W \to X$ 与 $h : Y \to Z$。定义映射
  
$$
\widetilde{H} \coloneqq h \circ H \circ (k \times \mathrm{id}_{[0,1]}) : W \times [0,1] \longrightarrow Z, \qquad (w, t) \longmapsto h\bigl(H(k(w), t)\bigr).
$$

  作为连续映射的积与复合，$\widetilde{H}$ 连续，且满足 $\widetilde{H}(w, 0) = h(H(k(w), 0)) = (hfk)(w)$ 与 $\widetilde{H}(w, 1) = h(H(k(w), 1)) = (hgk)(w)$。故 $hfk \simeq hgk$，同伦关系确为同余，商范畴 $\mathbf{Top}/{\simeq}$ 即为同伦范畴 $\mathbf{Htpy}$。
3. **$\mathbf{Htpy}$ 中同构的拓扑含义**：态射 $[f] : X \to Y$ 在 $\mathbf{Htpy}$ 中是同构，当且仅当存在连续映射 $g : Y \to X$ 使 $[g] \circ [f] = [\mathrm{id}_X]$ 且 $[f] \circ [g] = [\mathrm{id}_Y]$，亦即 $g \circ f \simeq \mathrm{id}_X$ 且 $f \circ g \simeq \mathrm{id}_Y$。在拓扑学中，这正是**同伦等价**（homotopy equivalence）——两空间在 $\mathbf{Htpy}$ 中同构当且仅当它们具有相同的**同伦型**（如欧氏空间 $\mathbb{R}^n$ 与单点空间 $\{*\}$）。

**(c) 切片范畴的对偶同构 $\mathcal{C}/c \cong (c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}$。**
按定义 1.9(3) 与定义 1.10 逐项对照两范畴：

- **对象**：$\mathcal{C}/c$ 的对象是 $\mathcal{C}$ 中余域为 $c$ 的态射 $f : x \to c$。而在 $\mathcal{C}^{\mathrm{op}}$ 中，定义域为 $c$ 的态射恰好是反向箭头 $f^{\mathrm{op}} : c \to x$，它们构成 $c/\mathcal{C}^{\mathrm{op}}$（从而 $(c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}$）的全部对象。由此得对象间双射 $f \mapsto f^{\mathrm{op}}$。
- **态射**：在 $\mathcal{C}/c$ 中，从 $f : x \to c$ 到 $g : y \to c$ 的态射是 $\mathcal{C}$ 中满足 $g \circ_{\mathcal{C}} h = f$ 的态射 $h : x \to y$。在 $(c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}$ 中，从 $f^{\mathrm{op}}$ 到 $g^{\mathrm{op}}$ 的态射定义为 $c/\mathcal{C}^{\mathrm{op}}$ 中从 $g^{\mathrm{op}} : c \to y$ 到 $f^{\mathrm{op}} : c \to x$ 的态射，即 $\mathcal{C}^{\mathrm{op}}$ 中满足 $h^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} g^{\mathrm{op}} = f^{\mathrm{op}}$ 的态射 $h^{\mathrm{op}} : y \to x$。由于 $h^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} g^{\mathrm{op}} = (g \circ_{\mathcal{C}} h)^{\mathrm{op}}$，该条件精确等价于 $g \circ_{\mathcal{C}} h = f$。
- **恒等与复合**：恒等态射 $\mathrm{id}_x$ 对应 $(\mathrm{id}_x)^{\mathrm{op}}$。对 $\mathcal{C}/c$ 中可复合的态射 $f \xrightarrow{h_1} g \xrightarrow{h_2} k$，在 $(c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}$ 中对应复合先后两次反转方向：
  
$$
(h_2^{\mathrm{op}})^{\mathrm{op}} \circ_{(c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}} (h_1^{\mathrm{op}})^{\mathrm{op}} = (h_1^{\mathrm{op}} \circ_{\mathcal{C}^{\mathrm{op}}} h_2^{\mathrm{op}})^{\mathrm{op}} = \bigl((h_2 \circ_{\mathcal{C}} h_1)^{\mathrm{op}}\bigr)^{\mathrm{op}},
$$

  精确对应于 $\mathcal{C}/c$ 中的复合 $h_2 \circ_{\mathcal{C}} h_1$。

因此 $f \mapsto f^{\mathrm{op}}$ 与 $h \mapsto (h^{\mathrm{op}})^{\mathrm{op}}$ 建立了严格范畴同构 $\mathcal{C}/c \cong (c/\mathcal{C}^{\mathrm{op}})^{\mathrm{op}}$。

**1.6.** **(a) 理想化 $\mathbf{Hask}$ 中子范畴 $\{\texttt{Void}, \texttt{()}, \texttt{Bool}\}$ 的态射计数与有向图。**
忽略发散值 $\bot$ 后，三个类型的基数分别为 $|\texttt{Void}| = 0$、$|\texttt{()}| = 1$、$|\texttt{Bool}| = 2$。两类型 $A \to B$ 之间的纯函数个数为 $|B|^{|A|}$（约定 $0^0 = 1$），总计 $11$ 条态射，汇总如下表：

| **源类型 $\to$ 目标类型** | **态射数** | **显式名称与定义** | **备注** |
| --- | --- | --- | --- |
| `Void -> Void` | $0^0 = 1$ | `id_V = absurd` | 空集上的唯一恒等映射 |
| `Void -> ()` | $1^0 = 1$ | `abs_U = absurd` | 爆炸原理（空映射） |
| `Void -> Bool` | $2^0 = 1$ | `abs_B = absurd` | 爆炸原理（空映射） |
| `() -> Void` | $0^1 = 0$ | 无 | 非空集到空集无函数 |
| `() -> ()` | $1^1 = 1$ | `id_U = \textbackslash() -> ()` | 终对象恒等态射 |
| `() -> Bool` | $2^1 = 2$ | `t = const True`, `f = const False` | 挑出 `Bool` 的两个元素 |
| `Bool -> Void` | $0^2 = 0$ | 无 | 非空集到空集无函数 |
| `Bool -> ()` | $1^2 = 1$ | `u_B = const ()` | 到终对象的唯一态射 |
| `Bool -> Bool` | $2^2 = 4$ | `id_B`, `not`, `cT = const True`, `cF = const False` | 4 个布尔自映射 |

完整有向图如下（图中全部 $11$ 条箭头均已标出）：

```mermaid
flowchart LR
    n0_0["\textttVoid"]
    n0_1["\texttt()"]
    n1_1["\textttBool"]
    n0_0 -->|"\textttabs\_U"| n0_1
    n0_0 -->|"\textttabs\_B"| n1_1
    n0_1 -->|"\textttt"| n1_1
    n0_1 -->|"\textttf"| n1_1
    n1_1 -->|"\textttu\_B"| n0_1
```

**(b) 布尔幺半群证明与单对象范畴实现及属性测试。**

- **验证 $(\mathrm{Bool}, \land, \mathrm{True})$**：
    （单位律）$\mathrm{True} \land \mathrm{True} = \mathrm{True}$，$\mathrm{True} \land \mathrm{False} = \mathrm{False} = \mathrm{False} \land \mathrm{True}$，故 $\mathrm{True}$ 为双边单位元。
    （结合律）对任意 $a, b, c \in \mathrm{Bool}$，$(a \land b) \land c = \mathrm{True} \iff a = b = c = \mathrm{True} \iff a \land (b \land c) = \mathrm{True}$，否则两侧皆为 $\mathrm{False}$，故 $(a \land b) \land c = a \land (b \land c)$。
- **验证 $(\mathrm{Bool}, \lor, \mathrm{False})$**：
    （单位律）$\mathrm{False} \lor \mathrm{False} = \mathrm{False}$，$\mathrm{False} \lor \mathrm{True} = \mathrm{True} = \mathrm{True} \lor \mathrm{False}$，故 $\mathrm{False}$ 为双边单位元。
    （结合律）对任意 $a, b, c \in \mathrm{Bool}$，$(a \lor b) \lor c = \mathrm{False} \iff a = b = c = \mathrm{False} \iff a \lor (b \lor c) = \mathrm{False}$，否则两侧皆为 $\mathrm{True}$，故结合律成立。（实际上，取反 $\neg$ 借由 De Morgan 律给出了两幺半群间的同构。）

下面以 TypeScript 将 $(\mathrm{Bool}, \land, \mathrm{True})$ 与 $(\mathbb{Z}/3\mathbb{Z}, +, 0)$ 实现为单对象范畴的显式复合表，并穷举验证结合律与左右单位律：

```typescript
// 单对象范畴（幺半群去环化 BM）的抽象接口
interface SingleObjCategory<M> {
  readonly name: string;
  readonly morphisms: readonly M[];      // 唯一对象的所有自态射
  readonly id: M;                        // 恒等态射
  readonly compose: (g: M, f: M) => M;   // 复合表 g o f
}

// 1. (Bool, and, True) 作为单对象范畴
const boolAndCat: SingleObjCategory<boolean> = {
  name: "B(Bool, &&, True)",
  morphisms: [true, false],
  id: true,
  compose: (g, f) => g && f,
};

// 2. (Z/3Z, +, 0) 作为单对象范畴（显式复合表）
type Z3 = 0 | 1 | 2;
const z3Table: readonly (readonly Z3[])[] = [
  [0, 1, 2],
  [1, 2, 0],
  [2, 0, 1],
];

const z3AddCat: SingleObjCategory<Z3> = {
  name: "B(Z/3Z, +, 0)",
  morphisms: [0, 1, 2],
  id: 0,
  compose: (g, f) => z3Table[g][f],
};

// 穷举属性测试：严格验证结合律与左右单位律
function verifyCategoryLaws<M>(cat: SingleObjCategory<M>): void {
  const { morphisms, id, compose, name } = cat;
  for (const f of morphisms) {
    if (compose(f, id) !== f || compose(id, f) !== f) {
      throw new Error(`${name}: identity law failed at ${String(f)}`);
    }
    for (const g of morphisms) {
      for (const h of morphisms) {
        const lhs = compose(compose(h, g), f);
        const rhs = compose(h, compose(g, f));
        if (lhs !== rhs) {
          throw new Error(`${name}: associativity failed at (${h}, ${g}, ${f})`);
        }
      }
    }
  }
}

verifyCategoryLaws(boolAndCat);
verifyCategoryLaws(z3AddCat);
```

## 第 2 章

**2.1.** 设 $S$ 为集合，$I(S)$ 为赋予平庸拓扑 $\{\emptyset, S\}$ 的拓扑空间，记底层恒等映射为 $q : I(S) \to S$（隐去遗忘函子记号）。

**对偶（“映入”型）泛性质陈述**：对任意拓扑空间 $X$ 和任意**集合函数** $f : X \to S$，存在**唯一**的**连续映射** $\bar{f} : X \to I(S)$ 使得 $q \circ \bar{f} = f$（即 $\bar{f}$ 的底层函数恰为 $f$）：

```mermaid
flowchart LR
    n0_0["∀ X"]
    n1_0["I(S)"]
    n1_1["S"]
    n0_0 -.->|"∃! 连续 \barf"| n1_0
    n0_0 -->|"∀ 函数 f"| n1_1
    n1_0 -->|"q"| n1_1
```

**证明**：

- **唯一性**：因为 $q$ 是底层集合上的恒等双射，条件 $q \circ \bar{f} = f$ 强制要求 $\bar{f}(x) = f(x)$ 对一切 $x \in X$ 成立，故 $\bar{f}$ 若存在必唯一。
- **存在性**：直接令 $\bar{f}(x) \coloneqq f(x)$，只需检验 $\bar{f} : X \to I(S)$ 连续。平庸空间 $I(S)$ 的全部开集仅为 $\emptyset$ 与 $S$，而它们的原像分别为
  
$$
\bar{f}^{-1}(\emptyset) = \emptyset, \qquad \bar{f}^{-1}(S) = X.
$$

  在任何拓扑空间 $X$ 中，$\emptyset$ 与 $X$ 都是开集，故 $\bar{f}$ 必然连续。

对照例 2.8(2)：离散空间 $D(S)$ 满足“映出”泛性质（对应左伴随 $D \dashv U$），而平庸空间 $I(S)$ 满足对偶的“映入”泛性质（对应右伴随 $U \dashv I$），且该泛性质在同胚意义下唯一刻画了平庸拓扑。

**2.2.** **(a) 多项式环 $\mathbb{Z}[x]$ 的泛性质。**
设 $R$ 为任意幺环（乘法单位元记为 $1_R$，未必交换），$r \in R$。

- **唯一性**：设 $\phi : \mathbb{Z}[x] \to R$ 是满足 $\phi(x) = r$ 的幺环同态。由例 2.3(1)，$\phi$ 在子环 $\mathbb{Z} \subseteq \mathbb{Z}[x]$ 上的限制唯一确定为 $\phi(n) = n \cdot 1_R$（其中对 $n > 0$，$n \cdot 1_R = 1_R + \cdots + 1_R$，$0 \cdot 1_R = 0_R$，$(-n)\cdot 1_R = -(n \cdot 1_R)$）。又由 $\phi$ 保持乘法与单位元，对任意非负整数 $k$ 必有 $\phi(x^k) = r^k$（约定 $r^0 = 1_R$）。从而对任意多项式 $p(x) = \sum_{k=0}^d c_k x^k \in \mathbb{Z}[x]$（$c_k \in \mathbb{Z}$），由 $\phi$ 保加法与乘法迫使
  
$$
\phi\Bigl(\sum_{k=0}^d c_k x^k\Bigr) = \sum_{k=0}^d (c_k \cdot 1_R)\, r^k.
$$

  故 $\phi$ 唯一。
- **存在性**：按上式定义映射 $\phi : \mathbb{Z}[x] \to R$。显然 $\phi(1) = 1_R$ 且 $\phi(x) = r$。验证 $\phi$ 为幺环同态：设 $p(x) = \sum_{k=0}^d c_k x^k$、$q(x) = \sum_{k=0}^d b_k x^k$（可补零使次数一致）。
  
1. *保加法*：利用整数倍的分配律 $(c_k + b_k)\cdot 1_R = c_k \cdot 1_R + b_k \cdot 1_R$，得
    
$$
\phi(p + q) = \sum_{k=0}^d \bigl((c_k + b_k)\cdot 1_R\bigr) r^k = \sum_{k=0}^d (c_k\cdot 1_R) r^k + \sum_{k=0}^d (b_k\cdot 1_R) r^k = \phi(p) + \phi(q).
$$
2. *保乘法*：关键在于对任意整数 $b \in \mathbb{Z}$ 与任意 $y \in R$，元素 $b \cdot 1_R$ 位于 $R$ 的中心，即 $(b \cdot 1_R) y = y (b \cdot 1_R)$（由加法分配律立即对 $b > 0, b = 0, b < 0$ 均成立）。由此即使 $R$ 非交换，仍有
    
$$
\begin{aligned}
\phi(p)\,\phi(q)
      &= \Bigl(\sum_{i=0}^d (c_i\cdot 1_R) r^i\Bigr)\Bigl(\sum_{j=0}^d (b_j\cdot 1_R) r^j\Bigr)
       = \sum_{i,j} (c_i\cdot 1_R)(b_j\cdot 1_R)\, r^{i+j} \\
      &= \sum_{m=0}^{2d} \Bigl(\Bigl(\sum_{i+j=m} c_i b_j\Bigr)\cdot 1_R\Bigr) r^m = \phi(pq).
\end{aligned}
$$

  故 $\phi$ 确为满足 $\phi(x) = r$ 的唯一幺环同态。

**(b) 在唯一同构意义下的唯一性。**
设 $(A, a)$ 满足同样泛性质。由 $(\mathbb{Z}[x], x)$ 的泛性质，存在唯一幺环同态 $\iota : \mathbb{Z}[x] \to A$ 使 $\iota(x) = a$；由 $(A, a)$ 的泛性质，存在唯一幺环同态 $\psi : A \to \mathbb{Z}[x]$ 使 $\psi(a) = x$。考察复合幺环同态 $\psi \circ \iota : \mathbb{Z}[x] \to \mathbb{Z}[x]$，它满足

$$
(\psi \circ \iota)(x) = \psi(a) = x = \mathrm{id}_{\mathbb{Z}[x]}(x).
$$

应用 $(\mathbb{Z}[x], x)$ 泛性质的唯一性（取 $R = \mathbb{Z}[x],\; r = x$），立得 $\psi \circ \iota = \mathrm{id}_{\mathbb{Z}[x]}$。对称地，$\iota \circ \psi : A \to A$ 满足 $(\iota \circ \psi)(a) = \iota(x) = a = \mathrm{id}_A(a)$，应用 $(A, a)$ 泛性质的唯一性立得 $\iota \circ \psi = \mathrm{id}_A$。因此 $\iota : \mathbb{Z}[x] \xrightarrow{\sim} A$ 是环同构，且它已是满足 $\iota(x) = a$ 的唯一环同态。

**2.3.** **泛性质陈述**：在 $\mathbf{Grp}$ 中，二元组 $(\ker(\theta), \iota)$ 满足 $\theta \circ \iota = \varepsilon \circ \iota$，且对任意群 $A \in \mathbf{Grp}$ 与任意群同态 $f : A \to G$，只要满足 $\theta \circ f = \varepsilon \circ f$，就存在**唯一**群同态 $\bar{f} : A \to \ker(\theta)$ 使得 $\iota \circ \bar{f} = f$（即下方左三角形交换）：

```mermaid
flowchart LR
    n0_0["A"]
    n0_1["\ker(θ)"]
    n1_1["G"]
    n1_2["H"]
    n0_0 -->|"f"| n1_1
    n0_0 -.->|"∃! \barf"| n0_1
    n0_1 -->|"ι"| n1_1
    n1_1 -->|"θ"| n1_2
    n1_1 -->|"ε"| n1_2
```

**证明**：

1. **验证 $\theta \circ \iota = \varepsilon \circ \iota$**：对任意 $g \in \ker(\theta)$，按核的定义有 $\theta(\iota(g)) = \theta(g) = 1_H = \varepsilon(\iota(g))$。
2. **存在性**：设群同态 $f : A \to G$ 满足 $\theta \circ f = \varepsilon \circ f$。则对一切 $a \in A$ 有 $\theta(f(a)) = \varepsilon(f(a)) = 1_H$，从而 $f(a) \in \ker(\theta)$。定义映射 $\bar{f} : A \to \ker(\theta),\; \bar{f}(a) \coloneqq f(a)$。由于 $\ker(\theta)$ 是 $G$ 的子群（群运算直接继承自 $G$），对任意 $a_1, a_2 \in A$ 有
  
$$
\bar{f}(a_1 a_2) = f(a_1 a_2) = f(a_1) f(a_2) = \bar{f}(a_1) \bar{f}(a_2),
$$

  故 $\bar{f}$ 是群同态，且显然对一切 $a \in A$ 有 $(\iota \circ \bar{f})(a) = f(a)$，即 $\iota \circ \bar{f} = f$。
3. **唯一性**：若另有群同态 $\tilde{f} : A \to \ker(\theta)$ 满足 $\iota \circ \tilde{f} = f = \iota \circ \bar{f}$，由于包含映射 $\iota$ 是单射，对一切 $a \in A$ 均有 $\tilde{f}(a) = \iota(\tilde{f}(a)) = \iota(\bar{f}(a)) = \bar{f}(a)$，故 $\tilde{f} = \bar{f}$。

**2.4.** 全程仅使用例 2.10 中张量积的泛性质，不选取任何基。

**(a) 典范同构 $k \otimes_k V \cong V$。**
设 $b : k \times V \to k \otimes_k V,\; (\lambda, v) \mapsto \lambda \otimes v$ 为泛双线性映射。

- 考察标量乘法映射 $\mu : k \times V \to V,\; (\lambda, v) \mapsto \lambda v$。由向量空间公理，固定任一变元后 $\mu$ 对另一变元均为线性，故 $\mu$ 双线性。由 $(k \otimes_k V, b)$ 的泛性质，存在唯一线性映射 $\phi : k \otimes_k V \to V$ 使 $\phi \circ b = \mu$（即 $\phi(\lambda \otimes v) = \lambda v$）。
- 反向定义 $\psi : V \to k \otimes_k V,\; \psi(v) \coloneqq b(1, v) = 1 \otimes v$。因 $b$ 在第二变元上线性，$\psi$ 是线性映射。
- **验证互逆**：一方面，对任意 $v \in V$ 有
  
$$
(\phi \circ \psi)(v) = \phi\bigl(b(1, v)\bigr) = \mu(1, v) = 1 \cdot v = v,
$$

  故 $\phi \circ \psi = \mathrm{id}_V$。另一方面，比较两条线性映射 $\psi \circ \phi$ 与 $\mathrm{id}_{k \otimes_k V}$ 在与 $b$ 复合后的取值：对任意 $(\lambda, v) \in k \times V$，利用 $b$ 的双线性性得
  
$$
\begin{aligned}
\bigl((\psi \circ \phi) \circ b\bigr)(\lambda, v)
      &= \psi(\lambda v) = b(1, \lambda v) = \lambda\, b(1, v) \\
      &= b(\lambda \cdot 1, v) = b(\lambda, v) = (\mathrm{id}_{k\otimes_k V} \circ b)(\lambda, v).
\end{aligned}
$$

  由 $(k \otimes_k V, b)$ 泛性质的唯一性，立得 $\psi \circ \phi = \mathrm{id}_{k \otimes_k V}$。因此 $\phi : k \otimes_k V \xrightarrow{\sim} V$ 是典范线性同构。

**(b) 典范同构 $U \otimes_k (V \otimes_k W) \cong (U \otimes_k V) \otimes_k W$。**

1. **构造线性映射 $\alpha : U \otimes_k (V \otimes_k W) \to (U \otimes_k V) \otimes_k W$**：
  固定任意 $u \in U$，考虑映射 $f_u : V \times W \to (U \otimes_k V) \otimes_k W,\; (v, w) \mapsto (u \otimes v) \otimes w$。易见 $f_u$ 双线性，故由 $V \otimes_k W$ 的泛性质唯一诱导线性映射 $\tilde{f}_u : V \otimes_k W \to (U \otimes_k V) \otimes_k W$ 满足 $\tilde{f}_u(v \otimes w) = (u \otimes v) \otimes w$。

  现定义 $F : U \times (V \otimes_k W) \to (U \otimes_k V) \otimes_k W,\; (u, t) \mapsto \tilde{f}_u(t)$。固定 $u$ 时 $F(u, -) = \tilde{f}_u$ 已是线性映射；固定 $t$ 时，对任意 $u_1, u_2 \in U$ 与 $\lambda_1, \lambda_2 \in k$，考察两条线性映射 $\tilde{f}_{\lambda_1 u_1 + \lambda_2 u_2}$ 与 $\lambda_1 \tilde{f}_{u_1} + \lambda_2 \tilde{f}_{u_2} : V \otimes_k W \to (U \otimes_k V) \otimes_k W$。它们与泛双线性映射 $b_{V,W} : V \times W \to V \otimes_k W$ 复合后，在任意 $(v, w)$ 处均取值为
  
$$
\bigl((\lambda_1 u_1 + \lambda_2 u_2) \otimes v\bigr) \otimes w = \lambda_1 (u_1 \otimes v) \otimes w + \lambda_2 (u_2 \otimes v) \otimes w.
$$

  由 $V \otimes_k W$ 泛性质的唯一性，必有 $\tilde{f}_{\lambda_1 u_1 + \lambda_2 u_2} = \lambda_1 \tilde{f}_{u_1} + \lambda_2 \tilde{f}_{u_2}$，从而 $F$ 关于第一变元也线性，即 $F$ 双线性。于是再由 $U \otimes_k (V \otimes_k W)$ 的泛性质，唯一诱导线性映射 $\alpha : U \otimes_k (V \otimes_k W) \to (U \otimes_k V) \otimes_k W$ 使得 $\alpha(u \otimes t) = \tilde{f}_u(t)$，特别有 $\alpha\bigl(u \otimes (v \otimes w)\bigr) = (u \otimes v) \otimes w$。
2. **对称构造逆映射 $\beta : (U \otimes_k V) \otimes_k W \to U \otimes_k (V \otimes_k W)$**：
  固定 $w \in W$，由双线性映射 $g_w : U \times V \to U \otimes_k (V \otimes_k W),\; (u, v) \mapsto u \otimes (v \otimes w)$ 经 $U \otimes_k V$ 的泛性质唯一诱导线性映射 $\tilde{g}_w : U \otimes_k V \to U \otimes_k (V \otimes_k W)$。同上，利用 $U \otimes_k V$ 泛性质的唯一性验证 $G(s, w) \coloneqq \tilde{g}_w(s)$ 是双线性映射，从而由 $(U \otimes_k V) \otimes_k W$ 的泛性质唯一诱导线性映射 $\beta : (U \otimes_k V) \otimes_k W \to U \otimes_k (V \otimes_k W)$，满足 $\beta\bigl((u \otimes v) \otimes w\bigr) = u \otimes (v \otimes w)$。
3. **验证 $\beta \circ \alpha = \mathrm{id}$ 与 $\alpha \circ \beta = \mathrm{id}$**：
  固定 $u \in U$，考察两条线性映射 $t \mapsto (\beta \circ \alpha)(u \otimes t)$ 与 $t \mapsto u \otimes t$（从 $V \otimes_k W$ 到 $U \otimes_k (V \otimes_k W)$）。对任意 $(v, w) \in V \times W$，两者在 $v \otimes w$ 处均等于
  
$$
(\beta \circ \alpha)\bigl(u \otimes (v \otimes w)\bigr) = \beta\bigl((u \otimes v) \otimes w\bigr) = u \otimes (v \otimes w).
$$

  由 $V \otimes_k W$ 泛性质的唯一性，得对一切 $u \in U$ 与 $t \in V \otimes_k W$ 有 $(\beta \circ \alpha)(u \otimes t) = u \otimes t$。再由 $U \otimes_k (V \otimes_k W)$ 泛性质的唯一性，立得 $\beta \circ \alpha = \mathrm{id}_{U \otimes_k (V \otimes_k W)}$。完全对称地，先固定 $w \in W$ 并对 $U \otimes_k V$ 应用唯一性得 $(\alpha \circ \beta)(s \otimes w) = s \otimes w$，再对 $(U \otimes_k V) \otimes_k W$ 应用唯一性得 $\alpha \circ \beta = \mathrm{id}_{(U \otimes_k V) \otimes_k W}$。

故 $\alpha$ 与 $\beta$ 互为逆线性同构。

**2.5.** **(a) 开覆盖的粘合泛性质。**
设 $X = U \cup V$（$U, V$ 均为 $X$ 的开集），$f : U \to Y$ 与 $g : V \to Y$ 为连续映射且 $f|_{U \cap V} = g|_{U \cap V}$。

- **唯一性**：若连续映射 $h : X \to Y$ 满足 $h|_U = f$ 且 $h|_V = g$，因 $X = U \cup V$，对每个 $x \in X$，$x \in U$ 时必有 $h(x) = f(x)$，$x \in V$ 时必有 $h(x) = g(x)$，故 $h$ 作为映射必唯一。
- **存在性与连续性**：定义函数 $h : X \to Y$ 为：$x \in U$ 时取 $f(x)$，$x \in V$ 时取 $g(x)$。因在重叠区域 $U \cap V$ 上有 $f(x) = g(x)$，故 $h$ 良定义，且显然 $h|_U = f$、$h|_V = g$。任取 $Y$ 中开集 $W \subseteq Y$，计算其原像：
  
$$
h^{-1}(W) = \bigl(h^{-1}(W) \cap U\bigr) \cup \bigl(h^{-1}(W) \cap V\bigr) = f^{-1}(W) \cup g^{-1}(W).
$$

  因 $f : U \to Y$ 连续，$f^{-1}(W)$ 在 $U$ 的子空间拓扑中开，从而存在 $X$ 中开集 $O_1$ 使 $f^{-1}(W) = O_1 \cap U$；又因 $U$ 在 $X$ 中开，故 $f^{-1}(W)$ 在 $X$ 中是开集。同理 $g^{-1}(W)$ 也是 $X$ 中的开集。两开集之并 $h^{-1}(W)$ 必为 $X$ 的开集，故 $h$ 连续。

**(b) 积的单位律与结合律同构。**
设 $\mathcal{C}$ 具全部二元积与终对象 $1$。

**第一步：证明 $A \times 1 \cong A$。**
设 $(A \times 1, p_1 : A \times 1 \to A, p_2 : A \times 1 \to 1)$ 为积，$!^A : A \to 1$ 为到终对象的唯一态射。由积泛性质对 $(\mathrm{id}_A, !^A)$ 唯一诱导态射 $u \coloneqq \langle \mathrm{id}_A, !^A \rangle : A \to A \times 1$，满足 $p_1 \circ u = \mathrm{id}_A$ 与 $p_2 \circ u = !^A$。反过来检验 $u \circ p_1 = \mathrm{id}_{A\times 1}$：

$$
p_1 \circ (u \circ p_1) = (p_1 \circ u) \circ p_1 = \mathrm{id}_A \circ p_1 = p_1 = p_1 \circ \mathrm{id}_{A\times 1},
$$

而 $p_2 \circ (u \circ p_1)$ 与 $p_2 \circ \mathrm{id}_{A\times 1}$ 都是从 $A \times 1$ 到终对象 $1$ 的态射，由终对象的唯一性立得 $p_2 \circ (u \circ p_1) = p_2 \circ \mathrm{id}_{A\times 1}$。由积 $A \times 1$ 泛性质的唯一性，得 $u \circ p_1 = \mathrm{id}_{A\times 1}$。因此 $p_1 : A \times 1 \xrightarrow{\sim} A$ 为典范同构。

**第二步：证明 $(A \times B) \times C \cong A \times (B \times C)$。**
记两层投影如下：

$$
A \xleftarrow{p_1} A \times B \xrightarrow{p_2} B, \qquad
  A \times B \xleftarrow{q_{12}} (A \times B) \times C \xrightarrow{q_3} C,
$$

$$
B \xleftarrow{s_2} B \times C \xrightarrow{s_3} C, \qquad
  A \xleftarrow{r_1} A \times (B \times C) \xrightarrow{r_{23}} B \times C.
$$

利用积泛性质构造双向态射：

$$
\alpha \coloneqq \bigl\langle p_1 \circ q_{12},\; \langle p_2 \circ q_{12},\; q_3 \rangle \bigr\rangle : (A \times B) \times C \longrightarrow A \times (B \times C),
$$

$$
\beta \coloneqq \bigl\langle \langle r_1,\; s_2 \circ r_{23} \rangle,\; s_3 \circ r_{23} \bigr\rangle : A \times (B \times C) \longrightarrow (A \times B) \times C.
$$

- 验证 $\beta \circ \alpha = \mathrm{id}_{(A\times B)\times C}$：先与 $q_3$ 复合得
  
$$
q_3 \circ \beta \circ \alpha = (s_3 \circ r_{23}) \circ \alpha = s_3 \circ \langle p_2 \circ q_{12}, q_3 \rangle = q_3 = q_3 \circ \mathrm{id}.
$$

  再对 $q_{12} \circ \beta \circ \alpha$ 分别左复合 $p_1, p_2$：
  
$$
p_1 \circ (q_{12} \circ \beta \circ \alpha) = p_1 \circ \langle r_1, s_2 \circ r_{23} \rangle \circ \alpha = r_1 \circ \alpha = p_1 \circ q_{12},
$$

  
$$
p_2 \circ (q_{12} \circ \beta \circ \alpha) = p_2 \circ \langle r_1, s_2 \circ r_{23} \rangle \circ \alpha = s_2 \circ r_{23} \circ \alpha = s_2 \circ \langle p_2 \circ q_{12}, q_3 \rangle = p_2 \circ q_{12}.
$$

  由 $A \times B$ 泛性质的唯一性得 $q_{12} \circ \beta \circ \alpha = q_{12} = q_{12} \circ \mathrm{id}$；再由 $(A \times B) \times C$ 泛性质的唯一性，得 $\beta \circ \alpha = \mathrm{id}_{(A\times B)\times C}$。
- 验证 $\alpha \circ \beta = \mathrm{id}_{A\times (B\times C)}$：先与 $r_1$ 复合得
  
$$
r_1 \circ \alpha \circ \beta = (p_1 \circ q_{12}) \circ \beta = p_1 \circ \langle r_1, s_2 \circ r_{23} \rangle = r_1 = r_1 \circ \mathrm{id}.
$$

  再对 $r_{23} \circ \alpha \circ \beta$ 分别左复合 $s_2, s_3$：
  
$$
\begin{aligned}
s_2 \circ (r_{23} \circ \alpha \circ \beta)
      &= s_2 \circ \langle p_2 \circ q_{12}, q_3 \rangle \circ \beta \\
      &= p_2 \circ q_{12} \circ \beta = p_2 \circ \langle r_1, s_2 \circ r_{23} \rangle = s_2 \circ r_{23},
\end{aligned}
$$

  
$$
s_3 \circ (r_{23} \circ \alpha \circ \beta) = s_3 \circ \langle p_2 \circ q_{12}, q_3 \rangle \circ \beta = q_3 \circ \beta = s_3 \circ r_{23}.
$$

  先后由 $B \times C$ 与 $A \times (B \times C)$ 泛性质的唯一性，得 $r_{23} \circ \alpha \circ \beta = r_{23}$ 及 $\alpha \circ \beta = \mathrm{id}_{A\times(B\times C)}$。

故 $\alpha$ 与 $\beta$ 互为典范逆同构。

**2.6.** **(a) 类型同构 `Maybe a` $\cong$ `Either () a` 与 `Either a a` $\cong$ `(Bool, a)`。**
以下 Haskell 实现给出显式互逆映射（逐分支易验双向复合皆为恒等函数）：

```haskell
-- 1. Maybe a 与 Either () a 同构 (1 + a)
maybeToEither :: Maybe a -> Either () a
maybeToEither Nothing  = Left ()
maybeToEither (Just x) = Right x

eitherToMaybe :: Either () a -> Maybe a
eitherToMaybe (Left ()) = Nothing
eitherToMaybe (Right x) = Just x
-- 验证:
-- eitherToMaybe (maybeToEither Nothing)  = eitherToMaybe (Left ()) = Nothing
-- eitherToMaybe (maybeToEither (Just x)) = eitherToMaybe (Right x) = Just x
-- maybeToEither (eitherToMaybe (Left ())) = Left ()
-- maybeToEither (eitherToMaybe (Right x)) = Right x

-- 2. Either a a 与 (Bool, a) 同构 (a + a = 2 * a)
eitherToPair :: Either a a -> (Bool, a)
eitherToPair (Left  x) = (False, x)
eitherToPair (Right x) = (True,  x)

pairToEither :: (Bool, a) -> Either a a
pairToEither (False, x) = Left  x
pairToEither (True,  x) = Right x
-- 验证:
-- pairToEither (eitherToPair (Left x))  = pairToEither (False, x) = Left x
-- pairToEither (eitherToPair (Right x)) = pairToEither (True,  x) = Right x
-- eitherToPair (pairToEither (False, x)) = (False, x)
-- eitherToPair (pairToEither (True,  x)) = (True,  x)
```

**(b) 余积候选者 $C = \mathrm{Int}$ 的分解分析。**

1. **唯一分解 $m : \mathrm{Either\ Int\ Bool} \to \mathrm{Int}$**：按余积泛性质，唯一满足 $m \circ \mathrm{Left} = i$ 且 $m \circ \mathrm{Right} = j$ 的映射为
  
$$
m(\mathrm{Left}\ n) = n, \qquad m(\mathrm{Right\ True}) = 0, \qquad m(\mathrm{Right\ False}) = 1.
$$
2. **为何反向不存在分解**：假设存在映射 $m' : \mathrm{Int} \to \mathrm{Either\ Int\ Bool}$ 使 $m' \circ i = \mathrm{Left}$ 且 $m' \circ j = \mathrm{Right}$。将 $0 \in \mathrm{Int}$ 与 $\mathrm{True} \in \mathrm{Bool}$ 代入得
  
$$
\mathrm{Left}\ 0 = (m' \circ i)(0) = m'(0) = (m' \circ j)(\mathrm{True}) = \mathrm{Right\ True},
$$

  矛盾（在 $1$ 处亦有 $\mathrm{Left}\ 1 = m'(1) = \mathrm{Right\ False}$ 的冲突）。根本原因在于 $i$ 与 $j$ 的像在 $\{0, 1\}$ 处重叠，信息被不可逆地粘合，故 $C$ 严格劣于真正的余积 $\mathrm{Either\ Int\ Bool}$。
3. **改为 $i'(n) = \text{if } n < 0 \text{ then } n \text{ else } n + 2$ 后的情形**：须区分*数学整数 $\mathbb{Z}$*（Haskell 中的无限精度 `Integer`）与*定长机器整数*（如 64 位 `Int`）：
  
- 在无限整数 $\mathbb{Z}$（`Integer`）上，$i'(\mathbb{Z}) = \mathbb{Z} \setminus \{0, 1\}$ 与 $j(\mathrm{Bool}) = \{0, 1\}$ 构成 $\mathbb{Z}$ 的不交划分，此时存在唯一反向分解
    
$$
m'(k) = \begin{cases}
        \mathrm{Right\ True}, & k = 0, \\
        \mathrm{Right\ False}, & k = 1, \\
        \mathrm{Left}\ k, & k < 0, \\
        \mathrm{Left}\ (k - 2), & k \ge 2,
      \end{cases}
$$

    它与 $m$ 严格互逆。因此 $(\mathbb{Z}, i', j)$ 成为真正的余积（即著名的“Hilbert 旅馆”双射）。
- 在有限字长的定长有符号整数 `Int` 上，$|\texttt{Int}|$ 是有限数，由鸽巢原理 $|\texttt{Int}| < |\texttt{Int}| + 2$，不可能与 `Either Int Bool` 双射；具体表现为对最大的两个正整数 `maxBound` 与 `maxBound - 1`，计算 $n + 2$ 会发生算术溢出并回绕至负数区，再次与 $n < 0$ 的像碰撞，故反向分解仍不存在。

## 第 3 章

**3.1.** **(a) 群的中心 $Z$ 无法扩充为函子 $\mathbf{Grp} \to \mathbf{Grp}$。**
考察二阶循环群 $C_2 = \mathbb{Z}/2\mathbb{Z} = \{0, 1\}$ 与三次对称群 $S_3$。由于 $C_2$ 是阿贝尔群，有 $Z(C_2) = C_2$；而在 $S_3$ 中，任意 $2$-轮换 $(12)$ 与 $(13)$ 不可交换（$(12)(13)=(132)\neq (123)=(13)(12)$），任意 $3$-轮换 $(123)$ 与 $(12)$ 不可交换（$(123)(12)=(13)\neq (23)=(12)(123)$），故 $Z(S_3) = \{e\}$。

构造两条群同态：嵌入 $i : C_2 \hookrightarrow S_3$（令 $i(1) = (12)$）与符号同态 $\operatorname{sgn} : S_3 \twoheadrightarrow C_2$（偶置换映至 $0$，奇置换映至 $1$）。因为 $\operatorname{sgn}(i(1)) = \operatorname{sgn}((12)) = 1$，有 $\operatorname{sgn} \circ i = \mathrm{id}_{C_2}$。

反证：假设存在函子 $Z : \mathbf{Grp} \to \mathbf{Grp}$ 在对象上将每个群 $G$ 映至其中心 $Z(G)$（甚至不假定 $Z(\phi)$ 是 $\phi$ 的限制）。由函子律必有

$$
Z(\operatorname{sgn}) \circ Z(i) = Z(\operatorname{sgn} \circ i) = Z(\mathrm{id}_{C_2}) = \mathrm{id}_{Z(C_2)} = \mathrm{id}_{C_2}.
$$

然而态射 $Z(i) : C_2 \to \{e\}$ 与 $Z(\operatorname{sgn}) : \{e\} \to C_2$ 的复合必经过平凡群 $\{e\}$，故 $Z(\operatorname{sgn}) \circ Z(i)$ 是零同态（将 $1$ 映至 $0$），不可能等于恒等同态 $\mathrm{id}_{C_2}$（将 $1$ 映至 $1$），矛盾。故 $G \mapsto Z(G)$ 无法扩充为函子 $\mathbf{Grp} \to \mathbf{Grp}$。

**(b) 限制到群胚 $\mathbf{Grp}^{\mathrm{iso}}$ 时 $Z : \mathbf{Grp}^{\mathrm{iso}} \to \mathbf{Grp}$ 是函子。**
设 $\phi : G \xrightarrow{\sim} H$ 为群同构。先证 $\phi(Z(G)) \subseteq Z(H)$：任取 $z \in Z(G)$ 与 $h \in H$。因为 $\phi$ 是满射，存在 $g \in G$ 使 $\phi(g) = h$。于是

$$
\phi(z) \cdot h = \phi(z)\phi(g) = \phi(zg) = \phi(gz) = \phi(g)\phi(z) = h \cdot \phi(z),
$$

故 $\phi(z) \in Z(H)$。因此限制映射 $Z(\phi) \coloneqq \phi|_{Z(G)} : Z(G) \to Z(H)$ 良定义且为群同态（甚至也是同构，逆为 $Z(\phi^{-1})$）。

验证函子律：对任意群 $G$，$Z(\mathrm{id}_G) = (\mathrm{id}_G)|_{Z(G)} = \mathrm{id}_{Z(G)}$；对群同构 $\phi : G \xrightarrow{\sim} H$ 与 $\psi : H \xrightarrow{\sim} K$，对一切 $z \in Z(G)$ 有

$$
Z(\psi \circ \phi)(z) = (\psi \circ \phi)(z) = \psi\bigl(\phi(z)\bigr) = \bigl(Z(\psi) \circ Z(\phi)\bigr)(z),
$$

故 $Z(\psi \circ \phi) = Z(\psi) \circ Z(\phi)$。因此 $Z : \mathbf{Grp}^{\mathrm{iso}} \to \mathbf{Grp}$ 确为函子。

**3.2.** **(a) 群同态间的自然变换即共轭。**
将群 $G, H$ 视作单对象范畴 $BG, BH$（唯一对象分别记为 $\bullet_G, \bullet_H$），群同态 $f, g : BG \rightrightarrows BH$ 在对象上均将 $\bullet_G$ 映至 $\bullet_H$。
按定义 3.6，一条自然变换 $\alpha : f \Rightarrow g$ 由唯一一个分量 $\alpha_{\bullet_G} : \bullet_H \to \bullet_H$ 给出，即群 $H$ 中的单个元素 $h \coloneqq \alpha_{\bullet_G} \in H$。自然性要求对 $BG$ 中任意态射 $x : \bullet_G \to \bullet_G$（即任意 $x \in G$），自然性方块

$$
g(x) \circ \alpha_{\bullet_G} = \alpha_{\bullet_G} \circ f(x)
$$

在 $BH$ 中交换，写成群乘法即 $g(x) \cdot h = h \cdot f(x)$。因 $H$ 为群，$h$ 有逆元 $h^{-1}$，两端右乘 $h^{-1}$ 即等价于

$$
g(x) = h \cdot f(x) \cdot h^{-1} \qquad (\forall x \in G).
$$

因此，自然变换 $\alpha : f \Rightarrow g$ 一一对应于满足 $g(x) = h f(x) h^{-1}$（$\forall x \in G$）的共轭元素 $h \in H$（且因 $h$ 在 $BH$ 中可逆，每条此类自然变换皆为自然同构）。

**(b) 偏序集保序映射间的自然变换即逐点序关系。**
将偏序集 $(P, \le)$ 与 $(Q, \le)$ 视作瘦范畴。对保序映射 $f, g : (P, \le) \rightrightarrows (Q, \le)$，自然变换 $\alpha : f \Rightarrow g$ 需为每个 $p \in P$ 指定 $(Q, \le)$ 中的一条态射 $\alpha_p : f(p) \to g(p)$。

- 在瘦范畴 $(Q, \le)$ 中，从 $f(p)$ 到 $g(p)$ 的态射存在当且仅当 $f(p) \le g(p)$，且若存在则**唯一**。
- 若对所有 $p \in P$ 均有 $f(p) \le g(p)$，从而得到唯一一族分量 $(\alpha_p)_{p \in P}$，则对任意 $p \le p'$，自然性方块在瘦范畴 $(Q, \le)$ 中具有共同起点 $f(p)$ 与共同终点 $g(p')$，由习题 1.1(b) 知瘦范畴中一切图皆交换，自然性自动成立。

故从 $f$ 到 $g$ 的自然变换至多有一条，且存在当且仅当对所有 $p \in P$ 均有 $f(p) \le g(p)$。

**3.3.** **(a) 全忠实函子反映并（在对象层面）创造同构。**
设 $F : \mathcal{C} \to \mathcal{D}$ 全忠实。

1. **反映同构**：设 $f : X \to Y$ 为 $\mathcal{C}$ 中态射且 $Ff : FX \to FY$ 是 $\mathcal{D}$ 中的同构，记其逆为 $k : FY \to FX$（满足 $k \circ Ff = \mathrm{id}_{FX}$ 与 $Ff \circ k = \mathrm{id}_{FY}$）。由 $F$ 满，存在态射 $g : Y \to X$ 使 $Fg = k$。于是
  
$$
\begin{aligned}
F(g \circ f) &= Fg \circ Ff = k \circ Ff = \mathrm{id}_{FX} = F(\mathrm{id}_X), \\
    F(f \circ g) &= Ff \circ Fg = Ff \circ k = \mathrm{id}_{FY} = F(\mathrm{id}_Y).
\end{aligned}
$$

  由 $F$ 忠实，立得 $g \circ f = \mathrm{id}_X$ 且 $f \circ g = \mathrm{id}_Y$，故 $f$ 是 $\mathcal{C}$ 中的同构。
2. **对象层面创造同构**：设 $FX \cong FY$，取同构 $u : FX \xrightarrow{\sim} FY$。由 $F$ 满，存在 $f : X \to Y$ 使 $Ff = u$。既然 $Ff = u$ 是同构，由 (1) 立知 $f : X \xrightarrow{\sim} Y$ 是 $\mathcal{C}$ 中的同构，故 $X \cong Y$（且因 $F$ 忠实，提升 $f$ 唯一）。

**(b) 反例构造。**

- **忠实但不满的函子未必反映同构**：取遗忘函子 $U : \mathbf{Top} \to \mathbf{Set}$。连续映射由其底层函数完全决定，故 $U$ 忠实；但并非所有集合函数都连续，故 $U$ 不满。在二元集 $S = \{0, 1\}$ 上分别赋予离散拓扑（记为 $S_{\mathrm{disc}}$）与平庸拓扑（记为 $S_{\mathrm{indisc}}$），考虑恒等映射 $f : S_{\mathrm{disc}} \to S_{\mathrm{indisc}},\; x \mapsto x$。显然 $f$ 连续，且 $U(f) = \mathrm{id}_S$ 是 $\mathbf{Set}$ 中的双射（同构）；但 $f$ 在 $\mathbf{Top}$ 中不是同胚（逆映射不连续，因开集 $\{0\} \subseteq S_{\mathrm{disc}}$ 在 $S_{\mathrm{indisc}}$ 中非开）。故 $U$ 不反映同构。
- **满但不忠实的函子未必反映同构**：设 $M = (\{1, 0\}, \cdot, 1)$ 为二元乘法幺半群（$1\cdot x = x\cdot 1 = x,\; 0\cdot 0 = 0$），视作单对象范畴 $BM$；令 $\mathbf{1} = (\bullet)$ 为终范畴，考察唯一函子 $F : BM \to \mathbf{1}$（将唯一对象映至 $\bullet$，将 $0, 1$ 皆映至 $\mathrm{id}_\bullet$）。
  
- $F$ 是**满的**：两范畴均只有一个对象，唯一的态射集映射 $F_{\bullet,\bullet} : \{1, 0\} \to \{\mathrm{id}_\bullet\}$ 是满射；
- $F$ **不忠实**：$F(0) = \mathrm{id}_\bullet = F(1)$ 但 $0 \neq 1$；
- $F$ **不反映同构**：态射 $0 : \bullet \to \bullet$ 在 $BM$ 中不是同构（无元素 $x \in M$ 使 $0\cdot x = 1$），然而 $F(0) = \mathrm{id}_\bullet$ 在 $\mathbf{1}$ 中却是同构。

**3.4.** **(a) 函子范畴的对偶同构 $[\mathcal{A}^{\mathrm{op}}, \mathcal{B}^{\mathrm{op}}] \cong [\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$。**
构造函子 $\Phi : [\mathcal{A}, \mathcal{B}]^{\mathrm{op}} \to [\mathcal{A}^{\mathrm{op}}, \mathcal{B}^{\mathrm{op}}]$ 如下：

1. **对象作用**：对每个对象 $F \in [\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$（即函子 $F : \mathcal{A} \to \mathcal{B}$），定义对偶函子 $F^{\mathrm{op}} : \mathcal{A}^{\mathrm{op}} \to \mathcal{B}^{\mathrm{op}}$ 为 $F^{\mathrm{op}}(A) \coloneqq F(A)$ 与 $F^{\mathrm{op}}(f^{\mathrm{op}}) \coloneqq (Ff)^{\mathrm{op}}$（对 $f : A \to A'$）。验证函子律：$F^{\mathrm{op}}((\mathrm{id}_A)^{\mathrm{op}}) = (F\mathrm{id}_A)^{\mathrm{op}} = (\mathrm{id}_{FA})^{\mathrm{op}}$，且对可复合的 $g^{\mathrm{op}} : A'' \to A'$、$f^{\mathrm{op}} : A' \to A$ 有
  
$$
\begin{aligned}
F^{\mathrm{op}}(f^{\mathrm{op}} \circ_{\mathcal{A}^{\mathrm{op}}} g^{\mathrm{op}})
    &= F^{\mathrm{op}}\bigl((g \circ f)^{\mathrm{op}}\bigr) = (Fg \circ Ff)^{\mathrm{op}} \\
    &= (Ff)^{\mathrm{op}} \circ_{\mathcal{B}^{\mathrm{op}}} (Fg)^{\mathrm{op}} = F^{\mathrm{op}}(f^{\mathrm{op}}) \circ_{\mathcal{B}^{\mathrm{op}}} F^{\mathrm{op}}(g^{\mathrm{op}}).
\end{aligned}
$$

  令 $\Phi(F) \coloneqq F^{\mathrm{op}}$。
2. **态射作用**：一条 $[\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$ 中从 $G$ 到 $F$ 的态射 $\alpha^{\mathrm{op}}$，对应于 $[\mathcal{A}, \mathcal{B}]$ 中的自然变换 $\alpha : F \Rightarrow G$（分量 $\alpha_A : FA \to GA$）。定义 $\Phi(\alpha^{\mathrm{op}}) : G^{\mathrm{op}} \Rightarrow F^{\mathrm{op}}$ 的分量为 $\Phi(\alpha^{\mathrm{op}})_A \coloneqq (\alpha_A)^{\mathrm{op}} : G^{\mathrm{op}}(A) \to F^{\mathrm{op}}(A)$。验证自然性：对 $\mathcal{A}^{\mathrm{op}}$ 中任意 $f^{\mathrm{op}} : A' \to A$（即 $\mathcal{A}$ 中 $f : A \to A'$），由 $\alpha$ 在 $[\mathcal{A}, \mathcal{B}]$ 中的自然性 $\alpha_{A'} \circ Ff = Gf \circ \alpha_A$ 立即推出
  
$$
\begin{aligned}
F^{\mathrm{op}}(f^{\mathrm{op}}) \circ_{\mathcal{B}^{\mathrm{op}}} (\alpha_{A'})^{\mathrm{op}}
      &= (\alpha_{A'} \circ Ff)^{\mathrm{op}} \\
      &= (Gf \circ \alpha_A)^{\mathrm{op}} = (\alpha_A)^{\mathrm{op}} \circ_{\mathcal{B}^{\mathrm{op}}} G^{\mathrm{op}}(f^{\mathrm{op}}),
\end{aligned}
$$

  故 $\Phi(\alpha^{\mathrm{op}})$ 是合法自然变换。
3. **验证 $\Phi$ 是范畴同构**：显然 $\Phi((\mathrm{id}_F)^{\mathrm{op}}) = \mathrm{id}_{F^{\mathrm{op}}}$。对 $[\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$ 中可复合的 $H \xrightarrow{\beta^{\mathrm{op}}} G \xrightarrow{\alpha^{\mathrm{op}}} F$（对应 $F \xRightarrow{\alpha} G \xRightarrow{\beta} H$），逐分量计算
  
$$
\begin{aligned}
\Phi(\alpha^{\mathrm{op}} \circ_{[\mathcal{A},\mathcal{B}]^{\mathrm{op}}} \beta^{\mathrm{op}})_A
    &= \Phi\bigl((\beta \circ \alpha)^{\mathrm{op}}\bigr)_A = (\beta_A \circ \alpha_A)^{\mathrm{op}} \\
    &= (\alpha_A)^{\mathrm{op}} \circ_{\mathcal{B}^{\mathrm{op}}} (\beta_A)^{\mathrm{op}} = \bigl(\Phi(\alpha^{\mathrm{op}}) \circ \Phi(\beta^{\mathrm{op}})\bigr)_A.
\end{aligned}
$$

  因此 $\Phi$ 是函子。对称地，由于 $(\mathcal{A}^{\mathrm{op}})^{\mathrm{op}} = \mathcal{A}$ 与 $(\mathcal{B}^{\mathrm{op}})^{\mathrm{op}} = \mathcal{B}$，反向函子 $\Psi : [\mathcal{A}^{\mathrm{op}}, \mathcal{B}^{\mathrm{op}}] \to [\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$（送 $H \mapsto H^{\mathrm{op}}$、$\gamma \mapsto (\gamma^{\mathrm{op}})^{\mathrm{op}}$）逐对象逐态射与 $\Phi$ 严格互逆，即 $\Psi \circ \Phi = \mathrm{id}$ 且 $\Phi \circ \Psi = \mathrm{id}$。故 $[\mathcal{A}^{\mathrm{op}}, \mathcal{B}^{\mathrm{op}}] \cong [\mathcal{A}, \mathcal{B}]^{\mathrm{op}}$。

**(b) $\mathrm{id}_{\mathbf{Set}}$ 与 $(-)_+$ 之间的自然变换。**
回忆 $X_+ = X \sqcup \{*\}$，对函数 $f : X \to Y$ 有 $f_+(x) = f(x)$（$x \in X$）且 $f_+(*) = *$。

- **自然变换 $\alpha : \mathrm{id}_{\mathbf{Set}} \Rightarrow (-)_+$ 恰好有 2 条**：
  
1. 典范嵌入 $\iota_X : X \to X_+,\; x \mapsto x$；
2. 常基点变换 $\kappa_X : X \to X_+,\; x \mapsto *$。

  *验证*：易验 $\iota$ 与 $\kappa$ 均满足自然性方块（$f_+(\iota_X(x)) = f(x) = \iota_Y(f(x))$ 且 $f_+(\kappa_X(x)) = * = \kappa_Y(f(x))$）。反过来，设 $\alpha : \mathrm{id}_{\mathbf{Set}} \Rightarrow (-)_+$ 为任意自然变换。考察单点集 $1 = \{\bullet\}$ 处的分量 $\alpha_1 : \{\bullet\} \to \{\bullet, *\}$，其取值 $\alpha_1(\bullet)$ 仅有两类可能：对任意集合 $X$ 与任意元素 $x \in X$，考虑常值映射 $\hat{x} : 1 \to X,\; \bullet \mapsto x$。由 $\alpha$ 关于 $\hat{x}$ 的自然性方块 $\alpha_X \circ \hat{x} = \hat{x}_+ \circ \alpha_1$，在 $\bullet$ 处求值即得
  
$$
\alpha_X(x) = (\alpha_X \circ \hat{x})(\bullet) = \hat{x}_+\bigl(\alpha_1(\bullet)\bigr).
$$

  若 $\alpha_1(\bullet) = \bullet$，则 $\alpha_X(x) = \hat{x}_+(\bullet) = x = \iota_X(x)$，即 $\alpha = \iota$；若 $\alpha_1(\bullet) = *$，则 $\alpha_X(x) = \hat{x}_+(*) = * = \kappa_X(x)$，即 $\alpha = \kappa$。因此仅有这 2 条自然变换。
- **反方向 $(-)_+ \Rightarrow \mathrm{id}_{\mathbf{Set}}$ 不存在任何自然变换**：
  反证，若存在自然变换 $\beta : (-)_+ \Rightarrow \mathrm{id}_{\mathbf{Set}}$，则其在空集 $\emptyset$ 处的分量必须是一个函数
  
$$
\beta_\emptyset : \emptyset_+ = \{*\} \longrightarrow \emptyset.
$$

  但从非空单点集 $\{*\}$ 到空集 $\emptyset$ 不存在任何函数，矛盾。故此类自然变换不存在。

**3.5.** **(a) 双函子与相容单变元函子族的等价性。**

- **（从双函子到两族单变元函子）**设 $F : \mathcal{A} \times \mathcal{B} \to \mathcal{C}$ 为双函子。
  对每个 $A \in \mathcal{A}$，定义 $F^A : \mathcal{B} \to \mathcal{C}$ 为 $F^A(B) \coloneqq F(A, B)$、$F^A(g) \coloneqq F(\mathrm{id}_A, g)$；因 $F^A(\mathrm{id}_B) = F(\mathrm{id}_A, \mathrm{id}_B) = \mathrm{id}_{F(A,B)}$ 且 $F^A(g' \circ g) = F(\mathrm{id}_A \circ \mathrm{id}_A, g' \circ g) = F(\mathrm{id}_A, g') \circ F(\mathrm{id}_A, g) = F^A(g') \circ F^A(g)$，故 $F^A$ 是函子。对称地，对每个 $B \in \mathcal{B}$ 定义 $F_B(A) \coloneqq F(A, B)$、$F_B(f) \coloneqq F(f, \mathrm{id}_B)$，同理为函子。显然 $F^A(B) = F(A, B) = F_B(A)$；对任意 $f : A \to A'$ 与 $g : B \to B'$，由 $\mathcal{A} \times \mathcal{B}$ 中的恒等式 $(\mathrm{id}_{A'}, g) \circ (f, \mathrm{id}_B) = (f, g) = (f, \mathrm{id}_{B'}) \circ (\mathrm{id}_A, g)$ 施加函子 $F$，立得
  
$$
F^{A'}(g) \circ F_B(f) = F(f, g) = F_{B'}(f) \circ F^A(g).
$$
- **（从两族单变元函子重建双函子）**反之，给定满足 $F^A(B) = F_B(A)$ 与上述交换关系的两族函子 $(F^A), (F_B)$。定义 $F(A, B) \coloneqq F^A(B) = F_B(A)$，对态射 $(f, g) : (A, B) \to (A', B')$ 定义
  
$$
F(f, g) \coloneqq F^{A'}(g) \circ F_B(f) = F_{B'}(f) \circ F^A(g).
$$

  检验函子律：$F(\mathrm{id}_A, \mathrm{id}_B) = F^A(\mathrm{id}_B) \circ F_B(\mathrm{id}_A) = \mathrm{id}_{F^A(B)} \circ \mathrm{id}_{F_B(A)} = \mathrm{id}_{F(A,B)}$；对可复合的 $(f, g) : (A, B) \to (A', B')$ 与 $(f', g') : (A', B') \to (A'', B'')$，利用中间项的交换关系与单变元函子律计算：
  
$$
\begin{aligned}
F(f', g') \circ F(f, g)
    &= F^{A''}(g') \circ \bigl(F_{B'}(f') \circ F^{A'}(g)\bigr) \circ F_B(f) \\
    &= F^{A''}(g') \circ \bigl(F^{A''}(g) \circ F_B(f')\bigr) \circ F_B(f) \\
    &= F^{A''}(g' \circ g) \circ F_B(f' \circ f)
     = F\bigl((f', g') \circ (f, g)\bigr).
\end{aligned}
$$

  故 $F : \mathcal{A} \times \mathcal{B} \to \mathcal{C}$ 确为双函子。
- **（严格互逆）**从双函子 $F$ 提取 $(F^A, F_B)$ 再重建恰得 $F^{A'}(g) \circ F_B(f) = F(f, g)$；从 $(F^A, F_B)$ 构造 $F$ 再提取恰得 $F(\mathrm{id}_A, g) = F^A(g) \circ \mathrm{id} = F^A(g)$ 与 $F(f, \mathrm{id}_B) = \mathrm{id} \circ F_B(f) = F_B(f)$。两者严格一一对应。

**(b) 自然变换即函子 $\mathcal{C} \times \mathbf{2} \to \mathcal{D}$。**
记箭头范畴 $\mathbf{2} = (0 \xrightarrow{\tau} 1)$（仅含对象 $0, 1$，恒等态射 $\mathrm{id}_0, \mathrm{id}_1$ 与唯一非恒等态射 $\tau : 0 \to 1$）。直接对 $\mathcal{C} \times \mathbf{2}$ 应用 (a)：给出满足 $H(-, 0) = F$ 与 $H(-, 1) = G$ 的双函子 $H : \mathcal{C} \times \mathbf{2} \to \mathcal{D}$，精确等价于给出：

1. 两个固定 $\mathbf{2}$-对象的函子 $H_0 = F$ 与 $H_1 = G$；
2. 对每个 $c \in \mathcal{C}$，一个函子 $H^c : \mathbf{2} \to \mathcal{D}$ 满足 $H^c(0) = Fc$ 与 $H^c(1) = Gc$。因 $\mathbf{2}$ 仅有唯一非恒等态射 $\tau : 0 \to 1$ 且无非平凡复合关系，给出 $H^c$ 精确等价于指定一条态射 $\alpha_c \coloneqq H^c(\tau) : Fc \to Gc$；
3. 相容交换关系 $H^{c'}(u) \circ H_i(f) = H_j(f) \circ H^c(u)$（对一切 $f : c \to c'$ 与 $u : i \to j$）。当 $u = \mathrm{id}_0$ 或 $\mathrm{id}_1$ 时该式退化为 $\mathrm{id} \circ Ff = Ff \circ \mathrm{id}$ 与 $\mathrm{id} \circ Gf = Gf \circ \mathrm{id}$（自动成立）；当 $u = \tau : 0 \to 1$ 时该式化为
  
$$
H^{c'}(\tau) \circ H_0(f) = H_1(f) \circ H^c(\tau), \qquad \text{即} \qquad \alpha_{c'} \circ Ff = Gf \circ \alpha_c,
$$

  这恰恰是自然变换 $\alpha : F \Rightarrow G$ 的自然性方块。

因此，$H \mapsto \alpha$（$\alpha_c = H(\mathrm{id}_c, \tau)$）与 $\alpha \mapsto H$（$H(f, \mathrm{id}_0)=Ff,\; H(f, \mathrm{id}_1)=Gf,\; H(f, \tau)=Gf \circ \alpha_c = \alpha_{c'} \circ Ff$）构成严格一一对应。

**3.6.** **(a) 伪造的 `Maybe` 实例违背保恒等律。**
若定义 `fmap _ _ = Nothing`，则它违背**第一条函子律（保恒等律 `fmap id = id`）**：对任意值 `Just x`，

$$
\texttt{fmap id (Just x)} = \texttt{Nothing} \neq \texttt{Just x} = \texttt{id (Just x)}.
$$

（注：它反而满足第二条保复合律，因为 `fmap (g . f) m = Nothing = fmap g (fmap f m)`，足见两条函子律必须同时检验。）

**(b) `Reader r` 与递归 `List` 的函子律证明。**

- **`Reader r`**（回忆 `fmap f (Reader g) = Reader (f . g)`）：
  
1. *保恒等*：对任意 `Reader g`，利用函数左单位律 `id . g = g` 得
    
$$
\begin{aligned}
\texttt{fmap id (Reader g)}
      &= \texttt{Reader (id . g)} \\
      &= \texttt{Reader g} = \texttt{id (Reader g)}.
\end{aligned}
$$
2. *保复合*：对任意函数 $f : a \to b,\; h : b \to c$ 与 `Reader g`，利用函数复合结合律得
    
$$
\begin{aligned}
&\texttt{fmap (h . f) (Reader g)} \\
      &\quad= \texttt{Reader ((h . f) . g)} \\
      &\quad= \texttt{Reader (h . (f . g))} \\
      &\quad= \texttt{fmap h (Reader (f . g))} \\
      &\quad= \texttt{(fmap h . fmap f) (Reader g)}.
\end{aligned}
$$
- **递归列表 `data List a = Nil | Cons a (List a)`**（`fmap _ Nil = Nil`，`fmap f (Cons x xs) = Cons (f x) (fmap f xs)`），对有限列表施以结构归纳：
  
1. *保恒等*：基础情形 `fmap id Nil = Nil = id Nil`。归纳步骤假设 `fmap id xs = xs`，则
    
$$
\begin{aligned}
\texttt{fmap id (Cons x xs)}
      &= \texttt{Cons (id x) (fmap id xs)} \\
      &= \texttt{Cons x xs} = \texttt{id (Cons x xs)}.
\end{aligned}
$$
2. *保复合*：基础情形 `fmap (g . f) Nil = Nil = fmap g Nil = fmap g (fmap f Nil)`。归纳步骤假设 `fmap (g . f) xs = fmap g (fmap f xs)`，则
    
$$
\begin{aligned}
&\texttt{fmap (g . f) (Cons x xs)} \\
      &\quad= \texttt{Cons ((g . f) x) (fmap (g . f) xs)} \\
      &\quad= \texttt{Cons (g (f x)) (fmap g (fmap f xs))} \\
      &\quad= \texttt{fmap g (Cons (f x) (fmap f xs))} \\
      &\quad= \texttt{fmap g (fmap f (Cons x xs))}.
\end{aligned}
$$

**(c) `PreList` 的 `Bifunctor` 实例与 `safeHead` 自然性测试。**
下面给出 Haskell 的 `Bifunctor PreList` 实例以及 TypeScript 中的完整镜像与自动化测试：

```haskell
data PreList a b = Nil | Cons a b deriving (Eq, Show)

class Bifunctor f where
  bimap :: (a -> c) -> (b -> d) -> f a b -> f c d

instance Bifunctor PreList where
  bimap _ _ Nil        = Nil
  bimap f g (Cons a b) = Cons (f a) (g b)
```

```typescript
// TypeScript: PreList 的 Bifunctor 实现与 safeHead 自然性测试
type PreList<A, B> =
  | { readonly tag: "nil" }
  | { readonly tag: "cons"; readonly head: A; readonly tail: B };

const bimapPreList =
  <A, B, C, D>(f: (a: A) => C, g: (b: B) => D) =>
  (p: PreList<A, B>): PreList<C, D> =>
    p.tag === "nil"
      ? { tag: "nil" }
      : { tag: "cons", head: f(p.head), tail: g(p.tail) };

type Maybe<A> =
  | { readonly tag: "nothing" }
  | { readonly tag: "just"; readonly value: A };

const mapMaybe = <A, B>(f: (a: A) => B) => (m: Maybe<A>): Maybe<B> =>
  m.tag === "nothing" ? { tag: "nothing" } : { tag: "just", value: f(m.value) };

const safeHead = <A>(xs: readonly A[]): Maybe<A> =>
  xs.length === 0 ? { tag: "nothing" } : { tag: "just", value: xs[0] };

// 检验自然性方程: mapMaybe(f)(safeHead(xs)) === safeHead(xs.map(f))
function assertNaturality<A, B>(xs: readonly A[], f: (a: A) => B): void {
  const lhs = mapMaybe(f)(safeHead(xs));
  const rhs = safeHead(xs.map(f));
  if (JSON.stringify(lhs) !== JSON.stringify(rhs)) {
    throw new Error("safeHead naturality check failed");
  }
}

for (const sample of [[], [7], [1, 2, 3], [-5, 0, 9]]) {
  assertNaturality(sample, (n) => n * 2 + 1);
  assertNaturality(sample, (n) => `val=${n}`);
}
```

## 第 4 章

**4.1.** **(a) 素数阶元素函子 $U_p \cong \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, -)$。**
因为 $p$ 为素数，群 $G$ 中元素 $g$ 的阶为 $1$ 或 $p$ 当且仅当其阶整除 $p$，即精确等价于 $g^p = e_G$。因此 $U_p(G) = \{g \in G \mid g^p = e_G\}$。

- **在群同态上的定义**：对任意群同态 $\phi : G \to H$ 与 $g \in U_p(G)$，有 $\bigl(\phi(g)\bigr)^p = \phi(g^p) = \phi(e_G) = e_H$，故 $\phi(g) \in U_p(H)$。于是定义 $U_p(\phi) : U_p(G) \to U_p(H),\; g \mapsto \phi(g)$。显然 $U_p(\mathrm{id}_G) = \mathrm{id}_{U_p(G)}$ 且 $U_p(\psi \circ \phi) = U_p(\psi) \circ U_p(\phi)$，故 $U_p : \mathbf{Grp} \to \mathbf{Set}$ 是良定义协变函子。
- **构造自然同构 $\alpha : \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, -) \xrightarrow{\sim} U_p$**：记 $\mathbb{Z}/p\mathbb{Z}$ 的标准生成元为 $\bar{1}$。对每个群 $G$，定义
  
$$
\alpha_G : \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, G) \longrightarrow U_p(G), \qquad \theta \longmapsto \theta(\bar{1}).
$$

  因在 $\mathbb{Z}/p\mathbb{Z}$ 中 $p \cdot \bar{1} = \bar{0}$，故 $\theta(\bar{1})^p = \theta(p \cdot \bar{1}) = \theta(\bar{0}) = e_G$，即 $\theta(\bar{1}) \in U_p(G)$，$\alpha_G$ 良定义。
  
1. *双射性*：反方向给定 $g \in U_p(G)$（即 $g^p = e_G$），定义 $\beta_G(g) : \mathbb{Z}/p\mathbb{Z} \to G,\; \bar{k} \mapsto g^k$。若 $\bar{k} = \bar{m}$，则 $k = m + qp$（$q \in \mathbb{Z}$），故 $g^k = g^m (g^p)^q = g^m e_G^q = g^m$，映射良定义，且 $\beta_G(g)(\bar{k} + \bar{m}) = g^{k+m} = g^k g^m$，确为群同态。直接验证：$\alpha_G(\beta_G(g)) = g^1 = g$；对任意同态 $\theta : \mathbb{Z}/p\mathbb{Z} \to G$ 与 $\bar{k} \in \mathbb{Z}/p\mathbb{Z}$，$\beta_G(\alpha_G(\theta))(\bar{k}) = \theta(\bar{1})^k = \theta(k \cdot \bar{1}) = \theta(\bar{k})$。故 $\alpha_G$ 与 $\beta_G$ 互为逆映射。
2. *自然性*：对任意群同态 $\phi : G \to H$ 与 $\theta \in \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, G)$，
    
$$
\begin{aligned}
\bigl(U_p(\phi) \circ \alpha_G\bigr)(\theta)
        &= \phi\bigl(\theta(\bar{1})\bigr) = (\phi \circ \theta)(\bar{1}) \\
        &= \alpha_H(\phi \circ \theta) = \bigl(\alpha_H \circ \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, \phi)\bigr)(\theta).
\end{aligned}
$$

  因此 $U_p \cong \mathbf{Grp}(\mathbb{Z}/p\mathbb{Z}, -)$（泛元素恰为 $\bar{1} \in U_p(\mathbb{Z}/p\mathbb{Z})$）。

**(b) Sierpinski 空间表示开集函子 $\mathcal{O} \cong \mathbf{Top}(-, S)$。**
记逆变开集函子 $\mathcal{O} : \mathbf{Top}^{\mathrm{op}} \to \mathbf{Set}$ 将空间 $X$ 映至其开集族 $\mathcal{O}(X)$，将连续映射 $g : X' \to X$ 映至原像映射 $g^{-1} : \mathcal{O}(X) \to \mathcal{O}(X')$。对每个拓扑空间 $X$，定义

$$
\alpha_X : \mathbf{Top}(X, S) \longrightarrow \mathcal{O}(X), \qquad f \longmapsto f^{-1}(\{1\}).
$$

因 $\{1\}$ 是 $S$ 的开集且 $f$ 连续，故 $f^{-1}(\{1\}) \in \mathcal{O}(X)$。

1. *双射性*：给定开集 $U \in \mathcal{O}(X)$，定义特征映射 $\chi_U : X \to S$ 为 $x \in U$ 时取 $1$、$x \notin U$ 时取 $0$。检验连续性：$S$ 的全部开集 $\emptyset, \{1\}, S$ 在 $\chi_U$ 下的原像依次为 $\emptyset, U, X$，全为 $X$ 的开集，故 $\chi_U \in \mathbf{Top}(X, S)$。显然 $\alpha_X(\chi_U) = \chi_U^{-1}(\{1\}) = U$；反之对任意 $f \in \mathbf{Top}(X, S)$，因 $f$ 仅取值于 $\{0, 1\}$，有 $\chi_{f^{-1}(\{1\})}(x) = 1 \iff f(x) = 1$，即 $\chi_{\alpha_X(f)} = f$。故 $\alpha_X$ 为双射。
2. *自然性*：对任意连续映射 $g : X' \to X$ 与 $f \in \mathbf{Top}(X, S)$，
  
$$
\begin{aligned}
\bigl(\mathcal{O}(g) \circ \alpha_X\bigr)(f)
      &= g^{-1}\bigl(f^{-1}(\{1\})\bigr) = (f \circ g)^{-1}(\{1\}) \\
      &= \alpha_{X'}(f \circ g) = \bigl(\alpha_{X'} \circ \mathbf{Top}(g, S)\bigr)(f).
\end{aligned}
$$

由此得自然同构 $\mathbf{Top}(-, S) \cong \mathcal{O}$（泛元素为开集 $\{1\} \in \mathcal{O}(S)$）。

**4.2.** 将幺半群 $(M, \cdot, 1)$ 视作单对象范畴 $BM$（唯一对象 $\bullet$，态射集 $BM(\bullet, \bullet) = M$，复合 $m_2 \circ m_1 = m_2 m_1$，恒等态射 $\mathrm{id}_\bullet = 1$）。一个逆变预层 $X : (BM)^{\mathrm{op}} \to \mathbf{Set}$ 确定底层集合 $X \coloneqq X(\bullet)$ 与作用 $x \cdot m \coloneqq X(m)(x)$；逆变函子律 $X(1) = \mathrm{id}_X$ 与 $X(m_2 \circ m_1) = X(m_1) \circ X(m_2)$ 精确翻译为右 $M$-作用公理：

$$
x \cdot 1 = x, \qquad x \cdot (m_2 m_1) = X(m_1)\bigl(X(m_2)(x)\bigr) = (x \cdot m_2) \cdot m_1.
$$

**(a) 唯一可表预层 $H_\bullet$ 即右正则表示。**
唯一对象 $\bullet$ 对应的逆变可表预层 $H_\bullet = BM(-, \bullet) : (BM)^{\mathrm{op}} \to \mathbf{Set}$ 的底层集合为 $H_\bullet(\bullet) = BM(\bullet, \bullet) = M$。对任意态射 $m : \bullet \to \bullet$（即 $m \in M$），$H_\bullet(m) : M \to M$ 由前复合给出：

$$
H_\bullet(m)(x) = x \circ m = x m \qquad (\forall x \in M).
$$

这正是 $M$ 以右乘 $x \cdot m = xm$ 作用在自身上的右正则表示。

**(b) 等变映射的唯一确定与单对象情形米田引理。**
设 $X : (BM)^{\mathrm{op}} \to \mathbf{Set}$ 为任意右 $M$-集合。自然变换 $\alpha : H_\bullet \Rightarrow X$ 由单个分量 $\alpha_\bullet : M \to X$ 组成，其自然性方块要求对一切 $m \in M$ 有 $X(m) \circ \alpha_\bullet = \alpha_\bullet \circ H_\bullet(m)$，即

$$
\alpha_\bullet(y) \cdot m = \alpha_\bullet(y m) \qquad (\forall y, m \in M),
$$

这恰好是**右 $M$-等变映射**的定义。现固定元素 $x \in X$：

- **唯一性**：若右 $M$-等变映射 $\alpha : M \to X$ 满足 $\alpha(1) = x$，则对任意 $m \in M$ 必有
  
$$
\alpha(m) = \alpha(1 \cdot m) = \alpha(1) \cdot m = x \cdot m.
$$
- **存在性**：直接定义 $\alpha_x : M \to X,\; \alpha_x(m) \coloneqq x \cdot m$。由单位律有 $\alpha_x(1) = x \cdot 1 = x$；由右作用结合律，对一切 $y, m \in M$ 有
  
$$
\alpha_x(ym) = x \cdot (ym) = (x \cdot y) \cdot m = \alpha_x(y) \cdot m,
$$

  故 $\alpha_x$ 是右 $M$-等变映射。

由此，映射 $\Phi : [(BM)^{\mathrm{op}}, \mathbf{Set}](H_\bullet, X) \to X(\bullet),\; \alpha \mapsto \alpha_\bullet(1)$ 与 $\Psi : X(\bullet) \to [(BM)^{\mathrm{op}}, \mathbf{Set}](H_\bullet, X),\; x \mapsto \alpha_x$ 严格互逆，即得单对象范畴情形的米田双射 $[(BM)^{\mathrm{op}}, \mathbf{Set}](H_\bullet, X) \cong X(\bullet)$。进一步，对任意等变映射 $\theta : X \to X'$ 有 $\Phi(\theta \circ \alpha) = \theta(\alpha_\bullet(1)) = \theta(\Phi(\alpha))$，且对任意 $m \in M$（诱导出 $H_m : H_\bullet \Rightarrow H_\bullet,\; y \mapsto my$）有 $\Phi(\alpha \circ H_m) = \alpha_\bullet(m \cdot 1) = \alpha_\bullet(1) \cdot m = X(m)(\Phi(\alpha))$，从而双边自然性一并得证。

**4.3.** **(a) 协变可表函子保持单态射及不可表反例。**
设协变函子 $F : \mathcal{C} \to \mathbf{Set}$ 可表，即存在对象 $A \in \mathcal{C}$ 与自然同构 $\alpha : \mathcal{C}(A, -) \xrightarrow{\sim} F$。设 $m : X \to Y$ 为 $\mathcal{C}$ 中的单态射。

1. 首先验证 $\mathcal{C}(A, m) = m_* : \mathcal{C}(A, X) \to \mathcal{C}(A, Y)$ 是单射：若 $h, k \in \mathcal{C}(A, X)$ 满足 $m_*(h) = m_*(k)$，即 $m \circ h = m \circ k$，按单态射定义立得 $h = k$。
2. 由 $\alpha$ 关于态射 $m$ 的自然性方块 $Fm \circ \alpha_X = \alpha_Y \circ m_*$，解得 $Fm = \alpha_Y \circ m_* \circ \alpha_X^{-1}$。因为 $\alpha_X^{-1}$、$m_*$、$\alpha_Y$ 全都是单射，它们的复合 $Fm : FX \to FY$ 必为单射。

**非可表协变函子反例**：考察道路连通分支函子 $\pi_0 : \mathbf{Top} \to \mathbf{Set}$。取离散二元空间 $X = \{0, 1\}$、闭区间 $Y = [0, 1]$ 及端点嵌入 $m : \{0, 1\} \hookrightarrow [0, 1]$。显然 $m$ 是连续单射，因而是 $\mathbf{Top}$ 中的单态射。然而 $|\pi_0(\{0, 1\})| = 2$（两个孤立分支），而 $[0, 1]$ 道路连通故 $|\pi_0([0, 1])| = 1$。任何从 $2$ 元集到 $1$ 元集的映射都不可能是单射，故 $\pi_0(m)$ 非单射。由逆否命题，立知 $\pi_0 : \mathbf{Top} \to \mathbf{Set}$ 不可表。

**(b) 逆变幂集函子 $\mathcal{P} : \mathbf{Set}^{\mathrm{op}} \to \mathbf{Set}$ 的全部自然自同态。**
由例 4.3，$\mathcal{P}$ 由二元集 $\Omega = \{\top, \bot\}$ 表示，自然同构 $\phi : \mathbf{Set}(-, \Omega) \xrightarrow{\sim} \mathcal{P}$ 为 $\phi_A(\chi) = \chi^{-1}(\{\top\})$，其逆将子集 $S \subseteq A$ 映至特征函数 $\chi_S : A \to \Omega$（$a \in S$ 时取 $\top$，$a \notin S$ 时取 $\bot$）。应用米田引理（定理 4.5）：

$$
[\mathbf{Set}^{\mathrm{op}}, \mathbf{Set}](\mathcal{P}, \mathcal{P}) \;\cong\; [\mathbf{Set}^{\mathrm{op}}, \mathbf{Set}]\bigl(\mathbf{Set}(-, \Omega),\, \mathcal{P}\bigr) \;\cong\; \mathcal{P}(\Omega).
$$

由于 $|\mathcal{P}(\Omega)| = 2^2 = 4$，自然自同态恰好共有 $4$ 个。按米田引理的显式重构公式，给定子集 $T \in \mathcal{P}(\Omega)$，其对应的自然自同态 $\alpha^T : \mathcal{P} \Rightarrow \mathcal{P}$ 在任意集合 $A$ 与子集 $S \subseteq A$ 上的作用为沿特征函数 $\chi_S : A \to \Omega$ 拉回 $T$：

$$
\alpha^T_A(S) = \mathcal{P}(\chi_S)(T) = \chi_S^{-1}(T) = \{a \in A \mid \chi_S(a) \in T\}.
$$

穷举全部 $4$ 个子集 $T \subseteq \Omega$，即得全部分类：

1. $T = \emptyset$：$\alpha^{\emptyset}_A(S) = \emptyset$（**常空集变换**）；
2. $T = \{\top\}$：$\alpha^{\{\top\}}_A(S) = \chi_S^{-1}(\{\top\}) = S$（**恒等变换** $\mathrm{id}_{\mathcal{P}}$）；
3. $T = \{\bot\}$：$\alpha^{\{\bot\}}_A(S) = \chi_S^{-1}(\{\bot\}) = A \setminus S$（**取补集变换**，是唯一的非平凡自然自同构）；
4. $T = \Omega = \{\top, \bot\}$：$\alpha^{\Omega}_A(S) = \chi_S^{-1}(\Omega) = A$（**常全集变换**）。

**4.4.** 全程仅用张量积可表性 $\mathbf{Vect}_k(V \otimes_k W, U) \cong \operatorname{Bilin}(V, W; U)$ 与米田推论 4.9，不选取任何基。

**(a) 自然同构 $k \otimes_k V \cong V$。**
对任意向量空间 $U \in \mathbf{Vect}_k$，定义映射

$$
\Theta_U : \operatorname{Bilin}(k, V; U) \longrightarrow \mathbf{Vect}_k(V, U), \qquad f \longmapsto \bigl(v \mapsto f(1, v)\bigr).
$$

由于 $f$ 对第二变元线性，$v \mapsto f(1, v)$ 确为线性映射。反向定义 $\Xi_U : \mathbf{Vect}_k(V, U) \to \operatorname{Bilin}(k, V; U)$，将线性映射 $g : V \to U$ 映至 $\Xi_U(g)(\lambda, v) \coloneqq \lambda g(v)$（显然双线性）。直接验证互逆：

$$
\begin{gathered}
\Theta_U\bigl(\Xi_U(g)\bigr)(v) = 1 \cdot g(v) = g(v), \\
  \Xi_U\bigl(\Theta_U(f)\bigr)(\lambda, v) = \lambda\, f(1, v) = f(\lambda \cdot 1, v) = f(\lambda, v).
\end{gathered}
$$

且对任意线性映射 $h : U \to U'$ 有 $\Theta_{U'}(h \circ f)(v) = h(f(1, v)) = (h \circ \Theta_U(f))(v)$，故 $\Theta$ 关于 $U$ 自然（且易见同时关于 $V$ 自然）。由此得关于 $U \in \mathbf{Vect}_k$ 自然的同构链：

$$
\mathbf{Vect}_k(k \otimes_k V, U) \;\cong\; \operatorname{Bilin}(k, V; U) \;\cong\; \mathbf{Vect}_k(V, U).
$$

由推论 4.9，立即得出典范线性同构 $k \otimes_k V \cong V$（且因同构链对 $V$ 也自然，由习题 4.5(b) 立知该同构关于 $V$ 自然；追踪 $\mathrm{id}_V$ 恰送 $\lambda \otimes v \mapsto \lambda v$，其逆追踪 $\mathrm{id}_{k\otimes_k V}$ 恰送 $v \mapsto 1 \otimes v$）。

**(b) 自然同构 $U \otimes_k (V \otimes_k W) \cong (U \otimes_k V) \otimes_k W$。**
记 $\operatorname{Trilin}(U, V, W; Z)$ 为从 $U \times V \times W$ 到 $Z$ 的全体三线性映射构成的集合（关于 $Z \in \mathbf{Vect}_k$ 由后复合成为协变函子）。

首先注意到以下两个基础自然同构（对一切 $A, B, Z \in \mathbf{Vect}_k$）：

1. **双线性映射的线性柯里化**：映射 $\operatorname{Bilin}(A, B; Z) \xrightarrow{\sim} \mathbf{Vect}_k\bigl(A,\, \mathbf{Vect}_k(B, Z)\bigr)$，$f \mapsto \bigl(a \mapsto (b \mapsto f(a, b))\bigr)$ 为双射且关于 $Z$ 自然（固定 $a$ 时线性等价于落入 $\mathbf{Vect}_k(B, Z)$，对 $a$ 线性等价于整体映射为线性映射）；
2. **可表同构的线性性**：张量积泛性质双射 $\mathbf{Vect}_k(V \otimes_k W, Z) \xrightarrow{\sim} \operatorname{Bilin}(V, W; Z)$（即 $L \mapsto L \circ \otimes$）显然保持逐点加法与标量乘法，因此不仅是集合双射，更是**$k$-向量空间的线性同构**（且关于 $Z$ 自然）。

由此对任意 $Z \in \mathbf{Vect}_k$，建立关于 $Z$（及 $U, V, W$）自然的双射链：

$$
\begin{aligned}
\mathbf{Vect}_k\bigl(U \otimes_k (V \otimes_k W),\, Z\bigr)
  &\;\cong\; \operatorname{Bilin}\bigl(U, V \otimes_k W;\, Z\bigr) \\
  &\;\cong\; \mathbf{Vect}_k\bigl(U,\, \mathbf{Vect}_k(V \otimes_k W, Z)\bigr) \\
  &\;\cong\; \mathbf{Vect}_k\bigl(U,\, \operatorname{Bilin}(V, W; Z)\bigr) \\
  &\;\cong\; \operatorname{Trilin}(U, V, W; Z),
\end{aligned}
$$

其中最后一步将 $\Phi : U \to \operatorname{Bilin}(V, W; Z)$ 映为三线性映射 $(u, v, w) \mapsto \Phi(u)(v, w)$（线性性与双线性性精确对应三线性性，且对 $Z$ 显然自然）。

完全对称地，对 $(U \otimes_k V) \otimes_k W$ 建立另一条关于 $Z$ 自然的双射链：

$$
\begin{aligned}
\mathbf{Vect}_k\bigl((U \otimes_k V) \otimes_k W,\, Z\bigr)
  &\;\cong\; \operatorname{Bilin}\bigl(U \otimes_k V, W;\, Z\bigr) \\
  &\;\cong\; \mathbf{Vect}_k\bigl(W,\, \mathbf{Vect}_k(U \otimes_k V, Z)\bigr) \\
  &\;\cong\; \mathbf{Vect}_k\bigl(W,\, \operatorname{Bilin}(U, V; Z)\bigr) \\
  &\;\cong\; \operatorname{Trilin}(U, V, W; Z).
\end{aligned}
$$

将两条链首尾相接，得关于 $Z \in \mathbf{Vect}_k$ 自然的同构

$$
\mathbf{Vect}_k\bigl(U \otimes_k (V \otimes_k W),\, Z\bigr) \;\cong\; \mathbf{Vect}_k\bigl((U \otimes_k V) \otimes_k W,\, Z\bigr).
$$

应用推论 4.9（并由关于 $U, V, W$ 的自然性结合习题 4.5(b)），即得自然同构 $U \otimes_k (V \otimes_k W) \cong (U \otimes_k V) \otimes_k W$（追踪恒等映射恰送 $u \otimes (v \otimes w) \mapsto (u \otimes v) \otimes w$）。

**4.5.** 后复合函子 $J_* \coloneqq (J \circ -) : [\mathcal{B}, \mathcal{C}] \to [\mathcal{B}, \mathcal{D}]$ 将对象 $G : \mathcal{B} \to \mathcal{C}$ 映至 $JG$，将自然变换 $\alpha : G \Rightarrow G'$ 映至左须饰 $J\alpha : JG \Rightarrow JG'$，其分量为 $(J\alpha)_B = J(\alpha_B)$。

**(a) 若 $J$ 全忠实，则 $J_* = (J \circ -)$ 也全忠实。**
任取 $G, G' \in [\mathcal{B}, \mathcal{C}]$，验证映射 $(J_*)_{G, G'} : [\mathcal{B}, \mathcal{C}](G, G') \to [\mathcal{B}, \mathcal{D}](JG, JG'),\; \alpha \mapsto J\alpha$ 既是单射又是满射：

- **忠实（单射）**：设 $\alpha, \alpha' : G \rightrightarrows G'$ 满足 $J\alpha = J\alpha'$。则对任意 $B \in \mathcal{B}$ 有 $J(\alpha_B) = J(\alpha'_B)$。因 $J$ 忠实，对每个 $B \in \mathcal{B}$ 必有 $\alpha_B = \alpha'_B$，故 $\alpha = \alpha'$。
- **满（满射）**：任取自然变换 $\beta : JG \Rightarrow JG'$。对每个 $B \in \mathcal{B}$，由于 $J$ 全忠实，存在**唯一**态射 $\alpha_B : GB \to G'B$ 使得 $J(\alpha_B) = \beta_B$。现检验族 $(\alpha_B)_{B \in \mathcal{B}}$ 满足自然性：对 $\mathcal{B}$ 中任意态射 $h : B \to B'$，由 $J$ 的函子律与 $\beta$ 的自然性方块算得
  
$$
\begin{aligned}
J(\alpha_{B'} \circ Gh)
    &= J(\alpha_{B'}) \circ J(Gh) = \beta_{B'} \circ (JG)(h) \\
    &= (JG')(h) \circ \beta_B = J(G'h) \circ J(\alpha_B) = J(G'h \circ \alpha_B).
\end{aligned}
$$

  因 $J$ 忠实，立得 $\alpha_{B'} \circ Gh = G'h \circ \alpha_B$。故 $\alpha : G \Rightarrow G'$ 是合法的自然变换且 $J\alpha = \beta$。

因此 $J \circ -$ 是全忠实函子。

**(b) 推出 $J \circ G \cong J \circ G' \implies G \cong G'$。**
设 $J$ 全忠实且 $JG \cong JG'$ 在 $[\mathcal{B}, \mathcal{D}]$ 中同构。由 (a) 知 $J_* : [\mathcal{B}, \mathcal{C}] \to [\mathcal{B}, \mathcal{D}]$ 是全忠实函子。由第 3 章习题 3.3(a)（全忠实函子在对象层面创造同构），既然 $J_*(G) \cong J_*(G')$，立得 $G \cong G'$ 在 $[\mathcal{B}, \mathcal{C}]$ 中同构（即存在自然同构 $G \cong G'$）。

**(c) 严格证明右伴随在自然同构意义下唯一。**
设 $F : \mathcal{C} \to \mathcal{B}$ 同时具有右伴随 $G : \mathcal{B} \to \mathcal{C}$ 与 $G' : \mathcal{B} \to \mathcal{C}$（其中 $\mathcal{B}, \mathcal{C}$ 局部小）。由两个伴随的双边自然同构复合，对任意 $B \in \mathcal{B}$ 与 $C \in \mathcal{C}$，存在双射

$$
(\mathbf{y} \circ G)(B)(C) = \mathcal{C}(C, GB) \;\cong\; \mathcal{B}(FC, B) \;\cong\; \mathcal{C}(C, G'B) = (\mathbf{y} \circ G')(B)(C),
$$

且该双射对 $C \in \mathcal{C}^{\mathrm{op}}$ 与 $B \in \mathcal{B}$ **双边自然**：

- 对 $C$ 的自然性保证对每个固定 $B \in \mathcal{B}$，它给出了预层自然同构 $\theta_B : \mathbf{y}(GB) \xrightarrow{\sim} \mathbf{y}(G'B)$；
- 对 $B$ 的自然性保证族 $(\theta_B)_{B \in \mathcal{B}}$ 构成函子范畴 $[\mathcal{B}, [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]]$ 中的自然同构 $\theta : \mathbf{y} \circ G \xrightarrow{\sim} \mathbf{y} \circ G'$。

由米田嵌入定理（推论 4.8），$\mathbf{y} : \mathcal{C} \to [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 是全忠实函子。在 (b) 中令 $\mathcal{D} = [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 与 $J = \mathbf{y}$，立即得出 $G \cong G'$ 在 $[\mathcal{B}, \mathcal{C}]$ 中同构，即 $G$ 与 $G'$ 自然同构。

**4.6.** **(a) 用 `Functor` 法则与自由定理严格推导米田互逆等式。**
回忆第 4.5 节定义：`phi alpha = alpha id`，`psi fa h = fmap h fa`。

1. **推导 `phi . psi = id`**：对任意 `fa :: f a`，利用 `Functor` 的第一条法则 `fmap id = id`：
  
$$
\begin{aligned}
\texttt{(phi . psi) fa}
    &= \texttt{phi (psi fa)} \\
    &= \texttt{psi fa id} \\
    &= \texttt{fmap id fa} \\
    &= \texttt{id fa} = \texttt{fa}.
\end{aligned}
$$

  由函数外延性即得 `phi . psi = id`。
2. **推导 `psi . phi = id`**：对任意多态函数 `alpha :: forall x. (a -> x) -> f x`、任意类型 `b` 及任意函数 `h :: a -> b`，利用自然性（自由定理）`fmap h . alpha = alpha . (h .)`：
  
$$
\begin{aligned}
&\texttt{(psi . phi) alpha h} \\
    &\quad= \texttt{psi (phi alpha) h} = \texttt{psi (alpha id) h} \\
    &\quad= \texttt{fmap h (alpha id)} = \texttt{(fmap h . alpha) id} \\
    &\quad= \texttt{(alpha . (h .)) id} && \text{（自然性）} \\
    &\quad= \texttt{alpha (h . id)} = \texttt{alpha h} && \text{（右单位律）.}
\end{aligned}
$$

  由函数外延性得 `psi (phi alpha) = alpha`，即 `psi . phi = id`。

**(b) `[()]` 的米田表示与 Church 自然数、以及 TypeScript 中的 `Coyoneda` 对比。**
在米田同构 $(\forall x.\; (a \to x) \to f\,x) \cong f\,a$ 中取 $a = \texttt{()}$、$f = \texttt{[]}$，立得类型同构

$$
\texttt{type YNat = forall x. (() -> x) -> [x]} \;\cong\; \texttt{[()]}.
$$

**与 Church 自然数的联系**：由于函数 `u :: () -> x` 只是从未知类型 `x` 中挑出一个值 `v = u ()`，参数多态迫使 `YNat` 的任何居民只能把 `v` 重复 $n$ 次放进列表 `replicate n v`。相比之下，Church 自然数 `type Church = forall x. (x -> x) -> x -> x` 把自然数 $n$ 编码为“将自映射 $s : x \to x$ 迭代 $n$ 次作用在初值 $z$ 上”。两者通过如下 Haskell 函数显式互逆：

```haskell
{-# LANGUAGE RankNTypes #-}

type YNat   = forall x. (() -> x) -> [x]
type Church = forall x. (x -> x) -> x -> x

-- [()] <-> YNat (米田同构实例)
listToYNat :: [()] -> YNat
listToYNat us f = fmap f us

yNatToList :: YNat -> [()]
yNatToList y = y id

-- YNat <-> Church (自然数两种多态编码之间的双射)
yNatToChurch :: YNat -> Church
yNatToChurch y s z = foldr (\_ acc -> s acc) z (y id)

churchToYNat :: Church -> YNat
churchToYNat c f = c (\xs -> f () : xs) []
```

**TypeScript 中的 `Coyoneda` 实现**：因为 TypeScript 不直接提供存在类型 $\exists B.\; (B \to A) \times F\langle B\rangle$，我们用标准续延编码 $\forall R.\; (\forall B.\; ((B \to A),\, F\langle B\rangle) \to R) \to R$ 对数组函子实现强类型 `CoyonedaArray<A>`：

```typescript
// 用 CPS 编码存在类型: exists B. (B => A, readonly B[])
interface CoyonedaArray<A> {
  readonly elim: <R>(
    visitor: <B>(f: (b: B) => A, fb: readonly B[]) => R
  ) => R;
}

// 1. liftCoyoneda: 无需调用 xs.map，直接打包 (id, xs)
const liftCoyonedaArray = <A>(xs: readonly A[]): CoyonedaArray<A> => ({
  elim: (visitor) => visitor((x) => x, xs),
});

// 2. mapCoyoneda: O(1) 函数复合，不遍历数组、不依赖底容器 Functor
const mapCoyoneda = <A, B>(
  c: CoyonedaArray<A>,
  g: (a: A) => B
): CoyonedaArray<B> => ({
  elim: (visitor) => c.elim((f, fb) => visitor((b) => g(f(b)), fb)),
});

// 3. lowerCoyoneda: 仅在此处一次性调用底层数组的 .map
const lowerCoyonedaArray = <A>(c: CoyonedaArray<A>): A[] =>
  c.elim((f, fb) => fb.map(f));

// 融合示例：三次 map 仅在 lowerCoyonedaArray 时执行一次遍历
const fused = lowerCoyonedaArray(
  mapCoyoneda(
    mapCoyoneda(
      mapCoyoneda(liftCoyonedaArray([1, 2, 3]), (x) => x + 1),
      (x) => x * 10
    ),
    (x) => `c=${x}`
  )
);
```

**`CoyonedaArray` 与 `YonedaArray` 的对比**：
{

| **对比维度** | **`YonedaArray<A>`**（右 Kan 视角） | **`CoyonedaArray<A>`**（左 Kan / 自由函子） |
| --- | --- | --- |
| 底层类型签名 | $\forall B.\; (A \to B) \to B[\,]$（全称量化） | $\exists B.\; (B \to A) \times B[\,]$（存在量化） |
| `Functor` 依赖 | `lift` 时即调 `xs.map`，`lower` 传 `id` | `lift` 零依赖，仅 `lower` 时调 `.map` |
| `map` 融合成本 | $O(1)$ 函数复合，$k$ 次遍历压为 $1$ 次 | $O(1)$ 函数复合，$k$ 次遍历压为 $1$ 次 |
| 适用场景 | 已知底容器是 `Functor`，流式融合 | 底类型无 `Functor` 亦可免费获赠实例 |
}

## 第 5 章

**5.1.** 设给定交换矩形由左方框 $(A, B, D, E)$（$v \circ f = h \circ u$）与右方框 $(B, C, E, F)$（$w \circ g = k \circ v$）拼成，且已知**右方框是拉回**。先注意到外围大矩形自动交换：

$$
w \circ (g \circ f) = (w \circ g) \circ f = (k \circ v) \circ f = k \circ (v \circ f) = k \circ (h \circ u) = (k \circ h) \circ u.
$$

**($\Rightarrow$) 设左方框是拉回，证明外围大矩形是拉回。**
任取对象 $X$ 及态射 $d : X \to D$、$c : X \to C$ 满足 $(k \circ h) \circ d = w \circ c$。

- **存在性**：将条件改写为 $k \circ (h \circ d) = w \circ c$。对右拉回方框施加泛性质，存在唯一态射 $b : X \to B$ 使 $v \circ b = h \circ d$ 且 $g \circ b = c$。进而对满足 $v \circ b = h \circ d$ 的 $(d, b)$ 施加左拉回方框的泛性质，存在唯一态射 $a : X \to A$ 使 $u \circ a = d$ 且 $f \circ a = b$。于是
  
$$
u \circ a = d, \qquad (g \circ f) \circ a = g \circ (f \circ a) = g \circ b = c.
$$
- **唯一性**：若另有 $a' : X \to A$ 满足 $u \circ a' = d$ 且 $(g \circ f) \circ a' = c$，考察态射 $f \circ a' : X \to B$：它满足
  
$$
g \circ (f \circ a') = c = g \circ b, \qquad v \circ (f \circ a') = h \circ u \circ a' = h \circ d = v \circ b.
$$

  由右拉回方框的唯一性得 $f \circ a' = b = f \circ a$；结合 $u \circ a' = d = u \circ a$，再由左拉回方框的唯一性立得 $a' = a$。故外围大矩形是拉回。

**($\Leftarrow$) 设外围大矩形是拉回，证明左方框是拉回。**
任取对象 $X$ 及态射 $d : X \to D$、$b : X \to B$ 满足 $h \circ d = v \circ b$。

- **存在性**：令 $c \coloneqq g \circ b : X \to C$。计算得
  
$$
w \circ c = w \circ g \circ b = k \circ v \circ b = k \circ h \circ d = (k \circ h) \circ d.
$$

  对外围大拉回矩形施加泛性质，存在唯一态射 $a : X \to A$ 满足 $u \circ a = d$ 且 $(g \circ f) \circ a = c = g \circ b$。还需检验 $f \circ a = b$：比较 $f \circ a$ 与 $b : X \rightrightarrows B$ 与右拉回两条投影的复合：
  
$$
g \circ (f \circ a) = c = g \circ b, \qquad v \circ (f \circ a) = h \circ u \circ a = h \circ d = v \circ b.
$$

  由右拉回方框的唯一性，立得 $f \circ a = b$。
- **唯一性**：若另有 $a' : X \to A$ 满足 $u \circ a' = d$ 且 $f \circ a' = b$，则 $(g \circ f) \circ a' = g \circ b = c$；结合 $u \circ a' = d$，由外围大拉回矩形的唯一性立得 $a' = a$。故左方框是拉回。

**5.2.** **(a) 任意等化子必为单态射。**
设 $e : E \to A$ 是平行对 $s, t : A \rightrightarrows B$ 的等化子。设 $h, k : W \rightrightarrows E$ 满足 $e \circ h = e \circ k$，记此公共态射为 $m \coloneqq e \circ h = e \circ k : W \to A$。于是

$$
s \circ m = s \circ e \circ h = t \circ e \circ h = t \circ m,
$$

故 $(W, m)$ 是 $s, t$ 的叉。由等化子 $(E, e)$ 的泛性质，存在唯一态射 $\bar{m} : W \to E$ 使 $e \circ \bar{m} = m$。因为 $h$ 与 $k$ 皆满足该方程，迫使 $h = \bar{m} = k$，故 $e$ 是单态射。

**(b) 单态射的自身拉回刻画。**
考察恒等交换方框（$f \circ \mathrm{id}_X = f \circ \mathrm{id}_X$）：

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["X"]
    n1_0["X"]
    n1_1["Y"]
    n0_0 -->|"id_X"| n0_1
    n0_0 -->|"id_X"| n1_0
    n0_1 -->|"f"| n1_1
    n1_0 -->|"f"| n1_1
```

- ($\Rightarrow$) 设 $f : X \to Y$ 是单态射。任取对象 $W$ 及态射 $h, k : W \rightrightarrows X$ 满足 $f \circ h = f \circ k$。因 $f$ 是单态射，立得 $h = k$。于是取 $m \coloneqq h = k : W \to X$，即满足 $\mathrm{id}_X \circ m = h$ 且 $\mathrm{id}_X \circ m = k$；且任何满足 $\mathrm{id}_X \circ m' = h$ 的态射 $m'$ 必有 $m' = h = m$（唯一性）。故该方框是拉回。
- ($\Leftarrow$) 设上述方框是拉回。任取 $h, k : W \rightrightarrows X$ 满足 $f \circ h = f \circ k$。由拉回泛性质，存在（唯一）态射 $m : W \to X$ 使得 $\mathrm{id}_X \circ m = h$ 且 $\mathrm{id}_X \circ m = k$，从而 $h = m = k$。故 $f$ 是单态射。

**(c) 单态射在拉回下稳定。**
设 $(P, p_1 : P \to X, p_2 : P \to Y)$ 是余跨度 $X \xrightarrow{f} Z \xleftarrow{g} Y$ 的拉回（满足 $f \circ p_1 = g \circ p_2$），且 $f$ 为单态射。任取并行态射 $h, k : W \rightrightarrows P$ 满足 $p_2 \circ h = p_2 \circ k$。利用拉回交换性计算：

$$
f \circ (p_1 \circ h) = (f \circ p_1) \circ h = g \circ p_2 \circ h = g \circ p_2 \circ k = (f \circ p_1) \circ k = f \circ (p_1 \circ k).
$$

因 $f$ 是单态射，左消去 $f$ 得 $p_1 \circ h = p_1 \circ k$。现在 $h$ 与 $k$ 与拉回锥的两条投影 $p_1, p_2$ 复合分别相等（$p_1 \circ h = p_1 \circ k$ 且 $p_2 \circ h = p_2 \circ k$），由拉回泛性质的唯一性立得 $h = k$。故 $p_2 : P \to Y$ 是单态射。

**5.3.** 设范畴 $\mathcal{C}$ 具有终对象 $1$ 与全部拉回。依据定理 5.7(2)，只需依次构造任意二元积与任意等化子。

**第一步：构造二元积 $A \times B$。**
对任意 $A, B \in \mathcal{C}$，取到终对象的唯一态射 $!^A : A \to 1$ 与 $!^B : B \to 1$，作余跨度 $A \xrightarrow{!^A} 1 \xleftarrow{!^B} B$ 的拉回 $(P, p_1 : P \to A, p_2 : P \to B)$。任取测试对象 $W$ 与任意态射对 $f_1 : W \to A,\; f_2 : W \to B$。因为 $1$ 是终对象，从 $W$ 到 $1$ 仅有唯一一条态射，故方程 $!^A \circ f_1 = !^B \circ f_2$ 自动成立。于是拉回泛性质恰好表明存在唯一态射 $\bar{f} : W \to P$ 使得 $p_1 \circ \bar{f} = f_1$ 且 $p_2 \circ \bar{f} = f_2$，因此 $(P, p_1, p_2)$ 正是二元积 $A \times B$。

**第二步：构造平行对 $f, g : A \rightrightarrows B$ 的等化子。**
由第一步已有二元积 $(B \times B, \pi_1, \pi_2)$，从而由积泛性质定义态射 $\langle f, g \rangle : A \to B \times B$ 与对角态射 $\Delta_B \coloneqq \langle \mathrm{id}_B, \mathrm{id}_B \rangle : B \to B \times B$。作 $\langle f, g \rangle$ 与 $\Delta_B$ 的拉回方框：

```mermaid
flowchart LR
    n0_0["E"]
    n0_1["A"]
    n1_0["B"]
    n1_1["B × B"]
    n0_0 -->|"e"| n0_1
    n0_0 -->|"q"| n1_0
    n0_1 -->|"\langle f, g \rangle"| n1_1
    n1_0 -->|"Δ_B"| n1_1
```

1. **验证 $(E, e)$ 是叉**：对交换方程 $\langle f, g \rangle \circ e = \Delta_B \circ q$ 分别左复合投影 $\pi_1, \pi_2$，得
  
$$
f \circ e = \pi_1 \circ \langle f, g \rangle \circ e = \pi_1 \circ \Delta_B \circ q = q, \qquad
    g \circ e = \pi_2 \circ \langle f, g \rangle \circ e = \pi_2 \circ \Delta_B \circ q = q.
$$

  故 $f \circ e = g \circ e$（且 $q = f \circ e$）。
2. **验证等化子泛性质**：任取态射 $h : W \to A$ 满足 $f \circ h = g \circ h$，记 $r \coloneqq f \circ h = g \circ h : W \to B$。分别左复合 $\pi_1, \pi_2$ 得 $\pi_1 \circ \langle f, g \rangle \circ h = f \circ h = r = \pi_1 \circ \Delta_B \circ r$ 与 $\pi_2 \circ \langle f, g \rangle \circ h = g \circ h = r = \pi_2 \circ \Delta_B \circ r$，由积 $B \times B$ 的唯一性推得 $\langle f, g \rangle \circ h = \Delta_B \circ r$。于是拉回泛性质给出唯一态射 $\bar{h} : W \to E$ 使 $e \circ \bar{h} = h$ 且 $q \circ \bar{h} = r$（存在性）。若另有 $h' : W \to E$ 仅满足 $e \circ h' = h$，则自动有 $q \circ h' = (f \circ e) \circ h' = f \circ h = r$，再由拉回唯一性立得 $h' = \bar{h}$（唯一性）。

因此 $(E, e)$ 是 $f, g$ 的等化子。结合终对象、二元积与等化子的存在性，由定理 5.7(2) 立知 $\mathcal{C}$ 具有全部有限极限。

**5.4.** **(a) 带始对象索引图的极限及其余极限对偶。**
设小范畴 $\mathcal{J}$ 具有始对象 $0$，对每个 $j \in \operatorname{Ob}(\mathcal{J})$ 记唯一态射为 $!_j : 0 \to j$（特别地 $!_0 = \mathrm{id}_0$）。给定任意图 $D : \mathcal{J} \to \mathcal{C}$，定义一族态射 $p_j \coloneqq D(!_j) : D(0) \to D(j)$。

- **验证 $(D(0), (p_j))$ 是 $D$ 上的锥**：对 $\mathcal{J}$ 中任意态射 $u : j \to k$，由于从始对象 $0$ 到 $k$ 至多有一条态射，必有 $u \circ !_j = !_k$。施加函子 $D$ 得 $D(u) \circ p_j = D(u \circ !_j) = D(!_k) = p_k$，故为合法锥。
- **验证极限泛性质**：任取 $D$ 上的锥 $(A, (\lambda_j : A \to D(j))_{j \in \mathcal{J}})$。
  
1. *唯一性*：若 $h : A \to D(0)$ 满足 $p_j \circ h = \lambda_j$（$\forall j$），取 $j = 0$，因 $p_0 = D(\mathrm{id}_0) = \mathrm{id}_{D(0)}$，立即迫使 $h = p_0 \circ h = \lambda_0$。
2. *存在性*：令 $h \coloneqq \lambda_0 : A \to D(0)$。对任意 $j \in \mathcal{J}$，利用 $(A, \lambda)$ 对态射 $!_j : 0 \to j$ 的锥交换性，有 $p_j \circ \lambda_0 = D(!_j) \circ \lambda_0 = \lambda_j$。

  故 $(D(0), (p_j))$ 是极限锥，从而 $\lim D \cong D(0)$。

**余极限的对偶命题**：若索引范畴 $\mathcal{J}$ 具有**终对象** $1$（记 $!^j : j \to 1$ 为唯一态射），则对任意图 $D : \mathcal{J} \to \mathcal{C}$，余极限 $\operatorname{colim} D$ 必然存在且同构于 $D(1)$（余投影为 $q_j = D(!^j) : D(j) \to D(1)$）。（将上述结论应用于 $D^{\mathrm{op}} : \mathcal{J}^{\mathrm{op}} \to \mathcal{C}^{\mathrm{op}}$ 立得，因 $1$ 是 $\mathcal{J}$ 的终对象当且仅当它是 $\mathcal{J}^{\mathrm{op}}$ 的始对象。）
特别地，跨度形状 $\bullet \leftarrow \bullet \to \bullet$ 以中间顶点为始对象，故其极限退化为中间顶点；余跨度形状 $\bullet \to \bullet \leftarrow \bullet$ 以中间顶点为终对象，故其余极限退化为中间顶点。

**(b) 满态射的推出刻画与 $\mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q} \cong \mathbb{Q}$ 的应用。**

1. **推出刻画**：交换方框 $(f, f; \mathrm{id}_Y, \mathrm{id}_Y)$（顶角 $X$、两腰 $f : X \to Y$、底角 $Y$ 配余投影 $\mathrm{id}_Y, \mathrm{id}_Y$）是推出，当且仅当对任意对象 $Z$ 与任意态射对 $h, k : Y \rightrightarrows Z$ 满足 $h \circ f = k \circ f$，存在唯一态射 $u : Y \to Z$ 使 $u \circ \mathrm{id}_Y = h$ 且 $u \circ \mathrm{id}_Y = k$。因 $u = h$ 且 $u = k$ 当且仅当 $h = k$（且此时 $u = h$ 自动唯一），该推出泛性质精确等价于“$h \circ f = k \circ f \implies h = k$”，即 $f$ 为满态射。
2. **用推出证 $\iota : \mathbb{Z} \hookrightarrow \mathbb{Q}$ 是 $\mathbf{CRing}$ 中的满态射**：在 $\mathbf{CRing}$ 中，$S \to R_1$ 与 $S \to R_2$ 的推出是张量积 $R_1 \otimes_S R_2$（配典范映射 $r_1 \mapsto r_1 \otimes 1$ 与 $r_2 \mapsto 1 \otimes r_2$）。对 $\iota : \mathbb{Z} \hookrightarrow \mathbb{Q}$，考虑乘法映射 $m : \mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q} \to \mathbb{Q},\; a \otimes b \mapsto ab$ 及单向嵌入 $j : \mathbb{Q} \to \mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q},\; a \mapsto a \otimes 1$。显然 $m \circ j = \mathrm{id}_\mathbb{Q}$。反之，对任意生成元 $a \otimes \frac{p}{q} \in \mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q}$（$p \in \mathbb{Z},\; q \in \mathbb{Z} \setminus \{0\}$），利用 $\mathbb{Z}$-双线性把整数 $q$ 跨越张量号移至右侧：
  
$$
a \otimes \frac{p}{q} = \Bigl(\frac{a}{q} \cdot q\Bigr) \otimes \frac{p}{q} = \frac{a}{q} \otimes \Bigl(q \cdot \frac{p}{q}\Bigr) = \frac{a}{q} \otimes p = \frac{ap}{q} \otimes 1 = j\Bigl(m\Bigl(a \otimes \frac{p}{q}\Bigr)\Bigr).
$$

  故 $j \circ m = \mathrm{id}_{\mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q}}$，即 $m : \mathbb{Q} \otimes_\mathbb{Z} \mathbb{Q} \xrightarrow{\cong} \mathbb{Q}$ 为环同构，且两典范余投影 $a \mapsto a \otimes 1$ 与 $b \mapsto 1 \otimes b$ 经 $m$ 均化为 $\mathrm{id}_\mathbb{Q}$。因此 $(\iota, \iota; \mathrm{id}_\mathbb{Q}, \mathrm{id}_\mathbb{Q})$ 是 $\mathbf{CRing}$ 中的推出方框；由 (1) 立知 $\mathbb{Z} \hookrightarrow \mathbb{Q}$ 是满态射。

**5.5.** **(a) 米田嵌入 $\mathbf{y} : \mathcal{C} \hookrightarrow [\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 既不创造极限也不保持余极限。**

- **为何不创造极限及显式反例**：由定理 5.11(3)，预层范畴 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 永远拥有全部小极限；如果 $\mathbf{y}$ 创造极限，那么 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 中每一个由 $\mathbf{y} \circ D$ 产生的极限预层都必须能提升回 $\mathcal{C}$ 成为某个可表预层 $\mathbf{y}(\lim D)$，从而迫使 $\mathcal{C}$ 自身完备——这对一般小范畴显然不成立。

  *显式反例*：取二元离散范畴 $\mathcal{C} = \{a, b\}$（只有对象 $a, b$ 与恒等态射 $\mathrm{id}_a, \mathrm{id}_b$），考察空图 $D : \emptyset \to \mathcal{C}$。在 $[\mathcal{C}^{\mathrm{op}}, \mathbf{Set}]$ 中，空图的极限是终预层 $1$（满足 $1(a) = \{*\},\; 1(b) = \{*\}$），它确实存在；但 $\mathcal{C}$ 没有终对象（因为 $\mathcal{C}(a, b) = \mathcal{C}(b, a) = \emptyset$，所以无论是 $\mathbf{y}(a)$ 还是 $\mathbf{y}(b)$ 都有某点取空集，绝不同构于 $1$）。因此终预层无法提升至 $\mathcal{C}$，$\mathbf{y}$ 不创造极限。
- **为何不保持余极限及显式反例**：预层范畴中的余极限是逐点计算的，即 $(\operatorname{colim}_j \mathbf{y}(D(j)))(R) \cong \operatorname{colim}_j \mathcal{C}(R, D(j))$，而 $\mathbf{y}(\operatorname{colim}_j D(j))(R) = \mathcal{C}(R, \operatorname{colim}_j D(j))$；一般协变可表函子 $\mathcal{C}(R, -)$ 不保持余极限（从 $R$ 映入余极限的态射未必能分解通过某一个分支 $D(j)$）。

  *显式反例*：按题目提示可在 $\mathcal{C} = \mathbf{Set}$ 中计算，若要严格保证小性则取例 3.15(2) 中的有限集范畴骨架 $\mathcal{C} = \mathbf{FinSet}_{\mathrm{sk}}$，其对象集为 $\{\underline{n} \mid n \in \mathbb{N}\}$，因而是严格小范畴。记其中的单点集与二元集分别为 $1$ 与 $2$，考察二元余积 $1 \sqcup 1 \cong 2$，并在对象 $2$ 处比较两个预层的取值：
  
$$
\bigl|\mathbf{y}(1 \sqcup 1)(2)\bigr| = |\mathcal{C}(2, 2)| = 2^2 = 4,
$$

  而逐点计算的预层余积给出
  
$$
\bigl|(\mathbf{y}(1) \sqcup \mathbf{y}(1))(2)\bigr| = |\mathcal{C}(2, 1) \sqcup \mathcal{C}(2, 1)| = 1 + 1 = 2 \neq 4.
$$

  后者丢失了把 $2$ 的两个元素分别映至不同余积分支的两条非恒常映射。故 $\mathbf{y}(1 \sqcup 1) \ncong \mathbf{y}(1) \sqcup \mathbf{y}(1)$，$\mathbf{y}$ 不保持余极限。

**(b) 典范比较态射与协变幂集函子 $\mathcal{P}$ 的不可表性。**
设 $(X \times Y, p_1, p_2)$ 与 $(FX \times FY, q_1, q_2)$ 分别为二元积。施加函子 $F$ 得到态射对 $Fp_1 : F(X \times Y) \to FX$ 与 $Fp_2 : F(X \times Y) \to FY$。由积 $FX \times FY$ 的泛性质，存在唯一典范比较态射

$$
\kappa_{X,Y} \coloneqq \langle Fp_1, Fp_2 \rangle : F(X \times Y) \longrightarrow FX \times FY
$$

满足 $q_1 \circ \kappa_{X,Y} = Fp_1$ 与 $q_2 \circ \kappa_{X,Y} = Fp_2$。

取 $\mathcal{C} = \mathbf{Set}$ 与协变幂集函子 $\mathcal{P} : \mathbf{Set} \to \mathbf{Set}$（$\mathcal{P}(f)(S) = f(S)$），此时 $\kappa_{X,Y}(S) = \bigl(p_1(S),\, p_2(S)\bigr)$。检验它不是双射：

- **基数已不等（从而非满射）**：取单点集 $X = Y = \{0\}$，则 $|\mathcal{P}(X \times Y)| = 2^1 = 2$，而 $|\mathcal{P}(X) \times \mathcal{P}(Y)| = 2 \times 2 = 4$；具体地，$(\emptyset, \{0\})$ 无任何原像（任何子集 $S \subseteq X \times Y$ 只要 $p_1(S) = \emptyset$ 必有 $S = \emptyset$，从而 $p_2(S) = \emptyset \neq \{0\}$）。
- **也不单射**：取 $X = Y = \{0, 1\}$，两个不同子集 $S_1 = \{(0,0), (1,1)\}$ 与 $S_2 = \{(0,1), (1,0)\}$ 具有完全相同的坐标轴投影：$\kappa_{X,Y}(S_1) = (\{0,1\}, \{0,1\}) = \kappa_{X,Y}(S_2)$。

**推论**：由定理 5.11(1)，任何协变可表函子 $\mathcal{C}(R, -) : \mathcal{C} \to \mathbf{Set}$ 必保持所有存在的极限，特别必使二元积比较态射 $\kappa_{X,Y}$ 为双射。因 $\mathcal{P}$ 不保持二元积，由逆否命题立知协变幂集函子 $\mathcal{P} : \mathbf{Set} \to \mathbf{Set}$ 不可表。

**5.6.** **(a) 恒等函子 $\mathrm{id}_{\mathcal{C}}$ 的极限即始对象。**
设小范畴 $\mathcal{C}$ 上的恒等函子 $\mathrm{id}_{\mathcal{C}} : \mathcal{C} \to \mathcal{C}$ 存在极限锥 $(L,\, (p_X : L \to X)_{X \in \operatorname{Ob}(\mathcal{C})})$。

1. **存在性**：对任意对象 $X \in \mathcal{C}$，极限锥的腿 $p_X : L \to X$ 直接给出了一条从 $L$ 到 $X$ 的态射。
2. **先证 $p_L = \mathrm{id}_L$**：对任意对象 $X \in \mathcal{C}$，将锥条件应用于态射 $p_X : L \to X$（注意到 $\mathrm{id}_{\mathcal{C}}(p_X) = p_X$），得
  
$$
p_X \circ p_L = \mathrm{id}_{\mathcal{C}}(p_X) \circ p_L = p_X = p_X \circ \mathrm{id}_L.
$$

  既然 $p_L$ 与 $\mathrm{id}_L : L \rightrightarrows L$ 与极限锥的全部腿 $p_X$（$\forall X \in \mathcal{C}$）复合均相等，由极限锥泛性质的唯一性（联合消去律）立得 $p_L = \mathrm{id}_L$。
3. **唯一性**：任取对象 $X \in \mathcal{C}$ 及任意态射 $f : L \to X$。对态射 $f : L \to X$ 应用锥条件，并代入 $p_L = \mathrm{id}_L$，即得
  
$$
f = f \circ \mathrm{id}_L = f \circ p_L = \mathrm{id}_{\mathcal{C}}(f) \circ p_L = p_X.
$$

故对每个 $X \in \mathcal{C}$，从 $L$ 到 $X$ 存在唯一态射 $p_X$，即 $L$ 是 $\mathcal{C}$ 的始对象。

**(b) 有限集 `equalizer`、`pullbackJoin`、`coequalizer` 实现与单元测试。**
以下 TypeScript 代码基于并查集（Union-Find）生成最小等价关系实现 `coequalizer`，完整提供拉回与余等化子的泛中介态射，并执行自动化单元测试验证泛唯一性与 Hom 连续性同构：

```typescript
// 1. 有限集上的 Equalizer 与 Pullback (含泛中介态射)
function equalizer<A, B>(
  xs: readonly A[],
  s: (a: A) => B,
  t: (a: A) => B
): readonly A[] {
  return xs.filter((x) => s(x) === t(x));
}

function pullbackJoin<X, Y, Z>(
  xs: readonly X[],
  ys: readonly Y[],
  s: (x: X) => Z,
  t: (y: Y) => Z
) {
  const rows: (readonly [X, Y])[] = [];
  for (const x of xs) {
    for (const y of ys) {
      if (s(x) === t(y)) rows.push([x, y]);
    }
  }
  return {
    rows,
    p1: ([x]: readonly [X, Y]): X => x,
    p2: ([, y]: readonly [X, Y]): Y => y,
    mediate:
      <A>(f1: (a: A) => X, f2: (a: A) => Y) =>
      (a: A): readonly [X, Y] => [f1(a), f2(a)],
  };
}

// 2. 对偶的 Coequalizer: 用并查集由 s(x) 等价于 t(x) 生成最小等价关系
function coequalizer<X, Y>(
  xs: readonly X[],
  ys: readonly Y[],
  s: (x: X) => Y,
  t: (x: X) => Y
) {
  const idx = new Map<Y, number>();
  ys.forEach((y, i) => idx.set(y, i));
  const parent = ys.map((_, i) => i);
  const find = (i: number): number =>
    parent[i] === i ? i : (parent[i] = find(parent[i]));
  const unite = (i: number, j: number): void => {
    const ri = find(i);
    const rj = find(j);
    if (ri !== rj) parent[ri] = rj;
  };
  for (const x of xs) {
    const i = idx.get(s(x));
    const j = idx.get(t(x));
    if (i !== undefined && j !== undefined) unite(i, j);
  }
  const repMap = new Map<number, Y>();
  const classes: Y[] = [];
  for (let i = 0; i < ys.length; i++) {
    const r = find(i);
    if (!repMap.has(r)) {
      repMap.set(r, ys[r]);
      classes.push(ys[r]);
    }
  }
  const q = (y: Y): Y => repMap.get(find(idx.get(y)!))!;
  return {
    classes,
    q,
    mediate:
      <C>(g: (y: Y) => C) =>
      (clsRep: Y): C => g(clsRep),
  };
}

// 3. 逆变 Hom 连续性同构: (Either<B, C> => R) 同构于 [B => R, C => R]
type Either<B, C> =
  | { readonly tag: "left"; readonly value: B }
  | { readonly tag: "right"; readonly value: C };

const splitCoprod = <B, C, R>(h: (e: Either<B, C>) => R) =>
  [
    (b: B) => h({ tag: "left", value: b }),
    (c: C) => h({ tag: "right", value: c }),
  ] as const;

const combineCoprod =
  <B, C, R>(f: (b: B) => R, g: (c: C) => R) =>
  (e: Either<B, C>): R => (e.tag === "left" ? f(e.value) : g(e.value));

// 4. 单元测试: 验证拉回中介唯一性、余等化子泛性质与 Hom 连续性互逆
const assert = (cond: boolean, msg: string): void => {
  if (!cond) throw new Error(msg);
};
// (i) Equalizer 与 Pullback 中介态射唯一性校验
assert(equalizer([0, 1, 2, 3], (n) => n * n, (n) => 2 * n).join(",") === "0,2", "eq");
const pb = pullbackJoin([1, 2, 3], [2, 4, 6], (x) => x * 2, (y) => y);
const f1 = (a: number) => a;
const f2 = (a: number) => a * 2;
const med = pb.mediate(f1, f2);
for (const a of [1, 2, 3]) {
  const pair = med(a);
  assert(pb.p1(pair) === f1(a) && pb.p2(pair) === f2(a), "pb commutativity");
  const matches = pb.rows.filter((r) => pb.p1(r) === f1(a) && pb.p2(r) === f2(a));
  assert(matches.length === 1 && matches[0][0] === pair[0] && matches[0][1] === pair[1], "pb unique");
}
// (ii) Coequalizer 校验: 粘合 0 与 2、1 与 3、2 与 4，得到按奇偶性划分的两个等价类
const coeq = coequalizer([0, 1, 2], [0, 1, 2, 3, 4], (x) => x, (x) => x + 2);
assert(coeq.classes.length === 2, "coeq classes");
const gParity = (y: number) => y % 2; // 满足 gParity(s(x)) === gParity(t(x))
const gBar = coeq.mediate(gParity);
for (const y of [0, 1, 2, 3, 4]) {
  assert(gBar(coeq.q(y)) === gParity(y), "coeq universal property");
}
// (iii) Hom 连续性双向互逆校验
const fNum = (n: number) => n + 10;
const gStr = (s: string) => s.length;
const [f2Out, g2Out] = splitCoprod(combineCoprod(fNum, gStr));
for (const n of [0, 1, 5]) assert(f2Out(n) === fNum(n), "split.combine left");
for (const s of ["", "cat"]) assert(g2Out(s) === gStr(s), "split.combine right");
const hOrig = (e: Either<number, string>) =>
  e.tag === "left" ? e.value * 3 : e.value.length;
const [hl, hr] = splitCoprod(hOrig);
const hBack = combineCoprod(hl, hr);
const samples: Either<number, string>[] = [
  { tag: "left", value: 4 },
  { tag: "right", value: "yoneda" },
];
for (const e of samples) assert(hBack(e) === hOrig(e), "combine.split");
```

## 第 6 章

**6.1.** 设 $(A, \le)$ 与 $(B, \le)$ 为偏序集，$f : A \to B$ 与 $g : B \to A$ 为保序映射。

**(a) $\implies$ (b)**：

- 对任意 $a \in A$，由偏序自反性有 $f(a) \le f(a)$；在 (a) 中取 $b = f(a)$，立即得 $a \le g(f(a))$。
- 对任意 $b \in B$，由偏序自反性有 $g(b) \le g(b)$；在 (a) 中取 $a = g(b)$，立即得 $f(g(b)) \le b$。

**(b) $\implies$ (a)**：

- 若 $f(a) \le b$，对两端施加保序映射 $g$ 得 $g(f(a)) \le g(b)$；结合 (b) 中的 $a \le g(f(a))$ 及传递性，得 $a \le g(b)$。
- 若 $a \le g(b)$，对两端施加保序映射 $f$ 得 $f(a) \le f(g(b))$；结合 (b) 中的 $f(g(b)) \le b$ 及传递性，得 $f(a) \le b$。

故 (a) 与 (b) 严格等价。

**推导不动点恒等式 $fgf = f$ 与 $gfg = g$**：

- 对任意 $a \in A$：一方面，在 $f(g(b)) \le b$ 中取 $b = f(a)$，得 $f(g(f(a))) \le f(a)$；另一方面，对 $a \le g(f(a))$ 两端施加保序映射 $f$，得 $f(a) \le f(g(f(a)))$。由 $(B, \le)$ 的**反对称性**，立得 $f(g(f(a))) = f(a)$，即 $fgf = f$。
- 对任意 $b \in B$：一方面，在 $a \le g(f(a))$ 中取 $a = g(b)$，得 $g(b) \le g(f(g(b)))$；另一方面，对 $f(g(b)) \le b$ 两端施加保序映射 $g$，得 $g(f(g(b))) \le g(b)$。由 $(A, \le)$ 的**反对称性**，立得 $g(f(g(b))) = g(b)$，即 $gfg = g$。

**6.2.** **(a) 严格验证伴随三元组 $\exists_f \dashv f^* \dashv \forall_f$。**
回忆例 6.3 对任意映射 $f : K \to L$ 及子集 $S \subseteq K,\; T \subseteq L$ 的定义：

$$
\exists_f(S) = \{l \in L \mid \exists k \in K,\; f(k) = l \land k \in S\}, \qquad
  f^*(T) = \{k \in K \mid f(k) \in T\},
$$

$$
\forall_f(S) = \{l \in L \mid \forall k \in K,\; f(k) = l \implies k \in S\}.
$$

先易验三者均保持包含序 $\subseteq$（即均为偏序集间函子）：若 $S_1 \subseteq S_2$，则 $\exists_f(S_1) \subseteq \exists_f(S_2)$ 且 $\forall_f(S_1) \subseteq \forall_f(S_2)$；若 $T_1 \subseteq T_2$，则 $f^*(T_1) \subseteq f^*(T_2)$。

1. **验证 $\exists_f \dashv f^*$**：对任意 $S \subseteq K$ 与 $T \subseteq L$，有逻辑等价链：
  
$$
\begin{aligned}
\exists_f(S) \subseteq T
    &\iff \forall l \in L,\; \bigl((\exists k \in K,\; f(k) = l \land k \in S) \implies l \in T\bigr) \\
    &\iff \forall k \in K,\; \bigl(k \in S \implies f(k) \in T\bigr) \\
    &\iff \forall k \in K,\; \bigl(k \in S \implies k \in f^*(T)\bigr) \\
    &\iff S \subseteq f^*(T).
\end{aligned}
$$

  （其中第二步：若前式成立，对任意 $k \in S$ 取 $l = f(k)$ 立得 $f(k) \in T$；反之若后式成立，对任意 $l \in L$ 若存在 $k \in S$ 使 $f(k) = l$，则 $l = f(k) \in T$。）故 $\exists_f \dashv f^*$。
2. **验证 $f^* \dashv \forall_f$**：对任意 $T \subseteq L$ 与 $S \subseteq K$，有逻辑等价链：
  
$$
\begin{aligned}
T \subseteq \forall_f(S)
    &\iff \forall l \in L,\; \bigl(l \in T \implies (\forall k \in K,\; f(k) = l \implies k \in S)\bigr) \\
    &\iff \forall k \in K,\; \bigl(f(k) \in T \implies k \in S\bigr) \\
    &\iff \forall k \in K,\; \bigl(k \in f^*(T) \implies k \in S\bigr) \\
    &\iff f^*(T) \subseteq S.
\end{aligned}
$$

  故 $f^* \dashv \forall_f$，从而 $\exists_f \dashv f^* \dashv \forall_f$。

**(b) 第一投影 $p : X \times Y \to X$ 的单位与余单位的谓词逻辑翻译。**
将子集 $R \subseteq X \times Y$ 视作二元谓词 $R(x, y)$，将 $Q \subseteq X$ 视作一元谓词 $Q(x)$，包含 $\subseteq$ 对应蕴含 $\implies$（对所有自由变量全称封闭）。此时 $p^*(Q)(x, y) \equiv Q(x)$，$\exists_p(R)(x) \equiv \exists y \in Y,\; R(x, y)$，$\forall_p(R)(x) \equiv \forall y \in Y,\; R(x, y)$。四条结构关系逐一翻译如下：

1. **$\exists_p \dashv p^*$ 的单位** $R \subseteq p^*(\exists_p(R))$：
  
$$
R(x, y) \;\implies\; \exists y' \in Y,\; R(x, y') \qquad (\text{存在量词引入律});
$$
2. **$\exists_p \dashv p^*$ 的余单位** $\exists_p(p^*(Q)) \subseteq Q$：
  
$$
\bigl(\exists y \in Y,\; Q(x)\bigr) \;\implies\; Q(x) \qquad (\text{消去无约束的存在哑变量 } y);
$$
3. **$p^* \dashv \forall_p$ 的单位** $Q \subseteq \forall_p(p^*(Q))$：
  
$$
Q(x) \;\implies\; \bigl(\forall y \in Y,\; Q(x)\bigr) \qquad (\text{引入无约束的全称哑变量 } y);
$$
4. **$p^* \dashv \forall_p$ 的余单位** $p^*(\forall_p(R)) \subseteq R$：
  
$$
\bigl(\forall y' \in Y,\; R(x, y')\bigr) \;\implies\; R(x, y) \qquad (\text{全称量词消去 / 实例化律}).
$$

**6.3.** 设伴随 $F \dashv G : \mathcal{C} \rightleftarrows \mathcal{D}$ 带单位 $\eta : \mathrm{id}_{\mathcal{C}} \Rightarrow GF$ 与余单位 $\varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}}$。对任意一对对象 $d, d' \in \mathcal{D}$，考察由前复合 $(\varepsilon_d)^* : \mathcal{D}(d, d') \to \mathcal{D}(FGd, d')$（$h \mapsto h \circ \varepsilon_d$）与伴随转置双射 $\Phi_{Gd, d'} : \mathcal{D}(FGd, d') \xrightarrow{\sim} \mathcal{C}(Gd, Gd')$（$g \mapsto Gg \circ \eta_{Gd}$）构成的复合映射。

对任意态射 $h \in \mathcal{D}(d, d')$，利用 $G$ 的函子律与第二条三角恒等式 $G\varepsilon_d \circ \eta_{Gd} = \mathrm{id}_{Gd}$ 计算：

$$
\begin{aligned}
\bigl(\Phi_{Gd, d'} \circ (\varepsilon_d)^*\bigr)(h)
  &= \Phi_{Gd, d'}(h \circ \varepsilon_d) = G(h \circ \varepsilon_d) \circ \eta_{Gd} \\
  &= Gh \circ (G\varepsilon_d \circ \eta_{Gd}) = Gh \circ \mathrm{id}_{Gd} = Gh.
\end{aligned}
$$

即下方三角形在 $\mathbf{Set}$ 中交换：

```mermaid
flowchart LR
    n0_0["D(d, d')"]
    n0_1["D(FGd, d')"]
    n1_1["C(Gd, Gd')"]
    n0_0 -->|"(ε_d)^*"| n0_1
    n0_0 -->|"G_d, d'"| n1_1
    n0_1 -->|"\Phi_Gd, d' \sim"| n1_1
```

因为垂直箭头 $\Phi_{Gd, d'}$ 是双射，故局部态射集映射 $G_{d, d'}$ 与前复合映射 $(\varepsilon_d)^*$ 具有完全相同的单射性与双射性。

**(a) $G$ 忠实 $\iff$ 对一切 $d \in \mathcal{D}$，$\varepsilon_d$ 是满态射。**
按定义 3.5 与定义 1.16(2)，直接写出等价链：

$$
\begin{aligned}
G \text{ 忠实}
  &\iff \forall d, d' \in \mathcal{D},\; G_{d, d'} : \mathcal{D}(d, d') \to \mathcal{C}(Gd, Gd') \text{ 是单射} \\
  &\iff \forall d, d' \in \mathcal{D},\; (\varepsilon_d)^* : \mathcal{D}(d, d') \to \mathcal{D}(FGd, d') \text{ 是单射} \\
  &\iff \forall d \in \mathcal{D},\; \varepsilon_d : FGd \to d \text{ 是满态射}.
\end{aligned}
$$

**(b) $G$ 全忠实 $\iff$ 余单位 $\varepsilon$ 是自然同构。**
同样借助上述交换三角形、第 1 章引理 1.15（即米田推论 4.9）以及第 3 章引理 3.7，得等价链：

$$
\begin{aligned}
G \text{ 全忠实}
  &\iff \forall d, d' \in \mathcal{D},\; G_{d, d'} : \mathcal{D}(d, d') \to \mathcal{C}(Gd, Gd') \text{ 是双射} \\
  &\iff \forall d, d' \in \mathcal{D},\; (\varepsilon_d)^* : \mathcal{D}(d, d') \to \mathcal{D}(FGd, d') \text{ 是双射} \\
  &\iff \forall d \in \mathcal{D},\; \varepsilon_d : FGd \to d \text{ 是 }\mathcal{D}\text{ 中的同构} \\
  &\iff \varepsilon : FG \Rightarrow \mathrm{id}_{\mathcal{D}} \text{ 是自然同构}.
\end{aligned}
$$

**6.4.** **(a) 利用 RAPL / LAPC（定理 6.7）证伪伴随的存在性。**

1. **$U : \mathbf{Grp} \to \mathbf{Set}$ 没有右伴随**：
  反证，若存在右伴随 $R : \mathbf{Set} \to \mathbf{Grp}$ 使 $U \dashv R$，则 $U$ 是左伴随。由 LAPC 定理，$U$ 必保持一切余极限，特别必保持**始对象**。但 $\mathbf{Grp}$ 的始对象是平凡群 $\{e\}$，经 $U$ 映出的是单点集 $U(\{e\}) = \{e\}$（基数为 $1$），它不同构于 $\mathbf{Set}$ 的始对象 $\emptyset$（基数为 $0$），矛盾。故 $U : \mathbf{Grp} \to \mathbf{Set}$ 无右伴随。
2. **$U : \mathbf{Field} \to \mathbf{Set}$ 既无左伴随也无右伴随**：
  先注意一个域论基本事实：任何域同态 $\phi : K \to L$ 必保持 $1$ 且为单射，从而两域间存在同态必迫使 $\operatorname{char}(K) = \operatorname{char}(L)$。由于 $\mathbb{F}_2$（特征 $2$）与 $\mathbb{F}_3$（特征 $3$）均属于 $\mathbf{Field}$，故 $\mathbf{Field}$ 既没有始对象（无域可同时映入 $\mathbb{F}_2$ 与 $\mathbb{F}_3$），也没有终对象（$\mathbb{F}_2$ 与 $\mathbb{F}_3$ 无法同时映入同一个域）。
  
- *无左伴随*：若存在 $F \dashv U$，因 $\mathbf{Set}$ 有始对象 $\emptyset$，由 LAPC 定理左伴随 $F$ 保始对象，故 $F(\emptyset)$ 必为 $\mathbf{Field}$ 的始对象，与 $\mathbf{Field}$ 无始对象矛盾。
- *无右伴随*：若存在 $U \dashv R$，因 $\mathbf{Set}$ 有终对象 $1$，由 RAPL 定理右伴随 $R$ 保终对象，故 $R(1)$ 必为 $\mathbf{Field}$ 的终对象，与 $\mathbf{Field}$ 无终对象矛盾。

**(b) 右伴随保单态射，左伴随保满态射。**
设 $F \dashv G : \mathcal{C} \rightleftarrows \mathcal{D}$。

- **右伴随 $G$ 保单态射**：设 $f : X \to Y$ 是 $\mathcal{D}$ 中的单态射。由第 5 章习题 5.2(b)，这等价于方框 $(X, \mathrm{id}_X, \mathrm{id}_X)$ 是 $f$ 与自身的拉回。由 RAPL 定理（定理 6.7），右伴随 $G$ 保持所有拉回且 $G(\mathrm{id}_X) = \mathrm{id}_{GX}$，故像方框 $(GX, \mathrm{id}_{GX}, \mathrm{id}_{GX})$ 仍是 $Gf$ 与自身的拉回；再由习题 5.2(b)，立得 $Gf : GX \to GY$ 是 $\mathcal{C}$ 中的单态射。
- **左伴随 $F$ 保满态射**：由伴随的对偶性，$F \dashv G$ 给出对偶伴随 $G^{\mathrm{op}} \dashv F^{\mathrm{op}} : \mathcal{D}^{\mathrm{op}} \rightleftarrows \mathcal{C}^{\mathrm{op}}$，其中 $F^{\mathrm{op}}$ 是**右伴随**。对 $\mathcal{C}$ 中任意满态射 $e : A \to B$，$e^{\mathrm{op}}$ 是 $\mathcal{C}^{\mathrm{op}}$ 中的单态射，应用前半结论知 $F^{\mathrm{op}}(e^{\mathrm{op}}) = (Fe)^{\mathrm{op}}$ 是 $\mathcal{D}^{\mathrm{op}}$ 中的单态射，即 $Fe : FA \to FB$ 是 $\mathcal{D}$ 中的满态射（亦可等价地由“$e$ 满 $\iff (B, \mathrm{id}_B, \mathrm{id}_B)$ 是 $e$ 与自身的推出”结合 LAPC 保推出直接得出）。

**6.5.** **反证法**：假设具有全部小积的小范畴 $\mathcal{A}$ 不是预序。按预序（瘦范畴）定义，这意味着存在两个对象 $A, B \in \operatorname{Ob}(\mathcal{A})$ 以及两条不同的平行态射 $f, g \in \mathcal{A}(A, B)$（$f \neq g$），从而

$$
|\mathcal{A}(A, B)| \ge 2.
$$

记 $I \coloneqq \operatorname{Mor}(\mathcal{A})$ 为 $\mathcal{A}$ 的全体态射。因为 $\mathcal{A}$ 是**小范畴**，$I$ 是一个小集合。又因 $\mathcal{A}$ 具有全部小积，以 $I$ 为指标集的常值对象族 $(B)_{i \in I}$ 的积必然存在，记此幂对象为

$$
B^I \coloneqq \prod_{i \in I} B \in \operatorname{Ob}(\mathcal{A}).
$$

由积的泛性质，映入 $B^I$ 的态射集与从 $I$ 到 $\mathcal{A}(A, B)$ 的函数集之间存在双射：

$$
\mathcal{A}(A, B^I) \;\cong\; \prod_{i \in I} \mathcal{A}(A, B) = \bigl(\mathcal{A}(A, B)\bigr)^I.
$$

比较集合基数并利用 $|\mathcal{A}(A, B)| \ge 2$，得到

$$
|\mathcal{A}(A, B^I)| = |\mathcal{A}(A, B)|^{|I|} \ge 2^{|I|}.
$$

另一方面，$\mathcal{A}(A, B^I)$ 是全体态射集 $I = \operatorname{Mor}(\mathcal{A})$ 的一个子集，故必然满足 $|\mathcal{A}(A, B^I)| \le |I|$。合并两个不等式，得

$$
2^{|I|} \le |\mathcal{A}(A, B^I)| \le |I|.
$$

然而由集合论中的 **Cantor 定理**，对任意集合 $I$ 恒有 $|I| < 2^{|I|}$，矛盾。

因此对任意对象 $A, B \in \mathcal{A}$ 均有 $|\mathcal{A}(A, B)| \le 1$，即 $\mathcal{A}$ 必为一个**预序集** $(P, \lesssim)$。在预序集中，任意子集 $S \subseteq P$ 的小积恰是其下确界（最大下界 $\bigwedge S$）；在每个同构等价类（$x \lesssim y \land y \lesssim x$）中各取一个代表元即构成 $\mathcal{A}$ 的骨架子范畴 $\mathrm{sk}(\mathcal{A})$，它是一个满足任意子集皆有下确界的**完备偏序集**（从而上确界亦由 $\bigvee S = \bigwedge \{u \mid \forall s \in S,\; s \le u\}$ 自动存在），且 $\mathcal{A} \simeq \mathrm{sk}(\mathcal{A})$。

**6.6.** **(a) 伴随 $(+) \dashv \Delta$ 及其单位、余单位的显式公式。**
设 $\mathcal{C}$ 具全部二元余积，对每对对象 $(A, B)$ 选定余积 $(A + B,\, \iota_1 : A \to A+B,\, \iota_2 : B \to A+B)$。二元余积函子 $(+) : \mathcal{C} \times \mathcal{C} \to \mathcal{C}$ 将态射对 $(f : A \to A',\, g : B \to B')$ 映至 $f + g \coloneqq [\iota'_1 \circ f,\, \iota'_2 \circ g] : A + B \to A' + B'$（由余积泛性质唯一性立知其满足函子律）。对角函子 $\Delta : \mathcal{C} \to \mathcal{C} \times \mathcal{C}$ 满足 $\Delta C = (C, C)$ 与 $\Delta h = (h, h)$。

1. **建立双边自然同构**：对任意 $(A, B) \in \mathcal{C} \times \mathcal{C}$ 与 $C \in \mathcal{C}$，由余积的泛性质（定义 2.5），存在双射
  
$$
\mathcal{C}(A + B, C) \;\xrightarrow{\;\sim\;}\; \mathcal{C}(A, C) \times \mathcal{C}(B, C) = (\mathcal{C} \times \mathcal{C})\bigl((A, B),\, \Delta C\bigr),
$$

  显式转置为 $k^\flat \coloneqq (k \circ \iota_1,\, k \circ \iota_2)$，其逆为 $(k_1, k_2)^\sharp \coloneqq [k_1, k_2]$。验证双边自然性：对任意 $(f, g) : (A', B') \to (A, B)$、$h : C \to C'$ 及 $k : A + B \to C$，利用 $(f+g) \circ \iota'_1 = \iota_1 \circ f$ 与 $(f+g) \circ \iota'_2 = \iota_2 \circ g$ 算得
  
$$
\begin{aligned}
\bigl(h \circ k \circ (f + g)\bigr)^\flat
    &= \bigl(h \circ k \circ (f+g) \circ \iota'_1,\; h \circ k \circ (f+g) \circ \iota'_2\bigr) \\
    &= \bigl(h \circ k \circ \iota_1 \circ f,\; h \circ k \circ \iota_2 \circ g\bigr)
     = \Delta h \circ k^\flat \circ (f, g).
\end{aligned}
$$

  故 $(+) \dashv \Delta$。
2. **单位 $\eta : \mathrm{id}_{\mathcal{C}\times\mathcal{C}} \Rightarrow \Delta \circ (+)$**：按定理 6.1 的构造公式 $\eta_{(A,B)} \coloneqq (\mathrm{id}_{A+B})^\flat$，得
  
$$
\eta_{(A, B)} = (\mathrm{id}_{A+B} \circ \iota_1,\; \mathrm{id}_{A+B} \circ \iota_2) = (\iota_1,\, \iota_2) : (A, B) \longrightarrow (A + B,\, A + B),
$$

  即一对典范余投影（注入态射）。
3. **余单位 $\varepsilon : (+) \circ \Delta \Rightarrow \mathrm{id}_{\mathcal{C}}$**：按公式 $\varepsilon_C \coloneqq (\mathrm{id}_{\Delta C})^\sharp = (\mathrm{id}_C, \mathrm{id}_C)^\sharp$，得
  
$$
\varepsilon_C = [\mathrm{id}_C,\, \mathrm{id}_C] : C + C \longrightarrow C,
$$

  即把左右两份 $C$ 折叠回同一份 $C$ 的**余对角 / 折叠态射**（codiagonal / fold） $\nabla_C$。
4. **检验两条三角恒等式**：
  
$$
\begin{aligned}
\varepsilon_{A+B} \circ (\iota_1 + \iota_2)
      &= [\mathrm{id}_{A+B}, \mathrm{id}_{A+B}] \circ [\iota^{\mathrm{L}} \circ \iota_1,\, \iota^{\mathrm{R}} \circ \iota_2] \\
      &= [\iota_1, \iota_2] = \mathrm{id}_{A+B}, \\
    \Delta(\varepsilon_C) \circ \eta_{(C,C)}
      &= \bigl([\mathrm{id}_C,\mathrm{id}_C],\, [\mathrm{id}_C,\mathrm{id}_C]\bigr) \circ (\iota_1, \iota_2) \\
      &= (\mathrm{id}_C, \mathrm{id}_C) = \mathrm{id}_{\Delta C}.
\end{aligned}
$$

**(b) 基于 `Adjunction` 的 `State` 单子与 `Store` 余单子实现及单位律推导。**
设左伴随 $F = \texttt{(,) s}$、右伴随 $G = \texttt{(->) s}$。以下 Haskell 代码完全不展开闭包，仅通过第 6.5 节的 `unit`、`counit` 与 `fmap` 实现 `State` 单子与 `Store` 余单子的全部核心操作（并附一般化的 `Adjunction f u` 版本）：

```haskell
{-# LANGUAGE MultiParamTypeClasses, FunctionalDependencies #-}

class (Functor f, Functor u) => Adjunction f u | f -> u, u -> f where
  unit   :: a -> u (f a)
  counit :: f (u a) -> a

instance Adjunction ((,) s) ((->) s) where
  unit a       = \s -> (s, a)
  counit (s,f) = f s

-- 1. State 单子: T a = u (f a) = s -> (s, a)
newtype State s a = State { runState :: s -> (s, a) }

stateFmap :: (a -> b) -> State s a -> State s b
stateFmap g (State m) = State (fmap (fmap g) m)         -- u(f(g))

stateReturn :: a -> State s a
stateReturn a = State (unit a)                          -- 伴随单位 eta

stateJoin :: State s (State s a) -> State s a
stateJoin (State mm) =
  State (fmap counit (fmap (fmap runState) mm))         -- 乘法 u(eps)

stateBind :: State s a -> (a -> State s b) -> State s b
stateBind m k = stateJoin (stateFmap k m)               -- join . fmap k

-- 更一般地，对任意 Adjunction f u，纯无点实现 T = u . f:
adjReturn :: Adjunction f u => a -> u (f a)
adjReturn = unit

adjJoin :: Adjunction f u => u (f (u (f a))) -> u (f a)
adjJoin = fmap counit                                   -- 外层 fmap 属右伴随 u

adjBind :: Adjunction f u => u (f a) -> (a -> u (f b)) -> u (f b)
adjBind m k = adjJoin (fmap (fmap k) m)                 -- u(eps) . u(f(k))

-- 2. Store 余单子: W a = f (u a) = (s, s -> a)
newtype Store s a = Store { runStore :: (s, s -> a) }

storeExtract :: Store s a -> a
storeExtract (Store w) = counit w                       -- 伴随余单位 eps

storeDuplicate :: Store s a -> Store s (Store s a)
storeDuplicate (Store w) =
  Store (fmap (fmap Store) (fmap unit w))               -- 余乘法 f(eta)

-- 一般无点形式 W = f . u:
adjExtract :: Adjunction f u => f (u a) -> a
adjExtract = counit

adjDuplicate :: Adjunction f u => f (u a) -> f (u (f (u a)))
adjDuplicate = fmap unit                                -- 外层 fmap 属左伴随 f
```

**证明单子左右单位律精确来自伴随的两条三角恒等式**：
记单子自函子 $T \coloneqq G F$（即 `u . f`），其单位为 $\eta : \mathrm{id} \Rightarrow GF$（`adjReturn = unit`），乘法为 $\mu \coloneqq G \varepsilon F : GFGF \Rightarrow GF$（`adjJoin = fmap counit`）。

1. **单子右单位律 $\mu \circ T\eta = \mathrm{id}_T$（对应 `adjJoin . fmap (fmap unit) = id`）**：对任意对象 $a$，利用右伴随 $G$ 的函子律与**第一条三角恒等式** $\varepsilon_{Fa} \circ F\eta_a = \mathrm{id}_{Fa}$ 计算：
  
$$
\mu_a \circ T(\eta_a) = G(\varepsilon_{Fa}) \circ GF(\eta_a) = G\bigl(\varepsilon_{Fa} \circ F\eta_a\bigr) = G(\mathrm{id}_{Fa}) = \mathrm{id}_{GFa}.
$$
2. **单子左单位律 $\mu \circ \eta T = \mathrm{id}_T$（对应 `adjJoin . unit = id`）**：对任意对象 $a$，在**第二条三角恒等式** $G\varepsilon_d \circ \eta_{Gd} = \mathrm{id}_{Gd}$ 中取 $d = Fa$，立即得到：
  
$$
\mu_a \circ \eta_{Ta} = G(\varepsilon_{Fa}) \circ \eta_{G(Fa)} = (G\varepsilon \circ \eta G)_{Fa} = \mathrm{id}_{GFa}.
$$
3. **翻译为 `bind (>>=)` 形式的单子单位律**（其中 `m >>= k = adjJoin (fmap (fmap k) m)`）：
  
- *左单位律 `adjReturn x >>= k = k x`*：先由 $\eta$ 的自然性 $T k \circ \eta_a = \eta_{Tb} \circ k$ 得 `fmap (fmap k) (unit x) = unit (k x)`，再应用上述单子左单位律 $\mu_b \circ \eta_{Tb} = \mathrm{id}_{Tb}$ 即得 `adjJoin (unit (k x)) = k x`；
- *右单位律 `m >>= adjReturn = m`*：展开即 `adjJoin (fmap (fmap unit) m) = m`，直接就是上述单子右单位律 $\mu_a \circ T(\eta_a) = \mathrm{id}_{Ta}$。

（对偶地，`Store` 余单子 $W = FG$ 的两条余单位律 $\varepsilon_{FGa} \circ F(\eta_{Ga}) = \mathrm{id}_{FGa}$ 与 $F(G\varepsilon_a \circ \eta_{Ga}) = \mathrm{id}_{FGa}$ 也精确对应同一对伴随三角恒等式。）

## 第 7 章

**7.1.** **第一部分：验证有限支撑概率分布三元组 $(\mathcal{D}, \delta, E)$ 为 $\mathbf{Set}$ 上的单子。**

回忆对集合 $X$，$\mathcal{D}(X) = \{p \colon X \to [0,1] \mid \operatorname{supp}(p)\text{ 有限},\; \sum_{x \in X} p(x) = 1\}$；对映射 $f \colon X \to Y$，推送映射 $\mathcal{D}f(p)(y) = \sum_{x \in f^{-1}(y)} p(x)$（对有限支撑分布，求和仅涉及有限项，且 $\sum_{y \in Y} \mathcal{D}f(p)(y) = \sum_{x \in X} p(x) = 1$）。易验 $\mathcal{D}(\mathrm{id}_X) = \mathrm{id}_{\mathcal{D}X}$ 且 $\mathcal{D}(g \circ f) = \mathcal{D}g \circ \mathcal{D}f$，故 $\mathcal{D}$ 是自函子。又单位 $\delta_X(x) = \delta_x$ 与乘法 $E_X(\pi)(x) = \sum_{p \in \mathcal{D}X} \pi(p)\,p(x)$ 皆自然（对 $f \colon X \to Y$，有 $\mathcal{D}f(\delta_x) = \delta_{f(x)}$ 及

$$
\begin{aligned}
\mathcal{D}f(E_X(\pi))(y)
&= \sum_{x \in f^{-1}(y)} \sum_{p \in \mathcal{D}X} \pi(p)\,p(x)
 = \sum_{p \in \mathcal{D}X} \pi(p)\,(\mathcal{D}f(p))(y) \\
&= \sum_{q \in \mathcal{D}Y} \Bigl(\sum_{\mathcal{D}f(p) = q} \pi(p)\Bigr) q(y)
 = E_Y(\mathcal{D}^2 f(\pi))(y),
\end{aligned}
$$

其中因 $\pi$ 与每个 $p$ 均有限支撑，所有求和均是有限和，可自由换序与分组）。

下面逐条验证定义 7.1 的三条单子公理。任取集合 $X$、分布 $p \in \mathcal{D}X$、三阶分布 $\Pi \in \mathcal{D}^3 X$ 与点 $x \in X$：

1. **左单位律** $E_X \circ \delta_{\mathcal{D}X} = \mathrm{id}_{\mathcal{D}X}$：因为 $\delta_{\mathcal{D}X}(p) = \delta_p$ 仅在 $q = p$ 处取 $1$，其余皆为 $0$，故
  
$$
\bigl(E_X(\delta_{\mathcal{D}X}(p))\bigr)(x) = E_X(\delta_p)(x) = \sum_{q \in \mathcal{D}X} \delta_p(q)\,q(x) = 1 \cdot p(x) = p(x).
$$
2. **右单位律** $E_X \circ \mathcal{D}\delta_X = \mathrm{id}_{\mathcal{D}X}$：由于 $\delta_X \colon X \to \mathcal{D}X$ 是单射，对任意 $q \in \mathcal{D}X$，当 $q = \delta_y$（$y \in X$）时 $(\mathcal{D}\delta_X(p))(\delta_y) = p(y)$，否则为 $0$。因此
  
$$
\bigl(E_X(\mathcal{D}\delta_X(p))\bigr)(x)
  = \sum_{q \in \mathcal{D}X} (\mathcal{D}\delta_X(p))(q)\,q(x)
  = \sum_{y \in X} p(y)\,\delta_y(x) = p(x).
$$
3. **结合律** $E_X \circ \mathcal{D}E_X = E_X \circ E_{\mathcal{D}X}$：先算右端，由 $E_{\mathcal{D}X}(\Pi)(p) = \sum_{\pi \in \mathcal{D}^2 X} \Pi(\pi)\,\pi(p)$ 及有限求和换序，得
  
$$
\begin{aligned}
\bigl(E_X(E_{\mathcal{D}X}(\Pi))\bigr)(x)
  &= \sum_{p \in \mathcal{D}X} \Bigl(\sum_{\pi \in \mathcal{D}^2 X} \Pi(\pi)\,\pi(p)\Bigr) p(x) \\
  &= \sum_{\pi \in \mathcal{D}^2 X} \sum_{p \in \mathcal{D}X} \Pi(\pi)\,\pi(p)\,p(x).
\end{aligned}
$$

  再算左端，按推送定义 $(\mathcal{D}E_X(\Pi))(q) = \sum_{\pi \in \mathcal{D}^2 X,\, E_X(\pi)=q} \Pi(\pi)$，故
  
$$
\begin{aligned}
\bigl(E_X(\mathcal{D}E_X(\Pi))\bigr)(x)
  &= \sum_{q \in \mathcal{D}X} \Bigl(\sum_{E_X(\pi) = q} \Pi(\pi)\Bigr) q(x) \\
  &= \sum_{\pi \in \mathcal{D}^2 X} \Pi(\pi)\,\bigl(E_X(\pi)\bigr)(x)
   = \sum_{\pi \in \mathcal{D}^2 X} \sum_{p \in \mathcal{D}X} \Pi(\pi)\,\pi(p)\,p(x).
\end{aligned}
$$

  两端完全一致，故 $(\mathcal{D}, \delta, E)$ 是单子。

**第二部分：证明列表单子 $L(X) = \coprod_{n \ge 0} X^n$ 满足 $\mathbf{Set}^L \cong \mathbf{Mon}$。**

列表单子的单位为 $\eta_X(x) = [x]$，乘法 $\mu_X \colon L^2 X \to L X$ 为列表拼接展平。我们构造互逆函子 $\Phi \colon \mathbf{Set}^L \to \mathbf{Mon}$ 与 $\Psi \colon \mathbf{Mon} \to \mathbf{Set}^L$。

**构造 $\Phi$**：给定 $L$-代数 $(A, a \colon LA \to A)$，令单位元 $e \coloneqq a([])$，二元运算 $x \cdot y \coloneqq a([x, y])$。

- 由代数单位律，$a([x]) = a(\eta_A(x)) = x$ 对一切 $x \in A$ 成立。
- **结合律**：对任意 $x, y, z \in A$，列表的列表 $[[x, y], [z]]$ 与 $[[x], [y, z]]$ 经 $\mu_A$ 展平后均等于 $[x, y, z]$。应用代数结合律 $a \circ La = a \circ \mu_A$ 于二者，得
  
$$
\begin{aligned}
(x \cdot y) \cdot z
  &= a\bigl([a([x,y]), a([z])]\bigr) = a\bigl(La([[x,y],[z]])\bigr) \\
  &= a\bigl(\mu_A([[x,y],[z]])\bigr) = a([x,y,z]) \\
  &= a\bigl(\mu_A([[x],[y,z]])\bigr) = a\bigl(La([[x],[y,z]])\bigr) \\
  &= a\bigl([a([x]), a([y,z])]\bigr) = x \cdot (y \cdot z).
\end{aligned}
$$
- **左右单位律**：将 $a \circ La = a \circ \mu_A$ 分别作用于 $[[], [x]]$ 与 $[[x], []]$，得
  
$$
\begin{aligned}
e \cdot x &= a\bigl([a([]), a([x])]\bigr) = a\bigl(\mu_A([[], [x]])\bigr) = a([x]) = x, \\
  x \cdot e &= a\bigl(\mu_A([[x], []])\bigr) = a([x]) = x.
\end{aligned}
$$

故 $\Phi(A, a) \coloneqq (A, \cdot, e)$ 是幺半群。对 $L$-代数同态 $f \colon (A, a) \to (B, b)$（即 $f \circ a = b \circ Lf$），分别在 $[]$ 与 $[x, y]$ 处取值立得 $f(e_A) = f(a([])) = b([]) = e_B$ 与 $f(x \cdot y) = f(a([x,y])) = b([f(x), f(y)]) = f(x) \cdot f(y)$，故 $\Phi(f) \coloneqq f$ 为幺半群同态。

**构造 $\Psi$**：给定幺半群 $(M, \cdot, e)$，定义结构映射 $a_M \colon LM \to M$ 为 $a_M([]) = e$ 且对 $n \ge 1$ 令 $a_M([x_1, \dots, x_n]) = x_1 \cdot x_2 \cdots x_n$（由幺半群广义结合律良定义）。显然 $a_M(\eta_M(x)) = a_M([x]) = x$；对任意列表的列表 $[w_1, \dots, w_k] \in L^2 M$，由广义结合律与单位律（空列表贡献单位元 $e$），先各自连乘再连乘的结果与先展平再连乘完全一致，即 $a_M \circ L(a_M) = a_M \circ \mu_M$。对幺半群同态 $f \colon M \to N$，对列表长度 $n$ 归纳立得 $f \circ a_M = a_N \circ Lf$，故 $\Psi(M) \coloneqq (M, a_M)$ 与 $\Psi(f) \coloneqq f$ 构成函子。

**验证互逆**：显然 $\Phi \circ \Psi = \mathrm{id}_{\mathbf{Mon}}$。反之，给定任意 $L$-代数 $(A, a)$，记 $\Phi(A,a) = (A, \cdot, e)$，对列表长度 $n$ 归纳证明 $a([x_1, \dots, x_n]) = a_{\Phi(A,a)}([x_1, \dots, x_n])$：$n = 0, 1, 2$ 由定义与单位律直接成立；对 $n \ge 3$，注意到 $[x_1, \dots, x_n] = \mu_A([[x_1, \dots, x_{n-1}], [x_n]])$，应用结合律与归纳假设得

$$
\begin{aligned}
a([x_1, \dots, x_n])
&= a\bigl([a([x_1, \dots, x_{n-1}]), a([x_n])]\bigr) \\
&= (x_1 \cdots x_{n-1}) \cdot x_n = a_{\Phi(A,a)}([x_1, \dots, x_n]).
\end{aligned}
$$

因此 $\Psi \circ \Phi = \mathrm{id}_{\mathbf{Set}^L}$，即 $\mathbf{Set}^L \cong \mathbf{Mon}$。

**7.2.** **第一部分：补全命题 7.6 中 $F_T$ 与 $U_T$ 的函子性验证。**

回忆 $F_T(X) = X,\; F_T(f \colon X \to Y) = \eta_Y \circ f$；$U_T(Y) = TY,\; U_T(k \colon X \to TY) = \mu_Y \circ Tk$。

1. **$F_T \colon \mathcal{C} \to \mathcal{C}_T$ 保持恒等与复合**：
  对任意 $X \in \mathcal{C}$，$F_T(\mathrm{id}_X) = \eta_X \circ \mathrm{id}_X = \eta_X = \mathrm{id}^{\mathrm{kl}}_X$。
  对任意可复合态射 $f \colon X \to Y$ 与 $g \colon Y \to Z$，依次利用 $T$ 的函子性、单子右单位律 $\mu_Z \circ T\eta_Z = \mathrm{id}_{TZ}$ 以及 $\eta$ 对 $g$ 的自然性 $Tg \circ \eta_Y = \eta_Z \circ g$，计算得
  
$$
\begin{aligned}
F_T(g) \circ_{\mathrm{kl}} F_T(f)
  &= \mu_Z \circ T(\eta_Z \circ g) \circ (\eta_Y \circ f)
   = (\mu_Z \circ T\eta_Z) \circ (Tg \circ \eta_Y) \circ f \\
  &= \mathrm{id}_{TZ} \circ (\eta_Z \circ g) \circ f
   = \eta_Z \circ (g \circ f) = F_T(g \circ f).
\end{aligned}
$$
2. **$U_T \colon \mathcal{C}_T \to \mathcal{C}$ 保持恒等与复合**：
  对任意 $X \in \mathcal{C}_T$，由单子右单位律得 $U_T(\mathrm{id}^{\mathrm{kl}}_X) = U_T(\eta_X) = \mu_X \circ T\eta_X = \mathrm{id}_{TX} = \mathrm{id}_{U_T X}$。
  对任意可复合的 Kleisli 态射 $f \colon X \to TY$ 与 $g \colon Y \to TZ$，依次利用 $T$ 的函子性、单子结合律 $\mu_Z \circ T\mu_Z = \mu_Z \circ \mu_{TZ}$ 以及 $\mu$ 对 $g \colon Y \to TZ$ 的自然性 $\mu_{TZ} \circ T^2 g = Tg \circ \mu_Y$，计算得
  
$$
\begin{aligned}
U_T(g \circ_{\mathrm{kl}} f)
  &= \mu_Z \circ T(\mu_Z \circ Tg \circ f)
   = \mu_Z \circ T\mu_Z \circ T^2 g \circ Tf \\
  &= \mu_Z \circ \mu_{TZ} \circ T^2 g \circ Tf
   = \mu_Z \circ Tg \circ \mu_Y \circ Tf
   = U_T(g) \circ U_T(f).
\end{aligned}
$$

**第二部分：验证 Eilenberg–Moore 伴随转置显式公式。**

在命题 7.10 中，伴随 $F^T \dashv U^T$ 的单位为 $\eta_X \colon X \to U^T F^T X = TX$，余单位为 $\varepsilon_{(A,a)} = a \colon (TA, \mu_A) \to (A, a)$。按第 6 章的单位–余单位转置公式，两个方向的映射分别为

$$
\Phi \colon \mathcal{C}(X, A) \to \mathcal{C}^T\bigl((TX, \mu_X), (A, a)\bigr), \qquad
\Phi(f) \coloneqq \varepsilon_{(A,a)} \circ F^T(f) = a \circ Tf,
$$

$$
\Psi \colon \mathcal{C}^T\bigl((TX, \mu_X), (A, a)\bigr) \to \mathcal{C}(X, A), \qquad
\Psi(g) \coloneqq U^T(g) \circ \eta_X = g \circ \eta_X.
$$

首先检验 $\Phi(f) = a \circ Tf$ 确为 $T$-代数同态：利用 $\mu$ 对 $f$ 的自然性与 $(A,a)$ 的结合律，有

$$
(a \circ Tf) \circ \mu_X = a \circ \mu_A \circ T^2 f = a \circ Ta \circ T^2 f = a \circ T(a \circ Tf).
$$

其次直接验证 $\Phi$ 与 $\Psi$ 互为逆映射：

- 对任意 $f \colon X \to A$，由 $\eta$ 自然性与 $(A,a)$ 的单位律得
  
$$
\Psi(\Phi(f)) = a \circ Tf \circ \eta_X = a \circ \eta_A \circ f = \mathrm{id}_A \circ f = f.
$$
- 对任意 $T$-代数同态 $g \colon (TX, \mu_X) \to (A, a)$，利用同态条件 $a \circ Tg = g \circ \mu_X$ 与单子右单位律得
  
$$
\Phi(\Psi(g)) = a \circ T(g \circ \eta_X) = a \circ Tg \circ T\eta_X = g \circ \mu_X \circ T\eta_X = g \circ \mathrm{id}_{TX} = g.
$$

最后检验自然性：对 $h \colon X' \to X$ 与代数同态 $k \colon (A,a) \to (B,b)$，直接计算 $\Psi(k \circ g \circ Th) = k \circ g \circ Th \circ \eta_{X'} = k \circ g \circ \eta_X \circ h = k \circ \Psi(g) \circ h$（用 $\eta$ 自然性），故 $\Psi$ 与 $\Phi$ 均关于 $X$ 与 $(A,a)$ 自然。

**7.3.** **第一部分：证明三款等价。**

- **(i) $\Rightarrow$ (ii)**：若 $\mu \colon T^2 \Rightarrow T$ 为自然同构，则它既是 $\operatorname{End}(\mathcal{C})$ 中的单态射，其每个分量 $\mu_X$ 亦是 $\mathcal{C}$ 中的单态射。
- **(ii) $\Rightarrow$ (iii)**：由单子左右单位律，$\mu \circ (\eta T) = \mathrm{id}_T = \mu \circ (T\eta)$。因为 $\mu$ 是单态射（无论在 $\operatorname{End}(\mathcal{C})$ 中还是逐分量地），左消去 $\mu$ 即得 $\eta T = T\eta$。
- **(iii) $\Rightarrow$ (i)**：假设 $\eta T = T\eta$。我们证明 $\eta T \colon T \Rightarrow T^2$ 是 $\mu$ 的双边逆。由左单位律已有 $\mu \circ (\eta T) = \mathrm{id}_T$。对另一方向，在任意对象 $X \in \mathcal{C}$ 上，对态射 $\mu_X \colon T^2 X \to TX$ 应用自然变换 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T$ 的自然性，得 $\eta_{TX} \circ \mu_X = T\mu_X \circ \eta_{T^2 X}$。再将假设 $\eta T = T\eta$ 在对象 $TX$ 处取值，得 $\eta_{T^2 X} = (\eta T)_{TX} = (T\eta)_{TX} = T\eta_{TX}$。代入上式并利用单子左单位律：
  
$$
\begin{aligned}
(\eta T)_X \circ \mu_X
  &= \eta_{TX} \circ \mu_X = T\mu_X \circ \eta_{T^2 X} = T\mu_X \circ T\eta_{TX} \\
  &= T(\mu_X \circ \eta_{TX}) = T(\mathrm{id}_{TX}) = \mathrm{id}_{T^2 X}.
\end{aligned}
$$

  故 $(\eta T) \circ \mu = \mathrm{id}_{T^2}$，从而 $\mu$ 是自然同构，其逆为 $\eta T = T\eta$。

**第二部分：幂等单子代数的刻画与等价 $\mathcal{C}^T \simeq \mathcal{C}_T$。**

假设 $T$ 幂等（故上述 (i)–(iii) 皆成立，特别有 $\mu^{-1} = \eta T = T\eta$）。

1. **（$\Rightarrow$）**设 $(C, a \colon TC \to C)$ 为 $T$-代数。单位律已给出 $a \circ \eta_C = \mathrm{id}_C$。对另一复合 $\eta_C \circ a$，依次利用 $\eta$ 对 $a \colon TC \to C$ 的自然性、条件 $\eta_{TC} = T\eta_C$ 以及 $a \circ \eta_C = \mathrm{id}_C$，一步算出：
  
$$
\eta_C \circ a = Ta \circ \eta_{TC} = Ta \circ T\eta_C = T(a \circ \eta_C) = T(\mathrm{id}_C) = \mathrm{id}_{TC}.
$$

  因此 $\eta_C$ 是同构，且代数结构映射必然唯一等于 $a = \eta_C^{-1}$。
2. **（$\Leftarrow$）**反之，若 $\eta_C \colon C \to TC$ 是同构，令 $a \coloneqq \eta_C^{-1} \colon TC \to C$。显然 $a \circ \eta_C = \mathrm{id}_C$。为验证结合律 $a \circ \mu_C = a \circ Ta$，将两边右乘同构 $\eta_{TC} = T\eta_C$：
  
$$
(a \circ \mu_C) \circ \eta_{TC} = a \circ \mathrm{id}_{TC} = a, \qquad
  (a \circ Ta) \circ T\eta_C = a \circ T(a \circ \eta_C) = a \circ T(\mathrm{id}_C) = a.
$$

  因 $\eta_{TC} = T\eta_C$ 可逆，立得 $a \circ \mu_C = a \circ Ta$，故 $(C, \eta_C^{-1})$ 为 $T$-代数。
3. **证明 $\mathcal{C}_T \simeq \mathcal{C}^T$**：由定理 7.11，比较函子 $\Phi = K \circ J \colon \mathcal{C}_T \to \mathcal{C}^T$（对象上将 $X$ 映为自由代数 $(TX, \mu_X)$）恒为全忠实函子。现证其本质满：任取 $(C, a) \in \mathcal{C}^T$，由第 1 步知 $\eta_C \colon C \to TC$ 为同构且 $a = \eta_C^{-1}$。检验 $\eta_C$ 是 $(C, a) \to (TC, \mu_C)$ 的 $T$-代数同态：
  
$$
\mu_C \circ T\eta_C = \mathrm{id}_{TC} = \eta_C \circ \eta_C^{-1} = \eta_C \circ a.
$$

  因其底层态射 $\eta_C$ 可逆，其逆 $a = \eta_C^{-1}$ 亦满足 $a \circ \mu_C = a \circ Ta$，故 $\eta_C \colon (C, a) \xrightarrow{\cong} (TC, \mu_C) = \Phi(C)$ 是 $\mathcal{C}^T$ 中的同构。因此 $\Phi$ 既全忠实又本质满，构成范畴等价 $\mathcal{C}_T \simeq \mathcal{C}^T$。

**7.4.** 记 $\mathbf{CSLat}$ 为完备并半格（每个子集均有上确界 $\bigvee S$ 的偏序集）与保任意并映射所构成的范畴。我们在 $\mathbf{Set}^{\mathcal{P}}$ 与 $\mathbf{CSLat}$ 之间建立显式同构。

**第一步：从 $\mathcal{P}$-代数构造完备并半格。**
设 $(A, a \colon \mathcal{P}A \to A)$ 为 $\mathcal{P}$-代数，即对任意 $x \in A$ 有 $a(\{x\}) = x$，且对任意子集族 $\mathcal{U} \subseteq \mathcal{P}A$ 有结合律

$$
a\Bigl(\bigcup_{S \in \mathcal{U}} S\Bigr) = a\bigl(\{a(S) \mid S \in \mathcal{U}\}\bigr).
$$

在 $A$ 上定义二元关系 $x \le y \iff a(\{x, y\}) = y$。逐条验证偏序公理：

- **自反性**：$a(\{x, x\}) = a(\{x\}) = x$，故 $x \le x$。
- **反对称性**：若 $x \le y$ 且 $y \le x$，则 $y = a(\{x, y\}) = a(\{y, x\}) = x$。
- **传递性**：若 $x \le y$ 且 $y \le z$，则 $a(\{x, y\}) = y$ 且 $a(\{y, z\}) = z$。对集族 $\{\{x\}, \{y, z\}\}$ 与 $\{\{x, y\}, \{z\}\}$ 分别应用结合律：
  
$$
\begin{aligned}
a(\{x, z\})
  &= a\bigl(\{a(\{x\}),\, a(\{y, z\})\}\bigr) = a(\{x, y, z\}) \\
  &= a\bigl(\{a(\{x, y\}),\, a(\{z\})\}\bigr) = a(\{y, z\}) = z,
\end{aligned}
$$

  故 $x \le z$。

现证对任意子集 $S \subseteq A$，$a(S)$ 是 $S$ 在 $(A, \le)$ 中的最小上界 $\bigvee S$：

- **上界性**：对任意 $x \in S$，有 $\{x\} \cup S = S$。对 $\{\{x\}, S\}$ 应用结合律得
  
$$
a\bigl(\{x, a(S)\}\bigr) = a\bigl(\{a(\{x\}), a(S)\}\bigr) = a(\{x\} \cup S) = a(S),
$$

  即 $x \le a(S)$。
- **最小性**：设 $u \in A$ 是 $S$ 的任意上界（即 $\forall x \in S,\; a(\{x, u\}) = u$）。
  若 $S = \emptyset$，对 $\{\emptyset, \{u\}\}$ 应用结合律得
  
$$
a\bigl(\{a(\emptyset), u\}\bigr) = a\bigl(\{a(\emptyset), a(\{u\})\}\bigr) = a(\emptyset \cup \{u\}) = a(\{u\}) = u,
$$

  即 $a(\emptyset) \le u$（$a(\emptyset)$ 为最小元 $\bot$）。
  若 $S \neq \emptyset$，对非空集族 $\mathcal{U} = \{\{x, u\} \mid x \in S\}$（其并恰好为 $S \cup \{u\}$）应用结合律得
  
$$
\begin{aligned}
a\bigl(\{a(S), u\}\bigr)
  &= a\bigl(\{a(S), a(\{u\})\}\bigr) = a(S \cup \{u\}) \\
  &= a\Bigl(\bigcup_{x \in S} \{x, u\}\Bigr)
   = a\bigl(\{a(\{x, u\}) \mid x \in S\}\bigr) = a(\{u\}) = u,
\end{aligned}
$$

  即 $a(S) \le u$。故 $a(S) = \bigvee S$，$(A, \le)$ 是完备并半格。

**第二步：从完备并半格构造 $\mathcal{P}$-代数。**
给定完备并半格 $(A, \le)$，定义 $a(S) \coloneqq \bigvee S$。显然 $a(\{x\}) = \bigvee\{x\} = x$。对任意集族 $\mathcal{U} \subseteq \mathcal{P}A$，记 $u = \bigvee_{S \in \mathcal{U}} (\bigvee S)$ 与 $v = \bigvee (\bigcup_{S \in \mathcal{U}} S)$：

- 对任意 $x \in \bigcup \mathcal{U}$，存在 $S \in \mathcal{U}$ 使 $x \in S$，故 $x \le \bigvee S \le u$，由 $v$ 的最小上界性得 $v \le u$；
- 对任意 $S \in \mathcal{U}$ 与 $x \in S$，有 $x \in \bigcup \mathcal{U}$ 故 $x \le v$，从而 $\bigvee S \le v$，再对 $S \in \mathcal{U}$ 取上确界得 $u \le v$。

由反对称性得 $u = v$，即 $a \circ \mathcal{P}a = a \circ \bigcup$，故 $(A, \bigvee)$ 是 $\mathcal{P}$-代数。显然两步构造在对象上互逆（$\bigvee\{x,y\} = y \iff x \le y$）。

**第三步：同态的精确对应。**
对两个 $\mathcal{P}$-代数 $(A, \bigvee)$ 与 $(B, \bigvee)$，映射 $f \colon A \to B$ 是 $\mathcal{P}$-代数同态当且仅当 $f \circ a_A = a_B \circ \mathcal{P}f$，即对任意子集 $S \subseteq A$ 有

$$
f\Bigl(\bigvee S\Bigr) = \bigvee \{f(x) \mid x \in S\},
$$

这正是保任意并映射的定义（自动保序：若 $x \le y$ 则 $f(y) = f(\bigvee\{x, y\}) = f(x) \vee f(y)$，故 $f(x) \le f(y)$）。由此 $\mathbf{Set}^{\mathcal{P}} \cong \mathbf{CSLat}$。

**7.5.** **第一部分：分裂余等化子是余等化子且为绝对余极限。**

设 $X \underset{g}{\overset{f}{\rightrightarrows}} Y \xrightarrow{h} Z$ 是范畴 $\mathcal{C}$ 中的分裂余等化子，配备截面 $s \colon Z \to Y$ 与 $t \colon Y \to X$，满足四条等式：

$$
h \circ f = h \circ g, \qquad h \circ s = \mathrm{id}_Z, \qquad g \circ t = \mathrm{id}_Y, \qquad f \circ t = s \circ h.
$$

1. **验证 $h$ 是 $(f, g)$ 的余等化子**：已知 $h \circ f = h \circ g$。任取对象 $W \in \mathcal{C}$ 与态射 $k \colon Y \to W$ 满足 $k \circ f = k \circ g$。
  
- *存在性*：定义 $u \coloneqq k \circ s \colon Z \to W$。直接计算：
    
$$
u \circ h = k \circ s \circ h = k \circ f \circ t = k \circ g \circ t = k \circ \mathrm{id}_Y = k.
$$
- *唯一性*：若另有 $u' \colon Z \to W$ 满足 $u' \circ h = k$，右复合 $s$ 立得
    
$$
u' = u' \circ \mathrm{id}_Z = u' \circ h \circ s = k \circ s = u.
$$

  故 $(Z, h)$ 满足余等化子的泛性质。
2. **验证绝对性**：设 $F \colon \mathcal{C} \to \mathcal{D}$ 为*任意*函子。因函子保持态射复合与恒等态射，对上述四条纯等式施加 $F$ 得
  
$$
\begin{gathered}
Fh \circ Ff = Fh \circ Fg, \qquad Fh \circ Fs = \mathrm{id}_{FZ}, \\
  Fg \circ Ft = \mathrm{id}_{FY}, \qquad Ff \circ Ft = Fs \circ Fh.
\end{gathered}
$$

  这说明 $FX \underset{Fg}{\overset{Ff}{\rightrightarrows}} FY \xrightarrow{Fh} FZ$ 连同 $(Fs, Ft)$ 仍是 $\mathcal{D}$ 中的分裂余等化子；由第 1 步即知 $Fh$ 是 $(Ff, Fg)$ 在 $\mathcal{D}$ 中的余等化子。因此分裂余等化子被一切函子保持（绝对余极限）。

**第二部分：$(-)^{\times 2}$ 保持分裂余等化子与 $U \colon \mathbf{Mon} \to \mathbf{Set}$ 的严格单子性。**

首先，二元平方指派 $(-)^{\times 2} \colon \mathbf{Set} \to \mathbf{Set}$（$X \mapsto X \times X,\; f \mapsto f \times f$）是一个函子，由第一部分的绝对余极限结论，它自动保持 $\mathbf{Set}$ 中任意分裂余等化子（同理 $(-)^{\times 3}$ 等任意有限幂函子均保持分裂余等化子）。

其次，遗忘函子 $U \colon \mathbf{Mon} \to \mathbf{Set}$ 存在左伴随（自由幺半群函子 $F(X) = \coprod_{n \ge 0} X^n$）。按 Beck 单子性定理（定理 7.12），只需证明 $U$ **严格创造所有 $U$-分裂对的余等化子**。

设 $f, g \colon (M, m_M, e_M) \rightrightarrows (N, m_N, e_N)$ 是 $\mathbf{Mon}$ 中的平行对，且底层映射 $f, g \colon M \rightrightarrows N$ 在 $\mathbf{Set}$ 中拥有分裂余等化子 $M \underset{g}{\overset{f}{\rightrightarrows}} N \xrightarrow{h} Q$（带截面 $s \colon Q \to N,\; t \colon N \to M$）。注意因 $h \circ s = \mathrm{id}_Q$，$h$ 是分裂满射，从而 $h \times h$ 与 $h \times h \times h$ 皆为满射。

1. **唯一提升幺半群结构到 $Q$**：欲使 $h \colon N \to Q$ 成为幺半群同态，单位元被迫唯一取为 $e_Q \coloneqq h(e_N)$。为构造乘法 $m_Q \colon Q \times Q \to Q$，考察下图：
  
  
  
```mermaid
flowchart LR
    n0_0["M × M"]
    n0_1["N × N"]
    n0_2["Q × Q"]
    n1_0["M"]
    n1_1["N"]
    n1_2["Q"]
    n0_0 -->|"f × f"| n0_1
    n0_0 -->|"g × g"| n0_1
    n0_0 -->|"m_M"| n1_0
    n0_1 -->|"h × h"| n0_2
    n0_1 -->|"m_N"| n1_1
    n0_2 -.->|"∃! m_Q"| n1_2
    n1_0 -->|"f"| n1_1
    n1_0 -->|"g"| n1_1
    n1_1 -->|"h"| n1_2
```

  
  
  因 $f, g$ 为幺半群同态，有 $f \circ m_M = m_N \circ (f \times f)$ 及 $g \circ m_M = m_N \circ (g \times g)$，从而
  
$$
(h \circ m_N) \circ (f \times f) = h \circ f \circ m_M = h \circ g \circ m_M = (h \circ m_N) \circ (g \times g).
$$

  因 $(-)^{\times 2}$ 保持分裂余等化子，顶行 $h \times h$ 是 $(f \times f, g \times g)$ 在 $\mathbf{Set}$ 中的余等化子。故存在**唯一**映射 $m_Q \colon Q \times Q \to Q$ 使 $m_Q \circ (h \times h) = h \circ m_N$（即 $h$ 保持乘法）。

  检验 $(Q, m_Q, e_Q)$ 满足幺半群公理：
  
- *结合律*：利用 $m_Q \circ (h \times h) = h \circ m_N$ 与 $N$ 的结合律，
    
$$
\begin{aligned}
&m_Q \circ (m_Q \times \mathrm{id}_Q) \circ (h \times h \times h) \\
    &\quad= m_Q \circ (h \times h) \circ (m_N \times \mathrm{id}_N) = h \circ m_N \circ (m_N \times \mathrm{id}_N) \\
    &\quad= h \circ m_N \circ (\mathrm{id}_N \times m_N) = m_Q \circ (\mathrm{id}_Q \times m_Q) \circ (h \times h \times h).
\end{aligned}
$$

    因 $h \times h \times h$ 是满射，右消去得 $m_Q \circ (m_Q \times \mathrm{id}_Q) = m_Q \circ (\mathrm{id}_Q \times m_Q)$。
- *单位律*：任取 $q \in Q$，因 $h$ 满存在 $y \in N$ 使 $q = h(y)$，故
    
$$
m_Q(e_Q, q) = m_Q(h(e_N), h(y)) = h(m_N(e_N, y)) = h(y) = q,
$$

    同理 $m_Q(q, e_Q) = q$。

  因此 $(Q, m_Q, e_Q)$ 是使 $h$ 成为幺半群同态的**唯一**对象提升。
2. **验证提升后的 $h$ 是 $\mathbf{Mon}$ 中的余等化子**：任取幺半群 $(W, m_W, e_W)$ 及幺半群同态 $k \colon N \to W$ 满足 $k \circ f = k \circ g$。由 $h$ 在 $\mathbf{Set}$ 中是余等化子，存在唯一集合映射 $u \colon Q \to W$ 使 $u \circ h = k$。检验 $u$ 确为幺半群同态：
  
$$
u(e_Q) = u(h(e_N)) = k(e_N) = e_W,
$$

  
$$
u \circ m_Q \circ (h \times h) = u \circ h \circ m_N = k \circ m_N = m_W \circ (k \times k) = m_W \circ (u \times u) \circ (h \times h),
$$

  由 $h \times h$ 满右消去得 $u \circ m_Q = m_W \circ (u \times u)$。故 $u$ 是唯一的 $\mathbf{Mon}$ 态射，从而 $U$ 严格创造所有 $U$-分裂对的余等化子。按 Beck 单子性定理，$U \colon \mathbf{Mon} \to \mathbf{Set}$ 是严格单子性的。

**7.6.** 以下给出纯标准 Haskell 完整实现（无须任何语言扩展），涵盖 (a) 基于 `Store (Int, Int) Bool` 余单子的康威生命游戏一步演化，以及 (b) 基于 `StreamF` 与展开态射 `ana` 的平方无限流与埃拉托色尼素数无限流。

```haskell
-- =====================================================================
-- (a) 二维 Store 余单子与康威生命游戏
-- =====================================================================
data Store s a = Store (s -> a) s

instance Functor (Store s) where
  fmap f (Store peek pos) = Store (f . peek) pos

class Functor w => Comonad w where
  extract   :: w a -> a
  duplicate :: w a -> w (w a)
  extend    :: (w a -> b) -> w a -> w b
  extend f   = fmap f . duplicate

instance Comonad (Store s) where
  extract   (Store peek pos) = peek pos
  duplicate (Store peek pos) = Store (\s -> Store peek s) pos

-- 8 邻域相对偏移量
neighbors :: [(Int, Int)]
neighbors = [(dx, dy) | dx <- [-1..1], dy <- [-1..1], (dx, dy) /= (0, 0)]

-- 局部演化规则 (余 Kleisli 态射 Store (Int, Int) Bool -> Bool)
rule :: Store (Int, Int) Bool -> Bool
rule st@(Store peek (x, y)) =
  let alive = extract st
      cnt   = length [ () | (dx, dy) <- neighbors, peek (x + dx, y + dy) ]
  in (alive && (cnt == 2 || cnt == 3)) || (not alive && cnt == 3)

-- 全局一步演化: 用 extend 把局部规则平移施加到每个网格坐标
step :: Store (Int, Int) Bool -> Store (Int, Int) Bool
step = extend rule

-- 示例初始网格: 周期为 2 的闪烁器 (Blinker)
blinker :: Store (Int, Int) Bool
blinker = Store (\(x, y) -> y == 0 && (x >= -1 && x <= 1)) (0, 0)

-- 辅助打印 [-r..r] x [-r..r] 窗口
renderGrid :: Int -> Store (Int, Int) Bool -> [String]
renderGrid r (Store peek _) =
  [ [ if peek (x, y) then '#' else '.' | x <- [-r..r] ] | y <- [-r..r] ]

-- =====================================================================
-- (b) StreamF 余代数与展开态射 ana
-- =====================================================================
data StreamF e a = StreamF e a deriving (Show)

instance Functor (StreamF e) where
  fmap f (StreamF e a) = StreamF e (f a)

newtype Fix f = Fix { unFix :: f (Fix f) }

-- 终余代数展开态射: $\operatorname{ana}(\mathrm{coalg}) = \mathrm{out}^{-1} \circ F(\operatorname{ana}(\mathrm{coalg})) \circ \mathrm{coalg}$
ana :: Functor f => (a -> f a) -> a -> Fix f
ana coalg = Fix . fmap (ana coalg) . coalg

-- 1. 自然数平方无限流: 种子 n 产出 n*n, 下一状态为 n+1
squaresCoalg :: Int -> StreamF Int Int
squaresCoalg n = StreamF (n * n) (n + 1)

squaresStream :: Fix (StreamF Int)
squaresStream = ana squaresCoalg 0

-- 2. 埃拉托色尼筛法素数无限流: 种子 (p:ns) 产出素数 p, 筛去 p 的倍数
sieveCoalg :: [Int] -> StreamF Int [Int]
sieveCoalg (p : ns) = StreamF p [ n | n <- ns, n `mod` p /= 0 ]
sieveCoalg []       = error "infinite candidate stream required"

primesStream :: Fix (StreamF Int)
primesStream = ana sieveCoalg [2..]

-- 提取前 k 项以便检验
takeStream :: Int -> Fix (StreamF e) -> [e]
takeStream k (Fix (StreamF e rest))
  | k <= 0    = []
  | otherwise = e : takeStream (k - 1) rest

-- 验证结果:
-- takeStream 6 squaresStream == [0, 1, 4, 9, 16, 25]
-- takeStream 6 primesStream  == [2, 3, 5, 7, 11, 13]
-- renderGrid 1 (step blinker) 将横排三个活细胞翻转为竖排三个活细胞
```

## 第 8 章

**8.1.** **第一部分：沿恒等函子 $\mathrm{id}_{\mathcal{C}}$ 的左、右 Kan 扩张。**

对任意函子 $F \colon \mathcal{C} \to \mathcal{E}$，断言 $\operatorname{Lan}_{\mathrm{id}_{\mathcal{C}}} F = (F, \mathrm{id}_F)$ 且 $\operatorname{Ran}_{\mathrm{id}_{\mathcal{C}}} F = (F, \mathrm{id}_F)$。验证定义 8.1 的泛性质：

- **左 Kan 扩张**：任取函子 $G \colon \mathcal{C} \to \mathcal{E}$ 与自然变换 $\gamma \colon F \Rightarrow G \circ \mathrm{id}_{\mathcal{C}} = G$。条件 $(\alpha\,\mathrm{id}_{\mathcal{C}}) \circ \mathrm{id}_F = \gamma$ 精确化简为 $\alpha = \gamma$，故存在唯一自然变换 $\alpha = \gamma \colon F \Rightarrow G$ 满足分解要求。
- **右 Kan 扩张**：任取 $G \colon \mathcal{C} \to \mathcal{E}$ 与 $\delta \colon G \circ \mathrm{id}_{\mathcal{C}} \Rightarrow F$。条件 $\mathrm{id}_F \circ (\beta\,\mathrm{id}_{\mathcal{C}}) = \delta$ 精确化简为 $\beta = \delta$，故唯一存在 $\beta = \delta \colon G \Rightarrow F$。

**第二部分：左 Kan 扩张的传递性。**

给定 $\mathcal{C} \xrightarrow{J} \mathcal{D} \xrightarrow{K} \mathcal{B}$、$F \colon \mathcal{C} \to \mathcal{E}$，已知 $(G, \zeta \colon F \Rightarrow GJ) = \operatorname{Lan}_J F$。另设 $H \colon \mathcal{B} \to \mathcal{E}$ 与 $\eta \colon G \Rightarrow HK$，记 $\theta \coloneqq (\eta J) \circ \zeta \colon F \Rightarrow HKJ$。

对任意测试函子 $M \colon \mathcal{B} \to \mathcal{E}$，考察如下映射复合：

$$
\begin{aligned}
\operatorname{Fun}(\mathcal{B}, \mathcal{E})(H, M)
&\xrightarrow{\;\Phi_M\;} \operatorname{Fun}(\mathcal{D}, \mathcal{E})(G, MK) \\
&\xrightarrow{\;\Psi_M\;} \operatorname{Fun}(\mathcal{C}, \mathcal{E})(F, MKJ),
\end{aligned}
$$

其中 $\Phi_M(\alpha) \coloneqq (\alpha K) \circ \eta$，而 $\Psi_M(\beta) \coloneqq (\beta J) \circ \zeta$。由自然变换须饰（whiskering）的结合律，直接算出复合映射为

$$
\begin{aligned}
(\Psi_M \circ \Phi_M)(\alpha)
&= \bigl(((\alpha K) \circ \eta) J\bigr) \circ \zeta \\
&= (\alpha KJ) \circ (\eta J) \circ \zeta
 = (\alpha KJ) \circ \theta.
\end{aligned}
$$

由于 $(G, \zeta)$ 是 $F$ 沿 $J$ 的左 Kan 扩张，对每一个测试函子 $MK \in \operatorname{Fun}(\mathcal{D}, \mathcal{E})$，映射 $\Psi_M$ 都是**双射**。根据集合论中双射的基本性质（若 $\Psi_M$ 是双射，则 $\Phi_M$ 是双射当且仅当 $\Psi_M \circ \Phi_M$ 是双射），立刻推得：

$$
\begin{aligned}
(H, \eta) = \operatorname{Lan}_K G
&\iff \forall M \in \operatorname{Fun}(\mathcal{B}, \mathcal{E}),\;\Phi_M \text{ 是双射} \\
&\iff \forall M \in \operatorname{Fun}(\mathcal{B}, \mathcal{E}),\;\Psi_M \circ \Phi_M \text{ 是双射} \\
&\iff \bigl(H, (\eta J) \circ \zeta\bigr) = \operatorname{Lan}_{KJ} F.
\end{aligned}
$$

证毕。

**8.2.** 记 $K \colon (\mathbb{Q}, \le) \hookrightarrow (\mathbb{R}, \le)$ 为有理数的序包含函子，并将单调递增函数 $f \colon (\mathbb{Q}, \le) \to (\mathbb{R}, \le)$ 视作保序函子。在偏序范畴 $(\mathbb{R}, \le)$ 中，余极限是上确界 $\sup$，极限是下确界 $\inf$。

**第一步：存在性恒成立。**
由逐点逗号公式（定理 8.4），对每个 $x \in \mathbb{R}$，逗号范畴 $(K \downarrow x)$ 对应集合 $\{q \in \mathbb{Q} \mid q \le x\}$，$(x \downarrow K)$ 对应集合 $\{q \in \mathbb{Q} \mid x \le q\}$，故

$$
\operatorname{Lan}_K f(x) = \sup\{f(q) \mid q \in \mathbb{Q},\; q \le x\}, \qquad
\operatorname{Ran}_K f(x) = \inf\{f(q) \mid q \in \mathbb{Q},\; x \le q\}.
$$

由于 $\mathbb{Q}$ 在 $\mathbb{R}$ 中无界稠密，对每个 $x \in \mathbb{R}$ 均存在有理数 $q_1 < x < q_2$。因为 $f$ 单调递增，集合 $\{f(q) \mid q \le x\}$ 非空且以 $f(q_2)$ 为上界，集合 $\{f(q) \mid x \le q\}$ 非空且以 $f(q_1)$ 为下界。由实数的 Dedekind 完备性，上述上确界与下确界在 $\mathbb{R}$ 中**总同时存在**（无需额外全局有界性假设——单调性已自动保证局部有界性）。

**第二步：相等的充要分析条件。**

- 在每个**有理点** $x = q_0 \in \mathbb{Q}$ 处：因为 $K$ 全忠实（推论 8.5），或直接由单调性知 $f(q_0)$ 既是 $\{f(q) \mid q \le q_0\}$ 的最大元也是 $\{f(q) \mid q_0 \le q\}$ 的最小元，故恒有
  
$$
\operatorname{Lan}_K f(q_0) = f(q_0) = \operatorname{Ran}_K f(q_0).
$$
- 在每个**无理点** $x \in \mathbb{R} \setminus \mathbb{Q}$ 处：由 $f$ 单调递增，左侧上确界恰为左有理极限，右侧下确界恰为右有理极限，且恒满足
  
$$
\begin{aligned}
\operatorname{Lan}_K f(x)
  &= \sup_{q \in \mathbb{Q},\, q < x} f(q) = \lim_{\substack{q \to x^- \\ q \in \mathbb{Q}}} f(q) \\
  &\le \lim_{\substack{q \to x^+ \\ q \in \mathbb{Q}}} f(q) = \inf_{q \in \mathbb{Q},\, q > x} f(q) = \operatorname{Ran}_K f(x).
\end{aligned}
$$

因此，$\operatorname{Lan}_K f$ 与 $\operatorname{Ran}_K f$ 彼此相等的**充要条件**是：

$$
\forall x \in \mathbb{R} \setminus \mathbb{Q}, \qquad \lim_{\substack{q \to x^- \\ q \in \mathbb{Q}}} f(q) = \lim_{\substack{q \to x^+ \\ q \in \mathbb{Q}}} f(q)
$$

（等价地，对每个无理点 $x$ 与任意 $\varepsilon > 0$，存在有理数 $q_1 < x < q_2$ 使得 $f(q_2) - f(q_1) < \varepsilon$）。

**重要注记**：此充要条件*不要求* $f$ 在有理点处连续。例如 $f(q) = 0\ (q < 0),\; f(q) = 1\ (q \ge 0)$ 在有理点 $0$ 间断，但处处满足 $\operatorname{Lan}_K f = \operatorname{Ran}_K f$；相反，在无理点 $\sqrt{2}$ 处跳跃的函数 $g(q) = 0\ (q < \sqrt{2}),\; g(q) = 1\ (q > \sqrt{2})$ 给出 $\operatorname{Lan}_K g(\sqrt{2}) = 0 < 1 = \operatorname{Ran}_K g(\sqrt{2})$，二者不等。

**8.3.** 将态射 $f \colon A \to B$ 视作函子 $F \colon \mathbf{2} \to \mathcal{C}$（$F(0) = A,\; F(2) = B,\; F(0 \to 2) = f$）。任意函子 $G \colon \mathbf{3} \to \mathcal{C}$ 等价于一对可复合态射 $X \xrightarrow{u} Y \xrightarrow{v} Z$，而限制 $G \circ d^1 \colon \mathbf{2} \to \mathcal{C}$ 即复合态射 $v \circ u \colon X \to Z$。

**1. 左 Kan 扩张 $\operatorname{Lan}_{d^1} F$ 的构造与验证：**
构造函子 $L \coloneqq \operatorname{Lan}_{d^1} F \colon \mathbf{3} \to \mathcal{C}$ 为可复合对

$$
A \xrightarrow{\;\mathrm{id}_A\;} A \xrightarrow{\;f\;} B,
$$

并取单位 $\eta \coloneqq (\mathrm{id}_A, \mathrm{id}_B) \colon F \xrightarrow{=} L \circ d^1$（因为 $f \circ \mathrm{id}_A = f$）。

验证定义 8.1 的泛性质（对任意范畴 $\mathcal{C}$ 均成立，无需余极限存在性）：任取函子 $G = (X \xrightarrow{u} Y \xrightarrow{v} Z)$ 及自然变换 $\gamma = (\gamma_0, \gamma_2) \colon F \Rightarrow G \circ d^1$，其自然性条件为 $v \circ u \circ \gamma_0 = \gamma_2 \circ f$。欲求自然变换 $\alpha = (\alpha_0, \alpha_1, \alpha_2) \colon L \Rightarrow G$ 满足 $(\alpha d^1) \circ \eta = \gamma$，即要求下图两方框交换且 $\alpha_0 = \gamma_0,\; \alpha_2 = \gamma_2$：

```mermaid
flowchart LR
    n0_0["A"]
    n0_1["A"]
    n0_2["B"]
    n1_0["X"]
    n1_1["Y"]
    n1_2["Z"]
    n0_0 -->|"id_A"| n0_1
    n0_0 -->|"α_0 = γ_0"| n1_0
    n0_1 -->|"f"| n0_2
    n0_1 -.->|"α_1 = u ∘ γ_0"| n1_1
    n0_2 -->|"α_2 = γ_2"| n1_2
    n1_0 -->|"u"| n1_1
    n1_1 -->|"v"| n1_2
```

- *唯一性*：条件 $(\alpha d^1) \circ \eta = \gamma$ 迫使 $\alpha_0 = \gamma_0,\; \alpha_2 = \gamma_2$；左方框交换迫使 $\alpha_1 = \alpha_1 \circ \mathrm{id}_A = u \circ \alpha_0 = u \circ \gamma_0$。
- *存在性*：取 $\alpha = (\gamma_0,\; u \circ \gamma_0,\; \gamma_2)$，左方框平凡交换，右方框由 $v \circ \alpha_1 = v \circ u \circ \gamma_0 = \gamma_2 \circ f = \alpha_2 \circ f$ 自动交换。

故 $(L, \eta)$ 确为 $F$ 沿 $d^1$ 的左 Kan 扩张（亦与逗号范畴 $(d^1 \downarrow 0) \cong \mathbf{1},\; (d^1 \downarrow 1) \cong \mathbf{1},\; (d^1 \downarrow 2)$ 含终对象 $\mathrm{id}_2$ 的逐点计算吻合）。

**2. 右 Kan 扩张 $\operatorname{Ran}_{d^1} F$ 的构造与验证：**
对偶地，构造函子 $R \coloneqq \operatorname{Ran}_{d^1} F \colon \mathbf{3} \to \mathcal{C}$ 为可复合对

$$
A \xrightarrow{\;f\;} B \xrightarrow{\;\mathrm{id}_B\;} B,
$$

取余单位 $\varepsilon \coloneqq (\mathrm{id}_A, \mathrm{id}_B) \colon R \circ d^1 \xrightarrow{=} F$（因 $\mathrm{id}_B \circ f = f$）。任取 $G = (X \xrightarrow{u} Y \xrightarrow{v} Z)$ 及自然变换 $\delta = (\delta_0, \delta_2) \colon G \circ d^1 \Rightarrow F$（满足 $f \circ \delta_0 = \delta_2 \circ v \circ u$）。要使 $\beta = (\beta_0, \beta_1, \beta_2) \colon G \Rightarrow R$ 满足 $\varepsilon \circ (\beta d^1) = \delta$，条件迫使 $\beta_0 = \delta_0,\; \beta_2 = \delta_2$，且右方框迫使 $\beta_1 = \mathrm{id}_B \circ \beta_1 = \beta_2 \circ v = \delta_2 \circ v$；代入左方框得 $\beta_1 \circ u = \delta_2 \circ v \circ u = f \circ \delta_0 = f \circ \beta_0$，自动交换。故 $(R, \varepsilon) = \operatorname{Ran}_{d^1} F$。

**3. 均为严格扩张但一般不同构的原因：**
由于 $d^1$ 全忠实且 $L \circ d^1 = F = R \circ d^1$，二者都是严格扩张（与推论 8.5 一致）。但若存在自然同构 $\phi = (\phi_0, \phi_1, \phi_2) \colon L \xrightarrow{\cong} R$，则左方框给出 $\phi_1 = \phi_1 \circ \mathrm{id}_A = f \circ \phi_0$，其中 $\phi_0 \colon A \to A$ 与 $\phi_1 \colon A \to B$ 皆为同构，从而 $f = \phi_1 \circ \phi_0^{-1}$ **必然是同构**。因此，只要 $f \colon A \to B$ 不是同构（例如 $\mathbf{Set}$ 中任意非双射映射），$\operatorname{Lan}_{d^1} F$ 与 $\operatorname{Ran}_{d^1} F$ 便不同构。

**8.4.** **(a) 右 Kan 扩张端公式的完整证明。**

对每个 $d \in \mathcal{D}$，定义 $R(d) \coloneqq \int_{c \in \mathcal{C}} \bigl[\mathcal{D}(d, Kc),\, Fc\bigr]$（其关于 $d$ 的协变函子性来自 $\mathcal{D}(-, Kc)$ 的逆变性与余张量 $[S, E]$ 在第一变元上的逆变性，负负得正）。任取函子 $G \colon \mathcal{D} \to \mathcal{E}$，利用端/余端微积分逐步推导自然同构链：

$$
\begin{aligned}
&\operatorname{Fun}(\mathcal{D}, \mathcal{E})(G, R) \\
&\;\cong \int_{d \in \mathcal{D}} \mathcal{E}\!\left(Gd,\; \int_{c \in \mathcal{C}} \bigl[\mathcal{D}(d, Kc),\, Fc\bigr]\right) && \text{（式~(8.6)）} \\
&\;\cong \int_{d \in \mathcal{D}} \int_{c \in \mathcal{C}} \mathcal{E}\!\left(Gd,\; \bigl[\mathcal{D}(d, Kc),\, Fc\bigr]\right) && \text{（式~(8.5)）} \\
&\;\cong \int_{d \in \mathcal{D}} \int_{c \in \mathcal{C}} \mathbf{Set}\bigl(\mathcal{D}(d, Kc),\; \mathcal{E}(Gd, Fc)\bigr) && \text{（余张量伴随）} \\
&\;\cong \int_{c \in \mathcal{C}} \int_{d \in \mathcal{D}} \mathbf{Set}\bigl(\mathcal{D}(d, Kc),\; \mathcal{E}(Gd, Fc)\bigr) && \text{（定理~8.8）} \\
&\;\cong \int_{c \in \mathcal{C}} \mathcal{E}\bigl(G(Kc),\, Fc\bigr) && \text{（式~(8.7)）} \\
&\;\cong \operatorname{Fun}(\mathcal{C}, \mathcal{E})(G \circ K,\, F) && \text{（式~(8.6)）},
\end{aligned}
$$

其中倒数第二步将逆变函子 $d \mapsto \mathcal{E}(Gd, Fc)$ 代入式 (8.7)（取 $x = Kc$）。上述每一步均对 $G \in \operatorname{Fun}(\mathcal{D}, \mathcal{E})$ 自然，从而按定义 8.1 与米田引理确立 $R \cong \operatorname{Ran}_K F$（余单位 $\varepsilon_c \colon R(Kc) \to Fc$ 由取 $G = R$ 时追踪 $\mathrm{id}_R$ 得到：先投影至 $[\mathcal{D}(Kc, Kc), Fc]$ 再在 $\mathrm{id}_{Kc}$ 处求值）。

**(b) 双自然变换逐分量复合失败的具体反例。**

取底范畴 $\mathcal{C} = \mathbf{2} = (0 \xrightarrow{f} 1)$（仅有两个对象 $0, 1$ 与一条非恒等态射 $f \colon 0 \to 1$），靶范畴 $\mathcal{D} = \mathbf{Set}$。定义三个双函子 $P, Q, R \colon \mathbf{2}^{\mathrm{op}} \times \mathbf{2} \to \mathbf{Set}$：

- $P \coloneqq \Delta\{*\}$（常值于单点集 $\{*\}$）；
- $Q \coloneqq \operatorname{Hom}_{\mathbf{2}}(-, -)$，即 $Q(0,0) = \{\mathrm{id}_0\},\; Q(1,1) = \{\mathrm{id}_1\},\; Q(0,1) = \{f\},\; Q(1,0) = \emptyset$；
- $R \coloneqq \Delta\{0, 1\}$（常值于二元集 $\{0, 1\}$）。

分别定义两族分量态射 $\alpha \colon P \ddot{\Rightarrow} Q$ 与 $\beta \colon Q \ddot{\Rightarrow} R$：

$$
\alpha_0(*) = \mathrm{id}_0 \in Q(0,0), \qquad \alpha_1(*) = \mathrm{id}_1 \in Q(1,1);
$$

$$
\beta_0(\mathrm{id}_0) = 0 \in \{0,1\}, \qquad \beta_1(\mathrm{id}_1) = 1 \in \{0,1\}.
$$

逐一检验定义 8.6 的双自然六边形（在恒等态射 $\mathrm{id}_0, \mathrm{id}_1$ 处平凡交换，只需检验非恒等态射 $f \colon 0 \to 1$）：

1. **$\alpha$ 是双自然变换**：在 $f \colon 0 \to 1$ 处，对唯一元素 $* \in P(1,0)$：
  
$$
\begin{aligned}
\text{上路：}\;& Q(\mathrm{id}_0, f)\bigl(\alpha_0(P(f, \mathrm{id}_0)(*))\bigr) = f \circ \mathrm{id}_0 = f, \\
  \text{下路：}\;& Q(f, \mathrm{id}_1)\bigl(\alpha_1(P(\mathrm{id}_1, f)(*))\bigr) = \mathrm{id}_1 \circ f = f,
\end{aligned}
$$

  两路相等，六边形交换。
2. **$\beta$ 是双自然变换**：在 $f \colon 0 \to 1$ 处，六边形的起点是 $Q(1, 0) = \operatorname{Hom}_{\mathbf{2}}(1, 0) = \emptyset$。从空集出发的任意两条映射必然相等，六边形空真交换。
3. **逐分量复合 $\gamma \coloneqq \beta \circ \alpha$ 不是双自然变换**：易得 $\gamma_0(*) = \beta_0(\mathrm{id}_0) = 0$ 而 $\gamma_1(*) = \beta_1(\mathrm{id}_1) = 1$。考察在 $f \colon 0 \to 1$ 处六边形对 $* \in P(1, 0)$ 的作用：
  
$$
\begin{aligned}
\text{上路：}\;& R(\mathrm{id}_0, f)\bigl(\gamma_0(P(f, \mathrm{id}_0)(*))\bigr) = \gamma_0(*) = 0, \\
  \text{下路：}\;& R(f, \mathrm{id}_1)\bigl(\gamma_1(P(\mathrm{id}_1, f)(*))\bigr) = \gamma_1(*) = 1 \neq 0.
\end{aligned}
$$

可见六边形不交换，故两个双自然变换的逐分量复合一般不再是双自然变换。

**8.5.** **第一部分：验证余稠密单子 $(T^G, \eta, \mu)$ 满足全部单子公理。**

简记 $T \coloneqq T^G = \operatorname{Ran}_G G$，余单位记作 $\varepsilon \colon TG \Rightarrow G$。按定义 8.13，$\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T$ 与 $\mu \colon T^2 \Rightarrow T$ 分别由如下唯一分解方程刻画：

$$
\varepsilon \circ (\eta G) = \mathrm{id}_G, \qquad \varepsilon \circ (\mu G) = \varepsilon \circ (T\varepsilon).
$$

由右 Kan 扩张 $(T, \varepsilon) = \operatorname{Ran}_G G$ 泛性质的唯一性，要证两个以 $T$ 为余域的自然变换 $\alpha, \beta \colon H \Rightarrow T$ 相等，只需证 $\varepsilon \circ (\alpha G) = \varepsilon \circ (\beta G)$。下面逐条检验定义 7.1 的三条公理：

1. **左单位律** $\mu \circ (\eta T) = \mathrm{id}_T$：右贴 $G$ 并左复合 $\varepsilon$，依次利用 $\mu$ 的定义、自然变换 $\eta \colon \mathrm{id}_{\mathcal{C}} \Rightarrow T$ 在分量 $\varepsilon_d \colon TGd \to Gd$ 处的自然性 $(T\varepsilon) \circ (\eta TG) = (\eta G) \circ \varepsilon$，以及 $\eta$ 的定义：
  
$$
\begin{aligned}
\varepsilon \circ \bigl(\mu \circ (\eta T)\bigr)G
  &= \varepsilon \circ (\mu G) \circ (\eta TG)
   = \varepsilon \circ (T\varepsilon) \circ (\eta TG) \\
  &= \varepsilon \circ (\eta G) \circ \varepsilon
   = \mathrm{id}_G \circ \varepsilon = \varepsilon = \varepsilon \circ (\mathrm{id}_T G).
\end{aligned}
$$

  由唯一性得 $\mu \circ (\eta T) = \mathrm{id}_T$。
2. **右单位律** $\mu \circ (T\eta) = \mathrm{id}_T$：类似计算，利用 $\mu$ 的定义、$T$ 的函子性与 $\eta$ 的定义：
  
$$
\begin{aligned}
\varepsilon \circ \bigl(\mu \circ (T\eta)\bigr)G
  &= \varepsilon \circ (\mu G) \circ (T\eta G)
   = \varepsilon \circ (T\varepsilon) \circ (T\eta G) \\
  &= \varepsilon \circ T\bigl(\varepsilon \circ (\eta G)\bigr)
   = \varepsilon \circ T(\mathrm{id}_G) = \varepsilon = \varepsilon \circ (\mathrm{id}_T G).
\end{aligned}
$$

  由唯一性得 $\mu \circ (T\eta) = \mathrm{id}_T$。
3. **结合律** $\mu \circ (\mu T) = \mu \circ (T\mu)$：分别计算两端右贴 $G$ 并左复合 $\varepsilon$。
  对左端，利用 $\mu$ 的定义及自然变换 $\mu \colon T^2 \Rightarrow T$ 在 $\varepsilon_d \colon TGd \to Gd$ 处的自然性 $(T\varepsilon) \circ (\mu TG) = (\mu G) \circ (T^2 \varepsilon)$：
  
$$
\begin{aligned}
\varepsilon \circ \bigl(\mu \circ (\mu T)\bigr)G
  &= \varepsilon \circ (\mu G) \circ (\mu TG)
   = \varepsilon \circ (T\varepsilon) \circ (\mu TG) \\
  &= \varepsilon \circ (\mu G) \circ (T^2 \varepsilon)
   = \varepsilon \circ (T\varepsilon) \circ (T^2 \varepsilon).
\end{aligned}
$$

  对右端，利用 $\mu$ 的定义与 $T$ 的函子性：
  
$$
\begin{aligned}
\varepsilon \circ \bigl(\mu \circ (T\mu)\bigr)G
  &= \varepsilon \circ (\mu G) \circ (T\mu G)
   = \varepsilon \circ (T\varepsilon) \circ (T\mu G) \\
  &= \varepsilon \circ T\bigl(\varepsilon \circ (\mu G)\bigr)
   = \varepsilon \circ T\bigl(\varepsilon \circ (T\varepsilon)\bigr)
   = \varepsilon \circ (T\varepsilon) \circ (T^2 \varepsilon).
\end{aligned}
$$

  两端完全相等，由唯一性得 $\mu \circ (\mu T) = \mu \circ (T\mu)$。

**第二部分：当 $F \dashv G$ 存在时，$T^G = \operatorname{Ran}_G G$ 存在且作为单子同构于伴随单子 $GF$。**

设 $F \dashv G$（$F \colon \mathcal{C} \to \mathcal{D},\; G \colon \mathcal{D} \to \mathcal{C}$），单位为 $\eta' \colon \mathrm{id}_{\mathcal{C}} \Rightarrow GF$，余单位为 $\varepsilon' \colon FG \Rightarrow \mathrm{id}_{\mathcal{D}}$。我们直接证明二元组 $(GF, G\varepsilon' \colon GFG \Rightarrow G)$ 是 $G$ 沿 $G$ 的右 Kan 扩张（亦直接源自定理 8.12(1) 中绝对右 Kan 扩张 $(F, \varepsilon') = \operatorname{Ran}_G \mathrm{id}_{\mathcal{D}}$ 被函子 $G$ 保持）。

对任意函子 $H \colon \mathcal{C} \to \mathcal{C}$，构造互逆映射：

$$
\Phi(\alpha) \coloneqq (G\varepsilon') \circ (\alpha G) \colon HG \Rightarrow G, \qquad
\Psi(\delta) \coloneqq (\delta F) \circ (H\eta') \colon H \Rightarrow GF
$$

（其中 $\alpha \colon H \Rightarrow GF,\; \delta \colon HG \Rightarrow G$）。利用自然性与伴随三角恒等式验证互逆：

$$
\begin{aligned}
\Phi(\Psi(\delta))
&= (G\varepsilon') \circ (\delta FG) \circ (H\eta' G)
 = \delta \circ (HG\varepsilon') \circ (H\eta' G) \\
&= \delta \circ H\bigl((G\varepsilon') \circ (\eta' G)\bigr) = \delta \circ H(\mathrm{id}_G) = \delta, \\
\Psi(\Phi(\alpha))
&= (G\varepsilon' F) \circ (\alpha GF) \circ (H\eta')
 = (G\varepsilon' F) \circ (GF\eta') \circ \alpha \\
&= G\bigl((\varepsilon' F) \circ (F\eta')\bigr) \circ \alpha = G(\mathrm{id}_F) \circ \alpha = \alpha.
\end{aligned}
$$

故 $(GF, G\varepsilon')$ 满足 $\operatorname{Ran}_G G$ 的泛性质，从而 $T^G$ 存在且 $T^G \cong GF$。

最后检验单子单位与乘法精确吻合（令 $T^G = GF$ 与 $\varepsilon = G\varepsilon'$）：

- 由第二三角恒等式，$(G\varepsilon') \circ (\eta' G) = \mathrm{id}_G$，故按唯一性，余稠密单子的单位 $\eta = \eta'$；
- 对伴随诱导乘法 $\mu' \coloneqq G\varepsilon' F$，由 $\varepsilon' \colon FG \Rightarrow \mathrm{id}_{\mathcal{D}}$ 在 $\varepsilon'_d \colon FGd \to d$ 处的自然性得 $\varepsilon' \circ FG\varepsilon' = \varepsilon' \circ \varepsilon' FG$，左施加函子 $G$ 即得
  
$$
(G\varepsilon') \circ (\mu' G) = (G\varepsilon') \circ (G\varepsilon' FG) = (G\varepsilon') \circ (GFG\varepsilon') = \varepsilon \circ (T^G \varepsilon),
$$

  故按唯一性，余稠密单子的乘法 $\mu = \mu' = G\varepsilon' F$。

因此 $(T^G, \eta, \mu)$ 与伴随诱导单子 $(GF, \eta', G\varepsilon' F)$ 作为单子同构。

**8.6.** 下面采用 TypeScript 完整实现两项实验，并给出背后的范畴论原理解释。为避免在 $10^5$ 次 `fmap` 嵌套或处理深度退化二叉树时触发 JavaScript 引擎调用栈溢出，`Coyoneda` 将连续复合的映射保存在线性函数管道中（在数学上与函数复合 $f_n \circ \cdots \circ f_1$ 等价），并在最终 `lower()` 阶段采用显式堆栈迭代版 `mapTree` 遍历底层二叉树，从而在 $O(1)$ 调用栈空间内完成求值（辅助堆空间与树高和融合步数线性相关），并在映射融合阶段实现**零中间二叉树节点分配**。

```typescript
// ========================================================
// (a) Coyoneda 自由函子与 $10^5$ 次 fmap 零中间结构融合实验
// ========================================================
type Tree<A> =
  | { readonly tag: "Leaf"; readonly val: A }
  | {
      readonly tag: "Node";
      readonly left: Tree<A>;
      readonly right: Tree<A>;
    };

let allocCount = 0; // 统计实际构造的 Tree 节点总数

function leaf<A>(val: A): Tree<A> {
  allocCount++;
  return { tag: "Leaf", val };
}
function node<A>(left: Tree<A>, right: Tree<A>): Tree<A> {
  allocCount++;
  return { tag: "Node", left, right };
}

// 显式堆栈迭代版 mapTree: $O(1)$ 调用栈, 深树不溢出
function mapTree<A, B>(
  f: (a: A) => B,
  root: Tree<A>
): Tree<B> {
  type Frame =
    | { readonly tag: "visit"; readonly t: Tree<A> }
    | { readonly tag: "build" };
  const frames: Frame[] = [{ tag: "visit", t: root }];
  const vals: Tree<B>[] = [];
  while (frames.length > 0) {
    const fr = frames.pop()!;
    if (fr.tag === "visit") {
      if (fr.t.tag === "Leaf") {
        vals.push(leaf(f(fr.t.val)));
      } else {
        frames.push(
          { tag: "build" },
          { tag: "visit", t: fr.t.right },
          { tag: "visit", t: fr.t.left }
        );
      }
    } else {
      const r = vals.pop()!;
      const l = vals.pop()!;
      vals.push(node(l, r));
    }
  }
  return vals[0];
}

// 不可变链表节点记录复合步骤, 保证每次 map 为严格 $O(1)$ 时间
interface StepNode {
  readonly fn: (x: unknown) => unknown;
  readonly prev: StepNode | null;
}

// Coyoneda 编码余端 $\int^I \Hom(I, A) \times \mathrm{Tree}(I)$
class CoyonedaTree<A> {
  private readonly base: Tree<unknown>;
  private readonly head: StepNode | null;

  private constructor(
    base: Tree<unknown>,
    head: StepNode | null
  ) {
    this.base = base;
    this.head = head;
  }

  static lift<A>(t: Tree<A>): CoyonedaTree<A> {
    return new CoyonedaTree<A>(t, null);
  }

  // $O(1)$ 融合映射: 绝不遍历或复制底层 Tree
  map<B>(g: (a: A) => B): CoyonedaTree<B> {
    return new CoyonedaTree<B>(this.base, {
      fn: g as (x: unknown) => unknown,
      prev: this.head,
    });
  }

  // 仅遍历底层 Tree 一次, 迭代应用融合函数 ($O(1)$ 调用栈)
  lower(): Tree<A> {
    const pipe: Array<(x: unknown) => unknown> = [];
    for (let c = this.head; c !== null; c = c.prev) {
      pipe.push(c.fn);
    }
    pipe.reverse();
    const fused = (x: unknown): A => {
      let acc = x;
      for (const fn of pipe) acc = fn(acc);
      return acc as A;
    };
    return mapTree(fused, this.base);
  }
}

function runCoyonedaBench(): void {
  allocCount = 0;
  const sample = node(node(leaf(1), leaf(2)), leaf(3));
  const initNodes = allocCount; // 5 个初始节点

  let cy = CoyonedaTree.lift(sample);
  for (let i = 0; i < 100_000; i++) {
    cy = cy.map((n) => n + 1);
  }
  const duringMaps = allocCount - initNodes; // 精确为 0
  const res = cy.lower();
  const afterLower = allocCount - initNodes; // 精确为 5

  // 深度 30,000 左斜退化树校验, 验证 $O(1)$ 调用栈不溢出
  let deep: Tree<number> = leaf(0);
  for (let i = 1; i <= 30_000; i++) {
    deep = node(deep, leaf(i));
  }
  let deepCy = CoyonedaTree.lift(deep);
  for (let i = 0; i < 100; i++) {
    deepCy = deepCy.map((n) => n + 1);
  }
  let cur: Tree<number> = deepCy.lower();
  let depth = 0;
  while (cur.tag === "Node") {
    cur = cur.left;
    depth++;
  }
  const rightVal =
    res.tag === "Node" && res.right.tag === "Leaf"
      ? res.right.val
      : -1;
  console.log(
    "Coyoneda: mapsAlloc=" + duringMaps +
    ", lowerAlloc=" + afterLower +
    ", right=" + rightVal
  );
  console.log(
    "DeepTree: depth=" + depth +
    ", leftLeaf=" + cur.val
  );
}

// ========================================================
// (b) Codensity 单子 ($\Ran_M M$) 将左嵌套绑定降至 $O(n)$
// ========================================================
type Free<A> =
  | { readonly tag: "Pure"; readonly val: A }
  | {
      readonly tag: "Emit";
      readonly item: number;
      readonly next: Free<A>;
    };

function bindFree<A, B>(
  m: Free<A>,
  f: (a: A) => Free<B>
): Free<B> {
  if (m.tag === "Pure") return f(m.val);
  return {
    tag: "Emit",
    item: m.item,
    next: bindFree(m.next, f),
  };
}
const emitFree = (x: number): Free<null> => ({
  tag: "Emit",
  item: x,
  next: { tag: "Pure", val: null },
});

// Codensity Free A = $\forall R.\, (A \to \mathrm{Free}\,R) \to \mathrm{Free}\,R$
type CodFree<A> = <R>(k: (a: A) => Free<R>) => Free<R>;
const pureCF = <A>(a: A): CodFree<A> => (k) => k(a);
const bindCF = <A, B>(
  m: CodFree<A>,
  f: (a: A) => CodFree<B>
): CodFree<B> => (k) => m((a) => f(a)(k));
const emitCF = (x: number): CodFree<null> => (k) => ({
  tag: "Emit",
  item: x,
  next: k(null),
});
const lowerCF = <A>(m: CodFree<A>): Free<A> =>
  m((a) => ({ tag: "Pure", val: a }));

function runCodensityBench(n = 2000): void {
  const t0 = performance.now();
  let direct: Free<null> = { tag: "Pure", val: null };
  for (let i = 0; i < n; i++) {
    direct = bindFree(direct, () => emitFree(i));
  }
  const t1 = performance.now();

  let cod: CodFree<null> = pureCF(null);
  for (let i = 0; i < n; i++) {
    cod = bindCF(cod, () => emitCF(i));
  }
  const fast = lowerCF(cod);
  const t2 = performance.now();

  console.log(
    "Codensity (n=" + n + "): direct=" +
    (t1 - t0).toFixed(2) + "ms, cod=" +
    (t2 - t1).toFixed(2) + "ms, match=" +
    (direct.tag === fast.tag)
  );
}

runCoyonedaBench();
runCodensityBench(2000);
```

实测运行输出（Node.js v26）：

```text
Coyoneda: mapsAlloc=0, lowerAlloc=5, right=100003
DeepTree: depth=30000, leftLeaf=100
Codensity (n=2000): direct=15.76ms, cod=1.51ms, match=true
```

**加速背后的范畴原理解释（基于定义 8.13）**：

- 在自由单子 `Free`（以及列表单子）的递归结构中，每次执行 `bindFree(m, f)` 都必须从头遍历 `m` 的所有外层构造子直到叶子 `Pure`。当程序按左结合方式做 $n$ 次嵌套绑定 $(\cdots((m_1 \gg\!= f_1) \gg\!= f_2) \cdots) \gg\!= f_n$ 时，第 $i$ 步会重新遍历前面已构造的长度为 $i-1$ 的链，总代价为 $\sum_{i=1}^n (i-1) = \Theta(n^2)$（在 $n = 2000$ 时，直接左嵌套约需数毫秒至数十毫秒，而 `Codensity` 版本通常不足 $1\,\text{ms}$，差距可达数十倍以上）。
- 按定义 8.13，余稠密单子 $\mathrm{Codensity}\,M = \operatorname{Ran}_M M$ 由端公式表示为
  
$$
(\operatorname{Ran}_M M)(A) \cong \int_{R} \bigl[\mathcal{C}(A, MR),\, MR\bigr] \;\longleftrightarrow\; \forall r.\; (a \to m\,r) \to m\,r.
$$

  这恰是将普通值 $m\,a$ 经由**续延传递**（CPS）嵌入米田表示中。观察 `bindCF` 的实现：`(m >>= f) k = m (\textbackslash a -> f a k)`。无论外层代码如何按左结合嵌套 `((m1 >>= f1) >>= f2) >>= ...`，展开后传入最终续延 $k = \texttt{Pure}$ 时，求值次序都被自动**右结合化**为 `m1 (\textbackslash a1 -> f1 a1 (\textbackslash a2 -> f2 a2 ...))`。每个 `Emit` 构造子只在最终 `lowerCF` 处被构造恰好一次，消除了重复遍历，从而将时间复杂度从 $O(n^2)$ 降至 $O(n)$。

## 第 9 章

**9.1.** 按定义 9.1，对任意态射 $h \colon C \times A \to B$，$\lambda h \colon C \to B^A$ 是满足 $\operatorname{ev}_{A,B} \circ (k \times \mathrm{id}_A) = h$ 的唯一态射 $k \colon C \to B^A$。

1. **证明 $\lambda(\operatorname{ev}_{A,B}) = \mathrm{id}_{B^A}$**：取 $C = B^A$、$h = \operatorname{ev}_{A,B}$。直接代入 $k = \mathrm{id}_{B^A}$ 得
  
$$
\operatorname{ev}_{A,B} \circ (\mathrm{id}_{B^A} \times \mathrm{id}_A) = \operatorname{ev}_{A,B} \circ \mathrm{id}_{B^A \times A} = \operatorname{ev}_{A,B}.
$$

  由柯里化泛性质的唯一性，立得 $\lambda(\operatorname{ev}_{A,B}) = \mathrm{id}_{B^A}$。
2. **证明 $\lambda\bigl(f \circ (g \times \mathrm{id}_A)\bigr) = (\lambda f) \circ g$**：给定 $g \colon C' \to C$ 与 $f \colon C \times A \to B$，利用乘积的双函子性与 $\lambda f$ 的定义方程 $\operatorname{ev}_{A,B} \circ (\lambda f \times \mathrm{id}_A) = f$，计算得
  
$$
\operatorname{ev}_{A,B} \circ \Bigl(\bigl((\lambda f) \circ g\bigr) \times \mathrm{id}_A\Bigr)
  = \operatorname{ev}_{A,B} \circ (\lambda f \times \mathrm{id}_A) \circ (g \times \mathrm{id}_A)
  = f \circ (g \times \mathrm{id}_A).
$$

  由泛唯一性，必有 $\lambda\bigl(f \circ (g \times \mathrm{id}_A)\bigr) = (\lambda f) \circ g$。
3. **证明 $\mathcal{C}(1, B^A) \cong \mathcal{C}(A, B)$ 且自然**：首先，在终对象 $C = 1$ 处应用指数伴随 $(- \times A) \dashv (-)^A$，得关于 $A, B$ 自然的双射 $\mathcal{C}(1, B^A) \cong \mathcal{C}(1 \times A, B)$。其次，第二投影 $\pi_2 \colon 1 \times A \to A$ 是关于 $A$ 自然的同构（其逆为 $\langle !_A, \mathrm{id}_A \rangle \colon A \to 1 \times A$），故预复合 $\pi_2$ 诱导自然双射 $\mathcal{C}(A, B) \cong \mathcal{C}(1 \times A, B)$。将二者复合即得自然双射
  
$$
\mathcal{C}(A, B) \xrightarrow{\;\cong\;} \mathcal{C}(1, B^A), \qquad f \longmapsto \lambda(f \circ \pi_2),
$$

  其逆映射为 $u \longmapsto \operatorname{ev}_{A,B} \circ (u \times \mathrm{id}_A) \circ \langle !_A, \mathrm{id}_A \rangle = \operatorname{ev}_{A,B} \circ \langle u \circ !_A, \mathrm{id}_A \rangle$。

**9.2.** 小范畴范畴 $\mathbf{Cat}$ 显然具有终对象 $\mathbf{1}$（单对象单态射范畴）与任意二元积 $\mathcal{B} \times \mathcal{C}$。对任意小范畴 $\mathcal{C}, \mathcal{D} \in \mathbf{Cat}$，取指数对象为函子范畴 $\mathcal{D}^{\mathcal{C}} \coloneqq \operatorname{Fun}(\mathcal{C}, \mathcal{D})$。

**第一步：构造并验证求值函子 $\operatorname{ev} \colon \operatorname{Fun}(\mathcal{C}, \mathcal{D}) \times \mathcal{C} \to \mathcal{D}$。**
在对象上令 $\operatorname{ev}(H, C) \coloneqq H(C)$；对态射 $(\tau, u) \colon (H, C) \to (H', C')$（其中 $\tau \colon H \Rightarrow H'$ 为自然变换，$u \colon C \to C'$ 为态射），定义

$$
\operatorname{ev}(\tau, u) \coloneqq \tau_{C'} \circ H(u) = H'(u) \circ \tau_C \colon H(C) \longrightarrow H'(C')
$$

（第二个等号即 $\tau$ 的自然性方图）。显然 $\operatorname{ev}(\mathrm{id}_H, \mathrm{id}_C) = \mathrm{id}_{H(C)}$；对可复合态射 $(\tau, u) \colon (H, C) \to (H', C')$ 与 $(\sigma, v) \colon (H', C') \to (H'', C'')$，利用 $\tau$ 在 $v$ 处的自然性 $H'(v) \circ \tau_{C'} = \tau_{C''} \circ H(v)$（或者 $\sigma$ 在 $u$ 处的自然性），算得

$$
\begin{aligned}
\operatorname{ev}(\sigma, v) \circ \operatorname{ev}(\tau, u)
&= \sigma_{C''} \circ H'(v) \circ \tau_{C'} \circ H(u)
 = \sigma_{C''} \circ \tau_{C''} \circ H(v) \circ H(u) \\
&= (\sigma \circ \tau)_{C''} \circ H(v \circ u)
 = \operatorname{ev}(\sigma \circ \tau, v \circ u),
\end{aligned}
$$

故 $\operatorname{ev}$ 是良定义的函子。

**第二步：构造 $\lambda F \colon \mathcal{B} \to \operatorname{Fun}(\mathcal{C}, \mathcal{D})$ 并验证其自然性与函子性。**
任取双变量函子 $F \colon \mathcal{B} \times \mathcal{C} \to \mathcal{D}$：

- 对每个对象 $B \in \mathcal{B}$，令 $\lambda F(B) \coloneqq F(B, -) \colon \mathcal{C} \to \mathcal{D}$，其在对象上 $C \mapsto F(B, C)$，在态射上 $u \mapsto F(\mathrm{id}_B, u)$。由 $F$ 的函子性，$F(\mathrm{id}_B, \mathrm{id}_C) = \mathrm{id}_{F(B,C)}$ 且 $F(\mathrm{id}_B, v \circ u) = F(\mathrm{id}_B, v) \circ F(\mathrm{id}_B, u)$，故 $\lambda F(B)$ 是函子。
- 对每个态射 $f \colon B \to B'$，定义分量 $\lambda F(f)_C \coloneqq F(f, \mathrm{id}_C) \colon F(B, C) \to F(B', C)$。验证它构成自然变换 $\lambda F(B) \Rightarrow \lambda F(B')$：对任意 $u \colon C \to C'$，在积范畴 $\mathcal{B} \times \mathcal{C}$ 中有 $(f, \mathrm{id}_{C'}) \circ (\mathrm{id}_B, u) = (f, u) = (\mathrm{id}_{B'}, u) \circ (f, \mathrm{id}_C)$，施加函子 $F$ 立得
  
$$
\begin{aligned}
\lambda F(f)_{C'} \circ F(B, u)
  &= F(f, \mathrm{id}_{C'}) \circ F(\mathrm{id}_B, u) = F(f, u) \\
  &= F(\mathrm{id}_{B'}, u) \circ F(f, \mathrm{id}_C) = F(B', u) \circ \lambda F(f)_C.
\end{aligned}
$$

  因此 $\lambda F(f)$ 确为自然变换。
- 验证 $\lambda F$ 是函子：对任意 $C \in \mathcal{C}$，$\lambda F(\mathrm{id}_B)_C = F(\mathrm{id}_B, \mathrm{id}_C) = \mathrm{id}_{F(B,C)} = (\mathrm{id}_{\lambda F(B)})_C$；对可复合态射 $B \xrightarrow{f} B' \xrightarrow{g} B''$，
  
$$
\bigl(\lambda F(g) \circ \lambda F(f)\bigr)_C = F(g, \mathrm{id}_C) \circ F(f, \mathrm{id}_C) = F(g \circ f, \mathrm{id}_C) = \lambda F(g \circ f)_C.
$$

**第三步：验证交换性 $\operatorname{ev} \circ (\lambda F \times \mathrm{id}_{\mathcal{C}}) = F$ 与唯一性。**

- *交换性*：对对象 $(B, C)$，有 $\operatorname{ev}(\lambda F(B), C) = F(B, C)$；对态射 $(f, u) \colon (B, C) \to (B', C')$，
  
$$
\operatorname{ev}\bigl(\lambda F(f), u\bigr) = \lambda F(f)_{C'} \circ \lambda F(B)(u) = F(f, \mathrm{id}_{C'}) \circ F(\mathrm{id}_B, u) = F(f, u).
$$
- *唯一性*：设另有函子 $K \colon \mathcal{B} \to \operatorname{Fun}(\mathcal{C}, \mathcal{D})$ 满足 $\operatorname{ev} \circ (K \times \mathrm{id}_{\mathcal{C}}) = F$。则对所有 $B \in \mathcal{B}$、$C \in \mathcal{C}$、$u \colon C \to C'$ 与 $f \colon B \to B'$：
  
$$
\begin{aligned}
(KB)(C) &= \operatorname{ev}(KB, C) = F(B, C), \\
  (KB)(u) &= \operatorname{ev}(\mathrm{id}_{KB}, u) = \operatorname{ev}(K(\mathrm{id}_B), u) = F(\mathrm{id}_B, u),
\end{aligned}
$$

  
$$
(Kf)_C = (Kf)_C \circ (KB)(\mathrm{id}_C) = \operatorname{ev}(Kf, \mathrm{id}_C) = F(f, \mathrm{id}_C) = \lambda F(f)_C.
$$

  故 $K = \lambda F$ 唯一确定。由此证得 $\mathbf{Cat}$ 是笛卡尔闭范畴。

**9.3.** **(a) 验证 $\operatorname{ev}_{A,B} = [(\pi_1 u)\,(\pi_2 u)]$ 是良定义的求值态射。**

取变量 $u \colon [A \to B] \times A$。依据定义 9.5(2) 的项形成规则：由投影规则得 $\pi_1 u \colon [A \to B]$ 与 $\pi_2 u \colon A$；再由函数应用规则得项 $(\pi_1 u)\,(\pi_2 u) \colon B$，且其自由变量集仅为 $\{u\}$。故等价类 $\operatorname{ev}_{A,B} \coloneqq [(\pi_1 u)\,(\pi_2 u)]$ 是语法范畴 $\mathcal{C}(\mathcal{L})$ 中从 $[A \to B] \times A$ 到 $B$ 的合法态射。

下面验证其与反柯里化映射 $\Gamma$ 一致：在 $\mathcal{C}(\mathcal{L})$ 中，对任意态射 $[\psi(z)] \colon C \to [A \to B]$（变量 $z \colon C$）与 $\mathrm{id}_A = [x]$（变量 $x \colon A$），它们的积态射 $[\psi(z)] \times \mathrm{id}_A \colon C \times A \to [A \to B] \times A$（以 $u \colon C \times A$ 为自由变量）由项 $[(\psi(\pi_1 u), \pi_2 u)]$ 表示——事实上由 $(\times\text{-}\beta)$ 易验 $[\pi_1(\psi(\pi_1 u), \pi_2 u)] = [\psi(\pi_1 u)] = [\psi(z)] \circ [\pi_1 u]$ 且 $[\pi_2(\psi(\pi_1 u), \pi_2 u)] = [\pi_2 u] = \mathrm{id}_A \circ [\pi_2 u]$。将其与 $\operatorname{ev}_{A,B} = [(\pi_1 w)\,(\pi_2 w)]$（借 $(\alpha)$-重命名将自由变量写作 $w \colon [A \to B] \times A$）复合，即作替换 $w \mapsto (\psi(\pi_1 u), \pi_2 u)$：

$$
\begin{aligned}
\operatorname{ev}_{A,B} \circ \bigl([\psi(z)] \times \mathrm{id}_A\bigr)
&= \bigl[\bigl(\pi_1(\psi(\pi_1 u), \pi_2 u)\bigr)\,\bigl(\pi_2(\psi(\pi_1 u), \pi_2 u)\bigr)\bigr] \\
&= \bigl[\psi(\pi_1 u)\,(\pi_2 u)\bigr]
 = \Gamma([\psi(z)]),
\end{aligned}
$$

其中第二步使用 $(\times\text{-}\beta)$ 及合同律。因为定理 9.6 已证 $\Gamma$ 与 $\Lambda$ 互逆，$\operatorname{ev}_{A,B}$ 精确满足指数对象的泛性质。

**(b) 严格推导 $\operatorname{ev}_{A,B} \circ \bigl(\Lambda([\varphi(u)]) \times \mathrm{id}_A\bigr) = [\varphi(u)]$。**

设 $[\varphi(u)] \colon C \times A \to B$（自由变量 $u \colon C \times A$）。选取与 $u$ 不同的新变量 $z \colon C$ 及不在 $\varphi$ 中自由出现的变量 $x \colon A$（若有冲突则先由 $(\alpha)$ 重命名）。按定义，

$$
\Lambda([\varphi(u)]) = \bigl[\lambda x \in A.\,\varphi((z, x))\bigr] \colon C \longrightarrow [A \to B].
$$

由此积态射 $\Lambda([\varphi(u)]) \times \mathrm{id}_A \colon C \times A \to [A \to B] \times A$（变量为 $u \colon C \times A$）的代表项为

$$
\Bigl(\bigl(\lambda x \in A.\,\varphi((z, x))\bigr)[\pi_1 u / z],\; \pi_2 u\Bigr)
= \bigl(\lambda x \in A.\,\varphi((\pi_1 u, x)),\; \pi_2 u\bigr)
$$

（因 $x$ 异于 $u$ 且不为自由变量，替换 $[\pi_1 u / z]$ 不发生变量捕获）。将 $\operatorname{ev}_{A,B} = [(\pi_1 w)\,(\pi_2 w)]$ 与其复合（将 $w$ 替换为上述配对项），逐步化简并标明公理如下：

$$
\begin{aligned}
&\operatorname{ev}_{A,B} \circ \bigl(\Lambda([\varphi(u)]) \times \mathrm{id}_A\bigr) \\
&\;= \Bigl[\pi_1\bigl(\lambda x \in A.\,\varphi((\pi_1 u, x)),\; \pi_2 u\bigr) \\
&\qquad\quad \pi_2\bigl(\lambda x \in A.\,\varphi((\pi_1 u, x)),\; \pi_2 u\bigr)\Bigr]
&& \text{（复合替换）} \\
&\;= \Bigl[\bigl(\lambda x \in A.\,\varphi((\pi_1 u, x))\bigr)\,(\pi_2 u)\Bigr]
&& \text{（$(\times\text{-}\beta)$ 与合同律）} \\
&\;= \Bigl[\varphi\bigl((\pi_1 u, \pi_2 u)\bigr)\Bigr]
&& \text{（$(\to\text{-}\beta)$）} \\
&\;= \bigl[\varphi(u)\bigr]
&& \text{（$(\times\text{-}\eta)$ 与合同律）}.
\end{aligned}
$$

此外，若任意 $[\psi(z)] \colon C \to [A \to B]$ 满足 $\operatorname{ev}_{A,B} \circ ([\psi(z)] \times \mathrm{id}_A) = [\varphi(u)]$（即 $\psi(\pi_1 u)\,(\pi_2 u) =_{\{u\}} \varphi(u)$），代入 $(z, x)$ 并依次用 $(\times\text{-}\beta)$ 与 $(\to\text{-}\eta)$ 即得 $[\lambda x.\,\varphi((z, x))] = [\lambda x.\,\psi(\pi_1(z,x))\,(\pi_2(z,x))] = [\lambda x.\,\psi(z)\,x] = [\psi(z)]$，唯一性同步成立。

**9.4.** 在 Heyting 代数 $(H, \le)$ 中，伴随 $(-\wedge a) \dashv (a \Rightarrow -)$ 即对一切 $x, y, z \in H$ 有

$$
x \wedge y \le z \;\Longleftrightarrow\; x \le (y \Rightarrow z),
$$

且 $\neg a \coloneqq (a \Rightarrow 0)$，其中 $0$ 为最小元。

**预备事实**：由自反性 $\neg a \le (a \Rightarrow 0)$ 经伴随立得 $\neg a \wedge a \le 0$（从而 $a \wedge \neg a = 0$）。此外，$\neg$ 是**反序映射**：若 $x \le y$，则 $\neg y \wedge x \le \neg y \wedge y \le 0$，由伴随得 $\neg y \le (x \Rightarrow 0) = \neg x$。

1. **(a) 证明 $a \le \neg\neg a$**：由交换律 $a \wedge \neg a = \neg a \wedge a \le 0$，对其应用伴随公理（取 $x = a,\; y = \neg a,\; z = 0$）立得
  
$$
a \le (\neg a \Rightarrow 0) = \neg\neg a.
$$
2. **(b) 证明 $\neg\neg\neg a = \neg a$**：
  一方面，将 (a) 应用于元素 $\neg a$ 得 $\neg a \le \neg\neg(\neg a) = \neg\neg\neg a$；
  另一方面，对 (a) 的不等式 $a \le \neg\neg a$ 施加反序映射 $\neg$ 得 $\neg(\neg\neg a) \le \neg a$。
  由偏序反对称性即得 $\neg\neg\neg a = \neg a$。
3. **(c) 证明 $\neg(a \vee b) = \neg a \wedge \neg b$**：
  先直接验证分配律 $c \wedge (a \vee b) = (c \wedge a) \vee (c \wedge b)$（亦是左伴随 $(c \wedge -)$ 保余积的特例）：由 $a, b \le a \vee b$ 显然 $(c \wedge a) \vee (c \wedge b) \le c \wedge (a \vee b)$；反之记 $d = (c \wedge a) \vee (c \wedge b)$，因 $a \wedge c \le d$ 且 $b \wedge c \le d$，由伴随得 $a \le (c \Rightarrow d)$ 且 $b \le (c \Rightarrow d)$，故 $a \vee b \le (c \Rightarrow d)$，再经伴随逆向得 $(a \vee b) \wedge c \le d$。

  现在对任意 $c \in H$ 建立等价链：
  
$$
\begin{aligned}
c \le \neg(a \vee b)
  &\iff c \wedge (a \vee b) \le 0
   \iff (c \wedge a) \vee (c \wedge b) \le 0 \\
  &\iff (c \wedge a \le 0) \text{ 且 } (c \wedge b \le 0) \\
  &\iff (c \le \neg a) \text{ 且 } (c \le \neg b)
   \iff c \le \neg a \wedge \neg b.
\end{aligned}
$$

  分别取 $c = \neg(a \vee b)$ 与 $c = \neg a \wedge \neg b$，由反对称性得 $\neg(a \vee b) = \neg a \wedge \neg b$。

**实直线开集格 $\mathcal{O}(\mathbb{R})$ 中的反例**：
在 $\mathcal{O}(\mathbb{R})$ 中，最小元为 $\emptyset$，最大元为 $\mathbb{R}$，否定运算为 $\neg U = (U \Rightarrow \emptyset) = \operatorname{int}(\mathbb{R} \setminus U)$。
取穿孔直线开集 $U \coloneqq \mathbb{R} \setminus \{0\} \in \mathcal{O}(\mathbb{R})$，计算得：

$$
\begin{aligned}
\neg U &= \operatorname{int}(\{0\}) = \emptyset, \qquad
\neg\neg U = \operatorname{int}(\mathbb{R} \setminus \emptyset) = \mathbb{R} \neq U, \\
U \cup \neg U &= (\mathbb{R} \setminus \{0\}) \cup \emptyset = \mathbb{R} \setminus \{0\} \neq \mathbb{R}.
\end{aligned}
$$

（另取 $V = (0, \infty)$，则 $\neg V = (-\infty, 0)$，虽有 $\neg\neg V = V$，但 $V \cup \neg V = \mathbb{R} \setminus \{0\} \neq \mathbb{R}$，排中律仍失效。）

**9.5.** **(a) 无点满射 $A \to \mathbf{2}^A$ 的证明（Cantor 定理的范畴推广）。**

用反证法：假设存在对象 $A \in \mathcal{C}$ 与点满射 $g \colon A \to \mathbf{2}^A$（即对每个整体元素 $\ulcorner h \urcorner \colon 1 \to \mathbf{2}^A$，均存在整体元素 $a \colon 1 \to A$ 使 $g \circ a = \ulcorner h \urcorner$）。

令 $\tilde{g} \coloneqq \operatorname{ev}_{A, \mathbf{2}} \circ (g \times \mathrm{id}_A) \colon A \times A \to \mathbf{2}$。任取态射 $h \colon A \to \mathbf{2}$，按习题 9.1(c) 构造其名称 $\ulcorner h \urcorner \coloneqq \lambda(h \circ \pi_2) \colon 1 \to \mathbf{2}^A$，并由 $g$ 的点满射性取点 $a \colon 1 \to A$ 使 $g \circ a = \ulcorner h \urcorner$。则对任意整体元素 $x \colon 1 \to A$，有

$$
\tilde{g} \circ \langle a, x \rangle
= \operatorname{ev}_{A, \mathbf{2}} \circ \langle g \circ a, x \rangle
= \operatorname{ev}_{A, \mathbf{2}} \circ (\ulcorner h \urcorner \times \mathrm{id}_A) \circ \langle \mathrm{id}_1, x \rangle
= h \circ \pi_2 \circ \langle \mathrm{id}_1, x \rangle = h \circ x.
$$

由此 $\tilde{g} \colon A \times A \to \mathbf{2}$ 满足定理 9.9（Lawvere 不动点定理）的点满射前提。应用定理 9.9，对象 $\mathbf{2}$ 必具有不动点性质：对自态射 $\neg \colon \mathbf{2} \to \mathbf{2}$，存在整体元素 $y \colon 1 \to \mathbf{2}$ 使 $\neg \circ y = y$。这与假设“$\neg \colon \mathbf{2} \to \mathbf{2}$ 无不动点”（其非平凡性亦由 $t \neq f$ 及 $\neg t = f,\; \neg f = t$ 所见证）直接矛盾。故对任意对象 $A \in \mathcal{C}$，不存在点满射 $A \to \mathbf{2}^A$。

**(b) 自然数对象（NNO）在 CCC 中由无参数原始递归提升为带参数原始递归。**

回忆自然数对象 $(N, 0 \colon 1 \to N, s \colon N \to N)$ 的无参数泛性质：对任意对象 $X \in \mathcal{C}$、整体元素 $x_0 \colon 1 \to X$ 与自态射 $k \colon X \to X$，存在**唯一**态射 $u \colon N \to X$ 满足

$$
u \circ 0 = x_0, \qquad u \circ s = k \circ u.
$$

现给定参数对象 $B$、基值态射 $f_0 \colon B \to A$ 与步进态射 $t \colon A \to A$，欲证明存在**唯一**态射 $f \colon B \times N \to A$ 满足两条带参数递归方程：

$$
\text{(R1)}\; f \circ \langle \mathrm{id}_B,\, 0 \circ !_B \rangle = f_0, \qquad
\text{(R2)}\; f \circ (\mathrm{id}_B \times s) = t \circ f.
$$

**存在性（柯里化至指数对象 $A^B$）**：记对称交换同构为 $\tau_{B,N} = \langle \pi_2, \pi_1 \rangle \colon B \times N \xrightarrow{\cong} N \times B$（其逆记作 $\tau_{N,B} \colon N \times B \to B \times N$）。在 NNO 泛性质中选取目标对象 $X \coloneqq A^B$，并设定：

- 基值 $x_0 \coloneqq \lambda(f_0 \circ \pi_2) \colon 1 \to A^B$（其中 $\pi_2 \colon 1 \times B \to B$），它满足 $\operatorname{ev}_{B,A} \circ (x_0 \times \mathrm{id}_B) = f_0 \circ \pi_2$；
- 步进 $k \coloneqq t^B \coloneqq \lambda(t \circ \operatorname{ev}_{B,A}) \colon A^B \to A^B$，它满足 $\operatorname{ev}_{B,A} \circ (t^B \times \mathrm{id}_B) = t \circ \operatorname{ev}_{B,A}$。

由 NNO 泛性质，存在唯一态射 $u \colon N \to A^B$ 使 $u \circ 0 = x_0$ 且 $u \circ s = t^B \circ u$。令

$$
f \coloneqq \operatorname{ev}_{B,A} \circ (u \times \mathrm{id}_B) \circ \tau_{B,N} \colon B \times N \longrightarrow A.
$$

逐一验证 (R1) 与 (R2)：

$$
\begin{aligned}
f \circ \langle \mathrm{id}_B, 0 \circ !_B \rangle
&= \operatorname{ev}_{B,A} \circ (u \times \mathrm{id}_B) \circ \langle 0 \circ !_B, \mathrm{id}_B \rangle \\
&= \operatorname{ev}_{B,A} \circ \bigl((u \circ 0) \times \mathrm{id}_B\bigr) \circ \langle !_B, \mathrm{id}_B \rangle \\
&= \operatorname{ev}_{B,A} \circ (x_0 \times \mathrm{id}_B) \circ \langle !_B, \mathrm{id}_B \rangle \\
&= f_0 \circ \pi_2 \circ \langle !_B, \mathrm{id}_B \rangle = f_0; \\[4pt]
f \circ (\mathrm{id}_B \times s)
&= \operatorname{ev}_{B,A} \circ (u \times \mathrm{id}_B) \circ \tau_{B,N} \circ (\mathrm{id}_B \times s) \\
&= \operatorname{ev}_{B,A} \circ (u \times \mathrm{id}_B) \circ (s \times \mathrm{id}_B) \circ \tau_{B,N} \\
&= \operatorname{ev}_{B,A} \circ \bigl((u \circ s) \times \mathrm{id}_B\bigr) \circ \tau_{B,N} \\
&= \operatorname{ev}_{B,A} \circ \bigl((t^B \circ u) \times \mathrm{id}_B\bigr) \circ \tau_{B,N} \\
&= \operatorname{ev}_{B,A} \circ (t^B \times \mathrm{id}_B) \circ (u \times \mathrm{id}_B) \circ \tau_{B,N} \\
&= t \circ \operatorname{ev}_{B,A} \circ (u \times \mathrm{id}_B) \circ \tau_{B,N} = t \circ f.
\end{aligned}
$$

**唯一性**：设另有态射 $f' \colon B \times N \to A$ 亦满足 (R1) 与 (R2)。令其柯里化转置为 $u' \coloneqq \lambda(f' \circ \tau_{N,B}) \colon N \to A^B$（从而 $f' = \operatorname{ev}_{B,A} \circ (u' \times \mathrm{id}_B) \circ \tau_{B,N}$）。反复运用习题 9.1(b) 的自然性公式 $\lambda(h \circ (g \times \mathrm{id}_B)) = (\lambda h) \circ g$：

- 在 $1 \times B$ 上由终对象唯一性有 $\pi_1 = !_B \circ \pi_2$，故 $\tau_{N,B} \circ (0 \times \mathrm{id}_B) = \langle \pi_2,\, 0 \circ \pi_1 \rangle = \langle \mathrm{id}_B,\, 0 \circ !_B \rangle \circ \pi_2$，从而
  
$$
u' \circ 0 = \lambda\bigl(f' \circ \tau_{N,B} \circ (0 \times \mathrm{id}_B)\bigr)
  = \lambda\bigl(f' \circ \langle \mathrm{id}_B, 0 \circ !_B \rangle \circ \pi_2\bigr)
  = \lambda(f_0 \circ \pi_2) = x_0;
$$
- 由 (R2) 与 $t^B$ 的定义得
  
$$
\begin{aligned}
u' \circ s
  &= \lambda\bigl(f' \circ \tau_{N,B} \circ (s \times \mathrm{id}_B)\bigr)
   = \lambda\bigl(f' \circ (\mathrm{id}_B \times s) \circ \tau_{N,B}\bigr)
   = \lambda\bigl(t \circ f' \circ \tau_{N,B}\bigr) \\
  &= \lambda\bigl(t \circ \operatorname{ev}_{B,A} \circ (u' \times \mathrm{id}_B)\bigr)
   = \lambda\bigl(\operatorname{ev}_{B,A} \circ (t^B \times \mathrm{id}_B) \circ (u' \times \mathrm{id}_B)\bigr)
   = t^B \circ u'.
\end{aligned}
$$

由 NNO 泛性质的唯一性必有 $u' = u$，再反柯里化即得 $f' = f$。证毕。

**9.6.** 以下用不含任何递归、异常或 `undefined` 的全函数 Haskell 代码给出 (a) 全部指数律同构见证与 (b) 直觉主义命题逻辑重言式的构造性证明：

```haskell
import Data.Void (Void, absurd)

-- =====================================================================
-- (a) 指数算术律的互逆函数见证
-- =====================================================================
-- 1. $C^{A \times B} \iso (C^B)^A$
expProdCurry :: ((a, b) -> c) -> (a -> (b -> c))
expProdCurry f = \a -> \b -> f (a, b)

expProdUncurry :: (a -> (b -> c)) -> ((a, b) -> c)
expProdUncurry g = \(a, b) -> g a b

-- 2. $A^1 \iso A$
expUnitTo :: (() -> a) -> a
expUnitTo f = f ()

expUnitFrom :: a -> (() -> a)
expUnitFrom a = \_ -> a

-- 3. $A^0 \iso 1$
expVoidTo :: (Void -> a) -> ()
expVoidTo _ = ()

expVoidFrom :: () -> (Void -> a)
expVoidFrom () = absurd

-- =====================================================================
-- (b) 直觉主义命题逻辑重言式的 Curry-Howard 构造性证明
-- =====================================================================
type Not a = a -> Void

-- 1. $\neg(A \vee B) \leftrightarrow (\neg A \wedge \neg B)$
deMorganSumTo :: Not (Either a b) -> (Not a, Not b)
deMorganSumTo notEither = (notEither . Left, notEither . Right)

deMorganSumFrom :: (Not a, Not b) -> Not (Either a b)
deMorganSumFrom (notA, notB) = either notA notB

-- 2. $(\neg A \vee \neg B) \to \neg(A \wedge B)$
deMorganProd :: Either (Not a) (Not b) -> Not (a, b)
deMorganProd (Left  notA) (a, _) = notA a
deMorganProd (Right notB) (_, b) = notB b

-- 3. $\neg\neg(A \vee \neg A)$: 双重否定下的排中律!
doubleNegLEM :: Not (Not (Either a (Not a)))
doubleNegLEM refuteLEM =
  let notA :: Not a
      notA a = refuteLEM (Left a)
  in refuteLEM (Right notA)
```

**为何 $\neg\neg(A \vee \neg A)$ 在直觉主义逻辑中竟是可证的？**

- 直接证明排中律 $A \vee \neg A$ 要求我们在对命题 $A$ 一无所知时，就凭空给出 $A$ 的构造性证据（`Left a`）或构造出 $A$ 导致矛盾的证明（`Right notA`），这对一般类型 $A$ 在计算上是不可能的（例如当 $A$ 代表停机命题时，这相当于解决停机问题）。
- 然而，证明**双重否定** $\neg\neg(A \vee \neg A) = ((A \vee \neg A) \to \bot) \to \bot$ 只需表明“**排中律不可能被反驳**”。此时我们被赋予了一个假设的反驳者 `refuteLEM :: Either a (a -> Void) -> Void`。利用它，我们分两步触发矛盾：
  
1. 先假设得到一个 $a \colon A$，把它包成 `Left a` 交由 `refuteLEM` 立刻推导出 `Void`——这本身就构造出了一个合法函数 `notA :: a -> Void`（即证明了 $\neg A$）。
2. 随后，把这个构造好的 `Right notA :: Either a (Not a)` 再次交由 `refuteLEM`，直接得出 `Void`。

  从计算视角看，构造性证明借助**续延**（continuation）**的重入调用**：先“假装”自己只有 $\neg A$（`Right notA`）去调用反驳者；如果反驳者回传了一个 $a \colon A$ 来测试 `notA`，便将这枚 $a$ 改包为 `Left a` 重新传入同一个反驳者。因此“$\neg(A \vee \neg A)$ 必然自相矛盾”在直觉主义逻辑中完全成立，这与“无证据地断定 $A \vee \neg A$ 成立”存在本质区别。

## 第 10 章

**10.1.** 设 $\mathcal{A}$ 为阿贝尔范畴，$f \colon A \to B$ 为其中任意态射。

1. **单态射的零核刻画**：
  
- *（$\Rightarrow$）*设 $f$ 为单态射，且 $g \colon Z \to A$ 满足 $f \circ g = 0$。由预加性范畴中零态射的吸收律（定义 10.1），有 $f \circ 0_{Z, A} = 0 = f \circ g$。由单态射的左消去性立得 $g = 0_{Z, A}$。
- *（$\Leftarrow$）*任取对象 $Z$ 与一对态射 $g_1, g_2 \colon Z \rightrightarrows A$ 满足 $f \circ g_1 = f \circ g_2$。在阿贝尔群 $\operatorname{Hom}_{\mathcal{A}}(Z, B)$ 中相减并利用复合的双线性性，得
    
$$
f \circ (g_1 - g_2) = f \circ g_1 - f \circ g_2 = 0.
$$

    依题设条件必有 $g_1 - g_2 = 0$，即 $g_1 = g_2$，故 $f$ 为单态射。

  （注：由此亦知 $f$ 单 $\iff 0 \to A$ 满足 $f$ 的核泛性质 $\iff \operatorname{ker}(f) \cong 0$。）
2. **平衡性（单态射 $+$ 满态射 $\implies$ 同构）**：
  设 $f \colon A \to B$ 既是单态射又是满态射。
  
- 由第 1 步，任何满足 $f \circ g = 0$ 的 $g \colon Z \to A$ 必为 $0$，从而唯一分解通过零态射 $0 \to A$，故 $0 \to A$ 是 $f$ 的核（$\operatorname{ker}(f) \cong 0$）。考察余像 $\operatorname{coim}(f) = \operatorname{coker}(0 \to A)$：任何态射 $p \colon A \to W$ 均自动满足 $p \circ (0 \to A) = 0$，故 $\mathrm{id}_A \colon A \to A$ 满足余核的泛性质，由此典范满态射 $q \colon A \twoheadrightarrow \operatorname{coim}(f)$ 是**同构**。
- 对偶地，因 $f$ 是满态射，任何满足 $h \circ f = 0$ 的 $h \colon B \to W$ 必满足 $h \circ f = 0 \circ f \implies h = 0$，故 $B \to 0$ 是 $f$ 的余核（$\operatorname{coker}(f) \cong 0$）。于是 $\operatorname{im}(f) = \operatorname{ker}(B \to 0)$ 满足 $\mathrm{id}_B \colon B \to B$ 为核，典范单态射 $j \colon \operatorname{im}(f) \hookrightarrow B$ 是**同构**。
- 按阿贝尔范畴公理 (A3)（定义 10.8），典范分解 $f = j \circ \bar{f} \circ q$ 中的诱导态射 $\bar{f} \colon \operatorname{coim}(f) \to \operatorname{im}(f)$ 亦是**同构**。

  作为三个同构的复合，$f = j \circ \bar{f} \circ q$ 必为同构。

**10.2.** 对给定的两行短正合列交换图直接应用蛇引理（定理 10.13）。由于上行左态射 $f \colon A \to B$ 是单态射、下行右态射 $g' \colon B' \to C'$ 是满态射，蛇引理保证诱导态射 $f_1 \colon \operatorname{ker}(a) \to \operatorname{ker}(b)$ 亦为单态射且 $g_2 \colon \operatorname{coker}(b) \to \operatorname{coker}(c)$ 亦为满态射，从而得到如下八项正合列：

$$
0 \to \operatorname{ker}(a) \xrightarrow{f_1} \operatorname{ker}(b) \xrightarrow{g_1} \operatorname{ker}(c)
\xrightarrow{\delta} \operatorname{coker}(a) \xrightarrow{f_2} \operatorname{coker}(b) \xrightarrow{g_2} \operatorname{coker}(c) \to 0.
$$

利用命题 10.10(1)–(2) 逐一检验三种情形：

1. **若 $a, c$ 均为单态射**：则 $\operatorname{ker}(a) = 0$ 且 $\operatorname{ker}(c) = 0$。上列前半段退化为正合列 $0 \to \operatorname{ker}(b) \to 0$。由在 $\operatorname{ker}(b)$ 处的正合性得 $\operatorname{ker}(\operatorname{ker}(b) \to 0) = \operatorname{im}(0 \to \operatorname{ker}(b)) = 0$，即 $\operatorname{ker}(b) = 0$，故 $b$ 为单态射。
2. **若 $a, c$ 均为满态射**：则 $\operatorname{coker}(a) = 0$ 且 $\operatorname{coker}(c) = 0$。上列后半段退化为正合列 $0 \to \operatorname{coker}(b) \to 0$，同理立得 $\operatorname{coker}(b) = 0$，故 $b$ 为满态射。
3. **若 $a, c$ 均为同构**：则 $a, c$ 既单又满；由情形 1、2 知 $b$ 既单又满，再由阿贝尔范畴平衡性（命题 10.10(2)）即得 $b$ 为同构。

**10.3.** 1. **证明 $\mathbf{Grp}$ 具有零对象、一切核与一切余核**：
  
- *零对象*：平凡群 $\{e\}$ 对任意群 $G$ 存在唯一群同态 $\{e\} \to G$（$e \mapsto e_G$）与唯一群同态 $G \to \{e\}$（$g \mapsto e$），故 $\{e\}$ 既是始对象又是终对象，为零对象。任意两群间的零态射为常值同态 $0_{G,H}(g) = e_H$。
- *核*：对任意群同态 $f \colon G \to H$，取正规子群 $K = \{g \in G \mid f(g) = e_H\}$ 与包含同态 $i \colon K \hookrightarrow G$。显然 $f \circ i = 0$；若任意群同态 $h \colon Z \to G$ 满足 $f \circ h = 0$，则 $h(Z) \subseteq K$，故存在唯一映射 $\tilde{h} \colon Z \to K$（$\tilde{h}(z) = h(z)$）使 $i \circ \tilde{h} = h$，且 $\tilde{h}$ 自动是群同态。故 $(K, i)$ 是 $f$ 的核。
- *余核*：对 $f \colon G \to H$，令 $N \coloneqq \langle\!\langle f(G) \rangle\!\rangle_H$ 为 $f(G)$ 在 $H$ 中生成的**正规闭包**（即包含 $f(G)$ 的最小正规子群，由全体共轭元 $h f(g) h^{-1}$ 生成），取典范商同态 $q \colon H \twoheadrightarrow H/N$。因 $f(G) \subseteq N$，有 $q \circ f = 0$。任取群同态 $p \colon H \to W$ 满足 $p \circ f = 0$，则 $f(G) \subseteq \operatorname{ker}(p)$；因为同态核 $\operatorname{ker}(p)$ 是 $H$ 的正规子群，必有 $N \subseteq \operatorname{ker}(p)$。由群的商泛性质，存在唯一群同态 $\bar{p} \colon H/N \to W$ 使 $\bar{p} \circ q = p$。故 $(H/N, q)$ 是 $f$ 的余核。
2. **证明 $\mathbf{Grp}$ 中存在不是任何同态之核的单态射**：
  首先注意到，若 $\iota \colon K \to H$ 是某个群同态 $g \colon H \to W$ 的核，则 $\iota$ 的像 $\operatorname{im}(\iota) = \operatorname{ker}(g)$ 必为 $H$ 的**正规子群**（因 $g(hkh^{-1}) = g(h) e_W g(h)^{-1} = e_W$）。

  考察 3 次对称群 $S_3$ 中的 2 阶子群 $S_2 = \{e, (1\,2)\}$ 与其包含嵌入 $\iota \colon S_2 \hookrightarrow S_3$（注：3 阶交错子群 $A_3 \le S_3$ 指数为 $2$，实际上是正规子群且为符号同态 $\mathrm{sgn} \colon S_3 \to \{\pm 1\}$ 的核；真正的非正规反例正是 $S_2 \hookrightarrow S_3$）。显然 $\iota$ 是单态射，但取 $\sigma = (1\,3) \in S_3$ 计算共轭：
  
$$
(1\,3)(1\,2)(1\,3)^{-1} = (2\,3) \notin S_2,
$$

  故 $S_2$ 不是 $S_3$ 的正规子群，从而 $\iota \colon S_2 \hookrightarrow S_3$ **不可能是任何群同态的核**。
  更具体地，$S_2$ 在 $S_3$ 中的正规闭包包含全部对换 $(1\,2), (2\,3), (1\,3)$，即等于整个 $S_3$，因而 $\operatorname{coker}(\iota) = S_3 / S_3 = \{e\}$，继而 $\operatorname{im}(\iota) = \operatorname{ker}(S_3 \to \{e\}) = S_3 \ncong S_2 = \operatorname{coim}(\iota)$，直接违背注 10.9 的纯范畴刻画与公理 (A3)（此外 $\mathbf{Grp}$ 中积与自由积不同构，亦非加性范畴）。

**10.4.** 记 $d \coloneqq \gcd(m, n)$，写作 $m = d m',\; n = d n'$，其中 $\gcd(m', n') = 1$。所给 $\mathbb{Z}/m\mathbb{Z}$ 的投射分解 $P_\bullet \to \mathbb{Z}/m\mathbb{Z} \to 0$ 为

$$
\cdots \longrightarrow 0 \longrightarrow \underbrace{\mathbb{Z}}_{P_1} \xrightarrow{\;\cdot m\;} \underbrace{\mathbb{Z}}_{P_0} \longrightarrow \mathbb{Z}/m\mathbb{Z} \longrightarrow 0
$$

（$\mathbb{Z}$ 为自由 $\mathbb{Z}$-模故投射，且乘以正整数 $m$ 为单射）。

**1. 计算 $\operatorname{Tor}_i^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$：**
删去 $\mathbb{Z}/m\mathbb{Z}$ 后与 $\mathbb{Z}/n\mathbb{Z}$ 做张量 $-\otimes_\mathbb{Z} \mathbb{Z}/n\mathbb{Z}$，利用典范同构 $\mathbb{Z} \otimes_\mathbb{Z} \mathbb{Z}/n\mathbb{Z} \cong \mathbb{Z}/n\mathbb{Z}$，得到链复形

$$
\cdots \longrightarrow 0 \longrightarrow \underbrace{\mathbb{Z}/n\mathbb{Z}}_{\text{1 阶}} \xrightarrow{\;\cdot m\;} \underbrace{\mathbb{Z}/n\mathbb{Z}}_{\text{0 阶}} \longrightarrow 0.
$$

- 当 $i \ge 2$ 时，复形第 $i$ 阶对象为 $0$，故 $\operatorname{Tor}_i^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) = 0$。
- 当 $i = 0$ 时，
  
$$
\begin{aligned}
\operatorname{Tor}_0^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})
  &= H_0 = \operatorname{coker}(\mathbb{Z}/n\mathbb{Z} \xrightarrow{\cdot m} \mathbb{Z}/n\mathbb{Z}) \\
  &= (\mathbb{Z}/n\mathbb{Z}) / \bigl(m(\mathbb{Z}/n\mathbb{Z})\bigr) \cong \mathbb{Z} / (m\mathbb{Z} + n\mathbb{Z}) = \mathbb{Z}/d\mathbb{Z}.
\end{aligned}
$$
- 当 $i = 1$ 时，
  
$$
\operatorname{Tor}_1^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) = H_1 = \operatorname{ker}(\mathbb{Z}/n\mathbb{Z} \xrightarrow{\cdot m} \mathbb{Z}/n\mathbb{Z})
  = \{ \bar{k} \in \mathbb{Z}/n\mathbb{Z} \mid n \mid mk \}.
$$

  因为 $n \mid mk \iff d n' \mid d m' k \iff n' \mid m' k \iff n' \mid k$（利用 $\gcd(m', n') = 1$），该核由 $\overline{n'} \in \mathbb{Z}/n\mathbb{Z}$ 生成，共有 $n / n' = d$ 个元素，即同构于 $\mathbb{Z}/d\mathbb{Z}$。

综上，

$$
\operatorname{Tor}_i^\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) \cong
\begin{cases}
\mathbb{Z}/\gcd(m, n)\mathbb{Z}, & i = 0, 1, \\
0, & i \ge 2.
\end{cases}
$$

**2. 计算 $\operatorname{Ext}_\mathbb{Z}^i(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$：**
删去 $\mathbb{Z}/m\mathbb{Z}$ 后施加逆变函子 $\operatorname{Hom}_\mathbb{Z}(-, \mathbb{Z}/n\mathbb{Z})$。利用自然同构 $\operatorname{Hom}_\mathbb{Z}(\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) \xrightarrow{\cong} \mathbb{Z}/n\mathbb{Z},\; \varphi \mapsto \varphi(1)$，预复合 $(\cdot m)^*$ 满足 $(\varphi \circ (\cdot m))(1) = \varphi(m) = m\,\varphi(1)$，恰好仍对应乘以 $m$，由此得到上链复形

$$
0 \longrightarrow \underbrace{\mathbb{Z}/n\mathbb{Z}}_{\text{0 阶}} \xrightarrow{\;\cdot m\;} \underbrace{\mathbb{Z}/n\mathbb{Z}}_{\text{1 阶}} \longrightarrow 0 \longrightarrow \cdots
$$

- 当 $i \ge 2$ 时，复形第 $i$ 阶为 $0$，故 $\operatorname{Ext}_\mathbb{Z}^i(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) = 0$。
- 当 $i = 0$ 时，$\operatorname{Ext}_\mathbb{Z}^0(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) = H^0 = \operatorname{ker}(\mathbb{Z}/n\mathbb{Z} \xrightarrow{\cdot m} \mathbb{Z}/n\mathbb{Z}) \cong \mathbb{Z}/d\mathbb{Z}$（与 $\operatorname{Hom}_\mathbb{Z}(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z})$ 吻合）。
- 当 $i = 1$ 时，$\operatorname{Ext}_\mathbb{Z}^1(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) = H^1 = \operatorname{coker}(\mathbb{Z}/n\mathbb{Z} \xrightarrow{\cdot m} \mathbb{Z}/n\mathbb{Z}) \cong \mathbb{Z}/d\mathbb{Z}$。

综上，

$$
\operatorname{Ext}_\mathbb{Z}^i(\mathbb{Z}/m\mathbb{Z}, \mathbb{Z}/n\mathbb{Z}) \cong
\begin{cases}
\mathbb{Z}/\gcd(m, n)\mathbb{Z}, & i = 0, 1, \\
0, & i \ge 2.
\end{cases}
$$

**10.5.** 设 $0 \to A_\bullet \xrightarrow{f} B_\bullet \xrightarrow{g} C_\bullet \to 0$ 是 $\mathbf{Ch}(\mathcal{A})$ 中的短正合列，即对每个整数 $k$，行 $0 \to A_k \xrightarrow{f_k} B_k \xrightarrow{g_k} C_k \to 0$ 在 $\mathcal{A}$ 中正合（$f_k = \operatorname{ker}(g_k),\; g_k = \operatorname{coker}(f_k)$），且 $f, g$ 与边界态射交换。

先明确记号：记 $i_k^A \colon \operatorname{ker}(d_k^A) \hookrightarrow A_k$ 为核嵌入，$q_k^A \colon A_k \twoheadrightarrow \operatorname{coker}(d_{k+1}^A)$ 为余核投影（$B, C$ 同理）。因为由公理 (A3)，$d_{k+1}^A$ 分解为满态射 $A_{k+1} \twoheadrightarrow \operatorname{coim}(d_{k+1}^A) \xrightarrow{\cong} \operatorname{im}(d_{k+1}^A)$ 接单态射 $\operatorname{im}(d_{k+1}^A) \hookrightarrow A_k$，故一个态射 $p \colon A_k \to W$ 满足 $p \circ d_{k+1}^A = 0$ 当且仅当 $p \circ (\operatorname{im}(d_{k+1}^A) \hookrightarrow A_k) = 0$，从而 $A_k/\operatorname{im}(d_{k+1}^A) \coloneqq \operatorname{coker}(\operatorname{im}(d_{k+1}^A) \hookrightarrow A_k) \cong \operatorname{coker}(d_{k+1}^A)$。

以下给出**两种完全严格的纯范畴证明**：先给出直接基于泛性质的初等证明（完全独立，不借用蛇引理），再指出用蛇引理的一行快捷推导，最后补全竖直态射 $\bar{d}_n$ 与同调的识别，完成定理 10.24 的证明。

**第一步：证明下行 $0 \to \operatorname{ker}(d_{n-1}^A) \xrightarrow{f'_{n-1}} \operatorname{ker}(d_{n-1}^B) \xrightarrow{g'_{n-1}} \operatorname{ker}(d_{n-1}^C)$ 正合。**

1. *诱导态射的存在性*：由链映射条件 $d_{n-1}^B \circ f_{n-1} \circ i_{n-1}^A = f_{n-2} \circ d_{n-1}^A \circ i_{n-1}^A = 0$，存在唯一 $f'_{n-1}$ 使 $i_{n-1}^B \circ f'_{n-1} = f_{n-1} \circ i_{n-1}^A$；同理存在唯一 $g'_{n-1}$ 使 $i_{n-1}^C \circ g'_{n-1} = g_{n-1} \circ i_{n-1}^B$。
2. *$f'_{n-1}$ 为单态射*：因 $i_{n-1}^B \circ f'_{n-1} = f_{n-1} \circ i_{n-1}^A$ 是两个单态射的复合，故仍为单态射，从而 $f'_{n-1}$ 必为单态射。
3. *证明 $f'_{n-1} = \operatorname{ker}(g'_{n-1})$（从而在 $\operatorname{ker}(d_{n-1}^B)$ 处正合）*：先算 $i_{n-1}^C \circ g'_{n-1} \circ f'_{n-1} = g_{n-1} \circ f_{n-1} \circ i_{n-1}^A = 0$，因 $i_{n-1}^C$ 单故 $g'_{n-1} \circ f'_{n-1} = 0$。
  反之，任取态射 $h \colon W \to \operatorname{ker}(d_{n-1}^B)$ 满足 $g'_{n-1} \circ h = 0$。则
  
$$
g_{n-1} \circ (i_{n-1}^B \circ h) = i_{n-1}^C \circ g'_{n-1} \circ h = 0.
$$

  由 $f_{n-1} = \operatorname{ker}(g_{n-1})$，存在唯一态射 $k \colon W \to A_{n-1}$ 使 $f_{n-1} \circ k = i_{n-1}^B \circ h$。接着计算
  
$$
f_{n-2} \circ d_{n-1}^A \circ k = d_{n-1}^B \circ f_{n-1} \circ k = d_{n-1}^B \circ i_{n-1}^B \circ h = 0.
$$

  因 $f_{n-2}$ 为单态射，立得 $d_{n-1}^A \circ k = 0$。由 $i_{n-1}^A = \operatorname{ker}(d_{n-1}^A)$，存在唯一 $\tilde{k} \colon W \to \operatorname{ker}(d_{n-1}^A)$ 使 $i_{n-1}^A \circ \tilde{k} = k$。验证：
  
$$
i_{n-1}^B \circ (f'_{n-1} \circ \tilde{k}) = f_{n-1} \circ i_{n-1}^A \circ \tilde{k} = f_{n-1} \circ k = i_{n-1}^B \circ h,
$$

  因 $i_{n-1}^B$ 单故 $f'_{n-1} \circ \tilde{k} = h$（且因 $f'_{n-1}$ 单，$\tilde{k}$ 唯一）。由此证明了 $f'_{n-1} = \operatorname{ker}(g'_{n-1})$，下行精确正合。

**第二步：证明上行 $A_n/\operatorname{im}(d_{n+1}^A) \xrightarrow{\bar{f}_n} B_n/\operatorname{im}(d_{n+1}^B) \xrightarrow{\bar{g}_n} C_n/\operatorname{im}(d_{n+1}^C) \to 0$ 正合。**
这精确是第一步在**对偶阿贝尔范畴 $\mathcal{A}^{\mathrm{op}}$** 中的镜像。具体地：在 $\mathcal{A}^{\mathrm{op}}$ 中，$0 \to C_k \xrightarrow{g_k^{\mathrm{op}}} B_k \xrightarrow{f_k^{\mathrm{op}}} A_k \to 0$ 是短正合列，而 $\operatorname{coker}_{\mathcal{A}}(d_{n+1}^A) = \operatorname{ker}_{\mathcal{A}^{\mathrm{op}}}((d_{n+1}^A)^{\mathrm{op}})$。由第一步立得 $0 \to \operatorname{coker}(d_{n+1}^C) \to \operatorname{coker}(d_{n+1}^B) \to \operatorname{coker}(d_{n+1}^A)$ 在 $\mathcal{A}^{\mathrm{op}}$ 中正合，反转箭头即得 $\mathcal{A}$ 中的右正合列

$$
\operatorname{coker}(d_{n+1}^A) \xrightarrow{\;\bar{f}_n\;} \operatorname{coker}(d_{n+1}^B) \xrightarrow{\;\bar{g}_n\;} \operatorname{coker}(d_{n+1}^C) \longrightarrow 0.
$$

（*注*：亦可通过直接对两层短正合列 $0 \to A_{n+1} \to B_{n+1} \to C_{n+1} \to 0$ 与 $0 \to A_n \to B_n \to C_n \to 0$ 应用蛇引理的余核段，以及对第 $n-1, n-2$ 层应用蛇引理的核段，直接得到上述两行正合列。）

**第三步：验证辅助图竖直态射 $\bar{d}_n$ 的良定义性及核/余核与同调的重合。**
对 $A_\bullet$（$B_\bullet, C_\bullet$ 相同），因 $d_{n-1}^A \circ d_n^A = 0$，存在唯一 $\tilde{d}_n^A \colon A_n \to \operatorname{ker}(d_{n-1}^A)$ 使 $i_{n-1}^A \circ \tilde{d}_n^A = d_n^A$；又 $i_{n-1}^A \circ \tilde{d}_n^A \circ d_{n+1}^A = d_n^A \circ d_{n+1}^A = 0$ 且 $i_{n-1}^A$ 单，故 $\tilde{d}_n^A \circ d_{n+1}^A = 0$，从而唯一分解为 $\tilde{d}_n^A = \bar{d}_n^A \circ q_n^A$，其中 $\bar{d}_n^A \colon \operatorname{coker}(d_{n+1}^A) \to \operatorname{ker}(d_{n-1}^A)$。由 $i_{n-1}^A$ 单、$q_n^A$ 满及 $f, g$ 为链映射，辅助图中两方框皆自动交换。最后：

- 任意态射 $p \colon \operatorname{ker}(d_{n-1}^A) \to W$ 满足 $p \circ \bar{d}_n^A = 0 \iff p \circ \bar{d}_n^A \circ q_n^A = p \circ \tilde{d}_n^A = 0$，故 $\operatorname{coker}(\bar{d}_n^A) \cong \operatorname{coker}(\tilde{d}_n^A) = \operatorname{ker}(d_{n-1}^A)/\operatorname{im}(d_n^A) = H_{n-1}(A_\bullet)$；
- 由对偶性与核的泛性质，考察短正合列 $0 \to \operatorname{im}(d_{n+1}^A) \to \operatorname{ker}(d_n^A) \to H_n(A_\bullet) \to 0$ 与 $0 \to \operatorname{im}(d_{n+1}^A) \to A_n \to \operatorname{coker}(d_{n+1}^A) \to 0$，由蛇引理（或直接核验证）立得 $\operatorname{ker}(\bar{d}_n^A) \cong \operatorname{ker}(d_n^A)/\operatorname{im}(d_{n+1}^A) = H_n(A_\bullet)$。

至此，定理 10.24 证明中蛇引理的全部前提严格闭合。

**10.6.** **第一部分：空心四面体表面 $S^2$ 的定向单纯复形与边界矩阵。**

取 4 个顶点 $v_0, v_1, v_2, v_3$（$C_0 = \mathbb{Q}^4$）、6 条按顶点编号递增定向的边（$C_1 = \mathbb{Q}^6$）：

$$
\begin{gathered}
e_0 = [v_0, v_1],\quad e_1 = [v_0, v_2],\quad e_2 = [v_0, v_3], \\
e_3 = [v_1, v_2],\quad e_4 = [v_1, v_3],\quad e_5 = [v_2, v_3],
\end{gathered}
$$

以及 4 个按顶点编号递增定向的三角形面（$C_2 = \mathbb{Q}^4$）：

$$
f_0 = [v_1, v_2, v_3],\quad f_1 = [v_0, v_2, v_3],\quad
f_2 = [v_0, v_1, v_3],\quad f_3 = [v_0, v_1, v_2].
$$

依据标准单纯边界公式 $\partial_1([v_i, v_j]) = v_j - v_i$ 与 $\partial_2([v_i, v_j, v_k]) = [v_j, v_k] - [v_i, v_k] + [v_i, v_j]$：

- $\partial_2(f_0) = e_5 - e_4 + e_3$，$\partial_2(f_1) = e_5 - e_2 + e_1$，$\partial_2(f_2) = e_4 - e_2 + e_0$，$\partial_2(f_3) = e_3 - e_1 + e_0$。

于是两个边界矩阵 $d_1 \colon \mathbb{Q}^6 \to \mathbb{Q}^4$（$4 \times 6$）与 $d_2 \colon \mathbb{Q}^4 \to \mathbb{Q}^6$（$6 \times 4$）为：

$$
d_1 = \begin{pmatrix}
-1 & -1 & -1 & 0 & 0 & 0 \\
1 & 0 & 0 & -1 & -1 & 0 \\
0 & 1 & 0 & 1 & 0 & -1 \\
0 & 0 & 1 & 0 & 1 & 1
\end{pmatrix},
\qquad
d_2 = \begin{pmatrix}
0 & 0 & 1 & 1 \\
0 & 1 & 0 & -1 \\
0 & -1 & -1 & 0 \\
1 & 0 & 0 & 1 \\
-1 & 0 & 1 & 0 \\
1 & 1 & 0 & 0
\end{pmatrix}.
$$

手工复核：$d_1 d_2 = 0_{4 \times 4}$；$d_1$ 各行之和为零且第 2–4 行在前三列构成 $I_3$，故 $\operatorname{rank}(d_1) = 3$；$d_2$ 在第 1、2、4 行的 $(f_2, f_1, f_0)$ 三列构成 $I_3$，且基本二维闭链 $f_0 - f_1 + f_2 - f_3$ 满足 $d_2(1, -1, 1, -1)^T = 0$，故 $\operatorname{rank}(d_2) = 3$。从而 Betti 数为：

$$
b_0 = (4 - 0) - 3 = 1, \qquad
b_1 = (6 - 3) - 3 = 0, \qquad
b_2 = (4 - 3) - 0 = 1,
$$

且 Euler 示性数 $\chi(S^2) = 4 - 6 + 4 = 2 = b_0 - b_1 + b_2$ 完全吻合。

**第二部分：TypeScript 完整验证程序。**

```typescript
interface ChainComplex {
  readonly dims: number[];
  readonly boundaries: number[][][]; // boundaries[k] 表示 $d_{k+1} \colon C_{k+1} \to C_k$
}

function matMul(A: number[][], B: number[][]): number[][] {
  return A.map((row) =>
    B[0].map((_, j) => row.reduce((acc, a, k) => acc + a * B[k][j], 0))
  );
}

function isZeroMat(M: number[][]): boolean {
  return M.every((row) => row.every((x) => Math.abs(x) < 1e-9));
}

function matrixRank(M: number[][]): number {
  const A = M.map((r) => r.slice());
  const rows = A.length;
  const cols = rows > 0 ? A[0].length : 0;
  let rank = 0;
  for (let c = 0; c < cols && rank < rows; c++) {
    let piv = rank;
    while (piv < rows && Math.abs(A[piv][c]) < 1e-9) piv++;
    if (piv === rows) continue;
    [A[rank], A[piv]] = [A[piv], A[rank]];
    for (let i = rank + 1; i < rows; i++) {
      const factor = A[i][c] / A[rank][c];
      for (let j = c; j < cols; j++) A[i][j] -= factor * A[rank][j];
    }
    rank++;
  }
  return rank;
}

function verifyComplex(C: ChainComplex): boolean {
  for (let k = 0; k + 1 < C.boundaries.length; k++) {
    if (!isZeroMat(matMul(C.boundaries[k], C.boundaries[k + 1]))) return false;
  }
  return true;
}

function bettiNumbers(C: ChainComplex): number[] {
  return C.dims.map((dimK, k) => {
    const rankDk   = k === 0 ? 0 : matrixRank(C.boundaries[k - 1]);
    const rankDkp1 = k >= C.boundaries.length ? 0 : matrixRank(C.boundaries[k]);
    return (dimK - rankDk) - rankDkp1;
  });
}

// 空心四面体表面 $S^2$: 4 顶点, 6 条定向边, 4 个定向面
const d1: number[][] = [
  [-1, -1, -1,  0,  0,  0],
  [ 1,  0,  0, -1, -1,  0],
  [ 0,  1,  0,  1,  0, -1],
  [ 0,  0,  1,  0,  1,  1],
];

const d2: number[][] = [
  [ 0,  0,  1,  1],
  [ 0,  1,  0, -1],
  [ 0, -1, -1,  0],
  [ 1,  0,  0,  1],
  [-1,  0,  1,  0],
  [ 1,  1,  0,  0],
];

const tetrahedronS2: ChainComplex = {
  dims: [4, 6, 4],
  boundaries: [d1, d2],
};

// 验证链复形公理与 Betti 数输出
const isValid = verifyComplex(tetrahedronS2); // true (d1 * d2 == 0)
const betti   = bettiNumbers(tetrahedronS2);  // [1, 0, 1]
if (!isValid || betti.join(",") !== "1,0,1") {
  throw new Error("Verification failed!");
}
console.log("S^2 complex valid:", isValid, "Betti numbers:", betti);
```

## 第 11 章

**11.1.** 在 Sierpiński 空间 $S = \{0, 1\}$ 上，开集格 $\mathrm{Open}(S) = \{\emptyset, \{1\}, S\}$ 是三元全序格 $\emptyset \subset \{1\} \subset S$，交为 $\cap$（取小），并为 $\cup$（取大）。按定义 11.16，蕴含 $U \Rightarrow V$ 是满足 $R \cap U \subseteq V$ 的最大开集 $R \in \mathrm{Open}(S)$：

- 若 $U \subseteq V$，则 $S \cap U = U \subseteq V$，故 $U \Rightarrow V = S$；
- $\{1\} \Rightarrow \emptyset$：条件 $R \cap \{1\} = \emptyset$ 在 $\mathrm{Open}(S)$ 中仅有 $R = \emptyset$ 满足，故 $\{1\} \Rightarrow \emptyset = \emptyset$；
- $S \Rightarrow \emptyset$：条件 $R \cap S = R = \emptyset$ 仅有 $R = \emptyset$，故 $S \Rightarrow \emptyset = \emptyset$；
- $S \Rightarrow \{1\}$：条件 $R \cap S = R \subseteq \{1\}$ 的最大开集解为 $R = \{1\}$，故 $S \Rightarrow \{1\} = \{1\}$。

由此否定 $\neg U \coloneqq (U \Rightarrow \emptyset)$ 为 $\neg\emptyset = S,\; \neg\{1\} = \emptyset,\; \neg S = \emptyset$。完整运算表如下：

| $U \Rightarrow V$ | $V = \emptyset$ | $V = \{1\}$ | $V = S$ |
| --- | --- | --- | --- |
| $U = \emptyset$ | $S$ | $S$ | $S$ |
| $U = \{1\}$ | $\emptyset$ | $S$ | $S$ |
| $U = S$ | $\emptyset$ | $\{1\}$ | $S$ |

| $U$ | $\neg U = (U \Rightarrow \emptyset)$ |
| --- | --- |
| $\emptyset$ | $S$ |
| $\{1\}$ | $\emptyset$ |
| $S$ | $\emptyset$ |

直接查表验证两条直觉主义特征现象：

$$
\neg\neg\{1\} = \neg(\emptyset) = S \neq \{1\}, \qquad
\{1\} \lor \neg\{1\} = \{1\} \cup \emptyset = \{1\} \neq S.
$$

可见双重否定消去律与排中律在 Sierpiński Topos $\mathbf{Sh}(S)$ 中均不成立。

**11.2.** 在任意 Heyting 代数 $(H, \le, \land, \lor, \bot, \Rightarrow)$ 中，公理为对一切 $a, b, c \in H$ 有

$$
c \le (a \Rightarrow b) \;\Longleftrightarrow\; (a \land c) \le b, \qquad \neg a \coloneqq (a \Rightarrow \bot).
$$

逐条证明四条定律：

1. **证明 $a \land \neg a = \bot$**：
  由偏序自反性有 $\neg a \le \neg a = (a \Rightarrow \bot)$。在伴随公理中取 $c = \neg a,\; b = \bot$，立得 $a \land \neg a \le \bot$。另一方面 $\bot$ 是最小元，故 $\bot \le a \land \neg a$。由反对称性得 $a \land \neg a = \bot$。
2. **证明 $a \le \neg\neg a$**：
  由第 1 步与交运算的交换律，有 $\neg a \land a = a \land \neg a = \bot \le \bot$。将伴随公理应用于三元组 $(\neg a, \bot, a)$，立即等价得到
  
$$
a \le (\neg a \Rightarrow \bot) = \neg\neg a.
$$
3. **证明若 $a \le b$ 则 $\neg b \le \neg a$**：
  假设 $a \le b$。因交运算保序并结合第 1 步，得
  
$$
a \land \neg b \le b \land \neg b = \bot.
$$

  由伴随公理即得 $\neg b \le (a \Rightarrow \bot) = \neg a$。
4. **证明 $\neg\neg\neg a = \neg a$**：
  一方面，将第 2 步应用于元素 $\neg a$ 得 $\neg a \le \neg\neg(\neg a) = \neg\neg\neg a$；
  另一方面，对第 2 步的 $a \le \neg\neg a$ 应用第 3 步的反序性，得 $\neg(\neg\neg a) \le \neg a$，即 $\neg\neg\neg a \le \neg a$。
  由偏序反对称性立得 $\neg\neg\neg a = \neg a$。

**11.3.** 先记下一个通用事实：对任意拓扑空间 $X$ 与开集 $U \in \mathrm{Open}(X)$，若某开覆盖 $U = \bigcup_{i \in I} U_i$ 中**包含 $U$ 本身**（即存在 $i_0 \in I$ 使 $U_{i_0} = U$），则任何预层 $F$ 在该覆盖上的层等化子条件皆自动满足。原因在于：对任意相容截面族 $(s_i \in F(U_i))_{i \in I}$，整体截面唯一被迫取为 $s \coloneqq s_{i_0} \in F(U)$，而对每个 $j \in I$ 由相容性自动有 $s|_{U_j} = s_{i_0}|_{U_{i_0} \cap U_j} = s_j|_{U_j} = s_j$。相反，对空集 $U = \emptyset$ 的**空覆盖**（指标集 $I = \emptyset$），等化子条件要求 $F(\emptyset) \to \prod_{i \in \emptyset} F(U_i) \cong 1$ 为等化子（两条平行箭头均射向空积 $1$，彼此相等），从而**等价于 $F(\emptyset) \cong 1$（单点集）**。

1. **证明 $\mathbf{Sh}(\{*\}) \simeq \mathbf{Set}$ 且 $\Omega(\{*\}) \cong \mathbf{2}$**：
  单点空间的开集偏序为 $\mathrm{Open}(\{*\}) = (\emptyset \subset \{*\})$。
  
- $U = \{*\}$ 的任何开覆盖都必须包含 $\{*\}$ 本身，故层条件自动成立；
- $U = \emptyset$ 的非空覆盖必含 $\emptyset$ 本身（自动成立），唯独空覆盖 $I = \emptyset$ 施加强制约束 $F(\emptyset) \cong 1$。

  因此，预层 $F \colon \mathrm{Open}(\{*\})^{\mathrm{op}} \to \mathbf{Set}$ 是层当且仅当 $F(\emptyset)$ 是单点集（此时限制映射 $F(\{*\}) \to F(\emptyset)$ 唯一存在）。定义全局截面函子 $\Gamma \colon \mathbf{Sh}(\{*\}) \to \mathbf{Set},\; F \mapsto F(\{*\})$ 与反方向函子 $K \colon \mathbf{Set} \to \mathbf{Sh}(\{*\})$：对集合 $A$，令 $(KA)(\{*\}) = A,\; (KA)(\emptyset) = \{()\}$。显然 $\Gamma \circ K = \mathrm{id}_{\mathbf{Set}}$；对任意层 $F \in \mathbf{Sh}(\{*\})$，令 $\eta_F \colon F \Rightarrow K(\Gamma F)$ 在 $\{*\}$ 处为 $\mathrm{id}_{F(\{*\})}$，在 $\emptyset$ 处为单点集间的唯一双射 $F(\emptyset) \xrightarrow{\cong} \{()\}$，自然性自动成立，故 $K \circ \Gamma \cong \mathrm{id}_{\mathbf{Sh}(\{*\})}$，确立等价 $\mathbf{Sh}(\{*\}) \simeq \mathbf{Set}$。

  由定理 11.11，子对象分类子 $\Omega \in \mathbf{Sh}(\{*\})$ 在 $\{*\}$ 处的取值为 $\Omega(\{*\}) = \{U' \in \mathrm{Open}(\{*\}) \mid U' \subseteq \{*\}\} = \{\emptyset, \{*\}\} \cong \mathbf{2}$（而在 $\emptyset$ 处 $\Omega(\emptyset) = \{\emptyset\} \cong 1$），对应 $\mathbf{Set}$ 的经典二元布尔真值集。
2. **证明 $\mathbf{Sh}(S) \simeq \mathbf{Set}^{\to}$（Sierpiński 空间 $S = \{0, 1\}$）**：
  开集偏序为三元链 $\mathrm{Open}(S) = (\emptyset \subset \{1\} \subset S)$。逐一检视所有可能开覆盖：
  
- 对 $U = S$：由于包含点 $0$ 的开集*只有* $S$ 自己，故 $S$ 的任何开覆盖必包含 $S$ 本身，层条件自动满足；
- 对 $U = \{1\}$：不含 $\{1\}$ 的开子集仅有 $\emptyset$，无法覆盖 $\{1\}$，故 $\{1\}$ 的任何开覆盖必包含 $\{1\}$ 本身，层条件自动满足；
- 对 $U = \emptyset$：同样唯有空覆盖 $I = \emptyset$ 给出非平凡约束 $F(\emptyset) \cong 1$。

  结论：预层 $F \colon \mathrm{Open}(S)^{\mathrm{op}} \to \mathbf{Set}$ 是层，**当且仅当 $F(\emptyset) \cong 1$**。

  于是层 $F \in \mathbf{Sh}(S)$ 的全部非平凡数据就是限制映射 $r_F \colon F(S) \to F(\{1\})$（因为到单点集 $F(\emptyset)$ 的映射唯一），而层态射 $\tau \colon F \Rightarrow G$ 就是一对集合映射 $(\tau_S, \tau_{\{1\}})$ 满足交换方框 $r_G \circ \tau_S = \tau_{\{1\}} \circ r_F$（在 $\emptyset$ 处的分量与方框由终对象 $G(\emptyset) \cong 1$ 唯一确定且自动交换）。定义函子：
  
$$
\Phi \colon \mathbf{Sh}(S) \to \mathbf{Set}^{\to}, \quad F \mapsto \bigl(F(S) \xrightarrow{r_F} F(\{1\})\bigr),
$$

  
$$
\begin{aligned}
\Psi \colon \mathbf{Set}^{\to} &\to \mathbf{Sh}(S), \\
  (A \xrightarrow{f} B) &\mapsto \bigl(F_f(S) = A,\; F_f(\{1\}) = B,\; F_f(\emptyset) = \{()\},\; r_{F_f} = f\bigr).
\end{aligned}
$$

  显然 $\Phi \circ \Psi = \mathrm{id}_{\mathbf{Set}^{\to}}$，且 $\Psi \circ \Phi \cong \mathrm{id}_{\mathbf{Sh}(S)}$（在 $\emptyset$ 处取单点集间的唯一同构），由此证得 $\mathbf{Sh}(S) \simeq \mathbf{Set}^{\to}$。

**11.4.** 记唯一对象为 $* \in BM$，则 $\operatorname{Hom}_{BM}(*, *) = \mathbb{N}$，态射复合为自然数加法 $+$，恒等态射为 $0$。一个预层 $X \colon (BM)^{\mathrm{op}} \to \mathbf{Set}$ 对应集合 $X = X(*)$ 连同右作用 $X(1) = \alpha \colon X \to X$（一般态射 $n \in \mathbb{N}$ 作用为迭代 $\alpha^n \colon X \to X$）。

**1. 用米田公式计算底层集合 $\Omega(*) = \mathrm{Sieve}(*)$：**
按定理 11.7，$*$ 上的一个筛 $S \subseteq \operatorname{Hom}_{BM}(*, *) = \mathbb{N}$ 是在右复合下封闭的子集，即满足

$$
\forall k \in S,\; \forall m \in \mathbb{N}, \qquad k + m \in S
$$

（也即 $(\mathbb{N}, \le)$ 中的上闭子集）。对一切上闭子集 $S \subseteq \mathbb{N}$ 进行完备分类：

- 若 $S = \emptyset$：它空真满足上闭性，记其对应元素为 $\infty$；
- 若 $S \neq \emptyset$：由自然数的良序性，$S$ 存在唯一最小元 $n \coloneqq \min S \in \mathbb{N}$。因对一切 $k \ge n$ 均有 $k = n + (k - n) \in S$，必有
  
$$
S = S_n \coloneqq \{k \in \mathbb{N} \mid k \ge n\}.
$$

反之，每个 $S_n\ (n \in \mathbb{N})$ 皆非空且互不相同（因为 $\min S_n = n$）。因此映射

$$
\mathrm{Sieve}(*) \xrightarrow{\;\cong\;} \mathbb{N} \cup \{\infty\}, \qquad S_n \longmapsto n,\quad \emptyset \longmapsto \infty
$$

是一个双射。

**2. 计算 $\Omega$ 上的演化映射 $\sigma \coloneqq \Omega(1) \colon \Omega(*) \to \Omega(*)$：**
按定理 11.7，态射 $1 \in \operatorname{Hom}_{BM}(*, *)$ 诱导的限制映射为拉回筛 $1^*(S) = \{u \in \mathbb{N} \mid 1 + u \in S\}$。逐类计算：

- $1^*(\emptyset) = \{u \in \mathbb{N} \mid 1 + u \in \emptyset\} = \emptyset$，对应 $\sigma(\infty) = \infty$；
- $1^*(S_0) = 1^*(\mathbb{N}) = \{u \in \mathbb{N} \mid 1 + u \ge 0\} = \mathbb{N} = S_0$，对应 $\sigma(0) = 0$；
- 对 $n \ge 1$，$1^*(S_n) = \{u \in \mathbb{N} \mid 1 + u \ge n\} = \{u \in \mathbb{N} \mid u \ge n - 1\} = S_{n-1}$，对应 $\sigma(n) = n - 1$。

故 $\Omega = (\mathbb{N} \cup \{\infty\},\, \sigma)$ 上的演化映射恰好是**截断倒计时（前驱）映射**：

$$
\sigma(0) = 0, \qquad \sigma(n) = n - 1\;\;(n \ge 1), \qquad \sigma(\infty) = \infty.
$$

**3. 真值态射 $\mathrm{true} \colon 1 \to \Omega$ 与特征映射的动力系统意义：**
终对象 $1$ 是单点集 $\{*\}$ 配备恒等演化。按定理 11.7，$\mathrm{true}(*)$ 选取极大筛 $t_* = \mathbb{N} = S_0$，在 $\mathbb{N} \cup \{\infty\}$ 中对应元素 $\mathbf{0}$（验证它是动力系统同态：$\sigma(0) = 0$）。

进一步，对任意离散动力系统 $(X, \alpha)$ 及其不变子系统 $A \subseteq X$（满足 $\alpha(A) \subseteq A$），特征态射 $\chi_A \colon X \to \Omega$ 将 $x \in X$ 映到筛 $\{k \in \mathbb{N} \mid \alpha^k(x) \in A\}$：若存在 $k \in \mathbb{N}$ 使 $\alpha^k(x) \in A$，则由 $A$ 的不变性该筛恰为 $S_{n_0}$（$n_0 = \min\{k \in \mathbb{N} \mid \alpha^k(x) \in A\}$，即“经过多少步演化首次落入 $A$”），否则为 $\emptyset \leftrightarrow \infty$（“永不落入 $A$”）。显然 $\chi_A(x) = 0 \iff x \in A$，且 $\chi_A(\alpha(x)) = \sigma(\chi_A(x))$（演化一步后倒计时减 $1$）。

**11.5.** 设 $\mathcal{E}$ 满足 Giraud 公理（定理 11.14）：局部小、具有所有有限极限、具有不交且泛的小余积、等价关系有效且其余等化子泛、以及拥有一个小分离集 $\mathcal{G} \subseteq \operatorname{Ob}(\mathcal{E})$。

首先建立切片范畴 $\mathcal{E}/B$ 的结构引理：考察遗忘函子 $\Sigma_B \colon \mathcal{E}/B \to \mathcal{E},\; (p \colon X \to B) \mapsto X$。

**引理（$\Sigma_B$ 对极限、余极限与单/满态射的创造与反映）**：

1. *有限极限*：$\mathcal{E}/B$ 以 $\mathrm{id}_B \colon B \to B$ 为终对象；两对象 $(X, p), (Y, q)$ 在 $\mathcal{E}/B$ 中的二元积恰好是 $\mathcal{E}$ 中的拉回 $(X \times_B Y \to B)$；对平行对 $f, g \colon (X, p) \rightrightarrows (Y, q)$，$\mathcal{E}$ 中的等化子 $e \colon E \to X$ 赋予 $p \circ e \colon E \to B$ 后恰好构成 $\mathcal{E}/B$ 中的等化子（任何使 $fh = gh$ 的 $h \colon (W, r) \to (X, p)$ 的唯一分解 $\tilde{h} \colon W \to E$ 自动满足 $p \circ e \circ \tilde{h} = p \circ h = r$）。完全类似地，$\Sigma_B$ 精确**创造所有拉回**（$(X, p) \to (Z, s) \leftarrow (Y, q)$ 在 $\mathcal{E}/B$ 中的拉回即底层拉回 $X \times_Z Y$ 配复合到 $B$ 的态射）。
2. *小余极限*：$\Sigma_B$ 精确**创造所有小余极限**。特别地，给定小指标族 $\{(X_i, p_i)\}_{i \in I}$，在 $\mathcal{E}$ 中取余积 $\coprod_{i \in I} X_i$ 并由万有性取唯一结构态射 $\langle p_i \rangle \colon \coprod_i X_i \to B$，直接验得它就是 $\mathcal{E}/B$ 中的余积（特别地始对象为 $0 \to B$）；给定平行对 $f, g \colon (X, p) \rightrightarrows (Y, q)$，因 $q \circ f = p = q \circ g$，底层余等化子 $c \colon Y \to Q$ 唯一诱导出 $\bar{q} \colon Q \to B$ 使 $\bar{q} \circ c = q$，且 $(Q, \bar{q})$ 是 $\mathcal{E}/B$ 中的余等化子；同理 $\Sigma_B$ 创造所有推出。
3. *单态射与满态射的反映*：态射 $f \colon (X, p) \to (Y, q)$ 在 $\mathcal{E}/B$ 中是单态射 $\iff$ 核对 $(X, p) \times_{(Y, q)} (X, p) \rightrightarrows (X, p)$ 为恒等对 $\iff$ $\Sigma_B(f)$ 在 $\mathcal{E}$ 中为单态射（因 $\Sigma_B$ 创造拉回并显然忠实保守）。对偶地（因 $\Sigma_B$ 创造推出），$f$ 在 $\mathcal{E}/B$ 中是满态射 $\iff$ $\Sigma_B(f)$ 在 $\mathcal{E}$ 中是满态射。

现在逐一验证 $\mathcal{E}/B$ 满足全部 Giraud 公理：

1. **局部小与有限极限**：对任意 $(X, p), (Y, q) \in \mathcal{E}/B$，$\operatorname{Hom}_{\mathcal{E}/B}((X,p),(Y,q)) \subseteq \operatorname{Hom}_{\mathcal{E}}(X,Y)$ 是集合的子集，故 $\mathcal{E}/B$ 局部小。由引理第 1 步，$\mathcal{E}/B$ 具有终对象、二元积与等化子，故具有一切有限极限。
2. **小余积存在、不交且泛**：存在性已由引理第 2 步确立。
  
- *不交性*：需要每个余积嵌入 $\iota_j \colon (X_j, p_j) \to (\coprod_i X_i, \langle p_i \rangle)$ 是单态射，且对 $j \neq k$，拉回 $(X_j, p_j) \times_{(\coprod_i X_i, \langle p_i \rangle)} (X_k, p_k)$ 是始对象 $(0 \to B)$。因 $\Sigma_B$ 创造拉回、余积与始对象并反映单态射，上述条件逐字等价于 $\mathcal{E}$ 中余积 $\coprod_i X_i$ 的不交性，故成立。
- *泛性（拉回稳定性）*：将余积锥 $\{\iota_i\}$ 沿任意态射 $g \colon (Y, q) \to (\coprod_i X_i, \langle p_i \rangle)$ 在 $\mathcal{E}/B$ 中拉回，所得图经 $\Sigma_B$ 恰好是在 $\mathcal{E}$ 中沿 $g \colon Y \to \coprod_i X_i$ 的拉回锥。由 $\mathcal{E}$ 中余积的泛性，拉回锥在 $\mathcal{E}$ 中仍是余积，再由 $\Sigma_B$ 创造余积即知它在 $\mathcal{E}/B$ 中亦是余积。
3. **等价关系有效且其余等化子泛**：
  设 $r \colon (R, s) \hookrightarrow (X, p) \times_B (X, p)$ 是 $\mathcal{E}/B$ 中对象 $(X, p)$ 上的等价关系。注意在 $\mathcal{E}$ 中，典范态射 $X \times_B X \to X \times X$ 恒为单态射（若 $u, v \colon W \rightrightarrows X \times_B X$ 复合到 $X \times X$ 相等，则它们到两个分量 $X$ 的投影相等，由拉回泛唯一性立得 $u = v$）。因此复合 $R \hookrightarrow X \times_B X \hookrightarrow X \times X$ 是 $\mathcal{E}$ 中的单态射，且由于 $\Sigma_B$ 精确保持有限积上的核对与拉回构造，$(R \hookrightarrow X \times X)$ 的自反、对称与传递性在 $\mathcal{E}$ 中完全成立，即它是 $\mathcal{E}$ 中 $X$ 上的等价关系。

  由 $\mathcal{E}$ 的有效性公理，$R \rightrightarrows X$ 在 $\mathcal{E}$ 中是其余等化子 $c \colon X \twoheadrightarrow Q$ 的核对（$R \cong X \times_Q X$）。由引理第 1–2 步，$\Sigma_B$ 创造余等化子与拉回，故 $(Q, \bar{p})$ 是 $(R, s) \rightrightarrows (X, p)$ 在 $\mathcal{E}/B$ 中的余等化子，且 $(R, s)$ 正是 $c$ 在 $\mathcal{E}/B$ 中的核对。故 $\mathcal{E}/B$ 中每个等价关系皆有效。同样地，任意等价关系余等化子在 $\mathcal{E}/B$ 中的拉回由 $\Sigma_B$ 映为 $\mathcal{E}$ 中的对应拉回，由 $\mathcal{E}$ 的泛性仍为余等化子，从而在 $\mathcal{E}/B$ 中仍为余等化子。
4. **小分离集（生成集）的存在性**：
  设 $\mathcal{G}$ 是 $\mathcal{E}$ 的一个小分离集。定义 $\mathcal{E}/B$ 中的对象族：
  
$$
\mathcal{G}_B \coloneqq \bigl\{\, (G \xrightarrow{u} B) \;\big|\; G \in \mathcal{G},\; u \in \operatorname{Hom}_{\mathcal{E}}(G, B) \,\bigr\}.
$$

  
- *小性*：因 $\mathcal{G}$ 是小集合且 $\mathcal{E}$ 局部小（每个 $\operatorname{Hom}_{\mathcal{E}}(G, B)$ 为集合），故 $\mathcal{G}_B = \coprod_{G \in \mathcal{G}} \operatorname{Hom}_{\mathcal{E}}(G, B)$ 仍是小集合。
- *分离性（与强生成性）*：任取 $\mathcal{E}/B$ 中两条不同态射 $f \neq g \colon (X, p) \rightrightarrows (Y, q)$。因在 $\mathcal{E}$ 中 $f \neq g \colon X \rightrightarrows Y$，由 $\mathcal{G}$ 的分离性存在 $G \in \mathcal{G}$ 与 $x \colon G \to X$ 使 $f \circ x \neq g \circ x$。令 $u \coloneqq p \circ x \colon G \to B$，则 $(G, u) \in \mathcal{G}_B$ 且 $x \colon (G, u) \to (X, p)$ 是 $\mathcal{E}/B$ 中的合法态射，满足 $f \circ x \neq g \circ x$（若按强生成集要求每个对象被来自 $\mathcal{G}_B$ 的态射联合满射覆盖：在 $\mathcal{E}$ 中取满态射 $\coprod_{G \in \mathcal{G},\, x \colon G \to X} G \twoheadrightarrow X$，给每一支赋以结构态射 $p \circ x \colon G \to B$，由 $\Sigma_B$ 创造余积并反映满态射，立得 $\mathcal{E}/B$ 中满态射 $\coprod_{(G, u) \in \mathcal{G}_B,\, x \colon (G,u) \to (X,p)} (G, u) \twoheadrightarrow (X, p)$）。

综上，$\mathcal{E}/B$ 满足全部 Giraud 公理，故仍为 Grothendieck Topos。

**11.6.** 以下扩展第 11 章的 TypeScript 实现：采用任意精度整数 `bigint` 作为开子集位掩码（避免 JavaScript `number` 按位运算受限于有符号 32 位截断而在点数 $\ge 32$ 时出错），穷举验证 Heyting 伴随律、三重否定恒等式并判定布尔性，同时在题目指定的四个拓扑以及 32 点、35 点大有限拓扑上执行测试：

```typescript
class FiniteTopologyHeyting {
  readonly name: string;
  readonly opens: readonly bigint[]; // bigint 位掩码
  readonly whole: bigint;

  constructor(
    name: string,
    opens: readonly bigint[],
    whole: bigint
  ) {
    this.name = name;
    this.opens = opens;
    this.whole = whole;
  }

  leq(a: bigint, b: bigint): boolean {
    return (a & b) === a;
  }
  meet(a: bigint, b: bigint): bigint { return a & b; }
  join(a: bigint, b: bigint): bigint { return a | b; }

  // $U \Rightarrow V = \bigcup \{ R \in \mathrm{Open}(X) \mid R \land U \le V \}$
  implies(u: bigint, v: bigint): bigint {
    let acc = 0n;
    for (const r of this.opens) {
      if (this.leq(this.meet(r, u), v)) acc |= r;
    }
    return acc;
  }

  not(u: bigint): bigint { return this.implies(u, 0n); }

  // 1. 穷举验证伴随律: $c \le (a \Rightarrow b) \iff (a \land c) \le b$
  verifyAdjunction(): boolean {
    for (const a of this.opens) {
      for (const b of this.opens) {
        const impl = this.implies(a, b);
        for (const c of this.opens) {
          const lhs = this.leq(c, impl);
          const rhs = this.leq(this.meet(a, c), b);
          if (lhs !== rhs) return false;
        }
      }
    }
    return true;
  }

  // 2. 穷举验证三重否定恒等式: $\neg\neg\neg a = \neg a$
  verifyTripleNegation(): boolean {
    return this.opens.every(
      (a) => this.not(this.not(this.not(a))) === this.not(a)
    );
  }

  // 3. 判定布尔性 (排中律 $a \lor \neg a = \top$, 等价于 $\neg\neg a = a$)
  isBooleanAlgebra(): boolean {
    const lem = this.opens.every(
      (a) => this.join(a, this.not(a)) === this.whole
    );
    const dne = this.opens.every(
      (a) => this.not(this.not(a)) === a
    );
    if (lem !== dne) {
      throw new Error("Heyting algebra inconsistency!");
    }
    return lem;
  }
}

const bit = (i: number): bigint => 1n << BigInt(i);
const mask32 = (1n << 32n) - 1n;
const mask35 = (1n << 35n) - 1n;

// 四个典型有限拓扑与 32/35 点大有限拓扑测试
const topologies: FiniteTopologyHeyting[] = [
  new FiniteTopologyHeyting(
    "Discrete {1,2}", [0b00n, 0b01n, 0b10n, 0b11n], 0b11n
  ),
  new FiniteTopologyHeyting(
    "Indiscrete {1,2}", [0b00n, 0b11n], 0b11n
  ),
  new FiniteTopologyHeyting(
    "Sierpinski {0,1}", [0b00n, 0b10n, 0b11n], 0b11n
  ),
  new FiniteTopologyHeyting(
    "Chain {1,2,3}",
    [0b000n, 0b001n, 0b011n, 0b111n],
    0b111n
  ),
  new FiniteTopologyHeyting(
    "Indiscrete (32pts)", [0n, mask32], mask32
  ),
  new FiniteTopologyHeyting(
    "Indiscrete (35pts)", [0n, mask35], mask35
  ),
  new FiniteTopologyHeyting(
    "Sierpinski (35pts)", [0n, bit(34), mask35], mask35
  ),
];

for (const topo of topologies) {
  console.log(
    topo.name +
    ": adj=" + topo.verifyAdjunction() +
    ", tNeg=" + topo.verifyTripleNegation() +
    ", bool=" + topo.isBooleanAlgebra()
  );
}
```

实测运行输出（Node.js v26）：

```text
Discrete {1,2}: adj=true, tNeg=true, bool=true
Indiscrete {1,2}: adj=true, tNeg=true, bool=true
Sierpinski {0,1}: adj=true, tNeg=true, bool=false
Chain {1,2,3}: adj=true, tNeg=true, bool=false
Indiscrete (32pts): adj=true, tNeg=true, bool=true
Indiscrete (35pts): adj=true, tNeg=true, bool=true
Sierpinski (35pts): adj=true, tNeg=true, bool=false
```

**运行结果分析**：全部七组测试的伴随律与三重否定恒等式均返回 `true`。其中**离散拓扑**与**平庸拓扑**（包括 32 点与 35 点平庸拓扑）均返回 `bool=true`，因为每个开集同时也是闭集；而 **Sierpiński 拓扑**、**三开集链**与 35 点非布尔拓扑均返回 `bool=false`，因为存在非闭开集使排中律与双重否定消去律同时失效。借助 `bigint` 位掩码，程序对任意大小的有限集合均不会遭遇有符号 32 位截断错误。一般地，有限拓扑 $\mathrm{Open}(X)$ 为布尔代数当且仅当其中所有开集皆为闭开集，即底层空间是若干平庸连通分支的不交并。

## 第 12 章

**12.1.** 设 $\mathcal{C}$ 具有终对象 $1$（唯一态射记作 $!_A \colon A \to 1$）与所有二元积（$A \times B$ 配投影 $\pi_1, \pi_2$）。以 $\otimes \coloneqq \times$ 与 $I \coloneqq 1$，典范构造四族结构态射如下：

**1. 显式构造自然同构 $\alpha, \lambda, \rho, \gamma$：**

- **结合子 $\alpha_{A,B,C} \colon (A \times B) \times C \xrightarrow{\cong} A \times (B \times C)$**：
  
$$
\alpha_{A,B,C} \coloneqq \bigl\langle \pi_1 \circ \pi_1,\; \langle \pi_2 \circ \pi_1,\, \pi_2 \rangle \bigr\rangle, \qquad
  \alpha_{A,B,C}^{-1} \coloneqq \bigl\langle \langle \pi_1,\, \pi_1 \circ \pi_2 \rangle,\; \pi_2 \circ \pi_2 \bigr\rangle.
$$

  逐分量检验互逆：
  
$$
\begin{aligned}
\pi_1 \circ \alpha \circ \alpha^{-1} &= \pi_1 \circ \pi_1 \circ \alpha^{-1} = \pi_1, \\
  \pi_1 \circ \pi_2 \circ \alpha \circ \alpha^{-1} &= \pi_2 \circ \pi_1 \circ \alpha^{-1} = \pi_1 \circ \pi_2, \\
  \pi_2 \circ \pi_2 \circ \alpha \circ \alpha^{-1} &= \pi_2 \circ \alpha^{-1} = \pi_2 \circ \pi_2,
\end{aligned}
$$

  由积的泛唯一性得 $\alpha \circ \alpha^{-1} = \mathrm{id}_{A \times (B \times C)}$；完全同理 $\alpha^{-1} \circ \alpha = \mathrm{id}_{(A \times B) \times C}$。对任意态射 $(f, g, h)$，两端 $\alpha_{A',B',C'} \circ ((f \times g) \times h)$ 与 $(f \times (g \times h)) \circ \alpha_{A,B,C}$ 在三个分量上的投影依次为 $f \circ \pi_1 \pi_1,\; g \circ \pi_2 \pi_1,\; h \circ \pi_2$，故 $\alpha$ 自然。
- **左、右单位子 $\lambda_A \colon 1 \times A \xrightarrow{\cong} A$ 与 $\rho_A \colon A \times 1 \xrightarrow{\cong} A$**：
  
$$
\lambda_A \coloneqq \pi_2, \quad \lambda_A^{-1} \coloneqq \langle !_A, \mathrm{id}_A \rangle; \qquad
  \rho_A \coloneqq \pi_1, \quad \rho_A^{-1} \coloneqq \langle \mathrm{id}_A, !_A \rangle.
$$

  验证 $\lambda_A \circ \lambda_A^{-1} = \pi_2 \circ \langle !_A, \mathrm{id}_A \rangle = \mathrm{id}_A$；另一方向，$\pi_2 \circ \lambda_A^{-1} \circ \lambda_A = \pi_2$，且 $\pi_1 \circ \lambda_A^{-1} \circ \lambda_A = !_A \circ \pi_2 = !_{1 \times A} = \pi_1$（终对象唯一性），故 $\lambda_A^{-1} \circ \lambda_A = \mathrm{id}_{1 \times A}$。自然性由 $f \circ \pi_2 = \pi_2 \circ (\mathrm{id}_1 \times f)$ 立得；$\rho_A$ 完全对称。
- **对称同构 $\gamma_{A,B} \colon A \times B \xrightarrow{\cong} B \times A$**：
  
$$
\gamma_{A,B} \coloneqq \langle \pi_2, \pi_1 \rangle.
$$

  显然 $\gamma_{B,A} \circ \gamma_{A,B} = \langle \pi_1, \pi_2 \rangle = \mathrm{id}_{A \times B}$，且对 $(f, g)$ 有 $\gamma_{A',B'} \circ (f \times g) = \langle g \circ \pi_2, f \circ \pi_1 \rangle = (g \times f) \circ \gamma_{A,B}$，故自然且对合。

**2. 验证三角形公理：**
需证 $(\mathrm{id}_A \times \lambda_B) \circ \alpha_{A,1,B} = \rho_A \times \mathrm{id}_B \colon (A \times 1) \times B \to A \times B$。分别左复合两个投影 $\pi_1, \pi_2$：

$$
\begin{aligned}
\pi_1 \circ (\mathrm{id}_A \times \lambda_B) \circ \alpha_{A,1,B}
&= \pi_1 \circ \alpha_{A,1,B} = \pi_1 \circ \pi_1 = \rho_A \circ \pi_1 = \pi_1 \circ (\rho_A \times \mathrm{id}_B), \\
\pi_2 \circ (\mathrm{id}_A \times \lambda_B) \circ \alpha_{A,1,B}
&= \lambda_B \circ \pi_2 \circ \alpha_{A,1,B} = \pi_2 \circ \langle \pi_2 \circ \pi_1, \pi_2 \rangle = \pi_2 = \pi_2 \circ (\rho_A \times \mathrm{id}_B).
\end{aligned}
$$

由积的泛唯一性，三角形公理成立。

**3. 验证五边形公理：**
设从 $((A \times B) \times C) \times D$ 到四个分量的典范投影记为

$$
p_A \coloneqq \pi_1 \pi_1 \pi_1, \qquad
p_B \coloneqq \pi_2 \pi_1 \pi_1, \qquad
p_C \coloneqq \pi_2 \pi_1, \qquad
p_D \coloneqq \pi_2;
$$

设从 $A \times (B \times (C \times D))$ 到四个分量的典范投影记为

$$
q_A \coloneqq \pi_1, \qquad
q_B \coloneqq \pi_1 \pi_2, \qquad
q_C \coloneqq \pi_1 \pi_2 \pi_2, \qquad
q_D \coloneqq \pi_2 \pi_2 \pi_2.
$$

记五边形的两条路径为

$$
R \coloneqq \alpha_{A, B, C \times D} \circ \alpha_{A \times B, C, D}, \qquad
L \coloneqq (\mathrm{id}_A \times \alpha_{B, C, D}) \circ \alpha_{A, B \times C, D} \circ (\alpha_{A, B, C} \times \mathrm{id}_D).
$$

逐次展开两路径的配对表达式：

$$
\begin{aligned}
R &= \alpha_{A, B, C \times D} \circ \bigl\langle \pi_1 \pi_1,\; \langle p_C, p_D \rangle \bigr\rangle
   = \bigl\langle p_A,\; \langle p_B,\, \langle p_C, p_D \rangle \rangle \bigr\rangle, \\
L &= (\mathrm{id}_A \times \alpha_{B, C, D}) \circ \alpha_{A, B \times C, D} \circ \bigl\langle \langle p_A, \langle p_B, p_C \rangle \rangle,\; p_D \bigr\rangle \\
  &= (\mathrm{id}_A \times \alpha_{B, C, D}) \circ \bigl\langle p_A,\; \langle \langle p_B, p_C \rangle, p_D \rangle \bigr\rangle
   = \bigl\langle p_A,\; \langle p_B,\, \langle p_C, p_D \rangle \rangle \bigr\rangle.
\end{aligned}
$$

因此对每个分量 $X \in \{A, B, C, D\}$ 均有 $q_X \circ L = p_X = q_X \circ R$；由嵌套二元积的泛唯一性立得 $L = R$，五边形公理成立。
（顺带可见，对称六边形公理中从 $(A \times B) \times C$ 到 $B \times (C \times A)$ 的两条路径在分量 $B, C, A$ 上的投影均为 $\pi_2 \pi_1,\; \pi_2,\; \pi_1 \pi_1$，亦自动相等，从而 $(\mathcal{C}, \times, 1)$ 构成对称幺半范畴。）

**12.2.** 在对称闭幺半范畴 $(\mathcal{C}, \otimes, I, [-,-])$ 中，回忆定义 12.8：对每个对象 $A \in \operatorname{Ob}(\mathcal{C})$，张量–Hom 伴随 $(- \otimes A) \dashv [A, -]$ 给出关于 $X, B$ 自然的双射

$$
\mathcal{C}(X \otimes A, B) \;\xrightarrow{\;\operatorname{curry}\;}\; \mathcal{C}\bigl(X, [A, B]\bigr),
$$

其逆为 $\operatorname{uncurry}(g) = \operatorname{ev}_{A,B} \circ (g \otimes \mathrm{id}_A)$。换言之，对任意 $f : X \otimes A \to B$，$\operatorname{curry}(f) : X \to [A, B]$ 是唯一满足 $\operatorname{ev}_{A,B} \circ (\operatorname{curry}(f) \otimes \mathrm{id}_A) = f$ 的态射。

**1. 典范构造内部复合 $\mathrm{comp}_{A,B,C}$ 与内部恒等 $u_A$：**\nopagebreak

- **内部复合 $\mathrm{comp}_{A,B,C} : [B, C] \otimes [A, B] \to [A, C]$**：构造如下复合态射
  
```mermaid
flowchart LR
    n0_0["([B,C] ⊗ [A,B]) ⊗ A"]
    n0_1["[B,C] ⊗ ([A,B] ⊗ A) } ⊗ ev_A,B}']"]
    n1_0["C"]
    n1_1["[B,C] ⊗ B"]
    n0_0 -->|"α"| n0_1
    n0_1 --> n1_1
    n1_1 -->|"ev_B,C"| n1_0
```

  对该态射沿伴随 $(- \otimes A) \dashv [A, -]$（取 $X = [B, C] \otimes [A, B]$）取伴随转置，定义
  
$$
\begin{aligned}
\mathrm{comp}_{A,B,C}
    &\coloneqq \operatorname{curry}\Bigl(\operatorname{ev}_{B,C} \circ (\mathrm{id}_{[B,C]} \otimes \operatorname{ev}_{A,B}) \\
    &\qquad\qquad \circ \alpha_{[B,C],[A,B],A}\Bigr).
\end{aligned}
$$

  由伴随刻画，$\mathrm{comp}_{A,B,C}$ 由等式
  
$$
\operatorname{ev}_{A,C} \circ (\mathrm{comp}_{A,B,C} \otimes \mathrm{id}_A)
    = \operatorname{ev}_{B,C} \circ (\mathrm{id}_{[B,C]} \otimes \operatorname{ev}_{A,B}) \circ \alpha
$$

  唯一确定。
- **内部恒等 $u_A : I \to [A, A]$**：对左单位子 $\lambda_A : I \otimes A \xrightarrow{\cong} A$ 沿 $(- \otimes A) \dashv [A, -]$（取 $X = I$）取转置，定义
  
$$
u_A \coloneqq \operatorname{curry}(\lambda_A) : I \longrightarrow [A, A],
$$

  其唯一特征为 $\operatorname{ev}_{A,A} \circ (u_A \otimes \mathrm{id}_A) = \lambda_A$。

（顺带检验：将 $\mathrm{comp}_{A,A,B} \circ (\mathrm{id}_{[A,B]} \otimes u_A)$ 与 $\rho_{[A,B]}$ 同时做 $\operatorname{uncurry}$，利用三角形公理 $(\mathrm{id}_{[A,B]} \otimes \lambda_A) \circ \alpha_{[A,B],I,A} = \rho_{[A,B]} \otimes \mathrm{id}_A$ 即得右单位律；同理利用五边形公理与左单位相干等式可得内部左单位律与结合律，这正是第 13 章中 $\mathcal{C}$ 自丰富为 $\mathcal{C}$-范畴的数据。）

**2. 利用米田引理证明自然同构 $[I, A] \cong A$：**
任取探测对象 $X \in \operatorname{Ob}(\mathcal{C})$，建立如下关于 $X$ 与 $A$ 均自然的双射链：

$$
\begin{aligned}
\mathcal{C}\bigl(X, [I, A]\bigr)
  &\;\xrightarrow{\;\cong\;}\; \mathcal{C}(X \otimes I, A)
    && (\text{伴随 } (- \otimes I) \dashv [I, -]) \\
  &\;\xrightarrow{\;\cong\;}\; \mathcal{C}(X, A)
    && (\text{沿 } \rho_X^{-1} : X \xrightarrow{\cong} X \otimes I \text{ 前复合}).
\end{aligned}
$$

由于 $\rho$ 为自然同构，整条双射链给出可表函子的自然同构 $\mathcal{C}(-, [I, A]) \cong \mathcal{C}(-, A)$（且关于 $A$ 自然）。由米田引理（米田嵌入的全忠实性），必存在关于 $A$ 自然的唯一同构 $[I, A] \xrightarrow{\cong} A$。令 $X = [I, A]$ 代入 $\mathrm{id}_{[I,A]}$ 及令 $X = A$ 代入 $\mathrm{id}_A$，立得显式互逆态射对：

$$
\phi_A = \operatorname{ev}_{I,A} \circ \rho_{[I,A]}^{-1} : [I, A] \to A, \qquad
  \psi_A = \operatorname{curry}(\rho_A) : A \to [I, A].
$$

**3. 利用米田引理证明指数律 $[A \otimes B, C] \cong [A, [B, C]]$：**
任取探测对象 $X \in \operatorname{Ob}(\mathcal{C})$，构造如下关于 $X, A, B, C$ 皆自然的双射链：

$$
\begin{aligned}
\mathcal{C}\bigl(X, [A \otimes B, C]\bigr)
  &\;\cong\; \mathcal{C}\bigl(X \otimes (A \otimes B),\, C\bigr) \\
  &\;\cong\; \mathcal{C}\bigl((X \otimes A) \otimes B,\, C\bigr) \\
  &\;\cong\; \mathcal{C}\bigl(X \otimes A,\, [B, C]\bigr) \\
  &\;\cong\; \mathcal{C}\bigl(X,\, [A, [B, C]]\bigr),
\end{aligned}
$$

其中第一步用伴随 $(- \otimes (A \otimes B)) \dashv [A \otimes B, -]$，第二步沿结合子自然同构 $\alpha_{X,A,B} : (X \otimes A) \otimes B \xrightarrow{\cong} X \otimes (A \otimes B)$ 前复合，第三、四步依次用伴随 $(- \otimes B) \dashv [B, -]$ 与 $(- \otimes A) \dashv [A, -]$。由米田引理，这诱导唯一且关于 $A, B, C$ 自然的同构

$$
[A \otimes B, C] \;\xrightarrow{\;\cong\;}\; [A, [B, C]].
$$

（其显式正向与逆向态射分别为

$$
\begin{gathered}
\operatorname{curry}\bigl(\operatorname{curry}(\operatorname{ev}_{A \otimes B, C} \circ \alpha_{[A \otimes B, C], A, B})\bigr), \\
  \operatorname{curry}\bigl(\operatorname{ev}_{B,C} \circ (\operatorname{ev}_{A, [B,C]} \otimes \mathrm{id}_B) \circ \alpha_{[A,[B,C]], A, B}^{-1}\bigr),
\end{gathered}
$$

可由米田追踪恒等态射直接读出。）

**12.3.** 记 $u_0 \coloneqq \mathrm{unit}(*) \in F(1)$，并回忆定理 12.7 的定义：

$$
\mathrm{pure}_A(a) = F(\mathrm{const}_a)(u_0), \qquad
  ff \circledast fa = F(\operatorname{ev})\bigl(\mathrm{mult}(ff, fa)\bigr),
$$

其中 $\mathrm{const}_a : 1 \to A,\; * \mapsto a$，$\operatorname{ev} : B^A \times A \to B,\; (f, a) \mapsto f(a)$。Lax 幺半函子 $(F, \mathrm{unit}, \mathrm{mult})$ 满足 $\mathrm{mult}$ 的自然性、左右单位方块 $F(\lambda_X)(\mathrm{mult}(u_0, x)) = x$ 与 $F(\rho_X)(\mathrm{mult}(x, u_0)) = x$，以及结合相干六边形

$$
F(\alpha_{X,Y,Z})\Bigl(\mathrm{mult}\bigl(\mathrm{mult}(x, y),\, z\bigr)\Bigr)
  = \mathrm{mult}\bigl(x,\, \mathrm{mult}(y, z)\bigr).
$$

**(1)验证互换律与复合律：**

先建立一条辅助引理：对任意函数 $g : X \to Y$ 与 $x \in F(X)$，均有 $\mathrm{pure}(g) \circledast x = F(g)(x)$。事实上，由 $\mathrm{mult}$ 自然性与 $\operatorname{ev} \circ (\mathrm{const}_g \times \mathrm{id}_X) = g \circ \lambda_X$（因 $(*, x') \mapsto g(x')$），结合左单位方块得

$$
\begin{aligned}
\mathrm{pure}(g) \circledast x
  &= F(\operatorname{ev})\Bigl(\mathrm{mult}\bigl(F(\mathrm{const}_g)(u_0),\, x\bigr)\Bigr) \\
  &= F\bigl(\operatorname{ev} \circ (\mathrm{const}_g \times \mathrm{id}_X)\bigr)\bigl(\mathrm{mult}(u_0, x)\bigr) \\
  &= F(g)\Bigl(F(\lambda_X)\bigl(\mathrm{mult}(u_0, x)\bigr)\Bigr)
   = F(g)(x).
\end{aligned}
$$

- **验证互换律 $u \circledast \mathrm{pure}(a) = \mathrm{pure}(\lambda f.\, f(a)) \circledast u$**：
  设 $u \in F(B^A)$、$a \in A$，记求值映射 $\mathrm{app}_a : B^A \to B,\; f \mapsto f(a)$。由 $\mathrm{mult}$ 的自然性：
  
$$
\begin{aligned}
u \circledast \mathrm{pure}(a)
    &= F(\operatorname{ev})\Bigl(\mathrm{mult}_{B^A, A}\bigl(u,\, F(\mathrm{const}_a)(u_0)\bigr)\Bigr) \\
    &= F\bigl(\operatorname{ev} \circ (\mathrm{id}_{B^A} \times \mathrm{const}_a)\bigr)\bigl(\mathrm{mult}_{B^A, 1}(u, u_0)\bigr).
\end{aligned}
$$

  核对括号内的函数：对任意 $(f, *) \in B^A \times 1$，
  
$$
\bigl(\operatorname{ev} \circ (\mathrm{id}_{B^A} \times \mathrm{const}_a)\bigr)(f, *)
    = f(a) = (\mathrm{app}_a \circ \rho_{B^A})(f, *),
$$

  故 $\operatorname{ev} \circ (\mathrm{id}_{B^A} \times \mathrm{const}_a) = \mathrm{app}_a \circ \rho_{B^A}$。由 $F$ 的函子性、右单位方块以及上面的辅助引理立得
  
$$
\begin{aligned}
u \circledast \mathrm{pure}(a)
    &= F(\mathrm{app}_a)\Bigl(F(\rho_{B^A})\bigl(\mathrm{mult}_{B^A, 1}(u, u_0)\bigr)\Bigr) \\
    &= F(\mathrm{app}_a)(u)
     = \mathrm{pure}(\lambda f.\, f(a)) \circledast u.
\end{aligned}
$$
- **验证复合律 $\mathrm{pure}(\circ) \circledast u \circledast v \circledast w = u \circledast (v \circledast w)$**：
  设 $u \in F(C^B)$、$v \in F(B^A)$、$w \in F(A)$，柯里化复合映射为 $\circ : C^B \to (C^A)^{B^A},\; h \mapsto (\lambda g.\, h \circ g)$，且 $\circledast$ 左结合。

  *展开左端*：先由辅助引理得 $\mathrm{pure}(\circ) \circledast u = F(\circ)(u)$。再由 $\mathrm{mult}$ 自然性：
  
$$
(\mathrm{pure}(\circ) \circledast u) \circledast v
    = F\bigl(\operatorname{ev}_1 \circ (\circ \times \mathrm{id}_{B^A})\bigr)\bigl(\mathrm{mult}(u, v)\bigr)
    = F(c)\bigl(\mathrm{mult}(u, v)\bigr),
$$

  其中 $c : C^B \times B^A \to C^A$ 为 $c(h, g) = h \circ g$。再次应用 $\circledast w$ 与 $\mathrm{mult}$ 自然性：
  
$$
\begin{aligned}
&\;\bigl((\mathrm{pure}(\circ) \circledast u) \circledast v\bigr) \circledast w \\
    &= F(\operatorname{ev}_2)\Bigl(\mathrm{mult}\bigl(F(c)(\mathrm{mult}(u, v)),\, w\bigr)\Bigr) \\
    &= F\bigl(\operatorname{ev}_2 \circ (c \times \mathrm{id}_A)\bigr)\Bigl(\mathrm{mult}\bigl(\mathrm{mult}(u, v),\, w\bigr)\Bigr).
\end{aligned}
$$

  记 $L \coloneqq \operatorname{ev}_2 \circ (c \times \mathrm{id}_A) : (C^B \times B^A) \times A \to C$，其作用为 $L((h, g), a) = (h \circ g)(a) = h(g(a))$。

  *展开右端*：因 $v \circledast w = F(\operatorname{ev}_3)(\mathrm{mult}(v, w))$，由 $\mathrm{mult}$ 自然性得
  
$$
\begin{aligned}
u \circledast (v \circledast w)
    &= F(\operatorname{ev}_4)\Bigl(\mathrm{mult}\bigl(u,\, F(\operatorname{ev}_3)(\mathrm{mult}(v, w))\bigr)\Bigr) \\
    &= F\bigl(\operatorname{ev}_4 \circ (\mathrm{id}_{C^B} \times \operatorname{ev}_3)\bigr)\Bigl(\mathrm{mult}\bigl(u,\, \mathrm{mult}(v, w)\bigr)\Bigr).
\end{aligned}
$$

  记 $R \coloneqq \operatorname{ev}_4 \circ (\mathrm{id}_{C^B} \times \operatorname{ev}_3) : C^B \times (B^A \times A) \to C$，其作用为 $R(h, (g, a)) = h(g(a))$。

  *对齐两端*：对任意 $((h, g), a)$ 有 $(R \circ \alpha_{C^B, B^A, A})((h, g), a) = h(g(a)) = L((h, g), a)$，故 $L = R \circ \alpha_{C^B, B^A, A}$。最后借助 Lax 幺半函子的结合相干六边形（定义 12.5）：
  
$$
\begin{aligned}
\mathrm{pure}(\circ) \circledast u \circledast v \circledast w
    &= F(R) \circ F(\alpha)\Bigl(\mathrm{mult}\bigl(\mathrm{mult}(u, v),\, w\bigr)\Bigr) \\
    &= F(R)\Bigl(\mathrm{mult}\bigl(u,\, \mathrm{mult}(v, w)\bigr)\Bigr) \\
    &= u \circledast (v \circledast w).
\end{aligned}
$$

**(2)证明 $|W| \ge 2$ 时常值函子 $T = \mathrm{Const}_W$ 不可能成为单子：**
回忆常值函子 $T : \mathbf{Set} \to \mathbf{Set}$ 定义为 $T(A) = W$，且对任意态射 $f : A \to B$ 均有 $T(f) = \mathrm{id}_W : W \to W$。

首先考察任意自然变换 $\eta : \mathrm{id}_\mathbf{Set} \Rightarrow T$（特别地，由 $W$ 的单位元 $e$ 诱导的 $\mathrm{pure}_A(a) = e$）。任取集合 $B$ 及 $b \in B$，对常值映射 $\mathrm{const}_b : 1 \to B$（$* \mapsto b$）应用 $\eta$ 的自然性：

$$
\eta_B(b) = \eta_B\bigl(\mathrm{const}_b(*)\bigr)
  = T(\mathrm{const}_b)\bigl(\eta_1(*)\bigr)
  = \mathrm{id}_W\bigl(\eta_1(*)\bigr) = w_0,
$$

其中 $w_0 \coloneqq \eta_1(*) \in W$ 与 $B, b$ 无关。因此任何合法的单子单位 $\eta_B : B \to W$ 必为常值映射 $b \mapsto w_0$。

现在考察定义 7.1 中的两条单子单位律（此处 $\mu_A = \mathrm{join}_A : T(T(A)) = W \to W = T(A)$）：

1. **单子左单位律 $\mathrm{join}_A \circ \eta_{TA} = \mathrm{id}_{TA}$**（对应 Kleisli 复合的右单位律 $k \circ_{\mathrm{kl}} \eta_X = k$，即 Haskell 中的 `return a >>= f = f a`）：因 $\eta_{TA} = \eta_W : W \to W$ 恒取常值 $w_0$，对任意 $w \in W$ 均有
  
$$
(\mathrm{join}_A \circ \eta_W)(w) = \mathrm{join}_A(w_0).
$$

  由此复合映射 $\mathrm{join}_A \circ \eta_W$ 的像集仅为单元素集合 $\{\mathrm{join}_A(w_0)\}$。但 $|W| \ge 2$，任取两个互异元素 $w_1 \neq w_2 \in W$，不可能同时成立 $\mathrm{join}_A(w_0) = w_1$ 与 $\mathrm{join}_A(w_0) = w_2$，故 $\mathrm{join}_A \circ \eta_W \neq \mathrm{id}_W$，无论怎样定义 $\mathrm{join}_A$ 皆产生矛盾。
2. **单子右单位律 $\mathrm{join}_A \circ T(\eta_A) = \mathrm{id}_{TA}$**（对应 Kleisli 复合的左单位律 $\eta_Y \circ_{\mathrm{kl}} k = k$，即 Haskell 中的 `m >>= return = m`）：由于 $T(\eta_A) = \mathrm{id}_W$，该式唯一迫使 $\mathrm{join}_A = \mathrm{id}_W$，但代入上式立得 $\mathrm{id}_W \circ \eta_W(w) = w_0 \neq w$（对 $w \neq w_0$），同样矛盾。

综上，当 $|W| \ge 2$ 时，虽然 $\mathrm{Const}_W$ 借由 $\mathrm{unit}(*) = e$ 与 $\mathrm{mult}(w_1, w_2) = w_1 w_2$ 构成完全合法的 Lax 幺半 / `Applicative` 函子，却不可能配备满足单子单位律的 $\mathrm{join}$ 成为单子（唯有平凡单元素幺半群 $|W| = 1$ 除外）。

**12.4.** **(1)严格辫幺半范畴中的 Yang–Baxter 方程：**
在严格辫幺半范畴中结合子 $\alpha$ 皆为恒等态射，定义 12.13 中的两条六边形公理分别化简为：

$$
\begin{aligned}
\text{(H1)}\quad \sigma_{A, B \otimes C} &= (\mathrm{id}_B \otimes \sigma_{A,C}) \circ (\sigma_{A,B} \otimes \mathrm{id}_C), \\
  \text{(H2)}\quad \sigma_{A \otimes B, C} &= (\sigma_{A,C} \otimes \mathrm{id}_B) \circ (\mathrm{id}_A \otimes \sigma_{B,C}).
\end{aligned}
$$

另一方面，编织 $\sigma$ 作为双函子的自然同构，对任意态射 $f : X \to X'$ 与 $g : Y \to Y'$ 满足自然性

$$
(g \otimes f) \circ \sigma_{X,Y} = \sigma_{X',Y'} \circ (f \otimes g).
$$

现从 Yang–Baxter 方程左端出发，依次应用 (H1)、$\sigma$ 关于 $(\mathrm{id}_A, \sigma_{B,C})$ 的自然性以及再次应用 (H1)（将 $B, C$ 互换）：

$$
\begin{aligned}
&\;(\sigma_{B,C} \otimes \mathrm{id}_A) \circ (\mathrm{id}_B \otimes \sigma_{A,C}) \circ (\sigma_{A,B} \otimes \mathrm{id}_C) \\
  &= (\sigma_{B,C} \otimes \mathrm{id}_A) \circ \sigma_{A, B \otimes C}
    && \text{（由 (H1)）} \\
  &= \sigma_{A, C \otimes B} \circ (\mathrm{id}_A \otimes \sigma_{B,C})
    && \text{（}\sigma\text{ 自然性）} \\
  &= (\mathrm{id}_C \otimes \sigma_{A,B}) \circ (\sigma_{A,C} \otimes \mathrm{id}_B) \circ (\mathrm{id}_A \otimes \sigma_{B,C}).
\end{aligned}
$$

最后一步再次由 (H1)（将 $B, C$ 互换）得到。以上三步可直观浓缩为如下交换图（上、下三角形皆由 (H1) 交换，中间方块由 $\sigma$ 自然性交换）：

```mermaid
flowchart LR
    n0_1["B ⊗ A ⊗ C"]
    n1_0["A ⊗ B ⊗ C"]
    n1_2["B ⊗ C ⊗ A"]
    n2_0["A ⊗ C ⊗ B"]
    n2_2["C ⊗ B ⊗ A"]
    n3_1["C ⊗ A ⊗ B"]
    n0_1 -->|"id_B ⊗ σ_A,C"| n1_2
    n1_0 -->|"σ_A,B ⊗ id_C"| n0_1
    n1_0 -->|"σ_A, B⊗ C"| n1_2
    n1_0 -->|"id_A ⊗ σ_B,C"| n2_0
    n1_2 -->|"σ_B,C ⊗ id_A"| n2_2
    n2_0 -->|"σ_A, C⊗ B"| n2_2
    n2_0 -->|"σ_A,C ⊗ id_B"| n3_1
    n3_1 -->|"id_C ⊗ σ_A,B"| n2_2
```

（完全对偶地，也可从右端出发，先后应用 (H2)、$\sigma$ 关于 $(\sigma_{A,B}, \mathrm{id}_C)$ 的自然性与再次应用 (H2) 直接推回左端。）这就证明了 Yang–Baxter 方程。

**(2)借助 Fox 定理证明 $(\mathbf{Vect}_k, \otimes_k, k)$ 的非克隆刚性：**
反证法。假设 $(\mathbf{Vect}_k, \otimes_k, k)$ 中的每个向量空间 $V$ 都配备了满足全部自然性与幺半相容条件的余交换余幺半群结构 $(\Delta_V : V \to V \otimes_k V,\; !_V : V \to k)$。则由 Fox 定理（命题 12.10），必同时得出两项刚性结论：

1. 幺半单位对象 $k$ 必须是 $\mathbf{Vect}_k$ 的终对象；
2. 张量积 $V \otimes_k W$ 必须是 $\mathbf{Vect}_k$ 中的范畴积 $V \times W$。

然而这两项结论在任意域 $k$ 上均强烈矛盾：

- **与终对象矛盾**：$\mathbf{Vect}_k$ 中的终对象在同构意义下唯一为零空间 $0$；而一维空间 $k$ 满足 $\operatorname{Hom}_{\mathbf{Vect}_k}(k, k) \cong k$，因为域中 $1 \neq 0$，恒等映射 $\mathrm{id}_k$ 与零映射 $0$ 是两条不同态射，故 $k$ 绝非终对象。（直截了当地，若 $!$ 自然且 $!_k = \mathrm{id}_k$，对零态射 $0 : k \to k$ 用自然性立得 $\mathrm{id}_k = !_k = !_k \circ 0 = 0$，导出 $1 = 0$ 的荒谬结论。）
- **与范畴积矛盾**：$\mathbf{Vect}_k$ 中的范畴积是直和 $V \oplus W$，满足维数相加 $\dim_k(V \oplus W) = \dim_k V + \dim_k W$，而张量积满足维数相乘 $\dim_k(V \otimes_k W) = (\dim_k V)(\dim_k W)$。取 $V = W = k$，有 $\dim_k(k \otimes_k k) = 1 \neq 2 = \dim_k(k \oplus k)$（或取 $V = k, W = 0$，得 $0 \neq 1$），故 $V \otimes_k W \not\cong V \oplus W$。

此外，即便仅要求自然的线性复制 $\Delta_V : V \to V \otimes_k V$，当 $|k| > 2$（如 $k = \mathbb{R}, \mathbb{C}$）时取 $\lambda \in k \setminus \{0, 1\}$ 并对标量乘法 $\lambda\,\mathrm{id}_V$ 使用自然性，将迫使 $\lambda\,\Delta_V(v) = \Delta_V(\lambda v) = (\lambda\,\mathrm{id}_V \otimes \lambda\,\mathrm{id}_V)\Delta_V(v) = \lambda^2 \Delta_V(v)$，推出 $\Delta_V \equiv 0$，无法满足余单位律。综上，$(\mathbf{Vect}_k, \otimes_k, k)$ 上绝不存在满足自然性与幺半相容的余幺半群结构——这正是线性逻辑“无免费复制/丢弃”与量子不可克隆定理的范畴根源。

**12.5.** 依据 Mac Lane–Kelly 相干定理（定理 12.4），我们可在与 $\mathcal{C}$ 幺半等价的严格对称幺半范畴中计算（省去结合子 $\alpha$ 与单位子 $\lambda, \rho$，并在严格情形下有 $\gamma_{X, I} = \mathrm{id}_X$）。

**预备：对偶的唯一性与迹的良定义性。**
设 $(X^*, \eta_X, \varepsilon_X)$ 与 $(X^\vee, \eta'_X, \varepsilon'_X)$ 是同一对象 $X$ 的两个对偶。定义

$$
\varphi \coloneqq (\varepsilon'_X \otimes \mathrm{id}_{X^*}) \circ (\mathrm{id}_{X^\vee} \otimes \eta_X) : X^\vee \to X^*,
$$

$$
\psi \coloneqq (\varepsilon_X \otimes \mathrm{id}_{X^\vee}) \circ (\mathrm{id}_{X^*} \otimes \eta'_X) : X^* \to X^\vee.
$$

利用张量互换律与两个对偶的蛇形等式计算 $\varphi \circ \psi$：

$$
\begin{aligned}
\varphi \circ \psi
  &= (\varepsilon'_X \otimes \mathrm{id}_{X^*}) \circ (\varepsilon_X \otimes \mathrm{id}_{X^\vee \otimes X \otimes X^*}) \\
  &\quad \circ (\mathrm{id}_{X^* \otimes X \otimes X^\vee} \otimes \eta_X) \circ (\mathrm{id}_{X^*} \otimes \eta'_X) \\
  &= (\varepsilon_X \otimes \mathrm{id}_{X^*}) \circ (\mathrm{id}_{X^* \otimes X} \otimes \varepsilon'_X \otimes \mathrm{id}_{X^*}) \\
  &\quad \circ (\mathrm{id}_{X^*} \otimes \eta'_X \otimes \mathrm{id}_{X \otimes X^*}) \circ (\mathrm{id}_{X^*} \otimes \eta_X) \\
  &= (\varepsilon_X \otimes \mathrm{id}_{X^*}) \circ (\mathrm{id}_{X^*} \otimes \mathrm{id}_X \otimes \mathrm{id}_{X^*}) \circ (\mathrm{id}_{X^*} \otimes \eta_X) \\
  &= \mathrm{id}_{X^*},
\end{aligned}
$$

对称得 $\psi \circ \varphi = \mathrm{id}_{X^\vee}$，故 $X^\vee \xrightarrow[\cong]{\;\varphi\;} X^*$。类似地用蛇形等式立得杯帽相容：$(\mathrm{id}_X \otimes \varphi) \circ \eta'_X = \eta_X$ 与 $\varepsilon_X \circ (\varphi \otimes \mathrm{id}_X) = \varepsilon'_X$。由此对任意 $h : X \to X$：

$$
\begin{aligned}
&\;\varepsilon'_X \circ \gamma_{X, X^\vee} \circ (h \otimes \mathrm{id}_{X^\vee}) \circ \eta'_X \\
  &= \varepsilon_X \circ (\varphi \otimes \mathrm{id}_X) \circ \gamma_{X, X^\vee} \circ (h \otimes \mathrm{id}_{X^\vee}) \circ \eta'_X \\
  &= \varepsilon_X \circ \gamma_{X, X^*} \circ (h \otimes \mathrm{id}_{X^*}) \circ (\mathrm{id}_X \otimes \varphi) \circ \eta'_X \\
  &= \varepsilon_X \circ \gamma_{X, X^*} \circ (h \otimes \mathrm{id}_{X^*}) \circ \eta_X.
\end{aligned}
$$

这表明**对偶在典范同构意义下唯一，且范畴迹 $\operatorname{Tr}(h)$ 与对偶的选取无关**。

**第一步：证明 $(A \otimes B)^* \cong B^* \otimes A^*$。**
为 $A \otimes B$ 选取候选对偶 $B^* \otimes A^*$，显式构造杯 $\eta_{A \otimes B} : I \to A \otimes B \otimes B^* \otimes A^*$ 与帽 $\varepsilon_{A \otimes B} : B^* \otimes A^* \otimes A \otimes B \to I$ 为嵌套组合：

$$
\begin{aligned}
\eta_{A \otimes B} &\coloneqq (\mathrm{id}_A \otimes \eta_B \otimes \mathrm{id}_{A^*}) \circ \eta_A, \\
  \varepsilon_{A \otimes B} &\coloneqq \varepsilon_B \circ (\mathrm{id}_{B^*} \otimes \varepsilon_A \otimes \mathrm{id}_B).
\end{aligned}
$$

验证定义 12.14 的两条蛇形等式：

1. *关于 $A \otimes B$ 的蛇形等式*：注意到 $\eta_B$ 与 $\varepsilon_A$ 作用于不相交导线，由互换律交换次序后依次消去 $A$ 与 $B$ 的蛇形等式：
  
$$
\begin{aligned}
&\;(\mathrm{id}_{A \otimes B} \otimes \varepsilon_{A \otimes B}) \circ (\eta_{A \otimes B} \otimes \mathrm{id}_{A \otimes B}) \\
    &= (\mathrm{id}_A \otimes \mathrm{id}_B \otimes \varepsilon_B)
       \circ (\mathrm{id}_A \otimes \mathrm{id}_{B \otimes B^*} \otimes \varepsilon_A \otimes \mathrm{id}_B) \\
    &\quad \circ (\mathrm{id}_A \otimes \eta_B \otimes \mathrm{id}_{A^* \otimes A \otimes B})
       \circ (\eta_A \otimes \mathrm{id}_A \otimes \mathrm{id}_B) \\
    &= (\mathrm{id}_A \otimes \mathrm{id}_B \otimes \varepsilon_B) \circ (\mathrm{id}_A \otimes \eta_B \otimes \mathrm{id}_B) \\
    &\quad \circ (\mathrm{id}_A \otimes \varepsilon_A \otimes \mathrm{id}_B) \circ (\eta_A \otimes \mathrm{id}_A \otimes \mathrm{id}_B) \\
    &= \bigl(\mathrm{id}_A \otimes \mathrm{id}_B\bigr) \circ \bigl(\mathrm{id}_A \otimes \mathrm{id}_B\bigr) = \mathrm{id}_{A \otimes B}.
\end{aligned}
$$
2. *关于 $B^* \otimes A^*$ 的蛇形等式*：同理互换不相交的 $\varepsilon_A$ 与 $\eta_B$：
  
$$
\begin{aligned}
&\;(\varepsilon_{A \otimes B} \otimes \mathrm{id}_{B^* \otimes A^*}) \circ (\mathrm{id}_{B^* \otimes A^*} \otimes \eta_{A \otimes B}) \\
    &= (\varepsilon_B \otimes \mathrm{id}_{B^* \otimes A^*})
       \circ (\mathrm{id}_{B^*} \otimes \varepsilon_A \otimes \mathrm{id}_{B \otimes B^* \otimes A^*}) \\
    &\quad \circ (\mathrm{id}_{B^* \otimes A^* \otimes A} \otimes \eta_B \otimes \mathrm{id}_{A^*})
       \circ (\mathrm{id}_{B^* \otimes A^*} \otimes \eta_A) \\
    &= (\varepsilon_B \otimes \mathrm{id}_{B^* \otimes A^*}) \circ (\mathrm{id}_{B^*} \otimes \eta_B \otimes \mathrm{id}_{A^*}) \\
    &\quad \circ (\mathrm{id}_{B^*} \otimes \varepsilon_A \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_{B^* \otimes A^*} \otimes \eta_A) \\
    &= (\mathrm{id}_{B^*} \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_{B^*} \otimes \mathrm{id}_{A^*}) = \mathrm{id}_{B^* \otimes A^*}.
\end{aligned}
$$

故 $(B^* \otimes A^*, \eta_{A \otimes B}, \varepsilon_{A \otimes B})$ 确为 $A \otimes B$ 的对偶；由对偶唯一性立得 $(A \otimes B)^* \cong B^* \otimes A^*$。

**(1)证明迹乘法性 $\operatorname{Tr}(f \otimes g) = \operatorname{Tr}(f) \circ \operatorname{Tr}(g)$ 与维数乘法性：**
由六边形公理（结合 $\gamma_{B,A} \circ \gamma_{A,B} = \mathrm{id}$），对称同构 $\gamma_{A \otimes B, B^* \otimes A^*}$ 可显式分解为：

$$
\begin{aligned}
\gamma_{A \otimes B, B^* \otimes A^*}
  &= (\mathrm{id}_{B^*} \otimes \gamma_{A, A^*} \otimes \mathrm{id}_B)
     \circ (\gamma_{A, B^*} \otimes \gamma_{B, A^*}) \\
  &\quad \circ (\mathrm{id}_A \otimes \gamma_{B, B^*} \otimes \mathrm{id}_{A^*}) \\
  &= (\mathrm{id}_{B^*} \otimes \gamma_{A, A^*} \otimes \mathrm{id}_B)
     \circ (\mathrm{id}_{B^*} \otimes \gamma_{B, A \otimes A^*}) \\
  &\quad \circ (\gamma_{A, B^* \otimes B} \otimes \mathrm{id}_{A^*})
     \circ (\mathrm{id}_A \otimes \gamma_{B, B^*} \otimes \mathrm{id}_{A^*}),
\end{aligned}
$$

其中第二等号只需将中间两项按六边形展开并消去 $\gamma_{B,A} \circ \gamma_{A,B} = \mathrm{id}$ 即得。记

$$
\alpha_A \coloneqq \varepsilon_A \circ \gamma_{A, A^*}, \qquad
  \beta_A \coloneqq (f \otimes \mathrm{id}_{A^*}) \circ \eta_A,
$$

$$
\beta_B \coloneqq \gamma_{B, B^*} \circ (g \otimes \mathrm{id}_{B^*}) \circ \eta_B,
$$

于是 $\operatorname{Tr}(f) = \alpha_A \circ \beta_A$、$\operatorname{Tr}(g) = \varepsilon_B \circ \beta_B$。由迹与对偶选取无关，使用 $(B^* \otimes A^*, \eta_{A \otimes B}, \varepsilon_{A \otimes B})$ 计算 $\operatorname{Tr}(f \otimes g)$：

$$
\begin{aligned}
\operatorname{Tr}(f \otimes g)
  &= \varepsilon_B \circ (\mathrm{id}_{B^*} \otimes \alpha_A \otimes \mathrm{id}_B)
     \circ (\mathrm{id}_{B^*} \otimes \gamma_{B, A \otimes A^*}) \\
  &\quad \circ (\gamma_{A, B^* \otimes B} \otimes \mathrm{id}_{A^*})
     \circ (\mathrm{id}_A \otimes \beta_B \otimes \mathrm{id}_{A^*}) \circ \beta_A.
\end{aligned}
$$

连续两次利用 $\gamma$ 的自然性（配合 $\gamma_{A, I} = \mathrm{id}_A$ 与 $\gamma_{B, I} = \mathrm{id}_B$）：

$$
\begin{aligned}
(\gamma_{A, B^* \otimes B} \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_A \otimes \beta_B \otimes \mathrm{id}_{A^*})
  &= \beta_B \otimes \mathrm{id}_{A \otimes A^*}, \\
  (\mathrm{id}_{B^*} \otimes \alpha_A \otimes \mathrm{id}_B) \circ (\mathrm{id}_{B^*} \otimes \gamma_{B, A \otimes A^*})
  &= \mathrm{id}_{B^* \otimes B} \otimes \alpha_A.
\end{aligned}
$$

代回上式立得

$$
\begin{aligned}
\operatorname{Tr}(f \otimes g)
  &= \varepsilon_B \circ (\mathrm{id}_{B^* \otimes B} \otimes \alpha_A)
     \circ (\beta_B \otimes \mathrm{id}_{A \otimes A^*}) \circ \beta_A \\
  &= (\varepsilon_B \circ \beta_B) \otimes (\alpha_A \circ \beta_A)
   = \operatorname{Tr}(g) \otimes \operatorname{Tr}(f).
\end{aligned}
$$

对任意标量 $s, t \in \mathcal{C}(I, I)$，由双函子互换律（Eckmann–Hilton 论证）：

$$
\begin{aligned}
s \otimes t
  &= (s \otimes \mathrm{id}_I) \circ (\mathrm{id}_I \otimes t) = s \circ t \\
  &= (\mathrm{id}_I \otimes t) \circ (s \otimes \mathrm{id}_I) = t \circ s.
\end{aligned}
$$

因此 $\operatorname{Tr}(f \otimes g) = \operatorname{Tr}(g) \otimes \operatorname{Tr}(f) = \operatorname{Tr}(f) \circ \operatorname{Tr}(g)$。特别地，令 $f = \mathrm{id}_A,\; g = \mathrm{id}_B$，立得

$$
\dim(A \otimes B) = \operatorname{Tr}(\mathrm{id}_A \otimes \mathrm{id}_B) = \dim(A) \cdot \dim(B).
$$

**(2)证明对偶不变性 $\operatorname{Tr}(f^*) = \operatorname{Tr}(f)$ 与共轭不变性 $\operatorname{Tr}(h \circ f \circ h^{-1}) = \operatorname{Tr}(f)$：**
首先为 $A^*$ 构造对偶对象 $A$（即证明 $(A^*)^* \cong A$），定义其杯与帽为

$$
\begin{aligned}
\eta_{A^*} &\coloneqq \gamma_{A, A^*} \circ \eta_A : I \to A^* \otimes A, \\
  \varepsilon_{A^*} &\coloneqq \varepsilon_A \circ \gamma_{A, A^*} : A \otimes A^* \to I.
\end{aligned}
$$

验证两条蛇形等式：借助习题 12.4(1) 的 Yang–Baxter 方程与 $\gamma^2 = \mathrm{id}$，易由六边形公理直接核对恒等式

$$
\begin{aligned}
(\mathrm{id}_{A^*} \otimes \gamma_{A, A^*}) \circ (\gamma_{A, A^*} \otimes \mathrm{id}_{A^*})
  &= \gamma_{A^* \otimes A, A^*} \circ \gamma_{A \otimes A^*, A^*}, \\
  (\gamma_{A, A^*} \otimes \mathrm{id}_A) \circ (\mathrm{id}_A \otimes \gamma_{A, A^*})
  &= \gamma_{A, A^* \otimes A} \circ \gamma_{A, A \otimes A^*}.
\end{aligned}
$$

利用 $\gamma$ 对 $\eta_A, \varepsilon_A$ 的自然性立得第一条蛇形等式：

$$
\begin{aligned}
&\;(\mathrm{id}_{A^*} \otimes \varepsilon_{A^*}) \circ (\eta_{A^*} \otimes \mathrm{id}_{A^*}) \\
  &= (\mathrm{id}_{A^*} \otimes \varepsilon_A) \circ \gamma_{A^* \otimes A, A^*}
     \circ \gamma_{A \otimes A^*, A^*} \circ (\eta_A \otimes \mathrm{id}_{A^*}) \\
  &= (\varepsilon_A \otimes \mathrm{id}_{A^*}) \circ (\mathrm{id}_{A^*} \otimes \eta_A) = \mathrm{id}_{A^*};
\end{aligned}
$$

同理第二条蛇形等式 $(\varepsilon_{A^*} \otimes \mathrm{id}_A) \circ (\mathrm{id}_A \otimes \eta_{A^*}) = (\mathrm{id}_A \otimes \varepsilon_A) \circ (\eta_A \otimes \mathrm{id}_A) = \mathrm{id}_A$。

据此（再次用迹与对偶选取无关）计算 $\operatorname{Tr}(f^*)$，并调用命题 12.15 证明中的帽滑动引理 $\varepsilon_A \circ (f^* \otimes \mathrm{id}_A) = \varepsilon_A \circ (\mathrm{id}_{A^*} \otimes f)$：

$$
\begin{aligned}
\operatorname{Tr}(f^*)
  &= \varepsilon_{A^*} \circ \gamma_{A^*, A} \circ (f^* \otimes \mathrm{id}_A) \circ \eta_{A^*} \\
  &= \varepsilon_A \circ \gamma_{A, A^*} \circ \gamma_{A^*, A}
     \circ (f^* \otimes \mathrm{id}_A) \circ \gamma_{A, A^*} \circ \eta_A \\
  &= \varepsilon_A \circ (f^* \otimes \mathrm{id}_A) \circ \gamma_{A, A^*} \circ \eta_A \\
  &= \varepsilon_A \circ (\mathrm{id}_{A^*} \otimes f) \circ \gamma_{A, A^*} \circ \eta_A \\
  &= \varepsilon_A \circ \gamma_{A, A^*} \circ (f \otimes \mathrm{id}_{A^*}) \circ \eta_A = \operatorname{Tr}(f).
\end{aligned}
$$

最后，对任意同构 $h : A \xrightarrow{\cong} B$ 与自态射 $f : A \to A$，对态射对 $h \circ f : A \to B$ 与 $h^{-1} : B \to A$ 应用迹的循环不变性（命题 12.15）立得共轭不变性：

$$
\operatorname{Tr}(h \circ f \circ h^{-1})
  = \operatorname{Tr}\bigl((h \circ f) \circ h^{-1}\bigr)
  = \operatorname{Tr}\bigl(h^{-1} \circ (h \circ f)\bigr)
  = \operatorname{Tr}(f).
$$

**12.6.** **(1)Haskell 并集错误验证器 `Validation e` 与表单校验对比：**

注意到为 `Validation e` 实现 `LaxMonoidal` 仅需 `Semigroup e`（因 `unit = Success ()` 并不需要错误幺元 `mempty`，仅在两侧均为 `Failure` 时用 `(<>)` 合并错误）。由于 `Applicative` 实例直接由 `pureFromLax`/`apFromLax` 导出，它能并行评估全部校验分支并收集所有错误；相比之下，`Either e` 的 `Applicative` 必须与其 `Monad` 的串行短路语义相容，因此遇到首个 `Left` 便提前终止。

```haskell
class Functor f => LaxMonoidal f where
  unit :: f ()
  mult :: (f a, f b) -> f (a, b)

pureFromLax :: LaxMonoidal f => a -> f a
pureFromLax a = fmap (const a) unit

apFromLax :: LaxMonoidal f => f (a -> b) -> f a -> f b
apFromLax ff fa = fmap (\(f, a) -> f a) (mult (ff, fa))

-- 并集错误验证器: 仅需 Semigroup e 即可并行合并错误
data Validation e a = Failure e | Success a
  deriving (Show, Eq)

instance Functor (Validation e) where
  fmap _ (Failure e) = Failure e
  fmap f (Success a) = Success (f a)

instance Semigroup e => LaxMonoidal (Validation e) where
  unit = Success ()
  mult (Success a,  Success b)  = Success (a, b)
  mult (Failure e1, Failure e2) = Failure (e1 <> e2)
  mult (Failure e,  _)          = Failure e
  mult (_,          Failure e)  = Failure e

-- 由 LaxMonoidal 自动导出 Applicative 实例
instance Semigroup e => Applicative (Validation e) where
  pure  = pureFromLax
  (<*>) = apFromLax

-- 表单校验演示: Validation 并行收集错误 vs Either 短路
data User = User { userName :: String, userAge :: Int }
  deriving (Show, Eq)

checkName :: String -> Validation [String] String
checkName s
  | null s    = Failure ["Empty name"]
  | otherwise = Success s

checkAge :: Int -> Validation [String] Int
checkAge n
  | n < 18    = Failure ["Age below 18"]
  | otherwise = Success n

mkUserVal :: String -> Int -> Validation [String] User
mkUserVal name age = User <$> checkName name <*> checkAge age

-- 对比 Either 单子短路校验
checkNameE :: String -> Either [String] String
checkNameE s =
  if null s then Left ["Empty name"] else Right s

checkAgeE :: Int -> Either [String] Int
checkAgeE n =
  if n < 18 then Left ["Age below 18"] else Right n

mkUserEither :: String -> Int -> Either [String] User
mkUserEither name age =
  User <$> checkNameE name <*> checkAgeE age

-- 运行结果对比:
-- mkUserVal "" 12    == Failure ["Empty name", "Age below 18"]
-- mkUserEither "" 12 == Left ["Empty name"]
-- mkUserVal "Ada" 28 == Success (User "Ada" 28)
```

值得注意的是，对一般半群 `e` 而言，不存在统一的 `Semigroup e => Monad (Validation e)` 实例使其导出的 `ap` 与上述错误累积 `Applicative` 相容：一旦 `ap` 由 `(>>=)` 导出，`Failure e1 >>= k` 在没有 `a` 可传给 `k` 时只能立即短路返回 `Failure e1`，而在诸如日志列表等满足 `e1 <> e2 /= e1` 的半群中，这与累积结果 `Failure (e1 <> e2)` 直接矛盾。

**(2)TypeScript 复数紧闭矩阵引擎、全 4 支 Pauli 隐形传态与自动断言：**

下面将第 12 章代码镜像的紧闭引擎升级为复数矩阵 `CMat`，并按例 12.17 实现完整归一化因子 $\frac{1}{2}$ 与共轭转置校正 $U_k^\dagger$（特别注意 $(XZ)^\dagger = ZX = -XZ$），同时对 $d = 2, 3$ 的蛇形等式及非方阵 $A \in \mathbb{C}^{2 \times 3},\; B \in \mathbb{C}^{3 \times 2}$ 的迹循环性 $\operatorname{Tr}(AB) = \operatorname{Tr}(BA)$ 执行自动断言：

```typescript
type C = readonly [number, number]; // 复数 [re, im]
type CMat = C[][];

const cAdd = (a: C, b: C): C => [a[0] + b[0], a[1] + b[1]];
const cMul = (a: C, b: C): C =>
  [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
const cConj = (a: C): C => [a[0], -a[1]];
const cAbs = (a: C): number => Math.hypot(a[0], a[1]);
const cScale = (s: C, M: CMat): CMat =>
  M.map(r => r.map(x => cMul(s, x)));

function cMatMul(A: CMat, B: CMat): CMat {
  const m = A.length, k = B.length, n = B[0].length;
  return Array.from({ length: m }, (_, i) =>
    Array.from({ length: n }, (_, j) => {
      let s: C = [0, 0];
      for (let t = 0; t < k; t++) {
        s = cAdd(s, cMul(A[i][t], B[t][j]));
      }
      return s;
    })
  );
}

function cKron(A: CMat, B: CMat): CMat {
  const rA = A.length, cA = A[0].length;
  const rB = B.length, cB = B[0].length;
  const out: CMat = Array.from({ length: rA * rB }, () =>
    Array<C>(cA * cB).fill([0, 0])
  );
  for (let i = 0; i < rA; i++)
    for (let j = 0; j < cA; j++)
      for (let p = 0; p < rB; p++)
        for (let q = 0; q < cB; q++)
          out[i * rB + p][j * cB + q] = cMul(A[i][j], B[p][q]);
  return out;
}

const cDag = (A: CMat): CMat =>
  Array.from({ length: A[0].length }, (_, j) =>
    Array.from({ length: A.length }, (_, i) => cConj(A[i][j]))
  );

const cEye = (d: number): CMat =>
  Array.from({ length: d }, (_, i) =>
    Array.from({ length: d }, (_, j) =>
      (i === j ? [1, 0] : [0, 0])
    )
  );

function cCup(d: number): CMat {
  const v: CMat = Array.from({ length: d * d }, () => [[0, 0]]);
  for (let i = 0; i < d; i++) v[i * d + i][0] = [1, 0];
  return v;
}
const cCap = (d: number): CMat => cDag(cCup(d));

function cSwap(d: number): CMat {
  const S: CMat = Array.from({ length: d * d }, () =>
    Array<C>(d * d).fill([0, 0])
  );
  for (let i = 0; i < d; i++)
    for (let j = 0; j < d; j++) S[j * d + i][i * d + j] = [1, 0];
  return S;
}

function cTrace(f: CMat): C {
  const d = f.length;
  const s1 = cMatMul(cKron(f, cEye(d)), cCup(d));
  return cMatMul(cCap(d), cMatMul(cSwap(d), s1))[0][0];
}

const eqCMat = (A: CMat, B: CMat, eps = 1e-12): boolean =>
  A.every((row, i) =>
    row.every((x, j) =>
      cAbs([x[0] - B[i][j][0], x[1] - B[i][j][1]]) < eps
    )
  );

// 1. 断言蛇形等式 (d = 2, 3)
for (const d of [2, 3]) {
  const sL = cMatMul(
    cKron(cEye(d), cCap(d)), cKron(cCup(d), cEye(d))
  );
  const sR = cMatMul(
    cKron(cCap(d), cEye(d)), cKron(cEye(d), cCup(d))
  );
  if (!eqCMat(sL, cEye(d)) || !eqCMat(sR, cEye(d))) {
    throw new Error("Snake equation failed");
  }
}

// 2. 断言复矩阵迹的循环性 Tr(AB) = Tr(BA) (2x3 与 3x2)
const A: CMat = [
  [[1, 2], [0, -1], [3, 1]],
  [[2, -1], [4, 0], [-1, 2]],
];
const B: CMat = [
  [[0, 1], [2, 0]],
  [[1, -1], [3, 2]],
  [[-2, 1], [0, -3]],
];
const tAB = cTrace(cMatMul(A, B));
const tBA = cTrace(cMatMul(B, A));
if (cAbs([tAB[0] - tBA[0], tAB[1] - tBA[1]]) > 1e-12) {
  throw new Error("Trace cyclicity failed");
}

// 3. 验证全部 4 组 Pauli 测量分支 (I, X, Z, XZ) 的隐形传态
const I2 = cEye(2);
const X: CMat = [[[0, 0], [1, 0]], [[1, 0], [0, 0]]];
const Z: CMat = [[[1, 0], [0, 0]], [[0, 0], [-1, 0]]];
const XZ = cMatMul(X, Z);
// 归一化复量子比特: 模方和 0.2 + 0.8 = 1
const psi: CMat = [[[0.2, 0.4]], [[-0.4, 0.8]]];
const branches: [string, CMat][] = [
  ["I", I2], ["X", X], ["Z", Z], ["XZ", XZ],
];

for (const [name, U] of branches) {
  const bellIn = cKron(psi, cCup(2));
  const measOp = cKron(cKron(U, I2), I2);
  const raw = cScale(
    [0.5, 0],
    cMatMul(cKron(cCap(2), I2), cMatMul(measOp, bellIn))
  );
  const prob = raw.reduce(
    (s, r) => s + r[0][0] * r[0][0] + r[0][1] * r[0][1], 0
  );
  // 重归一化并施加幺正校正 U 的共轭转置
  const rec = cMatMul(cDag(U), cScale([2, 0], raw));
  if (Math.abs(prob - 0.25) > 1e-12 || !eqCMat(rec, psi)) {
    throw new Error("Teleportation failed on branch " + name);
  }
}
console.log("All assertions passed! Tr(AB)=Tr(BA)=", tAB);
```

**运行结果分析**：全部断言无异常通过；对 $A \in \mathbb{C}^{2 \times 3},\; B \in \mathbb{C}^{3 \times 2}$ 算得 $\operatorname{Tr}(AB) = \operatorname{Tr}(BA) = 12 + 10i$；在 4 个 Pauli 测量分支下，每个分支的测量概率均精确为 $1/4 = 0.25$，经幺正校正 $U_k^\dagger$ 后均以机器精度（误差 $< 10^{-12}$）完整还原任意复量子比特 $|\psi\rangle = (0.2 + 0.4i)|0\rangle + (-0.4 + 0.8i)|1\rangle$。

## 第 13 章\quad丰富范畴论、加权极限与 $\mathbf{SVect}$-超范畴

**13.1.** **(1)邻接矩阵 $M_X$ 与热带收敛距离矩阵 $d_X$：**
按顶点顺序 $(A, B, C, D)$ 编号为 $(1, 2, 3, 4)$。依有向边权 $A \xrightarrow{3} B$、$B \xrightarrow{2} A$、$B \xrightarrow{5} C$、$C \xrightarrow{3} D$、$D \xrightarrow{3} B$、$A \xrightarrow{4} D$，写出邻接矩阵 $M_X$（对角元置 $0$，无直接边处为 $\infty$）：

$$
M_X = \begin{pmatrix}
    0 & 3 & \infty & 4 \\
    2 & 0 & 5 & \infty \\
    \infty & \infty & 0 & 3 \\
    \infty & 3 & \infty & 0
  \end{pmatrix}.
$$

在热带半环 $\mathbf{Cost} = ([0, \infty], \ge, +, 0)$ 上按公式 $(U \star V)_{ij} = \min_k (U_{ik} + V_{kj})$（例 13.7）迭代求最短路：

- **计算 $M_X^{\star 2} = M_X \star M_X$（至多 2 条边）**：
  
- 第 1 行（自 $A$ 出发）：$(A, C) = 3 + 5 = 8$（$A \to B \to C$），得 $[0, 3, 8, 4]$；
- 第 2 行（自 $B$ 出发）：$(B, D) = \min(2 + 4,\; 5 + 3) = 6$（$B \to A \to D$），得 $[2, 0, 5, 6]$；
- 第 3 行（自 $C$ 出发）：$(C, B) = 3 + 3 = 6$（$C \to D \to B$），得 $[\infty, 6, 0, 3]$；
- 第 4 行（自 $D$ 出发）：$(D, A) = 3 + 2 = 5$（$D \to B \to A$），$(D, C) = 3 + 5 = 8$（$D \to B \to C$），得 $[5, 3, 8, 0]$。
- **计算 $M_X^{\star 3} = M_X^{\star 2} \star M_X$（4 顶点图的简单路至多 3 条边，故必收敛）**：唯一更新的元为
  
$$
(M_X^{\star 3})_{CA} = \min(\infty + 0,\; 6 + 2,\; 0 + \infty,\; 3 + \infty) = 8
$$

  （最短路 $C \xrightarrow{3} D \xrightarrow{3} B \xrightarrow{2} A$）。核验 $M_X^{\star 3} \star M_X = M_X^{\star 3}$ 已达不动点，故
  
$$
\begin{aligned}
M_X^{\star 2} &= \begin{pmatrix}
      0 & 3 & 8 & 4 \\
      2 & 0 & 5 & 6 \\
      \infty & 6 & 0 & 3 \\
      5 & 3 & 8 & 0
    \end{pmatrix}, \\
    d_X = M_X^{\star 3} &= \begin{pmatrix}
      0 & 3 & 8 & 4 \\
      2 & 0 & 5 & 6 \\
      8 & 6 & 0 & 3 \\
      5 & 3 & 8 & 0
    \end{pmatrix}.
\end{aligned}
$$

**(2)检验 $f : (X, d_X) \to \mathbf{Cost}$ 是否为 $\mathbf{Cost}$-函子：**
由定理 13.6(3)，$\mathbf{Cost}$ 的自丰富距离为截断减法 $[a, b] = \max(b - a, 0)$。映射 $f(A)=0,\; f(B)=2,\; f(C)=5,\; f(D)=4$ 为 $\mathbf{Cost}$-函子，当且仅当对所有 $u, v \in \{A, B, C, D\}$ 均有 $d_X(u, v) \ge \max(f(v) - f(u), 0)$。

当 $f(v) \le f(u)$ 时，右端为 $0 \le d_X(u, v)$ 自动成立。只需逐一检验满足 $f(v) > f(u)$ 的全部 6 对顶点（按 $f(A) < f(B) < f(D) < f(C)$）：

| 顶点对 $(u, v)$ | $\max(f(v)-f(u), 0)$ | $d_X(u, v)$ | 比较结果 |
| --- | --- | --- | --- |
| $(A, B)$ | $2 - 0 = 2$ | $3$ | $2 \le 3$ |
| $(A, D)$ | $4 - 0 = 4$ | $4$ | $4 \le 4$ |
| $(A, C)$ | $5 - 0 = 5$ | $8$ | $5 \le 8$ |
| $(B, D)$ | $4 - 2 = 2$ | $6$ | $2 \le 6$ |
| $(B, C)$ | $5 - 2 = 3$ | $5$ | $3 \le 5$ |
| $(D, C)$ | $5 - 4 = 1$ | $8$ | $1 \le 8$ |

写成矩阵逐项对照亦一目了然：

$$
$\bigl([f(u), f(v)]\bigr) = \begin{pmatrix}
    0 & 2 & 5 & 4 \\
    0 & 0 & 3 & 2 \\
    0 & 0 & 0 & 0 \\
    0 & 0 & 1 & 0
  \end{pmatrix}
  \;\le_{\text{逐项}}\;
  \begin{pmatrix}
    0 & 3 & 8 & 4 \\
    2 & 0 & 5 & 6 \\
    8 & 6 & 0 & 3 \\
    5 & 3 & 8 & 0
  \end{pmatrix} = d_X.$
$$

（等价地，由于 $d_X$ 由有向边最短路生成且 $\mathbf{Cost}$ 满足三角不等式，只需核验 6 条有向边上均满足 $f(v) - f(u) \le w(u \to v)$，全部成立。）因此，**$f$ 确实构成 $\mathbf{Cost}$-函子（非扩张映射）**。

**13.2.** **(1)补全基变换 $F_* : \mathcal{V}\text{-}\mathbf{Cat} \to \mathcal{W}\text{-}\mathbf{Cat}$（命题 13.3）的验证：**
简记 $C_{xy} = \mathcal{C}(x, y)$、$D_{ab} = \mathcal{D}(a, b)$，并记 $F_*\mathcal{C}$ 的结构态射为 $j'_x = F(j_x) \circ \phi_0$ 与 $m'_{x,y,z} = F(m_{x,y,z}) \circ \phi_{C_{yz}, C_{xy}}$。

1. **$F_* H$ 为 $\mathcal{W}$-函子，且 $F_*$ 保持恒等与复合**：
  对任意 $\mathcal{V}$-函子 $H : \mathcal{C} \to \mathcal{D}$，$(F_* H)(x) = Hx$ 且 $(F_* H)_{x,y} = F(H_{x,y})$。首先验证 $F_* H$ 满足定义 13.2(1)：
  
$$
F(H_{x,x}) \circ j'_x = F(H_{x,x} \circ j_x) \circ \phi_0 = F(j_{Hx}) \circ \phi_0 = j'_{Hx},
$$

  且由 $\phi$ 的自然性：
  
$$
\begin{aligned}
F(H_{x,z}) \circ m'_{x,y,z}
    &= F\bigl(m^{\mathcal{D}} \circ (H_{y,z} \otimes H_{x,y})\bigr) \circ \phi_{C_{yz}, C_{xy}} \\
    &= F(m^{\mathcal{D}}) \circ \phi_{D_{Hy,Hz}, D_{Hx,Hy}} \circ \bigl(F(H_{y,z}) \otimes' F(H_{x,y})\bigr) \\
    &= (m^{\mathcal{D}})' \circ \bigl((F_* H)_{y,z} \otimes' (F_* H)_{x,y}\bigr).
\end{aligned}
$$

  进而检验 $F_*$ 保持 $\mathcal{V}$-函子的恒等与复合：
  
- *恒等*：$(F_* \mathrm{id}_{\mathcal{C}})(x) = x$，$(F_* \mathrm{id}_{\mathcal{C}})_{x,y} = F(\mathrm{id}_{C_{xy}}) = \mathrm{id}_{F(C_{xy})} = (\mathrm{id}_{F_* \mathcal{C}})_{x,y}$，故 $F_*(\mathrm{id}_{\mathcal{C}}) = \mathrm{id}_{F_* \mathcal{C}}$。
- *复合*：对 $H : \mathcal{C} \to \mathcal{D}$ 与 $K : \mathcal{D} \to \mathcal{E}$，对象上 $(F_*(K \circ H))(x) = K(Hx) = (F_* K)((F_* H)(x))$，态射对象上
    
$$
\begin{aligned}
\bigl(F_*(K \circ H)\bigr)_{x,y}
      &= F(K_{Hx,Hy} \circ H_{x,y}) \\
      &= F(K_{Hx,Hy}) \circ F(H_{x,y})
       = (F_* K \circ F_* H)_{x,y},
\end{aligned}
$$

    故 $F_*(K \circ H) = F_* K \circ F_* H$。
2. **验证 $(F_*\alpha)_x = F(\alpha_x) \circ \phi_0$ 满足 $\mathcal{W}$-自然性方块**：
  设 $\alpha : H \Rightarrow K$ 是 $\mathcal{V}$-自然变换，按定义 13.2(2) 满足
  
$$
m^{\mathcal{D}} \circ (\alpha_y \otimes H_{x,y}) \circ \lambda_{C_{xy}}^{-1}
    = m^{\mathcal{D}} \circ (K_{x,y} \otimes \alpha_x) \circ \rho_{C_{xy}}^{-1}.
$$

  回忆 Lax 幺半函子 $(F, \phi, \phi_0)$ 的左右单位相干方块（定义 12.5）：$F(\lambda_A) \circ \phi_{I, A} \circ (\phi_0 \otimes' \mathrm{id}_{FA}) = \lambda'_{FA}$ 及 $F(\rho_A) \circ \phi_{A, I} \circ (\mathrm{id}_{FA} \otimes' \phi_0) = \rho'_{FA}$。两端分别乘以同构的逆，改写为：
  
$$
\begin{aligned}
\phi_{I, A} \circ (\phi_0 \otimes' \mathrm{id}_{FA}) \circ (\lambda'_{FA})^{-1} &= F(\lambda_A^{-1}), \\
    \phi_{A, I} \circ (\mathrm{id}_{FA} \otimes' \phi_0) \circ (\rho'_{FA})^{-1} &= F(\rho_A^{-1}).
\end{aligned}
$$

  据此计算 $F_*\alpha$ 的 $\mathcal{W}$-自然性方块的上右路径：
  
$$
\begin{aligned}
&\;(m^{\mathcal{D}})' \circ \bigl((F_*\alpha)_y \otimes' F(H_{x,y})\bigr) \circ (\lambda'_{F(C_{xy})})^{-1} \\
    &= F(m^{\mathcal{D}}) \circ \phi_{D_{Hy,Ky}, D_{Hx,Hy}} \circ \bigl(F(\alpha_y) \otimes' F(H_{x,y})\bigr) \\
    &\quad \circ (\phi_0 \otimes' \mathrm{id}_{F(C_{xy})}) \circ (\lambda'_{F(C_{xy})})^{-1} \\
    &= F\bigl(m^{\mathcal{D}} \circ (\alpha_y \otimes H_{x,y})\bigr) \circ \phi_{I, C_{xy}}
       \circ (\phi_0 \otimes' \mathrm{id}_{F(C_{xy})}) \circ (\lambda'_{F(C_{xy})})^{-1} \\
    &= F\bigl(m^{\mathcal{D}} \circ (\alpha_y \otimes H_{x,y}) \circ \lambda_{C_{xy}}^{-1}\bigr),
\end{aligned}
$$

  其中第二步用 $\phi$ 的自然性，第三步用左单位方块。完全对称地，下左路径化为
  
$$
\begin{aligned}
&\;(m^{\mathcal{D}})' \circ \bigl(F(K_{x,y}) \otimes' (F_*\alpha)_x\bigr) \circ (\rho'_{F(C_{xy})})^{-1} \\
    &= F\bigl(m^{\mathcal{D}} \circ (K_{x,y} \otimes \alpha_x)\bigr) \circ \phi_{C_{xy}, I}
       \circ (\mathrm{id}_{F(C_{xy})} \otimes' \phi_0) \circ (\rho'_{F(C_{xy})})^{-1} \\
    &= F\bigl(m^{\mathcal{D}} \circ (K_{x,y} \otimes \alpha_x) \circ \rho_{C_{xy}}^{-1}\bigr).
\end{aligned}
$$

  由 $\alpha$ 的 $\mathcal{V}$-自然性，两条路径中 $F$ 作用的态射完全相同，故 $\mathcal{W}$-自然性方块严格交换。

**(2)取偶部函子 $E \coloneqq (-)_{\bar{0}} : \mathbf{SVect}_k \to \mathbf{Vect}_k$ 是对称 Lax 幺半函子但非强幺半函子：**

- **函子性与 Lax 幺半结构**：$\mathbf{SVect}_k$ 中的态射皆为偶线性映射 $f : V \to W$（$f(V_{\bar{0}}) \subseteq W_{\bar{0}}$），故 $E(V) = V_{\bar{0}},\; E(f) = f|_{V_{\bar{0}}}$ 良定义且为函子。回忆 $(V \otimes_k W)_{\bar{0}} = (V_{\bar{0}} \otimes_k W_{\bar{0}}) \oplus (V_{\bar{1}} \otimes_k W_{\bar{1}})$，定义单位态射与自然乘法态射：
  
$$
\begin{aligned}
\phi_0 &\coloneqq \mathrm{id}_k : k \longrightarrow k_{\bar{0}} = k, \\
    \phi_{V,W} &: V_{\bar{0}} \otimes_k W_{\bar{0}}
      \hookrightarrow (V_{\bar{0}} \otimes_k W_{\bar{0}}) \oplus (V_{\bar{1}} \otimes_k W_{\bar{1}}) \\
      &\quad = (V \otimes_k W)_{\bar{0}},
\end{aligned}
$$

  即 $\phi_{V,W}(v \otimes w) = v \otimes w$（典范直和项嵌入）。显然 $\phi_{V,W}$ 关于偶线性映射 $f, g$ 自然，且在偶元素 $u \in U_{\bar{0}}, v \in V_{\bar{0}}, w \in W_{\bar{0}}$ 上逐点保持结合子 $(u \otimes v) \otimes w \mapsto u \otimes (v \otimes w)$ 与左右标量单位子 $c \otimes v \mapsto cv$，故结合相干六边形与左右单位方块自动交换。
- **对称相容性**：对任意 $v \in V_{\bar{0}}$ 与 $w \in W_{\bar{0}}$，有 $|v| = |w| = \bar{0}$，Koszul 编织（定义 13.9）的符号因子退化为 $(-1)^{0 \cdot 0} = +1$，故
  
$$
\begin{aligned}
\bigl(E(\sigma_{V,W}) \circ \phi_{V,W}\bigr)(v \otimes w)
    &= \sigma_{V,W}(v \otimes w) = (-1)^{0 \cdot 0}\, w \otimes v \\
    &= \phi_{W,V}\bigl(\gamma_{V_{\bar{0}}, W_{\bar{0}}}(v \otimes w)\bigr).
\end{aligned}
$$

  因此 $(-)_{\bar{0}}$ 是**对称 Lax 幺半函子**。
- **非强幺半性反例**：取纯粹奇的一维超向量空间 $V = W = k^{\bar{1}} = 0 \oplus k$（其中 $V_{\bar{0}} = W_{\bar{0}} = 0,\; V_{\bar{1}} = W_{\bar{1}} = k$）。于是：
  
$$
V_{\bar{0}} \otimes_k W_{\bar{0}} = 0 \otimes_k 0 = 0 \quad (\dim = 0),
$$

  而
  
$$
(V \otimes_k W)_{\bar{0}}
    = (V_{\bar{0}} \otimes_k W_{\bar{0}}) \oplus (V_{\bar{1}} \otimes_k W_{\bar{1}})
    = 0 \oplus (k \otimes_k k) \cong k \quad (\dim = 1).
$$

  因而 $\phi_{k^{\bar{1}}, k^{\bar{1}}} : 0 \to k$ 不是满射（且维数 $0 \neq 1$，根本不存在任何同构）。故 $(-)_{\bar{0}}$ **不是**强幺半函子（一般地，只要 $V_{\bar{1}} \neq 0$ 且 $W_{\bar{1}} \neq 0$，“奇 $\otimes$ 奇 $=$ 偶”就会产生落在 $V_{\bar{0}} \otimes_k W_{\bar{0}}$ 之外的偶张量）。

**13.3.** 设 $e$ 为 $k^{\bar{1}} = 0 \oplus k e$ 的非零奇基元（$|e| = \bar{1}$），则 $\Pi V = k^{\bar{1}} \otimes V$ 的每个齐次元形如 $e \otimes v$，奇偶度为 $|e \otimes v| = \bar{1} + |v| \pmod 2$。按张量映射的超互换规则（定理 13.11），$\Pi(f) = \mathrm{id}_{k^{\bar{1}}} \otimes f$ 在齐次线性映射 $f \in \underline{\operatorname{Hom}}(V, W)$ 上作用为 $\Pi(f)(e \otimes v) = (-1)^{|f||e|}\, e \otimes f(v) = (-1)^{|f|}\, e \otimes f(v)$。

**(1)验证 $\Pi$ 是 $\mathbf{SVect}_k$-丰富函子（超函子）：**
对任意 $V, W \in \mathbf{SVect}_k$，将上述公式线性扩张为映射 $\Pi_{V,W} : \underline{\operatorname{Hom}}(V, W) \to \underline{\operatorname{Hom}}(\Pi V, \Pi W)$。依定义 13.2(1) 与定义 13.10(2) 逐条检验：

- **偶线性性（$\Pi_{V,W}$ 为 $\mathbf{SVect}_k$ 中的态射）**：$\Pi_{V,W}$ 显然 $k$-线性。对齐次映射 $f$ 与齐次元 $v \in V$，
  
$$
|\Pi(f)(e \otimes v)| = |e \otimes f(v)| = \bar{1} + |f| + |v| = |f| + |e \otimes v|,
$$

  故 $|\Pi(f)| = |f| \pmod 2$，即 $\Pi_{V,W}$ 保持奇偶度（把偶映射映为偶映射、奇映射映为奇映射）。
- **保持恒等**：因 $|\mathrm{id}_V| = \bar{0}$，故 $\Pi(\mathrm{id}_V)(e \otimes v) = (-1)^0\, e \otimes v = \mathrm{id}_{\Pi V}(e \otimes v)$。
- **保持复合**：对任意齐次映射 $f \in \underline{\operatorname{Hom}}(U, V)$ 与 $g \in \underline{\operatorname{Hom}}(V, W)$，有 $|g \circ f| = |g| + |f| \pmod 2$。在任意基元 $e \otimes u \in \Pi U$ 上比对两端：
  
$$
\begin{aligned}
\Pi(g \circ f)(e \otimes u)
    &= (-1)^{|g \circ f|}\, e \otimes g(f(u))
     = (-1)^{|g| + |f|}\, e \otimes g(f(u)), \\
    \bigl(\Pi(g) \circ \Pi(f)\bigr)(e \otimes u)
    &= \Pi(g)\bigl((-1)^{|f|}\, e \otimes f(u)\bigr) \\
    &= (-1)^{|f|}\, (-1)^{|g|}\, e \otimes g(f(u)) \\
    &= (-1)^{|g| + |f|}\, e \otimes g(f(u)).
\end{aligned}
$$

  由双线性性，在 $\underline{\operatorname{Hom}}(V, W) \otimes_k \underline{\operatorname{Hom}}(U, V)$ 上恒有 $\Pi(g \circ f) = \Pi(g) \circ \Pi(f)$。故 $\Pi$ 是 $\mathbf{SVect}_k$-丰富函子。

**(2)典范奇同构族 $\pi_V$ 与奇超自然性：**
定义 $k$-线性映射 $\pi_V : V \to \Pi V,\; v \mapsto e \otimes v$。

- **奇同构性**：由于 $\{e\}$ 是 $k^{\bar{1}}$ 的基，$\pi_V$ 有显式 $k$-线性逆 $\pi_V^{-1}(e \otimes v) = v$；且对齐次元 $v \in V$ 有 $|\pi_V(v)| = |e \otimes v| = \bar{1} + |v|$，故 $\pi_V \in \underline{\operatorname{Hom}}(V, \Pi V)_{\bar{1}}$（及 $\pi_V^{-1}$）为**奇同构**。
- **奇超自然性（$p = \bar{1}$）**：对任意齐次 $f \in \underline{\operatorname{Hom}}(V, W)$ 与 $v \in V$：
  
$$
\begin{aligned}
(\pi_W \circ f)(v) &= e \otimes f(v), \\
    \bigl((-1)^{|f|}\, \Pi(f) \circ \pi_V\bigr)(v)
    &= (-1)^{|f|}\, \Pi(f)(e \otimes v) \\
    &= (-1)^{|f|} \cdot (-1)^{|f|}\, e \otimes f(v)
     = e \otimes f(v).
\end{aligned}
$$

  因此 $\pi_W \circ f = (-1)^{|f|}\, \Pi(f) \circ \pi_V$，精确满足定义 13.10(3) 中奇偶度 $p = \bar{1}$ 的 Koszul 超自然性（当 $f$ 为奇映射时出现非平凡负号 $\pi_W \circ f = -\Pi(f) \circ \pi_V$）。

**(3)同构 $\Pi(V \otimes W) \cong (\Pi V) \otimes W \cong V \otimes (\Pi W)$ 与必需的 Koszul 符号：**

1. **第一个同构 $\phi^L_{V,W} : \Pi(V \otimes W) \xrightarrow{\cong} (\Pi V) \otimes W$** 直接由结合子 $\alpha^{-1}_{k^{\bar{1}}, V, W}$ 给出：
  
$$
\phi^L_{V,W}\bigl(e \otimes (v \otimes w)\bigr) = (e \otimes v) \otimes w.
$$

  此处奇基元 $e$ 始终位于最左端，未跨越任何因子，故**无符号因子**，且直接检验可知对任意齐次 $f, g$ 均满足偶自然性 $\phi^L \circ \Pi(f \otimes g) = (\Pi(f) \otimes g) \circ \phi^L$。
2. **第二个同构 $\phi^R_{V,W} : (\Pi V) \otimes W \xrightarrow{\cong} V \otimes (\Pi W)$** 需要把奇因子 $k^{\bar{1}}$ 越过 $V$，因此必须借由 Koszul 编织定义为
  
$$
\phi^R_{V,W} \coloneqq \alpha_{V, k^{\bar{1}}, W} \circ (\sigma_{k^{\bar{1}}, V} \otimes \mathrm{id}_W),
$$

  对齐次元 $v \in V,\; w \in W$ 显式给出带 Koszul 符号的偶同构：
  
$$
\begin{aligned}
\phi^R_{V,W}\bigl((e \otimes v) \otimes w\bigr)
    &= (-1)^{|e||v|}\, v \otimes (e \otimes w) \\
    &= (-1)^{|v|}\, v \otimes (e \otimes w).
\end{aligned}
$$
3. **为何符号 $(-1)^{|v|}$ 必不可少？** 检验 $\phi^R$ 对任意齐次映射 $f : V \to V'$ 与 $g : W \to W'$ 的 $\mathbf{SVect}_k$-自然性 $\phi^R_{V',W'} \circ (\Pi(f) \otimes g) = (f \otimes \Pi(g)) \circ \phi^R_{V,W}$：在 $(e \otimes v) \otimes w$ 上（记 $|e \otimes v| = 1 + |v|$，$|f(v)| = |f| + |v|$），
  
$$
\begin{aligned}
&\;\phi^R_{V',W'}\Bigl((\Pi(f) \otimes g)\bigl((e \otimes v) \otimes w\bigr)\Bigr) \\
    &= \phi^R_{V',W'}\Bigl((-1)^{|g|(1+|v|) + |f|}\, \bigl(e \otimes f(v)\bigr) \otimes g(w)\Bigr) \\
    &= (-1)^{|g| + |g||v| + |f| + (|f|+|v|)}\, f(v) \otimes \bigl(e \otimes g(w)\bigr) \\
    &= (-1)^{|g| + |g||v| + |v|}\, f(v) \otimes \bigl(e \otimes g(w)\bigr),
\end{aligned}
$$

  而右端为
  
$$
\begin{aligned}
&\;(f \otimes \Pi(g))\Bigl(\phi^R_{V,W}\bigl((e \otimes v) \otimes w\bigr)\Bigr) \\
    &= (f \otimes \Pi(g))\Bigl((-1)^{|v|}\, v \otimes (e \otimes w)\Bigr) \\
    &= (-1)^{|v| + |g||v| + |g|}\, f(v) \otimes \bigl(e \otimes g(w)\bigr).
\end{aligned}
$$

  两端符号一致。反之，若删去 $(-1)^{|v|}$ 而取朴素映射 $\tilde{\phi}((e \otimes v) \otimes w) = v \otimes (e \otimes w)$，取任意非零奇映射 $f : V \to V'$（$|f| = \bar{1}$）与 $g = \mathrm{id}_W$，左端产生 $-f(v) \otimes (e \otimes w)$ 而右端产生 $+f(v) \otimes (e \otimes w)$；在 $\mathrm{char}(k) \neq 2$ 下二者不等，破坏 $\mathbf{SVect}_k$-自然性（同时，该符号也恰好使 $\phi^R_{V,W} \circ (\pi_V \otimes \mathrm{id}_W) = \mathrm{id}_V \otimes \pi_W$ 成立，因右侧张量 $\mathrm{id}_V \otimes \pi_W$ 在 $v \otimes w$ 上正附带符号 $(-1)^{|\pi_W||v|} = (-1)^{|v|}$）。

**13.4.** **(1)超迹的符号循环性 $\operatorname{str}(g \circ f) = (-1)^{|f||g|} \operatorname{str}(f \circ g)$：**

*证法一（块矩阵分情况直接展开）*：记 $V = V_{\bar{0}} \oplus V_{\bar{1}}$ 与 $W = W_{\bar{0}} \oplus W_{\bar{1}}$。因 $|f| + |g| = \bar{0} \pmod 2$，分两种情形：

- **情形 1（$|f| = |g| = \bar{0}$，二者皆偶）**：在偶奇直和分解下，$f, g$ 为分块对角矩阵
  
$$
f = \begin{pmatrix} A & 0 \\ 0 & D \end{pmatrix}, \qquad
    g = \begin{pmatrix} P & 0 \\ 0 & S \end{pmatrix},
$$

  于是 $g \circ f = \operatorname{diag}(PA, SD)$、$f \circ g = \operatorname{diag}(AP, DS)$。由普通矩阵迹的循环性：
  
$$
\begin{aligned}
\operatorname{str}(g \circ f)
    &= \operatorname{Tr}(PA) - \operatorname{Tr}(SD) \\
    &= \operatorname{Tr}(AP) - \operatorname{Tr}(DS) = \operatorname{str}(f \circ g).
\end{aligned}
$$
- **情形 2（$|f| = |g| = \bar{1}$，二者皆奇）**：$f, g$ 互换偶部与奇部，故为分块反对角矩阵
  
$$
f = \begin{pmatrix} 0 & B \\ C & 0 \end{pmatrix}, \qquad
    g = \begin{pmatrix} 0 & Q \\ R & 0 \end{pmatrix},
$$

  其中 $B : V_{\bar{1}} \to W_{\bar{0}},\; C : V_{\bar{0}} \to W_{\bar{1}},\; Q : W_{\bar{1}} \to V_{\bar{0}},\; R : W_{\bar{0}} \to V_{\bar{1}}$。矩阵相乘得：
  
$$
g \circ f = \begin{pmatrix} QC & 0 \\ 0 & RB \end{pmatrix}, \qquad
    f \circ g = \begin{pmatrix} BR & 0 \\ 0 & CQ \end{pmatrix}.
$$

  再次用普通迹循环性 $\operatorname{Tr}(QC) = \operatorname{Tr}(CQ)$ 与 $\operatorname{Tr}(RB) = \operatorname{Tr}(BR)$：
  
$$
\begin{aligned}
\operatorname{str}(g \circ f)
    &= \operatorname{Tr}(QC) - \operatorname{Tr}(RB) = \operatorname{Tr}(CQ) - \operatorname{Tr}(BR) \\
    &= -\bigl(\operatorname{Tr}(BR) - \operatorname{Tr}(CQ)\bigr) = -\operatorname{str}(f \circ g).
\end{aligned}
$$

合并两情形即得 $\operatorname{str}(g \circ f) = (-1)^{|f||g|} \operatorname{str}(f \circ g)$。

*证法二与负号的本质解释（Koszul 编织与超互换）*：从块结构看，奇映射翻转奇偶性，使得闭合回路 $V_{\bar{0}} \xrightarrow{f} W_{\bar{1}} \xrightarrow{g} V_{\bar{0}}$ 在 $g \circ f$ 中落入**偶部**（带 $+$ 号），在 $f \circ g$ 中却落入**奇部**（带 $-$ 号），偶奇角色整体倒置从而翻号。从紧闭超范畴与 Koszul 编织 $\sigma$ 的视角看，定义超对偶映射 $f^* : W^* \to V^*$ 为 $f^*(\psi)(v) = (-1)^{|f||\psi|}\psi(f(v))$（则 $|f^*| = |f|$ 且杯帽滑动引理严格无额外符号地成立）。将命题 12.15 的循环性证明搬到 $\mathbf{FdSVect}_k$ 中，关键一步是用 Koszul 编织 $\sigma_{V,V^*}$ 交换两个齐次态射 $g$ 与 $f^*$，直接在齐次元 $w \otimes \psi$ 上核验即得带 Koszul 符号的编织自然性：

$$
\sigma_{V, V^*} \circ (g \otimes f^*) = (-1)^{|f||g|}\, (f^* \otimes g) \circ \sigma_{W, W^*}.
$$

由此一路推导（且因 $f \circ g$ 为偶，最后一步无符号）：

$$
\begin{aligned}
\operatorname{str}(g \circ f)
  &= \varepsilon_V \circ \sigma_{V, V^*} \circ (g \otimes \mathrm{id}_{V^*}) \circ (f \otimes \mathrm{id}_{V^*}) \circ \eta_V \\
  &= \varepsilon_V \circ \sigma_{V, V^*} \circ (g \otimes f^*) \circ \eta_W \\
  &= (-1)^{|f||g|}\, \varepsilon_V \circ (f^* \otimes g) \circ \sigma_{W, W^*} \circ \eta_W \\
  &= (-1)^{|f||g|}\, \varepsilon_W \circ \bigl(\mathrm{id}_{W^*} \otimes (f \circ g)\bigr) \circ \sigma_{W, W^*} \circ \eta_W \\
  &= (-1)^{|f||g|}\, \operatorname{str}(f \circ g).
\end{aligned}
$$

可见，负号正是两个奇方框在超迹闭环上经 Koszul 编织彼此滑过（定理 13.11）留下的拓扑印记。

**(2)证明超迹与超维数的乘法性：**
设 $f = f_{\bar{0}} \oplus f_{\bar{1}} : V \to V$ 与 $g = g_{\bar{0}} \oplus g_{\bar{1}} : W \to W$ 为偶自态射（$|f| = |g| = \bar{0}$）。按定义 13.9(1)，张量积 $V \otimes_k W$ 的偶部与奇部分别为

$$
(V \otimes W)_{\bar{0}} = (V_{\bar{0}} \otimes W_{\bar{0}}) \oplus (V_{\bar{1}} \otimes W_{\bar{1}}),
$$

$$
(V \otimes W)_{\bar{1}} = (V_{\bar{0}} \otimes W_{\bar{1}}) \oplus (V_{\bar{1}} \otimes W_{\bar{0}}).
$$

因 $f, g$ 均为偶映射，$(f \otimes g)(v \otimes w) = f(v) \otimes g(w)$ 不产生 Koszul 符号，且在偶部与奇部上的限制分别为 $(f_{\bar{0}} \otimes g_{\bar{0}}) \oplus (f_{\bar{1}} \otimes g_{\bar{1}})$ 与 $(f_{\bar{0}} \otimes g_{\bar{1}}) \oplus (f_{\bar{1}} \otimes g_{\bar{0}})$。利用普通线性映射迹的直和可加性与张量积乘法性 $\operatorname{Tr}(A \otimes B) = \operatorname{Tr}(A)\operatorname{Tr}(B)$：

$$
\begin{aligned}
\operatorname{str}(f \otimes g)
  &= \operatorname{Tr}\bigl((f \otimes g)|_{(V \otimes W)_{\bar{0}}}\bigr) - \operatorname{Tr}\bigl((f \otimes g)|_{(V \otimes W)_{\bar{1}}}\bigr) \\
  &= \bigl(\operatorname{Tr}(f_{\bar{0}})\operatorname{Tr}(g_{\bar{0}}) + \operatorname{Tr}(f_{\bar{1}})\operatorname{Tr}(g_{\bar{1}})\bigr) \\
  &\quad - \bigl(\operatorname{Tr}(f_{\bar{0}})\operatorname{Tr}(g_{\bar{1}}) + \operatorname{Tr}(f_{\bar{1}})\operatorname{Tr}(g_{\bar{0}})\bigr) \\
  &= \bigl(\operatorname{Tr}(f_{\bar{0}}) - \operatorname{Tr}(f_{\bar{1}})\bigr)\bigl(\operatorname{Tr}(g_{\bar{0}}) - \operatorname{Tr}(g_{\bar{1}})\bigr) \\
  &= \operatorname{str}(f)\operatorname{str}(g).
\end{aligned}
$$

（从范畴角度看，这亦是习题 12.5(1) 应用于紧闭对称幺半范畴 $\mathbf{FdSVect}_k$ 与例 13.12(3) 的直接特例。）最后令 $f = \mathrm{id}_V,\; g = \mathrm{id}_W$，立得超维数乘法性：

$$
\operatorname{sdim}(V \otimes W)
  = \operatorname{str}(\mathrm{id}_V \otimes \mathrm{id}_W)
  = \operatorname{str}(\mathrm{id}_V)\operatorname{str}(\mathrm{id}_W)
  = \operatorname{sdim}(V)\operatorname{sdim}(W).
$$

**13.5.** **预备引理（丰富余米田约化）：**
设 $H : \mathcal{C}^{\mathrm{op}} \to \mathcal{V}$ 为 $\mathcal{V}$-函子，$a \in \operatorname{Ob}(\mathcal{C})$。对任意探测对象 $V \in \operatorname{Ob}(\mathcal{V})$，在 $\mathcal{V}$ 内部依次运用 $\mathcal{V}(A, V) \cong \mathcal{V}(I, [A, V])$、丰富余端的泛性质（$[\int^x T(x,x), V] \cong \int_x [T(x,x), V]$）、对称闭张量–Hom 伴随与丰富米田引理（定理 13.13，应用于协变 $\mathcal{V}$-函子 $x \mapsto [H(x), V]$）：

$$
\begin{aligned}
&\;\mathcal{V}\Bigl(\int^{x \in \mathcal{C}} H(x) \otimes \mathcal{C}(a, x),\; V\Bigr) \\
  &\cong \mathcal{V}\Bigl(I,\; \Bigl[\int^{x \in \mathcal{C}} H(x) \otimes \mathcal{C}(a, x),\; V\Bigr]\Bigr) \\
  &\cong \mathcal{V}\Bigl(I,\; \int_{x \in \mathcal{C}} \bigl[H(x) \otimes \mathcal{C}(a, x),\, V\bigr]\Bigr) \\
  &\cong \mathcal{V}\Bigl(I,\; \int_{x \in \mathcal{C}} \bigl[\mathcal{C}(a, x),\, [H(x), V]\bigr]\Bigr) \\
  &\cong \mathcal{V}\bigl(I,\, [H(a), V]\bigr) \cong \mathcal{V}\bigl(H(a),\, V\bigr).
\end{aligned}
$$

由普通米田引理，在 $\mathcal{V}$ 中有关于 $a, H$ 自然的同构 $\int^{x \in \mathcal{C}} H(x) \otimes \mathcal{C}(a, x) \cong H(a)$。以 $\mathcal{C}^{\mathrm{op}}$ 替换 $\mathcal{C}$ 即得对偶形式：对任意协变 $\mathcal{V}$-函子 $F : \mathcal{C} \to \mathcal{V}$ 与 $c \in \operatorname{Ob}(\mathcal{C})$，有自然同构 $\int^{y \in \mathcal{C}} \mathcal{C}(y, c) \otimes F(y) \cong F(c)$。

**(1)完整证明左单位同构 $J_{\mathrm{Day}} \otimes_{\mathrm{Day}} F \cong F$ 与对称同构 $F \otimes_{\mathrm{Day}} G \cong G \otimes_{\mathrm{Day}} F$：**

- **左单位同构**：回忆 $J_{\mathrm{Day}} = \mathcal{C}(I_{\mathcal{C}}, -)$。因 $\mathcal{V}$ 为闭幺半范畴，$- \otimes F(y)$ 是左伴随因而保持余端。对任意 $c \in \operatorname{Ob}(\mathcal{C})$，依次运用余端 Fubini 定理、余米田约化（取 $H(x) = \mathcal{C}(x \otimes_{\mathcal{C}} y, c)$）、$\mathcal{C}$ 的左单位子同构 $\lambda^{\mathcal{C}}_y : I_{\mathcal{C}} \otimes_{\mathcal{C}} y \xrightarrow{\cong} y$ 及协变余米田约化：
  
$$
\begin{aligned}
&\;(J_{\mathrm{Day}} \otimes_{\mathrm{Day}} F)(c) \\
    &= \int^{x, y \in \mathcal{C}} \mathcal{C}(x \otimes_{\mathcal{C}} y, c) \otimes \mathcal{C}(I_{\mathcal{C}}, x) \otimes F(y) \\
    &\cong \int^{y \in \mathcal{C}} \Bigl(\int^{x \in \mathcal{C}} \mathcal{C}(x \otimes_{\mathcal{C}} y, c)
       \otimes \mathcal{C}(I_{\mathcal{C}}, x)\Bigr) \otimes F(y) \\
    &\cong \int^{y \in \mathcal{C}} \mathcal{C}(I_{\mathcal{C}} \otimes_{\mathcal{C}} y, c) \otimes F(y) \\
    &\cong \int^{y \in \mathcal{C}} \mathcal{C}(y, c) \otimes F(y) \cong F(c).
\end{aligned}
$$

  每一步均关于 $c \in \mathcal{C}$ 与 $F \in [\mathcal{C}, \mathcal{V}]$ 满足 $\mathcal{V}$-自然性，从而给出 $\mathcal{V}$-自然同构 $\lambda^{\mathrm{Day}}_F : J_{\mathrm{Day}} \otimes_{\mathrm{Day}} F \xrightarrow{\cong} F$。
- **对称同构**：利用 $\mathcal{C}$ 的对称同构 $\gamma^{\mathcal{C}}_{y, x} : y \otimes_{\mathcal{C}} x \xrightarrow{\cong} x \otimes_{\mathcal{C}} y$ 与 $\mathcal{V}$ 的对称同构 $\gamma^{\mathcal{V}}_{F(x), G(y)} : F(x) \otimes G(y) \xrightarrow{\cong} G(y) \otimes F(x)$，对所有 $x, y, c$ 构造被积项的 $\mathcal{V}$-自然同构：
  
$$
\begin{aligned}
\mathcal{C}(\gamma^{\mathcal{C}}_{y, x}, c) \otimes \gamma^{\mathcal{V}}_{F(x), G(y)} :\;
    &\mathcal{C}(x \otimes_{\mathcal{C}} y, c) \otimes F(x) \otimes G(y) \\
    &\xrightarrow{\;\cong\;}\;
    \mathcal{C}(y \otimes_{\mathcal{C}} x, c) \otimes G(y) \otimes F(x).
\end{aligned}
$$

  对 $(x, y)$ 取余端，再由余端 Fubini 定理交换指标次序 $(x, y) \leftrightarrow (y, x)$：
  
$$
\begin{aligned}
&\;(F \otimes_{\mathrm{Day}} G)(c) \\
    &= \int^{x, y \in \mathcal{C}} \mathcal{C}(x \otimes_{\mathcal{C}} y, c) \otimes F(x) \otimes G(y) \\
    &\cong \int^{x, y \in \mathcal{C}} \mathcal{C}(y \otimes_{\mathcal{C}} x, c) \otimes G(y) \otimes F(x) \\
    &\cong \int^{y, x \in \mathcal{C}} \mathcal{C}(y \otimes_{\mathcal{C}} x, c) \otimes G(y) \otimes F(x)
     = (G \otimes_{\mathrm{Day}} F)(c).
\end{aligned}
$$

  因 $\gamma^{\mathcal{C}}_{y, x} \circ \gamma^{\mathcal{C}}_{x, y} = \mathrm{id}$ 且 $\gamma^{\mathcal{V}}_{G(y), F(x)} \circ \gamma^{\mathcal{V}}_{F(x), G(y)} = \mathrm{id}$，所得自然同构 $\gamma^{\mathrm{Day}}_{F, G} : F \otimes_{\mathrm{Day}} G \xrightarrow{\cong} G \otimes_{\mathrm{Day}} F$ 显然满足对合律 $\gamma^{\mathrm{Day}}_{G, F} \circ \gamma^{\mathrm{Day}}_{F, G} = \mathrm{id}$。

**(2)证明 $\mu : F \otimes_{\mathrm{Day}} F \to F$ 的结合律与 Lax 幺半结合六边形的精确等价：**
记余端典范余投影为 $\iota_{x,y;c} : \mathcal{C}(x \otimes_{\mathcal{C}} y, c) \otimes Fx \otimes Fy \to (F \otimes_{\mathrm{Day}} F)(c)$。按定理 13.15(1)(3) 的双射，乘法 $\mu : F \otimes_{\mathrm{Day}} F \to F$ 与 $\mathcal{V}$-自然族 $\phi_{x,y} : Fx \otimes Fy \to F(x \otimes_{\mathcal{C}} y)$ 相互唯一确定：

$$
\begin{aligned}
\phi_{x,y}
  &= \mu_{x \otimes_{\mathcal{C}} y} \circ \iota_{x, y;\, x \otimes_{\mathcal{C}} y}
     \circ (j_{x \otimes_{\mathcal{C}} y} \otimes \mathrm{id}_{Fx \otimes Fy}) \circ \lambda_{Fx \otimes Fy}^{-1}, \\
  \mu_c \circ \iota_{x,y;c}
  &= \operatorname{ev} \circ (F_{x \otimes_{\mathcal{C}} y, c} \otimes \phi_{x,y}).
\end{aligned}
$$

现将三重 Day 卷积用 Fubini 与余米田约化展开（令 $A \coloneqq (x \otimes_{\mathcal{C}} y) \otimes_{\mathcal{C}} z$、$B \coloneqq x \otimes_{\mathcal{C}} (y \otimes_{\mathcal{C}} z)$）：

$$
\begin{aligned}
&\;\bigl((F \otimes_{\mathrm{Day}} F) \otimes_{\mathrm{Day}} F\bigr)(c) \\
  &\cong \int^{x,y,z} \Bigl(\int^u \mathcal{C}(u \otimes_{\mathcal{C}} z, c) \otimes \mathcal{C}(x \otimes_{\mathcal{C}} y, u)\Bigr) \\
  &\qquad\quad \otimes (Fx \otimes Fy) \otimes Fz \\
  &\cong \int^{x,y,z} \mathcal{C}(A, c) \otimes (Fx \otimes Fy) \otimes Fz, \\[3pt]
  &\;\bigl(F \otimes_{\mathrm{Day}} (F \otimes_{\mathrm{Day}} F)\bigr)(c) \\
  &\cong \int^{x,y,z} \mathcal{C}(B, c) \otimes Fx \otimes (Fy \otimes Fz).
\end{aligned}
$$

在此展开下，Day 卷积的结合子 $\alpha^{\mathrm{Day}}_{F,F,F} : (F \otimes_{\mathrm{Day}} F) \otimes_{\mathrm{Day}} F \xrightarrow{\cong} F \otimes_{\mathrm{Day}} (F \otimes_{\mathrm{Day}} F)$ 在 $(x, y, z; c)$ 分量上由

$$
\mathcal{C}\bigl((\alpha^{\mathcal{C}}_{x,y,z})^{-1},\, c\bigr) \otimes \alpha^{\mathcal{V}}_{Fx, Fy, Fz}
$$

诱导（注意 $\mathcal{C}(-, c)$ 逆变，故从 $\mathcal{C}(A, c)$ 映至 $\mathcal{C}(B, c)$ 用 $(\alpha^{\mathcal{C}}_{x,y,z})^{-1}$）。

由丰富余端泛性质、对称闭张量–Hom 伴随与丰富米田引理，两个从 $(F \otimes_{\mathrm{Day}} F) \otimes_{\mathrm{Day}} F$ 到 $F$ 的 $\mathcal{V}$-自然变换相等，当且仅当它们在双射

$$
\begin{aligned}
&\;[\mathcal{C}, \mathcal{V}]_0\bigl((F \otimes_{\mathrm{Day}} F) \otimes_{\mathrm{Day}} F,\; F\bigr) \\
  &\cong \mathcal{V}\Bigl(I,\, \int_{x,y,z} \Bigl[(Fx \otimes Fy) \otimes Fz,\, \int_c [\mathcal{C}(A, c), F(c)]\Bigr]\Bigr) \\
  &\cong \mathcal{V}\Bigl(I,\, \int_{x,y,z} \bigl[(Fx \otimes Fy) \otimes Fz,\, F(A)\bigr]\Bigr) \\
  &\xrightarrow{\;\cong\;}\; \mathcal{V}\Bigl(I,\, \int_{x,y,z} \bigl[(Fx \otimes Fy) \otimes Fz,\, F(B)\bigr]\Bigr)
\end{aligned}
$$

下映为同一族态射（末步由同构 $F(\alpha^{\mathcal{C}}_{x,y,z}) : F(A) \xrightarrow{\cong} F(B)$ 后复合诱导，等价于在 $c = B$ 处沿 $\alpha^{\mathcal{C}}_{x,y,z} : I \to \mathcal{C}(A, B)$ 求值）。逐一追踪 Day 幺半群结合律等式

$$
\mu \circ (\mu \otimes_{\mathrm{Day}} \mathrm{id}_F)
  = \mu \circ (\mathrm{id}_F \otimes_{\mathrm{Day}} \mu) \circ \alpha^{\mathrm{Day}}_{F, F, F}
$$

两端在上述双射下的像：

1. **左端 $\mu \circ (\mu \otimes_{\mathrm{Day}} \mathrm{id}_F)$**：在 $(x, y, z; c)$ 分量上，内层 $\mu \otimes_{\mathrm{Day}} \mathrm{id}_F$ 将 $(j_{x \otimes_{\mathcal{C}} y}, Fx \otimes Fy)$ 经 $\phi_{x,y}$ 映入 $F(x \otimes_{\mathcal{C}} y)$，外层 $\mu_c$ 再作用 $\operatorname{ev} \circ (F_{A, c} \otimes \phi_{x \otimes_{\mathcal{C}} y, z})$。于是在 $c = B$ 处沿 $\alpha^{\mathcal{C}}_{x,y,z} : I \to \mathcal{C}(A, B)$ 求值，精确得到
  
$$
F(\alpha^{\mathcal{C}}_{x,y,z}) \circ \phi_{x \otimes_{\mathcal{C}} y, z} \circ (\phi_{x, y} \otimes \mathrm{id}_{Fz}).
$$
2. **右端 $\mu \circ (\mathrm{id}_F \otimes_{\mathrm{Day}} \mu) \circ \alpha^{\mathrm{Day}}_{F,F,F}$**：先在 $c = B$ 处对 $\alpha^{\mathcal{C}}_{x,y,z} : I \to \mathcal{C}(A, B)$ 施加 $\mathcal{C}((\alpha^{\mathcal{C}}_{x,y,z})^{-1}, B)$，恰将其化为单位 $j_B = \alpha^{\mathcal{C}}_{x,y,z} \circ (\alpha^{\mathcal{C}}_{x,y,z})^{-1} : I \to \mathcal{C}(B, B)$，同时在 $F$-因子上施加 $\alpha^{\mathcal{V}}_{Fx, Fy, Fz}$；继而 $\mathrm{id}_F \otimes_{\mathrm{Day}} \mu$ 作用 $\mathrm{id}_{Fx} \otimes \phi_{y, z}$；最后外层 $\mu_B$ 在单位 $j_B$ 处作用 $\phi_{x, y \otimes_{\mathcal{C}} z}$。于是右端精确映为
  
$$
\phi_{x, y \otimes_{\mathcal{C}} z} \circ (\mathrm{id}_{Fx} \otimes \phi_{y, z}) \circ \alpha^{\mathcal{V}}_{Fx, Fy, Fz}.
$$

因该对应为双射，Day 卷积乘法 $\mu$ 的结合律严格充要等价于：对一切 $x, y, z \in \operatorname{Ob}(\mathcal{C})$，

$$
\begin{aligned}
&F(\alpha^{\mathcal{C}}_{x,y,z}) \circ \phi_{x \otimes_{\mathcal{C}} y, z} \circ (\phi_{x, y} \otimes \mathrm{id}_{Fz}) \\
  &= \phi_{x, y \otimes_{\mathcal{C}} z} \circ (\mathrm{id}_{Fx} \otimes \phi_{y, z}) \circ \alpha^{\mathcal{V}}_{Fx, Fy, Fz},
\end{aligned}
$$

这正是定义 12.5 中 Lax 幺半函子的结合相干六边形。

**13.6.** **(1)TypeScript 构造 $\mathbb{R}^{2|2}$ 上的 Clifford 超代数 $Cl_2$ 并验证超互换律：**

在 $\mathbb{R}^{2|2}$ 上取齐次基（前两维偶、后两维奇，奇偶度向量 `[0, 0, 1, 1]`）。令 $J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$（满足 $J^2 = -I_2$），构造两个分块反对角（从而严格为奇态射）的 $4 \times 4$ 矩阵：

$$
e_1 = \begin{pmatrix} 0 & I_2 \\ -I_2 & 0 \end{pmatrix}, \qquad
  e_2 = \begin{pmatrix} 0 & J \\ J & 0 \end{pmatrix}.
$$

易见 $e_1^2 = e_2^2 = -I_4$，且 $e_1 e_2 = \operatorname{diag}(J, -J) = -e_2 e_1$（另外，在实域 $\mathbb{R}$ 上 $(e_1 e_2)^2 = -I_4$ 的特征值必成共轭对 $\pm i$，故其偶、奇两块的普通迹均为 $0$，从而 $\operatorname{str}(e_1 e_2) = 0$）。在 `SuperMap` 引擎中编程验证全部关系及定理 13.11 的超互换律：

```typescript
interface SuperMap {
  parity: 0 | 1;
  domPar: (0 | 1)[];
  codPar: (0 | 1)[];
  mat: number[][];
}

function superCompose(f: SuperMap, g: SuperMap): SuperMap {
  const m = f.mat.length, k = g.mat.length, n = g.mat[0].length;
  const mat = Array.from({ length: m }, (_, i) =>
    Array.from({ length: n }, (_, j) => {
      let s = 0;
      for (let t = 0; t < k; t++) s += f.mat[i][t] * g.mat[t][j];
      return s;
    })
  );
  const parity = ((f.parity + g.parity) % 2) as 0 | 1;
  return { parity, domPar: g.domPar, codPar: f.codPar, mat };
}

function superTensor(f: SuperMap, g: SuperMap): SuperMap {
  const rF = f.mat.length, cF = f.mat[0].length;
  const rG = g.mat.length, cG = g.mat[0].length;
  const mat = Array.from({ length: rF * rG }, () =>
    Array(cF * cG).fill(0)
  );
  for (let i = 0; i < rF; i++)
    for (let j = 0; j < cF; j++) {
      const sgn = (g.parity & f.domPar[j]) ? -1 : 1;
      for (let p = 0; p < rG; p++)
        for (let q = 0; q < cG; q++)
          mat[i * rG + p][j * cG + q] =
            sgn * f.mat[i][j] * g.mat[p][q];
    }
  const domPar: (0 | 1)[] = [], codPar: (0 | 1)[] = [];
  for (const a of f.domPar)
    for (const b of g.domPar) domPar.push(((a + b) % 2) as 0 | 1);
  for (const a of f.codPar)
    for (const b of g.codPar) codPar.push(((a + b) % 2) as 0 | 1);
  const parity = ((f.parity + g.parity) % 2) as 0 | 1;
  return { parity, domPar, codPar, mat };
}

function superTrace(f: SuperMap): number {
  let tr = 0;
  for (let i = 0; i < f.mat.length; i++) {
    tr += (f.domPar[i] === 0 ? 1 : -1) * f.mat[i][i];
  }
  return tr;
}

const eqScaled = (A: number[][], B: number[][], s = 1): boolean =>
  A.every((r, i) => r.every((x, j) => x === s * B[i][j]));

// 在 R(2|2) 上构造 Cl2 两个奇生成元 e1, e2
const p22: (0 | 1)[] = [0, 0, 1, 1];
const mk22 = (p: 0 | 1, mat: number[][]): SuperMap =>
  ({ parity: p, domPar: p22, codPar: p22, mat });

const I4 = [
  [1, 0, 0, 0], [0, 1, 0, 0],
  [0, 0, 1, 0], [0, 0, 0, 1],
];
const e1 = mk22(1, [
  [ 0,  0, 1, 0],
  [ 0,  0, 0, 1],
  [-1,  0, 0, 0],
  [ 0, -1, 0, 0],
]);
const e2 = mk22(1, [
  [ 0,  0, 0, -1],
  [ 0,  0, 1,  0],
  [ 0, -1, 0,  0],
  [ 1,  0, 0,  0],
]);

// 1. 验证 Clifford 关系: e1*e1 = e2*e2 = -I4 且 e1*e2 = -e2*e1
const e1sq = superCompose(e1, e1);
const e2sq = superCompose(e2, e2);
const e12  = superCompose(e1, e2);
const e21  = superCompose(e2, e1);
if (!eqScaled(e1sq.mat, I4, -1) || !eqScaled(e2sq.mat, I4, -1)) {
  throw new Error("Clifford square relation failed");
}
if (!eqScaled(e12.mat, e21.mat, -1)) {
  throw new Error("Clifford anticommutation failed");
}

// 2. 计算超迹 str(e1), str(e2), str(e1*e2)
const strE1  = superTrace(e1);
const strE2  = superTrace(e2);
const strE12 = superTrace(e12);

// 3. 验证超互换律: (e1 x e2) o (e2 x e1) = -(e1*e2) x (e2*e1)
const lhs = superCompose(
  superTensor(e1, e2), superTensor(e2, e1)
);
const rhs = superTensor(e12, e21);
if (!eqScaled(lhs.mat, rhs.mat, -1)) {
  throw new Error("Super-interchange law failed");
}
console.log("Verified Cl2:", { strE1, strE2, strE12 });
```

**数值结果**：程序断言全部通过，输出 `strE1 = 0`、`strE2 = 0`、`strE12 = 0`，且 $16 \times 16$ 张量矩阵逐项精确满足 $(e_1 \otimes e_2) \circ (e_2 \otimes e_1) = -(e_1 e_2) \otimes (e_2 e_1)$（全部 256 个矩阵元均因 $|e_2||e_2| = 1$ 而精确取反号）。

**(2)Haskell `ZipList` 的 `DayMonoid` 实例与 Day 卷积对称 / 左单位同构：**

下面依据定理 13.15 的存在类型编码实现 `DayMonoid ZipList`，并实现 `swapDay` 与 `elimLeft`（对应习题 13.5(1) 的对称同构与左单位消去同构）：

```haskell
{-# LANGUAGE GADTs #-}

newtype Identity a = Identity { runIdentity :: a }
  deriving (Show, Eq)

data Day f g c where
  Day :: f a -> g b -> (a -> b -> c) -> Day f g c

instance Functor (Day f g) where
  fmap k (Day fa gb h) = Day fa gb (\a b -> k (h a b))

class Functor f => DayMonoid f where
  dUnit :: Identity a -> f a
  dMult :: Day f f a -> f a

pureFromDay :: DayMonoid f => a -> f a
pureFromDay a = dUnit (Identity a)
apFromDay :: DayMonoid f => f (a -> b) -> f a -> f b
apFromDay ff fa = dMult (Day ff fa (\f a -> f a))

-- ZipList 的 DayMonoid 实例: 按位并行拉链合并
newtype ZipList a = ZipList { getZip :: [a] }
  deriving (Show, Eq)
instance Functor ZipList where
  fmap g (ZipList xs) = ZipList (map g xs)
instance DayMonoid ZipList where
  dUnit (Identity a) = ZipList (repeat a)
  dMult (Day (ZipList xs) (ZipList ys) h) =
    ZipList (zipWith h xs ys)

-- Day 卷积对称同构: 交换两因子并翻转结合函数参数次序
swapDay :: Day f g a -> Day g f a
swapDay (Day fa gb h) = Day gb fa (\b a -> h a b)

-- Day 卷积左单位消除 (及其逆左单位引入)
elimLeft :: Functor f => Day Identity f a -> f a
elimLeft (Day (Identity x) fb h) = fmap (h x) fb
introLeft :: f a -> Day Identity f a
introLeft fa = Day (Identity ()) fa (\_ a -> a)

-- 验证结果:
-- pureFromDay a == ZipList (repeat a)
-- apFromDay (ZipList fs) (ZipList xs) == ZipList (zipWith id fs xs)
-- apFromDay (ZipList [(+1), (*10), (+100)]) (ZipList [2, 3, 4])
--   == ZipList [3, 30, 104]
-- elimLeft (Day (Identity 10) (Just 5) (+)) == Just 15
-- elimLeft (swapDay (Day (Just 5) (Identity 10) (-)))
--   == Just (-5)
```

**等价性验证**：展开定义立得 `pureFromDay a = dUnit (Identity a) = ZipList (repeat a)`，且 `apFromDay (ZipList fs) (ZipList xs) = ZipList (zipWith id fs xs)`（即按位施加函数 `zipWith (\$)`），与标准按位拉链应用函子 `ZipList` 逐项完全一致；同时 `elimLeft (introLeft fa) = fmap id fa = fa` 与 `swapDay (swapDay d)` 在余端意义下均恒等。

## 第 14 章

**14.1.** 设 $R$ 为带乘法单位元 $1_R$ 的环，$\mathcal{T} = \mathbf{Mat}_R$ 的对象为自然数 $n \in \mathbb{N}$，态射 $A \colon n \to m$ 为 $R$ 上 $m \times n$ 矩阵，复合为矩阵乘法 $B \circ A \coloneqq BA$，恒等态射为 $n \times n$ 单位矩阵 $I_n$（当 $n=0$ 或 $m=0$ 时，存在唯一的空矩阵 $0_{m \times n}$）。

**第一步：验证 $\mathbf{Mat}_R$ 是 Lawvere 理论（定义 14.1）。**

构造对象恒等函子 $I \colon \mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}} \to \mathbf{Mat}_R$：在对象上令 $I(n) \coloneqq n$；对 $\mathbf{FinSet}_{\mathrm{sk}}$ 中映射 $\alpha \colon \mathbf{m} \to \mathbf{n}$（在 $\mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}}$ 中为态射 $\alpha^{\mathrm{op}} \colon n \to m$），定义 $m \times n$ 矩阵 $I(\alpha^{\mathrm{op}})$ 为

$$
\bigl(I(\alpha^{\mathrm{op}})\bigr)_{ij} \coloneqq
  \begin{cases}
    1_R, & \alpha(i) = j, \\
    0_R, & \alpha(i) \neq j
  \end{cases}
  \quad (1 \le i \le m,\; 1 \le j \le n).
$$

易验 $I(\mathrm{id}_{\mathbf{n}}^{\mathrm{op}}) = I_n$；对可复合映射 $\mathbf{k} \xrightarrow{\beta} \mathbf{m} \xrightarrow{\alpha} \mathbf{n}$，在 $\mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}}$ 中复合为 $(\alpha \circ \beta)^{\mathrm{op}} = \beta^{\mathrm{op}} \circ_{^{\mathrm{op}}} \alpha^{\mathrm{op}}$，而矩阵乘积逐元满足

$$
\begin{aligned}
\bigl(I(\beta^{\mathrm{op}})\, I(\alpha^{\mathrm{op}})\bigr)_{ij}
  &= \sum_{l=1}^{m} \delta_{\beta(i),\, l}\,\delta_{\alpha(l),\, j} \\
  &= \delta_{\alpha(\beta(i)),\, j} = \bigl(I((\alpha \circ \beta)^{\mathrm{op}})\bigr)_{ij},
\end{aligned}
$$

故 $I$ 为函子。进一步验证 $I$ 严格保持有限积：

- *终对象*：对任意 $k \in \mathbb{N}$，$\mathbf{Mat}_R(k, 0)$ 仅含唯一 $0 \times k$ 空矩阵 $0_{0 \times k}$，故 $0 = I(0)$ 是 $\mathbf{Mat}_R$ 的终对象。
- *$n$ 重积*：记 $\iota_j \colon \mathbf{1} \to \mathbf{n}$ 为 $1 \mapsto j$，则 $\pi_j \coloneqq I(\iota_j^{\mathrm{op}}) = e_j \colon n \to 1$ 是第 $j$ 位为 $1_R$、其余位为 $0_R$ 的 $1 \times n$ 行向量。对任意 $k \in \mathbb{N}$ 与 $n$ 条态射（即 $1 \times k$ 行向量）$v_1, \dots, v_n \colon k \to 1$，矩阵乘法 $e_j A$ 恰取出 $n \times k$ 矩阵 $A$ 的第 $j$ 行；因此满足 $\pi_j \circ A = v_j$（$\forall j = 1, \dots, n$）的态射 $A \colon k \to n$ 存在且唯一，恰是以 $v_1, \dots, v_n$ 为各行叠成的 $n \times k$ 矩阵。
- *二元积*：在 $\mathbf{FinSet}_{\mathrm{sk}}^{\mathrm{op}}$ 中 $m \times n = m + n$，余积注入的对偶经 $I$ 映为分块矩阵 $P_1 = [I_m \;\; 0_{m \times n}]$ 与 $P_2 = [0_{n \times m} \;\; I_n]$，将 $m \times k$ 与 $n \times k$ 矩阵上下拼接即得唯一诱导的 $(m+n) \times k$ 矩阵。

因此 $(\mathbf{Mat}_R, I)$ 是 Lawvere 理论。

**第二步：构造互逆等价 $\Phi \colon \mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set}) \rightleftarrows \mathbf{Mod}_R \colon \Psi$。**

*1. 构造 $\Phi \colon \mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set}) \to \mathbf{Mod}_R$。*
给定保有限积函子 $M \colon \mathbf{Mat}_R \to \mathbf{Set}$，取底集合 $X \coloneqq M(1)$。因 $M$ 保有限积，对每个 $n \in \mathbb{N}$ 典范映射

$$
\theta_n^M \coloneqq \langle M(\pi_1), \dots, M(\pi_n) \rangle \colon M(n) \xrightarrow{\;\cong\;} X^n
$$

为双射（$n=0$ 时 $M(0) \cong \{*\} = X^0$）。对任意 $m \times n$ 矩阵 $A$，定义传递映射

$$
\widetilde{M}(A) \coloneqq \theta_m^M \circ M(A) \circ (\theta_n^M)^{-1} \colon X^n \longrightarrow X^m.
$$

显然 $\widetilde{M}(BA) = \widetilde{M}(B) \circ \widetilde{M}(A)$、$\widetilde{M}(I_n) = \mathrm{id}_{X^n}$；若 $A$ 的各行为 $v_1, \dots, v_m \colon n \to 1$，由 $\pi_i \circ A = v_i$ 知 $\widetilde{M}(A)$ 的第 $i$ 个分量恰为 $\widetilde{M}(v_i)$，特别是 $\widetilde{M}(\pi_j)(x_1, \dots, x_n) = x_j$。

据此在 $X$ 上定义左 $R$-模运算：

- 零元 $0_X \coloneqq \widetilde{M}(0_{1 \times 0})(*) \in X$；
- 加法 $x + y \coloneqq \widetilde{M}([1_R \;\; 1_R])(x, y)$；
- 负元 $-x \coloneqq \widetilde{M}([-1_R])(x)$；
- 左数乘 $r \cdot x \coloneqq \widetilde{M}([r])(x)$（$r \in R$）。

利用 $\widetilde{M}$ 的函子性与逐行求值性质，逐条将左 $R$-模公理归约为矩阵恒等式：

1. *加法结合律与交换律*：
  
$$
\begin{aligned}
[1\; 1]\begin{pmatrix} 1 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}
    &= [1\; 1\; 1] \\
    &= [1\; 1]\begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 1 \end{pmatrix}, \\
    [1\; 1]\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}
    &= [1\; 1],
\end{aligned}
$$

  立刻给出 $(x+y)+z = x+(y+z)$ 与 $x+y = y+x$。
2. *零元与负元*：由 $0_{1 \times 1} = 0_{1 \times 0} \circ 0_{0 \times 1}$ 知 $\widetilde{M}([0_R])(x) = 0_X$，从而矩阵等式
  
$$
[1\; 1]\begin{pmatrix} 1 \\ 0 \end{pmatrix} = [1], \qquad
    [1\; 1]\begin{pmatrix} 1 \\ -1 \end{pmatrix} = [0]
$$

  给出 $x + 0_X = x$ 与 $x + (-x) = 0_X$。
3. *左 $R$-作用公理*：
  
$$
\begin{aligned}
[1_R] = I_1 &\implies 1_R \cdot x = x, \\
    [r][s] = [rs] &\implies r \cdot (s \cdot x) = (rs) \cdot x, \\
    [r][1\; 1] = [1\; 1]\begin{pmatrix} r & 0 \\ 0 & r \end{pmatrix}
      &\implies r \cdot (x+y) = r \cdot x + r \cdot y, \\
    [r+s] = [1\; 1]\begin{pmatrix} r \\ s \end{pmatrix}
      &\implies (r+s) \cdot x = r \cdot x + s \cdot x.
\end{aligned}
$$

由此 $\Phi(M) \coloneqq X$ 成为左 $R$-模。进一步对任意行矩阵 $v = [r_1, \dots, r_n]$ 对 $n$ 归纳：当 $n=0$ 为 $0_X$；当 $n=1$ 为 $r_1 \cdot x_1$；当 $n \ge 2$ 利用分解

$$
[r_1, \dots, r_n] = [1\; 1]
  \begin{pmatrix}
    r_1 & \dots & r_{n-1} & 0 \\
    0   & \dots & 0       & r_n
  \end{pmatrix}
$$

得 $\widetilde{M}(v)(x_1, \dots, x_n) = \sum_{j=1}^{n} r_j \cdot x_j$。故对任意 $m \times n$ 矩阵 $A = (a_{ij})$，必有显式公式

$$
\begin{aligned}
\widetilde{M}(A)(x_1, \dots, x_n)
  = \Bigl(\sum_{j=1}^{n} a_{1j} \cdot x_j,\; &\dots, \\
    \sum_{j=1}^{n} &a_{mj} \cdot x_j\Bigr).
\end{aligned}
$$

在态射上，对自然变换 $\tau \colon M \Rightarrow N$ 令 $\Phi(\tau) \coloneqq \tau_1 \colon M(1) \to N(1)$。由 $\tau$ 在 $\pi_1, \dots, \pi_n$ 上的自然性得 $\theta_n^N \circ \tau_n = (\tau_1)^n \circ \theta_n^M$；再由 $\tau$ 在 $[1\; 1]$ 与 $[r]$ 上的自然性即得 $\tau_1(x+y) = \tau_1(x)+\tau_1(y)$ 与 $\tau_1(r\cdot x) = r\cdot \tau_1(x)$，故 $\tau_1$ 为左 $R$-模同态。显然 $\Phi$ 保复合与恒等。

*2. 构造 $\Psi \colon \mathbf{Mod}_R \to \mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set})$。*
给定左 $R$-模 $X$，令 $\Psi(X)(n) \coloneqq X^n$（$X^0 = \{*\}$），对 $m \times n$ 矩阵 $A = (a_{ij})$ 定义

$$
\begin{aligned}
\Psi(X)(A)(x_1, \dots, x_n)
  \coloneqq \Bigl(\sum_{j=1}^{n} a_{1j} x_j,\; &\dots, \\
    \sum_{j=1}^{n} &a_{mj} x_j\Bigr)
\end{aligned}
$$

（空和取 $0_X$，$m=0$ 时为映至 $\{*\}$ 的唯一映射）。由左 $R$-模结合律与分配律，对 $B = (b_{il}) \colon m \to k$ 有

$$
\begin{aligned}
\sum_{l=1}^{m} b_{il}\Bigl(\sum_{j=1}^{n} a_{lj} x_j\Bigr)
  = \sum_{j=1}^{n}\Bigl(\sum_{l=1}^{m} b_{il} a_{lj}\Bigr) x_j,
\end{aligned}
$$

故 $\Psi(X)(BA) = \Psi(X)(B) \circ \Psi(X)(A)$ 且 $\Psi(X)(I_n) = \mathrm{id}_{X^n}$。又 $\Psi(X)(\pi_j)(x_1, \dots, x_n) = x_j$ 为标准积投影且 $\Psi(X)(0) = \{*\}$，故 $\Psi(X) \in \mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set})$。对左 $R$-模同态 $f \colon X \to Y$，令 $\Psi(f)_n \coloneqq f^n \colon X^n \to Y^n$，因 $f$ 保有限 $R$-线性组合而自然。

*3. 验证 $\Phi \circ \Psi \cong \mathrm{id}_{\mathbf{Mod}_R}$ 与 $\Psi \circ \Phi \cong \mathrm{id}_{\mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set})}$。*

- 对任意左 $R$-模 $X$，$\Phi(\Psi(X))$ 的底集为 $X^1 = X$，$\theta_n^{\Psi(X)} = \mathrm{id}_{X^n}$，诱导的加法、零元与左数乘与 $X$ 完全一致，且 $\Phi(\Psi(f)) = f$，故 $\Phi \circ \Psi = \mathrm{id}_{\mathbf{Mod}_R}$。
- 对任意 $M \in \mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set})$，上述矩阵求值公式说明双射族 $\theta_n^M \colon M(n) \xrightarrow{\cong} M(1)^n = (\Psi(\Phi(M)))(n)$ 满足
  
$$
\begin{aligned}
\theta_m^M \circ M(A)
    &= \widetilde{M}(A) \circ \theta_n^M \\
    &= \Psi(\Phi(M))(A) \circ \theta_n^M,
\end{aligned}
$$

  故 $\theta^M \colon M \xrightarrow{\cong} \Psi(\Phi(M))$ 为 $\mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set})$ 中的自然同构；且对任意 $\tau \colon M \Rightarrow N$ 有 $\theta_n^N \circ \tau_n = (\tau_1)^n \circ \theta_n^M = \Psi(\Phi(\tau))_n \circ \theta_n^M$，故 $\theta \colon \mathrm{id} \xrightarrow{\cong} \Psi \circ \Phi$ 关于 $M$ 自然。

综上，$\mathrm{FP}(\mathbf{Mat}_R, \mathbf{Set}) \simeq \mathbf{Mod}_R$。

**14.2.** 设 $(\mathcal{E}, \mathcal{M})$ 为范畴 $\mathcal{C}$ 上的正交分解系统（定义 14.9）。

**(1)证明 $\mathcal{E} \cap \mathcal{M} = \mathrm{Iso}(\mathcal{C})$。**
由定义 14.9 (1)，$\mathcal{E}$ 与 $\mathcal{M}$ 均包含全体同构，故 $\mathrm{Iso}(\mathcal{C}) \subseteq \mathcal{E} \cap \mathcal{M}$。反之，若 $f \colon A \to B$ 同时属于 $\mathcal{E}$ 与 $\mathcal{M}$，则由公理 (3) 有 $f \perp f$。考察交换方框 $f \circ \mathrm{id}_A = \mathrm{id}_B \circ f$：

```mermaid
flowchart LR
    n0_0["A"]
    n0_1["A"]
    n1_0["B"]
    n1_1["B"]
    n0_0 -->|"id_A"| n0_1
    n0_0 -->|"f"| n1_0
    n0_1 -->|"f"| n1_1
    n1_0 -->|"id_B"| n1_1
    n1_0 -.->|"∃!  g"| n0_1
```

由 $f \perp f$ 存在唯一对角态射 $g \colon B \to A$ 满足 $g \circ f = \mathrm{id}_A$ 且 $f \circ g = \mathrm{id}_B$，故 $f \in \mathrm{Iso}(\mathcal{C})$。

**(2)证明 $(\mathcal{E}, \mathcal{M})$-分解在唯一同构意义下唯一。**
设 $f = m_1 \circ e_1 = m_2 \circ e_2 \colon A \to B$，其中 $e_i \colon A \to I_i$ 属于 $\mathcal{E}$，$m_i \colon I_i \to B$ 属于 $\mathcal{M}$（$i = 1, 2$）。

- 在交换方框 $m_2 \circ e_2 = m_1 \circ e_1$ 中（左侧 $e_1 \in \mathcal{E}$，右侧 $m_2 \in \mathcal{M}$），由 $e_1 \perp m_2$ 存在**唯一**态射 $\varphi \colon I_1 \to I_2$ 满足 $\varphi \circ e_1 = e_2$ 与 $m_2 \circ \varphi = m_1$：
  
```mermaid
flowchart LR
    n0_0["A"]
    n0_1["I_2"]
    n1_0["I_1"]
    n1_1["B"]
    n0_0 -->|"e_2"| n0_1
    n0_0 -->|"e_1"| n1_0
    n0_1 -->|"m_2"| n1_1
    n1_0 -->|"m_1"| n1_1
    n1_0 -.->|"∃!  φ"| n0_1
```
- 对称地，在方框 $m_1 \circ e_1 = m_2 \circ e_2$ 中由 $e_2 \perp m_1$ 存在唯一态射 $\psi \colon I_2 \to I_1$ 满足 $\psi \circ e_2 = e_1$ 与 $m_1 \circ \psi = m_2$。
- 考察方框 $m_1 \circ e_1 = m_1 \circ e_1$（左侧 $e_1 \in \mathcal{E}$，右侧 $m_1 \in \mathcal{M}$）：复合态射 $\psi \circ \varphi$ 满足
  
$$
\begin{aligned}
(\psi \circ \varphi) \circ e_1 &= \psi \circ e_2 = e_1 = \mathrm{id}_{I_1} \circ e_1, \\
    m_1 \circ (\psi \circ \varphi) &= m_2 \circ \varphi = m_1 = m_1 \circ \mathrm{id}_{I_1}.
\end{aligned}
$$

  故 $\psi \circ \varphi$ 与 $\mathrm{id}_{I_1}$ 皆为该方框的对角提升；由 $e_1 \perp m_1$ 的唯一性得 $\psi \circ \varphi = \mathrm{id}_{I_1}$。完全对称地，由 $e_2 \perp m_2$ 得 $\varphi \circ \psi = \mathrm{id}_{I_2}$。

因此 $\varphi \colon I_1 \xrightarrow{\cong} I_2$ 是满足条件的唯一同构。

**(3)证明 $\mathcal{M}$ 对拉回封闭。**
先证引理：$\mathcal{M} = \mathcal{E}^\perp \coloneqq \{g \mid \forall e \in \mathcal{E},\; e \perp g\}$。公理 (3) 给出 $\mathcal{M} \subseteq \mathcal{E}^\perp$。反之，设 $g \colon X \to Y$ 属于 $\mathcal{E}^\perp$，按公理 (2) 分解为 $g = m \circ e$（$e \colon X \to Z$ 属 $\mathcal{E}$，$m \colon Z \to Y$ 属 $\mathcal{M}$）。对交换方框 $g \circ \mathrm{id}_X = m \circ e$，由 $e \perp g$ 得唯一 $d \colon Z \to X$ 使 $d \circ e = \mathrm{id}_X$ 且 $g \circ d = m$。此时在方框 $m \circ e = m \circ e$ 中，$e \circ d$ 与 $\mathrm{id}_Z$ 均满足 $(e \circ d) \circ e = e$ 与 $m \circ (e \circ d) = g \circ d = m$，故由 $e \perp m$ 的唯一性得 $e \circ d = \mathrm{id}_Z$，即 $e \in \mathrm{Iso}(\mathcal{C}) \subseteq \mathcal{M}$。由 $\mathcal{M}$ 对复合封闭得 $g = m \circ e \in \mathcal{M}$，引理证毕。

现设下图右侧方框为拉回且 $m \in \mathcal{M}$；对任意 $e \colon A \to B$ 属 $\mathcal{E}$ 与交换方框 $m' \circ u = v \circ e$，拼接得外层交换方框：

```mermaid
flowchart LR
    n0_0["A"]
    n0_1["P"]
    n0_2["X"]
    n1_0["B"]
    n1_1["W"]
    n1_2["Y"]
    n0_0 -->|"u"| n0_1
    n0_0 -->|"e"| n1_0
    n0_1 -->|"p_X"| n0_2
    n0_1 -->|"m'"| n1_1
    n0_2 -->|"m"| n1_2
    n1_0 -->|"v"| n1_1
    n1_0 -.->|"d"| n0_1
    n1_0 -.->|"k"| n0_2
    n1_1 -->|"g"| n1_2
```

由 $m \circ (p_X \circ u) = g \circ m' \circ u = (g \circ v) \circ e$ 与 $e \perp m$，存在唯一 $k \colon B \to X$ 使 $k \circ e = p_X \circ u$ 且 $m \circ k = g \circ v$。因为 $(P, m', p_X)$ 为拉回且 $g \circ v = m \circ k$，存在唯一 $d \colon B \to P$ 使 $m' \circ d = v$ 且 $p_X \circ d = k$。验证上三角 $d \circ e = u$：

$$
\begin{aligned}
m' \circ (d \circ e) &= v \circ e = m' \circ u, \\
  p_X \circ (d \circ e) &= k \circ e = p_X \circ u,
\end{aligned}
$$

由拉回的泛唯一性即得 $d \circ e = u$。再证 $d$ 的唯一性：若 $d' \colon B \to P$ 满足 $d' \circ e = u$ 且 $m' \circ d' = v$，则 $k' \coloneqq p_X \circ d'$ 满足 $k' \circ e = p_X \circ u$ 与 $m \circ k' = g \circ m' \circ d' = g \circ v$，由 $e \perp m$ 的唯一性必有 $p_X \circ d' = k = p_X \circ d$，配合 $m' \circ d' = v = m' \circ d$ 及拉回唯一性即得 $d' = d$。故对一切 $e \in \mathcal{E}$ 恒有 $e \perp m'$，即 $m' \in \mathcal{E}^\perp = \mathcal{M}$。

**14.3.** **第一部分：构造有限极限草图 $\mathcal{S}_{\mathbf{Pos}} = (\mathcal{A}, \mathcal{L}, \emptyset)$ 并证明 $\mathbf{Mod}(\mathcal{S}_{\mathbf{Pos}}, \mathbf{Set}) \simeq \mathbf{Pos}$。**

构造小范畴 $\mathcal{A}$：其对象集为 $\{P, P_2, R, K, A, T\}$（分别直观对应底集 $P$、积 $P \times P$、偏序关系子集 $R \subseteq P \times P$、核对 $R \times_{P_2} R$、对称交 $R \cap R^{\mathrm{op}}$ 与可复合对 $R \times_P R$），由以下生成态射与关系自由生成：

1. *二元积与关系嵌入数据*：态射 $\pi_1, \pi_2 \colon P_2 \to P$，$r_1, r_2 \colon R \to P$，$m, m^{\mathrm{op}} \colon R \to P_2$，满足关系
  
$$
\begin{aligned}
\pi_1 \circ m &= r_1, & \pi_2 \circ m &= r_2, \\
    \pi_1 \circ m^{\mathrm{op}} &= r_2, & \pi_2 \circ m^{\mathrm{op}} &= r_1.
\end{aligned}
$$

  在 $\mathcal{L}$ 中指定二元积锥 $(P_2,\; \pi_1, \pi_2)$。
2. *单射性（核对投影相等）*：态射 $k_1, k_2 \colon K \to R$，满足关系 $k_1 = k_2$（从而自动有 $m \circ k_1 = m \circ k_2$）。在 $\mathcal{L}$ 中指定拉回锥 $(K, k_1, k_2)$ 于余跨度 $R \xrightarrow{m} P_2 \xleftarrow{m} R$ 之上（等价地，可直接指定 $(R, \mathrm{id}_R, \mathrm{id}_R)$ 为 $(m, m)$ 的拉回锥）。
3. *自反性*：态射 $\rho \colon P \to R$，满足关系
  
$$
r_1 \circ \rho = \mathrm{id}_P, \qquad r_2 \circ \rho = \mathrm{id}_P.
$$
4. *反对称性*：态射 $a_1, a_2 \colon A \to R$，满足关系 $m \circ a_1 = m^{\mathrm{op}} \circ a_2$ 与
  
$$
r_1 \circ a_1 = r_2 \circ a_1.
$$

  在 $\mathcal{L}$ 中指定拉回锥 $(A, a_1, a_2)$ 于余跨度 $R \xrightarrow{m} P_2 \xleftarrow{m^{\mathrm{op}}} R$ 之上。
5. *传递性*：态射 $p_1, p_2 \colon T \to R$ 与 $c \colon T \to R$，满足关系 $r_2 \circ p_1 = r_1 \circ p_2$ 与
  
$$
r_1 \circ c = r_1 \circ p_1, \qquad r_2 \circ c = r_2 \circ p_2.
$$

  在 $\mathcal{L}$ 中指定拉回锥 $(T, p_1, p_2)$ 于余跨度 $R \xrightarrow{r_2} P \xleftarrow{r_1} R$ 之上。

**验证 $\mathbf{Mod}(\mathcal{S}_{\mathbf{Pos}}, \mathbf{Set}) \simeq \mathbf{Pos}$：**
设 $M \colon \mathcal{A} \to \mathbf{Set}$ 为 $\mathcal{S}_{\mathbf{Pos}}$-模型，记 $X \coloneqq M(P)$。

- 因 $M$ 将 $(P_2, \pi_1, \pi_2)$ 映为积，故 $M(P_2) \cong X \times X$，且在此认同下 $M(m) = \langle M(r_1), M(r_2) \rangle$、$M(m^{\mathrm{op}}) = \langle M(r_2), M(r_1) \rangle$。
- 因 $(M(K), M(k_1), M(k_2))$ 为 $M(m)$ 沿自身的拉回（即 $M(m)$ 的核对），集合上 $M(K) \cong \{(u, v) \in M(R)^2 \mid M(m)(u) = M(m)(v)\}$；关系 $k_1 = k_2$ 给出 $M(k_1) = M(k_2)$，即 $M(m)(u) = M(m)(v) \implies u = v$，故 $M(m)$ 为单射。于是可定义二元关系
  
$$
x \le_M y \iff (x, y) \in \operatorname{im}(M(m)) \subseteq X \times X.
$$
- *自反性*：对任意 $x \in X$，$M(m)(M(\rho)(x)) = (x, x)$，故 $x \le_M x$。
- *反对称性*：拉回 $M(A) \cong \{(u, v) \in M(R)^2 \mid M(m)(u) = M(m^{\mathrm{op}})(v)\}$ 精确双射于 $\{(x, y) \in X^2 \mid x \le_M y \text{ 且 } y \le_M x\}$；关系 $r_1 \circ a_1 = r_2 \circ a_1$ 迫使任意此类 $(x, y)$ 满足 $x = y$。
- *传递性*：拉回 $M(T)$ 双射于 $\{(x, y, z) \in X^3 \mid x \le_M y \text{ 且 } y \le_M z\}$；对每组 $(x, y, z)$，像 $M(c)(u, v) \in M(R)$ 在 $M(m)$ 下映为 $(x, z)$，故 $x \le_M z$。

由此 $F(M) \coloneqq (M(P), \le_M)$ 为偏序集。对任意模型态射（自然变换）$\alpha \colon M \Rightarrow N$，$\alpha_R$ 的存在与自然性蕴含 $(x, y) \in \operatorname{im}(M(m)) \implies (\alpha_P(x), \alpha_P(y)) \in \operatorname{im}(N(m))$，故 $F(\alpha) \coloneqq \alpha_P$ 保序。

反之，任意偏序集 $(X, \le)$ 显然给出模型 $M_X$（取 $M_X(P) = X$，$M_X(R) = \{(x, y) \mid x \le y\}$，$M_X(\rho)(x) = (x, x)$，$M_X(c)((x, y), (y, z)) = (x, z)$，各拉回取标准集合拉回），使 $F(M_X) = (X, \le)$，故 $F$ 本质满。对任意保序映射 $f \colon F(M) \to F(N)$，因 $N(m)$ 单射，存在唯一 $\alpha_R \colon M(R) \to N(R)$ 与 $f \times f$ 兼容，进而由积与拉回泛性质唯一决定 $\alpha_{P_2}, \alpha_K, \alpha_A, \alpha_T$，并借助 $N(m)$ 单射性自动与 $\rho, c$ 交换；故 $F$ 全忠实，从而 $\mathbf{Mod}(\mathcal{S}_{\mathbf{Pos}}, \mathbf{Set}) \simeq \mathbf{Pos}$。

**第二部分：为何 $\mathbf{Pos}$ 不能被任何单类 Lawvere 理论刻画？**

我们给出两个层面的严格证明（前者完全不依赖遗忘函子的选取，排除了任意抽象等价 $\mathbf{Pos} \simeq \mathbf{Mod}(\mathcal{T}, \mathbf{Set})$ 的可能）：

1. *本质范畴障碍（$\mathbf{Pos}$ 不是正则范畴）*：对任意 Lawvere 理论 $\mathcal{T}$，由定理 14.3，$\mathbf{Mod}(\mathcal{T}, \mathbf{Set}) \simeq \mathbf{Set}^{T_{\mathcal{T}}}$。遗忘函子 $U_{\mathcal{T}}$ 创造所有极限及 $U_{\mathcal{T}}$-分裂余等化子：一方面，在 $\mathbf{Set}$ 中每个满射 $q$ 皆有截面 $s$，从而 $q$ 是其核对的绝对分裂余等化子（取 $t(a) = (a, s(q(a)))$），故底层满射必为正则满态射；反之，若 $q \colon M \to N$ 是 $(u, v)$ 的余等化子，则集合论像 $\operatorname{im}(U_{\mathcal{T}} q) \subseteq U_{\mathcal{T}} N$ 对所有 $\mathcal{T}$-运算封闭，构成子模型分解 $M \xrightarrow{\bar{q}} I \xrightarrow{\iota} N$（$\iota$ 为单态射），由 $\iota \circ \bar{q} \circ u = \iota \circ \bar{q} \circ v$ 得 $\bar{q} \circ u = \bar{q} \circ v$，余等化子泛性质给出 $r \colon N \to I$ 使 $r \circ q = \bar{q}$，从而 $\iota \circ r = \mathrm{id}_N$ 迫使单态射 $\iota$ 为同构，即 $U_{\mathcal{T}} q$ 必为满射。因此 $\mathbf{Mod}(\mathcal{T})$ 中态射为正则满态射当且仅当底层映射为满射。因 $\mathbf{Set}$ 中满射对拉回稳定，故任意 $\mathbf{Mod}(\mathcal{T})$ 必为**正则范畴**（表 14.1）。

  然而 $\mathbf{Pos}$ 中正则满态射**不对拉回稳定**。取四元偏序集
  
$$
X \coloneqq \{a_0 < a_1\} \amalg \{b_0 < b_1\}
$$

  与三元链 $Y \coloneqq \{0 < 1 < 2\}$，定义保序满射 $e \colon X \to Y$ 为 $e(a_0)=0,\; e(a_1)=e(b_0)=1,\; e(b_1)=2$。易验 $e$ 是 $f, g \colon \{*\} \rightrightarrows X$（$f(*)=a_1, g(*)=b_0$）在 $\mathbf{Pos}$ 中的余等化子（若保序映射 $h \colon X \to W$ 满足 $h(a_1)=h(b_0)$，由传递性有 $h(a_0) \le h(a_1) = h(b_0) \le h(b_1)$，故 $h$ 唯一穿过 $e$ 分解），因此 $e$ 是正则满态射。将 $e$ 沿子偏序集包含 $i \colon Z \coloneqq \{0 < 2\} \hookrightarrow Y$ 拉回，得
  
$$
P = Z \times_Y X = \{(0, a_0),\; (2, b_1)\}.
$$

  因 $X$ 中 $a_0 \not\le b_1$，故 $P$ 上诱导偏序为**离散偏序**，拉回态射 $e' \colon P \to Z$ 是双射（特别地是单态射）却非序同构。在任意范畴中，若态射 $e'$ 既是某对 $(u, v)$ 的余等化子又是单态射，则 $e'u = e'v \implies u = v$，迫使 $e'$ 与 $\mathrm{id}_P$ 同构；故 $e'$ **不是正则满态射**。于是 $\mathbf{Pos}$ 非正则范畴，不可能等价于任何 $\mathbf{Mod}(\mathcal{T}, \mathbf{Set})$。
2. *具体遗忘函子与结构障碍*：标准遗忘函子 $U \colon \mathbf{Pos} \to \mathbf{Set}$ 不反射同构（离散二元集 $\{0, 1\} \to \{0 < 1\}$ 底层双射却非序同构），而定理 14.3 证明了任意 Lawvere 模型的遗忘函子 $U_{\mathcal{T}}$ 必反射同构。直觉上，偏序 $\le$ 是**关系**而非全定义代数运算 $P^n \to P$，必须借助拉回表达子对象 $R \hookrightarrow P \times P$，故需升格至 FL-草图。

**14.4.** 设 $\mathcal{C}$ 为正则范畴。由定理 14.12，$(\mathrm{RegEpi}, \mathrm{Mono})$ 是 $\mathcal{C}$ 上的正交分解系统（OFS）。

**(1)证明 $f \in \mathrm{Iso}(\mathcal{C}) \iff f \in \mathrm{RegEpi} \cap \mathrm{Mono}$。**
直接将习题 14.2 (1) 应用于 OFS $(\mathrm{RegEpi}, \mathrm{Mono})$ 即得 $\mathrm{RegEpi} \cap \mathrm{Mono} = \mathrm{Iso}(\mathcal{C})$。亦可自包含地显式检验两方向：

- （$\Rightarrow$）若 $f \colon A \to B$ 为同构（逆为 $f^{-1}$），则 $f$ 显然为单态射；又对任意 $h \colon A \to C$，$h \circ f^{-1}$ 是唯一满足 $(h \circ f^{-1}) \circ f = h$ 的态射，故 $f$ 是 $(\mathrm{id}_A, \mathrm{id}_A)$ 的余等化子，即正则满态射。
- （$\Leftarrow$）若 $f \in \mathrm{RegEpi} \cap \mathrm{Mono}$，由定理 14.12 的正交性有 $f \perp f$，对交换方框 $f \circ \mathrm{id}_A = \mathrm{id}_B \circ f$ 取唯一对角提升 $g \colon B \to A$，即得 $g \circ f = \mathrm{id}_A$ 且 $f \circ g = \mathrm{id}_B$，故 $f$ 为同构。

**(2)证明 $\mathrm{RegEpi} = {}^\perp\mathrm{Mono}$。**

- *包含 $\mathrm{RegEpi} \subseteq {}^\perp\mathrm{Mono}$*：由定理 14.12，$(\mathrm{RegEpi}, \mathrm{Mono})$ 为 OFS，故对一切 $e \in \mathrm{RegEpi}$ 与 $m \in \mathrm{Mono}$ 恒有 $e \perp m$，即 $\mathrm{RegEpi} \subseteq {}^\perp\mathrm{Mono}$。
- *包含 ${}^\perp\mathrm{Mono} \subseteq \mathrm{RegEpi}$*：任取 $f \colon A \to B$ 满足 $f \in {}^\perp\mathrm{Mono}$。由定理 14.12，作像分解 $f = m \circ e$，其中 $e \colon A \twoheadrightarrow I$ 为正则满态射，$m \colon I \hookrightarrow B$ 为单态射。考察交换方框 $m \circ e = \mathrm{id}_B \circ f$：
  
```mermaid
flowchart LR
    n0_0["A"]
    n0_1["I"]
    n1_0["B"]
    n1_1["B"]
    n0_0 -->|"e"| n0_1
    n0_0 -->|"f"| n1_0
    n0_1 -->|"m"| n1_1
    n1_0 -->|"id_B"| n1_1
    n1_0 -.->|"∃!  d"| n0_1
```

  因 $f \in {}^\perp\mathrm{Mono}$ 且 $m \in \mathrm{Mono}$，由 $f \perp m$ 得唯一对角态射 $d \colon B \to I$ 满足 $d \circ f = e$ 与 $m \circ d = \mathrm{id}_B$。此时
  
$$
m \circ (d \circ m) = (m \circ d) \circ m = \mathrm{id}_B \circ m = m \circ \mathrm{id}_I;
$$

  因 $m$ 为单态射，左消去 $m$ 得 $d \circ m = \mathrm{id}_I$（也可由 $m \circ d = \mathrm{id}_B$ 推出 $m$ 为分裂满态射从而正则满，再由 (1) 直接得 $m$ 为同构）。于是 $m \in \mathrm{Iso}(\mathcal{C})$。若 $e$ 是平行对 $(u, v)$ 的余等化子，则与同构复合得到的 $f = m \circ e$ 同样是 $(u, v)$ 的余等化子，故 $f \in \mathrm{RegEpi}$。

（注：这一证明实际上正是任意 OFS 满足 $\mathcal{E} = {}^\perp\mathcal{M}$ 的特例；且可见在正则范畴中，条件 $f \in {}^\perp\mathrm{Mono}$ 已自动蕴含 $f \in \mathrm{RegEpi} \subseteq \mathrm{Epi}$。）

**14.5.** **(1)可数无穷积与过滤余极限不交换的反例。**

取可数离散索引集 $\mathcal{I} = \mathbb{N}$、有向偏序集 $\mathcal{J} = (\mathbb{N}, \le)$，定义函子 $D \colon \mathcal{I} \times \mathcal{J} \to \mathbf{Set}$ 为

$$
D(i, j) \coloneqq
  \begin{cases}
    \{*\}, & i \le j, \\
    \emptyset, & i > j,
  \end{cases}
$$

对 $j \le j'$，过渡映射 $D(i, j) \to D(i, j')$ 取唯一映射（$\emptyset \to \emptyset$、$\emptyset \to \{*\}$ 或 $\mathrm{id}_{\{*\}}$），显然满足函子性。分别计算两端：

- *先无穷积，后过滤余极限*：对每个固定 $j \in \mathbb{N}$，取 $i = j + 1 > j$ 则有 $D(j+1, j) = \emptyset$，故乘积 $\prod_{i \in \mathbb{N}} D(i, j) = \emptyset$。因此
  
$$
\operatorname{colim}_{j \in \mathbb{N}} \prod_{i \in \mathbb{N}} D(i, j) = \operatorname{colim}_{j \in \mathbb{N}} \emptyset = \emptyset.
$$
- *先过滤余极限，后无穷积*：对每个固定 $i \in \mathbb{N}$，只要 $j \ge i$ 恒有 $D(i, j) = \{*\}$ 且过渡映射为恒等，故 $\operatorname{colim}_{j \in \mathbb{N}} D(i, j) \cong \{*\}$。因此
  
$$
\prod_{i \in \mathbb{N}} \operatorname{colim}_{j \in \mathbb{N}} D(i, j) \cong \prod_{i \in \mathbb{N}} \{*\} \cong \{*\}.
$$

因 $|\emptyset| = 0 \neq 1 = |\{*\}|$，故 $\operatorname{colim}_{j} \prod_{i} D(i, j) \not\cong \prod_{i} \operatorname{colim}_{j} D(i, j)$（若偏好非空集合反例，可取 $D(i, j) = \{0, 1\}$（$i \le j$）与 $\{0\}$（$i > j$），过渡为包含映射；则左端为最终全零的二进制序列集、基数 $\aleph_0$，右端为 $\{0, 1\}^{\mathbb{N}}$、基数 $2^{\aleph_0} > \aleph_0$，亦严格不同构）。

**(2)刻画 $\mathbf{Grp}$ 中的有限可表示对象。**

先建立基础引理：**遗忘函子 $U \colon \mathbf{Grp} \to \mathbf{Set}$ 创造并保持一切过滤余极限。**设 $D \colon \mathcal{J} \to \mathbf{Grp}$ 为过滤图表，在 $\mathbf{Set}$ 中取 $C \coloneqq \operatorname{colim}_{j \in \mathcal{J}} U(D_j)$ 及余极限注入 $\iota_j \colon U(D_j) \to C$。由定理 14.15，有限积与过滤余极限在 $\mathbf{Set}$ 中可交换，故 $C \times C \cong \operatorname{colim}_j (U(D_j) \times U(D_j))$ 且 $1 \cong \operatorname{colim}_j 1$。各 $D_j$ 的群乘法、逆元与单位元由此唯一诱导 $C$ 上的群运算，使每条 $\iota_j$ 成为群同态；任意有限个元素的群公理检验可在过滤指标的某个公共对象 $D_k$ 中完成，泛性质亦直接继承自 $\mathbf{Set}$。

现分两方向证明等价性：

*方向一（$\Leftarrow$）：若 $G$ 有限表示，则 $G$ 是 $\aleph_0$-可表示对象。*

1. *有限生成自由群 $F_n = F(\mathbf{n})$ 是 $\aleph_0$-可表示的*：对任意过滤图表 $D \colon \mathcal{J} \to \mathbf{Grp}$，利用伴随 $F \dashv U$、$U$ 保过滤余极限及定理 14.15（有限积与过滤余极限交换），得典范双射
  
$$
\begin{aligned}
\mathbf{Grp}\bigl(F_n,\; \operatorname{colim}_j D_j\bigr)
    &\cong \mathbf{Set}\bigl(\mathbf{n},\; U(\operatorname{colim}_j D_j)\bigr) \\
    &\cong \bigl(\operatorname{colim}_j U(D_j)\bigr)^n
     \cong \operatorname{colim}_j \bigl(U(D_j)^n\bigr) \\
    &\cong \operatorname{colim}_j \mathbf{Grp}(F_n, D_j).
\end{aligned}
$$
2. *一般有限表示群 $G = \langle x_1, \dots, x_n \mid r_1 = 1, \dots, r_m = 1 \rangle$*：令 $F_m = F(\{y_1, \dots, y_m\})$，定义群同态 $\alpha, \beta \colon F_m \rightrightarrows F_n$ 为 $\alpha(y_k) = r_k$、$\beta(y_k) = 1$。对任意群 $H$，同态 $\varphi \colon F_n \to H$ 满足 $\varphi \circ \alpha = \varphi \circ \beta$ 当且仅当 $\varphi(r_k) = 1_H$（$\forall k$），当且仅当 $\varphi$ 唯一穿过 $q \colon F_n \twoheadrightarrow F_n / \langle\!\langle r_1, \dots, r_m \rangle\!\rangle \cong G$ 分解；故 $G$ 是 $(\alpha, \beta)$ 在 $\mathbf{Grp}$ 中的余等化子。因为 $\mathbf{Grp}(-, H)$ 将余极限变为 $\mathbf{Set}$ 中极限，结合定理 14.15（等化子与过滤余极限交换）得
  
$$
\begin{aligned}
\mathbf{Grp}\bigl(G,\; &\operatorname{colim}_j D_j\bigr) \\
    &\cong \mathrm{Eq}\bigl(\mathbf{Grp}(F_n, \operatorname{colim}_j D_j)
          \rightrightarrows \mathbf{Grp}(F_m, \operatorname{colim}_j D_j)\bigr) \\
    &\cong \mathrm{Eq}\bigl(\operatorname{colim}_j \mathbf{Grp}(F_n, D_j)
          \rightrightarrows \operatorname{colim}_j \mathbf{Grp}(F_m, D_j)\bigr) \\
    &\cong \operatorname{colim}_j \mathrm{Eq}\bigl(\mathbf{Grp}(F_n, D_j)
          \rightrightarrows \mathbf{Grp}(F_m, D_j)\bigr) \\
    &\cong \operatorname{colim}_j \mathbf{Grp}(G, D_j).
\end{aligned}
$$

  该复合双射与典范比较映射一致，故 $\mathbf{Grp}(G, -)$ 保持所有过滤余极限，即 $G$ 有限可表示。

*方向二（$\Rightarrow$）：若 $G$ 是 $\aleph_0$-可表示对象，则 $G$ 有限生成且有限关系。*

1. *$G$ 有限生成*：令 $\mathcal{I}$ 为 $G$ 的全体有限生成子群按包含关系构成的有向偏序集（非空因 $\{1\} \in \mathcal{I}$；对 $H_1, H_2 \in \mathcal{I}$ 有 $\langle H_1 \cup H_2 \rangle \in \mathcal{I}$）。因 $U$ 创造过滤余极限且任意 $g \in G$ 属 $\langle g \rangle \in \mathcal{I}$，故 $G = \operatorname{colim}_{H \in \mathcal{I}} H$。由 $G$ 的 $\aleph_0$-可表示性，
  
$$
\mathbf{Grp}(G, G) \cong \operatorname{colim}_{H \in \mathcal{I}} \mathbf{Grp}(G, H),
$$

  于是 $\mathrm{id}_G$ 必穿过某个包含 $\iota_H \colon H \hookrightarrow G$ 分解，即存在 $s \colon G \to H$ 使 $\iota_H \circ s = \mathrm{id}_G$。从而 $\iota_H$ 满射，$G = H$ 有限生成。
2. *$G$ 有限关系*：取有限生成集 $\{g_1, \dots, g_n\}$ 及满同态 $\pi \colon F_n \twoheadrightarrow G$（$x_k \mapsto g_k$），记正规子群 $N \coloneqq \operatorname{ker}(\pi)$，故 $G \cong F_n / N$。令 $\mathcal{K}$ 为 $N$ 的全体**有限子集** $R \subseteq N$ 按包含构成的有向偏序集；对每个 $R \in \mathcal{K}$，记其在 $F_n$ 中的正规闭包为 $N_R \coloneqq \langle\!\langle R \rangle\!\rangle_{F_n}$，商群为 $G_R \coloneqq F_n / N_R$，并配典范满同态 $\pi_R \colon F_n \twoheadrightarrow G_R$、$q_{R, R'} \colon G_R \twoheadrightarrow G_{R'}$（$R \subseteq R'$）及 $q_R \colon G_R \twoheadrightarrow F_n / N \cong G$。

  先验证 $\operatorname{colim}_{R \in \mathcal{K}} G_R \cong G$：诱导同态 $\psi \colon \operatorname{colim}_R G_R \to G$ 显然满射；若 $w_1 N_{R_1}$ 与 $w_2 N_{R_2}$ 映为 $G$ 中同元，则 $w_1^{-1} w_2 \in N$，取有限集 $R \coloneqq R_1 \cup R_2 \cup \{w_1^{-1} w_2\} \in \mathcal{K}$ 即有 $w_1 N_R = w_2 N_R$，故二者在过滤余极限中相等，即 $\psi$ 单射，从而 $\psi$ 为群同构。

  再由 $G$ 的 $\aleph_0$-可表示性，$\mathrm{id}_G \in \mathbf{Grp}(G, \operatorname{colim}_R G_R) \cong \operatorname{colim}_R \mathbf{Grp}(G, G_R)$ 必穿过某个有限子集 $R_0 \in \mathcal{K}$ 分解：存在同态 $\sigma \colon G \to G_{R_0}$ 满足 $q_{R_0} \circ \sigma = \mathrm{id}_G$。对每个生成元 $x_k$（$1 \le k \le n$），在 $F_n$ 中选取代表字 $w_k$ 使 $\sigma(\pi(x_k)) = \pi_{R_0}(w_k)$；则
  
$$
\pi(w_k) = q_{R_0}(\pi_{R_0}(w_k)) = q_{R_0}(\sigma(\pi(x_k))) = \pi(x_k),
$$

  故 $x_k^{-1} w_k \in \operatorname{ker}(\pi) = N$。扩大为仍有限的子集
  
$$
R_1 \coloneqq R_0 \cup \{x_1^{-1} w_1, \dots, x_n^{-1} w_n\} \subseteq N,
$$

  并令 $\sigma_1 \coloneqq q_{R_0, R_1} \circ \sigma \colon G \to G_{R_1}$。一方面 $q_{R_1} \circ \sigma_1 = q_{R_0} \circ \sigma = \mathrm{id}_G$；另一方面，因 $x_k^{-1} w_k \in N_{R_1}$，对每个生成元 $\pi_{R_1}(x_k)$ 均有
  
$$
\begin{aligned}
(\sigma_1 \circ q_{R_1})(\pi_{R_1}(x_k))
    &= q_{R_0, R_1}(\pi_{R_0}(w_k)) \\
    &= \pi_{R_1}(w_k) = \pi_{R_1}(x_k).
\end{aligned}
$$

  因 $\{\pi_{R_1}(x_1), \dots, \pi_{R_1}(x_n)\}$ 生成 $G_{R_1}$，故 $\sigma_1 \circ q_{R_1} = \mathrm{id}_{G_{R_1}}$，从而 $q_{R_1} \colon G_{R_1} \xrightarrow{\cong} G$ 为同构。于是 $G \cong F_n / \langle\!\langle R_1 \rangle\!\rangle_{F_n}$ 恰由有限生成元 $\{x_1, \dots, x_n\}$ 与有限关系集 $R_1$ 表示。

**14.6.** **(1)Haskell 算畴对称群作用、等变律与三层嫁接结合律测试：**

为严格表出对称算畴 $\mathcal{O}(n)$ 中的局部槽位编号 $0, \dots, n-1$，我们在本章 `OpTree` 基础上封装带显式元数的 `OpElem`，并实现自动偏移槽位的算畴复合 `gammaOp`、逆置换 `invPerm`、对称群右作用 `actPerm`（将槽位 $i$ 映为 $p^{-1}(i)$，从而满足 $(t \cdot p) \cdot q = t \cdot (p \circ q)$）、块置换 `blockPerm` 与直和置换 `sumPerm`。代数中引入非交换减法 `Sub` 以显式区分输入顺序：

```haskell
-- 复用第 14 章 OpTree, gamma, mapTree, evalAlg
data OpTree op a = Slot a | Node op [OpTree op a]
  deriving (Show, Eq)

gamma :: OpTree op Int -> [OpTree op a] -> OpTree op a
gamma (Slot i)    fs = fs !! i
gamma (Node o ts) fs = Node o (map (`gamma` fs) ts)

mapTree :: (a -> b) -> OpTree op a -> OpTree op b
mapTree h (Slot x)    = Slot (h x)
mapTree h (Node o ts) = Node o (map (mapTree h) ts)

evalAlg :: (op -> [v] -> v) -> OpTree op v -> v
evalAlg _   (Slot v)    = v
evalAlg alg (Node o ts) = alg o (map (evalAlg alg) ts)

-- 带显式元数 n 的算畴元素 (局部槽位为 0..n-1)
data OpElem op = OpElem
  { arity :: Int
  , tree  :: OpTree op Int
  } deriving (Show, Eq)

-- 标准算畴复合: 按各子树元数累加平移槽位后嫁接
gammaOp :: OpElem op -> [OpElem op] -> OpElem op
gammaOp g fs =
  let offs = scanl (+) 0 (map arity fs)
      sh o f = mapTree (+ o) (tree f)
      shifted = zipWith sh offs fs
  in OpElem (sum (map arity fs)) (gamma (tree g) shifted)

-- 对称群 Sn 的逆置换、置换复合 (q o p) 与右作用
invPerm :: [Int] -> [Int]
invPerm p =
  let idx = [0 .. length p - 1]
  in [i | j <- idx, i <- idx, p !! i == j]

compPerm :: [Int] -> [Int] -> [Int]
compPerm q p = map (q !!) p

actPerm :: [Int] -> OpElem op -> OpElem op
actPerm p (OpElem n t) = OpElem n (mapTree (invPerm p !!) t)

-- 外层置换诱导的块置换与内层置换直和
blockPerm :: [Int] -> [Int] -> [Int]
blockPerm p ns =
  let offs = scanl (+) 0 ns
      blk i = [offs !! i .. offs !! i + ns !! i - 1]
  in invPerm (concatMap blk (invPerm p))

sumPerm :: [[Int]] -> [Int]
sumPerm qs =
  let offs = scanl (+) 0 (map length qs)
  in concat (zipWith (\o q -> map (+ o) q) offs qs)

-- 含非交换减法 Sub 的算术代数
data Arith = Add | Sub | Mul deriving (Show, Eq)

arithAlg :: Arith -> [Int] -> Int
arithAlg Add xs     = sum xs
arithAlg Mul xs     = product xs
arithAlg Sub []     = 0
arithAlg Sub (x:xs) = foldl (-) x xs

evalElem :: (op -> [v] -> v) -> [v] -> OpElem op -> v
evalElem alg vs e = evalAlg alg (mapTree (vs !!) (tree e))

-- 三层算畴树结合律与求值一致性性质测试
propAssoc :: [Int] -> OpElem Arith -> [OpElem Arith]
          -> [[OpElem Arith]] -> Bool
propAssoc vs h gs fss =
  let lhs = gammaOp (gammaOp h gs) (concat fss)
      rhs = gammaOp h (zipWith gammaOp gs fss)
  in lhs == rhs
     && evalElem arithAlg vs lhs == evalElem arithAlg vs rhs

runTests :: (Bool, Bool, Bool, Bool)
runTests =
  let h   = OpElem 2 (Node Sub [Slot 0, Slot 1])
      g0  = OpElem 2 (Node Add [Slot 0, Slot 1])
      g1  = OpElem 2 (Node Mul [Slot 0, Slot 1])
      f00 = OpElem 2 (Node Sub [Slot 0, Slot 1])
      f01 = OpElem 1 (Slot 0)
      f10 = OpElem 1 (Slot 0)
      f11 = OpElem 2 (Node Add [Slot 0, Slot 1])
      vs  = [9, 2, 5, 3, 4, 6]
      okAssoc = propAssoc vs h [g0, g1] [[f00, f01], [f10, f11]]
      -- 检验 S3 非交换右作用律及非对合 3-轮换等变律 (元数 1,2,3)
      t3 = OpElem 3 (Node Sub [Slot 0, Node Add [Slot 1, Slot 2]])
      p3 = [1, 2, 0]; q3 = [0, 2, 1]
      okAct = actPerm q3 (actPerm p3 t3)
              == actPerm (compPerm p3 q3) t3
      fs = [f01, f00, t3]
      ns = map arity fs
      chkOut p =
        let bp = blockPerm p ns
            fsP = map (fs !!) (invPerm p)
        in gammaOp (actPerm p t3) fs
           == actPerm bp (gammaOp t3 fsP)
      okOut = chkOut [1, 2, 0] && chkOut [2, 0, 1]
      qs = [[0], [1, 0], [1, 2, 0]]
      okIn = gammaOp t3 (zipWith actPerm qs fs)
             == actPerm (sumPerm qs) (gammaOp t3 fs)
  in (okAssoc, okAct, okOut, okIn)
```

**结果分析**：`runTests` 返回 `(True, True, True, True)`；三层树两种嫁接次序得到完全相同的 6 元语法树，在 `[9, 2, 5, 3, 4, 6]` 上均求得 $((9-2)+5) - 3 \cdot (4+6) = -18$。

**(2)TypeScript 正则像分解、唯一对角提升与嵌套链过滤余极限实验：**

对有限映射链 $X_n = \{0, \dots, n\}$，过渡尾映射定义为 $t_n(x) = x - 2$（$x \ge 2$）与 $t_n(x) = x$（$x < 2$）。在无穷链 $X_0 \to X_1 \to \cdots$ 中，每个 $x \in X_n$ 经 $\lfloor x/2 \rfloor$ 步必折叠至 $x \bmod 2 \in \{0, 1\}$，故过滤余极限 $\operatorname{colim}_{n \in \mathbb{N}} X_n \cong \{[0], [1]\} \cong \mathbb{Z}/2\mathbb{Z}$。在有限截断 $n = 0, \dots, N$ 中，于末层 $X_N$ 附加尾折叠映射 $X_N \to X_N$ 以模拟后续无穷链：

```typescript
// 直接复用第 14 章的 FinMap, imageFactorize, diagonalLift
// 以及 filteredColimit 函数与 Edge 类型
const tabMap = (tab: number[], cod: number): FinMap => ({
  dom: tab.length, cod, fn: (i) => tab[i]
});

// 1. 正则像分解 f: 6 -> 5 与正交提升唯一性验证
const f = tabMap([2, 4, 2, 0, 4, 2], 5);
const { epi, mono } = imageFactorize(f);
// epi: 6 ->> 3 ([0,1,0,2,1,0]), mono: 3 >-> 5 ([2,4,0])
for (let a = 0; a < f.dom; a++) {
  if (mono.fn(epi.fn(a)) !== f.fn(a)) throw new Error("Fact err");
}

// 构造交换方框 mPrime o u = v o epi (mPrime: 4 >-> 6 单射)
const mPrime = tabMap([1, 3, 5, 0], 6);
const u = tabMap([2, 0, 2, 3, 0, 2], 4);
const v = tabMap([5, 1, 0], 6);
for (let a = 0; a < epi.dom; a++) {
  if (mPrime.fn(u.fn(a)) !== v.fn(epi.fn(a))) {
    throw new Error("Square not commutative");
  }
}
const d = diagonalLift(epi, mPrime, u, v);
// 穷举全部 64 个映射 3 -> 4, 验证 d = [2, 0, 3] 严格唯一
let liftCount = 0;
for (let d0 = 0; d0 < 4; d0++) {
  for (let d1 = 0; d1 < 4; d1++) {
    for (let d2 = 0; d2 < 4; d2++) {
      const cand = [d0, d1, d2];
      let ok = true;
      for (let a = 0; a < epi.dom; a++) {
        if (cand[epi.fn(a)] !== u.fn(a)) ok = false;
      }
      for (let b = 0; b < epi.cod; b++) {
        if (mPrime.fn(cand[b]) !== v.fn(b)) ok = false;
      }
      if (ok) liftCount++;
    }
  }
}
// [d.fn(0), d.fn(1), d.fn(2)] === [2, 0, 3], liftCount === 1

// 2. 链 Xn = 0..n 模去 x 与 x+2 尾映射的过滤余极限 (N = 4)
const N = 4;
const sizes = Array.from({ length: N + 1 }, (_, n) => n + 1);
const foldTail = (x: number): number => (x >= 2 ? x - 2 : x);
const edges: Edge[] = [];
for (let n = 0; n < N; n++) {
  edges.push({ src: n, dst: n + 1, map: foldTail });
}
// 末层附加尾折叠自映射, 模拟后续无穷尾链 XN -> X(N+1) -> ...
edges.push({ src: N, dst: N, map: foldTail });
const classes = filteredColimit(sizes, edges);
// classes.length === 2: 偶数类 (9 元素) 与奇数类 (6 元素)
```

**结果分析**：(a) `imageFactorize(f)` 将 $6 \to 5$ 分解为满射 $6 \twoheadrightarrow 3$ 与单射 $3 \hookrightarrow 5$，且 64 选 1 穷举确认 `diagonalLift` 给出的 $[2, 0, 3]$ 为唯一对角填充；(b) `filteredColimit` 将 15 个总元素精确合并为 2 个等价类（偶类 9 元、奇类 6 元），印证 $\operatorname{colim}_{n} X_n \cong \mathbb{Z}/2\mathbb{Z}$。

## 第 15 章

**15.1.** 记自由幺半群单子 $S = \mathrm{Free}_{\mathbf{Mon}}$：$S(X) = \coprod_{n \ge 0} X^n$（元素记作有限元组 $(w_1, \dots, w_n)$，空字记作 $()$），单位 $\eta^S_X(x) = (x)$，乘法 $\mu^S_X$ 为字的拼接。记自由阿贝尔群单子 $T = \mathrm{Free}_{\mathbf{Ab}}$：$T(X) = \bigoplus_{x \in X} \mathbb{Z} \cdot x$（形式有限 $\mathbb{Z}$-线性组合），单位 $\eta^T_X(x) = 1 \cdot x$，乘法 $\mu^T_X$ 为展开线性组合的线性组合。

**1. 分配律 $\lambda \colon ST \Rightarrow TS$ 的显式公式：**
对 $S(T(X))$ 中的任意 $n$ 元组（每个分量为 $T(X)$ 中的形式和），定义 $\lambda_X \colon S(T(X)) \to T(S(X))$ 为多线性展开：

$$
\begin{aligned}
\lambda_X\Bigl(&\sum_{i_1} a_{1, i_1} x_{1, i_1},\; \dots,\; \sum_{i_n} a_{n, i_n} x_{n, i_n}\Bigr) \\
  &\coloneqq \sum_{i_1, \dots, i_n} \Bigl(\prod_{r=1}^{n} a_{r, i_r}\Bigr)
    \cdot (x_{1, i_1}, \dots, x_{n, i_n}).
\end{aligned}
$$

特例：当 $n=0$ 时，空字 $() \in S(T(X))$ 映为 $1 \cdot () \in T(S(X))$；若任一分量为零和 $0 \in T(X)$，求和指标为空，故映为 $0 \in T(S(X))$。显然 $\lambda_X$ 关于 $X$ 自然，且直接验得两条单位律：

$$
\begin{aligned}
(\lambda_X \circ \eta^S_{TX})\Bigl(\sum_i a_i x_i\Bigr)
  &= \sum_i a_i (x_i) = (T\eta^S_X)\Bigl(\sum_i a_i x_i\Bigr), \\
  (\lambda_X \circ S\eta^T_X)(x_1, \dots, x_n)
  &= 1 \cdot (x_1, \dots, x_n) = \eta^T_{SX}(x_1, \dots, x_n).
\end{aligned}
$$

**2. 在 $\omega = \bigl((x+y),\, (u+v)\bigr) \in SST(X)$ 上验证第一条乘法五边形：**
此处 $\omega$ 是外层长度为 $2$ 的元组，两个分量各为 $S(T(X))$ 中长度为 $1$ 的字 $(x+y)$ 与 $(u+v)$。定义 15.1 第一条乘法五边形要求两条从 $SST(X)$ 到 $TS(X)$ 的复合路径相等：

$$
(T\mu^S_X) \circ \lambda_{SX} \circ (S\lambda_X) \;=\; \lambda_X \circ \mu^S_{TX}.
$$

分别沿两条路径追踪 $\omega = \bigl((x+y),\, (u+v)\bigr)$：

- *左下方路径 $\lambda_X \circ \mu^S_{TX}$*：
  
1. 施以 $\mu^S_{TX}$（拼接两个长度为 $1$ 的字），得长度为 $2$ 的字
    
$$
\mu^S_{TX}\bigl((x+y),\, (u+v)\bigr) = (x+y,\; u+v) \in ST(X);
$$
2. 施以 $\lambda_X$ 展开乘积，得
    
$$
\lambda_X(x+y,\; u+v) = (x,u) + (x,v) + (y,u) + (y,v) \in TS(X).
$$
- *右上方路径 $(T\mu^S_X) \circ \lambda_{SX} \circ (S\lambda_X)$*：
  
1. 施以 $S\lambda_X$（逐分量对内层字施以 $\lambda_X$）：因 $\lambda_X((x+y)) = (x) + (y)$ 与 $\lambda_X((u+v)) = (u) + (v)$，得
    
$$
(S\lambda_X)(\omega) = \bigl((x)+(y),\; (u)+(v)\bigr) \in STS(X);
$$
2. 施以 $\lambda_{SX}$（对 $SX$ 上的形式和作分配展开），得
    
$$
\begin{aligned}
\lambda_{SX}&\bigl((x)+(y),\; (u)+(v)\bigr) \\
      &= \bigl((x),(u)\bigr) + \bigl((x),(v)\bigr)
       + \bigl((y),(u)\bigr) + \bigl((y),(v)\bigr)
\end{aligned}
$$

    属于 $TSS(X)$；
3. 施以 $T\mu^S_X$（线性地将每个字对拼接为长度 $2$ 的字），得
    
$$
(x,u) + (x,v) + (y,u) + (y,v) \in TS(X).
$$

两条路径在 $TS(X)$ 中严格一致：

```mermaid
flowchart LR
    n0_0["\bigl((x+y),(u+v)\bigr)"]
    n0_1["\bigl((x)+(y),(u)+(v)\bigr)"]
    n0_2["\sum_a ∈ \x,y\,  b ∈ \u,v\ \bigl((a),(b)\bigr)"]
    n1_0["(x+y,  u+v)"]
    n1_2["(x,u)+(x,v)+(y,u)+(y,v)"]
    n0_0 -->|"Sλ_X"| n0_1
    n0_0 -->|"μ^S_TX"| n1_0
    n0_1 -->|"λ_SX"| n0_2
    n0_2 -->|"Tμ^S_X"| n1_2
    n1_0 -->|"λ_X"| n1_2
```

一般地，两条乘法五边形分别对应“多因子乘积展开与拼接结合律兼容”以及“$\mathbb{Z}$ 中乘法对加法的分配律与结合律”，故 $\lambda$ 确为 Beck 分配律。

**15.2.** **(1)对比两种单子变换器组合顺序的运行结果：**

考察程序 `prog = modify (+1) >> throwError "err"`，记初始状态为 $s_0 \in \mathbb{Z}$（例如 $s_0 = 10$）。

- **事务回滚组合** `StateT Int (Either String) a`，其底层函数类型为
  
$$
\texttt{Int} \longrightarrow \texttt{Either}\;\texttt{String}\;(a,\; \texttt{Int}).
$$

  
- 状态加 $1$：$\texttt{inc}_1(s) = \texttt{Right}\,((),\; s+1)$；
- 抛出异常：$\texttt{err}(\texttt{\_}) = \texttt{Left "err"}$；
- 按 `StateT` 绑定执行 $\texttt{prog}(s_0)$：先由 $\texttt{inc}_1(s_0)$ 得 $\texttt{Right}\,((),\; s_0+1)$，再经 `Either` 绑定将新状态 $s_0+1$ 传入 $\texttt{err}$，最终返回
    
$$
\texttt{Left "err"}.
$$

    可见新状态 $s_0+1$ 连同返回值一并被丢弃，呈现**事务回滚语义**。
- **持久状态组合** `ExceptT String (State Int) a`，其底层函数类型为
  
$$
\texttt{Int} \longrightarrow (\texttt{Either}\;\texttt{String}\;a,\; \texttt{Int}).
$$

  
- 状态加 $1$（经 `lift` 提升）：$\texttt{inc}_1(s) = (\texttt{Right}\,(),\; s+1)$；
- 抛出异常：$\texttt{err}(s) = (\texttt{Left "err"},\; s)$；
- 按 `ExceptT` 绑定执行 $\texttt{prog}(s_0)$：先得 $(\texttt{Right}\,(),\; s_0+1)$，再将新状态 $s_0+1$ 传给 $\texttt{err}$，最终返回
    
$$
(\texttt{Left "err"},\; s_0+1)
$$

    （当 $s_0 = 10$ 时为 $(\texttt{Left "err"},\; 11)$）。可见异常抛出后，此前对状态的修改仍被保留，呈现**持久状态语义**。

**(2)验证 $\lambda_X \colon MX + 1 \to M(X + 1)$ 满足全部四条 Beck 分配律：**

设 $(M, \eta^M, \mu^M)$ 为任意具有二元余积与终对象 $1$ 的范畴上的单子，异常单子 $E(X) = X + 1$ 配余积注入 $\mathrm{inl}_X \colon X \to X + 1$、$\mathrm{inr}_X \colon 1 \to X + 1$，态射作用 $E(f) = f + \mathrm{id}_1$，单位 $\eta^E_X = \mathrm{inl}_X$，乘法 $\mu^E_X = [\mathrm{id}_{X+1},\; \mathrm{inr}_X] \colon (X+1)+1 \to X+1$。此处在定义 15.1 中取 $S = E$、$T = M$，自然变换 $\lambda \colon EM \Rightarrow ME$ 由余配对 $\lambda_X \colon MX + 1 \to M(X+1)$ 给出：

$$
\lambda_X \coloneqq \bigl[M(\mathrm{inl}_X),\; \eta^M_{X+1} \circ \mathrm{inr}_X\bigr].
$$

（在 $\mathbf{Set}$ 中即 $\lambda_X(\mathrm{inl}(m)) = M(\mathrm{inl})(m)$、$\lambda_X(\mathrm{inr}(*)) = \eta^M(\mathrm{inr}(*))$。）

*自然性*：对任意 $f \colon X \to Y$，分别在 $MX$ 与 $1$ 两分量检验 $M(f + \mathrm{id}_1) \circ \lambda_X = \lambda_Y \circ (Mf + \mathrm{id}_1)$：

$$
\begin{aligned}
M(f + \mathrm{id}_1) \circ M(\mathrm{inl}_X)
  &= M(\mathrm{inl}_Y \circ f) = M(\mathrm{inl}_Y) \circ Mf, \\
  M(f + \mathrm{id}_1) \circ \eta^M_{X+1} \circ \mathrm{inr}_X
  &= \eta^M_{Y+1} \circ (f + \mathrm{id}_1) \circ \mathrm{inr}_X
   = \eta^M_{Y+1} \circ \mathrm{inr}_Y
\end{aligned}
$$

（第二式用 $\eta^M$ 的自然性），故 $\lambda$ 自然。现逐一验证四条 Beck 公理：

1. *单位三角形 1（$\lambda_X \circ \eta^E_{MX} = M\eta^E_X$）*：
  
$$
\lambda_X \circ \eta^E_{MX} = \lambda_X \circ \mathrm{inl}_{MX} = M(\mathrm{inl}_X) = M(\eta^E_X).
$$
2. *单位三角形 2（$\lambda_X \circ E\eta^M_X = \eta^M_{EX}$）*：分两分量检验（用 $\eta^M$ 自然性）：
  
$$
\begin{aligned}
\lambda_X \circ (\eta^M_X + \mathrm{id}_1) \circ \mathrm{inl}_X
    &= M(\mathrm{inl}_X) \circ \eta^M_X = \eta^M_{X+1} \circ \mathrm{inl}_X, \\
    \lambda_X \circ (\eta^M_X + \mathrm{id}_1) \circ \mathrm{inr}_X
    &= \lambda_X \circ \mathrm{inr}_{MX} = \eta^M_{X+1} \circ \mathrm{inr}_X.
\end{aligned}
$$

  两分量均与 $\eta^M_{X+1} = \eta^M_{EX}$ 一致。
3. *乘法五边形 1（$M\mu^E_X \circ \lambda_{EX} \circ E\lambda_X = \lambda_X \circ \mu^E_{MX}$）*：在 $(MX + 1) + 1$ 的三个直和项（$\mathrm{inl}\circ\mathrm{inl}$、$\mathrm{inl}\circ\mathrm{inr}$、$\mathrm{inr}$）上逐项对比：
  
- 在 $MX$ 上：左端为 $M(\mu^E_X) \circ M(\mathrm{inl}_{X+1}) \circ M(\mathrm{inl}_X) = M(\mathrm{id}_{X+1} \circ \mathrm{inl}_X) = M(\mathrm{inl}_X)$；右端为 $\lambda_X \circ \mathrm{inl}_{MX} = M(\mathrm{inl}_X)$。
- 在内层 $1$ 上：左端为
    
$$
\begin{aligned}
M(\mu^E_X) &\circ M(\mathrm{inl}_{X+1}) \circ \eta^M_{X+1} \circ \mathrm{inr}_X \\
      &= M(\mathrm{id}_{X+1}) \circ \eta^M_{X+1} \circ \mathrm{inr}_X
       = \eta^M_{X+1} \circ \mathrm{inr}_X;
\end{aligned}
$$

    右端为 $\lambda_X \circ \mathrm{inr}_{MX} = \eta^M_{X+1} \circ \mathrm{inr}_X$。
- 在外层 $1$ 上：由 $\eta^M$ 自然性，左端为
    
$$
\begin{aligned}
M(\mu^E_X) &\circ \eta^M_{(X+1)+1} \circ \mathrm{inr}_{X+1} \\
      &= \eta^M_{X+1} \circ \mu^E_X \circ \mathrm{inr}_{X+1}
       = \eta^M_{X+1} \circ \mathrm{inr}_X;
\end{aligned}
$$

    右端为 $\lambda_X \circ \mathrm{inr}_{MX} = \eta^M_{X+1} \circ \mathrm{inr}_X$。
4. *乘法五边形 2（$\mu^M_{EX} \circ M\lambda_X \circ \lambda_{MX} = \lambda_X \circ E\mu^M_X$）*：在 $M^2 X + 1$ 的两直和项上逐项对比：
  
- 在 $M^2 X$ 上：由 $\mu^M$ 自然性，左端为
    
$$
\begin{aligned}
\mu^M_{X+1} &\circ M(\lambda_X) \circ M(\mathrm{inl}_{MX}) \\
      &= \mu^M_{X+1} \circ M^2(\mathrm{inl}_X)
       = M(\mathrm{inl}_X) \circ \mu^M_X;
\end{aligned}
$$

    右端为 $\lambda_X \circ \mathrm{inl}_{MX} \circ \mu^M_X = M(\mathrm{inl}_X) \circ \mu^M_X$。
- 在 $1$ 上：由 $\eta^M$ 自然性与单子 $M$ 的左单位律，左端为
    
$$
\begin{aligned}
\mu^M_{X+1} &\circ M(\lambda_X) \circ \eta^M_{MX+1} \circ \mathrm{inr}_{MX} \\
      &= \mu^M_{X+1} \circ \eta^M_{M(X+1)} \circ \lambda_X \circ \mathrm{inr}_{MX} \\
      &= \mathrm{id}_{M(X+1)} \circ \eta^M_{X+1} \circ \mathrm{inr}_X
       = \eta^M_{X+1} \circ \mathrm{inr}_X;
\end{aligned}
$$

    右端为 $\lambda_X \circ \mathrm{inr}_{MX} = \eta^M_{X+1} \circ \mathrm{inr}_X$。

由此由定理 15.2，$ME(X) = M(X+1)$（同理将 $1$ 换为任意错误类型 $e$ 得 $M(X+e)$）自动获赋复合单子结构，且 $\mathrm{lift} = M\eta^E = M(\mathrm{inl})$ 为单子态射——这正是 `ExceptT` 变换器的范畴论本质。

**15.3.** **(1)补全同构 $\mathcal{C}^{F^*} \cong \operatorname{Alg}(F)$ 的完整证明：**

回忆定理 15.4：$F^* A = \mu X.\, (A + FX)$ 配初始代数结构 $[\eta_A, \mathrm{roll}_A] \colon A + F(F^* A) \xrightarrow{\cong} F^* A$；对任意 $f \colon A \to C$ 与 $\alpha \colon FC \to C$，$\mathrm{fold}(f, \alpha) \colon F^* A \to C$ 是唯一满足 $\mathrm{fold}(f, \alpha) \circ \eta_A = f$ 与 $\mathrm{fold}(f, \alpha) \circ \mathrm{roll}_A = \alpha \circ F(\mathrm{fold}(f, \alpha))$ 的态射；且 $F^*(g) = \mathrm{fold}(\eta_B \circ g, \mathrm{roll}_B)$，$\mu_A = \mathrm{fold}(\mathrm{id}_{F^* A}, \mathrm{roll}_A)$。

*1. 构造函子 $\Phi \colon \operatorname{Alg}(F) \to \mathcal{C}^{F^*}$。*
对 $F$-代数 $(C, \alpha \colon FC \to C)$，令 $h_\alpha \coloneqq \mathrm{fold}(\mathrm{id}_C, \alpha) \colon F^* C \to C$。验证 $(C, h_\alpha) \in \mathcal{C}^{F^*}$：

- *单位律*：$h_\alpha \circ \eta_C = \mathrm{id}_C$（$\mathrm{fold}$ 定义直接给出）。
- *结合律* $h_\alpha \circ \mu_C = h_\alpha \circ F^*(h_\alpha) \colon F^*(F^* C) \to C$：验证两边皆为从初始 $(F^* C + F(-))$-代数 $F^*(F^* C)$ 到 $(C, [h_\alpha, \alpha])$ 的代数态射。对左端 $L \coloneqq h_\alpha \circ \mu_C$：
  
$$
\begin{aligned}
L \circ \eta_{F^* C} &= h_\alpha \circ \mathrm{id}_{F^* C} = h_\alpha, \\
    L \circ \mathrm{roll}_{F^* C}
    &= h_\alpha \circ \mathrm{roll}_C \circ F(\mu_C) \\
    &= \alpha \circ F(h_\alpha) \circ F(\mu_C) = \alpha \circ F(L).
\end{aligned}
$$

  对右端 $R \coloneqq h_\alpha \circ F^*(h_\alpha)$：
  
$$
\begin{aligned}
R \circ \eta_{F^* C} &= h_\alpha \circ \eta_C \circ h_\alpha = \mathrm{id}_C \circ h_\alpha = h_\alpha, \\
    R \circ \mathrm{roll}_{F^* C}
    &= h_\alpha \circ \mathrm{roll}_C \circ F(F^*(h_\alpha)) \\
    &= \alpha \circ F(h_\alpha) \circ F(F^*(h_\alpha)) = \alpha \circ F(R).
\end{aligned}
$$

  由初始性唯一性得 $L = R$。
- *态射映射*：设 $f \colon (C, \alpha) \to (D, \beta)$ 为 $F$-代数态射（$f \circ \alpha = \beta \circ F(f)$），令 $\Phi(f) \coloneqq f$。在 $(C + F(-))$-代数 $(D, [f, \beta])$ 中：
  
$$
\begin{aligned}
(f \circ h_\alpha) \circ \eta_C &= f, \\
    (f \circ h_\alpha) \circ \mathrm{roll}_C &= \beta \circ F(f \circ h_\alpha), \\
    (h_\beta \circ F^*(f)) \circ \eta_C &= f, \\
    (h_\beta \circ F^*(f)) \circ \mathrm{roll}_C &= \beta \circ F(h_\beta \circ F^*(f)),
\end{aligned}
$$

  由 $F^* C$ 初始性得 $f \circ h_\alpha = h_\beta \circ F^*(f)$，故 $\Phi(f)$ 为 $F^*$-代数态射。显然 $\Phi$ 函子。

*2. 构造函子 $\Psi \colon \mathcal{C}^{F^*} \to \operatorname{Alg}(F)$。*
对 $F^*$-代数 $(C, h \colon F^* C \to C)$，令 $\alpha_h \coloneqq h \circ \mathrm{roll}_C \circ F(\eta_C) \colon FC \to C$。对 $F^*$-代数态射 $f \colon (C, h) \to (D, k)$（即 $f \circ h = k \circ F^*(f)$），令 $\Psi(f) \coloneqq f$，则

$$
\begin{aligned}
f \circ \alpha_h
  &= f \circ h \circ \mathrm{roll}_C \circ F(\eta_C) \\
  &= k \circ F^*(f) \circ \mathrm{roll}_C \circ F(\eta_C) \\
  &= k \circ \mathrm{roll}_D \circ F(F^*(f) \circ \eta_C) \\
  &= k \circ \mathrm{roll}_D \circ F(\eta_D \circ f) = \alpha_k \circ F(f),
\end{aligned}
$$

故 $\Psi(f)$ 为 $F$-代数态射，显然 $\Psi$ 函子。

*3. 验证 $\Psi \circ \Phi = \mathrm{id}_{\operatorname{Alg}(F)}$ 与 $\Phi \circ \Psi = \mathrm{id}_{\mathcal{C}^{F^*}}$。*

- 对任意 $(C, \alpha) \in \operatorname{Alg}(F)$：
  
$$
\begin{aligned}
\alpha_{h_\alpha}
    &= h_\alpha \circ \mathrm{roll}_C \circ F(\eta_C) \\
    &= \alpha \circ F(h_\alpha \circ \eta_C)
     = \alpha \circ F(\mathrm{id}_C) = \alpha.
\end{aligned}
$$
- 对任意 $(C, h) \in \mathcal{C}^{F^*}$：先注意到
  
$$
\begin{aligned}
\mathrm{roll}_C
    &= \mathrm{roll}_C \circ F(\mu_C \circ \eta_{F^* C}) \\
    &= \mu_C \circ \mathrm{roll}_{F^* C} \circ F(\eta_{F^* C}),
\end{aligned}
$$

  两边左复合 $h$ 并利用 $h \circ \mu_C = h \circ F^*(h)$ 得
  
$$
\begin{aligned}
h \circ \mathrm{roll}_C
    &= h \circ \mu_C \circ \mathrm{roll}_{F^* C} \circ F(\eta_{F^* C}) \\
    &= h \circ F^*(h) \circ \mathrm{roll}_{F^* C} \circ F(\eta_{F^* C}) \\
    &= h \circ \mathrm{roll}_C \circ F(F^*(h) \circ \eta_{F^* C}) \\
    &= h \circ \mathrm{roll}_C \circ F(\eta_C \circ h) = \alpha_h \circ F(h).
\end{aligned}
$$

  配合 $h \circ \eta_C = \mathrm{id}_C$，由 $F^* C$ 初始性唯一性得 $h = \mathrm{fold}(\mathrm{id}_C, \alpha_h) = h_{\alpha_h}$。
- 在态射上 $\Phi$ 与 $\Psi$ 均保持底层态射 $f \colon C \to D$ 不变，故自动给出态射集间的一一双射，从而 $\mathcal{C}^{F^*} \cong \operatorname{Alg}(F)$ 为严格范畴同构。

**(2)对偶构造余自由余单子 $F^\infty$ 及 Haskell 惰性流实例：**

设 $\mathcal{C}$ 具二元积且对每个 $A \in \mathcal{C}$ 存在终 $(A \times F(-))$-余代数 $F^\infty A \coloneqq \nu X.\, (A \times FX)$，记其 Lambek 同构为

$$
\langle \varepsilon_A, \mathrm{unroll}_A \rangle \colon F^\infty A \xrightarrow{\;\cong\;} A \times F(F^\infty A).
$$

对任意 $f \colon C \to A$ 与 $F$-余代数 $\gamma \colon C \to FC$，终余代数泛性质给出唯一态射 $\mathrm{unfold}(f, \gamma) \colon C \to F^\infty A$，满足

$$
\begin{aligned}
\varepsilon_A \circ \mathrm{unfold}(f, \gamma) &= f, \\
  \mathrm{unroll}_A \circ \mathrm{unfold}(f, \gamma) &= F(\mathrm{unfold}(f, \gamma)) \circ \gamma.
\end{aligned}
$$

据此定义余单子数据：

- 函子作用：对 $g \colon A \to B$，令 $F^\infty(g) \coloneqq \mathrm{unfold}(g \circ \varepsilon_A,\; \mathrm{unroll}_A)$；
- 余单位：即第一投影 $\varepsilon_A \colon F^\infty A \to A$；
- 余乘法：$\delta_A \coloneqq \mathrm{unfold}(\mathrm{id}_{F^\infty A},\; \mathrm{unroll}_A) \colon F^\infty A \to F^\infty(F^\infty A)$，唯一刻画为 $\varepsilon_{F^\infty A} \circ \delta_A = \mathrm{id}_{F^\infty A}$ 与 $\mathrm{unroll}_{F^\infty A} \circ \delta_A = F(\delta_A) \circ \mathrm{unroll}_A$。

由终余代数态射唯一性直接验得三条余单子公理：左余单位律 $\varepsilon_{F^\infty A} \circ \delta_A = \mathrm{id}_{F^\infty A}$ 显然；对右余单位律，$F^\infty(\varepsilon_A) \circ \delta_A$ 与 $\mathrm{id}_{F^\infty A}$ 在 $\varepsilon_A$ 与 $\mathrm{unroll}_A$ 下均给出 $\varepsilon_A$ 与 $F(-)\circ\mathrm{unroll}_A$，故相等；对余结合律，$\delta_{F^\infty A} \circ \delta_A$ 与 $F^\infty(\delta_A) \circ \delta_A$ 皆是从 $(F^\infty A, \langle \delta_A, \mathrm{unroll}_A \rangle)$ 映入终余代数 $F^\infty(F^\infty(F^\infty A))$ 的余代数态射，故严格相等。

*Haskell 惰性流实例（取 $F = \mathrm{Id}$）：*此时 $F^\infty(A) = \nu X.\, (A \times X)$ 即无穷流 `Stream a`，余单位 `extract` 取流首，余乘法 `duplicate` 产生所有后缀组成的流：

```haskell
{-# LANGUAGE DeriveFunctor #-}

data Cofree f a = a :< f (Cofree f a) deriving Functor

class Functor w => Comonad w where
  extract   :: w a -> a
  duplicate :: w a -> w (w a)
  extend    :: (w a -> b) -> w a -> w b
  extend g  = fmap g . duplicate

instance Functor f => Comonad (Cofree f) where
  extract (a :< _)      = a
  duplicate w@(_ :< fw) = w :< fmap duplicate fw

-- 特化 F = Id 即得无穷惰性流 Stream a = nu X. (a * X)
newtype Id a = Id { runId :: a } deriving Functor
type Stream a = Cofree Id a

natsFrom :: Int -> Stream Int
natsFrom n = n :< Id (natsFrom (n + 1))

takeS :: Int -> Stream a -> [a]
takeS 0 _           = []
takeS k (a :< Id s) = a : takeS (k - 1) s

-- 利用 extend 对所有后缀计算滑动窗口两项和
pairSum :: Stream Int -> Int
pairSum (x :< Id (y :< _)) = x + y

-- takeS 4 (extend pairSum (natsFrom 1)) == [3, 5, 7, 9]
```

**15.4.** 记 $(X, \mu, \eta, \delta, \varepsilon)$ 为对称幺半范畴中的交换 Frobenius 幺半群（定义 15.8），$(2, 2)$-蜘蛛为 $s_{2,2} \coloneqq \delta \circ \mu \colon X \otimes X \to X \otimes X$（由 Frobenius 律亦等于 $(\mathrm{id}_X \otimes \mu) \circ (\delta \otimes \mathrm{id}_X) = (\mu \otimes \mathrm{id}_X) \circ (\mathrm{id}_X \otimes \delta)$）。

**(1)含特殊律 $\mu \circ \delta = \mathrm{id}_X$ 时证明 $s_{2,2} \circ s_{2,2} = s_{2,2}$：**
按定义 15.8 与态射复合结合律直接计算：

$$
\begin{aligned}
s_{2,2} \circ s_{2,2}
  &= (\delta \circ \mu) \circ (\delta \circ \mu)
     && \text{（$s_{2,2}$ 定义）} \\
  &= \delta \circ (\mu \circ \delta) \circ \mu
     && \text{（复合结合律）} \\
  &= \delta \circ \mathrm{id}_X \circ \mu
     && \text{（特殊律 $\mu \circ \delta = \mathrm{id}_X$）} \\
  &= \delta \circ \mu = s_{2,2}.
     && \text{（单位态射与定义）}
\end{aligned}
$$

若从 Frobenius 等价形式出发（例如 $s_{2,2} = (\mathrm{id}_X \otimes \mu) \circ (\delta \otimes \mathrm{id}_X)$），只需先以 Frobenius 律将其化为 $\delta \circ \mu$ 再应用上式；即使两根中间导线发生对称交叉 $\gamma$，由交换律 $\mu \circ \gamma = \mu$ 同样有

$$
\begin{aligned}
s_{2,2} \circ \gamma \circ s_{2,2}
  &= \delta \circ (\mu \circ \gamma) \circ \delta \circ \mu \\
  &= \delta \circ (\mu \circ \delta) \circ \mu = s_{2,2}.
\end{aligned}
$$

（附注：若两只 $s_{2,2}$ 仅沿**单根**导线相连，即 $(\mathrm{id}_X \otimes s_{2,2}) \circ (s_{2,2} \otimes \mathrm{id}_X)$，则无需特殊律，仅靠双函子互换律、Frobenius 律与（余）结合律即可融合成 $s_{3,3} = ((\mathrm{id}_X \otimes \delta) \circ \delta) \circ (\mu \circ (\mu \otimes \mathrm{id}_X))$。）

**(2)去掉特殊律：亏格柄 $h \coloneqq \mu \circ \delta$ 的中心性与 $s_{2,2} \circ s_{2,2}$ 的计算：**

先证中心性 $h \circ \mu = \mu \circ (\mathrm{id}_X \otimes h) = \mu \circ (h \otimes \mathrm{id}_X)$：

- *右腿中心性*：依次使用 Frobenius 律右端、乘法结合律与 $\otimes$ 双函子互换律：
  
$$
\begin{aligned}
h \circ \mu
    &= \mu \circ (\delta \circ \mu) \\
    &= \mu \circ (\mu \otimes \mathrm{id}_X) \circ (\mathrm{id}_X \otimes \delta) \\
    &= \mu \circ (\mathrm{id}_X \otimes \mu) \circ (\mathrm{id}_X \otimes \delta) \\
    &= \mu \circ \bigl(\mathrm{id}_X \otimes (\mu \circ \delta)\bigr) \\
    &= \mu \circ (\mathrm{id}_X \otimes h).
\end{aligned}
$$
- *左腿中心性*：对称地使用 Frobenius 律左端、乘法结合律与互换律：
  
$$
\begin{aligned}
h \circ \mu
    &= \mu \circ (\delta \circ \mu) \\
    &= \mu \circ (\mathrm{id}_X \otimes \mu) \circ (\delta \otimes \mathrm{id}_X) \\
    &= \mu \circ (\mu \otimes \mathrm{id}_X) \circ (\delta \otimes \mathrm{id}_X) \\
    &= \mu \circ \bigl((\mu \circ \delta) \otimes \mathrm{id}_X\bigr) \\
    &= \mu \circ (h \otimes \mathrm{id}_X).
\end{aligned}
$$

完全对偶地（用 Frobenius 律与余结合律），亦有余中心性：

$$
\begin{aligned}
\delta \circ h
  &= (\delta \circ \mu) \circ \delta
   = (\mathrm{id}_X \otimes \mu) \circ (\delta \otimes \mathrm{id}_X) \circ \delta \\
  &= (\mathrm{id}_X \otimes \mu) \circ (\mathrm{id}_X \otimes \delta) \circ \delta
   = (\mathrm{id}_X \otimes h) \circ \delta \\
  &= (h \otimes \mathrm{id}_X) \circ \delta.
\end{aligned}
$$

据此计算无特殊律时的 $s_{2,2} \circ s_{2,2}$：

$$
\begin{aligned}
s_{2,2} \circ s_{2,2}
  &= \delta \circ (\mu \circ \delta) \circ \mu
   = \delta \circ h \circ \mu \\
  &= \delta \circ \mu \circ (h \otimes \mathrm{id}_X)
   = s_{2,2} \circ (h \otimes \mathrm{id}_X) \\
  &= s_{2,2} \circ (\mathrm{id}_X \otimes h)
   = (h \otimes \mathrm{id}_X) \circ s_{2,2} \\
  &= (\mathrm{id}_X \otimes h) \circ s_{2,2}.
\end{aligned}
$$

几何含义（2D TQFT）：在 $\mathbf{2Cob}$ 中，$s_{2,2}$ 是带 $2$ 入 $2$ 出的零亏格球面，沿两根中间圆周粘合 $s_{2,2} \circ s_{2,2}$ 恰好形成一个**亏格为 $1$ 的环面柄 $h$**；中心性表明这个亏格柄可以沿连通曲面自由滑动至任意入口或出口腿上。

**15.5.** **(1)米田引理证明 $\mathbf{Poly}(p, q)$ 双射并验证依值透镜复合：**

设 $p(y) = \sum_{i \in p(1)} y^{p[i]}$、$q(y) = \sum_{j \in q(1)} y^{q[j]}$，其中 $y^A \coloneqq \mathbf{Set}(A, -)$ 为可表函子。由于函子范畴 $[\mathbf{Set}, \mathbf{Set}]$ 中的余积逐点计算，故

$$
\begin{aligned}
\mathbf{Poly}(p, q)
  &= \operatorname{Nat}\Bigl(\sum_{i \in p(1)} y^{p[i]},\; q\Bigr) \\
  &\cong \prod_{i \in p(1)} \operatorname{Nat}\bigl(\mathbf{Set}(p[i], -),\; q\bigr).
\end{aligned}
$$

对每个 $i \in p(1)$ 应用米田引理，自然变换 $\varphi^{(i)} \colon \mathbf{Set}(p[i], -) \Rightarrow q$ 与元素

$$
\varphi^{(i)}_{p[i]}(\mathrm{id}_{p[i]}) \in q(p[i]) = \sum_{j \in q(1)} \mathbf{Set}(q[j], p[i])
$$

一一对应。记该元素为 $(\varphi_1(i),\; \varphi^\#_i)$（其中 $\varphi_1(i) \in q(1)$，$\varphi^\#_i \colon q[\varphi_1(i)] \to p[i]$），对所有 $i \in p(1)$ 取积即得双射

$$
\mathbf{Poly}(p, q) \;\cong\; \prod_{i \in p(1)} \sum_{j \in q(1)} \mathbf{Set}(q[j], p[i]).
$$

由米田引理显式逆构造，给定依值透镜 $(\varphi_1, \varphi^\#)$，相应自然变换 $\varphi \colon p \Rightarrow q$ 在任意集合 $X$ 与元素 $(i, \alpha) \in \sum_{i \in p(1)} \mathbf{Set}(p[i], X)$ 上的取值为

$$
\begin{aligned}
\varphi_X(i, \alpha)
  &= q(\alpha)\bigl(\varphi_1(i),\; \varphi^\#_i\bigr) \\
  &= \bigl(\varphi_1(i),\; \alpha \circ \varphi^\#_i\bigr).
\end{aligned}
$$

（取 $X = 1$ 即见 $\varphi_1 \colon p(1) \to q(1)$ 恰为 $\varphi$ 在终对象 $1$ 上的分量。）

现设 $\varphi = (\varphi_1, \varphi^\#) \colon p \Rightarrow q$ 与 $\psi = (\psi_1, \psi^\#) \colon q \Rightarrow r$。计算自然变换竖直复合 $(\psi \circ \varphi)_X$ 在 $(i, \alpha) \in p(X)$ 上的取值：

$$
\begin{aligned}
(\psi \circ \varphi)_X(i, \alpha)
  &= \psi_X\bigl(\varphi_1(i),\; \alpha \circ \varphi^\#_i\bigr) \\
  &= \bigl(\psi_1(\varphi_1(i)),\; (\alpha \circ \varphi^\#_i) \circ \psi^\#_{\varphi_1(i)}\bigr) \\
  &= \bigl((\psi_1 \circ \varphi_1)(i),\; \alpha \circ (\varphi^\#_i \circ \psi^\#_{\varphi_1(i)})\bigr).
\end{aligned}
$$

取 $X = p[i]$ 与 $\alpha = \mathrm{id}_{p[i]}$ 读出对应的依值透镜：

$$
\begin{aligned}
(\psi \circ \varphi)_1 &= \psi_1 \circ \varphi_1, \\
  (\psi \circ \varphi)^\#_i &= \varphi^\#_i \circ \psi^\#_{\varphi_1(i)},
\end{aligned}
$$

与依值透镜复合公式完全一致（恒等自然变换 $\mathrm{id}_p$ 对应 $(\mathrm{id}_{p(1)},\; \{\mathrm{id}_{p[i]}\})$）。

**(2)Ahman–Uustalu 定理：$(\mathbf{Poly}, \triangleleft, y)$ 中余幺半群 $\equiv$ 小范畴。**

先由自然变换水平复合 $(\varphi \triangleleft \psi)_X = \varphi_{q'(X)} \circ p(\psi_X)$ 读出张量积 $\triangleleft$ 在依值透镜 $\varphi \colon p \to p'$、$\psi \colon q \to q'$ 上的作用。在 $(p \triangleleft q)(1) = \sum_{i \in p(1)} \mathbf{Set}(p[i], q(1))$ 上，位置与方向分量分别为

$$
\begin{aligned}
(\varphi \triangleleft \psi)_1(i, f)
  &= \bigl(\varphi_1(i),\; \psi_1 \circ f \circ \varphi^\#_i\bigr), \\
  (\varphi \triangleleft \psi)^\#_{(i, f)}(d', e')
  &= \bigl(\varphi^\#_i(d'),\; \psi^\#_{f(\varphi^\#_i(d'))}(e')\bigr),
\end{aligned}
$$

其中 $d' \in p'[\varphi_1(i)]$、$e' \in q'[\psi_1(f(\varphi^\#_i(d')))]$。

现设 $(c,\; \varepsilon \colon c \to y,\; \delta \colon c \to c \triangleleft c)$ 为 $(\mathbf{Poly}, \triangleleft, y)$ 中的余幺半群（其中 $y(1) = \{*\}$、$y[*] = \{*\}$）。逐项解码其数据与三条余幺半群公理：

1. *底多项式 $c$*：取对象集 $\operatorname{Ob}(\mathcal{C}) \coloneqq c(1)$；对每个 $i \in c(1)$，将方向集 $c[i]$ 解释为**以 $i$ 为定义域的全体态射集**。
2. *余单位 $\varepsilon \colon c \to y$*：位置映射 $\varepsilon_1 \colon c(1) \to \{*\}$ 平凡唯一；反向映射 $\varepsilon^\#_i \colon \{*\} \to c[i]$ 为每个对象 $i \in c(1)$ 指定一条方向（恒等态射）
  
$$
\mathrm{id}_i \coloneqq \varepsilon^\#_i(*) \in c[i].
$$
3. *余乘法 $\delta \colon c \to c \triangleleft c$*：位置映射 $\delta_1(i) = \bigl(\delta^{(0)}(i),\; \operatorname{cod}_i\bigr)$ 给出对象 $\delta^{(0)}(i) \in c(1)$ 及映射 $\operatorname{cod}_i \colon c[\delta^{(0)}(i)] \to c(1)$；反向映射为
  
$$
\delta^\#_i \colon \sum_{f \in c[\delta^{(0)}(i)]} c[\operatorname{cod}_i(f)] \longrightarrow c[i].
$$
4. *右余单位律 $(\mathrm{id}_c \triangleleft \varepsilon) \circ \delta = \rho_c^{-1} \colon c \to c \triangleleft y$*（认同 $c \triangleleft y \cong c$ 经 $(i, !_i) \leftrightarrow i$ 与 $(f, *) \leftrightarrow f$）：
  
- *位置分量*：$(\mathrm{id}_c \triangleleft \varepsilon)_1\bigl(\delta^{(0)}(i), \operatorname{cod}_i\bigr) = (\delta^{(0)}(i), !)$ 必须等于 $(i, !)$，故对一切 $i \in c(1)$ 必有
    
$$
\delta^{(0)}(i) = i.
$$

    于是 $\operatorname{cod}_i \colon c[i] \to c(1)$ 为每条 $f \in c[i]$ 赋予**余域** $\operatorname{cod}(f) \coloneqq \operatorname{cod}_i(f)$。据此定义态射集
    
$$
\mathcal{C}(i, j) \coloneqq \{f \in c[i] \mid \operatorname{cod}_i(f) = j\},
$$

    而 $\delta^\#_i$ 恰在任意可复合对 $(f \in \mathcal{C}(i, j),\; g \in \mathcal{C}(j, k))$ 上定义复合态射 $g \circ f \coloneqq \delta^\#_i(f, g) \in c[i]$。
- *方向分量*：对 $f \in c[i]$，
    
$$
\begin{aligned}
\bigl((\mathrm{id}_c \triangleleft \varepsilon) \circ \delta\bigr)^\#_i(f)
      &= \delta^\#_i\bigl(f,\; \varepsilon^\#_{\operatorname{cod}_i(f)}(*)\bigr) \\
      &= \mathrm{id}_{\operatorname{cod}(f)} \circ f,
\end{aligned}
$$

    与 $\mathrm{id}^\#_i(f) = f$ 相等，恰为**左单位律** $\mathrm{id}_{\operatorname{cod}(f)} \circ f = f$。
5. *左余单位律 $(\varepsilon \triangleleft \mathrm{id}_c) \circ \delta = \lambda_c^{-1} \colon c \to y \triangleleft c$*（认同 $y \triangleleft c \cong c$ 经 $(*, * \mapsto i) \leftrightarrow i$ 与 $(*, g) \leftrightarrow g$）：
  
- *位置分量*：$(\varepsilon \triangleleft \mathrm{id}_c)_1(i, \operatorname{cod}_i) = (*,\; * \mapsto \operatorname{cod}_i(\varepsilon^\#_i(*)))$ 等于 $(*,\; * \mapsto i)$，恰给出
    
$$
\operatorname{cod}(\mathrm{id}_i) = i, \qquad \text{即 } \mathrm{id}_i \in \mathcal{C}(i, i)!
$$
- *方向分量*：对 $g \in c[i]$，
    
$$
\begin{aligned}
\bigl((\varepsilon \triangleleft \mathrm{id}_c) \circ \delta\bigr)^\#_i(g)
      &= \delta^\#_i\bigl(\varepsilon^\#_i(*),\; g\bigr) \\
      &= g \circ \mathrm{id}_i = g,
\end{aligned}
$$

    恰为**右单位律** $g \circ \mathrm{id}_i = g$。
6. *余结合律 $(\delta \triangleleft \mathrm{id}_c) \circ \delta = (\mathrm{id}_c \triangleleft \delta) \circ \delta \colon c \to c \triangleleft c \triangleleft c$*（经典范结合子认同 $((c \triangleleft c) \triangleleft c)(1) \cong (c \triangleleft (c \triangleleft c))(1)$，对应柯里化 $\beta(f, g) = \beta_f(g)$ 与 $((f, g), h) \leftrightarrow (f, (g, h))$）：
  
- *位置分量*：左端为
    
$$
\begin{aligned}
(\delta \triangleleft \mathrm{id}_c)_1(i, \operatorname{cod}_i)
      = \bigl(&(i, \operatorname{cod}_i), \\
        &(f, g) \mapsto \operatorname{cod}_i(\delta^\#_i(f, g))\bigr),
\end{aligned}
$$

    右端经结合子对应 $\bigl((i, \operatorname{cod}_i),\; (f, g) \mapsto \operatorname{cod}_{\operatorname{cod}_i(f)}(g)\bigr)$。二者相等恰等价于**复合态射的余域匹配律**：
    
$$
\operatorname{cod}(g \circ f) = \operatorname{cod}(g) \quad (\text{即 } g \circ f \in \mathcal{C}(i, k))!
$$
- *方向分量*：对任意可复合三元组 $(f, g, h)$（$f \in \mathcal{C}(i, j)$、$g \in \mathcal{C}(j, k)$、$h \in \mathcal{C}(k, l)$），左端算得
    
$$
\begin{aligned}
\bigl((\delta \triangleleft \mathrm{id}_c) \circ \delta\bigr)^\#_i\bigl((f, g), h\bigr)
      &= \delta^\#_i\bigl(\delta^\#_i(f, g),\; h\bigr) \\
      &= h \circ (g \circ f);
\end{aligned}
$$

    右端算得
    
$$
\begin{aligned}
\bigl((\mathrm{id}_c \triangleleft \delta) \circ \delta\bigr)^\#_i\bigl(f, (g, h)\bigr)
      &= \delta^\#_i\bigl(f,\; \delta^\#_{\operatorname{cod}(f)}(g, h)\bigr) \\
      &= (h \circ g) \circ f.
\end{aligned}
$$

    二者相等恰等价于**复合结合律** $h \circ (g \circ f) = (h \circ g) \circ f$。

反之，给定任意小范畴 $\mathcal{C}$，令 $c_{\mathcal{C}}(y) \coloneqq \sum_{i \in \operatorname{Ob}(\mathcal{C})} y^{\coprod_j \mathcal{C}(i, j)}$、$\varepsilon^\#_i(*) = \mathrm{id}_i$、$\delta_1(i) = (i, \operatorname{cod})$ 与 $\delta^\#_i(f, g) = g \circ f$，将上述所有推导逆向阅读即得 $(\mathbf{Poly}, \triangleleft, y)$ 中的余幺半群。这一对应是严格双射，证毕（进一步地，$\mathbf{Poly}$ 中的余幺半群同态精确对应小范畴间的**余函子**（cofunctors））。

**15.6.** **(1)Haskell 代数效应签名余积 `StateF s :+: LogF :+: AbortF e` 与双处理器实验：**

通过右结合余积 `:+:` 并入异常签名 `AbortF e`，使同一份纯语法树程序 `demoProg` 无需修改任何业务代码，即可分别在“事务回滚”与“保留状态及日志”两种处理器下解释：

```haskell
{-# LANGUAGE DeriveFunctor, TypeOperators #-}

-- 复用第 15 章 Free, StateF, LogF 并扩展异常效应 AbortF
data Free f a = Pure a | Roll (f (Free f a)) deriving Functor
instance Functor f => Applicative (Free f) where
  pure = Pure
  Pure g <*> x = fmap g x
  Roll h <*> x = Roll (fmap (<*> x) h)
instance Functor f => Monad (Free f) where
  Pure a >>= k = k a
  Roll h >>= k = Roll (fmap (>>= k) h)

infixr 6 :+:
data (f :+: g) a = InL (f a) | InR (g a) deriving Functor
data StateF s k  = Get (s -> k) | Put s k deriving Functor
data LogF k      = Tell String k          deriving Functor
data AbortF e k  = Abort e                deriving Functor

type Eff s e = Free (StateF s :+: LogF :+: AbortF e)

getE :: Eff s e s
getE = Roll (InL (Get Pure))

putE :: s -> Eff s e ()
putE s = Roll (InL (Put s (Pure ())))

tellE :: String -> Eff s e ()
tellE m = Roll (InR (InL (Tell m (Pure ()))))

abortE :: e -> Eff s e a
abortE err = Roll (InR (InR (Abort err)))

-- 处理器 1: 异常时回滚状态与日志 (事务语义)
handleRollback :: Eff s e a -> s -> Either e (a, s, [String])
handleRollback (Pure a) s = Right (a, s, [])
handleRollback (Roll (InL (Get k))) s =
  handleRollback (k s) s
handleRollback (Roll (InL (Put s' k))) _ =
  handleRollback k s'
handleRollback (Roll (InR (InL (Tell m k)))) s =
  case handleRollback k s of
    Left e           -> Left e
    Right (a, s', l) -> Right (a, s', m : l)
handleRollback (Roll (InR (InR (Abort e)))) _ = Left e

-- 处理器 2: 异常时保留已修改状态与审计日志 (持久语义)
handlePersist :: Eff s e a -> s -> (Either e a, s, [String])
handlePersist (Pure a) s = (Right a, s, [])
handlePersist (Roll (InL (Get k))) s =
  handlePersist (k s) s
handlePersist (Roll (InL (Put s' k))) _ =
  handlePersist k s'
handlePersist (Roll (InR (InL (Tell m k)))) s =
  let (r, s', l) = handlePersist k s in (r, s', m : l)
handlePersist (Roll (InR (InR (Abort e)))) s = (Left e, s, [])

-- 同一段计算树在两套处理器下的对比测试
demoProg :: Eff Int String Int
demoProg = do
  x <- getE
  putE (x + 1)
  tellE "step1: inc"
  abortE "boom"
  putE (x + 100)
  return x

-- handleRollback demoProg 10 == Left "boom"
-- handlePersist  demoProg 10 == (Left "boom", 11, ["step1: inc"])
```

**运行结果分析**：`abortE "boom"` 的处理器子句均丢弃续体（故 `putE (x + 100)` 永不执行）；`handleRollback` 返回 `Left "boom"`（完全回滚状态与日志），而 `handlePersist` 返回 `(Left "boom", 11, ["step1: inc"])`（完整保留异常前的状态更新 $10 \mapsto 11$ 与审计日志）。

**(2)TypeScript 三段 Moore 状态机流水线与 `composeDepLens` 范畴公理验证：**

```typescript
// 复用第 15 章已定义的 DepLens, composeDepLens, Moore 及仿真函数
function idDepLens<P, D>(): DepLens<P, D, P, D> {
  return { onPos: (i) => i, onDir: (_, d) => d };
}

// 1. 三段串联 Moore 流水线: 限幅器 -> 累加器 -> 阈值报警器
const clamp: Moore<number, number, number> = {
  onPos: (s) => s,
  onDir: (_, x) => Math.max(0, Math.min(10, x))
};
const accum: Moore<number, number, number> = {
  onPos: (s) => s,
  onDir: (s, x) => s + x
};
const alarm: Moore<number, number, string> = {
  onPos: (s) => (s >= 10 ? "HIGH" : "OK"),
  onDir: (_, x) => x
};
const pipe3 = seriesMoore(seriesMoore(clamp, accum), alarm);
const out = runMoore(pipe3, [[0, 0], 0], [4, 15, 3, 2, 1]);
// out === ["OK", "OK", "OK", "OK", "HIGH"] (精确 3 拍 Moore 延迟)

// 2. 验证 composeDepLens 满足严格结合律与左右单位律
const f: DepLens<number, number, string, number> = {
  onPos: (i) => (i % 2 === 0 ? "E" : "O"),
  onDir: (i, d) => i + d
};
const g: DepLens<string, number, boolean, number> = {
  onPos: (s) => s === "E",
  onDir: (s, d) => (s === "E" ? 2 * d : 3 * d + 1)
};
const h: DepLens<boolean, number, number, number> = {
  onPos: (b) => (b ? 1 : 0),
  onDir: (b, d) => (b ? d + 5 : d * d)
};

const lhs = composeDepLens(composeDepLens(f, g), h);
const rhs = composeDepLens(f, composeDepLens(g, h));
const idL = composeDepLens(idDepLens<number, number>(), f);
const idR = composeDepLens(f, idDepLens<string, number>());

for (let i = 0; i < 10; i++) {
  if (lhs.onPos(i) !== rhs.onPos(i)) throw new Error("Assoc pos");
  if (idL.onPos(i) !== f.onPos(i) || idR.onPos(i) !== f.onPos(i)) {
    throw new Error("Id pos");
  }
  for (let d = 0; d < 10; d++) {
    if (lhs.onDir(i, d) !== rhs.onDir(i, d)) {
      throw new Error("Assoc dir");
    }
    if (idL.onDir(i, d) !== f.onDir(i, d)
        || idR.onDir(i, d) !== f.onDir(i, d)) {
      throw new Error("Id dir");
    }
  }
}
```

**运行结果分析**：输入 `[4, 15, 3, 2, 1]` 经 `clamp` 限幅为 $4, 10, \dots$，第 2 拍末累加器达 $14 \ge 10$，经 3 级 Moore 寄存器在第 4 拍输出 `"HIGH"`，全序列为 `["OK", "OK", "OK", "OK", "HIGH"]`；全部 $10 \times 10 = 100$ 组 $(i, d)$ 测试均无异常通过，验证了 $\mathbf{Poly}$ 中依值透镜复合的严格结合律与左右单位律。

## 第 16 章

**16.1.** 设 $\mathcal{B}, \mathcal{F}$ 为任意两个范畴，第一投影函子 $\pi_1 : \mathcal{B} \times \mathcal{F} \to \mathcal{B}$ 将对象 $(I, X)$ 映至 $I$，将态射 $(u, \varphi) : (I, X) \to (J, Y)$ 映至 $u : I \to J$。

**1. 笛卡尔态射的完整刻画。**
断言：态射 $(u, \varphi) : (I, X) \to (J, Y)$ 是 $\pi_1$-笛卡尔态射，**当且仅当** $\varphi : X \to Y$ 是 $\mathcal{F}$ 中的同构。

*充分性（$\Leftarrow$）*：设 $\varphi : X \xrightarrow{\cong} Y$ 在 $\mathcal{F}$ 中同构，逆态射为 $\varphi^{-1} : Y \to X$。任给对象 $(K, Z) \in \mathcal{B} \times \mathcal{F}$、位于 $w : K \to J$ 之上的态射 $(w, \psi) : (K, Z) \to (J, Y)$ 以及满足 $u \circ v = w$ 的底态射 $v : K \to I$。位于 $v$ 之上的态射 $(v, \theta) : (K, Z) \to (I, X)$ 满足复合方程 $(u, \varphi) \circ (v, \theta) = (w, \psi)$，当且仅当

$$
(u \circ v,\; \varphi \circ \theta) = (w, \psi)
  \;\iff\;
  \varphi \circ \theta = \psi.
$$

因 $\varphi$ 可逆，该方程在 $\mathcal{F}$ 中存在唯一解 $\theta = \varphi^{-1} \circ \psi : Z \to X$。于是 $(v, \varphi^{-1} \circ \psi)$ 是唯一位于 $v$ 之上且满足复合条件的态射，故 $(u, \varphi)$ 为 $\pi_1$-笛卡尔态射。

*必要性（$\Rightarrow$）*：设 $(u, \varphi) : (I, X) \to (J, Y)$ 是 $\pi_1$-笛卡尔态射。首先取测试态射 $(u, \mathrm{id}_Y) : (I, Y) \to (J, Y)$ 与 $v = \mathrm{id}_I$（满足 $u \circ \mathrm{id}_I = u$），由笛卡尔性存在唯一位于 $\mathrm{id}_I$ 之上的态射 $(\mathrm{id}_I, \theta) : (I, Y) \to (I, X)$ 使 $(u, \varphi) \circ (\mathrm{id}_I, \theta) = (u, \mathrm{id}_Y)$，比较第二分量即得

$$
\varphi \circ \theta = \mathrm{id}_Y.
$$

其次取测试态射 $(u, \varphi) : (I, X) \to (J, Y)$ 与 $v = \mathrm{id}_I$。注意到位于 $\mathrm{id}_I$ 之上的两条态射 $(\mathrm{id}_I, \theta \circ \varphi)$ 与 $(\mathrm{id}_I, \mathrm{id}_X)$ 均满足

$$
\begin{aligned}
(u, \varphi) \circ (\mathrm{id}_I, \theta \circ \varphi)
  &= (u,\; (\varphi \circ \theta) \circ \varphi) \\
  &= (u, \varphi) = (u, \varphi) \circ (\mathrm{id}_I, \mathrm{id}_X).
\end{aligned}
$$

由笛卡尔提升因子分解的唯一性立得 $\theta \circ \varphi = \mathrm{id}_X$。故 $\varphi$ 在 $\mathcal{F}$ 中同构（也可直接利用命题 16.2(1)，将 $(u, \varphi)$ 与笛卡尔提升 $(u, \mathrm{id}_Y)$ 比较得竖直同构 $(\mathrm{id}_I, \varphi)$）。

**2. 余笛卡尔态射的完整刻画。**
按定义 16.1(4)，$(u, \varphi) : (I, X) \to (J, Y)$ 是 $\pi_1$-余笛卡尔态射，当且仅当 $(u^{\mathrm{op}}, \varphi^{\mathrm{op}})$ 是对偶投影

$$
\pi_1^{\mathrm{op}} : (\mathcal{B} \times \mathcal{F})^{\mathrm{op}} \cong \mathcal{B}^{\mathrm{op}} \times \mathcal{F}^{\mathrm{op}} \to \mathcal{B}^{\mathrm{op}}
$$

的笛卡尔态射。将第 1 步的结论应用于 $(\mathcal{B}^{\mathrm{op}}, \mathcal{F}^{\mathrm{op}})$，这等价于 $\varphi^{\mathrm{op}}$ 在 $\mathcal{F}^{\mathrm{op}}$ 中同构，即**$\varphi : X \to Y$ 是 $\mathcal{F}$ 中的同构**。直接检验亦然：对任意 $(w, \psi) : (I, X) \to (K, Z)$ 与满足 $v \circ u = w$ 的 $v : J \to K$，方程 $(v, \theta) \circ (u, \varphi) = (w, \psi)$ 等价于 $\theta \circ \varphi = \psi$，在 $\varphi$ 可逆时恰有唯一解 $\theta = \psi \circ \varphi^{-1}$。

由此可见，在平凡乘积投影中，笛卡尔态射类与余笛卡尔态射类**完全重合**，均为 $\{(u, \varphi) \mid \varphi \in \mathrm{Iso}(\mathcal{F})\}$。

**3. 验证 $\pi_1$ 是分裂双纤维化。**\nopagebreak

- **分裂纤维化**：对每个 $u : I \to J$ 与 $(J, Y) \in \mathcal{B} \times \mathcal{F}$，选定重索引对象 $u^*(J, Y) \coloneqq (I, Y)$ 与提升
  
$$
\tilde{u}_{(J, Y)} \coloneqq (u, \mathrm{id}_Y) : (I, Y) \to (J, Y).
$$

  因 $\mathrm{id}_Y$ 是同构，由第 1 步知 $\tilde{u}_{(J, Y)}$ 为笛卡尔提升。检验定义 16.1(3) 的严格分裂律：
  
$$
\widetilde{\mathrm{id}_J}_{(J, Y)} = (\mathrm{id}_J, \mathrm{id}_Y) = \mathrm{id}_{(J, Y)},
$$

  且对任意 $I \xrightarrow{u} J \xrightarrow{v} K$ 与 $(K, Z)$，有 $v^*(K, Z) = (J, Z)$，从而
  
$$
\begin{aligned}
\tilde{v}_{(K, Z)} \circ \tilde{u}_{v^*(K, Z)}
    &= (v, \mathrm{id}_Z) \circ (u, \mathrm{id}_Z) \\
    &= (v \circ u, \mathrm{id}_Z) = \widetilde{v \circ u}_{(K, Z)}.
\end{aligned}
$$

  故 $\pi_1$ 是分裂纤维化（对应常值严格索引范畴 $I \mapsto \mathcal{F},\; u^* = \mathrm{id}_{\mathcal{F}}$）。
- **分裂余纤维化**：对每个 $u : I \to J$ 与 $(I, X)$，选定前推对象 $u_!(I, X) \coloneqq (J, X)$ 与余笛卡尔提升
  
$$
\hat{u}_{(I, X)} \coloneqq (u, \mathrm{id}_X) : (I, X) \to (J, X).
$$

  由第 2 步知其确为余笛卡尔提升，且严格满足 $\widehat{\mathrm{id}_I}_{(I, X)} = \mathrm{id}_{(I, X)}$ 以及
  
$$
\begin{aligned}
\hat{v}_{u_!(I, X)} \circ \hat{u}_{(I, X)}
    &= (v, \mathrm{id}_X) \circ (u, \mathrm{id}_X) \\
    &= (v \circ u, \mathrm{id}_X) = \widehat{v \circ u}_{(I, X)}.
\end{aligned}
$$

综上所述，$\pi_1 : \mathcal{B} \times \mathcal{F} \to \mathcal{B}$ 是一个分裂双纤维化。

**16.2.** 已知 $I = \{1, 2, 3\}$，$J = \{a, b\}$，$f(1) = f(2) = a$，$f(3) = b$。先列出 $f$ 在 $J$ 各点上的纤维：

$$
f^{-1}(\{a\}) = \{1, 2\}, \qquad f^{-1}(\{b\}) = \{3\}.
$$

在子对象超教义 $\operatorname{Sub}(\mathbf{Set}) \to \mathbf{Set}$ 中，对任意 $A \subseteq I$，存在像与全称像的显式公式为：

$$
\begin{aligned}
\exists_f(A) &= \{j \in J \mid f^{-1}(\{j\}) \cap A \neq \emptyset\} = f(A), \\
  \forall_f(A) &= \{j \in J \mid f^{-1}(\{j\}) \subseteq A\}.
\end{aligned}
$$

**1. 对 $A_1 = \{1\}$ 的计算。**

- **存在像 $\exists_f(A_1)$**：因 $f(1) = a$，有 $f^{-1}(\{a\}) \cap A_1 = \{1\} \neq \emptyset$ 且 $f^{-1}(\{b\}) \cap A_1 = \emptyset$，故
  
$$
\exists_f(A_1) = \{a\}.
$$
- **全称像 $\forall_f(A_1)$**：检验 $J$ 中每个元素：
  
- 对 $j = a$：纤维 $f^{-1}(\{a\}) = \{1, 2\}$ 含元素 $2 \notin A_1$，故 $f^{-1}(\{a\})$ 不包含于 $A_1$，从而 $a \notin \forall_f(A_1)$；
- 对 $j = b$：纤维 $f^{-1}(\{b\}) = \{3\}$ 含元素 $3 \notin A_1$，故 $b \notin \forall_f(A_1)$。

  因此
  
$$
\forall_f(A_1) = \emptyset.
$$

  （可验证伴随性 $f^{-1}(S) \subseteq \{1\} \iff S = \emptyset$，与 $\forall_f(A_1) = \emptyset$ 吻合。）

**2. 对 $A_2 = \{1, 2\}$ 的计算。**

- **存在像 $\exists_f(A_2)$**：$f(\{1, 2\}) = \{a\}$，故
  
$$
\exists_f(A_2) = \{a\}.
$$
- **全称像 $\forall_f(A_2)$**：
  
- 对 $j = a$：纤维 $f^{-1}(\{a\}) = \{1, 2\} \subseteq A_2$，故 $a \in \forall_f(A_2)$；
- 对 $j = b$：纤维 $f^{-1}(\{b\}) = \{3\}$ 不包含于 $A_2$，故 $b \notin \forall_f(A_2)$。

  因此
  
$$
\forall_f(A_2) = \{a\}.
$$

  （对比可见：$A_1$ 在 $a$ 的纤维上不饱和，致使 $\forall_f(A_1) = \emptyset \neq \{a\} = \exists_f(A_1)$；而 $A_2 = f^{-1}(\{a\})$ 恰为饱和子集，故 $\forall_f(A_2) = \exists_f(A_2) = \{a\}$。）

**3. 验证 Frobenius 互反律（命题 16.13）。**
取 $B = \{a\} \subseteq J$，先求逆像 $f^{-1}(B) = \{1, 2\}$。分别计算等式两端：

$$
\begin{aligned}
\text{左端} &= \exists_f\bigl(A_1 \cap f^{-1}(B)\bigr)
  = \exists_f\bigl(\{1\} \cap \{1, 2\}\bigr) \\
  &= \exists_f(\{1\}) = \{a\}, \\
  \text{右端} &= \exists_f(A_1) \cap B
  = \{a\} \cap \{a\} = \{a\}.
\end{aligned}
$$

两端严格相等，即 $\exists_f(A_1 \cap f^{-1}(B)) = \exists_f(A_1) \cap B$ 成立。（同理，若另取 $B' = \{b\}$，则 $f^{-1}(B') = \{3\}$，左端 $\exists_f(\{1\} \cap \{3\}) = \emptyset$，右端 $\{a\} \cap \{b\} = \emptyset$，亦相等。）

**16.3.** 设 $p : \mathcal{E} \to \mathcal{B}$ 是 Grothendieck 纤维化。为每对 $(u : I \to J,\; Y \in \mathcal{E}_J)$ 选定一个笛卡尔提升 $\tilde{u}_Y : u^*(Y) \to Y$，从而得到重索引函子 $u^* : \mathcal{E}_J \to \mathcal{E}_I$（对竖直态射 $k : Y \to Y'$，$u^*(k)$ 由 $\tilde{u}_{Y'} \circ u^*(k) = k \circ \tilde{u}_Y$ 唯一确定）。

先记一个核心辅助事实：对任意底态射 $u : I \to J$、$X \in \mathcal{E}_I$ 与 $Y \in \mathcal{E}_J$，记 $\operatorname{Hom}_u(X, Y) \coloneqq \{g \in \operatorname{Hom}_{\mathcal{E}}(X, Y) \mid p(g) = u\}$。由 $\tilde{u}_Y$ 的笛卡尔泛性质（取底分解 $u = u \circ \mathrm{id}_I$），后复合 $\tilde{u}_Y$ 诱导双射

$$
\begin{aligned}
\Phi_{X, Y} : \operatorname{Hom}_{\mathcal{E}_I}(X, u^*(Y)) &\xrightarrow{\;\cong\;} \operatorname{Hom}_u(X, Y), \\
  \alpha &\longmapsto \tilde{u}_Y \circ \alpha.
\end{aligned}
$$

对任意竖直态射 $k : Y \to Y'$，由 $k \circ (\tilde{u}_Y \circ \alpha) = \tilde{u}_{Y'} \circ (u^*(k) \circ \alpha)$ 知 $\Phi_{X, Y}$ 关于 $Y \in \mathcal{E}_J$ 自然。

**必要性（$\Rightarrow$）**：设 $p : \mathcal{E} \to \mathcal{B}$ 是双纤维化（即同时为余纤维化）。固定 $u : I \to J$ 与 $X \in \mathcal{E}_I$，取 $u$ 在 $X$ 处的余笛卡尔提升 $c : X \to u_!(X)$（其中 $u_!(X) \in \mathcal{E}_J$，$p(c) = u$）。对任意 $Y \in \mathcal{E}_J$ 与任意 $g \in \operatorname{Hom}_u(X, Y)$，由于 $p(g) = u = \mathrm{id}_J \circ u$，由 $c$ 的余笛卡尔泛性质，存在唯一位于 $\mathrm{id}_J$ 之上的竖直态射 $h \in \operatorname{Hom}_{\mathcal{E}_J}(u_!(X), Y)$ 使 $h \circ c = g$。因此预复合 $c$ 给出关于 $Y \in \mathcal{E}_J$ 自然的双射

$$
\begin{aligned}
\Psi_{X, Y} : \operatorname{Hom}_{\mathcal{E}_J}(u_!(X), Y) &\xrightarrow{\;\cong\;} \operatorname{Hom}_u(X, Y), \\
  h &\longmapsto h \circ c.
\end{aligned}
$$

复合 $\Phi_{X, Y}^{-1} \circ \Psi_{X, Y}$ 即得关于 $Y \in \mathcal{E}_J$ 自然的双射

$$
\operatorname{Hom}_{\mathcal{E}_J}(u_!(X), Y) \;\cong\; \operatorname{Hom}_u(X, Y) \;\cong\; \operatorname{Hom}_{\mathcal{E}_I}(X, u^*(Y)).
$$

即对每个 $X \in \mathcal{E}_I$，函子 $Y \mapsto \operatorname{Hom}_{\mathcal{E}_I}(X, u^*(Y))$ 皆由 $u_!(X) \in \mathcal{E}_J$ 表示（泛元素为 $\eta_X \coloneqq \Phi_{X, u_!(X)}^{-1}(c) : X \to u^*(u_!(X))$）。由伴随的逐点可表刻画（第 6 章），$X \mapsto u_!(X)$ 唯一延拓为函子 $u_! : \mathcal{E}_I \to \mathcal{E}_J$ 且满足 $u_! \dashv u^*$。

**充分性（$\Leftarrow$）**：设对 $\mathcal{B}$ 中每个态射 $u : I \to J$，重索引函子 $u^* : \mathcal{E}_J \to \mathcal{E}_I$ 皆存在左伴随 $u_! : \mathcal{E}_I \to \mathcal{E}_J$，记其单位自然变换为 $\eta^u : \mathrm{id}_{\mathcal{E}_I} \Rightarrow u^* u_!$。

固定 $u : I \to J$ 与 $X \in \mathcal{E}_I$，构造位于 $u$ 之上的候选态射

$$
c \coloneqq \tilde{u}_{u_!(X)} \circ \eta^u_X :
  X \xrightarrow{\;\eta^u_X\;} u^*(u_!(X)) \xrightarrow{\;\tilde{u}_{u_!(X)}\;} u_!(X).
$$

显然 $p(c) = u \circ \mathrm{id}_I = u$。为证 $p$ 是余纤维化，必须严格验证 $c$ 是**强余笛卡尔态射**（不仅对竖直目标，而是对任意底态射 $v : J \to K$ 均满足泛性质）：

任取 $Z \in \mathcal{E}_K$、位于 $w = p(g) : I \to K$ 之上的态射 $g : X \to Z$，以及满足 $v \circ u = w$ 的底态射 $v : J \to K$：

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["u^*(u_!(X))"]
    n0_2["u^*(v^*(Z))"]
    n1_1["u_!(X)"]
    n1_2["v^*(Z)"]
    n2_2["Z"]
    n0_0 -->|"η^u_X"| n0_1
    n0_0 -->|"c"| n1_1
    n0_1 -->|"\tildeu_u_!(X)"| n1_1
    n0_1 -->|"u^*(\barh)"| n0_2
    n0_2 -->|"\tildeu_v^*(Z)"| n1_2
    n1_1 -.->|"\barh"| n1_2
    n1_1 -.->|"h"| n2_2
    n1_2 -->|"\tildev_Z"| n2_2
```

1. 由 $\tilde{v}_Z : v^*(Z) \to Z$ 的笛卡尔性，位于 $v$ 之上的态射 $h : u_!(X) \to Z$ 与竖直态射 $\bar{h} : u_!(X) \to v^*(Z)$ 经 $h = \tilde{v}_Z \circ \bar{h}$ 一一对应。
2. 由命题 16.2(3)（笛卡尔态射对复合封闭），复合态射
  
$$
\tilde{v}_Z \circ \tilde{u}_{v^*(Z)} : u^*(v^*(Z)) \to Z
$$

  是位于 $v \circ u = w$ 之上的笛卡尔态射。因 $g : X \to Z$ 位于 $w = w \circ \mathrm{id}_I$ 之上，存在**唯一**竖直态射 $\alpha : X \to u^*(v^*(Z))$ 使
  
$$
g = \tilde{v}_Z \circ \tilde{u}_{v^*(Z)} \circ \alpha.
$$
3. 对任意位于 $v$ 之上的 $h = \tilde{v}_Z \circ \bar{h}$，利用重索引函子定义式 $\bar{h} \circ \tilde{u}_{u_!(X)} = \tilde{u}_{v^*(Z)} \circ u^*(\bar{h})$，计算得
  
$$
\begin{aligned}
h \circ c
    &= \tilde{v}_Z \circ \bar{h} \circ \tilde{u}_{u_!(X)} \circ \eta^u_X \\
    &= \bigl(\tilde{v}_Z \circ \tilde{u}_{v^*(Z)}\bigr) \circ \bigl(u^*(\bar{h}) \circ \eta^u_X\bigr).
\end{aligned}
$$
4. 因为 $u^*(\bar{h}) \circ \eta^u_X$ 与 $\alpha$ 皆为 $\mathcal{E}_I$ 中的竖直态射，且 $\tilde{v}_Z \circ \tilde{u}_{v^*(Z)}$ 笛卡尔，由笛卡尔因子分解的唯一性立得
  
$$
h \circ c = g \;\iff\; u^*(\bar{h}) \circ \eta^u_X = \alpha.
$$
5. 由伴随 $u_! \dashv u^*$ 单位 $\eta^u_X$ 的泛性质，对给定的 $\alpha \in \operatorname{Hom}_{\mathcal{E}_I}(X, u^*(v^*(Z)))$，存在**唯一**竖直态射 $\bar{h} \in \operatorname{Hom}_{\mathcal{E}_J}(u_!(X), v^*(Z))$ 使 $u^*(\bar{h}) \circ \eta^u_X = \alpha$。

综合第 1、4、5 步，存在**唯一**位于 $v$ 之上的态射 $h = \tilde{v}_Z \circ \bar{h} : u_!(X) \to Z$ 满足 $h \circ c = g$。故 $c$ 是 $u$ 在 $X$ 处的余笛卡尔提升，从而 $p$ 是余纤维化，即双纤维化。

**16.4.** 按例 16.6(2)，$p : \mathcal{E} \to \mathcal{B}$ 为离散纤维化，是指 $p$ 是 Grothendieck 纤维化且对每个 $I \in \mathcal{B}$，纤维范畴 $\mathcal{E}_I = p^{-1}(I)$ 都是离散范畴（即 $\mathcal{E}$ 中仅有的竖直态射为各对象的恒等态射 $\mathrm{id}_X$）。

**(1)证明 $\mathcal{E}$ 中的每个态射都是笛卡尔态射。**
任取 $\mathcal{E}$ 中态射 $f : X \to Y$，记 $u \coloneqq p(f) : I \to J$（其中 $I = p(X)$，$J = p(Y)$）。因 $p$ 为纤维化，存在 $u : I \to J$ 在 $Y$ 处的笛卡尔提升 $f' : X' \to Y$（其中 $X' \in \mathcal{E}_I$，$p(f') = u$）。因为 $p(f) = u = u \circ \mathrm{id}_I$，由 $f'$ 的笛卡尔性，存在唯一竖直态射 $h : X \to X'$（$p(h) = \mathrm{id}_I$）使 $f' \circ h = f$。由于纤维 $\mathcal{E}_I$ 是离散范畴，其中唯一的态射是恒等态射，故必有 $X = X'$ 且 $h = \mathrm{id}_X$，从而

$$
f = f' \circ \mathrm{id}_X = f'.
$$

因此 $f$ 本身就是笛卡尔态射。

由此立刻导出离散纤维化的**严格唯一提升性质**：对任意 $Y \in \mathcal{E}$ 与底态射 $u : I \to p(Y)$，不仅存在位于 $u$ 之上、以 $Y$ 为余域的态射 $\tilde{u}_Y : u^*(Y) \to Y$，而且若 $f_1 : X_1 \to Y$ 与 $f_2 : X_2 \to Y$ 皆位于 $u$ 之上，则由上述结论两者皆为笛卡尔提升；按命题 16.2(1) 存在竖直同构 $\theta : X_1 \xrightarrow{\cong} X_2$ 使 $f_2 \circ \theta = f_1$，再由 $\mathcal{E}_I$ 离散必得 $X_1 = X_2$、$\theta = \mathrm{id}_{X_1}$ 与 $f_1 = f_2$。

**(2)证明 $\mathcal{E}$ 有终对象 $\iff$ 对应预层 $F : \mathcal{B}^{\mathrm{op}} \to \mathbf{Set}$ 可表。**
在推论 16.11 的等价下，对应预层 $F : \mathcal{B}^{\mathrm{op}} \to \mathbf{Set}$ 定义为：

$$
\begin{aligned}
F(I) &\coloneqq \operatorname{Ob}(\mathcal{E}_I), \\
  F(u)(Y) &\coloneqq u^*(Y) \qquad (u : I \to J,\; Y \in F(J)),
\end{aligned}
$$

其中 $u^*(Y)$ 是上述严格唯一提升 $\tilde{u}_Y : u^*(Y) \to Y$ 的定义域。因提升严格唯一，故 $\mathrm{id}_I^*(Y) = Y$ 与 $(v \circ u)^*(Z) = u^*(v^*(Z))$ 严格成立，$F$ 确为逆变函子且 $\mathcal{E} \cong \int_{\mathcal{B}} F$。

*必要性（$\Rightarrow$）*：设 $T \in \operatorname{Ob}(\mathcal{E})$ 是 $\mathcal{E}$ 的终对象，记 $C \coloneqq p(T) \in \operatorname{Ob}(\mathcal{B})$，对每个 $X \in \mathcal{E}$ 记唯一态射为 $!_X : X \to T$。对每个 $I \in \mathcal{B}$，构造一对映射

$$
\begin{aligned}
\varphi_I : F(I) &\to \operatorname{Hom}_{\mathcal{B}}(I, C), & X &\mapsto p(!_X), \\
  \psi_I : \operatorname{Hom}_{\mathcal{B}}(I, C) &\to F(I), & u &\mapsto u^*(T) = F(u)(T).
\end{aligned}
$$

检验 $\varphi_I$ 与 $\psi_I$ 互逆：

- 对任意 $X \in F(I)$，记 $u = p(!_X) : I \to C$。则 $!_X : X \to T$ 位于 $u$ 之上且余域为 $T$，由严格唯一提升性质必有 $X = u^*(T) = \psi_I(\varphi_I(X))$；
- 对任意 $u \in \operatorname{Hom}_{\mathcal{B}}(I, C)$，唯一提升 $\tilde{u}_T : u^*(T) \to T$ 是 $\mathcal{E}$ 中射向终对象 $T$ 的态射，故 $\tilde{u}_T = !_{u^*(T)}$，从而 $\varphi_I(\psi_I(u)) = p(!_{u^*(T)}) = p(\tilde{u}_T) = u$。

检验 $\psi$ 的自然性：对任意 $v : K \to I$ 与 $u \in \operatorname{Hom}_{\mathcal{B}}(I, C)$，有

$$
\psi_K(u \circ v) = (u \circ v)^*(T) = v^*(u^*(T)) = F(v)(\psi_I(u)).
$$

于是 $\psi : \operatorname{Hom}_{\mathcal{B}}(-, C) \xrightarrow{\cong} F$ 为自然同构，故 $F$ 是可表预层。

*充分性（$\Leftarrow$）*：设 $F$ 可表，即存在 $C \in \operatorname{Ob}(\mathcal{B})$ 与自然同构 $\theta : \operatorname{Hom}_{\mathcal{B}}(-, C) \xrightarrow{\cong} F$。令

$$
T \coloneqq \theta_C(\mathrm{id}_C) \in F(C) = \operatorname{Ob}(\mathcal{E}_C).
$$

由 $\theta$ 的自然性（米田公式），对任意底态射 $u : I \to C$ 均有

$$
\theta_I(u) = \theta_I(\mathrm{id}_C \circ u) = F(u)(\theta_C(\mathrm{id}_C)) = u^*(T).
$$

下面验证 $T$ 是 $\mathcal{E}$ 的终对象。任取 $X \in \operatorname{Ob}(\mathcal{E})$，记 $I \coloneqq p(X)$，则 $X \in F(I)$：

- **存在性**：因 $\theta_I : \operatorname{Hom}_{\mathcal{B}}(I, C) \to F(I)$ 是双射，取 $u \coloneqq \theta_I^{-1}(X) : I \to C$，则 $u^*(T) = \theta_I(u) = X$，故 $u$ 在 $T$ 处的唯一提升 $\tilde{u}_T : X \to T$ 给出了从 $X$ 到 $T$ 的态射；
- **唯一性**：若 $g : X \to T$ 是 $\mathcal{E}$ 中任意态射，记 $v \coloneqq p(g) : I \to C$。由严格唯一提升性质知 $X = v^*(T) = \theta_I(v)$ 且 $g = \tilde{v}_T$。由于 $\theta_I$ 为单射且 $\theta_I(v) = X = \theta_I(u)$，立得 $v = u$，进而 $g = \tilde{v}_T = \tilde{u}_T$。

故 $T$ 是 $\mathcal{E}$ 的终对象，证毕。

**16.5.** 设 $\mathcal{C}$ 为局部笛卡尔闭范畴（定义 16.16）。

**(1)$f^*$ 同时保持所有存在的极限与余极限。**
由定理 16.17，对任意态射 $f : I \to J$，拉回函子 $f^* : \mathcal{C}/J \to \mathcal{C}/I$ 同时具有左伴随 $\Sigma_f$ 与右伴随 $\Pi_f$，即构成伴随三元组 $\Sigma_f \dashv f^* \dashv \Pi_f$。

- 因 $f^*$ 是 $\Sigma_f$ 的**右伴随**，由第 6 章右伴随保极限定理（RAPL），$f^*$ 保持 $\mathcal{C}/J$ 中所有存在的极限；
- 因 $f^*$ 同时是 $\Pi_f$ 的**左伴随**，由第 6 章左伴随保余极限定理（LAPC），$f^*$ 保持 $\mathcal{C}/J$ 中所有存在的余极限。

**(2)两个高阶 Beck–Chevalley 自然同构。**
设给定 $\mathcal{C}$ 中的拉回方块 $g \circ f' = f \circ g'$（底边 $f : I \to J$，右边 $g : J' \to J$，顶边 $f' : I' \to J'$，左边 $g' : I' \to I$）。

**第一步：证 $\Sigma_{g'} \circ (f')^* \cong f^* \circ \Sigma_g$（拉回拼接引理）。**
对任意对象 $q : A \to J'$（属于 $\mathcal{C}/J'$），作 $q$ 沿 $f'$ 的拉回方块（上方方块），与原拉回方块（下方方块）纵向拼接如下：

```mermaid
flowchart LR
    n0_0["P"]
    n0_1["A"]
    n1_0["I'"]
    n1_1["J'"]
    n2_0["I"]
    n2_1["J"]
    n0_0 -->|"k"| n0_1
    n0_0 -->|"p'"| n1_0
    n0_1 -->|"q"| n1_1
    n1_0 -->|"f'"| n1_1
    n1_0 -->|"g'"| n2_0
    n1_1 -->|"g"| n2_1
    n2_0 -->|"f"| n2_1
```

其中 $(P \xrightarrow{p'} I') = (f')^*(q)$，故 $\Sigma_{g'}((f')^*(q)) = (P \xrightarrow{g' \circ p'} I)$；而 $\Sigma_g(q) = (A \xrightarrow{g \circ q} J)$。下面直接验证外围大矩形是拉回方块（即拉回拼接引理）：

任给锥 $x : X \to I$ 与 $y : X \to A$ 满足 $f \circ x = (g \circ q) \circ y = g \circ (q \circ y)$。

- **存在性**：由下方拉回方块，存在唯一 $z : X \to I'$ 使 $g' \circ z = x$ 且 $f' \circ z = q \circ y$；再由上方拉回方块，存在唯一 $w : X \to P$ 使 $p' \circ w = z$ 且 $k \circ w = y$。于是 $(g' \circ p') \circ w = g' \circ z = x$ 且 $k \circ w = y$。
- **唯一性**：若另有 $w' : X \to P$ 满足 $(g' \circ p') \circ w' = x$ 与 $k \circ w' = y$，则 $f' \circ (p' \circ w') = q \circ k \circ w' = q \circ y$。先由下方拉回唯一性得 $p' \circ w' = z$，再由上方拉回唯一性得 $w' = w$。

因此外围大矩形是 $g \circ q = \Sigma_g(q)$ 沿 $f$ 的拉回方块。记所选定的 $f^*(\Sigma_g(q))$ 为拉回对象 $Q \xrightarrow{r} I$（配第二投影 $\tilde{k} : Q \to A$）。由拉回泛性质的唯一同构，存在唯一态射 $\beta_q : P \xrightarrow{\cong} Q$ 使 $r \circ \beta_q = g' \circ p'$（即 $\beta_q$ 为 $\mathcal{C}/I$ 中的同构 $\Sigma_{g'}((f')^*(q)) \xrightarrow{\cong} f^*(\Sigma_g(q))$）且 $\tilde{k} \circ \beta_q = k$。

*自然性检验*：设 $\alpha : (q_1 : A_1 \to J') \to (q_2 : A_2 \to J')$ 是 $\mathcal{C}/J'$ 中态射（$q_2 \circ \alpha = q_1$）。比较两条 $\mathcal{C}/I$ 中态射

$$
\beta_{q_2} \circ \Sigma_{g'}((f')^*(\alpha)), \quad
  f^*(\Sigma_g(\alpha)) \circ \beta_{q_1} : P_1 \to Q_2.
$$

两者皆为 $\mathcal{C}/I$ 中态射，故经 $r_2 : Q_2 \to I$ 复合相等；又经 $\tilde{k}_2 : Q_2 \to A_2$ 复合时，按拉回诱导态射的定义分别有

$$
\begin{aligned}
\tilde{k}_2 \circ \beta_{q_2} \circ (f')^*(\alpha) &= k_2 \circ (f')^*(\alpha) = \alpha \circ k_1, \\
  \tilde{k}_2 \circ f^*(\Sigma_g(\alpha)) \circ \beta_{q_1} &= \alpha \circ \tilde{k}_1 \circ \beta_{q_1} = \alpha \circ k_1.
\end{aligned}
$$

由拉回 $Q_2$ 的唯一性即得两态射相等，从而 $\beta : \Sigma_{g'} \circ (f')^* \xrightarrow{\cong} f^* \circ \Sigma_g$ 是自然同构。

**第二步：证 $\Pi_{g'} \circ (f')^* \cong f^* \circ \Pi_g$（转置拉回方块 + 右伴随唯一性）。**
注意到拉回方块关于主对角线完全对称：将 $(f, f')$ 与 $(g, g')$ 互换，方块 $f \circ g' = g \circ f'$ 仍是 $\mathcal{C}$ 中的拉回方块。因此对转置后的拉回方块直接应用第一步的结论，立得对称的自然同构：

$$
\Sigma_{f'} \circ (g')^* \;\cong\; g^* \circ \Sigma_f : \mathcal{C}/I \to \mathcal{C}/J'.
$$

现在对等式两端分别计算右伴随（利用伴随复合法则：$L_1 \dashv R_1$ 且 $L_2 \dashv R_2 \implies L_1 \circ L_2 \dashv R_2 \circ R_1$）：

- 由 $\Sigma_{f'} \dashv (f')^*$ 与 $(g')^* \dashv \Pi_{g'}$，左端的右伴随为 $\Pi_{g'} \circ (f')^*$；
- 由 $g^* \dashv \Pi_g$ 与 $\Sigma_f \dashv f^*$，右端的右伴随为 $f^* \circ \Pi_g$。

具体地，对任意 $p \in \mathcal{C}/I$ 与 $q \in \mathcal{C}/J'$，有关于 $(p, q)$ 自然的双射链：

$$
\begin{aligned}
\operatorname{Hom}_{\mathcal{C}/I}\bigl(p,\; \Pi_{g'}((f')^*(q))\bigr)
  &\cong \operatorname{Hom}_{\mathcal{C}/I'}\bigl((g')^*(p),\; (f')^*(q)\bigr) \\
  &\cong \operatorname{Hom}_{\mathcal{C}/J'}\bigl(\Sigma_{f'}((g')^*(p)),\; q\bigr) \\
  &\cong \operatorname{Hom}_{\mathcal{C}/J'}\bigl(g^*(\Sigma_f(p)),\; q\bigr) \\
  &\cong \operatorname{Hom}_{\mathcal{C}/J}\bigl(\Sigma_f(p),\; \Pi_g(q)\bigr) \\
  &\cong \operatorname{Hom}_{\mathcal{C}/I}\bigl(p,\; f^*(\Pi_g(q))\bigr).
\end{aligned}
$$

由右伴随在唯一自然同构意义下的唯一性（米田引理），即得自然同构

$$
\Pi_{g'} \circ (f')^* \;\cong\; f^* \circ \Pi_g : \mathcal{C}/J' \to \mathcal{C}/I.
$$

**16.6.** 在 JavaScript/TypeScript 中，普通 `Set<[number, number]>` 按对象引用而非值相等性判重。为此我们以承载类型 `FinSetObj<T>`（配备元素列表与规范字符串键 `key`）表示有限集，用键集合 `ReadonlySet<string>` 表示子对象；由此安全、精确地实现 $\operatorname{Sub}(\mathbf{FinSet})$ 上的交 $\land$、Heyting 蕴含 $\Rightarrow$、重索引 $f^*$、存在像 $\exists_f$ 与全称像 $\forall_f$，并穷举验证三元集 $X = \{0, 1, 2\}$ 上的 Lawvere 等词自反性、全部 $2^3 = 8$ 个谓词的 Leibniz 代换律及其 Heyting 转置形式。

```typescript
// 有限集承载对象: 元素列表与规范字符串键 (避免元组引用比较陷阱)
interface FinSetObj<T> {
  readonly elems: readonly T[];
  readonly key: (x: T) => string;
}
type SubSet = ReadonlySet<string>;

const top = <T>(I: FinSetObj<T>): SubSet =>
  new Set(I.elems.map(I.key));

const meet = (A: SubSet, B: SubSet): SubSet =>
  new Set([...A].filter(k => B.has(k)));

// Heyting 蕴含: A => B 等于 (I 减 A) 并 B
const implies = <T>(
  I: FinSetObj<T>, A: SubSet, B: SubSet
): SubSet =>
  new Set(
    I.elems.map(I.key).filter(k => !A.has(k) || B.has(k))
  );

const leq = (A: SubSet, B: SubSet): boolean =>
  [...A].every(k => B.has(k));

// 重索引 f*, 存在像 exists f 与全称像 forall f
function preImg<I, J>(
  dom: FinSetObj<I>, cod: FinSetObj<J>,
  f: (i: I) => J, B: SubSet
): SubSet {
  return new Set(
    dom.elems
      .filter(i => B.has(cod.key(f(i))))
      .map(dom.key)
  );
}

function existsImg<I, J>(
  dom: FinSetObj<I>, cod: FinSetObj<J>,
  f: (i: I) => J, A: SubSet
): SubSet {
  return new Set(
    dom.elems
      .filter(i => A.has(dom.key(i)))
      .map(i => cod.key(f(i)))
  );
}

function forallImg<I, J>(
  dom: FinSetObj<I>, cod: FinSetObj<J>,
  f: (i: I) => J, A: SubSet
): SubSet {
  return new Set(
    cod.elems
      .filter(j => {
        const kj = cod.key(j);
        return dom.elems.every(
          i => cod.key(f(i)) !== kj || A.has(dom.key(i))
        );
      })
      .map(cod.key)
  );
}

// 1. 构造三元集 X = [0, 1, 2], 积 X x X, 对角线与两投影
const X: FinSetObj<number> = {
  elems: [0, 1, 2], key: n => String(n)
};
const pairs: [number, number][] = [];
for (const x of X.elems)
  for (const y of X.elems) pairs.push([x, y]);
const XX: FinSetObj<[number, number]> = {
  elems: pairs, key: p => p[0] + "," + p[1]
};
const diag = (x: number): [number, number] => [x, x];
const pi1 = (p: [number, number]): number => p[0];
const pi2 = (p: [number, number]): number => p[1];

// 2. 按 Lawvere 等词公式构造 EqX = exists diag (top X)
const EqX = existsImg(X, XX, diag, top(X));

// 3. 验证自反性: top X <= diag*(EqX)
const reflOk = leq(top(X), preImg(X, XX, diag, EqX));

// 4. 遍历 X 上全部 8 个谓词, 验证 Leibniz 代换律与 Heyting 转置
const allSubsX: SubSet[] = [];
for (let mask = 0; mask < 8; mask++) {
  allSubsX.push(new Set(
    X.elems
      .filter((_, idx) => (mask & (1 << idx)) !== 0)
      .map(X.key)
  ));
}

let leibnizOk = true;
let heytingOk = true;
for (const psi of allSubsX) {
  const p1 = preImg(XX, X, pi1, psi);
  const p2 = preImg(XX, X, pi2, psi);
  // Leibniz 代换律: EqX cap pi1*(psi) <= pi2*(psi)
  if (!leq(meet(EqX, p1), p2)) leibnizOk = false;
  // Heyting 转置检验: top X <= diag*(phi) 且 EqX <= phi
  const phi = implies(XX, p1, p2);
  const diagOk = leq(top(X), preImg(X, XX, diag, phi));
  if (!diagOk || !leq(EqX, phi)) heytingOk = false;
}

// 5. 检验全称像右伴随律: pi1*(B) <= A 当且仅当 B <= forall pi1 (A)
const sampleA: SubSet = new Set(["0,0", "0,1", "0,2", "1,1"]);
const fa = forallImg(XX, X, pi1, sampleA);
const forallAdjOk = allSubsX.every(
  B => leq(preImg(XX, X, pi1, B), sampleA) === leq(B, fa)
);

console.log({
  eqElems: [...EqX],       // ["0,0", "1,1", "2,2"]
  forallSample: [...fa],   // ["0"]
  reflOk,                  // true
  leibnizOk,               // true
  heytingOk,               // true
  forallAdjOk              // true
});
```

**运行结果分析**：代码输出 `eqElems = ["0,0", "1,1", "2,2"]`，恰好恢复三元集上的对角相等关系 $\{(0,0), (1,1), (2,2)\}$；`reflOk`、`leibnizOk`、`heytingOk` 与 `forallAdjOk` 全部返回 `true`，严格验证了命题 16.14 中的自反性、Leibniz 代换律与伴随结构。

## 第 17 章

**17.1.** 将（交换或非交换）幺半群 $(M, \cdot, 1)$ 视为单对象范畴 $\mathcal{B}M$：唯一对象记作 $\bullet$，态射集 $\operatorname{Hom}_{\mathcal{B}M}(\bullet, \bullet) = M$，恒等态射 $\mathrm{id}_\bullet = 1$，复合 $g \circ f \coloneqq g \cdot f$。令待求逆态射类 $W \coloneqq S \subseteq M$。

**1. 右分式演算公理 (RF1)–(RF3) 的代数翻译。**
将定义 17.2 逐条代入单对象范畴 $\mathcal{B}M$：

- **(RF1)**：$W$ 含恒等态射 $\mathrm{id}_\bullet$ 且对复合封闭，恰好化为 $1 \in S$ 且对任意 $s_1, s_2 \in S$ 有 $s_1 s_2 \in S$，即 $S$ 是 $M$ 含单位元的子幺半群（乘法闭集），与题设完全吻合。
- **(RF2)（右 Ore 条件）**：任意图 $\bullet \xrightarrow{f} \bullet \xleftarrow{t} \bullet$（$f \in M,\; t \in S$）存在 $s \in S$ 与 $g \in M$ 使 $f \circ s = t \circ g$，恰好化为经典代数学中的**右 Ore 条件**：
  
$$
\forall\, f \in M,\; \forall\, t \in S,\quad
    \exists\, s \in S,\; \exists\, g \in M \text{ 使得 } fs = tg
$$

  （直观即 $t^{-1} f = g s^{-1}$，总能将左分式化为右分式；当 $M$ 交换时取 $s = t,\; g = f$ 自动成立）。
- **(RF3)（右消去律）**：若 $f, g \in M$ 存在 $t \in S$ 使 $t \circ f = t \circ g$，则存在 $s \in S$ 使 $f \circ s = g \circ s$，恰好化为经典**右 Ore 消去律**：
  
$$
\forall\, f, g \in M,\; \forall\, t \in S,\quad
    tf = tg \implies \exists\, s \in S \text{ 使得 } fs = gs
$$

  （当 $M$ 交换时取 $s = t$ 自动成立；当 $S$ 由左可消元构成时亦自动成立）。

**2. 屋顶模型精准复现经典分式幺半群 $M[S^{-1}]$。**
局部化范畴 $\mathcal{B}M[S^{-1}]$ 仍是单对象范畴，其自同态幺半群 $\operatorname{End}_{\mathcal{B}M[S^{-1}]}(\bullet)$ 按定理 17.3 逐项对照如下：

- **元素（右分式）**：屋顶 $\bullet \xleftarrow{s} \bullet \xrightarrow{f} \bullet$ 即序对 $(s, f) \in S \times M$，对应形式右分式 $f s^{-1}$。
- **等价关系**：$(s_1, f_1) \sim (s_2, f_2)$ 当且仅当存在 $u_1, u_2 \in M$ 使 $s_1 u_1 = s_2 u_2 \in S$ 且 $f_1 u_1 = f_2 u_2$。在非交换情形下，这正是右乘 $u_1, u_2$ 化为公共右分母 $r = s_1 u_1 = s_2 u_2 \in S$ 后比较分子的经典 Ore 等价定义。

  特别地，当 $M$ 为**交换幺半群**时，上述条件等价于经典的交叉相乘关系
  
$$
\exists\, t \in S \text{ 使得 } t f_1 s_2 = t f_2 s_1.
$$

  证明如下：（$\Rightarrow$）若 $s_1 u_1 = s_2 u_2 \eqqcolon r \in S$ 且 $f_1 u_1 = f_2 u_2$，利用交换律有
  
$$
\begin{aligned}
r f_1 s_2 &= (s_1 u_1) f_1 s_2 = s_1 (f_1 u_1) s_2 \\
              &= s_1 (f_2 u_2) s_2 = (s_2 u_2) f_2 s_1 = r f_2 s_1,
\end{aligned}
$$

  取 $t \coloneqq r \in S$ 即可。（$\Leftarrow$）若存在 $t \in S$ 使 $t f_1 s_2 = t f_2 s_1$，取 $u_1 \coloneqq t s_2,\; u_2 \coloneqq t s_1$，则 $s_1 u_1 = t s_1 s_2 = s_2 u_2 \in S$ 且 $f_1 u_1 = t f_1 s_2 = t f_2 s_1 = f_2 u_2$。
- **乘法（屋顶复合）**：给定 $[(s, f)]$（代表 $f s^{-1}$）与 $[(t, g)]$（代表 $g t^{-1}$），由 (RF2) 为 $(f, t)$ 选取 Ore 对 $(s', f') \in S \times M$ 使 $f s' = t f'$，屋顶复合给出
  
$$
[(t, g)] \circ [(s, f)] = [(s s',\; g f')].
$$

  以形式分式记之，恰是借助 $t^{-1} f = f' (s')^{-1}$ 完成换位后的乘积：
  
$$
(g t^{-1})(f s^{-1})
    = g (t^{-1} f) s^{-1}
    = g \bigl(f' (s')^{-1}\bigr) s^{-1}
    = (g f')(s s')^{-1}.
$$

  当 $M$ 交换时可取 $s' = t,\; f' = f$，立即还原为 $(g t^{-1})(f s^{-1}) = (g f)(s t)^{-1}$。
- **单位元与泛性质**：单位元为 $[(1, 1)] = 1 \cdot 1^{-1}$，典范同态 $\gamma : M \to M[S^{-1}]$ 送 $f$ 至 $[(1, f)] = f \cdot 1^{-1}$，每个 $s \in S$ 均具双边逆 $[(s, 1)] = 1 \cdot s^{-1}$。将局部化泛性质（定义 17.1）应用于任意单对象目标范畴 $\mathcal{B}N$，即精准复现经典分式幺半群 $M[S^{-1}]$ 的泛性质：任何将 $S$ 映入 $N^\times$ 的幺半群同态 $M \to N$ 都唯一分解通过 $\gamma : M \to M[S^{-1}]$。

**17.2.** 设 $\mathcal{A}$ 为阿贝尔范畴，$f : X^\bullet \to Y^\bullet$ 为上链映射。回忆平移复形 $X^\bullet[1]^n = X^{n+1}$、$d_{X[1]}^n = -d_X^{n+1}$，映射锥 $\operatorname{Cone}(f)^n = X^{n+1} \oplus Y^n$ 及微分矩阵 $d_{\operatorname{Cone}(f)}^n : X^{n+1} \oplus Y^n \to X^{n+2} \oplus Y^{n+1}$：

$$
d_{\operatorname{Cone}(f)}^n = \begin{pmatrix} -d_X^{n+1} & 0 \\ f^{n+1} & d_Y^n \end{pmatrix}.
$$

**(1)验证微分公理 $d_{\operatorname{Cone}(f)}^{n+1} \circ d_{\operatorname{Cone}(f)}^n = 0$。**
利用加性范畴中双积态射的分块矩阵乘法计算：

$$
\begin{aligned}
d_{\operatorname{Cone}(f)}^{n+1} \circ d_{\operatorname{Cone}(f)}^n
  &= \begin{pmatrix} -d_X^{n+2} & 0 \\ f^{n+2} & d_Y^{n+1} \end{pmatrix}
     \begin{pmatrix} -d_X^{n+1} & 0 \\ f^{n+1} & d_Y^n \end{pmatrix} \\
  &= \begin{pmatrix}
       d_X^{n+2} d_X^{n+1} & 0 \\
       -f^{n+2} d_X^{n+1} + d_Y^{n+1} f^{n+1} & d_Y^{n+1} d_Y^n
     \end{pmatrix}.
\end{aligned}
$$

逐项检查四个矩阵元：

- $(1,1)$ 元：$d_X^{n+2} \circ d_X^{n+1} = 0$（$X^\bullet$ 的微分公理）；
- $(1,2)$ 元：$0$；
- $(2,1)$ 元：因 $f$ 是链映射，有 $d_Y^{n+1} \circ f^{n+1} = f^{n+2} \circ d_X^{n+1}$，故 $-f^{n+2} d_X^{n+1} + d_Y^{n+1} f^{n+1} = 0$；
- $(2,2)$ 元：$d_Y^{n+1} \circ d_Y^n = 0$（$Y^\bullet$ 的微分公理）。

因此 $d_{\operatorname{Cone}(f)}^{n+1} \circ d_{\operatorname{Cone}(f)}^n = 0$，即 $\operatorname{Cone}(f)$ 是 $\mathbf{Ch}(\mathcal{A})$ 中的良定义上链复形。

**(2)验证 $\iota, \pi$ 为链映射且构成逐次分裂短正合列。**
自然包含与自然投影以矩阵写作

$$
\begin{aligned}
\iota^n &= \begin{pmatrix} 0 \\ \mathrm{id}_{Y^n} \end{pmatrix} : Y^n \to X^{n+1} \oplus Y^n, \\
  \pi^n &= \begin{pmatrix} \mathrm{id}_{X^{n+1}} & 0 \end{pmatrix} : X^{n+1} \oplus Y^n \to X^{n+1}.
\end{aligned}
$$

分别检验链映射交换条件：

$$
\begin{aligned}
d_{\operatorname{Cone}(f)}^n \circ \iota^n
  &= \begin{pmatrix} -d_X^{n+1} & 0 \\ f^{n+1} & d_Y^n \end{pmatrix}
     \begin{pmatrix} 0 \\ \mathrm{id}_{Y^n} \end{pmatrix}
  = \begin{pmatrix} 0 \\ d_Y^n \end{pmatrix}
  = \iota^{n+1} \circ d_Y^n, \\
  \pi^{n+1} \circ d_{\operatorname{Cone}(f)}^n
  &= \begin{pmatrix} \mathrm{id}_{X^{n+2}} & 0 \end{pmatrix}
     \begin{pmatrix} -d_X^{n+1} & 0 \\ f^{n+1} & d_Y^n \end{pmatrix}
  = \begin{pmatrix} -d_X^{n+1} & 0 \end{pmatrix}
  = d_{X[1]}^n \circ \pi^n.
\end{aligned}
$$

故 $\iota : Y^\bullet \to \operatorname{Cone}(f)$ 与 $\pi : \operatorname{Cone}(f) \to X^\bullet[1]$ 都是链映射。在每个固定次数 $n \in \mathbb{Z}$ 处，

$$
0 \longrightarrow Y^n \xrightarrow{\;\iota^n\;} X^{n+1} \oplus Y^n \xrightarrow{\;\pi^n\;} X^{n+1} \longrightarrow 0
$$

是阿贝尔范畴 $\mathcal{A}$ 中的标准双积直和短正合列，配备分裂截面 $s^n = \binom{\mathrm{id}_{X^{n+1}}}{0}$ 与缩回 $r^n = (0,\; \mathrm{id}_{Y^n})$（满足 $\pi^n s^n = \mathrm{id}_{X^{n+1}}$、$r^n \iota^n = \mathrm{id}_{Y^n}$、$\pi^n \iota^n = 0$ 及 $s^n \pi^n + \iota^n r^n = \mathrm{id}_{\operatorname{Cone}(f)^n}$）。因 $\mathbf{Ch}(\mathcal{A})$ 中的正合性逐阶定义，故 $0 \to Y^\bullet \xrightarrow{\iota} \operatorname{Cone}(f) \xrightarrow{\pi} X^\bullet[1] \to 0$ 是逐次分裂短正合列。（注：截面 $s^n$ 一般**不是**链映射，因 $d_{\operatorname{Cone}(f)}^n s^n - s^{n+1} d_{X[1]}^n = \binom{0}{f^{n+1}}$。）

**(3)计算长正合上同调序列中的连接态射。**
先注意 $H^{n-1}(X^\bullet[1])$ 与 $H^n(X^\bullet)$ 典范等同：因 $d_{X[1]}^k = -d_X^{k+1}$，两者的核与像完全一致，故 $H^{n-1}(X^\bullet[1]) = H^n(X^\bullet)$。

借助 Freyd–Mitchell 嵌入定理（第 10 章），可在模范畴中对蛇引理诱导的连接态射 $\delta^{n-1} : H^{n-1}(X^\bullet[1]) = H^n(X^\bullet) \to H^n(Y^\bullet)$ 进行三步元素追踪。任取上循环 $[x] \in H^n(X^\bullet)$（$x \in X^n = (X^\bullet[1])^{n-1}$ 满足 $d_X^n(x) = 0$）：

1. **沿 $\pi^{n-1}$ 提升**：选取原像 $\binom{x}{0} \in X^n \oplus Y^{n-1} = \operatorname{Cone}(f)^{n-1}$，显然 $\pi^{n-1}\binom{x}{0} = x$；
2. **施加微分 $d_{\operatorname{Cone}(f)}^{n-1}$**：
  
$$
\begin{aligned}
d_{\operatorname{Cone}(f)}^{n-1} \begin{pmatrix} x \\ 0 \end{pmatrix}
    &= \begin{pmatrix} -d_X^n(x) \\ f^n(x) + d_Y^{n-1}(0) \end{pmatrix} \\
    &= \begin{pmatrix} 0 \\ f^n(x) \end{pmatrix}
    \in X^{n+1} \oplus Y^n;
\end{aligned}
$$
3. **沿 $\iota^n$ 拉回**：因 $\iota^n(f^n(x)) = \binom{0}{f^n(x)}$，拉回得到的上循环恰为 $f^n(x) \in \operatorname{ker}(d_Y^n)$。

因此在正文所采用的矩阵符号约定下，连接态射恰好等于

$$
\delta^{n-1}([x]) = [f^n(x)] = H^n(f)([x])
$$

（在 $n$ 阶相应为 $\delta^n : H^{n+1}(X^\bullet) \to H^{n+1}(Y^\bullet)$ 等于 $+H^{n+1}(f)$；若采用另一常见约定 $d_{\operatorname{Cone}(f)}^n = \bigl(\begin{smallmatrix}-d_X^{n+1} & 0 \\ -f^{n+1} & d_Y^n\end{smallmatrix}\bigr)$ 或将 $\pi$ 换为 $-\pi$，则连接态射相应变为 $-H^n(f)$，亦与公理 (TR2) 旋转三角形 $Y \to \operatorname{Cone}(f) \to X[1] \xrightarrow{-f[1]} Y[1]$ 中的负号相互呼应）。

**17.3.** 对任意测试对象 $W \in \mathcal{T}$，记可表上同调函子 $H_W(-) \coloneqq \operatorname{Hom}_{\mathcal{T}}(W, -) : \mathcal{T} \to \mathbf{Ab}$（定理 17.6(2)）。由定理 17.6(1)，任意特异三角形 $X \xrightarrow{u} Y \xrightarrow{v} Z \xrightarrow{w} X[1]$ 经反复旋转 (TR2) 后被 $H_W$ 映为阿贝尔群中的长正合列：

$$
\begin{aligned}
\cdots &\to H_W(X) \xrightarrow{u_*} H_W(Y) \xrightarrow{v_*} H_W(Z) \\
  &\xrightarrow{w_*} H_W(X[1]) \xrightarrow{(-u[1])_*} H_W(Y[1]) \\
  &\xrightarrow{(-v[1])_*} H_W(Z[1]) \to \cdots
\end{aligned}
$$

**(1)同构判据：$u$ 为同构 $\iff$ $Z \cong 0$。**

- **必要性（$\Rightarrow$）**：设 $u : X \xrightarrow{\cong} Y$ 是同构，则函子 $[1]$ 将其映为同构 $u[1] : X[1] \xrightarrow{\cong} Y[1]$。对任意 $W \in \mathcal{T}$，上述长正合列中 $u_* : H_W(X) \to H_W(Y)$ 与 $(-u[1])_* : H_W(X[1]) \to H_W(Y[1])$ 皆为同构。由正合性：
  
- $u_*$ 满 $\implies \operatorname{ker}(v_*) = \operatorname{im}(u_*) = H_W(Y) \implies v_* = 0 \implies \operatorname{ker}(w_*) = \operatorname{im}(v_*) = 0$；
- $(-u[1])_*$ 单 $\implies \operatorname{im}(w_*) = \operatorname{ker}((-u[1])_*) = 0 \implies w_* = 0$。

  两式合起来得 $H_W(Z) = \operatorname{ker}(w_*) = 0 = H_W(0)$。因自然同构 $\operatorname{Hom}_{\mathcal{T}}(-, Z) \cong \operatorname{Hom}_{\mathcal{T}}(-, 0)$ 对一切 $W \in \mathcal{T}$ 成立，由米田引理立得 $Z \cong 0$（亦可直接取 $W = Z$ 得 $\mathrm{id}_Z = 0$）。
- **充分性（$\Leftarrow$）**：设 $Z \cong 0$。因 $[1]$ 为加性等价，有 $Z[1] \cong 0$。对任意 $W \in \mathcal{T}$，长正合列中相邻四项化为
  
$$
\begin{aligned}
0 = H_W(Z) &\xrightarrow{w_*} H_W(X[1]) \xrightarrow{(-u[1])_*} H_W(Y[1]) \\
    &\xrightarrow{(-v[1])_*} H_W(Z[1]) = 0.
\end{aligned}
$$

  由此立知 $(-u[1])_* : \operatorname{Hom}_{\mathcal{T}}(W, X[1]) \xrightarrow{\cong} \operatorname{Hom}_{\mathcal{T}}(W, Y[1])$ 对所有 $W \in \mathcal{T}$ 皆为自然双射。由米田引理（米田嵌入全忠实并反射同构），$-u[1] : X[1] \to Y[1]$ 是 $\mathcal{T}$ 中的同构，故 $u[1]$ 是同构。再因自等价 $[1] : \mathcal{T} \xrightarrow{\simeq} \mathcal{T}$ 必全忠实从而反射同构，立得 $u : X \to Y$ 是同构。

**(2)三角五引理。**
给定两特异三角形间的态射 $(f, g, h)$：

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["Y"]
    n0_2["Z"]
    n0_3["X[1] }']"]
    n1_0["X'"]
    n1_1["Y'"]
    n1_2["Z'"]
    n1_3["X'[1]"]
    n0_0 -->|"u"| n0_1
    n0_0 -->|"f"| n1_0
    n0_1 -->|"v"| n0_2
    n0_1 -->|"g"| n1_1
    n0_2 -->|"w"| n0_3
    n0_2 -->|"h"| n1_2
    n0_3 --> n1_3
    n1_0 -->|"u'"| n1_1
    n1_1 -->|"v'"| n1_2
    n1_2 -->|"w'"| n1_3
```

**第一步（归约到 $f, g$ 为同构）**：

- 若 $g, h$ 为同构，对上下两行同时应用旋转公理 (TR2) 向左旋转一次，得态射 $(g, h, f[1])$（右方块交换性由 $g[1] \circ (-u[1]) = -(g u)[1] = -(u' f)[1] = (-u'[1]) \circ f[1]$ 保证）。若已证前两个同构蕴含第三个同构，则 $f[1]$ 同构，由 $[1]$ 为等价即得 $f$ 同构。
- 若 $h, f$ 为同构，再旋转一次得态射 $(h, f[1], g[1])$，其中 $h$ 与 $f[1]$ 皆同构，同理导出 $g[1]$ 同构，进而 $g$ 同构。

故不失一般性，只需证：$f, g$ 为同构 $\implies$ $h$ 为同构。

**第二步（阿贝尔五引理 + 米田引理）**：设 $f, g$ 为同构，从而 $f[1], g[1]$ 亦为同构。对任意 $W \in \mathcal{T}$ 施加协变上同调函子 $H_W = \operatorname{Hom}_{\mathcal{T}}(W, -) : \mathcal{T} \to \mathbf{Ab}$，得如下五列交换图（上下两行皆为阿贝尔群中的正合列）：

```mermaid
flowchart LR
    n0_0["H_W(X)"]
    n0_1["H_W(Y)"]
    n0_2["H_W(Z)"]
    n0_3["H_W(X[1]) )_*}'] _*}'', '≅']"]
    n0_4["H_W(Y[1]) _*}'', '≅']"]
    n1_0["H_W(X')"]
    n1_1["H_W(Y')"]
    n1_2["H_W(Z')"]
    n1_3["H_W(X'[1]) )_*}'']"]
    n1_4["H_W(Y'[1])"]
    n0_0 -->|"u_*"| n0_1
    n0_0 -->|"f_* ≅"| n1_0
    n0_1 -->|"v_*"| n0_2
    n0_1 -->|"g_* ≅"| n1_1
    n0_2 -->|"w_*"| n0_3
    n0_2 -->|"h_*"| n1_2
    n0_3 --> n0_4
    n0_3 --> n1_3
    n0_4 --> n1_4
    n1_0 -->|"u'_*"| n1_1
    n1_1 -->|"v'_*"| n1_2
    n1_2 -->|"w'_*"| n1_3
    n1_3 --> n1_4
```

由第 10 章阿贝尔范畴中的经典**五引理**，因左右四条竖直态射 $f_*, g_*, f[1]_*, g[1]_*$ 皆为同构，中间的群同态

$$
h_* = \operatorname{Hom}_{\mathcal{T}}(W, h) : \operatorname{Hom}_{\mathcal{T}}(W, Z) \xrightarrow{\;\cong\;} \operatorname{Hom}_{\mathcal{T}}(W, Z')
$$

必为同构（双射）。因 $h_*$ 关于 $W \in \mathcal{T}$ 自然，诱导可表函子自然同构 $\operatorname{Hom}_{\mathcal{T}}(-, Z) \xrightarrow{\cong} \operatorname{Hom}_{\mathcal{T}}(-, Z')$，由米田引理立得 $h : Z \to Z'$ 是 $\mathcal{T}$ 中的同构。

**17.4.** 按题意列出两上链复形各阶分量与微分：

- $P^{-1} = \mathbb{Z}$，$P^0 = \mathbb{Z}$，其余 $P^n = 0$；唯一非零微分 $d_P^{-1} : \mathbb{Z} \to \mathbb{Z}$ 为 $m \mapsto 2m$。
- $Q^0 = \mathbb{Z}/2\mathbb{Z}$，其余 $Q^n = 0$；所有微分 $d_Q^n = 0$。

**显式构造典范链映射 $\pi : P^\bullet \to Q^\bullet$**：
定义 $\pi^0 : \mathbb{Z} \twoheadrightarrow \mathbb{Z}/2\mathbb{Z}$ 为自然商同态 $m \mapsto m \bmod 2$，对所有 $n \neq 0$ 定义 $\pi^n \coloneqq 0$。检验链映射交换条件 $\pi^{n+1} \circ d_P^n = d_Q^n \circ \pi^n$：

- 当 $n = -1$ 时，对任意 $m \in \mathbb{Z}$ 有
  
$$
\begin{aligned}
\pi^0\bigl(d_P^{-1}(m)\bigr) &= \pi^0(2m) = 2m \bmod 2 \\
    &= 0 = d_Q^{-1}\bigl(\pi^{-1}(m)\bigr);
\end{aligned}
$$
- 当 $n \neq -1$ 时，两端均经过零对象，平凡相等。

故 $\pi : P^\bullet \to Q^\bullet$ 是良定义的链映射，对应如下交换图：

```mermaid
flowchart LR
    n0_0["0"]
    n0_1["Z"]
    n0_2["Z"]
    n0_3["0"]
    n1_0["0"]
    n1_1["0"]
    n1_2["Z/2Z"]
    n1_3["0"]
    n0_0 --> n0_1
    n0_1 -->|"· 2"| n0_2
    n0_1 -->|"0"| n1_1
    n0_2 --> n0_3
    n0_2 -->|"π^0"| n1_2
    n1_0 --> n1_1
    n1_1 --> n1_2
    n1_2 --> n1_3
```

**(1)$\pi$ 是拟同构，从而在 $D(\mathbf{Ab})$ 中是同构。**
分别计算两复形的所有上同调群：

- 对 $P^\bullet$：$n \neq -1, 0$ 时 $H^n(P^\bullet) = 0$；在 $n = -1$ 处因 $\cdot 2 : \mathbb{Z} \to \mathbb{Z}$ 为单射，故 $H^{-1}(P^\bullet) = \operatorname{ker}(d_P^{-1}) = 0$；在 $n = 0$ 处因 $d_P^0 = 0$ 且 $\operatorname{im}(d_P^{-1}) = 2\mathbb{Z}$，故 $H^0(P^\bullet) = \mathbb{Z}/2\mathbb{Z}$。
- 对 $Q^\bullet$：所有微分为零，故 $H^0(Q^\bullet) = \mathbb{Z}/2\mathbb{Z}$，且对一切 $n \neq 0$ 有 $H^n(Q^\bullet) = 0$。

检查诱导上同调映射 $H^n(\pi) : H^n(P^\bullet) \to H^n(Q^\bullet)$：当 $n \neq 0$ 时为 $0 \to 0$ 的平凡同构；当 $n = 0$ 时，$H^0(\pi) : \mathbb{Z}/2\mathbb{Z} \to \mathbb{Z}/2\mathbb{Z}$ 将陪集 $m + 2\mathbb{Z}$ 映至 $\pi^0(m) = m \bmod 2$，正是恒等同构 $\mathrm{id}_{\mathbb{Z}/2\mathbb{Z}}$。因此 $\pi \in \mathrm{Qis}$ 是拟同构。按定理 17.7，导出范畴 $D(\mathbf{Ab}) = K(\mathbf{Ab})[\mathrm{Qis}^{-1}]$ 形式求逆一切拟同构，故 $\pi$ 在 $D(\mathbf{Ab})$ 中是同构。

**(2)$\operatorname{Hom}_{\mathbf{Ch}(\mathbf{Ab})}(Q^\bullet, P^\bullet) = 0$，故 $\pi$ 在 $K(\mathbf{Ab})$ 中不是同构。**
任取链映射 $\psi : Q^\bullet \to P^\bullet$：

- 对所有 $n \neq 0$，因 $Q^n = 0$，必有 $\psi^n = 0$；
- 在 $n = 0$ 处，$\psi^0 : \mathbb{Z}/2\mathbb{Z} \to \mathbb{Z}$ 为阿贝尔群同态。对生成元 $\bar{1} \in \mathbb{Z}/2\mathbb{Z}$ 有
  
$$
2\,\psi^0(\bar{1}) = \psi^0(\bar{1} + \bar{1}) = \psi^0(\bar{0}) = 0 \in \mathbb{Z}.
$$

  因整数加群 $\mathbb{Z}$ 无挠，必有 $\psi^0(\bar{1}) = 0$，故 $\psi^0 = 0$。

因此 $\psi = 0$，即 $\operatorname{Hom}_{\mathbf{Ch}(\mathbf{Ab})}(Q^\bullet, P^\bullet) = 0$。取链同伦商后仍有

$$
\operatorname{Hom}_{K(\mathbf{Ab})}(Q^\bullet, P^\bullet) = \operatorname{Hom}_{\mathbf{Ch}(\mathbf{Ab})}(Q^\bullet, P^\bullet)/\!\sim_{\mathrm{htpy}} = 0.
$$

反证：若 $[\pi]$ 在 $K(\mathbf{Ab})$ 中存在逆态射 $[\psi] \in \operatorname{Hom}_{K(\mathbf{Ab})}(Q^\bullet, P^\bullet)$，则必有 $[\psi] = [0]$，进而在 $\operatorname{Hom}_{K(\mathbf{Ab})}(Q^\bullet, Q^\bullet)$ 中有

$$
[\mathrm{id}_{Q^\bullet}] = [\pi] \circ [\psi] = [\pi] \circ [0] = [0].
$$

对两端取 $0$ 阶上同调函子 $H^0$（链同伦态射诱导相同上同调映射），得 $\mathrm{id}_{\mathbb{Z}/2\mathbb{Z}} = H^0(\mathrm{id}_{Q^\bullet}) = H^0(0) = 0$，即 $\mathbb{Z}/2\mathbb{Z} = 0$，矛盾（亦可直接验证：$Q^\bullet$ 仅在 $0$ 阶非零，任意链同伦 $h^n : Q^n \to Q^{n-1}$ 必全为零，故 $\mathrm{id}_{Q^\bullet}$ 绝不零同伦）。从而 $\pi$ 在 $K(\mathbf{Ab})$ 中不是同构。

**17.5.** **第一部分：严格证明提升对偶性 $L(i) \pitchfork p \iff i \pitchfork R(p)$。**
设 $i : A \to B$ 为 $\mathcal{M}$ 中态射，$p : X \to Y$ 为 $\mathcal{N}$ 中态射。由伴随 $L \dashv R$，存在关于 $(M, N) \in \mathcal{M} \times \mathcal{N}$ 自然的伴随转置双射

$$
\begin{aligned}
\Phi_{M, N} : \operatorname{Hom}_{\mathcal{N}}(L(M), N) &\xrightarrow{\;\cong\;} \operatorname{Hom}_{\mathcal{M}}(M, R(N)), \\
  f &\longmapsto \tilde{f}.
\end{aligned}
$$

由自然性，对任意 $a : M' \to M$（在 $\mathcal{M}$ 中）、$f : L(M) \to N$ 与 $b : N \to N'$（在 $\mathcal{N}$ 中），成立自然性转置公式：

$$
\widetilde{b \circ f \circ L(a)} = R(b) \circ \tilde{f} \circ a.
$$

考察 $\mathcal{N}$ 与 $\mathcal{M}$ 中的一对提升方块：

```mermaid
flowchart LR
    n0_0["L(A)"]
    n0_1["X"]
    n1_0["L(B)"]
    n1_1["Y \endtikzcd \quad$\Longleftrightarrow$\quad \begintikzcd[column sep=2.0em, row sep=1.6em]   A"]
    n1_2["R(X)"]
    n2_0["B"]
    n2_1["R(Y)"]
    n2_2["·"]
    n0_0 -->|"u"| n0_1
    n0_0 -->|"L(i)"| n1_0
    n0_1 -->|"p"| n1_1
    n1_0 -->|"v"| n1_1
    n1_0 -.->|"h"| n0_1
    n1_1 -->|"\tildeu"| n1_2
    n1_1 -->|"i"| n2_1
    n1_2 -->|"R(p)"| n2_2
    n2_0 -->|"\tildev"| n2_1
    n2_0 -.->|"\tildeh"| n1_1
```

1. **交换方块的一一对应**：给定任意 $(u : L(A) \to X,\; v : L(B) \to Y)$ 及其转置 $(\tilde{u} : A \to R(X),\; \tilde{v} : B \to R(Y))$，应用自然性转置公式得
  
$$
\widetilde{p \circ u} = R(p) \circ \tilde{u}, \qquad
    \widetilde{v \circ L(i)} = \tilde{v} \circ i.
$$

  因 $\Phi_{A, Y}$ 是双射，故
  
$$
p \circ u = v \circ L(i) \;\iff\; R(p) \circ \tilde{u} = \tilde{v} \circ i.
$$

  因此左图中的实线交换方块与右图中的实线交换方块经 $(u, v) \leftrightarrow (\tilde{u}, \tilde{v})$ 构成精确双射。
2. **对角提升的一一对应**：对任意对角态射 $h : L(B) \to X$ 及其转置 $\tilde{h} : B \to R(X)$，再次应用自然性转置公式得
  
$$
\widetilde{h \circ L(i)} = \tilde{h} \circ i, \qquad
    \widetilde{p \circ h} = R(p) \circ \tilde{h}.
$$

  因 $\Phi_{A, X}$ 与 $\Phi_{B, Y}$ 均为双射，立得
  
$$
\begin{aligned}
&\bigl(h \circ L(i) = u \text{ 且 } p \circ h = v\bigr) \\
    \iff\;& \bigl(\tilde{h} \circ i = \tilde{u} \text{ 且 } R(p) \circ \tilde{h} = \tilde{v}\bigr).
\end{aligned}
$$

由此可知，左图中每个交换方块存在对角提升 $h$，当且仅当右图中每个交换方块存在对角提升 $\tilde{h}$。于是

$$
L(i) \pitchfork p \;\iff\; i \pitchfork R(p).
$$

**第二部分：证明定义 17.21 中 (a)、(b)、(c) 两两等价。**
记模型范畴 $\mathcal{M}, \mathcal{N}$ 的三类态射分别为 $(\mathcal{W}_{\mathcal{M}}, \mathcal{C}_{\mathcal{M}}, \mathcal{F}_{\mathcal{M}})$ 与 $(\mathcal{W}_{\mathcal{N}}, \mathcal{C}_{\mathcal{N}}, \mathcal{F}_{\mathcal{N}})$。由模型范畴公理 (MC2)（定义 17.14），$(\mathcal{C} \cap \mathcal{W}, \mathcal{F})$ 与 $(\mathcal{C}, \mathcal{F} \cap \mathcal{W})$ 均为弱分解系统，故在 $\mathcal{M}$ 与 $\mathcal{N}$ 中皆成立四条提升刻画（定义 17.13(2)）：

$$
\begin{aligned}
\mathcal{C} &= {}^{\pitchfork}(\mathcal{F} \cap \mathcal{W}), &
  \mathcal{F} \cap \mathcal{W} &= \mathcal{C}^{\pitchfork}, \\
  \mathcal{C} \cap \mathcal{W} &= {}^{\pitchfork}\mathcal{F}, &
  \mathcal{F} &= (\mathcal{C} \cap \mathcal{W})^{\pitchfork}.
\end{aligned}
$$

结合第一部分的提升对偶性，立得两条基础等价关系：

- **等价式 I**：$L(\mathcal{C}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}} \iff R(\mathcal{F}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}}) \subseteq \mathcal{F}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}}$。推导如下：
  
$$
\begin{aligned}
&L(\mathcal{C}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}} = {}^{\pitchfork}(\mathcal{F}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}}) \\
    \iff\;& \forall\, i \in \mathcal{C}_{\mathcal{M}},\; \forall\, p \in \mathcal{F}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}},\; L(i) \pitchfork p \\
    \iff\;& \forall\, i \in \mathcal{C}_{\mathcal{M}},\; \forall\, p \in \mathcal{F}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}},\; i \pitchfork R(p) \\
    \iff\;& R(\mathcal{F}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}}) \subseteq (\mathcal{C}_{\mathcal{M}})^{\pitchfork} = \mathcal{F}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}}.
\end{aligned}
$$
- **等价式 II**：$L(\mathcal{C}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}} \iff R(\mathcal{F}_{\mathcal{N}}) \subseteq \mathcal{F}_{\mathcal{M}}$。推导如下：
  
$$
\begin{aligned}
&L(\mathcal{C}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}} = {}^{\pitchfork}\mathcal{F}_{\mathcal{N}} \\
    \iff\;& \forall\, i \in \mathcal{C}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}},\; \forall\, p \in \mathcal{F}_{\mathcal{N}},\; L(i) \pitchfork p \\
    \iff\;& \forall\, i \in \mathcal{C}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}},\; \forall\, p \in \mathcal{F}_{\mathcal{N}},\; i \pitchfork R(p) \\
    \iff\;& R(\mathcal{F}_{\mathcal{N}}) \subseteq (\mathcal{C}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}})^{\pitchfork} = \mathcal{F}_{\mathcal{M}}.
\end{aligned}
$$

对照定义 17.21 的三条条件：

- **(a)**：$L(\mathcal{C}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}}$ 且 $L(\mathcal{C}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}}$；
- **(b)**：$R(\mathcal{F}_{\mathcal{N}}) \subseteq \mathcal{F}_{\mathcal{M}}$ 且 $R(\mathcal{F}_{\mathcal{N}} \cap \mathcal{W}_{\mathcal{N}}) \subseteq \mathcal{F}_{\mathcal{M}} \cap \mathcal{W}_{\mathcal{M}}$；
- **(c)**：$L(\mathcal{C}_{\mathcal{M}}) \subseteq \mathcal{C}_{\mathcal{N}}$ 且 $R(\mathcal{F}_{\mathcal{N}}) \subseteq \mathcal{F}_{\mathcal{M}}$。

同时用等价式 I、II 置换 (a) 的两条子条件立得 (a) $\iff$ (b)；仅用等价式 II 置换 (a) 的第二条子条件立得 (a) $\iff$ (c)。故 (a)、(b)、(c) 两两等价。

**17.6.** **第一步：先手算 $H^\bullet(P^\bullet)$ 以确定目标复形 $Q^\bullet$。**
给定 $3$-项上链复形 $P^\bullet$（处于 $0, 1, 2$ 阶）：

$$
0 \longrightarrow \mathbb{Q} \xrightarrow{\;d_P^0 = \binom{1}{0}\;} \mathbb{Q}^2 \xrightarrow{\;d_P^1 = (0,\; 1)\;} \mathbb{Q} \longrightarrow 0.
$$

先验证微分平方为零：$d_P^1 d_P^0 = (0, 1)\binom{1}{0} = 0$。再逐阶计算上同调：

- $0$ 阶：$d_P^0(x) = \binom{x}{0}$ 单射，$\operatorname{ker}(d_P^0) = 0 \implies H^0(P^\bullet) = 0$；
- $1$ 阶：$\operatorname{ker}(d_P^1) = \operatorname{span}\{\binom{1}{0}\} = \operatorname{im}(d_P^0) \implies H^1(P^\bullet) = 0$；
- $2$ 阶：$d_P^1$ 满射，$\operatorname{im}(d_P^1) = \mathbb{Q} = \operatorname{ker}(d_P^2) \implies H^2(P^\bullet) = 0$。

因此 $P^\bullet$ 是**无环复形**（Betti 数为 $[0, 0, 0]$；事实上它还具有收缩链同伦 $h^1 = (1, 0),\, h^2 = \binom{0}{1}$ 满足 $h^1 d_P^0 = \mathrm{id}_\mathbb{Q}$、$d_P^0 h^1 + h^2 d_P^1 = I_2$、$d_P^1 h^2 = \mathrm{id}_\mathbb{Q}$）。由此我们构造三组测试映射：

1. **典范目标（零复形 $Q_0^\bullet = 0$）**：零映射 $f_0 = 0 : P^\bullet \to Q_0^\bullet$ 为拟同构，$\operatorname{Cone}(f_0) = P^\bullet[1]$ 的 Betti 数全为 $0$；
2. **非平凡无环目标（$Q_1^\bullet : 0 \to \mathbb{Q} \xrightarrow{\mathrm{id}} \mathbb{Q}$）**：链映射 $f_1^0 = 0,\, f_1^1 = (0, 1),\, f_1^2 = (1) $ 同时激活映射锥中 $-d_P, f_1, d_{Q_1}$ 三块非零子阵，仍为拟同构；
3. **负对照（$Q_2^\bullet = \mathbb{Q}[-1]$，即 $H^1(Q_2^\bullet) \cong \mathbb{Q}$）**：零映射 $f_2 = 0 : P^\bullet \to Q_2^\bullet$ 不是拟同构，$\operatorname{Cone}(f_2)$ 必现非零 Betti 数。

**第二步：完整的 TypeScript 验证程序。**
注意为正确处理 $0$ 行或 $0$ 列的退化矩阵乘法，下面在 `matMul` 中补充可选列数参数 `outCols`，并增加链映射校验 `isChainMap` 与 $d^2 = 0$ 校验 `isSquareZero`：

```typescript
interface CochainComplex {
  readonly dims: number[];
  readonly diffs: number[][][];
}
type ChainMap = number[][][];

function zeros(r: number, c: number): number[][] {
  return Array.from({ length: r }, () => Array(c).fill(0));
}

function matMul(
  A: number[][], B: number[][], outCols?: number
): number[][] {
  const r = A.length;
  const c = outCols ?? (B[0]?.length ?? 0);
  const m = B.length;
  const out = zeros(r, c);
  for (let i = 0; i < r; i++)
    for (let j = 0; j < c; j++)
      for (let k = 0; k < m; k++) out[i][j] += A[i][k] * B[k][j];
  return out;
}

function matEqual(A: number[][], B: number[][]): boolean {
  if (A.length !== B.length) return false;
  return A.every((row, i) =>
    row.length === B[i].length &&
    row.every((v, j) => Math.abs(v - B[i][j]) < 1e-9)
  );
}

function matrixRank(M: number[][]): number {
  const A = M.map(r => r.slice());
  const rows = A.length, cols = rows ? A[0].length : 0;
  let r = 0;
  for (let c = 0; c < cols && r < rows; c++) {
    let p = r;
    while (p < rows && Math.abs(A[p][c]) < 1e-9) p++;
    if (p === rows) continue;
    [A[r], A[p]] = [A[p], A[r]];
    for (let i = r + 1; i < rows; i++) {
      const s = A[i][c] / A[r][c];
      for (let j = c; j < cols; j++) A[i][j] -= s * A[r][j];
    }
    r++;
  }
  return r;
}

function isSquareZero(C: CochainComplex): boolean {
  return C.diffs.slice(0, -1).every((dk, k) => {
    const prod = matMul(C.diffs[k + 1], dk, C.dims[k]);
    return prod.every(r => r.every(v => Math.abs(v) < 1e-9));
  });
}

function isChainMap(
  X: CochainComplex, Y: CochainComplex, f: ChainMap
): boolean {
  return X.diffs.every((dXk, k) => {
    const lhs = matMul(Y.diffs[k], f[k], X.dims[k]);
    const rhs = matMul(f[k + 1], dXk, X.dims[k]);
    return matEqual(lhs, rhs);
  });
}

// 映射锥: 第 k 槽存放 deg k-1 即 X(k) + Y(k-1)
function mappingCone(
  X: CochainComplex, Y: CochainComplex, f: ChainMap
): CochainComplex {
  const N = Math.max(X.dims.length, Y.dims.length);
  const dx = (k: number) =>
    k >= 0 && k < X.dims.length ? X.dims[k] : 0;
  const dy = (k: number) =>
    k >= 0 && k < Y.dims.length ? Y.dims[k] : 0;
  const dims: number[] = [];
  for (let k = 0; k <= N; k++) dims.push(dx(k) + dy(k - 1));
  const diffs: number[][][] = [];
  for (let k = 0; k < N; k++) {
    const rX = dx(k + 1), cX = dx(k);
    const rY = dy(k), cY = dy(k - 1);
    const M = zeros(rX + rY, cX + cY);
    const dXk = X.diffs[k] ?? zeros(rX, cX);
    const fk  = f[k]       ?? zeros(rY, cX);
    const dY  = k > 0 && Y.diffs[k - 1]
      ? Y.diffs[k - 1] : zeros(rY, cY);
    for (let i = 0; i < rX; i++)
      for (let j = 0; j < cX; j++) M[i][j] = -dXk[i][j];
    for (let i = 0; i < rY; i++)
      for (let j = 0; j < cX; j++) M[rX + i][j] = fk[i][j];
    for (let i = 0; i < rY; i++)
      for (let j = 0; j < cY; j++) M[rX + i][cX + j] = dY[i][j];
    diffs.push(M);
  }
  return { dims, diffs };
}

function cohomBetti(C: CochainComplex): number[] {
  return C.dims.map((dimK, k) => {
    const rkOut = k < C.diffs.length ? matrixRank(C.diffs[k]) : 0;
    const rkIn  = k > 0 ? matrixRank(C.diffs[k - 1]) : 0;
    return (dimK - rkOut) - rkIn;
  });
}

// 构造题目复形 P: Q -> Q2 -> Q (处于 0, 1, 2 阶)
const P: CochainComplex = {
  dims: [1, 2, 1],
  diffs: [[[1], [0]], [[0, 1]]]
};

// 方案 1: 到零复形 Q0 的零映射 f0 (拟同构)
const Q0: CochainComplex = { dims: [0, 0, 0], diffs: [[], []] };
const f0: ChainMap = [[], [], []];

// 方案 2: 到非零无环复形 Q1 (0 -> Q -id-> Q) 的链映射 f1 (拟同构)
const Q1: CochainComplex = {
  dims: [0, 1, 1],
  diffs: [[[]], [[1]]]
};
const f1: ChainMap = [[], [[0, 1]], [[1]]];

// 负对照: 到非无环复形 Q2 (0 -> Q -> 0) 的零映射 f2 (非拟同构)
const Q2: CochainComplex = {
  dims: [0, 1, 0],
  diffs: [[[]], []]
};
const f2: ChainMap = [[], [[0, 0]], []];

function inspect(name: string, Q: CochainComplex, f: ChainMap) {
  const cone = mappingCone(P, Q, f);
  const betti = cohomBetti(cone);
  const sqZero = isSquareZero(cone);
  const qis = isChainMap(P, Q, f) && sqZero &&
    betti.every(b => b === 0);
  console.log({ name, coneDims: cone.dims, sqZero, betti, qis });
}

console.log("P sqZero/betti:", isSquareZero(P), cohomBetti(P));
inspect("f0: P -> 0",  Q0, f0);
inspect("f1: P -> Q1", Q1, f1);
inspect("f2: P -> Q2", Q2, f2);
```

**运行结果分析**：

- $P^\bullet$ 本身满足 `isSquareZero(P) === true` 且 `cohomBetti(P) = [0, 0, 0]`，确认无环。
- 方案 1（$f_0 : P^\bullet \to 0$）：`coneDims = [1, 2, 1, 0]`，`sqZero = true`，`betti = [0, 0, 0, 0]`，`qis = true`。
- 方案 2（$f_1 : P^\bullet \to Q_1^\bullet$）：`coneDims = [1, 2, 2, 1]`，映射锥微分分块阵依次为 $\binom{-1}{0}$、$\bigl(\begin{smallmatrix} 0 & -1 \\ 0 & 1 \end{smallmatrix}\bigr)$ 与 $(1,\; 1)$，满足 `sqZero = true`、`betti = [0, 0, 0, 0]`，`qis = true`。
- 负对照（$f_2 : P^\bullet \to Q_2^\bullet$）：`coneDims = [1, 2, 2, 0]`，`sqZero = true`，但 `betti = [0, 0, 1, 0]`（反映 $H^1(Q_2^\bullet) \cong \mathbb{Q}$），准确判定 `qis = false`。

## 第 18 章\quad高阶范畴论与同伦类型论——2-范畴、二重范畴与 $(\infty, 1)$-范畴

**18.1.** **(1)配偶对应保持水平粘贴：**
设三对内部伴随 $l_i \dashv r_i$（$l_i : a_i \to b_i$，$r_i : b_i \to a_i$）的单位与余单位分别为 $\eta_i : \mathrm{id}_{a_i} \Rightarrow r_i l_i$ 与 $\varepsilon_i : l_i r_i \Rightarrow \mathrm{id}_{b_i}$（$i = 1, 2, 3$），满足三角恒等式 (18.2)。水平粘贴的两个方框及其配偶方框如下所示：

  
```mermaid
flowchart LR
    n0_0["a_1"]
    n0_1["a_2"]
    n0_2["a_3"]
    n1_0["b_1"]
    n1_1["b_2"]
    n1_2["b_3"]
    n0_0 -->|"g_1"| n0_1
    n0_0 -->|"l_1"| n1_0
    n0_1 -->|"g_2"| n0_2
    n0_1 -->|"l_2"| n1_1
    n0_2 -->|"l_3"| n1_2
    n1_0 -->|"f_1"| n1_1
    n1_1 -->|"f_2"| n1_2
```

  \;$\xrightarrow{\;\Phi\;}$\;
  
```mermaid
flowchart LR
    n0_0["a_1"]
    n0_1["a_2"]
    n0_2["a_3"]
    n1_0["b_1"]
    n1_1["b_2"]
    n1_2["b_3"]
    n0_0 -->|"g_1"| n0_1
    n0_1 -->|"g_2"| n0_2
    n1_0 -->|"r_1"| n0_0
    n1_0 -->|"f_1"| n1_1
    n1_1 -->|"r_2"| n0_1
    n1_1 -->|"f_2"| n1_2
    n1_2 -->|"r_3"| n0_2
```

由定理 18.7，两张方框的配偶 $\Phi(\alpha) : g_1 r_1 \Rightarrow r_2 f_1$ 与 $\Phi(\alpha') : g_2 r_2 \Rightarrow r_3 f_2$ 分别为

$$
\begin{aligned}
\Phi(\alpha)
  &= (r_2 f_1 * \varepsilon_1) \cdot (r_2 * \alpha * r_1) \\
  &\quad \cdot (\eta_2 * g_1 r_1), \\
  \Phi(\alpha')
  &= (r_3 f_2 * \varepsilon_2) \cdot (r_3 * \alpha' * r_2) \\
  &\quad \cdot (\eta_3 * g_2 r_2).
\end{aligned}
$$

为简化记号，令 $\delta \coloneqq (f_1 * \varepsilon_1) \cdot (\alpha * r_1) : l_2 g_1 r_1 \Rightarrow f_1$，则由须饰的函子性立得

$$
\Phi(\alpha) = (r_2 * \delta) \cdot (\eta_2 * g_1 r_1).
$$

从等式右端 $(\Phi(\alpha') * f_1) \cdot (g_2 * \Phi(\alpha)) : g_2 g_1 r_1 \Rightarrow r_3 f_2 f_1$ 出发，逐步应用严格 2-范畴的中四互换律 (18.1) 与 $l_2 \dashv r_2$ 的三角恒等式 (18.2)：

$$
\begin{aligned}
&(\Phi(\alpha') * f_1) \cdot (g_2 * \Phi(\alpha)) \\
  &\quad = (r_3 f_2 * \varepsilon_2 * f_1) \cdot (r_3 * \alpha' * r_2 f_1) \\
  &\qquad \cdot (\eta_3 * g_2 r_2 f_1) \cdot (g_2 * \Phi(\alpha)) \\
  &\quad \stackrel{(1)}{=} (r_3 f_2 * \varepsilon_2 * f_1) \cdot (r_3 * \alpha' * r_2 f_1) \\
  &\qquad \cdot (r_3 l_3 g_2 * \Phi(\alpha)) \cdot (\eta_3 * g_2 g_1 r_1) \\
  &\quad \stackrel{(2)}{=} (r_3 f_2 * \varepsilon_2 * f_1) \cdot (r_3 f_2 l_2 * \Phi(\alpha)) \\
  &\qquad \cdot (r_3 * \alpha' * g_1 r_1) \cdot (\eta_3 * g_2 g_1 r_1) \\
  &\quad \stackrel{(3)}{=} (r_3 f_2 * \varepsilon_2 * f_1) \cdot (r_3 f_2 l_2 r_2 * \delta) \\
  &\qquad \cdot (r_3 f_2 l_2 * \eta_2 * g_1 r_1) \\
  &\qquad \cdot (r_3 * \alpha' * g_1 r_1) \cdot (\eta_3 * g_2 g_1 r_1) \\
  &\quad \stackrel{(4)}{=} (r_3 f_2 * \delta) \cdot (r_3 f_2 * \varepsilon_2 * l_2 g_1 r_1) \\
  &\qquad \cdot (r_3 f_2 l_2 * \eta_2 * g_1 r_1) \\
  &\qquad \cdot (r_3 * \alpha' * g_1 r_1) \cdot (\eta_3 * g_2 g_1 r_1) \\
  &\quad \stackrel{(5)}{=} (r_3 f_2 * \delta) \\
  &\qquad \cdot (r_3 * \alpha' * g_1 r_1) \cdot (\eta_3 * g_2 g_1 r_1).
\end{aligned}
$$

各步依据如下：

- 第 (1) 步对 $\eta_3 : \mathrm{id}_{a_3} \Rightarrow r_3 l_3$ 与 $g_2 * \Phi(\alpha) : g_2 g_1 r_1 \Rightarrow g_2 r_2 f_1$ 用互换律；
- 第 (2) 步对 $r_3 * \alpha' : r_3 l_3 g_2 \Rightarrow r_3 f_2 l_2$ 与 $\Phi(\alpha) : g_1 r_1 \Rightarrow r_2 f_1$ 用互换律；
- 第 (3) 步展开 $r_3 f_2 l_2 * \Phi(\alpha) = (r_3 f_2 l_2 r_2 * \delta) \cdot (r_3 f_2 l_2 * \eta_2 * g_1 r_1)$；
- 第 (4) 步对 $\varepsilon_2 : l_2 r_2 \Rightarrow \mathrm{id}_{b_2}$ 与 $\delta : l_2 g_1 r_1 \Rightarrow f_1$ 用互换律并左须饰 $r_3 f_2$；
- 第 (5) 步将中间两项合并为 $r_3 f_2 * \bigl((\varepsilon_2 * l_2) \cdot (l_2 * \eta_2)\bigr) * g_1 r_1 = \mathrm{id}_{r_3 f_2 l_2 g_1 r_1}$（$l_2 \dashv r_2$ 的第一三角恒等式）并消去。

最后代回 $\delta = (f_1 * \varepsilon_1) \cdot (\alpha * r_1)$，由须饰对竖直复合的分配律得

$$
\begin{aligned}
&(\Phi(\alpha') * f_1) \cdot (g_2 * \Phi(\alpha)) \\
  &\quad = (r_3 f_2 f_1 * \varepsilon_1) \cdot (r_3 f_2 * \alpha * r_1) \\
  &\qquad \cdot (r_3 * \alpha' * g_1 r_1) \cdot (\eta_3 * g_2 g_1 r_1) \\
  &\quad = (r_3 f_2 f_1 * \varepsilon_1) \\
  &\qquad \cdot \bigl(r_3 * \bigl[(f_2 * \alpha) \cdot (\alpha' * g_1)\bigr] * r_1\bigr) \\
  &\qquad \cdot (\eta_3 * g_2 g_1 r_1) \\
  &\quad = \Phi\bigl((f_2 * \alpha) \cdot (\alpha' * g_1)\bigr).
\end{aligned}
$$

（顺带可见，对恒等方框 $\mathrm{id}_l : l * \mathrm{id}_a \Rightarrow \mathrm{id}_b * l$ 有 $\Phi(\mathrm{id}_l) = (r * \varepsilon) \cdot (\eta * r) = \mathrm{id}_r$，故配偶对应是方框水平复合的严格函子。）

**(2)集合拉回方框的 Beck–Chevalley 2-胞与同构性：**
在 $\mathbf{Set}$ 中给定拉回方框 $f \circ q = g \circ p$（$p : P \to B,\; q : P \to A,\; f : A \to C,\; g : B \to C$）。对任意函数 $u : X \to Y$，切片范畴间的后复合函子 $\Sigma_u : \mathbf{Set}/X \to \mathbf{Set}/Y$ 将 $(E \xrightarrow{h} X)$ 映至 $(E \xrightarrow{u \circ h} Y)$，拉回（基变换）函子 $u^* : \mathbf{Set}/Y \to \mathbf{Set}/X$ 将 $(D \xrightarrow{m} Y)$ 映至 $(X \times_Y D \xrightarrow{\pi_1} X)$。伴随 $\Sigma_u \dashv u^*$ 的单位与余单位显式为：

- 单位 $\eta^u_h : E \to X \times_Y E$，$e \mapsto (h(e), e)$（由 $h$ 与 $\mathrm{id}_E$ 诱导的拉回中介态射）；
- 余单位 $\varepsilon^u_m : X \times_Y D \to D$，$(x, d) \mapsto d$（第二投影 $\pi_2$，满足 $m \circ \pi_2 = u \circ \pi_1$）。

在 2-范畴 $\mathbf{Cat}$ 中，取定理 18.7 中的两对伴随为 $\Sigma_q \dashv q^*$（$\mathbf{Set}/P \rightleftarrows \mathbf{Set}/A$）与 $\Sigma_g \dashv g^*$（$\mathbf{Set}/B \rightleftarrows \mathbf{Set}/C$），上下水平 1-胞分别取 $\Sigma_p : \mathbf{Set}/P \to \mathbf{Set}/B$ 与 $\Sigma_f : \mathbf{Set}/A \to \mathbf{Set}/C$。因 $g \circ p = f \circ q$，典范自然同构 $\alpha : \Sigma_g \Sigma_p \xRightarrow{\cong} \Sigma_f \Sigma_q$ 对任意 $(k : E \to P) \in \mathbf{Set}/P$ 在底层集合上均为恒等映射 $\alpha_k = \mathrm{id}_E$。其配偶（Beck–Chevalley 2-胞）$\Phi(\alpha) : \Sigma_p q^* \Rightarrow g^* \Sigma_f$ 为

$$
\begin{aligned}
\Phi(\alpha)
  &= (g^* \Sigma_f * \varepsilon^q) \cdot (g^* * \alpha * q^*) \\
  &\quad \cdot (\eta^g * \Sigma_p q^*).
\end{aligned}
$$

对切片范畴 $\mathbf{Set}/A$ 中任意对象 $(h : E \to A)$，我们有

$$
\begin{aligned}
\Sigma_p(q^* h) &= \bigl(P \times_A E \xrightarrow{\;p \circ \pi_1\;} B\bigr), \\
  g^*(\Sigma_f h) &= \bigl(B \times_C E \xrightarrow{\;\pi'_1\;} B\bigr),
\end{aligned}
$$

其中 $P \times_A E = \{(z, e) \in P \times E \mid q(z) = h(e)\}$、$B \times_C E = \{(b, e) \in B \times E \mid g(b) = f(h(e))\}$，且 $g^*(\Sigma_f h)$ 的第二投影记作 $\pi'_2 : B \times_C E \to E$。逐层追踪 $\Phi(\alpha)_h : P \times_A E \to B \times_C E$ 在任意元素 $(z, e) \in P \times_A E$ 上的作用：

$$
\begin{aligned}
(z, e)
  &\xrightarrow{\;\eta^g_{\Sigma_p q^* h}\;} \bigl(p(z),\, (z, e)\bigr)
   \xrightarrow{\;g^*(\alpha_{q^* h})\;} \bigl(p(z),\, (z, e)\bigr) \\
  &\xrightarrow{\;g^*(\Sigma_f \varepsilon^q_h)\;} \bigl(p(z),\, \varepsilon^q_h(z, e)\bigr)
   = \bigl(p(z),\, e\bigr).
\end{aligned}
$$

由此可见 $\Phi(\alpha)_h$ 满足两个投影恒等式

$$
\pi'_1 \circ \Phi(\alpha)_h = p \circ \pi_1, \qquad
  \pi'_2 \circ \Phi(\alpha)_h = \pi_2 = \varepsilon^q_h.
$$

考察上下拼接的两个交换方框：

  
```mermaid
flowchart LR
    n0_0["P ×_A E"]
    n0_1["E"]
    n1_0["P"]
    n1_1["A"]
    n2_0["B"]
    n2_1["C"]
    n0_0 -->|"π_2 = ε^q_h"| n0_1
    n0_0 -->|"π_1"| n1_0
    n0_1 -->|"h"| n1_1
    n1_0 -->|"q"| n1_1
    n1_0 -->|"p"| n2_0
    n1_1 -->|"f"| n2_1
    n2_0 -->|"g"| n2_1
```

上方框是 $q^*(h)$ 的定义拉回，下方框按题设是已知拉回。由第 5 章的**拉回粘贴引理**，拼接后的外围大矩形亦为余跨度 $B \xrightarrow{g} C \xleftarrow{f \circ h} E$ 的拉回方框。另一方面，$(B \times_C E,\; \pi'_1,\; \pi'_2)$ 正是同一余跨度的拉回；而 $\Phi(\alpha)_h : P \times_A E \to B \times_C E$ 恰好是满足 $\pi'_1 \circ \Phi(\alpha)_h = p \circ \pi_1$ 与 $\pi'_2 \circ \Phi(\alpha)_h = \pi_2$ 的唯一中介态射。由拉回泛性质的唯一性，两个拉回对象之间的唯一中介态射必为 $\mathbf{Set}$ 中的同构（且因 $\pi'_1 \circ \Phi(\alpha)_h = p \circ \pi_1$，它正是切片范畴 $\mathbf{Set}/B$ 中的同构）。因为对所有 $h \in \operatorname{Ob}(\mathbf{Set}/A)$ 均成立，故 Beck–Chevalley 2-胞 $\Phi(\alpha) : \Sigma_p q^* \xRightarrow{\cong} g^* \Sigma_f$ 必为自然同构。（注：此论证仅依赖拉回粘贴引理，对任意具有拉回的范畴 $\mathcal{E}$ 均普遍成立。）

**18.2.** **(1)$\mathbb{S}\mathbf{pan}(\mathbf{Set})$ 中 $f_*$ 与 $f^*$ 的显式构造及绑定方框验证：**
先明确二重范畴 $\mathbb{S}\mathbf{pan}(\mathbf{Set})$ 的基本数据：对象 $A$ 的水平单位跨度为 $1_A \coloneqq (A \xleftarrow{\mathrm{id}_A} A \xrightarrow{\mathrm{id}_A} A)$；两跨度 $S = (A \xleftarrow{s_1} S \xrightarrow{s_2} B)$ 与 $T = (B \xleftarrow{t_1} T \xrightarrow{t_2} C)$ 的图序水平复合为拉回跨度

$$
S \odot T \coloneqq \bigl(A \xleftarrow{\;s_1 \circ \pi_1\;} S \times_B T \xrightarrow{\;t_2 \circ \pi_2\;} C\bigr),
$$

其中 $S \times_B T = \{(x, y) \in S \times T \mid s_2(x) = t_1(y)\}$。顶 $S$、底 $T$、左 $u : A \to C$、右 $v : B \to D$ 的 2-方框是满足 $t_1 \circ \alpha = u \circ s_1$ 与 $t_2 \circ \alpha = v \circ s_2$ 的函数 $\alpha : S \to T$；竖直复合为函数复合，水平复合为拉回诱导映射 $(\alpha \odot \gamma)(x, y) = (\alpha(x), \gamma(y))$；紧态射 $f : A \to B$ 上的水平单位方框 $U_f$（顶 $1_A$、底 $1_B$、左右皆为 $f$）由函数 $f : A \to B$ 给出。对任意跨度 $S : A \dashrightarrow B$，典范左、右单位子为

$$
\begin{aligned}
\lambda_S &: 1_A \odot S = A \times_A S \xrightarrow{\;\cong\;} S,
  \quad (s_1(x), x) \mapsto x, \\
  \rho_S &: S \odot 1_B = S \times_B B \xrightarrow{\;\cong\;} S,
  \quad (x, s_2(x)) \mapsto x.
\end{aligned}
$$

对任意函数 $f : A \to B$，定义其**伴侣跨度** $f_* : A \dashrightarrow B$ 与**共轭跨度** $f^* : B \dashrightarrow A$ 分别为

$$
\begin{aligned}
f_* &\coloneqq \bigl(A \xleftarrow{\;\mathrm{id}_A\;} A \xrightarrow{\;f\;} B\bigr), \\
  f^* &\coloneqq \bigl(B \xleftarrow{\;f\;} A \xrightarrow{\;\mathrm{id}_A\;} A\bigr).
\end{aligned}
$$

按定义 18.11，构造全部四个绑定 2-方框如下（方框内部写出顶点集合上的映射）：

  
```mermaid
flowchart LR
    n0_0["A"]
    n0_1["A"]
    n1_0["A"]
    n1_1["B"]
    n0_0 -.->|"1_A"| n0_1
    n0_0 -->|"id_A"| n1_0
    n0_1 -->|"f"| n1_1
    n1_0 -.->|"f_*"| n1_1
```

  
  
```mermaid
flowchart LR
    n0_0["A"]
    n0_1["B"]
    n1_0["B"]
    n1_1["B"]
    n0_0 -.->|"f_*"| n0_1
    n0_0 -->|"f"| n1_0
    n0_1 -->|"id_B"| n1_1
    n1_0 -.->|"1_B"| n1_1
```

  
```mermaid
flowchart LR
    n0_0["A"]
    n0_1["A"]
    n1_0["B"]
    n1_1["A"]
    n0_0 -.->|"1_A"| n0_1
    n0_0 -->|"f"| n1_0
    n0_1 -->|"id_A"| n1_1
    n1_0 -.->|"f^*"| n1_1
```

  
  
```mermaid
flowchart LR
    n0_0["B"]
    n0_1["A"]
    n1_0["B"]
    n1_1["B"]
    n0_0 -.->|"f^*"| n0_1
    n0_0 -->|"id_B"| n1_0
    n0_1 -->|"f"| n1_1
    n1_0 -.->|"1_B"| n1_1
```

先核验四张方框均与跨度双腿交换：

- $\eta_f = \mathrm{id}_A : A \to A$：左腿 $\mathrm{id}_A \circ \mathrm{id}_A = \mathrm{id}_A \circ \mathrm{id}_A$，右腿 $f \circ \mathrm{id}_A = f \circ \mathrm{id}_A$；
- $\varepsilon_f = f : A \to B$：左腿 $\mathrm{id}_B \circ f = f \circ \mathrm{id}_A$，右腿 $\mathrm{id}_B \circ f = \mathrm{id}_B \circ f$；
- $\tilde{\eta}_f = \mathrm{id}_A : A \to A$：左腿 $f \circ \mathrm{id}_A = f \circ \mathrm{id}_A$，右腿 $\mathrm{id}_A \circ \mathrm{id}_A = \mathrm{id}_A \circ \mathrm{id}_A$；
- $\tilde{\varepsilon}_f = f : A \to B$：左腿 $\mathrm{id}_B \circ f = \mathrm{id}_B \circ f$，右腿 $\mathrm{id}_B \circ f = f \circ \mathrm{id}_A$。

再验证定义 18.11 的全部粘贴恒等式：

1. **伴侣的竖直与水平粘贴**：
  竖直复合 $\varepsilon_f \circ \eta_f$ 顶为 $1_A$、底为 $1_B$、左右皆为 $f$，顶点映射为 $f \circ \mathrm{id}_A = f = U_f$。
  沿公共紧边 $f$ 水平复合 $\eta_f \odot \varepsilon_f$，顶为 $1_A \odot f_* = A \times_A A = \{(a, a) \mid a \in A\}$，底为 $f_* \odot 1_B = A \times_B B = \{(a, f(a)) \mid a \in A\}$，映射为
  
$$
\begin{aligned}
(\eta_f \odot \varepsilon_f)(a, a)
    &= \bigl(\eta_f(a), \varepsilon_f(a)\bigr) = \bigl(a, f(a)\bigr).
\end{aligned}
$$

  经由典范单位子 $\lambda_{f_*}^{-1}(a) = (a, a)$ 与 $\rho_{f_*}(a, f(a)) = a$，有
  
$$
\begin{aligned}
&\bigl(\rho_{f_*} \circ (\eta_f \odot \varepsilon_f) \circ \lambda_{f_*}^{-1}\bigr)(a) \\
    &\quad = \rho_{f_*}(a, f(a)) = a = \mathrm{id}_{f_*}(a),
\end{aligned}
$$

  即 $\rho_{f_*} \circ (\eta_f \odot \varepsilon_f) \circ \lambda_{f_*}^{-1} = \mathrm{id}_{f_*}$。
2. **共轭的竖直与水平粘贴**：
  竖直复合 $\tilde{\varepsilon}_f \circ \tilde{\eta}_f$ 顶为 $1_A$、底为 $1_B$、左为 $\mathrm{id}_B \circ f = f$、右为 $f \circ \mathrm{id}_A = f$，顶点映射为 $f \circ \mathrm{id}_A = f = U_f$。
  沿公共紧边 $f$ 水平复合 $\tilde{\varepsilon}_f \odot \tilde{\eta}_f$，顶为 $f^* \odot 1_A = A \times_A A = \{(a, a) \mid a \in A\}$，底为 $1_B \odot f^* = B \times_B A = \{(f(a), a) \mid a \in A\}$，映射为
  
$$
\begin{aligned}
(\tilde{\varepsilon}_f \odot \tilde{\eta}_f)(a, a)
    &= \bigl(\tilde{\varepsilon}_f(a), \tilde{\eta}_f(a)\bigr)
     = \bigl(f(a), a\bigr).
\end{aligned}
$$

  经由典范单位子 $\rho_{f^*}^{-1}(a) = (a, a)$ 与 $\lambda_{f^*}(f(a), a) = a$，有
  
$$
\begin{aligned}
&\bigl(\lambda_{f^*} \circ (\tilde{\varepsilon}_f \odot \tilde{\eta}_f) \circ \rho_{f^*}^{-1}\bigr)(a) \\
    &\quad = \lambda_{f^*}(f(a), a) = a = \mathrm{id}_{f^*}(a),
\end{aligned}
$$

  即 $\lambda_{f^*} \circ (\tilde{\varepsilon}_f \odot \tilde{\eta}_f) \circ \rho_{f^*}^{-1} = \mathrm{id}_{f^*}$。

**(2)在水平双范畴 $\mathbf{Span}(\mathbf{Set})$ 中直接验证内部伴随 $f_* \dashv f^*$：**
在图序复合 $\odot$ 下，计算两个拉回跨度复合：

$$
\begin{aligned}
f_* \odot f^* &= \bigl(A \xleftarrow{\;\pi_1\;} A \times_B A \xrightarrow{\;\pi_2\;} A\bigr), \\
  f^* \odot f_* &= \bigl(B \xleftarrow{\;f \circ \pi_1\;} A \times_A A \xrightarrow{\;f \circ \pi_2\;} B\bigr),
\end{aligned}
$$

其中核对 $A \times_B A = \{(a_1, a_2) \in A \times A \mid f(a_1) = f(a_2)\}$，而 $A \times_A A = \{(a, a) \mid a \in A\}$。按例 18.12 的拼接构造，直接定义跨度态射（球形 2-胞）作为单位 $\eta : 1_A \Rightarrow f_* \odot f^*$ 与余单位 $\varepsilon : f^* \odot f_* \Rightarrow 1_B$：

$$
\begin{aligned}
\eta &: A \to A \times_B A, & \eta(a) &= (a, a), \\
  \varepsilon &: A \times_A A \to B, & \varepsilon(a, a) &= f(a).
\end{aligned}
$$

二者均为良定义的跨度态射：$\pi_1(\eta(a)) = a = \mathrm{id}_A(a) = \pi_2(\eta(a))$，且 $\mathrm{id}_B(\varepsilon(a, a)) = f(a) = (f \circ \pi_1)(a, a) = (f \circ \pi_2)(a, a)$。

下面计入双范畴 $\mathbf{Span}(\mathbf{Set})$ 的结合子 $\alpha((x, y), z) = (x, (y, z))$ 与单位子 $\lambda, \rho$，逐元验证两条双范畴三角恒等式（对应定义 18.6 的图序版本）：

- **第一三角恒等式（作用在 $f_*$ 上）**：考察复合 2-胞
  
$$
\begin{aligned}
f_*
    &\xrightarrow{\;\lambda_{f_*}^{-1}\;} 1_A \odot f_*
     \xrightarrow{\;\eta \odot \mathrm{id}_{f_*}\;} (f_* \odot f^*) \odot f_* \\
    &\xrightarrow{\;\alpha_{f_*, f^*, f_*}\;} f_* \odot (f^* \odot f_*)
     \xrightarrow{\;\mathrm{id}_{f_*} \odot \varepsilon\;} f_* \odot 1_B
     \xrightarrow{\;\rho_{f_*}\;} f_*.
\end{aligned}
$$

  对任意 $a \in A$ 追踪像元：
  
$$
\begin{aligned}
a &\xrightarrow{\;\lambda_{f_*}^{-1}\;} (a, a)
       \xrightarrow{\;\eta \odot \mathrm{id}_{f_*}\;} \bigl((a, a), a\bigr) \\
      &\xrightarrow{\;\alpha\;} \bigl(a, (a, a)\bigr)
       \xrightarrow{\;\mathrm{id}_{f_*} \odot \varepsilon\;} \bigl(a, f(a)\bigr)
       \xrightarrow{\;\rho_{f_*}\;} a,
\end{aligned}
$$

  故整条复合严格等于 $\mathrm{id}_{f_*}$。
- **第二三角恒等式（作用在 $f^*$ 上）**：考察复合 2-胞
  
$$
\begin{aligned}
f^*
    &\xrightarrow{\;\rho_{f^*}^{-1}\;} f^* \odot 1_A
     \xrightarrow{\;\mathrm{id}_{f^*} \odot \eta\;} f^* \odot (f_* \odot f^*) \\
    &\xrightarrow{\;\alpha_{f^*, f_*, f^*}^{-1}\;} (f^* \odot f_*) \odot f^*
     \xrightarrow{\;\varepsilon \odot \mathrm{id}_{f^*}\;} 1_B \odot f^*
     \xrightarrow{\;\lambda_{f^*}\;} f^*.
\end{aligned}
$$

  对任意 $a \in A$ 追踪像元：
  
$$
\begin{aligned}
a &\xrightarrow{\;\rho_{f^*}^{-1}\;} (a, a)
       \xrightarrow{\;\mathrm{id}_{f^*} \odot \eta\;} \bigl(a, (a, a)\bigr) \\
      &\xrightarrow{\;\alpha^{-1}\;} \bigl((a, a), a\bigr)
       \xrightarrow{\;\varepsilon \odot \mathrm{id}_{f^*}\;} \bigl(f(a), a\bigr)
       \xrightarrow{\;\lambda_{f^*}\;} a,
\end{aligned}
$$

  故整条复合严格等于 $\mathrm{id}_{f^*}$。

因此 $(\eta, \varepsilon)$ 使 $f_* \dashv f^*$ 成为水平双范畴 $\mathbf{Span}(\mathbf{Set})$ 中的内部伴随（也表明 $\mathbb{S}\mathbf{pan}(\mathbf{Set})$ 是标架双范畴／装备）。

**18.3.** **(1)左同伦 $\simeq_L$ 与右同伦 $\simeq$ 的等价性：**
先由单纯恒等式（定义 18.13）记下对任意 1-单纯形 $f : x \to y$（即 $d_1 f = x,\; d_0 f = y$）两个退化 2-单纯形的三面：

$$
\begin{aligned}
(d_2, d_1, d_0)(s_0 f) &= \bigl(s_0(x),\, f,\, f\bigr), \\
  (d_2, d_1, d_0)(s_1 f) &= \bigl(f,\, f,\, s_0(y)\bigr).
\end{aligned}
$$

在顶点标号为 $(0, 1, 2, 3) = (x, x, y, y)$ 的四面体 $\Delta[3]$ 中，$d_0, d_1$ 面的顶点均为 $(x, y, y)$（右同伦面），$d_2, d_3$ 面的顶点均为 $(x, x, y)$（左同伦面）。

- **充分性（$f \simeq g \implies f \simeq_L g$，用单个 $\Lambda^2[3]$-号角）**：
  设 $\sigma \in \mathcal{C}_2$ 见证 $f \simeq g$，即 $(d_2, d_1, d_0)(\sigma) = (f, g, s_0(y))$。在 $\mathcal{C}$ 中指定三个 2-单纯形构成 $\Lambda^2[3]$-号角（缺失 $d_2$ 面）：
  
$$
\alpha_0 \coloneqq s_1(f), \qquad
    \alpha_1 \coloneqq \sigma, \qquad
    \alpha_3 \coloneqq s_0(f).
$$

  逐条核验 $\Lambda^2[3]$ 所需的全部三条面相容条件（对应 $d_i d_j = d_{j-1} d_i$，$i < j$）：
  
$$
\begin{aligned}
d_0(\alpha_1) &= d_0(\sigma) = s_0(y) = d_0(s_1 f) = d_0(\alpha_0), \\
    d_0(\alpha_3) &= d_0(s_0 f) = f = d_2(s_1 f) = d_2(\alpha_0), \\
    d_1(\alpha_3) &= d_1(s_0 f) = f = d_2(\sigma) = d_2(\alpha_1).
\end{aligned}
$$

  因 $\mathcal{C}$ 为拟范畴，该内号角 $\Lambda^2[3] \to \mathcal{C}$ 存在填补 $\Theta \in \mathcal{C}_3$ 满足 $(d_0, d_1, d_3)(\Theta) = (\alpha_0, \alpha_1, \alpha_3)$。令 $\tau \coloneqq d_2(\Theta) \in \mathcal{C}_2$，由单纯恒等式计算其三面：
  
$$
\begin{aligned}
d_2(\tau) &= d_2(d_2\Theta) = d_2(d_3\Theta) = d_2(s_0 f) = s_0(x), \\
    d_1(\tau) &= d_1(d_2\Theta) = d_1(d_1\Theta) = d_1(\sigma) = g, \\
    d_0(\tau) &= d_0(d_2\Theta) = d_1(d_0\Theta) = d_1(s_1 f) = f.
\end{aligned}
$$

  于是 $(d_2, d_1, d_0)(\tau) = (s_0(x), g, f)$，直接见证 $f \simeq_L g$。
- **必要性（$f \simeq_L g \implies f \simeq g$，对偶用单个 $\Lambda^1[3]$-号角）**：
  设 $\tau \in \mathcal{C}_2$ 见证 $f \simeq_L g$，即 $(d_2, d_1, d_0)(\tau) = (s_0(x), g, f)$。在同一个 $(x, x, y, y)$ 四面体中改取内号角 $\Lambda^1[3]$（保留 $d_0, d_2, d_3$ 面而缺失 $d_1$ 面）：
  
$$
\alpha_0 \coloneqq s_1(f), \qquad
    \alpha_2 \coloneqq \tau, \qquad
    \alpha_3 \coloneqq s_0(f).
$$

  核验全部三条相容条件：
  
$$
\begin{aligned}
d_0(\alpha_2) &= d_0(\tau) = f = d_1(s_1 f) = d_1(\alpha_0), \\
    d_0(\alpha_3) &= d_0(s_0 f) = f = d_2(s_1 f) = d_2(\alpha_0), \\
    d_2(\alpha_3) &= d_2(s_0 f) = s_0(x) = d_2(\tau) = d_2(\alpha_2).
\end{aligned}
$$

  取任意填补 $\Theta' \in \mathcal{C}_3$ 并令 $\sigma \coloneqq d_1(\Theta') \in \mathcal{C}_2$，则
  
$$
\begin{aligned}
d_2(\sigma) &= d_2(d_1\Theta') = d_1(d_3\Theta') = d_1(s_0 f) = f, \\
    d_1(\sigma) &= d_1(d_1\Theta') = d_1(d_2\Theta') = d_1(\tau) = g, \\
    d_0(\sigma) &= d_0(d_1\Theta') = d_0(d_0\Theta') = d_0(s_1 f) = s_0(y).
\end{aligned}
$$

  于是 $(d_2, d_1, d_0)(\sigma) = (f, g, s_0(y))$，直接见证 $f \simeq g$。

（注：由于四面体 $(x, x, y, y)$ 中 $d_2$ 为左同伦面、$d_1$ 为右同伦面，故从右同伦推出左同伦使用 $\Lambda^2[3]$，而逆方向对称地使用另一内号角 $\Lambda^1[3]$。）

**(2)诱导函子 $hF$ 与伴随 $h \dashv N$：**
设 $F : \mathcal{C} \to \mathcal{D}$ 为拟范畴间的单纯映射。定义 $hF : h\mathcal{C} \to h\mathcal{D}$ 在对象上为 $(hF)(x) \coloneqq F_0(x)$，在态射上为 $(hF)([f]) \coloneqq [F_1(f)]$。

1. **良定义与函子性**：
  若 $\sigma \in \mathcal{C}_2$ 见证 $f \simeq g$，因单纯映射 $F$ 与全部面和退化映射交换，故
  
$$
\begin{aligned}
(d_2, d_1, d_0)(F_2\sigma)
    &= \bigl(F_1(d_2\sigma),\, F_1(d_1\sigma),\, F_1(d_0\sigma)\bigr) \\
    &= \bigl(F_1(f),\, F_1(g),\, F_1(s_0 y)\bigr) \\
    &= \bigl(F_1(f),\, F_1(g),\, s_0(F_0 y)\bigr),
\end{aligned}
$$

  即 $F_2(\sigma)$ 见证 $F_1(f) \simeq F_1(g)$，因此 $[F_1(f)] = [F_1(g)]$，映射良定义。对恒等态射，
  
$$
(hF)(\mathrm{id}_x) = [F_1(s_0 x)] = [s_0(F_0 x)] = \mathrm{id}_{(hF)(x)}.
$$

  若 $[g] \circ [f] = [h]$ 由 $\sigma \in \mathcal{C}_2$（$(d_2, d_1, d_0)(\sigma) = (f, h, g)$）见证，则 $(d_2, d_1, d_0)(F_2\sigma) = (F_1 f, F_1 h, F_1 g)$，从而 $F_2(\sigma)$ 是 $(F_1 f, F_1 g)$ 在 $\mathcal{D}$ 中的 $\Lambda^1[2]$-填补，故
  
$$
\begin{aligned}
(hF)([g] \circ [f])
    &= [F_1(h)] = [F_1(g)] \circ [F_1(f)] \\
    &= (hF)([g]) \circ (hF)([f]).
\end{aligned}
$$

  此外显然 $h(\mathrm{id}_{\mathcal{C}}) = \mathrm{id}_{h\mathcal{C}}$ 且 $h(G \circ F) = hG \circ hF$，故 $h$ 是拟范畴范畴到 $\mathbf{Cat}$ 的函子。
2. **单位映射 $\eta_{\mathcal{C}} : \mathcal{C} \to N(h\mathcal{C})$ 的构造**：
  对每个 $n \ge 0$ 与 $0 \le i \le j \le n$，记 $\iota_{ij} : [1] \to [n]$ 为保序映射 $0 \mapsto i,\; 1 \mapsto j$，对 $\sigma \in \mathcal{C}_n$ 简记其棱 $\sigma|_{ij} \coloneqq \mathcal{C}(\iota_{ij})(\sigma) \in \mathcal{C}_1$（当 $i = j$ 时 $\sigma|_{ii} = s_0(\sigma(i))$）。定义 $(\eta_{\mathcal{C}})_0(x) \coloneqq x$，并对 $n \ge 1$ 令 $(\eta_{\mathcal{C}})_n(\sigma) \in N(h\mathcal{C})_n = \operatorname{Fun}([n], h\mathcal{C})$ 为脊柱链
  
$$
(\eta_{\mathcal{C}})_n(\sigma)
    \coloneqq \bigl([\sigma|_{0,1}],\; [\sigma|_{1,2}],\; \dots,\; [\sigma|_{n-1,n}]\bigr).
$$

  对任意 $0 \le i < j < k \le n$，子 2-单纯形 $\sigma|_{ijk} \in \mathcal{C}_2$ 满足 $(d_2, d_1, d_0)(\sigma|_{ijk}) = (\sigma|_{ij}, \sigma|_{ik}, \sigma|_{jk})$，故在 $h\mathcal{C}$ 中有 $[\sigma|_{jk}] \circ [\sigma|_{ij}] = [\sigma|_{ik}]$。对 $j - i$ 归纳立知，函子 $(\eta_{\mathcal{C}})_n(\sigma) : [n] \to h\mathcal{C}$ 将 $[n]$ 中任意箭 $(i \le j)$ 均映至 $[\sigma|_{ij}]$。于是对 $\mathbf{\Delta}$ 中任意保序映射 $\theta : [m] \to [n]$，复合函子 $(\eta_{\mathcal{C}})_n(\sigma) \circ \theta : [m] \to h\mathcal{C}$ 将边 $(r \to r+1)$ 映至
  
$$
\bigl[\sigma|_{\theta(r),\,\theta(r+1)}\bigr]
    = \bigl[(\mathcal{C}(\theta)\sigma)|_{r, r+1}\bigr],
$$

  恰等于 $(\eta_{\mathcal{C}})_m(\mathcal{C}(\theta)\sigma)$。因此 $\eta_{\mathcal{C}}$ 是单纯映射，且对任意 $F : \mathcal{C} \to \mathcal{D}$ 显然满足自然性 $N(hF) \circ \eta_{\mathcal{C}} = \eta_{\mathcal{D}} \circ F$。
3. **自然双射 $\operatorname{Fun}(h\mathcal{C}, \mathcal{A}) \cong \operatorname{Hom}_{\mathbf{sSet}}(\mathcal{C}, N(\mathcal{A}))$**：
  对任意小范畴 $\mathcal{A}$，由命题 18.14 知 $N(\mathcal{A})$ 是拟范畴。若 $\sigma \in N(\mathcal{A})_2$ 见证 $f \simeq g$，则 $(d_2, d_1, d_0)(\sigma) = (f, g, \mathrm{id}_y)$，按神经定义必有 $g = d_1(\sigma) = \mathrm{id}_y \circ f = f$，故同伦类均为单点集；由此得典范范畴同构 $\varepsilon_{\mathcal{A}} : h(N(\mathcal{A})) \xrightarrow{\cong} \mathcal{A}$，$x \mapsto x,\; [f] \mapsto f$。

  定义一对互逆映射：
  
$$
\begin{aligned}
\Phi &: \operatorname{Fun}(h\mathcal{C}, \mathcal{A}) \to \operatorname{Hom}_{\mathbf{sSet}}(\mathcal{C}, N(\mathcal{A})), \\
         &\quad \Phi(G) \coloneqq N(G) \circ \eta_{\mathcal{C}}; \\
    \Psi &: \operatorname{Hom}_{\mathbf{sSet}}(\mathcal{C}, N(\mathcal{A})) \to \operatorname{Fun}(h\mathcal{C}, \mathcal{A}), \\
         &\quad \Psi(F) \coloneqq \varepsilon_{\mathcal{A}} \circ hF.
\end{aligned}
$$

  检验互逆：
  
- 对任意函子 $G : h\mathcal{C} \to \mathcal{A}$，有 $\Psi(\Phi(G))(x) = (N(G)_0 \circ (\eta_{\mathcal{C}})_0)(x) = G(x)$，且 $\Psi(\Phi(G))([f]) = (N(G)_1 \circ (\eta_{\mathcal{C}})_1)(f) = G([f])$，故 $\Psi(\Phi(G)) = G$。
- 对任意单纯映射 $F : \mathcal{C} \to N(\mathcal{A})$ 与 $\sigma \in \mathcal{C}_n$，$\Phi(\Psi(F))_n(\sigma) = N(\Psi(F))_n((\eta_{\mathcal{C}})_n(\sigma))$ 的 $n$ 条脊柱边为
    
$$
\begin{aligned}
&\bigl(\Psi(F)([\sigma|_{0,1}]),\; \dots,\; \Psi(F)([\sigma|_{n-1,n}])\bigr) \\
      &\quad = \bigl(F_1(\sigma|_{0,1}),\; \dots,\; F_1(\sigma|_{n-1,n})\bigr).
\end{aligned}
$$

    另一方面，因 $F$ 为单纯映射，$F_n(\sigma) \in N(\mathcal{A})_n$ 的第 $i$ 条脊柱边恰为 $(F_n\sigma)|_{i,i+1} = F_1(\sigma|_{i,i+1})$。由于神经 $N(\mathcal{A})_n$ 中的 $n$-单纯形由其 $n$ 条脊柱边唯一决定，必有 $\Phi(\Psi(F))_n(\sigma) = F_n(\sigma)$，即 $\Phi(\Psi(F)) = F$。

  最后验证自然性：对任意单纯映射 $u : \mathcal{C}' \to \mathcal{C}$、函子 $v : \mathcal{A} \to \mathcal{A}'$ 与 $G : h\mathcal{C} \to \mathcal{A}$，利用 $N$ 的函子性与 $\eta$ 的自然性得
  
$$
\begin{aligned}
\Phi(v \circ G \circ hu)
    &= N(v \circ G \circ hu) \circ \eta_{\mathcal{C}'} \\
    &= N(v) \circ N(G) \circ N(hu) \circ \eta_{\mathcal{C}'} \\
    &= N(v) \circ N(G) \circ \eta_{\mathcal{C}} \circ u
     = N(v) \circ \Phi(G) \circ u.
\end{aligned}
$$

  故 $\Phi$ 在 $\mathcal{C}$ 与 $\mathcal{A}$ 中均自然，从而 $h \dashv N$ 成立。

**18.4.** **(1)用内号角 $\Lambda^2[3]$ 证明神经复合的结合律：**
沿用命题 18.14 充分性证明的记号：单纯集 $X$ 对所有内号角存在唯一填补；对可复合对 $a \xrightarrow{u} b \xrightarrow{v} c$，$\sigma_{v, u} \in X_2$ 为 $(d_2, d_0)(\sigma_{v,u}) = (u, v)$ 的唯一 $\Lambda^1[2]$-填补，且定义 $v \circ u \coloneqq d_1(\sigma_{v, u})$。

任取三条可复合 1-单纯形 $x \xrightarrow{f} y \xrightarrow{g} z \xrightarrow{h} w$。在顶点 $(0, 1, 2, 3) = (x, y, z, w)$ 上构造 $\Lambda^2[3]$-号角（给定 $d_0, d_1, d_3$ 面而缺失 $d_2$ 面）：

$$
\begin{aligned}
\alpha_0 &\coloneqq \sigma_{h, g}, &
  \alpha_1 &\coloneqq \sigma_{h,\, g \circ f}, &
  \alpha_3 &\coloneqq \sigma_{g, f},
\end{aligned}
$$

它们的三面 $(d_2, d_1, d_0)$ 依次为

$$
\begin{aligned}
(d_2, d_1, d_0)(\alpha_0) &= \bigl(g,\; h \circ g,\; h\bigr), \\
  (d_2, d_1, d_0)(\alpha_1) &= \bigl(g \circ f,\; h \circ (g \circ f),\; h\bigr), \\
  (d_2, d_1, d_0)(\alpha_3) &= \bigl(f,\; g \circ f,\; g\bigr).
\end{aligned}
$$

核验 $\Lambda^2[3]$ 的全部三条公共棱相容条件：

$$
\begin{aligned}
d_0(\alpha_1) &= h = d_0(\alpha_0) && (\text{棱 } 23), \\
  d_0(\alpha_3) &= g = d_2(\alpha_0) && (\text{棱 } 12), \\
  d_1(\alpha_3) &= g \circ f = d_2(\alpha_1) && (\text{棱 } 02).
\end{aligned}
$$

由 $X$ 的唯一 $\Lambda^2[3]$-填补性质，存在唯一 3-单纯形 $\tau \in X_3$ 使 $(d_0, d_1, d_3)(\tau) = (\alpha_0, \alpha_1, \alpha_3)$。由单纯恒等式计算缺面 $d_2(\tau) \in X_2$ 的三条边：

$$
\begin{aligned}
d_2(d_2\tau) &= d_2(d_3\tau) = d_2(\sigma_{g, f}) = f, \\
  d_0(d_2\tau) &= d_1(d_0\tau) = d_1(\sigma_{h, g}) = h \circ g, \\
  d_1(d_2\tau) &= d_1(d_1\tau) = d_1(\sigma_{h,\, g \circ f}) = h \circ (g \circ f).
\end{aligned}
$$

前两式表明 $d_2(\tau)$ 是以 $(f,\; h \circ g)$ 为 $(d_2, d_0)$-面的 $\Lambda^1[2]$-填补；由 $\Lambda^1[2]$-填补的唯一性必有 $d_2(\tau) = \sigma_{h \circ g, f}$。比较两侧的 $d_1$-面即得结合律：

$$
\begin{aligned}
h \circ (g \circ f)
  &= d_1(d_2\tau) = d_1(\sigma_{h \circ g, f}) \\
  &= (h \circ g) \circ f.
\end{aligned}
$$

**(2)神经 $N(\mathcal{C})$ 为 Kan 复形当且仅当 $\mathcal{C}$ 为群胚：**

**必要性（$\Rightarrow$）：**
设 $N(\mathcal{C})$ 是 Kan 复形，任取 $\mathcal{C}$ 中态射 $f : x \to y$。

- **用 $\Lambda^0[2]$ 构造左逆**：指定 $d_2$-面为 $f : x \to y$（棱 $0 \to 1$）、$d_1$-面为 $\mathrm{id}_x : x \to x$（棱 $0 \to 2$）。因 $d_1(f) = x = d_1(\mathrm{id}_x)$（公共顶点 $0 = x$），此数据定义外号角 $\Lambda^0[2] \to N(\mathcal{C})$。取填补 $\sigma \in N(\mathcal{C})_2$ 并令 $g \coloneqq d_0(\sigma) : y \to x$，由神经定义有
  
$$
g \circ f = d_0(\sigma) \circ d_2(\sigma) = d_1(\sigma) = \mathrm{id}_x.
$$
- **用 $\Lambda^2[2]$ 构造右逆**：对称地指定 $d_0$-面为 $f : x \to y$（棱 $1 \to 2$）、$d_1$-面为 $\mathrm{id}_y : y \to y$（棱 $0 \to 2$）。因 $d_0(f) = y = d_0(\mathrm{id}_y)$（公共顶点 $2 = y$），此数据定义外号角 $\Lambda^2[2] \to N(\mathcal{C})$。取填补 $\tau \in N(\mathcal{C})_2$ 并令 $r \coloneqq d_2(\tau) : y \to x$，则
  
$$
f \circ r = d_0(\tau) \circ d_2(\tau) = d_1(\tau) = \mathrm{id}_y.
$$

由结合律立得 $g = g \circ (f \circ r) = (g \circ f) \circ r = r$，故 $f$ 可逆。因 $f$ 任意，$\mathcal{C}$ 为群胚。

**充分性（$\Leftarrow$）：**
设 $\mathcal{C}$ 为群胚。由命题 18.14，$N(\mathcal{C})$ 对全部内号角 $\Lambda^k[n]$（$n \ge 2,\; 0 < k < n$）已有唯一填补，现证全部外号角 $\Lambda^0[n]$ 与 $\Lambda^n[n]$（$n \ge 2$）亦存在唯一填补。

1. **情形 $n = 2$**：
  对 $\Lambda^0[2] \to N(\mathcal{C})$，给定公共起点的 $d_2 = (f : x \to y)$ 与 $d_1 = (h : x \to z)$。令 $g \coloneqq h \circ f^{-1} : y \to z$，则 $g \circ f = h$，故 $\sigma \coloneqq (f, g) \in N(\mathcal{C})_2$ 给出唯一填补。对 $\Lambda^2[2] \to N(\mathcal{C})$，给定公共终点的 $d_0 = (g : y \to z)$ 与 $d_1 = (h : x \to z)$，令 $f \coloneqq g^{-1} \circ h : x \to y$，则 $\sigma \coloneqq (f, g) \in N(\mathcal{C})_2$ 给出唯一填补。
2. **情形 $n \ge 3$ 的 $\Lambda^0[n]$**：
  设 $\varphi : \Lambda^0[n] \to N(\mathcal{C})$ 给定了全部面 $d_m$（$m \in \{1, \dots, n\}$）。首先每条脊柱边 $(i \to i+1)$（$0 \le i \le n-1$）皆落入某个给定面 $d_m$：$i = 0$ 时落入 $d_2$；$i = 1$ 时落入 $d_3$；$i \ge 2$ 时落入 $d_1$。记 $f_{i+1} \coloneqq \varphi|_{i, i+1}$，则 $\varphi$ 唯一确定候选 $n$-链 $\sigma \coloneqq (f_1, \dots, f_n) \in N(\mathcal{C})_n$。

  检验 $d_m(\sigma) = \varphi|_{d_m}$（$1 \le m \le n$）只需核对 $d_m$ 的全部脊柱边。当 $m = n$ 时，$d_n$ 的脊柱边即为 $(0,1),\dots,(n-2, n-1)$，自动吻合。当 $1 \le m \le n-1$ 时，唯一非原脊柱的新边是 $(m-1 \to m+1)$，需证 $\varphi|_{m-1, m+1} = f_{m+1} \circ f_m$：
  
- 若 $n \ge 4$，由于 $|\{1, \dots, n\} \setminus \{m-1, m, m+1\}| \ge n - 3 \ge 1$，存在 $r \in \{1, \dots, n\}$ 使子 2-单纯形 $(m-1, m, m+1)$ 完整落入 $d_r \subset \Lambda^0[n]$，故在 $N(\mathcal{C})_2$ 中必有 $\varphi|_{m-1, m+1} = f_{m+1} \circ f_m$；
- 若 $n = 3$，对 $m = 1$，2-单纯形 $(0, 1, 2)$ 即为 $d_3 \subset \Lambda^0[3]$，立得 $\varphi|_{02} = f_2 \circ f_1$（继而由 $d_1$ 面得 $\varphi|_{03} = f_3 \circ \varphi|_{02} = f_3 \circ f_2 \circ f_1$）。对 $m = 2$，在 $d_2$ 面（顶点 $0, 1, 3$）中满足 $\varphi|_{13} \circ \varphi|_{01} = \varphi|_{03}$，即
    
$$
\varphi|_{13} \circ f_1 = f_3 \circ f_2 \circ f_1.
$$

    因 $\mathcal{C}$ 为群胚，右乘 $f_1^{-1}$ 消去 $f_1$ 即得 $\varphi|_{13} = f_3 \circ f_2$。

  从而对全部 $m \in \{1, \dots, n\}$ 皆有 $d_m(\sigma) = \varphi|_{d_m}$，故 $\sigma$ 是 $\Lambda^0[n]$ 的唯一填补。
3. **情形 $n \ge 3$ 的 $\Lambda^n[n]$**：
  完全对偶（等价于对对偶群胚 $\mathcal{C}^{\mathrm{op}}$ 的神经 $N(\mathcal{C}^{\mathrm{op}}) \cong N(\mathcal{C})^{\mathrm{op}}$ 应用 $\Lambda^0[n]$）：全部脊柱边均含于 $\{d_0, \dots, d_{n-1}\}$（$i = 0$ 在 $d_2$ 中，$i \ge 1$ 在 $d_0$ 中），确定唯一候选 $\sigma = (f_1, \dots, f_n)$；核验 $d_m(\sigma) = \varphi|_{d_m}$ 时，除 $n = 3,\; m = 1$ 外其余 2-面 $(m-1, m, m+1)$ 皆落入某 $d_r$（$0 \le r \le n-1$）；而在 $n = 3,\; m = 1$ 时，$d_0$ 给出 $\varphi|_{13} = f_3 \circ f_2$，$d_2$ 给出 $\varphi|_{03} = f_3 \circ f_2 \circ f_1$，$d_1$ 给出 $f_3 \circ \varphi|_{02} = \varphi|_{03} = f_3 \circ f_2 \circ f_1$，左乘 $f_3^{-1}$ 即得 $\varphi|_{02} = f_2 \circ f_1$。

综上，$N(\mathcal{C})$ 是 Kan 复形当且仅当 $\mathcal{C}$ 是群胚。

**18.5.** 全题严格限定在 Martin-Löf 依值类型论中，仅使用 $\mathrm{refl}$ 与路径归纳规则 $J$（定义 18.27），绝不假定 UIP 或 $K$-公理；每次调用 $J$ 时被消去路径的两个端点均保持为自由变量。

**(1)道路逆 $\mathrm{inv}$ 与串联 $\cdot$ 的显式构造：**\nopagebreak

- **道路逆 $\mathrm{inv}$**：取类型族 $C_{\mathrm{inv}}(x, y, p) \coloneqq (y =_A x)$ 与基准项 $c_{\mathrm{inv}}(x) \coloneqq \mathrm{refl}_x : x =_A x$，定义
  
$$
\begin{aligned}
\mathrm{inv}
    &\coloneqq J(C_{\mathrm{inv}}, c_{\mathrm{inv}}) \\
    &\phantom{\coloneqq} : \prod_{x, y : A} (x =_A y) \to (y =_A x),
\end{aligned}
$$

  记 $p^{-1} \coloneqq \mathrm{inv}_{x, y}(p)$。由 $J$ 的计算规则，有判断等式 $(\mathrm{refl}_x)^{-1} \equiv \mathrm{refl}_x$。
- **道路串联 $\cdot$**：对第一条路径 $p$ 施单重路径归纳，取类型族
  
$$
C_{\mathrm{cat}}(x, y, p) \coloneqq \prod_{z : A} (y =_A z) \to (x =_A z)
$$

  与基准项 $c_{\mathrm{cat}}(x) \coloneqq \lambda (z : A).\, \lambda (q : x =_A z).\, q$，定义
  
$$
\begin{aligned}
\mathrm{concat}
    &\coloneqq J(C_{\mathrm{cat}}, c_{\mathrm{cat}}) \\
    &\phantom{\coloneqq} : \prod_{x, y : A} (x =_A y) \to \prod_{z : A} (y =_A z) \to (x =_A z),
\end{aligned}
$$

  记 $p \cdot q \coloneqq \mathrm{concat}_{x, y}(p, z, q)$。由 $J$ 的计算规则，对任意 $x, z : A$ 与 $q : x =_A z$ 成立判断等式
  
$$
\mathrm{refl}_x \cdot q \equiv q.
$$

**(2)群胚定律的高阶路径证明：**

1. **左单位律** $\mathrm{lu} : \prod_{x, y : A}\prod_{p : x =_A y} (\mathrm{refl}_x \cdot p = p)$：
  因 $\mathrm{refl}_x \cdot p \equiv p$ 为判断等式，直接取 $\mathrm{lu}_{x, y}(p) \coloneqq \mathrm{refl}_p$。
2. **右单位律** $\mathrm{ru} : \prod_{x, y : A}\prod_{p : x =_A y} (p \cdot \mathrm{refl}_y = p)$：
  对 $p : x =_A y$ 施 $J$，取 $C_{\mathrm{ru}}(x, y, p) \coloneqq (p \cdot \mathrm{refl}_y =_{x =_A y} p)$。当 $y \equiv x,\; p \equiv \mathrm{refl}_x$ 时，因 $\mathrm{refl}_x \cdot \mathrm{refl}_x \equiv \mathrm{refl}_x$，取基准项 $c_{\mathrm{ru}}(x) \coloneqq \mathrm{refl}_{\mathrm{refl}_x}$。令 $\mathrm{ru} \coloneqq J(C_{\mathrm{ru}}, c_{\mathrm{ru}})$，且有判断等式 $\mathrm{ru}(\mathrm{refl}_x) \equiv \mathrm{refl}_{\mathrm{refl}_x}$。结合 $\mathrm{lu}$ 即得 $\mathrm{refl}_x \cdot p = p = p \cdot \mathrm{refl}_y$。
3. **结合律**：构造 $\mathrm{assoc}$ 见证 $(p \cdot q) \cdot r = p \cdot (q \cdot r)$。仅对 $p : w =_A x$ 施 $J$，取类型族
  
$$
\begin{aligned}
C_{\mathrm{assoc}}(w, x, p)
    &\coloneqq \prod_{y, z : A}\;\prod_{q : x =_A y}\;\prod_{r : y =_A z} \\
    &\qquad \bigl((p \cdot q) \cdot r =_{w =_A z} p \cdot (q \cdot r)\bigr).
\end{aligned}
$$

  当 $x \equiv w,\; p \equiv \mathrm{refl}_w$ 时，两端均判断归约为同一项：
  
$$
(\mathrm{refl}_w \cdot q) \cdot r \equiv q \cdot r \equiv \mathrm{refl}_w \cdot (q \cdot r),
$$

  故取 $c_{\mathrm{assoc}}(w) \coloneqq \lambda y\, z\, q\, r.\, \mathrm{refl}_{q \cdot r}$，令 $\mathrm{assoc} \coloneqq J(C_{\mathrm{assoc}}, c_{\mathrm{assoc}})$。
4. **右逆元律** $\mathrm{rinv} : \prod_{x, y : A}\prod_{p : x =_A y} (p \cdot p^{-1} = \mathrm{refl}_x)$：
  对 $p$ 施 $J$，取 $C_{\mathrm{rinv}}(x, y, p) \coloneqq (p \cdot p^{-1} =_{x =_A x} \mathrm{refl}_x)$。当 $p \equiv \mathrm{refl}_x$ 时，$\mathrm{refl}_x \cdot (\mathrm{refl}_x)^{-1} \equiv \mathrm{refl}_x \cdot \mathrm{refl}_x \equiv \mathrm{refl}_x$，取 $c_{\mathrm{rinv}}(x) \coloneqq \mathrm{refl}_{\mathrm{refl}_x}$，令 $\mathrm{rinv} \coloneqq J(C_{\mathrm{rinv}}, c_{\mathrm{rinv}})$。
5. **左逆元律** $\mathrm{linv} : \prod_{x, y : A}\prod_{p : x =_A y} (p^{-1} \cdot p = \mathrm{refl}_y)$：
  对 $p$ 施 $J$，取 $C_{\mathrm{linv}}(x, y, p) \coloneqq (p^{-1} \cdot p =_{y =_A y} \mathrm{refl}_y)$。当 $p \equiv \mathrm{refl}_x$ 时，$(\mathrm{refl}_x)^{-1} \cdot \mathrm{refl}_x \equiv \mathrm{refl}_x$，取 $c_{\mathrm{linv}}(x) \coloneqq \mathrm{refl}_{\mathrm{refl}_x}$，令 $\mathrm{linv} \coloneqq J(C_{\mathrm{linv}}, c_{\mathrm{linv}})$。

**(3)$\Omega^2(A, x_0)$ 上复合的 Eckmann–Hilton 交换律：**
由于 $\Omega^2(A, x_0) = (\mathrm{refl}_{x_0} =_{\Omega(A, x_0)} \mathrm{refl}_{x_0})$ 中路径端点固定，须先对自由端点的一般 2-路径建立须饰与弱互换律，再特化到 $\mathrm{refl}_{x_0}$：

1. **2-路径的左右须饰**：对任意 $x, y, z : A$、$p, q : x =_A y$、$r, s : y =_A z$ 与 2-路径 $\alpha : p = q$、$\beta : r = s$：
  
- **右须饰** $\alpha \cdot_R r : (p \cdot r = q \cdot r)$：对自由路径 $r : y =_A z$ 施 $J$，基准情形（$z \equiv y,\; r \equiv \mathrm{refl}_y$）定义为
    
$$
\begin{aligned}
\alpha \cdot_R \mathrm{refl}_y
      &\coloneqq \bigl(\mathrm{ru}(p) \cdot \alpha\bigr) \cdot \mathrm{ru}(q)^{-1} \\
      &\phantom{\coloneqq} : p \cdot \mathrm{refl}_y = q \cdot \mathrm{refl}_y;
\end{aligned}
$$
- **左须饰** $p \cdot_L \beta : (p \cdot r = p \cdot s)$：对自由路径 $p : x =_A y$ 施 $J$，基准情形（$y \equiv x,\; p \equiv \mathrm{refl}_x$）因 $\mathrm{refl}_x \cdot r \equiv r$ 与 $\mathrm{refl}_x \cdot s \equiv s$ 直接定义为
    
$$
\mathrm{refl}_x \cdot_L \beta \coloneqq \beta : \mathrm{refl}_x \cdot r = \mathrm{refl}_x \cdot s.
$$
2. **水平复合与弱互换律**：定义两种 2-路径水平复合（类型均为 $p \cdot r = q \cdot s$）：
  
$$
\begin{aligned}
\alpha \star \beta &\coloneqq (\alpha \cdot_R r) \cdot (q \cdot_L \beta), \\
    \alpha \star' \beta &\coloneqq (p \cdot_L \beta) \cdot (\alpha \cdot_R s).
\end{aligned}
$$

  声称存在 3-路径 $\mathrm{ich}(\alpha, \beta) : (\alpha \star \beta = \alpha \star' \beta)$。证明采用四重 $J$ 归纳：先对自由 2-路径 $\alpha : p = q$ 与 $\beta : r = s$ 依次施 $J$，化归为 $q \equiv p,\; \alpha \equiv \mathrm{refl}_p$ 与 $s \equiv r,\; \beta \equiv \mathrm{refl}_r$；再对自由 1-路径 $p : x =_A y$ 与 $r : y =_A z$ 依次施 $J$，化归为 $p \equiv r \equiv \mathrm{refl}_x$。此时由计算规则 $\mathrm{ru}(\mathrm{refl}_x) \equiv \mathrm{refl}_{\mathrm{refl}_x}$ 得
  
$$
\begin{aligned}
\mathrm{refl}_{\mathrm{refl}_x} \cdot_R \mathrm{refl}_x
    &\equiv (\mathrm{refl}_{\mathrm{refl}_x} \cdot \mathrm{refl}_{\mathrm{refl}_x})
            \cdot (\mathrm{refl}_{\mathrm{refl}_x})^{-1} \\
    &\equiv \mathrm{refl}_{\mathrm{refl}_x}, \\
    \mathrm{refl}_x \cdot_L \mathrm{refl}_{\mathrm{refl}_x}
    &\equiv \mathrm{refl}_{\mathrm{refl}_x},
\end{aligned}
$$

  故 $\mathrm{refl}_{\mathrm{refl}_x} \star \mathrm{refl}_{\mathrm{refl}_x}$ 与 $\mathrm{refl}_{\mathrm{refl}_x} \star' \mathrm{refl}_{\mathrm{refl}_x}$ 均判断归约为 $\mathrm{refl}_{\mathrm{refl}_x}$，直接由 $\mathrm{refl}_{\mathrm{refl}_{\mathrm{refl}_x}}$ 见证。
3. **特化到 $\Omega^2(A, x_0)$**：任取 $\alpha, \beta : \Omega^2(A, x_0)$（即 $p = q = r = s = \mathrm{refl}_{x_0}$）。一方面 $\mathrm{refl}_{x_0} \cdot_L \beta \equiv \beta$；另一方面由 $\mathrm{ru}(\mathrm{refl}_{x_0}) \equiv \mathrm{refl}_{\mathrm{refl}_{x_0}}$ 与判断左单位律，
  
$$
\begin{aligned}
\alpha \cdot_R \mathrm{refl}_{x_0}
    &\equiv (\mathrm{refl}_{\mathrm{refl}_{x_0}} \cdot \alpha) \cdot \mathrm{refl}_{\mathrm{refl}_{x_0}} \\
    &\equiv \alpha \cdot \mathrm{refl}_{\mathrm{refl}_{x_0}}.
\end{aligned}
$$

  在类型 $\Omega(A, x_0)$ 上应用第 (2) 问已证的右单位律，得 3-路径
  
$$
\begin{aligned}
u_\alpha &\coloneqq \mathrm{ru}_{\Omega(A, x_0)}(\alpha) \\
    &\phantom{\coloneqq} : (\alpha \cdot_R \mathrm{refl}_{x_0}) =_{\Omega^2(A, x_0)} \alpha.
\end{aligned}
$$

  将 3-路径 $u_\alpha$ 分别右须饰与左须饰 $\beta$（即在类型 $\Omega(A, x_0)$ 的 2-路径上应用第 1 步的须饰构造）；注意 $\alpha \star \beta \equiv (\alpha \cdot_R \mathrm{refl}_{x_0}) \cdot \beta$ 且 $\alpha \star' \beta \equiv \beta \cdot (\alpha \cdot_R \mathrm{refl}_{x_0})$，故得两条 3-路径：
  
$$
\begin{aligned}
u_\alpha \cdot_R \beta &: \alpha \star \beta = \alpha \cdot \beta, \\
    \beta \cdot_L u_\alpha &: \alpha \star' \beta = \beta \cdot \alpha.
\end{aligned}
$$

  最终依次拼接三条 3-路径即得 Eckmann–Hilton 交换同伦：
  
$$
\begin{aligned}
\alpha \cdot \beta
    &\xlongequal{\;(u_\alpha \cdot_R \beta)^{-1}\;} \alpha \star \beta
     \xlongequal{\;\mathrm{ich}(\alpha, \beta)\;} \alpha \star' \beta \\
    &\xlongequal{\;\beta \cdot_L u_\alpha\;} \beta \cdot \alpha.
\end{aligned}
$$

由此仅凭 $J$-规则（仿照定理 18.2）即证明 $\Omega^2(A, x_0)$ 上的路径串联在 3-路径（同伦）意义下满足交换律。

**18.6.** **(1)TypeScript 外号角填补检测与 $N([2])$、$N(\mathbb{Z}/2\mathbb{Z})$ 对比实验：**
下面给出完整的 TypeScript 实现：沿用本章 `SimplicialSet2` 与 `FinCat` 接口，新增外号角 $\Lambda^0[2]$（给定公共起点的 $d_2 = f,\; d_1 = h$）与 $\Lambda^2[2]$（给定公共终点的 $d_0 = g,\; d_1 = h$）填补检测函数，并对 $[2] = (0 \to 1 \to 2)$ 与 $\mathbb{Z}/2\mathbb{Z}$ 运行实证对比：

```typescript
// 二维截断单纯集与有限范畴骨架 (续本章定义)
interface SimplicialSet2 {
  readonly s0: readonly string[];
  readonly s1: readonly string[];
  readonly s2: readonly string[];
  d1(i: 0 | 1, e: string): string;
  d2(i: 0 | 1 | 2, t: string): string;
  deg0(v: string): string;
  deg1(j: 0 | 1, e: string): string;
}
interface FinCat {
  readonly objs: readonly string[];
  readonly mors: readonly string[];
  src(f: string): string;
  tgt(f: string): string;
  idOf(a: string): string;
  comp(g: string, f: string): string;
}

function verifySimplicial2(X: SimplicialSet2): boolean {
  for (const v of X.s0) {
    const idv = X.deg0(v);
    if (X.d1(0, idv) !== v || X.d1(1, idv) !== v) return false;
    if (X.deg1(0, idv) !== X.deg1(1, idv)) return false;
  }
  for (const e of X.s1) {
    const t0 = X.deg1(0, e);
    const t1 = X.deg1(1, e);
    if (X.d2(0, t0) !== e || X.d2(1, t0) !== e) return false;
    if (X.d2(2, t0) !== X.deg0(X.d1(1, e))) return false;
    if (X.d2(0, t1) !== X.deg0(X.d1(0, e))) return false;
    if (X.d2(1, t1) !== e || X.d2(2, t1) !== e) return false;
  }
  for (const t of X.s2) {
    if (X.d1(0, X.d2(1, t)) !== X.d1(0, X.d2(0, t))) return false;
    if (X.d1(0, X.d2(2, t)) !== X.d1(1, X.d2(0, t))) return false;
    if (X.d1(1, X.d2(2, t)) !== X.d1(1, X.d2(1, t))) return false;
  }
  return true;
}

function nerve2(C: FinCat): SimplicialSet2 {
  const s2: string[] = [];
  for (const f of C.mors) {
    for (const g of C.mors) {
      if (C.tgt(f) === C.src(g)) s2.push(`${f};${g}`);
    }
  }
  return {
    s0: C.objs, s1: C.mors, s2,
    d1: (i, e) => (i === 0 ? C.tgt(e) : C.src(e)),
    d2: (i, t) => {
      const [f, g] = t.split(";");
      return i === 2 ? f : i === 0 ? g : C.comp(g, f);
    },
    deg0: (v) => C.idOf(v),
    deg1: (j, e) =>
      j === 0 ? `${C.idOf(C.src(e))};${e}`
              : `${e};${C.idOf(C.tgt(e))}`,
  };
}

function classifyInnerHorns(X: SimplicialSet2): string {
  let allUnique = true;
  for (const f of X.s1) {
    for (const g of X.s1) {
      if (X.d1(0, f) !== X.d1(1, g)) continue;
      const n = X.s2.filter(
        (t) => X.d2(2, t) === f && X.d2(0, t) === g
      ).length;
      if (n === 0) return "incomplete";
      if (n > 1) allUnique = false;
    }
  }
  return allUnique ? "nerve-unique" : "quasicat-exists";
}

// 外号角 Lambda0[2] (给 d2=f, d1=h) 与 Lambda2[2] (给 d0=g, d1=h)
function outerHorn0Fillers(
  X: SimplicialSet2, f: string, h: string
): string[] {
  if (X.d1(1, f) !== X.d1(1, h)) return [];
  return X.s2.filter(
    (t) => X.d2(2, t) === f && X.d2(1, t) === h
  );
}

function outerHorn2Fillers(
  X: SimplicialSet2, g: string, h: string
): string[] {
  if (X.d1(0, g) !== X.d1(0, h)) return [];
  return X.s2.filter(
    (t) => X.d2(0, t) === g && X.d2(1, t) === h
  );
}

function inspectOuterHorns(X: SimplicialSet2) {
  const missing0: string[] = [];
  const missing2: string[] = [];
  for (const e of X.s1) {
    for (const h of X.s1) {
      if (X.d1(1, e) === X.d1(1, h)) {
        if (outerHorn0Fillers(X, e, h).length === 0)
          missing0.push(`(${e},${h})`);
      }
      if (X.d1(0, e) === X.d1(0, h)) {
        if (outerHorn2Fillers(X, e, h).length === 0)
          missing2.push(`(${e},${h})`);
      }
    }
  }
  return {
    kanOuterOk: missing0.length === 0 && missing2.length === 0,
    missing0,
    missing2,
  };
}

// 1. 三元偏序范畴 [2] = (0 -> 1 -> 2)
const catPoset2: FinCat = {
  objs: ["0", "1", "2"],
  mors: ["00", "11", "22", "01", "12", "02"],
  src: (e) => e[0],
  tgt: (e) => e[1],
  idOf: (a) => a + a,
  comp: (g, f) => f[0] + g[1],
};

// 2. 二阶循环群 Z/2Z (单对象群胚)
const catZ2: FinCat = {
  objs: ["*"],
  mors: ["e", "a"],
  src: () => "*",
  tgt: () => "*",
  idOf: () => "e",
  comp: (g, f) => (g === f ? "e" : "a"),
};

for (const [name, C] of [
  ["N([2])", catPoset2],
  ["N(Z/2Z)", catZ2],
] as const) {
  const N = nerve2(C);
  console.log({
    name,
    valid: verifySimplicial2(N),
    inner: classifyInnerHorns(N),
    ...inspectOuterHorns(N),
  });
}
```

**实验输出与理论印证**：
{

- $N([2])$ 含 10 个 2-单纯形，`verifySimplicial2` 为 `true`，`classifyInnerHorns` 返回 `"nerve-unique"`；但 `kanOuterOk` 为 `false`，存在 4 个无解 $\Lambda^0[2]$-号角 `(01,00)`, `(12,11)`, `(02,00)`, `(02,01)`（如 $0 \to 1$ 无左逆）及 4 个无解 $\Lambda^2[2]$-号角 `(01,11)`, `(12,22)`, `(02,22)`, `(02,12)`（无右逆）。
- $N(\mathbb{Z}/2\mathbb{Z})$ 含 4 个 2-单纯形，`verifySimplicial2` 为 `true`，`classifyInnerHorns` 为 `"nerve-unique"`，且 `kanOuterOk` 为 `true`（`missing0` 与 `missing2` 皆空），因每个非单位元 $a$ 皆以自身为逆，与习题 18.4(2)完全吻合。
}

**(2)Haskell 中仅用 `elimJ` 实现 `cong` 及函子性／输运复合律断言：**

```haskell
{-# LANGUAGE GADTs, RankNTypes #-}
import Data.Proxy (Proxy(..))

-- 等式类型、路径归纳、输运与路径串联 (续本章定义)
data Id a b where Refl :: Id a a
instance Eq (Id a b) where Refl == Refl = True

elimJ :: (forall x. c x x) -> Id a b -> c a b
elimJ base Refl = base

newtype Lift f a b = Lift { unLift :: f a -> f b }
transport :: Id a b -> f a -> f b
transport p = unLift (elimJ (Lift id) p)

newtype Comp c a b = Comp { unComp :: Id b c -> Id a c }
concatP :: Id a b -> Id b c -> Id a c
concatP p = unComp (elimJ (Comp id) p)

-- 仅用 elimJ 实现同余映射 cong (类型构造子对路径的作用)
newtype Cong f a b = Cong { unCong :: Id (f a) (f b) }
cong :: Id a b -> Id (f a) (f b)
cong p = unCong (elimJ (Cong Refl) p)

-- 借 Proxy 显式绑定类型构造子 f 以消除多态歧义
congAs :: Proxy f -> Id a b -> Id (f a) (f b)
congAs _ = cong

-- 函子性断言: 保恒等路径与保串联
lawCongId :: Proxy f -> Id a a -> Bool
lawCongId pf p = congAs pf (asTypeOf Refl p) == Refl

lawCongComp :: Proxy f -> Id a b -> Id b c -> Bool
lawCongComp pf p q =
  congAs pf (concatP p q)
    == concatP (congAs pf p) (congAs pf q)

-- 输运律断言: 单位律与复合律 (外延求值比较)
lawTransportId :: Eq (f a) => f a -> Bool
lawTransportId x = transport Refl x == x

lawTransportComp
  :: Eq (f c) => Id a b -> Id b c -> f a -> Bool
lawTransportComp p q x =
  transport (concatP p q) x == (transport q . transport p) x

main :: IO ()
main = do
  let r = Refl :: Id Int Int
  let pM = Proxy :: Proxy Maybe
  let pL = Proxy :: Proxy []
  print (lawCongId pM r, lawCongComp pM r r)
  print (lawCongId pL r, lawCongComp pL r r)
  print (lawTransportId (Just (42 :: Int)))
  print (lawTransportComp r r (Just 42))
  print (lawTransportComp r r [1, 2, 3])
```

**运行结果与类型论阐释**：`main` 的五组断言全部输出 `True`。更深层地，即使在舍弃 UIP 的完整 HoTT 中，对自由路径 $p$ 施路径归纳 $J$（令 $p \equiv \mathrm{refl}$），两定律亦判断归约为 $\mathrm{cong}(q) \equiv \mathrm{refl} \cdot \mathrm{cong}(q)$ 与 $\mathrm{transport}(q, x) \equiv \mathrm{transport}(q, \mathrm{id}(x))$，表明类型族对路径的同余与输运作用天然是 $\infty$-群胚间的函子。
