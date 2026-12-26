# 第 11 章 概形理论：仿射与射影概形、除子与双有理几何

> [!TIP] 把交换环看成空间
> 第 9–11 章把交换环当作代数对象研究：局部化、准素分解、维数、Dedekind 整环的理想分解。本章反过来给每个交换环 $R$ 配上一个几何对象 $\operatorname{Spec} R$，使环同态恰好对应（方向相反的）几何映射，再把这些局部模型粘合成一般的概形。同一套语言由此同时处理多项式方程组的解集、整数环的算术以及带幂零元的“无穷小”对象。在三大试水宇宙中对照：
>
> - *算术*：$\operatorname{Spec} {\mathbb{Z}}$ 的点是素数 $p$ 给出的闭点 $(p)$ 与泛点 $(0)$。整数 $n$ 是 $\operatorname{Spec} {\mathbb{Z}}$ 上的函数，它在 $(p)$ 处的值是 $n \bmod p \in {\mathbb{F}}_p$，在泛点处的值是 $n \in {\mathbb{Q}}$。态射 $\operatorname{Spec} {\mathbb{Z}}[i] \to \operatorname{Spec} {\mathbb{Z}}$ 的纤维记录素数在 ${\mathbb{Q}}(i)$ 中的分解方式；${\mathbb{Z}}[\sqrt{-5}]$ 的类群 ${\mathbb{Z}}/2$ 度量唯一分解的失效。
> - *几何*：$\operatorname{Spec} k[x_1, \dots, x_n] = {\mathbb{A}}^n_k$。$k$ 代数闭时其闭点就是 $k^n$ 的点（零点定理），此外每个正维数的不可约闭子簇贡献一个泛点。锥面 $xy = z^2$ 上的直线 $x = z = 0$ 在顶点处的定义理想不是主理想，锥面的类群同样是 ${\mathbb{Z}}/2$，与 ${\mathbb{Z}}[\sqrt{-5}]$ 中 $2\cdot 3 = (1+\sqrt{-5})(1-\sqrt{-5})$ 相对照。
> - *非交换线性*：$M_n(k)$ 不交换，$\operatorname{Spec}$ 不直接适用；但一般线性群是仿射概形 $\mathrm{GL}_n = \operatorname{Spec} {\mathbb{Z}}[x_{ij}][\det^{-1}]$，其 $R$-点恰为 $\mathrm{GL}_n(R)$，而 Grassmannian $\operatorname{Gr}(r, n)$ 是射影概形，其 $k$-点集是 $\mathrm{GL}_n(k)$ 的齐性空间。
>
>   第 11.1 节建立素谱、结构层与概形；第 11.2 节用分次环构造射影概形，引入扭转层与 Hilbert 多项式，给出 Bézout 定理与 Plücker 嵌入；第 11.3 节讨论纤维积、准凝聚层、除子类群与吹胀；第 11.4 节给出 Lean 4 与 SymPy 代码。本章中“环”均指交换含幺环。

## 11.1 素谱与概形

### 11.1.1 素谱与 Zariski 拓扑

> [!NOTE] 定义 11.1（素谱与 Zariski 拓扑）
> 设 $R$ 为环。$R$ 的全体素理想之集 $\operatorname{Spec} R$ 称为 $R$ 的**素谱**（prime spectrum）。对子集 $S \subseteq R$ 与 $f \in R$，令
>
> $$
> V(S) = \{{\mathfrak{p}} \in \operatorname{Spec} R : S \subseteq {\mathfrak{p}}\}, \qquad D(f) = \operatorname{Spec} R \setminus V(f).
> $$
>
>   以全体 $V(S)$ 为闭集族的拓扑称为 **Zariski 拓扑**（Zariski topology），$D(f)$ 称为**主开集**（distinguished open set）。点 ${\mathfrak{p}}$ 的剩余域为 $\kappa({\mathfrak{p}}) = R_{\mathfrak{p}}/{\mathfrak{p}} R_{\mathfrak{p}}$；$f$ 在 ${\mathfrak{p}}$ 处的值是 $f$ 在 $\kappa({\mathfrak{p}})$ 中的像，它为零当且仅当 $f \in {\mathfrak{p}}$。

> [!IMPORTANT] 命题 11.2（闭集的运算）
> 设 $I, J, I_\alpha$ 为 $R$ 的理想。则 $V(0) = \operatorname{Spec} R$，$V(R) = \varnothing$，$V(S) = V((S))$，$V(I) \cup V(J) = V(IJ) = V(I \cap J)$，$\bigcap_\alpha V(I_\alpha) = V(\sum_\alpha I_\alpha)$。此外 $\sqrt I = \bigcap_{{\mathfrak{p}} \in V(I)} {\mathfrak{p}}$，从而 $V(I) = V(\sqrt I)$，并且 $V(I) \subseteq V(J)$ 当且仅当 $J \subseteq \sqrt I$。

**证明.** 前几条直接验证。由 $IJ \subseteq I \cap J \subseteq I, J$ 得 $V(I) \cup V(J) \subseteq V(I \cap J) \subseteq V(IJ)$；反之若 ${\mathfrak{p}} \notin V(I) \cup V(J)$，取 $a \in I \setminus {\mathfrak{p}}$、$b \in J \setminus {\mathfrak{p}}$，则 $ab \in IJ \setminus {\mathfrak{p}}$。素理想都是根理想，故 $\sqrt I \subseteq \bigcap_{{\mathfrak{p}} \supseteq I} {\mathfrak{p}}$。若 $f \notin \sqrt I$，则 $f$ 在 $R/I$ 中不幂零，环 $(R/I)_f$ 非零，有素理想；它在 $R$ 中的原像 ${\mathfrak{p}}$ 包含 $I$ 而不含 $f$。最后，$V(I) \subseteq V(J)$ 当且仅当包含 $I$ 的素理想都包含 $J$，即 $J \subseteq \sqrt I$。 $\blacksquare$

> [!IMPORTANT] 命题 11.3（素谱的拓扑性质）
> 设 $X = \operatorname{Spec} R$。
>
> 1. 主开集构成拓扑基，$D(f) \cap D(g) = D(fg)$；$D(f) = \varnothing$ 当且仅当 $f$ 幂零。
> 2. $D(f) \subseteq D(g)$ 当且仅当 $f \in \sqrt{(g)}$，当且仅当 $g$ 在 $R_f$ 中可逆。
> 3. $\bigcup_i D(f_i) = X$ 当且仅当诸 $f_i$ 生成单位理想。特别地，$X$ 是**拟紧的**（quasi-compact）。
> 4. $\overline{\{{\mathfrak{p}}\}} = V({\mathfrak{p}})$；${\mathfrak{p}}$ 是闭点当且仅当 ${\mathfrak{p}}$ 是极大理想；${\mathfrak{q}} \in \overline{\{{\mathfrak{p}}\}}$ 当且仅当 ${\mathfrak{p}} \subseteq {\mathfrak{q}}$。
> 5. 令 $I(Z) = \bigcap_{{\mathfrak{p}} \in Z} {\mathfrak{p}}$。$Z \mapsto I(Z)$ 与 $I \mapsto V(I)$ 是闭子集与根理想之间互逆的反序双射，不可约闭子集恰对应素理想。每个不可约闭子集 $Z$ 有唯一的**泛点**（generic point）$\eta$，即 $\overline{\{\eta\}} = Z$。$X$ 不可约当且仅当诣零根 $\operatorname{nil}(R)$ 是素理想。
> 6. 环同态 $\varphi : R \to S$ 诱导连续映射 $\varphi^* : \operatorname{Spec} S \to \operatorname{Spec} R$，${\mathfrak{q}} \mapsto \varphi^{-1}({\mathfrak{q}})$，且 $(\varphi^*)^{-1}(D(f)) = D(\varphi(f))$。

**证明.** (1) $X \setminus V(S) = \bigcup_{f \in S} D(f)$；$fg \notin {\mathfrak{p}}$ 当且仅当 $f, g \notin {\mathfrak{p}}$；$D(f) = \varnothing$ 当且仅当 $f$ 属于一切素理想，即 $f \in \sqrt{0}$。(2) 第一个等价由命题 11.2 得到。若 $f^n = ag$，则 $g \cdot (a/f^n) = 1$ 于 $R_f$；反之若 $g \cdot (b/f^m) = 1$ 于 $R_f$，则有 $l$ 使 $f^l(gb - f^m) = 0$，于是 $f^{l+m} \in (g)$。(3) $\bigcup_i D(f_i) = X \setminus V((f_i)_i)$，而 $V(I) = \varnothing$ 当且仅当 $I = R$（真理想含于极大理想）。若 $1 = \sum a_i f_i$（有限和），则相应有限个 $D(f_i)$ 已覆盖 $X$；任意开覆盖可加细为主开集覆盖，故 $X$ 拟紧。(4) 含 ${\mathfrak{p}}$ 的闭集 $V(I)$ 满足 $I \subseteq {\mathfrak{p}}$，最小者为 $V({\mathfrak{p}})$。(5) 一般地 $V(I(Z)) = \overline Z$，而对根理想 $I$ 有 $I(V(I)) = \sqrt I = I$。若 $Z$ 不可约且 $fg \in I(Z)$，则 $Z = (Z \cap V(f)) \cup (Z \cap V(g))$，故 $Z \subseteq V(f)$ 或 $Z \subseteq V(g)$，即 $I(Z)$ 是素理想；反之若 $I(Z) = {\mathfrak{p}}$ 为素理想，则 $Z = V({\mathfrak{p}}) = \overline{\{{\mathfrak{p}}\}}$ 作为一点的闭包不可约。若 $\overline{\{\eta\}} = \overline{\{\eta'\}}$，则 $V(\eta) = V(\eta')$，两者作为根理想相等。对 $Z = X$ 用 $I(X) = \operatorname{nil}(R)$。(6) $\varphi^*({\mathfrak{q}}) \in D(f)$ 当且仅当 $\varphi(f) \notin {\mathfrak{q}}$。 $\blacksquare$

#### 例 11.4（几个素谱）

  (1) $\operatorname{Spec} {\mathbb{Z}}$ 的非空开集是去掉有限个闭点所得的集合，泛点 $(0)$ 属于每个非空开集。
  (2) $k$ 代数闭时，$\operatorname{Spec} k[x,y]$ 的点为：闭点 $(x - a, y - b)$（$(a, b) \in k^2$）；不可约多项式 $g$ 给出的点 $(g)$，其闭包是曲线 $V(g)$ 连同其上全部闭点；泛点 $(0)$。
  (3) $\operatorname{Spec} {\mathbb{R}}[x]$ 除 $(x - a)$（$a \in {\mathbb{R}}$）与 $(0)$ 外，还含 $(x^2 + bx + c)$（$b^2 < 4c$），其剩余域为 ${\mathbb{C}}$，可看作一对共轭复点。
  (4) $\operatorname{Spec} k[x]/(x^2)$ 只有一个点，$x$ 在该点的值为零但 $x \neq 0$。
  (5) 在 $A = k[x,y]/(xy, y^2)$ 中 $(xy, y^2) = (y) \cap (x, y)^2$，$\operatorname{Spec} A$ 的底空间是直线 $V(y)$，但 $A$ 有嵌入相伴素理想 $(x, y)$（第 9.1 节）：$y$ 在除原点外每点的茎中为零，在原点的茎中非零。几何上这是一条在原点带“嵌入点”的直线。

### 11.1.2 结构层与主开集上的截面

由命题 11.3(2)，若 $D(f) \subseteq D(g)$，则 $g$ 在 $R_f$ 中可逆，从而有唯一的 $R$-代数同态 $\rho_{g,f} : R_g \to R_f$；若 $D(f) = D(f')$，则 $R_f \to R_{f'}$ 是典范同构。因此 $D(f) \mapsto R_f$（限制映射为 $\rho_{g,f}$）在典范同构的意义下只依赖于开集 $D(f)$，是主开集基上的预层。

> [!IMPORTANT] 定理 11.5（结构层）
> 上述预层是主开集基上的层，从而唯一地延拓为 $\operatorname{Spec} R$ 上的环层 ${\mathcal{O}}_{\operatorname{Spec} R}$，称为**结构层**（structure sheaf），且
>
> $$
> {\mathcal{O}}_{\operatorname{Spec} R}(D(f)) = R_f, \quad \Gamma(\operatorname{Spec} R, {\mathcal{O}}_{\operatorname{Spec} R}) = R, \quad {\mathcal{O}}_{\operatorname{Spec} R, {\mathfrak{p}}} = R_{\mathfrak{p}} .
> $$

**证明.** 基上的层可唯一延拓为层（卷一第 11 章），故只需对覆盖 $D(f) = \bigcup_{i \in I} D(f_i)$ 验证恒等公理与粘合公理。$D(f)$ 与 $\operatorname{Spec} R_f$ 同胚，且 $D(f_i) \subseteq D(f)$ 时 $R_{f_i} = (R_f)_{f_i}$，故把 $R$ 换成 $R_f$ 后可设 $D(f) = \operatorname{Spec} R$。由命题 11.3(3)，存在有限子集 $\{1, \dots, n\} \subseteq I$ 使 $(f_1, \dots, f_n) = R$，进而对任意 $m$ 也有 $(f_1^m, \dots, f_n^m) = R$（两者的 $V$ 相同）。

  **恒等公理。**设 $s \in R$ 在每个 $R_{f_i}$ 中为零，则有 $m$ 使 $f_i^m s = 0$（$1 \le i \le n$）。写 $1 = \sum r_i f_i^m$，得 $s = \sum r_i f_i^m s = 0$。

  **粘合公理。**先设 $I = \{1, \dots, n\}$。将各局部截面写成 $a_i/f_i^{l_i} \in R_{f_i}$（取 $l_i\ge 1$），设它们在 $R_{f_if_j}$ 中两两相等。令 $g_i = f_i^{l_i}$（$D(g_i) = D(f_i)$），相容性说明有 $m$（对有限多对 $(i,j)$ 取最大者）使 $(g_ig_j)^m(g_j a_i - g_i a_j) = 0$。令 $b_i = a_i g_i^m$，$h_i = g_i^{m+1}$，则 $a_i/g_i = b_i/h_i$ 且 $h_j b_i = h_i b_j$。由 $D(h_i) = D(f_i)$ 覆盖 $X$，写 $1 = \sum_i r_i h_i$ 并令 $r = \sum_i r_i b_i$，则
  
$$
r h_j = \textstyle\sum_i r_i b_i h_j = \sum_i r_i h_i b_j = b_j ,
$$

  即 $r$ 在每个 $R_{h_j} = R_{f_j}$ 中的像为 $b_j/h_j$。对无穷的 $I$，按上法由 $\{1, \dots, n\}$ 构造 $r$；对任意 $z \in I$，由 $\{1, \dots, n, z\}$ 构造 $r'$，恒等公理给出 $r' = r$，故 $r$ 在 $R_{f_z}$ 中的像也正确。

  最后，茎为 $\operatorname{colim}_{f \notin {\mathfrak{p}}} R_f$；$R_{\mathfrak{p}}$ 的元素 $a/s$（$s \notin {\mathfrak{p}}$）来自 $R_s$，且 $R_f$ 中的元素在 $R_{\mathfrak{p}}$ 中为零当且仅当它在某个 $R_{fh}$（$h \notin {\mathfrak{p}}$）中为零，故茎为 $R_{\mathfrak{p}}$。 $\blacksquare$

例如在 $\operatorname{Spec} {\mathbb{Z}}$ 的开集 $D(6)$ 上，$5/6 \in {\mathbb{Z}}[1/6]$ 是一个函数：它在泛点的值是 $5/6 \in {\mathbb{Q}}$，在 $(p)$（$p \ne 2, 3$）处的值是 $5 \cdot 6^{-1} \in {\mathbb{F}}_p$，在 $(5)$ 处为零，在 $(11)$ 处等于 $10$。

### 11.1.3 局部环化空间、概形与粘合

> [!NOTE] 定义 11.6（局部环化空间与概形）
> **环化空间**（ringed space）是拓扑空间 $X$ 连同其上的环层 ${\mathcal{O}}_X$；若每个茎 ${\mathcal{O}}_{X,x}$ 是局部环（极大理想 ${\mathfrak{m}}_x$，剩余域 $\kappa(x)$），称为**局部环化空间**（locally ringed space）。局部环化空间之间的态射是连续映射 $\pi : X \to Y$ 连同层同态 $\pi^\sharp : {\mathcal{O}}_Y \to \pi_*{\mathcal{O}}_X$，使每个茎映射 $\pi^\sharp_x : {\mathcal{O}}_{Y, \pi(x)} \to {\mathcal{O}}_{X,x}$ 是局部同态，即 $(\pi^\sharp_x)^{-1}({\mathfrak{m}}_x) = {\mathfrak{m}}_{\pi(x)}$。同构于某个 $(\operatorname{Spec} R, {\mathcal{O}}_{\operatorname{Spec} R})$ 的局部环化空间称为**仿射概形**（affine scheme）；每点都有开邻域 $U$ 使 $(U, {\mathcal{O}}_X|_U)$ 为仿射概形的局部环化空间称为**概形**（scheme）。概形的态射即局部环化空间的态射，概形范畴记为 ${\mathbf{Sch}}$。

局部同态条件的含义是：若 $\pi(x) = y$，而函数 $g$ 在 $y$ 处取值为零，则其拉回在 $x$ 处取值为零；这时 $\pi^\sharp_x$ 诱导剩余域的嵌入 $\kappa(y) \hookrightarrow \kappa(x)$。仅仅是环化空间之间的态射不必满足此条件，例如 $\operatorname{Spec} {\mathbb{Q}} \to \operatorname{Spec} {\mathbb{Z}}_{(p)}$ 的唯一点可以被送到闭点，同时配以包含映射 ${\mathbb{Z}}_{(p)} \to {\mathbb{Q}}$，这不是局部同态。

#### 例 11.7（两种粘合）

  概形可以沿同构的开子概形粘合；只要两两粘合映射在三重交上满足上循环条件，就可粘合任意多个（层的粘合见卷一第 11 章）。设 $X = \operatorname{Spec} k[t]$，$Y = \operatorname{Spec} k[u]$，开子概形 $D(t) = \operatorname{Spec} k[t, t^{-1}]$ 与 $D(u) = \operatorname{Spec} k[u, u^{-1}]$。
  (1) 沿 $t \mapsto u^{-1}$ 粘合得到**射影直线**（projective line）${\mathbb{P}}^1_k$。整体函数是满足 $a(t) = b(t^{-1})$（在 $k[t, t^{-1}]$ 中）的多项式对，故 $\Gamma({\mathbb{P}}^1_k, {\mathcal{O}}) = k[t] \cap k[t^{-1}] = k$。
  (2) 沿 $t \mapsto u$ 粘合得到**双原点直线**（line with doubled origin），其整体函数环为 $k[t]$，而两个原点都映到 $\operatorname{Spec} k[t]$ 的同一点。这类似于 Hausdorff 性的失效，由第 11.3.2 小节的分离性条件排除。
  两者都不是仿射概形。由下面的定理 11.8，仿射概形 $X$ 到 $\operatorname{Spec}\Gamma(X,{\mathcal{O}}_X)$ 的典范态射是同构。这里 ${\mathbb{P}}^1_k$ 的典范态射把所有点都送到 $\operatorname{Spec} k$ 的唯一一点，而双原点直线的典范态射把两个原点都送到 $\operatorname{Spec} k[t]$ 的原点，均非单射。

> [!WARNING] 开子概形未必仿射，函数未必由值决定
> (1) 令 $U = {\mathbb{A}}^2_k \setminus \{0\} = D(x) \cup D(y)$，其中 $0$ 是原点，即极大理想 $(x, y)$。$U$ 上的函数是 $k[x, y, x^{-1}]$ 与 $k[x, y, y^{-1}]$ 中在 $k[x, y, (xy)^{-1}]$ 里相等的元素对；比较 Laurent 单项式得 $\Gamma(U, {\mathcal{O}}) = k[x, y]$。若 $U$ 仿射，包含映射 $U \to {\mathbb{A}}^2_k$ 在整体截面上是同构，由定理 11.8 它本身是同构，但它不是满射。所以 $U$ 是概形而非仿射概形。度量这一失效的是第 12 章的层上同调：$H^1(U, {\mathcal{O}}_U)$ 是以 $x^{-i}y^{-j}$（$i, j \ge 1$）为基的无穷维 $k$-空间，而仿射概形上准凝聚层的高阶上同调为零。
>   (2) 在 $\operatorname{Spec} k[x]/(x^2)$ 上，$x$ 处处取值为零却不为零。对约化环 $R$，元素由它在全部点处的值决定（处处取值为零的元素属于一切素理想，因而幂零）；若 $R$ 还是有限型 $k$-代数，只看闭点处的值已经足够（第 9 章零点定理：此时 Jacobson 根等于诣零根）。相应地，每点茎 ${\mathcal{O}}_{X,x}$ 均为约化环的概形称为**约化概形**（reduced scheme）。
>   (3) 两个仿射开集之交未必仿射：在双原点平面中，两个仿射平面之交是 ${\mathbb{A}}^2 \setminus \{0\}$。

### 11.1.4 仿射概形与环的反等价、点函子

> [!IMPORTANT] 定理 11.8（仿射概形与环的反等价）
> 对任意概形 $X$ 与环 $A$，$\pi \mapsto \pi^\sharp_{\operatorname{Spec} A}$ 给出自然双射
>
> $$
> \begin{aligned}
>       \operatorname{Hom}_{{\mathbf{Sch}}}(X, \operatorname{Spec} A) &\xrightarrow{\ \sim\ } \operatorname{Hom}_{{\mathbf{CRing}}}(A, \Gamma(X, {\mathcal{O}}_X)).
>     \end{aligned}
> $$
>
>   特别地，$\operatorname{Spec} : {\mathbf{CRing}}^{\mathrm{op}} \to {\mathbf{Sch}}$ 全忠实，其本质像为仿射概形；仿射概形范畴反等价于 ${\mathbf{CRing}}$，逆函子为 $X \mapsto \Gamma(X, {\mathcal{O}}_X)$。

**证明.** **第一步（$X = \operatorname{Spec} B$）。**给定 $\varphi : A \to B$，令 $\pi = \varphi^*$；由 $\pi^{-1}(D(a)) = D(\varphi(a))$，在主开集上取 $\varphi$ 的局部化 $A_a \to B_{\varphi(a)}$，它们与限制相容，给出层同态；茎映射 $A_{\varphi^{-1}({\mathfrak{q}})} \to B_{\mathfrak{q}}$ 把 $\varphi^{-1}({\mathfrak{q}})$ 送入 ${\mathfrak{q}} B_{\mathfrak{q}}$，是局部同态。反之，设 $(\pi, \pi^\sharp)$ 为局部环化空间的态射，$\varphi = \pi^\sharp_{\operatorname{Spec} A}$。对 ${\mathfrak{q}} \in \operatorname{Spec} B$，${\mathfrak{p}} = \pi({\mathfrak{q}})$，有交换图 $A \to A_{\mathfrak{p}} \to B_{\mathfrak{q}}$ 与 $A \to B \to B_{\mathfrak{q}}$。局部性给出：$a \in {\mathfrak{p}}$ 当且仅当 $a$ 在 $A_{\mathfrak{p}}$ 中的像属于 ${\mathfrak{p}} A_{\mathfrak{p}}$，当且仅当其在 $B_{\mathfrak{q}}$ 中的像属于 ${\mathfrak{q}} B_{\mathfrak{q}}$，当且仅当 $\varphi(a) \in {\mathfrak{q}}$。故 $\pi = \varphi^*$。再由交换性，$D(a)$ 上的截面映射 $A_a \to B_{\varphi(a)}$ 与 $\varphi$ 相容，而局部化的泛性质说明这样的映射唯一，故 $\pi^\sharp$ 由 $\varphi$ 决定。
  **第二步（一般 $X$）。**取仿射开覆盖 $X = \bigcup U_i$。给定 $\varphi : A \to \Gamma(X, {\mathcal{O}}_X)$，复合限制映射得 $A \to \Gamma(U_i, {\mathcal{O}})$，由第一步得态射 $\pi_i : U_i \to \operatorname{Spec} A$。对 $U_i \cap U_j$ 中的任一仿射开集 $W$，$\pi_i|_W$ 与 $\pi_j|_W$ 对应同一个 $A \to \Gamma(W, {\mathcal{O}})$，故相等；态射可沿开覆盖粘合，得唯一的 $\pi$。反过来 $\pi$ 由各 $\pi|_{U_i}$ 决定，而它们由 $\varphi$ 决定。 $\blacksquare$

仿射概形与环的反等价是第 4.3 节所述三大对偶之一：布尔代数与 Stone 空间（Stone 对偶）、交换含幺 $C^*$-代数与紧 Hausdorff 空间（Gelfand 对偶，卷三第 13 章）、交换环与仿射概形。素谱的拓扑已能辨认非闭点，但要看到幂零元还须连同结构层一起记录。

> [!NOTE] 定义 11.9（点函子）
> 概形 $X$ 的**点函子**（functor of points）是 $h_X = \operatorname{Hom}_{{\mathbf{Sch}}}(-, X) : {\mathbf{Sch}}^{\mathrm{op}} \to {\mathbf{Set}}$。对环 $R$，记 $X(R) = h_X(\operatorname{Spec} R)$，其元素称为 $X$ 的 **$R$-点**（$R$-valued point）。 对 $k$-概形 $X$ 和 $k$-代数 $R$，相对记号 $X(R)$ 指 $k$-态射 $\operatorname{Spec} R\to X$ 的集合。

由米田引理（卷一第 4 章），$X \mapsto h_X$ 全忠实。由于任意概形被仿射开集覆盖且态射可粘合，只看 $h_X$ 在仿射概形上的限制，即函子 $R \mapsto X(R)$ 于 ${\mathbf{CRing}}$ 上，已能决定 $X$。由定理 11.8，若 $X = \operatorname{Spec} {\mathbb{Z}}[x_1, \dots, x_n]/(f_1, \dots, f_r)$，则 $X(R)$ 恰为方程组 $f_1 = \cdots = f_r = 0$ 在 $R^n$ 中的解集。例如 ${\mathbb{A}}^n(R) = R^n$，${\mathbb{G}_m}(R) = R^\times$（${\mathbb{G}_m} = \operatorname{Spec} {\mathbb{Z}}[x, x^{-1}]$），$\mu_n(R) = \{r : r^n = 1\}$，$\mathrm{GL}_n(R)$ 是行列式可逆的矩阵之集。射影空间的点函子较微妙：对局部环 $R$，${\mathbb{P}}^n(R)$ 是至少一个分量可逆的 $(r_0, \dots, r_n) \in R^{n+1}$ 模 $R^\times$ 的数乘，对一般环则需要线丛（第 11.3.3 小节）来描述。

> **注 11.10（层性与下降）**：
  点函子 $F = h_X$ 是 Zariski 层：若 $f_1, \dots, f_n$ 生成 $R$ 的单位理想，则 $F(R) \to \prod_i F(R_{f_i}) \rightrightarrows \prod_{i,j} F(R_{f_if_j})$ 是等化子图。反之，一个函子 $F : {\mathbf{CRing}} \to {\mathbf{Set}}$ 是某个概形的点函子，当且仅当它是 Zariski 层且被可表的开子函子覆盖，这是“沿开覆盖粘合”的函子化表述。进一步，$h_X$ 对忠实平坦的环同态 $R \to R'$ 也满足等化子条件（忠实平坦下降，证明从略）。这种下降条件把卷一第 11 章的层粘合条件推广到新的覆盖，也是第 12 章平展拓扑的出发点。

## 11.2 射影概形与 Hilbert 多项式

### 11.2.1 分次环与 $\operatorname{Proj}$ 构造

> [!NOTE] 定义 11.11（分次环与 $\operatorname{Proj}$）
> **分次环**（graded ring）是环 $S = \bigoplus_{d \ge 0} S_d$，满足 $S_d S_e \subseteq S_{d+e}$；$S_d$ 的元素称为 $d$ 次齐次元，$S_+ = \bigoplus_{d > 0} S_d$ 称为**无关理想**（irrelevant ideal），由齐次元生成的理想称为齐次理想。令
>
> $$
> \operatorname{Proj} S = \{{\mathfrak{p}} \in \operatorname{Spec} S : {\mathfrak{p}} \text{ 齐次素理想}, \ S_+ \not\subseteq {\mathfrak{p}}\},
> $$
>
>   赋予子空间拓扑。对齐次理想 $I$ 与正次数齐次元 $f$，令 $V_+(I) = \{{\mathfrak{p}} \in \operatorname{Proj} S : I \subseteq {\mathfrak{p}}\}$，$D_+(f) = \operatorname{Proj} S \setminus V_+(f)$。若 $f \in S_d$（$d \ge 1$），记 $S_{(f)} = \{g/f^m : g \in S_{md}\}$ 为 $S_f$ 的零次部分。

> [!IMPORTANT] 引理 11.12
> 诸 $D_+(f)$ 构成 $\operatorname{Proj} S$ 的拓扑基，$D_+(f) \cap D_+(g) = D_+(fg)$。若 $f \in S_d$（$d \ge 1$），则 ${\mathfrak{p}} \mapsto {\mathfrak{p}} S_f \cap S_{(f)}$ 是同胚 $D_+(f) \to \operatorname{Spec} S_{(f)}$。若 $g \in S_e$，则 $S_{(fg)} = (S_{(f)})_{g^d/f^e}$。

**证明要点.** $D_+(f)$ 的点与 $S_f$ 的齐次素理想一一对应。对 $S_f$ 的齐次素理想 $\mathfrak P$ 取 $\mathfrak P \cap S_{(f)}$；反之对 $S_{(f)}$ 的素理想 ${\mathfrak{q}}$ 取 $\sqrt{{\mathfrak{q}} S_f}$，它是齐次理想，且 ${\mathfrak{q}} S_f \cap S_{(f)} = {\mathfrak{q}}$（${\mathfrak{q}} S_f$ 的零次部分是 ${\mathfrak{q}}$）。关键是 $\sqrt{{\mathfrak{q}} S_f}$ 为素理想，而对齐次理想只需对齐次元检验：若齐次元 $a, b$ 满足 $ab \in \sqrt{{\mathfrak{q}} S_f}$，则有 $N$ 使零次元 $\alpha = a^d/f^{\deg a}$ 与 $\beta = b^d/f^{\deg b}$ 满足 $(\alpha\beta)^N \in {\mathfrak{q}} S_f \cap S_{(f)} = {\mathfrak{q}}$，故 $\alpha$ 或 $\beta$ 属于 ${\mathfrak{q}}$，从而 $a$ 或 $b$ 属于 $\sqrt{{\mathfrak{q}} S_f}$。两种构造互逆，并把 $D_+(fh)$ 对应到 $D(h^d/f^{\deg h})$，故为同胚。最后一式由“$g^d/f^e$ 在 $S_{(f)}$ 中可逆当且仅当 $g$ 在 $S_f$ 中可逆”直接验证。 $\blacksquare$

由引理 11.12，把诸仿射概形 $\operatorname{Spec} S_{(f)}$ 沿 $\operatorname{Spec} S_{(fg)}$ 粘合，$\operatorname{Proj} S$ 成为概形，且 ${\mathcal{O}}_{\operatorname{Proj} S}(D_+(f)) = S_{(f)}$。对环 $A$ 令 ${\mathbb{P}}^n_A = \operatorname{Proj} A[x_0, \dots, x_n]$（$\deg x_i = 1$）。它被 $n + 1$ 个开集 $D_+(x_i) = \operatorname{Spec} A[x_0/x_i, \dots, x_n/x_i] \cong {\mathbb{A}}^n_A$ 覆盖；$n = 1$ 时正是例 11.7 的粘合。形如 $\operatorname{Proj} A[x_0, \dots, x_n]/I$（$I$ 齐次）的概形称为 $A$ 上的**射影概形**（projective scheme）；满射 $S \to S/I$ 诱导闭嵌入 $\operatorname{Proj}(S/I) \to {\mathbb{P}}^n_A$，像为 $V_+(I)$。

### 11.2.2 扭转层与 Hilbert 多项式

> [!NOTE] 定义 11.13（扭转层）
> 设 $M = \bigoplus_{d \in {\mathbb{Z}}} M_d$ 为分次 $S$-模，令 $M(n)_d = M_{n+d}$。$\operatorname{Proj} S$ 上的层 $\widetilde M$ 由 $\widetilde M(D_+(f)) = M_{(f)}$（$M_f$ 的零次部分）确定。${\mathcal{O}}(n) \coloneqq \widetilde{S(n)}$ 称为**扭转层**（twisting sheaf）。

在 ${\mathbb{P}}^n_A$ 上，$S(m)_{(x_i)} = x_i^m S_{(x_i)}$ 是秩 $1$ 的自由 $S_{(x_i)}$-模，故 ${\mathcal{O}}(m)$ 局部同构于 ${\mathcal{O}}$，从 $D_+(x_i)$ 到 $D_+(x_j)$ 的转移函数是 $(x_i/x_j)^m$；由此 ${\mathcal{O}}(m) \otimes {\mathcal{O}}(m') \cong {\mathcal{O}}(m + m')$。

> [!IMPORTANT] 定理 11.14（${\mathbb{P}}^n$ 上扭转层的整体截面）
> 设 $n \ge 1$，$S = A[x_0, \dots, x_n]$。则对一切 $m \in {\mathbb{Z}}$ 有 $\Gamma({\mathbb{P}}^n_A, {\mathcal{O}}(m)) = S_m$：$m \ge 0$ 时它是以 $m$ 次单项式为基、秩为 $\binom{n+m}{n}$ 的自由 $A$-模，$m < 0$ 时为零。特别地 $\Gamma({\mathbb{P}}^n_A, {\mathcal{O}}) = A$。

**证明.** 令 $T = S_{x_0 x_1 \cdots x_n} = A[x_0^{\pm 1}, \dots, x_n^{\pm 1}]$，它以 Laurent 单项式 $x^a = x_0^{a_0} \cdots x_n^{a_n}$（$a \in {\mathbb{Z}}^{n+1}$）为 $A$-基。每个 $x_i$ 在 $S$ 中都不是零因子，故 $S(m)_{(x_i)}$ 与 $S(m)_{(x_ix_j)}$ 都嵌入 $T$ 的 $m$ 次部分 $T_m$。整体截面是在 $D_+(x_ix_j)$ 上两两相容的截面族 $(s_i)$，而在 $T_m$ 中相容即相等，故 $\Gamma({\mathbb{P}}^n_A, {\mathcal{O}}(m)) = \bigcap_i (S_{x_i})_m$。$(S_{x_i})_m$ 由满足 $\sum_j a_j = m$ 且 $a_j \ge 0$（$j \ne i$）的 $x^a$ 张成；这些子模都由 $T$ 的基向量张成，交集由公共的基向量张成。因 $n \ge 1$，公共的基向量恰为指数全非负的 $m$ 次单项式，即得 $S_m$；$m < 0$ 时没有这样的单项式。 $\blacksquare$

于是当 $A = k$ 为域时，对 $m \ne 0$ 有 $\dim_k \Gamma({\mathbb{P}}^n_k, {\mathcal{O}}(m)) \ne 1 = \dim_k \Gamma({\mathbb{P}}^n_k, {\mathcal{O}})$（$m > 0$ 时它等于 $\binom{n+m}{n} > 1$，$m < 0$ 时为 $0$），故 ${\mathcal{O}}(m) \not\cong {\mathcal{O}}$。结合 ${\mathcal{O}}(m) \otimes {\mathcal{O}}(m') \cong {\mathcal{O}}(m + m')$，$m \mapsto {\mathcal{O}}(m)$ 是群单同态 ${\mathbb{Z}} \to \operatorname{Pic} {\mathbb{P}}^n_k$（第 11.3.4 小节将证明它是同构）。

> [!IMPORTANT] 定理 11.15（Hilbert）
> 设 $k$ 为域，$S = k[x_0, \dots, x_n]$，$M$ 为有限生成分次 $S$-模。则存在唯一的 $P_M \in {\mathbb{Q}}[t]$，$\deg P_M \le n$，使 $m \gg 0$ 时 $\dim_k M_m = P_M(m)$。$h_M(m) = \dim_k M_m$ 称为 $M$ 的 Hilbert 函数，$P_M$ 称为 **Hilbert 多项式**（Hilbert polynomial）。

**证明.** 这是第 9 章定理 9.51 取 $S_0 = k$、$r = n + 1$ 个一次生成元 $x_0, \dots, x_n$ 时的特例：域 $k$ 是 Artin 环，长度 $\ell_k(M_m)$ 即维数 $\dim_k M_m$，故存在次数不超过 $(n + 1) - 1 = n$ 的多项式 $P_M \in {\mathbb{Q}}[t]$ 使 $m \gg 0$ 时 $\dim_k M_m = P_M(m)$。唯一性是因为两个多项式在无穷多点处相等即相等。 $\blacksquare$

> [!IMPORTANT] 定理 11.16（次数与维数）
> 设 $I \subseteq S$ 为齐次理想，$X = \operatorname{Proj}(S/I) \subseteq {\mathbb{P}}^n_k$ 非空，$r = \dim X$。则 $\deg P_{S/I} = r$，首项为 $\frac{e}{r!} m^r$，其中 $e$ 是正整数，称为 $X$ 的**次数**（degree）$\deg X$。

**证明要点.** 可设 $k$ 无限（扩张基域不改变 Hilbert 函数与维数）。分次形式的 Noether 正规化（第 9.2 节；$k$ 无限时可取生成元 $x_i$ 的线性组合）给出线性型 $y_0, \dots, y_r$，使 $k[y_0, \dots, y_r] \hookrightarrow S/I$ 且 $S/I$ 是其上由有限个齐次元 $u_j$（次数 $d_j$）生成的模；这里用到 $\dim X = \dim(S/I) - 1$（第 9 章维数理论）。于是 $\binom{m+r}{r} \le h_{S/I}(m) \le \sum_j \binom{m - d_j + r}{r}$，故 $\deg P_{S/I} = r$ 且首项系数不小于 $1/r!$。取整数值的多项式可写成 $\sum_i c_i \binom{t}{i}$（$c_i \in {\mathbb{Z}}$），故首项系数乘以 $r!$ 为整数。 $\blacksquare$

#### 例 11.17（Hilbert 多项式的计算）

  (1) $P_S(m) = \binom{m+n}{n}$，故 ${\mathbb{P}}^n$ 的维数为 $n$，次数为 $1$。
  (2) 若 $F \in S_d$ 非零，由正合列 $0 \to S(-d) \xrightarrow{\cdot F} S \to S/(F) \to 0$ 得
  
$$
P_{S/(F)}(m) = \tbinom{m+n}{n} - \tbinom{m+n-d}{n} = \tfrac{d}{(n-1)!} m^{n-1} + \cdots ,
$$

  故 $d$ 次超曲面的维数为 $n - 1$，次数为 $d$。
  (3) 若 $X$ 由 $N$ 个 $k$-有理点组成（约化结构，取 $I$ 为这些点的齐次消失理想），则当 $m \ge N - 1$ 时，为每个点固定一组齐次坐标后，$m$ 次型的赋值映射 $S_m \to k^N$ 是满射（可用线性型之积构造在一点非零、在其余点为零的型），其核为 $I_m$，故 $P_{S/I} = N$。

### 11.2.3 平面曲线的 Bézout 定理

设 $k$ 代数闭，$S = k[x, y, z]$。$d$ 次平面曲线指 $C = V_+(F) \subseteq {\mathbb{P}}^2_k$，其中 $F \in S_d$ 非零。

> [!NOTE] 定义 11.18（相交重数）
> 设 $C = V_+(F)$、$D = V_+(G)$，$P \in C \cap D$。取包含 $P$ 的标准仿射开集，例如 $P \in D_+(z) \cong {\mathbb{A}}^2_k$，记 $f = F(x, y, 1)$，$g = G(x, y, 1)$，${\mathfrak{m}}_P$ 为 $P$ 对应的极大理想。定义 $P$ 处的**相交重数**（intersection multiplicity）
>
> $$
> I_P(C, D) = \dim_k {\mathcal{O}}_{{\mathbb{A}}^2, P}/(f, g), \qquad {\mathcal{O}}_{{\mathbb{A}}^2, P} = k[x,y]_{{\mathfrak{m}}_P} .
> $$
>
>   当 $C, D$ 在 $P$ 处无公共分支时它有限，与所选仿射开集无关；$I_P(C, D) = 1$ 当且仅当 $P$ 在两条曲线上都光滑且切线不同。

> [!IMPORTANT] 定理 11.19（Bézout）
> 设 $k$ 代数闭，$C = V_+(F)$、$D = V_+(G) \subseteq {\mathbb{P}}^2_k$ 的次数分别为 $d, e$，且 $F, G$ 无公共因子。则 $C \cap D$ 是有限集，且
>
> $$
> \sum_{P \in C \cap D} I_P(C, D) = de .
> $$

**证明要点.** **第一步（Hilbert 函数）。**令 $T = S/(F, G)$。$S$ 是唯一分解整环且 $F, G$ 互素，故 $AF + BG = 0$ 蕴含 $G \mid A$，从而 $(A, B) = H \cdot (G, -F)$。于是有分次正合列
  
$$
0 \to S(-d-e) \to S(-d) \oplus S(-e) \to S \to T \to 0,
$$

  映射为 $H \mapsto (HG, -HF)$ 与 $(A, B) \mapsto AF + BG$。令 $\phi(t) = \binom{t+2}{2}$，它对一切 $t \ge -2$ 等于 $\dim S_t$。当 $m \ge d + e - 2$ 时
  
$$
\dim T_m = \phi(m) - \phi(m-d) - \phi(m-e) + \phi(m-d-e) = de .
$$

  所以 $P_T = de$ 为常数，由定理 11.16，$C \cap D = V_+(F, G)$ 是有限集。

  **第二步（去掉无穷远直线）。**取直线与有限集 $C \cap D$ 不交，换坐标使之为 $V_+(z)$。$F, G$ 是 $S$ 的正则序列，$(F, G)$ 的高度为 $2$；由第 10.3 节的无混合性定理，$T$ 的相伴素理想都是 $(F, G)$ 的高度为 $2$ 的极小素理想，即 $C \cap D$ 中各点的齐次理想；$z$ 不属于其中任何一个，故 $z$ 是 $T$ 的非零因子。于是 $z\cdot : T_m \to T_{m+1}$ 单，$m \ge d + e - 2$ 时两边维数同为 $de$，故为同构，从而对 $m \gg 0$ 有
  
$$
T_m \xrightarrow{\ \sim\ } (T_z)_0 = k[x, y]/(f, g), \quad t \mapsto t/z^m .
$$

  **第三步（中国剩余定理）。**$k[x,y]/(f, g)$ 是有限维 $k$-代数，即 Artin 环，其极大理想恰为 $C \cap D$ 的点（都在 $D_+(z)$ 中），故它同构于各局部化之积 $\prod_P {\mathcal{O}}_{{\mathbb{A}}^2,P}/(f, g)$（第 9 章）。比较维数即得结论。 $\blacksquare$

#### 例 11.20（结点三次曲线与二次曲线）

  取 $k = {\mathbb{C}}$，$C : y^2 z = x^3 + x^2 z$（结点在 $(0{:}0{:}1)$），$D : yz = x^2$，$de = 6$。在 $z = 1$ 的仿射卡中，由 $y = x^2$ 得 $x^2(x^2 - x - 1) = 0$，交点为原点与 $P_\pm = \bigl(\tfrac{1 \pm \sqrt5}{2}, \tfrac{3 \pm \sqrt5}{2}\bigr)$。在原点，模去 $y - x^2$ 后
  
$$
{\mathcal{O}}_{{\mathbb{A}}^2, 0}/(f, g) \cong k[x]_{(x)}/\bigl(x^2(x^2 - x - 1)\bigr) \cong k[x]/(x^2),
$$

  故 $I_0 = 2$；同理 $I_{P_\pm} = 1$。在无穷远 $z = 0$ 上，$x^3 = x^2 = 0$，唯一交点为 $(0{:}1{:}0)$；在卡 $y = 1$ 中两方程为 $z - x^3 - x^2 z$ 与 $z - x^2$，模去后者得 $k[x]_{(x)}/(x^2(1 - x - x^2))$，故重数为 $2$。总和 $2 + 1 + 1 + 2 = 6$。第 11.4 节将用结式独立地验证这一计数。

### 11.2.4 Grassmannian 与 Plücker 嵌入

> [!NOTE] 定义 11.21（Grassmannian 与 Plücker 坐标）
> 设 $0 < r < n$。$k^n$ 的全体 $r$ 维子空间之集记为 $\operatorname{Gr}(r, n)(k)$，下文将借闭浸入赋予其 $k$-概形结构 $\operatorname{Gr}(r, n)$（文献常记作 $\operatorname{Gr}(k, n)$，此处 $k$ 已用于表示域）。对秩为 $r$ 的 $r \times n$ 矩阵 $M$，其行空间 $W$ 的 **Plücker 坐标**是全部 $r$ 阶子式 $p_J(M)$（$J \subseteq \{1, \dots, n\}$，$|J| = r$），即 $w_1 \wedge \cdots \wedge w_r$ 在 $\bigwedge^r k^n$ 的基 $e_J$ 下的坐标（第 1.3 节），$w_i$ 为 $M$ 的行。换基 $M \mapsto gM$（$g \in \mathrm{GL}_r(k)$）使全部子式乘以 $\det g$，故得良定义的 **Plücker 映射** $\operatorname{Gr}(r, n)(k) \to {\mathbb{P}}^N_k(k)$，$N = \binom{n}{r} - 1$。其在实域上的光滑流形构造（记作 $\operatorname{Gr}_k({\mathbb{R}}^N)$）见卷五第 14 章，在流形优化中的应用见卷十第 13 章（后者记作 $\operatorname{Gr}(n, p)$，两个参数次序与本卷相反）。

> [!IMPORTANT] 命题 11.22
> (1) 若 $\omega = w_1 \wedge \cdots \wedge w_r \ne 0$，则 $W = \{v \in k^n : v \wedge \omega = 0\}$；因而 $k$-点上的 Plücker 映射是单射。
>   (2) 对每个 $r$ 元指标集 $J \subseteq \{1, \dots, n\}$，令 $R_J = k[x_{ij} : 1 \le i \le r,\ j \notin J]$，构造第 $J$ 列为单位矩阵 $I_r$、其余列元素为不定元 $x_{ij}$ 的 $r \times n$ 矩阵 $M_J(x)$。记 $D_+(p_J) = \operatorname{Spec} S_J$，其中 $S_J = k[p_K/p_J : K \ne J]$；将 $p_K/p_J$ 映至 $M_J(x)$ 的第 $K$ 列子式 $\det(M_J(x)_K)$ 给出满 $k$-代数同态 $\varphi_J^\sharp \colon S_J \twoheadrightarrow R_J$，从而诱导闭浸入 $\varphi_J \colon {\mathbb{A}}^{r(n-r)}_k = \operatorname{Spec} R_J \hookrightarrow D_+(p_J)$。诸闭子概形 $Z_J \coloneqq \varphi_J({\mathbb{A}}^{r(n-r)}_k) \subseteq D_+(p_J)$ 在一切交集 $D_+(p_J p_{J'})$ 上一致，粘合为 ${\mathbb{P}}^N_k$ 的闭子概形 $\operatorname{Gr}(r, n)$；它与每个 $D_+(p_J)$ 之交同构于 ${\mathbb{A}}^{r(n-r)}_k$，且其 $k$-点集恰为 Plücker 映射的像。

**证明.** (1) $v \in W$ 时显然 $v \wedge \omega = 0$。若 $v \notin W$，把 $w_1, \dots, w_r, v$ 扩充为 $k^n$ 的基，则 $v \wedge w_1 \wedge \cdots \wedge w_r$ 是 $\bigwedge^{r+1} k^n$ 的基向量，不为零。
  (2) 对每个 $1 \le i \le r$ 与 $j \notin J$，将 $J$ 的第 $i$ 个指标换为 $j$ 并重排为递增指标集 $J_{i \to j}$，则子矩阵 $M_J(x)_{J_{i \to j}}$ 经列置换即为单位矩阵的某列替换为第 $j$ 列，故 $\varphi_J^\sharp(p_{J_{i \to j}}/p_J) = \det(M_J(x)_{J_{i \to j}}) = \pm x_{ij}$。因此 $R_J$ 的全部生成元均落入 $\varphi_J^\sharp$ 的像中，$\varphi_J^\sharp$ 为满同态，由定理 11.8 诱导闭浸入 $\varphi_J \colon {\mathbb{A}}^{r(n-r)}_k \hookrightarrow D_+(p_J)$。

  考察两指标集 $J, J'$ 的交集 $D_+(p_J p_{J'})$。在 $R_J$ 中令 $d = \det(M_J(x)_{J'})$，于局部化 $(R_J)_d$ 上子矩阵 $A = M_J(x)_{J'}$ 可逆，左乘 $A^{-1}$ 所得矩阵 $A^{-1}M_J(x)$ 的第 $J'$ 列为单位矩阵。将 $R_{J'}$ 的不定元映至 $A^{-1}M_J(x)$ 在 $J'$ 以外各列的元素，并对 $d' = \det(M_{J'}(x')_J)$ 局部化，得到环同构 $\psi \colon (R_{J'})_{d'} \xrightarrow{\sim} (R_J)_d$，其逆同构由对称构造给出。对任意 $r$ 元指标集 $K$，
  
$$
\begin{aligned}
      \psi\bigl(\det(M_{J'}(x')_K)\bigr) &= \det\bigl((A^{-1}M_J(x))_K\bigr) \\
      &= d^{-1}\det(M_J(x)_K),
    \end{aligned}
$$

  恰好等于 $\varphi_J^\sharp$ 局部化后 $p_K/p_{J'} = (p_K/p_J)/(p_{J'}/p_J)$ 的像。于是 $\varphi_J^\sharp$ 与 $\varphi_{J'}^\sharp$ 在 ${\mathcal{O}}_{{\mathbb{P}}^N_k}(D_+(p_J p_{J'}))$ 上的局部化具有相同的核，即 $Z_J \cap D_+(p_{J'}) = Z_{J'} \cap D_+(p_J)$；诸理想层粘合出 ${\mathbb{P}}^N_k$ 的闭子概形 $\operatorname{Gr}(r, n)$。对 $k$-点，若 $p_J(M) \ne 0$，则用 $M$ 的第 $J$ 列可逆子矩阵之逆左乘 $M$ 唯一地化为第 $J$ 列为 $I_r$ 的生成矩阵 $M'$，其 Plücker 坐标恰为 $\varphi_J(M')$，故 $\operatorname{Gr}(r, n)(k)$ 与 Plücker 像重合。 $\blacksquare$

由此 $\operatorname{Gr}(r, n)$ 是被 $\binom nr$ 个仿射空间 ${\mathbb{A}}^{r(n-r)}_k$ 覆盖的 $r(n - r)$ 维光滑射影概形，从而也是射影簇；进一步可以证明，它在 ${\mathbb{P}}^N_k$ 中的齐次定义理想正是由一族二次 Plücker 关系生成的（一般情形证明从略）。最小的非平凡情形可以完整计算：

> [!IMPORTANT] 定理 11.23（$\operatorname{Gr}(2,4)$ 是二次超曲面）
> 在 ${\mathbb{P}}^5_k$（坐标 $p_{12}, p_{13}, p_{14}, p_{23}, p_{24}, p_{34}$）中令
>
> $$
> Q = V_+(q), \qquad q = p_{12}p_{34} - p_{13}p_{24} + p_{14}p_{23} .
> $$
>
>   则作为 ${\mathbb{P}}^5_k$ 的闭子概形有 $\operatorname{Gr}(2, 4) = Q$，特别地 $\operatorname{Gr}(2, 4)(k) = Q(k)$，且每个 $Q \cap D_+(p_{ij}) \cong {\mathbb{A}}^4_k$ 恰为 $\operatorname{Gr}(2, 4)$ 的相应坐标卡。特别地 $Q$ 是光滑二次超曲面；此结论对任意特征成立。

**证明.** 先看 $D_+(p_{12})$。其中的子空间唯一地是矩阵
  
$$
M = \begin{pmatrix} 1 & 0 & a & b \\ 0 & 1 & c & d \end{pmatrix}
$$

  的行空间，其 Plücker 坐标为 $(p_{12}, p_{13}, p_{14}, p_{23}, p_{24}, p_{34}) = (1, c, d, -a, -b, ad - bc)$，代入得 $q = (ad - bc) + bc - ad = 0$。另一方面，在 $D_+(p_{12})$ 上取 $p_{12} = 1$，$q = 0$ 等价于 $p_{34} = p_{13}p_{24} - p_{14}p_{23}$，故 $Q \cap D_+(p_{12}) = \operatorname{Spec} k[p_{13}, p_{14}, p_{23}, p_{24}] \cong {\mathbb{A}}^4_k$，而 $(a, b, c, d) = (-p_{23}, -p_{24}, p_{13}, p_{14})$ 给出与上述坐标卡互逆的映射。对其他 $p_{ij}$，$q$ 中 $p_{ij}$ 恰与互补指标的 $p_{kl}$ 成对出现一次（系数 $\pm 1$），同样可解出 $p_{kl}$；置换列给出 Plücker 坐标的带符号置换，$q$ 至多相差一个符号。${\mathbb{P}}^5$ 的每点有某个坐标非零，故两者处处一致。 $\blacksquare$

当 $\operatorname{char} k \ne 2$ 时，$\omega \in \bigwedge^2 k^4$ 可分解当且仅当 $\omega \wedge \omega = 2q(\omega)\, e_1 \wedge e_2 \wedge e_3 \wedge e_4 = 0$。$\operatorname{Gr}(2, 4)$ 参数化 ${\mathbb{P}}^3$ 中的直线，$Q$ 称为 Klein 二次曲面；与一条固定直线相交的直线构成 $Q$ 的一个超平面截口。

## 11.3 纤维积、准凝聚层、除子与吹胀

### 11.3.1 纤维积与基变换

> [!IMPORTANT] 定理 11.24（纤维积）
> 对概形态射 $X \to Z$ 与 $Y \to Z$，纤维积 $X \times_Z Y$ 在 ${\mathbf{Sch}}$ 中存在；在仿射情形
>
> $$
> \operatorname{Spec} A \times_{\operatorname{Spec} C} \operatorname{Spec} B \cong \operatorname{Spec}(A \otimes_C B).
> $$

**证明要点.** 仿射情形：张量积是 $C$-代数范畴中的余积（卷一第 5 章），于是对任意概形 $T$，记 $\Gamma = \Gamma(T, {\mathcal{O}}_T)$，由定理 11.8 有
  
$$
\begin{aligned}
      \operatorname{Hom}(T, \operatorname{Spec}(A \otimes_C B)) &= \operatorname{Hom}(A \otimes_C B, \Gamma) \\
      &= \operatorname{Hom}(A, \Gamma) \times_{\operatorname{Hom}(C, \Gamma)} \operatorname{Hom}(B, \Gamma),
    \end{aligned}
$$

  右边即 $\operatorname{Hom}(T, \operatorname{Spec} A) \times_{\operatorname{Hom}(T, \operatorname{Spec} C)} \operatorname{Hom}(T, \operatorname{Spec} B)$，由米田引理得结论。一般情形：若 $X \times_Z Y$ 存在而 $U \subseteq X$ 是开集，则 $U \times_Z Y$ 就是 $U$ 在其中的原像；据此对 $Z$、$X$、$Y$ 取仿射开覆盖，在仿射块上用上式，再沿开覆盖粘合并验证上循环条件。 $\blacksquare$

对态射 $\pi : X \to Y$ 与点 $y \in Y$，$\operatorname{Spec} \kappa(y) \to Y$ 的基变换 $X_y = X \times_Y \operatorname{Spec} \kappa(y)$ 称为 $\pi$ 在 $y$ 上的**概形论纤维**（scheme-theoretic fibre）；其底空间同胚于 $\pi^{-1}(y)$，但它还记录了重数与剩余域扩张。

![矢量示意图](./figures/tikz-4203df812a.svg)

#### 例 11.25（$\operatorname{Spec} {\mathbb{Z}}[i] \to \operatorname{Spec} {\mathbb{Z}}$ 的纤维）

  ${\mathbb{Z}}[i] \cong {\mathbb{Z}}[x]/(x^2 + 1)$，在 $(p)$ 上的纤维是 $\operatorname{Spec} {\mathbb{F}}_p[x]/(x^2 + 1)$。$p = 2$ 时 $x^2 + 1 = (x + 1)^2$，纤维是一个非约化点（分歧）；$p \equiv 1 \pmod 4$ 时 $-1$ 是平方，纤维是两个 ${\mathbb{F}}_p$-点（分裂）；$p \equiv 3 \pmod 4$ 时纤维是 $\operatorname{Spec} {\mathbb{F}}_{p^2}$，一个剩余域次数为 $2$ 的点（惯性）；泛纤维是 $\operatorname{Spec} {\mathbb{Q}}(i)$。这正是卷六第 1 章素理想在二次域中分解规律的几何表述。另一方面，$\operatorname{Spec} {\mathbb{C}} \times_{\operatorname{Spec} {\mathbb{R}}} \operatorname{Spec} {\mathbb{C}} = \operatorname{Spec}({\mathbb{C}} \otimes_{\mathbb{R}} {\mathbb{C}}) \cong \operatorname{Spec}({\mathbb{C}} \times {\mathbb{C}})$ 有两个点：纤维积的底空间不是底空间的积。类似地 ${\mathbb{A}}^1_k \times_k {\mathbb{A}}^1_k = {\mathbb{A}}^2_k$ 含有对角线的泛点等不是“点对”的点。

### 11.3.2 分离态射、真态射与赋值判据

在拓扑学中，空间 $X$ 是 Hausdorff 的当且仅当对角线在 $X \times X$ 中闭，紧性则等价于向单点空间的投影是泛闭映射（即对任意拓扑空间 $T$，$X \times T \to T$ 皆闭）。Zariski 拓扑几乎从不 Hausdorff，但借助纤维积，上述两条刻画完整平移到概形范畴中。

> [!NOTE] 定义 11.26（分离态射与真态射）
> 设 $f \colon X \to Y$ 为概形态射，由 $(\mathrm{id}_X, \mathrm{id}_X)$ 诱导的态射 $\Delta_{X/Y} \colon X \to X \times_Y X$ 称为**对角态射**（diagonal morphism）。
>
> 1. 若 $\Delta_{X/Y}$ 是闭浸入，称 $f$ 为**分离态射**（separated morphism）；特别地，若 $X \to \operatorname{Spec} {\mathbb{Z}}$ 分离，称 $X$ 为**分离概形**（separated scheme）。
> 2. 若 $f$ 有限型、分离且**泛闭**（universally closed，即对任意基变换 $Y' \to Y$，态射 $X \times_Y Y' \to Y'$ 为闭映射），称 $f$ 为**真态射**（proper morphism）。

由于 $\Delta_{X/Y}$ 总是浸入（局部为闭浸入），$f$ 分离等价于 $\Delta_{X/Y}(X)$ 在 $X \times_Y X$ 中闭。仿射概形之间的态射 $\operatorname{Spec} B \to \operatorname{Spec} A$ 必然分离，因为 $\Delta$ 对应乘法满同态 $B \otimes_A B \twoheadrightarrow B$，$b_1 \otimes b_2 \mapsto b_1 b_2$。更重要地，若 $X$ 是分离概形，则任意两个仿射开集 $U, V \subseteq X$ 之交 $U \cap V \cong \Delta_X^{-1}(U \times V)$ 是仿射概形 $U \times V$ 的闭子概形，因而仍是仿射开集——这正是第 12.1 节用仿射开覆盖计算 Čech 上同调时要求分离性的根源。分离性与真性在基变换、复合以及闭浸入下保持；射影态射（特别地，${\mathbb{P}}^n_A \to \operatorname{Spec} A$ 及其闭子概形）都是真态射。

检验分离性与真性的核心几何工具是用赋值环的谱（一元形式曲线芽的代数类比）探测极限的唯一性与存在性。

> [!IMPORTANT] 定理 11.27（分离性与真性的赋值判据）
> 设 $f \colon X \to Y$ 为 Noether 概形之间的有限型态射。对任意离散赋值环 $R$ 及其分式域 $K = \operatorname{Frac} R$，考察任意交换图
>
> ![矢量示意图](./figures/tikz-aed6be2e39.svg)
>
>
> 1. **分离性的赋值判据**（valuative criterion of separatedness）：$f$ 分离当且仅当对一切这样的交换图，虚线提升 $\tilde h \colon \operatorname{Spec} R \to X$ 至多存在一个。
> 2. **真性的赋值判据**（valuative criterion of properness）：$f$ 真当且仅当对一切这样的交换图，虚线提升 $\tilde h \colon \operatorname{Spec} R \to X$ 存在且唯一。
>
>   若测试所有赋值环，(1) 对拟分离态射成立，(2) 对拟分离的有限型态射成立，无须 Noether 假设。

**证明要点.** (1) 若 $f$ 分离且 $\tilde h_1, \tilde h_2 \colon \operatorname{Spec} R \to X$ 均使图交换，则 $(\tilde h_1, \tilde h_2) \colon \operatorname{Spec} R \to X \times_Y X$ 将泛点 $\eta \in \operatorname{Spec} K$ 映入闭子概形 $\Delta_{X/Y}(X)$；因 $\operatorname{Spec} R$ 整且 $\overline{\{\eta\}} = \operatorname{Spec} R$，整个态射穿过 $\Delta_{X/Y}$，故 $\tilde h_1 = \tilde h_2$。反之，对角像在 Noether 概形 $X\times_Y X$ 中局部闭。若它不闭，则存在对角像上的点及落在对角像外的特殊化，记前一点的约化闭包为 $Z$，特殊化为 $z$。取支配 ${\mathcal{O}}_{Z,z}$ 的离散赋值环 $R$。由此得到的 $\operatorname{Spec} R\to X\times_Y X$ 与两投影复合，在泛点上一致，在闭点的剩余域上给出不同的态射，违背唯一性。(2) 若 $f$ 真，基变换到 $\operatorname{Spec} R$ 后可设 $Y = \operatorname{Spec} R$，$g$ 的像点 $x \in X$ 满足闭包 $Z = \overline{\{x\}}$ 在 $f$ 下闭，而 $f(Z)$ 含 $\operatorname{Spec} R$ 的泛点，故 $f(Z) = \operatorname{Spec} R$；取 $Z$ 中映到闭点的点 $z$，以 $Z$ 的约化结构有局部环支配 $R \subseteq {\mathcal{O}}_{Z,z} \subseteq K$，而 $R$ 是极大支配子环（赋值环性质），故 ${\mathcal{O}}_{Z,z} = R$，给出提升 $\tilde h$。反向由特殊化判据导出泛闭性，细节从略。 $\blacksquare$

#### 例 11.28（赋值判据的直接验证）

  (1) **${\mathbb{P}}^n_A \to \operatorname{Spec} A$ 为真态射**：给定 $g \colon \operatorname{Spec} K \to {\mathbb{P}}^n_A$（$R$ 为一致化元为 $\pi$ 的离散赋值环，赋值 $v$），取齐次代表元 $(a_0 : \cdots : a_n) \in K^{n+1} \setminus \{0\}$；令 $m = \min_i v(a_i)$，改写为 $(\pi^{-m}a_0 : \cdots : \pi^{-m}a_n)$，则所有分量落入 $R$ 且至少一个分量 $b_{i_0} \in R^\times$，由此延拓为 $\operatorname{Spec} R \to D_+(x_{i_0}) \subset {\mathbb{P}}^n_A$。任意赋值环上可直接把各分量除以赋值最小的 $a_{i_0}$，得到同样的延拓，其唯一性由射影空间的分离性保证。这样也适用于非 Noether 底环上的一般赋值判据。
  (2) **双原点直线不分离**：取 $R = k[t]_{(t)}$，$K = k(t)$，则 $\operatorname{Spec} K \to X$ 有两个不同的提升 $\operatorname{Spec} R \to X$，分别将闭点 $(t)$ 映至两个原点，违背唯一性。
  (3) **${\mathbb{A}}^1_k \to \operatorname{Spec} k$ 不真**：环同态 $k[x] \to k(t)$，$x \mapsto t^{-1}$，不能穿过 $k[t]_{(t)} \subset k(t)$，故无提升，违背存在性。
  (4) **光滑曲线上的有理映射**：对光滑曲线 $C$ 上每个闭点 $P$，${\mathcal{O}}_{C,P}$ 是离散赋值环；由真性赋值判据，任意从 $C$ 到真概形（如射影簇）的有理映射都唯一延拓为处处有定义的态射。

### 11.3.3 准凝聚层

> [!NOTE] 定义 11.29（准凝聚层与可逆层）
> 设 $M$ 为 $A$-模。与定理 11.5 相同的论证表明 $\widetilde M(D(f)) = M_f$ 确定了 $\operatorname{Spec} A$ 上的 ${\mathcal{O}}$-模层，茎为 $M_{\mathfrak{p}}$。概形 $X$ 上的 ${\mathcal{O}}_X$-模层 $\mathcal F$ 称为**准凝聚的**（quasi-coherent），若有仿射开覆盖 $U_i = \operatorname{Spec} A_i$ 使 $\mathcal F|_{U_i} \cong \widetilde{M_i}$；若 $X$ 局部 Noether 且诸 $M_i$ 有限生成，称为**凝聚的**（coherent）。局部同构于 ${\mathcal{O}}_X$ 的层称为**可逆层**（invertible sheaf），其同构类在 $\otimes$ 下构成群 $\operatorname{Pic} X$，逆元为 $\mathcal{H}\!\mathit{om}(\mathcal L, {\mathcal{O}}_X)$。

> [!IMPORTANT] 定理 11.30
> $M \mapsto \widetilde M$ 是 $A$-模范畴到 $\operatorname{Spec} A$ 上准凝聚层范畴的正合等价，逆为 $\mathcal F \mapsto \Gamma(\operatorname{Spec} A, \mathcal F)$，且与直和、张量积相容。准凝聚层在任一仿射开集 $\operatorname{Spec} B$ 上同构于 $\widetilde{\Gamma(\operatorname{Spec} B, \mathcal F)}$。

**证明要点.** $\Gamma(\operatorname{Spec} A, \widetilde M) = M$ 与 $\operatorname{Hom}(\widetilde M, \widetilde N) = \operatorname{Hom}_A(M, N)$ 由主开集基上的描述得出；正合性可在茎上检验，而局部化正合。最后一句先作加细：$\operatorname{Spec} B$ 的每点有一个开邻域，它同时是 $\operatorname{Spec} B$ 的主开集 $D(f)$ 与某个 $\operatorname{Spec} A_i$ 的主开集 $D(g)$，$\mathcal F$ 在其上同构于 $\widetilde{(M_i)_g}$；由拟紧性取有限个。关键在于：若 $D(f_1), \dots, D(f_n)$ 覆盖 $\operatorname{Spec} B$ 且 $\mathcal F|_{D(f_i)} \cong \widetilde{M_i}$，则 $M = \operatorname{ker}\bigl(\prod_i M_i \to \prod_{i,j} (M_i)_{f_j}\bigr)$ 满足 $M_{f_i} \cong M_i$，其证明与定理 11.5 的单位分解论证相同。 $\blacksquare$

例如 ${\mathcal{O}}(n)$ 是 ${\mathbb{P}}^n_A$ 上的可逆层；闭子概形 $\operatorname{Proj}(S/I) \subseteq {\mathbb{P}}^n$ 的理想层是 $\widetilde I$。对 Dedekind 整环 $A$，秩 $1$ 的有限生成投射 $A$-模恰是可逆分式理想，故 $\operatorname{Pic}(\operatorname{Spec} A)$ 就是卷六第 1 章的理想类群，例如 $\operatorname{Pic}(\operatorname{Spec} {\mathbb{Z}}[\sqrt{-5}]) \cong {\mathbb{Z}}/2$。

### 11.3.4 Weil 除子、Cartier 除子与类群

本小节设 $X$ 为 Noether 正规整概形，函数域 $K = K(X)$ 为泛点处的茎。我们使用 Noether 正规整环 $A$ 的三条性质：高度 $1$ 素理想 ${\mathfrak{p}}$ 处的局部化 $A_{\mathfrak{p}}$ 是一维 Noether 整闭局部整环，因而是离散赋值环（卷六第 1.1 节），赋值记为 $v_{\mathfrak{p}}$；$A = \bigcap_{\operatorname{ht} {\mathfrak{p}} = 1} A_{\mathfrak{p}}$（代数 Hartogs 性质，证明从略）；对 $0 \ne f = a/b \in \operatorname{Frac} A$，只有有限个高度 $1$ 素理想使 $v_{\mathfrak{p}}(f) \ne 0$，因为这样的 ${\mathfrak{p}}$ 必是 $(ab)$ 的极小素理想。

> [!NOTE] 定义 11.31（Weil 除子与类群）
> $X$ 中余维数 $1$ 的不可约闭子集称为**素除子**（prime divisor）；素除子的有限整系数形式和 $D = \sum n_Y Y$ 称为 **Weil 除子**（Weil divisor），它们构成自由阿贝尔群 $\operatorname{Div} X$。素除子 $Y$ 的泛点处的局部环 ${\mathcal{O}}_{X, \eta_Y}$ 是离散赋值环，其赋值记为 $v_Y : K^\times \to {\mathbb{Z}}$。对 $f \in K^\times$ 令 $\operatorname{div}(f) = \sum_Y v_Y(f)\, Y$，称为**主除子**（principal divisor）。$\operatorname{Cl} X = \operatorname{Div} X/\{\operatorname{div}(f)\}$ 称为 $X$ 的**类群**（class group）。

> [!IMPORTANT] 命题 11.32（切除与唯一分解）
> (1) 设 $Z \subseteq X$ 为真闭子集，$U = X \setminus Z$。则 $\operatorname{Cl} X \to \operatorname{Cl} U$，$\sum n_Y Y \mapsto \sum n_Y (Y \cap U)$ 满；若 $Z$ 是素除子，则有正合列 ${\mathbb{Z}} \xrightarrow{1 \mapsto [Z]} \operatorname{Cl} X \to \operatorname{Cl} U \to 0$；若 $Z$ 的余维数 $\ge 2$，则 $\operatorname{Cl} X \cong \operatorname{Cl} U$。
>   (2) 若 $A$ 是 Noether 唯一分解整环，则 $\operatorname{Cl}(\operatorname{Spec} A) = 0$。特别地 $\operatorname{Cl}({\mathbb{A}}^n_k) = 0$。

**证明.** (1) $U$ 的素除子与 $X$ 中与 $U$ 相交的素除子经 $Y \mapsto \overline{Y}$ 一一对应，且 $K(U) = K(X)$，$v_Y$ 不变，故 $\operatorname{Div} X \to \operatorname{Div} U$ 满，把主除子映为主除子且主除子的像取遍 $U$ 的主除子，核由含于 $Z$ 的素除子生成。由此得各断言。(2) 设 ${\mathfrak{p}}$ 为高度 $1$ 素理想。取 $0 \ne a \in {\mathfrak{p}}$，$a$ 的某个素因子 $\pi$ 属于 ${\mathfrak{p}}$；$0 \ne (\pi) \subseteq {\mathfrak{p}}$ 且 $\operatorname{ht} {\mathfrak{p}} = 1$，故 ${\mathfrak{p}} = (\pi)$。于是 $\pi$ 生成 ${\mathfrak{p}} A_{\mathfrak{p}}$，$v_{\mathfrak{p}}(\pi) = 1$；对其他高度 $1$ 素理想 ${\mathfrak{q}}$，若 $\pi \in {\mathfrak{q}}$ 则同理 ${\mathfrak{q}} = (\pi) = {\mathfrak{p}}$，故 $v_{\mathfrak{q}}(\pi) = 0$。因此 $V({\mathfrak{p}}) = \operatorname{div}(\pi)$，每个素除子都是主除子。 $\blacksquare$

> [!IMPORTANT] 定理 11.33（$\operatorname{Cl} {\mathbb{P}}^n_k \cong {\mathbb{Z}}$）
> 设 $n \ge 1$。映射 $\deg : \operatorname{Div} {\mathbb{P}}^n_k \to {\mathbb{Z}}$，$V_+(g) \mapsto \deg g$（$g$ 不可约齐次）诱导同构 $\operatorname{Cl} {\mathbb{P}}^n_k \cong {\mathbb{Z}}$，由超平面类生成。

**证明.** ${\mathbb{P}}^n_k$ 的素除子对应 $S = k[x_0, \dots, x_n]$ 中高度 $1$ 的齐次素理想；它含非零齐次元，因而含其某个（必为齐次的）不可约因子 $g$，由高度得它等于 $(g)$。故素除子恰为 $V_+(g)$，$g$ 不可约齐次，在相差常数的意义下唯一；$\deg$ 良定义。$K({\mathbb{P}}^n_k)$ 由同次齐次多项式之商 $f = G/H$ 组成。在 $V_+(g)$ 与之相交的某个仿射卡 $D_+(x_i)$ 中把 $G, H$ 去齐次化，可见 $v_{V_+(g)}(f)$ 等于 $g$ 在 $G$ 中的重数减去在 $H$ 中的重数，故 $\deg \operatorname{div}(f) = \deg G - \deg H = 0$。反之若 $D = \sum n_i V_+(g_i)$ 满足 $\sum n_i \deg g_i = 0$，则 $f = \prod g_i^{n_i}$ 是零次齐次分式，$\operatorname{div}(f) = D$。所以主除子恰为 $\operatorname{ker}(\deg)$，而超平面的次数为 $1$。 $\blacksquare$

> [!NOTE] 定义 11.34（Cartier 除子）
> 整概形 $X$ 上的 **Cartier 除子**（Cartier divisor）是族 $\{(U_i, f_i)\}$，其中 $U_i$ 构成开覆盖，$f_i \in K^\times$ 且 $f_i/f_j \in {\mathcal{O}}_X(U_i \cap U_j)^\times$；两族若并起来仍满足此条件则视为相同。它们在乘法下成群 $\operatorname{CDiv} X$，主 Cartier 除子形如 $\{(X, f)\}$，商群记为 $\operatorname{CaCl} X$。Cartier 除子 $D$ 决定可逆层 ${\mathcal{O}}_X(D) \subseteq K$，在 $U_i$ 上由 $f_i^{-1}$ 生成。

> [!IMPORTANT] 定理 11.35（Weil 除子与 Cartier 除子）
> 设 $X$ 为 Noether 正规整概形。
>   (1) $D \mapsto {\mathcal{O}}_X(D)$ 诱导同构 $\operatorname{CaCl} X \cong \operatorname{Pic} X$。
>   (2) $\{(U_i, f_i)\} \mapsto \sum_Y v_Y(f_i)\, Y$（对每个 $Y$ 取与之相交的 $U_i$）是单同态 $\operatorname{CDiv} X \to \operatorname{Div} X$，把主除子映为主除子。
>   (3) 若 $X$ 的每个局部环都是唯一分解整环（例如 $X$ 是域上的光滑簇，此时局部环是正则局部环，而正则局部环是唯一分解整环，证明从略），则 (2) 是同构，从而 $\operatorname{Pic} X \cong \operatorname{CaCl} X \cong \operatorname{Cl} X$。

**证明要点.** (1) 整概形上的可逆层都可嵌入常值层 $K$；选定局部平凡化即得一个 Cartier 除子，不同选择相差主除子。(2) $f_i/f_j$ 是 $U_i \cap U_j$ 上的单位，赋值相同，故良定义。若像为零，则每个 $f_i$ 在 $U_i$ 上无零点无极点，由代数 Hartogs 性质 $f_i, f_i^{-1} \in {\mathcal{O}}(U_i)$，即该 Cartier 除子平凡。(3) 设 $Y$ 为素除子，$x \in X$。若 $x \notin Y$，在 $U_x = X \setminus Y$ 上取 $f_x = 1$。若 $x \in Y$，$Y$ 对应 ${\mathcal{O}}_{X,x}$ 中高度 $1$ 的素理想，在唯一分解整环中它是主理想 $(f_x)$；$\operatorname{div}(f_x)$ 在 $x$ 附近等于 $Y$ 加上不经过 $x$ 的有限个素除子，去掉它们得 $x$ 的开邻域 $U_x$。这些 $(U_x, f_x)$ 构成 Cartier 除子，像为 $Y$。 $\blacksquare$

于是对 $n \ge 1$ 有 $\operatorname{Pic} {\mathbb{P}}^n_k \cong {\mathbb{Z}}$，由 ${\mathcal{O}}(1)$ 生成（${\mathbb{P}}^n_k$ 与 ${\mathbb{A}}^n_k$ 的局部环都是多项式环的局部化，因而是唯一分解整环，定理 11.35(3) 适用；超平面 $V_+(x_0)$ 对应的 Cartier 除子在 $D_+(x_i)$ 上取 $x_0/x_i$，其可逆层同构于 ${\mathcal{O}}(1)$），$\operatorname{Pic} {\mathbb{A}}^n_k = 0$。

> [!IMPORTANT] 定理 11.36（锥面的类群）
> 设 $k$ 为域（特征任意），$A = k[x, y, z]/(xy - z^2)$，$X = \operatorname{Spec} A$，$L = V(x, z)$。则 $A$ 是 Noether 正规整环，$\operatorname{Cl} X \cong {\mathbb{Z}}/2$，由 $[L]$ 生成。

**证明.** **正规性。**$x \mapsto s^2$，$y \mapsto t^2$，$z \mapsto st$ 给出满射 $k[x, y, z] \to B = k[s^2, st, t^2] \subseteq k[s,t]$。$xy - z^2$ 关于 $x$ 是一次的且 $y, z^2$ 互素，故不可约，生成高度 $1$ 的素理想；核是包含它的素理想，而 $k[s,t]$ 在 $B$ 上整，$\dim B = 2$，故核的高度为 $1$，与 $(xy - z^2)$ 相等，$A \cong B$。单项式 $s^at^b$ 属于 $B$ 当且仅当 $a + b$ 为偶数（$a, b$ 同为偶数时它是 $s^2, t^2$ 的单项式，同为奇数时多一个因子 $st$），所以 $B$ 恰是 $k[s,t]$ 中只含偶次齐次分量的多项式之集。若 $\alpha \in \operatorname{Frac} B$ 在 $B$ 上整，则它在 $k[s,t]$ 上整，故 $\alpha \in k[s,t]$。写 $\alpha = g/h$（$g, h \in B$，$h \ne 0$），把 $\alpha$ 分成偶次部分 $\alpha_0$ 与奇次部分 $\alpha_1$；在 $\alpha_0 h + \alpha_1 h = g$ 中 $\alpha_1 h$ 只含奇次分量，其余两项只含偶次分量，故 $\alpha_1 h = 0$，$\alpha_1 = 0$，$\alpha \in B$。
  **生成元。**在 $A$ 中 $x = 0$ 推出 $z^2 = 0$，故 $V(x) = V(x, z) = L$；$A/(x, z) = k[y]$，故 ${\mathfrak{p}} = (x, z)$ 是高度 $1$ 素理想。在 $A_{\mathfrak{p}}$ 中 $y$ 可逆，$x = z^2/y$，故 ${\mathfrak{p}} A_{\mathfrak{p}} = (z)$，$v_L(z) = 1$，$v_L(x) = 2$，即 $\operatorname{div}(x) = 2L$。又 $A_x \cong k[x^{\pm 1}, z]$（因 $y = z^2/x$）是唯一分解整环，由命题 11.32，$\operatorname{Cl} X$ 由 $[L]$ 生成且 $2[L] = 0$。
  **$[L] \ne 0$。**设 $L = \operatorname{div}(f)$。则 $\operatorname{div}(f) \ge 0$，由代数 Hartogs 性质 $f \in A$；对 $g \in {\mathfrak{p}}$，$\operatorname{div}(g/f) \ge 0$，故 $g \in (f)$；又 $v_L(f) = 1$ 给出 $f \in {\mathfrak{p}}$。于是 ${\mathfrak{p}} = (f)$。给 $A$ 以 $x, y, z$ 均为 $1$ 次的分次，则 $A_1 = kx \oplus ky \oplus kz$，${\mathfrak{p}} \subseteq A_+$。写 $x = uf$，比较最低次齐次分量（$A$ 是整环，最低次分量之积非零）得 $f$ 的最低次分量 $f_1$ 是 $x$ 的非零常数倍；同理由 $z = wf$ 得 $f_1$ 是 $z$ 的非零常数倍，与 $x, z$ 在 $A_1$ 中线性无关矛盾。 $\blacksquare$

> [!WARNING] Weil 除子未必局部主：锥面与 ${\mathbb{Z}}[\sqrt{-5}]$
> 在锥面 $xy = z^2$ 上，$L$ 是 Weil 除子但不是 Cartier 除子：令 ${\mathfrak{p}} = (x, z)$ 为 $L$ 的素理想，${\mathfrak{m}} = (x, y, z)$ 为顶点，则 ${\mathfrak{m}}{\mathfrak{p}} = (x^2, xz, yz, z^2)$ 只含 $2$ 次及以上的元素，故 ${\mathfrak{p}}/{\mathfrak{m}}{\mathfrak{p}}$ 是以 $x, z$ 的像为基的二维 $\kappa({\mathfrak{m}})$-空间，由 Nakayama 引理 ${\mathfrak{p}} A_{\mathfrak{m}}$ 至少需要两个生成元，$L$ 的约化概形结构不能在顶点附近由一个方程切出；而 $2L = \operatorname{div}(x)$ 可以。由定理 11.35(1)(2)，$\operatorname{Pic} X \cong \operatorname{CaCl} X$ 嵌入 $\operatorname{Cl} X = \{0, [L]\}$；类 $[L]$ 中的除子 $L + \operatorname{div}(f)$ 若局部主，则 $L$ 也局部主，故 $\operatorname{Pic} X = 0$，$\operatorname{Pic} X \to \operatorname{Cl} X$ 不是满射，定理 11.35(3) 的局部唯一分解假设不能去掉。失效由局部环 ${\mathcal{O}}_{X,{\mathfrak{m}}}$ 的类群 ${\mathbb{Z}}/2$ 度量，它也是唯一分解的障碍：$x \cdot y = z \cdot z$ 是不可约元的两种不同分解。算术中的对应现象是 ${\mathbb{Z}}[\sqrt{-5}]$：$2 \cdot 3 = (1 + \sqrt{-5})(1 - \sqrt{-5})$，$(2, 1 + \sqrt{-5})$ 不是主理想而其平方是 $(2)$，类群同为 ${\mathbb{Z}}/2$。区别在于 Dedekind 整环在非零素理想处的局部环都是离散赋值环，故对 $\operatorname{Spec} {\mathbb{Z}}[\sqrt{-5}]$ 有 $\operatorname{Pic} = \operatorname{Cl}$。

### 11.3.5 吹胀与双有理几何初探

设 $X, Y$ 为域 $k$ 上的整的分离有限型概形（簇）。**有理映射**（rational map）$X \dashrightarrow Y$ 是由某个稠密开集 $U \subseteq X$ 出发的态射 $U \to Y$，在稠密开集上一致者视为相同；像稠密的有理映射称为支配的，支配有理映射可以复合。若支配有理映射 $X \dashrightarrow Y$ 有有理逆映射，则称为**双有理映射**（birational map）。$X$ 与 $Y$ 双有理当且仅当它们有同构的稠密开子集；进一步，簇与支配有理映射构成的范畴反等价于 $k$ 上有限生成域扩张的范畴，对象对应函数域 $K(X)$（证明从略）。

> [!NOTE] 定义 11.37（平面在原点的吹胀）
> 令 $\operatorname{Bl}_0 {\mathbb{A}}^2_k = V(xv - yu) \subseteq {\mathbb{A}}^2_k \times {\mathbb{P}}^1_k$，其中 $(x, y)$ 为 ${\mathbb{A}}^2$ 的坐标，$(u{:}v)$ 为 ${\mathbb{P}}^1$ 的齐次坐标；$\pi : \operatorname{Bl}_0 {\mathbb{A}}^2_k \to {\mathbb{A}}^2_k$ 为投影，$E = \pi^{-1}(0)$ 称为**例外除子**（exceptional divisor）。闭子概形 $C \subseteq {\mathbb{A}}^2$ 的**严格变换**（strict transform）$\widetilde C$ 是 $\pi^{-1}(C \setminus \{0\})$ 在 $\operatorname{Bl}_0 {\mathbb{A}}^2_k$ 中的闭包。

> [!IMPORTANT] 命题 11.38
> $\operatorname{Bl}_0 {\mathbb{A}}^2_k$ 被两个坐标卡覆盖：$u \ne 0$ 时令 $t = v/u$，则 $y = xt$，坐标卡 $\cong {\mathbb{A}}^2_{(x, t)}$；$v \ne 0$ 时令 $s = u/v$，则 $x = sy$，坐标卡 $\cong {\mathbb{A}}^2_{(s, y)}$。$\pi$ 在 ${\mathbb{A}}^2 \setminus \{0\}$ 上是同构，$E \cong {\mathbb{P}}^1_k$，它在两个卡中分别为 $V(x)$ 与 $V(y)$，是 Cartier 除子；$\operatorname{Bl}_0 {\mathbb{A}}^2_k$ 是不可约光滑曲面，等于 ${\mathbb{A}}^2 \setminus \{0\} \to {\mathbb{P}}^1$，$(x, y) \mapsto (x{:}y)$ 的图像的闭包。

**证明.** 在 $u = 1$ 的卡中方程 $xv = yu$ 变为 $y = xt$，故该卡是 ${\mathbb{A}}^2_{(x,t)}$ 的同构像，另一卡同理。在 $x \ne 0$ 或 $y \ne 0$ 处 $(u{:}v) = (x{:}y)$ 被唯一确定，故 $\pi$ 在 ${\mathbb{A}}^2 \setminus \{0\}$ 上可逆；$x = y = 0$ 时方程不限制 $(u{:}v)$，故 $E \cong {\mathbb{P}}^1$。理想 $(x, y)$ 在第一卡中拉回为 $(x, xt) = (x)$，故 $E$ 局部由一个非零因子切出。两个卡都是不可约的 ${\mathbb{A}}^2$，且相交非空，故整体不可约，并且光滑。所述图像就是 $\pi^{-1}({\mathbb{A}}^2 \setminus \{0\})$，它是不可约空间的非空开集，因而稠密，故其闭包就是全空间。 $\blacksquare$

吹胀满足泛性质：任意使 ${\mathfrak{m}}_0 = (x, y)$ 的拉回为可逆理想层的态射 $X' \to {\mathbb{A}}^2$ 都唯一地经过 $\pi$（证明从略）。第二个投影 $\operatorname{Bl}_0 {\mathbb{A}}^2_k \to {\mathbb{P}}^1_k$ 的纤维是过原点的直线，故 $\operatorname{Bl}_0 {\mathbb{A}}^2_k$ 是 ${\mathbb{P}}^1$ 上重言线丛 ${\mathcal{O}}(-1)$ 的全空间；复曲面在一点的吹胀局部也有这一描述，其在 Kodaira 嵌入定理中的应用见卷五第 18 章。吹胀的主要用途之一是分离奇点处的不同切方向。

#### 例 11.39（结点三次曲线的严格变换）

  设 $\operatorname{char} k \ne 2$，$C : y^2 = x^2 + x^3$，原点为结点，切线为 $y = \pm x$。在卡 $y = xt$ 中
  
$$
y^2 - x^2 - x^3 = x^2(t^2 - 1 - x),
$$

  故全变换为 $\pi^*C = 2E + \widetilde C$，$\widetilde C : x = t^2 - 1$，它与 $E = V(x)$ 交于 $t = \pm 1$ 两点，恰对应两条切线方向。另一卡中 $x = sy$ 给出 $y^2(1 - s^2 - s^3y)$，在 $y = 0$ 处 $1 - s^2 = 0$ 给出同样两点，而 $E$ 上 $s = 0$ 处（竖直方向）不在 $\widetilde C$ 上。于是 $\widetilde C \cong {\mathbb{A}}^1_t$ 光滑，$\pi|_{\widetilde C} : t \mapsto (t^2 - 1, t(t^2 - 1))$ 在 $t \ne \pm 1$ 处单，把 $t = \pm 1$ 都送到结点：吹胀消解了奇点，并给出 $C$ 的有理参数化。

曲面的双有理几何以吹胀为基本操作。${\mathbb{P}}^2_k$ 与 ${\mathbb{P}}^1_k \times {\mathbb{P}}^1_k$ 都含 ${\mathbb{A}}^2_k$ 为稠密开集，故双有理；但 $\operatorname{Pic} {\mathbb{P}}^2_k \cong {\mathbb{Z}}$，而 $\operatorname{Pic}({\mathbb{P}}^1 \times {\mathbb{P}}^1) \cong {\mathbb{Z}}^2$（由两族直线的类生成，证明从略），故两者不同构。把 ${\mathbb{P}}^1 \times {\mathbb{P}}^1$ 经 Segre 嵌入看成二次曲面 $V_+(x_0x_3 - x_1x_2) \subseteq {\mathbb{P}}^3$，从其上一点 $a$ 投影到平面，给出同构 $\operatorname{Bl}_a({\mathbb{P}}^1 \times {\mathbb{P}}^1) \cong \operatorname{Bl}_{b, c}{\mathbb{P}}^2$：过 $a$ 的两条直线被压缩为两点 $b, c$。类似地，Cremona 变换 $(x{:}y{:}z) \dashrightarrow (yz{:}xz{:}xy)$ 是 ${\mathbb{P}}^2$ 的双有理对合，在三个坐标点处无定义，提升为在三点吹胀上的自同构。一般地有下述结论（证明从略）：光滑射影曲面之间的双有理映射可分解为若干次单点吹胀及其逆的复合；而由例 11.28(4)，光滑射影曲线之间的双有理映射总是同构。

将单点吹胀推广到任意概形与闭子概形，需要用到第 9.3 节 Artin–Rees 引理中出现过的 Rees 代数。

> [!NOTE] 定义 11.40（一般吹胀与泛性质）
> 设 $X$ 为 Noether 概形，$Z \subseteq X$ 为由凝聚理想层 $\mathcal{I} \subseteq {\mathcal{O}}_X$ 定义的闭子概形。$X$ **沿 $Z$ 的吹胀**（blow-up of $X$ along $Z$）定义为相对 $\operatorname{Proj}$ 概形
>
> $$
> \pi \colon \operatorname{Bl}_Z X \coloneqq \underline{\operatorname{Proj}}_X \Bigl(\bigoplus_{d \ge 0} \mathcal{I}^d\Bigr) \to X,
> $$
>
>   其中 $\mathcal{I}^0 \coloneqq {\mathcal{O}}_X$；在仿射开集 $U = \operatorname{Spec} A$ 上记 $I = \mathcal{I}(U)$，则 $\pi^{-1}(U) = \operatorname{Proj} \bigoplus_{d \ge 0} I^d$。例外除子为 $E \coloneqq \pi^{-1}(Z)$，其理想层 $\mathcal{I}{\mathcal{O}}_{\operatorname{Bl}_Z X} \cong {\mathcal{O}}_{\operatorname{Bl}_Z X}(1)$ 是可逆层。

态射 $\pi \colon \operatorname{Bl}_Z X \to X$ 是射影（因而真）态射，在 $X \setminus Z$ 上是同构（特别地，当 $X$ 整且 $Z \subsetneq X$ 时为双有理态射），并满足**泛性质**：任何使拉回理想层 $f^{-1}\mathcal{I} \cdot {\mathcal{O}}_W$ 为可逆理想层的态射 $f \colon W \to X$ 都唯一地分解经过 $\pi$（仿射局部上，若 $I B = (a)$ 为非零因子生成的主理想，则将 $b\in I^d$ 映到 $(\bar b/a^d)t^d$ 给出分次代数同态 $\bigoplus I^d\to B[t]$。这里 $\bar b$ 是 $b$ 在 $B$ 中的像，商由 $a$ 的非零因子性唯一确定；一次部分的像生成 $Bt$，故诱导 $\operatorname{Spec} B \to \operatorname{Proj}\bigoplus I^d$）。取 $A = k[x, y]$、$I = (x, y)$，Rees 代数 $\bigoplus_{d \ge 0} I^d \cong k[x,y][u,v]/(xv - yu)$ 恰回到定义 11.37。

一般吹胀是高维奇点消解与双有理分类的基本手术。

> [!IMPORTANT] 定理 11.41（Hironaka 奇点消解定理）
> 设 $k$ 为特征 $0$ 域，$X$ 为 $k$ 上约化有限型分离概形。则存在光滑 $k$-概形 $\widetilde X$ 与真双有理态射 $\pi \colon \widetilde X \to X$（称为**奇点消解**，resolution of singularities），使 $\pi$ 在光滑轨迹 $X_{\mathrm{sm}}$ 上为同构，且 $\pi$ 可分解为有限次沿光滑闭中心的吹胀之复合（并可进一步使 $\pi^{-1}(X_{\mathrm{sing}})_{\mathrm{red}}$ 为简单正规交叉除子）。

证明从略。核心是用 Hilbert–Samuel 函数等数据构造足以选择光滑中心的局部不变量，并证明沿所选中心吹胀后不变量下降。正特征下曲线、曲面和三维簇的奇点消解另有证明。

对光滑射影簇的双有理分类，曲面上收缩自交数为 $-1$ 的光滑有理曲线（Castelnuovo 收缩定理）在高维推广为**极小模型纲领**（Minimal Model Program，MMP）。设 $X$ 为特征 $0$ 代数闭域 $k$ 上的光滑射影簇，$N_1(X)_{\mathbb{R}} \coloneqq (Z_1(X)/\equiv_{\mathrm{num}}) \otimes_{\mathbb{Z}} {\mathbb{R}}$ 为 $1$-循环模数值等价的有限维实向量空间（两循环数值等价指它们与一切 Cartier 除子的相交数相同），$\overline{\mathrm{NE}}(X) \subseteq N_1(X)_{\mathbb{R}}$ 为有效曲线类张成的闭凸锥（**Mori 锥**，Mori cone of curves），$K_X$ 为典范除子（见第 12.1 节）。

> [!IMPORTANT] 定理 11.42（Mori 锥定理与极小模型纲领概述）
> 设 $X$ 为特征 $0$ 代数闭域上的光滑射影簇。则闭锥 $\overline{\mathrm{NE}}(X)$ 在 $K_X < 0$ 一侧局部多面体：
>
> $$
> \overline{\mathrm{NE}}(X) = \overline{\mathrm{NE}}(X)_{K_X \ge 0} + \sum\nolimits_i {\mathbb{R}}_{\ge 0}[C_i],
> $$
>
>   其中每条极射线 $R = {\mathbb{R}}_{\ge 0}[C_i]$ 均由满足 $0 < -K_X \cdot C_i \le \dim X + 1$ 的有理曲线 $C_i$ 张成，且对应一个正规射影收缩态射 $c_R \colon X \to Y$（恰将类落入 $R$ 的曲线压成点）。

按例外轨迹的维数，极值收缩 $c_R$ 分三类：(1) $\dim Y < \dim X$，得**Mori 纤维空间**（如 ${\mathbb{P}}^n$ 或有理直纹面，纲领终止）；(2) 例外轨迹余维数为 $1$（**除子收缩**，曲面情形即 $(-1)$-曲线收缩）；(3) 例外轨迹余维数 $\ge 2$（**小收缩**，small contraction），此时 $K_Y$ 不再 ${\mathbb{Q}}$-Cartier，须实施**翻转**（flip）替换小收缩轨迹并继续迭代。在允许终端奇点或更一般的 klt 对 $(X, \Delta)$ 的范畴内，Birkar–Cascini–Hacon–McKernan 证明了翻转的存在性，并给出带缩放的终止性结果。设 $(X,\Delta)$ 为射影 klt 对，$X$ 上每个 Weil 除子都是 ${\mathbb{Q}}$-Cartier 除子。若 $K_X+\Delta$ 是大除子（包括光滑一般型簇取 $\Delta=0$ 的情形）或非伪有效，则带丰沛除子缩放的极小模型程序（MMP with scaling）必在有限步内终止；这一结论并未涵盖任意翻转序列的终止性。极小模型纲领旨在将每个射影簇双有理地归结为 $K_X$ 数值有效（即对一切有效曲线 $C$ 有 $K_X \cdot C \ge 0$）的**极小模型**或 Mori 纤维空间。

### 11.3.6 环面簇：扇与组合代数几何

与高维一般簇的复杂性相对照，**环面簇**（toric variety）提供了一个由凸多面体组合学完全控制的试验场，几乎所有概形性质——正规性、光滑性、真性、除子类群与吹胀——都能翻译为格点与锥的初等条件。

> [!NOTE] 定义 11.43（锥、扇与环面簇）
> 设 $N \cong {\mathbb{Z}}^n$ 为秩 $n$ 自由阿贝尔群，$M \coloneqq \operatorname{Hom}_{\mathbb{Z}}(N, {\mathbb{Z}})$ 为其对偶格，$N_{\mathbb{R}} \coloneqq N \otimes_{\mathbb{Z}} {\mathbb{R}}$，$T \coloneqq \operatorname{Spec} k[M] \cong {\mathbb{G}_m}^n$ 为代数环面。
>
> 1. $N_{\mathbb{R}}$ 中由有限个格向量生成的**强凸有理多面锥**（不含整条直线）$\sigma$ 的对偶锥 $\sigma^\vee \coloneqq \{m \in M_{\mathbb{R}} : \langle m, u\rangle \ge 0,\ \forall u \in \sigma\}$ 截 $M$ 得到有限生成饱和交换幺半群 $S_\sigma \coloneqq \sigma^\vee \cap M$（Gordan 引理）。其幺半群代数的素谱 $U_\sigma \coloneqq \operatorname{Spec} k[S_\sigma]$ 称为**仿射环面簇**（affine toric variety）。
> 2. $N_{\mathbb{R}}$ 中的**扇**（fan）$\Sigma$ 是强凸有理多面锥的有限集合，满足每个锥的面仍属于 $\Sigma$，且任意两锥之交为二者的公共面。对任意面 $\tau \preceq \sigma$，包含 $S_\sigma \subseteq S_\tau$ 诱导主开浸入 $U_\tau \hookrightarrow U_\sigma$；将 $\{U_\sigma\}_{\sigma \in \Sigma}$ 沿 $\{U_{\sigma \cap \sigma'}\}$ 粘合得到的正规分离概形 $X_\Sigma$ 称为与扇 $\Sigma$ 对应的**环面簇**。

每个 $U_\sigma$ 都含 $U_{\{0\}} = \operatorname{Spec} k[M] = T$ 为稠密开子概形，且 $T$ 的乘法延拓为 $T$ 在 $X_\Sigma$ 上的代数作用。扇的几何与 $X_\Sigma$ 的代数几何之间存在如下精确字典（证明要点：光滑性化为 $S_\sigma \cong {\mathbb{N}}^r \times {\mathbb{Z}}^{n-r}$，真性由单参数子群 $N = \operatorname{Hom}({\mathbb{G}_m}, T)$ 施于定理 11.27(2) 看出）。

> [!IMPORTANT] 命题 11.44（环面簇的组合字典）
> 设 $\Sigma$ 为 $N_{\mathbb{R}}$ 中的扇，$\Sigma(d)$ 为其 $d$ 维锥之集。
>
> 1. （轨道–锥对应）$\sigma \in \Sigma(d)$ 与 $X_\Sigma$ 中的 $(n - d)$ 维 $T$-轨道 $O(\sigma)$ 一一对应，且 $\tau \preceq \sigma \iff O(\sigma) \subseteq \overline{O(\tau)}$。特别地，每条射线 $\rho \in \Sigma(1)$ 对应一个 $T$-不变素除子 $D_\rho = \overline{O(\rho)}$。
> 2. （光滑与真性）$X_\Sigma$ 光滑当且仅当每个 $\sigma \in \Sigma$ 可由 $N$ 的某组 ${\mathbb{Z}}$-基的一部分生成（单模锥）；$X_\Sigma$ 在 $k$ 上真当且仅当扇的支集 $|\Sigma| \coloneqq \bigcup_{\sigma \in \Sigma} \sigma = N_{\mathbb{R}}$（完备扇）。
> 3. （类群与吹胀）设 $\Sigma(1)$ 张成 $N_{\mathbb{R}}$，对每条射线 $\rho$ 取本原格生成元 $u_\rho \in N$，定义 $\alpha(m) \coloneqq \sum_\rho \langle m, u_\rho\rangle D_\rho$，则有正合列
>
> $$
> 0 \to M \xrightarrow{\ \alpha\ } \bigoplus_{\rho \in \Sigma(1)} {\mathbb{Z}} D_\rho \to \operatorname{Cl}(X_\Sigma) \to 0.
> $$
>
>     此外，若 $\Sigma$ 光滑且 $\dim\sigma\ge 2$，沿 $\sigma$ 的各条射线的本原生成元之和所确定的射线作星形细分，对应沿轨道闭包 $\overline{O(\sigma)}$ 的普通吹胀。在含 $\sigma$ 的光滑仿射卡上，这正是沿坐标子空间的吹胀。

#### 例 11.45（仿射空间、射影空间与二次锥面的扇）

  (1) $N = {\mathbb{Z}}^n$ 中正象限 $\sigma = \operatorname{Cone}(e_1, \dots, e_n)$ 给出 $S_\sigma = {\mathbb{N}}^n$，$U_\sigma = {\mathbb{A}}^n_k$。
  (2) 取射线 $e_1, \dots, e_n$ 及 $e_0 = -(e_1 + \cdots + e_n)$，以任 $n$ 条射线所张锥为极大锥构成完备单模扇，粘合结果恰为光滑真簇 ${\mathbb{P}}^n_k$，上述正合列复现 $\operatorname{Cl}({\mathbb{P}}^n_k) \cong {\mathbb{Z}}$。
  (3) 在 $N = {\mathbb{Z}}^2$ 中取锥 $\sigma = \operatorname{Cone}((1, 0), (1, 2))$。其对偶锥由 $(0, 1)$ 与 $(2, -1)$ 生成，饱和幺半群 $S_\sigma$ 的极小生成元为 $m_1 = (0, 1)$、$m_2 = (2, -1)$、$m_3 = (1, 0)$，满足唯一关系 $m_1 + m_2 = 2m_3$，故 $U_\sigma \cong \operatorname{Spec} k[x, y, z]/(xy - z^2)$ 正是定理 11.36 中的二次锥面。两生成元行列式为 $2 \neq \pm 1$，故顶点奇异；由命题 11.44(3) 立即读出 $\operatorname{Cl}(U_\sigma) \cong {\mathbb{Z}}^2 / \mathrm{im}\left(\begin{smallmatrix} 1 & 0 \\ 1 & 2 \end{smallmatrix}\right) \cong {\mathbb{Z}}/2$。沿射线 $(1, 1)$ 细分 $\sigma$ 为两个行列式为 $1$ 的单模锥，即一步消解了顶点奇点。

## 11.4 形式化与符号计算

### 11.4.1 Lean 4：素谱与仿射概形

——

#### Lean 4：PrimeSpectrum 的 Zariski 拓扑与 Plücker 关系

Mathlib 把环 $R$ 的素谱实现为类型 `PrimeSpectrum R`，其元素携带素理想 `asIdeal`；闭集 $V(S)$ 为 `zeroLocus S`，主开集 $D(f)$ 为 `basicOpen f`；概形则定义为局部同构于素谱的局部环化空间，与定义 11.6 一致。下面的代码陈述命题 11.3 中的几条：$V(S)$ 是闭集、闭点对应极大理想、$D(f) = \varnothing$ 当且仅当 $f$ 幂零、$\operatorname{Spec} R$ 拟紧，以及 $\operatorname{Spec} A$ 是仿射概形；最后用 `ring` 证明定理 11.23 证明中所用的多项式恒等式。

```lean
import Mathlib

open PrimeSpectrum

variable {R : Type*} [CommRing R]

-- V(S) 是 Zariski 闭集
example (s : Set R) : IsClosed (zeroLocus s) :=
  isClosed_zeroLocus s

-- 单点集闭当且仅当对应的素理想极大
example (x : PrimeSpectrum R) :
    IsClosed ({x} : Set (PrimeSpectrum R)) <-> x.asIdeal.IsMaximal :=
  isClosed_singleton_iff_isMaximal x

-- 主开集 D(f) 为空当且仅当 f 幂零
example (f : R) : basicOpen f = Bot.bot <-> IsNilpotent f :=
  basicOpen_eq_bot_iff f

-- Spec R 拟紧：由类型类实例给出
example : CompactSpace (PrimeSpectrum R) := inferInstance

-- Spec A 是仿射概形
open AlgebraicGeometry in
example (A : CommRingCat) : IsAffine (Spec A) := inferInstance

-- 2 x 4 矩阵的 Pluecker 坐标满足 Gr(2,4) 的二次关系
theorem pluecker_gr24 (a1 a2 a3 a4 b1 b2 b3 b4 : R) :
    (a1 * b2 - a2 * b1) * (a3 * b4 - a4 * b3)
      - (a1 * b3 - a3 * b1) * (a2 * b4 - a4 * b2)
      + (a1 * b4 - a4 * b1) * (a2 * b3 - a3 * b2) = 0 := by
  ring
```

  前三个例子直接引用库中关于 `PrimeSpectrum` 的引理；随后两个例子中的“拟紧”与“仿射”交给类型类实例搜索。最后的定理以矩阵的两行 $(a_i)$、$(b_i)$ 为变量，左边三项依次是 $p_{12}p_{34}$、$p_{13}p_{24}$、$p_{14}p_{23}$，在任意交换环上展开后各单项式成对抵消，`ring` 正是做这种规范化。它说明 Plücker 像落在 $Q$ 中；反向包含需要定理 11.23 中的坐标卡论证，不是一个恒等式。

——

### 11.4.2 SymPy：结式、Bézout 计数与 Plücker 关系

——

#### SymPy：结式求相交重数、Hilbert 函数与 Plücker 二次型

经典结论（证明从略）：若投影中心 $O = (0{:}1{:}0)$ 不在 $C \cup D$ 上，且 $C \cap D$ 中任两点不与 $O$ 共线，则 $R(x, z) = \operatorname{Res}_y(F, G)$ 是 $de$ 次齐次型，$C \cap D$ 中每点 $P$ 对应 $R$ 的一个线性因子，其重数等于 $I_P(C, D)$。脚本对例 11.20 的曲线先作坐标变换 $x \mapsto x + 2y$，$z \mapsto z + 3y$ 使 $O$ 不在两曲线上，计算结式并分解；再用线性代数计算 $T = S/(F, G)$ 的 Hilbert 函数，检验定理 11.19 第一步；最后检验 Plücker 二次型。

```python
import itertools
from sympy import symbols, resultant, factor_list, Poly, Matrix, expand

x, y, z = symbols('x y z')
F = y**2*z - x**3 - x**2*z          # 结点三次曲线 C, 结点在 (0:0:1)
G = y*z - x**2                       # 二次曲线 D, 仿射方程 y = x 的平方
d, e = 3, 2

# 射影坐标变换, 使新的投影中心 (0:1:0) 不在两条曲线上
sub = {x: x + 2*y, z: z + 3*y}
F1 = expand(F.subs(sub, simultaneous=True))
G1 = expand(G.subs(sub, simultaneous=True))
print("F1(0:1:0), G1(0:1:0) =", F1.subs({x: 0, y: 1, z: 0}), G1.subs({x: 0, y: 1, z: 0}))
R = resultant(F1, G1, y)             # 关于 x, z 的齐次型
c, facs = factor_list(R)
print("deg Res =", Poly(R, x, z).total_degree())
print("const, [(factor, multiplicity)]:", c, facs)
print("sum of deg*mult =", sum(Poly(f, x, z).total_degree()*m for f, m in facs), "= d*e =", d*e)

# 齐次坐标环商 S/(F,G) 在 m 次部分的维数
def monos(m):
    return [x**i*y**j*z**(m-i-j) for i in range(m+1) for j in range(m+1-i)]

def hilb(m):
    gens = [F*u for u in monos(m-d)] if m >= d else []
    gens += [G*u for u in monos(m-e)] if m >= e else []
    basis = monos(m)
    if not gens:
        return len(basis)
    rows = [[Poly(g, x, y, z).coeff_monomial(b) for b in basis] for g in gens]
    return len(basis) - Matrix(rows).rank()

print("Hilbert function, m = 0..7:", [hilb(m) for m in range(8)])

# Pluecker 二次型 q = p12 p34 - p13 p24 + p14 p23
def q(p):
    return p[0, 1]*p[2, 3] - p[0, 2]*p[1, 3] + p[0, 3]*p[1, 2]

def minors(M):
    return {(i, j): M[0, i]*M[1, j] - M[0, j]*M[1, i]
            for i, j in itertools.combinations(range(4), 2)}

a = symbols('a0:8')
print("q(minors of generic 2x4):", expand(q(minors(Matrix(2, 4, a)))))
print("q(minors of [[1,2,-3,5],[4,0,7,-1]]):", q(minors(Matrix([[1, 2, -3, 5], [4, 0, 7, -1]]))))
# 非分解元 e1 e2 + e3 e4 (外积): p12 = p34 = 1, 其余坐标为 0
w = {k: 0 for k in itertools.combinations(range(4), 2)}
w[0, 1] = w[2, 3] = 1
print("q(e1e2 + e3e4) =", q(w))
```

  **运行结果**：脚本输出 `F1(0:1:0), G1(0:1:0) = -17 -1`，即新投影中心（原坐标下的点 $(2{:}1{:}3)$）不在两曲线上，$F_1, G_1$ 关于 $y$ 的首项系数非零；`deg Res = 6`；分解输出为常数 `-1` 与 `[(x, 2), (3*x - 2*z, 2), (x**2 - 10*x*z + 5*z**2, 1)]`，`sum of deg*mult = 6 = d*e = 6`。即结式为 $-x^2(3x - 2z)^2(x^2 - 10xz + 5z^2)$：因子 $x$ 对应结点（新坐标 $(0{:}0{:}1)$），因子 $3x - 2z$ 对应无穷远点 $(0{:}1{:}0)$（新坐标 $(-2{:}1{:}-3)$），二者重数都是 $2$；在 ${\mathbb{Q}}$ 上不可约的二次因子有两个单根，对应 $P_\pm$。$R$ 恰有 $4$ 个不同的根而 $C \cap D$ 恰有 $4$ 个点，故共线条件成立，与例 11.20 的手算一致。Hilbert 函数为 `[1, 3, 5, 6, 6, 6, 6, 6]`，自 $m = 3 = d + e - 2$ 起恒为 $de = 6$，与定理 11.19 第一步相符。一般 $2 \times 4$ 符号矩阵与具体整数矩阵的子式都使 $q = 0$，而非分解元 $e_1 \wedge e_2 + e_3 \wedge e_4$ 给出 `q(e1e2 + e3e4) = 1`，不在 $\operatorname{Gr}(2, 4)$ 上。

——

> [!NOTE] 分类不变量账本与跨章联系
> - **仿射概形与模**：$X \mapsto \Gamma(X, {\mathcal{O}}_X)$ 是仿射概形的完全不变量（定理 11.8）；$\operatorname{Spec} A$ 上的准凝聚层由 $A$-模完全决定（定理 11.30）；一般概形由其点函子决定（米田引理，卷一第 4 章）。
> - **射影子概形**：Hilbert 多项式给出离散不变量，即维数（多项式次数）与次数（首项系数乘以 $r!$）；平面曲线的总相交数由次数之积决定（Bézout）。$\operatorname{Gr}(2,4)$ 是 ${\mathbb{P}}^5$ 中的二次超曲面。
> - **线丛与除子**：$\operatorname{Pic} {\mathbb{P}}^n_k \cong \operatorname{Cl} {\mathbb{P}}^n_k \cong {\mathbb{Z}}$（$n \ge 1$，由次数分类）；$\operatorname{Cl} {\mathbb{A}}^n_k = 0$；局部唯一分解时 $\operatorname{Pic} = \operatorname{Cl}$；锥面 $xy = z^2$ 有 $\operatorname{Cl} = {\mathbb{Z}}/2$ 而 $\operatorname{Pic} = 0$；Dedekind 整环 $A$ 有 $\operatorname{Pic}(\operatorname{Spec} A) = \operatorname{Cl}(A)$（卷六第 1 章）。
> - **分离性、真性与双有理分类**：对 Noether 概形间的有限型态射，分离性对应离散赋值环的提升至多有一个，真性对应提升的存在性与唯一性；簇在双有理意义下由函数域 $K(X)/k$ 分类，一般吹胀 $\operatorname{Bl}_Z X = \underline{\operatorname{Proj}}_X \bigoplus \mathcal{I}^d$ 支撑特征 $0$ 的 Hironaka 奇点消解与高维极小模型纲领（Mori 锥定理）；环面簇 $X_\Sigma$ 则将光滑、真性、类群与吹胀完全编码为扇 $\Sigma$ 的组合结构。
> - **跨章接口**：素谱的拓扑与维数依赖第 9 章，Bézout 定理用到第 10 章的正则序列；$\operatorname{Spec}$ 对偶与 Stone 对偶、Gelfand 对偶并列（第 4.3 节，卷三第 13 章）；米田引理、层的粘合与纤维化分别见卷一第 4、11、16 章；${\mathcal{O}}(n)$、Hilbert 多项式与除子将在第 12 章由层上同调、Serre 对偶与 Riemann–Roch 重新解释；全纯线丛与吹胀的应用见卷五第 18 章。

## 本章习题

1. **11.1** **[基础]**
    设 $A = A_1 \times A_2$，$e_1 = (1, 0)$，$e_2 = (0, 1)$。(a) 证明 $\operatorname{Spec} A = D(e_1) \sqcup D(e_2)$，且开子概形 $D(e_i)$ 同构于 $\operatorname{Spec} A_i$。(b) 反之，设 $\operatorname{Spec} R = V(I) \sqcup V(J)$，$V(I), V(J)$ 非空。证明存在 $a \in I$、$b \in J$ 使 $a + b = 1$ 且 $ab$ 幂零，并由此构造 $R$ 的非平凡幂等元。
2. **11.2** **[基础]**
    设 $\varphi : S = k[x_0, x_1, x_2, x_3] \to k[s, t]$，$x_i \mapsto s^{3-i}t^i$，$I = \operatorname{ker} \varphi$，$C = \operatorname{Proj}(S/I) \subseteq {\mathbb{P}}^3_k$（扭三次曲线）。(a) 证明 $(S/I)_m \cong k[s,t]_{3m}$，从而 $P_{S/I}(m) = 3m + 1$，并读出 $\dim C$ 与 $\deg C$。(b) 验证 $x_0x_2 - x_1^2$、$x_1x_3 - x_2^2$、$x_0x_3 - x_1x_2$ 属于 $I$，并说明它们构成 $I_2$ 的一组基。
3. **11.3** **[进阶]**
    设 $n \ge 1$，$g \in k[x_0, \dots, x_n]$ 为 $d$ 次不可约齐次多项式，$Y = V_+(g) \subseteq {\mathbb{P}}^n_k$，$U = {\mathbb{P}}^n_k \setminus Y$。(a) 证明 $\operatorname{Cl} U \cong {\mathbb{Z}}/d{\mathbb{Z}}$。(b) 取 $k = {\mathbb{R}}$，$n = 1$，$Y = V_+(x_0^2 + x_1^2)$，证明 $U \cong \operatorname{Spec} {\mathbb{R}}[u, v]/(u^2 + v^2 - 1)$（提示：考虑 $(x_0^2 - x_1^2)/(x_0^2 + x_1^2)$ 与 $2x_0x_1/(x_0^2 + x_1^2)$），从而这个 Dedekind 整环的理想类群为 ${\mathbb{Z}}/2$，它不是唯一分解整环。
4. **11.4** **[进阶]**
    设 $k$ 代数闭，$C = V_+(y^2 z - x^3) \subseteq {\mathbb{P}}^2_k$。(a) 求 $C$ 与直线 $V_+(y)$、$V_+(x)$ 的全部交点与相交重数，验证 Bézout 定理。(b) 在 $\pi : \operatorname{Bl}_0 {\mathbb{A}}^2_k \to {\mathbb{A}}^2_k$ 中求仿射曲线 $y^2 = x^3$ 的全变换与严格变换 $\widetilde C$，证明 $\widetilde C \cong {\mathbb{A}}^1_k$，$\widetilde C$ 与 $E$ 只交于一点，且在相应坐标卡 ${\mathbb{A}}^2$ 中该点处 $\widetilde C$ 与 $E$ 的相交重数为 $2$。
5. **11.5** **[挑战]**
    设 $n \ge 2$，$A = k[x, y, z]/(xy - z^n)$，$X = \operatorname{Spec} A$，$L = V(x, z)$。可承认 $A$ 是 Noether 正规整环。(a) 证明 $A \cong k[s^n, t^n, st] \subseteq k[s, t]$，且 $A_x \cong k[x^{\pm 1}, z]$。(b) 证明 $V(x) = L$，$v_L(z) = 1$，$v_L(x) = n$，并推出 $\operatorname{Cl} X$ 由 $[L]$ 生成且 $n[L] = 0$。(c) 设 $0 < m < n$ 且 $mL = \operatorname{div}(f)$。证明 $f \in A$，且在 $k[s,t]$ 中 $f = c\,s^m$（$c \in k^\times$），再由 $A$ 中单项式 $s^a t^b$ 满足 $a \equiv b \pmod n$ 导出矛盾。从而 $\operatorname{Cl} X \cong {\mathbb{Z}}/n{\mathbb{Z}}$。（提示：$k[s,t]$ 中素元 $s$ 给出的离散赋值限制到 $\operatorname{Frac} A$ 上，其赋值环包含 $A_{{\mathfrak{p}}}$，${\mathfrak{p}} = (x, z)$，且 $z=st$ 的赋值为 $1$，因而这个赋值就是 $v_L$；若 $f$ 在 $k[s,t]$ 中有与 $s$ 不相伴的不可约因子 $g$，则 $(g) \cap A$ 是含 $f$ 的非零素理想，它包含 $(f)$ 的某个极小素理想。）
6. **11.6** **[编程]**
    编写 SymPy 脚本：(a) 对一般 $2 \times 5$ 符号矩阵的 $10$ 个 Plücker 坐标，验证 $5$ 个关系 $p_{ij}p_{kl} - p_{ik}p_{jl} + p_{il}p_{jk} = 0$（$i < j < k < l$）恒成立；(b) 对 $m = 0, 1, 2, 3$，计算全部 $m$ 次 Plücker 单项式（作为矩阵元素的多项式）所张空间的维数 $h(m)$，即 $\operatorname{Gr}(2,5)$ 齐次坐标环的 $m$ 次部分的维数，与 $\frac{1}{144}(m+1)(m+2)^2(m+3)^2(m+4)$ 比较。假定此式对一切 $m$ 成立，由定理 11.16 读出 $\dim \operatorname{Gr}(2,5)$ 与 $\deg \operatorname{Gr}(2,5)$，并与命题 11.22 给出的维数 $r(n-r)$ 对照。
