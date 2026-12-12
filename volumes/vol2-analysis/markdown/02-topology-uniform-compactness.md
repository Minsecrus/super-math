# 第 2 章 点集拓扑、一致空间与紧致性理论

> [!TIP] 为什么分析学家不能只停留在度量空间与序列？
> 在 $\mathbb{R}^n$ 中，距离 $d(x,y) = \|x - y\|_2$ 足以刻画收敛与连续。然而进入无穷维函数空间后，会出现两个本质变化：第一，第 11 章将遇到的**弱拓扑**、**弱$^*$ 拓扑**以及 $[0,1]$ 上的**逐点收敛拓扑**均**不可度量化**——在这些空间中，仅靠自然数指标的序列无法完全刻画闭包与连续性，需要引入**网**（nets）与**滤子**（filters）。第二，“一致连续”与“Cauchy 完备性”并非纯拓扑性质（例如开区间 $(0,1)$ 与实直线 $\mathbb{R}$ 同胚，但前者不完备而后者完备），因此需要 André Weil 引入的**一致空间**。
>
>   在各类拓扑性质中，对分析学最为关键的是**紧致性**与**完备性**：Tychonoff 定理（乘积紧性）、Baire 纲定理（完备空间不可分解为可数个无处稠密集之并）、Arzelà–Ascoli 定理（函数族相对紧判准）与 Stone–Weierstrass 定理（函数代数稠密逼近）构成了现代分析的四个核心结构定理。

## 2.1 拓扑空间、网与滤子收敛及一致空间

设 $X$ 为集合，子集族 $\tau \subseteq \mathcal{P}(X)$ 构成 $X$ 上的**拓扑**，若 $\emptyset, X \in \tau$ 且 $\tau$ 对任意并与有限交封闭。开集之补为闭集；点 $x$ 的邻域系 $\mathcal{N}(x)$ 由所有包含含 $x$ 开集的子集构成。任给映射族 $\{f_i : X \to Y_i\}_{i\in I}$，使所有 $f_i$ 连续的最粗拓扑称为**初拓扑**（特别地给出子空间拓扑与乘积拓扑 $\prod_{i\in I} X_i$，其基本开集仅在*有限多个*坐标上真限制于开集）。

### 2.1.1 超越序列：网与滤子收敛

> [!NOTE] 定义 2.1（有向集、网与滤子）
> 1. 非空预序集 $(D, \preceq)$ 称为**有向集**（directed set），若任意 $\alpha, \beta \in D$ 均有公共上界 $\gamma \in D$（$\alpha, \beta \preceq \gamma$）。映射 $x_\bullet : D \to X$ 称为 $X$ 中的**网**（net）。称网 $(x_\alpha)_{\alpha \in D}$ **收敛**于 $x \in X$（记 $x_\alpha \to x$），若对 $x$ 的任意邻域 $U$，存在 $\alpha_0 \in D$ 使 $\alpha \succeq \alpha_0 \Rightarrow x_\alpha \in U$。
> 2. $X$ 上的非空子集族 $\mathcal{F} \subseteq \mathcal{P}(X)$ 称为**滤子**（filter），若：(i) $\emptyset \notin \mathcal{F}$；(ii) $A, B \in \mathcal{F} \Rightarrow A \cap B \in \mathcal{F}$；(iii) $A \in \mathcal{F},\, A \subseteq B \Rightarrow B \in \mathcal{F}$。包含关系下的极大滤子称为**超滤子**（ultrafilter）。称滤子 $\mathcal{F}$ 收敛于 $x$（记 $\mathcal{F} \to x$），若 $\mathcal{N}(x) \subseteq \mathcal{F}$。

滤子与网互为对偶翻译：每个网 $(x_\alpha)$ 诱导尾滤子 $\mathcal{F} = \{A \subseteq X \mid \exists \alpha_0,\, \forall \alpha \succeq \alpha_0,\, x_\alpha \in A\}$，而每个滤子 $\mathcal{F}$ 在按反向包含排序的有向集 $D_{\mathcal{F}} = \{(x, F) \mid x \in F \in \mathcal{F}\}$ 上诱导典范网。

> [!IMPORTANT] 命题 2.2（网与滤子对拓扑的完全刻画）
> 设 $X, Y$ 为拓扑空间，$A \subseteq X$，$f : X \to Y$。则：
>
> 1. $x \in \overline{A}$ 当且仅当存在 $A$ 中的网 $(x_\alpha)$ 满足 $x_\alpha \to x$（等价于存在含 $A$ 的滤子收敛于 $x$）；
> 2. $f$ 在 $x$ 处连续，当且仅当对 $X$ 中任意收敛于 $x$ 的网 $(x_\alpha)$ 均有 $f(x_\alpha) \to f(x)$；
> 3. $X$ 是 Hausdorff 空间（$T_2$），当且仅当 $X$ 中每个网（或滤子）至多有一个极限。

**证明.** (1) 若 $x \in \overline{A}$，把邻域系 $\mathcal{N}(x)$ 按反向包含（$U \preceq V \iff V \subseteq U$）设为有向集（任意 $U, V \in \mathcal{N}(x)$ 有公共上界 $U \cap V$）。因 $x \in \overline{A}$，每个 $U \in \mathcal{N}(x)$ 与 $A$ 交非空，用选择公理各选一点 $x_U \in U \cap A$，立得 $x_U \to x$。反之若 $A$ 中网 $x_\alpha \to x$，则 $x$ 的每邻域含某 $x_\alpha \in A$，故 $x \in \overline{A}$。

  (2) 若 $f$ 连续，对 $f(x)$ 的邻域 $V$，$f^{-1}(V)$ 是 $x$ 的邻域，故 $x_\alpha$ 终落入 $f^{-1}(V)$ 即 $f(x_\alpha) \in V$。反之若 $f$ 在 $x$ 不连续，存在 $f(x)$ 的邻域 $V$ 使对一切 $U \in \mathcal{N}(x)$ 均有 $x_U \in U$ 满足 $f(x_U) \notin V$；于是网 $x_U \to x$ 但 $f(x_U) \not\to f(x)$。

  (3) 若 $X$ 是 Hausdorff 的且 $x_\alpha \to x,\, x_\alpha \to y$，若 $x \neq y$ 则取不相交邻域 $U \ni x, V \ni y$，由有向性取 $\gamma \succeq \alpha_0, \beta_0$ 得 $x_\gamma \in U \cap V = \emptyset$，矛盾。反之若 $X$ 非 Hausdorff，存在 $x \neq y$ 使任意 $U \in \mathcal{N}(x), V \in \mathcal{N}(y)$ 均有 $U \cap V \neq \emptyset$，则 $\{U \cap V\}$ 生成一个同时收敛于 $x$ 与 $y$ 的滤子。 $\blacksquare$

#### 例 2.3（不可度量化乘积空间中序列的局限）

  考察函数空间 $X = \{0, 1\}^{[0, 1]}$ 赋予逐点收敛（乘积）拓扑。令子集
  
$$
A \coloneqq \bigl\{f : [0, 1] \to \{0, 1\} \;\big|\; \{t \in [0, 1] \mid f(t) = 1\} \text{ 为有限集}\bigr\}.
$$

  常函数 $\mathbf{1} \in X$ 属于闭包 $\overline{A}$：事实上，$\mathbf{1}$ 的任意基本邻域仅约束有限点集 $F \subset [0, 1]$ 上的取值，而指示函数 $\mathbf{1}_F \in A$ 恰落入该邻域中（按有限子集包含排序的网 $(\mathbf{1}_F)_{F \subset\subset [0,1]}$ 逐点收敛于 $\mathbf{1}$）。然而**没有任何序列 $(f_n)_{n\ge 1} \subseteq A$ 能逐点收敛于 $\mathbf{1}$**。因为 $S = \bigcup_{n=1}^\infty \{t \mid f_n(t) = 1\}$ 是可数个有限集之并，必为可数集；由于 $[0, 1]$ 不可数，任取 $t_0 \in [0, 1] \setminus S$，即有 $f_n(t_0) = 0 \not\to 1$。

### 2.1.2 连通性、道路连通性与商拓扑

与初拓扑对偶地，给定满射 $q : X \to Y$（典型情形为模去等价关系 $\sim$ 的自然投射 $q : X \to X/\!\sim$），使 $q$ 连续的**最细**拓扑称为**商拓扑**（quotient topology），其中 $V \subseteq Y$ 开当且仅当 $q^{-1}(V)$ 在 $X$ 中开。同时，刻画空间“不可拆分性”与“弧线可达性”的两个基本拓扑不变量如下：

> [!NOTE] 定义 2.4（连通性、道路连通性与商空间）
> 设 $X$ 为拓扑空间。
>
> 1. **连通性**（connectedness）：称 $X$ 是**连通的**，若不存在非空不相交开集 $U, V \subseteq X$ 满足 $X = U \cup V$（等价地，既开又闭的子集只有 $\emptyset$ 与 $X$，或任意连续映射 $f : X \to \{0, 1\}$ 必为常值）。$X$ 的极大连通子集称为**连通分支**（connected components），它们构成 $X$ 的闭分划。
> 2. **道路连通性**（path-connectedness）：称 $X$ 是**道路连通的**，若对任意 $x, y \in X$ 存在连续道路 $\gamma : [0, 1] \to X$ 使 $\gamma(0) = x$ 且 $\gamma(1) = y$。
> 3. **商拓扑泛性质**：设 $q : X \to Y$ 为商映射（满射且 $V$ 开 $\iff q^{-1}(V)$ 开）。对任意拓扑空间 $Z$，映射 $g : Y \to Z$ 连续，当且仅当复合 $g \circ q : X \to Z$ 连续。

> [!IMPORTANT] 命题 2.5（连通性与商空间的基本性质）
> 1. **连续像与闭包**：若 $f : X \to Y$ 连续且 $X$ 连通（或道路连通），则 $f(X)$ 连通（或道路连通）；若 $A \subseteq X$ 连通且 $A \subseteq B \subseteq \overline{A}$，则 $B$ 亦连通。
> 2. **道路连通蕴含连通，但逆不成立**：任意道路连通空间必连通；但在 $\mathbb{R}^2$ 中，拓扑学家正弦曲线闭包 $S \coloneqq \{(x, \sin(1/x)) \mid x \in (0, 1]\} \cup (\{0\} \times [-1, 1])$ 连通（因是连通曲线之闭包）却非道路连通。
> 3. **常见商构造**：环面 $\mathbb{T}^n = \mathbb{R}^n / \mathbb{Z}^n$、实射影空间 $\mathbb{R} P^n = S^n / \{x \sim -x\}$ 及球面 $S^n \cong \overline{\mathbb{B}}^n / \partial\overline{\mathbb{B}}^n$ 皆为商空间。须留意商映射一般**不保持 Hausdorff 性**（如将 $\mathbb{R}$ 模去子集 $(0, 1)$ 的等价关系，或在两条实直线粘合除原点外的点所得“双原点直线”）；当 $X$ 紧 Hausdorff 且等价关系在 $X \times X$ 中闭时，$X/\!\sim$ 必为紧 Hausdorff 空间。

**证明.** (1) 若 $f(X) = (U \cap f(X)) \sqcup (V \cap f(X))$ 为非空不交开分划，则 $f^{-1}(U), f^{-1}(V)$ 给出 $X$ 的非平凡开分划，矛盾。若 $A \subseteq B \subseteq \overline{A}$ 且 $g : B \to \{0, 1\}$ 连续，因 $A$ 连通故 $g|_A \equiv c$ 恒常，由 $A$ 在 $B$ 中稠密与 $\{0, 1\}$ 离散得 $g \equiv c$。
  (2) 若 $X$ 道路连通且 $g : X \to \{0, 1\}$ 连续，对任意 $x, y \in X$ 取连续道路 $\gamma : [0, 1] \to X$ 连接 $x, y$，由 $[0, 1]$ 连通（第 1 章定理 1.8）知 $g \circ \gamma$ 恒常，故 $g(x) = g(y)$。对拓扑学家正弦曲线 $S$，若存在连续道路 $\gamma(t) = (x(t), y(t))$ 从 $(0, 0)$ 连至 $(1, \sin 1)$，记 $t_0 \coloneqq \sup\{t \in [0, 1] \mid x(t) = 0\} < 1$，则对任意 $\delta > 0$，$x([t_0, t_0+\delta])$ 包含某区间 $(0, \eta)$，迫使 $y(t) = \sin(1/x(t))$ 在 $t_0^+$ 附近在 $[-1, 1]$ 间无限振荡，违背 $\gamma$ 在 $t_0$ 处的连续性。
  (3) 紧 Hausdorff 空间上的闭等价关系导出紧闭映射，从而分离商点并保持 Hausdorff 性（详见卷四·第 9 章覆叠与商空间构造）。 $\blacksquare$

### 2.1.3 分离公理、Urysohn 引理与 Tietze 延拓定理

要确保空间拥有足够丰富的连续实值函数（如第 4 章 Lusin 延拓与局部紧空间单位分解），需要通过分离公理衡量开集区分点与闭集的能力。

> [!NOTE] 定义 2.6（分离公理层次（$T_0$–$T_4$））
> 设 $X$ 为拓扑空间。
>
> 1. **$T_0$**（Kolmogorov）：对任意 $x \neq y$，存在开集含其一而不含另一；**$T_1$**（Fréchet）：对任意 $x \neq y$，存在含 $x$ 不含 $y$ 的开集（等价于一切单点集 $\{x\}$ 皆闭）。
> 2. **$T_2$**（Hausdorff）：任意两点 $x \neq y$ 均有不相交开邻域 $U \ni x,\, V \ni y$。
> 3. **正则与 $T_3$**：称 $X$ 为**正则空间**（regular），若任意闭集 $F \subseteq X$ 与点 $x \notin F$ 均有不相交开邻域 $U \ni x,\, V \supseteq F$（等价于每点 $x$ 的开邻域 $W$ 内均含闭邻域：$x \in U \subseteq \overline{U} \subseteq W$）。正则且 $T_1$ 称为 **$T_3$ 空间**。
> 4. **完全正则与 $T_{3\frac{1}{2}}$（Tychonoff）**：称 $X$ 为**完全正则空间**，若对任意闭集 $F$ 与 $x \notin F$ 存在连续函数 $f : X \to [0, 1]$ 使 $f(x) = 0$ 且 $f|_F \equiv 1$。完全正则且 $T_1$ 称为 **Tychonoff 空间**（$T_{3\frac{1}{2}}$）。
> 5. **正规与 $T_4$**：称 $X$ 为**正规空间**（normal），若任意两个不相交闭集 $A, B \subseteq X$ 均有不相交开邻域 $U \supseteq A,\, V \supseteq B$（等价于每对闭集 $A$ 与开集 $W \supseteq A$ 间均存在开集 $U$ 使 $A \subseteq U \subseteq \overline{U} \subseteq W$）。正规且 $T_1$ 称为 **$T_4$ 空间**。

在拓扑空间谱系中有严格蕴含链：

$$
\text{度量空间} \Rightarrow T_4 \Rightarrow T_{3\frac{1}{2}} \Rightarrow T_3 \Rightarrow T_2 \Rightarrow T_1 \Rightarrow T_0,
$$

其中紧 Hausdorff 空间自动为 $T_4$（对点与闭集先用 $T_2$ 与紧有限覆盖得正则，再对两闭集重复有限覆盖得正规），而一般度量空间 $(X, d)$ 对不交闭集 $A, B$ 直接构造连续函数 $f(x) = \frac{\operatorname{dist}(x, A)}{\operatorname{dist}(x, A) + \operatorname{dist}(x, B)}$ 即可分离。在无度量的抽象正规空间中，从纯开集分离构造连续函数是点集拓扑的核心定理——Urysohn 引理（它直接证明了 $T_4 \Rightarrow T_{3\frac{1}{2}}$）：

> [!IMPORTANT] 定理 2.7（Urysohn 引理）
> 设 $X$ 为正规空间（特别是任意 $T_4$ 空间），$A, B \subseteq X$ 为两个不相交闭集。则存在连续函数 $f : X \to [0, 1]$，使得 $f|_A \equiv 0$ 且 $f|_B \equiv 1$。

**证明.** 利用 $[0, 1]$ 中全体二进有理数 $D \coloneqq \{k / 2^n \mid n \ge 0,\; 0 \le k \le 2^n\}$ 构造一族嵌套开集 $\{U_r\}_{r \in D}$，满足当 $r < s$ 时总有 $\overline{U_r} \subseteq U_s$：

  **第一步（二进归纳构造）**。先令 $U_1 \coloneqq X \setminus B$，它是包含闭集 $A$ 的开集。由正规性，存在开集 $U_0$ 满足 $A \subseteq U_0 \subseteq \overline{U_0} \subseteq U_1$。假设对所有形如 $k/2^{n-1}$（$0 \le k \le 2^{n-1}$）的二进有理数已构造好满足嵌套条件 $\overline{U_r} \subseteq U_s$（$r < s$）的开集族。对每个奇数分子 $2j + 1$（$0 \le j < 2^{n-1}$），因闭集 $\overline{U_{j/2^{n-1}}}$ 含于开集 $U_{(j+1)/2^{n-1}}$，由正规性选取开集 $U_{(2j+1)/2^n}$ 使
  
$$
\begin{aligned}
\overline{U_{j/2^{n-1}}}
    &\subseteq U_{(2j+1)/2^n} \\
    &\subseteq \overline{U_{(2j+1)/2^n}}
    \subseteq U_{(j+1)/2^{n-1}}.
\end{aligned}
$$

  由此递推即得全族 $\{U_r\}_{r \in D}$，对任意 $r < s$（$r, s \in D$）皆有 $\overline{U_r} \subseteq U_s$。

  **第二步（下确界定义与边界取值）**。对每个 $x \in X$ 定义
  
$$
f(x) \coloneqq \inf\{r \in D \mid x \in U_r\} \qquad (\text{约定 } \inf\emptyset \coloneqq 1).
$$

  显然 $0 \le f(x) \le 1$。若 $x \in A \subseteq U_0$，则 $f(x) = 0$；若 $x \in B = X \setminus U_1$，由单调性对一切 $r \in D$ 均有 $x \notin U_r$，故 $f(x) = 1$。

  **第三步（检验连续性）**。只需检验 $\mathbb{R}$ 的子基开区间 $(-\infty, b)$ 与 $(a, +\infty)$ 的原像皆开：
  
- 对 $b \in (0, 1]$，由下确界定义知 $f(x) < b \iff \exists r \in D$ 使 $r < b$ 且 $x \in U_r$，故 $f^{-1}((-\infty, b)) = \bigcup_{r \in D,\, r < b} U_r$ 为开集（$b \le 0$ 时为空集，$b > 1$ 时为全空间 $X$）。
- 对 $a \in [0, 1)$，断言 $f(x) > a \iff \exists r \in D$ 使 $r > a$ 且 $x \notin \overline{U_r}$。事实上，若 $r > a$ 且 $x \notin \overline{U_r}$，则对一切 $s \le r$ 有 $x \notin U_s$，故 $f(x) \ge r > a$；反之若 $f(x) > a$，由 $D$ 在 $[0, 1]$ 中稠密，可选两个二进有理数 $a < r < s < \min(f(x), 1)$（若 $f(x) = 1$ 则取 $a < r < s < 1$），因 $s < f(x)$ 故 $x \notin U_s$，结合 $\overline{U_r} \subseteq U_s$ 立得 $x \notin \overline{U_r}$。从而 $f^{-1}((a, +\infty)) = \bigcup_{r \in D,\, r > a} (X \setminus \overline{U_r})$ 亦为开集（$a < 0$ 时为 $X$，$a \ge 1$ 时为空集）。

  因此 $f : X \to [0, 1]$ 连续。 $\blacksquare$

反复叠加 Urysohn 函数并利用几何级数的一致收敛性，即可把闭子集上的任意连续函数无损延拓至整个正规空间：

> [!IMPORTANT] 定理 2.8（Tietze 延拓定理）
> 设 $X$ 为正规空间（特别是任意 $T_4$ 空间），$A \subseteq X$ 为闭子集。
>
> 1. 若 $f : A \to [-M, M]$（$M > 0$）连续，则存在连续延拓 $F : X \to [-M, M]$ 使 $F|_A = f$。
> 2. 若 $f : A \to \mathbb{R}$ 连续（未必有界），亦存在连续延拓 $F : X \to \mathbb{R}$ 使 $F|_A = f$。

**证明.** **(1)** 经标度缩放不妨设 $M = 1$。令 $f_0 \coloneqq f$，下面归纳构造连续函数列 $g_n \in C(X)$ 与残差列 $f_n \in C(A)$（$n \ge 1$），满足 $\|g_n\|_{C(X)} \le c_n \coloneqq \frac{1}{3}(\frac{2}{3})^{n-1}$ 及 $\|f_n\|_{C(A)} \le (\frac{2}{3})^n$。设已构造至 $f_{n-1}$ 且 $|f_{n-1}| \le 3 c_n = (\frac{2}{3})^{n-1}$。在闭集 $A$ 中取两个不相交闭子集（从而亦为 $X$ 的闭集）：
  
$$
E_n^- \coloneqq \{x \in A \mid f_{n-1}(x) \le -c_n\}, \qquad
    E_n^+ \coloneqq \{x \in A \mid f_{n-1}(x) \ge c_n\}.
$$

  由 Urysohn 引理（定理 2.7）并作线性仿射变换 $[0, 1] \to [-c_n, c_n]$，存在 $g_n \in C(X, [-c_n, c_n])$ 使 $g_n|_{E_n^-} = -c_n$ 且 $g_n|_{E_n^+} = c_n$（若 $E_n^-$ 或 $E_n^+$ 为空则取常值即可）。令 $f_n \coloneqq f_{n-1} - g_n|_A$：在 $E_n^+$ 上 $0 \le f_n \le 2c_n$，在 $E_n^-$ 上 $-2c_n \le f_n \le 0$，而在 $A \setminus (E_n^- \cup E_n^+)$ 上 $|f_{n-1}| < c_n$ 且 $|g_n| \le c_n$，故同样有 $|f_n| \le 2c_n = (\frac{2}{3})^n$。

  级数 $F(x) \coloneqq \sum_{n=1}^\infty g_n(x)$ 受几何级数 $\sum_{n=1}^\infty \frac{1}{3}(\frac{2}{3})^{n-1} = 1$ 控制，从而在 $X$ 上一致收敛于连续函数 $F \in C(X, [-1, 1])$。同时在 $A$ 上，$|f(x) - \sum_{k=1}^n g_k(x)| = |f_n(x)| \le (\frac{2}{3})^n \to 0$，故 $F|_A = f$。

  **(2)** 选同胚 $\phi : \mathbb{R} \xrightarrow{\sim} (-1, 1)$（如 $\phi(t) = t/(1 + |t|)$），按 (1) 将 $\phi \circ f : A \to (-1, 1)$ 延拓为 $G \in C(X, [-1, 1])$。令闭集 $Z \coloneqq G^{-1}(\{-1, 1\})$；因 $G(A) \subseteq (-1, 1)$，有 $Z \cap A = \emptyset$。再由 Urysohn 引理取 $h \in C(X, [0, 1])$ 使 $h|_A \equiv 1$ 且 $h|_Z \equiv 0$。则 $\widetilde{G} \coloneqq h G$ 取值严格落在 $(-1, 1)$ 内且 $\widetilde{G}|_A = \phi \circ f$，从而 $F \coloneqq \phi^{-1} \circ \widetilde{G} \in C(X, \mathbb{R})$ 为所求延拓。 $\blacksquare$

### 2.1.4 一致空间与一致完备性

度量空间让我们能说“$x$ 与 $y$ 的距离小于 $\varepsilon$”且这个 $\varepsilon$ 在全空间通用；纯拓扑空间剥离了不同点邻域大小的横向比较。André Weil 的**一致空间**保留了“全空间统一邻近尺度”而无需假定可数度量基。

> [!NOTE] 定义 2.9（一致空间（Uniform Space））
> 集合 $X$ 上的一个**一致结构**（uniformity）是 $X \times X$ 上的滤子 $\mathcal{U}$（其元素称为**近邻 / entourages**），满足：
>
> 1. **自反性**：每个 $U \in \mathcal{U}$ 包含对角线 $\Delta_X = \{(x, x) \mid x \in X\}$；
> 2. **对称性**：$U \in \mathcal{U} \implies U^{-1} \coloneqq \{(y, x) \mid (x, y) \in U\} \in \mathcal{U}$；
> 3. **三角不等式抽象**：对每个 $U \in \mathcal{U}$，存在 $V \in \mathcal{U}$ 使复合 $V \circ V \coloneqq \{(x, z) \mid \exists y,\, (x,y)\in V,\; (y,z)\in V\} \subseteq U$。
>
>   $(X, \mathcal{U})$ 称为**一致空间**，它典范诱导一个拓扑：开集 $O$ 满足 $\forall x \in O,\, \exists U \in \mathcal{U},\, U[x] \coloneqq \{y \mid (x,y)\in U\} \subseteq O$。映射 $f : (X,\mathcal{U}) \to (Y,\mathcal{V})$ 称为**一致连续**，若对一切 $V \in \mathcal{V}$ 有 $(f \times f)^{-1}(V) \in \mathcal{U}$。

在一致空间中，网 $(x_\alpha)$ 称为 **Cauchy 网**，若对一切 $U \in \mathcal{U}$ 存在 $\alpha_0$ 使 $\alpha, \beta \succeq \alpha_0 \Rightarrow (x_\alpha, x_\beta) \in U$；若每 Cauchy 网收敛则称 $(X, \mathcal{U})$ **完备**。两个核心实例是：(1) 任意度量空间 $(X, d)$ 以 $U_\varepsilon = \{(x,y) \mid d(x,y) < \varepsilon\}$ 为基构成一致空间；(2) 任意交换拓扑群（特别是局部凸拓扑向量空间，如第 9 章 Schwartz 空间 $\mathcal{S}(\mathbb{R}^n)$ 与第 11 章弱拓扑）以 $U_V = \{(x, y) \mid x - y \in V\}$（$V$ 跑遍零元邻域）天然成为一致空间。而且 Hausdorff 完备一致空间构成一致空间范畴 $\mathbf{Unif}$ 的反射满子范畴，其左伴随即**一致完备化函子** $\widehat{(-)}$（呼应卷一·第 6 章反射子范畴）。

## 2.2 紧致性、Tychonoff 定理与局部紧化

紧致性是分析学中最核心的拓扑性质之一：它将无限对象化归为有限控制。

> [!IMPORTANT] 引理 2.10（超滤子判准与扩展引理）
> 设 $\mathcal{U}$ 为集合 $X$ 上的滤子。
>
> 1. $\mathcal{U}$ 是超滤子，当且仅当对任意子集 $A \subseteq X$，恰有 $A \in \mathcal{U}$ 或 $X \setminus A \in \mathcal{U}$。
> 2. （Zorn 引理）$X$ 上任意滤子 $\mathcal{F}$ 皆可扩张为某个超滤子 $\mathcal{U} \supseteq \mathcal{F}$。
> 3. 若 $\mathcal{U}$ 是 $X$ 上的超滤子且 $f : X \to Y$ 为任意映射，则推出集族 $f_*(\mathcal{U}) \coloneqq \{B \subseteq Y \mid f^{-1}(B) \in \mathcal{U}\}$ 必为 $Y$ 上的超滤子。

**证明.** (1) 若 $\mathcal{U}$ 极大且 $A \notin \mathcal{U}$，考察是否对一切 $F \in \mathcal{U}$ 均有 $F \cap A \neq \emptyset$：若是，则 $\{F \cap A\}$ 生成严格包含 $\mathcal{U}$ 的滤子，矛盾；故存在 $F \in \mathcal{U}$ 使 $F \cap A = \emptyset$，即 $F \subseteq X \setminus A$，从而 $X \setminus A \in \mathcal{U}$。反之若每个 $A$ 或其补属于 $\mathcal{U}$，任何真扩张必同时含某 $A$ 与 $X \setminus A$，迫使 $\emptyset \in \mathcal{U}'$，故极大。
  (2) 包含 $\mathcal{F}$ 的全部滤子在 $\subseteq$ 下非空，且任何滤子链之并仍不含 $\emptyset$ 并对有限交和超集封闭，由 Zorn 引理即得极大元。
  (3) 易见 $f_*(\mathcal{U})$ 为滤子；且对任意 $B \subseteq Y$，$f^{-1}(Y \setminus B) = X \setminus f^{-1}(B)$，由 (1) 知 $f^{-1}(B)$ 与其补恰有一者属 $\mathcal{U}$，故 $B$ 与 $Y \setminus B$ 恰有一者属 $f_*(\mathcal{U})$。 $\blacksquare$

> [!IMPORTANT] 命题 2.11（紧致性的四大等价刻画）
> 对任意拓扑空间 $X$，以下四条等价：
>
> 1. **有限子覆盖**：$X$ 的任意开覆盖皆有有限子覆盖；
> 2. **有限交性质**（FIP）：若闭集族 $\{K_i\}_{i \in I}$ 满足任意有限子族之交非空，则总交 $\bigcap_{i\in I} K_i \neq \emptyset$；
> 3. **超滤子收敛**：$X$ 上*每一个*超滤子都至少收敛于 $X$ 中某一点；
> 4. **子网收敛**：$X$ 中每个网都存在收敛子网。

**证明.** (i) $\Leftrightarrow$ (ii) 取补集立得。(ii) $\Rightarrow$ (iii)：设 $\mathcal{U}$ 为超滤子，则闭集族 $\{\overline{A} \mid A \in \mathcal{U}\}$ 对有限交满足 $\overline{A_1} \cap \cdots \cap \overline{A_m} \supseteq A_1 \cap \cdots \cap A_m \neq \emptyset$，由 (ii) 存在 $x \in \bigcap_{A \in \mathcal{U}} \overline{A}$。对任意 $x$ 的开邻域 $V$，若 $V \notin \mathcal{U}$，由引理 2.10(1) 知 $X \setminus V \in \mathcal{U}$，故 $x \in \overline{X \setminus V} = X \setminus V$，矛盾。因此 $\mathcal{N}(x) \subseteq \mathcal{U}$，即 $\mathcal{U} \to x$。
  (iii) $\Rightarrow$ (ii)：设闭集族 $\{K_i\}$ 具 FIP，则其有限交生成滤子 $\mathcal{F}$，由引理 2.10(2) 扩为超滤子 $\mathcal{U} \supseteq \mathcal{F}$。由 (iii) 有 $\mathcal{U} \to x$；对每个 $K_i \in \mathcal{U}$ 及任意邻域 $V \in \mathcal{N}(x) \subseteq \mathcal{U}$，有 $V \cap K_i \neq \emptyset$，故 $x \in \overline{K_i} = K_i$，即 $x \in \bigcap_i K_i$。(iii) $\Leftrightarrow$ (iv) 由网与滤子对偶转化直接得到。 $\blacksquare$

借助超滤子刻画，Tychonoff 定理的证明极为简短（这也呼应卷一·第 7–8 章的结论：紧 Hausdorff 空间范畴 $\mathbf{cHaus}$ 等价于超滤子单子 $\beta$ 的 Eilenberg–Moore 代数范畴 $\mathbf{Set}^\beta$，其中 $\beta$-代数结构映射 $\alpha : \beta X \to X$ 将每个超滤子映到其唯一极限点）。

> [!IMPORTANT] 定理 2.12（Tychonoff 乘积紧致性定理）
> 任意一族紧致拓扑空间 $\{X_i\}_{i \in I}$ 的笛卡尔乘积 $X = \prod_{i \in I} X_i$ 在乘积拓扑下必为紧致空间。

**证明.** 任取 $X$ 上的超滤子 $\mathcal{U}$。对每个指标 $i \in I$，设 $\pi_i : X \to X_i$ 为坐标投影。由引理 2.10(3)，推出族 $(\pi_i)_*(\mathcal{U})$ 是 $X_i$ 上的超滤子。因为 $X_i$ 紧致，由命题 2.11(iii) 存在极限点 $x_i \in X_i$ 使 $(\pi_i)_*(\mathcal{U}) \to x_i$（对任意 $I$ 同步选取 $x_i$ 用到选择公理）。令 $x = (x_i)_{i\in I} \in X$。对 $x$ 的任意乘积基本开邻域 $W = \bigcap_{k=1}^m \pi_{i_k}^{-1}(U_{i_k})$（其中 $U_{i_k} \in \mathcal{N}(x_{i_k})$），因 $(\pi_{i_k})_*(\mathcal{U}) \to x_{i_k}$ 故 $\pi_{i_k}^{-1}(U_{i_k}) \in \mathcal{U}$；滤子对有限交封闭，立得 $W \in \mathcal{U}$。因此 $\mathcal{U} \to x$。再由命题 2.11(iii) 知 $X$ 紧致。 $\blacksquare$

### 2.2.1 紧致性变体与 Urysohn 度量化定理

在一般拓扑空间中，以序列、可数覆盖和开覆盖表述的几种紧致性概念不再等价，厘清其边界有助于避免在无穷维弱拓扑中误用序列论证。

> [!NOTE] 定义 2.13（序列紧致、可数紧致与 Lindelöf 空间）
> 设 $X$ 为拓扑空间。
>
> 1. 称 $X$ 为**序列紧致**（sequentially compact），若 $X$ 中每个序列都有收敛子列。
> 2. 称 $X$ 为**可数紧致**（countably compact），若 $X$ 的任意*可数*开覆盖皆有有限子覆盖（等价于每个序列都有聚点）。
> 3. 称 $X$ 为 **Lindelöf 空间**（Lindelöf space），若 $X$ 的任意开覆盖皆有*可数*子覆盖。

> [!IMPORTANT] 命题 2.14（紧致性变体间的关系与度量等价性）
> 1. 对一般拓扑空间，恒有**紧致 $\iff$ 可数紧致且 Lindelöf**，以及**序列紧致 $\implies$ 可数紧致**；此外，任何第二可数空间（拥有可数拓扑基）必为 Lindelöf 空间。
> 2. 在**度量空间** $(X, d)$ 中，**紧致 $\iff$ 序列紧致 $\iff$ 可数紧致 $\iff$ 完备且完全有界**。
> 3. **非度量分离反例**：由 Tychonoff 定理，不可数立方体 $[0, 1]^{[0, 1]}$ 紧致却**非序列紧致**（取 $f_n(x)$ 为实数 $x \in [0, 1]$ 二进制展开的第 $n$ 位，对任意递增子列 $n_k$ 均可构造 $x^*$ 使 $f_{n_k}(x^*) = k \bmod 2$ 振荡不收敛）；反过来，带序拓扑的首个不可数序数空间 $[0, \omega_1)$ 序列紧致且可数紧致，却**非紧致**（亦非 Lindelöf）。

**证明.** (1) 若 $X$ 既 Lindelöf 又可数紧致，任一开覆盖先抽可数子覆盖，再抽有限子覆盖，故紧致；反之显然。若 $X$ 序列紧致，任一序列的收敛子列极限即为原序列聚点，故可数紧致。若 $\mathcal{B}$ 为可数基且 $\mathcal{U}$ 为开覆盖，对每个包含于某 $U \in \mathcal{U}$ 的基元 $B \in \mathcal{B}$ 各选一个 $U_B \in \mathcal{U}$，即得可数子覆盖。
  (2) 若度量空间可数紧致，则必完全有界（否则存在 $\varepsilon > 0$ 与满足 $d(x_m, x_n) \ge \varepsilon$ 的无穷列，无聚点）从而可分且第二可数，故 Lindelöf，由 (1) 立得紧致；紧致蕴含完备且完全有界，而对完全有界空间中的序列用二进网格抽子列结合完备性立得序列紧致。 $\blacksquare$

何时一个抽象拓扑空间可由某个度量诱导？将第二可数性、正则性与 Urysohn 引理结合，即得经典的 Urysohn 度量化定理：

> [!IMPORTANT] 定理 2.15（Urysohn 度量化定理）
> 每个第二可数且正则 Hausdorff（$T_3$）的拓扑空间 $X$ 必为正规空间（$T_4$），且**可度量化**（拓扑嵌入为 Hilbert 立方体 $[0, 1]^\mathbb{N}$ 的子空间）。

**证明.** **第一步（证 $X$ 正规）**。因 $X$ 第二可数，其任意子空间仍第二可数从而是 Lindelöf 空间（命题 2.14(1)）。设 $A, B \subseteq X$ 为不相交闭集。由正则性，对每个 $x \in A$ 取开邻域 $U_x$ 使 $\overline{U_x} \cap B = \emptyset$，由 $A$ 的 Lindelöf 性抽可数覆盖 $A \subseteq \bigcup_{n=1}^\infty U_n$；同理对 $B$ 抽可数开覆盖 $B \subseteq \bigcup_{n=1}^\infty V_n$ 使 $\overline{V_n} \cap A = \emptyset$。构造削减开集
  
$$
U'_n \coloneqq U_n \setminus \bigcup_{k=1}^{n} \overline{V_k}, \qquad
    V'_n \coloneqq V_n \setminus \bigcup_{k=1}^{n} \overline{U_k}.
$$

  令 $U \coloneqq \bigcup_{n=1}^\infty U'_n$ 与 $V \coloneqq \bigcup_{n=1}^\infty V'_n$。显然 $U, V$ 皆开且 $A \subseteq U,\, B \subseteq V$；对任意 $n, m \ge 1$，若 $n \le m$ 则 $V'_m$ 与 $\overline{U_n}$ 不交，若 $m \le n$ 则 $U'_n$ 与 $\overline{V_m}$ 不交，故 $U \cap V = \emptyset$。因此 $X$ 正规。

  **第二步（嵌入 Hilbert 立方体 $[0, 1]^\mathbb{N}$）**。取 $X$ 的可数基 $\mathcal{B}$，枚举全部满足 $\overline{B_1} \subseteq B_2$ 的有序基元对 $\{(U_n, V_n)\}_{n=1}^\infty \subseteq \mathcal{B} \times \mathcal{B}$。对每个 $n \ge 1$，闭集 $\overline{U_n}$ 与 $X \setminus V_n$ 不交，由 Urysohn 引理（定理 2.7）存在连续函数 $f_n : X \to [0, 1]$ 使 $f_n|_{\overline{U_n}} \equiv 0$ 且 $f_n|_{X \setminus V_n} \equiv 1$。在乘积空间 $[0, 1]^\mathbb{N}$ 上赋予诱导乘积拓扑的度量
  
$$
\rho\bigl((a_n), (b_n)\bigr) \coloneqq \sum_{n=1}^{\infty} 2^{-n}\,|a_n - b_n|,
$$

  并定义映射 $\Phi : X \to [0, 1]^\mathbb{N}$ 为 $\Phi(x) \coloneqq (f_n(x))_{n=1}^\infty$。因每个分量 $f_n$ 连续，$\Phi$ 连续。对任意开集 $W \subseteq X$ 与 $x \in W$，由正则性与基定义存在 $V_n, U_n \in \mathcal{B}$ 使 $x \in U_n \subseteq \overline{U_n} \subseteq V_n \subseteq W$：一方面取 $W = X \setminus \{y\}$（$y \neq x$）立得 $f_n(x) = 0 \neq 1 = f_n(y)$，故 $\Phi$ 单射；另一方面，点 $\Phi(x)$ 落入相对开集 $\{z \in \Phi(X) \mid z_n < 1\} \subseteq \Phi(V_n) \subseteq \Phi(W)$，故 $\Phi : X \to \Phi(X)$ 为开映射。综上 $\Phi$ 是到子空间 $\Phi(X)$ 的同胚，从而 $d(x, y) \coloneqq \rho(\Phi(x), \Phi(y))$ 精确诱导 $X$ 的原拓扑。 $\blacksquare$

### 2.2.2 局部紧空间的紧化：从一点紧化到 Stone–Čech 紧化

> [!NOTE] 定义 2.16（紧化、Alexandroff 一点紧化与 Stone–Čech 紧化）
> 空间 $X$ 的一个**紧化**是一个紧致 Hausdorff 空间 $Y$ 连同稠密拓扑嵌入 $\iota : X \hookrightarrow Y$。
>
> 1. **Alexandroff 一点紧化（最小紧化）**：设 $X$ 局部紧且 Hausdorff 但非紧。添加单点 $\infty \notin X$ 令 $X^* = X \cup \{\infty\}$，规定开集为 $X$ 的原开集以及形如 $(X \setminus K) \cup \{\infty\}$（$K \subseteq X$ 紧致）的集合。则 $X^*$ 为紧 Hausdorff 空间且 $X$ 在其中稠密（例如 $(\mathbb{R}^n)^* \cong S^n$）。
> 2. **Stone–Čech 紧化 $\beta X$（最大紧化）**：对任意完全正则 Hausdorff（Tychonoff）空间 $X$，存在紧致 Hausdorff 空间 $\beta X$ 与稠密嵌入 $\eta_X : X \hookrightarrow \beta X$ 满足如下**泛性质**：任意到紧 Hausdorff 空间 $K$ 的连续映射 $f : X \to K$ 均存在*唯一*连续延拓 $\tilde{f} : \beta X \to K$ 使 $\tilde{f} \circ \eta_X = f$（构造：将 $X$ 嵌入 Tychonoff 紧立方体 $[0, 1]^{C_b(X, [0,1])}$ 后取像之闭包）。

```mermaid
flowchart LR
    n0_0["X"]
    n0_1["β X"]
    n1_1["K ∈ cHaus"]
    n0_0 -->|"η_X"| n0_1
    n0_0 -->|"f"| n1_1
    n0_1 -.->|"∃! \tildef"| n1_1
```

对照卷一·第 6 章（特殊伴随函子定理 SAFT），Stone–Čech 紧化正是遗忘嵌入 $U : \mathbf{cHaus} \hookrightarrow \mathbf{Top}$ 的左伴随反射子 $\beta \dashv U$；当 $X = \mathbb{N}$（离散拓扑）时，$\beta\mathbb{N}$ 恰为 $\mathbb{N}$ 上全体超滤子的空间，其“无穷远边界” $\beta\mathbb{N} \setminus \mathbb{N}$ 包含 $2^{\mathfrak{c}}$ 个非主超滤子，在广义 Banach 极限与 Ramsey 理论中有重要应用。

## 2.3 Baire 纲定理、Arzelà–Ascoli 与 Stone–Weierstrass 定理

本节建立分析学中的三个核心结构定理，分别刻画完备空间的拓扑稠密性、函数族的相对紧性以及函数代数的逼近完备性。

### 2.3.1 Baire 纲定理与“典型连续函数处处不可微”

称拓扑空间 $X$ 中的子集 $E$ 为**无处稠密**（nowhere dense），若其闭包无内点（$\operatorname{int}(\overline{E}) = \emptyset$）；可数个无处稠密集之并称为**第一纲集**（meager / 贫集），其补集（必包含可数个稠密开集之交）称为**残差集**（residual / 泛型集）。

> [!IMPORTANT] 定理 2.17（Baire 纲定理）
> 设 $(X, d)$ 为完备度量空间（或局部紧 Hausdorff 空间）。若 $\{U_n\}_{n=1}^\infty$ 是一列稠密开集，则其交集 $\bigcap_{n=1}^\infty U_n$ 仍在 $X$ 中稠密。等价地，完备度量空间中的非空开集不可能是第一纲集。

**证明.** 任取非空开集 $W \subseteq X$，须证 $W \cap \bigcap_{n=1}^\infty U_n \neq \emptyset$。因 $U_1$ 稠密且开，$W \cap U_1$ 为非空开集，故存在 $x_1 \in W \cap U_1$ 与半径 $0 < r_1 < 1/2$ 使闭球 $\overline{B}_{r_1}(x_1) \subseteq W \cap U_1$。归纳地，已知 $\overline{B}_{r_n}(x_n) \subseteq W \cap \bigcap_{k=1}^n U_k$ 且 $r_n < 2^{-n}$，因 $U_{n+1}$ 稠密且开，开球 $B_{r_n}(x_n) \cap U_{n+1}$ 非空开，故可取 $x_{n+1}$ 与 $0 < r_{n+1} < 2^{-(n+1)}$ 使
  
$$
\overline{B}_{r_{n+1}}(x_{n+1}) \subseteq B_{r_n}(x_n) \cap U_{n+1}.
$$

  对任意 $m \ge n$，因 $x_m \in \overline{B}_{r_n}(x_n)$，有 $d(x_m, x_n) \le r_n < 2^{-n}$，故 $(x_n)$ 为 Cauchy 序列。由 $X$ 完备，存在极限 $x^* = \lim_{n\to\infty} x_n$。对每个固定的 $n$，当 $m \ge n$ 时 $x_m \in \overline{B}_{r_n}(x_n)$，闭球保极限故 $x^* \in \overline{B}_{r_n}(x_n) \subseteq W \cap U_n$。从而 $x^* \in W \cap \bigcap_{n=1}^\infty U_n$。 $\blacksquare$

> [!IMPORTANT] 推论 2.18（Baire 纲定理的两项经典应用）
> 1. **间断点集的拓扑限制**：对任意函数 $f : \mathbb{R} \to \mathbb{R}$，其连续点集必为 $G_\delta$ 集（$\bigcap_{m=1}^\infty \{x \mid \operatorname{osc}_f(x) < 1/m\}$）。因 $\mathbb{Q}$ 是可数个单点闭无处稠密集之并（第一纲集），若 $\mathbb{Q}$ 为 $G_\delta$ 集，则 $\mathbb{Q} \cap (\mathbb{R} \setminus \mathbb{Q}) = \emptyset$ 将是两个稠密 $G_\delta$ 集之交，这与 Baire 纲定理矛盾。因此**不存在在 $\mathbb{Q}$ 上连续而在 $\mathbb{R}\setminus\mathbb{Q}$ 上间断的函数**（与第 1 章 Thomae 函数形成对照）。
> 2. **Banach–Mazurkiewicz 定理**：在配备一致范数 $\|f\|_\infty = \sup_{x\in[0,1]}|f(x)|$ 的完备空间 $C([0,1])$ 中，**处处不可微函数包含一个稠密 $G_\delta$ 子集（因而是残差集）**。证明思路：记 $E_n = \{f \in C([0,1]) \mid \exists x \in [0, 1],\, \forall y \in [0, 1],\, |f(y)-f(x)| \le n|y-x|\}$。利用 $[0,1]$ 的紧致性易验证每个 $E_n$ 是闭集；且对任意 $f \in C([0,1])$ 与 $\varepsilon > 0$，先用分段线性函数 $p$ 在 $\varepsilon/2$ 内逼近 $f$，再叠加振幅不超过 $\varepsilon/2$、各段斜率绝对值严格大于 $n + \|p'\|_\infty$ 的高频锯齿波 $s$，即得 $g = p + s \notin E_n$ 且 $\|g - f\|_\infty < \varepsilon$，故 $E_n$ 无处稠密。由 Baire 纲定理，$\bigcap_{n=1}^\infty (C([0,1]) \setminus E_n)$ 是稠密 $G_\delta$ 集，其中每个函数在 $[0,1]$ 上处处不可微——因而在 Baire 纲意义下，处处不可微函数是连续函数空间的典型情形。

### 2.3.2 Arzelà–Ascoli 紧致性判准

在有限维 $\mathbb{R}^d$ 中，“闭且有界 $\Leftrightarrow$ 紧致”（Heine–Borel）。但在无穷维空间 $C([0,1])$ 中，单位闭球虽闭且有界却非紧致（例如高频振荡族 $\sin(nx)$ 无收敛子列）。要在函数空间中恢复相对紧性，必须排除高频无限振荡，这正是**等度连续性**的作用。

> [!NOTE] 定义 2.19（等度连续性与相对紧）
> 设 $(K, d)$ 为紧致度量空间，在 $C(K, \mathbb{R})$ 上赋予一致范数 $\|f\|_\infty = \sup_{x\in K}|f(x)|$，设 $\mathcal{F} \subseteq C(K, \mathbb{R})$。称 $\mathcal{F}$ 在 $K$ 上**等度连续**（equicontinuous），若对任意 $x \in K$ 与 $\varepsilon > 0$，存在*仅依赖 $x, \varepsilon$ 而与 $f \in \mathcal{F}$ 无关*的 $\delta > 0$，使得对一切 $f \in \mathcal{F}$ 与 $y \in K$，只要 $d(x, y) < \delta$ 就有 $|f(x) - f(y)| < \varepsilon$。称 $\mathcal{F}$ 在 $C(K, \mathbb{R})$ 中**相对紧（预紧）**，若其闭包 $\overline{\mathcal{F}}$ 紧致（等价于 $\mathcal{F}$ 中每个序列均有在 $C(K, \mathbb{R})$ 中一致收敛的子列）。

> [!IMPORTANT] 定理 2.20（Arzelà–Ascoli 定理）
> 设 $(K, d)$ 为紧致度量空间。函数族 $\mathcal{F} \subseteq C(K, \mathbb{R})$ 关于一致范数 $\|f\|_\infty$ 相对紧，当且仅当：
>
> 1. **逐点有界**（在紧空间加上 (ii) 后自动等价于一致有界）：对每个 $x \in K$，$\sup_{f\in\mathcal{F}}|f(x)| < \infty$；
> 2. **等度连续**：$\mathcal{F}$ 在 $K$ 上等度连续。

**证明.** **必要性（$\Rightarrow$）**：若 $\overline{\mathcal{F}}$ 紧致，则它完全有界。对任意 $\varepsilon > 0$，取有限 $\varepsilon/3$-网 $\{g_1, \dots, g_m\} \subset \mathcal{F}$。首先 $\sup_{f\in\mathcal{F}}\|f\|_\infty \le \max_j\|g_j\|_\infty + \varepsilon/3 < \infty$。其次每个 $g_j$ 在紧集 $K$ 上一致连续，故存在公共 $\delta > 0$ 使 $d(x, y) < \delta \Rightarrow \max_{1\le j\le m}|g_j(x) - g_j(y)| < \varepsilon/3$。对任意 $f \in \mathcal{F}$，选 $g_j$ 使 $\|f - g_j\|_\infty < \varepsilon/3$，则 $d(x, y) < \delta$ 时由三段三角不等式立得 $|f(x) - f(y)| < \varepsilon$，即一致等度连续。

  **充分性（$\Leftarrow$）**：先注意 $K$ 紧致度量故可分：对每个 $m \ge 1$ 取 $K$ 的有限 $1/m$-网并取并，得可数稠密子集 $S = \{q_1, q_2, \dots\} \subseteq K$。任取序列 $(f_n) \subseteq \mathcal{F}$。因 $\{f_n(q_1)\}$ 有界，由 Bolzano–Weierstrass 抽子列 $(f_{1,k})$ 使 $f_{1,k}(q_1)$ 收敛；归纳地从 $(f_{j-1,k})$ 抽子列 $(f_{j,k})$ 使 $f_{j,k}(q_j)$ 收敛。取 **Cantor 对角子列** $h_k \coloneqq f_{k,k}$，则 $(h_k)$ 在稠密集 $S$ 上逐点收敛。

  下证 $(h_k)$ 在 $C(K, \mathbb{R})$ 中一致 Cauchy。任给 $\varepsilon > 0$，由等度连续性与 $K$ 的紧致性，存在统一 $\delta > 0$ 使 $d(x,y) < \delta \Rightarrow \sup_k |h_k(x) - h_k(y)| < \varepsilon/3$。因 $S$ 稠密且 $K$ 紧，存在有限子集 $\{q_{j_1}, \dots, q_{j_M}\} \subset S$ 满足 $K = \bigcup_{r=1}^M B_\delta(q_{j_r})$。又 $(h_k)$ 在有限集 $\{q_{j_1}, \dots, q_{j_M}\}$ 上逐点收敛，故存在 $N$ 使 $k, \ell \ge N \Rightarrow \max_{1\le r\le M} |h_k(q_{j_r}) - h_\ell(q_{j_r})| < \varepsilon/3$。对任意 $x \in K$，选 $r$ 使 $d(x, q_{j_r}) < \delta$，则当 $k, \ell \ge N$ 时有
  
$$
|h_k(x) - h_\ell(x)| \le |h_k(x) - h_k(q_{j_r})| + |h_k(q_{j_r}) - h_\ell(q_{j_r})| + |h_\ell(q_{j_r}) - h_\ell(x)| < \varepsilon.
$$

  因 $C(K, \mathbb{R})$ 完备，$(h_k)$ 一致收敛，故 $\mathcal{F}$ 相对紧。 $\blacksquare$

### 2.3.3 Stone–Weierstrass 逼近定理

Weierstrass 最初用热核卷积证明了多项式在 $C([a,b])$ 中稠密；Marshall Stone 指出其本质依赖于代数与序结构，从而将其推广到任意紧致 Hausdorff 空间。

> [!IMPORTANT] 定理 2.21（实 Stone–Weierstrass 逼近定理）
> 设 $K$ 为紧致 Hausdorff 空间，$\mathcal{A} \subseteq C(K, \mathbb{R})$ 是一个实子代数（对线性组合与逐点乘法封闭），满足：
>
> 1. **含常函数**：$\mathbf{1} \in \mathcal{A}$；
> 2. **分离点**：对任意 $x \neq y \in K$，存在 $g \in \mathcal{A}$ 使 $g(x) \neq g(y)$。
>
>   则 $\mathcal{A}$ 在 $C(K, \mathbb{R})$ 中关于一致范数稠密，即 $\overline{\mathcal{A}} = C(K, \mathbb{R})$。

**证明.** 记 $\mathcal{B} \coloneqq \overline{\mathcal{A}}$，显然 $\mathcal{B}$ 仍是含常函数、分离点的闭实子代数。分三步证 $\mathcal{B} = C(K, \mathbb{R})$：

  **第一步：$\mathcal{B}$ 对绝对值与格运算 $\max, \min$ 封闭。**
  二项级数 $\sqrt{1 - u} = 1 - \sum_{n=1}^\infty c_n u^n$（$c_n > 0$ 且 $\sum_{n=1}^\infty c_n = 1$）在 $u \in [0, 1]$ 上一致收敛。对 $t \in [-1, 1]$ 令 $u = 1 - t^2$，便得到一列多项式 $p_N(t)$ 在 $[-1, 1]$ 上一致逼近 $|t|$。对任意非零 $g \in \mathcal{B}$，令 $h = g / \|g\|_\infty$，则 $p_N \circ h \in \mathcal{B}$ 一致收敛于 $|h|$，故 $|g| = \|g\|_\infty |h| \in \mathcal{B}$。进而由恒等式
  
$$
\max(f, g) = \frac{f + g + |f - g|}{2}, \qquad \min(f, g) = \frac{f + g - |f - g|}{2}
$$

  可知 $\mathcal{B}$ 对有限个函数的逐点 $\max$ 与 $\min$ 封闭。

  **第二步：任意两点的精确插值。**
  给定 $f \in C(K, \mathbb{R})$ 与任意两点 $x, y \in K$，存在 $h_{x,y} \in \mathcal{B}$ 使 $h_{x,y}(x) = f(x)$ 且 $h_{x,y}(y) = f(y)$：若 $x = y$ 取常函数 $f(x)\mathbf{1}$；若 $x \neq y$，由分离点条件取 $g \in \mathcal{A}$ 使 $g(x) \neq g(y)$，再取线性组合
  
$$
h_{x,y}(t) \coloneqq f(x) + \frac{f(y) - f(x)}{g(y) - g(x)}\bigl(g(t) - g(x)\bigr) \in \mathcal{A} \subseteq \mathcal{B}.
$$

  **第三步：紧致性双重有限拼装。**
  任给 $\varepsilon > 0$。先固定 $x \in K$：对每个 $y \in K$，开集 $U_y = \{t \in K \mid h_{x,y}(t) < f(t) + \varepsilon\}$ 包含 $y$。由 $K$ 紧致，取有限子覆盖 $U_{y_1}, \dots, U_{y_m}$，令 $u_x \coloneqq \min(h_{x,y_1}, \dots, h_{x,y_m}) \in \mathcal{B}$。则 $u_x(x) = f(x)$ 且全局满足 $u_x(t) < f(t) + \varepsilon$。现在令 $x$ 变动：开集 $V_x = \{t \in K \mid u_x(t) > f(t) - \varepsilon\}$ 包含 $x$。再由 $K$ 紧致，取有限子覆盖 $V_{x_1}, \dots, V_{x_r}$，令 $v \coloneqq \max(u_{x_1}, \dots, u_{x_r}) \in \mathcal{B}$。于是对一切 $t \in K$ 均有 $f(t) - \varepsilon < v(t) < f(t) + \varepsilon$，即 $\|v - f\|_\infty < \varepsilon$。因 $\mathcal{B}$ 闭，立得 $f \in \mathcal{B}$。 $\blacksquare$

> [!WARNING] 复数版 Stone–Weierstrass 定理的自共轭条件与圆盘代数反例
> 若将标量域换为 $\mathbb{C}$，仅要求 $\mathcal{A} \subseteq C(K, \mathbb{C})$ 含常函数且分离点**不足以**保证稠密，必须额外要求 $\mathcal{A}$ 对复共轭封闭（$f \in \mathcal{A} \Rightarrow \overline{f} \in \mathcal{A}$，此时拆分为实部与虚部即化归为实版定理）。
>
>   **经典反例**：取 $K = \overline{\mathbb{D}} = \{z \in \mathbb{C} \mid |z| \le 1\}$，$\mathcal{A}$ 为所有复多项式 $p(z) = \sum_{k=0}^n c_k z^k$ 构成的代数。它显然含常函数且 $z$ 分离点，但连续函数 $f(z) = \bar{z}$ **无法被复多项式在 $\overline{\mathbb{D}}$ 上一致逼近**。事实上，对任意复多项式 $p(z)$，沿单位圆周的积分满足 $\oint_{|z|=1} p(z)\,\mathrm{d} z = 0$，然而 $\oint_{|z|=1} \bar{z}\,\mathrm{d} z = \int_0^{2\pi} e^{-i\theta} i e^{i\theta}\,\mathrm{d}\theta = 2\pi i$，故必然有 $\|p - \bar{z}\|_\infty \ge 1$（这一现象也是第 7 章全纯刚性与第 13 章 $C^*$-代数对合公理的起点）。

## 2.4 数值镜像：等度连续失效与多项式逼近误差对照

——

#### 数值与代码镜像：Python / NumPy：Arzelà–Ascoli 失效振荡族与 Bernstein/Chebyshev 逼近

下方脚本用数值实验直观呈现本章两项核心定理的边界：(1) 验证有界族 $f_n(x) = \sin(2^n \pi x)$ 的任意两项在 $C([0,1])$ 中的一致距离均保持正下界，且固定步长 $\delta$ 下的连续模随 $n$ 显著增大；(2) 用 Bernstein 多项式（构造性 Weierstrass 逼近）与 Chebyshev 节点插值逼近非光滑函数 $f(x) = |x - 0.5|$，并与等距节点的 Runge 振荡现象做对比。

```python
import numpy as np
from math import comb

def demo_equicontinuity_failure() -> None:
    x = np.linspace(0.0, 1.0, 4001)
    # 有界但非等度连续族: f_n(x) = sin(2^n * pi * x)
    # 对任意 m < n, 选点使 2^m*x 为整数而 2^n*x 为半整数附近, 距离不趋于 0
    funcs = [np.sin((2 ** n) * np.pi * x) for n in range(1, 8)]
    min_pair_dist = min(
        np.max(np.abs(funcs[i] - funcs[j]))
        for i in range(len(funcs))
        for j in range(i + 1, len(funcs))
    )
    print(f"Min pairwise sup-dist among sin(2^n pi x): {min_pair_dist:.4f}")
    # 监测固定步长 delta=0.01 下的最大振幅 osc(f_n, delta)
    step = 40  # 对应 delta = 40 / 4000 = 0.01
    for n, f in enumerate(funcs, start=1):
        mod_cont = np.max(np.abs(f[step:] - f[:-step]))
        print(f"  n={n} (freq=2^{n}): modulus(delta=0.01) = {mod_cont:.4f}")

def bernstein_approx(f, n: int, xs: np.ndarray) -> np.ndarray:
    """n 阶 Bernstein 多项式: 保证对一切 C([0,1]) 一致收敛."""
    vals = np.zeros_like(xs)
    for k in range(n + 1):
        basis = comb(n, k) * (xs ** k) * ((1.0 - xs) ** (n - k))
        vals += f(k / n) * basis
    return vals

def barycentric_interp(nodes: np.ndarray, y: np.ndarray, xs: np.ndarray) -> np.ndarray:
    """稳定重心拉格朗日插值 (用于 Chebyshev 与等距节点对比)."""
    n = len(nodes)
    w = np.ones(n)
    for j in range(n):
        diff = nodes[j] - np.delete(nodes, j)
        w[j] = 1.0 / np.prod(diff)
    out = np.empty_like(xs)
    for idx, t in enumerate(xs):
        d = t - nodes
        hit = np.where(np.abs(d) < 1e-14)[0]
        if len(hit) > 0:
            out[idx] = y[hit[0]]
        else:
            terms = w / d
            out[idx] = np.sum(terms * y) / np.sum(terms)
    return out

if __name__ == "__main__":
    demo_equicontinuity_failure()
    xs = np.linspace(0.0, 1.0, 1001)
    target = lambda t: np.abs(t - 0.5)
    y_true = target(xs)
    print("Approximation errors for f(x) = |x - 0.5| on [0, 1]:")
    for n in [10, 20, 40]:
        err_b = np.max(np.abs(bernstein_approx(target, n, xs) - y_true))
        # Chebyshev 节点映射到 [0, 1]
        k = np.arange(n + 1)
        cheb = 0.5 * (1.0 + np.cos(k * np.pi / n))
        err_c = np.max(np.abs(barycentric_interp(cheb, target(cheb), xs) - y_true))
        equi = np.linspace(0.0, 1.0, n + 1)
        err_e = np.max(np.abs(barycentric_interp(equi, target(equi), xs) - y_true))
        print(f"  n={n:2d}: Bernstein={err_b:.4f}, Cheb={err_c:.4f}, Equi={err_e:.2e}")
```

  **现象解读**：二进高频族 $\sin(2^n\pi x)$ 任意两项间一致距离均大于 $1.0$，直观印证 Arzelà–Ascoli 中“无等度连续则无紧性”；而在逼近尖角函数 $|x - 0.5|$ 时，Bernstein 多项式稳健但以 $O(n^{-1/2})$ 缓慢收敛，Chebyshev 插值稳健且快得多（$O(n^{-1})$），而等距节点多项式插值在 $n=40$ 时误差呈指数级增长（Runge 现象，其根源将在第 11 章用一致有界性原理严格证明）。

——

> [!NOTE] 多维视角贯通：紧致性与完备性
> - **范畴与代数视角（卷一·第 6–8 章）**：Stone–Čech 紧化 $\beta \dashv U$ 是左伴随反射子，而 $\mathbf{cHaus} \simeq \mathbf{Set}^\beta$ 揭示了紧 Hausdorff 空间正是“为每个超滤子赋予唯一极限”的无穷元代数，Tychonoff 定理实质上就是代数范畴中遗忘函子创造乘积（RAPL）的直接体现。
> - **拓扑与反例视角**：非可数乘积 $\{0,1\}^{[0,1]}$ 迫使我们从序列推广至网与滤子；复多项式无法逼近 $\bar{z}$ 准确指明了自共轭闭性在复分析与 $C^*$-代数中的核心地位。
> - **分析工具视角**：Baire 纲定理把“稠密”强化为“残差集”，Arzelà–Ascoli 给出函数空间紧性的可检验判准（直接通向第 3 章 Schauder 不动点与第 15 章 Rellich–Kondrachov 紧嵌入），Stone–Weierstrass 则提供了从简单代数生成全连续函数空间的一般性稠密逼近工具。

## 本章习题

1. **2.1** **[基础]**
    设 $f : X \to Y$ 是从紧致空间 $X$ 到 Hausdorff 空间 $Y$ 的连续双射。证明 $f$ 必为同胚（即 $f^{-1}$ 自动连续），并举例说明若去掉“$X$ 紧致”或去掉“$Y$ 是 Hausdorff”结论如何失效。
2. **2.2** **[基础]**
    证明：**紧致度量空间必满足 Lebesgue 数引理**——对紧致度量空间 $(K, d)$ 的任意开覆盖 $\mathcal{U}$，存在常数 $\delta > 0$（称为 Lebesgue 数），使得 $K$ 中任何直径小于 $\delta$ 的子集都完全含于 $\mathcal{U}$ 的某一个成员中。
3. **2.3** **[进阶]**
    设 $(X, d)$ 为完备度量空间。利用 Baire 纲定理证明：若 $X$ 非空且不含任何孤立点（完备集），则 $X$ 必为**不可数集**（由此立得 Cantor 集 $\mathcal{C}$ 与 $\mathbb{R}$ 不可数的纯拓扑证明）。
4. **2.4** **[进阶]**
    设 $f_n \in C([0, 1], \mathbb{R})$ 满足对每个 $n \ge 1$ 均有 $\|f_n\|_\infty \le M$ 且 $f_n \in C^1([0, 1])$、$\int_0^1 |f_n'(t)|^2\,\mathrm{d} t \le C$（其中 $M, C$ 为与 $n$ 无关的常数）。利用 Cauchy–Schwarz 不等式与 Arzelà–Ascoli 定理，证明 $(f_n)$ 必有在 $[0, 1]$ 上一致收敛的子列（这是一维 Sobolev 紧嵌入 $H^1(0,1) \hookrightarrow C([0,1])$ 的前奏）。
5. **2.5** **[挑战]**
    (a) 利用复数版 Stone–Weierstrass 定理证明：三角多项式代数 $\operatorname{span}_{\mathbb{C}}\{e^{2\pi i k x} \mid k \in \mathbb{Z}\}$ 在连续 $1$-周期函数空间 $C(\mathbb{T}, \mathbb{C})$（$\mathbb{T} = \mathbb{R}/\mathbb{Z}$）中关于一致范数稠密。
    (b) 进一步证明：若 $f \in C([0, 1], \mathbb{R})$ 满足对一切 $n \in \mathbb{N}$ 均有 $\int_0^1 x^n f(x)\,\mathrm{d} x = 0$，则 $f \equiv 0$（Hausdorff 矩问题唯一性）。
6. **2.6** **[编程]**
    编写 Python 脚本，利用第 2.4 节的框架：(a) 验证在 $[0, 1]$ 上用 $n$ 阶 Bernstein 多项式逼近 $C^2$ 函数 $g(x) = \sin(\pi x)$ 时的最大误差随 $n$ 以 $O(n^{-1})$ 衰减（对照 $|x-0.5|$ 的 $O(n^{-1/2})$，契合 Voronovskaya 渐近定理）；(b) 对积分算子 $(Tf)(x) = \int_0^1 e^{-|x-y|} f(y)\,\mathrm{d} y$，随机生成 50 个 $\|f_k\|_\infty \le 1$ 的粗糙阶梯函数，数值检验像集 $\{Tf_k\}$ 的一致 Lipschitz 常数，直观演示紧积分算子如何将有界非等度连续族映射为满足 Arzelà–Ascoli 条件的相对紧族。
