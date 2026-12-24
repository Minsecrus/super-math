# 第 7 章 度量几何、Gromov–Hausdorff 收敛与综合曲率

> [!TIP] 把曲率从微分算子解放为三角形与最优传输
> 第 4–6 章将曲率刻画为 Levi-Civita 联络的二阶微分不变量。然而，当把视野投向本书的四个核心试水标本时，光滑微分框架的边界立刻显现：单位球面 $S^2$ 上任何测地三角形都比欧氏平面中的同边长三角形“更胖”；平坦环面 $T^2$ 局部满足欧氏三角形恒等式，但大三角形会因非平凡环路而绕转；实射影空间 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$ 作为等距商继承了曲率下界 $+1$；而令平坦环面 $S^1_1 \times S^1_\varepsilon$ 的细半径 $\varepsilon \to 0^+$，流形将塌缩为一维圆周 $S^1_1$，维数发生跃降。更一般地，一列满足一致 Ricci 曲率下界的 Riemann 流形在度量极限下可能退化为不再光滑的奇异空间，Christoffel 符号与曲率张量无从谈起。
>
> 本章建立两套完全不依赖光滑坐标的“综合曲率”语言：其一是以常曲率模型平面 $M^2_k$ 中的比较三角形定义曲率上界 $\mathrm{CAT}(k)$ 与曲率下界 $\mathrm{CBB}(k)$ 的 Alexandrov 比较几何；其二是借助 Gromov–Hausdorff 距离度量“所有紧度量空间组成的空间”并建立预紧性；其三是以 2-Wasserstein 最优传输与熵泛函的位移凸性定义综合 Ricci 曲率界 $\mathrm{CD}(K,N)$，使 Bishop–Gromov 体积比较与 Bonnet–Myers 直径界在非光滑度量测度空间上得以延续。

## 7.1 长度空间、测地空间与 Alexandrov / $\mathrm{CAT}(k)$ 比较几何

在一般度量空间 $(X, d)$ 中，连续曲线 $\gamma\colon [a,b] \to X$ 的**长度**定义为对所有分划 $a = t_0 < t_1 < \dots < t_m = b$ 取上确界：

$$
\operatorname{Length}(\gamma)
\coloneqq \sup_{a=t_0<\dots<t_m=b}
   \sum_{i=1}^m d\bigl(\gamma(t_{i-1}), \gamma(t_i)\bigr)
   \in [0, +\infty]. \tag{7.1}
$$

若 $\operatorname{Length}(\gamma) < \infty$，称 $\gamma$ 可求长。由三角不等式总有 $\operatorname{Length}(\gamma) \ge d(\gamma(a), \gamma(b))$，且长度泛函关于曲线一致收敛具有下半连续性。由此可定义**诱导内蕴度量** $d_L(x,y) \coloneqq \inf\{\operatorname{Length}(\gamma) : \gamma \text{ 连接 } x \text{ 与 } y\}$。

> [!NOTE] 定义 7.1（长度空间与测地空间）
> 设 $(X, d)$ 为度量空间。
>
> 1. 若对任意 $x, y \in X$ 均有 $d(x, y) = d_L(x, y)$，则称 $(X, d)$ 为**长度空间**（length space）。
> 2. 若任意两点 $x, y \in X$ 均可由一条长度恰等于 $d(x, y)$ 的曲线（按弧长或常速参数化，记作 $[xy]$，称为**极小测地线**）连接，则称 $(X, d)$ 为**测地空间**（geodesic space）。若仅要求 $d(x,y) < D$ 的点对有极小测地线，则称 $D$-测地空间。
> 3. 若 $(X, d)$ 中每个有界闭集都紧，则称 $(X, d)$ 为**固有度量空间**（proper metric space）。

光滑情形的 Hopf–Rinow 定理（第 5.3 节）在一般局部紧长度空间中依然成立。

> [!IMPORTANT] 定理 7.2（Hopf–Rinow–Cohn-Vossen 定理）
> 设 $(X, d)$ 为局部紧的长度空间，则下列条件等价：
>
> 1. $(X, d)$ 是完备的；
> 2. $(X, d)$ 是固有的（即所有闭球 $\bar{B}(p, r)$ 均紧）。
>
> 而且当上述任一条件满足时，$(X, d)$ 是测地空间。

**证明.** $(2) \Rightarrow (1) $ 显然：任何 Cauchy 列必有界，故落入某个紧闭球内，从而含收敛子列并整体收敛。

$(1) \Rightarrow (2) $：固定 $p \in X$，考察集合 $I \coloneqq \{r > 0 : \bar{B}(p, r) \text{ 紧}\}$。由局部紧性知 $I$ 非空；若 $r_0 \coloneqq \sup I < \infty$，先证 $\bar{B}(p, r_0)$ 紧。任取 $r_n \uparrow r_0$ 与点列 $\{x_k\} \subset \bar{B}(p, r_0)$。对任意 $\varepsilon > 0$，由于 $(X, d)$ 是长度空间，可将 $p$ 与 $x_k$ 由长度 $< r_0 + \varepsilon/3$ 的曲线相连并在曲线上取点 $y_k \in \bar{B}(p, r_0 - \varepsilon/3)$ 使 $d(x_k, y_k) < 2\varepsilon/3$。因 $\bar{B}(p, r_0 - \varepsilon/3)$ 紧，它可被有限个半径 $\varepsilon/3$ 的球覆盖，从而 $\bar{B}(p, r_0)$ 可被有限个半径 $\varepsilon$ 的球覆盖。故 $\bar{B}(p, r_0)$ 完全有界且闭，由完备性即知 $\bar{B}(p, r_0)$ 紧。再由局部紧性，紧集 $\bar{B}(p, r_0)$ 可被有限个紧邻域覆盖，从而存在 $\delta > 0$ 使 $\bar{B}(p, r_0 + \delta)$ 紧，与 $r_0 = \sup I$ 矛盾。因此 $r_0 = \infty$，所有闭球皆紧。

最后证固有长度空间必为测地空间：对任意 $x, y \in X$，取连接 $x, y$ 的常速曲线列 $\gamma_n\colon [0,1] \to X$ 使 $\operatorname{Length}(\gamma_n) \to d(x,y)$。这些曲线全体落于紧闭球 $\bar{B}(x, d(x,y)+1)$ 且具有一致 Lipschitz 常数，由 Arzelà–Ascoli 定理存在一致收敛子列 $\gamma_{n_k} \to \gamma$。由长度的下半连续性，$\operatorname{Length}(\gamma) \le \liminf \operatorname{Length}(\gamma_{n_k}) = d(x,y)$，故 $\gamma$ 为极小测地线。 $\blacksquare$

为在无微分结构时度量“曲率”，引入二维常曲率 $k \in {\mathbb{R}}$ 的单连通完备模型曲面 $M^2_k$：当 $k = 0$ 时为欧氏平面 ${\mathbb{R}}^2$；当 $k > 0$ 时为半径 $1/\sqrt{k}$ 的球面；当 $k < 0$ 时为曲率 $k$ 的双曲平面。记 $M^2_k$ 的直径为

$$
D_k \coloneqq \begin{cases}
  \pi / \sqrt{k}, & k > 0, \\
  +\infty, & k \le 0.
\end{cases}
$$

对任意满足周长 $d(p,x)+d(p,y)+d(x,y) < 2D_k$ 的三点 $p,x,y \in X$，在 $M^2_k$ 中存在差一个等距变换唯一的**比较三角形** $\tilde{\triangle}_k(pxy) = [\tilde{p}\tilde{x}\tilde{y}]$，其三边长与 $d(p,x), d(p,y), d(x,y)$ 分别相等。记顶点 $\tilde{p}$ 处的夹角为**模型角** $\tilde{\measuredangle}_k(p\,{}^x_y) \in [0,\pi]$，由 $M^2_k$ 的余弦定理唯一确定。

> [!NOTE] 定义 7.3（$\mathrm{CAT}(k)$ 空间与 Alexandrov 空间 $\mathrm{CBB}(k)$）
> 设 $k \in {\mathbb{R}}$。
>
> 1. 称 $D_k$-测地空间 $(X, d)$ 为**$\mathrm{CAT}(k)$ 空间**（曲率有上界 $\le k$），若对任意周长 $< 2D_k$ 的测地三角形 $\triangle(pxy)$ 及其边 $[xy]$ 上任意点 $z$，在比较三角形 $\tilde{\triangle}_k(pxy)$ 的对应边 $[\tilde{x}\tilde{y}]$ 上取 $\tilde{z}$ 使 $|\tilde{x}-\tilde{z}| = d(x,z)$，总满足**细瘦三角形不等式**：
>
> $$
> d(p, z) \le |\tilde{p} - \tilde{z}|_{M^2_k}. \tag{7.2}
> $$
>
>   若每一点均有 $\mathrm{CAT}(k)$ 邻域，称 $(X, d)$ 为**局部 $\mathrm{CAT}(k)$ 空间**。
> 2. 称完备长度空间 $(X, d)$ 为**曲率有下界 $\ge k$ 的 Alexandrov 空间**（记作 $\mathrm{CBB}(k)$），若当 $k > 0$ 时 $\operatorname{diam}(X) \le D_k$（以排除直线、长度大于 $2D_k$ 的圆周等一维特例，它们的模型角在大三角形上无定义而使比较条件空洞成立），且对任意四点 $p, x_1, x_2, x_3 \in X$，只要三个模型角均有定义，即满足**四点比较不等式**：
>
> $$
> \tilde{\measuredangle}_k\bigl(p\,{}^{x_1}_{x_2}\bigr)
>     + \tilde{\measuredangle}_k\bigl(p\,{}^{x_2}_{x_3}\bigr)
>     + \tilde{\measuredangle}_k\bigl(p\,{}^{x_3}_{x_1}\bigr)
>     \le 2\pi. \tag{7.3}
> $$

当 $X$ 为测地空间时，由 Alexandrov 引理可知，(7.3) 等价于**胖三角形不等式**：对任意周长 $< 2D_k$ 的测地三角形 $\triangle(pxy)$ 及边上点 $z \in [xy]$，恒有 $d(p, z) \ge |\tilde{p} - \tilde{z}|_{M^2_k}$。进一步，对自同一点 $x$ 出发的两条测地线 $[xp]$ 与 $[xy]$，令 $\bar{p}\in]xp],\,\bar{y}\in]xy]$ 趋于 $x$，模型角 $\tilde{\measuredangle}_k(x\,{}^{\bar{p}}_{\bar{y}})$ 在 $\mathrm{CAT}(k)$ 空间中关于边长单调不减，而在 $\mathrm{CBB}(k)$ 空间中单调不增，因而极限角（**Alexandrov 夹角**）$\measuredangle[x\,{}^p_y]$ 均存在，且分别满足 $\measuredangle[x\,{}^p_y] \le \tilde{\measuredangle}_k(x\,{}^p_y)$（$\mathrm{CAT}(k)$）与 $\measuredangle[x\,{}^p_y] \ge \tilde{\measuredangle}_k(x\,{}^p_y)$（$\mathrm{CBB}(k)$）。在维数 $\ge 2$ 的光滑完备 Riemann 流形上，Rauch 与 Toponogov 比较定理表明：局部 $\mathrm{CAT}(k)$ 等价于 $\operatorname{Sec} \le k$，而 $\mathrm{CBB}(k)$ 等价于 $\operatorname{Sec} \ge k$。当 $k \le 0$ 且流形单连通时，由下述 Cartan–Hadamard 定理，$\operatorname{Sec} \le k$ 还等价于整体 $\mathrm{CAT}(k)$；但 $k > 0$ 时单连通性不足以保证整体 $\mathrm{CAT}(k)$，还须单射半径 $\ge D_k$（例 7.13 的 Berger 球面单连通且 $\operatorname{Sec} \le 4$，但当 $\varepsilon < \frac{1}{2}$ 时其长度 $2\pi\varepsilon < 2D_4 = \pi$ 的闭测地纤维使之不是 $\mathrm{CAT}(4)$）。

非正曲率情形 $\mathrm{CAT}(0)$ 具有显著的全局几何刚性。

> [!IMPORTANT] 命题 7.4（$\mathrm{CAT}(0)$ 空间的凸性、测地线唯一性与可缩性）
> 设 $(X, d)$ 为 $\mathrm{CAT}(0)$ 空间，则下列结论成立：
>
> 1. **平方距离的强凸性**（Bruhat–Tits 不等式）：对任意常速测地线 $\gamma\colon [0,1]\to X$（从 $x$ 到 $y$）及任意 $p \in X$，$t \in [0,1]$，有
>
> $$
> d\bigl(p, \gamma(t)\bigr)^2
>     \le (1-t)d(p,x)^2 + t\,d(p,y)^2 - t(1-t)d(x,y)^2. \tag{7.4}
> $$
> 2. **测地线唯一性**：任意两点 $x, y \in X$ 之间存在唯一的极小测地线，且测地线关于端点连续依赖。
> 3. **距离函数凸性**：对任意两条常速测地线 $\gamma_1, \gamma_2\colon [0,1]\to X$，函数 $t \mapsto d(\gamma_1(t), \gamma_2(t))$ 在 $[0,1]$ 上是凸函数。
> 4. **整体可缩性**：$X$ 是可缩空间（从而单连通，且所有高阶同伦群平凡）。

**证明.** (1) 在欧氏平面 ${\mathbb{R}}^2$ 中取 $\tilde{\triangle}_0(pxy)$，不妨设 $\tilde{x}=0,\,\tilde{y}=v$（$|v|=d(x,y)$），$\tilde{p}=w$（$|w|=d(p,x)$，$|w-v|=d(p,y)$），对应分点为 $\tilde{z} = tv$。直接展开欧氏内积（Stewart 恒等式）：

$$
\begin{aligned}
&(1-t)|w|^2 + t|w-v|^2 - t(1-t)|v|^2 \\
  &\quad = |w|^2 - 2t\langle w, v\rangle + t^2|v|^2
   = |w - tv|^2 = |\tilde{p} - \tilde{z}|^2.
\end{aligned}
$$

结合 $\mathrm{CAT}(0)$ 条件 $d(p,\gamma(t)) \le |\tilde{p}-\tilde{z}|$ 即得 (7.4)。

(2) 设 $\gamma_1, \gamma_2\colon [0,1]\to X$ 均为连接 $x, y$ 的常速测地线，记 $L = d(x,y)$。取 $p = \gamma_2(1/2)$ 与 $t = 1/2$ 代入 (7.4)，因 $d(p,x)=d(p,y)=L/2$，得

$$
d\bigl(\gamma_2(1/2), \gamma_1(1/2)\bigr)^2
\le \frac{1}{2}\Bigl(\frac{L}{2}\Bigr)^2
  + \frac{1}{2}\Bigl(\frac{L}{2}\Bigr)^2
  - \frac{1}{4}L^2 = 0,
$$

故 $\gamma_1(1/2) = \gamma_2(1/2)$。对二进有理点归纳并由连续性即得 $\gamma_1 \equiv \gamma_2$。连续依赖性直接由下述 (3) 推出。

(3) 记 $c\colon [0,1]\to X$ 为连接 $\gamma_1(0)$ 与 $\gamma_2(1)$ 的常速测地线。先证 $t = 1/2$ 处的中点凸性：对测地三角形 $\triangle(\gamma_1(0)\gamma_2(0)\gamma_2(1))$，应用 $\mathrm{CAT}(0)$ 比较可得中位线满足 $d(\gamma_2(1/2), c(1/2)) \le \frac{1}{2}d(\gamma_1(0), \gamma_2(0))$；类似地，对三角形 $\triangle(\gamma_2(1)\gamma_1(0)\gamma_1(1))$ 有 $d(\gamma_1(1/2), c(1/2)) \le \frac{1}{2}d(\gamma_1(1), \gamma_2(1))$。由三角不等式得

$$
d\bigl(\gamma_1(1/2), \gamma_2(1/2)\bigr)
\le \frac{1}{2}d\bigl(\gamma_1(0),\gamma_2(0)\bigr)
  + \frac{1}{2}d\bigl(\gamma_1(1),\gamma_2(1)\bigr).
$$

由于中点凸的连续函数必为凸函数，(3) 得证。特别地，若 $\gamma_1(0)=\gamma_2(0)=x_0$，则 $d(\gamma_1(t),\gamma_2(t)) \le t\,d(\gamma_1(1),\gamma_2(1))$。

(4) 任取基点 $x_0 \in X$，定义映射 $H\colon X \times [0,1] \to X$，令 $H(x, t) \coloneqq \gamma_{x_0, x}(t)$ 为唯一常速测地线 $[x_0 x]$ 在时刻 $t$ 的点。由 (3) 立得

$$
d\bigl(H(x,t), H(y,s)\bigr)
\le t\,d(x,y) + |t-s|\,d(x_0, y),
$$

故 $H$ 连续，且 $H(\cdot, 1) = \mathrm{id}_X,\, H(\cdot, 0) \equiv x_0$，即 $X$ 可缩。 $\blacksquare$

光滑流形中的 Cartan–Hadamard 定理（由第 5.2 节的 Jacobi 场与共轭点理论导出，见第 5 章习题）有如下纯度量推广，它揭示了“局部曲率上界 $\le 0$”在单连通条件下可自动整体化。

> [!IMPORTANT] 定理 7.5（度量 Cartan–Hadamard 定理）
> 设 $(X, d)$ 为完备连通的局部 $\mathrm{CAT}(0)$ 长度空间，则其万有覆叠空间 $\widetilde{X}$（赋以拉回的长度度量）是整体 $\mathrm{CAT}(0)$ 空间。特别地，若 $X$ 单连通，则 $(X, d)$ 是整体 $\mathrm{CAT}(0)$ 空间且可缩。

**证明概要.** 关键在于证明：在任意完备连通的局部 $\mathrm{CAT}(0)$ 空间 $X$ 中，固定基点 $x_0$，每个同伦类 $[\alpha] \in \pi_1(X; x_0, x)$ 中存在唯一的**局部测地线**（即每点小邻域内均为极小测地线的常速曲线），且该局部测地线关于终点在覆叠拓扑下连续依赖。

步骤 1（局部测地线与 Birkhoff 缩短）：利用局部 $\mathrm{CAT}(0)$ 性，在每点小凸球内两点由唯一测地线相连且中点映射连续。给定任意定端点同伦类中的分段测地曲线，可交替在偶数段与奇数段中点之间重连唯一局部测地线（Birkhoff 曲线缩短过程）。由完备性与局部距离凸性，缩短列一致收敛到该同伦类中的唯一局部测地线。

步骤 2（局部等距覆叠）：以基点 $x_0$ 出发的全部局部测地线端点构成的空间（按同伦类标号）恰为万有覆叠 $\widetilde{X}$。对 $\widetilde{X}$ 中任意两条局部测地线 $\tilde{\gamma}_1, \tilde{\gamma}_2$，因局部满足 $\mathrm{CAT}(0)$ 距离凸性，函数 $f(t) \coloneqq d_{\widetilde{X}}(\tilde{\gamma}_1(t), \tilde{\gamma}_2(t))$ 局部凸（在足够小区间上满足中点凸性），从而在 $[0,1]$ 上整体凸。这立刻推出 $\widetilde{X}$ 中任意两点间局部测地线唯一且即为极小测地线。

步骤 3（局部到整体三角形比较）：对 $\widetilde{X}$ 中任意测地三角形 $\triangle(pxy)$，用有限个小测地三角形将其剖分使每个小三角形都落于局部 $\mathrm{CAT}(0)$ 球内（先沿边 $[xy]$ 插入分点，再用局部测地线连向 $p$，递归细分直至每块直径小于局部 $\mathrm{CAT}(0)$ 半径）。对每个小三角形应用局部细瘦不等式，并通过 Alexandrov 拼接引理（若两个欧氏三角形沿公共边粘合后两相邻角之和 $\ge \pi$，拉直折边会增大对边或顶点距）逐层合并，即得大三角形 $\triangle(pxy)$ 满足整体 $\mathrm{CAT}(0)$ 不等式 (7.2)。 $\blacksquare$

#### 例 7.6（度量树与欧氏圆锥面）

比较几何在非光滑奇异空间上呈现鲜明的二元对偶：

1. **度量树（${\mathbb{R}}$-树）是 $\mathrm{CAT}(-\infty)$ 空间**：任何赋正边权的有限树图 $T$（以其图上内蕴最短路径度量）中，任意三点 $p,x,y$ 构成的测地三角形退化为三叉星（tripod），中心分叉点 $c$ 同时位于三条边上。对边 $[xy]$ 上任意点 $z$（不妨设 $z\in [xc]$），有 $d(p,z) = d(p,c)+d(c,z) = d(p,x)-d(x,z)$，由三角不等式该值总不超过任意模型平面 $M^2_k$ 中比较三角形的 $|\tilde{p}-\tilde{z}|$。因此度量树对一切 $k \in {\mathbb{R}}$ 均满足 $\mathrm{CAT}(k)$。
2. **欧氏圆锥面 $C_\alpha$**：将扇形以总锥角 $\alpha > 0$ 粘合得到圆锥面 $C_\alpha = [0,\infty)\times ({\mathbb{R}}/\alpha{\mathbb{Z}})/(\{0\}\times\cdot)$，度量由 $d((r_1,\theta_1),(r_2,\theta_2))^2 = r_1^2+r_2^2-2r_1 r_2\cos(\min\{d_\alpha(\theta_1,\theta_2),\pi\})$ 给出，其中 $d_\alpha$ 为周长 $\alpha$ 的圆周弧长。
  
- 当 $0 < \alpha < 2\pi$ 时，锥顶集中了正奇异曲率 $2\pi-\alpha > 0$，故 $C_\alpha$ 属于 $\mathrm{CBB}(0)$ 而不属于 $\mathrm{CAT}(0)$（两个夹角恰为 $\alpha/2 < \pi$ 的射线之间存在两条等长极小测地线绕过锥顶两侧，违反测地线唯一性）。
- 当 $\alpha > 2\pi$ 时，锥顶集中了负奇异曲率，故 $C_\alpha$ 属于 $\mathrm{CAT}(0)$ 而不属于 $\mathrm{CBB}(0)$（任取与锥顶等距且两两角距为 $\alpha/3$ 的三点，若 $2\pi < \alpha < 3\pi$，三个欧氏模型角之和为 $\alpha > 2\pi$，违反四点比较 (7.3)）。
3. **等距商与 ${\mathbb{RP}}^n$**：若紧群 $G$ 等距作用于 $\mathrm{CBB}(k)$ 空间 $L$，则商映射 $L \to L/G$ 为**次等距**（submetry），由四点比较拉回立知 $L/G$ 是局部 $\mathrm{CBB}(k)$ 空间（当 $k\le 0$ 时整体 $\mathrm{CBB}(k)$）。特别地，实射影空间 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$ 具有曲率下界 $\ge 1$。

> [!WARNING] 局部 $\mathrm{CAT}(0)$ 与测地存在性的两个经典边界
> 1. **局部 $\mathrm{CAT}(0)$ 不蕴含整体 $\mathrm{CAT}(0)$**：单位圆周 $S^1$ 与平坦环面 $T^2$ 的曲率恒为 $0$，在任意小邻域内皆等距于欧氏空间，因此都是局部 $\mathrm{CAT}(0)$ 空间；然而它们的基群非平凡，既不可缩，其对径点对之间又有两条极小测地线，因此都不是整体 $\mathrm{CAT}(0)$ 空间（第 7.4 节代码将直接观测 $S^1$ 上大三角形对不等式 (7.4) 的大面积违背）。
> 2. **无局部紧性时，完备长度空间未必是测地空间**：取无穷多条长度分别为 $1 + 1/n$（$n=1,2,\dots$）的线段，将其全部起点粘合为 $p$、全部终点粘合为 $q$，赋以图上最短路度量。该空间完备且为长度空间（$d(p,q) = \inf_n(1+1/n)=1$），但任何连接 $p$ 与 $q$ 的曲线长度至少为 $1+1/n > 1$，故 $p,q$ 之间不存在极小测地线。问题症结恰在于点 $p,q$ 处丧失了局部紧性。

> **注 7.7（Finsler 度量：非内积型光滑长度空间）**：
在黎曼流形与一般长度空间之间存在一类重要的光滑中间结构——**Finsler 流形**（Finsler manifold）。流形 $M$ 上的**Finsler 度量**是连续函数 $F\colon TM \to [0,\infty)$，满足：(1) 在去零切丛 $TM\setminus 0$ 上光滑；(2) 正一阶齐次：$F(x,\lambda v) = \lambda F(x,v)$（$\forall\lambda > 0$）；(3) 强凸性：基本张量 $g_{ij}(x,v) \coloneqq \frac{1}{2}\frac{\partial^2(F^2)}{\partial v^i\partial v^j}(x,v)$ 在 $TM\setminus 0$ 上处处正定（等价于每点切空间中的单位球 $\{v\in T_x M : F(x,v)\le 1\}$ 为严格凸体）。曲线弧长定义为 $L_F(\gamma) \coloneqq \int_a^b F(\gamma(t),\dot\gamma(t))\,\mathrm{d} t$，诱导长度空间结构（若 $F(x,-v)\neq F(x,v)$，如带有漂移项的 Randers 度量 $F(x,v)=\sqrt{g_x(v,v)}+\beta_x(v)$，$|\beta|_g < 1$，则诱导非对称度量）。黎曼度量恰是 $g_{ij}(x,v)$ 不依赖方向 $v$ 的二次特例，而一般有限维 Banach 空间 $({\mathbb{R}}^n,\|\cdot\|)$（Minkowski 空间）构成平坦 Finsler 几何模型，这正对应第 7.3 节 $\mathrm{CD}(K,N)$ 与 $\mathrm{RCD}(K,N)$ 的关键分水岭。

## 7.2 Gromov–Hausdorff 距离、Gromov 预紧性定理与流形塌缩

要讨论一列黎曼流形或度量空间如何“收敛”到一个可能维数更低、甚至非流形的极限空间，必须先把所有紧度量空间的等距类本身建成一个度量空间。

> [!NOTE] 定义 7.8（Hausdorff 距离与 Gromov–Hausdorff 距离）
> 1. 设 $A, B$ 为度量空间 $(Z, d_Z)$ 的非空闭子集。记 $U_\varepsilon(A) \coloneqq \{z \in Z : \operatorname{dist}(z, A) < \varepsilon\}$ 为 $A$ 的 $\varepsilon$-邻域，定义**Hausdorff 距离**为
>
> $$
> d_H^Z(A, B) \coloneqq \inf\bigl\{\varepsilon > 0 : A \subset U_\varepsilon(B) \text{ 且 } B \subset U_\varepsilon(A)\bigr\}.
> $$
> 2. 对任意两个非空紧度量空间 $X, Y$，定义**Gromov–Hausdorff 距离**为对所有公共度量空间 $Z$ 及等距嵌入 $\iota_X\colon X \hookrightarrow Z,\,\iota_Y\colon Y \hookrightarrow Z$ 取下确界：
>
> $$
> d_{\mathrm{GH}}(X, Y) \coloneqq \inf_{Z,\, \iota_X,\, \iota_Y} d_H^Z\bigl(\iota_X(X), \iota_Y(Y)\bigr). \tag{7.5}
> $$

定义式 (7.5) 涉及遍历所有外部环境空间 $Z$，难以直接计算。下面借助纯内蕴的**对应关系**给出精确等价公式。

> [!NOTE] 定义 7.9（对应关系与失真度）
> 设 $(X, d_X)$ 与 $(Y, d_Y)$ 为度量空间。子集 $R \subset X \times Y$ 称为 $X$ 与 $Y$ 之间的**对应关系**（correspondence），若自然投影 $R \to X$ 与 $R \to Y$ 均为满射。定义 $R$ 的**失真度**（distortion）为
>
> $$
> \operatorname{dis}(R)
> \coloneqq \sup_{(x,y),\,(x',y') \in R}
>    \bigl|d_X(x, x') - d_Y(y, y')\bigr|.
> $$
>
> 特别地，若映射 $f\colon X \to Y$ 满足 $\sup_{x,x'} |d_Y(f(x),f(x')) - d_X(x,x')| \le \varepsilon$ 且 $f(X)$ 是 $Y$ 的 $\varepsilon$-网，称 $f$ 为**$\varepsilon$-等距**（或 $\varepsilon$-Gromov–Hausdorff 逼近）。

> [!IMPORTANT] 定理 7.10（$d_{\mathrm{GH}}$ 的对应失真度刻画）
> 对任意两个非空紧度量空间 $X, Y$，恒有
>
> $$
> d_{\mathrm{GH}}(X, Y) = \frac{1}{2} \inf_{R} \operatorname{dis}(R), \tag{7.6}
> $$
>
> 其中下确界取遍 $X$ 与 $Y$ 之间的全部对应关系 $R$。进而，在非空紧度量空间等距类集合 $\mathcal{M}_{\mathrm{comp}}$ 上，$d_{\mathrm{GH}}$ 构成一个度量，且 $d_{\mathrm{GH}}(X,Y) \ge \frac{1}{2}|\operatorname{diam}(X)-\operatorname{diam}(Y)|$。

**证明.** **第一步（$\frac{1}{2}\inf_R \operatorname{dis}(R) \le d_{\mathrm{GH}}(X,Y)$）**：设 $X, Y$ 已等距嵌入公共空间 $(Z, d_Z)$ 且 $d_H^Z(X, Y) < r$。定义

$$
R \coloneqq \bigl\{(x, y) \in X \times Y : d_Z(x, y) < r\bigr\}.
$$

由 $X \subset U_r(Y)$ 与 $Y \subset U_r(X)$ 知 $R$ 在两个因子上的投影均满，故 $R$ 是对应关系。对任意 $(x,y),(x',y')\in R$，由 $Z$ 中三角不等式得

$$
|d_X(x,x') - d_Y(y,y')|
= |d_Z(x,x') - d_Z(y,y')|
\le d_Z(x,y) + d_Z(x',y') < 2r.
$$

于是 $\operatorname{dis}(R) \le 2r$。令 $r \to d_{\mathrm{GH}}(X,Y)$ 即得 $\frac{1}{2}\inf_R\operatorname{dis}(R) \le d_{\mathrm{GH}}(X,Y)$。

**第二步（$d_{\mathrm{GH}}(X,Y) \le \frac{1}{2}\inf_R \operatorname{dis}(R)$）**：任取对应关系 $R$，记 $2r \coloneqq \operatorname{dis}(R)$。若 $r=0$，则 $R$ 对每个 $x\in X$ 唯一对应一个 $y\in Y$（否则 $d_Y(y,y')=d_X(x,x)=0$），给出等距同构，显然 $d_{\mathrm{GH}}(X,Y)=0$。现设 $r > 0$，在不交并 $Z \coloneqq X \sqcup Y$ 上延拓 $d_X, d_Y$ 并定义跨空间距离

$$
d_Z(x, y) = d_Z(y, x)
\coloneqq \inf_{(x',y') \in R} \bigl(d_X(x, x') + r + d_Y(y', y)\bigr).
$$

显然 $d_Z$ 对称且严格正（$d_Z(x,y) \ge r > 0$）。核验三角不等式有两种非平凡情形：

- $x_1, x_2 \in X,\, y \in Y$：对任意 $(x',y'), (x'',y'') \in R$，由 $\operatorname{dis}(R)=2r$ 有 $d_Y(y',y'') + 2r \ge d_X(x',x'')$，故
  
$$
\begin{aligned}
&\bigl(d_X(x_1,x')+r+d_Y(y',y)\bigr)
      + \bigl(d_Y(y,y'')+r+d_X(x'',x_2)\bigr) \\
    &\quad \ge d_X(x_1,x') + d_Y(y',y'') + 2r + d_X(x'',x_2) \\
    &\quad \ge d_X(x_1,x') + d_X(x',x'') + d_X(x'',x_2)
     \ge d_X(x_1,x_2).
\end{aligned}
$$

  取下确界即得 $d_Z(x_1,x_2) \le d_Z(x_1,y) + d_Z(y,x_2)$。
- $x, x_1 \in X,\, y \in Y$：对任意 $(x',y')\in R$，由 $d_X(x,x') \le d_X(x,x_1) + d_X(x_1,x')$ 立得 $d_Z(x,y) \le d_X(x,x_1) + d_Z(x_1,y)$。

由对称性，其余情形同理，故 $(Z, d_Z)$ 是包含 $X, Y$ 为等距子空间的度量空间。对任意 $x\in X$ 存在 $y\in Y$ 使 $(x,y)\in R$，于是 $d_Z(x,y)\le r$；反之亦然。因此 $d_H^Z(X, Y) \le r = \frac{1}{2}\operatorname{dis}(R)$，这就证明了 (7.6)。

三角不等式 $d_{\mathrm{GH}}(X,W) \le d_{\mathrm{GH}}(X,Y)+d_{\mathrm{GH}}(Y,W)$ 由对应关系的复合 $R_1 \circ R_2$（满足 $\operatorname{dis}(R_1\circ R_2) \le \operatorname{dis}(R_1)+\operatorname{dis}(R_2)$）立得；若 $d_{\mathrm{GH}}(X,Y)=0$，取 $\varepsilon_n$-等距 $f_n\colon X \to Y$（$\varepsilon_n\to 0$），在 $X$ 的可数稠密子集上对角抽取收敛子列并延拓，即得满等距同构 $X \cong Y$。最后，直径界直接源于 $\operatorname{dis}(R) \ge |\operatorname{diam}(X)-\operatorname{diam}(Y)|$。 $\blacksquare$

有了 $d_{\mathrm{GH}}$ 度量，我们便能问：哪一类紧度量空间族具有紧致性（即任何序列皆含 $d_{\mathrm{GH}}$-收敛子列）？答案正是 Arzelà–Ascoli 定理在“空间之空间”上的类比。

> [!IMPORTANT] 定理 7.11（Gromov 预紧性定理）
> 紧度量空间等距类族 $\mathcal{F} \subset \mathcal{M}_{\mathrm{comp}}$ 在 $d_{\mathrm{GH}}$ 拓扑下相对紧，当且仅当 $\mathcal{F}$ **一致完全有界**，即同时满足：
>
> 1. **一致直径界**：存在 $D < \infty$ 使一切 $X \in \mathcal{F}$ 满足 $\operatorname{diam}(X) \le D$；
> 2. **一致覆盖数界**：对任意 $\varepsilon > 0$ 存在正整数 $N(\varepsilon)$，使每个 $X \in \mathcal{F}$ 均存在点数不超过 $N(\varepsilon)$ 的 $\varepsilon$-网。

**证明.** **必要性**：设 $\mathcal{F}$ 相对紧，则对任意 $\varepsilon > 0$，存在有限个紧度量空间 $Y_1, \dots, Y_m$ 使每个 $X \in \mathcal{F}$ 与某个 $Y_j$ 满足 $d_{\mathrm{GH}}(X, Y_j) < \varepsilon/4$。由定理 7.10，先有 $\operatorname{diam}(X) \le \max_j \operatorname{diam}(Y_j) + \varepsilon/2$，得一致直径界。其次，每个紧空间 $Y_j$ 有有限 $(\varepsilon/4)$-网 $S_j$，记 $N(\varepsilon) \coloneqq \max_j |S_j|$。对给定 $X \in \mathcal{F}$，取 $\operatorname{dis}(R) < \varepsilon/2$ 的对应关系 $R \subset X \times Y_j$，对每个 $y \in S_j$ 任选一个 $x_y \in X$ 使 $(x_y, y) \in R$。对任意 $x \in X$，取 $(x, y') \in R$ 与 $y \in S_j$ 使 $d_{Y_j}(y', y) < \varepsilon/4$，则 $d_X(x, x_y) \le d_{Y_j}(y', y) + \operatorname{dis}(R) < 3\varepsilon/4 < \varepsilon$，故 $\{x_y : y \in S_j\}$ 为 $X$ 中点数 $\le N(\varepsilon)$ 的 $\varepsilon$-网。

**充分性**：设 $\{X_n\}_{n=1}^\infty \subset \mathcal{F}$ 满足一致完全有界条件。对每个 $k \ge 1$，在每个 $X_n$ 中取一个点数恰为 $N(1/k)$（不足则重复补足）的 $(1/k)$-网；依次拼接这些有限网，便在每个 $X_n$ 中得到可数点列 $\{z_{i,n}\}_{i=1}^\infty$ 及严格递增整数列 $M_1 < M_2 < \dots$，使得 $\{z_{1,n}, \dots, z_{M_k,n}\}$ 为 $X_n$ 的 $(1/k)$-网。

因为所有距离 $d_{X_n}(z_{i,n}, z_{j,n}) \in [0, D]$ 一致有界，由 Cantor 对角线法可抽取子列（仍记为 $X_n$），使得对一切 $i, j \ge 1$ 极限

$$
d_\infty(i, j) \coloneqq \lim_{n\to\infty} d_{X_n}(z_{i,n}, z_{j,n})
$$

均存在。显然 $d_\infty$ 是 ${\mathbb{N}}$ 上的伪度量；商去零距离等价关系并取完备化，得到完备度量空间 $(X_\infty, d_\infty)$ 及典范像点 $w_i \in X_\infty$。对任意 $k \ge 1$ 与 $w_j$，因 $\{z_{1,n},\dots,z_{M_k,n}\}$ 是 $X_n$ 的 $(1/k)$-网，存在 $i \le M_k$ 使无穷多个 $n$ 满足 $d_{X_n}(z_{j,n}, z_{i,n}) \le 1/k$，取极限得 $d_\infty(w_j, w_i) \le 1/k$。由稠密性，$\{w_1,\dots,w_{M_k}\}$ 是 $X_\infty$ 的 $(1/k)$-网。故 $X_\infty$ 既完备又完全有界，从而是紧度量空间。

最后验证 $d_{\mathrm{GH}}(X_n, X_\infty) \to 0$。任给 $\varepsilon > 0$，选 $k > 3/\varepsilon$。由于有限对指标 $(i,j) \in \{1,\dots,M_k\}^2$ 只有有限个，存在 $n_0$ 使一切 $n \ge n_0$ 与 $i, j \le M_k$ 均满足 $|d_{X_n}(z_{i,n}, z_{j,n}) - d_\infty(w_i, w_j)| < 1/k$。构造对应关系

$$
R_n \coloneqq \bigl\{(x, w) \in X_n \times X_\infty :
  \exists\, i \le M_k,\; d_{X_n}(x, z_{i,n}) \le \tfrac{1}{k},\;
  d_\infty(w, w_i) \le \tfrac{1}{k}\bigr\}.
$$

因两个有限子集均为 $(1/k)$-网，$R_n$ 的两个投影皆满。对任意 $(x,w),(x',w')\in R_n$（对应指标 $i,j \le M_k$），由三角不等式得

$$
\bigl|d_{X_n}(x,x') - d_\infty(w,w')\bigr|
\le \frac{4}{k} + \bigl|d_{X_n}(z_{i,n}, z_{j,n}) - d_\infty(w_i, w_j)\bigr|
< \frac{5}{k}.
$$

由定理 7.10，当 $n \ge n_0$ 时 $d_{\mathrm{GH}}(X_n, X_\infty) \le \frac{5}{2k} < \varepsilon$。 $\blacksquare$

将 Gromov 预紧性定理与第 5.3 节的 Bishop–Gromov 体积比较结合，立得黎曼几何中最核心的紧致性结论之一。

> [!IMPORTANT] 推论 7.12（Ricci 曲率下界流形族的预紧性）
> 固定维数 $n \ge 2$、曲率下界 $K \in {\mathbb{R}}$ 与直径上界 $D > 0$，记 $\mathcal{M}(n, K, D)$ 为所有满足 $\operatorname{Ric}_g \ge (n-1)K g$ 且 $\operatorname{diam}(M, g) \le D$ 的闭 $n$ 维黎曼流形构成的族。则 $\mathcal{M}(n, K, D)$ 在 Gromov–Hausdorff 拓扑下相对紧。

**证明.** 只需验证一致覆盖数界。若 $\varepsilon > D$，任意单点即构成 $\varepsilon$-网，取 $N(\varepsilon) = 1$ 即可；故以下设 $0 < \varepsilon \le D$（从而 $\varepsilon/2 < D$）。对任意 $M \in \mathcal{M}(n, K, D)$，任取 $M$ 中的极大 $\varepsilon$-分离集 $\{x_1, \dots, x_m\}$（即两两间距 $\ge \varepsilon$）。极大性保证 $\{x_1, \dots, x_m\}$ 是 $M$ 的 $\varepsilon$-网；同时半径 $\varepsilon/2$ 的开球 $B(x_i, \varepsilon/2)$ 两两不交，且由 $\operatorname{diam}(M) \le D$ 有 $\bar{B}(x_i, D) = M$，从而 $\operatorname{Vol}(B(x_i, D)) = \operatorname{Vol}(M)$。记 $v_{n,K}(r)$ 为常截面曲率 $K$ 的 $n$ 维模型空间中半径 $r$ 球的体积。由第 5.3 节的 Bishop–Gromov 体积比较定理，

$$
\frac{\operatorname{Vol}\bigl(B(x_i, \varepsilon/2)\bigr)}{\operatorname{Vol}(M)}
= \frac{\operatorname{Vol}\bigl(B(x_i, \varepsilon/2)\bigr)}{\operatorname{Vol}\bigl(B(x_i, D)\bigr)}
\ge \frac{v_{n,K}(\varepsilon/2)}{v_{n,K}(D)}.
$$

对 $i = 1, \dots, m$ 求和并利用球的两两不交性，得到

$$
1 \ge \sum_{i=1}^m \frac{\operatorname{Vol}\bigl(B(x_i, \varepsilon/2)\bigr)}{\operatorname{Vol}(M)}
  \ge m \cdot \frac{v_{n,K}(\varepsilon/2)}{v_{n,K}(D)},
$$

从而 $m \le v_{n,K}(D)/v_{n,K}(\varepsilon/2) \eqqcolon N(\varepsilon)$，该上界仅依赖 $(n, K, D, \varepsilon)$ 而与 $M$ 无关。由定理 7.11 即得相对紧性。 $\blacksquare$

#### 例 7.13（流形塌缩：维数跃降与 Berger 球面）

推论 7.12 保证存在收敛子列，但极限空间不必是同维光滑流形，甚至可能发生**塌缩**（collapsing，体积趋于 $0$ 且维数下降）：

1. **平坦环面塌缩**：考虑乘积流形 $T_\varepsilon = S^1_1 \times S^1_\varepsilon$（两圆周半径分别为 $1$ 与 $\varepsilon$），截面曲率恒为 $0$。令 $R_\pi = \{((u,v), u) : u \in S^1_1,\, v \in S^1_\varepsilon\}$ 为自然投影诱导的对应关系，其失真度为 $\sup |\sqrt{d_1^2+d_\varepsilon^2} - d_1| = \pi\varepsilon$，故由定理 7.10 有 $d_{\mathrm{GH}}(T_\varepsilon, S^1_1) \le \frac{\pi}{2}\varepsilon \to 0$。二维流形在曲率有界下塌缩为一维圆周 $S^1_1$。
2. **Berger 球面塌缩**：在单位三维球面 $S^3 \subset {\mathbb{C}}^2$ 上沿 Hopf 纤维化 $S^1 \hookrightarrow S^3 \to S^2(\frac{1}{2})$ 将度量分解为 $g_1 = g_{\mathrm{vert}} + g_{\mathrm{horiz}}$，构造单参数**Berger 度量** $g_\varepsilon \coloneqq \varepsilon^2 g_{\mathrm{vert}} + g_{\mathrm{horiz}}$（$\varepsilon \in (0, 1]$）。由 O'Neill 曲率公式（第 4.2 节）可算得，含垂直方向的平面截面曲率为 $\varepsilon^2$，水平平面的截面曲率为 $4 - 3\varepsilon^2$，故截面曲率一致有界于 $[0, 4]$。然而当 $\varepsilon \to 0^+$ 时，纤维长度 $2\pi\varepsilon \to 0$，$(S^3, g_\varepsilon) \xrightarrow{d_{\mathrm{GH}}} S^2(\frac{1}{2})$（半径 $\frac{1}{2}$、常曲率 $4$ 的二维球面），三维球面在有界截面曲率下塌缩为二维球面。

## 7.3 Lott–Sturm–Villani 综合 Ricci 曲率界 $\mathrm{CD}(K,N)$

Alexandrov 空间 $\mathrm{CBB}(k)$ 刻画了截面曲率下界在 $d_{\mathrm{GH}}$ 极限下的稳定性；但对推论 7.12 中的 Ricci 曲率下界流形族，极限空间一般不再满足截面曲率比较。如何以纯度量测度语言刻画“$\operatorname{Ric} \ge K$ 且维数 $\le N$”，并使其在极限下稳定？答案来自最优传输（参见卷十·第 16 章）与熵泛函的凸性。

> [!NOTE] 定义 7.14（度量测度空间与 2-Wasserstein 空间）
> 三元组 $(X, d, \mathfrak{m})$ 称为**度量测度空间**（metric measure space），若 $(X, d)$ 为完备可分固有测地空间（特别包括紧测地空间），$\mathfrak{m}$ 为 $X$ 上的非零局部有限 Borel 测度（在紧情形常归一化为概率测度）。记 $\mathcal{P}(X)$ 为 $X$ 上全体 Borel 概率测度；固定任一基点 $x_0 \in X$，定义**有限二阶矩概率测度空间**
>
> $$
> \mathcal{P}_2(X) \coloneqq \left\{\mu \in \mathcal{P}(X) : \int_X d(x, x_0)^2\,\mathrm{d}\mu(x) < \infty\right\},
> $$
>
> 由三角不等式知该定义与基点 $x_0$ 的选取无关。对任意 $\mu_0, \mu_1 \in \mathcal{P}_2(X)$，定义**2-Wasserstein 距离**为
>
> $$
> W_2(\mu_0, \mu_1)
> \coloneqq \left(\inf_{\pi \in \Pi(\mu_0,\mu_1)}
>    \int_{X \times X} d(x, y)^2\,\mathrm{d}\pi(x, y)\right)^{1/2}, \tag{7.7}
> $$
>
> 其中 $\Pi(\mu_0,\mu_1)$ 为全体边际分别为 $\mu_0, \mu_1$ 的耦合（传输计划）$\pi \in \mathcal{P}(X \times X)$。

在 $\mathcal{P}_2(X)$ 上，$W_2$ 处处有限并赋予 $\mathcal{P}_2(X)$ 完备可分测地空间结构；特别当 $(X, d)$ 紧致时，所有 Borel 概率测度自动具有有限二阶矩，从而 $\mathcal{P}_2(X) = \mathcal{P}(X)$，其 $W_2$-拓扑恰为弱-$*$ 拓扑，且 $(\mathcal{P}_2(X), W_2)$ 本身仍是紧测地空间。记 $\Gamma$ 为 $X$ 上全体常速极小测地线 $\gamma\colon [0,1]\to X$ 组成的空间，$e_t(\gamma) \coloneqq \gamma(t)$ 为求值映射。任一 $\mathcal{P}_2(X)$ 中的常速极小测地线 $\{\mu_t\}_{t\in[0,1]}$ 均可表示为**位移插值**（displacement interpolation）：存在 $\Gamma$ 上的概率测度 $\Pi$（**最优动态传输计划**），使得 $(e_0, e_1)_*\Pi$ 达到 (7.7) 的最小值，且 $\mu_t = (e_t)_*\Pi$。在完备光滑黎曼流形上，若 $\mu_0, \mu_1 \in \mathcal{P}_2(M)$ 且 $\mu_0 \ll \mathrm{d}\operatorname{Vol}_g$，则由 Brenier–McCann 定理，最优传输由某个 $(d^2/2)$-凹势函数 $\varphi$ 的梯度映射 $F_t(x) = \exp_x(-t\nabla\varphi(x))$ 唯一实现，即 $\mu_t = (F_t)_*\mu_0$（在欧氏情形下，本节的 $(d^2/2)$-凹势 $\varphi$ 与卷十·第 16 章的凸势 $\phi$ 满足 $\phi(x)=\frac{1}{2}|x|^2-\varphi(x)$）。

> [!NOTE] 定义 7.15（Boltzmann 熵与 $\mathrm{CD}(K,\infty)$ 条件）
> 设 $(X, d, \mathfrak{m})$ 为度量测度空间。对 $\mu \in \mathcal{P}_2(X)$ 作 Lebesgue 分解 $\mu = \rho\mathfrak{m} + \mu^s$；当 $\mu \ll \mathfrak{m}$ 且负部 $(\rho\ln\rho)_-$ 关于 $\mathfrak{m}$ 可积时，例如当 $\mu$ 具紧支集或 $\mathfrak{m}(X) < \infty$ 时，定义**相对 Boltzmann 熵泛函**
>
> $$
> \operatorname{Ent}_{\mathfrak{m}}(\mu)
> \coloneqq \begin{cases}
>   \displaystyle\int_X \rho\ln\rho\,\mathrm{d}\mathfrak{m}, & \mu = \rho\mathfrak{m} \ll \mathfrak{m}, \\[6pt]
>   +\infty, & \mu^s \neq 0.
> \end{cases}
> $$
>
> 给定 $K \in {\mathbb{R}}$，称 $(X, d, \mathfrak{m})$ 满足**综合曲率-维数条件 $\mathrm{CD}(K, \infty)$**，若对任意紧支集且满足 $\operatorname{Ent}_{\mathfrak{m}}(\mu_0), \operatorname{Ent}_{\mathfrak{m}}(\mu_1) < \infty$ 的概率测度 $\mu_0, \mu_1 \in \mathcal{P}_2(X)$，均存在连接 $\mu_0, \mu_1$ 的 $W_2$-测地线 $\{\mu_t\}_{t\in[0,1]}$ 满足**$K$-位移凸性**：
>
> $$
> \operatorname{Ent}_{\mathfrak{m}}(\mu_t)
> \le (1-t)\operatorname{Ent}_{\mathfrak{m}}(\mu_0)
>   + t\operatorname{Ent}_{\mathfrak{m}}(\mu_1)
>   - \frac{K}{2}t(1-t)W_2(\mu_0,\mu_1)^2. \tag{7.8}
> $$
>
> 在紧空间或 $\mathfrak{m}$ 满足二次指数体积增长控制 $\int_X e^{-c\,d(x,x_0)^2}\mathrm{d}\mathfrak{m} < \infty$ 的情形下，该条件自动推广至全体有限熵测度 $\mu_0, \mu_1 \in \mathcal{P}_2(X)$。

为了同时编码“维数上界 $\le N$”（从而推导有限维 Bishop–Gromov 与 Bonnet–Myers 定理），需要将 Boltzmann 熵替换为有限维 Rényi 熵泛函，并引入常曲率模型空间的体积变形系数。

> [!NOTE] 定义 7.16（有限维综合 Ricci 曲率界 $\mathrm{CD}(K, N)$）
> 设 $K \in {\mathbb{R}}$，$N \in (1, \infty)$。对 $\theta \ge 0$ 与 $t \in [0, 1]$，定义**正弦变形系数**
>
> $$
> \sigma^{(t)}_{K,N}(\theta) \coloneqq
> \begin{cases}
>   \dfrac{\sin\bigl(t\theta\sqrt{K/N}\bigr)}{\sin\bigl(\theta\sqrt{K/N}\bigr)},
>     & K > 0,\; 0 < \theta < \pi\sqrt{N/K}, \\[8pt]
>   t, & K = 0 \text{ 或 } \theta = 0, \\[4pt]
>   \dfrac{\sinh\bigl(t\theta\sqrt{-K/N}\bigr)}{\sinh\bigl(\theta\sqrt{-K/N}\bigr)},
>     & K < 0,
> \end{cases}
> $$
>
> （当 $K>0$ 且 $\theta \ge \pi\sqrt{N/K}$ 时令 $\sigma^{(t)}_{K,N}(\theta) \coloneqq +\infty$），并定义**曲率-维数变形系数**
>
> $$
> \tau^{(t)}_{K,N}(\theta)
> \coloneqq t^{1/N}\bigl(\sigma^{(t)}_{K,N-1}(\theta)\bigr)^{1-1/N}.
> $$
>
> 对每个 $N' \ge N$ 以及紧支集测度 $\mu = \rho\mathfrak{m} + \mu^s \in \mathcal{P}_2(X)$，定义有限值的**Rényi 熵泛函** $\mathcal{S}_{N'}(\mu|\mathfrak{m}) \coloneqq -\int_X \rho^{1-1/N'}\,\mathrm{d}\mathfrak{m}$，由 Hölder 不等式恒有 $-\mathfrak{m}(\operatorname{supp}\mu)^{1/N'} \le \mathcal{S}_{N'}(\mu|\mathfrak{m}) \le 0$。称 $(X, d, \mathfrak{m})$ 满足**$\mathrm{CD}(K, N)$ 条件**，若对任意紧支集绝对连续测度 $\mu_0 = \rho_0\mathfrak{m},\, \mu_1 = \rho_1\mathfrak{m} \in \mathcal{P}_2(X)$，存在最优动态传输计划 $\Pi$（令 $\pi = (e_0,e_1)_*\Pi,\,\mu_t = (e_t)_*\Pi$），使得对一切 $N' \ge N$ 与 $t \in [0,1]$ 成立：
>
> $$
> \begin{aligned}
> \mathcal{S}_{N'}(\mu_t|\mathfrak{m})
> \le &-\int_{X\times X} \Bigl[
>    \tau^{(1-t)}_{K,N'}\bigl(d(x_0,x_1)\bigr)\,\rho_0(x_0)^{-1/N'} \\
>    &\qquad + \tau^{(t)}_{K,N'}\bigl(d(x_0,x_1)\bigr)\,\rho_1(x_1)^{-1/N'}
>    \Bigr]\mathrm{d}\pi(x_0,x_1).
> \end{aligned} \tag{7.9}
> $$

当 $K = 0$ 时，$\tau^{(t)}_{0,N'}(\theta) \equiv t$，不等式 (7.9) 退化为 Rényi 熵 $\mathcal{S}_{N'}(\mu_t|\mathfrak{m})$（或等价地 $H_{N',\mathfrak{m}}(\mu) \coloneqq N' + N'\mathcal{S}_{N'}(\mu|\mathfrak{m}) \ge 0$）沿 $W_2$-测地线的普通位移凸性。由对数极限 $\lim_{N'\to\infty} N'(1 - r^{-1/N'}) = \ln r$ 可知，任何 $\mathrm{CD}(K, N)$ 空间必满足 $\mathrm{CD}(K, \infty)$。

为何最优传输下的熵凸性恰好捕捉了 Ricci 曲率张量？下面定理及其 Jacobian 凹性推导揭示了这一直接联系。

> [!IMPORTANT] 定理 7.17（光滑流形上 $\mathrm{CD}(K, N)$ 的等价刻画）
> 设 $(M^n, g)$ 为完备光滑黎曼流形，$\mathfrak{m} = e^{-\Psi}\mathrm{d}\operatorname{Vol}_g$（$\Psi \in C^\infty(M)$）。定义 $N$-Bakry–Émery Ricci 张量：当 $N = \infty$ 时 $\operatorname{Ric}_\infty \coloneqq \operatorname{Ric} + \operatorname{Hess}\Psi$；当 $n < N < \infty$ 时 $\operatorname{Ric}_N \coloneqq \operatorname{Ric} + \operatorname{Hess}\Psi - \frac{1}{N-n}\mathrm{d}\Psi \otimes \mathrm{d}\Psi$；当 $N = n$ 时要求 $\Psi$ 为常值且 $\operatorname{Ric}_n \coloneqq \operatorname{Ric}$。则
>
> $$
> (M, d_g, \mathfrak{m}) \text{ 满足 } \mathrm{CD}(K, N)
> \iff
> \dim M \le N \text{ 且 } \operatorname{Ric}_N \ge K g.
> $$
>
> 特别地，对未加权的黎曼体积测度 $\mathfrak{m} = \mathrm{d}\operatorname{Vol}_g$，$(M, d_g, \mathrm{d}\operatorname{Vol}_g)$ 满足 $\mathrm{CD}(K, N)$ 当且仅当 $\operatorname{Ric}_g \ge K g$ 且 $\dim M \le N$。

**几何机制与核心推导（未加权情形 $\Psi \equiv 0$）.** 考察 Brenier–McCann 最优传输 $F_t(x) = \exp_x(-t\nabla\varphi(x))$，其推前测度 $\mu_t = (F_t)_*\mu_0 = \rho_t\,\mathrm{d}\operatorname{Vol}_g$ 在几乎处处点满足 Monge–Ampère 方程

$$
\rho_t\bigl(F_t(x)\bigr)\,J_t(x) = \rho_0(x),
\qquad J_t(x) \coloneqq \det\bigl(\mathrm{d} F_t(x)\bigr) > 0.
$$

沿测地线 $\gamma(t) = F_t(x)$ 选取平行正交标架，将变分 Jacobi 场矩阵记为 $A(t) = \mathrm{d} F_t(x)$，它满足矩阵 Jacobi 方程 $A''(t) + R(t)A(t) = 0$，其中 $R_{ij}(t) = \langle \operatorname{Riem}(e_i, \dot\gamma)\dot\gamma, e_j\rangle$（按本卷曲率约定，Jacobi 方程为 $J'' + \operatorname{Riem}(J, \dot\gamma)\dot\gamma = 0$），故 $\operatorname{tr} R(t) = \operatorname{Ric}(\dot\gamma, \dot\gamma)$。令对数导数矩阵 $U(t) \coloneqq A'(t)A(t)^{-1}$。因为 $F_t$ 为梯度型映射，$U(t)$ 是对称矩阵且满足矩阵 Riccati 方程：

$$
U'(t) + U(t)^2 + R(t) = 0.
$$

引入体积元的 $n$ 次方根 $D(t) \coloneqq J_t(x)^{1/n} = (\det A(t))^{1/n}$。由 Jacobi 行列式求导公式 $(\ln J_t)' = \operatorname{tr} U$ 得 $D'/D = \frac{1}{n}\operatorname{tr} U$，再次求导并应用对称矩阵的 Cauchy–Schwarz 不等式 $\operatorname{tr}(U^2) \ge \frac{1}{n}(\operatorname{tr} U)^2$，立即推出**Jacobian 凹性微分不等式**：

$$
\begin{aligned}
\frac{D''(t)}{D(t)}
&= \frac{1}{n}\operatorname{tr} U'(t) + \frac{1}{n^2}\bigl(\operatorname{tr} U(t)\bigr)^2 \\
&= -\frac{1}{n}\operatorname{tr} R(t) - \frac{1}{n}\!\left(\operatorname{tr}(U^2) - \frac{1}{n}(\operatorname{tr} U)^2\right)
 \le -\frac{1}{n}\operatorname{Ric}(\dot\gamma, \dot\gamma).
\end{aligned} \tag{7.10}
$$

当 $\operatorname{Ric} \ge K g$ 时，(7.10) 给出 $D''(t) + \frac{K}{n}|\dot\gamma|^2 D(t) \le 0$，由 Sturm 比较定理得 $D(t) \ge \sigma^{(1-t)}_{K,n}(|\dot\gamma|)D(0) + \sigma^{(t)}_{K,n}(|\dot\gamma|)D(1)$。要得到精确的系数 $\tau^{(t)}_{K,N}$，可将对称矩阵 $U(t)$ 按 $\dot\gamma$ 方向与其正交补分块并按迹分解 $\operatorname{tr} U = U_{\parallel\parallel} + \operatorname{tr} U_\perp$，相应令 $(\ln J^{\parallel}_t)' = U_{\parallel\parallel}$、$(\ln J^{\perp}_t)' = \operatorname{tr} U_\perp$（初值 $J^{\parallel}_0 = J^{\perp}_0 = 1$）使 $J_t = J^{\parallel}_t J^{\perp}_t$：因 $R(t)$ 沿 $\dot\gamma$ 为零且非对角块在 $U^2$ 中贡献非负项，Riccati 方程立给出一维因子 $J^{\parallel}_t$ 关于 $t$ 凹（$U_{\parallel\parallel}' + U_{\parallel\parallel}^2 \le 0$），而对 $(n-1)$ 维块（$n \ge 2$）重复上述论证得 $f \coloneqq (J^{\perp}_t)^{1/(n-1)}$ 满足 $f'' + \frac{K|\dot\gamma|^2}{n-1}f \le 0$；当 $n \le N$ 时 $f^{(n-1)/(N-1)}$ 满足同型不等式（常数换为 $\frac{K|\dot\gamma|^2}{N-1}$），再对 $J_t^{1/N} = (J^{\parallel}_t)^{1/N}\bigl((J^{\perp}_t)^{1/(N-1)}\bigr)^{(N-1)/N}$ 用 Hölder 不等式合并，即得 $J_t(x)^{1/N} \ge \tau^{(1-t)}_{K,N}(|\dot\gamma|)J_0(x)^{1/N} + \tau^{(t)}_{K,N}(|\dot\gamma|)J_1(x)^{1/N}$；再代回 Monge–Ampère 关系 $\rho_t(F_t(x))^{-1/N} = \rho_0(x)^{-1/N} J_t(x)^{1/N}$ 并积分，即得 (7.9)（同理对 $\ln J_t = n\ln D$ 求二阶导得 $(\ln J_t)'' \le -K|\dot\gamma|^2$，积分即得 (7.8)）。反之，将熵凸性应用于支集集中在某点 $p$ 极小邻域内的测试测度，沿任意方向 $v \in T_p M$ 作二阶展开即可逐点反推出 $\operatorname{Ric}(v,v) \ge K|v|^2$ 与 $n \le N$。 $\blacksquare$

这一综合刻画的核心优势在于它在测度 Gromov–Hausdorff 极限下保持稳定，并无需任何光滑性即可推出经典体积与直径比较定理。

> [!IMPORTANT] 定理 7.18（测度 GH 稳定性与非光滑比较定理）
> 1. **稳定性**：设紧度量测度空间列 $(X_i, d_i, \mathfrak{m}_i)$ 在测度 Gromov–Hausdorff 意义下收敛至 $(X, d, \mathfrak{m})$（即存在 Borel 可测的 $\varepsilon_i$-等距 $f_i\colon X_i \to X$，$\varepsilon_i \to 0$，使 $(f_i)_*\mathfrak{m}_i \rightharpoonup \mathfrak{m}$ 弱-$*$ 收敛）。若每个 $(X_i, d_i, \mathfrak{m}_i)$ 均满足 $\mathrm{CD}(K, N)$（或 $\mathrm{CD}(K, \infty)$），则极限空间 $(X, d, \mathfrak{m})$ 亦满足 $\mathrm{CD}(K, N)$（或 $\mathrm{CD}(K, \infty)$）。
> 2. **非光滑 Bishop–Gromov 体积比较**：若 $(X, d, \mathfrak{m})$ 满足 $\mathrm{CD}(0, N)$（$1 < N < \infty$），则对任意 $x \in \operatorname{supp}(\mathfrak{m})$ 及 $0 < r_1 \le r_2$，有
>
> $$
> \mathfrak{m}\bigl(B_{r_2}(x)\bigr)
>     \le \left(\frac{r_2}{r_1}\right)^N \mathfrak{m}\bigl(B_{r_1}(x)\bigr). \tag{7.11}
> $$
>
>   一般地，在 $\mathrm{CD}(K, N)$ 条件下，比值 $\mathfrak{m}(B_r(x)) / v_{N, K/(N-1)}(r)$ 关于 $r$ 单调不增。
> 3. **非光滑 Bonnet–Myers 直径界**：若 $(X, d, \mathfrak{m})$ 满足 $\mathrm{CD}(K, N)$ 且 $K > 0,\, 1 < N < \infty$，则
>
> $$
> \operatorname{diam}\bigl(\operatorname{supp}(\mathfrak{m})\bigr) \le \pi \sqrt{\frac{N - 1}{K}}. \tag{7.12}
> $$

**证明.** (1) 证明脉络：对极限空间中的 $\mu_0, \mu_1 \in \mathcal{P}_2(X)$，沿 $\varepsilon_i$-等距的近似逆拉回并适当光滑化，在 $X_i$ 上取出满足 (7.9) 的最优动态传输计划 $\Pi_i$。由于曲线空间上紧致性（广义 Arzelà–Ascoli 引理），$(f_i)_*\Pi_i$ 存在弱-$*$ 收敛子列 $\Pi$ 给出 $X$ 中的 $W_2$-测地线 $\{\mu_t\}$。关键分析事实在于：作为凸函数 $U(r) = r\ln r$ 与 $U(r) = -r^{1-1/N'}$ 生成的泛函，Boltzmann 熵 $\operatorname{Ent}_{\mathfrak{m}}$ 与 Rényi 熵 $\mathcal{S}_{N'}$ 关于 $(\mu, \mathfrak{m})$ 的联合弱-$*$ 收敛均下半连续，因此将 $X_i$ 上的位移凸不等式取下极限即得极限空间上的 $\mathrm{CD}(K, N)$ 不等式。

(2) 完整证明 $\mathrm{CD}(0, N)$ 情形：若 $\mathfrak{m} = \delta_x$ 则 (7.11) 平凡成立；否则由 $\mathrm{CD}(0,N)$ 易知 $\mathfrak{m}$ 无原子（否则向单点与余集作位移插值会导出矛盾）。固定 $x \in \operatorname{supp}(\mathfrak{m})$ 与 $0 < r_1 \le r_2$，取 $\mu_0 = \delta_x$（用半径 $\delta \to 0^+$ 的小球上均匀测度逼近）与 $\mu_1 = \frac{1}{\mathfrak{m}(B_{r_2}(x))}\mathbf{1}_{B_{r_2}(x)}\mathfrak{m}$。易算得 $\mathcal{S}_N(\mu_0|\mathfrak{m}) = 0$（对 $\delta$-逼近极限趋于 $0$），而

$$
\mathcal{S}_N(\mu_1|\mathfrak{m})
= -\int_{B_{r_2}(x)} \mathfrak{m}\bigl(B_{r_2}(x)\bigr)^{-(1-1/N)}\,\mathrm{d}\mathfrak{m}
= -\mathfrak{m}\bigl(B_{r_2}(x)\bigr)^{1/N}.
$$

沿 $\mathrm{CD}(0, N)$ 给出的 $W_2$-测地线 $\{\mu_t\}$（$\tau^{(t)}_{0,N} = t$），在时刻 $t = r_1/r_2$ 有

$$
\mathcal{S}_N(\mu_t|\mathfrak{m})
\le t\,\mathcal{S}_N(\mu_1|\mathfrak{m})
= -\frac{r_1}{r_2}\,\mathfrak{m}\bigl(B_{r_2}(x)\bigr)^{1/N}.
$$

另一方面，由于 $\mu_t = (e_t)_*\Pi$ 沿以 $x$ 为起点、长度 $\le r_2$ 的极小测地线传输，故 $\operatorname{supp}(\mu_t) \subset B_{t r_2}(x) = B_{r_1}(x)$（严格地说，对 $\delta$-逼近测度只有 $\operatorname{supp}(\mu_t) \subset \bar{B}_{r_1+2\delta}(x)$；对该球做下述估计，令 $\delta \to 0^+$ 得到 $\mathfrak{m}(\bar{B}_{r_1}(x))$ 的界，再以 $r_1' \uparrow r_1$ 代替 $r_1$ 即回到开球）。记 $\mu_t = \rho_t\mathfrak{m} + \mu_t^s$，由 Hölder 不等式得

$$
\begin{aligned}
-\mathcal{S}_N(\mu_t|\mathfrak{m})
&= \int_{B_{r_1}(x)} \rho_t^{1-1/N}\,\mathrm{d}\mathfrak{m} \\
&\le \left(\int_{B_{r_1}(x)} \rho_t\,\mathrm{d}\mathfrak{m}\right)^{1-1/N}
     \mathfrak{m}\bigl(B_{r_1}(x)\bigr)^{1/N}
 \le \mathfrak{m}\bigl(B_{r_1}(x)\bigr)^{1/N}.
\end{aligned}
$$

合并上下界即得 $\frac{r_1}{r_2}\mathfrak{m}(B_{r_2}(x))^{1/N} \le \mathfrak{m}(B_{r_1}(x))^{1/N}$，两边取 $N$ 次幂即证 (7.11)。

(3) 反证：若存在 $x_0, x_1 \in \operatorname{supp}(\mathfrak{m})$ 满足 $d(x_0, x_1) > \pi\sqrt{(N-1)/K}$，则存在 $\varepsilon > 0$ 使 $B_\varepsilon(x_0)$ 与 $B_\varepsilon(x_1)$ 之间任意两点距离仍严格大于 $\pi\sqrt{(N-1)/K}$。取 $\mu_0, \mu_1$ 分别为两小球上的归一化参考测度，此时在 $\pi$ 支集上处处有 $\tau^{(1/2)}_{K,N}(d(y_0,y_1)) = +\infty$，于是 (7.9) 右端为 $-\infty$，与有限概率测度满足 $\mathcal{S}_N(\mu_{1/2}|\mathfrak{m}) \ge -1$ 矛盾。 $\blacksquare$

### 7.3.1 凸几何、凸多胞形与积分几何

在平坦欧氏空间 ${\mathbb{R}}^n$ 中，度量几何与测度论交汇出经典而活跃的**凸几何**与**积分几何**：紧凸体空间 $\mathcal{K}^n$ 在 Hausdorff 度量下具备局部紧致性（Blaschke 选择定理），Minkowski 线性组合体积的凹性恰是 $\mathrm{CD}(0,n)$ 位移凸性的欧氏原型，而刚体不变测度下的相交积分则将体积、表面积与 Euler 示性数统一为赋值不变量。

> [!IMPORTANT] 定理 7.19（组合凸性三定理：Carathéodory、Radon 与 Helly 定理）
> 设 $S \subseteq {\mathbb{R}}^n$ 为任意子集，记其凸包为 $\operatorname{conv}(S)$。
>
> 1. **Carathéodory 定理**：任意点 $x \in \operatorname{conv}(S)$ 均可表为 $S$ 中至多 $n+1$ 个点的凸组合。
> 2. **Radon 定理**：${\mathbb{R}}^n$ 中任意至少含 $n+2$ 个点的集合 $X$ 均可划分为两个非空不交子集 $X = X_1 \sqcup X_2$，使得 $\operatorname{conv}(X_1) \cap \operatorname{conv}(X_2) \neq \emptyset$。
> 3. **Helly 定理**：设 $\mathcal{F}$ 为 ${\mathbb{R}}^n$ 中一族非空凸集（$\mathcal{F}$ 有限，或其中每个集合均紧）。若 $\mathcal{F}$ 中任意至多 $n+1$ 个集合的交均非空，则总交 $\bigcap_{C\in\mathcal{F}} C \neq \emptyset$。

**证明.** (1) 设 $x = \sum_{i=1}^m \lambda_i x_i$（$x_i \in S$，$\lambda_i > 0$，$\sum\lambda_i = 1$）为项数极小的凸组合表示。若 $m \ge n+2$，则 ${\mathbb{R}}^{n+1}$ 中 $m$ 个向量 $(x_i, 1)$ 线性相关，存在不全为零的实数 $c_i$ 满足 $\sum c_i x_i = 0$ 与 $\sum c_i = 0$（不妨设至少有一个 $c_i > 0$）。置 $t_0 \coloneqq \min\{\lambda_i/c_i : c_i > 0\} > 0$，则新系数 $\lambda_i - t_0 c_i \ge 0$ 和为 $1$ 且至少有一项为零，减少项数，矛盾；故 $m \le n+1$。

(2) 对 $X = \{x_1,\dots,x_m\}$（$m \ge n+2$），同理存在不全为零的 $\alpha_i$ 满足 $\sum \alpha_i x_i = 0$ 与 $\sum \alpha_i = 0$。令 $I_+ = \{i : \alpha_i > 0\}$、$I_- = \{i : \alpha_i \le 0\}$，两者均非空且 $A \coloneqq \sum_{i\in I_+}\alpha_i = \sum_{j\in I_-}(-\alpha_j) > 0$。于是公共点 $y \coloneqq \sum_{i\in I_+}(\alpha_i/A)x_i = \sum_{j\in I_-}(-\alpha_j/A)x_j$ 同时属于 $\operatorname{conv}(X_1)$ 与 $\operatorname{conv}(X_2)$。

(3) 由有限交性质，紧集情形归结于有限族 $\mathcal{F}=\{C_1,\dots,C_m\}$，对 $m \ge n+1$ 施归纳。当 $m = n+1$ 时平凡；设对 $m-1$ 成立（$m \ge n+2$），则对每个 $i \in \{1,\dots,m\}$ 可取 $x_i \in \bigcap_{j\neq i} C_j$。对 $\{x_1,\dots,x_m\}$ 应用 Radon 定理 (2) 得划分 $I_1 \sqcup I_2$ 及点 $y \in \operatorname{conv}\{x_i : i\in I_1\} \cap \operatorname{conv}\{x_j : j\in I_2\}$。对任意 $k \in \{1,\dots,m\}$，若 $k \in I_1$ 则一切 $j \in I_2$ 均有 $x_j \in C_k$，由凸性得 $y \in C_k$；若 $k \in I_2$ 则一切 $i \in I_1$ 均有 $x_i \in C_k$，亦得 $y \in C_k$。故 $y \in \bigcap_{k=1}^m C_k$。 $\blacksquare$

> [!IMPORTANT] 定理 7.20（Brunn–Minkowski 不等式、混合体积与 Steiner 公式）
> 记 $\mathcal{K}^n$ 为 ${\mathbb{R}}^n$ 中全体非空紧凸体，$A + B \coloneqq \{a+b : a\in A, b\in B\}$ 为 Minkowski 和。
>
> 1. **Brunn–Minkowski 不等式**：对任意非空紧集 $A, B \subset {\mathbb{R}}^n$，或更一般地对任意使 $A + B$ 可测的非空可测集，恒有
>
> $$
> \operatorname{Vol}_n(A + B)^{1/n} \ge \operatorname{Vol}_n(A)^{1/n} + \operatorname{Vol}_n(B)^{1/n}. \tag{7.13}
> $$
>
>   当 $\operatorname{Vol}_n(A), \operatorname{Vol}_n(B) > 0$ 时，对紧集 $A, B$，等号成立当且仅当 $A, B$ 本身严格为位似凸体，即存在 $\lambda > 0$ 与 $v \in {\mathbb{R}}^n$ 使 $B = \lambda A + v$；对一般可测集，等号成立当且仅当存在位似凸体 $K_A, K_B \in \mathcal{K}^n$ 满足 $A \subseteq K_A$、$B \subseteq K_B$ 且 $\operatorname{Vol}_n(K_A \setminus A) = \operatorname{Vol}_n(K_B \setminus B) = 0$，即只能从位似凸体中删去零测集，而不能在凸体外增添哪怕单个孤立点。取 $B = \varepsilon B_1^n$ 并令 $\varepsilon \to 0^+$，立即给出外 Minkowski 容度的下界：
>
> $$
> \liminf_{\varepsilon \to 0^+} \frac{\operatorname{Vol}_n(A + \varepsilon B_1^n) - \operatorname{Vol}_n(A)}{\varepsilon}
>     \ge n\,\alpha_n^{1/n}\operatorname{Vol}_n(A)^{(n-1)/n},
> $$
>
>   其中 $\alpha_k \coloneqq \operatorname{Vol}_k(B_1^k)$；当 $A$ 为凸体或具光滑、分片光滑边界的紧致区域时，左端外 Minkowski 容度恰等于边界面积 $\operatorname{Area}(\partial A)$，由此得到经典的**欧氏等周不等式** $\operatorname{Area}(\partial A) \ge n\,\alpha_n^{1/n}\operatorname{Vol}_n(A)^{(n-1)/n}$。同时，等价形式 $\operatorname{Vol}_n((1-t)A+tB)^{1/n} \ge (1-t)\operatorname{Vol}_n(A)^{1/n} + t\operatorname{Vol}_n(B)^{1/n}$ 正是欧氏空间满足 $\mathrm{CD}(0,n)$ 条件 (7.9) 的几何源头。
> 2. **混合体积与 Steiner 公式**：对 $K_1,\dots,K_m \in \mathcal{K}^n$ 与 $\lambda_1,\dots,\lambda_m \ge 0$，体积展开为 $n$ 次齐次多项式
>
> $$
> \operatorname{Vol}_n\Bigl(\sum_{i=1}^m \lambda_i K_i\Bigr)
>     = \sum_{i_1,\dots,i_n=1}^m V(K_{i_1},\dots,K_{i_n})\,\lambda_{i_1}\cdots\lambda_{i_n},
> $$
>
>   其中唯一确定的对称非负系数 $V(K_{i_1},\dots,K_{i_n})$ 称为**混合体积**（mixed volume；且满足广义凹性 **Alexandrov–Fenchel 不等式** $V(K_1,K_2,K_3,\dots,K_n)^2 \ge V(K_1,K_1,K_3,\dots,K_n)V(K_2,K_2,K_3,\dots,K_n)$）。特例 $K + r B_1^n$（$r \ge 0$）给出**Steiner 公式**：
>
> $$
> \operatorname{Vol}_n(K + r B_1^n)
>     = \sum_{j=0}^n \binom{n}{j} W_j(K)\,r^j
>     = \sum_{k=0}^n \alpha_{n-k} V_k(K)\,r^{n-k}, \tag{7.14}
> $$
>
>   其中 $W_j(K) \coloneqq V(K,\dots,K,B_1^n,\dots,B_1^n)$（含 $j$ 个单位球）称为横截积分（Quermassintegral），$V_k(K) \coloneqq \frac{\binom{n}{k}}{\alpha_{n-k}}W_{n-k}(K)$ 称为不依赖环境维数的**内蕴体积**（intrinsic volume：$V_n = \operatorname{Vol}_n$，$V_{n-1} = \frac{1}{2}\operatorname{Area}(\partial K)$，$V_0 = \chi(K) = 1$）。

当紧凸体为有限个半空间的交（或等价地，由 Weyl–Minkowski 定理，为有限点集的凸包）时，便得到**凸多胞形**（convex polytope）。若 $0 \in \operatorname{int}(P)$，其极多胞形 $P^\circ \coloneqq \{y\in{\mathbb{R}}^n : \langle x,y\rangle \le 1,\;\forall x\in P\}$ 反序对偶地交换 $i$ 维面与 $(n-1-i)$ 维面。

> [!IMPORTANT] 定理 7.21（凸多胞形：$f/h$-向量、Dehn–Sommerville 方程与 Steinitz 定理）
> 设 $P \subset {\mathbb{R}}^n$ 为 $n$ 维凸多胞形，记 $f_i(P)$ 为其 $i$ 维面的数目（$-1 \le i \le n-1$，约定 $f_{-1}(P) = 1$ 对应空面），称为 $P$ 的**$f$-向量**。
>
> 1. **Euler–Poincaré 公式**：$\sum_{i=0}^{n-1}(-1)^i f_i(P) = 1 - (-1)^n$（$n=3$ 即经典 $V - E + F = 2$）。
> 2. **$h$-向量与 Dehn–Sommerville 方程**：若 $P$ 为**单纯多胞形**（simplicial polytope，每个真维面皆为单纯形；其极对偶恰为每个顶点连出 $n$ 条棱的**简单多胞形**），通过多项式恒等式定义其**$h$-向量** $(h_0,h_1,\dots,h_n)$：
>
> $$
> \sum_{k=0}^n h_k(P)\,t^{n-k}
>     \coloneqq \sum_{i=0}^n f_{i-1}(P)\,(t - 1)^{n-i}.
> $$
>
>   则 $h$-向量满足对称的**Dehn–Sommerville 方程**：
>
> $$
> h_k(P) = h_{n-k}(P), \qquad k = 0, 1, \dots, n. \tag{7.15}
> $$
>
>   （$k=0$ 时 $h_n = h_0 = 1$ 回收 Euler–Poincaré 公式；几何上 $h_k(P)$ 恰为对单纯多胞形 $P$ 的维面作壳剖分时沿 $k$ 条脊面贴合的维面计数，对偶地等于极对偶简单多胞形 $P^\circ$ 沿一般线性高度函数的指标 $k$ 顶点计数，翻转高度函数立得对称性；在第 8.2 节中对简单 Delzant 多胞形 $\Delta$ 对应的辛环面流形 $M_\Delta$，$h_k(\Delta^\circ)$ 又精确等于偶维 Betti 数 $b_{2k}(M_\Delta)$。）
> 3. **Steinitz 定理**：一个有限简单图 $G$ 同构于某个三维凸多胞形的 $1$-骨架（顶点-棱图），当且仅当 $G$ 是**平面图且 $3$-顶点连通的**（planar and $3$-connected）。

最后，用欧氏刚体群 $\mathrm{ISO}(n)$ 的不变测度对几何相交数求平均，可得连接度量几何、凸几何与调和分析的积分几何核心定理。

> [!IMPORTANT] 定理 7.22（积分几何：Crofton 公式、Hadwiger 赋值定理与 Radon 变换）
> 1. **Crofton 公式**：在 ${\mathbb{R}}^2$ 上用 $(\theta, p) \in [0,\pi)\times{\mathbb{R}}$ 参数化仿射直线 $L(\theta, p) = \{x\cos\theta + y\sin\theta = p\}$，其刚体不变测度为 $\mathrm{d} L = \mathrm{d} p\,\mathrm{d}\theta$。对任意可求长参数曲线 $\gamma\colon [a, b] \to {\mathbb{R}}^2$，记计重数的交点数 $n_\gamma(L) \coloneqq \#\{t \in [a, b] : \gamma(t) \in L\}$，则
>
> $$
> \operatorname{Length}(\gamma) = \frac{1}{2}\int_0^\pi\int_{-\infty}^\infty
>       n_\gamma\bigl(L(\theta, p)\bigr)\,\mathrm{d} p\,\mathrm{d}\theta.
> $$
>
>   特别当 $\gamma$ 为简单可求长曲线时，$n_\gamma(L)$ 即像集交点数 $\#(\gamma([a,b]) \cap L)$，左端亦等于一维 Hausdorff 测度 $\mathcal{H}^1(\gamma([a,b]))$。高维推广中，关于仿射 $(n-k)$-平面的刚体不变测度积分交点/相交示性数即可精确重构第 $k$ 内蕴体积 $V_k$。
> 2. **Hadwiger 赋值定理**：称泛函 $\mu\colon \mathcal{K}^n \to {\mathbb{R}}$ 为**赋值**（valuation），若对一切满足 $K\cup L \in \mathcal{K}^n$ 的凸体成立有限可加律 $\mu(K\cup L) + \mu(K\cap L) = \mu(K) + \mu(L)$（含 $\mu(\emptyset)=0$）。则任意关于 Hausdorff 度量连续且在欧氏刚体群 $\mathrm{ISO}(n)$ 下不变的赋值 $\mu$，必唯一表示为 $(n+1)$ 个内蕴体积 (7.14) 的线性组合：
>
> $$
> \mu(K) = \sum_{k=0}^n c_k\, V_k(K) \qquad (c_k \in {\mathbb{R}}).
> $$
> 3. **Radon 变换与反演公式**：对速降函数 $f \in \mathcal{S}({\mathbb{R}}^n)$，定义其沿全体仿射超平面 $H(\omega, s) = \{x\in{\mathbb{R}}^n : \langle x,\omega\rangle = s\}$（$\omega\in S^{n-1},\, s\in{\mathbb{R}}$）的**Radon 变换**与对偶反投影算子 $\mathcal{R}^*$：
>
> $$
> \begin{aligned}
> (\mathcal{R} f)(\omega, s) &\coloneqq \int_{\langle x,\omega\rangle = s} f(x)\,\mathrm{d}\mathcal{H}^{n-1}(x), \\
>     (\mathcal{R}^* g)(x) &\coloneqq \int_{S^{n-1}} g\bigl(\omega, \langle x,\omega\rangle\bigr)\,\mathrm{d}\omega.
> \end{aligned}
> $$
>
>   由**Fourier 切片定理**（对变量 $s$ 作一维 Fourier 变换得 $\widehat{\mathcal{R} f}(\omega, \sigma) = \hat f(\sigma\omega)$）与极坐标 Fourier 反演，成立精确反演公式：
>
> $$
> f = \frac{1}{2(2\pi)^{n-1}}\,(-\Delta)^{\frac{n-1}{2}}(\mathcal{R}^* \mathcal{R} f). \tag{7.16}
> $$
>
>   当 $n$ 为奇数时，$(-\Delta)^{(n-1)/2}$ 为纯局部微分算子；当 $n$ 为偶数时则涉及非局部 Hilbert 变换核，该反演公式正是层析重建与对称空间积分几何的分析基础。

> [!NOTE] 三层曲率观的统一谱系与 $\mathrm{RCD}(K,N)$ 展望
> 本章完成了“微分曲率 $\to$ 比较曲率 $\to$ 传输曲率”的两次概念跃迁。下表对比三套框架的结构特征：
>
>
> {
>
> | **维度** | **光滑黎曼几何** | **Alexandrov 几何** | **LSV 综合曲率** |
| --- | --- | --- | --- |
| 核心对象 | 光滑流形 $(M,g)$ | 长度空间 $(X,d)$ | 度量测度空间 $(X,d,\mathfrak{m})$ |
| 曲率刻画 | $\operatorname{Riem},\operatorname{Sec},\operatorname{Ric}$ | 三角形 / 四点比较 | 熵泛函的 $W_2$-位移凸性 |
| 曲率类型 | 截面、Ricci、标量 | 截面上下界 $\mathrm{CAT}/\mathrm{CBB}$ | Ricci 下界 $\mathrm{CD}(K,N)$ |
| 极限稳定 | 否（塌缩/奇点） | 是（$d_{\mathrm{GH}}$ 极限稳定） | 是（测度 $d_{\mathrm{GH}}$ 稳定） |
> }
>
>
> 需要警惕的是，单纯的 $\mathrm{CD}(K,N)$ 允许**非黎曼的 Finsler 空间**：例如赋以 $\ell_\infty$ 范数的欧氏空间 $({\mathbb{R}}^n, \|\cdot\|_\infty, \mathcal{L}^n)$ 亦满足 $\mathrm{CD}(0, n)$——事实上，对任意严格凸范数 $\|\cdot\|_p$（$1 < p < \infty$），最优传输均沿仿射直线进行，由线性空间中的 Brunn–Minkowski 与 Borell–Brascamp–Lieb 不等式可推出 $({\mathbb{R}}^n, \|\cdot\|_p, \mathcal{L}^n)$ 满足 $\mathrm{CD}(0, n)$，令 $p \to \infty$ 并借助直线最优传输计划的弱极限与 $\mathrm{CD}(0, n)$ 的稳定性，立知 $({\mathbb{R}}^n, \|\cdot\|_\infty, \mathcal{L}^n)$ 同样满足 $\mathrm{CD}(0, n)$；但其度量并不由内积诱导，Cheeger 能量并非二次型。为在非光滑世界精确分离出“无穷小 Hilbert 型”的广义黎曼空间，现代理论在 $\mathrm{CD}(K,N)$ 上追加**无穷小 Hilbert 条件**（即 Sobolev 空间 $W^{1,2}(X,d,\mathfrak{m})$ 是 Hilbert 空间），从而定义**$\mathrm{RCD}(K,N)$ 空间**；在此框架下，Cheeger–Gromoll 分裂定理与光滑 Ricci 极限空间的结构理论得以完整重建。

## 7.4 几何镜像：Gromov–Hausdorff 塌缩与 $\mathrm{CAT}(0)$ 比较检验

——

#### 数值与代码镜像：扁平环面塌缩、对应优化与树/圆周曲率检验

本节用自包含的 `numpy`/`scipy` 程序数值验证本章两大核心定理：(1) 构造离散平坦环面网格 $S^1_1 \times S^1_\varepsilon$ 与圆周 $S^1_1$ 的内蕴距离矩阵，随 $\varepsilon \to 0$ 对比直径下界 $\frac{1}{2}|\operatorname{diam}(X)-\operatorname{diam}(Y)|$ 与投影对应关系给出的上界 $\frac{1}{2}\operatorname{dis}(R_\pi) = \frac{\pi}{2}\varepsilon$，并在 $8\times 4$ 环面上用贪心对齐加坐标下降直接优化对应关系失真度；(2) 在 12 顶点加权树图的最短路度量与 36 点单位圆周 $S^1$ 上随机抽样三元组 $(p, x, y)$ 及测地线段内点 $z \in ]xy[$，计算 $\mathrm{CAT}(0)$ 平方距离缺陷 $\Delta \coloneqq d(p,z)^2 - [(1-t)d(p,x)^2 + t\,d(p,y)^2 - t(1-t)d(x,y)^2]$，直观验证树满足 $\Delta \le 0$ 而 $S^1$ 违背整体 $\mathrm{CAT}(0)$。

——

```python
import numpy as np
from scipy.sparse.csgraph import shortest_path

def circle_dist(n, rad=1.0):
    th = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    diff = np.abs(th[:, None] - th[None, :])
    return rad * np.minimum(diff, 2.0 * np.pi - diff)

def torus_dist(n1, n2, eps):
    d1 = circle_dist(n1, 1.0)
    d2 = circle_dist(n2, eps)
    i1, i2 = np.divmod(np.arange(n1 * n2), n2)
    return np.hypot(d1[i1[:, None], i1[None, :]],
                    d2[i2[:, None], i2[None, :]])

# (1) 扁平环面网格向圆周塌缩的 GH 距离上下界
n1, n2 = 16, 8
DS1 = circle_dist(n1, 1.0)
f_proj = np.repeat(np.arange(n1), n2)
for eps in [0.50, 0.20, 0.05, 0.01]:
    DT = torus_dist(n1, n2, eps)
    lb = 0.5 * abs(DT.max() - DS1.max())
    dis = np.max(np.abs(DT - DS1[np.ix_(f_proj, f_proj)]))
    print(f"eps={eps:4.2f}  diam_lb={lb:.5f}  "
          f"corr_ub={0.5*dis:.5f}")

# 贪心对齐 + 坐标下降优化对应关系 (8x4 环面到 8 点圆周)
D_s = torus_dist(8, 4, 0.10)
D_c = circle_dist(8, 1.0)
asgn = np.full(32, -1)
asgn[0] = 0
for i in range(1, 32):
    seen = np.where(asgn >= 0)[0]
    errs = [np.max(np.abs(D_s[i, seen] - D_c[v, asgn[seen]]))
            for v in range(8)]
    asgn[i] = int(np.argmin(errs))
def calc_dis(a):
    return np.max(np.abs(D_s - D_c[np.ix_(a, a)]))
cur = calc_dis(asgn)
for _ in range(3):
    for i in range(len(asgn)):
        bv, bd = asgn[i], cur
        for v in range(8):
            asgn[i] = v
            if len(np.unique(asgn)) == 8:
                val = calc_dis(asgn)
                if val < bd:
                    bd, bv = val, v
        asgn[i], cur = bv, bd
print(f"opt_ub(eps=0.10)={0.5*cur:.5f}  "
      f"proj_ub={0.5*np.pi*0.10:.5f}")

# (2) 加权树与圆周 S1 上的 CAT(0) 细瘦三角形检验
edges = [(0,1,1.2),(0,2,0.8),(1,3,1.5),(1,4,0.9),
         (2,5,1.1),(2,6,1.4),(3,7,0.7),(4,8,1.3),
         (5,9,1.0),(6,10,0.6),(6,11,1.6)]
W = np.zeros((12, 12))
for u, v, w in edges:
    W[u, v] = W[v, u] = w
D_tree = shortest_path(W, directed=False)

def check_cat0(D, n_tri=800, seed=42):
    rng = np.random.default_rng(seed)
    n, defs = D.shape[0], []
    for _ in range(n_tri):
        p, x, y = rng.choice(n, size=3, replace=False)
        dxy = D[x, y]
        pts = [z for z in range(n) if z not in (x, y)
               and abs(D[x, z] + D[z, y] - dxy) < 1e-9]
        for z in pts:
            t = D[x, z] / dxy
            cmp2 = ((1.0 - t) * D[p, x]**2 + t * D[p, y]**2
                    - t * (1.0 - t) * dxy**2)
            defs.append(D[p, z]**2 - cmp2)
    arr = np.array(defs)
    viol = int((arr > 1e-9).sum())
    return len(arr), viol, arr.min(), arr.max()

ct, vt, mnt, mxt = check_cat0(D_tree)
cc, vc, mnc, mxc = check_cat0(circle_dist(36, 1.0))
print(f"Tree: n={ct} viol={vt} min={mnt:.4f} max={mxt:.2e}")
print(f"S1:   n={cc} viol={vc} min={mnc:.2e} max={mxc:.4f}")
```

实测数值输出如下：

```text
eps=0.50  diam_lb=0.18541  corr_ub=0.78540
eps=0.20  diam_lb=0.03111  corr_ub=0.31416
eps=0.05  diam_lb=0.00196  corr_ub=0.07854
eps=0.01  diam_lb=0.00008  corr_ub=0.01571
opt_ub(eps=0.10)=0.15708  proj_ub=0.15708
Tree: n=1812 viol=0 min=-20.7529 max=1.07e-14
S1:   n=6648 viol=2254 min=-3.55e-15 max=9.7478
```

结果清晰印证了理论断言：(1) 随着细半径 $\varepsilon$ 从 $0.50$ 降至 $0.01$，环面塌缩的投影上界精确服从 $\frac{\pi}{2}\varepsilon$（$0.78540 \to 0.01571$），直径下界服从 $\frac{\pi}{2}(\sqrt{1+\varepsilon^2}-1)$ 阶的 $O(\varepsilon^2)$ 衰减；在不提供投影先验的盲搜优化中，贪心对齐与坐标下降自动找回了精确最优值 $0.15708 = \frac{\pi}{2}\times 0.10$。(2) 在加权树图的 1812 次细瘦三角形检验中违背次数严格为 $0$（最大缺陷为浮点舍入 $1.07\times 10^{-14}$，最小达 $-20.7529$，反映三叉星的强烈负曲率细瘦效应）；相反，单位圆周 $S^1$ 在 6648 次检验中出现 2254 次违背，最大正缺陷达 $+9.7478 \approx \pi^2$（对应近对径测地弧与对侧顶点），直观刻画了“局部平坦却因非单连通而丧失整体 $\mathrm{CAT}(0)$ 性”的拓扑障碍。

## 本章习题

1. **7.1** **[基础]**  设 $(X, d)$ 是完备度量空间，且任意两点 $x, y \in X$ 均存在**中点** $m \in X$（满足 $d(x,m) = d(m,y) = \frac{1}{2}d(x,y)$）。证明 $(X, d)$ 是测地空间；再构造一个不完备的长度空间，使其不是测地空间。
2. **7.2** **[基础]**  对任意非空紧度量空间 $X$ 与单点空间 $\{\mathrm{pt}\}$，证明 $d_{\mathrm{GH}}(X, \{\mathrm{pt}\}) = \frac{1}{2}\operatorname{diam}(X)$；进而利用对应关系失真度证明平坦环面 $T_\varepsilon = S^1_1 \times S^1_\varepsilon$ 满足

$$
\frac{\pi}{2}\bigl(\sqrt{1+\varepsilon^2} - 1\bigr)
\le d_{\mathrm{GH}}(T_\varepsilon, S^1_1)
\le \frac{\pi}{2}\varepsilon.
$$
3. **7.3** **[进阶]**  设 $(X, d)$ 为完备 $\mathrm{CAT}(0)$ 空间，$C \subset X$ 为非空闭凸子集（即连接 $C$ 中任意两点的唯一测地线全落于 $C$ 内）。利用平方距离强凸不等式 (7.4) 证明：对任意 $p \in X$ 存在唯一的最近点 $\pi_C(p) \in C$ 实现 $\operatorname{dist}(p, C)$，且投影映射 $\pi_C\colon X \to C$ 是 $1$-Lipschitz 映射。
4. **7.4** **[进阶]**  设 $L$ 是 $\mathrm{CBB}(k)$ 空间，$G$ 是通过等距变换作用于 $L$ 的紧拓扑群。在轨道空间 $L/G$ 上赋以轨道距离 $d(Gx, Gy) \coloneqq \inf_{g \in G} d_L(x, g\cdot y)$。直接利用四点比较不等式 (7.3) 证明：当 $k \le 0$ 时 $L/G$ 是整体 $\mathrm{CBB}(k)$ 空间；当 $k > 0$ 时 $L/G$ 中任意半径小于 $D_k/4$ 的开球满足 $\mathrm{CBB}(k)$ 比较（从而 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$ 是局部 $\mathrm{CBB}(1)$ 空间）。
5. **7.5** **[挑战]**  设 $(M^n, g)$ 为完备光滑紧黎曼流形，取参考测度 $\mathfrak{m} = \mathrm{d}\operatorname{Vol}_g$。设 $\mu_t = (F_t)_*\mu_0 = \rho_t\,\mathrm{d}\operatorname{Vol}_g$ 为连接光滑正密度测度 $\mu_0, \mu_1$ 的 Brenier–McCann 位移插值，其中 $F_t(x) = \exp_x(-t\nabla\varphi(x))$ 且 $\mathrm{d} F_t$ 在 $[0,1]$ 上光滑非奇异。结合 Jacobian 凹性不等式 (7.10)，完整证明：若 $\operatorname{Ric}_g \ge K g$，则

$$
\frac{\mathrm{d}^2}{\mathrm{d} t^2}\operatorname{Ent}_{\mathfrak{m}}(\mu_t)
\ge K\,W_2(\mu_0, \mu_1)^2,
\qquad \forall\, t \in (0, 1).
$$
6. **7.6** **[编程]**  在区间 $[0,1]$ 上作 $N=40$ 等距网格离散化，设 $\mu_0$ 为 $[0, 0.25]$ 上的均匀分布、$\mu_1$ 为 $[0.25, 1.0]$ 上的均匀分布。编写自包含 Python 程序，调用 `scipy.optimize.linprog` 求解离散 Kantorovich 线性规划得到 $W_2(\mu_0, \mu_1)$ 并与解析精确值 $\sqrt{13/48}$ 对比；随后构造离散位移插值 $\mu_t$（$t \in \{0, 0.25, 0.5, 0.75, 1\}$），计算离散 Boltzmann 熵 $\operatorname{Ent}(\mu_t)$ 并数值验证 $\mathrm{CD}(0,\infty)$ 位移凸不等式 $\operatorname{Ent}(\mu_t) \le (1-t)\operatorname{Ent}(\mu_0) + t\operatorname{Ent}(\mu_1)$。
