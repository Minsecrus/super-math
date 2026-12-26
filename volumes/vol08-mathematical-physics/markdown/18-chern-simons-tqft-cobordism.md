# 第 18 章 Chern–Simons 理论、拓扑量子场论（TQFT）与配边假说

> [!TIP] 不依赖背景度规的量子场论将流形配边范畴函子化为代数与高阶范畴不变量
> 普通量子场论依赖时空度规来定义动能项与能动量张量，关联函数随两点距离衰减或振荡。若作用量完全由微分形式的外积构造而不涉及度规（如三维 Chern–Simons 作用量），则经典能动量张量恒为零，理论在微分同胚下保持不变，物理观测量仅对流形与嵌入链环的拓扑类型敏感。将这类**拓扑量子场论**（topological quantum field theory，简称 TQFT）公理化后，路径积分的切割与粘合性质被精确翻译为对称幺半函子：从定向配边范畴 $\mathbf{Bord}_n^{\mathrm{or}}$ 映向向量空间范畴 ${\mathbf{Vect}}_k$，并可进一步向低余维拓展为 $(\infty, n)$-范畴函子。
>
>   本章将卷一第 12、18 章的对称幺半与高阶范畴语言、卷五第 12–13 章的配边理论与纽结 Jones 多项式，以及第 15–16 章的 WZW 手征代数与规范拓扑汇合成一条连贯主线：先以 Atiyah–Segal 公理完整证明二维 TQFT 与交换 Frobenius 代数的等价性并引入开–闭扩展与二维状态和模型；再推导三维 Chern–Simons 理论的规范变换律、能级量子化、平坦联络模空间与边界手征 WZW 诱导；继而由 Wilson 圈框化反常与绞结关系通达模张量范畴（MTC）、Reshetikhin–Turaev 手术不变量及 Turaev–Viro 平方关系；最后在完全扩展 TQFT 框架下陈述配边假说，将其与紧李群规范 TQFT 及三维凝聚态拓扑序（Toric Code、Ising 与 Fibonacci 任意子）相衔接，并以 Python 数值验证全链路核心恒等式。

## 18.1 Atiyah–Segal 公理与 2D TQFT 的 Frobenius 代数分类

固定域 $k$（以下在复物理理论中常取 $k = {\mathbb{C}}$）。沿用卷一第 12 章记号，${\mathbf{Vect}}_k$ 表示域 $k$ 上向量空间与线性映射构成的对称幺半范畴，幺半积为张量积 $\otimes_k$，单位对象为 $k$，对称辫为翻转同构 $\tau_{U,V}(u \otimes v) \coloneqq v \otimes u$。

### 18.1.1 定向配边范畴与 Atiyah–Segal 公理

设 $n \ge 1$ 为正整数。两个紧致、无边、定向 $(n-1)$-维光滑流形 $E_0, E_1$ 之间的一个**定向 $n$-维配边**（oriented $n$-bordism）$M : E_0 \to E_1$，是一个紧致定向 $n$-维光滑带边流形 $M$ 连同保定向微分同胚 $\partial M \cong \overline{E_0} \sqcup E_1$（其中 $\overline{E_0}$ 表示 $E_0$ 取相反定向），配以边界领口（collar）参数化以便光滑粘合。若存在保定向微分同胚 $\varphi : M \xrightarrow{\sim} M'$ 在边界领口上与恒等映射相容，则称 $M$ 与 $M'$ 等价。

> [!NOTE] 定义 18.1（定向配边范畴与 $n$ 维 TQFT）
> **定向 $n$-维配边范畴**（oriented $n$-dimensional bordism category）$\mathbf{Bord}_n^{\mathrm{or}}$ 是如下对称幺半范畴：
>
> 1. 对象为紧致无边定向 $(n-1)$-维光滑流形（含空流形 $\varnothing$）；
> 2. 态射 $M : E_0 \to E_1$ 为从 $E_0$ 到 $E_1$ 的定向 $n$-维配边的边界相对微分同胚类；态射复合 $M' \circ M$ 由沿共同边界 $E_1$ 光滑粘合 $M \cup_{E_1} M'$ 给出，对象 $E$ 的恒等态射为柱面 $[E \times [0,1]]$；
> 3. 对称幺半结构由不相交并 $\sqcup$ 给出，单位对象为 $\varnothing$，对称辫 $\beta_{E,F} : E \sqcup F \to F \sqcup E$ 由扭转柱面诱导。
>
>   一个**$n$ 维定向拓扑量子场论**（$n$-dimensional oriented TQFT，按 Atiyah–Segal 公理）是一个对称幺半函子
>
> $$
> Z : \bigl(\mathbf{Bord}_n^{\mathrm{or}}, \sqcup, \varnothing\bigr) \longrightarrow \bigl({\mathbf{Vect}}_k, \otimes_k, k\bigr). \tag{18.1}
> $$
>
>   $n$ 维 TQFT 与对称幺半自然变换构成范畴 $\operatorname{Fun}^{\otimes,\mathrm{sym}}(\mathbf{Bord}_n^{\mathrm{or}}, {\mathbf{Vect}}_k)$。特别地，若 $M$ 为闭定向 $n$-流形（视作配边 $\varnothing \to \varnothing$），则 $Z(M) \in \operatorname{End}_k(k) \cong k$ 是仅依赖于 $M$ 的保定向微分同胚类的标量不变量（**配分函数**，partition function）。

尽管目标范畴 ${\mathbf{Vect}}_k$ 允许无限维空间，配边范畴的拓扑对偶性却强制所有态空间自动为有限维，并直接锁定流形乘积与自然变换的刚性结构。

> [!IMPORTANT] 命题 18.2（有限维性、对偶性、维度约化与态射可逆性）
> 设 $Z : \mathbf{Bord}_n^{\mathrm{or}} \to {\mathbf{Vect}}_k$ 为任意 $n$ 维 TQFT。
>
> 1. 对任意对象 $E \in \mathbf{Bord}_n^{\mathrm{or}}$，向量空间 $Z(E)$ 必为有限维，且存在典范同构 $Z(\overline{E}) \cong Z(E)^*$。
> 2. 对任意闭定向 $(n-1)$-流形 $E$，成立 $Z(E \times S^1) = \dim_k Z(E)$。
> 3. （维度约化）对任意紧致闭定向 $r$-流形 $X$（$1 \le r < n$），令 $Z_X(E) \coloneqq Z(E \times X)$、$Z_X(M) \coloneqq Z(M \times X)$，则 $Z_X : \mathbf{Bord}_{n-r}^{\mathrm{or}} \to {\mathbf{Vect}}_k$ 为 $(n-r)$ 维 TQFT。
> 4. 任意对称幺半自然变换 $\Phi : Z \Rightarrow Z'$ 必为自然同构，从而 $\operatorname{Fun}^{\otimes,\mathrm{sym}}(\mathbf{Bord}_n^{\mathrm{or}}, {\mathbf{Vect}}_k)$ 是一个群胚。

**证明.** (1) 记 $U \coloneqq Z(E)$、$V \coloneqq Z(\overline{E})$。将弯曲柱面 $E \times [0,1]$ 分别视作入边为空的配边 $\operatorname{coev}_E : \varnothing \to E \sqcup \overline{E}$ 与出边为空的配边 $\operatorname{ev}_E : \overline{E} \sqcup E \to \varnothing$。由微分同胚不变性（将弯曲柱面拉直的蛇形恒等式，snake identity），有

$$
(\mathrm{id}_E \sqcup \operatorname{ev}_E) \circ (\operatorname{coev}_E \sqcup \mathrm{id}_E) = \mathrm{id}_E, \qquad (\operatorname{ev}_E \sqcup \mathrm{id}_{\overline{E}}) \circ (\mathrm{id}_{\overline{E}} \sqcup \operatorname{coev}_E) = \mathrm{id}_{\overline{E}}.
$$

  施加对称幺半函子 $Z$，得线性映射 $\gamma \coloneqq Z(\operatorname{coev}_E) : k \to U \otimes_k V$ 与双线性配对 $\langle -, - \rangle \coloneqq Z(\operatorname{ev}_E) : V \otimes_k U \to k$。张量积定义保证 $\gamma(1)$ 为有限和 $\sum_{i=1}^m u_i \otimes v_i$（$u_i \in U, v_i \in V$）。第二条蛇形恒等式化为对任意 $v \in V$，

$$
v = \sum_{i=1}^m \langle v, u_i \rangle\, v_i,
$$

  故有限集 $\{v_1, \dots, v_m\}$ 张成 $V$，即 $\dim_k V < \infty$；第一条蛇形恒等式同理给出 $u = \sum_{i=1}^m \langle v_i, u \rangle\, u_i$，故 $\dim_k U < \infty$。进一步，映射 $\psi : V \to U^*$、$\psi(v)(u) \coloneqq \langle v, u \rangle$ 以 $f \mapsto \sum_{i=1}^m f(u_i)\, v_i$ 为双边逆，故 $Z(\overline{E}) \cong Z(E)^*$。

  (2) 将 $E \times S^1$ 分解为复合 $\operatorname{ev}_E \circ \beta_{E, \overline{E}} \circ \operatorname{coev}_E : \varnothing \to \varnothing$。取 $U = Z(E)$ 的一组基 $\{e_i\}_{i=1}^d$ 及 $V \cong U^*$ 的对偶基 $\{e^i\}_{i=1}^d$，蛇形恒等式蕴含 $\gamma(1) = \sum_{i=1}^d e_i \otimes e^i$。施加对称辫 $\tau_{U,V}$ 与配对 $\langle -, - \rangle$，即得

$$
Z(E \times S^1) = \sum_{i=1}^d \langle e^i, e_i \rangle = \sum_{i=1}^d 1 = \dim_k Z(E).
$$

  (3) 笛卡尔积 $(-)\times X$ 保持边界定向规则 $\partial(M \times X) = (\partial M) \times X$、粘合复合与不相交并 $(E_1 \sqcup E_2)\times X \cong (E_1 \times X) \sqcup (E_2 \times X)$，因而是对称幺半函子 $\mathbf{Bord}_{n-r}^{\mathrm{or}} \to \mathbf{Bord}_n^{\mathrm{or}}$，与 $Z$ 复合立得 $(n-r)$ 维 TQFT。

  (4) 设 $\Phi : Z \Rightarrow Z'$ 为对称幺半自然变换。因每个对象 $E$ 在 $\mathbf{Bord}_n^{\mathrm{or}}$ 中皆有对偶 $\overline{E}$，对 $\operatorname{coev}_E$ 与 $\operatorname{ev}_E$ 运用 $\Phi$ 的自然性与幺半性，可知 $\Phi_{\overline{E}}$ 对应的对偶映射 $(\Phi_{\overline{E}})^* : Z'(E) \to Z(E)$ 恰好是 $\Phi_E : Z(E) \to Z'(E)$ 的双边逆。例如对任意 $u \in Z(E)$，利用 $\Phi$ 保 $\gamma$ 与 $\langle -, - \rangle$：

$$
\bigl(\Phi_{\overline{E}}^*\circ \Phi_E\bigr)(u) = \sum_i \langle \Phi_{\overline{E}}(v_i), \Phi_E(u) \rangle'\, u_i = \sum_i \langle v_i, u \rangle\, u_i = u,
$$

  另一方向同理，故每个分量 $\Phi_E$ 均为线性同构。 $\blacksquare$

### 18.1.2 二维 TQFT 与交换 Frobenius 代数的等价定理

在 $n = 2$ 时，任意紧致无边定向 $1$-流形均保定向微分同胚于有限个定向圆周 $S^1$ 的不相交并，故 $\mathbf{Bord}_2^{\mathrm{or}}$ 的对象由单一对象 $S^1$ 经 $\sqcup$ 自由生成。

> [!NOTE] 定义 18.3（Frobenius 代数）
> 域 $k$ 上的一个**Frobenius 代数**（Frobenius algebra）是一个五元组 $(A, \mu, \eta, \Delta, \varepsilon)$，其中：
>
> 1. $(A, \mu : A \otimes_k A \to A,\, \eta : k \to A)$ 是带单位元 $1_A \coloneqq \eta(1)$ 的结合 $k$-代数；
> 2. $(A, \Delta : A \to A \otimes_k A,\, \varepsilon : A \to k)$ 是带余单位的余结合 $k$-余代数，即 $(\Delta \otimes \mathrm{id}_A)\circ \Delta = (\mathrm{id}_A \otimes \Delta)\circ \Delta$ 与 $(\varepsilon \otimes \mathrm{id}_A)\circ \Delta = \mathrm{id}_A = (\mathrm{id}_A \otimes \varepsilon)\circ \Delta$；
> 3. 乘法与余乘法满足**Frobenius 关系**（Frobenius relation）：
>
> $$
> (\mu \otimes \mathrm{id}_A)\circ (\mathrm{id}_A \otimes \Delta) = \Delta \circ \mu = (\mathrm{id}_A \otimes \mu)\circ (\Delta \otimes \mathrm{id}_A). \tag{18.2}
> $$
>
>   若 $\mu \circ \tau_{A,A} = \mu$，称 $A$ 为**交换 Frobenius 代数**（由式 (18.2) 自动蕴含余交换性 $\tau_{A,A}\circ \Delta = \Delta$）；若仅满足 $\varepsilon(ab) = \varepsilon(ba)$，称 $A$ 为**对称 Frobenius 代数**（symmetric Frobenius algebra）。Frobenius 代数的态射要求同时保持代数与余代数结构；全体交换 Frobenius 代数构成范畴 $\mathbf{cFrob}_k$。

等价地，称 $(A, \mu, \eta, \langle -, - \rangle)$ 为带非退化结合不变双线性型（即 $\langle ab, c \rangle = \langle a, bc \rangle$）的有限维带单位结合代数，即可由 $\langle a, b \rangle \coloneqq \varepsilon(ab)$ 与 $\varepsilon(a) \coloneqq \langle a, 1_A \rangle$ 相互转化：给定 $\langle -, - \rangle$，其有限维非退化性唯一确定余配对 $c \coloneqq \sum_i e_i \otimes e^i \in A \otimes_k A$（满足 $\sum_i \langle a, e_i \rangle e^i = a = \sum_i e_i \langle e^i, a \rangle$），进而定义 $\Delta(a) \coloneqq \sum_i a e_i \otimes e^i = \sum_i e_i \otimes e^i a$ 即可逐项验证余结合、余单位与 Frobenius 关系 (18.2)。反之，从式 (18.2) 出发，设 $c \coloneqq \Delta(1_A) = \sum_i u_i \otimes v_i$，则对任意 $a \in A$，

$$
\sum_i \varepsilon(a u_i)\, v_i = (\varepsilon \otimes \mathrm{id}_A)\circ (\mu \otimes \mathrm{id}_A)\circ (\mathrm{id}_A \otimes \Delta)(a \otimes 1_A) = (\varepsilon \otimes \mathrm{id}_A)(\Delta(a)) = a,
$$

从而配对 $\langle a, b \rangle = \varepsilon(ab)$ 非退化，且 $A$ 自动为有限维。Frobenius 关系 (18.2) 的交换图表述如下：

![矢量示意图](./figures/tikz-95d8f9e6a4.svg)

![矢量示意图](./figures/tikz-60b34cd0ad.svg)

> [!IMPORTANT] 定理 18.4（2D TQFT 的 Frobenius 代数分类）
> 评估函子 $\mathrm{Ev}_{S^1} : Z \mapsto Z(S^1)$ 给出群胚等价
>
> $$
> \operatorname{Fun}^{\otimes,\mathrm{sym}}\bigl(\mathbf{Bord}_2^{\mathrm{or}},\, {\mathbf{Vect}}_k\bigr) \simeq \mathbf{cFrob}_k. \tag{18.3}
> $$
>
>   此外，记 $H \coloneqq (\mu \circ \Delta)(1_A) \in A$ 为**柄算子元**（handle element），则对任意亏格为 $g \ge 0$ 的闭连通定向曲面 $\Sigma_g$，对应的配分函数精确为
>
> $$
> Z(\Sigma_g) = \varepsilon(H^g) = \operatorname{Tr}_A\bigl(L_H^{g-1}\bigr) \quad (g \ge 1), \tag{18.4}
> $$
>
>   其中 $L_H(a) \coloneqq H a$ 为左乘算子；特别地，$Z(S^2) = \varepsilon(1_A)$，$Z(T^2) = \dim_k A$。

**证明.** 证明分三步：生成元与关系的 Morse 分解、函子构造与等价性验证、以及闭曲面求值。

  **第一步：$\mathbf{Bord}_2^{\mathrm{or}}$ 的生成元与关系。**对任意紧致定向二维配边 $M : (S^1)^{\sqcup p} \to (S^1)^{\sqcup q}$，取边界上恒为常数的 Morse 函数 $f : M \to [0, 1]$，微扰使所有临界点位于互异临界值处。将 $[0,1]$ 在非临界值处切分，每个含单个临界点的薄片经保定向微分同胚仅对应四种基本配边（与若干平行柱面 $\mathrm{id}_{S^1}$ 的不相交并）：
  (1) 指标 $0$ 临界点（极小值）：圆盘帽 $\eta_{\mathrm{top}} : \varnothing \to S^1$；
  (2) 指标 $2$ 临界点（极大值）：倒置圆盘 $\varepsilon_{\mathrm{top}} : S^1 \to \varnothing$；
  (3) 指标 $1$ 鞍点（二合一裤管）：$\mu_{\mathrm{top}} : S^1 \sqcup S^1 \to S^1$；
  (4) 指标 $1$ 鞍点（一分二倒裤管）：$\Delta_{\mathrm{top}} : S^1 \to S^1 \sqcup S^1$。
  配合对称幺半范畴自带的恒等柱面 $\mathrm{id}_{S^1}$ 与扭转柱面 $\beta_{S^1, S^1}$，这四个基本配边在复合与 $\sqcup$ 下生成全部二维配边。

  进一步，二维紧致定向配边的相对边界微分同胚类由各连通分支的亏格以及每条带标号的入、出圆周所属的分支唯一确定。任意两种将同一配边分解为基本生成元的方案，经 Morse 理论中的 Cerf 路径（临界值交换与指标消去）均可化归为如下完备关系集：
  (i) 单位与余单位律（指标 $0$/$1$ 与 $1$/$2$ 临界点消去）：$\mu_{\mathrm{top}} \circ (\eta_{\mathrm{top}} \sqcup \mathrm{id}) = \mathrm{id} = \mu_{\mathrm{top}} \circ (\mathrm{id} \sqcup \eta_{\mathrm{top}})$ 及对偶余单位律；
  (ii) 交换与余交换律（将裤管的两条裤腿经三维空间光滑半转）：$\mu_{\mathrm{top}} \circ \beta_{S^1, S^1} = \mu_{\mathrm{top}}$ 及 $\beta_{S^1, S^1} \circ \Delta_{\mathrm{top}} = \Delta_{\mathrm{top}}$；
  (iii) 结合律与余结合律（四孔球面 $\Sigma_{0, 3 \to 1}$ 沿不同闭曲线切分为两对裤管）；
  (iv) Frobenius 关系（四孔球面 $\Sigma_{0, 2 \to 2}$ 存在三种互相等价的裤管切分）：

$$
(\mu_{\mathrm{top}} \sqcup \mathrm{id}) \circ (\mathrm{id} \sqcup \Delta_{\mathrm{top}}) = \Delta_{\mathrm{top}} \circ \mu_{\mathrm{top}} = (\mathrm{id} \sqcup \mu_{\mathrm{top}}) \circ (\Delta_{\mathrm{top}} \sqcup \mathrm{id}).
$$

  这是因为任意连通带边曲面 $\Sigma_{g, p \to q}$ 可利用 (i)–(iv) 唯一化为**标准范式**（normal form）：先以迭代 $\mu_{\mathrm{top}}$ 将 $p$ 个入圆周合并为单个圆周（$p = 0$ 时置 $\eta_{\mathrm{top}}$），继而串接 $g$ 个“柄算子” $H_{\mathrm{top}} \coloneqq \mu_{\mathrm{top}} \circ \Delta_{\mathrm{top}} : S^1 \to S^1$，最后以迭代 $\Delta_{\mathrm{top}}$ 分裂为 $q$ 个出圆周（$q = 0$ 时置 $\varepsilon_{\mathrm{top}}$）。利用交换律与 Frobenius 关系可将任意两裤管与倒裤管之复合压回标准范式，故 (i)–(iv) 构成 $\mathbf{Bord}_2^{\mathrm{or}}$ 作为自由对称幺半范畴的完整定义关系。

  **第二步：群胚等价。**给定任意 2D TQFT $Z$，令 $A \coloneqq Z(S^1)$，并将 $\mu, \eta, \Delta, \varepsilon$ 分别定义为 $Z$ 在四个基本配边上的像，则 (i)–(iv) 直接转化为 $A \in \mathbf{cFrob}_k$ 的全部公理；对称幺半自然变换 $\Phi : Z \Rightarrow Z'$ 在 $S^1$ 上的分量 $\Phi_{S^1} : Z(S^1) \to Z'(S^1)$ 因自然性必与 $\mu, \eta, \Delta, \varepsilon$ 交换，恰为 $\mathbf{cFrob}_k$ 中的态射（由命题 18.2(4) 自动为同构）。反之，由 $\mathbf{Bord}_2^{\mathrm{or}}$ 的生成元与关系泛性质，任给 $A \in \mathbf{cFrob}_k$，必存在在对称幺半自然同构意义下唯一的对称幺半函子 $Z_A : \mathbf{Bord}_2^{\mathrm{or}} \to {\mathbf{Vect}}_k$ 使 $Z_A(S^1) = A$。保持四个结构映射的同构按张量幂唯一延拓，因其与所有生成元交换，所得变换自然。从而 $\mathrm{Ev}_{S^1}$ 本质满且全忠实，诱导群胚等价 (18.3)。

  **第三步：闭曲面公式。**由标准范式，闭定向亏格 $g$ 曲面 $\Sigma_g$ 分解为 $\varepsilon_{\mathrm{top}} \circ H_{\mathrm{top}}^g \circ \eta_{\mathrm{top}}$。在代数 $A$ 中，由 Frobenius 关系 (18.2)，对任意 $a \in A$ 有

$$
(\mu \circ \Delta)(a) = \mu\bigl(\Delta(a \cdot 1_A)\bigr) = \mu\bigl((L_a \otimes \mathrm{id}_A)(\Delta(1_A))\bigr) = a \cdot (\mu\circ \Delta)(1_A) = a H = H a,
$$

  即柄算子 $Z(H_{\mathrm{top}}) = \mu \circ \Delta$ 恰好是乘以元素 $H = (\mu\circ\Delta)(1_A)$ 的算子 $L_H$。因此 $Z(\Sigma_g) = \varepsilon(L_H^g(1_A)) = \varepsilon(H^g)$。对 $g \ge 1$，取 $A$ 的基 $\{e_i\}$ 与对偶基 $\{e^i\}$，则 $\Delta(1_A) = \sum_i e_i \otimes e^i$ 且 $H = \sum_i e_i e^i$，于是

$$
\varepsilon(H^g) = \sum_i \varepsilon(e_i e^i H^{g-1}) = \sum_i \langle e^i, H^{g-1} e_i \rangle = \operatorname{Tr}_A(L_H^{g-1}),
$$

  特别地 $g = 0$ 时 $Z(S^2) = \varepsilon(1_A)$，$g = 1$ 时 $Z(T^2) = \operatorname{Tr}_A(\mathrm{id}_A) = \dim_k A$。 $\blacksquare$

#### 例 18.5（典型交换 Frobenius 代数与非 Frobenius 反例）


1. **有限阿贝尔群代数与半单代数**：对有限阿贝尔群 $G$，令 $A = k[G]$ 并取 $\varepsilon(g) = \delta_{g, 1}$（见习题 18.1）。一般地，若 $A \cong \bigoplus_{\alpha=1}^r {\mathbb{C}} e_\alpha$ 为复有限维半单交换代数（$e_\alpha e_\beta = \delta_{\alpha\beta} e_\alpha$），任意满足 $\lambda_\alpha \coloneqq \varepsilon(e_\alpha) \neq 0$ 的线性泛函均赋予 $A$ 交换 Frobenius 结构，此时 $\Delta(e_\alpha) = \lambda_\alpha^{-1} e_\alpha \otimes e_\alpha$，$H = \sum_\alpha \lambda_\alpha^{-1} e_\alpha$，闭曲面值为 $Z(\Sigma_g) = \sum_{\alpha=1}^r \lambda_\alpha^{1-g}$。
2. **闭流形 de Rham 上同调**：设 $X$ 为偶数 $d$ 维紧致定向闭流形，则 $A = \bigoplus_{p=0}^d H_{\mathrm{dR}}^p(X)$ 在楔积与 Poincaré 对偶配对 $\langle \alpha, \beta \rangle = \int_X \alpha \wedge \beta$ 下满足 $\alpha \wedge \beta = (-1)^{pq} \beta \wedge \alpha$，构成 ${\mathbb{Z}}_2$-分次超向量空间范畴 $\mathbf{sVect}_{\mathbb{R}}$ 中的交换 Frobenius 代数（对应拓扑扭曲二维 $\sigma$-模型的经典上同调环）。
3. **非半单局部环（Landau–Ginzburg 模型）**：对孤立奇点势函数 $W(x) = \frac{x^{m+1}}{m+1}$，Milnor 环 $A = {\mathbb{C}}[x]/(x^m)$ 配留数泛函 $\varepsilon(f) = \operatorname{Res}_{x=0}\frac{f(x)\,\mathrm{d} x}{x^m}$（即取 $x^{m-1}$ 系数）是非半单交换 Frobenius 代数，其柄元 $H = m x^{m-1}$ 满足 $H^2 = 0$（当 $m \ge 2$），故 $Z(\Sigma_g) = 0$ 对所有 $g \ge 2$。
4. **反例（上三角矩阵代数）**：令 $T_2(k)$ 为 $2\times 2$ 上三角矩阵代数。以 $S_1, S_2$ 记 $E_{11}, E_{22}$ 分别作用为恒等的两个一维单左模，比较左模的极小子模之和（底，socle）：$T_2(k)$ 的底为 $k E_{11} \oplus k E_{12} \cong S_1 \oplus S_1$，而对偶左模 $T_2(k)^*$ 的底为 $S_1 \oplus S_2$，故 $T_2(k) \not\cong T_2(k)^*$ 作为左 $T_2(k)$-模，不存在任何非退化不变双线性配对使其成为 Frobenius 代数。

### 18.1.3 开–闭 2D TQFT、知识 Frobenius 代数与二维状态和模型

若在二维配边中同时允许闭区间 $I = [0,1]$ 与圆周 $S^1$ 作为对象，配边曲面则包含“自由边界”（对应边界共形场论中的 D-膜边界条件）与“粘合边界”，由此得到**开–闭二维配边范畴** $\mathbf{Bord}_2^{\mathrm{oc}}$。其对称幺半函子 $Z : \mathbf{Bord}_2^{\mathrm{oc}} \to {\mathbf{Vect}}_k$ 等价于一个**知识 Frobenius 代数**（knowledgeable Frobenius algebra）$(C, A, \iota, \iota^*)$：其中闭弦扇区 $C = Z(S^1)$ 为交换 Frobenius 代数，开弦扇区 $A = Z(I)$ 为对称 Frobenius 代数（无需交换），拉链映射 $\iota : C \to Z(A) \subset A$ 为映入中心的单位代数同态，反拉链 $\iota^* : A \to C$ 为 $\iota$ 关于 Frobenius 配对的伴随映射（$\langle \iota(c), a \rangle_A = \langle c, \iota^*(a) \rangle_C$），且双边界柱面在闭道与开道两种切分下的等价性给出**Cardy 条件**（呼应第 15 章边界 CFT）：

$$
\iota \circ \iota^* = \mu_A \circ \tau_{A,A} \circ \Delta_A : A \longrightarrow A. \tag{18.5}
$$

若同时允许多个边界标签，开扇区相应提升为态射空间有限维的 **Calabi–Yau 范畴** $\mathcal{B}$。

在几何离散化路径上，二维 TQFT 亦可由三角剖分上的局域张量缩并构造为**二维状态和模型**（2D state-sum model），它是三维 Turaev–Viro 理论的前奏。

> [!IMPORTANT] 命题 18.6（二维状态和模型与 Pachner 移动不变性）
> 设 $B$ 为有限维对称 Frobenius $k$-代数，配对 $\langle a, b \rangle = \lambda(ab)$（$\lambda(ab) = \lambda(ba)$），基 $\{e_i\}_{i=1}^d$，度规 $g_{ij} \coloneqq \lambda(e_i e_j)$（逆矩阵 $g^{ij}$）与循环对称结构张量 $C_{ijk} \coloneqq \lambda(e_i e_j e_k)$。假设 $B$ 是**强可分**（strongly separable，或称特殊对称 Frobenius）的，即柄元满足
>
> $$
> w \coloneqq \mu_B(\Delta_B(1_B)) = \sum_{a, b=1}^d g^{ab}\, e_a e_b = 1_B. \tag{18.6}
> $$
>
>   对闭定向曲面 $\Sigma$ 的任意三角剖分 $\mathcal{T}$，给每个定向三角形 $\triangle$（逆时针边界标号 $(i,j,k)$）赋权重 $C_{ijk}$，给每条内部公共边（两侧定向相反）赋缩并矩阵 $g^{ij}$，定义状态和配分函数
>
> $$
> Z_B(\Sigma; \mathcal{T}) \coloneqq \sum_{\{\text{边标号}\}} \Bigl(\prod_{\triangle \in \mathcal{T}} C_{i_{\triangle} j_{\triangle} k_{\triangle}}\Bigr) \Bigl(\prod_{e \in E(\mathcal{T})} g^{i_e j_e}\Bigr). \tag{18.7}
> $$
>
>   则 $Z_B(\Sigma; \mathcal{T})$ 在二维 Pachner $2$–$2$ 移动（四边形对角线翻转）与 $1$–$3$ 移动（三角形重心细分）下严格不变，因而仅依赖于 $\Sigma$ 的拓扑类型。在 $k = {\mathbb{C}}$ 上，若半单代数 $B \cong \bigoplus_{\alpha=1}^r M_{n_\alpha}({\mathbb{C}})$ 取典范强可分迹 $\lambda(X) \coloneqq \sum_{\alpha=1}^r n_\alpha \operatorname{Tr}_{n_\alpha}(X_\alpha)$，则诱导的闭 2D TQFT 对应其中心 $Z(B)$，且
>
> $$
> Z_B(\Sigma_g) = \sum_{\alpha=1}^r n_\alpha^{2 - 2g}. \tag{18.8}
> $$

**证明.** 首先验证基本缩并恒等式：对任意 $x, y \in B$，记 $x = \sum_r x^r e_r$，则 $\sum_{p,q} \lambda(x e_p)\, g^{pq}\, \lambda(e_q y) = \sum_{r,p,q} x^r g_{rp} g^{pq} \lambda(e_q y) = \sum_q x^q \lambda(e_q y) = \lambda(xy)$。

  **Pachner $2$–$2$ 移动**：对逆时针外边标号为 $(i,j,k,l)$ 的四边形，两种对角线切分的振幅分别为

$$
\sum_{m,n} C_{ijm} g^{mn} C_{nkl} = \lambda\bigl((e_i e_j) e_k e_l\bigr), \qquad \sum_{m,n} C_{jkm} g^{mn} C_{nli} = \lambda\bigl((e_j e_k) e_l e_i\bigr).
$$

  由结合律与 $\lambda$ 的循环对称性 $\lambda(e_j e_k e_l e_i) = \lambda(e_i e_j e_k e_l)$，两者恒等。

  **Pachner $1$–$3$ 移动**：在逆时针三角形 $(i,j,k)$ 内部加入新顶点并连出三条内边 $(a,a'), (b,b'), (c,c')$，裂分为三个子三角形 $(i,b,a')$、$(j,c,b')$、$(k,a,c')$。连续应用两次基本缩并恒等式与循环对称性：

$$
\begin{aligned}
\sum C_{iba'} C_{jcb'} C_{kac'} g^{aa'} g^{bb'} g^{cc'}
    &= \sum_{a,a'} g^{aa'} \lambda(e_{a'} e_i e_j e_k e_a) \\
    &= \lambda\Bigl(\Bigl(\sum_{a,a'} g^{aa'} e_a e_{a'}\Bigr) e_i e_j e_k\Bigr) = \lambda(w e_i e_j e_k) = C_{ijk},
\end{aligned}
$$

  其中末步用到了强可分条件 $w = 1_B$。由 Pachner 定理，闭曲面的任意两个三角剖分皆可由有限步 $2$–$2$ 与 $1$–$3$（及其逆）移动互化，故 $Z_B(\Sigma; \mathcal{T})$ 与剖分无关。

  对 $B = \bigoplus_\alpha M_{n_\alpha}({\mathbb{C}})$ 与 $\lambda(X) = \sum_\alpha n_\alpha \operatorname{Tr}_{n_\alpha}(X_\alpha)$，在单块 $M_n({\mathbb{C}})$ 的矩阵基 $\{E_{rs}\}$ 下有 $g_{(rs),(tu)} = n \delta_{st}\delta_{ru}$，故 $w = \sum_{r,s} n^{-1} E_{rs} E_{sr} = I_n$，强可分条件成立。限制到中心 $Z(B) = \bigoplus_\alpha {\mathbb{C}} I_{n_\alpha}$ 上，中心幂等元 $I_{n_\alpha}$ 的余单位值为 $\varepsilon(I_{n_\alpha}) = \lambda(I_{n_\alpha}) = n_\alpha^2$，代入例 18.5(1) 公式立得 $Z_B(\Sigma_g) = \sum_\alpha (n_\alpha^2)^{1-g} = \sum_\alpha n_\alpha^{2-2g}$。 $\blacksquare$

## 18.2 三维 Chern–Simons 理论与规范不变性

在三维流形上，不借助任何背景度规即可写出一阶规范作用量——Chern–Simons 泛函。与第 16 章的四维 Yang–Mills 理论不同，三维纯 Chern–Simons 理论不存在局域传播自由度，其全部量子内容编码于拓扑能级、平坦联络模空间与边界手征流代数之中。

### 18.2.1 Chern–Simons 作用量、大规范变换与能级量子化

为与卷五第 15–16 章的主丛联络保持一致，对紧致单连通单李群 $G = \mathrm{SU}(N)$（$N \ge 2$），取李代数 ${\mathfrak{g}} = {\mathfrak{su}}(N)$ 为零迹反 Hermite $N\times N$ 矩阵空间（$X^\dagger = -X$，$\operatorname{Tr} X = 0$），$\operatorname{Tr}$ 为基础表示迹。因闭定向三维流形 $M$ 可平行化且单连通群主丛必平凡，联络可整体写为 $A \in \Omega^1(M, {\mathfrak{g}})$，曲率为 $F_A \coloneqq \mathrm{d} A + A \wedge A$。引入实**能级**（level）$k \in {\mathbb{R}}$，定义**Chern–Simons 3-形式**与**Chern–Simons 作用量**（Chern–Simons action）：

$$
S_{\mathrm{CS}}(A) \coloneqq \frac{k}{4\pi} \int_M \mathrm{CS}(A),
  \qquad
  \mathrm{CS}(A) \coloneqq \operatorname{Tr}\!\left(A \wedge \mathrm{d} A + \frac{2}{3}\, A \wedge A \wedge A\right) \tag{18.9}
$$

（对阿贝尔群 $\mathrm{U}(1)$ 与实 $1$-形式 $a$，对应 $A = ia$ 并取 $S_{\mathrm{CS}}^{\mathrm{U}(1)}(a) \coloneqq \frac{k}{4\pi}\int_M a \wedge \mathrm{d} a$）。因式 (18.9) 仅涉外积与外微分而不含黎曼度规 $g_{\mu\nu}$，形式能动量张量 $T^{\mu\nu} \equiv 0$，且定向反转使 $S_{\mathrm{CS}}$ 变号（破缺宇称 P 与时间反演 T）。反 Hermite 约定下 $S_{\mathrm{CS}}(A) \in {\mathbb{R}}$，路径积分权重 $e^{i S_{\mathrm{CS}}(A)} \in \mathrm{U}(1)$。若取紧致定向四维流形 $W$ 使 $\partial W = M$（因 $\Omega_3^{\mathrm{SO}} = 0$ 总存在）并将 $A$ 延拓至 $W$，直接外微分给出第二 Chern 示性形式 $\mathrm{d}\,\mathrm{CS}(A) = \operatorname{Tr}(F_A \wedge F_A)$，即形式上有 $S_{\mathrm{CS}}(A) = \frac{k}{4\pi}\int_W \operatorname{Tr}(F_A \wedge F_A)$。

> [!IMPORTANT] 定理 18.7（非阿贝尔规范变换律与能级量子化）
> 设 $g : M \to \mathrm{SU}(N)$ 为光滑规范变换，定义左规范作用 $A^g \coloneqq g A g^{-1} - \mathrm{d} g\, g^{-1}$（对应协变外微分 $D_{A^g} = g D_A g^{-1}$ 与曲率 $F_{A^g} = g F_A g^{-1}$）。则 Chern–Simons $3$-形式满足精确恒等式
>
> $$
> \mathrm{CS}(A^g) = \mathrm{CS}(A) + \mathrm{d}\operatorname{Tr}\bigl(g^{-1}\mathrm{d} g \wedge A\bigr) + \frac{1}{3}\operatorname{Tr}\!\left((g^{-1}\mathrm{d} g)^3\right). \tag{18.10}
> $$
>
>   特别地，当 $M$ 为闭定向三维流形时，
>
> $$
> S_{\mathrm{CS}}(A^g) - S_{\mathrm{CS}}(A) = 2\pi k \cdot \deg(g), \qquad \deg(g) \coloneqq \frac{1}{24\pi^2} \int_M \operatorname{Tr}\!\left((g^{-1}\mathrm{d} g)^3\right) \in {\mathbb{Z}}, \tag{18.11}
> $$
>
>   且 $\deg(g)$ 取遍全部整数。因此，量子路径积分振幅 $e^{i S_{\mathrm{CS}}(A)}$ 在大规范变换下不变的充要条件是能级量子化为整数 $k \in {\mathbb{Z}}$。

**证明.** 令右不变 Maurer–Cartan $1$-形式 $\omega \coloneqq \mathrm{d} g\, g^{-1}$ 与共轭联络 $\tilde{A} \coloneqq g A g^{-1}$，则 $A^g = \tilde{A} - \omega$。由 $\mathrm{d}(g^{-1}) = -g^{-1}\mathrm{d} g\, g^{-1} = -g^{-1}\omega$，立即算出 Maurer–Cartan 结构方程 $\mathrm{d}\omega = -\mathrm{d} g \wedge \mathrm{d}(g^{-1}) = \omega \wedge \omega$，以及

$$
\mathrm{d}\tilde{A} = \mathrm{d} g \wedge A g^{-1} + g(\mathrm{d} A)g^{-1} - g A \wedge \mathrm{d}(g^{-1}) = g(\mathrm{d} A)g^{-1} + \omega \wedge \tilde{A} + \tilde{A} \wedge \omega.
$$

  由此 $\mathrm{d} A^g = g(\mathrm{d} A)g^{-1} + \omega\tilde{A} + \tilde{A}\omega - \omega^2$（简写省略 $\wedge$）。展开 $\operatorname{Tr}(A^g \mathrm{d} A^g)$ 并反复运用矩阵值形式的分次迹循环性 $\operatorname{Tr}(\alpha \beta) = (-1)^{pq}\operatorname{Tr}(\beta\alpha)$（$1$-形式越过 $2$-形式不改号）：

$$
\begin{aligned}
\operatorname{Tr}(A^g \mathrm{d} A^g)
    &= \operatorname{Tr}(A\mathrm{d} A) + 2\operatorname{Tr}(\tilde{A}^2\omega) - 3\operatorname{Tr}(\tilde{A}\omega^2) - \operatorname{Tr}(\omega\, g\mathrm{d} A\, g^{-1}) + \operatorname{Tr}(\omega^3), \\
    \frac{2}{3}\operatorname{Tr}\bigl((A^g)^3\bigr)
    &= \frac{2}{3}\operatorname{Tr}(A^3) - 2\operatorname{Tr}(\tilde{A}^2\omega) + 2\operatorname{Tr}(\tilde{A}\omega^2) - \frac{2}{3}\operatorname{Tr}(\omega^3).
\end{aligned}
$$

  两式相加，$\pm 2\operatorname{Tr}(\tilde{A}^2\omega)$ 精确抵消，余下

$$
\mathrm{CS}(A^g) - \mathrm{CS}(A) = -\operatorname{Tr}(\omega\, g\mathrm{d} A\, g^{-1}) - \operatorname{Tr}(\tilde{A}\omega^2) + \frac{1}{3}\operatorname{Tr}(\omega^3).
$$

  另一方面，直接对外微分 $\mathrm{d}\operatorname{Tr}(\omega \tilde{A})$ 计算：

$$
\mathrm{d}\operatorname{Tr}(\omega \tilde{A}) = \operatorname{Tr}\bigl((\mathrm{d}\omega)\tilde{A} - \omega(\mathrm{d}\tilde{A})\bigr) = \operatorname{Tr}\bigl(\omega^2\tilde{A} - \omega g\mathrm{d} A g^{-1} - \omega^2\tilde{A} - \omega\tilde{A}\omega\bigr) = -\operatorname{Tr}(\omega g\mathrm{d} A g^{-1}) - \operatorname{Tr}(\tilde{A}\omega^2),
$$

  其中由 $\operatorname{Tr}(\omega\tilde{A}) = \operatorname{Tr}(\mathrm{d} g\, g^{-1} g A g^{-1}) = \operatorname{Tr}(g^{-1}\mathrm{d} g \wedge A)$ 且 $\operatorname{Tr}(\omega^3) = \operatorname{Tr}((g^{-1}\mathrm{d} g)^3)$，立即导出精确恒等式 (18.10)。

  当 $\partial M = \varnothing$ 时，Stokes 定理消去全微分项 $\mathrm{d}\operatorname{Tr}(g^{-1}\mathrm{d} g \wedge A)$。为证 $\deg(g) \in {\mathbb{Z}}$ 且为满射，在 $G = \mathrm{SU}(2) \cong S^3$ 上取单位映射 $g_0 = \mathrm{id} : S^3 \to \mathrm{SU}(2)$，在点 $I \in \mathrm{SU}(2)$ 附近写 $g_0 = x_0 I + i\sum_{a=1}^3 x_a \sigma_a$（$x_0 = \sqrt{1 - \abs{x}^2}$，定向 $\mathrm{d} x_1 \wedge \mathrm{d} x_2 \wedge \mathrm{d} x_3$），则 $g_0^{-1}\mathrm{d} g_0|_I = i\sum_{a=1}^3 \sigma_a \mathrm{d} x_a$，因 $\sigma_1\sigma_2\sigma_3 = iI$、$\operatorname{Tr}(I) = 2$ 且 $6$ 个排列同号叠加，得 $\operatorname{Tr}((g_0^{-1}\mathrm{d} g_0)^3)|_I = 6 i^3 (2i)\,\mathrm{vol}_{S^3} = 12\,\mathrm{vol}_{S^3}$。利用左不变性及 $\operatorname{Vol}(S^3) = 2\pi^2$，有 $\int_{S^3}\operatorname{Tr}((g_0^{-1}\mathrm{d} g_0)^3) = 24\pi^2$，即 $\deg(g_0) = 1$。对一般 $N \ge 2$，由同伦长正合列知标准块嵌入 $\mathrm{SU}(2) \hookrightarrow \mathrm{SU}(N)$ 诱导同构 $\pi_3(\mathrm{SU}(2)) \xrightarrow{\sim} \pi_3(\mathrm{SU}(N)) \cong {\mathbb{Z}}$，且基础迹拉回不变，故闭流形上 $\frac{1}{24\pi^2}\operatorname{Tr}((g^{-1}\mathrm{d} g)^3)$ 代表 $H^3(\mathrm{SU}(N); {\mathbb{Z}}) \cong {\mathbb{Z}}$ 的生成元，任意光滑映射 $g : M \to \mathrm{SU}(N)$ 皆满足 $\deg(g) \in {\mathbb{Z}}$（且可借助度 $d$ 映射 $M \to S^3 \hookrightarrow \mathrm{SU}(N)$ 实现一切整数）。代入 (18.9) 即得 $S_{\mathrm{CS}}(A^g) - S_{\mathrm{CS}}(A) = \frac{k}{12\pi}(24\pi^2 \deg(g)) = 2\pi k\deg(g)$，故 $e^{i S_{\mathrm{CS}}(A^g)} = e^{i S_{\mathrm{CS}}(A)}$ 当且仅当 $k \in {\mathbb{Z}}$。 $\blacksquare$

对于阿贝尔群 $G = \mathrm{U}(1)$，虽然 $\pi_3(\mathrm{U}(1)) = 0$，但在拓扑非平凡背景通量下仍出现能级量子化。在 $M = S^1 \times S^2$ 上置单位 Dirac 磁通 $\frac{1}{2\pi}\int_{S^2} F = 1$，此时势 $a$ 只能局部定义。设大规范变换为 $a \mapsto a + \mathrm{d}\varphi$，其中 $\mathrm{d}\varphi$ 为全局闭形式，$\int_{S^1}\mathrm{d}\varphi = 2\pi$。用联络 $a_s = a + s\,\mathrm{d}\varphi$ 在 $[0,1]\times M$ 上插值，曲率为 $F+\mathrm{d} s\wedge\mathrm{d}\varphi$，故由四维延拓得作用量之差 $\Delta S = \frac{k}{4\pi}\int_{[0,1]\times M}(F+\mathrm{d} s\wedge\mathrm{d}\varphi)^2=\frac{k}{2\pi}\int_M \mathrm{d}\varphi\wedge F=2\pi k$，要求 $k\in{\mathbb{Z}}$。进一步，若要求配分函数在四维延拓 $S_{\mathrm{CS}}^{\mathrm{U}(1)} = \frac{k}{4\pi}\int_W F \wedge F = \pi k \int_W c_1^2$ 下与所选紧致定向（未必自旋的）四维流形 $W$ 无关，因一般闭定向四维流形（如 ${\mathbb{C}} P^2$）的相交型可为奇数（$\int_{{\mathbb{C}} P^2} c_1^2 = 1$），玻色定向 $\mathrm{U}(1)_k$ TQFT 必须满足偶能级 $k \in 2{\mathbb{Z}}$；而奇数 $k$ 仅在自旋四维流形（偶相交型）上无歧义，定义**自旋 TQFT**（spin TQFT）。

### 18.2.2 平坦联络模空间、环面量子化与边界 WZW 手征代数

对作用量 (18.9) 关于 $A \mapsto A + \delta A$ 取一阶变分，利用分部积分 $\operatorname{Tr}(A \wedge \mathrm{d}\delta A) = \operatorname{Tr}(\delta A \wedge \mathrm{d} A) + \mathrm{d}\operatorname{Tr}(\delta A \wedge A)$ 及 $\operatorname{Tr}(\delta A \wedge A \wedge A)$ 的三项合并，得

$$
\delta S_{\mathrm{CS}}(A) = \frac{k}{2\pi} \int_M \operatorname{Tr}(\delta A \wedge F_A) + \frac{k}{4\pi} \int_{\partial M} \operatorname{Tr}(\delta A \wedge A). \tag{18.12}
$$

> [!IMPORTANT] 命题 18.8（平坦联络模空间与环面正则量子化）
> 以下设 $k\ne 0$。
>
> 1. 在无边流形 $M$ 上，Chern–Simons 作用量的 Euler–Lagrange 运动方程即为**平坦联络方程**（flatness equation）$F_A = \mathrm{d} A + A \wedge A = 0$。
> 2. 在柱面时空 $M = \Sigma \times {\mathbb{R}}$（$\Sigma$ 为闭定向曲面，时间坐标 $t$）中分解 $A = A_t\,\mathrm{d} t + \tilde{A}$、$\mathrm{d} = \mathrm{d} t\,\partial_t + \tilde{\mathrm{d}}$，作用量写为
>
> $$
> S_{\mathrm{CS}}(A) = \frac{k}{4\pi} \int_{{\mathbb{R}}} \mathrm{d} t \int_{\Sigma} \operatorname{Tr}\!\left(2 A_t \tilde{F} - \tilde{A} \wedge \partial_t \tilde{A}\right). \tag{18.13}
> $$
>
>     时间分量 $A_t$ 为拉格朗日乘子，施加 Gauss 定律约束 $\tilde{F} = 0$；对规范群 $\mathcal{G}_\Sigma$ 做辛约化后，约化相空间恰为紧致有限维**平坦联络模空间** ${\mathcal{M}}_{\mathrm{flat}}(\Sigma, G) \coloneqq \operatorname{Hom}(\pi_1(\Sigma), G)/G$，在各光滑分层上配以 Atiyah–Bott 辛形式 $\omega_{\mathrm{AB}}(\delta_1 \tilde{A}, \delta_2 \tilde{A}) = -\frac{k}{2\pi}\int_\Sigma \operatorname{Tr}(\delta_1 \tilde{A} \wedge \delta_2 \tilde{A})$，且经典哈密顿量 $H \equiv 0$。
> 3. 对阿贝尔 $\mathrm{U}(1)_k$（$k \in {\mathbb{Z}}_{>0}$，奇数能级先固定自旋结构）置于环面 $\Sigma = T^2 = S^1 \times S^1$，沿两基本圈 $\gamma_1, \gamma_2$ 的和乐算符 $W_j \coloneqq \exp\bigl(i\oint_{\gamma_j} a\bigr)$（$j = 1, 2$）经适当相位归一化后满足有限 Heisenberg–Weyl 代数
>
> $$
> W_1 W_2 = e^{-2\pi i / k}\, W_2 W_1, \qquad W_1^k = W_2^k = 1, \tag{18.14}
> $$
>
>     其唯一不可约酉表示维数为 $k$；一般地，在亏格 $g$ 闭曲面上 $\dim {\mathcal{H}}_{\mathrm{U}(1)_k}(\Sigma_g) = k^g$。

**证明.** (1) 由变分公式 (18.12) 在 $\partial M = \varnothing$ 时对任意 $\delta A$ 恒为零，结合 $\operatorname{Tr}$ 在 ${\mathfrak{su}}(N)$ 上非退化立得 $F_A = 0$。

  (2) 将 $A = A_t\mathrm{d} t + \tilde{A}$ 代入 (18.9) 并对空间全微分 $\tilde{\mathrm{d}}\operatorname{Tr}(A_t\tilde{A})$ 在闭曲面 $\Sigma$ 上积分为零，直接得到 (18.13)。作用量中除一阶时间导数项外只剩乘子项。对 $A_t$ 变分得空间平坦约束 $\tilde{F} = 0$，故约化后 $H \equiv 0$，由和乐映射（卷五第 15 章）模去规范等价等价于同态共轭类 $\operatorname{Hom}(\pi_1(\Sigma), G)/G$。一阶动力学项 $-\frac{k}{4\pi}\int \operatorname{Tr}(\tilde{A}\wedge \partial_t\tilde{A})\mathrm{d} t$ 的预辛 $1$-形式为 $\theta(\delta\tilde{A}) = -\frac{k}{4\pi}\int_\Sigma \operatorname{Tr}(\tilde{A}\wedge \delta\tilde{A})$，取外微分 $\omega_{\mathrm{AB}} = \delta\theta$ 即得所述辛形式。

  (3) 对 $\mathrm{U}(1)_k$ 作用量 $S = \frac{k}{4\pi}\int \mathrm{d} t\,\mathrm{d}^2x\,(2 a_0 f_{12} + a_2 \dot{a}_1 - a_1 \dot{a}_2)$，分部积分得动能项 $\frac{k}{2\pi} a_2 \dot{a}_1$，故 $a_1$ 的共轭动量为 $\Pi^1 = \frac{k}{2\pi} a_2$，正则对易关系为 $[a_1(x), a_2(y)] = \frac{2\pi i}{k}\delta^{(2)}(x - y)$。置 $w_j \coloneqq \oint_{\gamma_j} a$（规范周期 $w_j \sim w_j + 2\pi$），因 $\gamma_1, \gamma_2$ 恰横截相交一点（定向相交数 $+1$），在普适覆盖上形式地积分得 $[w_1, w_2] = \frac{2\pi i}{k}$。有限维空间上对易子的迹为零，故只能把指数算符的关系降到量子环面。由 Baker–Campbell–Hausdorff 公式 $e^{i w_1} e^{i w_2} = e^{-[w_1, w_2]} e^{i w_2} e^{i w_1}$，得 $W_1 W_2 = e^{-2\pi i/k} W_2 W_1$；又 $W_2^k$、$W_1^k$ 分别生成大规范变换 $w_1 \mapsto w_1 - 2\pi$ 与 $w_2 \mapsto w_2 + 2\pi$，在不可约表示中为中心相位，可重定 $W_1,W_2$ 的相位使二者皆为恒等，即证式 (18.14)。在不可约表示中，$W_1$ 特征值构成公比 $e^{2\pi i/k}$ 的循环轨道 $\{\ket{0}, \dots, \ket{k-1}\}$，$W_1\ket{n} = e^{2\pi i n/k}\ket{n}$、$W_2\ket{n} = \ket{n - 1 \bmod k}$，维数恒为 $k$。在 $\Sigma_g$ 上，$H_1(\Sigma_g; {\mathbb{Z}}) \cong {\mathbb{Z}}^{2g}$ 分解为 $g$ 组互不相交的辛对偶圈对 $(\alpha_r, \beta_r)$，对应 $g$ 个相互对易的同构代数之张量积，故态空间维数为 $k^g$。 $\blacksquare$

当三维流形 $M$ 存在非空边界 $\partial M$ 时，变分公式 (18.12) 的边界项不再自动消失，须施加相容边界条件；此时原本在体内部纯属规范冗余的自由度在边界上“活化”为动力学手征场，精确重现第 15 章的二维 WZW 共形场论。

> [!IMPORTANT] 命题 18.9（带边流形上的边界手征 WZW 诱导）
> 设 $M = D^2 \times {\mathbb{R}}$，边界为柱面 $\partial M = S^1 \times {\mathbb{R}}$（坐标 $(\varphi, t)$）。在 $\partial M$ 上施加手征边界条件 $A_t|_{\partial M} = 0$（等价于一般光锥条件 $(A_t - v A_\varphi)|_{\partial M} = 0$ 在共动坐标下的表述），并解空间 Gauss 约束 $\tilde{F} = 0$ 为单值规范势 $\tilde{A} = -\tilde{\mathrm{d}} U \cdot U^{-1}$（$U : M \to G$）。代入 Chern–Simons 作用量 (18.9)，体作用量精确化约到边界上的**手征 Wess–Zumino–Witten（WZW）作用量**：
>
> $$
> S_{\mathrm{CS}}(U)
>     = \frac{k}{4\pi} \int_{\partial M} \operatorname{Tr}\!\bigl((U^{-1}\partial_\varphi U)(U^{-1}\partial_t U)\bigr)\,\mathrm{d}\varphi\wedge\mathrm{d} t
>     + \frac{k}{12\pi} \int_M \operatorname{Tr}\!\bigl((U^{-1}\mathrm{d} U)^3\bigr). \tag{18.15}
> $$
>
>   边界保守流 $J(\varphi) \coloneqq \frac{k}{2\pi}\partial_\varphi U\, U^{-1}$ 的 Fourier 模式生成能级为 $k$ 的仿射 Kac–Moody 手征代数 $\widehat{{\mathfrak{g}}}_k$（衔接第 15 章）。

**证明.** 在带边流形 $M = D^2 \times {\mathbb{R}}$ 上重复式 (18.13) 的空间分部积分，保留边界项得

$$
S_{\mathrm{CS}}(A)
    = \frac{k}{4\pi}\int_M \mathrm{d} t \wedge \operatorname{Tr}\!\bigl(2 A_t \tilde{F} - \tilde{A}\wedge \partial_t \tilde{A}\bigr)
    + \frac{k}{4\pi}\int_{\partial M} \mathrm{d} t \wedge \operatorname{Tr}(A_t \tilde{A}).
$$

  由边界条件 $A_t|_{\partial M} = 0$，变分边界项 $\frac{k}{4\pi}\int_{\partial M}\operatorname{Tr}(\delta A \wedge A)$ 与上式边界项同时为零。施加约束 $\tilde{F} = 0$ 并在单连通圆盘 $D^2$ 上写 $\tilde{A} = -\tilde{\mathrm{d}} U\, U^{-1}$，记 $V \coloneqq \partial_t U\, U^{-1}$，则直接微分得 $\partial_t \tilde{A} = -\tilde{\mathrm{d}} V + V\tilde{A} - \tilde{A} V$。与 $\tilde{A}$ 外积并取迹，利用 $\tilde{\mathrm{d}}\tilde{A} = -\tilde{A}\wedge \tilde{A}$ 与 $\operatorname{Tr}(\tilde{A}\wedge V \tilde{A}) = -\operatorname{Tr}(\tilde{A}\wedge\tilde{A}\, V)$，整理得

$$
\begin{aligned}
\operatorname{Tr}(\tilde{A}\wedge \partial_t \tilde{A})
    &= -\operatorname{Tr}(\tilde{A}\wedge \tilde{\mathrm{d}} V) - 2\operatorname{Tr}(\tilde{A}\wedge\tilde{A}\, V) \\
    &= \tilde{\mathrm{d}}\operatorname{Tr}(\tilde{A} V) - \operatorname{Tr}(\tilde{\mathrm{d}}\tilde{A}\, V) - 2\operatorname{Tr}(\tilde{A}\wedge\tilde{A}\, V) \\
    &= \tilde{\mathrm{d}}\operatorname{Tr}(\tilde{A} V) - \operatorname{Tr}(\tilde{A}\wedge\tilde{A}\, V).
\end{aligned}
$$

  注意到 $\mathrm{d} U\, U^{-1} = V\,\mathrm{d} t - \tilde{A}$，故 $\operatorname{Tr}((\mathrm{d} U\, U^{-1})^3) = 3\,\mathrm{d} t \wedge \operatorname{Tr}(\tilde{A}\wedge\tilde{A}\, V)$。利用 Stokes 定理将 $-\frac{k}{4\pi}\int_M \mathrm{d} t\wedge \tilde{\mathrm{d}}\operatorname{Tr}(\tilde{A} V)$ 转为边界积分，代入 $\tilde{A}|_{\partial M} = -(\partial_\varphi U\, U^{-1})\mathrm{d}\varphi$ 及 $\operatorname{Tr}((\partial_\varphi U\, U^{-1})(\partial_t U\, U^{-1})) = \operatorname{Tr}((U^{-1}\partial_\varphi U)(U^{-1}\partial_t U))$，立即导出手征 WZW 作用量 (18.15)。由 (18.15) 的边界一阶辛结构（对应 Kirillov–Kostant 环路群余伴随轨道辛形式），规范变换 $U \mapsto h(\varphi) U$ 的 Noether 荷 $J(\varphi)$ 满足带中心扩张项 $k$ 的仿射 Kac–Moody 对易关系 $\widehat{{\mathfrak{g}}}_k$。 $\blacksquare$

这一**体–边对应**（bulk–boundary correspondence）揭示了三维 Chern–Simons 理论的本质：在二维空间曲面 $\Sigma$ 上，对平坦联络模空间 ${\mathcal{M}}_{\mathrm{flat}}(\Sigma, G)$ 做几何量子化所得的物理 Hilbert 空间 ${\mathcal{H}}(\Sigma)$，自然同构于第 15 章能级 $k$ 的二维手征 WZW 共形场论在 $\Sigma$ 上的**共形块空间**（space of conformal blocks），且选定 $\Sigma$ 上复结构带来的微小依赖性被模空间上的 Hitchin 射影平坦联络吸收，使 ${\mathcal{H}}(\Sigma)$ 成为无度规依赖的拓扑向量空间（差一个手征中心荷相位）。

## 18.3 Wilson 圈、Jones 多项式与 Reshetikhin–Turaev 不变量

要从三维 Chern–Simons 理论中提取纽结、链环与闭三维流形的精细不变量，须引入沿一维闭曲线支撑的非局域规范不变观测量——Wilson 圈，并将其启发式路径积分严格化为模张量范畴上的手术不变量。

### 18.3.1 Wilson 圈、框化反常与 Jones 多项式绞结关系

设 $L = K_1 \cup \dots \cup K_m \subset M$ 为定向三维球面 $M=S^3$ 中的定向光滑链环，为每个分支 $K_r$ 指派紧李群 $G$ 的不可约表示 $R_r$。定义**Wilson 圈算符**（Wilson loop operator）及其拓扑期望值为

$$
W_{R_r}(K_r) \coloneqq \operatorname{Tr}_{R_r}\!\left(\mathcal{P}\exp\!\left(-\oint_{K_r} A\right)\right),
  \qquad
  \bigl\langle W_{R_1,\dots,R_m}(L) \bigr\rangle \coloneqq \frac{Z(S^3; L)}{Z(S^3)}, \tag{18.16}
$$

其中 $Z(M; L) \coloneqq \int \mathcal{D}A\, e^{i S_{\mathrm{CS}}(A)} \prod_{r=1}^m W_{R_r}(K_r)$。为正则化单圈自缠绕发散，须为每个分支 $K_r$ 配备沿曲线的无零点法向量场（**框化**，framing），将 $K_r$ 平移为平行拷贝 $K_r^f$ 以把链环视作窄带（ribbon），其自缠绕数由环绕数 $\operatorname{lk}(K_r, K_r^f) \in {\mathbb{Z}}$ 刻画。量子正则化诱发两类**框化反常**（framing anomaly）：(1) 改变流形 $M$ 的 $2$-框化（$p_1$-结构）$+1$ 单位使配分函数乘以 $e^{2\pi i c_- / 24}$，其中 $c_- = \frac{k \dim{\mathfrak{g}}}{k + h^\vee}$ 即第 15 章 Sugawara 中心荷（对 $\mathrm{SU}(2)_k$ 为 $c_- = \frac{3k}{k+2}$）；(2) 将带表示 $R$ 的 Wilson 圈框化增加 $+1$ 单位（右旋扭转一周）使期望值乘以**拓扑自旋**（ribbon twist）$\theta_R = e^{2\pi i h_R}$，其中 $h_R = \frac{C_2(R)}{k + h^\vee}$（对 $\mathrm{SU}(2)_k$ 自旋 $j \in \{0, \frac{1}{2}, \dots, \frac{k}{2}\}$ 有 $h_j = \frac{j(j+1)}{k+2}$）。借助切割–粘合与二维共形块维数，即可由 $\mathrm{SU}(2)_k$ Chern–Simons 理论导出卷五第 13 章的 Jones 多项式绞结关系。

> [!IMPORTANT] 定理 18.10（$\mathrm{SU}(2)_k$ Wilson 圈与 Jones 多项式绞结关系）
> 取 $G = \mathrm{SU}(2)$、能级 $k \ge 1$，记量子形变参数 $q \coloneqq e^{\frac{2\pi i}{k+2}}$，并为定向链环 $L \subset S^3$ 的每个分支赋予基础表示 $j = \frac{1}{2}$。
>
> 1. （黑板框化半辫特征值）当 $k\ge 2$ 时，在仅含单个交叉点的三维球体 $B^3$ 边界 $S^2$（带 $4$ 个自旋 $\frac{1}{2}$ 刺孔）上，物理态空间 ${\mathcal{H}}(S^2; \frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2})$ 维数为 $2$（对应融合通道 $\frac{1}{2}\otimes\frac{1}{2} = 0 \oplus 1$）。将两股向右半扭转（正交叉）的辫算子 $R_{1/2, 1/2}$ 在通道 $0, 1$ 上的特征值分别为
>
> $$
> R_{1/2, 1/2}^{0} = -q^{-3/4}, \qquad R_{1/2, 1/2}^{1} = q^{1/4}, \tag{18.17}
> $$
>
>     满足平衡关系 $(R_{1/2,1/2}^c)^2 = \theta_c / \theta_{1/2}^2$（$\theta_0 = 1, \theta_{1/2} = q^{3/4}, \theta_1 = q^2$）。 当 $k=1$ 时态空间为一维，仅保留通道 $0$ 及相应的特征值。
> 2. （绞结关系）记 $L_+, L_-, L_0$ 为仅在一个局部三维球体内分别取正交叉、负交叉与定向平滑解开的三个链环，各取其 Seifert 曲面诱导的框化，此时分支 $K_r$ 的框化数为 $-\sum_{s \neq r}\operatorname{lk}(K_r, K_s)$，对纽结即为零框化。则 Wilson 圈期望值满足
>
> $$
> q\,\bigl\langle W_{1/2}(L_+) \bigr\rangle - q^{-1}\,\bigl\langle W_{1/2}(L_-) \bigr\rangle = \bigl(q^{1/2} - q^{-1/2}\bigr)\bigl\langle W_{1/2}(L_0) \bigr\rangle, \tag{18.18}
> $$
>
>     且平凡结 $U$ 的期望值为 $\langle W_{1/2}(U) \rangle = q^{1/2} + q^{-1/2}$。
> 3. （Jones 多项式精确还原）记 $c(L)$ 为链环 $L$ 的连通分支数。作归一化 $V_L(t) \coloneqq \frac{(-1)^{c(L)-1}}{q^{1/2} + q^{-1/2}}\langle W_{1/2}(L) \rangle$ 并令 $t \coloneqq q^{-1} = e^{-\frac{2\pi i}{k+2}}$，则 $V_L(t)$ 精确满足标准 Jones 绞结关系
>
> $$
> t^{-1} V_{L_+}(t) - t V_{L_-}(t) = \bigl(t^{1/2} - t^{-1/2}\bigr) V_{L_0}(t), \qquad V_U(t) = 1. \tag{18.19}
> $$

**证明.** (1) 在带 $4$ 个刺孔 $j = \frac{1}{2}$ 的球面 $S^2$ 上，由 WZW 融合规则 $\frac{1}{2} \otimes \frac{1}{2} = 0 \oplus 1$（当 $k = 1$ 时仅通道 $0$ 存活，维数为 $1$，下式自动退化成立），共形块空间 ${\mathcal{H}}(S^2; \frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2}) \cong \operatorname{Hom}(\frac{1}{2}\otimes\frac{1}{2}, \frac{1}{2}\otimes\frac{1}{2})$ 在 $k\ge2$ 时维数为 $2$。考察将入边两刺孔逆时针半扭转的辫操作 $B_{\mathrm{bb}} \equiv R_{1/2, 1/2}$：两次半扭转等价于将两股整体右旋一周（施加 $\theta_c$）同时扣除各自框化右旋一周（施加 $\theta_{1/2}^{-2}$），故通道 $c \in \{0, 1\}$ 上必有 $(R_{1/2, 1/2}^c)^2 = \theta_c / \theta_{1/2}^2$。代入 $\theta_0 = 1, \theta_{1/2} = q^{3/4}, \theta_1 = q^2$ 得 $(R^0)^2 = q^{-3/2}$、$(R^1)^2 = q^{1/2}$；在经典极限 $k \to \infty$（$q \to 1$）下，${\mathbb{C}}^2 \otimes {\mathbb{C}}^2 = \Lambda^2({\mathbb{C}}^2) \oplus \operatorname{Sym}^2({\mathbb{C}}^2)$ 中置换算子在反对称单态 $c = 0$ 上取 $-1$、在对称三重态 $c = 1$ 上取 $+1$，由此唯一确定符号 $R_{1/2, 1/2}^0 = -q^{-3/4}$ 与 $R_{1/2, 1/2}^1 = q^{1/4}$。

  (2) 将球体 $B^3$ 内三个构型 $L_+, L_-, L_0$ 视作向量空间 ${\mathcal{H}}(S^2; \frac{1}{2}^{\otimes 4})$ 中的三个态向量，因 Seifert 框化下各框化数与两两环绕数之和 $\sum_r f_r + 2\sum_{r<s}\operatorname{lk}(K_r, K_s) = 0$，其期望值等于黑板框化期望值乘以 $\theta_{1/2}^{-w}$，其中 $w$ 为投影图全部交叉点的符号和。每个正交叉使 $w$ 增加 $1$，故记归一化半扭转算子为 $B \coloneqq \theta_{1/2}^{-1} R_{1/2, 1/2}$，则 $L_+, L_0, L_-$ 分别对应算子 $B, I, B^{-1}$ 作用于同一基准态。当 $k\ge 2$ 时，在通道基 $\{0, 1\}$ 下，

$$
B = \operatorname{diag}\bigl(-q^{-3/2},\, q^{-1/2}\bigr).
$$

  当 $k=1$ 时只取首个对角元。两种情形下 $B$ 均满足 $(B + q^{-3/2} I)(B - q^{-1/2} I) = 0$，即 $B^2 + (q^{-3/2} - q^{-1/2}) B - q^{-2} I = 0$。两端同乘 $q B^{-1}$，得到

$$
q B - q^{-1} B^{-1} = \bigl(q^{1/2} - q^{-1/2}\bigr) I.
$$

  将球体内部态与外部补空间 $S^3 \setminus B^3$ 的态做配对，由于外补流形完全相同，立即导出线性的绞结关系 (18.18)。对于平凡结 $U$，将其放入实心环 $D^2 \times S^1$ 中心再以 $S$-变换粘成 $S^3$，得 $\langle W_{1/2}(U) \rangle = S_{0, 1/2} / S_{0, 0} = \frac{\sin(2\pi/(k+2))}{\sin(\pi/(k+2))} = 2\cos\frac{\pi}{k+2} = q^{1/2} + q^{-1/2}$。

  (3) 注意局部交叉平滑操作使连通分支数改变 $\pm 1$，故 $c(L_+) = c(L_-)$ 而 $(-1)^{c(L_0) - 1} = -(-1)^{c(L_+) - 1}$。将式 (18.18) 两端同乘 $\frac{(-1)^{c(L_+)-1}}{q^{1/2} + q^{-1/2}}$ 并代入 $t = q^{-1}$（于是 $q = t^{-1}$、$-(q^{1/2} - q^{-1/2}) = t^{1/2} - t^{-1/2}$），即精确得到标准 Jones 绞结关系 (18.19)。 $\blacksquare$

#### 例 18.11（右手三叶结 $3_1$ 与 Hopf 链环的精确求值）

  右手三叶结 $3_1$ 是 $2$-股辫群生成元三次方 $\sigma_1^3 \in B_2$ 的闭合（黑板扭数 $w = +3$）。在 $\mathrm{SU}(2)_k$（$k \ge 2$）中，利用通道维数 $d_0 = 1$、$d_{1/2} = q^{1/2} + q^{-1/2}$、$d_1 = q + 1 + q^{-1}$ 与式 (18.17)，黑板框化 Markov 迹给出 $\langle W_{1/2}(3_1^{\mathrm{bb}}) \rangle = d_0 (R_{1/2,1/2}^0)^3 + d_1 (R_{1/2,1/2}^1)^3$。除以框化因子 $\theta_{1/2}^3 = q^{9/4}$，得零框化期望值：

$$
\begin{aligned}
\bigl\langle W_{1/2}(3_1) \bigr\rangle
    &= q^{-9/4}\Bigl(-q^{-9/4} + (q + 1 + q^{-1})\, q^{3/4}\Bigr) \\
    &= -q^{-9/2} + q^{-1/2} + q^{-3/2} + q^{-5/2}
     = (q^{1/2} + q^{-1/2})\bigl(q^{-1} + q^{-3} - q^{-4}\bigr).
\end{aligned}
$$

  除以 $d_{1/2} = q^{1/2} + q^{-1/2}$ 并令 $t = q^{-1}$，精确还原右手三叶结的 Jones 多项式 $V_{3_1}(t) = t + t^3 - t^4$（呼应卷五第 13 章）。类似地，正 Hopf 链环（两分量分别着色为 $j_1, j_2$，各取零框化）对应 $\sigma_1^2$ 闭合，其未归一化配分函数恰为下节的模 $S$-矩阵元 $Z(S^3; H_{j_1, j_2}) = S_{j_1, j_2}$，归一化期望值为 $\langle W_{j_1, j_2}(H) \rangle = S_{j_1, j_2} / S_{0, 0} = \mathcal{D} S_{j_1, j_2}$。

### 18.3.2 模张量范畴、Dehn 手术与 Reshetikhin–Turaev 不变量

三维 Chern–Simons 路径积分虽然极具洞察力，但无限维联络空间上的泛函测度尚难在一般流形上直接构造。Reshetikhin 与 Turaev 将上述 Wilson 圈代数与手术公式公理化为**模张量范畴**上的有限代数计算，赋予三维 TQFT 以完全严格的数学根基。

> [!NOTE] 定义 18.12（模张量范畴（MTC））
> 复数域上的一个**模张量范畴**（modular tensor category，简称 MTC）是一个配备如下结构的有限半单 ${\mathbb{C}}$-线性刚性辫幺半范畴 $\mathcal{C}$（衔接卷一第 12 章）：
>
> 1. **融合结构**：有限单对象代表集 $I = \{0, 1, \dots, r-1\}$，其中 $0 = \mathbf{1}$ 为单幺半单位；张量分解 $a \otimes b \cong \bigoplus_{c \in I} N_{ab}^c\, c$（$N_{ab}^c \in {\mathbb{Z}}_{\ge 0}$ 为**融合系数**），结合同构由满足五边形方程的 $F$-符号（量子 $6j$-符号）给出；每个单对象 $a$ 具唯一对偶 $\bar{a} \in I$ 使 $N_{a\bar{a}}^0 = 1$；
> 2. **带状（Ribbon）辫结构**：辫同构 $c_{a,b} : a \otimes b \xrightarrow{\sim} b \otimes a$（由满足六边形方程的 $R$-符号 $R_{ab}^c$ 编码）与满足平衡关系 $c_{b,a} \circ c_{a,b} = (\theta_a^{-1} \otimes \theta_b^{-1}) \circ \theta_{a \otimes b}$ 的**带状扭转**（ribbon twist）$\theta_a \in {\mathbb{C}}^\times$（$\theta_0 = 1$，$\theta_{\bar{a}} = \theta_a$）；在通道 $c \subset a \otimes b$ 上表现为 $R_{ab}^c R_{ba}^c = \theta_c / (\theta_a \theta_b)$；
> 3. **量子维数与模非退化性**：记 $d_a \coloneqq \operatorname{Tr}_{\mathcal{C}}(\mathrm{id}_a)$ 为**量子维数**（幺正情形下 $d_a > 0$），$\mathcal{D} \coloneqq \sqrt{\sum_{a \in I} d_a^2}$ 为**总量子维数**；定义归一化**模 $S$-矩阵**与**模 $T$-矩阵**为
>
> $$
> S_{ab} \coloneqq \frac{1}{\mathcal{D}} \sum_{c \in I} N_{a\bar{b}}^c\, \frac{\theta_c}{\theta_a \theta_b}\, d_c, \qquad T_{ab} \coloneqq \delta_{ab}\,\theta_a. \tag{18.20}
> $$
>
>     称 $\mathcal{C}$ 为**模的**（modular），若矩阵 $S = (S_{ab})_{a,b \in I}$ 可逆（等价于双辫 $c_{b,a}\circ c_{a,b}$ 非退化，即 Müger 中心平凡 $\mathcal{Z}_2(\mathcal{C}) \simeq {\mathbf{Vect}}_{\mathbb{C}}$）。

对于 $\mathrm{SU}(2)_k$ 模张量范畴，单对象集为 $I = \{0, \frac{1}{2}, 1, \dots, \frac{k}{2}\}$（共 $k + 1$ 个），其模矩阵与融合规则精确由

$$
S_{j_1, j_2} = \sqrt{\frac{2}{k+2}}\sin\!\left(\frac{\pi (2j_1 + 1)(2j_2 + 1)}{k+2}\right), \qquad \theta_j = \exp\!\left(\frac{2\pi i\, j(j+1)}{k+2}\right) \tag{18.21}
$$

给出，量子维数为 $d_j = \frac{\sin(\pi(2j+1)/(k+2))}{\sin(\pi/(k+2))}$，融合规则为截断 Clebsch–Gordan 分解 $j_1 \otimes j_2 = \bigoplus_{j = |j_1 - j_2|}^{\min(j_1 + j_2,\, k - j_1 - j_2)} j$。

> [!IMPORTANT] 定理 18.13（模群表示、Verlinde 公式与 Reshetikhin–Turaev 不变量）
> 设 $\mathcal{C}$ 为幺正模张量范畴，定义**Gauss 和** $p_\pm \coloneqq \sum_{a \in I} d_a^2 \theta_a^{\pm 1}$。
>
> 1. **模群 $\mathrm{SL}_2({\mathbb{Z}})$ 表示**：$S$ 为对称酉矩阵，$C \coloneqq S^2$ 是电荷共轭矩阵（$C_{ab} = \delta_{a, \bar{b}}$，$S^4 = I$），且 $p_+ p_- = \mathcal{D}^2$，从而 $\Theta \coloneqq p_+ / \mathcal{D} \eqqcolon e^{2\pi i c_- / 8}$ 为单位模复数（$c_- \bmod 8$ 称为**手征中心荷**），满足射影模关系
>
> $$
> (S T)^3 = \Theta\, S^2. \tag{18.22}
> $$
>
>     选定 $c_-$ 的一个实数代表，定义平移矩阵 $\widehat{T} \coloneqq e^{-2\pi i c_- / 24} T$，则 $(S\widehat{T})^3 = S^2$ 且 $S^4 = I$，给出 $\mathrm{SL}_2({\mathbb{Z}})$ 的真线性酉表示。
> 2. **Verlinde 公式**：矩阵 $S$ 同步对角化全部融合矩阵 $(N_a)_{bc} \coloneqq N_{ab}^c$，特征值为 $\frac{S_{ax}}{S_{0x}}$，且
>
> $$
> N_{ab}^c = \sum_{x \in I} \frac{S_{ax}\, S_{bx}\, \overline{S_{cx}}}{S_{0x}}. \tag{18.23}
> $$
> 3. **Reshetikhin–Turaev（RT）三维流形不变量**：由 Lickorish–Wallace 定理，任意闭定向连通三维流形 $M$ 皆可表示为沿 $S^3$ 中某个框化链环 $L = L_1 \cup \dots \cup L_m$ 做整数 Dehn 手术所得流形 $M_L$。记 $L$ 的环绕矩阵（对角元为各分量框化数）的符号差为 $\sigma(L) \coloneqq b_+(L) - b_-(L)$，定义
>
> $$
> \mathrm{RT}_{\mathcal{C}}(M_L)
>       \coloneqq \Theta^{-\sigma(L)}\, \mathcal{D}^{-m - 1}
>       \sum_{a_1, \dots, a_m \in I} \Bigl(\prod_{r=1}^m d_{a_r}\Bigr)\bigl\langle W_{a_1, \dots, a_m}(L) \bigr\rangle. \tag{18.24}
> $$
>
>     则 $\mathrm{RT}_{\mathcal{C}}(M_L)$ 在 Kirby I 移动（增添孤立 $\pm 1$-框化平凡结）与 Kirby II 移动（柄滑移）下严格不变，仅依赖于闭三维流形 $M$ 的保定向同胚类（附典范 $2$-框化）。

**证明.** (1)–(2) 记 $\widetilde S=\mathcal D S$。依式 (18.20) 取负向环绕，则将涂色为 $a$ 的闭圈绕过涂色为 $x$ 的直股等价于乘以标量 $\lambda_a^{(x)} \coloneqq \widetilde{S}_{ax} / d_x = S_{ax} / S_{0x}$（因单对象 $x$ 的自同态空间为一维）。将两条同向平行闭圈 $a, b$ 同时绕过直股 $x$，既可按顺序作用得 $\lambda_a^{(x)} \lambda_b^{(x)}$，亦可先将 $a \otimes b$ 融合为 $\bigoplus_c N_{ab}^c c$ 再绕过 $x$ 得 $\sum_c N_{ab}^c \lambda_c^{(x)}$，故

$$
\frac{S_{ax}}{S_{0x}}\frac{S_{bx}}{S_{0x}} = \sum_{c \in I} N_{ab}^c\, \frac{S_{cx}}{S_{0x}},
$$

  即列向量 $(S_{cx})_{c \in I}$ 是融合矩阵 $N_a$ 对应特征值 $S_{ax}/S_{0x}$ 的公共特征向量。以 $d_a$ 加权求和，由 $\sum_a d_a N_{ab}^c = d_b d_c$ 得 $\lambda_b^{(x)}\sum_a d_a\lambda_a^{(x)} = d_b\sum_a d_a\lambda_a^{(x)}$；当 $x \neq 0$ 时，$S$ 可逆使某个 $\lambda_b^{(x)} \neq d_b$，故 $\sum_a d_a \widetilde{S}_{ax} = \mathcal{D}^2\delta_{x,0}$，从而

$$
(S^2)_{xy} = \mathcal{D}^{-2}\sum_{a,c \in I} d_a N_{xy}^c\,\widetilde{S}_{ac} = N_{xy}^0 = \delta_{y,\bar{x}}.
$$

  再由 $\overline{S_{ab}} = S_{a\bar{b}}$ 知 $S$ 为对称酉矩阵。将上述融合特征值等式两端同乘 $S_{0x}\overline{S_{dx}}$ 并对 $x$ 求和，利用酉性即得 Verlinde 公式 (18.23)。又由 (18.20) 及 $\sum_x d_x N_{c\bar x}^y=d_c d_y$ 得

$$
\sum_x S_{0x}S_{cx}\theta_x
    =\frac{1}{\mathcal D^2\theta_c}\sum_{x,y} d_x N_{c\bar x}^y\theta_y d_y
    =\frac{p_+ d_c}{\mathcal D^2\theta_c}.
$$

  据此再用融合特征值等式和 (18.20) 的复共轭式，

$$
(STS)_{ab}=\sum_c N_{ab}^c\sum_x S_{0x}S_{cx}\theta_x
    =\frac{p_+}{\mathcal D^2}\sum_c N_{ab}^c\frac{d_c}{\theta_c}
    =\Theta\,\frac{S_{ab}}{\theta_a\theta_b}.
$$

  故 $S T S = \Theta\, T^{-1} S T^{-1}$。右乘 $T S T$，利用 $S^2=C$ 与 $CT=TC$，得 $(ST)^3 = \Theta\, S^2$。由酉性知 $\abs{\Theta} = 1$，即 $p_+ p_- = \abs{p_+}^2 = \mathcal{D}^2$。代入 $\widehat{T} = e^{-2\pi i c_-/24} T$，相位 $e^{-2\pi i c_-/8}$ 抵消 $\Theta$，故 $(S\widehat{T})^3 = S^2$。

  (3) Kirby 定理保证两个框化链环给出保定向同胚的手术流形当且仅当它们由有限步 Kirby I、II 移动相连。首先核验**Kirby I（稳定化）不变性**：向链环 $L$ 增添一个不与 $L$ 相链的 $(\pm 1)$-框化平凡结 $U_{\pm 1}$ 后，分量数 $m \mapsto m + 1$，环绕矩阵增直和块 $(\pm 1)$ 故 $\sigma \mapsto \sigma \pm 1$，而 $U_{\pm 1}$ 对求和项的乘性贡献恰为

$$
\mathcal{D}^{-1}\sum_{a \in I} d_a \bigl\langle W_a(U_{\pm 1}) \bigr\rangle = \mathcal{D}^{-1}\sum_{a \in I} d_a^2 \theta_a^{\pm 1} = \frac{p_\pm}{\mathcal{D}} = \Theta^{\pm 1},
$$

  正好被前缀 $\Theta^{-\sigma}$ 中新增因子 $\Theta^{\mp 1}$ 精确抵消。其次，**Kirby II（柄滑移）不变性**依赖于所谓 Kirby 色 $\omega \coloneqq \sum_{a \in I} d_a\, a$ 的“吞并性质”（killing property）：当一股着色为 $b$ 的带状线沿着色为 $\omega$ 的闭圈滑过时，利用融合规则的对称性 $N_{a b}^c = N_{c \bar{b}}^a$ 及 $d_a d_b = \sum_c N_{ab}^c d_c$，求和指标重排保持 $\sum_a d_a \langle W_a \cdots \rangle$ 严格不变；且由 $S$ 非退化，单环 $\omega$ 绕任意单对象 $x$ 的值为 $\sum_a d_a \widetilde{S}_{ax} = \mathcal{D}^2 \delta_{x, 0}$；而柄滑移对环绕矩阵作整合同变换，不改变符号差 $\sigma(L)$，从而 $\mathrm{RT}_{\mathcal{C}}(M_L)$ 为严格三维流形不变量。 $\blacksquare$

由式 (18.24) 与透镜空间的连分数手术表示，可以直接将 RT 不变量化为矩阵乘积，并阐明其与三维状态和 Turaev–Viro 不变量的深层联系。

> [!IMPORTANT] 命题 18.14（透镜空间手术公式与 Turaev–Viro 平方关系）
> 设 $\mathcal{C}$ 为幺正模张量范畴。
>
> 1. 对互素整数 $p \ge 1$ 与 $1 \le q < p$，将有理数 $p/q$ 展开为 Hirzebruch–Jung 负连分数
>
> $$
> \frac{p}{q} = a_1 - \cfrac{1}{a_2 - \cfrac{1}{\ddots - \cfrac{1}{a_r}}}, \qquad a_j \in {\mathbb{Z}}_{\ge 2}.
> $$
>
>     以平凡结的 $p/q$-手术赋予透镜空间 $L(p, q)$ 定向，则它可由框化数为 $(a_1, \dots, a_r)$ 的 $r$ 节线性 Hopf 链环手术得到（其三对角环绕矩阵正定，符号差 $\sigma = r$），对应的 RT 不变量精确为
>
> $$
> \mathrm{RT}_{\mathcal{C}}\bigl(L(p, q)\bigr) = \Theta^{-r} \bra{0} S T^{a_1} S T^{a_2} S \cdots T^{a_r} S \ket{0}. \tag{18.25}
> $$
>
>     特别地，$\mathrm{RT}_{\mathcal{C}}(S^3) = S_{00} = \mathcal{D}^{-1}$，$\mathrm{RT}_{\mathcal{C}}(S^1 \times S^2) = 1$，且 $\mathrm{RT}_{\mathcal{C}}(L(p, 1)) = \Theta^{-1}\bra{0} S T^p S \ket{0}$。
> 2. （Turaev–Viro 状态和与 RT 平方关系）给定任意球面融合范畴 $\mathcal{F}$（无需辫结构），通过对闭三维流形 $M$ 的三角剖分 $\mathcal{T}$ 在每条边赋单对象标号、每个四面体赋量子 $6j$-符号权重并按三维 Pachner $2$–$3$ 移动（五边形方程）与 $1$–$4$ 移动不变性归一化，得到无框化反常的三维状态和不变量 $\mathrm{TV}_{\mathcal{F}}(M)$。它恒满足
>
> $$
> \mathrm{TV}_{\mathcal{F}}(M) = \mathrm{RT}_{{\mathcal{Z}}(\mathcal{F})}(M), \tag{18.26}
> $$
>
>     其中 ${\mathcal{Z}}(\mathcal{F})$ 是 $\mathcal{F}$ 的**Drinfeld 中心**（必为无手征反常的 MTC，$c_- \equiv 0 \pmod 8$）。特别地，若 $\mathcal{C}$ 本身已为模张量范畴，则 ${\mathcal{Z}}(\mathcal{C}) \simeq \mathcal{C} \boxtimes \mathcal{C}^{\mathrm{rev}}$（$\mathcal{C}^{\mathrm{rev}}$ 取相反辫与共轭自旋 $\overline{\theta}_a$），立得**Turaev–Viro 平方公式**：
>
> $$
> \mathrm{TV}_{\mathcal{C}}(M) = \bigl|\mathrm{RT}_{\mathcal{C}}(M)\bigr|^2. \tag{18.27}
> $$

**证明.** (1) 设三对角环绕矩阵 $A_r$ 对角元为 $a_1, \dots, a_r \ge 2$，次对角元为 $-1$（对应相邻 Hopf 环绕）。由归纳法，其各阶顺序主子式即连分数渐近分子 $p_1 = a_1 \ge 2$、$p_j = a_j p_{j-1} - p_{j-2} > p_{j-1} > 0$（$p_r = p$），据 Sylvester 判准 $A_r$ 严格正定，故符号差 $\sigma = +r$。将该 $r$ 节链环的框化期望值代入 (18.24)：每个分量 $a_j$ 贡献自扭转 $\theta_{c_j}^{a_j}$，首尾与真空相连提供 $d_{c_1}/\mathcal{D} = S_{0, c_1}$ 与 $d_{c_r}/\mathcal{D} = S_{c_r, 0}$，相邻节点 $(c_j, c_{j+1})$ 的 Hopf 链环缩并提供因子 $\mathcal{D}^{-1} \widetilde{S}_{c_j, c_{j+1}} = S_{c_j, c_{j+1}}$，因此总和恰好等于矩阵元 $\bra{0} S T^{a_1} S \cdots T^{a_r} S \ket{0}$；乘以符号差修正 $\Theta^{-r}$ 即得 (18.25)。取 $r = 1, a_1 = 1$（$L(1,1) = S^3$）验证：$\Theta^{-1}\bra{0} S T S \ket{0} = \Theta^{-1}(\Theta S_{00}) = S_{00} = \mathrm{RT}_{\mathcal{C}}(S^3)$。

  (2) Drinfeld 中心 ${\mathcal{Z}}(\mathcal{F})$ 的对象为 $(X, \gamma_X)$（$X \in \mathcal{F}$，半辫自然同构 $\gamma_{X,Y} : X \otimes Y \xrightarrow{\sim} Y \otimes X$）。当 $\mathcal{F}$ 为球面融合范畴时，Müger 定理保证 ${\mathcal{Z}}(\mathcal{F})$ 为模张量范畴，且其总量子维数满足 $\mathcal{D}_{{\mathcal{Z}}(\mathcal{F})} = \mathcal{D}_{\mathcal{F}}^2$，高斯和 $p_+({\mathcal{Z}}(\mathcal{F})) = \mathcal{D}_{\mathcal{F}}^2 > 0$，故 $\Theta = 1$（$c_- \equiv 0 \pmod 8$，无框化反常）。将 $M$ 分解为柄体并用 $6j$-符号等价转化为弦网空间上的投影迹，即可确立状态和与手术不变量的等价性 (18.26)（Balsam–Kirillov / Turaev–Virelizier 定理）。当 $\mathcal{C}$ 已为 MTC 时，函子 $\mathcal{C} \boxtimes \mathcal{C}^{\mathrm{rev}} \to {\mathcal{Z}}(\mathcal{C})$、$X \boxtimes Y \mapsto (X \otimes Y,\, (c_{X,-}\otimes\mathrm{id}_Y)\circ(\mathrm{id}_X\otimes c_{-,Y}^{-1}))$ 因 $\mathcal{C}$ 非退化且双侧 Frobenius–Perron 维数同为 $\mathcal{D}_{\mathcal{C}}^4$ 而是带状等价，从而 $\mathrm{RT}_{{\mathcal{Z}}(\mathcal{C})}(M) = \mathrm{RT}_{\mathcal{C}}(M)\,\mathrm{RT}_{\mathcal{C}^{\mathrm{rev}}}(M) = \mathrm{RT}_{\mathcal{C}}(M)\overline{\mathrm{RT}_{\mathcal{C}}(M)} = |\mathrm{RT}_{\mathcal{C}}(M)|^2$。 $\blacksquare$

## 18.4 扩展 TQFT、配边假说与凝聚态拓扑相

在 $n = 2$ 时，$\mathbf{Bord}_2^{\mathrm{or}}$ 的对象仅由单个圆周 $S^1$ 生成，使二维 TQFT 得以用有限代数数据（单个交换 Frobenius 代数）完全刻画。然而当 $n \ge 3$ 时，$\mathbf{Bord}_3^{\mathrm{or}}$ 的连通对象包含所有亏格 $g \ge 0$ 的闭曲面 $\Sigma_g$（无穷多个不可约生成元），导致仅凭 $(n-1)$ 维切片的公理化难以体现物理场论的**局域性**（locality）——即不仅能沿余维 $1$ 曲面切割，还能沿带角流形一路切割到 $0$ 维点。这正是引入高阶范畴（卷一第 18 章）与扩展 TQFT 的根本动因。

### 18.4.1 完全扩展 TQFT、全可对偶对象与配边假说

将配边范畴向上逐层添加高阶态射：在三维中，先引入单步扩展双范畴 $\mathbf{Bord}_{3,2,1}^{\mathrm{or}}$（对象为闭定向 $1$-流形，$1$-态射为二维配边，$2$-态射为带角三维配边），此时圆周 $S^1$ 再次成为唯一生成元，在 $k={\mathbb{C}}$ 且圆周值的张量单位为单对象时，以有限半单线性范畴构成的对称幺半 $2$-范畴 $\mathbf{LinCat}_k^{\mathrm{ss}}$ 为目标的扩展三维 TQFT（$Z : \mathbf{Bord}_{3,2,1}^{\mathrm{or}} \to \mathbf{LinCat}_k^{\mathrm{ss}}$）恰好由满足 $p_+=p_-$ 的无反常模张量范畴分类（$Z(S^1) = \mathcal{C}$）。若将切割一直推进到 $0$-维点，便得到对称幺半 $(\infty, n)$-范畴 $\mathbf{Bord}_n^{\mathrm{fr}}$（带 $n$-框化的 $k$-维带角配边作为 $k$-态射，$0 \le k \le n$，高阶 $m$-态射（$m > n$）为配边间的微分同胚与同伦，全可逆）。

> [!NOTE] 定义 18.15（对偶对象与 $n$-全可对偶对象）
> 设 $\mathcal{C}$ 为对称幺半 $(\infty, n)$-范畴。
>
> 1. 称对象 $X \in \mathcal{C}$ 为**可对偶对象**（dualizable object，亦称 $1$-可对偶），若它在同伦 $1$-范畴 $h_1\mathcal{C}$ 中存在对偶对象 $X^\vee$ 及求值/余求值 $1$-态射 $\operatorname{ev} : X^\vee \otimes X \to \mathbf{1}$、$\operatorname{coev} : \mathbf{1} \to X \otimes X^\vee$ 满足蛇形三角恒等式（直至 $2$-同构）。
> 2. 对 $k \ge 2$，归纳定义**$k$-可对偶对象**（$k$-dualizable object）：要求 $X$ 为 $(k-1)$-可对偶，且前一级所有伴随结构（对偶配对的求值/余求值 $1$-态射，以及直至第 $k-1$ 层伴随的单位与余单位 $(k-1)$-态射）均同时存在左伴随与右伴随。
> 3. 称 $X \in \mathcal{C}$ 为**全可对偶对象**（fully dualizable object），若 $X$ 是 $n$-可对偶的。全体全可对偶对象及其间可逆高阶态射构成的极大子 $\infty$-群胚记为 $(\mathcal{C}^{\mathrm{fd}})^\sim$。

例如：在 $({\mathbf{Vect}}_k, \otimes_k)$（视作 $(\infty, 1)$-范畴）中，$1$-可对偶对象恰为有限维向量空间；在 Morita $2$-范畴 $\mathbf{Alg}_k$（对象为结合 $k$-代数，$1$-态射为双模，复合为相对张量积 $\otimes_B$，$2$-态射为双模同态）中，任意代数 $A$ 均 $1$-可对偶（对偶为反代数 $A^{\mathrm{op}}$），但 $\operatorname{ev}_A = {}_{A^{\mathrm{op}}\otimes A} A_k$ 与 $\operatorname{coev}_A = {}_k A_{A \otimes A^{\mathrm{op}}}$ 同时存在左右伴随当且仅当 $A$ 为有限维**可分代数**（separable algebra，复数域上即半单代数），此即 $2$-全可对偶对象。

> [!IMPORTANT] 定理 18.16（Baez–Dolan–Lurie 配边假说与 $S^1$ 降维）
> 设 $\mathcal{C}$ 为具有全对偶（含伴随）结构的对称幺半 $(\infty, n)$-范畴。
>
> 1. **框化配边假说**（Framed Cobordism Hypothesis）：在正框化点 $\mathrm{pt}_+ \in \mathbf{Bord}_n^{\mathrm{fr}}$ 处求值诱导 $\infty$-群胚等价
>
> $$
> \operatorname{Fun}^\otimes\bigl(\mathbf{Bord}_n^{\mathrm{fr}},\, \mathcal{C}\bigr) \;\simeq\; \bigl(\mathcal{C}^{\mathrm{fd}}\bigr)^{\sim}, \qquad Z \longmapsto Z(\mathrm{pt}_+). \tag{18.28}
> $$
>
>     即完全扩展的框化 $n$ 维 TQFT 被其在单点上的取值唯一确定，且点上的唯一阻碍即为全可对偶性。
> 2. **结构群 $G$ 扩展版本**：正交群 $\mathrm{O}(n)$ 旋转点的 $n$-框化从而诱导在 $(\mathcal{C}^{\mathrm{fd}})^\sim$ 上的同伦群作用。对任意拓扑群同态 $G \to \mathrm{O}(n)$（如定向情形 $G = \mathrm{SO}(n)$），$G$-结构配边范畴上的完全扩展 TQFT 由同伦不动点分类：
>
> $$
> \operatorname{Fun}^\otimes\bigl(\mathbf{Bord}_n^{G},\, \mathcal{C}\bigr) \;\simeq\; \bigl(\mathcal{C}^{\mathrm{fd}}\bigr)^{hG}. \tag{18.29}
> $$
> 3. **三维到二维的 $S^1$ 降维**：将由满足 $\Theta=1$ 的幺正 MTC $\mathcal{C}$ 定义的扩展三维 TQFT 沿 $S^1$ 做维度约化（命题 18.2(3)），所得二维 TQFT 对应的交换 Frobenius 代数恰为 $\mathcal{C}$ 的复化 Grothendieck 融合环 $A = K_0(\mathcal{C}) \otimes_{\mathbb{Z}} {\mathbb{C}}$，配对为 $\langle [a], [b] \rangle = \dim_{\mathbb{C}} \operatorname{Hom}_{\mathcal{C}}(a \otimes b, \mathbf{1}) = \delta_{a, \bar{b}}$（由 Verlinde 公式，其正交幂等元基为 $e_x \coloneqq S_{0x} \sum_{a \in I} \overline{S_{ax}} [a]$，满足 $\varepsilon(e_x) = S_{0x}^2$，故闭曲面维数精确为 $Z_{\mathcal{C}}(\Sigma_g \times S^1) = \dim_{\mathbb{C}} {\mathcal{H}}_{\mathcal{C}}(\Sigma_g) = \sum_{x \in I} S_{0x}^{2 - 2g}$）。

式 (18.28)–(18.29) 揭示了不同维度 TQFT 之间的统一结构：当 $n = 1$ 时，$\mathrm{SO}(1) = \{1\}$，配边假说退化为有限维向量空间对偶分类（习题 18.5）；当 $n = 2$、$\mathcal{C} = \mathbf{Alg}_{\mathbb{C}}$ 时，$\mathrm{SO}(2)$ 同伦不动点结构把 $2$-可对偶半单代数 $B$ 装备上对称 Frobenius 迹，其中强可分的迹给出命题 18.6 的状态和模型，且其圆周值 $Z(S^1) = \mathrm{HH}_0(B) \cong Z(B)$ 为半单交换 Frobenius 代数；当 $n = 3$ 时，球面融合范畴 $\mathcal{F}$ 作为 Fusion $3$-范畴中的 $3$-可对偶对象经 Drinfeld 中心生成 Turaev–Viro 理论。下图列出几个相关构造。只有具备相应扩展数据的理论才能延拓至点。

![矢量示意图](./figures/tikz-2978dd9a47.svg)

### 18.4.2 紧李群规范 TQFT 与三维凝聚态拓扑序

上述高阶范畴与 Chern–Simons 框架不仅涵盖经典拓扑不变量，更成为统一**紧李群规范 TQFT** 与**二维空间（$(2+1)$ 维时空）凝聚态拓扑序**的共同语言。

对有限群 $G$ 与群上同调类 $\omega \in H^3(BG, \mathrm{U}(1))$，三维 **Dijkgraaf–Witten 规范 TQFT** 对闭连通流形赋平坦 $G$-丛加权计数 $Z_G^\omega(M) = \frac{1}{|G|} \sum_{\gamma \in \operatorname{Hom}(\pi_1(M), G)} \langle \gamma^*\omega, [M] \rangle$，作为完全扩展三维 TQFT，它在点上取 $\omega$-扭曲 $G$-分次向量空间融合范畴 ${\mathbf{Vect}}_G^\omega$，在圆周 $S^1$ 上取其 Drinfeld 中心 ${\mathcal{Z}}({\mathbf{Vect}}_G^\omega) \simeq \operatorname{Rep}(D^\omega(G))$（扭曲量子偶表示范畴）。对紧致、单连通的单李群 $G$ 和正整数能级 $k$，相应的 Chern–Simons 理论在圆周上给出能级 $k$ 的环路群正能量表示范畴（取有限直和，并计入框化反常）。其 Grothendieck 融合环由 Freed–Hopkins–Teleman 定理同构于共轭作用下的**扭曲等变 $K$-理论** $K_G^{\tau(k)+\dim G}(G)$，其中扭曲类 $\tau(k)$ 是基本类的 $k+h^\vee$ 倍。

在凝聚态物理中，考虑无须对称性保护的玻色型拓扑序。有能隙的 $(2+1)$ 维量子多体系统的**拓扑序**（topological order）不能单靠局域序参量刻画。其任意子数据可由幺正 MTC $\mathcal{C}$ 描述。
(1) **拓扑基态简并度**：亏格 $g$ 闭曲面上的基态简并度由 Verlinde 维数公式 $\dim{\mathcal{H}}_{\mathcal{C}}(\Sigma_g) = \sum_{a \in I} S_{0a}^{2-2g}$ 锁定（在环面 $T^2$ 上恰等于任意子种数 $|I|$），对局域微扰具指数级鲁棒性；
(2) **任意子（anyons）融合与辫统计**：点状准粒子激发对应单对象 $a \in I$，拓扑自旋为 $\theta_a$，交换算子由各融合通道的 $R$-符号给出，阿贝尔任意子相互绕行（双辫）的相位为 $\overline{S_{ab}}\,S_{00}/(S_{0a} S_{0b})$；当存在 $d_a > 1$ 的**非阿贝尔任意子**时，固定位置的多任意子融合空间维数随粒子数指数增长（对所有总荷求和，增长量级为 $d_a^N$），辫群 $B_N$ 在该融合空间上的表示提供天然容错的拓扑量子门。

#### 例 18.17（Toric Code、Ising 与 Fibonacci 任意子模型）



1. **Toric Code（${\mathbb{Z}}_2$ 拓扑序）**：对应无扭曲有限群 ${\mathbb{Z}}_2$ 的 Dijkgraaf–Witten 理论 ${\mathcal{Z}}({\mathbf{Vect}}_{{\mathbb{Z}}_2})$（衔卷九第 15 章拓扑量子纠错码）。单对象集 $\{1, e, m, \psi\}$ 满足阿贝尔融合群 ${\mathbb{Z}}_2 \times {\mathbb{Z}}_2$（$e^2 = m^2 = \psi^2 = 1$，$e \otimes m = \psi$），量子维数全为 $1$（$\mathcal{D} = 2$），拓扑自旋 $\theta_1 = \theta_e = \theta_m = 1$、$\theta_\psi = -1$（$e, m$ 为玻色子，$\psi$ 为涌现费米子），手征中心荷 $c_- = 0$。其模矩阵 $S_{em} = -\frac{1}{2}$ 显示 $e$ 与 $m$ 互为半子（mutual semion，绕行一周获相位 $-1$）。在环面 $T^2$ 上基态简并度为 $4$（可编码 $2$ 个逻辑量子比特），一般亏格 $g$ 上为 $4^g$。
2. **Ising 任意子与 $\mathrm{SU}(2)_2$ 对比**：Ising 范畴含单对象 $\{1, \sigma, \psi\}$，融合规则 $\psi \otimes \psi = 1$、$\psi \otimes \sigma = \sigma$、$\sigma \otimes \sigma = 1 \oplus \psi$，量子维数 $(1, \sqrt{2}, 1)$（$\mathcal{D} = 2$），$c_- = \frac{1}{2}$，拓扑自旋 $\theta_\sigma = e^{i\pi/8}$、$\theta_\psi = -1$，在通道 $\{1, \psi\}$ 上的 $F$-矩阵与 $R$-符号为

$$
F_{\sigma\sigma\sigma}^\sigma = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix},
      \qquad
      R_{\sigma\sigma}^1 = e^{-i\pi/8},\quad R_{\sigma\sigma}^\psi = e^{3\pi i/8},\quad R_{\sigma\psi}^\sigma = -i.
$$

    Ising 任意子对应拓扑超导体涡旋中的 Majorana 零模，其辫群表示在常用编码下只能实现 Clifford 门，其中三个及以上逻辑量子比特时只能生成 Clifford 群的真子群，尚不足以单独实现通用量子计算。需注意 $\mathrm{SU}(2)_2$ 虽与 Ising 共享完全相同的融合环与 $S$-矩阵，但具有相反的 Frobenius–Schur 指标 $\kappa_{1/2} = -1$、不同的拓扑自旋 $\theta_{1/2} = e^{3\pi i/8}$ 与手征中心荷 $c_- = \frac{3}{2}$。
3. **Fibonacci 任意子**：单对象集仅 $\{1, \tau\}$，非平凡融合规则为 $\tau \otimes \tau = 1 \oplus \tau$，于是 $d_\tau^2 = 1 + d_\tau$，解得黄金分割 $d_\tau = \phi \coloneqq \frac{1 + \sqrt{5}}{2}$，总量子维数 $\mathcal{D} = \sqrt{1 + \phi^2} = \sqrt{2 + \phi}$。$N$ 个 $\tau$ 任意子在总荷为 $\tau$ 时的融合空间维数恰为第 $N$ 个 Fibonacci 数 $F_N$（$F_1 = F_2 = 1$）。作为 $\mathrm{SU}(2)_3$ 的整数自旋子范畴 $\{0, 1\}$，它具有 $\theta_\tau = e^{4\pi i/5}$、$c_- = \frac{14}{5}$，以及

$$
S = \frac{1}{\sqrt{2+\phi}}\begin{pmatrix} 1 & \phi \\ \phi & -1 \end{pmatrix},
      \qquad
      F_{\tau\tau\tau}^\tau = \begin{pmatrix} \phi^{-1} & \phi^{-1/2} \\ \phi^{-1/2} & -\phi^{-1} \end{pmatrix},
      \qquad
      R_{\tau\tau}^1 = e^{-4\pi i/5},\quad R_{\tau\tau}^\tau = e^{3\pi i/5}.
$$

    因 $B_n$ 在 Fibonacci 融合空间上的像在射影酉群 $\mathrm{PSU}(F_n)$ 中稠密，仅靠任意子编织即可实现通用容错拓扑量子计算。

> [!WARNING] 框化反常、能级奇偶性与非半单扩展障碍
> 运用 Chern–Simons 理论与高阶 TQFT 分类定理时，须警惕三类高频误区：
>
> 1. **忽略 $2$-框化与链环框化反常**：当手征中心荷 $c_- \not\equiv 0 \pmod 8$（如 $\mathrm{SU}(2)_k$、Ising、Fibonacci）时，选定 $c_-$ 的提升后，未作典范框化修正的配分函数依赖于 $3$-流形的 $2$-框化，改变一单位引入相位 $e^{2\pi i c_-/24}$，而无反常理论（如 Drinfeld 中心与 Turaev–Viro 模型，$\Theta = 1$）可取 $c_-=0$ 而消去这种依赖。链环框化的依赖由拓扑自旋决定，只要着色满足 $\theta_a \neq 1$（如 Toric Code 的 $\psi$）就会出现，与 $c_-$ 是否为零无关。
> 2. **混淆阿贝尔 $\mathrm{U}(1)_m$ 玻色与自旋 TQFT 的能级条件**：虽然 $S^1 \times S^2$ 上的大规范变换仅约束 $m \in {\mathbb{Z}}$，但 $\theta_a = e^{\pi i a^2 / m}$ 满足 $\theta_{a+m} = (-1)^m \theta_a$，仅当 $m \in 2{\mathbb{Z}}$ 为偶数时才在 ${\mathbb{Z}}/m{\mathbb{Z}}$ 上良定义并给出定向（玻色）模张量范畴；奇数 $m$（如 $\nu = 1/3$ Laughlin 态的 $\mathrm{U}(1)_3$）本质上依赖流形的自旋结构。
> 3. **误将融合环等同于 MTC，或误认一切 2D TQFT 均可完全扩展**：Ising 与 $\mathrm{SU}(2)_2$ 拥有相同的融合规则与 $S$-矩阵，却在 $F$-符号、$\theta$-扭转与透镜空间 RT 不变量上截然不同；另一方面，非半单交换 Frobenius 代数（如 ${\mathbb{C}}[x]/(x^2)$）虽定义合法的闭 2D TQFT，却不满足 $2$-全可对偶性，无法作为完全扩展 2D TQFT 延拓至 $0$-维点。

### Python / NumPy：$\mathrm{SU}(2)_k$ 与 Ising / Fibonacci 模张量范畴、$F/R$-符号与 RT 不变量

下方自包含脚本构造 $\mathrm{SU}(2)_k$（$k = 1, 2, 3$）、Ising 与 Fibonacci 五个模张量范畴的 $S, T$ 矩阵与部分 $F, R$-符号，完成四项核心检验：(1) 验证酉性、对称性、射影模关系 $(ST)^3 = \Theta S^2$、线性 $\mathrm{SL}_2({\mathbb{Z}})$ 关系 $(S\widehat{T})^3 = S^2$ 与 Verlinde 融合系数非负整性；(2) 验证 $F$-矩阵酉性与六边形方程 $R_{\mathrm{in}} F R_{\mathrm{in}} = F R_{\mathrm{out}} F$；(3) 由 $R$-矩阵 Markov 迹自动计算零框化右手三叶结 $3_1$ 不变量并与 Jones 多项式 $V_{3_1}(q^{-1}) = q^{-1} + q^{-3} - q^{-4}$ 核对；(4) 计算 Hopf 链环与透镜空间 $L(p, 1)$（$p = 1, 3, 5$）的 RT 不变量，并量化区分 $\mathrm{SU}(2)_2$ 与 Ising 范畴。

```python
import numpy as np

def build_su2_mtc(k: int):
    # 构造 SU(2) 能级 k 的模 S, T 矩阵与手征中心荷
    idx = np.arange(k + 1, dtype=np.float64)
    S = np.sqrt(2.0 / (k + 2.0)) * np.sin(
        np.pi * np.outer(idx + 1.0, idx + 1.0) / (k + 2.0)
    )
    th = np.exp(2j * np.pi * idx * (idx + 2.0) / (4.0 * (k + 2.0)))
    return S.astype(np.complex128), th, 3.0 * k / (k + 2.0)

def check_modular(S: np.ndarray, th: np.ndarray, c_m: float):
    # 检验 SL(2, Z) 模关系与 Verlinde 融合系数
    n = len(th)
    T = np.diag(th)
    T_hat = np.exp(-2j * np.pi * c_m / 24.0) * T
    d = np.real(S[0] / S[0, 0])
    D = float(np.sqrt(np.sum(d * d)))
    Theta = complex(np.sum(d * d * th) / D)
    C = S @ S
    assert np.allclose(S @ S.conj().T, np.eye(n), atol=1e-12)
    assert np.allclose(S, S.T, atol=1e-12)
    assert np.allclose(C @ C, np.eye(n), atol=1e-12)
    assert abs(Theta - np.exp(2j * np.pi * c_m / 8.0)) < 1e-12
    assert np.allclose(np.linalg.matrix_power(S @ T, 3), Theta * C, atol=1e-12)
    assert np.allclose(np.linalg.matrix_power(S @ T_hat, 3), C, atol=1e-12)
    N = np.einsum("ax,bx,cx,x->abc", S, S, S.conj(), 1.0 / S[0])
    N_int = np.rint(np.real(N)).astype(int)
    assert np.max(np.abs(N - N_int)) < 1e-11 and np.min(N_int) >= 0
    return d, D, Theta

def rt_lens_p1(S: np.ndarray, th: np.ndarray, Theta: complex, p: int):
    # 计算透镜空间 $L(p, 1)$ 的 RT 手术不变量
    return complex((Theta ** (-1)) * (S @ np.diag(th ** p) @ S)[0, 0])

def main() -> None:
    r2, phi = np.sqrt(2.0), 0.5 * (1.0 + np.sqrt(5.0))
    S_is = 0.5 * np.array(
        [[1, r2, 1], [r2, 0, -r2], [1, -r2, 1]], dtype=np.complex128
    )
    th_is = np.array([1.0, np.exp(1j * np.pi / 8.0), -1.0])
    S_fib = np.array([[1, phi], [phi, -1]], dtype=np.complex128) / np.sqrt(2 + phi)
    th_fib = np.array([1.0, np.exp(4j * np.pi / 5.0)])
    models = [
        ("SU(2)_1", *build_su2_mtc(1)), ("SU(2)_2", *build_su2_mtc(2)),
        ("SU(2)_3", *build_su2_mtc(3)), ("Ising", S_is, th_is, 0.5),
        ("Fibonacci", S_fib, th_fib, 14.0 / 5.0),
    ]
    rt_l3 = {}
    for name, S, th, c_m in models:
        _, D, Theta = check_modular(S, th, c_m)
        assert abs(rt_lens_p1(S, th, Theta, 1) - S[0, 0]) < 1e-12
        z3, z5 = rt_lens_p1(S, th, Theta, 3), rt_lens_p1(S, th, Theta, 5)
        rt_l3[name] = z3
        print(f"{name:9s} D={D:.4f} H11={(D*S[1,1]).real:+.3f} "
              f"L(3,1)={z3:+.4f} L(5,1)={z5:+.4f}")
    assert abs(rt_l3["SU(2)_2"] - rt_l3["Ising"]) > 0.5

    # 验证 SU(2) k=1,2,3 的 F/R 符号、六边形方程与三叶结 Jones 多项式
    for k in (1, 2, 3):
        S, th, _ = build_su2_mtc(k)
        d = np.real(S[0] / S[0, 0])
        q = np.exp(2j * np.pi / (k + 2.0))
        R0 = -np.exp(-3j * np.pi / (2.0 * (k + 2.0)))
        R1 = np.exp(1j * np.pi / (2.0 * (k + 2.0)))
        if k == 1:
            F, R_in, R_out = np.array([[-1.0 + 0j]]), np.diag([R0]), np.diag([1.0])
            W31 = (d[0] * R0**3) / (th[1] ** 3)
        else:
            dk, s = d[1], np.sqrt(d[1] ** 2 - 1.0)
            F = np.array([[-1 / dk, s / dk], [s / dk, 1 / dk]], dtype=np.complex128)
            R_in, R_out = np.diag([R0, R1]), np.diag([1.0, -1.0 / q])
            W31 = (d[0] * R0**3 + d[2] * R1**3) / (th[1] ** 3)
        assert np.allclose(F @ F.conj().T, np.eye(F.shape[0]), atol=1e-13)
        assert np.allclose(R_in @ F @ R_in, F @ R_out @ F, atol=1e-13)
        t = 1.0 / q
        assert abs(W31 / d[1] - (t + t**3 - t**4)) < 1e-12
        print(f"SU(2)_{k} trefoil V(q^-1) = {W31/d[1]:+.6f}")

    # 验证 Ising 与 Fibonacci 的六边形方程及三叶结不变量
    F_is = np.array([[1, 1], [1, -1]], dtype=np.complex128) / r2
    R_is = np.diag([np.exp(-1j * np.pi / 8.0), np.exp(3j * np.pi / 8.0)])
    assert np.allclose(R_is @ F_is @ R_is, F_is @ np.diag([1, -1j]) @ F_is, atol=1e-13)
    assert abs((R_is[0, 0] ** 3 + R_is[1, 1] ** 3) / (r2 * th_is[1] ** 3) + 1.0) < 1e-12

    F_fib = np.array(
        [[1 / phi, 1 / np.sqrt(phi)], [1 / np.sqrt(phi), -1 / phi]],
        dtype=np.complex128,
    )
    R_fib = np.diag([np.exp(-4j * np.pi / 5.0), np.exp(3j * np.pi / 5.0)])
    R_fo = np.diag([1.0, np.exp(3j * np.pi / 5.0)])
    assert np.allclose(R_fib @ F_fib @ R_fib, F_fib @ R_fo @ F_fib, atol=1e-13)
    W_fib = (R_fib[0, 0] ** 3 + phi * R_fib[1, 1] ** 3) / (phi * th_fib[1] ** 3)
    q5 = np.exp(2j * np.pi / 5.0)
    assert abs(W_fib - (q5 ** (-1) + q5 ** (-3) - q5 ** (-4))) < 1e-12
    print(f"Fibonacci trefoil(tau)/phi = {W_fib:+.6f}")

if __name__ == "__main__":
    main()
```

> [!NOTE] 多维视角贯通：从配边函子到低维拓扑、手征场论与拓扑量子计算
> 本章完成了数学物理中四条核心脉络的汇聚：(1) **范畴视角**（衔接卷一第 12、18 章）：对称幺半函子将流形几何粘合代数化，从二维的交换 Frobenius 代数一路攀升至高阶 $(\infty, n)$-范畴中的全可对偶对象与配边假说；(2) **规范与共形场论视角**（衔接第 15–16 章）：三维 Chern–Simons 的 Chern–Weil 示性类起源导致能级量子化与体–边 WZW 手征代数对应，将平坦联络模空间的几何量子化与共形块、Verlinde 公式精确锁定；(3) **低维拓扑视角**（衔接卷五第 12–13 章）：Wilson 圈与 Dehn 手术把 Jones 多项式推广为模张量范畴上的 Reshetikhin–Turaev 三维流形不变量与 Turaev–Viro 格点状态和；(4) **量子信息与凝聚态视角**（衔接卷九第 15 章）：同一套 MTC 数学数据直接刻画二维拓扑序的任意子融合、辫统计与容错量子门，使纯拓扑不变量化作可操控的量子计算资源。

## 本章习题

1. **18.1** **[基础]**  设 $k$ 为任意域，$n \ge 1$ 为正整数，考察循环群代数 $A \coloneqq k[{\mathbb{Z}}/n{\mathbb{Z}}] \cong k[t]/(t^n - 1)$，并在群基 $\{1, t, \dots, t^{n-1}\}$ 上定义线性泛函 $\varepsilon(t^r) \coloneqq \delta_{r, 0}$。证明 $(A, \mu, \eta, \varepsilon)$ 确定一个交换 Frobenius 代数；显式求出其余乘法 $\Delta$ 与柄元 $H = (\mu\circ\Delta)(1)$，并计算任意亏格 $g \ge 0$ 闭定向曲面 $\Sigma_g$ 的 2D TQFT 配分函数 $Z(\Sigma_g)$（在 $k = {\mathbb{C}}$ 时并利用本原幂等元基做交叉验算）。
2. **18.2** **[基础]**  设 $M$ 为紧致定向三维光滑流形，$A \in \Omega^1(M, {\mathfrak{su}}(N))$ 为反 Hermite 联络（$N\ge 2$），$S_{\mathrm{CS}}(A) = \frac{k}{4\pi}\int_M \operatorname{Tr}(A \wedge \mathrm{d} A + \frac{2}{3} A^3)$。采用右规范变换 $A^g \coloneqq g^{-1} A g + g^{-1} \mathrm{d} g$（$g : M \to \mathrm{SU}(N)$），从零推导变换公式 $\mathrm{CS}(A^g) = \mathrm{CS}(A) - \mathrm{d}\operatorname{Tr}(\mathrm{d} g\, g^{-1} \wedge A) - \frac{1}{3}\operatorname{Tr}((g^{-1}\mathrm{d} g)^3)$；并在 $M = S^3 \cong \mathrm{SU}(2)$ 上利用四元数球面坐标显式计算 $\int_{S^3}\operatorname{Tr}((g_0^{-1}\mathrm{d} g_0)^3) = 24\pi^2$（$g_0 = \mathrm{id}$），由此证明闭流形上 $S_{\mathrm{CS}}(A^g) - S_{\mathrm{CS}}(A) = -2\pi k \cdot \deg(g)$ 及量子化条件 $k \in {\mathbb{Z}}$。
3. **18.3** **[进阶]**  设 $k \ge 1$，考察 $\mathrm{SU}(2)_k$ 模张量范畴的单对象 $j \in \{0, \frac{1}{2}, \dots, \frac{k}{2}\}$ 及其量子维数 $d_j = \frac{\sin(\pi(2j+1)/(k+2))}{\sin(\pi/(k+2))}$。
    (1) 用三角积化和差与对称抵消严格证明融合同态关系 $d_{j_1} d_{j_2} = \sum_{j = |j_1-j_2|}^{\min(j_1+j_2,\, k-j_1-j_2)} d_j$；
    (2) 证明总量子维数平方的闭式公式 $\mathcal{D}^2 \coloneqq \sum_{j=0}^{k/2} d_j^2 = \frac{k+2}{2\sin^2(\pi/(k+2))}$，并显式给出 $k = 1, 2, 3$ 的精确代数数值。
4. **18.4** **[进阶]**  在命题 18.6 的二维状态和模型中，设 $B$ 为有限维对称 Frobenius 代数（配对 $\lambda$、度规 $g_{ij} = \lambda(e_i e_j)$、三角形张量 $C_{ijk} = \lambda(e_i e_j e_k)$）。
    (1) 由代数指标缩并证明 Pachner $2$–$2$ 移动的不变性，求出 $1$–$3$ 移动不变所需的附加条件，并指明两类移动分别对应的代数恒等式；
    (2) 对 $B = M_n({\mathbb{C}})$（取 $\lambda(X) = n\operatorname{Tr}(X)$），分别利用 2-三角形球面剖分、4-三角形四面体剖分与 2-三角形环面剖分直接求和计算 $Z_B(S^2)$ 与 $Z_B(T^2)$，验证结果与公式 (18.8) 一致。
5. **18.5** **[挑战]**  (1) 严格证明 $n = 1$ 维的配边假说：证明在正定向点 $\mathrm{pt}_+$ 处求值给出群胚等价 $\operatorname{Fun}^{\otimes,\mathrm{sym}}(\mathbf{Bord}_1^{\mathrm{or}}, {\mathbf{Vect}}_k) \simeq ({\mathbf{FdVect}}_k)^\sim$（有限维向量空间与线性同构构成的群胚），包括由 $\mathbf{Bord}_1^{\mathrm{or}}$ 的生成元与关系直接重构函子；
    (2) 考察以 Morita $2$-范畴 $\mathbf{Alg}_{\mathbb{C}}$ 为目标的完全扩展二维定向 TQFT $Z : \mathbf{Bord}_{2,1,0}^{\mathrm{or}} \to \mathbf{Alg}_{\mathbb{C}}$。论证点上的值 $B = Z(\mathrm{pt}_+)$ 必为有限维半单（可分）复代数，并说明由此限制到 $\mathbf{Bord}_{2,1}^{\mathrm{or}}$ 所得的闭 2D TQFT 对应半单交换 Frobenius 代数 $Z(S^1) \cong Z(B)$，因而非半单交换 Frobenius 代数（如 ${\mathbb{C}}[x]/(x^2)$）不能扩展为完全局域的二维 TQFT。
6. **18.6** **[编程]**  对偶能级 $m \in 2{\mathbb{Z}}_{>0}$ 的玻色阿贝尔 $\mathrm{U}(1)_m$ Chern–Simons 理论（$I = {\mathbb{Z}}/m{\mathbb{Z}}$，$S_{ab} = \frac{1}{\sqrt{m}} e^{-2\pi i ab / m}$，$\theta_a = e^{\pi i a^2 / m}$，$\Theta = e^{i\pi/4}$），编写自包含 Python（NumPy）程序，分别通过两种独立途径计算一般透镜空间 $L(p, q)$（$\gcd(p, q) = 1, p \ge 1$）的配分函数：(1) 式 (18.25) 的 Hirzebruch–Jung 负连分数手术矩阵链 $\Theta^{-r}\bra{0} S T^{a_1} S \cdots T^{a_r} S \ket{0}$；(2) 基于 $H_1(L(p, q); {\mathbb{Z}}) \cong {\mathbb{Z}}/p{\mathbb{Z}}$ 环绕型的二次 Gauss 互反和 $\frac{1}{\sqrt{mp}}\sum_{b=0}^{p-1} e^{-\pi i m q b^2 / p}$。在 $m \in \{2, 4, 6, 8\}$ 与全部 $1 \le p \le 10$ 上断言两者一致至 $10^{-12}$，并数值验证同胚不变性 $Z(L(p, q)) = Z(L(p, q^{-1}\bmod p))$、定向反转共轭 $Z(L(p, p-q)) = \overline{Z(L(p, q))}$、$Z(S^3) = m^{-1/2}$ 以及实射影空间消逝现象 $Z_{\mathrm{U}(1)_2}({\mathbb{R}} P^3) = 0$。
