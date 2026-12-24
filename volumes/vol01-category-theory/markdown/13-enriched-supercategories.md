# 第 13 章 丰富范畴论、加权极限与 $\mathbf{SVect}$-超范畴

> [!TIP] 从普通态射集到丰富宇宙与超范畴
> 回顾第 1 章给出的普通局部小范畴定义：对象间的态射组成集合 $\mathcal{C}(x, y) \in \mathbf{Set}$，而复合 $\mathcal{C}(y, z) \times \mathcal{C}(x, y) \to \mathcal{C}(x, z)$ 与恒等选取 $1 \to \mathcal{C}(x, x)$ 均定义在对称幺半范畴 $(\mathbf{Set}, \times, 1)$ 之中。借助第 12 章的幺半范畴语言，自然引出如下推广：**将基范畴 $\mathbf{Set}$ 替换为任意幺半范畴 $(\mathcal{V}, \otimes, I)$**。
>
>   这一推广构成了**丰富范畴论**（enriched category theory）的核心框架：取 $\mathcal{V} = \mathbf{Cost}$ 得到广义度量空间，取 $\mathcal{V} = \mathbf{Ab}$ 恢复预加性范畴（阿贝尔范畴的基础），取 $\mathcal{V} = \mathbf{Cat}$ 得到严格 2-范畴，普通极限也随之推广为**加权极限**。在代数与理论物理中，取 $\mathcal{V} = \mathbf{SVect}_k$（超向量空间范畴）则得到**超范畴**（supercategory）：由 Koszul 符号律诱导，超弦图中的奇方框彼此滑过会产生负号 $(-1)$，紧闭迹自然化为超迹，为费米子物理、Lie 超代数表示论与高阶范畴化提供代数基础。

## 13.1 $\mathcal{V}$-丰富范畴、$\mathcal{V}$-函子与基变换

设 $(\mathcal{V}, \otimes, I, \alpha, \lambda, \rho)$ 为给定的幺半范畴（称**丰富基**）。将普通范畴定义中的“集合、笛卡尔积、单点集”替换为“$\mathcal{V}$ 中对象、$\otimes$、$I$”，便得丰富范畴的公理体系。

> [!NOTE] 定义 13.1（$\mathcal{V}$-丰富范畴）
> 一个**$\mathcal{V}$-丰富范畴**（$\mathcal{V}$-category） $\mathcal{C}$ 由以下数据构成：对象类 $\operatorname{Ob}(\mathcal{C})$；对每对对象 $x, y$，一个 $\mathcal{V}$ 中的**态射对象** $\mathcal{C}(x, y) \in \operatorname{Ob}(\mathcal{V})$；对每三元组有**复合态射** $m_{x,y,z} : \mathcal{C}(y, z) \otimes \mathcal{C}(x, y) \to \mathcal{C}(x, z)$，对每个 $x$ 有**单位态射** $j_x : I \to \mathcal{C}(x, x)$，满足结合律五边形与左右单位三角形在 $\mathcal{V}$ 中交换（简记 $C_{ab} = \mathcal{C}(a, b)$）：
>
> ```mermaid
flowchart LR
    n0_0["(C_zw ⊗ C_yz) ⊗ C_xy"]
    n0_1["C_zw ⊗ (C_yz ⊗ C_xy)"]
    n1_0["C_yw ⊗ C_xy"]
    n1_1["C_zw ⊗ C_xz"]
    n2_1["C_xw"]
    n0_0 -->|"α"| n0_1
    n0_0 -->|"m_y,z,w ⊗ id"| n1_0
    n0_1 -->|"id ⊗ m_x,y,z"| n1_1
    n1_0 -->|"m_x,y,w"| n2_1
    n1_1 -->|"m_x,z,w"| n2_1
```
>
>
> ```mermaid
flowchart LR
    n0_0["I ⊗ C_xy"]
    n0_1["C_yy ⊗ C_xy"]
    n1_1["C_xy   \endtikzcd   \qquad   \begintikzcd[column sep=2.0em, row sep=1.8em]     C_xy ⊗ I"]
    n1_2["C_xy ⊗ C_xx"]
    n2_1["C_xy"]
    n2_2["·"]
    n0_0 -->|"j_y ⊗ id"| n0_1
    n0_0 -->|"λ"| n1_1
    n0_1 -->|"m_x,y,y"| n1_1
    n1_1 -->|"id ⊗ j_x"| n1_2
    n1_1 -->|"\rho"| n2_2
    n1_2 -->|"m_x,x,y"| n2_2
```

当 $\mathcal{C}$ 只有一个对象时，定义 13.1 与第 12 章的内部幺半群对象（定义 12.2）完全重合：**单对象 $\mathcal{V}$-范畴就是 $\mathcal{V}$ 中的幺半群对象**。

> [!NOTE] 定义 13.2（$\mathcal{V}$-函子、$\mathcal{V}$-自然变换与基础普通范畴）
> 设 $\mathcal{C}, \mathcal{D}$ 为 $\mathcal{V}$-范畴。
>
> 1. **$\mathcal{V}$-函子** $F : \mathcal{C} \to \mathcal{D}$ 由对象映射 $x \mapsto Fx$ 与态射族 $F_{x,y} : \mathcal{C}(x, y) \to \mathcal{D}(Fx, Fy)$ 构成，满足 $F_{x,x} \circ j_x = j_{Fx}$ 与 $F_{x,z} \circ m_{x,y,z} = m_{Fx,Fy,Fz} \circ (F_{y,z} \otimes F_{x,y})$。
> 2. **$\mathcal{V}$-自然变换** $\alpha : F \Rightarrow G$ 是态射族 $\alpha_x : I \to \mathcal{D}(Fx, Gx)$，使下述**$\mathcal{V}$-自然性方块**对所有 $x, y$ 交换：
>
>
>
> ```mermaid
flowchart LR
    n0_0["C(x, y)"]
    n0_1["I ⊗ C(x, y)"]
    n0_2["D(Fy, Gy) ⊗ D(Fx, Fy)"]
    n1_0["C(x, y) ⊗ I"]
    n1_1["D(Gx, Gy) ⊗ D(Fx, Gx)"]
    n1_2["D(Fx, Gy)"]
    n0_0 -->|"λ^-1"| n0_1
    n0_0 -->|"\rho^-1"| n1_0
    n0_1 -->|"α_y ⊗ F_x,y"| n0_2
    n0_2 -->|"m"| n1_2
    n1_0 -->|"G_x,y ⊗ α_x"| n1_1
    n1_1 -->|"m"| n1_2
```
>
>
>
> 3. **基础普通范畴** $\mathcal{C}_0$ 具有相同对象类，态射集为 $\mathcal{C}_0(x, y) \coloneqq \mathcal{V}(I, \mathcal{C}(x, y))$，恒等为 $j_x$，复合由 $m \circ (g \otimes f) \circ \lambda_I^{-1}$ 给出。

下表展示了八类数学结构如何在同一丰富范畴框架下得到统一表述：

  
  
  
**表 13.1：常见丰富基与对应的丰富范畴结构**

  
| 丰富基 $(\mathcal{V}, \otimes, I)$ | 态射对象 $\mathcal{C}(x, y)$ | 复合律的本来面目 | 对应数学结构 |
| --- | --- | --- | --- |
| $(\mathbf{Bool}, \land, \mathrm{true})$ | 真值 $\mathrm{true}/\mathrm{false}$ | $(x \le y) \land (y \le z) \Rightarrow x \le z$ | 预序集（Preorders） |
| $(\mathbf{Cost}, +, 0)$（序 $\ge$） | 广义距离 $d(x, y) \in [0,\infty]$ | $d(x, y) + d(y, z) \ge d(x, z)$ | Lawvere 度量空间 |
| $(\mathbf{Set}, \times, 1)$ | 态射集合 $\operatorname{Hom}(x, y)$ | 结合函数复合 $g \circ f$ | 局部小 1-范畴 |
| $(\mathbf{Ab}, \otimes_\mathbb{Z}, \mathbb{Z})$ | 阿贝尔群 $\operatorname{Hom}(x, y)$ | 双线性复合 | 预加性范畴（第 10 章） |
| $(\mathbf{Vect}_k, \otimes_k, k)$ | $k$-向量空间 | $k$-双线性复合 | $k$-线性范畴 |
| $(\mathbf{SVect}_k, \otimes_k, k)$ | $\mathbb{Z}/2\mathbb{Z}$-分次超空间 | 保奇偶复合（带 Koszul 符号） | **超范畴**（Super\-categories） |
| $(\mathbf{Cat}, \times, \mathbf{1})$ | 态射范畴 $\mathcal{C}(x, y)$ | 水平复合函子（含 2-态射） | 严格 2-范畴 |
| $(\mathbf{sSet}, \times, \Delta[0])$ | 单纯集映射空间 | 单纯复合映射 | 单纯范畴 / $\infty$-范畴模型 |

> [!IMPORTANT] 命题 13.3（基变换定理 Change of Base）
> 设 $(F, \phi, \phi_0) : (\mathcal{V}, \otimes, I) \to (\mathcal{W}, \otimes', I')$ 为 Lax 幺半函子，则 $F$ 典范诱导 2-函子 $F_* : \mathcal{V}\text{-}\mathbf{Cat} \to \mathcal{W}\text{-}\mathbf{Cat}$：对每个 $\mathcal{V}$-范畴 $\mathcal{C}$，令 $\operatorname{Ob}(F_*\mathcal{C}) = \operatorname{Ob}(\mathcal{C})$，$(F_*\mathcal{C})(x, y) \coloneqq F(\mathcal{C}(x, y))$，且
>
> $$
> j'_x \coloneqq F(j_x) \circ \phi_0, \qquad
>     m'_{x,y,z} \coloneqq F(m_{x,y,z}) \circ \phi_{\mathcal{C}(y,z), \mathcal{C}(x,y)}.
> $$

**证明.** 简记 $C_{ab} = \mathcal{C}(a, b)$。依次用 $\phi$ 的自然性、$\mathcal{C}$ 的结合律、$F$ 的结合相干六边形（定义 12.5）及 $\phi$ 的自然性：
  
$$
\begin{aligned}
&\; m'_{x,y,w} \circ (m'_{y,z,w} \otimes' \mathrm{id}) \\
    &= F\bigl(m_{x,y,w} \circ (m_{y,z,w} \otimes \mathrm{id})\bigr) \\
    &\quad \circ \phi_{C_{zw} \otimes C_{yz}, C_{xy}} \circ (\phi_{C_{zw}, C_{yz}} \otimes' \mathrm{id}) \\
    &= F\bigl(m_{x,z,w} \circ (\mathrm{id} \otimes m_{x,y,z}) \circ \alpha\bigr) \\
    &\quad \circ \phi_{C_{zw} \otimes C_{yz}, C_{xy}} \circ (\phi_{C_{zw}, C_{yz}} \otimes' \mathrm{id}) \\
    &= F(m_{x,z,w}) \circ F(\mathrm{id} \otimes m_{x,y,z}) \\
    &\quad \circ \phi_{C_{zw}, C_{yz} \otimes C_{xy}} \circ (\mathrm{id} \otimes' \phi_{C_{yz}, C_{xy}}) \circ \alpha' \\
    &= m'_{x,z,w} \circ (\mathrm{id} \otimes' m'_{x,y,z}) \circ \alpha'.
\end{aligned}
$$

  左单位律（右单位律对称）由 $\phi$ 自然性、$\mathcal{C}$ 单位律与 $F$ 左单位方块立得：
  
$$
\begin{aligned}
m'_{x,y,y} \circ (j'_y \otimes' \mathrm{id})
    &= F\bigl(m_{x,y,y} \circ (j_y \otimes \mathrm{id})\bigr) \circ \phi_{I, C_{xy}} \circ (\phi_0 \otimes' \mathrm{id}) \\
    &= F(\lambda_{C_{xy}}) \circ \phi_{I, C_{xy}} \circ (\phi_0 \otimes' \mathrm{id}) = \lambda'_{F(C_{xy})}.
\end{aligned}
$$

  对 $\mathcal{V}$-函子 $H$ 令 $(F_*H)_{x,y} = F(H_{x,y})$，对 $\mathcal{V}$-自然变换 $\alpha$ 令 $(F_*\alpha)_x = F(\alpha_x) \circ \phi_0$，由 $F$ 的函子性与 $\phi, \phi_0$ 的相干律即得 2-函子性（单对象情形恰退化为命题 12.6）。 $\blacksquare$

#### 例 13.4（基变换的四大实例）

  
1. **基础普通范畴**：可表 Lax 幺半函子 $V = \mathcal{V}(I, -) : \mathcal{V} \to \mathbf{Set}$ 诱导 $V_*(\mathcal{C}) = \mathcal{C}_0$；
2. **度量到预序**：强幺半函子 $F : \mathbf{Cost} \to \mathbf{Bool}$（$0 \mapsto \mathrm{true},\; r > 0 \mapsto \mathrm{false}$）把 Lawvere 度量空间映至其零距离预序（$x \le y \Leftrightarrow d(x, y) = 0$）；
3. **单纯范畴到同伦范畴**：连通分支强幺半函子 $\pi_0 : \mathbf{sSet} \to \mathbf{Set}$ 诱导 $(\pi_0)_* : \mathbf{sSet}\text{-}\mathbf{Cat} \to \mathbf{Cat}$，抽出单纯丰富范畴的同伦范畴 $\operatorname{Ho}(\mathcal{C})$；
4. **超范畴到线性范畴**：取偶部 Lax 幺半函子 $(-)_{\bar{0}} : \mathbf{SVect}_k \to \mathbf{Vect}_k$ 抽出任意超范畴的偶态射线性子范畴。

## 13.2 丰富预序、Quantale 与 Lawvere 度量空间

当丰富基退化为对称幺半预序 $(V, \le, \otimes, I)$ 时，所有交换图自动成立，公理化简为 $I \le \mathcal{C}(x, x)$ 与 $\mathcal{C}(y, z) \otimes \mathcal{C}(x, y) \le \mathcal{C}(x, z)$。

> [!NOTE] 定义 13.5（Quantale）
> **交换 Quantale**（量格） $(Q, \le, \otimes, I)$ 是同时为完备格的对称幺半预序，要求 $\otimes$ 对每个分量保持任意并 $\bigvee$。于是它自动闭，其内部态射对象（**剩余**）为 $[a, b] \coloneqq \bigvee \{c \in Q \mid c \otimes a \le b\}$。

除 $\mathbf{Bool}$ 与概率/模糊 Quantale $([0, 1], \le, \cdot, 1)$ 外，最具代表性的例子是 Lawvere 对度量空间的丰富范畴刻画：

> [!IMPORTANT] 定理 13.6（Lawvere 度量空间即 $\mathbf{Cost}$-丰富范畴）
> 取 Quantale $\mathbf{Cost} = ([0, \infty], \ge, +, 0)$（序取**大于等于 $\ge$**，$a \to b$ 意为 $a \ge b$，上确界为 $\inf$）。则：
>
> 1. $\mathbf{Cost}$-丰富范畴 $(X, d)$ 精确等价于**Lawvere 度量空间**：满足 $d(x, x) = 0$（来自 $0 \ge d(x, x)$）与三角不等式 $d(x, y) + d(y, z) \ge d(x, z)$（即态射复合）；
> 2. $\mathbf{Cost}$-函子 $f : (X, d_X) \to (Y, d_Y)$ 恰为**非扩张（1-Lipschitz）映射**：$d_X(x, x') \ge d_Y(f(x), f(x'))$；
> 3. $\mathbf{Cost}$ 的内部态射对象为截断减法 $[a, b] = \max(b - a, 0)$（约定 $[\infty, \infty] = 0$，与 $\inf\{c \ge 0 \mid c + a \ge b\}$ 一致；满足 $c + a \ge b \iff c \ge [a, b]$），使 $\mathbf{Cost}$ 自丰富为有向距离空间。

**证明.** 在 $\mathbf{Cost}$ 中 $I = 0$，单位公理 $0 \ge d(x, x)$ 结合非负性即 $d(x, x) = 0$；复合公理 $d(y, z) + d(x, y) \ge d(x, z)$ 即三角不等式；函子条件即 $d_X(x, x') \ge d_Y(f(x), f(x'))$；剩余 $[a, b] = \inf\{c \ge 0 \mid c + a \ge b\} = \max(b - a, 0)$（约定 $[\infty, \infty] = 0$）。 $\blacksquare$

#### 例 13.7（带权有向图与热带矩阵最短路）

  Lawvere 度量特意放宽对称性与有限性以适配单行道耗时、登山能耗与不可达点（$d = \infty$）。任意非负边权有向图 $G$ 都通过取两点间所有有限有向路径权重的下确界自由生成 Lawvere 度量空间 $d_G(u, v) = \inf_{\gamma : u \rightsquigarrow v} w(\gamma)$，无可达路径时取 $\infty$。特别地，当 $G$ 为具有 $n \ge 1$ 个顶点的**有限**非负权有向图时，取邻接矩阵 $M_G$（对角元 $0$、无边处 $\infty$），在**热带半环**（min-plus）上做矩阵乘法 $(A \star B)_{ij} \coloneqq \min_k (A_{ik} + B_{kj})$；因无负权环的最短路径至多包含 $n - 1$ 条边，对 $M_G$ 反复平方至多 $\lceil \log_2 \max(n - 1, 1) \rceil$ 步即收敛至精确距离矩阵 $d_G$。例如三顶点有向图 $Y$（$x \xrightarrow{4} y,\; x \xrightarrow{3} z,\; y \xrightarrow{3} x,\; z \xrightarrow{4} y$）：
  
$$
M_Y = \begin{pmatrix} 0 & 4 & 3 \\ 3 & 0 & \infty \\ \infty & 4 & 0 \end{pmatrix}
    \quad\Longrightarrow\quad
    d_Y = M_Y \star M_Y = \begin{pmatrix} 0 & 4 & 3 \\ 3 & 0 & 6 \\ 7 & 4 & 0 \end{pmatrix}.
$$

分析学中的 **Cauchy 完备性**同样可由丰富范畴论刻画。对 $\mathcal{V}$-范畴 $\mathcal{C}, \mathcal{D}$，一个**$\mathcal{V}$-副函子**（distributor） $\Phi : \mathcal{C} \nrightarrow \mathcal{D}$ 是 $\mathcal{V}$-函子 $\Phi : \mathcal{D}^{\mathrm{op}} \otimes \mathcal{C} \to \mathcal{V}$。在 $\mathbf{Cost}$ 上，$\Phi : X \nrightarrow Y$ 满足 $d_Y(y', y) + \Phi(y, x) + d_X(x, x') \ge \Phi(y', x')$，副函子复合恰为热带乘法 $(\Psi \odot \Phi)(z, x) = \inf_y (\Psi(z, y) + \Phi(y, x))$。每个点 $x \in X$（视为 $x : \mathbf{1} \to X$）诱导一对伴随副函子 $x_* = d(-, x) : \mathbf{1} \nrightarrow X$ 与 $x^* = d(x, -) : X \nrightarrow \mathbf{1}$。

> [!IMPORTANT] 定理 13.8（Lawvere Cauchy 完备性定理）
> 对称经典度量空间 $(X, d)$ **Cauchy 完备**，当且仅当每一对伴随 $\mathbf{Cost}$-副函子 $\Phi : \mathbf{1} \nrightarrow X$ 与 $\Psi : X \nrightarrow \mathbf{1}$（满足单位 $0 \ge \inf_y (\Psi(y) + \Phi(y))$ 与余单位 $\Phi(y) + \Psi(z) \ge d(y, z)$）都由某个点 $x \in X$ 表出（$\Phi = x_*,\; \Psi = x^*$）。

直观上，任意 Cauchy 列 $(x_n)$ 均通过极限给出伴随副函子 $\Phi(y) \coloneqq \lim_n d(y, x_n)$ 与 $\Psi(y) \coloneqq \lim_n d(x_n, y)$，而它由 $x \in X$ 表出恰等价于 $\lim_n d(x_n, x) = 0$——**极限点即表出伴随副函子的对象**。

## 13.3 超范畴：$\mathbf{SVect}_k$-丰富范畴与 Koszul 符号律

本节固定域 $k$ 且假定特征 $\mathrm{char}(k) \neq 2$。

> [!NOTE] 定义 13.9（超向量空间范畴 $\mathbf{SVect}_k$ 与 Koszul 符号编织）
> **超向量空间**是 $\mathbb{Z}/2\mathbb{Z}$-分次 $k$-向量空间 $V = V_{\bar{0}} \oplus V_{\bar{1}}$（偶部 $V_{\bar{0}}$、奇部 $V_{\bar{1}}$）；齐次非零元素 $v \in V_p$ 的**奇偶度**记作 $|v| = p \in \mathbb{Z}/2\mathbb{Z} = \{\bar{0}, \bar{1}\}$。范畴 $\mathbf{SVect}_k$ 以超向量空间为对象、**偶（保奇偶）线性映射** $f : V \to W$（$f(V_p) \subseteq W_p$）为态射，配备：
>
> 1. 张量积 $(V \otimes W)_p \coloneqq \bigoplus_{a+b=p} (V_a \otimes_k W_b)$，单位 $k = k_{\bar{0}} \oplus 0$；
> 2. 内部态射超空间 $\underline{\operatorname{Hom}}(V, W) = \underline{\operatorname{Hom}}(V, W)_{\bar{0}} \oplus \underline{\operatorname{Hom}}(V, W)_{\bar{1}}$（偶映射保奇偶、奇映射翻转奇偶 $f(V_p) \subseteq W_{p+\bar{1}}$）；
> 3. **Koszul 符号编织** $\sigma_{V,W} : V \otimes W \xrightarrow{\cong} W \otimes V$，在齐次元素上定义为
>
> $$
> \sigma_{V,W}(v \otimes w) \coloneqq (-1)^{|v||w|} w \otimes v.
> $$

易验证 $\sigma_{W,V} \circ \sigma_{V,W} = \mathrm{id}$ 且满足六边形公理，故 $(\mathbf{SVect}_k, \otimes_k, k, \sigma)$ 是**对称闭幺半范畴**，且与无符号交换的普通 $\mathbb{Z}/2\mathbb{Z}$-分次向量空间在对称幺半意义下不等价——正是 $(-1)^{|v||w|}$ 刻画了费米子统计、外微分反交换律与超对称。

> [!NOTE] 定义 13.10（超范畴、超函子与齐次超自然变换）
> 1. **超范畴**（supercategory）即 $\mathbf{SVect}_k$-丰富范畴 $\mathcal{C}$：每个 $\mathcal{C}(x, y) = \mathcal{C}(x, y)_{\bar{0}} \oplus \mathcal{C}(x, y)_{\bar{1}}$ 为超向量空间，$\mathrm{id}_x$ 为偶态射，复合 $m$ 为偶线性映射（$|g \circ f| = |g| + |f| \pmod 2$）。
> 2. **超函子** $F : \mathcal{C} \to \mathcal{D}$ 即 $\mathbf{SVect}_k$-函子（保奇偶线性且尊重复合与恒等）。
> 3. 奇偶度为 $p \in \mathbb{Z}/2\mathbb{Z}$ 的**齐次超自然变换** $\alpha : F \Rightarrow G$ 是分量族 $\alpha_x \in \mathcal{D}(Fx, Gx)_p$，对任意齐次态射 $f \in \mathcal{C}(x, y)$ 满足 Koszul 自然性：
>
> $$
> \alpha_y \circ F(f) = (-1)^{p|f|} G(f) \circ \alpha_x.
> $$
>
>     （$p = \bar{0}$ 即标准 $\mathbf{SVect}_k$-自然变换 $k \to [\mathcal{C}, \mathcal{D}](F, G)$；$p = \bar{1}$ 对应 $\mathbf{SVect}_k$ 中的（偶）态射 $k^{\bar{1}} \to [\mathcal{C}, \mathcal{D}](F, G)$，等价于奇线性映射 $k \to [\mathcal{C}, \mathcal{D}](F, G)$。）

> [!IMPORTANT] 定理 13.11（超互换律 Super-Interchange Law）
> 设 $\mathcal{C}, \mathcal{D}$ 为超范畴。其 $\mathbf{SVect}_k$-丰富张量积 $\mathcal{C} \boxtimes \mathcal{D}$ 以 $\operatorname{Ob}(\mathcal{C}) \times \operatorname{Ob}(\mathcal{D})$ 为对象，态射超空间为 $\mathcal{C}(x, x') \otimes_k \mathcal{D}(y, y')$，复合由 Koszul 编织定义为 $m_{\mathcal{C} \boxtimes \mathcal{D}} \coloneqq (m_{\mathcal{C}} \otimes m_{\mathcal{D}}) \circ (\mathrm{id} \otimes \sigma \otimes \mathrm{id})$。于是在 $\mathcal{C} \boxtimes \mathcal{D}$ 及任意**幺半超范畴**（配备幺半超函子 $\otimes : \mathcal{C} \boxtimes \mathcal{C} \to \mathcal{C}$）中，对任意齐次态射 $f, g, h, \ell$ 均成立**超互换律**：
>
> $$
> (f \otimes g) \circ (h \otimes \ell) = (-1)^{|g||h|} (f \circ h) \otimes (g \circ \ell).
> $$

**证明.** 直接计算 $m_{\mathcal{C} \boxtimes \mathcal{D}}$ 在齐次元素 $(f \otimes g) \otimes (h \otimes \ell)$ 上的作用：
  
$$
\begin{aligned}
m_{\mathcal{C} \boxtimes \mathcal{D}}\big((f \otimes g) \otimes (h \otimes \ell)\big)
    &= (m_{\mathcal{C}} \otimes m_{\mathcal{D}}) \circ (\mathrm{id} \otimes \sigma \otimes \mathrm{id})\big(f \otimes g \otimes h \otimes \ell\big) \\
    &= (m_{\mathcal{C}} \otimes m_{\mathcal{D}})\big((-1)^{|g||h|}\, f \otimes h \otimes g \otimes \ell\big) \\
    &= (-1)^{|g||h|}\, (f \circ h) \otimes (g \circ \ell).
\end{aligned}
$$

  因 $m_{\mathcal{C}}, m_{\mathcal{D}}$ 为偶线性映射，唯一符号 $(-1)^{|g||h|}$ 全源自 $\sigma$ 将 $g$ 越过 $h$。对幺半超范畴，在等式两边施加保复合的超函子 $\otimes : \mathcal{C} \boxtimes \mathcal{C} \to \mathcal{C}$ 立得结论。 $\blacksquare$

在**超弦图**中，这一规律表现为明确的几何符号规则：将两个奇态射方框（$|g|=|h|=\bar{1}$）错位滑过彼此的水平高度时，**必须附带负号 $(-1)$**；唯有偶态射可以无符号变化地自由滑动。

```mermaid
flowchart LR
    L["左侧超弦图: (id ⊗ g) ∘ (h ⊗ id)<br/>奇态射 h 在左, 奇态射 g 在右"]
    R["右侧超弦图: (h ⊗ id) ∘ (id ⊗ g)<br/>滑动奇态射越过彼此"]
    L ---|"= (-1)^{|g||h|} = -1 (当 |g|=|h|=1)"| R
```

#### 例 13.12（超代数、奇偶移位函子与紧闭超迹）

  
1. **超代数与 Clifford 代数 $Cl_n$**：$\mathbf{SVect}_k$ 中的幺半群对象即**超代数**，等价于单对象超范畴 $\mathbf{B}A$，如外代数 $\Lambda(V)$ 与由奇生成元 $e_i e_j + e_j e_i = -2\delta_{ij}$ 生成的 Clifford 代数 $Cl_n$。
2. **奇偶移位超函子 $\Pi$**：定义 $\Pi V \coloneqq k^{\bar{1}} \otimes V$（互换偶奇部），由超互换律在齐次态射上自然附带符号 $\Pi(f) = (-1)^{|f|} f$。尽管 $\Pi V$ 与 $V$ 一般无偶同构，但存在典范**奇同构** $\pi_V : V \xrightarrow{\cong} \Pi V$（构成奇超自然变换 $\mathrm{id} \Rightarrow \Pi$）。
3. **紧闭超迹 $\operatorname{str}$ 与超维数**：在紧闭超范畴 $\mathbf{FdSVect}_k$ 中，把命题 12.15 的范畴迹改用 Koszul 编织 $\sigma_{V, V^*}$ 计算（取齐次基 $\{e_i\}$ 与对偶基 $\{e^i\}$，$|e^i| = |e_i|$），对任意偶自态射 $f = f_{\bar{0}} \oplus f_{\bar{1}}$ 有（对奇自态射自然延拓为 $\operatorname{str}(f) = 0$）：
    
$$
\begin{aligned}
\operatorname{Tr}_{\mathbf{SVect}}(f)
      &= \varepsilon_V \circ \sigma_{V, V^*} \circ (f \otimes \mathrm{id}_{V^*})\Big(\sum_i e_i \otimes e^i\Big) \\
      &= \sum_i (-1)^{|e_i|^2} e^i(f(e_i))
       = \operatorname{Tr}(f_{\bar{0}}) - \operatorname{Tr}(f_{\bar{1}}) \eqqcolon \operatorname{str}(f).
\end{aligned}
$$

    由此自动导出**超维数** $\operatorname{sdim}(V) = \dim V_{\bar{0}} - \dim V_{\bar{1}}$（如 $\operatorname{sdim}(k^{1|1}) = 1 - 1 = 0$，精确刻画玻色–费米自由度相消），成为 Lie 超代数表示论、费米子 TQFT 与 Khovanov–Lauda 奇范畴化的核心不变量。

## 13.4 丰富米田引理、加权极限与 Day 卷积

以下设 $(\mathcal{V}, \otimes, I, [-,-])$ 为完备余完备对称闭幺半范畴（Bénabou 宇宙）。由张量–Hom 伴随，$\mathcal{V}$ **自丰富**为 $\mathcal{V}$-范畴（$\mathcal{V}(X, Y) \coloneqq [X, Y]$）。对小 $\mathcal{V}$-范畴 $\mathcal{C}$，函子 $\mathcal{V}$-范畴 $[\mathcal{C}, \mathcal{V}]$ 的态射对象由第 8 章端概念的丰富推广（$\mathcal{V}$-丰富端）定义：$[\mathcal{C}, \mathcal{V}](F, G) \coloneqq \int_{c \in \mathcal{C}} [F(c), G(c)] \in \operatorname{Ob}(\mathcal{V})$，其基础集 $\mathcal{V}(I, [\mathcal{C}, \mathcal{V}](F, G))$ 恰为 $\mathcal{V}\text{-}\operatorname{Nat}(F, G)$。

> [!IMPORTANT] 定理 13.13（丰富米田引理 Enriched Yoneda Lemma）
> 设 $\mathcal{C}$ 为小 $\mathcal{V}$-范畴，$a \in \operatorname{Ob}(\mathcal{C})$，$F : \mathcal{C} \to \mathcal{V}$ 为 $\mathcal{V}$-函子。则在 $\mathcal{V}$ 中存在关于 $a, F$ 自然的同构：
>
> $$
> [\mathcal{C}, \mathcal{V}](\mathcal{C}(a, -), F) \;=\; \int_{c \in \mathcal{C}} [\mathcal{C}(a, c), F(c)] \;\cong\; F(a).
> $$
>
>   特别地，丰富米田嵌入 $\mathbf{y} : \mathcal{C}^{\mathrm{op}} \to [\mathcal{C}, \mathcal{V}]$ 是**$\mathcal{V}$-全忠实**的。

**证明.** 对任意探测对象 $V \in \operatorname{Ob}(\mathcal{V})$，由端与张量–Hom 伴随，$\mathcal{V}(V, \int_c [\mathcal{C}(a, c), Fc])$ 一一对应于外自然楔族 $\theta_c : V \otimes \mathcal{C}(a, c) \to Fc$。定义双向对应：
  
- 正向：给定 $v : V \to F(a)$，令 $\Phi(v)_c \coloneqq \operatorname{ev} \circ \gamma \circ (v \otimes F_{a,c}) : V \otimes \mathcal{C}(a, c) \to F(a) \otimes [F(a), F(c)] \to F(c)$（$F$ 保持复合保证其为楔）；
- 反向：给定楔 $\theta$，令 $\Psi(\theta) \coloneqq \theta_a \circ (\mathrm{id}_V \otimes j_a) \circ \rho_V^{-1} : V \to F(a)$。

  由 $F_{a,a} \circ j_a = j_{F(a)}$ 立得 $\Psi(\Phi(v)) = v$；反之对楔 $\theta$ 沿复合 $m_{a,a,c}$ 与单位 $j_a$ 使用外自然性立得 $\Phi(\Psi(\theta))_c = \theta_c$。由普通米田引理，两端在 $\mathcal{V}$ 中自然同构。 $\blacksquare$

在一般 $\mathcal{V}$-范畴中，仅靠常值权 $I$ 定义的**普通锥形极限不再够用**。例如，即使指标 $\mathcal{J} = \mathbf{I}$ 只有单对象，我们仍需要用任意 $V \in \mathcal{V}$ 缩放对象 $X \in \mathcal{C}$——即**余张量 / 幂**（cotensor / power） $X^V$（文献中亦常记作 $\{V, X\}$）与**张量 / 余幂**（tensor / copower） $V \odot X$：

$$
\mathcal{C}(A, X^V) \cong [V, \mathcal{C}(A, X)], \qquad
  \mathcal{C}(V \odot X, A) \cong [V, \mathcal{C}(X, A)].
$$

在 2-范畴（$\mathbf{Cat}$-丰富）中，逗号对象、插入子（inserters）与等化 2-胞（equifiers）同样无法写成锥形极限，却全部统一于**加权极限**：

> [!NOTE] 定义 13.14（加权极限与加权余极限）
> 设 $D : \mathcal{J} \to \mathcal{C}$ 为小 $\mathcal{V}$-图式，$W : \mathcal{J} \to \mathcal{V}$ 为**权**（weight）。$D$ 关于 $W$ 的**加权极限** $\lim^W D$ 与（对 $W : \mathcal{J}^{\mathrm{op}} \to \mathcal{V}$ 的）**加权余极限** $\operatorname{colim}^W D$ 分别由 $\mathcal{V}$-自然同构刻画：
>
> $$
> \begin{aligned}
> \mathcal{C}(X, \lim\nolimits^W D) &\;\cong\; [\mathcal{J}, \mathcal{V}]\big(W,\; \mathcal{C}(X, D(-))\big), \\
>     \mathcal{C}(\operatorname{colim}^W D, X) &\;\cong\; [\mathcal{J}^{\mathrm{op}}, \mathcal{V}]\big(W,\; \mathcal{C}(D(-), X)\big).
> \end{aligned}
> $$
>
>   若 $\mathcal{C}$ 具幂/余幂与 $\mathcal{V}$-丰富端/余端（例如同时具全部小锥形极限/余极限），则有如下丰富端公式：
>
> $$
> \lim\nolimits^W D \;\cong\; \int_{j \in \mathcal{J}} D(j)^{W(j)}, \qquad
>     \operatorname{colim}^W D \;\cong\; \int^{j \in \mathcal{J}} W(j) \odot D(j)
> $$
>
>   （在 $\mathcal{C} = \mathcal{V}$ 中即为 $\int_j [W(j), D(j)]$ 与 $\int^j W(j) \otimes D(j)$）。特例囊括：$\mathcal{V} = \mathbf{Set},\; W = \Delta 1$ 恢复第 5 章普通锥形极限；$\mathcal{J} = \mathbf{I},\; W(*) = V$ 给出幂 $X^V$ 与张量 $V \odot X$；$\mathcal{V} = \mathbf{Cat}$ 给出 2-范畴插入子、等化 2-胞与同伦拉回；预层 $F \in [\mathcal{C}^{\mathrm{op}}, \mathcal{V}]$ 对协变米田嵌入 $\mathbf{y}_{\mathrm{co}} : \mathcal{C} \to [\mathcal{C}^{\mathrm{op}}, \mathcal{V}]$ 的密度公式写为 $F \cong \operatorname{colim}^F \mathbf{y}_{\mathrm{co}}$（对偶地，对 $F \in [\mathcal{C}, \mathcal{V}]$ 与 $\mathbf{y} : \mathcal{C}^{\mathrm{op}} \to [\mathcal{C}, \mathcal{V}]$ 亦有 $F \cong \operatorname{colim}^F \mathbf{y}$）。

利用加权余极限（余端）构造的 Day 卷积，将第 12 章的 `Applicative` 与丰富米田引理统一在同一框架下。

> [!IMPORTANT] 定理 13.15（Day 卷积与 Lax 幺半函子的幺半群刻画）
> 设 $(\mathcal{C}, \otimes_{\mathcal{C}}, I_{\mathcal{C}})$ 为小（对称）幺半 $\mathcal{V}$-范畴。对 $F, G \in [\mathcal{C}, \mathcal{V}]$，定义**Day 卷积**与单位 $J_{\mathrm{Day}} \coloneqq \mathcal{C}(I_{\mathcal{C}}, -)$：
>
> $$
> (F \otimes_{\mathrm{Day}} G)(c) \coloneqq \int^{x, y \in \mathcal{C}} \mathcal{C}(x \otimes_{\mathcal{C}} y, c) \otimes F(x) \otimes G(y).
> $$
>
>   则：
>
> 1. $([\mathcal{C}, \mathcal{V}], \otimes_{\mathrm{Day}}, J_{\mathrm{Day}})$ 为（对称）**闭幺半 $\mathcal{V}$-范畴**，内部 Hom 为 $[G, H]_{\mathrm{Day}}(x) \cong \int_{y \in \mathcal{C}} [G(y), H(x \otimes_{\mathcal{C}} y)]$；
> 2. 逆变米田嵌入 $\mathbf{y} : \mathcal{C}^{\mathrm{op}} \to [\mathcal{C}, \mathcal{V}]$ 是**强幺半函子**：$\mathbf{y}(a) \otimes_{\mathrm{Day}} \mathbf{y}(b) \cong \mathbf{y}(a \otimes_{\mathcal{C}} b)$；
> 3. $([\mathcal{C}, \mathcal{V}], \otimes_{\mathrm{Day}}, J_{\mathrm{Day}})$ 中的**幺半群对象**一一对应于 **Lax 幺半 $\mathcal{V}$-函子** $(F, \phi, \phi_0) : \mathcal{C} \to \mathcal{V}$。

**证明.** (1) 结合律与单位律由余端 Fubini 定理与余米田约化立得；闭结构由余端与丰富米田引理（定理 13.13）直接推出：
  
$$
\begin{aligned}
[\mathcal{C}, \mathcal{V}](F \otimes_{\mathrm{Day}} G, H)
    &\cong \int_{x, y} \Big[Fx \otimes Gy,\; \int_c [\mathcal{C}(x \otimes_{\mathcal{C}} y, c), Hc]\Big] \\
    &\cong \int_{x, y} \big[Fx,\; [Gy, H(x \otimes_{\mathcal{C}} y)]\big]
     \cong [\mathcal{C}, \mathcal{V}]\big(F,\; [G, H]_{\mathrm{Day}}\big).
\end{aligned}
$$

  (2) 对 $\mathbf{y}(a) = \mathcal{C}(a, -)$ 与 $\mathbf{y}(b) = \mathcal{C}(b, -)$ 连续两次余米田约化：
  
$$
(\mathbf{y}(a) \otimes_{\mathrm{Day}} \mathbf{y}(b))(c)
    = \int^{x,y} \mathcal{C}(x \otimes_{\mathcal{C}} y, c) \otimes \mathcal{C}(a, x) \otimes \mathcal{C}(b, y)
    \cong \mathcal{C}(a \otimes_{\mathcal{C}} b, c).
$$

  (3) 在 (1) 中令 $G = H = F$，乘法 $\mu : F \otimes_{\mathrm{Day}} F \to F$ 精确对应于自然族 $\phi_{x,y} : Fx \otimes Fy \to F(x \otimes_{\mathcal{C}} y)$；由丰富米田引理，单位 $\eta : \mathcal{C}(I_{\mathcal{C}}, -) \to F$ 精确对应于 $\phi_0 : I \to F(I_{\mathcal{C}})$；而 $\mu, \eta$ 的幺半群结合律与单位律逐项翻译为定义 12.5 的相干图。 $\blacksquare$

结合第 12 章与本章结论，在理想化函数式编程范畴 $\mathbf{Hask}$ 中可得如下对称刻画：

$$
\begin{aligned}
\texttt{Monad} &\;\equiv\; ([\mathbf{Hask}, \mathbf{Hask}],\; \circ,\; \mathrm{Id}) \text{ 中的幺半群对象}, \\
  \texttt{Applicative} &\;\equiv\; ([\mathbf{Hask}, \mathbf{Hask}],\; \otimes_{\mathrm{Day}},\; \mathrm{Id}) \text{ 中的幺半群对象}.
\end{aligned}
$$

> [!WARNING] 丰富范畴论中的常见误区：锥形极限、奇偶符号与特征 2
> 1. **误将锥形极限当成全部极限**：$\mathcal{V}$-完备性同时需要锥形极限与所有幂 $X^V$（Kelly 完备性定理），否则将遗漏 2-范畴插入子等核心构造。
> 2. **混淆 $\mathbf{SVect}_k$ 中的偶态射与奇超自然变换**：基础普通范畴 $(\mathcal{C})_0$ 仅留偶态射，丰富态射超空间则含偶、奇两部；奇超自然变换（如 $\pi : \mathrm{id} \Rightarrow \Pi$）的自然性必须附带 Koszul 符号 $(-1)^{|f|}$。
> 3. **忽略 $\mathrm{char}(k) \neq 2$**：特征 $2$ 下 $-1 = +1$，Koszul 符号编织退化，超互换律与超迹的负号随之消失。

> [!NOTE] 丰富范畴论的统一图景
> 丰富范畴论表明：预序、度量、线性代数、同调代数、超代数、2-范畴与同伦论都可视为米田引理、加权极限与 Day 卷积在不同丰富基 $\mathcal{V}$ 下的特例。特别是取 $\mathcal{V} = \mathbf{SVect}_k$ 时，对称编织中的 Koszul 符号 $(-1)^{|v||w|}$ 自然导出超互换律、超弦图错位负号与紧闭超迹，体现了丰富化框架将底层对称结构系统提升至高阶图形演算的一般机制。

——

#### 代码与类型镜像：热带最短路、$\mathbf{SVect}_\mathbb{R}$ 超互换律验证与 Haskell `Day` 卷积

**TypeScript 实现**（Lawvere 热带最短路 + $\mathbf{SVect}_\mathbb{R}$ 超张量、超迹与超互换律数值校验）：

```typescript
// 第一部分: Cost-丰富范畴 / 热带矩阵乘法求 Lawvere 距离
type CostMat = number[][];
function tropicalMul(A: CostMat, B: CostMat): CostMat {
  const n = A.length;
  return Array.from({ length: n }, (_, i) =>
    Array.from({ length: n }, (_, j) => {
      let best = Infinity;
      for (let k = 0; k < n; k++) {
        const c = A[i][k] + B[k][j];
        if (c < best) best = c;
      }
      return best;
    })
  );
}
function toLawvereMetric(M: CostMat): CostMat {
  let cur = M.map(r => r.slice());
  for (let s = 1; s < M.length - 1; s *= 2) {
    cur = tropicalMul(cur, cur);
  }
  return cur;
}

// 第二部分: SVect 齐次超矩阵、超迹与超互换律校验
interface SuperMap {
  parity: 0 | 1;         // 0 为偶态射, 1 为奇态射
  domPar: (0 | 1)[];     // 定义域各基向量奇偶度
  codPar: (0 | 1)[];     // 值域各基向量奇偶度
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

// Koszul 符号张量积: 按定义域基向量奇偶度附带 (-1) 符号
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
  for (let i = 0; i < f.mat.length; i++)
    tr += (f.domPar[i] === 0 ? 1 : -1) * f.mat[i][i];
  return tr;
}

// 在 R(1|1) 上验证奇态射超互换律产生负号 (-1) 且 sdim = 0
const p11: (0 | 1)[] = [0, 1];
const mk11 = (p: 0 | 1, mat: number[][]): SuperMap =>
  ({ parity: p, domPar: p11, codPar: p11, mat });
const id11 = mk11(0, [[1, 0], [0, 1]]);
const oddH = mk11(1, [[0, 1], [1, 0]]);
const oddG = mk11(1, [[0, -1], [1, 0]]);
const lhs = superCompose(
  superTensor(id11, oddG), superTensor(oddH, id11)
);
const rhs = superCompose(
  superTensor(oddH, id11), superTensor(id11, oddG)
);
// 校验: lhs.mat[i][j] === -rhs.mat[i][j], superTrace(id11) === 0!
```

  
  **Haskell 实现**（`Day` 卷积余端编码：证明 Day 幺半群即 `Applicative`）：

```haskell
{-# LANGUAGE GADTs #-}

newtype Identity a = Identity { runIdentity :: a }

-- Day 卷积 (F x G)(c) = exists a b. (a -> b -> c) x F a x G b
data Day f g c where
  Day :: f a -> g b -> (a -> b -> c) -> Day f g c

instance Functor (Day f g) where
  fmap k (Day fa gb combine) = Day fa gb (\a b -> k (combine a b))

class Functor f => DayMonoid f where
  dUnit :: Identity a -> f a
  dMult :: Day f f a -> f a

-- 由 DayMonoid 直接导出标准 Applicative 操作
pureFromDay :: DayMonoid f => a -> f a
pureFromDay a = dUnit (Identity a)

apFromDay :: DayMonoid f => f (a -> b) -> f a -> f b
apFromDay ff fa = dMult (Day ff fa (\f a -> f a))

instance DayMonoid Maybe where
  dUnit (Identity a) = Just a
  dMult (Day (Just a) (Just b) h) = Just (h a b)
  dMult _                         = Nothing
```

——

## 本章习题

1. **13.1** **[基础]**  **加权有向图与 Lawvere 度量空间的非扩张映射**：考虑四顶点 $\{A, B, C, D\}$ 的 $\mathbf{Cost}$-加权有向图 $X$，有向边权为 $A \xrightarrow{3} B$、$B \xrightarrow{2} A$、$B \xrightarrow{5} C$、$C \xrightarrow{3} D$、$D \xrightarrow{3} B$、$A \xrightarrow{4} D$。(1) 写出邻接矩阵 $M_X$ 与通过热带矩阵乘法收敛后的距离矩阵 $d_X$；(2) 给定映射 $f : \{A, B, C, D\} \to \mathbf{Cost}$ 定义为 $f(A)=0,\; f(B)=2,\; f(C)=5,\; f(D)=4$，检验 $f$ 是否构成 $\mathbf{Cost}$-函子（即对所有顶点对 $u, v$ 满足 $d_X(u, v) \ge \max(f(v) - f(u), 0)$）。
2. **13.2** **[基础]**  **基变换函子的检验与偶部函子非强性**：设 $(F, \phi, \phi_0) : \mathcal{V} \to \mathcal{W}$ 为 Lax 幺半函子。(1) 补全命题 13.3 的细节：验证基变换 $F_*$ 保持 $\mathcal{V}$-函子的复合与恒等，并检验 $(F_*\alpha)_x = F(\alpha_x) \circ \phi_0$ 确满足 $\mathcal{W}$-自然性方块；(2) 证明取偶部函子 $(-)_{\bar{0}} : \mathbf{SVect}_k \to \mathbf{Vect}_k$ 是对称 Lax 幺半函子，但构造具体超向量空间 $V, W$ 证明它**不是**强幺半函子（$(V \otimes W)_{\bar{0}} \neq V_{\bar{0}} \otimes W_{\bar{0}}$）。
3. **13.3** **[进阶]**  **奇偶移位超函子 $\Pi$ 与奇超自然变换**：在 $\mathbf{SVect}_k$（$\mathrm{char}(k) \neq 2$）中定义奇偶移位超函子 $\Pi V \coloneqq k^{\bar{1}} \otimes V$，在齐次线性映射 $f : V \to W$ 上由超互换律给出 $\Pi(f)(e \otimes v) = (-1)^{|f|} e \otimes f(v)$（$e$ 为 $k^{\bar{1}}$ 的非零基元）。(1) 验证 $\Pi$ 是 $\mathbf{SVect}_k$-丰富函子（特别检验复合律 $\Pi(g \circ f) = \Pi(g) \circ \Pi(f)$ 的符号）；(2) 构造典范奇同构族 $\pi_V : V \to \Pi V,\; v \mapsto e \otimes v$，验证其满足奇超自然性 $\pi_W \circ f = (-1)^{|f|} \Pi(f) \circ \pi_V$；(3) 讨论同构 $\Pi(V \otimes W) \cong (\Pi V) \otimes W \cong V \otimes (\Pi W)$ 中第二个同构所必须附带的 Koszul 符号。
4. **13.4** **[进阶]**  **超迹的符号循环性与超维数乘法性**：在紧闭超范畴 $\mathbf{FdSVect}_k$ 中，设齐次线性映射 $f : V \to W$ 与 $g : W \to V$ 满足 $|f| + |g| = \bar{0}$（故 $g \circ f$ 与 $f \circ g$ 皆为偶态射）。(1) 通过块矩阵展开或直接借助 $\mathbf{SVect}_k$ 的 Koszul 编织 $\sigma$ 证明**超迹的符号循环性**：
  
$$
\operatorname{str}(g \circ f) = (-1)^{|f||g|} \operatorname{str}(f \circ g),
$$

  并解释为何当 $f, g$ 均为奇态射时出现负号；(2) 对任意偶态射 $f : V \to V$ 与 $g : W \to W$，证明 $\operatorname{str}(f \otimes g) = \operatorname{str}(f)\operatorname{str}(g)$，由此推出 $\operatorname{sdim}(V \otimes W) = \operatorname{sdim}(V)\operatorname{sdim}(W)$。
5. **13.5** **[挑战]**  **Day 卷积的单位律、对称性与幺半群结合律证明**：设 $(\mathcal{C}, \otimes_{\mathcal{C}}, I_{\mathcal{C}}, \gamma)$ 为小对称幺半 $\mathcal{V}$-范畴（$\mathcal{V}$ 为完备余完备对称闭幺半范畴）。(1) 利用丰富余端与丰富米田引理完整证明 Day 卷积的左单位同构 $J_{\mathrm{Day}} \otimes_{\mathrm{Day}} F \cong F$ 与对称同构 $F \otimes_{\mathrm{Day}} G \cong G \otimes_{\mathrm{Day}} F$；(2) 给出证明定理 13.15(3) 时，乘法 $\mu : F \otimes_{\mathrm{Day}} F \to F$ 的结合律如何精确等价于 Lax 幺半函子 $(F, \phi, \phi_0)$ 的结合相干六边形。
6. **13.6** **[编程]**  **Clifford 超代数 $Cl_2$ 数值实验与 Haskell `Day` 卷积**：(1) 在 TypeScript 中基于本章 `SuperMap` 引擎，在 $\mathbb{R}^{2|2}$ 上构造 Clifford 超代数 $Cl_2$ 的两个奇生成元 $e_1, e_2$（满足 $e_1^2 = e_2^2 = -I_4$ 且 $e_1 e_2 = -e_2 e_1$），计算 $\operatorname{str}(e_1), \operatorname{str}(e_2), \operatorname{str}(e_1 e_2)$ 并编程验证超互换律 $(e_1 \otimes e_2) \circ (e_2 \otimes e_1) = -(e_1 e_2) \otimes (e_2 e_1)$；(2) 在 Haskell 中为 `ZipList` 实现本章的 `DayMonoid` 实例，验证由此导出的 `pureFromDay` 与 `apFromDay` 与标准按位拉链应用函子完全一致，并实现 Day 卷积的对称同构 `swapDay :: Day f g a -> Day g f a` 与左单位消除 `elimLeft :: Functor f => Day Identity f a -> f a`。
