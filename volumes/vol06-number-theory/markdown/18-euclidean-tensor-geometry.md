# 第 18 章 欧氏张量几何：凸包平均宽度定价与张量界估计

> [!TIP] 在渐近谱上建立欧氏凸几何、非正曲率与平均宽度定价
> 第 17 章通过预序半环同态建立了张量的 Strassen 渐近谱 $\Delta(\mathcal{S})$ 与量子泛函框架。本章在两条相互咬合的主线上为渐近谱注入高维欧氏凸几何（呼应卷七第 4 章测度集中与卷五第 7 章 $\mathrm{CAT}(0)$ 度量几何）：
>
> 1. **群作用下的欧氏极小范数与矩多面体**：在复或实张量空间上引入 Hilbert–Schmidt 内积与局部线性群 $\mathrm{GL}(V_1)\times\cdots\times\mathrm{GL}(V_k)$ 作用，通过 Kempf–Ness 定理将轨道极小范数、张量容量与量子边缘多面体直接锚定至极稳定性；
> 2. **谱空间中的欧氏定价与平均宽度律**：将张量指标放置于实 Hilbert 空间的格点上，使任意两点间的二进制连线恰好以欧氏距离定价。谱点的代数公理刚性地迫使完备测地谱空间满足 $\mathrm{CAT}(0)$ 非正曲率，并迫使任意有限点集共享同一标签的对角张量恰好以其凸包的归一化高斯平均宽度定价。
>
>   这一体系既为矩阵乘法指数 $\omega$、交叉分解、无角集与算术电路下界提供定量几何对比工具，又构成第 19 章算术张量几何中阿基米德无穷位的局部分量。

## 18.1 张量空间的欧氏范数、矩映射与谱空间度规

### 18.1.1 Hilbert–Schmidt 内积、Kempf–Ness 定理与量子边缘多面体

设 $V_1, \dots, V_k$ 为有限维复（或实）内积空间，$\dim V_j = d_j \ge 1$，取标准正交基 $\{e_{j,1},\dots,e_{j,d_j}\}$。在张量积空间 $\mathcal{H} \coloneqq V_1 \otimes \cdots \otimes V_k$ 上赋予**Hilbert–Schmidt 内积**（Hilbert–Schmidt inner product，坐标下即 Frobenius 内积）：

$$
\langle S, T\rangle_F
  \coloneqq \sum_{i_1,\dots,i_k} \overline{S_{i_1\cdots i_k}}\,T_{i_1\cdots i_k},
  \qquad \|T\|_F \coloneqq \sqrt{\langle T, T\rangle_F}.
$$

结构群 $G \coloneqq \mathrm{GL}(V_1)\times\cdots\times\mathrm{GL}(V_k)$ 及其幺模子群 $G_0 \coloneqq \mathrm{SL}(V_1)\times\cdots\times\mathrm{SL}(V_k)$ 自然作用于 $\mathcal{H}$：$(g_1,\dots,g_k)\cdot (v_1\otimes\cdots\otimes v_k) \coloneqq (g_1 v_1)\otimes\cdots\otimes(g_k v_k)$。其极大紧子群 $K_{\mathrm{c}} \coloneqq \mathrm{U}(V_1)\times\cdots\times\mathrm{U}(V_k)$（实情形为 $\mathrm{O}(V_1)\times\cdots\times\mathrm{O}(V_k)$）严格保持 $\|\cdot\|_F$。对非零张量 $T \in \mathcal{H}$，将 $T$ 沿第 $j$ 指标展开为 $d_j \times \prod_{l\neq j} d_l$ 矩阵 $T_{(j)}$，定义第 $j$ **边缘约化密度矩阵**（reduced density matrix）：

$$
\rho_j(T) \coloneqq \frac{T_{(j)} T_{(j)}^*}{\|T\|_F^2}
  = \frac{\operatorname{Tr}_{\neq j}(T T^*)}{\|T\|_F^2} \in \operatorname{Herm}_+(V_j),
  \qquad \operatorname{Tr}(\rho_j(T)) = 1.
$$

> [!NOTE] 定义 18.1（矩映射、张量容量与量子边缘多面体）
> 设 $T \in \mathcal{H}\setminus\{0\}$ 为 $k$ 阶复张量。
>
> 1. **约化矩映射**（moment map）定义为将 $T$ 映至无迹 Hermite 算子组的映射
>
> $$
> \mu(T) \coloneqq \Bigl(\rho_1(T) - \frac{1}{d_1}I_{d_1},\,\dots,\,\rho_k(T) - \frac{1}{d_k}I_{d_k}\Bigr)
>       \in \bigoplus_{j=1}^k i\,\mathfrak{su}(V_j).
> $$
> 2. **Kempf–Ness 函数**定义为 $f_T(g) \coloneqq \ln\|g\cdot T\|_F^2$（$g\in G_0$）；$T$ 的**张量容量**（tensor capacity）定义为轨道标度不变极小范数
>
> $$
> \operatorname{cap}(T)
>       \coloneqq \inf_{g\in G_0}\|g\cdot T\|_F
>       = \inf_{g\in G} \frac{\|g\cdot T\|_F}{\prod_{j=1}^k |\det g_j|^{1/d_j}}.
> $$
> 3. 记 $\operatorname{spec}^\downarrow(\rho)$ 为密度矩阵 $\rho$ 降序排列的特征值向量。$T$ 的**矩多面体**（moment polytope，亦称**量子边缘多面体**，quantum marginal polytope）定义为 $G$-轨道闭包中全部非零张量的边缘谱集合：
>
> $$
> \Delta(T) \coloneqq \Bigl\{
>         \bigl(\operatorname{spec}^\downarrow(\rho_1(U)),\dots,\operatorname{spec}^\downarrow(\rho_k(U))\bigr)
>         : U \in \overline{G\cdot T}\setminus\{0\}
>       \Bigr\}.
> $$

Kirwan 凸性定理保证 $\Delta(T)$ 总是紧致凸多胞体；第 17 章中的量子泛函 $F^\theta(T)$ 正是在 $\Delta(T)$ 上极大化加权 von Neumann 熵 $\sum_{j=1}^k \theta_j H(\rho_j)$ 的指数值。以下核心定理刻画了轨道最小范数点、矩映射零点与几何不变量理论（GIT）稳定性之间的等价性。

> [!IMPORTANT] 定理 18.2（Kempf–Ness 定理与测地凸性）
> 设 $G_0 = \mathrm{SL}(V_1)\times\cdots\times\mathrm{SL}(V_k)$ 线性作用于复张量空间 $\mathcal{H}$，$T \in \mathcal{H}\setminus\{0\}$。
>
> 1. **（沿单参数子群的测地凸性）** 对任意无迹 Hermite 算子元组 $X = (X_1,\dots,X_k) \in \bigoplus_{j=1}^k i\,\mathfrak{su}(V_j)$ 与 $g \in G_0$，函数 $\varphi(t) \coloneqq \ln\|e^{tX} g\cdot T\|_F^2$ 在 ${\mathbb{R}}$ 上是光滑凸函数，且满足
>
> $$
> \varphi'(0) = 2\sum_{j=1}^k \operatorname{Tr}\bigl(X_j \rho_j(g\cdot T)\bigr),
>       \qquad \varphi''(0) \ge 0. \tag{18.1}
> $$
> 2. **（极小范数判准）** 向量 $T$ 在轨道 $G_0\cdot T$ 上达到范数最小值 $\|T\|_F = \operatorname{cap}(T)$，当且仅当 $\mu(T) = 0$，即所有单点边缘态均为极大混合态 $\rho_j(T) = I_{d_j}/d_j$（$1\le j\le k$）。
> 3. **（半稳定与极稳定刻画）** 轨道闭包满足 $0 \notin \overline{G_0\cdot T}$（即 $T$ 为 $G_0$-**半稳定**，等价于 $\operatorname{cap}(T) > 0$），当且仅当 $0 \in \mu(\overline{G_0\cdot T}\setminus\{0\})$（即均匀谱元组落在 $\Delta(T)$ 内）；进一步，$G_0\cdot T$ 为闭轨道（即 $T$ 为 $G_0$-**极稳定**，polystable），当且仅当 $G_0\cdot T$ 自身包含满足 $\mu(U) = 0$ 的极小范数点 $U$，且该极小范数点在 $K_{\mathrm{c}}$-作用下唯一。

**证明.** (1) 令 $U \coloneqq g\cdot T \neq 0$，并在 $\mathcal{H}$ 上定义 Hermite 算子 $A \coloneqq \sum_{j=1}^k I\otimes\cdots\otimes X_j\otimes\cdots\otimes I$，则 $e^{tX}U = e^{tA}U$。记 $N(t) \coloneqq \|e^{tA}U\|_F^2 = \langle U, e^{2tA}U\rangle_F$，则 $\varphi(t) = \ln N(t)$。对 $t$ 逐阶求导得

$$
N'(t) = 2\langle e^{tA}U, A e^{tA}U\rangle_F,
    \qquad
    N''(t) = 4\langle A e^{tA}U, A e^{tA}U\rangle_F = 4\|A e^{tA}U\|_F^2.
$$

  在 $t=0$ 处，利用第 $j$ 指标展开立得 $\langle U, (I\otimes\cdots\otimes X_j\otimes\cdots\otimes I)U\rangle_F = \|U\|_F^2\operatorname{Tr}(X_j \rho_j(U))$，故 $\varphi'(0) = N'(0)/N(0) = 2\sum_j \operatorname{Tr}(X_j\rho_j(U))$。二阶导数为

$$
\varphi''(t) = \frac{N''(t)N(t) - N'(t)^2}{N(t)^2}
    = \frac{4\bigl(\|A e^{tA}U\|_F^2\|e^{tA}U\|_F^2 - |\langle e^{tA}U, A e^{tA}U\rangle_F|^2\bigr)}{N(t)^2} \ge 0,
$$

  最后一步由 Cauchy–Schwarz 不等式直接成立。

  (2) 由 Cartan 极分解 $G_0 = (K_{\mathrm{c}}\cap G_0)\exp\bigl(\bigoplus_j i\,\mathfrak{su}(V_j)\bigr)$ 及 $K_{\mathrm{c}}$-不变性，任取 $g = u e^X \in G_0$（$u\in K_{\mathrm{c}}$），均有 $\|g\cdot T\|_F = \|e^X\cdot T\|_F$。若 $T$ 在 $G_0\cdot T$ 上达到范数极小，则对所有无迹 Hermite 元组 $X$ 必有 $\varphi'(0) = 0$。由于 $\operatorname{Tr}(X_j) = 0$，这等价于每个 $\rho_j(T)$ 与 $i\,\mathfrak{su}(V_j)$ 正交，即 $\rho_j(T)$ 为单位矩阵标量倍；结合 $\operatorname{Tr}(\rho_j(T)) = 1$ 得 $\rho_j(T) = I_{d_j}/d_j$，即 $\mu(T) = 0$。反之，若 $\mu(T) = 0$，则对任意 $X \in \bigoplus_j i\,\mathfrak{su}(V_j)$ 均有 $\varphi'(0) = 0$；由 (1) 的凸性推出 $\varphi(1) \ge \varphi(0)$，从而 $\|u e^X\cdot T\|_F = \|e^X\cdot T\|_F \ge \|T\|_F$，故 $T$ 为全局极小范数点。

  (3) *（证明要点）* 若 $G_0\cdot T$ 闭，则在非空闭轨道上连续函数 $\|U\|_F$ 必在某点 $U_0$ 达到正极小值，由 (2) 得 $\mu(U_0) = 0$。若 $U_1 = e^X U_0$ 亦达到极小值，则凸函数 $\varphi(t) = \ln\|e^{tX}U_0\|_F^2$ 在 $[0,1]$ 上常值，迫使 $\varphi''(0) = 0$，由 Cauchy–Schwarz 等号条件得 $AU_0 = \lambda U_0$；结合 $\varphi'(0) = 2\lambda = 0$ 知 $AU_0 = 0$，故 $U_1 = U_0$，即极小范数点在 $K_{\mathrm{c}}$-作用下唯一。反之，若 $\mu(U_0) = 0$，沿切空间垂直方向分析二阶变分并在极分解中取局部切片可证 $G_0\cdot U_0$ 必为闭轨道；而一般半稳定情形则在非零最小范数极限点 $U_* \in \overline{G_0\cdot T}\setminus\{0\}$ 处由 (2) 得 $\mu(U_*) = 0$。反过来，若均匀谱元组在 $\Delta(T)$ 内，则有非零矩映射零点在 $\overline{G\cdot T}$ 内。由 (2) 该点不属于 $G_0$ 的零锥，而零锥是 $G$-不变闭集，故 $T$ 半稳定。 $\blacksquare$

#### 例 18.3（三量子比特 $\mathrm{GHZ}$ 态、$W$ 态与严格半稳定态）

  考虑 $\mathcal{H} = {\mathbb{C}}^2\otimes{\mathbb{C}}^2\otimes{\mathbb{C}}^2$ 与 $G_0 = \mathrm{SL}_2({\mathbb{C}})^{\times 3}$。对任意 $T = (T_{ijk})_{i,j,k\in\{0,1\}}$，Cayley 四次超行列式 $\operatorname{Det}(T)$ 是 $G_0$-不变多项式环的唯一生成元。

1. **$\mathrm{GHZ}$ 态（极稳定）**：取 $\mathrm{GHZ} \coloneqq |000\rangle + |111\rangle$，则 $\|\mathrm{GHZ}\|_F = \sqrt{2}$，且 $\rho_1 = \rho_2 = \rho_3 = \frac{1}{2}I_2$，满足 $\mu(\mathrm{GHZ}) = 0$。由定理 18.2，$\mathrm{GHZ}$ 极稳定且 $\operatorname{cap}(\mathrm{GHZ}) = \sqrt{2}$。事实上，对任意 $\operatorname{Det}(T) \neq 0$ 的 $2\times 2\times 2$ 张量，其 $G_0$-轨道闭包含唯一（差紧群作用）形如 $c\,\mathrm{GHZ}$ 的极小范数代表，由 $\operatorname{Det}(c\,\mathrm{GHZ}) = c^4$ 得精确容量恒等式

$$
\operatorname{cap}(T) = \sqrt{2}\,|\operatorname{Det}(T)|^{1/4}. \tag{18.2}
$$
2. **$W$ 态（无偏移不稳定与偏移半稳定）**：取 $W \coloneqq |100\rangle + |010\rangle + |001\rangle$，则 $\|W\|_F = \sqrt{3}$，边缘态为 $\rho_1(W) = \rho_2(W) = \rho_3(W) = \operatorname{diag}(2/3, 1/3) \neq \frac{1}{2}I_2$。取单参数族 $g(t) = \operatorname{diag}(t^{-1}, t)^{\otimes 3} \in G_0$，则 $g(t)\cdot W = t^{-1}W \to 0$（$t\to\infty$），故在无偏移 $G_0$-作用下 $W$ 落入零锥（$\operatorname{Det}(W) = 0$，$\operatorname{cap}(W) = 0$）。记边缘最小特征值为 $p_j \coloneqq \lambda_{\min}(\rho_j) \in [0, 1/2]$，则 $W$ 的矩多面体是规则正四面体

$$
\Delta(W) = \operatorname{conv}\Bigl\{(0,0,0),\,(\tfrac{1}{2},\tfrac{1}{2},0),\,(\tfrac{1}{2},0,\tfrac{1}{2}),\,(0,\tfrac{1}{2},\tfrac{1}{2})\Bigr\},
$$

    恰好位于超平面 $p_1+p_2+p_3 \le 1$ 一侧，避开了极大混合顶点 $(\frac{1}{2},\frac{1}{2},\frac{1}{2}) \in \Delta(\mathrm{GHZ})$；若改取偏移目标谱 $\lambda^* = (2/3, 1/3)$，则 $W$ 在该偏移特征标下恰好满足偏移矩映射零点条件。
3. **严格半稳定但非极稳定态（$3\times 3\times 3$ 情形）**：由三量子比特的轨道分类，所有 $\operatorname{Det}(T)\neq 0$ 的三量子比特张量均落在 $c\,\mathrm{GHZ}$ 的闭轨道内，故无严格半稳定态；在更高维可见此现象，例如 ${\mathbb{C}}^3\otimes{\mathbb{C}}^3\otimes{\mathbb{C}}^3$。置 $T_{\mathrm{ss}} \coloneqq |000\rangle+|111\rangle+|222\rangle+|012\rangle$，取 $g(t) = \operatorname{diag}(t, t^{-1}, 1)\otimes\operatorname{diag}(1, t, t^{-1})\otimes\operatorname{diag}(t^{-1}, 1, t) \in \mathrm{SL}_3({\mathbb{C}})^{\times 3}$，则 $g(t)\cdot T_{\mathrm{ss}} = \Delta_3 + t^3|012\rangle \to \Delta_3 \coloneqq |000\rangle+|111\rangle+|222\rangle$（$t\to 0$）。因 $\Delta_3$ 极稳定且 $\operatorname{cap}(\Delta_3)=\sqrt{3}$，故 $\operatorname{cap}(T_{\mathrm{ss}})=\sqrt{3}>0$（半稳定）；但 $T_{\mathrm{ss}}$ 的第三指标切片张成空间 $\operatorname{span}(e_{00}, e_{11}, e_{22}+e_{01})$ 中仅有两枚线性无关的秩一矩阵，从而 $\operatorname{rank}(T_{\mathrm{ss}})=4>3=\operatorname{rank}(\Delta_3)$，表明 $\Delta_3\notin\mathrm{SL}_3({\mathbb{C}})^{\times 3}\cdot T_{\mathrm{ss}}$，轨道不闭。

### 18.1.2 对数渐近谱坐标、谱空间与 $\mathrm{CAT}(0)$ 非正曲率

现在从单个复张量空间的轨道几何过渡到任意域 $k$ 上全体张量的全局度量几何。回顾第 17 章，固定有限格点集 $J$（$|J|\ge 2$），在由直和 $\oplus$、张量积 $\otimes$ 与限制预序 $\le$ 构成的张量半环 $\mathcal{S}_J$ 上，每个谱点 $F \in \Delta(\mathcal{S}_J)$ 满足 $F(0)=0$、$F(1)=1$、单调性 $X\le Y \Rightarrow F(X)\le F(Y)$、加性 $F(X\oplus Y)=F(X)+F(Y)$ 与乘性 $F(X\otimes Y)=F(X)F(Y)$。引入**对数渐近谱坐标映射**（logarithmic asymptotic spectrum map）

$$
\Phi(T) : \Delta(\mathcal{S}_J) \to {\mathbb{R}}\cup\{-\infty\},
  \qquad \phi \mapsto \log_2 \phi(T)
$$

（换用自然对数 $\ln\phi(T)$ 仅差常数倍 $\ln 2$）。将 $H(T) \coloneqq \log_2 F(T)$（约定 $H(0) \coloneqq -\infty$）称为非零张量 $T$ 在谱点 $F$ 下的**谱价格**（spectral price）：张量积将价格相加，局部线性限制不增加价格。

对任意非空子集 $S \subseteq J$ 与整数 $q \ge 1$，记共享 $q$ 值标签的**对角张量**为 $\Delta_S(q) \coloneqq \sum_{j=1}^q \bigotimes_{s\in S} e_j$（其余格点补一维平凡空间）；对两点 $a\neq b$，记 $q$ 维**连线张量**（wire tensor）为 $E_{ab}(q) \coloneqq \Delta_{\{a,b\}}(q)$。令

$$
\delta(S) \coloneqq H(\Delta_S(2)),
  \qquad d(a, b) \coloneqq H(E_{ab}(2)).
$$

由 $\Delta_S(q)^{\otimes m} = \Delta_S(q^m)$ 与限制单调性，比较 $q^m$ 与 $2^r$ 立即给出 $H(\Delta_S(q)) = \delta(S)\log_2 q$。

> [!NOTE] 定义 18.4（谱空间与谱平坦空间）
> 设 $k$ 为任意域。一个 $k$ 上的**谱空间**（spectral space）是一个度量空间 $(X, d)$，配以对每个有限维张量 $T$ 及其指标在 $X$ 中的任意有限放置 $x = (x_1,\dots,x_r) \in X^r$ 赋予的价格 $H(T; x) \in {\mathbb{R}}\cup\{-\infty\}$，满足：
>
> 1. **（连线校准）** 任意两点 $a, b\in X$ 间的二进制连线价格等于其距离：$H(E_{ab}(2)) = d(a, b)$；零张量价格为 $-\infty$，单格点非零张量价格为 $0$；
> 2. **（相容谱点表示）** 对每个正直径有限子集 $S\subset X$，存在 $S$ 上的谱点 $F_S \in \Delta(\mathcal{S}_S)$，使对所有指标落于 $S$ 内的张量 $T$（同一格点的多个指标合并张量积，未用格点补一维空间）均有
>
> $$
> H(T; x) = \delta(S)\log_2 F_S(T),
> $$
>
>     且增大有限集 $S \subseteq S'$ 不改变 $H(T; x)$。
>
>   若欧氏空间 ${\mathbb{R}}^D$ 等距嵌入某谱空间中，则称该等距副本为 $D$ 维**谱平坦空间**（spectral $D$-flat）。

> [!IMPORTANT] 命题 18.5（谱价格基本演算与 Zariski 闭性）
> 在任意谱空间 $(X, d, H)$ 中，以下估计恒成立：
>
> 1. **（三角与生成树界）** $d$ 是伪度规；对任意有限非空集 $S\subset X$ 与任意连接 $S$（可经辅助点）的树 $\mathcal{T}$，均有
>
> $$
> \operatorname{diam}(S) \le \delta(S) \le \sum_{ab\in E(\mathcal{T})} d(a, b). \tag{18.3}
> $$
> 2. **（指标搬运 Lipschitz 界）** 对非零张量 $T$（第 $i$ 指标维数 $q_i$）的任意两次放置 $x, y \in X^r$，有
>
> $$
> |H(T; x) - H(T; y)| \le \sum_{i=1}^r d(x_i, y_i)\log_2 q_i. \tag{18.4}
> $$
> 3. **（普通求和界）** 若 $T_1, \dots, T_m$ 具有位于正直径有限集 $S$ 上的相同输出空间，则其普通线性张量和满足
>
> $$
> H\Bigl(\sum_{i=1}^m T_i\Bigr)
>       \le \delta(S)\log_2\sum_{i=1}^m 2^{H(T_i)/\delta(S)}
>       \le \max_{1\le i\le m} H(T_i) + \delta(S)\log_2 m. \tag{18.5}
> $$
> 4. **（退化闭性）** 在固定有限张量格式与固定放置 $x$ 下，若子集 $A$ 中所有非零张量均满足 $H(U; x) \le B$，则其 Zariski 闭包 $\overline{A}$ 中一切非零张量亦满足 $H(T; x) \le B$。

**证明.** (1) 将 $E_{ac}(2)$ 与 $E_{cb}(2)$ 在公共端点 $c$ 处缩并即经局部限制得到 $E_{ab}(2)$，故 $d(a,b) \le d(a,c)+d(c,b)$。对角张量 $\Delta_S(2)$ 在任意两点处抛弃其余分量即限制得 $E_{ab}(2)$，给出下界 $\operatorname{diam}(S)\le\delta(S)$；反之沿生成树 $\mathcal{T}$ 在每个顶点以局部线性映射强制所有入射边标签相等，即可由边连线张量积限制得 $\Delta_S(2)$，给出上界。

  (2) 将第 $i$ 指标从 $x_i$ 移至 $y_i$，只需外接一条 $q_i$ 维连线 $E_{x_i y_i}(q_i)$ 并在 $x_i$ 处缩并，价格增加至多 $d(x_i,y_i)\log_2 q_i$；对称地从 $y$ 移回 $x$ 即得 (18.4)。

  (3) 普通和 $\sum_{i=1}^m T_i$ 是直和 $\bigoplus_{i=1}^m T_i$ 在每个输出格点经块求和映射得到的限制，由谱点 $F_S$ 的单调性与可加性直接推出 (18.5)。

  (4) 记环境张量空间维数为 $D$。对任意 $n\ge 1$，映射 $U \mapsto U^{\otimes n}$ 是坐标的多项式映射，其像落在维数至多为 $M_n \coloneqq \binom{n+D-1}{D-1}$ 的子空间内，从而 $A$ 上像的线性张成包含 $\overline{A}$ 上一切 $T^{\otimes n}$。于是 $T^{\otimes n}$ 可表为至多 $M_n$ 个 $U_i^{\otimes n}$（$U_i\in A$）的标量线性组合。在 $x$ 处应用 (18.5) 并除以 $n$，得 $H(T; x) \le B + \frac{\delta(S)}{n}\log_2\binom{n+D-1}{D-1}$；令 $n\to\infty$ 即证。 $\blacksquare$

在谱空间中能否沿任意两点间按比例插入新格点并分析价格的凸性与曲率？事实上，纯代数的外代数反交换恒等式与交叉分解定理将直接导出完整的 Alexandrov 非正曲率几何。

> [!IMPORTANT] 定理 18.6（测地扩张、联合凸性与 $\mathrm{CAT}(0)$ 曲率定理）
> 设 $(X, d, H)$ 为任意域 $k$ 上的谱空间。
>
> 1. **（精确测地扩张与联合凸性）** $(X, d, H)$ 可保持全部张量价格地等距嵌入一个完备唯一测地谱空间 $\widehat{X}$。在 $\widehat{X}$ 中，若每个标记指标 $i$ 沿测地段 $[a_i, b_i]$ 处于分点 $z_i = [a_i, b_i]_{t_i}$，则对任意边缘概率为 $t_i$ 的端点联合分布 $\mu$，均有联合凸性 $H(T; z) \le \mathbb{E}_\mu H(T; x)$；特别地，任意两条测地线间距离满足凸性 $d([a,b]_t, [c,e]_t) \le (1-t)d(a,c)+t d(b,e)$。
> 2. **（平移交叉分解）** 对任意 $t, u > 0$，记 $S \coloneqq t^2+u^2$ 并取 $-S < \delta < S$。存在整系数张量分解（适用于一切域 $k$）与维数 $\log_2 d_X = nt+o(n)$、$\log_2 d_Y = nu+o(n)$，使得双连线张量表为普通和
>
> $$
> E_{X_+ X_-}(d_X) \otimes E_{Y_+ Y_-}(d_Y) = T_+ + T_-,
> $$
>
>     其中 $T_+$ 沿割 $X_+ Y_+ \mid X_- Y_-$ 的展开秩至多为 $2^{n\sqrt{S+\delta}+o(n)}$，$T_-$ 沿割 $X_+ Y_- \mid X_- Y_+$ 的展开秩至多为 $2^{n\sqrt{S-\delta}+o(n)}$。
> 3. **（$\mathrm{CAT}(0)$ 非正曲率）** 每个完备测地谱空间 $\widehat{X}$ 皆为 $\mathrm{CAT}(0)$ 空间（Hadamard 空间）：对任意 $x, y, z \in \widehat{X}$ 及其测地中点 $m = [x, y]_{1/2}$，平方中点不等式与四点不等式成立：
>
> $$
> \begin{align*}
> d(z, x)^2 + d(z, y)^2 &\ge 2 d(z, m)^2 + \tfrac{1}{2} d(x, y)^2, \tag{18.6} \\
>       d(A, C)^2 + d(B, D)^2 &\le d(A,B)^2 + d(B,C)^2 + d(C,D)^2 + d(D,A)^2. \tag{18.7}
> \end{align*}
> $$

**证明要点.** 分三步串联代数构造与度量几何：

1. *单点扩张与外代数凸性*：给定两点 $a, b$ 及 $\lambda_a,\lambda_b\ge0$、$\lambda_a + \lambda_b = d(a,b)$，通过 Strassen 严格谱比较引理（第 17 章）在张量半环中检验新增生成元 $E_{pa}(2), E_{pb}(2)$ 的目标价格 $\lambda_a,\lambda_b$ 在所有沿新点 $p$ 的余向量缩并下均相容，从而扩张谱点使 $d(a,p)=\lambda_a$、$d(p,b)=\lambda_b$。反复插入中点并取完备化得 $\widehat{X}$。对指标从 $a$ 移至 $b$，在 $k^Q$（$Q=q^n$）的 $l$ 阶外幂 $\bigwedge^l k^Q$ 上利用生成与湮灭算子的反交换关系 $D_j L_i + L_i D_j = \delta_{ij} I$，将 $T^{\otimes n}\otimes E_{ab}(\binom{Q}{l})$ 拆为两项并分别经 $\binom{Q}{l+1}$ 与 $\binom{Q}{l-1}$ 维连线实现，优化 $l$ 即得单指标凸性 $F(T_C)\le F(T_A)^{1-u}F(T_B)^u$；逐坐标迭代先得到独立选点的结论。要处理任意耦合，记除以 $n$ 并扣除辅助连线价格后的端点上界表为 $N$。沿一坐标切为 $N_0,N_1$，选 $l$ 使 $(d(a,b)/n)\log_2(\binom{Q}{l\pm1}/\binom Ql)=\pm c+o(1)$，其中 $c$ 为 $D=N_0-N_1$ 的最大、最小值的中点。两支可分别用 $(\min(N_0,N_1+c),N_1)$ 与 $(N_0,\min(N_1,N_0-c))$ 作上界，故差值改为 $\min(D,c)$ 与 $\max(D,c)$。这样差值的振幅减半，其余坐标的振幅不增。反复操作后各叶表任意接近单变量函数之和，对边缘相同的所有分布期望相同。固定分解深度令 $n\to\infty$ 消去普通求和误差，再令逼近误差趋于零即得结论。
2. *整系数交叉恒等式与范数刚性*：在 ${\mathbb{Z}}$ 上的无限维外代数中定义自由费米子场 $\psi(z)=\sum_{i\ge0}(c_i z^i+a_i z^{-i-1})$（$c_i,a_i$ 为生成、湮灭算子） 与能量分级 $h(I)=\sum_{i\in I}(i+1/2)$，对场的各阶差商导数取正规序乘积，用配对恒等式从正序与带分次符号的逆序乘积之差中提取标量核，按能量截断 $E+H\pm s$ 分别在两个交叉割上因式分解；由费米子配分函数 $Z(\lambda)=\prod_{i\ge 0}(1+e^{-\lambda(i+1/2)})$ 的渐近估计 $\log_2 D(H)\sim c\sqrt{H}$ 取 $H=(nt/c)^2$、$E=(nu/c)^2$、$s=\lfloor\delta n^2/c^2\rfloor$，即得 (2)。由此，若实赋范平面中任意开集的有限子集可由谱连线度规实现，则一旦对偶范数违背平行四边形法则 $\|tf+ug\|_*^2+\|tf-ug\|_*^2\le 2(t^2+u^2)$，便可选取平移参数 $\delta$ 与中心点 $\pm\varepsilon z_\pm$ 使 $T_+, T_-$ 两者价格均严格低于双连线价格，与求和界 (18.5) 矛盾，故该平面必为欧氏内积平面（范数刚性）。
3. *切锥与 $\mathrm{CAT}(0)$ 曲率*：对 $\widehat{X}$ 中三点 $x, y, z$ 与中点 $m$，将距离放大整数倍 $j\to\infty$ 取带基点 $m$ 的度量超极限，谱结构在超极限下保持。由测地距离凸性，三射线的两两距离比单调递增并在极限处呈线性。每对射线因而张成一个由范数刚性保证为欧氏的扇形，三个扇形不必共面。设 $A=d(x,m)=d(y,m)$、$B=d(z,m)$，排除平凡的 $AB=0$，并记 $z$ 射线与另外两条射线所夹角的余弦为 $u,v$。在两条反向射线上各取距离 $TA$ 的点，经第三条射线上距离 $B$ 的点用三角不等式及余弦定理，得 $2TA\le 2TA-B(u+v)+O(T^{-1})$，故 $u+v\le0$。由距离比单调性，原两距离的平方和至少为 $2(A^2+B^2)-2AB(u+v)$，即得 (18.6)，再对 $A, C$ 及其它两点 $B, D$ 应用 (18.6) 并消去中点项即得四点不等式 (18.7)。 $\blacksquare$

## 18.2 平均宽度定价与欧氏凸几何不等式

当谱空间包含欧氏平坦子空间 ${\mathbb{R}}^D$ 时，几何刚性进一步锁定了任意有限格点集共享标签的精确价格——它恰好是该点集凸包的归一化高斯平均宽度。

> [!NOTE] 定义 18.7（支撑函数、极体与高斯平均宽度）
> 设 $K \subset {\mathbb{R}}^d$ 为非空紧致凸集。
>
> 1. $K$ 的**支撑函数**（support function）定义为 $s_K(u) \coloneqq \sup_{x\in K}\langle u, x\rangle$（$u\in{\mathbb{R}}^d$）；若 $0\in\operatorname{int}(K)$，其**极体**（polar body）定义为 $K^\circ \coloneqq \{y\in{\mathbb{R}}^d : \langle x, y\rangle \le 1,\ \forall x\in K\}$。
> 2. 设 $g \sim \mathcal{N}(0, I_d)$ 为标准 $d$ 维高斯随机向量。$K$ 的**高斯平均宽度**（Gaussian mean width）与**线段归一化平均宽度**（normalized mean width）分别定义为
>
> $$
> w_G(K) \coloneqq \mathbb{E}_{g\sim\mathcal{N}(0,I_d)}\bigl[s_K(g)\bigr],
>       \qquad
>       W(K) \coloneqq \sqrt{2\pi}\,w_G(K). \tag{18.8}
> $$
>
>     对有限非空点集 $S \subset {\mathbb{R}}^d$，简记 $W(S) \coloneqq W(\operatorname{conv}(S))$。

由于平移 $K \mapsto K + v$ 仅给 $s_K(g)$ 增加零均值高斯项 $\langle g, v\rangle$，故 $w_G(K)$ 与 $W(K)$ 均在平移与正交等距嵌入 ${\mathbb{R}}^d \hookrightarrow {\mathbb{R}}^D$ 下不变。单点集的平均宽度为 $0$；对线段 $[a, b] \subset {\mathbb{R}}^d$，由正交不变性可设 $a=0$、$b = \|b-a\|e_1$，于是 $w_G([a,b]) = \|b-a\|\,\mathbb{E}[\max(g_1, 0)] = \|b-a\|/\sqrt{2\pi}$，从而 $W([a,b]) = \|b-a\|$ 恰好等于线段长度。

在推导共享标签的平均宽度定律之前，先建立复制共享标签的增量上界与次模性。

> [!IMPORTANT] 命题 18.8（共享标签的增量复制界与次模性）
> 设 $I$ 为谱空间中的非空有限格点集，张量 $T$ 在 $I$ 的每个格点上携带相同的 $q$ 值基标签（即标记指标不全相等时系数为零）。记 $T'$ 为在格点 $z \notin I$ 处追加该共享标签副本所得的张量，则
>
> $$
> H(T') \le H(T) + \bigl(\delta(I\cup\{z\}) - \delta(I)\bigr)\log_2 q. \tag{18.9}
> $$
>
>   特别地，集函数 $\delta$ 在相交有限集上满足次模不等式：若 $A\cap B \neq \emptyset$，则 $\delta(A\cup B) + \delta(A\cap B) \le \delta(A) + \delta(B)$。

**证明.** 若 $|I| = 1$，则 $\delta(I)=0$，直接用连线 $E_{I,z}(q)$ 即可得 $H(T')\le H(T) + d(I,z)\log_2 q$。下设 $I = \{1,\dots,r\}$（$r\ge 2$）；通过标量扩张（不改变谱点联合取值集合），不妨设基域 $k$ 代数闭。记 $h \in \{0,\dots,q-1\}$ 为 $T$ 在 $I$ 上的公共标签。我们将从 $T\otimes \Delta_{I\cup\{z\}}(L)$ 出发（其中 $L \coloneqq 2r(q-1)+1$），经局部限制与两次多项式退化得到 $T'\otimes\Delta_I(q)$。

  在每个格点 $j\in I$ 引入辅助标签 $v_j \in \{0,\dots,q-1\}$，在格点 $z$ 引入标签 $g\in\{0,\dots,q-1\}$。考虑整系数线性方程

$$
g = h + \sum_{j=2}^r v_j - (r-1)v_1.
$$

  在不定元 $t$ 中，给格点 $1$ 赋单项式 $t^{q-1-h+(r-1)v_1}$，给格点 $j$（$2\le j\le r$）赋 $t^{q-1-v_j}$，给格点 $z$ 赋 $t^g$，则乘积中 $t^{r(q-1)}$ 的系数恰好是上述方程的示性函数。由于乘积总次数至多为 $2r(q-1) = L - 1$，Lagrange 插值将该系数表为 $L$ 个公共求值点处的线性组合；利用 $\Delta_{I\cup\{z\}}(L)$ 的共享标签在各格点同步选择求值点，即可由限制构造出支集满足该方程的张量。

  接下来作两次退化：第一步，在上述支集上将 $(g-h)^2 = g^2 - 2hg + h^2$ 中的交叉项 $g$ 代入方程右边，由于每个格点 $j\in I$ 均握有 $h$ 的副本，$(g-h)^2 \ge 0$ 化为纯局部整权之和；给各基向量乘以非零参数 $\varepsilon$ 的对应局部权次幂并令 $\varepsilon \to 0$，由命题 18.5(4)（Zariski 闭性）即在保持价格上界下精确筛出 $g = h$，剩余约束为 $\sum_{j=2}^r v_j = (r-1)v_1$。第二步，在剩余支集上利用恒等式 $\sum_{j=2}^r v_j^2 - (r-1)v_1^2 = \sum_{j=2}^r (v_j - v_1)^2 \ge 0$ 再次作局部权退化，筛出 $v_1 = \cdots = v_r$（与 $h$ 独立），所得张量恰为 $T'\otimes\Delta_I(q)$。故

$$
H(T') + \delta(I)\log_2 q \le H(T) + \delta(I\cup\{z\})\log_2\bigl(2r(q-1)+1\bigr).
$$

  对 $T^{\otimes m}$（公共标签数 $q^m$）重复上述构造并除以 $m$，令 $m\to\infty$ 即得 (18.9)。对 $\Delta_A(2)$ 从 $I = A\cap B$ 出发逐点将 $B\setminus A$ 的元素并入 $I$ 与 $A$，望远镜求和即证 $\delta(A\cup B)+\delta(A\cap B)\le\delta(A)+\delta(B)$。 $\blacksquare$

为将三角形上的价格公式推广至一般多胞体，需要如下球面支撑函数逼近引理。

> [!IMPORTANT] 引理 18.9（三角形支撑函数的稠密性）
> ${\mathbb{R}}^D$ 中所有三角形（含退化三角形）的支撑函数张成连续函数空间 $C(S^{D-1})$ 中的一致稠密子空间。

**证明.** 由 Riesz 表示与 Hahn–Banach 定理，只需证明若 $S^{D-1}$ 上有限带号测度 $\eta$ 零化一切三角形支撑函数，则 $\eta = 0$。对任意 $v, w \in {\mathbb{R}}^D$ 与 $h > 0$，$\eta$ 零化差商

$$
\frac{\max(0, \langle v, u\rangle, h\langle w, u\rangle) - \max(0, \langle v, u\rangle)}{h},
$$

  令 $h\downarrow 0$ 由控制收敛定理得 $\eta$ 零化 $\mathbf{1}_{\{\langle v, u\rangle \le 0\}}\max(\langle w, u\rangle, 0)$。同时取 $w$ 与 $-w$ 相加，可见 $\eta$ 在任意闭半球 $H_v \coloneqq \{u\in S^{D-1} : \langle v, u\rangle \le 0\}$ 上的限制 $\nu \coloneqq \eta|_{H_v}$ 对一切 $w\in{\mathbb{R}}^D$ 均满足 $\int |\langle w, u\rangle|\,\mathrm{d}\nu(u) = 0$。置 $w = g + t z$（$g\sim\mathcal{N}(0, I_D)$，固定 $z\in{\mathbb{R}}^D$）并取期望，记 $b(a) \coloneqq \mathbb{E}|g_1 + a|$，则 $\int b(t\langle z, u\rangle)\,\mathrm{d}\nu(u) = 0$ 对一切 $t\in{\mathbb{R}}$ 成立。注意到 $b(0) = \sqrt{2/\pi} > 0$ 且 $b''(a) = \sqrt{2/\pi}\,e^{-a^2/2}$ 在 $a=0$ 处的一切偶数阶导数均非零，对 $t$ 反复求导并在 $t=0$ 处取值推出 $\int \langle z, u\rangle^{2j}\,\mathrm{d}\nu(u) = 0$（$\forall j\ge 0$）。经极化与多项式逼近知 $\nu$ 零化一切连续偶函数，故 $\nu$ 关于对径映射 $u\mapsto -u$ 为奇测度；但 $\nu$ 支集含于闭半球 $H_v$，因此 $\nu$ 在开半球内部恒为零。由开半球覆盖 $S^{D-1}$ 即得 $\eta = 0$。 $\blacksquare$

> [!IMPORTANT] 定理 18.10（谱平坦空间上的平均宽度定价律与等距不变价格存在性）
> 1. **（平均宽度定价律）** 设 ${\mathbb{R}}^D$ 等距嵌入任意谱空间中。则对每个非空有限点集 $S \subset {\mathbb{R}}^D$ 及整数 $q \ge 1$，共享标签对角张量的价格被其凸包平均宽度刚性决定：
>
> $$
> H(\Delta_S(q)) = W(\operatorname{conv}(S))\log_2 q
>       = \sqrt{2\pi}\,w_G(\operatorname{conv}(S))\log_2 q. \tag{18.10}
> $$
>
>     特别地，向凸包 $\operatorname{conv}(S)$ 内部任意点复制已有共享标签不增加任何价格。
> 2. **（实 Hilbert 空间上的等距不变欧氏谱价格）** 设 $k$ 为任意域，$K$ 为任意实 Hilbert 空间。则存在 $K$ 上关于 $k$ 的相容谱价格系统 $H(T; x)$，使二进制连线价格为 $\|u - v\|$、共享标签满足 (18.10)，且对每个非零张量 $T$，$H(T; x)$ 关于放置 $x = (x_1,\dots,x_r)$ 联合凸、正齐次（$H(T; tx) = t H(T; x)$，$t\ge 0$）、仅依赖于成对距离 $\|x_i - x_j\|$（等距不变），并对任意有界线性算子 $L : K \to K$ 满足算子范数收缩界
>
> $$
> H(T; Lx) \le \|L\|\,H(T; x). \tag{18.11}
> $$

**证明.** (1) 先证 $\delta(S)$ 仅依赖于凸包 $K \coloneqq \operatorname{conv}(S)$：将 $\Delta_S(2)$ 追加一个位于 $z$ 处的标签副本，其价格是 $z$ 的凸函数（定理 18.6(1)），在 $S$ 的每个顶点处可在局部免费复制，故取值皆等于 $\delta(S)$；由凸性知在 $\operatorname{conv}(S)$ 内处处 $\le \delta(S)$，而抛弃 $z$ 给出反向不等式，于是 $\delta(S)$ 仅由 $K$ 决定，记作 $\delta(K)$。

  沿同一方向平移全部顶点，价格关于平移量是凸函数，且由生成树界在整条直线上有界，故具有平移不变性。先假定 $\delta$ 满足正齐次性 $\delta(tK) = t\delta(K)$（$t>0$）。对多胞体 $K, L$（顶点为 $x_i, y_j$），考虑带 $(i,j)$ 标记指标的对角张量，将其分别置于 $x_i$ 与 $y_j$ 并取中点放置 $\frac{1}{2}(x_i+y_j)$，其凸包为 $\frac{1}{2}(K+L)$；联合凸性与齐次性立得 Minkowski 次可加性 $\delta(K+L) \le \delta(K)+\delta(L)$，进而 $\delta$ 关于 Hausdorff 距离 Lipschitz 连续。

  *线段可加性*：对任意向量 $v\in{\mathbb{R}}^D$ 与整数 $m\ge 1$，逐次将 $(S+(j-1)v)\cup(S+jv)$ 并入 $\bigcup_{l=0}^{j-1}(S+lv)$，相邻并集的交至少含 $S+(j-1)v$。由命题 18.8 的次模性与平移不变性得

$$
m\|v\| \le \delta\bigl(K + [0, mv]\bigr)
    \le \delta(K) + m\bigl(\delta(K + [0, v]) - \delta(K)\bigr).
$$

  除以 $m$ 并令 $m\to\infty$，结合次可加性 $\delta(K+[0,v]) \le \delta(K)+\|v\|$ 得 $\delta(K+[0,v]) = \delta(K) + \|v\|$。

  *三角形可加性*：对非退化三角形 $\triangle$（三有向边向量 $e_1,e_2,e_3$，周长 $P = \sum \|e_i\|$），在三个顶点用 $n$ 维边连线按无三项等差数列子集 $B \subseteq [\lfloor n/3\rfloor]$（Behrend 构造给出 $|B| = n^{1-o(1)}$）筛选差值 $j-i\in B$、$k-j\in B$、$k-i\in 2B$，限制出规模 $\lfloor n/3\rfloor |B| = n^{2-o(1)}$ 的三方对角张量，取对数除以 $\log_2 n$ 得上界 $2\delta(\triangle) \le P$。另一方面，$\triangle$ 在方向 $u$ 上的投影长度等于 $\frac{1}{2}\sum_{i=1}^3 |\langle u, e_i\rangle|$，对标准高斯 $g$ 取期望给出 $W(\triangle) = \frac{\sqrt{2\pi}}{4}\sum_{i=1}^3\mathbb{E}|\langle g,e_i\rangle| = \frac{1}{2}P$，故 $\delta(\triangle) \le W(\triangle)$。再注意到 Minkowski 和 $\triangle + (-\triangle)$ 恰好等于三条边线段 $[0, e_1]+[0,e_2]+[0,e_3]$ 之和，由线段可加性与次可加性得

$$
\delta(K) + 2W(\triangle)
    = \delta\bigl(K + \triangle + (-\triangle)\bigr)
    \le \delta(K + \triangle) + W(\triangle)
    \le \delta(K) + 2W(\triangle),
$$

  夹逼得 $\delta(K+\triangle) = \delta(K) + W(\triangle)$（退化三角形由线段可加性直接成立）。

  *一般多胞体与去齐次化*：对任意多胞体 $K$ 与 $\varepsilon > 0$，由引理 18.9 用三角形支撑函数的线性组合以一致误差 $\varepsilon$ 逼近 $s_K$，按正负系数分组写为 $s_{P_+} - s_{P_-}$（$P_\pm$ 为缩放三角形的 Minkowski 和），则 $K + P_-$ 与 $P_+$ 的 Hausdorff 距离 $\le \varepsilon$。利用 $\delta$ 与 $W$ 的三角形可加性及 Hausdorff 连续性，令 $\varepsilon\to 0$ 即得 $\delta(K) = W(K)$。对于未假定齐次性的原始价格，由于任一非零张量放置的价格 $H(T;tx)$ 关于 $t$ 凸且在原点为零，$H(T;tx)/t$ 在 $t>0$ 上单调非减，又由搬运界有界。对角张量的相应比值还以原放置的直径为下界，故正直径时归一化后的极限仍为谱点，两端极限 $t\downarrow 0$ 与 $t\to\infty$ 均定义正齐次谱平坦价格系统，从而两端值皆等于 $W(K)$，迫使 $t=1$ 处亦满足 $\delta(K) = W(K)$。

  (2) *（证明要点）* 核心由两层构成：首先，在任意域 $k$ 上存在任意有限维数 $N$ 的谱平坦空间 ${\mathbb{R}}^N$。其证明采用反证法：先经素域特征转移引理将反例归约至存在最大谱平坦维数 $k_{\max}\ge 1$ 的有限素域 ${\mathbb{F}}_p$，从而 $(k_{\max}+1)$ 维单位立方体的距离矩阵在所有 $\mathrm{CAT}(0)$ 谱空间中被一致排除；利用该立方体排除性同时构造非线性谱图（端口图）与局部探测路由协议，经借用催化剂连线近似标签置换门并将任意有界度张量网络压缩至均摊规模 $V/(\log V)^A$，最后在通用网格计算上执行对角化自指论证导出严格价格矛盾。其次，在已有任意维数齐次谱平坦空间 $({\mathbb{R}}^N, H_N)$ 的前提下，对有限维子空间 $E\subset K$（$\dim E = m$）取标准高斯随机矩阵 $G\in{\mathbb{R}}^{N\times m}$ 与 $A \coloneqq G/\sqrt{N}$。由搬运界 (18.4)，函数 $f_x(G) \coloneqq H_N(T; Ax)$ 关于 Frobenius 范数具 Lipschitz 常数 $L \le N^{-1/2}\sum_i (\log_2 q_i)\|x_i\|$。引入独立副本 $G'$ 与插值 $Z_s \coloneqq G\cos s + G'\sin s$，由高斯 Poincaré 方差估计（呼应卷七第 4 章）得

$$
2\operatorname{Var} f_x(G)
    = \mathbb{E}\bigl[(f_x(G') - f_x(G))^2\bigr]
    \le \frac{\pi}{2}\int_0^{\pi/2}\mathbb{E}\langle\nabla f_x(Z_s), \dot{Z}_s\rangle^2\,\mathrm{d} s
    \le \frac{\pi^2}{4}L^2,
$$

  即 $\operatorname{Var} f_x(G) = O(N^{-1})$。全等放置 $x, y$ 具相同期望且$A^*A$ 依概率收敛到 $I_m$，故极因子 $J=A(A^*A)^{-1/2}$ 几乎必然为等距嵌入且 $\|J-A\|\to0$ 依概率成立，故对任意有限全等比较族均可找到单次等距映射使其差小于 $\varepsilon$；沿有向族取紧致子网极限即得整个 Hilbert 空间 $K$ 上的等距不变相容价格系统。最后，任一收缩算子（$\|L\|\le 1$）在有限维子空间上经奇异值分解可表为正交算子的凸组合，由等距不变性与联合凸性立即导出 (18.11)。 $\blacksquare$

#### 例 18.11（平面三角形张量对比与典型凸体平均宽度）


1. **三角形上的共享比特 vs 矩阵乘法**：将三个格点置于周长为 $P$ 的平面三角形顶点上。由定理 18.10(1)，共享单比特对角张量 $\Delta_{\{1,2,3\}}(2)$ 的精确价格为 $W(\triangle) = P/2$；而三条边各携独立二进制连线的张量积——即 $2\times 2$ 矩阵乘法张量 $\langle 2,2,2\rangle = E_{12}(2)\otimes E_{23}(2)\otimes E_{31}(2)$——其精确价格为三边长之和 $P$，恰为共享比特的两倍。更一般地，任意平面凸多边形 $K$ 均满足 $W(K) = \frac{1}{2}\operatorname{per}(K)$。
2. **欧氏球、$\ell_1$ 球与立方体**：对单位欧氏球 $B_2^d$，直接以极坐标积分得

$$
w_G(B_2^d) = \mathbb{E}\|g\|_2 = \sqrt{2}\,\frac{\Gamma\bigl(\frac{d+1}{2}\bigr)}{\Gamma\bigl(\frac{d}{2}\bigr)}
      = \sqrt{d} - \frac{1}{4\sqrt{d}} + O(d^{-3/2});
$$

    对 $\ell_1$ 球 $B_1^d$ 及其极体立方体 $B_\infty^d = [-1,1]^d$，有 $w_G(B_1^d) = \mathbb{E}\|g\|_\infty = \sqrt{2\ln d}\,(1+o(1))$ 与 $w_G(B_\infty^d) = \mathbb{E}\|g\|_1 = d\sqrt{2/\pi}$（归一化宽度 $W(B_\infty^d) = 2d$）。
3. **三量子比特 $W$ 态矩多面体**：例 18.3 中的 $\Delta(W) \subset {\mathbb{R}}^3$ 是棱长 $a = 1/\sqrt{2}$ 的正四面体，其 6 条棱的外二面角均为 $\alpha = \arccos(-1/3)$。由三维多胞体棱长–外二面角公式 $W(P) = \frac{1}{2\pi}\sum_e \ell(e)\alpha(e)$ 得精确值 $W(\Delta(W)) = \frac{3\arccos(-1/3)}{\sqrt{2}\,\pi} \approx 1.29013$ 与 $w_G(\Delta(W)) \approx 0.51469$。

将平均宽度定价与经典欧氏凸几何的体积、极体及泛函对偶不等式贯通起来，便能将张量的谱价格、边缘多面体体积与量子容量纳入同一套极值不等式网络。

> [!IMPORTANT] 定理 18.12（欧氏张量几何中的宽度–体积–对偶不等式簇）
> 设 $K, K_1, \dots, K_d \subset {\mathbb{R}}^d$ 为紧致凸体，记 $V(K_1,\dots,K_d)$ 为 Minkowski 混合体积。
>
> 1. **（Alexandrov–Fenchel 不等式）** 混合体积满足对数凹型二次不等式
>
> $$
> V(K_1, K_2, K_3, \dots, K_d)^2
>       \ge V(K_1, K_1, K_3, \dots, K_d)\,V(K_2, K_2, K_3, \dots, K_d).
> $$
> 2. **（Urysohn 宽度–体积不等式）** $K$ 的体积被其高斯平均宽度控制：
>
> $$
> \left(\frac{\operatorname{Vol}_d(K)}{\operatorname{Vol}_d(B_2^d)}\right)^{1/d}
>       \le \frac{w_G(K)}{w_G(B_2^d)}
>       = \frac{W(K)}{W(B_2^d)}. \tag{18.12}
> $$
> 3. **（Blaschke–Santaló 不等式与极体宽度对偶）** 若 $K$ 关于原点中心对称（或将 Santaló 点移至原点），则体积乘积与高斯平均宽度乘积构成如下双向夹逼：
>
> $$
> \left(\frac{\operatorname{Vol}_d(K)\operatorname{Vol}_d(K^\circ)}{\operatorname{Vol}_d(B_2^d)^2}\right)^{1/d}
>       \le 1
>       \le \frac{w_G(K)\,w_G(K^\circ)}{w_G(B_2^d)^2}. \tag{18.13}
> $$
> 4. **（Brascamp–Lieb 泛函–熵对偶与张量容量）** 设 $B_j : {\mathbb{R}}^n \to {\mathbb{R}}^{n_j}$ 为满线性映射，$c_j > 0$（$1\le j\le m$）满足 $\sum_{j=1}^m c_j n_j = n$。最佳常数 $\operatorname{BL}(\mathbf{B}, \mathbf{c})$ 定义为使 $\int_{{\mathbb{R}}^n}\prod_{j=1}^m f_j(B_j x)^{c_j}\,\mathrm{d} x \le C\prod_{j=1}^m \|f_j\|_{L^1}^{c_j}$ 对一切非负可积 $f_j$ 成立的最小 $C$。则 $\operatorname{BL}(\mathbf{B}, \mathbf{c}) < \infty$ 当且仅当对一切子空间 $V\le{\mathbb{R}}^n$ 有 $\dim V \le \sum_j c_j\dim(B_j V)$；最优常数由中心高斯函数族上的上确界决定，且等于如下广义 Kempf–Ness 容量的倒数开方：
>
> $$
> \operatorname{BL}(\mathbf{B}, \mathbf{c})^{-2}
>       = \inf_{A_j \succ 0} \frac{\det\bigl(\sum_{j=1}^m c_j B_j^\top A_j B_j\bigr)}{\prod_{j=1}^m (\det A_j)^{c_j}}. \tag{18.14}
> $$
>
>     等价地，该不等式对偶于微分熵次可加性 $h(X) \le \sum_{j=1}^m c_j h(B_j X) + \ln\operatorname{BL}(\mathbf{B},\mathbf{c})$（详见习题 18.5）。

**证明.** (1) 为凸几何经典定理（可通过严格光滑支撑函数的椭圆型特征值扰动归纳导出）。由 (1) 立即推出 (2)：记第 $j$ 混合体积 $W_j(K) \coloneqq V(\underbrace{K,\dots,K}_{d-j}, \underbrace{B_2^d,\dots,B_2^d}_j)$，则 $W_0(K) = \operatorname{Vol}_d(K)$、$W_d(K) = \operatorname{Vol}_d(B_2^d)$，且平均宽度满足 $W_{d-1}(K)/\operatorname{Vol}_d(B_2^d) = w_G(K)/w_G(B_2^d)$。由 (1) 知数列 $j \mapsto W_j(K)$ 对数凹，即 $W_j(K)^2 \ge W_{j-1}(K)W_{j+1}(K)$，从而比值 $W_{j-1}(K)/W_j(K)$ 单调非减，推出

$$
\frac{W_0(K)}{W_d(K)}
    = \prod_{j=1}^d \frac{W_{j-1}(K)}{W_j(K)}
    \le \left(\frac{W_{d-1}(K)}{W_d(K)}\right)^d
    = \left(\frac{w_G(K)}{w_G(B_2^d)}\right)^d,
$$

  开 $d$ 次方即证 Urysohn 不等式 (18.12)。

  (3) 左侧为经典 Blaschke–Santaló 不等式（经 Steiner 对称化归约至椭球）。右侧极体宽度下界甚至无需中心对称性，只需 $0\in\operatorname{int}(K)$：对任意 $g\neq 0$，令 $a \coloneqq s_{K^\circ}(g) > 0$，则 $\langle g/a, y\rangle \le 1$ 对一切 $y\in K^\circ$ 成立，由双极定理 $(K^\circ)^\circ = K$ 得 $g/a \in K$，从而 $s_K(g) \ge \langle g, g/a\rangle = \|g\|_2^2 / s_{K^\circ}(g)$。于是逐点有 $\|g\|_2 \le \sqrt{s_K(g)s_{K^\circ}(g)}$；取期望并应用 Cauchy–Schwarz 不等式立得

$$
w_G(B_2^d) = \mathbb{E}\|g\|_2
    \le \mathbb{E}\bigl[\sqrt{s_K(g)\,s_{K^\circ}(g)}\bigr]
    \le \sqrt{w_G(K)\,w_G(K^\circ)}.
$$

  (4) 将中心高斯密度 $f_j(y) = (\det A_j)^{1/2} e^{-\pi\langle A_j y, y\rangle}$ 代入 Brascamp–Lieb 积分直接算得 (18.14) 的右侧，而 Lieb 高斯极值定理确保最优常数必由高斯族逼近；其与微分熵次可加性的完全等价证明见习题 18.5。 $\blacksquare$

> [!IMPORTANT] 推论 18.13（极体宽度的 John 椭球定位）
> 对任意中心对称凸体 $K \subset {\mathbb{R}}^d$，其极大内接椭球（John 椭球）$E \subseteq K \subseteq \sqrt{d}\,E$ 在经线性白化化为 $B_2^d \subseteq TK \subseteq \sqrt{d}\,B_2^d$ 后，立刻给出白化平均宽度夹逼 $w_G(B_2^d) \le w_G(TK) \le \sqrt{d}\,w_G(B_2^d)$；而结合 Urysohn 不等式 (18.12)，任何边缘多面体 $\Delta(T)$ 的体积上界皆可由其支撑函数的单一高斯期望直接封顶。

以下示意图列出本章的两种几何构造：

![矢量示意图](./figures/tikz-d42132d5ef.svg)

## 18.3 复杂度接口、张量界估计与非阿基米德推广动机

### 18.3.1 渐近秩、矩阵乘法指数 $\omega$ 与精确交叉指数

欧氏谱价格将抽象的张量渐近比较直接转译为几何放置极值问题。

> [!IMPORTANT] 命题 18.14（欧氏价格对渐近秩、矩阵乘法与交叉分解的定量界）
> 设 $H(T; x)$ 为域 $k$ 上实 Hilbert 空间 $K$ 中的等距不变欧氏谱价格系统（定理 18.10(2)）。
>
> 1. **（渐近秩与次秩的几何夹逼）** 对任意非零 $r$ 阶张量 $T$ 及其在 $K$ 中正直径放置 $x = (x_1,\dots,x_r)$，渐近次秩与渐近秩满足
>
> $$
> \log_2 \underset{\sim}{\mathrm{Q}}(T)
>       \;\le\; \frac{H(T; x)}{W(\operatorname{conv}(x))}
>       \;\le\; \log_2 \underset{\sim}{\mathrm{R}}(T). \tag{18.15}
> $$
>
>     特别地，将矩阵乘法张量 $\langle n, m, p\rangle$ 置于边长为 $a=d_{31}, b=d_{12}, c=d_{23}$ 的三角形顶点上，得精确价格 $H(\langle n,m,p\rangle) = a\log_2 n + b\log_2 m + c\log_2 p$，从而 $\log_2 \underset{\sim}{\mathrm{R}}(\langle n,m,p\rangle) \ge \frac{2(a\log_2 n + b\log_2 m + c\log_2 p)}{a+b+c}$；取 $n=m=p$ 立即给出矩阵乘法指数下界 $\omega \ge 2$。
> 2. **（精确交叉分解指数）** 固定 $t, u > 0$ 及定理 18.6(2) 中的连线维数 $d_X, d_Y$（$\delta = 0$）。记 $R_n$ 为将双连线张量 $E_{X_+X_-}(d_X)\otimes E_{Y_+Y_-}(d_Y)$ 表为两项之和 $T_+ + T_-$ 且两项沿交叉割 $X_+Y_+\mid X_-Y_-$ 与 $X_+Y_-\mid X_-Y_+$ 的展开秩皆 $\le R$ 所需的最小 $R$。则在任意域 $k$ 上（乃至代数闭包的 Zariski 闭包下），精确极限为
>
> $$
> \lim_{n\to\infty} \frac{\log_2 R_n}{n} = \sqrt{t^2 + u^2}. \tag{18.16}
> $$

**证明.** (1) 若 $\Delta_S(q) \le T^{\otimes n} \le \Delta_S(r)$，对放置 $x$（支集 $S$）取谱价格并应用定理 18.10(1) 得 $W(S)\log_2 q \le n H(T; x) \le W(S)\log_2 r$，除以 $n W(S)$ 并取渐近极限即得 (18.15)。矩阵乘法张量 $\langle n,m,p\rangle$ 恰为三条独立连线 $E_{31}(n)\otimes E_{12}(m)\otimes E_{23}(p)$ 之积，其价格相加得 $a\log_2 n+b\log_2 m+c\log_2 p$，而三角形平均宽度为 $(a+b+c)/2$，代入 (18.15) 即得所述下界。

  (2) 记 $a \coloneqq \sqrt{t^2+u^2}$。上界直接来自定理 18.6(2)（取 $\delta=0$）。为证下界，在二维谱欧氏平面 ${\mathbb{R}}^2$ 中取标准正交基 $e_1, e_2$，将四端点置于 $X_\pm = \pm e_1$、$Y_\pm = \pm e_2$，则目标双连线的价格为 $2n(t+u) + o(n)$。任取 $\rho < a$，反设两交叉割展开秩均 $\le 2^{n\rho}$。在两个割上分别引入辅助中心 $\pm\varepsilon z_+$ 与 $\pm\varepsilon z_-$，其中单位向量 $z_\pm \coloneqq (t e_1 \pm u e_2)/a$。每个展开秩 $\le 2^{n\rho}$ 的项均可经由同侧端点连至对应中心、两中心间以 $2^{n\rho}$ 维连线相接而局部限制得到，其价格除以 $2n$ 至多为

$$
t\|e_1 - \varepsilon z_\pm\| + u\|\pm e_2 - \varepsilon z_\pm\| + \varepsilon\rho + o(1)
    = t + u - \varepsilon(a - \rho) + O(\varepsilon^2) + o(1).
$$

  固定足够小的 $\varepsilon > 0$ 使两项均有严格正的节省量。由普通求和界 (18.5)（仅附加与 $n$ 无关的四点对角宽度常数）及 Zariski 闭性（命题 18.5(4)），当 $n$ 充分大时 $T_+ + T_-$ 的价格严格低于 $2n(t+u)+o(n)$，矛盾。令 $\rho \uparrow a$ 即证 (18.16)。 $\blacksquare$

#### 例 18.15（单割平均为何无法构成欧氏谱点）

  沿固定二分割将张量展平为矩阵，其矩阵秩 $R_{\mathrm{cut}}$ 是一个合法谱点，但对数矩阵秩的简单平均通常*不是*谱点。考察正方形四个顶点，沿竖直与水平中线作两个二分割。记水平连线为 $U$、竖直连线为 $V$，则两割上的矩阵秩分别为 $(2, 1)$ 与 $(1, 2)$，几何平均皆为 $\sqrt{2}$。然而在直和 $U\oplus V$ 上，两割矩阵秩变为 $(3, 3)$，几何平均为 $\sqrt{3\cdot 3} = 3 \neq 2\sqrt{2}$，违背谱点可加性；同时，这两个割诱导出正方形上的 $\ell_1$ 汉明距离（边长 $1$、对角线 $2$），代入四点不等式 (18.7) 左端为 $2^2+2^2=8$ 而右端为 $1+1+1+1=4$，公然违背 $\mathrm{CAT}(0)$ 曲率条件。这说明必须通过真正的谱点与高维平坦存在性定理（定理 18.10）才能在全体张量上同时实现欧氏连线距离。

### 18.3.2 组合极值、电路复杂度接口与非阿基米德推广动机

欧氏平均宽度定价为组合极值与代数计算复杂度提供了统一的几何下界框架（衔接卷九第 5 章与卷九第 20 章）：

- **Cap Set、三元无角集与向日葵族**：若一个组合构型的无解集给出张量的对角限制，就可以用 (18.15) 控制其大小。例如第 17 章的 Cap Set 有 $|A|\le 2^{nH(T_{\mathrm{cap}};x)/W(x)}$。要得到严格的指数改进，还须找到使这一比值低于平凡界的放置。无角集或向日葵问题也须分别验证对应限制和价格估计。
- **算术电路与张量网络下界**：若张量由放置于欧氏谱平坦空间中的局部张量沿边缩并得到，且输出指标留在各自节点，则输出价格至多为 $\sum_e \ell(e)\log_2 q_e$，其中 $\ell(e)$ 与 $q_e$ 分别为边长和连线维数。这直接给出网络连线代价的下界；要推广到算术电路，还需证明从相应电路模型到网络的模拟及其代价界。

**从阿基米德位到非阿基米德位：通往算术张量几何。** 当张量 $T$ 定义在数域 $K$ 上而非单一实/复域上时，仅依赖无穷位（阿基米德）欧氏范数会遗漏关键算术信息。例如对素数 $p$，对角矩阵 $\operatorname{diag}(1, p^m)$ 在 ${\mathbb{Q}}$ 上秩为 $2$、模 $p$ 约化后秩骤降为 $1$，纯代数秩虽能察觉素数 $p$ 却完全无法分辨幂次 $m$；唯有引入乘积公式 $\sum_v \ln|\det|_v = 0$，才能使有限位上的 $-m\ln p$ 与无穷位上的 $+m\ln p$ 精确平衡。对高阶张量与非方阵，表 18.1 对照了阿基米德与非阿基米德两类局部结构。




**表 18.1：阿基米德与非阿基米德张量局部几何结构对照**


| 结构要素 | 阿基米德位（本章） | 非阿基米德位 $v\mid p$（第 19 章） |
| --- | --- | --- |
| 系数范数 $F_v(T)$ | Hilbert–Schmidt 范数 $\\|T\\|_F$ | 超度量极大范数 $\max_I \|T_I\|_v$ |
| 对称空间 | 黎曼对称空间 $\mathrm{GL}_d({\mathbb{C}})/\mathrm{U}(d)$ | Bruhat–Tits 建筑（顶点为格的位似类） |
| 曲率性质 | $\mathrm{CAT}(0)$ 非正曲率 | $\mathrm{CAT}(0)$ 局部有限单纯建筑 |
| 局部测度对象 | 欧氏价格 $H(T;x)$ 与平均宽度 $W$ | 模 $p^m$ 格滤过与 $p$-进局部泛函 $P_v$ |

要在数域 $K$ 上将高阶张量的局部价格拼合为全局算术高度不变量，必须在全部位 $v\in M_K$（权重 $n_v \coloneqq [K_v:{\mathbb{Q}}_v]/[K:{\mathbb{Q}}]$）配齐分布化的局部泛函 $P_v$，使对给定参数 $\lambda > 0$ 满足逐位上界 $P_v(T) \le H(T) + \lambda\ln F_v(T)$ 及全局平衡下界 $\sum_v n_v\bigl(\mathbb{E} P_v(T) - H(T)\bigr) \ge 0$。于是各位期望亏缺的加权和受张量对数高度 $\lambda\sum_v n_v\ln F_v(T)$ 控制——这正是第 19 章算术张量几何与 Adèle 比较定理的出发点。

> [!WARNING] 欧氏张量几何中的三类易混误区
> 1. **误将割展平对数秩的平均当作合法谱价格**：如例 18.15 所示，对多割矩阵秩取几何平均虽能在线性连线上拼出距离，却在直和上破坏谱点可加性，且常诱导违反 $\mathrm{CAT}(0)$ 四点不等式 (18.7) 的非欧氏度规。
> 2. **混淆 $W$ 态的无偏移不稳定与偏移半稳定**：三量子比特 $W$ 态的边缘态为 $\operatorname{diag}(2/3, 1/3)$，在无偏移 $\mathrm{SL}_2^{\times 3}$ 作用下 $0 \in \overline{\mathrm{SL}_2^{\times 3}\cdot W}$，因此其无偏移容量 $\operatorname{cap}(W) = 0$（落入零锥）；它在偏移目标谱 $(2/3, 1/3)$ 下半稳定，切勿将其与 ${\mathbb{C}}^3\otimes{\mathbb{C}}^3\otimes{\mathbb{C}}^3$ 中 $T_{\mathrm{ss}} = \Delta_3 + |012\rangle$ 这类无偏移严格半稳定态混为一谈。
> 3. **混淆两种平均宽度归一化与对数底**：高斯平均宽度 $w_G(K) = \mathbb{E} s_K(g)$ 与线段归一化平均宽度 $W(K) = \sqrt{2\pi}\,w_G(K)$ 相差因子 $\sqrt{2\pi}$；同时谱价格 $H(T) = \log_2 F(T)$ 以 $2$ 为底对应比特代价，而 Kempf–Ness 函数与微分熵通常以自然对数 $\ln$ 计，跨公式联立时须显式换底。

## 18.4 算法实现与多维视角贯通

以下自包含 Python 脚本从两个互补维度数值验证本章核心理论：(1) 在三阶复张量上实现量子 Sinkhorn 交替算子缩放（Kempf–Ness 极小范数流），监控各边缘密度矩阵收敛至 $I_2/2$ 并核验容量精确公式 (18.2)；(2) 蒙特卡洛估算典型张量凸包（三角形、$\Delta(W)$、$\Delta(\mathrm{GHZ})$ 以及 $B_2^d, B_1^d, B_\infty^d$）的高斯平均宽度 $w_G(K)$ 与极体宽度对偶不等式 (18.13)。

### Python (`numpy`)：量子 Sinkhorn 极小范数流与凸包平均宽度估计

```python
import math
import numpy as np

# (1) 3-order tensor Quantum Sinkhorn (Kempf-Ness minimal norm flow)
def marginals(T):
    n2 = float(np.sum(np.abs(T) ** 2))
    r0 = np.einsum("ijk,ljk->il", T, T.conj()) / n2
    r1 = np.einsum("ijk,ilk->jl", T, T.conj()) / n2
    r2 = np.einsum("ijk,ijl->kl", T, T.conj()) / n2
    return [r0, r1, r2]

def cayley_hyperdet(T):
    a, b, c, d = T[0, 0, 0], T[0, 0, 1], T[0, 1, 0], T[0, 1, 1]
    e, f, g, h = T[1, 0, 0], T[1, 0, 1], T[1, 1, 0], T[1, 1, 1]
    return (
        a * a * h * h + b * b * g * g + c * c * f * f + d * d * e * e
        - 2 * (a * b * g * h + a * c * f * h + a * d * e * h
               + b * c * f * g + b * d * e * g + c * d * e * f)
        + 4 * (a * d * f * g + b * c * e * h)
    )

def quantum_sinkhorn(T, steps=120):
    X = T.astype(np.complex128).copy()
    for _ in range(steps):
        for axis in range(3):
            n2 = float(np.sum(np.abs(X) ** 2))
            if n2 < 1e-28:
                return 0.0, X, marginals(T)
            rho = marginals(X)[axis]
            vals, vecs = np.linalg.eigh(rho)
            vals = np.maximum(vals, 1e-14)
            inv_s = vecs @ np.diag(vals ** (-0.5)) @ vecs.conj().T
            det_s = abs(np.linalg.det(inv_s))
            g = inv_s / (det_s ** (1.0 / X.shape[axis]))
            X = np.moveaxis(np.tensordot(g, X, axes=([1], [axis])), 0, axis)
    return float(np.linalg.norm(X)), X, marginals(X)

# Perturbed GHZ tensor via non-unitary SL2 action (polystable orbit)
GHZ = np.zeros((2, 2, 2), dtype=np.complex128)
GHZ[0, 0, 0] = GHZ[1, 1, 1] = 1.0
A1 = np.array([[1.5, 0.8], [0.0, 1.0 / 1.5]])
A2 = np.array([[1.0, 0.5j], [0.4, 1.0 + 0.2j]])
A2 = A2 / (np.linalg.det(A2) ** 0.5)
T_ghz = np.einsum("ia,jb,abc->ijc", A1, A2, GHZ)
cap_ghz, _, m_ghz = quantum_sinkhorn(T_ghz, steps=150)
err_ghz = max(np.linalg.norm(m - 0.5 * np.eye(2)) for m in m_ghz)
hdet_ghz = cayley_hyperdet(T_ghz)
assert abs(cap_ghz - math.sqrt(2.0) * (abs(hdet_ghz) ** 0.25)) < 1e-10
assert err_ghz < 1e-10
print(f"GHZ orbit: ||T||={np.linalg.norm(T_ghz):.4f} -> cap={cap_ghz:.6f}, marg_err={err_ghz:.2e}")

# W-state (in SL2xSL2xSL2 null cone: capacity collapses to 0)
W = np.zeros((2, 2, 2), dtype=np.complex128)
W[1, 0, 0] = W[0, 1, 0] = W[0, 0, 1] = 1.0
cap_w, _, _ = quantum_sinkhorn(W, steps=80)
assert cap_w < 1e-10 and abs(cayley_hyperdet(W)) < 1e-12
d_w = np.real(np.diag(marginals(W)[0])).round(4)
print(f"W state: ||W||={np.linalg.norm(W):.4f} -> cap={cap_w:.2e}, diag={d_w}")

# (2) Monte Carlo Gaussian mean width W(K) and polar duality check
rng = np.random.default_rng(2026)
N_mc = 120000

# (2a) 3-4-5 right triangle (perimeter 12 -> W = 6, <2,2,2> wire cost = 12)
tri = np.array([[0.0, 0.0], [3.0, 0.0], [0.0, 4.0]])
G2 = rng.normal(size=(N_mc, 2))
W_tri = math.sqrt(2.0 * math.pi) * float(np.mean(np.max(G2 @ tri.T, axis=1)))
assert abs(W_tri - 6.0) < 0.05
print(f"Triangle (3,4,5): W={W_tri:.4f} (exact P/2=6.0, <2,2,2>=12.0)")

# (2b) 3-qubit moment polytopes Delta(W) vs Delta(GHZ)
V_w = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
V_ghz = np.vstack([V_w, [0.5, 0.5, 0.5]])
G3 = rng.normal(size=(N_mc, 3))
wG_w = float(np.mean(np.max(G3 @ V_w.T, axis=1)))
wG_ghz = float(np.mean(np.max(G3 @ V_ghz.T, axis=1)))
W_w_exact = 3.0 * math.acos(-1.0 / 3.0) / (math.sqrt(2.0) * math.pi)
wG_w_exact = W_w_exact / math.sqrt(2.0 * math.pi)
assert abs(wG_w - wG_w_exact) < 0.01
assert wG_ghz > wG_w
print(f"Polytopes: wG(W)={wG_w:.4f} (exact {wG_w_exact:.4f}), wG(GHZ)={wG_ghz:.4f}")

# (2c) Polar width inequality wG(B1)*wG(Binf) >= wG(B2) squared in d=8
d = 8
Gd = rng.normal(size=(N_mc, d))
wG_b2 = float(np.mean(np.linalg.norm(Gd, axis=1)))
wG_b1 = float(np.mean(np.max(np.abs(Gd), axis=1)))
wG_binf = float(np.mean(np.sum(np.abs(Gd), axis=1)))
wG_b2_exact = math.sqrt(2.0) * math.gamma((d + 1) / 2.0) / math.gamma(d / 2.0)
assert abs(wG_b2 - wG_b2_exact) < 0.02
assert wG_b1 * wG_binf > wG_b2 * wG_b2
prod_w = wG_b1 * wG_binf
print(f"d={d}: wG(B2)={wG_b2:.4f}, wG(B1)*wG(Binf)={prod_w:.3f} >= {wG_b2**2:.3f}")
```

> [!NOTE] 多维视角与跨卷贯通：凸几何、非正曲率与算术张量几何
> 1. **与经典凸体几何及测度集中的融合**：本章所用的高斯平均宽度 $w_G(K)$、高斯 Poincaré 方差估计与极体对偶直接衔接卷七第 4 章的高维集中现象，而 $\mathrm{CAT}(0)$ 平方中点不等式与切锥刚性则与卷五第 7 章的合成曲率几何及本卷第 6–7 章的 Minkowski 凸体格几何遥相呼应。
> 2. **承上启下的全卷枢纽地位**：向上，本章将第 17 章的 Strassen 渐近谱与量子泛函具象化为 Hilbert 空间中的等距不变凸包平均宽度定价，并输出至卷九第 20 章的矩阵乘法指数 $\omega$ 与算术电路下界；向下，本章构建的欧氏价格、Kempf–Ness 容量与 $\mathrm{CAT}(0)$ 度量恰好构成第 19 章算术张量几何中无穷位（阿基米德位）的标准模型，与有限素数位上的 $p$-进超度量格及第 15 章 Arakelov 几何共同汇入 Adèle 比较定理与第 20 章的 Schanuel/Vojta 路线。

## 本章习题

1. **18.1** **[基础]**  考虑三量子比特态 $\mathrm{GHZ} = |000\rangle+|111\rangle$、$W = |100\rangle+|010\rangle+|001\rangle \in ({\mathbb{C}}^2)^{\otimes 3}$，以及 $3\times 3\times 3$ 张量 $T_{\mathrm{ss}} = |000\rangle+|111\rangle+|222\rangle+|012\rangle \in ({\mathbb{C}}^3)^{\otimes 3}$。(1) 显式计算三者的单点约化密度矩阵 $\rho_1, \rho_2, \rho_3$；(2) 验证 $\mathrm{GHZ}$ 在 $\mathrm{SL}_2({\mathbb{C}})^{\times 3}$ 作用下极稳定且 $\operatorname{cap}(\mathrm{GHZ}) = \sqrt{2}$；(3) 证明无偏移 $\mathrm{SL}_2({\mathbb{C}})^{\times 3}$ 作用下 $0 \in \overline{\mathrm{SL}_2({\mathbb{C}})^{\times 3}\cdot W}$，同时用 AM–GM 不等式验证 $W$ 在偏移目标谱 $\lambda^* = (2/3, 1/3)$ 下的半稳定性，并证明 $T_{\mathrm{ss}}$ 在 $\mathrm{SL}_3({\mathbb{C}})^{\times 3}$ 作用下严格半稳定但非极稳定。
2. **18.2** **[基础]**  对 $d$ 维单位欧氏球 $B_2^d$、$\ell_1$ 球 $B_1^d = \{x\in{\mathbb{R}}^d : \|x\|_1 \le 1\}$ 及其极体立方体 $B_\infty^d = [-1,1]^d$：(1) 推导 $w_G(B_2^d) = \sqrt{2}\,\Gamma(\frac{d+1}{2})/\Gamma(\frac{d}{2})$ 并证明 $\frac{d}{\sqrt{d+1}} \le w_G(B_2^d) \le \sqrt{d}$；(2) 精确计算 $w_G(B_\infty^d)$ 与 $W(B_\infty^d)$；(3) 用指数矩上界与 Mills 比下界证明 $w_G(B_1^d) = \sqrt{2\ln d}\,(1 + o(1))$（$d\to\infty$），并核验极体宽度不等式 $w_G(B_1^d)\,w_G(B_\infty^d) \ge w_G(B_2^d)^2$。
3. **18.3** **[进阶]**  设 $G_0 = \mathrm{SL}(V_1)\times\cdots\times\mathrm{SL}(V_k)$ 作用于非零复张量 $T \in V_1\otimes\cdots\otimes V_k$。直接证明 Kempf–Ness 函数 $f_T(g) = \ln\|g\cdot T\|_F^2$ 沿任意单参数子群 $t \mapsto e^{tX} g$（$X \in \bigoplus_{j=1}^k i\,\mathfrak{su}(V_j)$）的测地凸性，并精确刻画 $\varphi(t) \coloneqq f_T(e^{tX}g)$ 何时为 $t$ 的线性函数、何时严格凸；进而说明为何任意极小范数点必位于所有无迹 Hermite 方向的一阶临界点。
4. **18.4** **[进阶]**  利用 Urysohn 不等式 (18.12)，将 $d$ 维凸体 $K$ 的体积上界显式表为 $w_G(K)$ 与 $d$ 的初等/Gamma 函数表达式，并给出当 $d\to\infty$ 时其与 $\bigl(\frac{\sqrt{2\pi e}}{d}\,w_G(K)\bigr)^d$ 的渐近关系；随后将该体积上界应用于例 18.3 中的三量子比特 $W$ 态矩多面体 $\Delta(W) \subset {\mathbb{R}}^3$，并将其与 $\Delta(W)$ 的精确体积 $1/24$ 及外接球体积进行比较。
5. **18.5** **[挑战]**  证明 Brascamp–Lieb 不等式的泛函–熵对偶等价性：设 $B_j : {\mathbb{R}}^n \to {\mathbb{R}}^{n_j}$ 为满线性映射，$c_j > 0$（$1\le j\le m$），$C > 0$ 为固定常数。证明对一切非负可积函数 $f_j \in L^1({\mathbb{R}}^{n_j})$ 成立 $\int_{{\mathbb{R}}^n}\prod_{j=1}^m f_j(B_j x)^{c_j}\,\mathrm{d} x \le C\prod_{j=1}^m \|f_j\|_{L^1}^{c_j}$，当且仅当对一切具光滑正密度且 $h(X)$ 与各 $h(B_j X)$ 均有限的 ${\mathbb{R}}^n$ 上随机向量 $X$ 均成立 $h(X) \le \sum_{j=1}^m c_j h(B_j X) + \ln C$；进而说明取 $X$ 为凸体 $K$ 上的均匀分布时该熵不等式退化为广义投影–体积不等式，以及高斯极值与 Kempf–Ness 容量的联系。
6. **18.6** **[编程]**  编写自包含 Python（`numpy`）程序：随机生成若干 $2\times 2\times 2$ 实张量与复张量（同时纳入 $\mathrm{GHZ}$、$W$ 及 $3\times 3\times 3$ 严格半稳定张量 $T_{\mathrm{ss}} = \Delta_3+|012\rangle$），通过量子 Sinkhorn 交替算子缩放计算 Kempf–Ness 极小化前后的 Frobenius 范数 $\|T\|_F$ 与张量容量 $\operatorname{cap}(T) = \inf_{g\in\mathrm{GL}^3}\|g\cdot T\|_F/\prod_{j=1}^3|\det g_j|^{1/d_j}$，对半稳定样本核验各边缘密度矩阵趋于 $I_{d_j}/d_j$ 的误差，与 $2\times 2\times 2$ 情形的 Cayley 超行列式精确公式 $\sqrt{2}\,|\operatorname{Det}(T)|^{1/4}$（含 $\operatorname{Det}(T) < 0$ 的实张量）高精度比对，并对比极稳定轨道与严格半稳定轨道的收敛速率差异。
