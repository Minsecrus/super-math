# 第 5 章 曲率张量、变分公式、极小曲面与比较定理

> [!TIP] 从局部弯曲到整体拓扑：四个标本的曲率指纹
> 在前一章中，Levi-Civita 联络刻画了流形上向量沿曲线平行移动的一阶几何。若仅观察单条测地线，任何光滑 Riemann 流形在足够小的邻域内都几乎难以与欧氏空间区分；真正的几何信息藏在二阶近似之中——即向量沿微小闭合回路平行移动一周后的偏转，这正是 Riemann 曲率张量所度量的核心对象。
>
> 回到本卷的四类基准标本，曲率给出了它们截然不同的指纹：圆周 $S^1$ 是一维流形，不存在二维切平面，故内蕴曲率恒为零；平坦环面 $T^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$ 处处局部等距于欧氏平面，截面曲率 $K \equiv 0$，但整体上存在不可缩闭测地线；单位球面 $S^2$ 具有常正曲率 $K \equiv +1$，任何两条从北极出发的经线必在距离 $\pi$ 处的南极重新聚焦（共轭点），迫使空间有限且紧致；当 $n \ge 2$ 时，实射影空间 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$ 继承了常正截面曲率 $K \equiv +1$，直径减半至 $\pi/2$，基本群为有限群 ${\mathbb{Z}}/2{\mathbb{Z}}$，而在一维退化情形下 ${\mathbb{RP}}^1 \cong S^1$ 是周长为 $\pi$ 的圆周，无二维切平面且基本群为无限循环群 ${\mathbb{Z}}$。本章将在统一的变分与比较框架下，系统揭示局部曲率如何控制极小曲面、测地线聚焦、完备性与体积增长，并最终锁定流形的整体拓扑。

## 5.1 曲率张量、Gauss–Codazzi 方程与极小曲面

设 $(M^n, g)$ 为 $n$ 维光滑 Riemann 流形，$\nabla$ 为其 Levi-Civita 联络，记 $\langle X, Y \rangle \coloneqq g(X, Y)$。本节建立曲率张量的代数与微分恒等式，分析各类缩并曲率，并通过子流形第二基本形式推导 Gauss–Codazzi 方程与极小曲面的变分理论。

### 5.1.1 Riemann 曲率张量与 Bianchi 恒等式

> [!NOTE] 定义 5.1（Riemann 曲率张量）
> $(M, g)$ 的**Riemann 曲率张量**（Riemann curvature tensor）定义为映射 $R : {\mathfrak{X}}(M) \times {\mathfrak{X}}(M) \times {\mathfrak{X}}(M) \to {\mathfrak{X}}(M)$：
>
> $$
> R(X, Y)Z \coloneqq \nabla_X \nabla_Y Z - \nabla_Y \nabla_X Z - \nabla_{[X, Y]} Z. \tag{5.1}
> $$
>
> 在局部坐标 $(x^1, \dots, x^n)$ 下，定义 $(1,3)$-型分量 $R^\ell{}_{kij}$ 与 $(0,4)$-型分量 $R_{mkij}$ 为
>
> $$
> R(\partial_i, \partial_j)\partial_k = R^\ell{}_{kij}\,\partial_\ell, \qquad
> R_{mkij} \coloneqq g_{m\ell} R^\ell{}_{kij} = \langle R(\partial_i, \partial_j)\partial_k, \partial_m \rangle. \tag{5.2}
> $$

由 Levi-Civita 联络的 Leibniz 法则直接检验，$R(X, Y)Z$ 对 $X, Y, Z$ 均为 $C^\infty(M)$-多重线性，故 $R$ 是 $(1,3)$-型光滑张量场。在局部坐标下展开 $\nabla_{\partial_i}(\Gamma^m_{jk}\partial_m)$，立得 Christoffel 符号表达式：

$$
R^\ell{}_{kij} = \partial_i \Gamma^\ell_{jk} - \partial_j \Gamma^\ell_{ik}
+ \Gamma^\ell_{im}\Gamma^m_{jk} - \Gamma^\ell_{jm}\Gamma^m_{ik}. \tag{5.3}
$$

> [!IMPORTANT] 定理 5.2（曲率张量的代数对称性与 Bianchi 恒等式）
> 对任意向量场 $X, Y, Z, W, U \in {\mathfrak{X}}(M)$，Levi-Civita 联络的曲率张量满足如下五条基本恒等式：
>
> 1. **前二指标反对称**：$R(X, Y)Z = -R(Y, X)Z$，即 $R_{mkij} = -R_{mkji}$。
> 2. **后二指标反对称**：$\langle R(X, Y)Z, W \rangle = -\langle R(X, Y)W, Z \rangle$，即 $R_{mkij} = -R_{kmij}$。
> 3. **第一 Bianchi 恒等式**：
>
> $$
> R(X, Y)Z + R(Y, Z)X + R(Z, X)Y = 0,
> $$
>
>   分量形式为 $R_{mkij} + R_{mijk} + R_{mjki} = 0$。
> 4. **成对交换对称**：$\langle R(X, Y)Z, W \rangle = \langle R(Z, W)X, Y \rangle$，即 $R_{mkij} = R_{ijmk}$。
> 5. **第二 Bianchi 恒等式**：
>
> $$
> (\nabla_X R)(Y, Z)W + (\nabla_Y R)(Z, X)W + (\nabla_Z R)(X, Y)W = 0,
> $$
>
>   其中 $(\nabla_X R)(Y, Z)W \coloneqq \nabla_X(R(Y, Z)W) - R(\nabla_X Y, Z)W - R(Y, \nabla_X Z)W - R(Y, Z)\nabla_X W$。

**证明.** (1) 直接由定义式 (5.1) 及 $[X, Y] = -[Y, X]$ 得到。

(2) 只需证 $\langle R(X, Y)Z, Z \rangle = 0$，再对 $Z + W$ 极化即可。由度量相容性，

$$
X\langle \nabla_Y Z, Z \rangle = \langle \nabla_X \nabla_Y Z, Z \rangle + \langle \nabla_Y Z, \nabla_X Z \rangle,
$$

从而 $X(Y\langle Z, Z \rangle) = 2\langle \nabla_X \nabla_Y Z, Z \rangle + 2\langle \nabla_Y Z, \nabla_X Z \rangle$。交换 $X, Y$ 相减，对称项 $2\langle \nabla_Y Z, \nabla_X Z \rangle$ 消去，得

$$
[X, Y]\langle Z, Z \rangle = 2\langle (\nabla_X\nabla_Y - \nabla_Y\nabla_X)Z, Z \rangle.
$$

又 $[X, Y]\langle Z, Z \rangle = 2\langle \nabla_{[X,Y]}Z, Z \rangle$，两式相减即得 $\langle R(X, Y)Z, Z \rangle = 0$。

(3) 因为等式是张量性的，只需在任意一点 $p \in M$ 对局部坐标基向量场（两两交换，$[X,Y]=[Y,Z]=[Z,X]=0$）检验。此时由无挠性 $\nabla_Y Z - \nabla_Z Y = [Y, Z] = 0$ 等，直接展开轮换和：

$$
\begin{aligned}
R(X, Y)Z + R(Y, Z)X + R(Z, X)Y
&= \nabla_X(\nabla_Y Z - \nabla_Z Y) \\
&\quad + \nabla_Y(\nabla_Z X - \nabla_X Z) \\
&\quad + \nabla_Z(\nabla_X Y - \nabla_Y X) = 0.
\end{aligned}
$$

(4) 记四线性形式 $F(A, B, C, D) \coloneqq \langle R(A, B)C, D \rangle$，并设

$$
S(A, B, C, D) \coloneqq F(A, B, C, D) + F(B, C, A, D) + F(C, A, B, D).
$$

由 (3) 知 $S \equiv 0$。利用 (1)、(2) 展开如下四项交错和：

$$
\begin{aligned}
0 &= S(X, Y, Z, W) - S(Y, Z, W, X) \\
  &\quad - S(Z, W, X, Y) + S(W, X, Y, Z) \\
  &= 2F(Y, Z, X, W) - 2F(X, W, Y, Z)
\end{aligned}
$$

（具体检验：用 (1)(2) 将十二项化为标准形后，$F(X,Y,Z,W)$ 在 $S(X,Y,Z,W)$ 与 $S(W,X,Y,Z)$ 中以相反符号出现而抵消，$F(Z,W,X,Y)$ 在 $-S(Y,Z,W,X)$ 与 $-S(Z,W,X,Y)$ 中抵消，$F(Z,X,Y,W) + F(X,Z,Y,W) = 0$ 与 $F(W,Y,X,Z) + F(Y,W,X,Z) = 0$ 两组交叉项亦抵消，仅余 $F(Y,Z,X,W)$ 与 $F(W,X,Y,Z) = -F(X,W,Y,Z)$ 各两次）。故 $F(Y,Z,X,W) = F(X,W,Y,Z)$；由四个向量场的任意性，将 $(Y,Z,X,W)$ 改记为 $(X,Y,Z,W)$ 即得 $F(X,Y,Z,W) = F(Z,W,X,Y)$。

(5) 固定 $p \in M$，选取以 $p$ 为中心的局部坐标架，使在 $p$ 点处 $\nabla_{\partial_i}\partial_j|_p = 0$（例如下文定义的法坐标系）且向量场 $X, Y, Z, W$ 取坐标基，两两交换。于 $p$ 点处，所有 $\nabla_X Y|_p = 0$，故

$$
(\nabla_X R)(Y, Z)W|_p = \nabla_X(R(Y, Z)W)|_p - R(Y, Z)(\nabla_X W)|_p.
$$

由于 $[Y, Z] = 0$，将 $R(Y, Z) = \nabla_Y\nabla_Z - \nabla_Z\nabla_Y$ 代入并对 $(X, Y, Z)$ 取轮换和：

$$
\begin{aligned}
\sum_{\text{cyc}} (\nabla_X R)(Y, Z)W|_p
&= \sum_{\text{cyc}} \big(\nabla_X\nabla_Y\nabla_Z W - \nabla_X\nabla_Z\nabla_Y W \\
&\qquad\quad - \nabla_Y\nabla_Z\nabla_X W + \nabla_Z\nabla_Y\nabla_X W\big)|_p \\
&= 0,
\end{aligned}
$$

其中第一项与第三项、第二项与第四项在轮换求和后完全抵消。由张量性，第二 Bianchi 恒等式在全流形上成立。 $\blacksquare$

### 5.1.2 截面曲率、Ricci 曲率、标量曲率与常曲率空间

> [!NOTE] 定义 5.3（截面曲率、Ricci 曲率与标量曲率）
> 设 $(M^n, g)$ 为 Riemann 流形，$p \in M$。
>
> 1. 对切空间 $T_p M$ 中任意二维子空间 $\pi = \operatorname{span}(X, Y) \in \operatorname{Gr}_2(T_p M)$，定义其**截面曲率**（sectional curvature）为
>
> $$
> K_p(\pi) = K(X, Y) \coloneqq \frac{\langle R(X, Y)Y, X \rangle}{|X|^2 |Y|^2 - \langle X, Y \rangle^2}. \tag{5.4}
> $$
>
>   由定理 5.2(1)(2)(4) 易验证 $K_p(\pi)$ 与基 $(X, Y)$ 的选取无关，分母即为 $(X, Y)$ 所张平行四边形面积的平方。
> 2. 定义**Ricci 曲率张量**（Ricci curvature）为线性自同态 $Z \mapsto R(Z, X)Y$ 的迹：
>
> $$
> \operatorname{Ric}(X, Y) \coloneqq \operatorname{tr}\big(Z \mapsto R(Z, X)Y\big) = \sum_{i=1}^n \langle R(e_i, X)Y, e_i \rangle, \tag{5.5}
> $$
>
>   其中 $\{e_1, \dots, e_n\}$ 为 $T_p M$ 的任意标准正交基。局部坐标下 $R_{ij} \coloneqq \operatorname{Ric}(\partial_i, \partial_j) = R^\ell{}_{j\ell i} = R^\ell{}_{i\ell j}$。由成对交换对称性，$\operatorname{Ric}$ 是对称 $(0,2)$-张量。对单位向量 $u \in T_p M$，补成标准正交基 $\{u, e_2, \dots, e_n\}$，则
>
> $$
> \operatorname{Ric}(u, u) = \sum_{i=2}^n K(u, e_i),
> $$
>
>   即 $\operatorname{Ric}(u, u)$ 是包含 $u$ 的 $n-1$ 个正交二维平面截面曲率之和。
> 3. 定义**标量曲率**（scalar curvature）为 $\operatorname{Ric}$ 关于度规的迹：
>
> $$
> \operatorname{Scal} \coloneqq \operatorname{tr}_g(\operatorname{Ric}) = g^{ij} R_{ij} = \sum_{i=1}^n \operatorname{Ric}(e_i, e_i) = \sum_{i \neq j} K(e_i, e_j). \tag{5.6}
> $$

当 $n = 2$ 时，每点只有一个切平面，记 $K = K(e_1, e_2)$ 为**Gauss 曲率**，此时 $\operatorname{Ric} = K g$，$\operatorname{Scal} = 2K$。在任意维数 $n \ge 2$ 下，曲率张量具有如下标度律：若将度规放缩为 $g_\lambda = \lambda^2 g$（$\lambda > 0$ 常数），则 Christoffel 符号与 $(1,3)$-型张量 $R$ 均不变，故 $\operatorname{Ric}_{g_\lambda} = \operatorname{Ric}_g$，而

$$
K_{g_\lambda}(\pi) = \lambda^{-2} K_g(\pi), \qquad \operatorname{Scal}_{g_\lambda} = \lambda^{-2} \operatorname{Scal}_g.
$$

直观上，半径越大的球面弯曲越平缓。

#### 例 5.4（三类常曲率模型空间）

若流形 $(M^n, g)$ 处处具有常截面曲率 $K \equiv k \in {\mathbb{R}}$，由极化恒等式（见习题 5.1）必有

$$
R(X, Y)Z = k\big(\langle Y, Z \rangle X - \langle X, Z \rangle Y\big),
$$

从而 $\operatorname{Ric} = (n-1)k g$，$\operatorname{Scal} = n(n-1)k$。单连通完备常曲率空间 $M_k^n$ 有三种标准模型：

1. **球面空间**（$k > 0$）：半径 $r = 1/\sqrt{k}$ 的球面 $S^n(r) \subset {\mathbb{R}}^{n+1}$，单位球面 $S^n$ 上 $K \equiv +1$，$\operatorname{Ric} = (n-1)g$。
2. **欧氏空间**（$k = 0$）：$({\mathbb{R}}^n, g_{\mathrm{Euc}})$，满足 $R \equiv 0$。
3. **双曲空间**（$k < 0$）：上半空间模型 ${\mathbb{H}}^n(k) = \{(x^1, \dots, x^n) \in {\mathbb{R}}^n : x^n > 0\}$ 配度规 $g = |k|^{-1}(x^n)^{-2}\sum_{i=1}^n (\mathrm{d} x^i)^2$（特别地，$k = -1$ 时为标准双曲空间 ${\mathbb{H}}^n$）。当 $n = 2$、$k = -1$ 时，取标准正交活动标架的余标架 $\theta^1 = y^{-1}\mathrm{d} x$，$\theta^2 = y^{-1}\mathrm{d} y$，则 $\mathrm{d}\theta^1 = y^{-2}\mathrm{d} x \wedge \mathrm{d} y = (y^{-1}\mathrm{d} x) \wedge \theta^2$，$\mathrm{d}\theta^2 = 0$。由 Cartan 第一结构方程 $\mathrm{d}\theta^\alpha = -\omega^\alpha{}_\beta \wedge \theta^\beta$ 及反对称性 $\omega^1{}_2 = -\omega^2{}_1$，唯一解出联络 1-形式 $\omega^1{}_2 = -y^{-1}\mathrm{d} x$，进而由第二结构方程得曲率 2-形式
  
$$
\Omega^1{}_2 = \mathrm{d}\omega^1{}_2 = y^{-2}\,\mathrm{d} y \wedge \mathrm{d} x = -\theta^1 \wedge \theta^2,
$$

  由此立得 $K({\mathbb{H}}^2) = -1$。

### 5.1.3 子流形几何、Gauss–Codazzi 方程与极小曲面

设 $(M^m, g) \hookrightarrow (\bar M^{\bar m}, \bar g)$ 为等距浸入，$TM \subset T\bar M|_M$，法丛为 $NM = (TM)^\perp$。对切向量场 $X, Y \in {\mathfrak{X}}(M)$ 及法向量场 $\nu \in \Gamma(NM)$，将外围 Levi-Civita 联络 $\bar\nabla$ 分解为切向与法向分量：

$$
\bar\nabla_X Y = \nabla_X Y + \mathrm{I\!I}(X, Y), \qquad
\bar\nabla_X \nu = -S_\nu(X) + \nabla^\perp_X \nu. \tag{5.7}
$$

其中 $\nabla_X Y = (\bar\nabla_X Y)^\top$ 恰好是诱导度规 $g$ 的 Levi-Civita 联络；$\mathrm{I\!I}(X, Y) \coloneqq (\bar\nabla_X Y)^\perp \in \Gamma(NM)$ 称为**第二基本形式**（second fundamental form），由 $\bar\nabla$ 无挠性知 $\mathrm{I\!I}(X, Y) = \mathrm{I\!I}(Y, X)$ 为对称双线性张量；$S_\nu(X) \coloneqq -(\bar\nabla_X \nu)^\top$ 称为沿 $\nu$ 方向的**形状算子**（Weingarten 映射）；$\nabla^\perp$ 为法丛联络。对 $\langle Y, \nu \rangle = 0$ 沿 $X$ 求导即得伴随关系

$$
\langle S_\nu(X), Y \rangle = \langle \mathrm{I\!I}(X, Y), \nu \rangle, \tag{5.8}
$$

故 $S_\nu : T_p M \to T_p M$ 为对称线性算子。当余维数为 $1$（超曲面）且 $\nu$ 为单位法向量场时，$S_\nu$ 的特征值 $\kappa_1, \dots, \kappa_m$ 称为**主曲率**。

> [!IMPORTANT] 定理 5.5（Gauss 方程与 Codazzi–Mainardi 方程）
> 记外围与子流形曲率张量分别为 $\bar R$ 与 $R$。对任意 $X, Y, Z, W \in {\mathfrak{X}}(M)$，成立：
>
> 1. **Gauss 方程**：
>
> $$
> \begin{aligned}
> \langle \bar R(X, Y)Z, W \rangle
>   &= \langle R(X, Y)Z, W \rangle - \langle \mathrm{I\!I}(Y, Z), \mathrm{I\!I}(X, W) \rangle \\
>   &\quad + \langle \mathrm{I\!I}(X, Z), \mathrm{I\!I}(Y, W) \rangle.
> \end{aligned} \tag{5.9}
> $$
> 2. **Codazzi–Mainardi 方程**：
>
> $$
> (\bar R(X, Y)Z)^\perp = (\tilde\nabla_X \mathrm{I\!I})(Y, Z) - (\tilde\nabla_Y \mathrm{I\!I})(X, Z), \tag{5.10}
> $$
>
>   其中 $(\tilde\nabla_X \mathrm{I\!I})(Y, Z) \coloneqq \nabla^\perp_X(\mathrm{I\!I}(Y, Z)) - \mathrm{I\!I}(\nabla_X Y, Z) - \mathrm{I\!I}(Y, \nabla_X Z)$。

**证明.** 由 (5.7) 计算二阶协变导数：

$$
\begin{aligned}
\bar\nabla_X \bar\nabla_Y Z
&= \bar\nabla_X\big(\nabla_Y Z + \mathrm{I\!I}(Y, Z)\big) \\
&= \nabla_X \nabla_Y Z + \mathrm{I\!I}(X, \nabla_Y Z) - S_{\mathrm{I\!I}(Y, Z)}(X) + \nabla^\perp_X(\mathrm{I\!I}(Y, Z)).
\end{aligned}
$$

交换 $X, Y$ 相减，并减去 $\bar\nabla_{[X, Y]} Z = \nabla_{[X, Y]} Z + \mathrm{I\!I}([X, Y], Z)$，分别取切向与法向分量：

$$
\begin{aligned}
(\bar R(X, Y)Z)^\top &= R(X, Y)Z - S_{\mathrm{I\!I}(Y, Z)}(X) + S_{\mathrm{I\!I}(X, Z)}(Y), \\
(\bar R(X, Y)Z)^\perp &= \nabla^\perp_X(\mathrm{I\!I}(Y, Z)) - \nabla^\perp_Y(\mathrm{I\!I}(X, Z)) \\
&\quad + \mathrm{I\!I}(X, \nabla_Y Z) - \mathrm{I\!I}(Y, \nabla_X Z) - \mathrm{I\!I}([X, Y], Z).
\end{aligned}
$$

将第一式与 $W$ 作内积并代入 (5.8) 即得 (5.9)；在第二式中代入 $[X, Y] = \nabla_X Y - \nabla_Y X$ 并利用 $\mathrm{I\!I}$ 的对称性重组各项，即得 (5.10)。 $\blacksquare$

> [!IMPORTANT] 推论 5.6（Gauss 绝妙定理（Theorema Egregium））
> 对欧氏空间 ${\mathbb{R}}^3$ 中的光滑浸入曲面 $M^2 \subset {\mathbb{R}}^3$，其主曲率乘积 $\kappa_1 \kappa_2 = \det S_\nu$ 等于内蕴 Gauss 曲率 $K$，因而在任意局部等距变换下保持不变，不依赖于曲面在 ${\mathbb{R}}^3$ 中的嵌入方式。

**证明.** 外围空间 ${\mathbb{R}}^3$ 平坦（$\bar R = 0$）。在 $p \in M^2$ 取 $S_\nu$ 的标准正交特征基 $\{e_1, e_2\}$，使得 $\mathrm{I\!I}(e_i, e_j) = \kappa_i \delta_{ij}\nu$。在 Gauss 方程 (5.9) 中令 $X = W = e_1$，$Y = Z = e_2$，得

$$
0 = \langle R(e_1, e_2)e_2, e_1 \rangle - \langle \kappa_2\nu, \kappa_1\nu \rangle + 0 = K - \kappa_1\kappa_2,
$$

故 $K = \kappa_1\kappa_2$ 完全由诱导度规 $g$ 决定。 $\blacksquare$

> [!NOTE] 定义 5.7（平均曲率向量与极小曲面）
> 等距浸入 $M^m \hookrightarrow (\bar M, \bar g)$ 的**平均曲率向量**（mean curvature vector）定义为第二基本形式的迹：
>
> $$
> H \coloneqq \operatorname{tr}_g \mathrm{I\!I} = \sum_{i=1}^m \mathrm{I\!I}(e_i, e_i) \in \Gamma(NM).
> $$
>
> 若 $H \equiv 0$，称 $M^m$ 为**极小子流形**（当 $m=2$ 时称**极小曲面**，minimal surface）。对 ${\mathbb{R}}^3$ 中带单位法向 $\nu$ 的曲面，记标量平均曲率 $H_{\mathrm{sc}} = \frac{1}{2}(\kappa_1 + \kappa_2)$，则 $H = 2 H_{\mathrm{sc}}\nu$，极小性等价于 $\kappa_1 + \kappa_2 \equiv 0$，从而必有 $K = \kappa_1\kappa_2 = -\kappa_1^2 \le 0$。

> [!IMPORTANT] 定理 5.8（面积的第一与第二变分公式）
> 设 $F : M^m \to (\bar M, \bar g)$ 为浸入，$F_s : M^m \to (\bar M, \bar g)$（$s \in (-\varepsilon, \varepsilon)$）是紧支集于 $M$ 内部的光滑单参数变分族，$F_0 = F$，变分向量场为 $V = \left.\partial_s F_s\right|_{s=0}$。任取包含变分支集于其内部的紧致区域 $K \subset M$，定义有限的局部面积泛函 $\operatorname{Area}_K(F_s) \coloneqq \int_K \mathrm{d} V_{g_s}$；当 $M$ 紧致时可直接取 $K = M$。
>
> 1. **第一变分公式**：局部面积泛函的一阶导数与 $K$ 的选取无关，且满足
>
> $$
> \left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0} \operatorname{Area}_K(F_s) = -\int_M \langle V, H \rangle\,\mathrm{d} V_g. \tag{5.11}
> $$
>
>   因而 $F$ 对一切内部紧支变分均为面积临界点，当且仅当 $M$ 是极小子流形（$H \equiv 0$）。
> 2. **第二变分与稳定性算子**：设 $M^m \subset \bar M^{m+1}$ 是双侧极小超曲面（$H \equiv 0$），单位法向为 $\nu$，取支集落于 $K$ 内部的法向变分 $V = \phi\nu$（$\phi \in C_c^\infty(M)$），则
>
> $$
> \begin{aligned}
> \left.\frac{\mathrm{d}^2}{\mathrm{d} s^2}\right|_{s=0} \operatorname{Area}_K(F_s)
>   &= \int_M \Big(|\nabla\phi|^2 - \big(|\mathrm{I\!I}|^2 + \overline{\operatorname{Ric}}(\nu, \nu)\big)\phi^2\Big)\,\mathrm{d} V_g \\
>   &= -\int_M \phi\, L\phi\,\mathrm{d} V_g,
> \end{aligned} \tag{5.12}
> $$
>
>   其中 $L\phi \coloneqq \Delta_M \phi + \big(|\mathrm{I\!I}|^2 + \overline{\operatorname{Ric}}(\nu, \nu)\big)\phi$（$\Delta_M = \operatorname{div}_M \operatorname{grad}_M$）称为**稳定性算子**（Jacobi 算子）。

**证明.** (1) 在 $p \in M$ 取在 $p$ 点标准正交的局部切标架 $\{e_1, \dots, e_m\}$，记 $g_{ij}(s) = \langle (F_s)_* e_i, (F_s)_* e_j \rangle$。由于 $[V, e_i] = 0$，在 $s = 0$ 处有

$$
\left.\partial_s g_{ij}\right|_0 = \langle \bar\nabla_{e_i} V, e_j \rangle + \langle e_i, \bar\nabla_{e_j} V \rangle.
$$

将 $V$ 分解为切向与法向 $V = V^\top + V^\perp$，利用 $\langle \bar\nabla_{e_i} V^\perp, e_j \rangle = -\langle V^\perp, \bar\nabla_{e_i} e_j \rangle = -\langle V^\perp, \mathrm{I\!I}(e_i, e_j) \rangle$，并应用行列式变分公式 $\partial_s \sqrt{\det g}|_0 = \frac{1}{2} g^{ij}(\partial_s g_{ij}|_0)\sqrt{\det g}$，得

$$
\left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0} \mathrm{d} V_{g_s}
= \big(\operatorname{div}_M(V^\top) - \langle V^\perp, H \rangle\big)\,\mathrm{d} V_g.
$$

因 $V$ 紧支于 $K$ 内部，由散度定理得 $\int_K \operatorname{div}_M(V^\top)\,\mathrm{d} V_g = 0$，且被积函数 $\langle V, H\rangle$ 在 $M\setminus K$ 上恒为零，积分区域可直接写作 $M$，即证 (5.11)。

(2) 设变分的初速度为 $V=\phi\nu$。记 $F_s$ 的平均曲率标量 $h(s) = \langle H_s, \nu_s \rangle$，由 (1) 知 $\frac{\mathrm{d}}{\mathrm{d} s}\operatorname{Area}_K(F_s) = -\int_K \langle \partial_s F_s, H_s \rangle\,\mathrm{d} V_{g_s}$，再求导并在 $s=0$ 处利用 $H_0 = 0$ 与 $\operatorname{supp}\phi \subset K$ 得

$$
\left.\frac{\mathrm{d}^2}{\mathrm{d} s^2}\right|_{s=0} \operatorname{Area}_K(F_s) = -\int_M \phi\, (\partial_s h|_0)\,\mathrm{d} V_g.
$$

记 $e_i(s) = (F_s)_* e_i$，则 $\partial_s g_{ij}|_0 = -2\phi\langle S_\nu e_i, e_j \rangle$，由此 $\partial_s g^{ij}|_0 = +2\phi\langle S_\nu e_i, e_j \rangle$。再由 $\langle \nu_s, e_i(s) \rangle = 0$ 求导得 $\bar\nabla_V \nu|_0 = -\operatorname{grad}_M \phi$，从而计算第二基本形式分量的变分：

$$
\begin{aligned}
\left.\partial_s \langle \bar\nabla_{e_i} e_j, \nu_s \rangle\right|_0
&= \langle \bar\nabla_V \bar\nabla_{e_i} e_j, \nu \rangle + \langle \bar\nabla_{e_i} e_j, -\operatorname{grad}_M \phi \rangle \\
&= \langle \bar\nabla_{e_i}\bar\nabla_V e_j + \bar R(V, e_i)e_j, \nu \rangle - \langle \nabla_{e_i} e_j, \operatorname{grad}_M \phi \rangle \\
&= \langle \bar\nabla_{e_i}(\bar\nabla_{e_j}(\phi\nu)), \nu \rangle + \phi\langle \bar R(\nu, e_i)e_j, \nu \rangle - (\nabla_{e_i} e_j)\phi.
\end{aligned}
$$

展开第一项：$\bar\nabla_{e_i}(e_j(\phi)\nu - \phi S_\nu e_j)$ 与 $\nu$ 作内积得 $e_i(e_j\phi) - \phi\langle S_\nu e_i, S_\nu e_j \rangle$。对 $i=j$ 缩并并加上 $(\partial_s g^{ij}|_0)\langle S_\nu e_i, e_j \rangle = 2\phi|\mathrm{I\!I}|^2$，得到

$$
\left.\partial_s h\right|_0 = \Delta_M \phi + \big(|\mathrm{I\!I}|^2 + \overline{\operatorname{Ric}}(\nu, \nu)\big)\phi = L\phi.
$$

代入二阶变分公式并分部积分即得 (5.12)。 $\blacksquare$

#### 例 5.9（悬链面与螺旋面）

**悬链面**（catenoid）参数化为 $X(u, v) = (\cosh u\cos v, \cosh u\sin v, u)$（$u \in {\mathbb{R}}, v \in [0, 2\pi)$），计算得 $E = G = \cosh^2 u$，$F = 0$，单位法向 $\nu = (-\operatorname{sech} u\cos v, -\operatorname{sech} u\sin v, \tanh u)$，第二基本形式系数 $L = -1, M = 0, N = +1$，故 $H_{\mathrm{sc}} = \frac{EN + GL}{2EG} = 0$，$K = -\operatorname{sech}^4 u < 0$。**螺旋面**（helicoid）参数化为 $Y(u, v) = (\sinh u\cos v, \sinh u\sin v, v)$，其第一基本形式同样为 $\cosh^2 u(\mathrm{d} u^2 + \mathrm{d} v^2)$，且 $L = N = 0, M = -1$，故亦为极小曲面且局部等距于悬链面（见习题 5.2）。

将面积第一变分公式应用于径向位置向量场，可得极小子流形局部面积增长的刚性下界——这一工具在几何测度论与第 8 章 Gromov 非挤压定理的证明中具有核心作用。

> [!IMPORTANT] 定理 5.10（极小子流形的单调性公式）
> 设 $\Sigma^k \subset {\mathbb{R}}^N$ 为在欧氏开球 $B_R(x_0) \subset {\mathbb{R}}^N$ 内无边界的真浸入 $k$ 维极小子流形（$H \equiv 0$）。记 $A(r) \coloneqq \operatorname{Area}(\Sigma \cap B_r(x_0))$（$k$ 维体积）。则对任意 $0 < \rho < r < R$，成立精确恒等式
>
> $$
> \frac{A(r)}{r^k} - \frac{A(\rho)}{\rho^k}
>   = \int_{\Sigma \cap (B_r(x_0) \setminus B_\rho(x_0))}
>     \frac{\bigl|(x - x_0)^\perp\bigr|^2}{|x - x_0|^{k+2}}\,\mathrm{d} V_\Sigma \ge 0. \tag{5.13}
> $$
>
> 特别地，密度比 $r \mapsto r^{-k}\operatorname{Area}(\Sigma \cap B_r(x_0))$ 在 $(0, R)$ 上单调不减，即几乎处处有 $\frac{\mathrm{d}}{\mathrm{d} r}\bigl(r^{-k}A(r)\bigr) \ge 0$。对固定半径 $0 < \rho < r < R$，式 (5.13) 取等号当且仅当在球环 $B_r(x_0)\setminus\overline{B_\rho(x_0)}$ 上恒有 $(x - x_0)^\perp \equiv 0$，即 $\Sigma$ 在该球环内的非空部分是以 $x_0$ 为顶点的径向锥面；更进一步，密度比在整个区间 $(0, R)$ 上为正定常数当且仅当 $\Sigma \cap B_R(x_0)$ 是以 $x_0$ 为顶点的非空锥面，且当 $\Sigma$ 在全空间 ${\mathbb{R}}^N$ 中真浸入并使 $r^{-k}A(r)$ 在 $(0,\infty)$ 上为正定常数时，$\Sigma$ 整体即为以 $x_0$ 为顶点的锥面。若 $x_0 \in \Sigma$，则对一切 $0 < r < R$ 恒有面积下界
>
> $$
> \operatorname{Area}\bigl(\Sigma \cap B_r(x_0)\bigr) \ge \alpha_k r^k, \tag{5.14}
> $$
>
> 其中 $\alpha_k \coloneqq \operatorname{Vol}(B_1^k)$ 为单位 $k$ 维欧氏球体积（特别当 $k = 2$ 时，$\operatorname{Area}(\Sigma \cap B_r(x_0)) \ge \pi r^2$）。

**证明.** 平移坐标使 $x_0 = 0$，记距离函数 $r(x) = |x|$，将位置向量 $x \in {\mathbb{R}}^N$ 分解为沿 $\Sigma$ 的切向与法向分量 $x = x^\top + x^\perp$。因 $\bar\nabla_{e_i} x = e_i$ 且 $\Sigma$ 极小（$H = \sum_{i=1}^k \mathrm{I\!I}(e_i, e_i) = 0$），计算切向场 $x^\top$ 在 $\Sigma$ 上的散度：

$$
\operatorname{div}_\Sigma(x^\top)
  = \sum_{i=1}^k \langle \bar\nabla_{e_i}(x - x^\perp), e_i \rangle
  = k + \langle x^\perp, H \rangle = k.
$$

注意 $\nabla^\Sigma r = x^\top / r$，故 $|\nabla^\Sigma r|^2 = |x^\top|^2/r^2 = 1 - |x^\perp|^2/r^2$；而且 $\Delta_\Sigma(r^2) = 2\operatorname{div}_\Sigma(x^\top) = 2k > 0$。在闭集 $Z \coloneqq \{\nabla^\Sigma(r^2) = 0\}$ 的任意 Lebesgue 密度点处均有 $\operatorname{Hess}_\Sigma(r^2) = 0$ 从而 $\Delta_\Sigma(r^2) = 0$，矛盾；故 $Z$ 测度为零，又因 $\{r = 0\} \subseteq Z$ 且 $\nabla^\Sigma(r^2) = 2r\nabla^\Sigma r$，立得 $|\nabla^\Sigma r| > 0$ 几乎处处成立。

由 Sard 定理，对几乎处处半径 $t \in (0, R)$，$t$ 为 $r|_\Sigma$ 的正则值，$\partial(\Sigma \cap B_t)$ 光滑，且单位外共法向量为 $\eta = \nabla^\Sigma r / |\nabla^\Sigma r| = x^\top / |x^\top|$，满足 $\langle x^\top, \eta \rangle = t|\nabla^\Sigma r|$。在 $\Sigma \cap B_t$ 上应用散度定理：

$$
k A(t) = \int_{\Sigma \cap B_t} \operatorname{div}_\Sigma(x^\top)\,\mathrm{d} V_\Sigma
  = t \int_{\partial(\Sigma \cap B_t)} |\nabla^\Sigma r|\,\mathrm{d}\mathcal{H}^{k-1}.
$$

另一方面，余面积公式给出 $A'(t) = \int_{\partial(\Sigma \cap B_t)} |\nabla^\Sigma r|^{-1}\,\mathrm{d}\mathcal{H}^{k-1}$（a.e. $t$）。于是

$$
\begin{aligned}
\frac{\mathrm{d}}{\mathrm{d} t}\bigl(t^{-k} A(t)\bigr)
  &= \frac{t A'(t) - k A(t)}{t^{k+1}} \\
  &= \frac{1}{t^k}\int_{\partial(\Sigma \cap B_t)}
     \frac{1 - |\nabla^\Sigma r|^2}{|\nabla^\Sigma r|}\,\mathrm{d}\mathcal{H}^{k-1} \\
  &= \int_{\partial(\Sigma \cap B_t)}
     \frac{|x^\perp|^2}{t^{k+2}|\nabla^\Sigma r|}\,\mathrm{d}\mathcal{H}^{k-1} \ge 0.
\end{aligned}
$$

对 $t \in [\rho, r]$ 积分并反向应用余面积公式，即得式 (5.13)。对固定一对 $\rho < r$，等号成立当且仅当 $x^\perp \equiv 0$ 在 $\Sigma \cap (B_r \setminus \overline{B_\rho})$ 上处处成立，即位置向量在球环内处处切于 $\Sigma$，从而 $\Sigma$ 在该球环内的非空部分是以原点为顶点的径向锥面；若密度比在整段 $(0, R)$ 上为正定常数，则 $x^\perp \equiv 0$ 在 $\Sigma \cap (B_R \setminus \{0\})$ 上处处成立，结合真浸入性沿径向积分曲线向两端延拓即知 $\Sigma \cap B_R$ 是以原点为顶点的非空锥面，而当 $R = \infty$ 时整个 $\Sigma$ 即为锥面。最后，若 $0 \in \Sigma$，由浸入的切平面近似得 $\lim_{\rho\to 0^+} \rho^{-k}A(\rho) = m(0)\,\alpha_k \ge \alpha_k$（$m(0)\ge 1$ 为原点处浸入重数），代入单调性立得式 (5.14)。 $\blacksquare$

> **注 5.11（Weierstrass–Enneper 表示、Bernstein 问题与 Simons 锥）**：
极小曲面理论在二维与高维之间展现出深刻的结构分化：

1. **Weierstrass–Enneper 表示**：在等温（共形）坐标 $z = u + iv$ 下，浸入曲面 $X : \Omega \to {\mathbb{R}}^3$ 极小当且仅当各坐标分量调和（$\Delta X = 0$），即复导数 $\phi = \partial_z X$ 为满足 $\sum_{j=1}^3 \phi_j^2 = 0$ 的全纯向量函数。由此，任意单连通正则极小曲面可由一对全纯/亚纯数据（全纯函数 $f$ 与亚纯 Gauss 映射 $g$，满足 $fg^2$ 全纯且 $f$ 与 $fg^2$ 无公共零点）局部表示为
  
$$
X(z) = \operatorname{Re}\!\int_{z_0}^z
      \Bigl(\frac{1}{2}f(1 - g^2),\; \frac{i}{2}f(1 + g^2),\; fg\Bigr)\,\mathrm{d}\zeta.
$$

  在非单连通域 ${\mathbb{C}}^*$ 上取 $(f, g) = (\zeta^{-2}, \zeta)$ 时，三个分量的实周期均为零，从而直接定义出例 5.9 中的单值悬链面；与之相对，取 $(f, g) = (i\zeta^{-2}, \zeta)$ 时，第三分量微分 $fg\,\mathrm{d}\zeta = i\zeta^{-1}\,\mathrm{d}\zeta$ 绕原点一周的实周期为 $\operatorname{Re}\oint_{|\zeta|=1} i\zeta^{-1}\,\mathrm{d}\zeta = -2\pi \neq 0$，因此积分在 ${\mathbb{C}}^*$ 上是多值的，必须经 $\zeta = e^w$ 提升至万有覆叠 ${\mathbb{C}}$，即在 ${\mathbb{C}}$ 上改取 $(f(w), g(w)) = (i e^{-w}, e^w)$，或限制在单连通割裂区域上，方可给出单值螺旋面。此外，在 ${\mathbb{C}}$ 上取 $(f, g) = (1, \zeta)$ 则给出经典的 Enneper 极小曲面。
2. **Bernstein 定理与 Simons 锥（$n \ge 8$）**：考察定义于全空间 ${\mathbb{R}}^m$ 上的极小超曲面图像 $\Sigma = \{(x, u(x))\} \subset {\mathbb{R}}^{m+1}$，其满足极小曲面方程 $\operatorname{div}\bigl(\nabla u/\sqrt{1+|\nabla u|^2}\bigr) = 0$。**Bernstein 定理**（经 Bernstein、De Giorgi、Almgren 与 Simons 逐维建立）断言：当 $m \le 7$ 时，任何整体极小图像 $u : {\mathbb{R}}^m \to {\mathbb{R}}$ 必为仿射超平面。这一维数临界点的几何根源在于奇异极小锥的存在性：在 ${\mathbb{R}}^n$ 中，面积极小超曲面在 $n \le 7$ 时处处光滑；但当 $n = 8$ 时，七维的**Simons 锥**
  
$$
C \coloneqq \bigl\{(x, y) \in {\mathbb{R}}^4 \times {\mathbb{R}}^4 : |x|^2 = |y|^2\bigr\} \subset {\mathbb{R}}^8
$$

  在原点处奇异，却满足面积稳定性乃至整体面积极小性。由此，当 $n \ge 8$ 时高维面积极小超曲面可出现内奇点，且借助 Simons 锥可构造出 $m \ge 8$ 时 ${\mathbb{R}}^{m+1}$ 中的非线性整体极小图像反例（Bombieri–De Giorgi–Giusti 定理）。

## 5.2 指数映射、Gauss 引理、测地线变分与 Jacobi 场

本节把变分方法应用于连接两点的路径空间，建立指数映射的局部性质、测地线的一二阶变分公式与 Jacobi 场理论，阐明曲率如何决定测地线的局部极小性与共轭聚焦。

### 5.2.1 指数映射、法坐标系与 Gauss 引理

设 $(M^n, g)$ 为 Riemann 流形，$p \in M$。由常微分方程解的存在唯一性与光滑依赖性，对每个充分小的切向量 $v \in T_p M$，存在唯一测地线 $\gamma_v : [0, 1] \to M$ 满足 $\gamma_v(0) = p$，$\dot\gamma_v(0) = v$。记 $\mathcal{E}_p \subset T_p M$ 为使 $\gamma_v(1)$ 有定义的极大星形开邻域，定义**指数映射**（exponential map）

$$
\exp_p : \mathcal{E}_p \longrightarrow M, \qquad \exp_p(v) \coloneqq \gamma_v(1).
$$

由缩放性质 $\gamma_{sv}(t) = \gamma_v(st)$，易得 $(\mathrm{d}\exp_p)_0 = \mathrm{id}_{T_p M}$。由反函数定理，存在 $\varepsilon > 0$ 使 $\exp_p : B_\varepsilon(0) \to U_p = \exp_p(B_\varepsilon(0))$ 为微分同胚。选取 $T_p M$ 的标准正交基 $\{e_1, \dots, e_n\}$，映射 $q = \exp_p(\sum x^i e_i) \mapsto (x^1, \dots, x^n)$ 定义了以 $p$ 为中心的**Riemann 法坐标系**（normal coordinates）。在法坐标原点 $p$ 处，因所有过原点的直线 $t \mapsto t v^i$ 均为测地线，立得

$$
g_{ij}(0) = \delta_{ij}, \qquad \Gamma^k_{ij}(0) = 0, \qquad \partial_k g_{ij}(0) = 0.
$$

> [!IMPORTANT] 引理 5.12（Gauss 引理）
> 设 $v \in \mathcal{E}_p$，$w \in T_v(T_p M) \cong T_p M$。则径向测地线切向量与任意切向量在 $\exp_p$ 下的像保持内积：
>
> $$
> \langle (\mathrm{d}\exp_p)_v(v), (\mathrm{d}\exp_p)_v(w) \rangle_{\exp_p(v)} = \langle v, w \rangle_p. \tag{5.15}
> $$

**证明.** 若 $v = 0$，结论平凡。设 $v \neq 0$，将 $w$ 唯一正交分解为 $w = \lambda v + w_\perp$（$\langle v, w_\perp \rangle_p = 0$）。对径向分量，$(\mathrm{d}\exp_p)_v(v) = \dot\gamma_v(1)$，因测地线恒速，

$$
\langle (\mathrm{d}\exp_p)_v(v), (\mathrm{d}\exp_p)_v(\lambda v) \rangle = \lambda |\dot\gamma_v(1)|^2 = \lambda |v|^2 = \langle v, \lambda v \rangle_p.
$$

对切向分量 $w_\perp \perp v$，在 $T_p M$ 中取曲线 $v(s)$ 位于球面 $\{u \in T_p M : |u| = |v|\}$ 上，满足 $v(0) = v$ 且 $v'(0) = w_\perp$。构造光滑映射 $\alpha(s, t) \coloneqq \exp_p(t v(s))$（$t \in [0, 1]$，$|s|$ 充分小）。记 $T = \partial_t\alpha$，$S = \partial_s\alpha$，则对每个 $s$，曲线 $t \mapsto \alpha(s, t)$ 都是速率恒为 $|v|$ 的测地线，故 $D_t T = 0$ 且 $\langle T, T \rangle \equiv |v|^2$。计算

$$
\frac{\partial}{\partial t}\langle T, S \rangle
= \langle D_t T, S \rangle + \langle T, D_t S \rangle
= 0 + \langle T, D_s T \rangle
= \frac{1}{2}\frac{\partial}{\partial s}|T|^2 = 0,
$$

其中用到了无挠性 $D_t S = D_s T$。因此 $\langle T, S \rangle(0, t)$ 与 $t$ 无关。而在 $t = 0$ 处 $\alpha(s, 0) \equiv p$，故 $S(0, 0) = 0$，从而 $\langle T, S \rangle(0, 1) = \langle T, S \rangle(0, 0) = 0$。注意 $T(0, 1) = (\mathrm{d}\exp_p)_v(v)$，$S(0, 1) = (\mathrm{d}\exp_p)_v(w_\perp)$，于是 $\langle (\mathrm{d}\exp_p)_v(v), (\mathrm{d}\exp_p)_v(w_\perp) \rangle = 0 = \langle v, w_\perp \rangle_p$。线性叠加即证 (5.15)。 $\blacksquare$

由 Gauss 引理立即可得：在法球 $B_\varepsilon(p) = \exp_p(B_\varepsilon(0))$ 内，径向测地线与所有测地球面 $\exp_p(\partial B_r(0))$ 正交，且径向测地线是连接 $p$ 与球内任意点的唯一最短曲线，距离恰为 $\operatorname{dist}(p, \exp_p(v)) = |v|$。

### 5.2.2 能量与弧长泛函的第一、第二变分公式

设 $\Omega_{p,q}$ 为连接 $p$ 与 $q$ 的分段光滑连续路径 $\gamma : [a, b] \to M$ 之空间。定义**弧长泛函** $L(\gamma) \coloneqq \int_a^b |\dot\gamma(t)|\,\mathrm{d} t$ 与**能量泛函** $E(\gamma) \coloneqq \frac{1}{2}\int_a^b |\dot\gamma(t)|^2\,\mathrm{d} t$。由 Cauchy–Schwarz 不等式，

$$
L(\gamma)^2 \le 2(b - a) E(\gamma),
$$

等号成立当且仅当 $|\dot\gamma(t)|$ 几乎处处为常数。故 $E$ 的极小值点恰好是常速参数化的最短测地线。

对 $\gamma \in \Omega_{p,q}$，取带分点 $a = t_0 < t_1 < \dots < t_k = b$ 的分段光滑变分 $\alpha : (-\varepsilon, \varepsilon) \times [a, b] \to M$（$\alpha_0 = \gamma$），变分场 $V(t) = \partial_s \alpha(0, t)$。记节点处左、右切向量跳变为 $\Delta_{t_i}\dot\gamma \coloneqq \dot\gamma(t_i^+) - \dot\gamma(t_i^-)$。若端点固定（$\alpha_s(a) \equiv p$，$\alpha_s(b) \equiv q$，故 $V(a) = V(b) = 0$），称 $\alpha$ 为**真变分**。

> [!IMPORTANT] 定理 5.13（第一变分与第二变分公式（Synge 公式））
> 1. **能量第一变分**：对任意分段光滑变分 $\alpha_s$，有
>
> $$
> \left.\frac{\mathrm{d} E(\alpha_s)}{\mathrm{d} s}\right|_{s=0}
>   = \Big.\langle V, \dot\gamma \rangle\Big|_a^b
>   - \sum_{i=1}^{k-1} \langle V(t_i), \Delta_{t_i}\dot\gamma \rangle
>   - \int_a^b \langle V, D_t\dot\gamma \rangle\,\mathrm{d} t. \tag{5.16}
> $$
>
>   因此 $\gamma \in \Omega_{p,q}$ 是 $E$ 在所有真变分下的临界点，当且仅当 $\gamma$ 处处光滑且为测地线（$D_t\dot\gamma \equiv 0$）。
> 2. **能量第二变分与指标形式**：设 $\gamma : [0, \ell] \to M$ 为光滑测地线，$\alpha(s_1, s_2, t)$ 为其双参数真变分，变分场为 $V = \partial_{s_1}\alpha|_{0}$，$W = \partial_{s_2}\alpha|_{0}$。则对称双线性**指标形式**（index form）$I(V, W) \coloneqq \left.\frac{\partial^2 E}{\partial s_1 \partial s_2}\right|_{(0,0)}$ 给出为
>
> $$
> \begin{aligned}
> I(V, W) &= \int_0^\ell \big(\langle D_t V, D_t W \rangle - \langle R(V, \dot\gamma)\dot\gamma, W \rangle\big)\,\mathrm{d} t \\
>   &= -\sum_{i=1}^{k-1} \langle W(t_i), \Delta_{t_i} D_t V \rangle
>      - \int_0^\ell \langle W, D_t^2 V + R(V, \dot\gamma)\dot\gamma \rangle\,\mathrm{d} t.
> \end{aligned} \tag{5.17}
> $$
> 3. **弧长第二变分**（Synge 公式）：若 $\gamma : [0, \ell] \to M$ 为单位速测地线（$|\dot\gamma| \equiv 1$），$\alpha_s$ 为一般光滑单参数变分（允许端点移动），记 $V^\perp \coloneqq V - \langle V, \dot\gamma \rangle\dot\gamma$，则
>
> $$
> \left.\frac{\mathrm{d}^2 L(\alpha_s)}{\mathrm{d} s^2}\right|_{s=0}
>   = \Big.\langle D_s \partial_s\alpha, \dot\gamma \rangle\Big|_0^\ell
>   + \int_0^\ell \big(|D_t V^\perp|^2 - \langle R(V^\perp, \dot\gamma)\dot\gamma, V^\perp \rangle\big)\,\mathrm{d} t. \tag{5.18}
> $$

**证明.** (1) 在每个光滑子区间 $[t_{i-1}, t_i]$ 上，利用无挠性 $D_s \partial_t\alpha = D_t \partial_s\alpha$ 与度量相容性分部积分：

$$
\begin{aligned}
\left.\frac{\mathrm{d}}{\mathrm{d} s}\right|_{s=0} \frac{1}{2}\int_{t_{i-1}}^{t_i} |\partial_t\alpha|^2\,\mathrm{d} t
&= \int_{t_{i-1}}^{t_i} \langle D_t V, \dot\gamma \rangle\,\mathrm{d} t \\
&= \Big.\langle V, \dot\gamma \rangle\Big|_{t_{i-1}}^{t_i}
   - \int_{t_{i-1}}^{t_i} \langle V, D_t\dot\gamma \rangle\,\mathrm{d} t.
\end{aligned}
$$

对 $i = 1, \dots, k$ 求和即得 (5.16)。若 $\gamma$ 为临界点，先取支集在 $(t_{i-1}, t_i)$ 内的隆起函数乘以 $D_t\dot\gamma$ 得每段上 $D_t\dot\gamma \equiv 0$；再取 $V(t_i) = \Delta_{t_i}\dot\gamma$ 得 $\Delta_{t_i}\dot\gamma = 0$，由测地线 ODE 唯一性即知 $\gamma$ 整体光滑。

(2) 对 (5.16) 中 $\partial_{s_2} E$ 的形式（端点固定，边界项为零）再关于 $s_1$ 求导，并在 $s_1 = s_2 = 0$ 处代入测地线条件 $D_t\dot\gamma = 0$ 与 $\Delta_{t_i}\dot\gamma = 0$：

$$
I(V, W) = -\sum_{i=1}^{k-1} \langle W(t_i), D_{s_1}(\Delta_{t_i}\partial_t\alpha)|_0 \rangle
          - \int_0^\ell \langle W, D_{s_1} D_t \partial_t\alpha|_0 \rangle\,\mathrm{d} t.
$$

利用 $D_{s_1}\partial_t\alpha = D_t\partial_{s_1}\alpha$ 得 $D_{s_1}(\Delta_{t_i}\partial_t\alpha)|_0 = \Delta_{t_i} D_t V$，并利用曲率定义交换二阶导数：

$$
D_{s_1} D_t \partial_t\alpha = D_t D_{s_1}\partial_t\alpha + R(\partial_{s_1}\alpha, \partial_t\alpha)\partial_t\alpha = D_t^2 V + R(V, \dot\gamma)\dot\gamma
$$

（在 $s_1=s_2=0$ 处）。代入即得 (5.17) 第二行；逐段分部积分并合并跳变项即得第一行。

(3) 对 $L(\alpha_s) = \int_0^\ell |\partial_t\alpha|\,\mathrm{d} t$ 求二阶导并在 $s=0$ 处使用 $|\dot\gamma| = 1$ 及 $D_t\dot\gamma = 0$：

$$
\left.\partial_s^2 |\partial_t\alpha|\right|_0
= \langle D_s D_t V, \dot\gamma \rangle + |D_t V|^2 - \langle D_t V, \dot\gamma \rangle^2.
$$

由 $|D_t V|^2 - \langle D_t V, \dot\gamma \rangle^2 = |D_t V^\perp|^2$ 以及

$$
\langle D_s D_t V, \dot\gamma \rangle = \langle D_t D_s \partial_s\alpha + R(V, \dot\gamma)V, \dot\gamma \rangle = \frac{\mathrm{d}}{\mathrm{d} t}\langle D_s\partial_s\alpha, \dot\gamma \rangle - \langle R(V^\perp, \dot\gamma)\dot\gamma, V^\perp \rangle
$$

（注意 $R(\dot\gamma, \dot\gamma) = 0$），在 $[0, \ell]$ 上积分即证 (5.18)。 $\blacksquare$

弧长第二变分公式 (5.18) 立即给出第一条由严格正截面曲率锁定流形全局拓扑的经典定理。

> [!IMPORTANT] 定理 5.14（Synge 拓扑定理）
> 设 $(M^n, g)$ 为紧致连通 Riemann 流形，且截面曲率处处严格为正（$K > 0$）。则：
>
> 1. 若 $n$ 为偶数且 $M$ 可定向，则 $M$ 单连通（$\pi_1(M) = 0$）；
> 2. 若 $n$ 为奇数，则 $M$ 必可定向。

**证明.** (1) 反设 $\pi_1(M) \neq 0$。因 $M$ 紧致，任一非平凡自由同伦闭环类中必存在一条极小化弧长的单位速闭测地线 $\gamma : [0, \ell] \to M$（$\gamma(0) = \gamma(\ell) = p$，$\dot\gamma(0) = \dot\gamma(\ell)$）。考察沿 $\gamma$ 一周的平行移动 $P_\gamma : T_p M \to T_p M$。由于 $P_\gamma \dot\gamma(0) = \dot\gamma(0)$ 且 $M$ 可定向，$P_\gamma$ 限制在法空间 $W \coloneqq \dot\gamma(0)^\perp$ 上诱导保定向正交变换 $P_\gamma|_W \in \mathrm{SO}(n - 1)$。因 $n - 1$ 为**奇数**，任意 $\mathrm{SO}(n-1)$ 矩阵必有特征值 $+1$，故存在单位向量 $v_0 \in W$ 使 $P_\gamma v_0 = v_0$。将 $v_0$ 沿 $\gamma$ 平行移动，得到光滑周期法向平行场 $V(t)$（$V(0) = V(\ell)$，$D_t V \equiv 0$，$|V| \equiv 1$）。构造闭曲线变分 $\alpha_s(t) \coloneqq \exp_{\gamma(t)}(s V(t))$，则边界项因周期性抵消，且 $D_s\partial_s\alpha = 0$。代入 Synge 公式 (5.18) 得

$$
\left.\frac{\mathrm{d}^2 L(\alpha_s)}{\mathrm{d} s^2}\right|_{s=0}
  = -\int_0^\ell \langle R(V, \dot\gamma)\dot\gamma, V \rangle\,\mathrm{d} t
  = -\int_0^\ell K(V, \dot\gamma)\,\mathrm{d} t < 0.
$$

于是存在比 $\gamma$ 严格更短的同伦闭曲线，与 $\gamma$ 的极小性矛盾。

(2) 反设 $n$ 为奇数而 $M$ 不可定向。在所有反转定向的闭环中取极小化弧长的单位速闭测地线 $\gamma$。此时 $P_\gamma|_W \in \mathrm{O}(n-1)\setminus\mathrm{SO}(n-1)$ 的行列式为 $-1$；因 $n-1$ 为偶数且非实特征值成共轭对（乘积为正），实特征值 $\pm 1$ 之积必为 $-1$，故 $+1$ 必为特征值。同样取对应单位特征向量 $v_0$ 作平行变分，由上述计算立得矛盾。 $\blacksquare$

由 Synge 定理立即可见：偶维可定向非单连通闭流形（如 $T^2$、$S^1 \times S^3$）与奇维不可定向闭流形（如 ${\mathbb{RP}}^2 \times S^1$）均不可能承载任何处处 $K > 0$ 的 Riemann 度规。

### 5.2.3 Jacobi 场、共轭点与局部极小性的丧失

> [!NOTE] 定义 5.15（Jacobi 场与共轭点）
> 沿测地线 $\gamma : [0, \ell] \to M$ 的光滑向量场 $J$ 称为**Jacobi 场**（Jacobi field），若它满足二阶线性常微分方程（**Jacobi 方程**）：
>
> $$
> D_t^2 J + R(J, \dot\gamma)\dot\gamma = 0. \tag{5.19}
> $$
>
> 若存在非零 Jacobi 场 $J$ 沿 $\gamma$ 满足 $J(0) = 0$ 且 $J(t_1) = 0$（$t_1 \in (0, \ell]$），称 $q_1 = \gamma(t_1)$ 是 $p = \gamma(0)$ 沿 $\gamma$ 的**共轭点**（conjugate point）。

沿单位速测地线 $\gamma$ 取平行标准正交标架 $\{E_1, \dots, E_n\}$（$E_n = \dot\gamma$），写 $J(t) = \sum_{i=1}^n j_i(t) E_i(t)$，则 (5.19) 化为 $n$ 维二阶线性 ODE 组，故 Jacobi 场空间维数为 $2n$，且由初值 $(J(0), D_t J(0))$ 唯一决定。特别地，切向分量 $j_n(t)$ 满足 $j_n'' = 0$，产生两个平凡解 $\dot\gamma$ 与 $t\dot\gamma$。若 $\alpha_s(t)$ 是测地线变分（每条 $\alpha_s$ 皆为测地线），则对 $D_t\partial_t\alpha \equiv 0$ 求 $D_s$ 导数即知 $J = \partial_s\alpha|_0$ 必满足 Jacobi 方程；反之，任一沿 $\gamma$ 的 Jacobi 场都是某个测地线变分的变分场。进一步，对于径向变分 $\alpha_s(t) = \exp_p(t(v + s w))$，对应的 Jacobi 场 $J(t) = (\mathrm{d}\exp_p)_{tv}(tw)$ 满足 $J(0) = 0$ 与 $D_t J(0) = w$，故得核心判据：$\gamma(t_1) = \exp_p(t_1 v)$ 为 $p$ 沿 $\gamma$ 的共轭点，当且仅当 $t_1 v$ 是 $\exp_p$ 的临界点（即 $(\mathrm{d}\exp_p)_{t_1 v}$ 退化）。

> [!IMPORTANT] 定理 5.16（测地线越过首个共轭点即丧失局部极小性）
> 设 $\gamma : [0, \ell] \to M$ 是连接 $p = \gamma(0)$ 与 $q = \gamma(\ell)$ 的测地线。若存在 $t_1 \in (0, \ell)$ 使 $\gamma(t_1)$ 与 $p$ 沿 $\gamma$ 共轭，则存在真变分场 $U$ 使 $I(U, U) < 0$；特别地，$\gamma$ 在 $\Omega_{p,q}$ 中不再是局部极小测地线。

**证明.** 由共轭点定义，存在非零 Jacobi 场 $J$ 沿 $\gamma|_{[0, t_1]}$ 满足 $J(0) = 0$ 且 $J(t_1) = 0$。由二阶线性 ODE 唯一性，必有 $v_1 \coloneqq D_t J(t_1^-) \neq 0$（否则 $J(t_1) = D_t J(t_1^-) = 0$ 迫使 $J \equiv 0$）。定义沿 $[0, \ell]$ 的分段光滑真变分场：

$$
V(t) \coloneqq \begin{cases}
J(t), & t \in [0, t_1], \\
0, & t \in [t_1, \ell].
\end{cases}
$$

代入指标形式第二式 (5.17)，因 $V$ 在 $(0, t_1)$ 与 $(t_1, \ell)$ 上均满足 Jacobi 方程且 $V(t_1) = 0$，故 $I(V, V) = 0$。现在选取沿 $\gamma$ 的光滑真变分场 $W$（$W(0) = W(\ell) = 0$），满足 $W(t_1) = -v_1$。注意 $\Delta_{t_1} D_t V = 0 - D_t J(t_1^-) = -v_1$，再由 (5.17) 得

$$
I(V, W) = -\langle W(t_1), \Delta_{t_1} D_t V \rangle - 0 = -\langle -v_1, -v_1 \rangle = -|v_1|^2 < 0.
$$

对任意 $\varepsilon > 0$，令 $U_\varepsilon \coloneqq V + \varepsilon W$，则

$$
I(U_\varepsilon, U_\varepsilon) = I(V, V) + 2\varepsilon I(V, W) + \varepsilon^2 I(W, W)
= -2\varepsilon |v_1|^2 + \varepsilon^2 I(W, W).
$$

取 $\varepsilon > 0$ 充分小即有 $I(U_\varepsilon, U_\varepsilon) < 0$。构造以 $U_\varepsilon$ 为变分场的真变分 $\alpha_s$，由 $\left.\frac{\mathrm{d} E}{\mathrm{d} s}\right|_0 = 0$ 与 $\left.\frac{\mathrm{d}^2 E}{\mathrm{d} s^2}\right|_0 = I(U_\varepsilon, U_\varepsilon) < 0$ 知对充分小 $s \neq 0$ 有 $E(\alpha_s) < E(\gamma)$，结合 Cauchy–Schwarz 不等式立得 $L(\alpha_s) < L(\gamma)$。 $\blacksquare$

在单位球面 $S^2$ 上，从北极出发沿大圆经线，正交 Jacobi 方程化为 $j''(t) + j(t) = 0$，解为 $j(t) = \sin t$，首个正零点为 $t_1 = \pi$（南极）。越过南极的大圆弧长度大于 $\pi$，正如定理 5.16 所断言，可在侧向扰动变短。

> [!WARNING] 易错警示：割点与共轭点并不等同
> 单位速测地线从起点出发保持极小的最长时间称为**割时**，有限割时对应的终点称为**割点**（cut point）。割时可严格早于首个共轭时刻。最简反例是圆周 $S^1$ 或平坦环面 $T^2$（$K \equiv 0$）：它们处处没有共轭点（$j(t) = t$ 无正零点），但由紧致性每条测地线都在有限时刻遇到割点：圆周 $S^1$ 上行进半周即与反向测地线相遇；平坦环面 $[0,1]^2/{\mathbb{Z}}^2$ 上沿水平方向行进至 $t = 1/2$ 时与另一条等长最短测地线相遇，再延长即不再极小。另一典范例是维数 $n \ge 2$ 的实射影空间 ${\mathbb{RP}}^n = S^n/\{\pm 1\}$：每条单位速测地线的首个共轭时刻为 $\pi$，此时已回到起点，而割时仅为 $\pi/2$；相比之下，一维情形 ${\mathbb{RP}}^1 \cong S^1$ 是周长为 $\pi$ 的平坦圆周，处处无共轭点，割点距离同样为 $\pi/2$。一般地，在完备 Riemann 流形上，设单位速测地线 $\gamma$ 在 $[0, t_0]$ 上保持极小并实现距离 $d_g(\gamma(0), \gamma(t_0)) = t_0$，则点 $\gamma(t_0)$ 为割点当且仅当以下两者至少其一发生：(1) $\gamma(t_0)$ 是 $\gamma(0)$ 沿 $\gamma$ 的首个共轭点；或 (2) 存在另一条不同的极小测地线连接 $\gamma(0)$ 与 $\gamma(t_0)$。缺少“$\gamma|_{[0, t_0]}$ 为极小测地线”的前提时，上述充分性并不成立——正如在 $n \ge 2$ 的 ${\mathbb{RP}}^n$ 中，$\gamma(\pi)$ 虽为首个共轭点，但测地线越过 $t = \pi/2$ 即失去极小性，故 $\gamma(\pi)$ 并非割点。

## 5.3 Hopf–Rinow 完备性、Bonnet–Myers 与 Bishop–Gromov

借助测地变分与 Jacobi 场，本节证明 Riemann 几何的三座经典整体定理：Hopf–Rinow 完备性定理、Bonnet–Myers 直径与基本群定理，以及 Bishop–Gromov 相对体积比较定理。

### 5.3.1 Hopf–Rinow 定理

在连通 Riemann 流形 $(M, g)$ 上，定义两点间距离 $d_g(p, q) \coloneqq \inf\{L(\gamma) : \gamma \in \Omega_{p,q}\}$。由法球内径向测地线的极小性易证 $(M, d_g)$ 是与流形拓扑一致的度量空间。称 $(M, g)$ **测地完备**，若每条测地线都可延拓至整个实轴 ${\mathbb{R}}$（等价于对每点 $p \in M$，$\exp_p$ 定义在整个 $T_p M$ 上）。

> [!IMPORTANT] 定理 5.17（Hopf–Rinow 定理）
> 设 $(M, g)$ 为连通 Riemann 流形。以下四个命题等价：
>
> 1. 度量空间 $(M, d_g)$ 完备；
> 2. $(M, g)$ 测地完备；
> 3. 存在某一点 $p \in M$ 使 $\exp_p$ 在整个切空间 $T_p M$ 上有定义；
> 4. $(M, d_g)$ 中每个有界闭集均紧致。
>
> 此外，若上述条件之一成立，则对任意 $p, q \in M$，存在极小测地线 $\gamma$ 连接 $p$ 与 $q$ 使得 $L(\gamma) = d_g(p, q)$。

**证明.** (1) $\Rightarrow$ (2)：设 $\gamma : [0, b) \to M$ 为单位速极大测地线且 $b < \infty$。对任意单调递增趋于 $b$ 的序列 $t_k \uparrow b$，有 $d_g(\gamma(t_k), \gamma(t_m)) \le |t_k - t_m|$，故 $\{\gamma(t_k)\}$ 为 Cauchy 列。由度量完备性，$\gamma(t_k) \to x_0 \in M$。取 $x_0$ 的一致法邻域 $W$（存在 $\delta > 0$ 使对任意 $y \in W$，$\exp_y$ 在 $B_\delta(0)$ 上有定义）。当 $k$ 充分大时 $\gamma(t_k) \in W$ 且 $b - t_k < \delta/2$，于是沿 $\gamma(t_k)$ 处切向量作指数映射即可将 $\gamma$ 光滑延拓越过 $b$，矛盾。故 $b = \infty$。

(2) $\Rightarrow$ (3) 平凡。下证关键命题：(3) $\Rightarrow$ **从 $p$ 出发可由极小测地线连接任意 $q \in M$**。设 $r = d_g(p, q) > 0$。取充分小 $\delta \in (0, r)$ 使 $S_\delta \coloneqq \exp_p(\partial B_\delta(0))$ 为 $p$ 的光滑测地球面。由紧致性，连续函数 $x \mapsto d_g(x, q)$ 在 $S_\delta$ 上于某点 $x_0 = \exp_p(\delta v)$（$|v|=1$）取最小值。因每条连接 $p$ 与 $q$ 的路径必与 $S_\delta$ 相交，由三角不等式得

$$
\delta + d_g(x_0, q) = d_g(p, q) = r, \qquad \text{即 } d_g(x_0, q) = r - \delta.
$$

考虑单位速测地线 $\gamma(t) = \exp_p(tv)$（由 (3) 对一切 $t \in {\mathbb{R}}$ 有定义），置闭集

$$
A \coloneqq \{t \in [0, r] : d_g(\gamma(t), q) = r - t\}.
$$

因 $\delta \in A$，故 $A$ 非空；令 $t_0 \coloneqq \sup A \in [\delta, r]$。由连续性 $t_0 \in A$。若 $t_0 < r$，则在 $\gamma(t_0)$ 周围取充分小的测地球面 $S_{\delta'}(\gamma(t_0))$（$0 < \delta' < r - t_0$），同理存在 $x_1 \in S_{\delta'}(\gamma(t_0))$ 使

$$
\delta' + d_g(x_1, q) = d_g(\gamma(t_0), q) = r - t_0.
$$

于是 $d_g(p, x_1) \ge d_g(p, q) - d_g(x_1, q) = t_0 + \delta'$。另一方面，先沿 $\gamma|_{[0, t_0]}$ 从 $p$ 到 $\gamma(t_0)$，再沿径向测地线从 $\gamma(t_0)$ 到 $x_1$ 的分段曲线总长为 $t_0 + \delta'$，故必为连接 $p$ 与 $x_1$ 的最短路径。由第一变分定理 5.13(1)，它在 $\gamma(t_0)$ 处无折角，因而正是 $\gamma$ 的延拓，即 $x_1 = \gamma(t_0 + \delta')$。于是 $t_0 + \delta' \in A$，与 $t_0 = \sup A$ 矛盾。故 $t_0 = r$，从而 $\gamma(r) = q$ 且 $L(\gamma|_{[0,r]}) = r = d_g(p, q)$。

(3) $\Rightarrow$ (4)：设 $K \subset M$ 为有界闭集，则存在 $R > 0$ 使 $K \subset \overline{B_R(p)}$。由上一步，对任意 $q \in K$ 均存在单位向量 $v$ 与 $t \le R$ 使 $q = \exp_p(tv)$，故 $K$ 是紧集 $\exp_p(\overline{B_R(0)})$ 的闭子集，从而紧致。

(4) $\Rightarrow$ (1)：$(M, d_g)$ 中任一 Cauchy 列均有界，其闭包为有界闭集因而紧致，故存在收敛子列，从而整个 Cauchy 列收敛。最后，若 (1)–(4) 成立，则 (3) 对每点 $p \in M$ 成立，故任意两点均由极小测地线连接。 $\blacksquare$

结合 Hopf–Rinow 定理与无共轭点性质，我们立即得到非正截面曲率流形的奠基性拓扑定理（其纯度量推广将在第 7 章以 $\mathrm{CAT}(0)$ 空间的形式重现）。

> [!IMPORTANT] 定理 5.18（光滑 Cartan–Hadamard 定理）
> 设 $(M^n, g)$ 为完备连通 Riemann 流形，且截面曲率处处非正（$K \le 0$）。则对每一点 $p \in M$，指数映射 $\exp_p : T_p M \to M$ 是光滑覆叠映射。特别地，若 $M$ 单连通，则 $\exp_p : T_p M \xrightarrow{\sim} M$ 是整体微分同胚，从而 $M \cong {\mathbb{R}}^n$ 可缩，且任意两点间由唯一测地线相连。

**证明.** **第一步（无共轭点与局部微分同胚）**：由定理 5.17，$\exp_p$ 定义在整个 $T_p M$ 上。任取过 $p$ 的测地线 $\gamma$ 及满足 $J(0) = 0$ 的 Jacobi 场 $J$。利用 Jacobi 方程 (5.19) 与 $K \le 0$，计算

$$
\frac{\mathrm{d}^2}{\mathrm{d} t^2}\Bigl(\frac{1}{2}|J(t)|^2\Bigr)
  = |D_t J|^2 + \langle D_t^2 J, J \rangle
  = |D_t J|^2 - \langle R(J, \dot\gamma)\dot\gamma, J \rangle \ge 0.
$$

函数 $h(t) \coloneqq \frac{1}{2}|J(t)|^2 \ge 0$ 为凸函数，且满足 $h(0) = 0$ 与 $h'(0) = \langle J(0), D_t J(0) \rangle = 0$。若存在 $t_1 > 0$ 使 $J(t_1) = 0$，则 $h(t_1) = 0$ 迫使 $h \equiv 0$ 于 $[0, t_1]$，从而 $J \equiv 0$。故 $M$ 处处无共轭点，即 $(\mathrm{d}\exp_p)_v$ 在一切 $v \in T_p M$ 处均非退化，因此 $\exp_p : T_p M \to M$ 是局部微分同胚。

**第二步（拉回完备性与局部等距覆叠）**：在 $T_p M$ 上赋予拉回度规 $\tilde g \coloneqq (\exp_p)^* g$，则 $F \coloneqq \exp_p : (T_p M, \tilde g) \to (M, g)$ 为局部等距。每条过原点的射线 $t \mapsto tv$ 经 $F$ 映为 $M$ 中测地线，故亦为 $(T_p M, \tilde g)$ 中定义于全 ${\mathbb{R}}$ 上的测地线；于是 $(T_p M, \tilde g)$ 在原点处的指数映射 $\widetilde{\exp}_0$ 定义于整个切空间，由定理 5.17(3)$\Rightarrow$(2) 知 $(T_p M, \tilde g)$ 测地完备。

下证任意从完备连通流形 $(\tilde M, \tilde g)$ 到连通流形 $(M, g)$ 的局部等距 $F$ 必为覆叠映射。首先 $F$ 满射（像集开，且若 $F(\tilde q_k) \to q$，取 $q$ 的法球 $B_\varepsilon(q)$，对落入 $B_{\varepsilon/2}(q)$ 的 $F(\tilde q_k)$ 沿径向测地线反方向在完备 $\tilde M$ 中提升射击即命中 $F^{-1}(q)$）。再对任意 $q \in M$ 取法球 $B_\varepsilon(q) = \exp_q(B_\varepsilon(0))$。对每个 $\tilde q \in F^{-1}(q)$，记 $\tilde U_{\tilde q} \coloneqq \widetilde{\exp}_{\tilde q}(B_\varepsilon(0))$。由局部等距自然性 $F \circ \widetilde{\exp}_{\tilde q} = \exp_q \circ \mathrm{d} F_{\tilde q}$，知 $F|_{\tilde U_{\tilde q}} : \tilde U_{\tilde q} \to B_\varepsilon(q)$ 为微分同胚。对不同 $\tilde q_1, \tilde q_2 \in F^{-1}(q)$，$\tilde U_{\tilde q_1} \cap \tilde U_{\tilde q_2} = \emptyset$（否则取交点 $\tilde x$，将 $F(\tilde x)$ 至 $q$ 的唯一径向测地线从 $\tilde x$ 提升，由测地线唯一性必同时抵达 $\tilde q_1$ 与 $\tilde q_2$）；且对任意 $\tilde x \in F^{-1}(B_\varepsilon(q))$，将 $F(\tilde x)$ 到 $q$ 的长度 $<\varepsilon$ 的径向测地线从 $\tilde x$ 提升至终点 $\tilde q \in F^{-1}(q)$，即知 $\tilde x \in \tilde U_{\tilde q}$。故 $F^{-1}(B_\varepsilon(q)) = \bigsqcup_{\tilde q \in F^{-1}(q)} \tilde U_{\tilde q}$ 均匀覆盖，即 $\exp_p$ 是覆叠映射。若 $M$ 单连通，连通覆叠映射必为整体微分同胚。 $\blacksquare$

### 5.3.2 Bonnet–Myers 定理

> [!IMPORTANT] 定理 5.19（Bonnet–Myers 定理）
> 设 $(M^n, g)$（$n \ge 2$）为完备连通 Riemann 流形。若存在常数 $k > 0$ 使对一切切向量 $X \in TM$ 成立
>
> $$
> \operatorname{Ric}(X, X) \ge (n - 1)k |X|^2,
> $$
>
> 则 $M$ 的直径满足
>
> $$
> \operatorname{diam}(M) \coloneqq \sup_{p, q \in M} d_g(p, q) \le \frac{\pi}{\sqrt{k}}. \tag{5.20}
> $$
>
> 特别地，$M$ 紧致，且其基本群 $\pi_1(M)$ 为有限群。

**证明.** 设 $p, q \in M$ 为任意两点，$\ell \coloneqq d_g(p, q)$。由 Hopf–Rinow 定理 5.17，存在连接 $p$ 与 $q$ 的单位速极小测地线 $\gamma : [0, \ell] \to M$。因 $\gamma$ 极小，对一切分段光滑真变分场 $V$ 均有指标形式 $I(V, V) \ge 0$。

沿 $\gamma$ 选取平行标准正交标架 $\{E_1, \dots, E_{n-1}, \dot\gamma\}$，对每个 $i = 1, \dots, n - 1$ 定义测试变分场 $W_i(t) \coloneqq \sin\!\big(\frac{\pi t}{\ell}\big) E_i(t)$。显然 $W_i(0) = W_i(\ell) = 0$，且 $D_t^2 W_i = -\frac{\pi^2}{\ell^2} W_i$。代入指标形式 (5.17) 并对 $i = 1, \dots, n - 1$ 求和：

$$
\begin{aligned}
0 \le \sum_{i=1}^{n-1} I(W_i, W_i)
&= \sum_{i=1}^{n-1} \int_0^\ell \sin^2\!\left(\frac{\pi t}{\ell}\right)
   \left(\frac{\pi^2}{\ell^2} - \langle R(E_i, \dot\gamma)\dot\gamma, E_i \rangle\right)\mathrm{d} t \\
&= \int_0^\ell \sin^2\!\left(\frac{\pi t}{\ell}\right)
   \left(\frac{(n - 1)\pi^2}{\ell^2} - \operatorname{Ric}(\dot\gamma, \dot\gamma)\right)\mathrm{d} t \\
&\le (n - 1)\left(\frac{\pi^2}{\ell^2} - k\right) \int_0^\ell \sin^2\!\left(\frac{\pi t}{\ell}\right)\mathrm{d} t.
\end{aligned}
$$

因为 $n \ge 2$ 且 $\int_0^\ell \sin^2(\frac{\pi t}{\ell})\,\mathrm{d} t = \frac{\ell}{2} > 0$，必有 $\frac{\pi^2}{\ell^2} - k \ge 0$，即 $\ell \le \frac{\pi}{\sqrt{k}}$。由 $p, q$ 任意性得 $\operatorname{diam}(M) \le \frac{\pi}{\sqrt{k}}$。因 $M$ 有界闭，由 Hopf–Rinow 定理即知 $M$ 紧致。

最后，考虑万有覆叠空间 $\pi : \tilde M \to M$ 并赋予拉回度规 $\tilde g = \pi^* g$。因局部等距且任何测地线均可提升，$(\tilde M, \tilde g)$ 亦为完备连通流形，且满足相同的 Ricci 曲率下界 $\widetilde{\operatorname{Ric}} \ge (n - 1)k\tilde g$。再应用已证结论得 $\tilde M$ 紧致。覆叠纤维 $\pi^{-1}(p)$ 是紧空间 $\tilde M$ 的离散闭子集，故必有限，从而 $|\pi_1(M)| = |\pi^{-1}(p)| < \infty$。 $\blacksquare$

注意 Bonnet–Myers 界是精确的：对单位球面 $S^n$，$k = 1$ 且 $\operatorname{diam}(S^n) = \pi$ 恰好取等（Cheng 最大直径定理进一步表明等号成立当且仅当 $M$ 等距于常曲率球面）；而平坦环面 $T^2$ 有 $\pi_1(T^2) = {\mathbb{Z}}^2$ 无限，故由定理 5.19 立即可断定 $T^2$ 上不存在任何处处 $\operatorname{Ric} > 0$ 的 Riemann 度规（$T^2$ 紧致，逐点 $\operatorname{Ric} > 0$ 蕴含一致下界 $\operatorname{Ric} \ge (n-1)k\,g$，$k > 0$）。

### 5.3.3 Bishop–Gromov 相对体积比较定理

Bonnet–Myers 揭示了正 Ricci 曲率对直径的刚性约束；进一步地，任意 Ricci 曲率下界 $\operatorname{Ric} \ge (n-1)k g$（$k \in {\mathbb{R}}$ 可正、可零、可负）均严格控制测地球体积的相对增长速率。记常曲率 $k$ 模型空间 $M_k^n$ 的标准正弦函数为

$$
\operatorname{sn}_k(r) \coloneqq \begin{cases}
\dfrac{\sin(\sqrt{k}\, r)}{\sqrt{k}}, & k > 0, \\[6pt]
r, & k = 0, \\[4pt]
\dfrac{\sinh(\sqrt{-k}\, r)}{\sqrt{-k}}, & k < 0,
\end{cases}
$$

则 $M_k^n$ 中半径为 $r$ 的测地球体积为 $\operatorname{Vol}(B_k(r)) = \omega_{n-1}\int_0^r \operatorname{sn}_k(s)^{n-1}\,\mathrm{d} s$（$k > 0$ 时适用于 $0 < r \le \pi/\sqrt{k}$；若 $r > \pi/\sqrt{k}$ 则 $B_k(r) = M_k^n$，体积恒为 $\operatorname{Vol}(M_k^n)$），其中 $\omega_{n-1} = \operatorname{Area}(S^{n-1}) = \frac{2\pi^{n/2}}{\Gamma(n/2)}$。

> [!IMPORTANT] 定理 5.20（Bishop–Gromov 相对体积比较定理）
> 设 $(M^n, g)$（$n \ge 2$）为完备 Riemann 流形，满足 $\operatorname{Ric} \ge (n - 1)k g$（$k \in {\mathbb{R}}$）。则对任意 $p \in M$，相对体积比函数
>
> $$
> r \longmapsto \frac{\operatorname{Vol}(B_p(r))}{\operatorname{Vol}(B_k(r))} \tag{5.21}
> $$
>
> 在 $(0, \infty)$ 上单调不增（若 $k > 0$，区间为 $(0, \pi/\sqrt{k}]$），且当 $r \to 0^+$ 时趋于 $1$。特别地，对一切 $r > 0$ 有绝对比较 $\operatorname{Vol}(B_p(r)) \le \operatorname{Vol}(B_k(r))$。

**证明骨架（基于矩阵 Riccati 方程与极坐标积分）.** 在 $T_p M$ 中取单位球面 $S^{n-1} \subset T_p M$。对每个方向 $\theta \in S^{n-1}$，记 $c(\theta) \in (0, \infty]$ 为射线 $\gamma_\theta(r) = \exp_p(r\theta)$ 到达割点的时间。去掉原点的星形域 $\mathcal{D}_p = \{r\theta : 0 < r < c(\theta)\}$ 通过 $\exp_p$ 微分同胚于 $M \setminus (\{p\} \cup \mathrm{Cut}(p))$，且割迹 $\mathrm{Cut}(p)$ 测度为零。在极坐标 $(r, \theta)$ 下，由 Gauss 引理度规裂解为 $g = \mathrm{d} r^2 + g_r$，体积元记作 $\mathrm{d} V_g = \mathcal{A}(r, \theta)\,\mathrm{d} r\,\mathrm{d}\theta$（若 $r \ge c(\theta)$ 则约定 $\mathcal{A}(r, \theta) \coloneqq 0$）。

**第一步：矩阵 Jacobi 方程与 Riccati 不等式。**固定 $\theta \in S^{n-1}$，沿 $\gamma_\theta$ 取平行标准正交标架 $\{E_1, \dots, E_{n-1}, \dot\gamma_\theta\}$。令 $J_i(r) = (\mathrm{d}\exp_p)_{r\theta}(r E_i)$（$i = 1, \dots, n-1$），它们是满足 $J_i(0) = 0$，$D_r J_i(0) = E_i$ 的正交 Jacobi 场。定义 $(n-1) \times (n-1)$ 矩阵 $A(r)$ 使 $J_j(r) = \sum_{i} A_{ij}(r) E_i(r)$，则 $\mathcal{A}(r, \theta) = \det A(r) > 0$（对 $r \in (0, c(\theta))$），且 $A(r)$ 满足矩阵 Jacobi 方程

$$
A''(r) + \mathcal{R}(r) A(r) = 0, \qquad A(0) = 0,\quad A'(0) = I,
$$

其中 $\mathcal{R}_{ij}(r) = \langle R(E_j, \dot\gamma_\theta)\dot\gamma_\theta, E_i \rangle$ 为对称矩阵，其迹 $\operatorname{tr} \mathcal{R}(r) = \operatorname{Ric}(\dot\gamma_\theta, \dot\gamma_\theta)$。

取指向球心的单位法向，测地球面的形状算子为 $U(r) \coloneqq A'(r) A(r)^{-1}$。因为 $(A^\top A' - (A')^\top A)' = A^\top A'' - (A'')^\top A = -A^\top \mathcal{R} A + A^\top \mathcal{R}^\top A = 0$ 且初值为零，故 $U(r)$ 为对称矩阵。对 $U$ 求导得**矩阵 Riccati 方程**：

$$
U'(r) + U(r)^2 + \mathcal{R}(r) = 0.
$$

取迹，令 $m(r) \coloneqq \operatorname{tr} U(r) = \frac{\partial_r \mathcal{A}(r, \theta)}{\mathcal{A}(r, \theta)}$（测地球面的平均曲率）。由 Cauchy–Schwarz 不等式 $\operatorname{tr}(U^2) \ge \frac{1}{n-1}(\operatorname{tr} U)^2$ 及曲率假设 $\operatorname{tr}\mathcal{R} \ge (n-1)k$，得标量 Riccati 微分不等式：

$$
m'(r) + \frac{m(r)^2}{n - 1} + (n - 1)k \le 0. \tag{5.22}
$$

**第二步：面积元比的单调性。**在模型空间 $M_k^n$ 中，对应的测地球面平均曲率 $m_k(r) \coloneqq (n-1)\frac{\operatorname{sn}_k'(r)}{\operatorname{sn}_k(r)}$ 严格满足等式 $m_k' + \frac{m_k^2}{n-1} + (n-1)k = 0$。令 $f(r) \coloneqq \mathcal{A}(r, \theta)^{1/(n-1)}$，则 $f'/f = \frac{m}{n-1}$，不等式 (5.22) 化为

$$
f''(r) + k f(r) \le 0, \qquad f(0) = 0,\quad f'(0) = 1.
$$

结合 $\operatorname{sn}_k'' + k\operatorname{sn}_k = 0$，Wronski 行列式满足

$$
\frac{\mathrm{d}}{\mathrm{d} r}\big(f'(r)\operatorname{sn}_k(r) - f(r)\operatorname{sn}_k'(r)\big)
= (f'' + k f)\operatorname{sn}_k \le 0,
$$

且在 $r = 0$ 处值为 $0$，故对一切 $r \in (0, c(\theta))$ 有 $\frac{\mathrm{d}}{\mathrm{d} r}\!\left(\frac{f(r)}{\operatorname{sn}_k(r)}\right) \le 0$。两边取 $n-1$ 次幂知 $\frac{\mathcal{A}(r, \theta)}{\operatorname{sn}_k(r)^{n-1}}$ 在 $(0, c(\theta))$ 上单调不增；由于在 $r \ge c(\theta)$ 处 $\mathcal{A}(r, \theta) = 0$（且 $k > 0$ 时由 Bonnet–Myers 定理知 $c(\theta) \le \pi/\sqrt{k}$，从而 $\operatorname{sn}_k > 0$），该比值在 $k \le 0$ 时于 $(0, \infty)$、在 $k > 0$ 时于 $(0, \pi/\sqrt{k})$ 上仍保持单调不增。

**第三步：积分传递单调性。**对 $\theta \in S^{n-1}$ 积分，得球面面积比 $\phi(r) / \psi(r)$ 单调不增，其中 $\phi(r) \coloneqq \int_{S^{n-1}} \mathcal{A}(r, \theta)\,\mathrm{d}\theta$，$\psi(r) \coloneqq \omega_{n-1}\operatorname{sn}_k(r)^{n-1}$。最后验证一般微积分引理：若非负可积函数满足 $\phi/\psi$ 单调不增，则对 $0 < r_1 < r_2$ 有

$$
\frac{\int_0^{r_1} \phi}{\int_0^{r_1} \psi} - \frac{\int_{r_1}^{r_2} \phi}{\int_{r_1}^{r_2} \psi}
\ge \frac{\phi(r_1)}{\psi(r_1)} - \frac{\phi(r_1)}{\psi(r_1)} = 0,
$$

由此 $\left(\int_0^{r_1}\phi\right)\left(\int_{r_1}^{r_2}\psi\right) \ge \left(\int_{r_1}^{r_2}\phi\right)\left(\int_0^{r_1}\psi\right)$，两端同加 $\left(\int_0^{r_1}\phi\right)\left(\int_0^{r_1}\psi\right)$ 即得

$$
\frac{\operatorname{Vol}(B_p(r_2))}{\operatorname{Vol}(B_k(r_2))}
= \frac{\int_0^{r_2} \phi}{\int_0^{r_2} \psi}
\le \frac{\int_0^{r_1} \phi}{\int_0^{r_1} \psi}
= \frac{\operatorname{Vol}(B_p(r_1))}{\operatorname{Vol}(B_k(r_1))}.
$$

由法坐标系中 $g_{ij}(x) = \delta_{ij} + O(|x|^2)$ 知 $r \to 0^+$ 时比值趋于 $1$，定理得证。 $\blacksquare$

### 5.3.4 Rauch 与 Toponogov 比较定理、分裂定理与灵魂定理

除体积比较外，截面曲率界还直接控制 Jacobi 场长度、测地三角形夹角以及完备流形的整体拓扑分解。

> [!IMPORTANT] 定理 5.21（Rauch 比较定理与 Toponogov 三角形比较定理）
> 1. **Rauch 比较定理**：设 $(M^n, g)$ 与 $(\tilde M^n, \tilde g)$ 为 Riemann 流形，沿单位速测地线 $\gamma : [0, \ell] \to M$ 与 $\tilde\gamma : [0, \ell] \to \tilde M$ 处处满足截面曲率比较：对一切含 $\dot\gamma(t)$ 与 $\dot{\tilde\gamma}(t)$ 的二维切平面 $\Pi, \tilde\Pi$，均有 $K_M(\Pi) \le K_{\tilde M}(\tilde\Pi)$，且 $\tilde\gamma$ 在 $(0, \ell)$ 内无共轭点。若正交 Jacobi 场 $J$（沿 $\gamma$）与 $\tilde J$（沿 $\tilde\gamma$）满足 $J(0) = \tilde J(0) = 0$ 及 $|D_t J(0)| = |D_t \tilde J(0)|$，则对一切 $t \in [0, \ell]$ 成立
>
> $$
> |J(t)| \ge |\tilde J(t)|. \tag{5.23}
> $$
>
>   特别地，取 $\tilde M = M_k^n$（常曲率 $k$）：若 $K_M \le k$（当 $k > 0$ 时要求 $\ell \le \pi/\sqrt{k}$），则 $|J(t)| \ge \operatorname{sn}_k(t)|D_t J(0)|$；反之若 $K_M \ge k$ 且 $\gamma$ 在 $(0, \ell)$ 内无共轭点，则 $|J(t)| \le \operatorname{sn}_k(t)|D_t J(0)|$。
> 2. **Toponogov 三角形比较定理**：设 $(M^n, g)$ 为完备 Riemann 流形且截面曲率满足 $K \ge k$（$k \in {\mathbb{R}}$）。设 $\triangle(p, q, r)$ 为 $M$ 中三边均为极小测地线（长 $a, b, c$）的测地三角形，在常曲率模型平面 $M_k^2$ 中构造同边长比较三角形 $\tilde{\triangle}(\tilde p, \tilde q, \tilde r)$，则对应内角满足 $\alpha \ge \tilde\alpha$、$\beta \ge \tilde\beta$、$\gamma \ge \tilde\gamma$（更一般地，若仅要求 $pq, pr$ 极小、$qr$ 为满足 $a \le b+c$ 且 $k>0$ 时 $a \le \pi/\sqrt{k}$ 的测地线，则与 $qr$ 相邻的两内角仍满足 $\beta \ge \tilde\beta$、$\gamma \ge \tilde\gamma$）；等价地（铰链形式），若两极小测地线自 $p$ 以夹角 $\alpha$ 出发且长为 $b, c$，则端点距离满足 $d_g(q, r) \le d_{M_k^2}(\tilde q, \tilde r)$。

**Rauch 比较定理的证明.** 先回忆**指标引理**：若测地线段 $\tilde\gamma|_{[0, t_0]}$ 无共轭点，则对任意与 Jacobi 场 $\tilde V$ 具有相同端值（$\bar V(0) = \tilde V(0) = 0$、$\bar V(t_0) = \tilde V(t_0)$）的分段光滑正交向量场 $\bar V$，由无共轭点推知指标形式在零端点真变分场 $W = \bar V - \tilde V$ 上半正定，故 $I_{\tilde\gamma}(\bar V, \bar V) = I_{\tilde\gamma}(\tilde V, \tilde V) + I_{\tilde\gamma}(W, W) \ge I_{\tilde\gamma}(\tilde V, \tilde V)$（交叉项 $I_{\tilde\gamma}(\tilde V, W) = 0$ 因 $\tilde V$ 满足 Jacobi 方程）。

若 $D_t J(0) = 0$ 则 $J \equiv 0, \tilde J \equiv 0$ 结论平凡，下设 $|D_t J(0)| > 0$。因 $\tilde\gamma$ 在 $(0, \ell)$ 无共轭点，$\tilde J$ 在此区间处处非零。记 $\tau$ 为 $J$ 在 $(0,\ell)$ 内的首个零点，若无零点则置 $\tau=\ell$。固定 $t_0 \in (0, \tau)$，令单位化场 $V(t) \coloneqq J(t)/|J(t_0)|$ 与 $\tilde V(t) \coloneqq \tilde J(t)/|\tilde J(t_0)|$。沿 $\gamma$ 与 $\tilde\gamma$ 选取法丛的平行标准正交标架 $\{E_i\}$ 与 $\{\tilde E_i\}$，使在 $t_0$ 处 $E_1(t_0) = V(t_0)$ 且 $\tilde E_1(t_0) = \tilde V(t_0)$。将 $V(t) = \sum f_i(t) E_i(t)$ 等距移植为沿 $\tilde\gamma$ 的场 $\bar V(t) \coloneqq \sum f_i(t)\tilde E_i(t)$，则 $\bar V(0) = 0$ 且 $\bar V(t_0) = \tilde V(t_0)$。结合曲率比较与指标引理：

$$
\begin{aligned}
\frac{\langle D_t J(t_0), J(t_0) \rangle}{|J(t_0)|^2}
  &= I_\gamma(V, V) \ge I_{\tilde\gamma}(\bar V, \bar V) \\
  &\ge I_{\tilde\gamma}(\tilde V, \tilde V)
   = \frac{\langle D_t \tilde J(t_0), \tilde J(t_0) \rangle}{|\tilde J(t_0)|^2}.
\end{aligned}
$$

因此 $\frac{\mathrm{d}}{\mathrm{d} t}\ln\frac{|J(t)|}{|\tilde J(t)|} \ge 0$ 对一切 $t \in (0, \tau)$ 成立。又由 $\lim_{t\to 0^+} \frac{|J(t)|}{|\tilde J(t)|} = \frac{|D_t J(0)|}{|D_t\tilde J(0)|} = 1$，积分并由连续性得 $|J(t)| \ge |\tilde J(t)|$ 在 $[0,\tau]$ 上成立。若 $\tau<\ell$，则 $0=|J(\tau)|\ge|\tilde J(\tau)|>0$，矛盾。故 $\tau=\ell$。 $\blacksquare$

Toponogov 定理将局部截面曲率下界 $K \ge k$ 提升为整体“胖三角形”几何（成为第 7 章 Alexandrov 空间 $\mathrm{CBB}(k)$ 的光滑基石）。在非负曲率情形下，这一比较理论进一步衍生出两座刻画非紧完备流形整体结构的核心定理。

> [!IMPORTANT] 定理 5.22（Cheeger–Gromoll 分裂定理与灵魂定理）
> 1. **Cheeger–Gromoll 分裂定理**：设 $(M^n, g)$ 为完备连通 Riemann 流形，满足 $\operatorname{Ric} \ge 0$，且包含一条**测地直线**（geodesic line，即对一切 $s, t \in {\mathbb{R}}$ 均满足 $d_g(\gamma(s), \gamma(t)) = |s - t|$ 的单位速测地线 $\gamma : {\mathbb{R}} \to M$）。则 $(M, g)$ 整体等距于黎曼乘积
>
> $$
> (M, g) \cong (N^{n-1} \times {\mathbb{R}},\, g_N \oplus \mathrm{d} t^2),
> $$
>
>   其中 $(N^{n-1}, g_N)$ 为完备且 $\operatorname{Ric}_N \ge 0$ 的 Riemann 流形。
> 2. **Cheeger–Gromoll 灵魂定理**：设 $(M^n, g)$ 为完备连通非紧 Riemann 流形，且截面曲率处处非负（$K \ge 0$）。则存在紧致、全测地且全凸的子流形 $S \subset M$（称为 $M$ 的**灵魂**，soul），使得 $M$ 整体微分同胚于 $S$ 的法丛 $NS$。特别地，若处处满足 $K > 0$（Gromoll–Meyer 定理；或更弱地仅要求存在某点所有截面曲率严格正，Perelman 灵魂定理），则 $S$ 退化为单点，从而 $M \cong {\mathbb{R}}^n$。

分裂定理的分析核心融合了距离比较与下述 Bochner 公式：沿测地直线两端定义 **Busemann 函数** $b_\pm(x) \coloneqq \lim_{t\to\infty}\bigl(t - d_g(x, \gamma(\pm t))\bigr)$。三角不等式保证 $b_+ + b_- \le 0$ 且沿 $\gamma$ 恒为零；$\operatorname{Ric} \ge 0$ 通过 Laplacian 比较定理（$\Delta d_g \le \frac{n-1}{d_g}$）推出 $b_\pm$ 在分布意义下下调和（$\Delta b_\pm \ge 0$）。由强极值原理（下调和函数 $b_+ + b_- \le 0$ 在内部达到极大值 $0$）必有 $b_+ + b_- \equiv 0$，故 $b_+$ 光滑调和（$\Delta b_+ = 0$）且 $|\nabla b_+| \equiv 1$；代入下述式 (5.24) 立刻迫使 $\operatorname{Hess} b_+ \equiv 0$，从而 $\nabla b_+$ 是整体平行单位向量场，其积分流与水平超曲面共同给出等距乘积分解 $N \times {\mathbb{R}}$。

### 5.3.5 Bochner–Weitzenböck 公式与 Lichnerowicz–Obata 特征值刚性

除测地线变分之外，将曲率张量嵌入二阶椭圆微分算子（Laplacian）的交换子之中，便得到现代几何分析的另一柄利器——Bochner 技巧。本节沿用前文分析型 Laplace 算子 $\Delta f \coloneqq \operatorname{div}(\operatorname{grad} f) = g^{ij}\nabla_i\nabla_j f$（非正定），而对 $1$-形式记非负的**Hodge–Laplacian** $\Delta_H\omega \coloneqq (\mathrm{d}\mathrm{d}^* + \mathrm{d}^*\mathrm{d})\omega$（其中余微分 $\mathrm{d}^*\omega = -\operatorname{div}(\omega^\sharp)$）及非负的**粗糙联络 Laplacian** $\nabla^*\nabla\omega \coloneqq -g^{ij}\nabla^2_{i,j}\omega$。

> [!IMPORTANT] 定理 5.23（Bochner–Weitzenböck 公式与 Bochner 消灭定理）
> 设 $(M^n, g)$ 为 Riemann 流形。
>
> 1. **函数的 Bochner 公式**：对任意 $f \in C^\infty(M)$，成立
>
> $$
> \frac{1}{2}\Delta\bigl(|\nabla f|^2\bigr)
>     = |\operatorname{Hess} f|^2 + \langle \nabla f, \nabla(\Delta f) \rangle
>       + \operatorname{Ric}(\nabla f, \nabla f). \tag{5.24}
> $$
> 2. **$1$-形式的 Bochner–Weitzenböck 公式**：对任意 $\omega \in \Omega^1(M)$，成立
>
> $$
> \Delta_H \omega = \nabla^*\nabla\omega + \operatorname{Ric}(\omega^\sharp, \cdot), \tag{5.25}
> $$
>
>   由此逐点满足
>
> $$
> \frac{1}{2}\Delta\bigl(|\omega|^2\bigr)
>     = |\nabla\omega|^2 - \langle \Delta_H\omega, \omega \rangle
>       + \operatorname{Ric}(\omega^\sharp, \omega^\sharp).
> $$
> 3. **Bochner 消灭定理**：设 $(M^n, g)$ 闭连通。若 $\operatorname{Ric} \ge 0$，则任意调和 $1$-形式（$\Delta_H\omega = 0$）必整体平行（$\nabla\omega \equiv 0$），从而第一 Betti 数满足 $b_1(M) \le n$；若进一步 $\operatorname{Ric} \ge 0$ 且至少在一点严格正（特别地 $\operatorname{Ric} > 0$），则 $M$ 上不存在非零调和 $1$-形式，故由第 17 章 Hodge 定理有 $H^1_{\mathrm{dR}}(M) = 0$，即 $b_1(M) = 0$。

**证明.** (1) 在任一点 $p \in M$ 的法坐标中（$g_{ij}(p) = \delta_{ij}$，$\Gamma^k_{ij}(p) = 0$），由 Hessian 对称性 $\nabla_i f_j = \nabla_j f_i$ 得

$$
\frac{1}{2}\Delta\bigl(|\nabla f|^2\bigr)
  = \frac{1}{2}\nabla_i\nabla_i(f_j f_j)
  = (\nabla_i f_j)^2 + f_j (\nabla_i\nabla_j f_i).
$$

对 $1$-形式 $\alpha$ 交换协变导数满足 $(\nabla_i\nabla_j - \nabla_j\nabla_i)\alpha_k = -\alpha(R(\partial_i, \partial_j)\partial_k)$。取 $\alpha = \mathrm{d} f$ 并令 $k = i$ 求和：

$$
\nabla_i\nabla_j f_i - \nabla_j\nabla_i f_i
  = -\sum_{i=1}^n \langle \nabla f, R(\partial_i, \partial_j)\partial_i \rangle
  = \sum_{i=1}^n \langle R(\partial_j, \partial_i)\partial_i, \nabla f \rangle
  = \operatorname{Ric}_{jk} f^k,
$$

其中用到了定理 5.2(1)(2) 与定义式 (5.5)。与 $f^j$ 缩并即证式 (5.24)。

(2) 在 $p$ 处法坐标中，由 $(\mathrm{d}\omega)_{ij} = \nabla_i\omega_j - \nabla_j\omega_i$ 与 $\mathrm{d}^*\omega = -\nabla_i\omega_i$，直接展开 $(\Delta_H\omega)_j = (\mathrm{d}\mathrm{d}^*\omega + \mathrm{d}^*\mathrm{d}\omega)_j$：

$$
\begin{aligned}
(\Delta_H\omega)_j
  &= -\nabla_j(\nabla_i\omega_i) - \nabla_i(\nabla_i\omega_j - \nabla_j\omega_i) \\
  &= -\nabla_i\nabla_i\omega_j + (\nabla_i\nabla_j - \nabla_j\nabla_i)\omega_i
   = (\nabla^*\nabla\omega)_j + R_{jk}\omega^k,
\end{aligned}
$$

即证式 (5.25)。与 $\omega$ 作内积并代入 $\frac{1}{2}\Delta(|\omega|^2) = |\nabla\omega|^2 - \langle \nabla^*\nabla\omega, \omega \rangle$ 得逐点 Bochner 恒等式。

(3) 设 $\Delta_H\omega = 0$。在闭流形 $M$ 上对逐点恒等式积分，由散度定理 $\int_M \Delta(|\omega|^2)\,\mathrm{d} V_g = 0$，得

$$
0 = \int_M \bigl(|\nabla\omega|^2 + \operatorname{Ric}(\omega^\sharp, \omega^\sharp)\bigr)\,\mathrm{d} V_g.
$$

因被积两项均非负，故 $\nabla\omega \equiv 0$ 且 $\operatorname{Ric}(\omega^\sharp, \omega^\sharp) \equiv 0$。平行 $1$-形式由单点取值唯一确定，故调和空间维数 $b_1(M) \le \dim T_p^*M = n$。若在某点 $\operatorname{Ric}_p > 0$，则 $\omega_p = 0$，由平行性立得 $\omega \equiv 0$，从而 $b_1(M) = 0$。 $\blacksquare$

将函数 Bochner 公式 (5.24) 应用于 Laplace 算子的第一特征函数，还可以从正 Ricci 曲率精确导出谱几何的刚性下界。

> [!IMPORTANT] 定理 5.24（Lichnerowicz 第一特征值下界与 Obata 刚性定理）
> 设 $(M^n, g)$（$n \ge 2$）为闭连通 Riemann 流形，满足 $\operatorname{Ric} \ge (n - 1)k g$（$k > 0$ 为常数）。记 $-\Delta$ 的首个非零特征值为 $\lambda_1 > 0$（即存在非常数函数 $f \in C^\infty(M)$ 满足 $-\Delta f = \lambda_1 f$）。则：
>
> 1. **Lichnerowicz 下界**：$\lambda_1 \ge n k$；
> 2. **Obata 刚性定理**：等号 $\lambda_1 = n k$ 成立，当且仅当 $(M^n, g)$ 等距于常截面曲率 $k$ 的圆球面 $S^n(1/\sqrt{k})$。

**证明.** 取第一特征函数 $f \not\equiv 0$（满足 $\Delta f = -\lambda_1 f$ 与 $\int_M f\,\mathrm{d} V_g = 0$）。在闭流形 $M$ 上对式 (5.24) 积分，左端积分为零；右端利用对称矩阵迹的 Cauchy–Schwarz 不等式 $|\operatorname{Hess} f|^2 \ge \frac{1}{n}(\operatorname{tr}\operatorname{Hess} f)^2 = \frac{1}{n}(\Delta f)^2$，分部积分 $\int_M (\Delta f)^2\,\mathrm{d} V_g = -\lambda_1\int_M f\Delta f\,\mathrm{d} V_g = \lambda_1\int_M |\nabla f|^2\,\mathrm{d} V_g$，以及曲率假设 $\operatorname{Ric}(\nabla f, \nabla f) \ge (n - 1)k|\nabla f|^2$：

$$
\begin{aligned}
0 &\ge \int_M \left(\frac{1}{n}(\Delta f)^2 - \lambda_1|\nabla f|^2 + (n-1)k|\nabla f|^2\right)\mathrm{d} V_g \\
    &= (n - 1)\left(k - \frac{\lambda_1}{n}\right)\int_M |\nabla f|^2\,\mathrm{d} V_g.
\end{aligned}
$$

因 $f$ 非常数，$\int_M |\nabla f|^2\,\mathrm{d} V_g > 0$，故必有 $\lambda_1 \ge n k$。

若取等号 $\lambda_1 = n k$，则上述 Cauchy–Schwarz 不等式处处取等，迫使 $\operatorname{Hess} f$ 为纯迹型：

$$
\operatorname{Hess} f = \frac{\Delta f}{n}\,g = -k f\, g.
$$

取 $f$ 的最大值点 $p \in M$ 并线性归一使 $f(p) = 1$（且 $\nabla f(p) = 0$）。沿任意从 $p$ 出发的单位速测地线 $\gamma(t) = \exp_p(tv)$，函数 $h(t) \coloneqq f(\gamma(t))$ 满足二阶 ODE $h''(t) = \operatorname{Hess} f(\dot\gamma, \dot\gamma) = -k h(t)$，初值 $h(0) = 1, h'(0) = 0$，唯一解出 $f(\exp_p(tv)) = \cos(\sqrt{k}\,t)$。令 $q=\gamma(\pi/\sqrt{k})$，则 $f(q)=-1$。沿从 $p$ 到 $q$ 的极小测地线应用同一公式得 $\cos(\sqrt{k}\,d_g(p,q))=-1$，故 $d_g(p,q)\ge\pi/\sqrt{k}$。由 Bonnet–Myers 定理的直径界及 Cheng 最大直径定理，$(M,g)$ 等距于 $S^n(1/\sqrt{k})$。反之，该球面上的坐标函数满足 $-\Delta f=nkf$，结合上述下界即得等号。 $\blacksquare$

> [!NOTE] 贯通视角：曲率比较如何为非光滑几何铺路
> 仔细审视 Bishop–Gromov 定理 5.20 的结论：函数 $r \mapsto \operatorname{Vol}(B_p(r))/\operatorname{Vol}(B_k(r))$ 的单调性只涉及**距离** $d_g$ 与**测度** $\operatorname{Vol}$，完全不显式出现二阶导数或图卡。这一观察正是现代综合曲率理论的出发点：在第 7 章中，我们将看到如何用测地三角形比较（Alexandrov $\mathrm{CAT}(k)$ 空间）刻画截面曲率界，以及如何用最优传输 Wasserstein 空间上的熵凸性（Lott–Sturm–Villani $\mathrm{CD}(K, N)$ 条件）在无光滑结构的度量测度空间上重建 Ricci 曲率下界与 Bishop–Gromov 体积比较定理；同时，测地线是路径空间上能量泛函的临界点，指标形式 (5.17) 正是其 Hessian，其负惯性指数等于内部共轭点按重数计数之和（Morse 指标定理）——这是第 17 章有限维 Morse 理论在路径空间上的无穷维原型。

## 5.4 数值实验：Jacobi 场聚焦、极小曲面与体积比较

——

#### 常曲率 Jacobi 场、悬链面曲率与三维测地球体积比

以下自包含 Python 脚本仅依赖 `numpy` 与 `scipy`，从数值上验证本章三项核心几何现象：

1. 在常曲率空间 $S^2$（$k=+1$）、${\mathbb{R}}^2$（$k=0$）、${\mathbb{H}}^2$（$k=-1$）上高精度积分法向 Jacobi 方程 $j'' + kj = 0$（$j(0)=0, j'(0)=1$），利用事件检测精确定位 $S^2$ 的首个共轭点 $t = \pi$；
2. 用中心有限差分直接从三维嵌入 $X(u,v)$ 计算悬链面的第一、第二基本形式，数值验证平均曲率 $H_{\mathrm{sc}} = 0$ 与 Gauss 曲率 $K = -\operatorname{sech}^4 u < 0$；
3. 积分计算三维常曲率空间 $S^3, {\mathbb{R}}^3, {\mathbb{H}}^3$ 的测地球体积 $V_+(r), V_0(r), V_-(r)$，验证 Bishop–Gromov 体积比 $V_+(r)/V_0(r)$ 与 $V_0(r)/V_-(r)$ 随半径 $r$ 严格单调递减。

——

```python
import numpy as np
from scipy.integrate import solve_ivp, quad

# 1. 常曲率空间法向 Jacobi 方程数值积分与共轭点定位
def hit_zero(t, y):
    return y[0]
hit_zero.direction = -1

for name, k in [("S2", 1.0), ("R2", 0.0), ("H2", -1.0)]:
    ode = lambda t, y, kv=k: [y[1], -kv * y[0]]
    sol = solve_ivp(
        ode, (0.0, 4.0), [0.0, 1.0], events=hit_zero,
        dense_output=True, rtol=1e-11, atol=1e-13
    )
    conj = [float(r) for r in sol.t_events[0] if r > 0.1]
    j1, j3 = sol.sol(1.0)[0], sol.sol(3.0)[0]
    print(f"{name}: j(1)={j1:.6f}, j(3)={j3:.6f}, conj={conj}")

# 2. 悬链面嵌入的有限差分第一与第二基本形式验证
def catenoid(u, v):
    return np.array([
        np.cosh(u) * np.cos(v),
        np.cosh(u) * np.sin(v),
        u
    ])

h = 1e-4
for u in [0.0, 0.5, 1.0]:
    v = 0.7
    Xu = (catenoid(u+h, v) - catenoid(u-h, v)) / (2*h)
    Xv = (catenoid(u, v+h) - catenoid(u, v-h)) / (2*h)
    Xuu = (catenoid(u+h, v) - 2*catenoid(u, v)
           + catenoid(u-h, v)) / (h*h)
    Xvv = (catenoid(u, v+h) - 2*catenoid(u, v)
           + catenoid(u, v-h)) / (h*h)
    Xuv = (catenoid(u+h, v+h) - catenoid(u+h, v-h)
           - catenoid(u-h, v+h) + catenoid(u-h, v-h)) / (4*h*h)
    E, F, G = np.dot(Xu, Xu), np.dot(Xu, Xv), np.dot(Xv, Xv)
    nvec = np.cross(Xu, Xv)
    nhat = nvec / np.linalg.norm(nvec)
    L = np.dot(Xuu, nhat)
    M = np.dot(Xuv, nhat)
    N = np.dot(Xvv, nhat)
    H = (E*N - 2*F*M + G*L) / (2*(E*G - F*F))
    K = (L*N - M*M) / (E*G - F*F)
    print(f"u={u:.1f}: H={H:+.2e}, K={K:.6f}")

# 3. 三维常曲率模型空间测地球体积与 Bishop-Gromov 比值
def vol3(r, k):
    fn = np.sin if k > 0 else (np.sinh if k < 0 else None)
    val, _ = quad(lambda s: (fn(s) if fn else s)**2, 0.0, r)
    return 4.0 * np.pi * val

for r in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
    vp, v0, vm = vol3(r, 1), vol3(r, 0), vol3(r, -1)
    print(
        f"r={r:.1f}: V+={vp:6.3f}, V0={v0:7.3f}, "
        f"V-={vm:7.3f}, V+/V0={vp/v0:.5f}, V0/V-={v0/vm:.5f}"
    )
```

**实测输出与几何解读。**上述代码实际运行输出关键数据如下表（并同步打印共轭点与悬链面曲率）：

- **Jacobi 场聚焦**：$S^2$ 上 $j(1) = 0.841471$、$j(3) = 0.141120$，数值事件检测捕获首个共轭点 $t_1 = 3.141592653590$，与精确值 $\pi$ 误差约 $1.6 \times 10^{-13}$；${\mathbb{R}}^2$ 上 $j(t) = t$ 线性发散（$j(3) = 3.000000$）；${\mathbb{H}}^2$ 上 $j(t) = \sinh t$ 指数发散（$j(3) = 10.017875$），二者均无共轭点。
- **悬链面极小性**：在 $u = 0.0, 0.5, 1.0$ 处，有限差分平均曲率分别为 $H = +5.91\times 10^{-9}$、$-6.83\times 10^{-9}$、$+2.08\times 10^{-9}$（数值为零），Gauss 曲率分别为 $K = -1.000000$、$-0.618500$、$-0.176378$，与解析公式 $-\operatorname{sech}^4 u$ 吻合至 6 位有效数字。
- **三维体积比较**：随测地球半径 $r$ 增大，双曲空间体积呈指数爆发，球面体积则增速放缓并在 $r = \pi$ 处饱和至 $2\pi^2 \approx 19.739$；比值 $V_+(r)/V_0(r)$ 与 $V_0(r)/V_-(r)$ 均从 $1$ 出发严格单调递减，直观验证了 Bishop–Gromov 定理。

| $r$ | $V_+(r)$ | $V_0(r)$ | $V_-(r)$ | $V_+/V_0$ | $V_0/V_-$ |
| --- | --- | --- | --- | --- | --- |
| $0.5$ | $0.498$ | $0.524$ | $0.550$ | $0.95117$ | $0.95129$ |
| $1.0$ | $3.427$ | $4.189$ | $5.111$ | $0.81803$ | $0.81957$ |
| $1.5$ | $8.981$ | $14.137$ | $22.047$ | $0.63531$ | $0.64122$ |
| $2.0$ | $14.944$ | $33.510$ | $73.167$ | $0.44595$ | $0.45800$ |
| $2.5$ | $18.721$ | $65.450$ | $217.408$ | $0.28603$ | $0.30105$ |
| $3.0$ | $19.727$ | $113.097$ | $614.851$ | $0.17443$ | $0.18394$ |

## 本章习题

1. **5.1** **[基础]**  **常截面曲率张量与代数曲率空间维数。**
(a) 设 $(M^n, g)$ 在 $p \in M$ 处对一切切平面 $\pi \in \operatorname{Gr}_2(T_p M)$ 具有常截面曲率 $K_p(\pi) = k$。证明在 $p$ 点处

$$
R(X, Y)Z = k\big(\langle Y, Z \rangle X - \langle X, Z \rangle Y\big),
$$

从而 $\operatorname{Ric} = (n-1)k g$，$\operatorname{Scal} = n(n-1)k$。
(b) 设 $\mathcal{C}_n$ 是 ${\mathbb{R}}^n$ 上满足定理 5.2(1)–(4) 的全部 $(0,4)$-型代数曲率张量构成的空间。说明 $\dim\mathcal{C}_n = \frac{1}{12}n^2(n^2 - 1)$，并计算 $n = 2, 3, 4$ 时的独立分量数。
2. **5.2** **[基础]**  **螺旋面与悬链面的局部等距与极小性。**
考虑 ${\mathbb{R}}^3$ 中螺旋面 $Y(u, v) = (\sinh u\cos v, \sinh u\sin v, v)$ 与悬链面 $X(u, v) = (\cosh u\cos v, \cosh u\sin v, u)$。
(a) 计算两者的第一基本形式，证明映射 $Y(u, v) \mapsto X(u, v)$ 是局部等距；
(b) 计算两者的第二基本形式、平均曲率 $H_{\mathrm{sc}}$ 与 Gauss 曲率 $K$，验证二者均为极小曲面且共享相同的 Gauss 曲率 $K = -\operatorname{sech}^4 u$。
3. **5.3** **[进阶]**  **双不变度规 Lie 群的曲率与拓扑。**
设 $G$ 为连通 Lie 群，$g$ 为 $G$ 上的双不变 Riemann 度规（满足 $\langle \operatorname{ad}_X Y, Z \rangle = -\langle Y, \operatorname{ad}_X Z \rangle$），其 Levi-Civita 联络在左不变向量场上给出为 $\nabla_X Y = \frac{1}{2}[X, Y]$。
(a) 证明对任意左不变向量场 $X, Y, Z$ 有 $R(X, Y)Z = -\frac{1}{4}[[X, Y], Z]$；
(b) 证明对标准正交对 $(X, Y)$ 成立截面曲率 $K(X, Y) = \frac{1}{4}|[X, Y]|^2 \ge 0$；
(c) 证明 $\operatorname{Ric}(X, Y) = -\frac{1}{4}\operatorname{tr}(\operatorname{ad}_X \circ \operatorname{ad}_Y)$，并由此结合 Bonnet–Myers 定理推出：任何紧致半单 Lie 群（其 Killing 型负定）必有有限基本群。
4. **5.4** **[进阶]**  **非正曲率无共轭点与法坐标体积元展开。**
(a) 设 $(M^n, g)$ 为完备 Riemann 流形且截面曲率处处非正（$K \le 0$）。证明沿任意测地线均不存在共轭点，从而对每点 $p \in M$，$\exp_p : T_p M \to M$ 处处为局部微分同胚（这是 Cartan–Hadamard 定理的核心步骤）。
(b) 在 $p \in M$ 的法坐标系中，沿单位速测地线 $\gamma(t) = \exp_p(t u)$ 考虑满足 $J(0)=0, D_t J(0) = w$（$w \perp u, |w|=1$）的 Jacobi 场，利用 Taylor 展开证

$$
|J(t)|^2 = t^2 - \frac{t^4}{3}\langle R(w, u)u, w \rangle + O(t^5),
$$

并推导法坐标下体积元展开式 $\sqrt{\det g_{ij}(x)} = 1 - \frac{1}{6}R_{ij}(0) x^i x^j + O(|x|^3)$。
5. **5.5** **[挑战]**  **正 Ricci 曲率空间中极小超曲面的不稳定性。**
(a) 设 $(\bar M^{m+1}, \bar g)$ 满足 $\overline{\operatorname{Ric}} > 0$，$M^m \subset \bar M^{m+1}$ 是闭的双侧极小超曲面（即存在整体单位法向量场；例如 $M$ 与 $\bar M$ 均可定向时）。利用面积第二变分公式 (5.12) 证明 $M^m$ 必然不稳定（存在 $\phi \in C^\infty(M)$ 使 $-\int_M \phi L\phi\,\mathrm{d} V_g < 0$）。
(b) 对单位球面 $S^3$ 中的全测地赤道 $S^2 \subset S^3$，写出稳定性算子 $L = \Delta_{S^2} + 2$ 与对应面积二阶变分二次型的自伴算子 $-L = -\Delta_{S^2} - 2$，利用 $-\Delta_{S^2}$ 的球谐函数特征值 $\lambda_\ell = \ell(\ell+1)$ 及其重数 $2\ell + 1$，计算 $-L$ 的负特征值总重数（即该极小曲面的 Morse 指标）与零度 $\dim\operatorname{ker} L$，并给出零空间的几何解释。
6. **5.6** **[编程]**  **旋转椭球经线 Jacobi 场与 Sturm–Bonnet–Myers 界验证。**
考虑旋转椭球 $M_a : x^2 + y^2 + z^2/a^2 = 1$，参数化为 $X(u, v) = (\sin u\cos v, \sin u\sin v, a\cos u)$。沿经线 $v = 0$，其弧长元为 $\mathrm{d} s = \sqrt{\cos^2 u + a^2\sin^2 u}\,\mathrm{d} u$，Gauss 曲率为 $K(u) = \frac{a^2}{(\cos^2 u + a^2\sin^2 u)^2}$。编写自包含 Python 代码：
(a) 对扁椭球 $a = 0.7$、单位球面 $a = 1.0$、长椭球 $a = 1.5$，从赤道 $u(0) = \pi/2$ 出发沿经线数值联立积分 $u'(s) = E(u)^{-1/2}$ 与法向 Jacobi 方程 $j''(s) + K(u(s))j(s) = 0$（$j(0)=0, j'(0)=1$），定位首个共轭点距离 $s_{\mathrm{conj}}(a)$；
(b) 将 $s_{\mathrm{conj}}(a)$ 与经线半周长 $L_{\mathrm{merid}}(a) = \int_0^\pi \sqrt{E(u)}\,\mathrm{d} u$ 以及 Sturm–Bonnet–Myers 比较区间 $[\pi/\sqrt{K_{\max}}, \pi/\sqrt{K_{\min}}]$ 对比，解释长、扁椭球上共轭点与对跖点相对位置翻转的几何原因。
