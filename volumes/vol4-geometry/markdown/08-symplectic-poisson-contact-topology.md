# 第 8 章 辛流形、Poisson 几何、接触几何与现代辛拓扑

> [!TIP] 没有局部曲率，却拥有深邃整体刚性的相空间几何
> 将第 4–7 章的黎曼世界与本章的辛世界并置，立即浮现出一个鲜明的结构反差：黎曼度量由对称正定双线性型定义，局部存在曲率张量阻碍流形与欧氏空间等距；辛形式由闭非退化反对称 $2$-形式定义，却由 Darboux 定理保证**没有任何局部不变量**——任意 $2n$ 维辛流形在每点邻域内都辛同胚于 $({\mathbb{R}}^{2n}, \sum \mathrm{d} q_i\wedge\mathrm{d} p_i)$。
>
> 然而，局部的柔性背后存在严格的整体拓扑刚性。考察本卷的四个试水标本：在偶数维球面 $S^{2n}$ 中，唯有 $S^2$（赋以面积形式）是辛流形，所有 $S^{2n}$（$n \ge 2$）均因 $H^2_{\mathrm{dR}}(S^{2n})=0$ 而无法赋予辛结构；环面 $T^2$ 允许辛形式，其上的常向量场 $\partial_{\theta_1}$ 保面积却并非 Hamilton 场；偶数维实射影空间 ${\mathbb{RP}}^{2n}$ 不可定向，故不是辛流形，而复射影空间 ${\mathbb{CP}}^n$ 则自然地从 ${\mathbb{C}}^{n+1}$ 经 $\mathrm{U}(1)$ 辛约化诞生，并携带典范 Fubini–Study 辛形式。更深一层，Gromov 非挤压定理揭示：保辛嵌入比保体积嵌入严格得多，相空间无法被塞入比自身半径更细的二维辛柱体。本章将沿“局部标准型与 Poisson 动力学 $\to$ 辛约化与奇数维接触孪生 $\to$ 拉格朗日子流形、伪全纯曲线与 Floer 同调”的脉络展开现代辛几何全景。

## 8.1 辛形式、Darboux 标准型、Poisson 流形与完全可积系统

回顾卷三·第 1 章的辛线性代数：设 $(V, \Omega)$ 为实向量空间配非退化反对称双线性型 $\Omega$，则 $\dim V = 2n$ 必为偶数，且 $V$ 存在**辛基** $\{e_1,\dots,e_n,f_1,\dots,f_n\}$ 满足 $\Omega(e_i,f_j)=\delta_{ij}$、$\Omega(e_i,e_j)=\Omega(f_i,f_j)=0$，在此基下 $\Omega$ 的矩阵为 $J_0 = \left(\begin{smallmatrix} 0 & I_n \\ -I_n & 0 \end{smallmatrix}\right)$，保 $\Omega$ 的线性变换群构成辛群 $\mathrm{Sp}(2n,{\mathbb{R}})$。对子空间 $W \subset V$，记其**辛正交补** $W^\Omega \coloneqq \{v \in V : \Omega(v,w)=0,\;\forall w \in W\}$，有 $\dim W + \dim W^\Omega = 2n$ 且 $(W^\Omega)^\Omega = W$。若 $W \subset W^\Omega$（即 $\Omega|_W = 0$）称 $W$ 为**迷向子空间**（isotropic）；若 $W^\Omega \subset W$ 称**余迷向子空间**；若 $W \cap W^\Omega = \{0\}$ 称**辛子空间**；若 $W = W^\Omega$（等价于 $\Omega|_W=0$ 且 $\dim W = n$）称**拉格朗日子空间**。

> [!NOTE] 定义 8.1（辛流形与辛同胚）
> 设 $M$ 为光滑流形。若 $2$-形式 $\omega \in \Omega^2(M)$ 满足**闭性** $\mathrm{d}\omega = 0$ 且在每点 $p \in M$ 处 $\omega_p$ 是 $T_p M$ 上的非退化双线性型，称 $\omega$ 为**辛形式**，偶对 $(M, \omega)$ 称为**辛流形**。若光滑微分同胚 $\varphi\colon (M_1,\omega_1) \to (M_2,\omega_2)$ 满足 $\varphi^*\omega_2 = \omega_1$，称 $\varphi$ 为**辛同胚**（symplectomorphism），全体自辛同胚构成群 $\operatorname{Symp}(M, \omega)$。

由线性辛标准型，辛流形必为偶数维 $2n$，且最高次外幂 $\omega^n$ 处处非零，故 $\operatorname{Vol}_\omega \coloneqq \frac{1}{n!}\omega^n$ 给出典范**Liouville 体积形式**与定向。若 $M$ 紧致无边，则体积形式 $\omega^n$ 满足 $\int_M \omega^n \neq 0$，由 Stokes 定理 $[\omega^n] \neq 0$，从而 de Rham 上同调类 $[\omega]^k = [\omega^k] \in H^{2k}_{\mathrm{dR}}(M)$ 对一切 $1 \le k \le n$ 均非零；特别地，闭辛流形上的辛形式必非恰当，且 $S^{2n}$（$n \ge 2$）与不可定向的 ${\mathbb{RP}}^{2n}$ 均不存在辛结构。

#### 例 8.2（余切丛上的典范辛结构）

设 $Q$ 为 $n$ 维构型流形，$\pi\colon T^*Q \to Q$ 为余切丛投影。在 $T^*Q$ 上无坐标地定义**典范 $1$-形式**（又称**Liouville $1$-形式**）$\lambda \in \Omega^1(T^*Q)$：对 $(q,p) \in T^*Q$ 与切向量 $v \in T_{(q,p)}(T^*Q)$，令

$$
\lambda_{(q,p)}(v) \coloneqq p\bigl(\mathrm{d}\pi_{(q,p)}(v)\bigr).
$$

在 $Q$ 的局部坐标 $(q_1,\dots,q_n)$ 诱导的余切坐标 $(q_1,\dots,q_n,p_1,\dots,p_n)$ 下，$\lambda = \sum_{i=1}^n p_i\,\mathrm{d} q_i$。定义**典范辛形式**

$$
\omega_{\mathrm{can}} \coloneqq -\mathrm{d}\lambda = \sum_{i=1}^n \mathrm{d} q_i \wedge \mathrm{d} p_i. \tag{8.1}
$$

它是全体经典力学相空间的原型。对任意微分同胚 $f\colon Q_1 \to Q_2$，其余切提升 $f^\#\colon T^*Q_1 \to T^*Q_2$（由 $f^\#(q,p) = (f(q), ((\mathrm{d} f_q)^*)^{-1}p)$ 给出）满足 $(f^\#)^*\lambda_2 = \lambda_1$，从而自动为辛同胚。对任意 $1$-形式（截面）$\beta\colon Q \to T^*Q$，典范 $1$-形式由泛性质 $\beta^*\lambda = \beta$ 唯一刻画。

下面用**Moser 同痕法**（Moser trick）先证闭流形上的整体稳定性，再完整证明局部标准型 Darboux 定理。

> [!IMPORTANT] 定理 8.3（Moser 稳定性定理与 Darboux 定理）
> 1. **Moser 定理**：设 $M$ 为闭流形（紧致无边），$\{\omega_t\}_{t\in[0,1]}$ 为光滑单参数辛形式族，且上同调类 $[\omega_t] \in H^2_{\mathrm{dR}}(M)$ 与 $t$ 无关。则存在同痕 $\rho_t \in \operatorname{Diff}(M)$（$\rho_0 = \mathrm{id}_M$）使得 $\rho_t^*\omega_t = \omega_0$（$\forall\, t\in[0,1]$）。
> 2. **Darboux 定理**：对任意 $2n$ 维辛流形 $(M, \omega)$ 及任意点 $p \in M$，存在以 $p$ 为中心的局部图卡 $(U; q_1,\dots,q_n, p_1,\dots,p_n)$，使得在 $U$ 上恒有
>
> $$
> \omega = \sum_{i=1}^n \mathrm{d} q_i \wedge \mathrm{d} p_i.
> $$

**证明.** (1) 因为 $\frac{\mathrm{d}}{\mathrm{d} t}[\omega_t] = 0$，存在光滑单参数 $1$-形式族 $\mu_t$ 使 $\dot\omega_t \coloneqq \frac{\mathrm{d}}{\mathrm{d} t}\omega_t = \mathrm{d}\mu_t$（当 $\omega_t = (1-t)\omega_0 + t\omega_1$ 且 $[\omega_0]=[\omega_1]$ 时，只需取不依赖 $t$ 的 $\mu$ 使 $\omega_1 - \omega_0 = \mathrm{d}\mu$）。由 $\omega_t$ 处处非退化，Moser 方程 $\iota_{v_t}\omega_t = -\mu_t$ 唯一确定光滑时变向量场 $v_t$。因 $M$ 紧，积分 $\frac{\mathrm{d}}{\mathrm{d} t}\rho_t = v_t \circ \rho_t$（$\rho_0 = \mathrm{id}_M$）得到整体同痕 $\rho_t$。应用 Cartan 魔术公式 $\mathcal{L}_{v_t} = \mathrm{d}\iota_{v_t} + \iota_{v_t}\mathrm{d}$ 及 $\mathrm{d}\omega_t = 0$，得

$$
\frac{\mathrm{d}}{\mathrm{d} t}(\rho_t^*\omega_t)
= \rho_t^*\bigl(\mathcal{L}_{v_t}\omega_t + \dot\omega_t\bigr)
= \rho_t^*\,\mathrm{d}\bigl(\iota_{v_t}\omega_t + \mu_t\bigr) = 0,
$$

故 $\rho_t^*\omega_t = \rho_0^*\omega_0 = \omega_0$。

(2) 在 $p \in M$ 处选取 $(T_p M, \omega_p)$ 的一组辛基，并借此构造以 $p$ 为原点的局部图卡 $(V, x_1,\dots,x_n, y_1,\dots,y_n)$，使原点处 $\omega|_0 = \omega_0|_0$，其中 $\omega_0 \coloneqq \sum_{i=1}^n \mathrm{d} x_i \wedge \mathrm{d} y_i$ 为常系数标准辛形式。在包含原点的凸球 $B_\varepsilon(0) \subset V$ 上令

$$
\omega_t \coloneqq (1-t)\omega_0 + t\omega = \omega_0 + t(\omega - \omega_0),
\qquad t \in [0, 1].
$$

因 $\omega_t|_0 = \omega_0|_0$ 非退化，且非退化性是开条件，由 $[0,1]$ 紧性可缩小 $\varepsilon > 0$ 使 $\omega_t$ 在 $B_\varepsilon(0)$ 上对一切 $t \in [0,1]$ 均非退化（从而为辛形式）。

由于 $2$-形式 $\eta \coloneqq \omega - \omega_0$ 在星形区域 $B_\varepsilon(0)$ 上闭且 $\eta_0 = 0$，由 Poincaré 引理的显式同伦积分公式定义 $1$-形式

$$
\mu_x(v) \coloneqq \int_0^1 s\,\eta_{sx}(x, v)\,\mathrm{d} s,
\qquad x \in B_\varepsilon(0),\; v \in {\mathbb{R}}^{2n}.
$$

直接验证有 $\mathrm{d}\mu = \eta = \omega - \omega_0$ 且在原点处 $\mu_0 = 0$（因为 $x=0$）。由 $\omega_t$ 非退化性，唯一解出时变向量场 $v_t$ 满足 $\iota_{v_t}\omega_t = -\mu$；特别地 $v_t(0) = 0$（$\forall\,t\in[0,1]$）。根据常微分方程解对初值的连续依赖性，存在更小的开邻域 $U \subset B_\varepsilon(0)$ 包含原点，使 $v_t$ 的局部流 $\rho_t\colon U \to B_\varepsilon(0)$ 对全部 $t \in [0,1]$ 有定义，且 $\rho_t(0) = 0$。与 (1) 完全相同的计算给出 $\frac{\mathrm{d}}{\mathrm{d} t}(\rho_t^*\omega_t) = \rho_t^*\,\mathrm{d}(\iota_{v_t}\omega_t + \mu) = 0$，故 $\rho_1^*\omega = \omega_0$。取坐标 $(q, p) \coloneqq (x, y) \circ \rho_1^{-1}$ 即为所求 Darboux 坐标。 $\blacksquare$

辛形式的非退化性把函数微分的对偶空间同构到切空间，从而将任意光滑函数 $H$ 变为动力学系统。

> [!NOTE] 定义 8.4（Hamilton 向量场、Poisson 括号与 Poisson 流形）
> 1. 在辛流形 $(M, \omega)$ 上，对光滑函数 $H \in C^\infty(M)$，由非退化性唯一定义**Hamilton 向量场** $X_H \in {\mathfrak{X}}(M)$ 满足 $\iota_{X_H}\omega = \mathrm{d} H$。若向量场 $X$ 仅满足 $\mathcal{L}_X\omega = 0$（等价于 $\iota_X\omega$ 闭），称 $X$ 为**辛向量场**。
> 2. 定义两函数 $f, g \in C^\infty(M)$ 的**Poisson 括号**为
>
> $$
> \{f, g\} \coloneqq \omega(X_f, X_g) = \mathcal{L}_{X_g} f = \mathrm{d} f(X_g).
> $$
> 3. 一般地，流形 $P$ 上的**Poisson 结构**指 $C^\infty(P)$ 上满足反对称性、Jacobi 恒等式与 Leibniz 律 $\{f, gh\} = \{f,g\}h + g\{f,h\}$ 的双线性括号 $\{\cdot,\cdot\}$。等价地，它由反对称双向量场 $\pi \in \Gamma(\Lambda^2 TP)$ 通过 $\{f,g\} = \pi(\mathrm{d} f, \mathrm{d} g)$ 给出，其中 Jacobi 恒等式等价于**Schouten–Nijenhuis 括号**满足 $[\pi, \pi] = 0$。偶对 $(P, \pi)$ 称为**Poisson 流形**。

在 $(M, \omega)$ 上立刻得到经典力学两大守恒律：(1) **能量守恒**：$\mathcal{L}_{X_H} H = \mathrm{d} H(X_H) = \omega(X_H, X_H) = 0$；(2) **Liouville 定理**：$\mathcal{L}_{X_H}\omega = \mathrm{d}(\iota_{X_H}\omega) + \iota_{X_H}\mathrm{d}\omega = \mathrm{d}^2 H = 0$，故 Hamilton 流 $\varphi_H^t$ 保持 $\omega$ 及其 Liouville 体积形式 $\frac{1}{n!}\omega^n$。在 Darboux 坐标 $(q,p)$（$\omega_0 = \sum \mathrm{d} q_i\wedge\mathrm{d} p_i$）中，直接比较系数得

$$
X_H = \sum_{i=1}^n \left(\frac{\partial H}{\partial p_i}\frac{\partial}{\partial q_i}
      - \frac{\partial H}{\partial q_i}\frac{\partial}{\partial p_i}\right),
\quad
\{f, g\} = \sum_{i=1}^n \left(\frac{\partial f}{\partial q_i}\frac{\partial g}{\partial p_i}
      - \frac{\partial f}{\partial p_i}\frac{\partial g}{\partial q_i}\right),
$$

积分曲线恰满足经典 Hamilton 方程 $\dot q_i = \partial_{p_i} H,\,\dot p_i = -\partial_{q_i} H$，且任意可观测量满足 $\dot f = \{f, H\}$。此外，$X_{\{f,g\}} = -[X_f, X_g]$（习题 8.3），辛向量场与 Hamilton 向量场的整体差别由 $H^1_{\mathrm{dR}}(M)$ 度量。

对一般退化 Poisson 流形 $(P, \pi)$，定义丛映射 $\pi^\#\colon T^*P \to TP$，$\beta(\pi^\#(\alpha)) \coloneqq \pi(\beta, \alpha)$，并将 Hamilton 向量场定义为 $X_H \coloneqq \pi^\#(\mathrm{d} H)$（于是 $X_H(f) = \pi(\mathrm{d} f, \mathrm{d} H) = \{f, H\}$，在辛情形与上文约定一致）。由 $[\pi,\pi]=0$ 推出的**特征辛叶分解定理**表明：像分布 $\operatorname{im}(\pi^\#) \subset TP$ 是广义可积的，其极大积分流形把 $P$ 分解为两两不交的浸入辛子流形（**辛叶**）；每个 Hamilton 流都被严格限制在单张辛叶内部，而与所有函数括号为零的**Casimir 函数**在每张辛叶上取常值。

#### 例 8.5（${\mathfrak{g}}^*$ 上的 Lie–Poisson 结构与 Euler 刚体）

设 $G$ 为连通李群，${\mathfrak{g}}$ 为其李代数，${\mathfrak{g}}^*$ 为对偶空间。利用典范等同 $({\mathfrak{g}}^*)^* \cong {\mathfrak{g}}$，对 $f, g \in C^\infty({\mathfrak{g}}^*)$ 在 $\xi \in {\mathfrak{g}}^*$ 处将微分 $\mathrm{d} f_\xi, \mathrm{d} g_\xi$ 视为 ${\mathfrak{g}}$ 中元素，定义**Lie–Poisson 括号**

$$
\{f, g\}_{\pm}(\xi) \coloneqq \pm\bigl\langle \xi,\; [\mathrm{d} f_\xi, \mathrm{d} g_\xi]\bigr\rangle.
$$

该结构的辛叶恰为 $G$ 在 ${\mathfrak{g}}^*$ 上的**余伴随轨道** $\mathcal{O}_\xi = \operatorname{Ad}^*_G(\xi)$；若 $G$ 不连通，则每片辛叶是余伴随轨道的连通分支，即单位连通分支 $G_0$ 的余伴随轨道 $\operatorname{Ad}^*_{G_0}(\xi)$。每片辛叶上均诱导**Kirillov–Kostant–Souriau（KKS）辛形式** $\omega^{\mathrm{KKS}}_\xi(X^\#, Y^\#) = \pm\langle \xi, [X, Y]\rangle$。

取 $G = \mathrm{SO}(3)$，等同 ${\mathfrak{so}}(3) \cong {\mathfrak{so}}(3)^* \cong {\mathbb{R}}^3$（李括号为向量叉积）。体坐标系下的自由刚体由负 Lie–Poisson 括号 $\{f, g\}_-(L) = -\langle L, \nabla f \times \nabla g\rangle$ 与动能 Hamilton 量 $H(L) = \frac{1}{2}\langle L, I^{-1}L\rangle$（$I = \operatorname{diag}(I_1,I_2,I_3)$ 为主转动惯量）刻画。由 $\dot f = \{f, H\}_-$ 立得**Euler 刚体方程**

$$
\dot{L} = L \times \bigl(I^{-1} L\bigr). \tag{8.2}
$$

此时 $C(L) = \frac{1}{2}\|L\|^2$ 是 Casimir 函数，余伴随辛叶正是原点与同心角动量球面 $S^2_r = \{\|L\| = r\}$。由于角动量模长与动能同时守恒，刚体轨迹必位于球面 $S^2_r$ 与能量椭球 $H(L)=E$ 的交集之中；当主转动惯量互异且能量值 $E$ 非临界时，单条周期轨迹恰为该交线的一支连通分支，而在球对称退化情形 $I_1=I_2=I_3$、对称陀螺赤道平衡集或中间轴分界线处，轨道则退化为静止平衡点或连接不稳定平衡点的异宿轨。

在具有充分多对合守恒量的辛流形上，Hamilton 动力学可以完全线性化。

> [!IMPORTANT] 定理 8.6（Liouville–Arnold 完全可积系统与作用-角变量）
> 设 $(M^{2n}, \omega)$ 为辛流形，光滑函数 $F = (F_1, \dots, F_n)\colon M \to {\mathbb{R}}^n$ 满足两两对合 $\{F_i, F_j\} = 0$（$1\le i,j\le n$）。设 $c \in {\mathbb{R}}^n$ 为 $F$ 的正则值（即 $\mathrm{d} F_1,\dots,\mathrm{d} F_n$ 在水平集 $M_c \coloneqq F^{-1}(c)$ 上处处线性无关），且 $M_c$ 的连通分支 $N_c$ 紧致。则：
>
> 1. $N_c$ 是拉格朗日子流形，且微分同胚于 $n$ 维环面 ${\mathbb{T}}^n$；
> 2. 存在 $N_c$ 的开邻域 $U$ 及辛同胚 $\Phi\colon U \to V \times {\mathbb{T}}^n$（$V \subset {\mathbb{R}}^n$ 开），在**作用-角变量** $(I_1,\dots,I_n,\theta_1,\dots,\theta_n)$ 下满足 $\omega = \sum_{i=1}^n \mathrm{d}\theta_i \wedge \mathrm{d} I_i$（角变量 $\theta$ 扮演位置 $q$、作用变量 $I$ 扮演动量 $p$），且每个 $F_k = F_k(I)$ 仅依赖作用变量 $I$。于是 $X_{F_k}$ 的流在环面上化为匀速准周期运动：$\dot{I} = 0,\,\dot{\theta} = \nabla_I F_k(I)$。

**证明概要.** 因为 $\{F_i, F_j\} = 0$，各向量场 $X_{F_i}$ 满足 $\mathrm{d} F_j(X_{F_i}) = 0$（故切于 $N_c$），$\omega(X_{F_i}, X_{F_j}) = 0$（故 $T N_c$ 迷向且维数为 $n$，即拉格朗日），且 $[X_{F_i}, X_{F_j}] = -X_{\{F_i,F_j\}} = 0$。由于 $N_c$ 紧致，各 $X_{F_i}$ 在 $N_c$ 上完备且两两交换，它们的流合成一个可迁的局部自由光滑作用 ${\mathbb{R}}^n \times N_c \to N_c$。任取 $p \in N_c$，其稳定子群 $\Lambda_p \subset {\mathbb{R}}^n$ 是离散余紧格，故 $\Lambda_p \cong {\mathbb{Z}}^n$ 且 $N_c \cong {\mathbb{R}}^n/\Lambda_p \cong {\mathbb{T}}^n$。在 $N_c$ 邻域内选取 $F$ 纤维的格基周期环路 $\gamma_1(c),\dots,\gamma_n(c)$，利用相对 Poincaré 引理取局部原形式 $\omega = -\mathrm{d}\alpha$，定义**作用变量** $I_k(c) \coloneqq \frac{1}{2\pi}\oint_{\gamma_k(c)}\alpha$，再借对称生成函数构造共轭角变量 $\theta_k \in {\mathbb{R}}/2\pi{\mathbb{Z}}$ 即可得标准辛形式（关于小摄动下不变环面的存留，参见卷二·第 14 章 KAM 理论）。 $\blacksquare$

## 8.2 动量映射、Marsden–Weinstein 辛约化与接触几何

对称性可以将相空间维数成对消去：一个 $k$ 维李群的 Hamilton 对称性不仅提供 $k$ 个守恒量（Noether 定理），还可商去 $k$ 维群轨道，总共降低 $2k$ 维。

> [!NOTE] 定义 8.7（Hamilton 群作用与动量映射）
> 设李群 $G$ 通过辛同胚作用于 $(M, \omega)$。对 $X \in {\mathfrak{g}}$，记其生成的**基本向量场**为 $X^\#(p) \coloneqq \left.\frac{\mathrm{d}}{\mathrm{d} t}\right|_{t=0} \exp(tX)\cdot p$。称该作用为**Hamilton 作用**，若存在光滑映射 $\mu\colon M \to {\mathfrak{g}}^*$（称为**动量映射**，moment map），满足：
>
> 1. **Hamilton 条件**：对任意 $X \in {\mathfrak{g}}$，分量函数 $\mu^X(p) \coloneqq \langle \mu(p), X\rangle$ 是 $X^\#$ 的 Hamilton 函数，即 $\iota_{X^\#}\omega = \mathrm{d}\mu^X$；
> 2. **余伴随等变性**：对任意 $g \in G,\, p \in M$，有 $\mu(g\cdot p) = \operatorname{Ad}^*_g\bigl(\mu(p)\bigr)$。

若 $H \in C^\infty(M)$ 是 $G$-不变函数，则对一切 $X \in {\mathfrak{g}}$ 有 $\{\mu^X, H\} = -\mathcal{L}_{X^\#} H = 0$，即动量映射 $\mu$ 沿 $X_H$ 的流守恒（**辛 Noether 定理**）。

#### 例 8.8（角动量与 $\mathrm{U}(1)$ 作用的显式动量映射）

1. **$\mathrm{SO}(3)$ 旋转与角动量**：$\mathrm{SO}(3)$ 在 $T^*{\mathbb{R}}^3 \cong {\mathbb{R}}^6$（$\omega_0 = \sum_{i=1}^3 \mathrm{d} q_i\wedge\mathrm{d} p_i$）上的余切提升作用为 $R\cdot(q, p) = (Rq, Rp)$。对 $\xi \in {\mathbb{R}}^3 \cong {\mathfrak{so}}(3)$，基本向量场为 $\xi^\#(q, p) = (\xi\times q, \xi\times p)$，于是
  
$$
\begin{aligned}
\iota_{\xi^\#}\omega_0
  &= \langle \xi\times q, \mathrm{d} p\rangle - \langle \xi\times p, \mathrm{d} q\rangle \\
  &= \langle \xi, q\times\mathrm{d} p + \mathrm{d} q\times p\rangle
   = \mathrm{d}\langle \xi, q\times p\rangle.
\end{aligned}
$$

  故动量映射正是经典角动量 $\mu(q, p) = q \times p \in {\mathbb{R}}^3 \cong {\mathfrak{so}}(3)^*$，且 $\mu(Rq, Rp) = R(q\times p)$ 显然 $\mathrm{SO}(3)$-等变。
2. **$\mathrm{U}(1)$ 在 ${\mathbb{C}}^n$ 上的相位旋转**：在 $({\mathbb{C}}^n, \omega_0 = \frac{i}{2}\sum \mathrm{d} z_k\wedge\mathrm{d}\bar z_k = \sum r_k\,\mathrm{d} r_k\wedge\mathrm{d}\theta_k)$ 上，令 $e^{i\theta}\in\mathrm{U}(1)$ 作用为 $z \mapsto e^{i\theta} z$。取生成元 $1 \in {\mathbb{R}} \cong {\mathfrak{u}}(1)$，基本向量场为 $X^\# = \sum_{k=1}^n \partial_{\theta_k}$。直接缩并得
  
$$
\iota_{X^\#}\omega_0
  = -\sum_{k=1}^n r_k\,\mathrm{d} r_k
  = \mathrm{d}\!\left(-\frac{1}{2}|z|^2\right).
$$

  因 $\mathrm{U}(1)$ 交换，等变性退化为 $\mathrm{U}(1)$-不变性，故 $\mu(z) = -\frac{1}{2}|z|^2 + c$（$c \in {\mathbb{R}}$ 为任意常数偏移）即为动量映射。

> [!IMPORTANT] 定理 8.9（Marsden–Weinstein–Meyer 辛约化定理）
> 设 $(M, \omega, G, \mu)$ 为 Hamilton $G$-流形，且 $G$ 自由而真地（例如紧李群自由地）作用于零水平集 $Z \coloneqq \mu^{-1}(0)$。记包含映射 $i\colon Z \hookrightarrow M$。则：
>
> 1. $0 \in {\mathfrak{g}}^*$ 是 $\mu$ 的正则值，故 $Z = \mu^{-1}(0)$ 是余维数为 $\dim G$ 的闭子流形；
> 2. 轨道商空间 $M/\!/G \coloneqq \mu^{-1}(0)/G$ 具有唯一光滑流形结构，维数为 $\dim M - 2\dim G$，且自然投影 $\pi\colon Z \to M/\!/G$ 是主 $G$-丛；
> 3. $M/\!/G$ 上存在唯一的辛形式 $\omega_{\mathrm{red}}$（称为**约化辛形式**），满足 $\pi^*\omega_{\mathrm{red}} = i^*\omega$。

**证明.** **步骤 1（正则性与辛正交关系）**：设 $p \in Z$，记 $G$-轨道为 $\mathcal{O}_p$，其切空间 $T_p\mathcal{O}_p = \{X^\#_p : X \in {\mathfrak{g}}\}$。对任意 $v \in T_p M$，由定义 8.7，

$$
v \in \ker(\mathrm{d}\mu_p)
\iff \forall X\in{\mathfrak{g}},\; \langle \mathrm{d}\mu_p(v), X\rangle = \omega_p(X^\#_p, v) = 0
\iff v \in (T_p\mathcal{O}_p)^{\omega_p}.
$$

因此 $\ker(\mathrm{d}\mu_p) = (T_p\mathcal{O}_p)^{\omega_p}$。同理，$X \in {\mathfrak{g}}$ 零化 $\operatorname{im}(\mathrm{d}\mu_p) \subset {\mathfrak{g}}^*$ 当且仅当 $\omega_p(X^\#_p, \cdot) = 0$，即 $X$ 属于稳定子李代数 ${\mathfrak{g}}_p \coloneqq \{X \in {\mathfrak{g}} : X^\#_p = 0\}$。因 $G$ 在 $Z$ 上自由作用，必有 ${\mathfrak{g}}_p = \{0\}$，故 $\mathrm{d}\mu_p\colon T_p M \to {\mathfrak{g}}^*$ 满射，从而 $0$ 是正则值，$Z = \mu^{-1}(0)$ 是余维数 $\dim G$ 的闭子流形，且 $T_p Z = (T_p\mathcal{O}_p)^{\omega_p}$。

**步骤 2（轨道迷向与线性辛约化）**：由 $\mu$ 的等变性，对任意 $g \in G$ 与 $p \in Z$ 有 $\mu(g\cdot p) = \operatorname{Ad}^*_g(0) = 0$，故 $G$ 保持 $Z$ 不变，从而 $I \coloneqq T_p\mathcal{O}_p \subset T_p Z = I^{\omega_p}$。这说明 $I$ 是辛向量空间 $(T_p M, \omega_p)$ 的迷向子空间。在商空间 $I^{\omega_p}/I$ 上定义双线性型 $\bar\omega_p([u], [v]) \coloneqq \omega_p(u, v)$（$u, v \in I^{\omega_p}$）。该定义良定（因对任意 $w_1, w_2 \in I$ 有 $\omega_p(u+w_1, v+w_2) = \omega_p(u, v)$），且非退化（若 $\omega_p(u, v)=0$ 对一切 $v \in I^{\omega_p}$ 成立，则 $u \in (I^{\omega_p})^{\omega_p} = I$，即 $[u]=0$）。

**步骤 3（商流形结构与闭性）**：由于 $G$ 自由而真地作用于光滑流形 $Z$，切片定理保证 $M/\!/G = Z/G$ 具有唯一光滑流形结构（维数 $\dim Z - \dim G = \dim M - 2\dim G$），使 $\pi\colon Z \to M/\!/G$ 成为光滑满淹没（主 $G$-丛），且在每点 $[p] = \pi(p)$ 处 $\mathrm{d}\pi_p$ 诱导同构 $T_p Z / T_p\mathcal{O}_p \xrightarrow{\sim} T_{[p]}(M/\!/G)$。因为 $\omega$ 是 $G$-不变的，步骤 2 诱导的 $\bar\omega_p$ 不依赖代表元 $p \in \pi^{-1}([p])$，由此在 $M/\!/G$ 上定义出处处非退化的 $2$-形式 $\omega_{\mathrm{red}}$ 满足 $\pi^*\omega_{\mathrm{red}} = i^*\omega$。利用 $\pi$ 的局部光滑截面拉回立知 $\omega_{\mathrm{red}}$ 光滑；因 $\pi$ 是满淹没，拉回 $\pi^*$ 单射，故 $\omega_{\mathrm{red}}$ 唯一且由

$$
\pi^*(\mathrm{d}\omega_{\mathrm{red}})
= \mathrm{d}(\pi^*\omega_{\mathrm{red}})
= \mathrm{d}(i^*\omega) = i^*(\mathrm{d}\omega) = 0
$$

立即推出 $\mathrm{d}\omega_{\mathrm{red}} = 0$。 $\blacksquare$

#### 例 8.10（${\mathbb{C}}^{n+1}/\!/\mathrm{U}(1) = {\mathbb{CP}}^n$ 与 Fubini–Study 辛形式）

在例 8.8(2) 中取偏移常数 $c = \frac{1}{2}$，即 $\mu(z) = -\frac{1}{2}|z|^2 + \frac{1}{2}$ 于 $({\mathbb{C}}^{n+1}, \omega_0)$ 上。其零水平集恰为单位球面 $Z = \mu^{-1}(0) = S^{2n+1}$，$\mathrm{U}(1)$ 在其上自由作用，商空间正是复射影空间

$$
{\mathbb{C}}^{n+1}/\!/\mathrm{U}(1) = S^{2n+1}/\mathrm{U}(1) = {\mathbb{CP}}^n.
$$

定理 8.9 赋予 ${\mathbb{CP}}^n$ 的唯一约化辛形式正是典范的**Fubini–Study 辛形式** $\omega_{\mathrm{FS}}$：在仿射图卡 $z_0 \neq 0$（记 $w_k = z_k/z_0$）上，它有显式 Kähler 势表达 $\omega_{\mathrm{FS}} = \frac{i}{2}\partial\bar\partial\ln(1+|w|^2)$。特别地，当 $n = 1$ 时，${\mathbb{CP}}^1 \cong S^2$，投影为 Hopf 纤维化 $\pi\colon S^3 \to S^2$，此时 $\omega_{\mathrm{FS}} = \frac{1}{4}\omega_{S^2}$（总辛面积为 $\pi$；见习题 8.6 的直接数值检验）。

当对称群为交换环面 ${\mathbb{T}}^k$ 时，动量映射的像具有严格的凸多胞形刚性，进而把一整类高维辛流形的分类完全归约到组合凸几何。

> [!IMPORTANT] 定理 8.11（Atiyah–Guillemin–Sternberg 凸性定理与 Delzant 分类定理）
> 设 $(M^{2n}, \omega)$ 为紧致连通辛流形，配备 $k$ 维环面 ${\mathbb{T}}^k$ 的有效 Hamilton 作用及动量映射 $\mu\colon M \to {\mathfrak{t}}^* \cong {\mathbb{R}}^k$。
>
> 1. **Atiyah–Guillemin–Sternberg 凸性定理**：像集 $\Delta \coloneqq \mu(M) \subset {\mathbb{R}}^k$ 是紧凸多胞形，恰为环面不动点集 $M^{{\mathbb{T}}^k}$ 像的凸包（称为**动量多胞形**，moment polytope），且对任意 $c \in \Delta$，水平纤维 $\mu^{-1}(c)$ 均连通。
> 2. **Delzant 分类定理（环面辛几何）**：当环面维数达到极大值 $k = n$ 时，称 $(M^{2n}, \omega, {\mathbb{T}}^n, \mu)$ 为**辛环面流形**（symplectic toric manifold，其分量 $\mu_1,\dots,\mu_n$ 构成完全可积系统）。此时动量多胞形 $\Delta = \mu(M) \subset {\mathbb{R}}^n$ 必为**Delzant 多胞形**（简单、有理且光滑的凸多胞形：每个顶点恰有 $n$ 条棱相交，每条棱均具整方向向量，且每个顶点处 $n$ 条初等整棱方向构成整格 ${\mathbb{Z}}^n$ 的一组 ${\mathbb{Z}}$-基）。反之，任意由 $d$ 个半空间界定的 Delzant 多胞形 $\Delta \subset {\mathbb{R}}^n$ 均可通过对 ${\mathbb{C}}^d$ 施加 $(d-n)$ 维子环面 $N \subset {\mathbb{T}}^d$ 的 Marsden–Weinstein 辛约化唯一重构出辛环面流形 $M_\Delta = {\mathbb{C}}^d /\!/ N$。由此建立 ${\mathbb{T}}^n$-等变辛同胚类与 Delzant 多胞形（模平移）的一一对应；若允许附带环面群自同构（弱等变），则与模去平移及 $\mathrm{GL}(n,{\mathbb{Z}})$ 变换的 Delzant 多胞形一一对应。

对照例 8.10，${\mathbb{CP}}^n$ 正对应标准 $n$-单纯形 $\Delta^n = \{x\in{\mathbb{R}}^n_{\ge 0} : \sum x_i \le \frac{1}{2}\}$，$S^2\times S^2$ 对应矩形，而 Hirzebruch 曲面对应直角梯形；而且 $M_\Delta$ 的奇维 Betti 数全为零，偶维 Betti 数恰好等于极对偶单纯多胞形 $\Delta^\circ$ 的 $h$-向量 $b_{2k}(M_\Delta) = h_k(\Delta^\circ)$，与第 7.3 节的 Dehn–Sommerville 方程及 Poincaré 对偶精确呼应。

与偶数维的辛流形相对应，奇数维的自然几何结构是**接触流形**——它自然出现在辛流形的星形能量超曲面（如 $S^{2n+1} \subset {\mathbb{C}}^{n+1}$）以及余切球丛上。

> [!NOTE] 定义 8.12（接触结构、接触形式与 Reeb 向量场）
> 设 $M$ 为 $(2n+1)$ 维光滑流形。
>
> 1. 若光滑切超平面场（余维数为 $1$ 的分布）$\xi \subset TM$ 局部可表为 $\xi = \ker\alpha$，且局部定义 $1$-形式 $\alpha$ 满足**极大不可积条件**
>
> $$
> \alpha \wedge (\mathrm{d}\alpha)^n \neq 0
>     \qquad (\text{等价于 } \mathrm{d}\alpha|_\xi \text{ 处处非退化}), \tag{8.3}
> $$
>
>   则称 $\xi$ 为**接触结构**（contact structure），$\alpha$ 为**接触形式**，$(M, \xi)$ 为**接触流形**。
> 2. 给定整体接触形式 $\alpha$，切丛分解为 $TM = \xi \oplus \ker(\mathrm{d}\alpha)$（后项为 $1$ 维线丛）。由
>
> $$
> \iota_R\mathrm{d}\alpha = 0, \qquad \alpha(R) = 1
> $$
>
>   唯一确定的向量场 $R \in {\mathfrak{X}}(M)$ 称为 $\alpha$ 的**Reeb 向量场**。

由 Cartan 公式，$\mathcal{L}_R\alpha = \mathrm{d}(\iota_R\alpha) + \iota_R\mathrm{d}\alpha = 0$，故 Reeb 流严格保持接触形式 $\alpha$ 与接触结构 $\xi$。例如，在 ${\mathbb{R}}^{2n+1}$ 上 $\alpha_0 \coloneqq \mathrm{d} z + \sum_{i=1}^n x_i\,\mathrm{d} y_i$ 满足 $\alpha_0 \wedge (\mathrm{d}\alpha_0)^n = n!\,\mathrm{d} z\wedge \mathrm{d} x_1\wedge\mathrm{d} y_1\wedge\dots\wedge\mathrm{d} x_n\wedge\mathrm{d} y_n \neq 0$，其 Reeb 向量场为 $R = \partial_z$；任意接触流形 $(M, \alpha)$ 乘以 ${\mathbb{R}}$ 并赋以 $\omega = \mathrm{d}(e^t\alpha)$ 便成为 $(2n+2)$ 维辛流形，称为 $(M, \alpha)$ 的**辛化**（symplectization）。与辛几何中的 Moser 与 Darboux 定理类似，接触结构同样没有局部不变量，且在闭流形上具备更强的稳定性（无需固定上同调类）。

> [!IMPORTANT] 定理 8.13（Gray 稳定性定理与接触 Darboux 定理）
> 1. **Gray 稳定性定理**：设 $M^{2n+1}$ 为闭流形，$\{\alpha_t\}_{t\in[0,1]}$ 为光滑接触形式族，$\xi_t = \ker\alpha_t$。则存在同痕 $\rho_t \in \operatorname{Diff}(M)$ 及光滑正函数族 $f_t > 0$，使得 $\rho_t^*\alpha_t = f_t\,\alpha_0$（即 $(\rho_t)_*\xi_0 = \xi_t$）。
> 2. **接触 Darboux 定理**：在接触流形 $(M^{2n+1}, \xi)$ 的任意点 $p$ 附近，存在局部坐标 $(x_1,\dots,x_n, y_1,\dots,y_n, z)$，使 $\xi = \ker(\mathrm{d} z + \sum_{i=1}^n x_i\,\mathrm{d} y_i)$。

**Gray 稳定性定理的证明.** 对 $\rho_t$ 对应的时变向量场 $v_t$，欲使 $\rho_t^*\alpha_t = f_t\,\alpha_0$，两边对 $t$ 求导等价于寻找 $v_t$ 与函数 $g_t = (\frac{\mathrm{d}}{\mathrm{d} t}\ln f_t)\circ\rho_t^{-1}$ 满足

$$
\mathcal{L}_{v_t}\alpha_t + \dot\alpha_t = g_t\,\alpha_t.
$$

我们直接限制在 $\xi_t = \ker\alpha_t$ 中寻找 $v_t$（从而 $\iota_{v_t}\alpha_t = 0$），于是上式化简为 $\iota_{v_t}\mathrm{d}\alpha_t + \dot\alpha_t = g_t\,\alpha_t$。将此式作用于 $\alpha_t$ 的 Reeb 向量场 $R_t$（因 $\iota_{R_t}\mathrm{d}\alpha_t = 0$ 且 $\alpha_t(R_t)=1$），立即唯一解出 $g_t = \dot\alpha_t(R_t)$。此时 $1$-形式 $g_t\alpha_t - \dot\alpha_t$ 在 $R_t$ 上为零，只需在其补空间 $\xi_t$ 上匹配：

$$
\iota_{v_t}(\mathrm{d}\alpha_t|_{\xi_t}) = -\dot\alpha_t|_{\xi_t}.
$$

因 $\mathrm{d}\alpha_t|_{\xi_t}$ 处处非退化，上式唯一确定光滑时变向量场 $v_t \in \Gamma(\xi_t)$。由于 $M$ 紧致，$v_t$ 积分出同痕 $\rho_t$，且令 $f_t \coloneqq \exp\bigl(\int_0^t g_s\circ\rho_s\,\mathrm{d} s\bigr) > 0$ 即得 $\rho_t^*\alpha_t = f_t\alpha_0$。接触 Darboux 定理可按同样 Moser 思路局部构造。 $\blacksquare$

尽管接触结构在局部毫无不变量，三维接触拓扑在整体上却呈现出鲜明的“紧与过扭”刚柔二分。

> [!NOTE] 定义 8.14（Legendrian 纽结、Thurston–Bennequin 数与紧/过扭接触结构）
> 1. 在 $(2n+1)$ 维接触流形 $(M,\xi)$ 中，处处切于接触分布 $\xi$ 的极大维数（$n$ 维）浸入或嵌入子流形 $L^n$ 称为**Legendrian 子流形**（$T_p L \subset \xi_p$）。当 $n=1$ 时，三维接触流形中的闭嵌入 Legendrian 曲线称为**Legendrian 纽结**。
> 2. 设 $(M^3, \xi = \ker\alpha)$ 为余定向接触三维流形，由 $\mathrm{d}\alpha|_\xi$ 赋予二维平面丛 $\xi$ 典范定向，并设 $K = \partial\Sigma$ 为界定紧致连通定向 Seifert 曲面 $\Sigma\subset M$ 的零调定向 Legendrian 纽结。将 $K$ 沿 Reeb 向量场等横截于 $\xi$ 的方向微小平移得平行副本 $K'$，定义**Thurston–Bennequin 数** $\operatorname{tb}(K) \coloneqq K' \cdot \Sigma \in {\mathbb{Z}}$，它度量接触标架相对 Seifert 曲面标架的扭转圈数且不依赖 $\Sigma$ 的选取；进而取定向二维丛 $\xi|_\Sigma$ 的整体平凡化，定义**旋转数** $\operatorname{rot}_\Sigma(K) \in {\mathbb{Z}}$ 为 $K$ 的定向切向量场在该平凡化下的缠绕数。在一般余定向接触三维流形上，更换 Seifert 曲面为 $\Sigma'$ 会使旋转数改变 $\langle e(\xi), [\Sigma' - \Sigma]\rangle$，因而当 Euler 类 $e(\xi)\neq 0$ 时 $\operatorname{rot}_\Sigma(K)$ 依赖于 $\Sigma$ 的同调类。特取标准接触空间 $({\mathbb{R}}^3, \xi_{\mathrm{std}} = \ker(\mathrm{d} z - y\,\mathrm{d} x))$，由于 $\xi_{\mathrm{std}}$ 全局平凡且 $e(\xi_{\mathrm{std}})=0$，$\operatorname{tb}(K)$ 化为链环数 $\operatorname{lk}(K, K')$ 且旋转数 $\operatorname{rot}(K)$ 与 $\Sigma$ 无关；在 $(x,z)$-平面的前面投影中，因 $y = \mathrm{d} z/\mathrm{d} x$ 排除了垂直切线而代之以左右尖点，二者有显式组合公式：
>
> $$
> \operatorname{tb}(K) = \operatorname{wr}(D) - \frac{1}{2}\#(\text{尖点}),
>     \quad
>     \operatorname{rot}(K) = \frac{1}{2}\bigl(\#(\text{下尖点}) - \#(\text{上尖点})\bigr).
> $$
> 3. 在三维接触流形 $(M^3, \xi)$ 中，若存在嵌入圆盘 $D^2 \subset M$，其边界 $\partial D^2$ 为 Legendrian 闭曲线且沿 $\partial D^2$ 接触平面 $\xi$ 处处与圆盘切平面 $TD^2$ 重合（边界接触标架等于圆盘标架），称 $D^2$ 为**过扭盘**（overtwisted disk）。包含过扭盘的接触结构称为**过扭的**（overtwisted）；不含任何过扭盘的接触结构称为**紧的**（tight）。

> [!IMPORTANT] 定理 8.15（Bennequin 不等式与 Eliashberg 紧/过扭二分定理）
> 1. **Bennequin–Eliashberg 不等式**：首先，在标准接触空间 $({\mathbb{R}}^3, \xi_{\mathrm{std}})$ 与 $(S^3, \xi_{\mathrm{std}})$ 上，Bennequin 无需预先假定紧性便借助辫理论直接证得：任意界定紧致连通定向 Seifert 曲面 $\Sigma$ 的定向 Legendrian 纽结 $K = \partial\Sigma$ 皆满足 $\operatorname{tb}(K) + |\operatorname{rot}(K)| \le -\chi(\Sigma)$。特别对界定嵌入圆盘的平凡纽结恒有 $\operatorname{tb}(K) \le -1$，由此排除了边界满足 $\operatorname{tb} = 0$ 的过扭盘，首次严格证明 $({\mathbb{R}}^3, \xi_{\mathrm{std}})$ 确为紧接触结构。此后 Eliashberg 将该刚性上界推广至任意余定向的紧接触三维流形 $(M^3, \xi)$：对其中任意零调定向 Legendrian 纽结 $K = \partial\Sigma$ 及其所界定的紧致连通定向 Seifert 曲面 $\Sigma$，设曲面亏格为 $g(\Sigma)$，则恒有
>
> $$
> \operatorname{tb}(K) + \bigl|\operatorname{rot}_\Sigma(K)\bigr|
>     \le -\chi(\Sigma) = 2g(\Sigma) - 1. \tag{8.4}
> $$
> 2. **Eliashberg 分类定理**：在任意闭定向三维流形 $M^3$ 上，过扭接触结构的同痕类与 $M^3$ 上定向二维平面场的同伦类一一对应（服从柔性 $h$-原理，完全由代数拓扑决定）；相反，紧接触结构具有高度拓扑刚性（例如 $S^3$ 上仅存在唯一的正紧接触结构，而某些三维流形上不存在任何紧接触结构）。

## 8.3 现代辛拓扑前沿：拉格朗日子流形、Gromov 非挤压、伪全纯曲线与 Floer 同调

自 1980 年代中期以来，辛几何通过拉格朗日子流形、伪全纯曲线与无穷维 Morse 理论演变为独立的“辛拓扑”学科。

> [!NOTE] 定义 8.16（拉格朗日子流形）
> 设 $(M^{2n}, \omega)$ 为辛流形。维数为 $n$ 的子流形 $i\colon L \hookrightarrow M$ 称为**拉格朗日子流形**，若 $i^*\omega = 0$（即每点 $T_p L \subset T_p M$ 均为拉格朗日子空间）。

拉格朗日子流形是一类基本而常见的子流形：(1) 余切丛 $T^*Q$ 的零截面 $Q$ 是拉格朗日子流形，更一般地，光滑 $1$-形式 $\beta\colon Q \to T^*Q$ 的图像是拉格朗日的当且仅当 $\beta^*\omega_{\mathrm{can}} = -\mathrm{d}\beta = 0$（即 $\beta$ 为闭 $1$-形式）；(2) 任意子流形 $S \subset Q$ 的**余法丛** $N^*S \coloneqq \{(q, p) \in T^*Q : q \in S,\; p|_{T_q S} = 0\}$ 是 $T^*Q$ 的拉格朗日子流形；(3) 设 $\varphi\colon (M_1,\omega_1) \to (M_2,\omega_2)$ 为微分同胚，则其图像 $\Gamma_\varphi \subset (M_1\times M_2, \pi_1^*\omega_1 - \pi_2^*\omega_2)$ 是拉格朗日子流形当且仅当 $\varphi$ 是辛同胚（因此辛同胚的不动点问题可转化为对角线与图像两个拉格朗日子流形的相交问题）。

> [!IMPORTANT] 定理 8.17（Weinstein 拉格朗日管状邻域定理）
> 设 $L \subset (M^{2n}, \omega)$ 为紧致拉格朗日子流形。则存在 $L$ 在 $M$ 中的开邻域 $U$、$L$ 在余切丛 $T^*L$ 中零截面的开邻域 $U_0$ 以及辛同胚 $\psi\colon (U_0, \omega_{\mathrm{can}}) \to (U, \omega)$，满足 $\psi|_L = \mathrm{id}_L$。

**证明要点.** 取与 $\omega$ 相容的殆复结构 $J$（见下文定义 8.19），则沿 $L$ 有正交分解 $T_L M = TL \oplus J(TL)$，而映射 $v \mapsto \omega(\cdot, v)|_{TL}$ 给出 $J(TL) \xrightarrow{\sim} T^*L$ 的向量丛同构，且将 $T_L M$ 上的辛形式 $\omega|_L$ 映为 $T_L(T^*L)$ 上的 $\omega_{\mathrm{can}}|_L$。由普通管状邻域定理，存在邻域微分同胚 $\phi\colon U_0 \to U$ 使 $\phi|_L = \mathrm{id}_L$ 且沿 $L$ 处处有 $\phi^*\omega|_L = \omega_{\mathrm{can}}|_L$。最后，对闭 $2$-形式 $\phi^*\omega - \omega_{\mathrm{can}}$ 应用管状邻域上的相对 Poincaré 引理（得原形式 $\mu$ 沿 $L$ 处处为零）与相对 Moser 同痕法，即修正 $\phi$ 为所求辛同胚 $\psi$。 $\blacksquare$

从保体积映射到辛同胚，是否存在本质的整体拓扑门槛？1985 年 Gromov 给出了根本性的肯定回答。记 $B^{2n}(r) \coloneqq \{z \in {\mathbb{R}}^{2n} : |z| \le r\}$ 为半径 $r$ 的欧氏闭球，$Z^{2n}(R) \coloneqq B^2(R) \times {\mathbb{R}}^{2n-2} = \{(q, p) \in {\mathbb{R}}^{2n} : q_1^2 + p_1^2 \le R^2\}$ 为半径 $R$ 的辛柱体。

> [!IMPORTANT] 定理 8.18（Gromov 非挤压定理）
> 若存在辛嵌入 $\varphi\colon (B^{2n}(r), \omega_0) \hookrightarrow (Z^{2n}(R), \omega_0)$，则必有 $r \le R$。

当 $n \ge 2$ 时，把 $(q_1, p_1)$ 两坐标各乘 $\lambda$、把 $(q_2, p_2)$ 两坐标各乘 $\lambda^{-1}$、其余坐标不动的线性保体积变换（属于 $\mathrm{SL}(2n,{\mathbb{R}})$ 但不辛）可将任意大球 $B^{2n}(r)$ 压入柱体 $Z^{2n}(\lambda r)$，令 $\lambda \to 0^+$ 即得任意细的柱体，因此非挤压定理是一条纯粹的辛刚性律。据此定义开集 $U \subset ({\mathbb{R}}^{2n}, \omega_0)$ 的**Gromov 宽度**（最基本的**辛容量**）：

$$
c_G(U) \coloneqq \sup\bigl\{\pi r^2 : B^{2n}(r) \text{ 可辛嵌入 } U\bigr\}.
$$

非挤压定理等价于 $c_G(B^{2n}(r)) = c_G(Z^{2n}(r)) = \pi r^2$，它是二维“有效面积”不变量而非 $2n$ 维体积不变量。Gromov 证明该定理的核心工具是**伪全纯曲线**。

> [!NOTE] 定义 8.19（相容殆复结构与伪全纯曲线）
> 设 $(M, \omega)$ 为辛流形。切丛自同态 $J \in \operatorname{End}(TM)$ 满足 $J^2 = -\mathrm{id}$ 称为殆复结构；若 $g_J(u, v) \coloneqq \omega(u, Jv)$ 定义了 $M$ 上的黎曼度量（等价于 $\omega(Ju, Jv) = \omega(u, v)$ 且 $\omega(v, Jv) > 0$ 对 $v \neq 0$），称 $J$ 与 $\omega$ **相容**。对带复结构 $j$ 的黎曼面 $(\Sigma, j)$，光滑映射 $u\colon (\Sigma, j) \to (M, J)$ 称为**$J$-全纯曲线**（或**伪全纯曲线**），若它满足非线性 Cauchy–Riemann 方程
>
> $$
> \bar{\partial}_J u \coloneqq \frac{1}{2}\bigl(\mathrm{d} u + J \circ \mathrm{d} u \circ j\bigr) = 0. \tag{8.5}
> $$

对任意辛流形，相容殆复结构空间 $\mathcal{J}(M, \omega)$ 非空且可缩（可通过任意黎曼度量做极分解构造）。$J$-全纯曲线在辛拓扑中发挥关键作用，原因在于其 Dirichlet 能量受纯拓扑量控制：在 $\Sigma$ 的局部共形坐标 $s + it$（$j\partial_s = \partial_t$）中，利用 $|\partial_s u + J\partial_t u|_{g_J}^2 = |\partial_s u|^2 + |\partial_t u|^2 + 2g_J(\partial_s u, J\partial_t u)$ 及 $g_J(\partial_s u, J\partial_t u) = \omega(\partial_s u, J^2\partial_t u) = -\omega(\partial_s u, \partial_t u)$，立得**能量恒等式**：

$$
E(u) \coloneqq \frac{1}{2}\int_\Sigma \bigl(|\partial_s u|_{g_J}^2 + |\partial_t u|_{g_J}^2\bigr)\,\mathrm{d} s\,\mathrm{d} t
= \int_\Sigma |\bar{\partial}_J u|_{g_J}^2\,\mathrm{d} s\,\mathrm{d} t + \int_\Sigma u^*\omega. \tag{8.6}
$$

另一方面，由 $g_J$ 的正定性与 Wirtinger 型不等式，任意光滑映射在局部共形坐标下均满足

$$
u^*\omega \le \bigl|\partial_s u \wedge \partial_t u\bigr|_{g_J}\,\mathrm{d} s\,\mathrm{d} t
\le \frac{1}{2}\bigl(|\partial_s u|_{g_J}^2 + |\partial_t u|_{g_J}^2\bigr)\,\mathrm{d} s\,\mathrm{d} t,
$$

积分即得 $\int_\Sigma u^*\omega \le \operatorname{Area}_{g_J}(u) \le E(u)$。当 $u$ 为 $J$-全纯曲线时，$\bar{\partial}_J u = 0$ 迫使 $\partial_t u = J\partial_s u$，映射自动弱共形且两处不等式均取等号，故 $E(u) = \operatorname{Area}_{g_J}(u) = \int_\Sigma u^*\omega$。因 $\omega$ 闭，当 $\Sigma$ 闭且在固定同调类内变分，或当 $\Sigma$ 带边并固定边界值或拉格朗日边界条件及相对同调类时，积分 $\int_\Sigma u^*\omega$ 在变分下保持不变；因而在所规定的变分类中，每条 $J$-全纯曲线同时使 Dirichlet 能量与 $g_J$-面积取到全局极小，既是调和映射又是弱共形极小曲面。

> **注 8.20（Gromov 非挤压定理的证明骨架）**：设 $\varphi\colon B^{2n}(r) \hookrightarrow B^2(R) \times {\mathbb{R}}^{2n-2}$ 为辛嵌入。任取略大的 $R' > R$，将包含像集的区域紧化到闭辛流形 $W \coloneqq S^2(R') \times {\mathbb{T}}^{2n-2}$（其中球面因子辛面积为 $\pi (R')^2$）。在 $\varphi(B^{2n}(r))$ 上把 ${\mathbb{R}}^{2n}$ 的标准复结构 $J_0$ 推前为 $\varphi_* J_0$，并利用 $\mathcal{J}$ 的可缩性将其延拓为 $W$ 上的相容殆复结构 $J$。对于同调类 $A = [S^2 \times \{\mathrm{pt}\}] \in H_2(W; {\mathbb{Z}})$，由于 $A$ 是最小正辛面积类（阻止能量冒泡分裂），Gromov 紧致性定理与 Fredholm 指标计算表明：对任意 $J \in \mathcal{J}(W, \omega)$，过点 $p = \varphi(0)$ 的同调类 $A$ 中 $J$-全纯球面 $u\colon {\mathbb{CP}}^1 \to W$ 模空间具有非零度（标准乘积结构下恰有唯一一条直线球面），故至少存在一条过 $\varphi(0)$ 的 $J$-全纯球面 $u$。由 (8.6)，其总面积恰为 $\operatorname{Area}_{g_J}(u) = \int_{{\mathbb{CP}}^1} u^*\omega = \pi (R')^2$。另一方面，拉回曲片 $S \coloneqq \varphi^{-1}(u({\mathbb{CP}}^1) \cap \varphi(B^{2n}(r)))$ 是标准欧氏球 $B^{2n}(r)$ 中过球心 $0$ 的真 $J_0$-全纯曲面（因而是欧氏极小曲面）。由极小曲面的经典**单调性公式**（第 5.1 节），过球心的真极小曲面面积至少等于赤道圆盘面积 $\pi r^2$。于是 $\pi r^2 \le \operatorname{Area}(S) \le \operatorname{Area}_{g_J}(u) = \pi (R')^2$，令 $R' \to R$ 即得 $r \le R$。

伪全纯曲线的另一核心应用是解决 Arnold 猜想的**Hamilton Floer 同调**。设 $(M^{2n}, \omega)$ 为闭辛流形，$H_t\colon M \to {\mathbb{R}}$ 为时间 $1$-周期（$H_{t+1} = H_t$）的光滑 Hamilton 函数，记其时间-$1$ 映射为 $\varphi_H^1 \in \operatorname{Ham}(M, \omega)$。$\varphi_H^1$ 的不动点一一对应于 $X_{H_t}$ 的 $1$-周期轨道。如果所有不动点均非退化（即 $\det(\mathrm{d}\varphi_H^1(p) - \mathrm{id}) \neq 0$），**Arnold 猜想**断言：

$$
\#\operatorname{Fix}(\varphi_H^1) \ge \sum_{k=0}^{2n} b_k(M; {\mathbb{R}}), \tag{8.7}
$$

这远强于代数拓扑的 Lefschetz 不动点下界 $|\chi(M)| = |\sum (-1)^k b_k|$（例如环面 $T^2$ 的 $\chi(T^2)=0$，而 $\sum b_k = 4$）。

> [!NOTE] 定义 8.21（辛作用量泛函与 Hamilton Floer 同调导引）
> 为使作用量与整数分次均不依赖封口圆盘的选取，下面假定 $[\omega]|_{\pi_2(M)} = 0$ 且第一 Chern 类满足 $c_1(TM)|_{\pi_2(M)} = 0$。在 $M$ 的可缩自由环路空间 $\mathcal{L}_0 M$ 上，对可缩环路 $\gamma\colon S^1 \to M$ 任取张成圆盘 $\bar\gamma\colon D^2 \to M$ 使 $\bar\gamma|_{\partial D^2} = \gamma$，定义**辛作用量泛函**
>
> $$
> \mathcal{A}_H(\gamma)
> \coloneqq -\int_{D^2} \bar\gamma^*\omega - \int_0^1 H_t\bigl(\gamma(t)\bigr)\,\mathrm{d} t.
> $$
>
> 对切向量 $\xi \in T_\gamma(\mathcal{L}_0 M) = \Gamma(\gamma^*TM)$ 求一阶变分得
>
> $$
> \mathrm{d}\mathcal{A}_H(\gamma)(\xi)
> = \int_0^1 \omega\bigl(\dot\gamma(t) - X_{H_t}(\gamma(t)),\; \xi(t)\bigr)\,\mathrm{d} t,
> $$
>
> 故临界点集 $\operatorname{Crit}(\mathcal{A}_H)$ 恰为 $X_{H_t}$ 的可缩 $1$-周期轨道。在时间 $1$-周期相容殆复结构族 $J_t$ 诱导的度量 $g_{J_t}$ 及其 $L^2$ 内积下，负梯度流方程 $\partial_s u = -\nabla \mathcal{A}_H(u)$ 化为带 Hamilton 摄动的椭圆形**Floer 方程**：
>
> $$
> \partial_s u + J_t(u)\bigl(\partial_t u - X_{H_t}(u)\bigr) = 0,
> \qquad u\colon {\mathbb{R}} \times S^1 \to M. \tag{8.8}
> $$

与第 17 章有限维 Morse 理论的本质区别在于：$\mathcal{A}_H$ 的 Hessian 具有无穷多个正特征值与无穷多个负特征值，经典 Morse 指标均为 $\infty$，但在条件 $c_1(TM)|_{\pi_2(M)} = 0$ 下，任意两个临界轨道 $x, y$ 之间可通过谱流定义与封口圆盘无关的有限整数**相对 Conley–Zehnder 指标** $\mu_{\mathrm{CZ}}(x) - \mu_{\mathrm{CZ}}(y) \in {\mathbb{Z}}$；若无此 Chern 类消失条件，改变封口会使指标偏移 $2\langle c_1(TM), [S]\rangle$，仅能获得 ${\mathbb{Z}}/2N{\mathbb{Z}}$-分次。以临界点集自由生成链复形 $CF_*(M, H)$，并选取满足横截正则性的泛 $1$-周期相容殆复结构族 $J_t$，使得连接 $x, y$ 的有限能量解空间 $\mathcal{M}(x, y)$ 成为维数为 $\mu_{\mathrm{CZ}}(x) - \mu_{\mathrm{CZ}}(y)$ 的光滑流形。由于 Floer 方程 (8.8) 关于柱面坐标 $s\in{\mathbb{R}}$ 自治，非恒定解携带自由的 ${\mathbb{R}}$-平移作用；商去该平移群后所得约化模空间 $\widehat{\mathcal{M}}(x, y) \coloneqq \mathcal{M}(x, y)/{\mathbb{R}}$ 的维数为 $\mu_{\mathrm{CZ}}(x) - \mu_{\mathrm{CZ}}(y) - 1$。当相对指标差为 $1$ 时，$\widehat{\mathcal{M}}(x, y)$ 为有限带符号点集，其带符号计数定义边缘算子 $\partial_{\mathrm{Fl}}$，而 Gromov 紧致性与粘合定理保证 $\partial_{\mathrm{Fl}}^2 = 0$。Floer 证明其同调 $HF_*(M, H)$ 与正则对 $(H_t, J_t)$ 的选取无关；取 $C^2$-小的定常 Morse 函数 $H$ 与定常相容殆复结构 $J$ 时，有限能量 Floer 柱面不依赖 $t$ 且满足 $\partial_s u = J X_H(u) = \nabla H(u)$，即退化为 $-H$ 的普通 Morse 负梯度流线，由此得到典范同构 $HF_*(M, H) \cong H_*(M)$，直接导出 Arnold 猜想下界 (8.7)。

在伪全纯曲线与 Floer 理论的推动下，现代辛拓扑进一步延伸出三大与复代数几何、表示论及量子物理深度交织的前沿结构。

> **注 8.22（拉格朗日 Floer 同调、Fukaya 范畴、Gromov–Witten 不变量与同调镜像对称）**：

1. **拉格朗日 Floer 同调与 Fukaya 范畴**：对一对横截相交的紧致拉格朗日子流形 $L_0, L_1 \subset (M, \omega)$，以交点集 $L_0 \cap L_1$ 为生成元构造链复形 $CF^*(L_0, L_1)$，通过计数边界分别落于 $L_0, L_1$ 的刚性 $J$-全纯带 $u\colon {\mathbb{R}}\times[0,1]\to M$ 定义微分 $m_1$（在排除圆盘冒泡障碍的单调或精确情形下 $m_1^2 = 0$，给出拉格朗日 Floer 上同调 $HF^*(L_0, L_1)$；取 $L_1 = \varphi_H^1(L_0)$ 即可推出拉格朗日 Arnold 猜想）。进一步计数边界依次落于 $L_0,\dots,L_k$ 的 $J$-全纯 $(k+1)$-边形，定义高阶复合运算
  
$$
m_k \colon CF^*(L_{k-1},L_k) \otimes \cdots \otimes CF^*(L_0,L_1)
    \longrightarrow CF^{*+2-k}(L_0,L_k)
$$

  （$k \ge 1$），满足 $A_\infty$-结合恒等式。以（适当装饰的）拉格朗日子流形为对象、$CF^*(L_0,L_1)$ 为态射复形、$\{m_k\}$ 为高阶复合的 $A_\infty$-范畴称为**Fukaya 范畴** $\operatorname{Fuk}(M, \omega)$。
2. **Gromov–Witten 不变量与量子上同调**：固定同调类 $\beta \in H_2(M;{\mathbb{Z}})$、亏格 $g$ 与 $k$ 个标记点，稳定 $J$-全纯曲线紧化模空间 $\overline{\mathcal{M}}_{g,k}(M, J; \beta)$ 携带虚基本类 $[\overline{\mathcal{M}}_{g,k}(M,\beta)]^{\mathrm{vir}}$（预期复维数为 $(1-g)(n-3) + \langle c_1(TM),\beta\rangle + k$）及求值映射 $\operatorname{ev}_i\colon \overline{\mathcal{M}}_{g,k}\to M$。对 $\alpha_1,\dots,\alpha_k \in H^*(M;{\mathbb{Q}})$，定义不依赖 $(J,\omega)$ 形变的**Gromov–Witten 不变量**：
  
$$
\operatorname{GW}_{g,k,\beta}^M(\alpha_1,\dots,\alpha_k)
    \coloneqq \int_{[\overline{\mathcal{M}}_{g,k}(M,\beta)]^{\mathrm{vir}}}
      \operatorname{ev}_1^*\alpha_1 \smile \cdots \smile \operatorname{ev}_k^*\alpha_k \in {\mathbb{Q}}.
$$

  亏格 $0$ 三点不变量将经典杯积形变为结合的**量子上同调积** $\alpha \star \beta$，其结合律等价于非线性偏微分方程组 WDVV 方程（在枚举几何中给出 ${\mathbb{CP}}^2$ 上过 $3d-1$ 个一般点的 $d$ 次有理曲线递推计数）。
3. **同调镜像对称**（Homological Mirror Symmetry，HMS）：对镜像 Calabi–Yau 对 $(X, X^\vee)$，Kontsevich 猜想在辛几何（A-模型）与复代数几何（B-模型，见第 18 章 Calabi–Yau 流形）之间存在导出三角范畴等价
  
$$
D^\pi\operatorname{Fuk}(X, \omega) \;\simeq\; D^b\operatorname{Coh}(X^\vee),
$$

  其中左侧为 Fukaya 范畴的分裂闭导出范畴，右侧为镜像 Calabi–Yau 流形 $X^\vee$ 上凝聚层的有界导出范畴。这一 Calabi–Yau 型等价已在椭圆曲线、四次 K3 曲面以及五次 Calabi–Yau 三维流形等基准情形得到严格建立。超越 Calabi–Yau 情形后，Fano 环面流形的镜像不再是紧致 Calabi–Yau 流形，而是配备全纯超势 $W\colon Y^\vee\to{\mathbb{C}}$ 的 Landau–Ginzburg 模型 $(Y^\vee, W)$；其同调镜像对称同样已获严格确立，此时两端的等价分别联系着 B-模型凝聚层导出范畴 $D^b\operatorname{Coh}(X)$ 与 A-模型定向 Fukaya–Seidel 范畴 $D^\pi\operatorname{FS}(Y^\vee, W)$，以及对偶方向的 Fukaya 范畴与奇点导出范畴或矩阵分解范畴 $\mathrm{MF}(Y^\vee, W)$。

> **注 8.23（Kontsevich 形变量子化展望）**：
回到第 8.1 节的一般 Poisson 流形 $(P, \pi)$，**形变量子化**（deformation quantization）寻求在形式幂级数空间 $C^\infty(P)[[\hbar]]$ 上构造结合但非交换的**星积**（star product）

$$
f \star g = fg + \frac{\hbar}{2}\{f, g\} + \sum_{k=2}^\infty \hbar^k B_k(f, g),
$$

其中 $B_k$ 为双微分算子，使对易子首阶精确还原 Poisson 括号：$\frac{1}{\hbar}(f\star g - g\star f) \equiv \{f,g\} \pmod{\hbar}$。**Kontsevich 形式性定理**证明：*任意*光滑 Poisson 流形 $(P, \pi)$ 均存在形变量子化，且星积的规范等价类与形式 Poisson 结构 $\pi_\hbar = \hbar\pi + \hbar^2\pi_2 + \cdots$（满足 $[\pi_\hbar, \pi_\hbar] = 0$）的微分同胚等价类一一对应。在欧氏空间 ${\mathbb{R}}^d$ 上，各阶系数 $B_k$ 的权重由双曲上半平面组态空间上的 Feynman 图积分显式给出；而在常系数辛空间 $({\mathbb{R}}^{2n},\omega_0)$ 上，该构造退化为量子力学经典的 Moyal 星积。

> [!WARNING] 辛几何中两类常见误区
> 1. **保体积不等于保辛**：在二维曲面上，$\omega$ 本身即面积形式，保体积与保辛重合；但一旦进入 $2n \ge 4$ 维，$\mathrm{Sp}(2n,{\mathbb{R}}) \subsetneq \mathrm{SL}(2n,{\mathbb{R}})$，如 $\operatorname{diag}(0.5, 2, 0.5, 2) \in \mathrm{SL}(4,{\mathbb{R}})$（坐标次序 $(q_1, q_2, p_1, p_2)$）保 $4$ 维体积却将 $(q_1, p_1)$ 平面面积压成原来的 $1/4$，不满足 Gromov 非挤压定理的辛刚性约束。
> 2. **辛同胚不等于 Hamilton 同胚**：当 $H^1_{\mathrm{dR}}(M) \neq 0$ 时，存在非 Hamilton 的辛同痕。例如在环面 $(T^2, \mathrm{d}\theta_1\wedge\mathrm{d}\theta_2)$ 上，平移 $\varphi(\theta_1,\theta_2) = (\theta_1+\alpha, \theta_2)$（$\alpha \notin 2\pi{\mathbb{Z}}$）是与恒同辛同痕的辛同胚，却没有任何不动点。因此 Arnold 猜想 (8.7) 中的“Hamilton 微分同胚”条件不可放宽为一般辛同胚。

> [!NOTE] 黎曼、辛与接触几何的结构对照
> 通过本卷第 4–8 章，三大经典几何结构的局部与整体面貌形成清晰互补：
>
>
> {
>
> | **特征** | **黎曼几何** | **辛几何** | **接触几何** |
| --- | --- | --- | --- |
| 流形维数 | 任意 $n$ | 偶数 $2n$ | 奇数 $2n+1$ |
| 核心结构 | 对称正定 $g$ | 闭非退化 $\omega$ | 极大不可积 $\xi=\ker\alpha$ |
| 局部不变量 | 曲率张量 $\operatorname{Riem}$ | 无（Darboux 定理） | 无（接触 Darboux） |
| 稳定性 | 局部刚性极强 | 需固定 $[\omega_t]$（Moser） | 无条件稳定（Gray） |
| 典型整体现象 | 测地比较、塌缩 | 非挤压、Floer 同调 | Reeb 周期轨道 |
> }
>
>
> 三者又借标准构造紧密互联：任意光滑流形 $Q$ 经余切丛 $T^*Q$ 升入辛世界，黎曼度量 $g$ 将测地流化为 $T^*Q$ 上动能 $H=\frac{1}{2}|p|_g^2$ 的 Hamilton 流，其单位余切球丛 $S^*Q = H^{-1}(\frac{1}{2})$ 正是典范接触流形，而该接触形式上的 Reeb 流恰与 $Q$ 的测地流重合。

## 8.4 几何镜像：刚体 Lie–Poisson 动力学、辛积分与 Gromov 非挤压

——

#### 数值与代码镜像：刚体辛叶守恒、Störmer–Verlet 辛性与非挤压数值检验

本节自包含程序完成三项实证：(1) 用保余伴随轨道的 Lie–Poisson Strang 分裂积分器求解 ${\mathfrak{so}}(3)^*$ 上的 Euler 自由刚体方程 (8.2)（$I=(1,2,3)$），检验 Casimir 辛叶 $\|L\| = c$ 达机器精度守恒且能量 $H(L)$ 无长期漂移；(2) 对耦合二维非线性振子 $H(q,p) = \frac{1}{2}|p|^2 + \frac{1}{2}|q|^2 + \frac{1}{8}|q|^4 + 0.4\,q_1 q_2$ 对比辛 Störmer–Verlet 积分器与显式 Euler 法，用数值 Jacobian 检验保相体积（$\det J = 1$）、保辛性（$\|J^T\Omega J - \Omega\|$）及长时能量误差；(3) 对随机生成的 $200$ 个线性辛矩阵 $M \in \mathrm{Sp}(4,{\mathbb{R}})$、保体积非辛挤压矩阵 $D \in \mathrm{SL}(4,{\mathbb{R}})$ 以及非线性 Störmer–Verlet 流作用下的单位辛球 $B^4(1)$，检验向 $(q_1, p_1)$ 平面投影的面积与 Gromov 下界 $\pi$ 的关系。

——

```python
import numpy as np
from scipy.linalg import expm
from scipy.spatial import ConvexHull

# (1) 自由刚体在 so(3)* 上的 Lie-Poisson 分裂积分
def rot_axis(L, ax, Iv, dt):
    w = L[ax] / Iv
    c, s = np.cos(w * dt), np.sin(w * dt)
    b, d = (ax + 1) % 3, (ax + 2) % 3
    out = L.copy()
    out[b] = c * L[b] + s * L[d]
    out[d] = -s * L[b] + c * L[d]
    return out

def rigid_step(L, Iv, h):
    L = rot_axis(L, 0, Iv[0], 0.5 * h)
    L = rot_axis(L, 1, Iv[1], 0.5 * h)
    L = rot_axis(L, 2, Iv[2], h)
    L = rot_axis(L, 1, Iv[1], 0.5 * h)
    return rot_axis(L, 0, Iv[0], 0.5 * h)

Iv = np.array([1.0, 2.0, 3.0])
L = np.array([1.0, 0.8, 0.6])
C0 = np.linalg.norm(L)
H0 = 0.5 * np.sum(L**2 / Iv)
dC, dH = 0.0, 0.0
for _ in range(5000):
    L = rigid_step(L, Iv, 0.02)
    dC = max(dC, abs(np.linalg.norm(L) - C0))
    dH = max(dH, abs(0.5 * np.sum(L**2 / Iv) - H0))
print(f"Rigid: max|d|L||={dC:.2e}  max|dH|={dH:.2e}")

# (2) 耦合二维非线性振子: Stormer-Verlet vs 显式 Euler
def grad_V(q):
    r2 = q[0]**2 + q[1]**2
    return np.array([q[0] * (1.0 + 0.5 * r2) + 0.4 * q[1],
                     q[1] * (1.0 + 0.5 * r2) + 0.4 * q[0]])

def ham_E(z):
    q, p = z[:2], z[2:]
    r2 = np.dot(q, q)
    return (0.5 * np.dot(p, p) + 0.5 * r2
            + 0.125 * r2**2 + 0.4 * q[0] * q[1])

def verlet(z, h):
    q, p = z[:2].copy(), z[2:].copy()
    p -= 0.5 * h * grad_V(q)
    q += h * p
    p -= 0.5 * h * grad_V(q)
    return np.concatenate([q, p])

def euler(z, h):
    q, p = z[:2], z[2:]
    return np.concatenate([q + h * p, p - h * grad_V(q)])

def num_jac(fn, z, h, eps=1e-7):
    J = np.zeros((4, 4))
    for k in range(4):
        dz = np.zeros(4); dz[k] = eps
        J[:, k] = (fn(z + dz, h) - fn(z - dz, h)) / (2 * eps)
    return J

z0 = np.array([1.0, 0.5, 0.0, 0.8])
E0, h = ham_E(z0), 0.02
zv, ze = z0.copy(), z0.copy()
ev, ee = 0.0, 0.0
for _ in range(1000):
    zv, ze = verlet(zv, h), euler(ze, h)
    ev = max(ev, abs(ham_E(zv) - E0))
    ee = max(ee, abs(ham_E(ze) - E0))
Om = np.block([[np.zeros((2, 2)), np.eye(2)],
               [-np.eye(2), np.zeros((2, 2))]])
Jv, Je = num_jac(verlet, z0, h), num_jac(euler, z0, h)
sv = np.linalg.norm(Jv.T @ Om @ Jv - Om)
se = np.linalg.norm(Je.T @ Om @ Je - Om)
print(f"Verlet: det={np.linalg.det(Jv):.8f} "
      f"symp={sv:.2e} max|dE|={ev:.2e}")
print(f"Euler:  det={np.linalg.det(Je):.8f} "
      f"symp={se:.2e} max|dE|={ee:.2e}")

# (3) 四维辛球向 (q1, p1) 平面投影的 Gromov 非挤压检验
rng = np.random.default_rng(8)
P = np.array([[1., 0., 0., 0.], [0., 0., 1., 0.]])
min_sp = np.inf
for _ in range(200):
    A = rng.normal(size=(4, 4))
    M = expm(Om.T @ (A + A.T) * 0.25)
    area = np.pi * np.sqrt(np.linalg.det(P @ M @ M.T @ P.T))
    min_sp = min(min_sp, area)
D_sl = np.diag([0.5, 2.0, 0.5, 2.0])
sl_mat = P @ D_sl @ D_sl.T @ P.T
sl_area = np.pi * np.sqrt(np.linalg.det(sl_mat))
pts = rng.normal(size=(3000, 4))
pts /= np.linalg.norm(pts, axis=1, keepdims=True)
qa, pa = pts[:, :2].copy(), pts[:, 2:].copy()
for _ in range(50):
    r2 = qa[:, 0]**2 + qa[:, 1]**2
    pa -= 0.5 * h * np.column_stack([
        qa[:, 0] * (1 + 0.5 * r2) + 0.4 * qa[:, 1],
        qa[:, 1] * (1 + 0.5 * r2) + 0.4 * qa[:, 0]])
    qa += h * pa
    r2 = qa[:, 0]**2 + qa[:, 1]**2
    pa -= 0.5 * h * np.column_stack([
        qa[:, 0] * (1 + 0.5 * r2) + 0.4 * qa[:, 1],
        qa[:, 1] * (1 + 0.5 * r2) + 0.4 * qa[:, 0]])
proj = np.column_stack([qa[:, 0], pa[:, 0]])
hull_a = ConvexHull(proj).volume
max_r = np.max(np.linalg.norm(proj, axis=1))
print(f"Gromov: pi={np.pi:.5f} minSp4={min_sp:.5f} "
      f"SL4={sl_area:.5f}")
print(f"Nonlin: hull={hull_a:.5f} maxR={max_r:.5f}")
```

实测数值输出如下：

```text
Rigid: max|d|L||=1.11e-14  max|dH|=1.35e-06
Verlet: det=1.00000000 symp=2.14e-09 max|dE|=1.67e-04
Euler:  det=1.00180066 symp=1.96e-03 max|dE|=2.12e+00
Gromov: pi=3.14159 minSp4=3.14709 SL4=0.78540
Nonlin: hull=3.22657 maxR=1.11597
```

三组输出逐一印证几何机理：(1) 刚体分裂算法的每步均为绕主轴的精确旋转，故 $5000$ 步（$T=100$）后 Casimir 球面半径误差仅 $1.11\times 10^{-14}$，动能最大起伏仅 $1.35\times 10^{-6}$；(2)Störmer–Verlet 是严格辛映射（$\det J = 1.00000000$，辛误差 $2.14\times 10^{-9}$ 来自有限差分截断），其 $1000$ 步能量仅在 $1.67\times 10^{-4}$ 内有界振荡；而显式 Euler 破坏辛性（$\det J = 1.0018$），能量单调膨胀至误差 $2.12$；(3) $200$ 个随机 $\mathrm{Sp}(4,{\mathbb{R}})$ 变换下单位球投影椭圆的最小面积为 $3.14709 > \pi = 3.14159$，非线性辛流下投影凸包面积 $3.22657 > \pi$ 且外包半径 $1.11597 > 1$；与之对照，保四维体积矩阵 $D_{\mathrm{SL}}$ 轻易将投影面积压至 $0.78540 = \pi/4$。

## 本章习题

1. **8.1** **[基础]**  证明闭 $2n$ 维辛流形 $(M, \omega)$ 上的辛形式不可能是恰当形式（即不存在 $\beta \in \Omega^1(M)$ 使 $\omega = \mathrm{d}\beta$），并由此推出所有球面 $S^{2n}$（$n \ge 2$）均不能赋予辛结构。
2. **8.2** **[基础]**  在二维环面 $(T^2, \omega = \mathrm{d}\theta_1 \wedge \mathrm{d}\theta_2)$ 上，证明常向量场 $X = \partial_{\theta_1}$ 是辛向量场但不是 Hamilton 向量场；并证明对任意 $\alpha \notin 2\pi{\mathbb{Z}}$，其时间-$\alpha$ 映射 $\varphi_\alpha$ 没有任何不动点。
3. **8.3** **[进阶]**  设 $X, Y$ 是辛流形 $(M, \omega)$ 上的辛向量场。利用 Cartan 公式与恒等式 $\iota_{[X,Y]} = [\mathcal{L}_X, \iota_Y]$ 证明：$[X, Y]$ 是 Hamilton 向量场，且其 Hamilton 函数为 $h = \omega(Y, X)$。进而推导 $X_{\{f,g\}} = -[X_f, X_g]$ 以及 Poisson 括号 $\{f,g\} = \omega(X_f, X_g)$ 的 Jacobi 恒等式。
4. **8.4** **[进阶]**  考虑单位球面 $S^{2n+1} \subset {\mathbb{C}}^{n+1} \cong {\mathbb{R}}^{2n+2}$ 上的标准 $1$-形式

$$
\alpha \coloneqq \frac{1}{2}\sum_{k=1}^{n+1} \bigl(x_k\,\mathrm{d} y_k - y_k\,\mathrm{d} x_k\bigr)\Big|_{S^{2n+1}}.
$$

证明 $\alpha$ 是 $S^{2n+1}$ 上的接触形式（即 $\alpha \wedge (\mathrm{d}\alpha)^n$ 处处非零），并显式求出其 Reeb 向量场 $R$ 及其周期轨道。
5. **8.5** **[挑战]**  证明**线性 Gromov 非挤压定理**：设 $M \in \mathrm{Sp}(2n,{\mathbb{R}})$ 为线性辛变换（在坐标 $(q_1,\dots,q_n,p_1,\dots,p_n)$ 下满足 $M^T J_0 M = J_0$），$P\colon {\mathbb{R}}^{2n} \to {\mathbb{R}}^2$ 为向 $(q_1, p_1)$ 平面的正交投影。证明像集 $P(M(B^{2n}(r)))$ 是一个面积为 $\pi r^2\sqrt{\det(P M M^T P^T)}$ 的椭圆，且恒满足 $\det(P M M^T P^T) \ge 1$，从而其面积不小于 $\pi r^2$。
6. **8.6** **[编程]**  编写自包含 Python 程序实现从 $S^3 = \mu^{-1}(-\frac{1}{2}) \subset {\mathbb{C}}^2$（此处取例 8.8(2) 中 $c = 0$ 的动量映射 $\mu = -\frac{1}{2}|z|^2$）到 $S^2 \subset {\mathbb{R}}^3$ 的 Hopf 映射 $\pi(z_1, z_2) = (2\operatorname{Re}(\bar z_1 z_2), 2\operatorname{Im}(\bar z_1 z_2), |z_1|^2 - |z_2|^2)$。在 $S^3$ 上随机抽取 $50$ 个点 $z$ 与切向量对 $u, v \in T_z S^3$，数值验证 Marsden–Weinstein 辛约化恒等式 $i^*\omega_0(u, v) = \pi^*\omega_{\mathrm{FS}}(u, v)$（其中 $\omega_{\mathrm{FS}} = \frac{1}{4}\omega_{S^2}$）以及轨道切向量 $X^\#(z) = iz$ 的迷向性 $\omega_0(X^\#, u) = 0$。
