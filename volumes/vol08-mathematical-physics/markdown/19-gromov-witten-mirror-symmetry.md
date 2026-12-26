# 第 19 章 Gromov–Witten 不变量、量子上同调与同调镜像对称

> [!TIP] 把辛几何中的伪全纯曲线枚举与复代数几何中的周期积分及导出范畴互译
> 二维 $\mathcal{N}=(2,2)$ 超对称非线性 $\sigma$-模型存在两种拓扑扭曲：A-型扭曲局域化于目标辛流形 $X$ 中的伪全纯曲线，仅依赖复化 Kähler 结构；B-型扭曲局域化于常值映射，仅依赖复结构。镜像对称揭示了一类成对出现的 Calabi–Yau 流形 $(X, X^\vee)$，使 $X$ 上的 A-模型等价于 $X^\vee$ 上的 B-模型。这一对偶在数学上贯通了三个层次：枚举层面上，Gromov–Witten（GW）不变量通过量子上同调环与 WDVV 方程将曲线计数化为 Frobenius 流形的可积微分几何，并由镜像侧的 Picard–Fuchs 周期方程一举解出五次三维超曲面上的有理曲线数；几何层面上，Strominger–Yau–Zaslow（SYZ）纤维化与 Hori–Vafa 规范线性 $\sigma$-模型对偶以逐纤维 T-对偶解释了镜像构造；范畴层面上，Kontsevich 同调镜像对称（HMS）将对偶提升为辛侧 Fukaya 范畴与复侧凝聚层导出范畴的等价，收束全卷的几何、场论与拓扑主线。

## 19.1 稳定映射模空间、虚基本类与 GW 不变量

设目标空间 $X$ 为紧致光滑复射影簇（更一般地，紧致辛流形 $(X,\omega)$ 配以相容殆复结构 $J$）。下述场论取 Kähler 靶空间，A-模型的数学构造则允许更一般的辛靶空间。从二维 $\mathcal{N}=(2,2)$ 超对称场论出发，其超对称代数由四个超荷 $Q_\pm, \overline{Q}_\pm$ 及矢量、轴矢 $U(1)_V \times U(1)_A$ $R$-对称生成元 $F_V, F_A$ 生成，满足 $Q_\pm^2 = \overline{Q}_\pm^2 = 0$ 与 $\{Q_\pm, \overline{Q}_\pm\} = 2(H \mp P)$。利用 $F_V$ 或 $F_A$ 重定自旋后，分别得到两类幂零 BRST 荷：

$$
Q_A \coloneqq \overline{Q}_+ + Q_-, \qquad Q_B \coloneqq \overline{Q}_+ + \overline{Q}_-.
$$

在 A-型拓扑扭曲中，路径积分通过超对称局域化（参看第 17 章）收缩到 $Q_A$-不变构型，即伪全纯映射 $\bar\partial_J u = 0$，其关联函数依赖复化 Kähler 类 $[\omega_{\mathbb{C}}] = [B + i\omega] \in H^2(X;{\mathbb{C}})$ 而与复结构无关。在 B-型扭曲中，保持 $U(1)_A$ 无反常要求 $c_1(TX)=0$（Calabi–Yau 条件），局域化轨道收缩到常值映射，关联函数仅依赖复结构形变与周期积分。超对称代数的外自同构

$$
Q_- \longleftrightarrow \overline{Q}_-, \qquad F_V \longleftrightarrow F_A \tag{19.1}
$$

互换手征超场与扭曲手征超场，也互换 A-模型与 B-模型；这正是镜像对称的场论原点。为给 A-模型的曲线枚举赋予严格数学基础，需要对伪全纯映射空间施行紧化。

> [!NOTE] 定义 19.1（Kontsevich 稳定映射与模空间紧化）
> 设 $X$ 为紧致光滑复射影簇，$\beta \in H_2(X;{\mathbb{Z}})$ 为有效曲线类，$g, n \in {\mathbb{Z}}_{\ge 0}$。一个**$n$-标记亏格 $g$ 预稳定曲线**（prestable curve）$(C, p_1, \dots, p_n)$ 由连通射影曲线 $C$（算术亏格 $p_a(C) = g$，至多含普通二重点节点）及 $n$ 个互异的光滑标记点 $p_1,\dots,p_n \in C_{\mathrm{sm}}$ 组成。态射 $u \colon C \to X$ 称为类 $\beta$ 的**Kontsevich 稳定映射**（stable map），若满足：(1) $u_*[C] = \beta \in H_2(X;{\mathbb{Z}})$；(2) 自同构群 $\operatorname{Aut}(C, \mathbf{p}, u) \coloneqq \{\varphi \in \operatorname{Aut}(C) : \varphi(p_i)=p_i,\; u\circ\varphi = u\}$ 有限。条件 (2) 等价于：对每个被 $u$ 收缩为一点的不可约分支 $C_\alpha \subset C$（$u_*[C_\alpha]=0$），若其正规化的亏格为 $g_\alpha$ 且含 $k_\alpha$ 个特殊点（标记点与节点的原像），则 $2g_\alpha - 2 + k_\alpha > 0$。记此类稳定映射的模空间为 $\overline{{\mathcal{M}}}_{g,n}(X,\beta)$。

当一列光滑伪全纯映射 $u_k \colon \Sigma \to X$ 的能量梯度在某点发散时，经尺度重标会在目标空间中“吹出”若干有理球面 $\mathbb{CP}^1$（**泡泡**（bubbling）），源曲线亦可沿闭测地线收缩形成节点。Gromov 紧性定理表明，补入节点曲线与泡泡树后所得的 $\overline{{\mathcal{M}}}_{g,n}(X,\beta)$ 是紧致 Hausdorff 空间（代数几何中为真 Deligne–Mumford 叠），其上配有第 $i$ 个标记点的**赋值态射**（evaluation map）$\operatorname{ev}_i(C,\mathbf{p},u) \coloneqq u(p_i)$ 与（当 $2g-2+n>0$ 时的）**遗忘稳定化态射**（stabilization map）$\pi$：

![矢量示意图](./figures/tikz-774ac2b135.svg)

其中 $\operatorname{ev} \coloneqq (\operatorname{ev}_1,\dots,\operatorname{ev}_n)$。

> [!IMPORTANT] 命题 19.2（稳定映射模空间的虚维数公式）
> 对光滑复射影簇 $X$、曲线类 $\beta \in H_2(X;{\mathbb{Z}})$ 与 $g, n \ge 0$，模空间 $\overline{{\mathcal{M}}}_{g,n}(X,\beta)$ 的期望（虚）复维数为
>
> $$
> \operatorname{vdim}_{\mathbb{C}} \overline{{\mathcal{M}}}_{g,n}(X,\beta)
>   = (1 - g)(\dim_{\mathbb{C}} X - 3) + \int_\beta c_1(TX) + n. \tag{19.2}
> $$
>
> 特别地，当 $X$ 为三维 Calabi–Yau 流形（$\dim_{\mathbb{C}} X = 3,\, c_1(TX) = 0$）时，$\operatorname{vdim}_{\mathbb{C}} \overline{{\mathcal{M}}}_{g,n}(X,\beta) = n$，故无标记点模空间 $\overline{{\mathcal{M}}}_{g,0}(X,\beta)$ 的虚维数对任意亏格 $g$ 与曲线类 $\beta$ 均为零。

**证明.** 在光滑源曲线点 $(C, \mathbf{p}, u) \in \overline{{\mathcal{M}}}_{g,n}(X,\beta)$ 处，记 $D \coloneqq \sum_{i=1}^n p_i$，稳定映射的无穷小形变空间 $\mathbb{T}^1$ 与障碍空间 $\mathbb{T}^2$（因稳定性知 $\mathbb{T}^0 = \operatorname{Lie}\operatorname{Aut}(C,\mathbf{p},u) = 0$）嵌入长正合列：

$$
\begin{aligned}
0 &\to \operatorname{Ext}^0(\Omega_C(D), {\mathcal{O}}_C) \to H^0(C, u^*TX) \to \mathbb{T}^1 \\
    &\to \operatorname{Ext}^1(\Omega_C(D), {\mathcal{O}}_C) \to H^1(C, u^*TX) \to \mathbb{T}^2 \to 0.
\end{aligned}
$$

取交错复维数和得 $\dim_{\mathbb{C}} \mathbb{T}^1 - \dim_{\mathbb{C}} \mathbb{T}^2 = \chi(C, u^*TX) - \chi(C, T_C(-D))$。因 $\deg(T_C(-D)) = 2 - 2g - n$ 且 $\operatorname{rank}(u^*TX)=\dim_{\mathbb{C}} X,\, \deg(u^*TX)=\int_\beta c_1(TX)$，对两项分别应用曲线上的 Riemann–Roch 定理：

$$
\begin{aligned}
-\chi\bigl(C, T_C(-D)\bigr) &= -\bigl((2 - 2g - n) + (1 - g)\bigr) = -3(1-g) + n, \\
  \chi(C, u^*TX) &= \int_\beta c_1(TX) + (1 - g)\dim_{\mathbb{C}} X.
\end{aligned}
$$

相加即得式 (19.2)。对含 $r$ 个节点、$s$ 个不可约分支的源曲线，设各正规化分支的亏格与特殊点数为 $g_\alpha,k_\alpha$。计入每个节点的一个光滑化参数，源曲线的形变维数减自同构维数为 $\sum_\alpha(3g_\alpha-3+k_\alpha)+r=3g-3+n$，其中 $\sum_\alpha k_\alpha=n+2r$、$g=\sum_\alpha g_\alpha+r-s+1$。正规化正合列仍给出相同的 $\chi(C,u^*TX)$，故虚维数公式不变。 $\blacksquare$

实际模空间 $\overline{{\mathcal{M}}}_{g,n}(X,\beta)$ 的真实维数常高于虚维数（如多覆叠分支导致 $H^1(C, u^*TX) \neq 0$）且可能含奇点。利用泛稳定映射 $\mathcal{C} \xrightarrow{f} X$ 与 $\pi_{\mathcal{C}} \colon \mathcal{C} \to \overline{{\mathcal{M}}}_{g,n}(X,\beta)$，以 $\mathfrak{M}_{g,n}$ 记预稳定曲线的光滑 Artin 叠，复形 $\mathbb{E}^\bullet \coloneqq (R\pi_{\mathcal{C},*} f^*TX)^\vee$ 给出 Behrend–Fantechi 意义下的相对**完美障碍理论**（perfect obstruction theory）$\mathbb{E}^\bullet \to \mathbb{L}^\bullet_{\overline{{\mathcal{M}}}_{g,n}(X,\beta)/\mathfrak{M}_{g,n}}$（从导出代数几何视角，见卷四第 21 章，它是导出稳定映射叠的相对余切复形在经典截断上的限制），将内在法锥与零截面相交即构造出期望维数上的有理 Chow 类——**虚基本类**（virtual fundamental class）$[\overline{{\mathcal{M}}}_{g,n}(X,\beta)]^{\mathrm{vir}} \in A_{\mathrm{vdim}}(\overline{{\mathcal{M}}}_{g,n}(X,\beta); {\mathbb{Q}})$。当 $H^1(C, u^*TX)=0$ 处处成立时它退化为普通基本类；当模空间光滑且障碍空间构成向量丛 $\mathcal{O}b$ 时，它等于 $e(\mathcal{O}b) \cap [\overline{{\mathcal{M}}}_{g,n}(X,\beta)]$。

> [!NOTE] 定义 19.3（Gromov–Witten 不变量与零亏格势函数）
> 对上同调类 $\gamma_1,\dots,\gamma_n \in H^*(X;{\mathbb{Q}})$，定义**主 Gromov–Witten 不变量**（primary Gromov–Witten invariant）为
>
> $$
> \langle \gamma_1,\dots,\gamma_n \rangle_{g,\beta}^X
>   \coloneqq \int_{[\overline{{\mathcal{M}}}_{g,n}(X,\beta)]^{\mathrm{vir}}}
>   \operatorname{ev}_1^*(\gamma_1) \cup \cdots \cup \operatorname{ev}_n^*(\gamma_n) \in {\mathbb{Q}}, \tag{19.3}
> $$
>
> 其仅在满足**维数选择律** $\frac{1}{2}\sum_{i=1}^n \deg(\gamma_i) = \operatorname{vdim}_{\mathbb{C}} \overline{{\mathcal{M}}}_{g,n}(X,\beta)$（$\deg$ 为实次数）时可能非零。进一步插入标记点余切线丛的第一 Chern 类 $\psi_i \coloneqq c_1(\mathbb{L}_i)$，即得**后代 GW 不变量** $\langle \tau_{k_1}(\gamma_1),\dots,\tau_{k_n}(\gamma_n)\rangle_{g,\beta}^X \coloneqq \int_{[\overline{{\mathcal{M}}}_{g,n}(X,\beta)]^{\mathrm{vir}}} \prod_i \psi_i^{k_i}\operatorname{ev}_i^*(\gamma_i)$。
>
> 以下在偶次上同调上书写公式（计入奇次类时须按超交换符号处理），取齐次基 $\{T_0=1, T_1,\dots,T_m\}$、Poincaré 配对 $g_{ab} \coloneqq \int_X T_a\cup T_b$ 及其逆 $(g^{ab})$。令 $\gamma = \sum_{a=0}^m t^a T_a$，定义**零亏格 Gromov–Witten 势函数**（genus-zero potential）为
>
> $$
> F_0(t) \coloneqq \sum_{\beta \in \mathrm{NE}(X)} \sum_{n \ge 0}
>   \frac{q^\beta}{n!}\,\langle \underbrace{\gamma,\dots,\gamma}_{n}\rangle_{0,\beta}^X, \tag{19.4}
> $$
>
> 其中 $\mathrm{NE}(X) \subset H_2(X;{\mathbb{Z}})$ 为有效整曲线类组成的幺半群，且 $\beta=0, n<3$ 的不稳定项不计入求和。

由于虚基本类在辛形变下不变，GW 不变量是目标流形 $(X,\omega)$ 的辛形变不变量。它们服从由遗忘态射与边界粘合诱导的一组基本公理。

> [!IMPORTANT] 定理 19.4（Kontsevich–Manin GW 公理体系）
> 紧致光滑射影簇 $X$ 上的主 GW 不变量满足如下公理：
>
> 1. **基本类（弦）公理**：若 $2g - 2 + n > 0$ 或 $\beta \neq 0$，则 $\langle \gamma_1,\dots,\gamma_n, 1\rangle_{g,\beta}^X = 0$；唯一例外是 $(g,\beta,n)=(0,0,2)$，此时 $\langle \gamma_1, \gamma_2, 1\rangle_{0,0}^X = \int_X \gamma_1 \cup \gamma_2$。
> 2. **除子公理**：对任意除子类 $\delta \in H^2(X;{\mathbb{Q}})$，只要 $2g - 2 + n > 0$ 或 $\beta \neq 0$，恒有
>
> $$
> \langle \gamma_1,\dots,\gamma_n, \delta\rangle_{g,\beta}^X
>     = \left(\int_\beta \delta\right) \langle \gamma_1,\dots,\gamma_n\rangle_{g,\beta}^X. \tag{19.5}
> $$
> 3. **点映射（零度）公理**：当 $g=0$ 且 $\beta=0$ 时，$\langle \gamma_1,\dots,\gamma_n\rangle_{0,0}^X$ 在 $n \neq 3$ 时恒为零，而在 $n=3$ 时退化为经典杯积积分 $\langle \gamma_1,\gamma_2,\gamma_3\rangle_{0,0}^X = \int_X \gamma_1 \cup \gamma_2 \cup \gamma_3$。
> 4. **分裂公理**：设 $g = g_1 + g_2$、$\{1,\dots,n\} = S_1 \sqcup S_2$（记 $n_j = |S_j|$ 且 $2g_j - 2 + n_j + 1 > 0$），记 $\xi \colon \overline{{\mathcal{M}}}_{g_1, n_1+1} \times \overline{{\mathcal{M}}}_{g_2, n_2+1} \to \overline{{\mathcal{M}}}_{g,n}$ 为边界节点粘合态射。令 $D(g_1,S_1 \mid g_2,S_2) \coloneqq \xi_*[\overline{{\mathcal{M}}}_{g_1,n_1+1}\times\overline{{\mathcal{M}}}_{g_2,n_2+1}]$，则将 $D$ 沿稳定化态射 $\pi \colon \overline{{\mathcal{M}}}_{g,n}(X,\beta) \to \overline{{\mathcal{M}}}_{g,n}$ 拉回积分满足
>
> $$
> \begin{aligned}
> &\int_{[\overline{{\mathcal{M}}}_{g,n}(X,\beta)]^{\mathrm{vir}}}
>       \pi^* D(g_1,S_1 \mid g_2,S_2) \cup \prod_{i=1}^n \operatorname{ev}_i^*(\gamma_i) \\
>     &\quad = \sum_{\beta_1 + \beta_2 = \beta}\sum_{a,b} g^{ab}\,
>       \langle \gamma_{S_1}, T_a \rangle_{g_1,\beta_1}^X
>       \langle T_b, \gamma_{S_2} \rangle_{g_2,\beta_2}^X.
> \end{aligned} \tag{19.6}
> $$

**证明.** (1)–(2) 考虑遗忘最后标记点的泛稳定曲线态射 $\pi_{n+1} \colon \overline{{\mathcal{M}}}_{g,n+1}(X,\beta) \to \overline{{\mathcal{M}}}_{g,n}(X,\beta)$，相对障碍理论兼容平坦拉回使 $[\overline{{\mathcal{M}}}_{g,n+1}(X,\beta)]^{\mathrm{vir}} = \pi_{n+1}^*[\overline{{\mathcal{M}}}_{g,n}(X,\beta)]^{\mathrm{vir}}$。由投影公式，将 $\operatorname{ev}_{n+1}^*(\alpha)$ 沿一维纤维 $C$ 推前积分：$\alpha=1$ 时复次数为零故 $\pi_{n+1,*}(1)=0$；$\alpha=\delta\in H^2(X;{\mathbb{Q}})$ 时沿纤维积分得 $\int_C u^*\delta = \int_\beta\delta$，即证弦公理与除子公理。

(3) 当 $g=0,\beta=0$ 时，$\overline{{\mathcal{M}}}_{0,n}(X,0) \cong \overline{{\mathcal{M}}}_{0,n} \times X$ 且障碍 $H^1(C, {\mathcal{O}}_C^{\oplus \dim_{\mathbb{C}} X})=0$。所有 $\operatorname{ev}_i$ 仅依赖向 $X$ 的投影，故仅当 $\dim_{\mathbb{C}}\overline{{\mathcal{M}}}_{0,n} = n - 3 = 0$（$n=3$）时积分非零，且退化为 $\int_X \gamma_1\cup\gamma_2\cup\gamma_3$。

(4) 沿对角线 $\Delta_X \subset X\times X$ 粘合两侧映射的节点，给出满态射 $h \colon \bigsqcup_{\beta_1+\beta_2=\beta} \bigl(\overline{{\mathcal{M}}}_{g_1,n_1+1}(X,\beta_1)\times_X \overline{{\mathcal{M}}}_{g_2,n_2+1}(X,\beta_2)\bigr) \to \bigl(\overline{{\mathcal{M}}}_{g_1,n_1+1}\times\overline{{\mathcal{M}}}_{g_2,n_2+1}\bigr)\times_{\overline{{\mathcal{M}}}_{g,n}}\overline{{\mathcal{M}}}_{g,n}(X,\beta)$。节点正合列 $0 \to {\mathcal{O}}_C \to {\mathcal{O}}_{C_1}\oplus{\mathcal{O}}_{C_2} \to {\mathcal{O}}_{\mathrm{node}} \to 0$ 使两侧障碍理论相容，导出虚基本类公式 $\xi^![\overline{{\mathcal{M}}}_{g,n}(X,\beta)]^{\mathrm{vir}} = h_*\sum_{\beta_1+\beta_2=\beta}\Delta_X^!\bigl([\overline{{\mathcal{M}}}_{g_1,n_1+1}(X,\beta_1)]^{\mathrm{vir}}\times[\overline{{\mathcal{M}}}_{g_2,n_2+1}(X,\beta_2)]^{\mathrm{vir}}\bigr)$。在零亏格、偶次插入时，单个奇次节点类与其余偶次插入组成的积分必为零。代入 Künneth 分解 $[\Delta_X]=\sum_{a,b} g^{ab}\, T_a\otimes T_b$（对角类取全上同调的基，奇次类按分次符号处理）即证式 (19.6)。 $\blacksquare$

结合点映射公理，零亏格势函数 (19.4) 自然拆分为经典三次项与量子瞬子修正之和：

$$
F_0(t) = \frac{1}{6}\int_X \gamma^3 + \sum_{\beta \neq 0}\sum_{n \ge 0}
  \frac{q^\beta}{n!}\,\langle \gamma,\dots,\gamma\rangle_{0,\beta}^X. \tag{19.7}
$$

进一步，若将 $\gamma$ 拆为 $\gamma_0 = t^0 T_0$、除子部 $\gamma_2 = \sum_{i=1}^r t^i T_i \in H^2(X)$ 与高次部 $\gamma_{>2}$，则由弦公理与除子公理，所有 $\beta\neq 0$ 项不含 $t^0$，且对除子坐标的求和指数化为 $e^{\int_\beta \gamma_2} q^\beta$，从而除子变量 $t^i$ 与形式曲线计数变量 $q^\beta$ 合并为指数坐标 $e^{t^i} q_i$。

#### 例 19.5（凸射影空间与 Calabi–Yau 三维流形的虚维数对比）

(1) 对 $X = \mathbb{CP}^n$，由 Euler 正合列 $0 \to {\mathcal{O}} \to {\mathcal{O}}(1)^{\oplus(n+1)} \to T\mathbb{CP}^n \to 0$，对任意有理映射 $u \colon \mathbb{CP}^1 \to \mathbb{CP}^n$，因 $H^1(\mathbb{CP}^1, u^*{\mathcal{O}}(1)) = 0$，必有 $H^1(\mathbb{CP}^1, u^*T\mathbb{CP}^n) = 0$（称为**凸簇**（convex variety））。节点树上各分支的拉回丛均由全局截面生成，由叶端依次粘合，正规化正合列给出同样的消失性。故 $\overline{{\mathcal{M}}}_{0,k}(\mathbb{CP}^n, d)$ 为光滑 Deligne–Mumford 叠，其真实维数等于虚维数 $(n-3) + (n+1)d + k$；特别地，对 $\mathbb{CP}^2$ 取 $n_{\mathrm{pt}}$ 个点约束（每个 $[\mathrm{pt}] \in H^4(\mathbb{CP}^2)$ 复次数为 $2$），维数匹配 $2 n_{\mathrm{pt}} = -1 + 3d + n_{\mathrm{pt}}$ 给出 $n_{\mathrm{pt}} = 3d - 1$，对 $d\ge1$，再由一般位置下的横截性和边界、非单覆叠轨迹维数较低，知 $N_d \coloneqq \langle [\mathrm{pt}]^{\otimes(3d-1)}\rangle_{0,d}^{\mathbb{CP}^2} \in {\mathbb{Z}}_{>0}$ 严格计数经过 $3d-1$ 个一般点的 $d$ 次平面有理曲线。

(2) 对一般五次三维超曲面 $X_5 \subset \mathbb{CP}^4$，$\dim_{\mathbb{C}} X_5 = 3$ 且 $c_1(TX_5) = 0$，故 $\operatorname{vdim}_{\mathbb{C}} \overline{{\mathcal{M}}}_{0,0}(X_5, d) = 0$。即便 $d=1$ 对应 $2875$ 条孤立刚性直线，其 $k \ge 2$ 重分支覆叠 $\mathbb{CP}^1 \to \mathbb{CP}^1 \hookrightarrow X_5$ 仍构成复 $(2k-2)$ 维分支，需要靠障碍丛 Euler 类积分得到有理数 $N_{0,d} \in {\mathbb{Q}}$。

## 19.2 量子上同调与 WDVV 结合性方程

零亏格 GW 不变量不仅封装了曲线计数，更通过三点关联函数对经典上同调环的杯积施加了满足结合律的量子形变。为处理对所有曲线类 $\beta \in \mathrm{NE}(X)$ 的无穷求和，先引入按辛面积过滤的完备系数环。

> [!NOTE] 定义 19.6（Novikov 环与大/小量子上同调）
> 给定辛类 $[\omega] \in H^2(X;{\mathbb{R}})$，定义**Novikov 环**（Novikov ring）$\Lambda_{\mathrm{Nov}} \coloneqq \bigl\{\sum_{\beta\in\mathrm{NE}(X)} c_\beta q^\beta : c_\beta\in{\mathbb{C}},\; \forall M>0,\; \#\{\beta : c_\beta\neq 0,\, \int_\beta\omega \le M\} < \infty\bigr\}$，并赋予复分次 $\deg_{\mathbb{C}}(q^\beta) \coloneqq \int_\beta c_1(TX)$。记 $F_0(t)$ 的三阶偏导数为
>
> $$
> \Phi_{abc}(t) \coloneqq \frac{\partial^3 F_0}{\partial t^a \partial t^b \partial t^c}
>   = \sum_{\beta \in \mathrm{NE}(X)} \sum_{n \ge 0} \frac{q^\beta}{n!}\,
>   \langle T_a, T_b, T_c, \gamma,\dots,\gamma\rangle_{0,\beta}^X. \tag{19.8}
> $$
>
> 在模 $H^*(X;\Lambda_{\mathrm{Nov}}[[t]])$ 上定义**大量子积**（big quantum product）与（将 $t=0$ 限制后的）**小量子积**（small quantum product）：
>
> $$
> \begin{align*}
> T_a \star_t T_b &\coloneqq \sum_{c,d=0}^m \Phi_{abc}(t)\, g^{cd}\, T_d, \tag{19.9} \\
>   T_a \star T_b &\coloneqq \sum_{\beta \in \mathrm{NE}(X)} \sum_{c,d=0}^m
>   \langle T_a, T_b, T_c\rangle_{0,\beta}^X\, g^{cd}\, q^\beta T_d. \tag{19.10}
> \end{align*}
> $$
>
> 后者给出的代数称为**小量子上同调环** $QH^*(X)$；当 $q^\beta \to 0$（大体积极限）时，由零度公理知 $\star$ 退化为经典杯积 $\cup$。

> [!IMPORTANT] 定理 19.7（WDVV 结合性方程）
> 对任意坐标 $t$，大量子积 $\star_t$ 使 $H^*(X;\Lambda_{\mathrm{Nov}}[[t]])$ 成为带单位元 $T_0 = 1$ 的（超）交换结合 Frobenius 代数，满足 $g(T_a \star_t T_b, T_c) = g(T_a, T_b \star_t T_c) = \Phi_{abc}(t)$。其结合律 $(T_a \star_t T_b) \star_t T_c = T_a \star_t (T_b \star_t T_c)$ 等价于势函数 $F_0(t)$ 满足**WDVV（Witten–Dijkgraaf–Verlinde–Verlinde）偏微分方程组**：
>
> $$
> \sum_{e,f=0}^m \Phi_{abe}(t)\, g^{ef}\, \Phi_{fcd}(t)
>   = \sum_{e,f=0}^m \Phi_{bce}(t)\, g^{ef}\, \Phi_{fad}(t),
>   \qquad \forall a,b,c,d. \tag{19.11}
> $$

**证明.** 交换性与 Frobenius 不变性直接来自 $\Phi_{abc}(t)$ 对下标 $(a,b,c)$ 的全对称性及 $g(T_a \star_t T_b, T_c) = \sum_{e,d}\Phi_{abe} g^{ed} g_{dc} = \Phi_{abc}$。由弦公理与点映射公理，$\Phi_{0bc}(t) = \langle 1, T_b, T_c\rangle_{0,0}^X = g_{bc}$，故 $T_0 \star_t T_b = \sum_{c,d} g_{bc} g^{cd} T_d = T_b$，即 $T_0 = 1$ 为单位元。

展开结合律在基向量下的坐标：

$$
\begin{aligned}
g\bigl((T_a \star_t T_b) \star_t T_c, T_d\bigr)
  &= \sum_{e,f} \Phi_{abe}(t)\, g^{ef}\, \Phi_{fcd}(t), \\
  g\bigl(T_a \star_t (T_b \star_t T_c), T_d\bigr)
  &= \sum_{e,f} \Phi_{bce}(t)\, g^{ef}\, \Phi_{fad}(t),
\end{aligned}
$$

故结合律等价于式 (19.11)。为证式 (19.11)，考察四点亏格零稳定曲线模空间 $\overline{{\mathcal{M}}}_{0,4} \cong \mathbb{CP}^1$。其中任意两个边界点 $D(1,2 \mid 3,4)$（标记点 $1,2$ 在一支，$3,4$ 在另一支）与 $D(2,3 \mid 1,4)$ 在 $\mathbb{CP}^1$ 上均代表点类，从而有理等价：

$$
\bigl[D(1,2 \mid 3,4)\bigr] = \bigl[D(2,3 \mid 1,4)\bigr] \in H^2(\overline{{\mathcal{M}}}_{0,4};{\mathbb{Q}}).
$$

对任意 $n \ge 0$ 与 $\beta \in \mathrm{NE}(X)$，考虑仅保留前四个标记点的遗忘稳定化态射 $\pi \colon \overline{{\mathcal{M}}}_{0,n+4}(X,\beta) \to \overline{{\mathcal{M}}}_{0,4}$。将上述有理等价关系沿 $\pi$ 拉回，并与 $\operatorname{ev}_1^*(T_a)\operatorname{ev}_2^*(T_b)\operatorname{ev}_3^*(T_c)\operatorname{ev}_4^*(T_d)\prod_{k=5}^{n+4}\operatorname{ev}_k^*(\gamma)$ 在 $[\overline{{\mathcal{M}}}_{0,n+4}(X,\beta)]^{\mathrm{vir}}$ 上配对积分。$\pi^* D(1,2 \mid 3,4)$ 对应曲线在 $1,2$ 与 $3,4$ 间分裂为两支，且剩余 $n$ 个标记点划分为 $S_1 \sqcup S_2$（记 $|S_1|=n_1, |S_2|=n_2$，有 $\binom{n}{n_1}$ 种等权划分）。应用定理 19.4 的分裂公理 (19.6)，左侧积分化为

$$
\sum_{\beta_1+\beta_2=\beta} \sum_{n_1+n_2=n} \binom{n}{n_1}
  \sum_{e,f} g^{ef}\,
  \langle T_a, T_b, T_e, \gamma^{\otimes n_1}\rangle_{0,\beta_1}^X
  \langle T_f, T_c, T_d, \gamma^{\otimes n_2}\rangle_{0,\beta_2}^X.
$$

对右侧 $\pi^* D(2,3 \mid 1,4)$ 施作同样操作，只需将 $(a,b,c,d)$ 替换为 $(b,c,a,d)$。两端同乘 $\frac{q^\beta}{n!}$ 并对所有 $n \ge 0$ 与 $\beta \in \mathrm{NE}(X)$ 求和，利用 $\frac{1}{n!}\binom{n}{n_1} = \frac{1}{n_1!\,n_2!}$ 与 $q^\beta = q^{\beta_1} q^{\beta_2}$ 的柯西乘积结构，立刻得到式 (19.11)。 $\blacksquare$

WDVV 方程将大量子上同调组织成形式的**Dubrovin Frobenius 流形**（Frobenius manifold）$(M, g, \star, e, E)$：在势函数收敛时，复流形 $M$ 配以平坦非退化对称度量 $g$（Levi-Civita 联络 $\nabla$ 平坦）、切丛上的交换结合 Frobenius 乘积 $\star$、平行单位向量场 $e$（$\nabla e = 0$）以及满足 $\nabla(\nabla E)=0$、$\mathcal{L}_E g = (2-d_F)g$、$\mathcal{L}_E(\star)=\star$ 的 Euler 向量场 $E$（量子上同调中 $d_F = \dim_{\mathbb{C}} X$），且三阶张量 $c(X,Y,Z)\coloneqq g(X\star Y,Z)$ 满足**势性**（$\nabla_W c(X,Y,Z)$ 全对称，局部等价于 $c_{abc} = \partial_a\partial_b\partial_c F_0$）。在切丛 $TM$ 上引入单参数**Dubrovin 变形联络**（Dubrovin connection）：

$$
\nabla^\lambda_X Y \coloneqq \nabla_X Y + \lambda\, X \star Y \qquad (\lambda \in {\mathbb{C}}). \tag{19.12}
$$

> [!IMPORTANT] 命题 19.8（Dubrovin 联络的平坦性等价于 WDVV 方程）
> 设 $(M, g)$ 为平坦复流形，切丛上配有满足 Frobenius 对称性 $g(X\star Y, Z) = g(X, Y\star Z)$ 的交换乘积 $\star$。则变形联络 (19.12) 对所有 $\lambda \in {\mathbb{C}}$ 均无挠且平坦，当且仅当 $\star$ 同时满足势性与结合律（即 WDVV 方程）。

**证明.** 由 $\nabla$ 无挠与 $\star$ 交换，挠率 $T^{\nabla^\lambda}(X,Y) = \nabla^\lambda_X Y - \nabla^\lambda_Y X - [X,Y] = \lambda(X\star Y - Y\star X) = 0$。取 $g$ 的平直坐标基 $\{\partial_a\}$（其中 $\nabla_{\partial_a}\partial_b = 0$ 且 $[\partial_a,\partial_b]=0$），计算曲率算子 $R^{\nabla^\lambda}(\partial_a, \partial_b)\partial_c = [\nabla^\lambda_{\partial_a}, \nabla^\lambda_{\partial_b}]\partial_c$：

$$
\begin{aligned}
R^{\nabla^\lambda}(\partial_a, \partial_b)\partial_c
  &= \lambda\bigl(\partial_a(\partial_b \star \partial_c) - \partial_b(\partial_a \star \partial_c)\bigr) \\
  &\quad + \lambda^2\bigl(\partial_a \star (\partial_b \star \partial_c) - \partial_b \star (\partial_a \star \partial_c)\bigr).
\end{aligned}
$$

曲率对一切 $\lambda \in {\mathbb{C}}$ 恒为零，当且仅当 $\lambda^1$ 与 $\lambda^2$ 项系数分别消失：与 $\partial_d$ 作 $g$-内积后，$\lambda^1$ 项为零等价于 $\partial_a c_{bcd} = \partial_b c_{acd}$（即势性）；利用交换律重写 $\partial_a \star (\partial_b \star \partial_c) = (\partial_b \star \partial_c) \star \partial_a$，$\lambda^2$ 项为零恰等价于乘积 $\star$ 的结合律，从而与 WDVV 方程 (19.11) 完全等价。 $\blacksquare$

这一平坦联络把 WDVV 方程嵌入了经典可积系统的等单值形变框架（呼应第 2 章 Lax 对与零曲率方程），相应的平直坐标可由 Givental 大 $J$-函数得到。按下节首项为 $1$ 的归一化，其分量满足 $\hbar\,\partial_a\partial_b J=\sum_c (\star_t)_{ab}^{c}\partial_c J$，故这些分量的微分是 $\lambda=1/\hbar$ 时的平行余向量。作为 WDVV 方程威力的经典示范，下面完整推导复射影平面 $\mathbb{CP}^2$ 上所有次数的有理曲线枚举递推公式。

> [!IMPORTANT] 定理 19.9（Kontsevich 平面有理曲线计数递推公式）
> 记 $N_d \coloneqq \langle [\mathrm{pt}]^{\otimes (3d-1)}\rangle_{0,d}^{\mathbb{CP}^2}$ 为 $\mathbb{CP}^2$ 中经过 $3d-1$ 个一般点的 $d$ 次有理曲线条数（$d \ge 1$）。以 $N_1 = 1$（两点唯一确定一条直线）为初值，对一切 $d \ge 2$ 成立递推关系
>
> $$
> N_d = \sum_{\substack{d_1 + d_2 = d \\ d_1, d_2 \ge 1}}
>   N_{d_1} N_{d_2} \left[
>     d_1^2 d_2^2 \binom{3d - 4}{3d_1 - 2}
>     - d_1^3 d_2 \binom{3d - 4}{3d_1 - 1}
>   \right]. \tag{19.13}
> $$

**证明.** 取 $H^*(\mathbb{CP}^2;{\mathbb{Q}})$ 的基 $T_0 = 1,\, T_1 = H,\, T_2 = H^2 = [\mathrm{pt}]$，Poincaré 配对及其逆为反对角阵 $g_{ab} = g^{ab} = \delta_{a+b,2}$。写 $\gamma = t^0 T_0 + t^1 T_1 + t^2 T_2$，经典三次项为 $\frac{1}{6}\int_{\mathbb{CP}^2} \gamma^3 = \frac{1}{2}(t^0)^2 t^2 + \frac{1}{2} t^0 (t^1)^2$。对 $d \ge 1$ 量子项，由弦公理不含 $t^0$；由例 19.5，$T_2$ 恰出现 $3d-1$ 次；由除子公理，每次插入 $T_1=H$ 贡献因子 $d$，求和指数化为 $e^{d t^1}$。将 Novikov 变量 $q$ 吸收进 $e^{t^1}$，零亏格势函数精确化为

$$
F_0(t^0, t^1, t^2) = \frac{1}{2}(t^0)^2 t^2 + \frac{1}{2} t^0 (t^1)^2 + \Phi(t^1, t^2),
  \quad
  \Phi(t^1, t^2) \coloneqq \sum_{d=1}^\infty N_d \frac{(t^2)^{3d-1}}{(3d-1)!}\, e^{d t^1}.
$$

计算三阶偏导：含下标 $0$ 的非零项仅有 $F_{002} = F_{011} = 1$，不含下标 $0$ 的均等于 $\Phi$ 的相应偏导。取 $(a,b,c,d) = (1,1,2,2)$ 代入 WDVV 方程 (19.11)（$g^{ef} = \delta_{e+f,2}$），得

$$
F_{110} F_{222} + F_{111} F_{122} + F_{112} F_{022}
  = F_{120} F_{212} + F_{121} F_{112} + F_{122} F_{012},
$$

代入 $F_{110}=1$ 与 $F_{022}=F_{120}=F_{012}=0$ 即化为非线性偏微分方程

$$
\Phi_{222} = (\Phi_{112})^2 - \Phi_{111}\Phi_{122}. \tag{19.14}
$$

逐项求导（注意 $d=1$ 项对 $t^2$ 为二次，其三阶 $t^2$-偏导为零）：

$$
\begin{aligned}
\Phi_{222} &= \sum_{d=2}^\infty N_d \frac{(t^2)^{3d-4}}{(3d-4)!}\, e^{d t^1},
  &\Phi_{112} &= \sum_{d=1}^\infty d^2 N_d \frac{(t^2)^{3d-2}}{(3d-2)!}\, e^{d t^1}, \\
  \Phi_{111} &= \sum_{d=1}^\infty d^3 N_d \frac{(t^2)^{3d-1}}{(3d-1)!}\, e^{d t^1},
  &\Phi_{122} &= \sum_{d=1}^\infty d N_d \frac{(t^2)^{3d-3}}{(3d-3)!}\, e^{d t^1}.
\end{aligned}
$$

在式 (19.14) 两端比较 $\frac{(t^2)^{3d-4}}{(3d-4)!} e^{d t^1}$（$d \ge 2$）的系数：因 $(3d_1-2)+(3d_2-2)=3d-4$ 且 $(3d_1-1)+(3d_2-3)=3d-4$，两项乘积自然产生二项式系数 $\binom{3d-4}{3d_1-2}$ 与 $\binom{3d-4}{3d_1-1}$，由此即证式 (19.13)。 $\blacksquare$

#### 例 19.10（射影平面 $\mathbb{CP}^2$ 的低次有理曲线数与 $QH^*(\mathbb{CP}^2)$）

由式 (19.13) 与初值 $N_1 = 1$，可逐项导出前六次平面有理曲线数：

- $d=2$：$N_2 = N_1^2\bigl[\binom{2}{1} - \binom{2}{2}\bigr] = 1$（五点确定唯一圆锥曲线）；
- $d=3$：$N_3 = 1\cdot\bigl[4\binom{5}{1} - 2\binom{5}{2}\bigr] + 1\cdot\bigl[4\binom{5}{4} - 8\binom{5}{5}\bigr] = 0 + 12 = 12$（经八个一般点的节点三次曲线恰有 $12$ 条，吻合经典射影几何）；
- $d=4, 5, 6$：依次得 $N_4 = 620$、$N_5 = 87304$、$N_6 = 26312976$。

此外，令 $t^0 = t^2 = 0$，只留三点不变量，因 $\langle H, H^2, H^2\rangle_{0,1}^{\mathbb{CP}^2} = N_1 = 1$，小量子积给出 $H \star H = H^2$ 与 $H \star H^2 = q$。以下射影空间的小量子积均只含有限项，取多项式系数环 ${\mathbb{C}}[q]$（按 Novikov 环完备化时改用 ${\mathbb{C}}[[q]]$），从而 $QH^*(\mathbb{CP}^2) \cong {\mathbb{C}}[H, q]/(H^3 - q)$。

## 19.3 经典镜像对称：Calabi–Yau 周期与五次超曲面

对于上同调由除子类生成的 Fano 簇（如 $\mathbb{CP}^2$），WDVV 方程足以由有限个初值递归决定全部零亏格曲线数；但对三维 Calabi–Yau 流形（$c_1(TX)=0$），维数选择律使量子修正只出现在三个指标均为除子的 $\Phi_{ijk}$ 中，$(T_i \star_t T_j) \star_t T_k$ 对 $i,j,k$ 自动对称，WDVV 方程对曲线数不给出任何约束。经典镜像对称通过将 A-模型的曲线计数转化为镜像流形 B-模型的复结构周期积分，突破了这一计算壁垒。

> [!NOTE] 定义 19.11（Calabi–Yau 流形、Hodge 镜像翻转与 Batyrev 反射多面体）
> 紧致 Kähler 复 $n$-维流形 $X$ 称为**Calabi–Yau 流形**，若其典范丛平凡（$K_X \cong {\mathcal{O}}_X$，等价于存在处处非零全纯 $n$-形式 $\Omega$）且对 $0 < i < n$ 有 $H^i(X, {\mathcal{O}}_X) = 0$（参看卷五第 18 章）。两个 Calabi–Yau $n$-维流形 $(X, X^\vee)$ 称为**镜像对**（mirror pair），若它们的 $A$-与 $B$-型拓扑场论等价，在 Hodge 数上体现为**Hodge 菱形镜像翻转**：
>
> $$
> h^{p,q}(X) = h^{n-p, q}(X^\vee), \qquad 0 \le p, q \le n. \tag{19.15}
> $$
>
> 特别地，当 $n=3$ 时，$h^{1,1}(X) = h^{2,1}(X^\vee)$、$h^{2,1}(X) = h^{1,1}(X^\vee)$，且拓扑 Euler 示性数反号：$\chi(X) = 2(h^{1,1}(X)-h^{2,1}(X)) = -\chi(X^\vee)$。
>
> 系统构造镜像对的组合框架是**Batyrev 反射多面体**（reflexive polytope）构造：设 $M \cong {\mathbb{Z}}^d$ 与 $N = \operatorname{Hom}(M,{\mathbb{Z}})$ 为一对对偶格，以 $0$ 为内点的格多面体 $\Delta \subset M_{\mathbb{R}}$ 称为反射的，若其极对偶
>
> $$
> \Delta^\circ \coloneqq \bigl\{v \in N_{\mathbb{R}} : \langle m, v\rangle \ge -1,\ \forall m \in \Delta\bigr\} \tag{19.16}
> $$
>
> 亦为 $N_{\mathbb{R}}$ 中的格多面体（等价于 $\Delta$ 的每个余维一面到原点的格距均为 $1$，且 $(\Delta^\circ)^\circ = \Delta$）。在下文所需的 $d=4$ 情形，对 $\Delta^\circ$ 取极大射影 crepant 部分三角剖分，得环面簇 ${\mathbb{P}}_{\Delta^\circ}$ 中的一般反典范 Calabi–Yau 超曲面 $X_\Delta \subset {\mathbb{P}}_{\Delta^\circ}$；交换 $\Delta \leftrightarrow \Delta^\circ$ 给出候选镜像 $X_{\Delta^\circ} \subset {\mathbb{P}}_\Delta$。

在 $d=4$（三维 Calabi–Yau 超曲面）情形，Batyrev 证明了如下组合 Hodge 数公式（记 $\ell(\cdot)$ 为闭格点数，$\ell^*(\cdot)$ 为相对内格点数，$\theta, \theta^\circ$ 遍历对偶面）：

$$
\begin{aligned}
h^{1,1}(X_\Delta) &= \ell(\Delta^\circ) - 5 - \sum_{\dim\theta^\circ = 3}\ell^*(\theta^\circ)
    + \sum_{\dim\theta^\circ = 2}\ell^*(\theta^\circ)\ell^*(\theta), \\
  h^{2,1}(X_\Delta) &= \ell(\Delta) - 5 - \sum_{\dim\theta = 3}\ell^*(\theta)
    + \sum_{\dim\theta = 2}\ell^*(\theta)\ell^*(\theta^\circ).
\end{aligned}
$$

该对偶对称式自动保证 $h^{1,1}(X_\Delta) = h^{2,1}(X_{\Delta^\circ})$ 与 $h^{2,1}(X_\Delta) = h^{1,1}(X_{\Delta^\circ})$。对于五次三维超曲面 $X_5 \subset \mathbb{CP}^4$，$\Delta^\circ = \operatorname{conv}\{e_1,e_2,e_3,e_4,-e_1-e_2-e_3-e_4\} \subset N_{\mathbb{R}}$ 为 $\mathbb{CP}^4$ 的扇多面体，仅有 $5$ 个顶点与原点（$\ell(\Delta^\circ)=6$，诸面均无内格点），故 $h^{1,1}(X_5) = 6 - 5 = 1$。其极对偶 $\Delta \subset M_{\mathbb{R}}$ 是以 $(-1,-1,-1,-1)$ 及置换 $(4,-1,-1,-1)$ 为顶点的放大单纯形，含 $\ell(\Delta) = \binom{9}{4} = 126$ 个格点（恰对应 $5$ 元 $5$ 次单项式），每个 $3$-维面含 $\binom{4}{3}=4$ 个内格点，共计 $5\times 4 = 20$ 个，故 $h^{2,1}(X_5) = 126 - 5 - 20 = 101$，从而 $\chi(X_5) = -200$。交换 $\Delta \leftrightarrow \Delta^\circ$ 所得镜像族 $X_5^\vee$ 恰为 Greene–Plesser 商族的 crepant 消解：

$$
X_{5,\psi}^\vee \coloneqq \widetilde{\bigl\{x_1^5 + x_2^5 + x_3^5 + x_4^5 + x_5^5 - 5\psi\, x_1 x_2 x_3 x_4 x_5 = 0\bigr\} / G}, \tag{19.17}
$$

其中 $G \cong ({\mathbb{Z}}/5{\mathbb{Z}})^3$ 为保持 $\prod_{i=1}^5 x_i$ 不变的对角相位群模去整体射影缩放，其 Hodge 数为 $h^{1,1}(X_5^\vee)=101,\, h^{2,1}(X_5^\vee)=1,\, \chi(X_5^\vee)=+200$。

单参数复结构模空间（以 $z \coloneqq (5\psi)^{-5}$ 坐标化，大复结构极限位于 $z=0$）上的全纯 $3$-形式 $\Omega_z$ 由 $5\psi$ 倍的 Poincaré 留数显式构造，其沿三维闭链 $\gamma \in H_3(X_{5,\psi}^\vee;{\mathbb{Z}})$ 的周期 $\Pi_\gamma(z) \coloneqq \int_\gamma \Omega_z$ 满足四阶常微分方程。

> [!IMPORTANT] 定理 19.12（五次镜像族的 Picard–Fuchs 方程与 Yukawa 耦合）
> 记对数导数 $\theta \coloneqq z\frac{\mathrm{d}}{\mathrm{d} z}$。在五次镜像族 (19.17) 的大复结构坐标 $z = (5\psi)^{-5}$ 下：
>
> 1. 全纯 $3$-形式 $\Omega_z$ 的全部周期均满足四阶**Picard–Fuchs 方程** $\mathcal{L}_{\mathrm{PF}}\Pi(z) = 0$，其中
>
> $$
> \mathcal{L}_{\mathrm{PF}}
>     \coloneqq \theta^4 - 5z(5\theta + 1)(5\theta + 2)(5\theta + 3)(5\theta + 4). \tag{19.18}
> $$
>
>   在正则奇点 $z=0$（最大幂幺单值点，指标方程 $\rho^4=0$）处，唯一归一化全纯基本周期与一对数周期为
>
> $$
> \begin{align*}
> \varpi_0(z) &= \sum_{n=0}^\infty \frac{(5n)!}{(n!)^5}\, z^n, \tag{19.19} \\
>     \varpi_1(z) &= \varpi_0(z)\ln z + 5\sum_{n=1}^\infty \frac{(5n)!}{(n!)^5}(H_{5n} - H_n)\, z^n, \tag{19.20}
> \end{align*}
> $$
>
>   其中 $H_m \coloneqq \sum_{j=1}^m \frac{1}{j}$ 为第 $m$ 个调和数。
> 2. 经经典三次交数 $\kappa = \int_{X_5} H^3 = 5$ 归一化后，B-模型未规范化 Yukawa 耦合 $K_{zzz} \coloneqq -\int_{X_5^\vee} \Omega_z \wedge \partial_z^3 \Omega_z$ 具有闭式表达
>
> $$
> K_{zzz} = \frac{5}{z^3(1 - 3125 z)}. \tag{19.21}
> $$

**证明.** (1) 设 Frobenius 形式级数 $\varpi(z;\rho) \coloneqq \sum_{n=0}^\infty c_n(\rho)\, z^{n+\rho}$，其中 $c_n(\rho) \coloneqq \frac{\prod_{k=1}^{5n}(5\rho + k)}{\prod_{k=1}^n (\rho + k)^5}$（$c_0(\rho) \equiv 1$）。直接检验递推比值：

$$
\frac{c_{n+1}(\rho)}{c_n(\rho)}
  = \frac{5(n+\rho+1)\prod_{j=1}^4(5n+5\rho+j)}{(n+\rho+1)^5}
  = \frac{5\prod_{j=1}^4(5(n+\rho)+j)}{(n+\rho+1)^4}.
$$

因 $\theta(z^{n+\rho}) = (n+\rho)z^{n+\rho}$，将 $\mathcal{L}_{\mathrm{PF}}$ 作用到 $\varpi(z;\rho)$ 上，除 $n=0$ 项外全部逐项相消，故 $\mathcal{L}_{\mathrm{PF}}\,\varpi(z;\rho) = \rho^4\, z^\rho \equiv 0 \pmod{\rho^4}$。由此 $\varpi_k(z) \coloneqq \partial_\rho^k|_{\rho=0}\varpi(z;\rho)$（$k=0,1,2,3$）张成四维解空间：$k=0$ 给出 $c_n(0) = \frac{(5n)!}{(n!)^5}$，即式 (19.19)；对 $\ln c_n(\rho)$ 在 $\rho=0$ 求导得 $c_n'(0)/c_n(0) = \sum_{k=1}^{5n}\frac{5}{k} - 5\sum_{k=1}^n\frac{1}{k} = 5(H_{5n} - H_n)$，代入 $\varpi_1 = \partial_\rho|_{\rho=0}(z^\rho\sum c_n(\rho)z^n)$ 即证式 (19.20)。

再证全部周期满足同一方程。在 $x_5 = 1$ 的仿射片上，$\varpi_0$ 等于环面闭链上的周期

$$
\frac{1}{(2\pi i)^4}\oint_{|x_i|=1}\frac{\prod_{i=1}^4\mathrm{d} x_i/x_i}{1 - (5\psi)^{-1}\bigl(\prod_{i=1}^4 x_i^{-1}\bigr)\bigl(1 + \sum_{i=1}^4 x_i^5\bigr)}
  = \sum_{n=0}^\infty \frac{(5n)!}{(n!)^5}(5\psi)^{-5n}
$$

（$\abs{\psi}$ 充分大时展开几何级数并取常数项）。因 $\dim H^3(X_5^\vee;{\mathbb{C}}) = 2 + 2h^{2,1}(X_5^\vee) = 4$，$\Omega_z$ 的全部周期满足一个阶数不超过 $4$ 的有理函数系数线性方程（由 Gauss–Manin 联络给出），它零化 $\varpi_0$；而超几何算子 $\mathcal{L}_{\mathrm{PF}}$ 在 $z = 0$ 与 $z = \infty$ 处的指标 $0$ 与 $\frac{j}{5}$（$1 \le j \le 4$）之差均非整数，故不可约，零化 $\varpi_0$ 的方程必被它右整除，两方程因而一致。

(2) 令 $u = \ln z$（$\theta = \frac{\mathrm{d}}{\mathrm{d} u}$）及 $K(u) \coloneqq -\int_{X_5^\vee} \Omega_z \wedge \theta^3\Omega_z = z^3 K_{zzz}$。由 Griffiths 横截性 $\theta^k\Omega_z \in F^{3-k}H^3(X_5^\vee;{\mathbb{C}})$，对 $k=0,1,2$ 有 $\int \Omega_z \wedge \theta^k\Omega_z = 0$。对 $k=2$ 连续两次求 $\theta$-导数并利用 $3$-形式反对称性（$\theta^2\Omega_z \wedge \theta^2\Omega_z = 0$），依次得 $\int \theta\Omega_z \wedge \theta^2\Omega_z = K$ 与 $\int \theta\Omega_z \wedge \theta^3\Omega_z = \theta K$；再对 $K$ 求导得 $\theta K = -\theta K - \int \Omega_z \wedge \theta^4\Omega_z$，即 $2\,\theta K = -\int \Omega_z \wedge \theta^4\Omega_z$。将 Picard–Fuchs 方程 (19.18) 展开为

$$
(1 - 3125z)\theta^4\Omega_z = 3125z\bigl(2\,\theta^3\Omega_z + \tfrac{7}{5}\theta^2\Omega_z + \tfrac{2}{5}\theta\Omega_z + \tfrac{24}{625}\Omega_z\bigr)
$$

（因 $\frac{1+2+3+4}{5}=2$），左楔 $\Omega_z$ 积分并由 Griffiths 横截性消去低阶项，得 $(1 - 3125z)\int \Omega_z \wedge \theta^4\Omega_z = -2\cdot 3125z\, K$。联立 $2\,\theta K = -\int \Omega_z\wedge\theta^4\Omega_z$ 即得 $\theta\ln\bigl((1-3125z)K\bigr)=0$，由经典极限 $\lim_{z\to 0}K(\ln z)=\int_{X_5}H^3=5$ 定出 $K(u)=\frac{5}{1-3125z}$ 与式 (19.21)。 $\blacksquare$

由式 (19.19) 与 (19.20) 在选定的对数分支上定义复化 Kähler 坐标——即**镜像映射**（mirror map）：

$$
t(z) \coloneqq \frac{\varpi_1(z)}{\varpi_0(z)} = \ln z + \frac{\widetilde{\varpi}_1(z)}{\varpi_0(z)},
  \quad
  q(z) \coloneqq e^{t(z)} = z\exp\!\left(\frac{\widetilde{\varpi}_1(z)}{\varpi_0(z)}\right), \tag{19.22}
$$

绕原点一周，$t$ 增加 $2\pi i$，而 $q$ 单值。这里 $\widetilde{\varpi}_1(z) \coloneqq \varpi_1(z) - \varpi_0(z)\ln z$ 为 $z=0$ 处的无常数项全纯级数。将 B-模型 Yukawa 耦合施以全纯规范变换 $\Omega_z \mapsto \Omega_z/\varpi_0(z)$（带来因子 $\varpi_0^{-2}$）与坐标变换 $z \mapsto t(z)$（带来 $(\frac{\mathrm{d} z}{\mathrm{d} t})^3 = z^3(\frac{\mathrm{d} t}{\mathrm{d}\ln z})^{-3}$），便导出著名的 Candelas–de la Ossa–Green–Parkes 镜像预测，随后由 Givental 与 Lian–Liu–Yau 给出严格数学证明。

> [!IMPORTANT] 定理 19.13（五次三维超曲面镜像定理与 Givental / Lian–Liu–Yau 证明纲要）
> 在镜像映射 (19.22) 的逆变换 $z = z(q)$ 下，五次三维超曲面 $X_5 \subset \mathbb{CP}^4$ 的 A-模型零亏格量子 Yukawa 耦合 $K_{ttt}(q) \coloneqq \frac{\mathrm{d}^3 F_0}{\mathrm{d} t^3}$ 与规范化 B-模型 Yukawa 耦合完全一致：
>
> $$
> \begin{aligned}
> K_{ttt}(q)
>   &= \frac{5}{\varpi_0(z)^2(1 - 3125z)}\left(\frac{\mathrm{d} t}{\mathrm{d} \ln z}\right)^{-3}\Bigg|_{z=z(q)} \\
>   &= 5 + \sum_{d=1}^\infty d^3 N_{0,d}\, q^d
>    = 5 + \sum_{k=1}^\infty \frac{n_k k^3 q^k}{1 - q^k},
> \end{aligned} \tag{19.23}
> $$
>
> 其中 $N_{0,d} \coloneqq \langle\rangle_{0,d}^{X_5} \in {\mathbb{Q}}$ 为零亏格 $d$ 次 GW 不变量，$n_k \in {\mathbb{Z}}$ 为按多覆叠关系 $N_{0,d} = \sum_{k\mid d} n_k/(d/k)^3$ 定义的零亏格瞬子数。其整性是另一个定理，也不能由此断言任意次数的瞬子数都直接计数孤立光滑曲线。

**证明纲要（Givental $I/J$-函数与等变局域化策略）.** (1) **引入 $J$-函数与超几何 $I$-函数**：在除子方向取 $q=e^t$，$F_0(t)=5t^3/6+\sum_{d\ge1}N_{0,d}q^d$，以单点后代 GW 不变量定义取值于 $H^*(X_5;{\mathbb{Q}})[t][[\hbar^{-1}, q]]$ 的**Givental $J$-函数**：

$$
\begin{aligned}
J_{X_5}(t,\hbar)
  &\coloneqq e^{tH/\hbar}\left(1 + \sum_{d\ge 1} q^d \sum_{a,b} g^{ab}
    \left\langle\frac{T_a}{\hbar(\hbar - \psi_1)}\right\rangle_{0,d}^{X_5} T_b\right) \\
  &= 1 + \frac{t}{\hbar}H + \frac{\partial_t F_0}{5\hbar^2}H^2
    + \frac{t\partial_t F_0 - 2F_0}{5\hbar^3}H^3,
\end{aligned}
$$

其中利用了 $g^{12}=g^{03}=\frac{1}{5}$、除子公理 $\langle H\rangle_{0,d} = d N_{0,d}$ 及膨胀方程 $\langle \psi_1\rangle_{0,d} = -2 N_{0,d}$。另一方面，在 B-侧以超几何级数定义**$I$-函数**：

$$
I_{X_5}(z,\hbar) \coloneqq e^{H\ln z/\hbar}\sum_{n=0}^\infty z^n
  \frac{\prod_{k=1}^{5n}(5H + k\hbar)}{\prod_{k=1}^n(H + k\hbar)^5} \pmod{H^4}, \tag{19.24}
$$

其关于 $H/\hbar$ 的展开系数依次为 $\varpi_0(z),\, \varpi_1(z),\, \frac{1}{2}\varpi_2(z),\, \frac{1}{6}\varpi_3(z)$，故 $I_{X_5}$ 恰为量子化 Picard–Fuchs 方程的解。

(2) **凸障碍丛提升与图空间等变局域化**：对 $\mathbb{CP}^4$ 上稳定映射，线丛 ${\mathcal{O}}(5)$ 的拉回无高阶上同调，构成秩 $5d+1$ 的凸向量丛 $\mathcal{E}_d \coloneqq R^0\pi_{\mathcal{C},*} f^*{\mathcal{O}}_{\mathbb{CP}^4}(5)$，满足量子 Lefschetz 恒等式 $i_*[\overline{{\mathcal{M}}}_{0,n}(X_5,d)]^{\mathrm{vir}} = e(\mathcal{E}_d) \cap [\overline{{\mathcal{M}}}_{0,n}(\mathbb{CP}^4, d)]$。进而引入图模空间 $G_d \coloneqq \overline{{\mathcal{M}}}_{0,0}(\mathbb{CP}^4 \times \mathbb{CP}^1, (d,1))$，使 $({\mathbb{C}}^\times)^5$ 作用于 $\mathbb{CP}^4$，另一个 ${\mathbb{C}}^\times$ 旋转 $\mathbb{CP}^1$，其等变参数为 $\hbar$。

(3) **等变递推唯一性与镜像变换**：Givental 的局域化论证将等变 $J$-函数归结为三项条件，即不动点处的留数递推、由图空间积分得到的二次表达式的多项式性，以及 $\hbar\to\infty$ 时的渐近初值。这三项条件唯一确定级数。等变 $I$-函数满足相同的递推与多项式性，作标量归一化、坐标变换和等变指数修正即可匹配渐近初值。在非等变极限中只需除去首项 $\varpi_0(z)$ 并将 $H/\hbar$ 的系数作为新坐标 $t(z)=\varpi_1/\varpi_0$，得到

$$
J_{X_5}\bigl(t(z), \hbar\bigr) = \frac{I_{X_5}(z, \hbar)}{\varpi_0(z)}.
$$

比较 $H^2/\hbar^2$ 和 $H^3/\hbar^3$ 的系数可知，令 $u=\ln z$、$w=\varpi_0$，将周期除以 $w$ 并换元到 $t$，便得到四个解 $1,t,f=F_0'/5,h=(tF_0'-2F_0)/5$（撇号表示对 $t$ 求导）。原方程关于 $u$ 的最高阶项归一化后，三阶项系数为 $-2\cdot3125z/(1-3125z)$，故由 Abel 恒等式，四个原周期的 Wronskian 为 $C/(1-3125z)^2$。每个解除以 $w$ 并换元到 $t$，行列式相应乘以 $w^{-4}(\mathrm{d} t/\mathrm{d} u)^{-6}$。另一方面，$h''=t f''$，故

$$
\operatorname{Wr}_t(1,t,f,h)=f''h'''-f'''h''=(f'')^2
  =\left(\frac{\partial_t^3 F_0}{5}\right)^2.
$$

由 $z\to0$ 时 $w,\mathrm{d} t/\mathrm{d} u,f''$ 均趋于 $1$，得到 $C=1$ 并确定平方根分支，即得式 (19.23)。 $\blacksquare$

#### 例 19.14（五次超曲面的前四阶瞬子数提取）

由式 (19.19)–(19.20) 展开前几项得

$$
\begin{aligned}
\varpi_0(z) &= 1 + 120z + 113400z^2 + 168168000z^3 + O(z^4), \\
  \widetilde{\varpi}_1(z) &= 770z + 810225z^2 + \tfrac{3745679000}{3}z^3 + O(z^4),
\end{aligned}
$$

由此得镜像映射 $q(z) = z + 770z^2 + 1014275z^3 + O(z^4)$ 及其逆 $z(q) = q - 770q^2 + 171525q^3 + O(q^4)$。取 $d=1$ 阶：由 $\varpi_0^{-2} = 1 - 240z + O(z^2)$、$(1-3125z)^{-1} = 1 + 3125z + O(z^2)$ 与 $(\frac{\mathrm{d} t}{\mathrm{d}\ln z})^{-3} = 1 - 2310z + O(z^2)$，相乘立得 $K_{ttt}(q) = 5\bigl(1 + (3125 - 240 - 2310)q + O(q^2)\bigr) = 5 + 2875q + O(q^2)$，从而 $n_1 = N_{0,1} = 2875$（吻合一般五次超曲面上恰含 $2875$ 条直线的 Schubert 计数）。继续展开至 $q^4$ 阶并经 Aspinwall–Morrison 剥离，依次得 $n_1 = 2875$、$n_2 = 609250$、$n_3 = 317206375$、$n_4 = 242467530000$。

> [!WARNING] GW 有理不变量、多覆叠贡献与 BPS 整数不变量的区分
> 1. **切勿将零亏格 GW 不变量 $N_{0,d}$ 直接等同于瞬子数 $n_d$**：在三维 Calabi–Yau 流形中，一条法丛为 ${\mathcal{O}}(-1)\oplus{\mathcal{O}}(-1)$ 的刚性光滑曲线 $C \cong \mathbb{CP}^1$ 允许任意 $k$ 次分支覆叠 $f \colon \mathbb{CP}^1 \to C$。该 $k$ 重覆叠模空间 $\overline{{\mathcal{M}}}_{0,0}(\mathbb{CP}^1, k)$ 维数为 $2k-2$，障碍丛 $R^1\pi_* f^*({\mathcal{O}}(-1)^{\oplus 2})$ 秩为 $2k-2$，其 Euler 类积分恰为 $\frac{1}{k^3}$（**Aspinwall–Morrison 多覆叠公式**）。因此 $N_{0,d} = \sum_{k\mid d} n_{d/k}/k^3$ 一般是真有理数：例如五次超曲面在 $d=2$ 时 $N_{0,2} = 609250 + \frac{2875}{8} = \frac{4876875}{8}$。更隐蔽的是 $d=5$ 时 $N_{0,5} = 229305888887648$ 因 $5^3 = 125 \mid 2875$ 恰好为整数，但仍须减去 $\frac{2875}{125} = 23$ 方得真实五次瞬子数 $n_5 = 229305888887625$。
> 2. **全亏格 Gopakumar–Vafa（BPS）整性结构**：将全部亏格的自由能按弦耦合 $\lambda$ 组织，Gopakumar–Vafa 公式给出
>
> $$
> \sum_{g\ge 0}\sum_{\beta\neq 0} N_{g,\beta}\,\lambda^{2g-2} q^\beta
>     = \sum_{g\ge 0}\sum_{\beta\neq 0}\sum_{k=1}^\infty
>     \frac{n_{g,\beta}}{k}\left(2\sin\frac{k\lambda}{2}\right)^{2g-2} q^{k\beta},
> $$
>
>   其中 $n_{g,\beta} \in {\mathbb{Z}}$ 是 BPS 态计数不变量；取 $\lambda^{-2}$ 首项即退化回 Aspinwall–Morrison 公式 $N_{0,\beta} = \sum_{k\mid\beta} n_{0,\beta/k}/k^3$。
> 3. **Fano 流形没有紧致 Calabi–Yau 镜像**：当 $c_1(TX) > 0$ 时，A-模型的轴矢 $U(1)_A$ 对称被量子反常破缺为离散群，故镜像侧不能是纯 Calabi–Yau $\sigma$-模型，而是非紧空间（环面 Fano 情形为代数环面 $({\mathbb{C}}^\times)^n$）上的 Landau–Ginzburg 模型，由非齐次超势显式破缺 $U(1)_V$ 对称。

## 19.4 SYZ 对偶、Landau–Ginzburg 与同调镜像对称（HMS）

经典镜像对称将两类流形的上同调与周期数匹配起来，而几何、场论与范畴三个层面共同揭示了镜像对偶的深层生成机制。设 $(X, \omega, \Omega)$ 为取 Ricci 平坦度量的 Calabi–Yau $n$-维流形，全纯体积形式按 $\frac{\omega^n}{n!} = (-1)^{n(n-1)/2}(\frac{i}{2})^n \Omega \wedge \overline{\Omega}$ 归一化。紧致无边的实 $n$-维定向子流形 $L \subset X$ 称为相位 $\theta_0 \in {\mathbb{R}}/2\pi{\mathbb{Z}}$ 的**特殊拉格朗日子流形**（special Lagrangian submanifold），若满足

$$
\omega|_L = 0, \qquad \operatorname{Im}\bigl(e^{-i\theta_0}\Omega\bigr)\big|_L = 0,\qquad \operatorname{Re}(e^{-i\theta_0}\Omega)|_L>0. \tag{19.25}
$$

此时 $\operatorname{Re}(e^{-i\theta_0}\Omega)$ 为校准形式，故 $L$ 在同调类中体积最小；由 McLean 形变定理，其光滑形变空间实维数等于 $b_1(L)$。**Strominger–Yau–Zaslow（SYZ）猜想**指出：在大复结构极限附近，紧致 Calabi–Yau 流形 $X$ 容许特殊拉格朗日环面纤维化 $\pi \colon X \to B$，底空间 $B$ 在奇异纤维的判别集 $\Delta$ 之外带有整仿射结构（在常用的极限模型中 $\Delta$ 为实余维 $2$）。在光滑底域 $B_0 \coloneqq B \setminus \Delta$ 上，镜像开部 $X_0^\vee$ 由**逐纤维对偶环面**（即 $L_b$ 上平坦 $U(1)$-线丛的模空间）给出：

$$
X_0^\vee \coloneqq \bigcup_{b \in B_0} H^1(L_b; {\mathbb{R}}/{\mathbb{Z}})
  = \bigcup_{b \in B_0} \operatorname{Hom}\bigl(\pi_1(L_b), U(1)\bigr). \tag{19.26}
$$

半平坦近似通过对纤维 $L_b \cong T^n$ 施行 T-对偶互换辛结构与复结构，而在光滑底域上也可出现纤维围出 Maslov 指标为零的伪全纯盘的墙。跨墙时须修正局部坐标的粘合（参见 Gross–Siebert 散射图），再处理奇异纤维附近的紧化。在物理场论中，将 T-对偶推广到二维 $\mathcal{N}=(2,2)$ **规范线性 $\sigma$-模型**（GLSM），可直接推出环面簇及其超曲面的镜像 Landau–Ginzburg 超势。

> [!IMPORTANT] 命题 19.15（二维 T-对偶与 Hori–Vafa 超势镜像构造）
> 1. **圆周 T-对偶**：略去仅依赖半径及 Euler 示性数的归一化因子，二维闭定向曲面 $W$ 上半径为 $R$ 的圆周目标 $\sigma$-模型 $S_\phi = \frac{1}{4\pi}\int_W R^2 |\mathrm{d}\phi|^2\,\mathrm{d}\mathrm{vol}_W$（$\phi \sim \phi + 2\pi$）等价于半径为 $1/R$ 的对偶圆周模型 $S_\vartheta = \frac{1}{4\pi}\int_W R^{-2}|\mathrm{d}\vartheta|^2\,\mathrm{d}\mathrm{vol}_W$（$\vartheta \sim \vartheta + 2\pi$），且欧氏路径积分中的对偶关系 $R\,\mathrm{d}\phi = \frac{i}{R}*\mathrm{d}\vartheta$ 互换动量与缠绕数。在 $\mathcal{N}=(2,2)$ 超空间中，该对偶把柱面 ${\mathbb{C}}^\times = {\mathbb{R}} \times S^1$ 上的手征超场 $\Phi$ 映为扭曲手征超场 $Y \sim Y + 2\pi i$。
> 2. **Hori–Vafa 对偶**：考虑以 $U(1)^k$ 为规范群、含 $N$ 个电荷矩阵为 $(Q_i^a)$（$1\le i\le N,\, 1\le a\le k$）的手征物质场与复化 Fayet–Iliopoulos 参数 $t^a = r^a - i\theta^a$ 的 GLSM。取光滑环面簇的标准商表示，规范群在非空矩映射水平集上自由作用，其经典 Higgs 支为 $N-k$ 维环面簇 $X = \{\sum_i Q_i^a |\phi_i|^2 = r^a\}/U(1)^k$。对各物质场相位施行 T-对偶并计入涡旋瞬子动力学修正，得到精确对偶扭曲超势：
>
> $$
> \widetilde{W} = \sum_{a=1}^k \Sigma_a\left(\sum_{i=1}^N Q_i^a Y_i - t^a\right)
>     + \mu \sum_{i=1}^N e^{-Y_i}. \tag{19.27}
> $$
>
>   在低能极限积出规范场强 $\Sigma_a$ 得约束 $\sum_{i=1}^N Q_i^a Y_i = t^a$。取电荷映射 ${\mathbb{Z}}^N\to{\mathbb{Z}}^k$ 的整数核的一组基 $(v_i^A)_{i=1}^N$（$A=1,\dots,N-k$），满足 $\sum_{i=1}^N v_i^A Q_i^a = 0$。其各行 $v_i=(v_i^A)_{A=1}^{N-k}$ 为扇射线的本原生成元，以 $Y_i = \sum_A v_i^A \Theta_A + t_i$（其中 $\sum_i Q_i^a t_i = t^a$）参数化解空间 $({\mathbb{C}}^\times)^{N-k}$，得环面簇 $X$ 的**Landau–Ginzburg 镜像超势**（取 $\mu=1,\, x_A \coloneqq e^{\Theta_A}$）：
>
> $$
> W(x_1,\dots,x_{N-k}) = \sum_{i=1}^N e^{-t_i} \prod_{A=1}^{N-k} x_A^{-v_i^A}. \tag{19.28}
> $$

**证明.** (1) 引入辅助 $1$-形式场 $B$ 与一阶作用量 $S'[B,\phi] \coloneqq \frac{1}{2\pi}\int_W \bigl(\frac{1}{2R^2}\, B \wedge *B + i\, B \wedge \mathrm{d}\phi\bigr)$。先对 $B$ 配方积分，极值方程 $B = i R^2 *\mathrm{d}\phi$ 代回立即还原 $S_\phi$。交换积分次序先对 $\phi$ 路径积分：在亏格 $g$ 曲面 $W$ 上取辛整周期基 $\omega_1,\dots,\omega_{2g}$（交数矩阵 $J_{ij} = \int_W \omega_i \wedge \omega_j \in \mathrm{Sp}_{2g}({\mathbb{Z}})$），周期场分解为 $\mathrm{d}\phi = \mathrm{d}\phi_0 + 2\pi\sum_{i=1}^{2g} n_i \omega_i$（$n_i \in {\mathbb{Z}}$）。对单值部 $\phi_0$ 积分迫使 $\mathrm{d} B = 0$，故 $B = \mathrm{d}\vartheta_0 + \sum_i a_i \omega_i$；耦合项化为 $i\sum_{i,j} a_i J_{ij} n_j$。由 Poisson 求和 $\sum_{n\in{\mathbb{Z}}} e^{i a n} = 2\pi\sum_{m\in{\mathbb{Z}}}\delta(a - 2\pi m)$ 及 $\det J = 1$，对所有整数 $n_j$ 求和强迫 $a_i \in 2\pi{\mathbb{Z}}$，从而 $B = \mathrm{d}\vartheta$ 为 $2\pi$-周期标量场 $\vartheta$ 的微分，代回 $S'$ 即得半径 $1/R$ 的作用量 $S_\vartheta$。

(2) 在超空间中将每个复场 $\Phi_i$ 的极角施行上述 T-对偶并保留规范耦合，经典层级产生 Lagrange 乘子项 $\sum_a \Sigma_a(\sum_i Q_i^a Y_i - t^a)$；二维规范理论中单位磁通涡旋在每个 $Y_i$ 方向贡献单瞬子手征项 $\mu e^{-Y_i}$，由全纯性与 $R$-荷守恒知式 (19.27) 在非微扰层级无更高阶修正。红外区 $e \to \infty$ 时重模 $\Sigma_a$ 解耦，变分 $\partial_{\Sigma_a}\widetilde{W}=0$ 严格施加线性约束 $\sum_i Q_i^a Y_i = t^a$，将 $Y_i = \sum_A v_i^A \Theta_A + t_i$ 代入 $\sum_i e^{-Y_i}$ 即得式 (19.28)。 $\blacksquare$

当 $X = \mathbb{CP}^{N-1}$ 时，单规范群 $U(1)$ 配以 $N$ 个电荷 $Q_i = 1$ 的手征场，约束 $\sum_{i=1}^N Y_i = t$，令 $x_j \coloneqq e^{-Y_j}$（$1\le j \le N-1$）与 $q \coloneqq e^{-t}$，式 (19.28) 立即给出 $\mathbb{CP}^{N-1}$ 的镜像 Landau–Ginzburg 超势（仿射 $A_{N-1}$ Toda 势）：

$$
W(x_1,\dots,x_{N-1}) = x_1 + \cdots + x_{N-1} + \frac{q}{x_1 \cdots x_{N-1}}, \tag{19.29}
$$

其临界点方程 $x_j \partial_{x_j} W = 0$ 导出 $x_1 = \cdots = x_{N-1} = q/(x_1\cdots x_{N-1})$，即 $x_1^N = q$，固定 $q\in{\mathbb{C}}^\times$ 后，临界环 $\mathrm{Jac}(W)$ 恰好同构于小量子上同调环 $QH^*(\mathbb{CP}^{N-1}) \cong {\mathbb{C}}[H]/(H^N - q)$，且非退化临界点数 $N = \chi(\mathbb{CP}^{N-1})$。若进一步在 $\mathbb{CP}^{N-1}$ 中考察 $d$ 次超曲面，可在 GLSM 中引入一个电荷为 $-d$ 的手征场 $P$，并加入超势 $P G_d(\Phi)$ 以施加超曲面方程 $G_d=0$。此时对偶规范约束变为 $\sum_{i=1}^N Y_i - d Y_P = t$；经变量代换 $e^{-Y_i} = X_i^d$ 与 $e^{-Y_P} = e^{t/d} X_1\cdots X_N$（模去保持 $\prod X_i$ 不变的群 $({\mathbb{Z}}/d{\mathbb{Z}})^{N-1}$），便导出 Landau–Ginzburg 轨形超势 $W_{\mathrm{LG}} = \sum_{i=1}^N X_i^d + e^{t/d}\prod_{i=1}^N X_i$，当 $d = N = 5$ 时令 $e^{t/5}=-5\psi$，将 $W_{\mathrm{LG}}=0$ 射影化（此时对角 ${\mathbb{Z}}/5{\mathbb{Z}}$ 作用平凡）并作 crepant 消解，即得到 Greene–Plesser 五次镜像族 (19.17)。

将镜像对称从闭合弦态空间（上同调/周期）提升至开弦边界条件（A-膜与 B-膜），即得范畴层面的核心猜想。

> [!NOTE] 定义 19.16（Kontsevich 同调镜像对称（HMS）猜想）
> 对这里的 Calabi–Yau 辛流形 $(X, \omega_{\mathbb{C}})$，其**Fukaya 范畴** $\mathcal{F}uk(X, \omega_{\mathbb{C}})$ 是一个 $A_\infty$-范畴（详参卷五第 21 章）：对象为配备分次、自旋结构与平坦酉局部系统的无阻碍拉格朗日子流形，横截扰动后态射复形为 Floer 链复形 $CF^*(L_0, L_1) = \bigoplus_{p\in L_0\cap L_1} \operatorname{Hom}((E_0)_p,(E_1)_p)$（$E_j$ 为局部系统，必要时取 Novikov 系数），高阶复合 $m_k \colon CF^*(L_{k-1},L_k)\otimes\cdots\otimes CF^*(L_0,L_1) \to CF^*(L_0,L_k)[2-k]$ 通过计数以 $L_0,\dots,L_k$ 为边界的伪全纯 $(k+1)$-边形并计入局部系统沿边界的平行移动及辛面积权重 $\exp(2\pi i \int_u \omega_{\mathbb{C}})$ 定义。记 $D^\pi \mathcal{F}uk(X, \omega_{\mathbb{C}})$ 为其分裂闭导出三角范畴（经扭曲复形与 Karoubi 幂等完备化所得）。
>
> **Kontsevich 同调镜像对称（HMS）猜想**断言：对于 Calabi–Yau 镜像对 $(X, X^\vee)$，存在三角（或预三角 $A_\infty$）范畴等价
>
> $$
> D^\pi \mathcal{F}uk(X, \omega_{\mathbb{C}}) \;\simeq\; D^b \mathrm{Coh}(X^\vee), \tag{19.30}
> $$
>
> 其中右侧为镜像复流形 $X^\vee$ 上凝聚层的有界导出范畴（参看卷一第 17 章）。对于 Fano 流形 $X$ 与其 Landau–Ginzburg 镜像 $(Y, W)$，相应的猜想通常将单调 Fukaya 范畴按势值 $\lambda$ 分块，给出 $D^\pi \mathcal{F}uk(X)_\lambda \simeq \mathrm{MF}(Y, W-\lambda)$（对应临界值 $\lambda$ 的矩阵分解范畴）与 $D^b\mathrm{Coh}(X) \simeq D^\pi\mathcal{F}uk^\to(Y, W)$（Fukaya–Seidel 范畴）。

在 $A_\infty$ 增强层面，HMS 可给出经典镜像对称的数值检验。对式 (19.30) 两端取 Hochschild 上同调，若辛侧满足非退化性条件（开–闭映射的像包含量子上同调的单位元），则闭–开映射给出 $HH^*(\mathcal{F}uk(X)) \cong QH^*(X)$，而复侧的 Hochschild–Kostant–Rosenberg（HKR）同构结合 Calabi–Yau 体积形式 $\Omega$ 给出 $HH^*(D^b\mathrm{Coh}(X^\vee)) \cong \bigoplus_{p,q} H^q(X^\vee, \bigwedge^p T_{X^\vee}) \cong \bigoplus_{p,q} H^{n-p,q}(X^\vee)$，比较两侧次数得 $b_i(X) = \sum_{p+q=i} h^{n-p,q}(X^\vee)$，当 $n = 3$ 时即为 Hodge 菱形翻转 (19.15)。下面在最核心的紧致实例——二维环面（椭圆曲线）上给出显式核验。

> [!IMPORTANT] 定理 19.17（Polishchuk–Zaslow 椭圆曲线同调镜像对称核验）
> 设 A-侧为复化辛环面 $E_\rho \coloneqq ({\mathbb{R}}^2/{\mathbb{Z}}^2,\, \omega_{\mathbb{C}} = \rho\,\mathrm{d} x\wedge\mathrm{d} y)$（$\operatorname{Im}\rho > 0$），B-侧为复椭圆曲线 $E_\tau^\vee \coloneqq {\mathbb{C}}/({\mathbb{Z}} + \tau{\mathbb{Z}})$ 且镜像匹配 $\tau = \rho$。对 $k \in {\mathbb{Z}}$，令 A-侧拉格朗日斜线为 $L_k \coloneqq \{(x, -kx) \bmod {\mathbb{Z}}^2 : x \in {\mathbb{R}}/{\mathbb{Z}}\}$（配平凡平坦线丛），B-侧为度数 $k$ 的全纯线丛 ${\mathcal{L}}^{\otimes k}$（其中 ${\mathcal{L}}$ 以自守因子 $e^{-\pi i \tau - 2\pi i z}$ 定义，记 $k>0$ 时 $H^0(E_\tau^\vee, {\mathcal{L}}^{\otimes k})$ 的标准基为 $k$ 阶 Jacobi $\theta$-函数
>
> $$
> \vartheta_{m,k}(z,\tau) \coloneqq \sum_{n\in{\mathbb{Z}}}
>   \exp\!\left(\pi i \tau k\Bigl(n + \tfrac{m}{k}\Bigr)^2 + 2\pi i k\Bigl(n + \tfrac{m}{k}\Bigr) z\right),
>   \quad m \in {\mathbb{Z}}/k{\mathbb{Z}}
> $$
>
> ）。则：
>
> 1. 对任意 $k_0 < k_1$，横向交点数 $|L_{k_0} \cap L_{k_1}| = k_1 - k_0 = \dim_{\mathbb{C}} \operatorname{Hom}({\mathcal{L}}^{\otimes k_0}, {\mathcal{L}}^{\otimes k_1})$，且 $\operatorname{Ext}^1({\mathcal{L}}^{\otimes k_0}, {\mathcal{L}}^{\otimes k_1}) = 0$。
> 2. 对三元组 $(L_0, L_1, L_2)$，记唯一交点 $p_0 = (0,0) \in L_0\cap L_1$、$q_0 = (0,0) \in L_1\cap L_2$ 及 $r_m = (\frac{m}{2}, 0) \in L_0\cap L_2$（$m=0,1$）。Fukaya 伪全纯三角形乘积 $m_2 \colon HF^*(L_1,L_2)\otimes HF^*(L_0,L_1)\to HF^*(L_0,L_2)$ 精确等于
>
> $$
> m_2(q_0, p_0) = \vartheta_{0,2}(0,\rho)\, r_0 + \vartheta_{1,2}(0,\rho)\, r_1, \tag{19.31}
> $$
>
>   在对应 $p_0, q_0 \mapsto \vartheta_{0,1}(z,\tau)$ 与 $r_m \mapsto \vartheta_{m,2}(z,\tau)$ 下，逐项吻合 B-侧线丛截面乘法 $\vartheta_{0,1}(z,\tau)^2 = \vartheta_{0,2}(0,\tau)\vartheta_{0,2}(z,\tau) + \vartheta_{1,2}(0,\tau)\vartheta_{1,2}(z,\tau)$。

**证明.** (1) 交点满足 $(k_1 - k_0)x \in {\mathbb{Z}}$，在 $[0,1)$ 中恰有 $k_1 - k_0$ 个解 $x_m = \frac{m}{k_1-k_0}$。B-侧因亏格 $g=1$ 且 $\deg({\mathcal{L}}^{\otimes(k_1-k_0)}) = k_1 - k_0 > 0$，由 Serre 对偶得 $H^1({\mathcal{L}}^{\otimes(k_1-k_0)}) \cong H^0({\mathcal{L}}^{\otimes(k_0-k_1)})^\vee = 0$，再由 Riemann–Roch 得 $\dim_{\mathbb{C}}\operatorname{Hom}({\mathcal{L}}^{\otimes k_0},{\mathcal{L}}^{\otimes k_1}) = k_1 - k_0$。

(2) 在万有覆叠 ${\mathbb{R}}^2$（标准复结构 $J(\partial_x) = \partial_y$）中固定输出顶点 $A = \tilde{r}_m = (\frac{m}{2}, 0)$（$m\in\{0,1\}$），过 $A$ 的提升为 $\widetilde{L}_0 = \{y=0\}$ 与 $\widetilde{L}_2^{(m)} = \{y=-2x+m\}$。取 $\widetilde{L}_0$ 上 $p_0$ 的任意提升 $B = (k, 0)$（$k\in{\mathbb{Z}}$），过 $B$ 的 $\widetilde{L}_1^{(k)} = \{y=-x+k\}$ 与 $\widetilde{L}_2^{(m)}$ 唯一交于 $C = (m-k, 2k-m) \in {\mathbb{Z}}^2$（投影为 $q_0$）。检验定向与面积：

$$
\det(B - A,\; C - A)
  = \det\begin{pmatrix} k - \tfrac{m}{2} & \tfrac{m}{2} - k \\ 0 & 2k - m \end{pmatrix}
  = 2\Bigl(k - \tfrac{m}{2}\Bigr)^2 \ge 0.
$$

对一切 $k \in {\mathbb{Z}}$（除退化常三角形 $k=m=0$ 外），该行列式严格为正，表明沿边界逆时针依次经过 $A \xrightarrow{L_0} B \xrightarrow{L_1} C \xrightarrow{L_2} A$，每个 $\Delta_{k,m}$ 均代表唯一全纯三角形，欧氏面积为 $\operatorname{Area}(\Delta_{k,m}) = (k - \frac{m}{2})^2$。常三角形按标准分次与定向约定贡献 $1$（也可将中间直线略作平移后取极限）。赋权 $\exp(2\pi i \rho \operatorname{Area}(\Delta_{k,m}))$ 并对 $k \in {\mathbb{Z}}$ 求和即得式 (19.31)：

$$
m_2(q_0, p_0) = \sum_{m\in\{0,1\}} \left(\sum_{k\in{\mathbb{Z}}} e^{2\pi i \rho(k - m/2)^2}\right) r_m
  = \vartheta_{0,2}(0,\rho)\, r_0 + \vartheta_{1,2}(0,\rho)\, r_1.
$$

在 B-侧展开 $\vartheta_{0,1}(z,\tau)^2 = \sum_{n_1,n_2\in{\mathbb{Z}}} \exp\bigl(\pi i\tau(n_1^2+n_2^2) + 2\pi i(n_1+n_2)z\bigr)$，按 $n_1+n_2 \equiv m \pmod 2$ 令 $n_1+n_2 = 2s + m$、$n_1-n_2 = 2r + m$（$r,s\in{\mathbb{Z}}$），代入 $n_1^2 + n_2^2 = 2(s+\frac{m}{2})^2 + 2(r+\frac{m}{2})^2$ 变量分离即得 $\vartheta_{0,1}(z,\tau)^2 = \vartheta_{0,2}(0,\tau)\vartheta_{0,2}(z,\tau) + \vartheta_{1,2}(0,\tau)\vartheta_{1,2}(z,\tau)$，在 $\tau = \rho$ 下与式 (19.31) 逐项吻合。 $\blacksquare$

#### 例 19.18（椭圆曲线上的 SYZ 对偶与 Dehn 扭转）

将 $E_\rho = {\mathbb{R}}/{\mathbb{Z}} \times {\mathbb{R}}/{\mathbb{Z}}$ 视为垂直圆周纤维化 $(x, y) \mapsto x \in S^1_x$：

- 垂直特殊拉格朗日纤维 $L_{\mathrm{vert}}(x_0) \coloneqq \{x = x_0\}$ 配以和乐 $e^{2\pi i y_0} \in U(1)$，经 SYZ 对偶映为 $E_\tau^\vee$ 上点 $p = -(y_0 + \tau x_0)$ 处的摩天大楼层 ${\mathcal{O}}_p$：以 $L_0, L_1, L_{\mathrm{vert}}(x_0)$ 为边的三角形级数 $\sum_{n\in{\mathbb{Z}}} e^{\pi i\tau(n-x_0)^2 - 2\pi i y_0(n-x_0)}$ 与 $\vartheta_{0,1}(p,\tau)$ 只差一个非零因子；
- 水平截面 $L_0 = \{y = 0\}$ 与每个垂直纤维恰横截相交于一点，对应在每点纤维一维的结构层 ${\mathcal{O}}_{E_\tau^\vee}$；
- 沿垂直纤维 $L_{\mathrm{vert}}(\frac{1}{2})$ 施作辛 Dehn 扭转，在 Hamilton 同痕意义下将斜线 $L_k$ 映为 $L_{k+1}$，在 B-侧对应张量乘以一次线丛 ${\mathcal{L}} = {\mathcal{O}}_{E_\tau^\vee}\bigl(\frac{1+\tau}{2}\bigr)$，其截面 $\vartheta_{0,1}$ 以 $\frac{1+\tau}{2}$ 为唯一零点；辛映射类群 $\mathrm{SL}_2({\mathbb{Z}})$ 由此对应于自等价群在秩与度数上的作用 $\operatorname{Auteq}(D^b\mathrm{Coh}(E_\tau^\vee)) \twoheadrightarrow \mathrm{SL}_2({\mathbb{Z}})$。

### Kontsevich 平面曲线递推与五次超曲面 Picard–Fuchs 周期精确验算

下面用纯有理算术（`fractions` 与 `sympy`）完成两项无舍入误差的符号验算：(1) 由 Kontsevich 递推公式 (19.13) 自动算出 $\mathbb{CP}^2$ 上 $d=1,\dots,6$ 次有理曲线数；(2) 核验五次三维超曲面 Picard–Fuchs 方程 $\mathcal{L}_{\mathrm{PF}}\varpi_0=0$，展开镜像映射 $q(z)$、逆级数 $z(q)$ 与 Yukawa 耦合 $K_{ttt}(q)$，经 Aspinwall–Morrison 公式精确提取 $n_1 = 2875,\, n_2 = 609250,\, n_3 = 317206375,\, n_4 = 242467530000$。

```python
from fractions import Fraction
from math import comb, factorial
import sympy as sp

# (1) Kontsevich 递推计算 $\mathbb{CP}^2$ 有理曲线数
N = {1: 1}
for d in range(2, 7):
    N[d] = sum(
        N[a] * N[d - a] * (a**2 * (d - a)**2 * comb(3*d - 4, 3*a - 2)
                           - a**3 * (d - a) * comb(3*d - 4, 3*a - 1))
        for a in range(1, d)
    )
assert [N[d] for d in range(1, 7)] == [1, 1, 12, 620, 87304, 26312976]

# 截断有理幂级数运算
def smul(A, B, M):
    return [sum(A[j] * B[k - j] for j in range(k + 1)) for k in range(M)]
def sinv(A, M):
    r = [Fraction(1) / A[0]]
    for k in range(1, M):
        r.append(-sum(A[j] * r[k - j] for j in range(1, k + 1)) / A[0])
    return r
def sexp(A, M):
    r = [Fraction(1)]
    for k in range(1, M):
        r.append(sum(j * A[j] * r[k - j] for j in range(1, k + 1)) / k)
    return r
def scomp(A, B, M):
    r, bp = [Fraction(0)] * M, [Fraction(1)] + [Fraction(0)] * (M - 1)
    for k in range(M):
        r = [r[i] + A[k] * bp[i] for i in range(M)]
        bp = smul(bp, B, M)
    return r
def srev(Q, M):
    Z = [Fraction(0), Fraction(1)] + [Fraction(0)] * (M - 2)
    for k in range(2, M):
        Z[k] = -scomp(Q, Z, k + 1)[k]
    return Z

# (2) 五次超曲面 Picard-Fuchs 核验与镜像映射提取瞬子数
M = 6
H = lambda m: sum(Fraction(1, j) for j in range(1, m + 1))
w0 = [Fraction(factorial(5 * n), factorial(n) ** 5) for n in range(M)]
w1t = [w0[n] * 5 * (H(5 * n) - H(n)) for n in range(M)]
z = sp.Symbol("z")
th = lambda f: z * sp.diff(f, z)
w0p = sum(sp.Rational(c.numerator, c.denominator) * z**n for n, c in enumerate(w0))
rhs = w0p
for j in (4, 3, 2, 1):
    rhs = 5 * th(rhs) + j * rhs
pfc = sp.Poly(sp.expand(th(th(th(th(w0p)))) - 5 * z * rhs), z)
assert all(pfc.coeff_monomial(z**k) == 0 for k in range(M))

r1 = smul(w1t, sinv(w0, M), M)
zq = srev([Fraction(0)] + sexp(r1, M)[:-1], M)
dt = [Fraction(1)] + [k * r1[k] for k in range(1, M)]
disc = [Fraction(1), Fraction(-3125)] + [Fraction(0)] * (M - 2)
den = smul(smul(w0, w0, M), smul(disc, smul(smul(dt, dt, M), dt, M), M), M)
Kq = scomp([5 * x for x in sinv(den, M)], zq, M)

N0, inst = {}, {}
for d in range(1, M):
    N0[d] = Kq[d] / (d ** 3)
    rem = N0[d] - sum(inst[k] / Fraction((d // k) ** 3)
                      for k in range(1, d) if d % k == 0)
    assert rem.denominator == 1
    inst[d] = rem.numerator
assert N0[2] == Fraction(609250) + Fraction(2875, 8)
assert [inst[d] for d in range(1, 5)] == [2875, 609250, 317206375, 242467530000]
```

> [!NOTE] 镜像对称的四重等价网与全卷跨学科收束
> 从二维拓扑场论到高阶范畴等价，镜像对称把辛几何、代数几何与数学物理编织成如下对偶图景：
>
> ![矢量示意图](./figures/tikz-6d9e8ffdf2.svg)
>
> 跨卷坐标与全卷收束：(1) 虚基本类的完美障碍理论直接调用卷四第 21 章的导出概形与余切复形，Dubrovin 平坦联络则回响本卷第 2 章可积系统零曲率结构；(2) Calabi–Yau 几何与 Fukaya $A_\infty$-范畴承接卷五第 18 章与第 21 章，B-侧凝聚层导出范畴衔接卷一第 17 章三角范畴与导出函子；(3) A/B-型拓扑扭曲与超对称局域化紧扣本卷第 15 章二维共形场论、第 17 章 Witten–Morse 理论以及第 18 章拓扑量子场论，形成现代数学物理的核心汇流点。

## 本章习题

1. **19.1** **[基础]**  设 $X = \mathbb{CP}^n$，$H \in H^2(\mathbb{CP}^n;{\mathbb{Z}})$ 为超平面类，$q$ 为对应直线类的 Novikov 变量。利用稳定映射模空间虚维数公式 (19.2)、除子公理与凸性，严格计算所有可能非零的三点零亏格 GW 不变量 $\langle H^a, H^b, H^c\rangle_{0,d}^{\mathbb{CP}^n}$，并证明其小量子上同调环满足代数同构 $QH^*(\mathbb{CP}^n) \cong {\mathbb{C}}[H, q]/(H^{n+1} - q)$。
2. **19.2** **[基础]**  从初值 $N_1 = 1$ 出发，利用 Kontsevich 递推公式 (19.13) 完整手算 $\mathbb{CP}^2$ 上 $d = 2, 3, 4$ 次有理曲线条数 $N_2 = 1,\, N_3 = 12,\, N_4 = 620$，并结合射影平面上的曲线线性系维度解释 $N_1 = 1,\, N_2 = 1$ 与 $N_3 = 12$ 的经典代数几何含义。
3. **19.3** **[进阶]**  对五次 Calabi–Yau 三维超曲面 $X_5 \subset \mathbb{CP}^4$，将基本周期 $\varpi_0(z)$、对数周期部 $\widetilde{\varpi}_1(z)$ 与镜像映射 $q(z)$ 显式展开至 $z^2$（及 $q^2$）阶。代入式 (19.23) 手算 $K_{ttt}(q)$ 至 $q^2$ 项，验证 $N_{0,2} = \frac{4876875}{8} = 609250 + \frac{2875}{8}$；再结合 Aspinwall–Morrison 多覆叠公式解释 $\frac{2875}{8}$ 的几何来源，并写出 $d=3$ 阶时 $N_{0,3}$ 与 $n_3, n_1$ 的精确关系。
4. **19.4** **[进阶]**  从 $\mathbb{CP}^2$ 的环面扇射线 $v_1=(1,0),\, v_2=(0,1),\, v_3=(-1,-1)$ 与反射多面体 $\Delta^\circ = \operatorname{conv}\{v_1,v_2,v_3\}$ 出发，固定 $q\in{\mathbb{C}}^\times$，写出由 Hori–Vafa / Batyrev 构造给出的镜像 Landau–Ginzburg 超势 $W(x,y) = x + y + \frac{q}{xy}$（定义于 $({\mathbb{C}}^\times)^2$）。求出全部临界点并验证其非退化性与个数等于 $\chi(\mathbb{CP}^2) = 3$；进而计算 Jacobi（临界）环 $\mathrm{Jac}(W) = {\mathbb{C}}[x^{\pm 1}, y^{\pm 1}]/(x\partial_x W, y\partial_y W)$ 及其 Grothendieck 留数配对，证明其作为 Frobenius 代数同构于 $(QH^*(\mathbb{CP}^2), g)$。
5. **19.5** **[挑战]**  在镜像椭圆曲线对 $(E_\rho, E_\tau^\vee)$（$\tau = \rho \in \mathbb{H}$）上，考虑斜率为 $0, -1, -2$ 的三条拉格朗日斜线 $L_0, L_1, L_2$ 以及全纯线丛 ${\mathcal{O}}, {\mathcal{L}}, {\mathcal{L}}^{\otimes 2}$（$\deg {\mathcal{L}} = 1$）。独立验证：(1) 当 $0\le a<b\le2$ 时，$\operatorname{Ext}^0({\mathcal{L}}^{\otimes a},{\mathcal{L}}^{\otimes b})$ 的维数与对应拉格朗日交点数一致，且 $\operatorname{Ext}^1$ 消失；(2) $\vartheta_{m,k}(z,\tau)$ 满足线丛 ${\mathcal{L}}^{\otimes k}$ 的准周期变换律；(3) 通过直接枚举万有覆叠 ${\mathbb{R}}^2$ 中以 $\widetilde{L}_0, \widetilde{L}_1, \widetilde{L}_2$ 为边的全纯三角形并验证正定向与面积公式，证明 $m_2$ 乘积系数精确给出 Jacobi $\theta$-恒等式 $\vartheta_{0,1}(z,\tau)^2 = \vartheta_{0,2}(0,\tau)\vartheta_{0,2}(z,\tau) + \vartheta_{1,2}(0,\tau)\vartheta_{1,2}(z,\tau)$。
6. **19.6** **[编程]**  编写自包含 Python 程序（标准库 `fractions` 与 `sympy`），实现单参数加权射影 Calabi–Yau 三维超曲面 $X_d \subset \mathbb{WP}^4_{w_1,w_2,w_3,w_4,w_5}$（$d = \sum_{i=1}^5 w_i$）的统一 Picard–Fuchs 基本周期提取器。对以下四类光滑单参数超曲面 $X_5(1,1,1,1,1)$、$X_6(1,1,1,1,2)$、$X_8(1,1,1,1,4)$ 与 $X_{10}(1,1,1,2,5)$，分别验证 $\varpi_0(z) = \sum_{n\ge 0} \frac{(dn)!}{\prod_i (w_i n)!} z^n$ 满足四阶超几何 Picard–Fuchs 方程 $\bigl[\theta^4 - c z \prod_{j=1}^4(\theta+\alpha_j)\bigr]\varpi_0 = 0$，经由镜像映射 $q(z)$、Yukawa 耦合 $K_{ttt}(q)$ 与 Aspinwall–Morrison 剥离精确提取前四阶整数瞬子数 $n_1, n_2, n_3, n_4$，并以断言核验 $n_1, n_2$ 的精确值与整性。
