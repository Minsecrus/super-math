# 附录 A 几何拓扑核心术语中英对照与“无坐标—坐标—DEC”速查词典

本附录按全卷六编结构（第 1–22 章全部完稿）汇总几何与拓扑的核心术语。每一行并列同一概念的三种写法：**无坐标（内蕴）表述**给出与坐标、标架和三角剖分选取无关的定义或关键结论；**局部坐标 / 组合表达**给出在图卡、标准正交标架或胞腔分解下的计算公式；**DEC / Python 速查**给出单纯网格上的离散对应、可直接调用的 NumPy / SciPy 接口或检验结论用的典型反例。记号与正文一致：$R(X, Y) = [\nabla_X, \nabla_Y] - \nabla_{[X, Y]}$，Hodge 星记作 $*$，离散外微分 $\mathrm{d}_k = \partial_{k+1}^{\mathsf T}$。

## A.1 第一编：光滑流形、外微积分与 de Rham 理论（第 1–3 章）

  
  
  
**表 A.1：第一编核心术语与“无坐标—坐标—DEC”速查表（第 1–3 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 光滑流形 \newline Smooth Manifold | Hausdorff、第二可数、带极大光滑图册的拓扑空间；单位分解存在 | 转移映射 $\varphi_j \circ \varphi_i^{-1}$ 为 $C^\infty$ 微分同胚 | $S^2$ 两张球极投影图卡；带双原点的直线非 Hausdorff |
| 切空间与切丛 \newline Tangent Space / Bundle | $T_pM$ 为 $p$ 处导子 $C^\infty(M) \to {\mathbb{R}}$ 之空间；$TM = \bigsqcup_p T_pM$ | 基 $\partial_i\|_p$；$\tilde v^j = \frac{\partial\tilde x^j}{\partial x^i} v^i$ | $TS^2$ 非平凡（毛球定理），$TT^2$ 平凡 |
| 微分（推前） \newline Differential (Pushforward) | $\mathrm{d} f_p(v)(h) = v(h \circ f)$，满足链式法则 $\mathrm{d}(g \circ f) = \mathrm{d} g \circ \mathrm{d} f$ | Jacobi 矩阵 $\bigl(\partial f^j / \partial x^i\bigr)$ | `np.linalg.matrix_rank` 判定临界点 |
| 正则值与横截性 \newline Regular Value / Transversality | $q$ 为正则值时 $f^{-1}(q)$ 为余维 $\dim N$ 子流形；$\mathrm{d} f_p(T_pM) + T_{f(p)}Z = T_{f(p)}N$ | 秩条件 $\operatorname{rank}(\partial f^j / \partial x^i) = \dim N$ | Sard 定理：临界值集测度为零 |
| 埃尔朗根纲领与射流横截 \newline Erlangen / Jet Transversality | Klein $G$-几何 $X \cong G/H$；$j^k f \pitchfork W$ 在 $C^\infty(M,N)$ 中残集稠密 | $J^k(M,N)$ 以 $k$-阶 Taylor 展开坐标化；$\Sigma^r$ 余维 $r(n - m + r)$ | Whitney 稳定平面映射仅含浸入、折痕与尖点三类局部型 |
| Brouwer 映射度 \newline Brouwer Degree | $\deg f = \sum_{p \in f^{-1}(q)} \operatorname{sgn}\det \mathrm{d} f_p$，与正则值 $q$ 无关，只依赖于同伦类 | $\deg f = \int_M f^*\omega \big/ \int_N \omega$ | 数值积分 $f^*\omega$ 读出映射度；对径映射 $\deg = (-1)^{n+1}$ |
| Poincaré–Hopf 定理 \newline Poincaré–Hopf Theorem | 孤立零点指标之和 $\sum_p \operatorname{ind}_p X = \chi(M)$ | 指标 $=$ 小球面上 $X / \|X\|$ 的映射度 | $\chi(S^2) = 2$ 迫使 $S^2$ 上向量场有零点 |
| 流与完备性 \newline Flow / Completeness | $\frac{\mathrm{d}}{\mathrm{d} t}\Phi_t = X \circ \Phi_t$；紧流形上向量场完备 | 自治 ODE $\dot x^i = X^i(x)$ | `scipy.integrate.solve_ivp`；$\dot x = x^2$ 有限时间爆破 |
| Lie 括号与 Lie 导数 \newline Lie Bracket / Lie Derivative | $[X, Y]h = X(Yh) - Y(Xh)$；$\mathcal{L}_X T = \frac{\mathrm{d}}{\mathrm{d} t}\big\|_0 \Phi_t^* T$，$\mathcal{L}_X Y = [X, Y]$ | $[X, Y]^j = X^i \partial_i Y^j - Y^i \partial_i X^j$ | 交替流闭合环路的漂移为 $\varepsilon^2 [X, Y]_p + O(\varepsilon^3)$ |
| Frobenius 定理 \newline Frobenius Theorem | 分布完全可积 $\iff$ 对合；等价地 $\mathrm{d}\omega^\alpha \equiv 0 \bmod (\omega^\beta)$ | 存在平坦图卡使分布为 $\operatorname{span}\{\partial_1, \dots, \partial_k\}$ | 接触分布 $\ker(\mathrm{d} z - x\,\mathrm{d} y)$：$\alpha \wedge \mathrm{d}\alpha \neq 0$，不可积 |
| 次黎曼几何与 Chow–Rashevskii \newline Sub-Riemannian / Chow | 括号生成水平分布 $\mathcal{D}$ 上任意两点可由水平曲线连接；$d_{\mathrm{CC}}$ 拓扑与流形一致 | 滤链 $\mathcal{D}^{(j+1)} = \mathcal{D}^{(j)} + [\mathcal{D}^{(1)}, \mathcal{D}^{(j)}]$ 满秩 | Heisenberg 群 $X, Y, [X, Y] = Z$ 为 $2$-步括号生成典范 |
| 微分形式与外积 \newline Differential Form / Wedge | $\Omega^k(M) = \Gamma(\bigwedge^k T^*M)$；$\alpha \wedge \beta = (-1)^{pq}\beta \wedge \alpha$ | $\alpha = \sum_I \alpha_I\,\mathrm{d} x^I$ | 离散 $k$-形式即 $k$-单纯形上的实上链（长度为 $\|K_k\|$ 的数组） |
| 外微分与 Cartan 公式 \newline Exterior Derivative / Cartan | $\mathrm{d}^2 = 0$，与拉回交换；$\mathcal{L}_X = \mathrm{d}\iota_X + \iota_X\mathrm{d}$ | $\mathrm{d}(\alpha_I\,\mathrm{d} x^I) = \partial_j \alpha_I\,\mathrm{d} x^j \wedge \mathrm{d} x^I$ | $\mathrm{d}_k = \partial_{k+1}^{\mathsf T}$（带符号关联矩阵），$\mathrm{d}_{k+1}\mathrm{d}_k = 0$ 精确成立 |
| Stokes 定理 \newline Stokes' Theorem | $\int_M \mathrm{d}\omega = \int_{\partial M} \omega$（外法向优先的边界定向） | 化为立方体上的 Fubini 与微积分基本定理 | 离散版 $\langle \mathrm{d}_k\hat\omega, \sigma\rangle = \langle\hat\omega, \partial\sigma\rangle$ 是定义，无离散误差 |
| de Rham 上同调 \newline de Rham Cohomology | $H^k_{\mathrm{dR}} = \ker\mathrm{d} / \operatorname{im}\mathrm{d}$；同伦不变，满足 Mayer–Vietoris 序列 | Poincaré 引理：星形域上正次数闭形式恰当 | ${\mathbb{R}}^2 \setminus \{0\}$ 上 $\frac{x\,\mathrm{d} y - y\,\mathrm{d} x}{x^2 + y^2}$ 闭而不恰当，绕圈积分 $2\pi$ |

## A.2 第二编：Riemann 几何、度量曲率、伪 Riemann 与辛拓扑（第 4–8 章）

  
  
  
**表 A.2：第二编核心术语速查表之一：联络、曲率分解与对称空间（第 4–5 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 黎曼度规 \newline Riemannian Metric | 光滑、对称、逐点正定的 $(0, 2)$-张量 $g$；诱导音乐同构 $\flat, \sharp$ | $\mathrm{d} s^2 = g_{ij}\,\mathrm{d} x^i \mathrm{d} x^j$，$\operatorname{grad} f = g^{ij}\partial_j f\,\partial_i$ | 网格边长给出分段平坦度规 |
| Levi-Civita 联络 \newline Levi-Civita Connection | 唯一无挠且与度规相容的联络，由 Koszul 公式给出 | $\Gamma^k_{ij} = \frac{1}{2}g^{kl}(\partial_i g_{jl} + \partial_j g_{il} - \partial_l g_{ij})$ | $\Gamma^k_{ij}$ 非张量：法坐标中 $\Gamma(p) = 0$ 不表示平坦 |
| 活动标架结构方程 \newline Cartan Structure Equations | 标准正交标架下 $\mathrm{d}\theta + \omega \wedge \theta = 0$，$\Omega = \mathrm{d}\omega + \omega \wedge \omega$，$\omega \in {\mathfrak{so}}(n)$ | 曲面上 $\mathrm{d}\omega^1{}_2 = K\,\theta^1 \wedge \theta^2$ | 单位球面：$\omega^1{}_2 = -\cos\varphi\,\mathrm{d}\vartheta$，$K = 1$ |
| 测地线与指数映射 \newline Geodesic / Exponential Map | $\nabla_{\dot\gamma}\dot\gamma = 0$；$\exp_p v = \gamma_v(1)$，Gauss 引理 | $\ddot x^k + \Gamma^k_{ij}\dot x^i \dot x^j = 0$ | `solve_ivp` 积分测地 ODE；球面测地线为大圆 |
| 平行移动与完整群 \newline Parallel Transport / Holonomy | $\operatorname{Hol}_p$ 为沿闭环平行移动构成的 $\mathrm{O}(T_pM)$ 子群 | $\dot V^k + \Gamma^k_{ij}\dot\gamma^i V^j = 0$ | 单位球面八分体三角形：旋转角 $=$ 面积 $= \pi/2$ |
| Riemann 曲率张量 \newline Riemann Curvature Tensor | $R(X, Y)Z = \nabla_X\nabla_Y Z - \nabla_Y\nabla_X Z - \nabla_{[X, Y]}Z$；两条 Bianchi 恒等式 | $R(\partial_i, \partial_j)\partial_k = R^l{}_{kij}\,\partial_l$ | 常曲率：$R(X, Y)Z = k(\langle Y, Z\rangle X - \langle X, Z\rangle Y)$ |
| 截面、Ricci、标量曲率 \newline Sectional / Ricci / Scalar | $K(X, Y) = \frac{\langle R(X, Y)Y, X\rangle}{\|X\|^2\|Y\|^2 - \langle X, Y\rangle^2}$；$\operatorname{Ric}(X, Y) = \operatorname{tr}(Z \mapsto R(Z, X)Y)$ | $R_{ij} = R^l{}_{jli}$，$\operatorname{Scal} = g^{ij}R_{ij}$ | 离散 Gauss 曲率 $=$ 顶点角亏 $2\pi - \sum_j \theta_j$；角亏总和 $= 2\pi\chi$ |
| O'Neill 淹没与 Weyl 曲率 \newline O'Neill / Weyl Curvature | 黎曼淹没曲率不降 $K_B = K_M + 3\|A_{\tilde X}\tilde Y\|^2$；$R = W \oplus \operatorname{Ric}_0 \oplus \operatorname{Scal}$ | $n \ge 4$ 时 $W = 0 \iff$ 局部共形平坦；$W$ 共形不变 | Hopf 淹没 $S^3 \to S^2$ 放大曲率；$n = 3$ 时 $W \equiv 0$ |
| 对称空间与 Berger 完整群 \newline Symmetric Space / Berger | 局部对称 $\nabla R \equiv 0$；非局部对称情形的不可约受限完整群有七族：$\mathrm{SO}, \mathrm{U}, \mathrm{SU}, \mathrm{Sp}, \mathrm{Sp}\cdot\mathrm{Sp}(1), G_2, \mathrm{Spin}(7)$ | $G/K$ 带 Cartan 分解 ${\mathfrak{g}} = \mathfrak{k} \oplus \mathfrak{p}$，$R(X,Y)Z = -[[X,Y],Z]$ | $S^n$ 与 ${\mathbb{H}}^n$ 互为 Cartan 对偶；$\mathrm{SU}(m)$ 对应 Calabi–Yau |
| 第二基本形式 \newline Second Fundamental Form | $\mathrm{I\!I}(X, Y) = (\bar\nabla_X Y)^\perp$；Gauss 方程联系内蕴与外蕴曲率 | 曲面 $K = \frac{LN - M^2}{EG - F^2}$，$H = \frac{1}{2}\operatorname{tr} \mathrm{I\!I}$ | 悬链面 $H = 0$，$K = -1/\cosh^4 u$ |
| 极小子流形单调性公式 \newline Monotonicity Formula | 极小子流形 $\Sigma^k \subset {\mathbb{R}}^N$ 的面积比 $r^{-k}\operatorname{Area}(\Sigma \cap B_r(x_0))$ 关于 $r$ 单调不减 | $\frac{A(r)}{r^k} - \frac{A(\rho)}{\rho^k} = \int \frac{\|(x-x_0)^\perp\|^2}{\|x-x_0\|^{k+2}}\,\mathrm{d} V_\Sigma$ | 推导出切锥存在性；$n \ge 8$ 时 借助 Simons 锥构造 Bernstein 猜想反例 |

  
  
  
**表 A.3：第二编核心术语速查表之二：比较几何、Bochner 方法、几何流与相对论（第 5–6 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| Jacobi 场与共轭点 \newline Jacobi Field / Conjugate Point | $J'' + R(J, \dot\gamma)\dot\gamma = 0$；越过首个共轭点后测地线不再局部极小 | 常曲率 $k > 0$：$J(t) = \frac{\sin(\sqrt k\,t)}{\sqrt k}E(t)$ | 单位球面首个共轭点在 $t = \pi$ |
| Myers 与 Bishop–Gromov \newline Myers / Bishop–Gromov | Bonnet–Myers：$\operatorname{Ric} \ge (n - 1)k > 0 \Rightarrow \operatorname{diam} \le \pi/\sqrt k$；Bishop–Gromov 体积比单调 | 法坐标体积元 $\sqrt{\det g} = 1 - \frac{1}{6}R_{ij}x^i x^j + O(\|x\|^3)$ | ${\mathbb{RP}}^n$ 满足 Myers 条件且 $\pi_1 = {\mathbb{Z}}/2$ 有限 |
| Cartan–Hadamard 与 Toponogov \newline Cartan–Hadamard / Toponogov | $K \le 0$ 完备流形 $\exp_p$ 为覆叠；Rauch / Toponogov 比较 Jacobi 场与测地三角形 | Synge：偶维定向 $K > 0$ 紧流形单连通，奇维 $K > 0$ 必可定向 | 单连通 $K \le 0$ 完备流形微分同胚于 ${\mathbb{R}}^n$ |
| 分裂定理与灵魂定理 \newline Cheeger–Gromoll Splitting | $\operatorname{Ric} \ge 0$ 完备流形含测地直线 $\Rightarrow$ 等距分裂 $N^{n-1} \times {\mathbb{R}}$；$K \ge 0$ 非紧流形微分同胚于灵魂法丛 | Busemann 函数 $b_\gamma(x) = \lim_{t\to\infty}(d(x,\gamma(t)) - t)$ 调和 | 抛物面 $z = x^2 + y^2$ 的灵魂为单点，整空间同胚于 ${\mathbb{R}}^2$ |
| Bochner 与 Lichnerowicz–Obata \newline Bochner / Lichnerowicz–Obata | $\frac{1}{2}\Delta\|\nabla f\|^2 = \|\operatorname{Hess} f\|^2 + \langle\nabla\Delta f,\nabla f\rangle + \operatorname{Ric}(\nabla f,\nabla f)$ | $\operatorname{Ric} \ge (n-1)k > 0 \Rightarrow \lambda_1 \ge nk$，等号 $\iff S^n(1/\sqrt k)$ | $\operatorname{Ric} > 0$ 闭流形 $b_1 = 0$（Bochner 消灭定理） |
| Ricci 流 \newline Ricci Flow | $\partial_t g = -2\operatorname{Ric}(g)$；DeTurck 技巧给出短时存在唯一性 | 弱抛物方程组；加 Lie 导数项后严格抛物 | 单位球面 $g(t) = (1 - 2(n - 1)t)g_0$；离散共形流均匀化网格 |
| Yamabe 与 Brendle–Schoen \newline Yamabe / Brendle–Schoen | 每共形类含常标量曲率度规；严格逐点 $1/4$-夹紧闭流形经归一化 Ricci 流收敛到球面空间形式 | 共形方程 $L_g u = \lambda u^{\frac{n+2}{n-2}}$；正迷向曲率条件在 Ricci 流下保持 | 单连通且严格 $1/4$-夹紧时微分同胚于 $S^n$，排除怪球 |
| Lorentz 流形与 Einstein 方程 \newline Lorentzian Manifold / EFE | 号差 $(-, +, +, +)$；$G_{\mu\nu} + \Lambda g_{\mu\nu} = 8\pi G\,T_{\mu\nu}$ | Schwarzschild：$-(1 - \frac{2M}{r})\mathrm{d} t^2 + (1 - \frac{2M}{r})^{-1}\mathrm{d} r^2 + r^2\mathrm{d}\Omega^2$ | 光线偏折角 $\approx 4M/b$（$G = c = 1$）；紧 Lorentz 流形可测地不完备 |
| Raychaudhuri 与奇点定理 \newline Raychaudhuri / Penrose–Hawking | 汇聚条件下无旋且初始收缩的类时测地线簇若能延拓足够长则必聚焦 | $\frac{\mathrm{d}\theta}{\mathrm{d}\tau} = -\frac{1}{3}\theta^2 - \sigma^2 + \omega^2 - \operatorname{Ric}(U,U)$ | Penrose 黑洞奇点（类光汇聚）与 Hawking 宇宙学大爆炸奇点 |

  
  
  
**表 A.4：第二编核心术语速查表之三：度量几何、凸与积分几何、辛接触拓扑（第 7–8 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 长度空间与测地空间 \newline Length / Geodesic Space | 距离等于道路长度之下确界；测地空间中下确界可达 | 光滑完备流形：Hopf–Rinow 保证测地空间 | 去掉一点的平面是长度空间而非测地空间 |
| $\mathrm{CAT}(k)$ 与 Alexandrov 空间 \newline CAT($k$) / Alexandrov Space | 测地三角形比模型平面 $M^2_k$ 中的比较三角形更“瘦”（$\mathrm{CAT}(k)$）或更“胖”（$\mathrm{CBB}(k)$） | 光滑情形的局部比较分别等价于 $\operatorname{Sec} \le k$ 与 $\operatorname{Sec} \ge k$ | 度量树为 $\mathrm{CAT}(0)$；周长 $2\pi$ 的圆周不是 $\mathrm{CAT}(0)$ |
| Gromov–Hausdorff 距离 \newline Gromov–Hausdorff Distance | $d_{\mathrm{GH}}(X, Y) = \frac{1}{2}\inf_{R}\operatorname{dis} R$（下确界取遍对应关系） | 有限点集：对应矩阵上的 $\max\|d_X(x, x') - d_Y(y, y')\|$ | 扁平环面 $S^1 \times \varepsilon S^1$ 随 $\varepsilon \to 0$ 塌缩到 $S^1$ |
| Gromov 预紧性 \newline Gromov Precompactness | $\operatorname{Ric} \ge (n - 1)k$、$\operatorname{diam} \le D$ 的闭 $n$ 维流形类在 $d_{\mathrm{GH}}$ 下相对紧 | 由 Bishop–Gromov 控制 $\varepsilon$-网的大小 | 极限可降维（塌缩），未必是流形 |
| 曲率维数条件 \newline Curvature-Dimension $\mathrm{CD}(K, N)$ | 熵泛函沿 $W_2$-测地线的 $(K, N)$-位移凸性；在测度 GH 极限下稳定 | 光滑 $n$ 维流形配体积测度：$\mathrm{CD}(K, N) \iff \operatorname{Ric} \ge K$ 且 $n \le N$ | 熵正则最优传输（Sinkhorn）近似计算 $W_2$ |
| Brunn–Minkowski 与多胞形 \newline Brunn–Minkowski / Polytopes | $\operatorname{Vol}_n(A + B)^{1/n} \ge \operatorname{Vol}_n(A)^{1/n} + \operatorname{Vol}_n(B)^{1/n}$；Steiner 多项式与混合体积 | 单纯多胞形 $h$-向量对称 $h_i = h_{n-i}$（Dehn–Sommerville） | Steinitz 定理：三维多胞形 $1$-骨架 $\iff$ $3$-连通平面图 |
| 积分几何与 Radon 变换 \newline Crofton / Hadwiger / Radon | Hadwiger：刚体不变连续凸体赋值由内在体积张成；Radon 沿仿射超平面积分 | 平面 Crofton：$\operatorname{Length}(\gamma) = \frac{1}{2}\iint n_\gamma(L)\,\mathrm{d} p\,\mathrm{d}\theta$ | CT 成像滤波反投影即 Radon 变换逆公式 |
| 辛流形与 Darboux 定理 \newline Symplectic Manifold / Darboux | 闭、非退化 $2$-形式 $\omega$；辛流形无局部不变量 | Darboux 坐标 $\omega = \sum_i \mathrm{d} q_i \wedge \mathrm{d} p_i$ | Störmer–Verlet 一步映射保辛、保体积，适当步长下可长期近似守能 |
| Hamilton 向量场与 Poisson 括号 \newline Hamiltonian VF / Poisson Bracket | $\iota_{X_H}\omega = \mathrm{d} H$；$\{f, g\} = \omega(X_f, X_g)$ 满足 Jacobi 恒等式 | $\dot q_i = \partial_{p_i}H$，$\dot p_i = -\partial_{q_i}H$ | 刚体 Lie–Poisson 方程保持 Casimir（辛叶） |
| 动量映射与辛约化 \newline Moment Map / Reduction | $\iota_{X^\#}\omega = \mathrm{d}\langle\mu, X\rangle$；$M /\!\!/ G = \mu^{-1}(0)/G$ 继承辛形式 | ${\mathbb{C}}^{n+1}$ 上 $S^1$ 作用约化得 ${\mathbb{CP}}^n$ 及 Fubini–Study 形式 | 约化要求零水平集上作用自由而真 |
| 接触结构与 Reeb 场 \newline Contact Structure / Reeb Field | $\xi = \ker\alpha$，$\alpha \wedge (\mathrm{d}\alpha)^n \neq 0$；$\alpha(R) = 1$，$\iota_R\mathrm{d}\alpha = 0$ | 标准型 $\alpha = \mathrm{d} z - \sum_i y_i\,\mathrm{d} x_i$ | 接触分布处处不可积，与 Frobenius 定理恰相反 |
| 拉格朗日子流形与非挤压 \newline Lagrangian / Nonsqueezing | $\dim L = n$，$\omega\|_L = 0$；辛嵌入 $B^{2n}(r) \hookrightarrow Z^{2n}(R) \Rightarrow r \le R$ | 余切丛中闭 $1$-形式的图像为拉格朗日子流形 | 保体积映射可把球挤入细柱体，辛映射不能 |
| Delzant 环面与 Legendrian \newline Delzant / Legendrian | 辛环面流形 $\leftrightarrow$ Delzant 动量多胞形；紧与过扭接触结构的 Eliashberg 二分 | $\operatorname{tb}(K) = \operatorname{wr}(D) - \frac{1}{2}\#(\text{尖点})$；Bennequin 界 $\operatorname{tb} + \|r\| \le 2g - 1$ | ${\mathbb{CP}}^n$ 对应标准单纯形；标准 ${\mathbb{R}}^3$ 接触结构为紧接触 |
| 拉格朗日 Floer 与 Fukaya \newline Lagrangian Floer / Fukaya | $CF^*(L_0,L_1)$ 以横截交点为基，计数全纯条带与多边形定义 $\partial$ 与 $A_\infty$-运算 $m_k$ | $m_k$ 满足 $A_\infty$ 恒等式；亏格零 Gromov–Witten 计数伪全纯球面 | Kontsevich 同调镜像对称：$D^b\mathcal{F}(M) \simeq D^b\mathrm{Coh}(M^\vee)$ |

## A.3 第三编：代数拓扑、同伦论与低维拓扑（第 9–13 章）

  
  
  
**表 A.5：第三编核心术语速查表之一：基本群、同调与对偶（第 9–10 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 基本群 \newline Fundamental Group | 基点回路的道路同伦类在拼接下成群；$\pi_1$ 是函子 | CW 复形：$1$-胞腔（去掉生成树）为生成元，$2$-胞腔边界字为关系 | $\pi_1(S^1) = {\mathbb{Z}}$；多边形粘合字 $aba^{-1}b^{-1}$ 给出 $T^2$ |
| 覆叠与 Galois 对应 \newline Covering / Galois Correspondence | 连通覆叠 $\leftrightarrow$ $\pi_1$ 子群的共轭类；正规覆叠的覆叠变换群 $\cong \pi_1 / H$ | 连通 $d$ 叶覆叠 $\leftrightarrow$ 传递置换表示 $\pi_1 \to S_d$ | 夏威夷耳环无万有覆叠；Schreier：指标 $d$ 子群秩 $d(n - 1) + 1$ |
| Seifert–van Kampen 定理 \newline Seifert–van Kampen | $\pi_1(U \cup V) \cong \pi_1 U *_{\pi_1(U \cap V)} \pi_1 V$ | 展示：生成元之并、关系之并，加融合关系 | $\pi_1(\Sigma_g) = \langle a_i, b_i \mid \prod_i [a_i, b_i]\rangle$ |
| 奇异与单纯同调 \newline Singular / Simplicial Homology | $H_n = \ker\partial_n / \operatorname{im}\partial_{n+1}$；同伦不变、切除、Mayer–Vietoris | 边缘矩阵 $\partial_n$，Smith 标准型读出挠 | 域系数 $b_n = \dim C_n - \operatorname{rank}\partial_n - \operatorname{rank}\partial_{n+1}$ |
| Eilenberg–Steenrod 与 de Rham \newline Eilenberg–Steenrod / de Rham | 同伦、正合、切除、维数与可加五公理唯一刻画 CW 常同调；$H^*_{\mathrm{dR}}(M) \cong H^*(M;{\mathbb{R}})$ | 单纯形积分 $\mathcal{I}(\omega)(\sigma) = \int_{\Delta^k}\sigma^*\omega$ 诱导环同构 | 放弃维数公理即得广义（上）同调（$K$-理论、配边） |
| 胞腔同调与 Euler 示性数 \newline Cellular Homology / $\chi$ | $\chi = \sum_n (-1)^n \#\{n\text{-胞腔}\} = \sum_n (-1)^n b_n$ | 胞腔边缘系数 $=$ 粘贴映射的度 | ${\mathbb{RP}}^2$：$\partial_2 = 2$，故 $H_1 = {\mathbb{Z}}/2$，$H_2 = 0$ |
| 万有系数与 Künneth \newline UCT / Künneth | $0 \to \operatorname{Ext}(H_{n-1}, G) \to H^n(X; G) \to \operatorname{Hom}(H_n, G) \to 0$ 分裂但不自然 | 链复形张量积 $C_*(X) \otimes C_*(Y)$ | 比较实系数与模 $2$ Betti 数探测 $2$-挠（${\mathbb{RP}}^2$） |
| 杯积 \newline Cup Product | $H^*(X; R)$ 成为分次交换环，是比群结构更细的不变量 | $(\varphi \smile \psi)[v_0, \dots, v_{p+q}] = \varphi[v_0, \dots, v_p]\,\psi[v_p, \dots, v_{p+q}]$ | $T^2$ 与 $S^1 \vee S^1 \vee S^2$ 上同调群相同，杯积不同 |
| Poincaré 对偶与基本类 \newline Poincaré Duality | $R$-定向闭流形上 $\frown [M]\colon H^k \xrightarrow{\cong} H_{n-k}$ | 对偶胞腔分解互换 $k$-胞腔与 $(n - k)$-胞腔 | 不可定向时改用 ${\mathbb{Z}}/2$ 系数；DEC 的原始/对偶网格 |
| Poincaré–Lefschetz 与 Alexander \newline Poincaré–Lefschetz / Alexander | 紧带边定向流形 $H^k(M) \cong H_{n-k}(M,\partial M)$；$S^n \setminus K$ 上 $\tilde H_k \cong \tilde H^{n-k-1}(K)$ | 相对基本类 $[M,\partial M]$ 与帽积；推导出 Jordan–Brouwer 分离 | 不可定向闭超曲面不能嵌入 ${\mathbb{R}}^{n+1}$（如 ${\mathbb{RP}}^2 \not\hookrightarrow {\mathbb{R}}^3$） |
| Thom 同构与 Euler 类 \newline Thom Isomorphism / Euler Class | 对定向丛有 $H^k(M) \cong H^{k+r}(E, E \setminus 0)$，$e(E) = s^* u$ | 零截面自交数 | $\langle e(TS^2), [S^2]\rangle = \chi(S^2) = 2$ |
| Lefschetz 不动点定理 \newline Lefschetz Fixed Point | $L(f) = \sum_n (-1)^n \operatorname{tr}(f_* \| H_n(X; {\mathbb{Q}})) \neq 0 \Rightarrow f$ 有不动点 | Hopf 迹公式：链层次与同调层次交错迹相等 | $f = \mathrm{id}$ 时 $L = \chi$；$S^n$ 的对径映射 $L = 1 + (-1)^n(-1)^{n+1} = 0$，确无不动点 |

  
  
  
**表 A.6：第三编核心术语速查表之二：同伦论、广义上同调与手术理论（第 11–12 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 同伦群与纤维化 \newline Homotopy Groups / Fibration | $\pi_n$（$n \ge 2$）阿贝尔；Serre 纤维化给出长正合列 $\cdots \to \pi_n F \to \pi_n E \to \pi_n B \to \pi_{n-1}F \to \cdots$ | $\pi_n(X) = [(I^n, \partial I^n), (X, x_0)]$ | Hopf 纤维化 $S^1 \to S^3 \to S^2$ 给出 $\pi_3(S^2) \cong {\mathbb{Z}}$；纤维环绕数积分 $= 1$ |
| Hurewicz 与 Whitehead 定理 \newline Hurewicz / Whitehead | $(n - 1)$-连通（$n \ge 2$）时 $\pi_n \cong H_n$；CW 复形间弱等价即同伦等价 | Hurewicz 同态 $[f] \mapsto f_*[S^n]$ | Poincaré 同调球面与 $S^3$ 同调相同但 $\pi_1$ 非平凡 |
| Eilenberg–MacLane 空间 \newline Eilenberg–MacLane Space | $K(G, n)$ 仅 $\pi_n = G$ 非零；$H^n(X; G) \cong [X, K(G, n)]$ | $K({\mathbb{Z}}, 1) = S^1$，$K({\mathbb{Z}}, 2) = {\mathbb{CP}}^\infty$ | $K({\mathbb{Z}}/2, 1) = {\mathbb{RP}}^\infty$ |
| Postnikov 塔与障碍理论 \newline Postnikov / Obstruction Theory | 纤维化塔逐层截断高阶同伦群，层间纤维为 $K(\pi_n, n)$；延拓障碍落于 $H^{n+1}(X,A;\pi_n Y)$ | Whitehead 塔对偶地逐层杀去低阶同伦群 | 仅当全部障碍类为零时 CW 骨架映射可逐维延拓 |
| 构型空间与辫群 \newline Configuration Space / Braid | $\mathrm{Conf}_n(M)$ 删去对角线，$\mathrm{UConf}_n(M) = \mathrm{Conf}_n(M)/S_n$ | Fadell–Neuwirth 纤维化；$\pi_1(\mathrm{UConf}_n({\mathbb{R}}^2)) \cong B_n$ | 平面无序构型空间为非球面空间 $K(B_n, 1)$ |
| Serre 谱序列 \newline Serre Spectral Sequence | $E_2^{p,q} = H^p(B; H^q(F)) \Rightarrow H^{p+q}(E)$，乘法相容 | 由正合偶导出；简单情形退化为 Gysin / Wang 序列 | 由 $\Omega S^n \to PS^n \to S^n$ 算出 $H^*(\Omega S^n)$ |
| Sullivan 极小模型 \newline Sullivan Minimal Model | 自由 CDGA $(\Lambda V, \mathrm{d})$，$\mathrm{d} V \subset \Lambda^{\ge 2}V$；$V^n \cong \operatorname{Hom}(\pi_n X, {\mathbb{Q}})$ | 多项式形式 $A_{\mathrm{PL}}$ 代替光滑形式 | $S^{2k}$：$\Lambda(x_{2k}, y_{4k-1})$，$\mathrm{d} y = x^2$，故 $\pi_{4k-1}(S^{2k}) \otimes {\mathbb{Q}} \neq 0$ |
| Steenrod 平方 \newline Steenrod Squares | 稳定自然运算 $\operatorname{Sq}^i\colon H^n \to H^{n+i}(\,\cdot\,; {\mathbb{Z}}/2)$，$\operatorname{Sq}^n x = x^2$，Cartan 公式与 Adem 关系 | $\operatorname{Sq}^1$ 为 Bockstein 同态 | ${\mathbb{RP}}^\infty$ 上 $\operatorname{Sq}^i a^n = \binom{n}{i}a^{n+i}$；Adem 关系可符号检验 |
| 拓扑 $K$-理论 \newline Topological $K$-Theory | $K(X)$ 为向量丛的 Grothendieck 群；复 Bott 周期 $2$，实 $\mathrm{KO}$ 周期 $8$ | 贴合函数：$\tilde K(S^{2n}) \cong {\mathbb{Z}}$，$\tilde K(S^{2n+1}) = 0$ | Adams 运算在 $\tilde K(S^{2n})$ 上乘 $k^n$；Hopf 不变量 $1$ 仅当 $n = 1, 2, 4, 8$ |
| 配边与 Pontryagin–Thom \newline Bordism / Pontryagin–Thom | 配边群 $\cong$ Thom 谱的稳定同伦群；标架配边 $\cong \pi^s_*$ | 正则值原像 $+$ 塌缩映射 | $\Omega^{\mathrm{SO}}_4 \cong {\mathbb{Z}}$ 由符号差检测，${\mathbb{CP}}^2$ 为生成元 |
| AHSS、Bousfield 与 $M\mathrm{U}$ \newline AHSS / Bousfield / $M\mathrm{U}$ | $E_2^{p,q} = H^p(X; E^q(\mathrm{pt})) \Rightarrow E^{p+q}(X)$；Bousfield $E$-局部化分解色层次 | Quillen 定理：$\pi_*(M\mathrm{U}) \cong {\mathbb{Z}}[x_1, x_2, \dots]$ 分类万有形式群律 | $L_{H{\mathbb{Q}}}$ 滤去全部有限挠，$L_{K(n)}$ 隔离第 $n$ 层色周期 |
| 手术正合列与 $h$-原理 \newline Surgery / $h$-Principle | $n \ge 5$ 时 $\cdots \to L_{n+1}({\mathbb{Z}}\pi) \to \mathcal{S}(X) \to [X, G/\mathrm{O}] \to L_n({\mathbb{Z}}\pi)$ | Smale–Hirsch（$\dim M<\dim N$）：$\mathrm{Imm}(M,N) \xrightarrow{\sim} \mathrm{Mono}(TM,TN)$ | 球面外翻：$S^2 \hookrightarrow {\mathbb{R}}^3$ 可经正则同伦内外翻转而不起折痕 |

  
  
  
**表 A.7：第三编核心术语速查表之三：低维拓扑、纽结范畴化与 Floer 理论（第 13 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 双曲几何与 Mostow 刚性 \newline Hyperbolic Geometry / Mostow | 常曲率 $-1$；$n \ge 3$ 有限体积完备双曲流形由 $\pi_1$ 决定到等距 | 上半平面 $\mathrm{d} s^2 = (\mathrm{d} x^2 + \mathrm{d} y^2)/y^2$，$\operatorname{Isom}^+ = \mathrm{PSL}_2({\mathbb{R}})$ | Poincaré 圆盘中测地线为与边界正交的圆弧 |
| 映射类群与 Nielsen–Thurston \newline Mapping Class Group / NT | $\mathrm{Mod}(\Sigma_g)$ 由有限个 Dehn 扭转生成；每元素属周期、可约或伪 Anosov 三类之一 | 伪 Anosov 映射保持一对横截测度叶状结构，拉伸因子 $\lambda > 1$ | 环面 $\mathrm{Mod}(T^2) \cong \mathrm{SL}_2({\mathbb{Z}})$ 按迹分为椭圆、抛物与双曲 |
| 纽结不变量 \newline Knot Invariants | Reidemeister 移动生成同痕；Kauffman 括号经扭数修正得 Jones 多项式 | 平面图编码（PD 码）上的状态和 | 左右手三叶结的 Jones 多项式互换 $t \leftrightarrow t^{-1}$，故可区分手性 |
| Seifert 曲面与 Chern–Simons \newline Seifert / Chern–Simons | 极小亏格可定向边曲面给出纽结亏格 $g(K)$；$\mathrm{CS}(A) = \frac{1}{4\pi}\int \operatorname{tr}(A\wedge\mathrm{d} A + \frac{2}{3}A^3)$ | Seifert 矩阵 $V$ 给出 $\Delta_K(t) = \det(t^{1/2}V - t^{-1/2}V^{\mathsf T})$ | $2g(K) \ge \mathrm{span}\,\Delta_K(t)$；Witten 路径积分给出量子三维不变量 |
| Khovanov 同调 \newline Khovanov Homology | Jones 多项式的双分次同调范畴化，分次 Euler 示性数还原未规范化 Jones 多项式 | 超立方体 $\{0,1\}^n$ 平滑态赋 Frobenius 代数 $V$，棱上取乘 $m$ 与余乘 $\Delta$ | Kronheimer–Mrowka：Khovanov 同调严格探测平凡结 |
| Heegaard Floer 与 Thurston 范数 \newline Heegaard Floer / HFK / Thurston | $\operatorname{Sym}^g(\Sigma_g)$ 中拉格朗日环面 ${\mathbb{T}}_\alpha, {\mathbb{T}}_\beta$ 的 Floer 同调 $\widehat{HF}(Y)$ 与 $\widehat{HFK}(S^3,K)$ | Thurston 范数 $x(\alpha) = \min \chi_-(\Sigma)$ 衡量二阶同调类的极小复杂度 | $\widehat{HFK}$ 精确探测纽结亏格、纤维化与 Thurston 范数球 |
| 交截形式 \newline Intersection Form | 闭定向 $4$-流形上的幺模对称型 $Q_M$ 在 $H^2(M; {\mathbb{Z}})/\mathrm{Tor}$ 上 | $Q_M(\alpha, \beta) = \langle \alpha \smile \beta, [M]\rangle$ | $E_8$ 型由拓扑流形实现，但无光滑结构 |

## A.4 第四编：纤维丛、规范场与示性类（第 14–16 章）

  
  
  
**表 A.8：第四编核心术语速查表之一：纤维丛、主联络与规范场论（第 14–15 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 纤维丛与向量丛 \newline Fiber / Vector Bundle | 局部平凡 $\pi^{-1}(U) \cong U \times F$，结构群 $G$ 作用于纤维 | 过渡函数 $g_{\alpha\beta}g_{\beta\gamma} = g_{\alpha\gamma}$（上循环条件） | 数值验证 ${\mathbb{RP}}^2$ 重言线丛在三重交叠上的上循环条件 |
| 贴合函数 \newline Clutching Function | $S^k$ 上秩 $n$ 复向量丛 $\leftrightarrow [S^{k-1}, \mathrm{GL}_n({\mathbb{C}})]$ | 南北半球平凡化在赤道上的转移 | $S^2$ 上复线丛 $\leftrightarrow$ $\pi_1(\mathrm{U}(1)) = {\mathbb{Z}}$；Möbius 丛非平凡但 $\oplus$ 自身后平凡 |
| 主丛与伴随纤维丛 \newline Principal / Associated Bundle | 自由右 $G$-作用的局部平凡丛；$P \times_G F$ | 标架丛 $\mathrm{Fr}(E)_x = \operatorname{Iso}(\mathbb{K}^r, E_x)$ | 主丛平凡 $\iff$ 存在整体截面 |
| 结构群约化 \newline Reduction of Structure Group | 度规 $\leftrightarrow$ $\mathrm{O}(n)$；定向 $\leftrightarrow$ $\mathrm{GL}_n^+({\mathbb{R}})$；殆复结构 $\leftrightarrow$ $\mathrm{GL}_n({\mathbb{C}})$ | Gram–Schmidt 正交化给出约化 | 约化 $\iff$ 伴随丛 $P/H$ 存在截面 |
| 分类空间 \newline Classifying Space | $[M, BG] \cong \operatorname{Prin}_G(M)$；$EG$ 可缩 | $B\mathrm{U}(n) = \operatorname{Gr}_n({\mathbb{C}}^\infty)$，$B\mathrm{O}(n) = \operatorname{Gr}_n({\mathbb{R}}^\infty)$ | $B\mathrm{U}(1) = {\mathbb{CP}}^\infty = K({\mathbb{Z}}, 2)$，线丛由 $c_1$ 分类 |
| 联络 $1$-形式与规范势 \newline Connection Form / Gauge Potential | $\operatorname{Ad}$-等变 ${\mathfrak{g}}$-值 $1$-形式 $\omega$，$\omega(X^\#) = X$；联络空间为仿射空间 | $A_\beta = g_{\alpha\beta}^{-1}A_\alpha g_{\alpha\beta} + g_{\alpha\beta}^{-1}\mathrm{d} g_{\alpha\beta}$ | 格点链变量 $U_\mu(x) \approx e^{aA_\mu(x)}$ |
| 曲率与 Bianchi 恒等式 \newline Curvature / Bianchi Identity | $\Omega = \mathrm{d}\omega + \frac{1}{2}[\omega \wedge \omega]$；$D\Omega = 0$ | $F = \mathrm{d} A + A \wedge A$，$F_\beta = g_{\alpha\beta}^{-1}F_\alpha g_{\alpha\beta}$ | 小方格 Wilson 圈 $U_\square \approx e^{a^2 F_{12}}$，迹规范不变 |
| 完整群 \newline Holonomy Group | Ambrose–Singer：完整代数由曲率值生成 | 沿回路的路径有序指数 | 平坦不等于平凡：$S^1$ 上常值势 $A = i\lambda\,\mathrm{d}\theta$（$\lambda \notin {\mathbb{Z}}$）完整非平凡 |
| Yang–Mills 与瞬子 \newline Yang–Mills / Instanton | $\mathcal{YM}(A) = \frac{1}{2}\int\|F_A\|^2$；Euler–Lagrange 方程 $\mathrm{d}_A^* F_A = 0$ | 四维：$\mathcal{YM} \ge 4\pi^2\|k\|$，等号 $\iff F_A = \pm * F_A$ | BPST 瞬子 $k = \pm 1$ |
| DUY 对应 \newline DUY / Hitchin–Kobayashi | 紧 Kähler 流形上全纯向量丛容许 Hermite–Einstein 度规 $\iff$ $\omega$-斜率多稳定 | 曲率收缩条件 $i\Lambda_\omega F_{A_h} = \lambda\,\mathrm{id}_E$ | 曲面零度情形退化为 Narasimhan–Seshadri 定理 |
| Higgs 丛与非阿贝尔 Hodge \newline Higgs Bundle / Nonabelian Hodge | 零度多稳定 Higgs 丛 $(E,\Phi)$（$\Phi \in H^0(\operatorname{End} E \otimes K_\Sigma)$）与基本群约化复表示一一对应 | Hitchin 方程：$F_A + [\Phi, \Phi^{*_h}] = 0$，$\bar{\partial}_A \Phi = 0$ | 模空间带有超 Kähler 度规与 Hitchin 完全可积纤维化 |

  
  
  
**表 A.9：第四编核心术语速查表之二：示性类、等变上同调与 Spin 几何（第 16 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| Chern–Weil 同态 \newline Chern–Weil Homomorphism | $\varphi \mapsto [\varphi(F, \dots, F)]$ 闭且与联络无关（超越公式） | $\varphi$ 取 $\operatorname{Ad}$-不变多项式，如 $\det$、$\operatorname{tr}$ | 只能看到实系数类，看不到挠类与 ${\mathbb{Z}}/2$ 类 |
| Chern、Pontryagin、Euler 类 \newline Chern / Pontryagin / Euler | $c(E) = [\det(I + \frac{i}{2\pi}F)]$；$p_k(E) = (-1)^k c_{2k}(E \otimes {\mathbb{C}})$；$e(E) = [\operatorname{Pf}(\frac{1}{2\pi}\Omega)]$ | 分裂原理 $c(E) = \prod_j(1 + x_j)$，$\operatorname{ch}(E) = \sum_j e^{x_j}$ | 格点 Berry 曲率的 Fukui–Hatsugai–Suzuki 求和给出整数 Chern 数 |
| Stiefel–Whitney 类 \newline Stiefel–Whitney Class | $w_i(E) \in H^i(M; {\mathbb{Z}}/2)$；$w_1 = 0 \iff$ 可定向 | 由 $\operatorname{Gr}_n({\mathbb{R}}^\infty)$ 的胞腔结构计算 | $w(T{\mathbb{RP}}^n) = (1 + a)^{n+1}$ |
| 等变上同调与局部化 \newline Equivariant Cohomology / ABBV | Borel 构造 $H^*_G(X) = H^*(EG \times_G X)$；环面作用的等变积分局部化至不动点集 | Cartan 模型 $\mathrm{d}_G = \mathrm{d} - \iota_{X^\#}$；$\int_M \alpha = \sum_F \int_F \frac{\iota_F^*\alpha}{e_T(\nu_F)}$ | 推出 Duistermaat–Heckman 精确稳相公式 |
| Spin 群与 Spin 结构 \newline Spin Group / Spin Structure | $\mathrm{Spin}(n) \to \mathrm{SO}(n)$ 为二重覆叠；Spin 结构存在 $\iff w_1 = w_2 = 0$ | $\operatorname{C\ell}_n$ 中关系 $v\cdot w + w\cdot v = -2g(v, w)$ | $\mathrm{Spin}(3) \cong \mathrm{SU}(2)$；${\mathbb{CP}}^2$ 非 Spin 但有 $\mathrm{Spin}^c$ 结构 |
| Dirac 算子与 Lichnerowicz 公式 \newline Dirac Operator / Lichnerowicz | $D = \sum_i e_i \cdot \nabla_{e_i}$；$D^2 = \nabla^*\nabla + \frac{1}{4}\operatorname{Scal}$ | 平直 ${\mathbb{R}}^n$ 上 $D^2 = -\sum_i \partial_i^2$ | 正标量曲率闭 Spin 流形上无非零调和旋量 |
| 正质量定理 \newline Positive Mass Theorem | 渐近平坦且 $\operatorname{Scal}_g \ge 0$ 的完备 Spin 流形满足 $m_{\mathrm{ADM}} \ge 0$，等号 $\iff {\mathbb{R}}^n$ | Witten 旋量证明：对渐近常值调和旋量积分 Lichnerowicz 恒等式 | 给出渐近平坦时对称初值的质量下界；Schoen–Yau 给出极小曲面证明 |

## A.5 第五编：整体几何综合与计算几何拓扑（第 17–20 章）

  
  
  
**表 A.10：第五编核心术语速查表之一：Hodge、谱几何、Morse 与复 Kähler 几何（第 17–18 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| Hodge 星与余微分 \newline Hodge Star / Codifferential | $\alpha \wedge *\beta = \langle\alpha, \beta\rangle\,\mathrm{d}\operatorname{Vol}$；$\mathrm{d}^*$ 为 $\mathrm{d}$ 的 $L^2$ 形式伴随 | $\mathrm{d}^* = (-1)^{n(k+1)+1} * \mathrm{d} *$（作用于 $k$-形式） | 对角离散 Hodge 星 $(*_k)_{ii} = \|\sigma_i^\star\| / \|\sigma_i\|$ |
| Hodge 分解 \newline Hodge Decomposition | $\Omega^k = \mathcal{H}^k \oplus \mathrm{d}\Omega^{k-1} \oplus \mathrm{d}^*\Omega^{k+1}$，$\mathcal{H}^k \cong H^k_{\mathrm{dR}}$ | $\Delta = \mathrm{d}\mathrm{d}^* + \mathrm{d}^*\mathrm{d}$；函数上 $\Delta = -\operatorname{div}\operatorname{grad} \ge 0$ | 稀疏最小二乘求离散 Hodge 分解；$S^1$ 上调和部分为常值分量 |
| Weyl 律与 Cheeger–Buser \newline Weyl Law / Cheeger–Buser | 特征值计数 $N(\Lambda) \sim \frac{\omega_n}{(2\pi)^n}\operatorname{Vol}(M)\Lambda^{n/2}$；谱隙受等周常数 $h(M)$ 双向夹紧 | Cheeger $\lambda_1 \ge \frac{1}{4}h(M)^2$；Buser 由 $\operatorname{Ric}$ 下界给出 $\lambda_1$ 上界 | 听鼓知维数与体积；统一 Ricci 下界下 $h\to0$ 蕴含 $\lambda_1\to0$ |
| Sunada 等谱与 Witten 形变 \newline Sunada / Witten Deformation | Gassmann 等价子群构造等谱商流形，非等距需另证；$\mathrm{d}_t = e^{-tf}\mathrm{d} e^{tf}$ 将调和形式局部化到临界点 | $\Delta_t = \Delta + t^2\|\mathrm{d} f\|^2 + t(\mathcal{L}_{\operatorname{grad} f} + \mathcal{L}_{\operatorname{grad} f}^*)$；瞬子隧穿给出 Morse 边界 | 回答“能否听出鼓的形状”（否定）；连通 Hodge 与 Morse 理论 |
| Morse 函数与 Morse 引理 \newline Morse Function / Lemma | 临界点非退化；局部 $f = c - \sum_{i \le \lambda} x_i^2 + \sum_{i > \lambda} x_i^2$ | 指标 $\lambda$ $=$ Hessian 负特征值个数 | 立式环面高度函数 $4$ 个临界点，指标 $0, 1, 1, 2$ |
| Morse 不等式与句柄 \newline Morse Inequalities / Handles | 越过指标 $\lambda$ 临界值即附着 $\lambda$-句柄；$c_k \ge b_k$，$\sum_k (-1)^k c_k = \chi$ | Morse 复形以临界点为基 | $S^n$、$T^2$、${\mathbb{CP}}^n$ 上存在完美 Morse 函数 |
| 殆复结构与可积性 \newline Almost Complex Structure | $J^2 = -1$；$N_J = 0 \iff$ 来自复结构（Newlander–Nirenberg） | $\bar{\partial} = \sum_j \mathrm{d}\bar z^j \wedge \partial_{\bar z^j}$，$H^{p,q}_{\bar{\partial}}$ | $S^6$ 的八元数标准殆复结构不可积 |
| Kähler 流形 \newline Kähler Manifold | $\omega(X, Y) = g(JX, Y)$ 且 $\mathrm{d}\omega = 0$；$\Delta_{\mathrm{d}} = 2\Delta_{\partial} = 2\Delta_{\bar{\partial}}$ | 局部势 $\omega = i\partial\bar{\partial}\phi$ | Fubini–Study 势 $\log(1 + \|z\|^2)$；Hopf 曲面 $S^1 \times S^3$ 的 $b_1 = 1$，非 Kähler |
| Hodge 菱形与 Lefschetz 硬定理 \newline Hodge Diamond / Hard Lefschetz | $h^{p,q} = h^{q,p} = h^{n-p,n-q}$；$L^k\colon H^{n-k} \xrightarrow{\cong} H^{n+k}$ | $\partial\bar{\partial}$-引理 | 紧 Kähler 流形奇数次 Betti 数为偶数 |
| Hodge 指标与 Lefschetz 超平面 \newline Hodge Index / Lefschetz | 本原空间 $P^{p,q}$ 上 $i^{p-q}Q(\alpha,\bar\beta)$ 严格正定；光滑超平面截面 $Y = M \cap H$ 的 $\pi_k, H_k$ 在 $k < n-1$ 同构 | 复曲面交截型符号差为 $(1 + 2h^{2,0},\, h^{1,1}-1)$ | 射影超曲面（$n \ge 3$）自动单连通 |
| Kodaira 消没与嵌入 \newline Kodaira Vanishing / Embedding | $L$ 正 $\Rightarrow H^q(M, K_M \otimes L) = 0$（$q > 0$）；$M$ 射影 $\iff$ 有正线丛 | 正性：$\frac{i}{2\pi}\Theta_h$ 正定 | ${\mathbb{CP}}^n$ 上 ${\mathcal{O}}(1)$ 为正线丛 |
| Calabi–Yau 流形 \newline Calabi–Yau Manifold | $c_1 = 0$ 的紧 Kähler 流形，每个 Kähler 类含唯一 Ricci 平坦度规 | 复 Monge–Ampère 方程 $(\omega + i\partial\bar{\partial}\phi)^n = e^F\omega^n$ | 复环面、K3 曲面；受限完整群 $\subseteq \mathrm{SU}(n)$ |
| 校准几何与复结构形变 \newline Calibration / Kodaira–Spencer | 闭形式 $\phi\|_V \le \mathrm{d}\operatorname{Vol}_V$ 校准子流形同调体积极小（Harvey–Lawson）；$H^2(X,T_X)=0$ 形变无障碍 | 复形变满足 Maurer–Cartan 方程 $\bar{\partial}\mu + \frac{1}{2}[\mu,\mu] = 0$ | 特殊拉格朗日与 $G_2$ 结合子流形；Calabi–Yau 由 BTT 无障碍 |

  
  
  
**表 A.11：第五编核心术语速查表之二：指标定理、计算几何与现代 TDA（第 19–20 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | DEC / Python 速查与反例 |
| --- | --- | --- | --- |
| 椭圆算子与解析指标 \newline Elliptic Operator / Index | 主符号 $\sigma(D)(\xi)$ 对 $\xi \neq 0$ 可逆；$\operatorname{ind} D = \dim\ker D - \dim\ker D^*$ | 紧扰动与同伦下指标不变 | 自伴椭圆算子指标为零 |
| Atiyah–Singer 指标定理 \newline Atiyah–Singer Index Theorem | 解析指标 $=$ 拓扑指标；扭转 Dirac 算子 $\operatorname{ind} D_E^+ = \int_M \widehat{A}(TM)\operatorname{ch}(E)$ | 四大特例：Chern–Gauss–Bonnet、Hirzebruch 符号差、HRR、$\widehat{A}$-亏格 | 截断幂级数自动展开 Todd、$L$、$\widehat{A}$ 生成函数 |
| McKean–Singer 公式 \newline McKean–Singer Formula | $\operatorname{ind} D^+ = \operatorname{str} e^{-tD^2}$ 对一切 $t > 0$ 成立 | 短时热核渐近展开给出局部指标密度 | $S^1$ 上 de Rham 复形的超迹数值恒为 $\chi(S^1) = 0$ |
| APS 带边指标与族指标 \newline APS / Families Index | $\operatorname{ind} D^+_{\mathrm{APS}} = \int_W \widehat{A}\,\operatorname{ch} - \frac{h+\eta}{2}$；族指标 $\operatorname{ch}(\operatorname{ind} D) = \pi_!(\widehat{A}(T^{\mathrm{vert}}X)\operatorname{ch} E)$ | 全局谱边界条件抑制边界非负谱；$\eta(A) = \sum_{\lambda\neq 0}\operatorname{sgn}\lambda\,\|\lambda\|^{-s}\|_0$ | $\eta$-不变量非局部，其跃变联系谱流与 Chern–Simons 类 |
| 离散外微积分与余切 Laplacian \newline DEC / Cotangent Laplacian | 离散 $\mathrm{d}_k = \partial_{k+1}^{\mathsf T}$，离散 Stokes 精确成立 | $L = \mathrm{d}_0^{\mathsf T} *_1 \mathrm{d}_0$，边权 $\frac{1}{2}(\cot\alpha_{ij} + \cot\beta_{ij})$ | `scipy.sparse.linalg.eigsh` 解广义特征问题；内边两对角和大于 $\pi$ 时权重为负 |
| Delaunay 与 Alpha 复形 \newline Delaunay / Alpha Complex | Voronoi 图的对偶神经；Alpha 复形与球并同伦等价（神经定理） | 二维 Delaunay 剖分最大化最小角 | `scipy.spatial.Delaunay`、`ConvexHull` |
| 计算几何算法与 $\varepsilon$-网 \newline Comp. Geometry / $\varepsilon$-Net | 扫描线、区域树、梯形分解点定位与有限 VC 维区域空间抽样 | Haussler–Welzl 样本量 $O(\frac{d_{\mathrm{VC}}}{\varepsilon}\log\frac{1}{\varepsilon} + \frac{1}{\varepsilon}\log\frac{1}{\delta})$ | 半空间、圆盘区域族具低 VC 维，支撑高维近似与统计学习 |
| 持续同调与稳定性 \newline Persistent Homology / Stability | 滤过诱导的持续模分解为条形码；$d_{\mathrm{B}} \le \max\|d_X - d_Y\|$ | $\mathbb{F}_2$ 上边缘矩阵的标准列约简 | Vietoris–Rips 滤过；瓶颈距离由二分图匹配精确求得 |
| Mapper 与离散 Morse 理论 \newline Mapper / Discrete Morse | Mapper 经透镜覆盖聚类构神经提取点云骨架；Forman 离散梯度场给出由临界胞腔构成的同伦等价 CW 复形 | 每单纯形逆序相邻面 $\le 1$；Morse 复形保持同调 | 大幅缩减持续同调边界矩阵规模；离散 Reeb 图逼近 |
| 图 Ricci 曲率 \newline Ollivier–Ricci / Forman–Ricci | Ollivier–Ricci 以 $W_1$ 比较邻域游走测度；Forman–Ricci 由 Bochner–Weitzenböck 组合化得 | $\kappa_{\mathrm{OR}}(x,y) = 1 - \frac{W_1(\mu_x^\alpha,\mu_y^\alpha)}{d(x,y)}$ | 可辅助识别社群团簇及网络瓶颈 |

## A.6 第六编：现代辛拓扑与非交换几何（第 21–22 章）

  
  
  
**表 A.12：第六编核心术语与“无坐标—坐标—DEC”速查表（第 21–22 章）**

  
| 术语（中文 / English） | 无坐标（内蕴）表述 | 局部坐标 / 组合表达 | 数值实验与跨卷接口 |
| --- | --- | --- | --- |
| $J$-全纯曲线与 Gromov 紧性 \newline $J$-Holomorphic Curve / Compactness | $\bar{\partial}_J u = \frac{1}{2}(\mathrm{d} u + J\circ\mathrm{d} u\circ j) = 0$；固定定义域拓扑型并控制能量，允许节点与气泡形成 | 能量恒等式 $E(u) = \int_\Sigma u^*\omega + \int_\Sigma \|\bar{\partial}_J u\|_{g_J}^2\,\mathrm{d}\operatorname{Vol}_\Sigma$ | 衔接第 8、18 章殆复/Kähler 结构；支撑 Floer 与 Gromov–Witten 不变量 |
| Hamiltonian Floer 与 Arnold 猜想 \newline Hamiltonian Floer / Arnold Conj. | 作用泛函 $\mathcal{A}_H$ 的 Morse 理论；$HF^*(M, H) \cong QH^*(M)$ 给出周期轨下界 | Floer 圆柱方程 $\partial_s u + J_t(\partial_t u - X_{H_t}(u)) = 0$ | 非退化不动点数 $\ge \sum b_k(M)$；衔接第 17 章 Morse 同调 |
| Lagrangian Floer 与 Maslov 指标 \newline Lagrangian Floer / Maslov Index | 横截对 $(L_0, L_1)$ 交点生成复形 $CF^*(L_0, L_1)$，圆盘气泡生成障碍曲率 $\mathfrak{m}_0$ | 弱无障碍时 $(\mu^1)^2 = (W(L_1) - W(L_0))\mathrm{id}$；${\mathbb{CP}}^1$ 赤道 $\zeta = \pm 1$ 得 $W = \pm 2T^{2\pi}$ | 相对 $\mathrm{Spin}$ 定向定符号；衔接第 16、18 章 |
| Fukaya $A_\infty$-范畴与正合三角 \newline Fukaya $A_\infty$-Category / Seidel Triangle | 对象为无障碍 Lagrangian，态射为 $CF^*(L_0, L_1)$，计数全纯 $(k+1)$-边形定义 $\mu^k$ | Stasheff 多面体给出 $\sum (-1)^*\mu^{k+1-\ell}(\dots, \mu^\ell(\dots), \dots) = 0$ | Python 验证 ${\mathbb{T}}^2$ 仿射直线三角形面积、$\theta$-函数与结合律；衔接卷一第 14、17 章与卷四第 16、20 章 |
| 谱三元组与 Connes 距离 \newline Spectral Triple / Connes Distance | $(\mathcal{A}, \mathcal{H}, D)$：$*$-代数表示、紧预解式自伴 Dirac 算子与有界换位子 $[D, a]$ | $d_D(\varphi, \psi) = \sup\{\|\varphi(a) - \psi(a)\| : \\|[D, a]\\|_{\mathrm{op}} \le 1\}$ 还原测地距离 | 两点空间 $d = 1/\|m\|$ 与 $S^1$ 弧长精确验证；衔接第 16 章 $\mathrm{Spin}$/Dirac 算子 |
| 非交换环面与 Powers–Rieffel 投射 \newline Noncommutative Torus / PR Projection | 由 $VU = e^{2\pi i\theta} UV$ 生成的 $C^*$-代数 $A_\theta$；迹 $\tau(e) = \theta$ 实现非平凡 $K_0(A_\theta)$ | $e = f(U) + g(U)V + V^*g(U)$；第一 Chern 数 $6\int_0^\varepsilon g^2 f'\,\mathrm{d} x = 1$ | Python 检验 $\\|e^2-e\\| \le 1.2\times 10^{-14}$ 与离散 Chern 数收敛至 $1$ |
| Dixmier 迹、循环上同调与局部指标 \newline Dixmier Trace / Cyclic / Local Index | $\operatorname{Tr}_\omega$ 杀死迹类 $\mathcal{L}^1$ 并还原体积积分；$(b, B)$-双复形配对 $K_*$ 与 $HP^*$ | $B = Ns(1-\lambda)$ 满足 $b^2 = B^2 = bB + Bb = 0$；Connes–Moscovici 留数公式 | 衔接卷四第 6 章循环同调与本卷第 19 章指标定理 |
| TKNN 不变量与 Baum–Connes \newline TKNN / Baum–Connes Assembly Map | 装配映射 $\mu_\Gamma\colon K_*^{\mathrm{top}}(\underline{E}\Gamma) \to K_*(C^*_r(\Gamma))$；无挠群上若为同构则推出 Novikov 与幂等元猜想 | 量子霍尔谱隙 Chern 数满足 TKNN 方程 $q d_r + p c_r = r$（$\|c_r\| < q/2$） | Python 验证 Harper 算子 $p/q = 1/3, 1/5, 2/5, 1/7, 2/7, 3/7$ |
