# 第 12 章 Ising/Potts 格点模型、反射正性与重正化群（RG）

> [!TIP] 从格点精确解、关联不等式与反射正性通往临界不动点与标度普适性
> 第 11 章从无限体 DLR 方程出发确立了相变的存在性与二维连续对称性的不可破缺，但尚未回答临界点附近究竟发生何种定量奇异行为：自由能的奇异性阶数、临界指数为何与微观格点细节无关、高维模型为何退化为高斯场、三维连续自旋模型又如何打破二维禁令涌现长程有序。本章以四根支柱正面回答这些问题：(1) 在二维平面图上建立 Kramers–Wannier 高低温对偶与 Kac–Ward 组合行列式，完整导出 Onsager 精确自由能与比热对数发散，并打造 GKS、FKG、GHS 与 Aizenman 随机电流工具箱，阐明 $d \ge 4$ 标度极限的高斯平凡性；(2) 建立格点反射正性、棋盘估计与高斯支配不等式（为第 13 章欧氏场论的 Osterwalder–Schrader 公理奠基），完整证明 Fröhlich–Simon–Spencer 红外界与 $d \ge 3$ 连续对称长程有序相变；(3) 形式化 Kadanoff–Wilson 重正化群半群，由不动点线性化推导全部临界指数标度律与 Wilson–Fisher $\varepsilon = 4 - d$ 展开，并在 Dyson 层级模型中给出严格 RG 谱分析；(4) 借助 Fortuin–Kasteleyn 随机簇表示（回调卷七第 12 章）揭示二维 $q$-态 Potts 模型 $q \le 4$ 连续相变与 $q > 4$ 一级相变的二分机制，并以 Python 数值实验校验 Onsager 精确曲线与 Migdal–Kadanoff 实空间 RG 流。

## 12.1 二维 Ising 精确解与关联不等式工具箱

设 $G = (V, E)$ 为有限无向图。自旋构型 $\sigma \in \{-1, +1\}^V$ 上的铁磁 Ising 哈密顿量定义为

$$
H_G(\sigma) \coloneqq -\sum_{e=\{x,y\}\in E} J_e\,\sigma_x\sigma_y - \sum_{x\in V} h_x\,\sigma_x, \tag{12.1}
$$

其中耦合常数 $J_e \ge 0$、外场 $h_x \in {\mathbb{R}}$。在逆温度 $\beta > 0$ 下，配分函数记作 $Z_G(\beta) \coloneqq \sum_{\sigma\in\{\pm 1\}^V} e^{-\beta H_G(\sigma)}$，期望记作 $\langle f \rangle_{G,\beta} \coloneqq Z_G(\beta)^{-1}\sum_{\sigma} f(\sigma) e^{-\beta H_G(\sigma)}$。在零外场均匀情形（$J_e \equiv 1, h_x \equiv 0$）下，二维平面图的配分函数服从精确的高低温对偶。

> [!IMPORTANT] 命题 12.1（Kramers–Wannier 高低温对偶）
> 设 $G = (V, E)$ 为有限连通平面图，$G^* = (V^*, E^*)$ 为其平面几何对偶图（$V^*$ 包含外部面，满足 Euler 公式 $|V| - |E| + |V^*| = 2$ 与 $|E^*| = |E|$）。在零外场均匀耦合 $J_e \equiv 1$ 与自由边界条件下，记对偶逆温度 $\beta^* > 0$ 由
>
> $$
> e^{-2\beta^*} = \tanh\beta \quad \Longleftrightarrow \quad \sinh(2\beta)\,\sinh(2\beta^*) = 1 \tag{12.2}
> $$
>
>   唯一确定，则成立精确配分函数对偶恒等式
>
> $$
> Z_G^{\mathrm{free}}(\beta)
>     = 2^{(|V| - |V^*|)/2}\,\bigl(\sinh 2\beta\bigr)^{|E|/2}\,Z_{G^*}^{\mathrm{free}}(\beta^*). \tag{12.3}
> $$
>
>   特别地，对自对偶二维方格 ${\mathbb{Z}}^2$（热力学极限中 $|V^*|/|V| \to 1,\, |E|/|V| \to 2$），单位格点自由能（气压）$\psi(\beta) \coloneqq \lim_{L\to\infty}\frac{1}{L^2}\ln Z_{\Lambda_L}(\beta)$ 满足 $\psi(\beta) = \psi(\beta^*) + \ln(\sinh 2\beta)$；其唯一自对偶点位于
>
> $$
> \sinh(2\beta_c) = 1 \quad \Longleftrightarrow \quad \beta_c = \frac{1}{2}\ln(1 + \sqrt{2}) \approx 0.440687. \tag{12.4}
> $$

**证明.** 记 $\mathcal{E}(G) \coloneqq \{A \subseteq E : \forall x\in V,\ \deg_A(x) \in 2{\mathbb{Z}}\}$ 为 $G$ 的全体偶子图（Euler 子图）之集。利用恒等式 $e^{\beta \sigma_x\sigma_y} = \cosh\beta\,(1 + \sigma_x\sigma_y\tanh\beta)$ 展开乘积并交换求和次序：

$$
Z_G^{\mathrm{free}}(\beta)
    = (\cosh\beta)^{|E|} \sum_{A \subseteq E} (\tanh\beta)^{|A|}
      \sum_{\sigma\in\{\pm 1\}^V} \prod_{x\in V} \sigma_x^{\deg_A(x)}.
$$

  单点求和 $\sum_{\sigma_x=\pm 1}\sigma_x^{\deg_A(x)}$ 在 $\deg_A(x)$ 为偶时等于 $2$、为奇时等于 $0$，从而得到**高温展开**（high-temperature expansion）：

$$
Z_G^{\mathrm{free}}(\beta) = 2^{|V|}(\cosh\beta)^{|E|} \sum_{A \in \mathcal{E}(G)} (\tanh\beta)^{|A|}. \tag{12.5}
$$

  另一方面，对对偶图 $G^*$ 上的自旋构型 $\tau \in \{\pm 1\}^{V^*}$，定义其 Peierls 畴壁子图 $A(\tau) \coloneqq \{e\in E : e^* = \{f_1, f_2\},\ \tau_{f_1}\tau_{f_2} = -1\}$。围绕 $G$ 的任一顶点 $x$ 沿对偶面环行一周，自旋 $\tau$ 变号次数必为偶数，故 $A(\tau) \in \mathcal{E}(G)$；反之，由平面拓扑单连通性（$H^1(S^2;{\mathbb{Z}}_2) = 0$），每个偶子图 $A \in \mathcal{E}(G)$ 将平面分割为可二染色的面区域，故在固定外部面自旋 $\tau_{f_\infty} \in \{\pm 1\}$ 的两种全局翻转下，映射 $\tau \mapsto A(\tau)$ 是从 $\{\pm 1\}^{V^*}$ 到 $\mathcal{E}(G)$ 的严格 $2$-对-$1$ 满射。由于 $\sum_{e^*\in E^*}\tau_{f_1}\tau_{f_2} = |E| - 2|A(\tau)|$，即得**低温展开**（low-temperature expansion）：

$$
Z_{G^*}^{\mathrm{free}}(\beta^*) = 2 e^{\beta^* |E|} \sum_{A \in \mathcal{E}(G)} e^{-2\beta^* |A|}.
$$

  令 $e^{-2\beta^*} = \tanh\beta$，直接验证 $\sinh(2\beta^*) = \frac{1 - e^{-4\beta^*}}{2e^{-2\beta^*}} = \frac{1 - \tanh^2\beta}{2\tanh\beta} = \frac{1}{\sinh(2\beta)}$，同时 $\frac{\cosh\beta}{e^{\beta^*}} = \cosh\beta\sqrt{\tanh\beta} = \sqrt{\frac{1}{2}\sinh 2\beta}$。比对高低温展开并代入 Euler 公式 $|V| - 1 - |E|/2 = (|V| - |V^*|)/2$ 即得 (12.3)。在 ${\mathbb{Z}}^2$ 上对有限方盒取 $\frac{1}{|V|}\ln$ 并令边界项趋零（体积–边界比 $O(L^{-1})$）即得热力学对偶关系与自对偶点 (12.4)。 $\blacksquare$

Kramers–Wannier 对偶确定了唯一候选临界点，但要严格证明 $\beta_c$ 确为奇点并精确求出自由能与比热指数，需要把偶子图求和 (12.5) 转化为线性代数的行列式计算。

> [!IMPORTANT] 定理 12.2（Kac–Ward 组合行列式定理）
> 设有限平面图 $G = (V, E)$ 以直线段无交叉嵌入 ${\mathbb{R}}^2$，每条边赋权 $x_e \in {\mathbb{R}}$。令 $\vec{E}$ 为全部 $2|E|$ 条有向边之集；对 $e = (u, v) \in \vec{E}$，记起点 $o(e) = u$、终点 $t(e) = v$、反向边 $\bar{e} = (v, u)$。对满足 $t(e) = o(e')$ 且 $e' \neq \bar{e}$ 的有向边对，记 $\angle(e, e') \in (-\pi, \pi)$ 为从向量 $\vec{e}$ 转向 $\vec{e}'$ 的有向转角（逆时针为正）。定义 $2|E|\times 2|E|$ 复矩阵 $T(G; x)$（**Kac–Ward 转移矩阵**）为
>
> $$
> T_{e, e'} \coloneqq
>     \begin{cases}
>       x_e\,\exp\!\bigl(\frac{i}{2}\angle(e, e')\bigr), & t(e) = o(e') \text{ 且 } e' \neq \bar{e}, \\
>       0, & \text{其他情形}.
>     \end{cases} \tag{12.6}
> $$
>
>   则偶子图生成函数是下列行列式在 $x=0$ 处常数项为 $1$ 的多项式平方根：
>
> $$
> \Bigl(\sum_{A \in \mathcal{E}(G)} \prod_{e\in A} x_e\Bigr)^2
>     = \det\bigl(I - T(G; x)\bigr). \tag{12.7}
> $$
>
>   特别地，取 $x_e = \tanh(\beta J_e)$ 即得零外场自由边界配分函数
>
> $$
> \bigl(Z_G^{\mathrm{free}}(\beta)\bigr)^2
>     = 2^{2|V|}\Bigl(\prod_{e\in E}\cosh^2(\beta J_e)\Bigr)\det\bigl(I - T(G; \tanh(\beta J))\bigr).
> $$

**证明概要（Fisher 二聚体与 Kasteleyn Pfaffian 等价）.** 先看组合机理：将 $\det(I - T)$ 按置换展开为有向边图上互不相交的有向闭圈族之和。每条简单无自交平面闭圈 $\gamma$ 的总有向转角由 Whitney–Graustein 定理必为 $\pm 2\pi$，故半转角相因子之积为 $e^{\pm i\pi} = -1$，恰好抵消置换分解中每个循环的负号；而含自交的浸入闭圈每增加一次横截自交便额外翻转一次符号，从而与无交重组配对严格相消。

  严格代数证明通过二聚体（完美匹配）与 Kasteleyn Pfaffian 完成：(1) **Fisher 修饰图构造**：将 $G$ 中每个度为 $d_v$ 的顶点 $v$ 替换为由 $d_v$ 个“终端顶点”与若干内部三角形构成的平面小装置 $G_F$，并在每条原边 $e$ 中间保留对应边（赋权 $x_e$，装置内部边赋权 $1$）。每个偶子图 $A \in \mathcal{E}(G)$ 与 $G_F$ 上的二聚体完美匹配集合建立精确对应（在每个顶点装置处，偶数条外部选中边恰好唯一地或按已知配对补全为内部匹配）。(2) **Kasteleyn 定向与 Pfaffian**：为平面图 $G_F$ 赋予 Kasteleyn 定向（使每个内部面边界上顺时针定向的边数为奇数），构造相应加权反对称邻接矩阵 $K$。由 Kasteleyn 定理，所有完美匹配的加权和恰等于 $\mathrm{Pf}(K) = \sum_{A\in\mathcal{E}(G)}\prod_{e\in A} x_e$，从而 $\det(K) = \mathrm{Pf}(K)^2$。(3) **Schur 补约化**：在 $G_F$ 的顶点集合上按内部顶点与终端边对作分块，利用转角因子 $e^{\frac{i}{2}\angle(e, e')}$ 编码 Kasteleyn 定向在节点处的局部绕数符号，对内部块取 Schur 补将 $\det(K)$ 精确化简为 $\det(I - T(G; x))$（相差单位模常数 $1$），即证 (12.7)。 $\blacksquare$

#### 例 12.3（正方形图 $C_4$ 上的对偶与 Kac–Ward 行列式核验）

  取 $G = C_4$（$|V| = 4,\, |E| = 4,\, |V^*| = 2$，含内外两面），$\mathcal{E}(C_4) = \{\emptyset, E\}$。高温展开给出 $Z_{C_4}^{\mathrm{free}}(\beta) = 16(\cosh\beta)^4(1 + x^4)$（$x = \tanh\beta$）；对偶图 $G^*$ 为由 4 条平行边连接的两顶点，故 $Z_{G^*}^{\mathrm{free}}(\beta^*) = 2(e^{4\beta^*} + e^{-4\beta^*}) = 2\tanh^{-2}\beta(1 + x^4)$，直接核验 (12.3) 右端 $2^{(4-2)/2}(\sinh 2\beta)^2 Z_{G^*}^{\mathrm{free}}(\beta^*) = 2(2\sinh\beta\cosh\beta)^2 \cdot 2\frac{\cosh^2\beta}{\sinh^2\beta}(1+x^4) = Z_{C_4}^{\mathrm{free}}(\beta)$。另一方面，$C_4$ 的 $8$ 条有向边分为逆时针与顺时针两个长度为 $4$ 的独立循环，每步转角分别为 $+\frac{\pi}{2}$ 与 $-\frac{\pi}{2}$，故 $T(C_4; x)$ 分解为两个 $4\times 4$ 循环块，每块特征多项式在 $1$ 处取值为 $1 - (x e^{\pm i\pi/4})^4 = 1 + x^4$，于是 $\det(I - T) = (1 + x^4)^2$，正平方根精确重现偶子图和 $1 + x^4$。

环面上需区分沿两个周期方向的边界符号。对四种符号选择分别作离散 Fourier 变换，即可计算二维 Ising 模型的热力学极限。

> [!IMPORTANT] 定理 12.4（Onsager 二维精确自由能与比热对数发散）
> 在二维方格 ${\mathbb{Z}}^2$ 上，零外场均匀铁磁 Ising 模型的单位格点热力学自由能 $\psi(\beta) \coloneqq \lim_{L\to\infty}\frac{1}{L^2}\ln Z_{\Lambda_L}(\beta)$ 具有精确闭式积分表示：
>
> $$
> \begin{aligned}
>     \psi(\beta)
>     &= \ln 2 + \frac{1}{2}\int_{[-\pi,\pi]^2}
>        \ln\Bigl[\cosh^2(2\beta) \\
>     &\qquad\qquad - \sinh(2\beta)(\cos p_1 + \cos p_2)\Bigr]\,\frac{\mathrm{d} p_1\,\mathrm{d} p_2}{(2\pi)^2}.
>   \end{aligned} \tag{12.8}
> $$
>
>   函数 $\psi(\beta)$ 在 $(0, +\infty)\setminus\{\beta_c\}$ 上实解析，而在临界点 $\beta_c = \frac{1}{2}\ln(1+\sqrt{2})$ 处出现连续相变：内能 $u(\beta) = -\psi'(\beta)$ 连续且 $u(\beta_c) = -\sqrt{2}$，而定容比热 $c_v(\beta) = \beta^2 \psi''(\beta)$ 在 $t \coloneqq (T - T_c)/T_c \to 0$ 时呈现对称对数发散（临界指数 $\alpha = 0$）：
>
> $$
> c_v(\beta) = \frac{8}{\pi}\beta_c^2 \ln\frac{1}{|t|} + O(1). \tag{12.9}
> $$

**证明.** 在 $L\times L$ 方盒 $\Lambda_L \subset {\mathbb{Z}}^2$ 上，自由边界与周期环面边界的单位格点自由能极限相同（仅差 $O(L^{-1})$ 边界项）。在平移不变的周期方格 ${\mathbb{T}}_L^2$ 上，每个顶点出发有 4 条有向边（东 $+1$、北 $+2$、西 $-1$、南 $-2$）。取平面波基 $e^{i p\cdot x}$（$p = (p_1, p_2) \in \frac{2\pi}{L}{\mathbb{Z}}^2 \cap [-\pi,\pi)^2$），记 $z \coloneqq \tanh\beta$ 与 $\alpha \coloneqq e^{i\pi/4}$，则 Kac–Ward 矩阵分块对角化为 $4\times 4$ 动量块 $\widehat{T}(p) = z\,D(p) M$，其中 $D(p) \coloneqq \operatorname{diag}(e^{ip_1}, e^{ip_2}, e^{-ip_1}, e^{-ip_2})$ 且

$$
M \coloneqq
    \begin{pmatrix}
      1 & \alpha & 0 & \bar{\alpha} \\
      \bar{\alpha} & 1 & \alpha & 0 \\
      0 & \bar{\alpha} & 1 & \alpha \\
      \alpha & 0 & \bar{\alpha} & 1
    \end{pmatrix}.
$$

  直接展开 $4\times 4$ 行列式（利用 $\alpha^2 = i,\, \alpha + \bar{\alpha} = \sqrt{2},\, \alpha\bar{\alpha} = 1$）得

$$
\det\bigl(I_4 - \widehat{T}(p)\bigr)
    = (1 + z^2)^2 - 2z(1 - z^2)(\cos p_1 + \cos p_2).
$$

  代入 $z = \tanh\beta$ 并乘以每个格点对应的边权因子 $(\cosh\beta)^4$，利用 $\cosh^2\beta(1+z^2) = \cosh(2\beta)$ 与 $2z(1-z^2)\cosh^4\beta = \sinh(2\beta)$，得

$$
\cosh^4\beta\,\det\bigl(I_4 - \widehat{T}(p)\bigr)
    = \cosh^2(2\beta) - \sinh(2\beta)(\cos p_1 + \cos p_2).
$$

  先设 $\beta\ne\beta_c$。由环面 Kac–Ward 公式，四种自旋结构对应的行列式平方根 $P_\delta$ 是带符号的偶子图和，动量网格分别平移 $\frac{2\pi}{L}\delta$（$\delta\in\{0,\frac12\}^2$）。无符号偶子图和 $P$ 为这四项以系数 $\pm\frac12$ 作的线性组合，故

$$
\max_\delta|P_\delta|\le P\le 2\max_\delta|P_\delta|.
$$

  四个网格上的对数被积函数均连续且有相同的积分极限，从而得 (12.8)。当 $\beta=\beta_c$ 时，周期网格的零动量块行列式为零，改由连续性取极限。气压因每格点能量有界而连续，下式表明临界附近对数奇性受可积的 $C+2|\ln|p||$ 控制。

  令 $m(\beta) \coloneqq \sinh(2\beta) - 1$，被积对数的宗量可改写为

$$
\Delta(\beta, p) \coloneqq m(\beta)^2 + \sinh(2\beta)\bigl(2 - \cos p_1 - \cos p_2\bigr) \ge m(\beta)^2.
$$

  当 $\beta \neq \beta_c$ 时 $m(\beta) \neq 0$，对数的宗量在 $[-\pi,\pi]^2$ 上严格为正且可解析延拓至复邻域，故 $\psi(\beta)$ 实解析。在 $\beta \to \beta_c$ 时，$\Delta(\beta, p)$ 仅在 $p = (0,0)$ 处趋零，展开 $\Delta(\beta, p) = m(\beta)^2 + \frac{1}{2}|p|^2 + O(|m||p|^2 + |p|^4)$，其中 $m'(\beta_c) = 2\cosh(2\beta_c) = 2\sqrt{2}$。对 $\beta$ 求二阶导数并孤立小圆盘 $|p| \le \delta$ 的奇异贡献：

$$
\begin{aligned}
\psi''(\beta)
    &= \frac{1}{2}\int_{|p|\le\delta} \frac{2(m'(\beta))^2}{m(\beta)^2 + \frac{1}{2}|p|^2}\,\frac{\mathrm{d}^2 p}{(2\pi)^2} + O(1) \\
    &= \frac{(m'(\beta_c))^2}{4\pi}\int_0^{\delta^2}\frac{\mathrm{d} u}{m(\beta)^2 + \frac{1}{2}u} + O(1)
     = \frac{8}{\pi}\ln\frac{1}{|\beta - \beta_c|} + O(1).
\end{aligned}
$$

  乘以 $\beta^2 = \beta_c^2 + O(|\beta - \beta_c|)$ 并利用 $|\beta - \beta_c| \sim \beta_c |t|$ 即得 (12.9)（完整内能计算与椭圆积分闭式见习题 12.2）。 $\blacksquare$

> **注 12.5（二维 Ising 自发磁化强度与 Yang 公式）**：
  在低温相 $\beta > \beta_c$ 中，二维方格 Ising 模型的自发磁化强度由 Toeplitz 行列式渐近分析（Szegő 强极限定理）精确给出：

$$
m_*(\beta) \coloneqq \lim_{h \to 0^+} \langle \sigma_0 \rangle_{\beta, h}
    = \bigl(1 - \sinh^{-4}(2\beta)\bigr)^{1/8}, \qquad \beta > \beta_c, \tag{12.10}
$$

  这立即给出二维 Ising 磁化临界指数 $\beta_{\mathrm{crit}} = \frac{1}{8}$。此外，式 (12.8) 的内层积分可由 $\int_{-\pi}^{\pi}\ln(A - B\cos\theta)\frac{\mathrm{d}\theta}{2\pi} = \ln\bigl(\frac{A + \sqrt{A^2 - B^2}}{2}\bigr)$ 降为一维积分，而内能与比热可用第一、二类完全椭圆积分 $K(\kappa), E(\kappa)$（模数 $\kappa \coloneqq \frac{2\sinh(2\beta)}{\cosh^2(2\beta)}$）精确闭合表达。

在高维（$d \ge 3$）格点上，通常没有已知的自由能闭式解，此时单调性与凹凸性**关联不等式**（correlation inequalities）以及随机电流几何表示成为分析相变与临界行为的决定性武器。

> [!IMPORTANT] 定理 12.6（GKS、FKG 与 GHS 关联不等式）
> 考虑有限图 $G = (V, E)$ 上含铁磁耦合 $J_e \ge 0$ 的 Ising 模型 (12.1)（将 $\beta$ 吸收进 $J_e, h_x$），对任意子集 $A \subseteq V$ 记 $\sigma_A \coloneqq \prod_{x\in A}\sigma_x$。
>
> 1. **GKS 第一与第二不等式**：若所有外场 $h_x \ge 0$，则对任意 $A, B \subseteq V$，
>
> $$
> \langle \sigma_A \rangle \ge 0,
>         \qquad
>         \langle \sigma_A \sigma_B \rangle - \langle \sigma_A \rangle\langle \sigma_B \rangle \ge 0. \tag{12.11}
> $$
>
>       特别地，$\frac{\partial\langle \sigma_A \rangle}{\partial J_e} \ge 0$ 且 $\frac{\partial\langle \sigma_A \rangle}{\partial h_x} \ge 0$，所有自旋关联关于铁磁耦合与非负外场单调不减。
> 2. **FKG 正关联不等式**：对任意实外场 $h_x \in {\mathbb{R}}$（可负）及关于偏序 $\sigma \le \sigma'$（逐点 $\sigma_x \le \sigma'_x$）递增的任意函数 $f, g : \{\pm 1\}^V \to {\mathbb{R}}$，成立 $\langle fg \rangle \ge \langle f \rangle\langle g \rangle$。
> 3. **GHS（Griffiths–Hurst–Sherman）不等式**：若所有 $J_e \ge 0$ 且 $h_x \ge 0$，则对任意 $x, y, z \in V$，三点截断关联（磁化率对外场的导数）满足
>
> $$
> \begin{aligned}
>         u_3(x, y, z) &\coloneqq \frac{\partial^2 \langle \sigma_x \rangle}{\partial h_y\,\partial h_z}
>         = \langle \sigma_x\sigma_y\sigma_z \rangle - \langle \sigma_x \rangle\langle \sigma_y\sigma_z \rangle \\
>         &\quad - \langle \sigma_y \rangle\langle \sigma_x\sigma_z \rangle - \langle \sigma_z \rangle\langle \sigma_x\sigma_y \rangle + 2\langle \sigma_x \rangle\langle \sigma_y \rangle\langle \sigma_z \rangle \le 0.
>       \end{aligned} \tag{12.12}
> $$
>
>       特别地，磁化强度 $h \mapsto \langle \sigma_x \rangle_h$ 在 $[0, +\infty)$ 上凹，磁化率 $\chi(h) = \sum_{y}\frac{\partial\langle\sigma_0\rangle}{\partial h_y}$ 在 $h \ge 0$ 上单调不增。

**证明.** (1) 高温幂级数展开的直接证明留作习题 12.3（亦可由下文引理 12.7 直接推出）。

  (2) 回调卷七第 12 章的 FKG 格条件，只需检验 Gibbs 权重 $\mu(\sigma) \propto e^{-H_G(\sigma)}$ 对任意 $\sigma, \sigma' \in \{\pm 1\}^V$ 满足 $\mu(\sigma \vee \sigma')\mu(\sigma \wedge \sigma') \ge \mu(\sigma)\mu(\sigma')$。对任意实数 $a, a', b, b'$，利用 $a \vee a' = \frac{1}{2}(a + a' + |a - a'|)$ 与 $a \wedge a' = \frac{1}{2}(a + a' - |a - a'|)$ 直接化简：

$$
(a\vee a')(b\vee b') + (a\wedge a')(b\wedge b') - ab - a'b'
    = \frac{|a - a'|\,|b - b'| - (a - a')(b - b')}{2} \ge 0.
$$

  外场项满足 $(\sigma_x\vee\sigma'_x) + (\sigma_x\wedge\sigma'_x) = \sigma_x + \sigma'_x$ 严格相消；因 $J_e \ge 0$，立即得 $-H_G(\sigma\vee\sigma') - H_G(\sigma\wedge\sigma') \ge -H_G(\sigma) - H_G(\sigma')$，故由 FKG 定理得证。

  (3) 取四份独立的 Ising 副本 $\sigma^{(1)}, \sigma^{(2)}, \sigma^{(3)}, \sigma^{(4)}$，在每个顶点 $v \in V$ 引入 Hadamard 正交线性变换：

$$
\begin{aligned}
p_v &\coloneqq \frac{\sigma^{(1)}_v + \sigma^{(2)}_v + \sigma^{(3)}_v + \sigma^{(4)}_v}{2}, &
    u_v &\coloneqq \frac{-\sigma^{(1)}_v - \sigma^{(2)}_v + \sigma^{(3)}_v + \sigma^{(4)}_v}{2}, \\
    w_v &\coloneqq \frac{\sigma^{(1)}_v - \sigma^{(2)}_v + \sigma^{(3)}_v - \sigma^{(4)}_v}{2}, &
    w'_v &\coloneqq \frac{\sigma^{(1)}_v - \sigma^{(2)}_v - \sigma^{(3)}_v + \sigma^{(4)}_v}{2}.
\end{aligned}
$$

  因变换矩阵正交，对每条边 $e = \{a, b\}$ 成立 $\sum_{k=1}^4 \sigma^{(k)}_a\sigma^{(k)}_b = p_a p_b + u_a u_b + w_a w_b + w'_a w'_b$，且 $\sum_{k=1}^4 \sigma^{(k)}_v = 2 p_v$。直接展开独立副本乘积期望可核验恒等式

$$
-u_3(x, y, z) = \mathbb{E}\bigl[(w_x + w'_x)(w_y + w'_y)\,u_z\bigr]
$$

  （因为 $w_v + w'_v = \sigma^{(1)}_v - \sigma^{(2)}_v$ 与 $u_z = \frac{1}{2}(\sigma^{(3)}_z + \sigma^{(4)}_z - \sigma^{(1)}_z - \sigma^{(2)}_z)$）。将四副本联合权重 $\exp\bigl(\sum_{e} J_e(p_a p_b + u_a u_b + w_a w_b + w'_a w'_b) + 2\sum_v h_v p_v\bigr)$ 按非负参数 $J_e, h_v \ge 0$ 展开为泰勒级数，乘以 $(w_x + w'_x)(w_y + w'_y)u_z$ 后逐项求和，每一项在各顶点 $v$ 上因子化为单点矩之和 $S(a, b, c, d) \coloneqq \sum_{\sigma \in \{\pm 1\}^4} w^a (w')^b p^c u^d$（$a,b,c,d \in {\mathbb{Z}}_{\ge 0}$）。将 $16$ 个单点构型按 $\sigma^{(1)} = \pm\sigma^{(2)}$ 与 $\sigma^{(3)} = \pm\sigma^{(4)}$ 分为四组：(a) $w = w' = 0$ 且 $(p, u) \in \{(\pm 2, 0), (0, \pm 2)\}$，贡献非负；(b) $p = u = 0$ 且 $(w, w') \in \{(\pm 2, 0), (0, \pm 2)\}$，贡献非负；(c) $(p, u) = (\sigma^{(1)}, -\sigma^{(1)})$、$(w, w') = (\sigma^{(3)}, -\sigma^{(3)})$ 与 (d) $(p, u) = (\sigma^{(3)}, \sigma^{(3)})$、$(w, w') = (\sigma^{(1)}, \sigma^{(1)})$ 两组之和精确等于 $(1 + (-1)^{a+b})(1 + (-1)^{c+d})(1 + (-1)^{b+d}) \ge 0$。故 $S(a,b,c,d) \ge 0$ 对一切非负整数成立，逐项非负即证 $-u_3(x,y,z) \ge 0$。 $\blacksquare$

为刻画零外场铁磁 Ising 模型的四点截断关联（Ursell 函数）并在 $d \ge 4$ 维严格建立标度极限的高斯平凡性，引入**随机电流表示**（random current representation）。

在零外场铁磁 Ising 模型 $H_G(\sigma) = -\sum_{e\in E} J_e\sigma_x\sigma_y$（吸收 $\beta$ 入 $J_e \ge 0$）中，将每条边的 Boltzmann 因子展开为 $e^{J_e\sigma_x\sigma_y} = \sum_{n_e=0}^\infty \frac{J_e^{n_e}}{n_e!}(\sigma_x\sigma_y)^{n_e}$。称映射 $\mathbf{n} : E \to {\mathbb{Z}}_{\ge 0}$ 为一条**电流**（current），定义其权重与**源点集**（source set）分别为

$$
w(\mathbf{n}) \coloneqq \prod_{e\in E}\frac{J_e^{n_e}}{n_e!},
  \qquad
  \partial\mathbf{n} \coloneqq \Bigl\{x\in V : \sum_{e \ni x} n_e \text{ 为奇数}\Bigr\}. \tag{12.13}
$$

对自旋求和即得对任意 $A \subseteq V$ 成立 $\sum_{\sigma}\sigma_A e^{-H_G(\sigma)} = 2^{|V|}\sum_{\partial\mathbf{n} = A} w(\mathbf{n})$，因而 $\langle \sigma_A \rangle = Z_G(A)/Z_G(\emptyset)$，其中 $Z_G(A) \coloneqq \sum_{\partial\mathbf{n} = A} w(\mathbf{n})$。源点按奇偶性计数，重复出现的点成对抵消。对满足 $Z_G(A)Z_G(B)>0$ 的源点集 $A, B \subseteq V$，记 ${\mathbb{P}}_{A, B}$ 为两条独立随机电流 $(\mathbf{n}_1, \mathbf{n}_2)$ 的联合概率测度，权重正比于 $w(\mathbf{n}_1) w(\mathbf{n}_2)\mathbf{1}_{\{\partial\mathbf{n}_1 = A,\,\partial\mathbf{n}_2 = B\}}$。

> [!IMPORTANT] 引理 12.7（随机电流切换引理）
> 设 $A, B \subseteq V$，且 $F$ 为仅依赖于电流之和 $\mathbf{m} = \mathbf{n}_1 + \mathbf{n}_2$ 的任意函数。记 $\mathcal{F}_B$ 为多重图 $\mathbf{m}$ 中存在子电流 $\mathbf{k} \le \mathbf{m}$ 满足 $\partial\mathbf{k} = B$ 的事件（特别当 $B = \{x, y\}$ 时，$\mathbf{m} \in \mathcal{F}_{\{x,y\}}$ 当且仅当 $x$ 与 $y$ 在开放边集 $\{e\in E : m_e > 0\}$ 中连通，记作 $x \xleftrightarrow{\mathbf{m}} y$）。则成立**切换引理**（switching lemma）：
>
> $$
> \sum_{\substack{\partial\mathbf{n}_1 = A \\ \partial\mathbf{n}_2 = B}} w(\mathbf{n}_1) w(\mathbf{n}_2) F(\mathbf{n}_1 + \mathbf{n}_2)
>     = \sum_{\substack{\partial\mathbf{n}_1 = A\triangle B \\ \partial\mathbf{n}_2 = \emptyset}} w(\mathbf{n}_1) w(\mathbf{n}_2) F(\mathbf{n}_1 + \mathbf{n}_2)\,\mathbf{1}_{\{\mathbf{n}_1+\mathbf{n}_2\in\mathcal{F}_B\}}. \tag{12.14}
> $$
>
>   作为直接推论，当 $Z_G(A\triangle B)>0$ 时取 $F \equiv 1$ 立得 $\langle \sigma_A \rangle\langle \sigma_B \rangle = \langle \sigma_{A\triangle B} \rangle\,{\mathbb{P}}_{A\triangle B,\emptyset}(\mathbf{n}_1+\mathbf{n}_2\in\mathcal{F}_B) \le \langle \sigma_A \sigma_B \rangle$。若 $Z_G(A\triangle B)=0$，则切换式两边均为零，故 GKS 第二不等式仍成立。

**证明.** 固定电流之和 $\mathbf{m} = \mathbf{n}_1 + \mathbf{n}_2$。由二项系数恒等式 $\frac{w(\mathbf{n}_1)w(\mathbf{n}_2)}{w(\mathbf{m})} = \prod_{e\in E}\binom{m_e}{n_{1,e}}$，可将 $\mathbf{m}$ 视为每条边 $e$ 带有 $m_e$ 条带标号平行边的多重图 $M(\mathbf{m})$，而满足 $\mathbf{n}_1 + \mathbf{n}_2 = \mathbf{m}$ 的加权求和等价于在 $M(\mathbf{m})$ 的全部边子集 $H \subseteq M(\mathbf{m})$ 上均匀计数（令 $n_{1,e}$ 为 $H$ 中落在边 $e$ 上的平行边数）。于是左端对应满足 $\partial H = A$ 且 $\partial(M(\mathbf{m})\setminus H) = B$ 的子集 $H$（此条件非空仅当 $\partial M(\mathbf{m}) = A \triangle B$ 且 $\mathbf{m} \in \mathcal{F}_B$）。当 $\mathbf{m} \in \mathcal{F}_B$ 时，在 $M(\mathbf{m})$ 中固定一条满足 $\partial K = B$ 的边子集 $K$；对称差映射 $H \mapsto H' \coloneqq H \triangle K$ 是从 $\{H \subseteq M(\mathbf{m}) : \partial H = A\}$ 到 $\{H' \subseteq M(\mathbf{m}) : \partial H' = A \triangle B\}$ 的双射（因 $\partial(H \triangle K) = \partial H \triangle \partial K = A \triangle B$，同时自动有 $\partial(M(\mathbf{m})\setminus H') = \emptyset$）。对一切 $\mathbf{m}$ 求和即得 (12.14)。 $\blacksquare$

> [!IMPORTANT] 定理 12.8（四点 Ursell 交截恒等式与 $d \ge 4$ 高斯平凡性）
> 在零外场铁磁 Ising 模型中，定义四点 Ursell 截断关联函数
>
> $$
> u_4(x_1, x_2, x_3, x_4) \coloneqq \langle\sigma_{x_1}\sigma_{x_2}\sigma_{x_3}\sigma_{x_4}\rangle
>     - \langle\sigma_{x_1}\sigma_{x_2}\rangle\langle\sigma_{x_3}\sigma_{x_4}\rangle
>     - \langle\sigma_{x_1}\sigma_{x_3}\rangle\langle\sigma_{x_2}\sigma_{x_4}\rangle
>     - \langle\sigma_{x_1}\sigma_{x_4}\rangle\langle\sigma_{x_2}\sigma_{x_3}\rangle.
> $$
>
>   则成立精确随机电流交截恒等式与树图上界：
>
> $$
> \begin{aligned}
>     u_4(x_1,x_2,x_3,x_4)
>     &= -2\langle\sigma_{x_1}\sigma_{x_2}\rangle\langle\sigma_{x_3}\sigma_{x_4}\rangle\,
>        {\mathbb{P}}_{\{x_1,x_2\},\{x_3,x_4\}}\bigl(x_1 \xleftrightarrow{\mathbf{n}_1+\mathbf{n}_2} x_3\bigr) \le 0, \\
>     \bigl|u_4(x_1,x_2,x_3,x_4)\bigr|
>     &\le 2\sum_{y\in V}\langle\sigma_{x_1}\sigma_y\rangle\langle\sigma_{x_2}\sigma_y\rangle
>          \langle\sigma_{x_3}\sigma_y\rangle\langle\sigma_{x_4}\sigma_y\rangle.
>   \end{aligned} \tag{12.15}
> $$
>
>   对 ${\mathbb{Z}}^d$ 上零场最近邻铁磁 Ising 模型，令 $d\ge4$，$L=a^{-1}$，$\Lambda_L=[-L,L]^d\cap{\mathbb{Z}}^d$。对所有 $f\in C_c^\infty({\mathbb{R}}^d)$ 使用同一归一化
>
> $$
> \Phi_a(f)=\Sigma_a^{-1}\sum_x f(ax)\sigma_x,\qquad
>     \Sigma_a^2=\Bigl\langle\Bigl(\sum_{x\in\Lambda_L}\sigma_x\Bigr)^2\Bigr\rangle_{\beta_a}.
> $$
>
>   当 $a\to0$，$\beta_a\le\beta_c$ 且 $L\le\xi(\beta_a)$ 时，四点累积量 $U_4(\Phi_a(f))\to0$，临界和近临界的标度极限均为高斯场。

**证明.** 先设四点互异且正耦合边构成连通图，一般情形按源点的奇偶性或由耦合趋零取极限理解。记 $S \coloneqq \{x_1, x_2, x_3, x_4\}$。在 ${\mathbb{P}}_{S,\emptyset}$ 下，$\mathbf{m} = \mathbf{n}_1 + \mathbf{n}_2$ 的奇度顶点恰为 $S$；由于每个连通分支必含偶数个奇度顶点，样本空间无交分解为四点全连通事件 $E_{\mathrm{all}}$ 与三种两两配对分离事件 $E_{12|34}, E_{13|24}, E_{14|23}$。由引理 12.7，$\langle\sigma_{x_1}\sigma_{x_2}\rangle\langle\sigma_{x_3}\sigma_{x_4}\rangle = \langle\sigma_S\rangle\,{\mathbb{P}}_{S,\emptyset}(x_3 \xleftrightarrow{\mathbf{m}} x_4)$，其中 $\mathbf{1}_{\{x_3\leftrightarrow x_4\}} = \mathbf{1}_{E_{12|34}} + \mathbf{1}_{E_{\mathrm{all}}}$。对三种配对分别应用并作差，利用 $1 - (\mathbf{1}_{E_{12|34}}+\mathbf{1}_{E_{13|24}}+\mathbf{1}_{E_{14|23}}+3\mathbf{1}_{E_{\mathrm{all}}}) = -2\mathbf{1}_{E_{\mathrm{all}}}$ 得 $u_4 = -2\langle\sigma_S\rangle\,{\mathbb{P}}_{S,\emptyset}(E_{\mathrm{all}})$。再对 $F = \mathbf{1}_{E_{\mathrm{all}}}$（$E_{\mathrm{all}}\subseteq \mathcal{F}_{\{x_3,x_4\}}$） 反向施用切换引理，注意到在 ${\mathbb{P}}_{\{x_1,x_2\},\{x_3,x_4\}}$ 中 $x_1\leftrightarrow x_2$ 与 $x_3\leftrightarrow x_4$ 恒成立故 $E_{\mathrm{all}} = \{x_1 \xleftrightarrow{\mathbf{n}_1+\mathbf{n}_2} x_3\}$，即证 (12.15) 第一式。

  对第二式（Aizenman 树图界），在 $\mathbf{n}_1$ 中沿固定序探索从 $x_1$ 到 $x_2$ 的骨干自回避路径 $\gamma$（其余部分为补图 $G\setminus\overline{\gamma}$ 上的无源电流），当 $x_1 \xleftrightarrow{\mathbf{n}_1+\mathbf{n}_2} x_3$ 时，从 $x_3$ 出发的连通簇必在某顶点 $y \in \gamma$ 首次击中 $\gamma$；将 $\gamma$ 在 $y$ 处拆为两段并结合切换引理与子图耦合单调性对 $y\in V$ 求并界，即得 $|u_4| \le 2\sum_y \prod_{j=1}^4 \langle\sigma_{x_j}\sigma_y\rangle$。

  至于 $d \ge 4$ 高斯平凡性：由下节定理 12.11 的红外界，$\beta \le \beta_c$ 时 Fourier 两点函数满足 $\widehat{G}_\beta(k) \le C(\beta |k|^2)^{-1}$，故在尺度 $L = a^{-1}$ 处截断磁化率 $\chi_L \coloneqq \sum_{|x|\le L}\langle\sigma_0\sigma_x\rangle \lesssim L^2$。归一化因子满足 $\Sigma_a^2 \asymp a^{-d}\chi_L$，将树图界代入 $U_4(\Phi_a(f)) = \Sigma_a^{-4}\sum f(ax_1)\cdots f(ax_4) u_4$ 得

$$
\bigl|U_4(\Phi_a(f))\bigr|
    \lesssim \frac{a^{-d}\chi_L^4}{(a^{-d}\chi_L)^2} = a^d \chi_L^2 \lesssim a^{d - 4}.
$$

  当 $d \ge 5$ 时，气泡图 $B(\beta_c) \coloneqq \sum_{x\in{\mathbb{Z}}^d}\langle\sigma_0\sigma_x\rangle^2 = \int_{[-\pi,\pi]^d}\widehat{G}_{\beta_c}(k)^2\frac{\mathrm{d}^d k}{(2\pi)^d} < \infty$ 且 $a^{d-4} \to 0$；结合铁磁 Ising 的 Newman 高斯不等式（四点累积量趋零迫使全部高阶累积量趋零），即得 $d \ge 5$ 标度极限严格高斯。而在边缘维数 $d = 4$ 中，$a^{d-4} = 1$ 不再自动衰减；Aizenman–Duminil-Copin 借多尺度分析与随机电流交截几何将树图界改进一个对数因子，在 $a^{-1} \lesssim \xi(\beta_a)$ 时证明了 $|U_4(\Phi_a(f))| \le C(\ln a^{-1})^{-c} \to 0$（与四维两条独立随机游走交截概率按 $(\ln L)^{-1}$ 衰减机理同源），从而将高斯平凡性完整推至 $d = 4$。 $\blacksquare$

## 12.2 反射正性（Reflection Positivity）与红外界

关联不等式高度依赖单分量 Ising 自旋的离散 ${\mathbb{Z}}_2$ 符号结构；对连续旋转对称的多分量 $O(N)$ 自旋模型（如 $N=2$ 的 XY 模型与 $N=3$ 的 Heisenberg 模型），必须转向另一套基于 Hilbert 空间内积正定性的普遍工具——**反射正性**（reflection positivity）。

> [!NOTE] 定义 12.9（格点反射正性与充分判准）
> 设 $d \ge 1$，考虑偶数边长 $L = 2M \ge 2$ 的 $d$ 维离散环面 ${\mathbb{T}}_L^d \coloneqq ({\mathbb{Z}} / L{\mathbb{Z}})^d$，单点自旋空间为带反射不变参考测度 $\nu$ 的空间 $S$（典型取 $S = \mathbb{S}^{N-1} \subset {\mathbb{R}}^N$ 或 ${\mathbb{R}}^N$），构型空间 $\Omega \coloneqq S^{{\mathbb{T}}_L^d}$。任取垂直于坐标轴 $\mu \in \{1,\dots,d\}$ 且平分格点连边的**切边反射超平面**（reflection plane through edges）$\Pi$（过 $x_\mu = \frac{1}{2}$ 与 $x_\mu = M + \frac{1}{2}$），它将 ${\mathbb{T}}_L^d$ 对称划分为两半 ${\mathbb{T}}_+, {\mathbb{T}}_-$，并诱导对合反射 $\vartheta : {\mathbb{T}}_L^d \to {\mathbb{T}}_L^d$（$\vartheta({\mathbb{T}}_+) = {\mathbb{T}}_-$）。记 $\mathcal{F}_\pm$ 为仅依赖 ${\mathbb{T}}_\pm$ 上自旋的有界可测函数代数，定义反射算子 $\Theta : \mathcal{F}_+ \to \mathcal{F}_-$ 为 $(\Theta f)(\mathbf{s}) \coloneqq \overline{f(\mathbf{s}\circ\vartheta)}$。若概率测度 $\mu$ 满足
>
> $$
> \langle f, g \rangle_\Theta \coloneqq \int_\Omega f\,(\Theta g)\,\mathrm{d}\mu
>     \quad \text{在 } \mathcal{F}_+ \text{ 上半正定（即 } \langle f, f \rangle_\Theta \ge 0\text{）}, \tag{12.16}
> $$
>
>   则称 $\mu$ 关于 $\Pi$ 具有**反射正性**（reflection positivity）。特别地，若 Gibbs 测度 $\mathrm{d}\mu = Z^{-1} e^{-\beta H}\,\mathrm{d}\nu^{\otimes{\mathbb{T}}_L^d}$（$\beta \ge 0$）的哈密顿量可分解为
>
> $$
> -H = A + \Theta A + \sum_{\alpha} c_\alpha\, C_\alpha (\Theta C_\alpha),
>     \qquad A, C_\alpha \in \mathcal{F}_+\ \text{实值},\ c_\alpha \ge 0, \tag{12.17}
> $$
>
>   则 $\mu$ 必关于 $\Pi$ 反射正。

充分判准 (12.17) 可由交叉项指数的 Taylor 展开直接得到。展开式为

$$
\sum_{n=0}^\infty \frac{\beta^n}{n!} \sum_{\alpha_1,\dots,\alpha_n} \bigl(\prod c_{\alpha_k}\bigr)(C_{\alpha_1}\cdots C_{\alpha_n})\,\Theta(C_{\alpha_1}\cdots C_{\alpha_n}).
$$

因参考乘积测度分解为 $\nu^{\otimes{\mathbb{T}}_L^d} = \nu_+ \otimes \nu_-$，对任意 $f \in \mathcal{F}_+$ 立得

$$
\int_\Omega f(\Theta f) e^{-\beta H}\,\mathrm{d}\nu^{\otimes{\mathbb{T}}_L^d}
  = \sum_{n=0}^\infty \frac{\beta^n}{n!}\sum_{\alpha_1,\dots,\alpha_n} \Bigl(\prod_{k=1}^n c_{\alpha_k}\Bigr)
    \Bigl|\int_{\Omega_+} f e^{\beta A} C_{\alpha_1}\cdots C_{\alpha_n}\,\mathrm{d}\nu_+\Bigr|^2 \ge 0.
$$

对近邻铁磁 $O(N)$ 自旋模型 $H(\mathbf{s}) = -\sum_{\{x,y\}\in E({\mathbb{T}}_L^d)} \mathbf{s}_x\cdot\mathbf{s}_y$，所有跨越 $\Pi$ 的边形如 $\{x, \vartheta x\}$（$x\in{\mathbb{T}}_+$），贡献 $+\sum_{a=1}^N s_x^{(a)}\,\Theta(s_x^{(a)})$（$c_\alpha = 1 > 0$），故其在每个切边反射面上皆满足反射正性。这一离散代数结构正是第 13 章欧氏量子场论 Osterwalder–Schrader（OS）反射正性的格点原形：对零空间 $\mathcal{N} \coloneqq \{f\in\mathcal{F}_+ : \langle f, f\rangle_\Theta = 0\}$ 作商并完备化，即重构出物理 Hilbert 空间。

反复对所有切边反射面施用半正定内积 $\langle\cdot,\cdot\rangle_\Theta$ 的 Cauchy–Schwarz 不等式，便得到将局域事件概率“平铺”至全环面的强大估计。

> [!IMPORTANT] 定理 12.10（棋盘估计（Chessboard Estimate））
> 设 ${\mathbb{T}}_L^d$（$L = 2M$）上的概率测度 $\mu$ 关于全部切边反射超平面均反射正。对每个格点 $x \in {\mathbb{T}}_L^d$，记 $\vartheta_x$ 为由切边反射复合生成、将原点 $0$ 映至 $x$ 的唯一反射变换（若 $x$ 与 $0$ 的坐标奇偶性不同，则自动附带复共轭）。对一族仅依赖原点自旋的实函数 $\{F_x\}_{x\in{\mathbb{T}}_L^d}$，成立**棋盘估计**（chessboard estimate）：
>
> $$
> \left|\int_\Omega \prod_{x\in{\mathbb{T}}_L^d} \vartheta_x(F_x)\,\mathrm{d}\mu\right|
>     \le \prod_{x\in{\mathbb{T}}_L^d} \left(\int_\Omega \prod_{y\in{\mathbb{T}}_L^d} \vartheta_y(F_x)\,\mathrm{d}\mu\right)^{1/|{\mathbb{T}}_L^d|}. \tag{12.18}
> $$

**证明.** 按坐标轴方向逐维归纳，只需证一维周期环 ${\mathbb{T}}_L = \{1,\dots,L\}$（$L = 2M$）上的情形。对单个实函数 $F$ 记 $\|F\|_L \coloneqq \bigl(\int \prod_{j=1}^L \vartheta_j(F)\,\mathrm{d}\mu\bigr)^{1/L}$；由反射正性易见单调反演对称配对使 $\int \prod_{j=1}^L \vartheta_j(F)\,\mathrm{d}\mu \ge 0$。若某 $\|F_j\|_L = 0$，反复以 Cauchy–Schwarz 即可推出左端为零，故不妨归一使 $\|F_j\|_L = 1$（$j = 1,\dots,L$）。记 $\Phi(G_1,\dots,G_L) \coloneqq \int \prod_{j=1}^L \vartheta_j(G_j)\,\mathrm{d}\mu$，并在有限集合 $\{F_1,\dots,F_L\}^L$ 上取最大值 $M_* \coloneqq \max |\Phi(G_1,\dots,G_L)|$。在所有达到 $M_*$ 的构型中，选取含相同元素最长连续段（设该连续段全为某 $G_*$，长度为 $m \ge 1$）的一个极大元 $(G_1,\dots,G_L)$。若 $m < L$：

- 当 $m \le L/2$ 时，选取恰贴该连续段一端的切边反射面 $\Pi$，使整段长度 $m$ 完整落于 ${\mathbb{T}}_+$。对 $\Phi(G_+, G_-)$ 用反射正性 Cauchy–Schwarz 不等式，得 $M_*^2 = |\Phi(G_+, G_-)|^2 \le \Phi(G_+, \Theta G_+)\Phi(\Theta G_-, G_-) \le M_*^2$，故两因子皆达 $M_*$；然而 $(G_+, \Theta G_+)$ 在跨 $\Pi$ 处拼接出长度至少为 $2m > m$ 的 $G_*$ 连续段，矛盾。
- 当 $m > L/2$ 时，取切边反射面 $\Pi$ 使某一半环 ${\mathbb{T}}_+$ 的全部 $L/2$ 个格点均被 $G_*$ 填满，同样由 Cauchy–Schwarz 知全常构型 $(G_*,\dots,G_*)$ 亦达 $M_*$，矛盾。

  因此必有 $m = L$，即 $M_* = |\Phi(G_*,\dots,G_*)| = \|G_*\|_L^L = 1$，于是 $|\Phi(F_1,\dots,F_L)| \le 1$，去归一化即得一维情形；沿 $d$ 个坐标轴依次迭代即证 (12.18)。 $\blacksquare$

现转向经典 $O(N)$ 自旋模型在 $d \ge 3$ 维的低温相变存在性定理。核心步骤是先用反射正性证明平移配分函数的**高斯支配不等式**（Gaussian domination），再对微扰外场求二阶导数一举导出红外上界。

> [!IMPORTANT] 定理 12.11（高斯支配、Fröhlich–Simon–Spencer 红外界与高维长程有序）
> 考虑偶数边长环面 ${\mathbb{T}}_L^d$（$L = 2M,\, d \ge 1$）上的近邻铁磁 $O(N)$ 模型（$\mathbf{s}_x \in \mathbb{S}^{N-1} \subset {\mathbb{R}}^N$，配以均匀球面测度 $\nu$），哈密顿量为 $H(\mathbf{s}) \coloneqq -\sum_{\{x,y\}\in E({\mathbb{T}}_L^d)} \mathbf{s}_x\cdot\mathbf{s}_y = \frac{1}{2}\sum_{\{x,y\}} \|\mathbf{s}_x - \mathbf{s}_y\|^2 - d|{\mathbb{T}}_L^d|$。对任意向量场 $\mathbf{h} : {\mathbb{T}}_L^d \to {\mathbb{R}}^N$，定义梯度平移配分函数
>
> $$
> Z(\mathbf{h}) \coloneqq \int_{(\mathbb{S}^{N-1})^{{\mathbb{T}}_L^d}}
>     \exp\!\Bigl(-\frac{\beta}{2}\sum_{\{x,y\}\in E({\mathbb{T}}_L^d)} \|\mathbf{s}_x - \mathbf{s}_y - (\mathbf{h}_x - \mathbf{h}_y)\|^2\Bigr)\,\mathrm{d}\nu^{\otimes{\mathbb{T}}_L^d}.
> $$
>
>   记离散 Laplace 算子符号 $\varepsilon(k) \coloneqq 2\sum_{\mu=1}^d (1 - \cos k_\mu)$（$k \in {\mathbb{T}}_L^* \coloneqq \frac{2\pi}{L}\{0,\dots,L-1\}^d$）与 Fourier 两点关联 $\widehat{G}_{\beta,L}(k) \coloneqq \sum_{x\in{\mathbb{T}}_L^d} \langle\mathbf{s}_0\cdot\mathbf{s}_x\rangle_{\beta,L}\,e^{ik\cdot x}$。则对一切 $\beta > 0$ 成立：
>
> 1. **高斯支配不等式**：$Z(\mathbf{h}) \le Z(\mathbf{0})$ 对所有 $\mathbf{h} : {\mathbb{T}}_L^d \to {\mathbb{R}}^N$ 成立。
> 2. **Fröhlich–Simon–Spencer 红外不等式**：对每个非零动量 $k \in {\mathbb{T}}_L^* \setminus \{0\}$，
>
> $$
> \widehat{G}_{\beta, L}(k)
>         \le \frac{N}{\beta\,\varepsilon(k)}
>         = \frac{N}{2\beta\sum_{\mu=1}^d (1 - \cos k_\mu)}. \tag{12.19}
> $$
> 3. **高维连续对称长程有序相变**：当 $d \ge 3$ 时，Watson 积分
>
> $$
> I_d \coloneqq \int_{[-\pi,\pi]^d} \frac{1}{2\sum_{\mu=1}^d (1 - \cos k_\mu)}\,\frac{\mathrm{d}^d k}{(2\pi)^d} < \infty \tag{12.20}
> $$
>
>       有限；对一切 $\beta > N I_d$，热力学极限中存在严格正的均方长程序：
>
> $$
> m_{\mathrm{LRO}}(\beta)^2 \coloneqq \liminf_{L\to\infty}\frac{1}{|{\mathbb{T}}_L^d|^2}\Bigl\langle\Bigl\|\sum_{x\in{\mathbb{T}}_L^d}\mathbf{s}_x\Bigr\|^2\Bigr\rangle_{\beta,L}
>         \ge 1 - \frac{N I_d}{\beta} > 0, \tag{12.21}
> $$
>
>       从而 $d \ge 3$ 维 $O(N)$ 模型在低温下发生对称性自发破缺，$N \ge 2$ 时（如 XY 与 Heisenberg 模型）破缺的是连续对称性。

**证明.** **(1) 高斯支配证明。**任取切边反射面 $\Pi$。对跨越 $\Pi$ 的每条边 $\{x, \vartheta x\}$（$x \in {\mathbb{T}}_+$），展开

$$
\begin{aligned}
&-\frac{\beta}{2}\|\mathbf{s}_x - \mathbf{s}_{\vartheta x} - (\mathbf{h}_x - \mathbf{h}_{\vartheta x})\|^2 \\
    &\quad = -\frac{\beta}{2}\|\mathbf{s}_x - \mathbf{h}_x\|^2 - \frac{\beta}{2}\|\mathbf{s}_{\vartheta x} - \mathbf{h}_{\vartheta x}\|^2
       + \beta(\mathbf{s}_x - \mathbf{h}_x)\cdot(\mathbf{s}_{\vartheta x} - \mathbf{h}_{\vartheta x}).
\end{aligned}
$$

  交叉项耦合系数 $\beta > 0$，故按定义 12.9 将跨面指数展开为级数并对两半 ${\mathbb{T}}_\pm$ 的积分向量施用 Hilbert 空间 Cauchy–Schwarz 不等式，得

$$
Z(\mathbf{h}_+, \mathbf{h}_-)^2 \le Z(\mathbf{h}_+, \vartheta\mathbf{h}_+)\,Z(\vartheta\mathbf{h}_-, \mathbf{h}_-).
$$

  因 $Z(\mathbf{h})$ 仅依赖梯度 $\mathbf{h}_x - \mathbf{h}_y$，固定 $\mathbf{h}_0 = \mathbf{0}$；由于 $\|\mathbf{s}_x\| = 1$ 有界，当 $\max_x \|\mathbf{h}_x\| \to \infty$ 时 $Z(\mathbf{h}) \to 0$，故 $Z$ 在 $\{\mathbf{h} : \mathbf{h}_0 = \mathbf{0}\}$ 上取到全局最大值 $Z_{\max}$。对任意 $\mathbf{h}$，记平坦边数为 $n(\mathbf{h}) \coloneqq \#\{\{x,y\}\in E({\mathbb{T}}_L^d) : \mathbf{h}_x = \mathbf{h}_y\}$，取使 $n(\mathbf{h})$ 最大的极大元 $\mathbf{h}$。若 $\mathbf{h}$ 非常值，必存在非平坦边 $\{x_0, y_0\}$ 满足 $\mathbf{h}_{x_0} \neq \mathbf{h}_{y_0}$；取平分该边的反射面 $\Pi$。设 ${\mathbb{T}}_\pm$ 内部平坦边数为 $n_\pm$，跨 $\Pi$ 的平坦边数为 $n_\Pi < |\Pi|$（其中 $|\Pi|$ 为跨 $\Pi$ 总边数）。反射后构型 $(\mathbf{h}_+, \vartheta\mathbf{h}_+)$ 与 $(\vartheta\mathbf{h}_-, \mathbf{h}_-)$ 在所有跨 $\Pi$ 边上皆平坦，其平坦边数之和满足

$$
(2n_+ + |\Pi|) + (2n_- + |\Pi|) = 2(n_+ + n_- + |\Pi|) > 2(n_+ + n_- + n_\Pi) = 2 n(\mathbf{h}).
$$

  而由 Cauchy–Schwarz 不等式 $Z_{\max}^2 = Z(\mathbf{h})^2 \le Z(\mathbf{h}_+, \vartheta\mathbf{h}_+) Z(\vartheta\mathbf{h}_-, \mathbf{h}_-) \le Z_{\max}^2$，两反射构型皆为全局极大元，却至少有一者拥有严格多于 $n(\mathbf{h})$ 条平坦边，矛盾。故全局极大元必为常值场，从而 $Z(\mathbf{h}) \le Z(\mathbf{0})$。

  **(2) 红外界证明。**将 $\mathbf{h}$ 替换为 $\varepsilon\mathbf{h}$（$\varepsilon\in{\mathbb{R}}$）。利用离散分部求和 $\sum_{\{x,y\}}(\mathbf{s}_x-\mathbf{s}_y)\cdot(\mathbf{h}_x-\mathbf{h}_y) = \langle\mathbf{s}, -\Delta\mathbf{h}\rangle$ 与 $\sum_{\{x,y\}}\|\mathbf{h}_x-\mathbf{h}_y\|^2 = \langle\mathbf{h}, -\Delta\mathbf{h}\rangle$，函数 $\varepsilon \mapsto \ln Z(\varepsilon\mathbf{h})$ 在 $\varepsilon = 0$ 处取全局极大值，由 $\mathbf{s}\mapsto -\mathbf{s}$ 对称性知一阶导数为零，二阶导数非正给出

$$
\left.\frac{\mathrm{d}^2}{\mathrm{d}\varepsilon^2}\right|_{\varepsilon=0} \ln Z(\varepsilon\mathbf{h})
    = \beta^2\bigl\langle\langle\mathbf{s}, -\Delta\mathbf{h}\rangle^2\bigr\rangle_{\beta,L} - \beta\langle\mathbf{h}, -\Delta\mathbf{h}\rangle \le 0.
$$

  固定分量 $a \in \{1,\dots,N\}$ 与非零动量 $k \in {\mathbb{T}}_L^*\setminus\{0\}$，分别取仅在第 $a$ 分量非零的实模式 $h_x^{(1)} = \cos(k\cdot x)$ 与 $h_x^{(2)} = \sin(k\cdot x)$（均满足 $-\Delta h^{(j)} = \varepsilon(k) h^{(j)}$）代入上式并相加，利用 $\sum_x(\cos^2(k\cdot x)+\sin^2(k\cdot x)) = |{\mathbb{T}}_L^d|$ 得

$$
\varepsilon(k)^2\Bigl\langle\Bigl|\sum_{x\in{\mathbb{T}}_L^d} s_x^{(a)} e^{ik\cdot x}\Bigr|^2\Bigr\rangle_{\beta,L}
    \le \frac{1}{\beta}\,\varepsilon(k)\,|{\mathbb{T}}_L^d|.
$$

  两边除以 $\varepsilon(k)^2 |{\mathbb{T}}_L^d|$（$\varepsilon(k) > 0$）并对分量 $a = 1,\dots,N$ 求和即得 (12.19)。

  **(3) 长程有序证明。**由 $\|\mathbf{s}_0\|^2 = 1$ 及离散 Parseval 求和规则，分离 $k = 0$ 零模与非零模：

$$
1 = \langle\|\mathbf{s}_0\|^2\rangle_{\beta,L}
    = \frac{1}{|{\mathbb{T}}_L^d|}\widehat{G}_{\beta,L}(0) + \frac{1}{|{\mathbb{T}}_L^d|}\sum_{k\in{\mathbb{T}}_L^*\setminus\{0\}} \widehat{G}_{\beta,L}(k).
$$

  注意到 $\frac{1}{|{\mathbb{T}}_L^d|}\widehat{G}_{\beta,L}(0) = \frac{1}{|{\mathbb{T}}_L^d|^2}\bigl\langle\bigl\|\sum_x \mathbf{s}_x\bigr\|^2\bigr\rangle_{\beta,L}$，对非零模代入 (12.19) 得

$$
\frac{1}{|{\mathbb{T}}_L^d|^2}\Bigl\langle\Bigl\|\sum_{x\in{\mathbb{T}}_L^d}\mathbf{s}_x\Bigr\|^2\Bigr\rangle_{\beta,L}
    \ge 1 - \frac{N}{\beta}\cdot\frac{1}{|{\mathbb{T}}_L^d|}\sum_{k\in{\mathbb{T}}_L^*\setminus\{0\}} \frac{1}{\varepsilon(k)}.
$$

  因 $k\to 0$ 时 $\varepsilon(k) \sim |k|^2$，当且仅当 $d \ge 3$ 时 $\varepsilon(k)^{-1}$ 在 $[-\pi,\pi]^d$ 上 Lebesgue 可积，故当 $L \to \infty$ 时右端黎曼和收敛至有限 Watson 积分 $I_d$，即得 (12.21)。对固定盒 $B$，将其自旋平均在整个环面平移求平均，由 Jensen 不等式和周期平移不变性，盒平均的二阶矩不小于全环面平均的二阶矩。先沿子列取周期态的无限体极限，再令 $B$ 增大，均方遍历定理表明有正测度的遍历分量具有非零磁化。再作 Gibbs 极端分解即得破缺态，$N\ge2$ 时将其旋转可得连续族。 $\blacksquare$

#### 例 12.12（三维与二维连续对称模型的红外界对照）

  在三维简单立方格 ${\mathbb{Z}}^3$ 上，Watson 积分的精确值为 $I_3 = \frac{\sqrt{6}}{192\pi^3}\Gamma(\frac{1}{24})\Gamma(\frac{5}{24})\Gamma(\frac{7}{24})\Gamma(\frac{11}{24}) \approx 0.252731$（它恰等于三维简单随机游走返回原点概率 $p_3 \approx 0.340537$ 对应的格林函数值 $\frac{1}{6(1-p_3)}$）。由式 (12.21) 立得显式临界逆温度上界：三维 Ising（$N=1$）满足 $\beta_c \le I_3 \approx 0.2527$（精确值约 $0.22165$），三维 XY（$N=2$）满足 $\beta_c \le 2I_3 \approx 0.5055$（精确值约 $0.4542$），三维 Heisenberg（$N=3$）满足 $\beta_c \le 3I_3 \approx 0.7582$（精确值约 $0.6930$）。与之形成鲜明对照的是二维情形 $d = 2$：$\frac{1}{L^2}\sum_{k\neq 0}\varepsilon(k)^{-1} \sim \frac{1}{2\pi}\ln L \to +\infty$，红外发散使 (12.21) 右端对任意有限 $\beta$ 均趋负无穷，这与第 11 章 Mermin–Wagner 定理（二维连续对称性在一切 $T > 0$ 无自发磁化）完全契合。

## 12.3 Wilson 重正化群、标度关系与严格 RG 模型

前两节的精确解与不等式已揭示出显著的维数规律：$d = 2$ 与 $d = 3$ 呈现非平凡临界指数，而 $d \ge 4$ 的标度极限回归高斯平均场行为。为统一解释**普适性**（universality）与临界指数间的恒等关系，需引入多尺度粗粒化流。本节沿用临界现象标准记号，以 $t \coloneqq (T - T_c)/T_c$ 表约化温度，以 $(\alpha, \beta, \gamma, \delta, \nu, \eta)$ 记六大临界指数（此处 $\beta$ 专指磁化临界指数，与前两节逆温度区分）。

> [!NOTE] 定义 12.13（Kadanoff 块自旋、Wilson RG 流与算符分类）
> 给定尺度因子 $b > 1$（或连续流参数 $b = e^s,\, s \ge 0$），**重正化群变换**（renormalization group transformation）$\mathcal{R}_b$ 是作用在局域无量纲作用量空间 $\mathcal{H}$ 上的非线性半群（$\mathcal{R}_{b_1}\circ\mathcal{R}_{b_2} = \mathcal{R}_{b_1 b_2}$），由两步复合构成：(1) **粗粒化积分**：在实空间将边长为 $b$ 的 Kadanoff 自旋块合并为块自旋 $S'_B$ 并对块内自由度求迹，或在动量空间对快模壳层 $\Lambda/b < |k| \le \Lambda$ 作路径积分 $e^{-S_{\mathrm{eff}}[\phi_<]} \coloneqq \int \mathcal{D}\phi_>\,e^{-S[\phi_< + \phi_>]}$；(2) **坐标与场重标度**：令 $x' = x/b$（$k' = bk$）且 $\phi'(x') = b^{\Delta_\phi}\phi_<(x)$（场标度维数 $\Delta_\phi \coloneqq \frac{d - 2 + \eta}{2}$），使动能项系数与紫外截断 $\Lambda$ 恢复原值。
>
>   称满足 $\mathcal{R}_b(S^*) = S^*$ 的作用量为**RG 不动点**（RG fixed point）。在其邻域线性化 $\mathcal{R}_b(S^* + \delta S) = S^* + D\mathcal{R}_b|_{S^*}(\delta S) + O(\|\delta S\|^2)$，若本征扰动（标度场）$g_i$ 满足 $D\mathcal{R}_b(g_i) = b^{y_i} g_i$（对应局域算符 $\mathcal{O}_i$ 的标度维数 $\Delta_i \coloneqq d - y_i$），则按 RG 特征指数 $y_i$ 分为三类：
>
> 1. $y_i > 0$（$\Delta_i < d$）：**相关算符**（relevant operator），沿红外流增长，需精细调节其初值方能抵达临界点；
> 2. $y_i = 0$（$\Delta_i = d$）：**边缘算符**（marginal operator），线性阶不变，由高阶非线性流决定边缘相关或边缘无关；
> 3. $y_i < 0$（$\Delta_i > d$）：**无关算符**（irrelevant operator），沿红外流按 $b^{-|y_i|}$ 指数衰减。
>
>   所有流入 $S^*$ 的稳定流形 $\mathcal{W}^s(S^*)$ 称为**临界曲面**（critical surface），在双曲不动点处，其余维数等于相关方向的维数。不同微观模型只要与 $\mathcal{W}^s(S^*)$ 相交，便在长波极限流向同一不动点 $S^*$，因而共享完全相同的临界指数（普适性机理）。

假设临界不动点 $S^*$ 仅有温度 $t$（偶算符，特征指数 $y_t > 0$）与外场 $h$（奇算符，特征指数 $y_h > 0$）两个相关标度场，其余无关耦合均流向零。由此立即导出临界指数的全部标度关系。

> [!IMPORTANT] 定理 12.14（临界指数标度律与超标度关系）
> 设无量纲奇异自由能密度 $f_s(t, h)$、关联长度 $\xi(t, h)$ 与临界两点函数 $G(x; t, 0)$ 在 RG 变换 $\mathcal{R}_b$ 下满足齐次标度律：
>
> $$
> \begin{aligned}
>     f_s(t, h) &= b^{-d}\,f_s\bigl(b^{y_t} t,\, b^{y_h} h\bigr), \qquad
>     \xi(t, h) = b\,\xi\bigl(b^{y_t} t,\, b^{y_h} h\bigr), \\
>     G(x; t, 0) &= b^{-2\Delta_\phi}\,G\bigl(x/b;\, b^{y_t} t,\, 0\bigr),
>   \end{aligned} \tag{12.22}
> $$
>
>   其中 $\Delta_\phi = d - y_h = \frac{d - 2 + \eta}{2}$。则六个临界指数（$c_v \sim |t|^{-\alpha},\, m \sim (-t)^\beta,\, \chi \sim |t|^{-\gamma},\, m|_{t=0} \sim |h|^{1/\delta},\, \xi \sim |t|^{-\nu},\, G(x;0,0) \sim |x|^{-(d-2+\eta)}$）全由 $(y_t, y_h)$ 唯一决定：
>
> $$
> \nu = \frac{1}{y_t},\quad
>     \alpha = 2 - \frac{d}{y_t},\quad
>     \beta = \frac{d - y_h}{y_t},\quad
>     \gamma = \frac{2y_h - d}{y_t},\quad
>     \delta = \frac{y_h}{d - y_h},\quad
>     \eta = d + 2 - 2y_h,
> $$
>
>   从而必然满足四条普适标度恒等式：
>
> $$
> \begin{aligned}
>     \alpha + 2\beta + \gamma &= 2 &&\text{（Rushbrooke）}, &
>     \gamma &= \beta(\delta - 1) &&\text{（Widom）}, \\
>     \gamma &= (2 - \eta)\nu &&\text{（Fisher）}, &
>     2 - \alpha &= d\nu &&\text{（Josephson 超标度）}.
>   \end{aligned} \tag{12.23}
> $$

**证明.** 在 (12.22) 中取 $h = 0$ 并选尺度因子 $b = |t|^{-1/y_t}$（使 $b^{y_t}|t| = 1$）：由 $\xi(t, 0) = |t|^{-1/y_t}\xi(\pm 1, 0)$ 立得 $\nu = 1/y_t$；由 $f_s(t, 0) = |t|^{d/y_t} f_s(\pm 1, 0)$ 对 $t$ 求二阶导得 $c_v \propto \partial_t^2 f_s \sim |t|^{d/y_t - 2}$，故 $\alpha = 2 - d/y_t = 2 - d\nu$（Josephson 超标度）。对 $f_s(t, h)$ 关于 $h$ 求一阶与二阶导后再令 $h\downarrow 0$（低温下选取正磁化纯相）、取 $b = |t|^{-1/y_t}$：

$$
m = -\partial_h f_s(t, 0^+) = -|t|^{(d - y_h)/y_t}\,\partial_2 f_s(-1, 0^+) \implies \beta = \frac{d - y_h}{y_t},
$$


$$
\chi = -\partial_h^2 f_s(t, 0^+) = -|t|^{(d - 2y_h)/y_t}\,\partial_2^2 f_s(\pm 1, 0^+) \implies \gamma = \frac{2y_h - d}{y_t}.
$$

  在临界温度 $t = 0$ 处改取 $b = |h|^{-1/y_h}$，得 $m(0, h) \sim |h|^{(d - y_h)/y_h}$，即 $\delta = \frac{y_h}{d - y_h}$。在 $t = h = 0$ 处取 $b = |x|$，由 $G(x; 0, 0) = |x|^{-2\Delta_\phi} G(\hat{x}; 0, 0)$ 与外场耦合 $\int \mathrm{d}^d x\,h\phi(x)$ 无量纲性（$\Delta_\phi + y_h = d$）得 $2(d - y_h) = d - 2 + \eta$，故 $y_h = \frac{d + 2 - \eta}{2}$。直接消去 $(y_t, y_h)$ 即验证 (12.23) 中的全部四条恒等式：$\alpha + 2\beta + \gamma = (2 - \frac{d}{y_t}) + \frac{2d - 2y_h}{y_t} + \frac{2y_h - d}{y_t} = 2$，$\beta(\delta - 1) = \frac{d - y_h}{y_t}\cdot\frac{2y_h - d}{d - y_h} = \gamma$，以及 $(2 - \eta)\nu = \frac{2y_h - d}{y_t} = \gamma$。 $\blacksquare$

为在 $d < 4$ 维显式计算非高斯不动点与临界指数，Wilson 与 Fisher 在 $d = 4 - \varepsilon$ 维展开动量壳层 RG 流方程。

> [!IMPORTANT] 定理 12.15（Wilson–Fisher $\varepsilon = 4 - d$ 展开与上临界维数）
> 考虑具有紫外动量截断 $\Lambda$ 的 $O(N)$ 对称 Landau–Ginzburg–Wilson 欧氏作用量（$\phi = (\phi_1,\dots,\phi_N)$）：
>
> $$
> S[\phi] \coloneqq \int_{{\mathbb{R}}^d} \left[\frac{1}{2}\sum_{a=1}^N |\nabla\phi_a|^2 + \frac{r}{2}|\phi|^2 + \frac{u}{4!}\bigl(|\phi|^2\bigr)^2\right]\mathrm{d}^d x. \tag{12.24}
> $$
>
>   记几何因子 $K_d \coloneqq \frac{\operatorname{Area}(\mathbb{S}^{d-1})}{(2\pi)^d} = \frac{2}{(4\pi)^{d/2}\Gamma(d/2)}$，引入无量纲耦合 $\tilde{r} \coloneqq \Lambda^{-2} r$ 与 $\tilde{u} \coloneqq K_d \Lambda^{-\varepsilon} u$（其中 $\varepsilon \coloneqq 4 - d$）。则无穷小动量壳层 $\Lambda e^{-\delta s} < |k| \le \Lambda$ 积分给出单圈 RG 流方程：
>
> $$
> \frac{\mathrm{d}\tilde{r}}{\mathrm{d} s} = 2\tilde{r} + \frac{N + 2}{6}\frac{\tilde{u}}{1 + \tilde{r}},
>     \qquad
>     \frac{\mathrm{d}\tilde{u}}{\mathrm{d} s} = \varepsilon\tilde{u} - \frac{N + 8}{6}\frac{\tilde{u}^2}{(1 + \tilde{r})^2} + O(\tilde{u}^3). \tag{12.25}
> $$
>
>   由此得出：
>
> 1. **上临界维数机制**：在高斯不动点 $(\tilde{r}^*, \tilde{u}^*) = (0, 0)$ 处，四次耦合的特征指数为 $y_u = 4 - d = \varepsilon$；当 $d > 4$ 时 $\tilde{u}$ 无关（高斯不动点在临界曲面上红外稳定），当 $d = 4$ 时 $\tilde{u}$ 边缘无关（$\tilde{u}(s) \sim \frac{6}{(N+8)s} \to 0$），故 $d_u = 4$ 为上临界维数。
> 2. **Wilson–Fisher 非高斯不动点**：当 $\varepsilon = 4 - d > 0$ 充分小时，在临界曲面上存在红外稳定的非平凡不动点
>
> $$
> \tilde{u}^* = \frac{6}{N + 8}\,\varepsilon + O(\varepsilon^2),
>         \qquad
>         \tilde{r}^* = -\frac{N + 2}{2(N + 8)}\,\varepsilon + O(\varepsilon^2), \tag{12.26}
> $$
>
>       其热标度特征指数为 $y_t = 2 - \frac{N + 2}{N + 8}\varepsilon + O(\varepsilon^2)$，四次耦合变为无关方向（$y_u = -\varepsilon + O(\varepsilon^2) < 0$）。结合两圈波函数重正化给出的反常维数 $\eta = \frac{N + 2}{2(N + 8)^2}\varepsilon^2 + O(\varepsilon^3)$ 与定理 12.14，得一阶 $\varepsilon$-展开临界指数：
>
> $$
> \begin{aligned}
>         \nu &= \frac{1}{2} + \frac{N+2}{4(N+8)}\varepsilon + O(\varepsilon^2), &
>         \gamma &= 1 + \frac{N+2}{2(N+8)}\varepsilon + O(\varepsilon^2), \\
>         \alpha &= \frac{4 - N}{2(N+8)}\varepsilon + O(\varepsilon^2), &
>         \beta &= \frac{1}{2} - \frac{3}{2(N+8)}\varepsilon + O(\varepsilon^2),
>       \end{aligned} \tag{12.27}
> $$
>
>       以及 $\delta = 3 + \varepsilon + O(\varepsilon^2)$。

**证明.** 将场分解为慢模 $\phi_<$（$|k| \le \Lambda e^{-\delta s}$）与快模 $\phi_>$（$\Lambda e^{-\delta s} < |k| \le \Lambda$），记高斯快模期望 $\langle\cdot\rangle_>$ 与自由传播子 $G_0(q) = (q^2 + r)^{-1}$。累积量展开给出有效作用量修正

$$
\delta S_{\mathrm{eff}}[\phi_<] = \langle S_I \rangle_> - \frac{1}{2}\bigl(\langle S_I^2 \rangle_> - \langle S_I \rangle_>^2\bigr) + O(u^3),
$$

  其中 $S_I = \frac{u}{24}\int (|\phi_< + \phi_>|^2)^2\,\mathrm{d}^d x$。在一阶（蝌蚪图）中，从 $(\sum_a \phi_a^2)^2$ 收缩一对快模 $\langle \phi_{>,b}(q)\phi_{>,b}(-q)\rangle_> = G_0(q)$：同分量 $b = a$ 有 $\binom{4}{2} = 6$ 种配对（贡献 $\frac{6u}{24} = \frac{u}{4}$），异分量 $b \neq a$ 各有 $2$ 种配对（共 $N-1$ 项，每项贡献 $\frac{2u}{24} = \frac{u}{12}$），合计系数匹配 $\frac{1}{2}\delta r |\phi_<|^2$ 得

$$
\delta r = \frac{N + 2}{6}\,u \int_{\mathrm{shell}} \frac{\mathrm{d}^d q}{(2\pi)^d}\frac{1}{q^2 + r}
    = \frac{N + 2}{6}\,u K_d \frac{\Lambda^d}{\Lambda^2 + r}\,\delta s.
$$

  在二阶（单圈四点气泡图）中，从 $-\frac{1}{2}\langle S_I^2 \rangle_{>,\mathrm{conn}}$ 收缩两对快模，对 $O(N)$ 张量指标求和得组合因子 $N + 8$（如 $N = 1$ 时 $-\frac{1}{2}(\frac{u}{4})^2\cdot 2 = -\frac{u^2}{16}$，乘 $24$ 得 $-\frac{3}{2}u^2 = -\frac{1+8}{6}u^2$），故在零外动量下

$$
\delta u = -\frac{N + 8}{6}\,u^2 \int_{\mathrm{shell}} \frac{\mathrm{d}^d q}{(2\pi)^d}\frac{1}{(q^2 + r)^2}
    = -\frac{N + 8}{6}\,u^2 K_d \frac{\Lambda^d}{(\Lambda^2 + r)^2}\,\delta s.
$$

  因单圈蝌蚪图不依赖外动量 $k$，动能项系数在一圈下无修正（故 $\eta = O(\varepsilon^2)$），重标度 $k' = e^{\delta s} k$、$\phi'_{k'} = e^{-(d+2)\delta s/2}\phi_{<,k}$ 使 $r' = e^{2\delta s}(r + \delta r)$、$u' = e^{\varepsilon\delta s}(u + \delta u)$。换用无量纲变量 $\tilde{r}, \tilde{u}$ 并令 $\delta s \to 0^+$ 即得 (12.25)。

  令 (12.25) 右端为零，在 $\varepsilon > 0$ 时除高斯解 $(0, 0)$ 外唯一解出非平凡不动点 (12.26)。在该点计算线性化 Jacobi 矩阵（保留至 $O(\varepsilon)$）：

$$
\left.\frac{\partial(\dot{\tilde{r}}, \dot{\tilde{u}})}{\partial(\tilde{r}, \tilde{u})}\right|_{(\tilde{r}^*,\tilde{u}^*)}
    = \begin{pmatrix}
        2 - \frac{N+2}{6}\tilde{u}^* & \frac{N+2}{6}(1 - \tilde{r}^*) \\
        0 & \varepsilon - \frac{N+8}{3}\tilde{u}^*
      \end{pmatrix} + O(\varepsilon^2)
    = \begin{pmatrix}
        2 - \frac{N+2}{N+8}\varepsilon & \frac{N+2}{6}\left(1+\frac{N+2}{2(N+8)}\varepsilon\right) \\
        0 & -\varepsilon
      \end{pmatrix} + O(\varepsilon^2).
$$

  此上三角矩阵的对角元立给 $y_t = 2 - \frac{N+2}{N+8}\varepsilon + O(\varepsilon^2)$ 与 $y_u = -\varepsilon + O(\varepsilon^2)$。将 $\nu = y_t^{-1}$ 与 $\eta = O(\varepsilon^2)$ 代入定理 12.14 即得 (12.27)。 $\blacksquare$

Wilson 连续动量壳层展开在非整数维 $d = 4 - \varepsilon$ 中仅是渐近微扰级数。为在不依赖微扰截断的前提下严格分析 RG 算子谱与非高斯不动点，**Dyson 层级模型**（Dyson hierarchical model）提供了一个可精确化简为单变量非线性积分算子的基准实验室。

> [!IMPORTANT] 命题 12.16（Dyson 层级模型严格 RG 谱与非高斯分岔）
> 将 $2^N$ 个实值自旋 $\{\phi_x\}$ 逐层两两配对形成二进嵌套块 $B_{n, j}$（$|B_{n,j}| = 2^n$），取参数 $c \in (1, 2)$（对应有效空间维数 $d$ 满足 $c = 2^{1 - 2/d}$），定义层级哈密顿量
>
> $$
> H_N(\phi) \coloneqq -\frac{1}{2}\sum_{n=1}^N \Bigl(\frac{c}{4}\Bigr)^n \sum_{j=1}^{2^{N-n}} \Bigl(\sum_{x\in B_{n,j}} \phi_x\Bigr)^2,
> $$
>
>   赋予单点先验密度 $f_0(\phi)$。对每对相邻自旋引入块变量 $\phi_1 = \frac{\psi}{\sqrt{c}} + z,\, \phi_2 = \frac{\psi}{\sqrt{c}} - z$ 并对涨落 $z$ 精确积分，则块自旋重正化映射严格闭合为单点密度空间上的非线性积分算子：
>
> $$
> (\mathcal{R}_c f)(\psi)
>     \coloneqq \mathcal{N}\,e^{\frac{\beta}{2}\psi^2}\int_{\mathbb{R}} f\!\Bigl(\frac{\psi}{\sqrt{c}} + z\Bigr)\,f\!\Bigl(\frac{\psi}{\sqrt{c}} - z\Bigr)\,\mathrm{d} z, \tag{12.28}
> $$
>
>   其中 $\mathcal{N} > 0$ 为归一化常数。对每个 $\beta > 0$，$\mathcal{R}_c$ 具有唯一高斯不动点 $f_*(\phi) = \sqrt{\frac{a_*}{2\pi}} e^{-\frac{a_*}{2}\phi^2}$（$a_* = \frac{c\beta}{2 - c} > 0$）。将相对扰动按相差常数取商后，线性化算子在广义概率 Hermite 多项式基 $H_k^{(c)}(\psi) \coloneqq \mathrm{He}_k\bigl(\sqrt{\frac{2(c-1)}{c}a_*}\,\psi\bigr)$ 上精确对角化，特征值为
>
> $$
> \lambda_k(c) = \frac{2}{c^{k/2}} \qquad (k = 1, 2, 3, \dots). \tag{12.29}
> $$

**证明.** 由 $\phi_1 + \phi_2 = \frac{2}{\sqrt{c}}\psi$，第一层相互作用给出 $e^{\frac{\beta}{2}\cdot\frac{c}{4}(\phi_1+\phi_2)^2} = e^{\frac{\beta}{2}\psi^2}$，而高层 $n \ge 2$ 的块和系数满足 $(\frac{c}{4})^n\cdot\frac{4}{c} = (\frac{c}{4})^{n-1}$，故哈密顿量在精确积分涨落 $z$ 后严格自相似，单点有效密度按 (12.28) 迭代。将高斯试探密度 $f(\phi) \propto e^{-\frac{a}{2}\phi^2}$ 代入，利用 $\phi_1^2 + \phi_2^2 = \frac{2}{c}\psi^2 + 2z^2$ 积分得新二次系数 $a' = \frac{2}{c}a - \beta$，解不动点 $a' = a$ 得 $a_* = \frac{c\beta}{2 - c} > 0$。

  令 $f = f_*(1 + \delta h)$ 并对 (12.28) 在 $\delta = 0$ 处线性化（忽略被 $\mathcal{N}$ 吸收的常数项），得线性算子

$$
(L_c h)(\psi) = \frac{1}{\sqrt{\pi/a_*}}\int_{\mathbb{R}} e^{-a_* z^2}\Bigl[h\!\Bigl(\frac{\psi}{\sqrt{c}} + z\Bigr) + h\!\Bigl(\frac{\psi}{\sqrt{c}} - z\Bigr)\Bigr]\mathrm{d} z.
$$

  设 $\alpha \coloneqq \sqrt{\frac{2(c-1)}{c}a_*}$，则随机变量 $Y \coloneqq \alpha z$（$z \sim \mathcal{N}(0, \frac{1}{2a_*})$）的方差恰为 $\operatorname{Var}(Y) = \frac{c-1}{c} = 1 - \frac{1}{c}$。利用概率 Hermite 多项式的指数生成函数 $G_t(u) \coloneqq e^{tu - \frac{1}{2}t^2} = \sum_{k=0}^\infty \frac{t^k}{k!}\mathrm{He}_k(u)$ 计算期望：

$$
\mathbb{E}\bigl[G_t\bigl(c^{-1/2}\alpha\psi + Y\bigr)\bigr]
    = \exp\!\Bigl(\frac{t}{\sqrt{c}}\alpha\psi + \frac{t^2}{2}\Bigl(1 - \frac{1}{c}\Bigr) - \frac{t^2}{2}\Bigr)
    = G_{t/\sqrt{c}}(\alpha\psi).
$$

  因 $Y$ 与 $-Y$ 同分布，两端相加并比较 $t^k/k!$ 系数，即得 $(L_c H_k^{(c)})(\psi) = 2 c^{-k/2} H_k^{(c)}(\psi)$。若保留归一化条件，记 $\langle h\rangle_*=\int h f_*$，则导数作用于相对扰动为 $h\mapsto L_ch-\langle L_ch\rangle_*$，相应本征函数为 $H_k^{(c)}-\langle H_k^{(c)}\rangle_*$。 $\blacksquare$

由特征值公式 (12.29) 可一目了然地透视严格 RG 相变机理：偶宇称二次质量算符 $\lambda_2 = 2/c > 1$ 始终相关；四次算符 $\lambda_4 = 2/c^2$ 在 $c > \sqrt{2}$（对应 $d > 4$）时严格小于 $1$（高斯不动点在偶宇称临界曲面上红外稳定），在 $c = \sqrt{2}$（对应 $d = 4$）时严格等于 $1$（边缘无关，二次非线性项产生对数流 $u_n \sim (An)^{-1} \to 0$），而在 $c = \sqrt{2} - \delta$（$d = 4 - \varepsilon$）处跨越临界值 $1$ 发生分岔——Bleher–Sinai 与 Collet–Eckmann 借此在加权 Banach 函数空间中以压缩映射定理严格构造出非高斯 Wilson–Fisher 不动点。在完整非层级欧氏格点 ${\mathbb{Z}}^4$ 上，Gawędzki–Kupiainen 进一步将自由传播子分解为有限程多尺度涨落协方差 $C = \sum_{j=0}^\infty \Gamma_j$，借助大场–小场聚合物团簇展开严格控制耦合与无关算符的余项，完成了弱耦合 $\phi^4_4$ 模型红外渐近自由与高斯平凡性的非微扰块自旋 RG 证明（详参第 14 章构造性场论）。

## 12.4 Potts 模型相变二分与数值实验

将 Ising 模型的二元自旋推广至 $q$ 种离散颜色（$q \in {\mathbb{Z}}_{\ge 2}$），便得到 **$q$-态 Potts 模型**（$q$-state Potts model）：在有限图 $G = (V, E)$ 上，构型 $\sigma \in \{1, \dots, q\}^V$ 的哈密顿量为

$$
H_G^{\mathrm{Potts}}(\sigma) \coloneqq -\sum_{\{x,y\}\in E} \mathbf{1}_{\{\sigma_x = \sigma_y\}} \tag{12.30}
$$

（当 $q = 2$ 时，因 $\mathbf{1}_{\{\sigma_x=\sigma_y\}} = \frac{1}{2}(1 + s_x s_y)$，其等价于逆温度为 $\beta_{\mathrm{Ising}} = \beta/2$ 的 Ising 模型）。回顾卷七第 12 章的 Fortuin–Kasteleyn（FK）随机簇测度与 Edwards–Sokal 耦合，记边开放参数 $p \coloneqq 1 - e^{-\beta} \in [0, 1)$ 与 $v \coloneqq e^\beta - 1 = \frac{p}{1 - p}$，展开乘积 $\prod_{e} (1 + v\mathbf{1}_{\{\sigma_x=\sigma_y\}})$ 立得随机簇表示：

$$
Z_G^{\mathrm{Potts}}(\beta, q)
  = \sum_{\omega \subseteq E} v^{|\omega|}\, q^{k(\omega)}
  = e^{\beta|E|}\sum_{\omega \subseteq E} p^{|\omega|}(1 - p)^{|E| - |\omega|}\, q^{k(\omega)}, \tag{12.31}
$$

其中 $k(\omega)$ 为子图 $(V, \omega)$ 的连通分支数。该表示将整数 $q$ 延拓至任意实参数 $q > 0$（$q = 1$ 退化为 Bernoulli 键渗流），并统一揭示了二维 Potts 模型的精确自对偶点与相变阶数二分。

> [!IMPORTANT] 定理 12.17（二维 Potts 模型的平面自对偶与 $q \le 4$ / $q > 4$ 相变二分）
> 1. **平面图 Kramers–Wannier 对偶**：设 $G = (V, E)$ 为有限连通平面图，$G^* = (V^*, E^*)$ 为其平面几何对偶图。定义对偶参数 $v^* \coloneqq q / v$（即 $(e^\beta - 1)(e^{\beta^*} - 1) = q$），则成立精确配分函数对偶
>
> $$
> Z_G^{\mathrm{Potts}}(\beta, q)
>         = q^{(|V| - |V^*|)/2}\,\Bigl(\frac{e^\beta - 1}{\sqrt{q}}\Bigr)^{|E|}\,Z_{G^*}^{\mathrm{Potts}}(\beta^*, q). \tag{12.32}
> $$
>
>       在二维自对偶方格 ${\mathbb{Z}}^2$ 上，对一切 $q \ge 1$，FK 随机簇模型与 Potts 模型的精确临界点恰位于自对偶点（回调卷七第 12 章）：
>
> $$
> e^{\beta_c(q)} - 1 = \sqrt{q},
>         \qquad
>         p_c(q) = \frac{\sqrt{q}}{1 + \sqrt{q}}.
> $$
> 2. **连续相变与一级相变的严格二分**：在 ${\mathbb{Z}}^2$ 临界点 $\beta_c(q) = \ln(1 + \sqrt{q})$ 处，记自由与全连通边界条件的极值 FK 随机簇测度分别为 $\phi_{p_c, q}^0$ 与 $\phi_{p_c, q}^1$：
>
> - 当 $1 \le q \le 4$ 时，$\phi_{p_c, q}^0 = \phi_{p_c, q}^1$，相变为**连续（二级）相变**：临界潜热为零、自发磁化连续趋零、关联长度发散（$\xi(\beta_c) = \infty$），临界两点连接概率有幂律上下界；
> - 当 $q > 4$ 时，$\phi_{p_c, q}^0 \neq \phi_{p_c, q}^1$，相变为**一级相变**：内能发生跳跃（潜热严格为正），有序相与无序相共存，且自由边界临界态的关联长度严格有限（$\xi(\beta_c) < \infty$，两点连接概率指数衰减）。

**证明与二分机理概要.** (1) 对子图 $\omega \subseteq E$，定义对偶开边集 $\omega^* \coloneqq \{e^* \in E^* : e \notin \omega\}$（故 $|\omega^*| = |E| - |\omega|$）。由平面图 Euler 公式，子图 $(V, \omega)$ 的面数等于对偶子图 $(V^*, \omega^*)$ 的连通分支数 $k(\omega^*)$，故 $|V| - |\omega| + k(\omega^*) = k(\omega) + 1$。代入 (12.31)：

$$
Z_G^{\mathrm{Potts}}(\beta, q)
    = q^{|V| - 1}\Bigl(\frac{v}{q}\Bigr)^{|E|}\sum_{\omega^* \subseteq E^*} \Bigl(\frac{q}{v}\Bigr)^{|\omega^*|} q^{k(\omega^*)}.
$$

  结合 Euler 公式 $|V| - 1 - |E|/2 = (|V| - |V^*|)/2$ 即证 (12.32)。

  (2) 严格二分结果（Beffara–Duminil-Copin 确立临界点，Duminil-Copin 等人完备证明 $q \le 4$ 连续与 $q > 4$ 一级二分）的深层代数机理植根于卷八第 3 章的可积顶点模型：经 Temperley–Lieb 代数等价，二维临界 FK 随机簇配分函数可精确映射为对称六顶点模型（各向异性参数 $\Delta = -\frac{\sqrt{q}}{2}$）。当 $1 \le q \le 4$ 时 $|\Delta| \le 1$，转移矩阵处于无能隙临界区，由 Bethe 拟设导出发散关联长度与连续相变（标度极限由第 15 章中心荷 $c \in [0, 1]$ 的二维共形场论描述）；当 $q > 4$ 时 $|\Delta| > 1$，转移矩阵谱出现严格正能隙（由 Bethe 根分布精确控制），直接导致关联长度有限（在 $q \to 4^+$ 时呈本性奇点 $\ln\xi(\beta_c) \sim \pi^2 / \sqrt{q - 4}$ 发散）与严格正潜热的一级相变。 $\blacksquare$

在实际计算与格点近似中，实空间 RG 的最简洁可解范例是 Migdal–Kadanoff 移键近似。它既保留了 Kramers–Wannier 对偶的几何结构，又可直接用初等函数迭代出近似不动点与临界指数。

#### 例 12.18（二维 Ising 的 Migdal–Kadanoff 实空间 RG 与自对偶流）

  考虑二维方格零外场 Ising 模型（无量纲耦合 $K \coloneqq \beta J$）与尺度因子 $b = 2$。在一维链上对中间自旋求迹 $\sum_{s_0=\pm 1} e^{\tilde{K}(s_1 s_0 + s_0 s_2)} = 2\cosh(\tilde{K}(s_1 + s_2)) \propto e^{K' s_1 s_2}$，精确给出抽取律 $\tanh K' = \tanh^2 \tilde{K}$，即 $K' = \frac{1}{2}\ln\cosh(2\tilde{K})$。在二维方格上通过“移键叠加”将横向相邻两键并为一束（$K \mapsto 2K$），按两种操作顺序得到两条近似 RG 递推：

- **先移键后抽取**：$R_A(K) \coloneqq \frac{1}{2}\ln\cosh(4K)$（在菱形层级格上精确），其非平凡不动点 $K_A^* = \frac{1}{2}\ln x_* \approx 0.304689$（$x_* \approx 1.839287$ 为实根满足 $x_*^3 - x_*^2 - x_* - 1 = 0$）；
- **先抽取后移键**：$R_B(K) \coloneqq \ln\cosh(2K)$，不动点 $K_B^* = 2 K_A^* \approx 0.609378$。

  直接由 $x_*^3 = x_*^2 + x_* + 1$ 可核验 $\sinh(2K_A^*)\,\sinh(2K_B^*) = \frac{(x_*^2-1)(x_*^4-1)}{4x_*^3} = 1$：两近似不动点互为精确 Kramers–Wannier 对偶并严格夹逼 Onsager 临界点 $K_A^* < K_c < K_B^*$，且具有完全相同的特征值 $\lambda_{\mathrm{MK}} = R_A'(K_A^*) = R_B'(K_B^*) = 2\tanh(4K_A^*) \approx 1.678574$，对应 $\nu_{\mathrm{MK}} = \frac{\ln 2}{\ln\lambda_{\mathrm{MK}}} \approx 1.3383$。更进一步，对一般尺度因子 $b > 1$ 取无穷小极限 $b = 1 + \delta s$，两种顺序收敛为同一条**自对偶微分 RG 流**：

$$
\frac{\mathrm{d} K}{\mathrm{d} s} = K + \frac{1}{2}\sinh(2K)\ln(\tanh K),
$$

  其在精确 Onsager 临界点 $K_c = \frac{1}{2}\ln(1+\sqrt{2})$ 处严格取零，并在 $K_c$ 处给出线性化指数 $y_t = 2 - \sqrt{2}\ln(1+\sqrt{2}) \approx 0.75355$（$\nu \approx 1.3271$，与 Onsager 精确值 $\nu = 1$ 的偏差反映了移键忽略了多自旋关联耦合）。

### Onsager 二维精确热力学曲线与 Migdal–Kadanoff 实空间 RG 校验

下面自包含 Python（NumPy/SciPy）程序完成两项数值校验：(1) 通过一维降维积分与完全椭圆积分计算二维 Ising 的 Onsager 精确自由能 $\psi(\beta)$、对数发散比热 $c_v(\beta)$ 与 Yang 自发磁化曲线 $m_*(\beta) = (1 - \sinh^{-4} 2\beta)^{1/8}$，定量验证 Kramers–Wannier 对偶关系与比热对数斜率 $\frac{8}{\pi}\beta_c^2$；(2) 求解 $d = 2$ 的离散与连续 Migdal–Kadanoff RG 不动点，验证对偶恒等式 $\sinh(2K_A^*)\sinh(2K_B^*) = 1$ 及临界指数 $\nu$。

```python
import numpy as np
from scipy import integrate, optimize, special

bc = 0.5 * np.log(1.0 + np.sqrt(2.0))

def onsager_psi(beta):
    s, c2 = np.sinh(2.0 * beta), np.cosh(2.0 * beta)
    def integrand(p1):
        A = c2 * c2 - s * np.cos(p1)
        return np.log(0.5 * (A + np.sqrt(max(A * A - s * s, 0.0))))
    val, _ = integrate.quad(integrand, 0.0, np.pi, epsabs=1e-12, epsrel=1e-12)
    return np.log(2.0) + 0.5 * val / np.pi

def onsager_u_cv_m(beta):
    s, c2 = np.sinh(2.0 * beta), np.cosh(2.0 * beta)
    kap = 2.0 * s / (c2 * c2)
    kp = 2.0 * (s / c2) ** 2 - 1.0
    K_ell, E_ell = special.ellipk(kap * kap), special.ellipe(kap * kap)
    u = -(c2 / s) * (1.0 + (2.0 / np.pi) * kp * K_ell)
    cv = (2.0 / np.pi) * (beta * c2 / s) ** 2 * (
        2.0 * K_ell - 2.0 * E_ell - (1.0 - kp) * (0.5 * np.pi + kp * K_ell)
    )
    mag = (1.0 - s ** (-4.0)) ** 0.125 if beta > bc else 0.0
    return u, cv, mag

# 1. Verify Kramers-Wannier duality of exact Onsager free energy
for b in (0.25, 0.35, 0.60):
    b_dual = 0.5 * np.arcsinh(1.0 / np.sinh(2.0 * b))
    err_kw = abs(onsager_psi(b) - (onsager_psi(b_dual) + np.log(np.sinh(2.0 * b))))
    assert err_kw < 1e-11

# 2. Verify critical energy u(bc)=-sqrt(2), Yang exponent 1/8, and log cv slope
u_near, cv1, m1 = onsager_u_cv_m(bc + 1e-3)
_, cv2, m2 = onsager_u_cv_m(bc + 1e-5)
assert abs(u_near + np.sqrt(2.0)) < 0.02
slope_cv = (cv2 - cv1) / (np.log(1e5) - np.log(1e3))
slope_th = (8.0 / np.pi) * bc * bc
assert abs(slope_cv - slope_th) / slope_th < 1e-2
beta_exp = np.log(m1 / m2) / np.log(1e-3 / 1e-5)
assert abs(beta_exp - 0.125) < 1e-3

# 3. Verify Migdal-Kadanoff b=2 dual fixed points and infinitesimal flow
Ka = optimize.brentq(lambda K: 0.5 * np.log(np.cosh(4.0 * K)) - K, 0.05, 1.0)
Kb = optimize.brentq(lambda K: np.log(np.cosh(2.0 * K)) - K, 0.05, 2.0)
assert abs(Kb - 2.0 * Ka) < 1e-12
assert abs(np.sinh(2.0 * Ka) * np.sinh(2.0 * Kb) - 1.0) < 1e-12
assert Ka < bc < Kb
nu_mk_disc = np.log(2.0) / np.log(2.0 * np.tanh(4.0 * Ka))
beta_mk = lambda K: K + 0.5 * np.sinh(2.0 * K) * np.log(np.tanh(K))
assert abs(beta_mk(bc)) < 1e-14
yt_cont = 2.0 - np.sqrt(2.0) * np.log(1.0 + np.sqrt(2.0))
nu_mk_cont = 1.0 / yt_cont
assert 1.32 < nu_mk_cont < nu_mk_disc < 1.35
```

> [!WARNING] 格点相变、反射正性与重正化群中的四类典型误区
> 1. **误以为 $d > 4$ 维仍满足 Josephson 超标度律**：在 $d > 4$ 维中，平均场临界指数为 $\alpha = 0,\, \beta = \frac{1}{2},\, \gamma = 1,\, \nu = \frac{1}{2}$，满足 Rushbrooke 与 Fisher 关系，却使 $2 - \alpha = 2 \neq \frac{d}{2} = d\nu$。原因在于四次耦合 $u$ 在 $d > 4$ 虽为无关算符，却是**危险无关算符**（dangerously irrelevant operator）：自由能函数 $f_s(t, h, u)$ 在 $u \to 0^+$ 处奇异（低温磁化强度 $m \propto (-t/u)^{1/2}$），不可直接令 $u = 0$，从而破坏了简化假设 (12.22)。
> 2. **将对偶关系误读为两温度物理态的完全等价**：Kramers–Wannier 对偶将配分函数映射到对偶温度，但高低温两侧的相截然相反（有序相对应无序相），局部自旋算符在对偶变换下变为非局域的畴壁无序算符。此外，对偶本身不保证奇点唯一，须借助自由能精确解或渗流/随机簇尖锐相变定理方可确认自对偶点确为唯一相变点。
> 3. **忽略反射正性对格点奇偶性与耦合符号的严格依赖**：反射正性要求周期环面边长 $L$ 为偶数、边界条件反射对称且跨面相互作用形如 $+\sum c_\alpha C_\alpha\Theta C_\alpha$（$c_\alpha \ge 0$）。对于反铁磁阻挫格点（如三角格反铁磁 Ising）或奇数边长环面，切边反射正性失效，红外界不再直接适用。
> 4. **误将二维临界 Potts 模型一律视为无质量连续相变**：虽然对一切 $q \ge 1$ 均有精确自对偶临界点 $p_c(q) = \frac{\sqrt{q}}{1+\sqrt{q}}$，但 $q > 4$ 时临界态并不发散关联长度，而是存在有限关联长度 $\xi(\beta_c) < \infty$ 与非零潜热的一级相变；仅凭自对偶性无法判别相变阶数。

> [!NOTE] 格点统计力学、欧氏场论与重正化群的跨卷坐标
> 本章的四大核心技术构成了统计力学向构造性量子场论与共形场论跃迁的枢纽：
>
> ![矢量示意图](./figures/tikz-e85b8395d3.svg)
>
> 在全套体系中：(1) 第 12.1 节与第 12.4 节的 FKG 不等式、FK 随机簇表示及平面自对偶直接回调卷七第 12 章渗流理论，并与卷八第 3 章 Yang–Baxter 方程与六顶点可积模型通过 Temperley–Lieb 代数精准对接；(2) 第 12.2 节的格点反射正性与红外界，一面与第 11 章二维 Mermin–Wagner 定理构成维度互补，另一面直接预告第 13 章欧氏量子场论的 Osterwalder–Schrader 重构定理；(3) 第 12.3 节的 Wilson–Fisher $\varepsilon$-展开与 Dyson 层级严格 RG 则是第 14 章微扰重正化与构造性量子场论以及第 15 章二维共形场论分类的直接前导。

## 本章习题

1. **12.1** **[基础]**  设二维三角格 $\mathbb{T}$ 与蜂窝格 $\mathbb{H}$ 互为平面几何对偶。令 $v \coloneqq e^\beta - 1$，结合式 (12.32) 的 Potts 平面图对偶 $v_T v_H = q$ 与星–三角变换（将蜂窝格的星形三边单元对中心自旋求迹，匹配三角格三角形三边权重），求出 $q\ge1$ 的星–三角自对偶参数。可引用等半径圆内接格上的随机簇临界性定理，说明临界参数 $(v_T, v_H)$ 精确满足三次方程

$$
v_T^3 + 3v_T^2 - q = 0, \qquad v_H^3 - 3q v_H - q^2 = 0,
$$

  并分别检验 $q = 1$（键渗流 $p_c(\mathbb{T}) = 2\sin\frac{\pi}{18}$）与 $q = 2$（Ising 模型 $\beta_c(\mathbb{T}) = \frac{1}{4}\ln 3,\,\sinh(2\beta_c(\mathbb{H})) = \sqrt{3}$）的精确值。
2. **12.2** **[基础]**  由 Onsager 精确自由能 (12.8) 出发，对内层积分完成解析计算并化为含第一类完全椭圆积分 $K(\kappa)$（$\kappa = \frac{2\sinh 2\beta}{\cosh^2 2\beta}$）的精确内能公式 $u(\beta) = -\coth(2\beta)\bigl[1 + \frac{2}{\pi}(2\tanh^2 2\beta - 1)K(\kappa)\bigr]$；据此求出临界内能 $u(\beta_c) = -\sqrt{2}$，并利用 $K(\kappa) = \ln\frac{4}{\sqrt{1-\kappa^2}} + O((1-\kappa^2)\ln(1-\kappa^2))$（$\kappa \to 1^-$）严格核验比热对数发散系数 $\frac{8}{\pi}\beta_c^2$（临界指数 $\alpha = 0$）。
3. **12.3** **[进阶]**  考虑有限顶点集 $V$ 上的一般铁磁多体 Ising 哈密顿量 $H(\sigma) = -\sum_{C\subseteq V} J_C \sigma_C$（其中对一切子集 $C \subseteq V$ 有 $J_C \ge 0$，$\sigma_C \coloneqq \prod_{x\in C}\sigma_x$）。不借助随机电流切换引理，直接通过对 $\exp(-H(\sigma))$ 作高温幂级数展开与双副本变量代换 $\tau_x \coloneqq \sigma_x\sigma'_x$，完整证明 GKS 第一不等式 $\langle \sigma_A \rangle \ge 0$ 与第二不等式 $\langle \sigma_A \sigma_B \rangle - \langle \sigma_A \rangle\langle \sigma_B \rangle \ge 0$，并推导出 $\frac{\partial\langle\sigma_A\rangle}{\partial J_B} \ge 0$。
4. **12.4** **[进阶]**  设有限图 $G = (V, E)$ 上定义零外场铁磁 Ising 模型（耦合 $\beta J_e \ge 0$），$B \subset V$ 为包含 $x$ 而不含 $y$ 的有限子集，记诱导子图为 $G_B$、边边界为 $\partial_e B \coloneqq \{\{u, v\} \in E : u \in B,\, v \notin B\}$。利用随机电流表示与子图上的切换引理，完整推导带锐利 $\tanh$ 权重的 **Simon–Lieb 不等式**：

$$
\langle \sigma_x \sigma_y \rangle_G
    \le \sum_{e=\{u,v\}\in\partial_e B} \tanh(\beta J_e)\,\langle \sigma_x \sigma_u \rangle_{G_B}\,\langle \sigma_v \sigma_y \rangle_G,
$$

  再考虑 ${\mathbb{Z}}^d$ 上平移不变的最近邻模型及自由边界无限体极限，说明当存在半径 $R$ 使 $\sum_{e\in\partial_e \Lambda_R}\tanh(\beta J_e)\langle\sigma_0\sigma_u\rangle_{\Lambda_R} < 1$ 时如何迭代导出两点关联函数的指数衰减。
5. **12.5** **[挑战]**  在偶数边长三维离散环面 ${\mathbb{T}}_L^3$（$L = 2M$）上考虑质量 $m > 0$ 的经典离散高斯自由场，其密度正比于 $\exp\bigl(-\frac{\beta}{2}\sum_{\{x,y\}\in E({\mathbb{T}}_L^3)}(\phi_x - \phi_y)^2 - \frac{\beta m^2}{2}\sum_{x\in{\mathbb{T}}_L^3}\phi_x^2\bigr)$。(1) 证明该测度关于任意切边反射超平面满足反射正性；(2) 通过配方法严格推导平移配分函数比值 $Z_m(\mathbf{h}) / Z_m(\mathbf{0})$ 的精确闭式并验证高斯支配界 $Z_m(\mathbf{h}) \le Z_m(\mathbf{0})$；(3) 证明在 $m \to 0^+$ 极限下其非零模 Fourier 两点函数精确饱和红外界 $\widehat{G}(k) = \frac{1}{\beta\varepsilon(k)}$，且去除零模后的单点方差在 $L \to \infty$ 时收敛至有限常数 $I_3 / \beta$。
6. **12.6** **[编程]**  编写自包含 Python（NumPy）程序，在 $4\times 4$ 有限平面方格图（$16$ 顶点、$24$ 无向边、$48$ 有向边）上按式 (12.6) 显式构造 $48\times 48$ Kac–Ward 转移矩阵 $T(\beta)$。在三个逆温度 $\beta \in \{0.20, \beta_c, 0.70\}$ 处计算 $Z_{\mathrm{KW}}(\beta) = 2^{16}(\cosh\beta)^{24}\sqrt{\det(I - T(\beta))}$，并与全部 $2^{16} = 65536$ 个自旋构型的暴力精确枚举配分函数逐一比对（断言相对误差 $< 10^{-13}$ 且 $\det(I - T)$ 虚部 $< 10^{-14}$）；同时在 $L = 64$ 周期方格上采用双反周期动量网格计算 $4\times 4$ Fourier 块行列式，验证所得单位格点气压近似值与 Onsager 精确解吻合至 $10^{-3}$ 以内。
