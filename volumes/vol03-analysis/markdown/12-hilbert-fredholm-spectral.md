# 第 12 章 Hilbert 空间、Fredholm 理论与无界自伴算子谱定理

> [!TIP] 从 Hilbert 空间几何到无界自伴算子
> 在一般 Banach 空间里，连“最接近某子空间的点是否存在且唯一”都毫无保证。一旦给向量空间装上内积 $\langle\cdot,\cdot\rangle$ 并要求完备，就得到了无穷维欧氏几何的自然推广——**Hilbert 空间**：任意闭凸集都有唯一最佳逼近，对偶空间与自身典范等同，紧自伴算子像有限维对称矩阵一样拥有标准正交特征基，Fredholm 算子更把线性方程的可解性与**拓扑不变的解析指标**融为一体。
>
>   然而物理与偏微分方程中的基本算子（如量子动量算子 $-i\frac{\mathrm{d}}{\mathrm{d} x}$ 与 Schrödinger 哈密顿量 $-\Delta + V(x)$）大多是**无界算子**。由 Hellinger–Toeplitz 定理（习题 11.2），无界对称算子不可能定义在整个 Hilbert 空间上；同一微分表达式配以不同边界条件，可能自伴，也可能失去实谱。本章系统处理无界算子的**定义域问题**，建立 von Neumann 亏指数理论、投影值测度谱定理与 Stone 酉群定理，为量子演化与椭圆型偏微分方程提供严格基础。

## 12.1 Hilbert 空间几何、紧算子谱分解与 Fredholm 指标

为与量子力学 Dirac 记号及第 13 章算子代数 GNS 构造保持一致，本编及后续章节对复内积 $\langle\cdot, \cdot\rangle : H \times H \to \mathbb{C}$ 一律约定：**第一变元共轭线性，第二变元线性**，即 $\langle \alpha x + y, z\rangle = \bar{\alpha}\langle x, z\rangle + \langle y, z\rangle$、$\langle x, \alpha y + z\rangle = \alpha\langle x, y\rangle + \langle x, z\rangle$，且 $\langle y, x\rangle = \overline{\langle x, y\rangle}$、$\langle x, x\rangle > 0$（$x \neq 0$）。实情形共轭即恒等。

### 12.1.1 平行四边形法则、最佳逼近与 Riesz 表示定理

> [!NOTE] 定义 12.1（Hilbert 空间与平行四边形法则）
> 若复（或实）内积空间 $(H, \langle\cdot,\cdot\rangle)$ 关于诱导范数 $\|x\| \coloneqq \sqrt{\langle x, x\rangle}$ 完备，则称为 **Hilbert 空间**（构成范畴 $\mathbf{Hilb}$）。内积范数恒满足 Cauchy–Schwarz 不等式 $|\langle x, y\rangle| \le \|x\|\,\|y\|$ 与**平行四边形法则**：
>
> $$
> \|x + y\|^2 + \|x - y\|^2 = 2\|x\|^2 + 2\|y\|^2 \qquad (\forall x, y \in H), \tag{12.1}
> $$
>
>   且内积可由范数经**极化恒等式**唯一复原（实情形为 $\langle x, y\rangle = \frac{1}{4}(\|x + y\|^2 - \|x - y\|^2)$；复情形为）：
>
> $$
> \langle x, y\rangle = \frac{1}{4}\sum_{k=0}^{3} i^{-k}\,\|x + i^k y\|^2.
> $$

> [!IMPORTANT] 定理 12.2（闭凸集最佳逼近、正交投影与 Riesz 表示定理）
> 设 $H$ 为 Hilbert 空间。
>
> 1. **闭凸集最佳逼近**：若 $C \subseteq H$ 为非空闭凸子集，则对任意 $x \in H$ 存在**唯一的** $P_C x \in C$ 使 $\|x - P_C x\| = \operatorname{dist}(x, C) = \inf_{y \in C}\|x - y\|$。
> 2. **正交分解与正交投影**：若 $M \subseteq H$ 为闭子空间，则 $H = M \oplus M^\perp$（其中 $M^\perp = \{z \in H \mid \langle z, m\rangle = 0,\;\forall m \in M\}$），且 $P_M \in \mathcal{B}(H)$ 满足 $P_M^2 = P_M = P_M^*$（$\|P_M\| = 1$，当 $M \neq \{0\}$）。
> 3. **Riesz 表示定理**：对任意连续线性泛函 $\varphi \in H^*$，存在**唯一的**向量 $y_\varphi \in H$ 使
>
> $$
> \varphi(x) = \langle y_\varphi, x\rangle \quad (\forall x \in H), \qquad \|y_\varphi\|_H = \|\varphi\|_{H^*}.
> $$
>
>     映射 $\varphi \mapsto y_\varphi$ 是 $H^* \xrightarrow{\sim} H$ 的等距共轭线性同构（特别地，一切 Hilbert 空间皆自反）。

**证明.** **(1)** 记 $d \coloneqq \inf_{y\in C}\|x - y\|$，取极小化序列 $(y_n) \subseteq C$ 使 $\|x - y_n\| \to d$。因 $C$ 凸，中点 $\frac{1}{2}(y_n + y_m) \in C$，故 $\|x - \frac{1}{2}(y_n + y_m)\| \ge d$。对向量 $u = x - y_n$ 与 $v = x - y_m$ 套用平行四边形法则 (12.1)：
  
$$
\begin{aligned}
\|y_n - y_m\|^2
    &= 2\|x - y_n\|^2 + 2\|x - y_m\|^2 - 4\Bigl\|x - \frac{y_n + y_m}{2}\Bigr\|^2 \\
    &\le 2\|x - y_n\|^2 + 2\|x - y_m\|^2 - 4 d^2 \xrightarrow{m,n\to\infty} 0.
\end{aligned}
$$

  故 $(y_n)$ 为 Cauchy 列；由 $H$ 完备且 $C$ 闭，极限 $y^* = \lim y_n \in C$ 满足 $\|x - y^*\| = d$。若另有 $z^* \in C$ 达极小，上式令 $y_n = y^*, y_m = z^*$ 立得 $\|y^* - z^*\|^2 \le 0$，即唯一。（有限维欧氏空间中的闭凸集投影与近端算子应用见卷十第 11 章。）

  **(2)** 令 $y = P_M x \in M$。对任意 $m \in M$ 与 $t \in \mathbb{C}$，函数 $g(t) \coloneqq \|x - y - t m\|^2 = \|x - y\|^2 - 2\operatorname{Re}(t\langle x - y, m\rangle) + |t|^2\|m\|^2$ 在 $t = 0$ 达极小，迫使 $\langle x - y, m\rangle = 0$，即 $x - P_M x \in M^\perp$。唯一性表明 $P_M$ 线性且 $H = M \oplus M^\perp$；对任意 $u, v \in H$，拆解 $u = P_M u + u_\perp,\, v = P_M v + v_\perp$ 立见 $\langle P_M u, v\rangle = \langle P_M u, P_M v\rangle = \langle u, P_M v\rangle$，故 $P_M^* = P_M = P_M^2$。

  **(3)** 唯一性显见：若 $\langle y_1, x\rangle = \langle y_2, x\rangle$ 对一切 $x$ 成立，取 $x = y_1 - y_2$ 即 $y_1 = y_2$。存在性：若 $\varphi = 0$ 取 $y_\varphi = 0$；若 $\varphi \neq 0$，核 $M \coloneqq \ker\varphi$ 为闭真子空间，由 (2) 必有单位向量 $z \in M^\perp$（$\|z\| = 1$），从而 $\varphi(z) \neq 0$。对任意 $x \in H$，向量 $x - \frac{\varphi(x)}{\varphi(z)} z \in \ker\varphi = M$，与 $z$ 正交，故
  
$$
\begin{aligned}
0 &= \Bigl\langle z,\, x - \frac{\varphi(x)}{\varphi(z)} z\Bigr\rangle
       = \langle z, x\rangle - \frac{\varphi(x)}{\varphi(z)} \\
      &\implies \varphi(x) = \bigl\langle \overline{\varphi(z)}\,z,\, x\bigr\rangle.
\end{aligned}
$$

  令 $y_\varphi \coloneqq \overline{\varphi(z)}\,z$，由 Cauchy–Schwarz 得 $\|\varphi\| \le \|y_\varphi\|$，而在 $x = y_\varphi$ 处取等，故 $\|\varphi\| = \|y_\varphi\|$。 $\blacksquare$

结合 Zorn 引理，任意 Hilbert 空间 $H$ 均存在极大标准正交族 $\{e_\alpha\}_{\alpha \in I}$（称为**标准正交基**），满足对一切 $x \in H$ 均有**Fourier 展开**与 **Parseval 恒等式**：

$$
x = \sum_{\alpha \in I} \langle e_\alpha, x\rangle e_\alpha, \qquad \|x\|^2 = \sum_{\alpha \in I} |\langle e_\alpha, x\rangle|^2,
$$

其中至多可数个系数非零。若 $H$ 无限维可分，则必等距同构于 $\ell^2(\mathbb{N})$。

### 12.1.2 紧算子与 Riesz–Schauder 谱分解定理

对有界算子 $T \in \mathcal{B}(H_1, H_2)$，Riesz 表示定理唯一确定其**伴随算子** $T^* \in \mathcal{B}(H_2, H_1)$，满足 $\langle T^* y, x\rangle = \langle y, Tx\rangle$ 且 $\|T^*\| = \|T\|$、$\|T^* T\| = \|T\|^2$。最贴近有限维矩阵的有界算子是**紧算子**：

> [!NOTE] 定义 12.3（紧算子）
> 算子 $K \in \mathcal{B}(H_1, H_2)$ 称为**紧算子**（compact operator），记 $K \in \mathcal{K}(H_1, H_2)$，若 $K$ 将 $H_1$ 中任意有界集映为 $H_2$ 中的相对紧集（等价地：任意有界序列 $(x_n)$ 均有子列使 $K x_{n_k}$ 强收敛）。

Hilbert 空间上的紧算子族 $\mathcal{K}(H)$ 是 $\mathcal{B}(H)$ 中的范数闭双边 $*$-理想，且恰等于有限秩算子全体 $\mathcal{F}(H)$ 的范数闭包（由对 $K(B_H)$ 取有限 $\varepsilon$-网并正交投影到其有限维张成空间即得）。例如积分算子 $(Kf)(x) = \int_0^1 k(x,y)f(y)\,\mathrm{d} y$（只要核 $k \in L^2([0,1]^2)$，称为 **Hilbert–Schmidt 算子**）均为紧算子。紧自伴算子具有与有限维对称矩阵类似的标准正交对角化：

> [!IMPORTANT] 定理 12.4（Riesz–Schauder 紧自伴算子谱分解定理）
> 设 $K \in \mathcal{K}(H)$ 为非零紧**自伴**算子（$K^* = K$）。则：
>
> 1. $\|K\|$ 与 $-\|K\|$ 中至少有一个是 $K$ 的特征值；
> 2. 不同特征值对应的特征子空间两两正交，且每个非零特征值 $\lambda \neq 0$ 的特征子空间 $\ker(K - \lambda I)$ 均为有限维；
> 3. $K$ 的全体非零特征值（按重数计）要么有限，要么构成趋于 $0$ 的实数列 $(\lambda_n)$（$|\lambda_1| \ge |\lambda_2| \ge \cdots \to 0$）；存在相应标准正交特征向量族 $\{e_n\}$ 使 $H = \ker K \oplus \overline{\operatorname{span}}\{e_n\}$，且对一切 $x \in H$ 有范数收敛的谱展开：
>
> $$
> K x = \sum_n \lambda_n \langle e_n, x\rangle e_n.
> $$

**证明.** **(1)** 记 $\mu \coloneqq \|K\| > 0$，选单位列 $\|f_n\| = 1$ 使 $\|K f_n\| \to \mu$。因为 $K = K^*$ 且 $\|K^2 f_n\| \le \mu \|K f_n\| \le \mu^2$，展开范数平方得
  
$$
\begin{aligned}
\|(K^2 - \mu^2 I) f_n\|^2
    &= \|K^2 f_n\|^2 - 2\mu^2 \langle f_n, K^2 f_n\rangle + \mu^4 \\
    &= \|K^2 f_n\|^2 - 2\mu^2 \|K f_n\|^2 + \mu^4 \le 2\mu^4 - 2\mu^2 \|K f_n\|^2 \xrightarrow{n\to\infty} 0.
\end{aligned}
$$

  由 $K$ 紧致，抽子列使 $K f_{n_k} \to g$，再由连续性得 $K^2 f_{n_k} \to Kg$。结合 $(K^2 - \mu^2 I)f_{n_k} \to 0$，立得 $f_{n_k} \to \mu^{-2} K g \eqqcolon h$。由此 $\|h\| = 1$ 且 $K^2 h = \mu^2 h$，即 $(K - \mu I)(K + \mu I)h = 0$。若 $w \coloneqq (K + \mu I)h \neq 0$，则 $Kw = \mu w$（$\mu$ 是特征值）；若 $w = 0$，则 $Kh = -\mu h$（$-\mu$ 是特征值）。

  **(2)** 若 $Ke_1 = \lambda_1 e_1,\, Ke_2 = \lambda_2 e_2$，自伴性给 $\overline{\lambda_1} \langle e_1, e_2\rangle = \langle K e_1, e_2\rangle = \langle e_1, K e_2\rangle = \lambda_2 \langle e_1, e_2\rangle$，取 $e_1 = e_2 \neq 0$ 知特征值为实数，进而 $\lambda_1 \neq \lambda_2$ 时正交。若 $\lambda \neq 0$ 且 $\ker(K - \lambda I)$ 含无限标准正交列 $\{u_k\}$，则 $\|K u_j - K u_k\| = |\lambda|\,\sqrt{2}$ 对 $j \neq k$ 恒大于零，无收敛子列，违背 $K$ 紧性。同理，对任意 $\delta > 0$，满足 $|\lambda| \ge \delta$ 的特征值（计重数）必仅有限个。

  **(3)** 递推抽取：令 $H_1 = H$，由 (1) 挑特征值 $|\lambda_1| = \|K\|$ 与单位特征向量 $e_1$。若 $H_k \coloneqq \{e_1, \dots, e_{k-1}\}^\perp$ 上 $K|_{H_k} \neq 0$，因 $K$ 自伴，$H_k$ 是 $K$-不变闭子空间且 $K|_{H_k}$ 仍紧自伴，由 (1) 得 $|\lambda_k| = \|K|_{H_k}\| \le |\lambda_{k-1}|$ 与 $e_k \in H_k$。若过程在有限步后终止于 $K|_{H_{N+1}} = 0$ 则展开已完结；若无限进行，则由 (2) 知 $\lambda_k \to 0$。对任意 $x \in H$，记 $r_N \coloneqq x - \sum_{k=1}^N \langle e_k, x\rangle e_k \in H_{N+1}$，则 $\|r_N\| \le \|x\|$ 且
  
$$
\begin{aligned}
\Bigl\|K x - \sum_{k=1}^N \lambda_k \langle e_k, x\rangle e_k\Bigr\|
    &= \|K r_N\| \le \|K|_{H_{N+1}}\|\,\|r_N\| \\
    &\le |\lambda_{N+1}|\,\|x\| \xrightarrow{N\to\infty} 0.
\end{aligned}
$$

  若 $x \perp \{e_n\}$，上式直接给出 $Kx = 0$，故 $\{e_n\}^\perp = \ker K$。证毕。 $\blacksquare$

### 12.1.3 Fredholm 算子、Fredholm 择一性与解析指标不变性

在微分方程与流形几何中，算子常非紧致也非可逆，却在“有限维误差”内几乎可逆——这正是 **Fredholm 算子**的舞台。

> [!NOTE] 定义 12.5（Fredholm 算子与解析指标）
> 算子 $T \in \mathcal{B}(H_1, H_2)$ 称为 **Fredholm 算子**，若：
>
> 1. $\dim \ker T < \infty$；
> 2. 值域 $\operatorname{ran} T$ 是 $H_2$ 的闭子空间（注：由开映射定理，有限余维自动蕴含值域闭）；
> 3. $\dim \operatorname{coker} T \coloneqq \dim(H_2 / \operatorname{ran} T) = \dim \ker T^* < \infty$。
>
>   定义其**解析指标**（analytic index）为整数
>
> $$
> \operatorname{ind}(T) \coloneqq \dim \ker T - \dim \operatorname{coker} T = \dim \ker T - \dim \ker T^* \in \mathbb{Z}.
> $$

> [!IMPORTANT] 定理 12.6（Atkinson 刻画、Fredholm 择一性与指标稳定性）
> 设 $H, H_1, H_2, H_3$ 为 Hilbert 空间。
>
> 1. **Atkinson 定理（模紧可逆）**：$T \in \mathcal{B}(H_1, H_2)$ 是 Fredholm 算子，当且仅当存在**参量**（parametrix） $S \in \mathcal{B}(H_2, H_1)$ 使 $S T - I_{H_1} \in \mathcal{K}(H_1)$ 且 $T S - I_{H_2} \in \mathcal{K}(H_2)$（当 $H_1 = H_2 = H$ 时等价于 $T$ 在 Calkin 代数 $\mathcal{B}(H)/\mathcal{K}(H)$ 中可逆）。
> 2. **指标可加与局部常值（同伦不变性）**：若 $T_1 \in \mathcal{B}(H_2, H_3)$ 与 $T_2 \in \mathcal{B}(H_1, H_2)$ 皆 Fredholm，则 $T_1 T_2$ 亦 Fredholm 且 $\operatorname{ind}(T_1 T_2) = \operatorname{ind}(T_1) + \operatorname{ind}(T_2)$。对任意 Fredholm 算子 $T$，存在 $\varepsilon > 0$ 使当 $\|B\| < \varepsilon$ 时 $T + B$ 仍 Fredholm 且 $\operatorname{ind}(T + B) = \operatorname{ind}(T)$。
> 3. **紧扰动不变性与 Fredholm 择一性**：若 $T$ 为 Fredholm 算子且 $K \in \mathcal{K}(H_1, H_2)$，则 $T + K$ 仍为 Fredholm 算子且
>
> $$
> \operatorname{ind}(T + K) = \operatorname{ind}(T).
> $$
>
>     特别取 $T = I_H$，对任意紧算子 $K \in \mathcal{K}(H)$，$I - K$ 必为指标 $0$ 的 Fredholm 算子：$\dim \ker(I - K) = \dim \ker(I - K^*)$，从而方程 $(I - K)x = y$ 要么对一切 $y$ 唯一可解（当 $\ker(I-K)=\{0\}$），要么解存在的充要条件是 $y \perp \ker(I - K^*)$。

**证明要点.** (1) 若 $T$ Fredholm，记 $H_1 = \ker T \oplus (\ker T)^\perp$ 与 $H_2 = \operatorname{ran} T \oplus (\operatorname{ran} T)^\perp$。限制 $T_0 : (\ker T)^\perp \to \operatorname{ran} T$ 是有界双射，由有界逆定理（推论 11.8）得 $T_0^{-1} \in \mathcal{B}$；将其在 $(\operatorname{ran} T)^\perp$ 上延拓为零得 $S$，立见 $ST - I = -P_{\ker T}$ 与 $TS - I = -P_{(\operatorname{ran} T)^\perp}$ 皆为有限秩紧算子。反之若 $ST = I + K_1,\, TS = I + K_2$，由 $K_1|_{\ker T} = -I$ 将 $\ker T$ 的闭单位球映为紧集得 $\dim\ker T < \infty$；进而在 $(\ker T)^\perp$ 上 $T$ 必下方有界（否则取单位列 $x_n \in (\ker T)^\perp$ 使 $Tx_n \to 0$，由 $x_n + K_1 x_n = ST x_n \to 0$ 抽子列可得非零核元素落入 $(\ker T)^\perp$，矛盾），故 $\operatorname{ran} T$ 闭。对 $S^* T^* = I + K_2^*$ 同理得 $\dim\ker T^* < \infty$，从而 $\dim(H_2/\operatorname{ran} T) = \dim\ker T^* < \infty$。

  (2) 令 $S$ 为 $T$ 的上述广义逆，利用小扰动 $T + B$ 在分块矩阵 $(\ker T \oplus (\ker T)^\perp) \to (\operatorname{ran} T \oplus (\operatorname{ran} T)^\perp)$ 中的 Schur 补（因 $\|B\| < \|T_0^{-1}\|^{-1}$ 时主块仍可逆，由 Neumann 级数引理 3.10），将 $T + B$ 约化为有限维线性映射 $\ker T \to (\operatorname{ran} T)^\perp$，由线性代数秩-零化度定理立得 $\operatorname{ind}(T + B) = \dim\ker T - \dim(\operatorname{ran} T)^\perp = \operatorname{ind}(T)$。对乘积公式，在 $\mathcal{B}(H_1 \oplus H_2,\, H_3 \oplus H_2)$ 中考察连续 Fredholm 旋转同伦（$\theta \in [0, \frac{\pi}{2}]$）：
  
$$
\begin{psmallmatrix} T_1 & 0 \\ 0 & I_{H_2} \end{psmallmatrix}
    \begin{psmallmatrix} \cos\theta\,I_{H_2} & -\sin\theta\,I_{H_2} \\ \sin\theta\,I_{H_2} & \cos\theta\,I_{H_2} \end{psmallmatrix}
    \begin{psmallmatrix} T_2 & 0 \\ 0 & I_{H_2} \end{psmallmatrix},
$$

  它在 $\theta = 0$ 与 $\theta = \frac{\pi}{2}$ 处分别连接 $\begin{psmallmatrix} T_1 T_2 & 0 \\ 0 & I_{H_2} \end{psmallmatrix}$ 与 $\begin{psmallmatrix} 0 & -T_1 \\ T_2 & 0 \end{psmallmatrix}$，由指标局部常值立得 $\operatorname{ind}(T_1 T_2) = \operatorname{ind}(T_1) + \operatorname{ind}(T_2)$。

  (3) 任给紧算子 $K \in \mathcal{K}(H_1, H_2)$，设 $S \in \mathcal{B}(H_2, H_1)$ 为 $T$ 的参量，则对一切 $t \in [0, 1]$ 均有 $S(T + tK) - I_{H_1} \in \mathcal{K}(H_1)$ 与 $(T + tK)S - I_{H_2} \in \mathcal{K}(H_2)$，故由 (1) 知连续路径 $t \mapsto T + tK$ 处处为 Fredholm 算子。连通区间 $[0, 1]$ 上的局部常值整数函数 $\operatorname{ind}(T + tK)$ 必恒为常数，故 $\operatorname{ind}(T + K) = \operatorname{ind}(T)$。 $\blacksquare$

#### 例 12.7（单边移位算子与直供卷五 Atiyah–Singer 指标定理）

  在 $\ell^2(\mathbb{N})$ 上，右移位算子 $S(x_1, x_2, \dots) = (0, x_1, x_2, \dots)$ 与左移位算子 $S^*(x_1, x_2, \dots) = (x_2, x_3, \dots)$ 满足 $S^* S = I$ 与 $S S^* = I - P_{\mathbb{C} e_1}$，故皆为 Fredholm 算子，且
  
$$
\operatorname{ind}(S) = 0 - 1 = -1, \qquad \operatorname{ind}(S^*) = 1 - 0 = +1, \qquad \operatorname{ind}(S^k) = -k.
$$

  无穷维空间中 $\operatorname{ind}(T)$ 不必为零，且它在紧扰动与连续形变下保持不变。在闭光滑流形 $M$ 上，椭圆微分算子 $D$（如 Dirac 算子或 de Rham 算子 $d + d^*$）的解析指标 $\operatorname{ind}(D) = \dim\ker D - \dim\operatorname{coker} D$ 正是这里的 Fredholm 指标——**卷五第 19 章的 Atiyah–Singer 指标定理**将把这一纯分析整数精确等同于曲率示性类的整体拓扑积分。

### 12.1.4 迹类算子、Schatten $\mathcal{S}_p$ 理想与 Fredholm 行列式

以下均在复 Hilbert 空间上讨论。在紧算子理想 $\mathcal{K}(H)$ 内部，按奇异值的衰减速度可细化出一族与序列空间 $\ell^p$ 精确对应的非交换理想——**Schatten–von Neumann 理想**，它是定义无穷维算子迹与行列式的舞台。

> [!NOTE] 定义 12.8（Schatten–von Neumann 理想 $\mathcal{S}_p(H)$ 与算子迹）
> 对紧算子 $T \in \mathcal{K}(H)$，令正自伴紧算子 $|T| \coloneqq (T^* T)^{1/2}$ 的非零特征值降序排列为 $T$ 的**奇异值** $s_1(T) \ge s_2(T) \ge \cdots > 0$（计重数，参见习题 12.3 的 Schmidt 分解）。对 $1 \le p < \infty$，定义 **Schatten 理想**（Schatten–von Neumann class）为
>
> $$
> \begin{aligned}
> \mathcal{S}_p(H) &\coloneqq \bigl\{T \in \mathcal{K}(H) \;\big|\; \|T\|_{\mathcal{S}_p} < \infty\bigr\}, \\
>     \|T\|_{\mathcal{S}_p} &\coloneqq \left(\sum_{n=1}^{\infty} s_n(T)^p\right)^{1/p}.
> \end{aligned}
> $$
>
>   特别地，$\mathcal{S}_1(H)$ 称为**迹类算子**（trace-class operators），$\mathcal{S}_2(H)$ 称为 **Hilbert–Schmidt 算子**（配内积 $\langle S, T\rangle_{\mathrm{HS}} \coloneqq \operatorname{Tr}(S^* T)$ 构成 Hilbert 空间）。

> [!IMPORTANT] 命题 12.9（Schatten 理想的迹、对偶与 Fredholm 行列式）
> 设 $H$ 为可分 Hilbert 空间。
>
> 1. **双边理想与非交换 Hölder 不等式**：对一切 $1 \le p < \infty$，$(\mathcal{S}_p(H), \|\cdot\|_{\mathcal{S}_p})$ 为 Banach 空间且为 $\mathcal{B}(H)$ 中的双边 $*$-理想，满足 $\|A T B\|_{\mathcal{S}_p} \le \|A\|\,\|T\|_{\mathcal{S}_p}\,\|B\|$ 与非交换 Hölder 界 $\|S T\|_{\mathcal{S}_r} \le \|S\|_{\mathcal{S}_p}\|T\|_{\mathcal{S}_q}$（$\frac{1}{p} + \frac{1}{q} = \frac{1}{r}$；特别 $S, T \in \mathcal{S}_2 \Rightarrow ST \in \mathcal{S}_1$）。
> 2. **算子迹与 Lidskii 定理**：对 $T \in \mathcal{S}_1(H)$ 及任意标准正交基 $\{e_n\}$，级数 $\operatorname{Tr}(T) \coloneqq \sum_{n} \langle e_n, T e_n\rangle$ 绝对收敛且与基选取无关，满足 $|\operatorname{Tr}(T)| \le \|T\|_{\mathcal{S}_1}$、轮换性 $\operatorname{Tr}(AB) = \operatorname{Tr}(BA)$（当 $A \in \mathcal{S}_1, B \in \mathcal{B}(H)$ 或 $A, B \in \mathcal{S}_2$）以及 **Lidskii 迹公式**：$\operatorname{Tr}(T) = \sum_k \lambda_k(T)$（遍历特征值，计代数重数）。在迹配对 $\langle T, B\rangle = \operatorname{Tr}(TB)$ 下有对偶同构 $(\mathcal{K}(H))^* \cong \mathcal{S}_1(H)$ 与 $(\mathcal{S}_1(H))^* \cong \mathcal{B}(H)$（非交换镜像于 $c_0^* \cong \ell^1,\, (\ell^1)^* \cong \ell^\infty$）。
> 3. **Fredholm 行列式**：对 $A \in \mathcal{S}_1(H)$，利用外幂 $\Lambda^k A$（$\|\Lambda^k A\|_{\mathcal{S}_1} \le \|A\|_{\mathcal{S}_1}^k / k!$）定义 **Fredholm 行列式**
>
> $$
> \det(I + z A) \coloneqq \sum_{k=0}^{\infty} z^k \operatorname{Tr}\bigl(\Lambda^k A\bigr)
>       = \prod_{j=1}^{\infty} \bigl(1 + z\,\lambda_j(A)\bigr),
> $$
>
>     它给出复平面上的整函数，满足 $|\det(I+A)| \le e^{\|A\|_{\mathcal{S}_1}}$、乘法律 $\det((I+A)(I+B)) = \det(I+A)\det(I+B)$、Jacobi 变分公式 $\frac{\mathrm{d}}{\mathrm{d} z}\ln\det(I + zA) = \operatorname{Tr}(A(I+zA)^{-1})$，以及可逆判准：$I + A$ 在 $\mathcal{B}(H)$ 中可逆当且仅当 $\det(I + A) \neq 0$。

迹类算子在跨学科领域处于枢纽位置：在**卷五第 19 章**中，闭流形上奇自伴椭圆算子 $D$ 的热核 $e^{-t D^2} \in \mathcal{S}_1$ 的超迹 $\operatorname{Str}(e^{-t D^2})$（McKean–Singer 公式）是证明 Atiyah–Singer 指标定理的核心桥梁；而在**卷九第 15 章**中，量子混合态定义为单位迹正算子 $\rho \in \mathcal{S}_1(H)_+$（$\operatorname{Tr}\rho = 1$），量子信道即保迹完全正映射，态间可区分度由迹范数距离 $\|\rho - \sigma\|_{\mathcal{S}_1}$ 刻画。

## 12.2 无界闭算子、定义域陷阱与 von Neumann 亏指数

微分算子与乘位置算子几乎统统无界，因此我们必须把**定义域**视为算子本体的不可分割组成部分。

### 12.2.1 稠定算子、闭性与伴随算子

> [!NOTE] 定义 12.10（稠定无界算子、闭性与伴随算子）
> 设 $H$ 为 Hilbert 空间。
>
> 1. 一个**无界线性算子**是一对 $(T, \mathcal{D}(T))$，其中 $\mathcal{D}(T) \subseteq H$ 为线性子空间，$T : \mathcal{D}(T) \to H$ 线性。若 $\overline{\mathcal{D}(T)} = H$ 则称 $T$ **稠定**（densely defined）。若 $\mathcal{D}(T) \subseteq \mathcal{D}(S)$ 且 $S|_{\mathcal{D}(T)} = T$，则称 $S$ 是 $T$ 的**扩张**，记 $T \subseteq S$。
> 2. 若图像 $\Gamma(T) = \{(x, Tx) \mid x \in \mathcal{D}(T)\}$ 在 $H \times H$ 中闭（等价于 $\mathcal{D}(T)$ 赋予图像范数 $\|x\|_T \coloneqq (\|x\|^2 + \|Tx\|^2)^{1/2}$ 为 Hilbert 空间），则称 $T$ 为**闭算子**。若 $\overline{\Gamma(T)}$ 仍是某个算子 $\overline{T}$ 的图像（即不存在 $(0, y) \in \overline{\Gamma(T)}$ 使 $y \neq 0$），则称 $T$ **可闭**，称 $\overline{T}$ 为其**闭包**。
> 3. 对稠定算子 $(T, \mathcal{D}(T))$，定义其**伴随算子**（adjoint） $(T^*, \mathcal{D}(T^*))$：
>
> $$
> \begin{gathered}
> \mathcal{D}(T^*) \coloneqq \bigl\{y \in H \;\big|\; \exists z \in H,\;
>         \forall x \in \mathcal{D}(T),\; \langle y, Tx\rangle = \langle z, x\rangle\bigr\},
> \end{gathered}
> $$
>
>     由于 $\mathcal{D}(T)$ 稠密，上述 $z$ 唯一（等价于 $x \mapsto \langle y, Tx\rangle$ 在 $\mathcal{D}(T)$ 上有界再借 Riesz 表示），定义 $T^* y \coloneqq z$。
> 4. 稠定算子 $T$ 称为：**对称的**（symmetric），若 $T \subseteq T^*$（即 $\langle y, Tx\rangle = \langle Ty, x\rangle$ 对一切 $x, y \in \mathcal{D}(T)$）；**自伴的**（self-adjoint），若 $T = T^*$（特别要求**定义域严格相等** $\mathcal{D}(T) = \mathcal{D}(T^*)$）；**本质自伴的**（essentially self-adjoint），若 $T$ 对称且其闭包 $\overline{T}$ 自伴（等价于 $T$ 有唯一的自伴扩张，此时称 $\mathcal{D}(T)$ 为 $\overline{T}$ 的**核**（core））。

注意定义域与伴随之间存在**反序关系**：$T \subseteq S \implies S^* \subseteq T^*$。同时，$T^*$ 恒为闭算子（因 $\Gamma(T^*) = (V\Gamma(T))^\perp$，其中酉翻转 $V(x,y) = (-y, x)$）；且只要 $T$ 对称，由 $T \subseteq T^*$ 与 $T^*$ 闭立得 $T$ 自动可闭，满足 $T \subseteq \overline{T} = T^{**} \subseteq T^*$。

> [!WARNING] 定义域辨析：动量微分式 $-i\frac{\mathrm{d}}{\mathrm{d} x}$ 的四种定义域
> 处理无界算子时最常见的误区，是只关注形式微分表达式而忽略其定义域。在 $H = L^2(0, 1)$ 上考察**动量算子**形式表达式 $P = -i\frac{\mathrm{d}}{\mathrm{d} x}$，设 $H^1(0,1) = \{u \in AC([0,1]) \mid u' \in L^2(0,1)\}$ 为一维绝对连续 Sobolev 空间。由分部积分：
>
> $$
> \begin{aligned}
> \langle v, P u\rangle - \langle P v, u\rangle
>     &= -i\bigl(\overline{v(1)}\,u(1) - \overline{v(0)}\,u(0)\bigr)
> \end{aligned}
> $$
>
>   对一切 $u, v \in H^1(0,1)$ 成立。比较四种定义域，性质截然不同：
>
> 1. **过小定义域（齐次 Dirichlet）**：$\mathcal{D}(P_{\min}) = \{u \in H^1(0,1) \mid u(0) = u(1) = 0\}$。边界项恒零，故 $P_{\min}$ 闭且**对称**；但计算伴随表明对 $v \in H^1(0,1)$ 无需任何边界约束，即 $\mathcal{D}(P_{\min}^*) = H^1(0,1) \supsetneq \mathcal{D}(P_{\min})$。因此 $P_{\min}$ **非自伴**——它没有任何特征值，反而整个复平面 $\mathbb{C}$ 都是其剩余谱（$\sigma(P_{\min}) = \mathbb{C}$），不能定义实能量谱或量子时间演化。
> 2. **过大定义域（无边界条件）**：$\mathcal{D}(P_{\max}) = H^1(0,1)$。此时 $P_{\max}^* = P_{\min} \subsetneq P_{\max}$，连对称都不是，且*每一个* $\lambda \in \mathbb{C}$ 都是特征值（$u(x) = e^{i\lambda x}$）。
> 3. **恰如其分（准周期 / Bloch 边界条件）**：对任意相位 $\theta \in [0, 2\pi)$，令
>
> $$
> \mathcal{D}(P_\theta) \coloneqq \bigl\{u \in H^1(0,1) \;\big|\; u(1) = e^{i\theta} u(0)\bigr\}.
> $$
>
>     边界项为零当且仅当 $\overline{v(1)} e^{i\theta} u(0) = \overline{v(0)} u(0)$ 对一切 $u(0)\in\mathbb{C}$ 成立，即 $v(1) = e^{i\theta} v(0)$。于是 $\mathcal{D}(P_\theta^*) = \mathcal{D}(P_\theta)$，**$P_\theta$ 真正自伴**，其谱为纯离散实谱 $\sigma(P_\theta) = \{2\pi k + \theta \mid k \in \mathbb{Z}\}$，对应标准正交特征基 $e_k(x) = e^{i(2\pi k + \theta)x}$（物理上对应穿过量子圆环的 Aharonov–Bohm 磁通相位 $\theta$）。
> 4. **半直线上的情形**：若换成 $L^2(0, +\infty)$ 上 $\mathcal{D}(P_0) = \{u \in H^1(0,\infty) \mid u(0) = 0\}$，则 $P_0$ 对称却**不存在任何自伴扩张**（因下方 von Neumann 亏指数 $n_+ = 1 \neq 0 = n_-$）。

### 12.2.2 自伴基本判准与 von Neumann 亏指数理论

如何不硬算 $\mathcal{D}(T^*)$ 而判定对称算子是否自伴，又如何完全分类其全部自伴扩张？关键在于对称算子偏移虚数 $\pm i I$ 后的几何毕达哥拉斯等式：对一切 $x \in \mathcal{D}(T)$，

$$
\begin{aligned}
  \|(T \pm i I) x\|^2
  &= \|Tx\|^2 + \|x\|^2 \pm i\bigl(\langle Tx, x\rangle - \langle x, Tx\rangle\bigr) \\
  &= \|Tx\|^2 + \|x\|^2.
\end{aligned} \tag{12.2}
$$

由此立见 $T \pm i I$ 必单射，且当 $T$ 为闭对称算子时，值域 $\operatorname{ran}(T \pm i I)$ 必为 $H$ 的**闭子空间**，其正交补恰为 $\operatorname{ran}(T \pm i I)^\perp = \ker(T^* \mp i I)$。

> [!IMPORTANT] 定理 12.11（自伴基本判准与 von Neumann 亏指数分类）
> 设 $(T, \mathcal{D}(T))$ 为闭对称算子。定义其正负**亏子空间**与**亏指数**（deficiency indices）：
>
> $$
> \mathcal{K}_\pm \coloneqq \ker(T^* \mp i I) = \operatorname{ran}(T \pm i I)^\perp, \qquad n_\pm(T) \coloneqq \dim \mathcal{K}_\pm.
> $$
>
>
> 1. **自伴基本判准**：$T$ 自伴 $\iff \operatorname{ran}(T + iI) = \operatorname{ran}(T - iI) = H \iff n_+(T) = n_-(T) = 0$。（一般对称算子 $T$ 本质自伴 $\iff \operatorname{ran}(T \pm iI)$ 在 $H$ 中稠密 $\iff n_+(T) = n_-(T) = 0$。）
> 2. **von Neumann 第一分解公式**：$\mathcal{D}(T^*) = \mathcal{D}(T) \dotplus \mathcal{K}_+ \dotplus \mathcal{K}_-$（代数直和，关于图像内积正交）。
> 3. **von Neumann 自伴扩张分类定理**：$T$ 存在自伴扩张，当且仅当 $n_+(T) = n_-(T)$。此时，$T$ 的全部自伴扩张与全体酉同构 $U : \mathcal{K}_+ \xrightarrow{\sim} \mathcal{K}_-$ 一一对应，对应扩张 $T_U$ 由
>
> $$
> \begin{aligned}
> \mathcal{D}(T_U) &= \{x + \phi_+ + U\phi_+ \mid x \in \mathcal{D}(T),\; \phi_+ \in \mathcal{K}_+\}, \\
>       T_U &= T^*|_{\mathcal{D}(T_U)}
> \end{aligned}
> $$
>
>     给出。

**证明.** **(1)** 若 $T = T^*$，则 $\mathcal{K}_\pm = \ker(T \mp iI) = \{0\}$（由式 (12.2)），因 $\operatorname{ran}(T\pm iI)$ 闭故必等于 $H$。反之设 $\operatorname{ran}(T \pm iI) = H$，任取 $y \in \mathcal{D}(T^*)$；因 $\operatorname{ran}(T + iI) = H$，存在 $x \in \mathcal{D}(T)$ 使 $(T + iI)x = (T^* + iI)y$。于是对一切 $u \in \mathcal{D}(T)$ 有
  
$$
\langle y, (T - iI)u\rangle = \langle (T^* + iI)y, u\rangle = \langle (T + iI)x, u\rangle = \langle x, (T - iI)u\rangle.
$$

  因 $\operatorname{ran}(T - iI) = H$，即得 $y = x \in \mathcal{D}(T)$，从而 $T^* = T$。

  **(2)** 任取 $y \in \mathcal{D}(T^*)$。由闭值域正交分解 $H = \operatorname{ran}(T + iI) \oplus \mathcal{K}_+$，存在唯一的 $x \in \mathcal{D}(T)$ 与 $\phi_+ \in \mathcal{K}_+$ 使
  
$$
(T^* + iI)y = (T + iI)x + 2i\,\phi_+.
$$

  因 $\phi_+ \in \mathcal{K}_+ = \ker(T^* - iI)$ 满足 $T^*\phi_+ = i\phi_+$，故 $(T^* + iI)\phi_+ = 2i\,\phi_+$。令 $\phi_- \coloneqq y - x - \phi_+$，立即算得 $(T^* + iI)\phi_- = (T^* + iI)y - (T + iI)x - 2i\,\phi_+ = 0$，即 $\phi_- \in \ker(T^* + iI) = \mathcal{K}_-$。从而 $y = x + \phi_+ + \phi_-$。再按图像内积 $\langle u, v\rangle_{T^*} \coloneqq \langle u, v\rangle + \langle T^* u, T^* v\rangle$ 直接校验正交性：由 $\langle (T\pm iI)x, \phi_\pm\rangle = 0$ 知 $\langle Tx, \phi_\pm\rangle = \pm i\langle x, \phi_\pm\rangle$，故 $\langle x, \phi_\pm\rangle_{T^*} = \langle x, \phi_\pm\rangle \pm i\langle Tx, \phi_\pm\rangle = 0$，且 $\langle \phi_+, \phi_-\rangle_{T^*} = \langle \phi_+, \phi_-\rangle + \langle i\phi_+, -i\phi_-\rangle = 0$，直和唯一性随之成立。

  **(3)** 任意 $y_j = x_j + \phi_{+,j} + \phi_{-,j} \in \mathcal{D}(T^*)$ 的对称边界面积型经由 (2) 精确算得
  
$$
\begin{aligned}
\langle y_1, T^* y_2\rangle - \langle T^* y_1, y_2\rangle
    &= 2i\bigl(\langle \phi_{+,1}, \phi_{+,2}\rangle - \langle \phi_{-,1}, \phi_{-,2}\rangle\bigr).
\end{aligned}
$$

  因此扩张 $T \subseteq S \subseteq T^*$ 对称，当且仅当 $\mathcal{D}(S)/\mathcal{D}(T)$ 是从某子空间 $\mathcal{D}(U) \subseteq \mathcal{K}_+$ 到 $\mathcal{K}_-$ 的等距线性映射 $U$ 的图像；而 $S = S^*$ 自伴当且仅当 $\mathcal{D}(U) = \mathcal{K}_+$ 且 $U$ 为满射酉同构 $\mathcal{K}_+ \xrightarrow{\sim} \mathcal{K}_-$（故 $n_+ = n_-$）。 $\blacksquare$

回看上述动量算子例即可得到统一解释：在 $(0, 1)$ 上，$-i v' = \pm i v \implies v_\pm(x) = e^{\mp x} \in L^2(0,1)$，故 $n_+ = n_- = 1$，全部自伴扩张被酉群 $U(1) = \{e^{i\theta}\}$ 参数化，恰为 $P_\theta$ 族。而在半直线 $(0, \infty)$ 上，$e^{-x} \in L^2(0,\infty)$ 但 $e^{+x} \notin L^2(0,\infty)$，故 $n_+ = 1 \neq 0 = n_-$，故不存在任何自伴扩张。

### 12.2.3 Kato–Rellich 微扰定理、二次型与 Friedrichs 扩张

实际应用中最常见的无界自伴算子构造途径有两条：其一是对已知自伴算子 $A$ 施加受控对称微扰 $B$（**Kato–Rellich 定理**），其二是从下半有界对称算子的能量二次型出发构造典范自伴扩张（**Friedrichs 扩张**）。

> [!IMPORTANT] 定理 12.12（Kato–Rellich 微扰定理）
> 设 $(A, \mathcal{D}(A))$ 为自伴算子，$(B, \mathcal{D}(B))$ 为对称算子且满足 $\mathcal{D}(A) \subseteq \mathcal{D}(B)$。若 $B$ 关于 $A$ 满足**相对有界估计**（相对界严格小于 $1$）：存在常数 $0 \le a < 1$ 与 $b \ge 0$，使得
>
> $$
> \|B x\| \le a\,\|A x\| + b\,\|x\|, \qquad \forall x \in \mathcal{D}(A),
> $$
>
>   则和算子 $T \coloneqq A + B$ 在 $\mathcal{D}(T) = \mathcal{D}(A)$ 上仍是**自伴算子**（且 $A$ 的任意核仍是 $A + B$ 的核）。进一步，若 $A$ 下半有界（$A \ge m I$），则 $A + B$ 亦下半有界，且满足 $A + B \ge \bigl(m - \frac{b + a|m|}{1 - a}\bigr) I$。

**证明.** 显然 $T = A + B$ 在稠密定义域 $\mathcal{D}(A)$ 上对称。对任意 $\mu > 0$ 与 $x \in \mathcal{D}(A)$，由自伴算子 $A$ 的毕达哥拉斯等式（式 (12.2) 伸缩版）$\|(A \pm i\mu I)x\|^2 = \|Ax\|^2 + \mu^2\|x\|^2$，立得先验界 $\|Ax\| \le \|(A \pm i\mu I)x\|$ 与 $\|x\| \le \mu^{-1}\|(A \pm i\mu I)x\|$。因 $A$ 自伴，$\pm i\mu \in \rho(A)$，将 $x = (A \pm i\mu I)^{-1} y$（任意 $y \in H$）代入相对有界条件：
  
$$
\begin{aligned}
\bigl\|B(A \pm i\mu I)^{-1} y\bigr\|
    &\le a\,\bigl\|A(A \pm i\mu I)^{-1} y\bigr\| + b\,\bigl\|(A \pm i\mu I)^{-1} y\bigr\| \\
    &\le \Bigl(a + \frac{b}{\mu}\Bigr)\|y\|.
\end{aligned}
$$

  因 $0 \le a < 1$，选取充分大的 $\mu > 0$ 使 $q \coloneqq a + b/\mu < 1$，则有界算子 $K_\pm \coloneqq B(A \pm i\mu I)^{-1}$ 满足 $\|K_\pm\| \le q < 1$。由 Neumann 级数（引理 3.10），$I + K_\pm$ 在 $\mathcal{B}(H)$ 中可逆（特别地满射）。在 $\mathcal{D}(A)$ 上恒有分解
  
$$
A + B \pm i\mu I = \bigl(I + B(A \pm i\mu I)^{-1}\bigr)(A \pm i\mu I),
$$

  两侧满射的复合仍满射，故 $\operatorname{ran}(T \pm i\mu I) = H$。与定理 12.11(1) 相同的论证（将 $i$ 伸缩为 $i\mu$）立即表明 $T^* = T$ 自伴。

  若进一步有 $A \ge m I$，记非负自伴算子 $\widetilde{A} \coloneqq A - m I \ge 0$，则对一切 $x \in \mathcal{D}(A)$ 有 $\|Bx\| \le a\|\widetilde{A}x\| + (b + a|m|)\|x\|$。对任意 $\mu > 0$，利用 $\widetilde{A} \ge 0$ 可验证 $\|\widetilde{A}(\widetilde{A} + \mu I)^{-1}\| \le 1$ 与 $\|(\widetilde{A} + \mu I)^{-1}\| \le \mu^{-1}$，故 $\|B(\widetilde{A} + \mu I)^{-1}\| \le a + \frac{b + a|m|}{\mu}$。只要 $\mu > \frac{b + a|m|}{1 - a}$，算子 $\widetilde{A} + B + \mu I = \bigl(I + B(\widetilde{A}+\mu I)^{-1}\bigr)(\widetilde{A}+\mu I)$ 就有界可逆，即 $(-\infty, m - \frac{b + a|m|}{1 - a}) \subseteq \rho(A + B)$，由谱定理知 $A + B \ge \bigl(m - \frac{b + a|m|}{1 - a}\bigr) I$。 $\blacksquare$

当对称算子并非自伴算子的小微扰（例如带奇异边值条件的椭圆微分算子），只要其能量有下界，即可借助二次型完备化构造出**保持下界且定义域包含于能量空间的唯一自伴扩张**：

> [!NOTE] 定义 12.13（下半有界二次型与闭性）
> 称稠定对称算子 $(T, \mathcal{D}(T))$ **下半有界**（semibounded below），若存在常数 $\gamma \in \mathbb{R}$ 使 $\langle x, Tx\rangle \ge \gamma\|x\|^2$（$\forall x \in \mathcal{D}(T)$），记作 $T \ge \gamma I$。定义于稠密子空间 $\mathcal{Q}(q) \subseteq H$ 上的对称半双线性型 $q : \mathcal{Q}(q) \times \mathcal{Q}(q) \to \mathbb{C}$ 称为**下半有界**，若 $q(x, x) \ge \gamma\|x\|^2$；若 $\mathcal{Q}(q)$ 关于内积 $\langle x, y\rangle_q \coloneqq q(x, y) + (1 - \gamma)\langle x, y\rangle$ 完备，称 $q$ 为**闭二次型**（closed quadratic form）。

> [!IMPORTANT] 定理 12.14（Friedrichs 扩张定理）
> 设 $(T, \mathcal{D}(T))$ 为稠定下半有界对称算子（$T \ge \gamma I$）。记 $H_1$ 为 $\mathcal{D}(T)$ 关于内积 $\langle x, y\rangle_1 \coloneqq \langle x, Ty\rangle + (1 - \gamma)\langle x, y\rangle$ 的完备化 Hilbert 空间。则：
>
> 1. $H_1$ 典范连续单射嵌入 $H$，即 $\mathcal{D}(T) \subseteq H_1 \subseteq H$；
> 2. 定义限制算子 $T_F \coloneqq T^*|_{\mathcal{D}(T_F)}$，其中 $\mathcal{D}(T_F) \coloneqq \mathcal{D}(T^*) \cap H_1$，则 $(T_F, \mathcal{D}(T_F))$ 是 $T$ 的**自伴扩张**（称为 **Friedrichs 扩张**），且保持原下界不变：$T_F \ge \gamma I$；
> 3. $T_F$ 是 $T$ 满足 $\mathcal{D}(\widetilde{T}) \subseteq H_1$ 的**唯一**自伴扩张。

**证明.** 平移 $T \mapsto T + (1 - \gamma)I$ 不失一般性可设 $\gamma = 1$，即 $\langle x, Tx\rangle \ge \|x\|^2$ 且 $\|x\|_1^2 = \langle x, Tx\rangle \ge \|x\|^2$。
  **(1)** 由 $\|x\| \le \|x\|_1$，恒等映射 $\mathcal{D}(T) \to H$ 唯一连续延拓为压缩映射 $\iota : H_1 \to H$。检验 $\iota$ 单射：设 $(x_n) \subseteq \mathcal{D}(T)$ 在 $H_1$ 中收敛于 $x \in H_1$ 且 $\iota(x) = \lim_H x_n = 0$。对任意固定的 $m$，一方面 $\lim_{n\to\infty} \langle x_m, x_n\rangle_1 = \langle x_m, x\rangle_1$，另一方面 $\langle x_m, x_n\rangle_1 = \langle T x_m, x_n\rangle_H \to \langle T x_m, 0\rangle_H = 0$，故 $\langle x_m, x\rangle_1 = 0$；再令 $m \to \infty$ 得 $\|x\|_1^2 = 0$，即 $x = 0$。故可将 $H_1$ 视作 $H$ 的稠密子空间。

  **(2)** 任取 $f \in H$，线性泛函 $v \mapsto \langle f, v\rangle_H$ 满足 $|\langle f, v\rangle_H| \le \|f\|_H \|v\|_1$，由 Hilbert 空间 $H_1$ 中的 Riesz 表示定理 12.2(3)，存在唯一 $u \in H_1$ 使 $\langle u, v\rangle_1 = \langle f, v\rangle_H$ 对一切 $v \in H_1$ 成立。限制于 $v \in \mathcal{D}(T)$ 即得 $\langle u, Tv\rangle_H = \langle f, v\rangle_H$，表明 $u \in \mathcal{D}(T^*) \cap H_1 = \mathcal{D}(T_F)$ 且 $T_F u = T^* u = f$，从而 $\operatorname{ran}(T_F) = H$。同时，对任意 $u, v \in \mathcal{D}(T_F)$，取 $(v_n) \subseteq \mathcal{D}(T)$ 在 $H_1$（从而在 $H$）中收敛于 $v$，有
  
$$
\begin{aligned}
\langle T_F u, v\rangle_H
    &= \lim_{n\to\infty} \langle T^* u, v_n\rangle_H
     = \lim_{n\to\infty} \langle u, T v_n\rangle_H \\
    &= \lim_{n\to\infty} \langle u, v_n\rangle_1 = \langle u, v\rangle_1.
\end{aligned}
$$

  由此立见 $T_F$ 对称且 $\langle u, T_F u\rangle_H = \|u\|_1^2 \ge \|u\|_H^2$（$T_F \ge I$）。最后，若 $y \in \mathcal{D}(T_F^*)$，由 $\operatorname{ran}(T_F) = H$ 取 $u \in \mathcal{D}(T_F)$ 使 $T_F u = T_F^* y$，则对一切 $v \in \mathcal{D}(T_F)$ 有 $\langle T_F v, y - u\rangle = 0$，迫使 $y = u \in \mathcal{D}(T_F)$，即 $T_F$ 自伴。
  **(3)** 若 $\widetilde{T}$ 亦为自伴扩张且 $\mathcal{D}(\widetilde{T}) \subseteq H_1$，由 $T \subseteq \widetilde{T}$ 取伴随得 $\widetilde{T} = \widetilde{T}^* \subseteq T^*$，故 $\mathcal{D}(\widetilde{T}) \subseteq \mathcal{D}(T^*) \cap H_1 = \mathcal{D}(T_F)$，即 $\widetilde{T} \subseteq T_F$；两边取伴随即 $\widetilde{T} = T_F$。 $\blacksquare$

例如，在开域 $\Omega \subseteq \mathbb{R}^n$ 上考察初始定义于 $C_c^\infty(\Omega)$ 的非负对称算子 $T = -\Delta$，其能量内积 $\|u\|_1^2 = \int_\Omega (|\nabla u|^2 + |u|^2)\,\mathrm{d} x$ 对应的完备化正是第 15 章的零边值 Sobolev 空间 $H_1 = H_0^1(\Omega)$，其 Friedrichs 扩张恰好是经典的 **Dirichlet Laplace 算子** $-\Delta_D$（呼应第 16 章 Lax–Milgram 弱解理论）。

## 12.3 谱分解、投影值测度与 Stone 酉群定理

### 12.3.1 预解集、谱三分分解与自伴算子实谱

> [!NOTE] 定义 12.15（预解集、预解算子与谱的三分分解）
> 设 $(T, \mathcal{D}(T))$ 为 Hilbert 空间 $H$ 上的闭算子。其**预解集**（resolvent set）定义为
>
> $$
> \rho(T) \coloneqq \bigl\{\lambda \in \mathbb{C} \;\big|\; T - \lambda I : \mathcal{D}(T) \to H \text{ 为双射}\bigr\}.
> $$
>
>   对 $\lambda \in \rho(T)$，由闭图像定理（定理 11.9），**预解算子** $R_\lambda(T) \coloneqq (T - \lambda I)^{-1} \in \mathcal{B}(H)$ 自动有界。余集 $\sigma(T) \coloneqq \mathbb{C} \setminus \rho(T)$ 称为 $T$ 的**谱**（spectrum），它总为 $\mathbb{C}$ 的闭子集，且互斥分解为三部分：
>
> 1. **点谱** $\sigma_p(T) = \{\lambda \in \mathbb{C} \mid \ker(T - \lambda I) \neq \{0\}\}$（特征值全体）；
> 2. **连续谱** $\sigma_c(T) = \{\lambda \in \mathbb{C} \mid T - \lambda I \text{ 单射，值域稠密但非全空间 } H\}$；
> 3. **剩余谱** $\sigma_r(T) = \{\lambda \in \mathbb{C} \mid T - \lambda I \text{ 单射，值域在 } H \text{ 中不稠密}\}$。

预解算子满足**第一预解恒等式** $R_\lambda(T) - R_\mu(T) = (\lambda - \mu) R_\lambda(T) R_\mu(T)$，故 $\lambda \mapsto R_\lambda(T)$ 在开集 $\rho(T)$ 上全纯。与有界算子（第 13 章，谱必非空紧）截然不同，无界闭算子的谱可以是无界闭集、整个复平面 $\mathbb{C}$，甚至**空集**（例如 $L^2(0,1)$ 上 $Tf = f'$ 配初值条件 $f(0) = 0$，其预解即 Volterra 积分算子，对一切 $\lambda \in \mathbb{C}$ 均有界存在）。相比之下，自伴算子的谱必然落在实轴上：

> [!IMPORTANT] 命题 12.16（自伴算子谱的基本性质）
> 设 $(T, \mathcal{D}(T))$ 为自伴算子。则：
>
> 1. $\sigma(T) \subseteq \mathbb{R}$，且对任意 $\lambda \in \mathbb{C} \setminus \mathbb{R}$ 有预解界 $\|R_\lambda(T)\| \le |\operatorname{Im}\lambda|^{-1}$；
> 2. 剩余谱恒空：$\sigma_r(T) = \emptyset$。

**证明.** (1) 设 $\lambda = \alpha + i\beta$（$\beta \neq 0$）。对一切 $x \in \mathcal{D}(T)$，类似式 (12.2) 有 $\|(T - \lambda I)x\|^2 = \|(T - \alpha I)x\|^2 + \beta^2\|x\|^2 \ge \beta^2\|x\|^2$，故 $T - \lambda I$ 单射且值域闭；对共轭 $\bar\lambda$ 同理知 $\operatorname{ran}(T - \lambda I)^\perp = \ker(T - \bar\lambda I) = \{0\}$，故满射，从而 $\lambda \in \rho(T)$ 且 $\|R_\lambda(T)\| \le |\beta|^{-1}$。
  (2) 若 $\lambda \in \mathbb{R}$ 使 $T - \lambda I$ 单射，则 $\operatorname{ran}(T - \lambda I)^\perp = \ker(T^* - \lambda I) = \ker(T - \lambda I) = \{0\}$，故值域必稠密，即 $\lambda \notin \sigma_r(T)$。 $\blacksquare$

### 12.3.2 投影值测度与无界自伴算子谱测度定理

当自伴算子存在连续谱（如位置算子 $(Q\psi)(x) = x\psi(x)$ 不存在特征函数）时，有限和 $\sum \lambda_k P_k$ 必须升级为关于**投影值测度**的 Lebesgue 风格积分。

> [!NOTE] 定义 12.17（投影值测度（PVM））
> 设 $\mathcal{B}(\mathbb{R})$ 为 $\mathbb{R}$ 的 Borel $\sigma$-代数。映射 $E : \mathcal{B}(\mathbb{R}) \to \mathcal{B}(H)$ 称为**投影值测度**（projection-valued measure, PVM），若：
>
> 1. 对任意 $\Delta \in \mathcal{B}(\mathbb{R})$，$E(\Delta)$ 是 $H$ 上的正交投影（$E(\Delta)^2 = E(\Delta) = E(\Delta)^*$）；
> 2. $E(\emptyset) = 0$，$E(\mathbb{R}) = I$，且 $E(\Delta_1 \cap \Delta_2) = E(\Delta_1) E(\Delta_2)$；
> 3. **强可数可加性**：对任意两两不相交的 Borel 集列 $\{\Delta_n\}_{n=1}^\infty$ 及任意 $x \in H$，级数强收敛：
>
> $$
> E\Bigl(\bigsqcup_{n=1}^{\infty} \Delta_n\Bigr) x = \sum_{n=1}^{\infty} E(\Delta_n) x.
> $$

对每个向量 $x \in H$，$\mu_x(\Delta) \coloneqq \langle x, E(\Delta) x\rangle = \|E(\Delta)x\|^2$ 是 $\mathbb{R}$ 上的有限正 Borel 测度（总质量 $\|x\|^2$），经极化恒等式给出复测度 $\mu_{x,y}(\Delta) \coloneqq \langle x, E(\Delta)y\rangle$。对任意 Borel 可测函数 $f : \mathbb{R} \to \mathbb{C}$，在稠密子空间

$$
\mathcal{D}(f(T)) \coloneqq \Bigl\{x \in H \;\Big|\; \int_\mathbb{R} |f(\lambda)|^2\,\mathrm{d}\mu_x(\lambda) < \infty\Bigr\}
$$

上可唯一定义闭算子 $f(T) = \int_\mathbb{R} f(\lambda)\,\mathrm{d} E(\lambda)$，使 $\langle y, f(T)x\rangle = \int_\mathbb{R} f(\lambda)\,\mathrm{d}\mu_{y,x}(\lambda)$ 且 $\|f(T)x\|^2 = \int_\mathbb{R} |f(\lambda)|^2\,\mathrm{d}\mu_x(\lambda)$。

> [!IMPORTANT] 定理 12.18（无界自伴算子谱测度定理与 Borel 函数演算）
> 对 $H$ 上任意自伴算子 $(T, \mathcal{D}(T))$，存在**唯一的**支撑于 $\sigma(T) \subseteq \mathbb{R}$ 的投影值测度 $E$，使得
>
> $$
> \begin{aligned}
> \mathcal{D}(T) &= \Bigl\{x \in H \;\Big|\; \int_{\sigma(T)} \lambda^2\,\mathrm{d}\|E(\lambda)x\|^2 < \infty\Bigr\}, \\
>     T &= \int_{\sigma(T)} \lambda\,\mathrm{d} E(\lambda).
> \end{aligned}
> $$
>
>   而且 $f \mapsto f(T) = \int_{\sigma(T)} f(\lambda)\,\mathrm{d} E(\lambda)$ 给出从有界 Borel 函数代数 $B(\sigma(T))$ 到 $\mathcal{B}(H)$ 的保单位 $*$-同态（**Borel 函数演算**），满足 $\|f(T)\| \le \|f\|_\infty$、$f(T)^* = \bar{f}(T)$，且对无界 Borel 函数仍有 $f(T)^* = \bar{f}(T)$ 与 $g(T)f(T) \subseteq (gf)(T)$。

**经由 Cayley 变换的严格证明架构.** **第一步**（Cayley 变换化无界自伴为有界酉算子）：因 $T = T^*$，定理 12.11(1) 保证 $T \pm iI : \mathcal{D}(T) \to H$ 均为双射。定义 **Cayley 变换**
  
$$
U \coloneqq (T - iI)(T + iI)^{-1} \in \mathcal{B}(H).
$$

  由等距关系 (12.2)，对任意 $y = (T + iI)x \in H$ 有 $\|Uy\|^2 = \|(T - iI)x\|^2 = \|Tx\|^2 + \|x\|^2 = \|(T + iI)x\|^2 = \|y\|^2$，且 $U$ 满射到 $\operatorname{ran}(T - iI) = H$，故 $U$ 是**酉算子**（$U^* U = U U^* = I$）。同时 $I - U = 2i(T + iI)^{-1}$ 单射（即 $1 \notin \sigma_p(U)$）且值域为 $\mathcal{D}(T)$，反解立得
  
$$
T = i(I + U)(I - U)^{-1} \qquad \text{于 } \mathcal{D}(T) = \operatorname{ran}(I - U).
$$

  **第二步（有界酉算子的谱测度）**：在 $\mathcal{B}(H)$ 中考虑由 $I, U, U^*$ 生成的交换 $C^*$-代数 $C^*(I, U)$。由第 13 章交换 Gelfand–Naimark 定理（定理 13.3 与推论 13.4），连续函数演算给出等距 $*$-同构 $C(\sigma(U)) \xrightarrow{\sim} C^*(I, U)$（$\sigma(U) \subseteq S^1$）。对任意 $x, y \in H$，有界泛函 $g \mapsto \langle x, g(U)y\rangle$ 由第 5 章 Riesz–Markov 表示定理唯一对应 $S^1$ 上复正则 Borel 测度 $\nu_{x,y}$；再对有界 Borel 函数 $h$ 定义有界半双线性型 $B_h(x, y) = \int_{S^1} h(z)\,\mathrm{d}\nu_{x,y}(z)$，经 Riesz 表示（定理 12.2）得到 $h(U)$。若 $g$ 连续，则由连续函数演算与表示测度的唯一性有 $\mathrm{d}\nu_{x,g(U)y}=g\,\mathrm{d}\nu_{x,y}$，故 $h(U)g(U)=(hg)(U)$。取伴随可交换两者次序，再用测度的唯一性得 $\mathrm{d}\nu_{x,h(U)y}=h\,\mathrm{d}\nu_{x,y}$，从而乘法公式对两个有界 Borel 函数也成立。于是各指示函数对应两两按交集相乘的正交投影，可数可加性由标量测度的可数可加性及不交集对应的投影正交得到。故有投影值测度 $E_U(\Omega) \coloneqq \mathbf{1}_\Omega(U)$，满足 $U = \int_{S^1} z\,\mathrm{d} E_U(z)$ 且因 $1 \notin \sigma_p(U)$ 故 $E_U(\{1\}) = 0$。

  **第三步（经 Möbius 映射拉回至实轴）**：映射 $\kappa : \mathbb{R} \xrightarrow{\sim} S^1 \setminus \{1\},\; \kappa(\lambda) = \frac{\lambda - i}{\lambda + i}$ 是同胚，逆映射 $\kappa^{-1}(z) = i\frac{1+z}{1-z}$。定义拉回 PVM：$E(\Delta) \coloneqq E_U(\kappa(\Delta))$（$\Delta \in \mathcal{B}(\mathbb{R})$）。检验 $T = i(I + U)(I - U)^{-1} = \int_{S^1\setminus\{1\}} \kappa^{-1}(z)\,\mathrm{d} E_U(z) = \int_\mathbb{R} \lambda\,\mathrm{d} E(\lambda)$ 及其精确定义域（$x \in \operatorname{ran}(I - U) \iff \int |1-z|^{-2}\,\mathrm{d}\|E_U(z)x\|^2 < \infty \iff \int (1 + \lambda^2)\,\mathrm{d}\|E(\lambda)x\|^2 < \infty$），唯一性则由预解式 $R_z(T) = \int_\mathbb{R} (\lambda - z)^{-1}\,\mathrm{d} E(\lambda)$（$z \in \mathbb{C} \setminus \mathbb{R}$）经 Stieltjes 反演唯一决定测度 $\mu_x$ 保证。 $\blacksquare$

### 12.3.3 Weyl 判准、本质谱稳定性与极小–极大变分原理

对于量子力学哈密顿算子 $H = -\Delta + V$，其谱自然分成“孤立束缚态能级”与“不可消除的连续/散射能带”。利用谱测度 $E$，将自伴算子 $T$ 的谱分为互斥两部分：**离散谱**（discrete spectrum）$\sigma_{\mathrm{disc}}(T)$ 由 $\sigma(T)$ 中有限重数的孤立特征值构成；余集 $\sigma_{\mathrm{ess}}(T) \coloneqq \sigma(T) \setminus \sigma_{\mathrm{disc}}(T)$ 称为**本质谱**（essential spectrum，包含连续谱、无穷重特征值与谱的聚点；等价地，$\lambda \in \sigma_{\mathrm{ess}}(T) \iff \forall \varepsilon > 0,\; \dim\operatorname{ran} E((\lambda-\varepsilon, \lambda+\varepsilon)) = \infty$）。

> [!IMPORTANT] 定理 12.19（Weyl 谱判准与本质谱紧微扰稳定性）
> 设 $(T, \mathcal{D}(T))$ 为自伴算子，$\lambda \in \mathbb{R}$。
>
> 1. **（Weyl 谱判准）** $\lambda \in \sigma(T)$ 当且仅当存在 **Weyl 序列** $(x_n) \subseteq \mathcal{D}(T)$ 满足 $\|x_n\| = 1$ 且 $\|(T - \lambda I)x_n\| \to 0$。
> 2. **（Weyl 本质谱判准）** $\lambda \in \sigma_{\mathrm{ess}}(T)$ 当且仅当存在**奇异 Weyl 序列** $(x_n) \subseteq \mathcal{D}(T)$ 满足 $\|x_n\| = 1$、弱收敛 $x_n \rightharpoonup 0$ 且 $\|(T - \lambda I)x_n\| \to 0$。
> 3. **（Weyl 本质谱稳定性定理）** 设 $A, B$ 均为自伴算子。若对某（从而对一切）$z \in \rho(A) \cap \rho(B)$ 预解之差 $R_z(B) - R_z(A) \in \mathcal{K}(H)$ 为紧算子（特别地，当 $B = A + K$ 且 $K$ 紧自伴，或 $B=A+V$ 且 $V$ 关于 $A$ 相对紧即 $V(A + iI)^{-1} \in \mathcal{K}(H)$ 时），则
>
> $$
> \sigma_{\mathrm{ess}}(B) = \sigma_{\mathrm{ess}}(A).
> $$

**证明.** **(1)** 若 $\lambda \in \rho(T)$，则 $\|x_n\| \le \|R_\lambda(T)\|\,\|(T-\lambda I)x_n\| \to 0$ 与 $\|x_n\| = 1$ 矛盾；反之若 $\lambda \in \sigma(T)$，对每个 $n \ge 1$ 必有 $E((\lambda - 1/n, \lambda + 1/n)) \neq 0$，取该子空间中单位向量 $x_n$，由谱定理知 $\|(T - \lambda I)x_n\|^2 = \int_{(\lambda-1/n, \lambda+1/n)} (t - \lambda)^2\,\mathrm{d}\|E(t)x_n\|^2 \le n^{-2} \to 0$。

  **(2)** 若 $\lambda \in \sigma_{\mathrm{ess}}(T)$，因每个 $\operatorname{ran} E((\lambda - 1/n, \lambda + 1/n))$ 均无穷维，可逐项选取两两正交的单位向量列 $x_n \in \operatorname{ran} E((\lambda - 1/n, \lambda + 1/n))$；标准正交列必满足 $x_n \rightharpoonup 0$ 且 $\|(T - \lambda I)x_n\| \le 1/n \to 0$。反之若存在奇异 Weyl 序列 $(x_n)$ 而 $\lambda \notin \sigma_{\mathrm{ess}}(T)$，则存在 $\delta > 0$ 使 $P \coloneqq E((\lambda-\delta, \lambda+\delta))$ 为有限秩（从而紧）投影。因 $x_n \rightharpoonup 0$ 且 $P$ 紧，有 $\|P x_n\| \to 0$；而在余空间上 $\|(I - P)x_n\| \le \delta^{-1}\|(T - \lambda I)(I - P)x_n\| \le \delta^{-1}\|(T - \lambda I)x_n\| \to 0$，导致 $\|x_n\|^2 = \|Px_n\|^2 + \|(I-P)x_n\|^2 \to 0$，矛盾。

  **(3)** 固定 $z = i$，正规算子 $R_i(A)$ 与 $R_i(B)$ 通过谱映射 $\lambda \mapsto (\lambda - i)^{-1}$ 满足 $\lambda \in \sigma_{\mathrm{ess}}(A) \iff \mu \coloneqq (\lambda - i)^{-1} \in \sigma_{\mathrm{ess}}(R_i(A))$（正规算子的奇异 Weyl 判准同上）。设 $K \coloneqq R_i(B) - R_i(A) \in \mathcal{K}(H)$，若 $(x_n)$ 为 $R_i(A)$ 在 $\mu$ 处的奇异 Weyl 序列，由 $x_n \rightharpoonup 0$ 与 $K$ 紧知 $\|K x_n\| \to 0$，从而 $\|(R_i(B) - \mu I)x_n\| \le \|(R_i(A) - \mu I)x_n\| + \|K x_n\| \to 0$，即 $\mu \in \sigma_{\mathrm{ess}}(R_i(B))$，故 $\sigma_{\mathrm{ess}}(A) \subseteq \sigma_{\mathrm{ess}}(B)$；对称互换即得等式（例如对三维氢原子哈密顿量 $-\Delta - Z/|x|$，Coulomb 势相对 $-\Delta$ 紧，故本质谱恒为 $[0, \infty)$）。 $\blacksquare$

对于本质谱下方的离散束缚态特征值，**Courant–Fischer 极小–极大原理**提供了无需先求特征函数即可直接估计各阶能级的变分工具：

> [!IMPORTANT] 定理 12.20（Courant–Fischer 极小–极大变分原理）
> 设 $(T, \mathcal{D}(T))$ 为下半有界自伴算子（$T \ge \gamma I$），记本质谱下端 $\lambda_{\mathrm{ess}} \coloneqq \inf \sigma_{\mathrm{ess}}(T)$（若 $\sigma_{\mathrm{ess}}(T) = \emptyset$ 则约定 $\lambda_{\mathrm{ess}} = +\infty$）。对每个正整数 $n \ge 1$，定义第 $n$ 阶**极小–极大数**（Rayleigh 商变分值）：
>
> $$
> \mu_n(T) \coloneqq
>     \sup_{\substack{M \subseteq H \\ \dim M \le n - 1}}
>     \inf_{\substack{x \in \mathcal{D}(T) \cap M^\perp \\ \|x\| = 1}} \langle x, T x\rangle
>     = \inf_{\substack{V \subseteq \mathcal{D}(T) \\ \dim V = n}}
>     \sup_{\substack{x \in V \\ \|x\| = 1}} \langle x, T x\rangle
> $$
>
>   （上式将 $\mathcal{D}(T)$ 换为二次型域 $\mathcal{Q}(T)$ 及 $q_T(x,x)$ 仍精确相等）。则对每个 $n \ge 1$：
>
> 1. 若 $\mu_n(T) < \lambda_{\mathrm{ess}}$，则 $\mu_n(T)$ 恰为 $T$ 按重数从小到大排列的第 $n$ 个离散特征值 $\lambda_n(T)$；
> 2. 若 $\mu_n(T) \ge \lambda_{\mathrm{ess}}$，则对一切 $k \ge n$ 恒有 $\mu_k(T) = \lambda_{\mathrm{ess}}$，且 $T$ 在 $(-\infty, \lambda_{\mathrm{ess}})$ 内至多有 $n - 1$ 个特征值（计重数）。

**证明.** 借谱测度 $E$ 记谱投影 $P_t \coloneqq E((-\infty, t])$（$t \in \mathbb{R}$），令 $\tau_n \coloneqq \inf\{t \in \mathbb{R} \mid \dim\operatorname{ran} P_t \ge n\}$。显然 $\tau_n$ 当 $\tau_n < \lambda_{\mathrm{ess}}$ 时恰为第 $n$ 个离散特征值，否则等于 $\lambda_{\mathrm{ess}}$。我们证明极小–极大表达式均等于 $\tau_n$：
  
- *上界 $\mu_n \le \tau_n$*：对任意 $t > \tau_n$，有 $\dim\operatorname{ran} P_t \ge n$，且因 $T$ 下半有界，投影像 $\operatorname{ran} P_t \subseteq \mathcal{D}(T)$。取任意 $n$ 维子空间 $V \subseteq \operatorname{ran} P_t$：一方面对任意 $\dim M \le n - 1$ 的子空间，由维数计数必存在单位向量 $x \in V \cap M^\perp$，满足 $\langle x, T x\rangle = \int_{(-\infty, t]} s\,\mathrm{d}\mu_x(s) \le t$；另一方面 $\sup_{x \in V, \|x\|=1}\langle x, Tx\rangle \le t$。令 $t \downarrow \tau_n$ 即得两式均 $\le \tau_n$。
- *下界 $\mu_n \ge \tau_n$*：对任意 $t < \tau_n$，有 $\dim\operatorname{ran} P_t \le n - 1$。取 $M \coloneqq \operatorname{ran} P_t$，则对一切单位向量 $x \in \mathcal{D}(T) \cap M^\perp$，谱测度支集位于 $(t, \infty)$ 上，故 $\langle x, T x\rangle \ge t$；同时任意 $n$ 维子空间 $V \subseteq \mathcal{D}(T)$ 必与 $M^\perp$ 非平凡相交（$\dim M \le n - 1$），从而 $\sup_{x\in V, \|x\|=1} \langle x, Tx\rangle \ge t$。令 $t \uparrow \tau_n$ 即得两式均 $\ge \tau_n$。

  （直接推论：算子序比较 $A \le B \implies \mu_n(A) \le \mu_n(B)$，这是椭圆特征值域单调性与 Rayleigh–Ritz 数值逼近的基础。） $\blacksquare$

### 12.3.4 Stone 单参数强连续酉群定理与量子演化

在量子力学中，孤立系统的态矢量 $\psi(t) \in H$ 随时间的演化必须保持总概率 $\|\psi(t)\|^2 = \|\psi(0)\|^2$ 守恒，且演化是线性的、关于时间强连续并满足时间平移群律——这恰好定义了一个**单参数强连续酉群**。Stone 定理给出了它与自伴哈密顿算子之间的严格一一对应：

> [!IMPORTANT] 定理 12.21（Stone 单参数强连续酉群定理）
> 称一族酉算子 $\{U(t)\}_{t \in \mathbb{R}} \subseteq \mathcal{B}(H)$ 为**单参数强连续酉群**，若满足 $U(0) = I$、$U(t + s) = U(t) U(s)$（$\forall t, s \in \mathbb{R}$），且对每个 $x \in H$ 映射 $t \mapsto U(t)x$ 强连续。
>
> 1. 若 $(H_0, \mathcal{D}(H_0))$ 为自伴算子且 $E$ 为其谱测度，则
>
> $$
> U(t) \coloneqq e^{-i t H_0} = \int_{\mathbb{R}} e^{-i t \lambda}\,\mathrm{d} E(\lambda) \qquad (t \in \mathbb{R})
> $$
>
>     构成单参数强连续酉群，其无穷小生成元 $i\lim_{t \to 0} \frac{U(t)x - x}{t}$ 恰在 $\mathcal{D}(H_0)$ 上存在并等于 $H_0 x$。
> 2. **（Stone 逆定理）**反之，若 $\{U(t)\}_{t \in \mathbb{R}}$ 为任意单参数强连续酉群，定义其**无穷小生成元**
>
> $$
> \mathcal{D}(A) \coloneqq \Bigl\{x \in H \;\Big|\; \lim_{t \to 0} \frac{U(t)x - x}{t} \text{ 在 } H \text{ 中存在}\Bigr\}, \qquad A x \coloneqq i \lim_{t \to 0} \frac{U(t)x - x}{t}.
> $$
>
>     则 $(A, \mathcal{D}(A))$ 必为**自伴算子**，且对一切 $t \in \mathbb{R}$ 均有 $U(t) = e^{-i t A}$。

**证明.** **(1)** 群性质与酉性直接来自 Borel 函数演算（$|e^{-it\lambda}| = 1$ 且 $e^{-i(t+s)\lambda} = e^{-it\lambda} e^{-is\lambda}$）。因 $|e^{-it\lambda} - 1|^2 \le 4$ 且逐点趋于 $0$，控制收敛定理给出 $\|(U(t) - I)x\|^2 = \int |e^{-it\lambda} - 1|^2\,\mathrm{d}\mu_x(\lambda) \to 0$，即强连续。类似地，利用初等界 $\bigl|\frac{e^{-it\lambda}-1}{t} + i\lambda\bigr|^2 \le 4\lambda^2$ 与控制收敛，当 $x \in \mathcal{D}(H_0)$ 时 $i\frac{U(t)x - x}{t} \to H_0 x$；反之若极限存在，Fatou 引理迫使 $\int \lambda^2\,\mathrm{d}\mu_x(\lambda) < \infty$，故 $x \in \mathcal{D}(H_0)$。

  **(2)** 分三步完成：
  *第一步（稠密性与对称性）*：任取 $x \in H$ 与 $\tau > 0$，作强连续 Bochner/Riemann 积分磨光 $x_\tau \coloneqq \int_0^\tau U(s)x\,\mathrm{d} s$。显然 $\tau^{-1} x_\tau \to x$（$\tau \to 0^+$），而且
  
$$
\begin{aligned}
\frac{U(t) x_\tau - x_\tau}{t}
    &= \frac{1}{t}\int_\tau^{\tau+t} U(s)x\,\mathrm{d} s
     - \frac{1}{t}\int_0^t U(s)x\,\mathrm{d} s \\
    &\xrightarrow{t \to 0} U(\tau)x - x,
\end{aligned}
$$

  故 $x_\tau \in \mathcal{D}(A)$，从而 $\mathcal{D}(A)$ 在 $H$ 中稠密。显然 $U(t)\mathcal{D}(A) = \mathcal{D}(A)$ 且 $U(t)Ax = A U(t)x$；对任意 $x, y \in \mathcal{D}(A)$，由酉性 $\langle U(t)y, x\rangle = \langle y, U(-t)x\rangle$ 在 $t = 0$ 求导得 $\langle -iAy, x\rangle = \langle y, iAx\rangle$，即 $\langle Ay, x\rangle = \langle y, Ax\rangle$，故 $A$ 对称。

  *第二步（证明本质自伴）*：取任意 $\phi \in \ker(A^* \mp iI)$（即 $A^*\phi = \pm i\phi$）。对一切 $x \in \mathcal{D}(A)$，定义标量函数 $f(t) \coloneqq \langle \phi, U(t)x\rangle$，求导得
  
$$
\begin{aligned}
f'(t) &= \langle \phi, -i A U(t)x\rangle
           = -i\langle A^*\phi, U(t)x\rangle \\
          &= -i\langle \pm i\phi, U(t)x\rangle = \mp f(t).
\end{aligned}
$$

  解得 $f(t) = e^{\mp t} f(0)$。但 $|f(t)| \le \|\phi\|\,\|U(t)x\| = \|\phi\|\,\|x\|$ 对全部 $t \in \mathbb{R}$ 一致有界，而指数项在 $t \to \mp\infty$ 时无界增长，迫使 $f(0) = \langle \phi, x\rangle = 0$。由 $\mathcal{D}(A)$ 稠密即 $\phi = 0$，故 $n_\pm(A) = 0$，$A$ 本质自伴。

  *第三步（唯一等同于 $e^{-it\overline{A}}$）*：记 $V(t) \coloneqq e^{-it\overline{A}}$。对任意 $x \in \mathcal{D}(A)$，记差轨 $\psi(t) \coloneqq (U(t) - V(t))x \in \mathcal{D}(\overline{A})$。由 (1) 知 $\psi'(t) = -i\overline{A}\psi(t)$，故由 $\overline{A}$ 对称性算得
  
$$
\frac{\mathrm{d}}{\mathrm{d} t}\|\psi(t)\|^2 = 2\operatorname{Re}\langle \psi(t), -i\overline{A}\psi(t)\rangle = 0.
$$

  因 $\psi(0) = 0$，立得 $\psi(t) \equiv 0$，由 $\mathcal{D}(A)$ 稠密即 $U(t) = V(t)$；再对照 (1) 中 $V(t)$ 的精确生成元恰为 $\overline{A}$，得 $A = \overline{A}$ 本身即为自伴算子。 $\blacksquare$

在量子力学中，Stone 定理为含时 Schrödinger 方程 $i\partial_t \psi(t) = H\psi(t)$（$\hbar = 1$）确立了全局适定性：只要哈密顿算子 $H$ 自伴，酉群 $e^{-itH}$ 就保证概率守恒。若 $\psi_0\in\mathcal D(H)$，还有能量期望 $\langle \psi(t), H\psi(t)\rangle = \langle \psi_0, H\psi_0\rangle$ 守恒。将酉群推广为非自伴耗散压缩半群 $e^{tA}$（$t \ge 0$），便是第 16.3 节抛物方程的 **Hille–Yosida 半群理论**。

## 12.4 数值实验：非正规伪谱放大与离散 Schrödinger 演化

——

#### Python / NumPy / SciPy：非正规算子伪谱与 1D 量子谐振子酉演化

对于正规（特别是自伴）算子 $H$，预解范数严格服从 $\|(zI - H)^{-1}\|_2 = 1/\operatorname{dist}(z, \sigma(H))$，谱对微扰绝对稳定；但一旦失去正规性，仅靠特征值可能产生严重误判，需要考察**$\varepsilon$-伪谱** $\sigma_\varepsilon(A) = \sigma(A)\cup\{z \in \rho(A) \mid \|(zI - A)^{-1}\|_2 \ge \varepsilon^{-1}\}$。下方脚本对比：(1) 非正规上三角 Toeplitz 矩阵 $A_N$（全部特征值均为 $0$）在固定点 $z = 0.7$ 处的预解范数随维数 $N$ 呈指数增长，仅 $10^{-8}$ 的角点微扰就使特征值偏移至半径近 $1.0$ 处，与对称化矩阵 $H_N$ 形成强烈反差；(2) 一维离散量子谐振子 $H = -\frac{1}{2}\Delta_h + \frac{1}{2}x^2$ 的谱分解与 Stone 酉演化 $e^{-itH}\psi_0$，对照连续模型的能级 $E_n = n + \frac{1}{2}$、概率守恒与 Ehrenfest 质心振荡 $\langle x\rangle(t) = 1.5\cos t$。

```python
import numpy as np
from scipy.linalg import eigh_tridiagonal, svdvals

def demo_pseudospectrum_explosion() -> None:
    z = 0.7 + 0.0j
    eps = 1e-8
    print("Non-normal Toeplitz vs Hermitian resolvent norm at z=0.7:")
    for N in [10, 20, 40, 60]:
        # 严格上三角 Toeplitz 阵: 全部精确特征值均为 0
        A = np.diag(np.ones(N - 1), 1) + 0.5 * np.diag(np.ones(N - 2), 2)
        res_nn = 1.0 / svdvals(z * np.eye(N) - A)[-1]
        E = np.zeros((N, N))
        E[N - 1, 0] = eps
        max_ev = float(np.max(np.abs(np.linalg.eigvals(A + E))))
        # 对比对称化 Hermite 阵: 预解范数严格等于到谱距离的倒数
        H = 0.5 * (A + A.T)
        dist_H = float(np.min(np.abs(z - np.linalg.eigvalsh(H))))
        res_H = 1.0 / svdvals(z * np.eye(N) - H)[-1]
        print(f"  N={N:2d}: ||R(z,A)||2={res_nn:.2e}, "
              f"max|eig|={max_ev:.4f}; "
              f"Herm ||R||2={res_H:.4f} (1/dist={1.0/dist_H:.4f})")

def demo_schrodinger_evolution() -> None:
    L, M = 8.0, 201
    x = np.linspace(-L, L, M)
    h = x[1] - x[0]
    xi = x[1:-1]
    V = 0.5 * xi ** 2
    main_diag = 1.0 / (h ** 2) + V
    off_diag = np.full(len(xi) - 1, -0.5 / (h ** 2))
    evals, evecs = eigh_tridiagonal(main_diag, off_diag)
    print("1D Harmonic Oscillator lowest 4 E:", np.round(evals[:4], 5))
    # 位移高斯相干态波包: 初始中心 x0 = 1.5
    psi0 = np.exp(-0.5 * (xi - 1.5) ** 2)
    psi0 = psi0 / np.linalg.norm(psi0)
    coeffs = evecs.T @ psi0
    for t in [0.0, 0.5 * np.pi, np.pi, 2.0 * np.pi]:
        psi_t = evecs @ (np.exp(-1j * evals * t) * coeffs)
        prob = float(np.sum(np.abs(psi_t) ** 2))
        x_mean = float(np.real(np.sum(np.conj(psi_t) * xi * psi_t)))
        print(f"  t={t:5.3f}: ||psi||2^2={prob:.15f}, "
              f"<x>={x_mean:+.5f} (exact {1.5 * np.cos(t):+.5f})")

if __name__ == "__main__":
    demo_pseudospectrum_explosion()
    demo_schrodinger_evolution()
```

  **现象解读**：在非正规实验中，尽管 $A_N$ 的谱仅含单点 $\{0\}$，在距原点 $0.7$ 处的预解范数却从 $N=10$ 时的 $3.70\times 10^2$ 增至 $N=40$ 时的 $2.38\times 10^{10}$ 与 $N=60$ 时的 $3.82\times 10^{15}$；仅 $10^{-8}$ 的左下角微扰便使 $N=60$ 的最大特征值模达到 $0.9947$。而 Hermite 对称矩阵 $H_N$ 在所有维数下均满足 $\|R_z(H_N)\|_2 = 1/\operatorname{dist}(z, \sigma(H_N))$ 毫无偏差（警示流体转捩与非正规算子稳定性分析中，伪谱远比特征值关键）。在谐振子实验中，前四能级精确逼近 $0.5, 1.5, 2.5, 3.5$（误差仅 $O(h^2)$），酉演化在各采样时刻将总概率 $\|\psi(t)\|_2^2$ 保持在 $1$ 附近（机器精度），波包质心 $\langle x\rangle$ 在 $t = \pi/2, \pi, 2\pi$ 处精准复现简谐振荡 $0.0040, -1.5000, +1.4999$。

——

> [!NOTE] 知识脉络与跨章联系：Hilbert 空间、指标与谱理论
> - **几何与拓扑接口**：平行四边形法则奠定正交投影与 Riesz 自对偶；Fredholm 指标 $\operatorname{ind}(T) = \dim\ker T - \dim\operatorname{coker} T$ 把无穷维线性算子的可解性亏损提炼为同伦/紧扰动不变量，直供第 18 章参量构造与**卷五第 19 章 Atiyah–Singer 指标定理**。
> - **无界算子的定义域**：对称不等于自伴。定义域边界条件直接决定物理可观测量是否存在实谱，von Neumann 亏指数 $n_\pm$ 给出了所有自伴扩张的完整酉分类。
> - **谱测度与演化统一**：Cayley 变换把无界自伴算子拉回有界酉算子（衔接第 13 章 Gelfand–Naimark 连续函数演算与第 5 章 Riesz–Markov 测度），进而通过 Stone 定理使“自伴哈密顿算子”与“守恒量子时间演化群”彻底等价。

## 本章习题

1. **12.1** **[基础]**
    利用平行四边形法则（式 (12.1)）证明：配备一致范数 $\|\cdot\|_\infty$ 的空间 $C([0,1])$ 以及当 $p \neq 2$ 时的序列空间 $\ell^p(\mathbb{N})$，其范数都**不可能**由任何内积诱导出来。
2. **12.2** **[基础]**
    在 $\ell^2(\mathbb{N})$ 上考察右移位算子 $S(x_1, x_2, \dots) = (0, x_1, x_2, \dots)$ 与左移位算子 $S^*(x_1, x_2, \dots) = (x_2, x_3, \dots)$。精确求出 $S$ 与 $S^*$ 各自的点谱 $\sigma_p$、连续谱 $\sigma_c$ 与剩余谱 $\sigma_r$，并验证对一切正整数 $k$ 均有 $\operatorname{ind}(S^k) = -k$。
3. **12.3** **[进阶]**
    （**紧算子的奇异值 / Schmidt 分解**）设 $K \in \mathcal{K}(H_1, H_2)$ 是任意紧算子，不必假设自伴。对紧自伴正算子 $K^* K \in \mathcal{K}(H_1)$ 应用定理 12.4，证明存在两套至多可数的标准正交族 $\{e_n\}_{n \in I} \subseteq H_1$ 与 $\{f_n\}_{n \in I} \subseteq H_2$，以及单调不增的正奇异值族 $\{s_n\}_{n \in I}$，使得
    
$$
K x = \sum_{n \in I} s_n \langle e_n, x\rangle f_n \qquad (\forall x \in H_1)
$$

    在算子范数意义下收敛；其中当 $K = 0$ 时指标集 $I$ 为空并约定空和为零算子，当 $K$ 为秩 $r$ 的有限秩算子时 $I = \{1, \dots, r\}$，而当 $K$ 为无限秩算子时 $I = \mathbb{N}$ 且 $s_n \to 0$。由此可知每个紧算子都是有限秩算子的范数极限；有限维矩阵 SVD 与最佳低秩逼近 Eckart–Young 定理见卷十第 2 章。
4. **12.4** **[进阶]**
    在 $H = L^2(\mathbb{R})$ 上考察**位置算子** $(Q\psi)(x) = x\psi(x)$，其定义域为 $\mathcal{D}(Q) = \{\psi \in L^2(\mathbb{R}) \mid x\psi \in L^2(\mathbb{R})\}$。
    (a) 证明 $Q$ 是自伴算子，具有纯连续谱 $\sigma(Q) = \sigma_c(Q) = \mathbb{R}$（无特征值），并显式写出其投影值测度 $E(\Delta)$ 与 Stone 酉群 $e^{-itQ}$。
    (b) 借助第 9 章 Plancherel 酉 Fourier 变换 $\widehat{\psi}(\xi) = \int_\mathbb{R} \psi(x) e^{-2\pi i x \xi}\,\mathrm{d} x$，证明动量算子 $P = -i\frac{\mathrm{d}}{\mathrm{d} x}$（定义于一维 Sobolev 空间 $H^1(\mathbb{R})$）酉等价于乘法算子 $2\pi Q$，从而 $P$ 自伴且 $\sigma(P) = \sigma_c(P) = \mathbb{R}$。
5. **12.5** **[挑战]**
    （**Kato–Rellich 定理应用：三维 Schrödinger 算子与氢原子哈密顿量**）在 $H = L^2(\mathbb{R}^3)$ 上考察自由动能算子 $A = -\Delta$，其定义域为 Sobolev 空间 $\mathcal{D}(A) = H^2(\mathbb{R}^3) = \{\psi \in L^2(\mathbb{R}^3) \mid |\xi|^2\widehat{\psi} \in L^2(\mathbb{R}^3)\}$。
    (a) 利用 Plancherel 定理、Fourier 逆转与 Cauchy–Schwarz 不等式，证明：对任意 $\varepsilon > 0$，存在常数 $C_\varepsilon > 0$ 使一切 $\psi \in H^2(\mathbb{R}^3)$ 满足
    
$$
\|\psi\|_{L^\infty(\mathbb{R}^3)} \le \varepsilon\|\Delta\psi\|_{L^2(\mathbb{R}^3)} + C_\varepsilon\|\psi\|_{L^2(\mathbb{R}^3)}
$$

    （提示：借缩放权 $(1 + R|\xi|^2)^{-1} \in L^2(\mathbb{R}^3)$ 控制 $\|\widehat{\psi}\|_{L^1(\mathbb{R}^3)}$ 并令 $R \to 0^+$）。
    (b) 设实势函数 $V \in L^2(\mathbb{R}^3) + L^\infty(\mathbb{R}^3)$（特别包含三维氢原子 Coulomb 势 $V(x) = -Z/|x|$，拆为 $|x| \le 1$ 与 $|x| > 1$ 两段）。结合 (a) 证明乘法算子 $V$ 关于 $-\Delta$ 具有无穷小相对界（对任意 $\varepsilon > 0$ 存在 $b_\varepsilon$ 使 $\|V\psi\|_2 \le \varepsilon\|\Delta\psi\|_2 + b_\varepsilon\|\psi\|_2$），继而调用 Kato–Rellich 定理（定理 12.12）证明 $H = -\Delta + V$ 在 $H^2(\mathbb{R}^3)$ 上自伴且下半有界。
6. **12.6** **[编程]**
    编写 Python 脚本完成以下两项实验：
    (a) 离散化 $(0, 1)$ 上一维 Dirichlet 边值问题 $-u'' = f$ 的紧自伴 Green 积分算子 $(Kf)(x) = \int_0^1 (\min(x,y) - xy)f(y)\,\mathrm{d} y$（采用 $M = 200$ 个中点求积节点），数值求其前 $5$ 个最大特征值并与解析精确值 $\lambda_k = (k\pi)^{-2}$ 对比相对误差；
    (b) 构造 $N = 40$ 维的非正规一维对流扩散有限差分矩阵 $A = -\nu u'' + u'$（$\nu = 0.01$）与对称纯扩散矩阵 $S = -\nu u''$，在复点 $z = 10 + 15i$ 处计算二者的预解范数 $\|(zI - M)^{-1}\|_2$ 与 $1/\operatorname{dist}(z, \sigma(M))$ 之比，定量对比非正规性与自伴性对预解估计的决定性差异。
