# 第 22 章 Connes 非交换几何：谱三元组、循环上同调与 Baum–Connes 鸟瞰

> [!TIP] 用算子代数与 Dirac 算子谱数据重构广义非交换空间
> 卷三第 13 章的 Gelfand–Naimark 定理建立了紧 Hausdorff 空间与交换含幺 $C^*$-代数之间的反等价；第 16、19 章的 Spin/Dirac 算子与 Atiyah–Singer 指标定理则把流形的曲率、示性类与椭圆算子的解析指标耦合在一起。Connes 非交换几何将这套字典推广至**非交换代数**，从而有效处理传统商拓扑完全失效的叶状空间、无理旋转环面、群 $C^*$-代数与有限内空间：
>
> - **谱三元组与重构定理**：以 $(\mathcal{A}, \mathcal{H}, D)$（含幺 $*$-代数表示、Hilbert 空间与具紧预解式的自伴 Dirac 算子）替代“流形配度规”，由 Connes 距离公式 $d_D(\varphi, \psi) = \sup\{|\varphi(a)-\psi(a)| : \|[D, a]\| \le 1\}$ 精准恢复测地距离，无需任何路径概念。
> - **非交换积分与循环上同调**：借助 Dixmier 迹还原 Riemann 体积积分与 Wodzicki 非交换残数；以 $(b, B)$-双复形建立周期循环上同调 $HP^*(\mathcal{A})$（衔接卷四第 6 章），再经 Chern–Connes 配对导出非交换环面 Powers–Rieffel 投射的迹与整值第一 Chern 数。
> - **指标公式、Baum–Connes 与物理接口**：呈现 Connes–Moscovici 局部指标公式、Kasparov $KK$-理论与 Baum–Connes 装配映射（联系 Novikov 高阶符号差与 Kadison–Kaplansky 幂等元猜想），并落脚于 Bellissard 整数量子霍尔效应（TKNN 方程 $qd_r + pc_r = r$）与 Chamseddine–Connes 谱作用量原理。

## 22.1 谱三元组、非交换环面与 Connes 重构定理

### 22.1.1 经典商拓扑的失效与非交换环面

考察二维环面 ${\mathbb{T}}^2 = {\mathbb{R}}^2/{\mathbb{Z}}^2$ 上沿无理斜率 $\theta \in {\mathbb{R}} \setminus {\mathbb{Q}}$ 的 Kronecker 线性叶状流，其在横截圆周 $S^1$ 上诱导无理旋转 $R_\theta(x) = x + \theta \pmod 1$。由于每条轨道在 $S^1$ 中稠密，商空间 $S^1/\langle R_\theta \rangle$ 仅具**平庸拓扑**（非空开集唯有全空间本身），故连续函数代数 $C(S^1/\langle R_\theta \rangle) = {\mathbb{C}}$ 丢失了全部几何信息。

非交换几何以**交叉积 $C^*$-代数**替代退化的商拓扑：即**非交换环面**（无理旋转代数）$A_\theta$，它是由两个酉算子 $U, V$ 满足 Weyl 交换关系生成的泛 $C^*$-代数：

$$
A_\theta \coloneqq C^*\bigl\langle U, V \;\big|\; U^*U = UU^* = V^*V = VV^* = 1,\ VU = e^{2\pi i\theta} UV\bigr\rangle.
$$

> [!IMPORTANT] 命题 22.1（非交换环面的光滑子代数、典范迹与导子）
> 设 $\theta \in {\mathbb{R}}$。定义光滑子代数 $A_\theta^\infty \subset A_\theta$ 为系数快速衰减的 Fourier 级数集合：
>
> $$
> A_\theta^\infty \coloneqq \Bigl\{\,\sum_{m, n \in {\mathbb{Z}}} a_{m, n} U^m V^n \;\Big|\; \sup_{m, n \in {\mathbb{Z}}}(1 + |m| + |n|)^k |a_{m, n}| < \infty,\ \forall k \ge 0\,\Bigr\}.
> $$
>
>   则：
>
> 1. $A_\theta^\infty$ 是 $A_\theta$ 的稠密含幺 $*$-子代数（且在全纯泛函演算下闭合，故 $K_*(A_\theta^\infty) \cong K_*(A_\theta)$）；
> 2. 泛函 $\tau\bigl(\sum_{m, n} a_{m, n} U^m V^n\bigr) \coloneqq a_{0, 0}$ 是 $A_\theta$ 上唯一的忠实规范化迹态（当 $\theta \notin {\mathbb{Q}}$ 时）；
> 3. 由 $\delta_1(U) = 2\pi i U, \delta_1(V) = 0$ 与 $\delta_2(U) = 0, \delta_2(V) = 2\pi i V$ 延拓出的两个线性映射是 $A_\theta^\infty$ 上互相交换的实 $*$-导子（即 $\delta_j(a^*) = \delta_j(a)^*$ 且 $\delta_1\delta_2 = \delta_2\delta_1$），并且均满足不变性 $\tau(\delta_j(a)) = 0$。

**证明.** 由 $VU=e^{2\pi i\theta}UV$，对任意 $m,n\in{\mathbb{Z}}$ 有 $V^nU^m=e^{2\pi i mn\theta}U^mV^n$。将 $(m,n)$ 换成 $(-m,-n)$，得到 $(U^mV^n)^*=V^{-n}U^{-m}=e^{2\pi i mn\theta}U^{-m}V^{-n}$。

  **(1)** 快速衰减空间在离散卷积（带相位因子 $e^{2\pi i n_1 m_2 \theta}$，模长为 $1$）及对合运算下闭合；取 $a_{m,n}$ 为有限和即可见其在 $A_\theta$ 中稠密。在 $\ell^2({\mathbb{Z}}^2)$ 上取表示 $(U\xi)_{p,q} = e^{-2\pi i q\theta}\xi_{p-1,q}$、$(V\xi)_{p,q} = \xi_{p,q-1}$，则 $U^m V^n\delta_{0,0}=e^{-2\pi i mn\theta}\delta_{m,n}$，故 $\{U^m V^n\}$ 在 $A_\theta$ 中线性无关且 $\tau(a) = \langle \delta_{0,0}, a\delta_{0,0}\rangle$ 为态。对环面作用 $(U,V)\mapsto(zU,wV)$，Fourier 系数分部积分与逐项求导表明，光滑元恰为 $A_\theta^\infty$。求逆在可逆元集上光滑，故由预解式的围道积分，光滑元对全纯泛函演算闭合。

  **(2)** 直接计算单一项乘积常数项：$(U^{m_1} V^{n_1})(U^{m_2} V^{n_2}) = e^{2\pi i n_1 m_2\theta} U^{m_1+m_2} V^{n_1+n_2}$，仅当 $m_2 = -m_1,\ n_2 = -n_1$ 时出现 $U^0 V^0$，此时相位因子为 $e^{-2\pi i n_1 m_1 \theta}$，与反序乘积 $(U^{-m_1} V^{-n_1})(U^{m_1} V^{n_1})$ 的相位因子 $e^{2\pi i (-n_1) m_1 \theta} = e^{-2\pi i n_1 m_1 \theta}$ 精确相等，故 $\tau(ab) = \tau(ba)$。此外 $\tau(a^*a) = \sum_{m,n} |a_{m,n}|^2 \ge 0$。在整个 $A_\theta$ 上对环面作用取平均即得 $\tau(a)1$。若正元的平均为零，逐态作用后由非负性和连续性知各点取值均为零，故该正元为零，$\tau$ 忠实。当 $\theta \notin {\mathbb{Q}}$ 时，任意迹 $\sigma$ 对 $(m, n) \ne (0, 0)$ 满足 $\sigma(U^m V^n) = \sigma(V U^m V^{n-1}) = e^{2\pi i m\theta}\sigma(U^m V^n)$（若 $m \ne 0$ 则 $e^{2\pi i m\theta} \ne 1$ 迫使 $\sigma(U^m V^n) = 0$；若 $m = 0, n \ne 0$ 则用 $U$ 换位同样得 $0$），故 $\tau$ 唯一。

  **(3)** 显式作用为 $\delta_1\bigl(\sum a_{m,n} U^m V^n\bigr) = \sum 2\pi i m a_{m,n} U^m V^n$ 与 $\delta_2\bigl(\sum a_{m,n} U^m V^n\bigr) = \sum 2\pi i n a_{m,n} U^m V^n$（对偶于规范环面作用 $\alpha_{t_1, t_2}(U) = e^{2\pi i t_1} U, \alpha_{t_1, t_2}(V) = e^{2\pi i t_2} V$ 的无穷小生成元，故必为互相交换的 $*$-导子）。常数项 $m = n = 0$ 处系数被乘以 $0$，立得 $\tau(\delta_j(a)) = 0$。 $\blacksquare$

（当 $\theta = 0$ 时 $A_0 \cong C({\mathbb{T}}^2)$，$\delta_1 = \partial_x, \delta_2 = \partial_y$ 恰还原圆环坐标导数；当 $\theta \notin {\mathbb{Q}}$ 时 $A_\theta$ 为单 $C^*$-代数，且 Rieffel 证明 $A_\theta$ 与 $A_{\theta'}$ Morita 等价当且仅当 $\theta' = \frac{a\theta+b}{c\theta+d}$ 对某 $\left(\begin{smallmatrix} a & b \\ c & d \end{smallmatrix}\right) \in \mathrm{GL}_2({\mathbb{Z}})$ 成立，精确刻画了 Kronecker 叶状空间的横截等价。）

### 22.1.2 谱三元组公理与 Connes 重构/距离定理

> [!NOTE] 定义 22.2（谱三元组）
> 一个**谱三元组**（spectral triple）$(\mathcal{A}, \mathcal{H}, D)$ 由以下三件数据组成：
>
> 1. 一个复含幺 $*$-代数 $\mathcal{A}$，经忠实 $*$-表示映入复 Hilbert 空间 $\mathcal{H}$ 上的有界算子代数 $\mathcal{B}(\mathcal{H})$；
> 2. $\mathcal{H}$ 上一个自伴（通常无界）算子 $D$，具有**紧预解式**（$(1 + D^2)^{-1/2}$ 为紧算子，即 $D$ 的谱由有限重离散实特征值组成，每个有界区间内只有有限个）；
> 3. **有界换位子条件**：对每个 $a \in \mathcal{A}$，$a$ 保持 $\mathrm{Dom}(D)$ 且换位子 $[D, a] \coloneqq Da - aD$ 延拓为 $\mathcal{H}$ 上的有界算子。
>
>   若 $\mathcal{H}$ 配备自伴分次算子 $\gamma$（$\gamma^2 = 1$）满足 $\gamma a = a\gamma$（$\forall a \in \mathcal{A}$）且 $\gamma D = -D\gamma$，则称**偶谱三元组**（否则称**奇谱三元组**）；若还存在反酉实结构 $J : \mathcal{H} \to \mathcal{H}$（满足 $J^2 = \varepsilon,\ JD = \varepsilon' DJ,\ J\gamma = \varepsilon'' \gamma J$，符号 $(\varepsilon, \varepsilon', \varepsilon'') \in \{\pm 1\}^3$ 由模 $8$ KO-维数决定）且满足**零阶条件** $[a, Jb^*J^{-1}] = 0$ 与**一阶条件** $[[D, a], Jb^*J^{-1}] = 0$，则称**实谱三元组**。

经典原型是闭 $\mathrm{Spin}^c$ Riemann 流形 $(M, g)$ 上的**典范谱三元组** $\bigl(C^\infty(M),\, L^2(M, \mathcal{S}),\, D\bigr)$，其中 $D$ 为第 16.3 节构造的 Dirac 算子（按本卷 Clifford 约定 $v\cdot w + w\cdot v = -2g(v, w)$）。

> [!IMPORTANT] 引理 22.3（Dirac 算子换位子与梯度范数）
> 在闭 $\mathrm{Spin}^c$ Riemann 流形 $(M, g)$ 的典范谱三元组上，对任意光滑函数 $f \in C^\infty(M)$ 有 $[D, f] = c(\mathrm{d} f)$（即由 $\operatorname{grad} f$ 诱导的 Clifford 乘法）。特别地，对一切实值函数 $f \in C^\infty(M, {\mathbb{R}})$ 恒有
>
> $$
> \|[D, f]\|_{\mathrm{op}} = \|\mathrm{d} f\|_\infty = \sup_{x \in M} |\mathrm{d} f(x)|_g = \operatorname{Lip}(f).
> $$

**证明.** 任取局部标准正交标架 $\{e_j\}_{j=1}^d$，写 $D = \sum_{j=1}^d c(e_j)\nabla^{\mathcal{S}}_{e_j}$。对光滑旋量 $\psi \in \Gamma(\mathcal{S})$ 使用 Leibniz 律：
  
$$
[D, f]\psi = \sum_{j=1}^d c(e_j)\bigl((e_j f)\psi + f\nabla^{\mathcal{S}}_{e_j}\psi\bigr) - f\sum_{j=1}^d c(e_j)\nabla^{\mathcal{S}}_{e_j}\psi
    = \sum_{j=1}^d (e_j f) c(e_j)\psi = c(\operatorname{grad} f)\psi = c(\mathrm{d} f)\psi.
$$

  当 $f$ 为实值时，Clifford 乘法反自伴（$c(v)^* = -c(v)$）且 $c(v)^2 = -|v|_g^2 \mathrm{id}$，从而逐点有
  
$$
c(\mathrm{d} f)^* c(\mathrm{d} f) = -c(\mathrm{d} f)^2 = |\mathrm{d} f(x)|_g^2\,\mathrm{id}_{\mathcal{S}_x}.
$$

  于是 $\|[D, f]\psi\|_{L^2}^2 = \int_M |\mathrm{d} f(x)|_g^2 |\psi(x)|^2\,\mathrm{d}\operatorname{Vol}_g \le \|\mathrm{d} f\|_\infty^2 \|\psi\|_{L^2}^2$；反之取支集收缩于 $|\mathrm{d} f|_g$ 极大点邻域的单位 $L^2$-旋量序列即逼近上确界，故 $\|[D, f]\|_{\mathrm{op}} = \|\mathrm{d} f\|_\infty$。 $\blacksquare$

> [!IMPORTANT] 定理 22.4（Connes 距离公式与重构定理）
> 1. **Connes 测度距离**：在任意谱三元组 $(\mathcal{A}, \mathcal{H}, D)$ 的状态空间 $\mathcal{S}(\mathcal{A})$（正、规范化线性泛函 $\varphi : \mathcal{A} \to {\mathbb{C}}$）上，定义 **Connes 距离**
>
> $$
> d_D(\varphi, \psi) \coloneqq \sup\bigl\{\,|\varphi(a) - \psi(a)| \;\big|\; a \in \mathcal{A},\ \|[D, a]\|_{\mathrm{op}} \le 1\,\bigr\}.
> $$
>
>     在闭连通 $\mathrm{Spin}^c$ Riemann 流形的典范谱三元组上，对任意两点 $x, y \in M$ 的赋值纯态 $\operatorname{ev}_x, \operatorname{ev}_y$，恒有 $d_D(\operatorname{ev}_x, \operatorname{ev}_y) = d_g(x, y)$（精确复原 Riemann 测地距离）。
> 2. **Connes 重构定理**（要点）：交换谱三元组 $(\mathcal{A},\mathcal{H},D)$ 满足 Connes 的维数 $p$、一阶条件 $[[D,a],b]=0$、强正则性、定向性（反对称 Hochschild 循环）、有限性与绝对连续性公理时，可重构紧光滑定向流形 $M$，使 $\mathcal{A}\cong C^\infty(M)$。在偶数维，若 $\mathcal{A}''$ 在 $\mathcal{H}$ 上的表示重数为 $2^{p/2}$，则进一步得到 Riemann $\mathrm{Spin}^c$ 结构，$D$ 为旋量丛上的 Dirac 型算子。

**(1) 的完整证明.** 先证 $d_D(\operatorname{ev}_x, \operatorname{ev}_y) \le d_g(x, y)$。取任意 $f \in C^\infty(M, {\mathbb{C}})$ 满足 $\|[D, f]\|_{\mathrm{op}} \le 1$。选相位 $e^{i\theta}$ 使 $|f(x) - f(y)| = e^{-i\theta}(f(x) - f(y))$，并置实值函数 $h \coloneqq \operatorname{Re}(e^{-i\theta} f) = \frac{1}{2}(e^{-i\theta} f + e^{i\theta}\bar f) \in C^\infty(M, {\mathbb{R}})$。因 $D$ 自伴，有 $[D, \bar f] = -[D, f]^*$，从而 $\|[D, h]\|_{\mathrm{op}} \le \frac{1}{2}(\|[D, f]\|_{\mathrm{op}} + \|[D, \bar f]\|_{\mathrm{op}}) = \|[D, f]\|_{\mathrm{op}} \le 1$。由引理 22.3 得 $\|\mathrm{d} h\|_\infty \le 1$，故对任意连接 $x, y$ 的分段光滑曲线 $\gamma : [0, 1] \to M$ 有
  
$$
|f(x) - f(y)| = h(x) - h(y) = \left|\int_0^1 \mathrm{d} h(\dot\gamma(t))\,\mathrm{d} t\right| \le \int_0^1 |\dot\gamma(t)|_g\,\mathrm{d} t = \operatorname{Length}(\gamma).
$$

  对全部曲线取下确界再对 $f$ 取上确界，得 $d_D(\operatorname{ev}_x, \operatorname{ev}_y) \le d_g(x, y)$。

  反之固定 $x \in M$，考察全局 $1$-Lipschitz 距离函数 $r_x(y) \coloneqq d_g(x, y)$（可能在割迹处不可微）。借助测地核平滑逼近可得光滑实函数族 $f_\varepsilon \in C^\infty(M, {\mathbb{R}})$ 满足 $\|\mathrm{d} f_\varepsilon\|_\infty \le 1$ 且 $\|f_\varepsilon - r_x\|_\infty \to 0$（$\varepsilon \to 0^+$）。由引理 22.3 知 $\|[D, f_\varepsilon]\|_{\mathrm{op}} \le 1$，故
  
$$
d_D(\operatorname{ev}_x, \operatorname{ev}_y) \ge |f_\varepsilon(x) - f_\varepsilon(y)| \xrightarrow{\ \varepsilon \to 0^+\ } |r_x(x) - r_x(y)| = d_g(x, y).
$$

  两相夹逼即证 $d_D(\operatorname{ev}_x, \operatorname{ev}_y) = d_g(x, y)$。 $\blacksquare$

#### 例 22.5（有限两点空间与 Higgs 场质量）

  取最简单的非连通有限偶谱三元组：$\mathcal{A} = {\mathbb{C}} \oplus {\mathbb{C}}$ 借对角表示 $a = \operatorname{diag}(a_1, a_2)$ 作用于 $\mathcal{H} = {\mathbb{C}}^2$，分次 $\gamma = \operatorname{diag}(1, -1)$，Dirac 算子取 $D = \left(\begin{smallmatrix} 0 & m \\ \bar m & 0 \end{smallmatrix}\right)$（$m \in {\mathbb{C}}^\times$，满足 $\gamma D = -D\gamma$）。计算换位子：
  
$$
\begin{aligned}
      [D, a] &= \begin{pmatrix} 0 & m(a_2 - a_1) \\ -\bar m(a_2 - a_1) & 0 \end{pmatrix} \\
      \implies [D, a]^*[D, a] &= |m|^2 |a_1 - a_2|^2 I_2
      \implies \|[D, a]\|_{\mathrm{op}} = |m|\,|a_1 - a_2|.
    \end{aligned}
$$

  故两纯态 $\varphi_1(a) = a_1, \varphi_2(a) = a_2$ 的 Connes 距离恰好为 $d_D(\varphi_1, \varphi_2) = \frac{1}{|m|}$（由 $a = \operatorname{diag}(0, 1/|m|)$ 达到）。这表明非零距离无需路径连通性。

#### 例 22.6（圆周 $S^1$ 上的典范奇谱三元组）

  取 $\mathcal{A} = C^\infty(S^1)$（$S^1 = {\mathbb{R}}/2\pi{\mathbb{Z}}$），$\mathcal{H} = L^2(S^1)$ 与 $D = -i\frac{\mathrm{d}}{\mathrm{d}\theta}$。在 Fourier 基 $\{e^{in\theta}\}_{n\in{\mathbb{Z}}}$ 下 $D e^{in\theta} = n e^{in\theta}$，故 $(1 + D^2)^{-1/2}$ 的奇异值为 $(1 + n^2)^{-1/2} \to 0$（紧算子，且 $|D|^{-1} \in \mathcal{L}^{1,\infty}$ 为 $1$-可和）。因 $[D, f] = -if'$，有 $\|[D, f]\|_{\mathrm{op}} = \|f'\|_\infty$，Connes 距离精准复原较短弧长距离 $d_{S^1}(\theta_1, \theta_2) = \min_{k\in{\mathbb{Z}}}|\theta_1 - \theta_2 + 2\pi k|$（详见习题 22.1）。

## 22.2 非交换积分、Dixmier 迹与循环上同调

### 22.2.1 Dixmier 迹、Wodzicki 残数与 Weyl 律

对紧算子 $T \in \mathcal{K}(\mathcal{H})$，记其降序奇异值（$(T^*T)^{1/2}$ 的特征值，计重数）为 $\mu_0(T) \ge \mu_1(T) \ge \cdots \ge 0$。定义弱迹类理想

$$
\mathcal{L}^{1, \infty}(\mathcal{H}) \coloneqq \Bigl\{\,T \in \mathcal{K}(\mathcal{H}) \;\Big|\; \sup_{N \ge 2} \frac{1}{\log N}\sum_{k=0}^{N-1} \mu_k(T) < \infty\,\Bigr\}
$$

（特别地，$\mu_k(T) = O(k^{-1})$ 的一切紧算子均落入 $\mathcal{L}^{1,\infty}(\mathcal{H})$）。选取平移不变且在正界序列上满足 $\omega(c_1, c_1, c_2, c_2, \dots) = \omega(c_1, c_2, \dots)$ 的广义 Banach 极限 $\omega \in \ell^\infty({\mathbb{N}})^*$，对正算子 $T \in \mathcal{L}^{1, \infty}_+$ 定义 **Dixmier 迹**

$$
\operatorname{Tr}_\omega(T) \coloneqq \lim_\omega \frac{1}{\log N}\sum_{k=0}^{N-1} \mu_k(T),
$$

并按线性延拓至整个 $\mathcal{L}^{1,\infty}(\mathcal{H})$（正部/负部/虚部拆分）。

> [!IMPORTANT] 命题 22.7（Dixmier 迹的迹性与杀死迹类理想）
> Dixmier 迹 $\operatorname{Tr}_\omega : \mathcal{L}^{1, \infty}(\mathcal{H}) \to {\mathbb{C}}$ 满足：
>
> 1. **线性与酉/算子迹性**：$\operatorname{Tr}_\omega(ST) = \operatorname{Tr}_\omega(TS)$（对一切 $S \in \mathcal{B}(\mathcal{H}),\ T \in \mathcal{L}^{1,\infty}(\mathcal{H})$）；
> 2. **杀死迹类算子**：对一切迹类算子 $T \in \mathcal{L}^1(\mathcal{H})$，均有 $\operatorname{Tr}_\omega(T) = 0$。

**证明.** 令 $\sigma_N(T) \coloneqq \sum_{k=0}^{N-1} \mu_k(T)$ 为 Ky Fan 范数。对任意正算子 $T_1, T_2 \in \mathcal{L}^{1,\infty}_+$，由 Ky Fan 极大不等式得 $\sigma_N(T_1 + T_2) \le \sigma_N(T_1) + \sigma_N(T_2)$ 且 $\sigma_N(T_1) + \sigma_N(T_2) \le \sigma_{2N}(T_1 + T_2)$。两边除以 $\log N$，因 $\frac{\log(2N)}{\log N} \to 1$ ，而 $x_N=\sigma_N/\log N$ 满足 $x_{N+1}-x_N\to0$，将 $(x_{2N})$ 每项重复两次所得序列与 $(x_N)$ 之差趋于零。故由伸缩不变性得  $\omega(\sigma_{2N}/\log N) = \omega(\sigma_N/\log N)$，夹逼立得 $\operatorname{Tr}_\omega(T_1 + T_2) = \operatorname{Tr}_\omega(T_1) + \operatorname{Tr}_\omega(T_2)$。因 $\mathcal{L}^{1,\infty}$ 由其正锥张成且每个有界算子 $S$ 为四个酉算子的线性组合，对酉算子 $U$ 有 $\mu_k(UTU^*) = \mu_k(T)$，故 $\operatorname{Tr}_\omega(UT) = \operatorname{Tr}_\omega(TU)$，即证 (1)。对于 (2)，若 $T \in \mathcal{L}^1$ 则 $\sigma_N(|T|) \le \sum_{k=0}^\infty \mu_k(T) = \|T\|_1 < \infty$，从而 $0 \le \frac{\sigma_N(|T|)}{\log N} \le \frac{\|T\|_1}{\log N} \to 0$，故 $\operatorname{Tr}_\omega(T) = 0$。 $\blacksquare$

若谱三元组 $(\mathcal{A}, \mathcal{H}, D)$ 是 **$d$-可和的**（即 $(1 + D^2)^{-d/2} \in \mathcal{L}^{1,\infty}(\mathcal{H})$），定义非交换积分 $-\!\!\!\int a\,|D|^{-d} \coloneqq \operatorname{Tr}_\omega(a\,|D|^{-d})$（此处 $|D|^{-d}$ 约定在 $\ker D$ 上置零）。在闭 $d$ 维 $\mathrm{Spin}^c$ 流形 $(M, g)$ 上，由 Weyl 特征值渐近律（第 17 章）与 Connes 迹定理，该值不依赖于 $\omega$（称为可测算子），等于 Wodzicki 非交换残数的 $1/d$并复原 Riemann 体积积分：

$$
-\!\!\!\int a\,|D|^{-d} = \operatorname{Tr}_\omega\bigl(a\,|D|^{-d}\bigr) = \frac{\operatorname{rank}(\mathcal{S})\,\Omega_{d-1}}{d(2\pi)^d} \int_M a\,\mathrm{d}\operatorname{Vol}_g \qquad (\forall a \in C^\infty(M)),
$$

其中 $\Omega_{d-1} = \operatorname{Vol}(S^{d-1})$（例如 $d = 1$ 的 $S^1$ 上，$\mu_k(|D|^{-1}) \sim \frac{2}{k}$，$\operatorname{Tr}_\omega(|D|^{-1}) = 2 = \frac{1}{\pi}\int_0^{2\pi}\mathrm{d}\theta$）。

### 22.2.2 $(b, B)$-双复形、周期循环上同调与 Chern–Connes 配对

回调卷四第 6.2 节的 Hochschild 上同调与循环同调。设 $\mathcal{A}$ 为含幺 ${\mathbb{C}}$-代数，记 $n$-上链空间 $C^n(\mathcal{A}) \coloneqq \operatorname{Hom}_{\mathbb{C}}(\mathcal{A}^{\otimes(n+1)}, {\mathbb{C}})$（视作 $(n+1)$-多重线性泛函）。相应的 Hochschild 上同调记为 $HH^n(\mathcal A)=HH^n(\mathcal A,\mathcal A^*)$，系数为对偶双模。在 $C^*(\mathcal{A})$ 上引入如下基本算子：

- **Hochschild 上边界** $b : C^n \to C^{n+1}$ 与无回绕部分 $b' : C^n \to C^{n+1}$：
  
$$
\begin{aligned}
      (b'\varphi)(a_0, \dots, a_{n+1}) &\coloneqq \sum_{j=0}^n (-1)^j \varphi(a_0, \dots, a_j a_{j+1}, \dots, a_{n+1}), \\
      (b\varphi)(a_0, \dots, a_{n+1}) &\coloneqq (b'\varphi)(a_0, \dots, a_{n+1}) + (-1)^{n+1}\varphi(a_{n+1}a_0, a_1, \dots, a_n);
    \end{aligned}
$$
- **循环移位** $\lambda : C^n \to C^n$、**循环平均** $N : C^n \to C^n$ 与**退化算子** $s : C^n \to C^{n-1}$：
  
$$
\begin{aligned}
      (\lambda\varphi)(a_0, \dots, a_n) &\coloneqq (-1)^n\varphi(a_n, a_0, \dots, a_{n-1}), \qquad N \coloneqq \sum_{j=0}^n \lambda^j, \\
      (s\varphi)(a_0, \dots, a_{n-1}) &\coloneqq \varphi(1, a_0, \dots, a_{n-1});
    \end{aligned}
$$
- **Connes 上边界算子** $B : C^n \to C^{n-1}$（对链上 $B = (1 - t) s N$ 取对偶）：
  
$$
B \coloneqq N s (1 - \lambda)
$$

  （在归一化上链子复形 $\overline{C}^n(\mathcal{A}) \coloneqq \{\varphi \in C^n \mid \exists j \ge 1,\ a_j = 1 \implies \varphi(a_0, \dots, a_n) = 0\}$ 上，因 $(s\lambda\varphi)(a_0, \dots, a_{n-1}) = (-1)^n\varphi(a_{n-1}, 1, a_0, \dots, a_{n-2}) = 0$，故简化为 $B = Ns$，即 $(B\varphi)(a_0, \dots, a_{n-1}) = \sum_{j=0}^{n-1} (-1)^{(n-1)j}\varphi(1, a_j, \dots, a_{n-1}, a_0, \dots, a_{j-1})$）。

> [!IMPORTANT] 命题 22.8（Connes $(b, B)$-双复形恒等式与周期循环上同调）
> 在 $C^*(\mathcal{A})$ 上恒有三条基本反交换关系：
>
> $$
> b^2 = 0, \qquad B^2 = 0, \qquad bB + Bb = 0.
> $$
>
>   因而第一象限双复形 $B^{p, q} \coloneqq C^{q - p}(\mathcal{A})$（$q \ge p \ge 0$，竖向微分 $b : B^{p, q} \to B^{p, q+1}$、横向微分 $B : B^{p, q} \to B^{p+1, q}$）的总上同调定义为**循环上同调** $HC^n(\mathcal{A})$，并产生 **Connes SBI 长正合列**：
>
> $$
> \cdots \longrightarrow HC^n(\mathcal{A}) \xrightarrow{\ I\ } HH^n(\mathcal{A}) \xrightarrow{\ B\ } HC^{n-1}(\mathcal{A}) \xrightarrow{\ S\ } HC^{n+1}(\mathcal{A}) \xrightarrow{\ I\ } HH^{n+1}(\mathcal{A}) \longrightarrow \cdots.
> $$
>
>   沿周期算子 $S$（双复形向右上平移 $(1, 1)$）取直极限即得 ${\mathbb{Z}}/2$-分次的**周期循环上同调** $HP^{\mathrm{ev}}(\mathcal{A}) \coloneqq \varinjlim_k HC^{2k}(\mathcal{A})$ 与 $HP^{\mathrm{odd}}(\mathcal{A}) \coloneqq \varinjlim_k HC^{2k+1}(\mathcal{A})$。

**证明.** 首先 $b^2 = 0$ 由代数乘法结合律的单纯恒等式直接给出；此外注意在 $C^k$ 上 $\lambda^{k+1} = (-1)^{k(k+1)}\mathrm{id} = \mathrm{id}$，故 $N(1 - \lambda) = (1 - \lambda)N = 1 - \lambda^{k+1} = 0$。立即得
  
$$
B^2 = N s (1 - \lambda) N s (1 - \lambda) = 0.
$$

  展开 $sb'\varphi$，首项为 $\varphi$，其余各项之和为 $-b's\varphi$，故 $b's+sb'=\mathrm{id}$。将首尾相乘项作循环重排，又得 $bN=Nb'$ 与 $(1-\lambda)b=b'(1-\lambda)$。合并即得
  
$$
bB + Bb = b N s (1 - \lambda) + N s (1 - \lambda) b = N(b's + sb')(1 - \lambda) = N(1 - \lambda) = 0.
$$

  记 $T^\bullet=\mathrm{Tot}(B^{\bullet,\bullet})$。向右上平移 $(1,1)$ 将 $T^{\bullet-2}$ 同构地映到 $p\ge 1$ 的子复形，商复形恰为第一列 $(C^\bullet,b)$。短正合列 $0\to T^{\bullet-2}\xrightarrow{S}T^\bullet\xrightarrow{I}(C^\bullet,b)\to 0$ 的连接同态由横向微分 $B$ 诱导，所得长正合列即 SBI 序列。 $\blacksquare$

（对紧光滑流形 $M$，取连续多重线性泛函作上链，Connes 定理给出 $HP^i(C^\infty(M))\cong\bigoplus_{k\equiv i\bmod 2}H_k^{\mathrm{dR}}(M;{\mathbb{C}})$。右边是流的 de Rham 同调，即相应 de Rham 上同调的对偶。）

> [!IMPORTANT] 定理 22.9（Chern–Connes 配对与 Powers–Rieffel 投射）
> 1. **Chern–Connes 配对的同伦不变性**。设 $\tau$ 是含幺 Fréchet $*$-代数 $\mathcal{A}$ 上的连续循环 $2m$-上闭链，即 $b\tau=0$ 且 $\lambda\tau=\tau$。对投射矩阵 $e\in M_N(\mathcal{A})$（$e^2=e=e^*$），定义
>
> $$
> \langle [e],\, [\tau] \rangle \coloneqq \frac{1}{m!}\,(\tau \# \operatorname{tr})(e, e, \dots, e) \qquad (\text{共 } 2m + 1 \text{ 个 } e),
> $$
>
>     其中 $(\tau \# \operatorname{tr})(a_0 \otimes M_0, \dots, a_{2m} \otimes M_{2m}) \coloneqq \tau(a_0, \dots, a_{2m})\operatorname{tr}(M_0 \cdots M_{2m})$。该数沿光滑投射路径保持不变，对分块直和可加，因而给出 $K_0(\mathcal{A})$ 与 $HC^{2m}(\mathcal{A})$ 的配对。这里 $K_0$ 取投射的稳定光滑同伦模型，$HC$ 取连续上链。
> 2. **非交换环面 $A_\theta$ 上的偶 $2$-循环上闭链与 Powers–Rieffel 投射**：由命题 22.1 的迹态 $\tau$ 与导子 $(\delta_1, \delta_2)$ 构造
>
> $$
> \tau_2(a_0, a_1, a_2) \coloneqq \frac{1}{2\pi i}\,\tau\bigl(a_0(\delta_1 a_1\,\delta_2 a_2 - \delta_2 a_1\,\delta_1 a_2)\bigr).
> $$
>
>     则 $\tau_2$ 为偶循环 $2$-上闭链（$b\tau_2 = 0$ 且 $\lambda\tau_2 = \tau_2$）。进一步，对 $0 < \theta < \frac{1}{2}$ 与 $0 < \varepsilon < \min(\theta, 1 - \theta)$，取实值光滑 $1$-周期函数 $f, g \in C^\infty({\mathbb{R}}/{\mathbb{Z}})$ 满足：$f = 1$ 于 $[\varepsilon, \theta]$、$f = 0$ 于 $[\theta + \varepsilon, 1]$、$f(x) = 1 - f(x - \theta)$ 于 $[\theta, \theta + \varepsilon]$，以及 $g(x) = \sqrt{f(x) - f(x)^2}\cdot\mathbf{1}_{[0, \varepsilon]}(x)$。置
>
> $$
> e \coloneqq f(U) + g(U) V + V^* g(U) \;\in\; A_\theta^\infty.
> $$
>
>     则 $e = e^* = e^2$ 是非平凡投射，其典范迹为 $\tau(e) = \int_0^1 f(x)\,\mathrm{d} x = \theta$，而 Chern–Connes 配对恒为整数：
>
> $$
> \langle [e],\, [\tau_2] \rangle = \tau_2(e, e, e) = \frac{1}{2\pi i}\,\tau\bigl(e[\delta_1(e), \delta_2(e)]\bigr) = 1.
> $$

**证明.** **(1) 同伦不变性**（写 $\tau$ 代 $\tau \# \operatorname{tr}$）。设 $e_t$ 为光滑投射路径。对 $e_t^2 = e_t$ 求导得 $\dot e = \dot e e + e \dot e$，故 $e\dot e e = 0$；令 $X \coloneqq \dot e e - e \dot e$，即验证 $[X, e] = \dot e e^2 - e\dot e e - e\dot e e + e^2\dot e = \dot e$。由循环不变性 $\lambda\tau = \tau$ 得
  
$$
\frac{\mathrm{d}}{\mathrm{d} t}\tau(e, \dots, e) = (2m + 1)\,\tau(\dot e, e, \dots, e) = (2m + 1)\bigl(\tau(Xe, e, \dots, e) - \tau(eX, e, \dots, e)\bigr).
$$

  在 $b\tau(X, e, e, \dots, e) = 0$（共 $2m + 2$ 项）中，中间 $2m$ 项因 $e^2 = e$ 而交替相消（$\sum_{j=1}^{2m}(-1)^j = 0$），仅余 $\tau(Xe, e, \dots, e) - \tau(eX, e, \dots, e) = 0$，故 $\frac{\mathrm{d}}{\mathrm{d} t}\tau(e_t, \dots, e_t) = 0$。分块直和的可加性由矩阵迹的可加性得到。若 $\tau=b\psi$ 是循环上边缘，则由 $e^2=e$ 与 $\psi$ 的奇次循环反对称性，

$$
(b\psi)(e,\ldots,e)=\psi(e,\ldots,e)=-\psi(e,\ldots,e)=0.
$$

  因此配对只依赖于固定次数的循环上同调类。

  为与周期算子 $S$ 相容，在 $M_N(\mathcal{A})$ 的归一化链复形中取投射的 Chern 特征

$$
c_0=e,\qquad
    c_{2k}=(-1)^k\frac{(2k)!}{k!}
    \left(e-\frac12 I_N\right)\otimes e^{\otimes 2k}\quad(k\ge1).
$$

  由 $e^2=e$ 直接算得 $b c_{2k}=-B c_{2k-2}$，故用各分量与总上闭链逐项配对再求和，与周期平移 $S$ 相容。对归一化循环 $2m$-上闭链 $\tau$，取唯一非零分量为 $(-1)^m(\tau\#\operatorname{tr})/(2m)!$ 的总上闭链，即得 (1) 的公式。

  **(2) $\tau_2$ 为循环 $2$-上闭链**。利用 $\tau\circ\delta_j = 0$ 与 $\delta_1\delta_2 = \delta_2\delta_1$：
  
$$
\tau\bigl(a_0(\delta_1 a_1\delta_2 a_2 - \delta_2 a_1\delta_1 a_2)\bigr)
    = -\tau\bigl((\delta_1 a_0)a_1\delta_2 a_2 - (\delta_2 a_0)a_1\delta_1 a_2\bigr)
    = \tau\bigl(a_1(\delta_1 a_2\delta_2 a_0 - \delta_2 a_2\delta_1 a_0)\bigr),
$$

  即 $\tau_2(a_0, a_1, a_2) = \tau_2(a_1, a_2, a_0) = (\lambda\tau_2)(a_0, a_1, a_2)$（因 $(-1)^2 = +1$）。对于 $b\tau_2(a_0, a_1, a_2, a_3)$，按 Leibniz 律展开 $\delta_j(a_0 a_1)$、$\delta_j(a_1 a_2)$、$\delta_j(a_2 a_3)$ 并对末项 $-\tau(a_3 a_0(\cdots))$ 使用迹循环性移至末尾 $-\tau(a_0(\cdots)a_3)$，四组交叉项两两反号相消，故 $b\tau_2 = 0$。关于 $e^* = e = e^2$、$\tau(e) = \theta$ 及 $\langle [e], [\tau_2]\rangle = 6\int_0^\varepsilon g(x)^2 f'(x)\,\mathrm{d} x = 1$ 的完整计算见习题 22.4 与习题 22.5。 $\blacksquare$

（由 Pimsner–Voiculescu 六项正合列，$K_0(A_\theta) \cong {\mathbb{Z}}^2$ 由 $[1]$ 与 $[e]$ 自由生成，典范迹的像为 $\tau_*(K_0(A_\theta)) = {\mathbb{Z}} + \theta{\mathbb{Z}}$；这立刻推出当 $\theta \notin {\mathbb{Q}}$ 时 $A_\theta \ncong C({\mathbb{T}}^2)$，因为后者的迹像仅为 ${\mathbb{Z}}$。）

## 22.3 局部指标公式、$KK$-理论、Baum–Connes 与物理接口

### 22.3.1 Connes–Moscovici 局部指标公式

给定正则谱三元组 $(\mathcal{A}, \mathcal{H}, D)$（即 $a, [D, a] \in \bigcap_{k \ge 0}\mathrm{Dom}(\delta^k)$，$\delta(T) = [|D|, T]$），记由全部 $\delta^k(a), \delta^k([D, a])$ 生成的算子代数为 $\mathcal{B}$。设三元组为 $p$-可和，以下 zeta 函数均可亚纯延拓。定义其**维数谱**（dimension spectrum）$\Sigma \subset {\mathbb{C}}$ 为所有谱 zeta 函数 $\zeta_b(z) \coloneqq \operatorname{Tr}(b\,|D|^{-z})$（$\operatorname{Re} z > p, b \in \mathcal{B}$）的亚纯延拓极点集合（经典 $d$ 维流形的Dirac 三元组的极点至多为单极点，包含于 $\{d-j:j\in{\mathbb{Z}}_{\ge0}\}$；某些分形三元组还会出现非实极点）。

> [!IMPORTANT] 定理 22.10（Connes–Moscovici 局部指标定理（陈述））
> 设 $(\mathcal{A}, \mathcal{H}, D)$ 为有限可和且满足正则性与离散单极点维数谱 $\Sigma$ 的谱三元组。置 $T^{(j)} \coloneqq \nabla^j(T)$，其中 $\nabla(T) \coloneqq D^2 T - T D^2$，并记非交换留数迹为 $\mathcal{R}(P) \coloneqq \operatorname{Res}_{z=0}\operatorname{Tr}(P\,|D|^{-z})$。则：
>
> 1. **奇情形**（与 $K_1(\mathcal{A})$ 配对）：以下仅含有限个非零项的分量 $(\varphi_n)_{n=1,3,\dots}$ 构成 $(b, B)$-双复形中的奇上闭链，其与 $K_1(\mathcal{A})$ 的配对等于压缩算子 $PuP:P\mathcal H^N\to P\mathcal H^N$ 的 Fredholm 指标，其中 $u\in M_N(\mathcal A)$ 为酉元，$P=\mathbf1_{[0,\infty)}(D)\otimes I_N$：
>
> $$
> \varphi_n(a_0, \dots, a_n) = \sum_{k} c_{n, k}\,\mathcal{R}\bigl(a_0 [D, a_1]^{(k_1)} \cdots [D, a_n]^{(k_n)} |D|^{-n - 2|k|}\bigr),
> $$
>
>     其中多重指标 $k = (k_1, \dots, k_n) \in {\mathbb{Z}}_{\ge 0}^n$，$|k| = \sum k_j$，显式常数为
>
> $$
> c_{n, k} = (-1)^{|k|}\sqrt{2i}\,\bigl(k_1!\cdots k_n!\bigr)^{-1}\bigl((k_1+1)\cdots(k_1+\cdots+k_n+n)\bigr)^{-1}\,\Gamma\!\left(|k| + \tfrac{n}{2}\right).
> $$
> 2. **偶情形**（带 ${\mathbb{Z}}/2$-分次 $\gamma$，与 $K_0(\mathcal{A})$ 配对）：对任意投射 $e \in M_N(\mathcal{A})$，Fredholm 压缩算子 $D_e^+ \coloneqq e(D^+ \otimes I_N)e : e\mathcal{H}_+^N \to e\mathcal{H}_-^N$ 的解析指标等于偶上闭链 $(\varphi_{2m})_{m \ge 0}$ 与 $[e]$ 的配对：$\varphi_{2m}$（$m \ge 1$）具有插入 $\gamma$ 的同型留数表达式（权重含 $\Gamma(|k| + m)$），而零次分量 $\varphi_0(a_0) = \operatorname{Res}_{z=0}\bigl(z^{-1}\operatorname{Tr}(\gamma a_0 |D|^{-2z})\bigr) + \operatorname{Tr}(\gamma a_0 P_{\ker D})$（来自热核 Mellin 变换在 $t^0$ 处的常项，不再是纯粹的局部留数）。

（该定理正是第 19.3 节 McKean–Singer 热核渐近展开与 Atiyah–Singer 局部指标定理向非交换代数的算子论推广。）

### 22.3.2 Kasparov $KK$-理论与 Baum–Connes 装配映射

为把协变的 $K$-理论与逆变的 $K$-同调（由谱三元组实现）纳入同一双变元范畴，Kasparov 对可分 $C^*$-代数 $A, B$ 定义双变元阿贝尔群 $KK_*(A, B)$：其循环为 $(A, B)$-双模（右 Hilbert $B$-模配 $A$ 的左 $*$-表示与广义自伴 Fredholm 算子 $F$），并具满足结合律的双线性 **Kasparov 交积** $KK_i(A, B) \otimes KK_j(B, C) \to KK_{i+j}(A, C)$。特例 $KK_*({\mathbb{C}}, B) \cong K_*(B)$ 与 $KK_*(A, {\mathbb{C}}) \cong K^*(A)$ 使 $KK$ 成为以可分 $C^*$-代数为对象的稳定三角化范畴。

对任意可数离散群 $\Gamma$，记 $C^*_r(\Gamma)$ 为其**约化群 $C^*$-代数**（由 $\ell^2(\Gamma)$ 上左正则表示生成），$\underline{E}\Gamma$ 为**真 $\Gamma$-作用泛空间**（允许有限稳定子；当 $\Gamma$ 无挠时可取自由可缩空间 $E\Gamma$，其商 $E\Gamma/\Gamma$ 才是分类空间 $B\Gamma$，衔接第 14.3 节）。定义等变拓扑 $K$-同调 $K_*^{\mathrm{top}}(\underline{E}\Gamma) \coloneqq \varinjlim_{X \subset \underline{E}\Gamma} KK_*^\Gamma(C_0(X), {\mathbb{C}})$（遍历 $\Gamma$-紧不变子空间 $X$）。

> [!NOTE] 定义 22.11（Baum–Connes 装配映射与猜想）
> 通过把 $\Gamma$-等变椭圆算子的高阶指数映入约化群 $C^*$-代数的 $K$-理论，得到自然群同态——**Baum–Connes 装配映射**（assembly map）：
>
> $$
> \mu_\Gamma : K_*^{\mathrm{top}}(\underline{E}\Gamma) \longrightarrow K_*\bigl(C^*_r(\Gamma)\bigr).
> $$
>
>   **Baum–Connes 猜想**断言：对任意离散（乃至第二可数局部紧）群 $\Gamma$，$\mu_\Gamma$ 是同构。

> [!IMPORTANT] 命题 22.12（Baum–Connes 蕴含高阶符号差与幂等元猜想）
> 设 $\Gamma$ 为可数离散群。
>
> 1. 若 $\mu_\Gamma$ 单射（当 $\Gamma$ 无挠时），则 $\Gamma$ 满足 **Novikov 高阶符号差猜想**（闭定向流形带基本群 $\Gamma$ 的高阶符号差为定向同伦不变量，深化第 19.2 节 Hirzebruch 符号差定理）；
> 2. 若 $\Gamma$ 无挠且 $\mu_\Gamma : K_0(B\Gamma) \to K_0(C^*_r(\Gamma))$ 满射，则 $\Gamma$ 满足 **Kadison–Kaplansky 幂等元猜想**：$C^*_r(\Gamma)$ 不含任何除 $0, 1$ 外的非平凡投射（$e^2 = e = e^*$）。

**(2) 的完整证明.** 在 $C^*_r(\Gamma)$ 上定义忠实规范化典范迹 $\tau(x) \coloneqq \langle \delta_1, x\delta_1 \rangle_{\ell^2(\Gamma)}$（对群代数元素即取单位元系数），它诱导群同态 $\tau_* : K_0(C^*_r(\Gamma)) \to {\mathbb{R}}$。因 $\Gamma$ 无挠，$\underline{E}\Gamma=E\Gamma$，自由作用下 $K_0^{\mathrm{top}}(E\Gamma)\cong K_0(B\Gamma)$，故每个类 $x \in K_0(B\Gamma)$ 可由某闭流形上的 $\Gamma$-覆叠椭圆算子代表；由 Atiyah $L^2$-指标定理，$\tau_*(\mu_\Gamma(x))$ 等于该椭圆算子在底紧流形上的通常 Fredholm 指标，恒为整数，即 $\tau_*(\operatorname{im} \mu_\Gamma) \subseteq {\mathbb{Z}}$。由满射性得 $\tau_*(K_0(C^*_r(\Gamma))) \subseteq {\mathbb{Z}}$。现设 $e \in C^*_r(\Gamma)$ 为任一投射，因 $0 \le e \le 1$ 且 $\tau$ 忠实正定，有 $0 \le \tau(e) \le \tau(1) = 1$；又 $\tau(e) = \tau_*([e]) \in {\mathbb{Z}}$，故必有 $\tau(e) = 0$（忠实性迫使 $e = 0$）或 $\tau(1 - e) = 0$（忠实性迫使 $e = 1$）。 $\blacksquare$

（例如，对具有 Haagerup 性质的群及双曲群，Baum–Connes 装配映射是同构。）

> [!WARNING] 非交换几何中的四类典型陷阱
> 1. **商拓扑坍缩**：无理旋转商空间 $S^1/\langle R_\theta \rangle$ 拓扑平庸，仅靠 $C(S^1/\langle R_\theta\rangle) = {\mathbb{C}}$ 无法区分不同无理数 $\theta$；必须转向交叉积代数 $A_\theta$，其 Morita 等价类恰由 $\mathrm{GL}_2({\mathbb{Z}})$ 分式线性轨道划分。
> 2. **零次指标的非局部性**：定理 22.10 中 $\varphi_0$ 不能写成无因子留数 $\operatorname{Res}_{z=0}\operatorname{Tr}(\gamma a_0 |D|^{-2z})$；例如有限维 Hilbert 空间上的偶谱三元组中 $\operatorname{Tr}(\gamma a_0 |D|^{-2z})$ 处处全纯，其通常留数为零，却完全可以有 $\operatorname{ind}(D^+) = \operatorname{str}(1) \ne 0$。
> 3. **带系数 Baum–Connes 的反例**：固定群 $\Gamma$，若带任意系数的装配映射都为同构，函子 $A\mapsto K_*(A\rtimes_r\Gamma)$ 必须半正合。Higson、Lafforgue 与 Skandalis 利用含扩张图的群构造了违反这一条件的例子。
> 4. **有理截断的正则性代价**：数值构造 Powers–Rieffel 投射时若用分段 $C^1$ 的 $\sin^2/\cos^2$ 过渡函数（第 22.4 节），则 $g'$ 在端点 $0, \varepsilon$ 存在跳跃，离散 Chern 数按较低阶收敛（$q=89$ 时达 $0.998754$）；改用 $C^\infty$ 鼓包过渡可显著加速收敛至整数 $1$。

### 22.3.3 物理接口：整数量子霍尔效应与谱作用量

1. **Bellissard 整数量子霍尔效应（IQHE）与能隙标号定理**：二维周期晶格置于垂直匀强磁场（单格磁通 $\phi = p/q$，互素整数）时，紧束缚电子由 **Hofstadter / Harper 哈密顿量**描述，在磁布里渊区 $(k_x, k_y) \in [0, 2\pi)^2$ 上表现为 $q \times q$ Hermite 矩阵
  
$$
\bigl(H(k_x, k_y)\psi\bigr)_j = 2\cos\!\left(k_y + \frac{2\pi j p}{q}\right)\psi_j + \psi_{j+1} + \psi_{j-1}
$$

  （周期边界附相位 $\psi_q = e^{ik_x}\psi_0$）。无序打破平移对称性后，Bellissard 将费米能 $E_F$ 落于能隙中的 Fermi 投射 $P_F = \mathbf{1}_{(-\infty, E_F]}(H)$ 放入无序交叉积代数，证明 Hall 电导恰等于定理 22.9 的 Chern–Connes 配对：
  
$$
\sigma_H = \frac{e^2}{h}\cdot \frac{1}{2\pi i}\,\tau\bigl(P_F[\delta_1 P_F, \delta_2 P_F]\bigr) \in \frac{e^2}{h}\,{\mathbb{Z}}.
$$

  回到周期 Harper 模型，配合积分态密度（能隙内 $\tau(P_F) \in \tau_*(K_0(A_\theta)) = {\mathbb{Z}} + \theta{\mathbb{Z}}$ 的能隙标号定理），在有理磁通 $\phi = p/q$ 下第 $r$ 个能隙满足 $\frac{r}{q} = d_r + c_r \frac{p}{q}$，即著名 **TKNN Diophantine 方程**：
  
$$
q d_r + p c_r = r \qquad \bigl(d_r \in {\mathbb{Z}},\ |c_r| < \tfrac{q}{2}\bigr).
$$
2. **Chamseddine–Connes 谱作用量原理**：对于描述四维引力与粒子物理标准模型的积实谱三元组 $M \times F$（$M$ 为 $4$ 维闭 $\mathrm{Spin}$ 流形，$F$ 为代数 $\mathcal{A}_F = {\mathbb{C}} \oplus \mathbb{H} \oplus M_3({\mathbb{C}})$ 上的有限谱三元组），内部涨落 $D \mapsto D + A + JAJ^{-1}$ 统一给出全部规范玻色子与 Higgs 场。取非负偶截断函数 $f \in C_c^\infty({\mathbb{R}})$ 与能标 $\Lambda > 0$，纯谱不变量**谱作用量**按偶阶热核系数 $a_{2j}(D^2)$（衔接第 19.3 节 McKean–Singer 公式）作大 $\Lambda$ 渐近展开：
  
$$
S_b(D) \coloneqq \operatorname{Tr}\bigl(f(D/\Lambda)\bigr) \sim f_4 \Lambda^4 a_0(D^2) + f_2 \Lambda^2 a_2(D^2) + f_0 a_4(D^2) + O(\Lambda^{-2}),
$$

  按 $\operatorname{Tr}(e^{-tD^2})\sim\sum_j t^{j-2}a_{2j}(D^2)$ 的约定，矩系数为 $f_4 = 2\int_0^\infty f(u)u^3\,\mathrm{d} u,\ f_2 = 2\int_0^\infty f(u)u\,\mathrm{d} u,\ f_0 = f(0)$，前三项依次自然重构宇宙学常数项、Einstein–Hilbert 引力作用量（$\int \operatorname{Scal}_g\,\mathrm{d}\operatorname{Vol}_g$）以及 Yang–Mills 规范场作用量配 Higgs 四次势与最小耦合项。

## 22.4 代码：两点距离、Powers–Rieffel 投射与 Harper 算子 TKNN 不变量

——

#### Python / NumPy：Connes 距离、Powers–Rieffel 投射与 Harper 能隙 Chern 数

下方脚本验证本章三大核心定理：(1) 有限两点空间谱三元组（例 22.5）中 Connes 距离恰为 $1/|m|$；(2) 沿 Fibonacci 有理逼近序列 $p/q = 8/21, 21/55, 34/89 \to \frac{3-\sqrt{5}}{2}$ 构造有限矩阵旋转代数中的 Powers–Rieffel 投射 $e = f(U) + g(U)V + V^*g(U)$，校验 $\|e^2 - e\| \le 1.2 \times 10^{-14}$、$e^* = e$、$\tau(e) = p/q$ 及非交换第一 Chern 数收敛于整数 $1$（先对旋转代数中的表达式求导，再在网格上取值，以矩阵归一化迹近似积分）；(3) 用第 16.4 节 Fukui–Hatsugai–Suzuki 离散 Berry 曲率算法计算 $p/q = 1/3, 2/5, 1/5$ 的 Harper 哈密顿量能带 Chern 数并检验全部能隙严格服从 TKNN 方程 $q d_r + p c_r = r$。

```python
import numpy as np

# (1) Two-point spectral triple Connes distance = 1 / |m|
for m in (1.0, 2.5, 1.0 + 2.0j):
    D = np.array([[0.0, m], [np.conj(m), 0.0]], dtype=complex)
    a = np.diag([1.0, 1.0 + 1.0 / abs(m)])
    nc = np.linalg.norm(D @ a - a @ D, ord=2)
    print(f"Two-point m={m}: ||[D,a]||={nc:.6f}, d={abs(a[0,0]-a[1,1])/nc:.6f}, 1/|m|={1/abs(m):.6f}")

# (2) Powers-Rieffel projection in rational rotation algebra A(p/q)
def verify_pr(p, q):
    theta = p / q
    w = np.exp(2j * np.pi * theta)
    U = np.diag([w ** j for j in range(q)])
    V = np.roll(np.eye(q, dtype=complex), -1, axis=0)  # satisfies V U = w U V
    eps = min(theta, 1.0 - theta) * 0.4
    def f(x):
        x %= 1.0
        if x < eps: return np.sin(0.5 * np.pi * x / eps) ** 2
        if x < theta: return 1.0
        if x < theta + eps: return np.cos(0.5 * np.pi * (x - theta) / eps) ** 2
        return 0.0
    def g(x):
        x %= 1.0
        return np.sqrt(max(0.0, f(x) * (1.0 - f(x)))) if x < eps else 0.0
    def fp(x):
        x %= 1.0
        if x < eps: return (np.pi / (2 * eps)) * np.sin(np.pi * x / eps)
        if x < theta + eps and x >= theta: return -(np.pi / (2 * eps)) * np.sin(np.pi * (x - theta) / eps)
        return 0.0
    def gp(x):
        x %= 1.0
        return (np.pi / (2 * eps)) * np.cos(np.pi * x / eps) if x < eps else 0.0
    xs = [(p * j / q) % 1.0 for j in range(q)]
    fU, gU = np.diag([f(x) for x in xs]), np.diag([g(x) for x in xs])
    fpU, gpU = np.diag([fp(x) for x in xs]), np.diag([gp(x) for x in xs])
    e = fU + gU @ V + V.T.conj() @ gU
    d1e = fpU + gpU @ V + V.T.conj() @ gpU
    d2e = 2j * np.pi * (gU @ V - V.T.conj() @ gU)
    c1 = (np.trace(e @ (d1e @ d2e - d2e @ d1e)) / q) / (2j * np.pi)
    print(f"PR {p}/{q}: ||e^2-e||={np.linalg.norm(e@e-e):.2e}, tr/q={np.trace(e).real/q:.6f}, c1={c1.real:.6f}")

for p, q in ((8, 21), (21, 55), (34, 89)):
    verify_pr(p, q)

# (3) Harper Hamiltonian Chern numbers and TKNN Diophantine equation q*d + p*c = r
def harper_tknn(p, q, N=25):
    ks = np.linspace(0, 2 * np.pi, N, endpoint=False)
    vecs = np.zeros((N, N, q, q), dtype=complex)
    for i, kx in enumerate(ks):
        for j, ky in enumerate(ks):
            H = np.zeros((q, q), dtype=complex)
            for m in range(q):
                H[m, m] = 2.0 * np.cos(ky + 2.0 * np.pi * m * p / q)
                if m < q - 1: H[m, m + 1] = H[m + 1, m] = 1.0
                else: H[q - 1, 0], H[0, q - 1] = np.exp(1j * kx), np.exp(-1j * kx)
            vecs[i, j] = np.linalg.eigh(H)[1]
    bands = []
    for b in range(q):
        tot = 0.0
        for i in range(N):
            for j in range(N):
                u00, u10 = vecs[i, j, :, b], vecs[(i+1)%N, j, :, b]
                u11, u01 = vecs[(i+1)%N, (j+1)%N, :, b], vecs[i, (j+1)%N, :, b]
                prod = np.vdot(u00, u10) * np.vdot(u10, u11) * np.vdot(u11, u01) * np.vdot(u01, u00)
                tot += np.angle(prod)
        bands.append(-round(tot / (2 * np.pi)))  # TKNN sign convention
    cum = 0
    gaps = []
    for r in range(1, q):
        cum += bands[r - 1]
        d = (r - p * cum) // q
        assert q * d + p * cum == r
        gaps.append((r, cum, d))
    print(f"Harper {p}/{q}: bands={bands}, gaps(r,c,d)={gaps}")

for p, q in ((1, 3), (2, 5), (1, 5)):
    harper_tknn(p, q)
```

  **运行结果与解读**：(1) 复质量参数 $m = 1, 2.5, 1 + 2i$ 对应的 Connes 距离分别为 $1.000000, 0.400000, 0.447214$，精确等于 $1/|m|$；(2) 随着 Fibonacci 分数 $p/q = 8/21, 21/55, 34/89$ 逼近无理数 $\frac{3-\sqrt{5}}{2} \approx 0.381966$，Powers–Rieffel 投射保持 $\|e^2 - e\| \le 1.19 \times 10^{-14}$ 与 $\tau(e) = p/q$，离散 Chern 数依次为 $0.957420, 0.996733, 0.998754$，收敛于整数 $1$；(3) Harper 算子各能带 Chern 数及能隙解 $(r, c_r, d_r)$ 如下：
  
- $p/q = 1/3$：能带 Chern 数为 $[+1, -2, +1]$，能隙 $(1, +1, 0), (2, -1, 1)$；
- $p/q = 2/5$：能带 Chern 数为 $[-2, +3, -2, +3, -2]$，能隙 $(1, -2, 1), (2, +1, 0), (3, -1, 1), (4, +2, 0)$；
- $p/q = 1/5$：能带 Chern 数为 $[+1, +1, -4, +1, +1]$，能隙 $(1, +1, 0), (2, +2, 0), (3, -2, 1), (4, -1, 1)$；

  全部能隙均严格满足 $q d_r + p c_r = r$ 且 $|c_r| < q/2$，印证了 IQHE Hall 电导与能隙标号定理的非交换拓扑量子化。

——

> [!NOTE] 无坐标—坐标—计算对照与跨卷接口：非交换几何
> - **Gelfand 对偶的谱升级**。卷三第 13 章将紧拓扑空间编码为交换 $C^*$-代数；加入 Dirac 算子 $D$ 构成谱三元组后，同时内蕴还原黎曼度规（$d_D$）、体积积分（Dixmier 迹 $-\!\!\!\int a|D|^{-d}$）与 $\mathrm{Spin}^c$ 几何（第 16 章）。
> - **从 de Rham 到周期循环上同调**。$(b, B)$-双复形（衔接卷四第 6 章）推广了微分形式与 de Rham 外微分，经 Chern–Connes 配对将算子 $K$-理论映至整数指标（第 19 章）。
> - **从指标定理到猜想与物理**。Baum–Connes 装配映射连通约化群 $C^*$-代数 $K$-理论、Novikov 猜想与 Kadison–Kaplansky 猜想；在凝聚态与高能侧，非交换几何分别给出整数量子霍尔电导量子化与谱作用量引力–规范统一框架。

## 本章习题

1. **22.1** **[基础]**
    考虑圆周 $S^1 = {\mathbb{R}} / 2\pi{\mathbb{Z}}$ 上的典范奇谱三元组 $\bigl(C^\infty(S^1),\, L^2(S^1),\, D = -i\frac{\mathrm{d}}{\mathrm{d}\theta}\bigr)$。(a) 计算换位子 $[D, f]$（$f \in C^\infty(S^1)$）并证明其算子范数等于 $\|f'\|_\infty$；(b) 利用定理 22.4 的夹逼思路完整证明对任意 $\theta_1, \theta_2 \in S^1$，Connes 距离 $d_D(\operatorname{ev}_{\theta_1}, \operatorname{ev}_{\theta_2})$ 精准等于较短弧长距离 $\min_{k \in {\mathbb{Z}}} |\theta_1 - \theta_2 + 2\pi k|$。
2. **22.2** **[基础]**
    对有限两点空间谱三元组 $\bigl({\mathbb{C}} \oplus {\mathbb{C}},\, {\mathbb{C}}^2,\, D = \left(\begin{smallmatrix} 0 & m \\ \bar m & 0 \end{smallmatrix}\right)\bigr)$（$m \in {\mathbb{C}}^\times$）：(a) 显式计算 $[D, a]$（$a = \operatorname{diag}(a_1, a_2)$）的算子范数 $\|[D, a]\|_{\mathrm{op}} = |m|\,|a_1 - a_2|$，由此严格推出 $d_D(\varphi_1, \varphi_2) = 1/|m|$；(b) 对任意混合态 $\varphi_t = (1 - t)\varphi_1 + t\varphi_2$（$0 \le t \le 1$），求 $d_D(\varphi_s, \varphi_t)$ 并说明状态空间被等距实现为长 $1/|m|$ 的线段。
3. **22.3** **[进阶]**
    在含幺 ${\mathbb{C}}$-代数的归一化上链复形 $\overline{C}^n(\mathcal{A})$（当某 $a_j = 1, j \ge 1$ 时 $\varphi(a_0, \dots, a_n) = 0$）上：(a) 在度数 $n = 1, 2$ 上显式验证 Connes 双复形关系 $b^2 = 0$、$B^2 = 0$ 与 $bB + Bb = 0$；(b) 对 $\mathcal{A} = {\mathbb{C}}$，计算归一化上链空间（$\overline{C}^0 = {\mathbb{C}}$，$\overline{C}^n = 0$ 对一切 $n \ge 1$），利用 $(b, B)$-双复形直接算出 $HC^n({\mathbb{C}})$ 及周期循环上同调 $HP^{\mathrm{ev}}({\mathbb{C}}) \cong {\mathbb{C}},\ HP^{\mathrm{odd}}({\mathbb{C}}) = 0$。
4. **22.4** **[进阶]**
    在非交换环面 $A_\theta$（$VU = e^{2\pi i\theta} UV$，$0 < \theta < \frac{1}{2}$）中，按定理 22.9(2) 构造 Powers–Rieffel 投射 $e = f(U) + g(U)V + V^*g(U)$。(a) 利用关系式 $V f(U) V^* = f(e^{2\pi i\theta} U)$（即 $x \mapsto x + \theta$），完整推导 $e^* = e$ 且 $e^2 = e$ 成立所等价的三条函数方程：$f(x)^2 + g(x)^2 + g(x - \theta)^2 = f(x)$、$g(x)(f(x) + f(x + \theta) - 1) = 0$ 与 $g(x)g(x + \theta) = 0$，并检验定理中所取 $(f, g)$ 精确满足这三条方程；(b) 计算典范迹 $\tau(e) = \int_0^1 f(x)\,\mathrm{d} x = \theta$。
5. **22.5** **[挑战]**
    （**非交换环面第一 Chern 数的精确积分证明**）延续习题 22.4 的 Powers–Rieffel 投射 $e = f(U) + g(U)V + V^*g(U) \in A_\theta^\infty$，回顾 $\delta_1(h(U)) = h'(x), \delta_1(V) = 0$ 以及 $\delta_2(h(U)) = 0, \delta_2(V) = 2\pi i V, \delta_2(V^*) = -2\pi i V^*$。(a) 展开 $\delta_1(e)$ 与 $\delta_2(e)$，提取 $e[\delta_1(e), \delta_2(e)]$ 中含 $V^0$ 的常项；(b) 证明
    
$$
\frac{1}{2\pi i}\,\tau\bigl(e[\delta_1(e), \delta_2(e)]\bigr) = 6 \int_0^\varepsilon g(x)^2 f'(x)\,\mathrm{d} x
$$

    （提示：利用支集分离、平移不变性与分部积分消去 $g g'$ 项，并在 $[0, \varepsilon]$ 上代入 $f(x + \theta) = 1 - f(x)$）；(c) 代入 $g^2 = f - f^2$ 精确算出此积分等于 $1$，说明非交换第一 Chern 数严格独立于光滑轮廓 $f$ 与参数 $\theta$。
6. **22.6** **[编程]**
    扩展第 22.4 节 Python 脚本完成：(a) 对 $q = 3, 5, 7$ 中全部满足 $1 \le p < q/2$ 且 $\gcd(p, q) = 1$ 的磁通 $\phi = p/q$（含 $1/3, 1/5, 2/5, 1/7, 2/7, 3/7$），自动计算全部能带 Chern 数（用 $N \ge 30$ 网格校验整数收敛），验证总和为零且每个能隙 $(r, c_r, d_r)$ 均满足 TKNN 方程 $q d_r + p c_r = r$ 与 $|c_r| < q/2$；(b) 输出上述六组磁通全部能隙的最小正带隙宽度，验证各相邻能带均严格分离。
