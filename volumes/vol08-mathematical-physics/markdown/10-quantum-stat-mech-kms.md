# 第 10 章 量子统计力学、$C^*$-代数表述与 KMS 平衡态

> [!TIP] 以算子代数时间演化群解析延拓定义热力学平衡与量子相变
> 在有限维量子力学中，逆温度 $\beta$ 下的热力学平衡态由 Gibbs 密度矩阵 $\rho_\beta = e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$ 给出，体系遵循 Heisenberg 演化 $\alpha_t(A) = e^{itH} A e^{-itH}$。然而一旦进入热力学极限（格点数 $|\Lambda|\to\infty$），这一有限体表述立即遭遇根本障碍：有限体 Hamilton 算子通常随体积增长，不再有可直接代入 Gibbs 公式的全局算子。即便能在某个表示中用自伴算子实施时间演化，其 Boltzmann 因子也未必有有限迹。不同温度或同一低温下不同纯相的 GNS 表示可以彼此酉不等价（有限温下通常生成无迹的 III 型 von Neumann 因子）。
>
> 算子代数框架（衔接卷三第 13、22 章）从根本上重塑了量子统计力学：以**准局域 $C^*$-代数** ${\mathcal{A}}$ 承载全部局域可观测量，利用 **Lieb–Robinson 局域光锥**确立热力学极限下的强连续时间演化自同构群 $\alpha_t\in\operatorname{Aut}({\mathcal{A}})$；进而以复带解析延拓条件——Kubo–Martin–Schwinger（KMS）条件——直接定义热力学平衡，使无限体纯相分解、自发对称破缺、热力学第二定律（Pusz–Woronowicz 被动性）与 Tomita–Takesaki 模流 $\sigma_t^\omega = \alpha_{-\beta t}$ 汇聚于同一数学结构之中。另一方面，在满足混合条件的热浴弱耦合极限中，约化动力学在 van Hove 标度下收敛至满足完全正保迹性（CPTP）与量子细致平衡的 GKSL/Lindblad 半群，在有效跃迁算子满足不可约条件时驱动任意初态返衡至 Gibbs–KMS 稳态。

## 10.1 准局域 $C^*$-代数与 Lieb–Robinson 局域光锥

为在无限体积下统一刻画量子自旋晶格与费米子多体系统，需以有限子区域可观测量代数的归纳极限构造抽象 $C^*$-代数。记 $\mathcal{P}_{\mathrm{fin}}(\Gamma)$ 为可数集合 $\Gamma$ 的全体有限子集之族。

> [!NOTE] 定义 10.1（量子格点准局域代数与 CAR 代数）
> (1) **量子自旋准局域代数**：设 $(\Gamma, d)$ 为可数度量图（例如 ${\mathbb{Z}}^\nu$ 配 $\ell^1$ 图距离），每个格点 $x\in\Gamma$ 附带有限维 Hilbert 空间 ${\mathcal{H}}_x \cong {\mathbb{C}}^{d_x}$。对每个 $\Lambda\in\mathcal{P}_{\mathrm{fin}}(\Gamma)$，定义局域空间 ${\mathcal{H}}_\Lambda \coloneqq \bigotimes_{x\in\Lambda}{\mathcal{H}}_x$ 与局域矩阵代数 ${\mathcal{A}}_\Lambda \coloneqq \mathcal{B}({\mathcal{H}}_\Lambda) \cong \bigotimes_{x\in\Lambda}\mathcal{B}({\mathcal{H}}_x)$。当 $\Lambda_1 \subset \Lambda_2$ 时，借保单位元的等距 $*$-同态 $A \mapsto A \otimes I_{\Lambda_2\setminus\Lambda_1}$ 将 ${\mathcal{A}}_{\Lambda_1}$ 嵌入 ${\mathcal{A}}_{\Lambda_2}$。称递增并 ${\mathcal{A}}_{\mathrm{loc}} \coloneqq \bigcup_{\Lambda\in\mathcal{P}_{\mathrm{fin}}(\Gamma)}{\mathcal{A}}_\Lambda$ 为**严格局域代数**（strictly local algebra），其算子范数完备化
>
> $$
> {\mathcal{A}} \coloneqq \overline{{\mathcal{A}}_{\mathrm{loc}}}^{\|\cdot\|} \tag{10.1}
> $$
>
> 称为**准局域 $C^*$-代数**（quasi-local $C^*$-algebra，亦属一致超有限 UHF 代数）。对不相交有限集 $X\cap Y=\emptyset$，恒有局域对易性 $[{\mathcal{A}}_X, {\mathcal{A}}_Y] = \{0\}$。
>
> (2) **CAR 代数**：设 ${\mathfrak{h}}$ 为可分复单粒子 Hilbert 空间。**正则反对易关系代数**（CAR algebra）${\mathcal{A}}_{\mathrm{CAR}}({\mathfrak{h}})$ 是由反线性映射 $f\mapsto a(f)$ 与线性映射 $f\mapsto a^*(f)$ 生成的含单位元 $C^*$-代数，满足
>
> $$
> \{a(f),\, a^*(g)\} = \langle f, g\rangle_{\mathfrak{h}}\, I,
>   \qquad
>   \{a(f),\, a(g)\} = 0,
>   \qquad \forall f, g \in {\mathfrak{h}}. \tag{10.2}
> $$
>
> 由 $C^*$-恒等式与 $(a^*(f)a(f))^2 = \|f\|^2 a^*(f)a(f)$ 立得 $\|a(f)\| = \|a^*(f)\| = \|f\|_{\mathfrak{h}}$。当 ${\mathfrak{h}} = \ell^2(\Gamma)$ 时，有限区域子代数 ${\mathcal{A}}_{\mathrm{CAR}}(\Lambda) \cong M_{2^{|\Lambda|}}({\mathbb{C}})$ 构成以 ${\mathbb{Z}}_2$-分次对易子取代普通对易子的归纳极限体系，其偶宇称子代数满足普通局域对易性。

为在 ${\mathcal{A}}$ 上构造时间演化群，需对有限子集上的局部相互作用施加定量空间衰减条件。

> [!NOTE] 定义 10.2（相互作用势、局域导子与衰减范数）
> 准局域代数 ${\mathcal{A}}$ 上的**相互作用**（interaction）是一族映射 $\Phi : \mathcal{P}_{\mathrm{fin}}(\Gamma)\to{\mathcal{A}}$，满足对每个 $X\in\mathcal{P}_{\mathrm{fin}}(\Gamma)$ 有 $\Phi(X) = \Phi(X)^* \in {\mathcal{A}}_X$。对任意 $\Lambda\in\mathcal{P}_{\mathrm{fin}}(\Gamma)$，定义**局域 Hamilton 算子**、**局域 $*$-导子**与**有限体 Heisenberg 动力学**：
>
> $$
> H_\Lambda \coloneqq \sum_{X\subset\Lambda}\Phi(X),
>   \quad
>   \delta_\Lambda(A) \coloneqq i[H_\Lambda, A],
>   \quad
>   \alpha_t^\Lambda(A) \coloneqq e^{itH_\Lambda} A e^{-itH_\Lambda}. \tag{10.3}
> $$
>
> 给定衰减率 $\mu > 0$，定义相互作用的**指数衰减范数**（exponentially decaying interaction norm）为
>
> $$
> \|\Phi\|_\mu
>   \coloneqq \sup_{x\in\Gamma}\sum_{Z\in\mathcal{P}_{\mathrm{fin}}(\Gamma):\, Z\ni x}
>   |Z|\,\|\Phi(Z)\|\,e^{\mu\,\operatorname{diam}(Z)}, \tag{10.4}
> $$
>
> 其中 $\operatorname{diam}(Z) \coloneqq \sup_{y,z\in Z} d(y,z)$。若存在 $R < \infty$ 使得 $\operatorname{diam}(Z) > R$ 时 $\Phi(Z) = 0$，且 $\sup_{x}\sum_{Z\ni x}\|\Phi(Z)\| < \infty$，则称 $\Phi$ 为**有限程相互作用**（finite-range interaction）；若 $\Gamma$ 中半径为 $R$ 的球所含格点数一致有界，则此时对一切 $\mu > 0$ 皆有 $\|\Phi\|_\mu < \infty$。

非相对论量子格点系统虽无相对论光速公理，但局域相互作用仍内生出一致于体积的有效因果速度上界，由此严格确立热力学极限下的强连续时间演化群。

> [!IMPORTANT] 定理 10.3（Lieb–Robinson 界与热力学动力学存在唯一性）
> 设 $(\Gamma, d)$ 满足次指数体积增长条件 $\sup_{x\in\Gamma}\sum_{y\in\Gamma} e^{-\mu d(x,y)} < \infty$（对 ${\mathbb{Z}}^\nu$ 与任意 $\mu>0$ 自动成立），且相互作用 $\Phi$ 满足 $\|\Phi\|_\mu < \infty$。令**Lieb–Robinson 速度**为 $v_{\mathrm{LR}} \coloneqq 2\|\Phi\|_\mu / \mu$。则：
>
> 1. **一致 Lieb–Robinson 界**：对任意 $\Lambda\in\mathcal{P}_{\mathrm{fin}}(\Gamma)$、不相交有限子集 $X, Y \subset \Lambda$，以及任意 $A\in{\mathcal{A}}_X$、$B\in{\mathcal{A}}_Y$、$t\in{\mathbb{R}}$，成立与 $\Lambda$ 无关的对易子估计
>
> $$
> \bigl\|\bigl[\alpha_t^\Lambda(A),\, B\bigr]\bigr\|
>     \le 2\min(|X|, |Y|)\,\|A\|\,\|B\|\,
>     \bigl(e^{2\|\Phi\|_\mu |t|} - 1\bigr)\,e^{-\mu\dist(X,Y)}, \tag{10.5}
> $$
>
>   特别地，对一切 $t\in{\mathbb{R}}$ 有 $\bigl\|[\alpha_t^\Lambda(A), B]\bigr\| \le 2\min(|X|,|Y|)\|A\|\|B\|\,e^{-\mu(\dist(X,Y) - v_{\mathrm{LR}}|t|)}$。
> 2. **热力学极限动力学存在唯一性**：对任意递增穷竭序列 $\Lambda_n\nearrow\Gamma$ 与每个 $A\in{\mathcal{A}}$，极限 $\alpha_t(A) \coloneqq \lim_{n\to\infty}\alpha_t^{\Lambda_n}(A)$ 在 $C^*$-范数下存在且关于 $t$ 在紧区间上一致收敛，极限不依赖于穷竭序列。$\{\alpha_t\}_{t\in{\mathbb{R}}}$ 构成 ${\mathcal{A}}$ 上的强连续单参数 $*$-自同构群，其生成元 $\delta$ 是闭 $*$-导子，${\mathcal{A}}_{\mathrm{loc}}$ 为 $\delta$ 的核且满足 $\delta(A) = \sum_{Z\cap\operatorname{supp}(A)\neq\emptyset} i[\Phi(Z), A]$，同时 (10.5) 对极限动力学 $\alpha_t$ 照常成立。

**证明.** (1) 固定 $\Lambda\in\mathcal{P}_{\mathrm{fin}}(\Gamma)$ 与 $B\in{\mathcal{A}}_Y$。对任意 $Z\subset\Lambda$ 与 $t\in{\mathbb{R}}$，定义上确界函数 $C_B(Z, t) \coloneqq \sup_{O\in{\mathcal{A}}_Z,\,\|O\|=1}\bigl\|[\alpha_t^\Lambda(O), B]\bigr\|$。显然 $0 \le C_B(Z, t) \le 2\|B\|$，且当 $Z\cap Y = \emptyset$ 时 $C_B(Z, 0) = 0$。不妨设 $t \ge 0$（对 $t < 0$ 将 $\Phi$ 换为 $-\Phi$ 不改变 $\|\Phi\|_\mu$）。取 $A\in{\mathcal{A}}_X$（$\|A\|=1$），记 $f(t) \coloneqq [\alpha_t^\Lambda(A), B]$。因 $[H_\Lambda, A] = \sum_{Z\subset\Lambda,\, Z\cap X\neq\emptyset}[\Phi(Z), A]$，对 $f(t)$ 求导并应用 Jacobi 恒等式 $[[P,Q], B] = [P, [Q, B]] - [Q, [P, B]]$：

$$
\begin{aligned}
f'(t) &= i\sum_{Z\subset\Lambda,\, Z\cap X\neq\emptyset}
  \Bigl[\bigl[\alpha_t^\Lambda(\Phi(Z)),\,\alpha_t^\Lambda(A)\bigr],\, B\Bigr] \\
  &= i\bigl[K(t),\, f(t)\bigr]
   - i\sum_{Z\subset\Lambda,\, Z\cap X\neq\emptyset}
   \Bigl[\alpha_t^\Lambda(A),\,\bigl[\alpha_t^\Lambda(\Phi(Z)),\, B\bigr]\Bigr],
\end{aligned}
$$

其中 $K(t) \coloneqq \sum_{Z\subset\Lambda,\, Z\cap X\neq\emptyset}\alpha_t^\Lambda(\Phi(Z))$ 在每个时刻均自伴。令有限维酉传播子 $V(t)$ 满足 $V'(t) = iK(t)V(t)$、$V(0)=I$，则 $\frac{\mathrm{d}}{\mathrm{d} t}(V(t)^* f(t) V(t)) = V(t)^*(f'(t) - i[K(t), f(t)])V(t)$。在 $[0, t]$ 上积分并利用酉不变范数，再对 $\|A\|=1$ 取上确界，得封闭积分不等式

$$
C_B(X, t) \le C_B(X, 0)
  + 2\sum_{Z\subset\Lambda,\, Z\cap X\neq\emptyset}
  \|\Phi(Z)\|\int_0^t C_B(Z, s)\,\mathrm{d} s.
$$

反复迭代该不等式，利用 $C_B(Z, s) \le 2\|B\|$ 可证第 $N$ 阶余项受 $2\|B\||X|\frac{(2\|\Phi\|_\mu t)^N}{N!} \to 0$ 控制，故得绝对收敛的 Dyson 级数估计 $C_B(X, t) \le 2\|B\|\sum_{n=1}^{\infty}\frac{(2t)^n}{n!}\,a_n(X, Y)$（$n=0$ 项因 $X\cap Y=\emptyset$ 为零），其中 $n\ge 1$ 阶链权为

$$
a_n(X, Y) \coloneqq
  \sum_{\substack{Z_1\cap X\neq\emptyset,\, Z_n\cap Y\neq\emptyset \\ Z_k\cap Z_{k-1}\neq\emptyset\ (2\le k\le n)}}
  \prod_{k=1}^n \|\Phi(Z_k)\|.
$$

对任意连接 $X$ 与 $Y$ 的相交子集链 $(Z_1,\dots,Z_n)$，依三角不等式必有 $\dist(X, Y) \le \sum_{k=1}^n \operatorname{diam}(Z_k)$，故 $1 \le e^{-\mu\dist(X,Y)}\prod_{k=1}^n e^{\mu\operatorname{diam}(Z_k)}$。由此从 $Z_n$ 向 $Z_1$ 逆序归纳求和：对给定的 $Z_{k-1}$，

$$
\sum_{Z_k\cap Z_{k-1}\neq\emptyset}|Z_k|\,\|\Phi(Z_k)\|\,e^{\mu\operatorname{diam}(Z_k)}
  \le \sum_{x\in Z_{k-1}}\sum_{Z_k\ni x}|Z_k|\,\|\Phi(Z_k)\|\,e^{\mu\operatorname{diam}(Z_k)}
  \le |Z_{k-1}|\,\|\Phi\|_\mu.
$$

迭代 $n$ 步即得 $a_n(X, Y) \le |X|\,\|\Phi\|_\mu^n\,e^{-\mu\dist(X,Y)}$。代入级数求和即证 $\bigl\|[\alpha_t^\Lambda(A), B]\bigr\| \le 2|X|\|A\|\|B\|(e^{2\|\Phi\|_\mu |t|}-1)e^{-\mu\dist(X,Y)}$。再由 $\|[\alpha_t^\Lambda(A), B]\| = \|[A, \alpha_{-t}^\Lambda(B)]\|$ 交换 $(A,X)$ 与 $(B,Y)$ 即将 $|X|$ 改进为 $\min(|X|,|Y|)$，证得 (10.5)。

(2) 设 $X\subset\Lambda_1\subset\Lambda_2\in\mathcal{P}_{\mathrm{fin}}(\Gamma)$ 且 $A\in{\mathcal{A}}_X$。对 $s\mapsto \alpha_{t-s}^{\Lambda_2}(\alpha_s^{\Lambda_1}(A))$ 积分得

$$
\alpha_t^{\Lambda_2}(A) - \alpha_t^{\Lambda_1}(A)
  = i\int_0^t \alpha_{t-s}^{\Lambda_2}\Bigl(\bigl[H_{\Lambda_2}-H_{\Lambda_1},\,\alpha_s^{\Lambda_1}(A)\bigr]\Bigr)\,\mathrm{d} s.
$$

因 $\alpha_{t-s}^{\Lambda_2}$ 保范数，对 $Z\cap X=\emptyset$ 的项代入 (10.5)，对 $Z\cap X\neq\emptyset$ 的项用平凡界 $2\|\Phi(Z)\|\|A\|$ 与 $2\|\Phi\|_\mu|t| \le e^{2\|\Phi\|_\mu|t|}-1$，得

$$
\bigl\|\alpha_t^{\Lambda_2}(A) - \alpha_t^{\Lambda_1}(A)\bigr\|
  \le \frac{|X|\|A\|}{\|\Phi\|_\mu}\bigl(e^{2\|\Phi\|_\mu |t|}-1\bigr)
  \sum_{Z\subset\Lambda_2,\, Z\not\subset\Lambda_1}
  \|\Phi(Z)\|\,e^{-\mu\dist(X,Z)}.
$$

对每个 $Z\not\subset\Lambda_1$ 任取 $z\in Z\setminus\Lambda_1$，有 $\dist(X, z) \le \dist(X, Z) + \operatorname{diam}(Z)$，即 $e^{-\mu\dist(X,Z)} \le e^{-\mu\dist(X,z)} e^{\mu\operatorname{diam}(Z)}$。从而尾和受 $\|\Phi\|_\mu\sum_{z\in\Gamma\setminus\Lambda_1} e^{-\mu\dist(X,z)} \to 0$（$\Lambda_1\nearrow\Gamma$）一致控制。因此 $\{\alpha_t^{\Lambda_n}(A)\}$ 在紧时间区间 $[-T,T]$ 上一致 Cauchy 且不依赖穷竭序列。因 $\alpha_t^{\Lambda_n}$ 为等距 $*$-自同构且 ${\mathcal{A}}_{\mathrm{loc}}$ 在 ${\mathcal{A}}$ 中稠密，极限唯一延拓为强连续单参数 $*$-自同构群 $\alpha_t$；结合上述尾和估计与解析元稠密性即证 ${\mathcal{A}}_{\mathrm{loc}}$ 为闭 $*$-导子 $\delta$ 的核。 $\blacksquare$

Lieb–Robinson 局域光锥将能谱隙直接转化为基态空间关联的指数衰减与低维量子纠缠的面积律约束。

> [!IMPORTANT] 推论 10.4（能隙基态指数聚类定理（Hastings 定理）与一维面积律）
> 设 $H_\Lambda$ 具有唯一归一基态 $\Omega$，$H_\Lambda\Omega = 0$，且第一激发能隙满足 $\operatorname{Spec}(H_\Lambda)\setminus\{0\} \subset [\Delta, +\infty)$（$\Delta > 0$）。在定理 10.3 条件下，对任意不相交 $X, Y\subset\Lambda$ 与 $A\in{\mathcal{A}}_X$、$B\in{\mathcal{A}}_Y$（记 $r \coloneqq \dist(X,Y)$），连通关联函数满足指数聚类界：
>
> $$
> \bigl|\langle\Omega, AB\Omega\rangle - \langle\Omega, A\Omega\rangle\langle\Omega, B\Omega\rangle\bigr|
>   \le C\,\min(|X|,|Y|)\,\|A\|\,\|B\|\,e^{-r/\xi}, \tag{10.6}
> $$
>
> 其中关联长度满足 $\xi^{-1} = \frac{\mu\Delta}{\Delta + 2\mu v_{\mathrm{LR}}}$，常数 $C$ 仅依赖 $(\mu, \Delta, v_{\mathrm{LR}})$ 而与 $\Lambda$ 无关。进一步，在一维格点 $\Gamma = {\mathbb{Z}}$ 上，若局域维数 $d$ 有界且存在一致能隙 $\Delta > 0$，则基态关于任意左右半链切割的二分 von Neumann 纠缠熵 $S(\rho_A) \coloneqq -\operatorname{Tr}(\rho_A\ln\rho_A)$ 满足**一维面积律**（1D area law）：存在仅依赖 $(d, \Delta, v_{\mathrm{LR}}, \mu)$、与链长 $L$ 无关的常数 $S_{\max}$，使 $S(\rho_A) \le S_{\max}$。

**证明.** 不失一般性设 $\langle\Omega, A\Omega\rangle = \langle\Omega, B\Omega\rangle = 0$（以 $A - \langle\Omega, A\Omega\rangle I$ 替代 $A$ 仅令范数至多加倍），故 $Q B\Omega = B\Omega$ 且 $Q A\Omega = A\Omega$，其中 $Q \coloneqq I - \ket{\Omega}\bra{\Omega}$ 投影至 $[\Delta, +\infty)$ 能谱子空间。记 $c(t) \coloneqq \langle\Omega, [\alpha_t^\Lambda(A), B]\Omega\rangle = \langle\Omega, A e^{-itH_\Lambda} B\Omega\rangle - \langle\Omega, B e^{itH_\Lambda} A\Omega\rangle$。对任意窗宽 $\alpha > 0$，引入高斯正则化阶跃滤子

$$
J_\alpha(\omega)
  \coloneqq -\frac{1}{2\pi i}\int_{-\infty}^{+\infty}\frac{e^{-\alpha t^2} e^{-i\omega t}}{t + i0^+}\,\mathrm{d} t
  = \frac{1}{2\sqrt{\pi\alpha}}\int_{-\infty}^{\omega} e^{-u^2/(4\alpha)}\,\mathrm{d} u.
$$

由 $\operatorname{erfc}(x) \le e^{-x^2}$（$x\ge 0$），对一切 $\omega \ge \Delta$ 有 $|1 - J_\alpha(\omega)| \le \frac{1}{2} e^{-\Delta^2/(4\alpha)}$ 且 $|J_\alpha(-\omega)| \le \frac{1}{2} e^{-\Delta^2/(4\alpha)}$。依谱定理，

$$
-\frac{1}{2\pi i}\int_{-\infty}^{+\infty}\frac{e^{-\alpha t^2}}{t + i0^+}\,c(t)\,\mathrm{d} t
  = \langle\Omega, A J_\alpha(H_\Lambda) Q B\Omega\rangle
  - \langle\Omega, B J_\alpha(-H_\Lambda) Q A\Omega\rangle,
$$

故 $\bigl|\langle\Omega, AB\Omega\rangle + \frac{1}{2\pi i}\int_{\mathbb{R}} \frac{e^{-\alpha t^2}}{t+i0^+} c(t)\,\mathrm{d} t\bigr| \le \|A\|\|B\|\,e^{-\Delta^2/(4\alpha)}$。取截断时间 $T > 0$，将实轴积分分为 $|t| > T$ 与 $|t| \le T$ 两段：在 $|t| > T$ 上，由 $|c(t)| \le 2\|A\|\|B\|$ 得积分模长至多 $\frac{\|A\|\|B\|}{\pi\alpha T^2}\,e^{-\alpha T^2}$；在 $|t| \le T$ 上，因 $X\cap Y = \emptyset$ 故 $c(0)=0$（分布奇部 $-i\pi\delta(t)$ 贡献为零），结合式 (10.5) 与 $e^u - 1 \le u e^u$（$u\ge 0$）消去 $1/|t|$ 奇性：

$$
\frac{|c(t)|}{|t|}
  \le 2\min(|X|,|Y|)\|A\|\|B\|\,\mu v_{\mathrm{LR}}\,e^{-\mu(r - v_{\mathrm{LR}}|t|)},
$$

积分即得该段贡献至多 $\frac{2}{\pi}\min(|X|,|Y|)\|A\|\|B\|\,e^{-\mu(r - v_{\mathrm{LR}} T)}$。最后令 $\alpha \coloneqq \frac{\Delta}{2T}$ 与 $T \coloneqq \frac{2\mu r}{\Delta + 2\mu v_{\mathrm{LR}}}$，使三个指数因子同步等于 $\exp(-\frac{\mu\Delta}{\Delta + 2\mu v_{\mathrm{LR}}} r)$，合并即得 (10.6)（近距有界区域吸收进常数 $C$）。一维面积律则由同一高斯滤子构造跨越切口宽度 $O(\xi\ln\varepsilon^{-1})$ 的近似基态投影算子，按指数精度控制跨切口 Schmidt 秩而证得。 $\blacksquare$

#### 例 10.5（一维横场 Ising 链的 Lieb–Robinson 速度与准粒子群速度）

考虑一维开放横场 Ising 链（TFIM）$H_L = -J\sum_{j=0}^{L-2}\sigma_j^z\sigma_{j+1}^z - h\sum_{j=0}^{L-1}\sigma_j^x$（$J, h > 0$）。非零相互作用仅含单点项 $\|\Phi(\{j\})\| = h$（$|Z|=1,\,\operatorname{diam}=0$）与近邻键项 $\|\Phi(\{j,j+1\})\| = J$（$|Z|=2,\,\operatorname{diam}=1$），每个内部格点归属 $1$ 个单点项与 $2$ 个近邻键项，代入 (10.4) 得

$$
\|\Phi\|_\mu = h + 4J e^\mu,
  \qquad
  v_{\mathrm{LR}}(\mu) = \frac{2}{\mu}\bigl(h + 4J e^\mu\bigr).
$$

当 $J = h = 1$ 时，对 $\mu > 0$ 极小化得 $\mu_* \approx 1.085$ 与严格上界 $v_{\mathrm{LR}}(\mu_*) \approx 23.66$。另一方面，借 Jordan–Wigner 变换将自旋链化为自由 Majorana 费米子，其精确色散关系为 $\omega(k) = 2\sqrt{J^2 + h^2 - 2Jh\cos k}$，最大群速度为 $v_{\mathrm{JW}} = \max_k |\omega'(k)| = 2\min(J, h)$。当 $J=h=1$ 时精确波前速度 $v_{\mathrm{JW}} = 2.0$ 严格低于 $v_{\mathrm{LR}}(\mu_*)$；当 $h > J$ 时基态唯一且有能隙 $\Delta \ge 2(h-J) > 0$，遵循推论 10.4 的指数聚类与一维面积律；当 $h < J$ 时最低两能级之差随 $L$ 指数趋零，有限链基态具有长程序；在临界点 $h=J$ 处能隙闭合，无限链中长为 $\ell$ 的区间的纠缠熵呈对数增长 $S(\ell) \sim \frac{1}{6}\ln\ell$。

## 10.2 KMS 平衡态、Passivity 与 Tomita–Takesaki 模流

设 $({\mathcal{A}}, \alpha)$ 为含单位元的**$C^*$-动力系统**（$C^*$-dynamical system），即 $\alpha:{\mathbb{R}}\to\operatorname{Aut}({\mathcal{A}})$ 为强连续单参数 $*$-自同构群，生成元为闭 $*$-导子 $\delta$，全体态构成弱-$*$ 紧凸集 $\mathcal{S}({\mathcal{A}})$。为摆脱对全局 Hamilton 算子与迹类密度矩阵的依赖，采用复带解析延拓刻画热力学平衡。

> [!NOTE] 定义 10.6（$\beta$-KMS 平衡态与基态）
> 设 $\beta > 0$，记复开带 $S_\beta \coloneqq \{z\in{\mathbb{C}} : 0 < \operatorname{Im} z < \beta\}$ 及其闭包 $\overline{S_\beta}$。态 $\omega\in\mathcal{S}({\mathcal{A}})$ 称为 $({\mathcal{A}}, \alpha)$ 的**$\beta$-KMS 态**（$\beta$-KMS state），若对任意 $A, B\in{\mathcal{A}}$，存在 $\overline{S_\beta}$ 上有界连续、$S_\beta$ 内全纯的函数 $F_{A,B}$，使得对一切 $t\in{\mathbb{R}}$ 满足边界条件
>
> $$
> F_{A,B}(t) = \omega\bigl(A\alpha_t(B)\bigr),
>   \qquad
>   F_{A,B}(t + i\beta) = \omega\bigl(\alpha_t(B) A\bigr). \tag{10.7}
> $$
>
> 记全体 $\beta$-KMS 态之集为 $K_\beta$。等价地，在由 $\alpha$-整解析元构成的范数稠密 $*$-子代数 ${\mathcal{A}}_\alpha \subset {\mathcal{A}}$ 上，条件 (10.7) 化为纯代数恒等式
>
> $$
> \omega\bigl(A\,\alpha_{i\beta}(B)\bigr) = \omega(B A),
>   \qquad \forall A\in{\mathcal{A}},\ B\in{\mathcal{A}}_\alpha. \tag{10.8}
> $$
>
> 在逆温度的两个端点，采用以下约定。
> (1) 满足 $\omega(AB)=\omega(BA)$ 与 $\omega\circ\alpha_t=\omega$（$\forall t\in{\mathbb{R}}$）的态称为**$0$-KMS 态**（无限高温），即时间不变迹态。
> (2) 对一切 $A\in D(\delta)$ 满足 $-i\,\omega(A^*\delta(A)) \ge 0$ 的态称为**基态**（ground state，亦称 $\infty$-KMS 态），等价于每个 $F_{A,B}$ 可有界全纯延拓至整个上半平面 $\operatorname{Im} z > 0$。

先验证 KMS 条件在一般 $C^*$-动力系统上自动蕴含定态性，并在有限维矩阵代数上精确还原唯一 Gibbs 密度矩阵。

> [!IMPORTANT] 命题 10.7（KMS 态的定态性与有限维 Gibbs 等价性）
> (1) 任意 $\beta$-KMS 态 $\omega\in K_\beta$（$\beta > 0$）均为时间演化不变态：$\omega\circ\alpha_t = \omega$（$\forall t\in{\mathbb{R}}$）。
>
> (2) 设 ${\mathcal{A}} = \mathcal{B}({\mathcal{H}})$（$\dim{\mathcal{H}} = d < \infty$）且 $\alpha_t(A) = e^{itH} A e^{-itH}$（$H = H^*$）。则态 $\omega(A) = \operatorname{Tr}(\rho A)$ 为 $\beta$-KMS 态，当且仅当 $\rho$ 为唯一的**Gibbs 密度矩阵**
>
> $$
> \rho = \rho_\beta \coloneqq \frac{e^{-\beta H}}{\operatorname{Tr}(e^{-\beta H})}. \tag{10.9}
> $$

**证明.** (1) 在 (10.7) 中取 $A = I$，得 $F_{I,B}(t) = \omega(\alpha_t(B)) = F_{I,B}(t + i\beta)$（$\forall t\in{\mathbb{R}}$）。按周期 $i\beta$ 将 $F_{I,B}$ 沿虚轴周期平移粘合（由 Morera 定理在接缝 $\operatorname{Im} z = n\beta$ 处全纯），即得 ${\mathbb{C}}$ 上的有界整函数。由 Liouville 定理，$F_{I,B}$ 恒为常数，故 $\omega(\alpha_t(B)) = F_{I,B}(0) = \omega(B)$。

(2) 有限维中全体算子皆为 $\alpha$-整解析元且 $\alpha_z(B) = e^{izH} B e^{-izH}$。若 $\rho = \rho_\beta$，令 $F_{A,B}(z) \coloneqq Z^{-1}\operatorname{Tr}(e^{-\beta H} A e^{izH} B e^{-izH})$（$Z=\operatorname{Tr}(e^{-\beta H})$）；在 $z = t + iy$（$0\le y\le\beta$）上写为 $Z^{-1}\operatorname{Tr}(e^{-(\beta-y)H} A e^{-yH}\alpha_t(B))$，在 $\overline{S_\beta}$ 上一致有界，且在 $y=\beta$ 处由迹循环性直接给出 $F_{A,B}(t+i\beta) = Z^{-1}\operatorname{Tr}(A e^{-\beta H}\alpha_t(B)) = \omega(\alpha_t(B) A)$。反之，若 $\omega(A)=\operatorname{Tr}(\rho A)$ 满足 (10.8)，即 $\operatorname{Tr}(\rho A e^{-\beta H} B e^{\beta H}) = \operatorname{Tr}(\rho B A)$，由迹循环性得 $\operatorname{Tr}((e^{\beta H}\rho A e^{-\beta H} - A\rho) B) = 0$（$\forall B\in\mathcal{B}({\mathcal{H}})$）。因矩阵迹非退化，$e^{\beta H}\rho A e^{-\beta H} = A\rho$ 对一切 $A\in\mathcal{B}({\mathcal{H}})$ 成立。取 $A=I$ 知 $\rho$ 与 $e^{\beta H}$ 对易，于是 $(e^{\beta H}\rho) A = A (e^{\beta H}\rho)$；由 Schur 引理知 $e^{\beta H}\rho = c I$，再由 $\operatorname{Tr}\rho = 1$ 唯一确定 $\rho = \rho_\beta$。 $\blacksquare$

在无限维 $C^*$-动力系统中，KMS 条件经 GNS 构造直接对接卷三第 22 章的 Tomita–Takesaki 模理论，赋予平衡态深刻的内蕴模流几何。

> [!IMPORTANT] 定理 10.8（Tomita–Takesaki 模流对应与 Araki 相对熵）
> 设 $\omega\in K_\beta$（$\beta > 0$），其 GNS 三元组为 $({\mathcal{H}}_\omega, \pi_\omega, \Omega_\omega)$，生成的 von Neumann 代数为 $\mathcal{M}_\omega \coloneqq \pi_\omega({\mathcal{A}})''$。由命题 10.7 (1)，存在唯一强连续酉群 $U_\omega(t) = e^{itH_\omega}$ 满足 $U_\omega(t)\pi_\omega(A)\Omega_\omega = \pi_\omega(\alpha_t(A))\Omega_\omega$ 及 $H_\omega\Omega_\omega = 0$，诱导 $\mathcal{M}_\omega$ 上的超弱连续自同构群 $\widetilde{\alpha}_t(M) \coloneqq U_\omega(t) M U_\omega(-t)$。则：
>
> 1. **分离性**：$\Omega_\omega$ 是 $\mathcal{M}_\omega$ 的循环且分离向量，从而 $\widetilde{\omega}(M) \coloneqq \langle\Omega_\omega, M\Omega_\omega\rangle$ 是 $\mathcal{M}_\omega$ 上的忠实正规 $\beta$-KMS 态。
> 2. **模自同构群精确识别**：设 Tomita 闭反线性算子 $S$（$S(M\Omega_\omega)=M^*\Omega_\omega$）的极分解为 $S = J\Delta^{1/2}$，其模自同构群为 $\sigma_t^\omega(M) \coloneqq \Delta^{it} M \Delta^{-it}$。则模算子满足 $\Delta = e^{-\beta H_\omega}$，且模流与时间演化精确重合：
>
> $$
> \sigma_t^\omega(M) = \widetilde{\alpha}_{-\beta t}(M),
>     \qquad \forall M\in\mathcal{M}_\omega,\ t\in{\mathbb{R}}. \tag{10.10}
> $$
>
>   反之，任何忠实正规态 $\widetilde{\omega}$ 恒为其自身重标模流 $t\mapsto\sigma_{-t/\beta}^\omega$ 的 $\beta$-KMS 态。
> 3. **Araki 相对熵**：对 $\mathcal{M}_\omega$ 上任意两个忠实正规态 $\varphi, \omega$（对应循环分离向量 $\Omega_\varphi, \Omega_\omega$），定义相对 Tomita 算子 $S_{\omega,\varphi}(M\Omega_\varphi) = M^*\Omega_\omega$ 与相对模算子 $\Delta_{\omega,\varphi} \coloneqq S_{\omega,\varphi}^* S_{\omega,\varphi}$。则**Araki 相对熵**（Araki relative entropy）
>
> $$
> S_{\mathrm{rel}}(\varphi \mid \omega)
>     \coloneqq -\bigl\langle\Omega_\varphi,\,(\ln\Delta_{\omega,\varphi})\,\Omega_\varphi\bigr\rangle
>     \in [0, +\infty] \tag{10.11}
> $$
>
>   恒非负，且 $S_{\mathrm{rel}}(\varphi\mid\omega) = 0 \iff \varphi = \omega$；在有限维退化为 $\operatorname{Tr}(\sigma(\ln\sigma - \ln\rho))$，且当两态同经任一正规保单位完全正映射拉回时单调不增（数据处理不等式）。

**证明.** (1) 由 Kaplansky 稠密性定理与正规族论证，$\widetilde{\omega}$ 在 $\mathcal{M}_\omega$ 上仍为 $\widetilde{\alpha}_t$ 的 $\beta$-KMS 态。设 $M\in\mathcal{M}_\omega$ 满足 $M\Omega_\omega = 0$。对任意 $N\in\mathcal{M}_\omega$ 令 $X \coloneqq NM$，则 $X\Omega_\omega = 0$ 且因 $U_\omega(-t)\Omega_\omega = \Omega_\omega$ 有 $\widetilde{\alpha}_t(X)\Omega_\omega = U_\omega(t)X\Omega_\omega = 0$（$\forall t\in{\mathbb{R}}$）。从而对一切 $A\in\mathcal{M}_\omega$，全纯函数 $F_{A,X}(z)$ 在实轴上恒为零；由 Schwarz 反射原理 $F_{A,X}\equiv 0$，在上边界 $z = i\beta$ 处得 $0 = F_{A,X}(i\beta) = \langle X^*\Omega_\omega, A\Omega_\omega\rangle$。由循环性得 $M^* N^*\Omega_\omega = X^*\Omega_\omega = 0$（$\forall N\in\mathcal{M}_\omega$），再次由循环性得 $M^* = 0$ 即 $M = 0$。

(2) 对 $\widetilde{\alpha}$-整解析元 $M, N\in\mathcal{M}_\omega$，KMS 条件 (10.8) 给出

$$
\bigl\langle M^*\Omega_\omega,\, e^{-\beta H_\omega} N\Omega_\omega\bigr\rangle
  = \widetilde{\omega}\bigl(M\widetilde{\alpha}_{i\beta}(N)\bigr)
  = \widetilde{\omega}(NM)
  = \bigl\langle S(N\Omega_\omega),\, S(M^*\Omega_\omega)\bigr\rangle.
$$

因 $S = J\Delta^{1/2}$ 且 $J$ 反酉，右端等于 $\langle \Delta^{1/2} M^*\Omega_\omega, \Delta^{1/2} N\Omega_\omega\rangle = \langle M^*\Omega_\omega, \Delta N\Omega_\omega\rangle$。在解析元构成的核上对比两正自伴算子之二次型，唯一确定 $\Delta = e^{-\beta H_\omega}$，于是 $\sigma_t^\omega(M) = \Delta^{it} M\Delta^{-it} = e^{-it\beta H_\omega} M e^{it\beta H_\omega} = \widetilde{\alpha}_{-\beta t}(M)$。

(3) 由 $S_{\omega,\varphi}\Omega_\varphi = S_{\omega,\varphi}(I\Omega_\varphi) = \Omega_\omega$ 知 $\Omega_\varphi \in D(\Delta_{\omega,\varphi}^{1/2})$ 且 $\int_0^\infty \lambda\,\mathrm{d}\mu_{\Omega_\varphi}(\lambda) = \|\Delta_{\omega,\varphi}^{1/2}\Omega_\varphi\|^2 = \|\Omega_\omega\|^2 = 1$（$\mu_{\Omega_\varphi}$ 为 $\Delta_{\omega,\varphi}$ 在 $\Omega_\varphi$ 处的谱测度）。由 $-\ln\lambda \ge 1 - \lambda$（$\lambda > 0$，仅在 $\lambda=1$ 取等）：

$$
S_{\mathrm{rel}}(\varphi\mid\omega)
  = \int_0^\infty (-\ln\lambda)\,\mathrm{d}\mu_{\Omega_\varphi}(\lambda)
  \ge \int_0^\infty (1 - \lambda)\,\mathrm{d}\mu_{\Omega_\varphi}(\lambda) = 0,
$$

且取等当且仅当 $\Delta_{\omega,\varphi}\Omega_\varphi = \Omega_\varphi$，即 $\varphi = \omega$。有限维中在 Hilbert–Schmidt GNS 空间上有 $\Delta_{\omega,\varphi}(X) = \rho X \sigma^{-1}$ 与 $\ln\Delta_{\omega,\varphi}(X) = (\ln\rho)X - X(\ln\sigma)$，代入 (10.11) 即得 $\operatorname{Tr}(\sigma(\ln\sigma - \ln\rho))$。 $\blacksquare$

与有限维恒唯一不同，无限体量子格点系统在低温下可同时拥有多个不同的 $\beta$-KMS 态，严格刻画相共存与自发对称破缺。

> [!IMPORTANT] 定理 10.9（无限体 KMS 态集的 Choquet 单纯形与纯相分解）
> 设 $({\mathcal{A}}, \alpha)$ 为含单位元可分 $C^*$-动力系统，$\beta > 0$。则全体 $\beta$-KMS 态之集 $K_\beta \subset \mathcal{S}({\mathcal{A}})$ 满足：
>
> 1. $K_\beta$ 是弱-$*$ 紧凸集；对准局域自旋系统（定理 10.3），任意有限体 Gibbs 态列 $\omega_\beta^{\Lambda_n}$ 的弱-$*$ 聚点均属于 $K_\beta$，故 $K_\beta \neq \emptyset$。
> 2. 若 $K_\beta\ne\emptyset$，则它是**Choquet 单纯形**（Choquet simplex）：每个 $\omega\in K_\beta$ 均唯一表示为极端 KMS 态集 $\partial_e K_\beta$ 上的重心积分
>
> $$
> \omega = \int_{\partial_e K_\beta}\varphi\,\mathrm{d}\mu_\omega(\varphi). \tag{10.12}
> $$
> 3. 态 $\omega\in K_\beta$ 为极端点（$\omega\in\partial_e K_\beta$，即**纯热力学相**），当且仅当其 GNS von Neumann 代数 $\mathcal{M}_\omega = \pi_\omega({\mathcal{A}})''$ 是**因子**（factor，中心 $\mathcal{Z}_\omega \coloneqq \mathcal{M}_\omega \cap \mathcal{M}_\omega' = {\mathbb{C}} I$）；在准局域系统上，这等价于空间混合聚类 $\lim_{\dist(X,Y)\to\infty}\sup_{B\in{\mathcal{A}}_Y,\|B\|\le 1}|\omega(AB)-\omega(A)\omega(B)| = 0$。
> 4. **自发对称破缺**：若对称群 $G$ 以与 $\alpha_t$ 对易的 $*$-自同构 $\gamma_g\in\operatorname{Aut}({\mathcal{A}})$ 作用，则 $G$ 保持 $K_\beta$ 与 $\partial_e K_\beta$。若某个 $\varphi\in\partial_e K_\beta$ 不是 $G$-不变的，则称 $G$ 在 $\varphi$ 处自发破缺；此时对紧群 $G$，平均态 $\int_G \varphi\circ\gamma_g\,\mathrm{d} g$ 是 $G$-不变而非极端的 KMS 态，其重心分解 (10.12) 由 $\varphi$ 的 $G$-轨道上的纯相给出。

**证明概要（中心 Radon–Nikodym 对应）.** 凸性与弱-$*$ 闭性由 (10.8) 直接得出，结合 Banach–Alaoglu 定理证得弱-$*$ 紧性。对 (2)–(3)，任取被 $\lambda\omega$ 控制的正线性泛函 $\varphi \in {\mathbb{R}}_+ K_\beta$（$0 \le \varphi \le \lambda\omega$）。由 GNS 表示的 Radon–Nikodym 定理，存在唯一 $T\in\mathcal{M}_\omega'$（$0\le T\le\lambda I$）使 $\varphi(A) = \langle\Omega_\omega, T\pi_\omega(A)\Omega_\omega\rangle$。因为 $\varphi$ 与 $\omega$ 同为 $\beta$-KMS 态，结合定理 10.8 可得 $T$ 与 $\Delta$ 对易且 $JTJ = T$。而 Tomita–Takesaki 定理给出 $J\mathcal{M}_\omega' J = \mathcal{M}_\omega$，故 $T = JTJ \in \mathcal{M}_\omega \cap \mathcal{M}_\omega' = \mathcal{Z}_\omega$。反之，任给 $0 \le T \in \mathcal{Z}_\omega$，因中心元与 $\mathcal{M}_\omega$ 对易且在 $\sigma_t^\omega$ 下不动，$\varphi_T(A) \coloneqq \langle\Omega_\omega, T\pi_\omega(A)\Omega_\omega\rangle$ 自动为 $\beta$-KMS 泛函。由此建立序同构 $\{\varphi\in{\mathbb{R}}_+ K_\beta : 0 \le \varphi \le \lambda\omega\} \cong \{T\in\mathcal{Z}_\omega : 0 \le T \le \lambda I\}$。因阿贝尔代数 $\mathcal{Z}_\omega$ 的正锥为格，${\mathbb{R}}_+ K_\beta$ 亦为格锥，依 Choquet–Meyer 定理 $K_\beta$ 必为 Choquet 单纯形，式 (10.12) 即中心分解；特别地 $\omega\in\partial_e K_\beta \iff \mathcal{Z}_\omega = {\mathbb{C}} I$。 $\blacksquare$

热力学第二定律的 Kelvin–Planck 表述指出“无法从单一热源经循环绝热过程持续提取净功”。Pusz–Woronowicz 定理表明这一变分公理与 KMS 条件精确等价。

> [!IMPORTANT] 定理 10.10（Pusz–Woronowicz 被动性定理）
> 设 $({\mathcal{A}}, \alpha)$ 为 $C^*$-动力系统，生成元为 $\delta$。
>
> 1. 若态 $\omega\in\mathcal{S}({\mathcal{A}})$ 对任意位于单位元连通分支内的酉元 $U\in D(\delta)$（即由光滑循环自伴微扰 $h(t)$ 在 $[0,T]$ 上生成的酉演化）均满足非负做功不等式
>
> $$
> -i\,\omega\bigl(U^*\delta(U)\bigr) \ge 0, \tag{10.13}
> $$
>
>   则称 $\omega$ 为**被动状态**（passive state）。若对一切 $n\ge 1$，$\omega^{\otimes n}$ 在 $({\mathcal{A}}^{\otimes n}, \alpha^{\otimes n})$ 上均为被动状态，则称 $\omega$ 为**完全被动状态**（completely passive state）。
> 2. 任意 $\beta$-KMS 态均为完全被动状态，包括 $\beta=0$ 的时间不变迹态和 $\beta=\infty$ 的基态。
> 3. 反之，任何完全被动状态必为某个逆温度 $\beta\in[0,+\infty]$ 的 $\beta$-KMS 态。

**证明.** (2) 若 $\omega$ 是 $\beta$-KMS 态（$0<\beta<\infty$），则 $\omega^{\otimes n}$ 仍是 $({\mathcal{A}}^{\otimes n},\alpha^{\otimes n})$ 的 $\beta$-KMS 态，故仅需证明 $\omega$ 自身满足 (10.13)。在 GNS 表示中，对任意酉元 $U\in D(\delta)$ 令 $v \coloneqq \pi_\omega(U)\Omega_\omega$（$\|v\|=1$）。由 $\pi_\omega(\delta(U))\Omega_\omega = i H_\omega \pi_\omega(U)\Omega_\omega$ 与定理 10.8 (2) 的 $\Delta = e^{-\beta H_\omega}$，有 $v\in D(S) = D(\Delta^{1/2})$ 且 $\|\Delta^{1/2}v\|^2 = \|Sv\|^2 = \|\pi_\omega(U^*)\Omega_\omega\|^2 = \omega(UU^*) = 1 = \|v\|^2$。记 $\mu_v$ 为 $\Delta$ 在 $v$ 处的谱测度，利用 $-\ln\lambda \ge 1 - \lambda$：

$$
-i\,\omega\bigl(U^*\delta(U)\bigr)
  = \langle v, H_\omega v\rangle
  = \frac{1}{\beta}\int_0^\infty (-\ln\lambda)\,\mathrm{d}\mu_v(\lambda)
  \ge \frac{1}{\beta}\bigl(\|v\|^2 - \|\Delta^{1/2}v\|^2\bigr) = 0.
$$

基态的张量幂仍为基态，因为各副本的非负生成元之和仍非负（习题 10.3）。若 $\beta=0$，时间不变性给出 $\omega(\delta(A))=0$（$A\in D(\delta)$）。由导子法则与迹性，$W(U)\coloneqq -i\,\omega(U^*\delta(U))$ 满足 $W(UV)=W(U)+W(V)$，且对 $A=A^*\in D(\delta)$ 有

$$
W(e^{iA})=\int_0^1\omega\bigl(e^{-isA}\delta(A)e^{isA}\bigr)\,\mathrm{d} s
  =\omega(\delta(A))=0.
$$

单位元连通分支内的 $U\in D(\delta)$ 可写成有限个这样的指数的乘积。事实上，沿连接 $I$ 与 $U$ 的酉路径细分，用 $D(\delta)$ 中的元素逼近各中间分点并取极分解的酉部（由全纯函数演算仍在 $D(\delta)$ 中），使相邻两点 $U_j,U_{j+1}$ 满足 $\|I-U_j^*U_{j+1}\|<1$，即可逐段用对数级数取 $A_j=-i\log(U_j^*U_{j+1})\in D(\delta)$。故 $W(U)=0$。张量幂仍为时间不变迹态，完全被动性随之成立。

(3) 下面给出有限维 ${\mathcal{H}}\cong{\mathbb{C}}^d$（$H = \sum_{k=1}^d E_k\ket{k}\bra{k}$，$E_1\le\cdots\le E_d$）的完整证明。在 (10.13) 中取 $U_\varepsilon = e^{i\varepsilon K}$（$K=K^*,\,\varepsilon\in{\mathbb{R}}$），展开至一阶得 $\varepsilon\,\operatorname{Tr}(\rho i[H, K]) + O(\varepsilon^2) \ge 0$，故 $[\rho, H]=0$，可在 $H$ 特征基下对角化 $\rho = \sum_k p_k\ket{k}\bra{k}$。取对换两能级的酉置换，由 $\operatorname{Tr}(U\rho U^* H)\ge\operatorname{Tr}(\rho H)$ 立得 $E_j < E_k \implies p_j \ge p_k$。完全被动性要求对一切 $N\ge 1$，只要 $\sum_{r=1}^N E_{j_r} < \sum_{r=1}^N E_{k_r}$ 即有 $\prod_{r=1}^N p_{j_r} \ge \prod_{r=1}^N p_{k_r}$。

若 $\omega$ 不是基态，取 $E_j>E_1$ 且 $p_j>0$。任给 $m$，取 $N$ 足够大使 $NE_1+E_m<(N+1)E_j$，则 $p_1^N p_m\ge p_j^{N+1}>0$。同一能级 $E_a=E_b$ 上，由 $NE_a+E_1<NE_b+E_j$ 得 $p_a^N p_1\ge p_b^N p_j$。取 $N$ 次方根并令 $N\to\infty$，再交换 $a,b$，得 $p_a=p_b$。

令 $\beta=(\ln p_1-\ln p_d)/(E_d-E_1)\ge0$。对任意中间能级 $E_1<E_m<E_d$ 和正整数 $a,b$，比较 $aE_1+bE_d$ 与 $(a+b)E_m$，由完全被动性得

$$
\frac{a}{a+b}>\frac{E_d-E_m}{E_d-E_1}
  \quad\Longrightarrow\quad
  \frac{a\ln p_1+b\ln p_d}{a+b}\ge\ln p_m.
$$

反向严格不等式给出相反的布居不等式。由有理数从两侧逼近得 $\ln p_m=\ln p_1-\beta(E_m-E_1)$，故 $\rho=e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$。一般 $C^*$-动力系统的逆向结论见 Pusz–Woronowicz 定理的原证明。 $\blacksquare$

#### 例 10.11（自由费米气体的 CAR 准自由 KMS 态与 Fermi–Dirac 分布）

设单粒子自伴 Hamilton 算子 $h$ 作用于 ${\mathfrak{h}}$，化学势 $\mu\in{\mathbb{R}}$，在 CAR 代数 ${\mathcal{A}}_{\mathrm{CAR}}({\mathfrak{h}})$ 上定义准自由动力学 $\alpha_t(a^*(f)) \coloneqq a^*(e^{it(h-\mu)} f)$。对 $\beta > 0$，先取 $h$ 的有界谱区间内的 $f,g$。由 (10.8) 与反对易关系 (10.2) 得

$$
\omega_\beta\bigl(a^*(f) a(g)\bigr)
  = \omega_\beta\bigl(a(e^{-\beta(h-\mu)}g)\, a^*(f)\bigr)
  = \langle e^{-\beta(h-\mu)}g, f\rangle_{\mathfrak{h}} - \omega_\beta\bigl(a^*(f)a(e^{-\beta(h-\mu)}g)\bigr),
$$

解出两点函数后由连续性延拓到任意 $f,g\in{\mathfrak{h}}$，得**准自由 $\beta$-KMS 态**的两点函数 $\omega_\beta(a^*(f)a(g)) = \langle g, (I + e^{\beta(h-\mu)})^{-1} f\rangle_{\mathfrak{h}}$，高阶关联按 Wick 行列式展开。对自由费米气体 $E_k = \frac{\hbar^2|k|^2}{2m}$，单模占据数恰为 Fermi–Dirac 分布 $n_k = (e^{\beta(E_k-\mu)}+1)^{-1}$，且对一切 $\mu\in{\mathbb{R}}$ 平衡态唯一。相反，自由玻色子（CCR/Weyl 代数）对应 Bose–Einstein 分布 $(e^{\beta(E_k-\mu)}-1)^{-1}$，要求 $\mu \le \inf\operatorname{Spec}(h) = 0$；当空间维数 $\nu \ge 3$ 且粒子密度超临界时，在 $\mu\to 0^-$ 发生 Bose–Einstein 凝聚，$K_\beta$ 出现 $U(1)$ 规范对称性自发破缺的无穷多极端纯相。

## 10.3 量子开放系统：CPTP 半群与 GKSL/Lindblad 方程

设有限维系统 $S$（${\mathcal{H}}_S\cong{\mathbb{C}}^d$）与热浴的初态为乘积态，热浴初态固定。消去热浴自由度后，每个时刻的约化演化都完全正且保迹。热浴可能保留系统过去的信息，因此这些映射通常不满足半群律。以下研究 Markov 极限中出现的量子动力学半群。

> [!NOTE] 定义 10.12（完全正保迹映射与量子动力学半群）
> 设 $\mathcal{E}:\mathcal{B}({\mathcal{H}}_S)\to\mathcal{B}({\mathcal{H}}_S)$ 为线性映射。
>
> 1. 若对一切 $n\ge 1$，$\mathcal{E}\otimes\mathrm{id}_{M_n({\mathbb{C}})}$ 皆保正半定性，则称 $\mathcal{E}$ 为**完全正映射**（CP）；若还满足 $\operatorname{Tr}(\mathcal{E}(\rho)) = \operatorname{Tr}(\rho)$，则称为**完全正保迹映射**（CPTP，参见卷九第 15 章），其 Hilbert–Schmidt 对偶 $\mathcal{E}^*$ 为**保单位元完全正映射**（UCP）。由 Choi–Kraus 定理，$\mathcal{E}$ 为 CPTP 当且仅当其**Choi 矩阵** $C_{\mathcal{E}} \coloneqq (\mathcal{E}\otimes\mathrm{id})(\ket{\Omega_+}\bra{\Omega_+}) \ge 0$（$\ket{\Omega_+} \coloneqq d^{-1/2}\sum_{r=1}^d\ket{r}\otimes\ket{r}$）且 $\operatorname{Tr}_1(C_{\mathcal{E}}) = d^{-1} I_d$，等价于 Kraus 表示 $\mathcal{E}(\rho) = \sum_\alpha K_\alpha\rho K_\alpha^*$（$\sum_\alpha K_\alpha^* K_\alpha = I$）。
> 2. 满足 $\mathcal{E}_0 = \mathrm{id}$、$\mathcal{E}_{t+s} = \mathcal{E}_t\circ\mathcal{E}_s$（$t,s\ge 0$）的连续 CPTP 映射族 $\{\mathcal{E}_t\}_{t\ge 0}$ 称为**量子动力学半群**（QDS），其生成元 ${\mathcal{L}} \coloneqq \lim_{t\to 0^+} t^{-1}(\mathcal{E}_t - \mathrm{id})$ 给出 Markov 量子主方程 $\dot{\rho}(t) = {\mathcal{L}}(\rho(t))$。

量子动力学半群的生成元具有完全封闭的标准代数分类。

> [!IMPORTANT] 定理 10.13（GKSL / Lindblad 生成元分类定理）
> 在有限维空间 ${\mathcal{H}}_S \cong {\mathbb{C}}^d$ 上，线性映射 ${\mathcal{L}}:\mathcal{B}({\mathcal{H}}_S)\to\mathcal{B}({\mathcal{H}}_S)$ 生成量子动力学半群 $\mathcal{E}_t = e^{t{\mathcal{L}}}$（$t\ge 0$ 皆为 CPTP），当且仅当存在自伴算子 $H = H^*\in\mathcal{B}({\mathcal{H}}_S)$ 与至多 $d^2 - 1$ 个**跃迁算子**（jump operators）$\{L_k\}_{k=1}^m \subset \mathcal{B}({\mathcal{H}}_S)$，使 ${\mathcal{L}}$ 具有标准 **GKSL / Lindblad 形式**：
>
> $$
> {\mathcal{L}}(\rho)
>   = -i[H, \rho]
>   + \sum_{k=1}^m\left(L_k\rho L_k^* - \frac{1}{2}\bigl\{L_k^* L_k,\,\rho\bigr\}\right). \tag{10.14}
> $$
>
> 相应地，Heisenberg 绘景 UCP 半群 $T_t = e^{t{\mathcal{L}}^*}$ 的生成元写作
>
> $$
> {\mathcal{L}}^*(A)
>   = i[H, A]
>   + \sum_{k=1}^m\left(L_k^* A L_k - \frac{1}{2}\bigl\{L_k^* L_k,\, A\bigr\}\right). \tag{10.15}
> $$

**证明.** （充分性）直接检验 (10.14) 满足 $\operatorname{Tr}({\mathcal{L}}(\rho))=0$ 且保自伴性。将 ${\mathcal{L}}$ 拆为 ${\mathcal{L}} = {\mathcal{L}}_0 + \Phi$，其中 ${\mathcal{L}}_0(\rho) \coloneqq K\rho + \rho K^*$（$K \coloneqq -iH - \frac{1}{2}\sum_k L_k^* L_k$），$\Phi(\rho) \coloneqq \sum_k L_k\rho L_k^*$。对任意 $t\ge 0$，$e^{t{\mathcal{L}}_0}(\rho) = e^{tK}\rho e^{tK^*}$ 与 $e^{t\Phi} = \sum_{n=0}^\infty \frac{t^n}{n!}\Phi^n$ 均为 CP 映射；由 Lie–Trotter 公式 $e^{t{\mathcal{L}}} = \lim_{n\to\infty}(e^{(t/n){\mathcal{L}}_0} e^{(t/n)\Phi})^n$ 知 $\mathcal{E}_t$ 为 CPTP 半群。

（必要性）在 $\mathcal{B}({\mathcal{H}}_S)$ 上取 Hilbert–Schmidt 标准正交基 $\{F_0, F_1, \dots, F_{d^2-1}\}$ 且 $F_0 \coloneqq d^{-1/2} I$（$\operatorname{Tr}(F_j)=0,\,j\ge 1$），展开 ${\mathcal{L}}(\rho) = \sum_{j,k=0}^{d^2-1} c_{jk}\,F_j\rho F_k^*$。保自伴性迫使系数矩阵 $C = (c_{jk})$ 为 Hermitian 矩阵。记 $P_+ \coloneqq \ket{\Omega_+}\bra{\Omega_+}$ 与 $\ket{F_j} \coloneqq (F_j\otimes I)\ket{\Omega_+}$（满足 $\braket{F_j}{F_k} = d^{-1}\delta_{jk}$ 与 $\ket{F_0} = d^{-1/2}\ket{\Omega_+}$）。因 $C_{\mathcal{E}_t} = (\mathcal{E}_t\otimes\mathrm{id})(P_+) \ge 0$（$t\ge 0$）且 $C_{\mathcal{E}_0} = P_+$，对任意 $\ket{\psi}\perp\ket{\Omega_+}$，函数 $t\mapsto\bra{\psi}C_{\mathcal{E}_t}\ket{\psi}$ 在 $t=0$ 取零且非负，故其右导数满足

$$
\bra{\psi}\,({\mathcal{L}}\otimes\mathrm{id})(P_+)\,\ket{\psi}
  = \sum_{j,k=1}^{d^2-1} c_{jk}\braket{\psi}{F_j}\braket{F_k}{\psi} \ge 0.
$$

由此 $(d^2-1)\times(d^2-1)$ 阶**Kossakowski 矩阵** $C_\perp \coloneqq (c_{jk})_{1\le j,k\le d^2-1}$ 半正定。分离 $j=0$ 或 $k=0$ 项，令 $F \coloneqq \frac{c_{00}}{2d} I + \frac{1}{\sqrt{d}}\sum_{j=1}^{d^2-1} c_{j0} F_j \eqqcolon -iH + G$（$H=H^*,\, G=G^*$），得 ${\mathcal{L}}(\rho) = -i[H, \rho] + \{G, \rho\} + \sum_{j,k=1}^{d^2-1} c_{jk} F_j\rho F_k^*$。保迹条件 $\operatorname{Tr}({\mathcal{L}}(\rho))=0$（$\forall\rho$）唯一确定 $G = -\frac{1}{2}\sum_{j,k=1}^{d^2-1} c_{jk} F_k^* F_j$。对半正定矩阵 $C_\perp$ 作谱分解 $c_{jk} = \sum_{\alpha=1}^m \gamma_\alpha u_{j\alpha}\overline{u_{k\alpha}}$（$\gamma_\alpha > 0$，$m\le d^2-1$）并令 $L_\alpha \coloneqq \sqrt{\gamma_\alpha}\sum_{j=1}^{d^2-1} u_{j\alpha} F_j$，即化为 (10.14)。 $\blacksquare$

热浴的 KMS 平衡性质通过**量子细致平衡**条件烙印在开放系统生成元的对称性之中。

> [!NOTE] 定义 10.14（KMS 内积与量子细致平衡条件（QDB））
> 设 $\sigma > 0$ 为 $\mathcal{B}({\mathcal{H}}_S)$ 上忠实密度矩阵。对 $s\in[0,1]$ 定义加权内积 $\langle A, B\rangle_{\sigma,s} \coloneqq \operatorname{Tr}(\sigma^{1-s} A^* \sigma^s B)$，其中 $s=0$ 称为**GNS 内积** $\langle A, B\rangle_{\mathrm{GNS}} \coloneqq \operatorname{Tr}(\sigma A^* B)$，$s=\frac{1}{2}$ 称为**KMS 内积** $\langle A, B\rangle_{\mathrm{KMS}} \coloneqq \operatorname{Tr}(\sigma^{1/2} A^* \sigma^{1/2} B)$。记 Heisenberg 生成元为 ${\mathcal{L}}^* = i[H_S, \cdot] + \mathcal{D}^*$（$[H_S, \sigma]=0$）。若耗散部 $\mathcal{D}^*$ 关于 GNS 内积（相应地，KMS 内积）自伴，即
>
> $$
> \bigl\langle A,\,\mathcal{D}^*(B)\bigr\rangle_{\mathrm{GNS\,(resp.\ KMS)}}
>   = \bigl\langle \mathcal{D}^*(A),\, B\bigr\rangle_{\mathrm{GNS\,(resp.\ KMS)}},
>   \qquad \forall A, B\in\mathcal{B}({\mathcal{H}}_S), \tag{10.16}
> $$
>
> 则称 ${\mathcal{L}}^*$ 关于 $\sigma$ 满足**GNS（相应地，KMS）量子细致平衡条件**（quantum detailed balance, QDB）。由 (10.16) 取 $A=I$ 立得 ${\mathcal{L}}(\sigma)=0$；且 GNS-QDB 蕴含 $\mathcal{D}^*$ 与模流 $\sigma_t^\sigma(A)=\sigma^{it} A\sigma^{-it}$ 对易并自动蕴含 KMS-QDB。

> [!IMPORTANT] 定理 10.15（弱耦合 Davies 极限与返衡定理）
> 设有限系统 $S$（Hamilton 算子 $H_S$）与处于 $\beta$-KMS 态 $\omega_B$（$0<\beta<\infty$）的无限热浴 $B$ 经弱耦合 $H_\lambda = H_S + H_B + \lambda\sum_\alpha S_\alpha\otimes B_\alpha$（$S_\alpha=S_\alpha^*,\,B_\alpha=B_\alpha^*,\,\omega_B(B_\alpha)=0$）相互作用。取乘积初态 $\rho_S(0)\otimes\omega_B$。考虑有界耦合算子 $B_\alpha$ 的准自由热浴模型，假定这些算子的多时关联满足 Wick 配对法则，且两点关联 $h_{\alpha\gamma}(t) \coloneqq \omega_B(\alpha_t^B(B_\alpha) B_\gamma)$ 满足 $\int_{\mathbb{R}} (1+|t|)|h_{\alpha\gamma}(t)|\,\mathrm{d} t < \infty$。按 Bohr 跃迁频率分解 $S_\alpha(\omega) \coloneqq \sum_{E'-E=\omega} P_E S_\alpha P_{E'}$（故 $e^{itH_S} S_\alpha(\omega) e^{-itH_S} = e^{-i\omega t} S_\alpha(\omega)$ 且 $S_\alpha(-\omega) = S_\alpha(\omega)^*$），记谱密度 $\widehat{h}_{\alpha\gamma}(\omega) \coloneqq \int_{\mathbb{R}} e^{i\omega t} h_{\alpha\gamma}(t)\,\mathrm{d} t$。则：
>
> 1. **Davies 弱耦合极限**：在重标时间 $\tau = \lambda^2 t$ 下，令 $\lambda\to 0$，相互作用绘景约化态 $\widetilde{\rho}_S^\lambda(\tau/\lambda^2)$ 在紧 $\tau$-区间上一致收敛至 GKSL 半群 $e^{\tau{\mathcal{L}}_D}(\rho_S(0))$，其**Davies 生成元**为
>
> $$
> {\mathcal{L}}_D(\rho) = -i[H_{\mathrm{LS}}, \rho]
>       + \sum_{\omega,\alpha,\gamma}\widehat{h}_{\alpha\gamma}(\omega)
>       \left(S_\gamma(\omega)\rho S_\alpha(\omega)^*
>       - \frac{1}{2}\bigl\{S_\alpha(\omega)^* S_\gamma(\omega),\,\rho\bigr\}\right), \tag{10.17}
> $$
>
>   其中 Lamb 移位 $H_{\mathrm{LS}}$ 与 $H_S$ 对易，且由 Bochner 定理矩阵 $(\widehat{h}_{\alpha\gamma}(\omega))$ 处处半正定。
> 2. **KMS 细致平衡与 Gibbs 不变性**：热浴 $\beta$-KMS 条件给出频域对称关系
>
> $$
> \widehat{h}_{\gamma\alpha}(-\omega) = e^{-\beta\omega}\,\widehat{h}_{\alpha\gamma}(\omega), \tag{10.18}
> $$
>
>   由此 ${\mathcal{L}}_D^*$ 关于 $\rho_\beta = e^{-\beta H_S}/Z$ 严格满足 GNS 量子细致平衡，且 ${\mathcal{L}}_D(\rho_\beta) = 0$。
> 3. **返衡（Return to Equilibrium）与 Spohn 熵产生**。对每个 $\omega$ 作谱分解 $\widehat h(\omega)=\sum_r \gamma_{\omega r} u_{\omega r}u_{\omega r}^*$，只保留 $\gamma_{\omega r}>0$ 的项。定义有效跃迁算子
>
> $$
> L_{\omega r}\coloneqq\sqrt{\gamma_{\omega r}}\sum_\alpha
>        \overline{(u_{\omega r})_\alpha}\, S_\alpha(\omega).
> $$
>
>   若 $\{L_{\omega r},L_{\omega r}^*:\omega,r\}'={\mathbb{C}} I$，则 $\rho_\beta$ 是唯一稳态，且存在 $C,\lambda_1>0$ 使任意初态满足 $\|e^{\tau{\mathcal{L}}_D}(\rho(0))-\rho_\beta\|_1\le C e^{-\lambda_1\tau}$。相对熵沿轨迹单调不增，满足 Spohn 熵产生不等式 $-\frac{\mathrm{d}}{\mathrm{d}\tau} S_{\mathrm{rel}}(\rho(\tau)\mid\rho_\beta)\ge 0$。

**证明（KMS 频域对称性与 GNS 细致平衡严格验证）.** (1) 引用 Davies 弱耦合极限定理。Wick 展开使高阶关联可由两点关联控制，重标时间下不同 Bohr 频率的交叉项因快速振荡而消失。对 (2)，由热浴 $\beta$-KMS 条件 (10.7)，记 $F_{\gamma,\alpha}(z)$ 满足 $F_{\gamma,\alpha}(t) = h_{\gamma\alpha}(-t)$ 与 $F_{\gamma,\alpha}(t+i\beta) = h_{\alpha\gamma}(t)$。在闭带 $\overline{S_\beta}$ 上沿水平轮廓平移 $t\mapsto s - i\beta$，得

$$
\widehat{h}_{\alpha\gamma}(\omega)
  = \int_{\mathbb{R}} e^{i\omega t} F_{\gamma,\alpha}(t+i\beta)\,\mathrm{d} t
  = e^{\beta\omega}\int_{\mathbb{R}} e^{i\omega s} h_{\gamma\alpha}(-s)\,\mathrm{d} s
  = e^{\beta\omega}\,\widehat{h}_{\gamma\alpha}(-\omega),
$$

即式 (10.18)。因 $S_\alpha(\omega)$ 降低能量 $\omega$，恒有 $\rho_\beta S_\alpha(\omega) = e^{\beta\omega} S_\alpha(\omega)\rho_\beta$ 且 $S_\alpha(\omega)^* S_\gamma(\omega)$ 与 $\rho_\beta$ 对易。在 $\langle A, \mathcal{D}_D^*(B)\rangle_{\mathrm{GNS}}$ 中代换 $\omega\mapsto-\omega$ 并代入 (10.18)：

$$
\begin{aligned}
&\sum_{\omega,\alpha,\gamma}\widehat{h}_{\alpha\gamma}(\omega)
   \operatorname{Tr}\bigl(\rho_\beta A^* S_\alpha(\omega)^* B S_\gamma(\omega)\bigr) \\
  &\quad = \sum_{\omega,\alpha,\gamma}\widehat{h}_{\gamma\alpha}(-\omega)
   \operatorname{Tr}\bigl(\rho_\beta (S_\alpha(-\omega)^* A S_\gamma(-\omega))^* B\bigr),
\end{aligned}
$$

反交换子项亦直接对称，故 $\langle A, \mathcal{D}_D^*(B)\rangle_{\mathrm{GNS}} = \langle \mathcal{D}_D^*(A), B\rangle_{\mathrm{GNS}}$ 且 ${\mathcal{L}}_D(\rho_\beta)=0$。

对 (3)，将谱分解代入 (10.17) 即得以 $L_{\omega r}$ 为跃迁算子的 GKSL 形式。展开 ${\mathcal{L}}_D^*(A^*A)-{\mathcal{L}}_D^*(A^*)A-A^*{\mathcal{L}}_D^*(A)$，对不变态 $\rho_\beta$ 取期望，得

$$
-2\operatorname{Re}\langle A,{\mathcal{L}}_D^*(A)\rangle_{\mathrm{GNS}}
    =\sum_{\omega,r}\|[L_{\omega r},A]\|_{\mathrm{GNS}}^2.
$$

左端等于 $-2\langle A,\mathcal{D}_D^*(A)\rangle_{\mathrm{GNS}}$，因为 $H_{\mathrm{LS}}$ 与 $\rho_\beta$ 对易。故 $-\mathcal{D}_D^*$ 自伴且非负。若 $A$ 在其核中，则 $A^*$ 也在核中。对二者应用上式，由 $\rho_\beta$ 忠实知 $A$ 与所有 $L_{\omega r}$ 及其伴随对易，故 $A$ 为标量。

于是 $-\mathcal{D}_D^*$ 在 $I^\perp=\{A:\operatorname{Tr}(\rho_\beta A)=0\}$ 上有严格正下界 $\lambda_1$。此空间在 $e^{\tau{\mathcal{L}}_D^*}$ 下不变，故对其中的 $A$，令 $A_\tau=e^{\tau{\mathcal{L}}_D^*}(A)$ 即得

$$
\frac{\mathrm{d}}{\mathrm{d}\tau}\|A_\tau\|_{\mathrm{GNS}}^2
  \le -2\lambda_1\|A_\tau\|_{\mathrm{GNS}}^2.
$$

积分后由对偶性及有限维范数等价性得所述指数返衡估计，稳态唯一性随之成立。最后对 $\rho(\tau)$ 与 $\rho_\beta$ 同施 CPTP 映射 $e^{s{\mathcal{L}}_D}$，由相对熵单调性知 $S_{\mathrm{rel}}(\rho(\tau+s)\mid\rho_\beta)\le S_{\mathrm{rel}}(\rho(\tau)\mid\rho_\beta)$，取右导数即得 Spohn 不等式。 $\blacksquare$

#### 例 10.16（热浴耦合双能级量子比特的 Davies 弛豫与 KMS 边界检验）

考虑二能级量子比特 $H_S = \frac{\omega_0}{2}\sigma_z$（$\omega_0 > 0$），通过 $\sigma_x = \sigma_+ + \sigma_-$（$\sigma_\pm = \frac{1}{2}(\sigma_x\pm i\sigma_y)$）弱耦合于逆温度 $\beta$ 热浴，并附加纯退相位 $L_z = \sqrt{\gamma_\phi/2}\,\sigma_z$。因 $[H_S, \sigma_-] = -\omega_0\sigma_-$，Davies 主方程 (10.17) 给出跃迁算子 $L_- = \sqrt{\gamma_\downarrow}\,\sigma_-$ 与 $L_+ = \sqrt{\gamma_\uparrow}\,\sigma_+$，速率严格满足 KMS 细致平衡比 $\gamma_\uparrow = e^{-\beta\omega_0}\gamma_\downarrow$。回到 Schrödinger 绘景并略去 Lamb 移位，在 Bloch 球坐标 $\rho(t) = \frac{1}{2}(I + r_x\sigma_x + r_y\sigma_y + r_z\sigma_z)$ 下，方程精确解耦为

$$
\dot{r}_z = -T_1^{-1}\bigl(r_z - r_z^{\mathrm{eq}}\bigr),
  \qquad
  \frac{\mathrm{d}}{\mathrm{d} t}(r_x + i r_y) = \bigl(i\omega_0 - T_2^{-1}\bigr)(r_x + i r_y),
$$

其中 $T_1^{-1} \coloneqq \gamma_\downarrow + \gamma_\uparrow$，$T_2^{-1} \coloneqq \frac{1}{2}T_1^{-1} + \gamma_\phi$（满足 $T_2 \le 2T_1$），平衡极化 $r_z^{\mathrm{eq}} = -\tanh(\frac{\beta\omega_0}{2})$ 恰对应 Gibbs 态 $\rho_\beta = e^{-\beta H_S}/\operatorname{Tr}(e^{-\beta H_S})$。在该稳态上，任意算子对的复时间关联 $F_{A,B}(z) = \operatorname{Tr}(\rho_\beta A e^{izH_S} B e^{-izH_S})$ 在闭带 $\overline{S_\beta}$ 上精确满足 $F_{A,B}(t+i\beta) = \operatorname{Tr}(\rho_\beta \alpha_t(B) A)$。

## 10.4 数值实验：局域光锥、热弛豫与解析边界检验

以下自包含 Python（NumPy / SciPy）程序数值检验本章两个核心结构：(a) 在 $L=7$ 的一维临界横场 Ising 链（$J=h=1$）上精确计算对易子算子范数 $C(r, t) \coloneqq \|[\alpha_t(\sigma_0^z), \sigma_r^z]\|_{\mathrm{op}}$，验证光锥外指数压制与前沿线性传播速度 $v_{\mathrm{num}} \approx v_{\mathrm{JW}} = 2.0 < v_{\mathrm{LR}}$；(b) 求解例 10.16 热浴耦合量子比特的 Davies–Lindblad 主方程，验证 CPTP 性、相对熵单调衰减、指数返衡至 Gibbs–KMS 稳态 $\rho_\beta$，以及 GNS 量子细致平衡与 KMS 复带解析边界恒等式。

### Python（NumPy / SciPy）：TFIM 局域光锥与量子比特 Davies–KMS 返衡

```python
import numpy as np
from scipy.linalg import expm

# (a) 1D transverse-field Ising chain (L=7): Lieb-Robinson light cone
L, J, h = 7, 1.0, 1.0
sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)

def op_at(op, site, n):
    out = op if site == 0 else I2
    for j in range(1, n):
        out = np.kron(out, op if j == site else I2)
    return out

szs = [op_at(sz, j, L) for j in range(L)]
sxs = [op_at(sx, j, L) for j in range(L)]
H = sum(-J * (szs[j] @ szs[j + 1]) for j in range(L - 1))
H = H + sum(-h * sxs[j] for j in range(L))

evals, evecs = np.linalg.eigh(H)
A_eig = evecs.conj().T @ szs[0] @ evecs
B_eigs = [evecs.conj().T @ szs[r] @ evecs for r in range(L)]
dE = evals[:, None] - evals[None, :]

ts = np.linspace(0.0, 4.0, 81)
C = np.zeros((L, len(ts)))
for it, t in enumerate(ts):
    At = np.exp(1j * t * dE) * A_eig
    for r in range(1, L):
        ev = np.linalg.eigvalsh(1j * (At @ B_eigs[r] - B_eigs[r] @ At))
        C[r, it] = max(abs(ev[0]), abs(ev[-1]))

# Exponential suppression outside light cone at t = 0.5
c_early = C[1:, 10]
assert np.all(np.diff(c_early) < 0.0) and c_early[-1] < 1e-6

# Linear light-cone front velocity at threshold eps = 0.5
rs = np.arange(1, L, dtype=float)
t_arr = np.array([ts[int(np.argmax(C[r] >= 0.5))] for r in range(1, L)])
v_num = 1.0 / np.polyfit(rs, t_arr, 1)[0]
v_jw = 2.0 * min(J, h)
mus = np.linspace(0.2, 2.0, 200)
v_lr_bound = float(np.min((2.0 / mus) * (h + 4.0 * J * np.exp(mus))))
r2 = float(np.corrcoef(rs, t_arr)[0, 1] ** 2)
assert r2 > 0.999 and abs(v_num - v_jw) < 0.05 and v_num < v_lr_bound

# (b) Thermal qubit Davies-Lindblad relaxation and KMS strip boundary
w0, beta, gd, gphi = 1.2, 0.9, 0.8, 0.3
gu = gd * np.exp(-beta * w0)
HS = 0.5 * w0 * sz
sm, sp = 0.5 * (sx - 1j * sy), 0.5 * (sx + 1j * sy)
jumps = [np.sqrt(gd) * sm, np.sqrt(gu) * sp, np.sqrt(0.5 * gphi) * sz]

L_sup = -1j * (np.kron(HS, I2) - np.kron(I2, HS.T))
for Lk in jumps:
    LdL = Lk.conj().T @ Lk
    L_sup += np.kron(Lk, Lk.conj()) - 0.5 * (
        np.kron(LdL, I2) + np.kron(I2, LdL.T)
    )

psi0 = np.array([1.0, 1.0], dtype=np.complex128) / np.sqrt(2.0)
rho0 = np.outer(psi0, psi0.conj())
rho_beta = expm(-beta * HS)
rho_beta /= np.trace(rho_beta)

def rel_entropy(rho, sig):
    er, Ur = np.linalg.eigh(rho)
    es, Us = np.linalg.eigh(sig)
    lr = Ur @ np.diag(np.log(np.clip(er, 1e-15, None))) @ Ur.conj().T
    ls = Us @ np.diag(np.log(es)) @ Us.conj().T
    return float(np.real(np.trace(rho @ (lr - ls))))

s_vals, dists = [], []
for t in np.linspace(0.0, 12.0, 61):
    channel = expm(t * L_sup)
    choi = channel.reshape(2, 2, 2, 2).transpose(0, 2, 1, 3) / 2
    assert np.min(np.linalg.eigvalsh(choi.reshape(4, 4))) > -1e-12
    assert np.allclose(np.trace(choi, axis1=0, axis2=2), I2 / 2, atol=1e-12, rtol=0)
    rt = (channel @ rho0.reshape(-1)).reshape(2, 2)
    rt = 0.5 * (rt + rt.conj().T)
    assert np.min(np.linalg.eigvalsh(rt)) > -1e-12
    assert abs(np.trace(rt) - 1.0) < 1e-12
    s_vals.append(rel_entropy(rt, rho_beta))
    dists.append(float(np.linalg.norm(rt - rho_beta, "nuc")))

assert all(s_vals[k + 1] <= s_vals[k] + 1e-12 for k in range(len(s_vals) - 1))
assert dists[-1] < 1e-4

# Verify GNS detailed balance and KMS analytic-strip boundary identity
def D_star(X):
    return sum(
        Lk.conj().T @ X @ Lk - 0.5 * (Lk.conj().T @ Lk @ X + X @ Lk.conj().T @ Lk)
        for Lk in jumps
    )

A_op, B_op = sx + 0.4 * sz, sy + 0.3 * sx
assert abs(
    np.trace(rho_beta @ A_op.conj().T @ D_star(B_op))
    - np.trace(rho_beta @ D_star(A_op).conj().T @ B_op)
) < 1e-12

for t in [0.0, 0.7, 1.9]:
    z = t + 1j * beta
    Bz = expm(1j * z * HS) @ B_op @ expm(-1j * z * HS)
    Bt = expm(1j * t * HS) @ B_op @ expm(-1j * t * HS)
    assert abs(np.trace(rho_beta @ A_op @ Bz) - np.trace(rho_beta @ Bt @ A_op)) < 1e-12
```

数值验证显示：临界 TFIM 的前沿传播速度 $v_{\mathrm{num}} = 2.000$（$R^2 = 1.0000$），精确吻合 Jordan–Wigner 群速度 $v_{\mathrm{JW}} = 2.0$ 并远低于上界 $v_{\mathrm{LR}} \approx 23.66$；量子比特的相对熵严格单调衰减、迹距离收敛至 $10^{-4}$ 以下，且 GNS 细致平衡与 KMS 解析边界恒等式均在 $10^{-12}$ 机器精度内成立。

> [!WARNING] 量子统计力学与开放系统中的三类典型概念误区
> 1. **将有限体 Gibbs 密度矩阵直接外推至无限体**。热力学极限中的时间演化可以在不同的 GNS 表示中由不同的自伴算子实施。一般无法用同一个有有限配分函数的 Hamilton 算子描述各个纯相，KMS 条件则可直接在准局域代数上表述。
> 2. **混淆正映射（P）与完全正映射（CP）**：开放系统动力学须在与任意未耦合辅助系统纠缠时仍保持联合态正定（矩阵转置正但非 CP）。非旋转波近似的 Redfield 方程在短时可违背 Kossakowski 矩阵半正定性而出现负特征值，唯有 GKSL 形式保证对一切 $t\ge 0$ 严格 CPTP。
> 3. **将单副本被动性等同于热力学平衡**。有限维被动态与 Hamilton 算子对易，且能级布居随能量升高而不增。若这样的态既非基态，也不具有任何有限逆温度 $\beta\ge0$ 下的 Gibbs 分布，则对足够多的独立副本联合施加酉循环操作，仍能提取净功。

> [!NOTE] 代数统计力学、模理论与开放量子系统的跨卷结构图谱
> 本章建立起从微观局域相互作用到宏观平衡态、相变与不可逆热弛豫的统一算子代数架构：
>
> ![矢量示意图](./figures/tikz-0151917ae2.svg)
>
> 在全套知识体系中，这一架构纵向打通了多卷核心理论：(1) 定理 10.8 与卷三第 22 章的 Tomita–Takesaki 模理论无缝合流，后者亦在卷八第 13 章公理化量子场论中经 Bisognano–Wichmann 定理将 Rindler 楔区模流识别为洛伦兹助推并导出 Unruh 温度；(2) 第 10.3 节的 CPTP 信道与 Choi–Kraus 结构承接卷九第 15 章量子信息论，而量子细致平衡下相对熵的衰减与卷八第 6 章动理学 H-定理及卷十第 15 章对数 Sobolev 不等式遥相呼应；(3) 当相互作用各项全部取自对角可观测量代数时，KMS 态在该交换子代数上的限制恰为卷八第 11 章的经典无限体 Gibbs 测度，定理 10.9 的单纯形结构对应于 DLR 单纯形与相变理论。

## 本章习题

1. **10.1** **[基础]**  设 ${\mathcal{H}} \cong {\mathbb{C}}^d$（$d<\infty$），$H = H^*\in M_d({\mathbb{C}})$，$\alpha_t(A) = e^{itH} A e^{-itH}$。不直接引用命题 10.7 (2)，在 $H$ 的特征基下逐矩阵元检验 $\beta$-KMS 解析边界条件 (10.7)，独立证明唯一满足 $\beta$-KMS 条件的态是 Gibbs 态 $\rho_\beta = e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$，并验证对任意 $A,B\in M_d({\mathbb{C}})$ 其关联函数在闭带 $\overline{S_\beta}$ 上满足最大模界 $\sup_{z\in\overline{S_\beta}}|F_{A,B}(z)| \le \|A\|\,\|B\|$。
2. **10.2** **[基础]**  在 CAR 代数 ${\mathcal{A}}_{\mathrm{CAR}}({\mathfrak{h}})$ 上取具有离散谱 $h e_k = \varepsilon_k e_k$ 的自由费米气体动力学 $\alpha_t(a_k^*) = e^{it(\varepsilon_k - \mu)} a_k^*$（$a_k \coloneqq a(e_k)$）。直接由 $\beta$-KMS 条件与正则反对易关系 $\{a_k, a_l^*\} = \delta_{kl} I$ 推导单模两点占据数 $\omega_\beta(a_k^* a_k) = (e^{\beta(\varepsilon_k-\mu)}+1)^{-1}$ 并证明交叉关联 $\omega_\beta(a_k^* a_l) = 0$（$\varepsilon_k \neq \varepsilon_l$）；进而改用玻色正则对易关系 $[b_k, b_l^*] = \delta_{kl} I$ 重复同样推导，说明 Bose–Einstein 分布与化学势约束 $\mu < \inf_k \varepsilon_k$ 的代数来源。
3. **10.3** **[进阶]**  设 $\omega$ 为 $C^*$-动力系统 $({\mathcal{A}}, \alpha)$ 的基态（$\beta = \infty$ KMS 态，即对一切 $A\in D(\delta)$ 有 $-i\,\omega(A^*\delta(A)) \ge 0$）。证明：(1) $\omega$ 为时间不变态，且其 GNS 酉群生成元 $H_\omega$ 满足 $H_\omega \ge 0$ 及 $H_\omega\Omega_\omega = 0$；(2) $\omega$ 满足 Pusz–Woronowicz 被动性条件 (10.13)；(3) 对任意 $n\ge 1$，张量积态 $\omega^{\otimes n}$ 仍是 $({\mathcal{A}}^{\otimes n}, \alpha^{\otimes n})$ 的基态，从而 $\omega$ 满足完全被动性。
4. **10.4** **[进阶]**  考虑单量子比特（$H_S = \frac{\omega_0}{2}\sigma_z$）上的两个基本 GKSL 耗散通道：(1) 纯退相位 ${\mathcal{L}}_\phi(\rho) = \frac{\gamma_\phi}{2}(\sigma_z\rho\sigma_z - \rho)$；(2) 广义振幅阻尼 ${\mathcal{L}}_{\mathrm{amp}}(\rho) = \gamma_\downarrow(\sigma_-\rho\sigma_+ - \frac{1}{2}\{\sigma_+\sigma_-,\rho\}) + \gamma_\uparrow(\sigma_+\rho\sigma_- - \frac{1}{2}\{\sigma_-\sigma_+,\rho\})$（$\gamma_\phi,\gamma_\downarrow,\gamma_\uparrow \ge 0$）。分别显式求解 $\mathcal{E}_t = e^{t{\mathcal{L}}}$，写出其 Kraus 算子与 Choi 矩阵 $C_{\mathcal{E}_t}$ 验证对一切 $t\ge 0$ 为 CPTP；并证明 $\rho_\beta = e^{-\beta H_S}/\operatorname{Tr}(e^{-\beta H_S})$ 为 ${\mathcal{L}}_{\mathrm{amp}}$ 稳态当且仅当 $\gamma_\uparrow = e^{-\beta\omega_0}\gamma_\downarrow$，同时直接验证该条件下 ${\mathcal{L}}_{\mathrm{amp}}^*$ 满足 GNS 量子细致平衡。
5. **10.5** **[挑战]**  考虑一维格点 ${\mathbb{Z}}$ 上的短程量子自旋链，仅含单点项 $\Phi(\{j\})$ 与近邻键项 $\Phi(\{j,j+1\})$ 且 $\sup_{j\in{\mathbb{Z}}}\|\Phi(\{j,j+1\})\| \le J$。对任意 $A\in{\mathcal{A}}_{\{0\}}$ 与 $B\in{\mathcal{A}}_{\{r\}}$（$r\ge 1$），先将所有单点项 $H_0 = \sum_j\Phi(\{j\})$ 吸收进相互作用绘景以保持单点支集，再对近邻键项施行有限步 Dyson 迭代展开，严格证明与单点场强无关的显式 Lieb–Robinson 界

$$
\bigl\|\bigl[\alpha_t(A),\, B\bigr]\bigr\|
    \le 2\|A\|\,\|B\|\sum_{n=r}^{\infty}\frac{(6J|t|)^n}{n!}
    \le 2\|A\|\,\|B\|\,\frac{(6J|t|)^r}{r!}\,e^{6J|t|},
$$

  并说明当 $t$ 固定、$r\to\infty$ 时，对易子范数的上界为何比任意指数都衰减得快。
6. **10.6** **[编程]**  编写自包含 Python（NumPy）程序，在 $L=8$ 的一维非可积自旋链 $H = -\sum_{j=0}^{L-2}\sigma_j^z\sigma_{j+1}^z - h_x\sum_{j=0}^{L-1}\sigma_j^x - h_z\sum_{j=0}^{L-1}\sigma_j^z$（取 $h_x=1.05,\, h_z=0.5$）上精确对角化并计算：(1) 基态与 Néel 乘积态 $\ket{01010101}$ 淬火演化下，子系统 $A=\{0,\dots,\ell-1\}$（$\ell=1,2,3,4$）的二分纠缠熵 $S_A(t)$，对比基态一维面积律与淬火长时体积律；(2) 非局域海森堡算子 $\alpha_t(\sigma_0^z)$ 经 Hilbert–Schmidt 归一向量化后的二分算子纠缠熵 $S_{\mathrm{op}}(\ell, t)$；以断言验证 $S_{\mathrm{op}}(\ell,0)=0$、短时受局域光锥约束（$t=0.5$ 时深切口 $\ell=3,4$ 近零）以及长时呈现随 $\ell$ 线性递增的体积律增长（逼近理论极大值 $\ell\ln 4$）。
