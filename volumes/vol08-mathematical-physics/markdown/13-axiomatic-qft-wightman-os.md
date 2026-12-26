# 第 13 章 公理化量子场论：Wightman 公理、Osterwalder–Schrader 重构与散射

> [!TIP] 在缓增分布与欧氏随机场之间建立严格相对论量子场公理桥梁
> 将狭义相对论的 Poincaré 对称性与量子力学的 Hilbert 空间框架结合，会产生远比有限自由度量子力学（第 7 章）深刻的分析障碍：单粒子相对论波函数难以维持局域概率守恒，而自由量子场在时空单点处的涨落具有紫外发散，致使场量 $\phi(x)$ 不再是逐点算子，而必须是**算子值缓增分布**（operator-valued tempered distribution，卷三第 9 章）。
>
> 本章系统建立相对论量子场论的三大严格公理体系及其内在桥梁：(1) 从 Wigner 诱导表示分类与自由场 Fock 构造出发，建立闵可夫斯基时空上的 Wightman 公理体系与重构定理，经 Bargmann–Hall–Wightman 解析管域延拓与 Jost 点严格导出 CPT 定理与自旋–统计定理；(2) 通过 Wick 旋转过渡到欧氏时空，建立 Schwinger 分布的 Osterwalder–Schrader（OS）公理与反射正性重构定理，并阐明其与 Nelson 欧氏 Markov 场的包含关系与差异；(3) 以 Haag 无相互作用定理揭示无限自由度下 Stone–von Neumann 唯一性的失效，在孤立质量壳假设下建立 Haag–Ruelle 散射理论与 LSZ 约化公式，最后转入 Haag–Kastler 局域 von Neumann 代数网（卷三第 13 章），完整证明 Reeh–Schlieder 真空循环分离定理与 Bisognano–Wichmann 定理，从而将 Rindler 楔区模流与 Unruh 热效应精准衔接至第 10 章的 KMS 平衡态理论。

## 13.1 Poincaré 群表示、自由场与 Wightman 公理

全章在四维闵可夫斯基时空 ${\mathbb{R}}^{1,3}$ 上采用度规符号 $\eta = \operatorname{diag}(+1,-1,-1,-1)$，内积写作 $x\cdot y \coloneqq x^0 y^0 - \mathbf{x}\cdot\mathbf{y}$、$x^2 \coloneqq x\cdot x$，并取自然单位 $\hbar = c = 1$（二维或一般 $d$ 维情形将另行注明）。记正时固有 Lorentz 群为 $L_+^\uparrow \coloneqq \mathrm{SO}_0(1,3)$，正时固有 Poincaré 群为 $\mathcal{P}_+^\uparrow \coloneqq {\mathbb{R}}^{1,3}\rtimes L_+^\uparrow$。由于量子态空间为射影 Hilbert 空间，由 Bargmann 提升定理，连续射影酉表示等价于泛覆盖群

$$
\widetilde{\mathcal{P}}_+^\uparrow \coloneqq {\mathbb{R}}^{1,3}\rtimes \mathrm{SL}(2,{\mathbb{C}})
$$

的强连续真正酉表示，其中覆盖同态 $\Lambda : \mathrm{SL}(2,{\mathbb{C}})\to L_+^\uparrow$ 由 $\mathrm{SL}(2,{\mathbb{C}})$ 在 $2\times 2$ Hermite 矩阵 $X = x^0\sigma^0 + \sum_{j=1}^3 x^j\sigma^j$ 上的共轭作用 $X \mapsto A X A^\dagger$ 诱导（$\sigma^0 = I_2$，$\sigma^{1,2,3}$ 为 Pauli 矩阵）。记开前光锥与闭前光锥分别为 $V_+ \coloneqq \{p\in{\mathbb{R}}^{1,3} : p^2 > 0,\ p^0 > 0\}$、$\overline{V}_+ \coloneqq \{p\in{\mathbb{R}}^{1,3} : p^2 \ge 0,\ p^0 \ge 0\}$。

> [!IMPORTANT] 定理 13.1（Wigner 不可约酉表示分类）
> 设 $U : \widetilde{\mathcal{P}}_+^\uparrow \to \mathcal{U}({\mathcal{H}})$ 为不可约强连续酉表示，其时空平移子群生成元四动量 $P^\mu$（$U(a, I) = e^{i P\cdot a}$）满足正能条件 $\operatorname{Spec}(P) \subset \overline{V}_+$。按 $P^\mu$ 联合谱测度所集中的 $\mathrm{SL}(2,{\mathbb{C}})$ 轨道 $\mathcal{O}$，全部物理不可约酉表示由 Mackey 诱导表示唯一分类如下：
>
> 1. **有质量粒子（$m > 0$）**：轨道为上质量双曲面 $H_m^+ \coloneqq \{p\in{\mathbb{R}}^{1,3} : p^2 = m^2,\ p^0 > 0\}$，取参考动量 $p_* = (m,0,0,0)$，其**小群**（little group）为 $\mathrm{SU}(2)$（$\mathrm{SO}(3)$ 的二重覆盖）。不可约表示由质量 $m > 0$ 与**自旋**（spin）$s \in \frac{1}{2}{\mathbb{Z}}_{\ge 0}$ 标记，实现在 ${\mathcal{H}}_{m,s} \coloneqq L^2(H_m^+, \mathrm{d}\mu_m; {\mathbb{C}}^{2s+1})$ 上，其中 Lorentz 不变测度与壳上能量为
>
> $$
> \mathrm{d}\mu_m(p) \coloneqq \frac{\mathrm{d}^3\mathbf{p}}{(2\pi)^3 2\omega_{\mathbf{p}}}, \qquad \omega_{\mathbf{p}} \coloneqq \sqrt{|\mathbf{p}|^2 + m^2}. \tag{13.1}
> $$
>
>   选取可测截面 $p \mapsto L_p \in \mathrm{SL}(2,{\mathbb{C}})$ 使 $\Lambda(L_p)p_* = p$，则表示作用为
>
> $$
> \bigl(U(a,A)\psi\bigr)(p) = e^{i p\cdot a}\,D^{(s)}\!\bigl(W(A,p)\bigr)\psi\bigl(\Lambda(A)^{-1}p\bigr), \tag{13.2}
> $$
>
>   其中**Wigner 旋转**为 $W(A,p) \coloneqq L_p^{-1} A L_{\Lambda(A)^{-1}p} \in \mathrm{SU}(2)$，$D^{(s)}$ 为 $\mathrm{SU}(2)$ 的 $(2s+1)$ 维不可约表示。
> 2. **无质量粒子（$m = 0,\ p \neq 0$）**：轨道为前光锥面 $\partial V_+\setminus\{0\}$，取 $p_* = (\kappa,0,0,\kappa)$（$\kappa > 0$），其小群同构于二维欧氏群的二重覆盖 $\widetilde{\mathrm{ISO}}(2) \cong {\mathbb{R}}^2 \rtimes \mathrm{U}(1)$。平移子群 ${\mathbb{R}}^2$ 作用平凡的有限分量不可约表示由 $\mathrm{U}(1)$ 特征标 $e^{ih\theta}$ 分类，由离散**螺旋度**（helicity）$h \in \frac{1}{2}{\mathbb{Z}}$ 标记；平移子群作用非平凡时则产生无穷分量连续自旋表示。
> 3. **零动量表示（$p=0$）**：轨道为单点 $\{0\}$，小群为整个 $\mathrm{SL}(2,{\mathbb{C}})$。其不可约酉表示均可取，其中平凡一维表示给出 Poincaré 不变真空。

**证明.** 由 Stone–Naimark–Ambrose–Godement（SNAG）定理，交换群 ${\mathbb{R}}^{1,3}$ 的强连续酉表示 $a \mapsto U(a, I)$ 对应动量空间 ${\mathbb{R}}^{1,3}$ 上唯一的正交投影值谱测度 $E(\mathrm{d} p)$，使 $U(a, I) = \int_{{\mathbb{R}}^{1,3}} e^{i p\cdot a}\,E(\mathrm{d} p)$。由半直积关系 $(0, A)(a, I)(0, A)^{-1} = (\Lambda(A)a, I)$ 得协变印记关系 $U(0,A)\,E(\Delta)\,U(0,A)^{-1} = E(\Lambda(A)\Delta)$（$\Delta\subset{\mathbb{R}}^{1,3}$ 为 Borel 集）。
因 $U$ 不可约，任何 $\mathrm{SL}(2,{\mathbb{C}})$ 不变 Borel 集的谱投影必为 $0$ 或 $I$。$\mathrm{SL}(2,{\mathbb{C}})$ 在 $\overline{V}_+$ 上的轨道空间是正则可分的，故 $E$ 必集中于单一轨道 $\mathcal{O} \in \{H_m^+,\ \partial V_+\setminus\{0\},\ \{0\}\}$ 上，且其测度类等价于该轨道上唯一一类 $\mathrm{SL}(2,{\mathbb{C}})$ 拟不变测度（对 $H_m^+$ 即式 (13.1)）。由 Mackey 印记定理，任何满足该协变关系的不可约酉表示均酉等价于从轨道代表点 $p_*$ 稳定子（小群）$G_{p_*} \coloneqq \{B\in\mathrm{SL}(2,{\mathbb{C}}) : \Lambda(B)p_* = p_*\}$ 的不可约酉表示诱导而来的表示 (13.2)。
对 $p_* = (m,0,0,0)$，保 $p_*$ 不变的 $A\in\mathrm{SL}(2,{\mathbb{C}})$ 满足 $A I_2 A^\dagger = I_2$，故 $G_{p_*} = \mathrm{SU}(2)$，其不可约酉表示全体由 $s\in\frac{1}{2}{\mathbb{Z}}_{\ge 0}$ 穷尽。对 $p_* = (\kappa,0,0,\kappa)$，对应矩阵 $X_* = \kappa(\sigma^0 + \sigma^3) = \operatorname{diag}(2\kappa, 0)$，条件 $A X_* A^\dagger = X_*$ 迫使 $A$ 具上三角形式

$$
A = \begin{pmatrix} e^{i\theta/2} & z\,e^{-i\theta/2} \\ 0 & e^{-i\theta/2} \end{pmatrix}, \qquad \theta\in[0,4\pi),\ z\in{\mathbb{C}},
$$

这正是 $\widetilde{\mathrm{ISO}}(2) = {\mathbb{R}}^2\rtimes\mathrm{U}(1)$。当 ${\mathbb{R}}^2$ 子群作用平凡时，商群 $\mathrm{U}(1)$ 的不可约酉表示为一维特征标 $e^{i h\theta}$，由 $\theta\mapsto\theta+4\pi$ 单值性得 $2h\in{\mathbb{Z}}$，即 $h\in\frac{1}{2}{\mathbb{Z}}$。对 $\mathcal{O}=\{0\}$，唯一有限维不可约酉表示为平凡表示。 $\blacksquare$

Wigner 分类描述单粒子自由态；为刻画粒子产生湮灭与局域相互作用，须在 Fock 空间上构造满足微因果性的相对论量子场。

#### 例 13.2（自由实标量场与自由 Dirac 场的 Fock 构造与微因果性）

(1) **自由有质量实标量场**：取单粒子空间 ${\mathcal{H}}_1 = L^2(H_m^+, \mathrm{d}\mu_m)$（$m > 0$），构造对称 Fock 空间 ${\mathcal{F}}_+({\mathcal{H}}_1) \coloneqq \bigoplus_{n=0}^\infty \operatorname{Sym}^n {\mathcal{H}}_1$（${\mathcal{H}}_1^{\otimes 0} = {\mathbb{C}}\Omega$）。对测试函数 $f\in{\mathcal{S}}({\mathbb{R}}^4)$，记其壳上限制 $\tilde{f}(p) \coloneqq \int_{{\mathbb{R}}^4} f(x)e^{i p\cdot x}\,\mathrm{d}^4 x|_{p\in H_m^+} \in {\mathcal{H}}_1$，在有限粒子数稠密域 ${\mathcal{F}}_{\mathrm{fin}}$ 上定义**涂抹场算子**（smeared field operator）

$$
\phi(f) \coloneqq a^\dagger(\tilde{f}) + a(\widetilde{\bar{f}}), \tag{13.3}
$$

其中 $[a(u), a^\dagger(v)] = \langle u, v\rangle_{{\mathcal{H}}_1} I$（内积对第一变元共轭线性）。形式核记作 $\phi(x) = \int_{H_m^+}\bigl(a(\mathbf{p})e^{-ip\cdot x} + a^\dagger(\mathbf{p})e^{ip\cdot x}\bigr)\mathrm{d}\mu_m(p)$。逐点态 $\phi(x)\Omega$ 满足形式范数平方 $\int_{H_m^+}\mathrm{d}\mu_m(p) = +\infty$，故 $\phi(x)$ 不能作为 ${\mathcal{H}}$ 上的算子逐点定义，仅能作为算子值缓增分布存在；而对任意实函数 $f\in{\mathcal{S}}({\mathbb{R}}^4)$，由 Nelson 解析向量定理，$\phi(f)$ 在 ${\mathcal{F}}_{\mathrm{fin}}$ 上本质自伴。直接计算对易子得

$$
[\phi(x), \phi(y)] = \bigl(W_2(x-y) - W_2(y-x)\bigr) I \eqqcolon \frac{1}{i}\Delta_m(x-y)\,I, \tag{13.4}
$$

其中两点分布 $W_2(z) \coloneqq \langle \Omega, \phi(z)\phi(0)\Omega\rangle = \int_{H_m^+} e^{-ip\cdot z}\,\mathrm{d}\mu_m(p)$，Pauli–Jordan 分布 $\Delta_m(z) = i\int_{H_m^+}(e^{-ip\cdot z} - e^{ip\cdot z})\,\mathrm{d}\mu_m(p)$。当 $z = x - y$ 为类空分离（$z^2 < 0$）时，存在 $\Lambda\in L_+^\uparrow$ 将 $z$ 映为等时向量 $(0, \mathbf{z}')$；由 $\mathrm{d}\mu_m$ 的 Lorentz 不变性，换元 $\mathbf{p}\mapsto -\mathbf{p}$ 即得 $W_2(0,\mathbf{z}') = W_2(0,-\mathbf{z}')$，从而 $\Delta_m(z) = 0$，即类空**微因果性**（microcausality）严格成立。然而 $W_2(0,\mathbf{z}') = \frac{m}{4\pi^2|\mathbf{z}'|}K_1(m|\mathbf{z}'|) \asymp |\mathbf{z}'|^{-3/2}e^{-m|\mathbf{z}'|}$ 在光锥外非零但呈指数衰减：单点粒子传播幅泄漏出光锥，而类空对易子因正反路径相消精确为零。

(2) **自由 Dirac 场与反对易必然性**：对自旋 $1/2$ 自由 Dirac 场 $\psi(x)$，其满足 $(i\gamma^\mu\partial_\mu - m)\psi = 0$，共轭动量为 $\pi = i\psi^\dagger$。若强行施加玻色正则对易关系 $[\psi_\alpha(0,\mathbf{x}), \psi_\beta^\dagger(0,\mathbf{y})] = \delta_{\alpha\beta}\delta^{(3)}(\mathbf{x}-\mathbf{y})$，展开为正负频模态 $\psi(x) = \sum_{s=1,2}\int_{H_m^+}\bigl(b_s(\mathbf{p})u_s(\mathbf{p})e^{-ip\cdot x} + c_s^\dagger(\mathbf{p})v_s(\mathbf{p})e^{ip\cdot x}\bigr)\mathrm{d}\mu_m(p)$ 并利用旋量完备性 $\sum_s u_s\bar{u}_s = \gamma^\mu p_\mu + m$、$\sum_s v_s\bar{v}_s = \gamma^\mu p_\mu - m$，则反粒子模态被迫满足反号对易子 $[c_r(\mathbf{p}), c_s^\dagger(\mathbf{q})] = -(2\pi)^3 2\omega_{\mathbf{p}}\delta_{rs}\delta^{(3)}(\mathbf{p}-\mathbf{q})$：若令 $c_s(\mathbf{p})\Omega = 0$ 会导致负范数态，若反转产生湮灭角色令 $c_s^\dagger(\mathbf{p})\Omega = 0$ 又导致哈密顿量无下界。改在反对称 Fock 空间 ${\mathcal{F}}_-({\mathcal{H}}_1^{\mathrm{D}})$ 上采用正则反对易关系（CAR）$\{b_r(\mathbf{p}), b_s^\dagger(\mathbf{q})\} = \{c_r(\mathbf{p}), c_s^\dagger(\mathbf{q})\} = (2\pi)^3 2\omega_{\mathbf{p}}\delta_{rs}\delta^{(3)}(\mathbf{p}-\mathbf{q})$，则能量严格正定 $H = \sum_s \int \omega_{\mathbf{p}}(b_s^\dagger b_s + c_s^\dagger c_s)\,\mathrm{d}\mu_m(p) \ge 0$，且类空微因果性化为反对易子消失：

$$
\bigl\{\psi_\alpha(x), \bar{\psi}_\beta(y)\bigr\} = (i\gamma^\mu\partial_{x^\mu} + m)_{\alpha\beta}\,\frac{1}{i}\Delta_m(x-y)\,I = 0, \qquad (x-y)^2 < 0.
$$

将自由场的上述结构提炼为不依赖微扰展开与拉格朗日量的公理体系，即得相对论量子场论的 Wightman 公理。

> [!NOTE] 定义 13.3（Wightman 公理体系）
> 一个有限分量**Wightman 量子场论**（Wightman QFT）由数据 $({\mathcal{H}}, U, \Omega, \mathcal{D}, \{\Phi_\alpha\}_{\alpha=1}^r)$ 组成，其中 $\{\Phi_\alpha\}$ 按 $\mathrm{SL}(2,{\mathbb{C}})$ 的有限维矩阵表示 $S : \mathrm{SL}(2,{\mathbb{C}})\to\mathrm{GL}(r,{\mathbb{C}})$ 变换（下文在无需区分指标时以实标量场 $\phi$ 为主记号），并满足以下五条公理：
>
> 1. **(W0) 相对论态空间与谱条件**：${\mathcal{H}}$ 为可分复 Hilbert 空间，$U : \widetilde{\mathcal{P}}_+^\uparrow \to \mathcal{U}({\mathcal{H}})$ 为强连续酉表示，平移生成元 $P^\mu$ 满足**谱条件**（spectrum condition）$\operatorname{Spec}(P) \subset \overline{V}_+$；存在在相差一个相位意义下唯一的平移不变单位向量 $\Omega\in{\mathcal{H}}$（**真空态**，vacuum state）满足 $U(a,A)\Omega = \Omega$。
> 2. **(W1) 公共不变域与缓增分布性**：存在包含 $\Omega$ 的稠密线性子空间 $\mathcal{D}\subset{\mathcal{H}}$（如 $U$ 的 Gå rding 域或场多项式域），满足 $U(a,A)\mathcal{D}\subset\mathcal{D}$；对每个 $f\in{\mathcal{S}}({\mathbb{R}}^4)$，$\Phi_\alpha(f)$ 为定义在 $\mathcal{D}$ 上且满足 $\Phi_\alpha(f)\mathcal{D}\subset\mathcal{D}$ 的线性算子，其伴随 $\Phi_\alpha(f)^*$ 的定义域包含 $\mathcal{D}$ 且在 $\mathcal{D}$ 上与 $\Phi_\alpha^\dagger(\bar{f})$ 一致；对任意 $\Psi_1,\Psi_2\in\mathcal{D}$，映射 $f \mapsto \langle \Psi_1, \Phi_\alpha(f)\Psi_2\rangle$ 属于缓增分布空间 ${\mathcal{S}}'({\mathbb{R}}^4)$。
> 3. **(W2) Poincaré 协变性**：对一切 $(a,A)\in\widetilde{\mathcal{P}}_+^\uparrow$ 与 $f\in{\mathcal{S}}({\mathbb{R}}^4)$，在 $\mathcal{D}$ 上成立
>
> $$
> U(a,A)\,\Phi_\alpha(f)\,U(a,A)^{-1} = \sum_{\beta=1}^r S(A^{-1})_{\alpha\beta}\,\Phi_\beta\bigl(\{a,\Lambda(A)\}f\bigr),
> $$
>
>   其中 $(\{a,\Lambda\}f)(x) \coloneqq f(\Lambda^{-1}(x-a))$。
> 4. **(W3) 局域性（微因果性）**：若 $f,g\in{\mathcal{S}}({\mathbb{R}}^4)$ 的支集类空分离（即对一切 $x\in\operatorname{supp} f$、$y\in\operatorname{supp} g$ 有 $(x-y)^2 < 0$），则在 $\mathcal{D}$ 上成立 $[\Phi_\alpha(f), \Phi_\beta(g)]_\pm = 0$（两场均为半奇整数自旋时取反对易子“$+$”，其余情形取对易子“$-$”）。
> 5. **(W4) 真空循环性**：场多项式作用于真空生成的子空间 $\mathcal{D}_0 \coloneqq \operatorname{span}\{\Omega,\, \Phi_{\alpha_1}(f_1)\cdots\Phi_{\alpha_n}(f_n)\Omega\}$ 在 ${\mathcal{H}}$ 中稠密。

为避免域的繁琐，以单分量实标量场 $\phi$ 为例，由 Schwartz 核定理（卷三第 9 章），多重线性泛函 $(f_1,\dots,f_n)\mapsto \langle\Omega, \phi(f_1)\cdots\phi(f_n)\Omega\rangle$ 唯一延拓为**$n$-点 Wightman 分布**（$n$-point Wightman distribution）$\mathcal{W}_n \in {\mathcal{S}}'({\mathbb{R}}^{4n})$（约定 $\mathcal{W}_0 = 1$）。由平移不变性，存在差分变量 $\xi_k \coloneqq x_k - x_{k+1}$（$k=1,\dots,n-1$）上的分布 $W_n \in {\mathcal{S}}'({\mathbb{R}}^{4(n-1)})$ 使 $\mathcal{W}_n(x_1,\dots,x_n) = W_n(\xi_1,\dots,\xi_{n-1})$。这列纯 $c$-数分布完整编码了整个量子场论。

> [!IMPORTANT] 定理 13.4（Wightman 重构定理）
> 设 $\{\mathcal{W}_n \in {\mathcal{S}}'({\mathbb{R}}^{4n})\}_{n=0}^\infty$（$\mathcal{W}_0 = 1$）是一列缓增分布。则存在一个实标量 Wightman 量子场论 $({\mathcal{H}}, U, \Omega, \mathcal{D}_0, \phi)$ 使其真空期望值恰为 $\mathcal{W}_n$，当且仅当该分布列满足以下六条性质：
>
> 1. **Poincaré 不变性**：$\mathcal{W}_n(\{a,\Lambda\}f_n) = \mathcal{W}_n(f_n)$，其中 $(\{a,\Lambda\}f_n)(x_1,\dots,x_n) \coloneqq f_n(\Lambda^{-1}(x_1-a),\dots,\Lambda^{-1}(x_n-a))$；
> 2. **谱条件**：差分分布 $W_n$ 的 Fourier 变换 $\widehat{W}_n(q_1,\dots,q_{n-1}) \coloneqq \int W_n(\xi) e^{i\sum_k q_k\cdot\xi_k}\,\mathrm{d}\xi$ 支集含于 $(\overline{V}_+)^{n-1}$；
> 3. **Hermite 性**：$\mathcal{W}_n(f_n^*) = \overline{\mathcal{W}_n(f_n)}$，其中 $f_n^*(x_1,\dots,x_n) \coloneqq \overline{f_n(x_n,\dots,x_1)}$；
> 4. **局域性**：若 $f_n\in{\mathcal{S}}({\mathbb{R}}^{4n})$ 在 $\{x_j, x_{j+1} : (x_j-x_{j+1})^2 \ge 0\}$ 上为零，则交换第 $j, j+1$ 个变量不改变 $\mathcal{W}_n(f_n)$；
> 5. **Wightman 正定性**：对任意有限截断序列 $\underline{f} = (f_0, f_1,\dots,f_N) \in \underline{{\mathcal{S}}} \coloneqq \bigoplus_{n=0}^\infty {\mathcal{S}}({\mathbb{R}}^{4n})$（$f_0\in{\mathbb{C}}$），成立
>
> $$
> \sum_{j,k=0}^N \mathcal{W}_{j+k}\bigl(f_j^* \otimes f_k\bigr) \ge 0; \tag{13.5}
> $$
> 6. **簇分解性（Cluster property）**：对任意类空向量 $a$（$a^2 < 0$）及 $f_m\in{\mathcal{S}}({\mathbb{R}}^{4m}),\,g_n\in{\mathcal{S}}({\mathbb{R}}^{4n})$，成立 $\lim_{\lambda\to +\infty} \mathcal{W}_{m+n}(f_m \otimes \{-\lambda a, I\}g_n) = \mathcal{W}_m(f_m)\,\mathcal{W}_n(g_n)$。
>
> 而且在满足真空循环性 (W4) 的意义下，重构得到的场论在酉等价下唯一。

**证明.** 必要性由定义 13.3 直接验证：例如对 (2)，由 $U(x_k) = e^{iP\cdot x_k}$ 得

$$
\phi(x_1)\cdots\phi(x_n)\Omega = e^{iP\cdot x_1}\phi(0)e^{-iP\cdot\xi_1}\phi(0)\cdots e^{-iP\cdot\xi_{n-1}}\phi(0)\Omega,
$$

内积中 $\Omega$ 消去最左侧 $e^{iP\cdot x_1}$，故各 $\xi_k$ 仅配对 $e^{-iq_k\cdot\xi_k}$ 且 $q_k\in\operatorname{Spec}(P)\subset\overline{V}_+$；(5) 来自 $\norm{\sum_{k=0}^N \phi^{\otimes k}(f_k)\Omega}^2 \ge 0$；(6) 来自真空唯一性与协变性：$P$ 在 $\Omega^\perp$ 上的联合谱测度支于 $\overline{V}_+\setminus\{0\}$ 且在 Lorentz 群下拟不变，故对类空向量 $a$，$P\cdot a$ 在 $\Omega^\perp$ 上的谱绝对连续，由 Riemann–Lebesgue 引理，$U(\lambda a)$ 弱收敛至投影 $\ket{\Omega}\bra{\Omega}$。

充分性采用 Borchers 张量代数构造：在向量空间 $\underline{{\mathcal{S}}} = \bigoplus_{n=0}^\infty {\mathcal{S}}({\mathbb{R}}^{4n})$ 上定义半双线性形式 $\langle \underline{f}, \underline{g}\rangle_{\mathcal{W}} \coloneqq \sum_{j,k\ge 0} \mathcal{W}_{j+k}(f_j^* \otimes g_k)$。
由 (3) 与 (5)，该形式为 Hermite 半正定型。设零化子空间 $\mathcal{N} \coloneqq \{\underline{f}\in\underline{{\mathcal{S}}} : \langle \underline{f},\underline{f}\rangle_{\mathcal{W}} = 0\}$。由 Cauchy–Schwarz 不等式 $|\langle \underline{f},\underline{g}\rangle_{\mathcal{W}}|^2 \le \langle \underline{f},\underline{f}\rangle_{\mathcal{W}}\langle \underline{g},\underline{g}\rangle_{\mathcal{W}}$，$\mathcal{N}$ 是 $\underline{{\mathcal{S}}}$ 的线性子空间，且商空间 $\mathcal{D}_0 \coloneqq \underline{{\mathcal{S}}}/\mathcal{N}$ 成为内积空间。令 ${\mathcal{H}} \coloneqq \overline{\mathcal{D}_0}$ 为其完备化（因各 ${\mathcal{S}}({\mathbb{R}}^{4n})$ 可分，${\mathcal{H}}$ 可分），并令真空为 $\Omega \coloneqq [(1,0,0,\dots)]$。

对任意 $f\in{\mathcal{S}}({\mathbb{R}}^4)$，在 $\underline{{\mathcal{S}}}$ 上定义左张量乘法 $(L_f\underline{g})_0 \coloneqq 0$、$(L_f\underline{g})_n \coloneqq f\otimes g_{n-1}$（$n\ge 1$）。若 $\underline{g}\in\mathcal{N}$，对任意 $\underline{h}\in\underline{{\mathcal{S}}}$ 有 $\langle \underline{h}, L_f\underline{g}\rangle_{\mathcal{W}} = \langle L_{\bar{f}}\underline{h}, \underline{g}\rangle_{\mathcal{W}} = 0$（再次用 Cauchy–Schwarz），故 $L_f\mathcal{N}\subset\mathcal{N}$，从而 $\phi(f)[\underline{g}] \coloneqq [L_f\underline{g}]$ 在 $\mathcal{D}_0$ 上良定义且满足 $\phi(f)\mathcal{D}_0\subset\mathcal{D}_0$ 与对称性 $\langle \phi(\bar{f})\Psi_1,\Psi_2\rangle = \langle\Psi_1,\phi(f)\Psi_2\rangle$。同理，由 (1) 可知 Poincaré 作用 $(\{a,\Lambda\}\underline{g})_n \coloneqq \{a,\Lambda\}g_n$ 保持 $\langle\cdot,\cdot\rangle_{\mathcal{W}}$ 不变，因而保 $\mathcal{N}$ 并唯一延拓为 ${\mathcal{H}}$ 上的酉算子 $U(a,\Lambda)$；由 ${\mathcal{S}}({\mathbb{R}}^{4n})$ 中平移旋转的连续性与 $\mathcal{W}_n\in{\mathcal{S}}'$，矩阵元关于 $(a,\Lambda)$ 连续，故 $U$ 强连续。条件 (2) 保证 $U(a, I)$ 的谱支集落于 $\overline{V}_+$；(4) 推出类空对易子在 $\mathcal{D}_0$ 上为零；(6) 推出若 $\Psi\in{\mathcal{H}}$ 满足 $U(a,I)\Psi = \Psi$，则对 $\underline{f}\in\underline{{\mathcal{S}}}$ 有 $\lim_{\lambda\to\infty}\langle [\underline{f}], U(\lambda a)[\underline{f}]\rangle = |\langle\Omega, [\underline{f}]\rangle|^2$，通过稠密逼近可得 $U(\lambda a) \xrightarrow{w} \ket{\Omega}\bra{\Omega}$，故 $\Psi = \langle\Omega,\Psi\rangle\Omega$，真空唯一。最后，若存在另一满足 (W0)–(W4) 且具有相同 $\mathcal{W}_n$ 的场论 $({\mathcal{H}}', U', \Omega', \mathcal{D}_0', \phi')$，映射 $[\underline{f}] \mapsto \sum_n \phi'^{\otimes n}(f_n)\Omega'$ 保内积且像稠密，延拓为唯一酉等价算子。 $\blacksquare$

由谱条件推导出的解析延拓结构，是相对论量子场论一切深层结构定理的总源头。

> [!IMPORTANT] 定理 13.5（Bargmann–Hall–Wightman 解析延拓与 Jost 点）
> 对满足谱条件与 Poincaré 协变性的 $n$-点差分分布 $W_n(\xi_1,\dots,\xi_{n-1})$，其 Fourier–Laplace 积分
>
> $$
> W_n(\zeta_1,\dots,\zeta_{n-1}) \coloneqq \int_{(\overline{V}_+)^{n-1}} e^{-i\sum_{k=1}^{n-1} q_k\cdot\zeta_k}\,\widehat{W}_n(q_1,\dots,q_{n-1})\,\frac{\mathrm{d}^{4(n-1)}q}{(2\pi)^{4(n-1)}} \tag{13.6}
> $$
>
> 在**前管域**（forward tube）$\mathcal{T}_{n-1} \coloneqq \{(\zeta_1,\dots,\zeta_{n-1}) \in {\mathbb{C}}^{4(n-1)} : \operatorname{Im}\zeta_k \in -V_+,\ \forall k\}$ 上定义单值全纯函数，且在 $\operatorname{Im}\zeta_k\to 0$（沿 $-V_+$ 内部）时在 ${\mathcal{S}}'$ 意义下以原 Wightman 分布为边界值。进一步，令复连通 Lorentz 群 $L_+({\mathbb{C}}) \coloneqq \mathrm{SO}(1,3;{\mathbb{C}}) \cong (\mathrm{SL}(2,{\mathbb{C}})\times\mathrm{SL}(2,{\mathbb{C}}))/{\mathbb{Z}}_2$，定义**扩充管域**（extended tube）$\mathcal{T}_{n-1}' \coloneqq \bigcup_{\Lambda\in L_+({\mathbb{C}})} \Lambda\,\mathcal{T}_{n-1}$。则 $W_n$ 唯一延拓为 $\mathcal{T}_{n-1}'$ 上的单值全纯 $L_+({\mathbb{C}})$ 协变函数。而且实点 $(\xi_1,\dots,\xi_{n-1})\in{\mathbb{R}}^{4(n-1)}$ 属于 $\mathcal{T}_{n-1}'$（称为**Jost 点**，Jost point），当且仅当所有非平凡凸组合均为严格类空向量：
>
> $$
> \Bigl(\sum_{k=1}^{n-1}\lambda_k \xi_k\Bigr)^2 < 0, \qquad \forall \lambda_k \ge 0,\ \sum_{k=1}^{n-1}\lambda_k > 0. \tag{13.7}
> $$

**证明概要.** 对 $\zeta_k = \xi_k - i\eta_k$（$\eta_k\in V_+$），因 $q_k\in\overline{V}_+$，由逆 Cauchy–Schwarz 不等式有 $q_k\cdot\eta_k \ge c(\eta_k)|q_k|$（$c(\eta_k)>0$），指数因子 $e^{-q_k\cdot\eta_k}$ 压制缓增分布 $\widehat{W}_n$ 的多项式增长，故式 (13.6) 在 $\mathcal{T}_{n-1}$ 上全纯且边值收敛于原分布。

由 Bargmann–Hall–Wightman 引理，对固定 $\zeta\in\mathcal{T}_{n-1}$，使 $\Lambda\zeta\in\mathcal{T}_{n-1}$ 的复 Lorentz 变换构成连通集。实群协变性先由全纯唯一性推广到单位元附近，再延至此集合，从而在扩充管域上得到单值延拓。

若 $\xi=\Lambda(\xi'-i\eta')$ 为实点，把任一非平凡非负线性组合写成 $\Lambda(a-ib)$，其中 $b\in V_+$。因 $(a-ib)^2$ 为实数，$a\cdot b=0$，故 $a^2-b^2<0$。反之，若式 (13.7) 成立，$\{\xi_k\}$ 的紧凸包分别与闭未来锥、闭过去锥严格分离。分离法向量可取为两个未来类时向量（光锥自对偶，且可稍向内部扰动），使它们与每个 $\xi_k$ 的内积一正一负。取这两个向量张成的平面为 $0$–$1$ 平面，适当选定轴向就有 $\xi_k^1>|\xi_k^0|$。沿第一轴作快度 $-i\pi/2$ 的复助推即进入前管域。由紧性，该条件定义实开集，取各 $\xi_k^0=0,\ \xi_k^1>0$ 可见它非空。 $\blacksquare$

复连通 Lorentz 群 $L_+({\mathbb{C}})$ 与实群 $L_+^\uparrow$ 的本质拓扑差异在于：全时空反演 $-I$ 不在实群 $L_+^\uparrow$ 中，却落在复群 $L_+({\mathbb{C}})$ 的连通分支内（在覆盖群 $\mathrm{SL}(2,{\mathbb{C}})\times\mathrm{SL}(2,{\mathbb{C}})$ 的作用 $X\mapsto A X B^T$ 中，$(A,B)=(-I_2, I_2)$ 给出 $X\mapsto -X$，而 $\mathrm{SL}(2,{\mathbb{C}})$ 道路连通）。这一几何事实直接支配了以下两大基本定理。

> [!IMPORTANT] 定理 13.6（CPT 定理与自旋–统计定理）
> 设 $({\mathcal{H}}, U, \Omega, \mathcal{D}, \{\Phi_\alpha\})$ 为有限分量 Wightman 量子场论，其中不可约场 $\Phi$ 按 $\mathrm{SL}(2,{\mathbb{C}})$ 的不可约表示 $D^{(j_1,j_2)}$ 变换（最大旋转自旋 $s = j_1 + j_2$，费米子数 $F \coloneqq 2(j_1+j_2)\bmod 2 \in \{0,1\}$）。
>
> 1. **CPT 定理**：存在唯一反酉算子 $\Theta : {\mathcal{H}}\to{\mathcal{H}}$（保持 $\Omega$ 不变），对每一不可约场分量成立
>
> $$
> \Theta\,\Phi^{(j_1,j_2)}(x)\,\Theta^{-1} = (-1)^{2j_1}\,i^F\,\Phi^{(j_1,j_2)\dagger}(-x) \tag{13.8}
> $$
>
>   （对实标量场简化为 $\Theta\phi(x)\Theta^{-1} = \phi(-x)$），且 $\Theta U(a,A)\Theta^{-1} = U(-a, A)$。
> 2. **自旋–统计定理**：若非零场 $\Phi$ 按错误统计满足类空局域性——即整数自旋 $j_1+j_2\in{\mathbb{Z}}$ 满足类空反对易 $\{\Phi_\alpha(x),\Phi_\beta^\dagger(y)\} = 0$，或半整数自旋 $j_1+j_2\in{\mathbb{Z}}+\frac{1}{2}$ 满足类空对易 $[\Phi_\alpha(x),\Phi_\beta^\dagger(y)] = 0$（$(x-y)^2 < 0$）——则必有 $\Phi(f)\Omega = 0$，从而 $\Phi \equiv 0$。

**证明.** (1) 以实标量场 $\phi$ 呈现完整证明主干（一般自旋仅在 $D^{(j_1,j_2)}(-I_2,I_2) = (-1)^{2j_1}I$ 与反演排序上多出相位 $(-1)^{2j_1}i^F$）。在实 Jost 点的开集上，由式 (13.7)，一切坐标差 $x_j - x_k$（$j\neq k$）均严格类空。由局域性 (W3) 反复对换相邻场算子，得**弱局域对易性**（weak local commutativity）：$\mathcal{W}_n(x_1,\dots,x_n) = \mathcal{W}_n(x_n,\dots,x_1)$，即 $W_n(\xi_1,\dots,\xi_{n-1}) = W_n(-\xi_{n-1},\dots,-\xi_1)$。另一方面，$-I\in L_+({\mathbb{C}})$ 与恒等元道路连通，由定理 13.5 的 $L_+({\mathbb{C}})$ 不变性，在扩充管域 $\mathcal{T}_{n-1}'$（特别在实 Jost 点集）上成立 $W_n(-\xi_1,\dots,-\xi_{n-1}) = W_n(\xi_1,\dots,\xi_{n-1})$。联立两式得 $W_n(\xi_1,\dots,\xi_{n-1})=W_n(\xi_{n-1},\dots,\xi_1)$。逆序保持扩充管域，故全纯唯一性将此等式由实 Jost 点开集推广到整个扩充管域。取前管域边界值并用 Hermite 性，即在 ${\mathcal{S}}'({\mathbb{R}}^{4n})$ 上得到 $\mathcal{W}_n(-x_1,\dots,-x_n) = \overline{\mathcal{W}_n(x_1,\dots,x_n)}$。于是 $\Theta(\phi(f_1)\cdots\phi(f_n)\Omega) \coloneqq \phi(\widetilde{f}_1)\cdots\phi(\widetilde{f}_n)\Omega$（其中 $\widetilde{f}(x)\coloneqq \overline{f(-x)}$）满足 $\langle \Theta\Psi_1, \Theta\Psi_2\rangle = \overline{\langle\Psi_1,\Psi_2\rangle}$，唯一延拓为 ${\mathcal{H}}$ 上的反酉算子 $\Theta$ 并满足式 (13.8)。

(2) 记两点分布 $F_{1,\alpha\dot{\beta}}(x-y)\coloneqq\langle\Omega,\Phi_\alpha(x)\Phi_\beta^\dagger(y)\Omega\rangle$ 与 $F_{2,\dot{\beta}\alpha}(y-x)\coloneqq\langle\Omega,\Phi_\beta^\dagger(y)\Phi_\alpha(x)\Omega\rangle$。由 $\Phi\in D^{(j_1,j_2)}$、$\Phi^\dagger\in D^{(j_2,j_1)}$，二阶张量 $F_2(\zeta)$ 在覆叠群元 $(A,B) = (-I_2, I_2)$（对应时空反演 $\zeta\mapsto -\zeta$）下的变换因子为 $(-1)^{2j_2}\cdot(-1)^{2j_1} = (-1)^{2(j_1+j_2)}$，故由定理 13.5 在 $\mathcal{T}_1'$ 上恒有 $F_{2,\dot{\beta}\alpha}(-\zeta) = (-1)^{2(j_1+j_2)} F_{2,\dot{\beta}\alpha}(\zeta)$。若场满足错误统计，则在所有实类空 Jost 点 $\xi = x-y$（$\xi^2 < 0$）上成立 $F_{1,\alpha\dot{\beta}}(\xi) = -(-1)^{2(j_1+j_2)} F_{2,\dot{\beta}\alpha}(-\xi)$。代入上式立即消去符号因子，得 $F_{1,\alpha\dot{\beta}}(\xi) + F_{2,\dot{\beta}\alpha}(\xi) = 0$。因类空点构成 $\mathcal{T}_1'$ 中的实开集，由解析延拓唯一性，在边界分布意义下处处有 $F_{1,\alpha\dot{\beta}}(x-y) + F_{2,\dot{\beta}\alpha}(x-y) = 0$。取 $\beta = \alpha$ 并以 $\bar{f}(x)f(y)$（$f\in{\mathcal{S}}({\mathbb{R}}^4)$）积分涂抹：

$$
0 = \iint \bar{f}(x)f(y)\bigl(F_{1,\alpha\dot{\alpha}}(x-y) + F_{2,\dot{\alpha}\alpha}(x-y)\bigr)\,\mathrm{d}^4 x\,\mathrm{d}^4 y = \norm{\Phi_\alpha^\dagger(f)\Omega}^2 + \norm{\Phi_\alpha(f)\Omega}^2.
$$

由此 $\Phi_\alpha(f)\Omega = 0$ 对一切 $f\in{\mathcal{S}}({\mathbb{R}}^4)$ 成立。先取紧支集的 $f$，由相对局域性，$\Phi_\alpha(f)$ 也消去支集与之类空分离的场多项式作用于真空所得的向量。这些向量由 Reeh–Schlieder 定理的场版本张成稠密集（见后文定理 13.14 的解析论证）。因 $\Phi_\alpha(f)$ 有稠定伴随而可闭，必为零。再由分布连续性推广至一般 $f$。 $\blacksquare$

## 13.2 Osterwalder–Schrader（OS）欧氏公理与 Wick 旋转

在定理 13.5 的扩充管域 $\mathcal{T}_{n-1}'$ 内，有一类极端重要的子流形——**欧氏时空**（Euclidean spacetime），由**Wick 旋转**（Wick rotation）$x^0 = -i\tau$（$\tau\in{\mathbb{R}}$）嵌入复闵可夫斯基空间 ${\mathbb{C}}^4$。具体而言，记欧氏坐标 $x_E = (\tau, \mathbf{x}) \in {\mathbb{R}}^d$（本节对一般时空维数 $d\ge 2$ 表述，物理情形取 $d=4$），若各点互不重合且按时间有序 $\tau_1 > \tau_2 > \cdots > \tau_n$，则差分变量 $\zeta_k = (-i(\tau_k - \tau_{k+1}),\, \mathbf{x}_k - \mathbf{x}_{k+1})$ 满足 $\operatorname{Im}\zeta_k = (-(\tau_k-\tau_{k+1}), \mathbf{0})\in -V_+$，直接落入前管域 $\mathcal{T}_{n-1}$ 内部。更进一步，结合局域性，所有非重合欧氏点集 ${\mathbb{R}}^{dn}_{\neq} \coloneqq \{(x_1,\dots,x_n)\in{\mathbb{R}}^{dn} : x_i\neq x_j,\ \forall i\neq j\}$ 均位于扩充置换管域内部，因此 Wightman 函数在非重合欧氏点上的限制构成一族实解析、全对称的**Schwinger 函数**（Schwinger functions）：

$$
S_n\bigl((\tau_1,\mathbf{x}_1),\dots,(\tau_n,\mathbf{x}_n)\bigr)
  \coloneqq \mathcal{W}_n\bigl((-i\tau_1,\mathbf{x}_1),\dots,(-i\tau_n,\mathbf{x}_n)\bigr),
  \qquad \tau_1 > \cdots > \tau_n.
$$

将欧氏关联函数的特征独立公理化，便可在不先验构造闵可夫斯基 Hilbert 空间的前提下，直接用欧氏概率测度（卷七）构建相互作用量子场论（第 14 章）。

记 ${\mathcal{S}}_0({\mathbb{R}}^{dn})$ 为在一切重合超平面 $\{x_i = x_j\}$ 上连同各阶导数皆为零的 Schwartz 函数子空间；记正时间严格有序半空间检验函数空间为 ${\mathcal{S}}_+({\mathbb{R}}^{dn}) \coloneqq \{f\in{\mathcal{S}}({\mathbb{R}}^{dn}) : \operatorname{supp} f \subset \{0 < \tau_1 < \tau_2 < \cdots < \tau_n\}\}$（约定 ${\mathcal{S}}_+({\mathbb{R}}^0) \coloneqq {\mathbb{C}}$）。定义欧氏时间反射 $\theta(\tau,\mathbf{x}) \coloneqq (-\tau, \mathbf{x})$ 及其在检验函数上的反线性对合 $(\Theta f)(x_1,\dots,x_n) \coloneqq \overline{f(\theta x_n, \dots, \theta x_1)}$。对 $f\in{\mathcal{S}}_+({\mathbb{R}}^{dn})$，$\Theta f$ 的支集位于 $\{\tau_1 < \cdots < \tau_n < 0\}$，故张量积 $(\Theta f_j)\otimes f_k$ 的支集严格远离重合超平面，属于 ${\mathcal{S}}_0({\mathbb{R}}^{d(j+k)})$。

> [!NOTE] 定义 13.7（Osterwalder–Schrader（OS）欧氏公理）
> 一列分布 $\{S_n \in {\mathcal{S}}_0'({\mathbb{R}}^{dn})\}_{n=0}^\infty$（$S_0 = 1$）称为满足实标量**Osterwalder–Schrader（OS）公理**（Osterwalder–Schrader axioms），若其满足：
>
> 1. **(OS0) 缓增性与线性增长条件**：每个 $S_n\in{\mathcal{S}}_0'({\mathbb{R}}^{dn})$，且存在与 $n$ 无关的整数阶 $s\in{\mathbb{N}}$ 及常数 $\alpha, \beta > 0$，使对任意 $f_1,\dots,f_n\in{\mathcal{S}}({\mathbb{R}}^d)$（其张量积支集不含重合点）满足
>
> $$
> \bigl|S_n(f_1\otimes\cdots\otimes f_n)\bigr|
>     \le \alpha\,(n!)^\beta \prod_{j=1}^n \norm{f_j}_{{\mathcal{S}}, s}, \tag{13.9}
> $$
>
>   其中 $\norm{g}_{{\mathcal{S}},s} \coloneqq \sup_{x\in{\mathbb{R}}^d,\,|a|+|b|\le s}|(1+|x|^2)^{a/2}\partial^b g(x)|$。
> 2. **(OS1) 欧氏不变性**：$S_n$ 在连通欧氏群 $E_+(d) = {\mathbb{R}}^d\rtimes\mathrm{SO}(d)$（以及反射 $\theta$）下不变。
> 3. **(OS2) 反射正性（OS Positivity）**：对任意有限序列 $\underline{f} = (f_0, f_1,\dots,f_N) \in \mathcal{E}_+ \coloneqq \bigoplus_{n=0}^\infty {\mathcal{S}}_+({\mathbb{R}}^{dn})$，成立
>
> $$
> \sum_{j,k=0}^N S_{j+k}\bigl((\Theta f_j)\otimes f_k\bigr) \ge 0. \tag{13.10}
> $$
> 4. **(OS3) 全对称性**：对一切置换 $\pi\in S_n$，$S_n(x_{\pi(1)},\dots,x_{\pi(n)}) = S_n(x_1,\dots,x_n)$（费米场附 $\operatorname{sgn}(\pi)$）。
> 5. **(OS4) 簇性**：对任意空间平移 $a = (0,\mathbf{a})$（$\mathbf{a}\neq 0$）及 $f\in{\mathcal{S}}_+({\mathbb{R}}^{dm}),\,g\in{\mathcal{S}}_+({\mathbb{R}}^{dn})$，成立 $\lim_{\lambda\to\infty} S_{m+n}((\Theta f)\otimes T_{\lambda a} g) = S_m(\Theta f)\,S_n(g)$，其中 $(T_v g)(x_1,\dots,x_n) \coloneqq g(x_1-v,\dots,x_n-v)$。

反射正性 (13.10) 是欧氏统计场论通向相对论量子力学的核心枢纽：它既保证了重构出的内积空间无负范数态，又与平移不变性、缓增性一起使欧氏时间平移成为收缩半群，从而自动产出非负自伴哈密顿量 $H \ge 0$。

> [!IMPORTANT] 定理 13.8（Osterwalder–Schrader 重构定理）
> 设 $\{S_n\}_{n=0}^\infty$ 满足定义 13.7 中的全部公理 (OS0)–(OS4)。则存在唯一的（在酉等价意义下）实标量 Wightman 量子场论 $({\mathcal{H}}, U, \Omega, \mathcal{D}, \phi)$，使得该理论的 $n$-点 Wightman 分布沿前管域 $\mathcal{T}_{n-1}$ 解析延拓至欧氏非重合点后的限制恰好等于 $S_n$。

**证明（物理 Hilbert 空间、正定哈密顿量构造与 Wick 旋转主干）.** 分四步完成严格重构：(1) **物理 Hilbert 空间与真空**：在半空间检验函数直和 $\mathcal{E}_+ = \bigoplus_{n\ge 0}{\mathcal{S}}_+({\mathbb{R}}^{dn})$ 上定义半双线性型 $\langle \underline{f}, \underline{g}\rangle_{\mathrm{OS}} \coloneqq \sum_{j,k\ge 0} S_{j+k}((\Theta f_j)\otimes g_k)$。由 (OS2) 知其半正定，再由极化恒等式知其共轭对称。记零空间 $\mathcal{N}_+ \coloneqq \{\underline{f}\in\mathcal{E}_+ : \langle \underline{f},\underline{f}\rangle_{\mathrm{OS}} = 0\}$，由 Cauchy–Schwarz 不等式 $\mathcal{N}_+$ 为线性子空间。令物理 Hilbert 空间为商空间完备化 ${\mathcal{H}} \coloneqq \overline{\mathcal{E}_+/\mathcal{N}_+}$，真空为 $\Omega \coloneqq [(1,0,\dots)]$，范数平方为 $S_0 = 1$。

(2) **欧氏时间平移与正自伴哈密顿量 $H \ge 0$**：对任意 $t \ge 0$，定义正时间平移 $(T_t f_n)((\tau_1,\mathbf{x}_1),\dots) \coloneqq f_n((\tau_1-t,\mathbf{x}_1),\dots)$，其保 $\mathcal{E}_+$ 且满足半群律 $T_s T_t = T_{s+t}$。注意到 $\Theta(T_t f_j)$ 将反射后的负时间坐标再向左移 $t$；由 (OS1) 欧氏时间平移不变性，将全部 $j+k$ 个积分变量统一平移 $+t$ 即得**对称性**：

$$
\langle T_t \underline{f}, \underline{g}\rangle_{\mathrm{OS}} = \langle \underline{f}, T_t \underline{g}\rangle_{\mathrm{OS}}, \qquad \forall t \ge 0. \tag{13.11}
$$

下证 $T_t$ 为收缩算子（完整步骤亦见习题 13.3）。对任意 $\underline{f}\in\mathcal{E}_+$ 与 $t \ge 0$，由式 (13.11) 与 Cauchy–Schwarz 不等式得 $\norm{T_t\underline{f}}_{\mathrm{OS}}^2 = \langle \underline{f}, T_{2t}\underline{f}\rangle_{\mathrm{OS}} \le \norm{\underline{f}}_{\mathrm{OS}}\norm{T_{2t}\underline{f}}_{\mathrm{OS}}$。对指标 $m\in{\mathbb{N}}$ 二进迭代上式，立得

$$
\norm{T_t\underline{f}}_{\mathrm{OS}} \le \norm{\underline{f}}_{\mathrm{OS}}^{1 - 2^{-m}}\,\norm{T_{2^m t}\underline{f}}_{\mathrm{OS}}^{2^{-m}}. \tag{13.12}
$$

由 (OS0) 缓增性，$\norm{T_s\underline{f}}_{\mathrm{OS}}^2$ 随 $s\to+\infty$ 至多呈多项式增长 $C(1+s)^M$，故令 $m\to\infty$ 得 $\limsup_{m\to\infty}\norm{T_{2^m t}\underline{f}}_{\mathrm{OS}}^{2^{-m}} \le 1$，遂有 $\norm{T_t\underline{f}}_{\mathrm{OS}} \le \norm{\underline{f}}_{\mathrm{OS}}$。由此 $T_t(\mathcal{N}_+)\subset\mathcal{N}_+$，并唯一诱导出 ${\mathcal{H}}$ 上的强连续自伴收缩半群 $P(t)$（$t\ge 0$），且满足 $P(t) = P(t/2)^2 \ge 0$。由自伴半群谱定理，存在唯一正自伴算子 $H \ge 0$ 使得 $P(t) = e^{-t H}$，且 $H\Omega = 0$。

(3) **空间平移、Lorentz 助推与谱条件**：空间平移 $T_{(0,\mathbf{a})}$ 与时间反射 $\theta$ 对易，故保 $\langle\cdot,\cdot\rangle_{\mathrm{OS}}$ 并诱导出强连续酉群 $e^{-i\mathbf{P}\cdot\mathbf{a}}$，与 $P(t)$ 对易，从而产生四动量算子 $P^\mu = (H, \mathbf{P})$。空间旋转 $\mathrm{SO}(d-1)$ 同理诱导酉表示。对欧氏 $(\tau, x^1)$ 平面内的小角度旋转 $R_1(\alpha)$，若在检验函数支集上 $x_1$ 和各 $x_{k+1}-x_k$ 均位于锐锥 $\{\tau > c|x^1|\}$（$c>0$），则充分小的旋转保持时间正且严格有序，并在反射正性内积下满足局部对称关系 $\langle R_1(\alpha)\underline{f}, \underline{g}\rangle_{\mathrm{OS}} = \langle \underline{f}, R_1(\alpha)\underline{g}\rangle_{\mathrm{OS}}$（因为 $\theta R_1(\alpha)\theta = R_1(-\alpha)$）。由 Fröhlich–Klein–Landau 虚表示定理，该局域对称半群的生成元 $K_1$ 为自伴算子，经解析延拓 $\alpha\mapsto i\chi$ 即产生酉 Lorentz 助推 $e^{i\chi K_1}$。助推生成元与 $(H, \mathbf{P})$ 满足 Poincaré 李代数关系 $[i K_1, H] = -P^1$、$[i K_1, P^1] = -H$；因 $H \ge 0$ 在一切 Lorentz 助推下保持非负，联合谱 $\operatorname{Spec}(P)$ 必落于 $\overline{V}_+$ 内。

(4) **Laplace 逆变换与 Wightman 分布重构**：对 $0 < \tau_1 < \cdots < \tau_n$，引入差值时间 $s_1 = \tau_1$、$s_k = \tau_k - \tau_{k-1} > 0$。由欧氏分布对 $s_k$ 的矩阵元表示（以 $e^{-s_k H}$ 耦合），并利用线增长条件 (13.9) 通过单复变 Laplace 变换的 Paley–Wiener 估计（结合 Cauchy 积分控制向实轴边界延拓时的多项式增长阶，使阶数不随 $n$ 发散），可将 $S_n$ 解析延拓至前管域 $\mathcal{T}_{n-1}$ 并取边值得到满足定理 13.4 全部性质的 Wightman 分布 $\mathcal{W}_n$；(OS3) 全对称性经扩充管域延拓恰好转化为类空微因果性 (W3)，(OS4) 转化为真空唯一性，最后由定理 13.4 得唯一 Wightman 理论。 $\blacksquare$

欧氏场论的另一条重要路径是将欧氏关联函数视为 ${\mathcal{S}}'({\mathbb{R}}^d)$ 上概率测度 $\mu$ 的矩，即**欧氏随机场**（Euclidean random field）。此时需厘清 OS 反射正性与概率论中 Nelson Markov 性的精确关系。

> [!IMPORTANT] 命题 13.9（Nelson 欧氏 Markov 场与 OS 反射正性的包含与差异）
> 设 $\mu$ 为 ${\mathcal{S}}'({\mathbb{R}}^d)$ 上时间反射不变的概率测度（$\theta_*\mu = \mu$），令 $\sigma$-代数 $\Sigma_\pm$ 由支集落于 $\{\pm\tau>0\}$ 的检验函数所涂抹的场生成。假定从时间两侧以互为反射的光滑近似单位逼近 $\delta_0(\tau)$，对每个空间检验函数所得场均有同一 $L^2(\mu)$ 极限，称为锐时间场。令 $\Sigma_0$ 由这些极限生成，则 $\Sigma_0\subset\Sigma_+\cap\Sigma_-$（按 $\mu$ 完备化）。记 $E_+,\,E_-,\,E_0$ 为 $L^2({\mathcal{S}}'({\mathbb{R}}^d),\mu)$ 上对应的条件期望正交投影。称 $\mu$ 满足**Nelson Markov 性**（Nelson Markov property），若 $E_+ E_- = E_+ E_0 E_-$（等价于对一切 $F\in L^2(\Sigma_+,\mu)$ 有 $E_- F = E_0 F$）。则：
>
> 1. **充分性**：若 $\mu$ 时间反射不变且满足 Nelson Markov 性，则 $\mu$ 自动满足 OS 反射正性，且物理 Hilbert 空间自然酉同构于锐时间空间 ${\mathcal{H}}_{\mathrm{OS}} \cong L^2(\Sigma_0, \mu)$，具体地对任意 $F\in L^2(\Sigma_+,\mu)$ 有
>
> $$
> \int_{{\mathcal{S}}'({\mathbb{R}}^d)} \overline{F(\theta\phi)}\,F(\phi)\,\mathrm{d}\mu(\phi)
>     = \norm{E_0 F}_{L^2(\mu)}^2 \ge 0. \tag{13.13}
> $$
> 2. **严格差异**：OS 反射正性严格弱于且广于 Nelson Markov 性。存在满足全部 OS 公理的欧氏高斯场（例如由两个不同质量构成的广义自由场），不满足 Nelson Markov 性；而且在 $d \ge 3$ 的非平凡相互作用场论中，异常标度维数可使锐时间场 $\phi(0,\mathbf{x})$ 与 $\Sigma_0$ 失去意义，而 OS 反射正性仅依赖开半空间 $\tau > 0$ 的检验函数，始终良定义。

**证明.** 对 (1)，记时间反射在 $L^2(\mu)$ 上的酉算子为 $(\vartheta F)(\phi) \coloneqq F(\theta\phi)$。因 $\theta$ 在超平面 $\{\tau = 0\}$ 上逐点为恒等映射，故 $\vartheta$ 在 $L^2(\Sigma_0,\mu)$ 上为恒等算子，且 $\vartheta E_+ = E_- \vartheta$。对任意 $F\in L^2(\Sigma_+,\mu)$，由 $\vartheta F \in L^2(\Sigma_-,\mu)$、条件期望自伴性与 Nelson Markov 性 $E_- F = E_0 F$ 计算得

$$
\begin{aligned}
\langle \vartheta F, F\rangle_{L^2(\mu)}
  &= \langle E_- \vartheta F, F\rangle_{L^2(\mu)} = \langle \vartheta F, E_- F\rangle_{L^2(\mu)} \\
  &= \langle \vartheta F, E_0 F\rangle_{L^2(\mu)} = \langle F, \vartheta E_0 F\rangle_{L^2(\mu)} = \langle F, E_0 F\rangle_{L^2(\mu)} = \norm{E_0 F}_{L^2(\mu)}^2,
\end{aligned}
$$

即得式 (13.13)，从而 $[F]\mapsto E_0 F$ 为 ${\mathcal{H}}_{\mathrm{OS}} \to L^2(\Sigma_0,\mu)$ 的等距同构（由 $L^2(\Sigma_0)\subset L^2(\Sigma_+)$ 知满射）。对 (2)，反例在例 13.10 中显式给出。 $\blacksquare$

#### 例 13.10（自由欧氏标量高斯场的反射正性与广义自由场反例）

在 ${\mathbb{R}}^d$ 上取协方差算子 $C_m \coloneqq (-\Delta + m^2)^{-1}$（$m > 0$）。由 Bochner–Minlos 定理，特征泛函 $\exp\bigl(-\frac{1}{2}\langle f, C_m f\rangle_{L^2}\bigr)$ 在 ${\mathcal{S}}'({\mathbb{R}}^d)$ 上确定唯一的中心高斯概率测度 $\mu_{C_m}$。对任意支集在 $\{\tau > 0\}$ 的实函数 $f\in{\mathcal{S}}_+({\mathbb{R}}^d)$，对时间频率 $p_0$ 留数积分得

$$
C_m\bigl((\tau,\mathbf{x});(\tau',\mathbf{x}')\bigr)
  = \int_{{\mathbb{R}}^{d-1}} \frac{\mathrm{d}^{d-1}\mathbf{p}}{(2\pi)^{d-1}}
    \frac{e^{-\omega_{\mathbf{p}}|\tau-\tau'| + i\mathbf{p}\cdot(\mathbf{x}-\mathbf{x}')}}{2\omega_{\mathbf{p}}},
$$

其中 $\omega_{\mathbf{p}} = \sqrt{|\mathbf{p}|^2 + m^2}$。由于对 $\tau,\tau' > 0$ 有 $|-\tau - \tau'| = \tau + \tau'$，直接验证二次型正性：

$$
\langle \theta f, C_m f\rangle_{L^2}
  = \int_{{\mathbb{R}}^{d-1}} \frac{\mathrm{d}^{d-1}\mathbf{p}}{(2\pi)^{d-1}}
    \frac{1}{2\omega_{\mathbf{p}}}
    \left|\int_0^\infty e^{-\omega_{\mathbf{p}}\tau}\,\widehat{f}(\tau,\mathbf{p})\,\mathrm{d}\tau\right|^2 \ge 0. \tag{13.14}
$$

对指数泛函的线性组合 $F(\phi) = \sum_{a=1}^N c_a e^{i\phi(f_a)}$（$f_a\in{\mathcal{S}}_+({\mathbb{R}}^d)$ 为实函数），由高斯积分与 $\langle \theta f_a, C_m \theta f_a\rangle = \langle f_a, C_m f_a\rangle$ 得

$$
\int \overline{F(\theta\phi)}\,F(\phi)\,\mathrm{d}\mu_{C_m}
  = \sum_{a,b=1}^N \tilde{c}_a^* \tilde{c}_b\,\exp\bigl(\langle \theta f_a, C_m f_b\rangle_{L^2}\bigr) \ge 0,
$$

其中 $\tilde{c}_a \coloneqq c_a e^{-\frac{1}{2}\langle f_a, C_m f_a\rangle}$，最后一步用了半正定矩阵的 Schur 逐项积定理（矩阵 $A_{ab} = \langle \theta f_a, C_m f_b\rangle$ 半正定 $\implies$ 级数 $\sum_{k\ge 0} \frac{1}{k!} A^{\circ k}$ 半正定）。因二阶微分算子 $-\Delta + m^2$ 具有局域性，Dirichlet 边值问题决定唯一调和延拓，故 $\mu_{C_m}$ 同时满足 Nelson Markov 性。

然而若取两个不同质量 $m_1 \neq m_2 > 0$ 的凸组合协方差 $C \coloneqq \frac{1}{2}(C_{m_1} + C_{m_2})$（对应 Källén–Lehmann 谱测度 $\frac{1}{2}(\delta(\mu^2 - m_1^2) + \delta(\mu^2 - m_2^2))$ 的广义自由场），由式 (13.14) 的正锥性，$C$ 仍严格满足 OS 反射正性与全部 OS 公理；但 $C$ 在动量空间中是乘以 $\frac{|p|^2+M^2}{(|p|^2+m_1^2)(|p|^2+m_2^2)}$（$M^2 \coloneqq \frac{1}{2}(m_1^2+m_2^2)$），其逆不再是微分算子。对固定的空间动量 $\mathbf{p}$，锐时间协方差是 $e^{-\sqrt{|\mathbf{p}|^2+m_1^2}\,|\tau|}$ 与 $e^{-\sqrt{|\mathbf{p}|^2+m_2^2}\,|\tau|}$ 两个不同指数的组合，而平稳高斯过程为 Markov 过程当且仅当其协方差是单一指数，故 $\mu_C$ 不满足 Nelson Markov 性。

## 13.3 Haag–Ruelle 散射与代数 QFT（AQFT）

在第 7 章中，Stone–von Neumann 定理保证了有限自由度 Weyl 正则对易关系（CCR）的不可约表示在酉等价意义下唯一。然而在具有无限空间自由度的相对论量子场论中，存在不可数多个互不酉等价的 CCR 表示。这一事实直接否定了传统微扰论中“相互作用表象在无限体积下全局存在”的朴素假定。

> [!IMPORTANT] 定理 13.11（Haag 无相互作用定理）
> 设 $({\mathcal{H}}_1, U_1, \Omega_1, \phi_1)$ 与 $({\mathcal{H}}_2, U_2, \Omega_2, \phi_2)$ 为两个满足 Wightman 公理的实标量场论，其中 $\phi_1$ 为质量 $m > 0$ 的自由实标量场，且两者在等时超平面 $t = 0$ 上存在不可约的锐时间场与共轭动量 $(\phi_j(0,f), \pi_j(0,f))$（$f\in{\mathcal{S}}({\mathbb{R}}^3)$）。若存在酉算子 $V : {\mathcal{H}}_1 \to {\mathcal{H}}_2$ 使得等时正则变量酉等价：
>
> $$
> V\phi_1(0,f)V^{-1} = \phi_2(0,f),
>   \qquad
>   V\pi_1(0,f)V^{-1} = \pi_2(0,f),
>   \qquad \forall f\in{\mathcal{S}}({\mathbb{R}}^3),
> $$
>
> 则必有：(1) $V\Omega_1 = e^{i\alpha}\Omega_2$（两真空相差一常数相位）；(2) 对 $n = 1,2,3,4$，两理论的 $n$-点 Wightman 分布完全重合 $\mathcal{W}_n^{(2)} = \mathcal{W}_n^{(1)}$；特别地，由两点函数满足 $(\Box + m^2)\mathcal{W}_2^{(2)} = 0$ 与 Jost–Schroer 定理，$\phi_2$ 自身必为质量 $m$ 的自由场，散射矩阵平凡 $S = I$。

**证明.** (1) 对三维欧氏群 $E_+(3) = {\mathbb{R}}^3\rtimes\mathrm{SO}(3)$ 的任一元 $(\mathbf{a}, R)$，定义 ${\mathcal{H}}_2$ 上的酉算子 $W(\mathbf{a},R) \coloneqq V U_1((0,\mathbf{a}), R) V^{-1} U_2((0,\mathbf{a}), R)^{-1}$。因 $V$ 与 $U_j$ 均在等时平面上实现同一空间欧氏变换自同构，$W(\mathbf{a},R)$ 与不可约族 $\{\phi_2(0,f), \pi_2(0,f)\}$ 对易，由 Schur 引理必为标量相位 $\chi(\mathbf{a},R) I$，其中 $\chi : E_+(3)\to\mathrm{U}(1)$ 为连续一维特征标。因 $E_+(3)$ 的交换子群恰为整个 $E_+(3)$（$\mathrm{SO}(3)$ 完美且旋转 ${\mathbb{R}}^3$ 无非零不动点），唯一一维特征标为 $\chi \equiv 1$，故 $V U_1((0,\mathbf{a}), R) V^{-1} = U_2((0,\mathbf{a}), R)$。由此 $\Psi \coloneqq V\Omega_1$ 满足 $U_2((0,\mathbf{a}), I)\Psi = \Psi$。由 $\phi_2$ 的空间簇性（或定理 13.4 证明中的弱收敛 $U_2((0,\lambda\mathbf{a}),I)\xrightarrow{w}\ket{\Omega_2}\bra{\Omega_2}$），对单位向量 $\Psi$ 取 $\lambda\to\infty$ 得 $1 = \langle\Psi,\Psi\rangle = \lim_{\lambda\to\infty}\langle\Psi, U_2((0,\lambda\mathbf{a}),I)\Psi\rangle = |\langle\Omega_2,\Psi\rangle|^2$，即 $V\Omega_1 = e^{i\alpha}\Omega_2$。

(2) 由此立即推出对任意 $n\ge 1$，两理论的等时真空期望值相等：$\mathcal{W}_n^{(2)}((0,\mathbf{x}_1),\dots,(0,\mathbf{x}_n)) = \mathcal{W}_n^{(1)}((0,\mathbf{x}_1),\dots,(0,\mathbf{x}_n))$。当 $n \le 4$ 时，差分向量个数 $n-1 \le 3$。考虑差分向量线性无关且张成类空子空间的实点：它们满足 Jost 条件 (13.7)，并构成非空开集；对每个这样的点，存在 $\Lambda\in L_+^\uparrow$ 将这 $n-1$ 个向量同时映入等时超平面 $x^0 = 0$。结合 $W_n^{(1)}, W_n^{(2)}$ 的 $L_+^\uparrow$ 不变性，两者在该开集上相等；由定理 13.5 的扩充管域解析唯一性，对 $n=1,2,3,4$ 在全时空上恒有 $\mathcal{W}_n^{(2)} = \mathcal{W}_n^{(1)}$。特别地，由 $n=2$ 知 $\norm{(\Box+m^2)\phi_2(f)\Omega_2}^2 = 0$，即 $(\Box+m^2)\phi_2(x)\Omega_2 = 0$；结合定理 13.14 的真空分离性（或 Jost–Schroer 论证），可得算子方程 $(\Box+m^2)\phi_2 = 0$ 及自由对易关系，故 $\phi_2$ 必为自由场。 $\blacksquare$

Haag 定理表明，相互作用场论的散射理论不能建立在等时相互作用表象之上，而必须在渐近时间极限 $t\to\pm\infty$ 下，用局域场与单粒子质量壳的耦合严格构造渐近 Fock 态——这正是 Haag–Ruelle 散射理论的出发点。

> [!IMPORTANT] 定理 13.12（Haag–Ruelle 散射理论与 LSZ 约化公式）
> 设实标量 Wightman 场论 $({\mathcal{H}}, U, \Omega, \mathcal{D}, \phi)$ 具有**孤立单粒子质量壳**（isolated mass shell）：能量–动量谱分解为 $\operatorname{Spec}(P) = \{0\} \cup H_m^+ \cup \Sigma_{\mathrm{cont}}$，其中 $m > 0$，$H_m^+ = \{p^2 = m^2, p^0 > 0\}$ 为对应单粒子子空间 ${\mathcal{H}}_1$ 的孤立双曲面，连续谱 $\Sigma_{\mathrm{cont}} \subset \{p^2 \ge M^2, p^0 > 0\}$（$M > m$），且场对光滑紧支单粒子波包 $\psi\in{\mathcal{H}}_1$ 具非零跃迁振幅 $\langle\Omega, \phi(0)\psi\rangle = \sqrt{Z}\int_{H_m^+}\psi\,\mathrm{d}\mu_m$（重整化常数 $Z > 0$）。任取动量紧支光滑函数 $\tilde{f}_j\in C_c^\infty({\mathbb{R}}^3)$（$j=1,\dots,n$），选取光滑截断 $\chi\in C_c^\infty({\mathbb{R}}^4)$，使 $\chi\equiv 1$ 于紧集 $\{p\in H_m^+ : \mathbf{p}\in\bigcup_j\operatorname{supp}\tilde{f}_j\}$ 的某邻域且 $\operatorname{supp}\chi\subset V_+,\ \operatorname{supp}\chi\cap(\{0\}\cup\Sigma_{\mathrm{cont}}) = \emptyset$，定义**准局域单粒子创生场** $B(x) \coloneqq Z^{-1/2}\int \check{\chi}(y)\phi(x+y)\,\mathrm{d}^4y$。令正频 Klein–Gordon 解 $f_j(t,\mathbf{x}) \coloneqq \int_{H_m^+} \tilde{f}_j(\mathbf{p}) e^{-ip\cdot x}\,\mathrm{d}\mu_m(p)$ 并构造含时创生算子
>
> $$
> B(f_j, t)
>   \coloneqq -i\int_{{\mathbb{R}}^3}\bigl(f_j(t,\mathbf{x})\,\partial_t B(t,\mathbf{x})
>     - (\partial_t f_j(t,\mathbf{x}))\,B(t,\mathbf{x})\bigr)\,\mathrm{d}^3\mathbf{x}. \tag{13.15}
> $$
>
> 则：
>
> 1. **强渐近极限与 Fock 结构**：当 $t\to\pm\infty$ 时，向量 $\Psi_n(t) \coloneqq B(f_1,t)\cdots B(f_n,t)\Omega$ 在 ${\mathcal{H}}$ 中**强收敛**至渐近散射态 $\Psi_n^{\mathrm{out}/\mathrm{in}}(f_1,\dots,f_n)$，且其内积严格服从对称 Fock 空间 ${\mathcal{F}}_+({\mathcal{H}}_1)$ 的自由多粒子内积，定义等距波算子 $\Omega_{\pm} : {\mathcal{F}}_+({\mathcal{H}}_1) \to {\mathcal{H}}^{\mathrm{out}/\mathrm{in}} \subset {\mathcal{H}}$ 及散射算子 $S \coloneqq \Omega_+^* \Omega_-$。
> 2. **LSZ 约化公式**：设动量 $p_1',\dots,p_m'$ 与 $p_1,\dots,p_n$ 互不重合，设编时积有缓增分布延拓且外腿单粒子极点留数存在。记连通编时格林函数的 Fourier 变换为 $\widetilde{G}_N^{(T)}(k_1,\dots,k_N) \coloneqq \int_{{\mathbb{R}}^{4N}} e^{i\sum_r k_r\cdot x_r}\langle\Omega, T\phi(x_1)\cdots\phi(x_N)\Omega\rangle_{\mathrm{conn}}\,\mathrm{d}^{4N}x$，则连通 $S$-矩阵元由截肢外腿极点留数给出：
>
> $$
> \begin{aligned}
>     &\langle p_1',\dots,p_m';\mathrm{out}\mid p_1,\dots,p_n;\mathrm{in}\rangle_{\mathrm{conn}} \\
>     &\quad = \Bigl(\frac{-i}{\sqrt{Z}}\Bigr)^{m+n}\prod_{j=1}^m (p_j'^2 - m^2)\prod_{k=1}^n (p_k^2 - m^2) \\
>     &\qquad \times \widetilde{G}_{m+n}^{(T)}(p_1',\dots,p_m', -p_1,\dots,-p_n)\Big|_{p_j'^2 = p_k^2 = m^2}.
>   \end{aligned} \tag{13.16}
> $$

**证明概要.** (1) 因 $\operatorname{supp}\chi$ 仅截获单粒子壳 $H_m^+$，对单粒子情形 $B(f, t)\Omega = B(f, 0)\Omega \in {\mathcal{H}}_1$ 与时间 $t$ 无关（因 $B(x)\Omega$ 精确满足 Klein–Gordon 方程，式 (13.15) 的 Wronskian 守恒）。对 $n\ge 2$，先设波包速度支集 $V_j \coloneqq \{\mathbf{p}/\omega_{\mathbf{p}} : \mathbf{p}\in\operatorname{supp}\tilde{f}_j\}$ 两两不交。由稳相法，波包 $f_j(t,\mathbf{x})$ 集中在$t V_j$ 附近，在 $\mathbf{x}/t$ 与 $V_j$ 保持固定正距离时对任意 $N$ 以 $O(|t|^{-N})$ 快速衰减；同时由于有质量隙 $m > 0$，截断（连通）Wightman 函数 $W_k^T$ 在类空分离距离 $R$ 上以 $O(R^{-N})$（实际为指数级 $e^{-mR}$）衰减（Araki–Hepp–Ruelle 强簇定理）。展开 $\norm{\frac{\mathrm{d}}{\mathrm{d} t}\Psi_n(t)}^2$ 为截断分布之和：因 $\frac{\mathrm{d}}{\mathrm{d} t}B(f_j, t)\Omega = 0$，所有仅含单粒子两点的非连通项自动消去，剩余含至少一个 $k\ge 3$ 连通簇或交叉对易项的贡献在两两相距 $c|t|$ 的球体间受强簇衰减压制为 $O(|t|^{-N})$（对速度支集重叠的一般情形，利用色散衰减 $\|f_j(t,\cdot)\|_{L^\infty} \lesssim (1+|t|)^{-3/2}$ 亦可由 Cook 方法证得 $\norm{\frac{\mathrm{d}}{\mathrm{d} t}\Psi_n(t)} = O(|t|^{-3/2}) \in L^1([1,\infty))$）。由 Cauchy 准则，强极限 $\lim_{t\to\pm\infty}\Psi_n(t)$ 存在，且在极限下所有 $k\ge 3$ 连通项消去，内积仅剩两点函数乘积之和，恰为自由 Fock 空间内积。

(2) 对每个波包，利用 $(\Box_x + m^2)f_j = 0$ 与分部积分可得恒等式

$$
B(f_j, t_2) - B(f_j, t_1)
  = -i\int_{t_1}^{t_2}\!\!\int_{{\mathbb{R}}^3} f_j(x)\,(\Box_x + m^2)B(x)\,\mathrm{d}^4 x.
$$

在连通编时函数中（出射腿用 $B^\dagger$，入射腿用 $B$）逐一对各出射波包 $\bar{f}_j'$ 与入射波包 $f_k$ 将时间积分从 $-\infty$ 延至 $+\infty$，取连通部分排除了分解成多组独立散射的项，边界项 $t\to\pm\infty$ 按强收敛恰好拉出 $\mathrm{out}/\mathrm{in}$ 态，而内部算子 $i(\Box_x + m^2)$ 在 Fourier 空间化为 $-i(p^2 - m^2)$。由于 $\chi$ 在所涉动量附近恒为 $1$，在壳极限 $p^2 \to m^2$ 下 $B$ 与 $Z^{-1/2}\phi$ 的极点留数完全一致，即得 LSZ 约化公式 (13.16)。 $\blacksquare$

Wightman 场虽直接联系粒子物理，但无界算子域处理繁琐，且同一物理理论可由不同局域多项式场生成（Borchers 等价类）。将焦点从点状场转向每个有界时空区域上的**有界可观测量代数**，即得**代数量子场论**（Algebraic QFT，AQFT）的 Haag–Kastler 公理。

> [!NOTE] 定义 13.13（Haag–Kastler 局域 von Neumann 代数网）
> 记 $\mathcal{K}$ 为 ${\mathbb{R}}^{1,3}$ 中所有有界开双锥（因果菱形）的偏序族，对任一子集 $S\subset{\mathbb{R}}^{1,3}$ 记其类空补为 $S' \coloneqq \{x\in{\mathbb{R}}^{1,3} : (x-y)^2 < 0,\ \forall y\in S\}$。一个**Haag–Kastler 局域代数网**（Haag–Kastler net）是指给每个 $\mathcal{O}\in\mathcal{K}$ 赋予可分 Hilbert 空间 ${\mathcal{H}}$ 上的一个 von Neumann 代数 $\mathcal{A}(\mathcal{O})\subset\mathcal{B}({\mathcal{H}})$（卷三第 13 章），满足：
>
> 1. **(HK1) 单调性（Isotony）**：$\mathcal{O}_1\subset\mathcal{O}_2 \implies \mathcal{A}(\mathcal{O}_1)\subset\mathcal{A}(\mathcal{O}_2)$，由此形成准局域 $C^*$-代数 $\mathcal{A} \coloneqq \overline{\bigcup_{\mathcal{O}\in\mathcal{K}}\mathcal{A}(\mathcal{O})}^{\norm{\cdot}}$；
> 2. **(HK2) 局域性（Einstein 因果性）**：若 $\mathcal{O}_1\subset\mathcal{O}_2'$，则 $\mathcal{A}(\mathcal{O}_1)\subset\mathcal{A}(\mathcal{O}_2)'$（后者为交换子代数）；
> 3. **(HK3) Poincaré 协变性**：存在强连续酉表示 $U(a,\Lambda)$ 使 $U(a,\Lambda)\mathcal{A}(\mathcal{O})U(a,\Lambda)^{-1} = \mathcal{A}(\Lambda\mathcal{O}+a)$；
> 4. **(HK4) 谱条件与真空**：平移生成元满足 $\operatorname{Spec}(P)\subset\overline{V}_+$，且存在唯一不变单位真空向量 $\Omega\in{\mathcal{H}}$；
> 5. **(HK5) 弱可加性**：对任意非空 $\mathcal{O}\in\mathcal{K}$，平移生成的 von Neumann 代数满足 $\bigvee_{a\in{\mathbb{R}}^4}\mathcal{A}(\mathcal{O}+a) = \mathcal{B}({\mathcal{H}})$。
>
> 对一般开区域 $W\subset{\mathbb{R}}^{1,3}$（如无界楔区），定义 $\mathcal{A}(W) \coloneqq \bigvee_{\mathcal{O}\in\mathcal{K},\,\mathcal{O}\subset W}\mathcal{A}(\mathcal{O})$。

仅由谱条件、平移协变性、弱可加性与局域性，便可导出相对论量子真空极具反直觉色彩的长程纠缠结构。

> [!IMPORTANT] 定理 13.14（Reeh–Schlieder 真空循环分离定理）
> 在满足定义 13.13 的 Haag–Kastler 代数网中，对**任意**非空开区域 $\mathcal{O}\subset{\mathbb{R}}^{1,3}$（无论其时空尺度多么微小）：
>
> 1. 真空 $\Omega$ 对 $\mathcal{A}(\mathcal{O})$ 是**循环的**（cyclic），即 $\overline{\mathcal{A}(\mathcal{O})\Omega} = {\mathcal{H}}$；
> 2. 若类空补 $\mathcal{O}'$ 具有非空内部，则 $\Omega$ 对 $\mathcal{A}(\mathcal{O})$ 同时是**分离的**（separating），即 $A\in\mathcal{A}(\mathcal{O})$ 且 $A\Omega = 0 \implies A = 0$。

**证明.** (1) 设 $\Psi\in{\mathcal{H}}$ 正交于 $\mathcal{A}(\mathcal{O})\Omega$。任取非空开球 $\mathcal{O}_0$（$\overline{\mathcal{O}_0}\subset\mathcal{O}$）及 $\delta > 0$，使 $\mathcal{O}_0 + B_\delta(0)\subset\mathcal{O}$。对任意 $n\ge 1$ 及 $A_1,\dots,A_n\in\mathcal{A}(\mathcal{O}_0)$，令 $A_k(x_k) \coloneqq U(x_k) A_k U(x_k)^{-1}$，并引入变量 $\xi_1 \coloneqq x_1$、$\xi_k \coloneqq x_k - x_{k-1}$（$k=2,\dots,n$）。因 $U(x_n)^{-1}\Omega = \Omega$，函数 $F(x_1,\dots,x_n) \coloneqq \langle\Psi, A_1(x_1)\cdots A_n(x_n)\Omega\rangle$ 写作

$$
\widetilde{F}(\xi_1,\dots,\xi_n) \coloneqq \langle\Psi,\, e^{iP\cdot\xi_1} A_1 e^{iP\cdot\xi_2} A_2\cdots e^{iP\cdot\xi_n} A_n\Omega\rangle.
$$

由谱条件 $\operatorname{Spec}(P)\subset\overline{V}_+$，对每个 $z_k = \xi_k + i\eta_k$（$\eta_k\in\overline{V}_+$），算子 $e^{iP\cdot z_k} = e^{iP\cdot\xi_k} e^{-P\cdot\eta_k}$ 范数一致不超过 $1$，且在开上管域 ${\mathbb{R}}^4 + i V_+$ 上强全纯、在闭管域 ${\mathbb{R}}^4 + i\overline{V}_+$ 上强连续。故 $\widetilde{F}$ 延拓为 $({\mathbb{R}}^4 + i\overline{V}_+)^n$ 上有界连续、在 $({\mathbb{R}}^4 + i V_+)^n$ 上全纯的函数。当 $x_1,\dots,x_n\in B_\delta(0)$ 时，各 $A_k(x_k)\in\mathcal{A}(\mathcal{O}_0 + x_k)\subset\mathcal{A}(\mathcal{O})$，故 $A_1(x_1)\cdots A_n(x_n)\in\mathcal{A}(\mathcal{O})$，由正交假设 $\widetilde{F}$ 在 $0\in{\mathbb{R}}^{4n}$ 的实开邻域上恒为零。逐变元应用边界唯一性（完整证明见习题 13.4）：固定 $v\in V_+$ 与已知零点开集中的基点（第 $k$ 个分量记为 $u_k$），单复变函数 $g(\lambda) \coloneqq \widetilde{F}(\dots, u_k + \lambda v, \dots)$（$\operatorname{Im}\lambda \ge 0$）在开上半平面 $\mathbb{H}_+$ 有界全纯、连续至实轴且在实开区间 $(-\varepsilon,\varepsilon)$ 上为零。由 Schwarz 反射原理，$g$ 跨过 $(-\varepsilon,\varepsilon)$ 全纯延拓至下半平面，从而恒为零。如此可将零点开集沿整个 ${\mathbb{R}} v$ 平移，依次取四个线性无关的 $v\in V_+$ 即覆盖第 $k$ 个变元的全部实空间。对 $k = n, n-1,\dots,1$ 依次归纳，证得 $F(x_1,\dots,x_n) \equiv 0$ 对一切 $x_1,\dots,x_n\in{\mathbb{R}}^4$ 成立。即 $\Psi$ 正交于 $\bigl(\bigvee_{x\in{\mathbb{R}}^4}\mathcal{A}(\mathcal{O}_0+x)\bigr)\Omega$；由弱可加性 (HK5)，该代数等于 $\mathcal{B}({\mathcal{H}})$，故 $\Psi = 0$，证毕循环性。

(2) 若 $\mathcal{O}'$ 含非空开集 $\mathcal{O}_1$，则由 (1) 知 $\overline{\mathcal{A}(\mathcal{O}_1)\Omega} = {\mathcal{H}}$。若 $A\in\mathcal{A}(\mathcal{O})$ 满足 $A\Omega = 0$，对一切 $B\in\mathcal{A}(\mathcal{O}_1)\subset\mathcal{A}(\mathcal{O})'$ 有 $AB\Omega = BA\Omega = 0$。因 $A$ 有界且 $\mathcal{A}(\mathcal{O}_1)\Omega$ 稠密，必有 $A = 0$。 $\blacksquare$

由定理 13.14，对**右 Rindler 楔区**（right Rindler wedge）$W_R \coloneqq \{x\in{\mathbb{R}}^{1,3} : x^1 > |x^0|\}$（其类空补为左楔区 $W_L = \{x^1 < -|x^0|\}$，有非空内部），真空 $\Omega$ 对 von Neumann 代数 $\mathcal{A}(W_R)$ 既是循环的又是分离的。由此调用 Tomita–Takesaki 模理论（卷三第 22 章，第 10 章）：反线性算子 $S_{W_R}^0(A\Omega) \coloneqq A^*\Omega$（$A\in\mathcal{A}(W_R)$）可闭，其闭包极分解 $S_{W_R} = J_{W_R}\Delta_{W_R}^{1/2}$ 给出反酉模共轭 $J_{W_R}$、正自伴模算子 $\Delta_{W_R}$ 及模自同构群 $\sigma_t^\Omega(A) \coloneqq \Delta_{W_R}^{it} A \Delta_{W_R}^{-it}$。对由 Wightman 场生成的局域网，这套算子代数模结构具有完全几何化的显式形式。

> [!IMPORTANT] 定理 13.15（Bisognano–Wichmann 定理与 Unruh 热效应）
> 设 $\mathcal{A}(\mathcal{O})$ 为由实标量 Wightman 场 $\phi$ 生成的 Haag–Kastler 代数网，记沿 $x^1$ 轴的 Lorentz 助推单参数群为
>
> $$
> \Lambda_1(s) \coloneqq
>   \begin{pmatrix}
>     \cosh s & \sinh s & 0 & 0 \\
>     \sinh s & \cosh s & 0 & 0 \\
>     0 & 0 & 1 & 0 \\
>     0 & 0 & 0 & 1
>   \end{pmatrix},
>   \qquad U\bigl(0, \Lambda_1(s)\bigr) \eqqcolon e^{i s K_1},
> $$
>
> 并记 $(x^0,x^1)$-反射为 $j_1(x^0,x^1,x^2,x^3) \coloneqq (-x^0,-x^1,x^2,x^3)$，绕 $x^1$ 轴旋转角 $\pi$ 为 $R_1(\pi)$。则右 Rindler 楔区 $(\mathcal{A}(W_R),\Omega)$ 的 Tomita–Takesaki 模算子与模共轭精确等于
>
> $$
> \Delta_{W_R} = e^{-2\pi K_1},
>   \qquad
>   J_{W_R} = \Theta\,U\bigl(0, R_1(\pi)\bigr), \tag{13.17}
> $$
>
> 其中 $\Theta$ 为定理 13.6 的 CPT 反酉算子。从而楔区模流即为重标 Lorentz 助推：
>
> $$
> \sigma_t^\Omega(A)
>   = U\bigl(0,\Lambda_1(-2\pi t)\bigr)\,A\,U\bigl(0,\Lambda_1(2\pi t)\bigr),
>   \qquad \forall A\in\mathcal{A}(W_R),\ t\in{\mathbb{R}}, \tag{13.18}
> $$
>
> 且楔区对偶性成立 $J_{W_R}\mathcal{A}(W_R)J_{W_R} = \mathcal{A}(W_R)' = \mathcal{A}(W_L)$。
>
> 特别地，对固有时加速度为 $a > 0$ 的匀加速 Rindler 观测者（其世界线 $x(\tau_p) = \Lambda_1(a\tau_p)(0,a^{-1},0,0)$ 对应的固有时演化为 $\alpha_{\tau_p}(A) \coloneqq U(0,\Lambda_1(a\tau_p)) A U(0,\Lambda_1(-a\tau_p))$），闵可夫斯基真空态 $\omega(A) = \langle\Omega, A\Omega\rangle$ 限制到 $\mathcal{A}(W_R)$ 上满足反温度 $\beta = 2\pi/a$ 的 KMS 平衡条件（第 10 章），即观测到精确的**Unruh 温度**（Unruh temperature）
>
> $$
> T_{\mathrm{Unruh}} = \frac{a}{2\pi}
>   \qquad\Bigl(\text{恢复物理常数后 } T_{\mathrm{Unruh}} = \frac{\hbar a}{2\pi c k_B}\Bigr). \tag{13.19}
> $$

**证明概要.** 首先验算 $J \coloneqq \Theta U(0,R_1(\pi))$ 的性质：因 $\Theta$ 反酉、$U(0,R_1(\pi))$ 酉且两者对易，故 $J$ 为反酉对合（$J^2 = I$），且 $J\phi(x)J^{-1} = \phi(-R_1(\pi)x) = \phi(j_1 x)$。由于 $j_1$ 与 $\Lambda_1(s)$ 对易，有 $J e^{isK_1} J^{-1} = e^{isK_1}$；结合 $J$ 的反线性性立得 $J K_1 J^{-1} = -K_1$，故 $J e^{-\pi K_1} J = e^{\pi K_1}$。

核心在于验证在由 $\operatorname{supp} f_k \subset W_R$ 生成的稠密多项式态 $\Phi = \phi(f_1)\cdots\phi(f_n)\Omega$ 上成立 $J e^{-\pi K_1}\Phi = \phi(\bar{f}_n)\cdots\phi(\bar{f}_1)\Omega = S_{W_R}\Phi$。对任意 $x\in W_R$（即 $x^1 > |x^0|$）及复助推参数 $s = i\theta$（$0 < \theta < \pi$），计算复坐标

$$
\Lambda_1(i\theta)x
  = \bigl(x^0\cos\theta + i x^1\sin\theta,\; i x^0\sin\theta + x^1\cos\theta,\; x^2,\; x^3\bigr),
$$

其虚部为 $(x^1\sin\theta, x^0\sin\theta, 0, 0)$，满足 $(x^1)^2\sin^2\theta - (x^0)^2\sin^2\theta > 0$ 且第零分量 $x^1\sin\theta > 0$，因而严格落入前光锥 $+V_+$。同理对 $j_1 x \in W_L$，复变换 $\Lambda_1(-i\theta)(j_1 x)$ 在 $0 < \theta < \pi$ 时的虚部恰为 $(x^1\sin\theta, x^0\sin\theta, 0, 0) \in +V_+$，且当 $\theta\uparrow\pi$ 时趋于 $\Lambda_1(-i\pi)j_1 x = x$。先取 $x_1,\ x_2-x_1,\dots,x_n-x_{n-1}\in W_R$ 的有序支集，这样相邻差也满足上述虚部条件，各点两两类空分离。对实 $s$ 考察内积

$$
h(s) \coloneqq \langle \Psi,\, e^{-isK_1} J \Phi\rangle
  = \bigl\langle \phi(g_1)\cdots\phi(g_m)\Omega,\;
    \phi\bigl(\Lambda_1(-s)j_1 \bar{f}_1\bigr)\cdots\phi\bigl(\Lambda_1(-s)j_1 \bar{f}_n\bigr)\Omega\bigr\rangle.
$$

对这些支集，场乘积作用于真空的管域解析性使右边延拓至 $0<\operatorname{Im}s<\pi$。在 $s=i\pi$ 的边界，$j_1$ 被复助推抵消，由局域性可把两两类空的场逆序排列。一般支集的推广及算子定义域的控制需用 Bisognano–Wichmann 的解析延拓与共同核心论证。因在 $s = i\pi$ 处 $e^{-i(i\pi)K_1} J = e^{\pi K_1} J = J e^{-\pi K_1}$，立得

$$
\langle \Psi,\, J e^{-\pi K_1}\Phi\rangle
  = \langle \Psi,\, \phi(\bar{f}_n)\cdots\phi(\bar{f}_1)\Omega\rangle
  = \langle \Psi,\, S_{W_R}\Phi\rangle.
$$

在上述共同核心上取闭包，再用极分解唯一性，即证 $\Delta_{W_R}^{1/2} = e^{-\pi K_1}$ 与 $J_{W_R} = J$，得式 (13.17)–(13.18)。

对 Unruh 效应，比较模自同构 $\sigma_t^\Omega(A) = U(0,\Lambda_1(-2\pi t)) A U(0,\Lambda_1(2\pi t))$ 与固有时演化 $\alpha_{\tau_p}(A) = U(0,\Lambda_1(a\tau_p)) A U(0,\Lambda_1(-a\tau_p))$，立刻读出 $\sigma_t^\Omega = \alpha_{-(2\pi/a)t}$。回扣第 10 章 Tomita–Takesaki 模流与 KMS 态的精准对应 $\sigma_t^\omega = \alpha_{-\beta t}$，即知 $\omega|_{\mathcal{A}(W_R)}$ 为关于 $\alpha_{\tau_p}$ 的 $\beta = 2\pi/a$ KMS 热平衡态，对应温度 $T_{\mathrm{Unruh}} = 1/\beta = a/(2\pi)$。 $\blacksquare$

#### 例 13.16（$1+1$ 维有质量 Klein–Gordon 场的类空指数尾与 Rindler 模哈密顿量）

在 $1+1$ 维闵可夫斯基时空 ${\mathbb{R}}^{1,1}$ 中，质量 $m > 0$ 自由实标量场的两点 Wightman 分布为 $W_2(t,x) = \int_{\mathbb{R}} \frac{\mathrm{d} p}{4\pi\omega_p} e^{-i\omega_p t + ipx}$（$\omega_p = \sqrt{p^2+m^2}$）。在类空区域 $|x| > |t|$，作 Lorentz 助推至等时面并令 $r \coloneqq \sqrt{x^2-t^2} > 0$、$p = m\sinh u$，取空间正向沿分离向量，将全实轴的指数积分路径平移 $i\pi/2$，精确化为修正 Bessel 函数

$$
W_2(t, x) = \frac{1}{2\pi}\int_0^\infty e^{-m r\cosh u}\,\mathrm{d} u
  = \frac{1}{2\pi} K_0\bigl(m\sqrt{x^2 - t^2}\bigr) > 0,
  \qquad |x| > |t|, \tag{13.20}
$$

其在光锥外以 $(8\pi m r)^{-1/2} e^{-mr}$ 指数衰减却处处严格为正，而对易子 $[\phi(t,x),\phi(0,0)] = W_2(t,x) - W_2(-t,-x)$ 在类空区恒为零，在类时区 $|t| > |x|$ 等于 $-\frac{i}{2}\operatorname{sgn}(t) J_0\bigl(m\sqrt{t^2 - x^2}\bigr)$。这一对比清晰展示了 Reeh–Schlieder 真空跨类空关联与微因果性的共存机制。

另一方面，在 $1+1$ 维中，Lorentz 助推生成元由能量密度 $T_{00}(0,x) = \frac{1}{2}\bigl(\pi^2 + (\partial_x\phi)^2 + m^2\phi^2\bigr)$ 线性加权给出：$K_1 = \int_{\mathbb{R}} x\,T_{00}(0,x)\,\mathrm{d} x$。依定理 13.15，将真空态约化到右半直线 $A = \{x > 0\}$ 时，形式约化密度矩阵 $\rho_A \propto e^{-\mathcal{K}_A}$ 的**模哈密顿量**（modular Hamiltonian）恰为距离视界呈线性斜坡的局域积分：

$$
\mathcal{K}_A = 2\pi \int_0^\infty x\,T_{00}(0,x)\,\mathrm{d} x
  = \pi \int_0^\infty x\Bigl(\pi(x)^2 + \bigl(\partial_x\phi(x)\bigr)^2 + m^2\phi(x)^2\Bigr)\mathrm{d} x. \tag{13.21}
$$

离散化为有限自由度一维格点链后（见习题 13.6），$\mathcal{K}_A$ 成为正定二次型，可用其低能谱和关联矩阵检验线性权重近似的精度。

## 13.4 数值实验：欧氏反射正性、类空指数尾与跨卷贯通

下面以两组紧凑可复现的数值实验验证本章的核心公理结构：(a) 在二维周期环面 ${\mathbb{Z}}_L\times{\mathbb{Z}}_L$（$L = 2M$ 为偶数）上用二维 FFT 精确构造离散自由欧氏标量场协方差矩阵 $C = (-\Delta_{\mathrm{lat}} + m^2)^{-1}$，跨反射超平面（键反射 $\theta(\tau,x) = (L-1-\tau, x)$，半空间 $\tau\in\{0,\dots,M-1\}$）组装完整 OS 反射正性 Gram 矩阵 $M_{(\tau,x),(\tau',x')} \coloneqq C((\tau+\tau'+1)\bmod L, (x-x')\bmod L)$，检验其全体特征值非负，并由零空间动量切片验证有效质量精确收敛至格点色散质量 $m_{\mathrm{lat}} = 2\operatorname{arcsinh}(m/2)$ 的指数簇性衰减；(b) 对 $1+1$ 维有质量 Klein–Gordon 场作紫外高斯涂抹（$\sigma = 0.04$），直接数值积分检验远离光锥的类空采样点上对易子在数值精度内为零而两点函数吻合例 13.16 的指数尾 $\frac{1}{2\pi}K_0(m\sqrt{x^2-t^2})$，同时类时区对易子吻合 $-\frac{i}{2}\operatorname{sgn}(t)J_0(m\sqrt{t^2-x^2})$。

### 二维环面 OS 反射正性检验与 $1+1$ 维 Klein–Gordon 类空指数尾

```python
import numpy as np
from scipy.special import k0, j0

# (a) 2D 周期环面自由欧氏标量场: OS 反射正性与指数簇衰减
L, m = 24, 0.6
M = L // 2
k = 2.0 * np.pi * np.fft.fftfreq(L)
K0, K1 = np.meshgrid(k, k, indexing="ij")
denom = m ** 2 + 4.0 * np.sin(0.5 * K0) ** 2 + 4.0 * np.sin(0.5 * K1) ** 2
G = np.fft.ifft2(1.0 / denom).real

# 跨键反射超平面组装半空间 OS Gram 矩阵
t_arr = np.repeat(np.arange(M), L)
x_arr = np.tile(np.arange(L), M)
dtau = (t_arr[:, None] + t_arr[None, :] + 1) % L
dx = (x_arr[:, None] - x_arr[None, :]) % L
eigs = np.linalg.eigvalsh(G[dtau, dx])
assert eigs.min() > -1e-14 and eigs.max() > 0.5

# 零动量切片有效质量与大距离指数簇性衰减
G0 = G.sum(axis=1)
m_lat = 2.0 * np.arcsinh(0.5 * m)
m_eff = np.arccosh((G0[2:M] + G0[0:M - 2]) / (2.0 * G0[1:M - 1]))
assert np.max(np.abs(m_eff - m_lat)) < 1e-12
assert G[0, M] < 0.01 * G[0, 0]

# (b) 1+1D Klein-Gordon 场: 类空零对易与非零指数尾部
m1, sig = 1.0, 0.04
p = np.linspace(-300.0, 300.0, 30001)
dp = p[1] - p[0]
om = np.sqrt(p ** 2 + m1 ** 2)
win = np.exp(-0.5 * (sig * p) ** 2)

def w2_and_comm(t_val, x_val):
    ph = om * t_val - p * x_val
    ep, em = np.exp(-1j * ph), np.exp(1j * ph)
    w2 = np.sum(win * ep / (4.0 * np.pi * om)) * dp
    cm = np.sum(win * (ep - em) / (4.0 * np.pi * om)) * dp
    return w2, cm

for t_s, x_s in [(0.0, 1.5), (0.5, 2.5), (1.0, 3.0)]:
    w2, cm = w2_and_comm(t_s, x_s)
    w2_ref = k0(m1 * np.sqrt(x_s ** 2 - t_s ** 2)) / (2.0 * np.pi)
    assert abs(cm) < 1e-12 and w2.real > 0.0
    assert abs(w2.real - w2_ref) / w2_ref < 5e-3

_, cm_tl = w2_and_comm(2.5, 0.5)
assert abs(cm_tl.imag + 0.5 * j0(m1 * np.sqrt(2.5 ** 2 - 0.5 ** 2))) < 2e-3
```

程序运行中，半空间 $288\times 288$ 反射正性 Gram 矩阵的最小特征值在双精度浮点零界 $-2.4\times 10^{-16}$ 以内，零动量切片有效质量与理论值 $m_{\mathrm{lat}} \approx 0.591346$ 吻合至 $10^{-13}$ 量级；在 $1+1$ 维 Klein–Gordon 检验中，类空分离下的对易子消失至 $10^{-16}$ 量级，而两点分布 $W_2$ 以低于 $0.2\%$ 的相对误差复现正值指数尾 $\frac{1}{2\pi}K_0(m\sqrt{x^2-t^2})$。

> [!WARNING] 公理化量子场论中的三类典型概念误区
> 1. **将量子场 $\phi(x)$ 误作逐点算子并直接作逐点乘积**：即便在自由场中，逐点态 $\phi(x)\Omega$ 亦具有无穷范数，且分布乘积 $\phi(x)^2$ 无定义。严格定义局域复合算子必须经由 Wick 正规序（自由场）或紫外截断与重正化极限（相互作用场，第 14 章）。
> 2. **将 Reeh–Schlieder 定理误解为超光速信息传递**：定理 13.14 允许用微小区域 $\mathcal{O}$ 内的非酉算子 $A\in\mathcal{A}(\mathcal{O})$ 作用在真空上逼近全局任意态（包括类空遥远处的粒子激发），这源于真空本身在类空区域间具有极强纠缠，相当于条件后选择（post-selection）。若局域观测者对系统施加任何无条件可执行的局域酉操作 $U\in\mathcal{A}(\mathcal{O})$，则对一切类空可观测量 $B\in\mathcal{A}(\mathcal{O}')$ 恒有 $\langle U\Omega, B U\Omega\rangle = \langle\Omega, U^* U B\Omega\rangle = \langle\Omega, B\Omega\rangle$，绝不能传递任何超光速信号。
> 3. **认为相互作用表象在无限体积下全局成立**：按定理 13.11（Haag 定理），若相互作用场与自由场在等时超平面上酉等价，则必退化为自由场。微扰 Dyson 展开在物理上须先置于有限体积与紫外截断下构造近似酉演化，再在无穷体极限下经由重正化跳转至与自由 Fock 空间酉不等价的物理 Hilbert 空间。

> [!NOTE] 公理化量子场论的框架贯通与跨卷坐标
> 本章串联起相对论量子场论从闵可夫斯基分布、欧氏测度到算子代数网的三大严格公理柱：
>
> ![矢量示意图](./figures/tikz-a2efa4f516.svg)
>
> 在全书体系中，这一架构与多个核心分支深度互文：(1) 算子值缓增分布与 Schwartz 核定理直接承接卷三第 9 章，Haag–Kastler 代数网与 Tomita–Takesaki 模理论对接卷三第 13、22 章；(2) Haag 定理与习题 13.5 以最尖锐的形式呈现了第 7 章 Stone–von Neumann 唯一性定理在无限自由度下的失效；(3) Bisognano–Wichmann 定理将 Rindler 楔区模流化为 Lorentz 助推，把 Unruh 热效应纳入第 10 章 KMS 平衡态的一般理论；(4) Osterwalder–Schrader 重构定理则为第 14 章构造性量子场论（$\phi^4_2,\phi^4_3$ 欧氏测度与重正化群）、第 15 章共形场论与顶点算子代数及第 16 章规范场论奠定了严格的公理底盘。

## 本章习题

1. **13.1** **[基础]**  考虑四维自由有质量实标量场（$m > 0$）的两点 Wightman 分布 $W_2(z) = \int_{{\mathbb{R}}^3}\frac{\mathrm{d}^3\mathbf{p}}{(2\pi)^3 2\omega_{\mathbf{p}}} e^{-ip\cdot z}$（$p^0 = \omega_{\mathbf{p}} = \sqrt{|\mathbf{p}|^2+m^2}$）。证明对任意类空分离 $z = x-y$（$z^2 < 0$），$W_2(z)$ 取正实数值且满足对称性 $W_2(z) = W_2(-z)$，由此严格验证类空微因果性 $[\phi(x),\phi(y)] = 0$，并求 $W_2(z)$ 在 $z^2 < 0$ 上的修正 Bessel 函数 $K_1$ 显式表达式。
2. **13.2** **[基础]**  计算二维欧氏空间 ${\mathbb{R}}^2$ 上自由有质量标量场的欧氏传播子（$m > 0,\ x\neq 0$）

$$
G_E(x) \coloneqq \int_{{\mathbb{R}}^2}\frac{\mathrm{d}^2 p}{(2\pi)^2}\frac{e^{ip\cdot x}}{|p|^2 + m^2},
$$

  证明 $G_E(x) = \frac{1}{2\pi}K_0(m|x|)$，给出其在短距 $|x|\to 0^+$ 的对数奇性与长距 $|x|\to\infty$ 的指数衰减渐近式，并在缓增分布空间 ${\mathcal{S}}'({\mathbb{R}}^2)$ 意义下严格验证 $(-\Delta + m^2)G_E = \delta^{(2)}$。
3. **13.3** **[进阶]**  仅从定义 13.7 中的欧氏缓增性 (OS0)、时间平移不变性 (OS1) 与反射正性 (OS2) 出发，严格证明正时间平移算子族 $T_t$（$t \ge 0$）在物理商空间 $\mathcal{E}_+/\mathcal{N}_+$ 上保持零空间 $\mathcal{N}_+$，并唯一诱导出 ${\mathcal{H}}_{\mathrm{OS}}$ 上的强连续自伴正定收缩半群 $P(t) = e^{-t H}$（$H \ge 0$）。特别地，请完整写出由 Cauchy–Schwarz 二进迭代推出 $\norm{T_t\underline{f}}_{\mathrm{OS}} \le \norm{\underline{f}}_{\mathrm{OS}}$ 的全部估计细节。
4. **13.4** **[进阶]**  证明 Reeh–Schlieder 定理中的关键解析引理：设 $U(x) = e^{i P\cdot x}$ 为可分 Hilbert 空间 ${\mathcal{H}}$ 上满足谱条件 $\operatorname{Spec}(P)\subset\overline{V}_+$ 的强连续时空平移酉表示。对任意 $\Phi,\Psi\in{\mathcal{H}}$，证明 $h(x) \coloneqq \langle \Psi, U(x)\Phi\rangle$ 可延拓为前管域 ${\mathbb{R}}^4 + i V_+$ 上的有界全纯函数且连续延拓至 ${\mathbb{R}}^4$；进一步，若 $h$ 在非空开球 $B_\delta(0)\subset{\mathbb{R}}^4$ 上恒为零，利用沿前光锥方向 $v\in V_+$ 的复射线限制 $g(\lambda) \coloneqq h(x + \lambda v)$ 与单复变 Schwarz 反射原理，证明 $h(x) \equiv 0$ 对一切 $x\in{\mathbb{R}}^4$ 成立。
5. **13.5** **[挑战]**  考虑 ${\mathbb{R}}^3$ 上两个不同质量 $m_1 > 0$ 与 $m_2 > 0$（$m_1\neq m_2$）的自由实标量场在等时面 $t = 0$ 处的 Fock 表示 $({\mathcal{H}}_1,\phi_1,\pi_1,\Omega_1)$ 与 $({\mathcal{H}}_2,\phi_2,\pi_2,\Omega_2)$，二者满足相同的正则对易关系 $[\phi(\mathbf{x}),\pi(\mathbf{y})] = i\delta^{(3)}(\mathbf{x}-\mathbf{y})$。
  (1) 写出联系两套产生湮灭算子的 Bogoliubov 变换 $a_2(\mathbf{p}) = \alpha(\mathbf{p})a_1(\mathbf{p}) + \beta(\mathbf{p})a_1^\dagger(-\mathbf{p})$，显式求出 $\alpha(\mathbf{p}),\,\beta(\mathbf{p})$ 并讨论其在有限体积箱 $[0,L]^3$ 与无限体积 ${\mathbb{R}}^3$ 下的 Hilbert–Schmidt 范数与真空重叠行为；
  (2) 不借助一般 Shale–Stinespring 定理，直接利用 Weyl 算子 $W_j(f) = e^{i\phi_j(f)}$ 的空间平移弱极限，严格证明在无限体积 ${\mathbb{R}}^3$ 中不存在任何酉算子 $V : {\mathcal{H}}_1\to{\mathcal{H}}_2$ 同时满足 $V\phi_1(f)V^{-1} = \phi_2(f)$ 与 $V\pi_1(f)V^{-1} = \pi_2(f)$（Haag 定理雏形）。
6. **13.6** **[编程]**  编写自包含 Python（NumPy/SciPy）程序，研究长度为 $N = 2L$（取 $L = 60,\ m = 0.15$）的 Dirichlet 边界（$\phi_0 = \phi_{N+1} = 0$）一维有质量自由 Klein–Gordon 格点链 $H = \frac{1}{2}\sum_{j=1}^N \pi_j^2 + \frac{1}{2}\sum_{j=0}^N(\phi_{j+1}-\phi_j)^2 + \frac{1}{2}m^2\sum_{j=1}^N \phi_j^2$ 的基态半链约化态（子系统 $A = \{L+1,\dots,2L\}$）。
  (1) 利用纯态分块恒等式 $X_{AA}P_{AA} - \frac{1}{4}I_A = -X_{AB}P_{BA}$ 规避浮点相消误差，精确计算半链约化高斯态的前 $5$ 个单粒子纠缠能级 $\epsilon_1 < \cdots < \epsilon_5$，验证其与无限链半空间的奇数倍谱 $\epsilon_n^{(\infty)} = (2n-1)\varepsilon_0$（解析椭圆积分给出 $\varepsilon_0 = \pi K(1-k^2)/K(k^2)$，$k = 2/(2+m^2+m\sqrt{4+m^2})$）在 $10^{-5}$ 相对误差内吻合；
  (2) 直接构造距离切口呈线性斜坡的格点 Bisognano–Wichmann 模哈密顿量 $\mathcal{K}_{\mathrm{BW}} = 2\pi\sum_{j=1}^L\bigl[(j-\frac{1}{2})\frac{1}{2}(\pi_j^2+m^2\phi_j^2) + j\frac{1}{2}(\phi_{j+1}-\phi_j)^2\bigr]$（右端 $\phi_{L+1}=0$），求解其简正模频率 $\epsilon_n^{\mathrm{BW}}$ 与 $\beta=1$ 热协方差 $(X_{\mathrm{BW}}, P_{\mathrm{BW}})$，以断言验证前 $5$ 阶纠缠谱相对误差小于 $0.3\%$ 且约化关联矩阵全矩阵相对误差小于 $0.3\%$。
