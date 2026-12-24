# 第 21 章 散射理论、共振与反问题

> [!TIP] 从无穷远观测内部：时间渐近自由演化、亚纯极点与边界反演
> 第 12 章研究了自伴算子的实轴谱分解，第 18 章研究了奇性沿双特征线在相空间中的传播；本章转向分析学与数学物理交汇的**正散射、共振极点与边界反问题**三大支柱：
>
> - **短程势散射与 $S$-矩阵**：一个粒子进入局域势场 $V(x)$ 后再逃向无穷远，其长时间动力学应与自由 Schrödinger 演化 $e^{-itH_0}$ 渐近一致。M\o ller 波算子 $\Omega_\pm$ 建立起散射态与自由态的酉等价，而散射算子 $S = \Omega_+^*\Omega_-$ 及其相位移动（Birman–Krein 公式）把无穷远处的渐近偏转信息完全编码。
> - **散射共振（Resonances）**：自由预解式 $R_0(\lambda) = (-\Delta - \lambda^2)^{-1}$ 在物理上半平面 $\operatorname{Im}\lambda > 0$ 全纯，但乘以紧支截断 $\chi R_V(\lambda) \chi$ 后往往可**亚纯延拓**至非物理下半平面 $\operatorname{Im}\lambda < 0$。新暴露的复极点 $\lambda_j = \alpha_j - i\gamma_j$（$\gamma_j > 0$）称为**散射共振**——它们是衰减率由 $\gamma_j$ 决定的准稳态，替代了开放系统缺失的离散特征值。
> - **Calder\'on 导纳反问题**：在有界区域边界 $\partial\Omega$ 施加电压 $f$ 并测量电流通量 $\Lambda_\sigma f = \sigma\partial_\nu u|_{\partial\Omega}$（Dirichlet-to-Neumann 映射），能否唯一反演出内部未知电导率 $\sigma(x)$？Sylvester–Uhlmann 构造的高频**复几何光学（CGO）解**把该非线性反问题转化为 $\widehat{q}(\xi)$ 的 Fourier 反演！

## 21.1 短程势散射：波算子、渐近完备性与 $S$-矩阵

在 $L^2(\mathbb{R}^n)$ 上考察自由算子 $H_0 \coloneqq -\Delta$（定义域 $H^2(\mathbb{R}^n)$）与受实值势扰动的 Schrödinger 算子 $H \coloneqq H_0 + V$。记 $H$ 的绝对连续谱子空间为 $\mathcal{H}_{\mathrm{ac}}(H)$，对应正交投影为 $P_{\mathrm{ac}}(H)$（第 12 章谱测度分解）。

> [!NOTE] 定义 21.1（M\o ller 波算子、渐近完备性与散射算子）
> 称强极限（若对一切 $\psi \in L^2(\mathbb{R}^n)$ 存在）
>
> $$
> \Omega_\pm \coloneqq \operatorname*{s-lim}_{t \to \pm\infty} e^{itH} e^{-itH_0}
> $$
>
>   为 **M\o ller 波算子**。若 $\operatorname{Ran}\Omega_+ = \operatorname{Ran}\Omega_- = \mathcal{H}_{\mathrm{ac}}(H)$，称算子对 $(H, H_0)$ 满足**渐近完备性**（Asymptotic Completeness）；此时定义酉**散射算子** $S \coloneqq \Omega_+^* \Omega_- \in \mathcal{U}(L^2(\mathbb{R}^n))$。

由于 $e^{\pm itH}$ 与 $e^{\pm itH_0}$ 均为酉群（Stone 定理，第 12 章），若 $\Omega_\pm$ 存在，则它们自动为**部分等距**且满足**交织关系（intertwining）**：

$$
e^{isH}\Omega_\pm = \Omega_\pm e^{isH_0} \quad (\forall s \in \mathbb{R}),
  \qquad \text{故 } S H_0 = H_0 S.
$$

因此在 $H_0$ 的谱表象（球坐标 Fourier 变换 $L^2(\mathbb{R}^n) \cong \int_0^\infty L^2(\mathbb{S}^{n-1})\,\mathrm{d} E$）中，散射算子 $S$ 可直积分解为能量纤维上的酉算子族——**散射矩阵** $S(E) \in \mathcal{U}(L^2(\mathbb{S}^{n-1}))$。

> [!IMPORTANT] 定理 21.2（Cook 判准与 Kato–Birman 迹类散射定理）
> 1. **Cook 存在性判准**：设存在稠密子集 $\mathcal{D} \subset L^2(\mathbb{R}^n)$ 使对一切 $\phi \in \mathcal{D}$ 与 $|t| \ge t_0$ 有 $e^{-itH_0}\phi \in \operatorname{Dom}(V)$，且
>
> $$
> \int_{t_0}^{\infty} \|V e^{-itH_0}\phi\|_{L^2}\,\mathrm{d} t < \infty
>       \qquad \Bigl(\text{对应 } \int_{-\infty}^{-t_0} \cdots < \infty\Bigr),
> $$
>
>     则波算子 $\Omega_+$（对应 $\Omega_-$）强极限存在。特别地，对任意**短程势** $|V(x)| \le C\langle x\rangle^{-1-\varepsilon}$（$\varepsilon > 0$，或 $V \in L^p + L^\infty$ 满足远场衰减），波算子 $\Omega_\pm$ 必存在。
> 2. **Kato–Rosenblum 与 Birman–Krein 公式**：若预解式差 $(H - z)^{-1} - (H_0 - z)^{-1} \in \mathcal{S}_1(L^2)$（迹类算子，见第 12 章）于某 $z \in \mathbb{C} \setminus \mathbb{R}$（例如 $n \le 3$ 时 $V \in L^1(\mathbb{R}^n) \cap L^2(\mathbb{R}^n)$），则波算子 $\Omega_\pm$ 存在且**渐近完备**；进一步，若定义 Kre\u{\i}n 谱移函数 $\xi(\lambda) \in L^1(\mathbb{R})$ 满足迹公式 $\operatorname{tr}(f(H) - f(H_0)) = \int_\mathbb{R} f'(\lambda)\xi(\lambda)\,\mathrm{d}\lambda$（$\forall f \in C_c^\infty$），则散射矩阵满足 **Birman–Krein 行列式公式**：
>
> $$
> \det S(\lambda) = e^{-2\pi i \xi(\lambda)} \qquad (\text{a.e. } \lambda > 0).
> $$

**Cook 判准与短程势色散衰减完整证明.** (1) 记 $W(t) \coloneqq e^{itH} e^{-itH_0}$。对 $\phi \in \mathcal{D}$ 求强导数（当 $e^{-itH_0}\phi \in \operatorname{Dom}(H_0) \cap \operatorname{Dom}(V) \subset \operatorname{Dom}(H)$）：
  
$$
\frac{\mathrm{d}}{\mathrm{d} t}\bigl(W(t)\phi\bigr) = i e^{itH}(H - H_0) e^{-itH_0}\phi = i e^{itH} V e^{-itH_0}\phi.
$$

  由微积分基本定理与 $e^{itH}$ 的酉性，对任意 $t_2 > t_1 \ge t_0$：
  
$$
\|W(t_2)\phi - W(t_1)\phi\|_{L^2}
    = \left\|\int_{t_1}^{t_2} i e^{itH} V e^{-itH_0}\phi\,\mathrm{d} t\right\|_{L^2}
    \le \int_{t_1}^{t_2} \|V e^{-itH_0}\phi\|_{L^2}\,\mathrm{d} t \xrightarrow{t_1,t_2\to\infty} 0.
$$

  故 $W(t)\phi$ 在 $L^2(\mathbb{R}^n)$ 中为 Cauchy 网从而强收敛；因 $\|W(t)\| = 1$ 一致有界且 $\mathcal{D}$ 稠密，极限延拓至全空间 $L^2(\mathbb{R}^n)$。

  验证短程势条件 $|V(x)| \le C\langle x\rangle^{-1-\varepsilon}$：取稠密集合 $\mathcal{D} = \{\phi \in \mathcal{S}(\mathbb{R}^n) \mid 0 \notin \operatorname{supp}\widehat{\phi}\}$。在波包支撑环带 $0 < c_1 \le |\xi| \le c_2$ 上，由第 10 章稳相非退化估计，自由波包 $u(x, t) = e^{-itH_0}\phi(x) = \int e^{2\pi i(x\cdot\xi - 2\pi t|\xi|^2)}\widehat{\phi}(\xi)\,\mathrm{d}\xi$ 在禁区 $|x| < \pi c_1 |t|$ 内无驻相点，呈任意高阶快降 $|u(x, t)| \le C_N (|x| + |t|)^{-N}$；而在传播区 $|x| \ge \pi c_1 |t|$ 上，利用 $|V(x)| \le C\langle t\rangle^{-1-\varepsilon}$ 与酉性得
  
$$
\left(\int_{|x|\ge \pi c_1|t|} |V(x) u(x, t)|^2\,\mathrm{d} x\right)^{1/2}
    \le C\langle t\rangle^{-1-\varepsilon}\|\phi\|_{L^2}.
$$

  两区合并给出 $\|V e^{-itH_0}\phi\|_{L^2} = O(\langle t\rangle^{-1-\varepsilon}) \in L^1([1, \infty))$，故 Cook 判准立成！ $\blacksquare$

> [!WARNING] 长程 Coulomb 势下经典波算子失效
> 对于氢原子 Coulomb 势 $V(x) = -\frac{\alpha}{|x|}$（$\alpha \neq 0$），衰减指数恰为临界 $-1$（$\varepsilon = 0$）。此时自由粒子与库仑轨迹之间出现对数相位滑移 $\sim \alpha\log|t|$，普通 M\o ller 波算子 $\Omega_\pm$ **不存在**（需改用 Dollard 修正自由演化 $e^{-itH_0 - i\alpha\log|t|/\sqrt{H_0}}$）。

## 21.2 散射共振、预解式亚纯延拓与半经典无共振区

设 $V \in L^\infty_{\mathrm{comp}}(\mathbb{R}^n; \mathbb{R})$ 为紧支有界实势（支集含于 $B_R(0)$）。将谱参数写成波数平方 $\lambda^2$，在物理上半平面 $\operatorname{Im}\lambda > 0$ 内，自伴算子 $H_0 = -\Delta$ 与 $H_V = -\Delta + V$ 的预解式

$$
R_0(\lambda) \coloneqq (-\Delta - \lambda^2)^{-1}, \qquad
  R_V(\lambda) \coloneqq (-\Delta + V - \lambda^2)^{-1}
$$

均为 $\mathcal{B}(L^2(\mathbb{R}^n))$ 值的全纯函数（至多在正虚轴 $\lambda = i\kappa_j, \kappa_j > 0$ 处有有限个对应负特征值 $-\kappa_j^2$ 的单极点）。

> [!IMPORTANT] 定理 21.3（一维与奇数维自由/扰动预解式的亚纯延拓）
> 设 $n$ 为奇数且 $V \in L^\infty_{\mathrm{comp}}(\mathbb{R}^n; \mathbb{C})$（$\operatorname{supp} V \subset B_R$）。对任意紧支光滑截断 $\chi \in C_c^\infty(\mathbb{R}^n)$，截断预解式 $\chi R_V(\lambda) \chi$ 从 $\operatorname{Im}\lambda > 0$ 唯一亚纯延拓至**全复平面 $\mathbb{C}$**（映射 $L^2(\mathbb{R}^n) \to H^2(\mathbb{R}^n)$），且具有有限秩极点。这些位于 $\operatorname{Im}\lambda \le 0$ 的极点称为算子 $H_V$ 的**散射共振（resonances）**（在偶数维中因对数支点，需延拓至 $\mathbb{C} \setminus \{0\}$ 的对数覆叠面）。

**一维与三维精确自由核 + Fredholm 择一完整推导.** **第一步：自由核的显式全纯延拓。**
  对 $\operatorname{Im}\lambda > 0$，直接验证 $R_0(\lambda)$ 的卷积核（Green 函数）为：
  
$$
R_0(\lambda)(x, y) =
    \begin{cases}
      \dfrac{i}{2\lambda}\,e^{i\lambda |x - y|}, & n = 1, \\[6pt]
      \dfrac{e^{i\lambda |x - y|}}{4\pi |x - y|}, & n = 3.
    \end{cases}
$$

  在 $n = 3$ 时（任意奇数维同理可表达为 $e^{i\lambda|x-y|}$ 乘以 $|x-y|^{-1}$ 的多项式），虽然当 $\operatorname{Im}\lambda < 0$ 时 $e^{i\lambda|x-y|}$ 随 $|x - y| \to \infty$ 呈指数增长而不再是 $L^2$ 有界算子，但乘以紧支截断 $\chi \in C_c^\infty(\mathbb{R}^n)$ 后，核在 $|x-y| \le 2\operatorname{diam}(\operatorname{supp}\chi)$ 上严格受控，且关于 $\lambda$ 为**整函数**（$n=1$ 时仅在 $\lambda = 0$ 有单极点）！由 Rellich–Kondrachov 紧嵌入（第 15 章）与 Schur 检验知 $\chi R_0(\lambda)\chi : L^2 \to H^2$ 全纯，且 $V R_0(\lambda)\chi : L^2 \to L^2$ 为紧算子全纯族。

  **第二步：解析 Fredholm 定理延拓 $R_V(\lambda)$。**
  在 $\operatorname{Im}\lambda > 0$ 上，预解式恒等式给出
  
$$
(-\Delta + V - \lambda^2) R_0(\lambda) = I + V R_0(\lambda)
    \;\implies\;
    R_V(\lambda) = R_0(\lambda)\bigl(I + V R_0(\lambda)\bigr)^{-1}.
$$

  取 $\rho \in C_c^\infty(\mathbb{R}^n)$ 使 $\rho \equiv 1$ 于 $\operatorname{supp} V$ 上（故 $V\rho = V$），则有精确代数恒等式：
  
$$
\bigl(I + V R_0(\lambda)\bigr)\bigl(I - V R_0(\lambda)(1 - \rho)\bigr) = I + V R_0(\lambda)\rho.
$$

  右侧算子 $K(\lambda) \coloneqq V R_0(\lambda)\rho$ 是关于 $\lambda \in \mathbb{C}$（$n=1$ 时 $\mathbb{C} \setminus \{0\}$）全纯的**紧算子族**！当 $\operatorname{Im}\lambda \gg 1$ 充分大时，$\|V R_0(\lambda)\rho\|_{L^2\to L^2} \le \|V\|_\infty \|R_0(\lambda)\| = O((\operatorname{Im}\lambda)^{-2}) < 1$，故 $I + K(\lambda)$ 可逆。由**解析 Fredholm 定理**，$(I + V R_0(\lambda)\rho)^{-1}$ 亚纯延拓至全平面且每个极点的 Laurent 主部皆为有限秩算子；代回上式再两端乘以 $\chi$ 即得 $\chi R_V(\lambda)\chi$ 的全局亚纯延拓！ $\blacksquare$

**一维方势垒共振方程**：对于 $V(x) = V_0 \mathbf{1}_{[-L, L]}(x)$（$V_0, L > 0$），记内部波数 $q \coloneqq \sqrt{\lambda^2 - V_0}$。寻找纯外行（outgoing）解 $\psi(x) = e^{i\lambda|x|}$（$|x| > L$），按偶/奇宇称匹配 $x = L$ 处的 $\psi, \psi'$ 连续性，分别给出共振极点方程：

$$
q\sin(qL) + i\lambda\cos(qL) = 0 \;\text{（偶）}, \qquad
  q\cos(qL) - i\lambda\sin(qL) = 0 \;\text{（奇）}. \tag{21.1}
$$

这些复极点 $\lambda_j = \alpha_j - i\gamma_j$（$\gamma_j > 0$）在实轴附近表现为散射透射概率 $|T(\lambda)|^2$ 的尖锐**Breit–Wigner 共振峰**。在半经典极限 $-h^2\Delta + V$ 中（衔接第 18 章），如果经典能量面 $\{p^2 + V(x) = E\}$ 是**非俘获（non-trapping）**的（所有双特征线均逃逸至无穷远），则 Dyatlov–Zworski / Sjöstrand–Zworski 证明存在**对数乃至常数宽度的无共振带** $\operatorname{Im}\lambda > -C h\log(1/h)$（乃至 $-c$）；而当存在双曲俘获轨道（如双势阱/双障碍）时，共振宽度按轨道稳定性指数分布。

## 21.3 反问题与 Calder\'on 导纳问题：Sylvester–Uhlmann 唯一性

设 $\Omega \subset \mathbb{R}^n$（$n \ge 2$）为光滑有界域，未知正电导率 $\sigma \in C^2(\overline{\Omega})$ 满足 $0 < c_0 \le \sigma(x) \le C_0$。对任意边界电压 $f \in H^{1/2}(\partial\Omega)$，电导方程 $\operatorname{div}(\sigma\nabla u) = 0$（$u|_{\partial\Omega} = f$）存在唯一弱解 $u \in H^1(\Omega)$。定义 **Dirichlet-to-Neumann（DtN）映射**

$$
\Lambda_\sigma : H^{1/2}(\partial\Omega) \longrightarrow H^{-1/2}(\partial\Omega), \qquad
  \Lambda_\sigma f \coloneqq \left.\sigma\,\frac{\partial u}{\partial\nu}\right|_{\partial\Omega}
$$

（弱意义下 $\langle \Lambda_\sigma f, g\rangle = \int_\Omega \sigma\nabla u\cdot\nabla v\,\mathrm{d} x$，其中 $v|_{\partial\Omega} = g$）。**Calder\'on 反问题**问：映射 $\sigma \mapsto \Lambda_\sigma$ 是否单射？

通过 **Liouville 规范变换** $w \coloneqq \sigma^{1/2} u$ 与**有效势** $q \coloneqq \frac{\Delta(\sigma^{1/2})}{\sigma^{1/2}}$，原方程化为 Schrödinger 方程 $(-\Delta + q) w = 0$。进一步，只要知道边界值 $\sigma|_{\partial\Omega}$ 与 $\partial_\nu\sigma|_{\partial\Omega}$（可通过高频边界微局部符号唯一重建，Kohn–Vogelius 定理），便等价于从 Schrödinger DtN 映射 $\Lambda_q f = \partial_\nu w|_{\partial\Omega}$ 唯一反演势函数 $q$！其核心工具为**Alessandrini 积分恒等式**：对两势 $q_1, q_2$ 与任意解 $(-\Delta + q_j)w_j = 0$，分部积分立得

$$
\int_\Omega (q_1 - q_2)\,w_1 w_2\,\mathrm{d} x
  = \bigl\langle (\Lambda_{q_1} - \Lambda_{q_2}) w_1|_{\partial\Omega},\, w_2|_{\partial\Omega}\bigr\rangle_{\partial\Omega}. \tag{21.2}
$$

若 $\Lambda_{q_1} = \Lambda_{q_2}$，则 $q_1 - q_2$ 与所有满足方程的解乘积 $w_1 w_2$ 正交！

> [!IMPORTANT] 定理 21.4（Sylvester–Uhlmann 唯一性定理（$n \ge 3$））
> 设 $\Omega \subset \mathbb{R}^n$（$n \ge 3$）为有界光滑域，$\sigma_1, \sigma_2 \in C^2(\overline{\Omega})$ 严格正。若 $\Lambda_{\sigma_1} = \Lambda_{\sigma_2}$，则 $\sigma_1 \equiv \sigma_2$ 于 $\overline{\Omega}$。

**复几何光学（CGO）解构造与 Fourier 反演完整主干.** 在 $n \ge 3$ 时，给定任意目标频率 $\xi \in \mathbb{R}^n$，可挑选一对两两正交且正交于 $\xi$ 的实向量 $\eta_1, \eta_2 \in \mathbb{R}^n$，构造复波矢 $\zeta_1, \zeta_2 \in \mathbb{C}^n$：
  
$$
\zeta_1 = \frac{\xi}{2} + \left(s^2 + \frac{|\xi|^2}{4}\right)^{1/2}\eta_1 + i s \eta_2, \qquad
    \zeta_2 = \frac{\xi}{2} - \left(s^2 + \frac{|\xi|^2}{4}\right)^{1/2}\eta_1 - i s \eta_2,
$$

  其中 $|\eta_1| = |\eta_2| = 1$，$s > 0$ 为大参数。直接核查三条神奇代数关系：
  
$$
\zeta_1 \cdot \zeta_1 = 0, \qquad \zeta_2 \cdot \zeta_2 = 0, \qquad \zeta_1 + \zeta_2 = \xi!
$$

  因 $\zeta_j \cdot \zeta_j = 0$，复指数平面波 $e^{i\zeta_j\cdot x}$ 精确调和（$-\Delta e^{i\zeta_j\cdot x} = 0$）！现寻求 Schrödinger 方程 $(-\Delta + q_j)w_j = 0$ 的**复几何光学解（CGO）**：$w_j(x) = e^{i\zeta_j\cdot x}(1 + r_j(x))$，将余项 $r_j$ 满足的方程化为频域乘子：
  
$$
(-\Delta - 2i\zeta_j \cdot \nabla) r_j = -q_j(1 + r_j).
$$

  该常系数算子的 Fourier 符号为 $p_{\zeta_j}(\eta) = |\eta|^2 + 2\zeta_j\cdot\eta$（此约定下 $\partial_k \leftrightarrow i\eta_k$）。关键的**Sylvester–Uhlmann 加权 $L^2$ 估计**（对任意 $\delta \in (-1, 0)$，记 $\langle x\rangle^\delta L^2 = L^2_\delta$）证明存在逆算子 $G_{\zeta_j} : L^2_{\delta+1}(\mathbb{R}^n) \to L^2_\delta(\mathbb{R}^n)$ 满足衰减界
  
$$
\|G_{\zeta_j}\|_{L^2_{\delta+1} \to L^2_\delta} \le \frac{C}{|\zeta_j|} = O(s^{-1})!
$$

  把 $q_j$ 零延拓至全空间 $\mathbb{R}^n$（因边界处 $q_1, q_2$ 与其导数已匹配），当 $s \gg 1$ 时 Banach 压缩映射原理给出唯一小余项 $r_j = -(I + G_{\zeta_j} q_j)^{-1} G_{\zeta_j} q_j$，满足 $\|r_j\|_{L^2(\Omega)} = O(s^{-1})$。

  将 $w_1, w_2$ 代入 Alessandrini 恒等式 (21.2)（假设 $\Lambda_{q_1} = \Lambda_{q_2}$，右端为零）：
  
$$
0 = \int_\Omega (q_1 - q_2)\, e^{i(\zeta_1 + \zeta_2)\cdot x}\bigl(1 + r_1 + r_2 + r_1 r_2\bigr)\,\mathrm{d} x.
$$

  因 $\zeta_1 + \zeta_2 = \xi$，指数项中大参数 $s$ **精确抵消**！令 $s \to +\infty$，由 Cauchy–Schwarz 得余项积分 $\le \|q_1 - q_2\|_\infty(\|r_1\|_{L^2} + \|r_2\|_{L^2} + \|r_1\|_{L^2}\|r_2\|_{L^2}) = O(s^{-1}) \to 0$，于是
  
$$
\int_{\mathbb{R}^n} (q_1 - q_2)(x)\,e^{i\xi\cdot x}\,\mathrm{d} x = 0, \qquad \forall \xi \in \mathbb{R}^n.
$$

  由 Fourier 反演唯一性（第 9 章）立得 $q_1 \equiv q_2$；再对 $\sigma_1^{1/2} - \sigma_2^{1/2}$ 满足的椭圆方程 $\operatorname{div}(\sigma_1^{1/2}\sigma_2^{1/2}\nabla(\ln\sigma_1 - \ln\sigma_2)) = 0$（零 Dirichlet 边值）应用极值原理即证 $\sigma_1 \equiv \sigma_2$！ $\blacksquare$

> **注 21.5（二维 Calder\'on 问题与指数级病态性）**：二维情形中正交于 $\xi$ 的单位向量仅有一维，上述 $\zeta_1, \zeta_2$ 自由度缺失（需借助 Nachman / Astala–Päivärinta 的 $\overline{\partial}$-散射逆变换解决，直至 $L^\infty$ 唯一性）。另外，虽然映射 $\Lambda_\sigma \mapsto \sigma$ 理论单射，但高阶傅里叶模态在内部按 $R^{2m}$ 指数衰减，反演稳定性仅呈**对数连续性** $\|\sigma_1 - \sigma_2\|_\infty \le C|\log\|\Lambda_{\sigma_1} - \Lambda_{\sigma_2}\||^{-\alpha}$，故实际电阻抗成像（EIT）必须配合 Tikhonov 或全变差正则化（衔接卷十·第 9 章）。

## 21.4 数值镜像：一维散射共振极点与径向 Calder\'on 反演

——

#### 数值与代码镜像：Python / SciPy：方势垒共振极点定位与二维径向 DtN 映射反演

下方脚本演示两项散射与反问题数值实验：(A) 对一维方势垒 $V(x) = 4\mathbf{1}_{[-1, 1]}(x)$ 求解精确偶/奇共振方程 (21.1)，在下半复平面寻找前三个散射共振 $\lambda_j = \alpha_j - i\gamma_j$ 并核验透射概率 $|T(\operatorname{Re}\lambda_1)|^2$ 相对非共振能量的显著峰化；(B) 对单位圆盘上分段常电导率（$r \le R$ 取 $\sigma_0$，$r > R$ 取 $1$）计算精确 DtN 特征值 $\lambda_m(\sigma_0, R) = m\frac{(\sigma_0+1)+(\sigma_0-1)R^{2m}}{(\sigma_0+1)-(\sigma_0-1)R^{2m}}$（$m = 1,\dots,8$），通过非线性最小二乘从边界谱数据反演内部参数 $(\sigma_0, R)$。

```python
import numpy as np
from scipy import linalg, optimize

def demo_resonances(V0: float = 4.0, L: float = 1.0):
    def denom_even(k):
        q = np.sqrt(k**2 - V0 + 0j)
        return q * np.sin(q * L) + 1j * k * np.cos(q * L)

    def denom_odd(k):
        q = np.sqrt(k**2 - V0 + 0j)
        return q * np.cos(q * L) - 1j * k * np.sin(q * L)

    for label, fn, k0 in [
        ("even_1", denom_even, 2.3 - 0.3j),
        ("odd_1",  denom_odd,  3.5 - 0.6j),
        ("even_2", denom_even, 4.9 - 0.9j),
    ]:
        sol = optimize.root(
            lambda v: [fn(v[0] + 1j * v[1]).real, fn(v[0] + 1j * v[1]).imag],
            [k0.real, k0.imag],
            tol=1e-13,
        )
        k = sol.x[0] + 1j * sol.x[1]
        print(f"Resonance {label}: k={k.real:.6f}{k.imag:+.6f}j, |denom|={abs(fn(k)):.2e}")

    def trans(kr):
        q = np.sqrt(kr**2 - V0 + 0j)
        d = np.cos(2 * q * L) - 1j * (kr**2 + q**2) / (2 * kr * q) * np.sin(2 * q * L)
        return float(1.0 / abs(d) ** 2)

    print(f"|T(2.330036)|^2={trans(2.330036):.6f}, |T(1.5)|^2={trans(1.5):.6f}")

def demo_calderon():
    def dtn(s0, R, ms):
        rm = R ** (2 * ms)
        return ms * ((s0 + 1.0) + (s0 - 1.0) * rm) / ((s0 + 1.0) - (s0 - 1.0) * rm)

    ms = np.arange(1, 9, dtype=float)
    data = dtn(3.5, 0.62, ms)
    res = optimize.least_squares(
        lambda p: dtn(p[0], p[1], ms) - data,
        [1.5, 0.4],
        bounds=([0.1, 0.05], [20.0, 0.95]),
    )
    print(f"Calderon rec: sigma0={res.x[0]:.6f}, R={res.x[1]:.6f}, res={linalg.norm(res.fun):.2e}")

if __name__ == "__main__":
    demo_resonances()
    demo_calderon()
```

  **现象解读**：在实验 (A) 中，前三个方势垒散射共振精准定位于 $\lambda_1^{\mathrm{e}} = 2.330036 - 0.354772i$、$\lambda_1^{\mathrm{o}} = 3.379719 - 0.984669i$ 与 $\lambda_2^{\mathrm{e}} = 4.787533 - 1.446157i$（方程残差均 $\le 1.2\times 10^{-15}$），且最贴近实轴的共振在实部处产生高透射率 $|T(2.330036)|^2 = 0.806506$，远高于势垒下方能量处 $|T(1.5)|^2 = 0.019630$；在实验 (B) 中，即使仅使用 8 个边界角向模态，无噪声非线性最小二乘仍以残差 $1.09\times 10^{-15}$ 精确复原 $(\sigma_0, R) = (3.500000, 0.620000)$（真实工程中由于 $R^{2m}$ 随 $m$ 衰减极快，少量边界噪声即导致高模态病态放大）。

——

## 本章习题

1. **21.1** **[基础]**
    验证一维自由 Schrödinger 预解式核 $R_0(\lambda)(x, y) = \frac{i}{2\lambda}e^{i\lambda|x-y|}$（$\operatorname{Im}\lambda > 0$）满足分布方程 $(-\frac{\mathrm{d}^2}{\mathrm{d} x^2} - \lambda^2) R_0(\lambda)(x, y) = \delta(x - y)$，并验证对任意 $\chi \in C_c^\infty(\mathbb{R})$，算子 $\chi R_0(\lambda)\chi$ 在 $\lambda = 0$ 处具有单极点（求出留数算子的秩与显式表达式）。
2. **21.2** **[基础]**
    设 $\Omega = B_1(0) \subset \mathbb{R}^2$ 为单位圆盘，电导率取径向分段常数：$\sigma(r) = \sigma_0 > 0$（$0 \le r \le R$）与 $\sigma(r) = 1$（$R < r \le 1$）。对角向傅里叶模态 $f_m(\theta) = e^{im\theta}$（$m \ge 1$），解出内部调和函数 $u_m(r) e^{im\theta}$（满足 $u_m$ 与 $\sigma u_m'$ 在 $r = R$ 处连续），从而推导精确 DtN 特征值公式
    
$$
\lambda_m(\sigma_0, R) = m\,\frac{(\sigma_0 + 1) + (\sigma_0 - 1)R^{2m}}{(\sigma_0 + 1) - (\sigma_0 - 1)R^{2m}},
$$

    并说明为何当 $m \to \infty$ 时 $\lambda_m - m = O(m R^{2m})$ 揭示了 Calder\'on 反问题的指数级病态性。
3. **21.3** **[进阶]**
    考察一维单个吸引 $\delta$-势算子 $H = -\frac{\mathrm{d}^2}{\mathrm{d} x^2} - \alpha \delta(x)$（$\alpha \in \mathbb{R}\setminus\{0\}$，定义为在 $x = 0$ 处连续且满足导数跳跃 $\psi'(0^+) - \psi'(0^-) = -\alpha\psi(0)$）。利用纯外行波 ansatz $\psi(x) = e^{i\lambda|x|}$ 求出全部预解式极点 $\lambda$，并区分吸引情形（$\alpha > 0$，出现物理束缚态负特征值）与排斥情形（$\alpha < 0$，出现非物理下半平面共振）。
4. **21.4** **[进阶]**
    证明若波算子 $\Omega_\pm = \operatorname*{s-lim}_{t\to\pm\infty} e^{itH}e^{-itH_0}$ 存在，则：
    (a) $\Omega_\pm$ 皆为等距算子（$\Omega_\pm^*\Omega_\pm = I$）；
    (b) 严格满足交织关系 $e^{isH}\Omega_\pm = \Omega_\pm e^{isH_0}$（$\forall s \in \mathbb{R}$），且 $\operatorname{Ran}\Omega_\pm \subseteq \mathcal{H}_{\mathrm{ac}}(H)$（提示：$H_0 = -\Delta$ 全为绝对连续谱）；
    (c) 证明散射算子 $S = \Omega_+^*\Omega_-$ 满足 $S H_0 = H_0 S$。
5. **21.5** **[挑战]**
    （**一维双 $\delta$ 势垒的窄共振与 Breit–Wigner 宽窄律**）考察 $V(x) = \alpha(\delta(x + L) + \delta(x - L))$（$\alpha \gg 1, L > 0$）。写出偶宇称外行解在 $x = \pm L$ 处匹配的精确超越共振方程，利用大参数 $\alpha \to +\infty$ 渐近展开求出贴近硬壁特征值 $\lambda_n^{(0)} = \frac{(n - 1/2)\pi}{L}$ 的复共振位置 $\lambda_n = \lambda_n^{(0)} + O(\alpha^{-1}) - i\gamma_n$，证明虚部共振宽度满足 $\gamma_n \sim c_n \alpha^{-2}$ 的反平方窄化规律。
6. **21.6** **[编程]**
    编写自包含 Python（NumPy / SciPy）脚本完成：(a) 对一维方势垒 $V(x) = 4\mathbf{1}_{[-1, 1]}(x)$ 画出实能轴 $k \in [0.2, 6.0]$ 上的透射曲线 $|T(k)|^2$，定位所有极大值点并与本章求得的共振极点实部 $\operatorname{Re}\lambda_j$ 对比；(b) 对实验 (B) 中的径向 Calder\'on 数据 $\lambda_m(3.5, 0.62)$（$m = 1, \dots, 8$）叠加相对高斯噪声 $\varepsilon = 10^{-3}, 10^{-2}$，统计 100 次蒙特卡洛反演下 $(\hat{\sigma}_0, \hat{R})$ 的标准差并比较不加正则化与微弱 Tikhonov 正则化的稳定性差异。
