# 第 19 章 LWE、后量子密码与全同态加密

> [!TIP] 微小噪声引发的计算相变与同态计算
> 欧氏格、Minkowski 凸体定理、Babai 最近平面法与 LLL 格基约简已归入卷六·第 6 章。本章在此几何地基上建立对偶格高斯平滑理论、带误差学习（LWE / Ring-LWE）、Regev 公钥加密以及 GSW 全同态加密（FHE），并鸟瞰后量子密码四大技术路线与 ABE/FE/iO 高级原语。

## 19.1 对偶格、高斯平滑参数与 LWE / Ring-LWE

虽然 LLL 能以 $2^{(n-1)/2}$ 近似因子破解低维或极端结构化格，但在数百维一般格上寻找多项式近似因子 $\gamma=\operatorname{poly}(n)$ 的短向量仍被广泛认为对经典与量子计算机均是指数困难。连接最坏格难题与现代后量子密码的桥梁是对偶格高斯平滑理论与带误差学习问题。

> [!NOTE] 定义 19.1（对偶格与高斯平滑参数）
> 对满秩格 $\Lambda = \mathcal{L}(B)\subset{\mathbb{R}}^n$，定义其**对偶格**（dual lattice）为
>
> $$
> \Lambda^* \coloneqq \bigl\{y\in{\mathbb{R}}^n : \langle y, x\rangle\in{\mathbb{Z}},\ \forall x\in\Lambda\bigr\} = \mathcal{L}(B^{-\top}),
> $$
>
> 满足 $(\Lambda^*)^*=\Lambda$ 与 $\det(\Lambda^*)=\det(\Lambda)^{-1}$。对尺度 $s>0$，定义高斯函数 $\rho_s(x)\coloneqq\exp(-\pi\|x\|_2^2/s^2)$ 及可数集合之和 $\rho_s(A)\coloneqq\sum_{x\in A}\rho_s(x)$。给定容差 $\varepsilon>0$，定义格 $\Lambda$ 的**高斯平滑参数**为
>
> $$
> \eta_\varepsilon(\Lambda) \coloneqq \min\bigl\{s > 0 : \rho_{1/s}(\Lambda^*\setminus\{0\}) \le \varepsilon\bigr\}.
> $$

平滑参数的深刻几何意义源自 Poisson 求和公式。下面的命题说明：一旦高斯宽度跨越 $\eta_\varepsilon(\Lambda)$，离散格上任意陪集的高斯总质量便几乎与位移 $c$ 无关。

> [!IMPORTANT] 命题 19.2（平滑参数下的陪集高斯平坦性）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$\varepsilon\in(0,1)$，$s\ge \eta_\varepsilon(\Lambda)$。则对任意平移中心 $c\in{\mathbb{R}}^n$，陪集高斯质量 $\rho_s(c+\Lambda)\coloneqq\sum_{x\in c+\Lambda}\rho_s(x)$ 满足
>
> $$
> \frac{s^n}{\det(\Lambda)}(1-\varepsilon)
>   \le \rho_s(c+\Lambda)
>   \le \frac{s^n}{\det(\Lambda)}(1+\varepsilon). \tag{19.1}
> $$
>
> 因而从连续高斯 $D_s$ 采样并模 $\Lambda$ 归约到基本域 $\mathcal{P}(B)$ 时，所得分布与 $\mathcal{P}(B)$ 上均匀分布的统计距离至多为 $\varepsilon/2$。

**证明.** 对平移高斯函数 $f(x)\coloneqq\rho_s(x+c)=\exp(-\pi\|x+c\|_2^2/s^2)$，其 Fourier 变换为 $\widehat{f}(y)=s^n e^{2\pi i\langle c, y\rangle}\rho_{1/s}(y)$。在满秩格 $\Lambda$ 与对偶格 $\Lambda^*$ 上应用 Poisson 求和公式 $\sum_{x\in\Lambda} f(x) = \det(\Lambda)^{-1}\sum_{y\in\Lambda^*}\widehat{f}(y)$，将 $y=0$ 项（贡献 $1$）分离出来得

$$
\rho_s(c+\Lambda)
  = \frac{s^n}{\det(\Lambda)}\Bigl(1 + \sum_{y\in\Lambda^*\setminus\{0\}} e^{2\pi i\langle c, y\rangle}\rho_{1/s}(y)\Bigr).
$$

由三角不等式与 $s\ge\eta_\varepsilon(\Lambda)$ 的定义，余项绝对值至多为 $\sum_{y\in\Lambda^*\setminus\{0\}}\rho_{1/s}(y)=\rho_{1/s}(\Lambda^*\setminus\{0\})\le \varepsilon$，立得 (19.1)。进一步，模 $\Lambda$ 归约后的概率密度恰为 $p(c)=\rho_s(c+\Lambda)/s^n$，它与均匀密度 $\det(\Lambda)^{-1}$ 的逐点相对偏差不超过 $\varepsilon$，积分即得总变差（统计距离）$\frac12\int_{\mathcal{P}(B)}|p(c)-\det(\Lambda)^{-1}|\,\mathrm{d} c\le \varepsilon/2$。经典几何界同时给出 $\eta_{2^{-n}}(\Lambda)\le \sqrt{n}/\lambda_1(\Lambda^*)$。 $\blacksquare$

> [!NOTE] 定义 19.3（带误差学习（LWE）与 Ring-LWE 问题）
> 固定维度 $n$、模数 $q\ge 2$ 及 ${\mathbb{Z}}$ 上的小误差分布 $\chi$（如离散高斯分布 $D_{{\mathbb{Z}},\alpha q}$）。固定秘密 $s\in{\mathbb{Z}}_q^n$，定义 **LWE 分布** $A_{s,\chi}$：均匀随机抽 $a\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$，独立抽 $e\leftarrow\chi$，输出样本 $(a,\, b \coloneqq \langle a, s\rangle + e\bmod q)\in{\mathbb{Z}}_q^n\times{\mathbb{Z}}_q$。
>
> 1. **搜索 LWE**（Search-LWE）：给定多项式个来自 $A_{s,\chi}$ 的独立样本，求秘密 $s$。
> 2. **判别 LWE**（Decision-LWE）：这是一个**判别问题**——区分给定的样本流来自 $A_{s,\chi}$（$s\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$）还是来自 ${\mathbb{Z}}_q^n\times{\mathbb{Z}}_q$ 上的真正均匀分布。
> 3. **环 LWE**（Ring-LWE）：在分圆商环 $R_q \coloneqq {\mathbb{Z}}_q[X]/(X^n+1)$（$n=2^k$）上取 $s\in R_q$，样本为 $(a, a\cdot s + e)\in R_q\times R_q$。借第 16 章负包裹 NTT，单次环乘仅需 $O(n\log n)$ 运算并将公钥尺寸缩小 $n$ 倍，但其等价线性矩阵具有反循环相关性，安全性依托理想格上的结构化难题。

LWE 之所以成为后量子密码标准（如 ML-KEM 与 ML-DSA）的基石，源于其罕见的**最坏情形到平均情形归约**：当高斯误差率 $\alpha q \ge 2\sqrt{n}$ 时，存在从高维格最坏情形问题 $\mathrm{GapSVP}_{\tilde{O}(n/\alpha)}$ 与 $\mathrm{SIVP}_{\tilde{O}(n/\alpha)}$ 到平均情形 $\mathrm{LWE}_{n,q,\chi}$ 的**Regev 量子归约**（通过维护对偶格 $\Lambda$ 上不断缩小的离散高斯样本，每轮把 LWE 求解器转化为对偶格 $\Lambda^*$ 的有界距离译码器，再用量子 Fourier 变换将叠加态样本尺度从 $r$ 压至 $r/2$，借平滑参数保证分布近乎理想）；当模数 $q$ 取较大值时，还存在纯经典的归约消除量子步骤。

> [!IMPORTANT] 引理 19.4（Banaszczyk 高斯尾界与平滑参数上界）
> 设 $\Lambda\subset{\mathbb{R}}^n$ 为满秩格，$s > 0$。则对任意常数 $c \ge \frac{1}{\sqrt{2\pi}}$，落在半径 $c\sqrt{n}\,s$ 闭球之外的离散高斯质量满足指数衰减尾界
>
> $$
> \rho_s\bigl(\Lambda \setminus B(0, c\sqrt{n}\,s)\bigr)
>   < \Bigl(c\sqrt{2\pi e}\,e^{-\pi c^2}\Bigr)^n \rho_s(\Lambda).
> $$
>
> 由此推得平滑参数的经典几何上界：对任意 $\varepsilon \in (0, 1)$，只要 $s \ge \frac{\sqrt{n}}{\lambda_1(\Lambda^*)}\cdot\sqrt{\frac{\ln(2n(1+1/\varepsilon))}{\pi}}$（特别地，取 $\varepsilon = 2^{-n}$ 时有 $\eta_{2^{-n}}(\Lambda) \le \sqrt{n}/\lambda_1(\Lambda^*)$，亦可在 Banaszczyk 界下取 $c = \frac{1}{\sqrt{2\pi}}$ 之外的更大常数），均有 $\rho_{1/s}(\Lambda^*\setminus\{0\}) \le \varepsilon$。

**证明要点.** 将 $\rho_{1/s}$ 代入尾界并取半径 $r = \lambda_1(\Lambda^*)$（从而 $\Lambda^*\setminus\{0\}$ 全部落于开球 $B(0, r)$ 之外）。取 $s \ge \sqrt{n}/\lambda_1(\Lambda^*)$ 使 $r = c\sqrt{n}/s$ 满足 $c \ge 1$，并注意 $\rho_{1/s}(\Lambda^*) = 1 + \rho_{1/s}(\Lambda^*\setminus\{0\})$；当 $(c\sqrt{2\pi e}\,e^{-\pi c^2})^n \le \frac{\varepsilon}{1+\varepsilon}$ 时（如 $c=1$ 处 $\sqrt{2\pi e}\,e^{-\pi} \approx 0.179 < 1/2$，故 $c=1$ 直接给出 $\eta_{2^{-n}}(\Lambda) \le \sqrt{n}/\lambda_1(\Lambda^*)$），整理即得 $\rho_{1/s}(\Lambda^*\setminus\{0\}) \le \varepsilon$。 $\blacksquare$

## 19.2 Regev 公钥加密与 GSW 全同态加密

基于判别 LWE，构造 IND-CPA 安全公钥加密极其简洁，且解密正确性与语义安全均可完全严格证明。

> [!IMPORTANT] 定理 19.5（Regev LWE 公钥加密的噪声界与 IND-CPA 归约）
> 选定参数 $(n, q, m, \chi)$，满足 $m \ge (n+1)\log_2 q + 2\lambda$。体制如下：
>
> - **密钥生成**：抽取秘密 $s\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^n$，采样 $m$ 个 LWE 样本拼成公钥矩阵 $A \coloneqq \binom{\bar{A}}{b^\top}\in{\mathbb{Z}}_q^{(n+1)\times m}$，其中 $b^\top = s^\top\bar{A} + e^\top\pmod q$（记 $t \coloneqq (-s^\top, 1)^\top\in{\mathbb{Z}}_q^{n+1}$，则 $t^\top A = e^\top\pmod q$）。
> - **加密比特 $\mu\in\{0,1\}$**：均匀抽取二元向量 $x\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^m$，输出密文 $c \coloneqq A x + \bigl(0,\dots,0,\mu\lfloor q/2\rfloor\bigr)^\top\in{\mathbb{Z}}_q^{n+1}$。
> - **解密**：计算 $v \coloneqq t^\top c \bmod q$；若 $v$ 到 $0$ 的模 $q$ 圆周距离 $\|v\|_q \coloneqq \min_{k\in{\mathbb{Z}}}|v-kq| < q/4$ 则输出 $0$，否则输出 $1$。
>
> 则：(1) 只要累积噪声满足 $|\langle e, x\rangle| < \lfloor q/2\rfloor / 2$（偶 $q$ 即 $|\langle e, x\rangle| < q/4$），解密 $100\%$ 正确；(2) 若判别 $\mathrm{LWE}_{n,q,\chi,m}$ 困难，则该方案满足 IND-CPA 安全性。

**证明.** (1) **正确性与噪声界**：直接展开解密内积：

$$
t^\top c \equiv t^\top A x + \mu\lfloor q/2\rfloor
  \equiv \langle e, x\rangle + \mu\lfloor q/2\rfloor \pmod q.
$$

当 $\mu=0$ 时，因 $|\langle e, x\rangle|<\lfloor q/2\rfloor/2\le q/4$，圆周距离 $\|v\|_q = |\langle e, x\rangle| < q/4$，正确输出 $0$；当 $\mu=1$ 时，由圆周三角不等式得整数 $\|v\|_q \ge \|\lfloor q/2\rfloor\|_q - |\langle e,x\rangle| = \lfloor q/2\rfloor - |\langle e,x\rangle| > \lfloor q/2\rfloor/2$，从而必有 $\|v\|_q \ge \lfloor\lfloor q/2\rfloor/2\rfloor + 1 = \lfloor q/4\rfloor + 1 > q/4$，正确输出 $1$。

(2) **IND-CPA 两步混合归约**：只需证明 $(A, \mathrm{Enc}_A(0))$ 与 $(A, \mathrm{Enc}_A(1))$ 计算不可区分（公钥方案中敌手可自行生成加密，语义安全等价于 IND-CPA）。

- **混合 $H_0 \to H_1$（替换公钥为均匀随机矩阵）**：将真实 LWE 公钥 $A=\binom{\bar{A}}{s^\top\bar{A}+e^\top}$ 替换为均匀随机矩阵 $A^*\stackrel{@@DOLLAR@@}{\leftarrow}{\mathbb{Z}}_q^{(n+1)\times m}$。任何以不可忽略优势区分 $H_0$ 与 $H_1$ 的敌手直接构成判别 $\mathrm{LWE}_{n,q,\chi,m}$ 的区分器。
- **混合 $H_1$ 的统计隐藏（剩余哈希引理）**：在 $H_1$ 中，$A^*$ 均匀随机于 ${\mathbb{Z}}_q^{(n+1)\times m}$，而 $x\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^m$ 具有 $m$ 比特最小熵。映射族 $\{x\mapsto A^* x\bmod q\}$ 是 ${\mathbb{Z}}_q^{n+1}$ 上的通用哈希族；因 $2^m \ge q^{n+1}\cdot 2^{2\lambda}$，由剩余哈希引理（Leftover Hash Lemma），联合分布 $(A^*, A^* x\bmod q)$ 与 ${\mathbb{Z}}_q^{(n+1)\times m}\times{\mathbb{Z}}_q^{n+1}$ 上的真均匀分布 $(A^*, u)$ 的统计距离至多 $\frac{1}{2}\sqrt{q^{n+1}/2^m} \le 2^{-\lambda-1}$。在真均匀向量 $u$ 上加常数偏置 $(0,\dots,\mu\lfloor q/2\rfloor)^\top$ 分布完全不变，故无论 $\mu=0$ 或 $1$，挑战密文均与均匀分布统计不可区分。

联立两步即证方案 IND-CPA 安全。 $\blacksquare$

观察 Regev 密文：$c_1+c_2$ 的噪声仅线性相加 $e_1+e_2$，天然支持**同态加法**。但在 BGV/BFV 等第二代方案中，直接把密文视作关于 $s$ 的一次多项式相乘，既导致噪声呈乘积级增长（$d$ 层乘法最坏达 $B^{2^d}$），又把秘密向量维度从 $s$ 膨胀至 $s\otimes s$，必须引入密钥切换（重线性化）与模数切换。第三代 **GSW 全同态加密**借助二进制小工具矩阵，把明文编码为密文矩阵的近似特征值，同时消除了密钥膨胀与对称噪声增长。

> [!IMPORTANT] 定理 19.6（GSW 矩阵同态加密与不对称乘法噪声界）
> 令 $\ell \coloneqq \lceil\log_2 q\rceil$，$N \coloneqq (n+1)\ell$。定义**二进制小工具矩阵** $G \coloneqq I_{n+1}\otimes (1, 2, 4, \dots, 2^{\ell-1})\in{\mathbb{Z}}_q^{(n+1)\times N}$，以及确定性比特分解逆算子 $G^{-1}:{\mathbb{Z}}_q^{(n+1)\times N}\to\{0,1\}^{N\times N}$，其将矩阵每个元素展成 $\ell$ 位二进制列向量，恒满足 $G\cdot G^{-1}(M) \equiv M\pmod q$。设秘密向量 $t=(-s^\top, 1)^\top$ 与公钥矩阵 $\bar{A}\in{\mathbb{Z}}_q^{(n+1)\times m}$ 满足 $t^\top\bar{A} = e_0^\top\pmod q$。加密比特 $\mu\in\{0,1\}$ 时，随机抽 $R\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^{m\times N}$，输出密文矩阵
>
> $$
> C \coloneqq \mu G + \bar{A} R \pmod q \in {\mathbb{Z}}_q^{(n+1)\times N},
> $$
>
> 其满足近似左特征方程 $t^\top C \equiv \mu\, t^\top G + e_C^\top \pmod q$（其中初始噪声 $e_C^\top \coloneqq e_0^\top R$）。对两份密文 $C_1, C_2$（对应明文 $\mu_1,\mu_2\in\{0,1\}$ 与噪声 $e_1, e_2$），定义同态加法 $C_+ \coloneqq C_1+C_2\pmod q$、同态乘法 $C_\times \coloneqq C_1\cdot G^{-1}(C_2)\pmod q$ 及同态 $\mathrm{NAND}$ 门 $C_{\mathrm{NAND}} \coloneqq G - C_1\cdot G^{-1}(C_2)\pmod q$。则：
>
> 1. $C_+$ 加密 $\mu_1+\mu_2$，噪声 $e_+ = e_1+e_2$；$C_\times$ 加密 $\mu_1\mu_2$，噪声满足
>
> $$
> e_\times^\top = \mu_1 e_2^\top + e_1^\top G^{-1}(C_2),
>     \qquad
>     \|e_\times\|_\infty \le |\mu_1|\,\|e_2\|_\infty + N\,\|e_1\|_\infty. \tag{19.2}
> $$
> 2. 沿右结合链 $C^{(d)} \coloneqq C_{\mathrm{fresh},d}\cdot G^{-1}(C^{(d-1)})$ 连续执行 $d$ 次二元比特乘法，噪声增长仅随深度*线性累加*：$\|e^{(d)}\|_\infty \le (d N + 1) B_{\mathrm{fresh}}$（其中 $B_{\mathrm{fresh}}$ 为新鲜密文噪声上界），从而避免 $B^{2^d}$ 双指数增长。

**证明.** (1) 加法显然：$t^\top(C_1+C_2) = (\mu_1+\mu_2)t^\top G + (e_1+e_2)^\top$。对乘法，利用 $G\cdot G^{-1}(C_2)\equiv C_2\pmod q$ 精确展开：

$$
\begin{aligned}
t^\top C_\times
  &\equiv (t^\top C_1)\, G^{-1}(C_2)
   = \bigl(\mu_1 t^\top G + e_1^\top\bigr)\, G^{-1}(C_2) \\
  &\equiv \mu_1 t^\top C_2 + e_1^\top G^{-1}(C_2) \\
  &\equiv \mu_1\bigl(\mu_2 t^\top G + e_2^\top\bigr) + e_1^\top G^{-1}(C_2) \\
  &= \mu_1\mu_2\, t^\top G + \bigl(\mu_1 e_2^\top + e_1^\top G^{-1}(C_2)\bigr) \pmod q.
\end{aligned}
$$

由于 $G^{-1}(C_2)\in\{0,1\}^{N\times N}$ 每个矩阵元皆为 $0$ 或 $1$，其任意一列与 $e_1^\top$ 的内积绝对值至多 $N\|e_1\|_\infty$。结合三角不等式立得 (19.2)。对于 $\mathrm{NAND}$ 门，$t^\top(G-C_\times) \equiv (1-\mu_1\mu_2)t^\top G - e_\times^\top\pmod q$，噪声范数界与 $C_\times$ 完全相同。解密时取 $C$ 末块中对应 $2^k$（$k\coloneqq\lfloor\log_2 q\rfloor-1$，故 $0\le k\le \ell-1$ 且 $q/4<2^k\le q/2$；当 $q=2^\ell$ 时即末列 $2^{\ell-1}=q/2$）的那一列 $c^*$，因 $t_{n+1}=1$ 有 $t^\top c^*\equiv \mu\cdot 2^k + (e_C)_*\pmod q$，且 $\|2^k\|_q=2^k$；只要 $\|e_C\|_\infty < 2^{k-1}$（当 $q=2^\ell$ 时即 $\|e_C\|_\infty<q/4$），由圆周三角不等式比较圆周距离 $\|t^\top c^*\|_q$ 与 $2^{k-1}$ 即可精确读出 $\mu$。

(2) 在右结合乘法链中，每次放在左操作数位置的均为新鲜密文 $C_{\mathrm{fresh},j}$（$\mu_j\in\{0,1\}$ 且 $\|e_{\mathrm{fresh},j}\|_\infty\le B_{\mathrm{fresh}}$），因此由 (19.2) 得递推

$$
\|e^{(j)}\|_\infty \le |\mu_j|\,\|e^{(j-1)}\|_\infty + N B_{\mathrm{fresh}}
  \le \|e^{(j-1)}\|_\infty + N B_{\mathrm{fresh}},
$$

归纳即得 $\|e^{(d)}\|_\infty \le (d N + 1) B_{\mathrm{fresh}}$。 $\blacksquare$

若待求值电路深度超过预设的分层噪声预算，则需借助 Gentry **自举技术**（bootstrapping）：在公钥中额外附上私钥比特的加密副本（循环安全假设），每当密文噪声逼近 $q/4$ 之前，在密文域内同态执行该方案自身的**解密电路**（例如把浅层解密电路由 Barrington 定理译为多项式长度置换矩阵右结合连乘，利用定理 19.6(2) 仅耗多项式噪声），即可将老密文刷新为保持同一明文、噪声重回初始小界的新鲜密文，实现无界深度全同态计算。



**表 19.1：主流格密码与全同态加密范式对照**



| 方案 | 代数载体 | 乘法噪声增长 | 密钥膨胀 |
| --- | --- | --- | --- |
| Regev LWE | ${\mathbb{Z}}_q^{n+1}$ | 仅支持加法 | 无 |
| BGV / BFV | $R_q={\mathbb{Z}}_q[X]/(X^n+1)$ | 乘积（需模切换） | 需重线性化 |
| GSW FHE | ${\mathbb{Z}}_q^{(n+1)\times N}$ 小工具 | 不对称准线性 | 无（特征值） |

> [!IMPORTANT] 引理 19.7（模数切换的噪声等比缩放）
> 设 $q > p \ge 2$，秘密向量 $s\in{\mathbb{Z}}^n$ 满足 $\|s\|_1 \le B_s$。给定满足 $\langle c, s\rangle \equiv m + e\pmod q$ 的整数密文 $c\in{\mathbb{Z}}_q^{n+1}$，置 $c' \coloneqq \lfloor \frac{p}{q} c \rceil \in {\mathbb{Z}}_p^{n+1}$（逐分量四舍五入至最近整数，若需保留明文奇偶模 $2$ 则取同余类内最近整数）。则舍入误差 $\delta \coloneqq c' - \frac{p}{q} c$ 满足 $\|\delta\|_\infty \le 1/2$（保奇偶时 $\le 1$），从而新密文噪声满足
>
> $$
> \bigl|\langle c', s\rangle \bmod p - \tfrac{p}{q}(m + e)\bigr| \le \tfrac{1}{2}\|s\|_1.
> $$
>
> 只要新模数 $p$ 满足 $\frac{p}{q}|e| + \frac{1}{2}\|s\|_1 < p/4$（即把绝对噪声界从 $q$ 尺度等比压缩至 $p$ 尺度而相对信噪比几乎保持），即可在无需秘密密钥的情况下完成模数压缩。

**证明.** 由定义 $c' = \frac{p}{q} c + \delta$（$\|\delta\|_\infty \le 1/2$），两端与 $s$ 作内积得 $\langle c', s\rangle = \frac{p}{q}\langle c, s\rangle + \langle \delta, s\rangle$。因为 $\langle c, s\rangle = kq + m + e$ 对某整数 $k$ 成立，故 $\langle c', s\rangle = kp + \frac{p}{q}(m+e) + \langle\delta, s\rangle$。模 $p$ 约简精确消去 $kp$，而 Hölder 不等式给出 $|\langle \delta, s\rangle| \le \|\delta\|_\infty \|s\|_1 \le \frac{1}{2}\|s\|_1$，即证结论。 $\blacksquare$

## 19.3 后量子密码版图与高级密码原语前沿

欧氏格（LWE / Module-LWE）虽已成为后量子密钥封装（ML-KEM）与数字签名（ML-DSA）的主力基石，但为防范单一数学结构出现意外算法突破，后量子密码学在格之外同时发展了三条相互独立的数学路线，构筑了多元化抗量子安全版图。

> [!IMPORTANT] 命题 19.8（格之外的后量子密码三大技术路线）
> 1. **基于编码的密码（McEliece 与二元 Goppa 码）**：安全性依托一般随机二元线性码的**伴随式译码问题**（Syndrome Decoding，已知 $\mathsf{NP}$-完全，衔接第 17 章）。Classic McEliece 体制的私钥包含一个可高效纠正 $t$ 个错误的不可约二元 Goppa 码生成矩阵 $G\in\mathbb{F}_2^{k\times n}$、随机可逆矩阵 $S\in\mathrm{GL}_k(\mathbb{F}_2)$ 与随机 $n\times n$ 置换矩阵 $P$；公钥为隐藏代数结构的伪装矩阵 $G_{\mathrm{pub}}\coloneqq SGP$。加密明文 $m\in\mathbb{F}_2^k$ 时，随机采样 Hamming 重量恰为 $t$ 的错误向量 $e\in\mathbb{F}_2^n$，输出密文 $c \coloneqq m G_{\mathrm{pub}} \oplus e$。解密时先右乘 $P^{-1}$ 得
>
> $$
> c P^{-1} = (m S) G \oplus e P^{-1}.
> $$
>
>   因置换保持重量 $\mathrm{wt}(e P^{-1})=t$，调用 Goppa 代数译码器唯一还原 $mS$，再右乘 $S^{-1}$ 恢复 $m$。该体制加解密极快且历经长期密码分析高度稳健，主要代价是公钥矩阵尺寸达数百千字节量级。
> 2. **基于哈希的签名（Lamport、Merkle 树与 SPHINCS+）**：完全不依赖格、编码或数论代数假设，仅建立在抗碰撞/抗原像哈希函数（第 18 章最小对称原语）之上，因而具备极强抗量子保守安全性：
>
> - *Lamport 一次性签名（OTS）*：对 $b$ 位消息摘要，私钥为 $2b$ 个独立随机串 $(x_{i,0}, x_{i,1})$，公钥为哈希像 $(y_{i,0}, y_{i,1})\coloneqq(H(x_{i,0}), H(x_{i,1}))$；签名位串 $m=(m_1,\dots,m_b)$ 时揭露半数原像 $(x_{1,m_1},\dots,x_{b,m_b})$，验证者逐位比对哈希值。单向性直接保证单次使用不可伪造（Winternitz OTS 进一步以长度 $w$ 的哈希链显著缩短签名）。
> - *Merkle 认证树*：把 $2^h$ 个独立 OTS 公钥作为叶节点构建深度 $h$ 的二叉树哈希，以单一根哈希作为长期公钥；每次签名附带所用 OTS 公钥与长 $h$ 的兄弟哈希认证路径，但须严格维护叶索引状态以防重用。
> - *无状态超树（SPHINCS+ / SLH-DSA）*：将多层 Merkle 树嵌套为总叶数逾 $2^{60}$ 的虚拟超树，并在最底层配备少量次签名（FORS）；每次签名由消息与私钥经伪随机函数确定性选出一片随机叶，碰撞概率可忽略，从而彻底摆脱状态同步隐患并成为标准化后量子无状态哈希签名方案。
> 3. **基于同源的密码概览**（Isogeny-based Cryptography）：依托有限域 $\mathbb{F}_{p^2}$ 上**超奇异椭圆曲线**（衔卷六·第 3 章）之间低次有理同态——**同源映射**（isogeny）——所构成的 Ramanujan 扩图（第 6 章）上的寻路困难性。同源体制以极短密钥与密文尺寸著称；早期在协议中公开特定挠点像的密钥交换方案（SIDH / SIKE）已于 2022 年被 Castryck–Decru 等人借助高维阿贝尔簇中的 Kani 定理在经典多项式时间内攻破，当代研究遂转向不泄露挠点辅助信息的无挠点协议（例如利用四元数代数理想与 Deuring 对应构造的极短签名方案 SQIsign）。



**表 19.2：后量子密码四大技术路线核心特征对照**



| 路线 | 核心困难问题 | 尺寸特征 | 代表方案 |
| --- | --- | --- | --- |
| 格密码 | LWE / Module-SVP | 均衡紧凑 | ML-KEM, ML-DSA |
| 编码密码 | 随机线性码译码 | 公钥大/密文极短 | Classic McEliece |
| 哈希签名 | 哈希原像/抗碰撞 | 公钥极短/签名较大 | SPHINCS+ |
| 同源密码 | 超奇异同源寻路 | 密钥与签名极短 | SQIsign |

在全同态加密实现“密文域任意计算”之后，当代密码学进一步向“细粒度访问控制与受控函数求值”拓展，构成了如下三级高级密码原语阶梯。

> [!NOTE] 定义 19.9（高级密码原语前沿：ABE、FE 与不可区分混淆（iO））
> 1. **基于属性的加密**（Attribute-Based Encryption, ABE）：在公钥加密基础上引入属性向量 $x$ 与布尔策略电路 $f$。密文 $c\gets\mathrm{Enc}(x, m)$ 绑定属性 $x$，主密钥持有者为不同用户按策略签发函数私钥 $sk_f$；用户能由 $sk_f$ 解密出明文 $m$ 当且仅当 $f(x)=1$，且满足**抗合谋性**（若干各自满足 $f_i(x)=0$ 的用户即便合并全部私钥也无法获得关于 $m$ 的任何信息）。结合格陷门抽样与类似定理 19.6 的同态矩阵求值，已在标准 LWE 假设下构造出支持任意多项式深度电路的 ABE。
> 2. **函数加密**（Functional Encryption, FE）：进一步泛化 ABE——持有函数私钥 $sk_f$ 的用户对密文 $c\gets\mathrm{Enc}(x)$ 执行解密后，精确且*仅*习得函数值 $f(x)$，而不泄露关于加密输入 $x$ 的其余任何信息（ABE 即条件输出函数 $f_{\mathrm{ABE}}(x,m)=m\cdot\mathbf{1}_{P(x)=1}$ 的特例）。紧致（succinct）多密钥函数加密已足以构造强大的程序混淆原语。
> 3. **不可区分混淆**（Indistinguishability Obfuscation, iO）：称概率多项式时间编译器 $\mathcal{O}$ 为不可区分混淆器，若对任意布尔电路 $C$，输出电路 $\mathcal{O}(C)$ 保持功能等价（$\forall x,\ \mathcal{O}(C)(x)=C(x)$）且规模多项式受控，同时对任意两个规模相同且*在全部输入上功能完全等价*的电路 $C_0, C_1$，混淆分布 $\mathcal{O}(C_0)$ 与 $\mathcal{O}(C_1)$ 计算不可区分。尽管更强的“虚拟黑盒混淆”（VBB）已被证明对一般电路不可能存在，iO 却被证实是功能完备的密码学枢纽原语（可系统导出公钥加密、函数加密、非交互零知识乃至复杂性类 $\mathsf{PPAD}$ 困难性）。Jain–Lin–Sahai 首次基于四项成熟标准假设（含 LWE、双线性配对与低次伪随机生成器）给出了 iO 的可证明构造；如何在纯后量子格假设下（摆脱配对）构造高效 iO 仍是当代密码学的核心前沿问题。

#### 例 19.10（噪声越过 $q/4$ 分界线的解密失败反例）

1. **圆周舍入越界**：取 $q=64$，两编码中心为 $0$ 与 $32$，安全界为 $q/4=16$。若连续将 $8$ 份均加密 $0$、单份噪声为 $+2$ 的密文相加，总噪声恰达 $16$，落在 $0$ 与 $32$ 的正中分界线上；再加第 $9$ 份（噪声 $18$）时，到 $32$ 的圆周距离仅为 $14 < 18$，解密器立即把明文 $0$ 误判为 $1$。
2. **二次乘积越界**：考虑奇模数 $q=257$ 的奇偶编码模型 $c(s)\equiv m+2e\pmod{257}$（取居中代表元于 $[-128,128]$ 内按奇偶读出 $m$）。两密文 $c_1(s)=5=1+2\cdot 2$ 与 $c_2(s)=-3=1+2(-2)$ 均加密 $1$；相乘得 $-15$（奇数，仍正确给出 $1\cdot 1=1$）；若再平方一次，真实整数为 $(-15)^2=225$，越过半模 $128$ 经模 $257$ 居中折回为 $225-257=-32$——减去奇数 $257$ 会直接翻转奇偶性，解密出错误的 $0$，此后即使刷新噪声也已无法挽回。

> [!WARNING] 格算法与同态加密的三类典型陷阱
> 1. **混淆实可逆与幺模整可逆**：对基矩阵右乘行列式为 $2$ 的整矩阵（如将某列乘 $2$）虽不改变实张成空间 ${\mathbb{R}}^n$，却使基本体积翻倍并丢失原格一半陪集；一切格基变换必须严格限于 $\mathrm{GL}_n({\mathbb{Z}})$。
> 2. **忽视模 $q$ 圆周拓扑与噪声边界**：在模 $q=64$ 下收到 $61$ 时，普通整数距离 $|61-0|=61$ 极大，但圆周距离 $\|61\|_{64}=3$ 极小，解密必须采用圆周距离；此外，自举刷新只能在当前密文尚未越过 $q/4$ 边界前执行，已经越界的密文自举后只会保留翻转后的错误比特。
> 3. **将 Ring-LWE 直接等同于标准 LWE**：尽管 Ring-LWE 可借负包裹 NTT 加速，其展开矩阵的行间存在强代数耦合，不能仅由矩阵展开推出其安全性等价于一般 LWE，须明确建立在理想格困难假设之上。

## 19.4 算法镜像：Python LWE 与 GSW 同态噪声追踪

### Python LWE 加法雪崩与 GSW 矩阵同态噪声追踪

```python
import numpy as np

rng = np.random.default_rng(2026)

q_lwe, n_lwe, m_lwe = 256, 4, 24
s_lwe = rng.integers(0, q_lwe, size=n_lwe)
A_bar = rng.integers(0, q_lwe, size=(n_lwe, m_lwe))
e_pub = rng.integers(-1, 2, size=m_lwe)
b_pub = (s_lwe @ A_bar + e_pub) % q_lwe
A_lwe = np.vstack([A_bar, b_pub])
t_vec = np.append(-s_lwe, 1) % q_lwe

def circ_dist(val, q):
    v = int(val) % q
    return min(v, q - v)

def lwe_dec(c):
    v = int(t_vec @ c) % q_lwe
    return 0 if circ_dist(v, q_lwe) < q_lwe // 4 else 1

c_fix = (A_lwe @ np.zeros(m_lwe, dtype=int)) % q_lwe
c_step = np.zeros(n_lwe + 1, dtype=int)
c_step[-1] = 10
decs_add = []
for k in range(1, 8):
    c_fix = (c_fix + c_step) % q_lwe
    decs_add.append(lwe_dec(c_fix))
assert decs_add[:6] == [0] * 6 and decs_add[6] == 1
print(f"LWE q=256 add err 60->dec={decs_add[5]}, 70->dec={decs_add[6]}")

q_g, n_g, ell_g, m_g = 4096, 3, 12, 16
N_g = (n_g + 1) * ell_g
pows = np.array([1 << j for j in range(ell_g)], dtype=np.int64)
G_mat = np.kron(np.eye(n_g + 1, dtype=np.int64), pows) % q_g
s_g = rng.integers(0, q_g, size=n_g)
t_g = np.append(-s_g, 1) % q_g
Ab_g = rng.integers(0, q_g, size=(n_g, m_g))
e0_g = rng.integers(-1, 2, size=m_g)
A_g = np.vstack([Ab_g, (s_g @ Ab_g + e0_g) % q_g])

def g_inv(M):
    M_mod = M % q_g
    sh = np.arange(ell_g)[None, :, None]
    bits = (M_mod[:, None, :] >> sh) & 1
    return bits.reshape(N_g, M.shape[1]).astype(np.int64)

def gsw_enc(mu):
    R = rng.integers(0, 2, size=(m_g, N_g))
    return (mu * G_mat + A_g @ R) % q_g

def gsw_noise_inf(C, mu):
    diff = (t_g @ C - mu * (t_g @ G_mat)) % q_g
    signed = np.where(diff > q_g // 2, diff - q_g, diff)
    return int(np.max(np.abs(signed)))

def gsw_dec(C):
    v = int(t_g @ C[:, -1]) % q_g
    return 0 if circ_dist(v, q_g) < q_g // 4 else 1

acc = gsw_enc(1)
norms = [gsw_noise_inf(acc, 1)]
for _ in range(3):
    acc = (gsw_enc(1) @ g_inv(acc)) % q_g
    assert gsw_dec(acc) == 1
    norms.append(gsw_noise_inf(acc, 1))
C_nand = (G_mat - gsw_enc(1) @ g_inv(acc)) % q_g
assert gsw_dec(C_nand) == 0
print(f"GSW chain ||e||_inf (d=0..3): {norms}, NAND(1,1)={gsw_dec(C_nand)}")
```

> [!NOTE] 多维视角与跨卷贯通：格几何、平滑对偶与密码原语
> 1. **与数论几何和调和分析的接口**：Minkowski 凸体定理与 LLL 约简见卷六·第 6 章；定义 19.1 与命题 19.2 的核心工具是欧氏格上的 Poisson 求和公式（卷三·第 9 章），它把对偶格最短向量下界 $\lambda_1(\Lambda^*)$ 直接转化为原格离散高斯平滑参数上界。
> 2. **与代数算法和复杂性的接口**：Ring-LWE 的环乘加速依赖第 16 章负包裹 NTT；Regev 公钥加密安全性依托剩余哈希引理与判别 LWE；Classic McEliece 与 SPHINCS+ 分别回调第 17 章纠错码与第 18 章哈希原语，共同构成多元抗量子安全防线。

## 本章习题

1. **19.1** **[进阶]**  设模数 $q=64$，定义模 $q$ 圆周距离 $\|a\|_q \coloneqq \min_{k\in{\mathbb{Z}}}|a-kq|$。证明圆周距离满足三角不等式 $\|a+b\|_q \le \|a\|_q + \|b\|_q$；进而判断：当两份 LWE 密文各自的绝对噪声满足 $|e_1|, |e_2|\le 7$ 时，其和能否在最近中心译码下保证无误？若放宽至 $|e_1|,|e_2|\le 8$ 会发生什么？
2. **19.2** **[基础]**  设满秩格 $\Lambda = \mathcal{L}(B) \subset {\mathbb{R}}^n$（$B\in\GL_n({\mathbb{R}})$）。(a) 证明对偶格满足 $\Lambda^* = \mathcal{L}(B^{-\top})$、$(\Lambda^*)^* = \Lambda$ 与 $\det(\Lambda^*) = \det(\Lambda)^{-1}$；(b) 求二维格基 $B = \left(\begin{smallmatrix}2 & 1 \\ 0 & 3\end{smallmatrix}\right)$ 的对偶格基与对偶行列式，并核验 $\langle y, x\rangle \in {\mathbb{Z}}$。
3. **19.3** **[基础]**  按定理 19.5 的 Regev 加密体制，取参数 $q = 128$、样本数 $m = 20$，假定公钥中每个误差项 $|e_i| \le 1$。(a) 证明对任意随机比特向量 $x\in\{0,1\}^m$ 均有 $|\langle e, x\rangle| \le 20 < 32 = q/4$，故解密 $100\%$ 正确；(b) 若 $m$ 增至 $40$ 而误差界仍为 $|e_i| \le 1$，试估算最坏噪声与均匀 $x$ 下的方差，说明为何实际参数选取只需按亚高斯界而非最坏界定 $q$。
4. **19.4** **[进阶]**  按定理 19.6 的 GSW 方案验证同态门 $\mathrm{NAND}(\mu_1, \mu_2) = 1 - \mu_1\mu_2$：(a) 证明 $C_{\mathrm{NAND}} = G - C_1\cdot G^{-1}(C_2)\bmod q$ 确满足近似左特征方程 $t^\top C_{\mathrm{NAND}} \equiv (1 - \mu_1\mu_2) t^\top G + e_{\mathrm{NAND}}^\top\pmod q$ 并写出 $e_{\mathrm{NAND}}$ 的显式表达式；(b) 推导在仅用同态 $\mathrm{NAND}$ 门构建深度为 $d$ 的**平衡二叉树**电路时，左结合/右结合顺序下噪声上界增长的差异（对比最坏 $N^d B$ vs 链式 $(dN+1)B$）。
5. **19.5** **[挑战]**  设 Lamport 一次性签名使用理想随机预言机模型下的哈希函数 $H:\{0,1\}^\kappa\to\{0,1\}^\kappa$（$\kappa$ 为安全参数），签发一条 $b$ 比特消息 $m$。(a) 证明若攻击者能对另一条不同消息 $m' \neq m$ 伪造合法签名，则至少须在某一位 $i$ 处找到 $H(x'_{i, m'_i}) = y_{i, m'_i}$ 的原像；(b) 若同一个 Lamport 密钥对被误用于签发两条随机不同消息 $m^{(1)}, m^{(2)}$，计算攻击者可直接零哈希调用地伪造多少条新消息（期望意义下），说明“一次性”约束为何不可或缺。
6. **19.6** **[编程]**  扩展第 19.4 节 Python 代码，完成以下实验：(a) 在 $q = 4096, n = 3$ 下验证二进制小工具分解 $G\cdot G^{-1}(M) \equiv M \pmod q$ 对随机矩阵 $M$ 精确成立；(b) 对全部 $4$ 组真值 $(\mu_1, \mu_2) \in \{0, 1\}^2$ 测试 GSW 的同态 $\mathrm{NAND}$ 门输出与噪声范数 $\|e_{\mathrm{NAND}}\|_\infty$；(c) 实测模数切换（引理 19.7）将 $q = 4096$ 压缩至 $p = 256$ 后，Regev 密文解密结果保持完全正确且噪声显著下降。
