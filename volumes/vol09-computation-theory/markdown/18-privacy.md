# 第 18 章 现代密码学基石、安全多方计算与零知识证明

> [!TIP] 从信息论保密到计算不可区分：现代密码学的三个核心方向
> 密码学的根本任务是在敌手拥有观测、篡改乃至主动交互能力的环境中，同时维持机密性、真实性与计算正确性。现代密码理论沿三个递进层面展开：
>
> 1. **计算安全原语（不可逆转随机）**：一次性密码本（OTP）实现绝对信息论保密，却要求密钥与消息等长。引入计算复杂性视角后，只需一个难以求逆的单向函数，即可借 Goldreich–Levin 硬核谓词萃取伪随机位，进而扩展为伪随机生成器（PRG）、伪随机函数（PRF）与抵抗选择明文攻击的随机化加密（IND-CPA）。
> 2. **零知识与简洁证明（可验不泄密）**：证明者如何令验证者确信某个 $\mathsf{NP}$ 见证（例如离散对数私钥或算术电路的合法执行轨迹）存在，同时不泄露任何额外信息？$\Sigma$-协议通过“承诺—随机挑战—应答”三轮交互平衡了特别可靠性与诚实验证者零知识；将算术电路编译为 R1CS/QAP 多项式整除关系并配以 KZG 配对承诺或 FRI 折叠，更将验证代价压缩至对数乃至常数级（ZK-SNARK / STARK）。
> 3. **安全多方计算（隐私协同求值）**：当输入分散于互不信任的多个参与方手中，Shamir 门限共享以有限域多项式插值实现信息论隐私的线性与 Beaver 三元组乘法计算，而不经意传输（OT）与 Yao 混淆电路则在两方场景中以常数轮交互完成任意布尔电路的隐私求值。
>
> 本章建立这三类协议的严格定义、核心归约与反例剖析，并在 Python 中实现 Schnorr 交互零知识、Shamir 秘密共享与 R1CS–QAP 整除验证器。

## 18.1 单向函数、伪随机性、认证加密、签名、承诺与平均复杂度

安全参数记为 $\lambda\in{\mathbb{N}}$。称函数 $\varepsilon:{\mathbb{N}}\to{\mathbb{R}}_{\ge 0}$ 为**可忽略函数**（negligible，记作 $\varepsilon(\lambda)=\operatorname{negl}(\lambda)$），若对任意常数 $c>0$，当 $\lambda$ 充分大时皆有 $\varepsilon(\lambda) < \lambda^{-c}$。称概率多项式时间算法为 PPT 算法。

> [!NOTE] 定义 18.1（单向函数、PRG、PRF 与抗碰撞哈希）
> 1. **单向函数**（OWF）：多项式时间可计算函数 $f:\{0,1\}^*\to\{0,1\}^*$ 称为单向函数，若对任意 PPT 敌手 $\mathcal{A}$，有
>
> $$
> \mathbb{P}_{x\stackrel{\$}{\leftarrow}\{0,1\}^\lambda}\bigl[f(\mathcal{A}(1^\lambda, f(x))) = f(x)\bigr] = \operatorname{negl}(\lambda).
> $$
> 2. **伪随机生成器**（PRG）：确定性多项式时间算法 $G:\{0,1\}^\lambda\to\{0,1\}^{\ell(\lambda)}$（拉伸长度 $\ell(\lambda)>\lambda$），若对任意 PPT 区分器 $\mathcal{D}$，优势 $\bigl|\mathbb{P}[\mathcal{D}(G(U_\lambda))=1] - \mathbb{P}[\mathcal{D}(U_{\ell(\lambda)})=1]\bigr| = \operatorname{negl}(\lambda)$。
> 3. **伪随机函数**（PRF）：可在多项式时间内求值的密钥化函数族 $F:\{0,1\}^\lambda\times\{0,1\}^n\to\{0,1\}^m$，若对任意可适应性查询预言机的 PPT 区分器 $\mathcal{D}$，有
>
> $$
> \begin{aligned}
> \operatorname{Adv}_{\mathrm{PRF}}(\mathcal{D})
>     &\coloneqq \Bigl|\mathbb{P}_{k\stackrel{\$}{\leftarrow}\{0,1\}^\lambda}\bigl[\mathcal{D}^{F_k(\cdot)}(1^\lambda)=1\bigr] \\
>     &\qquad - \mathbb{P}_{f\stackrel{\$}{\leftarrow}\mathrm{Func}_{n,m}}\bigl[\mathcal{D}^{f(\cdot)}(1^\lambda)=1\bigr]\Bigr|
>      = \operatorname{negl}(\lambda).
> \end{aligned}
> $$
> 4. **抗碰撞哈希族**（CRHF）：压缩函数族 $\{H_s:\{0,1\}^*\to\{0,1\}^\lambda\}$，若对任意 PPT 敌手 $\mathcal{A}$，给定随机索引 $s$ 找到 $x\neq x'$ 使 $H_s(x)=H_s(x')$ 的概率为 $\operatorname{negl}(\lambda)$。

单向函数虽然难以整体求逆，却可能直接泄露输入的某些比特（例如若 $f$ 单向，则 $f'(x_1\|x_2)=(f(x_1), x_2)$ 仍单向但暴露了后半输入）。能否从*任意*单向函数构造出一个几乎无法预测的单一比特（**硬核谓词**，hard-core predicate）？下面的基本定理给出了肯定回答，并将第 17 章的 Hadamard 局部可译码思想直接引入密码学。

> [!IMPORTANT] 定理 18.2（Goldreich–Levin 硬核谓词定理）
> 设 $f:\{0,1\}^n\to\{0,1\}^*$ 为单向函数，定义扩展单向函数 $g(x,r)\coloneqq\bigl(f(x), r\bigr)$（$|x|=|r|=n$）与二元随机内积谓词 $b(x,r)\coloneqq\langle x, r\rangle\bmod 2 = \bigoplus_{k=1}^n x_k r_k$。则 $b$ 是 $g$ 的硬核谓词：对任意 PPT 预测器 $\mathcal{A}$，
>
> $$
> \mathbb{P}_{x,r\stackrel{\$}{\leftarrow}\{0,1\}^n}\bigl[\mathcal{A}(f(x), r) = \langle x, r\rangle\bigr] \le \frac{1}{2} + \operatorname{negl}(n).
> $$

**证明.** 反证法。假设存在 PPT 预测器 $\mathcal{A}$ 与不可忽略函数 $\varepsilon=\varepsilon(n)$ 使得 $\mathbb{P}_{x,r}[\mathcal{A}(f(x),r)=\langle x,r\rangle] \ge \frac12 + \varepsilon$。由 Markov 平均论证，至少占总比例 $\varepsilon$ 的“好”输入 $x\in\{0,1\}^n$ 满足

$$
p_x \coloneqq \mathbb{P}_{r\stackrel{\$}{\leftarrow}\{0,1\}^n}\bigl[\mathcal{A}(f(x), r) = \langle x, r\rangle\bigr] \ge \frac{1}{2} + \frac{\varepsilon}{2}.
$$

对任意给定像 $y=f(x)$，构造下述多项式时间求逆算法 $\mathcal{B}(y)$：

1. 取参数 $m \coloneqq \bigl\lceil \log_2(2n/\varepsilon^2 + 1)\bigr\rceil$（故 $M \coloneqq 2^m - 1 \ge 2n/\varepsilon^2$ 且 $2^m = O(n/\varepsilon^2)$ 为多项式）。独立均匀抽取 $m$ 个向量 $s_1,\dots,s_m\in\mathbb{F}_2^n$。对每个非空子集 $I\subseteq\{1,\dots,m\}$，定义组合向量 $r_I \coloneqq \bigoplus_{j\in I} s_j\in\mathbb{F}_2^n$。
2. 穷举全部 $2^m$ 个猜测向量 $t=(t_1,\dots,t_m)\in\mathbb{F}_2^m$（意图猜中真实内积 $t_j = \langle x, s_j\rangle$）。对每个 $t$，记 $b_I \coloneqq \bigoplus_{j\in I} t_j$；再对每个坐标 $k=1,\dots,n$ 与全部 $M$ 个非空子集 $I$，计算单票估计 $v_I^{(k)} \coloneqq b_I \oplus \mathcal{A}(y, r_I\oplus e_k)$，取 $M$ 票中的多数值作为 $\hat{x}_k$。
3. 若所得候选 $\hat{x}=(\hat{x}_1,\dots,\hat{x}_n)$ 满足 $f(\hat{x})=y$，则立即输出 $\hat{x}$。

现在分析当 $x$ 为“好”输入且穷举到达唯一正确猜测 $t_j=\langle x, s_j\rangle$ 时的成功概率。此时由线性性恒有 $b_I = \langle x, r_I\rangle$，故对任意 $I, k$，

$$
v_I^{(k)} = x_k \iff \mathcal{A}(y, r_I\oplus e_k) = \langle x, r_I\oplus e_k\rangle.
$$

关键在于集合 $\{r_I\oplus e_k\}_{I\neq\emptyset}$ 中每个向量在 $\mathbb{F}_2^n$ 上严格均匀分布且*两两独立*（对 $I\neq J$，不失一般性存在 $j_0\in I\setminus J$，独立随机元 $s_{j_0}$ 仅出现在 $r_I$ 中而不在 $r_J$ 中）。固定坐标 $k$，记示性变量 $W_I \coloneqq \mathbf{1}_{\{v_I^{(k)}=x_k\}}$，则 $\mathbb{E}[W_I]=p_x \ge \frac12 + \frac{\varepsilon}{2}$ 且两两独立保证方差可加：

$$
\operatorname{Var}\!\Bigl(\sum_{I\neq\emptyset} W_I\Bigr) = \sum_{I\neq\emptyset} \operatorname{Var}(W_I) = M p_x(1-p_x) \le \frac{M}{4}.
$$

应用 Chebyshev 不等式，第 $k$ 位多数表决出错的概率满足

$$
\mathbb{P}\!\Bigl(\sum_{I\neq\emptyset} W_I \le \frac{M}{2}\Bigr)
  \le \frac{M/4}{(M\varepsilon/2)^2}
  = \frac{1}{M\varepsilon^2} \le \frac{1}{2n}.
$$

对 $k=1,\dots,n$ 取联合界，全部 $n$ 位同时精确恢复（$\hat{x}=x$）的概率至少为 $1 - n\cdot\frac{1}{2n} = \frac12$。综合“好”输入比例 $\varepsilon$，PPT 算法 $\mathcal{B}$ 成功求逆 $f$ 的概率至少为 $\varepsilon/2$，与 $f$ 的单向性矛盾。 $\blacksquare$

由硬核谓词 $b$ 可立即构造拉伸 $1$ 比特的 PRG（若 $f$ 为单向置换，则 $(x,r)\mapsto (f(x), r, b(x,r))$ 为 PRG），再经 Blum–Micali 迭代与 GGM 二叉树构造即可从任意单向函数构造出 PRG 与 PRF。在对称加密领域，信息论基准与计算安全标准分别由下述两条定理奠定。

> [!IMPORTANT] 命题 18.3（一次性密码本（OTP）完美保密充要条件）
> 设消息 $M$ 取值于有限群 $({\mathbb{Z}}_q, +)$ 且对所有 $m\in{\mathbb{Z}}_q$ 有正先验概率 $\mathbb{P}(M=m)>0$，密钥 $K\in{\mathbb{Z}}_q$ 独立于 $M$，密文定义为 $C \coloneqq (M+K)\bmod q$。则该体制满足信息论**完美保密**（$M$ 与 $C$ 统计独立，即 $I(M;C)=0$），当且仅当 $K$ 在 ${\mathbb{Z}}_q$ 上服从严格均匀分布。特别地，任何完美保密加密体制的密钥空间熵必须满足 $H(K)\ge H(M)$。

**证明.** 记 $p_m \coloneqq \mathbb{P}(M=m)>0$ 与 $q_k \coloneqq \mathbb{P}(K=k)$。对任意 $m,c\in{\mathbb{Z}}_q$，联合概率为 $\mathbb{P}(M=m, C=c) = p_m q_{(c-m)\bmod q}$。若 $K$ 均匀（$q_k=1/q$），则 $\mathbb{P}(C=c)=\sum_m p_m/q = 1/q$，从而 $\mathbb{P}(M=m, C=c)=p_m\mathbb{P}(C=c)$，严格独立。反之，若 $M$ 与 $C$ 独立，则对任意 $m_1, m_2$ 与 $c=0$ 有 $p_{m_1} q_{-m_1} = p_{m_1}\mathbb{P}(C=0)$，消去 $p_{m_1}>0$ 得对一切 $m\in{\mathbb{Z}}_q$ 均有 $q_{-m}=\mathbb{P}(C=0)$ 为常数，迫使 $q_k\equiv 1/q$。一般地，由正确解密 $H(M\mid C, K)=0$ 与完美保密 $H(M\mid C)=H(M)$，利用链式法则立得 $H(K) \ge H(K\mid C) \ge I(M; K\mid C) = H(M\mid C) - H(M\mid C, K) = H(M)$。 $\blacksquare$

现代对称加密用计算安全的**选择明文不可区分性**（IND-CPA）摆脱等长密钥的桎梏：敌手 $\mathcal{A}$ 可适应性地向加密预言机 $\mathrm{Enc}_k(\cdot)$ 查询多项式次明文并观察密文，随后提交一对等长挑战明文 $(m_0, m_1)$，挑战者随机掷币 $b\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}$ 返回 $c^*\gets \mathrm{Enc}_k(m_b)$，敌手继续查询后输出猜测 $b'$；若对所有 PPT 敌手均有 $\operatorname{Adv}_{\mathrm{CPA}}(\mathcal{A})\coloneqq\bigl|\mathbb{P}[b'=b]-\tfrac12\bigr|=\operatorname{negl}(\lambda)$，则称方案 IND-CPA 安全。若进一步赋予敌手解密预言机（仅禁止查询挑战密文 $c^*$ 本身），则对应更强的**选择密文安全性**（IND-CCA）。密文完整性另由 INT-CTXT 定义。先加密后认证（Encrypt-then-MAC）可同时实现这两项保证。

> [!IMPORTANT] 定理 18.4（由 PRF 构造 IND-CPA 安全加密的混合归约）
> 设 $F:\{0,1\}^\lambda\times\{0,1\}^n\to\{0,1\}^n$ 为安全 PRF。定义随机化加密方案 $\Pi=(\mathrm{Enc}, \mathrm{Dec})$：对明文 $m\in\{0,1\}^n$，均匀抽取随机初始化向量 $r\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^n$，输出 $\mathrm{Enc}_k(m)\coloneqq(r,\, F_k(r)\oplus m)$；解密计算 $m = F_k(r)\oplus c_2$。则对任意至多发起 $q$ 次加密查询的 PPT 敌手 $\mathcal{A}$，存在 PPT 区分器 $\mathcal{B}$ 满足
>
> $$
> \operatorname{Adv}_{\mathrm{CPA}}(\mathcal{A}) \le \operatorname{Adv}_{\mathrm{PRF}}(\mathcal{B}) + \frac{q}{2^n}. \tag{18.1}
> $$

**证明.** 采用两步混合博弈（hybrid argument）：

- **博弈 $H_0$（真实 CPA 博弈）**：使用真实密钥 $k\stackrel{@@DOLLAR@@}{\leftarrow}\{0,1\}^\lambda$ 的函数 $F_k$ 回答 $\mathcal{A}$ 的 $q$ 次查询及挑战密文 $c^*=(r^*, F_k(r^*)\oplus m_b)$。记 $W_0$ 为 $\mathcal{A}$ 猜中 $b'=b$ 的事件，则 $\operatorname{Adv}_{\mathrm{CPA}}(\mathcal{A}) = |\mathbb{P}[W_0] - \frac12|$。
- **博弈 $H_1$（理想随机函数博弈）**：将 $F_k$ 替换为从全体函数 $\mathrm{Func}_{n,n}$ 中均匀抽取的真随机函数 $f$。记 $W_1$ 为此时猜中 $b'=b$ 的事件。

首先，构造 PRF 区分器 $\mathcal{B}^{\mathcal{O}}$：$\mathcal{B}$ 内部完整运行 $\mathcal{A}$ 的 CPA 博弈（自选随机位 $b$），每当需要计算 $F_k(r)$ 时改为查询预言机 $\mathcal{O}(r)$；最终若 $\mathcal{A}$ 输出 $b'=b$ 则 $\mathcal{B}$ 输出 $1$，否则输出 $0$。当 $\mathcal{O}=F_k$ 时 $\mathcal{B}$ 精确模拟 $H_0$；当 $\mathcal{O}=f$ 时精确模拟 $H_1$。由此得

$$
\bigl|\mathbb{P}[W_0] - \mathbb{P}[W_1]\bigr| = \bigl|\mathbb{P}[\mathcal{B}^{F_k}=1] - \mathbb{P}[\mathcal{B}^f=1]\bigr| \le \operatorname{Adv}_{\mathrm{PRF}}(\mathcal{B}).
$$

其次分析 $H_1$ 中的 $\mathbb{P}[W_1]$。记事件 $\mathrm{Coll}$ 为“挑战密文的随机串 $r^*$ 恰好等于 $\mathcal{A}$ 在全部 $q$ 次查询中生成的某个随机串 $r_i$”。将不足 $q$ 次的查询用不影响输出的哑查询补齐。因每次查询与挑战所选 $r$ 均独立均匀于 $\{0,1\}^n$，联合界给出 $\mathbb{P}[\mathrm{Coll}] \le q/2^n$。给定互不与 $r^*$ 碰撞的查询随机串和挑战随机串，$f(r^*)$ 仍均匀且独立于其余随机函数值、敌手随机带与 $b$。因此挑战中的 $f(r^*)\oplus m_b$ 构成一次性密码本，其后各次应答也仅使用其余函数值，由命题 18.3 得 $\mathbb{P}[W_1\mid \overline{\mathrm{Coll}}] = \frac12$。综合全概率公式：

$$
\Bigl|\mathbb{P}[W_1] - \frac12\Bigr|
  = \Bigl|\mathbb{P}[\mathrm{Coll}]\Bigl(\mathbb{P}[W_1\mid\mathrm{Coll}] - \frac12\Bigr)\Bigr|
  \le \frac{1}{2}\mathbb{P}[\mathrm{Coll}] \le \frac{q}{2^n}.
$$

由三角不等式立得 (18.1)（当 $n=\lambda$ 且 $q=\operatorname{poly}(\lambda)$ 时右端可忽略）。 $\blacksquare$

IND-CPA 仅保证被动窃听下的机密性，而无法防止主动敌手篡改密文（例如在定理 18.4 中翻转 $c_2$ 的某位即精准翻转对应明文位）。欲在主动选择密文攻击下同时实现机密性与完整性，需要将对称加密与**消息认证码**（Message Authentication Code, MAC）按正确次序组合为**认证加密**（Authenticated Encryption, AE）。

> [!IMPORTANT] 定理 18.5（消息认证码与 Encrypt-then-MAC 的 IND-CCA 安全性）
> 设 $\Pi_M=(\mathrm{Tag}, \mathrm{Vrfy})$ 为消息认证码，称其满足**强选择消息不可伪造性**（SUF-CMA），若任意 PPT 敌手在适应性查询标签预言机 $\mathrm{Tag}_{k_m}(\cdot)$ 后，输出一对未曾由预言机返回过的消息—标签对 $(m^*, t^*)$（即便 $m^*$ 曾被查询过，只要 $t^*$ 为新标签）且满足 $\mathrm{Vrfy}_{k_m}(m^*, t^*)=1$ 的概率 $\operatorname{Adv}_{\mathrm{SUF\text{-}CMA}}$ 可忽略（定义域覆盖消息空间、输出长度至少为 $\lambda$ 位的安全 PRF 可直接构成确定性 SUF-CMA 安全的 MAC）。
>
> 给定 IND-CPA 安全加密方案 $\Pi_E=(\mathrm{Enc}, \mathrm{Dec})$ 与 SUF-CMA 安全认证码 $\Pi_M$，采用独立密钥 $(k_e, k_m)$ 构造 **Encrypt-then-MAC** 认证加密方案：加密输出 $C \coloneqq (c, t)$，其中 $c\gets\mathrm{Enc}_{k_e}(m)$、$t\gets\mathrm{Tag}_{k_m}(c)$；解密先核验 $\mathrm{Vrfy}_{k_m}(c, t)=1$，不通过则输出拒绝符号 $\bot$，通过再输出 $\mathrm{Dec}_{k_e}(c)$。则该组合方案同时满足**密文完整性**（INT-CTXT）与**选择密文不可区分性**（IND-CCA）：对任意最多发起 $q_d$ 次解密查询的 PPT 敌手 $\mathcal{A}$，存在 PPT 归约算法 $\mathcal{B}_1,\mathcal{B}_2$ 使
>
> $$
> \operatorname{Adv}_{\mathrm{CCA}}(\mathcal{A})
>   \le \operatorname{Adv}_{\mathrm{CPA}}(\mathcal{B}_2) + q_d\cdot\operatorname{Adv}_{\mathrm{SUF\text{-}CMA}}(\mathcal{B}_1). \tag{18.2}
> $$

**证明.** 采用标准的**博弈跳跃**（Game-Hopping）证明方法，定义两场相邻安全实验：

- **博弈 $G_0$（真实 IND-CCA 实验）**：敌手 $\mathcal{A}$ 可适应性查询加密预言机与真实解密预言机（仅禁查挑战密文 $C^*=(c^*, t^*)$），记 $\mathcal{A}$ 猜中挑战位 $b'=b$ 的事件为 $W_0$，则 $\operatorname{Adv}_{\mathrm{CCA}}(\mathcal{A})=|\mathbb{P}[W_0]-\tfrac12|$。
- **博弈 $G_1$（拒收一切伪造密文）**：维护加密预言机历次返回的明文—密文记录表 $\mathcal{L}$。修改解密预言机：每当 $\mathcal{A}$ 查询 $(c, t)\neq C^*$ 时，若 $(c, t)\notin\mathcal{L}$ 则直接返回 $\bot$（不调用真实解密），若 $(c,t)\in\mathcal{L}$ 则直接从表 $\mathcal{L}$ 中返回对应明文。记猜中事件为 $W_1$。

**跳跃 $G_0\to G_1$（差异引理与 INT-CTXT）**：记坏事件 $\mathrm{Forge}$ 为“在 $G_0$ 中，$\mathcal{A}$ 至少向解密预言机提交了一次 $(c,t)\notin\mathcal{L}\cup\{C^*\}$ 但通过了认证校验 $\mathrm{Vrfy}_{k_m}(c,t)=1$ 的查询”。在事件 $\mathrm{Forge}$ 发生之前，$G_0$ 与 $G_1$ 的每一步响应完全一致，由**差异引理**（Difference Lemma）立得 $|\mathbb{P}[W_0]-\mathbb{P}[W_1]|\le\mathbb{P}[\mathrm{Forge}]$。构造 SUF-CMA 伪造器 $\mathcal{B}_1^{\mathrm{Tag}_{k_m}}$：$\mathcal{B}_1$ 自行生成加密密钥 $k_e$ 并随机猜一个下标 $i^*\stackrel{@@DOLLAR@@}{\leftarrow}[q_d]$，用 $k_e$ 与外部 $\mathrm{Tag}_{k_m}$ 预言机模拟全部加密查询与挑战密文 $C^*$；对 $\mathcal{A}$ 的前 $i^*-1$ 次解密查询按查表规则回答（不在表内则返回 $\bot$）；到第 $i^*$ 次解密查询 $(c_{i^*}, t_{i^*})$ 时将其作为伪造候选输出并停止。若 $\mathrm{Forge}$ 发生且 $i^*$ 恰好猜中*首次*触发 $\mathrm{Forge}$ 的查询（概率 $1/q_d$），由于此前所有响应与 $G_0$ 完全同分布且 $(c_{i^*}, t_{i^*})$ 未曾由 $\mathrm{Tag}_{k_m}$ 返回过（即使 $c_{i^*}=c^*$，由强不可伪造性新标签 $t_{i^*}\neq t^*$ 仍为合法伪造），$\mathcal{B}_1$ 必成功攻破 $\Pi_M$。故 $\mathbb{P}[\mathrm{Forge}]\le q_d\cdot\operatorname{Adv}_{\mathrm{SUF\text{-}CMA}}(\mathcal{B}_1)$（亦同时证明了 INT-CTXT）。

**分析 $G_1$（归约至 IND-CPA）**：在 $G_1$ 中解密预言机仅依赖记录表 $\mathcal{L}$，完全无需解密密钥 $k_e$。由此直接构造 IND-CPA 归约敌手 $\mathcal{B}_2^{\mathrm{Enc}_{k_e}}$：$\mathcal{B}_2$ 自行生成认证密钥 $k_m$，调用外部 $\mathrm{Enc}_{k_e}$ 回答加密与挑战并附上 $\mathrm{Tag}_{k_m}(c)$，按查表回答解密查询，完美模拟 $G_1$，故 $|\mathbb{P}[W_1]-\tfrac12|\le \operatorname{Adv}_{\mathrm{CPA}}(\mathcal{B}_2)$。由三角不等式联立两步即证 (18.2)。 $\blacksquare$

定理 18.5 示范了现代可证明安全的核心范式——**博弈跳跃**（将真实协议经一串统计或计算不可区分的中间博弈逐步过渡到信息论理想博弈，每步借差异引理隔离坏事件）。在公钥签名与非交互零知识证明的安全性分析中，还常引入**随机预言机模型**（Random Oracle Model, ROM）：将具体密码哈希函数理想化为所有参与方均可查询的公共真随机函数 $\mathcal{H}$，从而允许归约算法观测敌手哈希查询（可抽取性）并在恰当时机重设未查点的返回值（可编程性）。尽管存在人为构造的“在 ROM 中安全却无法用任何标准哈希函数实例化”的反例（Canetti–Goldreich–Halevi），ROM 依然是衡量实用签名与 Fiat–Shamir 协议安全边界的核心理论基准。

在公钥认证与协议构造中，与对称 MAC 对应的两大基础原语是**数字签名**与**密码学承诺**。

> [!IMPORTANT] 命题 18.6（数字签名（EUF-CMA）与 Pedersen 承诺方案）
> 1. **数字签名与 EUF-CMA 安全性**：公钥签名方案 $(\mathrm{KeyGen}, \mathrm{Sign}, \mathrm{Vrfy})$ 满足**选择消息攻击下的存在不可伪造性**（EUF-CMA），若任意 PPT 敌手在获知公钥 $pk$ 并适应性查询签名预言机 $\mathrm{Sign}_{sk}(\cdot)$ 后，输出对任意未查询消息 $m^*$ 的合法签名 $\sigma^*$（使 $\mathrm{Vrfy}_{pk}(m^*, \sigma^*)=1$）的概率为 $\operatorname{negl}(\lambda)$。两类标准范式是：(a) **先哈希后签名**（Hash-and-Sign），先用全域哈希将任意长消息映入陷门置换值域再求逆（如 RSA-FDH）；(b) **Fiat–Shamir 签名**，如第 18.2 节将 Schnorr 识别协议的非交互挑战设为 $c\coloneqq H(g, Y, A, m)$，在 ROM 中结合**分叉引理**（Forking Lemma）对同一承诺 $A$ 重编程两次互异哈希挑战 $c_1\neq c_2$，即可由两条伪造签名抽取离散对数私钥，将 EUF-CMA 严格归约至离散对数困难性。
> 2. **Pedersen 承诺方案**：设 $G=\langle g\rangle$ 为素数阶 $q$ 循环群，公开参数包含独立随机选取的第二生成元 $h\stackrel{@@DOLLAR@@}{\leftarrow} G\setminus\{1\}$（无人知晓 $\log_g h$）。对消息 $m\in\mathbb{F}_q$，随机抽取盲因子 $r\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$，计算承诺
>
> $$
> \mathrm{Commit}(m; r) \coloneqq g^m h^r \in G,
> $$
>
>   开启时公开 $(m, r)$ 并核验该等式。则 Pedersen 承诺满足**完美隐藏性**（信息论隐私）、在离散对数困难假设下满足**计算绑定性**，且具备加法同态性 $\mathrm{Commit}(m_1;r_1)\cdot\mathrm{Commit}(m_2;r_2)=\mathrm{Commit}(m_1+m_2; r_1+r_2)$。

**证明.** 仅验证 (2) 的两项核心安全性质。

- **完美隐藏性**：因 $q$ 为素数且 $h\neq 1$，$h$ 亦为群 $G$ 的生成元。对任意固定消息 $m\in\mathbb{F}_q$，当 $r$ 在 $\mathbb{F}_q$ 上均匀随机分布时，$h^r$ 严格均匀遍历 $G$，从而左平移 $g^m h^r$ 在 $G$ 上服从完全相同的均匀分布，与 $m$ 信息论独立。
- **计算绑定性**：反设 PPT 敌手在给定随机 $(g, h)$ 后能以不可忽略概率输出同一承诺 $C$ 的两份不同合法开启 $(m, r)\neq (m', r')$，即 $g^m h^r = g^{m'} h^{r'}$。必有 $m\neq m'$（否则 $h^r=h^{r'}$ 迫使 $r=r'$，矛盾），故 $r'\neq r\pmod q$ 且 $(r'-r)$ 在 $\mathbb{F}_q^\times$ 中可逆。于是直接算出

$$
g^{m - m'} = h^{r' - r}
    \implies
    \log_g h \equiv (m - m')(r' - r)^{-1} \pmod{q},
$$

  在多项式时间内攻破群 $G$ 的离散对数问题，矛盾。 $\blacksquare$

回顾本节全部原语：单向函数、PRG、PRF 与认证加密均要求敌手面对*随机采样*的实例难以求逆，而非仅存在个别最坏难例。将复杂度理论从最坏情形推向随机实例的严格框架由 Levin 建立，并由此衍生出描绘密码学存在边界的 Impagliazzo 五个世界。

> [!NOTE] 定义 18.7（平均情形复杂度 $\mathsf{DistNP}$ 与 Impagliazzo 五个世界）
> 1. **Levin 平均情形复杂度**：称二元组 $(L, \mathcal{D})$ 为**分布判定问题**，其中 $L\subseteq\{0,1\}^*$ 为语言，$\mathcal{D}=\{\mathcal{D}_n\}$ 为可由多项式时间随机算法采样的输入分布族；记 $\mathsf{DistNP}$ 为全部满足 $L\in\mathsf{NP}$ 且 $\mathcal{D}$ 可高效采样的分布问题类。称 $(L,\mathcal{D})\in\mathsf{AvgP}$（平均多项式时间），若存在确定性算法 $A$ 与常数 $\varepsilon>0$ 使 $\mathbb{E}_{x\sim\mathcal{D}_n}[T_A(x)^\varepsilon / n] = O(1)$（此幂次平均定义在多项式复合下封闭，避免了朴素期望 $\mathbb{E}[T_A]$ 不封闭的缺陷）。Levin 证明了存在 $\mathsf{DistNP}$-完全问题（如带均匀分布的时限非确定停机问题）。
> 2. **Impagliazzo 五个世界**（Five Worlds）：按最坏困难性、平均困难性、对称单向函数与公钥密码的成立与否，计算宇宙可划分为五种可能情形：
>
> - **Algorithmica**：$\mathsf{P}=\mathsf{NP}$（或 $\mathsf{NP}\subseteq\mathsf{BPP}$），一切 $\mathsf{NP}$ 问题皆高效可解，无密码学；
> - **Heuristica**：$\mathsf{NP}\not\subseteq\mathsf{BPP}$ 但 $\mathsf{DistNP}\subseteq\mathsf{AvgBPP}$，难题仅存于最坏情形，随机实例皆可高效求解，仍无密码学；
> - **Pessiland**：$\mathsf{DistNP}\not\subseteq\mathsf{AvgBPP}$ 但不存在单向函数：虽然存在难以求解的随机难题，却无法高效地连同解一起生成难题，依然无法构筑密码学；
> - **Minicrypt**：存在单向函数（由此诞生 PRG、PRF、IND-CCA 认证加密、数字签名与零知识证明），但不存在安全密钥交换与公钥加密；
> - **Cryptomania**：存在公钥加密与不经意传输（进而支撑安全多方计算与现代公钥互联网基础设施）。

在公钥与零知识领域，除了基于第 16 章素数阶群离散对数（DLP）与 Diffie–Hellman 假设的经典构造，源自卷六第 3 章椭圆曲线的**双线性配对**（bilinear pairing）将代数校验能力从指数中的一次线性关系提升至二次乘法关系：设 $\mathbb{G}_1=\langle g_1\rangle, \mathbb{G}_2=\langle g_2\rangle, \mathbb{G}_T$ 为素数阶 $p$ 的循环群，高效可计算映射 $e:\mathbb{G}_1\times\mathbb{G}_2\to\mathbb{G}_T$ 称为双线性配对，若满足非退化性 $e(g_1, g_2)\neq 1_{\mathbb{G}_T}$ 及双线性性

$$
e(g_1^a, g_2^b) = e(g_1, g_2)^{ab}, \qquad \forall a,b\in\mathbb{F}_p.
$$

配对允许在不泄露指数 $a,b$ 的情况下，公开检验 $c = ab$ 是否成立（只需核对 $e(g_1^a, g_2^b)=e(g_1^c, g_2)$），这正是 KZG 承诺与主流配对型 ZK-SNARK 的代数基础。

#### 例 18.8（ECB 确定性泄露与随机数复用的两类安全性失效反例）

1. **ECB 模式不满足 IND-CPA**：若加密算法确定性（无随机 $r$，如直接分块调用分组密码 $c_i=E_k(m_i)$），敌手只需提交挑战 $m_0 = 0^n\|0^n$ 与 $m_1 = 0^n\|1^n$，收到 $c^*=c_1^*\|c_2^*$ 后只需检查 $c_1^* \stackrel{?}{=} c_2^*$ 便以概率 $1$ 获胜（优势 $1/2$），破坏语义安全。
2. **复用随机掩码 $r$ 导致密钥泄露**：在定理 18.4 中若两次加密复用同一 $r$，则两密文异或直接暴露明文异或 $c_2^{(1)}\oplus c_2^{(2)} = m_1\oplus m_2$。更严重的是，在 Schnorr 或 ECDSA 签名中若对两条不同消息复用同一临时随机数 $k$，两份合法应答 $z_1=k+c_1 x, z_2=k+c_2 x\pmod q$ 相减立刻解出长期私钥 $x = (z_1-z_2)(c_1-c_2)^{-1}\bmod q$。

## 18.2 零知识证明、$\Sigma$-协议与 ZK-SNARK / FRI-STARK 骨架

设 $R\subseteq\{0,1\}^*\times\{0,1\}^*$ 为多项式时间可验证的 $\mathsf{NP}$ 关系，陈述 $y$ 拥有见证 $w$ 记作 $(y,w)\in R$。一个**知识证明**（proof of knowledge）不仅使验证者相信 $y\in L_R$，更保证任何能高概率通过验证的证明者内部必然“掌握”有效见证 $w$（可借黑盒回绕抽取出 $w$）。最典型的结构是三轮公开币**$\Sigma$-协议**：证明者先发承诺 $A$，验证者返回均匀随机挑战 $c$，证明者回复应答 $z$，验证者确定性判定 $\mathrm{Verify}(y, A, c, z)\in\{0,1\}$。

> [!IMPORTANT] 定理 18.9（Schnorr $\Sigma$-协议的特别可靠性与完美 HVZK）
> 设 $G=\langle g\rangle$ 为素数阶 $q$ 循环群，公开陈述 $Y\in G$，秘密见证 $x\in\mathbb{F}_q$ 满足 $Y=g^x$。Schnorr 协议执行如下三步：(1) 证明者随机抽 $r\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$，发送 $A\coloneqq g^r$；(2) 验证者随机抽 $c\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$ 并发送；(3) 证明者计算 $z \coloneqq r + cx\bmod q$ 并发送；验证者当且仅当 $g^z = A Y^c$ 时接受。该协议严格满足：
>
> 1. **完备性**：诚实证明者总以概率 $1$ 使验证者接受。
> 2. **特别可靠性（知识抽取）**：给定任意两份首消息相同、挑战互异的接受记录 $(A, c_1, z_1)$ 与 $(A, c_2, z_2)$（$c_1\neq c_2\in\mathbb{F}_q$），可确定性高效抽取出满足 $g^x=Y$ 的唯一见证 $x$。
> 3. **完美诚实验证者零知识**（HVZK）：存在无须知晓 $x$ 的 PPT 模拟器 $\mathcal{S}(Y)$，其输出记录分布与真实诚实交互记录分布*完全相同*。

**证明.** (1) **完备性**：诚实执行时 $g^z = g^{r+cx} = g^r (g^x)^c = A Y^c$，必被接受。

(2) **特别可靠性**：由两份记录均通过验证，有 $g^{z_1} = A Y^{c_1}$ 与 $g^{z_2} = A Y^{c_2}$。两式相除消去未知的 $A$，得 $g^{z_1 - z_2} = Y^{c_1 - c_2}$。因 $q$ 为素数且 $c_1\neq c_2\in\mathbb{F}_q$，差值 $c_1 - c_2$ 在 $\mathbb{F}_q^\times$ 中存在唯一逆元 $(c_1-c_2)^{-1}\bmod q$。令

$$
x \coloneqq (z_1 - z_2)(c_1 - c_2)^{-1} \bmod q,
$$

则 $g^x = \bigl(g^{z_1-z_2}\bigr)^{(c_1-c_2)^{-1}} = Y^{(c_1-c_2)(c_1-c_2)^{-1}} = Y$，精确抽出见证 $x$。（由此亦知，无法算出 $x$ 的作弊者固定 $A$ 后至多能对 $1$ 个挑战 $c$ 给出合法应答，否则回绕即可抽出 $x$，故单轮知识误差精确为 $1/q$。）

(3) **完美 HVZK**：构造模拟器 $\mathcal{S}(Y)$：独立均匀抽取 $c\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$ 与 $z\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$，逆向设定 $A \coloneqq g^z Y^{-c}$，输出三元组 $(A, c, z)$。核对分布等价性：在真实交互中，$(r, c)$ 在 $\mathbb{F}_q^2$ 上均匀分布，对固定 $x$，映射 $(r, c)\mapsto (r+cx\bmod q,\, c) = (z, c)$ 是 $\mathbb{F}_q^2$ 上的双射，故真实记录中的 $(z, c)$ 同样在 $\mathbb{F}_q^2$ 上严格均匀分布；而条件 $g^z = A Y^c$ 唯一锁定 $A = g^z Y^{-c}$。因此在真实协议与模拟器输出中，每个合法三元组 $(A, c, z)$ 出现的概率均恰为 $q^{-2}$，分布逐点完全一致。 $\blacksquare$

通过 **Fiat–Shamir 变换**，令非交互挑战 $c \coloneqq H(g, Y, A)$（$H$ 为随机预言机模型下的哈希函数，若作签名则把消息 $m$ 一并置入哈希 $c=H(g, Y, A, m)$），可将任意公开币 $\Sigma$-协议压缩为单条非交互证明 $(A, z)$（即 Schnorr 签名）。

如何把一般大规模计算（任意算术电路）证明压缩至常数或对数级大小？现代 ZK-SNARK 的核心桥梁是将电路算术化为**一阶约束系统与二次算术程序**（R1CS / QAP）。

> [!IMPORTANT] 定理 18.10（R1CS 与 QAP 多项式整除等价定理）
> 设素域 $\mathbb{F}_p$ 上给定 $m$ 条一阶约束系统（R1CS）矩阵 $A, B, C\in\mathbb{F}_p^{m\times \ell}$：向量 $w=(w_0, w_1,\dots,w_{\ell-1})\in\mathbb{F}_p^\ell$（固定常数线 $w_0=1$）满足该 R1CS，当且仅当对所有 $i=1,\dots,m$ 均有
>
> $$
> \langle A_i, w\rangle \cdot \langle B_i, w\rangle = \langle C_i, w\rangle, \tag{18.3}
> $$
>
> 其中 $A_i, B_i, C_i$ 为各矩阵第 $i$ 行。选定 $\mathbb{F}_p$ 中 $m$ 个互异求值点 $H=\{\omega_1,\dots,\omega_m\}$，定义**消失多项式** $Z_H(X)\coloneqq\prod_{i=1}^m (X-\omega_i)$；对每列 $j=0,\dots,\ell-1$，作次数小于 $m$ 的唯一 Lagrange 插值多项式 $u_j, v_j, t_j\in\mathbb{F}_p[X]$，使其满足 $u_j(\omega_i)=A_{i,j}$、$v_j(\omega_i)=B_{i,j}$、$t_j(\omega_i)=C_{i,j}$。记组合多项式
>
> $$
> U_w(X)\coloneqq\sum_{j=0}^{\ell-1} w_j u_j(X),\quad
>   V_w(X)\coloneqq\sum_{j=0}^{\ell-1} w_j v_j(X),\quad
>   T_w(X)\coloneqq\sum_{j=0}^{\ell-1} w_j t_j(X).
> $$
>
> 则 $w$ 满足全部 $m$ 条 R1CS 约束 (18.3)，当且仅当存在商多项式 $h(X)\in\mathbb{F}_p[X]$（$\deg h \le m-2$）使得
>
> $$
> U_w(X)\, V_w(X) - T_w(X) = h(X)\, Z_H(X). \tag{18.4}
> $$

**证明.** 记 $P_w(X) \coloneqq U_w(X)V_w(X) - T_w(X)$，显然 $\deg P_w \le 2(m-1)$。对每个 $i\in\{1,\dots,m\}$，直接代入求值点 $\omega_i$：

$$
U_w(\omega_i) = \sum_{j=0}^{\ell-1} w_j A_{i,j} = \langle A_i, w\rangle,
$$

同理 $V_w(\omega_i)=\langle B_i, w\rangle$、$T_w(\omega_i)=\langle C_i, w\rangle$。于是 $w$ 满足第 $i$ 条约束 (18.3) 当且仅当 $P_w(\omega_i)=0$，亦即 $(X-\omega_i)\mid P_w(X)$。因为 $\omega_1,\dots,\omega_m$ 两两互异，各一次因式 $(X-\omega_i)$ 两两互素，故 $P_w$ 同时在全部 $\omega_1,\dots,\omega_m$ 上为零当且仅当它们的乘积 $Z_H(X)=\prod_{i=1}^m (X-\omega_i)$ 整除 $P_w(X)$。此时商 $h(X)=P_w(X)/Z_H(X)$ 的次数满足 $\deg h \le 2(m-1)-m = m-2$。 $\blacksquare$

依据 Schwartz–Zippel 引理，若 $P_w(X)$ 不被 $Z_H(X)$ 整除，则对均匀随机挑战点 $z\in\mathbb{F}_p$，恒等式 $U_w(z)V_w(z)-T_w(z) = h(z)Z_H(z)$ 误碰成立的概率至多 $\frac{2m}{p}$。为防止证明者先看到 $z$ 再伪造数值，需要用**多项式承诺**（Polynomial Commitment）将多项式提前锁定，主流 ZK-SNARK 与 ZK-STARK 正是在此分道扬镳：

> [!IMPORTANT] 命题 18.11（KZG 多项式承诺的配对校验骨架）
> 在素数阶 $p$ 双线性配对群 $e:\mathbb{G}_1\times\mathbb{G}_2\to\mathbb{G}_T$ 中，可信初始化生成结构化参考串（SRS）$\bigl(g_1, g_1^\tau, \dots, g_1^{\tau^D};\, g_2, g_2^\tau\bigr)$ 后销毁秘密 $\tau\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_p^\times$。对任意次数至多 $D$ 的多项式 $f(X)=\sum_{j=0}^D f_j X^j$，承诺者利用加法同态计算承诺 $C \coloneqq g_1^{f(\tau)} = \prod_{j=0}^D (g_1^{\tau^j})^{f_j}$。欲向验证者证明 $f(z)=v$，承诺者计算商多项式 $q(X)\coloneqq\frac{f(X)-v}{X-z}$ 并发送单群元开启证明 $\pi \coloneqq g_1^{q(\tau)}$；验证者仅凭两次配对核验
>
> $$
> e\bigl(C\cdot g_1^{-v},\, g_2\bigr) = e\bigl(\pi,\, g_2^\tau\cdot g_2^{-z}\bigr). \tag{18.5}
> $$
>
> 则诚实开启必通过 (18.5)，且承诺与开启证明大小均恒为 $O(1)$ 群元。

**证明.** 由余数定理，$f(z)=v \iff (X-z)\mid (f(X)-v)$，故诚实商多项式满足恒等式 $f(X)-v = q(X)(X-z)$。代入未知点 $\tau$ 并利用双线性性：

$$
e\bigl(C\cdot g_1^{-v}, g_2\bigr)
  = e\bigl(g_1^{f(\tau)-v}, g_2\bigr)
  = e\bigl(g_1^{q(\tau)(\tau-z)}, g_2\bigr)
  = e\bigl(g_1^{q(\tau)}, g_2^{\tau-z}\bigr)
  = e\bigl(\pi, g_2^\tau g_2^{-z}\bigr).
$$

在 $D$-强 Diffie–Hellman（$D$-SDH）假设下，不知 $\tau$ 的敌手无法在同一承诺 $C$ 下将同一点 $z$ 开启到两个不同值（见习题 18.5）。 $\blacksquare$

相比之下，**FRI-STARK** 无需可信初始化与椭圆曲线配对，其后量子安全性还依赖所选哈希函数及安全模型：证明者在规模为 $2$-幂的乘法子群 $D\subset\mathbb{F}_p^\times$ 上对多项式求值并作 Merkle 树承诺；为证明该求值表接近某个次数 $<d$ 的 Reed–Solomon 码字，将函数奇偶拆分为 $E(x^2)\coloneqq\frac{f(x)+f(-x)}{2}$ 与 $O(x^2)\coloneqq\frac{f(x)-f(-x)}{2x}$，接收随机挑战 $\alpha\in\mathbb{F}_p$ 后折叠为半长表 $g_\alpha(y)\coloneqq E(y)+\alpha O(y)$。当 $d$ 为 $2$ 的幂时，经过 $\log_2 d$ 轮折叠，最终常数直接公开，验证者仅抽查少量 Merkle 路径即可借助第 17 章的列表译码邻近性界实现 $O(\log^2 d)$ 透明验证。

> [!IMPORTANT] 命题 18.12（FRI 奇偶折叠的单轮整表检验）
> 设 $D\subset\mathbb{F}_p^\times$ 为 $2n$ 阶乘法子群（$p$ 为奇素数），$D^2=\{x^2 : x\in D\}$ 为其 $n$ 阶平方子群，$d=2k\le 2n$ 为偶数。给定任意函数表 $f:D\to\mathbb{F}_p$，按上述公式定义 $E,O:D^2\to\mathbb{F}_p$ 及折叠表 $g_\alpha \coloneqq E + \alpha O$。若 $f$ *不是*任何次数严格小于 $d$ 的多项式在 $D$ 上的求值表，则至多存在一个 $\alpha\in\mathbb{F}_p$ 使 $g_\alpha$ 成为某个次数严格小于 $d/2$ 的多项式在 $D^2$ 上的求值表。

**证明.** 反设存在两个互异挑战 $\alpha\neq\beta\in\mathbb{F}_p$ 使 $g_\alpha$ 与 $g_\beta$ 分别等于次数小于 $k=d/2$ 的多项式 $P_\alpha, P_\beta\in\mathbb{F}_p[Y]$ 在 $D^2$ 上的求值。因 $\alpha-\beta\in\mathbb{F}_p^\times$，作线性消元得对所有 $y\in D^2$：

$$
O(y) = \frac{P_\alpha(y) - P_\beta(y)}{\alpha - \beta},
  \qquad
  E(y) = P_\alpha(y) - \alpha O(y),
$$

即 $E, O$ 各自均为次数小于 $k$ 的多项式在 $D^2$ 上的求值。于是对每个 $x\in D$，

$$
f(x) = E(x^2) + x O(x^2)
$$

恰好是次数至多 $\max(2(k-1), 2(k-1)+1) = 2k-1 < d$ 的多项式在 $D$ 上的求值，与假设矛盾。因此均匀抽样 $\alpha\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_p$ 时，不合法表在整表折叠中侥幸通过的概率至多 $1/p$。 $\blacksquare$

#### 例 18.13（$y=x^3+x+5$ 的 R1CS–QAP 算术化与 FRI 折叠检验）

1. **R1CS 展平**：令见证向量 $w=(1, x, y, v_1, v_2)$，将 $y=x^3+x+5$ 拆为三条一阶约束：$x\cdot x = v_1$、$v_1\cdot x = v_2$、$(v_2+x+5)\cdot 1 = y$。在 $H=\{1,2,3\}$ 上插值后，合法赋值 $x=3\implies w=(1,3,35,9,27)$ 使 $U_w V_w - T_w$ 精确被 $Z_H(X)=(X-1)(X-2)(X-3)$ 整除；若伪造 $y=36$，则 $P_w(3)=-1\neq 0$，整除关系不再成立。
2. **FRI 折叠**：在 $\mathbb{F}_{17}$ 的 $8$ 阶子群 $D=\langle 2\rangle$ 上，取 $f(X)=3+2X+5X^2+4X^3$，有 $f(2)=8, f(-2)=4$，立即读出 $E(4)=(8+4)/2=6$ 与 $O(4)=(8-4)/4=1$。对随机挑战 $\alpha=3$，折叠值 $g(4)=E(4)+3 O(4)=9$，与 $g(Y)=(3+5Y)+3(2+4Y)=9+17Y\equiv 9\pmod{17}$ 完全一致。若原表不满足次数界，至多有 $1$ 个 $\alpha\in\mathbb{F}_{17}$ 能使整张折叠表落入低次空间（误差率至多 $1/17$）。

> **注 18.14（主流零知识证明范式的核心权衡）**：
表 18.1 以约束数 $m$ 为变量，固定安全参数和公开输入长度，列出代表性构造的主要代价。KZG 型系统的常数验证代价假设已经完成预处理。FRI 的整表检验界与局部抽查的邻近性保证需分别证明。



**表 18.1：三类零知识证明范式的核心指标对照**



| 范式 | 密码假设 | 初始化 | 证明 / 验证 |
| --- | --- | --- | --- |
| Schnorr 协议 | 离散对数 | 透明 | $O(1)$ / 专用陈述 |
| KZG-SNARK | 配对 $D$-SDH | 可信 SRS | $O(1)$ / $O(1)$ |
| FRI-STARK | 抗碰撞哈希 | 透明 | $O(\log^2 m)$ / $O(\log^2 m)$ |

## 18.3 安全多方计算：Shamir 秘密共享、不经意传输与 Yao 混淆电路

安全多方计算（MPC）使 $n$ 个参与方在各自保密私有输入 $x_1,\dots,x_n$ 的前提下共同计算函数 $f(x_1,\dots,x_n)$，确保模型允许的参与方联盟除自身私有输入与合法输出结果所能推导的内容外，无法获知其余参与方的任何额外信息；在半诚实模型下，这被形式化为存在模拟器仅凭被腐败方的自身输入与输出结果即可在计算不可区分意义下复现其完整协议视图。其两大基石分别是面向多方算术电路的秘密共享与面向两方布尔电路的混淆电路。

> [!NOTE] 定义 18.15（$(t,n)$-门限秘密共享与完美隐私）
> 设 $1\le t\le n$。一个 $(t,n)$-**门限秘密共享**方案将**秘密** $s\in\mathcal{S}$ 随机分发为 $n$ 个**份额** $(y_1,\dots,y_n)$，满足：
>
> 1. **正确重构**：任意规模不少于 $t$ 的子集 $T\subseteq [n]$ 可确定性恢复 $s$。
> 2. **完美隐私**：对任意规模严格小于 $t$ 的联盟 $U\subset [n]$（$|U|\le t-1$）及任意两个秘密 $s, s'\in\mathcal{S}$，联盟观察到的联合份额分布 $(y_i)_{i\in U}$ 完全相同。

> [!IMPORTANT] 定理 18.16（Shamir $(t,n)$-门限共享的完美隐私与重构定理）
> 设有限域 $\mathbb{F}_q$ 满足 $q > n$，选定 $n$ 个互异非零求值点 $x_1,\dots,x_n\in\mathbb{F}_q^\times$。分发秘密 $s\in\mathbb{F}_q$ 时，独立均匀抽取 $a_1,\dots,a_{t-1}\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$，构造次数小于 $t$ 的多项式 $f(X) \coloneqq s + \sum_{j=1}^{t-1} a_j X^j$，令第 $i$ 份份额为 $y_i \coloneqq f(x_i)$。则该方案满足严格正确重构与信息论完美隐私。

**证明.** (1) **重构**：任取 $t$ 个不同参与方组成 $T\subseteq [n]$（$|T|=t$）。由卷四第 7 章有限域上的 Lagrange 插值公式，次数小于 $t$ 的多项式 $f$ 由其在 $t$ 个互异点 $\{x_i\}_{i\in T}$ 的取值唯一确定，特别在 $X=0$ 处有

$$
s = f(0) = \sum_{i\in T} y_i \lambda_i^{(T)},
  \qquad
  \lambda_i^{(T)} \coloneqq \prod_{j\in T\setminus\{i\}} \frac{-x_j}{x_i - x_j}. \tag{18.6}
$$

(2) **完美隐私**：设联盟 $U=\{i_1,\dots,i_r\}$（$r\le t-1$）观察到任意给定向量 $(v_1,\dots,v_r)\in\mathbb{F}_q^r$。固定任意秘密候选 $s\in\mathbb{F}_q$，考察满足 $f(0)=s$ 且 $f(x_{i_k})=v_k$（$k=1,\dots,r$）的次数小于 $t$ 的多项式个数。由于 $0$ 与 $x_{i_1},\dots,x_{i_r}$ 是 $r+1\le t$ 个互异域元素，额外任选 $t-1-r$ 个与它们互异的点并赋予任意取值（共 $q^{t-1-r}$ 种赋值组合），每种组合经 $t$ 点插值唯一确定一个合法多项式 $f$。因为总随机空间共有 $q^{t-1}$ 个等概率系数元组 $(a_1,\dots,a_{t-1})$，故

$$
\mathbb{P}\bigl((y_{i_1},\dots,y_{i_r})=(v_1,\dots,v_r) \mid \text{秘密为 } s\bigr)
  = \frac{q^{t-1-r}}{q^{t-1}} = q^{-r},
$$

它在 $\mathbb{F}_q^r$ 上严格均匀且完全独立于 $s$，即证完美隐私。 $\blacksquare$

记秘密 $x$ 的 Shamir 共享向量为 $[x]$。由于多项式求值是线性的，任意公开线性组合 $[ax+by]=a[x]+b[y]$ 均可在本地零通信完成。但逐点相乘 $[x]\odot[y]$ 会把多项式次数翻倍至 $2t-2$。高效 MPC（如 BGW 与 SPDZ）通过离线预生成随机 **Beaver 乘法三元组** $([a], [b], [c])$（满足 $c=ab$）解决乘法：在线阶段各方本地计算并公开重构掩码差 $d \coloneqq x-a$ 与 $e \coloneqq y-b$，随后本地计算线性组合 $[xy] = [c] + d[b] + e[a] + de$（常数 $de$ 加到常数份额），在三元组独立生成且只使用一次、各秘密采用独立共享随机性的条件下，整个在线过程保持次数上界和门限内的隐私（见习题 18.4）。

在两方安全计算中，核心密码原语是**二选一不经意传输**（$1$-out-of-$2$ Oblivious Transfer, OT）：发送者 $P_1$ 持有两条消息 $(m_0, m_1)$，接收者 $P_2$ 持有选择位 $b\in\{0,1\}$；协议结束后 $P_2$ 仅习得 $m_b$（对 $m_{1-b}$ 一无所知），$P_1$ 对 $b$ 一无所知。在奇素数阶 $q$ 循环群 $G=\langle g\rangle$（配随机预言机 $H$）中，下述 DDH-OT 共传送三条消息：

1. $P_1$ 选 $a\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$，发送 $A\coloneqq g^a$。
2. $P_2$ 选 $k\stackrel{@@DOLLAR@@}{\leftarrow}\mathbb{F}_q$，若 $b=0$ 则发 $B\coloneqq g^k$，若 $b=1$ 则发 $B\coloneqq A g^k$。
3. $P_1$ 计算两把密钥 $K_0 \coloneqq H(B^a)$、$K_1 \coloneqq H\bigl((B A^{-1})^a\bigr)$，发送加密对 $(c_0, c_1) \coloneqq \bigl(K_0\oplus m_0,\, K_1\oplus m_1\bigr)$。
4. $P_2$ 计算 $K_b = H(A^k)$ 并输出 $m_b = c_b\oplus K_b$。

> [!IMPORTANT] 命题 18.17（三消息 DDH-OT 的正确性、完美接收者隐私与 CDH 安全性）
> 在奇素数阶 $q$ 循环群 $G=\langle g\rangle$ 与随机预言机 $H$ 下，上述三消息 DDH-OT 满足：(1) 诚实执行时 $P_2$ 总精确恢复 $m_b$；(2) $P_1$ 观察到的消息 $B$ 与选择位 $b$ 信息论独立（完美接收者隐私）；(3) 在随机预言机模型下，若半诚实或恶意 $P_2$ 能同时查询到 $B^a$ 与 $(BA^{-1})^a$ 从而恢复两份明文 $(m_0, m_1)$，则可直接求解群 $G$ 上的计算 Diffie–Hellman（CDH）问题。

**证明.** (1) 当 $b=0$ 时 $B=g^k$，故 $B^a=g^{ka}=A^k$；当 $b=1$ 时 $B=A g^k$，故 $(BA^{-1})^a=(g^k)^a=A^k$。两种情形下 $K_b=H(A^k)$ 均精确匹配发送方加密所用密钥。

(2) 无论 $b=0$ 或 $b=1$，因 $k$ 在 $\mathbb{F}_q$ 上独立均匀抽取，群乘法平移 $g^k\mapsto A g^k$ 是 $G$ 上的双射，故 $B$ 在两种选择下均严格服从 $G$ 上的均匀分布，$P_1$ 获取的关于 $b$ 的互信息为零。

(3) 给定 CDH 实例 $(g, X=g^a, Y=g^u)$，目标求 $g^{au}$。若敌手 $P_2$ 在协议收到 $A=g^a$ 并发送 $B$ 后能同时向随机预言机 $H$ 查询到 $Z_0 = B^a$ 与 $Z_1 = (BA^{-1})^a$，则 $Z_0 Z_1^{-1} = A^a = g^{a^2}$；由自归约恒等式 $g^{au} = \bigl((XY)^{a+u} X^{-a} Y^{-u}\bigr)^{2^{-1}\bmod q}$ 可从平方 DH 预言机多项式时间求解一般 CDH，矛盾。故 $P_2$ 至多获知两把密钥之一。 $\blacksquare$

#### 例 18.18（Beaver 三元组在线安全乘法数值追踪）

在 $\mathbb{F}_{11}$ 上采用 $(2,3)$-门限共享（求值点 $x_1=1, x_2=2, x_3=3$），各方分别持有秘密 $x=4$（多项式 $4+2X$，份额 $(6,8,10)$）、$y=7$（多项式 $7+5X$，份额 $(1,6,0)$）以及离线三元组 $a=3$（$3+X\mapsto(4,5,6)$）、$b=5$（$5+3X\mapsto(8,0,3)$）、$c=ab\equiv 4$（$4+4X\mapsto(8,1,5)$）。在线阶段本地相减得 $[d]=[x]-[a]\mapsto(2,3,4)$、$[e]=[y]-[b]\mapsto(4,6,8)$，公开重构 $d=1, e=2$。本地合成 $[xy]=[c]+1\cdot[b]+2\cdot[a]+2\mapsto (8+8+8+2, 1+0+10+2, 5+3+12+2)\equiv (4, 2, 0)\pmod{11}$，恰好是一次多项式 $6-2X$ 的份额，重构常数项 $6\equiv 4\cdot 7\pmod{11}$。

借助 OT，**Yao 混淆电路**（Garbled Circuit）将任意两方布尔电路 $C(x,y)$ 的安全求值压成常数轮交互：混淆方 $P_1$ 为电路每根导线 $w$ 独立生成两把随机对称密钥标签 $(W_w^0, W_w^1)$，并把每个二输入布尔门 $g(u,v)=z$ 的 $4$ 行真值表加密为 $\mathrm{Enc}_{W_u^\alpha, W_v^\beta}(W_z^{g(\alpha,\beta)})$ 后随机打乱行序（配合置入标签末位的“点选置换”颜色位指出对应行，免去试解密）。协议执行时，$P_1$ 发送全部混淆门表、输出线译码表以及对应自身输入 $x$ 的导线标签；$P_2$ 对自己输入 $y$ 的每一位运行一次 $1$-out-of-$2$ OT，无泄露地获取对应标签 $W_{y_i}^{y_i}$。随后 $P_2$ 沿拓扑序逐门仅解开唯一有效行，最终仅得到输出线标签与结果 $C(x,y)$。在半诚实模型下，可采用适用于混淆电路的双密钥加密构造。其安全证明要求在一把输入标签未知时能把未选行替换为随机串，还要处理同一标签在多扇出线路中的重复使用。

然而传统的独立模拟安全（stand-alone security）仅考察单个协议孤立运行时的视图不可区分性；在真实网络中，多方计算、不经意传输与零知识认证往往与任意其他协议*任意并发交错执行*，独立安全的子协议拼接后可能因可延展性（malleability）而整体崩溃。为从根本上支持模块化安全设计，Canetti 提出了**通用可组合性**（Universal Composability, UC）框架。

> [!IMPORTANT] 定理 18.19（通用可组合性（UC）框架与并发组合定理）
> 在 UC 安全模型中，引入交互式 PPT **环境机**（environment）$\mathcal{Z}$、现实世界敌手 $\mathcal{A}$、理想世界模拟器 $\mathcal{S}$ 以及可信黑盒**理想功能**（ideal functionality）$\mathcal{F}$（接收各诚实方输入并仅按规范返回输出）。环境 $\mathcal{Z}$ 在协议执行全程动态向诚实方供给输入、读取输出，并与当前敌手（$\mathcal{A}$ 或 $\mathcal{S}$）实时双向交互，最终输出单比特判决。
>
> 1. **UC 实现**：称协议 $\pi$ **UC-实现**理想功能 $\mathcal{F}$，若对任意 PPT 现实敌手 $\mathcal{A}$，存在 PPT 模拟器 $\mathcal{S}$，使得对任意 PPT 环境 $\mathcal{Z}$，现实执行输出分布与理想执行输出分布计算不可区分：
>
> $$
> \mathrm{EXEC}_{\pi,\mathcal{A},\mathcal{Z}} \approx_c \mathrm{IDEAL}_{\mathcal{F},\mathcal{S},\mathcal{Z}}. \tag{18.7}
> $$
>
>   （注：由于 $\mathcal{Z}$ 在线交互且掌握全局辅助信息，模拟器 $\mathcal{S}$ 必须以*直线式*（straight-line）方式实时模拟，不能像独立零知识证明那样回绕 $\mathcal{Z}$。）
> 2. **通用组合定理**（Universal Composition Theorem）：设顶层协议 $\rho^{\mathcal{F}}$ 在调用理想子功能 $\mathcal{F}$ 的混合模型（$\mathcal{F}$-hybrid model）中 UC-实现目标功能 $\mathcal{G}$，而子协议 $\pi$ UC-实现 $\mathcal{F}$。将 $\rho^{\mathcal{F}}$ 中对 $\mathcal{F}$ 的全部（包括有独立会话标识且符合子程序调用规则的多项式多个并发实例的）调用替换为运行具体子协议 $\pi$，所得复合协议 $\rho^\pi$ 仍严格 UC-实现 $\mathcal{G}$。

**证明.** （组合定理证明骨架）任取针对复合协议 $\rho^\pi$ 的 PPT 敌手 $\mathcal{A}$（不失一般性可取仅在 $\mathcal{Z}$ 与各参与方间转发消息的哑敌手）。先考察仅调用单个 $\pi$ 实例的情形：将外部环境 $\mathcal{Z}$ 与顶层协议 $\rho$ 的其余代码共同打包为针对子协议 $\pi$ 的新 PPT 环境 $\mathcal{Z}_\pi$。由于 $\pi$ UC-实现 $\mathcal{F}$，存在子模拟器 $\mathcal{S}_\pi$ 使 $\mathcal{Z}_\pi$ 无法区分“与真实 $\pi$ 交互”还是“与理想功能 $\mathcal{F}$ 加 $\mathcal{S}_\pi$ 交互”——等价地，$\mathcal{Z}$ 无法区分 $\mathrm{EXEC}_{\rho^\pi,\mathcal{A},\mathcal{Z}}$ 与 $\mathrm{EXEC}_{\rho^{\mathcal{F}}, \mathcal{S}_\pi, \mathcal{Z}}$。对 $\rho^\pi$ 中多项式个并发调用的 $\pi$ 实例，通过标准混合序列逐个把第 $j$ 个 $\pi$ 实例替换为 $(\mathcal{F}, \mathcal{S}_\pi)$（每步差值由单实例 UC 安全性控制）。再由 $\rho^{\mathcal{F}}$ 在 $\mathcal{F}$-混合模型中 UC-实现 $\mathcal{G}$，存在顶层模拟器 $\mathcal{S}_\rho$ 模拟混合敌手 $\mathcal{S}_\pi$，使得 $\mathrm{EXEC}_{\rho^{\mathcal{F}},\mathcal{S}_\pi,\mathcal{Z}}\approx_c \mathrm{IDEAL}_{\mathcal{G},\mathcal{S}_\rho,\mathcal{Z}}$。由不可区分性传递即证 $\rho^\pi$ UC-实现 $\mathcal{G}$。 $\blacksquare$

UC 定理使复杂 MPC 系统的安全证明得以彻底分层：例如先在 $\mathcal{F}_{\mathrm{OT}}$-混合模型中证明 Yao 混淆电路或恶意安全 SPDZ 协议的 UC 安全性，再无缝代入任意 UC-安全的不经意传输实现。需要指出，在无任何公共信任设置的纯标准模型中，已被证明不存在针对恶意敌手的 UC-安全两方 OT 或承诺协议（因直线式模拟器的抽取能力与隐藏性冲突），故实用 UC 协议通常依托公共参考串（CRS）或随机预言机作为最小信任设置。

> [!WARNING] 密码协议中的三类常见实现陷阱
> 1. **Shamir 共享分配零点或禁止首系数为零**：若将求值点 $x_i=0$ 分配给某方，其份额 $f(0)=s$ 直接泄露秘密；若强行要求多项式次数*恰好*为 $t-1$（禁止 $a_{t-1}=0$），则会破坏所有 $r=t-1$ 份观测的均匀性（例如 $t=2$ 时一份观测 $y_1$ 将直接排除秘密 $s=y_1$）。
> 2. **随机数复用与 Fiat–Shamir 漏哈希陈述**：Schnorr 签名复用随机数 $k$ 会直接泄露私钥；而在 Fiat–Shamir 变换中若仅算 $c=H(A)$ 而遗漏公开陈述 $Y$，敌手可先任选 $(A,z)$ 并算出 $c\coloneqq H(A)$（$c\neq 0$），再反解匹配陈述 $Y\coloneqq(g^z A^{-1})^{c^{-1}\bmod q}$，无需知晓 $\log_g Y$ 即可使 $(A,z)$ 通过验证（弱 Fiat–Shamir 攻击）。
> 3. **混淆 HVZK 与恶意验证者零知识、混淆保密性与完整性**：定理 18.9 仅保证验证者诚实均匀选取 $c$ 时零知识；面对可依 $A$ 偏选 $c$ 的恶意验证者须经额外承诺改造。同样，定理 18.4 的 PRF-CTR 加密虽满足 IND-CPA，却可被敌手按位翻转密文篡改明文，完全不具备 IND-CCA 安全性。

## 18.4 算法实现：Python Schnorr 零知识、Shamir 共享与 R1CS–QAP 验证器

本节用 Python（标准库，固定随机种子）完整实现并验证本章三类核心密码协议：

1. 在安全素数 $p=2039=2q+1$（素数阶子群 $q=1019$，生成元 $g=4$）上实现定理 18.9 的 Schnorr $\Sigma$-协议，依次运行诚实交互验证、同首消息双挑战回绕知识抽取器（精确还原私钥 $x$），以及无私钥 HVZK 模拟器（$200$ 组模拟记录全部通过验证）。
2. 在 $\mathbb{F}_{257}$ 上实现定理 18.16 的 Shamir $(3,5)$-门限共享与 Lagrange 重构，断言全部 $\binom{5}{3}=10$ 个三元子集皆还原秘密 $s=197$；另在 $\mathbb{F}_{11}$ 上全量穷举校验 $(3,5)$ 方案任意两份份额的完美均匀分布（对每个固定秘密，每个两份观测向量恰有 $1$ 个原像多项式，$121$ 组均匀覆盖）。
3. 在 $\mathbb{F}_{257}$ 上实现定理 18.10 的 R1CS $\to$ QAP 编译器与多项式整除验证器（算术电路 $y=x^3+x+5$），验证合法见证 $x=3, y=35$ 使 $Z_H(X)$ 零余数整除 $U_w V_w - T_w$，而篡改输出 $y=36$ 产生非零余式被当场拒收。

### Python Schnorr 知识抽取/模拟、Shamir 共享与 R1CS–QAP 验证器

```python
import random
from itertools import combinations

rng = random.Random(2026)

# 1. Schnorr Sigma-protocol in prime-order subgroup (q=1019)
P_SCH, Q_SCH, G_SCH = 2039, 1019, 4
assert pow(G_SCH, Q_SCH, P_SCH) == 1

def schnorr_verify(Y, A, c, z):
    lhs = pow(G_SCH, z, P_SCH)
    rhs = (A * pow(Y, c, P_SCH)) % P_SCH
    return lhs == rhs

x_sec = 731
Y_pub = pow(G_SCH, x_sec, P_SCH)
r_once = rng.randrange(Q_SCH)
A_com = pow(G_SCH, r_once, P_SCH)
c1, c2 = 123, 877
z1 = (r_once + c1 * x_sec) % Q_SCH
z2 = (r_once + c2 * x_sec) % Q_SCH
assert schnorr_verify(Y_pub, A_com, c1, z1)
assert schnorr_verify(Y_pub, A_com, c2, z2)

# Special soundness knowledge extractor
x_ext = ((z1 - z2) * pow(c1 - c2, -1, Q_SCH)) % Q_SCH
assert x_ext == x_sec

# HVZK simulator without knowing secret x
sim_ok = 0
for _ in range(200):
    c_s = rng.randrange(Q_SCH)
    z_s = rng.randrange(Q_SCH)
    A_s = (pow(G_SCH, z_s, P_SCH)
           * pow(Y_pub, Q_SCH - c_s, P_SCH)) % P_SCH
    if schnorr_verify(Y_pub, A_s, c_s, z_s):
        sim_ok += 1
assert sim_ok == 200
print(f"Schnorr extracted x={x_ext}, HVZK ok={sim_ok}/200")

# 2. Shamir (3, 5) secret sharing over GF(257) + privacy check
P_SH = 257

def poly_eval(coeffs, x, mod):
    v = 0
    for c in reversed(coeffs):
        v = (v * x + c) % mod
    return v

def lagrange_at_zero(pts, mod):
    s = 0
    for i, (xi, yi) in enumerate(pts):
        num, den = 1, 1
        for j, (xj, _) in enumerate(pts):
            if i != j:
                num = (num * (-xj)) % mod
                den = (den * (xi - xj)) % mod
        s = (s + yi * num * pow(den, -1, mod)) % mod
    return s

secret = 197
coeffs = [secret, rng.randrange(P_SH), rng.randrange(P_SH)]
shares = [(i, poly_eval(coeffs, i, P_SH))
          for i in range(1, 6)]
rec_ok = sum(lagrange_at_zero(sub, P_SH) == secret
             for sub in combinations(shares, 3))
assert rec_ok == 10

# Exhaustive perfect privacy check for t=3 over GF(11)
for s_test in range(11):
    for u, v in combinations(range(1, 6), 2):
        counts = {}
        for a1 in range(11):
            for a2 in range(11):
                coeff = [s_test, a1, a2]
                pair = (poly_eval(coeff, u, 11), poly_eval(coeff, v, 11))
                counts[pair] = counts.get(pair, 0) + 1
        assert len(counts) == 121 and set(counts.values()) == {1}
print(f"Shamir (3,5) subsets={rec_ok}/10, GF(11) flat=121x1")

# 3. R1CS -> QAP divisibility verifier for $y = x^3 + x + 5$
def poly_add(a, b, mod):
    n = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0)
             + (b[i] if i < len(b) else 0)) % mod
            for i in range(n)]

def poly_mul(a, b, mod):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] = (out[i + j] + ai * bj) % mod
    return out

def poly_div(num, den, mod):
    a, b = list(num), list(den)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    inv_b = pow(b[-1], -1, mod)
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        sh = len(a) - len(b)
        f = a[-1] * inv_b % mod
        q[sh] = f
        for j, bj in enumerate(b):
            a[sh + j] = (a[sh + j] - f * bj) % mod
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return q, a

def interp(xs, ys, mod):
    res = [0]
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        basis, den = [1], 1
        for j, xj in enumerate(xs):
            if i != j:
                basis = poly_mul(basis, [(-xj) % mod, 1], mod)
                den = (den * (xi - xj)) % mod
        sc = yi * pow(den, -1, mod) % mod
        term = [c * sc % mod for c in basis]
        res = poly_add(res, term, mod)
    return res

# Witness w = [1, x, y, v1, v2]; 3 constraints on H={1,2,3}
A_mat = [[0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [5, 1, 0, 0, 1]]
B_mat = [[0, 1, 0, 0, 0], [0, 1, 0, 0, 0], [1, 0, 0, 0, 0]]
C_mat = [[0, 0, 0, 1, 0], [0, 0, 0, 0, 1], [0, 0, 1, 0, 0]]
H_dom = [1, 2, 3]
Z_H = [1]
for h in H_dom:
    Z_H = poly_mul(Z_H, [(-h) % P_SH, 1], P_SH)

def check_qap(w):
    U, V, T = [0], [0], [0]
    for j, wj in enumerate(w):
        uj = interp(H_dom, [row[j] for row in A_mat], P_SH)
        vj = interp(H_dom, [row[j] for row in B_mat], P_SH)
        tj = interp(H_dom, [row[j] for row in C_mat], P_SH)
        U = poly_add(U, [wj * c % P_SH for c in uj], P_SH)
        V = poly_add(V, [wj * c % P_SH for c in vj], P_SH)
        T = poly_add(T, [wj * c % P_SH for c in tj], P_SH)
    P_w = poly_add(poly_mul(U, V, P_SH),
                   [(-c) % P_SH for c in T], P_SH)
    q, rem = poly_div(P_w, Z_H, P_SH)
    return q, rem

q_ok, rem_ok = check_qap([1, 3, 35, 9, 27])
q_bad, rem_bad = check_qap([1, 3, 36, 9, 27])
assert rem_ok == [0] and any(rem_bad)
print(f"QAP valid rem={rem_ok}, deg(h)={len(q_ok)-1}")
print(f"QAP forged y=36 rem={rem_bad}")
```

**实际运行输出与解读**：

```text
Schnorr extracted x=731, HVZK ok=200/200
Shamir (3,5) subsets=10/10, GF(11) flat=121x1
QAP valid rem=[0], deg(h)=1
QAP forged y=36 rem=[256, 130, 128]
```

程序完整复现了本章三大证明机制：同承诺双挑战精确抽出 Schnorr 私钥 $x=731$，而无私钥模拟器输出的 $200$ 份记录全部通过群方程检验；Shamir $(3,5)$ 方案的全部 $10$ 组三元子集皆还原秘密 $197$，且 $\mathbb{F}_{11}$ 穷举验证了门限内（$2$ 份）观测在 $11^2=121$ 种向量上严格平坦（每组恰 $1$ 个原像）；对算术电路 $y=x^3+x+5$，合法见证产生零余数与 $1$ 次商多项式 $h(X)$（符合 $\deg h \le m-2=1$），而将输出仅篡改 $1$ 即得到非零余式 $[256, 130, 128]$。

> [!NOTE] 多维视角与跨卷贯通：编码、复杂性与后量子过渡的枢纽
> 现代密码学与零知识证明是计算理论各分支的汇聚点：
>
> 1. **与编码及代数算法的联系**：Goldreich–Levin 证明本质上是 Hadamard 码（第 17 章）的列表译码；Shamir 秘密共享与 Reed–Solomon 擦除译码共享同一有限域插值映射；大规模 QAP 商多项式 $h=(UV-T)/Z_H$ 与 FRI 折叠直接依赖第 16 章的有限域 NTT 在乘法子群上 $O(m\log m)$ 求值。
> 2. **与复杂度理论的深度对话**：单向函数存在即推出 $\mathsf{P}\neq\mathsf{NP}$（反之未知）；$\Sigma$-协议与 SNARK 分别是第 14 章交互式证明 $\mathsf{IP}$ 与概率可检验证明（PCP）的密码学精炼——前者借助随机预言机压缩交互，后者通过多项式承诺替代巨型 PCP 证明串。
> 3. **后量子迁移接口**：本章的 Schnorr、DDH-OT 与 KZG 配对全部依托离散对数假设，在第 15 章的 Shor 量子算法下均不再安全；第 19 章将转向欧氏格与带误差学习（LWE），以几何最短向量困难性重建抗量子加密与全同态计算（甚至无需交互即可直接对密文执行任意电路）。

## 本章习题

1. **18.1** **[基础]**  在特征大于 $3$ 的有限域上作 Shamir $(2,3)$-门限共享，取求值点 $x_1=1, x_2=2$，写出 Lagrange 重构权重 $\lambda_1, \lambda_2$ 并验证对一次多项式 $f(X)=s+a_1 X$ 成立 $\lambda_1 f(1)+\lambda_2 f(2)=s$。再说明为何随机多项式必须允许最高次系数 $a_{t-1}=0$（举 $t=2$ 反例）。
2. **18.2** **[基础]**  传感器状态 $M\in{\mathbb{Z}}_3$ 具有先验分布 $(1/2, 1/3, 1/6)$，独立掩码 $K\in{\mathbb{Z}}_3$，公开 $C=(M+K)\bmod 3$。若 $K$ 仅在 $\{0,1\}$ 上等概率取值（$q_0=q_1=1/2, q_2=0$），写出 $(M, C)$ 联合概率表，求最佳后验猜测成功率与互信息 $I(M;C)$，并与 $K\sim\mathrm{Unif}({\mathbb{Z}}_3)$ 对比。
3. **18.3** **[进阶]**  证明任何确定性公钥加密方案均无法满足 IND-CPA 安全性；再说明在素数阶 $q$ 群的 Schnorr 协议中，若证明者对同一随机承诺 $A=g^r$ 在两个不同挑战 $c_1\neq c_2$ 下给出了合法应答 $z_1, z_2$，如何唯一提取出私钥 $x$（说明为何 $q$ 必须是素数或要求 $\gcd(c_1-c_2, q)=1$）。
4. **18.4** **[进阶]**  设有限域 $\mathbb{F}_q$ 上的 Shamir $(t,n)$-共享持有秘密 $[x], [y]$ 及独立预生成的 Beaver 乘法三元组 $([a], [b], [c])$（$a,b$ 独立均匀，$c=ab$）。五个共享多项式的非常数项系数均独立均匀抽取。令 $d\coloneqq x-a, e\coloneqq y-b$ 并公开重构 $(d, e)$，证明：(1) 线性组合 $[c]+d[b]+e[a]+de$ 是 $xy$ 的有效次数 $<t$ 共享；(2) 对任意人数 $<t$ 的联盟，公开 $(d,e)$ 后其联合视图与 $(x,y)$ 信息论独立。
5. **18.5** **[挑战]**  证明 KZG 多项式承诺（命题 18.11）在 $D$-强 Diffie–Hellman（$D$-SDH）假设下的求值绑定性：$D$-SDH 假设给定 $(g_1, g_1^\tau,\dots,g_1^{\tau^D}; g_2, g_2^\tau)$，任何 PPT 敌手难以输出对 $(z, g_1^{1/(\tau-z)})$（$z\neq\tau$）。证明若敌手能为同一承诺 $C$ 和同一点 $z$ 输出两份不同值的有效开启 $(v,\pi)$ 与 $(v',\pi')$（$v\neq v'$），则可直接构造出 $g_1^{1/(\tau-z)}$ 攻破 $D$-SDH。
6. **18.6** **[编程]**  编写自包含 Python 程序，利用安全素数群（$p=2039, q=1019, g=4$）实现 $1$-out-of-$2$ DDH 不经意传输（OT），并基于 SHA-256 对称加密实现单个二输入 `AND` 门的 Yao 混淆电路（含随机行置换与点选颜色位）：遍历全部 $4$ 种输入组合 $(x,y)\in\{0,1\}^2$，验证接收者仅经 OT 获得对应输入标签并只解开混淆表中唯一一行，所得输出与明文 $x\wedge y$ 完全吻合。
