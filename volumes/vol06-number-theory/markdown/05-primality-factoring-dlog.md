# 第 5 章 素性判定、整数分解与离散对数

> [!TIP] 快速模幂、随机证伪与平滑数筛法
> 本章汇集算法数论的核心原语：重复平方模幂、Tonelli–Shanks 模平方根、Miller–Rabin 与 AKS 素性判定、Pollard-$\rho$ / 二次筛 / 普通数域筛（GNFS）整数分解以及 BSGS / Pohlig–Hellman / 指标演算法离散对数求解（快速傅里叶与有限域原根 NTT 见卷九第 16 章）。

## 5.1 模幂、二次剩余与素性判定

数论算法的基础原语是高效模幂运算。对任意结合幺半群（如 ${\mathbb{Z}}_N$ 乘法、矩阵环或椭圆曲线群）中的元素 $a$ 与正整数指数 $e=\sum_{j=0}^{L-1} e_j 2^j$（$e_j\in\{0,1\}$），**重复平方**（repeated squaring）通过递推 $a^{2^{j+1}}=(a^{2^j})^2$ 并在 $e_j=1$ 时累乘，仅需至多 $2\lfloor\log_2 e\rfloor$ 次群运算即算得 $a^e$；在 ${\mathbb{Z}}_N$ 中位复杂度为 $O(\log e\cdot M(\log N))$，其中 $M(b)$ 为 $b$ 位整数乘法代价。

利用重复平方可在多项式时间内判定有限域中的平方元素并求其平方根。设 $p$ 为奇素数，定义**Legendre 符号**：对 $p\nmid a$，若存在 $x$ 使 $x^2\equiv a\pmod p$（称 $a$ 为二次剩余）则 $\left(\frac{a}{p}\right)\coloneqq1$，否则 $\left(\frac{a}{p}\right)\coloneqq-1$；规定 $\left(\frac{0}{p}\right)\coloneqq0$。由 Euler 判别准则，$\left(\frac{a}{p}\right)\equiv a^{(p-1)/2}\pmod p$。当 $p\equiv 3\pmod 4$ 时，对二次剩余 $a$，$x=a^{(p+1)/4}$ 直接满足 $x^2=a^{(p+1)/2}=a\cdot a^{(p-1)/2}\equiv a\pmod p$；而当 $p\equiv 1\pmod 4$ 时，需系统消去 $p-1$ 中的 $2$-进因子。

> [!IMPORTANT] 定理 5.1（Tonelli–Shanks 模平方根算法）
> 设 $p$ 为奇素数，写 $p-1 = 2^s q$（$q$ 为奇数，$s\ge 1$），给定二次剩余 $a\in{\mathbb{F}}_p^\times$ 与任一二次非剩余 $z\in{\mathbb{F}}_p^\times$。初始化
>
> $$
> m \gets s, \quad c \gets z^q, \quad t \gets a^q, \quad R \gets a^{(q+1)/2} \pmod p.
> $$
>
> 当 $t\neq 1$ 时反复执行：寻找最小正整数 $i\in\{1,\dots,m-1\}$ 使 $t^{2^i}\equiv 1\pmod p$；令 $b \gets c^{2^{m-i-1}}$，并同时更新
>
> $$
> m \gets i, \qquad c \gets b^2, \qquad t \gets t b^2, \qquad R \gets R b \pmod p.
> $$
>
> 算法至多循环 $s-1$ 轮必然终止，且终止时满足 $R^2 \equiv a\pmod p$；在给定非剩余 $z$ 后总计消耗 $O(\log p + s^2)$ 次 ${\mathbb{F}}_p$ 乘法。

**证明.** 通过循环不变量证明正确性与终止性。我们断言每轮开始时恒成立三条性质：(i) $R^2 \equiv a t\pmod p$；(ii) $c$ 的乘法阶恰好为 $2^m$（即 $c^{2^{m-1}}\equiv -1$）；(iii) $t^{2^{m-1}}\equiv 1\pmod p$。

初始时，$R^2 = a^{q+1} = a\cdot t$ 满足 (i)。因 $z$ 是二次非剩余，Euler 准则给出 $c^{2^{s-1}} = z^{2^{s-1}q} = z^{(p-1)/2} \equiv -1\pmod p$，故 $\operatorname{ord}(c)=2^s=2^m$，满足 (ii)。因 $a$ 是二次剩余，$t^{2^{s-1}}=a^{(p-1)/2}\equiv 1\pmod p$，满足 (iii)。

若某轮开始时 $t\neq 1$，由 (iii) 知 $t$ 的乘法阶为 $2^i$ 且满足 $1\le i\le m-1$，故算法必然找到唯一的最小 $i\in\{1,\dots,m-1\}$ 使得 $t^{2^i}\equiv 1$ 且 $t^{2^{i-1}}\equiv -1$。由于 $b = c^{2^{m-i-1}}$，更新后的 $c' \coloneqq b^2 = c^{2^{m-i}}$ 满足 $(c')^{2^{i-1}} = c^{2^{m-1}}\equiv -1$，故 $\operatorname{ord}(c')=2^i=2^{m'}$，保持 (ii)。进一步，$(R')^2 = (Rb)^2 = R^2 b^2 \equiv a (t b^2) = a t'$，保持 (i)。最后，由 $t^{2^{i-1}}\equiv -1$ 与 $(b^2)^{2^{i-1}} = (c')^{2^{i-1}}\equiv -1$，立得 $(t')^{2^{i-1}} = t^{2^{i-1}}(b^2)^{2^{i-1}}\equiv (-1)(-1) = 1$，保持 (iii)。

每轮严格满足 $1\le m' = i < m$，因此 $m$ 严格递减，至多经 $s-1$ 轮必达 $t=1$；此时由 (i) 得 $R^2\equiv a\cdot 1 = a\pmod p$。随机均匀采样 $z\in{\mathbb{F}}_p^\times$ 每次命中非剩余的概率为 $1/2$，期望 $2$ 次即可完成准备；主循环内寻 $i$ 与算 $b$ 每轮至多 $O(m)$ 次平方，累计 $O(s^2)$ 次乘法，加上初始化模幂总计 $O(\log p + s^2)$ 次域乘法。 $\blacksquare$

转向素性判定：Fermat 小定理断言若 $N$ 为素数，则所有 $a\in{\mathbb{Z}}_N^\times$ 皆满足 $a^{N-1}\equiv 1\pmod N$。然而存在无穷多合数使全部互素底数都满足此同余式，使朴素 Fermat 检验失效。

> [!NOTE] 定义 5.2（Carmichael 数）
> 称奇合数 $N$ 为**Carmichael 数**，若对一切满足 $\gcd(a,N)=1$ 的整数 $a$，恒有 $a^{N-1}\equiv 1\pmod N$（即 Fermat 伪证集合 $L_N \coloneqq \{a\in{\mathbb{Z}}_N^\times : a^{N-1}\equiv 1\pmod N\}$ 等于整个群 ${\mathbb{Z}}_N^\times$）。

> [!IMPORTANT] 引理 5.3（Carmichael 数的结构特征（Korselt 必要条件））
> 任意 Carmichael 数 $N$ 必可分解为至少三个互异奇素数之积 $N=p_1 p_2\cdots p_r$（$r\ge 3$，无平方因子），且对每个 $i=1,\dots,r$ 均有 $(p_i-1)\mid (N-1)$。

**证明.** 设 $N=\prod_{i=1}^r p_i^{e_i}$ 为素因子分解。由 CRT，群同构 ${\mathbb{Z}}_N^\times \cong \prod_{i=1}^r {\mathbb{Z}}_{p_i^{e_i}}^\times$，且因 $p_i$ 为奇素数，每个分量群 ${\mathbb{Z}}_{p_i^{e_i}}^\times$ 皆为阶 $\varphi(p_i^{e_i})=p_i^{e_i-1}(p_i-1)$ 的循环群。因此 $a^{N-1}\equiv 1\pmod N$ 对所有 $a\in{\mathbb{Z}}_N^\times$ 成立，当且仅当指数 $N-1$ 被每个循环分量的阶整除，即对一切 $i$ 有 $p_i^{e_i-1}(p_i-1)\mid (N-1)$。若某个 $e_i\ge 2$，则 $p_i\mid (N-1)$，与 $p_i\mid N$ 矛盾，故必有 $e_i=1$ 且 $(p_i-1)\mid (N-1)$。

因 $N$ 为合数，$r\ge 2$。若 $r=2$，即 $N=p_1 p_2$（$p_1 < p_2$），则 $N-1 = (p_2-1)p_1 + (p_1-1)$。由 $(p_2-1)\mid (N-1)$ 推出 $(p_2-1)\mid (p_1-1)$，但 $0 < p_1-1 < p_2-1$，矛盾。故必有 $r\ge 3$。 $\blacksquare$

为识破包括 Carmichael 数在内的全部奇合数，Miller–Rabin 检验进一步检查模 $N$ 下 $1$ 的平方根是否仅限于 $\pm 1$。设奇整数 $N>1$，写 $N-1 = 2^h t$（$t$ 奇，$h\ge 1$）。对底数 $a\in{\mathbb{Z}}_N^\times$，定义**强伪素数底数集**（strong liars）为

$$
L'_N \coloneqq \bigl\{a\in{\mathbb{Z}}_N^\times : a^t\equiv 1\ \text{或}\ \exists j\in\{0,\dots,h-1\}\text{ 使 } a^{2^j t}\equiv -1 \pmod N\bigr\}. \tag{5.1}
$$

单轮**Miller–Rabin 素性检验**随机抽取 $a\in\{1,\dots,N-1\}$，若 $\gcd(a,N)>1$ 或 $a\notin L'_N$ 则断定 $N$ 为合数，否则报告“可能素数”。

> [!IMPORTANT] 定理 5.4（Miller–Rabin 检验的错误率界 $\le 1/4$）
> 设 $N>1$ 为奇数。若 $N$ 为素数，则 $L'_N = {\mathbb{Z}}_N^\times$（零误判）；若 $N$ 为合数，则
>
> $$
> |L'_N| \le \frac{N-1}{4}. \tag{5.2}
> $$
>
> 因而独立重复 $k$ 轮后，将奇合数误判为素数的概率至多为 $4^{-k}$。

**证明.** 若 $N$ 为奇素数，则 ${\mathbb{F}}_N^\times$ 是阶为 $2^h t$ 的循环群，故任取 $a\in{\mathbb{F}}_N^\times$ 均有 $a^{2^h t}=1$。考察序列 $a^t, a^{2t}, \dots, a^{2^h t}=1$：若首项 $a^t\neq 1$，取最小 $j\in\{0,\dots,h-1\}$ 使 $(a^{2^j t})^2 = a^{2^{j+1}t} = 1$ 而 $a^{2^j t}\neq 1$；由于域中方程 $X^2-1=0$ 仅有根 $\pm 1$，必有 $a^{2^j t}=-1$，故 $a\in L'_N$。

现设 $N$ 为奇合数，分解为 $N=\prod_{i=1}^r p_i^{e_i}$，按两种情形证明 $|L'_N|\le (N-1)/4$。

**情形一：$r=1$（素数幂 $N=p^e$，$p\ge 3, e\ge 2$）**。显然 $L'_N \subseteq L_N = \operatorname{ker}(\rho_h)$，其中 $\rho_j:{\mathbb{Z}}_N^\times\to{\mathbb{Z}}_N^\times$ 是幂次映射 $x\mapsto x^{2^j t}$。由于 ${\mathbb{Z}}_{p^e}^\times$ 是阶为 $\varphi(N)=p^{e-1}(p-1)$ 的循环群，其 $(N-1)$-次幂核的大小为 $\gcd(\varphi(N), N-1) = \gcd(p^{e-1}(p-1), p^e-1) = p-1$。因 $p\ge 3$ 且 $e\ge 2$，有 $p^{e-1}+\dots+p+1\ge 3+1=4$，故

$$
|L'_N| \le p-1 = \frac{p^e-1}{p^{e-1}+\dots+1} \le \frac{N-1}{4}.
$$

**情形二：$r\ge 2$（至少两个不同奇素因子）**。由 CRT 得群同构 $\theta:{\mathbb{Z}}_N^\times\cong \prod_{i=1}^r {\mathbb{Z}}_{p_i^{e_i}}^\times$。记各循环分量阶为 $\varphi(p_i^{e_i}) = 2^{h_i} t_i$（$t_i$ 奇，$h_i\ge 1$），令 $g \coloneqq \min\{h, h_1, \dots, h_r\}\ge 1$。

我们首先断言：对任意 $a\in L'_N$，恒有 $a^{2^g t} \equiv 1\pmod N$。若 $g=h$，由 $L'_N\subseteq L_N$ 平凡成立。若 $g<h$，反设 $a^{2^g t}\not\equiv 1$，取最小 $j\in\{g,\dots,h-1\}$ 使 $a^{2^{j+1}t}\equiv 1$；按 $L'_N$ 定义必有 $a^{2^j t}\equiv -1\pmod N$。选定达到最小值的指标 $i$ 使 $h_i = g \le j$，记 $\theta(a)=(a_1,\dots,a_r)$，则分量满足 $(a_i^t)^{2^j}\equiv -1\pmod{p_i^{e_i}}$，这意味着元素 $a_i^t$ 在 ${\mathbb{Z}}_{p_i^{e_i}}^\times$ 中的乘法阶恰好为 $2^{j+1}$。但 $2^{j+1} > 2^{h_i}$ 不能整除群阶 $2^{h_i}t_i$，矛盾。断言成立。

由上述断言与 (5.1)，每个 $a\in L'_N$ 必满足 $a^{2^{g-1}t}\equiv \pm 1\pmod N$，即 $L'_N \subseteq \rho_{g-1}^{-1}(\{1,-1\})$。因为 $\rho_{g-1}$ 是群同态，陪集至多两支，故

$$
|L'_N| \le 2\,|\operatorname{ker} \rho_{g-1}|. \tag{5.3}
$$

另一方面，由循环群幂核公式，对每个 $j\in\{0,\dots,h\}$ 均有

$$
|\operatorname{ker} \rho_j| = \prod_{i=1}^r \gcd(2^{h_i}t_i,\, 2^j t)
  = \prod_{i=1}^r 2^{\min(h_i, j)}\gcd(t_i, t).
$$

因 $g\le h_i$ 对一切 $i=1,\dots,r$ 成立，将 $j$ 从 $g-1$ 增至 $g$ 时每个因子恰乘以 $2$，从而

$$
2^r |\operatorname{ker} \rho_{g-1}| = |\operatorname{ker} \rho_g| \le |\operatorname{ker} \rho_h|. \tag{5.4}
$$

联立 (5.3) 与 (5.4) 得 $|L'_N| \le 2^{-(r-1)}|\operatorname{ker} \rho_h|$。若 $r\ge 3$，则 $2^{-(r-1)}\le 1/4$，立得 $|L'_N|\le |{\mathbb{Z}}_N^\times|/4 \le (N-1)/4$。若 $r=2$，由引理 5.3 知 $N$ 不可能是 Carmichael 数，故 $\operatorname{ker}\rho_h$ 是 ${\mathbb{Z}}_N^\times$ 的真子群；由 Lagrange 定理必有 $|\operatorname{ker}\rho_h|\le |{\mathbb{Z}}_N^\times|/2$，再次得到 $|L'_N|\le \tfrac12\cdot \tfrac12 |{\mathbb{Z}}_N^\times| \le (N-1)/4$。 $\blacksquare$

#### 例 5.5（最小 Carmichael 数 $561$ 的精确强伪素数计数）

考察 $N=561=3\cdot 11\cdot 17$，有 $N-1=560=2^4\cdot 35$（$h=4, t=35$）与 $\varphi(561)=2\cdot 10\cdot 16=320$。因为 $2, 10, 16$ 全部整除 $560$，全部 $320$ 个互素底数都通过 Fermat 检验（$L_{561}={\mathbb{Z}}_{561}^\times$）。而在 Miller–Rabin 检验中，记 $a\in{\mathbb{Z}}_{561}^\times$ 在 ${\mathbb{Z}}_3^\times\times{\mathbb{Z}}_{11}^\times\times{\mathbb{Z}}_{17}^\times$ 中的像为 $(a_1,a_2,a_3)$。因 $a_1\in\{\pm 1\}$ 平方一次即恒为 $1$，对所有 $j\ge 1$ 皆有 $a_1^{2^j\cdot 35}=1\not\equiv -1\pmod 3$，故 $a\in L'_{561}$ 当且仅当 $a^{35}\equiv 1$ 或 $a^{35}\equiv -1\pmod{561}$。按循环分量解 $a_i^{35}=1$ 的解数依次为 $\gcd(35,2)=1$、$\gcd(35,10)=5$、$\gcd(35,16)=1$，共 $5$ 解；因指数 $35$ 为奇数，映射 $a\mapsto -a$ 将正号解一一映为负号 $5$ 解，故 $|L'_{561}|=10$，在 ${\mathbb{Z}}_{561}^\times$ 中通过率仅为 $10/320 = 1/32$（若在 $\{2,\dots,559\}$ 内均匀抽样并剔除 $\pm 1$，通过率为 $8/558$），远严于一般上界 $1/4$。在工程实现中，经穷举验证，仅用前 $12$ 个素底数 $\{2,3,5,7,11,13,17,19,23,29,31,37\}$ 作 Miller–Rabin 检验即可对全体 $64$ 位无符号整数实现确定性精确判素。

Miller–Rabin 检验对素数零误判、对奇合数单侧误判率不超过 $1/4$，由此确立了 $\mathrm{PRIMES}\in\mathsf{coRP}\subseteq\mathsf{BPP}$；在广义 Riemann 猜想下测试前 $O(\log^2 N)$ 个底数即可去随机化。真正无条件确立 $\mathrm{PRIMES}\in\mathsf{P}$ 的里程碑则是基于多项式环 Fermat 恒等式的**AKS 素性检验**。

> [!IMPORTANT] 命题 5.6（多项式 Fermat 判准与 AKS 确定性多项式骨架）
> 设 $N\ge 2$ 且整数 $a$ 满足 $\gcd(a,N)=1$。则在环 ${\mathbb{Z}}_N[X]$ 中成立多项式恒等式
>
> $$
> (X + a)^N \equiv X^N + a \pmod N \tag{5.5}
> $$
>
> 当且仅当 $N$ 为素数。

**证明.** 若 $N$ 为素数，对一切 $1\le k \le N-1$，二项系数 $\binom{N}{k}=\frac{N!}{k!(N-k)!}$ 分子含素因子 $N$ 而分母不含，故 $N\mid\binom{N}{k}$；又由 Fermat 小定理 $a^N\equiv a\pmod N$，展开 $(X+a)^N$ 即得 (5.5)。

反之，设 $N$ 为合数，取其任一素因子 $\ell < N$，设 $\ell^e \| N$（即 $\ell^e\mid N$ 但 $\ell^{e+1}\nmid N$）。考察 $(X+a)^N$ 中 $X^\ell$ 项的系数 $\binom{N}{\ell} a^{N-\ell}$。注意到

$$
\binom{N}{\ell} = \frac{N}{\ell}\cdot\frac{(N-1)(N-2)\cdots(N-\ell+1)}{(\ell-1)!}.
$$

分子后一因子中的 $\ell-1$ 个整数模 $\ell$ 依次同余于 $-1,-2,\dots,-(\ell-1)$，皆不被 $\ell$ 整除，故 $\binom{N}{\ell}$ 的 $\ell$-进赋值恰好为 $e-1$，从而 $\ell^e\nmid \binom{N}{\ell}$。又 $\gcd(a,N)=1$ 保证 $\ell\nmid a^{N-\ell}$，因此 $X^\ell$ 项系数模 $N$ 非零，(5.5) 必不成立。 $\blacksquare$

直接检验 (5.5) 需比较 $N+1$ 个系数，对输入位长 $\ell=\lceil\log_2 N\rceil$ 仍是指数时间。AKS 算法首先需确保存在不太大的好整数 $r$ 使 $N$ 模 $r$ 的乘法阶足够大。

> [!IMPORTANT] 引理 5.7（AKS 小阶数寻找界）
> 对任意整数 $N \ge 2$（记 $\ell \coloneqq \lceil\log_2 N\rceil$），存在满足 $r \le 9\ell^5 = O(\ell^5)$ 的正整数 $r$，使得要么 $1 < \gcd(N, r) < N$（直接发现非平凡因子），要么 $\gcd(N, r) = 1$ 且 $\operatorname{ord}_r(N) > 4\ell^2$。

**证明.** 对 $N = 2$（$\ell = 1$）取 $r = 9$ 即有 $\gcd(2,9)=1$ 且 $\operatorname{ord}_9(2) = 6 > 4 = 4\ell^2$；下设 $N \ge 3$（$\ell \ge 2$）。置 $L \coloneqq 9\ell^5 \ge 288$，记 $P_L \coloneqq \operatorname{lcm}(1, 2, \dots, L)$。由习题 5.6（Nair 初等积分）知对一切 $L \ge 7$ 均有 $P_L \ge 2^L$。反设命题对一切 $r \in \{1, \dots, L\}$ 均不成立，则每个 $r \le L$ 要么满足 $N \mid r$，要么满足 $\gcd(N,r)=1$ 且 $\operatorname{ord}_r(N) \le 4\ell^2$。任取素数幂 $q = p^k \le L$（$p$ 为素数，$k \ge 1$）：若 $p \mid N$，对 $r = p \le L$ 必有 $N \mid p$，故 $N = p$，从而 $q = N^k \le L$ 整除 $N^{\lfloor\log_2 L\rfloor}$；若 $p \nmid N$，则 $\gcd(N, q) = 1$ 且 $\operatorname{ord}_q(N) \le 4\ell^2$，故 $q$ 整除 $\prod_{j=1}^{4\ell^2}(N^j - 1)$。因 $P_L$ 恰为不超过 $L$ 的各最大素数幂之积，故 $P_L$ 整除正整数

$$
\begin{aligned}
Q &\coloneqq N^{\lfloor\log_2 L\rfloor} \cdot \prod_{j=1}^{4\ell^2} (N^j - 1) \\
  &< N^{\lfloor\log_2 L\rfloor + 8\ell^4 + 2\ell^2}
  \le 2^{8\ell^5 + 2\ell^3 + \ell\lfloor\log_2(9\ell^5)\rfloor}.
\end{aligned}
$$

因 $\ell \ge 2$ 时 $9\ell^5 < 16(2^{\ell-1})^5 = 2^{5\ell-1}$，有 $\lfloor\log_2(9\ell^5)\rfloor \le 5\ell - 2$，进而 $2\ell^3 + \ell(5\ell - 2) = \ell^5 - \ell(\ell-2)(\ell^3+2\ell^2+2\ell-1) \le \ell^5$，故 $Q < 2^{9\ell^5} = 2^L \le P_L$，与 $P_L \mid Q$ 矛盾。 $\blacksquare$

AKS 算法通过三步将检验压缩至多项式时间：(1) 先用二分根检验排除完全幂 $N=a^b$（$b\ge 2$）；(2) 顺序寻找最小整数 $r>1$ 使 $N$ 在 ${\mathbb{Z}}_r^\times$ 中的乘法阶 $\operatorname{ord}_r(N) > 4\ell^2$（由引理 5.7 知 $r=O(\ell^5)$，若途中发现 $1<\gcd(N,r)<N$ 直接判合数）；(3) 将 (5.5) 压入小商环 ${\mathbb{Z}}_N[X]/(X^r-1)$ 中，对 $a=1,2,\dots,\lfloor 2\sqrt{r}\,\ell\rfloor+1$ 逐一用重复平方核验 $(X+a)^N \equiv X^N + a \pmod{X^r-1, N}$。其深刻之处在于反证合数无法全部通过：若合数 $N$ 通过全部同余检查，则商域 ${\mathbb{F}}_p[X]/(h(X))$（$p\mid N$ 为 $N$ 的任一素因子，$h$ 为 $r$-次分圆多项式的不可约因子）中由 $X+a$ 生成的乘法子群 $G$ 既因大量低次平移积在商域中两两不同而拥有指数下界，又因 Frobenius 自同态与 $N$-次幂诱导的有限倍数组合而受到严格上界约束，二者矛盾迫使 $N$ 必为 $p$ 的幂，与第一步无完全幂冲突。配合快速多项式乘法，该算法在 $\widetilde{O}(\ell^{10.5})$ 确定性时间内判定任意整数的素性（经 Lenstra–Pomerance 高斯周期改进可进一步降至 $\widetilde{O}(\ell^6)$）。

> [!WARNING] 根阶退化与 Fermat 伪素数的两类常见失误
> 1. **NTT 仅检验 $\omega^n=1$ 导致变换塌缩**：若对 $n=2^s$ 误取 $\omega=1$（或任何阶整除 $n/2$ 的根，如 $n=4$ 时在 ${\mathbb{F}}_{17}$ 中取 $\omega=16=-1$），虽然满足 $\omega^n=1$，却违背本原根条件 $\omega^{n/2}=-1$。此时范德蒙矩阵降秩，例如在 ${\mathbb{F}}_{17}$ 中用 $\omega=-1$ 变换向量 $(1,0,-1,0)$ 得到全零向量 $(0,0,0,0)$，反演完全失效。此外，在卷九第 16.1 节负包裹卷积命题 的负包裹卷积中，若遗漏最终逐项乘以 $\psi^{-j}$ 的逆扭转，常数项看似正确而高次项全部偏移。
> 2. **混淆 Fermat 检验与 Miller–Rabin 检验**：对 Carmichael 数 $561$ 或 $1729$，无论随机尝试多少个互素底数，Fermat 检验的错误率恒为 $100\%$，根本无法靠重复抽样放大成功率；唯有引入平方链的非平凡平方根检查，才能得到与输入结构无关的统一上界 $1/4$。

## 5.2 整数分解与离散对数算法

当素性检验确认 $N$ 为合数后，寻找非平凡因子在计算上远比判素困难。绝大多数现代整数分解算法围绕两条机制展开：未知素因子模下的伪随机碰撞，以及构造非平凡的平方同余 $u^2\equiv v^2\pmod N$（$u\not\equiv \pm v\pmod N \implies 1 < \gcd(u-v, N) < N$）。

**Pollard-$\rho$ 整数分解**利用模未知素因子 $p\mid N$ 的生日碰撞。选取简单多项式迭代 $f(x)\coloneqq x^2+c\bmod N$（$c\notin\{0,-2\}$）并令 $x_{k+1}=f(x_k)$。虽然无法直接观测 $x_k\bmod p$，但每当 $x_i\equiv x_j\pmod p$ 而 $x_i\not\equiv x_j\pmod N$ 时，$\gcd(|x_i-x_j|, N)$ 即暴露因子 $p$ 的倍数。将 $f$ 在 ${\mathbb{Z}}_p$ 上视作随机映射，由生日悖论启发式分析，序列在约 $\sqrt{\pi p/2}=O(p^{1/2})$ 步内进入循环（形似希腊字母 $\rho$）。采用 Floyd 快慢指针（$x_k$ 与 $x_{2k}$）或 Brent 倍增步长法仅需 $O(1)$ 空间即可捕获碰撞；工程上还可将相邻 $B$ 步的差值连乘 $\prod |x_{2k}-x_k|\bmod N$ 后仅算一次 $\gcd$，大幅摊薄最大公因数开销。由于最小素因子 $p\le \sqrt{N}$，Pollard-$\rho$ 的启发式期望运行时间为 $O(N^{1/4})$ 次模乘，对 $64$ 位乃至 $80$ 位合数极快。

对大合数（如百位以上 RSA 模数），指数时间 $O(N^{1/4})$ 仍不可行，须转向基于平滑数的亚指数算法，其经典代表为**二次筛法**（Quadratic Sieve, QS）。令 $\tilde{n}\coloneqq\lfloor\sqrt{N}\rfloor$，考察二次多项式 $F(s)\coloneqq(s+\tilde{n})^2 - N$（$s=1,2,\dots,z$），显然 $F(s)\equiv (s+\tilde{n})^2\pmod N$ 且当 $z=N^{o(1)}$ 时 $F(s)=O(z N^{1/2})\approx N^{1/2}$，远小于 $N$。固定平滑界 $y$，构建因子基 $\mathcal{B} \coloneqq \{p\le y : p=2 \text{ 或 } \left(\frac{N}{p}\right)=1\}$（设 $|\mathcal{B}|=k$）。关键提速在于不必逐个试除 $F(s)$：对每个 $p\in\mathcal{B}$，用定理 5.1 的 Tonelli–Shanks 算法求出同余方程 $(s+\tilde{n})^2\equiv N\pmod p$ 的至多两个根 $r_1,r_2$，随后沿等差数列 $s\equiv r_j\pmod p$ 对数组 $v[1\dots z]$ 批量筛除（或累加 $\log p$），总筛法代价仅 $O(z\log\log y)$。收集到 $k+1$ 个 $y$-平滑关系 $F(s_i)=\prod_{p\in\mathcal{B}} p^{e_{i,p}}$ 后，将指数向量模 $2$ 放入 ${\mathbb{F}}_2$ 矩阵作高斯消元，必存在非空子集 $S$ 使所有素因子指数之和皆为偶数，从而得到平方同余

$$
u \coloneqq \prod_{i\in S}(s_i+\tilde{n}),
  \qquad
  v \coloneqq \prod_{p\in\mathcal{B}} p^{\frac12\sum_{i\in S} e_{i,p}},
  \qquad
  u^2 \equiv v^2 \pmod N.
$$

当 $N$ 含 $r\ge 2$ 个互异奇素因子时，随机线性相关解给出非平凡拆分（$u\not\equiv \pm v$）的概率至少为 $1-2^{-(r-1)}\ge 1/2$。按 Dickman 平滑概率估计，随机 $N^{1/2}$ 级整数为 $y$-平滑的概率约为 $\hat{\sigma} = \exp\bigl(-\tfrac14\frac{\ln N}{\ln y}\ln\ln N\bigr)$；平衡筛法代价 $k/\hat{\sigma}$ 与稀疏 ${\mathbb{F}}_2$ 消元代价 $\widetilde{O}(k^2)$（等价于令因子基规模 $k\approx y/\ln y$ 与 $1/\hat{\sigma}$ 平衡以极小化 $k/\hat{\sigma}$），取最优平滑界 $\ln y = \tfrac12\sqrt{\ln N\ln\ln N}$，即得亚指数复杂度

$$
L_N[1/2, 1] \coloneqq \exp\!\Bigl((1+o(1))\sqrt{\ln N\ln\ln N}\Bigr).
$$

为了系统比较亚指数分解与离散对数算法，引入统一亚指数记号

$$
L_N[\alpha, c] \coloneqq \exp\!\Bigl((c+o(1))(\ln N)^\alpha(\ln\ln N)^{1-\alpha}\Bigr),
  \qquad \alpha\in[0,1]
$$

（$\alpha=0$ 对应多项式时间，$\alpha=1$ 对应全指数时间）。二次筛法的瓶颈在于所筛数值大小始终位于 $N^{1/2}$ 量级，故无法突破 $\alpha=1/2$；而**普通数域筛法**（General Number Field Sieve, GNFS）借助卷六第 1 章的代数整数环将待检平滑数压缩至 $N^{o(1)}$ 量级，把渐近指数推进至 $\alpha=1/3$。

> [!IMPORTANT] 命题 5.8（普通数域筛法（GNFS）与 $L_N\lbrack 1/3, (64/9)^{1/3}\rbrack$ 亚指数骨架）
> 给定大合数 $N$，普通数域筛法按以下四步在代数数域与有理整数环之间并行筛取双侧平滑关系，其启发式渐近时间复杂度为
>
> $$
> L_N\!\left[\frac{1}{3},\ \left(\frac{64}{9}\right)^{1/3}\right]
>   \approx L_N[1/3,\, 1.923]. \tag{5.6}
> $$
>
>
> 1. **多项式选择与环同态**：选取次数 $d\approx\bigl(\frac{3\ln N}{\ln\ln N}\bigr)^{1/3}$ 的首一不可约多项式 $f(X)\in{\mathbb{Z}}[X]$ 与整数 $m\approx N^{1/d}$ 使 $f(m)\equiv 0\pmod N$（例如将 $N$ 按 $m$-进制展开）。记 $\theta\in{\mathbb{C}}$ 为 $f$ 的根，数域 $K\coloneqq{\mathbb{Q}}(\theta)$ 的代数整数环为 $\mathcal{O}_K$（见卷六第 1 章 Dedekind 整环与理想唯一分解）。映射 $\theta\mapsto m\bmod N$ 诱导出满环同态
>
> $$
> \varphi:{\mathbb{Z}}[\theta] \longrightarrow {\mathbb{Z}}/N{\mathbb{Z}},
>     \qquad
>     \sum_{j=0}^{d-1} c_j\theta^j \longmapsto \sum_{j=0}^{d-1} c_j m^j \bmod N.
> $$
> 2. **双侧平滑筛分**：选定平滑界 $B$，遍历互素整对 $(a,b)$（$b>0$），同步筛选满足以下两项条件的对：(a) *有理侧*：整数 $a - b m$ 关于有理素因子基 $\{p\le B\}$ 完全平滑；(b) *代数侧*：主理想 $(a-b\theta)\mathcal{O}_K$ 的绝对范数
>
> $$
> |N_{K/{\mathbb{Q}}}(a - b\theta)| = |b^d f(a/b)| \in {\mathbb{Z}}_{>0}
> $$
>
>   关于一级素理想因子基 $\{(p,r) : p\le B,\ f(r)\equiv 0\pmod p\}$ 完全平滑。因 $|a|, b$ 与 $m\approx N^{1/d}$ 均远小于 $N^{1/2}$，两侧待检整数之积仅为 $\exp\bigl(O((\ln N)^{2/3}(\ln\ln N)^{1/3})\bigr) = N^{o(1)}$。
> 3. **${\mathbb{F}}_2$ 线性消元与平方同余**：将每对双侧平滑关系的素因子指数（并附加少量二次特征位，以克服 $\mathcal{O}_K$ 的理想类群与单位群障碍、保证乘积成为 ${\mathbb{Z}}[\theta]$ 中元素的真实平方）排为 ${\mathbb{F}}_2$ 稀疏矩阵。经块 Wiedemann 或 Lanczos 消元求得非空子集 $S$，使得
>
> $$
> \prod_{(a,b)\in S}(a - bm) = x^2\in{\mathbb{Z}},
>     \qquad
>     f'(\theta)^2\prod_{(a,b)\in S}(a - b\theta) = \beta^2\in{\mathbb{Z}}[\theta]
> $$
>
>   （因子 $f'(\theta)^2$ 确保代数平方根落入子环 ${\mathbb{Z}}[\theta]\subseteq\mathcal{O}_K$）。对后式施加同态 $\varphi$，立得模 $N$ 平方同余 $\bigl(f'(m)x\bigr)^2 \equiv \varphi(\beta)^2 \pmod N$，从而由 $\gcd\bigl(f'(m)x - \varphi(\beta), N\bigr)$ 提取 $N$ 的非平凡因子。
> 4. **渐近平衡**：取平滑界 $\ln B \asymp c_0 (\ln N)^{1/3}(\ln\ln N)^{2/3}$ 并结合 $d\asymp (\frac{3\ln N}{\ln\ln N})^{1/3}$，由 Dickman 平滑概率估计 $\rho(u)\approx u^{-u}$ 平衡筛取足量关系与稀疏 ${\mathbb{F}}_2$ 消元（代价 $\widetilde{O}(B^2)$）两项开销，极小化后恰得常数 $(64/9)^{1/3}$ 与复杂度 (5.6)。

> [!IMPORTANT] 命题 5.9（平方同余拆分概率与最优 $L_N\lbrack\alpha,c\rbrack$ 平衡）
> 1. **（平方同余拆分概率）** 设奇合数 $N = \prod_{i=1}^r p_i^{e_i}$ 含 $r \ge 2$ 个互异奇素因子。给定任一 $v \in {\mathbb{Z}}_N^\times$，若 $u \in {\mathbb{Z}}_N^\times$ 在满足 $u^2 \equiv v^2 \pmod N$ 的全部解中均匀随机抽取，则 $1 < \gcd(u - v, N) < N$（即 $u \not\equiv \pm v \pmod N$）的概率恰好为
>
> $$
> \mathbb{P}[u \not\equiv \pm v \pmod N] = 1 - 2^{-(r-1)} \ge \frac{1}{2}.
> $$
> 2. **（Dickman 亚指数平衡常数）** 设待检平滑整数规模为 $\ln X = (\kappa + o(1))(\ln N)^\beta(\ln\ln N)^{1-\beta}$（$\beta\in(0,1], \kappa > 0$），平滑界取 $\ln B = c_1 (\ln N)^\alpha (\ln\ln N)^{1-\alpha}$，记 Dickman 概率 $\rho(\ln X/\ln B) \approx (\ln X/\ln B)^{-\ln X/\ln B}$。当筛取 $B/\ln B$ 条关系与 $\widetilde{O}(B^2)$ 稀疏线性消元平衡时，最优指数必为 $\alpha = \beta/2$，且最优常数满足 $c_1 = \sqrt{\kappa\beta/2}$、总运行时间为 $L_N[\beta/2, \sqrt{2\kappa\beta}]$。

**证明.** (1) 由 CRT 得群同构 ${\mathbb{Z}}_N^\times \cong \prod_{i=1}^r {\mathbb{Z}}_{p_i^{e_i}}^\times$。因每个 $p_i$ 为奇素数，分量群 ${\mathbb{Z}}_{p_i^{e_i}}^\times$ 是循环群，同余方程 $u_i^2 \equiv v_i^2 \pmod{p_i^{e_i}}$ 恰好有两个解 $u_i \equiv \pm v_i$。从而 $u^2 \equiv v^2 \pmod N$ 恰好有 $2^r$ 个均匀分布的解。其中使 $\gcd(u - v, N) = N$ 的仅有 $u \equiv +v$（全正号），使 $\gcd(u - v, N) = 1$ 的包含且仅包含 $u \equiv -v$（全负号，因 $p_i$ 奇故 $p_i\nmid 2v_i$）。其余 $2^r - 2$ 个解至少有一分量取 $+$ 且有一分量取 $-$，从而 $1 < \gcd(u - v, N) < N$。概率即为 $(2^r - 2)/2^r = 1 - 2^{-(r-1)} \ge 1/2$。

(2) 令 $u \coloneqq \frac{\ln X}{\ln B} = \frac{\kappa}{c_1}(\ln N)^{\beta - \alpha}(\ln\ln N)^{\alpha - \beta}$。取对数有 $\ln u = (\beta - \alpha + o(1))\ln\ln N$，从而

$$
\ln\bigl(\rho(u)^{-1}\bigr) = (1+o(1)) u\ln u
  = \frac{\kappa(\beta - \alpha)}{c_1}(\ln N)^{\beta-\alpha}(\ln\ln N)^{1-(\beta-\alpha)}.
$$

筛取 $O(B)$ 条关系需耗费 $B/\rho(u)$ 次检验，与消元代价 $B^2$ 平衡要求 $\rho(u)^{-1} = B$（至多差多项式因子），即指数匹配 $\beta - \alpha = \alpha \implies \alpha = \beta/2$，且系数匹配 $\frac{\kappa\beta}{2 c_1} = c_1 \implies c_1 = \sqrt{\kappa\beta/2}$。代入总代价 $B^2 = \exp(2\ln B)$ 即得 $L_N[\beta/2, \sqrt{2\kappa\beta}]$（特例：二次筛法 $\beta=1, \kappa=1/2 \implies L_N[1/2, 1]$；指标演算法 $\beta=1, \kappa=1 \implies L_N[1/2, \sqrt{2}]$；在 GNFS 中取 $d = \delta(\ln N/\ln\ln N)^{1/3}$，两侧乘积规模 $\ln X \approx (\frac{2}{\delta} + c_1\delta)(\ln N)^{2/3}(\ln\ln N)^{1/3}$，对 $\delta$ 极小化得 $\delta = \sqrt{2/c_1}$ 及 $\kappa = 2\sqrt{2c_1}$，再由 $\frac{2\sqrt{2c_1}}{3c_1} = c_1$ 解得 $c_1 = (8/9)^{1/3}$ 与总复杂度 $L_N[1/3, 2c_1] = L_N[1/3, (64/9)^{1/3}]$）。 $\blacksquare$

## 5.3 离散对数：BSGS、Pohlig–Hellman 与指标演算法

与整数分解并立的另一大数论问题是循环群中的离散对数问题（DLP）：给定阶为 $m$ 的循环群 $G=\langle g\rangle$ 与目标元 $h\in G$，求唯一指数 $x\in\{0,1,\dots,m-1\}$ 使得 $g^x=h$。

> [!IMPORTANT] 定理 5.10（大步小步法（Baby-Step Giant-Step, BSGS））
> 设 $G=\langle g\rangle$ 是已知阶 $m$ 的循环群，$h\in G$。令 $b\coloneqq\lceil\sqrt{m}\rceil$，执行如下两阶段算法：
>
> 1. **小步建表**：计算 $g^0, g^1, \dots, g^{b-1}$，将映射 $g^j \mapsto j$ 存入哈希表 $T$。
> 2. **大步扫描**：计算步子 $\gamma \coloneqq g^{-b}$；对 $i=0,1,\dots,\lfloor m/b\rfloor$ 依次计算 $w_i \coloneqq h\gamma^i$ 并查表 $T$。一旦命中 $w_i = g^j$，立即输出 $x = i b + j$。
>
> 该算法必以精确结果 $x=\log_g h$ 终止，消耗 $O(\sqrt{m})$ 次群运算与 $O(\sqrt{m})$ 个群元存储空间（哈希查找均摊 $O(1)$）。

**证明.** 设 $h=g^x$，其中 $0\le x < m$。由带余除法，$x$ 可唯一表为 $x = i b + j$，其中 $0\le j < b$ 且 $0\le i = \lfloor x/b\rfloor \le \lfloor (m-1)/b\rfloor < b$。于是

$$
h (g^{-b})^i = g^{ib+j} g^{-ib} = g^j \in \{g^0, g^1, \dots, g^{b-1}\}.
$$

因为 $g$ 的阶为 $m$ 且 $b\le m$，小步元素 $g^0,\dots,g^{b-1}$ 两两互异，建表无冲突；对任意 $0\le i' < i$，指数 $x - i'b = (i-i')b + j \ge b$ 且小于 $m$，故 $w_{i'}$ 不可能落入小步表中。因此大步循环首次命中恰在 $i'=i$ 处，查表返回唯一 $j$，输出 $ib+j=x$。小步需 $b-1$ 次群乘，大步最多需 $b$ 次群乘加一次求逆，时空代价均为 $\Theta(\sqrt{m})$。 $\blacksquare$

若已知群阶 $m$ 的素因子分解，我们甚至不必直接在 $G$ 中付出 $O(\sqrt{m})$ 代价。

> [!IMPORTANT] 命题 5.11（Pohlig–Hellman 群阶分解归约）
> 设循环群 $G=\langle g\rangle$ 的阶有素因子分解 $m = \prod_{k=1}^r q_k^{e_k}$。给定 $h=g^x\in G$，则可通过将问题分解至各素数阶子群求解后再用 CRT 合并，在总计
>
> $$
> O\!\left(\sum_{k=1}^r e_k\bigl(\log m + \sqrt{q_k}\bigr)\right) \tag{5.7}
> $$
>
> 次群运算内精确求出 $x = \log_g h$。

**证明.** 首先对每个素幂因子 $q^e = q_k^{e_k}$ 单独计算 $x_k \coloneqq x\bmod q^e$。令 $m_k \coloneqq m / q^e$，并设 $g_k \coloneqq g^{m_k}$、$h_k \coloneqq h^{m_k}$，则 $g_k$ 生成 $G$ 中阶恰为 $q^e$ 的唯一子群，且 $h_k = g_k^{x_k}$。将 $x_k\in[0, q^e-1]$ 写成 $q$-进制展开：

$$
x_k = d_0 + d_1 q + d_2 q^2 + \dots + d_{e-1} q^{e-1},
  \qquad d_t\in\{0,1,\dots,q-1\}.
$$

记 $\bar{g} \coloneqq g_k^{q^{e-1}}$，其阶恰好为素数 $q$。按 $t=0,1,\dots,e-1$ 归纳求数字 $d_t$：假设已知部分和 $S_t \coloneqq \sum_{j=0}^{t-1} d_j q^j$（$S_0=0$），令余量 $u_t \coloneqq h_k g_k^{-S_t} = g_k^{d_t q^t + d_{t+1} q^{t+1} + \dots}$。将其提升至 $q^{e-1-t}$ 次幂，高于 $t$ 阶的项因指数含因子 $q^e$ 而全部消去，仅剩

$$
u_t^{q^{e-1-t}} = \bigl(g_k^{q^{e-1}}\bigr)^{d_t} = \bar{g}^{d_t}.
$$

在阶为 $q$ 的子群 $\langle\bar{g}\rangle$ 中调用定理 5.10 的 BSGS 算法，耗时 $O(\sqrt{q})$ 次群乘即唯一确定 $d_t$。每层计算 $u_t^{q^{e-1-t}}$ 需 $O(\log m)$ 次群乘，累计 $e$ 层耗费 $O(e(\log m + \sqrt{q}))$ 次群运算。对全部 $k=1,\dots,r$ 算得同余组 $x\equiv x_k\pmod{q_k^{e_k}}$ 后，由 CRT 唯一合成 $x\bmod m$，即得 (5.7)。 $\blacksquare$

#### 例 5.12（${\mathbb{F}}_{29}^\times$ 上 BSGS 与 Pohlig–Hellman 的对照计算）

取素数 $p=29$，原根 $g=2$ 生成阶 $m=28=2^2\cdot 7$ 的循环群，求解 $2^x\equiv 18\pmod{29}$。

1. **BSGS 求解**：取 $b=\lceil\sqrt{28}\rceil=6$。小步表记录 $2^0,\dots,2^5\bmod 29$ 依次为 $1,2,4,8,16,3$。大步步子 $2^{-6}\equiv 6^{-1}\equiv 5\pmod{29}$。扫描得 $w_0=18$ 未命中，$w_1=18\cdot 5=90\equiv 3\pmod{29}$ 命中 $j=5$，即得 $x=1\cdot 6+5=11$。
2. **Pohlig–Hellman 求解**：对 $q_1^{e_1}=2^2$，令 $g_1=2^7\equiv 12$（阶 $4$）、$h_1=18^7\equiv 17$、$\bar{g}_1=12^2\equiv -1$。由 $h_1^2\equiv -1=\bar{g}_1^1$ 得 $d_0=1$；再算 $(h_1 g_1^{-1})^1 \equiv 17\cdot 17\equiv -1=\bar{g}_1^1$ 得 $d_1=1$，故 $x\equiv 1+2=3\pmod 4$。对 $q_2=7$，令 $g_2=2^4=16$（阶 $7$）、$h_2=18^4\equiv 25$，在 $7$ 阶子群中求得 $16^4\equiv 25\pmod{29}$，故 $x\equiv 4\pmod 7$。由 CRT 合并 $x\equiv 3\pmod 4$ 与 $x\equiv 4\pmod 7$，立得 $x=11$。特别地，NTT 素数 $998\,244\,353$ 的群阶为 $2^{23}\cdot 7\cdot 17$，最大素因子仅 $17$，在其中离散对数可被快速求解，因而绝不可用作密码学离散对数模数。

在仅允许黑盒群运算的通用群模型下，任何离散对数算法都无法突破 $\Omega(\sqrt{m})$ 步（故 BSGS 与 Pollard-$\rho$ 在通用群中已是最优）。然而在具体有限域乘法群 ${\mathbb{F}}_p^\times=\langle g\rangle$ 中，群元素自带整数代表的唯一素因子分解结构；借助与二次筛同源的平滑数线性代数，**指标演算法**（Index Calculus）将有限域离散对数的复杂度从指数级 $O(\sqrt{p})$ 压降至亚指数级 $L_p[1/2, c]$。

> [!IMPORTANT] 命题 5.13（有限域离散对数的指标演算法（Index Calculus））
> 设 $p$ 为大素数，$g$ 为 ${\mathbb{F}}_p^\times$ 的原根，给定目标 $h\in{\mathbb{F}}_p^\times$。选定平滑界 $B$ 及素因子基 $\mathcal{B}\coloneqq\{p_1,p_2,\dots,p_k\}$（全部不超过 $B$ 的素数），执行如下两阶段算法：
>
> 1. **阶段一（构建因子基对数表，与目标 $h$ 无关）**：反复独立随机选取 $r\in\{0,\dots,p-2\}$，将最小正余数 $y\coloneqq g^r\bmod p\in[1,p-1]$ 对 $\mathcal{B}$ 试除。若 $y$ 为 $B$-平滑数，即 $y=\prod_{i=1}^k p_i^{e_i}$，便获得一条模 $p-1$ 的线性同余方程：
>
> $$
> r \equiv \sum_{i=1}^{k} e_i \log_g p_i \pmod{p-1}. \tag{5.8}
> $$
>
>   收集略多于 $k$ 条独立关系后，在环 ${\mathbb{Z}}/(p-1){\mathbb{Z}}$ 上（结合 CRT 按 $p-1$ 的素幂因子分解求解，若为安全素数 $p=2q+1$ 则直接在素域 ${\mathbb{F}}_q$ 上）作稀疏线性消元，解出因子基中全体小素数的离散对数 $\log_g p_1,\dots,\log_g p_k$。
> 2. **阶段二（单点求解 $\log_g h$）**：随机选取 $s\in\{0,\dots,p-2\}$ 并检验 $w\coloneqq h\cdot g^s\bmod p$ 是否 $B$-平滑。一旦命中分解 $w=\prod_{i=1}^k p_i^{d_i}$，立即按同态律输出
>
> $$
> \log_g h \equiv \Bigl(\sum_{i=1}^{k} d_i \log_g p_i\Bigr) - s \pmod{p-1}.
> $$
>
> 取最优平滑界 $\ln B = \frac{1}{\sqrt{2}}\sqrt{\ln p\ln\ln p}$，该算法的启发式期望运行时间为 $L_p[1/2, \sqrt{2}]$（进一步引入数域筛法思想的 NFS-DL 算法可将指数降为 $L_p[1/3, (64/9)^{1/3}]$）。

**证明.** 算法正确性直接来自指数映射 ${\mathbb{Z}}/(p-1){\mathbb{Z}}\cong {\mathbb{F}}_p^\times$ 的群同态性质：由 $h g^s \equiv \prod_{i=1}^k p_i^{d_i} = g^{\sum d_i \log_g p_i}\pmod p$，两边取以 $g$ 为底的对数立得 $\log_g h + s \equiv \sum_{i=1}^k d_i\log_g p_i\pmod{p-1}$。

渐近代价分析如下：记 $u\coloneqq \frac{\ln p}{\ln B}$。将 $g^r\bmod p$ 视作 $[1,p-1]$ 上均匀随机整数，由 Dickman 平滑概率估计，其为 $B$-平滑的概率约为 $\rho(u)\approx u^{-u}=\exp(-u\ln u)$。因子基规模 $k=\pi(B)\approx B/\ln B$。收集 $O(k)$ 条关系期望需要 $O(k/\rho(u))$ 次试除，而稀疏矩阵消元（每行非零元仅 $O(\log p)$ 个）采用块 Wiedemann 方法需 $\widetilde{O}(k^2)$ 次运算。为使两项开销渐近平衡，令 $k/\rho(u)\approx k^2$，即 $B\approx \rho(u)^{-1}\approx u^u$，取对数得 $\ln B \approx \frac{\ln p}{\ln B}\ln\!\bigl(\frac{\ln p}{\ln B}\bigr) \approx \frac{\ln p}{2\ln B}\ln\ln p$，解出 $\ln B = \bigl(\frac{1}{\sqrt{2}}+o(1)\bigr)\sqrt{\ln p\ln\ln p}$。代入 $k^2 \approx B^2 = \exp(2\ln B)$，立即给出总期望复杂度 $L_p[1/2, \sqrt{2}]$（阶段二仅需寻找 $1$ 个平滑数，代价 $O(1/\rho(u))=L_p[1/2, 1/\sqrt{2}]$，为次要项）。 $\blacksquare$

指标演算法的适用范围精确解释了现代公钥密码群的参数差异：在素域乘法群 ${\mathbb{F}}_p^\times$ 中，由于存在 $L_p[1/3, 1.923]$ 亚指数攻击，经典安全级别 $128$ 比特要求模数长达 $3072$ 比特；而在卷六第 3 章的素数阶椭圆曲线点群 $E({\mathbb{F}}_q)$ 上，由于有理点缺乏类似整数素分解的“低高度平滑因子基”，目前未发现通用的亚指数指标演算攻击，经典最优算法仍停留在 $O(\sqrt{q})$ 通用群界，故仅需 $256$ 位群阶即可达同等经典安全强度。

## 5.4 算法实现：Rust 64 位 Miller–Rabin 与 Pollard-$\rho$

### Rust 确定性 64 位 Miller–Rabin 与 Pollard-$\rho$ 分解

```rust
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn pow_mod(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64 % m;
    a %= m;
    while e > 0 {
        if e & 1 == 1 { r = mul_mod(r, a, m); }
        a = mul_mod(a, a, m);
        e >>= 1;
    }
    r
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 { let t = a % b; a = b; b = t; }
    a
}

fn mr_witness(n: u64, a: u64) -> bool {
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    let mut x = pow_mod(a, d, n);
    if x == 1 || x == n - 1 { return true; }
    for _ in 1..s {
        x = mul_mod(x, x, n);
        if x == n - 1 { return true; }
    }
    false
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 { return false; }
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &BASES {
        if n == p { return true; }
        if n % p == 0 { return false; }
    }
    BASES.iter().all(|&a| mr_witness(n, a))
}

fn pollard_rho(n: u64) -> u64 {
    if n % 2 == 0 { return 2; }
    for c in 1u64..100 {
        let f = |x: u64| (mul_mod(x, x, n) + c) % n;
        let (mut x, mut y, mut d) = (2u64, 2u64, 1u64);
        while d == 1 {
            x = f(x);
            y = f(f(y));
            let diff = if x > y { x - y } else { y - x };
            d = gcd(diff, n);
        }
        if d != n { return d; }
    }
    n
}

fn factorize(n: u64, out: &mut Vec<u64>) {
    if n <= 1 { return; }
    if is_prime_u64(n) { out.push(n); return; }
    let d = pollard_rho(n);
    factorize(d, out);
    factorize(n / d, out);
}

fn main() {
    let units: Vec<u64> = (1..561).filter(|&x| gcd(x, 561) == 1).collect();
    let liars = units.iter().filter(|&&x| mr_witness(561, x)).count();
    assert_eq!((units.len(), liars), (320, 10));
    let m61 = (1u64 << 61) - 1;
    assert!(is_prime_u64(m61) && !is_prime_u64(561) && !is_prime_u64(1729));
    let big: u64 = 1_000_000_007 * 1_000_000_009;
    let mut f_big = Vec::new();
    factorize(big, &mut f_big);
    f_big.sort();
    assert_eq!(f_big, vec![1_000_000_007, 1_000_000_009]);
    println!("561 units={}, strong liars={}, big={:?}", units.len(), liars, f_big);
}
```

> [!NOTE] 多维视角与跨卷贯通：素性、分解、离散对数与密码安全
> 1. **与卷六代数与算术几何的界面**：第 1 章 Dedekind 整环与第 4 章多项式结式/整基直接驱动 GNFS 双侧平滑筛选；第 3 章椭圆曲线点群 $E({\mathbb{F}}_q)$ 因缺乏低高度平滑因子基而免疫于经典指标演算攻击，使 ECDLP 安全参数仅需 $256$ 位。
> 2. **与卷九计算理论的双向接口**：快速多项式乘法与有限域 NTT 引擎见卷九第 16 章；基于大整数分解（RSA）、有限域/椭圆曲线离散对数（DH/Schnorr）及抗量子格难题（LWE）的现代密码协议见卷九第 18–19 章。

## 本章习题

1. **5.1** **[基础]**  证明 $N=1729=7\cdot 13\cdot 19$ 是 Carmichael 数；再取底数 $a=2$ 手动执行 Miller–Rabin 检验（$1728=2^6\cdot 27$），不仅证伪其素性，且从平方链中直接提取 $1729$ 的非平凡因子。
2. **5.2** **[进阶]**  设 $p$ 为奇素数，证明 ${\mathbb{F}}_p^\times$ 中的二次剩余构成指数为 $2$ 的子群（恰有 $(p-1)/2$ 个非零平方），进而证明 Euler 判别准则 $a^{(p-1)/2}\equiv \left(\frac{a}{p}\right)\pmod p$；最后证明当 $p\equiv 3\pmod 4$ 时，对二次剩余 $a$，$x=a^{(p+1)/4}$ 确为其模 $p$ 平方根，并说明为何该闭式在 $p\equiv 1\pmod 4$ 时失效。
3. **5.3** **[挑战]**  设 $N=p_1 p_2\cdots p_r$（$r\ge 2$）为无平方因子奇合数，记 $N-1=2^h t$ 与 $p_i-1=2^{h_i}t_i$（$t,t_i$ 皆为奇数），令 $g\coloneqq\min\{h,h_1,\dots,h_r\}$。证明 Miller–Rabin 强伪素数底数集的精确基数公式（Monier–Rabin 公式）：

$$
|L'_N| = \left(1 + \frac{2^{rg}-1}{2^r-1}\right)\prod_{i=1}^r \gcd(t, t_i),
$$

  并用该公式分别验算 $N=561$ 与 $N=1729$ 的精确强伪素数个数及比例。
4. **5.4** **[编程]**  编写自包含 Rust 程序：实现定理 5.1 的 Tonelli–Shanks 模平方根算法、定理 5.10 的 BSGS 以及命题 5.11 的 Pohlig–Hellman 离散对数算法；在 NTT 素数 $P=998\,244\,353$（$P-1=2^{23}\cdot 7\cdot 17$，原根 $g=3$）上，分别求 $a=2$ 模 $P$ 的平方根与目标 $h=123\,456\,789$ 的离散对数 $x=\log_3 h$，并与直接模幂回代核验。
5. **5.5** **[进阶]**  对合数 $N = 105 = 3\cdot 5\cdot 7$（$r = 3$）取 $v = 1$，枚举 ${\mathbb{Z}}_{105}^\times$ 中满足 $u^2 \equiv 1 \pmod{105}$ 的全部 $8$ 个解，逐一计算 $\gcd(u - 1, 105)$ 与 $\gcd(u + 1, 105)$，核验命题 5.9(1) 的拆分概率 $1 - 2^{-(3-1)} = 3/4$；再验证在 $N = 27$（单素数幂 $r = 1$）处平方同余无法产生非平凡分解。
6. **5.6** **[挑战]**  利用 Nair 初等积分 $I_M \coloneqq \int_0^1 x^M(1-x)^M\,\mathrm{d} x$ 证明对一切整数 $L \ge 7$ 均有 $\operatorname{lcm}(1, 2, \dots, L) \ge 2^L$（提示：先证 $I_M = \frac{1}{(2M+1)\binom{2M}{M}}$，再证对任意 $M \ge 1$，积分 $\int_0^1 x^M(1-x)^M\,\mathrm{d} x$ 乘以 $\operatorname{lcm}(1,\dots,2M+1)$ 为正整数），进而核验引理 5.7 中 $Q < P_L$ 的界。
