# 第 17 章 代数与数论算法引擎

> [!TIP] 从多项式乘法到算术困难性：代数算法的双翼
> 现代计算理论与密码系统依托两类相辅相成的代数方法：一方面将高次多项式与大整数乘法加速至近线性时间，另一方面刻画整数分解与离散对数的算法边界，为安全参数提供定量尺度。
>
> 1. **有限域求值与精确蝶形**：用系数表示计算两个 $n$ 次多项式乘积需要 $O(n^2)$ 次运算；若改在 $2n$ 个**求值点**上记录函数值，乘积便化简为 $O(n)$ 次逐点相乘。在复平面 ${\mathbb{C}}$ 上借助单位根做快速 Fourier 变换会引入浮点舍入误差，而在素数有限域 $\mathbb{F}_p$（满足 $n\mid p-1$）中选取本原单位根，便能在零舍入误差下完成 $O(n\log n)$ 精确卷积。
> 2. **群结构中的素性判别**：Fermat 小定理给出的 $a^{N-1}\equiv 1\pmod N$ 存在无穷多合数反例（Carmichael 数），根源在于仅检测了乘法群的指数而未检测平方根的唯一性。将平方链中“首次出现 $1$ 之前必经 $-1$”的域性质纳入检验，即可在单轮将奇合数的漏判率压至至多 $1/4$。
> 3. **指数碰撞与群阶分解**：在抽象循环群中，把未知指数写成 $b$-进制两位形式，能以 $O(\sqrt{m})$ 步碰撞替代 $O(m)$ 穷举；若群阶可分解为小素数幂，Pohlig–Hellman 算法进一步把困难度降到最大素因子的平方根，这直接决定了密码群为何必须选取大素数阶子群。
>
> 本章系统建立上述三类代数与数论算法及其完整证明，并用 Rust 实现零依赖的迭代数论变换、确定性素性判定与大合数分解程序。

## 17.1 Cooley–Tukey FFT 与有限域原根 NTT

离散 Fourier 变换的代数本质并不依赖复数的解析拓扑，而只要求底环 $R$ 中存在本原 $n$ 次单位根且 $n$ 可逆。回忆卷三·第 7 章，有限域 $\mathbb{F}_p$ 的非零元乘法群 $\mathbb{F}_p^\times$ 是阶为 $p-1$ 的循环群，设 $g$ 为其生成元（原根）；只要 $n\mid (p-1)$，元素 $\omega \coloneqq g^{(p-1)/n}$ 的乘法阶恰好等于 $n$。

> [!NOTE] 定义 17.1（本原单位根与数论变换）
> 设 $R$ 为含幺交换环（本章主要取 ${\mathbb{C}}$ 或素域 $\mathbb{F}_p$），正整数 $n$ 在 $R$ 中可逆（即 $n\cdot 1_R\in R^\times$）。称 $\omega\in R^\times$ 为**本原 $n$ 次单位根**（primitive $n$-th root of unity），若满足 $\omega^n = 1$ 且对任意 $1\le d < n$ 均有 $\omega^d - 1\in R^\times$（在域中这等价于 $\omega$ 的乘法阶恰为 $n$）。对向量 $a=(a_0,a_1,\dots,a_{n-1})\in R^n$（对应多项式 $A(X)=\sum_{j=0}^{n-1} a_j X^j$），定义其**数论变换**（Number Theoretic Transform, NTT；在 ${\mathbb{C}}$ 上即离散 Fourier 变换 DFT）$\widehat{a}=\mathrm{NTT}_{n,\omega}(a)\in R^n$ 为
>
> $$
> \widehat{a}_k \coloneqq A(\omega^k) = \sum_{j=0}^{n-1} a_j \omega^{jk},
>   \qquad k = 0, 1, \dots, n-1. \tag{17.1}
> $$
>
> （注：本节按多项式求值惯例取正指数 $\omega^{+jk}$，与卷六·第 6 章复数 FFT 的负指数 $\omega_N^{-kn}$ 互为共轭。）进一步，定义 $a,b\in R^n$ 的**循环卷积** $c = a \star_n b\in R^n$ 为商环 $R[X]/(X^n-1)$ 中的乘积系数：
>
> $$
> c_m \coloneqq \sum_{\substack{0\le i,j<n \\ i+j\equiv m\pmod n}} a_i b_j,
>   \qquad m = 0, 1, \dots, n-1.
> $$

> [!IMPORTANT] 定理 17.2（NTT 正交反演与循环卷积定理）
> 设 $\omega\in R^\times$ 是本原 $n$ 次单位根且 $n\in R^\times$。则：
>
> 1. **正交性**：对任意整数 $r$，**等比和**满足
>
> $$
> \sum_{k=0}^{n-1} \omega^{rk} =
>     \begin{cases}
>       n, & n\mid r, \\
>       0, & n\nmid r.
>     \end{cases} \tag{17.2}
> $$
> 2. **反演公式**：变换 $\mathrm{NTT}_{n,\omega}$ 为 $R$-模自同构，其逆变换由 $\omega^{-1}$ 与归一化因子 $n^{-1}$ 给出：
>
> $$
> a_j = n^{-1}\sum_{k=0}^{n-1} \widehat{a}_k \omega^{-jk},
>     \qquad j = 0, 1, \dots, n-1. \tag{17.3}
> $$
> 3. **循环卷积定理**：若 $c = a\star_n b$，则对所有 $0\le k<n$ 均有 $\widehat{c}_k = \widehat{a}_k \widehat{b}_k$。换言之，$\mathrm{NTT}_{n,\omega}$ 诱导环同构 $R[X]/(X^n-1)\cong R^n$。

**证明.** (1) 若 $n\mid r$，则 $\omega^r = 1$，故求和项全为 $1$，和为 $n$。若 $n\nmid r$，记 $d = r\bmod n\in\{1,\dots,n-1\}$，则 $(\omega^d - 1)\sum_{k=0}^{n-1}\omega^{dk} = \omega^{dn}-1 = (\omega^n)^d - 1 = 0$。由本原根定义，$\omega^d - 1\in R^\times$ 可约去，立得 $\sum_{k=0}^{n-1}\omega^{rk} = 0$。

(2) 将 (17.1) 代入 (17.3) 右端并交换求和次序，应用 (17.2)：

$$
n^{-1}\sum_{k=0}^{n-1}\Bigl(\sum_{i=0}^{n-1} a_i \omega^{ik}\Bigr)\omega^{-jk}
  = n^{-1}\sum_{i=0}^{n-1} a_i \sum_{k=0}^{n-1}\omega^{(i-j)k}
  = n^{-1}\cdot n a_j = a_j.
$$

(3) 在多项式环 $R[X]$ 中，$A(X)B(X) = C(X) + Q(X)(X^n-1)$，其中 $C(X)=\sum_{m=0}^{n-1} c_m X^m$。代入求值点 $X=\omega^k$，因 $(\omega^k)^n - 1 = 0$，商式项完全消去，得 $\widehat{c}_k = C(\omega^k) = A(\omega^k)B(\omega^k) = \widehat{a}_k\widehat{b}_k$。由于 $\mathrm{NTT}_{n,\omega}$ 既双射又保加乘，它正是中国剩余同构 $R[X]/(X^n-1)\cong \prod_{k=0}^{n-1} R[X]/(X-\omega^k)\cong R^n$。 $\blacksquare$

当 $n=2^s$ 为 $2$ 的幂时，求值点集 $\{1,\omega,\dots,\omega^{n-1}\}$ 的平方恰折半为 $\{\omega^{2k}\}_{k=0}^{n/2-1}$，由此产生著名的 Cooley–Tukey 分治与原地迭代算法。

> [!IMPORTANT] 定理 17.3（Cooley–Tukey 递归与迭代位反转蝶形）
> 设 $n = 2^s$（$s\ge 1$），$\omega\in R^\times$ 是本原 $n$ 次单位根（在域中只需验证 $\omega^{n/2}=-1$）。将多项式 $A(X)$ 按下标奇偶拆分为 $A(X)=A_{\mathrm{e}}(X^2)+X A_{\mathrm{o}}(X^2)$，其中 $A_{\mathrm{e}}, A_{\mathrm{o}}$ 次数小于 $n/2$。则对每个 $0\le k < n/2$，成立**蝶形关系**：
>
> $$
> \begin{aligned}
>   A(\omega^k)       &= A_{\mathrm{e}}(\omega^{2k}) + \omega^k A_{\mathrm{o}}(\omega^{2k}), \\
>   A(\omega^{k+n/2}) &= A_{\mathrm{e}}(\omega^{2k}) - \omega^k A_{\mathrm{o}}(\omega^{2k}).
> \end{aligned} \tag{17.4}
> $$
>
> 进一步，定义 $s$ 位**位反转置换** $\mathrm{rev}_s\!\left(\sum_{t=0}^{s-1} b_t 2^t\right) \coloneqq \sum_{t=0}^{s-1} b_t 2^{s-1-t}$。先按 $a_j \mapsto a_{\mathrm{rev}_s(j)}$ 重排输入数组，再对步长 $L=2,4,\dots,n$ 自底向上原地执行 (17.4) 的旋转蝶形合并，可在 $O(n\log n)$ 次环运算与 $O(1)$ 额外空间内精确计算 $\mathrm{NTT}_{n,\omega}(a)$。

**证明.** 因 $\omega$ 是本原 $n$ 次单位根且 $n$ 为偶数，$(\omega^{n/2}-1)(\omega^{n/2}+1)=\omega^n-1=0$；在域中由 $\omega^{n/2}\neq 1$ 立即推出 $\omega^{n/2}=-1$（在一般交换环中假设 $\omega^{n/2}=-1$ 即可）。于是对 $0\le k < n/2$ 有 $\omega^{k+n/2} = -\omega^k$，从而 $(\omega^{k+n/2})^2 = \omega^{2k}$，代入 $A(X)=A_{\mathrm{e}}(X^2)+X A_{\mathrm{o}}(X^2)$ 立即得到 (17.4)。注意到 $\omega^2$ 是本原 $(n/2)$ 次单位根，两半子问题结构完全相同，故总运算量满足 $T(n)=2T(n/2)+\Theta(n)$，由主定理得 $T(n)=\Theta(n\log n)$。

关于迭代位反转的正确性，对层数 $s$ 归纳。在递归顶层，所有偶数下标（二进制最低位 $b_0=0$）进入左半树，所有奇数下标（$b_0=1$）进入右半树；次层再按 $b_1$ 分入左半或右半，依此类推。因此叶节点从左到右排列的原始下标，恰好是把 $(b_{s-1},\dots,b_1,b_0)$ 倒序读作 $(b_0,b_1,\dots,b_{s-1})$ 所对应的位置 $\mathrm{rev}_s(j)$。由于 $\mathrm{rev}_s$ 是对合置换（$\mathrm{rev}_s\circ\mathrm{rev}_s=\mathrm{id}$），预先将下标 $j<\mathrm{rev}_s(j)$ 的元素原地互换，即令长度为 $1$ 的叶块各就各位；随后在第 $r$ 阶段（$L=2^r$）相邻两段长为 $L/2$ 的数组恰好存着对应的偶、奇子变换，用 $L$ 次单位根 $\omega_L = \omega^{n/L}$ 原地覆盖成 $(u+w\cdot v,\, u-w\cdot v)$，至 $L=n$ 即得完整 $\mathrm{NTT}_{n,\omega}(a)$。 $\blacksquare$

若要计算两个长度分别为 $n_a, n_b$ 的序列之**普通卷积**（非循环多项式乘法 $A(X)B(X)\in R[X]$），乘积最高次数为 $n_a + n_b - 2$，必须采用**补零**（zero padding）将两序列末尾补 $0$ 至满足 $n \ge n_a + n_b - 1$ 的最小 $2$ 的幂，以免高次项经 $X^n\equiv 1$ 折回污染低次系数。

在后量子环格密码（见第 20 章）中，核心多项式运算大多发生在分圆商环 $\mathbb{F}_p[X]/(X^n+1)$（$n=2^s$）内，其乘积称为**负包裹卷积**（negacyclic convolution）：凡次数 $i+j\ge n$ 的项须变号折回至 $X^{i+j-n}$。若按普通卷积先补零至 $2n$ 再取余，空间与时间均翻倍；借助本原 $2n$ 次单位根，可将长度严格压缩回 $n$。

> [!IMPORTANT] 命题 17.4（基于 $\psi$-扭转的 $n$ 点负包裹卷积）
> 设素数 $p$ 满足 $2n\mid (p-1)$（$n=2^s$），$\psi\in\mathbb{F}_p^\times$ 为本原 $2n$ 次单位根，记 $\omega \coloneqq \psi^2$（故 $\psi^n=-1$ 且 $\omega$ 为本原 $n$ 次单位根）。对 $A(X)=\sum_{j=0}^{n-1} a_j X^j$ 与 $B(X)=\sum_{j=0}^{n-1} b_j X^j$，定义扭转向量 $\tilde{a}_j \coloneqq a_j \psi^j$、$\tilde{b}_j \coloneqq b_j \psi^j$，计算 $n$ 点循环卷积 $\tilde{c} \coloneqq \mathrm{NTT}_{n,\omega}^{-1}\bigl(\mathrm{NTT}_{n,\omega}(\tilde{a})\odot \mathrm{NTT}_{n,\omega}(\tilde{b})\bigr)$（$\odot$ 为逐点乘积），再作逆扭转 $c_j \coloneqq \tilde{c}_j \psi^{-j}$。则 $C(X)=\sum_{j=0}^{n-1} c_j X^j$ 恰好等于 $A(X)B(X)\bmod (X^n+1)$。

**证明.** 注意到多项式 $\widetilde{A}(X)\coloneqq\sum_{j=0}^{n-1} \tilde{a}_j X^j = A(\psi X)$。映射 $\Phi:\mathbb{F}_p[X]/(X^n+1)\to \mathbb{F}_p[Y]/(Y^n-1)$ 由 $X\mapsto \psi Y$ 诱导，因 $(\psi Y)^n + 1 = \psi^n Y^n + 1 = -(Y^n-1)\equiv 0\pmod{Y^n-1}$，故 $\Phi$ 是良定义的环同态；又 $\psi\in\mathbb{F}_p^\times$，其逆映射为 $Y\mapsto \psi^{-1}X$，故 $\Phi$ 为环同构。因此 $\widetilde{C}(Y) \equiv \widetilde{A}(Y)\widetilde{B}(Y)\pmod{Y^n-1}$ 经逆同构映回得 $C(X)=\widetilde{C}(\psi^{-1}X)=\sum_{j=0}^{n-1}\tilde{c}_j \psi^{-j} X^j \equiv A(X)B(X)\pmod{X^n+1}$。实质上，这等价于在 $X^n+1$ 的全部 $n$ 个单根 $\psi\omega^0,\psi\omega^1,\dots,\psi\omega^{n-1}$ 上直接求值并反演。 $\blacksquare$

#### 例 17.5（$\mathbb{F}_{17}[X]/(X^4+1)$ 上的四点负包裹卷积）

取 $p=17, n=4$，$A(X)=1+2X+3X^3$，$B(X)=2+X+4X^2+X^3$。先手算普通乘积 $A(X)B(X)=2+5X+6X^2+15X^3+5X^4+12X^5+3X^6$，将 $X^4\equiv -1$ 代入得模 $X^4+1$ 余式 $(-3,-7,3,15)\equiv (14,10,3,15)\pmod{17}$（对比普通循环卷积则把后三项相加，常数项变为 $2+5=7$）。现用命题 17.4：在 $\mathbb{F}_{17}^\times$ 中 $\psi=2$ 满足 $2^4=16\equiv -1$，故 $\omega=4$ 为本原 $4$ 次根。扭转得 $\tilde{a}=(1,4,0,7)$、$\tilde{b}=(2,2,16,8)$；四点 NTT 给出 $\widehat{\tilde{a}}=(12,6,7,13)$、$\widehat{\tilde{b}}=(11,13,8,10)$，逐点相乘模 $17$ 得 $(13,10,5,11)$；以 $\omega^{-1}=13$、$4^{-1}=13$ 逆变换并逐项乘 $\psi^{-j}\in(1,9,13,15)$，精确还原 $(14,10,3,15)$。在工程应用中，素数 $P=998\,244\,353=119\cdot 2^{23}+1$ 拥有原根 $g=3$，可直接支持长度高达 $2^{23}$ 的循环卷积与高达 $2^{22}$ 的负包裹卷积。

若待求的是整数环 ${\mathbb{Z}}[X]$ 上的精确卷积（系数可能超出单个 $32$ 位 NTT 素数），则需组合多个 NTT 模数并用**中国剩余定理**（Chinese Remainder Theorem, CRT）重建整数系数。

> [!IMPORTANT] 命题 17.6（多模数 CRT 整数卷积重建）
> 设 $a,b\in{\mathbb{Z}}^n$ 的普通卷积精确系数满足 $|c_m|\le B$（若输入绝对值至多 $H$ 且较短序列长 $r$，可取 $B = rH^2$）。选取两两互素且均支持所需变换长度的 NTT 素数 $p_1,\dots,p_k$，满足总模数 $M\coloneqq\prod_{i=1}^k p_i > 2B$。在各 $\mathbb{F}_{p_i}$ 内分别用 NTT 算得余数 $c_m^{(i)} \equiv c_m\pmod{p_i}$，则由 CRT 在模 $M$ 的唯一**剩余类** $u_m \in [0, M-1]$ 处取居中代表元
>
> $$
> c_m =
>   \begin{cases}
>     u_m, & u_m \le M/2, \\
>     u_m - M, & u_m > M/2,
>   \end{cases}
> $$
>
> 必无歧义恢复精确带符号整数系数 $c_m$。

**证明.** 由 CRT，$c_m$ 在 ${\mathbb{Z}}/M{\mathbb{Z}}$ 中的剩余类由 $(c_m^{(1)},\dots,c_m^{(k)})$ 唯一确定。因 $[-B, B]$ 长度为 $2B < M$，该闭区间内任意两不同整数之差的绝对值至多 $2B < M$，不可能模 $M$ 同余。故满足 $u_m\equiv c_m\pmod M$ 且落在 $(-M/2, M/2]$ 内的居中代表元唯一且必等于 $c_m$。实际计算常选取三个 $30$ 位 NTT 素数（如 $998\,244\,353$、$1\,004\,535\,809$、$469\,762\,049$，乘积 $M\approx 4.7\times 10^{26}$），并用 Garner 混合基表示逐模合并以避免大整数显式除法。 $\blacksquare$

## 17.2 模幂、二次剩余与素性判定

数论算法的基础原语是高效模幂运算。对任意结合幺半群（如 ${\mathbb{Z}}_N$ 乘法、矩阵环或椭圆曲线群）中的元素 $a$ 与非负整数指数 $e=\sum_{j=0}^{L-1} e_j 2^j$（$e_j\in\{0,1\}$），**重复平方**（repeated squaring）通过递推 $a^{2^{j+1}}=(a^{2^j})^2$ 并在 $e_j=1$ 时累乘，仅需至多 $2\lfloor\log_2 e\rfloor$ 次群运算即算得 $a^e$；在 ${\mathbb{Z}}_N$ 中位复杂度为 $O(\log e\cdot M(\log N))$，其中 $M(b)$ 为 $b$ 位整数乘法代价。

利用重复平方可在多项式时间内判定有限域中的平方元素并求其平方根。设 $p$ 为奇素数，定义**Legendre 符号**：对 $p\nmid a$，若存在 $x$ 使 $x^2\equiv a\pmod p$（称 $a$ 为二次剩余）则 $\left(\frac{a}{p}\right)\coloneqq1$，否则 $\left(\frac{a}{p}\right)\coloneqq-1$；规定 $\left(\frac{0}{p}\right)\coloneqq0$。由 Euler 判别准则，$\left(\frac{a}{p}\right)\equiv a^{(p-1)/2}\pmod p$。当 $p\equiv 3\pmod 4$ 时，$x=a^{(p+1)/4}$ 直接满足 $x^2=a^{(p+1)/2}=a\cdot a^{(p-1)/2}\equiv a\pmod p$；而当 $p\equiv 1\pmod 4$ 时，需系统消去 $p-1$ 中的 $2$-进因子。

> [!IMPORTANT] 定理 17.7（Tonelli–Shanks 模平方根算法）
> 设 $p$ 为奇素数，写 $p-1 = 2^s q$（$q$ 为奇数，$s\ge 1$），给定二次剩余 $a\in\mathbb{F}_p^\times$ 与任一二次非剩余 $z\in\mathbb{F}_p^\times$。初始化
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
> 算法至多循环 $s-1$ 轮必然终止，且终止时满足 $R^2 \equiv a\pmod p$；在给定非剩余 $z$ 后总计消耗 $O(\log p + s^2)$ 次 $\mathbb{F}_p$ 乘法。

**证明.** 通过循环不变量证明正确性与终止性。我们断言每轮开始时恒成立三条性质：(i) $R^2 \equiv a t\pmod p$；(ii) $c$ 的乘法阶恰好为 $2^m$（即 $c^{2^{m-1}}\equiv -1$）；(iii) $t^{2^{m-1}}\equiv 1\pmod p$。

初始时，$R^2 = a^{q+1} = a\cdot t$ 满足 (i)。因 $z$ 是二次非剩余，Euler 准则给出 $c^{2^{s-1}} = z^{2^{s-1}q} = z^{(p-1)/2} \equiv -1\pmod p$，故 $\operatorname{ord}(c)=2^s=2^m$，满足 (ii)。因 $a$ 是二次剩余，$t^{2^{s-1}}=a^{(p-1)/2}\equiv 1\pmod p$，满足 (iii)。

若某轮开始时 $t\neq 1$，由 (iii) 知 $t$ 的乘法阶为 $2^i$ 且满足 $1\le i\le m-1$，故算法必然找到唯一的最小 $i\in\{1,\dots,m-1\}$ 使得 $t^{2^i}\equiv 1$ 且 $t^{2^{i-1}}\equiv -1$。由于 $b = c^{2^{m-i-1}}$，更新后的 $c' \coloneqq b^2 = c^{2^{m-i}}$ 满足 $(c')^{2^{i-1}} = c^{2^{m-1}}\equiv -1$，故 $\operatorname{ord}(c')=2^i=2^{m'}$，保持 (ii)。进一步，$(R')^2 = (Rb)^2 = R^2 b^2 \equiv a (t b^2) = a t'$，保持 (i)。最后，由 $t^{2^{i-1}}\equiv -1$ 与 $(b^2)^{2^{i-1}} = (c')^{2^{i-1}}\equiv -1$，立得 $(t')^{2^{i-1}} = t^{2^{i-1}}(b^2)^{2^{i-1}}\equiv (-1)(-1) = 1$，保持 (iii)。

每轮严格满足 $1\le m' = i < m$，因此 $m$ 严格递减，至多经 $s-1$ 轮必达 $t=1$；此时由 (i) 得 $R^2\equiv a\cdot 1 = a\pmod p$。随机均匀采样 $z\in\mathbb{F}_p^\times$ 每次命中非剩余的概率为 $1/2$，期望 $2$ 次即可完成准备；主循环内寻 $i$ 与算 $b$ 每轮至多 $O(m)$ 次平方，累计 $O(s^2)$ 次乘法，加上初始化模幂总计 $O(\log p + s^2)$ 次域乘法。 $\blacksquare$

转向素性判定：Fermat 小定理断言若 $N$ 为素数，则所有 $a\in{\mathbb{Z}}_N^\times$ 皆满足 $a^{N-1}\equiv 1\pmod N$。然而存在无穷多合数使全部互素底数都满足此同余式，使朴素 Fermat 检验失效。

> [!NOTE] 定义 17.8（Carmichael 数）
> 称奇合数 $N$ 为**Carmichael 数**，若对一切满足 $\gcd(a,N)=1$ 的整数 $a$，恒有 $a^{N-1}\equiv 1\pmod N$（即 Fermat 伪证集合 $L_N \coloneqq \{a\in{\mathbb{Z}}_N^\times : a^{N-1}\equiv 1\pmod N\}$ 等于整个群 ${\mathbb{Z}}_N^\times$）。

> [!IMPORTANT] 引理 17.9（Carmichael 数的结构特征（Korselt 必要条件））
> 任意 Carmichael 数 $N$ 必可分解为至少三个互异奇素数之积 $N=p_1 p_2\cdots p_r$（$r\ge 3$，无平方因子），且对每个 $i=1,\dots,r$ 均有 $(p_i-1)\mid (N-1)$。

**证明.** 设 $N=\prod_{i=1}^r p_i^{e_i}$ 为素因子分解。由 CRT，群同构 ${\mathbb{Z}}_N^\times \cong \prod_{i=1}^r {\mathbb{Z}}_{p_i^{e_i}}^\times$，且因 $p_i$ 为奇素数，每个分量群 ${\mathbb{Z}}_{p_i^{e_i}}^\times$ 皆为阶 $\varphi(p_i^{e_i})=p_i^{e_i-1}(p_i-1)$ 的循环群。因此 $a^{N-1}\equiv 1\pmod N$ 对所有 $a\in{\mathbb{Z}}_N^\times$ 成立，当且仅当指数 $N-1$ 被每个循环分量的阶整除，即对一切 $i$ 有 $p_i^{e_i-1}(p_i-1)\mid (N-1)$。若某个 $e_i\ge 2$，则 $p_i\mid (N-1)$，与 $p_i\mid N$ 矛盾，故必有 $e_i=1$ 且 $(p_i-1)\mid (N-1)$。

因 $N$ 为合数，$r\ge 2$。若 $r=2$，即 $N=p_1 p_2$（$p_1 < p_2$），则 $N-1 = (p_2-1)p_1 + (p_1-1)$。由 $(p_2-1)\mid (N-1)$ 推出 $(p_2-1)\mid (p_1-1)$，但 $0 < p_1-1 < p_2-1$，矛盾。故必有 $r\ge 3$。 $\blacksquare$

为识破包括 Carmichael 数在内的全部奇合数，Miller–Rabin 检验进一步检查模 $N$ 下 $1$ 的平方根是否仅限于 $\pm 1$。设奇整数 $N>1$，写 $N-1 = 2^h t$（$t$ 奇，$h\ge 1$）。对底数 $a\in{\mathbb{Z}}_N^\times$，定义**强伪素数底数集**（strong liars）为

$$
L'_N \coloneqq \bigl\{a\in{\mathbb{Z}}_N^\times : a^t\equiv 1\ \text{或}\ \exists j\in\{0,\dots,h-1\}\text{ 使 } a^{2^j t}\equiv -1 \pmod N\bigr\}. \tag{17.5}
$$

单轮**Miller–Rabin 素性检验**随机抽取 $a\in\{1,\dots,N-1\}$，若 $\gcd(a,N)>1$ 或 $a\notin L'_N$ 则断定 $N$ 为合数，否则报告“可能素数”。

> [!IMPORTANT] 定理 17.10（Miller–Rabin 检验的错误率界 $\le 1/4$）
> 设 $N>1$ 为奇数。若 $N$ 为素数，则 $L'_N = {\mathbb{Z}}_N^\times$（零误判）；若 $N$ 为合数，则
>
> $$
> |L'_N| \le \frac{N-1}{4}. \tag{17.6}
> $$
>
> 因而独立重复 $k$ 轮后，将奇合数误判为素数的概率至多为 $4^{-k}$。

**证明.** 若 $N$ 为奇素数，则 $\mathbb{F}_N^\times$ 是阶为 $2^h t$ 的循环群，故任取 $a\in\mathbb{F}_N^\times$ 均有 $a^{2^h t}=1$。考察序列 $a^t, a^{2t}, \dots, a^{2^h t}=1$：若首项 $a^t\neq 1$，取最小 $j\in\{0,\dots,h-1\}$ 使 $(a^{2^j t})^2 = a^{2^{j+1}t} = 1$ 而 $a^{2^j t}\neq 1$；由于域中方程 $X^2-1=0$ 仅有根 $\pm 1$，必有 $a^{2^j t}=-1$，故 $a\in L'_N$。

现设 $N$ 为奇合数，分解为 $N=\prod_{i=1}^r p_i^{e_i}$，按两种情形证明 $|L'_N|\le (N-1)/4$。

**情形一：$r=1$（素数幂 $N=p^e$，$p\ge 3, e\ge 2$）**。显然 $L'_N \subseteq L_N = \operatorname{ker}(\rho_h)$，其中 $\rho_j:{\mathbb{Z}}_N^\times\to{\mathbb{Z}}_N^\times$ 是幂次映射 $x\mapsto x^{2^j t}$。由于 ${\mathbb{Z}}_{p^e}^\times$ 是阶为 $\varphi(N)=p^{e-1}(p-1)$ 的循环群，其 $(N-1)$-次幂核的大小为 $\gcd(\varphi(N), N-1) = \gcd(p^{e-1}(p-1), p^e-1) = p-1$。因 $p\ge 3$ 且 $e\ge 2$，有 $p^{e-1}+\dots+p+1\ge 3+1=4$，故

$$
|L'_N| \le p-1 = \frac{p^e-1}{p^{e-1}+\dots+1} \le \frac{N-1}{4}.
$$

**情形二：$r\ge 2$（至少两个不同奇素因子）**。由 CRT 得群同构 $\theta:{\mathbb{Z}}_N^\times\cong \prod_{i=1}^r {\mathbb{Z}}_{p_i^{e_i}}^\times$。记各循环分量阶为 $\varphi(p_i^{e_i}) = 2^{h_i} t_i$（$t_i$ 奇，$h_i\ge 1$），令 $g \coloneqq \min\{h, h_1, \dots, h_r\}\ge 1$。

我们首先断言：对任意 $a\in L'_N$，恒有 $a^{2^g t} \equiv 1\pmod N$。若 $g=h$，由 $L'_N\subseteq L_N$ 平凡成立。若 $g<h$，反设 $a^{2^g t}\not\equiv 1$，取最小 $j\in\{g,\dots,h-1\}$ 使 $a^{2^{j+1}t}\equiv 1$；按 $L'_N$ 定义必有 $a^{2^j t}\equiv -1\pmod N$。选定达到最小值的指标 $i$ 使 $h_i = g \le j$，记 $\theta(a)=(a_1,\dots,a_r)$，则分量满足 $(a_i^t)^{2^j}\equiv -1\pmod{p_i^{e_i}}$，这意味着元素 $a_i^t$ 在 ${\mathbb{Z}}_{p_i^{e_i}}^\times$ 中的乘法阶恰好为 $2^{j+1}$。但 $2^{j+1} > 2^{h_i}$ 不能整除群阶 $2^{h_i}t_i$，矛盾。断言成立。

由上述断言与 (17.5)，每个 $a\in L'_N$ 必满足 $a^{2^{g-1}t}\equiv \pm 1\pmod N$，即 $L'_N \subseteq \rho_{g-1}^{-1}(\{1,-1\})$。因为 $\rho_{g-1}$ 是群同态，陪集至多两支，故

$$
|L'_N| \le 2\,|\operatorname{ker} \rho_{g-1}|. \tag{17.7}
$$

另一方面，由循环群幂核公式，对每个 $j\in\{0,\dots,h\}$ 均有

$$
|\operatorname{ker} \rho_j| = \prod_{i=1}^r \gcd(2^{h_i}t_i,\, 2^j t)
  = \prod_{i=1}^r 2^{\min(h_i, j)}\gcd(t_i, t).
$$

因 $g\le h_i$ 对一切 $i=1,\dots,r$ 成立，将 $j$ 从 $g-1$ 增至 $g$ 时每个因子恰乘以 $2$，从而

$$
2^r |\operatorname{ker} \rho_{g-1}| = |\operatorname{ker} \rho_g| \le |\operatorname{ker} \rho_h|. \tag{17.8}
$$

联立 (17.7) 与 (17.8) 得 $|L'_N| \le 2^{-(r-1)}|\operatorname{ker} \rho_h|$。若 $r\ge 3$，则 $2^{-(r-1)}\le 1/4$，立得 $|L'_N|\le |{\mathbb{Z}}_N^\times|/4 \le (N-1)/4$。若 $r=2$，由引理 17.9 知 $N$ 不可能是 Carmichael 数，故 $\operatorname{ker}\rho_h$ 是 ${\mathbb{Z}}_N^\times$ 的真子群；由 Lagrange 定理必有 $|\operatorname{ker}\rho_h|\le |{\mathbb{Z}}_N^\times|/2$，再次得到 $|L'_N|\le \tfrac12\cdot \tfrac12 |{\mathbb{Z}}_N^\times| \le (N-1)/4$。 $\blacksquare$

#### 例 17.11（最小 Carmichael 数 $561$ 的精确强伪素数计数）

考察 $N=561=3\cdot 11\cdot 17$，有 $N-1=560=2^4\cdot 35$（$h=4, t=35$）与 $\varphi(561)=2\cdot 10\cdot 16=320$。因为 $2, 10, 16$ 全部整除 $560$，全部 $320$ 个互素底数都通过 Fermat 检验（$L_{561}={\mathbb{Z}}_{561}^\times$）。而在 Miller–Rabin 检验中，记 $a\in{\mathbb{Z}}_{561}^\times$ 在 ${\mathbb{Z}}_3^\times\times{\mathbb{Z}}_{11}^\times\times{\mathbb{Z}}_{17}^\times$ 中的像为 $(a_1,a_2,a_3)$。因 $a_1\in\{\pm 1\}$ 平方一次即恒为 $1$，对所有 $j\ge 1$ 皆有 $a_1^{2^j\cdot 35}=1\not\equiv -1\pmod 3$，故 $a\in L'_{561}$ 当且仅当 $a^{35}\equiv 1$ 或 $a^{35}\equiv -1\pmod{561}$。按循环分量解 $a_i^{35}=1$ 的解数依次为 $\gcd(35,2)=1$、$\gcd(35,10)=5$、$\gcd(35,16)=1$，共 $5$ 解；因指数 $35$ 为奇数，映射 $a\mapsto -a$ 将正号解一一映为负号 $5$ 解，故 $|L'_{561}|=10$，在 ${\mathbb{Z}}_{561}^\times$ 中通过率仅为 $10/320 = 1/32$（若在 $\{2,\dots,559\}$ 内均匀抽样并剔除 $\pm 1$，通过率为 $8/558$），远严于一般上界 $1/4$。在工程实现中，经穷举验证，仅用前 $12$ 个素底数 $\{2,3,5,7,11,13,17,19,23,29,31,37\}$ 作 Miller–Rabin 检验即可对全体 $64$ 位无符号整数实现确定性精确判素。

Miller–Rabin 检验对素数零误判、对奇合数单侧误判率不超过 $1/4$，由此确立了 $\mathrm{PRIMES}\in\mathsf{coRP}\subseteq\mathsf{BPP}$；在广义 Riemann 猜想下测试前 $O(\log^2 N)$ 个底数即可去随机化。真正无条件确立 $\mathrm{PRIMES}\in\mathsf{P}$ 的里程碑则是基于多项式环 Fermat 恒等式的**AKS 素性检验**。

> [!IMPORTANT] 命题 17.12（多项式 Fermat 判准与 AKS 确定性多项式骨架）
> 设 $N\ge 2$ 且整数 $a$ 满足 $\gcd(a,N)=1$。则在环 ${\mathbb{Z}}_N[X]$ 中成立多项式恒等式
>
> $$
> (X + a)^N \equiv X^N + a \pmod N \tag{17.9}
> $$
>
> 当且仅当 $N$ 为素数。

**证明.** 若 $N$ 为素数，对一切 $1\le k \le N-1$，二项系数 $\binom{N}{k}=\frac{N!}{k!(N-k)!}$ 分子含素因子 $N$ 而分母不含，故 $N\mid\binom{N}{k}$；又由 Fermat 小定理 $a^N\equiv a\pmod N$，展开 $(X+a)^N$ 即得 (17.9)。

反之，设 $N$ 为合数，取其任一素因子 $\ell < N$，设 $\ell^e \| N$（即 $\ell^e\mid N$ 但 $\ell^{e+1}\nmid N$）。考察 $(X+a)^N$ 中 $X^\ell$ 项的系数 $\binom{N}{\ell} a^{N-\ell}$。注意到

$$
\binom{N}{\ell} = \frac{N}{\ell}\cdot\frac{(N-1)(N-2)\cdots(N-\ell+1)}{(\ell-1)!}.
$$

分子后一因子中的 $\ell-1$ 个整数模 $\ell$ 依次同余于 $-1,-2,\dots,-(\ell-1)$，皆不被 $\ell$ 整除，故 $\binom{N}{\ell}$ 的 $\ell$-进赋值恰好为 $e-1$，从而 $\ell^e\nmid \binom{N}{\ell}$。又 $\gcd(a,N)=1$ 保证 $\ell\nmid a^{N-\ell}$，因此 $X^\ell$ 项系数模 $N$ 非零，(17.9) 必不成立。 $\blacksquare$

直接检验 (17.9) 需比较 $N+1$ 个系数，对输入位长 $\ell=\lceil\log_2 N\rceil$ 仍是指数时间。AKS 算法通过三步将检验压缩至多项式时间：(1) 先用二分根检验排除完全幂 $N=a^b$（$b\ge 2$）；(2) 顺序寻找最小整数 $r>1$ 使 $N$ 在 ${\mathbb{Z}}_r^\times$ 中的乘法阶 $\operatorname{ord}_r(N) > 4\ell^2$（借助素数乘积的 Chebyshev 下界可证必存在满足 $r=O(\ell^5)$ 的好素数 $r$，若途中发现 $1<\gcd(N,r)<N$ 直接判合数）；(3) 将 (17.9) 压入小商环 ${\mathbb{Z}}_N[X]/(X^r-1)$ 中，对 $a=1,2,\dots,\lfloor 2\sqrt{r}\,\ell\rfloor+1$ 逐一用重复平方核验 $(X+a)^N \equiv X^N + a \pmod{X^r-1, N}$。其深刻之处在于反证合数无法全部通过：若合数 $N$ 通过全部同余检查，则商域 $\mathbb{F}_p[X]/(h(X))$（$p\mid N$ 为 $N$ 的任一素因子，$h$ 为 $r$-次分圆多项式的不可约因子）中由 $X+a$ 生成的乘法子群 $G$ 既因大量平移积线性独立而拥有指数下界，又因 Frobenius 自同态与 $N$-次幂诱导的有限倍数组合而受到严格上界约束，二者矛盾迫使 $N$ 必为 $p$ 的幂，与第一步无完全幂冲突。配合快速多项式乘法，AKS 算法在 $\widetilde{O}(\ell^6)$ 确定性时间内判定任意整数的素性。

> [!WARNING] 根阶退化与 Fermat 伪素数的两类常见失误
> 1. **NTT 仅检验 $\omega^n=1$ 导致变换塌缩**：若对 $n=2^s$ 误取 $\omega=1$（或任何阶严格整除 $n/2$ 的根，如 $n=4$ 时在 $\mathbb{F}_{17}$ 中取 $\omega=16=-1$），虽然满足 $\omega^n=1$，却违背本原根条件 $\omega^{n/2}=-1$。此时范德蒙矩阵降秩，例如在 $\mathbb{F}_{17}$ 中用 $\omega=-1$ 变换向量 $(1,0,-1,0)$ 得到全零向量 $(0,0,0,0)$，反演完全失效。此外，在命题 17.4 的负包裹卷积中，若遗漏最终逐项乘以 $\psi^{-j}$ 的逆扭转，常数项看似正确而高次项全部偏移。
> 2. **混淆 Fermat 检验与 Miller–Rabin 检验**：对 Carmichael 数 $561$ 或 $1729$，无论随机尝试多少个互素底数，Fermat 检验的错误率恒为 $100\%$，根本无法靠重复抽样放大成功率；唯有引入平方链的非平凡平方根检查，才能得到与输入结构无关的统一上界 $1/4$。

## 17.3 整数分解与离散对数算法

当素性检验确认 $N$ 为合数后，寻找非平凡因子在计算上远比判素困难。绝大多数现代整数分解算法围绕两条机制展开：未知素因子模下的伪随机碰撞，以及构造非平凡的平方同余 $u^2\equiv v^2\pmod N$（$u\not\equiv \pm v\pmod N \implies 1 < \gcd(u-v, N) < N$）。

**Pollard-$\rho$ 整数分解**利用模未知素因子 $p\mid N$ 的生日碰撞。选取简单多项式迭代 $f(x)\coloneqq x^2+c\bmod N$（$c\notin\{0,-2\}$）并令 $x_{k+1}=f(x_k)$。虽然无法直接观测 $x_k\bmod p$，但每当 $x_i\equiv x_j\pmod p$ 而 $x_i\not\equiv x_j\pmod N$ 时，$\gcd(|x_i-x_j|, N)$ 即暴露因子 $p$ 的倍数。将 $f$ 在 ${\mathbb{Z}}_p$ 上视作随机映射，由生日悖论启发式分析，序列在约 $\sqrt{\pi p/2}=O(p^{1/2})$ 步内进入循环（形似希腊字母 $\rho$）。采用 Floyd 快慢指针（$x_k$ 与 $x_{2k}$）或 Brent 倍增步长法仅需 $O(1)$ 空间即可捕获碰撞；工程上还可将相邻 $B$ 步的差值连乘 $\prod |x_{2k}-x_k|\bmod N$ 后仅算一次 $\gcd$，大幅摊薄最大公因数开销。由于最小素因子 $p\le \sqrt{N}$，Pollard-$\rho$ 的启发式期望运行时间为 $O(N^{1/4})$ 次模乘，对 $64$ 位乃至 $80$ 位合数极快。

对大合数（如百位以上 RSA 模数），指数时间 $O(N^{1/4})$ 仍不可行，须转向基于平滑数的亚指数算法，其经典代表为**二次筛法**（Quadratic Sieve, QS）。令 $\tilde{n}\coloneqq\lfloor\sqrt{N}\rfloor$，考察二次多项式 $F(s)\coloneqq(s+\tilde{n})^2 - N$（$s=1,2,\dots,z$），显然 $F(s)\equiv (s+\tilde{n})^2\pmod N$ 且当 $z=N^{o(1)}$ 时 $F(s)=O(z N^{1/2})\approx N^{1/2}$，远小于 $N$。固定平滑界 $y$，构建因子基 $\mathcal{B} \coloneqq \{p\le y : p=2 \text{ 或 } \left(\frac{N}{p}\right)=1\}$（设 $|\mathcal{B}|=k$）。关键提速在于不必逐个试除 $F(s)$：对每个 $p\in\mathcal{B}$，用定理 17.7 的 Tonelli–Shanks 算法求出同余方程 $(s+\tilde{n})^2\equiv N\pmod p$ 的至多两个根 $r_1,r_2$，随后沿等差数列 $s\equiv r_j\pmod p$ 对数组 $v[1\dots z]$ 批量筛除（或累加 $\log p$），总筛法代价仅 $O(z\log\log y)$。收集到 $k+1$ 个 $y$-平滑关系 $F(s_i)=\prod_{p\in\mathcal{B}} p^{e_{i,p}}$ 后，将指数向量模 $2$ 放入 $\mathbb{F}_2$ 矩阵作高斯消元，必存在非空子集 $S$ 使所有素因子指数之和皆为偶数，从而得到平方同余

$$
u \coloneqq \prod_{i\in S}(s_i+\tilde{n}),
  \qquad
  v \coloneqq \prod_{p\in\mathcal{B}} p^{\frac12\sum_{i\in S} e_{i,p}},
  \qquad
  u^2 \equiv v^2 \pmod N.
$$

当 $N$ 含 $r\ge 2$ 个互异奇素因子时，随机线性相关解给出非平凡拆分（$u\not\equiv \pm v$）的概率至少为 $1-2^{-(r-1)}\ge 1/2$。按 Dickman 平滑概率估计，随机 $N^{1/2}$ 级整数为 $y$-平滑的概率约为 $\hat{\sigma} = \exp\bigl(-\tfrac14\frac{\ln N}{\ln y}\ln\ln N\bigr)$；平衡筛法代价 $k/\hat{\sigma}$ 与稀疏 $\mathbb{F}_2$ 消元代价 $\widetilde{O}(k^2)$（等价于令因子基规模 $k\approx y/\ln y$ 与 $1/\hat{\sigma}$ 平衡以极小化 $k/\hat{\sigma}$），取最优平滑界 $\ln y = \tfrac12\sqrt{\ln N\ln\ln N}$，即得亚指数复杂度

$$
L_N[1/2, 1] \coloneqq \exp\!\Bigl((1+o(1))\sqrt{\ln N\ln\ln N}\Bigr).
$$

为了系统比较亚指数分解与离散对数算法，引入统一亚指数记号

$$
L_N[\alpha, c] \coloneqq \exp\!\Bigl((c+o(1))(\ln N)^\alpha(\ln\ln N)^{1-\alpha}\Bigr),
  \qquad \alpha\in[0,1]
$$

（$\alpha=0$ 对应多项式时间，$\alpha=1$ 对应全指数时间）。二次筛法的瓶颈在于所筛数值大小始终位于 $N^{1/2}$ 量级，故无法突破 $\alpha=1/2$；而**普通数域筛法**（General Number Field Sieve, GNFS）借助卷三·第 11 章的代数整数环将待检平滑数压缩至 $N^{o(1)}$ 量级，把渐近指数推进至 $\alpha=1/3$。

> [!IMPORTANT] 命题 17.13（普通数域筛法（GNFS）与 $L_N\lbrack 1/3, (64/9)^{1/3}\rbrack$ 亚指数骨架）
> 给定大合数 $N$，普通数域筛法按以下四步在代数数域与有理整数环之间并行筛取双侧平滑关系，其启发式渐近时间复杂度为
>
> $$
> L_N\!\left[\frac{1}{3},\ \left(\frac{64}{9}\right)^{1/3}\right]
>   \approx L_N[1/3,\, 1.923]. \tag{17.10}
> $$
>
>
> 1. **多项式选择与环同态**：选取次数 $d\approx\bigl(\frac{3\ln N}{\ln\ln N}\bigr)^{1/3}$ 的首一不可约多项式 $f(X)\in{\mathbb{Z}}[X]$ 与整数 $m\approx N^{1/d}$ 使 $f(m)\equiv 0\pmod N$（例如将 $N$ 按 $m$-进制展开）。记 $\theta\in{\mathbb{C}}$ 为 $f$ 的根，数域 $K\coloneqq{\mathbb{Q}}(\theta)$ 的代数整数环为 $\mathcal{O}_K$（见卷三·第 11 章 Dedekind 整环与理想唯一分解）。映射 $\theta\mapsto m\bmod N$ 诱导出满环同态
>
> $$
> \varphi:{\mathbb{Z}}[\theta] \longrightarrow {\mathbb{Z}}/N{\mathbb{Z}},
>     \qquad
>     \sum_{j=0}^{d-1} c_j\theta^j \longmapsto \sum_{j=0}^{d-1} c_j m^j \bmod N.
> $$
> 2. **双侧平滑筛分**：选定平滑界 $B$，遍历互素整对 $(a,b)$（$b>0$），同步筛选满足以下两项条件的对：(a) *有理侧*：整数 $a - b m$ 关于有理素因子基 $\{p\le B\}$ 完全平滑；(b) *代数侧*：主理想 $(a-b\theta)\mathcal{O}_K$ 的绝对代数范数
>
> $$
> N_{K/{\mathbb{Q}}}(a - b\theta) = b^d f(a/b) \in {\mathbb{Z}}
> $$
>
>   关于一级素理想因子基 $\{(p,r) : p\le B,\ f(r)\equiv 0\pmod p\}$ 完全平滑。因 $|a|, b$ 与 $m\approx N^{1/d}$ 均远小于 $N^{1/2}$，两侧待检整数之积仅为 $\exp\bigl(O((\ln N)^{2/3}(\ln\ln N)^{1/3})\bigr) = N^{o(1)}$。
> 3. **$\mathbb{F}_2$ 线性消元与平方同余**：将每对双侧平滑关系的素因子指数（并附加少量二次特征位，以克服 $\mathcal{O}_K$ 的理想类群与单位群障碍、保证乘积成为 ${\mathbb{Z}}[\theta]$ 中元素的真实平方）排为 $\mathbb{F}_2$ 稀疏矩阵。经块 Wiedemann 或 Lanczos 消元求得非空子集 $S$，使得
>
> $$
> \prod_{(a,b)\in S}(a - bm) = x^2\in{\mathbb{Z}},
>     \qquad
>     f'(\theta)^2\prod_{(a,b)\in S}(a - b\theta) = \beta^2\in{\mathbb{Z}}[\theta]
> $$
>
>   （因子 $f'(\theta)^2$ 确保代数平方根落入子环 ${\mathbb{Z}}[\theta]\subseteq\mathcal{O}_K$）。对后式施加同态 $\varphi$，立得模 $N$ 平方同余 $\bigl(f'(m)x\bigr)^2 \equiv \varphi(\beta)^2 \pmod N$，从而由 $\gcd\bigl(f'(m)x - \varphi(\beta), N\bigr)$ 提取 $N$ 的非平凡因子。
> 4. **渐近平衡**：取平滑界 $\ln B \asymp c_0 (\ln N)^{1/3}(\ln\ln N)^{2/3}$ 并结合 $d\asymp (\frac{3\ln N}{\ln\ln N})^{1/3}$，由 Dickman 平滑概率估计 $\rho(u)\approx u^{-u}$ 平衡筛取足量关系与稀疏 $\mathbb{F}_2$ 消元（代价 $\widetilde{O}(B^2)$）两项开销，极小化后恰得常数 $(64/9)^{1/3}$ 与复杂度 (17.10)。

与整数分解并立的另一大数论问题是循环群中的离散对数问题（DLP）：给定阶为 $m$ 的循环群 $G=\langle g\rangle$ 与目标元 $h\in G$，求唯一指数 $x\in\{0,1,\dots,m-1\}$ 使得 $g^x=h$。

> [!IMPORTANT] 定理 17.14（大步小步法（Baby-Step Giant-Step, BSGS））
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

> [!IMPORTANT] 命题 17.15（Pohlig–Hellman 群阶分解归约）
> 设循环群 $G=\langle g\rangle$ 的阶有素因子分解 $m = \prod_{k=1}^r q_k^{e_k}$。给定 $h=g^x\in G$，则可通过将问题分解至各素数阶子群求解后再用 CRT 合并，在总计
>
> $$
> O\!\left(\sum_{k=1}^r e_k\bigl(\log m + \sqrt{q_k}\bigr)\right) \tag{17.11}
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

在阶为 $q$ 的子群 $\langle\bar{g}\rangle$ 中调用定理 17.14 的 BSGS 算法，耗时 $O(\sqrt{q})$ 次群乘即唯一确定 $d_t$。每层计算 $u_t^{q^{e-1-t}}$ 需 $O(\log m)$ 次群乘，累计 $e$ 层耗费 $O(e(\log m + \sqrt{q}))$ 次群运算。对全部 $k=1,\dots,r$ 算得同余组 $x\equiv x_k\pmod{q_k^{e_k}}$ 后，由 CRT 唯一合成 $x\bmod m$，即得 (17.11)。 $\blacksquare$

#### 例 17.16（$\mathbb{F}_{29}^\times$ 上 BSGS 与 Pohlig–Hellman 的对照计算）

取素数 $p=29$，原根 $g=2$ 生成阶 $m=28=2^2\cdot 7$ 的循环群，求解 $2^x\equiv 18\pmod{29}$。

1. **BSGS 求解**：取 $b=\lceil\sqrt{28}\rceil=6$。小步表记录 $2^0,\dots,2^5\bmod 29$ 依次为 $1,2,4,8,16,3$。大步步子 $2^{-6}\equiv 6^{-1}\equiv 5\pmod{29}$。扫描得 $w_0=18$ 未命中，$w_1=18\cdot 5=90\equiv 3\pmod{29}$ 命中 $j=5$，即得 $x=1\cdot 6+5=11$。
2. **Pohlig–Hellman 求解**：对 $q_1^{e_1}=2^2$，令 $g_1=2^7\equiv 12$（阶 $4$）、$h_1=18^7\equiv 17$、$\bar{g}_1=12^2\equiv -1$。由 $h_1^2\equiv -1=\bar{g}_1^1$ 得 $d_0=1$；再算 $(h_1 g_1^{-1})^1 \equiv 17\cdot 17\equiv -1=\bar{g}_1^1$ 得 $d_1=1$，故 $x\equiv 1+2=3\pmod 4$。对 $q_2=7$，令 $g_2=2^4=16$（阶 $7$）、$h_2=18^4\equiv 25$，在 $7$ 阶子群中求得 $16^4\equiv 25\pmod{29}$，故 $x\equiv 4\pmod 7$。由 CRT 合并 $x\equiv 3\pmod 4$ 与 $x\equiv 4\pmod 7$，立得 $x=11$。特别地，NTT 素数 $998\,244\,353$ 的群阶为 $2^{23}\cdot 7\cdot 17$，最大素因子仅 $17$，在其中离散对数可被快速求解，因而绝不可用作密码学离散对数模数。

在仅允许黑盒群运算的通用群模型下，任何离散对数算法都无法突破 $\Omega(\sqrt{m})$ 步（故 BSGS 与 Pollard-$\rho$ 在通用群中已是最优）。然而在具体有限域乘法群 $\mathbb{F}_p^\times=\langle g\rangle$ 中，群元素自带整数代表的唯一素因子分解结构；借助与二次筛同源的平滑数线性代数，**指标演算法**（Index Calculus）将有限域离散对数的复杂度从指数级 $O(\sqrt{p})$ 压降至亚指数级 $L_p[1/2, c]$。

> [!IMPORTANT] 命题 17.17（有限域离散对数的指标演算法（Index Calculus））
> 设 $p$ 为大素数，$g$ 为 $\mathbb{F}_p^\times$ 的原根，给定目标 $h\in\mathbb{F}_p^\times$。选定平滑界 $B$ 及素因子基 $\mathcal{B}\coloneqq\{p_1,p_2,\dots,p_k\}$（全部不超过 $B$ 的素数），执行如下两阶段算法：
>
> 1. **阶段一（构建因子基对数表，与目标 $h$ 无关）**：反复独立随机选取 $r\in\{0,\dots,p-2\}$，将最小正余数 $y\coloneqq g^r\bmod p\in[1,p-1]$ 对 $\mathcal{B}$ 试除。若 $y$ 为 $B$-平滑数，即 $y=\prod_{i=1}^k p_i^{e_i}$，便获得一条模 $p-1$ 的线性同余方程：
>
> $$
> r \equiv \sum_{i=1}^{k} e_i \log_g p_i \pmod{p-1}. \tag{17.12}
> $$
>
>   收集略多于 $k$ 条独立关系后，在环 ${\mathbb{Z}}/(p-1){\mathbb{Z}}$ 上（结合 CRT 按 $p-1$ 的素幂因子分解求解，若为安全素数 $p=2q+1$ 则直接在素域 $\mathbb{F}_q$ 上）作稀疏线性消元，解出因子基中全体小素数的离散对数 $\log_g p_1,\dots,\log_g p_k$。
> 2. **阶段二（单点求解 $\log_g h$）**：随机选取 $s\in\{0,\dots,p-2\}$ 并检验 $w\coloneqq h\cdot g^s\bmod p$ 是否 $B$-平滑。一旦命中分解 $w=\prod_{i=1}^k p_i^{d_i}$，立即按同态律输出
>
> $$
> \log_g h \equiv \Bigl(\sum_{i=1}^{k} d_i \log_g p_i\Bigr) - s \pmod{p-1}.
> $$
>
> 取最优平滑界 $\ln B = \frac{1}{\sqrt{2}}\sqrt{\ln p\ln\ln p}$，该算法的启发式期望运行时间为 $L_p[1/2, \sqrt{2}]$（进一步引入数域筛法思想的 NFS-DL 算法可将指数降为 $L_p[1/3, (64/9)^{1/3}]$）。

**证明.** 算法正确性直接来自指数映射 ${\mathbb{Z}}/(p-1){\mathbb{Z}}\cong \mathbb{F}_p^\times$ 的群同态性质：由 $h g^s \equiv \prod_{i=1}^k p_i^{d_i} = g^{\sum d_i \log_g p_i}\pmod p$，两边取以 $g$ 为底的对数立得 $\log_g h + s \equiv \sum_{i=1}^k d_i\log_g p_i\pmod{p-1}$。

渐近代价分析如下：记 $u\coloneqq \frac{\ln p}{\ln B}$。将 $g^r\bmod p$ 视作 $[1,p-1]$ 上均匀随机整数，由 Dickman 平滑概率估计，其为 $B$-平滑的概率约为 $\rho(u)\approx u^{-u}=\exp(-u\ln u)$。因子基规模 $k=\pi(B)\approx B/\ln B$。收集 $O(k)$ 条关系期望需要 $O(k/\rho(u))$ 次试除，而稀疏矩阵消元（每行非零元仅 $O(\log p)$ 个）采用块 Wiedemann 方法需 $\widetilde{O}(k^2)$ 次运算。为使两项开销渐近平衡，令 $k/\rho(u)\approx k^2$，即 $B\approx \rho(u)^{-1}\approx u^u$，取对数得 $\ln B \approx \frac{\ln p}{\ln B}\ln\!\bigl(\frac{\ln p}{\ln B}\bigr) \approx \frac{\ln p}{2\ln B}\ln\ln p$，解出 $\ln B = \bigl(\frac{1}{\sqrt{2}}+o(1)\bigr)\sqrt{\ln p\ln\ln p}$。代入 $k^2 \approx B^2 = \exp(2\ln B)$，立即给出总期望复杂度 $L_p[1/2, \sqrt{2}]$（阶段二仅需寻找 $1$ 个平滑数，代价 $O(1/\rho(u))=L_p[1/2, 1/\sqrt{2}]$，为次要项）。 $\blacksquare$

指标演算法的适用范围精确解释了现代公钥密码群的参数差异：在素域乘法群 $\mathbb{F}_p^\times$ 中，由于存在 $L_p[1/3, 1.923]$ 亚指数攻击，经典安全级别 $128$ 比特要求模数长达 $3072$ 比特；而在卷三·第 18 章的素数阶椭圆曲线点群 $E(\mathbb{F}_q)$ 上，由于有理点缺乏类似整数素分解的“低高度平滑因子基”，目前未发现通用的亚指数指标演算攻击，经典最优算法仍停留在 $O(\sqrt{q})$ 通用群界，故仅需 $256$ 位群阶即可达同等经典安全强度。

## 17.4 算法镜像：Rust 迭代 NTT、负包裹卷积与素性分解算法

本节用零外部依赖的 Rust 2021 实现本章核心算法并完成多维交叉核验：

1. 在模 $P=998\,244\,353$（原根 $g=3$）上实现定理 17.3 的原地迭代位反转 $O(n\log n)$ NTT，同时实现补零普通卷积与命题 17.4 的 $n$ 点 $\psi$-扭转负包裹卷积，并与 $O(n^2)$ 朴素乘法逐项断言一致。
2. 基于 `u128` 模乘实现确定性 $64$ 位 Miller–Rabin 素性判定，显式统计 Carmichael 数 $561$ 的强伪素数底数个数（验证 $|L'_{561}|=10$），并验证 $998\,244\,353$ 与 Mersenne 素数 $2^{61}-1$。
3. 实现带 Floyd 快慢指针周期检测的 Pollard-$\rho$ 算法，递归分解 $60$ 位大半素数 $N = 1\,000\,000\,007\times 1\,000\,000\,009$ 与 Carmichael 合数 $561$（并对 $1729$ 作确定性 Miller–Rabin 证伪）。

### Rust 迭代 NTT、负包裹卷积、64 位 Miller–Rabin 与 Pollard-$\rho$

```rust
const MOD: u64 = 998_244_353; // $119 \cdot 2^{23} + 1$, g=3
const PRIMITIVE_ROOT: u64 = 3;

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

// 定理 17.3: 原地迭代位反转蝶形 NTT
fn ntt(a: &mut [u64], invert: bool) {
    let n = a.len();
    assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 { j ^= bit; bit >>= 1; }
        j ^= bit;
        if i < j { a.swap(i, j); }
    }
    let mut len = 2usize;
    while len <= n {
        let mut wlen = pow_mod(
            PRIMITIVE_ROOT, (MOD - 1) / (len as u64), MOD);
        if invert { wlen = pow_mod(wlen, MOD - 2, MOD); }
        for chunk in a.chunks_exact_mut(len) {
            let mut w = 1u64;
            let half = len / 2;
            for k in 0..half {
                let u = chunk[k];
                let v = mul_mod(chunk[k + half], w, MOD);
                chunk[k] = (u + v) % MOD;
                chunk[k + half] = (u + MOD - v) % MOD;
                w = mul_mod(w, wlen, MOD);
            }
        }
        len <<= 1;
    }
    if invert {
        let inv_n = pow_mod(n as u64, MOD - 2, MOD);
        for x in a.iter_mut() {
            *x = mul_mod(*x, inv_n, MOD);
        }
    }
}

fn poly_mul(a: &[u64], b: &[u64]) -> Vec<u64> {
    let sz = (a.len() + b.len() - 1).next_power_of_two();
    let mut fa = vec![0u64; sz];
    let mut fb = vec![0u64; sz];
    fa[..a.len()].copy_from_slice(a);
    fb[..b.len()].copy_from_slice(b);
    ntt(&mut fa, false);
    ntt(&mut fb, false);
    for i in 0..sz { fa[i] = mul_mod(fa[i], fb[i], MOD); }
    ntt(&mut fa, true);
    fa.truncate(a.len() + b.len() - 1);
    fa
}

// 命题 17.4: n 点扭转负包裹卷积 (mod $X^n + 1$)
fn negacyclic_mul(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len();
    assert!(n == b.len() && n.is_power_of_two());
    let psi = pow_mod(
        PRIMITIVE_ROOT, (MOD - 1) / (2 * n as u64), MOD);
    let inv_psi = pow_mod(psi, MOD - 2, MOD);
    let mut fa = vec![0u64; n];
    let mut fb = vec![0u64; n];
    let mut p = 1u64;
    for i in 0..n {
        fa[i] = mul_mod(a[i], p, MOD);
        fb[i] = mul_mod(b[i], p, MOD);
        p = mul_mod(p, psi, MOD);
    }
    ntt(&mut fa, false);
    ntt(&mut fb, false);
    for i in 0..n { fa[i] = mul_mod(fa[i], fb[i], MOD); }
    ntt(&mut fa, true);
    let mut ip = 1u64;
    for i in 0..n {
        fa[i] = mul_mod(fa[i], ip, MOD);
        ip = mul_mod(ip, inv_psi, MOD);
    }
    fa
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
    const BASES: [u64; 12] =
        [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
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
    // 1. 验证普通 NTT 卷积与负包裹卷积
    let a = [1u64, 2, 0, 3, 5, 7, 11, 13];
    let b = [2u64, 1, 4, 1, 9, 6, 3, 8];
    let prod = poly_mul(&a, &b);
    let mut ref_ord = vec![0u64; a.len() + b.len() - 1];
    for i in 0..a.len() {
        for j in 0..b.len() {
            let v = a[i] * b[j] % MOD;
            ref_ord[i + j] = (ref_ord[i + j] + v) % MOD;
        }
    }
    assert_eq!(prod, ref_ord);
    let neg = negacyclic_mul(&a, &b);
    let mut ref_neg = vec![0u64; a.len()];
    for i in 0..a.len() {
        for j in 0..b.len() {
            let v = a[i] * b[j] % MOD;
            if i + j < a.len() {
                ref_neg[i + j] = (ref_neg[i + j] + v) % MOD;
            } else {
                let k = i + j - a.len();
                ref_neg[k] = (ref_neg[k] + MOD - v) % MOD;
            }
        }
    }
    assert_eq!(neg, ref_neg);
    println!("Ord conv[0..6]: {:?}", &prod[..6]);
    println!("Neg conv[0..3]: {:?}", &neg[..3]);

    // 2. 精确统计 561 的强伪素数底数并检验大素数
    let units: Vec<u64> = (1..561)
        .filter(|&x| gcd(x, 561) == 1).collect();
    let liars = units.iter().filter(|&&x| mr_witness(561, x))
        .count();
    assert_eq!((units.len(), liars), (320, 10));
    let m61 = (1u64 << 61) - 1;
    assert!(is_prime_u64(MOD) && is_prime_u64(m61));
    assert!(!is_prime_u64(561) && !is_prime_u64(1729));
    println!("561 units={}, strong liars={}",
        units.len(), liars);
    println!("is_prime(2^61-1)={}", is_prime_u64(m61));

    // 3. Pollard-rho 分解 60 位大半素数与 Carmichael 数
    let big: u64 = 1_000_000_007 * 1_000_000_009;
    let mut f_big = Vec::new();
    factorize(big, &mut f_big);
    f_big.sort();
    assert_eq!(f_big, vec![1_000_000_007, 1_000_000_009]);
    let mut f_561 = Vec::new();
    factorize(561, &mut f_561);
    f_561.sort();
    assert_eq!(f_561, vec![3, 11, 17]);
    println!("Factor 561: {:?}", f_561);
    println!("Factor big: {:?}", f_big);
}
```

**实际运行输出与解读**：

```text
Ord conv[0..6]: [2, 5, 6, 15, 24, 55]
Neg conv[0..3]: [998244212, 998244193, 998244166]
561 units=320, strong liars=10
is_prime(2^61-1)=true
Factor 561: [3, 11, 17]
Factor big: [1000000007, 1000000009]
```

迭代位反转 NTT 与 $\psi$-扭转负包裹卷积在模 $998\,244\,353$ 下均与朴素卷积零误差吻合（其中负包裹结果首项 $998\,244\,212\equiv -141\pmod P$ 正是高次折回变号相减的结果）；对 $561$ 的穷举准确复现了例 17.11 的 $320$ 个单位中仅有 $10$ 个强伪素数底数；Pollard-$\rho$ 快速完成了 $60$ 位半素数 $1\,000\,000\,007\times 1\,000\,000\,009$ 的完全分解。

> [!NOTE] 多维视角与跨卷贯通：有限域变换、数论结构与现代密码
> 本章的代数与数论算法为后三章及全书计算模块提供了核心工具与安全基准：
>
> 1. **代数与组合接口**：有限域乘法群的循环性（卷三·第 7 章）与 CRT 环分解是 NTT、Tonelli–Shanks、Miller–Rabin 和 Pohlig–Hellman 的共同根基；将本章的 $O(n\log n)$ NTT 替换第 1 章形式幂级数 Newton 求逆中的朴素乘法，即可把多项式求逆、对数与指数全部提速至 $O(n\log n)$。
> 2. **密码与零知识接口**：第 18 章 Reed–Solomon 码的快速多点求值与插值直接复用 NTT；第 19 章 Schnorr 协议与 KZG 承诺要求离散对数与双线性配对困难（须规避 Pohlig–Hellman 攻击而选用大素数阶群），且 QAP 商多项式除法与 FRI 折叠均以 $2$-幂子群上的 NTT 为核心算法；第 20 章 Ring-LWE 与全同态加密的环乘法核心正是命题 17.4 的负包裹卷积 ${\mathbb{Z}}_q[X]/(X^n+1)$。
> 3. **数值计算对照**：卷六·第 6 章中的连续与离散复 Fourier 变换采用同一 Cooley–Tukey 蝶形拓扑（正变换指数分别为本节正号 $\omega^{+jk}$ 与该卷负号 $\omega_N^{-kn}$，互为共轭），但须处理非均匀采样误差与浮点条件数；有限域 NTT 则以数论同余消除了浮点舍入误差。

## 本章习题

1. **17.1** **[基础]**  验证 $\psi=2$ 在 $\mathbb{F}_{17}^\times$ 中的乘法阶为 $8$、$\omega=4$ 的阶为 $4$，手算向量 $(1,2,0,3)$ 以 $\omega=4$ 作 $4$ 点 NTT 及其反演；并说明计算一个 $5$ 次多项式与一个 $6$ 次多项式的普通乘积，至少需要补零到多大的 $2$ 的幂长度。
2. **17.2** **[基础]**  证明 $N=1729=7\cdot 13\cdot 19$ 是 Carmichael 数；再取底数 $a=2$ 手动执行 Miller–Rabin 检验（$1728=2^6\cdot 27$），不仅证伪其素性，且从平方链中直接提取 $1729$ 的非平凡因子。
3. **17.3** **[进阶]**  针对命题 17.6，构造一个违反 $M>2B$ 导致带符号整数恢复失败的具体反例；再对两模数 $M=p_1 p_2$（$\gcd(p_1,p_2)=1$），推导无须对 $M$ 取模的 Garner 重建公式 $u = r_1 + p_1\bigl((r_2-r_1)p_1^{-1}\bmod p_2\bigr)$ 并证明其落在 $[0, p_1 p_2-1]$ 且满足同余条件。
4. **17.4** **[进阶]**  设 $p$ 为奇素数，证明 $\mathbb{F}_p^\times$ 中的二次剩余构成指数为 $2$ 的子群（恰有 $(p-1)/2$ 个非零平方），进而证明 Euler 判别准则 $a^{(p-1)/2}\equiv \left(\frac{a}{p}\right)\pmod p$；最后证明当 $p\equiv 3\pmod 4$ 时 $x=a^{(p+1)/4}$ 确为 $a$ 的平方根，并说明为何该闭式在 $p\equiv 1\pmod 4$ 时失效。
5. **17.5** **[挑战]**  设 $N=p_1 p_2\cdots p_r$（$r\ge 2$）为无平方因子奇合数，记 $N-1=2^h t$ 与 $p_i-1=2^{h_i}t_i$（$t,t_i$ 皆为奇数），令 $g\coloneqq\min\{h,h_1,\dots,h_r\}$。证明 Miller–Rabin 强伪素数底数集的精确基数公式（Monier–Rabin 公式）：

$$
|L'_N| = \left(1 + \frac{2^{rg}-1}{2^r-1}\right)\prod_{i=1}^r \gcd(t, t_i),
$$

  并用该公式分别验算 $N=561$ 与 $N=1729$ 的精确强伪素数个数及比例。
6. **17.6** **[编程]**  编写自包含 Rust 程序：实现定理 17.7 的 Tonelli–Shanks 模平方根算法、定理 17.14 的 BSGS 以及命题 17.15 的 Pohlig–Hellman 离散对数算法；在 NTT 素数 $P=998\,244\,353$（$P-1=2^{23}\cdot 7\cdot 17$，原根 $g=3$）上，分别求 $a=2$ 模 $P$ 的平方根与目标 $h=123\,456\,789$ 的离散对数 $x=\log_3 h$，并与直接模幂回代核验。
