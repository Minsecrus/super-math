# 第 16 章 Cooley–Tukey FFT 与有限域原根 NTT

> [!TIP] 从多项式乘法到算术困难性：代数算法的双翼
> 现代计算理论与密码系统依托两类相辅相成的代数方法：一方面将高次多项式与大整数乘法加速至近线性时间，另一方面刻画整数分解与离散对数的算法边界，为安全参数提供定量尺度。
>
> 1. **有限域求值与精确蝶形**：用系数表示计算两个 $n$ 次多项式乘积需要 $O(n^2)$ 次运算；若改在 $2n$ 个**求值点**上记录函数值，乘积便化简为 $O(n)$ 次逐点相乘。在复平面 ${\mathbb{C}}$ 上借助单位根做快速 Fourier 变换会引入浮点舍入误差，而在素数有限域 $\mathbb{F}_p$（满足 $n\mid p-1$）中选取本原单位根，便能在零舍入误差下完成 $O(n\log n)$ 精确卷积。
> 2. **群结构中的素性判别**：Fermat 小定理给出的 $a^{N-1}\equiv 1\pmod N$ 存在无穷多合数反例（Carmichael 数），根源在于仅检测了乘法群的指数而未检测平方根的唯一性。将平方链中“首次出现 $1$ 之前必经 $-1$”的域性质纳入检验，即可在单轮将奇合数的漏判率压至至多 $1/4$。
> 3. **指数碰撞与群阶分解**：在抽象循环群中，把未知指数写成 $b$-进制两位形式，能以 $O(\sqrt{m})$ 步碰撞替代 $O(m)$ 穷举；若群阶可分解为小素数幂，Pohlig–Hellman 算法进一步把困难度降到最大素因子的平方根，这直接决定了密码群为何必须选取大素数阶子群。
>
> 本章系统建立上述三类代数与数论算法及其完整证明，并用 Rust 实现零依赖的迭代数论变换、确定性素性判定与大合数分解程序。

## 16.1 Cooley–Tukey FFT 与有限域原根 NTT

离散 Fourier 变换的代数本质并不依赖复数的解析拓扑，而只要求底环 $R$ 中存在本原 $n$ 次单位根且 $n$ 可逆。回忆卷四·第 7 章，有限域 $\mathbb{F}_p$ 的非零元乘法群 $\mathbb{F}_p^\times$ 是阶为 $p-1$ 的循环群，设 $g$ 为其生成元（原根）；只要 $n\mid (p-1)$，元素 $\omega \coloneqq g^{(p-1)/n}$ 的乘法阶恰好等于 $n$。

> [!NOTE] 定义 16.1（本原单位根与数论变换）
> 设 $R$ 为含幺交换环（本章主要取 ${\mathbb{C}}$ 或素域 $\mathbb{F}_p$），正整数 $n$ 在 $R$ 中可逆（即 $n\cdot 1_R\in R^\times$）。称 $\omega\in R^\times$ 为**本原 $n$ 次单位根**（primitive $n$-th root of unity），若满足 $\omega^n = 1$ 且对任意 $1\le d < n$ 均有 $\omega^d - 1\in R^\times$（在域中这等价于 $\omega$ 的乘法阶恰为 $n$）。对向量 $a=(a_0,a_1,\dots,a_{n-1})\in R^n$（对应多项式 $A(X)=\sum_{j=0}^{n-1} a_j X^j$），定义其**数论变换**（Number Theoretic Transform, NTT；在 ${\mathbb{C}}$ 上即离散 Fourier 变换 DFT）$\widehat{a}=\mathrm{NTT}_{n,\omega}(a)\in R^n$ 为
>
> $$
> \widehat{a}_k \coloneqq A(\omega^k) = \sum_{j=0}^{n-1} a_j \omega^{jk},
>   \qquad k = 0, 1, \dots, n-1. \tag{16.1}
> $$
>
> （注：本节按多项式求值惯例取正指数 $\omega^{+jk}$，与卷十·第 6 章复数 FFT 的负指数 $\omega_N^{-kn}$ 互为共轭。）进一步，定义 $a,b\in R^n$ 的**循环卷积** $c = a \star_n b\in R^n$ 为商环 $R[X]/(X^n-1)$ 中的乘积系数：
>
> $$
> c_m \coloneqq \sum_{\substack{0\le i,j<n \\ i+j\equiv m\pmod n}} a_i b_j,
>   \qquad m = 0, 1, \dots, n-1.
> $$

> [!IMPORTANT] 定理 16.2（NTT 正交反演与循环卷积定理）
> 设 $\omega\in R^\times$ 是本原 $n$ 次单位根且 $n\in R^\times$。则：
>
> 1. **正交性**：对任意整数 $r$，**等比和**满足
>
> $$
> \sum_{k=0}^{n-1} \omega^{rk} =
>     \begin{cases}
>       n, & n\mid r, \\
>       0, & n\nmid r.
>     \end{cases} \tag{16.2}
> $$
> 2. **反演公式**：变换 $\mathrm{NTT}_{n,\omega}$ 为 $R$-模自同构，其逆变换由 $\omega^{-1}$ 与归一化因子 $n^{-1}$ 给出：
>
> $$
> a_j = n^{-1}\sum_{k=0}^{n-1} \widehat{a}_k \omega^{-jk},
>     \qquad j = 0, 1, \dots, n-1. \tag{16.3}
> $$
> 3. **循环卷积定理**：若 $c = a\star_n b$，则对所有 $0\le k<n$ 均有 $\widehat{c}_k = \widehat{a}_k \widehat{b}_k$。换言之，$\mathrm{NTT}_{n,\omega}$ 诱导环同构 $R[X]/(X^n-1)\cong R^n$。

**证明.** (1) 若 $n\mid r$，则 $\omega^r = 1$，故求和项全为 $1$，和为 $n$。若 $n\nmid r$，记 $d = r\bmod n\in\{1,\dots,n-1\}$，则 $(\omega^d - 1)\sum_{k=0}^{n-1}\omega^{dk} = \omega^{dn}-1 = (\omega^n)^d - 1 = 0$。由本原根定义，$\omega^d - 1\in R^\times$ 可约去，立得 $\sum_{k=0}^{n-1}\omega^{rk} = 0$。

(2) 将 (16.1) 代入 (16.3) 右端并交换求和次序，应用 (16.2)：

$$
n^{-1}\sum_{k=0}^{n-1}\Bigl(\sum_{i=0}^{n-1} a_i \omega^{ik}\Bigr)\omega^{-jk}
  = n^{-1}\sum_{i=0}^{n-1} a_i \sum_{k=0}^{n-1}\omega^{(i-j)k}
  = n^{-1}\cdot n a_j = a_j.
$$

(3) 在多项式环 $R[X]$ 中，$A(X)B(X) = C(X) + Q(X)(X^n-1)$，其中 $C(X)=\sum_{m=0}^{n-1} c_m X^m$。代入求值点 $X=\omega^k$，因 $(\omega^k)^n - 1 = 0$，商式项完全消去，得 $\widehat{c}_k = C(\omega^k) = A(\omega^k)B(\omega^k) = \widehat{a}_k\widehat{b}_k$。由于 $\mathrm{NTT}_{n,\omega}$ 既双射又保加乘，它正是中国剩余同构 $R[X]/(X^n-1)\cong \prod_{k=0}^{n-1} R[X]/(X-\omega^k)\cong R^n$。 $\blacksquare$

当 $n=2^s$ 为 $2$ 的幂时，求值点集 $\{1,\omega,\dots,\omega^{n-1}\}$ 的平方恰折半为 $\{\omega^{2k}\}_{k=0}^{n/2-1}$，由此产生著名的 Cooley–Tukey 分治与原地迭代算法。

> [!IMPORTANT] 定理 16.3（Cooley–Tukey 递归与迭代位反转蝶形）
> 设 $n = 2^s$（$s\ge 1$），$\omega\in R^\times$ 是本原 $n$ 次单位根（在域中只需验证 $\omega^{n/2}=-1$）。将多项式 $A(X)$ 按下标奇偶拆分为 $A(X)=A_{\mathrm{e}}(X^2)+X A_{\mathrm{o}}(X^2)$，其中 $A_{\mathrm{e}}, A_{\mathrm{o}}$ 次数小于 $n/2$。则对每个 $0\le k < n/2$，成立**蝶形关系**：
>
> $$
> \begin{aligned}
>   A(\omega^k)       &= A_{\mathrm{e}}(\omega^{2k}) + \omega^k A_{\mathrm{o}}(\omega^{2k}), \\
>   A(\omega^{k+n/2}) &= A_{\mathrm{e}}(\omega^{2k}) - \omega^k A_{\mathrm{o}}(\omega^{2k}).
> \end{aligned} \tag{16.4}
> $$
>
> 进一步，定义 $s$ 位**位反转置换** $\mathrm{rev}_s\!\left(\sum_{t=0}^{s-1} b_t 2^t\right) \coloneqq \sum_{t=0}^{s-1} b_t 2^{s-1-t}$。先按 $a_j \mapsto a_{\mathrm{rev}_s(j)}$ 重排输入数组，再对步长 $L=2,4,\dots,n$ 自底向上原地执行 (16.4) 的旋转蝶形合并，可在 $O(n\log n)$ 次环运算与 $O(1)$ 额外空间内精确计算 $\mathrm{NTT}_{n,\omega}(a)$。

**证明.** 因 $\omega$ 是本原 $n$ 次单位根且 $n$ 为偶数，$(\omega^{n/2}-1)(\omega^{n/2}+1)=\omega^n-1=0$；在域中由 $\omega^{n/2}\neq 1$ 立即推出 $\omega^{n/2}=-1$（在一般交换环中假设 $\omega^{n/2}=-1$ 即可）。于是对 $0\le k < n/2$ 有 $\omega^{k+n/2} = -\omega^k$，从而 $(\omega^{k+n/2})^2 = \omega^{2k}$，代入 $A(X)=A_{\mathrm{e}}(X^2)+X A_{\mathrm{o}}(X^2)$ 立即得到 (16.4)。注意到 $\omega^2$ 是本原 $(n/2)$ 次单位根，两半子问题结构完全相同，故总运算量满足 $T(n)=2T(n/2)+\Theta(n)$，由主定理得 $T(n)=\Theta(n\log n)$。

关于迭代位反转的正确性，对层数 $s$ 归纳。在递归顶层，所有偶数下标（二进制最低位 $b_0=0$）进入左半树，所有奇数下标（$b_0=1$）进入右半树；次层再按 $b_1$ 分入左半或右半，依此类推。因此叶节点从左到右排列的原始下标，恰好是把 $(b_{s-1},\dots,b_1,b_0)$ 倒序读作 $(b_0,b_1,\dots,b_{s-1})$ 所对应的位置 $\mathrm{rev}_s(j)$。由于 $\mathrm{rev}_s$ 是对合置换（$\mathrm{rev}_s\circ\mathrm{rev}_s=\mathrm{id}$），预先将下标 $j<\mathrm{rev}_s(j)$ 的元素原地互换，即令长度为 $1$ 的叶块各就各位；随后在第 $r$ 阶段（$L=2^r$）相邻两段长为 $L/2$ 的数组恰好存着对应的偶、奇子变换，用 $L$ 次单位根 $\omega_L = \omega^{n/L}$ 原地覆盖成 $(u+w\cdot v,\, u-w\cdot v)$，至 $L=n$ 即得完整 $\mathrm{NTT}_{n,\omega}(a)$。 $\blacksquare$

若要计算两个长度分别为 $n_a, n_b$ 的序列之**普通卷积**（非循环多项式乘法 $A(X)B(X)\in R[X]$），乘积最高次数为 $n_a + n_b - 2$，必须采用**补零**（zero padding）将两序列末尾补 $0$ 至满足 $n \ge n_a + n_b - 1$ 的最小 $2$ 的幂，以免高次项经 $X^n\equiv 1$ 折回污染低次系数。

在后量子环格密码（见第 19 章）中，核心多项式运算大多发生在分圆商环 $\mathbb{F}_p[X]/(X^n+1)$（$n=2^s$）内，其乘积称为**负包裹卷积**（negacyclic convolution）：凡次数 $i+j\ge n$ 的项须变号折回至 $X^{i+j-n}$。若按普通卷积先补零至 $2n$ 再取余，空间与时间均翻倍；借助本原 $2n$ 次单位根，可将长度严格压缩回 $n$。

> [!IMPORTANT] 命题 16.4（基于 $\psi$-扭转的 $n$ 点负包裹卷积）
> 设素数 $p$ 满足 $2n\mid (p-1)$（$n=2^s$），$\psi\in\mathbb{F}_p^\times$ 为本原 $2n$ 次单位根，记 $\omega \coloneqq \psi^2$（故 $\psi^n=-1$ 且 $\omega$ 为本原 $n$ 次单位根）。对 $A(X)=\sum_{j=0}^{n-1} a_j X^j$ 与 $B(X)=\sum_{j=0}^{n-1} b_j X^j$，定义扭转向量 $\tilde{a}_j \coloneqq a_j \psi^j$、$\tilde{b}_j \coloneqq b_j \psi^j$，计算 $n$ 点循环卷积 $\tilde{c} \coloneqq \mathrm{NTT}_{n,\omega}^{-1}\bigl(\mathrm{NTT}_{n,\omega}(\tilde{a})\odot \mathrm{NTT}_{n,\omega}(\tilde{b})\bigr)$（$\odot$ 为逐点乘积），再作逆扭转 $c_j \coloneqq \tilde{c}_j \psi^{-j}$。则 $C(X)=\sum_{j=0}^{n-1} c_j X^j$ 恰好等于 $A(X)B(X)\bmod (X^n+1)$。

**证明.** 注意到多项式 $\widetilde{A}(X)\coloneqq\sum_{j=0}^{n-1} \tilde{a}_j X^j = A(\psi X)$。映射 $\Phi:\mathbb{F}_p[X]/(X^n+1)\to \mathbb{F}_p[Y]/(Y^n-1)$ 由 $X\mapsto \psi Y$ 诱导，因 $(\psi Y)^n + 1 = \psi^n Y^n + 1 = -(Y^n-1)\equiv 0\pmod{Y^n-1}$，故 $\Phi$ 是良定义的环同态；又 $\psi\in\mathbb{F}_p^\times$，其逆映射为 $Y\mapsto \psi^{-1}X$，故 $\Phi$ 为环同构。因此 $\widetilde{C}(Y) \equiv \widetilde{A}(Y)\widetilde{B}(Y)\pmod{Y^n-1}$ 经逆同构映回得 $C(X)=\widetilde{C}(\psi^{-1}X)=\sum_{j=0}^{n-1}\tilde{c}_j \psi^{-j} X^j \equiv A(X)B(X)\pmod{X^n+1}$。实质上，这等价于在 $X^n+1$ 的全部 $n$ 个单根 $\psi\omega^0,\psi\omega^1,\dots,\psi\omega^{n-1}$ 上直接求值并反演。 $\blacksquare$

#### 例 16.5（$\mathbb{F}_{17}[X]/(X^4+1)$ 上的四点负包裹卷积）

取 $p=17, n=4$，$A(X)=1+2X+3X^3$，$B(X)=2+X+4X^2+X^3$。先手算普通乘积 $A(X)B(X)=2+5X+6X^2+15X^3+5X^4+12X^5+3X^6$，将 $X^4\equiv -1$ 代入得模 $X^4+1$ 余式 $(-3,-7,3,15)\equiv (14,10,3,15)\pmod{17}$（对比普通循环卷积则把后三项相加，常数项变为 $2+5=7$）。现用命题 16.4：在 $\mathbb{F}_{17}^\times$ 中 $\psi=2$ 满足 $2^4=16\equiv -1$，故 $\omega=4$ 为本原 $4$ 次根。扭转得 $\tilde{a}=(1,4,0,7)$、$\tilde{b}=(2,2,16,8)$；四点 NTT 给出 $\widehat{\tilde{a}}=(12,6,7,13)$、$\widehat{\tilde{b}}=(11,13,8,10)$，逐点相乘模 $17$ 得 $(13,10,5,11)$；以 $\omega^{-1}=13$、$4^{-1}=13$ 逆变换并逐项乘 $\psi^{-j}\in(1,9,13,15)$，精确还原 $(14,10,3,15)$。在工程应用中，素数 $P=998\,244\,353=119\cdot 2^{23}+1$ 拥有原根 $g=3$，可直接支持长度高达 $2^{23}$ 的循环卷积与高达 $2^{22}$ 的负包裹卷积。

若待求的是整数环 ${\mathbb{Z}}[X]$ 上的精确卷积（系数可能超出单个 $32$ 位 NTT 素数），则需组合多个 NTT 模数并用**中国剩余定理**（Chinese Remainder Theorem, CRT）重建整数系数。

> [!IMPORTANT] 命题 16.6（多模数 CRT 整数卷积重建）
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

## 16.2 算法镜像：Rust 迭代 NTT 与负包裹卷积

本节用零外部依赖 Rust 2021 在模 $P=998\,244\,353$（原根 $g=3$）上实现原地迭代位反转 NTT 与 $n$ 点 $\psi$-扭转负包裹卷积（素性判定与分解算法已迁至卷十·第 5 章）。

### Rust 迭代 NTT 与负包裹卷积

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
        let mut wlen = pow_mod(PRIMITIVE_ROOT, (MOD - 1) / (len as u64), MOD);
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
        for x in a.iter_mut() { *x = mul_mod(*x, inv_n, MOD); }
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

fn negacyclic_mul(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len();
    assert!(n == b.len() && n.is_power_of_two());
    let psi = pow_mod(PRIMITIVE_ROOT, (MOD - 1) / (2 * n as u64), MOD);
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

fn main() {
    let a = [1u64, 2, 0, 3, 5, 7, 11, 13];
    let b = [2u64, 1, 4, 1, 9, 6, 3, 8];
    let prod = poly_mul(&a, &b);
    let neg = negacyclic_mul(&a, &b);
    println!("Ord conv[0..6]: {:?}", &prod[..6]);
    println!("Neg conv[0..3]: {:?}", &neg[..3]);
}
```

## 本章习题

1. **16.1** **[基础]**  验证 $\psi=2$ 在 $\mathbb{F}_{17}^\times$ 中的乘法阶为 $8$、$\omega=4$ 的阶为 $4$，手算向量 $(1,2,0,3)$ 以 $\omega=4$ 作 $4$ 点 NTT 及其反演；并说明计算一个 $5$ 次多项式与一个 $6$ 次多项式的普通乘积，至少需要补零到多大的 $2$ 的幂长度。
2. **16.2** **[进阶]**  针对命题 16.6，构造一个违反 $M>2B$ 导致带符号整数恢复失败的具体反例；再对两模数 $M=p_1 p_2$（$\gcd(p_1,p_2)=1$），推导无须对 $M$ 取模的 Garner 重建公式 $u = r_1 + p_1\bigl((r_2-r_1)p_1^{-1}\bmod p_2\bigr)$ 并证明其落在 $[0, p_1 p_2-1]$ 且满足同余条件。
