# 配套习题全解（第 1–20 章）

## 第 1 章\quad生成函数、反演与对称计数

### 1.1

由广义二项式定理 $(1-z)^{-r}=\sum_{n\ge 0}\binom{n+r-1}{r-1}z^n$，取 $r=3$ 得

$$
[z^n](1-z)^{-3} = \binom{n+2}{2} = \frac{(n+2)(n+1)}{2},
$$

组合上对应将 $n$ 个无区别球放入 $3$ 个有区别盒子的隔板计数。代入 $n=5$ 得 $[z^5](1-z)^{-3}=\binom{7}{2}=21$。

对几何级数 $S(z)=(1-z)^{-1}=\sum_{k\ge 0} z^k$ 连续求两次形式导数：

$$
D S(z) = \sum_{k\ge 1} k z^{k-1} = (1-z)^{-2},
  \qquad
  D^2 S(z) = \sum_{k\ge 2} k(k-1) z^{k-2} = 2(1-z)^{-3},
$$

故 $\tfrac12 D^2 S(z) = \sum_{n\ge 0} \frac{(n+2)(n+1)}{2} z^n = (1-z)^{-3}$，与卷积幂展开一致。

### 1.2

一张简单无向图每个顶点度数均为 $2$，当且仅当其每个连通分量都是顶点数 $m\ge 3$ 的无向简单圈。对固定 $m\ge 3$ 个标号顶点，有向轮换共有 $(m-1)!$ 个，由于无向圈不区分顺逆时针两个方向，不同的标号简单圈个数为 $d_m = \frac{(m-1)!}{2}$（$m\ge 3$），而 $d_1=d_2=0$。因此连通构件的 EGF 为

$$
\widehat{D}(z)
  = \sum_{m=3}^{\infty} \frac{(m-1)!}{2}\cdot\frac{z^m}{m!}
  = \frac{1}{2}\sum_{m=3}^{\infty} \frac{z^m}{m}
  = \frac{1}{2}\log\!\left(\frac{1}{1-z}\right) - \frac{z}{2} - \frac{z^2}{4}.
$$

由定理 1.4（指数公式），标号 $2$-正则简单图的 EGF 为

$$
\widehat{G}(z) = \exp\!\bigl(\widehat{D}(z)\bigr)
  = \frac{e^{-z/2 - z^2/4}}{\sqrt{1-z}}.
$$

展开至 $z^5$ 项（或直接按圈长分拆统计）：

- $n=3$：仅有单圈 $C_3$，$g_3 = \frac{2!}{2} = 1$；
- $n=4$：仅有单圈 $C_4$，$g_4 = \frac{3!}{2} = 3$；
- $n=5$：仅有单圈 $C_5$（因 $5$ 不能拆为两个 $\ge 3$ 的整数之和），$g_5 = \frac{4!}{2} = 12$。

（当 $n=6$ 时首次出现双圈分量 $C_3+C_3$：$g_6 = \frac{5!}{2} + \frac{1}{2}\binom{6}{3}\cdot 1\cdot 1 = 60 + 10 = 70$。）

### 1.3

记 $w=w(P)$ 为偏序集 $P$ 的宽度。由定理 1.12（Dilworth 链覆盖定理），可将 $P$ 划分为 $w$ 条两两不相交的链 $C_1,\dots,C_w$。任意大小为 $w$ 的最大反链与每条链 $C_i$ 至多交于一点，从而恰交于唯一一点。对给定最大反链 $A_1, A_2\in\mathcal{A}_{\max}(P)$ 及每个 $i\in\{1,\dots,w\}$，分别记 $a_i$ 与 $b_i$ 为 $A_1\cap C_i$ 与 $A_2\cap C_i$ 的唯一元素。由于 $a_i,b_i$ 位于同一条链 $C_i$ 上，二者必可比，令 $u_i\coloneqq\max(a_i,b_i)$、$v_i\coloneqq\min(a_i,b_i)$。

**第一步：证明 $A_1\vee A_2$ 与 $A_1\wedge A_2$ 均为最大反链**。显然 $A_1\cup A_2=\bigcup_{i=1}^w\{u_i,v_i\}$。对每个 $i$，不妨设 $v_i=a_i\le b_i=u_i$。若存在 $z\in A_1\cup A_2$ 满足 $u_i<z$，则当 $z\in A_2$ 时有 $b_i<z$ 与 $A_2$ 为反链矛盾，当 $z\in A_1$ 时有 $a_i\le b_i<z$ 与 $A_1$ 为反链矛盾；故每个 $u_i$ 均是 $A_1\cup A_2$ 的极大元，而严格小于 $u_i$ 的 $v_i$ 必非极大元。由此得 $A_1\vee A_2=\{u_1,\dots,u_w\}$。因 $C_1,\dots,C_w$ 两两不相交，$u_1,\dots,u_w$ 互异，且作为 $A_1\cup A_2$ 的极大元集必构成反链，故 $|A_1\vee A_2|=w$，即 $A_1\vee A_2\in\mathcal{A}_{\max}(P)$。对偶地，若存在 $z\in A_1\cup A_2$ 满足 $z<v_i$，则无论 $z\in A_1$ 或 $z\in A_2$ 均会导出 $A_1$ 或 $A_2$ 内有可比对而矛盾，故每个 $v_i$ 均是 $A_1\cup A_2$ 的极小元，而严格大于 $v_i$ 的 $u_i$ 必非极小元，从而 $A_1\wedge A_2=\{v_1,\dots,v_w\}$ 同样是大小为 $w$ 的最大反链。

**第二步：证明 $(\mathcal{A}_{\max}(P),\preceq,\vee,\wedge)$ 构成一个分配格**。记 $J(P)$ 为 $P$ 的全体下理想（满足 $x\in I, y\le x\Rightarrow y\in I$ 的子集 $I\subseteq P$）之族。由于下理想的并集与交集仍为下理想，$(J(P),\subseteq,\cup,\cap)$ 是幂集布尔格 $(2^P,\subseteq,\cup,\cap)$ 的子格，因而为分配格。对任意反链 $A$，定义其生成的下理想

$$
L(A) \coloneqq \{x\in P : \exists a\in A,\ x\le a\} \in J(P).
$$

直接验证可知 $A_1\preceq A_2$ 当且仅当 $L(A_1)\subseteq L(A_2)$。此外映射 $A\mapsto L(A)$ 单射，因为 $A$ 恰好等于 $L(A)$ 中的全体极大元：若 $a\in A$ 满足 $a<y\le a'\in A$，则 $a<a'$ 与 $A$ 为反链矛盾；而 $L(A)\setminus A$ 中的任何元素均严格小于某个 $a\in A$。由此可见 $\preceq$ 确为 $\mathcal{A}_{\max}(P)$ 上的偏序，且 $L:\mathcal{A}_{\max}(P)\to J(P)$ 为保序嵌入。

下面验证 $L$ 将最大反链上的 $\vee$ 与 $\wedge$ 分别映为 $J(P)$ 中的并集与交集：

1. $L(A_1\vee A_2)=L(A_1)\cup L(A_2)$：每个 $u_i$ 属于 $A_1\cup A_2$，故 $L(A_1\vee A_2)\subseteq L(A_1)\cup L(A_2)$；反之若 $x\in L(A_1)\cup L(A_2)$，则存在某链 $C_i$ 中的元素 $z\in\{a_i,b_i\}$ 使 $x\le z\le u_i\in A_1\vee A_2$，故 $x\in L(A_1\vee A_2)$。
2. $L(A_1\wedge A_2)=L(A_1)\cap L(A_2)$：每个 $v_i=\min(a_i,b_i)$ 同时满足 $v_i\le a_i\in A_1$ 与 $v_i\le b_i\in A_2$，故 $L(A_1\wedge A_2)\subseteq L(A_1)\cap L(A_2)$。反之设 $x\in L(A_1)\cap L(A_2)$，则存在 $a\in A_1$ 与 $b\in A_2$ 使 $x\le a$ 且 $x\le b$。设 $x$ 落入链 $C_j$，则 $x$ 与 $a_j\in A_1\cap C_j$ 可比；若 $a_j<x$，则 $a_j<x\le a$ 与 $A_1$ 为反链矛盾，故必有 $x\le a_j$。同理可得 $x\le b_j$，于是 $x\le\min(a_j,b_j)=v_j\in A_1\wedge A_2$，从而 $x\in L(A_1\wedge A_2)$。

注意，对一般非最大反链，极小元集并不满足 $L(\min(A_1\cup A_2))=L(A_1)\cap L(A_2)$，上述链覆盖分解恰是最大性发挥作用的关键。由于 $L(\mathcal{A}_{\max}(P))$ 在 $J(P)$ 中对 $\cup$ 与 $\cap$ 封闭，在 $(\mathcal{A}_{\max}(P),\preceq)$ 中 $A_1\vee A_2$ 与 $A_1\wedge A_2$ 正是 $A_1,A_2$ 的最小上界与最大下界，且 $L$ 给出 $(\mathcal{A}_{\max}(P),\preceq,\vee,\wedge)$ 到分配格 $(J(P),\subseteq,\cup,\cap)$ 某子格的格同构。分配格的任意子格仍为分配格，因此 $(\mathcal{A}_{\max}(P),\preceq,\vee,\wedge)$ 构成一个分配格。

### 1.4

设反链 $\mathcal{F}\subseteq \binom{[n]}{k}\cup\binom{[n]}{k+1}$，记 $f_k=|\mathcal{F}\cap\binom{[n]}{k}|$、$f_{k+1}=|\mathcal{F}\cap\binom{[n]}{k+1}|$，令 $a=\binom{n}{k}, b=\binom{n}{k+1}$。直接应用定理 1.11 的 LYM 不等式 (1.4) 得

$$
\frac{f_k}{a} + \frac{f_{k+1}}{b} \le 1.
$$

两端同乘 $\max(a,b)$，立得

$$
|\mathcal{F}| = f_k + f_{k+1}
  \le \max(a,b)\!\left(\frac{f_k}{a} + \frac{f_{k+1}}{b}\right)
  \le \max(a,b).
$$

下考察整个 $B_n$ 中 $|\mathcal{F}|=\binom{n}{\lfloor n/2\rfloor}$ 的等号成立条件。由 (1.4) 须满足两重等号：其一，凡 $f_j>0$ 的层必使 $\binom{n}{j}=\binom{n}{\lfloor n/2\rfloor}$；其二，$\sum_j f_j/\binom{n}{j}=1$，即*每一条*极大链 $\mathcal{C}_\pi$ 都必须恰好命中 $\mathcal{F}$ 一次。

- 当 $n=2m$ 为偶数时，仅有一层 $j=m$ 达到最大二项式系数，故 $\mathcal{F}\subseteq\binom{[n]}{m}$ 且 $|\mathcal{F}|=\binom{n}{m}$，最大反链唯一，必为 $\binom{[n]}{m}$。
- 当 $n=2m+1$ 为奇数时，两层 $j=m$ 与 $j=m+1$ 同达最大值。设 $\mathcal{F}\subseteq\binom{[n]}{m}\cup\binom{[n]}{m+1}$ 且命中每条极大链。记 $\mathcal{A}=\mathcal{F}\cap\binom{[n]}{m}$。对任意 $S\in\mathcal{A}$ 与 $x\notin S$，因为每条极大链都必命中 $\mathcal{F}$ 且反链禁止 $S\subsetneq S\cup\{x\}$ 同时入列，故 $S\cup\{x\}\notin\mathcal{F}$。进而对任意 $y\in S$，包含 $S'\coloneqq(S\cup\{x\})\setminus\{y\}$ 与 $S\cup\{x\}$ 的极大链不能命中 $S\cup\{x\}$，故必命中 $S'$，从而 $S'\in\mathcal{A}$。因任意两个 $m$-元子集均可通过有限次单元素替换相连，故若 $\mathcal{A}\neq\emptyset$，则必有 $\mathcal{A}=\binom{[n]}{m}$；否则 $\mathcal{F}=\binom{[n]}{m+1}$。因此 $n$ 为奇数时恰好存在上述两个最大反链。

### 1.5

在循环群 $C_p$（阶为素数 $p$）作用下，由 Lagrange 定理任意元素的稳定子阶只能为 $1$ 或 $p$。对 $q$ 色长 $p$ 的字 $x=(x_0,\dots,x_{p-1})$，若存在非平凡旋转 $k\in\{1,\dots,p-1\}$ 固定 $x$，因 $\gcd(k,p)=1$，该旋转生成整个 $C_p$，迫使 $x_0=x_1=\dots=x_{p-1}$，即 $x$ 为单色字（恰有 $q$ 个）。其余 $q^p-q$ 个非常值字的稳定子均平凡，每条轨道恰含 $p$ 个字，故大小为 $p$ 的轨道数恰为 $\frac{q^p-q}{p}$。既然轨道数为整数，立刻推出 $p\mid (q^p-q)$，即 Fermat 小定理。

当允许翻转（二面体群 $D_p$，$p$ 为奇素数）时，**不能直接将非单色轨道数除以 $2$**，因为部分非常值旋转轨道自身具有反射对称性，在翻转下映回自身而非与另一轨道合并。具体而言，$D_p$ 中共有 $p$ 个反射，每个反射的轮换型为 $s_1 s_2^{(p-1)/2}$，共固定 $q^{(p+1)/2}$ 个字，其中 $q$ 个为单色字、$q^{(p+1)/2}-q$ 个为非常值字。在一条长为 $p$ 的自对称旋转轨道中，若字 $x$ 被某条反射轴固定，则其 $p$ 个互异旋转移位恰分别被 $p$ 条不同反射轴各固定 $1$ 次，故每条自对称旋转轨道在全部 $p$ 个反射中共贡献 $p$ 个不动点。由此可知，自对称的非单色旋转轨道数恰为 $\frac{p(q^{(p+1)/2}-q)}{p}=q^{(p+1)/2}-q$ 条；其余非单色旋转轨道则两两配对合并。据此非常值 $D_p$-轨道数为

$$
\frac{1}{2}\!\left(\frac{q^p - q}{p} - \bigl(q^{(p+1)/2}-q\bigr)\right) + \bigl(q^{(p+1)/2}-q\bigr)
  = \frac{q^p - q}{2p} + \frac{q^{(p+1)/2} - q}{2}.
$$

以 $p=5, q=2$ 检验：共有 $(2^5-2)/5 = 6$ 条非单色旋转轨道；而 $q^{(p+1)/2}-q = 2^3-2 = 6$。也就是说全部 $6$ 条非单色 $5$-珠二色颈链均自带反射对称轴（$1$ 黑与 $4$ 黑各 $1$ 条；$2$ 黑按短弧距 $1$ 或 $2$ 分 $2$ 条；$3$ 黑同理 $2$ 条，反射保持短弧距），故翻转下*一条也没有合并*，仍为 $6$ 条非单色轨道（连同 $2$ 条单色共 $8$ 类，与正文程序输出 $C_5=D_5=8$ 严格吻合）。

### 1.6

记 $F=\exp(B)$（$B(0)=0$），则 $\log F - B = 0$。将 $\Phi(F)\coloneqq\log F - B$ 对 $F$ 作形式 Newton 迭代（导数为 $1/F$）：

$$
F_{k+1} \equiv F_k - \frac{\log F_k - B}{1/F_k}
  = F_k\bigl(1 - \log F_k + B\bigr) \pmod{z^{2^{k+1}}}, \qquad F_0 = 1.
$$

若 $F_k \equiv \exp(B)\pmod{z^m}$，则 $\log F_k - B = E$ 满足 $z^m\mid E$，从而 $F_{k+1} = F_k(1-E) \equiv \exp(B+E)(1-E) = \exp(B)\bigl(1+O(E^2)\bigr) \equiv \exp(B)\pmod{z^{2m}}$，保持二次倍增收敛。自包含 Rust 实现及与 Bell 递推核验代码如下：

```rust
const MOD: u64 = 998_244_353;

fn mod_pow(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 { r = r * a % MOD; }
        a = a * a % MOD;
        e >>= 1;
    }
    r
}

fn fps_mul(a: &[u64], b: &[u64], lim: usize) -> Vec<u64> {
    let mut c = vec![0u64; lim];
    for i in 0..a.len().min(lim) {
        for j in 0..b.len().min(lim - i) {
            c[i + j] = (c[i + j] + a[i] * b[j]) % MOD;
        }
    }
    c
}

fn fps_inv(a: &[u64], n: usize) -> Vec<u64> {
    let mut b = vec![mod_pow(a[0], MOD - 2)];
    let mut m = 1usize;
    while m < n {
        m *= 2;
        let lim = m.min(n);
        let ab = fps_mul(a, &b, lim);
        let mut t = vec![0u64; lim];
        t[0] = (2 + MOD - ab[0]) % MOD;
        for i in 1..lim { t[i] = (MOD - ab[i]) % MOD; }
        b = fps_mul(&b, &t, lim);
    }
    b
}

fn fps_log(a: &[u64], n: usize) -> Vec<u64> {
    let mut d = vec![0u64; n.saturating_sub(1)];
    for i in 1..a.len().min(n) { d[i - 1] = a[i] * (i as u64) % MOD; }
    let p = fps_mul(&d, &fps_inv(a, n), n.saturating_sub(1));
    let mut out = vec![0u64; n];
    for i in 1..n { out[i] = p[i - 1] * mod_pow(i as u64, MOD - 2) % MOD; }
    out
}

fn fps_exp(b: &[u64], n: usize) -> Vec<u64> {
    assert_eq!(b[0], 0);
    let mut f = vec![1u64];
    let mut m = 1usize;
    while m < n {
        m *= 2;
        let lim = m.min(n);
        let lf = fps_log(&f, lim);
        let mut diff = vec![0u64; lim];
        for i in 0..lim {
            let bi = if i < b.len() { b[i] } else { 0 };
            diff[i] = (bi + MOD - lf[i]) % MOD;
        }
        diff[0] = (diff[0] + 1) % MOD;
        f = fps_mul(&f, &diff, lim);
    }
    f
}

fn main() {
    let n = 10usize;
    let mut fact = vec![1u64; n];
    let mut ifact = vec![1u64; n];
    for i in 1..n { fact[i] = fact[i - 1] * (i as u64) % MOD; }
    ifact[n - 1] = mod_pow(fact[n - 1], MOD - 2);
    for i in (1..n).rev() { ifact[i - 1] = ifact[i] * (i as u64) % MOD; }

    // D(z) = exp(z) - 1, Bell EGF = exp(D(z))
    let mut d = ifact.clone();
    d[0] = 0;
    let bell_egf = fps_exp(&d, n);
    let bell_fps: Vec<u64> = (0..n).map(|i| bell_egf[i] * fact[i] % MOD).collect();

    // 独立二项式递推核验 Bell 数递推关系
    let mut comb = vec![vec![0u64; n]; n];
    for i in 0..n {
        comb[i][0] = 1;
        for j in 1..=i { comb[i][j] = comb[i - 1][j - 1] + comb[i - 1][j]; }
    }
    let mut bell_rec = vec![0u64; n];
    bell_rec[0] = 1;
    for k in 0..(n - 1) {
        bell_rec[k + 1] = (0..=k).map(|j| comb[k][j] * bell_rec[j]).sum();
    }
    assert_eq!(bell_fps, bell_rec);
    println!("Bell B_0..B_5: {:?}", &bell_fps[..6]);
    println!("Bell B_6..B_9: {:?}", &bell_fps[6..]);
}
```

**实际运行输出与解读**：

```text
Bell B_0..B_5: [1, 1, 2, 5, 15, 52]
Bell B_6..B_9: [203, 877, 4140, 21147]
```

Newton 迭代仅需 $\lceil\log_2 10\rceil=4$ 轮倍增便从 $\widehat{D}(z)=e^z-1$ 精确还原了 $B_0,\dots,B_9$，并与二项式递推结果逐项一致。

## 第 2 章\quad解析组合学：奇点分析与渐近估计

### 2.1

不含相邻两个 `1` 的二元字要么为空字，要么可唯一分解为若干个块 `0` 或 `10` 拼接后再跟一个可选的末尾 `1`（亦即 $\mathcal{W} = \mathrm{SEQ}(\mathcal{Z}_0 + \mathcal{Z}_1\times\mathcal{Z}_0)\times(\mathcal{E}+\mathcal{Z}_1)$）。按长度计规模，令 $\mathcal{Z}_0,\mathcal{Z}_1$ 均译为 $z$，由定理 2.2(1) 立得

$$
W(z) = \frac{1+z}{1 - (z + z^2)} = \frac{1+z}{1 - z - z^2}.
$$

（等价地，按末位分情形给出递推 $w_n=w_{n-1}+w_{n-2}$ 及初值 $w_0=1, w_1=2$。）

设黄金比 $\phi=\frac{1+\sqrt{5}}{2}$ 与共轭根 $\psi=\frac{1-\sqrt{5}}{2}$，则 $1-z-z^2=(1-\phi z)(1-\psi z)$，故 $W(z)$ 的两个一阶极点为 $\rho=\phi^{-1}=\frac{\sqrt{5}-1}{2}\approx 0.618$（主奇点）与 $\psi^{-1}=-\phi\approx -1.618$。作部分分式分解：

$$
\frac{1+z}{(1-\phi z)(1-\psi z)}
  = \frac{A}{1-\phi z} + \frac{B}{1-\psi z}.
$$

代入 $z=\phi^{-1}$ 并利用 $\phi-\psi=\sqrt{5}$ 与 $\phi+1=\phi^2$ 得

$$
A = \frac{1+\phi^{-1}}{1-\psi\phi^{-1}} = \frac{\phi+1}{\phi-\psi} = \frac{\phi^2}{\sqrt{5}},
  \qquad
  B = \frac{\psi+1}{\psi-\phi} = -\frac{\psi^2}{\sqrt{5}}.
$$

由推论 2.7（减去两个一阶极点主部后余式恒零），得精确闭式与渐近主项

$$
w_n = \frac{\phi^{n+2} - \psi^{n+2}}{\sqrt{5}} = F_{n+2},
  \qquad
  w_n = \frac{\phi^{n+2}}{\sqrt{5}} + O\bigl(|\psi|^{n}\bigr).
$$

检验 $n=5$：递推序列为 $w_0=1, w_1=2, w_2=3, w_3=5, w_4=8, w_5=13$；主项给出 $\phi^7/\sqrt{5}\approx 12.9846$，截断误差 $|\psi|^7/\sqrt{5}\approx 0.0154$，四舍五入精确复原 $w_5=13$。

### 2.2

由 $\mathcal{B}=\mathcal{E}+\mathcal{Z}\times\mathcal{B}\times\mathcal{B}$ 译得二次方程 $z C(z)^2 - C(z) + 1 = 0$，两支形式解为

$$
C_{\pm}(z) = \frac{1 \pm \sqrt{1-4z}}{2z}.
$$

对正号支，分子 $1+\sqrt{1-4z} = 2 - 2z + O(z^2)$ 在 $z=0$ 处取值为 $2\neq 0$，除以 $2z$ 后产生极点 $z^{-1} - 1 + O(z)$，不属于形式幂级数环 ${\mathbb{Q}}[[z]]$（亦不满足 $C(0)=1$）。相反，负号支分子 $1-\sqrt{1-4z} = 2z + 2z^2 + O(z^3)$ 恰含因子 $2z$，消去后满足 $C_-(0)=1$，故唯一解为 $C(z)=\frac{1-\sqrt{1-4z}}{2z}$。

为求二阶渐近展开，写 $C(z) = \frac{1}{2z} - \frac{1}{2z}(1-4z)^{1/2}$，故对 $n\ge 0$ 有

$$
C_n = -\frac{1}{2}[z^{n+1}](1-4z)^{1/2}
  = -\frac{1}{2}\cdot 4^{n+1}[u^{n+1}](1-u)^{1/2}
  = -2\cdot 4^n [u^{n+1}](1-u)^{1/2}.
$$

在定理 2.9 中取 $\alpha=-1/2$ 与指标 $m=n+1$，注意到 $\Gamma(-1/2)=-2\sqrt{\pi}$ 且 $\frac{\alpha(\alpha-1)}{2}=\frac{3}{8}$，得

$$
[u^{n+1}](1-u)^{1/2}
  = \frac{(n+1)^{-3/2}}{-2\sqrt{\pi}}\!\left(1 + \frac{3}{8(n+1)} + O(n^{-2})\right).
$$

再利用 $(n+1)^{-3/2} = n^{-3/2}\bigl(1-\frac{3}{2n}+O(n^{-2})\bigr)$ 与 $\frac{3}{8(n+1)}=\frac{3}{8n}+O(n^{-2})$ 相乘：

$$
C_n = \frac{4^n}{\sqrt{\pi}\,n^{3/2}}\!\left(1 - \frac{3}{2n} + O(n^{-2})\right)\!\left(1 + \frac{3}{8n} + O(n^{-2})\right)
  = \frac{4^n}{\sqrt{\pi}\,n^{3/2}}\!\left(1 - \frac{9}{8n} + O(n^{-2})\right).
$$

### 2.3

**(1) 分析 $F(z)=(1-z^3)^{-1}$**。分母根为三次单位根 $1, \omega, \omega^2$（$\omega=e^{2\pi i/3}$），均位于单位圆 $|z|=1$ 上，故收敛半径 $R=1$，三个点皆为一阶主奇点。因 $\frac{\mathrm{d}}{\mathrm{d} z}(1-z^3)\big|_{z=\zeta} = -3\zeta^2 = -3\zeta^{-1}$，在每个 $\zeta\in\{1,\omega,\omega^2\}$ 处的主部为 $\frac{1/3}{1-z/\zeta}$，且三项主部之和恰等于 $F(z)$。由推论 2.7 得精确公式

$$
[z^n]F(z) = \frac{1 + \omega^{-n} + \omega^{-2n}}{3}
  = \begin{cases} 1, & 3\mid n, \\ 0, & 3\nmid n. \end{cases}
$$

三处极点同为最高阶（$r_j=1$）且模长相同，贡献量级完全一致；若仅保留 $z=1$ 处主部 $\frac{1/3}{1-z}$，会将所有系数错估为常数 $1/3$，对 $3\mid n$ 相对误差恒为 $2/3$，对 $3\nmid n$ 则把零系数误判为 $1/3$。

**(2) 分析 $G(z)=(1-z)^{-2}(1+z)^{-1}$**。收敛半径 $R=1$，主奇点为 $z=1$（二阶极点）与 $z=-1$（一阶极点）。在 $z=1$ 处令 $u=1-z$，得 $G(z)=u^{-2}(2-u)^{-1} = \frac{1}{2}u^{-2}+\frac{1}{4}u^{-1}+O(1)$；在 $z=-1$ 处令 $v=1+z$，得 $G(z)=(2-v)^{-2}v^{-1} = \frac{1}{4}v^{-1}+O(1)$。三项主部之和恒等于 $G(z)$，故

$$
[z^n]G(z) = \frac{n+1}{2} + \frac{1}{4} + \frac{(-1)^n}{4}.
$$

尽管 $z=-1$ 也在收敛圆上，但其极点阶数（$1$ 阶）严格低于 $z=1$ 的极点阶数（$2$ 阶），因此其贡献 $O(1)$ 相对于主项 $\frac{n+1}{2}$ 仅为 $O(n^{-1})$ 相对小量，单取 $z=1$ 主部仍给出正确的一阶渐近 $\frac{n}{2}\bigl(1+O(n^{-1})\bigr)$。

### 2.4

令 $g(u)\coloneqq u e^{-u}$。因 $g(0)=0$ 且 $g'(0)=1\neq 0$，由反函数定理，$g$ 在原点充分小邻域内是双全纯映射，其解析逆函数 $T(z)$ 满足 $T(0)=0$ 且 $T(z)e^{-T(z)}=z$，与 (2.1) 唯一形式解重合。

对 $n\ge 1$，先用分部积分或直接对 $T'(z)$ 提取 $[z^{n-1}]T'(z) = n[z^n]T(z)$：在围绕原点的充分小正向圆周 $\gamma_z$ 上，将其换元为小圆周 $\gamma_u$ 在 $g$ 下的像（局部单叶性保证缠绕数仍为 $1$），且 $T'(z)\,\mathrm{d} z = \mathrm{d} u$，故

$$
\begin{aligned}
n[z^n]T(z)
  &= \frac{1}{2\pi i}\oint_{\gamma_z} \frac{T'(z)}{z^n}\,\mathrm{d} z
   = \frac{1}{2\pi i}\oint_{\gamma_u} \frac{\mathrm{d} u}{(u e^{-u})^n} \\
  &= \frac{1}{2\pi i}\oint_{\gamma_u} \frac{e^{nu}}{u^n}\,\mathrm{d} u
   = [u^{n-1}]e^{nu}
   = \frac{n^{n-1}}{(n-1)!}.
\end{aligned}
$$

两端同乘 $(n-1)!$ 即得 $t_n = n![z^n]T(z) = n^{n-1}$。

下作奇点展开：由于 $g'(u)=(1-u)e^{-u}$ 在 $[0,1)$ 严格为正而在 $u=1$ 处首次为零，映射在 $u=1$（对应 $z=g(1)=e^{-1}$）处失去局部可逆性，由 Pringsheim 定理知 $\rho=e^{-1}$ 为主奇点。令 $u=1-v$（$v=1-T(z)$），展开 $1 - e g(1-v)$：

$$
\begin{aligned}
1 - e z &= 1 - e(1-v)e^{-(1-v)} = 1 - (1-v)e^v \\
          &= 1 - (1-v)\!\left(1 + v + \frac{v^2}{2} + \frac{v^3}{6} + \cdots\right)
           = \frac{v^2}{2} + \frac{v^3}{3} + O(v^4).
\end{aligned}
$$

反解 $v>0$（沿 $z\to (e^{-1})^-$ 时 $T(z)\to 1^-$，取正平方根支），立得

$$
1 - T(z) = v = \sqrt{2(1-ez)} - \frac{2}{3}(1-ez) + O\!\left((1-ez)^{3/2}\right).
$$

由系数非负及 $T(\rho^-)=1$ 可知级数在 $|z|\le\rho$ 上绝对一致收敛。又因各次系数均为正，当 $|z|=\rho$ 且 $z\ne\rho$ 时，$|T(z)|<1$，故 $g'(T(z))\ne0$，反函数定理给出局部解析延拓。结合 $\rho$ 附近的平方根展开，$T$ 在 $\rho$ 的某个 $\Delta$-域内解析。对 $T(z) = 1 - \sqrt{2}(1-ez)^{1/2} + O(1-ez)$ 应用定理 2.10(3)（$\rho=e^{-1},\alpha=-1/2,\Gamma(-1/2)=-2\sqrt{\pi}$）：

$$
[z^n]T(z) \sim -\sqrt{2}\,e^n\frac{n^{-3/2}}{-2\sqrt{\pi}} = \frac{e^n}{\sqrt{2\pi}\,n^{3/2}}.
$$

另一方面，将命题 2.14 的 Stirling 公式代入精确结果 $\frac{t_n}{n!}=\frac{n^{n-1}}{n!}$，同样得 $\frac{n^{n-1}}{\sqrt{2\pi n}(n/e)^n}=\frac{e^n}{\sqrt{2\pi}\,n^{3/2}}$，二者逐因子吻合。

### 2.5

满足 $\pi^2=\mathrm{id}$ 的置换其不相交轮换分解中只允许长度为 $1$（不动点，计 $1$ 种）或长度为 $2$（对换，计 $1$ 种）的轮换。故连通构件 EGF 为 $\widehat{D}(z)=z+\frac{z^2}{2}$，由定理 2.2(2)（$\mathrm{SET}$ 转译）立得对合置换的 EGF 为

$$
\widehat{I}(z) = \exp\!\left(z + \frac{z^2}{2}\right).
$$

验证 $\widehat{I}(z)$ 的 Hayman 可容许性（$R=\infty$）：计算 $a(r)=r+r^2$ 与 $b(r)=r+2r^2$，当 $r\to\infty$ 时二者均趋于 $+\infty$，满足 (H1)。选取 $\theta_0(r)\coloneqq r^{-5/6}$：

- **验证 (H2)**：记 $h(r e^{i\theta}) = r e^{i\theta} + \frac{1}{2}r^2 e^{2i\theta}$。按 $\theta$ 展开至二阶，三次余项阶数为 $O\bigl((r+4r^2)|\theta|^3\bigr)$。在 $|\theta|\le r^{-5/6}$ 上，该余项一致满足 $O(r^2\cdot r^{-5/2}) = O(r^{-1/2})\to 0$，故 $\widehat{I}(r e^{i\theta}) \sim \widehat{I}(r)\exp\bigl(i\theta a(r) - \frac{1}{2}\theta^2 b(r)\bigr)$ 一致成立。
- **验证 (H3)**：在 $r^{-5/6}\le|\theta|\le\pi$ 上，利用 $1-\cos\theta\ge 0$ 与 $\cos(2\theta)=1-2\sin^2\theta$：

$$
\operatorname{Re}\bigl(h(r) - h(r e^{i\theta})\bigr)
    = r(1-\cos\theta) + \frac{r^2}{2}\bigl(1-\cos(2\theta)\bigr)
    = r(1-\cos\theta) + r^2\sin^2\theta.
$$

  若 $|\theta|\in[r^{-5/6}, \pi/2]$，则 $\sin^2\theta \ge \frac{4}{\pi^2}\theta^2 \ge \frac{4}{\pi^2}r^{-5/3}$，于是 $r^2\sin^2\theta \ge \frac{4}{\pi^2}r^{1/3}$；若 $|\theta|\in[\pi/2, \pi]$，则 $1-\cos\theta \ge 1$，于是 $r(1-\cos\theta)\ge r$。两段均满足 $|\widehat{I}(r e^{i\theta})/\widehat{I}(r)| \le \exp(-c r^{1/3}) = o(b(r)^{-1/2})$，验证 (H3)。

由定理 2.13，鞍点方程 $r_n + r_n^2 = n$ 的正解为

$$
r_n = \frac{\sqrt{4n+1}-1}{2} = \sqrt{n}\!\left(1 - \frac{1}{2\sqrt{n}} + \frac{1}{8n} + O(n^{-2})\right).
$$

由此逐项展开指数部分：

$$
\begin{aligned}
r_n + \frac{r_n^2}{2} &= \frac{n + r_n}{2} = \frac{n}{2} + \frac{\sqrt{n}}{2} - \frac{1}{4} + O(n^{-1/2}), \\
  -n\ln r_n &= -\frac{n}{2}\ln n - n\ln\!\left(1 - \frac{1}{2\sqrt{n}} + \frac{1}{8n} + O(n^{-2})\right)
  = -\frac{n}{2}\ln n + \frac{\sqrt{n}}{2} + O(n^{-1/2}),
\end{aligned}
$$

（注意二次项 $-\frac{1}{8n} + \frac{1}{2}\bigl(\frac{1}{2\sqrt{n}}\bigr)^2 = 0$ 恰好抵消）。又 $b(r_n)=r_n+2r_n^2 = 2n-r_n \sim 2n$，将 $n! \sim \sqrt{2\pi n}\,n^n e^{-n}$ 代入 $I_n = n![z^n]\widehat{I}(z) \sim n!\frac{\widehat{I}(r_n)}{r_n^n\sqrt{2\pi b(r_n)}}$：

$$
I_n \sim \frac{\sqrt{2\pi n}}{\sqrt{2\pi\cdot 2n}}\,n^{n - n/2}\exp\!\left(-n + \frac{n}{2} + \sqrt{n} - \frac{1}{4}\right)
  = \frac{1}{\sqrt{2}}\,n^{n/2}\exp\!\left(-\frac{n}{2} + \sqrt{n} - \frac{1}{4}\right).
$$

### 2.6

固定点 $n$ 要么自成 $1$-轮换（余下 $n-1$ 个元素有 $I_{n-1}$ 种对合），要么与其余 $n-1$ 个元素之一结成 $2$-轮换（余下 $n-2$ 个元素有 $I_{n-2}$ 种对合），故得精确整数递推 $I_n = I_{n-1} + (n-1)I_{n-2}$（$I_0=I_1=1$）。在鞍点圆周 $r_n=(\sqrt{4n+1}-1)/2$ 上实施 Cauchy 围道梯形求积，并与精确鞍点 Hayman 公式 $I_n^{\mathrm{Hay}}(r_n)$（保留 $r_n$ 精确值，误差阶 $O(n^{-1})$）及闭式渐近 $I_n^{\mathrm{asy}}$（因 $r_n$ 截断引入 $O(n^{-1/2})$ 误差）作对数空间比较（避免大整数阶乘溢出）。自包含实现如下：

```python
import math
import numpy as np
from scipy.special import gammaln

def exact_involutions(max_n):
    inv = [1, 1]
    for k in range(2, max_n + 1):
        inv.append(inv[-1] + (k - 1) * inv[-2])
    return inv

def cauchy_involution(n, num_pts=512):
    r = 0.5 * (math.sqrt(4.0 * n + 1.0) - 1.0)
    theta = np.linspace(0.0, 2.0 * np.pi, num_pts,
                        endpoint=False)
    z = r * np.exp(1j * theta)
    # 减去峰值实部 r + r*r/2 防止大 n 指数溢出
    shift = r + 0.5 * r * r
    vals = np.exp(z + 0.5 * z * z - shift - 1j * n * theta)
    mean_re = float(np.real(np.mean(vals)))
    log_est = (float(gammaln(n + 1)) + shift
               - n * math.log(r) + math.log(mean_re))
    return log_est, r

def main():
    inv = exact_involutions(60)
    print("  n | cauchy_err |   hay_err |   asy_err")
    prev_hay, prev_asy = 1.0, 1.0
    for n in (10, 20, 40, 60):
        log_ex = math.log(inv[n])
        log_c, r = cauchy_involution(n)
        b_val = r + 2.0 * r * r
        log_hay = (float(gammaln(n + 1)) + r + 0.5 * r * r
                   - n * math.log(r)
                   - 0.5 * math.log(2.0 * math.pi * b_val))
        log_asy = (-0.5 * math.log(2.0)
                   + 0.5 * n * math.log(n)
                   - 0.5 * n + math.sqrt(n) - 0.25)
        ec = abs(math.expm1(log_c - log_ex))
        eh = abs(math.expm1(log_hay - log_ex))
        ea = abs(math.expm1(log_asy - log_ex))
        assert ec < 1e-12 and eh < ea
        assert eh < prev_hay and ea < prev_asy
        prev_hay, prev_asy = eh, ea
        print(f"{n:3d} | {ec:10.2e} | {eh:9.2e} | {ea:9.2e}")

if __name__ == "__main__":
    main()
```

**实际运行输出与解读**：

```text
  n | cauchy_err |   hay_err |   asy_err
 10 |   1.78e-15 |  1.41e-02 |  7.69e-02
 20 |   3.55e-15 |  7.85e-03 |  5.67e-02
 40 |   1.42e-14 |  4.03e-03 |  4.17e-02
 60 |   4.26e-14 |  2.71e-03 |  3.47e-02
```

数据清晰验证了两阶误差机制：其一，扣除峰值指数后沿精确鞍点圆周作 $512$ 点梯形求积，在 $n=60$（$I_{60}\approx 2.73\times 10^{43}$）处仍达到 $4.26\times 10^{-14}$ 精度；其二，保留精确鞍点 $r_n$ 的 Hayman 公式 `hay_err` 随 $n$ 翻倍近似减半（$1.41\times 10^{-2}\to 7.85\times 10^{-3}\to 4.03\times 10^{-3}$，严格吻合 $O(n^{-1})$），而闭式展开 `asy_err` 因截断 $r_n$ 引入 $O(n^{-1/2})$ 修正，衰减速率明显更慢（$n$ 增至 $4$ 倍时误差仅近似减半：$7.69\times 10^{-2}\to 4.17\times 10^{-2}$）。

## 第 3 章\quad极值图论、图结构与线性代数/熵方法

### 3.1

由定理 3.4（Turán 定理），禁 $K_4$（即 $r=3$）的唯一极值图为 $T_{11,3}$。将 $11$ 尽可能均分为 $3$ 部，各部大小必为 $4,4,3$，故边数为

$$
\mathrm{ex}(11, K_4) = e(T_{11,3})
  = \binom{11}{2} - \binom{4}{2} - \binom{4}{2} - \binom{3}{2}
  = 55 - 6 - 6 - 3 = 40.
$$

（直接按跨部乘积计：$4\cdot 4 + 4\cdot 3 + 4\cdot 3 = 40$。）二次上界给出 $\left(1-\frac{1}{3}\right)\frac{11^2}{2} = \frac{121}{3} = 40\tfrac{1}{3}$，余差恰为 $\frac{1}{3}$（因 $11\equiv 2\pmod 3$，两部比平均值多 $1/3$、一部少 $2/3$，平方偏差之和除以 $2$ 恰为 $\frac{1}{2}\bigl(\frac{1}{9}+\frac{1}{9}+\frac{4}{9}\bigr)=\frac{1}{3}$）。

对 $n=7$ 禁 $K_3$（$r=2$），唯一极值图为平衡完全二部图 $T_{7,2}=K_{3,4}$，边数为 $\mathrm{ex}(7, K_3)=\lfloor 7^2/4\rfloor = 12$；二次上界 $7^2/4=12.25$，余差为 $1/4$。

### 3.2

**(1) 二部平面图边数上界**。不妨设 $G$ 为含 $n\ge 3$ 个顶点的连通简单二部平面图（若 $G$ 不连通，可在共面相邻的不同分量之间适当翻转一侧二部着色后补加桥边，反复合并至连通，保持简单、二部与平面性且边数不减）。由于 $G$ 连通、$n\ge 3$、简单且无奇圈，平面嵌入中每个面的边界闭游走长度（桥边两侧各计一次）至少为 $4$。对所有面边界闭游走长度求和，每条边恰被计数两次，故 $2e\ge 4f \Rightarrow f\le e/2$。代入 Euler 公式 $n - e + f = 2$ 得

$$
2 = n - e + f \le n - e + \frac{e}{2} = n - \frac{e}{2}
  \implies e \le 2n - 4.
$$

对完全二部图 $K_{3,3}$，有 $n=6$ 与 $e=9 > 2\cdot 6 - 4 = 8$，故 $K_{3,3}$ 必非平面图。

**(2) 色数与边色数**。

- 对 $5$-圈 $C_5$：最大度 $\Delta=2$，因含奇圈故 $\chi(C_5)>2$，而依次染 $1,2,1,2,3$ 可行，故 $\chi(C_5)=3$；同理任何边着色中每种颜色形成匹配（至多含 $\lfloor 5/2\rfloor=2$ 条边），$2$ 色至多覆盖 $4<5$ 条边，而交替染 $1,2,1,2,3$ 可行，故 $\chi'(C_5)=3$。
- 对 Petersen 图 $P$：顶点数为 $\binom{5}{2}=10$，每个 $2$-元子集 $\{a,b\}$ 恰与余下 $3$ 个元素构成的 $\binom{3}{2}=3$ 个 $2$-元子集不相交，故 $P$ 是 $3$-正则图且有 $15$ 条边。首先确认 $P$ 的围长为 $5$：若存在三角形，则需要 $\{1,2,3,4,5\}$ 的三个两两不相交的 $2$-元子集，需占 $6>5$ 个元素，不可能；若存在 $4$-圈 $A\text{-}B\text{-}C\text{-}D\text{-}A$，因相异 $2$-元子集 $B,D$ 满足 $|B\cup D|\ge 3$，补集 $[5]\setminus(B\cup D)$ 至多含 $2$ 个元素，不可能包含两个相异的 $2$-元子集 $A,C$，故无 $4$-圈；而 $\{1,2\}\text{-}\{3,4\}\text{-}\{5,1\}\text{-}\{2,3\}\text{-}\{4,5\}\text{-}\{1,2\}$ 是一条 $5$-圈。

  因含奇圈 $C_5$ 故 $\chi(P)\ge 3$；又将 $V(P)$ 划分为三个独立集 $I_1=\{\{1,j\}:j>1\}$、$I_2=\{\{2,j\}:j>2\}$ 与 $I_3=\binom{\{3,4,5\}}{2}$ 即得合法 $3$-着色，故 $\chi(P)=3$。至于边色数，由 Vizing 定理 $\chi'(P)\in\{3,4\}$。反设存在正常 $3$-边着色，因 $P$ 为 $3$-正则图，三种颜色各自构成一个含 $5$ 条边的完美匹配，任取其中两种颜色的并集便形成覆盖全部 $10$ 顶点的偶圈分解。然而 $P$ 围长为 $5$，任意偶圈长度至少为 $6$，而 $10$ 拆分为不小于 $6$ 的偶数之和仅有单圈 $10$ 一种可能，即 $P$ 必含一条 Hamilton $10$-圈 $C=(v_0,v_1,\dots,v_9,v_0)$。余下 $5$ 条边必为 $C$ 上构成完美匹配的 $5$ 条弦；为避免产生 $3$-圈或 $4$-圈，每条弦两端沿圈距离 $d_C$ 只能为 $4$ 或 $5$。若全部 $5$ 条弦距离均为 $5$，则弦 $v_0 v_5$ 与 $v_1 v_6$ 连同圈边 $v_0 v_1, v_5 v_6$ 构成 $4$-圈，矛盾。否则至少有一条距离为 $4$ 的弦，由对称性不妨设 $v_0 v_4$ 为弦。考察顶点 $v_5$，沿圈距其 $4$ 或 $5$ 的点仅有 $v_9, v_0, v_1$：其中 $v_0$ 已与 $v_4$ 配对，若连 $v_5 v_1$ 则 $v_0 v_1 v_5 v_4 v_0$ 为 $4$-圈，故必有弦 $v_5 v_9$。余下 $3$ 条弦只能在 $\{v_1,v_2,v_3\}$ 与 $\{v_6,v_7,v_8\}$ 之间形成匹配，且禁用距离为 $3$ 的边 $v_1 v_8$ 与 $v_3 v_6$。检验 $v_2$ 的配对点：若连 $v_2 v_6$ 则迫使连 $v_1 v_7$，产生 $4$-圈 $v_1 v_2 v_6 v_7 v_1$；若连 $v_2 v_7$ 则迫使连 $v_1 v_6$，产生 $4$-圈 $v_1 v_2 v_7 v_6 v_1$；若连 $v_2 v_8$ 则迫使连 $v_3 v_7$，产生 $4$-圈 $v_2 v_3 v_7 v_8 v_2$。各种情形皆与围长为 $5$ 矛盾，故 $P$ 非 Hamilton 图且不存在 $3$-边着色，从而 $\chi'(P)=4$。

### 3.3

固定 $r\ge 1$，对顶点数 $n$ 作归纳。当 $n\le r$ 时，$T_{n,r}=K_n$，结论平凡。现设 $n>r$ 且对一切少于 $n$ 个顶点的 $K_{r+1}$-自由图结论均成立。取 $n$-顶点 $K_{r+1}$-自由图 $G$ 中边数最大者。由于边数极大且 $n>r$，$G$ 必包含一个 $r$-团 $K$（否则可不断补边直至首次出现 $K_r$ 而仍无 $K_{r+1}$）。记 $U\coloneqq V(G)\setminus K$（$|U|=n-r$）。

将 $G$ 的边分为三部分统计：

1. $K$ 内部边数恰为 $\binom{r}{2}$；
2. 任意顶点 $u\in U$ 至多与 $K$ 中 $r-1$ 个顶点相邻（否则 $u$ 连同 $K$ 构成 $K_{r+1}$），故跨边数 $e(K, U)\le (r-1)(n-r)$；
3. 诱导子图 $G[U]$ 仍为 $K_{r+1}$-自由，由归纳假设有 $e(G[U])\le e(T_{n-r, r})$。

相加得

$$
e(G) = \binom{r}{2} + e(K,U) + e(G[U])
  \le \binom{r}{2} + (r-1)(n-r) + e(T_{n-r, r}).
$$

另一方面，在 Turán 图 $T_{n,r}$ 中从 $r$ 个独立部里各选 $1$ 个顶点构成一个 $r$-团 $K^*$，余下 $n-r$ 个顶点恰好诱导同构于 $T_{n-r, r}$ 的平衡完全 $r$-部图，且每个余下顶点恰与 $K^*$ 中不同部的 $r-1$ 个顶点相连。因此上式右端严格等于 $e(T_{n,r})$。故 $e(G)\le e(T_{n,r})$，归纳完成。

### 3.4

设 $G=(V,E)$ 为 $n$-顶点无三角形图，边数 $m=|E|$（$m=0$ 时平凡）。对任意边 $uv\in E$，由于无三角形，开邻域 $N(u)$ 与 $N(v)$ 必不相交，故 $d(u)+d(v)\le n$。对所有 $m$ 条边求和，注意到每个顶点 $v$ 的度数 $d(v)$ 在左端恰被累加 $d(v)$ 次：

$$
\sum_{v\in V} d(v)^2 = \sum_{uv\in E} \bigl(d(u)+d(v)\bigr) \le m n.
$$

另一方面，由握手引理 $\sum_{v\in V} d(v)=2m$ 与 Cauchy–Schwarz 不等式，

$$
4m^2 = \Bigl(\sum_{v\in V} d(v)\Bigr)^2 \le n\sum_{v\in V} d(v)^2 \le m n^2.
$$

当 $m>0$ 时两端除以 $4m$ 得 $m\le n^2/4$，因 $m$ 为整数故 $m\le\lfloor n^2/4\rfloor$。

现设 $n=2k$ 为偶数且取等 $m=k^2$。上述两处不等式必同时取等：

1. Cauchy–Schwarz 取等迫使所有顶点度数相等，故对一切 $v\in V$ 有 $d(v)=\frac{2m}{n}=k$。
2. 任取一顶点 $u\in V$，记 $A\coloneqq N(u)$（$|A|=k$）与 $B\coloneqq V\setminus A$（$|B|=k$，含 $u$）。因 $G$ 无三角形，$A$ 中任意两点无边，故 $A$ 是独立集；于是每个 $a\in A$ 的全部 $k$ 个邻点都必须落在 $B$ 中，迫使 $A$ 与 $B$ 之间连满全部 $k^2$ 条边。既然总边数已达 $m=k^2$，故 $B$ 内部也无任何边，即 $G\cong K_{k,k}$ 在同构意义下唯一。

### 3.5

**(1) 上界 $R(3,3,3)\le 17$**。对 $K_{17}$ 的边任作红、蓝、绿三着色，任取一顶点 $v$，其余 $16$ 条关联边由鸽巢原理至少有 $\lceil 16/3\rceil=6$ 条同色（不妨设红色），记该同色邻点集为 $S$（$|S|\ge 6$）。若 $S$ 内部存在一条红边，则连同 $v$ 形成红三角形；否则 $S$ 内部仅使用蓝、绿两色。由例 3.6(1) 已知 $R(3,3)=6$，故 $S$ 内部必含蓝三角形或绿三角形。从而 $R(3,3,3)\le 17$。

**(2) 下界 $R(3,3,3)>16$（$\mathbb{F}_{16}$ 陪集着色）**。取 $16$ 元有限域 $\mathbb{F}_{16} \cong \mathbb{F}_2[x]/(x^4+x+1)$，其乘法群 $\mathbb{F}_{16}^\times$ 为 $15$ 阶循环群，记生成元为 $g$（即 $x$ 的剩余类）。令 $H_0 \coloneqq \langle g^3\rangle = \{1, g^3, g^6, g^9, g^{12}\}$ 为 $\mathbb{F}_{16}^\times$ 的 $5$ 阶立方子群，三个陪集 $H_0, H_1=g H_0, H_2=g^2 H_0$ 构成 $\mathbb{F}_{16}^\times$ 的划分。

将 $K_{16}$ 的顶点与 $\mathbb{F}_{16}$ 一一对应。因 $\mathbb{F}_{16}$ 特征为 $2$，对任意 $u\neq v$ 有 $u-v = v-u \in\mathbb{F}_{16}^\times$；将无向边 $uv$ 染为颜色 $c\in\{0,1,2\}$ 当且仅当 $u-v\in H_c$。若存在颜色 $c$ 的单色三角形 $(u,v,w)$，记 $a=u-v, b=v-w\in H_c$，则 $a+b = u-w \in H_c$；两边同乘 $a^{-1}\in H_c^{-1}$ 推出 $1 + b a^{-1}\in H_0$（因为 $b a^{-1}\in H_0$ 且 $a^{-1} H_c = H_0$），等价于在 $H_0$ 中存在两元素和为 $1$（即 $x+y=1, x,y\in H_0$）。然而在 $\mathbb{F}_2[x]/(x^4+x+1)$ 中显式列出 $H_0$ 全部 $5$ 个元素：

$$
1,\quad x^3,\quad x^6 = x^3+x^2,\quad x^9 = x^3+x,\quad x^{12} = x^3+x^2+x+1.
$$

逐对检查 $1 + H_0 = \{0,\ x^3+1,\ x^3+x^2+1,\ x^3+x+1,\ x^3+x^2+x\}$，与 $H_0$ 完全不相交。故该 $3$-着色不含任何单色三角形，证得 $R(3,3,3)=17$。

### 3.6

利用 $\mathbb{F}_2$ 高斯消元（按位异或行消去）验证 Oddtown 与 Eventown 的矩阵秩对比，并在完全图、Turán 图 $T_{n,3}$ 与固定种子伪随机图上计算精确三角形数与推论 3.25 的 Shearer 上界 $(2m)^{3/2}/6$ 之比。自包含 Python 程序如下：

```python
import math
import numpy as np

def gf2_rank(mat):
    # 在 F2 上高斯消元求矩阵秩
    a = (mat.copy() % 2).astype(np.uint8)
    rows, cols = a.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if a[i, c] == 1:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            a[[r, piv]] = a[[piv, r]]
        for i in range(rows):
            if i != r and a[i, c] == 1:
                a[i] ^= a[r]
        r += 1
        if r == rows:
            break
    return r

def count_triangles(adj):
    # 邻接矩阵三次方迹 $\Tr(A^3)/6$ 为无序三角形数
    a = adj.astype(np.int64)
    return int(np.trace(a @ a @ a)) // 6

def main():
    # 1. Oddtown (n=8) 与 Eventown ($n=8, 2^4=16$) 秩核验
    n = 8
    odd_m = np.eye(n, dtype=np.uint8)
    odd_gram = (odd_m @ odd_m.T) % 2
    assert np.array_equal(odd_gram, np.eye(n, dtype=np.uint8))
    assert gf2_rank(odd_m) == n

    pairs = np.zeros((4, n), dtype=np.uint8)
    for k in range(4):
        pairs[k, 2 * k] = 1
        pairs[k, 2 * k + 1] = 1
    ev_rows = []
    for mask in range(16):
        vec = np.zeros(n, dtype=np.uint8)
        for k in range(4):
            if (mask >> k) & 1:
                vec ^= pairs[k]
        ev_rows.append(vec)
    ev_m = np.array(ev_rows, dtype=np.uint8)
    ev_gram = (ev_m @ ev_m.T) % 2
    assert np.all(ev_gram == 0)
    ev_rk = gf2_rank(ev_m)
    assert ev_rk == 4
    print(f"Oddtown n=8: m=8, rank={gf2_rank(odd_m)}")
    print(f"Eventown n=8: m=16, rank={ev_rk}, Gram=0")

    # 2. Shearer 三角形上界 $T(G) \le (2m)^{3/2}/6$
    print("graph     |   m |    T | shearer |  ratio")
    rng = np.random.default_rng(202503)
    # 构造 K12, Turan T(12,3), 与 24 点随机稠密图 G(24,0.5)
    k12 = np.ones((12, 12), dtype=int) - np.eye(12, dtype=int)
    t12 = np.zeros((12, 12), dtype=int)
    for u in range(12):
        for v in range(12):
            if (u % 3) != (v % 3):
                t12[u, v] = 1
    r24 = np.zeros((24, 24), dtype=int)
    for u in range(24):
        for v in range(u + 1, 24):
            if rng.random() < 0.5:
                r24[u, v] = r24[v, u] = 1

    for name, adj in [("K_12", k12), ("T(12,3)", t12),
                      ("G(24,.5)", r24)]:
        m = int(adj.sum()) // 2
        tri = count_triangles(adj)
        bnd = ((2.0 * m) ** 1.5) / 6.0
        assert tri <= bnd + 1e-9
        print(f"{name:9s} | {m:3d} | {tri:4d} | "
              f"{bnd:7.1f} | {tri / bnd:6.4f}")

if __name__ == "__main__":
    main()
```

**实际运行输出与解读**：

```text
Oddtown n=8: m=8, rank=8
Eventown n=8: m=16, rank=4, Gram=0
graph     |   m |    T | shearer |  ratio
K_12      |  66 |  220 |   252.8 | 0.8704
T(12,3)   |  48 |   64 |   156.8 | 0.4082
G(24,.5)  | 154 |  348 |   900.9 | 0.3863
```

实验结果清晰印证两类理论界：在 $n=8$ 上，Eventown 虽装入 $16=2^4$ 个偶交集合，但全部向量落在 $4$ 维自正交子空间（$MM^\top\equiv 0\pmod 2$）内；而在三角形计数中，完全图 $K_{12}$ 的比值已达 $0.8704$（随 $n\to\infty$，对 $K_n$ 有 $T/\bigl((2m)^{3/2}/6\bigr) = \frac{n(n-1)(n-2)}{(n(n-1))^{3/2}}\to 1$，表明 Shearer 上界常系数 $\frac{1}{6}$ 渐近严格不可改进），而三部 Turán 图与随机图则显著低于该极值包络。

## 第 4 章\quad概率方法与随机图相变

### 4.1

记 $q\coloneqq1-p\in(0,1)$。单个顶点 $u$ 孤立需缺失与其相连的全部 $n-1$ 条边，故 $\mathbb{P}(A_u)=q^{n-1}$。对两个互异顶点 $u,v$，二者同时孤立需缺失 $u$ 与 $V\setminus\{u,v\}$ 之间的 $n-2$ 条边、$v$ 与 $V\setminus\{u,v\}$ 之间的 $n-2$ 条边，以及公共边 $uv$，共计 $2n-3$ 条边。于是

$$
\mathbb{P}(A_u\cap A_v) = q^{2n-3} = \frac{1}{q}\,q^{2(n-1)} > \mathbb{P}(A_u)\mathbb{P}(A_v),
$$

因 $0<q<1$ 故 $1/q > 1$，协方差严格为正：

$$
\operatorname{Cov}(\mathbf{1}_{A_u}, \mathbf{1}_{A_v})
  = q^{2n-3} - q^{2n-2} = p\,q^{2n-3} > 0.
$$

（直观上：已知 $u$ 孤立已提前保证公共边 $uv$ 缺失，使 $v$ 只需再缺 $n-2$ 条边，从而提高 $v$ 孤立的条件概率。）记 $\mu=\mathbb{E}[X]=n q^{n-1}$，展开方差得

$$
\operatorname{Var}(X) = n q^{n-1}(1 - q^{n-1}) + n(n-1) p q^{2n-3},
$$

除以 $\mu^2 = n^2 q^{2n-2}$ 化简即得精确相对方差公式

$$
\frac{\operatorname{Var}(X)}{\mu^2} = \frac{1}{\mu} + \frac{1 - 1/n}{1-p} - 1
  = \frac{1}{\mu} + \frac{p - 1/n}{1-p}.
$$

### 4.2

每个 $4$-元顶点子集形成 $K_4$ 需全部 $\binom{4}{2}=6$ 条边同时存在（概率 $p^6$），故 $\mu \coloneqq \mathbb{E}[X_{K_4}] = \binom{n}{4}p^6 \sim \frac{n^4 p^6}{24}$。

1. **下侧（$p = o(n^{-2/3})$）**：此时 $n^4 p^6 = (n^{2/3}p)^6 \to 0$，由一阶矩方法（命题 4.2(1)）得 $\mathbb{P}(X_{K_4}\ge 1)\le\mu\to 0$。
2. **上侧（$n^{-2/3} = o(p)$）**：此时 $\mu\to\infty$。两个互异的 $4$-元子集 $S_1,S_2$ 对应的 $K_4$ 事件不独立，当且仅当 $|S_1\cap S_2|\in\{2,3\}$（共享 $0$ 或 $1$ 个顶点时不共享任何边，相互独立）：

- 共享 $2$ 个顶点（共享 $1$ 条边，并集共 $6$ 点 $11$ 边）：有序对数为 $\binom{n}{4}\binom{4}{2}\binom{n-4}{2} = O(n^6)$，每对联合概率 $p^{11}$，贡献 $\Delta_2 = O(n^6 p^{11})$；
- 共享 $3$ 个顶点（共享 $3$ 条边，并集共 $5$ 点 $9$ 边）：有序对数为 $\binom{n}{4}\binom{4}{3}(n-4) = O(n^5)$，每对联合概率 $p^9$，贡献 $\Delta_3 = O(n^5 p^9)$。

  分别除以 $\mu^2 = \Theta(n^8 p^{12})$：

$$
\begin{aligned}
\frac{\Delta_2}{\mu^2} &= O\!\left(\frac{1}{n^2 p}\right) = O\!\left(\frac{1}{n^{4/3}(n^{2/3}p)}\right) \to 0, \\
    \frac{\Delta_3}{\mu^2} &= O\!\left(\frac{1}{n^3 p^3}\right) = O\!\left(\frac{1}{n(n^{2/3}p)^3}\right) \to 0.
\end{aligned}
$$

故 $\Delta/\mu^2 = (\Delta_2+\Delta_3)/\mu^2 \to 0$，由命题 4.2(2) 立得 $\mathbb{P}(X_{K_4}>0)\to 1$，证得 $p^*(n)=n^{-2/3}$ 为 $K_4$ 阈值函数。

### 4.3

取 $p=c/n$（当 $n>c$ 时 $p\in(0,1)$）。由习题 4.1，期望孤立点比例为

$$
\frac{\mu}{n} = \left(1 - \frac{c}{n}\right)^{n-1}
  = \exp\!\left(-(n-1)\!\left(\frac{c}{n} + O(n^{-2})\right)\right)
  = e^{-c} + O\!\left(\frac{1}{n}\right) \longrightarrow e^{-c}.
$$

同时利用习题 4.1 的精确方差公式计算 $\operatorname{Var}(X/n)$：

$$
\operatorname{Var}\!\left(\frac{X}{n}\right)
  = \frac{\mu^2}{n^2}\!\left(\frac{1}{\mu} + \frac{c/n - 1/n}{1 - c/n}\right)
  = \frac{\mu}{n^2} + \left(\frac{\mu}{n}\right)^2 \frac{c-1}{n-c}
  = O\!\left(\frac{1}{n}\right).
$$

对任意给定 $\varepsilon>0$，当 $n$ 充分大时满足 $|\mu/n - e^{-c}| < \varepsilon/2$。由三角不等式与 Chebyshev 不等式：

$$
\mathbb{P}\!\left(\left|\frac{X}{n} - e^{-c}\right| > \varepsilon\right)
  \le \mathbb{P}\!\left(\left|\frac{X}{n} - \frac{\mu}{n}\right| > \frac{\varepsilon}{2}\right)
  \le \frac{4\,\operatorname{Var}(X/n)}{\varepsilon^2}
  = O\!\left(\frac{1}{\varepsilon^2 n}\right) \to 0,
$$

从而 $X/n \xrightarrow{\mathbb{P}} e^{-c}$。

### 4.4

对任意正整数 $n$，将 $K_n$ 的每条边独立均匀随机染为红或蓝，记单色 $k$-团总数为 $X$，则 $\mathbb{E}[X] = \binom{n}{k} 2^{1-\binom{k}{2}}$。由于随机变量 $n - X$ 的期望为 $n - \mathbb{E}[X]$，必存在一种确定着色使得单色 $k$-团的个数 $X \le \bigl\lfloor \binom{n}{k} 2^{1-\binom{k}{2}}\bigr\rfloor$。

在该确定着色中，从每一个单色 $k$-团内任选并删去 $1$ 个顶点（若删点后已破坏多个团则无需多删）。余下诱导子图不含任何单色 $k$-团，且顶点数至少为

$$
n - X \ge n - \binom{n}{k} 2^{1-\binom{k}{2}},
$$

由此立得 $R(k,k) > n - \binom{n}{k} 2^{1-\binom{k}{2}}$。

为优化 $n$，令 $f(n) \coloneqq n - \frac{n^k}{k!} 2^{1-\binom{k}{2}}$ 并对连续变量 $n$ 求导置零：

$$
f'(n) = 1 - \frac{n^{k-1}}{(k-1)!} 2^{1-\binom{k}{2}} = 0
  \implies n^* = \Bigl((k-1)!\,2^{\binom{k}{2}-1}\Bigr)^{1/(k-1)}.
$$

此时 $\frac{(n^*)^k}{k!} 2^{1-\binom{k}{2}} = \frac{n^*}{k}$，故最优余留顶点数为 $f(n^*) = \bigl(1 - \frac{1}{k}\bigr) n^*$。代入 Stirling 公式 $(k-1)! \sim \sqrt{2\pi/k}\,(k/e)^k$：

$$
n^* \sim \frac{k}{e}\cdot 2^{k/2},
  \qquad
  R(k,k) \ge \bigl(1 - o(1)\bigr)\frac{k}{e}\,2^{k/2}.
$$

对照定理 4.3 的一阶矩渐近下界 $\frac{k}{e\sqrt{2}}2^{k/2}$，删除法将渐近常系数提升了 $\sqrt{2}$ 倍。

### 4.5

若 $D=0$，相邻顶点的列表互不相交，任意选色即可。下设 $D\ge1$。为每个顶点 $v\in V(G)$ 独立均匀随机地从其列表 $C(v)$ 中选取一个颜色 $X_v\in C(v)$（每个颜色被选中概率为 $1/L$）。对每条边 $e=uv\in E(G)$ 及任意共享颜色 $c\in C(u)\cap C(v)$，定义坏事件

$$
A_{e,c} \coloneqq \{X_u = c \text{ 且 } X_v = c\}.
$$

显然若所有坏事件 $A_{e,c}$ 均不发生，则所得随机着色为合法列表着色。

计算单事件概率与依赖度：

1. 由 $X_u, X_v$ 独立，$\mathbb{P}(A_{e,c}) = \frac{1}{L^2} \eqqcolon p$。
2. 事件 $A_{e,c}$ 仅依赖随机变量 $\{X_u, X_v\}$，故它与所有不含端点 $u$ 或 $v$ 的事件 $A_{e',c'}$ 相互独立。统计与 $A_{e,c}$ 共享端点 $u$（或 $v$）的坏事件个数：先固定颜色 $c'\in C(u)$（共 $L$ 种选择）；按题设，颜色 $c'$ 至多出现在 $u$ 的 $D$ 个邻点列表中，故涉及 $u$ 且颜色为 $c'$ 的边至多 $D$ 条，合计涉及 $u$ 的坏事件至多 $L D$ 个（含 $A_{e,c}$ 自身）。对称地，涉及 $v$ 的坏事件亦至多 $L D$ 个。扣除自身后，依赖图最大度满足

$$
d \le 2LD - 1 \implies d + 1 \le 2LD.
$$

检验推论 4.9（对称 LLL）的条件：

$$
e\,p\,(d+1) \le e\cdot \frac{1}{L^2}\cdot 2LD = \frac{2eD}{L}.
$$

只要 $L \ge 2eD$，便有 $e\,p\,(d+1)\le 1$，对称 LLL 立即保证合法列表着色必然存在。

在 Moser–Tardos 变量模型中，取独立变量集 $\{X_v\}_{v\in V}$，用 $2LD-1$ 作为依赖度上界，取对称参数 $x_{e,c} = \frac{1}{2LD}$。每条边 $e$ 至多对应 $L$ 个共享颜色事件，全图坏事件总数 $m \le L|E|$。由定理 4.12，期望总重采样步数为

$$
\mathbb{E}[N] \le m\cdot\frac{x}{1-x}
  \le L|E|\cdot \frac{1}{2LD - 1} = O\!\left(\frac{|E|}{D}\right) \le O(|E|).
$$

### 4.6

用精确几何跳跃法在 $n=400$ 顶点上生成 $G(n,p)$，经并查集记录连通分量总数（分量数等于 $1$ 即连通），与定理 4.14 的 $e^{-e^{-c}}$ 逐点对比；同时计算 $p=\frac{\ln n}{n}$ 下两顶点孤立分量精确期望 $\binom{n}{2}p(1-p)^{2n-4}$ 并核验单调衰减至零。自包含 Rust 2021 实现如下：

```rust
struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        self.0 = x; x
    }
    fn f64(&mut self) -> f64 {
        let v = (self.next_u64() >> 12) as f64;
        (v + 0.5) / ((1u64 << 52) as f64)
    }
}

fn find(par: &mut [usize], mut x: usize) -> usize {
    while par[x] != x { par[x] = par[par[x]]; x = par[x]; }
    x
}

fn is_connected(n: usize, p: f64, rng: &mut Rng) -> bool {
    let mut par: Vec<usize> = (0..n).collect();
    let (mut comps, total) = (n, n * (n - 1) / 2);
    let log1p = (1.0 - p).ln();
    let (mut idx, mut u, mut row) = (0usize, 0usize, 0usize);
    loop {
        let gap = (rng.f64().ln() / log1p).floor();
        idx += (gap as usize) + 1;
        if idx > total { break; }
        let pos = idx - 1;
        while row + (n - 1 - u) <= pos {
            row += n - 1 - u; u += 1;
        }
        let v = u + 1 + (pos - row);
        let (ra, rb) = (find(&mut par, u), find(&mut par, v));
        if ra != rb { par[rb] = ra; comps -= 1; }
    }
    comps == 1
}

fn main() {
    let (n, trials) = (400usize, 250usize);
    let mut rng = Rng(20250406);
    println!("=== Connectivity Window (n=400) ===");
    println!("  c  |  emp_P | exp(-e^-c)");
    for &c in &[-2.0f64, -1.0, 0.0, 1.0, 2.0, 3.0] {
        let p = ((n as f64).ln() + c) / (n as f64);
        let ok = (0..trials)
            .filter(|_| is_connected(n, p, &mut rng))
            .count();
        let emp = (ok as f64) / (trials as f64);
        let theo = (-(-c).exp()).exp();
        assert!((emp - theo).abs() < 0.08);
        println!("{:4.1} | {:6.3} | {:10.3}", c, emp, theo);
    }
    // 核验两顶点孤立分量期望按 O(ln n / n) 单调衰减
    println!("=== Isolated Edge Component E[X2] ===");
    let mut prev = f64::INFINITY;
    for k in [8u32, 10, 12, 14] {
        let m = (1usize << k) as f64;
        let p = m.ln() / m;
        let ex2 = 0.5 * m * (m - 1.0) * p
            * ((2.0 * m - 4.0) * (-p).ln_1p()).exp();
        assert!(ex2 < prev);
        prev = ex2;
        println!("n=2^{:2}: E[X2] = {:.6}", k, ex2);
    }
}
```

**实际运行输出与解读**：

```text
=== Connectivity Window (n=400) ===
  c  |  emp_P | exp(-e^-c)
-2.0 |  0.000 |      0.001
-1.0 |  0.068 |      0.066
 0.0 |  0.392 |      0.368
 1.0 |  0.684 |      0.692
 2.0 |  0.880 |      0.873
 3.0 |  0.948 |      0.951
=== Isolated Edge Component E[X2] ===
n=2^ 8: E[X2] = 0.010425
n=2^10: E[X2] = 0.003314
n=2^12: E[X2] = 0.001006
n=2^14: E[X2] = 0.000295
```

临界窗实测连通率在 $n=400$ 上便已紧贴 Gumbel 极限曲线 $e^{-e^{-c}}$（从 $c=-1$ 的 $6.8\%$ 上升至 $c=2$ 的 $88.0\%$）；同时两顶点孤立分量的精确期望随 $n$ 每增至 $4$ 倍近似缩减为 $1/3.4$（印证 $\frac{\ln n}{2n}$ 衰减律），为引理 4.13 提供了直观的定量佐证。

## 第 5 章\quad加性组合、布尔函数 Fourier 分析与性质检测

### 5.1

对 $f=\mathrm{AND}_n$，注意到 $f(x)=1 - 2\mathbf{1}_{x=(-1,\dots,-1)}$。对任意 $S\subseteq[n]$，在点 $x_0=(-1,\dots,-1)$ 处有 $\chi_S(x_0)=(-1)^{|S|}$。结合 $\mathbb{E}[\chi_S]=\mathbf{1}_{S=\emptyset}$，直接积分得

$$
\widehat{f}(S)
  = \mathbb{E}\bigl[\chi_S(x)\bigr] - 2\cdot 2^{-n}\chi_S(x_0)
  = \mathbf{1}_{S=\emptyset} - (-1)^{|S|}2^{-(n-1)},
$$

即 $\widehat{f}(\emptyset)=1-2^{-(n-1)}$，且对一切 $S\neq\emptyset$ 有 $\widehat{f}(S)=(-1)^{|S|+1}2^{-(n-1)}$。于是总影响力为

$$
\operatorname{Inf}(\mathrm{AND}_n)
  = \sum_{S\neq\emptyset} |S|\cdot 4^{-(n-1)}
  = 4^{-(n-1)}\cdot n\, 2^{n-1}
  = \frac{n}{2^{n-1}}
$$

（亦可直接检验：坐标 $i$ 关键当且仅当其余 $n-1$ 位全为 $-1$，故每坐标影响力皆为 $2^{-(n-1)}$）。噪声稳定性按定义展开并套用二项式定理：

$$
\begin{aligned}
\operatorname{Stab}_\rho(\mathrm{AND}_n)
  &= \bigl(1 - 2^{-(n-1)}\bigr)^2 + 4^{-(n-1)}\sum_{S\neq\emptyset} \rho^{|S|} \\
  &= 1 - 2^{-(n-2)} + 4^{-(n-1)}(1+\rho)^n.
\end{aligned}
$$

对 $g=\mathrm{Parity}_n=\chi_{[n]}$，由正交性仅有唯一非零系数 $\widehat{g}([n])=1$，其余全为 $0$。因而 $\operatorname{Inf}_i(g)=1$、$\operatorname{Inf}(g)=n$，且 $\operatorname{Stab}_\rho(g)=\rho^n$。

### 5.2

将 $f(x)=\sum_{S\subseteq[n]}\widehat{f}(S)\chi_S(x)$ 按是否含坐标 $i$ 分组：

$$
f(x) = \sum_{S\not\ni i}\widehat{f}(S)\chi_S(x)
       + x_i \sum_{S\ni i}\widehat{f}(S)\chi_{S\setminus\{i\}}(x).
$$

两组求和均不依赖 $x_i$，故代入 $x_i=1$ 减去 $x_i=-1$ 再除以 $2$，首项消去、次项系数化为 $1$，立得

$$
D_i f(x) = \frac{f(x^{i\mapsto 1})-f(x^{i\mapsto -1})}{2}
           = \sum_{S\ni i}\widehat{f}(S)\chi_{S\setminus\{i\}}(x).
$$

由于集合族 $\{\chi_{S\setminus\{i\}} : S\ni i\}$ 两两正交且为单位向量，应用 Parseval 恒等式（定理 5.2）立得

$$
\operatorname{Inf}_i(f) = \mathbb{E}\bigl[(D_i f)^2\bigr] = \sum_{S\ni i}\widehat{f}(S)^2.
$$

对 $i=1,\dots,n$ 求和得 $\operatorname{Inf}(f)=\sum_{S\subseteq[n]}|S|\widehat{f}(S)^2$。对照 $\operatorname{Var}(f)=\sum_{S\neq\emptyset}\widehat{f}(S)^2$，作差得

$$
\operatorname{Inf}(f) - \operatorname{Var}(f) = \sum_{|S|\ge 2} (|S|-1)\widehat{f}(S)^2 \ge 0.
$$

等号成立当且仅当对一切 $|S|\ge 2$ 均有 $\widehat{f}(S)=0$，即 $f(x)=a_0+\sum_{i=1}^n a_i x_i$ 为次数不超过 $1$ 的仿射线性函数（若限定 $f$ 取布尔值 $\{-1,1\}$，由定理 5.23 末尾的系数比较立知等号仅在常值函数 $\pm 1$ 及独裁/反独裁函数 $\pm x_k$ 处达到）。

### 5.3

因为 $f(x),\chi_S(x)\in\{-1,1\}$，两者的乘积恰满足

$$
f(x)\chi_S(x) = 1 - 2\,\mathbf{1}_{f(x)\neq \chi_S(x)}.
$$

对均匀随机 $x\in\mathbb{F}_2^n$ 取期望，左端即为 $\widehat{f}(S)$，右端为 $1 - 2\operatorname{dist}(f,\chi_S)$，移项即得

$$
\operatorname{dist}(f,\chi_S) = \frac{1 - \widehat{f}(S)}{2}.
$$

若 $\operatorname{dist}(f,\mathcal{L})\ge\varepsilon$，由定理 5.18(3) 的可靠性界 $\operatorname{dist}(f,\mathcal{L})\le\delta$，单轮拒绝概率满足 $\delta\ge\varepsilon$，从而单轮接受概率至多 $1-\varepsilon$。由于 $r$ 轮抽样相互独立，全部接受（即漏报）的概率满足

$$
\mathbb{P}[\text{连续 }r\text{ 轮均接受}]
  = (1-\delta)^r \le (1-\varepsilon)^r \le e^{-\varepsilon r},
$$

其中末步用到基本不等式 $1-u\le e^{-u}$（$\forall u\in{\mathbb{R}}$）。

### 5.4

令 $g\coloneqq\mathrm{T}_{\sqrt{3}} f$（形式定义为 $\widehat{g}(S)\coloneqq3^{|S|/2}\widehat{f}(S)$），则 $\mathrm{T}_{1/\sqrt{3}} g = f$。对 $g$ 应用定理 5.14 的 $(2,4)$-超压缩得

$$
\|f\|_4 = \|\mathrm{T}_{1/\sqrt{3}} g\|_4 \le \|g\|_2.
$$

因为 $f$ 的次数不超过 $k$（$|S|>k$ 时 $\widehat{f}(S)=0$），由 Parseval 恒等式有

$$
\|g\|_2^2 = \sum_{|S|\le k} 3^{|S|}\widehat{f}(S)^2
  \le 3^k \sum_{|S|\le k}\widehat{f}(S)^2 = 3^k \|f\|_2^2.
$$

开方即证得 Bonami 引理 $\|f\|_4\le 3^{k/2}\|f\|_2$。

现设 $f\not\equiv 0$，则 $\|f\|_2>0$。记 $E\coloneqq\{x\in\{-1,1\}^n : f(x)\neq 0\}$。因 $f^2 = f^2\mathbf{1}_E$，应用 Cauchy–Schwarz 不等式与 Bonami 引理：

$$
\|f\|_2^2 = \mathbb{E}\bigl[f^2\mathbf{1}_E\bigr]
  \le \bigl(\mathbb{E}[f^4]\bigr)^{1/2}\bigl(\mathbb{E}[\mathbf{1}_E]\bigr)^{1/2}
  = \|f\|_4^2\,\mathbb{P}(E)^{1/2}
  \le 3^k \|f\|_2^2\,\mathbb{P}(E)^{1/2}.
$$

两边消去 $\|f\|_2^2>0$ 并平方，立得 $\mathbb{P}_x[f(x)\neq 0]=\mathbb{P}(E)\ge 9^{-k}$。

### 5.5

在 $G={\mathbb{Z}}/N{\mathbb{Z}}$ 上取特征标 $\chi_k(x)=e^{2\pi i kx/N}$（$k\in{\mathbb{Z}}/N{\mathbb{Z}}$）。将 $\mathbf{1}_A(x)=\sum_k \widehat{\mathbf{1}_A}(k)\chi_k(x)$ 代入 $\Lambda_3(\mathbf{1}_A)$ 并交换求和：

$$
\begin{aligned}
\Lambda_3(\mathbf{1}_A)
  &= \sum_{a,b,c\in{\mathbb{Z}}/N{\mathbb{Z}}} \widehat{\mathbf{1}_A}(a)\widehat{\mathbf{1}_A}(b)\widehat{\mathbf{1}_A}(c)\,
     \mathbb{E}_{x,d}\bigl[\chi_{a+b+c}(x)\chi_{b+2c}(d)\bigr].
\end{aligned}
$$

内层期望等于 $1$ 当且仅当 $a+b+c\equiv 0$ 且 $b+2c\equiv 0\pmod{N}$，否则为 $0$。从第二式得 $b\equiv -2c$，代入第一式得 $a\equiv c\pmod{N}$。令 $k\coloneqq c$，立得

$$
\Lambda_3(\mathbf{1}_A)
  = \sum_{k=0}^{N-1} \widehat{\mathbf{1}_A}(k)^2\,\widehat{\mathbf{1}_A}(-2k).
$$

分离零频项 $\widehat{\mathbf{1}_A}(0)^3=\alpha^3$。因 $A$ 不含非平凡 $3$-AP，仅有 $d=0$ 贡献，故 $\Lambda_3(\mathbf{1}_A)=|A|/N^2=\alpha/N$。另一方面，由于 $N$ 为奇数，$\gcd(2,N)=1$，映射 $k\mapsto -2k\bmod N$ 是非零频率集 $\{1,\dots,N-1\}$ 上的双射。结合 Parseval 恒等式 $\sum_{k=1}^{N-1}|\widehat{\mathbf{1}_A}(k)|^2 = \mathbb{E}[\mathbf{1}_A^2] - \alpha^2 = \alpha(1-\alpha)$，得

$$
\begin{aligned}
\alpha^3 - \frac{\alpha}{N}
  &= -\sum_{k=1}^{N-1} \widehat{\mathbf{1}_A}(k)^2\,\widehat{\mathbf{1}_A}(-2k) \\
  &\le \max_{1\le k\le N-1} |\widehat{\mathbf{1}_A}(-2k)|\sum_{k=1}^{N-1}|\widehat{\mathbf{1}_A}(k)|^2
   = \alpha(1-\alpha)\max_{1\le k\le N-1}|\widehat{\mathbf{1}_A}(k)|.
\end{aligned}
$$

两端同除以 $\alpha(1-\alpha)>0$ 即得 $\max_{1\le k\le N-1}|\widehat{\mathbf{1}_A}(k)|\ge \frac{\alpha^2-1/N}{1-\alpha}$。

### 5.6

利用快速 Walsh–Hadamard 变换精确计算各函数在 $\mathbb{F}_2^6$（共 $64$ 个点）上的全部谱系数、最近线性距离 $\min_S\frac{1-\widehat{f}(S)}{2}$ 与理论 BLR 接受率 $\frac{1}{2}+\frac{1}{2}\sum_S\widehat{f}(S)^3$，并与 $20\,000$ 次固定种子蒙特卡洛抽样对比。自包含 Python 代码如下：

```python
import numpy as np

def fwht(a):
    h = np.array(a, dtype=float)
    step = 1
    while step < len(h):
        for i in range(0, len(h), step * 2):
            u = h[i:i + step].copy()
            v = h[i + step:i + 2 * step].copy()
            h[i:i + step] = u + v
            h[i + step:i + 2 * step] = u - v
        step *= 2
    return h / len(h)

n, m = 6, 64
rng = np.random.default_rng(202505)
xs = np.arange(m)

# (a) 线性特征标: 位掩码 S = 0b101101
mask = 0b101101
f_lin = np.array([1.0 if bin(x & mask).count("1") % 2 == 0
                  else -1.0 for x in xs])

# (b) 随机翻转 6/64 比例真值项的扰动线性函数
f_pert = f_lin.copy()
flip_idx = rng.choice(m, size=6, replace=False)
f_pert[flip_idx] *= -1.0

# (c) 二次弯曲函数 (Bent): x0*x1 + x2*x3 + x4*x5 (mod 2)
def bent_val(x):
    q = (((x >> 0) & 1) & ((x >> 1) & 1)) ^ (
        ((x >> 2) & 1) & ((x >> 3) & 1)) ^ (
        ((x >> 4) & 1) & ((x >> 5) & 1))
    return -1.0 if q else 1.0
f_bent = np.array([bent_val(int(x)) for x in xs])

# (d) 前 5 位多数函数 Maj5 (嵌入 6 维空间)
f_maj5 = np.array([-1.0 if bin(int(x) & 31).count("1") >= 3
                   else 1.0 for x in xs])

trials = 20_000
rx = rng.integers(0, m, size=trials)
ry = rng.integers(0, m, size=trials)
rz = rx ^ ry

print("case    dist_min  exact_acc  mc_acc    delta")
for name, f in [("Linear ", f_lin), ("Pert10%", f_pert),
                ("Bent6  ", f_bent), ("Maj5   ", f_maj5)]:
    spec = fwht(f)
    dist_min = 0.5 * (1.0 - float(np.max(spec)))
    exact_acc = 0.5 + 0.5 * float(np.sum(spec ** 3))
    mc_acc = float(np.mean(f[rx] * f[ry] == f[rz]))
    delta = 1.0 - exact_acc
    assert dist_min <= delta + 1e-12
    assert abs(mc_acc - exact_acc) < 0.015
    print(f"{name} {dist_min:8.4f}  {exact_acc:9.4f}"
          f"  {mc_acc:8.4f}  {delta:6.4f}")
```

**实际运行输出与解读**：

```text
case    dist_min  exact_acc  mc_acc    delta
Linear    0.0000     1.0000    1.0000  0.0000
Pert10%   0.0938     0.7715    0.7714  0.2285
Bent6     0.4375     0.5078    0.5010  0.4922
Maj5      0.3125     0.6484    0.6474  0.3516
```

四类函数均满足 BLR 可靠性不等式 $\operatorname{dist}_{\min}\le\delta$ 且蒙特卡洛频率与精确谱值高度吻合：线性特征标拒绝率为 $0$；翻转 $6/64=0.0938$ 比例真值项时，单轮拒绝率升至 $0.2285\approx 3\cdot 0.0938(1-0.0938)^2$（落入小扰动 $3\varepsilon$ 线性区）；$6$ 维 Bent 函数全部 $64$ 个谱系数幅值均为 $1/8$（其中 $36$ 个为 $+1/8$、$28$ 个为 $-1/8$），最近线性距离为 $7/16=0.4375$，最近仿射距离也为 $7/16$，由 Parseval 恒等式可知后者已达最大值，且 $\sum_S\widehat{b}(S)^3=(36-28)/512=1/64$，给出精确接受率 $65/128=0.5078$ 与拒绝率 $\delta=63/128=0.4922>\operatorname{dist}_{\min}$；$\mathrm{Maj}_5$ 的最近距离为 $5/16=0.3125\le \delta=45/128=0.3516$。

## 第 6 章\quad谱图论与扩图构造

### 6.1

完全图 $K_n$ 是 $(n-1)$-正则图，其邻接矩阵为 $A=J-I$（其中 $J=\mathbf{1}\mathbf{1}^\top$ 为全 $1$ 矩阵），故组合 Laplacian 为

$$
L = (n-1)I - (J-I) = nI - J.
$$

显然 $L\mathbf{1}=n\mathbf{1}-n\mathbf{1}=0$；而对任意满足 $x\perp\mathbf{1}$ 的向量 $x\in{\mathbb{R}}^n$，有 $Jx=(\mathbf{1}^\top x)\mathbf{1}=0$，从而 $Lx=nx$。因此 $L$ 的特征值为 $0$（重数 $1$）与 $n$（重数 $n-1$）。归一化 Laplacian 为 $\mathcal{L}=\frac{1}{n-1}L$，其特征值为 $0$（重数 $1$）与 $\frac{n}{n-1}$（重数 $n-1$），故归一化谱隙为

$$
\lambda_2(K_n) = \frac{n}{n-1}.
$$

考察任意非空真子集 $S\subsetneq V$，由对称性可设 $1\le k\coloneqq|S|\le\lfloor n/2\rfloor$。因为 $S$ 中每个顶点恰与 $V\setminus S$ 中全部 $n-k$ 个顶点相连，故边界边数为 $|\partial S|=k(n-k)$，体积为 $\operatorname{vol}(S)=(n-1)k\le \operatorname{vol}(V\setminus S)$，电导为

$$
\phi(S) = \frac{k(n-k)}{(n-1)k} = \frac{n-k}{n-1}.
$$

该式关于 $k$ 严格递减，故在 $k=\lfloor n/2\rfloor$ 处达到全局最小，从而

$$
h(K_n) = \frac{n-\lfloor n/2\rfloor}{n-1} = \frac{\lceil n/2\rceil}{n-1}.
$$

检验 Cheeger 双边不等式 $\frac{h^2}{2}\le\lambda_2\le 2h$：一方面 $h(K_n)\le 1$ 推出 $\frac{h(K_n)^2}{2}\le \frac{1}{2} < 1 < \frac{n}{n-1}=\lambda_2(K_n)$；另一方面 $2\lceil n/2\rceil\ge n$ 推出 $2h(K_n)=\frac{2\lceil n/2\rceil}{n-1}\ge \frac{n}{n-1}=\lambda_2(K_n)$。特别地，当 $n$ 为偶数时 $2\lceil n/2\rceil=n$，上界 $\lambda_2(K_n)=2h(K_n)$ 精确取等。

### 6.2

偶圈 $C_{2m}$ 是 $2$-正则图，总边数与总顶点数均为 $2m$，总体积 $\operatorname{vol}(V)=4m$。对任意满足 $1\le |S|\le m$ 的子集 $S$，因为 $C_{2m}$ 是 $2$-边连通的（删去任一条边图仍连通），任何非空真子集 $S$ 的边界至少含 $2$ 条边，即 $|\partial S|\ge 2$。于是

$$
\phi(S) = \frac{|\partial S|}{2|S|} \ge \frac{2}{2m} = \frac{1}{m}.
$$

另一方面，当 $S=\{0,1,\dots,m-1\}$ 取圈上 $m$ 个连续顶点时，仅 $(m-1,m)$ 与 $(2m-1,0)$ 两条边跨出 $S$，恰有 $|\partial S|=2$ 且 $|S|=m$，故精确电导为 $h(C_{2m})=\frac{1}{m}$。

由例 6.8(1)，$C_{2m}$ 的归一化 Laplacian 全部特征值为 $1-\cos\!\left(\frac{2\pi k}{2m}\right)=1-\cos\!\left(\frac{\pi k}{m}\right)$（$0\le k<2m$），其中最小非零值在 $k=1$ 与 $k=2m-1$ 处取得：

$$
\lambda_2(C_{2m}) = 1 - \cos\!\left(\frac{\pi}{m}\right)
  = 2\sin^2\!\left(\frac{\pi}{2m}\right).
$$

计算比值并取 $m\to\infty$ 极限（利用 $\lim_{x\to 0}\frac{\sin x}{x}=1$）：

$$
\lim_{m\to\infty} \frac{\lambda_2(C_{2m})}{h(C_{2m})^2}
  = \lim_{m\to\infty} 2m^2\sin^2\!\left(\frac{\pi}{2m}\right)
  = \frac{\pi^2}{2}\lim_{m\to\infty}\left(\frac{\sin(\pi/(2m))}{\pi/(2m)}\right)^2
  = \frac{\pi^2}{2} \approx 4.935.
$$

该比值收敛至有限正常数（高于 Cheeger 下界常数 $1/2$），证实了 $\lambda_2=\Theta(h^2)$ 在圈图族上的阶数紧致性。

### 6.3

由广义 Rayleigh 商 (6.2)，对任意非零 $y\in{\mathbb{R}}^n$ 有

$$
2\,y^\top D y - y^\top L y
  = \sum_{uv\in E}\bigl(2y_u^2 + 2y_v^2 - (y_u-y_v)^2\bigr)
  = \sum_{uv\in E} (y_u+y_v)^2 \ge 0,
$$

故 $\frac{y^\top L y}{y^\top D y}\le 2$，由定理 6.2 得 $\lambda_n(\mathcal{L})\le 2$。

等号 $\lambda_n(\mathcal{L})=2$ 成立当且仅当存在非零 $y\in{\mathbb{R}}^n$ 使 $\sum_{uv\in E}(y_u+y_v)^2=0$，即对每条边 $uv\in E$ 均有 $y_u=-y_v$。因 $G$ 连通，一旦在某顶点 $v_0$ 处定出 $y_{v_0}=c\neq 0$，沿任意路径推进均有 $y_u = (-1)^{\text{路长}}c$，这良定义当且仅当 $G$ 不含奇圈，即 $G$ 为二部图（双分部为 $V_+, V_-$）。此时 $y=\mathbf{1}_{V_+}-\mathbf{1}_{V_-}$，对应 $\mathcal{L}$ 的特征向量为 $x=D^{1/2}(\mathbf{1}_{V_+}-\mathbf{1}_{V_-})$。反之，若 $G$ 为连通二部图，代入 $y=\mathbf{1}_{V_+}-\mathbf{1}_{V_-}$ 即得 $y^\top Ly = 2y^\top Dy$，从而 $\lambda_n(\mathcal{L})=2$。

### 6.4

设 $S\subseteq V$ 为 $G$ 的一个非空独立集，则 $S$ 内部无边，即 $e(S,S)=\mathbf{1}_S^\top A\mathbf{1}_S=0$。仿照定理 6.11 的正交分解，将指示向量写作

$$
\mathbf{1}_S = \frac{|S|}{n}\mathbf{1} + u,
  \qquad u\perp\mathbf{1},
  \qquad \|u\|_2^2 = \|\mathbf{1}_S\|_2^2 - \frac{|S|^2}{n} = |S|\!\left(1-\frac{|S|}{n}\right).
$$

利用 $A\mathbf{1}=d\mathbf{1}$ 与对称性 $u^\top A\mathbf{1}=0$，代入 $0=\mathbf{1}_S^\top A\mathbf{1}_S$ 得

$$
0 = \frac{d|S|^2}{n} + u^\top A u.
$$

由于 $u\perp\mathbf{1}$，由定理 6.2，对称阵 $A$ 限制在 $\mathbf{1}^\perp$ 上的最小特征值为 $\alpha_n$（必满足 $\alpha_n<0$，因为对角和 $\operatorname{Tr}(A)=\sum_{j=1}^n\alpha_j=0$ 且 $\alpha_1=d>0$），故 $u^\top A u \ge \alpha_n\|u\|_2^2 = \alpha_n|S|(1-|S|/n)$。代入上式并消去 $|S|>0$：

$$
\frac{d|S|}{n} + \alpha_n\!\left(1-\frac{|S|}{n}\right) \le 0
  \implies (d - \alpha_n)\frac{|S|}{n} \le -\alpha_n,
$$

从而 $|S|\le \frac{-\alpha_n}{d-\alpha_n}n$，此即 Hoffman 独立数界。若直接对 $S=T$ 套用定理 6.11 的无符号形式 $\frac{d|S|^2}{n}\le \alpha(G)|S|(1-|S|/n)$，整理亦立得 $|S|\le \frac{\alpha(G)}{d+\alpha(G)}n$。因为 $-\alpha_n\le\alpha(G)$ 且函数 $x\mapsto\frac{x}{d+x}$ 在 $[0,\infty)$ 上严格单调递增，带符号的 Hoffman 界总不劣于无符号界（例如在奇圈 $C_5$ 上 $-\alpha_5=\frac{1+\sqrt{5}}{2}$ 给出精确上界 $\frac{\sqrt{5}+1}{5+\sqrt{5}}\cdot 5=\sqrt{5}\implies \alpha_{\mathrm{ind}}(C_5)\le 2$）。

### 6.5

联立定理 6.10 的下界 $\lambda_2\ge h(G)^2/2$ 与定理 6.12 的总变差界 (6.11)，对任意初始分布 $p_0$ 与步数 $t\ge 0$ 均有

$$
\|p_t-\pi\|_{\mathrm{TV}}
  \le \frac{\sqrt{n}}{2}\,e^{-\lambda_2 t/2}
  \le \frac{\sqrt{n}}{2}\,e^{-h(G)^2 t/4}.
$$

令右端不超过 $\varepsilon$，两边取自然对数并解出 $t$，立得充分步数

$$
t \ge \frac{4}{h(G)^2}\ln\!\left(\frac{\sqrt{n}}{2\varepsilon}\right).
$$

在 $(m-1)$-正则哑铃图 $D_m$（例 6.14）上，上述 $h^{-2}$ 依赖并**不紧致**：

- $D_m$ 的任意非平凡割至少有两条边跨越（每条边都在圈上），较小一侧体积至多为 $m(m-1)$。由例 6.14 的两团割可知 $h(D_m)=2/(m(m-1))$，故通用界 $\frac{4}{h^2}\ln\frac{\sqrt{n}}{2\varepsilon}$ 会给出高达 $\Theta(m^4\ln m)$ 步的过度保守估计；
- 固定 $\varepsilon\in(0,1/2)$。从左团均匀分布出发，$t$ 步后右团的概率至多为 $t/[m(m-1)]$，故混合至少需要 $(1/2-\varepsilon)m(m-1)$ 步。
- 反过来，同一团内任意两点至少有 $m-4$ 个公共邻点，故对 $m\ge 8$，两步转移概率至少为 $(m-4)/[4(m-1)^2]\ge 1/(8m)$。若起终点异侧，先走两步到指定跨团边的端点，用一步过边，再走两步到终点。若同侧，走两步后原地停留三步。两种情形均有

$$
P^5(x,y)\ge \frac{1}{128m^3}=\frac{1}{64m^2}\pi(y).
$$

  因此每五步都能以概率 $1/(64m^2)$ 直接按 $\pi$ 重新取点，剩余概率按扣除该项后归一化的分布转移。首次按 $\pi$ 取点后分布保持平稳，故 $5s$ 步后的总变差距离至多为 $(1-1/(64m^2))^s$。这就得到真实混合时间 $\Theta(m^2)$，比 $h(D_m)^{-2}$ 小一个 $\Theta(m^2)$ 因子。

真正令 $h^{-2}$ 紧致的图族是 $n$-圈 $C_n$：其 $h(C_n)=\Theta(n^{-1})$ 而 $\lambda_2(C_n)=\Theta(n^{-2})=\Theta(h^2)$，懒惰游走扩散至全环确需 $\Theta(n^2)$ 步。

### 6.6

在 $Q_3$ 上将顶点 $7$（$111$）接地，删去 $L$ 的末行末列得 $7\times 7$ 可逆接地矩阵 $M$。由 Ohm 定律与电流守恒，从 $000$ 输入 $1$ 安培电流的电势向量满足 $Mv=e_0$，两端有效电阻为 $R=e_0^\top M^{-1}e_0$。在 $(000,111)$ 间补加单位权体对角线后，接地矩阵变为 $M'=M+e_0 e_0^\top$；由行列式矩阵引理，新旧生成树数之比为 $\frac{\det M'}{\det M}=\det(I+M^{-1}e_0e_0^\top)=1+e_0^\top M^{-1}e_0=1+R$。自包含 Python 代码如下：

```python
import numpy as np

# (a) 8-圈 C8 的全谱、暴力枚举最小电导割与扫面割校验
B = np.roll(np.eye(8), 1, axis=0)
A8 = B + B.T
L8 = np.eye(8) - A8 / 2.0
vals, vecs = np.linalg.eigh(L8)
lam2 = float(vals[1])
assert abs(lam2 - (1.0 - np.cos(np.pi / 4.0))) < 1e-12

def cond_c8(mask):
    x = np.array([(mask >> i) & 1 for i in range(8)], float)
    cut = float(x @ (2.0 * np.eye(8) - A8) @ x)
    k = int(x.sum())
    return cut / (2.0 * min(k, 8 - k))

h_exact = min(cond_c8(m) for m in range(1, 255)
              if bin(m).count("1") <= 4)
ord8 = np.argsort(vecs[:, 1])
h_sweep = min(
    cond_c8(sum(1 << int(v) for v in ord8[:k]))
    for k in range(1, 8)
)
assert abs(h_exact - 0.25) < 1e-12
assert abs(h_sweep - h_exact) < 1e-12
spec_str = " ".join(f"{x:.2f}" for x in vals)
print(f"C8 spec: {spec_str}")
print(f"C8: lam2={lam2:.4f}, h_exact={h_exact:.4f},"
      f" h_sweep={h_sweep:.4f}")

# (b) 3-立方体 Q3 有效电阻 R=5/6 与体对角线新增生成树
AQ = np.zeros((8, 8), dtype=float)
for i in range(8):
    for bit in (1, 2, 4):
        AQ[i, i ^ bit] = 1.0
LQ = 3.0 * np.eye(8) - AQ
M = LQ[:-1, :-1]
e0 = np.zeros(7); e0[0] = 1.0
v = np.linalg.solve(M, e0)
R_eff = float(v[0])
t_old = round(float(np.linalg.det(M)))
t_new = round(float(np.linalg.det(M + np.outer(e0, e0))))
assert abs(R_eff - 5.0 / 6.0) < 1e-12
assert (t_old, t_new) == (384, 704)
assert 6 * (t_new - t_old) == 5 * t_old
print(f"Q3: R_eff={R_eff:.6f}, trees {t_old} -> {t_new}")
```

**实际运行输出与解读**：

```text
C8 spec: 0.00 0.29 0.29 1.00 1.00 1.71 1.71 2.00
C8: lam2=0.2929, h_exact=0.2500, h_sweep=0.2500
Q3: R_eff=0.833333, trees 384 -> 704
```

$C_8$ 上 $\lambda_2=1-\frac{\sqrt{2}}{2}\approx 0.2929$，Fiedler 向量扫面割精确命中半圈最优割 $h=1/4=0.2500$（满足 Cheeger 界 $\frac{0.25^2}{2}=0.03125\le 0.2929\le 0.5000$）；在 $3$-维立方体 $Q_3$ 上，从 $000$ 到 $111$ 的 $3$ 层串并联电阻恰为 $\frac{1}{3}+\frac{1}{6}+\frac{1}{3}=\frac{5}{6}\approx 0.833333$，与接地矩阵求解器吻合至机器精度，且在体对角线添边后生成树数由 $384$ 精确增至 $384\times(1+\frac{5}{6})=704$，其中恰有 $320$ 棵生成树包含该新增对角线。

## 第 7 章\quad图论算法、网络流与匹配对偶

### 7.1

设 $P=(v_0,v_1,\dots,v_k)$ 为从 $v_0$ 到 $v_k$ 的任意有向步行。对重权 $\widetilde{w}(v_j,v_{j+1})=w(v_j,v_{j+1})+h(v_j)-h(v_{j+1})$ 沿路径累加：

$$
\begin{aligned}
\widetilde{w}(P)
  &= \sum_{j=0}^{k-1}\bigl(w(v_j,v_{j+1}) + h(v_j) - h(v_{j+1})\bigr) \\
  &= w(P) + \sum_{j=0}^{k-1} h(v_j) - \sum_{j=1}^{k} h(v_j)
   = w(P) + h(v_0) - h(v_k).
\end{aligned}
$$

因此重权与原权之差 $h(v_0)-h(v_k)$ 仅取决于起点 $v_0$ 与终点 $v_k$，不改变任意起终点对之间最短路的先后次序。特别地，当 $P=C$ 为有向环时，有 $v_k=v_0$，于是 $h(v_0)-h(v_k)=0$，故 $\widetilde{w}(C)=w(C)$，所有有向环的权值严格不变。

### 7.2

考察网络顶点集 $V=\{s,a,b,t\}$ 与全部 $5$ 条弧：$(s,a):3$、$(s,b):4$、$(a,b):5$、$(b,a):4$、$(b,t):2$。直接构造可行流：沿路径 $s\to b\to t$ 送流 $2$，其余弧流为 $0$，得可行流值 $|f|=2$。

另一方面，取 $s$-$t$ 割 $S=\{s,a,b\}$、$T=\{t\}$。从 $S$ 指向 $T$ 的唯一出割弧为 $(b,t)$，其容量为 $c(S,T)=c(b,t)=2$；且不存在从 $T$ 指向 $S$ 的入割弧。由引理 7.7，任意可行流的值均不超过 $c(S,T)=2$，而上述流满足唯一出割弧 $(b,t)$ 饱和（$f(b,t)=2=c(b,t)$）、入割流为 $0$，等号条件精确成立。因此最大流值与最小割容量均为 $2$（新增弧 $(s,b)$ 与 $(b,a)$ 并未拓宽汇点 $t$ 的入度瓶颈）。

### 7.3

由于每条边恰连接 $L$ 与 $R$ 各一个顶点，按两端分别统计度数和得 $d|L|=|E|=d|R|$；因 $d\ge 1$，故 $|L|=|R|$。

任取非空子集 $U\subseteq L$，考察与 $U$ 关联的全部边：一端落在 $U$ 中的边恰有 $d|U|$ 条，且这些边的另一端全部落入邻域 $N(U)\subseteq R$。由于 $N(U)$ 中每个顶点的度数皆为 $d$，与 $N(U)$ 关联的总边数恰为 $d|N(U)|$，其中必包含所有与 $U$ 关联的边，故

$$
d|U| \le d|N(U)| \implies |N(U)| \ge |U|.
$$

由定理 7.17(2)（Hall 婚配定理），$G$ 必存在覆盖全部左侧顶点（因 $|L|=|R|$ 即覆盖全图）的完美匹配 $M_1$。

对度数 $d\ge 1$ 作归纳：从 $G$ 中删去 $M_1$ 的全部边后，每个顶点的度数恰减 $1$，所得子图 $G-M_1$ 是 $(d-1)$-正则二分图。当 $d=1$ 时 $G=M_1$ 结论已成；当 $d\ge 2$ 时由归纳假设 $G-M_1$ 可分解为 $d-1$ 个两两不相交的完美匹配 $M_2,\dots,M_d$，并入 $M_1$ 即得 $G$ 的 $d$-完美匹配分解。

### 7.4

记 $f_0, f_1, \dots$ 为 Edmonds–Karp 依次增广所得的流序列，编号从 $0$ 开始，第 $k$ 次增广将 $f_k$ 变为 $f_{k+1}$，对应最短弧数距离记作 $\ell_k(v)\coloneqq\operatorname{dist}_{G_{f_k}}(s,v)$。由引理 7.13(1)，对任意顶点 $v\in V$，距离序列 $\ell_k(v)$ 关于 $k$ 单调不减。

固定一条有向弧 $(u,v)$，假设它在第 $k$ 次增广中首次（或某次）成为最短增广路的瓶颈弧。此时 $(u,v)$ 位于分层图 $L_{f_k}$ 中，故

$$
\ell_k(v) = \ell_k(u) + 1.
$$

该次增广后 $(u,v)$ 饱和，从剩余网络中消失。若 $(u,v)$ 在之后的某第 $j>k$ 次增广中再次成为瓶颈弧，它必先在某个中间时刻 $i$（$k<i<j$）重新进入剩余网络——而唯一能令 $(u,v)$ 重现的操作，是第 $i$ 次最短增广路使用了其反向弧 $(v,u)$。于是在第 $i$ 轮有 $\ell_i(u)=\ell_i(v)+1$。结合距离单调不减性得

$$
\ell_j(u) \ge \ell_i(u) = \ell_i(v) + 1 \ge \ell_k(v) + 1 = \ell_k(u) + 2.
$$

可见 $(u,v)$ 连续两次成为瓶颈之间，$\ell(u)$ 至少严格增大 $2$。若 $u=s$，因 $\ell(s)=0$ 恒定且不存在进入 $s$ 的最短路弧，$(s,v)$ 至多成为瓶颈 $1\le |V|/2$ 次（$|V|\ge 2$）；若 $u\neq s$，则在无环简单路上满足 $1\le \ell(u)\le |V|-2$（因 $\ell(v)=\ell(u)+1\le |V|-1$），故每条弧成为瓶颈的次数至多为 $\lfloor(|V|-3)/2\rfloor + 1 = \lfloor(|V|-1)/2\rfloor \le |V|/2$（对全部 $2|E|$ 条正反向潜在弧计数，总瓶颈事件至多 $|V||E|$ 次）。因每次增广至少饱和 $1$ 条瓶颈弧，总增广轮数为 $O(VE)$；每轮 BFS 找最短路耗时 $O(E)$，故总时间复杂度为 $O(VE^2)$。

### 7.5

设 $G=(V,E)$ 为无桥 $3$-正则简单图。先验 $3|V|=2|E|$ 表明 $|V|$ 必为偶数。欲由定理 7.19 的 Tutte $1$-因子条件证 $G$ 存在完美匹配，只需对任意子集 $U\subseteq V$ 证明 $o(G-U)\le |U|$。

设 $K$ 是 $G-U$ 的任意一个奇数阶连通分量（$|V(K)|$ 为奇数），记 $m_K\coloneqq|\partial_G(V(K))|$ 为连接 $K$ 与 $U$ 的跨割边数。在 $K$ 内部对所有顶点的原图度数求和：

$$
3|V(K)| = \sum_{v\in V(K)} \deg_G(v) = 2|E(K)| + m_K.
$$

因为 $3|V(K)|$ 为奇数而 $2|E(K)|$ 为偶数，故 $m_K$ 必为**奇数**。此外，$m_K\neq 1$（若 $m_K=1$，则该唯一跨割边删去后将使 $K$ 与其余部分断开，它必是 $G$ 的一条桥，与 $G$ 无桥矛盾）；且若 $U\neq\emptyset$ 且 $G$ 连通，亦有 $m_K\neq 0$（若 $U=\emptyset$，则 $G$ 的每个连通分量也是无桥 $3$-正则图，顶点数均为偶数，故 $o(G)=0\le |\emptyset|$ 直接成立）。从而对每个奇分量 $K$ 均有 $m_K\ge 3$。

对 $G-U$ 的全部 $o(G-U)$ 个奇分量求和，这些跨割边全部射入 $U$，而 $U$ 中每个顶点的度数仅为 $3$，故

$$
3\,o(G-U) \le \sum_{K\text{ 奇分量}} m_K \le \sum_{u\in U} \deg_G(u) = 3|U|.
$$

两边除以 $3$ 即得 $o(G-U)\le |U|$。由 Tutte–Berge 公式，$G$ 必存在完美匹配。

### 7.6

构造含负权边但无负环的 $5$-顶点有向图，调用 Bellman–Ford 求势能 $h$ 并验证全部重权边 $\widetilde{w}(u,v)=w(u,v)+h(u)-h(v)\ge 0$；随后用二叉堆（`BinaryHeap`）跑 $5$ 次 Dijkstra，与 Floyd–Warshall 核对全部 $25$ 对最短距离；最后加入负权回边以检测负环。自包含 Rust 2021 代码如下：

```rust
use std::cmp::Reverse;
use std::collections::BinaryHeap;

const INF: i64 = 1_000_000_000;

fn bellman_ford(n: usize, edges: &[(usize, usize, i64)])
    -> Option<Vec<i64>>
{
    // 等价于从超级源 s0 连零权弧到全部点: 初始势能全为 0
    let mut h = vec![0i64; n];
    for step in 0..n {
        let mut changed = false;
        for &(u, v, w) in edges {
            if h[u] + w < h[v] {
                h[v] = h[u] + w;
                changed = true;
            }
        }
        if !changed { return Some(h); }
        if step == n - 1 { return None; } // 第 n 轮仍松弛: 负环
    }
    Some(h)
}

fn dijkstra(adj: &[Vec<(usize, i64)>], src: usize)
    -> Vec<i64>
{
    let mut dist = vec![INF; adj.len()];
    let mut pq = BinaryHeap::new();
    dist[src] = 0;
    pq.push(Reverse((0i64, src)));
    while let Some(Reverse((d, u))) = pq.pop() {
        if d > dist[u] { continue; }
        for &(v, w) in &adj[u] {
            if d + w < dist[v] {
                dist[v] = d + w;
                pq.push(Reverse((d + w, v)));
            }
        }
    }
    dist
}

fn johnson(n: usize, edges: &[(usize, usize, i64)])
    -> Option<(Vec<i64>, Vec<Vec<i64>>)>
{
    let h = bellman_ford(n, edges)?;
    let mut adj = vec![vec![]; n];
    for &(u, v, w) in edges {
        let rw = w + h[u] - h[v];
        assert!(rw >= 0);
        adj[u].push((v, rw));
    }
    let mut apsp = vec![vec![INF; n]; n];
    for s in 0..n {
        let ds = dijkstra(&adj, s);
        for t in 0..n {
            if ds[t] < INF {
                apsp[s][t] = ds[t] - h[s] + h[t];
            }
        }
    }
    Some((h, apsp))
}

fn main() {
    let n = 5usize;
    let edges = vec![
        (0,1,3), (0,2,8), (0,4,-4), (1,3,1), (1,4,7),
        (2,1,4), (3,0,2), (3,2,-5), (4,3,6),
    ];
    let (h, j_dist) = johnson(n, &edges)
        .expect("no neg cycle");
    // Floyd-Warshall 独立核验全源最短距离矩阵
    let mut fw = vec![vec![INF; n]; n];
    for i in 0..n { fw[i][i] = 0; }
    for &(u, v, w) in &edges { fw[u][v] = fw[u][v].min(w); }
    for k in 0..n {
        for i in 0..n {
            for j in 0..n {
                if fw[i][k] < INF && fw[k][j] < INF {
                    let cand = fw[i][k] + fw[k][j];
                    fw[i][j] = fw[i][j].min(cand);
                }
            }
        }
    }
    assert_eq!(j_dist, fw);
    println!("Potentials h = {:?}", h);
    println!("Row 0 dist   = {:?}", j_dist[0]);
    println!("Row 3 dist   = {:?}", j_dist[3]);

    // 添入弧 (2,0,-1) 构成负环 0->4->3->2->0 (权 -4+6-5-1 = -4)
    let mut bad = edges.clone();
    bad.push((2, 0, -1));
    assert!(johnson(n, &bad).is_none());
    println!("Negative cycle detected: true");
}
```

**实际运行输出与解读**：

```text
Potentials h = [0, -1, -5, 0, -4]
Row 0 dist   = [0, 1, -3, 2, -4]
Row 3 dist   = [2, -1, -5, 0, -2]
Negative cycle detected: true
```

Bellman–Ford 从零势能出发收敛至可行势 $h=(0,-1,-5,0,-4)$，将 $9$ 条边（其中两条边权为 $-4,-5$）全部重赋为非负权，Dijkstra 所得 $5\times 5$ 全源最短路矩阵与 Floyd–Warshall 逐项相等；添入弧 $(2,0,-1)$ 后形成权为 $-4+6-5-1=-4$ 的负权环 $0\to 4\to 3\to 2\to 0$，第 $5$ 轮松弛即检测到负环。

## 第 8 章\quad拟阵、次模优化、近似算法与在线竞争

### 8.1

显然 $f(\emptyset)=|\emptyset|=0$ 且 $S\subseteq T\implies \bigcup_{i\in S} A_i\subseteq \bigcup_{i\in T} A_i\implies f(S)\le f(T)$，故 $f$ 归一化且单调。对任意 $S\subseteq T\subseteq [m]$ 及 $j\notin T$，有

$$
\Delta_j(S) = \Bigl|A_j \setminus \bigcup_{i\in S} A_i\Bigr|
  \ge \Bigl|A_j \setminus \bigcup_{i\in T} A_i\Bigr|
  = \Delta_j(T),
$$

因为 $A_j\setminus \bigcup_{i\in T} A_i \subseteq A_j\setminus \bigcup_{i\in S} A_i$。由定义 8.9 的边际递减性，$f$ 为次模函数。

取 $U=\{1,2,3,4,5,6\}$ 及三个集合 $A_1=\{1,2,3,4\}$、$A_2=\{1,2,5\}$、$A_3=\{3,4,6\}$，限选 $k=2$ 个。贪心第 $1$ 步选最大集合 $A_1$（覆 $4$ 户）；第 $2$ 步 $A_2$ 与 $A_3$ 的边际增益均为 $1$，任选其一总覆盖数为 $5$。而最优解取 $\{A_2,A_3\}$，覆满全部 $6$ 户。贪心比值为 $5/6\approx 0.8333$，严格优于定理 8.12 在 $k=2$ 处的最坏情况保证 $1-(1-1/2)^2=3/4=0.75$（后者在 $A_1=\{1,2\}, A_2=\{1,3\}, A_3=\{2,4\}$ 且适当加权极限中趋紧）。

### 8.2

按 $(x_1,x_2)\in [0,1]^2$ 的坐标大小划分两个三角形区域，代入式 (8.5)：

- 当 $x_1\ge x_2$ 时，前缀集为 $\{1\},\{1,2\}$，故 $\hat{f}(x_1,x_2) = (x_1-x_2)a + x_2 c = a x_1 + (c-a)x_2$；
- 当 $x_2\ge x_1$ 时，前缀集为 $\{2\},\{1,2\}$，故 $\hat{f}(x_1,x_2) = (x_2-x_1)b + x_1 c = (c-b)x_1 + b x_2$。

合并两片区域可写作

$$
\hat{f}(x_1,x_2)
  = \begin{cases}
      a x_1 + (c-a)x_2, & x_1\ge x_2,\\
      (c-b)x_1 + b x_2, & x_1 < x_2.
    \end{cases}
$$

两张线性超平面在公共折线 $x_1=x_2$ 上连续衔接（值同为 $c x_1$）。计算两线性式之差：

$$
\bigl(a x_1 + (c-a)x_2\bigr) - \bigl((c-b)x_1 + b x_2\bigr)
  = (a+b-c)(x_1 - x_2).
$$

因此，当 $a+b\ge c$ 时，在 $x_1\ge x_2$ 上第一式更大、在 $x_1<x_2$ 上第二式更大，即 $\hat{f}(x_1,x_2)=\max\bigl(a x_1+(c-a)x_2,\ (c-b)x_1+b x_2\bigr)$，作为两个线性函数的最大值必凸；反之若 $a+b<c$，取中点 $z=\frac{1}{2}(1,0)+\frac{1}{2}(0,1)=(\frac{1}{2},\frac{1}{2})$，则 $\hat{f}(z)=\frac{c}{2} > \frac{a+b}{2} = \frac{1}{2}\hat{f}(1,0)+\frac{1}{2}\hat{f}(0,1)$，破坏凸性。故 $\hat{f}$ 凸当且仅当 $a+b\ge c$（即 $f$ 次模）。

### 8.3

首先验证遗传性：$\emptyset$ 显然满足 $|\emptyset\cap D_t|=0\le t$，且若 $I\subseteq J\in\mathcal{I}$，则 $|I\cap D_t|\le |J\cap D_t|\le t$，故 $I\in\mathcal{I}$。

下证增广公理：任取 $I,J\in\mathcal{I}$ 满足 $|I|<|J|$。令 $r$ 为使不等式取紧（即 $|I\cap D_r|=r$）的最大正整数时刻；若对一切 $t\ge 1$ 皆有 $|I\cap D_t|<t$，则约定 $r\coloneqq0$ 与 $D_0\coloneqq\emptyset$。由于 $J\in\mathcal{I}$，总有 $|J\cap D_r|\le r = |I\cap D_r|$。结合 $|I|<|J|$，在 $D_r$ 之外必有

$$
|J\setminus D_r| = |J| - |J\cap D_r|
  > |I| - |I\cap D_r| = |I\setminus D_r|.
$$

因此存在某个任务 $e\in (J\setminus I)\setminus D_r$（即 $d_e > r$）。考察 $I'\coloneqq I\cup\{e\}$ 对全部约束 $t\ge 1$ 的满足情况：

- 对 $1\le t\le r$：因 $d_e > r\ge t$，故 $e\notin D_t$，从而 $|I'\cap D_t|=|I\cap D_t|\le t$；
- 对 $t > r$：由 $r$ 的极大性必有 $|I\cap D_t|\le t-1$，加入单个元素 $e$ 后仍有 $|I'\cap D_t|\le |I\cap D_t|+1\le t$。

因此 $I\cup\{e\}\in\mathcal{I}$，增广公理得证，$(J,\mathcal{I})$ 确为拟阵。由定理 8.3（Rado–Edmonds 贪心定理），按收益 $w_j$ 降序逐一试收任务（维护可行性检验）必输出最大总收益的可行子集；进一步，将最终入选任务按截止时刻非降序依次排入第 $1,2,\dots,|S|$ 时段，第 $j$ 个任务的截止时刻 $t$ 必满足 $j\le |S\cap D_t|\le t$，即可显式恢复无超期排程。

### 8.4

加权集合覆盖的 LP 松弛与对偶规划分别为

$$
\begin{aligned}
\text{(P)}\quad &\min \sum_{j=1}^m w_j x_j \quad\text{s.t.}\quad \sum_{j:\,e\in S_j} x_j \ge 1\ (\forall e\in U),\ x_j\ge 0; \\
  \text{(D)}\quad &\max \sum_{e\in U} y_e \quad\text{s.t.}\quad \sum_{e\in S_j} y_e \le w_j\ (\forall j\in [m]),\ y_e\ge 0.
\end{aligned}
$$

**原始-对偶算法**：初始置 $y\equiv 0$、覆盖指标集 $I\leftarrow\{j:w_j=0\}$。只要存在尚未被 $\bigcup_{j\in I} S_j$ 覆盖的元素 $e\in U$，便同步提高其对偶变量 $y_e$，直至至少一个包含 $e$ 的子集 $S_\ell$ 的对偶约束取紧（$\sum_{e'\in S_\ell} y_{e'}=w_\ell$），将所有新取紧的集合指标加入 $I$。

每步至少覆盖一个新元素且 $y$ 始终对偶可行，故至多 $|U|$ 步终止，输出可行覆盖 $I$。由于每个 $j\in I$ 均满足紧对偶等式 $w_j = \sum_{e\in S_j} y_e$，且每个元素 $e\in U$ 至多属于 $f$ 个子集 $S_j$，交换求和次序并应用 LP 弱对偶得

$$
\sum_{j\in I} w_j
  = \sum_{j\in I}\sum_{e\in S_j} y_e
  = \sum_{e\in U} |\{j\in I : e\in S_j\}|\,y_e
  \le f\sum_{e\in U} y_e
  \le f\,\mathrm{OPT}_{\mathrm{LP}}
  \le f\,\mathrm{OPT}.
$$

当 $f=2$（每条边恰含 $2$ 个端点）时即退化为定理 8.14。

### 8.5

(1) 在固定买价 $B$ 下采用不带加性常数的严格竞争比 $\sup_{T\ge 1}\mathrm{ALG}(T)/\mathrm{OPT}(T)$。任何确定性在线策略唯一等价于选择一个购买日 $t\in{\mathbb{N}}_+\cup\{\infty\}$（前 $t-1$ 天租，若持续至第 $t$ 天则买入；$t=\infty$ 表示永不买）。若 $t=\infty$，当实际天数 $T\to\infty$ 时比值 $T/B\to\infty$。对有限 $t\ge 1$，取对手序列 $T=t$，此时算法总费用为 $t-1+B$，离线最优为 $\min(t,B)$，比值为

$$
\rho(t) \coloneqq \frac{t-1+B}{\min(t,B)}
  = \begin{cases}
      1 + \frac{B-1}{t}, & 1\le t\le B, \\
      1 + \frac{t-1}{B}, & t > B.
    \end{cases}
$$

显然 $\rho(t)$ 在 $t\le B$ 上严格递减、在 $t\ge B$ 上严格递增，故在 $t=B$ 处取得唯一最小值 $2-1/B$。反过来，当 $t=B$ 时检验一切 $T\ge 1$：若 $T<B$，算法仅付租金 $T=\mathrm{OPT}(T)$，比值为 $1$；若 $T\ge B$，算法付 $2B-1$ 而 $\mathrm{OPT}(T)=B$，比值为 $2-1/B$。故 $t=B$ 达到精确最优严格竞争比 $2-1/B$。

(2) 记 $q\coloneqq1-\frac{1}{B}$。由归一化条件 $1=\sum_{j=1}^B c\,q^{B-j} = c\,\frac{1-q^B}{1-q} = c\,B(1-q^B)$，得 $c=\frac{1}{B(1-q^B)}$。对任意实际天数 $T\in\{1,\dots,B\}$，算法期望代价为

$$
\begin{aligned}
\mathbb{E}\bigl[\mathrm{ALG}(T)\bigr]
  &= \sum_{j=1}^T (j-1+B)p_j + \sum_{j=T+1}^B T\,p_j.
\end{aligned}
$$

利用递推 $p_j = q^{-1} p_{j-1}$ 与 $B(1-q)=1$ 验证相邻差分（$1\le T<B$）：

$$
\begin{aligned}
\mathbb{E}\bigl[\mathrm{ALG}(T+1)\bigr] - \mathbb{E}\bigl[\mathrm{ALG}(T)\bigr]
  &= B p_{T+1} + \sum_{j=T+2}^B p_j \\
  &= c\Bigl(B q^{B-T-1} + \frac{1-q^{B-T-1}}{1-q}\Bigr)
   = c B = \frac{1}{1-q^B}.
\end{aligned}
$$

又当 $T=1$ 时，$\mathbb{E}[\mathrm{ALG}(1)] = B p_1 + \sum_{j=2}^B p_j = B p_1 + (1-p_1) = 1 + (B-1)c q^{B-1} = 1 + B c q^B = \frac{1-q^B+q^B}{1-q^B} = \frac{1}{1-q^B}$。由归纳法，对一切 $T\in\{1,\dots,B\}$ 均有 $\mathbb{E}[\mathrm{ALG}(T)] = \frac{T}{1-q^B} = \frac{1}{1-q^B}\mathrm{OPT}(T)$；当 $T>B$ 时，算法至迟在第 $B$ 天购买，期望代价仍等于 $\mathbb{E}[\mathrm{ALG}(B)] = \frac{B}{1-q^B} = \frac{1}{1-q^B}\mathrm{OPT}(T)$。故严格竞争比恒为 $\bigl(1-(1-1/B)^B\bigr)^{-1}\xrightarrow{B\to\infty}\frac{e}{e-1}$。

### 8.6

随机标记算法（`Marking`）维护每页的“标记”位：命中时标为已标记；缺页时，若当前缓存全部页均已标记则清空全部标记（标志新阶段开始），再从缓存中全部*未标记*页面里均匀随机淘汰一页，并载入并标记当前请求页。离线最优 `OPT`（Belady 算法）每次缺页时淘汰下一次出现位置最远的页面。自包含 Python 实测代码如下：

```python
import random
from collections import deque

def run_lru(seq, k):
    cache, faults = [], 0
    for p in seq:
        if p in cache:
            cache.remove(p); cache.append(p)
        else:
            faults += 1
            if len(cache) == k: cache.pop(0)
            cache.append(p)
    return faults

def run_fifo(seq, k):
    q, s, faults = deque(), set(), 0
    for p in seq:
        if p not in s:
            faults += 1
            if len(q) == k: s.remove(q.popleft())
            q.append(p); s.add(p)
    return faults

def run_marking(seq, k, rng):
    cache, marked, faults = set(), set(), 0
    for p in seq:
        if p in cache:
            marked.add(p)
        else:
            faults += 1
            if len(cache) == k:
                if len(marked) == k: marked.clear()
                unm = sorted(cache - marked)
                cache.remove(rng.choice(unm))
            cache.add(p); marked.add(p)
    return faults

def run_opt(seq, k):
    n = len(seq)
    nxt, last = [n] * n, {}
    for i in range(n - 1, -1, -1):
        if seq[i] in last: nxt[i] = last[seq[i]]
        last[seq[i]] = i
    cache, pos, faults = set(), {}, 0
    for i, p in enumerate(seq):
        if p in cache:
            pos[p] = nxt[i]
        else:
            faults += 1
            if len(cache) == k:
                vic = max(cache, key=lambda x: pos[x])
                cache.remove(vic); del pos[vic]
            cache.add(p); pos[p] = nxt[i]
    return faults

def gen_bursty(k, n, seed):
    rng = random.Random(seed)
    seq, univ = [], list(range(2 * k))
    hot = rng.sample(univ, k)
    for step in range(n):
        if step % (2 * k) == 0:
            cold = [x for x in univ if x not in hot]
            hot[rng.randrange(k)] = rng.choice(cold)
        p = rng.choice(hot if rng.random() < 0.85 else univ)
        seq.append(p)
    return seq

for k in (4, 8):
    cyc = [i % (k + 1) for i in range(400)]
    bst = gen_bursty(k, 800, seed=42 + k)
    for tag, seq in (("cyc", cyc), ("bst", bst)):
        opt = run_opt(seq, k)
        lru, fifo = run_lru(seq, k), run_fifo(seq, k)
        mrk = sum(run_marking(seq, k, random.Random(100 + t))
                  for t in range(40)) / 40.0
        assert lru <= k * opt + k and fifo <= k * opt + k
        print(f"k={k} {tag}: OPT={opt} LRU={lru/opt:.2f} "
              f"FIFO={fifo/opt:.2f} MRK={mrk/opt:.2f}")
```

**实际运行输出与解读**：

```text
k=4 cyc: OPT=103 LRU=3.88 FIFO=3.88 MRK=2.05
k=4 bst: OPT=141 LRU=1.82 FIFO=1.84 MRK=1.86
k=8 cyc: OPT=57 LRU=7.02 FIFO=7.02 MRK=2.47
k=8 bst: OPT=97 LRU=1.88 FIFO=2.30 MRK=2.09
```

在 $k+1$ 页循环对抗序列上，`LRU` 与 `FIFO` 的缺页比分别高达 $3.88$（$k=4$）与 $7.02$（$k=8$，因初载项略低于渐近极限 $4$ 与 $8$），而随机 `Marking` 借助阶段内随机淘汰将比值降至 $2.05$ 与 $2.47$，印证了 $O(\ln k)$ 对数级改善；在局部突发序列上，三类策略的经验竞争比均位于 $1.82$–$2.30$ 之间，且所有实例均严格满足确定性竞争上界 $\mathrm{ALG}\le k\,\mathrm{OPT}+k$。

## 第 9 章\quad算法博弈论、机制设计与分布式共识导引

### 9.1

设第一条边（延迟 $x^p$）上流量为 $x\in[0,1]$，第二条边（恒耗时 $1$）上流量为 $1-x$。若 $x<1$，则第二条边承载正流量且耗时为 $1 > x^p$，出行者改走第一条边可严格降低延迟，故不均衡；当 $x=1$ 时两条边延迟均为 $1$，无单方改进余地，因此 $x=1$ 是唯一 Wardrop 均衡流，社会总成本 $C(1)=1\cdot 1^p + 0 = 1$。

社会总成本为 $C(y)=y^{p+1} + (1-y)$（$y\in[0,1]$）。求导得 $C'(y)=(p+1)y^p - 1 = 0$，唯一驻点为 $y^*=(p+1)^{-1/p}\in(0,1)$，且 $C''(y)=p(p+1)y^{p-1}>0$ 故为全局最小值。代入计算最优总成本：

$$
C(y^*) = (y^*)^{p+1} + 1 - y^*
  = 1 - y^*\bigl(1 - (y^*)^p\bigr)
  = 1 - \frac{p}{(p+1)^{1+1/p}}.
$$

因此无政府代价的精确闭式为

$$
\mathrm{PoA}(p)
  = \frac{1}{1 - p(p+1)^{-(1+1/p)}}.
$$

当 $p=1$ 时，$C(y^*)=1-\frac{1}{4}=\frac{3}{4}$，$\mathrm{PoA}(1)=\frac{4}{3}$；当 $p\to\infty$ 时，$(p+1)^{1/p}=e^{\frac{\ln(p+1)}{p}}=1+\frac{\ln p}{p}+O(\frac{\ln^2 p}{p^2})$，从而 $1-p(p+1)^{-1-1/p}=\frac{\ln p + 1 + o(1)}{p}$，故 $\mathrm{PoA}(p)\sim \frac{p}{\ln p}$。

### 9.2

在单件物品拍卖中，可行结果集 $\Omega=\{0,1,\dots,n\}$ 表示物品归属（$0$ 表示流拍）。社会福利最大化分配 $x^*(b)$ 将物品授予报价最高者（不妨设买家 $1$，并约定平局按序号打破），总报告福利为 $b_1$。

对任意未获物品的买家 $i\ge 2$，去掉他后其余买家的最高报价仍为 $b_1$，而当前分配中其余人报告值之和亦为 $b_1$，故 $p_i(b)=b_1 - b_1 = 0$。对胜者买家 $1$，去掉他后其余买家的最大可能福利为 $\max_{j\ge 2} b_j = b_2$（若 $n=1$ 则为 $0$），而当前分配中其余人未获得物品故所得报告值为 $0$，因此

$$
p_1(b) = \max_{j\neq 1} b_j - 0 = b_2.
$$

即最高报价者胜出并支付第二高报价，其余人支付 $0$，与 Vickrey 二价密封拍卖完全一致。

### 9.3

记收益矩阵 $u_1(a,b)\in\{0,+1,-1\}$（按 $(a-b)\bmod 3$ 依次对应 $0,1,2$）。在联合分布 $\sigma=\frac{1}{3}\delta_{(0,1)}+\frac{1}{3}\delta_{(1,0)}+\frac{1}{3}\delta_{(2,2)}$ 下，双方均按建议行动时，甲在三种情形下的收益依次为 $-1,+1,0$，期望收益为 $\mathbb{E}[u_1]=0$；乙对称地亦得 $0$。

检验 CCE 条件（看建议前改用固定行动 $a'\in\{0,1,2\}$）：注意乙的边缘分布恰为 $(1/3,1/3,1/3)$ 均匀分布。因此无论甲固定改出 $a'=0,1$ 还是 $2$，与均匀随机的乙对弈时胜负平概率皆为 $1/3$，期望收益恒为 $0=\mathbb{E}[u_1]$；对乙完全对称。故 $\sigma$ 是精确的粗相关均衡（$\varepsilon=0$）。

检验相关均衡条件（看到自身建议后再选择替换规则 $r:\{0,1,2\}\to\{0,1,2\}$）：分别考察甲收到的三种建议信号：

- 收到建议 $0$（石头，概率 $1/3$）时，条件分布确定乙必出 $1$（布），服从建议得 $-1$；若改出 $2$（剪刀）则得 $+1$，该信号下的条件偏离增益为 $(+1)-(-1)=2$（对事前总期望的贡献为 $\frac{1}{3}\cdot 2=\frac{2}{3}$）；
- 收到建议 $1$（布，概率 $1/3$）时，乙必出 $0$（石头），服从建议已得最高收益 $+1$，条件偏离增益为 $0$；
- 收到建议 $2$（剪刀，概率 $1/3$）时，乙必出 $2$（剪刀），服从建议得 $0$；若改出 $0$（石头）则得 $+1$，条件偏离增益为 $(+1)-0=1$（对事前总期望的贡献为 $\frac{1}{3}\cdot 1=\frac{1}{3}$）。

因此，单信号下的最大条件偏离增益为 $2>0$（在收到建议 $0$ 时改出 $2$ 取得）；而若甲采用全局最优替换规则 $r(0)=2,\ r(1)=1,\ r(2)=0$，则在三种建议对下分别打出 $(2,1),(1,0),(0,2)$ 全部获胜，事前期望收益由 $0$ 升至 $+1$，最大事前期望交换增益为 $\frac{1}{3}(2+0+1)=1>0$（对乙完全对称）。故 $\sigma$ 不是相关均衡。

### 9.4

(1) **指数分布** $F(v)=1-e^{-\lambda v}$：密度 $f(v)=\lambda e^{-\lambda v}$，尾概率 $1-F(v)=e^{-\lambda v}$，故虚拟估值为

$$
\varphi(v) = v - \frac{e^{-\lambda v}}{\lambda e^{-\lambda v}} = v - \frac{1}{\lambda}.
$$

显然 $\varphi'(v)=1>0$ 严格递增，故分布正则。令 $\varphi(r^*)=0$ 得最优保留价 $r^*=\frac{1}{\lambda}$。单买家时仅当 $v\ge r^*$ 成交并支付 $r^*$，最优期望收益为

$$
\mathrm{Rev}_1 = r^*\bigl(1-F(r^*)\bigr) = \frac{1}{\lambda e}.
$$

(2) **Pareto 分布** $F(v)=1-(1+v)^{-\alpha}$（$\alpha>1$）：密度 $f(v)=\alpha(1+v)^{-\alpha-1}$，尾概率 $1-F(v)=(1+v)^{-\alpha}$，故虚拟估值为

$$
\varphi(v) = v - \frac{(1+v)^{-\alpha}}{\alpha(1+v)^{-\alpha-1}}
  = v - \frac{1+v}{\alpha}
  = \frac{(\alpha-1)v - 1}{\alpha}.
$$

因 $\alpha>1$，$\varphi'(v)=\frac{\alpha-1}{\alpha}>0$ 严格递增，分布正则。令 $\varphi(r^*)=0$ 得最优保留价 $r^*=\frac{1}{\alpha-1}$。单买家最优期望收益为

$$
\mathrm{Rev}_1
  = \frac{1}{\alpha-1}\!\left(1+\frac{1}{\alpha-1}\right)^{-\alpha}
  = \frac{(\alpha-1)^{\alpha-1}}{\alpha^{\alpha}}.
$$

（当 $\alpha\to 1^+$ 时期望估值发散而保留价 $r^*\to\infty$，收益趋于 $1$。）

### 9.5

先证整数不等式 $5y^2 + x^2 - 3xy - 3y \ge 0$（$\forall x,y\in{\mathbb{Z}}_{\ge 0}$）：

- 当 $y=0$ 时，左端 $=x^2\ge 0$（$x=0$ 取等）；
- 当 $y=1$ 时，左端 $=x^2 - 3x + 2 = (x-1)(x-2)$，对一切整数 $x\in{\mathbb{Z}}$ 均有 $(x-1)(x-2)\ge 0$，且在 $x=1$ 与 $x=2$ 处取等；
- 当 $y\ge 2$ 时，关于 $x$ 配方得

$$
\Bigl(x - \frac{3}{2}y\Bigr)^2 + \frac{11}{4}y^2 - 3y
    = \Bigl(x - \frac{3}{2}y\Bigr)^2 + y\Bigl(\frac{11}{4}y - 3\Bigr) > 0,
$$

  因 $y\ge 2\implies \frac{11}{4}y-3\ge \frac{5}{2}>0$。

故 $y(x+1)\le \frac{5}{3} y^2 + \frac{1}{3} x^2$ 对全部非负整数成立，两边乘以 $3$ 整理即证。

现设 $s,s^*$ 为原子拥塞博弈中的任意两个纯策略组合，记边 $e$ 在 $s$ 与 $s^*$ 下的整数负载分别为 $x_e, y_e\in{\mathbb{Z}}_{\ge 0}$。当参与者 $i$ 单方由 $s_i$ 偏离至 $s_i^*$ 时，其经过的每条边 $e\in s_i^*$ 的负载至多由 $x_e$ 增至 $x_e+1$，故 $c_i(s_i^*, s_{-i})\le \sum_{e\in s_i^*} \ell_e(x_e+1)$。对全部 $i\in[n]$ 求和并利用上述不等式（以及 $b_e y_e\le \frac{5}{3}b_e y_e + \frac{1}{3}b_e x_e$）：

$$
\begin{aligned}
\sum_{i=1}^{n} c_i(s_i^*, s_{-i})
  &\le \sum_{e\in E} y_e\bigl(a_e(x_e+1) + b_e\bigr) \\
  &\le \sum_{e\in E}\Bigl(\frac{5}{3}(a_e y_e^2 + b_e y_e)
       + \frac{1}{3}(a_e x_e^2 + b_e x_e)\Bigr)
   = \frac{5}{3} C(s^*) + \frac{1}{3} C(s).
\end{aligned}
$$

因此任意仿射原子拥塞博弈均为 $(\frac{5}{3},\frac{1}{3})$-平滑的。直接套用定理 9.6(1)，立得一切纯/混合 Nash 均衡与粗相关均衡的无政府代价均不超过 $\frac{5/3}{1-1/3}=\frac{5}{2}$。

### 9.6

用自包含 Python 脚本实现任意方向提议的 Gale–Shapley 算法、稳定性检验（遍历全部 $n^2$ 对检查阻塞对）以及全部 $4!=24$ 个完美匹配的全量枚举，显式验证 $M$-最优匹配与 $W$-最优匹配在全体稳定匹配集合中的极值对偶关系：

```python
from itertools import permutations

M_PREF = [
    [0, 1, 2, 3], [1, 0, 3, 2],
    [2, 3, 0, 1], [3, 2, 1, 0],
]
W_PREF = [
    [1, 0, 3, 2], [0, 1, 2, 3],
    [3, 2, 1, 0], [2, 3, 0, 1],
]

def gale_shapley(prop_pref, recv_pref):
    n = len(prop_pref)
    rank = [{p: r for r, p in enumerate(row)}
            for row in recv_pref]
    nxt = [0] * n
    free = list(range(n))
    match_r = [None] * n
    while free:
        p = free.pop(0)
        r = prop_pref[p][nxt[p]]
        nxt[p] += 1
        cur = match_r[r]
        if cur is None:
            match_r[r] = p
        elif rank[r][p] < rank[r][cur]:
            match_r[r] = p
            free.append(cur)
        else:
            free.append(p)
    match_p = [0] * n
    for r, p in enumerate(match_r):
        match_p[p] = r
    return tuple(match_p)

def is_stable(m_to_w):
    n = len(m_to_w)
    w_to_m = [0] * n
    for m, w in enumerate(m_to_w):
        w_to_m[w] = m
    for m in range(n):
        mr = M_PREF[m]
        for w in range(n):
            wr = W_PREF[w]
            if (mr.index(w) < mr.index(m_to_w[m])
                and wr.index(m) < wr.index(w_to_m[w])):
                return False
    return True

m_opt = gale_shapley(M_PREF, W_PREF)
w_raw = gale_shapley(W_PREF, M_PREF)
w_opt = tuple(w_raw.index(m) for m in range(4))
all_st = [p for p in permutations(range(4)) if is_stable(p)]
assert m_opt in all_st and w_opt in all_st
# 验证 M-最优解对所有 m 不劣于任何稳定匹配, W-最优解反之
for s in all_st:
    for m in range(4):
        rm = M_PREF[m]
        assert rm.index(m_opt[m]) <= rm.index(s[m])
        assert rm.index(s[m]) <= rm.index(w_opt[m])
print(f"Stable count: {len(all_st)} / 24")
for idx, s in enumerate(all_st):
    tag = "M-opt" if s == m_opt else (
        "W-opt" if s == w_opt else "mid  ")
    m_rk = [M_PREF[m].index(s[m]) for m in range(4)]
    print(f"  [{idx}] {tag}: M->W={s} M_rk={m_rk}")
```

**实际运行输出与解读**：

```text
Stable count: 4 / 24
  [0] M-opt: M->W=(0, 1, 2, 3) M_rk=[0, 0, 0, 0]
  [1] mid  : M->W=(0, 1, 3, 2) M_rk=[0, 0, 1, 1]
  [2] mid  : M->W=(1, 0, 2, 3) M_rk=[1, 1, 0, 0]
  [3] W-opt: M->W=(1, 0, 3, 2) M_rk=[1, 1, 1, 1]
```

在全部 $24$ 个完美匹配中共有 $4$ 个稳定匹配（构成 $2\times 2$ 布尔格结构）：$M$ 方提议所得的 $(0,1,2,3)$ 让每位提议者皆取得排名第 $0$ 的首选伴侣（同时让 $W$ 方皆获排名第 $1$ 的次选）；$W$ 方提议所得的 $(1,0,3,2)$ 则恰好倒转，成为 $W$ 方的全员首选与 $M$ 方的稳定底元，其余两个稳定匹配在两个 $2\times 2$ 子块间各取一半。

## 第 10 章\quad形式语言、时序逻辑、可计算性与 Kolmogorov 复杂度

### 10.1

定义 $5$ 状态 DFA $M_5=(Q,\{0,1\},\delta,0,\{0\})$，其中 $Q=\{0,1,2,3,4\}$，$\delta(r,b)=(2r+b)\bmod 5$。对串长归纳立知读完串 $w$ 后所处状态恰为 $w$ 的无符号二进制值模 $5$ 的余数，故 $L(M_5)=L_5$，于是 $\mathrm{ind}(\sim_{L_5})\le 5$。

为证 $\mathrm{ind}(\sim_{L_5})\ge 5$，任取 $5$ 个代表前缀 $u_0=\varepsilon, u_1=1, u_2=10, u_3=11, u_4=100$，其数值模 $5$ 依次为 $0,1,2,3,4$。对任意两不同余数 $r,s\in\{0,1,2,3,4\}$（$r\neq s$），取 $3$ 位二进制串 $w_r$ 表示非负整数 $b_r \coloneqq (-8r)\bmod 5 \in\{0,1,2,3,4\}$（因 $4 < 2^3=8$，必可写为恰 $3$ 位二进制串，不足高位补 $0$）。将 $w_r$ 接在余数 $s$ 之后，所得新余数为

$$
(8s + b_r) \bmod 5 = 8(s - r) \bmod 5.
$$

由于 $\gcd(8,5)=1$，上式等于 $0$ 当且仅当 $s\equiv r\pmod 5$，即 $s=r$。因此 $u_r w_r\in L_5$ 而 $u_s w_r\notin L_5$，这说明长度为 $3$ 的串 $w_r$ 区分 $u_r$ 与其余一切 $u_s$。故 $\mathrm{ind}(\sim_{L_5})=5$，由定理 10.2 知 $M_5$ 是唯一极小 DFA。

### 10.2

考察无穷前缀族 $\{a^m\}_{m\ge 0}$。对任意 $m\neq n$，后缀 $b^m$ 满足 $a^m b^m\in L_{\mathrm{eq}}$ 而 $a^n b^m\notin L_{\mathrm{eq}}$，故 $a^m\not\sim_{L_{\mathrm{eq}}} a^n$。由此 $\mathrm{ind}(\sim_{L_{\mathrm{eq}}})=\infty$，由定理 10.2 知 $L_{\mathrm{eq}}$ 不是正则语言。

生成 $L_{\mathrm{eq}}$ 的上下文无关文法为 $G=(\{S\},\{a,b\},P,S)$，产生式仅两条：$S\to aSb \mid \varepsilon$。对推导出步数归纳可知，经 $n+1$ 步推导唯一产生 $a^n b^n$（$n\ge 0$）。

识别 $L_{\mathrm{eq}}$ 的确定下推自动机（按终态接受）构造如下：状态集 $Q=\{q_{\mathrm{init}},q_0,q_1,q_{\mathrm{acc}}\}$，初态 $q_{\mathrm{init}}$，接受态集 $F=\{q_{\mathrm{init}},q_{\mathrm{acc}}\}$，栈字母表 $\Gamma=\{A,\bot\}$，初始栈底为 $\bot$：

- 在 $(q_{\mathrm{init}},\bot)$ 读取 $a$ 时压入 $A$ 并转入 $q_0$（无 $\varepsilon$-转移，故空串 $\varepsilon$ 停留于 $q_{\mathrm{init}}\in F$ 直接接受）；
- 在 $(q_0,A)$ 读取 $a$ 时压入 $A$ 并留在 $q_0$，读取 $b$ 时弹出 $A$ 并转入 $q_1$；
- 在 $(q_1,A)$ 读取 $b$ 时弹出 $A$ 并留在 $q_1$；在 $(q_1,\bot)$ 无读字符转移，仅作 $\varepsilon$-转移转入 $q_{\mathrm{acc}}$（$q_{\mathrm{acc}}$ 及所有未列情形均无出边，若仍有未读输入则自动拒绝）。

对每个 $(q,X)\in Q\times\Gamma$，$\varepsilon$-转移与读字符转移互不同时存在，故严格满足 DPDA 确定性条件，且精确接受 $L_{\mathrm{eq}}$。

### 10.3

（$\Rightarrow$）若 $L$ 有限，则把全部元素按规范序写入程序，依次打印后立即停机，空语言直接停机。若 $L$ 无限且可判定，设 $D$ 为 $L$ 的判定器。构造规范枚举器 $E$：按长度-字典序依次生成全部串 $w_1,w_2,\dots\in\Sigma^*$，对每个 $w_i$ 调用判定器 $D(w_i)$，若接受则打印 $w_i$，否则跳过。由于 $D$ 每次都停机，$E$ 按严格递增规范序输出 $L$ 的全部元素。

（$\Leftarrow$）设 $E$ 为 $L$ 的规范枚举器，分两种情形构造 $L$ 的判定器 $D$：

- **情形 1（$L$ 有限）**：任何有限语言均可由有限查表机器直接判定（将 $L$ 的有限个串硬编码进转移表，逐一比对输入 $x$ 后立即停机），无须运行 $E$。
- **情形 2（$L$ 无限）**：给定输入 $x\in\Sigma^*$，判定器 $D$ 启动 $E$ 并监控其输出流。每当 $E$ 打印一个串 $y$：若 $y=x$，则 $D$ 立即接受；若 $y$ 在规范序中严格大于 $x$（即 $|y|>|x|$，或 $|y|=|x|$ 且字典序 $y>x$），因 $E$ 按严格递增序输出，此后不可能再出现 $x$，故 $D$ 立即拒绝。因为 $L$ 无限且长度不超过 $|x|$ 的字符串总数有限，$E$ 必在有限步内打印出某个不小于 $x$ 的串，故 $D$ 必定停机并正确判定 $L$。

（注：虽然我们不一定能算法化区分给定枚举器的语言是否有限，但存在性证明只需指出两种情形下各存在一台判定 $L$ 的图灵机即可。）

### 10.4

**(a) $L_{\mathrm{reg}}$ 不可判定**。由于空语言 $\emptyset$ 是正则语言，而上下文无关语言 $\{0^n 1^n : n\ge 0\}\in\mathsf{RE}$ 不是正则语言，故 $\mathcal{P}_{\mathrm{reg}}$ 是 $\mathsf{RE}$ 的非平凡语义子族，由定理 10.18（Rice 定理）立知 $L_{\mathrm{reg}}$ 不可判定。给出从 $\mathrm{HALT}_{\mathrm{TM}}$ 的显式归约：给定 $\langle M,w\rangle$，构造新机器 $M'$，在输入 $x$ 上先模拟 $M(w)$；若 $M(w)$ 停机，则检查 $x$ 是否形如 $0^n 1^n$（是则接受，否则拒绝）。于是若 $M(w)$ 停机，则 $L(M')=\{0^n 1^n\}$ 非正则（$\langle M'\rangle\notin L_{\mathrm{reg}}$）；若 $M(w)$ 不停机，则 $L(M')=\emptyset$ 正则（$\langle M'\rangle\in L_{\mathrm{reg}}$）。故若 $L_{\mathrm{reg}}$ 可判定，翻转其输出便判定 $\mathrm{HALT}_{\mathrm{TM}}$，矛盾。

**(b) $L_{100}$ 可判定**。Rice 定理不适用于 $L_{100}$，因为“前 $100$ 步访问状态 $q^*$”依赖机器的内部执行轨迹与状态名（语法/计算过程性质），而非仅依赖最终语言 $L(M)$——两台识别同一空语言的图灵机完全可能一台在 $100$ 步内经过 $q^*$ 而另一台不经过。其判定器较为简单：在输入 $\langle M\rangle$ 上用通用机 $U$ 模拟 $M(\varepsilon)$ 至多 $100$ 步，实时监控当前状态是否等于 $q^*$；若 $100$ 步内触及 $q^*$ 则接受，否则（含提前停机或满 $100$ 步未触及）一律拒绝。该模拟器总在有限步内终止，故 $L_{100}\in\mathsf{R}$。

### 10.5

对每个 $x\in\{0,1\}^*$，使 $V(r)=x$ 的合法程序 $r$ 恰好与使 $U(p)=x$ 的程序 $p$ 一一对应（经比特复写映射 $p\mapsto r$），且恒有 $|r|=2|p|$。取最短程序立得 $C_V(x)=2C_U(x)$，从而 $C_V(x)-C_U(x)=C_U(x)$。由定理 10.25(1)，对任意正整数 $n$ 存在 $n$ 位串 $x_n$ 满足 $C_U(x_n)\ge n$，于是 $C_V(x_n)-C_U(x_n)\ge n\to\infty$，差值无界。这表明：仅有“可计算模拟”并不足以保证常数不变性；加法最优性要求对任意图灵机 $W$ 均存在常数 $c_W$，使 $W$ 的每个程序 $q$ 都能以至多加性长度开销 $|r|\le |q|+c_W$ 翻译为产生相同输出的程序，而非如 $V$ 那样付出乘性开销 $2|q|$。命题 10.24 中以固定长自界定前缀接原样程序执行是实现该加性界的充分构造，却并非必要形式——例如定义通用机 $\widehat{U}(q\,01\,\overline{\langle W\rangle}^{\mathrm{rev}})\coloneqq W(q)$ 将机器编码置于固定后缀，同样满足 $C_{\widehat{U}}(x)\le C_W(x)+2|\langle W\rangle|+2$ 而具加法最优性。

现证忙碌海狸函数的超可计算增长性质。给定任意正整数值全可计算函数 $f:{\mathbb{N}}\to{\mathbb{N}}_+$，定义单调严格递增全可计算函数 $F(n)\coloneqq1+\sum_{k=0}^{n} f(k)$，并取一台计算 $F$ 的确定单带图灵机 $M_F$（设其有 $c_1\ge 1$ 个状态，以一元记法 $1^n$ 为输入并输出 $1^{F(n)}$ 后停机）。另构造固定状态数 $c_2\ge 1$ 的翻倍机 $M_{\mathrm{dbl}}$（将 $1^n$ 变为 $1^{2n}$）与空带生成机 $G_n$（用 $n$ 个状态在空白带上连续写 $n$ 个 $1$）。将机器串接为复合单带机 $N_n \coloneqq G_n \to M_{\mathrm{dbl}} \to M_F$：总状态数为 $n + c_f$（其中常数 $c_f\coloneqq c_1+c_2\ge 1$ 仅依赖 $f$）。机器 $N_n$ 从空白带出发必然停机，且停机时至少已向纸带输出 $F(2n)$ 个 $1$，故其步数至少为 $F(2n) \ge F(n) > f(n)$，即对一切 $n\ge 1$ 有 $S(n+c_f) \ge F(2n) > f(n)$。取新正整数值全可计算函数 $\tilde{f}(n)\coloneqq (n+1)\cdot\max_{k\le 2n} f(k)$ 重复上述结论得常数 $c_{\tilde{f}}\ge 1$，使对一切 $n\ge 1$ 有 $S(n+c_{\tilde{f}}) > \tilde{f}(n)$。对所有 $m\ge 2c_{\tilde{f}}$ 令 $n\coloneqq m-c_{\tilde{f}}$，则 $n\ge c_{\tilde{f}}\ge 1$、$n+1 > m/2$ 且 $2n=2m-2c_{\tilde{f}}\ge m$，从而 $S(m)=S(n+c_{\tilde{f}})>\tilde{f}(n)\ge (n+1)f(m)>\frac{m}{2}f(m)$，故 $S(m)/f(m)>m/2\to\infty$。

### 10.6

自包含 Rust 2021 实现如下：第一部分对标准 $5$ 状态与冗余 $10$ 状态模 $5$ DFA 执行 Moore 分划细化，第二部分对打印任务 Kripke 模型执行 LTL/Büchi 嵌套 DFS 检验。

```rust
fn moore_minimize(
    trans: &[[usize; 2]], accept: &[bool],
) -> (usize, Vec<usize>) {
    let n = trans.len();
    let mut cls: Vec<usize> = accept.iter()
        .map(|&a| if a { 1 } else { 0 }).collect();
    loop {
        let mut sigs: Vec<(usize, usize, usize)> = (0..n)
            .map(|s| (cls[s], cls[trans[s][0]],
                      cls[trans[s][1]]))
            .collect();
        let mut uniq = sigs.clone();
        uniq.sort_unstable();
        uniq.dedup();
        let next_cls: Vec<usize> = sigs.drain(..)
            .map(|k| uniq.binary_search(&k).unwrap())
            .collect();
        if next_cls == cls {
            return (uniq.len(), cls);
        }
        cls = next_cls;
    }
}

// 否定 NBA: F(start and G not done), q=0(seek), q=1(wait,接受)
fn nba_step(q: usize, start: bool, done: bool) -> Vec<usize> {
    match q {
        0 => if start && !done {
            vec![0, 1]
        } else {
            vec![0]
        },
        1 => if !done { vec![1] } else { vec![] },
        _ => vec![],
    }
}

fn find_lasso(
    adj: &[Vec<usize>], labels: &[(bool, bool)],
) -> Option<(Vec<usize>, Vec<usize>)> {
    let n = adj.len();
    let mut edges = vec![vec![]; n * 2];
    for s in 0..n {
        for &ns in &adj[s] {
            let (st, dn) = labels[ns];
            for q in 0..2 {
                for nq in nba_step(q, st, dn) {
                    edges[s * 2 + q].push(ns * 2 + nq);
                }
            }
        }
    }
    let mut v1 = vec![false; n * 2];
    let mut v2 = vec![false; n * 2];
    let mut stk = Vec::new();
    fn dfs2(
        u: usize, tgt: usize, e: &[Vec<usize>],
        v2: &mut [bool], cyc: &mut Vec<usize>,
    ) -> bool {
        v2[u] = true;
        cyc.push(u / 2);
        for &w in &e[u] {
            if w == tgt { cyc.push(w / 2); return true; }
            if !v2[w] && dfs2(w, tgt, e, v2, cyc) {
                return true;
            }
        }
        cyc.pop();
        false
    }
    fn dfs1(
        u: usize, e: &[Vec<usize>], v1: &mut [bool],
        v2: &mut [bool], stk: &mut Vec<usize>,
    ) -> Option<(Vec<usize>, Vec<usize>)> {
        v1[u] = true;
        stk.push(u / 2);
        for &w in &e[u] {
            if !v1[w] {
                if let Some(r) = dfs1(w, e, v1, v2, stk) {
                    return Some(r);
                }
            }
        }
        if u % 2 == 1 {
            let mut cyc = Vec::new();
            if dfs2(u, u, e, v2, &mut cyc) {
                return Some((stk.clone(), cyc));
            }
        }
        stk.pop();
        None
    }
    let (st0, dn0) = labels[0];
    for q0 in nba_step(0, st0, dn0) {
        let u0 = q0;
        if !v1[u0] {
            let r = dfs1(
                u0, &edges, &mut v1, &mut v2, &mut stk,
            );
            if r.is_some() { return r; }
        }
    }
    None
}

fn main() {
    let t5: Vec<[usize; 2]> = (0..5)
        .map(|r| [(2 * r) % 5, (2 * r + 1) % 5]).collect();
    let a5: Vec<bool> = (0..5).map(|r| r == 0).collect();
    let t10: Vec<[usize; 2]> = (0..10)
        .map(|r| [(2 * r) % 10, (2 * r + 1) % 10]).collect();
    let a10: Vec<bool> = (0..10)
        .map(|r| r % 5 == 0).collect();
    let (k5, _) = moore_minimize(&t5, &a5);
    let (k10, cls10) = moore_minimize(&t10, &a10);
    assert_eq!((k5, k10), (5, 5));
    for r in 0..5 {
        assert_eq!(cls10[r], cls10[r + 5]);
        let suffix = (5 - (8 * r) % 5) % 5;
        for start in 0..10 {
            let mut state = start;
            for bit in (0..3).rev() {
                state = t10[state][(suffix >> bit) & 1];
            }
            assert_eq!(a10[state], start % 5 == r);
        }
    }
    println!("Moore min DFA: mod5={}, mod10->{}", k5, k10);

    // 打印任务模型: 0=Wait(start), 1=Proc, 2=Jam, 3=Done
    let adj_bug = vec![vec![1], vec![2, 3], vec![1], vec![3]];
    let lab_bug = vec![
        (true, false), (false, false),
        (false, false), (false, true),
    ];
    let cex = find_lasso(&adj_bug, &lab_bug).unwrap();
    // 限最多缺纸 1 次: 新增状态 4(重试处理)->3
    let adj_cap = vec![
        vec![1], vec![2, 3], vec![4], vec![3], vec![3],
    ];
    let lab_cap = vec![
        (true, false), (false, false), (false, false),
        (false, true), (false, false),
    ];
    let ok = find_lasso(&adj_cap, &lab_cap);
    assert!(ok.is_none());
    println!(
        "Print bug lasso: pref={:?}, cyc={:?}", cex.0, cex.1
    );
    println!("Print cap-1 safe: {}", ok.is_none());
}
```

**实际运行输出与解读**：

```text
Moore min DFA: mod5=5, mod10->5
Print bug lasso: pref=[0, 1, 2], cyc=[2, 1, 2]
Print cap-1 safe: true
```

分划细化确认标准 $5$ 状态与冗余 $10$ 状态模 $5$ 自动机均归约为唯一 $5$ 个等价类（且 $r$ 与 $r+5$ 同类）；打印任务模型在未限制缺纸次数时检出无限重试套索 $0\to (1\to 2)^\omega$，增设重试状态 $4$ 后接受环被消除，验证了 $\mathrm{G}(\text{start}\to\mathrm{F}\,\text{done})$。

## 第 11 章\quad经典时间空间复杂度与描述复杂度

### 11.1

设 $L\in\mathsf{P}$ 由多项式时间确定机 $M$ 判定。取空证书 $y=\varepsilon$ 并令验证器 $V(x,y)\coloneqq M(x)$，立得 $L\in\mathsf{NP}$。又因为翻转 $M$ 的输出即得 $\overline{L}$ 的多项式时间判定器，故 $\mathsf{P}$ 对补封闭：$\overline{L}\in\mathsf{P}\subseteq\mathsf{NP}$，从而 $L\in\mathsf{coNP}$。于是 $\mathsf{P}\subseteq\mathsf{NP}\cap\mathsf{coNP}$。

再证 $\mathsf{NP}\subseteq\mathsf{PSPACE}$（取补及 $\mathsf{PSPACE}$ 对补封闭同时给出 $\mathsf{coNP}\subseteq\mathsf{PSPACE}$）：设 $L\in\mathsf{NP}$ 对应多项式时间验证器 $V(x,y)$，证书长 $p(|x|)$ 且运行时间不超过 $q(|x|)$。构造确定机依次按字典序枚举全部 $2^{p(|x|)}$ 个证书 $y\in\{0,1\}^{p(|x|)}$，对每个 $y$ 模拟 $V(x,y)$ 并在每次试验结束后擦除复用工作带。因模拟 $V(x,y)$ 耗时不超过 $q(|x|)$，至多访问 $q(|x|)$ 个带格，故总工作空间为 $O(p(|x|)+q(|x|))=\operatorname{poly}(|x|)$，即 $L\in\mathsf{PSPACE}$。

若 $\mathsf{P}=\mathsf{NP}$，由 $\mathsf{P}$ 对补封闭立得 $\mathsf{coNP}=\mathsf{coP}=\mathsf{P}=\mathsf{NP}$；逆否命题即 $\mathsf{NP}\neq\mathsf{coNP}\implies\mathsf{P}\neq\mathsf{NP}$。

### 11.2

设 $\varphi$ 含 $n$ 个变元 $x_1,\dots,x_n$ 与 $m$ 个至多 $3$ 文字的非空子句 $C_1,\dots,C_m$（重复文字按出现次数计，空子句可直接映到无解实例）。按例 11.6 构造的 $2n+2m$ 个整数每个恰有 $n+m$ 位十进制数字，输入总位长为 $O((n+m)^2)$，可在多项式时间内显式生成。

因为每个变元列中仅 $v_i, v_i'$ 两位为 $1$（列和至多 $2<10$），每个子句列中至多 $3$ 个文字数与两个松弛数（值 $1,2$）非零（列和至多 $3+1+2=6<10$），故任意子集求和在十进制下逐列独立、绝无进位。由此可得双向等价：

- 若 $\varphi$ 存在满足赋值 $\alpha$，对每个 $i$ 选 $v_i$（若 $\alpha(x_i)=1$）或 $v_i'$（若 $\alpha(x_i)=0$），前 $n$ 列和均为 $1$；每个子句 $C_j$ 含 $r_j\in\{1,2,3\}$ 个真文字，故第 $n+j$ 列已有和 $r_j$，从松弛数 $\{1,2\}$ 中唯一选出和为 $4-r_j\in\{1,2,3\}$ 的子集即精确达到目标位 $4$。
- 反之，若某子集和等于目标 $t$，由无进位性，前 $n$ 列各位为 $1$ 迫使每对 $\{v_i,v_i'\}$ 恰选其一，唯一定义赋值 $\alpha$；后 $m$ 列中松弛数 $\{1,2\}$ 之和至多为 $3$，要凑出 $4$ 必有至少一个入选文字数在第 $n+j$ 列贡献 $1$，即每个子句 $C_j$ 至少含一个真文字，$\alpha$ 满足 $\varphi$。

至于 $O(nW)$ 的背包动态规划算法，其复杂度关于数值 $W$ 多项式，但整数 $W$ 的输入位长为 $b=\lceil\log_2(W+1)\rceil$，在归约实例中 $W=t\ge 10^{n+m-1}$ 随 $n+m$ 指数增长（$W=2^{\Theta(\sqrt{|\text{input}|})}$），故 $O(nW)$ 仅是伪多项式时间，并不蕴含 $\mathsf{P}=\mathsf{NP}$。

### 11.3

**$\mathrm{PATH}$ 的 $\mathsf{NL}$-完全性**：成员性 $\mathrm{PATH}\in\mathsf{NL}$ 显见——从 $u=s$ 开始维护当前顶点编号与步数计数器（共 $O(\log n)$ 位），每步非确定猜一条出边 $(u,v)$ 更新 $u\leftarrow v$，若在 $n-1$ 步内到达 $t$ 即接受。困难性：任取 $L\in\mathsf{NL}$ 及判定它的 $O(\log n)$ 空间非确定机 $M$，令 $M$ 接受前清空工作带并将各带头归位，以统一接受格局。给定输入 $x$（$|x|=n$），构造对数空间归约机输出配置图 $G_{M,x}$ 及起终点 $(c_{\mathrm{start}},c_{\mathrm{acc}})$：由于每个格局仅占 $c\log n$ 位，归约机只需按序枚举全部格局对 $(C,C')$（用两个 $c\log n$ 位计数器），逐对检查 $C\to C'$ 是否为 $M$ 在 $x$ 上的合法单步转移并流式输出邻接表，无需在工作带存整张图。工作空间为 $O(\log n)$，且 $x\in L\iff \langle G_{M,x},c_{\mathrm{start}},c_{\mathrm{acc}}\rangle\in\mathrm{PATH}$。

**Savitch 基例允许 $0$ 步与时间上界**：最短路径长度 $d$ 未必恰好是 $2$ 的幂（例如 $d=3$ 须拆为 $2+1$，而 $1$ 步再拆为 $1+0$）。允许 $k=0$ 时以 $u=v$ 为真（$0$ 步可达），即可用“至多 $2^k$ 步”统一覆盖任意 $\le 2^k$ 的真实路长。设配置图顶点数为 $N\le 2^{c s(n)}$，令 $T(k)$ 为调用 $\mathrm{Reach}(u,v,k)$ 的最坏步数。每层遍历全部 $N$ 个中点 $w$，每个中点最多引发 $2$ 次 $k-1$ 层调用，故 $T(k)\le 2N\,T(k-1) + O(N(n+s(n)))$（计入扫描只读输入带的时间），展开至 $k=\lceil\log_2 N\rceil=O(s(n))$ 得

$$
T(k) \le (2N)^k \cdot O(n+s(n)) = 2^{O(k\log N+s(n))} = 2^{O(s(n)^2)}.
$$

### 11.4

若 $\mathsf{NP}=\mathsf{coNP}$，即 $\Sigma_1^{\mathsf{P}}=\Pi_1^{\mathsf{P}}$。对任意 $k\ge 1$ 归纳证明 $\Sigma_k^{\mathsf{P}}=\Pi_k^{\mathsf{P}}=\mathsf{NP}$：$k=1$ 为已知假设。设 $\Sigma_k^{\mathsf{P}}=\Pi_k^{\mathsf{P}}=\mathsf{NP}$，任取 $L\in\Sigma_{k+1}^{\mathsf{P}}$，存在多项式验证器 $V$ 使 $x\in L\iff \exists y_1\,[\,(x,y_1)\in L'\,]$, 其中 $L'\in\Pi_k^{\mathsf{P}}$。由归纳假设 $L'\in\mathsf{NP}$，故存在多项式验证器 $V'$ 使 $(x,y_1)\in L'\iff \exists z\,V'(x,y_1,z)=1$。合并量词得 $x\in L\iff \exists(y_1,z)\,V'(x,y_1,z)=1$，于是 $L\in\mathsf{NP}$。这说明 $\Sigma_{k+1}^{\mathsf{P}}\subseteq\mathsf{NP}$，取补得 $\Pi_{k+1}^{\mathsf{P}}\subseteq\mathsf{coNP}=\mathsf{NP}$，结合平凡包含 $\mathsf{NP}\subseteq\Sigma_{k+1}^{\mathsf{P}},\Pi_{k+1}^{\mathsf{P}}$ 归纳完成，故 $\mathsf{PH}=\bigcup_{k\ge 1}\Sigma_k^{\mathsf{P}}=\mathsf{NP}$。

若进一步假设 $\mathsf{P}=\mathsf{PSPACE}$，由包含链 $\mathsf{P}\subseteq\Sigma_k^{\mathsf{P}}\subseteq\mathsf{PH}\subseteq\mathsf{PSPACE}=\mathsf{P}$ 以及 $\mathsf{P}\subseteq\Pi_k^{\mathsf{P}}\subseteq\mathsf{PSPACE}=\mathsf{P}$，夹逼立得对一切 $k\ge 1$ 均有 $\Sigma_k^{\mathsf{P}}=\Pi_k^{\mathsf{P}}=\mathsf{P}$。

### 11.5

**(1) $k$-可着色性在 $\exists\mathrm{SO}$ 中**：在图词表 $\{E\}$ 上引入 $k$ 个一元关系 $C_1,\dots,C_k$ 代表颜色类，写出 $\exists\mathrm{SO}$ 语句

$$
\exists C_1\cdots\exists C_k\;\Bigl[\forall x\Bigl(\bigvee_{i=1}^k C_i(x)\Bigr)
  \land \forall x\forall y\Bigl(E(x,y)\to \bigwedge_{i=1}^k \neg(C_i(x)\land C_i(y))\Bigr)\Bigr],
$$

（允许顶点落入多个 $C_i$ 时任选其一仍保持相邻异色；若需严格划分再加 $\bigwedge_{i<j}\neg(C_i(x)\land C_j(x))$），精确刻画 $k$-可着色性。

**(2) 有限图连通性不可由 $\mathrm{FO}$ 定义**：首先指出为何一阶逻辑紧致性定理不能直接否定*有限图*上的 $\mathrm{FO}$ 可定义性。若在包含无限图的全体图类上反设 $\varphi_{\mathrm{conn}}$ 刻画连通性，则令 $\Gamma\coloneqq\{\varphi_{\mathrm{conn}}\}\cup\{\neg\delta_m(c,d):m\ge 0\}$（其中 $\delta_m(c,d)$ 表达 $c,d$ 间存在长 $m$ 的路径）确可由紧致性得到满足 $\varphi_{\mathrm{conn}}$ 的不连通模型 $\mathcal{M}$（如卷二第 1 章习题 1.2(2)）；但 $\mathcal{M}$ 可以是*无限*不连通图，这与“$\varphi_{\mathrm{conn}}$ 在*有限图*上成立当且仅当该有限图连通”毫无矛盾。

因此针对有限图类，必须改用有限模型论工具——Ehrenfeucht–Fraïssé（EF）博弈。反设存在量词秩为 $q_0$ 的 $\mathrm{FO}$ 句 $\varphi_{\mathrm{conn}}$ 在全体有限图上刻画连通性，取 $q\coloneqq\max(1,q_0)$ 与 $N\coloneqq 2^{q+1}$。构造两张均含 $2N=2^{q+2}$ 个顶点的有限图：连通单圈 $G\coloneqq C_{2N}$ 与不连通双圈 $H\coloneqq C_N\sqcup C_N$。为每条圈固定一个正向（顺时针），则对任意同一圈上满足图距 $\operatorname{dist}(u,v)<N/2$ 的两点，其有向最短位移 $\overrightarrow{\operatorname{dist}}(u,v)\in(-(N/2),N/2)$ 唯一确定。下面证明复制者在 $q$-轮博弈 $\mathrm{EF}_q(G,H)$ 中存在必胜策略。

令第 $r$ 轮（$0\le r\le q$）后的距离阈值为 $d_r\coloneqq 2^{q-r}$。复制者逐轮维护如下不变量 $\mathcal{I}(r)$：对已选出的 $r$ 对顶点 $(a_1,b_1),\dots,(a_r,b_r)\in V(G)\times V(H)$ 及任意 $1\le i,j\le r$，只要 $\operatorname{dist}_G(a_i,a_j)\le d_r$ 或 $\operatorname{dist}_H(b_i,b_j)\le d_r$，必有 $\operatorname{dist}_G(a_i,a_j)=\operatorname{dist}_H(b_i,b_j)$ 且有向位移 $\overrightarrow{\operatorname{dist}}_G(a_i,a_j)=\overrightarrow{\operatorname{dist}}_H(b_i,b_j)$；否则两者图距均严格大于 $d_r$。显然 $\mathcal{I}(0)$ 平凡成立。设第 $r-1$ 轮后 $\mathcal{I}(r-1)$ 成立（阈值 $d_{r-1}=2d_r$），在第 $r$ 轮（$1\le r\le q$）由对称性不妨设破坏者在 $G$ 中选点 $a_r$（若在 $H$ 中选 $b_r$，完全对称互换 $G,H$ 即可）：

- **情形 1（邻近已有棋子）**：存在某个 $i\in\{1,\dots,r-1\}$ 满足 $\operatorname{dist}_G(a_r,a_i)\le d_r$（此时必有 $r\ge 2$，故 $d_r\le 2^{q-2}$）。记 $s\coloneqq\overrightarrow{\operatorname{dist}}_G(a_i,a_r)\in[-d_r,d_r]$，复制者在 $H$ 中沿 $b_i$ 所在圈按有向位移 $s$ 走出唯一对应点 $b_r$。现检验任意 $j\in\{1,\dots,r-1\}$：若 $\operatorname{dist}_G(a_r,a_j)\le d_r$，由三角不等式得 $\operatorname{dist}_G(a_i,a_j)\le \operatorname{dist}_G(a_i,a_r)+\operatorname{dist}_G(a_r,a_j)\le 2d_r=d_{r-1}$，于是 $\mathcal{I}(r-1)$ 给出 $t\coloneqq\overrightarrow{\operatorname{dist}}_H(b_i,b_j)=\overrightarrow{\operatorname{dist}}_G(a_i,a_j)$ 且 $|t|\le 2d_r$。因 $|s|+|t|\le 3d_r$ 而圈长至少为 $N=2^{q+1}>2^q\ge 4d_r$，不可能沿圈另一侧回绕，故 $a_j$ 到 $a_r$ 与 $b_j$ 到 $b_r$ 的最短有向位移同为 $s-t$，满足 $|s-t|\le d_r$ 且 $\overrightarrow{\operatorname{dist}}_H(b_j,b_r)=\overrightarrow{\operatorname{dist}}_G(a_j,a_r)$。对称地，若 $\operatorname{dist}_H(b_r,b_j)\le d_r$，同理推出 $\operatorname{dist}_H(b_i,b_j)\le 2d_r=d_{r-1}$ 及 $\overrightarrow{\operatorname{dist}}_G(a_j,a_r)=s-t=\overrightarrow{\operatorname{dist}}_H(b_j,b_r)$。其余 $j$ 在两图中距新点均超过 $d_r$，故 $\mathcal{I}(r)$ 保持。
- **情形 2（远离全部已有棋子）**：对一切 $1\le i\le r-1$ 均有 $\operatorname{dist}_G(a_r,a_i)>d_r$。在 $H$ 中每个半径 $d_r$ 的闭球 $B_H(b_i,d_r)$ 恰含 $2d_r+1$ 个顶点，故所有禁区的总顶点数不超过 $(r-1)(2d_r+1)$。当 $r=1$ 时禁区为空；当 $2\le r\le q$ 时，利用 $r-1\le 2^{r-2}$ 与 $2d_r+1=2^{q-r+1}+1\le 3\cdot 2^{q-r}$，有

$$
(r-1)(2d_r+1) \le 2^{r-2}\cdot 3\cdot 2^{q-r} = 3\cdot 2^{q-2} < 2^{q+2} = |V(H)|.
$$

  因此复制者必能在 $V(H)\setminus\bigcup_{i=1}^{r-1} B_H(b_i,d_r)$ 中选出顶点 $b_r$，使 $\operatorname{dist}_H(b_r,b_i)>d_r$ 对一切 $i<r$ 成立，从而 $\mathcal{I}(r)$ 保持（在 $G$ 中对称选择 $a_r$ 时的计数上界完全相同）。

经 $q$ 轮后 $\mathcal{I}(q)$ 以阈值 $d_q=2^0=1$ 成立：对一切 $1\le i,j\le q$，既有 $a_i=a_j\iff b_i=b_j$（距离 $0$），又有 $E^G(a_i,a_j)\iff E^H(b_i,b_j)$（距离 $1$），即映射 $a_i\mapsto b_i$ 为部分同构。故复制者在 $\mathrm{EF}_q(G,H)$ 中必胜，由 Ehrenfeucht–Fraïssé 定理推出 $G\models\varphi_{\mathrm{conn}}\iff H\models\varphi_{\mathrm{conn}}$，与 $G$ 连通而 $H$ 不连通矛盾。从而有限图连通性不可由任何 $\mathrm{FO}$ 语句定义。

**(3) 连通性在无序 $\mathrm{FO}(\mathrm{LFP})$ 中**：定义二元可达关系 $R(x,y) \coloneqq [\mathrm{lfp}_{R,x,y}\,(x=y \lor E(x,y) \lor \exists z\,(R(x,z)\land E(z,y)))](x,y)$（$R$ 仅正出现），则连通性即 $\forall x\forall y\,R(x,y)$，完全无需内置线序。

### 11.6

自包含 Rust 2021 程序实现 Savitch 中点递归统计与 Immerman–Szelepcsényi 归纳计数核验如下：

```rust
use std::collections::VecDeque;

fn savitch_reach(
    adj: &[Vec<usize>], u: usize, v: usize, k: usize,
    calls: &mut usize,
) -> bool {
    *calls += 1;
    if k == 0 {
        return u == v || adj[u].contains(&v);
    }
    for w in 0..adj.len() {
        if savitch_reach(adj, u, w, k - 1, calls)
            && savitch_reach(adj, w, v, k - 1, calls)
        {
            return true;
        }
    }
    false
}

// 模拟 Immerman-Szelepcsenyi 归纳计数: 逐轮精确算 $c_i$
fn is_inductive_counts(
    adj: &[Vec<usize>], s: usize,
) -> (Vec<usize>, Vec<bool>) {
    let n = adj.len();
    let mut reach_i = vec![false; n];
    reach_i[s] = true;
    let mut counts = vec![1usize]; // $c_0 = 1$
    for _step in 1..n {
        let mut next_r = vec![false; n];
        let mut c_next = 0usize;
        for v in 0..n {
            // 对应子程: 扫遍全部 $c_i$ 个可达点检验 v 是否可达
            let mut seen = 0usize;
            let mut hit = false;
            for u in 0..n {
                if reach_i[u] {
                    seen += 1;
                    if u == v || adj[u].contains(&v) {
                        hit = true;
                    }
                }
            }
            assert_eq!(seen, *counts.last().unwrap());
            if hit {
                next_r[v] = true;
                c_next += 1;
            }
        }
        reach_i = next_r;
        counts.push(c_next);
    }
    (counts, reach_i)
}

fn bfs_reach(adj: &[Vec<usize>], s: usize) -> Vec<bool> {
    let mut vis = vec![false; adj.len()];
    let mut q = VecDeque::new();
    vis[s] = true;
    q.push_back(s);
    while let Some(u) = q.pop_front() {
        for &v in &adj[u] {
            if !vis[v] { vis[v] = true; q.push_back(v); }
        }
    }
    vis
}

fn main() {
    // 1. Savitch 中点法: 5 点有向链加回边 (4,1)
    let g_loop = vec![
        vec![1], vec![2], vec![3], vec![4], vec![1],
    ];
    let (mut c1, mut c2, mut c3) = (0, 0, 0);
    let r43_k1 = savitch_reach(&g_loop, 4, 3, 1, &mut c1);
    let r43_k2 = savitch_reach(&g_loop, 4, 3, 2, &mut c2);
    let r40_k3 = savitch_reach(&g_loop, 4, 0, 3, &mut c3);
    assert!(!r43_k1 && r43_k2 && !r40_k3);
    println!("Savitch 4->3 k=1: {}, calls={}", r43_k1, c1);
    println!("Savitch 4->3 k=2: {}, calls={}", r43_k2, c2);
    println!("Savitch 4->0 k=3: {}, calls={}", r40_k3, c3);

    // 2. Immerman-Szelepcsenyi 归纳计数: 双分量图
    let g_disc = vec![
        vec![1], vec![2], vec![3], vec![1], vec![5], vec![],
    ];
    let (counts, reach) = is_inductive_counts(&g_disc, 0);
    let bfs = bfs_reach(&g_disc, 0);
    assert_eq!(reach, bfs);
    assert!(!reach[5]);
    println!("IS counts c_0..c_5: {:?}", counts);
    println!("Certify 0 -/-> 5: unreach={}", !reach[5]);
}
```

**实际运行输出与解读**：

```text
Savitch 4->3 k=1: false, calls=8
Savitch 4->3 k=2: true, calls=19
Savitch 4->0 k=3: false, calls=374
IS counts c_0..c_5: [1, 2, 3, 4, 4, 4]
Certify 0 -/-> 5: unreach=true
```

加入回边 $(4,1)$ 后，路径 $4\to 1\to 2\to 3$ 恰长 $3$ 步，故 $k=1$（至多 $2$ 步）返回假而 $k=2$（至多 $4$ 步）返回真；顶点 $0$ 无入边，在 $k=3$ 时 Savitch 需穷举全部中点组合，调用数增至 $374$ 次（印证 $2^{O(s^2)}$ 时间与 $O(s^2)$ 空间的权衡）。在双分量图上，归纳计数精确给出 $[1,2,3,4,4,4]$ 并在核验全部 $c_5=4$ 个可达点后确证 $5$ 不可达，与 BFS 结果完全一致。程序显式保存每轮的可达点集以核对计数，定理中的对数空间算法则用非确定路径验证代替这个数组。

## 第 12 章\quad电路、通信、证明复杂度与细粒度/参数化硬度

### 12.1

利用第 10 章的不可判定停机语言 $\mathrm{HALT}_{\mathrm{TM}}$，在二进制编码 $\langle M,w\rangle$ 前加一位 $1$，将所得串解释为正整数 $n$ 的标准二进制表示，定义一元语言

$$
U_{\mathrm{HALT}} \coloneqq \bigl\{1^n : n\text{ 对应的 }\langle M,w\rangle\in\mathrm{HALT}_{\mathrm{TM}}\bigr\}.
$$

因为映射 $\langle M,w\rangle\mapsto 1^n$ 可计算（反之亦然），若 $U_{\mathrm{HALT}}$ 可判定则 $\mathrm{HALT}_{\mathrm{TM}}$ 可判定，故 $U_{\mathrm{HALT}}\notin\mathsf{R}$。

然而 $U_{\mathrm{HALT}}\in\mathsf{P}/\mathsf{poly}$。事实上*任何*一元语言 $U\subseteq\{1\}^*$ 都属于 $\mathsf{P}/\mathsf{poly}$：对每个输入长度 $n\ge 1$，若 $1^n\in U$，则令电路 $C_n$ 为二元与门组成的电路 $x_1\land x_2\land\cdots\land x_n$（仅在全 $1$ 串上输出 $1$，规模 $n-1$）；若 $1^n\notin U$，则令 $C_n$ 为恒输出 $0$ 的单门电路（规模 $1$）。因为非一致电路定义只要求每个长度 $n$ *存在*小电路 $C_n$，不要求存在统一算法由 $n$ 生成 $C_n$，于是电路族本身充当了无穷多不可计算建议位。反之，为证存在属于 $\mathsf{R}\setminus\mathsf{P}/\mathsf{poly}$ 的语言，仅凭一致时间层级定理无法直接导出非一致电路下界，但可借助定理 12.2 的 Shannon 计数下界构造显式可判定语言 $L_{\mathrm{hard}}$：对每个长度 $n<9$ 规定拒绝一切输入；对每个 $n\ge 9$，按字典序遍历全部 $2^{2^n}$ 张 $n$ 元布尔函数真值表，并逐一枚举规模不超过 $\lfloor 2^n/(4n)\rfloor$ 的全部二元扇入布尔电路以检验该真值表是否可被计算。由定理 12.2 必存在无法被上述小电路计算的函数，取字典序首个此类函数记作 $f_n^*$，并规定 $x\in L_{\mathrm{hard}}\iff f_{|x|}^*(x)=1$。该穷举过程对任意输入 $x$ 均在有限步内停机且仅耗 $O(2^{|x|})$ 工作空间，故 $L_{\mathrm{hard}}\in\mathsf{EXPSPACE}\subseteq\mathsf{R}$；另一方面，$L_{\mathrm{hard}}$ 在一切长度 $n\ge 9$ 上均需规模严格大于 $2^n/(4n)$ 的电路，从而 $L_{\mathrm{hard}}\notin\mathsf{P}/\mathsf{poly}$。由此 $\mathsf{R}$ 与 $\mathsf{P}/\mathsf{poly}$ 互不包含。

### 12.2

**归结可靠性**：设真值赋值 $\alpha$ 同时满足 $C\lor x$ 与 $D\lor\neg x$。反设 $\alpha$ 证伪 $C\lor D$，则 $\alpha(C)=0$ 且 $\alpha(D)=0$。于是为满足 $C\lor x$ 必有 $\alpha(x)=1$，为满足 $D\lor\neg x$ 必有 $\alpha(\neg x)=1$（即 $\alpha(x)=0$），矛盾。故 $\alpha$ 必满足 $C\lor D$。

**$\mathrm{PHP}_2^3$ 的 $10$ 步对称归结反驳**：初始子句包括三只鸽子的存在子句 $P_i=(p_{i,1}\lor p_{i,2})$（$i=1,2,3$）与两洞的互斥子句 $H_{i,j,k}=(\neg p_{i,k}\lor\neg p_{j,k})$（$1\le i<j\le 3,\ k\in\{1,2\}$）。对称消去两洞即在 $10$ 步内导出空子句 $\square$：

1. $P_1$ 与 $H_{1,2,1}$ 消 $p_{1,1}$ 得 $C_1=(p_{1,2}\lor\neg p_{2,1})$；$C_1$ 与 $P_2$ 消 $p_{2,1}$ 得 $C_2=(p_{1,2}\lor p_{2,2})$；
2. $C_2$ 与 $H_{1,3,2}$ 消 $p_{1,2}$ 得 $C_3=(p_{2,2}\lor\neg p_{3,2})$；$C_3$ 与 $H_{2,3,2}$ 消 $p_{2,2}$ 得 $C_4=(\neg p_{3,2})$；
3. $C_4$ 与 $P_3$ 消 $p_{3,2}$ 得单文字子句 $C_5=(p_{3,1})$；
4. 完全对称地，由 $P_1, H_{1,2,2}, P_2$ 两步归结得 $C_6=(p_{1,1}\lor\neg p_{2,2})$ 与 $C_7=(p_{1,1}\lor p_{2,1})$；
5. 再由 $C_7$ 依次与 $H_{1,3,1}, H_{2,3,1}$ 归结得 $C_8=(p_{2,1}\lor\neg p_{3,1})$ 与 $C_9=(\neg p_{3,1})$；
6. 最后第 $10$ 步将 $C_5=(p_{3,1})$ 与 $C_9=(\neg p_{3,1})$ 归结得空子句 $\square$。

### 12.3

考察对角集合 $D\coloneqq\{(x,x) : x\in\{0,1\}^n\}$（共 $2^n$ 对，均满足 $\mathrm{EQ}_n(x,x)=1$）。由引理 12.12，最优协议的每片 $1$-叶子对应单色矩形 $A_\ell\times B_\ell$。若某片 $1$-叶子同时包含两条不同的对角输入 $(x,x)$ 与 $(x',x')$（$x\neq x'$），则矩形闭包性迫使 $(x,x')\in A_\ell\times B_\ell$，于是协议对 $(x,x')$ 也输出 $1$，与 $\mathrm{EQ}_n(x,x')=0$ 矛盾。因此每片 $1$-叶子至多覆盖 $D$ 中的 $1$ 个元素，协议至少有 $2^n$ 片 $1$-叶子。当 $n\ge 1$ 时存在不等输入对 $(0^n, 10^{n-1})$，故至少还须有 $1$ 片 $0$-叶子。总叶数 $L\ge 2^n+1$，于是树深 $D(\mathrm{EQ}_n)\ge\lceil\log_2(2^n+1)\rceil = n+1$。

匹配上界的 $(n+1)$ 位协议：甲直接发送全部 $n$ 位输入 $x$，乙比较 $x=y$ 后回传 $1$ 位答案，双方共同获知输出。若放宽为仅需乙输出，乙收到 $x$ 后无需回传，总通信降至 $n$ 位；此时同一片叶子（对话历史 $x$）上乙可根据本地输入 $y$ 输出不同答案，不再要求叶子单色，故额外的 $0$-叶子计数不再适用。但不同的对角输入仍须到达不同叶子，否则 $(x,x)$ 与 $(x',x)$ 会在同一叶子给乙相同的输入，无法正确区分，故仍需至少 $n$ 位。

### 12.4

**Buss 核正确性与规模**：设 $S$ 为图 $G$ 大小不超过 $k$ 的任意顶点覆盖。若 $\deg(v)>k$ 且 $v\notin S$，则为覆盖与 $v$ 关联的全部 $\deg(v)$ 条边，$S$ 必须包含 $v$ 的全部邻居，推出 $|S|\ge\deg(v)\ge k+1$，矛盾。故 $v\in S$，删去 $v$ 及关联边并将预算减 $1$ 严格保持解存在性；孤立点不关联任何边，删去同样等价。每轮至少删去一个顶点，即使逐轮扫描整图，总时间也只需 $O(n(n+m))$。规约终止时若 $k\ge 0$ 且所有剩余点度 $\le k$，任意大小 $\le k$ 的覆盖至多覆盖 $k\cdot k=k^2$ 条边，故 $|E'|>k^2$ 必无解；若 $|E'|\le k^2$，由于无孤立点，每条边贡献至多 $2$ 个端点，必有 $|V'|\le 2|E'|\le 2k^2$，构成严格多项式核。

**补集归约破坏 $\mathsf{FPT}$**：在归约 $(G,k)\text{-IS}\mapsto (G,n-k)\text{-VC}$ 中，新参数 $k'\coloneqq n-k$ 随总顶点数 $n$ 线性增长。代入 $k'$-$\mathrm{VC}$ 的 $O(2^{k'}(n+m))$ 算法得到的时间为 $O(2^{n-k}(n+m))$，对固定 $k$ 仍是关于 $n$ 的指数时间，而非 $f(k)\cdot n^c$。参数化归约要求新参数满足 $k'\le g(k)$（仅依赖原参数 $k$ 而与 $n$ 无关）。

### 12.5

**深度 $2$ 计算 $\mathrm{PARITY}_n$ 的精确下界**：先设 $D = T_1\lor T_2\lor\cdots\lor T_m$ 是计算 $\mathrm{PARITY}_n$ 的任意 DNF，每个项 $T_j$ 是若干文字的合取。若某项 $T_j$ 同时包含某变元的互补文字 $x_i$ 与 $\neg x_i$，则 $T_j$ 恒假且不覆盖任何真值赋值，删去该项不改变 $D$ 所计算的函数。对其余可满足的合取项 $T_j$，设其至少缺失某个变元 $x_i$：因 $T_j$ 可满足，必存在使 $T_j$ 为真的赋值 $a\in\{0,1\}^n$；将 $a$ 的第 $i$ 位翻转得 $a'$，由于 $x_i$ 未在 $T_j$ 中出现，$a'$ 仍满足 $T_j$ 从而 $D(a)=D(a')=1$，但 $\mathrm{PARITY}_n(a)\neq\mathrm{PARITY}_n(a')$，矛盾。故每个可满足项 $T_j$ 均须包含全部 $n$ 个变元且不含互补文字，去重化简后宽度恰为 $n$，并恰好仅被唯一的真值赋值满足；而恒假项覆盖 $0$ 个赋值。由于 $\mathrm{PARITY}_n^{-1}(1)$ 恰有 $2^{n-1}$ 个输入，DNF 至少需 $2^{n-1}$ 个可满足项，总项数亦不少于 $2^{n-1}$。对计算 $\mathrm{PARITY}_n$ 的任意 CNF，取否定并经 De Morgan 律化为计算 $\neg\mathrm{PARITY}_n$ 的 DNF，其中恒真子句化为恒假合取项、非恒真子句化为可满足合取项，同理每个非恒真子句必包含全部 $n$ 个变元、化简去重后宽度恰为 $n$，且总子句数至少为 $2^{n-1}$。

**从判定电路到见证电路的自归约构造**：设 $C_m$ 为判定长度至多 $m$ 的 $\mathrm{SAT}$ 实例的布尔电路（规模 $p(m)$）。对含 $n$ 个待定变元 $v_1,\dots,v_n$ 的公式 $\phi(u,v)$，串联 $n$ 级电路块：第 $j$ 级接收前缀 $(v_1,\dots,v_{j-1})$，将当前已定比特与 $v_j=1$ 硬连线代入公式 $\phi(u,\cdot)$（用常数大小的布尔门替换固定文字），送入电路 $C_m$ 输出一位比特，直接作为 $v_j$ 的取值并传入后续各级。总电路规模为 $n\cdot(p(m)+O(|\phi|))=\operatorname{poly}(|\phi|)$；按 $j=1,\dots,n$ 归纳可知，只要 $\exists v\,\phi(u,v)=1$，每一步所选的 $v_j$ 均保持剩余子公式可满足，最终输出合法见证 $v$。

### 12.6

自包含 Python（NumPy）程序实现 Buss 核化 + $O(2^k)$ 顶点覆盖搜索树及 $\mathrm{3SAT}\to\mathrm{OV}$ 归约核验如下：

```python
import numpy as np

def buss_kernel(adj, k):
    g = {u: set(ns) for u, ns in adj.items()}
    forced = []
    changed = True
    while changed and k >= 0:
        changed = False
        for u in list(g.keys()):
            if len(g[u]) > k:
                forced.append(u)
                for w in list(g[u]):
                    g[w].remove(u)
                del g[u]
                k -= 1
                changed = True
                break
        for u in [v for v, ns in g.items() if not ns]:
            del g[u]
    m_edges = sum(len(ns) for ns in g.values()) // 2
    if k < 0 or m_edges > k * k:
        return None
    return g, k, forced

def vc_branch(g, k):
    edge = next(
        ((u, next(iter(ns))) for u, ns in g.items() if ns),
        None,
    )
    if edge is None:
        return []
    if k == 0:
        return None
    u, v = edge
    for pick in (u, v):
        g2 = {w: set(ns) for w, ns in g.items() if w != pick}
        for ns in g2.values():
            ns.discard(pick)
        res = vc_branch(g2, k - 1)
        if res is not None:
            return [pick] + res
    return None

def fpt_vc(adj, k):
    ker = buss_kernel(adj, k)
    if ker is None:
        return None
    g, k2, forced = ker
    rem = vc_branch(g, k2)
    return None if rem is None else forced + rem

def main():
    # 1. 12 顶点无向图: Buss 核化 + $2^k$ 分支 vs 暴力枚举
    n = 12
    edges = [
        (0,1),(0,2),(0,3),(0,4),(0,5),(0,6),
        (1,2),(2,3),(3,4),(4,5),(5,6),(6,7),
        (7,8),(8,9),(9,10),(10,11),(7,9),(8,10),(9,11),
    ]
    adj = {i: set() for i in range(n)}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    opt_fpt = next(k for k in range(n + 1) if fpt_vc(adj, k) is not None)
    ker5 = buss_kernel(adj, 5)
    assert ker5 is not None
    opt_brute = n
    for mask in range(1 << n):
        if all(((mask >> u) & 1) or ((mask >> v) & 1)
               for u, v in edges):
            opt_brute = min(opt_brute, mask.bit_count())
    assert opt_fpt == opt_brute
    print(f"VC opt (n=12): fpt={opt_fpt}, brute={opt_brute}")
    print(f"Buss k=5: forced={ker5[2]}, kerV={len(ker5[0])}")

    # 2. SETH -> OV 归约验证 (6 变元 3-CNF 拆两半 N=8)
    clauses = [
        ((0,1),(1,1),(3,0)), ((0,0),(2,1),(4,1)),
        ((1,0),(3,1),(5,1)), ((2,0),(4,0),(5,0)),
        ((0,1),(3,1),(4,0)), ((1,1),(2,0),(5,1)),
    ]
    m = len(clauses)
    a_mat = np.zeros((8, m), dtype=int)
    b_mat = np.zeros((8, m), dtype=int)
    for x in range(8):
        for j, cl in enumerate(clauses):
            sat_l = any(
                ((x >> v) & 1) == s for v, s in cl if v < 3
            )
            a_mat[x, j] = 0 if sat_l else 1
    for y in range(8):
        for j, cl in enumerate(clauses):
            sat_r = any(((y >> (v - 3)) & 1) == s
                        for v, s in cl if v >= 3)
            b_mat[y, j] = 0 if sat_r else 1
    ov_pairs = int(np.sum((a_mat @ b_mat.T) == 0))
    sat_cnt = 0
    for mask in range(64):
        sat = all(any(((mask >> v) & 1) == s for v, s in cl)
                  for cl in clauses)
        x, y = mask & 7, mask >> 3
        assert sat == (a_mat[x] @ b_mat[y] == 0)
        if sat:
            sat_cnt += 1
    assert ov_pairs == sat_cnt
    print(
        f"3SAT->OV (N=8, d={m}): "
        f"ov={ov_pairs}, sat={sat_cnt}"
    )

if __name__ == "__main__":
    main()
```

**实际运行输出与解读**：

```text
VC opt (n=12): fpt=7, brute=7
Buss k=5: forced=[0], kerV=11
3SAT->OV (N=8, d=6): ov=25, sat=25
```

在 $12$ 顶点图上，Buss 核化在 $k=5$ 时立即识别高次点 $0$（度 $6>5$）强制入解并缩减预算，而有界搜索树求出精确最小顶点覆盖大小 $7$，与全量 $2^{12}=4096$ 暴力核验完全一致；在 $6$ 变元 $3$-CNF 的中间相遇归约中，左右两半生成的 $8\times 6$ 布尔矩阵 $A,B$ 满足 $A B^\top$ 中零元素个数与全部满足赋值总数同为 $25$，直观印证定理 12.18 的等价性。

## 第 13 章\quad计数复杂度与代数复杂度

### 13.1

对 $n$ 阶全一阵 $J_n$，每个元素 $a_{ij}=1$，故每个置换 $\pi\in S_n$ 对应的乘积均为 $1$，从而

$$
\operatorname{perm}(J_n) = \sum_{\pi\in S_n} 1 = n!.
$$

对任意 $2\times 2$ 矩阵 $A=\left(\begin{smallmatrix}a_{11}&a_{12}\\a_{21}&a_{22}\end{smallmatrix}\right)$，直接展开得 $\operatorname{perm}(A)=a_{11}a_{22}+a_{12}a_{21}$ 与 $\det(A)=a_{11}a_{22}-a_{12}a_{21}$，相减即得

$$
\operatorname{perm}(A) - \det(A) = 2 a_{12} a_{21}.
$$

一般地，对任意 $n\times n$ 矩阵有 $\operatorname{perm}(A)-\det(A)=2\sum_{\mathrm{sgn}(\pi)=-1}\prod_{i=1}^n a_{i,\pi(i)}$。在特征 $2$ 域上 $2=0$（即 $-1=1$），所有奇置换符号与偶置换无异，故 $\operatorname{perm}(A)=\det(A)$，从而特征 $2$ 下的积和式可直接由多项式时间高斯消元求得。

### 13.2

设 $M=\mathrm{diag}(A,B)$，其中 $A\in R^{p\times p}, B\in R^{q\times q}$。对任意置换 $\pi\in S_{p+q}$，若存在 $i\le p$ 使 $\pi(i)>p$，则 $M_{i,\pi(i)}=0$，该项贡献为 $0$。因此所有非零项对应的置换必把 $\{1,\dots,p\}$ 映回自身、把 $\{p+1,\dots,p+q\}$ 映回自身，即 $\pi$ 唯一分解为独立配对 $(\sigma,\tau)\in S_p\times S_q$。于是

$$
\operatorname{perm}(M)
  = \sum_{\sigma\in S_p}\sum_{\tau\in S_q}
    \Bigl(\prod_{i=1}^p A_{i,\sigma(i)}\Bigr)
    \Bigl(\prod_{j=1}^q B_{j,\tau(j)}\Bigr)
  = \operatorname{perm}(A)\,\operatorname{perm}(B).
$$

交换两行或两列等价于在 $S_n$ 上左乘或右乘一个对换；由于求和遍及整个 $S_n$ 且积和式不含符号因子 $\mathrm{sgn}(\pi)$，重排求和指标后总和不变。

然而行倍加操作会破坏积和式。取 $A=I_2=\left(\begin{smallmatrix}1&0\\0&1\end{smallmatrix}\right)$，有 $\operatorname{perm}(I_2)=1$；将第 $2$ 行加到第 $1$ 行得 $A'=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$ 仍有 $\operatorname{perm}(A')=1$，但再将第 $1$ 行加到第 $2$ 行得 $A''=\left(\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\right)$，此时 $\operatorname{perm}(A'')=1\cdot 2+1\cdot 1=3\neq 1$。本质原因在于行列式关于行向量是*交错*多线性形式（两行相等必为零，故行倍加增加的附加项为零），而积和式关于行向量是*对称*多线性形式（两行相等通常非零），因此高斯消元完全失效。

### 13.3

对 Toda 多项式 $P(y)=3y^4+4y^3$：若 $y=2^k t$（$t\in{\mathbb{Z}}, k\ge 1$），则

$$
P(y) = y^3(3y+4) = 2^{3k} t^3(3\cdot 2^k t + 4) \equiv 0 \pmod{2^{2k}},
$$

因 $3k\ge 2k$。若 $y=-1+2^k t$，利用因式分解 $P(y)+1=(y+1)^2(3y^2-2y+1)$ 得

$$
P(y) + 1 = 2^{2k} t^2\bigl(3(-1+2^k t)^2 - 2(-1+2^k t) + 1\bigr) \equiv 0 \pmod{2^{2k}},
$$

故 $P(y)\equiv -1\pmod{2^{2k}}$。

欲找三次多项式 $Q(y)=ay^3+by^2+cy+d$ 满足同等倍增性质，需使 $0$ 是 $Q(y)$ 的二重根且 $-1$ 是 $Q(y)+1$ 的二重根，即 $Q(0)=Q'(0)=0$（得 $c=d=0$）以及 $Q(-1)=-1,\ Q'(-1)=0$。代入得 $-a+b=-1$ 与 $3a-2b=0$，解得 $a=-2, b=-3$，故

$$
Q(y) = -2y^3 - 3y^2.
$$

验证：$Q(y)=-y^2(2y+3)$ 显然被 $2^{2k}$ 整除（当 $2^k\mid y$）；且 $Q(y)+1=(y+1)^2(1-2y)$，故当 $y\equiv -1\pmod{2^k}$ 时 $Q(y)+1\equiv 0\pmod{2^{2k}}$。

之所以在定理 13.8 中不采用三次式 $Q(y)$ 而选用四次式 $P(y)=3y^4+4y^3$，是因为布尔公式的计数封闭运算 $\phi+\psi$ 与 $\phi\cdot\psi$ 仅能直接合成*非负整系数*多项式；$Q(y)$ 含有负系数，不能直接用公式并积构造（若在模 $2^{m+1}$ 下把负系数替换为正余数，则引入与 $m$ 相关的大常数倍系数，丧失常数因子规模控制），而 $P(y)$ 全部系数均为小正整数 $3,4$，迭代 $O(\log m)$ 轮后公式规模仍严格受控于 $\operatorname{poly}(n)$。

### 13.4

设自归约关系 $R$ 深度至多 $m=\operatorname{poly}(|x|)$，每步分为 $k=2$ 个子实例 $x_0,x_1$。先用精确计数预言机求 $Z=|W(x)|$；若 $Z=0$ 则报告无解。否则沿树从根向下走 $m$ 步：在节点 $u$ 处查询 $a\coloneqq|W(u_0)|$ 与 $b\coloneqq|W(u)|=|W(u_0)|+|W(u_1)|$，以精确概率 $a/b$ 进入 $u_0$，以概率 $1-a/b$ 进入 $u_1$。对任一叶解 $y\in W(x)$，沿其唯一路径 $u^{(0)},\dots,u^{(m)}$ 的总采样概率为望远镜乘积

$$
\prod_{t=0}^{m-1} \frac{|W(u^{(t+1)})|}{|W(u^{(t)})|}
  = \frac{|W(u^{(m)})|}{|W(u^{(0)})|} = \frac{1}{|W(x)|},
$$

即严格均匀分布。

为仅用公平独立随机比特精确模拟事件“以概率 $a/b$ 成功”（$0\le a\le b$，$b\ge 1$），令 $\ell\coloneqq\lceil\log_2 b\rceil$（使 $2^{\ell-1}<b\le 2^\ell$）。反复独立抽取 $\ell$ 个随机比特并读作整数 $r\in\{0,1,\dots,2^\ell-1\}$：若 $r\ge b$ 则拒绝重抽；若 $r<b$ 则接受并当且仅当 $r<a$ 时输出 $0$（否则输出 $1$）。条件于 $r<b$，$r$ 在 $\{0,\dots,b-1\}$ 上严格均匀，故输出 $0$ 的概率恰为 $a/b$。每次尝试的接受概率为 $b/2^\ell > 1/2$，故尝试次数服从期望 $<2$ 的几何分布。当 $b=1$ 时无需随机位，单步期望消耗随机比特 $\le 2\ell=O(\log(|W(x)|+1))=\operatorname{poly}(|x|)$，整体为期望多项式时间严格均匀采样器。

对公式 $\psi=(x\lor y)\land(\neg x\lor z)\land y$，满足赋值恰为 $(0,1,0),(0,1,1),(1,1,1)$ 共 $3$ 个：

- $x=0$ 分支计数 $a=2$，$x=1$ 分支计数 $1$，故以 $2/3$ 选 $x=0$（进而 $y=1$，再公平选 $z\in\{0,1\}$）和 $1/3$ 选 $x=1$（必取 $y=z=1$），三解概率皆为 $1/3$。
- 若改为在两可满足分支间各以 $1/2$ 均匀分支，则三解概率变为 $(1/4, 1/4, 1/2)$，违背均匀性。

### 13.5

*紧性构造*：对任意有限子集 $S\subseteq\mathbb{F}$ 与整数 $1\le d\le |S|$，任取 $S$ 中 $d$ 个互异元素 $s_1,\dots,s_d$，定义非零多项式

$$
P(x_1,\dots,x_n) \coloneqq \prod_{j=1}^{d} (x_1 - s_j).
$$

显然 $\deg(P)=d$，且 $P(r_1,\dots,r_n)=0 \iff r_1\in\{s_1,\dots,s_d\}$，其概率恰为 $d/|S|$，说明引理 13.15 的界不可一般性改进。

*个体次数 $<q$ 时的唯一性*：对变元数 $n$ 归纳。当 $n=1$ 时，$\deg(P)<q$ 的多项式在 $\mathbb{F}_q$ 上有 $q$ 个根只能是零多项式。设对 $n-1$ 成立；将 $P$ 写成 $P(x_1,\dots,x_n)=\sum_{j=0}^{q-1} P_j(x_1,\dots,x_{n-1})x_n^j$，其中每个 $P_j$ 在各变元上的单独次数皆 $<q$。对任意固定 $a=(a_1,\dots,a_{n-1})\in\mathbb{F}_q^{n-1}$，一元多项式 $P(a,x_n)$ 次数 $<q$ 却在 $\mathbb{F}_q$ 上恒为 $0$，故其全部系数必为零，即 $P_j(a)=0$ 对所有 $a\in\mathbb{F}_q^{n-1}$ 与所有 $0\le j\le q-1$ 成立。由归纳假设每个 $P_j$ 均为形式零多项式，从而 $P\equiv 0$。

### 13.6

利用模素数 $p$ 的高斯消元计算反对称 Tutte 矩阵行列式，并对 $12$ 变量 $8$ 子句的 DNF 公式实现定理 13.12 的并集规范采样，自包含 Python 验证代码如下：

```python
import random
from itertools import product

def det_mod(mat, p):
    n = len(mat)
    a = [[x % p for x in row] for row in mat]
    det = 1
    for i in range(n):
        piv = next((r for r in range(i, n) if a[r][i]), -1)
        if piv < 0:
            return 0
        if piv != i:
            a[i], a[piv] = a[piv], a[i]
            det = (-det) % p
        det = det * a[i][i] % p
        inv = pow(a[i][i], p - 2, p)
        for r in range(i + 1, n):
            if a[r][i]:
                f = a[r][i] * inv % p
                for c in range(i, n):
                    a[r][c] = (a[r][c] - f * a[i][c]) % p
    return det

def tutte_has_pm(n, edges, p, rng, trials=3):
    for _ in range(trials):
        t = [[0] * n for _ in range(n)]
        for u, v in edges:
            if u > v:
                u, v = v, u
            w = rng.randrange(p)
            t[u][v] = w
            t[v][u] = (-w) % p
        if det_mod(t, p) != 0:
            return True
    return False

def klm_dnf(n, clauses, samples, rng):
    weights = [1 << (n - len(c)) for c in clauses]
    total_u = sum(weights)
    hits = 0
    for _ in range(samples):
        r = rng.randrange(total_u)
        idx = 0
        while r >= weights[idx]:
            r -= weights[idx]
            idx += 1
        a = [rng.randrange(2) for _ in range(n)]
        for var, val in clauses[idx]:
            a[var] = val
        canonical = True
        for j in range(idx):
            if all(a[v] == val for v, val in clauses[j]):
                canonical = False
                break
        if canonical:
            hits += 1
    return total_u * hits / samples

rng = random.Random(2026)
# 1. Petersen 图(10 顶点 15 边, 存在完美匹配)与 K24(无完美匹配)
pet = [(i, (i + 1) % 5) for i in range(5)]
pet += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
pet += [(i, 5 + i) for i in range(5)]
k24 = [(u, v) for u in range(2) for v in range(2, 6)]
assert tutte_has_pm(10, pet, 1009, rng) is True
assert tutte_has_pm(6, k24, 1009, rng, trials=10) is False
# 2. K22 在 F5 上的精确漏检率
zero = sum(
    1 for a, b, c, d in product(range(5), repeat=4)
    if (a * d - b * c) % 5 == 0
)
assert zero == 145
print(f"Tutte PM: Petersen=True K24=False")
print(f"K22 over F5: zero={zero}/625 ({zero/625:.3f})")

# 3. 12 变量 8 子句 DNF 精确计数与 KLM 收敛实测
n_var = 12
clauses = [
    [(0, 1), (1, 1), (2, 0), (3, 1)],
    [(1, 0), (4, 1), (5, 1), (6, 0)],
    [(2, 1), (3, 1), (7, 0), (8, 1), (9, 1)],
    [(0, 0), (5, 0), (6, 1), (10, 1)],
    [(3, 0), (4, 0), (7, 1), (11, 1)],
    [(2, 1), (8, 0), (9, 0), (10, 0), (11, 0)],
    [(0, 1), (6, 1), (7, 1), (8, 1)],
    [(1, 1), (4, 1), (9, 0), (11, 0)],
]
exact = 0
for mask in range(1 << n_var):
    bits = [(mask >> i) & 1 for i in range(n_var)]
    sat = any(
        all(bits[v] == val for v, val in c) for c in clauses
    )
    if sat:
        exact += 1
print(f"DNF exact |Sat|={exact} / {1 << n_var}")
for ns in (200, 1000, 5000):
    est = klm_dnf(n_var, clauses, ns, random.Random(2026))
    err = abs(est - exact) / exact
    print(f"N={ns:4d}: est={est:7.1f} rel_err={err:.4f}")
```

**实际运行输出与解读**：

```text
Tutte PM: Petersen=True K24=False
K22 over F5: zero=145/625 (0.232)
DNF exact |Sat|=1596 / 4096
N= 200: est= 1612.8 rel_err=0.0105
N=1000: est= 1580.5 rel_err=0.0097
N=5000: est= 1585.9 rel_err=0.0063
```

在模 $p=1009$ 域上，Tutte 矩阵在 Petersen 图上检出了完美匹配，对失衡二分图 $K_{2,4}$ 的十次求值均为零；同时 $K_{2,2}$ 在 $\mathbb{F}_5$ 上的全量枚举精确重现了 $145/625=29/125=0.232$ 的漏检率。对于 $12$ 变量 $8$ 子句的 DNF 公式（精确满足赋值数 $1596$），KLM 算法在 $N=200, 1000, 5000$ 下的估计依次为 $1612.8, 1580.5, 1585.9$，三次相对误差依次为 $1.05\%,0.97\%,0.63\%$。由独立 Bernoulli 样本的方差公式，相对标准差为 $\sqrt{(1-\rho)/(N\rho)}$，单次实验的相对误差未必随 $N$ 单调下降。

## 第 14 章\quad随机复杂度、交互证明与 PCP 定理

### 14.1

(a) 由定理 14.11，和校验协议在 $m$ 轮、每变量次数至多 $d$、域大小 $|\mathbb{F}|$ 时的可靠性误差来自每轮至多 $d/|\mathbb{F}|$ 的坏挑战概率沿 $m$ 轮取并集界，即总上界为 $md/|\mathbb{F}|$。代入 $m=10, d=2, |\mathbb{F}|=1009$，得可靠性误差上界为

$$
\frac{10\times 2}{1009} = \frac{20}{1009} \approx 0.01982.
$$

若希望将可靠性误差压至 $10^{-6}$ 以下，只需在至少 $2\times 10^7$ 元的素域（或扩域）上运行，每轮通信量仅增至 $O(\log p)$ 比特。

(b) 对 $\mathsf{RP}$ 算法，当 $x\notin L$ 时单次运行接受概率严格为 $0$，故独立运行 $k=5$ 次后“至少一次接受”的假阳性概率仍严格为 $0$。当 $x\in L$ 时，单次拒绝概率至多 $\tfrac12$，由 $5$ 次运行的独立性，全部拒绝的假阴性概率至多

$$
\left(\frac{1}{2}\right)^5 = \frac{1}{32} = 0.03125.
$$

一般地，重复 $k$ 次可将单侧误差压至 $2^{-k}$；若改用 $\mathsf{BPP}$ 的双侧多数决，则需先承受常数阈值间隙代价（如命题 14.2(1) 的 $e^{-k/18}$）。

### 14.2

*方向一：$\mathsf{ZPP}\subseteq\mathsf{RP}\cap\mathsf{coRP}$*。设 $L\in\mathsf{ZPP}$ 由期望运行时间至多 $T(n)=\operatorname{poly}(n)$ 的零误差随机图灵机 $M$ 判定（或等价地，由多项式时间输出 $\{0,1,\bot\}$ 且 $\mathbb{P}[\bot]\le\tfrac12$ 的机器判定）。对期望时间版本，构造最坏时间至多 $2T(n)$ 的截断机器 $M_1$：模拟 $M(x)$ 最多 $2T(n)$ 步，若 $M$ 在时限内停机则沿用其输出，若超时则强行输出 $0$。由 Markov 不等式，$M(x)$ 运行时间超过 $2T(n)$ 的概率至多 $\frac{\mathbb{E}[\text{时间}]}{2T(n)}\le\tfrac12$。于是：若 $x\notin L$，$M$ 永不输出 $1$，故 $M_1$ 永不输出 $1$；若 $x\in L$，$M$ 以至少 $\tfrac12$ 的概率在时限内停机并输出 $1$，故 $M_1$ 证明 $L\in\mathsf{RP}$。同理将超时默认输出改为 $1$（即对 $\overline{L}$ 照搬）得 $L\in\mathsf{coRP}$。

*方向二：$\mathsf{RP}\cap\mathsf{coRP}\subseteq\mathsf{ZPP}$*。设 $M_{\mathrm{yes}}$ 为 $L$ 的 $\mathsf{RP}$ 算法（$x\in L$ 至少 $\tfrac12$ 接受，$x\notin L$ 永不接受），$M_{\mathrm{no}}$ 为 $\overline{L}$ 的 $\mathsf{RP}$ 算法（$x\notin L$ 至少 $\tfrac12$ 接受，$x\in L$ 永不接受）。构造零误差机器 $M$：每轮同时独立运行 $M_{\mathrm{yes}}(x)$ 与 $M_{\mathrm{no}}(x)$；若前者接受则确定输出 $1$，若后者接受则确定输出 $0$，若二者皆拒绝则进入下一轮（或在单轮定义中直接输出 $\bot$）。由单侧错误保证：

- 若 $x\in L$，则 $M_{\mathrm{no}}$ 永不接受，故一旦停机必由 $M_{\mathrm{yes}}$ 触发并输出正确值 $1$；单轮停机概率至少 $\tfrac12$；
- 若 $x\notin L$，则 $M_{\mathrm{yes}}$ 永不接受，故一旦停机必由 $M_{\mathrm{no}}$ 触发并输出正确值 $0$；单轮停机概率亦至少 $\tfrac12$。

由此停机轮数 $K$ 满足 $\mathbb{P}[K\ge t]\le 2^{-(t-1)}$，期望轮数 $\mathbb{E}[K]=\sum_{t=1}^\infty \mathbb{P}[K\ge t]\le 2$。单轮耗时为多项式 $p(|x|)$，故总期望运行时间至多 $2p(|x|)=\operatorname{poly}(|x|)$ 且绝对无误，从而 $L\in\mathsf{ZPP}$。

### 14.3

记 $g_1(X)\in\mathbb{F}_p[X]$ 为真实的第 $1$ 轮一元和多项式（满足 $g_1(0)+g_1(1)=H$），记偏差 $\Delta \coloneqq H' - H \neq 0$。若验证者忽略次数检验 $\deg(s_1)\le d$，作弊者可在 $\mathbb{F}_p$ 上通过 Lagrange 插值构造满足以下 $p$ 个点值条件的多项式 $s_1(X)$（次数至多 $p-1$）：

$$
s_1(0) = g_1(0) + \Delta,
  \quad
  s_1(1) = g_1(1),
  \quad
  s_1(a) = g_1(a)\ \ (\forall a\in\mathbb{F}_p\setminus\{0,1\}).
$$

利用有限域上的点值指示多项式可直接写出无须求解线性方程组的显式公式：由 Fermat 小定理，对一切 $a\in\mathbb{F}_p^\times$ 均有 $a^{p-1}=1$，从而 $\delta_0(X) \coloneqq 1 - X^{p-1}$ 满足 $\delta_0(0)=1$ 且在全部非零域元素处取 $0$。令

$$
s_1(X) \coloneqq g_1(X) + \Delta\,(1 - X^{p-1}).
$$

直接核验：

1. 在端点 $0,1$ 处，$s_1(0)+s_1(1) = (g_1(0)+\Delta) + g_1(1) = H + \Delta = H'$，可以通过验证者的首轮端点和检查；
2. 对全部 $p-1$ 个非零挑战点 $r\in\mathbb{F}_p^\times$（甚至包括 $r=1$），均有 $\delta_0(r)=0$，故 $s_1(r)=g_1(r)$。

于是自第 $2$ 轮起，作弊者面对的是一个*完全真实*的子和声明 $c_1=g_1(r_1)$，只需诚实执行后续所有轮次便必通过终轮核查。验证者仅在首轮恰巧抽中 $r_1=0$ 时才会察觉，接受假和的概率高达 $1-\frac{1}{p}$（若将偏差 $\Delta$ 拆分至 $0$ 与 $1$ 两点，例如加 $\Delta_0\delta_0(X)+\Delta_1\delta_1(X)$，则逃脱概率为 $1-\frac{2}{p}$）。因此，严格检验 $\deg(s_j)\le d\ll p$ 是保证差多项式 $s_j-g_j$ 根数不超过 $d$ 的关键条件。

### 14.4

考察奇校验线性方程 $x\oplus y\oplus z=1$（即 $x+y+z\equiv 1\pmod 2$），其在 $\{0,1\}^3$ 中的 $4$ 个*不满足*赋值恰为 Hamming 权为偶数的 $(0,0,0),(1,1,0),(1,0,1),(0,1,1)$。它们分别对应禁止子句：

$$
C_1=(x\lor y\lor z),\qquad C_2=(\neg x\lor\neg y\lor z),
$$

$$
C_3=(\neg x\lor y\lor\neg z),\qquad C_4=(x\lor\neg y\lor\neg z).
$$

若 $(x,y,z)$ 满足 $x\oplus y\oplus z=1$（Hamming 权为 $1$ 或 $3$），则它不等于上述任何禁止模式，故 $C_1,\dots,C_4$ 全部为真（满足率 $4/4$）；若 $(x,y,z)$ 违背方程（Hamming 权为 $0$ 或 $2$），则它精确命中 $4$ 个禁止模式中的唯一一个，使对应唯一一条子句为假、其余 $3$ 条为真（满足率 $3/4$）。例如：

- 取 $(1,0,0)$（满足方程）：$C_1=1, C_2=1, C_3=1, C_4=1$，全真；
- 取 $(0,0,0)$（违背方程）：$C_1=0$，而 $C_2=C_3=C_4=1$，恰 $3$ 真；
- 取 $(1,1,0)$（违背方程）：$C_2=0$，而 $C_1=C_3=C_4=1$，恰 $3$ 真。

因此每个方程的满足状态与 $4$ 条 3CNF 子句的满足数呈精确线性映射 $0\mapsto 3,\ 1\mapsto 4$。

若存在完美完备性的 $3$-比特线性 PCP，即 $\mathsf{NP}=\mathsf{PCP}_{1, 1/2+\varepsilon}[O(\log n),3]$ 且所有测试均为 $\mathbb{F}_2$ 上的线性方程 $\pi_{i_1}\oplus\pi_{i_2}\oplus\pi_{i_3}=b$，则对任意 $L\in\mathsf{NP}$ 与输入 $x$，遍历全部 $2^{O(\log n)}=\operatorname{poly}(n)$ 条随机串即可写出多项式规模的 $\mathbb{F}_2$ 线性方程组 $\mathcal{L}_x$：当 $x\in L$ 时，由完备性 $1$ 可知 $\mathcal{L}_x$ 存在满足全部方程的解；当 $x\notin L$ 时，由可靠性 $\le\tfrac12+\varepsilon<1$ 可知 $\mathcal{L}_x$ 无解。由于判定 $\mathbb{F}_2$ 线性方程组是否有解可用高斯消元在多项式时间内完成，这立即推出 $L\in\mathsf{P}$，即 $\mathsf{P}=\mathsf{NP}$。

### 14.5

(a) 固定随机串 $\omega\in\{0,1\}^{r(n)}$（共 $M=2^{r(n)}=O(n^c)=\operatorname{poly}(n)$ 条）。由于自适应验证者最多查询 $q$ 个二元位置，其查询过程展开为一棵深度至多 $q$ 的满二叉树：深度 $0$ 有 $1$ 个根查询位，深度 $1$ 至多 $2$ 个，…，深度 $q-1$ 至多 $2^{q-1}$ 个，因此该树中可能被触及的全部证明位置并集大小至多 $q'\le \sum_{i=0}^{q-1} 2^i = 2^q-1$（仍是常数）。将该并集去重后记为 $S_\omega$，对 $S_\omega$ 上全部 $2^{|S_\omega|}=O(1)$ 种局部赋值模拟 $V(\varphi;\omega)$ 的自适应运行，即得显式局部约束 $\Psi_\omega$，总归约耗时仍为 $\operatorname{poly}(n)$。

保留重复约束的重数至关重要：若两条不同随机串 $\omega_1\neq\omega_2$ 恰好导出相同的约束真值表，在验证者的均匀随机抽样下该约束实际占有 $2/M$ 的概率权；若合并去重，将会改变不同约束的相对权重，从而破坏“约束满足比例精确等于验证者接受概率”这一恒等关系。

(b) **FGLSS 冲突图构造**：设 $L\in\mathsf{PCP}_{1,s}[r(n), q]$，记 $M\coloneqq 2^{r(n)}=\operatorname{poly}(n)$。构造无向图 $G_x=(V,E)$：对每条随机串 $\omega\in\{0,1\}^{r(n)}$，沿 $V(x;\omega)$ 至多 $q$ 次自适应查询的决策树遍历全部*内部自洽*的接受路径——即若在运行过程中同一证明位置 $i$ 被多次查询，后续查询必须返回与首次一致的比特值，剔除一切自相矛盾的回答元组。每条这样的自洽接受路径对应一个去重后的局部赋值 $\tau:Q_{\omega,\tau}\to\{0,1\}$（$|Q_{\omega,\tau}|\le q$），为其建立顶点 $(\omega, \tau)$，故每条 $\omega$ 至多贡献 $2^q$ 个顶点，总顶点数 $|V|\le M\cdot 2^q=\operatorname{poly}(n)$。在两顶点 $(\omega_1, \tau_1)$ 与 $(\omega_2, \tau_2)$ 之间连冲突边，当且仅当：(1) $\omega_1=\omega_2$ 且 $\tau_1\neq \tau_2$；或 (2) 存在公共查询位置 $i\in Q_{\omega_1,\tau_1}\cap Q_{\omega_2,\tau_2}$ 使 $\tau_1(i)\neq\tau_2(i)$。

容易验证：任何静态证明 $\pi$ 在所有接受串 $\omega$ 上均诱导出唯一的自洽接受顶点 $(\omega, \tau_\omega^\pi)$，且两两在公共位置上皆取 $\pi_i$ 而无冲突边，从而形成大小为 $M\cdot \mathbb{P}_\omega[V^\pi(x;\omega)=1]$ 的独立集；反之，任意独立集 $I\subseteq V$ 由条件 (1) 在每条 $\omega$ 上至多含一点，由顶点自身的内部自洽性与条件 (2) 在全部被查询位置上取值互不冲突，故将其局部赋值取并并对其余未涉位置任意补零即得合法静态证明 $\pi$，其接受概率至少为 $|I|/M$。因此最大独立集大小精确满足 $\alpha(G_x) = M\cdot\max_\pi\mathbb{P}_\omega[V^\pi(x;\omega)=1]$：当 $x\in L$ 时 $\alpha(G_x)=M$，当 $x\notin L$ 时 $\alpha(G_x)\le sM$。由此，以优于 $s$ 的常数比率近似最大独立集已是 $\mathsf{NP}$-困难。进一步地，对 $G_x$ 取常数次字典序积，独立数与顶点数分别乘方，可将不可近似比放大为任意大的常数。但这种图幂保持 $\frac{\log(\text{gap})}{\log|V|}$ 不变而无法直接得出 $|V|^{1-\varepsilon}$ 不可近似性；要推进至 $|V|^{1-\varepsilon}$ 的紧不可近似性，需结合 Hå{}stad 的低自由比特长码 PCP 与 Zuckerman 去随机化。

### 14.6

在素域 $\mathbb{F}_{17}$ 上验证和校验的诚实转录与假声明伪造，同时直接模拟多层 $\forall$ 量词下线性化算子 $R_z$ 对多项式次数的抑制作用，自包含 Python 验证代码如下：

```python
P = 17

def g(x, y):
    return (x * y + x + 2 * y) % P

def g1(x):
    return (g(x, 0) + g(x, 1)) % P  # 3x + 2 mod 17

def fake_s1(x):
    return (g1(x) + x) % P  # 4x + 2 mod 17

# 1. 诚实和校验与假和 H'=8 伪造穷举
true_h = sum(g(x, y) for x in (0, 1) for y in (0, 1)) % P
assert true_h == 7
assert (g1(0) + g1(1)) % P == true_h
for r in range(P):
    assert g1(r) == (3 * r + 2) % P

assert (fake_s1(0) + fake_s1(1)) % P == 8
survive = [r for r in range(P) if fake_s1(r) == g1(r)]
assert survive == [0]
print(f"F_17 true_H={true_h}, fake_H=8 survive={survive}")
print(f"Cheat escape prob: {len(survive)}/{P}")

# 2. 降次算子 $R_z$ 抑制次数爆炸对比(k=1..5 层全称量词)
def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] = (out[i + j] + ca * cb) % P
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out

def poly_eval(a, z):
    acc = 0
    for c in reversed(a):
        acc = (acc * z + c) % P
    return acc

def linearize_z(a):
    v0, v1 = poly_eval(a, 0), poly_eval(a, 1)
    return [v0, (v1 - v0) % P]

raw_p, lin_p = [0, 1], [0, 1]  # 初始多项式 z
degs_raw, degs_lin = [], []
for k in range(1, 6):
    # 每层 forall x: f(0,z)*f(1,z) 使 z 次数翻倍
    raw_p = poly_mul(raw_p, raw_p)
    lin_p = linearize_z(poly_mul(lin_p, lin_p))
    degs_raw.append(len(raw_p) - 1)
    degs_lin.append(len(lin_p) - 1)

# 验证 $z^2$ 与 $R_z(z^2)=z$ 在 $\{0,1\}$ 一致而在非布尔点相异
agree = [z for z in range(P) if (z * z) % P == z]
assert agree == [0, 1]
print(f"Deg without R_z (k=1..5): {degs_raw}")
print(f"Deg with    R_z (k=1..5): {degs_lin}")
print(f"z^2 == R_z(z^2) in F_17 only on: {agree}")
```

**实际运行输出与解读**：

```text
F_17 true_H=7, fake_H=8 survive=[0]
Cheat escape prob: 1/17
Deg without R_z (k=1..5): [2, 4, 8, 16, 32]
Deg with    R_z (k=1..5): [1, 1, 1, 1, 1]
z^2 == R_z(z^2) in F_17 only on: [0, 1]
```

对 $g(x,y)=xy+x+2y\pmod{17}$，真实首轮多项式为 $g_1(x)=3x+2$、总和为 $7$；将声明篡改为 $8$ 并发送 $\tilde{s}_1(x)=4x+2$ 时，虽通过端点和检查 $\tilde{s}_1(0)+\tilde{s}_1(1)=2+6=8$，但差多项式 $\tilde{s}_1(x)-g_1(x)=x$ 仅在唯一根 $r=0$ 处消失，精确达到 $1/17$ 的理论界。同时，嵌套 $5$ 层全称量词在不加线性化时使次数呈 $2,4,8,16,32$ 指数增长，而每步施加 $R_z$ 后次数恒稳于 $1$（中间乘积最高 $2$），且 $z^2$ 与 $R_z(z^2)=z$ 在 $\mathbb{F}_{17}$ 中确仅于 $\{0,1\}$ 上相等。

## 第 15 章\quad量子计算、量子信息论与量子纠错

### 15.1

令 $P\coloneqq\ket{s}\bra{s}$。由于 $\ket{s}$ 为单位向量（$\braket{s}{s}=1$），$P$ 满足 $P^\dagger=P$ 与幂等性 $P^2=\ket{s}\braket{s}{s}\bra{s}=P$。由此直接验证 $D=2P-I$ 的 Hermitian 性与自逆酉性：

$$
D^\dagger = 2P^\dagger - I = 2P - I = D,
$$

$$
D^2 = (2P-I)^2 = 4P^2 - 4P + I = 4P - 4P + I = I,
$$

故 $D^\dagger D = D^2 = I$，即 $D$ 是自逆酉算子。

对 $N=4, M=1$，旋转基准角满足 $\sin\theta=\frac{1}{\sqrt{4}}=\frac{1}{2}$，故 $\theta=\frac{\pi}{6}$。由定理 15.13 公式 (15.5)：

- $k=1$ 时：$(2\cdot 1+1)\theta = 3\cdot\frac{\pi}{6} = \frac{\pi}{2}$，命中概率 $p_1 = \sin^2(\pi/2) = 1$（单次查询即可确定性找出目标）；
- $k=2$ 时：$(2\cdot 2+1)\theta = 5\cdot\frac{\pi}{6}$，命中概率 $p_2 = \sin^2(5\pi/6) = \frac{1}{4}$。

这是因为 $k=1$ 时态矢量已经精确转至目标轴 $\ket{w}$，继续执行第二次迭代将再逆时针旋转 $2\theta=\pi/3$，越过目标轴转入第二象限（距目标轴偏离 $\pi/3$），导致概率回落至 $\cos^2(\pi/3)=1/4$。

### 15.2

纯态 $\ket{\psi_p}=\sqrt{p}\ket{00}+\sqrt{1-p}\ket{11}$ 的联合密度矩阵为

$$
\rho_{AB}
  = p\ket{00}\bra{00} + \sqrt{p(1-p)}\bigl(\ket{00}\bra{11}+\ket{11}\bra{00}\bigr)
    + (1-p)\ket{11}\bra{11}.
$$

对子系统 $B$ 取偏迹（在 $\{\ket{0}_B,\ket{1}_B\}$ 上求和 $\sum_{b\in\{0,1\}}(I_A\otimes\bra{b}_B)\rho_{AB}(I_A\otimes\ket{b}_B)$），交叉项因 $\braket{0}{1}=0$ 全部消去，得约化密度矩阵

$$
\rho_A = p\ket{0}\bra{0} + (1-p)\ket{1}\bra{1} = \begin{pmatrix} p & 0 \\ 0 & 1-p \end{pmatrix}.
$$

其两个特征值为 $p$ 与 $1-p$，故 von Neumann 熵恰等于二元 Shannon 熵：

$$
S(\rho_A) = h_2(p) \coloneqq -p\log_2 p - (1-p)\log_2(1-p).
$$

当 $p=0$ 或 $p=1$ 时，$\ket{\psi_p}$ 为直积态 $\ket{11}$ 或 $\ket{00}$，$\rho_A$ 为纯态且 $S(\rho_A)=0$；当 $p=\tfrac12$ 时，$\ket{\psi_{1/2}}=\ket{\Phi^+}$ 为最大纠缠 Bell 态，$\rho_A=\tfrac12 I_2$，此时 $S(\rho_A)=-\tfrac12\log_2\tfrac12-\tfrac12\log_2\tfrac12=1$ 比特，达到单量子比特熵的绝对极大值。

### 15.3

在 Hadamard 基 $\ket{\pm}=\frac{1}{\sqrt{2}}(\ket{0}\pm\ket{1})$ 下，$X\ket{\pm}=\pm\ket{\pm}$ 而 $Z\ket{\pm}=\ket{\mp}$。因此对逻辑态 $\ket{\psi_L}=\alpha\ket{+++}+\beta\ket{---}$，两个生成元 $X_1 X_2$ 与 $X_2 X_3$ 均以特征值 $+1$ 固定 $\ket{\psi_L}$。当第 $j\in\{1,2,3\}$ 位发生单比特相位翻转 $Z_j$ 时，利用 $Z_j X_j = -X_j Z_j$ 读出症状对 $(X_1 X_2, X_2 X_3)$：

- 无错：$(+1,+1)$；  $Z_1$ 错误：$(-1,+1)$；
- $Z_2$ 错误：$(-1,-1)$；  $Z_3$ 错误：$(+1,-1)$。

四种情形症状两两互异且测量过程不区分 $\ket{+++}$ 与 $\ket{---}$，施加对应 $Z_j$ 即无损修复。

将相位翻转码（外码）的每个比特再分别用 $3$ 比特翻转码（内码，$\ket{\pm}\mapsto\frac{1}{\sqrt{2}}(\ket{000}\pm\ket{111})$）编码，即得 Shor $[[9,1,3]]$ 码：

$$
\ket{0_L} = \frac{(\ket{000}+\ket{111})^{\otimes 3}}{2\sqrt{2}},
  \qquad
  \ket{1_L} = \frac{(\ket{000}-\ket{111})^{\otimes 3}}{2\sqrt{2}}.
$$

其 $r=8$ 个独立稳定子生成元由 $6$ 个块内 $Z$-奇偶校验与 $2$ 个块间 $X$-相位校验组成：

$$
\begin{aligned}
g_1 &= Z_1 Z_2,\quad g_2 = Z_2 Z_3,\quad g_3 = Z_4 Z_5,\quad g_4 = Z_5 Z_6, \\
  g_5 &= Z_7 Z_8,\quad g_6 = Z_8 Z_9,\quad g_7 = X_1 X_2 X_3 X_4 X_5 X_6,\quad g_8 = X_4 X_5 X_6 X_7 X_8 X_9.
\end{aligned}
$$

验证对易性：同类（全 $Z$ 或全 $X$）显然对易；任意 $g_a$（$1\le a\le 6$）与 $g_7, g_8$ 的重合比特数必为 $0$ 或 $2$（因每块恰含 $3$ 位，块内两位 $Z$ 要么全落入某 $6$-位 $X$ 块内重合 $2$ 次，要么完全不相交），偶数次反对易相抵，故全体 $8$ 个生成元两两对易，码空间维数 $2^{9-8}=2$。

### 15.4

令 $\alpha \coloneqq y/Q$，假设既约分数 $s/r$（$r\ge 1, \gcd(s,r)=1$）满足 $|\alpha - s/r| < \frac{1}{2r^2}$。设 $p_k/q_k$ 是 $\alpha$ 的连分数展开中满足 $q_k \le r < q_{k+1}$ 的渐近分数（若 $\alpha$ 为有限连分数最后一项 $p_m/q_m=\alpha$ 且 $q_m\le r$，只需检验 $s/r=p_m/q_m$）。反设 $s/r \neq p_k/q_k$，则整数 $|s q_k - r p_k| \ge 1$，从而

$$
\frac{1}{r q_k} \le \left|\frac{s}{r} - \frac{p_k}{q_k}\right|.
$$

由连分数的基本最佳逼近性质（交替夹逼性），$\alpha$ 位于 $p_k/q_k$ 与 $p_{k+1}/q_{k+1}$ 之间，且对任意分母 $<q_{k+1}$ 的分数均有 $|q_k\alpha - p_k| \le |r\alpha - s|$（因 $r < q_{k+1}$）。于是

$$
\frac{1}{r q_k}
  \le \left|\frac{s}{r} - \alpha\right| + \left|\alpha - \frac{p_k}{q_k}\right|
  \le \left|\frac{s}{r} - \alpha\right| + \frac{|r\alpha - s|}{q_k}
  = \left(\frac{1}{r} + \frac{1}{q_k}\right)|r\alpha - s|.
$$

整理得 $|r\alpha - s| \ge \frac{1}{r + q_k} \ge \frac{1}{2r}$（因 $q_k\le r$），即 $|\alpha - s/r| \ge \frac{1}{2r^2}$，与前提 $|\alpha - s/r| < \frac{1}{2r^2}$ 矛盾。故必有 $s/r = p_k/q_k$。

当随机抽得 $s=2$ 而真阶 $r=6$ 时，$\gcd(s,r)=2>1$，连分数仅能还原既约分数 $2/6=1/3$，读出的候选分母 $r'=3$ 只是真阶 $6$ 的真因子（验证 $a^3\not\equiv 1\pmod N$ 即可察觉）。独立运行相位估计两次获得既约分母 $r_1=r/\gcd(s_1,r)$ 与 $r_2=r/\gcd(s_2,r)$ 并取最小公倍数 $\mathrm{lcm}(r_1,r_2)$：对任一素数 $p\mid r$，两独立均匀数 $s_1,s_2\in\{0,\dots,r-1\}$ 同被 $p$ 整除的概率恰为 $1/p^2$ 且跨不同素因子相互独立，故 $\mathrm{lcm}(r_1,r_2)=r$（等价于 $\gcd(s_1,s_2,r)=1$）的概率为 $\prod_{p\mid r}(1-p^{-2}) > \prod_p(1-p^{-2})=6/\pi^2\approx 0.608$，常数次重复即可高概率确定真阶 $r$。

### 15.5

设 $\mathcal{C}\subseteq({\mathbb{C}}^2)^{\otimes n}$ 为非退化 $[[n,k,2t+1]]$ 量子纠错码，其码空间维数为 $\dim\mathcal{C}=2^k$。任取作用在至多 $t$ 个物理量子比特上的非平凡 Pauli 误差算子 $E$（权重 $0\le j\le t$）：

- 从 $n$ 个量子比特中选出出错的 $j$ 个位置有 $\binom{n}{j}$ 种选法；
- 在每个出错位置上可独立选择 $X, Y, Z$ 三种非单位 Pauli 算子之一，共 $3^j$ 种。

因此权重不超过 $t$ 的全部独立 Pauli 误差（含恒等算子 $j=0$）总数为 $\sum_{j=0}^t 3^j\binom{n}{j}$。

由于该码是非退化纠错码，由定理 15.19 的 Knill–Laflamme 条件 (15.6)（且 $c_{ab}=\delta_{ab}$），任意两个不同误差 $E_a\neq E_b$ 将 $2^k$ 维码空间 $\mathcal{C}$ 等距映为全空间 $({\mathbb{C}}^2)^{\otimes n}$ 中两个*两两正交*的 $2^k$ 维子空间 $E_a(\mathcal{C})\perp E_b(\mathcal{C})$。全部正交子空间维数之和不能超过总空间维数 $2^n$：

$$
\Bigl(\sum_{j=0}^{t} 3^j \binom{n}{j}\Bigr)\cdot 2^k \le 2^n,
$$

两端同除以 $2^k$ 即得量子 Hamming 界 $\sum_{j=0}^t 3^j\binom{n}{j}\le 2^{n-k}$。

代入 $k=1$、$t=1$（纠正任意单比特误差），非退化量子 Hamming 界化为 $1 + 3n \le 2^{n-1}$。逐一检验：

- $n=4$：$1+3\cdot 4=13 > 8=2^3$，不满足；
- $n=5$：$1+3\cdot 5=16 = 2^4$，恰好取等。

这证明了任何*非退化* $[[n,1,3]]$ 码均须满足 $n\ge 5$，而 $[[5,1,3]]$ 码恰好填满全部 $16$ 个症状子空间，是最小的完美量子纠错码。

由于非退化 Hamming 计数无法直接排除退化码，为确立任意 $[[n,1,3]]$ 量子纠错码的绝对下界 $n\ge 5$，须借助定理 15.19 与定理 15.18（亦即量子 Singleton 界 $n-k\ge 4t$ 在 $k=t=1$ 时的论证）。首先，任意能纠正单比特未知错误的码 $\mathcal{C}$ 均能纠正任意 $2$ 个已知位置的擦除错误：设已知擦除位置集 $A\subseteq[n]$ 满足 $|A|\le 2$，对支集含于 $A$ 的任意两个 Pauli 算子 $E_a, E_b$，可将乘积拆为 $E_a^\dagger E_b = F_1^\dagger F_2$，使 $F_1, F_2$ 权重各不超过 $1$；由单比特纠错的 Knill–Laflamme 条件 (15.6) 立得 $P_{\mathcal{C}} E_a^\dagger E_b P_{\mathcal{C}} = P_{\mathcal{C}} F_1^\dagger F_2 P_{\mathcal{C}} = c_{ab} P_{\mathcal{C}}$，故存在仅作用于补集 $[n]\setminus A$ 的 CPTP 修复信道可无损恢复任意逻辑态。现反设存在 $n\le 4$ 的 $[[n,1,3]]$ 码（无论退化与否），将 $n$ 个物理比特划分为互不相交且大小均不超过 $2$ 的两部分 $A$ 与 $B$。因 $|B|\le 2$，存在仅作用于 $A$ 的修复信道 $\mathcal{R}_A$ 可从 $A$ 还原编码逻辑态 $\ket{\psi}$；对称地，因 $|A|\le 2$，亦存在仅作用于 $B$ 的修复信道 $\mathcal{R}_B$ 可从 $B$ 还原 $\ket{\psi}$。对编码纯态 $\ket{\psi_L}_{AB}$ 并行施加二者的 Stinespring 扩张等距算子 $V_A\otimes V_B$，所得联合纯态在输出寄存器 $A'$ 与 $B'$ 上的约化态皆为纯态 $\ket{\psi}\bra{\psi}$，从而必分解为直积态 $\ket{\psi}_{A'}\otimes\ket{\psi}_{B'}\otimes\ket{e_\psi}_E$。这实现了对任意未知单比特纯态 $\ket{\psi}\in{\mathbb{C}}^2$ 的克隆，与定理 15.18 矛盾。因此无论是否退化，物理量子比特数的绝对下界均为 $n\ge 5$。

### 15.6

用 NumPy 穷举全部 $16$ 种经典 CHSH 策略并计算含噪 Werner 态的量子胜率曲线，随后在 $4$ 维空间模拟 $M=2$ 目标的 Grover 迭代，自包含代码如下：

```python
from itertools import product
import math
import numpy as np

# 1. CHSH 经典最优解 vs 含噪 Werner 态量子胜率
pairs = list(product((0, 1), repeat=2))
def cls_win(rule):
    return sum((rule[x] ^ rule[2 + y]) == (x * y)
               for x, y in pairs) / 4.0

best_cls = max(cls_win(r) for r in product((0, 1), repeat=4))
assert best_cls == 0.75

s2 = math.sqrt(2.0)
X = np.array([[0, 1], [1, 0]], dtype=float)
Z = np.array([[1, 0], [0, -1]], dtype=float)
A = [Z, X]
B = [(Z + X) / s2, (Z - X) / s2]
phi_p = np.array([1, 0, 0, 1], dtype=float) / s2

def werner_win(v):
    rho = v * np.outer(phi_p, phi_p) + (1 - v) * np.eye(4) / 4
    acc = 0.0
    for x, y in pairs:
        e_xy = float(np.trace(rho @ np.kron(A[x], B[y])))
        acc += 0.5 * (1.0 + ((-1) ** (x * y)) * e_xy)
    return acc / 4.0

print(f"CHSH classical max = {best_cls:.4f}")
for v in (0.0, 0.7, 1.0 / s2, 0.8, 1.0):
    w = werner_win(v)
    assert abs(w - 0.5 * (1.0 + v / s2)) < 1e-12
    print(f"Werner v={v:.4f} -> win={w:.4f}")
assert werner_win(0.7) < 0.75 < werner_win(0.8)

# 2. Grover N=4 双目标 M=2 一次迭代几何退化验证
amp = np.full(4, 0.5)
amp[:2] *= -1.0  # 翻转目标 0, 1 相位
amp = 2.0 * np.mean(amp) - amp
p_hit = float(np.sum(amp[:2] ** 2))
assert abs(p_hit - 0.5) < 1e-12
print("Grover M=2 k=1:", np.round(amp, 2).tolist(),
      f"p={p_hit:.2f}")
```

**实际运行输出与解读**：

```text
CHSH classical max = 0.7500
Werner v=0.0000 -> win=0.5000
Werner v=0.7000 -> win=0.7475
Werner v=0.7071 -> win=0.7500
Werner v=0.8000 -> win=0.7828
Werner v=1.0000 -> win=0.8536
Grover M=2 k=1: [0.5, 0.5, -0.5, -0.5] p=0.50
```

实验精确重现了 Werner 态在 $v=1/\sqrt{2}\approx 0.7071$ 处跨越经典 CHSH 胜率上界 $0.7500$ 的临界相变（$v=0.7$ 时为 $0.7475$ 落败，$v=0.8$ 时达 $0.7828$ 胜出，$v=1$ 达到 Tsirelson 界 $0.8536$）。对于 $N=4, M=2$ 的双目标 Grover 搜索，基准角 $\theta=\arcsin\sqrt{2/4}=\pi/4$：首次相位翻转使四个振幅变为 $(-0.5,-0.5,0.5,0.5)$，其均值恰为 $0$，因此扩散反射仅将整体取负为 $(0.5,0.5,-0.5,-0.5)$；几何上初角 $\theta=\pi/4$ 经旋转 $2\theta=\pi/2$ 落至 $3\pi/4$：此时输出态 $G\ket{s}=(0.5,0.5,-0.5,-0.5)$ 与初态 $\ket{s}$ 严格正交（内积 $\braket{s}{G\ket{s}}=0$），目标与非目标分量间的相对相位发生了反转，因此量子态与相位均非不动点，保持不变的仅是命中概率 $p_k=\sin^2((2k+1)\pi/4)\equiv\frac12$。这直接揭示了当标记目标恰占一半时，标准 Grover 迭代无法实现振幅放大。

## 第 16 章\quadCooley–Tukey FFT 与有限域原根 NTT

### 16.1

在 $\mathbb{F}_{17}^\times$（阶 $16$）中计算 $2$ 的幂次：$2^1=2,\ 2^2=4,\ 2^4=16\equiv -1\pmod{17}$，进而 $2^8\equiv (-1)^2=1\pmod{17}$。因 $8$ 的真因子仅为 $1,2,4$ 且对应幂次皆不为 $1$，故 $\operatorname{ord}_{17}(2)=8$。于是 $\omega=2^2=4$ 满足 $\omega^2=16\equiv -1\neq 1$ 而 $\omega^4=1$，阶恰为 $4$。

对向量 $a=(1,2,0,3)$ 按 $\widehat{a}_k=\sum_{j=0}^3 a_j 4^{jk}\bmod 17$（注意 $4^0=1,\ 4^1=4,\ 4^2=16\equiv -1,\ 4^3=13$）逐项求值：

$$
\begin{aligned}
\widehat{a}_0 &= 1+2+0+3 = 6, \\
  \widehat{a}_1 &= 1+2\cdot 4+3\cdot 13 = 48 \equiv 14 \pmod{17}, \\
  \widehat{a}_2 &= 1+2(-1)+3(-1) = -4 \equiv 13 \pmod{17}, \\
  \widehat{a}_3 &= 1+2\cdot 13+3\cdot 4 = 39 \equiv 5 \pmod{17}.
\end{aligned}
$$

反演取 $\omega^{-1}=13$、$4^{-1}=13\pmod{17}$，计算 $a_j = 13\sum_{k=0}^3 \widehat{a}_k 13^{jk}\bmod 17$：例如 $j=0$ 时 $13(6+14+13+5)=13\cdot 38\equiv 13\cdot 4=52\equiv 1$；$j=1$ 时 $13(6+14\cdot 13-13+5\cdot 4)=13\cdot 195\equiv 13\cdot 8=104\equiv 2$；$j=2$ 时 $13(6-14+13-5)=0$；$j=3$ 时 $13(6+14\cdot 4-13+5\cdot 13)=13\cdot 114\equiv 13\cdot 12=156\equiv 3$，精确还原 $(1,2,0,3)$。

一个 $5$ 次多项式（含 $6$ 个系数）与一个 $6$ 次多项式（含 $7$ 个系数）的普通乘积次数为 $5+6=11$，共有 $12$ 个系数，故无混叠补零长度至少为 $\ge 12$ 的最小 $2$ 的幂，即 $n=16$。

### 16.2

反例构造：取单模数 $M=17$，已知真实带符号系数界 $B=9$（此时 $2B=18 > 17=M$）。因为 $9\equiv -8\pmod{17}$，余数 $u=9$ 无法区分真实值究竟是 $+9$ 还是 $-8$；若强行按居中规则映射到 $(-8.5, 8.5]$，将把真实的 $+9$ 错还原为 $-8$。

Garner 公式验证：设 $u = r_1 + p_1 k$，其中 $k \coloneqq (r_2 - r_1)p_1^{-1}\bmod p_2 \in \{0,1,\dots,p_2-1\}$（$p_1^{-1}$ 为 $p_1$ 模 $p_2$ 的逆元，因 $\gcd(p_1,p_2)=1$ 而存在），且 $r_1\in\{0,\dots,p_1-1\}$。首先估计范围：

$$
0 \le u = r_1 + p_1 k \le (p_1-1) + p_1(p_2-1) = p_1 p_2 - 1,
$$

故 $u$ 自动落在标准区间 $[0, M-1]$ 内，无需对 $M=p_1 p_2$ 取模。其次验证同余：$u \equiv r_1 + 0 = r_1\pmod{p_1}$；模 $p_2$ 时 $u \equiv r_1 + p_1(r_2 - r_1)p_1^{-1} \equiv r_1 + (r_2 - r_1) = r_2\pmod{p_2}$。由 CRT 唯一性，$u$ 必是所求唯一解。

### 16.3

在 $\mathbb{F}_7^\times$ 中：$3^1=3,\ 3^2=2,\ 3^3=6\equiv -1,\ 3^6\equiv 1\pmod 7$，故 $\zeta=3$ 的阶恰为 $6$，$\omega=\zeta^2=2$ 的阶恰为 $3$。按命题 16.4 准备 $\zeta^{j^2}\bmod 7$（$j=0,1,2$）：$\zeta^0=1,\ \zeta^1=3,\ \zeta^4\equiv 4\pmod 7$；以及 $\zeta^{-d^2}\bmod 7$（$d=0,1,2$）：$\zeta^0=1,\ \zeta^{-1}=5,\ \zeta^{-4}=2\pmod 7$。于是调制序列 $u = (1\cdot 1,\, 2\cdot 3,\, 4\cdot 4)\bmod 7 = (1, 6, 2)$。计算卷积和 $s_k = \sum_{j=0}^2 u_j \zeta^{-(k-j)^2}\bmod 7$ 并乘以 $\zeta^{k^2}\bmod 7$：

$$
\begin{aligned}
\widehat{a}_0 &= 1\cdot (1\cdot 1 + 6\cdot 5 + 2\cdot 2) = 1\cdot 35 \equiv 0 \pmod 7, \\
  \widehat{a}_1 &= 3\cdot (1\cdot 5 + 6\cdot 1 + 2\cdot 5) = 3\cdot 21 \equiv 0 \pmod 7, \\
  \widehat{a}_2 &= 4\cdot (1\cdot 2 + 6\cdot 5 + 2\cdot 1) = 4\cdot 34 \equiv 4\cdot 6 \equiv 3 \pmod 7.
\end{aligned}
$$

直接代入定义核对：$\widehat{a}_0 = 1+2+4=7\equiv 0$；$\widehat{a}_1 = 1 + 2\cdot 2 + 4\cdot 4 = 21\equiv 0$；$\widehat{a}_2 = 1 + 2\cdot 4 + 4\cdot 2 = 17\equiv 3\pmod 7$。两组结果完全一致。

### 16.4

令 $A(X) = 1 - X - X^2$，$B_0(X) = 1$，按 $B_{k+1} = B_k(2 - A B_k)\bmod X^{2^{k+1}}$ 逐步展开：

- $k = 0$（模 $X^2$）：$2 - A B_0 = 1 + X + X^2 \equiv 1 + X\pmod{X^2}$，故 $B_1(X) = 1 + X$。
- $k = 1$（模 $X^4$）：$A B_1 = (1 - X - X^2)(1 + X) = 1 - 2X^2 - X^3$，故 $2 - A B_1 = 1 + 2X^2 + X^3$，乘以 $B_1 = 1 + X$ 并模 $X^4$ 得

$$
B_2(X) = (1 + X)(1 + 2X^2 + X^3) \equiv 1 + X + 2X^2 + 3X^3 \pmod{X^4}.
$$
- $k = 2$（模 $X^8$）：先算 $A B_2 = (1 - X - X^2)(1 + X + 2X^2 + 3X^3) = 1 - 5X^4 - 3X^5$，于是 $2 - A B_2 = 1 + 5X^4 + 3X^5$。相乘并模 $X^8$ 得

$$
\begin{aligned}
B_3(X) &= (1 + X + 2X^2 + 3X^3)(1 + 5X^4 + 3X^5) \bmod X^8 \\
           &= 1 + X + 2X^2 + 3X^3 + 5X^4 + (5+3)X^5 + (10+3)X^6 + (15+6)X^7 \\
           &= 1 + X + 2X^2 + 3X^3 + 5X^4 + 8X^5 + 13X^6 + 21X^7,
\end{aligned}
$$

  系数恰好为前 $8$ 项 Fibonacci 数 $1, 1, 2, 3, 5, 8, 13, 21$。

### 16.5

因 $A(0) = 1$，记 $H(X) \coloneqq A(X) - 1$（$H(0) = 0$）。在截断环 $\mathbb{F}[X]/(X^n)$（$\mathrm{char}(\mathbb{F}) = 0$ 或 $> n$ 使 $1, 2, \dots, n-1$ 均可逆）上，对常数项为 $1$ 的幂级数 $G$ 可在 $O(M(m))$ 时间内计算截断对数 $\log G \bmod X^m \coloneqq \int_0^X \bigl(G'(t)\cdot G(t)^{-1}\bmod t^{m-1}\bigr)\,\mathrm{d} t$（调用定理 16.9(1) 求 $G^{-1}$）。

置 $G_0(X) \coloneqq 1$。以下所有精度均以 $n$ 为上限，记 $m_k=\min(2^k,n)$，考虑 Newton 迭代：

$$
G_{k+1}(X) \coloneqq G_k(X)\bigl(1 + H(X) - \log G_k(X)\bigr) \bmod X^{m_{k+1}}
  \qquad (k = 0, 1, \dots).
$$

用归纳法证明 $G_k(X) \equiv \exp(H(X))\pmod{X^{m_k}}$：基础步 $k = 0$ 时 $G_0(0) = 1 = \exp(H)(0)$。归纳步设 $G_k = \exp(H) + X^{m_k} E$，即 $G_k \cdot \exp(-H) = 1 + X^{m_k} \tilde E$。两边取形式对数（注意 $\log(1 + u) = u - \frac{u^2}{2} + \cdots$）：

$$
\log G_k - H = \log(1 + X^{m_k}\tilde E) \equiv X^{m_k}\tilde E \pmod{X^{m_{k+1}}}.
$$

因此 $1 + H - \log G_k \equiv 1 - X^{m_k}\tilde E \pmod{X^{m_{k+1}}}$，代入迭代式得

$$
G_{k+1} \equiv \exp(H)\,(1 + X^{m_k}\tilde E)(1 - X^{m_k}\tilde E)
  = \exp(H)\,(1 - X^{2m_k}\tilde E^2)
  \equiv \exp(H) \pmod{X^{m_{k+1}}}.
$$

第 $k$ 步在模 $X^{m_{k+1}}$ 下执行一次 $\log G_k$（耗费一次求逆与一次乘法）和一次乘法，开销 $O(M(m_{k+1}))$。对 $k = 0,\dots,\lceil\log_2 n\rceil - 1$ 求和，因 $M(n)$ 几何增长，总时间复杂度为 $O(M(n))$，若支持相应长度的 NTT 则为 $O(n\log n)$。

### 16.6

下方自包含 Rust 2021 程序实现原地 NTT、负包裹卷积与 Newton 多项式求逆 `poly_inv`，并完成全部三项断言验证。

```rust
const MOD: u64 = 998_244_353;
const PRIMITIVE_ROOT: u64 = 3;

fn mul_mod(a: u64, b: u64) -> u64 { ((a as u128 * b as u128) % MOD as u128) as u64 }
fn pow_mod(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    a %= MOD;
    while e > 0 { if e & 1 == 1 { r = mul_mod(r, a); } a = mul_mod(a, a); e >>= 1; }
    r
}
fn ntt(a: &mut [u64], inv: bool) {
    let n = a.len();
    assert!(n.is_power_of_two() && n <= (1 << 23));
    for x in a.iter_mut() { *x %= MOD; }
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 { j ^= bit; bit >>= 1; }
        j ^= bit;
        if i < j { a.swap(i, j); }
    }
    let mut len = 2usize;
    while len <= n {
        let mut wlen = pow_mod(PRIMITIVE_ROOT, (MOD - 1) / len as u64);
        if inv { wlen = pow_mod(wlen, MOD - 2); }
        for chunk in a.chunks_exact_mut(len) {
            let (mut w, half) = (1u64, len / 2);
            for k in 0..half {
                let (u, v) = (chunk[k], mul_mod(chunk[k + half], w));
                chunk[k] = (u + v) % MOD;
                chunk[k + half] = (u + MOD - v) % MOD;
                w = mul_mod(w, wlen);
            }
        }
        len <<= 1;
    }
    if inv {
        let inv_n = pow_mod(n as u64, MOD - 2);
        for x in a.iter_mut() { *x = mul_mod(*x, inv_n); }
    }
}
fn poly_mul(a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() { return vec![]; }
    let sz = (a.len() + b.len() - 1).next_power_of_two();
    let (mut fa, mut fb) = (vec![0u64; sz], vec![0u64; sz]);
    fa[..a.len()].copy_from_slice(a);
    fb[..b.len()].copy_from_slice(b);
    ntt(&mut fa, false); ntt(&mut fb, false);
    for i in 0..sz { fa[i] = mul_mod(fa[i], fb[i]); }
    ntt(&mut fa, true);
    fa.truncate(a.len() + b.len() - 1);
    fa
}
fn poly_inv(a: &[u64], n: usize) -> Vec<u64> {
    if n == 0 { return vec![]; }
    assert!(!a.is_empty() && a[0] % MOD != 0);
    let mut b = vec![pow_mod(a[0], MOD - 2)];
    let mut m = 1usize;
    while m < n {
        let m2 = m << 1;
        let alen = a.len().min(m2);
        let mut t = poly_mul(&a[..alen], &b);
        t.truncate(m2);
        for x in t.iter_mut() { *x = if *x == 0 { 0 } else { MOD - *x }; }
        t[0] = (t[0] + 2) % MOD;
        b = poly_mul(&b, &t);
        b.resize(m2, 0);
        m = m2;
    }
    b.truncate(n);
    b
}
fn negacyclic_mul(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len();
    assert!(n == b.len() && n.is_power_of_two() && n <= (1 << 22));
    let psi = pow_mod(PRIMITIVE_ROOT, (MOD - 1) / (2 * n as u64));
    let inv_psi = pow_mod(psi, MOD - 2);
    let (mut fa, mut fb, mut p) = (vec![0u64; n], vec![0u64; n], 1u64);
    for i in 0..n { fa[i] = mul_mod(a[i], p); fb[i] = mul_mod(b[i], p); p = mul_mod(p, psi); }
    ntt(&mut fa, false); ntt(&mut fb, false);
    for i in 0..n { fa[i] = mul_mod(fa[i], fb[i]); }
    ntt(&mut fa, true);
    let mut ip = 1u64;
    for i in 0..n { fa[i] = mul_mod(fa[i], ip); ip = mul_mod(ip, inv_psi); }
    fa
}
fn main() {
    // (a) Fibonacci via 1 / (1 - x - x*x) mod deg 16
    let fib_src = [1u64, MOD - 1, MOD - 1];
    let fib = poly_inv(&fib_src, 16);
    assert_eq!(&fib[..], &[1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987]);
    assert_eq!(poly_inv(&[1], 4), vec![1, 0, 0, 0]);
    // (b) Random polynomial inverse check mod deg 16
    let mut seed = 2026u64;
    let mut r = vec![1u64; 17];
    for x in &mut r[1..] {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        *x = (seed >> 16) % MOD;
    }
    if r[16] == 0 { r[16] = 1; }
    let rinv = poly_inv(&r, 16);
    let mut prod = poly_mul(&r, &rinv);
    prod.truncate(16);
    let mut expect = vec![0u64; 16]; expect[0] = 1;
    assert_eq!(prod, expect);
    // (c) Negacyclic mul n=8 vs naive
    let a: Vec<u64> = (0..8).map(|i| i * 3 + 1).collect();
    let b: Vec<u64> = (0..8).map(|i| i * 5 + 2).collect();
    let mut naive = vec![0u64; 8];
    for i in 0..8 {
        for j in 0..8 {
            let v = mul_mod(a[i], b[j]);
            if i + j < 8 { naive[i + j] = (naive[i + j] + v) % MOD; }
            else { naive[i + j - 8] = (naive[i + j - 8] + MOD - v) % MOD; }
        }
    }
    assert_eq!(negacyclic_mul(&a, &b), naive);
    println!("Fib[0..8]={:?}, Fib[15]={}, negacyclic OK", &fib[..8], fib[15]);
}
```

## 第 17 章\quad信息论、信源/信道编码与现代纠错码

### 17.1

按定义计算 Shannon 熵：

$$
H(X) = -\frac{1}{2}\log\frac{1}{2} - \frac{1}{4}\log\frac{1}{4} - 2\cdot\frac{1}{8}\log\frac{1}{8}
  = \frac{1}{2} + \frac{2}{4} + \frac{6}{8} = 1.75\text{ bit}.
$$

因为每个符号概率均为 $2$ 的负整数幂（二进分布），取 $\ell_i = -\log p_i$ 得码长 $(1,2,3,3)$，对应前缀码如 $\{0, 10, 110, 111\}$，Kraft 和为 $2^{-1}+2^{-2}+2^{-3}+2^{-3}=1$，平均码长 $L = \tfrac12\cdot 1 + \tfrac14\cdot 2 + \tfrac28\cdot 3 = 1.75 = H(X)$。在定理 17.2 证明的恒等式 $L-H(X)=D_{\mathrm{KL}}(p\|q)+\log(1/K)$ 中，此时 $K=1$ 且 $q_i=2^{-\ell_i}=p_i$ 使相对熵为零，故精确取等。

对于 $[7,4,3]_2$ 码（$d=3$），由定理 17.10(1)，最多可唯一纠正 $t=\lfloor(3-1)/2\rfloor=1$ 个未知错误，最多可唯一恢复 $d-1=2$ 个已知位置的擦除。

### 17.2

(1) 对任意两个不同码字 $c,c'\in C$，因 $C$ 是 $\mathbb{F}_q^n$ 的线性子空间，差向量 $w \coloneqq c - c'$ 仍属于 $C\setminus\{0\}$，且 $\Delta(c, c') = \Delta(c-c', 0) = \mathrm{wt}(w)$。反之，对任意 $w\in C\setminus\{0\}$，因 $0\in C$ 有 $\mathrm{wt}(w)=\Delta(w,0)$。两边取最小即得 $d(C)=\min_{w\in C\setminus\{0\}}\mathrm{wt}(w)$。

(2) 记 $H$ 的 $n$ 个列向量为 $h_1,\dots,h_n\in\mathbb{F}_q^{n-k}$，记 $H$ 中线性相关列组的最小列数为 $r^*$。一方面，对任意非零码字 $c=(c_1,\dots,c_n)\in C\setminus\{0\}$，记其支集为 $S\coloneqq\operatorname{supp}(c)=\{j : c_j\neq 0\}$，则 $|S|=\mathrm{wt}(c)$ 且由 $Hc^\top=0$ 得 $\sum_{j\in S} c_j h_j = 0$。因各系数 $c_j$ 均非零，列向量组 $\{h_j : j\in S\}$ 线性相关，故 $r^*\le\mathrm{wt}(c)$；对一切非零码字取最小得 $r^*\le d(C)$。另一方面，若 $H$ 中某 $r$ 列 $\{h_{j_1},\dots,h_{j_r}\}$ 线性相关，则存在不全为零的标量 $a_1,\dots,a_r\in\mathbb{F}_q$ 使 $\sum_{t=1}^r a_t h_{j_t} = 0$。构造向量 $w\in\mathbb{F}_q^n$，在坐标 $j_t$ 处取 $a_t$、其余坐标置 $0$，则 $w\in\operatorname{ker}(H)\setminus\{0\}=C\setminus\{0\}$；因部分 $a_t$ 可能为零，该非零码字的重量满足 $1\le\mathrm{wt}(w)\le r$。取 $r=r^*$ 应用于极小线性相关列组，立得 $d(C)\le\mathrm{wt}(w)\le r^*$。联立两方向不等式即证 $d(C)=r^*$。

### 17.3

由 $n=7, d=3$ 得唯一译码半径 $t=\lfloor(3-1)/2\rfloor=1$。二元半径 $1$ 的 Hamming 球体积为 $V_2(7,1)=\binom{7}{0}+\binom{7}{1}=1+7=8$。由定理 17.10(1) 的 Hamming 球装填界，任意（无论是否线性）码满足

$$
|C|\cdot 8 \le 2^7 = 128 \implies |C| \le 16.
$$

构造达到等号的 $[7,4,3]_2$ 完美 Hamming 码：令 $H\in\mathbb{F}_2^{3\times 7}$ 的第 $j$ 列（$j=1,\dots,7$）恰为整数 $j$ 的 $3$ 位二进制列表示（全体 $2^3-1=7$ 个互异非零列）：

$$
H = \begin{pmatrix}
    0 & 0 & 0 & 1 & 1 & 1 & 1 \\
    0 & 1 & 1 & 0 & 0 & 1 & 1 \\
    1 & 0 & 1 & 0 & 1 & 0 & 1
  \end{pmatrix}.
$$

显然 $\operatorname{rank}(H)=3$，故 $k=\dim\operatorname{ker}(H)=4$、$|C|=2^4=16$。任意 $1$ 列非零、任意 $2$ 列互异故两两之和非零，而前 $3$ 列相加为零，由题17.2(2) 得 $d(C)=3$。伴随式译码：若接收字 $y=c\oplus e$ 含至多 $1$ 位错误，计算 $s \coloneqq Hy^\top = Hc^\top \oplus He^\top = He^\top$。若 $s=0$ 则无错；若第 $j$ 位翻转（$e=e_j$），则 $s$ 恰好等于 $H$ 的第 $j$ 列，将其视作二进制整数即可 $O(n)$ 直接定位并翻转第 $j$ 位恢复 $c$。

### 17.4

**(1) $\mathrm{BSC}_p$**：设输入分布为 $\mathbb{P}(X=1)=\pi\in[0,1]$，写 $Y = X\oplus E$，其中噪声 $E\sim\mathrm{Bern}(p)$ 与输入 $X$ 独立。于是条件熵与输入分布无关：

$$
H(Y\mid X) = \sum_{x\in\{0,1\}} p_X(x) H(x\oplus E\mid X=x) = H(E) = h_2(p).
$$

输出边缘概率为 $\mathbb{P}(Y=1)=\pi(1-p)+(1-\pi)p = p+(1-2p)\pi$，因此

$$
\begin{aligned}
I(X;Y)
  &= H(Y) - H(Y\mid X) \\
  &= h_2\bigl(p+(1-2p)\pi\bigr) - h_2(p)
   \le 1 - h_2(p).
\end{aligned}
$$

当输入取均匀分布 $\pi=1/2$ 时，恒有 $p+(1-2p)\cdot\frac12=\frac12$ 从而 $H(Y)=1$，故 $C(\mathrm{BSC}_p)=1-h_2(p)$。关于达到容量的最优输入分布：当 $p\in[0,1/2)$ 时，$1-2p>0$，由 $h_2$ 在 $\frac12$ 处取唯一极大值知 $h_2(p+(1-2p)\pi)=1$ 当且仅当 $\pi=1/2$，故均匀分布是唯一最优输入；而在退化端点 $p=1/2$ 处，输出恒为 $\mathrm{Bern}(1/2)$ 且与 $X$ 独立，对一切 $\pi\in[0,1]$ 均有 $I(X;Y)=0=C(\mathrm{BSC}_{1/2})$，任意输入分布均达到容量。

**(2) $\mathrm{BEC}_\varepsilon$**：设 $\mathbb{P}(X=1)=\pi\in[0,1]$，则输入熵 $H(X)=h_2(\pi)$。观察输出 $Y\in\{0,1,\perp\}$：总概率为 $1-\varepsilon$ 的未擦除事件 $\{Y\in\{0,1\}\}$ 唯一确定 $X$，而概率为 $\varepsilon$ 的擦除事件 $\{Y=\perp\}$ 独立于 $X$ 且不改变其后验分布，故由条件熵展开得 $H(X\mid Y)=(1-\varepsilon)\cdot 0 + \varepsilon H(X) = \varepsilon H(X)$。从而对一切 $\varepsilon\in[0,1]$ 皆有

$$
I(X;Y) = H(X) - H(X\mid Y) = (1-\varepsilon)h_2(\pi) \le 1-\varepsilon.
$$

取 $\pi=1/2$ 时 $h_2(1/2)=1$ 达上界，故 $C(\mathrm{BEC}_\varepsilon)=1-\varepsilon$。当 $\varepsilon\in[0,1)$ 时，因子 $1-\varepsilon>0$，上式取等当且仅当 $\pi=1/2$，即均匀分布为唯一最优输入分布；而在完全擦除的退化端点 $\varepsilon=1$ 处，不等式两侧恒为 $0$，任意输入分布 $\pi\in[0,1]$ 均达到容量 $0$。

### 17.5

在任意域 $\mathbb{F}_q$ 上由二项式定理直接展开平移多项式（无需特征零或除法）：

$$
\begin{aligned}
Q(X+\alpha, Y+\beta)
  &= \sum_{i,j} c_{i,j} (X+\alpha)^i (Y+\beta)^j \\
  &= \sum_{i,j} c_{i,j}\sum_{u=0}^i\sum_{v=0}^j \binom{i}{u}\binom{j}{v}\alpha^{i-u}\beta^{j-v} X^u Y^v \\
  &= \sum_{u,v\ge 0} \Bigl(\sum_{i\ge u,\, j\ge v} \binom{i}{u}\binom{j}{v} c_{i,j}\alpha^{i-u}\beta^{j-v}\Bigr) X^u Y^v,
\end{aligned}
$$

括号内恰为 Hasse 偏导系数 $Q^{(u,v)}(\alpha,\beta)$，它是关于待定系数 $\{c_{i,j}\}$ 的齐次线性表达式。要求在 $(\alpha,\beta)$ 处以重数 $r$ 消失即对全部 $u+v<r$ 施加 $Q^{(u,v)}(\alpha,\beta)=0$，共 $1+2+\dots+r = \binom{r+1}{2}$ 个线性方程。

现设 $f(\alpha)=\beta$，则 $f(X+\alpha)-\beta$ 是常数项为零的多项式，可写作 $X h(X)$（$h\in\mathbb{F}_q[X]$）。令 $g(X)\coloneqq Q(X,f(X))$，考察其平移：

$$
g(X+\alpha) = Q\bigl(X+\alpha,\, \beta + X h(X)\bigr)
  = \sum_{u+v\ge r} Q^{(u,v)}(\alpha,\beta)\, X^{u+v} h(X)^v.
$$

由于和式中每项指数均满足 $u+v\ge r$，故 $X^r \mid g(X+\alpha)$；代回 $X\mapsto X-\alpha$ 即证 $(X-\alpha)^r \mid g(X)$。

参数收益来源：固定单点重数 $r$ 时，约束总数按 $M = n\frac{r(r+1)}{2}$ 增长，而单点贡献给 $g(X)$ 的根数按 $r$ 线性放大。取 $D=\lfloor\sqrt{(k-1)nr(r+1)}\rfloor$ 时，待定系数个数满足 $N > \frac{(D+1)^2-1}{2(k-1)} \ge M$；于是所需吻合点数满足

$$
t > \frac{D}{r} \approx \sqrt{(k-1)n\Bigl(1 + \frac{1}{r}\Bigr)} \approx \sqrt{R\Bigl(1+\frac{1}{r}\Bigr)}\,n.
$$

在码长增长且 $k/n\to R$ 的渐近情形下，当 $r=1$ 且 $R<1/2$ 时因子 $1+1/r=2$ 给出 $1-\sqrt{2R}$；随着 $r\to\infty$，边界项 $\frac{r(r+1)}{2}$ 与 $\frac{r^2}{2}$ 之比 $1+1/r\to 1$，因子 $2$ 消去，极限可纠错误比例趋近于 $1-\sqrt{R}$。

### 17.6

对 $\mathrm{RS}_{17}[16,2]$（$n=16, k=2$），选 $r=1$、加权次数界 $D=5$。满足 $i+(k-1)j = i+j\le 5$ 的单项式共有 $\binom{7}{2}=21 > 16=n$ 个，故 $16\times 21$ 插值矩阵必有至少 $5$ 维非零零空间。只要候选一次多项式 $f$ 与接收字 $y$ 吻合数 $t > D = 5$（即错误数至多 $10$，严格突破唯一译码半径 $e_{\mathrm{uniq}}=7$），就必满足 $Q(X, f(X))\equiv 0$。自包含 Python 程序如下：

```python
import numpy as np

P = 17
xs = list(range(1, 17))  # 16 evaluation points in GF(17)

def eval_lin(a, b, x):
    return (a * x + b) % P

def nullspace_vec_mod_p(A):
    # Return one nonzero vector v with A v = 0 (mod P)
    m, n = len(A), len(A[0])
    M = [[x % P for x in row] for row in A]
    piv_cols = []
    r = 0
    for c in range(n):
        if r == m:
            break
        piv = next((i for i in range(r, m) if M[i][c]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], P - 2, P)
        M[r] = [x * inv % P for x in M[r]]
        for i in range(m):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % P
                        for x, y in zip(M[i], M[r])]
        piv_cols.append(c)
        r += 1
    free = next(c for c in range(n) if c not in piv_cols)
    v = [0] * n
    v[free] = 1
    for row_i, pc in enumerate(piv_cols):
        v[pc] = (-M[row_i][free]) % P
    return v

# Construct two codewords f1=3x+2, f2=7x+5 (agree at x=12)
c1 = [eval_lin(3, 2, x) for x in xs]
c2 = [eval_lin(7, 5, x) for x in xs]
# Received word y: 7 matches with f1, 8 with f2
y = [0] * 16
for idx in range(6):          # 6 points from f1
    y[idx] = c1[idx]
for idx in range(6, 14):      # 8 pts from f2 (incl. 11)
    y[idx] = c2[idx]
for idx in range(14, 16):     # 2 corrupted points
    y[idx] = (c1[idx] + 4) % P
y[11] = c1[11]                # x=12: c1[11]==c2[11]==4

d1 = sum(a != b for a, b in zip(y, c1))
d2 = sum(a != b for a, b in zip(y, c2))
assert (d1, d2) == (9, 8)

# Monomials (i, j) with i + j <= 5 (21 vars > 16 eqs)
monos = [(i, j) for j in range(6) for i in range(6 - j)]
A = [[pow(x, i, P) * pow(yi, j, P) % P for i, j in monos]
     for x, yi in zip(xs, y)]
q_vec = nullspace_vec_mod_p(A)
assert any(q_vec)

# Extract all f(x)=a*x+b with Q(x, f(x)) == 0 identically
found = []
for a in range(P):
    for b in range(P):
        # deg Q(x, a*x+b) <= 5, checking 6 points suffices
        if all(sum(c * pow(x, i, P) *
                   pow(eval_lin(a, b, x), j, P)
                   for c, (i, j) in zip(q_vec, monos))
               % P == 0 for x in range(6)):
            cw = [eval_lin(a, b, x) for x in xs]
            errs = sum(u != v for u, v in zip(y, cw))
            if errs <= 10:
                found.append((a, b, errs))

assert (3, 2, 9) in found and (7, 5, 8) in found
print(f"Unique radius=7, Sudan radius=10")
print(f"Injected errors: d(y,f1)={d1}, d(y,f2)={d2}")
print(f"Decoded list (a,b,err): {found}")
```

**实际运行输出与解读**：

```text
Unique radius=7, Sudan radius=10
Injected errors: d(y,f1)=9, d(y,f2)=8
Decoded list (a,b,err): [(3, 2, 9), (7, 5, 8)]
```

尽管接收字 $y$ 与 $f_1(X)=3X+2$ 相差 $9$ 位、与 $f_2(X)=7X+5$ 相差 $8$ 位，均已越过唯一译码上限 $7$，Sudan 插值算法仍在 $16\times 21$ 线性系统零空间中构造出非零 $Q(X,Y)$ 并一次性将 $\{f_1, f_2\}$ 精确提取出来。

## 第 18 章\quad现代密码学基石、安全多方计算与零知识证明

### 18.1

对 $T=\{1,2\}$，$x_1=1, x_2=2$，由式 (18.6) 得 Lagrange 重构权重：

$$
\lambda_1 = \frac{-x_2}{x_1 - x_2} = \frac{-2}{1-2} = 2,
  \qquad
  \lambda_2 = \frac{-x_1}{x_2 - x_1} = \frac{-1}{2-1} = -1.
$$

代入 $f(X)=s+a_1 X$ 验算：$\lambda_1 f(1) + \lambda_2 f(2) = 2(s+a_1) - (s+2a_1) = s$，精确还原秘密。

若禁止最高次系数 $a_{t-1}=0$，完美隐私立即被破坏。以 $t=2$ 为例：若要求 $a_1\neq 0$（即斜率非零），则第 $1$ 方看到份额 $y_1=s+a_1 x_1$ 后，由于 $a_1 x_1\neq 0$，立即得知 $s\neq y_1$。此时秘密为 $s=y_1$ 时观测到 $y_1$ 的概率为 $0$，而秘密为 $s'\neq y_1$ 时观测到 $y_1$ 的概率为 $\frac{1}{q-1}>0$，违背完美隐私定义。因此所有 $t-1$ 个随机系数必须在整个 $\mathbb{F}_q$（含 $0$）上独立均匀抽取。

### 18.2

当 $K\sim\mathrm{Unif}(\{0,1\})$ 时，条件分布为 $\mathbb{P}(C=c\mid M=m) = q_{(c-m)\bmod 3}$。逐格计算联合概率 $P(M=m, C=c)$（统一写为十二分之几）：

- $M=0$（先验 $6/12$）：$C=0,1,2$ 的联合概率依次为 $3/12, 3/12, 0$；
- $M=1$（先验 $4/12$）：$C=0,1,2$ 的联合概率依次为 $0, 2/12, 2/12$；
- $M=2$（先验 $2/12$）：$C=0,1,2$ 的联合概率依次为 $1/12, 0, 1/12$。

按列求和得 $C$ 的边缘分布为 $P(C=0)=4/12=1/3$、$P(C=1)=5/12$、$P(C=2)=3/12=1/4$。最佳后验 MAP 猜测在每列取最大联合概率：$\frac{3+3+2}{12} = \frac{2}{3}$，显著高于不观察时的先验最高概率 $\frac{1}{2}$。

互信息计算：对每个固定 $m$，条件分布 $P(C\mid M=m)$ 只是 $K$ 分布的循环移位，故 $H(C\mid M)=H(K)=1\text{ bit}$。于是

$$
I(M;C) = H(C) - H(K)
  = -\frac{1}{3}\log\frac{1}{3} - \frac{5}{12}\log\frac{5}{12} - \frac{1}{4}\log\frac{1}{4} - 1
  \approx 0.5546\text{ bit}.
$$

作为对照，当 $K\sim\mathrm{Unif}({\mathbb{Z}}_3)$ 时，$C$ 亦均匀于 ${\mathbb{Z}}_3$，$H(C)=H(K)=\log 3$，互信息 $I(M;C)=0$，最佳猜测率回落到先验值 $1/2$，印证了命题 18.3。

### 18.3

**(1) 确定性公钥加密不满足 IND-CPA**：在公钥体制中，敌手天然持有公钥 $\mathrm{pk}$ 并可自行运行加密算法 $\mathrm{Enc}_{\mathrm{pk}}(\cdot)$。敌手只需任选两条互异等长明文 $m_0\neq m_1$ 作为挑战提交，收到挑战密文 $c^* = \mathrm{Enc}_{\mathrm{pk}}(m_b)$ 后，自行计算 $c_0 \coloneqq \mathrm{Enc}_{\mathrm{pk}}(m_0)$；因为加密是确定性的，若 $c^*=c_0$ 则必有 $b=0$，否则 $b=1$。敌手仅耗时一次加密便以概率 $1$ 获胜（优势 $1/2$，非可忽略）。因此一切 IND-CPA 安全公钥加密必须引入新随机性。

**(2) Schnorr 复用随机数的密钥抽取**：两份合法应答满足群方程 $g^{z_1}=A Y^{c_1}$ 与 $g^{z_2}=A Y^{c_2}$。相除消去 $A$ 得 $g^{z_1-z_2} = Y^{c_1-c_2}$，等价于指数模群阶 $q$ 满足线性同余

$$
(c_1 - c_2)\, x \equiv z_1 - z_2 \pmod q.
$$

当 $q$ 为素数（或一般地 $\gcd(c_1-c_2, q)=1$）时，$c_1-c_2$ 存在唯一模 $q$ 乘法逆元，立得唯一解 $x = (z_1-z_2)(c_1-c_2)^{-1}\bmod q$。若 $q$ 为合数且 $d=\gcd(c_1-c_2, q)>1$，则该同余式存在 $d$ 个模 $q$ 候选解，必须额外测试 $g^x=Y$ 或缩小至素数阶子群以保证唯一抽取。

### 18.4

**(1) 正确性与次数保持**：记秘密 $x,y,a,b,c$ 对应的共享多项式分别为 $f_x, f_y, f_a, f_b, f_c\in\mathbb{F}_q[X]$，次数均严格小于 $t$，常数项依次为 $x, y, a, b, ab$。公开重构 $d=x-a$ 与 $e=y-b$ 后，各方本地按常数 $d,e$ 构造线性组合多项式

$$
F(X) \coloneqq f_c(X) + d f_b(X) + e f_a(X) + d e.
$$

显然 $\deg F \le \max(\deg f_c, \deg f_b, \deg f_a) < t$，且常数项为

$$
F(0) = ab + (x-a)b + (y-b)a + (x-a)(y-b) = xy.
$$

故 $[c]+d[b]+e[a]+de$ 是 $xy$ 的有效 $(t,n)$-门限共享，完全避免了直接相乘导致的次数翻倍。

**(2) 信息论隐私**。固定联盟 $U$，$|U|<t$。给定任意 $x,y,a,b$ 和 $c=ab$，由定理 18.16 及五次共享的独立随机性，联盟原有的五组份额联合均匀，且这个分布与四个给定值无关。因此在给定输入和这些份额后，$a,b$ 仍独立均匀，$(d,e)$ 也联合均匀。若重构时还公开差多项式的取值，可将 $U$ 补足至 $t-1$ 人。对补足后的联盟，已知的 $t-1$ 个差份额和常数项 $d,e$ 分别唯一决定两个差多项式，因此全部重构消息和联盟新份额都可由原份额与 $(d,e)$ 算出。该联盟的联合视图与输入独立，原联盟的边缘视图也如此。

### 18.5

假设 PPT 敌手 $\mathcal{A}$ 在收到 SRS $\bigl(g_1, g_1^\tau,\dots,g_1^{\tau^D};\, g_2, g_2^\tau\bigr)$ 后，输出同一承诺 $C\in\mathbb{G}_1$、同一点 $z\in\mathbb{F}_p$ 以及两份值不同（$v\neq v'\in\mathbb{F}_p$）但均通过配对校验 (18.5) 的开启证明 $(v,\pi)$ 与 $(v',\pi')$。若 $z=\tau$（表现为 $g_2^\tau = g_2^z$），则已直接求得秘密 $\tau$，任选 $z'\neq\tau$ 即可轻易计算 $g_1^{1/(\tau-z')}$ 求解 $D$-SDH。

下设 $z\neq\tau$。由两份开启均满足 (18.5)：

$$
e\bigl(C\cdot g_1^{-v},\, g_2\bigr) = e\bigl(\pi,\, g_2^{\tau-z}\bigr),
  \qquad
  e\bigl(C\cdot g_1^{-v'},\, g_2\bigr) = e\bigl(\pi',\, g_2^{\tau-z}\bigr).
$$

在目标群 $\mathbb{G}_T$ 中将两式相除并利用双线性性消去 $C$：

$$
e\bigl(g_1^{v'-v},\, g_2\bigr)
  = e\bigl(\pi\cdot (\pi')^{-1},\, g_2^{\tau-z}\bigr)
  = e\bigl((\pi\cdot (\pi')^{-1})^{\tau-z},\, g_2\bigr).
$$

由于配对非退化且 $\mathbb{G}_1, \mathbb{G}_2, \mathbb{G}_T$ 阶为素数 $p$，固定 $g_2$ 时的映射 $X\mapsto e(X, g_2)$ 是 $\mathbb{G}_1\to\mathbb{G}_T$ 的群同构，故必有群内等式

$$
g_1^{v'-v} = \bigl(\pi\cdot (\pi')^{-1}\bigr)^{\tau-z}.
$$

因 $v\neq v'\in\mathbb{F}_p$，$v'-v$ 在 $\mathbb{F}_p^\times$ 中可逆。令归约算法输出

$$
W \coloneqq \bigl(\pi\cdot (\pi')^{-1}\bigr)^{(v'-v)^{-1}\bmod p} \in \mathbb{G}_1.
$$

直接验证得 $W^{\tau-z} = g_1$，即 $W = g_1^{1/(\tau-z)}$，从而 $(z, W)$ 成为 $D$-SDH 问题的精确解。因此在 $D$-SDH 假设下，任何 PPT 敌手破坏 KZG 求值绑定性的概率必可忽略。

### 18.6

自包含 Python 程序如下：在安全素数群（$p=2039, q=1019, g=4$）中实现三消息 DDH-OT，并以 SHA-256 作为对称密钥派生函数实现含点选颜色位（point-and-permute）的单个 Yao 混淆 `AND` 门，对全部 $4$ 组输入 $(x,y)\in\{0,1\}^2$ 逐一核对：

```python
import hashlib
import random

P, Q, G = 2039, 1019, 4
rng = random.Random(2026)

def kdf_group(elem):
    return hashlib.sha256(str(elem).encode()).digest()[:16]

def xor_bytes(a, b):
    return bytes(x ^ y for x, y in zip(a, b))

def ddh_ot(m0, m1, choice_b):
    # 1-out-of-2 DDH OT in order-q subgroup
    a = rng.randrange(Q)
    A = pow(G, a, P)
    k = rng.randrange(Q)
    gk = pow(G, k, P)
    B = gk if choice_b == 0 else (A * gk) % P
    K0 = kdf_group(pow(B, a, P))
    inv_A = pow(A, P - 2, P)
    K1 = kdf_group(pow((B * inv_A) % P, a, P))
    c0, c1 = xor_bytes(K0, m0), xor_bytes(K1, m1)
    Kb = kdf_group(pow(A, k, P))
    return xor_bytes(c0 if choice_b == 0 else c1, Kb)

def gate_mask(lu, lv, gid):
    h = hashlib.sha256(lu + lv + gid.to_bytes(4, "big"))
    return h.digest()[:16]

def rand_label(color):
    raw = bytearray(rng.randbytes(16))
    raw[-1] = (raw[-1] & 0xFE) | color
    return bytes(raw)

def garble_and_gate():
    # Random color bit per wire for point-and-permute
    cu, cv = rng.randrange(2), rng.randrange(2)
    Wu = [rand_label(cu), rand_label(cu ^ 1)]
    Wv = [rand_label(cv), rand_label(cv ^ 1)]
    Wz = [rand_label(0), rand_label(1)]
    table = [None] * 4
    for a in (0, 1):
        for b in (0, 1):
            row = ((Wu[a][-1] & 1) << 1) | (Wv[b][-1] & 1)
            mask = gate_mask(Wu[a], Wv[b], 1)
            table[row] = xor_bytes(mask, Wz[a & b])
    return Wu, Wv, Wz, table

def eval_garbled(lu, lv, table):
    row = ((lu[-1] & 1) << 1) | (lv[-1] & 1)
    return row, xor_bytes(gate_mask(lu, lv, 1), table[row])

results = []
for x in (0, 1):
    for y in (0, 1):
        Wu, Wv, Wz, tbl = garble_and_gate()
        # Garbler sends Wu[x]; evaluator gets Wv[y] via OT
        lu = Wu[x]
        lv = ddh_ot(Wv[0], Wv[1], y)
        assert lv == Wv[y]
        row, lz = eval_garbled(lu, lv, tbl)
        out = 0 if lz == Wz[0] else 1
        assert lz == Wz[x & y] and out == (x & y)
        results.append((x, y, row, out))

for x, y, row, out in results:
    print(f"x={x}, y={y} -> row={row}, AND={out}")
```

**实际运行输出与解读**：

```text
x=0, y=0 -> row=1, AND=0
x=0, y=1 -> row=1, AND=0
x=1, y=0 -> row=3, AND=0
x=1, y=1 -> row=2, AND=1
```

对全部 $4$ 组输入，接收者借助 DDH-OT 精确取回所选导线标签 $W_v^y$，并仅凭点选颜色位直接定位并解开混淆表中的唯一一行（本例固定种子和小参数仅用于复核运算），最终译码结果与明文 $x\wedge y$ 逐一吻合。

## 第 19 章\quadLWE、后量子密码与全同态加密

### 19.1

设 $a,b\in{\mathbb{Z}}$，取达到最小值的整数 $k_a, k_b\in{\mathbb{Z}}$ 使得 $\|a\|_q = |a - k_a q|$ 与 $\|b\|_q = |b - k_b q|$。则按定义与实数三角不等式：

$$
\|a+b\|_q = \min_{k\in{\mathbb{Z}}} |a+b-kq|
  \le \bigl|(a+b) - (k_a+k_b)q\bigr|
  \le |a-k_a q| + |b-k_b q|
  = \|a\|_q + \|b\|_q.
$$

在 $q=64$ 下，两编码中心 $0$ 与 $32$ 相距 $32$，最近中心译码无歧义的严格充分条件是总圆周误差小于 $q/4=16$。

- 当 $|e_1|,|e_2|\le 7$ 时，由圆周三角不等式 $\|e_1+e_2\|_{64}\le |e_1|+|e_2|\le 14 < 16$，总噪声距正确中心严格小于 $16$（距错误中心至少 $32-14=18$），故必能 $100\%$ 正确舍入。
- 当放宽至 $|e_1|,|e_2|\le 8$ 时，中心 $0$ 加上 $8+8$ 与中心 $32$ 加上 $(-8)+(-8)$ 都得到 $16$，恰落在 $0$ 与 $32$ 的等距中点（$\|16\|_{64} = \|16-32\|_{64}=16$），任何确定性平局裁决规则均必在 $\mu=0$ 或 $\mu=1$ 之一处出错，故不再具备最坏正确性保证。

### 19.2

**(a)** 设 $x = B z$（$z\in{\mathbb{Z}}^n$）为 $\Lambda$ 的一般元素。向量 $y\in{\mathbb{R}}^n$ 满足 $\langle y, Bz\rangle = \langle B^\top y, z\rangle \in {\mathbb{Z}}$ 对一切 $z\in{\mathbb{Z}}^n$ 成立，当且仅当 $B^\top y \in {\mathbb{Z}}^n$（取标准基向量 $z = e_i$ 即得必要性，显然充分），等价于 $y = B^{-\top} w$（$w\in{\mathbb{Z}}^n$），即 $\Lambda^* = \mathcal{L}(B^{-\top})$。

再次取对偶得 $(\Lambda^*)^* = \mathcal{L}\bigl((B^{-\top})^{-\top}\bigr) = \mathcal{L}(B) = \Lambda$。行列式满足

$$
\det(\Lambda^*) = |\det(B^{-\top})| = |\det(B)|^{-1} = \det(\Lambda)^{-1}.
$$

**(b)** 对 $B = \left(\begin{smallmatrix}2 & 1 \\ 0 & 3\end{smallmatrix}\right)$，有 $\det(\Lambda) = 6$。计算逆转置：

$$
B^{-1} = \frac{1}{6}\begin{pmatrix}3 & -1 \\ 0 & 2\end{pmatrix} = \begin{pmatrix}1/2 & -1/6 \\ 0 & 1/3\end{pmatrix}
  \implies B^* \coloneqq B^{-\top} = \begin{pmatrix}1/2 & 0 \\ -1/6 & 1/3\end{pmatrix}.
$$

显然 $(B^*)^\top B = B^{-1} B = I_2$（即两基向量两两内积恰为 Kronecker $\delta_{ij}\in\{0,1\}\subset{\mathbb{Z}}$，故对一切 $z, w\in{\mathbb{Z}}^2$ 均有 $\langle B^* w, Bz\rangle = w^\top z \in {\mathbb{Z}}$），且 $\det(\Lambda^*) = \frac{1}{2}\cdot\frac{1}{3} = \frac{1}{6} = \det(\Lambda)^{-1}$。

### 19.3

**(a)** 已知 $q = 128$，$q/4 = 32$，$m = 20$，且每个 $|e_i| \le 1$、$x_i\in\{0, 1\}$。由三角不等式得

$$
|\langle e, x\rangle| = \Bigl|\sum_{i=1}^{20} e_i x_i\Bigr| \le \sum_{i=1}^{20} |e_i| \le 20 < 32 = \frac{q}{4}.
$$

按定理 19.5(1)，任意明文 $\mu\in\{0,1\}$ 与任意随机串 $x\in\{0,1\}^{20}$ 均 $100\%$ 正确解密。

**(b)** 若 $m=40$，最坏噪声为 $40$（所有 $e_i=x_i=1$），超过 $32$。固定公钥中的误差向量 $e$，对独立均匀的 $x_i$，令 $S=\langle e,x\rangle$，有

$$
a=\mathbb{E}_x S=\tfrac12\sum_{i=1}^{40}e_i,\qquad
  \operatorname{Var}_x(S)=\tfrac14\sum_{i=1}^{40}e_i^2\le 10.
$$

由于 $|a|\le20$，当 $e\ne 0$ 时，Hoeffding 不等式给出

$$
\mathbb{P}_x[|S|\ge32]\le\mathbb{P}_x[|S-a|\ge32-|a|]
  \le 2\exp\!\left(-\frac{2(32-|a|)^2}{\sum_i e_i^2}\right).
$$

这是解密失败概率的一个上界。若 $\sum_i e_i=0$，上界可取 $2e^{-51.2}$。一般情形须计入均值偏移。若 $e=0$，解密必然正确。

### 19.4

**(a)** 记 $C_\times = C_1\cdot G^{-1}(C_2)\bmod q$，由定理 19.6(1) 有 $t^\top C_\times \equiv \mu_1\mu_2 t^\top G + \bigl(\mu_1 e_2^\top + e_1^\top G^{-1}(C_2)\bigr)\pmod q$。代入 $C_{\mathrm{NAND}} = G - C_\times \bmod q$ 得

$$
t^\top C_{\mathrm{NAND}}
  \equiv t^\top G - t^\top C_\times
  \equiv (1 - \mu_1\mu_2)\,t^\top G + \underbrace{\bigl(-\mu_1 e_2^\top - e_1^\top G^{-1}(C_2)\bigr)}_{e_{\mathrm{NAND}}^\top} \pmod q.
$$

因为 $\mu_1, \mu_2\in\{0, 1\}$ 时 $1 - \mu_1\mu_2 = \mathrm{NAND}(\mu_1, \mu_2)\in\{0, 1\}$，且 $\|e_{\mathrm{NAND}}\|_\infty \le |\mu_1|\,\|e_2\|_\infty + N\|e_1\|_\infty$。

**(b)** 对满二叉树，两棵子树的输出噪声若均不超过 $B_{k-1}$，则由 (a) 可取 $B_k=(N+1)B_{k-1}$。从 $B_0=B$ 出发，$d$ 层后的噪声至多为 $(N+1)^d B$。若是每步左输入均为新鲜密文的长链，则可取 $B_k=B_{k-1}+NB$，经 $d$ 步得上界 $(dN+1)B$。这里比较的是两种电路结构，$\mathrm{NAND}$ 不满足结合律，任意改变括号可能改变输出。

### 19.5

**(a)** 设签名者已为 $m = (m_1,\dots,m_b)$ 公布 $(x_{1, m_1},\dots,x_{b, m_b})$。若伪造者输出 $m' \neq m$ 的合法签名 $(x'_{1, m'_1},\dots,x'_{b, m'_b})$，则必存在某位置 $i\in[b]$ 使 $m'_i \neq m_i$。由于对第 $i$ 位，$m$ 仅揭露了 $x_{i, m_i}$，从未揭露与 $y_{i, m'_i} = H(x_{i, m'_i})$ 对应的原像 $x_{i, m'_i}$。而合法验证要求 $H(x'_{i, m'_i}) = y_{i, m'_i}$，这意味着伪造者成功为随机输出值 $y_{i, m'_i}$ 找到了原像（即破解了 $H$ 的抗原像性，若在随机预言机中仅查询 $Q$ 次成功概率至多 $Q / 2^\kappa$）。

**(b)** 设两随机独立消息 $m^{(1)}, m^{(2)}\in\{0,1\}^b$ 在 $k$ 个比特位置上取不同值（$k \sim \mathrm{Binomial}(b, 1/2)$，期望 $\mathbb{E}[k] = b/2$）。在这 $k$ 个差异位上，两次签名先后揭露了 $x_{i, 0}$ 与 $x_{i, 1}$ **两个**私钥原像；而在其余 $b - k$ 个相同位上则各揭露 $1$ 个。因此伪造者无需任何哈希计算即可自由组合那 $k$ 个位置上的比特，精确伪造出 $2^k$ 条合法消息签名（除已见的 $2$ 条外新增 $2^k - 2$ 条）。其期望数量为

$$
\mathbb{E}[2^k - 2] = \sum_{k=0}^b \binom{b}{k} 2^{-b} 2^k - 2 = \left(\frac{3}{2}\right)^b - 2,
$$

随摘要长度 $b$ 呈指数爆炸，故 Lamport 密钥绝不可复用。

### 19.6

下方自包含 Python 程序完成全部三项验证：小工具分解 $G\cdot G^{-1}(M) \equiv M\pmod q$、GSW 全真值表 $\mathrm{NAND}$ 门以及模数切换从 $q=4096$ 压缩至 $p=256$ 后的解密一致性与噪声缩放。

```python
import numpy as np

rng = np.random.default_rng(7)
q, n, ell, m = 4096, 3, 12, 16
N = (n + 1) * ell
pows = np.array([1 << j for j in range(ell)], dtype=np.int64)
G = np.kron(np.eye(n + 1, dtype=np.int64), pows) % q

def g_inv(M):
    Mm = M % q
    sh = np.arange(ell)[None, :, None]
    bits = (Mm[:, None, :] >> sh) & 1
    return bits.reshape(N, M.shape[1]).astype(np.int64)

def circ_dist(v, mod):
    v = int(v) % mod
    return min(v, mod - v)

# (a) Exact gadget identity G * Ginv(M) = M (mod q)
M_test = rng.integers(0, q, size=(n + 1, N), dtype=np.int64)
assert np.array_equal((G @ g_inv(M_test)) % q, M_test)
print("(a) Gadget identity G * G^{-1}(M) == M (mod 4096): OK")

# (b) GSW NAND truth table on all (mu1, mu2) in {0,1} pairs
s = rng.integers(0, q, size=n, dtype=np.int64)
t = np.append(-s, 1) % q
Ab = rng.integers(0, q, size=(n, m), dtype=np.int64)
e0 = rng.integers(-1, 2, size=m, dtype=np.int64)
A = np.vstack([Ab, (s @ Ab + e0) % q])

def gsw_enc(mu):
    R = rng.integers(0, 2, size=(m, N), dtype=np.int64)
    return (mu * G + A @ R) % q

def gsw_dec(C):
    v = int(t @ C[:, -1]) % q
    return 0 if circ_dist(v, q) < q // 4 else 1

def gsw_noise(C, mu):
    diff = (t @ C - mu * (t @ G)) % q
    sg = np.where(diff > q // 2, diff - q, diff)
    return int(np.max(np.abs(sg)))

for mu1 in (0, 1):
    for mu2 in (0, 1):
        C1, C2 = gsw_enc(mu1), gsw_enc(mu2)
        Cn = (G - C1 @ g_inv(C2)) % q
        want = 1 - mu1 * mu2
        assert gsw_dec(Cn) == want
        print(f"(b) NAND({mu1},{mu2})={want}, ||e||_inf={gsw_noise(Cn, want)}")

# (c) Modulus switching q=4096 -> p=256 on Regev ciphertext (small secret s)
p = 256
s_sm = rng.integers(-2, 3, size=n, dtype=np.int64)
t_sm = np.append(-s_sm, 1)
e_sm = rng.integers(-1, 2, size=m, dtype=np.int64)
A_sm = np.vstack([Ab, (s_sm @ Ab + e_sm) % q])
for mu in (0, 1):
    x = rng.integers(0, 2, size=m, dtype=np.int64)
    c = (A_sm @ x) % q
    c[-1] = (c[-1] + mu * (q // 2)) % q
    c_sw = np.rint(c * (p / q)).astype(np.int64) % p
    vq = int(t_sm @ c) % q
    vp = int(t_sm @ c_sw) % p
    dec_q = 0 if circ_dist(vq, q) < q // 4 else 1
    dec_p = 0 if circ_dist(vp, p) < p // 4 else 1
    assert dec_q == mu and dec_p == mu
    err_q = circ_dist(vq - mu * (q // 2), q)
    err_p = circ_dist(vp - mu * (p // 2), p)
    assert 2*q*err_p <= 2*p*err_q + q*int(np.abs(t_sm).sum())
    print(f"(c) ModSwitch mu={mu}: err_q={err_q} (q=4096) -> err_p={err_p} (p=256)")
```

  本例中 $\|t_{\mathrm{sm}}\|_1\le7$，切换后的误差至多为原误差的 $1/16$ 加上 $7/2$。按给定随机种子，明文 $0$ 和 $1$ 的误差分别从 $2$ 降至 $0$、从 $4$ 降至 $1$，两次解密均正确。由于舍入项的存在，绝对误差未必每次都下降。

## 第 20 章\quad算术电路下界、矩阵乘法指数与 $\mathsf{VP}$ vs $\mathsf{VNP}$

### 20.1

逐项展开 $7$ 个乘积（简记 $a_{ij}, b_{ij}$）：

$$
\begin{aligned}
M_1 &= a_{11}b_{11} + a_{11}b_{22} + a_{22}b_{11} + a_{22}b_{22}, &
  M_2 &= a_{21}b_{11} + a_{22}b_{11}, \\
  M_3 &= a_{11}b_{12} - a_{11}b_{22}, &
  M_4 &= a_{22}b_{21} - a_{22}b_{11}, \\
  M_5 &= a_{11}b_{22} + a_{12}b_{22}, &
  M_6 &= a_{21}b_{11} + a_{21}b_{12} - a_{11}b_{11} - a_{11}b_{12}, \\
  M_7 &= a_{12}b_{21} + a_{12}b_{22} - a_{22}b_{21} - a_{22}b_{22}.
\end{aligned}
$$

逐分量核验 $C = AB$：

- $C_{11} = M_1 + M_4 - M_5 + M_7 = a_{11}b_{11} + a_{12}b_{21}$（其余 $a_{11}b_{22}, a_{22}b_{11}, a_{22}b_{22}, a_{22}b_{21}, a_{12}b_{22}$ 全部正负相消）；
- $C_{12} = M_3 + M_5 = a_{11}b_{12} + a_{12}b_{22}$；
- $C_{21} = M_2 + M_4 = a_{21}b_{11} + a_{22}b_{21}$；
- $C_{22} = M_1 - M_2 + M_3 + M_6 = a_{21}b_{12} + a_{22}b_{22}$。

统计加减法次数：计算 $M_1,\dots,M_7$ 的输入组合分别耗费 $2, 1, 1, 1, 1, 2, 2$ 次（共 $10$ 次）；重组 $C_{11}, C_{12}, C_{21}, C_{22}$ 分别耗费 $3, 1, 1, 3$ 次（共 $8$ 次），合计精确为 $18$ 次加减法。

对 $n = 2^k$ 阶分块矩阵，每次递归产生 $7$ 个 $n/2$ 阶子乘法与 $18$ 个 $n/2$ 阶矩阵加减（耗费 $18(n/2)^2 = \frac{9}{2}n^2$），故 $T(n) = 7T(n/2) + c n^2$。展开至底层 $k = \log_2 n$ 得

$$
T(n) = 7^k T(1) + c n^2 \sum_{j=0}^{k-1} \left(\frac{7}{4}\right)^j
  = n^{\log_2 7} T(1) + \frac{4}{3} c n^2 \bigl((7/4)^k - 1\bigr)
  = \Theta\bigl(n^{\log_2 7}\bigr),
$$

因 $7/4 > 1$ 且 $n^2 (7/4)^{\log_2 n} = n^{\log_2 7}$。

### 20.2

在任意域 $\mathbb{F}$ 上，直接展开多项式恒等式

$$
(e_0 + \varepsilon e_1)^{\otimes 3} - e_0^{\otimes 3}
  = \varepsilon(e_0\otimes e_0\otimes e_1 + e_0\otimes e_1\otimes e_0 + e_1\otimes e_0\otimes e_0)
  + \varepsilon^2(e_0\otimes e_1\otimes e_1 + e_1\otimes e_0\otimes e_1 + e_1\otimes e_1\otimes e_0)
  + \varepsilon^3 e_1^{\otimes 3}.
$$

该恒等式的所有系数均为 $1$，**不涉及任何除法或对特征的限制**（即使 $\mathrm{char}(\mathbb{F}) = 2$，一次项 $\varepsilon T$ 的系数仍为 $1 \neq 0$，并且两项符号相差 $-1 = +1$ 依然不消去 $T$）。左端显然为两个纯张量之和（秩 $\le 2$），满足定义 20.6 中 $h = 1$ 的形式逼近条件，故 $\underline{R}(T) \le 2$。另一方面，第一平展映射 $T_{(1)}:(\mathbb{F}^2)^*\to \mathbb{F}^2\otimes \mathbb{F}^2$ 把基泛函 $e_0^*, e_1^*$ 分别映至 $e_0\otimes e_1 + e_1\otimes e_0$ 与 $e_0\otimes e_0$，二者在任意域上均线性无关，故 $2 = \rank(T_{(1)}) \le \underline{R}(T)$，即 $\underline{R}(T) = 2$。

证明 $R(T) = 3$：显然 $R(T) \le 3$。反设 $T = u_1\otimes v_1\otimes w_1 + u_2\otimes v_2\otimes w_2$（在任意域 $\mathbb{F}$ 上）。将 $v_i\otimes w_i$ 视作 $2\times 2$ 秩 $1$ 矩阵，则两个切片矩阵 $S_0 = \left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ 与 $S_1 = \left(\begin{smallmatrix}1&0\\0&0\end{smallmatrix}\right)$ 必均落入 $W_2 \coloneqq \operatorname{span}(v_1\otimes w_1, v_2\otimes w_2)$。因 $S_0, S_1$ 线性无关且 $\dim W_2 \le 2$，必有 $W_2 = \operatorname{span}(S_0, S_1)$。于是两个生成元各可写为 $\lambda S_1 + \mu S_0 = \left(\begin{smallmatrix}\lambda & \mu \\ \mu & 0\end{smallmatrix}\right)$ 且须为秩 $1$ 矩阵。计算其行列式得

$$
\det\begin{pmatrix}\lambda & \mu \\ \mu & 0\end{pmatrix} = -\mu^2 = 0.
$$

在任意域（含特征 $2$，因域无零因子）中 $-\mu^2 = 0$ 均推出 $\mu = 0$，迫使 $v_1\otimes w_1$ 与 $v_2\otimes w_2$ 都是 $S_1$ 的标量倍，与 $\dim W_2 = 2$ 矛盾。故 $R(T) = 3$。

### 20.3

当 $n=2$ 时，直接计算得

$$
\det\begin{pmatrix}x_{00} & -x_{01} \\ x_{10} & x_{11}\end{pmatrix}
  = x_{00}x_{11} - (-x_{01})x_{10}
  = x_{00}x_{11} + x_{01}x_{10}
  = \operatorname{perm}_2(x_{00}, x_{01}, x_{10}, x_{11}),
$$

故 $\mathrm{dc}(\operatorname{perm}_2) = 2$。

对 $n = 3$，反设存在仿射映射 $L:\mathbb{F}^9\to M_m(\mathbb{F})$ 满足 $\operatorname{perm}_3(X) = \det_m(L(X))$。取 $A = \left(\begin{smallmatrix}1&1&1\\1&1&1\\1&1&-2\end{smallmatrix}\right)$：直接展开得 $\operatorname{perm}_3(A) = 1\cdot 2 + 1\cdot 2 + (-2)\cdot 2 = 0$，且 $\frac{\partial\operatorname{perm}_3}{\partial x_{33}}(A) = \operatorname{perm}_2(J_2) = 2 \neq 0$（特征 $0$）。按定理 20.9 的上界论证，因 $\det_m(L(A))=0$ 且 $\nabla\det_m(L(A))\neq 0$，必有 $\rank(L(A)) = m-1$，故

$$
\rank\bigl(\Hess\operatorname{perm}_3(A)\bigr) \le \rank\bigl(\Hess\det_m(L(A))\bigr) \le 2m.
$$

另一方面，计算 $9\times 9$ 矩阵 $H = \Hess\operatorname{perm}_3(A)$（按行主序索引 $(a,b)\in\{1,2,3\}^2$）：当 $a=c$ 或 $b=d$ 时为 $0$；当 $a,c,b,d\le 2$（$a\neq c, b\neq d$）时余下 $1\times 1$ 子阵即 $A_{33}=-2$；其余情形余下 $1\times 1$ 子阵为 $1$。设 $Hv = 0$，直接按定理 20.9 证明核验：

- 第 $(3,3)$ 行：$v_{11}+v_{12}+v_{21}+v_{22} = 0$；
- 第 $(1,3)$ 与 $(2,3)$ 行：$(v_{21}+v_{22}) + (v_{31}+v_{32}) = 0$ 与 $(v_{11}+v_{12}) + (v_{31}+v_{32}) = 0$，相加并代入首式得 $v_{31}+v_{32}=0$，从而 $v_{11}+v_{12}=v_{21}+v_{22}=0$；
- 对称地由 $(3,1), (3,2)$ 行得 $v_{13}+v_{23}=0$ 且 $v_{11}+v_{21}=v_{12}+v_{22}=0$；
- 对 $(a,b)\in\{1,2\}^2$，方程为 $-2v_{ab} + v_{33} - v_{a3} - v_{3b} = 0$。对 $b=1,2$ 求和得 $2(v_{33}-v_{a3}) = 0 \implies v_{13}=v_{23}=v_{33}$；结合 $v_{13}+v_{23}=0$ 得 $v_{33}=v_{13}=v_{23}=0$，对称地 $v_{31}=v_{32}=0$，代回即得 $v_{11}=v_{12}=v_{21}=v_{22}=0$。

故 $\rank(H)=9\le 2m$，从而 $\mathrm{dc}(\operatorname{perm}_3)\ge\lceil 9/2\rceil=5$，特别地不存在 $3\times3$ 或 $4\times4$ 的仿射表示。

### 20.4

设算术电路 $\Phi$ 以规模 $s$ 计算 $f(x_1,\dots,x_n) = \sum_{i=1}^n x_i^d$（$\mathrm{char}(\mathbb{F}) = 0,\ d \ge 2$）。调用定理 20.1，构造规模至多 $5s$ 的电路 $\Psi$ 同时计算全部一阶偏导 $\partial_{x_i} f = d x_i^{d-1}$（$i=1,\dots,n$）。记 $g_i(x)=d x_i^{d-1}$，所得电路的乘法门总数 $M\le5s$。

在代数闭包 $\overline{\mathbb{F}}^n$ 上考虑图簇 $V\coloneqq\{(x,y)\mid y_i=g_i(x),\ 1\le i\le n\}$。对于电路的每个乘法门 $u_j = v_j \cdot w_j$（$j=1,\dots,M$），引入辅助变元 $z_j$ 并施加二次多项式方程 $z_j - v_j w_j = 0$（而加法门只是线性替换，不提升代数次数）。因此映射 $g$ 的图像在消去 $z_j$ 后被界定为 $M$ 个二次超曲面的交集之线性投影，由 Bézout 定理知图簇 $V$ 的次数至多 $2^M$。

另一方面，在输出坐标上施加 $n$ 条线性约束 $y_i=d\alpha_i$，其中 $\alpha_i\in\overline{\mathbb{F}}^\times$。每个方程 $x_i^{d-1}=\alpha_i$ 在特征 $0$ 下有 $d-1$ 个不同的根，故这个线性截面恰有 $(d-1)^n$ 个孤立点。于是

$$
(d - 1)^n \le \deg(V) \le 2^M \le 2^{5s}.
$$

当 $d\ge3$ 时，取对数得 $s\ge\frac n5\log_2(d-1)=\Omega(n\log d)$。当 $d=2$ 时，输出依赖所有输入。删去无用门后电路连通，$2s$ 条边至少要连接 $n+s$ 个顶点，故 $s\ge n-1$。另因结果为二次，还需至少一个乘法门，故 $s=\Omega(n)$。

### 20.5

设 $\underline{R}(s\odot\langle p, p, p\rangle) \le r$，即存在形式退化逼近证明该直和张量可由 $r$ 个纯张量之和在 $\varepsilon^h$ 阶提取得到。对任意正整数 $N$，取 $N$ 次 Kronecker 张量幂，由直积分配律与 $\langle p, p, p\rangle^{\boxtimes N} \cong \langle p^N, p^N, p^N\rangle$ 得

$$
\underline{R}\bigl(s^N \odot \langle p^N, p^N, p^N\rangle\bigr) \le r^N,
$$

设相应的张量幂为 $T_N(\varepsilon)=\varepsilon^{hN}S_N+O(\varepsilon^{hN+1})$，其中 $S_N=s^N\odot\langle p^N,p^N,p^N\rangle$。展开得 $r^N$ 项，每项如 $u(\varepsilon)\otimes v(\varepsilon)\otimes w(\varepsilon)$。其 $\varepsilon^{hN}$ 次系数为 $\sum_{i+j+k=hN}u_i\otimes v_j\otimes w_k$，其中下标表示相应次数的系数。非负整数三元组共有 $P_N=\binom{hN+2}{2}$ 个，故普通秩满足

$$
R\bigl(s^N \odot \langle p^N, p^N, p^N\rangle\bigr) \le P_N r^N.
$$

这里 $P_N=O(N^2)$，在有限域上也适用。

现任取 $0<\varepsilon<1$，由 $\omega$ 定义存在常数 $C_\varepsilon$ 使对一切正整数 $K$ 有 $R(\langle K, K, K\rangle) \le C_\varepsilon K^{\omega + \varepsilon}$。若 $s=1$，直接用 $p^{N\omega}\le R(S_N)\le P_N r^N$，开 $N$ 次方取极限即得结论。以下设 $s>1$，取整数 $K \coloneqq \bigl\lceil (s^N / C_\varepsilon)^{1/(\omega+\varepsilon)}\bigr\rceil$（当 $N$ 足够大时 $s^N\ge C_\varepsilon$）。对大矩阵乘积 $\langle K p^N, K p^N, K p^N\rangle$ 按 $K\times K$ 个 $p^N\times p^N$ 子块分解：外层采用 $R(\langle K, K, K\rangle) \le C_\varepsilon K^{\omega+\varepsilon}$ 的分解算法，产生至多 $C_\varepsilon K^{\omega+\varepsilon}$ 个互相独立的 $\langle p^N, p^N, p^N\rangle$ 矩阵乘法子任务。将这些独立子任务每 $s^N$ 个打成一批，共需

$$
B_N \coloneqq \left\lceil \frac{C_\varepsilon K^{\omega + \varepsilon}}{s^N} \right\rceil
  \le \left\lceil \frac{C_\varepsilon (2 (s^N/C_\varepsilon)^{1/(\omega+\varepsilon)})^{\omega+\varepsilon}}{s^N} \right\rceil
  \le 2^{\omega + \varepsilon} + 1
$$

批（注意到这是与 $N$ 无关的常数 $B \coloneqq 2^{\omega+\varepsilon}+1$）。每批消耗至多 $P_N r^N$ 次非交换乘法，故总普通秩满足

$$
R\bigl(\langle K p^N, K p^N, K p^N\rangle\bigr) \le B P_N \cdot r^N.
$$

另一方面，按定义 $R(\langle M, M, M\rangle) \ge \Omega(M^{\omega - \varepsilon})$ 对一切 $M$ 成立，取 $M = K p^N \ge C_\varepsilon^{-1/(\omega+\varepsilon)} s^{N/(\omega+\varepsilon)} p^N$，存在常数 $c_\varepsilon > 0$ 使

$$
c_\varepsilon \bigl(s^{N/(\omega+\varepsilon)} p^N\bigr)^{\omega - \varepsilon} \le B P_N \cdot r^N.
$$

两端开 $N$ 次方并令 $N \to \infty$（因 $(B P_N / c_\varepsilon)^{1/N} \to 1$），得

$$
s^{\frac{\omega - \varepsilon}{\omega + \varepsilon}} p^{\omega - \varepsilon} \le r.
$$

最后令 $\varepsilon \to 0^+$，即证 $s\cdot p^\omega \le r$。当 $p>1$ 时，取对数即得 $\omega \le \log_p(r/s)$。

### 20.6

下方脚本完成全部三项验证：二阶移位偏导秩、$n=2$ 处 $\det_2$ 与 $\operatorname{perm}_2$ 的全等移位偏导秩，以及中心有限差分校验 Mignon–Ressayre Hessian 矩阵。

```python
import itertools
import math
import numpy as np

def poly_terms(n, is_perm):
    terms = {}
    for p in itertools.permutations(range(n)):
        sgn = 1
        if not is_perm:
            inv = sum(1 for i in range(n) for j in range(i+1, n) if p[i] > p[j])
            sgn = -1 if inv % 2 else 1
        exp = [0] * (n * n)
        for i in range(n): exp[i * n + p[i]] += 1
        terms[tuple(exp)] = terms.get(tuple(exp), 0) + sgn
    return terms

def deriv(poly, var_idx):
    out = {}
    for exp, c in poly.items():
        if exp[var_idx] > 0:
            ne = list(exp); ne[var_idx] -= 1
            out[tuple(ne)] = out.get(tuple(ne), 0) + c * exp[var_idx]
    return out

def spd_rank(polys, ell, nvars):
    shifts = [(0,) * nvars]
    if ell == 1:
        shifts.extend(tuple(int(j == i) for j in range(nvars)) for i in range(nvars))
    cols, rows = {}, []
    for p in polys:
        for sh in shifts:
            row = {}
            for exp, c in p.items():
                if c != 0:
                    ne = tuple(exp[i] + sh[i] for i in range(nvars))
                    row[cols.setdefault(ne, len(cols))] = c
            if row: rows.append(row)
    M = np.zeros((len(rows), len(cols)))
    for r, row in enumerate(rows):
        for ci, c in row.items(): M[r, ci] = c
    return int(np.linalg.matrix_rank(M))

# (a) n=3 order-2 derivatives and shifted order-2
for name, isp in (("det_3", False), ("perm_3", True)):
    P = poly_terms(3, isp)
    d2 = [deriv(deriv(P, i), j) for i in range(9) for j in range(i, 9)]
    print(f"(a) {name}: SPD_2_0={spd_rank(d2, 0, 9)}, SPD_2_1={spd_rank(d2, 1, 9)}")

# (b) n=2 det2 vs perm2 identical SPD ranks
for name, isp in (("det_2", False), ("perm_2", True)):
    P = poly_terms(2, isp)
    d1 = [deriv(P, i) for i in range(4)]
    d2 = [deriv(deriv(P, i), j) for i in range(4) for j in range(i, 4)]
    print(f"(b) {name}: (1,0)={spd_rank(d1,0,4)}, (1,1)={spd_rank(d1,1,4)}, (2,0)={spd_rank(d2,0,4)}, (2,1)={spd_rank(d2,1,4)}")

# (c) Central finite-difference check of Mignon-Ressayre Hessian
def eval_perm(M):
    n = M.shape[0]
    return sum(math.prod(M[i, p[i]] for i in range(n)) for p in itertools.permutations(range(n)))

for n in (3, 4):
    A = np.ones((n, n)); A[n-1, n-1] = -(n - 1)
    H_fd = np.zeros((n*n, n*n))
    h = 1e-4
    for p in range(n*n):
        for q in range(n*n):
            Ep = np.zeros((n, n)); Ep[p//n, p%n] = h
            Eq = np.zeros((n, n)); Eq[q//n, q%n] = h
            H_fd[p, q] = (eval_perm(A+Ep+Eq) - eval_perm(A+Ep-Eq) - eval_perm(A-Ep+Eq) + eval_perm(A-Ep-Eq)) / (4*h*h)
    H_ex = np.zeros((n*n, n*n))
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    if a == c or b == d: continue
                    H_ex[a*n+b, c*n+d] = -2.0*math.factorial(n-3) if (a<n-1 and c<n-1 and b<n-1 and d<n-1) else float(math.factorial(n-2))
    print(f"(c) n={n}: max |H_fd - H_ex| = {np.max(np.abs(H_fd - H_ex)):.2e}, rank={np.linalg.matrix_rank(H_ex)}")
```

  对于 $n=2$，$\det_2$ 与 $\operatorname{perm}_2$ 只差一个变元的符号，四个移位偏导秩同为 $4,14,1,5$。对于 $n=3$，两者的二阶偏导都张成全部 $9$ 维线性形式，再乘一次单项式得到全部 $45$ 维二次齐次多项式，故 $\mathrm{SPD}_{2,1}=9+45=54$。一阶偏导在允许至多一次移位时则分别得到 $74$ 与 $86$ 维。第 (c) 问的中心差分与解析 Hessian 一致到约 $10^{-7}$，解析矩阵的秩分别为 $9$ 与 $16$。
