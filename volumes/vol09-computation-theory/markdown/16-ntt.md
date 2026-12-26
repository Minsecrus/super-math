# 第 16 章 Cooley–Tukey FFT 与有限域原根 NTT

> [!TIP] 从多项式乘法到算术困难性：代数算法的双翼
> 现代计算理论与密码系统依托两类相辅相成的代数方法：一方面将高次多项式与大整数乘法加速至近线性时间，另一方面刻画整数分解与离散对数的算法边界，为安全参数提供定量尺度。
>
> 1. **有限域求值与精确蝶形**：用系数表示计算两个次数小于 $n$ 的多项式的乘积需要 $O(n^2)$ 次运算；若改在 $2n$ 个**求值点**上记录函数值，乘积便化简为 $O(n)$ 次逐点相乘。在复平面 ${\mathbb{C}}$ 上借助单位根做快速 Fourier 变换会引入浮点舍入误差，而在素数有限域 $\mathbb{F}_p$（取 $n$ 为 $2$ 的幂且 $2n\mid p-1$）中选取本原 $2n$ 次单位根，便能在零舍入误差下完成 $O(n\log n)$ 精确卷积。
> 2. **任意长度、负包裹卷积与多模数重建**：借助 Bluestein 变换处理非 $2$-幂长度，以扭转因子在商环 $\mathbb{F}_p[X]/(X^n+1)$ 内直接完成负包裹卷积，并用混合基 Garner 中国剩余定理突破单素数容量上限。
> 3. **近线性多项式算术引擎**：依托 Newton 倍增求逆将形式逆元、带余除法与子积树多点求值/插值统一压至近线性时间，直接服务于本卷第 1 章生成函数与后续编码、格环乘运算。
>
> 本章系统建立上述多项式与数论变换算法引擎及其完整证明（素性检验、整数分解与离散对数主体见卷六第 5 章），并用 Rust 实现零依赖的迭代数论变换、负包裹卷积与 Newton 幂级数求逆。

## 16.1 Cooley–Tukey FFT 与有限域原根 NTT

离散 Fourier 变换的代数本质并不依赖复数的解析拓扑，而只要求底环 $R$ 中存在本原 $n$ 次单位根且 $n$ 可逆。回忆卷四第 7 章，有限域 $\mathbb{F}_p$ 的非零元乘法群 $\mathbb{F}_p^\times$ 是阶为 $p-1$ 的循环群，设 $g$ 为其生成元（原根）；只要 $n\mid (p-1)$，元素 $\omega \coloneqq g^{(p-1)/n}$ 的乘法阶恰好等于 $n$。

> [!NOTE] 定义 16.1（本原单位根与数论变换）
> 设 $R$ 为含幺交换环（本章主要取 ${\mathbb{C}}$ 或素域 $\mathbb{F}_p$），正整数 $n$ 在 $R$ 中可逆（即 $n\cdot 1_R\in R^\times$）。称 $\omega\in R^\times$ 为**本原 $n$ 次单位根**（primitive $n$-th root of unity），若满足 $\omega^n = 1$ 且对任意 $1\le d < n$ 均有 $\omega^d - 1\in R^\times$（在域中这等价于 $\omega$ 的乘法阶恰为 $n$）。对向量 $a=(a_0,a_1,\dots,a_{n-1})\in R^n$（对应多项式 $A(X)=\sum_{j=0}^{n-1} a_j X^j$），定义其**数论变换**（Number Theoretic Transform, NTT；在 ${\mathbb{C}}$ 上即离散 Fourier 变换 DFT）$\widehat{a}=\mathrm{NTT}_{n,\omega}(a)\in R^n$ 为
>
> $$
> \widehat{a}_k \coloneqq A(\omega^k) = \sum_{j=0}^{n-1} a_j \omega^{jk},
>   \qquad k = 0, 1, \dots, n-1. \tag{16.1}
> $$
>
> （注：本节按多项式求值惯例取正指数 $\omega^{+jk}$，与卷十第 6 章复数 FFT 的负指数 $\omega_N^{-kn}$ 互为共轭。）进一步，定义 $a,b\in R^n$ 的**循环卷积** $c = a \star_n b\in R^n$ 为商环 $R[X]/(X^n-1)$ 中的乘积系数：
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
> 设 $n = 2^s$（$s\ge 1$），$\omega\in R^\times$ 是本原 $n$ 次单位根（在特征不为 $2$ 的域中只需验证 $\omega^{n/2}=-1$）。将多项式 $A(X)$ 按下标奇偶拆分为 $A(X)=A_{\mathrm{e}}(X^2)+X A_{\mathrm{o}}(X^2)$，其中 $A_{\mathrm{e}}, A_{\mathrm{o}}$ 次数小于 $n/2$。则对每个 $0\le k < n/2$，成立**蝶形关系**：
>
> $$
> \begin{aligned}
>   A(\omega^k)       &= A_{\mathrm{e}}(\omega^{2k}) + \omega^k A_{\mathrm{o}}(\omega^{2k}), \\
>   A(\omega^{k+n/2}) &= A_{\mathrm{e}}(\omega^{2k}) - \omega^k A_{\mathrm{o}}(\omega^{2k}).
> \end{aligned} \tag{16.4}
> $$
>
> 进一步，定义 $s$ 位**位反转置换** $\mathrm{rev}_s\!\left(\sum_{t=0}^{s-1} b_t 2^t\right) \coloneqq \sum_{t=0}^{s-1} b_t 2^{s-1-t}$。先按 $a_j \mapsto a_{\mathrm{rev}_s(j)}$ 重排输入数组，再对步长 $L=2,4,\dots,n$ 自底向上原地执行 (16.4) 的旋转蝶形合并，可在 $O(n\log n)$ 次环运算与 $O(1)$ 额外空间内精确计算 $\mathrm{NTT}_{n,\omega}(a)$。

**证明.** 因 $\omega$ 是本原 $n$ 次单位根且 $n$ 为偶数，$(\omega^{n/2}-1)(\omega^{n/2}+1)=\omega^n-1=0$；由定义 $\omega^{n/2}-1$ 可逆，故 $\omega^{n/2}=-1$。于是对 $0\le k < n/2$ 有 $\omega^{k+n/2} = -\omega^k$，从而 $(\omega^{k+n/2})^2 = \omega^{2k}$，代入 $A(X)=A_{\mathrm{e}}(X^2)+X A_{\mathrm{o}}(X^2)$ 立即得到 (16.4)。注意到 $\omega^2$ 是本原 $(n/2)$ 次单位根，两半子问题结构完全相同，故总运算量满足 $T(n)=2T(n/2)+\Theta(n)$，由主定理得 $T(n)=\Theta(n\log n)$。

关于迭代位反转的正确性，对层数 $s$ 归纳。在递归顶层，所有偶数下标（二进制最低位 $b_0=0$）进入左半树，所有奇数下标（$b_0=1$）进入右半树；次层再按 $b_1$ 分入左半或右半，依此类推。因此叶节点从左到右排列的原始下标，恰好是把 $(b_{s-1},\dots,b_1,b_0)$ 倒序读作 $(b_0,b_1,\dots,b_{s-1})$ 所对应的位置 $\mathrm{rev}_s(j)$。由于 $\mathrm{rev}_s$ 是对合置换（$\mathrm{rev}_s\circ\mathrm{rev}_s=\mathrm{id}$），预先将下标 $j<\mathrm{rev}_s(j)$ 的元素原地互换，即令长度为 $1$ 的叶块各就各位；随后在第 $r$ 阶段（$L=2^r$）相邻两段长为 $L/2$ 的数组恰好存着对应的偶、奇子变换，用 $L$ 次单位根 $\omega_L = \omega^{n/L}$ 原地覆盖成 $(u+w\cdot v,\, u-w\cdot v)$，至 $L=n$ 即得完整 $\mathrm{NTT}_{n,\omega}(a)$。 $\blacksquare$

若要计算两个长度分别为 $n_a, n_b$ 的序列之**普通卷积**（非循环多项式乘法 $A(X)B(X)\in R[X]$），乘积最高次数为 $n_a + n_b - 2$，必须采用**补零**（zero padding）将两序列末尾补 $0$ 至满足 $n \ge n_a + n_b - 1$ 的最小 $2$ 的幂，以免高次项经 $X^n\equiv 1$ 折回污染低次系数。

> [!IMPORTANT] 命题 16.4（Bluestein chirp-$z$ 任意长度变换）
> 设域 $\mathbb{F}$ 中存在本原 $2m$ 次单位根 $\zeta$（$m\ge 1$ 不必为 $2$ 的幂），记 $\omega \coloneqq \zeta^2$（阶为 $m$）。则对任意向量 $a=(a_0,\dots,a_{m-1})\in\mathbb{F}^m$，变换 $\widehat{a}_k = \sum_{j=0}^{m-1} a_j \omega^{jk} = \sum_{j=0}^{m-1} a_j \zeta^{2jk}$ 可化归为一次长度分别为 $m$ 与 $2m-1$ 的序列的普通卷积。令 $N$ 为不小于 $3m-2$ 的最小 $2$ 的幂，若 $\mathbb{F}$ 还含有本原 $N$ 次单位根，则可在 $O(m\log m)$ 次域运算内完成。变换公式为：
>
> $$
> \widehat{a}_k = \zeta^{k^2} \sum_{j=0}^{m-1} \bigl(a_j \zeta^{j^2}\bigr)\cdot \zeta^{-(k-j)^2}
>   \qquad (k = 0, 1, \dots, m-1).
> $$

**证明.** 利用恒等式 $2jk = j^2 + k^2 - (k - j)^2$，直接得 $\zeta^{2jk} = \zeta^{k^2}\zeta^{j^2}\zeta^{-(k-j)^2}$。置序列 $u_j \coloneqq a_j\zeta^{j^2}$（$0\le j<m$）与 $v_r \coloneqq \zeta^{-(r-(m-1))^2}$（$0\le r\le 2m-2$），则两序列普通卷积的第 $k + m - 1$ 项恰好为 $\sum_{j=0}^{m-1} u_j v_{k+m-1-j} = \sum_{j=0}^{m-1} a_j \zeta^{j^2}\zeta^{-(k-j)^2}$；再乘以 $\zeta^{k^2}$ 即得 $\widehat{a}_k$。若有上述本原 $N$ 次单位根，补零至 $N$ 后执行 Cooley–Tukey 变换，总耗时 $O(m\log m)$。 $\blacksquare$

## 16.2 负包裹卷积与多模数 CRT 重建

在后量子环格密码（见第 19 章）中，核心多项式运算大多发生在分圆商环 $\mathbb{F}_p[X]/(X^n+1)$（$n=2^s$）内，其乘积称为**负包裹卷积**（negacyclic convolution）：凡次数 $i+j\ge n$ 的项须变号折回至 $X^{i+j-n}$。若按普通卷积先补零至 $2n$ 再取余，空间与时间均翻倍；借助本原 $2n$ 次单位根，可将长度严格压缩回 $n$。

> [!IMPORTANT] 命题 16.5（基于 $\psi$-扭转的 $n$ 点负包裹卷积）
> 设素数 $p$ 满足 $2n\mid (p-1)$（$n=2^s$），$\psi\in\mathbb{F}_p^\times$ 为本原 $2n$ 次单位根，记 $\omega \coloneqq \psi^2$（故 $\psi^n=-1$ 且 $\omega$ 为本原 $n$ 次单位根）。对 $A(X)=\sum_{j=0}^{n-1} a_j X^j$ 与 $B(X)=\sum_{j=0}^{n-1} b_j X^j$，定义扭转向量 $\tilde{a}_j \coloneqq a_j \psi^j$、$\tilde{b}_j \coloneqq b_j \psi^j$，计算 $n$ 点循环卷积 $\tilde{c} \coloneqq \mathrm{NTT}_{n,\omega}^{-1}\bigl(\mathrm{NTT}_{n,\omega}(\tilde{a})\odot \mathrm{NTT}_{n,\omega}(\tilde{b})\bigr)$（$\odot$ 为逐点乘积），再作逆扭转 $c_j \coloneqq \tilde{c}_j \psi^{-j}$。则 $C(X)=\sum_{j=0}^{n-1} c_j X^j$ 恰好等于 $A(X)B(X)\bmod (X^n+1)$。

**证明.** 注意到多项式 $\widetilde{A}(X)\coloneqq\sum_{j=0}^{n-1} \tilde{a}_j X^j = A(\psi X)$。映射 $\Phi:\mathbb{F}_p[X]/(X^n+1)\to \mathbb{F}_p[Y]/(Y^n-1)$ 由 $X\mapsto \psi Y$ 诱导，因 $(\psi Y)^n + 1 = \psi^n Y^n + 1 = -(Y^n-1)\equiv 0\pmod{Y^n-1}$，故 $\Phi$ 是良定义的环同态；又 $\psi\in\mathbb{F}_p^\times$，其逆映射为 $Y\mapsto \psi^{-1}X$，故 $\Phi$ 为环同构。因此 $\widetilde{C}(Y) \equiv \widetilde{A}(Y)\widetilde{B}(Y)\pmod{Y^n-1}$ 经逆同构映回得 $C(X)=\widetilde{C}(\psi^{-1}X)=\sum_{j=0}^{n-1}\tilde{c}_j \psi^{-j} X^j \equiv A(X)B(X)\pmod{X^n+1}$。实质上，这等价于在 $X^n+1$ 的全部 $n$ 个单根 $\psi\omega^0,\psi\omega^1,\dots,\psi\omega^{n-1}$ 上直接求值并反演。 $\blacksquare$

#### 例 16.6（$\mathbb{F}_{17}[X]/(X^4+1)$ 上的四点负包裹卷积）

取 $p=17, n=4$，$A(X)=1+2X+3X^3$，$B(X)=2+X+4X^2+X^3$。先手算普通乘积 $A(X)B(X)=2+5X+6X^2+15X^3+5X^4+12X^5+3X^6$，将 $X^4\equiv -1$ 代入得模 $X^4+1$ 余式 $(-3,-7,3,15)\equiv (14,10,3,15)\pmod{17}$（对比普通循环卷积则把后三项相加，常数项变为 $2+5=7$）。现用命题 16.5：在 $\mathbb{F}_{17}^\times$ 中 $\psi=2$ 满足 $2^4=16\equiv -1$，故 $\omega=4$ 为本原 $4$ 次根。扭转得 $\tilde{a}=(1,4,0,7)$、$\tilde{b}=(2,2,16,8)$；四点 NTT 给出 $\widehat{\tilde{a}}=(12,6,7,13)$、$\widehat{\tilde{b}}=(11,13,8,10)$，逐点相乘模 $17$ 得 $(13,10,5,11)$；以 $\omega^{-1}=13$、$4^{-1}=13$ 逆变换并逐项乘 $\psi^{-j}\in(1,9,13,15)$，精确还原 $(14,10,3,15)$。在工程应用中，素数 $P=998\,244\,353=119\cdot 2^{23}+1$ 拥有原根 $g=3$，可直接支持长度高达 $2^{23}$ 的循环卷积与高达 $2^{22}$ 的负包裹卷积。

若待求的是整数环 ${\mathbb{Z}}[X]$ 上的精确卷积（系数可能超出单个 $32$ 位 NTT 素数），则需组合多个 NTT 模数并用**中国剩余定理**（Chinese Remainder Theorem, CRT）重建整数系数。

> [!IMPORTANT] 命题 16.7（多模数 CRT 整数卷积重建）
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

> [!IMPORTANT] 定理 16.8（Garner 混合基重构定理）
> 设 $p_1,\dots,p_k$ 两两互素，$M = \prod_{i=1}^k p_i$。给定余数 $r_i \in [0, p_i - 1]$（$i=1,\dots,k$），预先计算 $c_{ij} \coloneqq p_i^{-1}\bmod p_j$（$1\le i < j \le k$），并按如下递推生成混合基数字 $v_1,\dots,v_k$：
>
> $$
> v_1 \coloneqq r_1, \qquad
>   v_j \coloneqq \Bigl(r_j - \sum_{i=1}^{j-1} v_i \prod_{t=1}^{i-1} p_t\Bigr)\cdot \prod_{i=1}^{j-1} c_{ij} \pmod{p_j} \in [0, p_j - 1]
>   \quad (j = 2, \dots, k).
> $$
>
> 则 $u \coloneqq v_1 + v_2 p_1 + v_3 p_1 p_2 + \dots + v_k \prod_{t=1}^{k-1} p_t$ 恰好是满足 $u\equiv r_j\pmod{p_j}$（$\forall j$）且 $0\le u < M$ 的唯一整数，且求混合基数字只需单模数小整数运算，显式展开 $u$ 时须留足容纳 $M-1$ 的位数。

**证明.** 由归纳法核验范围：$0\le v_j \le p_j - 1$ 推出

$$
0 \le u \le \sum_{j=1}^k (p_j - 1)\prod_{t=1}^{j-1} p_t = \sum_{j=1}^k \Bigl(\prod_{t=1}^j p_t - \prod_{t=1}^{j-1} p_t\Bigr) = \prod_{t=1}^k p_t - 1 = M - 1.
$$

对任意 $j\in[k]$，模 $p_j$ 约简时凡 $i > j$ 的项均含因子 $p_j$ 而消去，只余 $\sum_{i=1}^{j-1} v_i\prod_{t=1}^{i-1} p_t + v_j \prod_{t=1}^{j-1} p_t$。将 $v_j$ 定义代入并用 $\bigl(\prod_{t=1}^{j-1} p_t\bigr)\bigl(\prod_{i=1}^{j-1} c_{ij}\bigr) \equiv 1\pmod{p_j}$，恰好抵消前 $j-1$ 项并留下 $r_j\pmod{p_j}$。由 CRT 唯一性，$u$ 为唯一解。 $\blacksquare$

> [!WARNING] FFT / NTT 实现中的四类常见陷阱
> 1. **未补零导致的循环混叠**：两个 $n$ 项多项式若直接作 $n$ 点 NTT，次数 $\ge n$ 的高次项会按 $X^n \equiv 1$ 折回覆盖低次项；普通卷积务必补零至满足 $N\ge n_a+n_b-1$ 的最小 $2$ 的幂。
> 2. **混淆本原根与普通单位根**：若素数 $p$ 满足 $2^s \nmid (p-1)$，则 $\mathbb{F}_p^\times$ 中不存在本原 $2^s$ 次根。即使 $n=2^s\mid(p-1)$，若 $g$ 非原根，取 $\omega = g^{(p-1)/n}$ 也可能导致 $\omega^{n/2}\neq -1$，使正交反演失效。
> 3. **中间乘积溢出与负余数**：在 $64$ 位无符号整数下直接算 `a * b % P`（$P\approx 10^9$）安全，两个 $30$ 位素数之积也只需至多 $60$ 位。合并三个 $30$ 位模数时可用 `u128` 容纳至多 $90$ 位的乘积；蝶形减法须写 `(u + MOD - v) % MOD` 防止无符号下溢。
> 4. **忽略单模数容量上限 $M > 2B$**：如命题 16.7 所示，用单个素数重建带符号整数卷积若出现 $|c_m|\ge P/2$，居中恢复可能给出错误的符号或数值；此时必须采用多模数 CRT（Garner 算法）扩容。

## 16.3 形式幂级数 Newton 求逆、带余除法与多点求值

设 $M(n)$ 表示在域 $\mathbb{F}$ 上计算两个次数 $<n$ 多项式乘积的算术运算数，按惯例取 $M(n)/n$ 非降且 $M(2n)=O(M(n))$。下文的 $O(n\log n)$ 乘法界均假设域中具有所需的变换长度和本原单位根。借助第 1 章的形式幂级数结构与 Newton 迭代，一整族看似 $O(n^2)$ 的代数操作均可压至近线性时间。

> [!IMPORTANT] 定理 16.9（多项式 Newton 求逆与带余除法）
> 1. **形式逆元**：设 $A(X)\in\mathbb{F}[X]$ 满足常数项 $a_0 \neq 0$。从 $B_0(X) \coloneqq a_0^{-1}$ 出发作倍增迭代
>
> $$
> B_{k+1}(X) \coloneqq B_k(X)\bigl(2 - A(X)B_k(X)\bigr) \bmod X^{2^{k+1}}
>     \qquad (k = 0, 1, \dots),
> $$
>
>   则恒有 $A(X)B_k(X) \equiv 1\pmod{X^{2^k}}$，在 $O(M(n))$ 时间内算得 $A^{-1}\bmod X^n$。
> 2. **快速带余除法**：设 $A(X), B(X)\in\mathbb{F}[X]$（$\deg A = n \ge m = \deg B,\ B\neq 0$），记反序多项式 $\mathrm{rev}_d(P)(X) \coloneqq X^d P(X^{-1})$。写 $A = QB + R$（$\deg R < m$），则商式满足
>
> $$
> \mathrm{rev}_{n-m}(Q)(X) \equiv \mathrm{rev}_n(A)(X)\cdot \bigl(\mathrm{rev}_m(B)(X)\bigr)^{-1} \pmod{X^{n-m+1}},
> $$
>
>   故商式 $Q$ 与余式 $R = A - QB$ 均可在 $O(M(n))$ 时间内精确求出。

**证明.** (1) 归纳：$k=0$ 时 $A B_0 = a_0 a_0^{-1} + O(X) \equiv 1\pmod X$。假设 $A B_k \equiv 1\pmod{X^{2^k}}$，则 $(1 - A B_k)^2 \equiv 0\pmod{X^{2^{k+1}}}$，展开得

$$
1 - A B_{k+1} \equiv 1 - A B_k(2 - A B_k) = (1 - A B_k)^2 \equiv 0 \pmod{X^{2^{k+1}}}.
$$

第 $k$ 步乘法规模为 $2^{k+1}$，由 $M(n)$ 的超线性性总开销为 $\sum_{k=0}^{\lceil\log_2 n\rceil-1} O(M(2^{k+1})) = O(M(n))$。

(2) 在 $A(X) = Q(X)B(X) + R(X)$ 中代 $X\mapsto X^{-1}$ 并同乘 $X^n$：

$$
\mathrm{rev}_n(A)(X) = \mathrm{rev}_{n-m}(Q)(X)\,\mathrm{rev}_m(B)(X) + X^{n-m+1}\mathrm{rev}_{m-1}(R)(X).
$$

因 $\deg B = m$，故 $\mathrm{rev}_m(B)(0) = b_m \neq 0$（首项系数非零），存在模 $X^{n-m+1}$ 的唯一形式逆。两端模 $X^{n-m+1}$ 即消去余式项，调用 (1) 求逆并乘以 $\mathrm{rev}_n(A)$ 恢复 $\mathrm{rev}_{n-m}(Q)$，再反转即得 $Q$ 与 $R = A - QB$。 $\blacksquare$

> [!IMPORTANT] 定理 16.10（子乘积树多点求值与快速插值）
> 给定次数 $<n$ 的多项式 $F\in\mathbb{F}[X]$ 与 $n$ 个互异求值点 $\alpha_0,\dots,\alpha_{n-1}\in\mathbb{F}$：
>
> 1. **多点求值**：自底向上构造二叉树，叶节点为 $M_i(X) = X - \alpha_i$，内部节点为左右子式之积。自顶向下沿树传递余式 $F_v \coloneqq F \bmod M_v$（调用定理 16.9(2)），到达叶节点即得 $F(\alpha_i) = F\bmod(X-\alpha_i)$，总时间 $O(M(n)\log n) = O(n\log^2 n)$。
> 2. **快速 Lagrange 插值**：给定值 $y_0,\dots,y_{n-1}\in\mathbb{F}$，记根节点 $M(X) = \prod_{i=0}^{n-1}(X-\alpha_i)$。由 $M'(\alpha_i) = \prod_{j\neq i}(\alpha_i - \alpha_j)$，用 (1) 一次多点求值算出全部 $w_i \coloneqq M'(\alpha_i)^{-1} y_i$，再自底向上按 $\frac{P_L}{M_L} + \frac{P_R}{M_R} = \frac{P_L M_R + P_R M_L}{M_L M_R}$ 合并分子，总时间亦为 $O(M(n)\log n) = O(n\log^2 n)$。

（上述算法直接为第 17 章 Reed–Solomon 码编译与第 18 章 R1CS/QAP 约束多项式插值提供近线性引擎。）

## 16.4 算法实现：Rust 迭代 NTT 与负包裹卷积

本节用零外部依赖 Rust 2021 在模 $P=998\,244\,353$（原根 $g=3$）上实现原地迭代位反转 NTT 与 $n$ 点 $\psi$-扭转负包裹卷积（素性判定与分解算法已迁至卷六第 5 章）。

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
    if a.is_empty() || b.is_empty() { return vec![]; }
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
    assert!(n == b.len() && n.is_power_of_two() && n <= (1 << 22));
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

> [!NOTE] 多维视角与跨卷贯通：求值、卷积与代数算术引擎
> 1. **与复分析 FFT 及数论的协同**：本卷取有限域正指数 $\omega^{+jk}$ 服务精确无误差多项式运算与环格密码（第 19 章）；卷十第 6 章讨论复平面负指数 FFT 与数值谱方法；素性判定（Miller–Rabin / AKS）、整数分解（Pollard-$\rho$ / GNFS）与离散对数已归口至卷六第 5 章。
> 2. **与编码、零知识证明和形式幂级数的衔接**：定理 16.9 的 Newton 求逆支撑第 1 章 $\exp/\log$ 形式级数计算；定理 16.10 的子乘积树多点求值与快速插值直接支撑第 17 章 Reed–Solomon 编解码与第 18 章 QAP 多项式构建。

## 本章习题

1. **16.1** **[基础]**  验证 $\psi=2$ 在 $\mathbb{F}_{17}^\times$ 中的乘法阶为 $8$、$\omega=4$ 的阶为 $4$，手算向量 $(1,2,0,3)$ 以 $\omega=4$ 作 $4$ 点 NTT 及其反演；并说明计算一个 $5$ 次多项式与一个 $6$ 次多项式的普通乘积，至少需要补零到多大的 $2$ 的幂长度。
2. **16.2** **[进阶]**  针对命题 16.7，构造一个违反 $M>2B$ 导致带符号整数恢复失败的具体反例；再对两模数 $M=p_1 p_2$（$\gcd(p_1,p_2)=1$），推导无须对 $M$ 取模的 Garner 重建公式 $u = r_1 + p_1\bigl((r_2-r_1)p_1^{-1}\bmod p_2\bigr)$ 并证明其落在 $[0, p_1 p_2-1]$ 且满足同余条件。
3. **16.3** **[基础]**  设 $m = 3$，$P = 7$，验证 $\zeta = 3$ 是 $\mathbb{F}_7^\times$ 的本原 $6$ 次单位根（$\omega = \zeta^2 = 2$ 为本原 $3$ 次根）。按命题 16.4（Bluestein chirp-$z$ 恒等式）手算向量 $a = (1, 2, 4)$ 的 $3$ 点 NTT $\widehat{a}$，并直接代入定义 $\widehat{a}_k = \sum_{j=0}^2 a_j 2^{jk}\bmod 7$ 核对结果。
4. **16.4** **[进阶]**  对形式幂级数 $A(X) = 1 - X - X^2 \in \mathbb{F}_{998244353}[[X]]$，按定理 16.9(1) 从 $B_0(X) = 1$ 出发手动执行 $k = 0, 1, 2$ 三步 Newton 倍增迭代求出 $B_3(X) \equiv A(X)^{-1} \pmod{X^8}$，并验证所得系数恰为 Fibonacci 数列 $F_1,\dots,F_8$（即 $1, 1, 2, 3, 5, 8, 13, 21$）。
5. **16.5** **[挑战]**  证明若 $A(X)\in\mathbb{F}[X]$（$\mathrm{char}(\mathbb{F}) = 0$ 或 $\mathrm{char}(\mathbb{F}) > n$）且 $A(0) = 1$，则可借助定理 16.9(1) 在 $O(M(n))$ 时间内计算形式指数 $\exp(A(X) - 1) \bmod X^n$：写出基于 $\log G = A - 1$ 的二次收敛 Newton 迭代 $G_{k+1} \equiv G_k(A - \log G_k)\pmod{X^{2^{k+1}}}$（其中 $\log G = \int (G'/G)\,\mathrm{d} X$，末步精度截至 $X^n$），证明每步误差精度翻倍并分析总运算量为 $O(M(n))$。
6. **16.6** **[编程]**  扩展第 16.4 节的 Rust 代码，实现基于定理 16.9(1) 的模 $P=998\,244\,353$ 多项式 Newton 求逆函数 `poly_inv`，并在如下测试上断言验证：(a) $A(X) = 1 - X - X^2$ 求逆至 $X^{16}$ 精准输出前 $16$ 项 Fibonacci 数；(b) 对随机 $n=16$ 次多项式 $R(X)$（$R(0)=1$），断言 $R(X)\cdot R^{-1}(X) \equiv 1 \pmod{X^{16}}$；(c) 在 $n=8$ 处验证 `negacyclic_mul` 与朴素 $O(n^2)$ 模 $X^8+1$ 乘法完全一致。
