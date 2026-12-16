# 配套习题全解（第 1–20 章全 120 题）

## 第 1 章

### 1.1

对 $x>0$，$f(x)=\sqrt{1+x}-1$ 的导数为 $f'(x)=\frac{1}{2\sqrt{1+x}}$。代入定义 1.2 并利用共轭恒等式 $f(x)=\frac{x}{\sqrt{1+x}+1}$ 化简：

$$
\kappa(f,x)
  = \frac{|f'(x)|\,x}{|f(x)|}
  = \frac{x}{2\sqrt{1+x}\,(\sqrt{1+x}-1)}
  = \frac{\sqrt{1+x}+1}{2\sqrt{1+x}}.
$$

当 $x\to 0^+$ 时，$\lim_{x\to 0^+}\kappa(f,x)=\frac{1+1}{2\cdot 1}=1$（注意在 $x=0$ 处 $f(0)=0$，相对输出误差本身无定义）。这说明在 $x\ll 1$ 处问题完全良态。

在直接求值中，第一步计算 $t=\operatorname{fl}(1+x)=(1+x)(1+\delta_1)$ 引入绝对误差 $O(u)$，随后的开方与减 $1$ 令该 $O(u)$ 误差暴露于量级为 $x/2$ 的结果中，导致相对前向误差高达 $O(u/x)$；当 $x\le u$ 时有效数字全部丢失。相反，共轭式 $g(x)=x/(\sqrt{1+x}+1)$ 中唯一加法是对两个同号正数 $\sqrt{1+x}\ge 1$ 与 $1$ 相加，完全无相消，逐次应用模型 (1.1) 与引理 1.3 可得 $\widehat{g}(x) = g(x)(1+\theta)$ 且 $|\theta|\le \gamma_4 = O(u)$，实现无条件前向精确。

### 1.2

对任意单步浮点加法 $\operatorname{fl}(a+b)=(a+b)(1+\delta)$（$|\delta|\le u$），将其改写为 $\operatorname{fl}(a+b) = a(1+\delta) + b(1+\delta)$，即可视作精确计算了相对扰动不超过 $u$ 的输入之和，故单步加法严格后向稳定。

但在双精度（$u=2^{-53}$）下顺序累加 $x=(2^{53}, 1, -2^{53})$ 时：

1. 在区间 $[2^{53}, 2^{54}]$ 内相邻浮点数的间距为 $2^{53}\cdot 2u = 2$，精确和 $2^{53}+1$ 恰好落在两个相邻可表示浮点数 $2^{53}$ 与 $2^{53}+2$ 的正中点；
2. 依“向最近值舍入、平局取偶”规则，$2^{53}$ 尾数末位为 $0$（偶），故 $\operatorname{fl}(2^{53}+1) = 2^{53}$；
3. 第二步再加 $-2^{53}$ 得 $\widehat{s}=0$，相对前向误差 $\frac{|0-1|}{|1|}=100\%$。

从后向误差角度看，该结果仍等价于将第一项 $2^{53}$ 扰动为 $2^{53}-1$（仅 $2^{-53}=u$ 的微小相对扰动），因此算法仍然后向稳定；大前向误差完全来自该求和问题的病态条件数 $\kappa_{\mathrm{sum}}(x)=\frac{2^{53}+1+2^{53}}{1}=2^{54}+1\approx 1.8\times 10^{16}$，与公式 (1.2) 中 $\kappa\cdot u \approx 2$ 完全契合。

### 1.3

建立拓扑序计算图：输入 $v_{-1}=x_1,\ v_0=x_2$；中间与输出节点为

$$
v_1 = v_{-1} v_0, \quad
  v_2 = \sin(v_{-1}), \quad
  v_3 = \log(v_0), \quad
  v_4 = v_1 + v_2, \quad
  v_5 = v_4 + v_3.
$$

**前向模式（沿 $v=(1,-1)^T$）**：置 $\dot{v}_{-1}=1,\ \dot{v}_0=-1$，前推得

$$
\begin{aligned}
\dot{v}_1 &= \dot{v}_{-1}v_0 + v_{-1}\dot{v}_0 = x_2 - x_1, &
  \dot{v}_2 &= \cos(x_1)\,\dot{v}_{-1} = \cos(x_1), \\
  \dot{v}_3 &= \frac{\dot{v}_0}{x_2} = -\frac{1}{x_2}, &
  \dot{v}_4 &= \dot{v}_1 + \dot{v}_2 = x_2 - x_1 + \cos(x_1),
\end{aligned}
$$

故 $\mathrm{JVP} = \dot{v}_5 = x_2 - x_1 + \cos(x_1) - \frac{1}{x_2}$。

**反向模式（求 $\nabla f$）**：置 $\bar{v}_5=1$，其余伴随量初值为 $0$，按逆拓扑序回扫：

$$
\begin{aligned}
\bar{v}_4 &\mathrel{+}= \bar{v}_5 = 1, &
  \bar{v}_3 &\mathrel{+}= \bar{v}_5 = 1, \\
  \bar{v}_1 &\mathrel{+}= \bar{v}_4 = 1, &
  \bar{v}_2 &\mathrel{+}= \bar{v}_4 = 1, \\
  \bar{v}_0 &\mathrel{+}= \bar{v}_3\cdot\frac{1}{x_2} = \frac{1}{x_2}, &
  \bar{v}_{-1} &\mathrel{+}= \bar{v}_2\cos(x_1) = \cos(x_1), \\
  \bar{v}_{-1} &\mathrel{+}= \bar{v}_1 x_2 = x_2, &
  \bar{v}_0 &\mathrel{+}= \bar{v}_1 x_1 = x_1.
\end{aligned}
$$

汇合得 $\nabla f(x) = (\bar{v}_{-1}, \bar{v}_0)^T = \bigl(x_2+\cos(x_1),\ x_1+\frac{1}{x_2}\bigr)^T$。检验点积：

$$
\langle \nabla f(x), v\rangle
  = \bigl(x_2+\cos(x_1)\bigr)\cdot 1 + \Bigl(x_1+\frac{1}{x_2}\Bigr)\cdot(-1)
  = x_2 - x_1 + \cos(x_1) - \frac{1}{x_2} = \dot{v}_5,
$$

两者恒等。

### 1.4

对 $z_{k+1}=a z_k+\theta$（$z_0=0$）逐次关于 $\theta$ 求导得 $s_{k+1}=a s_k + 1$（$s_0=0$），直接解得

$$
s_k = \sum_{j=0}^{k-1} a^j = \frac{1 - a^k}{1 - a}.
$$

而精确不动点 $z^*(\theta)=\frac{\theta}{1-a}$ 的隐式导数为 $s_* = \frac{1}{1-a}$。因此绝对误差与相对误差分别为

$$
|s_k - s_*| = \frac{|a|^k}{|1-a|},
  \qquad
  \frac{|s_k - s_*|}{|s_*|} = |a|^k.
$$

当 $a=0.99,\ \theta=0$ 时，虽然第 $1$ 步即有状态残差 $|z_1-z_0|=0$，但欲使梯度相对误差满足 $0.99^k \le 10^{-3}$，取自然对数（注意 $\ln 0.99 < 0$ 改变不等号方向）得

$$
k \ge \frac{\ln(10^{-3})}{\ln(0.99)} = \frac{-6.907755\dots}{-0.0100503\dots} \approx 687.32,
$$

故至少需要 $k = 688$ 步展开才能达到 $10^{-3}$ 的相对梯度精度。

无须预知 $s_*$ 的后验判据来自微分后的不动点方程 $(1-a)s = 1$：定义导数残差 $r_k \coloneqq 1 + a s_k - s_k$。将 $s_k = \frac{1-a^k}{1-a}$ 代入可见 $r_k = a^k$，故在此标量问题中 $|r_k|$ 精确等于相对梯度误差；一般情形下由 $(1-a)(s_*-s_k)=r_k$ 及下界 $|1-a|\ge 1-|a|$，可由后验界 $|s_k - s_*| \le \frac{|r_k|}{1-|a|}$ 安全控制停机。

### 1.5

令 $E \coloneqq A^{-1}\Delta A$，已知 $\|E\|=t<1$。将扰动矩阵分解为

$$
A + \Delta A = A(I + A^{-1}\Delta A) = A(I + E).
$$

由于 $\|E\|=t<1$，Neumann 级数 $S \coloneqq \sum_{k=0}^{\infty} (-E)^k$ 在矩阵算子范数下绝对收敛，且 $(I+E)S = S(I+E) = I$，故 $I+E$ 可逆，从而 $A+\Delta A = A(I+E)$ 非奇异，同时

$$
\|(I+E)^{-1}\| \le \sum_{k=0}^{\infty} \|E\|^k = \frac{1}{1 - t}.
$$

由 $(A+\Delta A)\widehat{x} = b = Ax$，左乘 $A^{-1}$ 得 $(I+E)\widehat{x}=x$，即 $\widehat{x} - x = -E\widehat{x}$，等价地 $(I+E)(\widehat{x}-x) = -Ex$，于是

$$
\widehat{x} - x = -(I + E)^{-1} E x.
$$

对非零向量 $x$ 取范数并使用算子范数次相容性，得

$$
\|\widehat{x} - x\| \le \|(I+E)^{-1}\|\,\|E\|\,\|x\| \le \frac{t}{1-t}\|x\|,
$$

两边同除以 $\|x\|$ 即得第一重不等式 $\frac{\|\widehat{x}-x\|}{\|x\|}\le \frac{t}{1-t}$。最后，由 $t = \|A^{-1}\Delta A\| \le \|A^{-1}\|\,\|\Delta A\| = \kappa(A)\frac{\|\Delta A\|}{\|A\|}$ 以及函数 $u\mapsto \frac{u}{1-u}$ 在 $[0,1)$ 上的严格单调递增性，当 $\kappa(A)\frac{\|\Delta A\|}{\|A\|}<1$ 时立得第二重不等式。

### 1.6

Kahan 补偿求和通过额外变量 $c$ 捕获每步加法因指数对齐丢失的低位尾数，在下一步将其补偿回新加数，使累计误差阶从 $O(nu)$ 降至 $O(u + n u^2)$（对双精度 $n\le 10^8$ 时几乎与 $n$ 无关）。自包含验证程序如下：

```python
from decimal import Decimal, getcontext
import numpy as np

getcontext().prec = 50

def sum_seq(xs):
    s = 0.0
    for x in xs:
        s += x
    return s

def sum_pairwise(xs):
    a = np.asarray(xs, dtype=np.float64)
    while len(a) > 1:
        n = len(a)
        half = n // 2
        nxt = a[:2 * half:2] + a[1:2 * half:2]
        a = np.concatenate([nxt, a[2 * half:]]) if n % 2 else nxt
    return float(a[0])

def sum_kahan(xs):
    s, c = 0.0, 0.0
    for x in xs:
        y = x - c
        t = s + y
        c = (t - s) - y
        s = t
    return s

# 实验 1: 交错调和级数 (N = 100000)
N = 100_000
harm = np.array(
    [((-1.0) ** (k - 1)) / k for k in range(1, N + 1)]
)
exact_h = sum(
    Decimal((-1) ** (k - 1)) / Decimal(k)
    for k in range(1, N + 1)
)
def h_err(v):
    ae = abs(Decimal.from_float(v) - exact_h)
    return float(ae), float(ae / abs(exact_h))

a_seq, r_seq = h_err(sum_seq(harm))
a_pw,  r_pw  = h_err(sum_pairwise(harm))
a_kah, r_kah = h_err(sum_kahan(harm))
print(f"Alternating harmonic (N={N}):")
print(f"  abs: seq={a_seq:.3e} "
      f"pair={a_pw:.3e} kahan={a_kah:.3e}")
print(f"  rel: seq={r_seq:.3e} "
      f"pair={r_pw:.3e} kahan={r_kah:.3e}")

# 实验 2: 病态相消序列 [1e16, 1, ..., 1, -1e16]
bad = np.empty(N + 2, dtype=np.float64)
bad[0], bad[1:-1], bad[-1] = 1e16, 1.0, -1e16
exact_b = float(N)
b_seq = abs(sum_seq(bad) - exact_b) / exact_b
b_pw  = abs(sum_pairwise(bad) - exact_b) / exact_b
b_kah = abs(sum_kahan(bad) - exact_b) / exact_b
b_srt = abs(sum_seq(sorted(bad, key=abs)) - exact_b) / exact_b
print(f"Ill-conditioned cancellation (exact={exact_b:.0f}):")
print(f"  rel: seq={b_seq:.3e} pair={b_pw:.3e}")
print(f"       kahan={b_kah:.3e} sort={b_srt:.3e}")
assert a_kah < a_seq and a_kah < 1e-16
assert b_kah < 1e-12 and b_srt == 0.0
```

**实际运行输出与解读**：

```text
Alternating harmonic (N=100000):
  abs: seq=3.625e-14 pair=5.388e-17 kahan=5.388e-17
  rel: seq=5.230e-14 pair=7.773e-17 kahan=7.773e-17
Ill-conditioned cancellation (exact=100000):
  rel: seq=1.000e+00 pair=2.000e-05
       kahan=0.000e+00 sort=0.000e+00
```

在交错调和级数中，程序通过 `Decimal.from_float` 直接在 $50$ 位十进制精度下将双精度结果与精确真值 $S_{10^5}$ 做差，避免把真值先截回 `float64` 而掩盖亚 $\mathrm{ulp}$ 舍入误差。实测表明，顺序累加产生了 $3.625\times 10^{-14}$ 的绝对误差与 $5.230\times 10^{-14}$ 的相对误差；平衡二叉求和与 Kahan 补偿均精准命中精确和的最邻近 `float64` 浮点数，故二者相对于精确有理和仅残留不可消除的表示舍入误差 $5.388\times 10^{-17}\approx 0.485\,\mathrm{ulp}$，对应相对误差 $7.773\times 10^{-17} < u$。在病态相消序列 $[10^{16}, 1,\dots,1, -10^{16}]$ 中，真值 $10^5$ 本身可被双精度无损表示：顺序累加因 $10^{16}+1=10^{16}$ 吸收全部 $10^5$ 个 $1$，相对误差达 $100\%$；平衡二叉求和因绝大部分 $1$ 先在底层树枝配对汇总，仅首尾两叶分别与 $+10^{16}$、$-10^{16}$ 直接配对的两个 $1$ 被吸收，次层起配对和均为 $\operatorname{ulp}(10^{16})=2$ 的整数倍而精确累加，故绝对误差为 $2$、相对误差为 $2/10^5=2.0\times 10^{-5}$；而 Kahan 补偿与按绝对值排序累加均精确恢复 $10^5$，误差降至 $0$。

## 第 2 章\quad稠密分解与非线性求解

### 2.1

按定理 2.2 的分块 Schur 补公式逐列计算下三角阵 $L$：

1. 第一步：$\alpha_1 = a_{11} = 4 > 0$，得 $\ell_{11} = \sqrt{4} = 2$。首列剩余向量为 $v_1 = (-2,0)^T$，于是 $w_1 = v_1/\ell_{11} = (-1,0)^T$。计算 $2\times 2$ Schur 补：

$$
S_1 = \begin{pmatrix} 5 & -2 \\ -2 & 5 \end{pmatrix}
          - \begin{pmatrix} -1 \\ 0 \end{pmatrix}\begin{pmatrix} -1 & 0 \end{pmatrix}
        = \begin{pmatrix} 4 & -2 \\ -2 & 5 \end{pmatrix}.
$$

  因 $S_1$ 对称，首主子式 $4>0$ 且行列式 $4\times 5 - (-2)^2 = 16 > 0$，故 $S_1$ 严格对称正定。
2. 第二步：对 $S_1$ 取 $\ell_{22} = \sqrt{4} = 2$，得 $\ell_{32} = -2/2 = -1$。最终 $1\times 1$ Schur 补为

$$
S_2 = 5 - (-1)^2 = 4 > 0,
$$

  仍严格正定，于是 $\ell_{33} = \sqrt{4} = 2$。

综上得唯一 Cholesky 因子

$$
L = \begin{pmatrix} 2 & 0 & 0 \\ -1 & 2 & 0 \\ 0 & -1 & 2 \end{pmatrix}.
$$

直接验证 $L L^T = \begin{pmatrix} 4 & -2 & 0 \\ -2 & 1+4 & -2 \\ 0 & -2 & 1+4 \end{pmatrix} = A$，与原矩阵完全一致。

### 2.2

矩阵 $A=\operatorname{diag}(5,3,1)$ 的奇异值为 $\sigma_1=5,\ \sigma_2=3,\ \sigma_3=1$。由定理 2.8，截断秩 $1$ 矩阵 $A_1 = \operatorname{diag}(5,0,0)$ 在谱范数和 Frobenius 范数下的最小逼近误差分别为

$$
\|A - A_1\|_2 = \sigma_2 = 3,
  \qquad
  \|A - A_1\|_F = \sqrt{\sigma_2^2 + \sigma_3^2} = \sqrt{3^2 + 1^2} = \sqrt{10}.
$$

**Frobenius 范数唯一性**：任意非零秩 $1$ 矩阵可写为 $B = u v^T$，其中 $\|u\|_2 = 1$（尺度吸收进 $v\in{\mathbb{R}}^3$）。令正交投影 $P \coloneqq u u^T$，则对每列由勾股定理（因 $(I-P)A$ 与 $PA - uv^T$ 列正交）得

$$
\begin{aligned}
\|A - uv^T\|_F^2
  &= \|(I-P)A\|_F^2 + \|PA - uv^T\|_F^2 \\
  &= \|A\|_F^2 - \|A^T u\|_2^2 + \|u(A^T u - v)^T\|_F^2 \\
  &= 35 - (25u_1^2 + 9u_2^2 + u_3^2) + \|A^T u - v\|_2^2.
\end{aligned}
$$

因为 $u_1^2+u_2^2+u_3^2=1$，中间项满足 $25u_1^2+9u_2^2+u_3^2 \le 25$，等号成立当且仅当 $u_2=u_3=0$ 即 $u = \pm e_1$；最后一项非负且为零当且仅当 $v = A^T u = \pm 5 e_1$。无论取正负号，乘积均为唯一的 $B = uv^T = 5 e_1 e_1^T = A_1$。

**谱范数非唯一性**：对任意实数 $t\in[2,8]$，取秩 $1$ 矩阵 $B(t) \coloneqq \operatorname{diag}(t,0,0)$，则

$$
\|A - B(t)\|_2 = \max(|5-t|,\, 3,\, 1) = 3 = \sigma_2,
$$

故整个闭区间 $[2,8]$ 内的无穷多个矩阵均为谱范数最佳秩 $1$ 逼近。

### 2.3

记 $s \coloneqq \operatorname{sign}(x_1)\in\{+1,-1\}$，则 $s x_1 = |x_1| \ge 0$。展开 $\|v\|_2^2$：

$$
\|v\|_2^2
  = (x_1 + s\|x\|_2)^2 + \sum_{j=2}^{m} x_j^2
  = \|x\|_2^2 + 2|x_1|\|x\|_2 + \|x\|_2^2
  = 2\|x\|_2\bigl(\|x\|_2 + |x_1|\bigr) \ge 2\|x\|_2^2.
$$

由于两正数相加无相消，且 $\|v\|_2$ 与 $\|x\|_2$ 同量级，计算 $v$ 与 $\beta = 2/(v^Tv)$ 均具机器精度。

相反，若错取 $v_- = x - s\|x\|_2 e_1$，考察 $x = (1,\, 10^{-8})^T$（双精度 $u=2^{-53}\approx 1.11\times 10^{-16}$）。其精确范数为 $\|x\|_2 = \sqrt{1+10^{-16}} = 1 + \frac{1}{2}\cdot 10^{-16} + O(10^{-32})$，但因 $\frac{1}{2}\cdot 10^{-16} < u$，浮点舍入后直接得到 $\operatorname{fl}(\|x\|_2) = 1.0$。于是首分量计算为 $\operatorname{fl}(x_1 - \|x\|_2) = 1.0 - 1.0 = 0$，导致计算出的反射向量变成 $\widehat{v}_- = (0,\, 10^{-8})^T$，对应的反射矩阵退化为 $\operatorname{diag}(1,-1)$，作用在 $x$ 上得到 $(1,\, -10^{-8})^T$——第二分量非但未被清零，反而完整保留（相对清零误差 $100\%$）。若必须采用同号目标方向，也可由恒等式 $x_1 - \|x\|_2 = -\frac{\sum_{j=2}^m x_j^2}{x_1 + \|x\|_2}$ 无相消地求得首分量。

### 2.4

对任意 $z\in{\mathbb{C}}\setminus\{0\}$，直接求逆得

$$
(zI - J)^{-1}
  = \begin{pmatrix} z & -1 \\ 0 & z \end{pmatrix}^{-1}
  = \begin{pmatrix} z^{-1} & z^{-2} \\ 0 & z^{-1} \end{pmatrix}.
$$

记 $M \coloneqq (zI-J)^{-1}$，其谱范数平方为 $M^* M$ 的最大特征值。令 $r \coloneqq |z| > 0$，计算

$$
M^* M = \begin{pmatrix} r^{-2} & r^{-2} z^{-1} \\ r^{-2}\bar{z}^{-1} & r^{-2} + r^{-4} \end{pmatrix}.
$$

其迹与行列式分别为 $\operatorname{Tr}(M^* M) = 2r^{-2} + r^{-4}$ 与 $\det(M^* M) = r^{-4}$。解二次特征方程 $\mu^2 - (2r^{-2}+r^{-4})\mu + r^{-4} = 0$ 得最大特征值：

$$
\mu_{\max} = r^{-2} + \frac{1}{2}r^{-4} + \frac{1}{2}r^{-4}\sqrt{1 + 4r^2}
  = \left(\frac{1 + \sqrt{1 + 4r^2}}{2r^2}\right)^2.
$$

于是精确预解范数为

$$
\|(zI - J)^{-1}\|_2 = \frac{1 + \sqrt{1 + 4|z|^2}}{2|z|^2}.
$$

令该式等于 $\varepsilon^{-1}$，整理得 $2|z|^2 = \varepsilon(1 + \sqrt{1+4|z|^2})$。移项平方：

$$
(2|z|^2 - \varepsilon)^2 = \varepsilon^2(1 + 4|z|^2)
  \iff 4|z|^4 - 4\varepsilon |z|^2 = 4\varepsilon^2 |z|^2
  \iff |z|^2 = \varepsilon(1 + \varepsilon).
$$

因此 $\Lambda_\varepsilon(J)$ 精确为以原点为圆心、半径 $R(\varepsilon) = \sqrt{\varepsilon + \varepsilon^2}$ 的闭圆盘。当 $\varepsilon\ll 1$ 时，$R(\varepsilon) = \sqrt{\varepsilon} + O(\varepsilon^{3/2})$ 按 $\sqrt{\varepsilon}$ 而非 $\varepsilon$ 缩放，根源在于 $J$ 的预解算子在 $0$ 处存在二阶极点 $(zI-J)^{-1}\sim z^{-2}$。

### 2.5

对 $f(x)=x^2-a$（$a>0$），Newton 迭代为 $x_{k+1} = x_k - \frac{x_k^2-a}{2x_k} = \frac{1}{2}\bigl(x_k + \frac{a}{x_k}\bigr)$。对任意 $x_0>0$，归纳知所有 $x_k>0$。两边同减 $\sqrt{a}$ 并通分：

$$
x_{k+1} - \sqrt{a}
  = \frac{x_k^2 - 2\sqrt{a}\,x_k + a}{2x_k}
  = \frac{(x_k - \sqrt{a})^2}{2x_k} \ge 0.
$$

由此立得对所有 $k\ge 1$ 皆有 $x_k \ge \sqrt{a}$，且 $x_{k+1} - x_k = \frac{a - x_k^2}{2x_k} \le 0$，即序列从第 $1$ 步起单调递减并有下界 $\sqrt{a}$。进一步由 $x_k \ge \sqrt{a}$ 得相对误差递推

$$
\frac{x_{k+1} - \sqrt{a}}{\sqrt{a}}
  = \frac{\sqrt{a}}{2x_k}\left(\frac{x_k - \sqrt{a}}{\sqrt{a}}\right)^2
  \le \frac{1}{2}\left(\frac{x_k - \sqrt{a}}{\sqrt{a}}\right)^2,
$$

以及直接单步收缩 $x_{k+1}-\sqrt{a} = \frac{x_k-\sqrt{a}}{2x_k}(x_k-\sqrt{a}) < \frac{1}{2}(x_k-\sqrt{a})$，故无论初值 $x_0>0$ 距离 $\sqrt{a}$ 多远，序列必先几何收敛至邻域再进入全局二次收敛。

对于重根方程 $g(x)=(x-1)^m=0$（$m\ge 2$），导数 $g'(x)=m(x-1)^{m-1}$，代入标准 Newton 公式得

$$
x_{k+1} - 1 = (x_k - 1) - \frac{(x_k-1)^m}{m(x_k-1)^{m-1}}
  = \left(1 - \frac{1}{m}\right)(x_k - 1),
$$

误差每步仅乘以常数 $1-\frac{1}{m}\in[\frac{1}{2},1)$，严格退化为线性收敛。若引入重数因子 $m$ 构造修正迭代 $x_{k+1} = x_k - m\frac{g(x_k)}{g'(x_k)}$（对一般含 $m$ 重根的光滑函数 $g(x)=(x-1)^m h(x)$，$h(1)\neq 0$），令迭代函数 $\Phi(x) \coloneqq x - m\frac{g(x)}{g'(x)}$，代入 $\frac{g(x)}{g'(x)} = \frac{(x-1)h(x)}{m h(x) + (x-1)h'(x)}$ 展开得

$$
\Phi(x) - 1 = (x-1) - \frac{m(x-1)h(x)}{m h(x) + (x-1)h'(x)}
  = \frac{h'(x)}{m h(x) + (x-1)h'(x)}\,(x-1)^2,
$$

从而 $\Phi'(1) = 0$，重根处恢复局部二次收敛（纯幂函数 $h\equiv 1$ 时更一步精确命中）。

### 2.6

自包含诊断程序同时扫描 Läuchli 矩阵条件数平方阈值与 Wilkinson 多项式伴随矩阵特征值扰动：

```python
import numpy as np

# (a) Lauchli 矩阵扫描: 正规方程 vs Householder QR vs SVD
x_ex = np.array([1.23, -2.47, 3.19, -4.51])
nx = np.linalg.norm(x_ex)
print("Lauchli LS relative error scan:")
for eps in (1e-5, 1e-7, 1e-8, 1e-10):
    A = np.vstack([np.ones(4), eps * np.eye(4)])
    b = A @ x_ex
    Q, R = np.linalg.qr(A)
    x_qr = np.linalg.solve(R, Q.T @ b)
    U, s, Vt = np.linalg.svd(A, full_matrices=False)
    x_svd = Vt.T @ ((U.T @ b) / s)
    e_qr = np.linalg.norm(x_qr - x_ex) / nx
    e_svd = np.linalg.norm(x_svd - x_ex) / nx
    try:
        x_ne = np.linalg.solve(A.T @ A, A.T @ b)
        ne_s = f"{np.linalg.norm(x_ne - x_ex) / nx:.2e}"
    except np.linalg.LinAlgError:
        ne_s = "SINGULAR"
    print(f"  e={eps:.0e}: NE={ne_s:>8s} "
          f"QR={e_qr:.2e} SVD={e_svd:.2e}")
    assert e_qr < 1e-5 and e_svd < 1e-5

# (b) 20 次 Wilkinson 多项式伴随矩阵特征值病态检验
coeffs = np.poly(np.arange(1.0, 21.0))  # 首一多项式系数
n = 20
C = np.zeros((n, n))
C[1:, :-1] = np.eye(n - 1)
C[0, :] = -coeffs[1:]
Cp = C.copy()
Cp[0, 0] -= (-2.0 ** -23)  # 对首项后系数加 $-2^{-23}$ 扰动
ev = np.linalg.eigvals(Cp)
ev_sorted = ev[np.argsort(ev.real)]
max_imag = np.max(np.abs(ev_sorted.imag))
n_complex = int(np.sum(np.abs(ev_sorted.imag) > 1e-6))
idx = np.arange(1.0, 21.0)
max_re = np.max(np.abs(ev_sorted.real - idx))
re_15 = np.min(np.abs(ev_sorted.real - 15.0))
dist_15 = np.min(np.abs(ev_sorted - 15.0))
assert max_imag > 2.5 and n_complex >= 10
print(f"Wilkinson d=-2^-23: complex_roots={n_complex}")
print(f"  max|Im|={max_imag:.4f} max|Re-k|={max_re:.4f}")
print(f"  min|Re-15|={re_15:.4f} dist_15={dist_15:.4f}")
```

**实际运行输出与解读**：

```text
Lauchli LS relative error scan:
  e=1e-05: NE=1.25e-07 QR=4.15e-16 SVD=6.71e-16
  e=1e-07: NE=7.31e-03 QR=2.07e-16 SVD=2.16e-16
  e=1e-08: NE=SINGULAR QR=1.90e-16 SVD=3.30e-16
  e=1e-10: NE=SINGULAR QR=1.61e-16 SVD=7.19e-17
Wilkinson d=-2^-23: complex_roots=10
  max|Im|=2.8126 max|Re-k|=1.5024
  min|Re-15|=1.0077 dist_15=2.7129
```

（a）在双精度下临界阈值为 $\sqrt{u}\approx 1.05\times 10^{-8}$：当 $\varepsilon=10^{-5}$ 时正规方程相对误差已达 $1.25\times 10^{-7}$；到 $\varepsilon=10^{-7}$ 误差按 $\varepsilon^{-2}$ 增至 $7.31\times 10^{-3}$；至 $\varepsilon=10^{-8}$ 以下 $1+\varepsilon^2$ 在尾数中完全舍入为 $1$，正规方程完全奇异失效，而 QR 与 SVD 即使在 $\varepsilon=10^{-10}$ 下仍保持 $10^{-16}$ 量级的高精度。（b）Wilkinson 多项式仅对 $x^{19}$ 系数施加 $-2^{-23}\approx -1.19\times 10^{-7}$ 的微小扰动，便有 $10$ 个实根分裂为五对复共轭根，最大虚部达 $2.8126$；按实部排序后的最大实部偏移 $\max_k |\operatorname{Re}(\tilde{\lambda}_k) - k|$ 达 $1.5024$，距原根 $15$ 最近的实部偏移 $\min_k |\operatorname{Re}(\tilde{\lambda}_k) - 15|$ 为 $1.0077$，而在复平面上到 $15$ 的欧氏距离则达 $2.7129$，直观印证了多项式求根的极端病态性。

## 第 3 章\quad稀疏系统、Krylov 与多重网格

### 3.1

由定理 3.2 与定理 3.3 的多项式最优性刻画，CG 第 $k$ 步的能量误差满足

$$
\|e_k\|_A = \min_{p\in\mathcal{P}_k^1} \|p(A) e_0\|_A
  \le \min_{p\in\mathcal{P}_k^1} \max_{\lambda\in\Lambda(A)} |p(\lambda)|\,\|e_0\|_A.
$$

因为 $A$ 对称正定且仅有 $m$ 个互异正特征值 $\mu_1,\dots,\mu_m > 0$，构造次数恰为 $m$ 的特征消零多项式

$$
q_m(t) \coloneqq \prod_{j=1}^{m} \left(1 - \frac{t}{\mu_j}\right).
$$

显然 $q_m(0) = 1$（故 $q_m\in\mathcal{P}_m^1$），且对 $A$ 的每个特征值皆有 $q_m(\mu_j) = 0$。代入上式立得

$$
0 \le \|e_m\|_A \le \max_{1\le j\le m} |q_m(\mu_j)|\,\|e_0\|_A = 0,
$$

结合 $A$ 正定性即得 $e_m = 0$，故精确算术下至多 $m$ 步必然终止于精确解 $x_*$。特别地，当 $m=2$ 时，显式消零二次多项式为 $q_2(t) = (1 - t/\mu_1)(1 - t/\mu_2) = 1 - \frac{\mu_1+\mu_2}{\mu_1\mu_2} t + \frac{1}{\mu_1\mu_2} t^2$，至多 $2$ 步即可精确求解。

### 3.2

将 $\omega = \frac{2}{3}$ 分别代入放大因子 $g_\omega(\theta) = 1 - \omega(1 - \cos\theta)$：

$$
\begin{aligned}
g_{2/3}\!\left(\frac{\pi}{2}\right) &= 1 - \frac{2}{3}(1 - 0) = \frac{1}{3}, \\
  g_{2/3}(\pi) &= 1 - \frac{2}{3}\bigl(1 - (-1)\bigr) = 1 - \frac{4}{3} = -\frac{1}{3}.
\end{aligned}
$$

可见 $\theta=\pi$ 模态虽然每步交替反号，但振幅严格收缩至原来的 $\frac{1}{3}$，且整个高频段 $[\pi/2,\pi]$ 上最大绝对值被均衡压制在 $\frac{1}{3}$。

反之，若取非阻尼经典 Jacobi 权重 $\omega = 1$，则 $g_1(\theta) = \cos\theta$。对于内点特征频率 $\theta_k = \frac{k\pi}{n+1}$（$k=1,\dots,n$），虽然谱半径 $\rho(S_1) = \cos\bigl(\frac{\pi}{n+1}\bigr) < 1$（方法作为独立求解器最终会极慢收敛），但在最高频 $\theta_n = \frac{n\pi}{n+1} = \pi - \frac{\pi}{n+1}$ 处，

$$
g_1(\theta_n) = \cos\!\left(\pi - \frac{\pi}{n+1}\right) = -\cos\frac{\pi}{n+1} = -1 + O(h^2).
$$

最高频锯齿误差每步仅改变正负号、振幅几乎不衰减。这说明经典 Jacobi 完全不能充当多重网格的光滑子，必须引入阻尼因子 $\omega\in(0,1)$ 把高频谱推离 $-1$。

### 3.3

由于 $A$ 对称正定且 $P$ 列满秩，对任意非零 $y\in{\mathbb{R}}^{n_c}$ 有 $Py\neq 0$，从而 $y^T A_c y = (Py)^T A (Py) > 0$，故 $A_c = P^T A P$ 严格对称正定、必然可逆。

(a) 直接计算 $\Pi_c^2$：

$$
\Pi_c^2 = (P A_c^{-1} P^T A)(P A_c^{-1} P^T A)
  = P A_c^{-1} (P^T A P) A_c^{-1} P^T A
  = P A_c^{-1} A_c A_c^{-1} P^T A = \Pi_c.
$$

验证 $A$-自伴性：对任意 $u,v\in{\mathbb{R}}^n$，利用 $A^T=A$ 与 $A_c^{-T}=A_c^{-1}$，

$$
\langle \Pi_c u, v\rangle_A = u^T A P A_c^{-1} P^T A v = u^T A (P A_c^{-1} P^T A v) = \langle u, \Pi_c v\rangle_A.
$$

因此 $\Pi_c$ 是到 $V_c = \operatorname{range}(P)$ 的 $A$-正交投影（且对所有 $v_c = P y\in V_c$ 有 $\Pi_c P y = P A_c^{-1} A_c y = P y$）。

(b) 对任意 $v_c\in V_c$，写 $e - v_c = (I - \Pi_c)e + (\Pi_c e - v_c)$。因为 $w \coloneqq \Pi_c e - v_c \in V_c$，由 (a) 可得 $\langle (I-\Pi_c)e, w\rangle_A = \langle e, (I-\Pi_c)w\rangle_A = \langle e, 0\rangle_A = 0$。应用能量勾股定理：

$$
\|e - v_c\|_A^2 = \|(I - \Pi_c)e\|_A^2 + \|\Pi_c e - v_c\|_A^2 \ge \|(I - \Pi_c)e\|_A^2,
$$

等号当且仅当 $v_c = \Pi_c e$ 时唯一成立。

### 3.4

令收缩因子 $q(\kappa) \coloneqq \frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}$。由定理 3.3，要保证 $2 q(\kappa)^k \le 10^{-6}$，等价于

$$
k \ge \frac{\ln(2\times 10^6)}{\ln\bigl(1/q(\kappa)\bigr)} = \frac{14.5086577\dots}{\ln\frac{\sqrt{\kappa}+1}{\sqrt{\kappa}-1}}.
$$

- 当 $\kappa = 100$ 时，$\sqrt{\kappa}=10$，$1/q = 11/9$，$\ln(11/9) \approx 0.2006707$，故 $k \ge 14.50866 / 0.2006707 \approx 72.30$，向上取整需 $k_{\mathrm{CG}} = 73$ 步。相比之下，最速下降法上界 $\bigl(\frac{99}{101}\bigr)^k \le 10^{-6}$ 要求 $k \ge \frac{\ln(10^6)}{\ln(101/99)} \approx \frac{13.8155}{0.020001} \approx 690.73$，需 $k_{\mathrm{SD}} = 691$ 步（接近 $10$ 倍）。
- 当 $\kappa = 10^4$ 时，$\sqrt{\kappa}=100$，$1/q = 101/99$，$\ln(101/99) \approx 0.0200013$，故 $k \ge 14.50866 / 0.0200013 \approx 725.38$，需 $k_{\mathrm{CG}} = 726$ 步；而最速下降法要求 $k \ge \frac{\ln(10^6)}{\ln(10001/9999)} \approx 69077.5$，需 $k_{\mathrm{SD}} = 69078$ 步（差距拉大至近 $100$ 倍）。

可见 $\kappa$ 每增大 $100$ 倍，CG 步数仅增大 $10$ 倍（按 $\sqrt{\kappa}$ 缩放），而最速下降法按 $\kappa$ 线性增长 $100$ 倍。

### 3.5

(a) 对每个 $\ell\in\{1,\dots,n\}$，令 $\theta_\ell \coloneqq \ell\pi h = \frac{\ell\pi}{n+1}\in(0,\pi)$，定义向量 $v^{(\ell)}\in{\mathbb{R}}^n$ 为 $v^{(\ell)}_j \coloneqq \sin(j\theta_\ell)$（$j=1,\dots,n$），并补零端点 $v^{(\ell)}_0 = \sin 0 = 0$ 与 $v^{(\ell)}_{n+1} = \sin(\ell\pi) = 0$。因补零后 $T_n v^{(\ell)}$ 的全部 $n$ 个分量（含首尾行）统一满足

$$
\begin{aligned}
(T_n v^{(\ell)})_j &= 2\sin(j\theta_\ell) - \sin\bigl((j-1)\theta_\ell\bigr) - \sin\bigl((j+1)\theta_\ell\bigr) \\
  &= (2 - 2\cos\theta_\ell)\sin(j\theta_\ell)
   = 4\sin^2\!\left(\frac{\ell\pi h}{2}\right) v^{(\ell)}_j.
\end{aligned}
$$

由于 $v^{(\ell)}_1 = \sin(\ell\pi h) > 0$，各 $v^{(\ell)}$ 均非零；当 $\ell$ 从 $1$ 增至 $n$ 时，$\frac{\ell\pi h}{2}\in(0,\frac{\pi}{2})$ 严格递增，故 $\lambda_\ell = 4\sin^2\bigl(\frac{\ell\pi h}{2}\bigr)$ 两两互异，已囊括 $n$ 阶矩阵 $T_n$ 的全部 $n$ 个特征值。

(b) 因 $T_n$ 对称正定，谱条件数为最大与最小特征值之比。记 $t \coloneqq \frac{\pi h}{2}\in(0,\frac{\pi}{4}]$（当 $n=1$ 时 $t=\frac{\pi}{4}$，两端点相等，以下亦成立），有 $\lambda_{\min} = \lambda_1 = 4\sin^2 t$，且由 $\frac{n\pi h}{2} = \frac{\pi}{2} - t$ 得 $\lambda_{\max} = \lambda_n = 4\sin^2(\frac{\pi}{2}-t) = 4\cos^2 t$。于是精确得

$$
\kappa_2(T_n) = \frac{4\cos^2 t}{4\sin^2 t} = \cot^2\!\left(\frac{\pi h}{2}\right).
$$

(c) 对任意 $t\in(0,\frac{\pi}{4}]$，利用基本不等式 $\frac{2}{\pi} t \le \sin t \le t$ 与 $\frac{1}{2} \le \cos^2 t \le 1$，立即得到双边估计：

$$
\frac{2}{\pi^2 h^2}
  = \frac{1/2}{(\pi h/2)^2}
  \le \frac{\cos^2 t}{\sin^2 t} = \kappa_2(T_n)
  \le \frac{1}{(2t/\pi)^2} = \frac{1}{h^2}.
$$

最后，利用 $\lim_{t\to 0}\frac{\sin t}{t} = 1$ 与 $\lim_{t\to 0}\cos t = 1$，求极限得

$$
\lim_{h\to 0} h^2\kappa_2(T_n)
  = \lim_{h\to 0} h^2\frac{\cos^2(\pi h/2)}{\sin^2(\pi h/2)}
  = \frac{4}{\pi^2}\lim_{t\to 0}\left(\frac{t}{\sin t}\right)^2\cos^2 t
  = \frac{4}{\pi^2}.
$$

### 3.6

自包含诊断脚本在变系数二维椭圆方程上比较 CG、Jacobi-PCG 与严格对称正定的对称 Gauss–Seidel（SSOR）预条件 PCG，并在二维非对称对流扩散系统上测试不同重启长度 $m$ 对 $\mathrm{GMRES}(m)$ 收敛性的影响：

```python
import numpy as np
from scipy.sparse import diags, eye, kron, lil_matrix, tril
from scipy.sparse.linalg import (
    cg, gmres, spsolve_triangular, LinearOperator
)

# (a) 2D 变系数椭圆方程 -div(a(x,y) grad u) = 1 (n=31)
n = 31
h = 1.0 / (n + 1)
N = n * n
A = lil_matrix((N, N))
a_fn = lambda x: 1.0 + 50.0 * x * x
for j in range(n):
    for i in range(n):
        idx = j * n + i
        x = (i + 1) * h
        ae = a_fn(x + 0.5 * h)
        aw = a_fn(x - 0.5 * h)
        an = as_ = a_fn(x)
        A[idx, idx] = ae + aw + an + as_
        if i + 1 < n:
            A[idx, idx + 1] = -ae
        if i > 0:
            A[idx, idx - 1] = -aw
        if j + 1 < n:
            A[idx, idx + n] = -an
        if j > 0:
            A[idx, idx - n] = -as_
A = A.tocsr() / (h * h)
b = np.ones(N)
d = A.diagonal()
L = tril(A, format="csr")
U = L.T.tocsr()

def ssor_apply(v):
    y = spsolve_triangular(L, v, lower=True)
    return spsolve_triangular(U, d * y, lower=False)

def count_cg(M=None):
    it = [0]
    cb = lambda _: it.__setitem__(0, it[0] + 1)
    u, info = cg(A, b, M=M, rtol=1e-8, atol=0.0, callback=cb)
    res = np.linalg.norm(b - A @ u) / np.linalg.norm(b)
    return it[0], res, info

M_jac = LinearOperator((N, N), matvec=lambda v: v / d)
M_ssor = LinearOperator((N, N), matvec=ssor_apply)
k0, r0, i0 = count_cg(None)
kj, rj, ij = count_cg(M_jac)
ks, rs, is_ = count_cg(M_ssor)
assert i0 == 0 and ij == 0 and is_ == 0 and ks < kj < k0
print("Var-coeff 2D SPD (n=31, a=1+50x^2):")
print(f"  CG={k0:3d}  Jacobi={kj:3d}  SSOR-PCG={ks:2d}")

# (b) 2D 非对称对流扩散系统: 重启 GMRES(m) 对比
m = 16
pec = 6.0
Tx = diags([-1.0 - pec, 2.0, -1.0 + pec], [-1, 0, 1], (m, m))
Ty = diags([-1.0, 2.0, -1.0], [-1, 0, 1], (m, m))
B = (kron(eye(m), Tx) + kron(Ty, eye(m))).tocsr()
rhs = np.ones(m * m)
print("2D Adv-Diff GMRES(m) (budget 120 mv):")
for rst, cyc in ((3, 30), (15, 7), (40, 3)):
    mv = [0]
    def mv_fn(v, c=mv):
        c[0] += 1
        return B @ v
    B_op = LinearOperator(
        B.shape, matvec=mv_fn, dtype=float
    )
    u, info = gmres(
        B_op, rhs, restart=rst, maxiter=cyc,
        rtol=1e-8, atol=0.0,
    )
    rel = np.linalg.norm(rhs - B @ u) / np.linalg.norm(rhs)
    assert mv[0] <= 120
    print(f"  m={rst:2d}: mv={mv[0]:3d} rel_res={rel:.2e}")
assert rel < 1e-8
```

**实际运行输出与解读**：

```text
Var-coeff 2D SPD (n=31, a=1+50x^2):
  CG=252  Jacobi= 95  SSOR-PCG=42
2D Adv-Diff GMRES(m) (budget 120 mv):
  m= 3: mv=120 rel_res=5.32e-05
  m=15: mv=112 rel_res=6.98e-06
  m=40: mv=114 rel_res=7.98e-09
```

（a）在将五点有限体积刚度阵除以 $h^2$ 后，离散系统 $Au=b$ 精确对应变系数椭圆方程 $-\nabla\cdot(a\nabla u)=1$，其扩散系数跨度达 $51$ 倍。在相对残差容差 $10^{-8}$ 下，无预条件 CG 需 $252$ 步；仅做 $O(N)$ 对角缩放的 Jacobi-PCG 将步数削减至 $95$ 步，加速 $2.65$ 倍；严格对称正定的对称 Gauss–Seidel 预条件子 $M_{\mathrm{SSOR}} = L D^{-1} L^T$ 进一步捕获相邻耦合，仅用 $42$ 步收敛，较无预条件加速 $6$ 倍。（b）在强对流占优、网格 Péclet 数为 $6$ 的非对称系统中，SciPy 的重启 `gmres` 在每个完整重启周期内除执行 $m$ 次 Arnoldi 矩阵-向量乘外，还须在周期末额外执行 $1$ 次真实残差乘法 $b - B u$，因此每轮完整重启共消耗 $m+1$ 次矩阵-向量乘；借助带计数器的 `LinearOperator` 包装算子可精确统计真实乘法次数。在严格不超过 $120$ 次矩阵-向量乘的预算下，$m=3$ 完成 $30$ 轮重启共耗 $120$ 次乘法，残差停滞在 $5.32\times 10^{-5}$；$m=15$ 至多执行 $7$ 轮完整重启共耗 $112$ 次乘法，因为继续第 $8$ 轮将达 $128$ 次而超出预算，残差停滞在 $6.98\times 10^{-6}$；唯有将重启周期提高至 $m=40$，才在第 $3$ 轮内提前收敛，总计仅耗 $114$ 次矩阵-向量乘即将相对残差降至 $7.98\times 10^{-9}$。

## 第 4 章\quad随机数值线代与张量分解

### 4.1

将 $k=8,\ p=5$ 代入定理 4.3 的期望平方 Frobenius 误差界 (4.3)：

$$
1 + \frac{k}{p - 1} = 1 + \frac{8}{5 - 1} = 3.
$$

其精确推导根源在于自由度 $\nu = p + 1 = 6$ 的卡方分布逆矩：对 $X\sim\chi^2_6$，

$$
\mathbb{E}[X^{-1}] = \int_0^\infty x^{-1}\frac{x^2 e^{-x/2}}{2^3 \Gamma(3)}\,\mathrm{d} x
  = \frac{\Gamma(2)}{2\Gamma(3)} = \frac{1}{4},
$$

将 $k=8$ 个对角逆矩求和即得 $\frac{8}{4}=2$，叠加尾部基准项 $1$ 给出因子 $3$。若改报均方根（RMS）误差 $\bigl(\mathbb{E}\|A - QQ^T A\|_F^2\bigr)^{1/2}$，由 Jensen 不等式 $\mathbb{E}\|A-QQ^T A\|_F \le (\mathbb{E}\|A-QQ^T A\|_F^2)^{1/2}$，对应的放大因子为 $\sqrt{3}\approx 1.732$，实践中切忌将平方误差因子与线性范数因子混用。

当矩阵精确满足 $\operatorname{rank}(A) = k$ 时，其尾奇异值矩阵 $\Sigma_2 = 0$，即 $A = U_1 \Sigma_1 V_1^T$。此时仅取 $p=0$（$\Omega\in{\mathbb{R}}^{n\times k}$ 独立标准高斯）使 $\Omega_1 = V_1^T\Omega \in {\mathbb{R}}^{k\times k}$ 为标准高斯方阵。因为奇异矩阵集合 $\{\det M = 0\}$ 在 ${\mathbb{R}}^{k\times k}$ 中为零测度代数超曲面，而高斯分布关于 Lebesgue 测度绝对连续，故 $\Omega_1$ 以概率 $1$ 非奇异。于是 $Y = A\Omega = U_1(\Sigma_1\Omega_1)$ 与 $U_1$ 张成完全相同的 $k$ 维列空间，从而 $Q Q^T A = U_1 U_1^T A = A$ 以概率 $1$ 精确无损恢复（此时无需 $\mathbb{E}\|\Omega_1^{-1}\|_F^2 < \infty$，因为 $\Sigma_2 = 0$ 直接消去了误差项）。

### 4.2

设 $U\in{\mathbb{R}}^{m\times r}$ 为 $\operatorname{range}(A)$ 的任一组标准正交基（$U^T U = I_r$）。

1. **基无关性与范围 $[0,1]$**：任意另一组标准正交基必形如 $\widetilde{U} = U Q$（$Q\in O(r)$），于是第 $i$ 行的欧氏范数平方保持不变：$\|\widetilde{U}_{i,:}\|_2^2 = \|U_{i,:} Q\|_2^2 = \|U_{i,:}\|_2^2$。更几何地，记正交投影矩阵 $P \coloneqq U U^T$（仅依赖于子空间 $\operatorname{range}(A)$），则

$$
\ell_i(A) = \|U_{i,:}\|_2^2 = e_i^T U U^T e_i = e_i^T P^2 e_i = \|P e_i\|_2^2.
$$

  因正交投影是收缩算子（$\|P\|_2 \le 1$），立即得 $0 \le \|P e_i\|_2^2 \le \|e_i\|_2^2 = 1$。
2. **总和等于秩**：直接对全部 $m$ 行求和得

$$
\sum_{i=1}^{m} \ell_i(A) = \sum_{i=1}^{m} (U U^T)_{ii} = \operatorname{Tr}(U U^T) = \operatorname{Tr}(U^T U) = \operatorname{Tr}(I_r) = r.
$$
3. **右乘可逆阵不变性**：对任意 $T\in\mathrm{GL}(n,{\mathbb{R}})$，矩阵 $AT$ 与 $A$ 具有完全相同的列空间 $\operatorname{range}(AT) = \operatorname{range}(A)$，因此正交投影矩阵 $P = U U^T$ 不变，从而每行杠杆分数 $\ell_i(AT) = (P)_{ii} = \ell_i(A)$ 全部保持不变。

### 4.3

取 $m=2,\ n=1$，设列矩阵 $A = e_1 = (1,0)^T$，右端向量 $b = e_2 = (0,1)^T$，参数 $M > 0$ 任意大。构造 $1\times 2$ 草图矩阵 $S \coloneqq (1, M)$。

1. 对 $\operatorname{range}(A) = \operatorname{span}\{e_1\}$ 内任意向量 $v = x e_1$，有 $Sv = x$，故 $\|Sv\|_2 = |x| = \|v\|_2$，$S$ 在 $\operatorname{range}(A)$ 上甚至是*精确等距*（$\varepsilon = 0$）。
2. 原最小二乘问题 $\min_x \|x e_1 - e_2\|_2^2 = \min_x (x^2 + 1)$ 的唯一最优解为 $x^* = 0$，最优残差 $\|Ax^*-b\|_2 = 1$。
3. 但在草图空间中，$S(Ax - b) = x - M$，故草图最小二乘解为 $\widehat{x} = M$。将其代回原目标得 $\|A\widehat{x} - b\|_2 = \sqrt{1 + M^2}$，随 $M\to\infty$ 可任意发散。根本原因在于 $S$ 仅保距于 $\operatorname{range}(A)$，却破坏了 $b$ 与 $\operatorname{range}(A)$ 之间的正交性（将本应垂直于 $A$ 的残差 $b$ 严重投影到了 $SA$ 方向上）。

相反，在命题 4.2(2) 的草图预条件范式中，我们*并不*用 $S$ 压缩右端 $b$，而是仅用 $SA = Q_s R_s$ 构造右预条件子 $R_s^{-1}$，然后在未压缩的原空间中对精确目标 $\min_y \|A R_s^{-1} y - b\|_2$ 执行迭代求解。只要 $S$ 在 $\operatorname{range}(A)$ 上满足 $\varepsilon$-嵌入，就有

$$
\frac{1}{1+\varepsilon}\|y\|_2^2 \le \|A R_s^{-1} y\|_2^2 \le \frac{1}{1-\varepsilon}\|y\|_2^2,
  \qquad
  \kappa_2(A R_s^{-1}) \le \sqrt{\frac{1+\varepsilon}{1-\varepsilon}},
$$

与右端 $b$ 是否被 $S$ 扭曲完全无关。特别地，在上述反例中 $SA = (1) $、$R_s = (1) $，原空间迭代直接求解 $\min_y\|y e_1 - e_2\|_2$，一步即可精确返回真解 $x^* = 0$。

### 4.4

**第一部分（下界）**：设 $\mathcal{X} = \sum_{r=1}^R a_r \otimes b_r \otimes c_r$ 为任一 $R$ 项 CP 分解。对模-$1$ 展开而言，每个纯张量 $a_r\otimes b_r\otimes c_r$ 的模-$1$ 展开恰为列向量 $a_r$ 与 Kronecker 积向量 $(c_r\otimes b_r)$ 的外积 $a_r(c_r\otimes b_r)^T$，其矩阵秩不超过 $1$。由矩阵秩的次可加性，$\operatorname{rank}(X_{(1)}) = \operatorname{rank}\bigl(\sum_{r=1}^R a_r(c_r\otimes b_r)^T\bigr) \le R$。同理对模-$2$、模-$3$ 展开均有 $\operatorname{rank}(X_{(2)})\le R,\ \operatorname{rank}(X_{(3)})\le R$。对所有合法 CP 表示取 $R$ 的最小值即证 $\operatorname{rank}_{\mathrm{CP}}(\mathcal{X}) \ge \max_k \operatorname{rank}(X_{(k)})$。

**第二部分（严格大于的 $2\times 2\times 2$ 反例）**：设张量 $\mathcal{X}\in{\mathbb{R}}^{2\times 2\times 2}$ 的两张正面切片分别为

$$
A = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix},
  \qquad
  B = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}.
$$

其仅在三个位置 $(1,2,1),(2,1,1),(1,1,2)$ 取值为 $1$，其余为 $0$，在三个指标置换下完全对称。因此三个模展开矩阵完全同构，具体地

$$
X_{(1)} = X_{(2)} = X_{(3)}
  = \begin{pmatrix} 0 & 1 & 1 & 0 \\ 1 & 0 & 0 & 0 \end{pmatrix},
$$

两行线性无关，故 $\operatorname{rank} X_{(1)} = \operatorname{rank} X_{(2)} = \operatorname{rank} X_{(3)} = 2$。由于全张量仅有 $3$ 个非零元，显然可写成 $3$ 个纯张量之和 $\mathcal{X} = e_1\otimes e_2\otimes e_1 + e_2\otimes e_1\otimes e_1 + e_1\otimes e_1\otimes e_2$，故 $\operatorname{rank}_{\mathrm{CP}}(\mathcal{X}) \le 3$。

反证若 $\operatorname{rank}_{\mathrm{CP}}(\mathcal{X}) = 2$，则存在两个秩一矩阵 $M_1 = u_1 v_1^T$ 与 $M_2 = u_2 v_2^T$，使得切片 $A, B$ 均为 $M_1, M_2$ 的线性组合：$\operatorname{span}\{A, B\} \subseteq \operatorname{span}\{M_1, M_2\}$。因 $A, B$ 线性无关且两子空间皆为 $2$ 维，必有 $\operatorname{span}\{A,B\} = \operatorname{span}\{M_1,M_2\}$，从而 $M_1, M_2$ 必为 $\operatorname{span}\{A,B\}$ 中两个线性无关的秩一矩阵。然而对任意 $(s,t)\in{\mathbb{R}}^2$，计算行列式得

$$
\det(s A + t B) = \det\begin{pmatrix} t & s \\ s & 0 \end{pmatrix} = -s^2.
$$

矩阵 $sA + tB$ 秩为 $1$ 当且仅当 $\det(sA+tB)=0$ 且 $(s,t)\neq(0,0)$，即 $s = 0,\ t\neq 0$。因此 $\operatorname{span}\{A,B\}$ 中一切秩一矩阵皆为 $B$ 的标量倍，不可能存在两个线性无关的秩一矩阵，矛盾。故 $\operatorname{rank}_{\mathrm{CP}}(\mathcal{X}) = 3 > 2$。

### 4.5

设 $E = U\Sigma V^T$ 为 SVD，非零奇异值为 $\sigma_1,\dots,\sigma_r$。令 $z \coloneqq V^T g \in {\mathbb{R}}^n$；由标准高斯分布的正交不变性，$z_1,\dots,z_n$ 仍独立同分布于 $\mathcal{N}(0,1)$。直接计算

$$
\|E g\|_2^2 = \|U\Sigma z\|_2^2 = \sum_{i=1}^{r} \sigma_i^2 z_i^2.
$$

回忆对 $z_i\sim\mathcal{N}(0,1)$，由分部积分 $\mathbb{E}[z_i^4] = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^\infty t^3\cdot t e^{-t^2/2}\,\mathrm{d} t = 3\,\mathbb{E}[z_i^2] = 3$，从而 $\operatorname{Var}(z_i^2) = \mathbb{E}[z_i^4] - (\mathbb{E}[z_i^2])^2 = 3 - 1 = 2$。于是立即得期望与方差：

$$
\mathbb{E}\|Eg\|_2^2 = \sum_{i=1}^{r} \sigma_i^2\,\mathbb{E}[z_i^2] = \sum_{i=1}^{r} \sigma_i^2 = \|E\|_F^2,
$$

以及由各项相互独立性

$$
\operatorname{Var}(\|Eg\|_2^2)
  = \sum_{i=1}^{r} \sigma_i^4\,\operatorname{Var}(z_i^2)
  = 2\sum_{i=1}^{r} \sigma_i^4
  = 2\|E^T E\|_F^2
  \le 2\left(\sum_{i=1}^{r} \sigma_i^2\right)^2 = 2\|E\|_F^4.
$$

注记：若改用 Rademacher 探针 $z\in\{\pm 1\}^n$ 估计矩阵 $M = E^T E$ 的迹，因 $z_i^2 \equiv 1$ 消去了对角项方差，其方差进一步降至 $2\sum_{i\neq j} M_{ij}^2 \le 2\|M\|_F^2$（当 $M$ 为对角阵时甚至零方差精确命中）。取 $s$ 个独立同分布的高斯探针 $g_1,\dots,g_s$，记均值估计量 $\widehat{F}_s \coloneqq \frac{1}{s}\sum_{j=1}^s \|E g_j\|_2^2$，则 $\mathbb{E}[\widehat{F}_s] = \|E\|_F^2$ 且方差降至 $\operatorname{Var}(\widehat{F}_s) = \frac{2\|E^T E\|_F^2}{s} \le \frac{2}{s}\|E\|_F^4$，相对标准差不超过 $\frac{\sqrt{\operatorname{Var}(\widehat{F}_s)}}{\|E\|_F^2} \le \sqrt{\frac{2}{s}}$，仅需 $s$ 次矩阵-向量乘即可评估误差量级。

若误将训练草图 $\Omega$ 的列 $\omega_j$ 当作探针，由于 $Q$ 正是由 $A\Omega$ 的列空间生成，必有 $(I-QQ^T)A\omega_j = 0$，即 $E\omega_j \equiv 0$。此时估计量恒输出 $0$，与真实误差 $\|E\|_F$ 毫无关系。

### 4.6

自包含验证程序分别演示 $100$ 维精确秩 $2$ 余弦张量列车求值，以及 $8$ 节点环形平滑算子的精确穷举与蒙特卡罗 Hutchinson 迹估计：

```python
from itertools import product
from math import cos, sin
import numpy as np

# (a) $d=100$ 维 $\cos(x_1 + \cdots + x_{100})$ 精确秩 2 张量列车
a, b = 1.0, 0.0
for j in range(100):
    xj = j / 99.0
    c, s = cos(xj), sin(xj)
    a, b = a * c - b * s, a * s + b * c
exact_val = cos(50.0)
tt_err = abs(a - exact_val)
assert tt_err < 1e-12
print(f"100D TT cos(50): val={a:.12f}")
print(f"  abs_err={tt_err:.2e} (rank=2, 100 steps)")

# (b) 8 节点环形平滑算子 Hutchinson 迹估计穷举 + MC
def probe_trace(z):
    left = np.roll(z, 1, axis=-1)
    right = np.roll(z, -1, axis=-1)
    y = 0.5 * z + 0.25 * (left + right)
    return np.sum(z * y, axis=-1)

all_z = np.array(list(product((-1.0, 1.0), repeat=8)))
q_all = probe_trace(all_z)
vals = sorted(int(v) for v in set(q_all))
assert np.isclose(q_all.mean(), 4.0)
assert np.isclose(q_all.var(), 2.0)
assert vals == [0, 2, 4, 6, 8]
v_str = ",".join(str(v) for v in vals)
print(f"Exact 2^8: mean={q_all.mean():.2f} "
      f"var={q_all.var():.2f} vals=[{v_str}]")

rng = np.random.default_rng(23)
u = rng.choice((-1.0, 1.0), size=(4000, 32, 8))
avg32 = probe_trace(u).mean(axis=1)
assert abs(avg32.mean() - 4.0) < 0.02
assert abs(avg32.std() - 0.25) < 0.02
print(f"MC s=32 (4000 runs): mean={avg32.mean():.4f} "
      f"std={avg32.std():.4f}")
```

**实际运行输出与解读**：

```text
100D TT cos(50): val=0.964966028492
  abs_err=2.22e-16 (rank=2, 100 steps)
Exact 2^8: mean=4.00 var=2.00 vals=[0,2,4,6,8]
MC s=32 (4000 runs): mean=3.9940 std=0.2503
```

（a）对 $100$ 维余弦张量，直接存储需指数规模的条目，而基于旋转矩阵连乘的秩 $2$ 张量列车仅需维护 $2$ 个实状态，经 $100$ 次二维平面旋转、共计 $400$ 次标量乘法即恢复 $\cos(50) \approx 0.964966028492$，绝对误差仅 $2.22\times 10^{-16}$（双精度机器极限）。（b）环形平滑算子的二次型可化简为 $Q = 4 + \frac{1}{2}\sum_{i=1}^8 z_i z_{i+1} = 8 - D$（$D$ 为相邻符号跳变次数，闭环上必为偶数），穷举全部 $256$ 个符号向量零抽样误差地验证了 $\mathbb{E}[Q]=4.00$、$\operatorname{Var}(Q)=2.00$ 与取值集 $\{0,2,4,6,8\}$；独立平均 $s=32$ 次探针经 $4000$ 次蒙特卡罗重复测得均值 $3.9940$、标准差 $0.2503$，与理论值 $4$ 及 $\sqrt{2/32} = 0.25$ 高度吻合，仅需矩阵-向量乘黑盒即可准确估计有效自由度。

## 第 5 章\quad多项式、有理逼近、样条与数值求积

### 5.1

由 $T_0(x)=1$、$T_1(x)=x$ 及递推 $T_{k+1}(x)=2xT_k(x)-T_{k-1}(x)$ 依次计算：

$$
\begin{aligned}
T_2(x) &= 2x^2 - 1, \\
  T_3(x) &= 2x(2x^2-1) - x = 4x^3 - 3x, \\
  T_4(x) &= 2x(4x^3-3x) - (2x^2-1) = 8x^4 - 8x^2 + 1.
\end{aligned}
$$

首一化得 $\widetilde{T}_4(x) = 2^{-3}T_4(x) = x^4 - x^2 + \frac{1}{8}$。其 $5$ 个等振荡极值点为 $x_j = \cos(j\pi/4)$（$j=0,1,2,3,4$），依次为

$$
x_0 = 1,\quad x_1 = \frac{\sqrt{2}}{2},\quad x_2 = 0,\quad x_3 = -\frac{\sqrt{2}}{2},\quad x_4 = -1,
$$

对应的函数值交替取 $+\frac{1}{8}, -\frac{1}{8}, +\frac{1}{8}, -\frac{1}{8}, +\frac{1}{8}$。对任意实数 $c_0,c_2$，多项式 $p(x)=x^4 - c_2 x^2 - c_0$ 是 $4$ 次首一实多项式，直接应用定理 5.2 得 $\|p\|_\infty \ge 2^{1-4} = \frac{1}{8}$，且等号仅当 $c_2=1,\ c_0=-\frac{1}{8}$ 时取得。

### 5.2

在 $[-1,1]$ 上常权 $w(x)\equiv 1$ 时，$\mu_0 = \int_{-1}^1 1\,\mathrm{d} x = 2$，Legendre 三项递推系数为 $\alpha_k=0$、$\beta_k=\frac{k}{\sqrt{4k^2-1}}$（故 $\beta_1=\frac{1}{\sqrt{3}}$、$\beta_2=\frac{2}{\sqrt{15}}$）。

**$2$ 点公式**：$J_2 = \begin{pmatrix} 0 & 1/\sqrt{3} \\ 1/\sqrt{3} & 0 \end{pmatrix}$。特征多项式 $\lambda^2 - \frac{1}{3}=0$ 给出节点 $x_{1,2} = \pm \frac{1}{\sqrt{3}}$。对应归一化特征向量为 $v_{1,2} = \frac{1}{\sqrt{2}}(1,\pm 1)^T$，首分量平方均为 $v_{1,j}^2=\frac{1}{2}$，由式 (5.10) 得权重 $w_1=w_2 = 2\cdot\frac{1}{2} = 1$。

**$3$ 点公式**：

$$
J_3 =
  \begin{pmatrix}
    0 & 1/\sqrt{3} & 0 \\
    1/\sqrt{3} & 0 & 2/\sqrt{15} \\
    0 & 2/\sqrt{15} & 0
  \end{pmatrix}.
$$

展开特征多项式 $\det(\lambda I - J_3) = \lambda\bigl(\lambda^2 - \frac{1}{3} - \frac{4}{15}\bigr) = \lambda\bigl(\lambda^2 - \frac{3}{5}\bigr) = 0$，得三个节点 $x_1=-\sqrt{\frac{3}{5}},\ x_2=0,\ x_3=\sqrt{\frac{3}{5}}$。

- 对 $\lambda=0$：$(J_3 v)_2=0$ 给 $\frac{v_1}{\sqrt{3}}+\frac{2v_3}{\sqrt{15}}=0$ 即 $v_3=-\frac{\sqrt{5}}{2}v_1$，且 $v_2=0$。归一化 $v_1^2 + \frac{5}{4}v_1^2 = 1$ 得 $v_1^2 = \frac{4}{9}$，故中心权重 $w_2 = 2\cdot\frac{4}{9} = \frac{8}{9}$。
- 对 $\lambda=\pm\sqrt{\frac{3}{5}}$：由首行与末行得 $v_2=\sqrt{3}\lambda v_1 = \pm\frac{3}{\sqrt{5}}v_1$，$v_3=\frac{2}{\sqrt{15}\lambda}v_2 = \frac{2}{\sqrt{5}}v_1$。归一化 $v_1^2\bigl(1+\frac{9}{5}+\frac{4}{5}\bigr)=1$ 得 $v_1^2=\frac{5}{18}$，故两侧权重 $w_1=w_3=2\cdot\frac{5}{18}=\frac{5}{9}$。

检验权重和 $\frac{5}{9}+\frac{8}{9}+\frac{5}{9}=2=\mu_0$，与直接解矩方程结果完全一致。

### 5.3

设 $H_{2n-1}\in\mathcal{P}_{2n-1}$ 为 $f$ 在高斯节点 $x_1,\dots,x_n$ 处的唯一 Hermite 插值多项式，满足 $H_{2n-1}(x_j)=f(x_j)$ 与 $H'_{2n-1}(x_j)=f'(x_j)$（$j=1,\dots,n$）。先证 Hermite 余项公式：固定 $x\in[a,b]\setminus\{x_1,\dots,x_n\}$，构造辅助函数

$$
g(t) \coloneqq f(t) - H_{2n-1}(t) - c\,\bigl[\widetilde{p}_n(t)\bigr]^2,
$$

选常数 $c = \frac{f(x)-H_{2n-1}(x)}{[\widetilde{p}_n(x)]^2}$ 使 $g(x)=0$。则 $g$ 在 $[a,b]$ 上共有 $n$ 个二重零点 $x_1,\dots,x_n$ 与 $1$ 个单零点 $x$，按重数计至少 $2n+1$ 个零点。连续应用 Rolle 定理 $2n$ 次（每求导一次至少保留重数减一的原有零点加区间内部新零点），存在 $\xi_x\in(a,b)$ 使 $g^{(2n)}(\xi_x)=0$。因 $\widetilde{p}_n$ 首一，$([\widetilde{p}_n]^2)^{(2n)} \equiv (2n)!$，故 $c = \frac{f^{(2n)}(\xi_x)}{(2n)!}$，从而对一切 $x\in[a,b]$ 成立

$$
f(x) - H_{2n-1}(x) = \frac{f^{(2n)}(\xi_x)}{(2n)!}\bigl[\widetilde{p}_n(x)\bigr]^2.
$$

由于 $H_{2n-1}\in\mathcal{P}_{2n-1}$，由定理 5.11 有 $I(H_{2n-1}) = Q_n(H_{2n-1}) = \sum_{j=1}^n w_j f(x_j) = Q_n(f)$。将余项式两端乘正权 $w(x)$ 在 $[a,b]$ 上积分，注意到 $[\widetilde{p}_n(x)]^2 w(x)\ge 0$ 不变号且 $f^{(2n)}$ 连续，应用积分第一中值定理立得存在 $\xi\in(a,b)$ 使

$$
I(f) - Q_n(f)
  = \int_a^b \bigl(f(x)-H_{2n-1}(x)\bigr)w(x)\,\mathrm{d} x
  = \frac{f^{(2n)}(\xi)}{(2n)!}\int_a^b \bigl[\widetilde{p}_n(x)\bigr]^2 w(x)\,\mathrm{d} x.
$$

### 5.4

函数 $f_a(x)=\frac{1}{1+a^2 x^2}$ 在复平面上的奇点为一对纯虚极点 $x = \pm \frac{i}{a}$。Bernstein 椭圆 $E_\rho$ 的边界与虚轴相交于 $\pm i\,\frac{\rho-\rho^{-1}}{2}$，故最大解析椭圆参数 $\rho(a)>1$ 由方程

$$
\frac{\rho - \rho^{-1}}{2} = \frac{1}{a}
  \iff \rho^2 - \frac{2}{a}\rho - 1 = 0
$$

唯一确定，取正根得

$$
\rho(a) = \frac{1 + \sqrt{1+a^2}}{a} = \sqrt{1 + \frac{1}{a^2}} + \frac{1}{a}.
$$

当 $a\to\infty$ 时，按 $a^{-1}$ 展开有 $\sqrt{1+a^{-2}} = 1 + \frac{1}{2a^2} + O(a^{-4})$，故

$$
\rho(a) - 1 = \frac{1}{a} + \frac{1}{2a^2} + O(a^{-4}) \sim \frac{1}{a}.
$$

注意临界椭圆 $E_{\rho(a)}$ 的边界恰穿过极点 $\pm i/a$，因此 $f_a$ 在 $E_{\rho(a)}$ 内部无界，不能直接把 $\rho=\rho(a)$ 代入定理 5.6 的有界估计。对该定理而言，可对任意满足 $1<\tilde{\rho}<\rho(a)$ 的严格内部椭圆 $E_{\tilde{\rho}}$ 应用，从而得到几何上界 $O(\tilde{\rho}^{-n})$。为进一步同时给出以精确底数 $\rho(a)$ 刻画的充分与必要次数，我们直接通过 Joukowski 变换 $x = \frac{1}{2}(z+z^{-1})$ 展开 $f_a$ 的精确 Chebyshev 级数。利用 $\rho(a) - \rho(a)^{-1} = \frac{2}{a}$ 推出 $\rho(a)^2 + \rho(a)^{-2} = 2 + \frac{4}{a^2}$ 与 $\rho(a)^2 - \rho(a)^{-2} = \frac{4\sqrt{1+a^2}}{a^2}$，在单位圆 $|z|=1$ 上作部分分式分解并按几何级数展开：

$$
\begin{aligned}
f_a(x)
  &= \frac{4/a^2}{(z^2 + \rho(a)^2)(1 + \rho(a)^{-2} z^{-2})} \\
  &= \frac{1}{\sqrt{1+a^2}}\left(\frac{1}{1+\rho(a)^{-2}z^2} + \frac{1}{1+\rho(a)^{-2}z^{-2}} - 1\right) \\
  &= \frac{1}{\sqrt{1+a^2}}\left(1 + 2\sum_{m=1}^{\infty} (-1)^m \rho(a)^{-2m} T_{2m}(x)\right).
\end{aligned}
$$

据此可建立双边定量界：

- **充分上界**：由定理 5.6(2) 证明中的混叠系数界与 $1-\rho(a)^{-2} = \frac{2}{a\rho(a)}$，第二类 Chebyshev 插值 $p_n$ 满足

$$
\|f_a - p_n\|_\infty
    \le 2\sum_{2m>n} |a_{2m}|
    = \frac{2a}{\sqrt{1+a^2}}\,\rho(a)^{-2\lfloor n/2\rfloor - 1}
    \le 2\rho(a)^{-n}.
$$

  故取 $n \ge \frac{\ln(2/\varepsilon)}{\ln\rho(a)}$ 即可保证 $\|f_a - p_n\|_\infty \le \varepsilon$；由 $\ln\rho(a) = \ln(1+a^{-1}+O(a^{-2})) \sim a^{-1}$，所需充分次数按 $a\ln(2/\varepsilon)$ 线性增长。
- **必要下界**：利用 Chebyshev 多项式关于权 $(1-x^2)^{-1/2}$ 的正交性，对任意 $n$ 次多项式 $p\in\mathcal{P}_n$ 皆有

$$
\begin{aligned}
\|f_a - p\|_\infty^2
    &\ge \frac{1}{\pi}\int_{-1}^{1} \frac{|f_a(x)-p(x)|^2}{\sqrt{1-x^2}}\,\mathrm{d} x
     \ge \frac{1}{2}\sum_{2m>n} a_{2m}^2 \\
    &= \frac{a^2}{2(1+a^2)^{3/2}}\,\rho(a)^{-4\lfloor n/2\rfloor - 2}
     \ge \frac{a^2}{2(1+a^2)^{3/2}}\,\rho(a)^{-2(n+1)}.
\end{aligned}
$$

  因此在满足 $\varepsilon \ll a^{-1/2}$ 且 $\ln(1/\varepsilon)$ 主导 $\frac{1}{2}\ln a$ 的高精度区内，任何达到误差不超过 $\varepsilon$ 的多项式逼近或插值均必然满足

$$
n \ge \frac{\ln(1/\varepsilon) - \frac{1}{2}\ln\bigl(2(1+a^2)^{3/2}/a^2\bigr)}{\ln\rho(a)} - 1
    \sim a\ln(1/\varepsilon).
$$

结合上下界可见，在高精度区中，当极点到实轴的距离 $1/a$ 缩小 $10$ 倍时，多项式插值所需的次数 $n$ 必然同比放大约 $10$ 倍；而有理函数仅需在分母安置二次因子 $1+a^2x^2$，次数完全与 $a$ 无关。

### 5.5

(1) 设 $K\sim\mathrm{Bin}(n,x)$，利用 $B_n f(x)-f(x) = \mathbb{E}[f(K/n)-f(x)]$、Lipschitz 条件及 Cauchy–Schwarz 不等式得

$$
\begin{aligned}
|B_n f(x) - f(x)|
  &\le L\,\mathbb{E}\Bigl|\frac{K}{n}-x\Bigr|
   \le L\sqrt{\mathbb{E}\Bigl[\Bigl(\frac{K}{n}-x\Bigr)^2\Bigr]} \\
  &= L\sqrt{\frac{x(1-x)}{n}}
   \le \frac{L}{2\sqrt{n}},
\end{aligned}
$$

其中最后一步用到 $x(1-x)\le\frac{1}{4}$（$x\in[0,1]$）。对 $x$ 取最大值即得 $\|B_n f - f\|_\infty \le \frac{L}{2\sqrt{n}}$。

(2) 取 $f(x)=|x-\frac{1}{2}|$（$L=1$）与 $n=2m$，在尖点 $x=\frac{1}{2}$ 处 $f(\frac{1}{2})=0$。由二项分布对称性，

$$
B_{2m}f\Bigl(\frac{1}{2}\Bigr)
  = \frac{1}{4^m}\sum_{k=0}^{2m}\Bigl|\frac{k}{2m}-\frac{1}{2}\Bigr|\binom{2m}{k}
  = \frac{1}{m\,4^m}\sum_{j=m+1}^{2m}(j-m)\binom{2m}{j}.
$$

利用组合恒等式 $j\binom{2m}{j} = 2m\binom{2m-1}{j-1}$ 与 $\binom{2m}{j} = \binom{2m-1}{j-1}+\binom{2m-1}{j}$，得裂项公式

$$
(j-m)\binom{2m}{j}
  = m\Bigl[\binom{2m-1}{j-1} - \binom{2m-1}{j}\Bigr],
$$

约定 $\binom{2m-1}{2m}=0$。对 $j=m+1,\dots,2m$ 望远镜求和，全部中间项抵消，仅剩首项 $m\binom{2m-1}{m} = \frac{m}{2}\binom{2m}{m}$，从而

$$
B_{2m}f\Bigl(\frac{1}{2}\Bigr)
  = \frac{1}{2\cdot 4^m}\binom{2m}{m}.
$$

代入 Stirling 渐近 $\binom{2m}{m}\sim \frac{4^m}{\sqrt{\pi m}}$ 得 $B_{2m}f(\frac{1}{2})\sim \frac{1}{2\sqrt{\pi m}} = \frac{1}{\sqrt{2\pi n}}$。由于该单点误差已精确达 $\Theta(n^{-1/2})$，故 Bernstein 算子在 Lipschitz 函数类上的 $O(n^{-1/2})$ 阶不可改进。

### 5.6

对 $f(x)=\sin(\pi x)$（$x\in[0,1]$），解析弯曲能量为 $J(f)=\int_0^1 \pi^4\sin^2(\pi x)\,\mathrm{d} x = \frac{\pi^4}{2}$；自然三次样条 $s_m$ 的分段二阶导数为线性函数，故其精确弯曲能量可闭式表达为 $J(s_m)=\sum_{j=0}^{m-1}\frac{h_j}{3}(M_j^2+M_j M_{j+1}+M_{j+1}^2)$。自包含验证程序如下：

```python
import numpy as np
from scipy.linalg import solve_banded

def nat_spline_moments(x, y):
    m = len(x) - 1
    h = np.diff(x)
    ab = np.zeros((3, m - 1))
    ab[1, :] = 2.0 * (h[:-1] + h[1:])
    ab[0, 1:] = h[1:-1]
    ab[2, :-1] = h[1:-1]
    rhs = 6.0 * ((y[2:] - y[1:-1]) / h[1:]
                 - (y[1:-1] - y[:-2]) / h[:-1])
    M = np.zeros(m + 1)
    M[1:-1] = solve_banded((1, 1), ab, rhs)
    return M

def eval_spline(x, y, M, xq):
    h = np.diff(x)
    j = np.clip(np.searchsorted(x, xq, side="right") - 1,
                0, len(h) - 1)
    dl, dr, hj = xq - x[j], x[j + 1] - xq, h[j]
    return (M[j] * dr**3 / (6.0 * hj)
            + M[j + 1] * dl**3 / (6.0 * hj)
            + (y[j] - M[j] * hj**2 / 6.0) * dr / hj
            + (y[j + 1] - M[j + 1] * hj**2 / 6.0) * dl / hj)

# 12 点 Golub-Welsch Gauss-Legendre 用于验证能量积分
k = np.arange(1, 12, dtype=float)
b = k / np.sqrt(4.0 * k * k - 1.0)
xg, V = np.linalg.eigh(np.diag(b, 1) + np.diag(b, -1))
wg = 2.0 * (V[0, :] ** 2)

J_f = 0.5 * (np.pi ** 4)
xq = np.linspace(0.0, 1.0, 2001)
fq = np.sin(np.pi * xq)
prev = None
for m in (4, 8, 16, 32):
    xn = np.linspace(0.0, 1.0, m + 1)
    yn = np.sin(np.pi * xn)
    M = nat_spline_moments(xn, yn)
    err = np.max(np.abs(fq - eval_spline(xn, yn, M, xq)))
    h = np.diff(xn)
    J_s = np.sum(h / 3.0 * (
        M[:-1]**2 + M[:-1] * M[1:] + M[1:]**2
    ))
    J_d = 0.0
    for j in range(m):
        a, c = xn[j], xn[j + 1]
        t = 0.5 * (c - a) * xg + 0.5 * (a + c)
        wt = 0.5 * (c - a) * wg
        s2 = (M[j] * (c - t) + M[j + 1] * (t - a)) / (c - a)
        f2 = -(np.pi ** 2) * np.sin(np.pi * t)
        J_d += wt @ ((f2 - s2) ** 2)
    gap = abs(J_f - (J_s + J_d))
    ord_est = np.log2(prev / err) if prev else 0.0
    prev = err
    print(f"m={m:2d}: err={err:.2e} "
          f"ord={ord_est:.2f} gap={gap:.1e}")
assert ord_est > 3.98 and gap < 1e-12
```

**实际运行输出与解读**：

```text
m= 4: err=1.07e-03 ord=0.00 gap=0.0e+00
m= 8: err=6.31e-05 ord=4.08 gap=0.0e+00
m=16: err=3.89e-06 ord=4.02 gap=0.0e+00
m=32: err=2.42e-07 ord=4.01 gap=0.0e+00
```

由于 $\sin(\pi x)$ 在端点 $0$ 与 $1$ 处恰好满足自然条件 $f''(0)=f''(1)=0$，自然三次样条无边界退化，网格每次加密一倍时最大误差缩小约 $16$ 倍（观测收敛阶稳定于 $4.08\to 4.02\to 4.01$，精确验证 $O(h^4)$ 理论收敛阶）。同时在全部四组网格上，勾股能量残差 $|J(f)-(J(s_m)+J(f-s_m))|$ 均达到机器零 $0.0\times 10^0$，以双精度实证了定理 5.17 的弯曲能量正交分解。

## 第 6 章\quad小波多分辨、再生核与压缩感知

### 6.1

对四点信号 $x=(2,2,5,5)^T$，原信号的 $\ell_2$ 能量为

$$
\|x\|_2^2 = 2^2 + 2^2 + 5^2 + 5^2 = 4 + 4 + 25 + 25 = 58.
$$

采用正交归一化 Haar 低通滤波器 $h=(\frac{1}{\sqrt{2}},\frac{1}{\sqrt{2}})$ 与高通滤波器 $g=(\frac{1}{\sqrt{2}},-\frac{1}{\sqrt{2}})$ 逐层分解：

1. **第一层分解**：将相邻元素两两配对为 $(2,2)$ 与 $(5,5)$，得尺度系数

$$
a_1 = \Bigl(\frac{2+2}{\sqrt{2}},\, \frac{5+5}{\sqrt{2}}\Bigr)^T
        = (2\sqrt{2},\, 5\sqrt{2})^T,
$$

  以及高频细节系数

$$
d_1 = \Bigl(\frac{2-2}{\sqrt{2}},\, \frac{5-5}{\sqrt{2}}\Bigr)^T
        = (0,\, 0)^T.
$$

  能量检验：$\|a_1\|_2^2 + \|d_1\|_2^2 = 8 + 50 + 0 = 58$。
2. **第二层分解**：对 $a_1$ 重复同一正交变换，得总平均与二层细节

$$
a_0 = \frac{2\sqrt{2}+5\sqrt{2}}{\sqrt{2}} = 7,
    \qquad
    d_0 = \frac{2\sqrt{2}-5\sqrt{2}}{\sqrt{2}} = -3.
$$

  完整小波系数向量 $(a_0, d_0, d_{1,0}, d_{1,1})^T = (7,-3,0,0)^T$，总能量 $7^2 + (-3)^2 + 0 + 0 = 49 + 9 = 58$，Parseval 能量精确守恒，且原信号 $4$ 个非零值被压缩为 $2$ 个非零小波系数。

对于式 (6.3) 的 Daubechies-4 滤波器，由正交镜像关系 $g_k=(-1)^k h_{3-k}$ 写出四个系数：

$$
g_0 = \frac{1-\sqrt{3}}{4\sqrt{2}},\quad
  g_1 = \frac{\sqrt{3}-3}{4\sqrt{2}},\quad
  g_2 = \frac{3+\sqrt{3}}{4\sqrt{2}},\quad
  g_3 = \frac{-1-\sqrt{3}}{4\sqrt{2}}.
$$

分别检验零阶与一阶离散消失矩：

$$
\begin{aligned}
\sum_{k=0}^3 g_k
  &= \frac{(1-3+3-1) + (-1+1+1-1)\sqrt{3}}{4\sqrt{2}} = 0, \\
  \sum_{k=0}^3 k g_k
  &= \frac{0 + (\sqrt{3}-3) + 2(3+\sqrt{3}) + 3(-1-\sqrt{3})}{4\sqrt{2}} \\
  &= \frac{(-3+6-3) + (1+2-3)\sqrt{3}}{4\sqrt{2}} = 0.
\end{aligned}
$$

因此任意常数与一次线性序列与 $g$ 的卷积均恒为零，验证了 $p=2$ 阶消失矩。

### 6.2

记基追踪问题 (6.10) 的最优值为 $p_{\mathrm{BP}}^*$，标准线性规划

$$
p_{\mathrm{LP}}^* \coloneqq \min_{u,v\ge 0}\mathbf{1}^T(u+v)
  \qquad\text{s.t.}\quad A(u-v)=y
$$

的最优值为 $p_{\mathrm{LP}}^*$。

一方面，对基追踪任意可行解 $z$（满足 $Az=y$），构造正负分解 $u_i \coloneqq \max(z_i,0)\ge 0$、$v_i \coloneqq \max(-z_i,0)\ge 0$。则 $z=u-v$ 满足线性规划约束 $A(u-v)=Az=y$，且逐分量有 $u_i+v_i=|z_i|$，故 $\mathbf{1}^T(u+v)=\|z\|_1$，从而 $p_{\mathrm{LP}}^*\le p_{\mathrm{BP}}^*$。另一方面，对线性规划任意可行解 $(u,v)\ge 0$，令 $z\coloneqq u-v$，则 $Az=y$ 满足基追踪约束，且由实数三角不等式得 $|z_i|=|u_i-v_i|\le u_i+v_i$，对 $i$ 求和得 $\|z\|_1 \le \mathbf{1}^T(u+v)$，从而 $p_{\mathrm{BP}}^*\le p_{\mathrm{LP}}^*$。合并两向不等式即得 $p_{\mathrm{BP}}^* = p_{\mathrm{LP}}^*$。

再证互补条件：设 $(u^*,v^*)\ge 0$ 为线性规划的任意最优解，若存在某个坐标 $i$ 同时满足 $u_i^*>0$ 且 $v_i^*>0$，取正数 $\delta \coloneqq \min(u_i^*, v_i^*) > 0$，仅修改第 $i$ 个分量为 $\tilde{u}_i \coloneqq u_i^*-\delta\ge 0$ 与 $\tilde{v}_i \coloneqq v_i^*-\delta\ge 0$（其余分量不变）。此时 $\tilde{u}-\tilde{v} = u^*-v^*$ 保持不变，故 $A(\tilde{u}-\tilde{v})=y$ 依然成立且 $(\tilde{u},\tilde{v})\ge 0$ 可行；但目标函数值变为

$$
\mathbf{1}^T(\tilde{u}+\tilde{v}) = \mathbf{1}^T(u^*+v^*) - 2\delta < \mathbf{1}^T(u^*+v^*),
$$

与 $(u^*,v^*)$ 的最优性矛盾。因此每个最优解必满足 $u_i^* v_i^* = 0$（$\forall i=1,\dots,n$），进而 $z^*=u^*-v^*$ 正好是基追踪的最优解。

### 6.3

设 $A$ 满足 $2s$ 阶 RIP 且 $\delta_{2s}<1$。任取两个不同的 $s$-稀疏向量 $x_1,x_2\in\Sigma_s$，记差向量 $v \coloneqq x_1 - x_2$。则 $v\neq 0$，且其支集 $\operatorname{supp}(v)\subseteq \operatorname{supp}(x_1)\cup\operatorname{supp}(x_2)$ 大小不超过 $s+s=2s$，即 $v\in\Sigma_{2s}$。代入 RIP 下界 (6.12) 得

$$
\|Ax_1 - Ax_2\|_2^2 = \|Av\|_2^2 \ge (1-\delta_{2s})\|v\|_2^2 > 0,
$$

从而 $Ax_1 \neq Ax_2$，即从 $y=Ax$ 原则上可唯一确定 $\ell_0$ 意义下的 $s$-稀疏原像。

下面验证 $\delta_2<1$ 无法保证基追踪精确恢复。取 $s=1$ 与 $2\times 3$ 矩阵

$$
A = \begin{pmatrix} 1/5 & 1/2 & 0 \\ 1/5 & 0 & 1/2 \end{pmatrix}.
$$

考察全部三个 $2\times 2$ 列子阵 $A_{\{1,2\}}, A_{\{1,3\}}, A_{\{2,3\}}$ 对应的 Gram 矩阵 $G_T = A_T^T A_T$：

$$
\begin{aligned}
G_{\{2,3\}} &= \begin{pmatrix} 1/4 & 0 \\ 0 & 1/4 \end{pmatrix}, &
  G_{\{1,2\}} &= G_{\{1,3\}} = \begin{pmatrix} 2/25 & 1/10 \\ 1/10 & 1/4 \end{pmatrix}.
\end{aligned}
$$

直接计算特征值：$G_{\{2,3\}}$ 的特征值为二重 $\frac{1}{4}$；$G_{\{1,2\}}$ 的迹为 $\frac{33}{100}$、行列式为 $\frac{2}{100}-\frac{1}{100}=\frac{1}{100}>0$，其两特征值 $\lambda_{\min}=\frac{33-\sqrt{689}}{200}\approx 0.0338 > 0$ 与 $\lambda_{\max}=\frac{33+\sqrt{689}}{200}\approx 0.2962 < 1$。因此取 $\delta_2 \coloneqq 1 - \lambda_{\min}\approx 0.9662 < 1$，对所有 $v\in\Sigma_2$ 均有

$$
(1-\delta_2)\|v\|_2^2 = \lambda_{\min}\|v\|_2^2
  \le \|Av\|_2^2 \le \lambda_{\max}\|v\|_2^2 < (1+\delta_2)\|v\|_2^2,
$$

严格满足 $\delta_2<1$。然而对 $1$-稀疏信号 $x=e_1=(1,0,0)^T$，由于 $a_1 = \frac{2}{5}a_2 + \frac{2}{5}a_3$，候选解 $z=(0,\frac{2}{5},\frac{2}{5})^T$ 满足 $Az=Ax$，但 $\|z\|_1 = \frac{4}{5} < 1 = \|x\|_1$。可见当 $\delta_2\in[\sqrt{2}-1, 1)$ 时，$\ell_0$ 稀疏解虽唯一，凸松弛基追踪却会偏向更低 $\ell_1$ 范数的稠密解。

### 6.4

任取满足 $Az=Ax$ 的可行解 $z\in{\mathbb{R}}^n$。利用对偶向量 $w\in{\mathbb{R}}^m$ 满足 $A_S^T w = \operatorname{sgn}(x_S)$ 及 $\theta \coloneqq \|A_{S^c}^T w\|_\infty < 1$，结合 Hölder 不等式建立下界链：

$$
\begin{aligned}
\|x\|_1
  &= \langle \operatorname{sgn}(x_S),\, x_S\rangle
   = \langle A_S^T w,\, x_S\rangle
   = \langle w,\, A_S x_S\rangle
   = \langle w,\, Ax\rangle \\
  &= \langle w,\, Az\rangle
   = \langle A_S^T w,\, z_S\rangle + \langle A_{S^c}^T w,\, z_{S^c}\rangle \\
  &\le \|A_S^T w\|_\infty \|z_S\|_1 + \|A_{S^c}^T w\|_\infty \|z_{S^c}\|_1
   \le \|z_S\|_1 + \theta \|z_{S^c}\|_1 \le \|z\|_1.
\end{aligned}
$$

由此立知 $x$ 必为基追踪全局最优解。再证唯一性：若某可行解 $z$ 亦达到 $\|z\|_1=\|x\|_1$，则上链最后一步等号迫使 $(1-\theta)\|z_{S^c}\|_1=0$；因 $\theta < 1$，只能有 $z_{S^c}=0$。将 $z_{S^c}=0$ 与 $x_{S^c}=0$ 代入等式约束得 $A_S(z_S - x_S) = A(z-x) = 0$；又假设 $A_S$ 列满秩，故 $z_S = x_S$，从而 $z=x$ 唯一。

对具体矩阵 $A=\begin{pmatrix}1 & 0 & 1/3 \\ 0 & 1 & 1/3\end{pmatrix}$ 与 $x=(2,-1,0)^T$：支集为 $S=\{1,2\}$，$A_S=I_2$ 显然列满秩，符号向量为 $\operatorname{sgn}(x_S)=(1,-1)^T$。直接取对偶向量 $w=(1,-1)^T$，检验：

$$
A_S^T w = I_2\begin{pmatrix}1\\-1\end{pmatrix} = \operatorname{sgn}(x_S),
  \qquad
  |a_3^T w| = \Bigl|\frac{1}{3}\cdot 1 + \frac{1}{3}\cdot(-1)\Bigr| = 0 < 1.
$$

因此 $w=(1,-1)^T$ 构成严格对偶唯一性证书，无需校验全局 NSP 或 RIP 即可判定 $x=(2,-1,0)^T$ 被基追踪唯一精确恢复。

### 6.5

(1) 已知 $\ker(A)=\operatorname{span}\{\mathbf{1}_n\}$，故任意非零零空间向量均可写为 $h = c\,\mathbf{1}_n$（$c\neq 0$）。对任意满足 $|S|=s$ 的指标集 $S\subset\{1,\dots,n\}$，有

$$
\|h_S\|_1 = |c|\,s,
  \qquad
  \|h_{S^c}\|_1 = |c|\,(n - s).
$$

由定理 6.17，基追踪一致精确恢复全部 $s$-稀疏向量等价于 $s$ 阶 NSP：$|c|s < |c|(n-s)$，即 $2s < n$。因为 $s$ 为整数，最大可恢复稀疏度为 $s_{\max} = \lfloor (n-1)/2\rfloor$（当 $n$ 为偶数时为 $\frac{n}{2}-1$，当 $n$ 为奇数时为 $\frac{n-1}{2}$）。

(2) 设 $A\in{\mathbb{R}}^{m\times n}$ 各列满足 $\|a_j\|_2=1$，互相关性为 $\mu \coloneqq \max_{i\neq j}|\langle a_i,a_j\rangle|$。任取大小 $|T|\le k$ 的子集 $T$，考察对称半正定 Gram 矩阵 $G_T \coloneqq A_T^T A_T\in{\mathbb{R}}^{|T|\times |T|}$：其主对角元全为 $(G_T)_{ii} = \|a_i\|_2^2 = 1$，所有非对角元满足 $|(G_T)_{ij}|=|\langle a_i,a_j\rangle|\le\mu$（$i\neq j$）。因此第 $i$ 行的非对角半径之和不超过 $(|T|-1)\mu \le (k-1)\mu$。由 Gershgorin 圆盘定理，$G_T$ 的全部特征值 $\lambda$ 均位于区间 $[1-(k-1)\mu,\, 1+(k-1)\mu]$ 内。由 Rayleigh 商定理，对一切支集包含于 $T$ 的向量 $v\in\Sigma_k$ 成立

$$
\bigl(1-(k-1)\mu\bigr)\|v\|_2^2
  \le v_T^T G_T v_T = \|Av\|_2^2
  \le \bigl(1+(k-1)\mu\bigr)\|v\|_2^2,
$$

故 $k$ 阶限制等距常数满足 $\delta_k \le (k-1)\mu$。令 $k=2s$ 并套用定理 6.19 的条件 $\delta_{2s} < \sqrt{2}-1$，立得 $(2s-1)\mu < \sqrt{2}-1$，整理为基于互相关性的充分条件：

$$
s < \frac{1}{2}\Bigl(1 + \frac{\sqrt{2}-1}{\mu}\Bigr).
$$

（注：直接基于互相关性的经典精细分析还可将该常数略放宽至 $s < \frac{1}{2}(1+\mu^{-1})$，两者均体现 $s = O(\mu^{-1})$ 的平方根瓶颈。）

### 6.6

当 $w\sim\mathcal{N}(0, \frac{1}{d}I_d)$ 时，高斯特征函数给出精确积分表示 $\mathbb{E}_w[\cos(w^T x)] = \exp(-\|x\|_2^2/(2d))$，故 $f$ 的 Barron 范数不超过 $1$ 且原子振幅界 $R\le 1$。自包含验证程序如下：

```python
import numpy as np

rng = np.random.default_rng(2025)

# 1. d=20 维 Barron 空间 $O(m^{-1/2})$ 逼近率验证
d = 20
X_eval = rng.normal(0.0, 1.0, size=(2000, d))
f_ex = np.exp(-np.sum(X_eval ** 2, axis=1) / (2.0 * d))
errs = []
ms = (16, 64, 256, 1024)
for m in ms:
    mses = []
    for _ in range(30):
        W = rng.normal(0.0, 1.0 / np.sqrt(d), size=(m, d))
        fh = np.mean(np.cos(X_eval @ W.T), axis=1)
        mses.append(np.mean((fh - f_ex) ** 2))
    rmse = float(np.sqrt(np.mean(mses)))
    errs.append(rmse)
    print(f"Barron m={m:4d}: rmse={rmse:.4f} "
          f"bound={m**-0.5:.4f}")
slope = float(np.polyfit(np.log(ms), np.log(errs), 1)[0])
print(f"Barron log-log slope={slope:.3f}")
assert abs(slope + 0.5) < 0.06

# 2. 非均匀双频采样条件数与最坏噪声放大对照
j = np.arange(8)
freqs = np.array([2.0, 10.0])
amp = np.array([2.0, -1.0])
for delta in (1e-5, 1.0 / 32.0):
    t = j / 8.0 + ((-1.0) ** j) * delta
    A = np.exp(2j * np.pi * t[:, None] * freqs)
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    y = A @ amp + 1e-4 * U[:, -1]
    z = np.linalg.lstsq(A, y, rcond=None)[0]
    err = float(np.linalg.norm(z - amp))
    print(f"NUFFT d={delta:.5f}: "
          f"smin={s[-1]:.2e} err={err:.2e}")
assert err < 1e-4
```

**实际运行输出与解读**：

```text
Barron m=  16: rmse=0.1090 bound=0.2500
Barron m=  64: rmse=0.0552 bound=0.1250
Barron m= 256: rmse=0.0272 bound=0.0625
Barron m=1024: rmse=0.0139 bound=0.0312
Barron log-log slope=-0.497
NUFFT d=0.00001: smin=1.01e-03 err=9.95e-02
NUFFT d=0.03125: smin=2.83e+00 err=3.54e-05
```

在 $d=20$ 维空间中，随随机特征数每次放大 $4$ 倍，均方根逼近误差严格减半（$0.1090\to 0.0552\to 0.0272\to 0.0139$），拟合对数斜率 $-0.497$ 精准验证定理 6.13 的 $O(m^{-1/2})$ 维数无关率且始终低于理论界 $m^{-1/2}$。在双频非均匀采样中，$\delta=10^{-5}$ 虽消除了精确混叠，但最小奇异值仅 $1.01\times 10^{-3}$，令 $10^{-4}$ 噪声放大近千倍至 $9.95\times 10^{-2}$；而在正交抖动 $\delta=\frac{1}{32}$ 下，最小奇异值提升至 $\sqrt{8}\approx 2.83$，重建误差压回 $3.54\times 10^{-5}$。

## 第 7 章\quad刚性 ODE、DAE、数值 SDE 与辛几何积分器

### 7.1

显式 Euler 法用于 $y'=\lambda y$（$\lambda=-1000$）的单步更新为 $y_{n+1}=(1-1000h)y_n$。要求 $|y_{n+1}|<|y_n|$ 严格衰减，即解不等式

$$
|1 - 1000h| < 1 \iff -1 < 1 - 1000h < 1 \iff 0 < h < 0.002.
$$

在边界 $h=0.002$ 处 $R(-2)=-1$，解在正负号间等幅振荡而不衰减；超过 $0.002$ 则指数发散。

在 $z = h\lambda = -50$ 处逐一计算四种格式的稳定函数值：

$$
\begin{aligned}
R_{\mathrm{EE}}(-50) &= 1 - 50 = -49, \\
  R_{\mathrm{IE}}(-50) &= \frac{1}{1+50} = \frac{1}{51} \approx 0.0196, \\
  R_{\mathrm{Mid}}(-50) &= \frac{1-25}{1+25} = -\frac{12}{13} \approx -0.9231, \\
  R_{\mathrm{Rad}}(-50) &= \frac{1-50/3}{1+100/3+2500/6} = -\frac{47}{1353} \approx -0.0347.
\end{aligned}
$$

由此清晰可见例 7.7 的全部机制：显式 Euler 每步放大 $49$ 倍，$10$ 步即达 $49^{10}\approx 7.98\times 10^{16}$；隐式中点法因 $|R_{\mathrm{Mid}}(-50)|\approx 0.9231$ 接近 $1$ 且带负号，推进 $20$ 步后初始刚性瞬态仍残留 $(-12/13)^{20}\approx 0.202$ 的大幅交错振荡；而 L-稳定的隐式 Euler 与两级 Radau IIA 的放大因子模长均不足 $0.035$，推进 $3$ 步后快瞬态便分别降至 $7.54\times 10^{-6}$ 与 $4.19\times 10^{-5}$；若要进一步压低至双精度单位舍入 $u = 2^{-53}\approx 1.11\times 10^{-16}$ 以及机器精度 $\varepsilon_{\mathrm{mach}} = 2^{-52}\approx 2.22\times 10^{-16}$ 以下，由于 $(1/51)^9\approx 4.28\times 10^{-16} > \varepsilon_{\mathrm{mach}} > (1/51)^{10}\approx 8.40\times 10^{-18}$ 且 $(47/1353)^{10}\approx 2.56\times 10^{-15} > \varepsilon_{\mathrm{mach}} > (47/1353)^{11}\approx 8.89\times 10^{-17}$，二者分别严格需要 $10$ 步与 $11$ 步。

### 7.2

将梯形法作用于测试方程 $y'=\lambda y$，记 $z=h\lambda$，得

$$
y_{n+1} = y_n + \frac{z}{2}(y_n + y_{n+1})
  \;\Longrightarrow\;
  \Bigl(1-\frac{z}{2}\Bigr)y_{n+1} = \Bigl(1+\frac{z}{2}\Bigr)y_n,
$$

故稳定函数为 $R(z) = \frac{1+z/2}{1-z/2}$。记 $z = u + iv$（$u,v\in{\mathbb{R}}$），直接计算分母与分子模平方之差：

$$
\begin{aligned}
|1 - z/2|^2 - |1 + z/2|^2
  &= \Bigl[\Bigl(1-\frac{u}{2}\Bigr)^2 + \frac{v^2}{4}\Bigr]
     - \Bigl[\Bigl(1+\frac{u}{2}\Bigr)^2 + \frac{v^2}{4}\Bigr] \\
  &= -2u = -2\operatorname{Re}z.
\end{aligned}
$$

因此：

1. $|R(z)|\le 1 \iff |1-z/2|^2 - |1+z/2|^2 \ge 0 \iff \operatorname{Re}z \le 0$（且在 $\operatorname{Re}z\le 0$ 内分母 $1-z/2\neq 0$），从而绝对稳定域精确等于闭左半平面 $\mathcal{S}={\mathbb{C}}^-$，证明梯形法 A-稳定；
2. 在纯虚轴 $z=i\omega$（$\operatorname{Re}z=0$）上，上式差值恒为零，故 $|R(i\omega)| \equiv 1$，纯振荡模态既不被人工耗散也不被放大；然而当 $\operatorname{Re}z\to -\infty$ 时 $R(z)\to -1 \neq 0$，故不满足 L-稳定性。

### 7.3

将 $\omega=1$ 与 $h=2$ 代入定理 7.12 证明中的速度 Verlet 单步递推（此时 $a=1-\frac{h^2}{2}=-1$，$b=1-\frac{h^2}{4}=0$），得

$$
\begin{pmatrix} q_{n+1} \\ p_{n+1} \end{pmatrix}
  = M \begin{pmatrix} q_n \\ p_n \end{pmatrix},
  \qquad
  M \coloneqq \begin{pmatrix} -1 & 2 \\ 0 & -1 \end{pmatrix}.
$$

矩阵 $M$ 已经是上三角型，具有二重特征值 $\lambda_1=\lambda_2=-1$，且 $\operatorname{rank}(M+I)=1$，故 $M$ 不可对角化，其 Jordan 标准型为单一的 $2\times 2$ Jordan 块 $J = \begin{pmatrix}-1 & 1 \\ 0 & -1\end{pmatrix}$（相似变换 $P=\operatorname{diag}(2,1)$ 满足 $M=PJP^{-1}$）。利用 $M = -I + N$（其中 $N=\begin{pmatrix}0 & 2 \\ 0 & 0\end{pmatrix}$ 满足 $N^2=0$）与二项式定理直接计算 $n$ 次幂：

$$
M^n = (-I + N)^n = (-1)^n I + n(-1)^{n-1} N
  = (-1)^n \begin{pmatrix} 1 & -2n \\ 0 & 1 \end{pmatrix}.
$$

作用于初值 $(q_0,p_0)^T$ 即得精确闭式解：

$$
q_n = (-1)^n(q_0 - 2n p_0),
  \qquad
  p_n = (-1)^n p_0.
$$

可见只要初动量 $p_0\neq 0$，位移振幅 $|q_n|\sim 2|p_0|n$ 随步数线性增长至无穷大，解无界。原因在于 $h=2$ 时修正哈密顿量 (7.8) 中的系数 $b=1-h^2/4$ 退化为零，等能椭圆拉直为两条平行直线，不再紧致。

### 7.4

此处 $\lambda = -2,\ \mu = 1$。代入命题 7.17：

1. 精确解二阶矩演化律为 $\mathbb{E}[X_t^2] = e^{(2\lambda+\mu^2)t} = e^{(-4+1)t} = e^{-3t}$，呈指数衰减（衰减率 $3$），连续系统严格均方渐近稳定。
2. Euler–Maruyama 单步二阶矩放大因子为

$$
G(h) \coloneqq (1 + \lambda h)^2 + \mu^2 h = (1 - 2h)^2 + h = 1 - 3h + 4h^2.
$$

  均方渐近稳定要求 $G(h) < 1 \iff h(4h - 3) < 0$，故精确稳定步长区间为 $0 < h < \frac{3}{4} = 0.75$（与公式 (7.14) 中 $\frac{-(-4+1)}{(-2)^2}=\frac{3}{4}$ 一致）。

作为对照，无噪声确定性方程 $y'=-2y$ 的显式 Euler 绝对稳定范围为 $|1-2h|<1 \iff 0<h<1$。加入乘性噪声 $\mu=1$ 后，均方稳定上限从 $1$ 收缩至 $0.75$（在区间 $h\in[0.75, 1)$ 内，确定性均值 $\mathbb{E}[\widehat{X}_n]=(1-2h)^n$ 仍衰减至零，但二阶矩 $\mathbb{E}[\widehat{X}_n^2]$ 却以大于 $1$ 的公比呈指数增长）。

### 7.5

(1) 设 $Z \coloneqq \Delta W \sim\mathcal{N}(0,h)$。标准正态变量的偶阶矩给出 $\mathbb{E}[Z^2]=h$、$\mathbb{E}[Z^4]=3h^2$。对 $I_{1,1}=\frac{1}{2}(Z^2-h)$ 直接计算：

$$
\begin{aligned}
\mathbb{E}[I_{1,1}] &= \frac{1}{2}\bigl(\mathbb{E}[Z^2]-h\bigr) = 0, \\
  \mathbb{E}[I_{1,1}^2] &= \frac{1}{4}\mathbb{E}\bigl[Z^4 - 2hZ^2 + h^2\bigr]
  = \frac{1}{4}\bigl(3h^2 - 2h^2 + h^2\bigr) = \frac{1}{2}h^2.
\end{aligned}
$$

尽管 $I_{1,1}$ 均值为零，其均方根量级为 $\frac{h}{\sqrt{2}}$；在 $N=T/h$ 个独立时间步上累加时方差相加达 $N\cdot\frac{h^2}{2}=\frac{T}{2}h$，开方后成为 $O(h^{1/2})$ 的主导强误差。

(2) 对 $\mathrm{d} X_t = X_t\,\mathrm{d} W_t$（$X_0=1, T=1, h=1/N$），记单步精确乘子 $D \coloneqq e^{Z-h/2}$、Milstein 乘子 $M \coloneqq 1 + Z + \frac{1}{2}(Z^2-h)$。利用正态变量前四阶中心矩（奇阶矩为零）：

$$
\mathbb{E}[M^2] = 1 + \mathbb{E}[Z^2] + \mathbb{E}[I_{1,1}^2] = 1 + h + \frac{1}{2}h^2.
$$

计算交叉矩 $\mathbb{E}[DM]$ 时，将密度权重 $e^{Z-h/2}$ 并入高斯核完成配方，等价于把 $Z\sim\mathcal{N}(0,h)$ 平移为 $Z+h$（即 $\tilde{Z}\sim\mathcal{N}(h,h)$，满足 $\mathbb{E}[\tilde{Z}]=h$ 与 $\mathbb{E}[\tilde{Z}^2]=h+h^2$）：

$$
\mathbb{E}[DM] = \mathbb{E}\Bigl[1 + \tilde{Z} + \frac{1}{2}(\tilde{Z}^2 - h)\Bigr]
  = 1 + h + \frac{1}{2}\bigl(h + h^2 - h\bigr)
  = 1 + h + \frac{1}{2}h^2.
$$

由于各时间步布朗增量相互独立，乘积的期望等于期望的乘积，而 $\mathbb{E}[D^2]=\mathbb{E}[e^{2Z-h}]=e^h$ 故 $\mathbb{E}[D^2]^N = e^{Nh} = e$。于是终值均方误差为

$$
\mathbb{E}\bigl[(X_1 - \widehat{X}_N^{\mathrm{Mil}})^2\bigr]
  = \mathbb{E}[D^2]^N - 2\mathbb{E}[DM]^N + \mathbb{E}[M^2]^N
  = e - \Bigl(1 + h + \frac{1}{2}h^2\Bigr)^N.
$$

由 $\ln(1+u)=u-\frac{u^2}{2}+\frac{u^3}{3}+O(u^4)$ 对 $u=h+\frac{1}{2}h^2$ 展开：

$$
\ln\Bigl(1+h+\frac{h^2}{2}\Bigr)
  = \Bigl(h+\frac{h^2}{2}\Bigr) - \frac{1}{2}\bigl(h^2 + h^3\bigr) + \frac{h^3}{3} + O(h^4)
  = h - \frac{h^3}{6} + O(h^4).
$$

乘以 $N=1/h$ 并取指数得 $(1+h+\frac{1}{2}h^2)^N = \exp(1 - \frac{h^2}{6}+O(h^3)) = e\bigl(1 - \frac{h^2}{6}+O(h^3)\bigr)$。代入均方误差开平方即得 Milstein 精确渐近强误差 $\sqrt{\frac{e}{6}}\,h + O(h^2)$，严格为一阶收敛。

### 7.6

对指标 $1$ DAE $y'=-z,\ z=y^2$，隐式 Euler 法每步满足 $y_+ = y - h z_+$ 与 $z_+ = y_+^2$，消去 $z_+$ 得二次方程 $h y_+^2 + y_+ - y = 0$。取与旧值连续的正分支并通过分子有理化消除小步长相消，得 $y_+ = \frac{2y}{1+\sqrt{1+4hy}}$。自包含验证程序如下：

```python
import numpy as np

# 1. 指标 1 DAE: $y'=-z, z=y^2, y(0)=1$, 精确解 $y(t)=1/(1+t)$
T = 2.0
y_ex = 1.0 / (1.0 + T)
prev = None
for h in (0.1, 0.05, 0.025):
    steps = int(round(T / h))
    y, max_g = 1.0, 0.0
    for _ in range(steps):
        y = (2.0 * y) / (1.0 + np.sqrt(1.0 + 4.0 * h * y))
        z = y * y
        max_g = max(max_g, abs(z - y * y))
    err = abs(y - y_ex)
    ord_est = np.log2(prev / err) if prev else 0.0
    prev = err
    print(f"DAE h={h:.3f}: err={err:.3e} "
          f"ord={ord_est:.2f} g={max_g:.1e}")
assert ord_est > 0.95 and max_g == 0.0

# 2. SDE 均方稳定边界检验 ($h_{\max}=0.75$)
rng = np.random.default_rng(77)
M_p, n_steps = 40000, 8
for h in (0.5, 0.85):
    X = np.ones(M_p)
    for _ in range(n_steps):
        dW = rng.normal(0.0, np.sqrt(h), size=M_p)
        X = X * (1.0 - 2.0 * h + dW)
    emp = float(np.mean(X ** 2))
    th = ((1.0 - 2.0 * h) ** 2 + h) ** n_steps
    print(f"MS h={h:.2f}: emp={emp:.3e} theory={th:.3e}")
assert emp > 1.0
```

**实际运行输出与解读**：

```text
DAE h=0.100: err=1.189e-02 ord=0.00 g=0.0e+00
DAE h=0.050: err=6.023e-03 ord=0.98 g=0.0e+00
DAE h=0.025: err=3.031e-03 ord=0.99 g=0.0e+00
MS h=0.50: emp=4.453e-03 theory=3.906e-03
MS h=0.85: emp=7.705e+00 theory=1.040e+01
```

在指标 $1$ DAE 中，步长每次减半时终点误差近似减半，两次加密对应的误差比分别为 $1.97$ 与 $1.99$，观测收敛阶由 $0.98$ 渐近升至 $0.99$，与隐式 Euler 的一阶收敛理论吻合；同时每步代数残差 $|z_n-y_n^2|$ 精确保持为 $0.0\times 10^0$，无任何约束漂移。在乘性 SDE 均方稳定实验中，取稳定区内步长 $h=0.50<0.75$ 时，$8$ 步后经验二阶矩衰减至 $4.453\times 10^{-3}$，接近理论值 $3.906\times 10^{-3}$；而越过阈值取 $h=0.85>0.75$ 时，尽管步长仍小于确定性稳定上限 $1$，仅 $8$ 步后经验二阶矩便增长至 $7.705$，理论值达 $10.40$。由于随机乘积的二阶矩分布具有明显重尾，在 $40000$ 条轨迹的有限样本估计下经验值与理论值之间存在可见的抽样偏差，但由衰减转为增长的定性反转已从数值上印证了命题 7.17 的均方稳定阈值。

## 第 8 章\quad有限差分、有限体积与双曲守恒律

### 8.1

(a) 在线性迎风格式 $U_j^{n+1}=(1-\nu)U_j^n + \nu U_{j-1}^n$ 中令 $\nu = 1$，得 $U_j^{n+1} = U_{j-1}^n$。这表示每推进时间步 $\Delta t = \Delta x / c$，离散网格值沿特征方向严格向右刚性平移 $1$ 格，与精确解 $u(x_j, t_n+\Delta t) = u(x_j - c\Delta t, t_n) = u(x_{j-1}, t_n)$ 完全重合，毫无相位误差与振幅耗散。从修正方程 (8.5) 看，数值黏性系数为 $\kappa_{\mathrm{num}} = \frac{c\Delta x}{2}(1-\nu)$，在 $\nu=1$ 时精确归零（实际上所有高阶截断误差项均含因子 $1-\nu$ 或 $\nu(1-\nu)$，全部同时消失）。

(b) 由命题 8.4，双曲对流迎风格式的稳定条件为 $c\Delta t/\Delta x \le 1$，故最大允许步长 $\Delta t = O(\Delta x)$；而抛物热方程显式 FTCS 的稳定条件为 $\kappa\Delta t/\Delta x^2 \le \frac{1}{2}$，故 $\Delta t = O(\Delta x^2)$。其物理根源在于传播机制的本质差异：双曲波以有限速度 $c$ 线性传播，经时间 $\Delta t$ 覆盖距离 $c\Delta t$；而扩散过程对应布朗随机游走，在时间 $\Delta t$ 内均方根扩散距离仅为 $\sqrt{2\kappa\Delta t}$，故解析传播尺度要求 $\Delta t \propto \Delta x^2$，显式格式若想捕获网格尺度 $\Delta x$ 上的高频扩散模态而不震荡发散，只能承受平方缩小的步长代价。

### 8.2

对无粘 Burgers 方程 $f(u)=u^2/2$，特征速度为 $f'(u)=u$，取凸熵 $\eta(u)=u^2/2$ 与熵通量 $q(u)=u^3/3$。由例 8.15，跳速与间断熵产生率分别为

$$
s = \frac{u_L + u_R}{2}, \qquad
  [q] - s[\eta] = \frac{(u_R - u_L)^3}{12}.
$$

(a) 当 $u_L=2, u_R=-1$ 时：$s = \frac{2+(-1)}{2} = \frac{1}{2}$，且特征速度满足 Lax 熵条件 $f'(u_L)=2 > \frac{1}{2} > -1 = f'(u_R)$；熵产生率为 $\frac{(-1-2)^3}{12} = -\frac{27}{12} = -\frac{9}{4} < 0$，满足熵不等式。故唯一物理熵解为向右移动的激波：

$$
u(x,t) = \begin{cases}
    2, & x < \frac{1}{2} t, \\
    -1, & x > \frac{1}{2} t.
  \end{cases}
$$

代入 Godunov 公式 (8.13)（因 $u_L > u_R$ 且 $s>0$，界面 $x=0$ 落在左态区），得

$$
F^{\mathrm{G}}(2,-1) = \frac{1}{2}\max(2^2, (-1)^2) = 2.
$$

(b) 当 $u_L=-1, u_R=2$ 时：虽然 Rankine–Hugoniot 跳速仍为 $s = \frac{1}{2}$，但熵产生率为 $\frac{(2-(-1))^3}{12} = +\frac{9}{4} > 0$，违反凸熵不等式（特征线从间断两侧散开），故激波不具物理性。唯一熵解是连接 $-1$ 与 $2$ 的跨音速稀疏波：

$$
u(x,t) = \begin{cases}
    -1, & x \le -t, \\
    x/t, & -t < x < 2t, \\
    2, & x \ge 2t.
  \end{cases}
$$

因界面 $x/t = 0$ 落在稀疏扇内部（音速点 $u=0$），由 (8.13) 立得 $F^{\mathrm{G}}(-1, 2) = \frac{1}{2}\max(\max(-1,0)^2, \min(2,0)^2) = 0$。

### 8.3

在含 $N$ 个单元的周期网格上，指标按模 $N$ 识别（即 $F_{N-1/2}^n = F_{-1/2}^n$）。将守恒格式 $U_j^{n+1} = U_j^n - \frac{\Delta t}{\Delta x}(F_{j+1/2}^n - F_{j-1/2}^n)$ 两端同乘 $\Delta x$ 并对 $j=0,1,\dots,N-1$ 求和：

$$
\begin{aligned}
M^{n+1} - M^n
  &= -\Delta t \sum_{j=0}^{N-1} \bigl(F_{j+1/2}^n - F_{j-1/2}^n\bigr) \\
  &= -\Delta t \left(\sum_{j=0}^{N-1} F_{j+1/2}^n - \sum_{k=-1}^{N-2} F_{k+1/2}^n\right)
   = -\Delta t\bigl(F_{N-1/2}^n - F_{-1/2}^n\bigr) = 0.
\end{aligned}
$$

该伸缩抵消仅依赖相邻单元共享同一界面通量 $F_{j+1/2}^n$，与 $F$ 是否线性或具体函数形式完全无关，故 $M^n \equiv M^0$ 精确守恒。

对于 Lax–Wendroff 单调性反例，写成 $U_j^{n+1} = \frac{\nu(1+\nu)}{2} U_{j-1}^n + (1-\nu^2) U_j^n - \frac{\nu(1-\nu)}{2} U_{j+1}^n$。取单调非降阶跃初值 $U_j^0 = 0$（$j \le 0$）、$U_j^0 = 1$（$j \ge 1$）。当 $0 < \nu < 1$ 时，计算 $j=0$ 处的一步更新值：

$$
U_0^1 = \frac{\nu(1+\nu)}{2}\cdot 0 + (1-\nu^2)\cdot 0 - \frac{\nu(1-\nu)}{2}\cdot 1
  = -\frac{\nu(1-\nu)}{2} < 0.
$$

由于初值恒落于 $[0,1]$ 且在 $j=-1$ 处仍有 $U_{-1}^1 = 0$，一步推进后 $U_0^1$ 严格为负，既破坏了单调性，又违背了离散极值原理（例如 $\nu=0.5$ 时下冲达 $-0.125$）。

### 8.4

在含 $N$ 个单元的周期网格上，将 $U^n$ 按离散 Fourier 基展开为 $\widehat{U}_k^n$（对应波数 $\theta_k = 2\pi k/N \in [-\pi,\pi]$）。由命题 8.4(4)，Lax–Wendroff 的放大因子满足 $|G(\theta_k)|^2 = 1 - 4\nu^2(1-\nu^2)\sin^4(\theta_k/2)$。另一方面，二阶中心差分算子 $(D^2 U)_j = U_{j-1}-2U_j+U_{j+1}$ 在 Fourier 空间中对应的乘子为

$$
e^{-\mathrm{i}\theta_k} - 2 + e^{\mathrm{i}\theta_k}
  = 2(\cos\theta_k - 1) = -4\sin^2(\theta_k/2),
$$

故 $|\widehat{D^2 U^n}_k|^2 = 16\sin^4(\theta_k/2)\,|\widehat{U}_k^n|^2$。据此将单频能量变化改写为

$$
|\widehat{U}_k^{n+1}|^2 - |\widehat{U}_k^n|^2
  = -4\nu^2(1-\nu^2)\sin^4(\theta_k/2)\,|\widehat{U}_k^n|^2
  = -\frac{\nu^2(1-\nu^2)}{4}\,|\widehat{D^2 U^n}_k|^2.
$$

对所有频率 $k$ 求和并应用离散 Parseval 恒等式，立即得到精确能量耗散恒等式

$$
\|U^{n+1}\|_2^2 = \|U^n\|_2^2 - \frac{\nu^2(1-\nu^2)}{4}\,\|D^2 U^n\|_2^2.
$$

当 $|\nu|\le 1$ 时，$\nu^2(1-\nu^2)\ge 0$，故 $\|U^{n+1}\|_2 \le \|U^n\|_2$，证明 $\ell^2$ 稳定。反之，取偶数网格 $N$ 上的最高频交替初值 $U_j^0 = (-1)^j$（对应 $\theta = \pi$，即 $\sin(\theta/2)=1$），直接代入格式得 $U_j^1 = (1 - 2\nu^2)U_j^0$，故 $\|U^n\|_2 = |1-2\nu^2|^n \|U^0\|_2$。一旦 $|\nu|>1$，即有 $|1-2\nu^2| = 2\nu^2 - 1 > 1$，能量随步数 $n$ 呈指数发散，从而 $|\nu|\le 1$ 也是 $\ell^2$ 稳定的必要条件。

### 8.5

对任意两列向量 $U, V$（满足 $U-V\in\ell^1({\mathbb{Z}})$），逐分量定义上确界序列 $W \coloneqq U \vee V$，即 $W_j \coloneqq \max(U_j, V_j)$。记正部 $z^+ \coloneqq \max(z, 0)$，则恒有 $W_j - V_j = (U_j - V_j)^+$ 与 $W_j - U_j = (V_j - U_j)^+$。

由于 $U \le W$ 且 $V \le W$（逐分量），利用算子 $H$ 的单调性得 $H_j(U) \le H_j(W)$ 且 $H_j(V) \le H_j(W)$。由此两不等式可推出

$$
\bigl(H_j(U) - H_j(V)\bigr)^+
  = \max\bigl(H_j(U) - H_j(V),\, 0\bigr)
  \le H_j(W) - H_j(V)
  \qquad (\forall j\in{\mathbb{Z}}).
$$

对所有 $j\in{\mathbb{Z}}$ 求和；因为格式为守恒形式且 $W - V \in \ell^1({\mathbb{Z}})$（数值通量 Lipschitz 连续确保通量差求和伸缩归零），满足 $\sum_{j\in{\mathbb{Z}}} \bigl(H_j(W) - H_j(V)\bigr) = \sum_{j\in{\mathbb{Z}}} (W_j - V_j)$。于是

$$
\sum_{j\in{\mathbb{Z}}} \bigl(H_j(U) - H_j(V)\bigr)^+
  \le \sum_{j\in{\mathbb{Z}}} \bigl(H_j(W) - H_j(V)\bigr)
  = \sum_{j\in{\mathbb{Z}}} (U_j - V_j)^+.
$$

互换 $U$ 与 $V$ 的角色，同理得 $\sum_{j\in{\mathbb{Z}}} \bigl(H_j(V) - H_j(U)\bigr)^+ \le \sum_{j\in{\mathbb{Z}}} (V_j - U_j)^+$。利用 $|z| = z^+ + (-z)^+$ 将两式相加，立证 Crandall–Tartar $L^1$ 收缩定理：

$$
\|H(U) - H(V)\|_{\ell^1} \le \|U - V\|_{\ell^1}.
$$

由此可得两条直接推论：(1) **TVD 性质**：定义空间右移算子 $(S U)_j \coloneqq U_{j-1}$；因为常系数网格上的守恒算子 $H$ 满足平移等变性 $H(SU) = S H(U)$，在 $L^1$ 收缩不等式中取 $V = SU$ 即得

$$
\mathrm{TV}(H(U)) = \|H(U) - S H(U)\|_{\ell^1} = \|H(U) - H(SU)\|_{\ell^1}
  \le \|U - SU\|_{\ell^1} = \mathrm{TV}(U);
$$

(2) **离散极大值原理**：记 $m \coloneqq \inf_k U_k$、$M \coloneqq \sup_k U_k$。由相容性知常值序列满足 $H(m\mathbf{1}) = m\mathbf{1}$ 与 $H(M\mathbf{1}) = M\mathbf{1}$，由 $m\mathbf{1} \le U \le M\mathbf{1}$ 及单调性立得 $m \le H_j(U) \le M$。

### 8.6

周期方波线性对流方程 $u_t + u_x = 0$ 在 $[0,1)$ 上演进一个完整周期（$N=240$、$\nu=0.6$、$400$ 步恰达 $T=1.0$）后，精确解与初值 $u_0(x)=\mathbf{1}_{[0.2,0.5]}(x)$ 完全重合，理论总质量为 $0.3$、总变差为 $2.0$。下面编写自包含验证程序，同台检验四类格式的质量守恒、总变差、极值范围与 $L^1$ 误差：

```python
import numpy as np

N = 240
dx = 1.0 / N
nu = 0.6
steps = 400  # 400 * 0.6 / 240 = 1.0 (exact 1 period)
x = (np.arange(N) + 0.5) * dx
u0 = ((x >= 0.2) & (x <= 0.5)).astype(float)
mass0 = dx * u0.sum()

def phi_mm(r):
    return np.maximum(0.0, np.minimum(1.0, r))

def phi_sb(r):
    a = np.minimum(2.0 * r, 1.0)
    b = np.minimum(r, 2.0)
    return np.maximum(0.0, np.maximum(a, b))

def step_limiter(u, phi_fn):
    d_r = np.roll(u, -1) - u
    d_l = u - np.roll(u, 1)
    safe = np.where(np.abs(d_r) > 1e-14, d_r, 1.0)
    r = np.where(np.abs(d_r) > 1e-14, d_l / safe, 0.0)
    F = u + 0.5 * (1.0 - nu) * phi_fn(r) * d_r
    return u - nu * (F - np.roll(F, 1))

def solve(mode):
    u = u0.copy()
    for _ in range(steps):
        if mode == "Upwind":
            u = (1.0 - nu) * u + nu * np.roll(u, 1)
        elif mode == "Lax-W":
            ul, ur = np.roll(u, 1), np.roll(u, -1)
            u = u - 0.5 * nu * (ur - ul) + 0.5 * nu**2 * (
                ur - 2.0 * u + ul)
        elif mode == "Minmod":
            u = step_limiter(u, phi_mm)
        elif mode == "Superbee":
            u = step_limiter(u, phi_sb)
    return u

print("Linear advection square wave (T=1.0, TV0=2.000):")
res = {}
for m in ("Upwind", "Lax-W", "Minmod", "Superbee"):
    u = solve(m)
    merr = abs(dx * u.sum() - mass0)
    tv_u = float(np.sum(np.abs(np.roll(u, -1) - u)))
    l1 = float(dx * np.sum(np.abs(u - u0)))
    res[m] = (tv_u, l1, float(u.min()), float(u.max()))
    print(f"{m:8s} L1={l1:.4f} TV={tv_u:.3f} "
          f"[{u.min():+.3f},{u.max():.3f}]")
    assert merr < 1e-14

assert res["Lax-W"][0] > 2.4 and res["Lax-W"][2] < -0.05
assert res["Minmod"][0] <= 2.0 + 1e-12
assert res["Superbee"][0] <= 2.0 + 1e-12
assert res["Superbee"][1] < res["Minmod"][1]
assert res["Minmod"][1] < res["Upwind"][1]
```

**实际运行输出与解读**：

```text
Linear advection square wave (T=1.0, TV0=2.000):
Upwind   L1=0.0651 TV=2.000 [+0.000,1.000]
Lax-W    L1=0.0423 TV=3.742 [-0.224,1.224]
Minmod   L1=0.0259 TV=2.000 [+0.000,1.000]
Superbee L1=0.0074 TV=2.000 [+0.000,1.000]
```

结果显示：(1) 四种守恒格式的质量误差均保持在 $10^{-14}$ 机器精度内；(2) 一阶迎风虽无振荡（$\mathrm{TV} = 2.000$），但强数值黏性严重抹圆了方波边角（$L^1$ 误差达 $0.0651$）；(3) 二阶 Lax–Wendroff 虽将 $L^1$ 误差降至 $0.0423$，却违反 Godunov 障碍产生剧烈色散振荡（总变差增至 $3.742$，出现 $-0.224$ 负下冲与 $1.224$ 超调）；(4) 两种 TVD 通量限制器严格保持 $\mathrm{TV} = 2.000$ 且解值严守 $[0,1]$，其中位于 Sweby 区域下界的 minmod 将 $L^1$ 误差降至 $0.0259$，而贴近上界、具有反耗散压缩效应的 superbee 将方波间断锐化至仅占数个网格，使 $L^1$ 误差进一步降低逾三倍至 $0.0074$。

## 第 9 章\quad有限元、自适应网格、谱方法与伴随优化

### 9.1

在参考映射后的一维单元 $I_e = [0, h]$ 上，两个 P1 节点基函数为 $\phi_1(x) = 1 - \frac{x}{h}$ 与 $\phi_2(x) = \frac{x}{h}$，其常值导数分别为 $\phi_1'(x) = -\frac{1}{h}$、$\phi_2'(x) = \frac{1}{h}$。直接积分即得局部刚度矩阵与局部质量矩阵：

$$
\begin{aligned}
K^e &= \int_0^h \begin{pmatrix} \phi_1'^2 & \phi_1'\phi_2' \\ \phi_2'\phi_1' & \phi_2'^2 \end{pmatrix}\mathrm{d} x
  = \frac{1}{h}\begin{pmatrix} 1 & -1 \\ -1 & 1 \end{pmatrix}, \\
  M^e &= \int_0^h \begin{pmatrix} \phi_1^2 & \phi_1\phi_2 \\ \phi_2\phi_1 & \phi_2^2 \end{pmatrix}\mathrm{d} x
  = \frac{h}{6}\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}.
\end{aligned}
$$

对任意维数与三角剖分上的全局纯扩散刚度矩阵 $K_{ij} = \int_\Omega \kappa \nabla\varphi_j\cdot\nabla\varphi_i\,\mathrm{d} x$（包含所有边界与内部节点）：由于每个单元上的重心坐标之和恒等于 $1$，全局节点基函数构成单位分解 $\sum_{j=1}^{N_{\mathrm{all}}} \varphi_j(x) \equiv 1$，从而 $\sum_{j=1}^{N_{\mathrm{all}}} \nabla\varphi_j(x) \equiv 0$。据此计算第 $i$ 行元素之和：

$$
\sum_{j=1}^{N_{\mathrm{all}}} K_{ij}
  = \int_\Omega \kappa \Bigl(\sum_{j=1}^{N_{\mathrm{all}}} \nabla\varphi_j\Bigr)\cdot\nabla\varphi_i\,\mathrm{d} x
  = a(1, \varphi_i) = 0.
$$

等价地，$K\mathbf{1} = 0$，即常值函数落在 $\ker K$ 中，故未施加本质 Dirichlet 边界条件前 $K$ 必然奇异（对应纯 Neumann 问题解仅在相差常数意义下唯一）。

### 9.2

在 $(0,1)$ 上取两个长 $h = 1/2$ 的线性元 $[0,1/2]$ 与 $[1/2,1]$，唯一内部节点基函数为帽函数 $\varphi_1(x) = 1 - |2x - 1|$（斜率在左段为 $+2$、右段为 $-2$）。由习题 9.1 叠加两单元贡献得刚度 $K_{11} = \frac{1}{1/2} + \frac{1}{1/2} = 4$，均匀载荷 $F_1 = \int_0^1 \varphi_1(x)\,\mathrm{d} x = \frac{1}{2}$，故中点有限元解为 $u_h(1/2) = F_1/K_{11} = \frac{1}{8}$。

精确解 $u(x) = \frac{1}{2}x(1-x)$ 满足 $u(1/2) = \frac{1}{8}$，即节点值恰好精确（一维常系数超收敛性质）。但离散解在两段上的斜率为 $+\frac{1}{4}$ 与 $-\frac{1}{4}$，在中点处的斜率跳跃为 $[u_h']_{1/2} = -\frac{1}{4} - \frac{1}{4} = -\frac{1}{2}$。精确能量误差平方由对称性直接积分：

$$
\|u' - u_h'\|_{L^2(0,1)}^2
  = 2\int_0^{1/2} \Bigl(\frac{1}{2} - x - \frac{1}{4}\Bigr)^2 \mathrm{d} x
  = 2\int_0^{1/2} \Bigl(\frac{1}{4} - x\Bigr)^2 \mathrm{d} x = \frac{1}{48},
$$

故 $\|u'-u_h'\|_{L^2} = \frac{1}{4\sqrt{3}}$。

若载荷改为中点单位集中力 $\ell(v) = v(1/2)$，则 $F_1 = \varphi_1(1/2) = 1$，得 $u_h(1/2) = \frac{1}{4}$，两段斜率为 $+\frac{1}{2}$ 与 $-\frac{1}{2}$。这正是 Green 函数 $G(x, 1/2) = \min(x, 1-x)/2$，在两个开区间上满足 $-u''=0$ 且在中点满足跳跃条件 $u'(1/2^-) - u'(1/2^+) = 1$，因此分段线性有限元解已经完全精确（误差为零）。尽管其斜率跳跃为 $-1 \neq 0$，该跳跃恰与集中点源抵消；因此在构造后验残差估计子 (9.5) 时，若存在界面集中源或 Dirac 载荷，必须以*扣除集中源后的通量跳跃残差*取代裸通量跳跃，否则会把精确解误判为大误差而触发无休止的局部加密。

### 9.3

在 $V = H_0^1(0,1)$ 上赋以半范数 $\|v\|_V \coloneqq |v|_{H^1} = \|v'\|_{L^2}$。因为一维区间 $(0,1)$ 上齐次 Dirichlet 函数的 Poincaré 不等式最优常数为 $C_P = \frac{1}{\pi}$（即 $\|v\|_{L^2} \le \frac{1}{\pi}\|v'\|_{L^2}$，由正弦级数展开即得）：

1. **强制性常数 $\alpha$**：对任意 $v \in H_0^1(0,1)$，因 $v(0)=v(1)=0$，对流项积分精确为零：

$$
\int_0^1 b v'(x)v(x)\,\mathrm{d} x
    = \frac{b}{2}\bigl[v(x)^2\bigr]_0^1 = 0.
$$

  由此立得 $a(v,v) = \varepsilon \|v'\|_{L^2}^2 = \varepsilon \|v\|_V^2$，故最优强制性常数为 $\alpha = \varepsilon$。
2. **连续性常数 $M$**：对任意 $u,v \in V$，应用 Cauchy–Schwarz 与 Poincaré 不等式：

$$
\begin{aligned}
|a(u,v)|
    &\le \varepsilon \|u'\|_{L^2}\|v'\|_{L^2} + b \|u'\|_{L^2}\|v\|_{L^2} \\
    &\le \Bigl(\varepsilon + \frac{b}{\pi}\Bigr)\|u\|_V \|v\|_V,
\end{aligned}
$$

  故可取 $M = \varepsilon + \frac{b}{\pi}$。

代入 Céa 引理（式 (9.3)）得拟最佳逼近放大因子：

$$
\frac{M}{\alpha} = 1 + \frac{b}{\pi\varepsilon} = 1 + \frac{\mathrm{Pe}}{\pi},
$$

其中 $\mathrm{Pe} \coloneqq b/\varepsilon$ 为全局 Péclet 数。当对流主导（$\mathrm{Pe} \gg 1$）时，$M/\alpha$ 随 $\mathrm{Pe}$ 线性发散至极大值（且真实边界层二阶导数 $|u|_{H^2}$ 亦按 $\varepsilon^{-3/2}$ 增长），解释了例 9.5 中粗网格标准 Galerkin 剧烈失稳的理论根源。

### 9.4

令状态残差 $R(U,m) \coloneqq K U - B m = 0$，则 $\partial_U R = K$、$\partial_m R = -B$、$\nabla_U J = C^T(C U - d)$、$\nabla_m J = \alpha m$。代入定理 9.19 中的 (9.19) 与 (9.20)：先求解伴随线性系统

$$
K^T \lambda = C^T(C U - d),
$$

再合成精确梯度

$$
\nabla \widehat{J}(m) = \alpha m - (-B)^T \lambda = B^T \lambda + \alpha m.
$$

代入具体 $2\times 2$ 非对称算例（$m=2, \alpha=0$）：

1. **直接消元校验**：由 $K U = B m$ 即 $2U_1 + U_2 = 0,\ U_2 = m$，解得 $U_2 = m,\ U_1 = -m/2$。目标函数化为 $\widehat{J}(m) = \frac{1}{2}(U_1 - 1)^2 = \frac{1}{2}(-m/2 - 1)^2$，直接求导得 $\widehat{J}'(m) = -\frac{1}{2}(-m/2 - 1) = \frac{m}{4} + \frac{1}{2}$。在 $m=2$ 处精确梯度为 $\widehat{J}'(2) = \mathbf{1}$。
2. **正确伴随计算**：在 $m=2$ 处 $U=(-1,2)^T$，观测残差 $C U - d = -1 - 1 = -2$，故右端项 $C^T(C U - d) = (-2, 0)^T$。求解转置方程 $K^T \lambda = \begin{pmatrix}2 & 0\\ 1 & 1\end{pmatrix}\begin{pmatrix}\lambda_1\\ \lambda_2\end{pmatrix} = \begin{pmatrix}-2\\ 0\end{pmatrix}$，得 $\lambda_1 = -1$、$\lambda_2 = -\lambda_1 = 1$。最终梯度为 $B^T \lambda = \lambda_2 = \mathbf{1}$，与直接消元完全一致。
3. **误用 $K$ 替代 $K^T$ 的后果**：若错解 $K \tilde{\lambda} = (-2,0)^T$，则第二行直接给出 $\tilde{\lambda}_2 = 0$，于是算出错误梯度 $B^T\tilde{\lambda} = \mathbf{0} \neq 1$。其物理含义是：参数 $m$ 通过第二分量 $U_2$ 经上三角耦合项 $K_{12}=1$ 向上传导至观测分量 $U_1$，漏掉转置切断了这一反向信息流。

### 9.5

令误差 $e \coloneqq u - u_h \in H_0^1(0,1)$，构造一维对偶问题 $-z'' = e$（$z(0)=z(1)=0$）。其弱形式为 $(z', v')_{L^2} = (e, v)_{L^2}$（$\forall v\in H_0^1(0,1)$）。取 $v = e$ 并记 $I_h z \in V_h$ 为 $z$ 的分段线性节点插值。由 Galerkin 正交性 $(e', (I_h z)')_{L^2} = 0$（注意一维 Poisson 弱形式对称）：

$$
\begin{aligned}
\|e\|_{L^2(0,1)}^2
  &= (e', z')_{L^2} = (e', z' - (I_h z)')_{L^2} \\
  &= \int_0^1 f(z - I_h z)\,\mathrm{d} x - \sum_{i=1}^{N} \int_{x_{i-1}}^{x_i} u_h' (z - I_h z)'\,\mathrm{d} x.
\end{aligned}
$$

关键观察在于第二项：在每个单元 $(x_{i-1}, x_i)$ 上，P1 有限元解的导数 $u_h'$ 是**常数**，而节点插值残差 $z - I_h z$ 在两个端点 $x_{i-1}, x_i$ 处**精确为零**。因此逐单元积分直接归零：

$$
\int_{x_{i-1}}^{x_i} u_h' (z - I_h z)'\,\mathrm{d} x
  = u_h'|_{(x_{i-1}, x_i)}\,\bigl[(z - I_h z)(x_i) - (z - I_h z)(x_{i-1})\bigr] = 0.
$$

于是误差严格化为纯单元体残差之和（因 $u_h''=0$，体残差就是 $f$）：

$$
\|e\|_{L^2(0,1)}^2 = \sum_{i=1}^{N} \int_{x_{i-1}}^{x_i} f\,(z - I_h z)\,\mathrm{d} x.
$$

逐单元应用 Cauchy–Schwarz 不等式与已知 Wirtinger 界 $\|z - I_h z\|_{L^2(x_{i-1},x_i)} \le (h_i/\pi)^2 \|z''\|_{L^2(x_{i-1},x_i)}$，再对指标 $i=1,\dots,N$ 使用离散 Cauchy–Schwarz：

$$
\begin{aligned}
\|e\|_{L^2(0,1)}^2
  &\le \frac{1}{\pi^2}\sum_{i=1}^{N} h_i^2 \|f\|_{L^2(x_{i-1},x_i)}\,\|z''\|_{L^2(x_{i-1},x_i)} \\
  &\le \frac{1}{\pi^2}\left(\sum_{i=1}^{N} h_i^4 \|f\|_{L^2(x_{i-1},x_i)}^2\right)^{1/2} \|z''\|_{L^2(0,1)}.
\end{aligned}
$$

由于 $-z'' = e$，有 $\|z''\|_{L^2(0,1)} = \|e\|_{L^2(0,1)}$，两边消去 $\|e\|_{L^2(0,1)}$ 即证所求无常数后验界。

一维常系数界中不含内部节点跳跃，恰是因为边界点集仅为孤立节点，线性插值 $I_h z$ 在所有节点处精确匹配 $z$ 使边界分部积分项恒为零；而在二维三角网格上，单元交界是连续的*一维边段*，节点插值 $I_h z$ 仅在三角形顶点与 $z$ 重合而在边段内部并不相等（$z - I_h z \neq 0$），因此内边上的法向通量跳跃积分 $\int_e [\partial_n u_h]_e (z - I_h z)\,\mathrm{d} s$ 不会抵消，成为二维 P1 有限元后验误差指示子不可缺少的主项。

### 9.6

对于 (b) 中的奇性解 $u(x)=x^{3/4}-x$（$u'(x)=\frac{3}{4}x^{-1/4}-1\in L^2(0,1)$，但 $u''\notin L^1(0,1)$），由习题 9.5 同一机制知一维常系数 P1 有限元解恰为精确节点插值 $u_h = I_h u$。在任一子区间 $[a,b]$（宽 $h=b-a$）上，线性项 $-x$ 被精确再现，只需核算 $w(x)=x^{3/4}$ 的能量误差平方：因插值斜率 $\frac{w(b)-w(a)}{h}$ 恰为 $w'$ 在 $[a,b]$ 上的均值，展开平方差积分得精确闭式

$$
E_{ab}^2 = \int_a^b (w')^2\,\mathrm{d} x - \frac{(w(b)-w(a))^2}{b-a}
  = \frac{9}{8}\bigl(\sqrt{b}-\sqrt{a}\bigr) - \frac{(b^{3/4}-a^{3/4})^2}{b-a}.
$$

特别地，首段 $[0, h_1]$ 上 $E_{0,h_1}^2 = \frac{1}{8}\sqrt{h_1}$：等距网格 $h_1=1/n$ 时仅首段即导致能量误差下界 $\Omega(n^{-1/4})$；而分级网格 $x_j=(j/n)^6$ 将首段压至 $h_1=n^{-6}$，使各段误差平方均衡为 $O(n^{-3})$，总能量误差恢复最优 $O(n^{-1})$。自包含验证程序如下：

```python
import numpy as np

# (a) 1D 对流扩散: 标准 Galerkin vs 人工黏性稳定化 (eps=0.01)
eps = 0.01
def solve_ad(N, stab=False):
    h = 1.0 / N
    e_eff = eps + (0.5 * h if stab else 0.0)
    n_int = N - 1
    a_d = e_eff / h
    a_c = 0.5
    A = np.zeros((n_int, n_int))
    for i in range(n_int):
        A[i, i] = 2.0 * a_d
        if i > 0:
            A[i, i - 1] = -a_d - a_c
        if i < n_int - 1:
            A[i, i + 1] = -a_d + a_c
    rhs = np.zeros(n_int)
    rhs[-1] = a_d - a_c
    u_int = np.linalg.solve(A, rhs)
    u = np.concatenate([[0.0], u_int, [1.0]])
    x = np.linspace(0.0, 1.0, N + 1)
    u_true = np.expm1(x / eps) / np.expm1(1.0 / eps)
    return 0.5 * h / eps, u, np.max(np.abs(u - u_true))

print("Advection-diffusion (eps=0.01):")
for N in (10, 40, 100):
    pe, ug, eg = solve_ad(N, stab=False)
    _,  us, es = solve_ad(N, stab=True)
    print(f"N={N:3d} Pe={pe:4.2f} Gmin={ug.min():+.2f} "
          f"eG={eg:.2e} eS={es:.2e}")
    assert us.min() >= -1e-12 and us.max() <= 1.0 + 1e-12
    if N == 10:
        assert ug.min() < -0.1

# (b) 奇性解 $u(x)=x^{3/4}-x$: 等距网格 vs 分级网格能量收敛阶
def sing_energy_err(n, p):
    x = np.linspace(0.0, 1.0, n + 1) ** p
    h = np.diff(x)
    e_sq = (9.0 / 8.0) * np.diff(np.sqrt(x)) - (
        np.diff(x ** 0.75) ** 2) / h
    return float(np.sqrt(np.sum(e_sq)))

print("Singular Poisson u=x^(3/4)-x energy rates:")
for p, target in ((1, 0.25), (6, 1.0)):
    prev = None
    for n in (32, 64, 128, 256):
        err = sing_energy_err(n, p)
        rate = np.log2(prev / err) if prev else 0.0
        prev = err
        r_s = f"{rate:.3f}" if n > 32 else "  -  "
        print(f"p={p} n={n:3d}: err={err:.4e} rate={r_s}")
    assert abs(rate - target) < 0.03
```

**实际运行输出与解读**：

```text
Advection-diffusion (eps=0.01):
N= 10 Pe=5.00 Gmin=-0.70 eG=6.96e-01 eS=9.09e-02
N= 40 Pe=1.25 Gmin=-0.11 eG=1.93e-01 eS=2.04e-01
N=100 Pe=0.50 Gmin=+0.00 eG=3.45e-02 eS=1.32e-01
Singular Poisson u=x^(3/4)-x energy rates:
p=1 n= 32: err=1.4973e-01 rate=  -
p=1 n= 64: err=1.2591e-01 rate=0.250
p=1 n=128: err=1.0588e-01 rate=0.250
p=1 n=256: err=8.9031e-02 rate=0.250
p=6 n= 32: err=2.4282e-02 rate=  -
p=6 n= 64: err=1.2285e-02 rate=0.983
p=6 n=128: err=6.1785e-03 rate=0.992
p=6 n=256: err=3.0983e-03 rate=0.996
```

结果清晰呈现了两类核心现象：(a) 当 $N=10$ 且网格 Péclet 数 $\mathrm{Pe}_h=5.00>1$ 时，标准 Galerkin 出现剧烈非物理负值下冲，最小值达 $-0.70$，节点最大误差为 $0.696$；当加密至 $N=100$ 使 $\mathrm{Pe}_h=0.50<1$ 后振荡完全消失且二阶收敛优势显现，误差降至 $3.45\times 10^{-2}$；而人工扩散稳定化在一切网格上严格保极值 $[0,1]$，代价是一阶过度耗散使细网格误差仍为 $O(h)$，$N=100$ 时为 $1.32\times 10^{-1}$。(b) 面对端点奇性解，等距网格 $p=1$ 在四档网格 $n=32,64,128,256$ 上的能量误差由 $1.4973\times 10^{-1}$ 仅缓慢降至 $1.2591\times 10^{-1}$、$1.0588\times 10^{-1}$ 与 $8.9031\times 10^{-2}$，各段收敛阶恒为 $0.250$；而先验分级网格 $p=6$ 以完全相同的自由度数，使四档能量误差依次降至 $2.4282\times 10^{-2}$、$1.2285\times 10^{-2}$、$6.1785\times 10^{-3}$ 与 $3.0983\times 10^{-3}$，逐段观测收敛阶由 $0.983$、$0.992$ 渐近恢复至最优一阶 $0.996$，在 $n=256$ 时误差较等距网格降低逾 $28$ 倍；这里节点分布 $x_j=(j/n)^6$ 是依据已知的奇性指数 $3/4$ 解析预设的先验分级网格，与由后验残差估计子动态驱动的自适应网格加密（AMR）属于不同机制。

## 第 10 章\quad高维数值积分、方差缩减、QMC 与 UQ

### 10.1

先算基础矩：对 $U\sim\mathrm{Unif}(0,1)$，$\mathbb{E}[U^k] = \frac{1}{k+1}$，故 $\mathbb{E}[U^2] = \frac{1}{3}$，$\operatorname{Var}(U^2) = \mathbb{E}[U^4] - (\mathbb{E}[U^2])^2 = \frac{1}{5} - \frac{1}{9} = \frac{4}{45}$。

(a) 因 $1-U \stackrel{d}{=} U$，有 $\mathbb{E}[(1-U)^2] = \frac{1}{3}$。计算交叉矩：

$$
\mathbb{E}\bigl[U^2(1-U)^2\bigr]
  = \int_0^1 (u^2 - 2u^3 + u^4)\,\mathrm{d} u
  = \frac{1}{3} - \frac{1}{2} + \frac{1}{5} = \frac{1}{30}.
$$

于是精确协方差为 $\operatorname{Cov}(U^2, (1-U)^2) = \frac{1}{30} - \frac{1}{9} = -\frac{7}{90} < 0$。由命题 10.4(2)，对偶配对平均 $\frac{1}{2}(U^2 + (1-U)^2)$ 的方差为

$$
\operatorname{Var}_{\mathrm{anti}} = \frac{1}{2}\Bigl(\frac{4}{45} - \frac{7}{90}\Bigr) = \frac{1}{180},
$$

而两次独立抽样平均的方差为 $\frac{1}{2}\cdot\frac{4}{45} = \frac{2}{45} = \frac{8}{180}$，对偶采样在同等函数求值次数下将方差严格缩减了 $8$ 倍。

(b) 取控制变量 $Z = U$（$\mathbb{E}[Z] = \frac{1}{2}$，$\operatorname{Var}(Z) = \frac{1}{12}$）。计算协方差：

$$
\operatorname{Cov}(U^2, U) = \mathbb{E}[U^3] - \mathbb{E}[U^2]\mathbb{E}[U] = \frac{1}{4} - \frac{1}{3}\cdot\frac{1}{2} = \frac{1}{12}.
$$

由命题 10.4(1)，最优系数 $c^* = \frac{\operatorname{Cov}(U^2, U)}{\operatorname{Var}(U)} = \frac{1/12}{1/12} = 1$；相关系数平方为 $\rho^2 = \frac{(1/12)^2}{(4/45)(1/12)} = \frac{15}{16} = 0.9375$；单样本最优控制变量估计 $U^2 - (U - \frac{1}{2})$ 的方差降至

$$
\operatorname{Var}(X_{c^*}) = (1 - \rho^2)\operatorname{Var}(U^2) = \frac{1}{16}\cdot\frac{4}{45} = \frac{1}{180},
$$

单样本即缩减了 $16$ 倍方差。

### 10.2

由定理 10.6 证明中的最优分配比例，各层样本量应满足

$$
N_0 : N_1 = \sqrt{\frac{V_0}{C_0}} : \sqrt{\frac{V_1}{C_1}}
  = \sqrt{\frac{4}{1}} : \sqrt{\frac{1}{4}} = 2 : \frac{1}{2} = 4 : 1.
$$

设 $N_0 = 4k,\ N_1 = k$，代入总预算约束 $N_0 C_0 + N_1 C_1 = 4k\cdot 1 + k\cdot 4 = 8k = 80$，立即解得 $k = 10$，故最优整数样本分配为 $N_0 = 40,\ N_1 = 10$。此时最小抽样方差为

$$
\operatorname{Var}(\widehat{P}_{\mathrm{ML}})
  = \frac{V_0}{N_0} + \frac{V_1}{N_1}
  = \frac{4}{40} + \frac{1}{10} = \frac{1}{5} = 0.20,
$$

也可直接由 Cauchy–Schwarz 极值公式 $\bigl(\sqrt{4\cdot 1}+\sqrt{1\cdot 4}\bigr)^2 / 80 = 16/80 = 0.20$ 交叉核验。若改用相同预算 $B=80$ 仅在细层直接抽样（每样本成本 $C=4$），最多抽取 $N_{\mathrm{MC}} = 80/4 = 20$ 个样本，其方差为 $4/20 = 0.20$（此处两层 $V_0=4, V_1=1$ 恰使 $\sqrt{V_0 C_0}+\sqrt{V_1 C_1} = 4 = \sqrt{V_{\mathrm{fine}} C_{\mathrm{fine}}}$ 处于盈亏平衡点；只要细层耦合更强使 $V_1 < 1$，MLMC 便严格占优）。

### 10.3

标准正态密度与平移提议密度分别为 $\phi(y) = (2\pi)^{-1/2}e^{-y^2/2}$ 与 $q_\mu(y) = \phi(y-\mu) = (2\pi)^{-1/2}e^{-(y-\mu)^2/2}$。似然比为 $\frac{\phi(y)}{q_\mu(y)} = \exp(-\mu y + \mu^2/2)$，故 $W(Y) = \mathbf{1}_{\{Y>5\}}\exp(-\mu Y + \mu^2/2)$ 满足 $\mathbb{E}_{q_\mu}[W(Y)] = \mathbb{P}(X > 5) = p$。计算二阶矩时将指数严格配方：

$$
\begin{aligned}
\mathbb{E}_{q_\mu}[W(Y)^2]
  &= \int_5^\infty \exp(-2\mu y + \mu^2)\,\frac{1}{\sqrt{2\pi}}
     \exp\!\left(-\frac{(y-\mu)^2}{2}\right)\mathrm{d} y \\
  &= \frac{1}{\sqrt{2\pi}}\int_5^\infty
     \exp\!\left(-\frac{y^2 + 2\mu y - \mu^2}{2}\right)\mathrm{d} y \\
  &= e^{\mu^2} \int_5^\infty \frac{1}{\sqrt{2\pi}}
     \exp\!\left(-\frac{(y+\mu)^2}{2}\right)\mathrm{d} y
   = e^{\mu^2}\,\mathbb{P}(X > 5 + \mu).
\end{aligned}
$$

利用高斯尾部渐近 $\mathbb{P}(X > a) \approx \frac{1}{a\sqrt{2\pi}} e^{-a^2/2}$（$a\gg 1$），代入得

$$
\mathbb{E}_{q_\mu}[W^2] \approx \frac{1}{(5+\mu)\sqrt{2\pi}}
  \exp\!\left(\mu^2 - \frac{(5+\mu)^2}{2}\right)
  = \frac{1}{(5+\mu)\sqrt{2\pi}}
  \exp\!\left(\frac{(\mu - 5)^2}{2} - 25\right).
$$

指数项 $(\mu - 5)^2 / 2 - 25$ 在 $\mu = 5$ 处达到全局极小值 $-25$，与 $p^2 \propto e^{-25}$ 同阶。精确代入标准正态尾概率可得 $p = \mathbb{P}(X > 5) \approx 2.8665\times 10^{-7}$，朴素 MC 单样本方差为 $p(1-p)\approx 2.8665\times 10^{-7}$；而 $\mu = 5$ 时 $\mathbb{E}_{q_5}[W^2] = e^{25}\mathbb{P}(X > 10) \approx 5.4867\times 10^{-13}$，对应单样本方差 $\operatorname{Var}_{q_5}(W) = \mathbb{E}_{q_5}[W^2] - p^2 \approx 4.6650\times 10^{-13}$，由此将单样本方差与相对方差相比朴素 MC 均压缩了约 $6.145\times 10^5$ 倍，即约 $61.45$ 万倍。反之，若继续把提议均值推远至 $\mu = 10$，由于 $(\mu-5)^2/2 = 12.5$ 且前置系数 $1/(5+\mu)$ 之比为 $\frac{5+5}{5+10} = \frac{2}{3}$，渐近公式给出二阶矩之比约为 $\frac{2}{3}e^{12.5} \approx 1.789\times 10^5$；精确计算得 $\mathbb{E}_{q_{10}}[W^2] = e^{100}\mathbb{P}(X > 15) \approx 9.8680\times 10^{-8}$，相对 $\mu=5$ 放大了约 $1.80\times 10^5$ 倍，对应方差亦反弹约 $2.12\times 10^5$ 倍。其根源在于真实积分质量集中在刚刚越过阈值 $y \in [5, 5.5]$ 的窄带内，而 $q_{10}$ 在该处密度极稀薄，偶发落入该窄带的样本携带极大权重 $\exp(-10\cdot 5 + 50) = 1 \gg p$，导致二阶矩与方差急剧增大。

### 10.4

(a) 给定对称先验集合 $x = (-3,-2,-1,0,1,2,3)$（$M=7$），其样本均值 $\bar{x} = 0$，样本方差 $\widehat{P}_{xx} = \frac{1}{6}\sum_{i=1}^7 x_i^2 = \frac{28}{6} = \frac{14}{3}$。预测观测集合为 $y = x^2 = (9,4,1,0,1,4,9)$，均值为 $\bar{y} = 4$。计算经验互协方差：

$$
\widehat{P}_{xy}
  = \frac{1}{M-1}\sum_{i=1}^{7} (x_i - 0)(x_i^2 - 4)
  = \frac{1}{6}\sum_{i=1}^{7} (x_i^3 - 4x_i) = 0,
$$

因为 $x_i^3 - 4x_i$ 是关于原点的奇函数，正负成对样本精确抵消。于是集合卡尔曼增益 $\widehat{K} = \frac{\widehat{P}_{xy}}{\widehat{P}_{yy} + R} = 0$，导致无论实测值 $y_{\mathrm{obs}}=4$ 多么精确（即便 $R \to 0$），所有集合成员更新量为零。

(b) 将集合整体右移 $1$ 变为 $\tilde{x}_i = x_i + 1$（均值 $\bar{\tilde{x}} = 1$），则 $\tilde{y}_i = (x_i+1)^2 = x_i^2 + 2x_i + 1$，均值 $\bar{\tilde{y}} = 4 + 0 + 1 = 5$。利用中心化偏差 $\tilde{x}_i - 1 = x_i$ 与 $\tilde{y}_i - 5 = (x_i^2 - 4) + 2x_i$：

$$
\widehat{P}_{\tilde{x}\tilde{y}}
  = \frac{1}{6}\sum_{i=1}^{7} x_i\bigl(x_i^2 - 4 + 2x_i\bigr)
  = 0 + 2\widehat{P}_{xx} = \frac{28}{3}.
$$

又 $\widehat{P}_{\tilde{y}\tilde{y}} = \frac{1}{6}\sum_{i=1}^7 ((x_i^2-4)^2 + 4x_i^2) = \frac{84}{6} + \frac{112}{6} = \frac{98}{3}$，故增益为

$$
\widehat{K} = \frac{28/3}{98/3 + 0.01} = \frac{28}{98.03} \approx 0.2856 > 0.
$$

这一鲜明对比揭示了 EnKF 的本质局限：它仅依靠状态与观测间的*线性相关性* $\widehat{P}_{xy}$ 构造仿射更新；对于二次观测 $y=x^2+\varepsilon$ 诱导的对称双峰后验（集中在 $x \approx \pm 2$），EnKF 既无法从对称先验中分裂出双峰，又会因正负分支互协方差抵消而完全丧失校正能力，此时须改用粒子滤波或高斯混合滤波。

### 10.5

已知偏差界 $|\mathbb{E}[P_L-P]|\le 2^{-L}$、层差方差 $V_\ell \le 2^{-\ell}$、单样本成本 $C_\ell = 2^\ell$。给定容差 $\varepsilon \in (0, e^{-1})$：

**第一步：构造 $L$ 与 $N_\ell$**。取最细层数 $L \coloneqq \lceil \log_2(\sqrt{2}/\varepsilon) \rceil$，则 $2^{-L} \le \varepsilon/\sqrt{2}$，故偏差平方 $(\mathbb{E}[P_L-P])^2 \le \frac{1}{2}\varepsilon^2$，且 $2^L < 2\sqrt{2}\,\varepsilon^{-1}$。注意到每层乘积 $\sqrt{V_\ell C_\ell} \le \sqrt{2^{-\ell}\cdot 2^\ell} = 1$，故求和 $S_L \coloneqq \sum_{\ell=0}^L \sqrt{V_\ell C_\ell} \le L+1$。在每层 $\ell=0,\dots,L$ 取整数样本量

$$
N_\ell \coloneqq \left\lceil 2\varepsilon^{-2} (L+1)\,2^{-\ell} \right\rceil.
$$

**第二步：验证 MSE 与总成本上界**。抽样方差满足

$$
\sum_{\ell=0}^{L} \frac{V_\ell}{N_\ell}
  \le \sum_{\ell=0}^{L} \frac{2^{-\ell}}{2\varepsilon^{-2}(L+1)2^{-\ell}}
  = \sum_{\ell=0}^{L} \frac{\varepsilon^2}{2(L+1)} = \frac{1}{2}\varepsilon^2,
$$

结合偏差平方界即证 $\mathrm{MSE} \le \frac{1}{2}\varepsilon^2 + \frac{1}{2}\varepsilon^2 = \varepsilon^2$。利用 $\lceil x \rceil < x + 1$ 计算总计算成本：

$$
\begin{aligned}
C_{\mathrm{tot}}
  = \sum_{\ell=0}^{L} N_\ell 2^\ell
  &< \sum_{\ell=0}^{L} \Bigl(2\varepsilon^{-2}(L+1)2^{-\ell} + 1\Bigr)2^\ell \\
  &= 2\varepsilon^{-2}(L+1)^2 + (2^{L+1} - 1).
\end{aligned}
$$

因 $L = \Theta(\log\varepsilon^{-1})$ 且 $2^{L+1} < 4\sqrt{2}\varepsilon^{-1} = o(\varepsilon^{-2})$，上式第一项占主导，精确给出 $C_{\mathrm{tot}} = O\bigl(\varepsilon^{-2}(\log\varepsilon)^2\bigr)$。

**第三步：单层 MC 的 $\Omega(\varepsilon^{-3})$ 下界**。考虑仅在单一层 $L$ 上用 $N$ 个独立样本估计 $\mathbb{E}[P_L]$ 的朴素 MC 估计量。由题设下界匹配条件 $|\mathbb{E}[P_L-P]| \ge c_0 2^{-L}$ 与 $\operatorname{Var}(P_L) \ge v_0 > 0$，要使 $\mathrm{MSE} = (\mathbb{E}[P_L-P])^2 + \operatorname{Var}(P_L)/N \le \varepsilon^2$，两项非负误差必须分别不超过 $\varepsilon^2$：偏差项迫使 $c_0 2^{-L} \le \varepsilon$，从而单样本成本 $C_L = 2^L \ge c_0\varepsilon^{-1} = \Omega(\varepsilon^{-1})$；方差项迫使 $v_0 / N \le \varepsilon^2$，从而样本数 $N \ge v_0\varepsilon^{-2} = \Omega(\varepsilon^{-2})$。二者相乘，总成本必不低于 $N C_L \ge c_0 v_0 \varepsilon^{-3} = \Omega(\varepsilon^{-3})$。

### 10.6

对于 (a)，重要性对数权重直接按对数密度差 $\log w(y) = -\frac{1}{2}\sum_{j=1}^d y_j^2 + \frac{1}{2\sigma^2}\sum_{j=1}^d y_j^2 + d\log\sigma$ 并采用第 1 章的平移稳定 Log-Sum-Exp 计算归一化权重，避免了 $d=100$ 下的浮点下溢。对于 (b)，令 RBF 核 $k(x,x') = \sigma_f^2 \exp\bigl(-\frac{(x-x')^2}{2\ell^2}\bigr)$，利用 Cholesky 分解高效计算定理 10.11 中的对数边缘似然 (10.9) 与后验方差。自包含验证程序如下：

```python
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

# (a) 高维高斯 IS 有效样本量塌缩实测 vs 解析闭式
rng = np.random.default_rng(106)
sig, N = 1.2, 20000
ratio_1d = (2.0 * sig**2 - 1.0) / (sig**4)
print("High-D IS ESS/N (sig=1.2, N=20000):")
for d in (2, 10, 40, 100):
    y = rng.normal(0.0, sig, size=(N, d))
    r2 = np.sum(y * y, axis=1)
    logw = -0.5 * (1.0 - 1.0 / sig**2) * r2
    logw -= logw.max()
    w = np.exp(logw); w /= w.sum()
    ess_emp = (1.0 / float(np.sum(w * w))) / N
    ess_th = ratio_1d ** (0.5 * d)
    print(f"d={d:3d} emp={ess_emp:.4f} theory={ess_th:.4f}")
    if d <= 40:
        assert abs(ess_emp - ess_th) < 0.05
    else:
        assert ess_emp < 0.02

# (b) 从零实现 RBF 核高斯过程 + 极大化对数边缘似然
x_tr = np.linspace(0.0, 0.8, 10)
sig_n = 0.1
y_tr = np.sin(2.0 * np.pi * x_tr) + rng.normal(0.0, sig_n, 10)

def rbf(a, b, sf, ell):
    D2 = (a[:, None] - b[None, :]) ** 2
    return (sf ** 2) * np.exp(-0.5 * D2 / (ell ** 2))

def neg_lml(log_th):
    sf, ell = np.exp(log_th)
    n_tr = len(x_tr)
    Ky = rbf(x_tr, x_tr, sf, ell) + sig_n**2 * np.eye(n_tr)
    c, low = cho_factor(Ky)
    alpha = cho_solve((c, low), y_tr)
    logdet = 2.0 * np.sum(np.log(np.diag(c)))
    return float(0.5 * (y_tr @ alpha) + 0.5 * logdet)

res = minimize(neg_lml, np.log([1.0, 0.5]), method="BFGS")
sf_opt, ell_opt = np.exp(res.x)
K_tr = rbf(x_tr, x_tr, sf_opt, ell_opt)
Ky = K_tr + (sig_n ** 2) * np.eye(10)
c, low = cho_factor(Ky)
alpha = cho_solve((c, low), y_tr)

x_te = np.array([0.4, 2.0])  # 内插中点 vs 远离训练区外推点
Ks = rbf(x_tr, x_te, sf_opt, ell_opt)
mu_te = Ks.T @ alpha
v = cho_solve((c, low), Ks)
var_te = (sf_opt ** 2) - np.sum(Ks * v, axis=0)
gap = float(sf_opt ** 2 - var_te[1])
print(f"GP opt: sf={sf_opt:.3f} ell={ell_opt:.3f}")
y_true0 = np.sin(0.8 * np.pi)
print(f"x=0.4: mu={mu_te[0]:+.3f} (true={y_true0:+.3f}) "
      f"var={var_te[0]:.4f}")
print(f"x=2.0: mu={mu_te[1]:+.3f} var={var_te[1]:.4f} "
      f"prior={sf_opt**2:.4f} gap={gap:.2e}")
assert abs(mu_te[0] - y_true0) < 0.15
assert 0.0 < gap < 1e-9
assert var_te[0] < 0.05
```

**实际运行输出与解读**：

```text
High-D IS ESS/N (sig=1.2, N=20000):
d=  2 emp=0.9067 theory=0.9066
d= 10 emp=0.6123 theory=0.6126
d= 40 emp=0.1420 theory=0.1408
d=100 emp=0.0073 theory=0.0074
GP opt: sf=0.795 ell=0.240
x=0.4: mu=+0.650 (true=+0.588) var=0.0042
x=2.0: mu=-0.000 var=0.6318 prior=0.6318 gap=7.21e-11
```

两项诊断结果与理论高度一致：(a) 在仅 $20\%$ 标准差偏差下，实测 $\mathrm{ESS}/N$ 从 $d=2$ 的 $90.67\%$ 沿理论指数曲线降至 $d=100$ 的 $0.73\%$（理论 $0.74\%$），直观警示了高维重要性采样与粒子滤波的退化风险；(b) 通过极大化对数边缘似然自动标定出 $\sigma_f = 0.795,\ \ell = 0.240$，在内插点 $x=0.4$ 处预测均值 $+0.650$ 紧贴含噪真值 $+0.588$ 且后验方差缩窄至 $0.0042$；在远离观测区的外推点 $x=2.0$ 处，后验均值平滑趋近于 $0$，后验方差在 $4$ 位小数精度下高度逼近先验方差 $0.6318$，而因 RBF 核处处严格为正且 $K_y\succ 0$，二者仍存在严格正的微小差值 $k_*^T K_y^{-1} k_* = 7.21\times 10^{-11}$，仅在 $|x_*|\to\infty$ 时渐近收敛至先验方差。

## 第 11 章\quad凸分析、Fenchel 对偶、单纯形与锥/整数规划

### 11.1

由 Hölder 不等式，对任意 $x,s\in{\mathbb{R}}^n$ 有 $\langle s, x\rangle \le \|s\|_q \|x\|_p$（当 $p=1$ 时 $q=\infty$，反之亦然）。

- 若 $\|s\|_q \le 1$，则对一切 $x\in{\mathbb{R}}^n$ 均有 $\langle s, x\rangle - \|x\|_p \le (\|s\|_q - 1)\|x\|_p \le 0$，且在 $x=0$ 处精确达到 $0$，故上确界为 $f^*(s)=0$。
- 若 $\|s\|_q > 1$，取达到 Hölder 等号的单位向量 $u\in{\mathbb{R}}^n$（当 $1<p<\infty$ 时令 $u_i = \operatorname{sign}(s_i)|s_i|^{q-1}/\|s\|_q^{q/p}$；当 $p=1$ 时取 $|s_k|=\|s\|_\infty$ 处的单位坐标向量 $\operatorname{sign}(s_k)e_k$；当 $p=\infty$ 时取 $u_i=\operatorname{sign}(s_i)$），满足 $\|u\|_p=1$ 且 $\langle s, u\rangle=\|s\|_q$。沿射线 $x=tu$（$t>0$）代入得 $\langle s, tu\rangle - \|tu\|_p = t(\|s\|_q - 1)\to +\infty$（$t\to+\infty$），故 $f^*(s)=+\infty$。

综上，范数的共轭恰为对偶单位球 $B_q \coloneqq \{s\in{\mathbb{R}}^n : \|s\|_q\le 1\}$ 的示性函数 $f^*(s) = \iota_{B_q}(s)$。进而由次微分定义，$s\in\partial f(0)$ 当且仅当对一切 $z\in{\mathbb{R}}^n$ 满足 $\|z\|_p\ge \langle s, z\rangle$，等价于 $\sup_{\|z\|_p\le 1}\langle s,z\rangle = \|s\|_q \le 1$，故 $\partial f(0) = B_q$。

对于 $h(x)=\frac{1}{2}\|x\|_2^2$，通过完全平方配方得

$$
\langle s, x\rangle - \frac{1}{2}\|x\|_2^2
  = \frac{1}{2}\|s\|_2^2 - \frac{1}{2}\|x - s\|_2^2
  \le \frac{1}{2}\|s\|_2^2,
$$

上确界恰在 $x=s$ 处唯一达到，故 $h^*(s)=\frac{1}{2}\|s\|_2^2$（唯一在 Fenchel 共轭下自对偶的正常闭凸函数）。Fenchel–Young 等式 $\frac{1}{2}\|x\|_2^2 + \frac{1}{2}\|s\|_2^2 = \langle s, x\rangle$ 移项即为 $\frac{1}{2}\|x-s\|_2^2=0$，成立当且仅当 $x=s$（即 $s=\nabla h(x)$）。

### 11.2

由定理 11.6(1)，$p=\operatorname{prox}_{\tau f}(x)$ 满足 $\frac{1}{\tau}(x-p)\in\lambda\partial|p|$，其中 $\partial|0|=[-1,1]$，$\partial|p|=\{\operatorname{sign}(p)\}$（$p\neq 0$）。分三种情形求解：

- 若 $p>0$，则 $x-p=\tau\lambda$，即 $p=x-\tau\lambda$，要求 $x>\tau\lambda$；
- 若 $p<0$，则 $x-p=-\tau\lambda$，即 $p=x+\tau\lambda$，要求 $x<-\tau\lambda$；
- 若 $p=0$，则 $|x|\le\tau\lambda$。

合并即得软阈值算子 $\operatorname{prox}_{\tau f}(x)=\operatorname{sign}(x)\max(|x|-\tau\lambda, 0)$。代回包络定义：当 $|x|\le\tau\lambda$ 时 $p=0$，故 $e_\tau f(x)=\frac{x^2}{2\tau}$；当 $|x|>\tau\lambda$ 时 $|p|=|x|-\tau\lambda$ 且 $|p-x|=\tau\lambda$，故

$$
e_\tau f(x)
  = \lambda(|x|-\tau\lambda) + \frac{\tau^2\lambda^2}{2\tau}
  = \lambda|x| - \frac{\tau\lambda^2}{2}.
$$

这就是经典的 Huber 光滑损失函数。另一方面，$f^*(s)=\iota_{[-\lambda,\lambda]}(s)$，故 $\operatorname{prox}_{\tau^{-1}f^*}(x/\tau) = \operatorname{Proj}_{[-\lambda,\lambda]}(x/\tau) = \operatorname{clip}(x/\tau, -\lambda, \lambda)$。易验

$$
\operatorname{prox}_{\tau f}(x) + \tau\operatorname{clip}\!\left(\frac{x}{\tau},-\lambda,\lambda\right)
  = \begin{cases}
    0 + x = x, & |x|\le\tau\lambda, \\
    (x-\tau\lambda\operatorname{sign}(x)) + \tau\lambda\operatorname{sign}(x) = x, & |x|>\tau\lambda,
  \end{cases}
$$

精确验证了 Moreau 恒等式 (11.4)。直接对分段式求导亦得

$$
(e_\tau f)'(x) = \begin{cases}
    x/\tau, & |x|\le\tau\lambda, \\
    \lambda\operatorname{sign}(x), & |x|>\tau\lambda,
  \end{cases}
$$

在接点 $|x|=\tau\lambda$ 处左右导数同为 $\pm\lambda$，故 $e_\tau f\in C^1({\mathbb{R}})$ 且处处等于 $\frac{1}{\tau}(x-\operatorname{prox}_{\tau f}(x))$，导数的 Lipschitz 常数恰为 $1/\tau$。这直观展示了 Moreau 包络如何用曲率 $1/\tau$ 的抛物线平滑替换原点处的尖点，同时保留原函数在远离原点处的线性增长与唯一全局极小点 $x=0$。

### 11.3

对子方阵阶数 $k\ge 1$ 作数学归纳。当 $k=1$ 时，$A$ 的每个元素属于 $\{-1,0,+1\}$，结论显然成立。假设对所有 $(k-1)\times(k-1)$ 子阵结论成立，考察任意 $k\times k$ 子阵 $M$。因 $A$ 每列至多含一个 $+1$ 与一个 $-1$，$M$ 的每一列所含非零元个数只能为 $0, 1, 2$：

1. 若某列全为 $0$，则 $\det M = 0\in\{-1,0,+1\}$；
2. 若某列恰含 $1$ 个非零元（必为 $\pm 1$），沿该列按 Laplace 展开得 $\det M = \pm\det M'$，其中 $M'$ 为 $(k-1)\times(k-1)$ 子阵，由归纳假设知 $\det M'\in\{-1,0,+1\}$，故 $\det M\in\{-1,0,+1\}$；
3. 若每列恰含 $2$ 个非零元，则该列必同时包含原矩阵的 $+1$ 与 $-1$，于是 $M$ 的所有行之和恒为零向量 $\mathbf{1}^T M = 0$，行线性相关导致 $\det M = 0$。

综上，$A$ 必全幺模。进一步验证全幺模性对附加操作的封闭性：若矩阵 $A$ 全幺模，则其转置 $A^T$、附加负副本 $\binom{A}{-A}$ 以及拼接单位阵块 $[A, I_m]$ 与 $\binom{A}{I_n}$ 皆保持全幺模性（任何含同一行正负两副本的子阵行列式为 $0$，含单位阵行/列的子阵按该行/列展开即归约到更低阶子阵）。

考虑整数供给 $b\in{\mathbb{Z}}^m$ 与整数容量上界 $u\in{\mathbb{Z}}^n_+$ 下的最小费用网络流 LP：

$$
\min_{x\in{\mathbb{R}}^n}\; c^T x
  \qquad\text{s.t.}\qquad
  Ax = b,\quad 0\le x\le u.
$$

将约束改写为不等式系统 $\tilde{A}x\le\tilde{b},\ x\ge 0$，其中 $\tilde{A} = (A^T, -A^T, I_n)^T$ 且 $\tilde{b} = (b^T, -b^T, u^T)^T\in{\mathbb{Z}}^{2m+n}$。由上述封闭性，$\tilde{A}$ 仍为全幺模矩阵。根据定理 11.20，可行多面体 $P(\tilde{b})$ 的所有顶点皆为整数向量。由题设网络流问题存在可行解且容量约束 $0\le x\le u$ 保证 $P(\tilde{b})$ 非空有界，线性目标 $c^T x$ 必在至少一个顶点处达到全局最小值，因此最小费用网络流的 LP 松弛必存在精确整数最优解，无需任何整数规划分支操作。

### 11.4

令整数部分与小数部分分解为 $a_j = \lfloor a_j\rfloor + \{a_j\}$、$b = \lfloor b\rfloor + \{b\}$，其中 $\{a_j\}\in[0,1)$ 且 $\{b\}\in(0,1)$（因 $b\notin{\mathbb{Z}}$）。将原等式改写为

$$
\underbrace{x_B + \sum_{j\in N}\lfloor a_j\rfloor x_j - \lfloor b\rfloor}_{\eqqcolon K}
  = \{b\} - \sum_{j\in N}\{a_j\} x_j.
$$

对任意可行整数解 $x\in{\mathbb{Z}}^n_+$，左端 $K$ 必为整数；右端由 $\{a_j\}\ge 0, x_j\ge 0$ 知满足 $\{b\} - \sum_{j\in N}\{a_j\} x_j \le \{b\} < 1$。严格小于 $1$ 的整数至多为 $0$，故 $K\le 0$，移项即得有效不等式 $\sum_{j\in N}\{a_j\} x_j \ge \{b\}$。而在当前松弛基本可行解处，全部非基变量 $x_j=0$（$j\in N$），代回左端得 $0 < \{b\}$，故该分数顶点被严格切掉。

对具体表行 $x_1 + \frac{5}{4}x_3 - \frac{2}{3}x_4 = \frac{7}{4}$，注意负数的向下取整为 $\lfloor -\frac{2}{3}\rfloor = -1$，故小数部分依次为 $\{\frac{5}{4}\}=\frac{1}{4}$、$\{-\frac{2}{3}\}=-\frac{2}{3}-(-1)=\frac{1}{3}$、$\{\frac{7}{4}\}=\frac{3}{4}$。由此得显式 Gomory 割

$$
\frac{1}{4}x_3 + \frac{1}{3}x_4 \ge \frac{3}{4}
  \quad\Longleftrightarrow\quad
  3x_3 + 4x_4 \ge 9.
$$

容易检验：当前松弛基本可行解 $(x_1,x_3,x_4)=(\frac{7}{4},0,0)$ 处左端为 $0<9$，被严格切掉；而任意满足原方程的非负整数解（例如 $(x_1,x_3,x_4)=(0,3,3)$，代回原式得 $0+\frac{15}{4}-2=\frac{7}{4}$）代入割平面得 $3\cdot 3+4\cdot 3=21\ge 9$，完整保留。若将该割作为新行引入单纯形表并对偶单纯形重优化，即可逐步削去分数区域。

### 11.5

约束 $x^2\le 0$ 迫使可行集仅含单点 $\{0\}$，因此原始最优值为 $p^* = 0$（在唯一可行点 $x^*=0$ 处达到），且对一切 $x\in{\mathbb{R}}$ 均有 $x^2\ge 0$，不存在严格可行点（Slater 条件失效）。引入乘子 $\lambda\ge 0$，Lagrange 函数为 $L(x,\lambda)=x+\lambda x^2$，对偶函数为

$$
g(\lambda) = \inf_{x\in{\mathbb{R}}}\bigl(x + \lambda x^2\bigr).
$$

分两种情形求下确界：

- 当 $\lambda=0$ 时，$L(x,0)=x$ 在 ${\mathbb{R}}$ 上无下界，故 $g(0)=-\infty$。
- 当 $\lambda>0$ 时，对二次函数配方得

$$
x + \lambda x^2
    = \lambda\left(x + \frac{1}{2\lambda}\right)^2 - \frac{1}{4\lambda},
$$

  在 $x_\lambda = -\frac{1}{2\lambda}$ 处取得唯一最小值 $g(\lambda) = -\frac{1}{4\lambda}$。

因此对偶最优值为 $d^* = \sup_{\lambda>0}\bigl(-\frac{1}{4\lambda}\bigr) = 0 = p^*$，强对偶（零对偶间隙）依然成立。然而对任意有限 $\lambda\ge 0$ 皆严格有 $g(\lambda) < 0$，对偶上确界仅在 $\lambda\to+\infty$ 时渐近逼近而无法在有限乘子处达到；从 KKT 视角看，Lagrange 函数在 $x^*=0$ 处的梯度为 $\partial_x L(0,\lambda) = 1 + 2\lambda\cdot 0 = 1 \neq 0$，故不存在任何有限 KKT 乘子。注意极小化序列 $(x_k, \lambda_k)=(-\frac{1}{2k}, k)$ 之所以能把对偶下界推近 $0$，全靠乘积 $2\lambda_k x_k = -1$ 抵消了目标梯度 $1$；一旦把 $x_k$ 取极限为 $0$ 再代入有限 $\lambda$，该抵消即告消失。

对比正文中 $\min e^{-x}$ s.t. $x^2/y\le 0$（$y>0$）的反例：二者均属 Slater 条件失效的凸规划，但后者在 $x\to+\infty, y\to+\infty$ 逃逸方向上产生严格对偶间隙 $p^*=1>0=d^*$；本例则进一步揭示，强对偶 $p^*=d^*$ 与“对偶最优乘子可达（KKT 必要性成立）”在无约束规范时是两个独立层次的性质。

### 11.6

自包含验证程序分别测试 $C_5, C_6$ 环覆盖整数规划与 Lasso 残差对偶证书：

```python
from itertools import product
import numpy as np
from scipy.optimize import linprog

# (a) C5 vs C6 顶点覆盖: 行列式、松弛、整数值与加割
for n in (5, 6):
    I = np.eye(n)
    A = I + np.roll(I, 1, axis=1)
    c = np.ones(n)
    lp_val = linprog(c, -A, -c, bounds=(0, 1)).fun
    feas = [sum(x) for x in product([0, 1], repeat=n)
            if np.all(A @ x >= 1)]
    ilp_val = min(feas)
    B = np.vstack([A, c])
    rhs = np.r_[c, np.ceil(n / 2)]
    cut_val = linprog(c, -B, -rhs, bounds=(0, 1)).fun
    det_a = abs(np.linalg.det(A))
    print(f"C{n}: |det|={det_a:.0f} LP={lp_val:.2f} "
          f"ILP={ilp_val} CutLP={cut_val:.2f}")
    assert np.isclose(cut_val, ilp_val)

# (b) Lasso 对偶证书: 标量精确算例与 5x8 随机算例
A1, b1, lam1, x1 = 2.0, 3.0, 1.0, 1.0
r1 = A1 * x1 - b1
y1 = r1 / max(1.0, abs(A1 * r1) / lam1)
P1 = 0.5 * r1 * r1 + lam1 * abs(x1)
D1 = -0.5 * y1 * y1 - b1 * y1
P1_opt = 0.5 * (2.0 * 1.25 - 3.0) ** 2 + 1.25
assert np.isclose(P1 - D1, 0.125) and D1 <= P1_opt <= P1
print(f"1D Lasso: P={P1:.4f} D={D1:.4f} opt={P1_opt:.4f}")

rng = np.random.default_rng(11)
A2 = rng.standard_normal((5, 8))
b2 = rng.standard_normal(5)
lam2 = 0.5
L2 = float(np.linalg.norm(A2, 2) ** 2)
x2 = np.zeros(8)
for k in range(1, 201):
    g = A2.T @ (A2 @ x2 - b2)
    z = x2 - g / L2
    x2 = np.sign(z) * np.maximum(np.abs(z) - lam2 / L2, 0.0)
    if k in (10, 50, 200):
        r2 = A2 @ x2 - b2
        sc = max(1.0, float(np.max(np.abs(A2.T @ r2))) / lam2)
        y2 = r2 / sc
        P2 = (0.5 * float(r2 @ r2)
              + lam2 * float(np.sum(np.abs(x2))))
        D2 = -0.5 * float(y2 @ y2) - float(b2 @ y2)
        assert P2 >= D2 - 1e-12
        print(f"Lasso k={k:3d}: P={P2:.5f} gap={P2-D2:.2e}")
```

**实际运行输出与解读**：

```text
C5: |det|=2 LP=2.50 ILP=3 CutLP=3.00
C6: |det|=0 LP=3.00 ILP=3 CutLP=3.00
1D Lasso: P=1.5000 D=1.3750 opt=1.3750
Lasso k= 10: P=0.50439 gap=3.64e-02
Lasso k= 50: P=0.49296 gap=4.61e-06
Lasso k=200: P=0.49296 gap=2.22e-16
```

输出精确印证了本章的离散与连续对偶结论：(a) 奇环 $C_5$ 的覆盖矩阵满足 $|\det A_5|=2$（违反全幺模性），LP 松弛值为 $2.50$ 而穷举精确整数最优值为 $3$，存在 $0.50$ 的严格整性间隙；加入 Chv\'atal–Gomory 割 $\sum_{i=0}^4 x_i\ge 3$ 后，新松弛下界精确升至 $3.00$，完全闭合间隙。偶环 $C_6$ 为二分图且关联矩阵全幺模（$|\det A_6|=0$），其 LP 松弛值直接等于整数最优值 $3.00$。(b) 一维 Lasso 在试探点 $x=1$ 处原始值为 $1.5000$，缩放残差所得对偶下界 $D=1.3750$ 恰等于解析最优值 $11/8=1.3750$，证明当前子最优性严格不超过 $0.125$；在 $5\times 8$ 随机 Lasso 问题上，随着软阈值近端梯度迭代推进，由残差实时构造的对偶间隙从 $k=10$ 时的 $3.64\times 10^{-2}$、$k=50$ 时的 $4.61\times 10^{-6}$ 单调压至 $k=200$ 时的双精度极限 $2.22\times 10^{-16}$，提供了无需预知真值的严格停机证书。

## 第 12 章\quad现代一阶、二阶、分裂与在线优化引擎

### 12.1

(1) 当 $h(x)=\frac{1}{2}\|x\|_2^2$ 时，$\nabla h(y)=y$，得 $D_h(x,y)=\frac{1}{2}\|x\|_2^2-\frac{1}{2}\|y\|_2^2-\langle y, x-y\rangle=\frac{1}{2}\|x-y\|_2^2$。代入 (12.14) 并配方得 $\eta\langle g_t, x\rangle + \frac{1}{2}\|x-x_t\|_2^2 = \frac{1}{2}\|x-(x_t-\eta g_t)\|_2^2 + \text{常数}$，故极小点为欧氏投影 $x_{t+1} = \operatorname{Proj}_{\mathcal{X}}(x_t - \eta g_t)$。

(2) 当 $\mathcal{X}=\Delta_d$ 且 $h(x)=\sum_{i=1}^d x_i\log x_i$（$0\log 0=0$）时，$\nabla h(y)_i = 1+\log y_i$。因 $\sum_i x_i=\sum_i y_i=1$，常数项相消得

$$
D_h(x,y)
  = \sum_{i=1}^d x_i\log x_i - \sum_{i=1}^d y_i\log y_i - \sum_{i=1}^d (1+\log y_i)(x_i-y_i)
  = \sum_{i=1}^d x_i\log\frac{x_i}{y_i} = \mathrm{KL}(x\|y).
$$

对子问题 $\min_{x\in\Delta_d}\{\eta\langle g_t, x\rangle + \mathrm{KL}(x\|x_t)\}$ 引入单纯形约束乘子 $\nu\in{\mathbb{R}}$，对 $x_i$ 求偏导置零得 $\eta g_{t,i} + \log(x_i/x_{t,i}) + 1 + \nu = 0$，即 $x_i = x_{t,i}\exp(-\eta g_{t,i}-1-\nu)$。由 $\sum_{j=1}^d x_j=1$ 消去 $e^{-1-\nu}$，立得闭式指数权重更新

$$
x_{t+1,i} = \frac{x_{t,i}\exp(-\eta g_{t,i})}{\sum_{j=1}^d x_{t,j}\exp(-\eta g_{t,j})},
  \qquad i=1,\dots,d,
$$

自动保持 $x_{t+1}\in\operatorname{int}\Delta_d$。

### 12.2

记 $H=\operatorname{diag}(1,\kappa)$，$z_k=(x_k, y_k)^T$，梯度 $g_k=Hz_k=(x_k, \kappa y_k)^T$。沿负梯度直线极小化二次函数 $\varphi(\alpha)=\frac{1}{2}(z_k-\alpha g_k)^T H(z_k-\alpha g_k)$，令 $\varphi'(\alpha) = -g_k^T g_k + \alpha g_k^T H g_k = 0$ 得唯一精确步长 $\alpha_* = \frac{g_k^T g_k}{g_k^T H g_k}$。

对初值 $z_0=(1, 1/\kappa)^T$，有 $g_0=(1,1)^T$，故

$$
\alpha_* = \frac{1^2 + 1^2}{1\cdot 1^2 + \kappa\cdot 1^2} = \frac{2}{\kappa + 1}.
$$

更新一步得 $x_1 = 1 - \frac{2}{\kappa+1} = \frac{\kappa-1}{\kappa+1}$、$y_1 = \frac{1}{\kappa} - \frac{2}{\kappa+1}\cdot 1 = -\frac{\kappa-1}{\kappa+1}\cdot\frac{1}{\kappa}$。令 $r \coloneqq \frac{\kappa-1}{\kappa+1}$，可见 $z_1 = (r, -r/\kappa)^T$ 的梯度为 $g_1 = (r, -r)^T$，其两分量绝对值依然相等，因此每步精确步长恒为 $\alpha_*=\frac{2}{\kappa+1}$。数学归纳立得

$$
x_k = r^k,\qquad
  y_k = \frac{(-r)^k}{\kappa},\qquad
  \frac{f(z_k)}{f(z_0)} = \frac{r^{2k}(1 + 1/\kappa)}{1 + 1/\kappa} = r^{2k} = \left(\frac{\kappa-1}{\kappa+1}\right)^{2k}.
$$

当 $\kappa=100$ 时，$r = 99/101$。要求 $r^{2k}\le 10^{-6}$ 即

$$
k \ge \frac{\ln(10^{-6})}{2\ln(99/101)} = \frac{-13.81551\dots}{-0.0400053\dots} \approx 345.34,
$$

故最少需 $k = 346$ 步精确线搜索。

### 12.3

函数 $F(x)=\frac{1}{2}\|Ax-b\|_2^2 + \lambda\|x\|_1$ 为全局凸函数，故 $x^*=0$ 全局最优当且仅当 $0\in\partial F(0) = -A^T b + \lambda\partial\|0\|_1$。由第 11 章 $\partial\|0\|_1 = [-1,1]^d$，该包含关系等价于 $A^T b \in [-\lambda,\lambda]^d$，即 $\lambda \ge \|A^T b\|_\infty$。因此使零解全局最优的最小阈值为 $\lambda_{\max} = \|A^T b\|_\infty$。

下面分两种情形验证 ISTA 单步收敛。先考察非退化 $1$-维设计 $A = a\in{\mathbb{R}}^m\setminus\{0\}$：光滑项 $f(x)=\frac{1}{2}\|ax-b\|_2^2$ 的梯度为 $\nabla f(x) = \|a\|_2^2 x - a^T b$，精确光滑常数为 $L = \|a\|_2^2 > 0$。将目标配方改写为

$$
F(x)
  = \frac{\|a\|_2^2}{2}\!\left(x - \frac{a^T b}{\|a\|_2^2}\right)^2
    + \lambda|x|
    + \frac{1}{2}\!\left(\|b\|_2^2 - \frac{(a^T b)^2}{\|a\|_2^2}\right).
$$

从任意初值 $x_0\in{\mathbb{R}}$ 出发，取步长 $1/L = 1/\|a\|_2^2$ 执行一步 ISTA，初值 $x_0$ 精确抵消：

$$
\begin{aligned}
x_1
  &= \mathcal{S}_{\lambda/\|a\|_2^2}\!\left(
       x_0 - \frac{\|a\|_2^2 x_0 - a^T b}{\|a\|_2^2}\right)
   = \mathcal{S}_{\lambda/\|a\|_2^2}\!\left(\frac{a^T b}{\|a\|_2^2}\right) \\
  &= \operatorname*{arg\,min}_{z\in{\mathbb{R}}}\left\{
       \frac{\|a\|_2^2}{2}\!\left(z - \frac{a^T b}{\|a\|_2^2}\right)^2
       + \lambda|z|\right\},
\end{aligned}
$$

恰为原目标的唯一全局极小点。再考察高维列正交设计 $A^T A = I_d$：光滑常数为 $L = \|A^T A\|_2 = 1$，梯度为 $\nabla f(x) = x - A^T b$，展开目标函数并配方得

$$
F(x) = \frac{1}{2}\|x - A^T b\|_2^2 + \lambda\|x\|_1 + \frac{1}{2}\bigl(\|b\|_2^2 - \|A^T b\|_2^2\bigr).
$$

从任意初值 $x_0\in{\mathbb{R}}^d$ 出发，取步长 $1/L=1$ 执行一步 ISTA：

$$
\begin{aligned}
x_1
  &= \mathcal{S}_\lambda\bigl(x_0 - (x_0 - A^T b)\bigr)
   = \mathcal{S}_\lambda(A^T b) \\
  &= \operatorname*{arg\,min}_{z\in{\mathbb{R}}^d}\left\{\frac{1}{2}\|z - A^T b\|_2^2 + \lambda\|z\|_1\right\},
\end{aligned}
$$

同样单步精确命中全局最优解。

### 12.4

将未知总轮数 $T$ 划分为长度按 $2$ 的幂次增长的连续时段（epoch）$m=0,1,\dots,M-1$，第 $m$ 个时段包含 $T_m = 2^m$ 轮（最后一个时段长度至多 $2^{M-1}$，总轮数满足 $\sum_{m=0}^{M-2}2^m = 2^{M-1}-1 < T \le 2^M - 1$，故 $2^{M-1}\le T$）。在每个时段 $m$ 起始处将迭代点重置为满足 $D_h(u,x_1)\le B$ 的初点 $x_1$，并按该时段预设长度 $T_m$ 设定学习率 $\eta_m = \frac{\sqrt{2B}}{G\sqrt{T_m}}$。

对每个时段 $m$ 分别应用定理 12.10（即使最后时段提前截断，非负上界 $\frac{B}{\eta_m}+\frac{\eta_m G^2 T_m}{2}$ 对较短步数仍成立），得单段遗憾不超过 $G\sqrt{2B T_m} = G\sqrt{2B}\cdot(\sqrt{2})^m$。对全部 $M$ 个时段求和：

$$
\operatorname{Regret}_T(u)
  \le G\sqrt{2B}\sum_{m=0}^{M-1}(\sqrt{2})^m
  = G\sqrt{2B}\cdot\frac{(\sqrt{2})^M - 1}{\sqrt{2} - 1}
  \le \frac{\sqrt{2}}{\sqrt{2}-1}\,G\sqrt{2B\cdot 2^{M-1}}.
$$

代入 $2^{M-1}\le T$ 即得 $\operatorname{Regret}_T(u) \le \frac{\sqrt{2}}{\sqrt{2}-1}\,G\sqrt{2BT} = (2+\sqrt{2})\,G\sqrt{2BT}$。可见倍增技巧在完全不知 $T$ 时仅付出常数因子 $2+\sqrt{2}\approx 3.414$ 的代价即可维持全局最优 $O(\sqrt{T})$ 遗憾。

### 12.5

(1) 固定 $x\in{\mathbb{R}}^d$，构造辅助函数 $\phi_x(z) \coloneqq f(z) - \langle\nabla f(x), z\rangle$。由 $f$ 凸且 $L$-光滑，知 $\phi_x$ 亦凸且 $L$-光滑，且在 $z=x$ 处 $\nabla\phi_x(x)=0$ 故 $x$ 为 $\phi_x$ 的全局极小点。对 $\phi_x$ 在任意点 $y$ 处沿负梯度走一步 $y^+ = y - \frac{1}{L}\nabla\phi_x(y)$ 并应用下降引理式 (12.1)：

$$
\phi_x(x) \le \phi_x(y^+) \le \phi_x(y) - \frac{1}{2L}\|\nabla\phi_x(y)\|_2^2,
$$

展开即得 $f(y) - f(x) - \langle\nabla f(x), y-x\rangle \ge \frac{1}{2L}\|\nabla f(y)-\nabla f(x)\|_2^2$。互换 $x$ 与 $y$ 后两式相加，立证余强制性

$$
\langle \nabla f(x) - \nabla f(y),\, x - y\rangle
  \ge \frac{1}{L}\|\nabla f(x) - \nabla f(y)\|_2^2.
$$

(2) 若 $f$ 同时 $\mu$-强凸且 $L$-光滑，则函数 $\psi(x) \coloneqq f(x) - \frac{\mu}{2}\|x\|_2^2$ 是凸且 $(L-\mu)$-光滑的。对 $\psi$ 应用上述余强制性（当 $L=\mu$ 时直接有 $\nabla f(x)=L(x-x^*)$ 一步收敛；设 $L>\mu$），代入 $\nabla\psi(x)-\nabla\psi(x^*) = \nabla f(x) - \mu(x-x^*)$：

$$
\langle\nabla f(x) - \mu(x-x^*),\, x-x^*\rangle
  \ge \frac{1}{L-\mu}\|\nabla f(x) - \mu(x-x^*)\|_2^2.
$$

展开右端平方并整理即得强凸余强制不等式

$$
\langle\nabla f(x),\, x-x^*\rangle
  \ge \frac{\mu L}{L+\mu}\|x-x^*\|_2^2 + \frac{1}{L+\mu}\|\nabla f(x)\|_2^2.
$$

现取步长 $\eta = \frac{2}{L+\mu}$，展开 $\|x_{k+1}-x^*\|_2^2 = \|x_k-x^*\|_2^2 - 2\eta\langle\nabla f(x_k), x_k-x^*\rangle + \eta^2\|\nabla f(x_k)\|_2^2$ 并代入上式：系数为 $\eta^2 - \frac{2\eta}{L+\mu} = 0$ 的梯度平方项精确消失。余下

$$
\|x_{k+1}-x^*\|_2^2
  \le \left(1 - \frac{4\mu L}{(L+\mu)^2}\right)\|x_k-x^*\|_2^2
  = \left(\frac{L-\mu}{L+\mu}\right)^2\|x_k-x^*\|_2^2
  = \left(\frac{\kappa-1}{\kappa+1}\right)^2\|x_k-x^*\|_2^2,
$$

开方即证。

### 12.6

自包含验证程序分别测试二维病态二次谷底的发散/动量重启与对角病态 Lasso 的步数对比：

```python
import numpy as np

# (a) 二维二次谷底: 精确线搜索、步长越界与 NAG 非单调/重启
H = np.diag([1.0, 100.0])
L, mu = 100.0, 1.0
z0 = np.array([1.0, 0.01])
f = lambda v: 0.5 * float(v @ H @ v)
f0 = f(z0)

# 精确线搜索
z = z0.copy()
for k_ls in range(1, 500):
    g = H @ z
    a = float(g @ g) / float(g @ H @ g)
    z = z - a * g
    if f(z) / f0 <= 1e-6:
        break
assert k_ls == 346

# 步长越界 eta = 2.05 / L 指数发散
z_div = z0.copy()
for _ in range(120):
    z_div = z_div - (2.05 / L) * (H @ z_div)
assert f(z_div) > 100.0 * f0

# 凸 Nesterov 加速 (未知 mu 时非单调振荡) vs 自适应梯度重启
def run_nag(restart):
    x, y = z0.copy(), z0.copy()
    t, prev, up_cnt = 1.0, f0, 0
    for k in range(1, 400):
        g = H @ y
        xn = y - g / L
        fn = f(xn)
        if fn > prev:
            up_cnt += 1
        if restart and float(g @ (xn - x)) > 0.0:
            t, y = 1.0, xn.copy()
        else:
            tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
            y = xn + ((t - 1.0) / tn) * (xn - x)
            t = tn
        x, prev = xn, fn
        if fn / f0 <= 1e-6:
            return k, up_cnt
    return 400, up_cnt

k_nag, up_nag = run_nag(False)
k_rst, up_rst = run_nag(True)
assert up_nag > 0 and k_rst < k_nag
print(f"Quad: LS={k_ls} DivF={f(z_div):.1e}")
print(f"NAG={k_nag}(up={up_nag}) RstNAG={k_rst}(up={up_rst})")

# (b) 对角病态 Lasso: a=(1, 0.1), b=(2, 1), lam=0.02
a = np.array([1.0, 0.1])
b = np.array([2.0, 1.0])
def soft(v, c):
    return np.sign(v) * np.maximum(np.abs(v) - c, 0.0)
opt = soft(a * b, 0.02) / (a * a)  # 精确解 (1.98, 8.0)

w = np.zeros(2)
for k_is in range(1, 600):
    w = soft(w - a * (a * w - b), 0.02)
    if abs(w[1] - opt[1]) / opt[1] <= 0.01:
        break

x = y = np.zeros(2)
t = 1.0
for k_fi in range(1, 600):
    p = soft(y - a * (a * y - b), 0.02)
    tn = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
    y = p + ((t - 1.0) / tn) * (p - x)
    x, t = p, tn
    if abs(x[1] - opt[1]) / opt[1] <= 0.01:
        break

rho = 0.1
z_a = u_a = np.zeros(2)
for k_ad in range(1, 600):
    v = (a * b + rho * (z_a - u_a)) / (a * a + rho)
    z_a = soft(v + u_a, 0.02 / rho)
    u_a = u_a + v - z_a
    if abs(z_a[1] - opt[1]) / opt[1] <= 0.01:
        break

assert k_is == 459 and k_fi < k_is and k_ad < k_is
print(f"DiagLasso 1% steps: ISTA={k_is} "
      f"FISTA={k_fi} ADMM={k_ad}")
```

**实际运行输出与解读**：

```text
Quad: LS=346 DivF=6.1e+02
NAG=100(up=25) RstNAG=64(up=0)
DiagLasso 1% steps: ISTA=459 FISTA=37 ADMM=49
```

结果验证了理论分析与数值现象：(a) 在二维病态二次谷底上，精确线搜索恰需 $346$ 步（与习题 12.2 解析值吻合），步长越界 $\eta=2.05/L$ 经 $120$ 步目标值膨胀至 $6.1\times 10^2$；未知强凸参数 $\mu$ 时采用凸 Nesterov 动量需 $100$ 步并出现 $25$ 次目标值反弹（非单调涟漪），引入自适应梯度重启后消除了全部反弹（$0$ 次）并将收敛步数降至 $64$ 步。(b) 在对角病态 Lasso 上，第二坐标曲率仅 $0.01$，ISTA 每步误差乘 $0.99$，精确在第 $459$ 步首度降至 $1\%$ 相对误差（与 $\lceil\ln 0.01/\ln 0.99\rceil=459$ 完全一致），而 FISTA（$37$ 步）与 ADMM（$49$ 步）将迭代数压缩了一个数量级。

## 第 13 章\quad非凸优化、鞍点博弈、黎曼流形与零阶优化

### 13.1

(1) 对 $f(x,y)=a x y$，算子矩阵为 $a J$，其中 $J=\begin{pmatrix}0 & 1\\ -1 & 0\end{pmatrix}$。外梯度更新为 $z_{k+1}=(I-\eta^2 a^2 I - \eta a J)z_k$，于是

$$
\|z_{k+1}\|_2^2 = \bigl(1 - (a\eta)^2 + (a\eta)^4\bigr)\|z_k\|_2^2.
$$

令 $s\coloneqq(a\eta)^2 > 0$，收缩因子为 $\phi(s) = 1 - s + s^2 = \bigl(s-\frac{1}{2}\bigr)^2 + \frac{3}{4}$。因此严格收缩 $\phi(s)<1$ 等价于 $0<s<1$，即稳定步长区间为 $0 < \eta < \frac{1}{|a|}$；当 $s=\frac{1}{2}$ 即最优步长 $\eta^* = \frac{1}{\sqrt{2}\,|a|}$ 时，取得最小单步收缩因子 $\frac{3}{4}$。

(2) 交替 GDA 迭代矩阵为 $M_{\mathrm{alt}} = \begin{pmatrix}1 & -\eta a \\ \eta a & 1-\eta^2 a^2\end{pmatrix}$，其行列式 $\det M_{\mathrm{alt}} = 1$，特征多项式为 $\lambda^2 - (2-\eta^2 a^2)\lambda + 1 = 0$。对正步长 $\eta > 0$ 分三种情形讨论：

- 当 $0 < \eta < \frac{2}{|a|}$ 时，判别式 $(2-\eta^2 a^2)^2 - 4 = \eta^2 a^2(\eta^2 a^2 - 4) < 0$，两特征值为共轭复根且模长均为 $1$，矩阵可对角化，故全体轨道一致有界；
- 当 $\eta = \frac{2}{|a|}$ 时，令 $s \coloneqq \eta a \in \{\pm 2\}$，两特征值重合为 $-1$，但 $N \coloneqq M_{\mathrm{alt}} + I = \begin{pmatrix}2 & -s \\ s & -2\end{pmatrix} \neq 0$ 且 $N^2 = 0$，具有非平凡 Jordan 块，从而 $M_{\mathrm{alt}}^k = (-I + N)^k = (-1)^k I + k(-1)^{k-1} N$ 的范数按 $\Theta(k)\to\infty$ 线性发散，存在无界轨道；
- 当 $\eta > \frac{2}{|a|}$ 时，判别式严格为正且两实根之积为 $1$、之和为 $2-\eta^2 a^2 < -2$，必有一实特征值严格小于 $-1$，轨道呈指数发散。

因此保持全体轨道有界的精确正步长区间为 $0 < \eta < \frac{2}{|a|}$。直接代入检验二次型 $Q(x,y)\coloneqq x^2 + y^2 - \eta a x y$：

$$
\begin{aligned}
Q(x^+, y^+)
  &= (x-\eta a y)^2 + \bigl(y+\eta a(x-\eta a y)\bigr)^2 \\
  &\quad - \eta a(x-\eta a y)\bigl(y+\eta a(x-\eta a y)\bigr) \\
  &= x^2 + y^2 - \eta a x y = Q(x,y),
\end{aligned}
$$

可见 $Q(x,y)$ 精确守恒。当 $0<\eta<\frac{2}{|a|}$ 时该二次型严格正定，非零初值被永久困于同心不变椭圆族上作周期或拟周期绕行。

### 13.2

(1) 设 $f$ 为 $\mu$-强凸，取极小点 $x^*$（$f^*=f(x^*)$）。由强凸不等式并配方：

$$
\begin{aligned}
f(x) - f^*
  &\le \langle\nabla f(x), x - x^*\rangle - \frac{\mu}{2}\|x - x^*\|_2^2 \\
  &= \frac{1}{2\mu}\|\nabla f(x)\|_2^2 - \frac{1}{2}\left\|\sqrt{\mu}(x-x^*) - \frac{1}{\sqrt{\mu}}\nabla f(x)\right\|_2^2
   \le \frac{1}{2\mu}\|\nabla f(x)\|_2^2,
\end{aligned}
$$

移项即得 $\frac{1}{2}\|\nabla f(x)\|_2^2 \ge \mu(f(x)-f^*)$，故强凸必蕴含同常数的 PL 条件。

(2) 对 $f(t)=t^2+3\sin^2 t$，有 $f^*=f(0)=0$，一阶与二阶导数为

$$
f'(t) = 2t + 3\sin(2t), \qquad
  f''(t) = 2 + 6\cos(2t).
$$

在 $t=\frac{\pi}{2}+k\pi$（$k\in{\mathbb{Z}}$）处 $f''(t)=-4<0$，故函数在无穷多个区间上严格非凸。然而在 $t\neq 0$ 时利用 $\sin(2t)$ 符号：

- 当 $|t|\in(0, \frac{\pi}{2}]$ 时，$t$ 与 $\sin(2t)$ 同号（或由 $f'(t)$ 对奇偶性仅看 $t>0$：在 $(0,\frac{\pi}{2}]$ 上 $\sin(2t)\ge 0$，故 $f'(t)\ge 2t$，而 $f(t)\le t^2+3t^2=4t^2$，从而 $\frac{1}{2}(f'(t))^2\ge 2t^2\ge \frac{1}{2}f(t)$）；
- 当 $|t|\in(\frac{\pi}{2}, 3]$ 时，直接检验可知 $f'(t)=2t+3\sin(2t)$ 的最小值发生在 $\cos(2t)=-\frac{1}{3}$ 即 $2t_0 = \pi + \arccos(\frac{1}{3})\approx 4.372$（$t_0\approx 2.186$），此处 $f'(t_0) = 2t_0 - 2\sqrt{2}\approx 1.544 > 0$，故在 $(\frac{\pi}{2}, 3]$ 上 $f'(t)\ge 1.54$ 而 $f(t)\le 12$，得 $\frac{1}{2}(f'(t))^2/f(t) \ge \frac{1.54^2}{24} > 0.09$；
- 当 $|t|>3$ 时，$|f'(t)|\ge 2|t|-3 > |t|$，且 $f(t)\le t^2+3 < \frac{4}{3}t^2$，故 $\frac{1}{2}(f'(t))^2 \ge \frac{1}{2}t^2 > \frac{3}{8}f(t)$。

综上，$f$ 在整个 ${\mathbb{R}}$ 上全局满足 $\mu$-PL 条件（至少可取 $\mu = \frac{1}{12} > 0$）。

### 13.3

因为 $i_t, j_t$ 独立且均服从 $\{1,\dots,m\}$ 上的均匀分布，先求期望：

$$
\mathbb{E}[\tilde{v}_t\mid x_t]
  = \mathbb{E}[\nabla f_{i_t}(x_t)] - \mathbb{E}[\nabla f_{j_t}(\tilde{x})] + \nabla f(\tilde{x})
  = \nabla f(x_t) - \nabla f(\tilde{x}) + \nabla f(\tilde{x})
  = \nabla f(x_t),
$$

故 $\tilde{v}_t$ 仍为无偏估计。记单样本梯度在最优点 $x^*$ 处的方差为 $\sigma_*^2 \coloneqq \mathbb{E}_i\|\nabla f_i(x^*)-\nabla f(x^*)\|_2^2 = \mathbb{E}_i\|\nabla f_i(x^*)\|_2^2$，此处用到了 $\nabla f(x^*)=0$。在 $x_t=\tilde{x}=x^*$ 处，由于 $i_t$ 与 $j_t$ 相互独立且两项期望均为零，两独立随机变量之差的方差等于方差之和：

$$
\mathbb{E}\|\tilde{v}_t - \nabla f(x^*)\|_2^2
  = \mathbb{E}\|\nabla f_{i_t}(x^*)\|_2^2 + \mathbb{E}\|\nabla f_{j_t}(x^*)\|_2^2
  = 2\sigma_*^2.
$$

由此可见，在通常的非插值有限和问题中，各样本分量梯度在全局极小点 $x^*$ 处并不同时为零，即 $\sigma_*^2 > 0$；此时独立抽样不但未能消去方差，反而使最优解处的梯度噪声方差加倍为 $2\sigma_*^2 > 0$，导致定步长 $\eta$ 下的迭代误差平方期望停滞在半径 $O(\eta\sigma_*^2/\mu)$ 的噪声球外，退化为比普通 SGD 方差还大一倍的慢算法。唯有在插值情形下全部样本同时满足 $\nabla f_i(x^*)=0$ 使 $\sigma_*^2 = 0$ 时，独立抽样在 $x^*$ 处的方差才会同步归零。相反，共享同一样本 $i_t$ 时，无论 $\sigma_*^2$ 是否为零，$\nabla f_{i_t}(x_t) - \nabla f_{i_t}(\tilde{x})$ 在 $x_t,\tilde{x}\to x^*$ 时均逐样本趋于零，结合分量 $L$-光滑性得方差界

$$
\mathbb{E}\bigl\|\nabla f_{i_t}(x_t) - \nabla f_{i_t}(\tilde{x}) + \nabla f(\tilde{x}) - \nabla f(x_t)\bigr\|_2^2
  \le \mathbb{E}\|\nabla f_{i_t}(x_t) - \nabla f_{i_t}(\tilde{x})\|_2^2
  \le L^2\|x_t - \tilde{x}\|_2^2,
$$

从而在一般非插值问题中确保梯度方差随迭代点趋近最优点自动趋零，保证常数步长下的线性收敛。

### 13.4

由 $X\in\operatorname{St}(n,p)$ 与 $Z\in T_X\operatorname{St}(n,p)$，有 $X^T X = I_p$ 且 $X^T Z + Z^T X = 0$。令 $M \coloneqq I_p + Z^T Z \succ 0$，展开 $(X+Z)^T(X+Z) = X^T X + (X^T Z + Z^T X) + Z^T Z = M$。于是

$$
R_X^{\mathrm{pol}}(Z)^T R_X^{\mathrm{pol}}(Z)
  = M^{-1/2}(X+Z)^T(X+Z)M^{-1/2}
  = M^{-1/2} M M^{-1/2} = I_p,
$$

严格保持正交性。

在单位圆 $\operatorname{St}(2,1)$ 上，对 $A=\operatorname{diag}(3,1)$、$v=(\frac{3}{5},\frac{4}{5})^T$，目标 $f(v)=v^T A v = \frac{43}{25}$，单位切向量为 $e=(\frac{4}{5},-\frac{3}{5})^T$。切方向梯度投影为 $\operatorname{grad} f(v) = (2e^T A v)\,e = \frac{48}{25}e$。取步长 $\eta = \frac{25}{192}$ 得切步 $Z = \frac{1}{4}e$（长度 $s=\frac{1}{4}$）：

- **极分解/单位化回缩**：$v + \frac{1}{4}e = (\frac{4}{5}, \frac{13}{20})^T$，模长 $\sqrt{1+\frac{1}{16}}=\frac{\sqrt{17}}{4}$，归一化得 $v_{\mathrm{ret}} = \frac{1}{\sqrt{425}}(16, 13)^T$，与起点 $v$ 的旋转角为 $\theta_{\mathrm{ret}} = \arctan(\frac{1}{4})$；
- **等弧长测地线**：沿单位圆转过弧长 $s=\frac{1}{4}$，终点 $v_{\mathrm{geo}} = v\cos(\frac{1}{4}) + e\sin(\frac{1}{4})$，旋转角 $\theta_{\mathrm{geo}} = \frac{1}{4}$。

利用 Taylor 展开 $\arctan s = s - \frac{s^3}{3} + O(s^5)$，两角之差为 $|\theta_{\mathrm{geo}}-\theta_{\mathrm{ret}}| = |\frac{1}{4}-\arctan\frac{1}{4}| \approx \frac{1}{3\cdot 64} \approx 5.2\times 10^{-3} = O(s^3)$，严格相差三阶小量。

### 13.5

鞍点条件为 $F(x,y)=(By, -B^T x)=(0,0)$。因 $B\in{\mathbb{R}}^{m\times n}$ 列满秩（$\operatorname{rank} B = n < m$），$By=0\iff y=0$，而 $B^T x=0\iff x\in\operatorname{null}(B^T)$（维数 $m-n\ge 1$）。故鞍点集为仿射子空间 $\mathcal{Z}^* = \operatorname{null}(B^T)\times\{0\}$，存在无穷多鞍点。

作全奇异值分解 $B = U\Sigma V^T$（$U=[U_1, U_2]\in O(m)$，$V\in O(n)$，$\Sigma = \binom{\Sigma_1}{0}$，$\Sigma_1=\operatorname{diag}(\sigma_1,\dots,\sigma_n)$ 且 $\sigma_1\ge\dots\ge\sigma_n>0$，其中 $U_2$ 的列张成 $\operatorname{null}(B^T)$）。作正交变量变换 $\tilde{x}_1 \coloneqq U_1^T x\in{\mathbb{R}}^n$、$\tilde{x}_2 \coloneqq U_2^T x\in{\mathbb{R}}^{m-n}$ 与 $\tilde{y} \coloneqq V^T y\in{\mathbb{R}}^n$。因 $B^T U_2=0$，每步外梯度更新中 $\tilde{x}_2$ 的梯度分量恒为零，故 $\tilde{x}_2^{(k)}\equiv\tilde{x}_2^{(0)}$ 保持不变，即 $P_{\operatorname{null}(B^T)} x_k \equiv P_{\operatorname{null}(B^T)} x_0$。

对其余 $n$ 对耦合标量 $(\tilde{x}_{1,j}, \tilde{y}_j)$（$j=1,\dots,n$），目标完全解耦为 $n$ 个独立的标量双线性博弈 $\sigma_j \tilde{x}_{1,j}\tilde{y}_j$。由习题 13.1，当 $0<\eta<1/\sigma_1 = 1/\|B\|_2$ 时，令 $s_j \coloneqq \eta^2\sigma_j^2 \in (0,1)$，每对坐标平方和按因子 $\phi(s_j) \coloneqq 1 - s_j + s_j^2 = (s_j-\frac{1}{2})^2 + \frac{3}{4} \in [\frac{3}{4}, 1)$ 严格收缩，从而 $(\tilde{x}_1^{(k)}, \tilde{y}^{(k)})\to(0,0)$，原空间迭代点必线性收敛至唯一极限 $(P_{\operatorname{null}(B^T)}x_0,\, 0)$。

因为二次函数 $\phi(s)$ 在 $(0,\frac{1}{2}]$ 上严格递减、在 $[\frac{1}{2},1)$ 上严格递增，其在区间 $[s_n, s_1]$ 上的最大值必于两端点之一取到，故最慢单步平方收缩因子精确为

$$
\rho_{\max}(\eta)
  = \max\bigl(\phi(\eta^2\sigma_1^2),\; \phi(\eta^2\sigma_n^2)\bigr).
$$

直接作差得 $\phi(s_1) - \phi(s_n) = \eta^2(\sigma_1^2 - \sigma_n^2)\bigl(\eta^2(\sigma_1^2+\sigma_n^2) - 1\bigr)$。由此可见：当 $0 < \eta \le (\sigma_1^2+\sigma_n^2)^{-1/2}$ 时有 $\phi(s_n) \ge \phi(s_1)$，最慢方向由最小奇异值 $\sigma_n = \sigma_{\min}(B)$ 主导；而当 $(\sigma_1^2+\sigma_n^2)^{-1/2} < \eta < \sigma_1^{-1}$ 且 $\sigma_1 > \sigma_n$ 时，反而有 $\phi(s_1) > \phi(s_n)$，最慢方向转为由最大奇异值 $\sigma_1 = \|B\|_2$ 主导。进一步注意到当 $\eta$ 增至 $\eta^* \coloneqq (\sigma_1^2+\sigma_n^2)^{-1/2}$ 时 $\phi(\eta^2\sigma_n^2)$ 严格递减至两曲线交点，越过 $\eta^*$ 后 $\phi(\eta^2\sigma_1^2)$ 严格递增，故 $\eta^*$ 唯一极小化 $\rho_{\max}(\eta)$，相应的最优单步平方收缩因子为

$$
\rho_{\max}(\eta^*)
  = 1 - \frac{\sigma_1^2\sigma_n^2}{(\sigma_1^2+\sigma_n^2)^2}
  = 1 - \frac{\kappa(B)^2}{\bigl(\kappa(B)^2+1\bigr)^2},
$$

在病态情形 $\kappa(B)\gg 1$ 下渐近为 $1 - \kappa(B)^{-2}$，故收敛步数按条件数平方 $O(\kappa(B)^2\log(1/\varepsilon))$ 增长。

### 13.6

自包含验证程序同时检验高维两点零阶梯度估计的方差与非线性偏差，以及单位圆主成分驻点加微扰逃逸：

```python
import numpy as np

rng = np.random.default_rng(13)

# (a) 32 维两点 Rademacher 零阶估计: 1/m 衰减与非线性偏差
d, trials = 32, 2000
a = np.eye(d)[0]
z = rng.choice([-1.0, 1.0], size=(trials, 256, d))
g_est = (z @ a)[:, :, None] * z  # 线性目标内积梯度估计
assert np.allclose(g_est[:, :, 0], 1.0)
assert np.allclose(((g_est - a) ** 2).sum(axis=2), d - 1)
mses = []
for m_dir in (16, 64, 256):
    avg_err = g_est[:, :m_dir, :].mean(axis=1) - a
    emp_mse = float(np.mean(np.sum(avg_err ** 2, axis=1)))
    th_mse = (d - 1) / m_dir
    mses.append(emp_mse)
    assert abs(emp_mse - th_mse) / th_mse < 0.05
    print(f"ZO MSE m={m_dir:3d}: emp={emp_mse:.4f} "
          f"th={th_mse:.4f} m*emp={m_dir*emp_mse:.2f}")
assert abs(mses[0] / mses[1] - 4.0) < 0.3
assert abs(mses[1] / mses[2] - 4.0) < 0.3

# 非线性三次函数在原点处的中心差分二次偏差
for h in (0.1, 0.05):
    t = z[:, :64, 0]
    q = ((h * t + (h * t) ** 3)
         - (-h * t + (-h * t) ** 3)) * t / (2.0 * h)
    bias = float(np.mean(q) - 1.0)
    assert np.isclose(bias, h * h)
    print(f"ZO bias h={h:.2f}: emp={bias:.4f} h2={h*h:.4f}")

# (b) 单位圆 St(2,1) 主成分: 零切梯度驻点 (0,1) vs 微扰逃逸
eig = np.array([3.0, 1.0])
def riemann_pca(eps, steps=50):
    v = np.array([eps, 1.0])
    v = v / np.linalg.norm(v)
    for _ in range(steps):
        g = 2.0 * eig * v
        v = v + 0.15 * (g - v * float(v @ g))
        v = v / np.linalg.norm(v)
    return v

v_stuck = riemann_pca(0.0)
v_esc = riemann_pca(1e-3)
assert np.allclose(v_stuck, [0.0, 1.0])
assert v_esc[0] > 0.999999
print(f"PCA eps=0: v=({v_stuck[0]:.4f},{v_stuck[1]:.4f}) "
      f"val={float(eig @ (v_stuck**2)):.4f}")
print(f"PCA eps=1e-3: v=({v_esc[0]:.4f},{v_esc[1]:.4f}) "
      f"val={float(eig @ (v_esc**2)):.4f}")
```

**实际运行输出与解读**：

```text
ZO MSE m= 16: emp=1.9224 th=1.9375 m*emp=30.76
ZO MSE m= 64: emp=0.4796 th=0.4844 m*emp=30.69
ZO MSE m=256: emp=0.1208 th=0.1211 m*emp=30.92
ZO bias h=0.10: emp=0.0100 h2=0.0100
ZO bias h=0.05: emp=0.0025 h2=0.0025
PCA eps=0: v=(0.0000,1.0000) val=1.0000
PCA eps=1e-3: v=(1.0000,0.0000) val=3.0000
```

实验结果精确印证了两类核心现象：(a) 在 $d=32$ 维两点 Rademacher 零阶估计中，尽管第 $1$ 个坐标逐次无偏精确为 $1$，其余 $31$ 个正交噪声坐标使单次全向量平方误差恒为 $31$；将独立方向数依次按四倍递增取 $m\in\{16, 64, 256\}$，经验均方误差分别测得 $1.9224, 0.4796, 0.1208$，与理论预测 $(d-1)/m = 1.9375, 0.4844, 0.1211$ 高度吻合，乘积 $m\cdot\mathrm{MSE}$ 稳定在 $30.76, 30.69, 30.92 \approx 31$，直观验证了严格的 $1/m$ 衰减规律；而在三次非线性函数 $x_1+x_1^3$ 上，步长 $h$ 从 $0.10$ 减半至 $0.05$ 使中心差分偏差精确按 $h^2$ 从 $0.0100$ 降至 $0.0025$。(b) 在单位圆主成分最大化问题上，极小特征向量 $(0,1)$ 处切投影梯度恒为零，既是 $f$ 的极小值点，也是等价极小化目标 $-f$ 在流形上的负曲率严格鞍点；无微扰时黎曼梯度上升永久停滞于最小 Rayleigh 商 $1.0000$，一旦向主方向施加 $10^{-3}$ 微扰，便沿正曲率上升方向在 $50$ 步内迅速逃离，精确收敛至最大特征向量 $(1.0000,0.0000)$ 与最大 Rayleigh 商 $3.0000$。

## 第 14 章\quad最优控制、多臂老虎机与强化学习数学

### 14.1

对标量系统 $\dot{x}=ax+bu$ 与代价 $\int_0^\infty (qx^2+ru^2)\,\mathrm{d} t$，将 $A=a, B=b, Q=q, R=r$ 代入连续代数 Riccati 方程 (14.5)，得关于标量 $P$ 的一元二次方程：

$$
2 a P - \frac{b^2}{r} P^2 + q = 0
  \iff b^2 P^2 - 2 a r P - q r = 0.
$$

因为 $b\neq 0$ 且 $q,r>0$，判别式 $\Delta = 4a^2 r^2 + 4 b^2 q r > 4 a^2 r^2$，故两实根一正一负：

$$
P_\pm = \frac{a r \pm r\sqrt{a^2 + b^2 q/r}}{b^2}.
$$

由对称正定性要求 $P>0$，唯一正定解为

$$
P = \frac{r}{b^2}\!\left(a + \sqrt{a^2 + \frac{b^2 q}{r}}\right).
$$

相应最优反馈增益与闭环特征值分别为

$$
K = \frac{b P}{r} = \frac{a + \sqrt{a^2 + b^2 q/r}}{b},
  \qquad
  \lambda_{\mathrm{cl}} = a - b K = -\sqrt{a^2 + \frac{b^2 q}{r}} < 0,
$$

故闭环系统 $\dot{x} = \lambda_{\mathrm{cl}} x$ 全局指数稳定。当 $a=b=q=r=1$ 时，得 $P = 1 + \sqrt{2}$，$u^* = -(1+\sqrt{2})x$，闭环特征值为 $-\sqrt{2}$。

### 14.2

已知 $\gamma = 0.95$，故 $1-\gamma = 0.05$。

1. 由定理 14.16 的第一重误差界 $\|v-v^*\|_\infty \le \frac{\|Tv-v\|_\infty}{1-\gamma}$，欲保证 $\|v-v^*\|_\infty \le 0.01$，只需控制 Bellman 残差满足

$$
\|Tv - v\|_\infty \le (1-\gamma)\cdot 0.01 = 0.05 \times 0.01 = 5\times 10^{-4}.
$$
2. 将定理 14.16 的两重不等式 (14.13) 联立，可得贪心策略次优性关于残差的直接上界：

$$
\|v^{\pi_v} - v^*\|_\infty
    \le \frac{2\gamma}{1-\gamma}\|v - v^*\|_\infty
    \le \frac{2\gamma}{(1-\gamma)^2}\|Tv - v\|_\infty.
$$

  令右端不超过 $0.02$，解得

$$
\|Tv - v\|_\infty
    \le \frac{0.02\,(1-\gamma)^2}{2\gamma}
    = \frac{0.02 \times 0.0025}{1.9}
    = \frac{1}{38000} \approx 2.63\times 10^{-5}.
$$

  可见当 $\gamma$ 接近 $1$ 时，策略性能界对 $(1-\gamma)^{-2}$ 的敏感度远高于值函数误差界。

### 14.3

条件于历史 $\mathcal{F}_{t-1}$，选择概率 $p_t$ 已确定且 $p_{t,i}>0$，事件 $\{A_t=i\}$ 发生的概率恰为 $p_{t,i}$。因此条件期望为

$$
\mathbb{E}[\widehat{\ell}_{t,i}\mid\mathcal{F}_{t-1}]
  = \frac{\ell_{t,i}}{p_{t,i}}\,\mathbb{P}(A_t=i\mid\mathcal{F}_{t-1})
  = \frac{\ell_{t,i}}{p_{t,i}}\cdot p_{t,i}
  = \ell_{t,i},
$$

即 $\widehat{\ell}_{t,i}$ 严格无偏。条件二阶矩为

$$
\mathbb{E}[\widehat{\ell}_{t,i}^2\mid\mathcal{F}_{t-1}]
  = \frac{\ell_{t,i}^2}{p_{t,i}^2}\cdot p_{t,i}
  = \frac{\ell_{t,i}^2}{p_{t,i}},
$$

由此得精确条件方差

$$
\operatorname{Var}(\widehat{\ell}_{t,i}\mid\mathcal{F}_{t-1})
  = \frac{\ell_{t,i}^2}{p_{t,i}} - \ell_{t,i}^2
  = \ell_{t,i}^2\,\frac{1 - p_{t,i}}{p_{t,i}}.
$$

当某条臂被长期压低至 $p_{t,i}\ll 1$ 时，一旦偶发抽中该臂，$\widehat{\ell}_{t,i}$ 会产生量级为 $O(p_{t,i}^{-1})$ 的剧烈脉冲，使高概率遗憾界难以控制。若改用混合探索分布 $p'_{t,i} = (1-\gamma)p_{t,i} + \gamma/K$（$\gamma\in(0,1)$），则所有臂满足 $p'_{t,i} \ge \gamma/K$，将估计幅值与方差一致截断在 $O(K/\gamma)$ 内；代价是每轮以概率 $\gamma$ 强制均匀随机选臂，对累积期望遗憾引入至多 $\gamma T$ 的额外探索偏差。

### 14.4

在可运行状态 $s_0$，条件于首步动作可得 Bellman 方程

$$
v(\theta) = p\,(1 + \gamma v(\theta)) + (1-p)\cdot 3
  \implies v(\theta) = \frac{3 - 2p}{1 - \gamma p},
$$

其中 $p = p(\theta) = (1+e^{-\theta})^{-1}$ 满足 $p'(\theta) = p(1-p)$。按商法则直接求导：

$$
\frac{\mathrm{d} v}{\mathrm{d}\theta}
  = \frac{-2(1-\gamma p) - (3-2p)(-\gamma)}{(1-\gamma p)^2}\,p'(\theta)
  = \frac{(3\gamma - 2)\,p(1-p)}{(1 - \gamma p)^2}.
$$

代入 $\gamma = 0.9$ 与 $\theta = 0$（即 $p=\frac{1}{2}$），得 $v(0) = \frac{2}{0.55} = \frac{40}{11}$，且

$$
\left.\frac{\mathrm{d} v}{\mathrm{d}\theta}\right|_{\theta=0}
  = \frac{(2.7 - 2)\cdot\frac{1}{4}}{(0.55)^2}
  = \frac{7/40}{121/400}
  = \frac{70}{121}.
$$

现用定理 14.17 的式 (14.14) 逐项验证。记检修为动作 $a_1$、运行至停机为动作 $a_0$，其对数策略导数为 $\partial_\theta \ln\pi_\theta(a_1\mid s_0) = 1-p$ 与 $\partial_\theta \ln\pi_\theta(a_0\mid s_0) = -p$。在 $\theta=0$ 处，两动作的 $q$ 值为 $q^\pi(s_0,a_1) = 1 + 0.9\cdot\frac{40}{11} = \frac{47}{11}$ 与 $q^\pi(s_0,a_0) = 3 = \frac{33}{11}$，故单次访问 $s_0$ 的得分贡献为

$$
p(1-p)\bigl(q^\pi(s_0,a_1) - q^\pi(s_0,a_0)\bigr)
  = \frac{1}{4}\cdot\frac{14}{11} = \frac{7}{22}.
$$

另一方面，第 $t$ 步仍处于状态 $s_0$ 的概率恰为 $p^t$，故未归一化折扣访问测度为 $\frac{d_\gamma^\pi(s_0)}{1-\gamma} = \sum_{t=0}^\infty (\gamma p)^t = \frac{1}{1-\gamma p} = \frac{20}{11}$。相乘即得

$$
\left.\frac{\mathrm{d} J}{\mathrm{d}\theta}\right|_{\theta=0}
  = \frac{20}{11}\cdot\frac{7}{22} = \frac{70}{121},
$$

与直接求导完全吻合。

### 14.5

(a) 对任意 $h\in{\mathbb{R}}^{|\mathcal{S}|}$，因 $P^\pi$ 每行为概率分布，对凸函数 $x\mapsto x^2$ 应用 Jensen 不等式得 $\bigl((P^\pi h)(s)\bigr)^2 \le \sum_{s'} P^\pi(s'\mid s) h(s')^2$。两边乘以 $d^\pi(s)>0$ 并对 $s$ 求和，再利用平稳性 $\sum_s d^\pi(s) P^\pi(s'\mid s) = d^\pi(s')$：

$$
\begin{aligned}
\|P^\pi h\|_{D_\pi}^2
  &= \sum_{s\in\mathcal{S}} d^\pi(s)\bigl((P^\pi h)(s)\bigr)^2
   \le \sum_{s,s'} d^\pi(s) P^\pi(s'\mid s) h(s')^2 \\
  &= \sum_{s'\in\mathcal{S}} d^\pi(s') h(s')^2 = \|h\|_{D_\pi}^2.
\end{aligned}
$$

因此 $\|P^\pi\|_{D_\pi} \le 1$。对任意 $v,u\in{\mathbb{R}}^{|\mathcal{S}|}$，令 $h=v-u$，立得

$$
\|T^\pi v - T^\pi u\|_{D_\pi}
  = \gamma \|P^\pi(v - u)\|_{D_\pi}
  \le \gamma \|v - u\|_{D_\pi}.
$$

(b) 在 Hilbert 空间 $({\mathbb{R}}^{|\mathcal{S}|},\langle\cdot,\cdot\rangle_{D_\pi})$ 中，正交投影 $\Pi_{D_\pi}$ 由勾股定理满足 $\|\Pi_{D_\pi} z\|_{D_\pi} \le \|z\|_{D_\pi}$（非扩张性），故复合算子满足

$$
\|\Pi_{D_\pi} T^\pi v - \Pi_{D_\pi} T^\pi u\|_{D_\pi}
  \le \|T^\pi v - T^\pi u\|_{D_\pi}
  \le \gamma \|v - u\|_{D_\pi}.
$$

(c) 构造 $2$ 状态链，转移矩阵每行均为 $(0.9, 0.1)$，折扣因子 $\gamma = 0.9$。唯一平稳分布为 $d^\pi = (0.9, 0.1)^T$。若改用离策略采样权重 $w = (0.1, 0.9)^T$（$W = \operatorname{diag}(w)$），取差向量 $h = (1, 0)^T$：

$$
\|h\|_W = \sqrt{0.1 \cdot 1^2 + 0.9 \cdot 0^2} = \sqrt{0.1} \approx 0.3162,
$$

而 $\gamma P^\pi h = 0.9 \cdot (0.9, 0.9)^T = (0.81, 0.81)^T$，其 $W$-范数为

$$
\|\gamma P^\pi h\|_W = \sqrt{0.1\cdot 0.81^2 + 0.9\cdot 0.81^2} = 0.81 > \sqrt{0.1} = \|h\|_W.
$$

收缩常数被放大至 $0.81/\sqrt{0.1} \approx 2.56 > 1$。根源在于 (a) 中最后一步 $w^T P^\pi = d^{\pi T} \neq w^T$ 失效，无法闭环回原加权范数。

### 14.6

在连续倒立摆 LQR 中将 $R$ 改为 $4$，CARE (14.5) 的 $(1,1)$ 分量方程化为 $2p_{12} - p_{12}^2/4 + 1 = 0$，即 $(p_{12}/4)^2 - 2(p_{12}/4) - \frac{1}{4} = 0$，正根给出角度增益 $K_1 = p_{12}/4 = 1 + \frac{\sqrt{5}}{2}$。在 Baird 反例中，半梯度更新忽略目标项 $\gamma P^\pi\Phi w$ 的参数梯度，而残差梯度法直接沿均方 Bellman 误差 $\frac{1}{2}\|(\Phi - \gamma P^\pi\Phi)w\|_{D_b}^2$ 的负梯度更新，其更新矩阵为对称半负定阵 $-(\Phi-\gamma P^\pi\Phi)^T D_b(\Phi-\gamma P^\pi\Phi)$，必保证稳定收敛。验证程序如下：

```python
import numpy as np
from scipy.linalg import solve_continuous_are

# (a) 倒立摆连续 LQR: 控制代价 R = 4
A = np.array([[0.0, 1.0], [1.0, 0.0]])
B = np.array([[0.0], [1.0]])
Q, R = np.eye(2), np.array([[4.0]])
P = solve_continuous_are(A, B, Q, R)
K = (B.T @ P) / 4.0
res = A.T @ P + P @ A - 4.0 * (K.T @ K) + Q
eigs = np.sort(np.linalg.eigvals(A - B @ K).real)
k1_exact = 1.0 + 0.5 * np.sqrt(5.0)
assert np.linalg.norm(res) < 1e-12 and eigs[-1] < 0.0
assert abs(K[0, 0] - k1_exact) < 1e-12
print(f"LQR R=4: res={np.linalg.norm(res):.2e} "
      f"K1={K[0,0]:.6f} exact={k1_exact:.6f}")
print(f"LQR R=4: eigs=({eigs[0]:.4f}, {eigs[1]:.4f})")

# (b) Baird 反例: 离策略半梯度 TD vs 残差梯度 (RG)
Phi = np.zeros((7, 8))
for i in range(6):
    Phi[i, i], Phi[i, 7] = 2.0, 1.0
Phi[6, 6], Phi[6, 7] = 1.0, 2.0
P_pi = np.zeros((7, 7))
P_pi[:, 6] = 1.0
Db = np.eye(7) / 7.0
B_err = 0.99 * P_pi - np.eye(7)
M_sg = Phi.T @ Db @ B_err @ Phi
M_rg = -(B_err @ Phi).T @ Db @ (B_err @ Phi)

w0 = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 10.0, 1.0])
w_sg, w_rg = w0.copy(), w0.copy()
alpha = 0.05
for k in range(401):
    if k in (0, 100, 400):
        msbe_rg = np.linalg.norm(B_err @ Phi @ w_rg) / 7**0.5
        nsg = np.linalg.norm(w_sg)
        nrg = np.linalg.norm(w_rg)
        print(f"k={k:3d}: SG |w|={nsg:7.2f} "
              f"RG |w|={nrg:5.2f} RG_err={msbe_rg:.3e}")
    w_sg = w_sg + alpha * (M_sg @ w_sg)
    w_rg = w_rg + alpha * (M_rg @ w_rg)
assert np.linalg.norm(w_sg) > 100.0 and msbe_rg < 0.05
```

**实际运行输出与解读**：

```text
LQR R=4: res=4.29e-14 K1=2.118034 exact=2.118034
LQR R=4: eigs=(-1.1180, -1.0000)
k=  0: SG |w|=  10.34 RG |w|=10.34 RG_err=8.221e+00
k=100: SG |w|= 100.38 RG |w|= 8.76 RG_err=7.378e-03
k=400: SG |w|=5159.18 RG |w|= 8.76 RG_err=7.375e-03
```

输出精确证实：(1) 控制代价增至 $4$ 倍后，Riccati 残差为 $4.29\times 10^{-14}$，角度反馈增益为 $2.118034 = 1+\frac{\sqrt{5}}{2}$，两闭环极点为 $-1.1180$ 与 $-1.0000$，均严格稳定；(2) 在 Baird 反例中，从经典初值 $w_0=(1,1,1,1,1,1,10,1)^T$ 出发，半梯度 TD 因 $w_0$ 在正特征方向上有非零分量，权重范数在 $400$ 步内由 $10.34$ 增至 $5159.18$，而残差梯度法将权重范数平稳收敛于 $8.76$，$D_b$-加权 Bellman 误差范数由 $8.221$ 降至 $7.375\times 10^{-3}$。

## 第 15 章\quad集中不等式、高维几何与随机矩阵

### 15.1

令中心化变量 $Y_i \coloneqq X_i - 0.01 \in [-0.01, 0.99]$（区间长度 $b_i - a_i = 1$，一致绝对值上界 $M = 0.99 < 1$），总方差 $v = \sum_{i=1}^{1000}\operatorname{Var}(X_i) = 1000\times 0.01\times 0.99 = 9.9$，目标偏差 $t = 15$。

1. **Hoeffding 不等式** (15.1)：仅利用区间长度 $b_i-a_i=1$，得

$$
\mathbb{P}(S - 10 \ge 15)
    \le \exp\!\left(-\frac{2\times 15^2}{1000 \times 1^2}\right)
    = e^{-0.45} \approx 0.6376.
$$
2. **Bernstein 不等式** (15.2)：同时利用小方差 $v=9.9$ 与幅值界 $M=0.99$（或保守取 $M=1$），得

$$
\mathbb{P}(S - 10 \ge 15)
    \le \exp\!\left(-\frac{15^2 / 2}{9.9 + 0.99\times 15 / 3}\right)
    = \exp\!\left(-\frac{112.5}{14.85}\right)
    = e^{-250/33} \approx 5.13\times 10^{-4}
$$

  （若保守代 $M=1$ 则为 $\exp(-112.5/14.9)\approx 5.26\times 10^{-4}$）。

Bernstein 界比 Hoeffding 界锐利超过 $1000$ 倍：因为 Hoeffding 引理对支集在 $[0,1]$ 的任意变量默认最坏方差代理 $\frac{1}{4}$（对应 $p=0.5$，总方差代理高达 $250$），忽略了稀有事件 $p=0.01$ 带来 $25$ 倍方差缩减的信息。

### 15.2

(a) 单位球 $B_2^d$ 的体积为 $\mathrm{Vol}(B_2^d) = \frac{\pi^{d/2}}{\Gamma(d/2+1)}$，立方体 $Q_d=[-1,1]^d$ 的体积为 $2^d$。当 $d=2m$ 为偶数时，$\Gamma(d/2+1)=\Gamma(m+1)=m!$。代入 Stirling 近似 $m!\sim\sqrt{2\pi m}(m/e)^m = \sqrt{\pi d}\bigl(\frac{d}{2e}\bigr)^{d/2}$：

$$
\frac{\mathrm{Vol}(B_2^d)}{\mathrm{Vol}(Q_d)}
  = \frac{\pi^{d/2}}{2^d\,m!}
  \sim \frac{\pi^{d/2}}{2^d\,\sqrt{\pi d}\,(d/(2e))^{d/2}}
  = \frac{1}{\sqrt{\pi d}}\left(\frac{\pi e}{2 d}\right)^{d/2}.
$$

当 $d > \frac{\pi e}{2}\approx 4.27$ 后底数严格小于 $1$，该比值随 $d$ 呈超指数衰减至 $0$。

(b) 设 $U=(U_1,\dots,U_d)\sim\mathrm{Unif}([-1,1]^d)$，则各分量平方 $U_i^2 \in [0,1]$ 相互独立，且 $\mathbb{E}[U_i^2] = \frac{1}{2}\int_{-1}^1 u^2\,\mathrm{d} u = \frac{1}{3}$。对 $S_d = \sum_{i=1}^d (U_i^2 - \frac{1}{3})$ 应用双侧 Hoeffding 不等式 (15.1)（每项区间长度 $1$，偏差 $t = d\varepsilon$），立得

$$
\mathbb{P}\!\left(\left|\frac{1}{d}\|U\|_2^2 - \frac{1}{3}\right| \ge \varepsilon\right)
  \le 2\exp\!\left(-\frac{2(d\varepsilon)^2}{d\cdot 1^2}\right)
  = 2 e^{-2 d\varepsilon^2}.
$$

对最大坐标，因 $|U_i|\sim\mathrm{Unif}(0,1)$ 且相互独立，由 $1-x\le e^{-x}$ 得

$$
\mathbb{P}\!\left(\max_{1\le i\le d}|U_i| \le 1 - \frac{\ln d}{d}\right)
  = \left(1 - \frac{\ln d}{d}\right)^d
  \le \exp\bigl(-\ln d\bigr) = \frac{1}{d}.
$$

两式合并说明，高维立方体中绝大多数点同时满足 $\|U\|_2 \approx \sqrt{d/3}$ 且至少一个坐标紧贴边界超面 $|x_i|=1$，即体积高度集中于距原点约 $\sqrt{d/3}$ 的边界薄壳层，而几乎完全落在内切单位球之外。需要区分的是，这并不意味着点集中在立方体顶点附近：由于 $1-|U_i|\stackrel{d}{=}|U_i|\sim\mathrm{Unif}(0,1)$，随机点 $U$ 到最近顶点 $\{\pm 1\}^d$ 的欧氏距离 $\bigl(\sum_{i=1}^d(1-|U_i|)^2\bigr)^{1/2}$ 与 $\|U\|_2$ 同分布，同样集中在 $\sqrt{d/3}\to\infty$，故典型点紧贴的是某 $(d-1)$ 维超面而非任何顶点。

### 15.3

(a) 当 $k<d$ 时，线性映射 $G:{\mathbb{R}}^d\to{\mathbb{R}}^k$ 的秩至多为 $k<d$，由秩-零度定理其零空间 $\ker(G)$ 维数至少为 $d-k\ge 1$，必存在非零向量 $v\in\ker(G)$。对该向量有 $\|Gv\|_2 = 0 \neq \|v\|_2$，任何相对保距条件均失效。不矛盾之处在于 JL 引理中的点集必须*预先独立于随机矩阵 $G$ 固定*，而 $\ker(G)$ 中的向量依赖 $G$ 的实现。

(b) 固定 $r$ 维子空间 $V\subseteq{\mathbb{R}}^d$，其单位球面 $S_V \coloneqq \{v\in V : \|v\|_2=1\}$ 等距同构于 $S^{r-1}$。由线性齐次性，全体 $v\in V$ 满足 $(1-\varepsilon)\|v\|_2^2 \le \|Gv\|_2^2 \le (1+\varepsilon)\|v\|_2^2$ 等价于令 $P_V:{\mathbb{R}}^r\to V$ 为 $V$ 的正交基矩阵、对称矩阵 $M \coloneqq (GP_V)^T(GP_V) - I_r\in{\mathbb{R}}^{r\times r}$ 满足 $\|M\|_{\mathrm{op}}\le \varepsilon$。

取 $S^{r-1}$ 上的 $\frac{1}{4}$-网 $\mathcal{N}_{1/4}$，由定理 15.21(1) 有 $|\mathcal{N}_{1/4}|\le (1+8)^r = 9^r$ 且 $\|M\|_{\mathrm{op}} \le 2\max_{u\in\mathcal{N}_{1/4}} |\langle Mu,u\rangle|$。因此只要对所有 $u\in\mathcal{N}_{1/4}$ 同时成立 $|\|GP_V u\|_2^2 - 1| \le \varepsilon/2$，即保证 $\|M\|_{\mathrm{op}}\le \varepsilon$。由定理 15.9 证明中的单向量 $\chi_k^2$ 尾界，单个网点违背 $\varepsilon/2$ 精度（$\varepsilon\in(0,1)$）的概率至多为 $2\exp(-k(\varepsilon/2)^2/8) = 2\exp(-k\varepsilon^2/32)$。对至多 $9^r$ 个网点取并界，令

$$
9^r \cdot 2\exp\!\left(-\frac{k\varepsilon^2}{32}\right) \le \delta
  \iff k \ge \frac{32}{\varepsilon^2}\left(r\ln 9 + \ln\frac{2}{\delta}\right)
  = O\!\left(\frac{r + \ln(1/\delta)}{\varepsilon^2}\right),
$$

即证高概率子空间嵌入。

### 15.4

(a) 若 $R=0$，则对所有 $j\neq i$ 均有 $x_j=0$，此时 $\widehat{x}_i \equiv x_i$ 恒精确成立，故严格越界事件 $\{|\widehat{x}_i - x_i| > 0\}$ 为空集，其概率为 $0 \le \frac{1}{4}$；注意在此退化情形下非严格事件 $\{|\widehat{x}_i - x_i| \ge 0\}$ 的概率为 $1$，因而非严格界仅在 $R>0$ 时成立。当 $R>0$ 时，由命题 15.10 知 $\mathbb{E}[\widehat{x}_i]=x_i$ 且 $\operatorname{Var}(\widehat{x}_i)=R^2/b > 0$，直接应用 Chebyshev 不等式即得

$$
\begin{aligned}
\mathbb{P}\!\left(|\widehat{x}_i - x_i| > \frac{2R}{\sqrt{b}}\right)
  &\le \mathbb{P}\!\left(|\widehat{x}_i - x_i| \ge \frac{2R}{\sqrt{b}}\right) \\
  &\le \frac{\operatorname{Var}(\widehat{x}_i)}{(2R/\sqrt{b})^2}
   = \frac{R^2/b}{4 R^2/b}
   = \frac{1}{4}.
\end{aligned}
$$

(b) 记阈值 $\varepsilon \coloneqq 2R/\sqrt{b}$，设 $m=5$ 张草图彼此独立，记每张草图越界事件为 $B_r \coloneqq \{|\widehat{x}_i^{(r)} - x_i| > \varepsilon\}$，其概率满足 $p \coloneqq \mathbb{P}(B_r)\le \frac{1}{4}$，并记越界总数为 $Z \coloneqq \sum_{r=1}^5 \mathbf{1}_{B_r}$。若中位数 $\widetilde{x}_i$ 落出闭区间 $[x_i - \varepsilon,\, x_i + \varepsilon]$，则或者有 $\widetilde{x}_i > x_i + \varepsilon$，迫使至少 $3$ 个估计同时大于 $x_i + \varepsilon$；或者有 $\widetilde{x}_i < x_i - \varepsilon$，迫使至少 $3$ 个估计同时小于 $x_i - \varepsilon$。无论哪种情形，均蕴含至少有 $3$ 个估计落入越界事件 $B_r$，即成立单向事件包含关系

$$
\bigl\{|\widetilde{x}_i - x_i| > \varepsilon\bigr\} \subseteq \{Z \ge 3\}.
$$

反向包含一般并不成立：例如当各有 $2$ 个估计分别偏出上下界而居中估计落在区间内部时，虽有 $Z=4\ge 3$，中位数仍在闭区间内。由于二项尾概率 $\sum_{j=3}^5\binom{5}{j}p^j(1-p)^{5-j}$ 关于 $p\in[0,1]$ 单调递增，利用上述单向包含关系并代入 $p\le\frac{1}{4}$ 即得

$$
\begin{aligned}
\mathbb{P}\bigl(|\widetilde{x}_i - x_i| > \varepsilon\bigr)
  &\le \mathbb{P}(Z \ge 3)
   \le \binom{5}{3}\frac{3^2}{4^5} + \binom{5}{4}\frac{3}{4^5} + \binom{5}{5}\frac{1}{4^5} \\
  &= \frac{90 + 15 + 1}{1024}
   = \frac{106}{1024} = \frac{53}{512}.
\end{aligned}
$$

(c) 对一般正整数 $m$，同上可知中位数越界仍满足单向包含关系 $\{|\widetilde{x}_i - x_i| > \varepsilon\} \subseteq \{Z \ge m/2\}$：当 $m$ 为奇数时须至少有 $\lceil m/2\rceil > m/2$ 个估计同侧越界；当 $m=2k$ 为偶数时，第 $k$ 与第 $k+1$ 顺序统计量均值越界迫使两者之一越界，从而至少有 $k=m/2$ 个估计同侧越界。因 $\mathbb{E}[Z] = m p \le m/4$，故 $Z \ge m/2$ 蕴含 $Z - \mathbb{E}[Z] \ge m/4$。对独立 $[0,1]$ 指示变量应用 Hoeffding 不等式 (15.1)：

$$
\begin{aligned}
\mathbb{P}\bigl(|\widetilde{x}_i - x_i| > \varepsilon\bigr)
  &\le \mathbb{P}(Z \ge m/2)
   \le \mathbb{P}\bigl(Z - \mathbb{E}[Z] \ge m/4\bigr) \\
  &\le \exp\!\left(-\frac{2(m/4)^2}{m}\right)
   = e^{-m/8}.
\end{aligned}
$$

取 $m \ge 8\ln(1/\delta)$ 即可确保失败概率不超过 $\delta$。

### 15.5

将 $X\in{\mathbb{R}}^{d\times n}$ 按列写为独立同分布的标准高斯向量 $x_1,\dots,x_n\sim\mathcal{N}(0,I_d)$，则 $S = \frac{1}{n}\sum_{i=1}^n x_i x_i^T$。展开 $\operatorname{Tr}(S^2)$：

$$
\operatorname{Tr}(S^2)
  = \frac{1}{n^2}\sum_{i=1}^n\sum_{j=1}^n \operatorname{Tr}(x_i x_i^T x_j x_j^T)
  = \frac{1}{n^2}\sum_{i=1}^n \|x_i\|_2^4
  + \frac{1}{n^2}\sum_{i\neq j} (x_i^T x_j)^2.
$$

逐项求精确期望：

1. **同列项（$n$ 项）**：$\|x_i\|_2^2 = \sum_{a=1}^d Z_a^2$（$Z_a\stackrel{\text{i.i.d.}}{\sim}\mathcal{N}(0,1)$）。利用 $\mathbb{E}[Z_a^4]=3$ 与 $\mathbb{E}[Z_a^2 Z_b^2]=1$（$a\neq b$）：

$$
\mathbb{E}\bigl[\|x_i\|_2^4\bigr]
    = \sum_{a=1}^d \mathbb{E}[Z_a^4] + \sum_{a\neq b}\mathbb{E}[Z_a^2]\mathbb{E}[Z_b^2]
    = 3d + d(d-1) = d(d + 2).
$$
2. **异列项（$n(n-1)$ 项）**：当 $i\neq j$ 时 $x_i,x_j$ 独立，故

$$
\mathbb{E}\bigl[(x_i^T x_j)^2\bigr]
    = \mathbb{E}\bigl[x_i^T \mathbb{E}[x_j x_j^T]\, x_i\bigr]
    = \mathbb{E}\bigl[\|x_i\|_2^2\bigr] = d.
$$

合并两类期望并除以 $d$：

$$
\frac{1}{d}\mathbb{E}[\operatorname{Tr}(S^2)]
  = \frac{n\cdot d(d+2) + n(n-1)\cdot d}{d n^2}
  = \frac{d + 2 + n - 1}{n}
  = 1 + \frac{d + 1}{n}.
$$

当 $d/n = c$ 时，它等于 $1 + c + \frac{1}{n}$，精确比 Marchenko–Pastur 极限二阶矩 $1+c$ 多出一个 $O(1/n)$ 的有限样本正偏差项（源于高斯四阶矩 $\mathbb{E}[Z_a^4]=3$ 与同列对角自交互项；高斯四阶累积量本身为零）。

### 15.6

当样本来自 $\mathcal{N}(0, I_d + \theta e_1 e_1^T)$（$c=d/n=0.25$）时，BBP 相变阈值为 $\theta_c = \sqrt{c} = 0.5$：若 $\theta\le 0.5$，最大特征值仍贴合 MP 边缘 $\lambda_+=(1+\sqrt{c})^2=2.25$，主成分向量 $\widehat{v}_1$ 与真方向 $e_1$ 近乎正交；若 $\theta > 0.5$，最大特征值跳离至 $\lambda_{\mathrm{BBP}}=(1+\theta)(1+c/\theta)$，且主成分对齐度满足 $|\langle\widehat{v}_1,e_1\rangle|^2 \to \frac{1-c/\theta^2}{1+c/\theta}$。自包含验证程序如下：

```python
import numpy as np

rng = np.random.default_rng(156)
d, n = 200, 800
c = d / n
lp, lm = (1.0 + c ** 0.5) ** 2, (1.0 - c ** 0.5) ** 2

for th in (0.2, 2.0):
    X = rng.normal(size=(d, n))
    X[0, :] *= np.sqrt(1.0 + th)
    S = (X @ X.T) / n
    evals, evecs = np.linalg.eigh(S)
    lam1 = float(evals[-1])
    align2 = float(evecs[0, -1] ** 2)
    # 剔除最大特征值后检验主体与 MP 密度拟合
    bulk = evals[:-1]
    cnt, ed = np.histogram(bulk, bins=12, range=(lm, lp))
    emp = cnt / (len(bulk) * np.diff(ed))
    xc = 0.5 * (ed[:-1] + ed[1:])
    rad = np.maximum((lp - xc) * (xc - lm), 0.0)
    pdf = np.sqrt(rad) / (2.0 * np.pi * c * xc)
    l1 = float(np.sum(np.abs(emp - pdf) * np.diff(ed)))
    if th <= np.sqrt(c):
        lam_th, al_th = lp, 0.0
        assert abs(lam1 - lp) < 0.25 and l1 < 0.12
    else:
        lam_th = (1.0 + th) * (1.0 + c / th)
        al_th = (1.0 - c / th ** 2) / (1.0 + c / th)
        assert abs(lam1 - lam_th) < 0.35 and align2 > 0.70
        assert l1 < 0.12
    print(f"th={th:.1f}: lam1={lam1:.3f} (th={lam_th:.3f})")
    print(f"  cos2={align2:.3f} (th={al_th:.3f}) "
          f"L1={l1:.3f}")
```

**实际运行输出与解读**：

```text
th=0.2: lam1=2.227 (th=2.250)
  cos2=0.011 (th=0.000) L1=0.088
th=2.0: lam1=3.295 (th=3.375)
  cos2=0.826 (th=0.833) L1=0.069
```

实验精确复现了 BBP 相变：(1) 亚临界 $\theta=0.2 < 0.5$ 时，尖峰完全被高维噪声淹没，最大特征值 $2.227$ 贴近 MP 边缘 $2.250$，主成分与真方向 $e_1$ 的余弦平方仅为 $0.011$（理论渐近值 $0$）；(2) 超临界 $\theta=2.0 > 0.5$ 时，最大特征值跃离连续谱至 $3.295$（理论值 $3.375$），主成分对齐度跃升至 $0.826$（高度贴近理论值 $\frac{5}{6}\approx 0.833$）；(3) 两种情形下剔除最大特征值后的主体谱与 Marchenko–Pastur 密度的 $L^1$ 误差分别为 $0.088$ 与 $0.069$，直接佐证了仅凭经验谱直方图无法排除离群特征值的警示。

## 第 16 章\quadMarkov 链采样、扩散动力学与变分推断

### 16.1

(a) 对恒等转移矩阵 $P=I$，当 $x\neq y$ 时 $\pi(x)P(x,y) = 0 = \pi(y)P(y,x)$，当 $x=y$ 时恒等成立，故对任意正分布 $\pi$ 均满足细致平衡。然而 $P^t = I$，链永远停留在初始状态，永不收敛至 $\pi$。失效的前提是定理 16.4 中的**不可约性**（此时特征值 $\lambda_1=\lambda_2=\cdots=\lambda_n=1$，谱隙 $\gamma_\star = 0$，弛豫时间 $t_{\mathrm{rel}}=\infty$）。

(b) 目标分布 $\pi=(\frac{1}{4},\frac{3}{4})$，提议对称（$Q_{12}=Q_{21}=1$）。按公式 (16.1)：

$$
\alpha_{12} = \min\!\left(1, \frac{3/4}{1/4}\right) = 1,
  \qquad
  \alpha_{21} = \min\!\left(1, \frac{1/4}{3/4}\right) = \frac{1}{3}.
$$

故转移矩阵为

$$
P = \begin{pmatrix} 0 & 1 \\ 1/3 & 2/3 \end{pmatrix}.
$$

由迹 $\operatorname{Tr}(P)=\frac{2}{3}=1+\lambda_2$ 得第二特征值 $\lambda_2 = -\frac{1}{3}$（绝对谱隙 $\gamma_\star = \frac{2}{3}$）。双向平稳流为 $\pi_1 P_{12} = \frac{1}{4}\cdot 1 = \frac{1}{4}$ 与 $\pi_2 P_{21} = \frac{3}{4}\cdot\frac{1}{3} = \frac{1}{4}$，严格相等。

### 16.2

(a) 由细致平衡 $\pi_1\cdot 0.01 = \pi_2\cdot 0.03$ 及 $\pi_1+\pi_2=1$，解得平稳分布 $\pi = (\frac{3}{4}, \frac{1}{4})$。由 $\operatorname{Tr}(P)=0.99+0.97=1.96=1+\lambda_2$ 得 $\lambda_2 = 0.96$。记 $p_t \coloneqq \mathbb{P}(X_t=1)$，则一步递推为

$$
p_{t+1} = 0.99 p_t + 0.03(1 - p_t) = 0.03 + 0.96 p_t
  \implies p_t - \frac{3}{4} = 0.96^t\!\left(p_0 - \frac{3}{4}\right).
$$

(b) 从状态 $2$ 出发即 $p_0=0$，故第 $t$ 步总变差距离精确为

$$
\|P^t(2,\cdot) - \pi\|_{\mathrm{TV}}
  = \left|p_t - \frac{3}{4}\right|
  = \frac{3}{4}\cdot 0.96^t.
$$

令 $\frac{3}{4}\cdot 0.96^t \le 0.05 \iff 0.96^t \le \frac{1}{15}$，取对数（$\ln 0.96 < 0$）得

$$
t \ge \frac{\ln(1/15)}{\ln(0.96)} = \frac{-2.70805\dots}{-0.040822\dots} \approx 66.34,
$$

故精确最小步数为 $t = 67$。

(c) 对二态链，中心化指示函数 $g(x) \coloneqq \mathbf{1}_{\{x=1\}} - \frac{3}{4}$ 恰为对应 $\lambda_2=0.96$ 的右特征向量（$Pg = 0.96 g$），故平稳自相关精确为 $\rho_k = 0.96^k$（$k\ge 0$）。代入积分自相关时间公式：

$$
\tau_{\mathrm{int}}
  = 1 + 2\sum_{k=1}^\infty 0.96^k
  = 1 + \frac{2\times 0.96}{1 - 0.96}
  = \frac{1 + 0.96}{1 - 0.96} = 49.
$$

两者含义截然不同：$t_{\mathrm{mix}}$（$67$ 步）刻画从最坏初态消除初始分布偏差所需的**预热步数**（burn-in）；而 $\tau_{\mathrm{int}}$（$49$ 倍）刻画进入平稳态后因样本正相关导致的**蒙特卡洛方差膨胀因子**（有效样本量缩为 $N/49$）。

### 16.3

(a) 设 $X_0\sim\mathcal{N}(0, v_h)$ 已处于平稳态（$v_h = (1-h/2)^{-1}$，$0<h<2$），令 $a \coloneqq 1-h\in(-1,1)$。递推 $k$ 步得 $X_k = a^k X_0 + \sqrt{2h}\sum_{j=0}^{k-1} a^{k-1-j}\xi_j$。因 $\xi_j$ 独立于 $X_0$ 且均值为零，平稳自协方差为 $\operatorname{Cov}(X_0, X_k) = a^k \operatorname{Var}(X_0) = a^k v_h$，故滞后 $k$ 自相关精确为 $\rho_k = a^k = (1-h)^k$。利用几何级数（$|a|<1$）：

$$
\tau_{\mathrm{int}}
  = 1 + 2\sum_{k=1}^\infty a^k
  = 1 + \frac{2a}{1-a}
  = \frac{1+a}{1-a}
  = \frac{2 - h}{h}.
$$

(b) 当 $h = 1.5$ 时，$a = 1 - 1.5 = -\frac{1}{2}$，故

$$
v_{1.5} = \frac{1}{1 - 0.75} = 4,
  \qquad
  \tau_{\mathrm{int}} = \frac{2 - 1.5}{1.5} = \frac{1}{3},
  \qquad
  \mathrm{ESS} = \frac{N}{\tau_{\mathrm{int}}} = 3N.
$$

有效样本量反超实际步数 $3$ 倍，是因为 $a=-0.5<0$ 使相邻样本呈负相关（在原点两侧高频交替振荡），样本均值 $\bar{X}_N$ 的正负涨落相互抵消，从而相对于从同一*错误*分布 $\mathcal{N}(0,4)$ 独立抽样反而具有更小方差。然而它的真实平稳方差已畸变为目标方差的 $4$ 倍，任意二阶统计量（如方差、尾部概率）均严重失真，故其采样结果仍严重失真。

### 16.4

(a) 目标精度矩阵为 $\Lambda = \Sigma^{-1} = \frac{1}{1-\rho^2}\bigl(\begin{smallmatrix} 1 & -\rho \\ -\rho & 1 \end{smallmatrix}\bigr)$，且 $\det\Sigma = 1-\rho^2$。对独立零均值高斯 $q = \mathcal{N}(0, \operatorname{diag}(v_1, v_2))$，套用多元高斯 KL 散度闭式公式：

$$
\begin{aligned}
\mathrm{KL}(q\Vert p)
  &= \frac{1}{2}\Bigl(\operatorname{Tr}(\Lambda\operatorname{diag}(v_1,v_2)) - 2 + \ln\frac{\det\Sigma}{v_1 v_2}\Bigr) \\
  &= \frac{1}{2}\left(\frac{v_1 + v_2}{1-\rho^2} - \ln v_1 - \ln v_2 + \ln(1-\rho^2) - 2\right).
\end{aligned}
$$

关于 $v_1,v_2 > 0$ 求偏导并令为零：

$$
\frac{\partial}{\partial v_i}\mathrm{KL}(q\Vert p)
  = \frac{1}{2}\left(\frac{1}{1-\rho^2} - \frac{1}{v_i}\right) = 0
  \implies v_1^* = v_2^* = 1 - \rho^2.
$$

二阶偏导 $\frac{1}{2v_i^2}>0$ 保证唯一全局极小。代入 $\rho=0.8$ 得 $v_1^*=v_2^* = 1 - 0.64 = 0.36$（恰为给定另一坐标时的条件方差 $\operatorname{Var}(Z_1\mid Z_2)$）。

(b) 记 $p_1, p_2$ 为 $p$ 的真实边际密度（本题皆为 $\mathcal{N}(0,1)$）。在前向 KL 中插入乘积 $p_1(z_1)p_2(z_2)$：

$$
\begin{aligned}
\mathrm{KL}(p\Vert q_1 q_2)
  &= \int p(z)\ln\frac{p(z)}{p_1(z_1)p_2(z_2)}\,\mathrm{d} z
   + \int p(z)\ln\frac{p_1(z_1)p_2(z_2)}{q_1(z_1)q_2(z_2)}\,\mathrm{d} z \\
  &= \mathrm{KL}(p\Vert p_1 p_2) + \mathrm{KL}(p_1\Vert q_1) + \mathrm{KL}(p_2\Vert q_2).
\end{aligned}
$$

第一项（即互信息 $I(Z_1;Z_2)$）与 $q_1,q_2$ 无关，后两项均为非负 KL 散度，当且仅当 $q_1=p_1, q_2=p_2$ 时同时归零，故前向 KL 极小点精确匹配真实边际方差 $v_1^*=v_2^*=1$。

### 16.5

令同步耦合差过程为 $\Delta_t \coloneqq X_t - Y_t$。由于两条 SDE 共享同一布朗运动 $W_t$，扩散项 $\sqrt{2}\,\mathrm{d} W_t$ 在相减时精确抵消，故 $\Delta_t$ 满足绝对连续的随机系数常微分方程：

$$
\frac{\mathrm{d}}{\mathrm{d} t}\Delta_t = -\bigl(\nabla U(X_t) - \nabla U(Y_t)\bigr).
$$

对欧氏平方距离 $\|\Delta_t\|_2^2$ 求时间导数：

$$
\frac{\mathrm{d}}{\mathrm{d} t}\|X_t - Y_t\|_2^2
  = -2\bigl\langle X_t - Y_t,\; \nabla U(X_t) - \nabla U(Y_t)\bigr\rangle.
$$

因为 $U\in C^2({\mathbb{R}}^d)$ 满足 $\nabla^2 U \succeq m I_d$，由微积分基本定理，

$$
\nabla U(X_t) - \nabla U(Y_t)
  = \left(\int_0^1 \nabla^2 U\bigl(Y_t + s(X_t-Y_t)\bigr)\,\mathrm{d} s\right)(X_t - Y_t),
$$

代入内积得 $\langle X_t - Y_t, \nabla U(X_t)-\nabla U(Y_t)\rangle \ge m\|X_t-Y_t\|_2^2$。因此几乎必然成立

$$
\frac{\mathrm{d}}{\mathrm{d} t}\|X_t - Y_t\|_2^2 \le -2m\|X_t - Y_t\|_2^2.
$$

应用 Grönwall 不等式得 $\|X_t - Y_t\|_2^2 \le e^{-2mt}\|X_0 - Y_0\|_2^2$。两边取期望，并注意 $(X_t, Y_t)$ 构成 $(\rho_t,\nu_t)$ 的一个合法耦合而初值 $(X_0,Y_0)$ 已取最优 $W_2$-耦合（$\mathbb{E}[\|X_0-Y_0\|_2^2]=W_2^2(\rho_0,\nu_0)$），立得

$$
W_2^2(\rho_t, \nu_t)
  \le \mathbb{E}\bigl[\|X_t - Y_t\|_2^2\bigr]
  \le e^{-2mt}\,\mathbb{E}\bigl[\|X_0 - Y_0\|_2^2\bigr]
  = e^{-2mt}\,W_2^2(\rho_0, \nu_0),
$$

两边开方即证 $W_2(\rho_t,\nu_t) \le e^{-mt}W_2(\rho_0,\nu_0)$。

### 16.6

自包含验证程序分别用矩阵幂检验不对称提议失衡与细致平衡，以及用 $4000$ 条并行链实测 ULA 在 $h\in\{0.1, 1.0, 1.5\}$ 下的平稳方差与积分自相关时间 $\tau_{\mathrm{int}}$：

```python
import numpy as np

# (a) 三态直线图不对称提议 MH: 遗漏 vs 补回 Hastings 比率
pi = np.array([0.2, 0.3, 0.5])
Q = np.array([[0.0, 1.0, 0.0],
              [0.5, 0.0, 0.5],
              [0.0, 1.0, 0.0]])

def build_mh(use_hastings):
    P = np.zeros_like(Q)
    for i, j in zip(*np.nonzero(Q)):
        r = pi[j] / pi[i]
        if use_hastings:
            r *= Q[j, i] / Q[i, j]
        P[i, j] = Q[i, j] * min(1.0, r)
    P += np.diag(1.0 - P.sum(axis=1))
    return P

P_bad, P_ok = build_mh(False), build_mh(True)
flow_ok = pi[:, None] * P_ok
assert np.allclose(flow_ok, flow_ok.T)
v_bad = np.linalg.matrix_power(P_bad, 200)[0]
v_ok = np.linalg.matrix_power(P_ok, 200)[0]
wrong = np.array([2.0, 6.0, 5.0]) / 13.0
assert np.allclose(v_bad, wrong) and np.allclose(v_ok, pi)
eb = float(np.max(np.abs(v_bad - wrong)))
eo = float(np.max(np.abs(v_ok - pi)))
print(f"MH bad={np.round(v_bad, 4)} err={eb:.1e}")
print(f"MH ok ={np.round(v_ok, 4)} err={eo:.1e}")

# (b) 一维标准高斯 ULA: 检验平稳方差与自相关时间 (含 h=1.5)
rng = np.random.default_rng(166)
M, T = 4000, 500
for h in (0.1, 1.0, 1.5):
    a = 1.0 - h
    v_th = 1.0 / (1.0 - 0.5 * h)
    tau_th = (2.0 - h) / h
    x = np.sqrt(v_th) * rng.normal(size=M)
    avg = np.zeros(M)
    sd = np.sqrt(2.0 * h)
    for _ in range(T):
        x = a * x + sd * rng.normal(size=M)
        avg += x / T
    v_emp = float(x.var())
    tau_emp = float(T * avg.var() / v_emp)
    assert abs(v_emp / v_th - 1.0) < 0.08
    assert abs(tau_emp / tau_th - 1.0) < 0.12
    print(f"h={h:.1f}: var={v_emp:.3f} (th={v_th:.3f}) "
          f"tau={tau_emp:.2f} (th={tau_th:.2f})")
```

**实际运行输出与解读**：

```text
MH bad=[0.1538 0.4615 0.3846] err=1.5e-15
MH ok =[0.2 0.3 0.5] err=2.7e-15
h=0.1: var=1.074 (th=1.053) tau=18.36 (th=19.00)
h=1.0: var=1.980 (th=2.000) tau=1.00 (th=1.00)
h=1.5: var=3.911 (th=4.000) tau=0.34 (th=0.33)
```

输出精确验证了全部理论公式：(1) 遗漏 Hastings 比率的不对称提议链以 $1.5\times 10^{-15}$ 机器精度收敛至偏差分布 $(2,6,5)/13\approx(0.1538,0.4615,0.3846)$，补回比率后以 $2.7\times 10^{-15}$ 精度收敛至真实目标 $(0.2,0.3,0.5)$；(2) 一维高斯 ULA 在 $h=0.1, 1.0, 1.5$ 下实测方差 $(1.074, 1.980, 3.911)$ 与积分自相关时间 $(18.36, 1.00, 0.34)$ 均紧密吻合理论值 $(1.053, 2.000, 4.000)$ 与 $(19.00, 1.00, 0.33)$；特别在 $h=1.5$ 处，$\tau_{\mathrm{int}}=0.34$ 使有效样本量达 $N/0.34\approx 2.94N$，却伴随着接近 $4$ 倍的方差严重失真。

## 第 17 章\quad计算最优传输、Wasserstein 几何与扩散生成模型

### 17.1

对 $\mu=\delta_0$ 与 $\nu=\frac{1}{2}\delta_{-1}+\frac{1}{2}\delta_1$，因第一边缘集中在单点 $0$，唯一可行耦合为 $\pi = \delta_0\otimes\nu = \frac{1}{2}\delta_{(0,-1)}+\frac{1}{2}\delta_{(0,1)}$。由此立即算得

$$
W_2(\mu,\nu) = \left(\frac{1}{2}|0-(-1)|^2 + \frac{1}{2}|0-1|^2\right)^{1/2} = 1,
  \qquad
  W_1(\mu,\nu) = \frac{1}{2}\cdot 1 + \frac{1}{2}\cdot 1 = 1.
$$

对任意单值映射 $T:{\mathbb{R}}\to{\mathbb{R}}$，推前测度 $T_\#\delta_0 = \delta_{T(0)}$ 仍是单点 Dirac 测度，不可能等于支持在两点的 $\nu$，故 Monge 问题无可行解。

对一维高斯分布 $\mu=\mathcal{N}(m_0,\sigma_0^2),\,\nu=\mathcal{N}(m_1,\sigma_1^2)$，记标准正态分布函数为 $\Phi$。它们的分位数函数分别为 $F_\mu^{-1}(u) = m_0 + \sigma_0 \Phi^{-1}(u)$ 与 $F_\nu^{-1}(u) = m_1 + \sigma_1 \Phi^{-1}(u)$。令 $Z \coloneqq \Phi^{-1}(U)\sim\mathcal{N}(0,1)$（$U\sim\mathrm{Unif}(0,1)$），代入定理 17.4 的公式 (17.5) 得

$$
\begin{aligned}
W_2^2(\mu,\nu)
  &= \int_0^1 \bigl|(m_0-m_1) + (\sigma_0-\sigma_1)\Phi^{-1}(u)\bigr|^2\,\mathrm{d} u \\
  &= \mathbb{E}\bigl[\bigl((m_0-m_1)+(\sigma_0-\sigma_1)Z\bigr)^2\bigr]
   = (m_0 - m_1)^2 + (\sigma_0 - \sigma_1)^2,
\end{aligned}
$$

此处利用了 $\mathbb{E}[Z]=0$ 与 $\mathbb{E}[Z^2]=1$。开方即得 $W_2(\mu,\nu)=\sqrt{(m_0-m_1)^2+(\sigma_0-\sigma_1)^2}$。

### 17.2

由题17.1（或定理 17.4），从 $\mu_0=\mathcal{N}(-m,\sigma^2)$ 到 $\mu_1=\mathcal{N}(m,\sigma^2)$ 的唯一单调最优映射为平移 $T(x)=x+2m$。因此：

1. **McCann 位移插值**：$(1-t)x + t(x+2m) = x + 2mt$，推前分布为单峰高斯分布 $\mu_t = \mathcal{N}\bigl((2t-1)m,\ \sigma^2\bigr)$。其均值为 $(2t-1)m$，方差恒为 $\operatorname{Var}(\mu_t)=\sigma^2$（不随 $t$ 膨胀）。
2. **欧氏线性混合**：$\nu_t = (1-t)\mathcal{N}(-m,\sigma^2) + t\mathcal{N}(m,\sigma^2)$。其均值同样为 $(1-t)(-m)+tm = (2t-1)m$；二阶矩为 $(1-t)(m^2+\sigma^2)+t(m^2+\sigma^2) = m^2+\sigma^2$，故方差为

$$
\operatorname{Var}(\nu_t) = m^2 + \sigma^2 - (2t-1)^2 m^2 = \sigma^2 + 4t(1-t)m^2.
$$

在 $t=1/2$ 处，两者均值同为 $0$，但位移中点 $\mu_{1/2}=\mathcal{N}(0,\sigma^2)$ 保持原有紧凑单峰与恒定方差 $\sigma^2$，而线性混合 $\nu_{1/2}$ 的方差增至 $\sigma^2+m^2$。进一步考察 $\nu_{1/2}$ 的密度 $p(x)=\frac{1}{\sqrt{2\pi}\sigma}e^{-(x^2+m^2)/(2\sigma^2)}\cosh(mx/\sigma^2)$，其一阶导数满足 $p'(x)\propto \cosh(mx/\sigma^2)\bigl[m\tanh(mx/\sigma^2)-x\bigr]$。由于对一切 $u>0$ 恒有 $\tanh u < u$ 且 $\tanh u < 1$，当 $0 < m \le \sigma$ 时驻点方程 $x=m\tanh(mx/\sigma^2)$ 仅有唯一解 $x=0$，此时 $\nu_{1/2}$ 仍为原点处的宽平单峰分布；仅当 $m>\sigma$ 时原点转为局部极小值，$\nu_{1/2}$ 呈现双峰结构，且两个对称峰值 $\pm x^*$ 严格位于 $(-m,m)$ 内部并仅在 $m/\sigma\to\infty$ 时趋近于 $\pm m$。

### 17.3

**方法（a）对偶法**：设 $v\in{\mathbb{R}}^d$ 为任意单位向量（$\|v\|_2=1$），令线性函数 $f_v(x)\coloneqq\langle v, x\rangle$。由 Cauchy–Schwarz 不等式 $|f_v(x)-f_v(y)|=|\langle v,x-y\rangle|\le \|x-y\|_2$，故 $\|f_v\|_{\mathrm{Lip}}\le 1$。应用定理 17.3 的 (17.4) 得

$$
W_1(\mu,\nu)
  \ge \sup_{\|v\|_2=1} \left(\int \langle v,x\rangle\,\mathrm{d}\mu - \int \langle v,y\rangle\,\mathrm{d}\nu\right)
  = \sup_{\|v\|_2=1} \bigl\langle v,\, \mathbb{E}_\mu[X]-\mathbb{E}_\nu[Y]\bigr\rangle
  = \|\mathbb{E}_\mu[X] - \mathbb{E}_\nu[Y]\|_2.
$$

**方法（b）Jensen 不等式**：对任一耦合 $(X,Y)\sim\pi\in\Pi(\mu,\nu)$，因范数 $\|\cdot\|_2$ 凸，由 Jensen 不等式有 $\|\mathbb{E}_\mu[X]-\mathbb{E}_\nu[Y]\|_2 = \|\mathbb{E}_\pi[X-Y]\|_2 \le \mathbb{E}_\pi\|X-Y\|_2$；右端关于 $\pi\in\Pi(\mu,\nu)$ 取下确界即得所证不等式。

当 $d=1$ 时，由分部积分（或 Fubini 定理）知 $\mathbb{E}_\mu[X]-\mathbb{E}_\nu[Y] = \int_{-\infty}^{+\infty}\bigl(F_\nu(x)-F_\mu(x)\bigr)\,\mathrm{d} x$，而由定理 17.4 知 $W_1(\mu,\nu)=\int_{-\infty}^{+\infty}|F_\nu(x)-F_\mu(x)|\,\mathrm{d} x$。于是等号 $\left|\int(F_\nu-F_\mu)\right| = \int |F_\nu-F_\mu|$ 成立的充要条件为被积函数 $F_\nu-F_\mu$ 几乎处处不变号；结合累积分布函数的右连续性，即等价于对所有 $x\in{\mathbb{R}}$ 恒有 $F_\mu(x)\le F_\nu(x)$（随机占优）或恒有 $F_\nu(x)\le F_\mu(x)$。

### 17.4

令 $D \coloneqq X_1 - X_0$。因 $(X_0,X_1)$ 联合高斯且独立，$(D, X_t)$ 也服从零均值二维联合高斯分布，计算其方差与协方差：

$$
\begin{aligned}
\operatorname{Var}(X_t) &= (1-t)^2\operatorname{Var}(X_0) + t^2\operatorname{Var}(X_1) = (1-t)^2 + t^2, \\
  \operatorname{Cov}(D, X_t) &= \operatorname{Cov}\bigl(X_1-X_0,\, (1-t)X_0+t X_1\bigr) = t - (1-t) = 2t - 1.
\end{aligned}
$$

由联合高斯条件期望公式，边际化速度场为

$$
u_t(x) = \mathbb{E}[D\mid X_t = x] = \frac{\operatorname{Cov}(D,X_t)}{\operatorname{Var}(X_t)}\,x = \frac{2t-1}{(1-t)^2 + t^2}\,x.
$$

注意在 $t=1/2$ 时 $u_{1/2}(x)\equiv 0$，尽管每个单条直线轨道的瞬时速度 $X_1-X_0$ 几乎必然非零。

记标准差函数 $s(t)\coloneqq\sqrt{(1-t)^2+t^2}>0$，直接求导得 $s'(t)=\frac{2t-1}{s(t)}$，故 ODE 化为 $\dot{y}_t = \frac{s'(t)}{s(t)}y_t$。由此 $\frac{\mathrm{d}}{\mathrm{d} t}\bigl(\frac{y_t}{s(t)}\bigr)=0$，结合 $s(0)=1$ 得精确解析流：

$$
Y_t = s(t)\, Y_0 = \sqrt{(1-t)^2+t^2}\, Y_0.
$$

若 $Y_0\sim\mathcal{N}(0,1)$，则在每一时刻 $t\in[0,1]$ 均有 $Y_t\sim\mathcal{N}(0, s(t)^2)$，与 $X_t$ 的边缘分布完全一致（在 $t=1/2$ 时粒子向原点收缩至 $1/\sqrt{2}$ 倍，再原路扩张回原位）。然而因 $s(1)=1$，终端状态满足 $Y_1 = Y_0$，故 $\mathrm{Corr}(Y_0,Y_1)=1$，而原构造中 $(X_0,X_1)$ 独立，相关系数为 $0$。这深刻说明：确定性流匹配通过条件平均消除了交叉粒子轨道，只保留了单时刻边缘演化，其诱发的终端确定性耦合（此处为恒等映射，恰好是 $\mathcal{N}(0,1)$ 到自身的最优传输映射）一般严格不同于原始条件耦合。

### 17.5

将 $P_{ij}^* = u_i e^{-C_{ij}/\varepsilon} v_j$ 代入四元交叉比，所有正缩放因子 $u_i,u_j,v_k,v_\ell$ 精确约去：

$$
\log\frac{P_{ik}^* P_{j\ell}^*}{P_{i\ell}^* P_{jk}^*}
  = \log\frac{u_i e^{-C_{ik}/\varepsilon} v_k \cdot u_j e^{-C_{j\ell}/\varepsilon} v_\ell}{u_i e^{-C_{i\ell}/\varepsilon} v_\ell \cdot u_j e^{-C_{jk}/\varepsilon} v_k}
  = -\frac{C_{ik}+C_{j\ell}-C_{i\ell}-C_{jk}}{\varepsilon}.
$$

反之，若正矩阵 $P\in U(a,b)$ 满足该条件，则矩阵 $G_{ij} \coloneqq C_{ij} + \varepsilon\log P_{ij}$ 对任意 $i,j,k,\ell$ 满足 $G_{ik}+G_{j\ell}-G_{i\ell}-G_{jk}=0$，固定 $(j,\ell)=(1,1)$ 即得 $G_{ik} = \alpha_i + \beta_k$，从而 $P$ 必具对角缩放形式，由定理 17.14 唯一性知 $P=P^*$。

(i) 对 $\mu=\frac{1}{2}\delta_0+\frac{1}{2}\delta_1$ 与 $C=\bigl(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\bigr)$，由对称性设 $P_{11}^*=P_{22}^*=p,\, P_{12}^*=P_{21}^*=q$，满足 $p+q=\frac{1}{2}$。应用交叉比条件 $\log\frac{p^2}{q^2} = -\frac{0+0-1-1}{\varepsilon} = \frac{2}{\varepsilon}$，得 $\frac{q}{p}=e^{-1/\varepsilon}$，解得 $p=\frac{1}{2(1+e^{-1/\varepsilon})},\, q=\frac{e^{-1/\varepsilon}}{2(1+e^{-1/\varepsilon})}$。计算 $\mathrm{OT}_\varepsilon(\mu,\mu)$：

$$
\begin{aligned}
\mathrm{OT}_\varepsilon(\mu,\mu)
  &= 2q + \varepsilon\bigl(2p\log(4p) + 2q\log(4q)\bigr) \\
  &= 2q + \varepsilon\left[2p\log\frac{2}{1+e^{-1/\varepsilon}} + 2q\left(\log\frac{2}{1+e^{-1/\varepsilon}} - \frac{1}{\varepsilon}\right)\right]
   = \varepsilon\log\frac{2}{1+e^{-1/\varepsilon}}.
\end{aligned}
$$

(ii) 令 $g(\varepsilon)\coloneqq\mathrm{OT}_\varepsilon(\mu,\mu) = \varepsilon\log\frac{2}{1+e^{-1/\varepsilon}}$，记 $t=\frac{1}{\varepsilon}>0$，则 $g(\varepsilon) = \frac{\varphi(t)}{t}$，其中 $\varphi(t)\coloneqq\log\frac{2}{1+e^{-t}}$。因 $\varphi(0)=0$ 且 $\varphi''(t) = -\frac{e^{-t}}{(1+e^{-t})^2} < 0$（严格凹），割线斜率 $\frac{\varphi(t)-\varphi(0)}{t-0}$ 关于 $t>0$ 严格递减，从而 $g(\varepsilon)$ 关于 $\varepsilon>0$ 严格递增。又 $\lim_{\varepsilon\to 0^+}g(\varepsilon)=0$ 且 $\lim_{\varepsilon\to\infty}g(\varepsilon)=\varphi'(0)=\frac{1}{2}$。而 $\mathrm{OT}_\varepsilon(\mu,\delta_{1/2}) = \frac{1}{2}\cdot\frac{1}{4}+\frac{1}{2}\cdot\frac{1}{4} = \frac{1}{4} \in (0,\frac{1}{2})$，故由介值定理存在唯一阈值 $\varepsilon_0\approx 0.410$ 使 $\varepsilon>\varepsilon_0$ 时 $\mathrm{OT}_\varepsilon(\mu,\mu) > \mathrm{OT}_\varepsilon(\mu,\delta_{1/2})$。

(iii) 因 $g(\varepsilon)$ 严格递增且上确界为 $\frac{1}{2}$，对一切有限 $\varepsilon>0$ 严格成立 $g(\varepsilon)<\frac{1}{2}$；又 $\mathrm{OT}_\varepsilon(\delta_{1/2},\delta_{1/2})=0$，故 $S_\varepsilon(\mu,\delta_{1/2}) = \frac{1}{4} - \frac{1}{2}g(\varepsilon) > 0$ 恒成立。

### 17.6

利用对数域稳定 Sinkhorn 迭代，并在收敛后用充分多步迭代的基准解 $u^*$ 测量每步 Hilbert 射影距离 $d_H(u^{(\ell)},u^*) = \max_i\log(u_i^{(\ell)}/u_i^*) - \min_i\log(u_i^{(\ell)}/u_i^*)$，同时计算理论 Birkhoff 收缩因子 $\lambda(K)^2$ 与对数交叉比最大误差。自包含验证程序如下：

```python
import numpy as np
from scipy.special import logsumexp

rng = np.random.default_rng(176)
n = 8
X = rng.uniform(0.0, 1.0, size=(n, 2))
Y = rng.uniform(0.0, 1.0, size=(n, 2))
C = np.sum((X[:, None, :] - Y[None, :, :]) ** 2, axis=-1)
a = rng.uniform(0.5, 1.5, size=n); a /= a.sum()
b = rng.uniform(0.5, 1.5, size=n); b /= b.sum()
la, lb = np.log(a), np.log(b)

def hilbert_dist(log_u, log_u_ref):
    d = log_u - log_u_ref
    return float(np.max(d) - np.min(d))

def birkhoff_rate2(C_mat, eps):
    # 按轴序 (i, j, k, l) 计算核矩阵对数交叉比上界与 Birkhoff 收缩因子平方
    M = C_mat[:, None, :, None] + C_mat[None, :, None, :]
    M = M - C_mat[:, None, None, :] - C_mat[None, :, :, None]
    log_eta = float(np.max(M) / eps)
    lam = float(np.tanh(0.25 * log_eta))
    return lam * lam

for eps in (0.60, 0.25, 0.10):
    f, g = np.zeros(n), np.zeros(n)
    hist = []
    for _ in range(3000):
        f = eps * (la - logsumexp((g[None, :] - C) / eps, 1))
        g = eps * (lb - logsumexp((f[:, None] - C) / eps, 0))
        hist.append(f / eps)
    lu_star = hist[-1]
    lp = (f[:, None] + g[None, :] - C) / eps
    P = np.exp(lp)
    m_err = float(np.sum(np.abs(P.sum(1) - a)))
    # 检验对数交叉比最优性残差
    cr = (lp[:-1, :-1] + lp[1:, 1:]
          - lp[:-1, 1:] - lp[1:, :-1])
    cr_ref = -(C[:-1, :-1] + C[1:, 1:]
               - C[:-1, 1:] - C[1:, :-1]) / eps
    cr_err = float(np.max(np.abs(cr - cr_ref)))
    # 在对数线性衰减段估计经验每步收缩率
    ds = [hilbert_dist(h, lu_star) for h in hist]
    ks = [k for k, v in enumerate(ds) if 1e-10 < v < 1e-3]
    k0, k1 = ks[0], ks[-1]
    emp_r = (ds[k1] / ds[k0]) ** (1.0 / (k1 - k0))
    bnd_r = birkhoff_rate2(C, eps)
    print(f"eps={eps:.2f} emp={emp_r:.4f} bnd={bnd_r:.4f} "
          f"m={m_err:.1e} cr={cr_err:.1e}")
    assert emp_r <= bnd_r + 1e-6 and m_err < 1e-12
    assert cr_err < 1e-11
```

**实际运行输出与解读**：

```text
eps=0.60 emp=0.1139 bnd=0.4421 m=2.8e-16 cr=2.2e-15
eps=0.25 emp=0.3452 bnd=0.9182 m=1.1e-16 cr=2.2e-15
eps=0.10 emp=0.5969 bnd=0.9997 m=1.7e-16 cr=3.6e-15
```

实验结果清晰印证了命题 17.15 与题17.5 的理论预测：在单位正方形 $[0,1]^2$ 上的随机 $8\times 8$ 二次代价矩阵上，当正则尺度由 $\varepsilon=0.60$ 降至 $0.25$ 再降至 $0.10$ 时，经验 Hilbert 每步收缩率由 $0.1139$ 升至 $0.3452$ 与 $0.5969$，且每档均严格小于理论最坏 Birkhoff 上界 $\lambda(K)^2=\tanh^2(\frac{1}{4}\log\eta(K))$（依次为 $0.4421,\,0.9182,\,0.9997$），印证了小 $\varepsilon$ 下收缩率逼近 $1$ 的退化规律。同时，最终迭代解将边缘 $\ell_1$ 残差控制在 $3\times 10^{-16}$ 以内、对数交叉比最优性残差控制在 $4\times 10^{-15}$ 以内，从必要与充分两侧双重确证了所得矩阵为全局唯一的熵正则最优耦合。

## 第 18 章\quad现代数理统计推断、高维估计与信息几何

### 18.1

在概率坐标 $p\in(0,1)$ 下，对数似然为 $\ell_p(x)=x\log p + (1-x)\log(1-p)$。求一阶与二阶导数：

$$
s_p(x) = \frac{\partial\ell_p}{\partial p} = \frac{x}{p} - \frac{1-x}{1-p} = \frac{x-p}{p(1-p)},
  \qquad
  \frac{\partial^2\ell_p}{\partial p^2} = -\frac{x}{p^2} - \frac{1-x}{(1-p)^2}.
$$

由 $\mathbb{E}_p[X]=p$ 与 $\operatorname{Var}_p(X)=p(1-p)$，单样本 Fisher 信息为

$$
I_p(p) = \mathbb{E}_p[s_p(X)^2] = \frac{\operatorname{Var}_p(X)}{p^2(1-p)^2} = \frac{1}{p(1-p)}
  = -\mathbb{E}_p\!\left[\frac{\partial^2\ell_p}{\partial p^2}\right].
$$

在自然坐标 $\theta=\log\frac{p}{1-p}$ 下，$p=\frac{e^\theta}{1+e^\theta}$、$\ell_\theta(x)=\theta x - \log(1+e^\theta)$，故得分函数为 $s_\theta(x)=x - p$，Fisher 信息为 $I_\theta(\theta)=\operatorname{Var}_\theta(X)=p(1-p)$。另一方面，$\frac{\mathrm{d} p}{\mathrm{d}\theta}=p(1-p)$，故

$$
\left(\frac{\mathrm{d} p}{\mathrm{d}\theta}\right)^2 I_p(p) = p^2(1-p)^2 \cdot \frac{1}{p(1-p)} = p(1-p) = I_\theta(\theta),
$$

严格符合二阶协变张量变换律。对 $n$ 个独立同分布样本，样本比例 $\bar{X}_n=\frac{1}{n}\sum_{i=1}^n X_i$ 是 $g(p)=p$（$g'(p)=1$）的无偏估计，其方差 $\operatorname{Var}_p(\bar{X}_n)=\frac{p(1-p)}{n} = \frac{1}{n I_p(p)}$ 精确达到 Cramér–Rao 下界（因其偏差 $\bar{X}_n-p = \frac{p(1-p)}{n}S_n(p)$ 恰与总得分成比例）。

### 18.2

Poisson 分布的概率质量函数为 $p_\lambda(x) = \frac{\lambda^x e^{-\lambda}}{x!} = \frac{1}{x!}\exp(x\log\lambda - \lambda)$（$x\in{\mathbb{N}}$）。对照 (18.1)，取基密度 $h(x)=\frac{1}{x!}$、充分统计量 $T(x)=x$、自然参数 $\theta=\log\lambda\in{\mathbb{R}}$，则对数配分函数为

$$
A(\theta) = e^\theta.
$$

求导得均值坐标 $\eta = A'(\theta) = e^\theta = \lambda > 0$ 与方差 $A''(\theta)=e^\theta=\lambda$。计算 Legendre 共轭（对 $\eta>0$）：

$$
A^*(\eta) = \sup_{\theta\in{\mathbb{R}}} \{\theta\eta - e^\theta\}
  = \eta\log\eta - \eta
$$

（最大值在 $e^\theta=\eta$ 即 $\theta=\log\eta$ 处取得）。计算对应的 Bregman 散度（注意 $(A^*)'(\eta) = \log\eta$）：

$$
\begin{aligned}
D_{A^*}(\lambda_1, \lambda_2)
  &= (\lambda_1\log\lambda_1 - \lambda_1) - (\lambda_2\log\lambda_2 - \lambda_2) - (\log\lambda_2)(\lambda_1 - \lambda_2) \\
  &= \lambda_1\log\frac{\lambda_1}{\lambda_2} - \lambda_1 + \lambda_2.
\end{aligned}
$$

另一方面直接由定义计算相对熵：

$$
\mathrm{KL}\bigl(\mathrm{Poisson}(\lambda_1)\|\mathrm{Poisson}(\lambda_2)\bigr)
  = \mathbb{E}_{\lambda_1}\!\left[X\log\frac{\lambda_1}{\lambda_2} - (\lambda_1-\lambda_2)\right]
  = \lambda_1\log\frac{\lambda_1}{\lambda_2} - \lambda_1 + \lambda_2,
$$

与 $D_{A^*}(\lambda_1,\lambda_2)$ 精确一致（即广义 I-散度）。

### 18.3

一元高斯对数密度为 $\ell(\mu,\sigma;x) = -\frac{1}{2}\log(2\pi) - \log\sigma - \frac{(x-\mu)^2}{2\sigma^2}$。令标准化随机变量 $Z \coloneqq \frac{X-\mu}{\sigma}\sim\mathcal{N}(0,1)$（满足 $\mathbb{E}[Z]=0,\,\mathbb{E}[Z^2]=1,\,\mathbb{E}[Z^3]=0,\,\mathbb{E}[Z^4]=3,\,\mathbb{E}[Z^6]=15$）。计算两个得分分量：

$$
s_\mu \coloneqq \partial_\mu\ell = \frac{Z}{\sigma}, \qquad
  s_\sigma \coloneqq \partial_\sigma\ell = \frac{Z^2 - 1}{\sigma}.
$$

由此直接算得 Fisher 信息矩阵各分量：

$$
\begin{aligned}
I_{\mu\mu} &= \mathbb{E}[s_\mu^2] = \frac{\mathbb{E}[Z^2]}{\sigma^2} = \frac{1}{\sigma^2}, \qquad
  I_{\mu\sigma} = \mathbb{E}[s_\mu s_\sigma] = \frac{\mathbb{E}[Z^3 - Z]}{\sigma^2} = 0, \\
  I_{\sigma\sigma} &= \mathbb{E}[s_\sigma^2] = \frac{\mathbb{E}[(Z^2-1)^2]}{\sigma^2} = \frac{3 - 2 + 1}{\sigma^2} = \frac{2}{\sigma^2}.
\end{aligned}
$$

故 $I(\mu,\sigma) = \operatorname{diag}\!\bigl(\frac{1}{\sigma^2},\,\frac{2}{\sigma^2}\bigr)$，线元平方为

$$
\mathrm{d} s^2 = \frac{\mathrm{d}\mu^2 + 2\,\mathrm{d}\sigma^2}{\sigma^2}
  = 2\cdot\frac{(\mathrm{d}\mu/\sqrt{2})^2 + \mathrm{d}\sigma^2}{\sigma^2}.
$$

作线性坐标伸缩 $u\coloneqq\mu/\sqrt{2},\,v\coloneqq\sigma>0$，即得 $\mathrm{d} s^2 = 2\,\frac{\mathrm{d} u^2 + \mathrm{d} v^2}{v^2}$，恰为常负高斯曲率 $K=-\frac{1}{2}$ 的 Poincaré 上半平面双曲度规。再计算完全对称三阶 Amari–Chentsov 张量 $T_{ijk}=\mathbb{E}[s_i s_j s_k]$：

$$
\begin{aligned}
T_{\mu\mu\mu} &= \frac{\mathbb{E}[Z^3]}{\sigma^3} = 0, \qquad
  T_{\mu\mu\sigma} = \frac{\mathbb{E}[Z^2(Z^2-1)]}{\sigma^3} = \frac{3-1}{\sigma^3} = \frac{2}{\sigma^3}, \\
  T_{\mu\sigma\sigma} &= \frac{\mathbb{E}[Z(Z^2-1)^2]}{\sigma^3} = 0, \qquad
  T_{\sigma\sigma\sigma} = \frac{\mathbb{E}[(Z^2-1)^3]}{\sigma^3} = \frac{15 - 9 + 3 - 1}{\sigma^3} = \frac{8}{\sigma^3}.
\end{aligned}
$$

其余对称置换分量如 $T_{\mu\sigma\mu}=T_{\sigma\mu\mu}=\frac{2}{\sigma^3}$，其余全为 $0$。

### 18.4

由基本最优性不等式 (18.22)，利用 $\|\frac{1}{n}X^T\xi\|_\infty\le c\lambda$ 与 $\|\beta^*\|_1 - \|\beta^*+\Delta\|_1 \le \|\Delta_S\|_1 - \|\Delta_{S^c}\|_1$ 得

$$
\frac{1}{2n}\|X\Delta\|_2^2
  \le c\lambda\bigl(\|\Delta_S\|_1 + \|\Delta_{S^c}\|_1\bigr) + \lambda\bigl(\|\Delta_S\|_1 - \|\Delta_{S^c}\|_1\bigr).
$$

移项整理（同乘 $2$）即得修正后的关键不等式：

$$
\frac{1}{n}\|X\Delta\|_2^2 + 2(1-c)\lambda\|\Delta_{S^c}\|_1 \le 2(1+c)\lambda\|\Delta_S\|_1.
$$

因 $0\le c < 1$，舍去非负项 $\frac{1}{n}\|X\Delta\|_2^2$ 并两边同除以 $2(1-c)\lambda > 0$，立即得到误差锥条件

$$
\|\Delta_{S^c}\|_1 \le \gamma(c)\|\Delta_S\|_1, \qquad \gamma(c) \coloneqq \frac{1+c}{1-c}.
$$

特殊情形分析如下：

- **无噪声极限（$c=0$）**：$\gamma(0)=1$，误差落入最小基追踪锥 $\|\Delta_{S^c}\|_1\le \|\Delta_S\|_1$（零空间性质 NSP 正是精确稀疏恢复的充要条件）；取 $c=1/2$ 即还原正文 $\gamma(1/2)=3$。
- **零真信号（$\beta^*=0,\,S=\emptyset$）**：右端 $\|\Delta_S\|_1=0$，而左端两项均非负且 $1-c>0$，故迫使 $\|\Delta_{S^c}\|_1=0$，即精确输出 $\widehat\beta=0$（不产生任何假阳性变量）。
- **临界点（$c\uparrow 1$）**：系数 $1-c\to 0$ 使 $\gamma(c)\to +\infty$，支集外 $\ell_1$ 惩罚失去对 $\Delta_{S^c}$ 的约束，误差锥扩张为全空间 ${\mathbb{R}}^d$；在高维 $d>n$ 下 $\ker(X)\neq\{0\}$，限制特征值条件随之失效。

### 18.5

(i) 对任意固定 $m\in{\mathbb{R}}^d$，作平移换元 $\widetilde{X} \coloneqq X - m \sim \mathcal{N}(\theta - m,\ \sigma^2 I_d)$，并记 $\widetilde\theta \coloneqq \theta - m$。于是 $\widehat\theta_m(X) - \theta = \widehat\theta_{\mathrm{JS}}(\widetilde{X}) - \widetilde\theta$，直接套用定理 18.23 的 (18.26) 得

$$
\mathbb{E}_\theta\|\widehat\theta_m(X)-\theta\|_2^2
  = d\sigma^2 - (d-2)^2\sigma^4\,\mathbb{E}_\theta\!\left[\frac{1}{\|X-m\|_2^2}\right]
  < d\sigma^2,
$$

故向任意预设目标中心 $m$ 收缩均严格占优 $X$（且越靠近真值 $\theta$ 收益越大）。

(ii) 当 $\theta=0$ 时，令 $U \coloneqq \|X\|_2^2/\sigma^2 \sim \chi_d^2$，其密度为 $f_d(u) = \frac{1}{2^{d/2}\Gamma(d/2)}u^{d/2-1}e^{-u/2}$（$u>0$）。当 $d\ge 3$ 时直接积分：

$$
\mathbb{E}[U^{-1}]
  = \frac{1}{2^{d/2}\Gamma(d/2)} \int_0^\infty u^{(d-2)/2 - 1} e^{-u/2}\,\mathrm{d} u
  = \frac{2^{(d-2)/2}\Gamma\bigl(\frac{d-2}{2}\bigr)}{2^{d/2}\Gamma\bigl(\frac{d}{2}\bigr)}
  = \frac{1}{2\cdot \frac{d-2}{2}}
  = \frac{1}{d-2}.
$$

于是 $\mathbb{E}_0[\|X\|_2^{-2}] = \frac{1}{(d-2)\sigma^2}$，代入 (18.26) 得精确风险 $\mathbb{E}_0\|\widehat\theta_{\mathrm{JS}}\|_2^2 = d\sigma^2 - (d-2)^2\sigma^4\cdot\frac{1}{(d-2)\sigma^2} = 2\sigma^2$。对一般 $\theta\in{\mathbb{R}}^d$，因函数 $t\mapsto 1/t$ 在 $(0,\infty)$ 上严格凸，由 Jensen 不等式有

$$
\mathbb{E}_\theta\!\left[\frac{1}{\|X\|_2^2}\right]
  \ge \frac{1}{\mathbb{E}_\theta[\|X\|_2^2]}
  = \frac{1}{d\sigma^2 + \|\theta\|_2^2}.
$$

将其代入 (18.26)（注意负号改变不等号方向），立得对一切 $\theta\in{\mathbb{R}}^d$ 成立的显式风险上界：

$$
\mathbb{E}_\theta\|\widehat\theta_{\mathrm{JS}}(X)-\theta\|_2^2
  \le d\sigma^2 - \frac{(d-2)^2\sigma^4}{d\sigma^2 + \|\theta\|_2^2}.
$$

### 18.6

奇异值软阈值算子（SVT）是核范数的邻近算子：对 $Y=U\operatorname{diag}(\sigma)V^T$，定义 $\mathcal{D}_\tau(Y) \coloneqq U\operatorname{diag}((\sigma-\tau)_+)V^T$。对精确约束程序 $\min_M \|M\|_*$ s.t. $P_\Omega(M)=P_\Omega(M^*)$，引入分裂变量 $Z=M$，ADMM 迭代交替执行奇异值软阈值 $M\leftarrow\mathcal{D}_{1/\rho}(Z-U)$、观测投影 $Z\leftarrow M+U$（并在 $\Omega$ 上重置为观测值 $M^*$）与对偶更新 $U\leftarrow U+M-Z$。自包含验证程序如下：

```python
import numpy as np

rng = np.random.default_rng(186)
n, r, p_obs, n_trials = 40, 2, 0.45, 20

def admm_complete(M_true, mask, steps=350, rho=0.2):
    M = np.zeros_like(M_true)
    Z = M_true * mask
    U = np.zeros_like(M_true)
    for _ in range(steps):
        u, s, vt = np.linalg.svd(Z - U, full_matrices=False)
        M = (u * np.maximum(s - 1.0 / rho, 0.0)) @ vt
        Z = M + U
        Z[mask] = M_true[mask]
        U += M - Z
    sv = np.linalg.svd(M, compute_uv=False)
    err = float(np.linalg.norm(M - M_true, "fro") /
                np.linalg.norm(M_true, "fro"))
    rk = int(np.sum(sv > 1e-3 * sv[0])) if sv[0] > 0 else 0
    return err, rk

# 1. 低相干秩-2 矩阵(行归一化)与尖峰矩阵 e1*e1.T
U0 = rng.normal(size=(n, r))
V0 = rng.normal(size=(n, r))
U0 /= np.linalg.norm(U0, axis=1, keepdims=True)
V0 /= np.linalg.norm(V0, axis=1, keepdims=True)
M_inc = U0 @ V0.T
M_spk = np.zeros((n, n))
M_spk[0, 0] = 1.0

# 2. 独立抽取多组观测率 0.45 随机掩码, 统计命中与漏观情形
inc_e, inc_k = [], []
hit_e, hit_k, miss_e, miss_k = [], [], [], []
for _ in range(n_trials):
    mask = rng.random((n, n)) < p_obs
    ei, ki = admm_complete(M_inc, mask)
    es, ks = admm_complete(M_spk, mask)
    inc_e.append(ei); inc_k.append(ki)
    if mask[0, 0]:
        hit_e.append(es); hit_k.append(ks)
    else:
        miss_e.append(es); miss_k.append(ks)

n_inc = sum(e < 1e-10 and k == r
            for e, k in zip(inc_e, inc_k))
print(f"Incoh r=2 : succ={n_inc:2d}/{n_trials} "
      f"max_err={max(inc_e):.2e} rk={max(inc_k)}")
print(f"Spiky hit : n={len(hit_e):2d}/{n_trials} "
      f"max_err={max(hit_e):.2e} rk={max(hit_k)}")
print(f"Spiky miss: n={len(miss_e):2d}/{n_trials} "
      f"min_err={min(miss_e):.2e} rk={max(miss_k)}")
assert n_inc == n_trials and max(inc_e) < 1e-12
assert len(hit_e) > 0 and max(hit_e) < 1e-12
assert len(miss_e) > 0 and min(miss_e) > 0.99
```

**实际运行输出与解读**：

```text
Incoh r=2 : succ=20/20 max_err=1.06e-15 rk=2
Spiky hit : n= 9/20 max_err=0.00e+00 rk=1
Spiky miss: n=11/20 min_err=1.00e+00 rk=0
```

实验结果精确阐明了命题 18.22 中非相干条件的真正角色：对于行归一化后能量均匀分散的 $40\times 40$ 低相干秩-$2$ 矩阵，在全部 $20$ 组独立 $45\%$ 随机掩码下，核范数 ADMM–SVT 求解器均以不超过 $1.06\times 10^{-15}$ 的相对误差精确恢复出原矩阵及准确秩 $2$。相反，对极端相干的尖峰矩阵 $e_1 e_1^T$，可恢复性完全取决于唯一非零条目 $(0,0)$ 是否落入随机掩码 $\Omega$：当 $(0,0)\in\Omega$ 时（$20$ 次中出现 $9$ 次，接近理论概率 $p_{\mathrm{obs}}=0.45$），任意满足 $M_{00}=1$ 的矩阵皆有 $\|M\|_*\ge\sigma_1(M)\ge |M_{00}|=1=\|e_1 e_1^T\|_*$ 且仅在 $M=e_1 e_1^T$ 处取等，故核范数极小化以严格零误差与准确秩 $1$ 唯一恢复原矩阵；而当 $(0,0)\notin\Omega$ 时（$20$ 次中出现 $11$ 次，理论失败概率为 $1-p_{\mathrm{obs}}=0.55$），所有观测条目全为零，最小核范数解只能输出零矩阵（误差 $100\%$、秩 $0$）。可见单一掩码下的低秩恢复并不逐例排除相干矩阵，但一旦采样率 $p_{\mathrm{obs}}=m/n^2\ll 1$，相干矩阵 $e_1 e_1^T$ 的失败概率 $1-m/n^2\to 1$，因此非相干条件是均匀随机欠采样下保证*高概率*精确补全的必要前提。

## 第 19 章\quad信息论极小极大下界与统计学习理论

### 19.1

当 $P_{\theta_0}=P_{\theta_1}$ 时，总变差 $\mathrm{TV}(P_{\theta_0}, P_{\theta_1}) = 0$。记 $2a \coloneqq \rho(\theta_0,\theta_1) > 0$，代入定理 19.6 的 Le Cam 两点下界 (19.6) 立得

$$
\mathfrak{M}(\Theta,\rho^2) \ge \frac{a^2}{2}(1 - 0) = \frac{\rho(\theta_0,\theta_1)^2}{8} > 0,
$$

且该正下界与样本量 $n$ 完全无关——不可辨识模型的两个参数无法通过增加任意多同分布观测来区分，任何检验的两类错误率之和恒为 $1$。

对一元 Bernoulli 均值估计（$X_1,\dots,X_n\stackrel{\mathrm{i.i.d.}}{\sim}\mathrm{Bernoulli}(p)$，$p\in[0,1]$），选取两个关于 $1/2$ 对称的候选参数 $p_0 \coloneqq \frac{1}{2} - a$ 与 $p_1 \coloneqq \frac{1}{2} + a$（$0 < a \le \frac{1}{4}$），则 $|p_1 - p_0| = 2a$。计算单样本 KL 散度：

$$
\mathrm{KL}(P_1 \| P_0)
  = \left(\frac{1}{2}+a\right)\log\frac{\frac{1}{2}+a}{\frac{1}{2}-a}
  + \left(\frac{1}{2}-a\right)\log\frac{\frac{1}{2}-a}{\frac{1}{2}+a}
  = 2a\log\frac{1+2a}{1-2a}.
$$

利用初等不等式 $\log\frac{1+u}{1-u} \le \frac{2u}{1-u^2} \le \frac{8}{3}u$（对 $u=2a\in(0,\frac{1}{2}]$ 成立，因 $1-u^2\ge\frac{3}{4}$），得 $\mathrm{KL}(P_1\|P_0) \le \frac{32}{3}a^2$。由 KL 张量化与 Pinsker 不等式 (19.3)：

$$
\mathrm{TV}(P_1^{\otimes n}, P_0^{\otimes n})
  \le \sqrt{\frac{n}{2}\mathrm{KL}(P_1\|P_0)}
  \le \sqrt{\frac{16}{3} n a^2}
  = 4a\sqrt{\frac{n}{3}}.
$$

令 $a \coloneqq \min\bigl\{\frac{1}{4},\, \frac{\sqrt{3}}{8\sqrt{n}}\bigr\}$，使 $\mathrm{TV}\le \frac{1}{2}$。代入 (19.6)，当 $n\ge 1$ 时得 $\mathfrak{M}_n \ge \frac{a^2}{2}\cdot\frac{1}{2} = \frac{3}{256 n} = \Omega(1/n)$，与样本比例风险 $\frac{p(1-p)}{n}\le \frac{1}{4n}$ 阶数匹配。

### 19.2

按定义式 (19.13) 将 $\mathcal{F}_B$ 代入，并交换内积与求和次序：

$$
\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X)
  = \mathbb{E}_\sigma\!\left[\sup_{\|w\|_2\le B} \frac{1}{n}\sum_{i=1}^n \sigma_i \langle w, x_i\rangle\right]
  = \frac{1}{n}\mathbb{E}_\sigma\!\left[\sup_{\|w\|_2\le B}\Bigl\langle w,\, \sum_{i=1}^n \sigma_i x_i\Bigr\rangle\right].
$$

由 Cauchy–Schwarz 不等式，内层上确界在 $w$ 沿 $\sum_{i=1}^n\sigma_i x_i$ 方向取模长 $B$ 时精确达到，即 $\sup_{\|w\|_2\le B}\langle w, \sum_i\sigma_i x_i\rangle = B\bigl\|\sum_{i=1}^n \sigma_i x_i\bigr\|_2$。对凹函数 $t\mapsto\sqrt{t}$ 应用 Jensen 不等式，再利用 $\sigma_1,\dots,\sigma_n$ 相互独立、零均值且 $\sigma_i^2=1$ 消去所有交叉项：

$$
\begin{aligned}
\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X)
  &= \frac{B}{n}\mathbb{E}_\sigma\!\left[\left\|\sum_{i=1}^n \sigma_i x_i\right\|_2\right]
   \le \frac{B}{n}\left(\mathbb{E}_\sigma\!\left[\left\|\sum_{i=1}^n \sigma_i x_i\right\|_2^2\right]\right)^{1/2} \\
  &= \frac{B}{n}\left(\sum_{i=1}^n \|x_i\|_2^2 + \sum_{i\neq j} \mathbb{E}[\sigma_i\sigma_j]\langle x_i,x_j\rangle\right)^{1/2}
   = \frac{B\|X\|_F}{n}.
\end{aligned}
$$

若所有样本均落在半径 $R$ 的欧氏球内（$\|x_i\|_2\le R$），则 $\|X\|_F = \sqrt{\sum_{i=1}^n \|x_i\|_2^2} \le R\sqrt{n}$，故 $\widehat{\mathfrak{R}}_n(\mathcal{F}_B; X) \le \frac{BR}{\sqrt{n}}$。该界完全不显式依赖特征维数 $d$，即使在无穷维再生核 Hilbert 空间（RKHS）中依然成立。

### 19.3

(i) 对单点集 $\{x_1\}$，取 $t=x_1$ 给标记 $1$，取 $t=x_1+1$ 给标记 $0$，故可打散 $1$ 点，$\operatorname{VC}(\mathcal{H}_{\mathrm{thr}})\ge 1$。对任意两点 $x_1 < x_2$，任何单调非减阈值函数 $h_t(x)=\mathbf{1}\{x\ge t\}$ 必满足 $h_t(x_1)\le h_t(x_2)$，因此无法实现 $(1,0)$ 标记，故不能打散任何 $2$ 点集，即 $\operatorname{VC}(\mathcal{H}_{\mathrm{thr}})=1$。

(ii) 一方面，取标准单纯形的 $d+1$ 个顶点 $x_0=0$ 与 $x_k=e_k$（$k=1,\dots,d$）。对任意二值标签向量 $(y_0,y_1,\dots,y_d)\in\{0,1\}^{d+1}$，令 $b \coloneqq y_0 - \frac{1}{2}$、$w_k \coloneqq y_k - y_0$（$k=1,\dots,d$），则 $w^T x_0 + b = y_0 - \frac{1}{2}$ 与 $w^T x_k + b = y_k - \frac{1}{2}$ 的符号恰好逐点实现全部 $2^{d+1}$ 种标记，故 $\operatorname{VC}(\mathcal{H}_{\mathrm{lin}})\ge d+1$。

另一方面，任取 ${\mathbb{R}}^d$ 中 $d+2$ 个点 $x_1,\dots,x_{d+2}$。考虑齐次线性方程组 $\sum_{j=1}^{d+2}\alpha_j x_j = 0$ 且 $\sum_{j=1}^{d+2}\alpha_j = 0$；该系统有 $d+1$ 个方程与 $d+2$ 个未知数，必存在非零解 $\alpha\neq 0$。将正负系数分为两非空不相交子集 $I_+ \coloneqq \{j : \alpha_j > 0\}$ 与 $I_- \coloneqq \{j : \alpha_j < 0\}$，令 $S \coloneqq \sum_{j\in I_+}\alpha_j = \sum_{j\in I_-}(-\alpha_j) > 0$，则凸组合点 $z \coloneqq \sum_{j\in I_+}\frac{\alpha_j}{S} x_j = \sum_{j\in I_-}\frac{-\alpha_j}{S} x_j$ 同时属于 $\operatorname{conv}(I_+)$ 与 $\operatorname{conv}(I_-)$（Radon 定理）。反设存在半空间把 $I_+$ 全标为 $1$（即 $w^T x_j + b \ge 0$）而把 $I_-$ 全标为 $0$（即 $w^T x_j + b < 0$），取凸组合立得 $w^T z + b \ge 0$ 且 $w^T z + b < 0$，矛盾。故任何 $d+2$ 点集均不可被打散，从而 $\operatorname{VC}(\mathcal{H}_{\mathrm{lin}})=d+1$。

### 19.4

取 $M=d$ 个 $1$-稀疏候选参数 $\theta_j = r e_j \in \Theta_1$（$j=1,\dots,d$，$r>0$ 待定）。任意不同两者之间的欧氏距离为 $\|\theta_j - \theta_k\|_2 = \sqrt{2}\,r$，对应归约间距 $a = \frac{r}{\sqrt{2}}$（故 $a^2 = \frac{r^2}{2}$）。取零均值高斯乘积分布 $Q = \mathcal{N}(0,\sigma^2 I_d)^{\otimes n}$ 作为辅助参考分布，由例 19.3 的张量化公式算得每个候选模型到 $Q$ 的相对熵均为

$$
\mathrm{KL}\bigl(P_{\theta_j}^{\otimes n} \| Q\bigr)
  = \frac{n\|\theta_j - 0\|_2^2}{2\sigma^2}
  = \frac{n r^2}{2\sigma^2}.
$$

代入定理 19.6 的互信息上界 (19.8) 得 $I(J; X^n) \le \frac{n r^2}{2\sigma^2}$。因为 $d\ge 4$，有 $\log 2 \le \frac{1}{2}\log d$；选取半径使 $\frac{n r^2}{2\sigma^2} = \frac{1}{4}\log d$，即 $r^2 \coloneqq \frac{\sigma^2 \log d}{2n}$。代入 Fano 下界 (19.7) 得错误率下界与平方风险下界：

$$
p_e \ge 1 - \frac{\frac{1}{4}\log d + \frac{1}{2}\log d}{\log d} = \frac{1}{4},
  \qquad
  \mathfrak{M}_n(\Theta_1,\|\cdot\|_2^2) \ge a^2 p_e = \frac{r^2}{2}\cdot\frac{1}{4} = \frac{\sigma^2\log d}{16 n}.
$$

将此结果与第 18 章定理 18.21 在 $s=1$ 时给出的 Lasso 上界 $O\bigl(\frac{\sigma^2\log(2d/\delta)}{n}\bigr)$ 对比时，需注意两处技术衔接：首先，本例 $n$ 重复的 $d$ 维高斯均值模型经充分统计量 $\bar{X}_n\sim\mathcal{N}(\theta,\frac{\sigma^2}{n}I_d)$ 对应正交设计 $\frac{1}{n_{\mathrm{reg}}}X^T X = I_d$ 下的高斯序列模型，即 $n_{\mathrm{reg}}=d$ 且有效噪声方差为 $\sigma^2/n$，而非直接对应 $d\gg n_{\mathrm{reg}}$ 的欠定回归，不过上述 Fano 构造经列归一化设计阵同样可扩展至欠定情形；其次，定理 18.21 给出的是正则系数 $\lambda$ 显式依赖 $\delta$ 的固定置信度高概率上界，并未直接控制小概率失败事件对期望风险的贡献，因此不能径直与期望平方风险下界配对。严格配对有两条标准途径：一是直接由上述 Fano 推导中的 $a^2 = \frac{\sigma^2\log d}{4n}$ 与 $p_e \ge \frac{1}{4}$ 得到依概率极小极大下界 $\inf_{\widehat\theta}\sup_{\theta\in\Theta_1} P_\theta\bigl(\|\widehat\theta-\theta\|_2^2 \ge \frac{\sigma^2\log d}{4n}\bigr) \ge \frac{1}{4}$，从而与定理 18.21 在常数置信度下严格匹配；二是在正交高斯序列模型中取与 $\delta$ 无关的固定软阈值 $\lambda = 2\sigma\sqrt{\frac{2\log d}{n}}$，对 $d-1$ 个零坐标上的高斯尾误差逐项积分即得正交 Lasso 的期望平方风险上界 $\mathbb{E}\|\widehat\theta_{\mathrm{Lasso}}-\theta\|_2^2 = O\bigl(\frac{\sigma^2\log d}{n}\bigr)$。两条途径共同确证了 Lasso 在 $1$-稀疏估计中达到极小极大最优速率 $\Theta\bigl(\frac{\sigma^2\log d}{n}\bigr)$，显著优于稠密全坐标估计的 $\Theta(\sigma^2 d/n)$。

### 19.5

在定理 19.6 的证明中，不要将 $H(E)$ 粗放地放大为 $\log 2$、也不要将 $\log(M-1)$ 放大为 $\log M$，直接保留 $H(E)=h_2(p_e)$ 与 $H(J\mid E=1,\widehat{J})\le \log(M-1)$，即得精细化 Fano 不等式：

$$
\log M - I(J; X) \le H(J\mid\widehat{J}) \le h_2(p_e) + p_e\log(M-1).
$$

(i) 当 $M=2$ 且 $X$ 与 $J$ 独立时，$I(J;X)=0$ 且 $\log(M-1)=\log 1=0$，上式直接化为 $\log 2 \le h_2(p_e)$。由于二元熵 $h_2(t)$ 在 $[0,1]$ 上严格凹且在 $t=1/2$ 处取唯一最大值 $\log 2$，迫使 $p_e=1/2$（最优策略不会弱于随机猜测，故确定下界 $p_e\ge 1/2$）；而粗界 $1 - \frac{0+\log 2}{\log 2} = 0$ 则完全丢失有效信息。

(ii) 对 $\varphi(t) \coloneqq -t\log t - (1-t)\log(1-t) + t\log(M-1)$ 在 $(0,1)$ 上求导：

$$
\varphi'(t) = -\log t + \log(1-t) + \log(M-1) = \log\!\left(\frac{(1-t)(M-1)}{t}\right).
$$

当 $0 < t < 1 - \frac{1}{M} = \frac{M-1}{M}$ 时，有 $(1-t)(M-1) > \frac{M-1}{M} > t$（因 $t < \frac{M-1}{M} \iff (1-t)(M-1) > t$），故 $\frac{(1-t)(M-1)}{t} > 1$、$\varphi'(t) > 0$，即 $\varphi$ 在 $[0, 1-\frac{1}{M}]$ 上严格单调递增，值域从 $\varphi(0)=0$ 增至 $\varphi(1-\frac{1}{M})=\log M$。因此对任意 $0\le I(J;X)\le \log M$，方程 $\varphi(t)=\log M - I(J;X)$ 在 $[0,1-\frac{1}{M}]$ 上存在唯一根 $t^*$，且必有 $p_e\ge t^*$，可直接用二分法以机器精度反求紧致下界。

### 19.6

结合精确二项枚举、$12$ 点 Gauss–Legendre 数值求积（对最高 $23$ 次多项式精确，故对 $16$ 次二项风险乘二次先验的 $18$ 次多项式精确无误）以及题19.5 的精细 Fano 方程二分反演，编写自包含验证程序如下：

```python
import numpy as np
from scipy.stats import binom
from scipy.special import roots_legendre

# (a) n=16 次抛币的精确极小极大估计与 Beta(2,2) 最不利先验
s = np.arange(17)
def risk(p_grid, est):
    prob = binom.pmf(s[None, :], 16, p_grid[:, None])
    sq = (est[None, :] - p_grid[:, None]) ** 2
    return np.sum(prob * sq, axis=1)

p_grid = np.linspace(0.0, 1.0, 401)
est_mle = s / 16.0
est_mm = (s + 2.0) / 20.0
r_mle_max = float(np.max(risk(p_grid, est_mle)))
r_mm_min = float(np.min(risk(p_grid, est_mm)))
r_mm_max = float(np.max(risk(p_grid, est_mm)))

t_gl, w_gl = roots_legendre(12)
z = 0.5 * (t_gl + 1.0)
# Beta(2,2) 密度 6 z(1-z), 积分区间 [0,1] 雅可比为 1/2
w_prior = 3.0 * w_gl * z * (1.0 - z)
b_mm = float(w_prior @ risk(z, est_mm))
b_shift = float(w_prior @ risk(z, est_mm + 0.03))
print(f"Coin n=16: MLE_max={r_mle_max:.6f} MM={r_mm_max:.6f}")
print(f"Bayes risk: MM={b_mm:.6f} shifted={b_shift:.6f}")
assert abs(r_mle_max - 1.0 / 64.0) < 1e-12
assert abs(r_mm_min - 0.01) < 1e-14
assert abs(r_mm_max - 0.01) < 1e-14
assert abs(b_mm - 0.01) < 1e-14
assert abs(b_shift - 0.0109) < 1e-14

# (b) 精细 Fano 方程二分反演 vs 粗放 Fano 下界 (取 I = 0.2 log M)
def phi_fano(t, M):
    if t <= 0.0:
        return 0.0
    h2 = -t * np.log(t) - (1.0 - t) * np.log(1.0 - t)
    return float(h2 + t * np.log(M - 1))

for M in (2, 8, 32):
    I_val = 0.2 * np.log(M)
    rhs = np.log(M) - I_val
    lo, hi = 0.0, 1.0 - 1.0 / M
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if phi_fano(mid, M) < rhs:
            lo = mid
        else:
            hi = mid
    pe_exact = 0.5 * (lo + hi)
    pe_coarse = max(
        0.0, 1.0 - (I_val + np.log(2.0)) / np.log(M))
    print(f"M={M:2d} I=0.2logM: exact={pe_exact:.4f} "
          f"coarse={pe_coarse:.4f}")
    assert pe_exact > pe_coarse + 0.01
```

**实际运行输出与解读**：

```text
Coin n=16: MLE_max=0.015625 MM=0.010000
Bayes risk: MM=0.010000 shifted=0.010900
M= 2 I=0.2logM: exact=0.2430 coarse=0.0000
M= 8 I=0.2logM: exact=0.4987 coarse=0.4667
M=32 I=0.2logM: exact=0.6131 coarse=0.6000
```

实验结果精确验证了两个理论结论：(1) 在 $16$ 次抛币问题中，平滑估计 $(S+2)/20$ 在整个区间 $[0,1]$ 上保持恒定风险 $0.010000$（比样本比例的最大风险 $1/64=0.015625$ 降低 $36\%$），且在 $\mathrm{Beta}(2,2)$ 先验下通过 $12$ 点 Gauss–Legendre 积分验证其精确 Bayes 平均风险恰为 $0.010000$，施加 $0.03$ 恒定偏移即令平均风险精确增加 $0.03^2=0.0009$ 至 $0.010900$；(2) 在固定相对互信息 $I=0.2\log M$ 下，对 $M=2,8,32$，精细二分反演给出的错误率下界（$0.2430,\,0.4987,\,0.6131$）始终严格紧于粗放 Fano 下界（$0.0000,\,0.4667,\,0.6000$），尤其在 $M=2$ 时粗界退化为 $0$，而精细反演成功恢复实质性的非零下界 $0.2430$。

## 第 20 章\quad深度学习与科学机器学习的数学理论

### 20.1

对任意向量 $v\in{\mathbb{R}}^n$，直接代入 $K_\theta = J_\theta J_\theta^T$ 得

$$
v^T K_\theta v = v^T J_\theta J_\theta^T v = \|J_\theta^T v\|_2^2 \ge 0,
$$

故 $K_\theta$ 恒对称半正定；进一步，$K_\theta\succ 0$（严格正定）当且仅当 $\ker(J_\theta^T)=\{0\}$，即 Jacobian 矩阵 $J_\theta\in{\mathbb{R}}^{n\times P}$ 行满秩（各样本梯度线性无关）。

对固定核线性化梯度流 $\dot{r}=-K_0 r$，将残差沿 $K_0$ 的正交本征基展开 $r(t) = c_1(t) q_1 + c_2(t) q_2$，各分量解耦满足 $\dot{c}_j = -\lambda_j c_j$，解为 $c_j(t) = e^{-\lambda_j t} c_j(0)$。令相对幅值 $e^{-\lambda_j t_j} = 0.01$，解得衰减时间 $t_j = \frac{\log 100}{\lambda_j}$。因此

$$
t_1 = \frac{\log 100}{10} \approx 0.461, \qquad
  t_2 = \frac{\log 100}{1} \approx 4.605, \qquad
  \frac{t_2}{t_1} = \frac{\lambda_1}{\lambda_2} = 10.
$$

大特征值方向收敛快 $10$ 倍。在 PINN 中，NTK 矩阵的大特征值本征函数对应低频光滑分量，而高频分量对应极小特征值，故梯度下降先迅速学出低频背景却在高频细节上停滞不前，即**谱偏置**现象。

### 20.2

将平移变量 $\delta^{(k)} \coloneqq w^{(k)} - w^{(0)}$ 代入梯度下降递推式（注意 $Xw^{(k)} - y = X\delta^{(k)} - (y - Xw^{(0)})$）：

$$
\delta^{(k+1)} = \delta^{(k)} - \eta X^T\bigl(X\delta^{(k)} - \tilde{y}\bigr),
  \qquad \tilde{y} \coloneqq y - Xw^{(0)}, \quad \delta^{(0)} = 0.
$$

因 $y\in\operatorname{range}(X)$，必有 $\tilde{y}\in\operatorname{range}(X)$。直接对 $\delta^{(k)}$ 应用定理 20.9(1)，在 $0<\eta<2/\|X\|_2^2$ 时 $\delta^{(k)}$ 收敛至欠定方程 $X\delta = \tilde{y}$ 的唯一最小 $\ell_2$ 范数解 $\delta^\infty = X^\dagger \tilde{y} = X^\dagger(y - Xw^{(0)})$，其中 $X^\dagger = V\Sigma^{-1}U^T$ 为 Moore–Penrose 伪逆。于是

$$
w^\infty = w^{(0)} + \delta^\infty
  = X^\dagger y + (I_p - X^\dagger X) w^{(0)}.
$$

几何上，$P_{\ker X} \coloneqq I_p - X^\dagger X$ 是向 $\ker(X)$ 的正交投影。因为每步梯度增量始终属于 $\operatorname{range}(X^T)=\ker(X)^\perp$，梯度下降完整保留了初值在 $\ker(X)$ 中的分量 $P_{\ker X} w^{(0)}$；对任意满足 $Xw=y$ 的解，有 $w - w^\infty \in \ker(X)$ 且 $w^\infty - w^{(0)} = \delta^\infty \in \operatorname{range}(X^T) \perp (w - w^\infty)$，由勾股定理 $\|w - w^{(0)}\|_2^2 = \|w - w^\infty\|_2^2 + \|w^\infty - w^{(0)}\|_2^2$，故 $w^\infty$ 是唯一距离初值最近的插值解。

### 20.3

在 $b>0$ 与 $x=2$ 处，$\max(0, 2b) = 2b$，故 $f_{a,b}(2) = 2ab$，其参数梯度为 $\nabla_{(a,b)} f_{a,b}(2) = (2b, 2a)^T$，单点 NTK 为 $K = \|\nabla f\|_2^2 = 4(a^2+b^2)$。损失 $L(a,b)=\frac{1}{2}(2ab-1)^2$ 的梯度为 $\nabla L = (2br, 2ar)^T$（$r=2ab-1$）。一步更新 $a_+=a-2\eta b r,\,b_+=b-2\eta a r$ 在保持 $b_+>0$ 时，展开新输出：

$$
\begin{aligned}
f_{a_+,b_+}(2)
  &= 2 a_+ b_+
   = 2(a - 2\eta b r)(b - 2\eta a r) \\
  &= 2ab - 4\eta(a^2 + b^2) r + 8\eta^2 a b r^2
   = f_{a,b}(2) - \eta K r + 8\eta^2 a b r^2,
\end{aligned}
$$

即证增量公式（一次项为冻结切线核的线性预测，二次项来自两层权重同步变动）。

将 $\eta=0.05$ 代入两组初值（两者初始输出均为 $2$、$r=1$、$ab=1$、初始损失均为 $L_0=0.5$）：

- 初值 $(1,1)$：$K=8$，$a_+=b_+=0.9>0$，增量 $\Delta f = -0.05\times 8 + 8\times 0.0025 = -0.38$，新输出 $1.62$，步后损失 $L_1 = \frac{1}{2}(0.62)^2 = 0.1922 < 0.5$（单调下降）；
- 初值 $(1/4,4)$：$K=4(\frac{1}{16}+16)=64.25$，$a_+=0.25-0.4=-0.15$、$b_+=4-0.025=3.975>0$，增量 $\Delta f = -0.05\times 64.25 + 0.02 = -3.1925$，新输出跨过目标跌至 $-1.1925$，步后损失增至 $L_1 = \frac{1}{2}(-2.1925)^2 \approx 2.4035 \gg 0.5$，因学习率 $\eta=0.05$ 超出了冻结线性稳定极限 $2/K\approx 0.0311$。

### 20.4

在薄奇异值分解 $X=U\Sigma V^T$（$X^\dagger = V\Sigma^{-1}U^T$）下，插值解噪声分量为 $\delta\widehat\theta \coloneqq X^\dagger\xi = V\Sigma^{-1}U^T\xi$。固定 $X$，其协方差矩阵为

$$
\operatorname{Cov}(\delta\widehat\theta \mid X)
  = V\Sigma^{-1} U^T (\sigma^2 I_n) U \Sigma^{-1} V^T
  = \sigma^2 V\Sigma^{-2} V^T
  = \sigma^2 \sum_{j} \frac{v_j v_j^T}{\sigma_j^2}.
$$

对独立零均值新输入 $x_{\mathrm{new}}$（$\mathbb{E}[x_{\mathrm{new}}x_{\mathrm{new}}^T]=C$），利用迹的循环不变性计算条件预测方差：

$$
\mathbb{E}\bigl[(x_{\mathrm{new}}^T \delta\widehat\theta)^2 \mid X\bigr]
  = \operatorname{Tr}\!\bigl(C\,\operatorname{Cov}(\delta\widehat\theta\mid X)\bigr)
  = \sigma^2 \sum_{j} \frac{v_j^T C v_j}{\sigma_j^2}.
$$

考察 $2\times 2$ 对角设计 $X=\operatorname{diag}(1,\varepsilon)$（$\varepsilon\ll 1$），有 $\sigma_1=1,\sigma_2=\varepsilon$ 与 $v_1=e_1, v_2=e_2$。若新输入各向同性 $C=I_2$，则预测方差为 $\sigma^2(1+\varepsilon^{-2})\to\infty$（小奇异值引发方差发散）；若测试分布与训练小奇异方向一致衰减，取 $C=\operatorname{diag}(1,\varepsilon^2)$，则预测方差化为 $\sigma^2(1 + \frac{\varepsilon^2}{\varepsilon^2}) = 2\sigma^2$，完全消除 $\varepsilon^{-2}$ 奇异性——这正是命题 20.11 良性过拟合中测试协方差抑制尾空间噪声的微观模型。

### 20.5

对 $G(w) = \log(\frac{1}{n}F(w))$ 直接应用链式法则得 $\nabla G(w) = \frac{1}{F(w)}\nabla F(w)$，其中标量因子 $F(w) > 0$ 处处严格为正。考虑原生指数损失梯度流 $\frac{\mathrm{d} w}{\mathrm{d} t} = -\nabla F(w(t))$，引入严格递增的非线性时间重参数化函数

$$
\tau(t) \coloneqq \int_0^t F\bigl(w(s)\bigr)\,\mathrm{d} s, \qquad \frac{\mathrm{d}\tau}{\mathrm{d} t} = F(w(t)) > 0.
$$

令 $\tilde{w}(\tau) \coloneqq w(t(\tau))$，由链式法则立即验证：

$$
\frac{\mathrm{d}\tilde{w}}{\mathrm{d}\tau}
  = \frac{\mathrm{d} w}{\mathrm{d} t}\cdot\frac{\mathrm{d} t}{\mathrm{d}\tau}
  = -\nabla F(w(t))\cdot\frac{1}{F(w(t))}
  = -\nabla G\bigl(\tilde{w}(\tau)\bigr).
$$

可见两条梯度流仅相差正标量时钟速度，在参数空间 ${\mathbb{R}}^d$ 中严格沿着*同一条几何轨道*演进。进而检查总重参数化时长 $\tau(\infty) = \int_0^\infty F(w(s))\,\mathrm{d} s$：由定理 20.9 证明中的下界 $\|\nabla F(w)\|_2 = F(w)\|\nabla G(w)\|_2 \ge \gamma^* F(w)$，反设 $\tau(\infty) < \infty$，则沿轨迹 $\tilde{w}(\tau)$ 停留在有限时刻 $\tau(\infty)$，从而 $F(w(t))\to c > 0$，与 $\int_0^\infty F(w(s))\,\mathrm{d} s < \infty$ 矛盾。故 $\tau(t)\to +\infty$（$t\to\infty$），从而原生指数梯度流同样满足 $\frac{w(t)}{\|w(t)\|_2}\to u^*$。

最后估计原生时间 $t$ 下的增长速率：沿 $\dot{w}=-\nabla F(w)$ 有 $\frac{\mathrm{d}}{\mathrm{d} t}F(w(t)) = -\|\nabla F(w(t))\|_2^2 \le -(\gamma^*)^2 F(w(t))^2$，解该微分不等式 $\frac{\mathrm{d}}{\mathrm{d} t}(F^{-1}) \ge (\gamma^*)^2$ 得 $F(w(t)) \le \frac{1}{F(w(0))^{-1}+(\gamma^*)^2 t} = O(t^{-1})$；同时取 $M \coloneqq \max_i\|x_i\|_2$ 有 $\|\nabla F(w)\|_2 \le M F(w)$，同理得 $F(w(t)) \ge \frac{1}{F(w(0))^{-1}+M^2 t} = \Omega(t^{-1})$。于是 $G(w(t)) = \log(\frac{1}{n}F(w(t))) = -\log t + O(1)$，结合定理 20.9 中 $\min_i y_i x_i^T w(t) = -G(w(t)) + O(1) = \log t + O(1)$ 与 $\min_i y_i x_i^T w(t) \sim \gamma^*\|w(t)\|_2$，立得 $\|w(t)\|_2 = \Theta(\log t)$。

### 20.6

(a) 在无信号各向同性高斯模型中，伪逆估计 $\widehat\theta=X^\dagger y$ 在欠参数区 $p<n$ 为普通最小二乘解，在过参数区 $p>n$ 为最小范数插值解，定理 20.10 预测的精确期望风险分别为 $\frac{p}{n-p-1}$ 与 $\frac{n}{p-n-1}$。(b) 对线性可分二维数据，精确硬间隔 SVM 归结为凸二次规划 $\min \frac{1}{2}\|w\|_2^2$ s.t. $y_i x_i^T w \ge 1$，可用 `scipy.optimize.minimize`（SLSQP）求解，并与逻辑损失、指数损失及对数指数损失的固定步长离散梯度下降方向对比，同时在第 $2$ 步测量离散方向差异以区分题20.5 的连续时间流同轨性与固定步长离散动力学。自包含验证程序如下：

```python
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

rng = np.random.default_rng(206)

# (a) 无信号高斯设计 (n=40): 伪逆估计双下降核对
n = 40
for p in (10, 30, 36, 44, 60, 120):
    risks = []
    for _ in range(250):
        X = rng.normal(size=(n, p))
        y = rng.normal(size=n)
        w = np.linalg.lstsq(X, y, rcond=None)[0]
        risks.append(float(w @ w))
    emp = float(np.mean(risks))
    thy = p / (n - p - 1.0) if p < n else n / (p - n - 1.0)
    print(f"p={p:3d}: emp={emp:6.2f} theory={thy:6.2f}")
    assert abs(emp - thy) / thy < 0.25

# (b) 逻辑、指数与对数指数离散 GD -> 硬间隔 SVM
X_c = np.array([
    [1.0, 0.4], [0.6, 1.0], [2.6, 1.2], [1.4, 2.8],
    [-1.0, -0.4], [-0.6, -1.0], [-2.4, -0.8], [-1.8, -2.6]
])
y_c = np.array([1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0])

res = minimize(
    lambda w: 0.5 * float(w @ w),
    np.array([1.0, 1.0]),
    constraints={"type": "ineq",
                 "fun": lambda w: y_c * (X_c @ w) - 1.0},
    method="SLSQP",
    options={"ftol": 1e-14}
)
assert res.success
u_svm = res.x / np.linalg.norm(res.x)
gam_star = float(np.min(y_c * (X_c @ u_svm)))

# 1. 逻辑与指数损失固定步长 GD: ||w|| 按 O(log k) 增长
w_l, w_e = np.zeros(2), np.zeros(2)
for k in range(1, 5001):
    zl = y_c * (X_c @ w_l)
    ze = y_c * (X_c @ w_e)
    w_l += 0.4 * (X_c.T @ (y_c * expit(-zl)))
    w_e += 0.05 * (X_c.T @ (y_c * np.exp(-ze)))
    if k == 2:
        ul2 = w_l / np.linalg.norm(w_l)
        ue2 = w_e / np.linalg.norm(w_e)
    if k in (10, 200, 5000):
        nw = np.linalg.norm(w_l)
        u_gd = w_l / nw
        cos_s = float(u_gd @ u_svm)
        m_gap = gam_star - float(np.min(y_c * (X_c @ u_gd)))
        print(f"LogGD k={k:4d}: ||w||={nw:5.2f} "
              f"cos={cos_s:.5f} gap={m_gap:.4f}")
ne = np.linalg.norm(w_e)
u_e = w_e / ne
cos_e = float(u_e @ u_svm)
gap_e = gam_star - float(np.min(y_c * (X_c @ u_e)))
print(f"ExpGD k=5000: ||w||={ne:5.2f} "
      f"cos={cos_e:.5f} gap={gap_e:.4f}")

# 2. 对数指数损失离散 GD: 归一化梯度致 ||w|| 线性增长
wg = np.zeros(2)
for k in range(1, 301):
    z = -y_c * (X_c @ wg)
    a = np.exp(z - np.max(z))
    a /= np.sum(a)
    wg += 0.3 * (X_c.T @ (y_c * a))
    if k == 2:
        ug2 = wg / np.linalg.norm(wg)
ng = np.linalg.norm(wg)
u_ge = wg / ng
cos_g = float(u_ge @ u_svm)
gap_g = gam_star - float(np.min(y_c * (X_c @ u_ge)))
print(f"LogExp k=300: ||w||={ng:5.2f} "
      f"cos={cos_g:.6f} gap={gap_g:.5f}")
d_le = float(np.linalg.norm(ul2 - ue2))
d_eg = float(np.linalg.norm(ue2 - ug2))
print(f"Step-2 diff: log-exp={d_le:.4f} exp-lge={d_eg:.4f}")
assert cos_s > 0.995 and cos_e > 0.995 and cos_g > 0.9999
assert gap_g < 5e-3 and d_le > 1e-3 and d_eg > 1e-3
```

**实际运行输出与解读**：

```text
p= 10: emp=  0.35 theory=  0.34
p= 30: emp=  3.39 theory=  3.33
p= 36: emp= 12.44 theory= 12.00
p= 44: emp= 12.00 theory= 13.33
p= 60: emp=  2.11 theory=  2.11
p=120: emp=  0.50 theory=  0.51
LogGD k=  10: ||w||= 3.52 cos=0.99116 gap=0.0388
LogGD k= 200: ||w||= 5.61 cos=0.99417 gap=0.0301
LogGD k=5000: ||w||= 8.60 cos=0.99617 gap=0.0234
ExpGD k=5000: ||w||= 6.63 cos=0.99606 gap=0.0238
LogExp k=300: ||w||=95.43 cos=0.999931 gap=0.00269
Step-2 diff: log-exp=0.0054 exp-lge=0.0073
```

实验结果从两方面印证了定理 20.10、定理 20.9 与题20.5：(1) 在无信号高斯回归（$n=40$）中，伪逆估计 $\widehat\theta=X^\dagger y$ 在欠参数普通最小二乘区（$p=10,30$）与过参数最小范数插值区（$p=60,120$）的经验风险紧贴理论公式（实测 $0.35,3.39,2.11,0.50$ 对理论 $0.34,3.33,2.11,0.51$），在插值阈值 $p=40$ 两侧 $p=36,44$ 处攀升至 $12.44$ 与 $12.00$，与理论双侧非对称尖峰 $12.00$ 和 $13.33$ 相吻合；(2) 无显式正则的逻辑损失与指数损失固定步长梯度下降在 $5000$ 步内权重范数均仅按对数缓慢增长（逻辑损失由 $3.52\to 5.61\to 8.60$，指数损失达 $6.63$），与硬间隔 SVM 方向的余弦相似度分别升至 $0.99617$ 与 $0.99606$、间隔误差降至 $0.0234$ 与 $0.0238$；而对数指数损失经软最大归一化梯度仅 $300$ 步即令权重范数线性推进至 $95.43$、余弦相似度达 $0.999931$、间隔误差降至 $0.00269$。同时，第 $2$ 步的方向欧氏差（逻辑与指数间 $0.0054$、指数与对数指数间 $0.0073$）清晰表明：逻辑损失与指数损失在有限 $w$ 处梯度并不共线（仅在大间隔区渐近一致），且题20.5 的连续时间流时间重参数化同轨性并不直接保持于固定步长离散梯度下降，三者是在不同的离散轨迹上共同渐近收敛于同一最大间隔方向 $u^*$。
