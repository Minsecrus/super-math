# 第 12 章 筛法理论：Brun 筛、Selberg 筛、大筛法与素数间隔

> [!TIP] 用权重近似筛选素数并突破奇偶性障碍
> 本章系统梳理筛选素数与几乎素数的现代分析引擎：从 Brun 纯筛证明孪生素数倒数和收敛与 Brun–Titchmarsh 不等式，经由优化二次型的 Selberg $\Lambda^2$-筛与对偶原理推导的解析/算术大筛法，剖析阻碍直接证明孪生素数的 Selberg 奇偶性障碍（Parity Problem），最终直达 2013–2014 数学史里程碑——Zhang 与 Maynard–Tao 多维光滑筛权重证明素数有界间隔。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 12.1 组合筛、Brun 定理与奇偶性障碍

- TODO：筛问题公理（密度函数 $g(d)$、余项 $r_d$ 与分布水平 $\theta$）；Eratosthenes–Legendre 容斥爆炸陷阱与 Brun 纯筛/组合筛截断证明。
- TODO：Brun 定理（孪生素数倒数和收敛至 Brun 常数 $B_2 \approx 1.90216$）、Brun–Titchmarsh 定理（$\pi(x;q,a) \le \frac{2x}{\varphi(q)\ln(x/q)}$，解释因子 $2$ 的由来）。
- TODO：Selberg 奇偶性障碍完整构造（$\mu$ 函数 / 刘维尔 $\lambda$ 函数权重反例解释为何线性筛无法区分素数与两素数乘积）；Chen $1+2$ 加权转换筛思路。

## 12.2 Selberg $\Lambda^2$-筛与解析大筛法

- TODO：Selberg 上界筛完整推导（以 $\bigl(\sum_{d\mid n} \lambda_d\bigr)^2$ 取代 Möbius 指标并用对角化极小化二次型）。
- TODO：解析大筛法不等式（Gallagher 微分引理或 Duality + Beurling–Selberg 极值函数证明）：$\sum_{q\le Q}\sum_{(a,q)=1} |S(a/q)|^2 \le (N + Q^2)\sum |a_n|^2$。
- TODO：算术大筛法（$\sum_{q\le Q} \frac{q}{\varphi(q)} \sum^*_\chi |\sum a_n \chi(n)|^2$）与直接输出 Bombieri–Vinogradov（回调第 11 章）及 Montgomery 素数分布应用。

## 12.3 有界素数间隔：GPY 与 Maynard–Tao 多维筛

- TODO：容许 $k$-元组（Admissible Tuple，无完备模 $p$ 覆盖，例 $(0,2,6)$ vs 非容许 $(0,2,4)$）与 Hardy–Littlewood 素数 $k$-元组猜想。
- TODO：Goldston–Pintz–Y\i ld\i r\i m（GPY）权重比 $M_k$（解释为何单维对称多项式在 $\theta = 1/2$ 处遗憾卡在 $M_k \to 4$ 而需 $\theta > 1/2$）；Zhang 突破（光滑数分布水平 $\theta = 1/2 + 1/1168$）。
- TODO：Maynard–Tao 多维对称测试函数 $F(t_1, \dots, t_k)$ 变分极大化完整推演：无需超越 Bombieri–Vinogradov 的 $\theta = 1/2$ 即可使 $M_k \gg \ln k$，推出对任意 $m \ge 1$ 存在无穷多含 $m$ 个素数的有界区间及 Polymath8b 界 $\liminf (p_{n+1}-p_n) \le 246$（及假定 EH 猜想得 $6$）。

## 12.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 精确求解 $k$-维线性筛与 Selberg 最优权重 $\lambda_d$ 对比孪生素数上界；(b) 用 Rayleigh 商广义特征值求解 Maynard 多维多项式测试函数（$k=5, 10, 50$）复现 $M_k > 2$（证明间隔存在！）并检查 Polymath 最小容许 $50$-元组宽度 $246$。
- TODO（习题，对应 `_sol_12.tex`）：(1) 易：验证 $(0,2,4)$ 非容许而 $(0,2,6,8)$ 容许并求最小容许 $k=3,4,5$ 元组直径；(2) 易：用 Selberg 筛给出区间 $[x, 2x]$ 孪生素数上界 $O(x/(\ln x)^2)$；(3) 中：通过正交对角化完成 Selberg 二次型最小化 $\min \sum_{d_1,d_2} \lambda_{d_1}\lambda_{d_2} g([d_1,d_2])$；(4) 中：用 Gallagher 引理完整证明经典大筛法常数 $N + \pi Q^2$；(5) 难：证明 GPY 一维多项式 $P(t)=(1-t)^\ell$ 的 $M_k$ 上界恒 $< 4$（对应 $\theta=1/2$ 失败根源）；(6) 编：复现 $k=5$ 时 Maynard 多维对称基极大化 Rayleigh 商并与理论下界比对。
