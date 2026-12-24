# 第 1 章 浮点算术、后向稳定性与自动微分

> [!TIP] 有限精度下的误差传播与可微编程的起点
> 在双精度浮点环境中计算 $f(x)=\sqrt{1+x}-1$，当取 $x=10^{-16}$ 时，第一步加法 $\operatorname{fl}(1+x)$ 因舍入直接落回 $1$，最终输出 $0$——相对误差达到 $100\%$。若改写为代数等价的 $x/(\sqrt{1+x}+1)$，则可保留几乎全部 $16$ 位十进制有效数字。该函数的条件数在 $x\to 0^+$ 时趋于 $1$，意味着问题本身良态，严重误差完全源于运算顺序。
>
> 进入现代科学计算与机器学习，我们不仅要控制代数求值的舍入误差，还须对由数百万条基本运算、甚至嵌套隐式方程求解器构成的复杂程序求精确梯度。本章建立计算数学的两块基石：
>
> 1. **误差分析骨架**：区分问题固有的灵敏度（条件数）与算法的数值品质（后向稳定性），用 $\gamma_k$ 引理给出求和、内积与正交化过程的定量误差界；
> 2. **自动微分与隐式求导**：沿计算图建立前向模式（JVP）与反向模式（VJP），证明反向求完整梯度仅需常数倍前向代价的 Baur–Strassen 定理，并借助卷三·第 3 章的隐函数定理对不动点与优化层直接求导。

## 1.1 IEEE 754 浮点模型、条件数与后向误差分析

计算机以有限位宽表示实数，导致加减乘除丧失结合律与分配律。要对数值算法作出可证明的误差保证，需先抽象出简洁而精确的舍入公理。

> [!NOTE] 定义 1.1（IEEE 754 二进制浮点标准模型与单位舍入）
> 在二进制浮点格式（精度位数为**有效位数** $p$）中，正规非零浮点数形如
>
> $$
> x = (-1)^s \cdot \bigl(1.d_1 d_2 \cdots d_{p-1}\bigr)_2 \cdot 2^e,
>   \qquad s\in\{0,1\},\ d_j\in\{0,1\},\ e_{\min}\le e\le e_{\max}.
> $$
>
> 对双精度（`binary64`），$p=53$，指数范围 $[-1022, 1023]$；对单精度（`binary32`），$p=24$。定义**单位舍入**（unit roundoff）为 $u \coloneqq 2^{-p}$（双精度下 $u = 2^{-53}\approx 1.11\times 10^{-16}$；数值 $1$ 上方的相邻间距称为机器精度 $\varepsilon_{\mathrm{mach}} = 2u = 2^{1-p}$）。
>
> 采用**向最近值舍入、平局取偶**规则且无上溢或下溢至次正规数时，记 $\operatorname{fl}(\cdot)$ 为浮点求值算子，满足**标准浮点算术模型**：
>
> $$
> \operatorname{fl}(x \circ y) = (x \circ y)(1 + \delta),
>   \qquad |\delta| \le u,
>   \qquad \circ \in \{+, -, \times, \div\}, \tag{1.1}
> $$
>
> 同理 $\operatorname{fl}(\sqrt{x})=\sqrt{x}(1+\delta)$（$|\delta|\le u$）。若硬件支持**融合乘加**（FMA）指令，则 $\operatorname{fl}(ab+c)=(ab+c)(1+\delta)$ 仅引入一次舍入，避免中间乘积截断。

在评估计算结果 $\widehat{y}=\widehat{f}(x)$ 与真值 $y=f(x)$ 的偏差时，将误差分解为“问题本身有多敏感”与“算法是否等价于精确解一个微扰问题”两项，是现代数值分析的核心方法论。

> [!NOTE] 定义 1.2（相对条件数、前向误差与后向稳定性）
> 设映射 $f:U\subseteq{\mathbb{R}}^n\to{\mathbb{R}}^m$ 在 $x\in U$ 处连续可微，且 $x\neq 0, f(x)\neq 0$。
>
> 1. 问题 $f$ 在 $x$ 处的**局部相对条件数**定义为
>
> $$
> \kappa(f,x) \coloneqq \lim_{\varepsilon\to 0^+}
>     \sup_{0<\|\Delta x\|\le\varepsilon\|x\|}
>     \frac{\|f(x+\Delta x)-f(x)\|/\|f(x)\|}{\|\Delta x\|/\|x\|}
>     = \frac{\|Df(x)\|\,\|x\|}{\|f(x)\|}.
> $$
> 2. 数值输出 $\widehat{y}$ 的**相对前向误差**定义为 $\frac{\|\widehat{y}-f(x)\|}{\|f(x)\|}$；其**相对后向误差**定义为使 $\widehat{y}=f(x+\Delta x)$ 成立的最小相对输入扰动：
>
> $$
> \eta(\widehat{y}) \coloneqq \inf\left\{\frac{\|\Delta x\|}{\|x\|} : \widehat{y} = f(x+\Delta x)\right\}.
> $$
> 3. 若对所有合法输入均有 $\eta(\widehat{f}(x))=O(u)$（常数仅与问题规模呈温和多项式依赖），称算法 $\widehat{f}$ 是**后向稳定**（backward stable）的。

由 $f(x+\Delta x) = f(x) + Df(x)\Delta x + o(\|\Delta x\|)$ 立即可得数值误差分析的黄金准则：若 $\widehat{y}=f(x+\Delta x)$ 且相对扰动 $\eta = \|\Delta x\|/\|x\|$ 充分小，则相对前向误差满足

$$
\frac{\|\widehat{y}-f(x)\|}{\|f(x)\|}
  \le \kappa(f,x)\,\eta + o(\eta). \tag{1.2}
$$

公式 (1.2) 划清了责任边界：算法设计师追求将后向误差压至 $O(u)$；若问题本身病态（$\kappa(f,x)\gg 1$），即便后向稳定的算法仍会产生较大的前向误差。

为在多步浮点运算中简洁追踪乘积形如 $\prod_{j=1}^k(1+\delta_j)^{\pm 1}$ 的累计舍入，引入如下标准工具引理。

> [!IMPORTANT] 引理 1.3（$\gamma_k$ 乘积扰动引理）
> 设 $|\delta_j|\le u$ 且 $\rho_j\in\{+1,-1\}$（$j=1,\dots,k$）。若 $ku < 1$，则存在实数 $\theta_k$ 使
>
> $$
> \prod_{j=1}^{k} (1 + \delta_j)^{\rho_j} = 1 + \theta_k,
>   \qquad
>   |\theta_k| \le \gamma_k \coloneqq \frac{ku}{1 - ku}.
> $$

**证明.** 对 $k$ 作数学归纳。当 $k=1$ 时：若 $\rho_1=+1$，则 $|\theta_1|=|\delta_1|\le u \le \frac{u}{1-u}=\gamma_1$；若 $\rho_1=-1$，则

$$
\left|\frac{1}{1+\delta_1} - 1\right|
  = \frac{|\delta_1|}{|1+\delta_1|}
  \le \frac{u}{1-u} = \gamma_1.
$$

设结论对 $k-1$ 成立且 $ku<1$。写 $1+\theta_k = (1+\theta_{k-1})(1+\delta_k)^{\rho_k}$。当 $\rho_k=+1$ 时，

$$
\begin{aligned}
|\theta_k| &= |\theta_{k-1} + \delta_k + \theta_{k-1}\delta_k|
  \le \gamma_{k-1} + u + u\gamma_{k-1} \\
  &= \frac{(k-1)u}{1-(k-1)u} + \frac{u}{1-(k-1)u}
   = \frac{ku}{1-(k-1)u} \le \frac{ku}{1-ku} = \gamma_k.
\end{aligned}
$$

当 $\rho_k=-1$ 时，由 $\theta_k = \frac{\theta_{k-1}-\delta_k}{1+\delta_k}$ 得

$$
|\theta_k|
  \le \frac{\gamma_{k-1}+u}{1-u}
  = \frac{(k-1)u + u(1-(k-1)u)}{(1-u)(1-(k-1)u)}
  = \frac{ku - (k-1)u^2}{1 - ku + (k-1)u^2}
  \le \frac{ku}{1-ku} = \gamma_k.
$$ $\blacksquare$

> [!IMPORTANT] 定理 1.4（顺序求和、二叉求和与内积的后向误差）
> 设 $x_1,\dots,x_n$ 为已精确存储的浮点数，$(n-1)u<1$，每步算术服从模型 (1.1)。
>
> 1. **顺序左累加** $s_n = (((x_1+x_2)+x_3)+\cdots+x_n)$ 的计算结果 $\widehat{s}_n$ 满足
>
> $$
> \widehat{s}_n = \sum_{i=1}^{n} x_i(1 + \theta_i),
>     \qquad |\theta_1|,|\theta_2|\le \gamma_{n-1},\quad
>     |\theta_i|\le \gamma_{n-i+1}\ (i\ge 3),
> $$
>
>   从而它是分量级后向稳定的；当精确和 $s_n=\sum_{i=1}^n x_i\neq 0$ 时，相对前向误差界为
>
> $$
> \frac{|\widehat{s}_n - s_n|}{|s_n|}
>     \le \gamma_{n-1}\cdot\frac{\sum_{i=1}^n |x_i|}{\bigl|\sum_{i=1}^n x_i\bigr|}. \tag{1.3}
> $$
> 2. **平衡二叉配对求和**将上述因子 $\gamma_{n-1}$ 降至 $\gamma_{\lceil\log_2 n\rceil}$。
> 3. **向量内积** $\widehat{z} = \operatorname{fl}(x^T y)$（$x,y\in{\mathbb{R}}^n$，$nu<1$）满足 $|\widehat{z}-x^T y|\le \gamma_n |x|^T |y|$。

**证明.** (1) 按 $n$ 递推展开：$\widehat{s}_2 = (x_1+x_2)(1+\delta_2)$，$\widehat{s}_3 = (\widehat{s}_2+x_3)(1+\delta_3)$，归纳可得

$$
\widehat{s}_n = (x_1+x_2)\prod_{j=2}^{n}(1+\delta_j)
  + \sum_{i=3}^{n} x_i \prod_{j=i}^{n}(1+\delta_j),
  \qquad |\delta_j|\le u.
$$

对每一项分别应用引理 1.3（$x_1,x_2$ 经历 $n-1$ 次舍入，$x_i$ 经历 $n-i+1$ 次舍入），立得 $|\theta_i|\le \gamma_{n-1}$。绝对误差满足 $|\widehat{s}_n-s_n| = |\sum_i x_i\theta_i|\le \gamma_{n-1}\sum_i |x_i|$，除以 $|s_n|$ 即得 (1.3)。

(2) 将 $n$ 项作为深度至多为 $h=\lceil\log_2 n\rceil$ 的满二叉树叶节点，自底向上逐层两两相加。每个输入元素 $x_i$ 从叶到根仅参与至多 $h$ 次加法，故仅乘以至多 $h$ 个 $(1+\delta)$ 因子，应用引理 1.3 即得 $|\theta_i|\le \gamma_h$。

(3) 每个乘积满足 $\operatorname{fl}(x_i y_i)=x_i y_i(1+\eta_i)$（$|\eta_i|\le u$），随后对 $n$ 个乘积作顺序求和，每个分量 $x_i y_i$ 至多经历 $1+(n-1)=n$ 次舍入，故 $\widehat{z}=\sum_{i=1}^n x_i y_i(1+\tilde\theta_i)$ 且 $|\tilde\theta_i|\le \gamma_n$，取绝对值即证。 $\blacksquare$

式 (1.3) 精确揭示了**灾难性相消**的根源：因子 $\kappa_{\mathrm{sum}}(x) \coloneqq \frac{\sum |x_i|}{|\sum x_i|}$ 恰是求和问题在 $\ell_\infty$ 相对扰动下的条件数。当正负大数相消使 $|\sum x_i|\ll \sum |x_i|$ 时，即便顺序求和与二叉求和都是后向稳定的，前向相对误差仍会被 $\kappa_{\mathrm{sum}}(x)$ 显著放大。

#### 例 1.5（对数配分函数（Log-Sum-Exp）的上下溢防护与二阶几何）

在统计推断与深度学习中，频繁需由对数权重 $x\in{\mathbb{R}}^n$ 计算对数配分函数 $L(x)\coloneqq\log\sum_{i=1}^n e^{x_i}$ 与归一化概率 $p_i(x)\coloneqq e^{x_i}/\sum_j e^{x_j}$。若 $x=(1000, 999, 998)$，双精度下 $e^{1000}>\text{DBL\_MAX}\approx 1.8\times 10^{308}$ 立即上溢为 $+\infty$，导致 $\infty/\infty=\mathrm{NaN}$；若 $x=(-1000,-1001,-1002)$，分子分母全下溢为 $0$，导致 $0/0=\mathrm{NaN}$。

提取最大值 $m\coloneqq\max_{1\le i\le n} x_i$ 并改写为平移恒等式

$$
L(x) = m + \log\sum_{i=1}^{n} e^{x_i - m},
  \qquad
  p_i(x) = \frac{e^{x_i-m}}{\sum_{j=1}^n e^{x_j-m}}.
$$

此时每项指数 $x_i-m\le 0$ 故 $e^{x_i-m}\in [0,1]$，且至少有一项恰为 $1$，从而分母严格落于 $[1,n]$ 内，避免了上溢与全下溢。进一步求一阶与二阶方向导数：对任意 $v\in{\mathbb{R}}^n$，

$$
DL(x)v = \sum_{i=1}^n p_i v_i = p^T v,
  \qquad
  D^2 L(x)[v,v] = \sum_{i=1}^n p_i v_i^2 - (p^T v)^2 = \operatorname{Var}_{I\sim p}(v_I) \ge 0.
$$

由此立刻看出：(i) $L$ 全局凸；(ii) 零空间 $\ker\nabla^2 L(x) = \operatorname{span}\{\mathbf{1}\}$ 恰对应平移不变性 $L(x+c\mathbf{1})=L(x)+c$；(iii) 当需要极小尾部事件的负对数概率 $-\log p_k$ 时（如 $x=(0,-1000)$），必须直接计算 $L(x)-x_k\approx 1000$，切忌先计算已下溢为 $0$ 的 $p_k$ 再取对数。

> [!WARNING] 经典 Gram–Schmidt 的正交性丧失
> 考虑 $4\times 3$ Läuchli 型矩阵，列向量为 $a_j = e_1 + \varepsilon e_{j+1}$（$j=1,2,3$），取双精度 $\varepsilon = 10^{-8}$（满足 $\varepsilon < \sqrt{u}\approx 1.05\times 10^{-8}$，故 $\varepsilon^2 < u$ 使 $\operatorname{fl}(1+\varepsilon^2)=1$）。三列高度近似共线，但线性无关。
>
> - **经典 Gram–Schmidt**（CGS）一次性减去新列对所有已得基的投影 $r_j = a_j - \sum_{i<j}(q_i^T a_j)q_i$：首步 $\operatorname{fl}(\|a_1\|_2)=\operatorname{fl}(\sqrt{1+\varepsilon^2})=1$，故 $q_1\approx a_1$；第二步 $a_2 - (q_1^T a_2)q_1 = \varepsilon(e_3-e_2)$，归一化得 $q_2\approx \frac{e_3-e_2}{\sqrt{2}}$；第三步计算 $q_2^T a_3$ 时，因 $a_3=e_1+\varepsilon e_4$ 与 $q_2$ 精确正交，$q_2^T a_3 = 0$，于是 $r_3 = a_3 - (q_1^T a_3)q_1 = \varepsilon(e_4-e_2)$，归一化得 $q_3\approx \frac{e_4-e_2}{\sqrt{2}}$。结果 $|q_2^T q_3|\approx \mathbf{0.5}$，正交性严重丧失。
> - **修正 Gram–Schmidt**（MGS）在减去 $q_1$ 分量后，改对*剩余向量* $r_3^{(1)}=a_3-(q_1^T a_3)q_1=\varepsilon(e_4-e_2)$ 再与 $q_2$ 作内积，立即检出非零重叠 $\varepsilon/\sqrt{2}$ 并将其消去，从而将正交误差压回 $O(\kappa(A)u)\approx 10^{-8}$；而第 2 章的 Householder QR 更可无条件保证 $\|Q^TQ-I\|=O(u)\approx 10^{-16}$。

### 1.1.1 混合精度算术、三精度迭代精化与区间算术

现代加速器（如张量核心）在低精度浮点格式（如半精度 `binary16`，$u_f \approx 4.88\times 10^{-4}$；或单精度 `binary32`，$u_f \approx 5.96\times 10^{-8}$）上的算术吞吐量与访存带宽远高于双精度。如何在低精度下执行占主导的 $O(n^3)$ 矩阵分解，同时仍将线性系统 $Ax=b$ 的最终解恢复至双精度，正是混合精度迭代精化的核心目标；而当科学计算要求对浮点误差提供可证明的严格数学包络时，则需借助定向舍入建立区间算术。

> [!NOTE] 定义 1.6（三精度迭代精化与 GMRES-IR）
> 设非奇异线性系统 $Ax=b$（$A\in{\mathbb{R}}^{n\times n}$）配置三种递增的浮点精度，其单位舍入满足 $u_f \ge u \ge u_r$（典型如 $u_f \gg u \gg u_r$）：**分解精度**（factorization precision）$u_f$、**工作精度**（working precision）$u$ 与**残差精度**（residual precision）$u_r$。
>
> 1. **三精度迭代精化**（three-precision iterative refinement）：先在低精度 $u_f$ 下计算部分选主元分解 $PA \approx \widehat{L}\widehat{U}$ 并求初解 $x_0$；随后对 $k=0,1,\dots$ 依次执行：
>
> $$
> \begin{aligned}
> r_k &= \operatorname{fl}_{u_r}(b - A x_k), && \text{（高精度 $u_r$ 计算残差）} \\
>     A d_k &= r_k, && \text{（工作精度 $u$ 下借助 $\widehat{L},\widehat{U}$ 求校正量 $d_k$）} \\
>     x_{k+1} &= \operatorname{fl}_u(x_k + d_k). && \text{（工作精度 $u$ 更新解）}
> \end{aligned}
> $$
> 2. **标准 LU-IR 与 GMRES-IR**：若将低精度三角因子 $\widehat{L},\widehat{U}$ 提升至工作精度 $u$ 并直接执行三角回代求得 $\widehat{d}_k \approx \widehat{U}^{-1}\widehat{L}^{-1}P r_k$，称为标准 LU-IR；若改以 $M \coloneqq \widehat{U}^{-1}\widehat{L}^{-1}P$ 作左预条件子，在工作精度 $u$ 下对预条件系统 $MA d_k = M r_k$ 运行第 3 章的重启 GMRES，且 $M$ 的作用通过工作精度三角回代完成，则称为 **GMRES-IR**。

> [!IMPORTANT] 命题 1.7（三精度迭代精化与 GMRES-IR 的收敛与误差界）
> 设低精度分解满足 $\widehat{L}\widehat{U} = PA + \Delta A$，其中 $\|\Delta A\|_\infty \le c_n u_f \|A\|_\infty$，且分解增长受控，使得工作精度 $u$ 下的三角回代满足 $(\widehat{L}+\Delta L_k)(\widehat{U}+\Delta U_k)\widehat{d}_k = P r_k$，其等价扰动 $F_k \coloneqq \widehat{L}\Delta U_k + \Delta L_k\widehat{U} + \Delta L_k\Delta U_k$ 满足 $\|F_k\|_\infty \le c'_n u \|A\|_\infty$；记 $\tilde{c}_n \coloneqq c_n + c'_n$（$c_n, c'_n$ 为仅与维度温和相关的常数），$\kappa_\infty(A) \coloneqq \|A\|_\infty \|A^{-1}\|_\infty$。
>
> 1. **标准 LU-IR 收缩条件**：令第 $k$ 步有效误差放大矩阵 $G_k \coloneqq (\widehat{L}\widehat{U}+F_k)^{-1}(\Delta A+F_k)$，对应精确回代情形的理想放大矩阵记为 $G \coloneqq (\widehat{L}\widehat{U})^{-1}\Delta A$。当条件数满足 $\tilde{c}_n \kappa_\infty(A) u_f < \frac{1}{2}$ 时，对所有 $k$ 一致成立 $\|G_k\|_\infty \le \frac{\tilde{c}_n \kappa_\infty(A) u_f}{1 - \tilde{c}_n \kappa_\infty(A) u_f} < 1$，标准三精度 LU-IR 线性收敛，极限相对前向误差满足
>
> $$
> \frac{\|\widehat{x} - x\|_\infty}{\|x\|_\infty}
>     = O\bigl(u + \kappa_\infty(A)\, u_r\bigr), \tag{1.4}
> $$
>
>   且范数意义下的相对后向误差 $\frac{\|b - A\widehat{x}\|_\infty}{\|A\|_\infty\|\widehat{x}\|_\infty + \|b\|_\infty}$ 降至工作精度 $O(u)$。特别地，取 $u_r = u^2$ 时，在整个收敛区间 $\tilde{c}_n \kappa_\infty(A) u_f < \frac{1}{2}$ 内均有 $\kappa_\infty(A) u_r = \kappa_\infty(A) u^2 \le \kappa_\infty(A) u_f u < \frac{u}{2\tilde{c}_n} = O(u)$，前向误差仍可收敛至工作精度 $O(u)$；在经典二精度分解 $u_f = u$ 下，这涵盖接近 $(2\tilde{c}_n u)^{-1}$ 的病态条件数。
> 2. **GMRES-IR 的条件数放宽机制**：在 GMRES-IR 中，无需单步矩阵 $G_k$ 严格按范数压缩。设存在与 $A$ 无关的常数 $\theta\in(0,1)$ 使 $c_n \kappa_\infty(A) u_f \le \theta < 1$，则预条件算子 $MA = (I + A^{-1}P^T\Delta A)^{-1}$ 非奇异，条件数一致受控于 $\kappa_\infty(MA) \le \frac{1+\theta}{1-\theta}$，且其全部特征值落于严格远离原点的闭圆盘 $\bigl|z - \frac{1}{1-\theta^2}\bigr| \le \frac{\theta}{1-\theta^2}$ 内。此时工作精度 GMRES 对预条件系统 $MA d_k = M r_k$ 求解至足够残差精度后，即可保持极限后向误差 $O(u)$ 与极限前向误差界 (1.4)。进一步地，若 $A$ 仅含少数孤立小奇异值且低精度因子保持非奇异，GMRES 可自适应消去对应的孤立误差模态；Carson–Higham 与 Higham–Mary 的精细分析表明，当高精度 $u_r = u^2$ 同时用于预条件矩阵-向量乘时，条件数容忍范围可进一步放宽至 $\kappa_\infty(A) \ll u_f^{-1} u^{-1/2}$。因此当 $u_f$ 取半精度、$u$ 取双精度、$u_r$ 取四倍精度时，可在 $O(n^3)$ 主导开销全部落于半精度的前提下，稳定求解条件数接近 $u_f^{-1}$ 甚至更高量级的线性系统。

**证明.** (1) 记第 $k$ 步综合扰动 $\Delta A_k \coloneqq \Delta A + F_k$，由 $u \le u_f$ 知 $\|\Delta A_k\|_\infty \le (c_n u_f + c'_n u)\|A\|_\infty \le \tilde{c}_n u_f \|A\|_\infty$。于是 $\widehat{L}\widehat{U} + F_k = PA + \Delta A_k = PA(I + A^{-1}P^T \Delta A_k)$，且 $\|A^{-1}P^T \Delta A_k\|_\infty \le \tilde{c}_n \kappa_\infty(A) u_f < \frac{1}{2}$。按 Neumann 级数引理可知 $\widehat{L}\widehat{U} + F_k$ 非奇异，满足 $\|(\widehat{L}\widehat{U} + F_k)^{-1}\|_\infty \le \frac{\|A^{-1}\|_\infty}{1 - \tilde{c}_n \kappa_\infty(A) u_f} < 2\|A^{-1}\|_\infty$，并且

$$
\|G_k\|_\infty
  = \bigl\|(I + A^{-1}P^T\Delta A_k)^{-1} A^{-1}P^T\Delta A_k\bigr\|_\infty
  \le \frac{\tilde{c}_n \kappa_\infty(A) u_f}{1 - \tilde{c}_n \kappa_\infty(A) u_f} < 1.
$$

在每步迭代中，精度 $u_r$ 下的残差满足 $r_k = A e_k + \delta r_k$，其中 $e_k \coloneqq x - x_k$，舍入项满足 $\|\delta r_k\|_\infty \le \gamma_{n+1}^{(r)}(\|b\|_\infty + \|A\|_\infty\|x_k\|_\infty)$。将 $PA = \widehat{L}\widehat{U} + F_k - \Delta A_k$ 代入工作精度三角回代方程 $(\widehat{L}\widehat{U} + F_k)\widehat{d}_k = P r_k = PA e_k + P \delta r_k$，两端左乘 $(\widehat{L}\widehat{U} + F_k)^{-1}$ 得

$$
\widehat{d}_k = e_k - G_k e_k + (\widehat{L}\widehat{U} + F_k)^{-1} P \delta r_k,
$$

可见三角回代舍入误差 $\delta d_k \coloneqq \widehat{d}_k - (\widehat{L}\widehat{U})^{-1} P r_k$ 已精确吸收进矩阵扰动 $F_k$ 中，仅把收缩矩阵由 $G$ 微扰为 $G_k$，而不会引入 $O(\kappa_\infty(A)u\|x\|_\infty)$ 阶的强迫底噪。将其代入更新式 $x_{k+1} = x_k + \widehat{d}_k + \delta x_k$（其中加法舍入满足 $\|\delta x_k\|_\infty \le u(\|x_k\|_\infty + \|\widehat{d}_k\|_\infty)$），即得误差递推

$$
e_{k+1} = G_k e_k - (\widehat{L}\widehat{U} + F_k)^{-1} P \delta r_k - \delta x_k.
$$

由于 $\|G_k\|_\infty \le q < 1$ 一致成立，线性递推稳定收缩，极限误差由强迫项范数控制：残差舍入项经 $\|(\widehat{L}\widehat{U} + F_k)^{-1}\|_\infty < 2\|A^{-1}\|_\infty$ 放大为 $O(\kappa_\infty(A) u_r \|x\|_\infty)$，最终加法舍入项为 $O(u\|x\|_\infty)$，由此立得前向误差界 (1.4)。

为证明后向误差降至 $O(u)$，对上述误差递推两端左乘 $A$ 以追踪真实残差 $r_k^{\mathrm{true}} \coloneqq b - A x_k = A e_k$。由 $\widehat{L}\widehat{U} + F_k = (I + \Delta A_k A^{-1} P^T)PA$ 可得 $A(\widehat{L}\widehat{U} + F_k)^{-1} = P^T(I + \Delta A_k A^{-1} P^T)^{-1}$，进而

$$
r_{k+1}^{\mathrm{true}}
  = H_k r_k^{\mathrm{true}}
    - P^T(I + \Delta A_k A^{-1} P^T)^{-1} P \delta r_k
    - A \delta x_k,
$$

其中 $H_k \coloneqq A G_k A^{-1} = P^T(I + \Delta A_k A^{-1} P^T)^{-1}\Delta A_k A^{-1}$。因为 $\|\Delta A_k A^{-1}\|_\infty \le \tilde{c}_n \kappa_\infty(A) u_f < \frac{1}{2}$，同样有 $\|H_k\|_\infty \le \frac{\tilde{c}_n \kappa_\infty(A) u_f}{1 - \tilde{c}_n \kappa_\infty(A) u_f} < 1$ 与 $\|(I + \Delta A_k A^{-1} P^T)^{-1}\|_\infty < 2$。此时两项强迫项均不受 $\kappa_\infty(A)$ 放大，范数之和为 $O\bigl((u_r + u)(\|A\|_\infty\|x_k\|_\infty + \|b\|_\infty)\bigr)$。由于 $u_r \le u$ 且 $c_n \kappa_\infty(A) u_r < \frac{1}{2}$ 保证收敛解 $\widehat{x}$ 与真解 $x$ 同量级，迭代收敛后必有 $\|b - A\widehat{x}\|_\infty = O\bigl(u(\|A\|_\infty\|\widehat{x}\|_\infty + \|b\|_\infty)\bigr)$。取单位向量 $z \coloneqq \operatorname{sign}(\widehat{x}_j) e_j$（其中 $|\widehat{x}_j| = \|\widehat{x}\|_\infty$），令 $\eta \coloneqq \frac{\|b - A\widehat{x}\|_\infty}{\|A\|_\infty\|\widehat{x}\|_\infty + \|b\|_\infty}$，并构造 $\Delta A_{\mathrm{bwd}} \coloneqq \frac{\|A\|_\infty}{\|A\|_\infty\|\widehat{x}\|_\infty + \|b\|_\infty}(b - A\widehat{x}) z^T$ 与 $\Delta b_{\mathrm{bwd}} \coloneqq -\frac{\|b\|_\infty}{\|A\|_\infty\|\widehat{x}\|_\infty + \|b\|_\infty}(b - A\widehat{x})$，即精确满足 $(A + \Delta A_{\mathrm{bwd}})\widehat{x} = b + \Delta b_{\mathrm{bwd}}$ 且 $\max\bigl(\frac{\|\Delta A_{\mathrm{bwd}}\|_\infty}{\|A\|_\infty},\, \frac{\|\Delta b_{\mathrm{bwd}}\|_\infty}{\|b\|_\infty}\bigr) = \eta = O(u)$。

(2) 令 $E \coloneqq A^{-1} P^T \Delta A$，已知 $\|E\|_\infty \le c_n\kappa_\infty(A) u_f \le \theta < 1$。由 Neumann 级数知 $I + E$ 与预条件算子 $MA = (I + E)^{-1}$ 均非奇异，且 $\|(MA)^{-1}\|_\infty = \|I + E\|_\infty \le 1 + \theta$、$\|MA\|_\infty \le (1 - \theta)^{-1}$，因此 $\kappa_\infty(MA) \le \frac{1+\theta}{1-\theta}$ 一致有界。对 $MA$ 的任意特征值 $\lambda$，$\lambda^{-1}$ 为 $I + E$ 的特征值，故 $|\lambda^{-1} - 1| \le \rho(E) \le \|E\|_\infty \le \theta$。展开 $|1 - \lambda|^2 \le \theta^2 |\lambda|^2$ 并配方即得

$$
\left|\lambda - \frac{1}{1 - \theta^2}\right| \le \frac{\theta}{1 - \theta^2},
$$

表明 $MA$ 的全部特征值位于严格远离原点的有界右半平面圆盘内；这一界依赖常数 $\theta$ 与 $1$ 保持严格分离，若 $\theta \to 1^-$，圆盘半径与 $\kappa_\infty(MA)$ 均可能无界发散。当 $\tilde{c}_n\kappa_\infty(A)u_f \in [\frac{1}{2}, 1)$ 时，标准 LU-IR 的范数收缩充分条件 $\|G_k\|_\infty < 1$ 不再成立；尽管 $\|G\|_\infty \ge 1$ 本身并不必然排除线性收敛（只要谱半径 $\rho(G) < 1$ 迭代仍可收敛），一旦谱半径达到 $\rho(G) \ge 1$，固定点迭代 LU-IR 即必然发散。相比之下，GMRES 不依赖 $\|I - MA\|_\infty < 1$，而是借助在 $MA$ 谱上自适应极小化的 Krylov 多项式（第 3 章）求解预条件校正系统 $MA d_k = M r_k$，从而在更宽的条件数范围内保持与 (1) 相同的前向与后向极限精度界。 $\blacksquare$

迭代精化致力于将点估计逼近真值，而**验证数值计算**（validated numerics）则反其道而行之：通过维护实数集合的严谨上下界，在有限精度计算机上输出具有数学证明效力的确定性包含区间。

> [!NOTE] 定义 1.8（定向舍入、区间算术与包含单调性）
> 记实闭区间集合为 $\mathbb{IR} \coloneqq \{[\underline{x},\overline{x}] : \underline{x}\le\overline{x},\ \underline{x},\overline{x}\in{\mathbb{R}}\}$，区间 $\mathbf{x}=[\underline{x},\overline{x}]$ 的**宽度**（width）为 $w(\mathbf{x})\coloneqq \overline{x}-\underline{x}$，中点为 $m(\mathbf{x})\coloneqq\frac{1}{2}(\underline{x}+\overline{x})$。
>
> 1. **定向舍入**（directed rounding）：IEEE 754 标准除最近舍入外，还规定向下舍入 $\operatorname{fl}_{\nabla}(x)$（不大于 $x$ 的最大浮点数）与向上舍入 $\operatorname{fl}_{\triangle}(x)$（不小于 $x$ 的最小浮点数），恒满足 $\operatorname{fl}_{\nabla}(x)\le x \le \operatorname{fl}_{\triangle}(x)$。
> 2. **区间算术**（interval arithmetic）：对 $\mathbf{x}=[\underline{x},\overline{x}],\ \mathbf{y}=[\underline{y},\overline{y}]\in\mathbb{IR}$ 与 $\circ\in\{+,-,\times,\div\}$（除法要求 $0\notin\mathbf{y}$），定义精确集合运算 $\mathbf{x}\circ\mathbf{y}\coloneqq\{x\circ y : x\in\mathbf{x},\ y\in\mathbf{y}\}$。由端点单调性可直接以端点计算：
>
> $$
> \begin{aligned}
> \mathbf{x} + \mathbf{y} &= [\underline{x}+\underline{y},\ \overline{x}+\overline{y}], &
>     \mathbf{x} - \mathbf{y} &= [\underline{x}-\overline{y},\ \overline{x}-\underline{y}], \\
>     \mathbf{x}\times\mathbf{y} &= [\min S,\ \max S], &
>     S &\coloneqq \{\underline{x}\underline{y},\ \underline{x}\overline{y},\ \overline{x}\underline{y},\ \overline{x}\overline{y}\},
> \end{aligned}
> $$
>
>   以及 $\mathbf{x}/\mathbf{y} = \mathbf{x}\times[1/\overline{y},\, 1/\underline{y}]$。在浮点实现中对左端点施以 $\operatorname{fl}_{\nabla}$、对右端点施以 $\operatorname{fl}_{\triangle}$（**外向舍入**，outward rounding），保证机器区间恒包含精确集合运算结果。
> 3. **自然区间扩张与包含单调性**：将有理函数或基本初等函数表达式 $f(x)$ 中的实变量与实算子替换为对应区间与区间算子所得映射 $F:\mathbb{IR}\to\mathbb{IR}$ 称为**自然区间扩张**（natural interval extension）。区间四则运算与单调初等函数均满足**包含单调性**（inclusion isotonicity）：若 $\mathbf{x}\subseteq\mathbf{x}'$ 且 $\mathbf{y}\subseteq\mathbf{y}'$，则 $\mathbf{x}\circ\mathbf{y}\subseteq\mathbf{x}'\circ\mathbf{y}'$。

区间算术需注意**变量依赖性膨胀**（dependency problem）：自然区间扩张将表达式中多次出现的同一变量视作彼此独立，例如对 $\mathbf{x}=[-1,1]$ 有 $\mathbf{x}-\mathbf{x}=[-2,2]\supsetneq\{0\}$。通过改写为中点展开（中心形式）或结合导数包络，可显著抑制宽度膨胀并实现严格求根认证。

> [!IMPORTANT] 命题 1.9（区间包含基本定理与区间 Newton 算子）
> 1. **包含基本定理**：若 $F$ 是函数 $f$ 由满足包含单调性的基本区间算子复合而成的自然区间扩张（且求值过程无除零等定义域越界），则对任意 $\mathbf{x}\in\mathbb{IR}$ 有 $f(\mathbf{x}) \coloneqq \{f(x): x\in\mathbf{x}\} \subseteq F(\mathbf{x})$。
> 2. **区间 Newton 算子与严格存在唯一性认证**：设 $f:\mathbf{x}\to{\mathbb{R}}$ 连续可微，$F'(\mathbf{x})\in\mathbb{IR}$ 为导数像集的区间包络（$f'(\mathbf{x})\subseteq F'(\mathbf{x})$）且满足 $0\notin F'(\mathbf{x})$。取中点 $m = m(\mathbf{x})$，定义**区间 Newton 算子**（interval Newton operator）
>
> $$
> N(\mathbf{x}) \coloneqq m - \frac{f(m)}{F'(\mathbf{x})}. \tag{1.5}
> $$
>
>   则：(a) $f$ 在 $\mathbf{x}$ 中的任意零点 $x^*$ 必满足 $x^*\in N(\mathbf{x})$，故若 $N(\mathbf{x})\cap\mathbf{x}=\emptyset$，则严格证明 $f$ 在 $\mathbf{x}$ 内无根；(b) 若 $N(\mathbf{x})\subseteq\mathbf{x}$，则 $f$ 在 $\mathbf{x}$ 内存在*唯一*零点 $x^*$ 且 $x^*\in N(\mathbf{x})$；(c) 在 (b) 的条件下（初区间 $\mathbf{x}_0$ 满足 $N(\mathbf{x}_0)\subseteq\mathbf{x}_0$），若包含单调的导数包络 $F'$ 满足宽度 Lipschitz 界 $w(F'(\mathbf{y}))\le C\,w(\mathbf{y})$（$\forall\mathbf{y}\subseteq\mathbf{x}_0$），则区间 Newton 迭代 $\mathbf{x}_{k+1} \coloneqq N(\mathbf{x}_k)\cap\mathbf{x}_k$ 的区间宽度二次收敛至零：$w(\mathbf{x}_{k+1}) = O\bigl(w(\mathbf{x}_k)^2\bigr)$。

**证明.** (1) 对表达式的计算图深度作结构归纳：对任意 $x\in\mathbf{x}$，退化点区间 $[x,x]\subseteq\mathbf{x}$。由每个基本算子的包含单调性归纳得 $f(x)\in F([x,x])\subseteq F(\mathbf{x})$，取遍 $x\in\mathbf{x}$ 即得 $f(\mathbf{x})\subseteq F(\mathbf{x})$。

(2) 对 (a)，设 $x^*\in\mathbf{x}$ 且 $f(x^*)=0$。由中值定理，存在 $\xi\in\mathbf{x}$ 使 $f(m) = f(m)-f(x^*) = f'(\xi)(m - x^*)$。因 $f'(\xi)\in F'(\mathbf{x})$ 且 $0\notin F'(\mathbf{x})$，故 $x^* = m - \frac{f(m)}{f'(\xi)} \in m - \frac{f(m)}{F'(\mathbf{x})} = N(\mathbf{x})$。

对 (b)，不妨设 $F'(\mathbf{x}) = [a,b]$ 且 $0 < a \le b$（$b<0$ 情形对 $-f$ 同样适用）。此时对所有 $t\in\mathbf{x}$ 有 $f'(t)\ge a > 0$，故 $f$ 在 $\mathbf{x}$ 上严格单调递增，零点至多一个。若 $f(m)=0$ 则结论平凡。若 $f(m)>0$，则 $N(\mathbf{x}) = [m - f(m)/a,\ m - f(m)/b]$；由 $N(\mathbf{x})\subseteq[\underline{x},\overline{x}]$ 得 $m - f(m)/a \ge \underline{x}$，即 $a(m-\underline{x})\ge f(m)$。由中值定理存在 $\xi_1\in(\underline{x},m)$ 使

$$
f(\underline{x}) = f(m) - f'(\xi_1)(m - \underline{x}) \le f(m) - a(m - \underline{x}) \le 0 < f(m).
$$

若 $f(m)<0$，同理 $m - f(m)/a \le \overline{x}$ 蕴含 $f(\overline{x}) \ge f(m) + a(\overline{x}-m) \ge 0 > f(m)$。由介值定理必存在零点 $x^*\in\mathbf{x}$，结合严格单调性与 (a) 即得 $x^*$ 唯一且 $x^*\in N(\mathbf{x})$。

对 (c)，由包含单调性与 (a) 归纳可知 $x^*\in\mathbf{x}_{k+1}\subseteq\mathbf{x}_k$ 且 $F'(\mathbf{x}_k) = [a_k, b_k]\subseteq [a,b]$（$a>0$）。若 $f(m_k)=0$ 则 $w(\mathbf{x}_{k+1})=0$；否则因 $0\notin F'(\mathbf{x}_k)$，$N(\mathbf{x}_k)$ 严格位于中点 $m_k$ 的单侧，故 $\mathbf{x}_{k+1}=N(\mathbf{x}_k)\cap\mathbf{x}_k$ 必满足折半收缩 $w(\mathbf{x}_{k+1})\le \frac{1}{2}w(\mathbf{x}_k)\to 0$。进一步，由 $x^*\in\mathbf{x}_k$ 知 $|f(m_k)| = |f(m_k)-f(x^*)| \le b|m_k - x^*| \le \frac{b}{2} w(\mathbf{x}_k)$，计算 $N(\mathbf{x}_k)$ 的宽度：

$$
w\bigl(N(\mathbf{x}_k)\bigr)
  = |f(m_k)|\left(\frac{1}{a_k} - \frac{1}{b_k}\right)
  = |f(m_k)|\,\frac{w\bigl(F'(\mathbf{x}_k)\bigr)}{a_k b_k}
  \le \frac{b C}{2 a^2}\,w(\mathbf{x}_k)^2.
$$

结合 $\mathbf{x}_{k+1}\subseteq N(\mathbf{x}_k)$ 与 $w(\mathbf{x}_k)\to 0$，即证区间宽度二次收敛至零：$w(\mathbf{x}_{k+1}) = O\bigl(w(\mathbf{x}_k)^2\bigr)$，证毕。 $\blacksquare$

## 1.2 计算图上的前向模式（JVP）与反向模式（VJP）自动微分

数值求导长期存在三种思路：有限差分、符号微分与自动微分（AD）。中心差分 $\frac{f(x+hv)-f(x-hv)}{2h}$ 同时承受截断误差 $O(h^2)$ 与相消舍入误差 $O(u/h)$，两者平衡于 $h\sim u^{1/3}\approx 6\times 10^{-6}$，即便在双精度下也仅能达到约 $u^{2/3}\approx 10^{-11}$ 的精度，且求 $n$ 维梯度需 $O(n)$ 次函数求值；符号微分则在复合函数下易引发表达式指数膨胀。自动微分既非近似差分，也非展开单一闭式表达式，而是直接对程序执行的有向无环计算图逐节点应用精确链式法则。

> [!NOTE] 定义 1.10（计算图、对偶数环与前向/反向模式 AD）
> 设可微映射 $f:{\mathbb{R}}^n\to{\mathbb{R}}^m$ 由一个有向无环图（DAG）程序表达：输入节点为 $v_{1-n},\dots,v_0$（对应 $x_1,\dots,x_n$），中间及输出节点依次按拓扑序计算 $v_k = \varphi_k\bigl((v_j)_{j\in\mathrm{Pa}(k)}\bigr)$（$k=1,\dots,L$），其中每个 $\varphi_k$ 为已知偏导的基本原语（加、乘、初等函数或矩阵算子），最后 $m$ 个节点输出 $y = f(x)$。
>
> 1. **对偶数环与前向模式**（JVP）：构造交换代数 ${\mathbb{R}}[\varepsilon]/(\varepsilon^2)$（即满足 $\varepsilon^2=0$ 的形式元 $\varepsilon$，运算 $(a+b\varepsilon)(c+d\varepsilon)=ac+(ad+bc)\varepsilon$）。沿给定切方向 $\dot{x}=v\in{\mathbb{R}}^n$ 初始化 $\dot{v}_{i-n}=v_i$，按前向拓扑序同步递推切量
>
> $$
> \dot{v}_k = \sum_{j\in\mathrm{Pa}(k)} \frac{\partial \varphi_k}{\partial v_j}\,\dot{v}_j,
>     \qquad k=1,\dots,L.
> $$
>
>   终点输出的切量即**Jacobian 向量积**（JVP）$J_f(x)v$。
> 2. **伴随量与反向模式**（VJP）：给定输出余向量 $\bar{y}=w\in{\mathbb{R}}^m$，记目标标量 $\psi(x)\coloneqq w^T f(x)$。在完成前向求值并记录中间值（称为**磁带**，tape）后，设定初始伴随量 $\bar{v}_j^{(0)} \coloneqq w_r$（若 $j = L-m+r,\ 1\le r\le m$），其余节点 $\bar{v}_j^{(0)} \coloneqq 0$，置 $\bar{v}_j \leftarrow \bar{v}_j^{(0)}$，按*逆拓扑序* $k=L,\dots,1$ 累加伴随量（称为**伴随回扫**）：
>
> $$
> \bar{v}_j \;\mathrel{+}=\; \bar{v}_k\,\frac{\partial \varphi_k}{\partial v_j},
>     \qquad \forall j\in\mathrm{Pa}(k), \tag{1.6}
> $$
>
>   等价地对所有节点 $j$ 均有 $\bar{v}_j = \bar{v}_j^{(0)} + \sum_{k\in\mathrm{Ch}(j)} \bar{v}_k \frac{\partial \varphi_k}{\partial v_j}$。回扫结束时，输入节点的伴随向量 $(\bar{v}_{1-n},\dots,\bar{v}_0)^T$ 恰为**向量 Jacobian 积**（VJP）$J_f(x)^T w$。

从微分几何观点（卷五·第 1 章）看，前向模式实现的是切映射推前 $\mathrm{d} f_x:T_x{\mathbb{R}}^n\to T_{f(x)}{\mathbb{R}}^m$，反向模式实现的则是余切映射拉回 $\mathrm{d} f_x^*: T_{f(x)}^*{\mathbb{R}}^m\to T_x^*{\mathbb{R}}^n$，二者通过自然配对构成线性伴随对偶：

```mermaid
flowchart LR
    n0_0["T_xR^n"]
    n0_1["T_yR^m"]
    n1_0["T_x^*R^n"]
    n1_1["T_y^*R^m"]
    n0_0 -->|"JVP:  J_f(x)"| n0_1
    n1_1 -->|"VJP:  J_f(x)^T"| n1_0
```

> [!IMPORTANT] 命题 1.11（前向/反向模式精确性、点积检验与 Hessian 向量积）
> 在定义 1.10 的计算图设定下（所有原语 $\varphi_k$ 在求值点邻域 $C^1$）：
>
> 1. 前向模式输出精确等于 $J_f(x)v$；反向模式输出精确等于 $J_f(x)^T w$。
> 2. 对任意 $v\in{\mathbb{R}}^n, w\in{\mathbb{R}}^m$，两套模式必满足**点积一致性检验**
>
> $$
> \bigl\langle w,\, \mathrm{JVP}_f(x; v)\bigr\rangle
>     = \bigl\langle \mathrm{VJP}_f(x; w),\, v\bigr\rangle.
> $$
> 3. 若 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 为 $C^2$ 标量函数，令 $g(x)\coloneqq\mathrm{VJP}_f(x; 1)=\nabla f(x)$，再对梯度程序 $g$ 沿方向 $v$ 运行一次前向模式（**前向套反向**，Forward-over-Reverse），即以与单次梯度同阶的代价得到精确 **Hessian 向量积** $\nabla^2 f(x)\,v$，无须显式构造 $n\times n$ Hessian 矩阵。

**证明.** (1) 前向模式对拓扑序号 $k$ 归纳：假设所有 $j<k$ 均满足 $\dot{v}_j = D v_j(x)v$，则链式法则给出 $D v_k(x)v = \sum_{j\in\mathrm{Pa}(k)} \frac{\partial\varphi_k}{\partial v_j} D v_j(x)v = \dot{v}_k$。反向模式按逆拓扑序从 $j=L$ 向下强归纳：假设对所有满足 $k>j$ 的节点 $k$ 已有 $\bar{v}_k = \frac{\partial\psi}{\partial v_k}$（即把 $v_k$ 视作自变量变动时对最终标量 $\psi$ 的总偏导；$j=L$ 时前提空真）。因为 $v_j$ 对 $\psi$ 的影响由其直接输出权重 $\bar{v}_j^{(0)}$ 与直接子节点集 $\mathrm{Ch}(j)$ 共同传导，多元链式法则给出

$$
\begin{aligned}
\frac{\partial \psi}{\partial v_j}
  &= \bar{v}_j^{(0)} + \sum_{k\in\mathrm{Ch}(j)} \frac{\partial\psi}{\partial v_k}\frac{\partial\varphi_k}{\partial v_j} \\
  &= \bar{v}_j^{(0)} + \sum_{k\in\mathrm{Ch}(j)} \bar{v}_k \frac{\partial\varphi_k}{\partial v_j}
   = \bar{v}_j.
\end{aligned}
$$

归纳至输入节点即得 $\bar{v}_{i-n} = \frac{\partial (w^T f)}{\partial x_i} = (J_f(x)^T w)_i$。

(2) 与 (3) 均由线性伴随恒等式 $\langle w, J_f v\rangle = \langle J_f^T w, v\rangle$ 及 $J_{\nabla f}(x) = \nabla^2 f(x)$ 直接得出。 $\blacksquare$

反向模式适用于大规模参数优化与深度学习，其理论基础是下面的复杂度定理：求全部 $n$ 个偏导数的总算术工作量与输入维数 $n$ 无关。

> [!IMPORTANT] 定理 1.12（廉价梯度原理（Baur–Strassen 定理））
> 设 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 可由含 $S$ 个二元算术门（加、减、乘、除）的算术计算图求值。则存在计算值与完整梯度 $(f(x),\nabla f(x))\in{\mathbb{R}}^{n+1}$ 的算术计算图，其总运算次数不超过 $5S$（更一般地，对一般基本原语 DAG，若每类原语的局部偏导求值与乘加开销不超过原语自身的常数倍 $c_0$，则反向模式求 $\nabla f(x)$ 的总时间不超过前向求值的 $(1+c_0)$ 倍，与输入维数 $n$ 无关）。

**证明.** 沿拓扑序 $k=1,\dots,S$ 追踪前向计算图的每个门 $v_k = \varphi_k(v_a, v_b)$（总计 $S$ 次运算）。在反向回扫中，每个节点 $k$ 按 (1.6) 仅须更新其至多两个父节点 $a,b$ 的伴随量：

- 若 $v_k = v_a \pm v_b$，则局部偏导为 $\pm 1$，更新 $\bar{v}_a \mathrel{+}= \bar{v}_k$、$\bar{v}_b \mathrel{+}= \pm\bar{v}_k$ 共耗 $2$ 次加/减法；
- 若 $v_k = v_a \cdot v_b$，则更新 $\bar{v}_a \mathrel{+}= \bar{v}_k v_b$、$\bar{v}_b \mathrel{+}= \bar{v}_k v_a$ 共耗 $2$ 次乘法与 $2$ 次加法（共 $4$ 次运算）；
- 若 $v_k = v_a / v_b$，前向先算倒数或直接算 $t = \bar{v}_k / v_b$，更新 $\bar{v}_a \mathrel{+}= t$ 与 $\bar{v}_b \mathrel{+}= -t v_k$，共耗 $1$ 次除法、$1$ 次乘法与 $2$ 次加/减法（共 $4$ 次运算）。

由此可见，无论哪个门，反向阶段每个前向门最多引入 $4$ 次额外算术运算。连同前向求值本身的 $S$ 次运算，总运算次数严格不超过 $S + 4S = 5S$（且每个输入节点至多被作为父节点累加，无需再额外遍历维数 $n$）。 $\blacksquare$

反向模式的代价并不在时间而在**内存**：计算局部偏导 $\frac{\partial\varphi_k}{\partial v_j}$ 往往需要保留前向中间值 $v_j$（如乘法 $v_a v_b$），因此朴素反向模式需保存整个前向磁带，其额外存储量与计算图中所有中间节点值的总大小同阶。对标量算术门构成的 $L$ 节点图，该存储量为 $O(L)$；对由 $D$ 层网络或 $D$ 个时间步串联而成、每步状态大小为 $W$ 的顺序链式计算，前向磁带存储量为 $O(D\cdot W)$。当链长 $D$ 极大时，可采用**检查点重算**（checkpointing）：沿顺序链仅缓存 $O(\sqrt{D})$ 个分段状态检查点，回扫至某段时从该段检查点重新前向演进，即可把内存降至 $O(\sqrt{D}\cdot W)$ 而仅增加约一倍前向时间；更优的二项树排布则可将链式内存压至 $O(W\log D)$，代价为 $O(\log D)$ 次额外前向演进。对于非链式的一般宽浅有向无环图，内存开销由中间状态宽度与图割宽决定，不能简单按总节点数的平方根压缩。此外，自动微分虽彻底消除了有限差分的截断误差，但导数计算图中的浮点运算仍受舍入误差与导数问题自身条件数制约，并非在任何病态表达式上都能无条件达到 $O(u)$ 相对前向精度。表 1.1 汇总了四类求导范式的量化对比，记标量输出 $f:{\mathbb{R}}^n\to{\mathbb{R}}$ 的单次前向时间为 $T$，前向活跃状态大小为 $W$，磁带总存储量为 $M_{\mathrm{tape}}$。




**表 1.1：数值差分、符号微分、前向模式与反向模式 AD 的核心指标对比（$f:{\mathbb{R}}^n\to{\mathbb{R}}$）**


| 求导范式 | 梯度时间复杂度 | 额外内存 | 精度与主要局限 |
| --- | --- | --- | --- |
| 中心差分 | $2n\cdot T$ | $O(W)$ | $O(h^2)+O(u/h)$，最佳约 $u^{2/3}\approx 10^{-11}$ |
| 符号微分 | 表达式可指数膨胀 | 依赖化简 | 解析精确，但难处理循环与条件分支 |
| 前向 AD | $O(n\cdot T)$ | $O(W)$ | 无截断误差，仅含导数图舍入；适合 $n\ll m$ |
| 反向 AD | $\le 5T$（与 $n$ 无关） | $O(M_{\mathrm{tape}})$（链式可检查点降存） | 无截断误差，仅含导数图舍入；适合 $n\gg m$ |

## 1.3 隐函数微分与不动点、优化层的伴随求导

在物理仿真与可微优化中，状态变量 $z^*(\theta)\in{\mathbb{R}}^d$ 往往不是参数 $\theta\in{\mathbb{R}}^p$ 的显式复合，而是由非线性方程 $F(z^*,\theta)=0$、不动点方程 $z^*=T(z^*,\theta)$ 或最优性条件 $\nabla_z g(z^*,\theta)=0$ 隐式刻画。若直接把迭代求解器展开 $K$ 步再做反向 AD，不仅磁带内存随 $K$ 线性增长，还会受制于迭代截断与条件分支。借助卷三·第 3 章的隐函数定理，可直接基于收敛解求导而无需展开迭代历史。

> [!IMPORTANT] 定理 1.13（隐式层伴随微分定理）
> 设 $F:{\mathbb{R}}^d\times{\mathbb{R}}^p\to{\mathbb{R}}^d$ 与标量损失 $L:{\mathbb{R}}^d\times{\mathbb{R}}^p\to{\mathbb{R}}$ 在 $(z^*,\theta)$ 邻域内连续可微，满足 $F(z^*,\theta)=0$ 且偏 Jacobian 矩阵 $A \coloneqq \partial_z F(z^*,\theta)\in{\mathbb{R}}^{d\times d}$ 可逆。令 $B \coloneqq \partial_\theta F(z^*,\theta)\in{\mathbb{R}}^{d\times p}$，记总损失 $\ell(\theta) \coloneqq L(z^*(\theta),\theta)$。则：
>
> 1. 解映射 $\theta\mapsto z^*(\theta)$ 在 $\theta$ 邻域内唯一存在且 $C^1$，其 Jacobian 满足线性系统
>
> $$
> A\,\partial_\theta z^*(\theta) = -B.
> $$
> 2. 总损失关于参数的梯度可由**伴随线性系统**单次求解给出：先解 $d\times d$ 线性方程
>
> $$
> A^T \lambda = -\nabla_z L(z^*, \theta), \tag{1.7}
> $$
>
>   再按单次 VJP 合成最终梯度
>
> $$
> \nabla \ell(\theta) = \nabla_\theta L(z^*, \theta) + B^T \lambda. \tag{1.8}
> $$
> 3. 特别地，对不动点层 $z^* = T(z^*,\theta)$（取 $F(z,\theta)=z-T(z,\theta)$），当局部压缩系数 $\|\partial_z T(z^*,\theta)\|\le q < 1$ 时，$I-\partial_z T$ 由 Neumann 级数自动可逆，且伴随方程化为 $(I-\partial_z T)^T \mu = \nabla_z L$，$\nabla\ell(\theta)=\nabla_\theta L + (\partial_\theta T)^T\mu$（此处 $\mu=-\lambda$）。

**证明.** (1) 直接由卷三·第 3 章的隐函数定理保证 $z^*(\theta)$ 局部存在唯一且 $C^1$；对恒等式 $F(z^*(\theta),\theta)\equiv 0$ 两端关于 $\theta$ 求全微分，得 $A\,\partial_\theta z^* + B = 0$。

(2) 对 $\ell(\theta)=L(z^*(\theta),\theta)$ 应用链式法则并代入 $\partial_\theta z^* = -A^{-1}B$：

$$
\nabla \ell(\theta)
  = \nabla_\theta L + (\partial_\theta z^*)^T \nabla_z L
  = \nabla_\theta L - B^T A^{-T} \nabla_z L
  = \nabla_\theta L + B^T \lambda,
$$

其中 $\lambda \coloneqq -A^{-T}\nabla_z L$ 恰为 (1.7) 的唯一解。注意整个过程仅须知道收敛后的最终解 $z^*$，无需保存求解器的任何中间迭代轨迹，且当 $d$ 很大时，方程 (1.7) 只需用反向 AD 提供矩阵-向量乘 $v\mapsto A^T v$，交由第 3 章的 Krylov 迭代求解器（如 GMRES/CG）即可。

(3) 当 $F(z,\theta)=z-T(z,\theta)$ 时，$A = I-\partial_z T$、$B=-\partial_\theta T$。由 $\|\partial_z T\|\le q<1$，Neumann 级数 $\sum_{k=0}^\infty (\partial_z T)^k$ 绝对收敛且为 $A^{-1}$（同时满足 $\|A^{-1}\|\le \frac{1}{1-q}$）。令 $\mu=-\lambda$ 代入 (1.7) 与 (1.8) 即得结论。 $\blacksquare$

该定理对无约束极小化层 $z^*(\theta)=\operatorname*{arg\,min}_z g(z,\theta)$ 同样直接适用：取 $F(z,\theta)=\nabla_z g(z,\theta)=0$，则 $A=\nabla^2_{zz} g(z^*,\theta)$ 为对称正定 Hessian，伴随系统 $( \nabla^2_{zz} g )\lambda = -\nabla_z L$ 可直接用共轭梯度法高效求解。

那么，将不动点迭代 $z_{k+1}=T(z_k,\theta)$ 展开 $k$ 步直接做反向 AD（称为**展开求导**，unrolling），其导数与真实隐式导数 $\partial_\theta z^*$ 之间有多大偏差？下面的命题给出精确的收敛率刻画。

> [!IMPORTANT] 命题 1.14（展开求导与隐式导数的定量收敛比较）
> 设闭球 $\overline{B} \coloneqq \overline{B}_R(\bar{z})\subset{\mathbb{R}}^d$ 与参数开邻域 $\Theta\subset{\mathbb{R}}^p$ 给定，不动点算子 $T:\overline{B}\times\Theta\to{\mathbb{R}}^d$ 为 $C^2$ 映射且对每个 $\theta\in\Theta$ 保持闭球不变，即 $T(\overline{B},\theta)\subseteq\overline{B}$。进一步设在 $\overline{B}\times\Theta$ 上一致满足收缩条件 $\|\partial_z T(z,\theta)\|\le q < 1$，且 $\partial_z T, \partial_\theta T$ 关于 $z$ 在 $\overline{B}$ 上满足 Lipschitz 连续。取与 $\theta$ 无关的初值 $z_0\in\overline{B}$，定义迭代列 $z_{k+1}(\theta)=T(z_k(\theta),\theta)$，并记 $J_k \coloneqq \partial_\theta z_k(\theta)$ 与唯一不动点 $z^*(\theta)\in\overline{B}$ 的隐式导数 $J_* \coloneqq \partial_\theta z^*(\theta)$。则：
>
> 1. 在全局线性特例 $T(z,\theta)=Mz + C\theta$ 中，若 $\|M\|\le q<1$ 且取 $z_0=0$，任意充分大的闭球 $\overline{B}_R(0)$ 均满足不变性，且精确成立
>
> $$
> J_k - J_* = -M^k (I - M)^{-1} C,
>     \qquad
>     \|J_k - J_*\| \le \frac{q^k}{1-q}\|C\|.
> $$
> 2. 在一般非线性收缩情形下，若 $q\in(0,1)$，存在常数 $c>0$ 使对一切 $k\ge 1$ 成立 $\|J_k - J_*\| \le c\, k\, q^{k-1}$；若 $q=0$，则对一切 $k\ge 1$ 精确有 $J_k = J_*$。由此可见，展开导数虽最终线性收敛至隐式导数，但比状态误差 $O(q^k)$ 多出一个线性因子 $k$，且收敛速度受收缩率 $q$ 强烈拖累。

**证明.** (1) 逐步微分 $z_{k+1}=Mz_k+C\theta$ 得 $J_{k+1}=MJ_k+C$（$J_0=0$），直接展开即 $J_k = \sum_{j=0}^{k-1} M^j C$。而精确隐式导数为 $J_*=(I-M)^{-1}C = \sum_{j=0}^\infty M^j C$，两式相减即得 $J_k - J_* = -\sum_{j=k}^\infty M^j C = -M^k(I-M)^{-1}C$，取范数立得误差界。

(2) 由 $z_0\in\overline{B}$ 与不变性 $T(\overline{B},\theta)\subseteq\overline{B}$ 归纳可知，整个迭代列 $z_k(\theta)$ 始终留于 $\overline{B}$ 内；由完备度量空间 $\overline{B}$ 上的 Banach 压缩定理（卷三·第 3 章），对每个 $\theta\in\Theta$ 存在唯一不动点 $z^*(\theta)\in\overline{B}$，且 $\|z_k(\theta) - z^*(\theta)\|\le q^k \|z_0 - z^*(\theta)\|$。对迭代式微分得 $J_{k+1} = A_k J_k + B_k$，其中 $A_k\coloneqq\partial_z T(z_k,\theta),\ B_k\coloneqq\partial_\theta T(z_k,\theta)$；而 $J_* = A_* J_* + B_*$。相减并插入交叉项得

$$
J_{k+1} - J_* = A_k(J_k - J_*) + (A_k - A_*)J_* + (B_k - B_*).
$$

结合 $A_k, B_k$ 关于 $z$ 在 $\overline{B}$ 上的 Lipschitz 连续性与 $\|z_k - z^*\|\le q^k\|z_0 - z^*\|$，存在常数 $M_1>0$ 使 $\|(A_k-A_*)J_* + (B_k-B_*)\| \le M_1 q^k$。若 $q=0$，则 $\partial_z T\equiv 0$ 使 $T(z,\theta)$ 在凸集 $\overline{B}$ 上与 $z$ 无关，对一切 $k\ge 1$ 立即有 $z_k=z^*$ 与 $J_k=J_*$。当 $q\in(0,1)$ 时，令 $e_k \coloneqq \|J_k - J_*\|$，则 $e_{k+1} \le q e_k + M_1 q^k$；对 $k\ge 1$ 直接归纳可得 $e_k \le q^k e_0 + k M_1 q^{k-1} = (q e_0 + k M_1) q^{k-1}$，取 $c \coloneqq q e_0 + M_1$ 即得对一切 $k\ge 1$ 成立 $e_k \le c\, k\, q^{k-1}$。 $\blacksquare$

> [!WARNING] 按状态残差早停导致的单步梯度失真
> 自动微分只求取*实际执行代码路径*的导数，而非数学极限的导数。考虑一维收缩映射 $z_{k+1} = 0.99 z_k + \theta$，在 $\theta=0$、初值 $z_0=0$ 处启动带容差停机的迭代求解器：第 $1$ 步后 $z_1=0$，状态残差 $|z_1-z_0|=0$ 随即触发早停。然而对该单步执行路径做反向 AD 返回 $\frac{\mathrm{d} z_1}{\mathrm{d}\theta}=1$，而真实不动点 $z^*(\theta)=\frac{\theta}{1-0.99}=100\theta$ 的导数为 $100$，相对梯度误差达 $\mathbf{99\%}$。由此可见，隐式层的梯度精度不仅依赖状态残差 $\|z_k-T(z_k,\theta)\|$，还须独立监控伴随方程 (1.7) 的线性残差 $\|A^T\lambda + \nabla_z L\|$。

## 1.4 数值镜像：失正交对比、自包含反向 AD 引擎与隐式层求导

本节用纯 Python（NumPy / SciPy，零外部重依赖）构造三合一数值验证实验，完整复现本章全部核心现象（工业界大规模生产中，类似自动微分与隐式求导机制由 `JAX`、`PyTorch` 等框架底层自动调度）：

1. 在 $\varepsilon=10^{-8}$ 的 Läuchli 矩阵上对比经典 Gram–Schmidt（CGS）、修正 Gram–Schmidt（MGS）与 Householder QR 的正交误差 $\|Q^TQ-I\|_\infty$；
2. 从零编写支持动态计算图磁带的标量/向量反向模式自动微分引擎 `Var` 与对偶数前向引擎 `Dual`，检验复合函数与 Log-Sum-Exp 的梯度精确度、点积一致性以及中心差分随步长 $h$ 变化的 V 形截断-舍入曲线；
3. 对非线性收缩不动点层 $z = \frac{1}{2}\tanh(W z + \theta)$ 比较展开求导（$k=1,5,15$ 步）与定理 1.13 隐式伴随求导的梯度误差衰减。

### 失正交对比、自包含反向 AD / 对偶数引擎与隐式伴随求导

```python
import math
import numpy as np

# 1. Lauchli 矩阵正交化误差: CGS vs MGS vs Householder QR
eps = 1e-8
A = np.vstack([np.ones(3), eps * np.eye(3)])

def cgs(M):
    Q = np.zeros_like(M)
    for j in range(M.shape[1]):
        r = M[:, j].copy()
        if j > 0:
            r = r - Q[:, :j] @ (Q[:, :j].T @ r)
        Q[:, j] = r / np.linalg.norm(r)
    return Q

def mgs(M):
    Q = np.zeros_like(M)
    for j in range(M.shape[1]):
        r = M[:, j].copy()
        for i in range(j):
            r = r - np.dot(Q[:, i], r) * Q[:, i]
        Q[:, j] = r / np.linalg.norm(r)
    return Q

Q_cgs, Q_mgs = cgs(A), mgs(A)
Q_qr, _ = np.linalg.qr(A)
err_cgs = np.max(np.abs(Q_cgs.T @ Q_cgs - np.eye(3)))
err_mgs = np.max(np.abs(Q_mgs.T @ Q_mgs - np.eye(3)))
err_qr  = np.max(np.abs(Q_qr.T  @ Q_qr  - np.eye(3)))
assert err_cgs > 0.49 and err_mgs < 1e-7 and err_qr < 1e-15
print(f"Ortho err: CGS={err_cgs:.3e} MGS={err_mgs:.3e} QR={err_qr:.3e}")

# 2. 自包含反向模式 AD 磁带 (Var) 与前向对偶数 (Dual)
class Var:
    def __init__(self, val, parents=()):
        self.val = float(val)
        self.parents = parents
        self.grad = 0.0

    def __add__(self, o):
        o = o if isinstance(o, Var) else Var(o)
        return Var(self.val + o.val, ((self, 1.0), (o, 1.0)))

    def __sub__(self, o):
        o = o if isinstance(o, Var) else Var(o)
        return Var(self.val - o.val, ((self, 1.0), (o, -1.0)))

    def __mul__(self, o):
        o = o if isinstance(o, Var) else Var(o)
        return Var(self.val * o.val, ((self, o.val), (o, self.val)))

    def exp(self):
        e = math.exp(self.val)
        return Var(e, ((self, e),))

    def log(self):
        return Var(math.log(self.val), ((self, 1.0 / self.val),))

    def sin(self):
        return Var(math.sin(self.val), ((self, math.cos(self.val)),))

    def backward(self):
        topo, seen = [], set()
        def dfs(node):
            if id(node) not in seen:
                seen.add(id(node))
                for p, _ in node.parents:
                    dfs(p)
                topo.append(node)
        dfs(self)
        self.grad = 1.0
        for node in reversed(topo):
            for p, w in node.parents:
                p.grad += node.grad * w

class Dual:
    def __init__(self, val, dot=0.0):
        self.val, self.dot = float(val), float(dot)
    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val + o.val, self.dot + o.dot)
    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val - o.val, self.dot - o.dot)
    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val * o.val, self.dot * o.val + self.val * o.dot)
    def exp(self):
        e = math.exp(self.val)
        return Dual(e, e * self.dot)
    def log(self):
        return Dual(math.log(self.val), self.dot / self.val)
    def sin(self):
        return Dual(math.sin(self.val), math.cos(self.val) * self.dot)

# 测试函数: 平移稳定 Log-Sum-Exp + 非线性项
def eval_fn(xs):
    m = max(z.val for z in xs)
    s = (xs[0] - m).exp() + (xs[1] - m).exp() + (xs[2] - m).exp()
    return s.log() + m + (xs[0] * xs[1]).sin()

x0 = np.array([1000.0, 999.0, 998.0])
vars_x = [Var(t) for t in x0]
out = eval_fn(vars_x)
out.backward()
g_rev = np.array([v.grad for v in vars_x])

# 精确解析梯度与前向点积一致性检验
p_ex = np.exp(x0 - x0.max())
p_ex /= p_ex.sum()
g_ex = p_ex + np.array([x0[1], x0[0], 0.0]) * math.cos(x0[0] * x0[1])
assert np.max(np.abs(g_rev - g_ex)) < 1e-13

v_dir = np.array([0.3, -0.7, 0.5])
jvp = eval_fn([Dual(x0[i], v_dir[i]) for i in range(3)]).dot
assert abs(jvp - np.dot(g_rev, v_dir)) < 1e-13
print(f"AD err={np.max(np.abs(g_rev - g_ex)):.2e}, "
      f"dot-test={abs(jvp - np.dot(g_rev, v_dir)):.2e}")

# 中心差分 V 形误差扫描 (三次与正弦复合函数在 t=0.7 处)
t0 = 0.7
f_sc = lambda t: t**3 + math.sin(t * t)
df_ex = 3.0 * t0 * t0 + 2.0 * t0 * math.cos(t0 * t0)
for h in (1e-2, 1e-5, 1e-6, 1e-10):
    cd = (f_sc(t0 + h) - f_sc(t0 - h)) / (2.0 * h)
    print(f"CD h={h:.0e}: abs_err={abs(cd - df_ex):.2e}")

# 3. 不动点隐式层 z = 0.5 * tanh(W z + theta) 伴随求导 vs 展开求导
W = np.array([[0.8, -0.3], [0.2, 0.7]])
th = np.array([0.4, -0.2])
z = np.zeros(2)
for _ in range(120):
    z = 0.5 * np.tanh(W @ z + th)
# 损失为半范数平方, 求解隐式伴随线性系统并回传参数梯度
sech2 = 1.0 - np.tanh(W @ z + th) ** 2
Tz = 0.5 * (sech2[:, None] * W)
Tth = 0.5 * np.diag(sech2)
mu = np.linalg.solve((np.eye(2) - Tz).T, z)
g_imp = Tth.T @ mu

for K in (1, 5, 15):
    zk = np.zeros(2)
    Jk = np.zeros((2, 2))
    for _ in range(K):
        s2 = 1.0 - np.tanh(W @ zk + th) ** 2
        Jk = 0.5 * (s2[:, None] * (W @ Jk + np.eye(2)))
        zk = 0.5 * np.tanh(W @ zk + th)
    g_unroll = Jk.T @ zk
    rel = np.linalg.norm(g_unroll - g_imp) / np.linalg.norm(g_imp)
    print(f"Unroll K={K:2d}: rel_grad_err={rel:.3e}")
assert np.linalg.norm(g_unroll - g_imp) < 1e-6
```

**实际运行输出与解读**：

```text
Ortho err: CGS=5.000e-01 MGS=7.071e-09 QR=2.220e-16
AD err=1.39e-17, dot-test=1.42e-14
CD h=1e-02: abs_err=6.24e-06
CD h=1e-05: abs_err=1.98e-11
CD h=1e-06: abs_err=1.02e-10
CD h=1e-10: abs_err=9.15e-09
Unroll K= 1: rel_grad_err=4.294e-01
Unroll K= 5: rel_grad_err=3.628e-03
Unroll K=15: rel_grad_err=3.138e-08
```

实验结果从三个维度印证了本章理论：(1) Läuchli 矩阵上 CGS 正交误差升至 $0.5$，MGS 将其压至 $O(\kappa u)\approx 7.07\times 10^{-9}$，而 Householder QR 达到机器精度 $2.22\times 10^{-16}$；(2) 自包含反向模式 `Var` 与前向对偶数 `Dual` 在极大对数权重 $(1000,999,998)$ 下以机器精度（梯度误差 $1.39\times 10^{-17}$、点积检验 $1.42\times 10^{-14}$）通过解析检验，而中心差分在 $h=10^{-5}\approx u^{1/3}$ 附近达到约 $1.98\times 10^{-11}$ 的极限精度后随 $h\to 10^{-10}$ 恶化至 $9.15\times 10^{-9}$；(3) 不动点层展开 $K=1$ 步的相对梯度误差为 $42.9\%$，随 $K$ 增大按 $q^K$ 指数衰减（$K=15$ 时降至 $3.14\times 10^{-8}$），而隐式伴随法仅解一次 $2\times 2$ 线性系统便直接取得机器精度梯度。

> [!NOTE] 多维视角与跨卷贯通：条件数、余切拉回与伴随思想的统一
> 本章建立的“灵敏度—稳定性—伴随”三元组贯穿整个第十卷并与前五卷紧密相连：
>
> 1. **分析与几何接口**：反向模式 AD 是卷五·第 1 章微分映射余切拉回 $\mathrm{d} f^*$ 的离散计算图实现；隐式层求导是卷三·第 3 章压缩映射与隐函数定理的算法化推论。
> 2. **数值线代与 PDE 接口**：本章的 $\gamma_k$ 后向误差分析是第 2 章 LU/QR/SVD 稳定性与第 3 章 Krylov 迭代误差控制的地基；定理 1.13 的有限维伴随系统 $A^T\lambda=-\nabla_z L$，将在第 9 章直接推广为偏微分方程约束优化中的连续/离散伴随状态法。
> 3. **优化与机器学习接口**：Baur–Strassen 廉价梯度定理保证了第 12–13 章全部一阶优化算法与第 17 章深度神经网络反向传播的可行性，而例 1.5 的稳定 Log-Sum-Exp 将反复出现在第 16 章对数域 Sinkhorn 传输与卷七·第 5 章指数族推断中。

## 本章习题

1. **1.1** **[基础]**  求开篇函数 $f(x)=\sqrt{1+x}-1$（$x>0$）的精确相对条件数 $\kappa(f,x)$ 与极限 $\lim_{x\to 0^+}\kappa(f,x)$；再对比在标准浮点模型 (1.1) 下直接求值与共轭改写 $x/(\sqrt{1+x}+1)$ 的相对前向误差量级。
2. **1.2** **[基础]**  解释为何单步浮点加法本身严格后向稳定（相对后向误差 $\le u$），却仍可能在顺序累加 $2^{53}, 1, -2^{53}$ 时产生 $100\%$ 的相对前向误差，并指出具体触发的舍入规则与条件数。
3. **1.3** **[进阶]**  设标量函数 $f(x_1,x_2) = x_1 x_2 + \sin(x_1) + \log(x_2)$（$x_2>0$）。写出其拓扑有序的计算图，分别手工执行前向模式（沿 $v=(1,-1)^T$）与反向模式（求 $\nabla f(x)$），并用点积检验核对二者一致。
4. **1.4** **[进阶]**  考察线性不动点迭代 $z_{k+1}=a z_k + \theta$（$|a|<1$，$z_0=0$）。求展开 $k$ 步的导数 $s_k=\frac{\mathrm{d} z_k}{\mathrm{d}\theta}$ 与精确隐式导数 $s_*$ 的相对误差；当 $a=0.99, \theta=0$ 时，求出使相对梯度误差不超过 $10^{-3}$ 所需的最少迭代步数 $k$，并给出无须预知 $s_*$ 的后验残差停机判据。
5. **1.5** **[挑战]**  设非奇异线性系统 $Ax=b$（$b\neq 0$）的系数矩阵受到扰动 $\Delta A$，满足 $\|A^{-1}\Delta A\| = t < 1$（右端项 $b$ 无扰动）。证明扰动矩阵 $A+\Delta A$ 仍非奇异，且扰动解 $\widehat{x}$ 满足相对误差界

$$
\frac{\|\widehat{x} - x\|}{\|x\|} \le \frac{t}{1 - t};
$$

  并证明当进一步满足 $\kappa(A)\,\|\Delta A\|/\|A\| < 1$ 时，成立第二重不等式

$$
\frac{\|\widehat{x} - x\|}{\|x\|}
    \le \frac{\kappa(A)\,\|\Delta A\|/\|A\|}{1 - \kappa(A)\,\|\Delta A\|/\|A\|},
$$

  其中 $\kappa(A)=\|A\|\|A^{-1}\|$ 为矩阵条件数（可逆性与逆矩阵范数界即卷三·第 3 章引理 3.10 的 Neumann 级数扰动引理）。
6. **1.6** **[编程]**  编写自包含 Python 程序，在双精度下对交错调和级数 $S_N = \sum_{k=1}^{N} \frac{(-1)^{k-1}}{k}$（$N=10^5$）以及病态相消序列 $[10^{16}, 1, 1, \dots, 1, -10^{16}]$（含 $10^5$ 个 $1$）分别比较四种求和方法：（a）顺序累加；（b）平衡二叉求和；（c）Kahan 补偿求和；（d）先排序/高精度真值对照，定量输出各方法的绝对与相对误差并验证 Kahan 补偿对顺序误差的消除效果。
