# 第 12 章 现代一阶、二阶、分裂与在线优化引擎

> [!TIP] 步长几何、曲率预条件与对抗性在线决策
> 考察二维病态二次谷底 $f(x,y)=\frac{1}{2}(x^2 + 100 y^2)$，初值 $(x_0,y_0)=(1, 0.01)$ 处的初始梯度恰为 $(1,1)^T$。即便每步都沿负梯度方向做精确一维线搜索，迭代点仍会跨过狭长谷底在两侧反复折返，每次仅将函数值乘以 $(99/101)^2$，需耗时 $346$ 步才能把相对误差降至 $10^{-6}$；而将曲率尺度对齐（二阶 Newton/拟 Newton）或沿历史动量外推（Nesterov 加速），便可消除这种低效锯齿现象。
>
> 更进一步，若目标函数不仅维度极高且含不可微稀疏正则（如 Lasso），或每轮仅在做出决策后才由对抗环境揭晓损失（在线凸优化），欧氏梯度下降甚至不再匹配可行域几何。本章系统构筑现代大规模优化的四类核心方法：
>
> 1. **光滑与强凸一阶/拟 Newton 方法**：证明 $L$-光滑梯度下降的 $O(1/k)$ 率与 $\mu$-强凸线性收敛率，刻画一阶黑盒下界，通过 Lyapunov 势能函数完整证明 Nesterov 加速的 $\sqrt{\kappa}$ 阶突破，并推导保正定的 BFGS/L-BFGS 拟 Newton 更新；
> 2. **镜像几何与在线遗憾界**：以 Bregman 散度重构非欧几里得下降，借助三点恒等式证明在线镜像下降的 $O(\sqrt{T})$ 遗憾界，揭示负熵映射在单纯形上相对欧氏投影的维度对数优势；
> 3. **复合分裂与算子分裂**：用能量势能证明 FISTA 的 $O(1/k^2)$ 加速收敛，并完整证明交替方向乘子法（ADMM）的残差与目标值全局收敛性。

## 12.1 光滑强凸梯度下降、Nesterov 加速与拟 Newton 法

分析一阶方法收敛速度的起点，是定量刻画目标函数局部曲率的上界（光滑性）与下界（强凸性），二者之比 $\kappa = L/\mu$ 决定优化地貌的病态程度。

> [!NOTE] 定义 12.1（$L$-光滑性、$\mu$-强凸性与条件数）
> 设可微函数 $f:{\mathbb{R}}^d\to{\mathbb{R}}$。
>
> 1. 若存在 $L>0$ 使梯度满足 $L$-Lipschitz 连续：$\|\nabla f(x)-\nabla f(y)\|_2 \le L\|x-y\|_2$（$\forall x,y\in{\mathbb{R}}^d$），称 $f$ 为**$L$-光滑**的。由此导出二次上界（**下降引理**；当 $f$ 为凸函数时二者等价）：
>
> $$
> f(y) \le f(x) + \langle \nabla f(x), y - x\rangle + \frac{L}{2}\|y - x\|_2^2,
>     \qquad \forall x,y\in{\mathbb{R}}^d. \tag{12.1}
> $$
> 2. 若存在 $\mu>0$ 使 $x\mapsto f(x)-\frac{\mu}{2}\|x\|_2^2$ 仍为凸函数，称 $f$ 为**$\mu$-强凸**的，等价于
>
> $$
> f(y) \ge f(x) + \langle \nabla f(x), y - x\rangle + \frac{\mu}{2}\|y - x\|_2^2,
>     \qquad \forall x,y\in{\mathbb{R}}^d. \tag{12.2}
> $$
>
>   当 $f\in C^2$ 时，上述两条件等价于 $\mu I \preceq \nabla^2 f(x) \preceq L I$；比值 $\kappa \coloneqq L/\mu \ge 1$ 称为问题**条件数**。

对于凸且 $L$-光滑函数，除下降引理式 (12.1) 外，还可推出更精细的**余强制性**（co-coercivity）不等式：$\langle\nabla f(x)-\nabla f(y), x-y\rangle \ge \frac{1}{L}\|\nabla f(x)-\nabla f(y)\|_2^2$（令辅助函数 $\phi(z)=f(z)-\langle\nabla f(x), z\rangle$ 在 $z=x$ 取极小并应用下降引理即可证）。由此可直接确立梯度下降在光滑凸与强凸两类地貌上的基准速率。

> [!IMPORTANT] 定理 12.2（梯度下降的 $O(1/k)$ 与线性收敛率）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 凸且 $L$-光滑，存在全局极小点 $x^*$（$f^*\coloneqq f(x^*)$）。考虑定步长梯度下降 $x_{k+1} = x_k - \eta\nabla f(x_k)$，取 $\eta = 1/L$。则：
>
> 1. **光滑凸次线性收敛**：对一切 $k\ge 1$ 有
>
> $$
> f(x_k) - f^* \le \frac{L\|x_0 - x^*\|_2^2}{2k}. \tag{12.3}
> $$
> 2. **光滑 $\mu$-强凸线性收敛**：若 $f$ 同时 $\mu$-强凸，则对一切 $k\ge 0$ 有
>
> $$
> f(x_k) - f^* \le \left(1 - \frac{1}{\kappa}\right)^k \bigl(f(x_0) - f^*\bigr),
>     \qquad
>     \|x_k - x^*\|_2^2 \le \left(1 - \frac{1}{\kappa}\right)^k \|x_0 - x^*\|_2^2, \tag{12.4}
> $$
>
>   故达到误差 $\varepsilon$ 需 $O(\kappa\log(1/\varepsilon))$ 次梯度求值（若改取最优步长 $\eta=\frac{2}{L+\mu}$，收缩因子可小幅改进为 $\bigl(\frac{\kappa-1}{\kappa+1}\bigr)^2$，依赖阶仍为 $O(\kappa)$）。

**证明.** 由下降引理式 (12.1) 代入 $x_{k+1}=x_k-\frac{1}{L}\nabla f(x_k)$，单步严格下降

$$
f(x_{k+1}) \le f(x_k) - \frac{1}{2L}\|\nabla f(x_k)\|_2^2. \tag{12.5}
$$

(1) 结合凸性 $f(x_k) - f^* \le \langle \nabla f(x_k), x_k - x^*\rangle$ 与 (12.5)，得

$$
\begin{aligned}
f(x_{k+1}) - f^*
  &\le \langle \nabla f(x_k), x_k - x^*\rangle - \frac{1}{2L}\|\nabla f(x_k)\|_2^2 \\
  &= \frac{L}{2}\left(\|x_k - x^*\|_2^2 - \left\|x_k - \frac{1}{L}\nabla f(x_k) - x^*\right\|_2^2\right) \\
  &= \frac{L}{2}\bigl(\|x_k - x^*\|_2^2 - \|x_{k+1} - x^*\|_2^2\bigr).
\end{aligned}
$$

对 $j=0,1,\dots,k-1$ 求和，右端精确裂项相消为 $\frac{L}{2}(\|x_0-x^*\|_2^2 - \|x_k-x^*\|_2^2) \le \frac{L}{2}\|x_0-x^*\|_2^2$；左端由 (12.5) 知 $f(x_j)$ 单调不增，故 $k(f(x_k)-f^*) \le \sum_{j=0}^{k-1}(f(x_{j+1})-f^*)$，两边除以 $k$ 即得 (12.3)。

(2) 对强凸下界 (12.2) 的右端关于 $y$ 显式配方极小化（极小点为 $y=x-\frac{1}{\mu}\nabla f(x)$），得 Polyak–Ł{}ojasiewicz 梯度下界

$$
f^* = \inf_{y\in{\mathbb{R}}^d} f(y)
  \ge f(x) - \frac{1}{2\mu}\|\nabla f(x)\|_2^2
  \implies \|\nabla f(x)\|_2^2 \ge 2\mu\bigl(f(x) - f^*\bigr).
$$

代入 (12.5) 立得 $f(x_{k+1}) - f^* \le \bigl(1 - \frac{\mu}{L}\bigr)(f(x_k) - f^*)$，递推即得函数值线性收敛。对于迭代距离，展开 $\|x_{k+1}-x^*\|_2^2 = \|x_k-x^*\|_2^2 - \frac{2}{L}\langle\nabla f(x_k), x_k-x^*\rangle + \frac{1}{L^2}\|\nabla f(x_k)\|_2^2$；利用强凸性 $\langle\nabla f(x_k), x_k-x^*\rangle \ge f(x_k)-f^*+\frac{\mu}{2}\|x_k-x^*\|_2^2$ 及余强制性 $\frac{1}{L^2}\|\nabla f(x_k)\|_2^2 \le \frac{2}{L}(f(x_k)-f^*)$（因 $f(x_k)-f^* \ge f(x_k)-f(x_{k+1}) \ge \frac{1}{2L}\|\nabla f(x_k)\|_2^2$），两项 $f(x_k)-f^*$ 精确抵消，余下 $\|x_{k+1}-x^*\|_2^2 \le (1-\frac{\mu}{L})\|x_k-x^*\|_2^2$。 $\blacksquare$

对采取线性张成规则 $x^{(j)}\in x^{(0)}+\operatorname{span}\{\nabla f(x^{(0)}),\dots,\nabla f(x^{(j-1)})\}$ 的一阶方法，可用三对角二次函数给出最坏情形下界。固定 $k\ge1$，取 $d=2k$、$x^{(0)}=0$，令

$$
Q_a(x)=x_1^2+\sum_{i=1}^{d-1}(x_i-x_{i+1})^2+a x_d^2-2x_1,\qquad 0\le a\le1.
$$

两类例子分别取 $f=LQ_1/8$ 与 $f=\mu\|x\|_2^2/2+(L-\mu)Q_{1-q}/8$，后者中 $L>\mu$、$q=(\sqrt{\kappa}-1)/(\sqrt{\kappa}+1)$。由 $0\preceq\nabla^2 Q_a\preceq 8I$ 可知它们分别满足光滑凸和光滑强凸假设。梯度每步至多激活一个新坐标，故第 $k$ 步 $x_k=x^{(k)}$ 的后 $k$ 个坐标必为零。两例分别满足

$$
\begin{aligned}
f(x_k) - f^* &\ge \frac{3L\|x_0-x^*\|_2^2}{32(k+1)^2}
  &&\text{（光滑凸）}, \\
  f(x_k) - f^* &\ge \frac{\mu}{4}\left(\frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\right)^{2k}\|x_0-x^*\|_2^2
  &&\text{（$\mu$-强凸）}.
\end{aligned}
$$

第一例中 $x_i^*=1-i/(d+1)$，故 $\|x^*\|_2^2=d(2d+1)/(6(d+1))$。仅允许前 $k$ 个坐标非零时，最优值从 $-Ld/(8(d+1))$ 升至 $-Lk/(8(k+1))$，相减即得第一界。第二例用 $q+q^{-1}=2+4\mu/(L-\mu)$ 直接验证 $x_i^*=q^i$，故后半段的平方范数占比为 $q^{2k}/(1+q^{2k})\ge q^{2k}/2$，再用强凸性即得第二界。Nesterov 加速梯度法以显式动量外推达到了相应的最优复杂度阶。

> [!IMPORTANT] 定理 12.3（Nesterov 加速梯度法（NAG）的 $\sqrt{\kappa}$ 线性加速）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 为 $L$-光滑且 $\mu$-强凸函数，$\kappa=L/\mu\ge 1$，令 $\alpha \coloneqq 1/\sqrt{\kappa} = \sqrt{\mu/L}$ 与动量系数 $\beta \coloneqq \frac{1-\alpha}{1+\alpha} = \frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}$。从 $y_0=x_0$ 出发执行 **Nesterov 加速梯度法**：
>
> $$
> x_{k+1} = y_k - \frac{1}{L}\nabla f(y_k),
>   \qquad
>   y_{k+1} = x_{k+1} + \beta(x_{k+1} - x_k). \tag{12.6}
> $$
>
> 则对一切 $k\ge 0$ 成立全局加速收敛界
>
> $$
> f(x_k) - f^* \le \left(1 - \frac{1}{\sqrt{\kappa}}\right)^k \left(f(x_0) - f^* + \frac{\mu}{2}\|x_0 - x^*\|_2^2\right), \tag{12.7}
> $$
>
> 将达到精度 $\varepsilon$ 的梯度查询次数从 $O(\kappa\log(1/\varepsilon))$ 降至最优的 $O(\sqrt{\kappa}\log(1/\varepsilon))$。

**证明.** 引入辅助序列 $z_0\coloneqq x_0$，令

$$
y_k = \frac{1}{1+\alpha}x_k + \frac{\alpha}{1+\alpha}z_k,
  \qquad
  z_{k+1} = (1-\alpha)z_k + \alpha y_k - \frac{\alpha}{\mu}\nabla f(y_k).
$$

先核对它与 (12.6) 精确等价：由第一式得 $\alpha z_k = (1+\alpha)y_k - x_k$；代入第二式并利用 $\frac{\alpha^2}{\mu}=\frac{1}{L}$ 与 $x_{k+1}=y_k-\frac{1}{L}\nabla f(y_k)$，得

$$
\begin{aligned}
(1+\alpha)y_{k+1} - x_{k+1}
  &= \alpha z_{k+1}
   = (1-\alpha)\bigl((1+\alpha)y_k - x_k\bigr) + \alpha^2 y_k - \frac{1}{L}\nabla f(y_k) \\
  &= y_k - \frac{1}{L}\nabla f(y_k) - (1-\alpha)x_k
   = x_{k+1} - (1-\alpha)x_k,
\end{aligned}
$$

整理即得 $y_{k+1} = x_{k+1} + \frac{1-\alpha}{1+\alpha}(x_{k+1}-x_k)$，与 (12.6) 完全一致。

现构造 Lyapunov 势能函数 $\Phi_k \coloneqq f(x_k) - f^* + \frac{\mu}{2}\|z_k - x^*\|_2^2$。令 $w_k \coloneqq (1-\alpha)(z_k - x^*) + \alpha(y_k - x^*)$，则 $z_{k+1}-x^* = w_k - \frac{\alpha}{\mu}\nabla f(y_k)$。由 $\|\cdot\|_2^2$ 的凸性与 $\frac{\alpha^2}{2\mu}=\frac{1}{2L}$ 得

$$
\frac{\mu}{2}\|z_{k+1}-x^*\|_2^2
  \le \frac{\mu}{2}\Bigl((1-\alpha)\|z_k-x^*\|_2^2 + \alpha\|y_k-x^*\|_2^2\Bigr)
    - \alpha\langle\nabla f(y_k), w_k\rangle + \frac{1}{2L}\|\nabla f(y_k)\|_2^2.
$$

又由 $z_k - y_k = \frac{1}{\alpha}(y_k - x_k)$ 改写 $w_k = (y_k-x^*) + \frac{1-\alpha}{\alpha}(y_k-x_k)$，故交叉项满足

$$
\begin{aligned}
-\alpha\langle\nabla f(y_k), w_k\rangle
  &= \alpha\langle\nabla f(y_k), x^* - y_k\rangle + (1-\alpha)\langle\nabla f(y_k), x_k - y_k\rangle \\
  &\le \alpha\Bigl(f^* - f(y_k) - \frac{\mu}{2}\|y_k-x^*\|_2^2\Bigr) + (1-\alpha)\bigl(f(x_k) - f(y_k)\bigr),
\end{aligned}
$$

其中两项分别用了 $\mu$-强凸性 (12.2) 与凸性。最后结合下降引理 $f(x_{k+1})-f^*\le f(y_k)-f^*-\frac{1}{2L}\|\nabla f(y_k)\|_2^2$，将两式相加：$\frac{1}{2L}\|\nabla f(y_k)\|_2^2$、$\frac{\mu\alpha}{2}\|y_k-x^*\|_2^2$ 与 $f(y_k)$ 三对项全部精确抵消，余下

$$
\Phi_{k+1}
  \le (1-\alpha)\bigl(f(x_k) - f^*\bigr) + (1-\alpha)\frac{\mu}{2}\|z_k - x^*\|_2^2
  = (1-\alpha)\Phi_k.
$$

对 $k$ 递推并舍去非负项 $\frac{\mu}{2}\|z_k-x^*\|_2^2$ 即证 (12.7)。 $\blacksquare$

（无强凸假设的 $O(1/k^2)$ 势能证明将在定理 12.14 中以更一般的复合近端形式给出，取非光滑项 $g\equiv 0$ 即得光滑凸 NAG 的 $O(1/k^2)$ 率。）

> [!WARNING] 步长越界发散与动量加速的非单调振荡
> 一阶优化中两类高频陷阱源于误解步长上限与势能单调性：
>
> - **步长超 $2/L$ 指数发散**：在一维二次函数 $f(x)=\frac{L}{2}x^2$ 上，梯度下降满足 $x_{k+1}=(1-\eta L)x_k$。只要 $\eta > 2/L$，即有 $|1-\eta L| > 1$，迭代点在正负两侧交替发散 $|x_k|=|1-\eta L|^k |x_0|\to\infty$；即便恰好取 $\eta=2/L$ 也会永久在 $\pm x_0$ 之间振荡不收敛。
> - **Nesterov 加速的非单调涟漪**：定理 12.3 保证单调递减的是包含动量能量的 Lyapunov 函数 $\Phi_k$，而*不是*目标值 $f(x_k)$ 本身。当外推步冲过谷底或 $\mu$ 估计偏小时，常出现 $f(x_{k+1}) > f(x_k)$ 的周期性涟漪振荡。实践中采用**自适应梯度重启**（一旦检测到 $\langle\nabla f(y_k), x_{k+1}-x_k\rangle > 0$ 即重置动量 $y_{k+1}=x_{k+1}$）可有效抑制过冲并自动适应局部强凸性。

若愿意付出高于纯一阶方法的少量线性代数代价，可在不显式组装 $O(d^2)$ Hessian 矩阵的前提下利用历史梯度差动态学习局部曲率。

> [!IMPORTANT] 命题 12.4（BFGS 割线更新的正定保持性与 L-BFGS 双循环递推）
> 令步位移 $s_k \coloneqq x_{k+1}-x_k$，梯度差 $y_k \coloneqq \nabla f(x_{k+1})-\nabla f(x_k)$。拟 Newton 法要求新的逆 Hessian 近似 $H_{k+1}\succ 0$ 满足**割线条件** $H_{k+1}y_k = s_k$。对非零步长 $s_k\ne0$，当且仅当曲率条件 $s_k^T y_k > 0$（可由下降方向上的 Wolfe 线搜索自动保证）时存在对称正定解；**BFGS 更新**定义为
>
> $$
> H_{k+1} = V_k H_k V_k^T + \rho_k s_k s_k^T,
>   \qquad
>   \rho_k \coloneqq \frac{1}{s_k^T y_k},\quad
>   V_k \coloneqq I - \rho_k s_k y_k^T. \tag{12.8}
> $$
>
> 则：
>
> 1. 若 $H_k\succ 0$ 且 $s_k^T y_k > 0$，则 $H_{k+1}$ 对称正定且严格满足割线条件 $H_{k+1}y_k = s_k$。
> 2. **有限内存 L-BFGS**：仅保留最近 $m$（典型取 $5$–$20$）对 $(s_j, y_j)$ 与初始对角尺度 $H_k^{(0)} = \frac{s_{k-1}^T y_{k-1}}{y_{k-1}^T y_{k-1}}I$，展开递推 (12.8) 即得仅需 $4md$ 次乘加运算的**双循环递推**（two-loop recursion），以 $O(md)$ 内存与算力直接计算搜索方向 $p_k = -H_k\nabla f(x_k)$。

**证明.** (1) 显见 $H_{k+1}^T = H_{k+1}$。右乘 $y_k$ 时注意 $V_k^T y_k = (I - \rho_k y_k s_k^T)y_k = y_k - \rho_k(s_k^T y_k)y_k = 0$，故 $H_{k+1}y_k = 0 + \rho_k s_k(s_k^T y_k) = s_k$，割线条件成立。任取非零向量 $v\in{\mathbb{R}}^d$，有

$$
v^T H_{k+1} v
  = (V_k^T v)^T H_k (V_k^T v) + \rho_k (s_k^T v)^2 \ge 0.
$$

若等号成立，由 $H_k\succ 0$ 与 $\rho_k>0$ 必同时有 $s_k^T v = 0$ 与 $V_k^T v = v - \rho_k(s_k^T v)y_k = 0$，两式联立迫使 $v=0$，矛盾。故 $H_{k+1}\succ 0$。

(2) 将 (12.8) 逆向展开 $m$ 步作用在 $q=\nabla f(x_k)$ 上：后向循环依次计算标量 $\alpha_i = \rho_i s_i^T q$ 并更新 $q\leftarrow q - \alpha_i y_i$（恰对应右乘 $V_i^T$）；乘以初阵 $r = H_k^{(0)} q$ 后，前向循环依次计算 $\beta_i = \rho_i y_i^T r$ 并更新 $r\leftarrow r + s_i(\alpha_i - \beta_i)$（恰对应左乘 $V_i$ 并叠加 $\rho_i s_i s_i^T$ 项），总计 $2m$ 次内积与 $2m$ 次向量加权（$4md$ 次乘加），精确还原 $H_k\nabla f(x_k)$。 $\blacksquare$

在强凸且 Hessian Lipschitz 连续函数上，若迭代点和逆 Hessian 近似初值都充分接近相应真值并采用单位步长，完整 BFGS 进一步具备局部超线性收敛性（$\|x_{k+1}-x^*\|_2 / \|x_k-x^*\|_2 \to 0$），远超一阶线性速率。

#### 例 12.5（病态二次谷底上的锯齿折返与曲率预条件）

对 $f(x,y)=\frac{1}{2}(x^2 + 100y^2)$（$L=100, \mu=1, \kappa=100$），从 $z_0=(1, 0.01)^T$ 出发，初始梯度 $g_0=(1,1)^T$ 与谷底方向成 $45^\circ$。每步精确一维线搜索取步长 $\alpha_* = \frac{g^T g}{g^T H g} = \frac{2}{101}$，导致相邻梯度严格正交（$g_{k+1}^T g_k = 0$），迭代点沿谷壁来回折返且 $f(z_k)/f(z_0) = (99/101)^{2k}$，降至 $10^{-6}$ 需要 $346$ 步。相反，Nesterov 加速把条件数依赖从 $\kappa=100$ 压至 $\sqrt{\kappa}=10$；而做坐标预条件 $(s,t)=(x,10y)$ 或施加精确 Newton 更新 $d=-H^{-1}g$，则可一步直接抵达原点。

### 12.1.1 坐标下降法与无投影 Frank–Wolfe 算法

在超高维稀疏统计回归（如卷七第 5 章的 Lasso 求解）与低秩矩阵补全问题中，计算完整梯度或执行全维欧氏投影（例如对核范数球投影需做完整 $O(n^3)$ SVD）往往成为主要瓶颈。**坐标下降法**通过每次只更新单个坐标或坐标块降低单步开销（对 Lasso 维护残差时，开销与所选列的非零元数同阶），而 **Frank–Wolfe（条件梯度）算法**则以廉价的线性极小化预言机彻底免除欧氏投影。

> [!IMPORTANT] 定理 12.6（随机与循环坐标下降法（CD）收敛定理与 Lasso 闭式更新）
> 考虑可分复合凸优化问题 $\min_{x\in{\mathbb{R}}^d} F(x) \coloneqq f(x) + \sum_{i=1}^d g_i(x_i)$（亦可推广至 $m$ 个不交坐标块），其中 $f$ 凸且沿第 $i$ 坐标满足**分量光滑性** $|\nabla_i f(x + h e_i) - \nabla_i f(x)| \le L_i |h|$（$\forall h\in{\mathbb{R}},\ L_i > 0$），每个 $g_i:{\mathbb{R}}\to{\mathbb{R}}\cup\{+\infty\}$ 为正常闭凸函数。记总分量光滑常数 $\bar{L} \coloneqq \sum_{i=1}^d L_i$。
>
> 1. **单坐标近端更新与 Lasso 闭式解**：选中坐标 $i$ 时执行
>
> $$
> x_i^+ \coloneqq \operatorname{prox}_{\frac{1}{L_i} g_i}\!\left(x_i - \frac{1}{L_i}\nabla_i f(x)\right),
>     \qquad x_j^+ = x_j\ (j\neq i). \tag{12.9}
> $$
>
>   对 Lasso 目标 $\frac{1}{2}\|Ax - b\|_2^2 + \lambda\|x\|_1$（非零列向量记作 $a_i$，零列对应系数可直接置零），$L_i = \|a_i\|_2^2$，式 (12.9) 恰好等于第 $i$ 坐标的精确一维极小解（软阈值闭式更新，直接构成卷七第 5 章高维 Lasso 坐标下降求解器的核心步）：
>
> $$
> x_i^+ = \frac{1}{\|a_i\|_2^2}\,\mathcal{S}_\lambda\!\left(a_i^T\Bigl(b - \sum_{j\neq i} a_j x_j\Bigr)\right).
> $$
> 2. **随机坐标下降（RCD）收敛率**（设光滑情形 $g_i \equiv 0$；一般可分复合情形在对应近端梯度映射下成立同阶收敛）：第 $k$ 步独立按光滑度比例概率 $p_i \coloneqq L_i / \bar{L}$ 抽取坐标 $i_k$ 并执行 (12.9)。则：
>
> - 若 $f$ 凸且水平集半径 $R_0 \coloneqq \sup\{\|x - x^*\|_2 : f(x)\le f(x_0)\} < \infty$，则
>
> $$
> \mathbb{E}\bigl[f(x_k)\bigr] - f^* \le \frac{2 \bar{L} R_0^2}{k}, \qquad \forall k\ge 1; \tag{12.10}
> $$
> - 若 $f$ 同时为 $\mu$-强凸（$\mu>0$），则对一切 $k\ge 0$ 成立线性收敛
>
> $$
> \mathbb{E}\bigl[f(x_k) - f^*\bigr]
>       \le \left(1 - \frac{\mu}{\bar{L}}\right)^k \bigl(f(x_0) - f^*\bigr). \tag{12.11}
> $$
>
>   若取各坐标的最小正光滑常数，则平均分量光滑常数 $\bar{L}/d = \frac{1}{d}\sum_{i=1}^d L_i \le L$（常远小于全梯度光滑常数 $L$），执行一轮 $d$ 次坐标更新（当每轮代价与一次全梯度计算相当时）的收缩率约为 $\exp\bigl(-\frac{\mu}{\bar{L}/d}\bigr)$，可显著优于全梯度下降。
> 3. **循环坐标下降（Cyclic CD）**：在 $g_i\equiv0$、$f$ 凸且 $L$-光滑、$R_0<\infty$ 时，按固定顺序 $i=1,\ldots,d$ 逐轮更新同样单调不增。记 $L_{\max}=\max_i L_i$、$L_{\min}=\min_i L_i$，经过 $k$ 轮完整扫描有 $f(x_{kd})-f^*\le 4(L_{\max}^2+dL^2)R_0^2/(kL_{\min})$。收敛速度可能受坐标顺序显著影响。

**证明.** 先证 (2)（光滑情形 $g_i\equiv 0$）。对给定 $x_k$ 与抽中坐标 $i = i_k$，单坐标 $L_i$-光滑下降引理给出确定性单步下降

$$
f(x_{k+1}) \le f(x_k) - \frac{1}{2 L_i}\bigl(\nabla_i f(x_k)\bigr)^2.
$$

条件于 $x_k$ 对 $i_k \sim p$（$p_i = L_i / \bar{L}$）取期望，分母中的 $L_i$ 与采样概率分子精确相消：

$$
\mathbb{E}\bigl[f(x_{k+1}) \mid x_k\bigr]
  \le f(x_k) - \sum_{i=1}^{d} \frac{L_i}{\bar{L}}\cdot\frac{1}{2L_i}\bigl(\nabla_i f(x_k)\bigr)^2
  = f(x_k) - \frac{1}{2\bar{L}}\|\nabla f(x_k)\|_2^2.
$$

当 $f$ 为 $\mu$-强凸时，由 Polyak–Ł{}ojasiewicz 不等式 $\|\nabla f(x_k)\|_2^2 \ge 2\mu(f(x_k)-f^*)$，立即得 $\mathbb{E}[f(x_{k+1})-f^*\mid x_k] \le \bigl(1 - \frac{\mu}{\bar{L}}\bigr)(f(x_k)-f^*)$，取全期望递推即证 (12.11)。

当 $f$ 仅凸时，因每步均单调不增故始终有 $f(x_k)\le f(x_0)$ 及 $\|x_k - x^*\|_2 \le R_0$。由凸性与 Cauchy–Schwarz 得 $f(x_k) - f^* \le \langle\nabla f(x_k), x_k - x^*\rangle \le R_0 \|\nabla f(x_k)\|_2$。记 $\delta_k \coloneqq \mathbb{E}[f(x_k) - f^*]$，利用 Jensen 不等式 $\mathbb{E}[\|\nabla f(x_k)\|_2^2] \ge \bigl(\mathbb{E}[\|\nabla f(x_k)\|_2]\bigr)^2 \ge \delta_k^2 / R_0^2$，得递推 $\delta_{k+1} \le \delta_k - \frac{1}{2\bar{L} R_0^2}\delta_k^2$。若 $\delta_{k+1} = 0$ 则结论平凡；否则同除以 $\delta_k \delta_{k+1}$（利用 $\delta_{k+1}\le\delta_k$）得

$$
\frac{1}{\delta_{k+1}} - \frac{1}{\delta_k}
  = \frac{\delta_k - \delta_{k+1}}{\delta_k \delta_{k+1}}
  \ge \frac{\delta_k}{2\bar{L} R_0^2\,\delta_{k+1}}
  \ge \frac{1}{2\bar{L} R_0^2}.
$$

对 $j=0,\dots,k-1$ 求和得 $\frac{1}{\delta_k} \ge \frac{1}{\delta_0} + \frac{k}{2\bar{L} R_0^2} \ge \frac{k}{2\bar{L} R_0^2}$，取倒数即证 (12.10)。

对 (3)，记一轮的起点为 $z$、终点为 $z+h$，更新第 $i$ 个坐标前的点为 $z^{(i-1)}$。由 $L_i h_i=-\nabla_i f(z^{(i-1)})$ 及 $\|z^{(i-1)}-z\|_2\le\|h\|_2$，得 $\|\nabla f(z)\|_2^2\le 2(L_{\max}^2+dL^2)\|h\|_2^2$。累加各步下降量得 $f(z)-f(z+h)\ge L_{\min}\|h\|_2^2/2$，再用 $f(z)-f^*\le R_0\|\nabla f(z)\|_2$ 和同一倒数递推即证。 $\blacksquare$

> [!IMPORTANT] 定理 12.7（Frank–Wolfe（条件梯度）无投影算法与 $O(1/k)$ 收敛）
> 设 $\mathcal{X}\subset{\mathbb{R}}^d$ 为非空有界闭凸集，欧氏直径记作 $D \coloneqq \max_{x,y\in\mathcal{X}}\|x-y\|_2 < \infty$，典型例子包括多面体、$\ell_1$ 球或矩阵核范数球 $\{X : \|X\|_* \le \tau\}$；设 $f:\mathcal{X}\to{\mathbb{R}}$ 凸且 $L$-光滑。**Frank–Wolfe（条件梯度）算法**从任一 $x_0\in\mathcal{X}$ 出发，每步调用一次**线性极小化预言机**（LMO）而不作欧氏投影：依据紧凸集上线性函数必在极点处达到极小值的性质，预言机在可行域极点集 $\operatorname{ext}(\mathcal{X})$ 中选取一个线性极小解 $s_k$，并按凸组合推进迭代：
>
> $$
> \begin{aligned}
>   s_k &\in \operatorname{ext}(\mathcal{X}) \cap \operatorname*{arg\,min}_{s\in\mathcal{X}} \langle \nabla f(x_k),\, s\rangle, \\
>   x_{k+1} &\coloneqq (1 - \gamma_k) x_k + \gamma_k s_k,
>   \qquad \gamma_k \coloneqq \frac{2}{k + 2}.
> \end{aligned} \tag{12.12}
> $$
>
> 则：
>
> 1. **免费对偶间隙证书**：量 $g_{\mathrm{FW}}(x_k) \coloneqq \langle\nabla f(x_k), x_k - s_k\rangle$ 恒满足 $g_{\mathrm{FW}}(x_k) \ge f(x_k) - f^*$，实时提供严格上界停机判据；
> 2. **全局 $O(1/k)$ 收敛与结构稀疏性**：对一切 $k\ge 1$ 成立
>
> $$
> f(x_k) - f^* \le \frac{2 L D^2}{k + 2}. \tag{12.13}
> $$
>
>   此外，由于 $\gamma_0 = 1$ 使首步 $x_1 = s_0$ 即为单个极点，由数学归纳法可知，对一切 $k\ge 1$，迭代点 $x_k$ 天然是至多 $k$ 个极点 $\{s_0,\dots,s_{k-1}\}$ 的凸组合：在 $\ell_1$ 球上至多为 $k$-稀疏向量，在核范数球上为秩不超过 $k$ 的低秩矩阵；若改用一般步长 $\gamma_k\in(0,1]$ 并从极点 $x_0$ 出发，则 $x_k$ 至多为 $k+1$ 个极点的凸组合。

**证明.** (1) 由凸性与 $s_k$ 的极小化定义，对最优解 $x^*\in\mathcal{X}$ 有 $f(x_k) - f^* \le \langle\nabla f(x_k), x_k - x^*\rangle \le \max_{s\in\mathcal{X}}\langle\nabla f(x_k), x_k - s\rangle = \langle\nabla f(x_k), x_k - s_k\rangle = g_{\mathrm{FW}}(x_k)$。

(2) 记 $\delta_k \coloneqq f(x_k) - f^*$。将 $x_{k+1} - x_k = \gamma_k(s_k - x_k)$ 代入 $L$-光滑下降引理并利用 (1) 与 $\|s_k - x_k\|_2 \le D$：

$$
\begin{aligned}
f(x_{k+1})
  &\le f(x_k) + \gamma_k\langle\nabla f(x_k), s_k - x_k\rangle + \frac{L\gamma_k^2}{2}\|s_k - x_k\|_2^2 \\
  &\le f(x_k) - \gamma_k\bigl(f(x_k) - f^*\bigr) + \frac{L D^2}{2}\gamma_k^2.
\end{aligned}
$$

两端减 $f^*$ 得递推 $\delta_{k+1} \le (1-\gamma_k)\delta_k + \frac{L D^2}{2}\gamma_k^2$。对 $k\ge 1$ 施以归纳：当 $k=0$ 时 $\gamma_0 = 1$，立即给出 $\delta_1 \le 0 + \frac{L D^2}{2} < \frac{2 L D^2}{3}$，基例成立。设 $\delta_k \le \frac{2 L D^2}{k+2}$，代入 $\gamma_k = \frac{2}{k+2}$ 得

$$
\delta_{k+1}
  \le \frac{k}{k+2}\cdot\frac{2 L D^2}{k+2} + \frac{L D^2}{2}\cdot\frac{4}{(k+2)^2}
  = \frac{2(k+1)}{(k+2)^2} L D^2
  < \frac{2 L D^2}{k + 3},
$$

最后一步因 $(k+1)(k+3) = k^2 + 4k + 3 < (k+2)^2$，式 (12.13) 证毕。对于矩阵核范数球，LMO 仅需计算 $-\nabla f(x_k)$ 的单个最大奇异值对应秩一矩阵 $\tau u_1 v_1^T$（通过第 3 章 Lanczos/幂迭代完成），比每步完整 SVD 投影快数个量级。 $\blacksquare$

## 12.2 Bregman 散度、镜像下降与在线凸优化遗憾界

当约束集呈现非欧几何结构（例如概率单纯形 $\Delta_d \coloneqq \{x\in{\mathbb{R}}^d_+ : \sum_{i=1}^d x_i = 1\}$），欧氏距离 $\frac{1}{2}\|x-y\|_2^2$ 不再贴合可行域形状。通过用与约束几何匹配的严格凸势函数生成 Bregman 散度，镜像下降在静态与对抗性在线优化中均可获得近乎无维数灾难的速率。

> [!NOTE] 定义 12.8（Bregman 散度、对偶范数与在线镜像下降）
> 设 $\mathcal{X}\subseteq{\mathbb{R}}^d$ 为非空闭凸集，配范数 $\|\cdot\|$ 及其**对偶范数** $\|g\|_* \coloneqq \sup_{\|x\|\le 1}\langle g, x\rangle$。设镜像映射 $h:\mathcal{D}\to{\mathbb{R}}$ 在相对内部 $\operatorname{ri}\mathcal{D}$ 上可微且关于 $\|\cdot\|$ 为 $1$-强凸（即 $h(x)\ge h(y)+\langle\nabla h(y), x-y\rangle + \frac{1}{2}\|x-y\|^2$），满足 $\mathcal{X}\subseteq\mathcal{D}$ 且 $\mathcal{X}\cap\operatorname{ri}\mathcal{D}\neq\emptyset$。 若定义域位于低维仿射空间，梯度按该仿射空间理解。
>
> 1. 由 $h$ 诱导的 **Bregman 散度**定义为
>
> $$
> D_h(x, y) \coloneqq h(x) - h(y) - \langle \nabla h(y),\, x - y\rangle
>     \ge \frac{1}{2}\|x - y\|^2,
>     \qquad x\in\mathcal{D},\ y\in\operatorname{ri}\mathcal{D}.
> $$
> 2. **在线凸优化与遗憾**（OCO）：在第 $t=1,\dots,T$ 轮，决策者选择 $x_t\in\mathcal{X}$，环境随后揭晓凸损失函数 $\ell_t:\mathcal{X}\to{\mathbb{R}}$（次梯度 $g_t\in\partial\ell_t(x_t)$）。相对于固定基准策略 $u\in\mathcal{X}$ 的累积**遗憾**定义为
>
> $$
> \operatorname{Regret}_T(u) \coloneqq \sum_{t=1}^{T}\bigl(\ell_t(x_t) - \ell_t(u)\bigr).
> $$
> 3. **在线镜像下降**（OMD）：给定学习率 $\eta>0$，每步以 Bregman 近端规则更新
>
> $$
> x_{t+1} \coloneqq \operatorname*{arg\,min}_{x\in\mathcal{X}}\Bigl\{\eta\langle g_t, x\rangle + D_h(x, x_t)\Bigr\}. \tag{12.14}
> $$
>
>   特例：(a) 取 $h(x)=\frac{1}{2}\|x\|_2^2$ 得 $D_h(x,y)=\frac{1}{2}\|x-y\|_2^2$，(12.14) 化为**欧氏投影**在线梯度下降 $x_{t+1}=\operatorname{Proj}_{\mathcal{X}}(x_t-\eta g_t)$；(b) 在**概率单纯形** $\Delta_d$ 上取负熵 $h(x)=\sum_{i=1}^d x_i\log x_i$（由 Pinsker 不等式关于 $\|\cdot\|_1$ 是 $1$-强凸的），$D_h(x,y)=\mathrm{KL}(x\|y)=\sum_{i=1}^d x_i\log\frac{x_i}{y_i}$，(12.14) 给出闭式**指数权重**更新 $x_{t+1,i} \propto x_{t,i}\exp(-\eta g_{t,i})$。

Bregman 散度虽一般不对称也不满足三角不等式，却精确继承了欧氏余弦定理的代数裂项结构。

> [!IMPORTANT] 引理 12.9（Bregman 三点恒等式）
> 对任意 $z\in\mathcal{D}$ 与 $x,y\in\operatorname{ri}\mathcal{D}$，恒成立
>
> $$
> \bigl\langle \nabla h(x) - \nabla h(y),\, z - x\bigr\rangle
>   = D_h(z, y) - D_h(z, x) - D_h(x, y). \tag{12.15}
> $$

**证明.** 将右端三个散度按定义展开并消去 $h(z), h(x), h(y)$：

$$
\begin{aligned}
D_h(z,y) - D_h(z,x) - D_h(x,y)
  &= -\langle\nabla h(y), z-y\rangle + \langle\nabla h(x), z-x\rangle + \langle\nabla h(y), x-y\rangle \\
  &= \langle\nabla h(x) - \nabla h(y),\, z - x\rangle,
\end{aligned}
$$

其中利用了 $(x-y)-(z-y)=x-z=-(z-x)$。 $\blacksquare$

> [!IMPORTANT] 定理 12.10（在线镜像下降的 $O(\sqrt{T})$ 遗憾界）
> 设 $h$ 关于范数 $\|\cdot\|$ 为 $1$-强凸，在线镜像下降 (12.14) 的各迭代点均落在 $\operatorname{ri}\mathcal{D}$（如负熵配合严格正初值），且各轮凸损失次梯度满足 $\|g_t\|_*\le G$（$t=1,\dots,T$）。则对任意固定比较点 $u\in\mathcal{X}$ 满足 $D_h(u, x_1)\le B$，恒有
>
> $$
> \operatorname{Regret}_T(u)
>   = \sum_{t=1}^{T}\bigl(\ell_t(x_t) - \ell_t(u)\bigr)
>   \le \frac{B}{\eta} + \frac{\eta G^2 T}{2}. \tag{12.16}
> $$
>
> 取最优学习率 $\eta = \frac{\sqrt{2B}}{G\sqrt{T}}$，得次线性遗憾 $\operatorname{Regret}_T(u) \le G\sqrt{2BT}$（平均每轮遗憾的上界为 $O(1/\sqrt{T})$；在概率单纯形上取负熵势函数即化为卷九第 9 章的乘法权重更新 MWU 策略）。

**证明.** 对第 $t$ 步极小化问题 (12.14) 应用凸约束一阶变分最优性条件（梯度在 $x_{t+1}$ 处为 $\eta g_t + \nabla h(x_{t+1}) - \nabla h(x_t)$），对任意 $u\in\mathcal{X}$ 有

$$
\bigl\langle \eta g_t + \nabla h(x_{t+1}) - \nabla h(x_t),\, u - x_{t+1}\bigr\rangle \ge 0.
$$

移项并对 $\langle\nabla h(x_{t+1})-\nabla h(x_t), u-x_{t+1}\rangle$ 应用引理 12.9（取 $z=u, x=x_{t+1}, y=x_t$），得

$$
\eta\langle g_t,\, x_{t+1} - u\rangle
  \le D_h(u, x_t) - D_h(u, x_{t+1}) - D_h(x_{t+1}, x_t).
$$

在左端补入并减去 $x_t$，即 $\eta\langle g_t, x_t - u\rangle = \eta\langle g_t, x_{t+1}-u\rangle + \eta\langle g_t, x_t - x_{t+1}\rangle$，再结合对偶范数不等式与 $1$-强凸性 $D_h(x_{t+1}, x_t)\ge \frac{1}{2}\|x_{t+1}-x_t\|^2$，得

$$
\begin{aligned}
\eta\langle g_t,\, x_t - u\rangle
  &\le D_h(u, x_t) - D_h(u, x_{t+1}) + \eta\|g_t\|_*\,\|x_t - x_{t+1}\| - \frac{1}{2}\|x_t - x_{t+1}\|^2 \\
  &\le D_h(u, x_t) - D_h(u, x_{t+1}) + \frac{\eta^2 G^2}{2},
\end{aligned}
$$

最后一步用到基本配方 $\eta G s - \frac{1}{2}s^2 \le \frac{1}{2}\eta^2 G^2$。由凸性 $\ell_t(x_t)-\ell_t(u)\le\langle g_t, x_t-u\rangle$，两边除以 $\eta$ 并对 $t=1,\dots,T$ 求和，中间 Bregman 散度精确裂项相消：

$$
\sum_{t=1}^{T}\bigl(\ell_t(x_t) - \ell_t(u)\bigr)
  \le \frac{D_h(u, x_1) - D_h(u, x_{T+1})}{\eta} + \frac{\eta G^2 T}{2}
  \le \frac{B}{\eta} + \frac{\eta G^2 T}{2},
$$

舍去非正项 $-D_h(u,x_{T+1})/\eta$ 即证 (12.16)。 $\blacksquare$

> [!IMPORTANT] 推论 12.11（单纯形上的维度指数压缩：指数权重 vs 欧氏 OGD）
> 在概率单纯形 $\Delta_d$ 上考虑分量有界的在线损失 $|g_{t,i}|\le 1$（即 $\|g_t\|_\infty \le 1$，但欧氏范数可达 $\|g_t\|_2 = \sqrt{d}$），取均匀初值 $x_1 = \frac{1}{d}\mathbf{1}$：
>
> - **欧氏投影 OGD**（配 $\|\cdot\|_2$）：$B = \frac{1}{2}\|u-x_1\|_2^2 \le \frac{1}{2}$，$G_2 = \sqrt{d}$，定理 12.10 给出 $\operatorname{Regret}_T \le \sqrt{d T}$；
> - **负熵指数权重**（EG）（配 $\|\cdot\|_1$）：$B = \mathrm{KL}(u\|x_1)\le \log d$，$G_\infty = 1$，定理 12.10 给出 $\operatorname{Regret}_T \le \sqrt{2 T \log d}$。
>
> 当专家/动作数 $d$ 极大时，匹配单纯形几何的负熵镜像映射将维度依赖从 $\sqrt{d}$ 指数级压缩为 $\sqrt{\log d}$。

#### 例 12.12（两专家交替对抗与步长缩放的必要性）

设 $d=2$，初始均匀权重 $x_1=(\frac{1}{2},\frac{1}{2})$，环境在奇数轮给出损失向量 $g_{2j-1}=(0,1)$、偶数轮给出 $g_{2j}=(1,0)$。若采用固定学习率 $\eta=\log 2$，第 $1$ 轮损失 $\frac{1}{2}$ 后权重变为 $(\frac{2}{3},\frac{1}{3})$，第 $2$ 轮损失升至 $\frac{2}{3}$ 且权重恢复均匀，每对轮次累积损失 $\frac{7}{6}$ 而固定专家损失均为 $1$，重复 $m$ 对产生线性遗憾 $m/6$。一般学习率 $\eta$ 下每对轮次遗憾为 $\frac{e^\eta}{1+e^\eta}-\frac{1}{2} \le \frac{\eta}{4}$（由中值定理与导数上界 $1/4$），因此对这个交替序列，取 $\eta = O(1/\sqrt{T})$ 即足以将总遗憾压至 $O(\sqrt{T})$。一般对抗序列还需兼顾初始项 $B/\eta$。

## 12.3 近端梯度加速（ISTA/FISTA）与 ADMM 算子分裂

现实中的统计与信号恢复问题通常呈现“光滑数据拟合 + 非光滑结构正则”的复合形式 $F(x)=f(x)+g(x)$。盲目采用次梯度法会使速率退化回缓慢的 $O(1/\sqrt{k})$；而借助第 11 章的近端算子 $\operatorname{prox}$ 保留非光滑结构，或通过变量分裂解耦线性算子与正则项，即可恢复最优光滑速率与高度并行性。

> [!NOTE] 定义 12.13（复合优化、近端梯度（ISTA）与快速迭代软阈值（FISTA））
> 考虑复合凸优化 $\min_{x\in{\mathbb{R}}^d} F(x) \coloneqq f(x) + g(x)$，其中 $f$ 凸且 $L$-光滑，$g$ 为正常闭凸函数。
>
> 1. **近端梯度法**（ISTA）：每步将 $f$ 替换为 $x_k$ 处的二次上界而保留 $g$ 原样，
>
> $$
> \begin{aligned}
> x_{k+1} = T_L(x_k)
>     &\coloneqq \operatorname*{arg\,min}_{z\in{\mathbb{R}}^d}\Bigl\{f(x_k)+\langle\nabla f(x_k), z-x_k\rangle \\
>     &\qquad\qquad\qquad + \frac{L}{2}\|z-x_k\|_2^2 + g(z)\Bigr\} \\
>     &= \operatorname{prox}_{\frac{1}{L}g}\!\left(x_k - \frac{1}{L}\nabla f(x_k)\right).
> \end{aligned}
> $$
>
>   当 $F(x)=\frac{1}{2}\|Ax-b\|_2^2 + \lambda\|x\|_1$（Lasso）时，$\operatorname{prox}_{\frac{\lambda}{L}\|\cdot\|_1}$ 即逐分量**软阈值算子** $\mathcal{S}_{\lambda/L}(v)_i=\operatorname{sign}(v_i)\max(|v_i|-\lambda/L, 0)$。
> 2. **FISTA 加速格式**：置 $y_1=x_0,\ t_1=1$，对 $k\ge 1$ 依次执行
>
> $$
> x_k = T_L(y_k),\qquad
>     t_{k+1} = \frac{1 + \sqrt{1 + 4t_k^2}}{2},\qquad
>     y_{k+1} = x_k + \frac{t_k - 1}{t_{k+1}}(x_k - x_{k-1}). \tag{12.17}
> $$

> [!IMPORTANT] 定理 12.14（FISTA 的 $O(1/k^2)$ 势能收敛定理）
> 在定义 12.13 的假设下，设 $F$ 存在全局极小点 $x^*$（$F^*\coloneqq F(x^*)$）。则 FISTA 序列 (12.17) 对一切 $k\ge 1$ 满足
>
> $$
> F(x_k) - F^* \le \frac{2L\|x_0 - x^*\|_2^2}{(k+1)^2}. \tag{12.18}
> $$
>
> 特别地，取 $g\equiv 0$ 即同时证得无约束光滑凸 Nesterov 加速梯度法的最优 $O(1/k^2)$ 速率。

**证明.** 首先建立**近端下降基本不等式**：对任意 $y, z\in{\mathbb{R}}^d$ 及 $p \coloneqq T_L(y)$，由 $p$ 的最优性存在 $s\in\partial g(p)$ 使 $\nabla f(y) + L(p-y) + s = 0$。结合 $f$ 的 $L$-光滑上界、$f$ 与 $g$ 的凸性下界得

$$
\begin{aligned}
F(p)
  &\le f(y) + \langle\nabla f(y), p-y\rangle + \frac{L}{2}\|p-y\|_2^2 + g(p) \\
  &\le f(z) + \langle\nabla f(y), p-z\rangle + \frac{L}{2}\|p-y\|_2^2 + g(z) + \langle s, p-z\rangle \\
  &= F(z) - L\langle p-y, p-z\rangle + \frac{L}{2}\|p-y\|_2^2
   = F(z) + \frac{L}{2}\Bigl(\|z-y\|_2^2 - \|z-p\|_2^2\Bigr),
\end{aligned}
$$

最后一步用到余弦恒等式 $-2\langle p-y, p-z\rangle + \|p-y\|_2^2 = \|z-y\|_2^2 - \|z-p\|_2^2$。由此得

$$
\frac{2}{L}\bigl(F(p) - F(z)\bigr) \le \|z - y\|_2^2 - \|z - p\|_2^2,
  \qquad \forall y,z\in{\mathbb{R}}^d. \tag{12.19}
$$

记 $\delta_k \coloneqq F(x_k) - F^*$ 与辅助向量 $u_k \coloneqq t_k x_k - (t_k - 1)x_{k-1} - x^*$。在 (12.19) 中取 $y=y_k, p=x_k$，分别令 $z=x_{k-1}$ 与 $z=x^*$：

$$
\begin{aligned}
\frac{2}{L}(\delta_k - \delta_{k-1}) &\le \|x_{k-1}-y_k\|_2^2 - \|x_{k-1}-x_k\|_2^2, \\
  \frac{2}{L}\delta_k &\le \|x^*-y_k\|_2^2 - \|x^*-x_k\|_2^2.
\end{aligned}
$$

将首式乘以 $t_k - 1$ 与次式相加，再两边同乘 $t_k$ 并利用递推恒等式 $t_k(t_k-1) = t_{k-1}^2$（对 $k\ge 2$，由 $t_k^2 - t_k = t_{k-1}^2$ 立即验证）：

$$
\begin{aligned}
\frac{2}{L}\bigl(t_k^2\delta_k - t_{k-1}^2\delta_{k-1}\bigr)
  &\le t_k\Bigl((t_k-1)\|x_{k-1}-y_k\|_2^2 + \|x^*-y_k\|_2^2\Bigr) \\
  &\quad - t_k\Bigl((t_k-1)\|x_{k-1}-x_k\|_2^2 + \|x^*-x_k\|_2^2\Bigr).
\end{aligned}
$$

对任意向量 $a,b,v$ 与标量 $t$，容易直接展开验证平方差恒等式

$$
t\bigl((t-1)\|a-v\|_2^2 + \|b-v\|_2^2\bigr) - t\bigl((t-1)\|a-c\|_2^2 + \|b-c\|_2^2\bigr)
  = \|t v - (t-1)a - b\|_2^2 - \|t c - (t-1)a - b\|_2^2
$$

（交叉项与常数项 $\|a\|_2^2, \|b\|_2^2, \langle a,b\rangle$ 全部消去）。代入 $a=x_{k-1}, b=x^*, v=y_k, c=x_k, t=t_k$，且由 (12.17) 恰有 $t_k y_k - (t_k-1)x_{k-1} - x^* = t_{k-1} x_{k-1} - (t_{k-1}-1)x_{k-2} - x^* = u_{k-1}$。因此能量势能 $E_k \coloneqq \frac{2}{L}t_k^2\delta_k + \|u_k\|_2^2$ 单调不增：

$$
\frac{2}{L}t_k^2\delta_k + \|u_k\|_2^2
  \le \frac{2}{L}t_{k-1}^2\delta_{k-1} + \|u_{k-1}\|_2^2
  \le \dots \le \frac{2}{L}t_1^2\delta_1 + \|u_1\|_2^2.
$$

对 $k=1$，$t_1=1, y_1=x_0, u_1=x_1-x^*$，直接由 (12.19)（取 $y=x_0, p=x_1, z=x^*$）得 $\frac{2}{L}\delta_1 + \|x_1-x^*\|_2^2 \le \|x_0-x^*\|_2^2$。最后由数学归纳法易见 $t_k \ge \frac{k+1}{2}$（因 $t_{k+1} = \frac{1+\sqrt{1+4t_k^2}}{2} > t_k + \frac{1}{2}$），故 $\delta_k \le \frac{L\|x_0-x^*\|_2^2}{2t_k^2} \le \frac{2L\|x_0-x^*\|_2^2}{(k+1)^2}$。 $\blacksquare$

另一大现代分裂引擎是交替方向乘子法（ADMM），它通过对增广 Lagrange 函数做交替块极小化，将耦合的凸优化拆分为可复用矩阵分解的线性求解与闭式近端步（本质等价于对偶问题上的 Douglas–Rachford 算子分裂）。

> [!NOTE] 定义 12.15（交替方向乘子法（ADMM）与增广 Lagrange 分裂）
> 考虑带线性耦合约束的凸优化问题
>
> $$
> \min_{x\in{\mathbb{R}}^n,\, z\in{\mathbb{R}}^m}\; f(x) + g(z)
>   \qquad\text{s.t.}\qquad
>   Ax + Bz = c, \tag{12.20}
> $$
>
> 其中 $f, g$ 为正常闭凸函数，$A\in{\mathbb{R}}^{p\times n}, B\in{\mathbb{R}}^{p\times m}, c\in{\mathbb{R}}^p$。给定罚参数 $\rho>0$，定义**增广 Lagrange 函数**
>
> $$
> L_\rho(x, z, y) \coloneqq f(x) + g(z) + y^T(Ax + Bz - c) + \frac{\rho}{2}\|Ax + Bz - c\|_2^2.
> $$
>
> ADMM 迭代依次交替更新：
>
> $$
> \begin{align*}
> x_{k+1} &= \operatorname*{arg\,min}_{x}\; L_\rho(x, z_k, y_k), \tag{12.21} \\
>   z_{k+1} &= \operatorname*{arg\,min}_{z}\; L_\rho(x_{k+1}, z, y_k), \tag{12.22} \\
>   y_{k+1} &= y_k + \rho(Ax_{k+1} + Bz_{k+1} - c). \tag{12.23}
> \end{align*}
> $$
>
> 记**原始残差** $r_k \coloneqq Ax_k + Bz_k - c$ 与**对偶残差** $s_k \coloneqq \rho A^T B(z_k - z_{k-1})$（在缩放对偶变量 $u_k \coloneqq y_k/\rho$ 下，常配配方写为 $u_{k+1} = u_k + r_{k+1}$）。对 Lasso 问题令 $x=z$，则 $x$-步退化为固定矩阵 $(A^T A + \rho I)$ 的线性方程（一次 Cholesky 分解可全程复用），$z$-步为软阈值 $\mathcal{S}_{\lambda/\rho}(x_{k+1}+u_k)$。

> [!IMPORTANT] 定理 12.16（ADMM 的残差与目标全局收敛定理）
> 设 (12.20) 中 $f,g$ 为正常闭凸函数，未增广 Lagrange 函数 $L_0(x,z,y)=f(x)+g(z)+y^T(Ax+Bz-c)$ 存在鞍点 $(x^*, z^*, y^*)$（最优值 $p^*\coloneqq f(x^*)+g(z^*)$），且子问题 (12.21)–(12.22) 均有解。则对任意 $\rho>0$，ADMM 迭代满足：
>
> 1. **Lyapunov 单调下降**：定义 $V_k \coloneqq \frac{1}{\rho}\|y_k - y^*\|_2^2 + \rho\|B(z_k - z^*)\|_2^2$，则对一切 $k\ge 1$ 成立
>
> $$
> V_{k+1} \le V_k - \rho\|r_{k+1}\|_2^2 - \rho\|B(z_{k+1} - z_k)\|_2^2. \tag{12.24}
> $$
> 2. **全局收敛**：原始残差 $r_k\to 0$、对偶残差 $s_k\to 0$，且目标函数值收敛于真最优值 $p_k \coloneqq f(x_k) + g(z_k) \to p^*$（$k\to\infty$）。

**证明.** (1) 首先由 $(x^*,z^*,y^*)$ 为 $L_0$ 的鞍点，有 $p^* = L_0(x^*,z^*,y^*) \le L_0(x_{k+1}, z_{k+1}, y^*) = p_{k+1} + (y^*)^T r_{k+1}$，即

$$
p^* - p_{k+1} \le (y^*)^T r_{k+1}. \tag{12.25}
$$

其次由 (12.21) 的一阶最优性条件与 $y_k + \rho(Ax_{k+1}+Bz_k-c) = y_{k+1} - \rho B(z_{k+1}-z_k)$，知 $0\in\partial f(x_{k+1}) + A^T\bigl(y_{k+1} - \rho B(z_{k+1}-z_k)\bigr)$，即 $x_{k+1}$ 极小化凸函数 $x\mapsto f(x) + \bigl(y_{k+1}-\rho B(z_{k+1}-z_k)\bigr)^T Ax$，对比 $x^*$ 得

$$
f(x_{k+1}) - f(x^*) \le -\bigl(y_{k+1} - \rho B(z_{k+1}-z_k)\bigr)^T A(x_{k+1} - x^*).
$$

同理，由 (12.22) 与 (12.23) 得 $0\in\partial g(z_{k+1}) + B^T y_{k+1}$，对比 $z^*$ 得 $g(z_{k+1}) - g(z^*) \le -y_{k+1}^T B(z_{k+1}-z^*)$。将两式相加并利用 $A(x_{k+1}-x^*) + B(z_{k+1}-z^*) = r_{k+1}$ 得

$$
p_{k+1} - p^* \le -y_{k+1}^T r_{k+1} + \rho\bigl(B(z_{k+1}-z_k)\bigr)^T\bigl(r_{k+1} - B(z_{k+1}-z^*)\bigr). \tag{12.26}
$$

将 (12.25) 与 (12.26) 相加并同乘 $2$：

$$
2(y_{k+1}-y^*)^T r_{k+1} - 2\rho\bigl(B(z_{k+1}-z_k)\bigr)^T r_{k+1} + 2\rho\bigl(B(z_{k+1}-z_k)\bigr)^T B(z_{k+1}-z^*) \le 0.
$$

代入两条精确平方恒等式（用 $y_{k+1}=y_k+\rho r_{k+1}$ 与 $B(z_{k+1}-z^*)=B(z_k-z^*)+B(z_{k+1}-z_k)$ 展开立得）：

$$
\begin{aligned}
2(y_{k+1}-y^*)^T r_{k+1} &= \frac{1}{\rho}\bigl(\|y_{k+1}-y^*\|_2^2 - \|y_k-y^*\|_2^2\bigr) + \rho\|r_{k+1}\|_2^2, \\
  2\bigl(B(z_{k+1}-z_k)\bigr)^T B(z_{k+1}-z^*) &= \|B(z_{k+1}-z^*)\|_2^2 - \|B(z_k-z^*)\|_2^2 + \|B(z_{k+1}-z_k)\|_2^2.
\end{aligned}
$$

最后对 $k\ge 1$ 处理交叉项 $-2\rho\bigl(B(z_{k+1}-z_k)\bigr)^T r_{k+1}$：由第 $k$ 步与第 $k-1$ 步的 $z,y$-更新最优性条件，同时有 $-B^T y_{k+1}\in\partial g(z_{k+1})$ 与 $-B^T y_k\in\partial g(z_k)$，次微分单调性给出 $\langle -B^T(y_{k+1}-y_k), z_{k+1}-z_k\rangle \ge 0$，由 $y_{k+1}-y_k=\rho r_{k+1}$ 恰知 $-\rho\bigl(B(z_{k+1}-z_k)\bigr)^T r_{k+1}\ge 0$。舍去此非负交叉项即得 $k\ge 1$ 时的 (12.24)。

(2) 将 (12.24) 从 $k=1$ 累加至 $\infty$ 得 $\sum_{k=2}^\infty\bigl(\rho\|r_k\|_2^2 + \rho\|B(z_k-z_{k-1})\|_2^2\bigr)\le V_1 < \infty$，故 $r_k\to 0$ 且 $B(z_k-z_{k-1})\to 0$，从而对偶残差 $s_k=\rho A^T B(z_k-z_{k-1})\to 0$。同时 $V_k\le V_1$（$k\ge 1$）保证序列 $\{y_k\}$ 与 $\{B(z_k-z^*)\}$ 一致有界。将 $r_{k+1}\to 0$ 与 $B(z_{k+1}-z_k)\to 0$ 代入双边夹逼式 (12.25)–(12.26)，两端同时趋于 $0$，立证 $\lim_{k\to\infty} p_k = p^*$。 $\blacksquare$

### 12.3.1 极大单调算子、Douglas–Rachford 分裂与 Chambolle–Pock PDHG

近端梯度法、ADMM 与外梯度法均可统一于更高抽象层级的**极大单调算子包含问题** $0\in (A + B)(x)$ 之中；这一算子视角同时导出了 Chambolle–Pock 原始–对偶混合梯度法：在处理成像全变差（TV）等含大型不可逆线性算子 $K$ 且对应近端映射具闭式解的问题时，它彻底避免了涉及 $K^T K$ 的线性方程组求解。

> [!NOTE] 定义 12.17（极大单调算子、预解演算与 Douglas–Rachford 分裂）
> 设集值算子 $T:{\mathbb{R}}^d\rightrightarrows{\mathbb{R}}^d$。
>
> 1. **极大单调算子**（maximal monotone operator）：若对所有 $u\in T(x), v\in T(y)$ 均有 $\langle u - v,\, x - y\rangle \ge 0$，称 $T$ 单调；若其图在包含序下极大（无法在保持单调性下增添任何点对），称 $T$ **极大单调**。典型实例包括：正常闭凸函数的次微分 $\partial f$，以及闭正常凸–凹函数的鞍点算子 $(x,y)\mapsto \bigl(\partial_x L(x,y),\, -\partial_y L(x,y)\bigr)$。
> 2. **预解算子与反射算子**：对步长 $\gamma>0$，定义**预解式**（resolvent）$J_{\gamma T} \coloneqq (I + \gamma T)^{-1}$ 与**Cayley 反射算子** $R_{\gamma T} \coloneqq 2 J_{\gamma T} - I$。由 Minty 定理，$T$ 极大单调当且仅当 $J_{\gamma T}$ 全局单值定义且强非扩张（故 $R_{\gamma T}$ 为 $1$-Lipschitz 非扩张算子）；当 $T = \partial f$ 时，预解式恰好退化为近端映射 $J_{\gamma\partial f} = \operatorname{prox}_{\gamma f}$。
> 3. **Douglas–Rachford（DR）分裂**：求解 $0\in (A + B)(x)$（$A, B$ 极大单调）的 DR 迭代定义为不动点映射 $T_{\mathrm{DR}} \coloneqq \frac{1}{2}(I + R_{\gamma A} R_{\gamma B})$：
>
> $$
> z_{k+1} = T_{\mathrm{DR}}(z_k)
>     = z_k + J_{\gamma A}\bigl(2 J_{\gamma B}(z_k) - z_k\bigr) - J_{\gamma B}(z_k).
> $$
>
>   由于 $R_{\gamma A} R_{\gamma B}$ 非扩张，$T_{\mathrm{DR}}$ 为 $\frac{1}{2}$-平均（强非扩张）算子。若包含问题有解，则 $T_{\mathrm{DR}}$ 存在不动点，由 Krasnosel'skii–Mann 不动点定理，$z_k\to z^*$ 且 $x^* = J_{\gamma B}(z^*)$ 满足 $0\in (A+B)(x^*)$。特别地，定义 12.15 中的 **ADMM 严格等价于在 Fenchel 对偶问题上执行 Douglas–Rachford 分裂**。

当目标形如 $\min_{x\in{\mathbb{R}}^n} f(x) + g(K x)$（如二维图像去噪中的各向同性总变差 $g(\nabla x)$），在 $f(x)=\|x-b\|_2^2/2$ 时，直接按 $z=Kx$ 分裂的 ADMM 须在每步求解线性系统 $(I + \rho K^T K)x = \text{rhs}$；若 $K$ 无快速对角化结构（如非结构网格或 Radon 层析算子），求解线性系统将极其昂贵。**Chambolle–Pock 算法**通过显式解耦 $K$ 与 $K^T$，彻底避免了涉及耦合算子 $K^T K$ 的矩阵求逆。

> [!IMPORTANT] 定理 12.18（Chambolle–Pock 原始–对偶混合梯度法（PDHG）收敛定理）
> 考虑复合凸鞍点问题
>
> $$
> \min_{x\in{\mathbb{R}}^n}\; f(x) + g(K x)
>   \;\Longleftrightarrow\;
>   \min_{x\in{\mathbb{R}}^n}\sup_{y\in{\mathbb{R}}^m}\; \mathcal{L}(x, y) \coloneqq f(x) + \langle K x, y\rangle - g^*(y),
> $$
>
> 其中 $f, g$ 为正常闭凸函数，$K\in{\mathbb{R}}^{m\times n}$，且存在鞍点 $u^*=(x^*, y^*)$。选定步长 $\tau, \sigma > 0$，**Chambolle–Pock（PDHG）算法**每步仅执行两次近端映射与两次矩阵–向量乘，从而彻底回避涉及耦合算子 $K^T K$ 的线性方程求解；当 $\operatorname{prox}_{\tau f}$ 与 $\operatorname{prox}_{\sigma g^*}$ 均具闭式表达时，单步迭代无需任何线性系统求解：
>
> $$
> \begin{aligned}
>     x_{k+1} &= \operatorname{prox}_{\tau f}\bigl(x_k - \tau K^T y_k\bigr), \\
>     \bar{x}_{k+1} &= 2 x_{k+1} - x_k, \\
>     y_{k+1} &= \operatorname{prox}_{\sigma g^*}\bigl(y_k + \sigma K \bar{x}_{k+1}\bigr).
>   \end{aligned} \tag{12.27}
> $$
>
> 记联合变量 $u_k \coloneqq (x_k, y_k)$ 与分块对称矩阵 $M \coloneqq \begin{pmatrix}\frac{1}{\tau} I_n & -K^T \\ -K & \frac{1}{\sigma} I_m\end{pmatrix}$。若步长满足 $\tau\sigma\|K\|_2^2 < 1$，则：
>
> 1. $M\succ 0$ 严格对称正定，迭代 (12.27) 等价于针对极大单调鞍点算子 $\mathcal{T}(x,y) \coloneqq \bigl(\partial f(x) + K^T y,\ \partial g^*(y) - K x\bigr)$ 的预条件近端点步 $0 \in \mathcal{T}(u_{k+1}) + M(u_{k+1} - u_k)$；
> 2. **$M$-度量 Fejér 单调与遍历 $O(1/N)$ 对偶间隙**：对一切 $k\ge 0$ 成立 $\|u_{k+1} - u^*\|_M^2 \le \|u_k - u^*\|_M^2 - \|u_{k+1} - u_k\|_M^2$（故 $u_k\to \tilde{u}^*$ 收敛至鞍点），且遍历均值 $\widehat{x}_N \coloneqq \frac{1}{N}\sum_{k=1}^N x_k,\ \widehat{y}_N \coloneqq \frac{1}{N}\sum_{k=1}^N y_k$ 对任意固定 $u=(x,y)$ 满足
>
> $$
> \mathcal{L}(\widehat{x}_N, y) - \mathcal{L}(x, \widehat{y}_N)
>     \le \frac{1}{2N}\|u_0 - u\|_M^2. \tag{12.28}
> $$

**证明.** (1) 由 Schur 补判据，$M\succ 0$ 当且仅当 $\frac{1}{\tau}I_n\succ 0$ 且 $\frac{1}{\sigma}I_m - \tau K K^T \succ 0$，这精确等价于 $\tau\sigma\|K\|_2^2 < 1$。将近端映射 (12.27) 按一阶最优性条件展开：

$$
\begin{aligned}
0 &\in \partial f(x_{k+1}) + \frac{1}{\tau}(x_{k+1} - x_k) + K^T y_k \\
    &= \bigl(\partial f(x_{k+1}) + K^T y_{k+1}\bigr) + \frac{1}{\tau}(x_{k+1}-x_k) - K^T(y_{k+1}-y_k), \\
  0 &\in \partial g^*(y_{k+1}) + \frac{1}{\sigma}(y_{k+1} - y_k) - K(2x_{k+1} - x_k) \\
    &= \bigl(\partial g^*(y_{k+1}) - K x_{k+1}\bigr) - K(x_{k+1} - x_k) + \frac{1}{\sigma}(y_{k+1} - y_k).
\end{aligned}
$$

叠写为向量形式恰为 $M(u_k - u_{k+1}) \in \mathcal{T}(u_{k+1})$。

(2) 对任意 $u=(x,y)$，由 $f$ 与 $g^*$ 的凸性及上式次梯度包含关系得

$$
\begin{aligned}
&\mathcal{L}(x_{k+1}, y) - \mathcal{L}(x, y_{k+1})
  \le \langle M(u_k - u_{k+1}),\, u_{k+1} - u\rangle \\
  &\quad = \frac{1}{2}\Bigl(\|u_k - u\|_M^2 - \|u_{k+1} - u\|_M^2 - \|u_{k+1} - u_k\|_M^2\Bigr),
\end{aligned}
$$

其中用到 $M$-内积余弦恒等式 $2\langle a-b, b-c\rangle_M = \|a-c\|_M^2 - \|b-c\|_M^2 - \|a-b\|_M^2$。取 $u = u^*$，由鞍点性质 $\mathcal{L}(x_{k+1}, y^*) - \mathcal{L}(x^*, y_{k+1}) \ge 0$ 立得 Fejér 收缩 $\|u_{k+1}-u^*\|_M^2 \le \|u_k-u^*\|_M^2 - \|u_{k+1}-u_k\|_M^2$。故序列有界且相邻差趋零，由包含式和 $\mathcal{T}$ 的闭图性，每个聚点均为鞍点。再对任一聚点应用上述收缩即得全序列收敛。对一般固定 $u=(x,y)$，将上式对 $k=0,\dots,N-1$ 求和、裂项相消并利用 $\mathcal{L}(\cdot,y)$ 的凸性与 $\mathcal{L}(x,\cdot)$ 的凹性（Jensen 不等式）即得 (12.28)。 $\blacksquare$

表 12.1 汇总了本章五大优化引擎的适用结构、单步开销与收敛速度。




**表 12.1：现代一阶、拟 Newton、分裂与在线优化引擎的收敛率与单步代价**


| 优化引擎 | 适用问题结构 | 单步计算代价 | 理论收敛率 / 遗憾 |
| --- | --- | --- | --- |
| GD / ISTA | 光滑 / 复合凸 | $1$ 次梯度 (+$\operatorname{prox}$) | $O(1/k)$；强凸 $O(\kappa\log\frac{1}{\varepsilon})$ |
| NAG / FISTA | 光滑 / 复合凸 | $1$ 次梯度 (+$\operatorname{prox}$) | $O(1/k^2)$；强凸参数调优后 $O(\sqrt{\kappa}\log\frac{1}{\varepsilon})$ |
| L-BFGS | 光滑无约束/盒约束 | $1$ 次梯度 + $O(md)$ | 固定内存一般无超线性保证 |
| ADMM | 可分裂约束 $Ax+Bz=c$ | 复用分解 + $\operatorname{prox}$ | 残差与目标全局收敛 |
| 负熵 OMD | 单纯形在线凸优化 | $O(d)$ 指数权重 | $\operatorname{Regret}_T = O(\sqrt{T\log d})$ |

## 12.4 数值实验：病态 Lasso 四引擎对比与单纯形在线遗憾

本节以纯 Python（NumPy / SciPy）构建两项定量对照实验：

1. **病态 Lasso 基准（$\kappa(A^T A)=10^4$）上的四引擎速度对比**：在同一 $60\times 40$ 病态稀疏回归问题上比较 ISTA、FISTA、ADMM（Cholesky 预分解复用）以及对 Huber 平滑替代（平滑参数 $\delta=10^{-4}$）运行的 `L-BFGS-B`，以高精度参考解 $F^*$ 量化原始非光滑目标的真实子最优误差 $F(x_k)-F^*$；
2. **高维单纯形（$d=64, T=800$）上的在线镜像下降对比**：对比负熵指数权重（EG）与欧氏投影 OGD（带精确单纯形欧氏投影）在分量有界独立随机损失序列上的累积遗憾与 $\operatorname{Regret}_T/\sqrt{T}$ 标度，与推论 12.11 的上界比较。

### 病态 Lasso 四引擎收敛对比与单纯形在线镜像遗憾

```python
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

rng = np.random.default_rng(12)

def soft(v, tau):
    return np.sign(v) * np.maximum(np.abs(v) - tau, 0.0)

# 1. 构造条件数 1e4 的病态 Lasso 基准 (m=60, d=40)
m, d = 60, 40
U, _ = np.linalg.qr(rng.standard_normal((m, d)))
V, _ = np.linalg.qr(rng.standard_normal((d, d)))
svals = np.geomspace(1.0, 1e-2, d)
A = U @ np.diag(svals) @ V.T
x_true = np.zeros(d)
x_true[:6] = rng.standard_normal(6) * 2.0
b = A @ x_true + 0.05 * rng.standard_normal(m)
lam = 0.08
L = float(svals[0] ** 2)
AtA, Atb = A.T @ A, A.T @ b

def obj(x):
    r = A @ x - b
    return 0.5 * float(r @ r) + lam * float(np.sum(np.abs(x)))

# 高精度参考最优值 (ADMM 4000 步)
rho_r = 0.2
cf_r = cho_factor(AtA + rho_r * np.eye(d))
xr = zr = ur = np.zeros(d)
for _ in range(4000):
    xr = cho_solve(cf_r, Atb + rho_r * (zr - ur))
    zr = soft(xr + ur, lam / rho_r)
    ur = ur + xr - zr
f_star = obj(zr)
# 用残差缩放给参考值附上对偶误差界
yr = A @ zr - b
yr /= max(1.0, np.max(np.abs(A.T @ yr)) / lam)
assert abs(f_star + 0.5 * (yr @ yr) + b @ yr) < 1e-12

# ISTA, FISTA 与 ADMM (300 步追踪真实目标误差)
x_is = np.zeros(d)
x_fi = y_fi = np.zeros(d)
t_fi = 1.0
rho = 0.2
cf = cho_factor(AtA + rho * np.eye(d))
x_ad = z_ad = u_ad = np.zeros(d)

for k in range(1, 301):
    x_is = soft(x_is - (AtA @ x_is - Atb) / L, lam / L)
    p = soft(y_fi - (AtA @ y_fi - Atb) / L, lam / L)
    t_nxt = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t_fi * t_fi))
    y_fi = p + ((t_fi - 1.0) / t_nxt) * (p - x_fi)
    x_fi, t_fi = p, t_nxt
    x_ad = cho_solve(cf, Atb + rho * (z_ad - u_ad))
    z_ad = soft(x_ad + u_ad, lam / rho)
    u_ad = u_ad + x_ad - z_ad
    if k in (50, 150, 300):
        e_is = max(0.0, obj(x_is) - f_star)
        e_fi = max(0.0, obj(x_fi) - f_star)
        e_ad = max(0.0, obj(z_ad) - f_star)
        print(f"k={k:3d} ISTA={e_is:.2e} "
              f"FISTA={e_fi:.2e} ADMM={e_ad:.2e}")

# Huber 平滑 Lasso 上运行 L-BFGS-B (delta=1e-4)
delta = 1e-4
def huber_val_grad(x):
    r = A @ x - b
    ax = np.abs(x)
    h = np.where(ax <= delta, 0.5 * x * x / delta,
                 ax - 0.5 * delta)
    gh = np.where(ax <= delta, x / delta, np.sign(x))
    return (0.5 * float(r @ r) + lam * float(np.sum(h)),
            A.T @ r + lam * gh)

res = minimize(huber_val_grad, np.zeros(d), jac=True,
               method="L-BFGS-B", options={"gtol": 1e-10})
e_lbfgs = obj(res.x) - f_star
assert e_lbfgs < 1e-4 and obj(x_fi) < obj(x_is)
print(f"L-BFGS(Huber) nit={res.nit} err={e_lbfgs:.2e}")

# 2. 单纯形 Delta64 在线学习: 负熵 EG vs 欧氏投影 OGD
def proj_simplex(v):
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    k = ind[cond][-1]
    theta = cssv[k - 1] / k
    return np.maximum(v - theta, 0.0)

D, T = 64, 800
losses = rng.uniform(0.0, 1.0, (T, D))
losses[:, 0] *= 0.85  # 隐含微弱最优专家
best_cum = float(np.min(np.sum(losses, axis=0)))

x_eg = np.full(D, 1.0 / D)
x_og = np.full(D, 1.0 / D)
eta_eg = np.sqrt(2.0 * np.log(D) / T)
eta_og = 1.0 / np.sqrt(D * T)
cum_eg = cum_og = 0.0
for t in range(T):
    g = losses[t]
    cum_eg += float(x_eg @ g)
    cum_og += float(x_og @ g)
    w = x_eg * np.exp(-eta_eg * g)
    x_eg = w / np.sum(w)
    x_og = proj_simplex(x_og - eta_og * g)

reg_eg = cum_eg - best_cum
reg_og = cum_og - best_cum
assert reg_eg < reg_og
print(f"OCO D={D} T={T}: EG_reg={reg_eg:.2f} "
      f"OGD_reg={reg_og:.2f}")
print(f"Regret/sqrt(T): EG={reg_eg/np.sqrt(T):.3f} "
      f"OGD={reg_og/np.sqrt(T):.3f}")
```

**实际运行输出与解读**：

```text
k= 50 ISTA=2.97e-03 FISTA=2.87e-05 ADMM=1.42e-09
k=150 ISTA=4.12e-06 FISTA=3.99e-08 ADMM=0.00e+00
k=300 ISTA=1.58e-10 FISTA=1.33e-11 ADMM=0.00e+00
L-BFGS(Huber) nit=325 err=5.24e-05
OCO D=64 T=800: EG_reg=42.33 OGD_reg=58.31
Regret/sqrt(T): EG=1.497 OGD=2.062
```

实验结果清晰勾勒出不同几何与曲率机制的效率鸿沟：(1) 在条件数高达 $10^4$ 的病态 Lasso 基准上，$k=50$ 步时 ISTA 误差仍为 $2.97\times 10^{-3}$，FISTA 借助外推加速将其压低两个数量级至 $2.87\times 10^{-5}$，而 ADMM 通过一次 Cholesky 预分解直接跨过病态曲率谷底，$k=50$ 步即达 $1.42\times 10^{-9}$、$k=150$ 步已触及双精度极限；对 Huber 平滑替代（$\delta=10^{-4}$）运行的 `L-BFGS-B` 经 $325$ 步将原非光滑目标误差降至 $5.24\times 10^{-5}$（其迭代数受 Huber 尖点曲率 $\lambda/\delta$ 增大影响，原目标误差至多为平滑目标的优化误差加上 $\lambda d\delta/2$）。(2) 在 $64$ 维概率单纯形 $T=800$ 轮在线决策中，负熵指数权重（EG）累积遗憾为 $42.33$（$\operatorname{Regret}_T/\sqrt{T}=1.497$），显著优于欧氏投影 OGD 的 $58.31$（$2.062$），两者均低于推论 12.11 的最坏情形上界。单个维数的试验无法判定维数依赖阶。

> [!NOTE] 多维视角与跨卷贯通：变分力学、对偶几何与博弈均衡
> 本章四大引擎分别与全书前后各卷构成深刻呼应：
>
> 1. **微分方程与连续极限视角**：光滑凸情形下，动量随迭代变化的 Nesterov 加速在适当的连续极限下对应二阶耗散力学 ODE $\ddot{X} + \frac{3}{t}\dot{X} + \nabla f(X) = 0$；而无约束镜像下降在光滑且 Hessian 正定的镜像势下对应自然梯度流（将在卷七第 5 章与信息几何 Fisher 度量合流）。
> 2. **算法博弈论与极小极大接口**：若每位参与者均满足定理 12.10 的次线性外部遗憾界，则在有限零和双人博弈中，时间平均策略趋近混合 Nash 均衡集；在一般有限博弈中，经验联合分布趋近粗相关均衡集（卷九第 9 章）。均衡求解还将在第 13 章拓展为极小极大鞍点外梯度法。
> 3. **高维统计与稀疏恢复接口**：近端软阈值 ISTA/FISTA 与 ADMM 为第 6 章压缩感知基追踪与卷七第 5 章高维稀疏回归提供核心求解引擎，而 Cholesky 预分解复用正是第 2 章稠密线性代数在优化内循环中的直接红利。

## 本章习题

1. **12.1** **[基础]**  设镜像势函数取欧氏平方 $h(x)=\frac{1}{2}\|x\|_2^2$ 与单纯形负熵 $h(x)=\sum_{i=1}^d x_i\log x_i$。分别计算对应的 Bregman 散度 $D_h(x,y)$，并严格推导式 (12.14) 在两种情形下的闭式迭代公式（欧氏投影梯度与指数权重更新）。
2. **12.2** **[基础]**  考虑二维病态二次函数 $f(x,y)=\frac{1}{2}(x^2 + \kappa y^2)$（$\kappa>1$），初值 $z_0=(1, 1/\kappa)^T$。求每步精确一维线搜索步长 $\alpha_* = \frac{g^T g}{g^T H g}$ 及第 $k$ 步函数比值 $f(z_k)/f(z_0)$ 的精确闭式表达式；当 $\kappa=100$ 时算出使 $f(z_k)/f(z_0)\le 10^{-6}$ 的最小步数。
3. **12.3** **[进阶]**  设 Lasso 目标 $F(x)=\frac{1}{2}\|Ax-b\|_2^2+\lambda\|x\|_1$（$\lambda\ge 0$）。用次微分最优性条件求使零向量 $x^*=0$ 成为全局最优解的最小阈值 $\lambda_{\max}$；进一步验证在非退化 $1$-维设计 $A=a\in{\mathbb{R}}^m\setminus\{0\}$ 以及列正交设计 $A^T A = I_d$ 下，取步长 $1/L = 1/\|A^T A\|_2$ 的近端梯度 ISTA 从任意初值出发均仅需 $1$ 步即可精确命中全局最优解。
4. **12.4** **[进阶]**  证明在无先验总轮数 $T$ 知识时，如何通过对定理 12.10 施用**倍增技巧**（doubling trick，依次在长度 $2^0, 2^1, 2^2,\dots$ 的时段内重启学习率）保持全局 $O(G\sqrt{BT})$ 遗憾界，并求出由各段完整上界求和得到的常数放大因子。
5. **12.5** **[挑战]**  证明凸且 $L$-光滑函数必满足余强制性 $\langle\nabla f(x)-\nabla f(y), x-y\rangle \ge \frac{1}{L}\|\nabla f(x)-\nabla f(y)\|_2^2$；再利用该不等式证明在 $\mu$-强凸且 $L$-光滑条件下，梯度下降取步长 $\eta = \frac{2}{L+\mu}$ 时严格满足 $\|x_{k+1}-x^*\|_2 \le \frac{\kappa-1}{\kappa+1}\|x_k-x^*\|_2$。
6. **12.6** **[编程]**  编写自包含 Python 程序验证两类典型现象：（a）在二维病态二次谷底 $f(x,y)=\frac{1}{2}(x^2+100y^2)$ 初值 $(1,0.01)$ 上比较精确线搜索 GD、步长越界 $\eta=2.05/L$ 发散与 Nesterov 加速（记录非单调目标反弹次数及加入梯度重启后的加速步数）；（b）在对角病态 Lasso 基准 $a=(1, 0.1), b=(2,1), \lambda=0.02$ 上验证 ISTA 沿弱方向达到 $1\%$ 相对误差的精确首步 $k=459$，并对比 FISTA 与 ADMM 步数。
