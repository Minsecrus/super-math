# 第 13 章 非凸优化、鞍点博弈、黎曼流形与零阶优化

> [!TIP] 离开凸碗：鞍点陷阱、博弈螺线与弯曲流形
> 当目标函数不再全局凸时，一阶梯度为零不再意味着全局最优：它可能是山脊上的**严格鞍点**（沿某些方向向上弯曲、沿另一些方向向下弯曲），使纯梯度法在稳定流形上无限停滞；而在两人零和博弈 $\min_x\max_y x y$ 中，双方同时沿各自瞬时最有利的梯度迈步 $z_{k+1}=z_k-\eta(\nabla_x f,-\nabla_y f)$，非但无法抵达唯一纳什鞍点 $(0,0)$，半径平方反而每步膨胀为 $1+\eta^2$ 倍，形成向外发散的螺线轨迹。
>
> 另一方面，大量现代核心任务——低秩矩阵补全、主成分分析（PCA）、对抗生成训练与黑盒超参数调优——自然落于非凸地貌、双人博弈、正交矩阵流形或无梯度黑盒之上。本章建立超越凸分析的四大现代优化范式：
>
> 1. **非凸一阶、方差缩减与鞍点逃逸**：确立非凸光滑 GD/SGD 的驻点收敛率，证明无凸性假设的 Polyak–Ł{}ojasiewicz（PL）全局线性收敛与有限和 SVRG 方差缩减线性收敛，并剖析扰动梯度下降逃离严格鞍点的负曲率放大机制；
> 2. **极小极大博弈与外梯度收缩**：完整证明双线性博弈中同时 GD 膨胀、交替 GD 困于不变椭圆轨道而 Korpelevich 外梯度法严格线性收缩的机制，并将其推广至一般单调算子；
> 3. **黎曼流形与无导数优化**：完整推导 Stiefel 与 Grassmann 流形的切空间投影、QR 回缩与极分解回缩，并建立高斯平滑零阶梯度估计与高斯过程贝叶斯优化框架。

## 13.1 非凸光滑梯度法、PL 条件、SVRG 与严格鞍点逃逸

在一般非凸光滑函数上，寻找全局极小点在最坏情形下是 NP-难的，因此一阶理论将目标转为寻找**$\varepsilon$-近似一阶驻点**（$\|\nabla f(x)\|_2\le\varepsilon$），并进一步刻画何时一阶驻点即全局最优（PL 条件）或可自动绕开鞍点（二阶驻点）。

> [!IMPORTANT] 定理 13.1（非凸光滑 GD 与 SGD 的一阶驻点收敛率）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 为 $L$-光滑且下有界（$f^*\coloneqq\inf_{x\in{\mathbb{R}}^d} f(x)>-\infty$）。
>
> 1. **确定性梯度下降**（GD）：取 $x_{t+1}=x_t-\eta\nabla f(x_t)$（$0<\eta\le 1/L$），对一切 $T\ge 1$ 成立
>
> $$
> \min_{0\le t<T}\|\nabla f(x_t)\|_2^2
>     \le \frac{1}{T}\sum_{t=0}^{T-1}\|\nabla f(x_t)\|_2^2
>     \le \frac{2\bigl(f(x_0) - f^*\bigr)}{\eta T}. \tag{13.1}
> $$
>
>   取 $\eta=1/L$，达 $\|\nabla f(x)\|_2\le\varepsilon$ 需 $O(L(f(x_0)-f^*)/\varepsilon^2)$ 步。
> 2. **随机梯度下降**（SGD）：设随机预言机 $g_t$ 满足条件无偏 $\mathbb{E}[g_t\mid\mathcal{F}_t]=\nabla f(x_t)$ 与有界方差 $\mathbb{E}[\|g_t-\nabla f(x_t)\|_2^2\mid\mathcal{F}_t]\le\sigma^2$。取 $x_{t+1}=x_t-\eta g_t$（$0<\eta\le 1/L$）并从 $\{0,\dots,T-1\}$ 均匀抽样指标 $\tau$，则
>
> $$
> \mathbb{E}\|\nabla f(x_\tau)\|_2^2
>     \le \frac{2\bigl(f(x_0) - f^*\bigr)}{\eta T} + L\eta\sigma^2. \tag{13.2}
> $$
>
>   取 $\eta = \min\bigl(\frac{1}{L}, \sqrt{\frac{2(f(x_0)-f^*)}{L\sigma^2 T}}\bigr)$，得最优随机驻点率 $\mathbb{E}\|\nabla f(x_\tau)\|_2^2 = O\bigl(\frac{L\Delta_0}{T} + \frac{\sigma\sqrt{L\Delta_0}}{\sqrt{T}}\bigr)$（其中 $\Delta_0\coloneqq f(x_0)-f^*$）。

**证明.** (1) 由 $L$-光滑下降引理（第 12 章）与 $\eta\le 1/L$（故 $\eta - \frac{L\eta^2}{2} \ge \frac{\eta}{2}$），得

$$
f(x_{t+1}) \le f(x_t) - \left(\eta - \frac{L\eta^2}{2}\right)\|\nabla f(x_t)\|_2^2
  \le f(x_t) - \frac{\eta}{2}\|\nabla f(x_t)\|_2^2.
$$

移项并对 $t=0,\dots,T-1$ 求和，裂项相消得 $\frac{\eta}{2}\sum_{t=0}^{T-1}\|\nabla f(x_t)\|_2^2 \le f(x_0)-f(x_T)\le f(x_0)-f^*$，同除以 $\frac{\eta T}{2}$ 即证 (13.1)。

(2) 对 $x_{t+1}=x_t-\eta g_t$ 应用下降引理并对 $\mathcal{F}_t$ 取条件期望，利用方差分解 $\mathbb{E}[\|g_t\|_2^2\mid\mathcal{F}_t] = \|\nabla f(x_t)\|_2^2 + \mathbb{E}[\|g_t-\nabla f(x_t)\|_2^2\mid\mathcal{F}_t] \le \|\nabla f(x_t)\|_2^2 + \sigma^2$：

$$
\mathbb{E}[f(x_{t+1})\mid\mathcal{F}_t]
  \le f(x_t) - \eta\|\nabla f(x_t)\|_2^2 + \frac{L\eta^2}{2}\bigl(\|\nabla f(x_t)\|_2^2 + \sigma^2\bigr)
  \le f(x_t) - \frac{\eta}{2}\|\nabla f(x_t)\|_2^2 + \frac{L\eta^2\sigma^2}{2}.
$$

取全期望、对 $t=0,\dots,T-1$ 累加并除以 $\frac{\eta T}{2}$，即证 (13.2)。 $\blacksquare$

事实上，第 12 章中导出线性收敛的关键条件并非强凸性本身，而是更弱且允许显著非凸性的梯度支配条件。

> [!NOTE] 定义 13.2（Polyak–Ł{}ojasiewicz（PL）条件）
> 设可微函数 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 下有界（$f^*=\inf f$）。若存在常数 $\mu>0$ 使对一切 $x\in{\mathbb{R}}^d$ 均有
>
> $$
> \frac{1}{2}\|\nabla f(x)\|_2^2 \ge \mu\bigl(f(x) - f^*\bigr), \tag{13.3}
> $$
>
> 称 $f$ 满足**$\mu$-PL 条件**。显然所有满足 PL 条件的函数中，任何驻点（$\nabla f(x)=0$）必为全局极小点，但极小点集合不必唯一也不必凸（例如一维非凸函数 $f(t)=t^2+3\sin^2 t$，或过参数化非线性最小二乘 $\frac{1}{2}\|\Phi(x)-y\|_2^2$ 当 Jacobian 满足 $\lambda_{\min}(D\Phi(x)D\Phi(x)^T)\ge\mu$ 时均满足 PL 条件）。

> [!IMPORTANT] 推论 13.3（PL 条件下的非凸全局线性收敛）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 为 $L$-光滑且满足 $\mu$-PL 条件（无需任何凸性）。则梯度下降取 $\eta=1/L$ 对一切 $t\ge 0$ 满足全局线性收敛
>
> $$
> f(x_t) - f^* \le \left(1 - \frac{\mu}{L}\right)^t \bigl(f(x_0) - f^*\bigr).
> $$

**证明.** 将下降引理 $f(x_{t+1}) \le f(x_t) - \frac{1}{2L}\|\nabla f(x_t)\|_2^2$ 与 PL 不等式 (13.3) 直接联立，得 $f(x_{t+1})-f^* \le f(x_t)-f^* - \frac{\mu}{L}(f(x_t)-f^*) = \bigl(1-\frac{\mu}{L}\bigr)(f(x_t)-f^*)$，递推即证。 $\blacksquare$

#### 例 13.4（非凸 PL 函数与过参数化非线性最小二乘）

PL 条件无需全局凸性甚至允许存在连续的非孤立极小点流形：

1. 一维函数 $f(t)=t^2+3\sin^2 t$ 在 $t=\frac{\pi}{2}+k\pi$ 处二阶导数 $f''(t)=2+6\cos(2t)=-4<0$，严格非凸，但对一切 $t\in{\mathbb{R}}$ 均有 $\frac{1}{2}(f'(t))^2\ge\frac{1}{12}f(t)$（习题 13.2），梯度下降从任意初值出发均以全局线性速率收敛至 $t^*=0$。
2. 在过参数化非线性回归 $f(x)=\frac{1}{2}\|\Phi(x)-y\|_2^2$（参数维数 $d\ge n$，映射 $\Phi:{\mathbb{R}}^d\to{\mathbb{R}}^n$ 可微）中，若 Jacobian 在可行区域一致满行秩且满足 $\lambda_{\min}(D\Phi(x)D\Phi(x)^T)\ge\mu>0$，则直接计算梯度范数得

$$
\|\nabla f(x)\|_2^2
    = \|D\Phi(x)^T(\Phi(x)-y)\|_2^2
    \ge \mu\|\Phi(x)-y\|_2^2
    = 2\mu f(x) \ge 2\mu(f(x)-f^*),
$$

  从而该高度非凸的过参数化经验风险自动满足 $\mu$-PL 条件，这正是现代宽神经网络快速零损失拟合的核心机制（第 17 章）。

在经验风险极小化 $f(x)=\frac{1}{m}\sum_{i=1}^m f_i(x)$ 中，普通 SGD 受制于常方差 $\sigma^2$ 只能以定步长停留在噪声球内或以衰减步长慢速收敛。利用周期性全梯度快照作控制变量中心化，可将梯度方差随迭代接近最优点而同步压缩至零。

> [!IMPORTANT] 定理 13.5（SVRG 随机方差缩减梯度的线性收敛）
> 设有限和目标 $f(x)=\frac{1}{m}\sum_{i=1}^m f_i(x)$ 中每个分量 $f_i$ 凸且 $L$-光滑，整体 $f$ 为 $\mu$-强凸（条件数 $\kappa=L/\mu$，唯一极小点 $x^*$）。**SVRG 算法**按轮（epoch）$s=0,1,\dots$ 运行：每轮开始计算一次全梯度 $\nabla f(\tilde{x}^{(s)})$，置 $x_0=\tilde{x}^{(s)}$，随后执行 $K$ 步内循环——独立均匀抽取 $i_t\in\{1,\dots,m\}$，构造方差缩减梯度
>
> $$
> v_t \coloneqq \nabla f_{i_t}(x_t) - \nabla f_{i_t}(\tilde{x}^{(s)}) + \nabla f(\tilde{x}^{(s)}),
>   \qquad
>   x_{t+1} = x_t - \eta v_t, \tag{13.4}
> $$
>
> 轮末取平均 $\tilde{x}^{(s+1)} \coloneqq \frac{1}{K}\sum_{t=0}^{K-1} x_t$。取 $\eta = \frac{1}{10L}$ 与 $K = \lceil 20\kappa\rceil$，则给定本轮快照后的条件期望满足
>
> $$
> \mathbb{E}\bigl[f(\tilde{x}^{(s+1)}) - f^*\mid\tilde{x}^{(s)}\bigr]
>   \le \frac{7}{8}\bigl(f(\tilde{x}^{(s)}) - f^*\bigr). \tag{13.5}
> $$
>
> 总分量梯度求值次数仅为 $O\bigl((m + \kappa)\log(1/\varepsilon)\bigr)$，将样本量 $m$ 与条件数 $\kappa$ 从全梯度下降的乘积 $O(m\kappa\log(1/\varepsilon))$ 解耦为相加。

**证明.** 固定一轮并简记快照 $\tilde{x}\coloneqq\tilde{x}^{(s)}$。先证**快照方差缩减界**：对任一分量 $f_i$，构造非负凸且 $L$-光滑函数 $\phi_i(z)\coloneqq f_i(z)-f_i(x^*)-\langle\nabla f_i(x^*), z-x^*\rangle$（极小值 $0$ 在 $x^*$ 达到）。由 $\phi_i(x-\frac{1}{L}\nabla\phi_i(x))\ge 0$ 与下降引理得 $\frac{1}{2L}\|\nabla f_i(x)-\nabla f_i(x^*)\|_2^2 \le \phi_i(x)$。对 $i\in\{1,\dots,m\}$ 求均匀期望，因 $\mathbb{E}[\nabla f_i(x^*)]=\nabla f(x^*)=0$，线性项精确消去，得 $\mathbb{E}\|\nabla f_i(x)-\nabla f_i(x^*)\|_2^2 \le 2L(f(x)-f^*)$。现将 $v_t$ 改写为 $\bigl(\nabla f_{i_t}(x_t)-\nabla f_{i_t}(x^*)\bigr) - \bigl(\nabla f_{i_t}(\tilde{x})-\nabla f_{i_t}(x^*)-\nabla f(\tilde{x})\bigr)$，利用 $\|a-b\|_2^2\le 2\|a\|_2^2+2\|b\|_2^2$ 与 $\mathbb{E}\|Z-\mathbb{E} Z\|_2^2\le\mathbb{E}\|Z\|_2^2$（条件在 $x_t$ 下），得

$$
\mathbb{E}[\|v_t\|_2^2\mid x_t]
  \le 2\mathbb{E}\|\nabla f_i(x_t)-\nabla f_i(x^*)\|_2^2 + 2\mathbb{E}\|\nabla f_i(\tilde{x})-\nabla f_i(x^*)\|_2^2
  \le 4L\bigl(f(x_t)-f^* + f(\tilde{x})-f^*\bigr).
$$

接下来展开单步距离平方并利用无偏性 $\mathbb{E}[v_t\mid x_t]=\nabla f(x_t)$ 与凸性 $\langle\nabla f(x_t), x_t-x^*\rangle\ge f(x_t)-f^*$：

$$
\begin{aligned}
\mathbb{E}[\|x_{t+1}-x^*\|_2^2\mid x_t]
  &= \|x_t-x^*\|_2^2 - 2\eta\langle\nabla f(x_t), x_t-x^*\rangle + \eta^2\mathbb{E}[\|v_t\|_2^2\mid x_t] \\
  &\le \|x_t-x^*\|_2^2 - 2\eta(1 - 2\eta L)\bigl(f(x_t)-f^*\bigr) + 4\eta^2 L\bigl(f(\tilde{x})-f^*\bigr).
\end{aligned}
$$

取全期望并对 $t=0,\dots,K-1$ 累加，舍去 $\mathbb{E}\|x_K-x^*\|_2^2\ge 0$，并用 $\mu$-强凸性 $\|\tilde{x}-x^*\|_2^2 \le \frac{2}{\mu}(f(\tilde{x})-f^*)$：

$$
2\eta(1-2\eta L)\sum_{t=0}^{K-1}\mathbb{E}[f(x_t)-f^*]
  \le \left(\frac{2}{\mu} + 4\eta^2 L K\right)\bigl(f(\tilde{x})-f^*\bigr).
$$

两边同除以 $2\eta(1-2\eta L)K$ 并由 Jensen 不等式 $f(\tilde{x}^{(s+1)})\le\frac{1}{K}\sum_{t=0}^{K-1}f(x_t)$，得收缩因子 $\frac{1}{\mu\eta(1-2\eta L)K}+\frac{2\eta L}{1-2\eta L}$。代入 $\eta=\frac{1}{10L}$ 与 $K\ge\frac{20L}{\mu}$，该因子至多为 $\frac{1}{1.6}+\frac{0.2}{0.8} = \frac{5}{8}+\frac{2}{8} = \frac{7}{8}$，证毕。 $\blacksquare$

> **注 13.6（有限和复杂度对比与非凸 SVRG 推广）**：
在现代大规模经验风险最小化中，常见样本量 $m=10^6$、条件数 $\kappa=10^4$。三类一阶算法的单样本梯度求值复杂度对比鲜明：全梯度下降需 $O(m\kappa\log\frac{1}{\varepsilon})\approx 10^{10}\log\frac{1}{\varepsilon}$ 次分量求值；普通 SGD 摆脱了 $m$ 的线性依赖，却因常方差 $\sigma^2$ 退化为次线性 $O(\sigma^2/(\mu\varepsilon))$；而 SVRG 每轮仅耗 $m+2K=m+2\lceil 20\kappa\rceil$ 次求值，总代价 $O\bigl((m+\kappa)\log\frac{1}{\varepsilon}\bigr)\approx 10^6\log\frac{1}{\varepsilon}$，相比全梯度法提速近四个数量级。即使放弃凸性，将 SVRG 运用于一般非凸 $L$-光滑有限和问题（各分量均 $L$-光滑，轮长取 $K\asymp m$、步长取适当小常数乘以 $1/(Lm^{2/3})$ 并随机选择输出点），亦可把寻找 $\varepsilon$-驻点的分量求值复杂度从确定性 GD 的 $O(m/\varepsilon^2)$ 降至 $O(m + m^{2/3}/\varepsilon^2)$。

最后，在一般非凸光滑优化中，若初值恰好落在严格鞍点的稳定流形上，确定性梯度下降可能收敛至鞍点。

> [!NOTE] 定义 13.7（严格鞍点、负曲率方向与扰动梯度下降）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 为 $C^2$ 且具有 $L$-Lipschitz 梯度与 $\rho$-Lipschitz Hessian。
>
> 1. 若 $\nabla f(x_s)=0$ 且 $\lambda_{\min}(\nabla^2 f(x_s)) = -\gamma < 0$，称 $x_s$ 为**严格鞍点**，对应最小特征值的单位特征向量 $e_1$ 为**负曲率逃逸方向**。
> 2. 若点 $x$ 满足 $\|\nabla f(x)\|_2\le\varepsilon$ 且 $\lambda_{\min}(\nabla^2 f(x))\ge -\sqrt{\rho\varepsilon}$，称其为**$\varepsilon$-二阶驻点**。若每个非极小驻点均有负曲率，则精确二阶驻点必为局部极小点。
> 3. **扰动梯度下降**（PGD）：每当检测到 $\|\nabla f(x_t)\|_2\le g_{\mathrm{th}}$ 且距上次扰动已过 $t_{\mathrm{th}}$ 步时，向迭代点注入小半径各向同性球内均匀扰动 $\xi\sim\mathrm{Unif}(B(0,r))$，随后继续运行标准 GD。

在严格鞍点 $x_s$ 的局部二次近似 $f(x_s+\delta)\approx f(x_s)+\frac{1}{2}\delta^T H \delta$ 下，沿负曲率特征方向 $e_1$（特征值 $-\gamma<0$），每步梯度更新将分量按 $\delta_{t+1,1}=(1+\eta\gamma)\delta_{t,1}$ 指数放大。下面的命题在考虑三阶 Hessian 变化的前提下，定量刻画了扰动梯度下降如何以高概率迅速逃离严格鞍点。

> [!IMPORTANT] 命题 13.8（负曲率指数放大与严格鞍点逃逸机理）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 具有 $L$-Lipschitz 梯度与 $\rho$-Lipschitz Hessian，$x_s$ 为 $\gamma$-严格鞍点（$\nabla f(x_s)=0$，$\lambda_{\min}(\nabla^2 f(x_s))=-\gamma<0$，单位特征向量 $e_1$）。考虑两条从 $x_s$ 邻域出发的梯度下降轨迹 $x_t, x_t'$（步长 $0<\eta\le 1/L$），初值仅沿负曲率方向相差 $x_0' - x_0 = r_0 e_1$（$r_0>0$）。对给定步数 $T\ge 1$，记耦合半径 $R \coloneqq \frac{1}{3\eta\rho T}$；若两轨迹在 $T$ 步内均留在球 $B(x_s, R)$ 中，则其差向量 $w_t \coloneqq x_t' - x_t$ 满足指数分离下界
>
> $$
> \|w_t\|_2 \ge \frac{1}{2}(1 + \eta\gamma)^t r_0,
>   \qquad \forall t\le T. \tag{13.6}
> $$
>
> 由此推出当 $\frac{\gamma}{\rho r_0}\ge e$ 时，取 $T_s \coloneqq \bigl\lceil\frac{2}{\eta\gamma}\ln\frac{\gamma}{\rho r_0}\bigr\rceil$ 与对应半径 $R_s \coloneqq \frac{1}{3\eta\rho T_s} = \Theta\!\left(\frac{\gamma}{\rho\ln(\gamma/(\rho r_0))}\right)$，至少有一条轨迹必在 $T_s$ 步内逃出 $B(x_s, R_s)$；因而在球 $B(x_s, r)$ 内被困于鞍点附近的“滞留区域”沿 $e_1$ 方向的切片厚度至多为 $r_0$，若 $0<\delta_{\mathrm{fail}}<1$，且下述 $r_0$ 仍满足上述比值条件，取 $r_0 = \delta_{\mathrm{fail}}\, r/\sqrt{d}$ 即可保证单次均匀球扰动以至少 $1-\delta_{\mathrm{fail}}$ 的概率在 $\widetilde{O}(1/(\eta\gamma))$ 步内成功逃逸。

**证明.** 记 $H \coloneqq \nabla^2 f(x_s)$ 与 $M \coloneqq I - \eta H$。由微积分基本定理，两轨迹之差满足线性化误差方程

$$
w_{t+1} = w_t - \eta\bigl(\nabla f(x_t') - \nabla f(x_t)\bigr)
  = M w_t - \eta \Delta_t w_t,
$$

其中 $\Delta_t \coloneqq \int_0^1 \bigl(\nabla^2 f(x_t + \tau w_t) - H\bigr)\mathrm{d}\tau$。因 $B(x_s, R)$ 为凸集且 $x_t, x_t'\in B(x_s, R)$，由 Hessian 的 $\rho$-Lipschitz 连续性知 $\|\Delta_t\|_2 \le \rho R$。又由 $H$ 的特征值落于 $[-\gamma, L]$ 及 $0<\eta\le 1/L$，有 $0\preceq M \preceq (1+\eta\gamma)I$，故 $\|M\|_2 = 1+\eta\gamma$，且 $M^t w_0 = (1+\eta\gamma)^t r_0 e_1$。

将递推展开为 $w_t = p_t + q_t$，其中 $p_t \coloneqq M^t w_0$、$q_t \coloneqq -\eta\sum_{\tau=0}^{t-1} M^{t-1-\tau}\Delta_\tau w_\tau$。对 $t=0,1,\dots,T$ 用数学归纳法证 $\|q_t\|_2 \le \frac{1}{2}\|p_t\|_2 = \frac{1}{2}(1+\eta\gamma)^t r_0$：当 $t=0$ 时 $q_0=0$ 平凡成立；设对一切 $\tau < t$ 成立，则 $\|w_\tau\|_2 \le \|p_\tau\|_2 + \|q_\tau\|_2 \le \frac{3}{2}(1+\eta\gamma)^\tau r_0$，于是

$$
\begin{aligned}
\|q_t\|_2
  &\le \eta\sum_{\tau=0}^{t-1} \|M\|_2^{t-1-\tau}\,\|\Delta_\tau\|_2\,\|w_\tau\|_2 \\
  &\le \eta\rho R\sum_{\tau=0}^{t-1} (1+\eta\gamma)^{t-1-\tau}\cdot\frac{3}{2}(1+\eta\gamma)^\tau r_0 \\
  &= \frac{3}{2}\eta\rho R\,t\,(1+\eta\gamma)^{t-1} r_0 \\
  &\le \frac{3}{2}\eta\rho R T\,(1+\eta\gamma)^t r_0
   = \frac{1}{2}\|p_t\|_2,
\end{aligned}
$$

最后一步用到 $3\eta\rho R T = 1$。由三角不等式得 $\|w_t\|_2 \ge \|p_t\|_2 - \|q_t\|_2 \ge \frac{1}{2}(1+\eta\gamma)^t r_0$，即证 (13.6)。最后，因 $\gamma\le L$ 故 $0<\eta\gamma\le 1$，从而 $\ln(1+\eta\gamma)>\frac{\eta\gamma}{2}$；取 $T=T_s=\bigl\lceil\frac{2}{\eta\gamma}\ln\frac{\gamma}{\rho r_0}\bigr\rceil$（$\frac{\gamma}{\rho r_0}\ge e$）得 $\|w_{T_s}\|_2 > \frac{1}{2}\exp(\frac{\eta\gamma}{2}T_s)r_0 \ge \frac{\gamma}{2\rho}$，而 $2R_s = \frac{2}{3\eta\rho T_s} \le \frac{\gamma}{3\rho\ln(\gamma/(\rho r_0))} \le \frac{\gamma}{3\rho} < \frac{\gamma}{2\rho}$，与两轨迹同留 $B(x_s, R_s)$ 必有 $\|w_{T_s}\|_2\le 2R_s$ 矛盾，故至少一条轨迹必在 $T_s$ 步内逃出。

同一论证对初始间距至少为 $r_0$ 的任意两点仍成立，故滞留区域的每条平行于 $e_1$ 的切片直径至多为 $r_0$。记 $v_d$ 为单位球体积，由截面积分及 $v_{d-1}/v_d=\Gamma(1+d/2)/(\sqrt\pi\,\Gamma((d+1)/2))\le\sqrt d$（用 Gamma 函数的对数凸性），滞留概率不超过 $r_0 v_{d-1}/(r v_d)\le\delta_{\mathrm{fail}}$。 $\blacksquare$

### 13.1.1 约束非线性规划、非光滑非凸优化与结构化拓展

当非凸优化进一步叠加非线性等式/不等式约束、局部不可微结构，或引入分布不确定性、上下层博弈及多目标权衡时，需要在无约束光滑梯度框架之外建立更完备的最优性条件与算法工具。

> [!NOTE] 定义 13.9（非线性规划约束规范（LICQ / MFCQ）、SQP 与非凸增广 Lagrange 法）
> 考虑光滑非线性规划（NLP）：
>
> $$
> \min_{x\in{\mathbb{R}}^n}\; f(x)
>   \qquad\text{s.t.}\qquad
>   c_i(x) = 0\ (i\in\mathcal{E}),\quad c_i(x) \le 0\ (i\in\mathcal{I}), \tag{13.7}
> $$
>
> 在可行点 $x^*$ 处记活动约束集 $\mathcal{A}(x^*) \coloneqq \mathcal{E}\cup\{i\in\mathcal{I} : c_i(x^*)=0\}$ 与 Lagrange 函数 $L(x,\lambda) \coloneqq f(x) + \sum_{i\in\mathcal{E}\cup\mathcal{I}}\lambda_i c_i(x)$。
>
> 1. **约束规范（Constraint Qualifications）**：为使非线性约束流形在 $x^*$ 处的切锥与线性化可行方向锥重合从而保证 KKT 为局部极小必要条件，两类最核心的正则性假设为：
>
> - **线性无关约束规范（LICQ）**：活动约束梯度族 $\{\nabla c_i(x^*) : i\in\mathcal{A}(x^*)\}$ 线性无关。LICQ 蕴含 KKT 必要条件成立且 Lagrange 乘子向量 $\lambda^*$ *唯一*；
> - **Mangasarian–Fromovitz 约束规范（MFCQ）**：等式约束梯度 $\{\nabla c_i(x^*) : i\in\mathcal{E}\}$ 线性无关，且存在方向 $d\in{\mathbb{R}}^n$ 满足 $\nabla c_i(x^*)^T d = 0$（$i\in\mathcal{E}$）及 $\nabla c_i(x^*)^T d < 0$（$i\in\mathcal{A}(x^*)\cap\mathcal{I}$）。按定义即有 $\text{LICQ}\Rightarrow\text{MFCQ}$，而在局部极小点处，MFCQ 充要刻画了 KKT 乘子集合非空且*有界*。
> 2. **序贯二次规划（SQP）与活动集 / 增广 Lagrange 法**：**SQP** 在每步 $(x_k, \lambda_k)$ 对 Lagrange 函数作二次近似、对约束作一阶线性化，用活动集或内点法求解二次规划子问题
>
> $$
> \min_{p\in{\mathbb{R}}^n}\; \nabla f(x_k)^T p + \frac{1}{2} p^T H_k p
>     \quad\text{s.t.}\quad
>     \begin{cases}
>       c_i(x_k) + \nabla c_i(x_k)^T p = 0, & i\in\mathcal{E}, \\
>       c_i(x_k) + \nabla c_i(x_k)^T p \le 0, & i\in\mathcal{I},
>     \end{cases}
> $$
>
>   其中 $H_k \approx \nabla^2_{xx} L(x_k, \lambda_k)$（精确 Hessian 或阻尼 BFGS 近似），全局化常采用精确 $\ell_1$ 评价函数 $\phi_1(x;\mu) = f(x) + \mu\bigl(\sum_{i\in\mathcal{E}}|c_i(x)| + \sum_{i\in\mathcal{I}}\max(0,c_i(x))\bigr)$（$\mu>\|\lambda^*\|_\infty$）配线搜索或滤子法；在 LICQ、严格互补、二阶充分条件与二阶导数局部 Lipschitz 条件下，采用精确 Hessian 和单位步长的 SQP 局部等价于对 KKT 系统施以 Newton 法，达局部二次收敛。对超大规模问题，**非凸增广 Lagrange 法（ALM）**极小化 $L_\rho(x,\lambda) = f(x) + \lambda^T c(x) + \frac{\rho}{2}\|c(x)\|_2^2$（不等式引入松弛或采用 Powell–Hestenes–Rockafellar 截断形式）。对等式约束更新 $\lambda_{k+1} = \lambda_k + \rho c(x_{k+1})$，在上述正则条件及局部子问题精确求解下只需*有限*罚参数 $\rho > \rho_0$ 即可局部精确收敛，避免纯二次罚函数 $\rho\to\infty$ 导致的严重病态。

当非凸目标同时丧失连续可微性（如含绝对值、铰链损失、神经网络 ReLU 或特征值极值）时，凸次微分不再适用，需要借助几乎处处可微性建立广义次微分体系。

> [!NOTE] 定义 13.10（Clarke 广义次微分、弱凸函数与 DC / 束方法）
> 设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 局部 Lipschitz 连续（由 Rademacher 定理几乎处处可微，不可微零测集记作 $\Omega_f$）。
>
> 1. **Clarke 广义方向导数与次微分**：定义 **Clarke 广义方向导数**
>
> $$
> f^\circ(x; v) \coloneqq \limsup_{\substack{y\to x\\ t\downarrow 0}} \frac{f(y + t v) - f(y)}{t},
> $$
>
>   以及非空紧凸集**Clarke 广义次微分**（Clarke generalized subdifferential）：
>
> $$
> \begin{aligned}
> \partial_C f(x)
>     &\coloneqq \operatorname{conv}\Bigl\{\lim_{k\to\infty}\nabla f(x_k) : x_k\to x,\ x_k\notin\Omega_f\Bigr\} \\
>     &= \bigl\{g\in{\mathbb{R}}^d : \langle g, v\rangle \le f^\circ(x; v),\ \forall v\in{\mathbb{R}}^d\bigr\}.
> \end{aligned}
> $$
>
>   对 $C^1$ 函数有 $\partial_C f(x) = \{\nabla f(x)\}$；对凸函数它与普通次微分 $\partial f(x)$ 一致；任何局部极小点 $x^*$ 必满足 **Clarke 驻点条件** $0\in\partial_C f(x^*)$。
> 2. **$\rho$-弱凸函数与近端平滑化**：若存在 $\rho>0$ 使 $x\mapsto f(x) + \frac{\rho}{2}\|x\|_2^2$ 为凸函数，称 $f$ **$\rho$-弱凸**（典型涵盖凸 Lipschitz 与Jacobian 为 Lipschitz 的光滑映射的复合 $h(c(x))$，如相位恢复与鲁棒 $\ell_1$ 回归）。只要取步长 $0<\lambda < \rho^{-1}$，Moreau 包络 $e_\lambda f(x) = \inf_z\{f(z)+\frac{1}{2\lambda}\|z-x\|_2^2\}$ 仍处处 $C^1$ 光滑，且 $\|\nabla e_\lambda f(x)\|_2 \le \varepsilon$ 直接保证 $x$ 在半径 $O(\lambda\varepsilon)$ 内临近一个近似 Clarke 驻点。在目标下有界、随机次梯度无偏且二阶矩一致有界并适当选取步长时，随机次梯度法能以 $O(\varepsilon^{-4})$ 复杂度找到近似驻点。
> 3. **DC 规划与束方法**：若非凸目标可写作两凸函数之差 $f(x) = g(x) - h(x)$（**DC 规划**，Difference of Convex），**凸–凹过程（DCA / CCCP）**每步取 $s_k\in\partial h(x_k)$ 并将凹部线性化，求解凸子问题 $x_{k+1}\in\operatorname*{arg\,min}_x\{g(x) - \langle s_k, x\rangle\}$，保证函数值单调不增；若 $g,h$ 在全空间有限且其中之一强凸，则每个聚点 $\bar{x}$ 均满足 $\partial g(\bar{x})\cap\partial h(\bar{x})\ne\emptyset$；对一般非光滑非凸函数，**束方法**（bundle methods）累积历史次梯度构造分段线性切平面模型并辅以近端信赖域稳定项控制步长。

最后，本节将非凸与对偶分析拓展至三类广泛出现在机器学习、控制与运筹决策中的结构化优化范式。

> [!IMPORTANT] 命题 13.11（Wasserstein 分布鲁棒优化（DRO）、双层优化（MPEC）与 Pareto 最优性）
> 1. **鲁棒优化与 Wasserstein DRO（衔接第 16 章最优传输）**：在数据分布存在偏移风险时，围绕经验测度 $\widehat{\mathbb{P}}_n \coloneqq \frac{1}{n}\sum_{i=1}^n \delta_{\xi_i}$ 构造半径 $\varepsilon>0$ 的 $1$-Wasserstein 球 $\mathcal{B}_\varepsilon(\widehat{\mathbb{P}}_n) \coloneqq \{\mathbb{Q} : W_1(\mathbb{Q}, \widehat{\mathbb{P}}_n)\le\varepsilon\}$（样本空间为 ${\mathbb{R}}^d$，距离由范数 $\|\cdot\|$ 诱导），定义**分布鲁棒优化（DRO）**极小极大目标
>
> $$
> \min_{x\in\mathcal{X}}\; \sup_{\mathbb{Q}\in\mathcal{B}_\varepsilon(\widehat{\mathbb{P}}_n)} \mathbb{E}_{\xi\sim\mathbb{Q}}\bigl[\ell(x, \xi)\bigr].
> $$
>
>   设 $\ell(x,\cdot)$ 连续且至多线性增长。由强对偶定理，内层最坏期望可写为
>
> $$
> \sup_{\mathbb{Q}\in\mathcal{B}_\varepsilon(\widehat{\mathbb{P}}_n)} \mathbb{E}_{\mathbb{Q}}[\ell(x,\xi)]
>     = \inf_{\lambda \ge 0}\left\{\lambda\varepsilon + \frac{1}{n}\sum_{i=1}^{n}
>       \sup_{\xi}\bigl(\ell(x, \xi) - \lambda\|\xi - \xi_i\|\bigr)\right\}. \tag{13.8}
> $$
>
>   若 $\ell(x,\xi)=\phi(x^T\xi)$，且 $\phi$ 为 $L_\phi$-Lipschitz 函数，则在式 (13.8) 中取 $\lambda=L_\phi\|x\|_*$，可知最坏期望至多比经验平均损失高 $\varepsilon L_\phi\|x\|_*$。对线性损失 $\ell(x,\xi)=x^T\xi$，取 $L_\phi=1$ 即可达到上界，得到**显式对偶范数正则化**
>
> $$
> \sup_{W_1(\mathbb{Q},\widehat{\mathbb{P}}_n)\le\varepsilon} \mathbb{E}_{\mathbb{Q}}[x^T \xi]
>     = \frac{1}{n}\sum_{i=1}^{n} x^T \xi_i + \varepsilon \|x\|_*, \tag{13.9}
> $$
>
>   从而为统计学习中的 $\ell_1 / \ell_2$ 范数正则化赋予了严格的分布鲁棒几何解释。
> 2. **双层优化与带均衡约束规划（Bilevel / MPEC）**：上层决策 $x\in{\mathbb{R}}^p$ 通过下层最优响应 $y^*(x)\in\operatorname*{arg\,min}_{y\in\mathcal{Y}(x)} f(x,y)$ 间接影响目标 $\min_x F(x, y^*(x))$（涵盖超参数优化、元学习与 Stackelberg 博弈）。当无约束下层光滑强凸（$\nabla_y f(x,y^*)=0,\ \nabla^2_{yy} f\succ 0$）时，直接调用第 1 章定理 1.13 的隐函数伴随求导即得精确**超梯度**（hypergradient）：
>
> $$
> \nabla_x \bigl(F(x, y^*(x))\bigr)
>     = \nabla_x F(x, y^*) - \nabla^2_{xy} f(x, y^*)\bigl[\nabla^2_{yy} f(x, y^*)\bigr]^{-1}\nabla_y F(x, y^*).
> $$
>
>   若下层含不等式约束 $g(x,y)\le 0$，在下层凸且满足 Slater 条件时，将最优性等价替换为下层 KKT 系统便导出含互补约束 $0\le\lambda\perp -g(x,y)\ge 0$ 的**带均衡约束数学规划（MPEC）**。若将互补性写成乘积等式并保留两项非负约束，则在双活动点处乘积梯度为零，在单活动点处乘积梯度与活动约束梯度成比例，故处处违背 MFCQ。可采用正则化松弛（如 Scholtes 松弛 $\lambda_i(-g_i)\le t,\ t\downarrow 0$）或 Mordukhovich 驻点分析。
> 3. **多目标优化与 Pareto 最优性**：考虑同时极小化 $F(x)=(f_1(x),\dots,f_m(x))^T$，其中 $x\in\mathcal{X}$。若不存在 $x\in\mathcal{X}$ 使所有 $f_j(x)\le f_j(x^*)$ 且至少一项严格小于，则称 $x^*\in\mathcal{X}$ 为 **Pareto 最优解**（非支配解）。全体 Pareto 最优解的像构成 **Pareto 前沿**。
>
>   当各 $w_j>0$ 时，加权和 $\sum_j w_j f_j(x)$ 的每个极小解都是 Pareto 最优解。若 $\mathcal{X}$ 为凸集且各 $f_j$ 均为凸函数，则对任意 Pareto 最优解，都存在一组非负且不全为零的权重，使它成为加权和的极小解。例如在 $[0,1]$ 上同时极小化 $t^2$ 与 $(1-t)^2$ 时，区间内每一点都是 Pareto 最优解，而加权和的极小点 $t=w_2/(w_1+w_2)$ 只有在某个权重为零时才能取到端点。
>
>   对非凸问题，线性标量化可能遗漏部分前沿。取参考点 $z_j^{\mathrm{utop}} < \inf_{x\in\mathcal{X}} f_j(x)$，通过选择适当的正权重，**加权切比雪夫标量化** $\min_{x\in\mathcal{X}}\max_j w_j(f_j(x)-z_j^{\mathrm{utop}})$ 可恢复任意 Pareto 最优解。

**证明.** 先证式 (13.9)。由第 16 章 Kantorovich–Rubinstein 对偶定理及 $\xi\mapsto x^T\xi$ 的 Lipschitz 常数 $\|x\|_*$，对任意 $\mathbb{Q}\in\mathcal{B}_\varepsilon(\widehat{\mathbb{P}}_n)$ 有

$$
\mathbb{E}_{\mathbb{Q}}[x^T\xi] - \frac{1}{n}\sum_{i=1}^{n} x^T\xi_i
  \le \|x\|_*\, W_1(\mathbb{Q}, \widehat{\mathbb{P}}_n)
  \le \varepsilon \|x\|_*.
$$

取 $\|v\|=1$ 且 $x^T v = \|x\|_*$，将每个样本 $\xi_i$ 平移至 $\xi_i+\varepsilon v$。这一运输方案的代价为 $\varepsilon$，线性损失的均值增加了 $\varepsilon\|x\|_*$，恰好达到上界。

再看多目标优化。若 $x$ 支配 $x^*$，则任意严格正权的加权和在 $x$ 处都更小，故其极小解必为 Pareto 最优。反过来，在凸问题中，若 $x^*$ 为 Pareto 最优解，则凸集 $F(\mathcal{X})+{\mathbb{R}}_+^m$ 与开凸集 $\{y:y_j<f_j(x^*)\ \forall j\}$ 不相交。取分离超平面的法向量 $w\ne 0$ 指向前者。由前者沿各坐标正向无界知 $w\ge 0$，而 $F(x^*)$ 位于两集合的公共边界上，故 $w^T F(x)\ge w^T F(x^*)$ 对所有可行 $x$ 成立。

对加权切比雪夫标量化，取 $w_j\coloneqq(f_j(x^*)-z_j^{\mathrm{utop}})^{-1}$，则目标值在 $x^*$ 处为 $1$。若某个可行点的目标值小于 $1$，其各分量就都严格优于 $x^*$，与 Pareto 最优性矛盾。 $\blacksquare$

## 13.2 极小极大鞍点博弈、外梯度法与极限环陷阱

从单目标非凸优化迈向两人零和博弈与生成对抗训练，优化目标转为寻找**极小极大鞍点**。此时向量场不再是任何标量势函数的梯度，而是带有强旋转（反对称）分量的算子，导致普通梯度下降失效。

> [!NOTE] 定义 13.12（极小极大问题、同时/交替 GDA 与外梯度法）
> 考虑光滑两人零和博弈的**极小极大问题**
>
> $$
> \min_{x\in{\mathbb{R}}^{d_x}}\max_{y\in{\mathbb{R}}^{d_y}}\; f(x, y).
> $$
>
> 记联合变量 $z \coloneqq (x, y)\in{\mathbb{R}}^d$（$d=d_x+d_y$）与**鞍点梯度算子** $F(z) \coloneqq \bigl(\nabla_x f(x,y),\, -\nabla_y f(x,y)\bigr)$。点 $z^*=(x^*,y^*)$ 为局部纳什鞍点必满足 $F(z^*)=0$。给定步长 $\eta>0$，三类基础迭代为：
>
> 1. **同时梯度下降-上升**（Sim-GDA）：$z_{k+1} = z_k - \eta F(z_k)$；
> 2. **交替梯度下降-上升**（Alt-GDA）：$x_{k+1}=x_k-\eta\nabla_x f(x_k,y_k)$，$y_{k+1}=y_k+\eta\nabla_y f(x_{k+1},y_k)$；
> 3. **Korpelevich 外梯度法**（EG）：先用完整步长得到预测点 $w_k$，再用预测点处的向量场从原点 $z_k$ 修正更新：
>
> $$
> w_k = z_k - \eta F(z_k),\qquad
>     z_{k+1} = z_k - \eta F(w_k). \tag{13.10}
> $$

外梯度法可以看成以 $z_k$ 为初值，对隐式近端点方程 $z=z_k-\eta F(z)$ 作两次不动点迭代。它用完整步长预测，在旋转向量场上能产生向心阻尼。

> [!IMPORTANT] 定理 13.13（双线性博弈膨胀 vs 外梯度法收缩与一般单调算子收敛）
> 1. **单位双线性博弈** $f(x,y)=x y$（$F(z)=Jz$，其中 $J=\begin{pmatrix}0 & 1\\ -1 & 0\end{pmatrix}$ 满足 $J^2=-I$）：对任意步长 $\eta>0$，
>
> - Sim-GDA 满足 $\|z_{k+1}\|_2^2 = (1 + \eta^2)\|z_k\|_2^2$，对*一切* $\eta>0$ 均呈指数螺线发散；
> - 外梯度法 (13.10) 满足 $\|z_{k+1}\|_2^2 = (1 - \eta^2 + \eta^4)\|z_k\|_2^2$，恰在 $0<\eta<1$ 时对任意初值严格线性收敛至鞍点 $(0,0)$（在 $\eta=1/\sqrt{2}$ 达到最优单步收缩因子 $3/4$）。
> 2. **一般 $L$-Lipschitz 单调算子**：设 $F:{\mathbb{R}}^d\to{\mathbb{R}}^d$ 满足单调性 $\langle F(u)-F(v), u-v\rangle \ge 0$（对所有凸-凹博弈自动成立）与 $L$-Lipschitz 连续，且存在解 $F(z^*)=0$。取 $0<\eta<1/L$，外梯度法 (13.10) 对一切 $k\ge 0$ 满足 Fejér 收缩
>
> $$
> \|z_{k+1} - z^*\|_2^2
>     \le \|z_k - z^*\|_2^2 - \eta^2\bigl(1 - \eta^2 L^2\bigr)\|F(z_k)\|_2^2, \tag{13.11}
> $$
>
>   由此前 $T$ 步最小算子残差满足 $\min_{0\le k<T}\|F(z_k)\|_2^2 \le \frac{\|z_0-z^*\|_2^2}{T\eta^2(1-\eta^2 L^2)} = O(1/T)$。

**证明.** (1) 注意对一切 $z\in{\mathbb{R}}^2$ 有 $\langle z, Jz\rangle = 0$ 且 $\|Jz\|_2=\|z\|_2$。对 Sim-GDA，$z_{k+1}=z_k-\eta Jz_k$，由勾股定理立得 $\|z_{k+1}\|_2^2 = \|z_k\|_2^2 + \eta^2\|Jz_k\|_2^2 = (1+\eta^2)\|z_k\|_2^2$。对外梯度法，将 $w_k = z_k-\eta Jz_k$ 代入 $z_{k+1}=z_k-\eta J w_k$ 并利用 $J^2=-I$：

$$
z_{k+1} = z_k - \eta J(z_k - \eta Jz_k) = (1 - \eta^2)z_k - \eta Jz_k.
$$

再次由 $z_k\perp Jz_k$ 得 $\|z_{k+1}\|_2^2 = \bigl((1-\eta^2)^2 + \eta^2\bigr)\|z_k\|_2^2 = (1 - \eta^2 + \eta^4)\|z_k\|_2^2$。因 $(1-\eta^2+\eta^4)-1 = \eta^2(\eta^2-1)$，当且仅当 $0<\eta<1$ 时严格小于 $1$。

(2) 对一般 $L$-Lipschitz 单调算子 $F$，展开 $\|z_{k+1}-z^*\|_2^2 = \|z_k - z^* - \eta F(w_k)\|_2^2$：

$$
\|z_{k+1}-z^*\|_2^2
  = \|z_k-z^*\|_2^2 - 2\eta\langle F(w_k), z_k - z^*\rangle + \eta^2\|F(w_k)\|_2^2.
$$

将交叉项里的 $z_k-z^*$ 拆分为 $(w_k-z^*) + (z_k-w_k) = (w_k-z^*) + \eta F(z_k)$。由单调性与 $F(z^*)=0$ 有 $\langle F(w_k), w_k-z^*\rangle = \langle F(w_k)-F(z^*), w_k-z^*\rangle \ge 0$，故 $-2\eta\langle F(w_k), w_k-z^*\rangle \le 0$ 可直接舍去。余下两项恰好配方为

$$
-2\eta^2\langle F(w_k), F(z_k)\rangle + \eta^2\|F(w_k)\|_2^2
  = \eta^2\|F(w_k) - F(z_k)\|_2^2 - \eta^2\|F(z_k)\|_2^2.
$$

最后应用 $L$-Lipschitz 连续性 $\|F(w_k)-F(z_k)\|_2 \le L\|w_k-z_k\|_2 = \eta L\|F(z_k)\|_2$，立得

$$
\|z_{k+1}-z^*\|_2^2
  \le \|z_k - z^*\|_2^2 + \eta^2\bigl(\eta^2 L^2 - 1\bigr)\|F(z_k)\|_2^2,
$$

即 (13.11)。对 $k=0,\dots,T-1$ 求和并除以 $T\eta^2(1-\eta^2 L^2)$ 即得 $O(1/T)$ 残差速率。 $\blacksquare$

> [!WARNING] 双线性博弈的螺线发散与交替 GDA 的不变椭圆绕行陷阱
> 在零和博弈 $f(x,y)=xy$ 上，连续时间梯度流 $\dot{x}=-y,\ \dot{y}=x$ 是哈密顿系统（守恒量 $H=\frac{1}{2}(x^2+y^2)$），轨迹永不衰减地绕原点作匀速圆周运动。离散化后的两种朴素格式各有典型失效机制：
>
> - **Sim-GDA 螺线发散**：显式 Euler 离散 $z_{k+1}=(I-\eta J)z_k$ 的特征值为 $1\pm i\eta$，模长 $\sqrt{1+\eta^2}>1$，每步沿圆切线迈出必然偏离当前圆周，无论步长多小均呈指数发散。
> - **Alt-GDA 不变椭圆绕行陷阱**：交替更新矩阵 $M_{\mathrm{alt}}=\begin{pmatrix}1 & -\eta \\ \eta & 1-\eta^2\end{pmatrix}$ 恰为辛 Euler 格式（第 7 章），其行列式 $\det M_{\mathrm{alt}}=1$、迹 $\operatorname{Tr} M_{\mathrm{alt}}=2-\eta^2$。当 $0<\eta<2$ 时，两特征值共轭且*精确落在单位圆上*，模长 $|\lambda_\pm|=1$，轨迹沿同心修正能量椭圆族 $x^2 + y^2 - \eta xy = \text{常数}$ 作永不收敛的周期或拟周期绕行；严格而言，这族连续中心轨道不同于非线性博弈中常见的孤立**极限环**，却同样阻断向鞍点收敛。当临界步长 $\eta=2$ 时，二重特征值 $-1$ 伴随非平凡 Jordan 块使一般初值的轨道按 $\Theta(k)$ 线性发散；当 $\eta>2$ 时除稳定特征方向外轨道呈指数发散。采用适当步长的外梯度法或乐观梯度下降（OGDA，$z_{k+1}=z_k - 2\eta F(z_k) + \eta F(z_{k-1})$，每步仅需一次算子求值）能打破保面积守恒、引入向心收缩。

> **注 13.14（多维双线性博弈的条件数平方效应）**：
对一般矩阵双线性博弈 $f(x,y)=x^T B y$（$B\in{\mathbb{R}}^{m\times n}$ 具非零奇异值 $\sigma_1\ge\dots\ge\sigma_r>0$），经奇异值分解解耦后各非零模式独立服从定理 13.13(1)，零模式保持不变。记 $\kappa(B)=\sigma_1/\sigma_r$。为同时保证最大奇异模式 $\sigma_1$ 稳定，步长须满足 $0<\eta < 1/\sigma_1$；在平衡最大与最小非零模式的最优步长 $\eta^* = (\sigma_1^2+\sigma_r^2)^{-1/2}$ 下，到鞍点集距离的最慢单步平方收缩因子为 $1 - \frac{\kappa(B)^2}{(\kappa(B)^2+1)^2} \approx 1 - \kappa(B)^{-2}$，故达到精度 $\varepsilon$ 需 $O(\kappa(B)^2\log(1/\varepsilon))$ 步（若对拉回算子采用外推动量或切比雪夫加速，可进一步改善至 $O(\kappa(B)\log(1/\varepsilon))$）。

## 13.3 黎曼流形优化（Stiefel/Grassmann）与零阶、贝叶斯优化

许多非凸约束问题（如主成分分析、正交字典学习、低秩张量分解）的可行域实为光滑嵌入流形 $\mathcal{M}\subset{\mathbb{R}}^N$。将其强行纳入欧氏投影或 Lagrange 罚函数不仅破坏几何结构，还引入病态条件数；黎曼优化直接把约束流形视作“无约束”内在空间，沿切空间下降并经由回缩平滑返回流形。

> [!NOTE] 定义 13.15（嵌入黎曼子流形、切空间、黎曼梯度与回缩）
> 设 $\mathcal{M}\subset\mathcal{E}$ 为欧氏矩阵空间 $\mathcal{E}$（配 Frobenius 内积 $\langle U,V\rangle = \operatorname{Tr}(U^T V)$）的光滑嵌入子流形（卷五第 1、4、14 章）。
>
> 1. 点 $X\in\mathcal{M}$ 处的**切空间** $T_X\mathcal{M}$ 由所有过 $X$ 的流形光滑曲线 $c(t)$（$c(0)=X$）的初速度**切向量** $\dot{c}(0)$ 组成；其正交补 $N_X\mathcal{M}\coloneqq(T_X\mathcal{M})^\perp$ 称为法空间。
> 2. 光滑函数 $f:\mathcal{M}\to{\mathbb{R}}$（具有环境延拓 $\bar{f}:\mathcal{E}\to{\mathbb{R}}$）在 $X$ 处的**黎曼梯度**定义为欧氏梯度的正交切投影：$\operatorname{grad} f(X) = \operatorname{Proj}_{T_X\mathcal{M}}(\nabla\bar{f}(X))$。
> 3. 沿切向量 $V\in T_X\mathcal{M}$ 的**测地线** $\gamma(t)$ 给出指数映射 $\operatorname{Exp}_X(V)=\gamma(1)$，但计算代价往往高昂。**回缩**（retraction）是光滑映射 $R_X:T_X\mathcal{M}\to\mathcal{M}$，仅需保留指数映射的一阶几何性质：
>
> $$
> R_X(0) = X, \qquad
>     DR_X(0)[V] = V \quad (\forall V\in T_X\mathcal{M}).
> $$
>
>   由此定义**黎曼梯度下降**：$X_{k+1} = R_{X_k}\bigl(-\eta_k\operatorname{grad} f(X_k)\bigr)$。

下面对计算数学中最核心的两大矩阵流形——**Stiefel 流形** $\operatorname{St}(n,p)\coloneqq\{X\in{\mathbb{R}}^{n\times p} : X^T X = I_p\}$（正交标架集合，维数 $np-\frac{p(p+1)}{2}$）与**Grassmann 流形** $\operatorname{Gr}(n,p)\coloneqq\operatorname{St}(n,p)/O(p)$（此处 $\operatorname{Gr}(n,p)$ 表 ${\mathbb{R}}^n$ 中全体 $p$ 维线性子空间，维数 $p(n-p)$，与卷五第 14 章的 $\operatorname{Gr}_p({\mathbb{R}}^n)$ 一致，而与卷四第 11 章的 $\operatorname{Gr}(r,n)$ 参数顺序相反）——完整推导切投影与两类标准回缩。

> [!IMPORTANT] 定理 13.16（Stiefel 流形的切空间投影、QR 回缩与极分解回缩）
> 设 $X\in\operatorname{St}(n,p)$，记对称化算子 $\operatorname{sym}(M)\coloneqq\frac{1}{2}(M+M^T)$ 与反对称化算子 $\operatorname{skew}(M)\coloneqq\frac{1}{2}(M-M^T)$。则：
>
> 1. **切空间与法空间**：$T_X\operatorname{St}(n,p) = \{Z\in{\mathbb{R}}^{n\times p} : X^T Z + Z^T X = 0\}$，法空间 $N_X\operatorname{St}(n,p) = \{X A : A\in{\mathbb{R}}^{p\times p},\ A^T=A\}$。
> 2. **正交切投影**：对任意环境矩阵 $U\in{\mathbb{R}}^{n\times p}$，
>
> $$
> \operatorname{Proj}_{T_X\operatorname{St}}(U)
>     = U - X\operatorname{sym}(X^T U)
>     = (I_n - XX^T)U + X\operatorname{skew}(X^T U). \tag{13.12}
> $$
> 3. **QR 回缩与极分解回缩**：对任意 $Z\in T_X\operatorname{St}(n,p)$，矩阵 $X+Z$ 恒具满列秩 $p$，且
>
> $$
> R_X^{\mathrm{QR}}(Z) \coloneqq \operatorname{qf}(X + Z),
>     \qquad
>     R_X^{\mathrm{pol}}(Z) \coloneqq (X + Z)(I_p + Z^T Z)^{-1/2} \tag{13.13}
> $$
>
>   均为全局良定义的回缩（其中 $\operatorname{qf}(M)$ 表薄 QR 分解 $M=QR$ 中使上三角阵 $R$ 对角元严格为正的唯一正交因子 $Q$）。

**证明.** (1) 定义映射 $h(X)=X^T X - I_p$ 映至对称矩阵空间 $\mathbb{S}^p$。对任意光滑曲线 $c(t)\subset\operatorname{St}(n,p)$（$c(0)=X, \dot{c}(0)=Z$）微分 $c(t)^T c(t)\equiv I_p$，得 $Dh(X)[Z]=X^T Z + Z^T X = 0$。由于对任意对称阵 $S\in\mathbb{S}^p$ 取 $Z=\frac{1}{2}XS$ 即有 $Dh(X)[Z]=S$，$Dh(X)$ 满射，故 $T_X\operatorname{St}(n,p)=\ker Dh(X)$。补全 $X_\perp\in{\mathbb{R}}^{n\times(n-p)}$ 使 $[X, X_\perp]\in O(n)$，任一矩阵写成 $Z=X\Omega+X_\perp B$，$Z\in T_X\operatorname{St}\iff\Omega+\Omega^T=0$（即 $\Omega$ 反对称、$B$ 自由）。因 Frobenius 内积下反对称阵空间的正交补恰为对称阵空间，故 $N_X\operatorname{St}(n,p)=\{XA : A=A^T\}$。

(2) 切投影 $P=\operatorname{Proj}_{T_X\operatorname{St}}(U)$ 须满足 $U-P = XA$（$A=A^T$）且 $X^T P + P^T X = 0$。代入 $P=U-XA$ 得 $X^T(U-XA)+(U-XA)^T X = X^T U + U^T X - 2A = 0$，解得 $A = \operatorname{sym}(X^T U)$，即证 (13.12)。

(3) 由 $Z\in T_X\operatorname{St}$ 知 $X^T Z + Z^T X = 0$，展开 Gram 矩阵得

$$
(X + Z)^T(X + Z) = X^T X + (X^T Z + Z^T X) + Z^T Z = I_p + Z^T Z \succeq I_p \succ 0,
$$

故 $X+Z$ 必满列秩 $p$，使得正对角薄 QR 分解与逆平方根 $(I_p+Z^T Z)^{-1/2}$ 均全局唯一光滑存在，且显然满足 $R_X(0)=X$ 与正交性。验证一阶微分 $DR_X^{\mathrm{QR}}(0)[Z]=Z$：设曲线 $Q(t)R(t) = X + tZ$（$Q(0)=X, R(0)=I_p$，$Q(t)^T Q(t)=I_p$，$R(t)$ 上三角），在 $t=0$ 处求导得

$$
\dot{Q}(0) + X\dot{R}(0) = Z,
  \qquad
  X^T\dot{Q}(0) + \dot{Q}(0)^T X = 0.
$$

将首式左乘 $X^T$ 得 $X^T\dot{Q}(0)+\dot{R}(0)=X^T Z$，与自身转置相加得 $\dot{R}(0)+\dot{R}(0)^T = X^T Z + Z^T X = 0$。由于 $\dot{R}(0)$ 既是上三角矩阵又是反对称矩阵，必有 $\dot{R}(0)=0$。代回首式立得 $\dot{Q}(0)=Z$。对极分解回缩，利用幂级数展开 $(I_p+t^2 Z^T Z)^{-1/2} = I_p - \frac{1}{2}t^2 Z^T Z + O(t^4)$，得 $R_X^{\mathrm{pol}}(tZ) = (X+tZ)(I_p+O(t^2)) = X+tZ+O(t^2)$，同样立证 $DR_X^{\mathrm{pol}}(0)[Z]=Z$。 $\blacksquare$

当优化目标仅依赖于列向量所张成的 $p$ 维子空间而非具体正交基选择时，需将 Stiefel 流形进一步商去右正交群 $O(p)$ 对称性，落脚于 Grassmann 商流形。

> [!IMPORTANT] 命题 13.17（Grassmann 商流形的水平空间与不变目标黎曼梯度）
> 将 $\operatorname{Gr}(n,p)=\operatorname{St}(n,p)/O(p)$ 视为右正交群作用 $X\mapsto XQ$（$Q\in O(p)$）下的黎曼商流形。在代表元 $X\in\operatorname{St}(n,p)$ 处：
>
> 1. 沿轨道 $\{XQ : Q\in O(p)\}$ 的**竖直空间**为 $\mathcal{V}_X = \{X\Omega : \Omega\in\operatorname{Skew}(p)\}$，其在 $T_X\operatorname{St}(n,p)$ 中的正交补（**水平空间**，与切空间 $T_{[X]}\operatorname{Gr}(n,p)$ 自然等距同构）为
>
> $$
> \mathcal{H}_X = \{Z\in{\mathbb{R}}^{n\times p} : X^T Z = 0\}.
> $$
> 2. 若光滑函数 $\bar{f}:{\mathbb{R}}^{n\times p}\to{\mathbb{R}}$ 满足右正交不变性 $\bar{f}(XQ)=\bar{f}(X)$（$\forall Q\in O(p)$），则矩阵 $X^T\nabla\bar{f}(X)$ 必对称，从而其 Grassmann 黎曼梯度的水平提升精确简化为
>
> $$
> \overline{\operatorname{grad}\,f}_X = (I_n - XX^T)\nabla\bar{f}(X) \in \mathcal{H}_X.
> $$

**证明.** (1) 过单位阵的光滑正交曲线 $Q(t)=e^{t\Omega}$（$\Omega^T=-\Omega$）给出轨道切向量 $\left.\frac{\mathrm{d}}{\mathrm{d} t}(X e^{t\Omega})\right|_{t=0} = X\Omega$，故 $\mathcal{V}_X=\{X\Omega:\Omega\in\operatorname{Skew}(p)\}$。对 $Z\in T_X\operatorname{St}(n,p)$（已满足 $X^T Z\in\operatorname{Skew}(p)$），$Z\perp\mathcal{V}_X$ 等价于对一切反对称阵 $\Omega$ 有 $\operatorname{Tr}((X^T Z)^T\Omega)=0$，迫使 $X^T Z=0$，故 $\mathcal{H}_X=\{Z : X^T Z=0\}$。

(2) 对不变恒等式 $\bar{f}(X e^{t\Omega})\equiv \bar{f}(X)$ 在 $t=0$ 求导，得 $\langle\nabla\bar{f}(X), X\Omega\rangle = \langle X^T\nabla\bar{f}(X), \Omega\rangle = 0$ 对一切 $\Omega\in\operatorname{Skew}(p)$ 成立，由此必有 $\operatorname{skew}(X^T\nabla\bar{f}(X))=0$（即 $X^T\nabla\bar{f}(X)$ 对称）。代入定理 13.16 的 Stiefel 切投影公式 (13.12)，反对称项自然消失，余下 $(I_n-XX^T)\nabla\bar{f}(X)\in\mathcal{H}_X$。 $\blacksquare$

回缩之所以能够在完全不求测地线的前提下支撑严格的收敛理论，是因为光滑目标沿回缩拉回至切空间后依然满足欧氏形式的二次下降引理。

> [!IMPORTANT] 命题 13.18（紧黎曼流形上黎曼梯度下降的 $O(1/T)$ 驻点收敛）
> 设 $\mathcal{M}$ 为紧致嵌入黎曼子流形（如 $\operatorname{St}(n,p)$），光滑目标 $f:\mathcal{M}\to{\mathbb{R}}$ 下有界（$f^*\coloneqq\inf_{X\in\mathcal{M}} f(X)$）。若沿回缩 $R$ 的拉回函数 $\hat{f}_X \coloneqq f\circ R_X : T_X\mathcal{M}\to{\mathbb{R}}$ 一致满足 $L_R$-光滑性：
>
> $$
> f\bigl(R_X(V)\bigr) \le f(X) + \langle\operatorname{grad} f(X), V\rangle + \frac{L_R}{2}\|V\|_F^2,
>   \qquad \forall X\in\mathcal{M},\ V\in T_X\mathcal{M},
> $$
>
> 则定步长黎曼梯度下降 $X_{t+1}=R_{X_t}(-\eta\operatorname{grad} f(X_t))$（$0<\eta\le 1/L_R$）对一切 $T\ge 1$ 满足
>
> $$
> \min_{0\le t<T}\|\operatorname{grad} f(X_t)\|_F^2
>   \le \frac{2\bigl(f(X_0) - f^*\bigr)}{\eta T}. \tag{13.14}
> $$

**证明.** 由回缩一阶定义 $DR_X(0)=\mathrm{id}$ 与链式法则，拉回函数在零切向量处的梯度精确等于黎曼梯度：$\nabla\hat{f}_X(0)=\operatorname{grad} f(X)$。在拉回光滑上界中取 $V = -\eta\operatorname{grad} f(X_t)$（$0<\eta\le 1/L_R$），立得单步严格下降

$$
f(X_{t+1}) \le f(X_t) - \left(\eta - \frac{L_R\eta^2}{2}\right)\|\operatorname{grad} f(X_t)\|_F^2
  \le f(X_t) - \frac{\eta}{2}\|\operatorname{grad} f(X_t)\|_F^2.
$$

对 $t=0,\dots,T-1$ 累加并利用 $f(X_T)\ge f^*$，裂项相消后同除以 $\frac{\eta T}{2}$ 即证 (13.14)。在 $\operatorname{St}(n,p)$ 等紧流形上，任何 $C^2$ 延拓目标配合光滑 QR 或极分解回缩均自动满足一致拉回光滑常数 $L_R < \infty$。 $\blacksquare$

#### 例 13.19（Brockett 成本函数与 Stiefel / Grassmann 上的主成分分析）

设 $A\in\mathbb{S}^n$ 为数据协方差矩阵（特征值 $\lambda_1>\dots>\lambda_p>\lambda_{p+1}\ge\dots\ge\lambda_n$），$N=\operatorname{diag}(\mu_1,\dots,\mu_p)$（$\mu_1>\dots>\mu_p>0$）。在 $\operatorname{St}(n,p)$ 上最大化 **Brockett 目标** $f(X) = \frac{1}{2}\operatorname{Tr}(X^T A X N)$：其欧氏梯度为 $\nabla\bar{f}(X)=AXN$，由 (13.12) 得黎曼梯度 $\operatorname{grad} f(X) = AXN - X\operatorname{sym}(X^T AXN)$。因权重 $\mu_i$ 互异，唯一全局极大点（至多差列符号）恰为 $A$ 的前 $p$ 个主特征向量按序排成的正交阵；而若取 $N=I_p$，目标 $\frac{1}{2}\operatorname{Tr}(X^T AX)$ 在右乘任意 $Q\in O(p)$ 下保持不变，黎曼梯度简化为 $(I_n-XX^T)AX$，优化本质上运行在 Grassmann 流形 $\operatorname{Gr}(n,p)$ 上，寻求前 $p$ 维主特征子空间。

#### 例 13.20（单位圆上的回缩与测地线几何对比）

在最简单的 Stiefel 流形 $\operatorname{St}(2,1)=\mathbb{S}^1$ 上最大化 Rayleigh 商 $f(v)=v^T A v$，取 $A=\operatorname{diag}(3,1)$、起点 $v=(\frac{3}{5},\frac{4}{5})^T$（初始值 $\frac{43}{25}$）。单位切向量 $e=(\frac{4}{5},-\frac{3}{5})^T$ 方向的黎曼梯度为 $\operatorname{grad} f(v)=\frac{48}{25}e$。沿切向走步长 $s=\frac{1}{4}$ 得切步 $v+\frac{1}{4}e=(\frac{4}{5},\frac{13}{20})^T$，经单位化回缩得 $v_{\mathrm{ret}}=\frac{1}{\sqrt{425}}(16,13)^T$，目标跃升至 $\frac{937}{425}$；其旋转角为 $\arctan(\frac{1}{4})$，与等弧长测地线终点 $v\cos(\frac{1}{4})+e\sin(\frac{1}{4})$ 的角度仅差 $O(s^3)$。此外，特征向量 $(0,1)^T$ 处黎曼梯度为零，却对应 $f$ 的全局极小值点；若将最大化 $f$ 改写为等价极小化目标 $\min_{v\in\mathbb{S}^1}(-f(v))$，则该点处的黎曼二阶曲率为 $-4<0$，恰满足定义 13.7 的严格鞍点判据并构成梯度上升的不稳定驻点。这一现象提示，在正交流形上单靠 $\|\operatorname{grad} f\|_2\approx 0$ 无法区分主成分极大点与次成分不稳定驻点。

当目标函数为无法获取导数（甚至内部为黑盒仿真器）的昂贵标量函数时，优化进入**零阶（无导数）与贝叶斯优化**领域。

> [!IMPORTANT] 命题 13.21（高斯平滑零阶梯度估计与贝叶斯优化采集函数）
> 1. **两点高斯平滑梯度估计**：对全局 Lipschitz 连续函数 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 与平滑半径 $\delta>0$，定义高斯卷积平滑函数 $f_\delta(x) \coloneqq \mathbb{E}_{u\sim\mathcal{N}(0,I_d)}[f(x+\delta u)]$。则 $f_\delta$ 处处可微，且其精确梯度可由仅需两次函数查询的中心差分无偏估计给出：
>
> $$
> \nabla f_\delta(x)
>     = \mathbb{E}_{u\sim\mathcal{N}(0,I_d)}\!\left[\frac{f(x+\delta u) - f(x-\delta u)}{2\delta}\, u\right]. \tag{13.15}
> $$
>
>   然而该单次估计的二阶矩按维数线性放大：对线性函数 $f(x)=a^T x$ 精确有 $\mathbb{E}\|\hat{g}\|_2^2 = (d+2)\|a\|_2^2$ 与方差 $\mathbb{E}\|\hat{g}-a\|_2^2 = (d+1)\|a\|_2^2$；更一般地，当 $f$ 为 $L$-光滑函数时成立上界
>
> $$
> \mathbb{E}\|\hat{g}\|_2^2
>     \le 2(d+2)\|\nabla f(x)\|_2^2
>       + \frac{1}{2}\delta^2 L^2\, d(d+2)(d+4),
> $$
>
>   其中附加项 $O(\delta^2 L^2 d^3)$ 源于有限平滑半径的非线性曲率误差，可借充分小的 $\delta$ 压制，但主项 $O(d\|\nabla f(x)\|_2^2)$ 不可消除，使零阶 SGD 相比一阶 SGD 付出额外 $O(d)$ 倍查询因子。
> 2. **贝叶斯优化**（BO）：当单次评估代价极高而维数温和（$d\lesssim 20$）时，为未知目标赋予高斯过程先验 $f\sim\mathcal{GP}(0, k)$（第 10 章）。观测 $t$ 个点 $\mathcal{D}_t=\{(x_i,y_i)\}_{i=1}^t$ 后，在任意候选点 $x$ 处得后验分布 $\mathcal{N}(\mu_t(x), \sigma_t^2(x))$，并最大化平衡“利用（高均值）”与“探索（高不确定度）”的**采集函数**选下一点 $x_{t+1}=\operatorname*{arg\,max}_{x\in\mathcal{X}}\alpha_t(x)$，常见选择包括上置信界 $\mathrm{UCB}_t(x) \coloneqq \mu_t(x) + \beta_t^{1/2}\sigma_t(x)$ 与期望改进 $\mathrm{EI}_t(x) \coloneqq \mathbb{E}[\max(0, f(x)-f_t^+)]$。

**证明.** 仅证 (1)。作变量替换 $y=x+\delta u$，将高斯平滑写成卷积积分 $f_\delta(x) = (2\pi\delta^2)^{-d/2}\int_{{\mathbb{R}}^d} f(y)\exp\!\bigl(-\frac{\|y-x\|_2^2}{2\delta^2}\bigr)\mathrm{d} y$。在积分号下关于 $x$ 求梯度并代回 $y=x+\delta u$：

$$
\nabla f_\delta(x)
  = \frac{1}{(2\pi\delta^2)^{d/2}}\int_{{\mathbb{R}}^d} f(y)\frac{y-x}{\delta^2}\exp\!\left(-\frac{\|y-x\|_2^2}{2\delta^2}\right)\mathrm{d} y
  = \mathbb{E}_{u\sim\mathcal{N}(0,I_d)}\!\left[\frac{f(x+\delta u)}{\delta}\, u\right].
$$

利用标准高斯分布的中心对称性 $u\stackrel{d}{=}-u$，同样有 $\nabla f_\delta(x) = \mathbb{E}\bigl[-\frac{f(x-\delta u)}{\delta}u\bigr]$。两式取平均即得方差更小的中心差分形式 (13.15)。对线性模型 $f(x)=a^T x$，估计器化为 $\hat{g}=(a^T u)u$；由旋转不变性不妨取 $a=\|a\|_2 e_1$，结合 $\mathbb{E}[u_1^4]=3$ 以及当 $j\ge 2$ 时 $\mathbb{E}[u_1^2 u_j^2]=1$，直接算得 $\mathbb{E}\|\hat{g}\|_2^2 = \|a\|_2^2(3 + d - 1) = (d+2)\|a\|_2^2$，减去 $\|a\|_2^2$ 得 $\mathbb{E}\|\hat{g}-a\|_2^2 = (d+1)\|a\|_2^2$。对一般 $L$-光滑函数 $f$，对 $f(x\pm\delta u)$ 分别应用二次光滑误差界并作差，知余项 $r(u)\coloneqq \frac{f(x+\delta u)-f(x-\delta u)}{2\delta}-\langle\nabla f(x),u\rangle$ 满足 $|r(u)|\le\frac{L\delta}{2}\|u\|_2^2$。将 $\hat{g} = \langle\nabla f(x),u\rangle u + r(u)u$ 结合基本不等式 $\|p+q\|_2^2 \le 2\|p\|_2^2 + 2\|q\|_2^2$ 与卡方三阶矩 $\mathbb{E}[\|u\|_2^6] = d(d+2)(d+4)$，即得 $\mathbb{E}\|\hat{g}\|_2^2 \le 2(d+2)\|\nabla f(x)\|_2^2 + \frac{1}{2}\delta^2 L^2 d(d+2)(d+4)$，证实了 $O(d)$ 维度方差开销。 $\blacksquare$

#### 例 13.22（高斯过程后验与期望改进（EI）采集函数的闭式结构）

设已观测带高斯噪声 $\sigma_n^2$ 的 $t$ 个黑盒数据 $\{(x_i, y_i)\}_{i=1}^t$，协方差核矩阵 $(K_t)_{ij}=k(x_i,x_j)$，向量 $k_t(x)=(k(x,x_1),\dots,k(x,x_t))^T$。第 10 章条件高斯公式给出任意测试点 $x$ 的后验均值与方差

$$
\mu_t(x) = k_t(x)^T(K_t+\sigma_n^2 I)^{-1} y_{1:t},\qquad
  \sigma_t^2(x) = k(x,x) - k_t(x)^T(K_t+\sigma_n^2 I)^{-1} k_t(x).
$$

记当前最佳观测值 $f_t^+ \coloneqq \max_{i\le t} y_i$ 与标准化改进量 $z(x) \coloneqq \frac{\mu_t(x)-f_t^+}{\sigma_t(x)}$（$\sigma_t(x)>0$）。对正态变量 $f(x)\sim\mathcal{N}(\mu_t(x), \sigma_t^2(x))$ 直接积分，即得**期望改进**采集函数的精确闭式表达：

$$
\mathrm{EI}_t(x)
  = \bigl(\mu_t(x) - f_t^+\bigr)\Phi\bigl(z(x)\bigr) + \sigma_t(x)\phi\bigl(z(x)\bigr),
$$

其中 $\Phi,\phi$ 分别为标准正态分布的累积分布函数与密度函数。首项在后验均值高于 $f_t^+$ 的区域驱动局部*利用*，次项在样本稀疏、后验标准差 $\sigma_t(x)$ 较大的区域驱动全局*探索*，从而以极少黑盒查询逼近非凸全局极大值。

表 13.1 对比了本章四类超越凸优化范式的核心机理与保证。




**表 13.1：非凸、博弈、流形与无导数优化的代表方法与核心性质**


| 优化范式 | 核心挑战 | 关键算法原语 | 收敛目标与保证 |
| --- | --- | --- | --- |
| 非凸 / PL | 鞍点与噪声方差 | SVRG / 扰动 GD | PL 线性；逃离严格鞍点 |
| 极小极大 | 旋转场螺线/极限环 | Korpelevich 外梯度 | 双线性 $(1-\eta^2+\eta^4)^k$ 收缩 |
| 黎曼流形 | 非凸正交/低秩约束 | 切投影 + QR/极回缩 | 严格保持流形几何精度 |
| 零阶 / BO | 无梯度黑盒昂贵评估 | 高斯两点 / GP-UCB | $O(d)$ 查值开销 / 样本高效 |

## 13.4 数值实验：双线性博弈、Stiefel 黎曼 PCA 与鞍点逃逸

本节用纯 Python（NumPy / SciPy，固定种子）构建三合一数值验证实验：

1. **双线性博弈三法对比**：在 $f(x,y)=xy$ 上取步长 $\eta=0.5$，对比 Sim-GDA 半径平方指数膨胀 $(1.25)^k$、Alt-GDA 陷入有界不变椭圆绕行（能量永不趋零）与外梯度法严格收缩 $(0.8125)^k\to 0$；
2. **Stiefel 流形 $\operatorname{St}(8,3)$ 黎曼梯度上升求解 Brockett / PCA**：执行正交切投影与正对角 QR 回缩，校验正交约束残差 $\max_{i,j}|(X^T X - I_3)_{ij}| < 10^{-14}$ 以及目标函数收敛至前 $3$ 大特征值加权和的一半；
3. **扰动梯度下降逃离严格鞍点**（PGD）：在双阱鞍点函数 $f(x_1,x_2)=\frac{1}{4}x_1^4 - \frac{1}{2}x_1^2 + \frac{1}{2}x_2^2$ （在所考察的有界邻域内满足所需光滑性）上从严格鞍点稳定流形上的初值 $(0, 0.5)$ 出发，对比纯 GD 长期滞留于鞍点 $(0,0)$（$f=0$）与 PGD 注入微小扰动 $r=10^{-4}$ 后沿负曲率迅速逃逸至全局极小值 $f^*=-0.25$。

### 双线性博弈三法、Stiefel 黎曼 PCA 与扰动梯度逃离鞍点

```python
import numpy as np

rng = np.random.default_rng(13)

# 1. 双线性博弈 f(x,y)=xy: Sim-GDA vs Alt-GDA vs 外梯度 (eta=0.5)
J = np.array([[0.0, 1.0], [-1.0, 0.0]])
eta = 0.5
z_sim = np.array([1.0, 0.0])
z_alt = np.array([1.0, 0.0])
z_eg = np.array([1.0, 0.0])
for _ in range(30):
    z_sim = z_sim - eta * (J @ z_sim)
    xa = z_alt[0] - eta * z_alt[1]
    ya = z_alt[1] + eta * xa
    z_alt = np.array([xa, ya])
    w = z_eg - eta * (J @ z_eg)
    z_eg = z_eg - eta * (J @ w)

r2_sim = float(z_sim @ z_sim)
r2_alt = float(z_alt @ z_alt)
r2_eg = float(z_eg @ z_eg)
assert np.isclose(r2_sim, 1.25 ** 30)
assert np.isclose(r2_eg, (1 - 0.25 + 0.0625) ** 30)
assert np.isclose(r2_alt - eta * z_alt[0] * z_alt[1], 1.0)
print(f"Game r2(k=30): Sim={r2_sim:.2e} "
      f"Alt={r2_alt:.3f} EG={r2_eg:.2e}")

# 2. Stiefel 流形 St(8,3) 黎曼梯度上升求解 Brockett / PCA
n, p = 8, 3
M = rng.standard_normal((n, n))
A = 0.5 * (M + M.T)
evals = np.linalg.eigvalsh(A)[::-1]
N_w = np.diag([3.0, 2.0, 1.0])
opt_val = 0.5 * float(np.sum(evals[:p] * np.diag(N_w)))

def qf_retract(Y):
    Q, R = np.linalg.qr(Y)
    signs = np.where(np.diag(R) >= 0.0, 1.0, -1.0)
    return Q * signs

X = qf_retract(rng.standard_normal((n, p)))
lr = 0.08
for it in range(1, 351):
    G = A @ X @ N_w
    XtG = X.T @ G
    grad_r = G - X @ (0.5 * (XtG + XtG.T))
    X = qf_retract(X + lr * grad_r)
    if it in (10, 60, 350):
        val = 0.5 * float(np.trace(X.T @ A @ X @ N_w))
        orth = float(np.max(np.abs(X.T @ X - np.eye(p))))
        G = A @ X @ N_w
        gn = float(np.linalg.norm(G - X @ ((X.T @ G + G.T @ X) / 2)))
        print(f"St(8,3) it={it:3d} gap={opt_val-val:.2e} "
              f"orth={orth:.1e} |g|={gn:.1e}")

assert orth < 1e-14 and abs(opt_val - val) < 1e-10

# 3. 扰动梯度下降 (PGD) 逃离严格鞍点 (0, 0)
def f_sad(z):
    x1, x2 = z[0], z[1]
    return 0.25 * x1 ** 4 - 0.5 * x1 ** 2 + 0.5 * x2 ** 2

def g_sad(z):
    return np.array([z[0] ** 3 - z[0], z[1]])

z_gd = np.array([0.0, 0.5])
z_pgd = np.array([0.0, 0.5])
perturbed = False
for t in range(1, 121):
    z_gd = z_gd - 0.2 * g_sad(z_gd)
    g = g_sad(z_pgd)
    if not perturbed and np.linalg.norm(g) < 1e-3:
        theta = rng.uniform(0.0, 2.0 * np.pi)
        radius = 1e-4 * np.sqrt(rng.random())
        z_pgd = z_pgd + radius * np.array([np.cos(theta), np.sin(theta)])
        perturbed = True
    z_pgd = z_pgd - 0.2 * g_sad(z_pgd)

assert abs(f_sad(z_gd)) < 1e-10
assert abs(f_sad(z_pgd) + 0.25) < 1e-10
print(f"Saddle f(T=120): GD={f_sad(z_gd):.2e} "
      f"PGD={f_sad(z_pgd):.6f}")
```

**实际运行输出与解读**：

```text
Game r2(k=30): Sim=8.08e+02 Alt=0.807 EG=1.97e-03
St(8,3) it= 10 gap=4.83e-01 orth=4.4e-16 |g|=9.8e-01
St(8,3) it= 60 gap=7.26e-03 orth=4.4e-16 |g|=8.1e-02
St(8,3) it=350 gap=2.92e-12 orth=4.4e-16 |g|=1.6e-06
Saddle f(T=120): GD=6.89e-25 PGD=-0.250000
```

三组实验以双精度定量印证了本章理论：(1) 在双线性博弈 $f(x,y)=xy$ 上，步长 $\eta=0.5$ 运行 $30$ 步后，Sim-GDA 半径平方如理论精确膨胀至 $1.25^{30}\approx 8.08\times 10^2$，Alt-GDA 则在不变椭圆轨道上作有界振荡，此时半径平方为 $0.807$，而外梯度法按 $(13/16)^{30}\approx 1.97\times 10^{-3}$ 指数收缩向唯一鞍点；(2) 在 $\operatorname{St}(8,3)$ 黎曼梯度上升中，正对角 QR 回缩在三个检查点将正交性残差保持在机器精度 $4.4\times 10^{-16}$（远小于 $10^{-14}$），目标误差在 $350$ 步内从 $4.83\times 10^{-1}$ 压至 $2.92\times 10^{-12}$，黎曼梯度范数同步降至 $1.6\times 10^{-6}$；(3) 从严格鞍点稳定流形上的 $(0,0.5)$ 出发，纯 GD 在 $120$ 步后仍滞留于鞍点（$f=6.89\times 10^{-25}$），而 PGD 在梯度落入阈值后注入 $10^{-4}$ 微扰，迅速沿负曲率 $e_1$ 指数逃逸并收敛至全局极小值 $f^*=-0.250000$。

> [!NOTE] 多维视角与跨卷贯通：微分几何、哈密顿动力学与深度学习地貌
> 本章将优化视野延伸至非凸、博弈与弯曲流形，与全书多卷形成立体交汇：
>
> 1. **黎曼几何与辛力学接口**：定理 13.16 的 Stiefel/Grassmann 切投影与回缩直接把卷五第 1、4、14 章的嵌入子流形、联络与测地线理论转化为数值代数可执行算法；第 13.2 节中交替 GDA 困于不变椭圆轨道的根源，恰与第 7 章辛积分器在哈密顿系统上保面积不耗散的本质完全同一。
> 2. **高维统计、概率与随机控制接口**：高斯过程贝叶斯优化直接承接第 10 章后验不确定度量化，并与第 14 章多臂老虎机探索-利用权衡（UCB）共享同一信息论骨架。
> 3. **深度学习与采样接口**：非凸 PL 条件、SVRG 方差缩减与严格鞍点逃逸为第 17 章过参数化神经网络训练动力学（NTK 与梯度流）提供核心分析工具，而对梯度注入持续高斯噪声（代替单次扰动）将在第 15 章自然演化为探索全局非凸势能的 Langevin 蒙特卡洛采样器。

## 本章习题

1. **13.1** **[基础]**  对双线性博弈 $f(x,y) = a x y$（$a\neq 0$），求外梯度法 (13.10) 的精确稳定步长区间及最优单步收缩常步长 $\eta^*$；若改用交替 GDA，求其保持全体轨道有界的精确正步长区间并写出离散守恒二次型。
2. **13.2** **[基础]**  设 $f:{\mathbb{R}}^d\to{\mathbb{R}}$ 可微且 $\mu$-强凸。证明 $f$ 必满足 $\mu$-PL 条件 (13.3)；再验证一维非凸函数 $f(t)=t^2 + 3\sin^2 t$ 虽存在无穷多个凹区间（$f''(t)<0$），却全局满足 PL 条件（并求显式下界常数 $\mu>0$）。
3. **13.3** **[进阶]**  在 SVRG 更新 (13.4) 中，若把快照项与当前项改用两个*独立*抽取的样本 $i_t, j_t$，即令 $\tilde{v}_t=\nabla f_{i_t}(x_t)-\nabla f_{j_t}(\tilde{x})+\nabla f(\tilde{x})$，计算 $\tilde{v}_t$ 的期望与在 $x_t=\tilde{x}=x^*$ 处的方差；据此说明在最优点处单样本梯度方差非零的非插值情形下，为何独立抽样无法像共享同一样本 $i_t$ 那样使方差趋零，并指出插值情形下的例外表现。
4. **13.4** **[进阶]**  对任意 $X\in\operatorname{St}(n,p)$ 与切向量 $Z\in T_X\operatorname{St}(n,p)$，证明极分解回缩 $R_X^{\mathrm{pol}}(Z)=(X+Z)(I_p+Z^T Z)^{-1/2}$ 严格满足 $R_X^{\mathrm{pol}}(Z)^T R_X^{\mathrm{pol}}(Z)=I_p$；再以单位圆 $\operatorname{St}(2,1)$ 上 $A=\operatorname{diag}(3,1)$、起点 $v=(\frac{3}{5},\frac{4}{5})^T$ 为例，手算一步单位化回缩与同弧长测地线终点的夹角差，验证二者在零点附近相差三阶小量。
5. **13.5** **[挑战]**  考虑一般矩形矩阵 $B\in{\mathbb{R}}^{m\times n}$（$m>n$ 且列满秩）上的双线性博弈 $f(x,y)=x^T B y$。刻画全部鞍点集合，利用奇异值分解 $B=U\Sigma V^T$ 证明当 $0<\eta<1/\|B\|_2$ 时，外梯度法从任意初值 $(x_0,y_0)$ 均线性收敛至 $(P_{\operatorname{null}(B^T)} x_0,\, 0)$；进一步求出任意合法步长 $\eta$ 下的精确最慢单步收缩因子，指明何时由最小奇异值 $\sigma_{\min}(B)$ 主导、何时由最大奇异值 $\sigma_{\max}(B)$ 主导，并求出使最慢收缩因子达到极小的最优步长 $\eta^*$。
6. **13.6** **[编程]**  编写自包含 Python 程序实现两项验证：（a）在 $d=32$ 维线性目标 $f(x)=e_1^T x$ 上验证两点 Rademacher 零阶梯度估计的零偏差与均方误差公式 $\mathbb{E}\|\hat{g}-a\|_2^2 = (d-1)\|a\|_2^2$（对比命题 13.21 中高斯估计的 $(d+1)\|a\|_2^2$，并检验随样本数 $m$ 按 $1/m$ 衰减），并在非线性目标 $g(x)=x_1+x_1^3$ 的原点处测出偏差 $O(h^2)$；（b）在单位圆主成分问题 $A=\operatorname{diag}(3,1)$ 上，从零切梯度驻点 $(0,1)$ 对比无微扰停滞与 $10^{-3}$ 微扰后迅速收敛至全局极大点 $(1,0)$。
