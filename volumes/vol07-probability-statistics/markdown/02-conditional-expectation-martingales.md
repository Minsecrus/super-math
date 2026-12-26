# 第 2 章 条件期望与鞅论

> [!TIP] 信息流、最优预测与公平博弈的守恒律
> 若第 1 章研究的是“全局一次性观测”下的统计极限，那么现代随机分析真正迈入动态世界的门槛，在于用数学精准刻画**随时间递增的信息流（滤子）**。给定当前掌握的部分信息 $\mathcal{G} \subseteq \mathcal{F}$，对未知随机量 $X$ 的最佳估计是什么？
>
> - **条件期望的几何与测度刻画**：在 $L^2$ 中，$\mathbb{E}[X \mid \mathcal{G}]$ 恰是向已知信息子空间 $L^2(\mathcal{G})$ 的**正交投影**（均方最优预测）；在一般 $L^1$ 中，卷三第 5 章的 **Radon–Nikodym 定理**保证了它的存在性与唯一性；
> - **鞅与停时**：**鞅**（martingale）是“未来条件期望恒等于当下”的公平博弈抽象；**Doob 极大不等式**控制全路径最大振幅，**Doob 上穿引理与鞅收敛定理**保证 $L^1$ 有界下鞅几乎必然收敛，而**可选停时定理**界定了何时“择机离场”仍保持期望守恒；
> - **走向随机微积分的桥梁**：**Doob–Meyer 分解**将任意带趋势的下鞅唯一拆解为“公平噪声（鞅或局部鞅）+ 可预测递增补偿过程”，直接引出第 3 章布朗二次变差与 Itô 积分。

## 2.1 滤子空间与条件期望的存在唯一性

> [!NOTE] 定义 2.1（滤子、适应过程与条件期望）
> 设 $(\Omega, \mathcal{F}, {\mathbb{P}})$ 为概率空间，指标集 $I = {\mathbb{N}}$（离散时间）或 $I = [0, \infty)$（连续时间）。
>
> 1. 一族递增子 $\sigma$-代数 $(\mathcal{F}_t)_{t \in I}$（即 $s \le t \implies \mathcal{F}_s \subseteq \mathcal{F}_t \subseteq \mathcal{F}$）称为**滤子**（filtration）；四元组 $(\Omega, \mathcal{F}, (\mathcal{F}_t)_{t \in I}, {\mathbb{P}})$ 称为**带滤概率空间**。在连续时间情形，通常假设满足**通常条件**：$\mathcal{F}_0$ 包含一切 ${\mathbb{P}}$-零测集，且滤子右连续（$\mathcal{F}_t = \bigcap_{s > t}\mathcal{F}_s$）。
> 2. 随机过程 $(X_t)_{t \in I}$ 称为 **$(\mathcal{F}_t)$-适应的**，若对每个 $t \in I$，$X_t$ 均 $\mathcal{F}_t$-可测。在离散时间，若 $H_n$ 对一切 $n \ge 1$ 皆 $\mathcal{F}_{n-1}$-可测，称 $(H_n)$ 为**可预测过程**（predictable）。
> 3. 设 $\mathcal{G} \subseteq \mathcal{F}$ 为子 $\sigma$-代数，$X \in L^1(\Omega, \mathcal{F}, {\mathbb{P}})$。称随机变量 $Y$ 为 $X$ 关于 $\mathcal{G}$ 的**条件期望**，记作 $Y = \mathbb{E}[X \mid \mathcal{G}]$，若满足：
>
> - $Y$ 是 $\mathcal{G}$-可测且 $Y \in L^1(\Omega, \mathcal{G}, {\mathbb{P}})$；
> - 对一切 $G \in \mathcal{G}$，均有局部平均守恒
>
> $$
> \int_G Y\,\mathrm{d}{\mathbb{P}} = \int_G X\,\mathrm{d}{\mathbb{P}}.
> $$

> [!IMPORTANT] 定理 2.2（条件期望的存在唯一性：正交投影与 Radon–Nikodym 双轨证明）
> 对任意子 $\sigma$-代数 $\mathcal{G} \subseteq \mathcal{F}$ 与 $X \in L^1(\Omega, \mathcal{F}, {\mathbb{P}})$，条件期望 $\mathbb{E}[X \mid \mathcal{G}]$ 存在且在 ${\mathbb{P}}$-几乎必然意义下唯一。特别地，若 $X \in L^2(\Omega, \mathcal{F}, {\mathbb{P}})$，则 $\mathbb{E}[X \mid \mathcal{G}]$ 恰是 $X$ 在闭子空间 $L^2(\Omega, \mathcal{G}, {\mathbb{P}})$ 上的正交投影，满足均方最优预测性质：
>
> $$
> \mathbb{E}\Bigl[\bigl(X - \mathbb{E}[X \mid \mathcal{G}]\bigr)^2\Bigr] = \inf_{Z \in L^2(\Omega, \mathcal{G}, {\mathbb{P}})} \mathbb{E}\bigl[(X - Z)^2\bigr].
> $$

**证明.** **轨道一（$L^2$ Hilbert 正交投影构造）**：当 $X \in L^2(\Omega, \mathcal{F}, {\mathbb{P}})$ 时，$L^2(\Omega, \mathcal{G}, {\mathbb{P}})$ 是 Hilbert 空间 $L^2(\Omega, \mathcal{F}, {\mathbb{P}})$ 的闭线性子空间。由卷三第 12 章 Hilbert 正交投影定理，存在唯一 $Y \in L^2(\Omega, \mathcal{G}, {\mathbb{P}})$ 极小化 $\|X - Z\|_{L^2}$ 且满足正交性 $\langle X - Y, Z \rangle = 0$（$\forall Z \in L^2(\mathcal{G})$）。取 $Z = \mathbf{1}_G$（$G \in \mathcal{G}$），立得 $\int_G Y\,\mathrm{d}{\mathbb{P}} = \int_G X\,\mathrm{d}{\mathbb{P}}$，且由 $L^2 \subseteq L^1$ 即知 $Y = \mathbb{E}[X \mid \mathcal{G}]$。

  **轨道二（一般 $L^1$ 的 Radon–Nikodym 完整证明）**：先设 $X \ge 0$ 且 $X \in L^1$。在可测空间 $(\Omega, \mathcal{G})$ 上定义有限正测度 $\nu(G) \coloneqq \int_G X\,\mathrm{d}{\mathbb{P}}$（$G \in \mathcal{G}$）。若 $G \in \mathcal{G}$ 满足 ${\mathbb{P}}(G) = 0$，则必有 $\nu(G) = 0$，即 $\nu \ll {\mathbb{P}}|_{\mathcal{G}}$。由卷三第 5 章 Radon–Nikodym 定理，存在 $\mathcal{G}$-可测非负函数 $Y = \frac{\mathrm{d}\nu}{\mathrm{d}{\mathbb{P}}|_{\mathcal{G}}} \in L^1(\Omega, \mathcal{G}, {\mathbb{P}})$ 使对一切 $G \in \mathcal{G}$ 均有 $\int_G Y\,\mathrm{d}{\mathbb{P}} = \nu(G) = \int_G X\,\mathrm{d}{\mathbb{P}}$。对一般 $X \in L^1$，拆为正负部 $X = X^+ - X^-$，分别构造对应的条件期望 $Y_1, Y_2$ 并令 $Y \coloneqq Y_1 - Y_2$，由线性性满足定义。

  **唯一性**：若 $Y_1, Y_2$ 均满足定义，考察集合 $G_+ \coloneqq \{Y_1 - Y_2 > 0\} \in \mathcal{G}$。则 $\int_{G_+}(Y_1 - Y_2)\,\mathrm{d}{\mathbb{P}} = \int_{G_+} X\,\mathrm{d}{\mathbb{P}} - \int_{G_+} X\,\mathrm{d}{\mathbb{P}} = 0$；因被积函数在 $G_+$ 上严格为正，必有 ${\mathbb{P}}(G_+) = 0$。对称地 ${\mathbb{P}}(Y_2 > Y_1) = 0$，故 $Y_1 = Y_2$ a.s.。 $\blacksquare$

> [!IMPORTANT] 命题 2.3（条件期望的核心运算法则）
> 设 $X, Y \in L^1(\Omega, \mathcal{F}, {\mathbb{P}})$，$\mathcal{H} \subseteq \mathcal{G} \subseteq \mathcal{F}$ 为子 $\sigma$-代数。下列等式与不等式均在几乎必然意义下成立：
>
> 1. **线性性、保序性与收缩性**：$\mathbb{E}[aX + bY \mid \mathcal{G}] = a\mathbb{E}[X\mid\mathcal{G}] + b\mathbb{E}[Y\mid\mathcal{G}]$；$X \le Y \implies \mathbb{E}[X\mid\mathcal{G}] \le \mathbb{E}[Y\mid\mathcal{G}]$；且 $\mathbb{E}\bigl[|\mathbb{E}[X\mid\mathcal{G}]|\bigr] \le \mathbb{E}[|X|]$。
> 2. **塔性质**（Tower Property）：$\mathbb{E}\bigl[\mathbb{E}[X \mid \mathcal{G}] \mid \mathcal{H}\bigr] = \mathbb{E}[X \mid \mathcal{H}]$；特别取 $\mathcal{H} = \{\emptyset, \Omega\}$ 得全期望公式 $\mathbb{E}[\mathbb{E}[X\mid\mathcal{G}]] = \mathbb{E}[X]$。
> 3. **取出已知量**：若 $Z$ 为 $\mathcal{G}$-可测且 $XZ \in L^1$，则 $\mathbb{E}[XZ \mid \mathcal{G}] = Z\,\mathbb{E}[X \mid \mathcal{G}]$。
> 4. **独立性退化**：若 $\sigma(X)$ 与 $\mathcal{G}$ 独立，则 $\mathbb{E}[X \mid \mathcal{G}] = \mathbb{E}[X]$。
> 5. **条件 Jensen 不等式**：若 $\varphi : {\mathbb{R}} \to {\mathbb{R}}$ 为凸函数且 $\varphi(X) \in L^1$，则
>
> $$
> \varphi\bigl(\mathbb{E}[X \mid \mathcal{G}]\bigr) \le \mathbb{E}\bigl[\varphi(X) \mid \mathcal{G}\bigr].
> $$

**证明.** (1) 与 (2) 直接由定义验证（对任意 $H \in \mathcal{H} \subseteq \mathcal{G}$，$\int_H \mathbb{E}[X\mid\mathcal{G}]\,\mathrm{d}{\mathbb{P}} = \int_H X\,\mathrm{d}{\mathbb{P}} = \int_H \mathbb{E}[X\mid\mathcal{H}]\,\mathrm{d}{\mathbb{P}}$）。(4) 对任意 $G \in \mathcal{G}$，$\int_G \mathbb{E}[X]\,\mathrm{d}{\mathbb{P}} = \mathbb{E}[X]{\mathbb{P}}(G) = \mathbb{E}[X \mathbf{1}_G] = \int_G X\,\mathrm{d}{\mathbb{P}}$。(3) 先对示性函数 $Z = \mathbf{1}_A$（$A \in \mathcal{G}$）检验：对任意 $G \in \mathcal{G}$，有 $G \cap A \in \mathcal{G}$，故 $\int_G \mathbf{1}_A \mathbb{E}[X\mid\mathcal{G}]\,\mathrm{d}{\mathbb{P}} = \int_{G\cap A} \mathbb{E}[X\mid\mathcal{G}]\,\mathrm{d}{\mathbb{P}} = \int_{G\cap A} X\,\mathrm{d}{\mathbb{P}} = \int_G (\mathbf{1}_A X)\,\mathrm{d}{\mathbb{P}}$；经线性组合推至非负简单函数，再对 $X \ge 0, Z \ge 0$ 由单调收敛延拓，最后拆正负部即得一般情形。(5) 任意凸函数 $\varphi$ 均可表为可数族仿射支撑函数的逐点上确界：$\varphi(x) = \sup_{k \ge 1} (a_k x + b_k)$（取有理点处次梯度即可）。对每个 $k$，由线性与保序性得 $a_k \mathbb{E}[X\mid\mathcal{G}] + b_k = \mathbb{E}[a_k X + b_k \mid \mathcal{G}] \le \mathbb{E}[\varphi(X)\mid\mathcal{G}]$ a.s.；对可数个 $k$ 取上确界，零测集之并仍为零测，立得 $\varphi(\mathbb{E}[X\mid\mathcal{G}]) \le \mathbb{E}[\varphi(X)\mid\mathcal{G}]$ a.s.。 $\blacksquare$

## 2.2 鞅、鞅变换、Doob 极大不等式与鞅收敛定理

> [!NOTE] 定义 2.4（鞅、下鞅、上鞅与鞅变换）
> 设 $(\Omega, \mathcal{F}, (\mathcal{F}_t)_{t \in I}, {\mathbb{P}})$ 为带滤概率空间，过程 $(X_t)_{t \in I}$ 满足 $(\mathcal{F}_t)$-适应且 $\mathbb{E}[|X_t|] < \infty$（$\forall t \in I$）。
>
> 1. 若对一切 $s \le t$ 均有 $\mathbb{E}[X_t \mid \mathcal{F}_s] = X_s$（分别 $\ge X_s$、$\le X_s$）a.s.，称 $(X_t)$ 为**鞅**（martingale）（分别**下鞅 / submartingale**、**上鞅 / supermartingale**）。
> 2. 在离散时间 $I = {\mathbb{N}}$，给定适应过程 $(X_n)$ 与可预测过程 $(H_n)_{n \ge 1}$（$H_n \in \mathcal{F}_{n-1}$），定义**鞅变换（离散随机积分）**为 $(H \cdot X)_0 \coloneqq 0$，以及
>
> $$
> (H \cdot X)_n \coloneqq \sum_{k=1}^n H_k (X_k - X_{k-1}), \qquad n \ge 1.
> $$

常见的鞅包括：(i) 独立零均值变量的部分和 $S_n = \sum_{k=1}^n \xi_k$；(ii) 若增量还同分布，则有指数鞅 $e^{\theta S_n - n\Lambda(\theta)}$（$\Lambda(\theta) < \infty$，即第 1 章大偏差指数倾移的动态形式）；(iii) Doob 闭鞅 $M_n = \mathbb{E}[X \mid \mathcal{F}_n]$（随信息递增不断更新对同一 $X \in L^1$ 的条件估计）；(iv) 若 $M$ 为鞅且 $\varphi$ 凸（或 $X$ 为下鞅且 $\varphi$ 递增凸）且相应复合变量可积，由条件 Jensen 不等式知 $\varphi(M_n)$（或 $\varphi(X_n)$）为下鞅（特别地，当 $p \ge 1$ 且 $M_n \in L^p$ 时 $|M_n|^p$，以及 $(X_n - a)^+$ 皆为下鞅）。

> [!IMPORTANT] 命题 2.5（鞅变换保持鞅性）
> 若 $(M_n)$ 为鞅且 $(H_n)$ 有界可预测（$|H_n| \le C_n$），则 $(H \cdot M)_n$ 仍是鞅；若 $(X_n)$ 为下鞅且 $(H_n)$ 非负有界可预测，则 $(H \cdot X)_n$ 仍是下鞅。

**证明.** 由 $H_n$ 的 $\mathcal{F}_{n-1}$-可测性与“取出已知量”性质（命题 2.3(3)），

$$
\mathbb{E}\bigl[(H\cdot X)_n - (H\cdot X)_{n-1} \mid \mathcal{F}_{n-1}\bigr]
    = H_n\,\mathbb{E}[X_n - X_{n-1} \mid \mathcal{F}_{n-1}].
$$

  当 $X$ 为鞅时右端为 $0$；当 $X$ 为下鞅且 $H_n \ge 0$ 时右端 $\ge 0$。 $\blacksquare$

> [!IMPORTANT] 定理 2.6（Doob 极大不等式）
> 设 $(X_k)_{k=0}^n$ 为非负下鞅，记路径极大值 $X_n^* \coloneqq \max_{0 \le k \le n} X_k$。
>
> 1. **弱 $(1, 1)$ 极大尾界**：对一切 $\lambda > 0$，
>
> $$
> \lambda\,{\mathbb{P}}(X_n^* \ge \lambda) \le \int_{\{X_n^* \ge \lambda\}} X_n\,\mathrm{d}{\mathbb{P}} \le \mathbb{E}[X_n].
> $$
> 2. **$L^p$ 极大不等式**：对一切 $p \in (1, \infty)$，若 $X_n \in L^p$，则
>
> $$
> \|X_n^*\|_{L^p} \le \frac{p}{p - 1}\,\|X_n\|_{L^p}.
> $$
>
>     特别地，对任意鞅 $(M_k)_{k=0}^n$ 取 $X_k = |M_k|$，立得 $\bigl\|\max_{k\le n}|M_k|\bigr\|_{L^p} \le \frac{p}{p-1}\|M_n\|_{L^p}$。

**证明.** **(1)** 将越界事件 $A \coloneqq \{X_n^* \ge \lambda\}$ 按首次越界时刻拆成两两不交的集合 $A = \bigsqcup_{k=0}^n A_k$，其中 $A_k \coloneqq \{X_0 < \lambda, \dots, X_{k-1} < \lambda, X_k \ge \lambda\} \in \mathcal{F}_k$。因 $X$ 为下鞅，对每个 $k$ 有 $\int_{A_k} X_k\,\mathrm{d}{\mathbb{P}} \le \int_{A_k} X_n\,\mathrm{d}{\mathbb{P}}$，于是

$$
\lambda\,{\mathbb{P}}(X_n^* \ge \lambda) = \sum_{k=0}^n \lambda\,{\mathbb{P}}(A_k)
    \le \sum_{k=0}^n \int_{A_k} X_k\,\mathrm{d}{\mathbb{P}}
    \le \sum_{k=0}^n \int_{A_k} X_n\,\mathrm{d}{\mathbb{P}}
    = \int_{\{X_n^* \ge \lambda\}} X_n\,\mathrm{d}{\mathbb{P}}.
$$

  **(2)** 为避免除以 $\infty$，先对任意截断常数 $K > 0$ 记 $Y \coloneqq X_n^* \wedge K$（显然 $\|Y\|_{L^p} \le K < \infty$）。借助卷三第 4 章层饼公式与 Fubini–Tonelli 定理，注意到对 $\lambda \in (0, K]$ 有 $\{Y \ge \lambda\} = \{X_n^* \ge \lambda\}$，代入 (1) 得：

$$
\begin{aligned}
\mathbb{E}[Y^p]
    &= \int_0^K p\lambda^{p-1}{\mathbb{P}}(Y \ge \lambda)\,\mathrm{d}\lambda
     \le \int_0^K p\lambda^{p-2} \left(\int_{\{Y \ge \lambda\}} X_n\,\mathrm{d}{\mathbb{P}}\right)\mathrm{d}\lambda \\
    &= \mathbb{E}\!\left[X_n \int_0^Y p\lambda^{p-2}\,\mathrm{d}\lambda\right]
     = \frac{p}{p - 1}\,\mathbb{E}\bigl[X_n Y^{p-1}\bigr].
\end{aligned}
$$

  对右端应用卷三第 6 章 Hölder 不等式（共轭指标 $p$ 与 $q = p/(p-1)$）：

$$
\mathbb{E}[Y^p] \le \frac{p}{p - 1}\,\|X_n\|_{L^p}\,\bigl(\mathbb{E}[Y^p]\bigr)^{(p-1)/p}.
$$

  若 $\mathbb{E}[Y^p] > 0$，两边同除以 $(\mathbb{E}[Y^p])^{(p-1)/p}$ 得 $\|Y\|_{L^p} \le \frac{p}{p-1}\|X_n\|_{L^p}$（$\mathbb{E}[Y^p]=0$ 时平凡成立）。最后令 $K \to \infty$，由单调收敛定理即证 $\|X_n^*\|_{L^p} \le \frac{p}{p-1}\|X_n\|_{L^p}$。 $\blacksquare$

Doob 极大不等式表明：鞅全路径极大值的 $L^p$ 范数完全受控于**终点时刻**的 $L^p$ 范数。下一步，为了证明 $L^1$ 有界下鞅几乎必然收敛，Doob 引入了基于低买高卖策略的**上穿引理**：

> [!IMPORTANT] 引理 2.7（Doob 上穿引理）
> 设 $(X_k)_{k=0}^n$ 为下鞅，给定区间 $[a, b]$（$a < b$），记 $U_n([a, b]; X)$ 为序列 $(X_0, \dots, X_n)$ 从 $\le a$ 向上穿越至 $\ge b$ 的完整次数。则
>
> $$
> (b - a)\,\mathbb{E}\bigl[U_n([a, b]; X)\bigr] \le \mathbb{E}\bigl[(X_n - a)^+\bigr] - \mathbb{E}\bigl[(X_0 - a)^+\bigr].
> $$

**证明.** 令 $Y_k \coloneqq a + (X_k - a)^+$，则 $Y$ 仍是下鞅（$x \mapsto a + (x-a)^+$ 递增凸），且将 $a$ 以下的值托起至 $a$ 后，上穿 $[a, b]$ 的次数完全不变。定义 0–1 持仓策略：初始 $H_1 = \mathbf{1}_{\{Y_0 \le a\}}$，随后递推

$$
H_k \coloneqq \mathbf{1}_{\{H_{k-1} = 1,\, Y_{k-1} < b\}} + \mathbf{1}_{\{H_{k-1} = 0,\, Y_{k-1} \le a\}}, \qquad k \ge 2.
$$

  显然 $H_k \in \mathcal{F}_{k-1}$ 可预测且取值于 $\{0, 1\}$。每次完整上穿都在 $Y \le a$（实际 $= a$）时买入持有直至 $Y \ge b$ 卖出，净赚至少 $b - a$；即使末段尚处于未完成持仓中，因 $Y_n \ge a$，该段收益 $Y_n - a \ge 0$ 非负。故恒有 $(b - a) U_n \le (H \cdot Y)_n$。令互补策略 $K_k \coloneqq 1 - H_k \in \{0, 1\}$，它同样非负有界可预测，由命题 2.5 知 $(K \cdot Y)$ 是初值为 $0$ 的下鞅，故 $\mathbb{E}[(K\cdot Y)_n] \ge 0$。又因为 $Y_n - Y_0 = (H\cdot Y)_n + (K\cdot Y)_n$，两边取期望立得

$$
(b - a)\,\mathbb{E}[U_n] \le \mathbb{E}[(H\cdot Y)_n] = \mathbb{E}[Y_n - Y_0] - \mathbb{E}[(K\cdot Y)_n] \le \mathbb{E}[(X_n - a)^+] - \mathbb{E}[(X_0 - a)^+].
$$ $\blacksquare$

> [!IMPORTANT] 定理 2.8（Doob 鞅收敛定理）
> 设 $(X_n)_{n \ge 0}$ 为满足 $\sup_{n \ge 0} \mathbb{E}[X_n^+] < \infty$ 的下鞅。则存在随机变量 $X_\infty \in L^1(\Omega, \mathcal{F}, {\mathbb{P}})$ 使得 $X_n \to X_\infty$ 几乎必然收敛。特别地，任意非负上鞅（或非负鞅）必几乎必然收敛于有限可积极限。

**证明.** 令 $U_\infty([a, b]) \coloneqq \lim_{n\to\infty} U_n([a, b]; X)$ 为整条轨迹上穿 $[a, b]$ 的总次数。因 $(X_n - a)^+ \le X_n^+ + |a|$，由单调收敛定理与引理 2.7 得

$$
\mathbb{E}\bigl[U_\infty([a, b])\bigr] \le \frac{\sup_n \mathbb{E}[X_n^+] + |a|}{b - a} < \infty,
$$

  故 ${\mathbb{P}}\bigl(U_\infty([a, b]) = \infty\bigr) = 0$。注意到振荡事件满足

$$
\begin{aligned}
\bigl\{\liminf_{n\to\infty} X_n < \limsup_{n\to\infty} X_n\bigr\}
    &= \bigcup_{\substack{a, b \in {\mathbb{Q}} \\ a < b}} \bigl\{\liminf X_n < a < b < \limsup X_n\bigr\} \\
    &\subseteq \bigcup_{\substack{a, b \in {\mathbb{Q}} \\ a < b}} \bigl\{U_\infty([a, b]) = \infty\bigr\},
\end{aligned}
$$

  后者为可数个零测集之并，概率为 $0$。故极限 $X_\infty \coloneqq \lim_{n\to\infty} X_n$ 几乎必然存在。最后验证 $X_\infty \in L^1$：利用 $|X_n| = 2X_n^+ - X_n$ 及下鞅性 $\mathbb{E}[X_n] \ge \mathbb{E}[X_0]$，有 $\mathbb{E}[|X_n|] \le 2\sup_k \mathbb{E}[X_k^+] - \mathbb{E}[X_0] < \infty$；由 Fatou 引理得 $\mathbb{E}[|X_\infty|] \le \liminf_{n\to\infty}\mathbb{E}[|X_n|] < \infty$，从而 $X_\infty$ 几乎必然有限且可积。对非负上鞅 $Z_n \ge 0$，令 $X_n = -Z_n \le 0$ 满足 $X_n^+ \equiv 0$ 即得推论。 $\blacksquare$

然而 $L^1$ 有界鞅的几乎必然收敛**并不自动保证 $L^1$ 收敛**。要跨越 a.s. 收敛与 $L^1$ 收敛之间的差距，恰需**一致可积性**（uniform integrability, UI）：随机变量族 $\mathcal{C} \subseteq L^1$ 称为一致可积，若 $\lim_{K \to \infty} \sup_{X \in \mathcal{C}} \mathbb{E}[|X|\mathbf{1}_{\{|X| > K\}}] = 0$。（例如 $L^p$ 有界族（$p > 1$）或被单一 $L^1$ 函数控制的族皆自动一致可积。）由 Vitali 收敛定理（$X_n \xrightarrow{{\mathbb{P}}} X$ 且 UI $\iff X_n \xrightarrow{L^1} X$）立得闭鞅的充要刻画：

> [!IMPORTANT] 定理 2.9（一致可积鞅的 $L^1$ 收敛定理）
> 设 $(M_n)_{n \ge 0}$ 为鞅，记 $\mathcal{F}_\infty \coloneqq \sigma\bigl(\bigcup_{n=0}^\infty \mathcal{F}_n\bigr)$。以下四条等价：
>
> 1. $\{M_n\}_{n \ge 0}$ 一致可积；
> 2. 存在 $M_\infty \in L^1(\mathcal{F}_\infty)$ 使 $M_n \to M_\infty$ 几乎必然且在 $L^1$ 中收敛；
> 3. 存在 $X \in L^1$ 使 $M_n = \mathbb{E}[X \mid \mathcal{F}_n]$（即闭鞅，且此时 $M_\infty = \mathbb{E}[X \mid \mathcal{F}_\infty]$）；
> 4. $M_n \to M_\infty$ 几乎必然且 $\lim_{n\to\infty}\mathbb{E}[|M_n|] = \mathbb{E}[|M_\infty|] < \infty$。

  **证明要点**：$(1) \Rightarrow (2) $：UI 蕴含 $\sup_n \mathbb{E}[|M_n|] < \infty$，由定理 2.8 得 $M_n \to M_\infty$ a.s.，再由 Vitali 收敛定理得 $L^1$ 收敛。$(2) \Rightarrow (3) $：对任意 $A \in \mathcal{F}_n$ 与 $m \ge n$，鞅性给出 $\int_A M_n\,\mathrm{d}{\mathbb{P}} = \int_A M_m\,\mathrm{d}{\mathbb{P}} \xrightarrow{m\to\infty} \int_A M_\infty\,\mathrm{d}{\mathbb{P}}$（因 $L^1$ 收敛），故 $M_n = \mathbb{E}[M_\infty \mid \mathcal{F}_n]$。$(3) \Rightarrow (1) $：由条件 Jensen 不等式，$|M_n| \le \mathbb{E}[|X| \mid \mathcal{F}_n]$；对任意 $\varepsilon > 0$，由 $X \in L^1$ 的绝对连续性取 $\delta > 0$ 使 ${\mathbb{P}}(A) < \delta \implies \int_A |X|\,\mathrm{d}{\mathbb{P}} < \varepsilon$，取 $K > \mathbb{E}[|X|]/\delta$ 则 ${\mathbb{P}}(|M_n|>K) \le \mathbb{E}[|X|]/K < \delta$，从而 $\int_{\{|M_n|>K\}} |M_n|\,\mathrm{d}{\mathbb{P}} \le \int_{\{|M_n|>K\}} |X|\,\mathrm{d}{\mathbb{P}} < \varepsilon$ 对一切 $n$ 一致成立。$(2) \Leftrightarrow (4) $ 由 Scheffé 引理直接给出。

## 2.3 停时、可选停时定理与 Doob–Meyer 分解

### 2.3.1 停时、可选停时定理与最优停时（Snell 包络）

> [!NOTE] 定义 2.10（停时与停时 $\sigma$-代数）
> 设 $(\mathcal{F}_t)_{t \in I}$ 为滤子。随机时刻 $\tau : \Omega \to I \cup \{\infty\}$ 称为**停时**（stopping time），若对一切 $t \in I$ 均有 $\{\tau \le t\} \in \mathcal{F}_t$（决策“是否在时刻 $t$ 之前停止”仅依赖截至 $t$ 的历史信息，不依赖未来信息）。定义**停时 $\sigma$-代数**为
>
> $$
> \mathcal{F}_\tau \coloneqq \bigl\{A \in \mathcal{F}_\infty \;\big|\; \forall t \in I,\; A \cap \{\tau \le t\} \in \mathcal{F}_t\bigr\},
> $$
>
>   它刻画“直至随机时刻 $\tau$ 所获知的全部信息”。给定过程 $X$，称 $X_t^\tau \coloneqq X_{t \wedge \tau}$ 为**停止过程**。

在离散时间，对任意停时 $\tau$，指示器 $H_k \coloneqq \mathbf{1}_{\{\tau \ge k\}} = 1 - \mathbf{1}_{\{\tau \le k-1\}} \in \mathcal{F}_{k-1}$ 显然非负有界可预测，且 $X_{n \wedge \tau} = X_0 + (H \cdot X)_n$。由命题 2.5 立即推知：**鞅（下鞅）被任意停时截停后仍是鞅（下鞅）**，故 $\mathbb{E}[X_{n \wedge \tau}] = \mathbb{E}[X_0]$（下鞅 $\ge$）对一切确定 $n$ 恒成立。真正微妙的是令 $n \to \infty$ 取极限：

> [!IMPORTANT] 定理 2.11（Doob 可选停时定理（Optional Stopping Theorem））
> 设 $\sigma \le \tau$ 为离散滤子 $(\mathcal{F}_n)$ 的两个停时。
>
> 1. **有界停时情形**：若 $\tau \le N$（确定常数 $N \in {\mathbb{N}}$），则对任意下鞅 $(X_n)$ 有 $X_\sigma \le \mathbb{E}[X_\tau \mid \mathcal{F}_\sigma]$ a.s. 且 $\mathbb{E}[X_0] \le \mathbb{E}[X_\sigma] \le \mathbb{E}[X_\tau] \le \mathbb{E}[X_N]$（鞅取等号）。
> 2. **一致可积情形**：若 $(M_n)$ 是一致可积鞅（即 $M_n = \mathbb{E}[M_\infty \mid \mathcal{F}_n]$），则对任意停时 $\sigma \le \tau \le \infty$ 皆有 $M_\tau = \mathbb{E}[M_\infty \mid \mathcal{F}_\tau]$、$M_\sigma = \mathbb{E}[M_\tau \mid \mathcal{F}_\sigma]$ 及 $\mathbb{E}[M_\tau] = \mathbb{E}[M_0]$。
> 3. **实用充分判准**：若 $(M_n)$ 为鞅，$\mathbb{E}[\tau] < \infty$，且存在常数 $C$ 使 $\mathbb{E}[|M_{n+1} - M_n| \mid \mathcal{F}_n] \le C$ a.s.，则 $\{M_{n \wedge \tau}\}$ 一致可积且 $\mathbb{E}[M_\tau] = \mathbb{E}[M_0]$。

**证明.** **(1)** 任取 $A \in \mathcal{F}_\sigma$，考察策略 $H_k \coloneqq \mathbf{1}_A \mathbf{1}_{\{\sigma < k \le \tau\}}$（$1 \le k \le N$）。注意到 $\{H_k = 1\} = (A \cap \{\sigma \le k-1\}) \cap \{\tau \le k-1\}^c \in \mathcal{F}_{k-1}$，故 $(H_k)$ 非负有界可预测。直接求和得 $(H \cdot X)_N = \mathbf{1}_A (X_\tau - X_\sigma)$。由命题 2.5 知 $(H \cdot X)$ 是从 $0$ 出发的下鞅，故 $\mathbb{E}[\mathbf{1}_A (X_\tau - X_\sigma)] = \mathbb{E}[(H\cdot X)_N] \ge 0$，即 $\int_A X_\sigma\,\mathrm{d}{\mathbb{P}} \le \int_A X_\tau\,\mathrm{d}{\mathbb{P}}$，从而 $X_\sigma \le \mathbb{E}[X_\tau \mid \mathcal{F}_\sigma]$ a.s.（鞅情形对 $\pm M$ 同时应用即取等号）。

  **(2)** 只需证对任意停时 $\tau \le \infty$ 有 $M_\tau = \mathbb{E}[M_\infty \mid \mathcal{F}_\tau]$（再对 $\mathcal{F}_\sigma \subseteq \mathcal{F}_\tau$ 用塔性质即得 $M_\sigma = \mathbb{E}[M_\tau \mid \mathcal{F}_\sigma]$）。先检验 $M_\tau \in L^1$：由 $|M_{n\wedge\tau}| \le \mathbb{E}[|M_\infty| \mid \mathcal{F}_{n\wedge\tau}]$（或对有界停时 $\tau \wedge n$ 用 (1) 得 $\mathbb{E}[|M_{\tau \wedge n}|] \le \mathbb{E}[|M_n|] \le \mathbb{E}[|M_\infty|]$），由 Fatou 引理得 $\mathbb{E}[|M_\tau|] \le \mathbb{E}[|M_\infty|] < \infty$。再任取 $A \in \mathcal{F}_\tau$，分解为可数不交并 $A = (A \cap \{\tau = \infty\}) \sqcup \bigsqcup_{n=0}^\infty (A \cap \{\tau = n\})$。因 $A \cap \{\tau = n\} \in \mathcal{F}_n$ 且 $M_n = \mathbb{E}[M_\infty \mid \mathcal{F}_n]$，利用可积性交换求和与积分得

$$
\begin{aligned}
\int_A M_\tau\,\mathrm{d}{\mathbb{P}}
    &= \int_{A \cap \{\tau=\infty\}} M_\infty\,\mathrm{d}{\mathbb{P}} + \sum_{n=0}^\infty \int_{A \cap \{\tau = n\}} M_n\,\mathrm{d}{\mathbb{P}} \\
    &= \int_{A \cap \{\tau=\infty\}} M_\infty\,\mathrm{d}{\mathbb{P}} + \sum_{n=0}^\infty \int_{A \cap \{\tau = n\}} M_\infty\,\mathrm{d}{\mathbb{P}}
     = \int_A M_\infty\,\mathrm{d}{\mathbb{P}},
\end{aligned}
$$

  加之 $M_\tau$ 显然 $\mathcal{F}_\tau$-可测，故 $M_\tau = \mathbb{E}[M_\infty \mid \mathcal{F}_\tau]$ a.s.。

  **(3)** 记 $Y \coloneqq |M_0| + \sum_{k=1}^\tau |M_k - M_{k-1}|$。显然 $|M_{n \wedge \tau}| \le Y$，且由 Tonelli 定理与 $\{\tau \ge k\} \in \mathcal{F}_{k-1}$ 得

$$
\mathbb{E}[Y] = \mathbb{E}|M_0| + \sum_{k=1}^\infty \mathbb{E}\bigl[\mathbf{1}_{\{\tau \ge k\}} \mathbb{E}[|M_k - M_{k-1}| \mid \mathcal{F}_{k-1}]\bigr]
    \le \mathbb{E}|M_0| + C\,\mathbb{E}[\tau] < \infty.
$$

  故 $M_{n \wedge \tau}$ 受单一可积变量 $Y$ 控制，由控制收敛定理立得 $\mathbb{E}[M_\tau] = \lim_{n\to\infty}\mathbb{E}[M_{n\wedge\tau}] = \mathbb{E}[M_0]$。 $\blacksquare$

> [!WARNING] 无界停时陷阱：为何“见好就收”与倍投法无法战胜公平博弈？
> 考察从 $S_0 = 0$ 出发的简单对称随机游走 $S_n = \sum_{k=1}^n \xi_k$（${\mathbb{P}}(\xi_k = \pm 1) = 1/2$），定义首次盈利停时 $\tau \coloneqq \inf\{n \ge 1 \mid S_n = 1\}$。一维对称随机游走常返，故 ${\mathbb{P}}(\tau < \infty) = 1$ 且 $S_\tau \equiv 1$，从而
>
> $$
> \mathbb{E}[S_\tau] = 1 \neq 0 = \mathbb{E}[S_0].
> $$
>
>   可选停时定理为何失效？因为 $\mathbb{E}[\tau] = +\infty$，且停止鞅 $M_n = S_{n \wedge \tau}$ 虽几乎必然收敛于 $1$，却**非一致可积**：等价地，令 $X_n = 1 - S_{n \wedge \tau}$ 是初值为 $1$ 的非负鞅，几乎必然趋零而期望恒为 $1$。在触及 $+1$ 之前，路径的潜在回撤深度无界——任何有限本金（加设下吸收壁 $-a$）都会立刻将 $\tau$ 变为可积停时，使 $\mathbb{E}[S_\tau] = 0$ 重新成立。

若博弈并不公平（或允许择时兑现随时间演化的收益序列 $Z_n$），应当何时停止以最大化期望收益？这引出**最优停时问题**（optimal stopping）与 **Snell 包络**的逆向动态规划刻画：

> [!IMPORTANT] 定理 2.12（离散时间最优停时与 Snell 包络）
> 设 $(Z_n)_{n=0}^N$ 为有限时域上的 $(\mathcal{F}_n)$-适应可积收益序列，记取值于 $\{n, n+1, \dots, N\}$ 的全体停时之集为 $\mathcal{T}_{n, N}$。沿时间逆向递推定义 **Snell 包络**（Snell envelope）$(U_n)_{n=0}^N$：
>
> $$
> \begin{aligned}
> U_N &\coloneqq Z_N, \\
>     U_n &\coloneqq \max\Bigl(Z_n,\; \mathbb{E}\bigl[U_{n+1} \mid \mathcal{F}_n\bigr]\Bigr) \quad (n = N-1, \dots, 0).
> \end{aligned}
> $$
>
>   则：
>
> 1. $(U_n)_{n=0}^N$ 是控制 $(Z_n)$ 的**最小上鞅**（即 $U_n \ge Z_n$ 且对任意满足 $V_n \ge Z_n$ 的上鞅 $(V_n)$ 均有 $V_n \ge U_n$ a.s.）；
> 2. 对每个 $n \in \{0, \dots, N\}$，成立动态最优值刻画
>
> $$
> U_n = \operatorname*{ess\,sup}_{\tau \in \mathcal{T}_{n, N}} \mathbb{E}\bigl[Z_\tau \mid \mathcal{F}_n\bigr] \qquad \text{a.s.},
> $$
>
>     且首次接触停时 $\tau_n^* \coloneqq \inf\{k \ge n \mid U_k = Z_k\} \in \mathcal{T}_{n, N}$ 达到最大期望收益：$U_n = \mathbb{E}[Z_{\tau_n^*} \mid \mathcal{F}_n]$，并且停止过程 $(U_{k \wedge \tau_n^*})_{k=n}^N$ 是鞅。

**证明.** **(1)** 由定义显然 $U_n \ge Z_n$ 且 $U_n \ge \mathbb{E}[U_{n+1} \mid \mathcal{F}_n]$，故 $(U_n)$ 是控制 $(Z_n)$ 的上鞅。若 $(V_n)$ 是任意控制 $(Z_n)$ 的上鞅，逆向归纳：基步 $V_N \ge Z_N = U_N$；若 $V_{n+1} \ge U_{n+1}$，则由条件期望保序性与上鞅性得 $V_n \ge \mathbb{E}[V_{n+1}\mid\mathcal{F}_n] \ge \mathbb{E}[U_{n+1}\mid\mathcal{F}_n]$，加之 $V_n \ge Z_n$，即得 $V_n \ge \max(Z_n, \mathbb{E}[U_{n+1}\mid\mathcal{F}_n]) = U_n$。

  **(2)** 对任意停时 $\tau \in \mathcal{T}_{n, N}$，因为 $(U_k)$ 是上鞅，对有界停时 $n \le \tau \le N$ 应用可选停时定理（定理 2.11(1)）得 $U_n \ge \mathbb{E}[U_\tau \mid \mathcal{F}_n] \ge \mathbb{E}[Z_\tau \mid \mathcal{F}_n]$。反之，考察首次接触停时 $\tau^* \coloneqq \tau_n^*$（因 $U_N = Z_N$，故 $n \le \tau^* \le N$）。对每个 $k \in \{n, \dots, N-1\}$，事件 $\{\tau^* > k\} \in \mathcal{F}_k$ 上必有 $U_k > Z_k$，按定义立知 $U_k = \mathbb{E}[U_{k+1} \mid \mathcal{F}_k]$。于是

$$
\begin{aligned}
\mathbb{E}\bigl[U_{(k+1)\wedge\tau^*} - U_{k\wedge\tau^*} \mid \mathcal{F}_k\bigr]
    &= \mathbf{1}_{\{\tau^* > k\}}\bigl(\mathbb{E}[U_{k+1} \mid \mathcal{F}_k] - U_k\bigr) = 0,
\end{aligned}
$$

  表明 $(U_{k \wedge \tau^*})_{k=n}^N$ 为鞅。从而 $U_n = \mathbb{E}[U_{N \wedge \tau^*} \mid \mathcal{F}_n] = \mathbb{E}[U_{\tau^*} \mid \mathcal{F}_n] = \mathbb{E}[Z_{\tau^*} \mid \mathcal{F}_n]$，证毕。 $\blacksquare$

在连续时间 Markov 扩散情形，设收益已折现至同一时点且写为 $g(t,X_t)$，则 Snell 包络 $U_t = v(t, X_t)$ 满足互补变分不等式 $\min\bigl(-(\partial_t + \mathcal{L})v,\; v - g\bigr) = 0$，其停时区域 $\{v = g\}$ 正对应卷三第 17 章障碍问题中的重合集，而继续持有区与停时区的分界线即是自由边界。

### 2.3.2 Doob–Meyer 分解、BDG 不等式与鞅表示定理

最后，如何将任意带漂移的下鞅拆解为“纯公平鞅 + 可预测趋势”？离散情形立即可构造，连续时间则通向随机微积分的深层结构：

> [!IMPORTANT] 定理 2.13（离散 Doob 分解与连续时间 Doob–Meyer 分解定理）
> 1. **离散 Doob 分解**：任意可积适应序列 $(X_n)_{n \ge 0}$ 存在唯一分解 $X_n = X_0 + M_n + A_n$，其中 $(M_n)$ 为鞅、$(A_n)$ 为可预测过程且 $M_0 = A_0 = 0$。进一步，$X$ 为下鞅当且仅当 $A$ 几乎必然单调递增。
> 2. **连续时间 Doob–Meyer 分解**：设滤子 $(\mathcal{F}_t)_{t \ge 0}$ 满足通常条件，$(X_t)_{t \ge 0}$ 为属于类 $(\mathrm{DL})$（对任意 $T > 0$，族 $\{X_\tau \mid \tau \le T \text{ 为停时}\}$ 一致可积）的右连左极下鞅。则存在唯一（至不可区分）分解
>
> $$
> X_t = X_0 + M_t + A_t, \qquad M_0 = A_0 = 0,
> $$
>
>     其中 $(M_t)$ 为鞅，$(A_t)$ 为右连、递增且可积的**可预测补偿过程**（若取消类 $(\mathrm{DL})$ 假定而仅考虑局部下鞅，则 $(M_t)$ 为局部鞅且 $(A_t)$ 仅局部可积）。

**离散情形完整证明与连续情形核心意义.** (1) 若分解存在，取条件期望 $\mathbb{E}[X_k - X_{k-1} \mid \mathcal{F}_{k-1}] = \mathbb{E}[M_k - M_{k-1} \mid \mathcal{F}_{k-1}] + (A_k - A_{k-1}) = A_k - A_{k-1}$（因 $A_k \in \mathcal{F}_{k-1}$），故唯一解必为

$$
A_n \coloneqq \sum_{k=1}^n \mathbb{E}\bigl[X_k - X_{k-1} \mid \mathcal{F}_{k-1}\bigr], \qquad M_n \coloneqq X_n - X_0 - A_n.
$$

  反代立验 $M$ 为鞅、$A$ 可预测，且 $A_k - A_{k-1} \ge 0 \iff \mathbb{E}[X_k - X_{k-1} \mid \mathcal{F}_{k-1}] \ge 0$。特别对平方可积鞅 $M$，下鞅 $M_n^2$ 的递增补偿过程恰是**可预测二次变差** $\langle M \rangle_n \coloneqq \sum_{k=1}^n \mathbb{E}[(M_k - M_{k-1})^2 \mid \mathcal{F}_{k-1}]$。

  (2) 连续时间下无法对“相邻两步”直接求和，需沿二进分划做离散 Doob 分解并借类 $(\mathrm{DL})$ 与弱 $L^1$ 紧性取极限。其核心推论是：对任意连续平方可积鞅 $(M_t)$，下鞅 $M_t^2$ 具有唯一连续递增补偿过程 $\langle M \rangle_t$ 使 $M_t^2 - \langle M \rangle_t$ 成为鞅（对一般连续局部鞅则为局部鞅）；对第 3 章的标准布朗运动 $B_t$，这恰给出 $[B]_t = \langle B \rangle_t = t$，为一般半鞅随机积分奠定基础。 $\blacksquare$

定理 2.13 赋予连续局部鞅以二次变差 $\langle M \rangle_t$。在随机微分方程的高阶矩估计与半鞅分析中，需要用二次变差 $\langle M \rangle_T^{1/2}$ 双向精确控制整条轨迹的极大值 $M_T^* \coloneqq \sup_{0 \le t \le T} |M_t|$；这由经典的 **Burkholder–Davis–Gundy（BDG）不等式**给出（它是卷三第 10 章 Littlewood–Paley 平方函数等价定理在鞅论中的精确对应）。

> [!IMPORTANT] 定理 2.14（Burkholder–Davis–Gundy（BDG）不等式）
> 对任意指数 $p \in (0, \infty)$，存在仅依赖 $p$ 的普适常数 $0 < c_p \le C_p < \infty$，使得对任意初值 $M_0 = 0$ 的连续局部鞅 $(M_t)_{t \ge 0}$ 及任意停时 $T$，均有双向矩等价估计：
>
> $$
> c_p\,\mathbb{E}\bigl[\langle M \rangle_T^{p/2}\bigr]
>     \le \mathbb{E}\bigl[(M_T^*)^p\bigr]
>     \le C_p\,\mathbb{E}\bigl[\langle M \rangle_T^{p/2}\bigr],
> $$
>
>   即 $\|M_T^*\|_{L^p} \asymp_p \|\langle M \rangle_T^{1/2}\|_{L^p}$。（对离散时间鞅，将 $\langle M \rangle_n$ 换为二次变差 $[M]_n \coloneqq \sum_{k=1}^n (M_k - M_{k-1})^2$，上述双向等价对一切 $p \in [1, \infty)$ 同样成立。）

**$p = 2$ 精确证明、$p \ge 2$ 上界推导与一般 $p$ 机制.** **情形 $p = 2$**：通过停时局部化（$\tau_k = \inf\{t \mid |M_t| \vee \langle M \rangle_t \ge k\}$）并最终用单调收敛取极限，不妨设 $M$ 与 $\langle M \rangle$ 有界。因 $M_t^2 - \langle M \rangle_t$ 为零初值真鞅，有 $\mathbb{E}[M_T^2] = \mathbb{E}[\langle M \rangle_T]$。结合 Doob $L^2$ 极大不等式（定理 2.6(2)）立得

$$
\mathbb{E}[\langle M \rangle_T] = \mathbb{E}[M_T^2] \le \mathbb{E}[(M_T^*)^2] \le 4\,\mathbb{E}[M_T^2] = 4\,\mathbb{E}[\langle M \rangle_T],
$$

  即 $c_2 = 1,\; C_2 = 4$。

  **情形 $p > 2$ 的上界**：局部化使 $M, \langle M \rangle$ 有界后，借助第 3 章 Itô 公式（定理 3.8）应用于 $C^2$ 函数 $x \mapsto |x|^p$（其二阶导数为 $p(p-1)|x|^{p-2}$）并取期望（局部鞅项因有界为零均值），得

$$
\mathbb{E}\bigl[|M_T|^p\bigr] = \frac{p(p-1)}{2}\,\mathbb{E}\!\left[\int_0^T |M_s|^{p-2}\,\mathrm{d}\langle M \rangle_s\right]
    \le \frac{p(p-1)}{2}\,\mathbb{E}\bigl[(M_T^*)^{p-2}\langle M \rangle_T\bigr].
$$

  对右端应用共轭指数为 $\frac{p}{p-2}$ 与 $\frac{p}{2}$ 的 Hölder 不等式，并结合 Doob $L^p$ 极大不等式 $\mathbb{E}[(M_T^*)^p] \le \bigl(\frac{p}{p-1}\bigr)^p \mathbb{E}[|M_T|^p]$：

$$
\mathbb{E}\bigl[(M_T^*)^p\bigr] \le \frac{p(p-1)}{2}\left(\frac{p}{p-1}\right)^p
    \bigl(\mathbb{E}[(M_T^*)^p]\bigr)^{\frac{p-2}{p}} \bigl(\mathbb{E}[\langle M \rangle_T^{p/2}]\bigr)^{\frac{2}{p}}.
$$

  消去左侧公共因子 $(\mathbb{E}[(M_T^*)^p])^{(p-2)/p}$ 后两边取 $p/2$ 次幂，即证上界 $\mathbb{E}[(M_T^*)^p] \le C_p\,\mathbb{E}[\langle M \rangle_T^{p/2}]$。对于全部 $p \in (0, \infty)$ 的双向估计（特别包含 $0 < p < 2$ 与下界），统一由 Burkholder–Gundy 的 **good-$\lambda$ 分布不等式**给出：对任意 $\beta > 1$ 与 $\delta > 0$，存在与 $\lambda > 0$ 无关的常数使 ${\mathbb{P}}(M_T^* > \beta\lambda,\; \langle M \rangle_T^{1/2} \le \delta\lambda) \le \frac{\delta^2}{(\beta-1)^2}{\mathbb{P}}(M_T^* > \lambda)$（以及交换 $M_T^*$ 与 $\langle M \rangle_T^{1/2}$ 的对称界），沿层饼公式对 $p\lambda^{p-1}\,\mathrm{d}\lambda$ 积分即得完整 BDG 不等式。 $\blacksquare$

承前启后，本章以一座直连第 3 章随机微积分的桥梁收尾：在标准布朗运动生成的滤子下，*每一个*平方可积鞅都必然可以表示为布朗随机积分（没有“额外隐藏噪声”）。

> [!IMPORTANT] 定理 2.15（Itô 鞅表示定理（布朗滤子））
> 设 $(B_t)_{t \in [0, T]}$ 为标准 $d$ 维布朗运动（见第 3 章定义 3.1），$(\mathcal{F}_t^B)_{t \in [0, T]}$ 为其完备化自然滤子。
>
> 1. 对任意平方可积随机变量 $F \in L^2(\Omega, \mathcal{F}_T^B, {\mathbb{P}})$，存在唯一的循序可测过程 $H \in L^2_{\mathrm{prog}}([0, T] \times \Omega; {\mathbb{R}}^d)$，使得
>
> $$
> F = \mathbb{E}[F] + \int_0^T H_s \cdot \mathrm{d} B_s \qquad \text{a.s.}
> $$
> 2. 等价地，任意 $(\mathcal{F}_t^B)$-平方可积鞅 $(M_t)_{0 \le t \le T}$ 均存在唯一的 $H \in L^2_{\mathrm{prog}}$ 使其表示为 $M_t = M_0 + \int_0^t H_s \cdot \mathrm{d} B_s$（特别地，一切 $(\mathcal{F}_t^B)$-鞅皆有连续轨道修正）。

**Hilbert 空间正交补证明主干.** 记 $\mathcal{V} \coloneqq \bigl\{c + \int_0^T H_s\cdot\mathrm{d} B_s \;\big|\; c \in {\mathbb{R}},\; H \in L^2_{\mathrm{prog}}\bigr\} \subseteq L^2(\Omega, \mathcal{F}_T^B, {\mathbb{P}})$。由第 3 章 Itô 等距（定理 3.7）知 $\mathcal{V}$ 是 $L^2(\mathcal{F}_T^B)$ 的**闭线性子空间**（亦同时保证表示元 $H$ 的唯一性）。只需证明正交补 $\mathcal{V}^\perp = \{0\}$。任取确定性分段常值函数 $f \in L^2([0, T]; {\mathbb{R}}^d)$，其 Doléans–Dade 指数 $\mathcal{E}(f)_t \coloneqq \exp\!\bigl(\int_0^t f_s\cdot\mathrm{d} B_s - \frac{1}{2}\int_0^t |f_s|^2\,\mathrm{d} s\bigr)$ 由 Itô 公式满足 $\mathcal{E}(f)_T = 1 + \int_0^T \mathcal{E}(f)_s f_s\cdot\mathrm{d} B_s \in \mathcal{V}$。若 $Z \in \mathcal{V}^\perp$，则对任意分划 $0 = t_0 < t_1 < \dots < t_m = T$ 与实向量 $\alpha_1, \dots, \alpha_m \in {\mathbb{R}}^d$ 均有

$$
\mathbb{E}\!\left[Z \exp\!\left(\sum_{k=1}^{m} \alpha_k \cdot (B_{t_k} - B_{t_{k-1}})\right)\right] = 0.
$$

  左端作为复变量 $(\alpha_1, \dots, \alpha_m) \in {\mathbb{C}}^{md}$ 的整函数在 ${\mathbb{R}}^{md}$ 上恒为零，由卷三第 7 章解析延拓唯一性在纯虚轴 $\alpha_k = i\lambda_k$（$\lambda_k \in {\mathbb{R}}^d$）上亦恒为零。再由有限维特征函数唯一性及单调类定理，对一切 $A \in \mathcal{F}_T^B$ 均有 $\mathbb{E}[Z\mathbf{1}_A] = 0$，迫使 $Z = 0$ a.s.。故 $\mathcal{V} = L^2(\mathcal{F}_T^B)$，对 $F = M_T$ 取条件期望 $\mathbb{E}[\cdot \mid \mathcal{F}_t^B]$ 即立得 (2)。 $\blacksquare$

鞅表示定理不仅是金融数学中完全市场动态复制（Black–Scholes 对冲）的理论支柱，其被积过程 $H_s$ 的显式计算也将由第 3 章 Malliavin 演算中的 Clark–Ocone 公式给出。

## 2.4 数值实验：赌徒破产停时与非一致可积鞅反例

### Python / NumPy：双边界停时解析核验与乘性非 UI 鞅的尾部贡献

下方脚本演示两大核心现象：(1) 带吸收壁 $\{-a, b\}$（$a = 6,\, b = 10$）的随机游走：在对称情形（$p = 0.5$）下，由鞅 $S_n$ 与 $S_n^2 - n$ 应用可选停时定理立得 ${\mathbb{P}}(S_\tau = b) = \frac{a}{a+b} = 0.375$ 与 $\mathbb{E}[\tau] = ab = 60$；在非对称情形（$p = 0.45$）下，借指数鞅 $((1-p)/p)^{S_n}$ 与 $S_n - (2p-1)n$ 同样给出闭式解，与 $20{,}000$ 条轨迹仿真逐项核对。(2) 构造非负乘性鞅 $M_n = \prod_{k=1}^n \xi_k$（${\mathbb{P}}(\xi_k = 0.5) = {\mathbb{P}}(\xi_k = 1.5) = 1/2$），理论期望恒为 $\mathbb{E}[M_n] \equiv 1$，但因 $\mathbb{E}[\ln \xi_k] = \frac{1}{2}\ln(0.75) < 0$，按 SLLN 几乎所有轨道以指数速率趋于零，直观展示非一致可积鞅的期望主要由极少数大值贡献的现象。

```python
import numpy as np

def demo_gambler_ruin() -> None:
    rng = np.random.default_rng(2026)
    a, b, N_paths = 6, 10, 20000
    for p in [0.5, 0.45]:
        pos = np.zeros(N_paths, dtype=np.int32)
        alive = np.ones(N_paths, dtype=bool)
        tau = np.zeros(N_paths, dtype=np.int32)
        while np.any(alive):
            n_a = int(np.sum(alive))
            step = np.where(rng.random(n_a) < p, 1, -1)
            pos[alive] += step
            tau[alive] += 1
            alive = (pos > -a) & (pos < b)
        hit_b = float(np.mean(pos == b))
        mean_tau = float(np.mean(tau))
        if abs(p - 0.5) < 1e-12:
            th_p, th_tau = a / (a + b), float(a * b)
        else:
            r = (1.0 - p) / p
            th_p = (1.0 - r ** a) / (1.0 - r ** (a + b))
            th_tau = (b * th_p - a * (1.0 - th_p)) / (2.0 * p - 1.0)
        print(f"p={p:.2f}: hit_b={hit_b:.4f} (th {th_p:.4f}), "
              f"E[tau]={mean_tau:.2f} (th {th_tau:.2f})")

def demo_non_ui_martingale() -> None:
    rng = np.random.default_rng(2026)
    M_tr = 50000
    log_M = np.zeros(M_tr)
    # 理论期望恒等于 1, 但对数漂移 -0.1438/步 迫使几乎所有轨道趋零
    for k in range(1, 301):
        xi = np.where(rng.random(M_tr) < 0.5, 0.5, 1.5)
        log_M += np.log(xi)
        if k in {10, 50, 150, 300}:
            M_val = np.exp(log_M)
            frac = float(np.mean(M_val < 1e-4))
            print(f"n={k:3d}: mean={M_val.mean():.4f}, "
                  f"med={np.median(M_val):.2e}, P(<1e-4)={frac:.4f}")

if __name__ == "__main__":
    demo_gambler_ruin()
    demo_non_ui_martingale()
```

  **现象解读**：在双边界随机游走中，$p = 0.5$ 时实测胜率 $0.3769$ 与期望停时 $60.40$ 精确逼近解析解 $0.3750$ 与 $60.00$；当胜率微降至 $p = 0.45$，指数鞅公式预测胜率骤跌至 $0.0981$、期望停时 $44.31$，模拟值 $0.0951$ 与 $44.36$ 高度吻合。另一方面，考察非一致可积乘性鞅 $M_n$：至 $n = 50$ 时样本均值维持在 $0.9390$，但中位数已跌至 $7.53 \times 10^{-4}$；至 $n = 150$ 时 $97.06\%$ 的轨道低于 $10^{-4}$（中位数 $4.26 \times 10^{-10}$），样本均值却因极个别大幅上跳而波动至 $1.7638$；至 $n = 300$ 时 $99.98\%$ 轨道低于 $10^{-4}$、中位数为 $1.82 \times 10^{-19}$、样本均值跌至 $0.0000$——尽管严格数学上 $\mathbb{E}[M_{300}] \equiv 1$，绝大多数样本接近零，期望却主要由 $50{,}000$ 次采样难以捕捉的极大值贡献。

> [!NOTE] 多维视角贯通：条件期望、鞅论与随机微积分的接口
> - **Hilbert 几何与测度对偶视角**：条件期望把卷三第 12 章的正交投影（$L^2$ 均方滤波）与卷三第 5 章的 Radon–Nikodym 密度（$L^1$ 一般定义）统一起来，将在第 3.3 节非线性滤波中表现为贝叶斯最优估计器 $\pi_t(f) = \mathbb{E}[f(X_t)\mid\mathcal{Y}_t]$。
> - **极大控制与弱-强跃迁视角**：Doob 极大不等式（恰似卷三第 10 章 Hardy–Littlewood 极大算子的概率镜像）将终点 $L^p$ 控制整条轨迹；一致可积性精准划出几乎必然收敛通往 $L^1$ 收敛与可选停时定理的通行边界。
> - **半鞅分解接口（直抵第 3 章）**：Doob–Meyer 分解赋予连续鞅以唯一可预测二次变差 $\langle M \rangle_t$，成为 Itô 随机积分、Itô 等距与 Girsanov 测度变换的结构基础。

## 本章习题

1. **2.1** **[基础]**
    设 $X \in L^2(\Omega, \mathcal{F}, {\mathbb{P}})$，$\mathcal{G} \subseteq \mathcal{F}$ 为子 $\sigma$-代数。定义条件方差 $\operatorname{Var}(X \mid \mathcal{G}) \coloneqq \mathbb{E}[(X - \mathbb{E}[X \mid \mathcal{G}])^2 \mid \mathcal{G}]$。证明**全方差公式**

$$
\operatorname{Var}(X) = \mathbb{E}\bigl[\operatorname{Var}(X \mid \mathcal{G})\bigr] + \operatorname{Var}\bigl(\mathbb{E}[X \mid \mathcal{G}]\bigr),
$$

    并说明此式在 Hilbert 空间 $L^2(\Omega, \mathcal{F}, {\mathbb{P}})$ 中正是正交投影的勾股定理。
2. **2.2** **[基础]**
    设 $X_1, X_2, \dots$ 独立且 $\mathbb{E}[X_k] = 0$、$\operatorname{Var}(X_k) = \sigma_k^2 < \infty$，令 $S_n = \sum_{k=1}^n X_k$、$V_n = \sum_{k=1}^n \sigma_k^2$、$\mathcal{F}_n = \sigma(X_1, \dots, X_n)$。验证 $M_n \coloneqq S_n^2 - V_n$ 是 $(\mathcal{F}_n)$-鞅，并据此写出下鞅 $S_n^2$ 的离散 Doob 分解。
3. **2.3** **[进阶]**
    考察从 $S_0 = 0$ 出发的非对称简单随机游走 $S_n = \sum_{k=1}^n \xi_k$，其中 ${\mathbb{P}}(\xi_k = +1) = p \in (0, 1) \setminus \{\frac{1}{2}\}$、${\mathbb{P}}(\xi_k = -1) = q = 1 - p$。先验证 $Z_n \coloneqq (q/p)^{S_n}$ 是鞅；再对双边界停时 $\tau = \inf\{n \ge 0 \mid S_n \in \{-a, b\}\}$（$a, b \in {\mathbb{Z}}_{>0}$）严格论证停时有界截断后可取极限，导出

$$
{\mathbb{P}}(S_\tau = b) = \frac{1 - (q/p)^a}{1 - (q/p)^{a+b}},
$$

    并验证当 $p \to 1/2$ 时其极限恰为对称公式 $\frac{a}{a+b}$。
4. **2.4** **[进阶]**
    设 $(M_n)_{n \ge 0}$ 为非负鞅且 $M_0 = 1$。(a) 证明 $M_n$ 几乎必然收敛于某 $M_\infty \in L^1$ 且 $\mathbb{E}[M_\infty] \le 1$；(b) 若 $M_n = \prod_{k=1}^n Y_k$，其中 $Y_k > 0$ 独立同分布、$\mathbb{E}[Y_k] = 1$ 且 ${\mathbb{P}}(Y_k = 1) < 1$，结合严格 Jensen 不等式与 SLLN 证明 $M_n \to 0$ a.s.，进而断言 $\{M_n\}$ 必非一致可积。
5. **2.5** **[挑战]**
    （**Azuma–Hoeffding 鞅差集中不等式**）设 $(M_n)_{n \ge 0}$ 为鞅，满足有界鞅差条件 $|M_k - M_{k-1}| \le c_k$ a.s.（$k = 1, \dots, n$，常数 $c_k > 0$）。

   (a) 先证条件 Hoeffding 引理：若 $\mathbb{E}[D \mid \mathcal{G}] = 0$ 且 $|D| \le c$ a.s.，利用 $x \mapsto e^{\lambda x}$ 在 $[-c, c]$ 上的凸性线性上界与 $\cosh(\lambda c) \le e^{\lambda^2 c^2 / 2}$，证得对一切 $\lambda \in {\mathbb{R}}$ 均有 $\mathbb{E}[e^{\lambda D} \mid \mathcal{G}] \le e^{\lambda^2 c^2 / 2}$；
   (b) 借助塔性质递推 $\mathbb{E}[e^{\lambda(M_n - M_0)}]$ 并优化 Chernoff 参数 $\lambda$，完整证明对任意 $t > 0$：

$$
{\mathbb{P}}\bigl(|M_n - M_0| \ge t\bigr) \le 2\exp\!\left(-\frac{t^2}{2\sum_{k=1}^n c_k^2}\right).
$$

      （独立有界随机变量的锐利 Hoeffding 界与有界差分 McDiarmid 不等式见卷七第 4 章。）
6. **2.6** **[编程]**
    编写 Python 脚本：(a) 构造 $n = 100$ 步受历史状态符号调制步幅的非独立有界鞅差和（$|D_k| \le 1$），通过 $10^5$ 次模拟验证实证尾概率在 $t = 10, 20, 30$ 处严格满足习题 2.5 的 Azuma–Hoeffding 指数上界；(b) 对简单对称随机游走无界停时 $\tau = \inf\{n \ge 1 \mid S_n = 1\}$ 施加截断上限 $T_{\max} \in \{10^2, 10^3, 10^4\}$，统计命中率、截断均值 $\mathbb{E}[\tau \wedge T_{\max}]$ 的 $\sqrt{T_{\max}}$ 增长趋势以及 $\mathbb{E}[S_{\tau \wedge T_{\max}}] \approx 0$ 的守恒现象。
