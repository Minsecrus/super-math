# 第 15 章 因果推断：潜在结果框架、结构因果图与不变预测

> [!TIP] 从观察性关联分布跃迁至干预分布与反事实识别
> 第 5 章建立的统计推断理论围绕观测联合分布 ${\mathbb{P}}(X, A, Y)$ 与条件期望 $\mathbb{E}[Y\mid A=a, X=x]$ 展开，旨在回答“看到处理状态 $A=a$ 时，结果 $Y$ 通常如何表现”。然而科学决策与政策评估追问的是本质不同的问题：“若通过外部干预将整个总体的处理强制设为 $A=a$，结果分布 ${\mathbb{P}}(Y\mid \mathrm{do}(A=a))$ 将如何变化？对已观测到 $(A=0, Y=y)$ 的个体，若当初接受了 $A=1$，结果本会是多少？”从关联迈向因果，必须显式引入数据生成之外的结构性识别假设，并将“非参数可识别性”与“有限样本统计估计”清晰分离。
>
> 本章循着现代因果推断的三条核心主线系统展开：
>
> 1. **潜在结果框架与准实验识别**：以 Neyman–Rubin 潜在结果定义因果效应，建立 SUTVA、条件可忽略性与重叠性三大公理，证明 Rosenbaum–Rubin 倾向得分定理与增广逆概率加权（AIPW）的双重稳健乘积偏差恒等式，并在无随机化混杂情形下推导工具变量（IV / LATE）、双重差分（DID）与断点回归（RDD）的精确识别公式；
> 2. **结构因果图、$do$-演算与反事实**：形式化 Pearl 结构因果模型（SCM）与 $d$-分离准则，剖析混杂、中介与碰撞节点陷阱（Berkson 悖论与 M-偏倚），由 $do$-演算三条规则证明后门与前门调整公式，给出非参数可识别性的图论完备判据（ID 算法与树篱障碍），并阐明三阶因果梯、反事实三步法、辛普森悖论本质与 Rosenbaum 灵敏度分析；
> 3. **半参数效率、去偏机器学习与不变预测**：将第 5 章参数 Cramér–Rao 下界推广为路径导数意义下的有效影响函数（EIF），证明交叉拟合与 Neyman 正交性使非参数干扰估计仅需 $o_{{\mathbb{P}}}(n^{-1/4})$ 速率即可实现 $\sqrt{n}$-渐近正态，进而建立多环境干预下的不变因果预测（ICP）理论、有限样本覆盖保证与分布外稳健接口。

## 15.1 潜在结果、可识别性与准实验识别策略

在 Neyman–Rubin 框架下，因果效应被定义为同一研究个体在不同反事实处理水平下的结果之差。设样本空间中每个个体 $i$ 关联二元处理 $A_i\in\{0,1\}$、处理前协变量向量 $X_i\in\mathcal{X}\subseteq{\mathbb{R}}^p$ 以及一对**潜在结果**（potential outcomes）$\bigl(Y_i(0), Y_i(1)\bigr)\in{\mathbb{R}}^2$，分别表示个体 $i$ 在未接受处理与接受处理时的结果。个体因果效应定义为 $\tau_i \coloneqq Y_i(1) - Y_i(0)$。由于现实中每个个体至多被观测到一种处理状态，$Y_i(0)$ 与 $Y_i(1)$ 永远无法同时实现，这被称为**因果推断的根本困境**（fundamental problem of causal inference）。因此统计推断通常转向总体层面的因果泛函：

$$
\begin{aligned}
\tau &\coloneqq \mathbb{E}\bigl[Y(1) - Y(0)\bigr] && \text{（平均处理效应，ATE）}, \\
  \tau_{\mathrm{ATT}} &\coloneqq \mathbb{E}\bigl[Y(1) - Y(0)\mid A=1\bigr] && \text{（处理组平均效应，ATT）}, \\
  \tau(x) &\coloneqq \mathbb{E}\bigl[Y(1) - Y(0)\mid X=x\bigr] && \text{（条件平均处理效应，CATE）}.
\end{aligned}
$$

从观测数据 $W_i \coloneqq (X_i, A_i, Y_i) \stackrel{\mathrm{i.i.d.}}{\sim} P$ 非参数识别上述因果泛函，依赖三项结构公理。

> [!NOTE] 定义 15.1（SUTVA、条件可忽略性与重叠性）
> 设每个个体的完整随机向量为 $\bigl(X, A, Y(0), Y(1)\bigr)$，观测样本为 $W=(X,A,Y)$。定义**倾向得分**（propensity score）为条件处理概率 $e(x) \coloneqq {\mathbb{P}}(A=1\mid X=x)$。称完整数据分布满足强可忽略识别公理，若以下三条同时成立：
>
> 1. **稳定个体处理值假设（SUTVA）与一致性**：不同个体间不存在处理溢出或交互干扰，且每种处理水平无隐藏多版本差异，从而观测结果与潜在结果由**一致性**（consistency）精确关联：
>
> $$
> Y = A\,Y(1) + (1-A)\,Y(0) = Y(A). \tag{15.1}
> $$
> 2. **条件可忽略性 / 条件可交换性**（unconfoundedness / conditional exchangeability）：给定可观测协变量 $X$ 后，处理分配与潜在结果条件独立：
>
> $$
> \bigl(Y(0),\, Y(1)\bigr) \perp A \mid X. \tag{15.2}
> $$
> 3. **重叠性 / 正性**（overlap / positivity）：存在常数 $\eta \in (0, 1/2)$，使得倾向得分几乎必然远离边界 $0$ 与 $1$：
>
> $$
> \eta \le e(X) \le 1 - \eta \qquad \text{a.s.} \tag{15.3}
> $$

在简单随机分配的试验中，$A$ 独立于 $\bigl(X,Y(0),Y(1)\bigr)$ 且 ${\mathbb{P}}(A=1)\in(0,1)$，公理 (2)–(3) 自动成立，观测组均值差 $\mathbb{E}[Y\mid A=1] - \mathbb{E}[Y\mid A=0]$ 直接等于 $\tau$。但在观测研究中，若协变量 $X$ 维数 $p$ 较高，直接按 $X$ 精确分层匹配将遭遇维数灾难。Rosenbaum–Rubin 倾向得分定理表明，标量函数 $e(X)$ 构成了平衡处理组与对照组协变量分布的最粗得分。

> [!IMPORTANT] 定理 15.2（Rosenbaum–Rubin 倾向得分定理与 ATE 识别）
> 称可测映射 $b:\mathcal{X}\to{\mathbb{R}}^q$ 为**平衡得分**（balancing score），若满足 $X \perp A \mid b(X)$。在定义 15.1 的假设下，记真实条件结果均值 $\mu_a(x) \coloneqq \mathbb{E}[Y\mid A=a, X=x]$（$a\in\{0,1\}$）。则：
>
> 1. **平衡性与最粗性**：倾向得分 $e(X)$ 是平衡得分；进一步，$b(X)$ 为平衡得分当且仅当存在可测函数 $f$ 使得 $e(X) = f(b(X))$ 几乎必然成立。
> 2. **倾向得分可忽略性**：若 $\bigl(Y(0), Y(1)\bigr)\perp A\mid X$，则对任意平衡得分 $b(X)$（特别是标量 $e(X)$）均有
>
> $$
> \bigl(Y(0),\, Y(1)\bigr) \perp A \mid b(X).
> $$
> 3. **标准化与逆概率加权识别**：平均处理效应 $\tau$ 可等价地经由**g-公式标准化**（g-formula / outcome regression）或**逆概率加权**（IPW）从观测分布唯一识别：
>
> $$
> \tau
>     = \mathbb{E}\bigl[\mu_1(X) - \mu_0(X)\bigr]
>     = \mathbb{E}\!\left[\frac{A Y}{e(X)} - \frac{(1-A) Y}{1-e(X)}\right]. \tag{15.4}
> $$

**证明.** (1) 为证 $X\perp A\mid e(X)$，因 $A\in\{0,1\}$，只需证明 ${\mathbb{P}}(A=1\mid X, e(X)) = {\mathbb{P}}(A=1\mid e(X))$。左端因 $e(X)$ 是 $X$ 的确定性函数而等于 ${\mathbb{P}}(A=1\mid X)=e(X)$；对右端应用条件期望的塔性质：

$$
{\mathbb{P}}(A=1\mid e(X))
  = \mathbb{E}\bigl[{\mathbb{P}}(A=1\mid X)\mid e(X)\bigr]
  = \mathbb{E}\bigl[e(X)\mid e(X)\bigr]
  = e(X),
$$

故 $X\perp A\mid e(X)$。若 $b(X)$ 为任意平衡得分，则 $e(X) = {\mathbb{P}}(A=1\mid X) = {\mathbb{P}}(A=1\mid X, b(X)) = {\mathbb{P}}(A=1\mid b(X))$，后者正是 $b(X)$ 的可测函数。反之若 $e(X)=f(b(X))$，同理得 ${\mathbb{P}}(A=1\mid b(X)) = \mathbb{E}[e(X)\mid b(X)] = e(X) = {\mathbb{P}}(A=1\mid X, b(X))$，从而 $X\perp A\mid b(X)$。

(2) 固定平衡得分 $b(X)$，联合运用塔性质、条件可忽略性 (15.2) 与 $e(X)=f(b(X))$：

$$
\begin{aligned}
{\mathbb{P}}\bigl(A=1\mid Y(0), Y(1), b(X)\bigr)
  &= \mathbb{E}\bigl[{\mathbb{P}}\bigl(A=1\mid Y(0), Y(1), X\bigr) \mid Y(0), Y(1), b(X)\bigr] \\
  &= \mathbb{E}\bigl[e(X) \mid Y(0), Y(1), b(X)\bigr]
   = f\bigl(b(X)\bigr)
   = {\mathbb{P}}\bigl(A=1\mid b(X)\bigr),
\end{aligned}
$$

即证 $\bigl(Y(0),Y(1)\bigr)\perp A\mid b(X)$。

(3) 由一致性 (15.1) 与条件可忽略性 (15.2)，在正性条件 (15.3) 保证条件期望良定义的条件下，$\mu_1(X) = \mathbb{E}[Y(1)\mid A=1, X] = \mathbb{E}[Y(1)\mid X]$，外层取期望即得 $\mathbb{E}[Y(1)] = \mathbb{E}[\mu_1(X)]$；对 $a=0$ 同理，推出标准化公式。对于 IPW 表达式，再次利用一致性与塔性质：

$$
\mathbb{E}\!\left[\frac{A Y}{e(X)}\right]
  = \mathbb{E}\!\left[\frac{\mathbb{E}[A\, Y(1)\mid X]}{e(X)}\right]
  = \mathbb{E}\!\left[\frac{\mathbb{E}[A\mid X]\,\mathbb{E}[Y(1)\mid X]}{e(X)}\right]
  = \mathbb{E}\bigl[Y(1)\bigr],
$$

对 $(1-A)Y/(1-e(X))$ 同理，两式相减即得 (15.4)。 $\blacksquare$

在有限样本估计中，直接替换未知干扰函数得到**结果回归估计量** $\widehat\tau_{\mathrm{OR}} = \frac{1}{n}\sum_{i=1}^n \bigl(\widehat\mu_1(X_i) - \widehat\mu_0(X_i)\bigr)$ 与 Horvitz–Thompson 型 IPW 估计量 $\widehat\tau_{\mathrm{IPW}} = \frac{1}{n}\sum_{i=1}^n \bigl(\frac{A_i Y_i}{\widehat e(X_i)} - \frac{(1-A_i)Y_i}{1-\widehat e(X_i)}\bigr)$（工程上常归一化权重为 Hájek 稳定化 IPW，以降低极端权重方差并保持平移等变性）。然而 $\widehat\tau_{\mathrm{OR}}$ 在结果模型误设时可能不一致，$\widehat\tau_{\mathrm{IPW}}$ 在倾向模型误设时可能不一致且在近似违背重叠性时方差剧增。将两者结合并对结果回归残差施以逆概率加权纠偏，便得到兼具稳健性与效率的**增广逆概率加权**（AIPW）估计量。

> [!IMPORTANT] 定理 15.3（增广逆概率加权（AIPW）与双重稳健性）
> 在定义 15.1 的假设下，对任意确定性（或基于独立辅助样本训练的）候选结果函数 $\widetilde\mu = (\widetilde\mu_0,\widetilde\mu_1)$ 与满足 $\widetilde e(X)\in[\eta',1-\eta']$（$\eta'>0$）的候选倾向得分 $\widetilde e$，定义 AIPW 影响得分
>
> $$
> \begin{aligned}
>   \psi_{\mathrm{AIPW}}(W;\widetilde\mu,\widetilde e)
>   &\coloneqq \widetilde\mu_1(X) - \widetilde\mu_0(X) \\
>   &\quad + \frac{A\bigl(Y - \widetilde\mu_1(X)\bigr)}{\widetilde e(X)}
>     - \frac{(1-A)\bigl(Y - \widetilde\mu_0(X)\bigr)}{1 - \widetilde e(X)}.
> \end{aligned} \tag{15.5}
> $$
>
> 则其期望与真实 ATE 之差满足精确的**乘积误差恒等式**：
>
> $$
> \begin{aligned}
>   \mathbb{E}\bigl[\psi_{\mathrm{AIPW}}(W;\widetilde\mu,\widetilde e)\bigr] - \tau
>   &= \mathbb{E}\!\left[\frac{\widetilde e(X) - e(X)}{\widetilde e(X)}\bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr)\right] \\
>   &\quad + \mathbb{E}\!\left[\frac{\widetilde e(X) - e(X)}{1 - \widetilde e(X)}\bigl(\widetilde\mu_0(X) - \mu_0(X)\bigr)\right].
> \end{aligned} \tag{15.6}
> $$
>
> 由此成立**双重稳健性**（double robustness）：只要结果模型（$\widetilde\mu_a = \mu_a$，$a\in\{0,1\}$）或倾向模型（$\widetilde e = e$）二者之一正确指定，式 (15.6) 右端即精确为零。采用样本分裂或 $K$-折交叉拟合计算经验均值 $\widehat\tau_{\mathrm{AIPW}}$ 时，只要倾向估计保持上述正性界，结果有有限二阶矩，两干扰估计均在 $L^2$ 中收敛至有界极限且至少其一在 $L^2$ 意义下一致于真值，$\widehat\tau_{\mathrm{AIPW}}$ 即为 $\tau$ 的一致估计量。

**证明.** 由定理 15.2(3)，$\tau = \mathbb{E}[\mu_1(X) - \mu_0(X)]$。先处理 $a=1$ 对应分量：由一致性与条件可忽略性，$\mathbb{E}[AY\mid X] = \mathbb{E}[A\mid X]\,\mathbb{E}[Y(1)\mid X] = e(X)\mu_1(X)$。固定 $X$ 取条件期望：

$$
\begin{aligned}
&\mathbb{E}\!\left[\widetilde\mu_1(X) + \frac{A\bigl(Y - \widetilde\mu_1(X)\bigr)}{\widetilde e(X)} - \mu_1(X) \,\middle|\, X\right] \\
  &\quad = \bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr) + \frac{e(X)\bigl(\mu_1(X) - \widetilde\mu_1(X)\bigr)}{\widetilde e(X)} \\
  &\quad = \left(1 - \frac{e(X)}{\widetilde e(X)}\right)\bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr)
   = \frac{\widetilde e(X) - e(X)}{\widetilde e(X)}\bigl(\widetilde\mu_1(X) - \mu_1(X)\bigr).
\end{aligned}
$$

对称地，对 $a=0$ 对应分量利用 $\mathbb{E}[(1-A)Y\mid X] = (1-e(X))\mu_0(X)$，有

$$
\begin{aligned}
&\mathbb{E}\!\left[\widetilde\mu_0(X) + \frac{(1-A)\bigl(Y - \widetilde\mu_0(X)\bigr)}{1 - \widetilde e(X)} - \mu_0(X) \,\middle|\, X\right] \\
  &\quad = \left(1 - \frac{1 - e(X)}{1 - \widetilde e(X)}\right)\bigl(\widetilde\mu_0(X) - \mu_0(X)\bigr)
   = \frac{e(X) - \widetilde e(X)}{1 - \widetilde e(X)}\bigl(\widetilde\mu_0(X) - \mu_0(X)\bigr).
\end{aligned}
$$

两式相减并对 $X$ 取全期望，即证精确乘积恒等式 (15.6)。由 Cauchy–Schwarz 不等式，误差上界受控于 $\frac{1}{\eta'}\|\widetilde e - e\|_{L^2}\bigl(\|\widetilde\mu_1 - \mu_1\|_{L^2} + \|\widetilde\mu_0 - \mu_0\|_{L^2}\bigr)$，故任一干扰模型一致即保证估计量一致。 $\blacksquare$

当存在未观测混杂 $U$ 同时影响处理 $A$ 与结果 $Y$ 时，条件可忽略性 (15.2) 失效，上述依赖可观测协变量调整的方法（OR、IPW、AIPW）一般无法保证一致性。此时须借助外部准实验变异源——工具变量、面板差分或外生分配断点——实现局部或子群体因果识别。

> [!IMPORTANT] 定理 15.4（二元工具变量与局部平均处理效应（LATE））
> 设二元工具变量 $Z\in\{0,1\}$、二元处理 $A\in\{0,1\}$ 与结果 $Y\in{\mathbb{R}}$ 满足外延潜在结果表示：每个个体具有潜在处理 $\bigl(A(0), A(1)\bigr)\in\{0,1\}^2$ 与潜在结果 $Y(a,z)$，观测满足 $A=A(Z)$ 与 $Y=Y(A,Z)$。将总体按 $\bigl(A(0),A(1)\bigr)$ 划分为四类**主分层**（principal strata）：**依从者**（compliers，$(0,1)$）、**总接受者**（always-takers，$(1,1)$）、**总拒绝者**（never-takers，$(0,0)$）与**违逆者**（defiers，$(1,0)$）。假设以下四条 Angrist–Imbens–Rubin 工具变量条件成立：
>
> 1. **随机独立性**：$\bigl(Y(0,0), Y(0,1), Y(1,0), Y(1,1), A(0), A(1)\bigr) \perp Z$；
> 2. **排他限制**（exclusion restriction）：$Z$ 仅经由 $A$ 影响 $Y$，即对一切 $a,z\in\{0,1\}$ 几乎必然有 $Y(a,z) = Y(a)$；
> 3. **相关性**（relevance）：第一阶段效应非零，$\mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0] \neq 0$；
> 4. **单调性**（monotonicity / 无违逆者）：$A(1) \ge A(0)$ 几乎必然成立。
>
> 则 Wald 比值与二元两阶段最小二乘（2SLS）总体系数精确识别依从者的**局部平均处理效应**（LATE）：
>
> $$
> \tau_{\mathrm{LATE}}
>   \coloneqq \mathbb{E}\bigl[Y(1) - Y(0)\mid A(1) > A(0)\bigr]
>   = \frac{\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]}{\mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0]}
>   = \frac{\operatorname{Cov}(Z, Y)}{\operatorname{Cov}(Z, A)}. \tag{15.7}
> $$

**证明.** 由排他限制与一致性，$Y(A(z), z) = Y(A(z)) = Y(0) + A(z)\bigl(Y(1) - Y(0)\bigr)$。借助随机独立性计算意向治疗（ITT）分子：

$$
\begin{aligned}
\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]
  &= \mathbb{E}\bigl[Y(A(1)) - Y(A(0))\bigr] \\
  &= \mathbb{E}\Bigl[\bigl(A(1) - A(0)\bigr)\bigl(Y(1) - Y(0)\bigr)\Bigr].
\end{aligned}
$$

由单调性，$A(1) - A(0) \in \{0, 1\}$ 几乎必然成立，且 $A(1) - A(0) = 1$ 当且仅当个体为依从者（$A(1)=1, A(0)=0$）。按主分层展开全期望得

$$
\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]
  = {\mathbb{P}}\bigl(A(1) > A(0)\bigr)\,\mathbb{E}\bigl[Y(1) - Y(0)\mid A(1) > A(0)\bigr].
$$

同理，分母满足 $\mathbb{E}[A\mid Z=1] - \mathbb{E}[A\mid Z=0] = \mathbb{E}[A(1) - A(0)] = {\mathbb{P}}(A(1) > A(0))$，由相关性知该概率严格为正。两式相除即得第一个等号。最后，对二元随机变量 $Z\in\{0,1\}$（记 $q = {\mathbb{P}}(Z=1)\in(0,1)$），直接计算得 $\operatorname{Cov}(Z, Y) = q(1-q)\bigl(\mathbb{E}[Y\mid Z=1] - \mathbb{E}[Y\mid Z=0]\bigr)$，对 $A$ 同理，因子 $q(1-q)$ 在分子分母精确抵消，证得 $\frac{\operatorname{Cov}(Z,Y)}{\operatorname{Cov}(Z,A)}$ 亦等于 $\tau_{\mathrm{LATE}}$。 $\blacksquare$

除工具变量外，面板时间维度与确定性分配阈值提供了另外两类核心准实验识别机制。

> [!IMPORTANT] 命题 15.5（双重差分（DID）与断点回归（RDD）识别）
> 1. **两期两组双重差分（DID）**：设个体归属处理组（$G=1$）或对照组（$G=0$），在干预期前（$t=0$）两组均未受处理，干预期后（$t=1$）仅处理组接受处理，观测结果为 $Y_0 = Y_0(0)$ 与 $Y_1 = G Y_1(1) + (1-G) Y_1(0)$（**无预期效应**）。若满足**平行趋势假设**（parallel trends）：
>
> $$
> \mathbb{E}\bigl[Y_1(0) - Y_0(0)\mid G=1\bigr]
>     = \mathbb{E}\bigl[Y_1(0) - Y_0(0)\mid G=0\bigr],
> $$
>
>   则处理组在 $t=1$ 期的平均处理效应 $\tau_{\mathrm{ATT}} \coloneqq \mathbb{E}[Y_1(1)-Y_1(0)\mid G=1]$ 可由观测双重差分精确识别：
>
> $$
> \tau_{\mathrm{ATT}}
>     = \bigl(\mathbb{E}[Y_1\mid G=1] - \mathbb{E}[Y_0\mid G=1]\bigr)
>       - \bigl(\mathbb{E}[Y_1\mid G=0] - \mathbb{E}[Y_0\mid G=0]\bigr). \tag{15.8}
> $$
> 2. **精确与模糊断点回归（RDD）**：设连续驱动变量 $R\in{\mathbb{R}}$ 在已知阈值 $c$ 处触发处理分配，$c$ 两侧任意邻域均有正概率，且条件均值函数 $r\mapsto\mathbb{E}[Y(a)\mid R=r]$（$a\in\{0,1\}$）在 $r=c$ 处连续。
>
> - **精确 RDD**（Sharp RDD）：若 $A = \mathbf{1}_{\{R\ge c\}}$，则断点处条件平均处理效应 $\tau_{\mathrm{SRD}} \coloneqq \mathbb{E}[Y(1)-Y(0)\mid R=c]$ 由左右单侧极限之差识别：
>
> $$
> \tau_{\mathrm{SRD}}
>       = \lim_{r\downarrow c}\mathbb{E}[Y\mid R=r] - \lim_{r\uparrow c}\mathbb{E}[Y\mid R=r]. \tag{15.9}
> $$
> - **模糊 RDD**（Fuzzy RDD）：若处理概率在 $c$ 处发生非零跳跃 $\lim_{r\downarrow c}\mathbb{E}[A\mid R=r] \neq \lim_{r\uparrow c}\mathbb{E}[A\mid R=r]$，将阈值跨越指示量 $Z = \mathbf{1}_{\{R\ge c\}}$ 视为局部工具变量；设 $A=A^-(R)(1-Z)+A^+(R)Z$，$A^+\ge A^-$，且阈值只通过实际处理影响结果。若各主分层的条件概率与层内潜在结果均值在 $r=c$ 处连续，则，极限 Wald 商识别断点处依从者局部处理效应：
>
> $$
> \tau_{\mathrm{FRD}}
>       = \frac{\lim_{r\downarrow c}\mathbb{E}[Y\mid R=r] - \lim_{r\uparrow c}\mathbb{E}[Y\mid R=r]}{\lim_{r\downarrow c}\mathbb{E}[A\mid R=r] - \lim_{r\uparrow c}\mathbb{E}[A\mid R=r]}. \tag{15.10}
> $$

**证明.** (1) 在 $\tau_{\mathrm{ATT}} = \mathbb{E}[Y_1(1)\mid G=1] - \mathbb{E}[Y_1(0)\mid G=1]$ 中加减 $\mathbb{E}[Y_0(0)\mid G=1]$，并利用平行趋势假设将反事实增量 $\mathbb{E}[Y_1(0)-Y_0(0)\mid G=1]$ 替换为对照组可观测增量 $\mathbb{E}[Y_1(0)-Y_0(0)\mid G=0] = \mathbb{E}[Y_1\mid G=0] - \mathbb{E}[Y_0\mid G=0]$，再由一致性与无预期效应代换即证 (15.8)。

(2) 对精确 RDD，当 $r\ge c$ 时 $A=1$ 故 $\mathbb{E}[Y\mid R=r] = \mathbb{E}[Y(1)\mid R=r]$，由右连续性得 $\lim_{r\downarrow c}\mathbb{E}[Y\mid R=r] = \mathbb{E}[Y(1)\mid R=c]$；当 $r<c$ 时 $A=0$，由左连续性得 $\lim_{r\uparrow c}\mathbb{E}[Y\mid R=r] = \mathbb{E}[Y(0)\mid R=c]$，相减即得 (15.9)。对模糊 RDD，在阈值邻域 $R\in(c-\delta, c+\delta)$ 内对潜在结果按局部主分层展开，利用各分层概率与层内条件均值在 $r=c$ 处的连续性令 $\delta\downarrow 0$，分子收敛至 ${\mathbb{P}}\bigl(A^+(c) > A^-(c)\mid R=c\bigr)\,\tau_{\mathrm{FRD}}$，分母收敛至 ${\mathbb{P}}\bigl(A^+(c) > A^-(c)\mid R=c\bigr) > 0$，相除即证 (15.10)。 $\blacksquare$

#### 例 15.6（准实验失效边界：弱工具变量偏差放大与非平行趋势）

(1) **弱工具变量偏差放大**：在线性结构模型 $Y = \tau A + \varepsilon$ 中，即使外生性仅受微小扰动 $\operatorname{Cov}(Z, \varepsilon) = \delta \neq 0$，工具变量估计量渐近收敛至 $\tau + \frac{\operatorname{Cov}(Z,\varepsilon)}{\operatorname{Cov}(Z,A)} = \tau + \frac{\delta}{\operatorname{Cov}(Z,A)}$。当工具变量较弱（$\operatorname{Cov}(Z,A)$ 接近 $0$，如临床试验依从率不足 $5\%$）时，分母趋近零会将极微弱的外生性偏离 $\delta$ 放大数十倍，有限样本中 2SLS 估计也可能很不稳定。
(2) **DID 与 RDD 的诊断**：两组干预前的趋势差异会引起对平行趋势的疑虑，驱动变量密度在阈值处跳跃也可能提示存在人为操控。这些诊断本身都不能判定识别公式是否成立。DID 的关键在于若无干预，两组从基期到干预后的平均增量是否相同；精确 RDD 的关键在于潜在结果的条件均值是否连续。

## 15.2 结构因果图（DAG）、$do$-演算与反事实推理

潜在结果框架擅长刻画静态处理对比与半参数统计估计，但对复杂多变量系统的条件可忽略性判定（究竟应当控制哪些协变量、不可控制哪些协变量）缺乏透明的图论语法。Pearl 结构因果模型（SCM）用有向无环图（DAG）显式编码变量间的机制依赖，为非参数识别与反事实推理提供完备代数工具。

> [!NOTE] 定义 15.7（结构因果模型、截断因子分解与 $d$-分离）
> 1. **结构因果模型（SCM）**：四元组 $\mathcal{M} = (U, V, F, P(U))$，其中 $U$ 为外生隐变量集合，$V = (V_1,\dots,V_m)$ 为内生观测变量集合，$F = (f_1,\dots,f_m)$ 为确定性结构方程组，沿有向无环图（因果 DAG）$G=(V,E)$ 的拓扑序依次生成内生变量：
>
> $$
> V_i = f_i(\mathrm{pa}_i, U_i), \qquad i = 1,\dots,m,
> $$
>
>   其中 $\mathrm{pa}_i \subseteq V$ 为 $V_i$ 在 $G$ 中的父节点集。若各 $U_i$ 相互独立，称 $\mathcal{M}$ 为**Markovian 模型**，其观测分布满足**Markov 兼容性**（Markov factorization）：$p(v) = \prod_{i=1}^m p(v_i\mid \mathrm{pa}_i)$。若某些 $U_i, U_j$ 存在未观测共同混杂因子，则称 $\mathcal{M}$ 为**半 Markovian 模型**，在图 $G$（无环有向混合图，ADMG）中以双向虚边 $V_i \leftrightarrow V_j$ 标记隐变量混杂。
> 2. **$do$-干预与截断因子分解**：对子集 $X\subseteq V$ 施加原子干预 $\mathrm{do}(X=x)$，对应将 $X$ 中各节点的结构方程替换为常数赋值 $X\coloneqq x$、删去 $G$ 中所有指向 $X$ 的入边得到截断图 $G_{\overline{X}}$。在 Markovian 模型中，干预分布由**截断因子分解**（g-公式）给出：
>
> $$
> p\bigl(v\mid\mathrm{do}(X=x)\bigr)
>     = \begin{cases}
>       \displaystyle \prod_{V_i\notin X} p(v_i\mid\mathrm{pa}_i), & v_X = x, \\
>       0, & v_X \neq x.
>     \end{cases} \tag{15.11}
> $$
>
>   在潜在结果语言中，对节点 $X$ 分裂为随机部分 $X$ 与固定干预部分 $x$ 所得的**单世界干预图**（SWIG）将 $Y_{\mathrm{do}(X=x)}$ 与潜在结果 $Y(x)$ 严格对齐，使条件可忽略性直接转化为图上的 $d$-分离判定。
> 3. **$d$-分离与三类基本路径结构**：设 $\pi$ 为 $G$ 中连接节点 $a,b$ 的一条无向路径，$Z\subseteq V\setminus\{a,b\}$。称 $\pi$ 被 $Z$ **阻断**（blocked），若 $\pi$ 上存在节点 $w$ 满足下述两者之一：
>
> - $w$ 为非碰撞节点（**链（中介）** $u\to w\to v$、**分叉（混杂）** $u\leftarrow w\to v$，在 ADMG 中亦含 $u\leftrightarrow w\to v$），且 $w\in Z$；
> - $w$ 为**碰撞节点**（collider）$u\to w\leftarrow v$（在 ADMG 中亦包括 $u\to w\leftrightarrow v$ 等双箭头汇入结构），且 $w$ 本身及其全部后代节点均不属于 $Z$。
>
>   若不相交节点集 $A,B$ 间所有路径均被 $Z$ 阻断，称 $Z$ 在 $G$ 中**$d$-分离** $A$ 与 $B$，记作 $(A\perp B\mid Z)_G$。在 Markov 兼容分布中，$(A\perp B\mid Z)_G$ 严格蕴含概率条件独立 $A\perp B\mid Z$。

上述三类基本路径（分叉混杂、链式中介、碰撞节点）结构对比如下：

![矢量示意图](./figures/tikz-c857c8f091.svg)

三图从左至右依次展示了**混杂**（$Z\to X, Z\to Y$，须对 $Z$ 条件化阻断后门）、**中介**（$X\to M\to Y$，对 $M$ 条件化会截断因果效应）与**碰撞**（$X\to C\leftarrow Y$，默认阻断，对 $C$ 或其后代条件化反而打开虚假相关路径）。

记 $G_{\overline{X}}$ 为删去 $G$ 中所有指向 $X$ 的入边所得之图，$G_{\underline{X}}$ 为删去自 $X$ 出发的所有出边所得之图，$G_{\overline{X}\underline{Z}}$ 为同时删去指向 $X$ 的入边与自 $Z$ 出发的出边所得之图。凭借这组图手术与 $d$-分离，Pearl 建立了由观测分布代数化简干预分布的 $do$-演算公理。

> [!IMPORTANT] 定理 15.8（Pearl $do$-演算三条规则、后门准则与前门准则）
> 设因果图 $G$（可含双向隐变量边）与观测分布 $p(v)$ 相容，以下假设用到的条件分布均满足正性。对任意互不相交子集 $X,Y,Z,W\subseteq V$，记 $Z(W)$ 为 $Z$ 中在 $G_{\overline{X}}$ 里不是 $W$ 中任何节点祖先的子集。
>
> 1. **$do$-演算三条规则**：
>
> - **规则 1（观测插入/删除）**：若 $(Y\perp Z\mid X, W)_{G_{\overline{X}}}$，则
>
> $$
> p\bigl(y\mid\mathrm{do}(x), z, w\bigr) = p\bigl(y\mid\mathrm{do}(x), w\bigr).
> $$
> - **规则 2（干预与观测互换）**：若 $(Y\perp Z\mid X, W)_{G_{\overline{X}\underline{Z}}}$，则
>
> $$
> p\bigl(y\mid\mathrm{do}(x), \mathrm{do}(z), w\bigr) = p\bigl(y\mid\mathrm{do}(x), z, w\bigr).
> $$
> - **规则 3（干预插入/删除）**：若 $(Y\perp Z\mid X, W)_{G_{\overline{X}\overline{Z(W)}}}$，则
>
> $$
> p\bigl(y\mid\mathrm{do}(x), \mathrm{do}(z), w\bigr) = p\bigl(y\mid\mathrm{do}(x), w\bigr).
> $$
> 2. **后门准则**（Back-door Criterion）：若变量集 $Z$ 不含 $X$ 的任何后代，且阻断了 $X$ 与 $Y$ 间所有以指向 $X$ 之箭头起始的路径（即 $(Y\perp X\mid Z)_{G_{\underline{X}}}$），则干预分布可识别为
>
> $$
> p\bigl(y\mid\mathrm{do}(x)\bigr) = \sum_z p(y\mid x, z)\,p(z). \tag{15.12}
> $$
> 3. **前门准则**（Front-door Criterion）：即便 $X$ 与 $Y$ 间存在未观测混杂 $U$，若中介集 $M$ 满足：(a) 拦截所有 $X\to\cdots\to Y$ 的有向路径；(b) $X$ 到 $M$ 无未阻断后门路径；(c) $X$ 阻断 $M$ 到 $Y$ 的全部后门路径，且 $p(x,m)>0$，则干预分布可识别为
>
> $$
> p\bigl(y\mid\mathrm{do}(x)\bigr)
>     = \sum_m p(m\mid x)\sum_{x'} p(y\mid m, x')\,p(x'). \tag{15.13}
> $$

**由 $do$-演算三条规则推导后门与前门调整公式.** 先证 (2)：按 $Z$ 展开全概率公式得 $p(y\mid\mathrm{do}(x)) = \sum_z p(y\mid\mathrm{do}(x), z)\,p(z\mid\mathrm{do}(x))$。因 $Z$ 不含 $X$ 的后代，在 $G_{\overline{X}}$ 中 $X$ 无入边且无通往 $Z$ 的有向路，故 $(Z\perp X)_{G_{\overline{X}}}$，令规则 3 中 $W=\varnothing$ 即得 $p(z\mid\mathrm{do}(x)) = p(z)$。再由后门阻断条件 $(Y\perp X\mid Z)_{G_{\underline{X}}}$，直接应用规则 2 得 $p(y\mid\mathrm{do}(x), z) = p(y\mid x, z)$，代回即证 (15.12)。

再证 (3)：按中介变量 $M$ 展开：

$$
p\bigl(y\mid\mathrm{do}(x)\bigr)
  = \sum_m p\bigl(y\mid\mathrm{do}(x), m\bigr)\,p\bigl(m\mid\mathrm{do}(x)\bigr).
$$

由条件 (b)，$(M\perp X)_{G_{\underline{X}}}$，应用规则 2 得 $p(m\mid\mathrm{do}(x)) = p(m\mid x)$。对首项因子，由条件 (a) 与 (c)，在删去指向 $X$ 的入边与自 $M$ 出发的出边之图 $G_{\overline{X}\underline{M}}$ 中，$M$ 到 $Y$ 的全部路径均须经由指向 $M$ 的入边且被 $X$ 阻断，故 $(Y\perp M\mid X)_{G_{\overline{X}\underline{M}}}$，由规则 2 得 $p(y\mid\mathrm{do}(x), m) = p(y\mid\mathrm{do}(x), \mathrm{do}(m))$。接着在 $G_{\overline{M}\overline{X}}$ 中，因 $M$ 拦截全部 $X\to Y$ 有向路且 $X,M$ 入边均已删去，$(Y\perp X\mid M)_{G_{\overline{M}\overline{X}}}$，由规则 3 消去 $\mathrm{do}(x)$ 得 $p(y\mid\mathrm{do}(x),\mathrm{do}(m)) = p(y\mid\mathrm{do}(m))$。最后按条件 (c)，$X$ 构成 $M\to Y$ 的有效后门调整集（$X$ 非 $M$ 后代且阻断 $M$ 至 $Y$ 全部后门路），直接套用已证的后门公式 (15.12) 得 $p(y\mid\mathrm{do}(m)) = \sum_{x'} p(y\mid m, x')\,p(x')$，合并两项即证 (15.13)。 $\blacksquare$

自然要问：面对任意含未观测双向边的半 Markovian 因果图 $G$，$do$-演算三条规则是否足以判定一切可识别的干预分布？Huang–Valtorta 与 Shpitser–Pearl 独立给出了肯定的完备解答，并将不可识别的唯一图论障碍刻画为“树篱”结构。

> [!NOTE] 定义 15.9（$c$-分量、$C$-森林与树篱障碍）
> 设 $G=(V,E)$ 为半 Markovian 图（含双向虚边集 $E_{\leftrightarrow}$）。
>
> 1. 将 $V$ 按双向虚边连通性划分为等价类，每个极大双向连通分量称为一个**$c$-分量**（confounded component / district），记 $G$ 的 $c$-分量划分为 $\mathcal{C}(G)$。
> 2. 称 $G$ 的子图 $F$ 为以非空节点集 $R\subseteq V(F)$ 为根的**$R$-根 $C$-森林**（$R$-rooted $C$-forest），若 $F$ 仅构成单个 $c$-分量，且 $F$ 中每个节点至多有一条有向出边、$R$ 恰好为 $F$ 中无有向出边（无子节点）的节点集（从而 $F$ 的有向边构成指向 $R$ 的森林，每个非根节点均有有向路径指向 $R$）。
> 3. 设 $F, F'$ 为两个具有相同根集 $R$ 的 $C$-森林满足 $F'\subsetneq F$，且 $R\subseteq\mathrm{An}_{G_{\overline{X}}}(Y)$、$F\cap X \neq \varnothing$、$F'\cap X = \varnothing$。称有序对 $(F, F')$ 为针对干预查询 $p(y\mid\mathrm{do}(x))$ 的一个**树篱**（hedge）。

> [!IMPORTANT] 定理 15.10（非参数可识别性的完备图论判据与 ID 算法）
> 对任意半 Markovian 因果图 $G$ 与不相交节点集 $X,Y\subseteq V$，以下四个命题严格等价：
>
> 1. 干预分布 $p(y\mid\mathrm{do}(x))$ 可由图 $G$ 与任意与之兼容的正观测分布 $p(v)$ 非参数唯一识别；
> 2. $p(y\mid\mathrm{do}(x))$ 可经由有限步应用定理 15.8 中的 $do$-演算三条规则与标准概率恒等式化简为纯观测泛函；
> 3. 递归分解 $c$-分量的 **ID 算法**在输入 $(y, x, P, G)$ 时不触发失败条件并输出显式识别公式；
> 4. 图 $G$ 中不存在针对查询 $(X, Y)$ 的任何树篱障碍 $(F, F')$。

**证明要点.** 核心归约依赖于半 Markovian 分布的**$c$-因子分解**（Tian–Pearl factorization）：定义每个子集 $S\subseteq V$ 对应的因果因子 $Q[S](v) \coloneqq p\bigl(v_S \mid \mathrm{do}(v_{V\setminus S})\bigr)$，则全图观测分布分解为各 $c$-分量因子之积 $p(v) = \prod_{S\in\mathcal{C}(G)} Q[S](v)$，且若 $S$ 为单个 $c$-分量，则对拓扑序末节点 $v_k$ 可直接边际化消去（$Q[S\setminus\{v_k\}] = \sum_{v_k} Q[S]$），而对任意祖先子集 $A$，按 $A$ 的边际分布及其内部拓扑序计算，其各 $c$-分量因子均满足 $Q[S_i] = \prod_{v_j\in S_i} p(v_j\mid v_{<j})$。ID 算法将目标 $p(y\mid\mathrm{do}(x))$ 转化为 $\sum_{v\setminus(x\cup y)} \prod_{S\in\mathcal{C}(G_{V\setminus X})} Q[S]$，在每层递归中缩减非祖先节点并将各 $c$-分量 $S$ 沿含它的上层 $c$-分量 $S'$ 逐步剥离；每一步合法化简都严格对应 $do$-演算三条规则的显式推导，从而证明 $(3)\Rightarrow(2)\Rightarrow(1)$。反之，当递归停滞于 $S\subsetneq S'$ 且无法继续化简时，恰可在停滞分量内部抽取出树篱 $(F, F')$；在任意树篱上，利用 $F'$ 与 $F\setminus F'$ 之间双向隐边诱导的二元奇偶检验（XOR）噪声耦合，可显式构造两个具有完全相同观测分布 $p(v)$ 却拥有不同 $p(y\mid\mathrm{do}(x))$ 的 SCM 反例，证得 $(1)\Rightarrow(4)\Rightarrow(3)$。 $\blacksquare$

#### 例 15.11（反例：弓形图不可识别与辛普森悖论的因果本质）

(1) **最简树篱——弓形图（Bow Graph）不可识别反例**：考虑含一条有向边 $X\to Y$ 与一条双向隐边 $X\leftrightarrow Y$（即 $X\leftarrow U\to Y$）的二元图，取 $F=\{X,Y\}, F'=\{Y\}$ 即构成树篱。构造两个二元 SCM（均取 $U\sim\mathrm{Bernoulli}(1/2)$，观测变量 $X,Y\in\{0,1\}$）：

- 模型 $\mathcal{M}_1$：$X = U$，$Y = U$（$X$ 对 $Y$ 无任何真实因果效应）；
- 模型 $\mathcal{M}_2$：$X = U$，$Y = X$（$X$ 对 $Y$ 具有完全决定性因果效应）。

两模型生成完全一致的观测联合分布 ${\mathbb{P}}(X=0,Y=0)={\mathbb{P}}(X=1,Y=1)=1/2$（略微添加相同独立翻转噪声即可满足严格正性），然而干预分布截然不同：在 $\mathcal{M}_1$ 中 ${\mathbb{P}}(Y=1\mid\mathrm{do}(X=1)) = 1/2$，而在 $\mathcal{M}_2$ 中 ${\mathbb{P}}(Y=1\mid\mathrm{do}(X=1)) = 1$。这从根本上说明弓形图上不存在仅凭观测分布即可识别的因果效应公式。

(2) **辛普森悖论（Simpson's Paradox）的因果本质**：在三元列联表 $(Z, A, Y)$ 中，完全可能出现两个分层内的条件均值差 $\mathbb{E}[Y\mid A=1, Z=z] - \mathbb{E}[Y\mid A=0, Z=z]$（$z\in\{0,1\}$）均为正，而边际均值差 $\mathbb{E}[Y\mid A=1] - \mathbb{E}[Y\mid A=0]$ 严格为负。纯概率论无法决定究竟应当采信分层效应还是总体效应，因为答案完全由因果图决定：若 $Z$ 是**混杂因子**（$Z\to A, Z\to Y$），则 $Z$ 满足后门准则，真实 ATE 等于加权分层平均 $\sum_z \bigl(\mathbb{E}[Y\mid A=1,Z=z]-\mathbb{E}[Y\mid A=0,Z=z]\bigr){\mathbb{P}}(Z=z)$；若 $Z$ 是**中介变量**（$A\to Z\to Y$，另有 $A\to Y$），则不存在后门路径，真实总因果效应恰为未调整的边际差 $\mathbb{E}[Y\mid A=1] - \mathbb{E}[Y\mid A=0]$（具体数值构造见习题 15.1）。

干预分布回答“如果全体施加 $X=x$ 会怎样”，但仍处于**因果梯**（Ladder of Causation）的第二层级。要回答个体层面的回溯性“假若当初”问题，必须进入第三层级——反事实推断；同时，在无法确信无未观测混杂的观测研究中，须通过灵敏度分析定量刻画结论对隐藏偏倚的稳健边界。

> [!NOTE] 定义 15.12（三阶因果梯、反事实三步法与 Rosenbaum 灵敏度分析）
> 1. **三阶因果梯**：按信息层级严格递增：(a) **关联**（第一阶），查询观测分布 $P(y\mid x)$；(b) **干预**（第二阶），查询手术图分布 $P(y\mid\mathrm{do}(x))$；(c) **反事实**（第三阶），在已观测事实 $E = \{X=x', Y=y'\}$ 下查询另一假设干预下的结果 $P(Y_x = y \mid X=x', Y=y')$。
> 2. **反事实三步算法（溯因—干预—预测）**：给定完整 SCM $\mathcal{M}=(U,V,F,P(U))$ 与观测证据 $E$，反事实分布 $P(Y_x = y\mid E)$ 由三步唯一确定：
>
> - **溯因**（Abduction）：利用贝叶斯公式将外生先验 $P(U)$ 更新为后验分布 $P(U\mid E)$；
> - **干预**（Action）：将结构方程中 $X$ 的方程替换为 $X\coloneqq x$，得修改模型 $\mathcal{M}_x$；
> - **预测**（Prediction）：在后验 $P(U\mid E)$ 下沿 $\mathcal{M}_x$ 前向求值，输出 $Y$ 的分布。
>
>   典型反事实指标包括**必要概率** $\mathrm{PN} \coloneqq {\mathbb{P}}(Y_0 = 0\mid X=1, Y=1)$（“若当初未处理，结果是否不会发生”）与**充分概率** $\mathrm{PS} \coloneqq {\mathbb{P}}(Y_1 = 1\mid X=0, Y=0)$；即使给定全部干预分布，一般 SCM 的反事实概率也仅能由 Fréchet 不等式定出部分识别区间，除非额外假定单调性（如 $Y_1 \ge Y_0$ 时 $\mathrm{PN} = \frac{{\mathbb{P}}(Y=1)-{\mathbb{P}}(Y_0=1)}{{\mathbb{P}}(X=1, Y=1)}$ 精确可识别）。
> 3. **Rosenbaum 灵敏度分析**：针对配对观测研究（协变量相同 $X_i=X_j=x$ 但可能存在未观测混杂 $U_i\neq U_j$），引入灵敏度参数 $\Gamma \ge 1$，限制同一协变量层内任意两个体处理胜算比的最大偏离：
>
> $$
> \frac{1}{\Gamma}
>     \le \frac{e(x, u) / \bigl(1 - e(x, u)\bigr)}{e(x, u') / \bigl(1 - e(x, u')\bigr)}
>     \le \Gamma. \tag{15.14}
> $$
>
>   在配对独立且每对恰有一人接受处理的条件下，给定对内个体特征与潜在结果，指定一人接受处理的概率介于 $1/(1+\Gamma)$ 与 $\Gamma/(1+\Gamma)$ 之间。在无个体处理效应的原假设下，Wilcoxon 符号秩统计量因而夹在两个独立 Bernoulli 变量加权和的分布之间，权重为绝对差的秩，成功概率分别取上述两个端点。由此可计算最坏情形的单侧 $p$ 值上界，并报告使统计显著性消失的临界值 $\Gamma^*$。

> [!WARNING] “控制尽可能多的协变量”并非良策：碰撞偏倚、M-偏倚与工具变量偏倚放大
> 实践中常误以为将所有可用预处理或事后变量全部纳入回归方程即可消除混杂，这一直觉在因果图论下存在三类严重陷阱：
>
> 1. **碰撞节点陷阱（Berkson 悖论 / 选择偏倚）**：若两个本相互独立的因素 $X, Y$ 共同导致事件 $C$（$X\to C\leftarrow Y$，例如严重疾病与无关基础病均提高住院概率 $C$），在住院样本（$C=1$）内条件化可能诱发虚假负相关，具体方向取决于选择机制；同理，若控制处理与结果的共同后代，将在原本无混杂的试验中人为制造选择偏倚。
> 2. **预处理 M-偏倚（M-bias）**：即便 $B$ 严格早于处理 $X$ 观测，若图结构为 $X\leftarrow U_1\to B\leftarrow U_2\to Y$（$U_1, U_2$ 未观测），则空集 $\varnothing$ 已满足后门准则，强行控制预处理碰撞节点 $B$ 反而打开了原本阻断的非因果路径，引入净偏倚。
> 3. **工具变量偏倚放大**：在线性加性模型中，若存在未观测混杂 $U\to X, U\to Y$，此时若把只影响处理 $X$ 的纯工具变量 $Z$（$Z\to X$）当作协变量放入回归调整，给定 $Z$ 后 $X$ 的外生变异被剥离，剩余变异中来自 $U$ 的比重上升，可能导致条件估计的渐近偏倚比不控制 $Z$ 时反而更大。
>
> 因此调整集的选择必须以因果图 $d$-分离与后门准则为依据，而非仅凭预测相关性筛选变量。

## 15.3 半参数有效界、双重去偏机器学习与不变因果预测

当协变量 $X$ 维度较高或函数关系高度非线性时，须借助现代机器学习方法（如正则化回归、核方法或树集成）非参数估计干扰函数 $(\mu_0,\mu_1,e)$。经典参数理论（第 5 章）给出的 Cramér–Rao 下界不再直接适用，而朴素将机器学习预测代入插件（plug-in）估计量又会因为正则化偏差与过拟合导致估计量收敛慢于 $n^{-1/2}$ 甚至渐近有偏。本节先建立非参数 ATE 泛函的半参数效率极限与去偏机器学习（DML）理论，再转向不依赖固定图假设的多环境不变因果预测（ICP）。

### 15.3.1 有效影响函数与半参数 Cramér–Rao 方差下界

设观测数据 $W=(X,A,Y)\sim P$ 属于非参数分布族 $\mathcal{P}$，目标为实值泛函 $\tau:\mathcal{P}\to{\mathbb{R}}$。考虑通过真分布 $P$ 的任意一维正则参数子模型 $\{P_t\}_{|t|<\varepsilon}$，其密度满足 $p_t(w) = p(w)\bigl(1 + t\,s(w)\bigr) + o(t)$，其中得分函数 $s\in L^2_0(P) \coloneqq \{h\in L^2(P):\mathbb{E}_P[h(W)]=0\}$ 的闭线性包构成该处的**切空间**（tangent space）。若存在唯一属于切空间的零均值函数 $\phi_{\mathrm{eff}}(\cdot; P)\in L^2_0(P)$，使对一切正则参数子模型均有路径导数表示

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\tau(P_t)\right|_{t=0}
  = \mathbb{E}_P\bigl[\phi_{\mathrm{eff}}(W; P)\, s(W)\bigr], \tag{15.15}
$$

则称 $\phi_{\mathrm{eff}}(W; P)$ 为泛函 $\tau$ 在 $P$ 处的**有效影响函数**（efficient influence function, EIF）。由第 5 章参数 Cramér–Rao 下界应用于一切一维子模型并取上确界（Cauchy–Schwarz 在 $s\propto\phi_{\mathrm{eff}}$ 处取等），任何正则渐近线性（RAL）估计量的渐近方差均不小于**半参数有效方差界** $V_{\mathrm{eff}} \coloneqq \operatorname{Var}_P\bigl(\phi_{\mathrm{eff}}(W; P)\bigr)$。

> [!IMPORTANT] 定理 15.13（ATE 的有效影响函数与半参数方差下界）
> 在定义 15.1 成立且 $\mathbb{E}[Y^2]<\infty$ 的非参数模型中，平均处理效应泛函 $\tau(P) = \mathbb{E}_P[\mu_1(X) - \mu_0(X)]$ 是路径可微的，其有效影响函数恰为中心化 AIPW 得分：
>
> $$
> \begin{aligned}
>   \phi_{\mathrm{eff}}(W; P)
>   &= \mu_1(X) - \mu_0(X) - \tau(P) \\
>   &\quad + \frac{A\bigl(Y - \mu_1(X)\bigr)}{e(X)}
>     - \frac{(1-A)\bigl(Y - \mu_0(X)\bigr)}{1 - e(X)}.
> \end{aligned} \tag{15.16}
> $$
>
> 记条件残差方差 $\sigma_a^2(x) \coloneqq \operatorname{Var}(Y\mid A=a, X=x)$（$a\in\{0,1\}$），则非参数 ATE 估计的半参数 Cramér–Rao 方差下界为
>
> $$
> V_{\mathrm{eff}}
>   = \mathbb{E}\!\left[\bigl(\mu_1(X)-\mu_0(X)-\tau\bigr)^2 + \frac{\sigma_1^2(X)}{e(X)} + \frac{\sigma_0^2(X)}{1 - e(X)}\right]. \tag{15.17}
> $$

**证明.** 由线性性只需推导 $\theta_1(P) \coloneqq \mathbb{E}_P[\mu_1(X)]$ 的有效影响函数（$\theta_0(P)=\mathbb{E}_P[\mu_0(X)]$ 完全对称）。先考虑有界得分生成的正则路径 $p_t(w) = p(w)(1+t s(w))$（此类得分在 $L^2_0(P)$ 中稠密；得分分解为 $s(x,a,y) = s(x) + s(a\mid x) + s(y\mid a,x)$，三者分别满足 $\mathbb{E}[s(X)]=0$、$\mathbb{E}[s(A\mid X)\mid X]=0$ 与 $\mathbb{E}[s(Y\mid A,X)\mid A,X]=0$），对 $\theta_1(P_t) = \int \mu_{1,t}(x) p_t(x)\,\mathrm{d} x$ 在 $t=0$ 处应用乘积求导法则：

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\theta_1(P_t)\right|_{t=0}
  = \mathbb{E}\bigl[\mu_1(X)\,s(X)\bigr] + \mathbb{E}\!\left[\left.\frac{\mathrm{d}}{\mathrm{d} t}\mu_{1,t}(X)\right|_{t=0}\right].
$$

对第一项，因 $\mathbb{E}[(\mu_1(X)-\theta_1)(s(A\mid X)+s(Y\mid A,X))]=0$ 且 $\mathbb{E}[\theta_1 s(X)]=0$，有 $\mathbb{E}[\mu_1(X)s(X)] = \mathbb{E}\bigl[(\mu_1(X)-\theta_1) s(W)\bigr]$。对第二项，因 $\mu_{1,t}(x) = \int y\, p_t(y\mid A=1, x)\,\mathrm{d} y$，求导得

$$
\left.\frac{\mathrm{d}}{\mathrm{d} t}\mu_{1,t}(x)\right|_{t=0}
  = \mathbb{E}\bigl[Y\, s(Y\mid A=1, X)\mid A=1, X=x\bigr]
  = \mathbb{E}\bigl[(Y - \mu_1(X))\, s(Y\mid A, X)\mid A=1, X=x\bigr],
$$

其中用到 $\mathbb{E}[s(Y\mid A,X)\mid A=1,X]=0$。利用指示变量与倾向得分重写该条件期望：

$$
\mathbb{E}\!\left[\left.\frac{\mathrm{d}}{\mathrm{d} t}\mu_{1,t}(X)\right|_{t=0}\right]
  = \mathbb{E}\!\left[\frac{A\bigl(Y - \mu_1(X)\bigr)}{e(X)}\, s(Y\mid A, X)\right]
  = \mathbb{E}\!\left[\frac{A\bigl(Y - \mu_1(X)\bigr)}{e(X)}\, s(W)\right],
$$

最后一步利用 $\mathbb{E}\bigl[\frac{A(Y-\mu_1(X))}{e(X)}\bigl(s(X)+s(A\mid X)\bigr)\bigr] = 0$（对 $Y$ 先取给定 $(A,X)$ 的条件期望即消去）。合并两项得 $\theta_1$ 的 EIF 为 $\mu_1(X)-\theta_1 + \frac{A(Y-\mu_1(X))}{e(X)}$；减去 $\theta_0$ 对应项即证 (15.16)。计算 $\operatorname{Var}(\phi_{\mathrm{eff}}(W;P))$ 时，注意到三项 $\mu_1(X)-\mu_0(X)-\tau$、$\frac{A(Y-\mu_1(X))}{e(X)}$ 与 $-\frac{(1-A)(Y-\mu_0(X))}{1-e(X)}$ 两两正交（因 $A(1-A)=0$ 且残差条件均值为零），逐项取平方期望立得 (15.17)。 $\blacksquare$

### 15.3.2 Neyman 正交性与交叉拟合双重去偏机器学习（DML）

有效影响函数不仅给出方差下界，而且自动具备**Neyman 正交性**：对干扰函数的一阶扰动不敏感。结合 $K$-折**交叉拟合**（cross-fitting），即可在使用高维或非线性黑箱学习器估计干扰函数时在适当速率条件下控制正则化偏差并避开 Donsker 限制。

> [!IMPORTANT] 定理 15.14（Neyman 正交性与交叉拟合 DML 渐近效率）
> 设目标参数 $\tau_0\in{\mathbb{R}}$ 由零均值矩方程 $\mathbb{E}[\psi(W; \tau_0, \eta_0)] = 0$ 唯一刻画，其中 $\eta_0$ 为高维或非参数干扰函数（如 ATE 的 $\eta_0 = (\mu_0,\mu_1,e)$，或部分线性模型 $Y = \tau_0 A + g_0(X) + \varepsilon$、$\mathbb{E}[\varepsilon\mid A,X]=0$ 中的 $\eta_0 = (\ell_0, m_0)$，记 $\ell_0(x)=\mathbb{E}[Y\mid X=x]$、$m_0(x)=\mathbb{E}[A\mid X=x]$）。
>
> 1. **Neyman 正交性**：称得分 $\psi$ 在真值 $\eta_0$ 处沿扰动集 $\mathcal{T}$ 满足 Neyman 正交性，若 Gateaux 方向导数恒为零：
>
> $$
> \left.\partial_r\,\mathbb{E}\bigl[\psi\bigl(W;\,\tau_0,\,\eta_0 + r(\eta - \eta_0)\bigr)\bigr]\right|_{r=0} = 0,
>     \qquad \forall\,\eta\in\mathcal{T}. \tag{15.18}
> $$
>
>   中心化 AIPW 得分 $\psi(W;\tau,(\mu,e)) \coloneqq \psi_{\mathrm{AIPW}}(W;\mu,e) - \tau$ 与部分线性模型的 Robinson 消去得分
>
> $$
> \psi_{\mathrm{PLR}}\bigl(W;\tau,(\ell,m)\bigr)
>     \coloneqq \bigl(Y - \ell(X) - \tau(A - m(X))\bigr)\bigl(A - m(X)\bigr)
> $$
>
>   均满足 (15.18)。
> 2. **交叉拟合 DML 渐近正态与半参数有效**：对满足定理 15.13 条件的 ATE 问题，将 $n$ 个独立同分布样本随机均分为固定的 $K\ge 2$ 折 $I_1,\dots,I_K$，对每折 $k$ 仅利用折外样本 $I_k^c$ 拟合干扰估计 $\widehat\eta^{(-k)} = (\widehat\mu_0^{(-k)}, \widehat\mu_1^{(-k)}, \widehat e^{(-k)})$，定义交叉拟合 DML–AIPW 估计量
>
> $$
> \widehat\tau_{\mathrm{DML}}
>     \coloneqq \frac{1}{n}\sum_{k=1}^K \sum_{i\in I_k} \psi_{\mathrm{AIPW}}\bigl(W_i;\,\widehat\mu^{(-k)},\, \widehat e^{(-k)}\bigr). \tag{15.19}
> $$
>
>   设 $\widehat e^{(-k)}\in[\eta',1-\eta']$（$\eta'>0$），给定 $(A,X)$ 的结果残差条件二阶矩一致有界，且干扰估计满足一致收敛与**乘积速率条件**：
>
> $$
> \|\widehat\mu_a^{(-k)} - \mu_a\|_{L^2} \xrightarrow{{\mathbb{P}}} 0,\quad
>     \|\widehat e^{(-k)} - e\|_{L^2} \xrightarrow{{\mathbb{P}}} 0,\quad
>     \|\widehat\mu_a^{(-k)} - \mu_a\|_{L^2}\,\|\widehat e^{(-k)} - e\|_{L^2} = o_{{\mathbb{P}}}(n^{-1/2}) \tag{15.20}
> $$
>
>   （特别地，当两干扰估计各自仅达慢速率 $o_{{\mathbb{P}}}(n^{-1/4})$ 时自动满足）。则 $\widehat\tau_{\mathrm{DML}}$ 具有渐近线性展开并达到定理 15.13 的半参数有效方差界：
>
> $$
> \sqrt{n}\bigl(\widehat\tau_{\mathrm{DML}} - \tau_0\bigr)
>     = \frac{1}{\sqrt{n}}\sum_{i=1}^n \phi_{\mathrm{eff}}(W_i; P) + o_{{\mathbb{P}}}(1)
>     \xrightarrow{d} \mathcal{N}\bigl(0,\, V_{\mathrm{eff}}\bigr).
> $$

**证明.** (1) 将 $\widetilde\mu_a = \mu_a + r\Delta\mu_a$、$\widetilde e = e + r\Delta e$ 代入精确乘积恒等式 (15.6)，右端关于 $r$ 为 $O(r^2)$，故在 $r=0$ 处一阶导数严格为零（Robinson 得分的正交性验证留作习题 15.5）。

(2) 将 $\sqrt{n}(\widehat\tau_{\mathrm{DML}} - \tau_0)$ 按折分解为三项之和：

$$
\sqrt{n}\bigl(\widehat\tau_{\mathrm{DML}} - \tau_0\bigr)
  = \frac{1}{\sqrt{n}}\sum_{i=1}^n \phi_{\mathrm{eff}}(W_i; P)
    + \sum_{k=1}^K \bigl(R_{1,k} + R_{2,k}\bigr),
$$

其中经验过程余项与二阶偏差余项分别为（记 $\Delta_k(W) \coloneqq \psi_{\mathrm{AIPW}}(W;\widehat\mu^{(-k)},\widehat e^{(-k)}) - \psi_{\mathrm{AIPW}}(W;\mu,e)$）：

$$
\begin{aligned}
R_{1,k} &\coloneqq \frac{1}{\sqrt{n}}\sum_{i\in I_k}\Bigl(\Delta_k(W_i) - \mathbb{E}\bigl[\Delta_k(W)\mid I_k^c\bigr]\Bigr), \\
  R_{2,k} &\coloneqq \frac{|I_k|}{\sqrt{n}}\,\mathbb{E}\bigl[\Delta_k(W)\mid I_k^c\bigr].
\end{aligned}
$$

对于 $R_{1,k}$，由于 $\widehat\eta^{(-k)}$ 仅依赖折外样本 $I_k^c$，给定 $I_k^c$ 后 $I_k$ 上各加项条件独立、零均值，故条件方差为

$$
\operatorname{Var}(R_{1,k}\mid I_k^c)
  = \frac{|I_k|}{n}\,\operatorname{Var}\bigl(\Delta_k(W)\mid I_k^c\bigr)
  \le \frac{1}{K}\,\mathbb{E}\bigl[\Delta_k(W)^2\mid I_k^c\bigr].
$$

在正性界与残差二阶矩有界条件下，直接利用三角不等式可得 $\mathbb{E}[\Delta_k(W)^2\mid I_k^c] = O\bigl(\sum_{a=0}^1\|\widehat\mu_a^{(-k)}-\mu_a\|_{L^2}^2 + \|\widehat e^{(-k)}-e\|_{L^2}^2\bigr) = o_{{\mathbb{P}}}(1)$。由条件 Chebyshev 不等式立得 $R_{1,k} = o_{{\mathbb{P}}}(1)$，全程无需对机器学习函数类施加 Donsker 复杂度假设。

对于 $R_{2,k}$，在给定 $I_k^c$ 下直接应用定理 15.3 的乘积误差恒等式 (15.6) 及 Cauchy–Schwarz 不等式：

$$
|R_{2,k}|
  \le \frac{\sqrt{n}}{K\eta'}\,\|\widehat e^{(-k)} - e\|_{L^2}\sum_{a=0}^1 \|\widehat\mu_a^{(-k)} - \mu_a\|_{L^2}
  = o_{{\mathbb{P}}}(1),
$$

由乘积速率条件 (15.20) 直接推出。由于 $K$ 固定有限，$\sum_{k=1}^K(R_{1,k}+R_{2,k}) = o_{{\mathbb{P}}}(1)$，再由标准中心极限定理即证渐近正态性与半参数有效性。 $\blacksquare$

### 15.3.3 多环境干预下的不变因果预测（ICP）

前述方法均假定因果图或可忽略协变量集 $X$ 已知，进而估计给定处理的效应。相反，若观测到多个不同实验或环境 $e\in\mathcal{E}$ 下目标变量 $Y^e\in{\mathbb{R}}$ 与协变量向量 $X^e = (X_1^e,\dots,X_p^e)\in{\mathbb{R}}^p$ 的数据，却**事先不知因果图结构**，能否反向识别哪些变量是 $Y$ 的直接因果父节点？**不变因果预测**（Invariant Causal Prediction, ICP）的核心洞见是**因果机制自治性**（modularity / autonomy）：当不同环境源自对非目标变量的未知干预时，目标变量 $Y$ 给定其真实直接因果父集 $S^*=\mathrm{pa}(Y)$ 的条件机制在所有环境下保持严格不变，而包含子节点或遗漏父节点的预测模型可能在环境切换时发生漂移。

> [!IMPORTANT] 命题 15.15（不变因果预测假设与线性 SEM 模块化）
> 设 $\mathcal{E}$ 为有限环境指标集，每个环境 $e\in\mathcal{E}$ 上随机向量 $(X^e, Y^e)\in{\mathbb{R}}^p\times{\mathbb{R}}$ 具有依赖环境的联合分布。对任意候选子集 $S\subseteq\{1,\dots,p\}$，定义线性**不变性原假设**（截距已并入常量特征，或显式保留常数项 $\mu$）：
>
> $$
> H_{0,S}(\mathcal{E}):\;\exists\,\gamma\in{\mathbb{R}}^p,\;\mathrm{supp}(\gamma)\subseteq S,\;\exists\,F_\varepsilon,\;
>   \forall\,e\in\mathcal{E}:\;
>   Y^e = X^e\gamma + \varepsilon^e,\; \varepsilon^e\sim F_\varepsilon,\; \varepsilon^e\perp X_S^e. \tag{15.21}
> $$
>
> （在一般非线性模型中，相应不变性假设写为条件分布跨环境恒等：$P^e(Y^e\mid X_S^e) \equiv P(Y\mid X_S)$。）
>
> 1. **线性 SEM 模块化**：设各环境数据由无环线性 SEM 生成，$Y^e = \sum_{j\in\mathrm{pa}(Y)}\gamma^*_j X_j^e + \varepsilon_Y^e$，且噪声 $\varepsilon_Y^e$ 在一切 $e\in\mathcal{E}$ 上同分布并独立于 $Y$ 全部祖先的噪声。若每个环境 $e\in\mathcal{E}$ 仅由对非目标变量 $\{X_1,\dots,X_p\}$ 施加的任意硬干预（$\mathrm{do}$-干预）或软干预（噪声平移、缩放或结构系数变动）产生，且**不对 $Y$ 本身直接干预**，则真实因果父节点集 $S^* \coloneqq \mathrm{pa}(Y)$ 必满足 $H_{0,S^*}(\mathcal{E})$。
> 2. **可识别因果父集交集**：定义环境族 $\mathcal{E}$ 下的**可识别因果预测子集**为全部满足不变性的子集之交：
>
> $$
> S(\mathcal{E}) \coloneqq \bigcap_{S:\,H_{0,S}(\mathcal{E})\text{ 成立}} S. \tag{15.22}
> $$
>
>   只要存在某真实不变集 $S^*$ 满足 $H_{0,S^*}(\mathcal{E})$，必恒有 $S(\mathcal{E})\subseteq S^*$；且 $S(\mathcal{E})$ 关于环境族单调递增：$\mathcal{E}_1\subseteq\mathcal{E}_2 \implies S(\mathcal{E}_1)\subseteq S(\mathcal{E}_2)$。特别地，若仅含单个观测环境（$|\mathcal{E}|=1$），空集 $S=\varnothing$ 亦满足不变性，故 $S(\mathcal{E})=\varnothing$（保守而不作虚假因果宣称）。

**证明.** (1) 因所有干预均不作用于 $Y$ 的结构方程且图无环，$Y$ 的父节点 $X_{\mathrm{pa}(Y)}^e$ 仅是 $Y$ 祖先外生噪声的函数，故在所有环境 $e\in\mathcal{E}$ 中恒有 $\varepsilon_Y^e\perp X_{\mathrm{pa}(Y)}^e$ 且 $\varepsilon_Y^e\sim F_{\varepsilon_Y}$ 分布不变，从而 $\gamma^*$ 与 $S^*=\mathrm{pa}(Y)$ 满足 (15.21)。
(2) 因 $S^*$ 属于式 (15.22) 的求交指标族，交集自动包含于 $S^*$；若 $\mathcal{E}_1\subseteq\mathcal{E}_2$，则满足 $H_{0,S}(\mathcal{E}_2)$ 的子集必满足 $H_{0,S}(\mathcal{E}_1)$，更少集合求交结果更大，即 $S(\mathcal{E}_1)\subseteq S(\mathcal{E}_2)$。 $\blacksquare$

基于式 (15.22) 的交集构造，即便同时遍历全部 $2^p$ 个子集检验 $H_{0,S}(\mathcal{E})$，ICP 亦无需任何多重检验校正即可享有严格的有限样本错误发现控制。

> [!IMPORTANT] 定理 15.16（ICP 有限样本置信覆盖、完全可识别性与隐混杂推广）
> 假定存在 $(S^*, \gamma^*)$ 满足不变性假设 (15.21)。对每个子集 $S\subseteq\{1,\dots,p\}$ 构造显著性水平为 $\alpha\in(0,1)$ 的有效假设检验（即当 $H_{0,S}(\mathcal{E})$ 为真时拒绝概率不超过 $\alpha$），定义经验交集估计量与系数置信区域：
>
> $$
> \widehat S(\mathcal{E})
>   \coloneqq \bigcap_{S:\,H_{0,S}(\mathcal{E})\text{ 未被拒绝}} S,
>   \qquad
>   \widehat\Gamma(\mathcal{E})
>   \coloneqq \bigcup_{S:\,H_{0,S}(\mathcal{E})\text{ 未被拒绝}} \widehat C(S), \tag{15.23}
> $$
>
> 其中当所有子集均被拒绝时约定 $\widehat S(\mathcal{E})=\varnothing$，$\widehat C(S)\subseteq\{\gamma:\mathrm{supp}(\gamma)\subseteq S\}$ 为合并样本下针对 $\gamma$ 的 $1-\alpha$ 有效置信集。则：
>
> 1. **有限样本覆盖保证**：无需对 $2^p$ 个子集作任何多重检验校正，恒成立
>
> $$
> {\mathbb{P}}\bigl(\widehat S(\mathcal{E}) \subseteq S^*\bigr) \ge 1 - \alpha,
>     \qquad
>     {\mathbb{P}}\bigl(\gamma^* \in \widehat\Gamma(\mathcal{E})\bigr) \ge 1 - 2\alpha.
> $$
> 2. **线性高斯 SEM 完全可识别性**：设 $e=1$ 为各节点噪声相互独立、中心且方差严格为正的无环线性高斯 SEM，$Y=X_1$，其余变量为 $X_2,\dots,X_{p+1}$。设干预参数与原有噪声独立。只要干预环境满足下述三类充分条件之一，即实现总体完全识别 $S(\mathcal{E}) = \mathrm{pa}(Y)$：
>
> - 对每个非目标节点 $j\in\{2,\dots,p+1\}$ 至少存在一个单节点硬干预环境 $\mathrm{do}(X_j = a_j^e)$，且 $a_j^e \neq \mathbb{E}[X_j^1]$；
> - 对每个非目标节点至少存在一个单节点软噪声干预（方差缩放因子 $A_j^e$ 满足 $1\neq\mathbb{E}[(A_j^e)^2]<\infty$，或加性平移 $C_j^e$ 满足 $\mathbb{E}[C_j^e]\neq 0$ 或 $0<\operatorname{Var}(C_j^e)<\infty$）；
> - 两环境同时噪声干预（$|\mathcal{E}|=2$，对所有非目标节点噪声同时施加独立抽自连续分布的随机尺度缩放或平移，抽出后在环境内固定，此时以概率 $1$ 实现完全识别）。
> 3. **隐混杂推广与分布外泛化稳健性**：当存在未观测混杂 $H$ 与反馈结构 $Y^e = X^e\gamma^* + g(H^e,\varepsilon^e)$（$H^e,\varepsilon^e$ 联合分布跨环境不变，且环境指标独立于 $(H,\varepsilon)$）时，将 (15.21) 放宽为“残差 $Y^e - X^e\gamma$ 的边际分布跨环境不变”（$H_{0,S,\mathrm{hidden}}(\mathcal{E})$），其交集估计量依然精确保持 ${\mathbb{P}}(\widehat S(\mathcal{E})\subseteq S^*)\ge 1-\alpha$。此外，若 $\mathbb{E}[g(H,\varepsilon)^2]<\infty$，在包含所有联合硬干预 $\mathrm{do}(X=x)$（$x\in{\mathbb{R}}^p$）的环境族 $\mathcal{E}_{\mathrm{all}}$ 上，真因果系数 $\gamma^*$ 唯一达到**分布外极小极大最优风险**：
>
> $$
> \gamma^* = \operatorname*{arg\,min}_{\beta\in{\mathbb{R}}^p}\;\sup_{e\in\mathcal{E}_{\mathrm{all}}}\,\mathbb{E}_e\bigl[(Y^e - X^e\beta)^2\bigr].
> $$

**证明.** (1) 因为 $H_{0,S^*}(\mathcal{E})$ 为真，事件 $\{H_{0,S^*}(\mathcal{E})\text{ 未被拒绝}\}$ 发生时，$S^*$ 必位于式 (15.23) 的交集集合族之中，从而自动蕴含 $\widehat S(\mathcal{E}) \subseteq S^*$。因此

$$
{\mathbb{P}}\bigl(\widehat S(\mathcal{E})\subseteq S^*\bigr)
  \ge {\mathbb{P}}\bigl(H_{0,S^*}(\mathcal{E})\text{ 未被拒绝}\bigr)
  \ge 1 - \alpha.
$$

同理，由并界得 ${\mathbb{P}}(\gamma^*\notin\widehat\Gamma(\mathcal{E})) \le {\mathbb{P}}(H_{0,S^*}(\mathcal{E})\text{ 被拒绝}) + {\mathbb{P}}(\gamma^*\notin\widehat C(S^*)) \le \alpha + \alpha = 2\alpha$。

(2) 将观测系统写为 $V=BV+\varepsilon$，其中 $V=(Y,X_2,\dots,X_{p+1})^T$，截距另计。若 $S$ 满足不变性，观测环境的回归系数由正定协方差唯一确定。写其残差的随机部分为 $a^T V=b^T\varepsilon$，其中 $a_1=1$，$a_j=-\gamma_j$（$j>1$），$b^T=a^T(I-B)^{-1}$。单节点硬干预使残差均值改变 $b_j(a_j^e-\mathbb{E} X_j^1)$，故 $b_j=0$。单节点噪声平移或缩放分别使残差均值或方差改变，除非 $b_j=0$。同时干预时，若有某个 $j>1$ 使 $b_j\ne0$，保持均值和方差不变便要求独立连续参数满足非平凡多项式等式，概率为零。候选集有限，故几乎必然所有通过总体不变性条件的残差均满足 $b_j=0$（$j>1$）。由 $a^T=b^T(I-B)$ 得 $b_1=1$，回归系数恰等于目标结构方程的系数，故所有不变集都包含真实父集。

(3) 隐混杂覆盖证明与 (1) 相同，只需注意到 $Y^e - X^e\gamma^* = g(H^e,\varepsilon^e)$ 的边际分布跨环境不变，故 $H_{0,S^*,\mathrm{hidden}}(\mathcal{E})$ 为真。对于分布外极小极大性，对任意 $\beta\neq\gamma^*$，记非零差向量 $\delta = \gamma^*-\beta$。取联合干预 $\mathrm{do}(X=t\delta)$，相应风险 $\mathbb{E}[(g(H,\varepsilon)+t\|\delta\|^2)^2]$ 随 $t\to\infty$ 发散。取 $\beta=\gamma^*$ 时风险在所有环境中均为有限常数 $\mathbb{E}[g(H,\varepsilon)^2]$。 $\blacksquare$

#### 例 15.17（反例：非一般性路径抵消破坏 ICP 完全可识别性）

定理 15.16(2) 中的条件 $a_j^e\neq \mathbb{E}[X_j^1]$ 不可随意删去。考察三个环境下的线性 SEM（$e=1$ 观测，$e=2$ 施加 $\mathrm{do}(X_2=0)$，$e=3$ 施加 $\mathrm{do}(X_3=0)$），其中外生噪声 $\varepsilon_2,\varepsilon_3$ 独立同分布且零均值：

$$
\begin{aligned}
  e=1:&\quad X_2^1 = \varepsilon_2,\quad X_3^1 = -X_2^1 + \varepsilon_3,\quad Y^1 = X_2^1 + X_3^1 + \varepsilon_Y, \\
  e=2:&\quad X_2^2 = 0,\quad X_3^2 = -X_2^2 + \varepsilon_3,\quad Y^2 = X_2^2 + X_3^2 + \varepsilon_Y, \\
  e=3:&\quad X_2^3 = \varepsilon_2,\quad X_3^3 = 0,\quad Y^3 = X_2^3 + X_3^3 + \varepsilon_Y.
\end{aligned}
$$

代入计算立得 $Y^1 = \varepsilon_3 + \varepsilon_Y$，$Y^2 = \varepsilon_3 + \varepsilon_Y$，$Y^3 = \varepsilon_2 + \varepsilon_Y \stackrel{d}{=} \varepsilon_3 + \varepsilon_Y$。由于 $e=1$ 中路径 $X_2\to Y$ 与 $X_2\to X_3\to Y$ 精确抵消（违背忠实性）且干预值恰好等于观测均值 $0$，空集 $S=\varnothing$ 在全部三个环境下均满足 $H_{0,\varnothing}(\mathcal{E})$，导致 $S(\mathcal{E})=\varnothing \subsetneq \{2,3\}$。然而只要 $\widehat S(\mathcal{E})=\varnothing\subseteq S^*$，定理 15.16(1) 的覆盖保证依然成立——ICP 在信息不足时选择保守弃权而非错判伪因果。

## 15.4 数值实验：AIPW/DML 双重稳健对照与 DAG 碰撞陷阱

本节以纯 Python（NumPy 与 SciPy，固定随机种子）完成两项自包含因果推断实验：

1. **强混杂非线性数据上的 ATE 估计对照**：在协变量 $X\in[-1.5,1.5]^2$ 上构造同时含二次项 $x_0^2$ 与交互项 $x_0 x_1$ 的非线性倾向得分与条件结果（真实 ATE 为 $\tau=2.0$），系统对比朴素均值差（Naive）、线性误设结果回归（ORbad）、线性误设 IPW（IPWbad）、正确基函数 OR/IPW、仅单项模型正确的交叉拟合 AIPW（验证双重稳健性），以及 5 折交叉拟合 DML–AIPW，并在样本量 $n\in\{400, 1600\}$ 上通过 200 次蒙特卡洛重复检验 $n^{-1/2}$ 均方根误差收敛阶；
2. **DAG $d$-分离算法、最小后门集枚举与 Berkson 碰撞陷阱**：实现基于双向可达性（Bayes-Ball）的精确 $d$-分离判定与最小后门调整集枚举器，在同时包含混杂链 $Z\to V\to Y$、预处理 M-偏倚碰撞节点 $B$（$X\leftarrow U_1\to B\leftarrow U_2\to Y$）、中介 $M$ 与共同后果碰撞节点 $C$ 的 9 节点图上自动识别全部最小后门集，并模拟独立双因经碰撞节点 $C$ 条件化引发的 Berkson 虚假负相关。

### AIPW/DML 双重稳健对照、$d$-分离后门枚举与 Berkson 碰撞陷阱

```python
import numpy as np
from scipy.optimize import minimize
from itertools import combinations

rng = np.random.default_rng(1501)

# 1. 非线性强混杂 ATE 对照: Naive / OR / IPW / AIPW / DML
def expit(z):
    return 1.0 / (1.0 + np.exp(-np.clip(z, -20.0, 20.0)))

def fit_logit(Phi, a):
    l2 = 0.1 / len(a)
    d = Phi.shape[1]
    def obj(w):
        z = Phi @ w
        loss = np.mean(np.logaddexp(0.0, z) - a * z)
        return loss + 0.5 * l2 * np.dot(w[1:], w[1:])
    def grad(w):
        p = expit(Phi @ w)
        g = (Phi.T @ (p - a)) / len(a)
        g[1:] += l2 * w[1:]
        return g
    return minimize(obj, np.zeros(d), jac=grad, method="BFGS").x

def fit_ridge(Phi, y, l2=1e-3):
    pen = l2 * np.eye(Phi.shape[1])
    pen[0, 0] = 0.0
    return np.linalg.solve(Phi.T @ Phi + pen, Phi.T @ y)

def b_lin(X):
    return np.column_stack([np.ones(len(X)), X])

def b_poly(X):
    x0, x1 = X[:, 0], X[:, 1]
    return np.column_stack([
        np.ones(len(X)), x0, x1, x0 ** 2, x1 ** 2,
        x0 * x1, np.sin(x0),
    ])

def gen_dgp(n, rng_loc):
    X = rng_loc.uniform(-1.5, 1.5, size=(n, 2))
    x0, x1 = X[:, 0], X[:, 1]
    e_tr = expit(
        0.45 * x0 - 0.4 * x1
        + 0.75 * (x0 ** 2 - 0.75) - 0.6 * x0 * x1
    )
    A = rng_loc.binomial(1, e_tr).astype(float)
    m0 = (
        1.0 + 0.8 * x0 + 1.8 * (x0 ** 2 - 0.75)
        - 1.5 * x0 * x1 + 0.6 * np.sin(x0)
    )
    Y = m0 + A * (2.0 + 0.6 * x0) + rng_loc.normal(0.0, 0.8, n)
    return X, A, Y

def dml_aipw(X, A, Y, fn_e, fn_m, K=5):
    n = len(Y)
    psi = np.empty(n)
    folds = np.arange(n) % K
    for k in range(K):
        tr, te = folds != k, folds == k
        we = fit_logit(fn_e(X[tr]), A[tr])
        eh = np.clip(expit(fn_e(X[te]) @ we), 0.01, 0.99)
        wm1 = fit_ridge(fn_m(X[tr & (A == 1)]), Y[tr & (A == 1)])
        wm0 = fit_ridge(fn_m(X[tr & (A == 0)]), Y[tr & (A == 0)])
        m1, m0 = fn_m(X[te]) @ wm1, fn_m(X[te]) @ wm0
        psi[te] = (
            m1 - m0 + A[te] * (Y[te] - m1) / eh
            - (1.0 - A[te]) * (Y[te] - m0) / (1.0 - eh)
        )
    return float(psi.mean()), float(psi.std(ddof=1) / np.sqrt(n))

X, A, Y = gen_dgp(4000, rng)
tau = 2.0
naive = float(Y[A == 1].mean() - Y[A == 0].mean())
or_bad = float(
    fit_ridge(np.column_stack([np.ones(len(X)), A, X]), Y)[1]
)
eb = np.clip(expit(b_lin(X) @ fit_logit(b_lin(X), A)), 0.01, 0.99)
ipw_bad = float(np.mean(A * Y / eb - (1.0 - A) * Y / (1.0 - eb)))
eo = np.clip(
    expit(b_poly(X) @ fit_logit(b_poly(X), A)), 0.01, 0.99
)
ipw_ok = float(np.mean(A * Y / eo - (1.0 - A) * Y / (1.0 - eo)))
wm1 = fit_ridge(b_poly(X[A == 1]), Y[A == 1])
wm0 = fit_ridge(b_poly(X[A == 0]), Y[A == 0])
or_ok = float(np.mean(b_poly(X) @ (wm1 - wm0)))
dr_e, se_e = dml_aipw(X, A, Y, b_poly, b_lin)
dr_m, se_m = dml_aipw(X, A, Y, b_lin, b_poly)
dml, se_d = dml_aipw(X, A, Y, b_poly, b_poly)

rmses = []
for n_mc in (400, 1600):
    errs = [
        dml_aipw(*gen_dgp(n_mc, rng), b_poly, b_poly)[0] - tau
        for _ in range(200)
    ]
    rmses.append(float(np.sqrt(np.mean(np.square(errs)))))
ratio = rmses[0] / rmses[1]

assert abs(naive - tau) > 0.8 and abs(or_bad - tau) > 0.6
assert abs(ipw_bad - tau) > 0.6 and abs(or_ok - tau) < 0.08
assert abs(dr_e - tau) < 0.10 and abs(dr_m - tau) < 0.08
assert abs(dml - tau) < 0.08 and 1.6 < ratio < 2.5
print(f"True={tau:.2f} Naive={naive:.3f} "
      f"ORbad={or_bad:.3f} IPWbad={ipw_bad:.3f}")
print(f"ORok={or_ok:.3f} IPWok={ipw_ok:.3f} "
      f"DML={dml:.3f}+-{se_d:.3f}")
print(f"AIPW(eok)={dr_e:.3f} "
      f"AIPW(mok)={dr_m:.3f}")
print(f"RMSE: n=400:{rmses[0]:.3f} n=1600:{rmses[1]:.3f} "
      f"ratio={ratio:.2f}")

# 2. DAG d-分离、最小后门集枚举与 Berkson 碰撞陷阱
obs_cov = ["Z", "V", "B", "M", "C"]
edges = [
    ("Z", "X"), ("Z", "V"), ("V", "Y"),
    ("U1", "X"), ("U1", "B"), ("U2", "B"), ("U2", "Y"),
    ("X", "M"), ("M", "Y"), ("X", "C"), ("Y", "C"),
]

def reach(seeds, adj):
    vis, st = set(seeds), list(seeds)
    while st:
        u = st.pop()
        for v in adj.get(u, []):
            if v not in vis:
                vis.add(v)
                st.append(v)
    return vis

def is_dsep(src, dst, cond, elist):
    pa, ch = {}, {}
    for u, v in elist:
        ch.setdefault(u, []).append(v)
        pa.setdefault(v, []).append(u)
    cond = set(cond)
    anc_c = reach(cond, pa)
    vis = {(src, "up"), (src, "down")}
    q = [(p, "up") for p in pa.get(src, [])]
    q += [(c, "down") for c in ch.get(src, [])]
    while q:
        u, d = q.pop()
        if (u, d) in vis:
            continue
        vis.add((u, d))
        if u == dst:
            return False
        if d == "up" and u not in cond:
            q += [(p, "up") for p in pa.get(u, [])]
            q += [(c, "down") for c in ch.get(u, [])]
        elif d == "down":
            if u not in cond:
                q += [(c, "down") for c in ch.get(u, [])]
            if u in anc_c:
                q += [(p, "up") for p in pa.get(u, [])]
    return True

def valid_bd(S, x, y, elist):
    ch = {}
    for u, v in elist:
        ch.setdefault(u, []).append(v)
    desc_x = reach([x], ch) - {x}
    if set(S) & desc_x:
        return False
    g_u = [(u, v) for u, v in elist if u != x]
    return is_dsep(x, y, S, g_u)

all_bd = [
    set(s) for r in range(len(obs_cov) + 1)
    for s in combinations(obs_cov, r)
    if valid_bd(s, "X", "Y", edges)
]
min_bd = [
    sorted(s) for s in all_bd
    if not any(t < s for t in all_bd)
]
assert min_bd == [["Z"], ["V"]]
assert not valid_bd(["Z", "B"], "X", "Y", edges)
assert not valid_bd(["Z", "M"], "X", "Y", edges)
assert not valid_bd(["Z", "C"], "X", "Y", edges)

# Berkson 碰撞陷阱: 独立双因 X 与 Y 经共同结果 C 条件化后负相关
xb = rng.normal(size=20000)
yb = rng.normal(size=20000)
cb = (xb + yb + rng.normal(0.0, 0.5, 20000)) > 1.2
r0 = float(np.corrcoef(xb, yb)[0, 1])
r1 = float(np.corrcoef(xb[cb], yb[cb])[0, 1])
assert abs(r0) < 0.03 and r1 < -0.35
print(f"Min backdoor: {min_bd} "
      f"Valid(Z,B)={valid_bd(['Z', 'B'], 'X', 'Y', edges)}")
print(f"Berkson corr: uncond={r0:.4f} cond(C=1)={r1:.4f}")
```

**实际运行输出与解读**：

```text
True=2.00 Naive=3.308 ORbad=2.953 IPWbad=3.038
ORok=2.057 IPWok=2.087 DML=2.051+-0.029
AIPW(eok)=2.067 AIPW(mok)=2.057
RMSE: n=400:0.103 n=1600:0.047 ratio=2.17
Min backdoor: [['Z'], ['V']] Valid(Z,B)=False
Berkson corr: uncond=0.0018 cond(C=1)=-0.5218
```

数值结果精确验证了本章核心命题：(1) 朴素均值差（$3.308$）、线性误设结果回归（$2.953$）与线性误设 IPW（$3.038$）均出现接近 $+1.0$ 的严重混杂偏倚，而仅有一项干扰模型正确时 AIPW 仍稳健贴近真值（$2.067$ 与 $2.057$），5 折交叉拟合 DML 进一步达到极低标准误（$0.029$），样本量翻四倍时 RMSE 近似减半（$0.103\to 0.047$），呼应定理 15.14 的 $\sqrt{n}$-渐近效率；(2) $d$-分离枚举器准确识别出全部最小后门调整集 $\{Z\}$ 与 $\{V\}$，自动否决含 M-偏倚节点 $B$、中介 $M$ 或碰撞节点 $C$ 的非法集合；(3) 在两完全独立的高斯变量上（无条件相关系数 $0.0018$），一旦限定于共同后果事件 $C=1$，样本相关系数剧烈偏移至 $-0.5218$，直观印证 Berkson 碰撞陷阱。

> [!NOTE] 多维视角与跨卷贯通：从干预几何、图分解到分布外稳健泛化
> 因果推断将概率测度、图论算法与半参数统计推向决策与反事实维度，并与全书多卷主干紧密咬合：
>
> 1. **半参数几何与经典统计接口**：定理 15.13 的有效影响函数是第 5 章参数得分函数与 Fisher–Rao 切空间几何在无穷维非参数流形上的自然延拓；而随机化试验设计与序贯/多重检验控制将在第 16 章进一步展开，衔接观测研究模拟目标试验（target trial）的设计原则。
> 2. **图模型与代数统计接口**：DAG 的 Markov 分解与 $d$-分离直接衔接第 19 章有向与无向图模型的代数理想与条件独立约束，同时呼应卷十第 15 章贝叶斯网络与变分推断的消息传递机制。
> 3. **现代机器学习与分布外泛化接口**：交叉拟合 DML 为高维机器学习模型接入严格统计置信区间提供通用去偏引擎，而不变因果预测（ICP）将因果机制的自治性直接转化为跨环境分布外（OOD）极小极大最优性，为卷十第 17 章深度表征学习中的虚假相关消除与不变风险最小化奠定数学基础。

## 本章习题

1. **15.1** **[基础]**  构造一个由 $N=1000$ 名个体构成的显式数值三元列联表 $(Z,A,Y)\in\{0,1\}^3$（按 $Z=0$ 与 $Z=1$ 各 $500$ 人分层），使其呈现严格的**辛普森悖论**：在两个分层内部条件风险差 ${\mathbb{P}}(Y=1\mid A=1, Z=z) - {\mathbb{P}}(Y=1\mid A=0, Z=z)$ 均为正值 $+0.10$，而总体边际风险差 ${\mathbb{P}}(Y=1\mid A=1) - {\mathbb{P}}(Y=1\mid A=0)$ 严格为负。分别在“(a) 混杂图 $Z\to A, Z\to Y, A\to Y$”与“(b) 中介图 $A\to Z\to Y, A\to Y$”两种因果结构下，计算并解释正确的平均处理效应 ATE。
2. **15.2** **[基础]**  在定义 15.1 的强可忽略识别假设下，设 $(\widetilde\mu_0,\widetilde\mu_1)$ 与 $\widetilde e\in[\eta',1-\eta']$ 为固定候选函数，不直接引用定理 15.3，通过逐层条件期望拆解独立证明 AIPW 估计量满足乘积误差恒等式 (15.6)，并据此说明为何仅当结果模型与倾向模型同时误设时才可能产生非零期望偏差。
3. **15.3** **[进阶]**  考察含不可观测混杂 $U$ 的经典前门因果图（有向边 $U\to X, U\to Y, X\to M, M\to Y$，其中 $U$ 不可观测，$X,M,Y$ 离散且联合分布严格为正）。(a) 直接从全图 Markov 因子分解 $p(u,x,m,y) = p(u)p(x\mid u)p(m\mid x)p(y\mid m,u)$ 与截断因子分解 (15.11) 出发（不调用 $do$-演算规则），消去隐变量 $U$ 推导前门调整公式 $p(y\mid\mathrm{do}(x)) = \sum_m p(m\mid x)\sum_{x'} p(y\mid m, x')p(x')$；(b) 若在图中额外添加一条直接有向边 $X\to Y$，指出上述推导哪一步中断，并说明此时 $p(y\mid\mathrm{do}(x))$ 为何不再满足前门公式。
4. **15.4** **[进阶]**  在二元工具变量模型 $(Z,A,Y)$ 中，设定理 15.4 的四项条件（独立性、排他限制、相关性与单调性 $A(1)\ge A(0)$）全部成立。(a) 证明二元工具变量下两阶段最小二乘（2SLS）总体斜率估计量 $\tau_{\mathrm{2SLS}} = \operatorname{Cov}(\widehat A, Y)/\operatorname{Var}(\widehat A)$（其中 $\widehat A = \mathbb{E}[A\mid Z]$）与 Wald 比值完全相等，且精确识别依从者局部平均处理效应 $\mathrm{LATE}$；(b) 进一步推导出依从者群体中处理组与对照组潜在结果均值 $\mathbb{E}[Y(1)\mid A(1)>A(0)]$ 与 $\mathbb{E}[Y(0)\mid A(1)>A(0)]$ 各自的观测识别公式。
5. **15.5** **[挑战]**  考察部分线性模型 $Y = \tau_0 A + g_0(X) + \varepsilon$，其中 $\mathbb{E}[\varepsilon\mid A, X] = 0$，记 $m_0(X) \coloneqq \mathbb{E}[A\mid X]$、$\ell_0(X) \coloneqq \mathbb{E}[Y\mid X] = \tau_0 m_0(X) + g_0(X)$，并记 $V \coloneqq A - m_0(X)$（假设 $\mathbb{E}[V^2]>0$）。(a) 在仅限制条件均值的模型中，设真分布满足 $\mathbb{E}[\varepsilon^2\mid A,X]=\sigma^2>0$，且 $A,\varepsilon$ 在真分布下有界，通过构造保持部分线性模型结构的一维正则参数子模型（或计算参数 $\tau$ 的得分函数向干扰切空间的投影残差），证明 $\tau_0$ 的半参数有效影响函数为 $\phi_{\mathrm{eff}}(W) = \frac{V\bigl(Y - \ell_0(X) - \tau_0 V\bigr)}{\mathbb{E}[V^2]}$，并写出其有效方差下界；(b) 证明 Robinson 消去得分 $\psi(W;\tau,(\ell,m)) \coloneqq \bigl(Y - \ell(X) - \tau(A - m(X))\bigr)(A - m(X))$ 满足 Neyman 正交性 (15.18)，精确计算任意固定候选函数 $(\ell, m)$ 处的期望偏差 $\mathbb{E}[\psi(W;\tau_0,(\ell,m))]$，说明为何非参数干扰估计在固定折数下各自达到 $L^2$ 误差 $o_{{\mathbb{P}}}(n^{-1/4})$ 速率即可保证交叉拟合 DML 估计量的 $\sqrt{n}$-渐近正态性。
6. **15.6** **[编程]**  编写自包含 Python 程序，在 4 个不同环境（1 个观测环境与 3 个对非目标变量实施均值平移或方差缩放的软干预环境）上构造 5 节点线性高斯结构因果模型（包含目标变量 $Y$ 的祖先节点 $X_0$、两个真实因果父节点 $X_1, X_2$ 与受 $Y$ 影响的子节点 $X_3$）。对全部 $2^4=16$ 个候选特征子集 $S\subseteq\{0,1,2,3\}$，以水平 $\alpha=0.05$ 联合执行跨环境回归系数不变性检验（Chow $F$-检验）与池化残差跨环境分布不变性检验（两样本 Kolmogorov–Smirnov 统计量经模拟校准后加 Bonferroni 校正），计算未被拒绝子集的交集 $\widehat S(\mathcal{E})$，验证其精确恢复真实因果父集 $S^*=\{1,2\}$ 且准确估计因果系数，并与将 4 个环境直接合并的池化全变量 OLS 回归（错误纳入子节点 $X_3$ 并扭曲父节点系数）作定量对比。
