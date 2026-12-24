# 第 10 章 量子统计力学、$C^*$-代数表述与 KMS 平衡态

> [!TIP] 以算子代数时间演化群解析延拓定义热力学平衡与量子相变
> 本章将有限体 Gibbs 密度矩阵 $\rho_\beta = e^{-\beta H}/Z$ 推广到无限体量子自旋与玻色/费米系统的 $C^*$-代数框架：用 Lieb–Robinson 有限光锥速度构造热力学动力学群 $\alpha_t$，证明无限体热力学平衡恰由 Kubo–Martin–Schwinger（KMS）条件刻画，并对接 Tomita–Takesaki 模理论（卷三·第 22 章）与开放量子系统 GKSL/Lindblad 半群。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 10.1 准局域 $C^*$-代数与 Lieb–Robinson 局域光锥

- TODO：量子格点系统 UHF/CAR 归纳极限代数 $\mathcal{A}$、有限程/指数衰减相互作用 $\Phi$ 与强连续自同构群 $\alpha_t$ 存在唯一性（Bratteli–Robinson）。
- TODO：Lieb–Robinson 界 $\|[ \alpha_t(A), B ]\| \le C \|A\|\|B\| e^{-\mu(\operatorname{dist}-vt)}$ 完整证明及其推论：能隙基态指数聚类定理（Hastings）与一维面积律。

## 10.2 KMS 平衡态、Passivity 与 Tomita–Takesaki 模流

- TODO：$\beta$-KMS 解析带条件（$F_{A,B}(t) = \omega(A\alpha_t(B))$ 延拓至 $0 < \operatorname{Im} z < \beta$ 且 $F_{A,B}(t+i\beta) = \omega(\alpha_t(B)A)$）。
- TODO：有限维 KMS $\iff$ Gibbs 态证明；无限体 KMS 态集的凸紧Choquet 单纯形结构、极端 KMS 态（纯相）与自发对称破缺。
- TODO：Pusz–Woronowicz Passivity（循环绝热过程不做净功）等价刻画；与 Tomita–Takesaki 模自同构群 $\sigma_t^\omega = \alpha_{-\beta t}$ 的精准对应及 Araki 相对熵。

## 10.3 量子开放系统：CPTP 半群与 GKSL/Lindblad 方程

- TODO：完全正保迹半群（CPTP，回调卷九·第 15 章 Kraus 算子）、Gorini–Kossakowski–Sudarshan–Lindblad（GKSL）生成元分类定理。
- TODO：量子细致平衡条件（QDB）、KMS 内积与弱耦合/Davies 返衡（Return to Equilibrium）极限。

## 10.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) (a) 在 1D 横场 Ising 链上数值验证 Lieb–Robinson 交换子光锥前锋线性传播速度；(b) 求解热浴耦合双能级量子比特（Bloch–Redfield/Lindblad）弛豫至 Gibbs-KMS 稳态并检验解析延拓边界值 $F_{A,B}(t+i\beta)=F_{B,A}(t)$。
- TODO（习题，对应 `_sol_10.tex`）：(1) 易：证明有限维矩阵代数上唯一满足 $\beta$-KMS 的态是 $e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$；(2) 易：验证非零温度下自由费米气体两点的 Fermi–Dirac 分布由 KMS 直接得出；(3) 中：证明基态（$\beta = \infty$ KMS）满足 Passivity；(4) 中：验证单量子比特退相位与振幅阻尼信道满足 GKSL 完全正条件；(5) 难：用有限步 Dyson 展开推导一维短程自旋链 Lieb–Robinson 界；(6) 编：数值计算 1D $L=8$ 自旋链中非局域算子随时间演化的纠缠熵体积律增长。
