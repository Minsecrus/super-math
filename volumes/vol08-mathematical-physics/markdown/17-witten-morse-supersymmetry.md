# 第 17 章 超对称量子力学与 Witten–Morse 理论

> [!TIP] 把外微分的半经典共轭形变视为超对称哈密顿量，直接从量子隧穿读出拓扑不变量
> 本章精炼呈现 Witten（1982）连接微分拓扑与超对称量子力学的经典证明：形变 de Rham 复形 $d_t = e^{-tf} d e^{tf}$、调和形式局域化于临界点、Morse 不等式的超对称推导以及瞬子隧穿恢复完整 Morse–Smale–Witten 边界算子，最后过渡至 $\mathcal{N}=1$ 超对称指标与 Mathai–Quillen 形式。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 17.1 超对称量子力学（SUSY QM）与 Witten 指标

- TODO：${\mathbb{Z}}_2$-分次 Hilbert 空间、超荷 $Q, Q^*$、$H = QQ^* + Q^*Q$ 与玻色–费米能级配对定理。
- TODO：Witten 指标 $\mathrm{Tr}((-1)^F e^{-\beta H})$ 的 $\beta$-无关性（呼应卷一·第 13 章超迹与卷五·第 19 章 McKean–Singer 公式）。

## 17.2 Witten 形变与弱/强 Morse 不等式完整证明

- TODO：de Rham 复形形变 $d_t = d + t\,df\wedge$ 与 Witten Laplacian $\Delta_t = \Delta + t^2 |df|^2 + t L_f$。
- TODO：$t \to \infty$ 临界点附近化为超对称谐振子（指标 $p$ 恰给出唯一零模）、IMS 局域化公式与弱/强 Morse 不等式严格推导。

## 17.3 量子隧穿瞬子与 Morse–Smale–Witten 复形

- TODO：WKB 隧穿振幅、梯度流方程 $\dot{\gamma} = -\nabla f(\gamma)$ 与瞬子符号（定向行列式）。
- TODO：$\Delta_t$ 指数小低能本征空间重构完整 Morse 链复形（Helffer–Sjöstrand 半经典分析思路）。

## 17.4 等变局域化与 Duistermaat–Heckman 公式

- TODO：环面作用等变外微分 $d_X = d - \iota_X$、Atiyah–Bott–Berline–Vergne 局域化定理。
- TODO：辛几何 Duistermaat–Heckman 驻相精确性作为一维超对称路径积分的推广（衔卷五·第 8 章）。

## 17.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (SciPy) 在圆周 $S^1$（$f(\theta)=\cos\theta$）与环面 $T^2$（$f(\theta,\phi)=\cos\theta+\cos\phi$）上离散化 Witten Laplacian $\Delta_t$，追踪 $t$ 从 $0$ 增至 $10$ 时低能谱劈裂及隧穿指数衰减率 $e^{-t\Delta f}$。
- TODO（习题，对应 `_sol_17.tex`）：(1) 易：1D 超对称谐振子显式验证零模存在当且仅当超势 $W(\pm\infty)$ 异号；(2) 易：算 $S^1$ 上 $d_t, d_t^*, \Delta_t$ 表达式；(3) 中：证明 $H^k(M,{\mathbb{R}})$ 维数等于 $\ker\Delta_t^k$ 维数（与 $t$ 无关）；(4) 中：用等变局域化计算 $S^2$ 面积；(5) 难：写出二维双井势 WKB 隧穿阶估计与梯度流连接数符号；(6) 编：数值验证 $S^1$ 上 $\Delta_t$ 的 Witten 指标恒等于 $0$。
