# 第 7 章 严格量子力学公理、Weyl 关系与 Kato–Rellich 微扰理论

> [!TIP] 在 Hilbert 空间无界自伴算子谱框架下严格建立量子动力学
> 本章承接卷三·第 12 章谱测度定理与 Stone 单参数酉群定理，用严谨的算子论语言重构量子力学公理、Weyl 正则对易关系、氢原子/分子库仑哈密顿量本质自伴性、HVZ 本质谱与 Kato 解析微扰论，并以 Trotter–Kato 乘积公式接入虚时间 Feynman–Kac 路径积分。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 7.1 量子公理、CCR/Weyl 关系与 Stone–von Neumann 定理

- TODO：态（迹类正算子 $\rho$）、POVM 广义测量、Gleason 定理陈述与 Robertson–Schrödinger 不确定性原理。
- TODO：为何 $[X, P] = i\hbar I$ 不存在有界表示；改写为 Weyl 关系 $U(a)V(b) = e^{-iab\hbar} V(b)U(a)$ 并完整证明 Stone–von Neumann 唯一性定理（标注无限自由度场论中此定理失效，为第 13 章 Haag 定理埋伏笔）。

## 7.2 Schrödinger 算子自伴性、KLMN 与 HVZ 本质谱

- TODO：Kato–Rellich 定理与 KLMN 二次型定理；验证 3D 库仑势 $V(x) = -Z/|x| \in L^2 + L^\infty$ 相对 $-\Delta$ 无穷小有界，证明氢原子/多电子分子哈密顿量本质自伴且下有界。
- TODO：Weyl 本质谱判准、极小–极大原理（Min-Max / Courant–Fischer）、Cwickel–Lieb–Rozenblum（CLR）束缚态上界与 Hunziker–van Winter–Zhislin（HVZ）多体本质谱起点定理。

## 7.3 解析微扰论、Borel 求和与 Berry 绝热相位

- TODO：Kato A 型解析算子族、Riesz 投影与孤立本征值收敛微扰级数（Rayleigh–Schrödinger）。
- TODO：四次非谐振子 $p^2 + x^2 + \lambda x^4$ 为何在 $\lambda = 0$ 处收敛半径为零（Bender–Wu 分支点）但满足 Watson/Nevanlinna Borel 可和性。
- TODO：绝热定理（Kato/Avron–Seiler–Yaffe 绝热演化）与 Berry 曲率/Chern 数（回调卷五·第 16 章示性类）。

## 7.4 Trotter–Kato 公式与虚时间 Feynman–Kac 路径积分

- TODO：Lie–Trotter–Kato 乘积公式与 Wiener 测度严格给出 Euclidean 热核 $e^{-tH}(x, y)$ 的 Feynman–Kac 表示（回调卷七·第 3 章）。
- TODO：Mehler 核（量子谐振子精确热核）与基态严格正性（Perron–Frobenius 唯一性）。

## 7.5 代码镜像与习题规划（待补）

- TODO（代码）：Python (NumPy/SciPy) 用 Sinc-DVR 与有限差分求解 (a) 1D 双井势 $x^4 - a x^2$ 最低能级瞬子隧穿劈裂；(b) 非谐振子 $x^2 + \lambda x^4$ 高阶 Rayleigh–Schrödinger 微扰系数发散与 Padé/Borel 重求和精度比对。
- TODO（习题，对应 `_sol_07.tex`）：(1) 易：证 $[X, P] = i I$ 无有限维/有界 Hilbert 空间表示（Wielandt–Wintner）；(2) 易：用 Hardy 不等式在 ${\mathbb{R}}^3$ 证明 $-Z/|x|$ 相对 $-\Delta$ 形式界任意小；(3) 中：验证量子谐振子基态及 Mehler 核积分公式；(4) 中：应用 HVZ 定理求氦原子本质谱起点 $[-1, \infty)$；(5) 难：证明二能级 Landau–Zener 避交跃迁概率 $\exp(-\pi\Delta^2 / 2\alpha)$；(6) 编：数值追踪环面参数化 $2\times 2$ 磁体哈密顿量 Berry 曲率积分得 Chern 数 $\pm 1$。
