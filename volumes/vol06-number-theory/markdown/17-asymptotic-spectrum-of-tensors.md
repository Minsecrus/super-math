# 第 17 章 Strassen 张量渐近谱、通用点与连通性理论

> [!TIP] 以半环同态空间刻画张量渐近限制与矩阵乘法复杂度
> 本章开启全卷第六编（张量渐近谱 $\to$ 欧氏张量几何 $\to$ 算术张量几何）：完整证明 Strassen（1988）预序半环抽象对偶定理（相当于张量复杂度的 Hahn–Banach / Positivstellensatz 对偶），展开 Strassen 支撑泛函与 Christandl–Vrana–Zuiddam 量子泛函等通用谱点（Spectral Points），刻画矩阵乘法指数 $\omega$ 与图 Shannon 容量，并呈现张量渐近谱连通性定理。待补齐完整证明、Python 镜像与 6 道分层习题及解答。

## 17.1 预序半环与 Strassen 渐近谱对偶定理

- TODO：带直和 $\oplus$、张量积 $\otimes$、整数嵌入与限制预序 $\le$（或退化预序 $\trianglelefteq$）的交换半环 $\mathcal{S}$；满足 Strassen 幂性/Archimedean 条件的抽象公理。
- TODO：渐近谱 $\Delta(\mathcal{S})$（全部保 $\oplus, \otimes, 1, \le$ 的 $\mathcal{S} \to {\mathbb{R}}_{\ge 0}$ 同态赋予逐点收敛紧 Hausdorff 拓扑）。
- TODO：Strassen 对偶定理完整证明：渐近秩 $\underset{\sim}{\mathrm{R}}(T) = \max_{\phi \in \Delta} \phi(T)$ 与渐近次秩 $\underset{\sim}{\mathrm{Q}}(T) = \min_{\phi \in \Delta} \phi(T)$，及渐近比较 $T \lesssim U \iff \forall\phi\in\Delta,\, \phi(T) \le \phi(U)$。
- TODO：多学科实例统一：矩阵乘法张量（回调卷九·第 20 章）、图强积（Lov\'asz $\vartheta$ 函数与 Shannon 零误差容量）、Cap Set 多线性切片秩（呼应卷九·第 5 章）。

## 17.2 通用谱点：支撑泛函与量子泛函

- TODO：Strassen 支撑泛函 $\zeta^\theta(T)$（对紧支撑斜交/三角张量通过三边缘概率分布 $\theta$ 的加权 Shannon 熵极大化定义），证明其对紧张量满足可加性、次乘性（经 $\mathrm{GL}$ 退化闭包）并落在 $\Delta(\mathcal{S})$ 中。
- TODO：Christandl–Vrana–Zuiddam（CVZ）量子泛函 $F^\theta(T)$（以 von Neumann 熵替代经典 Shannon 熵、在 $\mathrm{GL}\times\mathrm{GL}\times\mathrm{GL}$ 轨道闭包上取下确界）——超越斜交张量限制，对**全体**复张量给出通用谱点！
- TODO：与几何不变量理论（GIT）矩映射、Kempf–Ness 定理与量子边缘问题（Quantum Marginal Problem）的深层等价。

## 17.3 渐近谱几何与连通性定理

- TODO：矩阵乘法张量 $\langle 2,2,2\rangle$、单位张量 $\langle r\rangle$ 与 W-张量在 $\Delta(\mathcal{T}_3)$ 上的取值边界（区分 Strassen 秩 7 vs 渐近次秩 $2$）。
- TODO：渐近谱 $\Delta(\mathcal{T}_k)$ 的拓扑连通性定理（Zuiddam 2026）：谱点间插值构造、极值边界与欧氏凸几何结构的引入动机（衔接第 18 章）。

## 17.4 代码镜像与习题规划（待补）

- TODO（陷阱）：辨析普通单拷贝秩/次秩不满足乘积性（如 W-张量 $\mathrm{R}(W)=3$ 但 $\mathrm{R}(W^{\otimes 2}) \le 7 < 9$），因此必须经由 $\lim_{n\to\infty} \mathrm{R}(T^{\otimes n})^{1/n}$ 取渐近化才能接入 Strassen 对偶。
- TODO（代码）：Python (NumPy/SciPy) (a) 计算紧张量（如 $\langle 2,2,2\rangle$、CW 小张量 $q=2$ 与 W-张量）的 Strassen 支撑泛函 $\zeta^\theta$（验证 $\omega$ 激光法上界与 $W$ 渐近次秩 $2^{h(1/3)} \approx 1.88988$）；(b) 在 $2\times 2\times 2$ 复张量上实现 CVZ 量子泛函 Sinkhorn 交替缩放（Quantum Operator Scaling）求渐近秩下界。
- TODO（习题，对应 `_sol_17.tex`）：(1) 易：验证单位张量 $\langle r\rangle$ 在任何谱点 $\phi\in\Delta(\mathcal{S})$ 下取值恒为 $r$；(2) 易：证明图强积 Shannon 容量半环中 Lov\'asz $\vartheta$ 函数满足加性、乘性与单调性，从而为谱点；(3) 中：验证 W-张量 $\zeta^{(1/3,1/3,1/3)}(W) = 2^{h(1/3)}$ 并对照其普通次秩 $1$；(4) 中：用 Strassen 支撑泛函推导出 Tao 切片秩（Slice Rank）在 Cap Set 紧张量上给出的幂界 $3\cdot 2^{-2/3}$ 近似（精确 $2.7551\dots$）；(5) 难：证明抽象 Strassen 对偶定理的紧集分离核心步（借助 Krein–Milman 或 Hahn–Banach 凸锥分离）；(6) 编：复现 $C_5$ 五元环图 Shannon 容量 $\sqrt{5}$ 与 Lov\'asz $\vartheta(C_5)$ SDP 对照。
