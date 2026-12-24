# 第 3 章 模态逻辑、直觉主义逻辑与亚结构逻辑

> [!TIP] 放松经典结构规则与引入可能世界语义
> 本章从两方面扩展经典逻辑：其一加入必然/可能模态与 Kripke 关系语义（含与 Gödel 不完备性紧密相连的 Löb 可证性逻辑 $\mathbf{GL}$）；其二删去排中律或弱化/收缩结构规则，得到直觉主义逻辑（Heyting 代数与 Topos 内语言）及 Girard 资源敏感的线性逻辑。待补齐完整证明、代码镜像与 6 道分层习题及解答。

## 3.1 正规模态逻辑与 Kripke 框架

- TODO：系统 $\mathbf{K}, \mathbf{D}, \mathbf{T}, \mathbf{B}, \mathbf{S4}, \mathbf{S5}$ 公理对应（自反、对称、传递）与 Sahlqvist 公式概览。
- TODO：典范模型（Lindenbaum 引理）完备性、滤过法（Filtration）证明有限模型性质与可判定性；互模拟（Bisimulation）刻画模态表达力边界（van Benthem 定理）。
- TODO：可证性逻辑 $\mathbf{GL}$、Löb 定理、Solovay 算术完备性定理（呼应第 1 章 Gödel 对角引理与卷二力迫模态逻辑）。

## 3.2 直觉主义逻辑、BHK 解释与双否定翻译

- TODO：矢列系统 **LJ**（右端至多一公式）、Gödel 翻译到 $\mathbf{S4}$、Gödel–Gentzen 双否定翻译（证明 $\mathrm{PA}$ 与 $\mathrm{HA}$ 等相容）。
- TODO：Kripke 遗传框架完备性、Heyting 代数语义（回调卷一·第 11 章 Topos 子对象分类子）及析取/存在性质。

## 3.3 线性逻辑、证明网与亚结构逻辑

- TODO：撤销弱化与收缩，区分乘法联结词 $(\otimes, \mathbin{\wp}, \mathrel{-\mkern-4.5mu\circ})$ 与加法联结词 $(\&, \oplus)$ 及指数模态 $(!, ?)$。
- TODO：MLL 证明网（Proof Nets）与 Danos–Regnier 正确性判准；与 $*$-自治/线性量子范畴（回调卷一·第 12 章）对应。
- TODO：相干逻辑与 Lambek 演算简览（资源敏感语言学接口）。

## 3.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 实现有限 Kripke 模型检验器与基于互模拟的最小商模型构造器，并编写 $\mathbf{S4}/\mathbf{GL}$ tableau 可满足性判定原型。
- TODO（习题，对应 `_sol_03.tex`）：(1) 易：验证 $\mathbf{S4}$ 公理对应传递自反框架并构造反例否证 $\mathbf{S5}$；(2) 易：用 Kripke 反模型否证 Peirce 定律与排中律；(3) 中：证明 $\mathbf{GL}$ 对应逆良基传递有限框架并推导 Löb 规则；(4) 中：用双否定翻译验证经典 $\mathrm{MP}$ 在 **LJ** 下可模拟；(5) 难：证明直觉主义析取性质（Kleene 粘合/Kripke 并置法）；(6) 编：编写 MLL 证明网 Danos–Regnier 无环连通性检查器。
