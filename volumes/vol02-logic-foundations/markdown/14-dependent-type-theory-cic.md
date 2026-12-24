# 第 14 章 依值类型论、构造演算与 Curry–Howard–Lambek 对应

> [!TIP] 统一命题、证明、类型与程序的依赖类型框架
> 本章将卷一·第 9、16 章的笛卡尔闭范畴与 Grothendieck 纤维化落到语法与元理论层面：从 Barendregt $\lambda$-立方体走入 Martin-Löf 依值类型论（MLTT）与归纳构造演算（CIC），讨论宇宙层级、$J$-消去子、强正规化与局部笛卡尔闭范畴（LCCC）语义，为 HoTT 与 Lean 4 内核铺路。待补齐完整证明、Python/Lean 4 镜像与 6 道分层习题及解答。

## 14.1 $\lambda$-立方体、$\Pi/\Sigma$-类型与宇宙层级

- TODO：Barendregt $\lambda$-立方体三轴（项依赖类型、类型依赖类型、类型依赖项），抵达 CoC。
- TODO：形成/引入/消去/计算（$\beta$）/唯一（$\eta$）五条规则；判断相等（$\equiv$，定义相等）与命题相等（$=$）的本质分野；Russell/Tarski 宇宙层级与 Girard 悖论（$\mathrm{Type} : \mathrm{Type}$ 不相容）。

## 14.2 归纳族、恒等类型与 K-公理独立性

- TODO：一般归纳类型与 W-类型（良基树）、严格正性条件（违反时可编码不动点导致不相容，如 $\mu X.\,(X \to \bot)$）。
- TODO：Martin-Löf 恒等类型 $\mathrm{Id}_A(a, b)$ 的 $J$-消去子与 Paulin-Mohring 变体；Hofmann–Streicher（1994）群胚模型严格证明 K-公理（UIP）独立于内涵 MLTT（为第 15 章单值公理开门）。

## 14.3 强正规化、商类型与范畴族（CwF）语义

- TODO：Tait/Girard 可归约候选法证明强正规化（含 CoC / CIC，注意 Lean 4 不可预测 $\mathrm{Prop}$ 对商类型与大消去的限制）。
- TODO：Dybjer 范畴族（CwF）与 Seely/Hofmann LCCC 严格解释（解决严格替换相干性问题，回调卷一·第 16 章）；可信计算基（TCB）极小化原则。

## 14.4 代码镜像与习题规划（待补）

- TODO（代码）：Python (约 250 行自包含) 实现带 Normalization-by-Evaluation（NbE）与双向类型检查（Bidirectional Type Checking）的迷你依值类型论内核（含 $\Pi, \Sigma, {\mathbb{N}}, \mathrm{Id}$ 与 2 个宇宙），并在 Lean 4 中对照演示非正性反例与 $\mathrm{Prop}$ 大消去禁用。
- TODO（习题，对应 `_sol_14.tex`）：(1) 易：用 $J$-消去子证明相等的对称性、传递性与同余 $\mathrm{ap}_f$；(2) 易：在简单类型上验证 Church 自然数与 $\beta$-归约对应；(3) 中：证明添加非正归纳类型 `Bad := (Bad -> Empty) -> Bad` 可导出矛盾 $\bot$；(4) 中：用 $\Sigma$-类型和 $\mathrm{Id}$ 证明选择公理的构造版本（类型论 AC）；(5) 难：在 Hofmann–Streicher 群胚模型中构造反例否证 UIP（取群胚 $B{\mathbb{Z}}/2{\mathbb{Z}}$）；(6) 编：在迷你 NbE 检查器上形式化并校验加法交换律归纳证明项。
