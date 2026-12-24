# 第 15 章 同伦类型论（HoTT）、单值公理与高阶归纳类型

> [!TIP] 把类型视作空间、相等视作路径的综合同伦基础
> 本章将第 14 章内涵依值类型论中的恒等类型赋予拓扑路径语义：建立 Eckmann–Hilton 交换律与 $h$-层级（命题、集合、群胚、$n$-类型），完整展开 Voevodsky 单值公理（$\mathrm{UA}$）及其推论（函数外延性、结构恒等原则 SIP），再用高阶归纳类型（HIT）完成综合代数拓扑经典证明 $\pi_1(S^1) \simeq {\mathbb{Z}}$，最后介绍计算性立方体类型论（Cubical TT）。待补齐完整证明、Lean 4 镜像与 6 道分层习题及解答。

## 15.1 路径代数、同伦纤维与 $h$-层级

- TODO：路径拼接、逆路径、$\mathrm{transport}$ 与依赖路径 $\mathrm{ap}_d$；2-路径 Eckmann–Hilton 论点（$\pi_2$ 阿贝尔性）及弱 $\infty$-群胚结构。
- TODO：可缩类型（$\mathrm{isContr}$）、同伦纤维、准逆 vs 半伴随等价（避免准逆类型非命题陷阱）以及 $h$-层级归纳定义（$-2$ 可缩 $\to$ $-1$ 命题 $\to$ $0$ 集合 $\to$ $1$ 群胚）。

## 15.2 单值公理（Univalence）与结构恒等原则

- TODO：$\mathrm{idtoeqv}: (A =_{\mathcal{U}} B) \to (A \simeq B)$ 为等价；单值公理直接推出函数外延性（$\mathrm{funext}$）与结构恒等原则（同构群/环/流形在类型论意义下相等）。
- TODO：Voevodsky 单纯集模型（$\mathbf{sSet}$ 的 Kan 复形纤维化，回调卷一·第 17–18 章）相容性概览与排中律 $\mathrm{LEM}$ 在 $\mathrm{Prop}$ 上和 $\mathrm{UA}$ 相容（但在全类型上矛盾）。

## 15.3 高阶归纳类型（HIT）与综合 $\pi_1(S^1) \simeq {\mathbb{Z}}$

- TODO：圆周 $S^1$（点 `base` + 环路 `loop`）、悬垂 $\Sigma A$、推合（Pushout）、命题截断 $\|A\|_{-1}$ 与商类型。
- TODO：编码–解码（Encode–Decode）完整证明 $\pi_1(S^1) \simeq {\mathbb{Z}}$；Freudenthal 悬垂定理、Hopf 纤维化与 $\pi_4(S^3) \simeq {\mathbb{Z}}/2{\mathbb{Z}}$ 综合证明路线。

## 15.4 立方体类型论（Cubical TT）与计算性

- TODO：为何经典 $\mathrm{UA}$ 作为公理会卡住归约（Canonicity 丢失）；CCHM 立方体类型论（区间对象 $\mathbb{I}$、De Morgan 代数、$\mathrm{Glue}$ 类型与 Kan 填充）恢复计算性。
- TODO：与 Lean 4（采用 UIP/K 与商类型/函数外延公理）的设计哲学比较。

## 15.5 代码镜像与习题规划（待补）

- TODO（代码）：Lean 4 实现路径代数、$\mathrm{isContr}$/$\mathrm{isProp}$/$\mathrm{isSet}$ 层级、半伴随等价与 Hedberg 定理（可判定相等的类型必为 $0$-类型/集合），附 Agda/Cubical 风格 $S^1$ 编码–解码对照代码。
- TODO（习题，对应 `_sol_15.tex`）：(1) 易：证 $\mathrm{isContr}(A) \implies \mathrm{isProp}(A)$ 与 $\mathrm{isProp}(A) \implies \mathrm{isSet}(A)$；(2) 易：证明圆周 $S^1$ 的非依赖消去原理导出任何带自环路空间均有映射；(3) 中：证明 $\mathrm{UA}$ 推出 $\mathrm{bool} =_{\mathcal{U}} \mathrm{bool}$ 恰有两个路径（$\mathrm{id}$ 与 $\mathrm{not}$），从而否证 $\mathcal{U}$ 是集合；(4) 中：用编码–解码完成 $\mathrm{Code}(\mathrm{base}) = {\mathbb{Z}}$ 往返等价；(5) 难：证明 Hedberg 定理（可判定相等 $\implies$ UIP）；(6) 编：在 Lean 4 中无 `sorry` 证明 Eckmann–Hilton 交换定理。
