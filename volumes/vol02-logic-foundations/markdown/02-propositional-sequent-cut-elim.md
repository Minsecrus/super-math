# 第 2 章 命题逻辑、自然演绎、矢列演算与切消定理

> [!TIP] 从语义真值表到结构化证明变换
> 本章在卷二·第 1 章总览基础上细化证明演算底层：先确立命题逻辑紧致性、归结完备性与 Craig 插值，再深入 Gentzen 自然演绎（Prawitz 正规化与 $\lambda$-演算同构）及矢列演算 **LK** 的切消定理（Hauptsatz），直接推导出子公式性质与 Herbrand 定理。待补齐完整证明、Python/Lean 4 镜像与 6 道分层习题及解答。

## 2.1 命题演算、紧致性与归结完备性

- TODO：完备联结词基（Post 格分类预览）、CNF/DNF 与 Tseitin 线性等可满足变换。
- TODO：命题紧致性（Tychonoff 视角，呼应卷三·第 2 章）、Craig 插值与 Beth 可定义性。
- TODO：Hilbert 演算演绎定理与 Robinson 命题归结（Resolution）可靠性/完备性。

## 2.2 自然演绎与 Prawitz 正规化

- TODO：引入/消去规则和谐性（Harmony）、局部约简与交换约简、强正规化证明思路。
- TODO：Curry–Howard 对应：简单类型 $\lambda$-演算 $\beta$-归约与自然演绎正规化的精确同构（回调卷一·第 9 章 CCC）。

## 2.3 Gentzen 矢列演算 LK 与切消定理（Hauptsatz）

- TODO：结构规则（弱化、收缩、交换）、逻辑规则与 Cut 规则；混合规则（Mix）与秩/度双重归纳证明切消定理。
- TODO：切消三大推论：子公式性质、无矛盾性证明与一阶 Herbrand 析取定理（衔接第 1 章与第 12 章序数分析）。
- TODO：切消造成的非初等（超指数塔）证明膨胀下界（Statman/Orevkov）。

## 2.4 代码镜像与习题规划（待补）

- TODO（代码）：Python 实现带有归约轨迹打印的命题 **LK** 切消重写器，并统计典型证明消切前后高度膨胀；Lean 4 示范无 `Classical` 公理的构造性命题自然演绎证明。
- TODO（习题，对应 `_sol_02.tex`）：(1) 易：用命题紧致性证无限平面图可 4 着色；(2) 易：证明 Cut 蕴含 `MP` 并手算 Peirce 定律的 **LK** 证明；(3) 中：证明 Craig 插值（Maehara 切消法）；(4) 中：用二重归纳完成命题 **LK** 切消关键分支；(5) 难：构造 Orevkov 族或 Pigeonhole 短带切证明并比较无切下界；(6) 编：编写命题归结证明搜索器并在随机 3-SAT 上记录子句增长。
