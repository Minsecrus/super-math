# 第 16 章 Lean 4/Mathlib 元理论、策略引擎与 AI 形式化证明校验

> [!TIP] 面向大规模数学协作与自动验证的工程化形式基础
> 本章收束全卷：剖析 Lean 4 内核的可信计算基（CIC + 商类型 + 命题外延性 + 经典选择）、元编程与自动化策略原理（`simp`、`omega`、`aesop` 与 SMT 证明重构），并面向大规模协作与 AI 生成证明建立完整的去公理化与防规范漂移（Spec Drift）审计协议，直接服务卷四·第 18 章与卷六·第 20 章。待补齐完整证明、Lean 4/Python 镜像与 6 道分层习题及解答。

## 16.1 Lean 4 内核、归约与可信计算基（TCB）

- TODO：Lean 4 公理集合（`propext`、`Quot.sound`、`Classical.choice`）及其相对于 $\mathrm{ZFC}+\{\text{无穷多不可达基数}\}$ 的等相容性（Carneiro 论文）。
- TODO：独立外部检查器（`lean4checker`、Rust 实现 `nanoda`）、定义展开透明度（`reducible`/`semireducible`/`irreducible`）与菱形类型类综合性能优化（回调卷四·第 18 章）。

## 16.2 `MetaM` 元编程与核心自动化策略

- TODO：去 Bruijn 索引表达式 AST、元变量（Metavariables）合一引擎与局部上下文 `LocalContext`。
- TODO：`simp` 重写合流性与路径树索引；`omega`（Presburger 算术）、`linarith`（Farkas 引理证书）、`ring` 与 `aesop` 证明项回放架构。
- TODO：SMT 求解器（Z3/cvc5）外部证据重构（`lean-smt`、回调第 1 章 DPLL(T)）确保不扩大 TCB。

## 16.3 AI 形式化证明校验与规范漂移审计

- TODO：常见“假通过”漏洞清单：`sorryAx`、私自声明 `axiom`、`native_decide`（依赖编译器信任而非内核归约）、`partial`/`unsafe` 与不忠实定义（Autoformalization Spec Drift，如空类型/平凡条件退化）。
- TODO：神经证明搜索（树搜索/强化学习）与内核反馈闭环、大规模证明工程（如 PFR、FLT、ATG）依赖图与可复现导出基准（`lean4export`）。

## 16.4 代码镜像与习题规划（待补）

- TODO（代码）：Lean 4 编写一个轻量级自定义策略（如自动按交换/结合重排阿贝尔群等式）与 `#print axioms` 自动批量检查器；Python 解析 Lean 导出的环境依赖 JSON，自动报警任何非标准公理、`native_decide` 或隐藏 `sorryAx`。
- TODO（习题，对应 `_sol_16.tex`）：(1) 易：解释为何 `native_decide` 会将整个 Lean 编译器纳入 TCB 并构造示例区别 `decide`；(2) 易：用 `propext` 与 `Quot.sound` 推出函数外延性 `funext`（Diaconescu/商类型证法）；(3) 中：说明为何 `Quot.sound` + `Classical.choice` 不与 `Prop` 不可预测性冲突；(4) 中：剖析一个真实规范漂移例子（错误把“任意素数”量化在空区间或将有限群强写为默认平凡实例）并修正；(5) 难：证明 Farkas 引理如何生成线性不可行性证明项供 `linarith` 内核校验；(6) 编：编写 Python 脚本对指定 Lean 4 项目目录执行公理白名单静态与内核双重审计。
