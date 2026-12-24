# 第 16 章 Lean 4/Mathlib 元理论、策略引擎与 AI 形式化证明校验

> [!TIP] 面向大规模协作与自动验证的工程化形式基础
> 第 14、15 章奠定了依值类型论与同伦语义的理论框架；本章则聚焦工程化证明系统 Lean 4 与社区数学库 Mathlib。通过剖析其极小内核与三条核心公理（`propext`、`Quot.sound`、`Classical.choice`）、`MetaM` 元编程与证明重构策略（`simp`、`omega`、`linarith`、`lean-smt`），并建立针对 AI 生成证明的公理白名单与规范漂移（spec drift）审计协议，本卷直接对接卷四·第 18 章类型类架构与卷六·第 20 章数论形式化实践。

## 16.1 Lean 4 内核、归约与可信计算基（TCB）

### 16.1.1 核心公理集合与相对相容性

Lean 4 的逻辑内核实现了一个带宇宙多态、非直谓命题宇宙 `Prop`（即 `Sort 0`）以及证明无关性（proof irrelevance：同命题任意两证明定义相等）的归纳构造演算扩展，并在标准库之上仅引入三条公理：

1. **`propext`**（命题外延性）：$\forall P,Q:\mathrm{Prop},\; (P\leftrightarrow Q)\to P=Q$；
2. **`Quot.sound`**（商类型健全性）：若 $r(a,b)$ 成立，则商映射下 $\mathrm{Quot.mk}\,r\,a = \mathrm{Quot.mk}\,r\,b$（仅由该公理即可直接导出函数外延性 `funext`，见习题 16.2）；
3. **`Classical.choice`**（非构造选择）：$\mathrm{Nonempty}\,\alpha \to \alpha$（结合前两条，经 Diaconescu 定理推出经典排中律 `Classical.em`）。

在集合论语义（Carneiro 对 Lean 类型论的模型分析）中，将 `Prop` 解释为二元集合 $\{\emptyset, \{\emptyset\}\}$、将第 $u$ 层宇宙解释为强不可达基数对应的 Grothendieck 宇宙 $V_{\kappa_u}$（回调第 10 章），即可严格确立 Lean 4 内核相对于 $\mathrm{ZFC}+\{\text{每个有限层均存在强不可达基数}\}$ 的等相容性（每个具体证明只用到有限多个宇宙，故只需有限多个强不可达基数）。

### 16.1.2 独立检查器、展开透明度与类型类综合

遵循第 14 章 TCB 极小化原则，Lean 4 的导出格式（`lean4export`）可将经策略 elaborator 生成的完整底层证明项交由完全独立实现的外部检查器重验，例如用 Rust 编写的 `nanoda`。另有工具 `lean4checker`：它把编译产物中的声明交回 Lean 自带内核重放，可查出绕过内核写入环境的声明，但并非独立实现。这排除了策略代码、C++ 运行时优化或交互前端错误污染证明可靠性的风险。

工程性能上，内核与 elaborator 在判断相等检测中维护三级展开透明度（transparency）：`reducible`（常用于类型类实例与记号缩写）、`semireducible`（默认普通定义）与 `irreducible`（屏蔽内部结构以防止指数级归约爆炸）。在 Mathlib 数千层代数结构继承中（卷四·第 18 章），**菱形问题**（例如 `CommRing` 经 `Ring` 与 `CommSemiring` 两条路径继承 `AddCommMonoid`）要求采用 `extends` 展开与参数合成（forgetful inheritance）配合判别树索引，确保不同路径综合出的实例严格判断相等（避免出现两个不等价的加法群实例）。

## 16.2 `MetaM` 元编程与核心自动化策略

### 16.2.1 表达式 AST、元变量合一与 `LocalContext`

Lean 4 的证明自动化运行在 `MetaM` 单子中，完全在内核之外构造显式证明项：

- **de Bruijn 索引 AST（`Expr`）**：用绑定深度整数表示局部变量（消除 $\alpha$-重命名成本），自由变量则以唯一ID登记在 `LocalContext` 中；
- **元变量（metavariable）**：未解证明目标本身是一个带类型与局部上下文的占位元变量 `?m`；策略的本质是把 `?m` 赋值为含更小子目标元变量的新表达式；
- **高阶合一（`isDefEq`）**：按透明度层级惰性归约并求解元变量约束，支持延迟约束队列与类型类回溯综合。

### 16.2.2 核心证明重构策略与 `lean-smt`

所有可靠的内置策略均遵循**证明项回放（proof reconstruction）**纪律——搜索或数值计算可以在不可信侧完成，但最终必提交纯内核可检查的 `Expr` 证明项：

1. **`simp`**：维护标有 `@[simp]` 的定向等式/等价重写库，使用判别树（discrimination tree）在亚线性时间内检索匹配规则，以合流性为目标执行最内层重写并记录每步 `congrArg`/`Eq.trans` 证明；
2. **`omega`**：针对自然数/整数线性算术（无量词 Presburger 片段）的 Omega 测试之简化实现（未含全部整数情形分析，故可靠而不完备），通过 Fourier–Motzkin 消元与模除数检验生成内核可直接重放的线性矛盾证物；
3. **`linarith`**：针对有序环/域上的线性不等式组 $\sum_j a_{ij} x_j \le b_i$，调用外部线性规划或单步消元寻找非负有理系数 $y_i\ge 0$（**Farkas 证书**，详见习题 16.5），随后仅在内核内计算一次带权线性组合推出 $0 < 0$；
4. **`ring` 与 `aesop`**：前者将交换半环/环表达式正规化为 Horner 稀疏多项式范式；后者执行带优先权重与安全规则区分的树搜索（类似一阶表解/Tableau）；
5. **`lean-smt`**：调用外部 SMT 求解器 cvc5（回调第 1 章 DPLL(T) 与等词闭包），再把求解器输出的细粒度证明步骤逐条翻译回 Lean 4 证明项，确保零 TCB 扩张。

## 16.3 AI 形式化证明校验与规范漂移审计

当神经证明搜索（树搜索、大语言模型结合强化学习）接入 Lean 4 编译器闭环后，“编译器返回退出码 $0$”并不自动等价于“目标数学命题已严格获证”。在大型形式化工程（如 PFR、FLT 与 ATG 项目）和 AI 自动形式化（autoformalization）评估中，必须执行严格的两层审计：

1. **可信度/公理层漏洞清单**：

- `sorryAx`：遗留占位符 `sorry`，直接让证明依赖假公理；
- **自定义 `axiom`**：私自声明未获证明的命题或与库冲突的公理；
- **`native_decide`**：利用编译后的原生机器码运行判定函数，然后以公理形式注入其结果（旧版为 `Lean.ofReduceBool`，本书所用版本则为每次调用生成一条名含 `_native.native_decide` 的专用公理；这把整个 C/LLVM 编译器与运行时全部拉入 TCB。见习题 16.1）；
- **`partial` / `unsafe` / `implemented_by`**：绕过终止性检查（仅能作运行时编程使用，不得进入逻辑证明链）。
2. **规范漂移（Spec Drift）审计**：即使公理列表完全干净，AI 自动翻译的定理陈述本身仍可能被篡改或退化为平凡真命题——例如：(i) 把全称量化限定在空类型或空集合上；(ii) 错漏非零/互素/正定等前提使类型类默认为退化实例（如在零环 $0=1$ 上证环论等式）；(iii) 自行重写定义时漏掉核心约束（如把“无限多个素数”误写为“存在一个素数”）或引入循环假设（见习题 16.4）。

标准审计管线是：先由 `lean4export` 导出目标定理的完整闭包依赖图，再由独立检查器（如 `nanoda`）验证，并用 `lean4checker` 重放环境，最后运行自动化公理白名单校验脚本（确保仅含 {`propext`, `Quot.sound`, `Classical.choice`}）并由人工/语义对比核对定理陈述签名。

## 16.4 代码镜像：轻量策略、公理检查与导出审计器

下面 Lean 4 代码演示一个利用 `simp` 与 `omega` 思路的简化交换律检查声明以及 `#print axioms` 审计指令：

```lean
-- Lean 4 kernel axiom audit and simple decide vs native-decide comparison
theorem add_comm_check (a b : Nat) : a + b = b + a :=
  Nat.add_comm a b

-- Kernel-verified computation (safe; does not enlarge TCB)
theorem decide_example : (17 * 19 == 323) = true := by decide

-- Inspect transitive axiom dependencies of a theorem
#print axioms add_comm_check
#print axioms decide_example
```

下面 Python 脚本模拟并实现对 Lean 4 导出的环境依赖 JSON（以及源码文件文本）的双重静态与公理白名单审计器，自动报警任何非标准公理、`sorryAx`、`native_decide`、`partial` 或 `unsafe`：

```python
import json, re

ALLOWED_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}
FORBIDDEN_PATTERNS = {
    "sorry": r"\bsorry\b",
    "sorryAx": r"\bsorryAx\b",
    "native_decide": r"\bnative_decide\b",
    "ofReduceBool": r"Lean\.ofReduceBool|_native\.native_decide",
    "axiom_decl": r"^\s*axiom\s+",
    "partial_def": r"^\s*partial\s+",
    "unsafe_def": r"^\s*unsafe\s+",
    "implemented_by": r"@\[implemented_by",
}

def audit_export_json(data):
    issues = []
    # Transitive axiom closure check per target theorem
    for thm, info in data.get("theorems", {}).items():
        axioms = set(info.get("axioms", []))
        bad = sorted(axioms - ALLOWED_AXIOMS)
        if bad:
            issues.append(f"[EXPORT] {thm}: disallowed axioms {bad}")
        if info.get("uses_unsafe", False):
            issues.append(f"[EXPORT] {thm}: references unsafe/partial declaration")
    return issues

def audit_source_text(filename, text):
    issues = []
    for lineno, line in enumerate(text.splitlines(), 1):
        code = line.split("--", 1)[0]
        for label, pat in FORBIDDEN_PATTERNS.items():
            if re.search(pat, code):
                issues.append(f"[SOURCE] {filename}:{lineno}: found {label}")
    return issues

sample_export = {
    "theorems": {
        "MyLib.add_comm_check": {"axioms": ["propext"], "uses_unsafe": False},
        "MyLib.ai_fast_proof": {
            "axioms": ["propext", "Lean.ofReduceBool", "sorryAx"],
            "uses_unsafe": False,
        },
        "MyLib.clean_classic": {
            "axioms": ["propext", "Quot.sound", "Classical.choice"],
            "uses_unsafe": False,
        },
    }
}
sample_src = """
theorem ok (n : Nat) : n + 0 = n := by omega
theorem bad1 : (2 + 2 == 4) = true := by native_decide
axiom magic : forall P : Prop, P
"""

for msg in audit_export_json(sample_export) + audit_source_text("Demo.lean", sample_src):
    print(msg)
print("Audit completed on", len(sample_export["theorems"]), "exported theorems.")
```

## 本章习题

1. **16.1** **[基础]**  解释为何 `native_decide` 会把整个 Lean 编译器与运行时系统纳入可信计算基（TCB），并构造一个简单算术等式示例说明 `decide` 与 `native_decide` 在内核归约层面的本质区别。
2. **16.2** **[基础]**  仅使用 Lean 4 中的商类型健全性公理 `Quot.sound`（配合 `Quot.mk` 与 `Quot.lift`，甚至无需 `propext` 或 `Classical.choice`），严格推导依值函数外延性 `funext`。
3. **16.3** **[进阶]**  说明为何同时引入 `Quot.sound` 与 `Classical.choice` 并不会与 Lean 4 的非直谓命题宇宙 `Prop` 产生逻辑矛盾（给出基于集合论模型 $\{\emptyset, \{\emptyset\}\}$ 解释 `Prop` 的相容性论证）。
4. **16.4** **[进阶]**  剖析两个典型的 AI 自动形式化规范漂移（spec drift）案例：(a) 将“存在无穷多个素数”错译为空区间或平凡存在语句；(b) 在有限群/环定理陈述中遗漏非平凡假设或错误绑定了退化实例，并给出各自忠实修正后的 Lean 4 签名。
5. **16.5** **[挑战]**  完整证明有限维有理 **Farkas 引理**（若系统 $A\vec x \le \vec b$ 在 ${\mathbb{Q}}^n$ 上无解，则存在非负乘子 $\vec y\in{\mathbb{Q}}_{\ge 0}^m$ 使 $A^\top\vec y = \vec 0$ 且 $\vec y^\top\vec b < 0$），并说明 `linarith` 如何仅凭这组证书向量 $\vec y$ 即可在 Lean 4 内核中通过线性重组生成无外部信任的矛盾证明项。
6. **16.6** **[编程]**  编写一个完整的 Python 命令行级静态与依赖图审计函数 `audit_lean_project(files_dict, export_graph)`：同时支持从定理依赖有向图传递计算每个目标定理所依赖的全部公理闭包，验证其仅为 {`propext`, `Quot.sound`, `Classical.choice`} 之子集，并针对含隐藏间接 `sorryAx`、自定义 `axiom` 与 `native_decide` 的多文件测试用例输出精确调用链报警。
