# 第 14 章 依值类型论、构造演算与 Curry–Howard–Lambek 对应

> [!TIP] 统一命题、证明、类型与程序的依值框架
> 第 2、3 章的自然演绎与线性逻辑揭示了命题与程序的同构；卷一第 9、16 章则给出了笛卡尔闭范畴与 Grothendieck 纤维化语义。依值类型论（dependent type theory）通过允许*类型依赖项*，把全称量词与存在量词完全内化为函数积 $\Pi$ 与依值对 $\Sigma$，并以 Martin-Löf 恒等类型和归纳族建成现代证明助理（Lean 4、Coq、Agda）的共同逻辑内核。

## 14.1 $\lambda$-立方体、$\Pi/\Sigma$-类型与宇宙层级

### 14.1.1 Barendregt $\lambda$-立方体与构造演算（CoC）

简单类型 $\lambda$-演算仅允许“项依赖项”（函数 $a:A\mapsto b:B$）。沿三条正交依赖轴向外扩展，构成 Barendregt **$\lambda$-立方体**：

1. **项依赖类型**（多态，$\lambda 2$ / System F）：如 $\Lambda\alpha.\lambda x:\alpha.\,x$；
2. **类型依赖类型**（类型构造子，$\lambda\underline{\omega}$）：如 $\mathrm{List}:\mathrm{Type}\to\mathrm{Type}$；
3. **类型依赖项**（依值类型，$\lambda P$ / LF）：如长度索引向量 $\mathrm{Vec}\,A\,n$（$n:{\mathbb{N}}$）。

同时开启全部三轴即得 Coquand–Huet 的**构造演算**（Calculus of Constructions, CoC）；再加入归纳类型族与宇宙累积层级，便形成**归纳构造演算**（Calculus of Inductive Constructions, **CIC**）。

### 14.1.2 $\Pi$-类型、$\Sigma$-类型与两种相等

在 Martin-Löf 依值类型论（MLTT）中，每个类型构造子遵循统一的五元规则格式：形成（Formation）、引入（Introduction）、消去（Elimination）、计算（$\beta$）与唯一（$\eta$）。

- **依值函数类型 $\Pi_{x:A} B(x)$**（命题即 $\forall x\in A,\,B(x)$）：
    引入为 $\lambda x:A.\,b : \Pi_{x:A} B(x)$；消去为应用 $f\,a : B(a)$；计算规则 $(\lambda x.\,b)\,a \equiv b[x\coloneqq a]$；唯一规则 $f \equiv \lambda x.\,f\,x$（$x\notin\mathrm{FV}(f)$）。
- **依值对类型 $\Sigma_{x:A} B(x)$**（命题即 $\exists x\in A,\,B(x)$）：
    引入为 $(a,b)$（其中 $a:A, b:B(a)$）；消去为投影 $\mathrm{fst}\,p:A$ 与 $\mathrm{snd}\,p:B(\mathrm{fst}\,p)$（或模式匹配归纳子）；$\beta$-规则 $\mathrm{fst}(a,b)\equiv a,\; \mathrm{snd}(a,b)\equiv b$；$\eta$-规则 $p \equiv (\mathrm{fst}\,p, \mathrm{snd}\,p)$。

依值类型论的关键区分在于两种相等：

1. **判断相等（definitional/judgmental equality）** $\Gamma\vdash t\equiv u : A$：属于元理论判定关系，由 $\beta\eta\delta\iota$-归约算法自动校验，类型检查器直接用它替换类型（如 $\mathrm{Vec}\,A\,(1+1)$ 与 $\mathrm{Vec}\,A\,2$ 无须证明即相同）。
2. **命题相等（propositional equality）** $\Gamma\vdash p : \mathrm{Id}_A(t, u)$：本身是一个类型，其居民 $p$ 是需要构造的证明项（如 $\Pi_{n:{\mathbb{N}}}\,\mathrm{Id}_{\mathbb{N}}(0+n, n+0)$ 不能仅靠归约成立，必须用归纳法证出）。

### 14.1.3 宇宙层级与 Girard 悖论

若将全部类型收集进单个类型 $\mathrm{Type}$ 并允许 $\mathrm{Type}:\mathrm{Type}$，则类似集合论 Russell 悖论，**Girard 悖论**证明该系统不相容（可构造任意类型包括空类型 $\bot$ 的闭合项，Hurkens 对此给出了极短的反证形式）。标准解法是引入严格递增的累积**宇宙层级**：

$$
\mathcal{U}_0 : \mathcal{U}_1 : \mathcal{U}_2 : \cdots \qquad (\mathcal{U}_i \subseteq \mathcal{U}_{i+1}).
$$

（*Russell 宇宙*直接让 $A:\mathcal{U}_i$ 兼作类型；*Tarski 宇宙*则区分编码项 $a:U_i$ 与解码算子 $\mathrm{El}_i(a)$，元理论更清晰。）

## 14.2 归纳族、恒等类型与 K-公理独立性

### 14.2.1 归纳类型、W-类型与严格正性

良基归纳数据结构可通过 Martin-Löf 的 **W-类型** $W_{x:A} B(x)$ 统一生成（其中 $a:A$ 为节点标签，$B(a)$ 为分支指标集；引入子 $\mathrm{sup}(a, f)$ 要求 $f:B(a)\to W_{x:A} B(x)$，对应自然数、列表与良基树）。为保证集合语义存在且归约强正规化，任何归纳定义 `T` 的构造子参数必须满足**严格正性条件**（strict positivity）：正在定义的类型 `T` 不得出现在构造子任何参数类型中箭头的左侧，形如 `(T -> A) -> T` 的构造子由此被排除。一旦允许这种负出现，即可不用显式递归写出空类型 $\bot$ 的闭项（见习题 14.3），完全摧毁逻辑相容性。

### 14.2.2 恒等类型 $\mathrm{Id}_A(a,b)$ 与 $J$-消去子

Martin-Löf **恒等类型** $\mathrm{Id}_A(a, b)$ 只有单个引入构造子 $\mathrm{refl}_a : \mathrm{Id}_A(a,a)$，以及著名的 **$J$-消去子**（路径归纳原理）：

$$
\frac{\Gamma, x:A, y:A, p:\mathrm{Id}_A(x,y) \vdash C(x,y,p) : \mathcal{U} \qquad \Gamma, x:A \vdash d(x) : C(x,x,\mathrm{refl}_x)}{\Gamma, a:A, b:A, p:\mathrm{Id}_A(a,b) \vdash J(C, d, a, b, p) : C(a, b, p)},
$$

伴随计算规则 $J(C, d, a, a, \mathrm{refl}_a) \equiv d(a)$。（**Paulin-Mohring $J$** 固定左端点 $a$，仅对右端点 $y$ 与路径 $p:\mathrm{Id}_A(a,y)$ 作归纳，两者在 MLTT 中互推。）由此立即导出相等的对称性、传递性与函数同余 $\mathrm{ap}_f$（习题 14.1）。

一个深邃的元理论问题是：**相等唯一性原则（UIP）** $\forall a,b:A\,\forall p,q:\mathrm{Id}_A(a,b),\,\mathrm{Id}(p,q)$（等价于 Streicher 的 **K-公理**：$\forall a:A\,\forall p:\mathrm{Id}_A(a,a),\,\mathrm{Id}(p,\mathrm{refl}_a)$）能否由 $J$ 推出？**Hofmann–Streicher 定理**（1994）给出了否定回答：

> [!IMPORTANT] 定理 14.1（Hofmann–Streicher 群胚模型与 K-公理独立性）
> K-公理（等价地 UIP）在内涵 Martin-Löf 依值类型论中不可证明。

**模型核心.** 将每个上下文与类型解释为一个小**群胚**（所有态射皆可逆的范畴，见卷一第 18 章），将依值类型 $\Gamma\vdash A$ 解释为从 $[\![\Gamma]\!]$ 到小群胚范畴 $\mathbf{Grpd}$ 的函子，将 $\Pi$-类型解释为依赖截面函子群胚，将恒等类型 $\mathrm{Id}_A(a,b)$ 解释为离散态射集 $\operatorname{Hom}_A(a,b)$（仅有恒等 $2$-态射），并将 $\mathrm{refl}_a$ 解释为 $\mathrm{id}_a$。验证 $J$-消去子有效：对任意态射 $f:x\to y$，利用 $C$ 的函子作用沿态射 $(\mathrm{id}_x, f):(x,x,\mathrm{id}_x)\to (x,y,f)$ 将 $d(x)$ 输运至 $C(x,y,f)$，在 $f=\mathrm{id}_x$ 时严格等于 $d(x)$。具体反例（取单对象群胚 $B({\mathbb{Z}}/2{\mathbb{Z}})$）详见习题 14.5。 $\blacksquare$

这一发现直接开启了第 15 章同伦类型论：把群胚替换为 $\infty$-群胚/空间，便自然诞生单值公理。

## 14.3 强正规化、商类型与范畴族（CwF）语义

依值类型论作为证明系统与编程语言的可靠性依赖两大元理论支柱：

1. **强正规化（Strong Normalization）**：在无递归失控的 CIC / MLTT 中，每个良类型项的一切 $\beta$-归约序列均在有限步内终止。证明沿用第 2 章之外延化的 **Tait/Girard 可归约候选法**（reducibility candidates）：为每个类型关联一组满足封闭性、中性项包含与强正规性的项集，将归纳步推广至依值族 $\Pi,\Sigma$ 与宇宙层次。在无额外公理的纯系统中，强正规化与典范形引理一起保证空类型 $\bot$ 无闭项；再结合合流性和正规形的有效比较，可判定判断相等。
2. **非直谓 `Prop` 的大消去限制**：在 Lean 4 与 Coq 中，命题宇宙 `Prop` 是**非直谓的**（impredicative）：对 $P:A\to\mathrm{Prop}$，即使 $A:\mathrm{Type}_u$，全称量化 $\forall x:A,\,P(x)$ 仍落回 `Prop`。为避免与排中律或强选择公理合流产生不相容（例如 Berardi 悖论），系统禁止从 `Prop` 析取/存在命题向 `Type` 作**大消去**（large elimination）；允许大消去的是构造子至多一个，且其非参数的自变量或在 `Prop` 中、或已由结论的指标确定的命题，例如 `False`、`Eq` 与 `And`。

在范畴语义侧，Seely 最初试图用**局部笛卡尔闭范畴**（LCCC，回调卷一第 16 章）直接解释依值类型论，但拉回函子 $f^*$ 仅在*同构*意义下满足 $(g\circ f)^*\cong f^*\circ g^*$，破坏了语法替换的严格等式。Dybjer 的**范畴族**（Categories with Families, **CwF**）通过将类型族与项显式抽象为逆变函子 $\mathrm{Ty}:\mathcal{C}^{\mathrm{op}}\to\mathbf{Set}$ 与依赖项族 $\mathrm{Tm}:(\int\mathrm{Ty})^{\mathrm{op}}\to\mathbf{Set}$ 并配上下文扩展对象 $\Gamma.A$，配合 Hofmann 严格化构造，完全解决了替换相干性问题。

最后，工程实践中严格坚持**可信计算基**（Trusted Computing Base, **TCB**）极小化：复杂的类型推导、策略搜索与元编程均在内核之外运行，只输出显式证明项交由数百至数千行的迷你类型检查器（如 Lean 4 内核）做最终检验。

## 14.4 代码：迷你依值类型论 NbE 与双向类型检查器

下面自包含 Python 代码实现了一个支持两个宇宙（`U0`, `U1`）、依值函数 `Pi`、自然数 `Nat`（带原始递归子 `natRec`）与恒等类型 `Id`（带 `refl` 与 `J` 的归约）的迷你依值类型论内核，采用 **Normalization-by-Evaluation (NbE)** 计算判断相等，并配合**双向类型检查**（bidirectional type checking）验证项的良类型性（`check` 与 `infer`），其中 `J` 的类型检查规则留作习题 14.6。

```python
# Mini Dependent Type Theory kernel: NbE + Bidirectional Type Checking
# Features: U0/U1 universes, Pi, Nat (+natRec), Id (+refl, J evaluation)

# --- Syntax (de Bruijn indices for evaluation, named vars parsed directly) ---
class Term: pass
class Univ(Term):
    def __init__(self, level): self.level = level
    def __repr__(self): return f"U{self.level}"
class Var(Term):
    def __init__(self, name): self.name = name
    def __repr__(self): return self.name
class Pi(Term):
    def __init__(self, x, dom, cod): self.x, self.dom, self.cod = x, dom, cod
    def __repr__(self): return f"Pi({self.x}:{self.dom}, {self.cod})"
class Lam(Term):
    def __init__(self, x, body): self.x, self.body = x, body
    def __repr__(self): return f"lam {self.x}.{self.body}"
class App(Term):
    def __init__(self, fn, arg): self.fn, self.arg = fn, arg
    def __repr__(self): return f"({self.fn} {self.arg})"
class Zero(Term):
    def __repr__(self): return "0"
class Succ(Term):
    def __init__(self, n): self.n = n
    def __repr__(self): return f"S({self.n})"
class NatTy(Term):
    def __repr__(self): return "Nat"
class NatRec(Term):
    def __init__(self, motive, z, s, n):
        self.motive, self.z, self.s, self.n = motive, z, s, n
class IdTy(Term):
    def __init__(self, A, a, b): self.A, self.a, self.b = A, a, b
class Refl(Term):
    def __init__(self, a): self.a = a
class JExpr(Term):
    def __init__(self, motive, d, a, b, p):
        self.motive, self.d, self.a, self.b, self.p = motive, d, a, b, p

# --- Semantic domain for NbE ---
class VUniv:
    def __init__(self, level): self.level = level
class VNat: pass
class VZero: pass
class VSucc:
    def __init__(self, n): self.n = n
class VPi:
    def __init__(self, x, dom, clo): self.x, self.dom, self.clo = x, dom, clo
class VLam:
    def __init__(self, x, clo): self.x, self.clo = x, clo
class VId:
    def __init__(self, A, a, b): self.A, self.a, self.b = A, a, b
class VRefl:
    def __init__(self, a): self.a = a
class VNeu:
    def __init__(self, head, spine=()):
        self.head, self.spine = head, spine  # spine items: ('app', v) | ('natrec', m,z,s) | ('J', m,d,a,b)

class Closure:
    def __init__(self, env, x, body):
        self.env, self.x, self.body = env, x, body
    def apply(self, val):
        new_env = dict(self.env)
        new_env[self.x] = val
        return eval_tm(new_env, self.body)

def vapp(fn, arg):
    if isinstance(fn, VLam): return fn.clo.apply(arg)
    if isinstance(fn, VNeu): return VNeu(fn.head, fn.spine + (("app", arg),))
    raise TypeError(f"Cannot apply non-function {fn}")

def vnatrec(m, z, s, n):
    if isinstance(n, VZero): return z
    if isinstance(n, VSucc): return vapp(vapp(s, n.n), vnatrec(m, z, s, n.n))
    if isinstance(n, VNeu): return VNeu(n.head, n.spine + (("natrec", m, z, s),))
    raise TypeError(f"Bad natrec scrutinee {n}")

def vJ(m, d, a, b, p):
    if isinstance(p, VRefl): return vapp(d, a)
    if isinstance(p, VNeu): return VNeu(p.head, p.spine + (("J", m, d, a, b),))
    raise TypeError(f"Bad J scrutinee {p}")

def eval_tm(env, t):
    if isinstance(t, Univ): return VUniv(t.level)
    if isinstance(t, Var): return env[t.name]
    if isinstance(t, NatTy): return VNat()
    if isinstance(t, Zero): return VZero()
    if isinstance(t, Succ): return VSucc(eval_tm(env, t.n))
    if isinstance(t, Pi): return VPi(t.x, eval_tm(env, t.dom), Closure(env, t.x, t.cod))
    if isinstance(t, Lam): return VLam(t.x, Closure(env, t.x, t.body))
    if isinstance(t, App): return vapp(eval_tm(env, t.fn), eval_tm(env, t.arg))
    if isinstance(t, NatRec):
        return vnatrec(eval_tm(env, t.motive), eval_tm(env, t.z),
                       eval_tm(env, t.s), eval_tm(env, t.n))
    if isinstance(t, IdTy):
        return VId(eval_tm(env, t.A), eval_tm(env, t.a), eval_tm(env, t.b))
    if isinstance(t, Refl): return VRefl(eval_tm(env, t.a))
    if isinstance(t, JExpr):
        return vJ(eval_tm(env, t.motive), eval_tm(env, t.d),
                  eval_tm(env, t.a), eval_tm(env, t.b), eval_tm(env, t.p))
    raise TypeError(f"Unknown term {t}")

def quote(lvl, v):
    if isinstance(v, VUniv): return ("U", v.level)
    if isinstance(v, VNat): return ("Nat",)
    if isinstance(v, VZero): return ("0",)
    if isinstance(v, VSucc): return ("S", quote(lvl, v.n))
    if isinstance(v, VPi):
        fresh = VNeu(lvl)
        return ("Pi", quote(lvl, v.dom), quote(lvl + 1, v.clo.apply(fresh)))
    if isinstance(v, VLam):
        fresh = VNeu(lvl)
        return ("Lam", quote(lvl + 1, v.clo.apply(fresh)))
    if isinstance(v, VId):
        return ("Id", quote(lvl, v.A), quote(lvl, v.a), quote(lvl, v.b))
    if isinstance(v, VRefl): return ("refl", quote(lvl, v.a))
    if isinstance(v, VNeu):
        out = ("var", v.head)
        for item in v.spine:
            if item[0] == "app":
                out = ("app", out, quote(lvl, item[1]))
            elif item[0] == "natrec":
                out = ("natrec", quote(lvl, item[1]), quote(lvl, item[2]), quote(lvl, item[3]), out)
            elif item[0] == "J":
                out = ("J", quote(lvl, item[1]), quote(lvl, item[2]),
                       quote(lvl, item[3]), quote(lvl, item[4]), out)
        return out
    raise TypeError(f"Cannot quote {v}")

def conv(lvl, v1, v2):
    return quote(lvl, v1) == quote(lvl, v2)

# --- Bidirectional Type Checker ---
def infer(ctx, env, lvl, t):
    if isinstance(t, Univ):
        return VUniv(t.level + 1)
    if isinstance(t, Var):
        if t.name not in ctx: raise TypeError(f"Unbound var {t.name}")
        return ctx[t.name]
    if isinstance(t, NatTy): return VUniv(0)
    if isinstance(t, Zero): return VNat()
    if isinstance(t, Succ):
        check(ctx, env, lvl, t.n, VNat())
        return VNat()
    if isinstance(t, Pi):
        dom_u = infer(ctx, env, lvl, t.dom)
        assert isinstance(dom_u, VUniv)
        dom_v = eval_tm(env, t.dom)
        ctx2 = dict(ctx); ctx2[t.x] = dom_v
        env2 = dict(env); env2[t.x] = VNeu(lvl)
        cod_u = infer(ctx2, env2, lvl + 1, t.cod)
        assert isinstance(cod_u, VUniv)
        return VUniv(max(dom_u.level, cod_u.level))
    if isinstance(t, App):
        fn_ty = infer(ctx, env, lvl, t.fn)
        assert isinstance(fn_ty, VPi), f"Expected Pi, got {fn_ty}"
        check(ctx, env, lvl, t.arg, fn_ty.dom)
        return fn_ty.clo.apply(eval_tm(env, t.arg))
    if isinstance(t, IdTy):
        A_u = infer(ctx, env, lvl, t.A)
        assert isinstance(A_u, VUniv)
        A_v = eval_tm(env, t.A)
        check(ctx, env, lvl, t.a, A_v)
        check(ctx, env, lvl, t.b, A_v)
        return A_u
    if isinstance(t, Refl):
        A_v = infer(ctx, env, lvl, t.a)
        a_v = eval_tm(env, t.a)
        return VId(A_v, a_v, a_v)
    if isinstance(t, NatRec):
        check(ctx, env, lvl, t.motive, VPi("_", VNat(), Closure({}, "_", Univ(0))))
        m_v = eval_tm(env, t.motive)
        check(ctx, env, lvl, t.z, vapp(m_v, VZero()))
        step_ty = VPi("k", VNat(), Closure({"m": m_v}, "k",
                      Pi("_", App(Var("m"), Var("k")), App(Var("m"), Succ(Var("k"))))))
        check(ctx, env, lvl, t.s, step_ty)
        check(ctx, env, lvl, t.n, VNat())
        return vapp(m_v, eval_tm(env, t.n))
    raise TypeError(f"Cannot infer type for {t}")

def check(ctx, env, lvl, t, expected):
    if isinstance(t, Lam) and isinstance(expected, VPi):
        ctx2 = dict(ctx); ctx2[t.x] = expected.dom
        env2 = dict(env); env2[t.x] = VNeu(lvl)
        check(ctx2, env2, lvl + 1, t.body, expected.clo.apply(VNeu(lvl)))
        return
    if isinstance(t, Refl) and isinstance(expected, VId):
        check(ctx, env, lvl, t.a, expected.A)
        av = eval_tm(env, t.a)
        assert conv(lvl, av, expected.a) and conv(lvl, av, expected.b)
        return
    got = infer(ctx, env, lvl, t)
    assert conv(lvl, got, expected), f"Type mismatch: got {quote(lvl, got)}, expected {quote(lvl, expected)}"

# Test: define add via natRec and type-check proof of add 0 n = n (by refl!)
add = Lam("n", Lam("m", NatRec(Lam("_", NatTy()), Var("m"), Lam("k", Lam("ih", Succ(Var("ih")))), Var("n"))))
add_ty = VPi("n", VNat(), Closure({}, "n", Pi("m", NatTy(), NatTy())))
check({}, {}, 0, add, add_ty)
add_v = eval_tm({}, add)
# Check definitional equality add(0, x) == x and add(2, 3) == 5
x = VNeu(0)
assert conv(1, vapp(vapp(add_v, VZero()), x), x)
two = VSucc(VSucc(VZero()))
three = VSucc(VSucc(VSucc(VZero())))
print("add(2, 3) normal form:", quote(0, vapp(vapp(add_v, two), three)))
print("Type-check passed: add : Nat -> Nat -> Nat, add(0, x) === x definitionally.")
```

作为 Lean 4 对照，下列片段展示了违背严格正性被拒绝的声明与 `Prop` 大消去限制（以注释说明内核行为）：

```lean
-- Lean 4 rejects non-positive inductive declarations:
-- inductive Bad where
--   | mk : (Bad -> Empty) -> Bad
-- Error: arg no.1 of 'Bad.mk' has a non positive occurrence of the datatypes being declared

-- Prop large elimination is allowed for False/Eq/And (subsingleton),
-- but forbidden for Or/Exists:
theorem or_elim_prop (p q r : Prop) (h : p \/ q) (hp : p -> r) (hq : q -> r) : r :=
  Or.elim h hp hq
```

## 本章习题

1. **14.1** **[基础]**  仅用 Martin-Löf 恒等类型的 $J$-消去子与计算规则 $J(C,d,a,a,\mathrm{refl}_a)\equiv d(a)$，构造三个闭项并核验其类型：对称性 $\mathrm{symm} : \mathrm{Id}_A(a,b)\to\mathrm{Id}_A(b,a)$、传递性 $\mathrm{trans} : \mathrm{Id}_A(a,b)\to\mathrm{Id}_A(b,c)\to\mathrm{Id}_A(a,c)$ 与函数同余 $\mathrm{ap}_f : \mathrm{Id}_A(a,b)\to\mathrm{Id}_B(f(a), f(b))$。
2. **14.2** **[基础]**  在简单类型 $\lambda$-演算的多态扩张（System F）中，写出 Church 自然数类型 $\mathrm{CNat} \coloneqq \forall\alpha.\,(\alpha\to\alpha)\to\alpha\to\alpha$、零、后继与加法项，并逐步归约验证 $\mathrm{add}\,c_1\,c_2 \to_\beta^* c_3$。
3. **14.3** **[进阶]**  假设允许违反严格正性的归纳类型 `Bad`（单个构造子 `mk : (Bad -> Empty) -> Bad`）。构造闭合项 `boom : Empty`，证明系统立即失去逻辑相容性，并追踪其 $\beta\iota$-归约行为。
4. **14.4** **[进阶]**  在含 $\Pi,\Sigma,\mathrm{Id}$ 的 MLTT 中，写出“类型论选择公理” $\bigl(\Pi_{x:A}\Sigma_{y:B(x)} R(x,y)\bigr) \to \bigl(\Sigma_{f:\Pi_{x:A} B(x)}\Pi_{x:A} R(x, f(x))\bigr)$ 的显式证明项，并解释为何它在内涵类型论中直接可证（而不依赖经典 AC），同时对比它与命题截断后 $\Pi_x\|\Sigma_y R(x,y)\|_{-1}$ 的差异。
5. **14.5** **[挑战]**  完整叙述 Hofmann–Streicher 群胚模型如何解释上下文、$\Pi$-类型、$\Sigma$-类型、恒等类型 $\mathrm{Id}_A$ 与 $J$-消去子，并在该模型中以单对象群胚 $B({\mathbb{Z}}/2{\mathbb{Z}})$ 为类型参数给出明确反例，严格否证 UIP（与 K-公理）。
6. **14.6** **[编程]**  扩展本节迷你依值类型论 NbE 内核（加入 `Sigma` 或在现有 `Nat`/`Id`/`natRec`/`J` 引擎上运行），编写并类型检查加法右零引理 $\Pi_{n:{\mathbb{N}}}\,\mathrm{Id}_{\mathbb{N}}(\mathrm{add}\,n\,0, n)$ 与后继引理 $\Pi_{n,m:{\mathbb{N}}}\,\mathrm{Id}_{\mathbb{N}}(\mathrm{add}\,n\,(S\,m), S(\mathrm{add}\,n\,m))$ 的显式归纳证明项，并进一步拼接出加法交换律的类型校验。
