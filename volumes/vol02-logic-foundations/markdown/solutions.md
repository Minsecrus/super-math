# 配套习题全解（第 1–16 章）

## 第 1 章\quad一阶逻辑、证明论、SMT 与 Gödel 不完备定理

### 1.1

语义蕴含 $\Gamma\models\varphi$ 等价于句子集 $\Gamma\cup\{\neg\varphi\}$ 不存在任何模型（因不存在同时满足 $\Gamma$ 与 $\neg\varphi$ 的结构）。由推论 1.3(1)（紧致性定理）的逆否形式，必存在 $\Gamma\cup\{\neg\varphi\}$ 的某个有限子集不可满足。取该有限子集删去 $\neg\varphi$ 后剩余的部分记为有限集 $\Gamma_0\subseteq\Gamma$，则 $\Gamma_0\cup\{\neg\varphi\}$ 仍不可满足，此即等价于 $\Gamma_0\models\varphi$。

### 1.2

(1) 反设存在一阶句子集 $\Sigma$ 使其模型恰好为全体有限结构。对每个整数 $n\ge 2$，构造“论域至少含 $n$ 个元素”的一阶句子

$$
\lambda_n \coloneqq \exists x_1\cdots\exists x_n \bigwedge_{1\le i<j\le n} (x_i\neq x_j).
$$

考虑句子集 $\Gamma\coloneqq\Sigma\cup\{\lambda_n : n\ge 2\}$。对 $\Gamma$ 的任意有限子集 $\Gamma_0$，设其中出现的 $\lambda_n$ 最大下标为 $N$，则任意大小 $\ge N$ 的有限结构既满足 $\Sigma$ 又满足全部 $\lambda_n\in\Gamma_0$。由紧致性定理，$\Gamma$ 存在模型 $\mathcal{M}$；但 $\mathcal{M}$ 满足所有 $\lambda_n$ 从而论域必无限，与 $\mathcal{M}\models\Sigma$ 推出 $\mathcal{M}$ 有限矛盾。

(2) 在图论语言 $\mathcal{L}=\{E\}$ 中，反设句子集 $\Sigma$ 恰好刻画全体连通无向图。添加两个新常元 $a,b$，对每个 $n\ge 1$ 写出断言“$a$ 与 $b$ 间不存在长恰为 $n$ 的路径”的一阶句子

$$
\delta_n \coloneqq \neg\exists v_1\cdots\exists v_{n-1}\bigl(E(a,v_1)\land E(v_1,v_2)\land\cdots\land E(v_{n-1},b)\bigr),
$$

（$\delta_0$ 取 $a\neq b$，$\delta_1$ 取 $\neg E(a,b)$）。令 $\Gamma\coloneqq\Sigma\cup\{\delta_n : n\ge 0\}$。任意有限子集 $\Gamma_0$ 仅含至多到 $N$ 的 $\delta_n$，在长为 $N+1$ 的有限路径图（它是连通图故满足 $\Sigma$）中将 $a,b$ 解释为两端点即可满足 $\Gamma_0$。由紧致性，$\Gamma$ 存在模型 $G$；在 $G$ 中 $a^G$ 与 $b^G$ 间无任何有限长路径，故 $G$ 不连通，与 $G\models\Sigma$ 矛盾。

### 1.3

(1) 将不等式 $2x+y\ge 3$ 与 $x\le z$ 改写为 $3-y\le 2x\le 2z$。存在整数 $x\in{\mathbb{Z}}$ 满足该夹逼条件当且仅当区间 $[3-y,\,2z]$ 内至少包含一个偶数：

- 若 $3-y$ 为偶数（即 $2\mid (y-1)$，等价于 $\neg(2\mid y)$），只需区间非空即 $3-y\le 2z$；
- 若 $3-y$ 为奇数（即 $2\mid y$），区间内最小偶数为 $4-y$，故需 $4-y\le 2z$。

因此精确的无量词等价公式为

$$
\bigl(\neg(2\mid y)\land 3-y\le 2z\bigr)
  \;\lor\;
  \bigl((2\mid y)\land 4-y\le 2z\bigr).
$$

(2) 在实闭域中，$x^2+bx+c=0$ 存在实根当且仅当判别式 $\Delta\coloneqq b^2-4c\ge 0$，两实根为 $r_1\le r_2$，满足韦达关系 $r_1+r_2=-b$ 与 $r_1 r_2=c$。至少有一个正根等价于最大根 $r_2=\frac{-b+\sqrt{\Delta}}{2}>0$，即 $\sqrt{\Delta}>b$：

- 当 $b<0$ 时，$\sqrt{\Delta}\ge 0 > b$ 自动成立，故只需 $\Delta\ge 0$；
- 当 $b\ge 0$ 时，$\sqrt{\Delta}>b \iff \Delta > b^2 \iff b^2-4c > b^2 \iff c < 0$（此时自动有 $\Delta = b^2-4c > 0$）。

合并两情形，得完全无量词等价公式：

$$
(c < 0) \;\lor\; \bigl(b < 0 \land b^2 - 4c \ge 0\bigr).
$$

### 1.4

将可数顶点集排为序列 $V=\{v_1,v_2,v_3,\dots\}$，记前缀导出子图 $G_m\coloneqq G[\{v_1,\dots,v_m\}]$（$m\ge 0$，约定 $G_0$ 为空图）。构造一棵有根着色树 $\mathcal{T}$：第 $m$ 层节点全体为 $G_m$ 的所有合法 $k$-着色映射 $c:\{v_1,\dots,v_m\}\to[k]$（第 $0$ 层仅有唯一根节点——空映射 $\varnothing$）；若 $m\ge 1$，将第 $m$ 层着色 $c$ 的父节点定义为其在前缀 $\{v_1,\dots,v_{m-1}\}$ 上的限制 $c|_{\{v_1,\dots,v_{m-1}\}}$（显为 $G_{m-1}$ 的合法着色）。

验证 König 无穷树引理的两条前提：(a) 树 $\mathcal{T}$ 含无穷多节点，因假设每个有限子图 $G_m$ 都至少有 $1$ 个合法 $k$-着色，故每一层 $m\ge 0$ 皆非空；(b) 树 $\mathcal{T}$ 有限分支，因每个第 $m$ 层节点扩展至 $v_{m+1}$ 时至多有 $k$ 种颜色可选，从而至多有 $k$ 个孩子。由 König 引理（从根节点出发递归选取具有无穷多后代的孩子：若某节点有无穷多后代而有限个孩子全只有有限后代，则总后代数有限，矛盾），$\mathcal{T}$ 必含一条无穷路径 $\varnothing = c_0 \subset c_1 \subset c_2 \subset \cdots$。

令 $c^* \coloneqq \bigcup_{m\ge 0} c_m : V\to[k]$。由于相邻着色互为扩张，$c^*$ 是良定义的全局着色；对任意边 $v_i v_j\in E$，取 $m=\max(i,j)$，则 $c^*(v_i)=c_m(v_i)\neq c_m(v_j)=c^*(v_j)$，故 $c^*$ 确为 $G$ 的合法 $k$-着色。

### 1.5

(1) 设 $T\vdash H\leftrightarrow\Box H$，特别地其反向蕴含为 $T\vdash\Box H\to H$。直接对句子 $\varphi\coloneqq H$ 调用定理 1.22(1)（Löb 定理），立即推出 $T\vdash H$。（可见与不可证的 Gödel 句 $G\leftrightarrow\neg\Box G$ 相反，“断言自身可证”的 Henkin 句恰是可证定理。）

(2) 考察 $\bot$ 的否定 $\neg\bot$（即 $0\neq S(0)$，恰为 Robinson $Q$ 的公理之一），它是 $T$ 的定理。取 $\neg\bot$ 的一个固定 $T$-证明编码 $q_0\in{\mathbb{N}}$，则由 $\mathrm{Prf}_T$ 的表示性有 $T\vdash \mathrm{Prf}_T(\overline{q_0},\overline{\ulcorner\neg\bot\urcorner})$。又因 $T$ 一致，对每个有限自然数 $k<q_0$，$k$ 都不是 $\bot$ 的证明编码，故 $T\vdash\neg\mathrm{Prf}_T(\overline{k},\overline{\ulcorner\bot\urcorner})$，合并得 $T\vdash\forall y<\overline{q_0}\,\neg\mathrm{Prf}_T(y,\overline{\ulcorner\bot\urcorner})$。正如定理 1.21 第二步那样，对任意 $y$ 分 $y<\overline{q_0}$ 与 $\overline{q_0}\le y$ 两种情形：前者否决 $\mathrm{Prf}_T(y,\overline{\ulcorner\bot\urcorner})$，后者由 $z=\overline{q_0}\le y$ 否决 $\forall z\le y\,\neg\mathrm{Prf}_T(z,\overline{\ulcorner\neg\bot\urcorner})$。因此

$$
T \vdash \neg\exists y\,\Bigl(\mathrm{Prf}_T(y,\overline{\ulcorner\bot\urcorner})
  \land \forall z\le y\,\neg\mathrm{Prf}_T(z,\overline{\ulcorner\neg\bot\urcorner})\Bigr),
$$

即 $T\vdash \neg\mathrm{Prov}_T^R(\overline{\ulcorner\bot\urcorner})$。记 $\Box^R\varphi\coloneqq\mathrm{Prov}_T^R(\overline{\ulcorner\varphi\urcorner})$。先验证条件 **(D1)** 仍对 $\Box^R$ 成立：若 $T\vdash\varphi$，取 $\varphi$ 的一个形式证明编码 $p\in{\mathbb{N}}$，由 $\mathrm{Prf}_T$ 的表示性有 $T\vdash\mathrm{Prf}_T(\overline{p},\overline{\ulcorner\varphi\urcorner})$；又因 $T$ 一致，对所有 $k\le p$ 均有 $k$ 不是 $\neg\varphi$ 的证明编码，故 $T\vdash\forall z\le\overline{p}\,\neg\mathrm{Prf}_T(z,\overline{\ulcorner\neg\varphi\urcorner})$，由此存在引入即得 $T\vdash\Box^R\varphi$，推理与定理 1.21 第一步完全一致。注意定理 1.22 的证明仅依赖对角引理与三条可导性条件 (D1)–(D3)。若 **(D2)** 与 **(D3)** 同时对 $\Box^R$ 成立，则结合已证的 (D1) 与 $T\vdash\neg\Box^R\bot$，套用定理 1.22 便会导出 $T\vdash\bot$，与 $T$ 一致性矛盾。因此对 Rosser 谓词 $\Box^R$ 而言，(D2) 与 (D3) 至少有一条必然失效，故 $T\vdash\neg\Box^R\bot$ 与第二不完备定理毫无矛盾；特别地，在不固定具体编码方案的抽象表示下，该反证确立的是 $\neg(\mathrm{D2}\land\mathrm{D3})$ 而非两者各自必败，而在标准编码下 (D2) 因拼接证明后无法排除中间插入否定证明而典型失效。

### 1.6

四项任务总耗时 $2+3+2+2=9$，显然单机非抢占调度在 $M=8$ 内绝无解，而在 $M=9$ 时须无空闲连续排布（例如 $t_0=0, t_1=2, t_2=5, t_3=7$）。引入基准点 $r$（固定 $t_{\mathrm{ref}}=0$），每条界约束写成 $r-t_i\le 0$ 与 $t_i-r\le M-d_i$，优先约束写成 $t_0-t_1\le -2$、$t_0-t_2\le -2$，每对任务 $(i,j)$ 加入不重叠析取子句 $(t_i-t_j\le -d_i)\lor(t_j-t_i\le -d_j)$。纯标准库 Python 实现与实测如下：

```python
def unit_prop(clauses, assign):
    changed = True
    while changed:
        changed = False
        for cl in clauses:
            un, sat = [], False
            for lit in cl:
                v = abs(lit)
                if v in assign:
                    if assign[v] == (lit > 0):
                        sat = True; break
                else:
                    un.append(lit)
            if sat: continue
            if not un: return False
            if len(un) == 1:
                assign[abs(un[0])] = (un[0] > 0)
                changed = True
    return True

def idl_check(atoms, assign):
    edges, vs = [], set()
    for v, val in assign.items():
        x, y, c = atoms[v]
        vs.add(x); vs.add(y)
        edges.append((y, x, c, v) if val
                     else (x, y, -c - 1, -v))
    if not vs:
        return True, {}
    vs = sorted(vs)
    dist = {u: 0 for u in vs}
    par = {u: None for u in vs}
    for _ in range(len(vs)):
        last = None
        for u, w, wt, lit in edges:
            if dist[u] + wt < dist[w]:
                dist[w] = dist[u] + wt
                par[w] = (u, lit); last = w
        if last is None:
            return True, dist
    cur = last
    for _ in range(len(vs)): cur = par[cur][0]
    cyc, node = [], cur
    while True:
        prev, lit = par[node]
        cyc.append(lit); node = prev
        if node == cur: break
    return False, cyc

def solve_schedule(makespan):
    dur = [2, 3, 2, 2]
    atoms, clauses = {}, []
    def add_atom(x, y, c):
        vid = len(atoms) + 1
        atoms[vid] = (x, y, c)
        return vid
    # 边界约束: $0 \le t_i \le M - d_i$
    for i, d in enumerate(dur):
        clauses.append([add_atom("r", f"t{i}", 0)])
        clauses.append([add_atom(f"t{i}", "r", makespan - d)])
    # 优先约束: t0 + 2 <= t1, t0 + 2 <= t2
    clauses.append([add_atom("t0", "t1", -2)])
    clauses.append([add_atom("t0", "t2", -2)])
    # 单机两两不重叠析取子句
    for i in range(4):
        for j in range(i + 1, 4):
            a = add_atom(f"t{i}", f"t{j}", -dur[i])
            b = add_atom(f"t{j}", f"t{i}", -dur[j])
            clauses.append([a, b])
    n_vars, stats = len(atoms), {"lemmas": 0}
    def dfs(assign):
        a = dict(assign)
        if not unit_prop(clauses, a): return None
        ok, info = idl_check(atoms, a)
        if not ok:
            clauses.append([-lit for lit in info])
            stats["lemmas"] += 1
            return None
        if len(a) == n_vars: return info
        v = next(i for i in range(1, n_vars + 1)
                 if i not in a)
        for val in (True, False):
            a2 = dict(a); a2[v] = val
            res = dfs(a2)
            if res is not None: return res
        return None
    mod = dfs({})
    if mod is None:
        return None, stats["lemmas"]
    r0 = mod["r"]
    sched = [mod[f"t{i}"] - r0 for i in range(4)]
    # 核验优先与无重叠合法性
    assert sched[0] + 2 <= sched[1]
    assert sched[0] + 2 <= sched[2]
    for i in range(4):
        assert 0 <= sched[i] and sched[i] + dur[i] <= makespan
        for j in range(i + 1, 4):
            assert (sched[i] + dur[i] <= sched[j]
                    or sched[j] + dur[j] <= sched[i])
    return sched, stats["lemmas"]

s8, l8 = solve_schedule(8)
s9, l9 = solve_schedule(9)
assert s8 is None and s9 is not None
print(f"M=8: UNSAT (lemmas={l8})")
print(f"M=9: SAT starts={s9} (lemmas={l9})")
```

**实际运行输出与解读**：

```text
M=8: UNSAT (lemmas=13)
M=9: SAT starts=[0, 2, 5, 7] (lemmas=6)
```

当截止期 $M=8$ 小于总耗时 $9$ 时，`DPLL(T)` 经 $13$ 条负环冲突引理学习自动剪枝全部排列分支，严格判定不可满足；放宽至 $M=9$ 后，求解器学习 $6$ 条负环引理即求得无空闲调度 $t=(0,2,5,7)$（占用区间依次为 $[0,2),[2,5),[5,7),[7,9)$），与全部优先约束、边界与单机互斥断言逐一吻合。
