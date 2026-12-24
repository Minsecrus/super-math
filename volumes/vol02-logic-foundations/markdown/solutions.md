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

即 $T\vdash \neg\mathrm{Prov}_T^R(\overline{\ulcorner\bot\urcorner})$。记 $\Box^R\varphi\coloneqq\mathrm{Prov}_T^R(\overline{\ulcorner\varphi\urcorner})$。先验证条件 **(D1)** 仍对 $\Box^R$ 成立：若 $T\vdash\varphi$，取 $\varphi$ 的一个形式证明编码 $p\in{\mathbb{N}}$，由 $\mathrm{Prf}_T$ 的表示性有 $T\vdash\mathrm{Prf}_T(\overline{p},\overline{\ulcorner\varphi\urcorner})$；又因 $T$ 一致，对所有 $k\le p$ 均有 $k$ 不是 $\neg\varphi$ 的证明编码，故 $T\vdash\forall z\le\overline{p}\,\neg\mathrm{Prf}_T(z,\overline{\ulcorner\neg\varphi\urcorner})$，由此存在引入即得 $T\vdash\Box^R\varphi$，推理与定理 1.21 第一步完全一致。注意定理 1.22 的证明仅依赖对角引理与三条可导性条件 (D1)–(D3)。若 **(D2)** 与 **(D3)** 同时对 $\Box^R$ 成立，则结合已证的 (D1) 与 $T\vdash\neg\Box^R\bot$，套用定理 1.22 便会导出 $T\vdash\bot$，与 $T$ 一致性矛盾。因此对 Rosser 谓词 $\Box^R$ 而言，(D2) 与 (D3) 至少有一条必然失效，故 $T\vdash\neg\Box^R\bot$ 与第二不完备定理毫无矛盾；该反证确立的只是 $\neg(\mathrm{D2}\land\mathrm{D3})$，究竟哪一条失效取决于证明谓词的选取：适当选取，可使 $\Box^R$ 单独满足 (D2)，也可使它单独满足 (D3)。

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

## 第 2 章\quad命题逻辑、自然演绎、矢列演算与切消定理

### 2.1

为无限平面图 $G=(V,E)$ 的每个顶点 $v\in V$ 与每种颜色 $c\in\{1,2,3,4\}$ 引入命题变元 $p_{v,c}$，含义为“顶点 $v$ 涂色 $c$”。构造命题公式集合 $\Gamma$：

1. 对每个 $v\in V$：$\bigvee_{c=1}^4 p_{v,c}$（至少涂一色）；
2. 对每个 $v\in V$ 与 $1\le c < d \le 4$：$\neg(p_{v,c}\land p_{v,d})$（至多涂一色）；
3. 对每条边 $uv\in E$ 与 $c\in\{1,2,3,4\}$：$\neg(p_{u,c}\land p_{v,c})$（相邻异色）。

  任取 $\Gamma$ 的有限子集 $\Gamma_0$。$\Gamma_0$ 中至多出现有限个顶点，记为有限集 $V_0\subseteq V$。诱导子图 $G[V_0]$ 作为平面图的子图仍无交叉嵌入，是有限平面图。由有限四色定理，$G[V_0]$ 存在合法 $4$-着色 $\chi_0:V_0\to\{1,2,3,4\}$。令赋值 $v(p_{u,c})=1 \iff \chi_0(u)=c$（对 $u\notin V_0$ 任意赋值），则 $v$ 满足 $\Gamma_0$ 全部公式。故 $\Gamma$ 有限可满足。由命题紧致性定理（不必假设 $V$ 可数，因 Tychonoff 定理适用任意基数），$\Gamma$ 存在全局模型 $v^*$；按 $\chi(u)=c \iff v^*(p_{u,c})=1$ 读出，即得整张无限平面图 $G$ 的合法 $4$-着色。

### 2.2

**(1) Cut 模拟 `MP`**：设已有推导 $\Rightarrow A$ 与 $\Rightarrow A\to B$。首先从公理 $A\Rightarrow A$ 与 $B\Rightarrow B$ 应用 $(\to\mathrm{L})$ 推出 $A\to B, A\Rightarrow B$；再依次对 $A\to B$ 与 $A$ 施以 Cut：

$$
\frac{\Rightarrow A\to B \qquad \dfrac{\Rightarrow A \qquad \dfrac{A\Rightarrow A \quad B\Rightarrow B}{A\to B, A\Rightarrow B}\;(\to\mathrm{L})}{A\to B\Rightarrow B}\;(\mathrm{Cut})}{\Rightarrow B}\;(\mathrm{Cut}).
$$

  （也可直接利用前提 $A\Rightarrow B$ 与 $\Rightarrow A$ 一步 Cut 得 $\Rightarrow B$。）

  **(2) Peirce 定律的无切 $\mathbf{LK}$ 推导**：注意在以下推导中，关键一步是对右端重复出现的 $P$ 施以**右收缩规则** $(\mathrm{CR})$（这也解释了为何 Peirce 定律在无右收缩/单结论的直觉主义 **LJ** 中不可导）：

$$
\frac{
      \dfrac{
        \dfrac{
          \dfrac{
            \dfrac{P\Rightarrow P}{P\Rightarrow Q, P}\;(\mathrm{WR})
          }{\Rightarrow P\to Q, P}\;(\to\mathrm{R})
          \qquad P\Rightarrow P
        }{(P\to Q)\to P \Rightarrow P, P}\;(\to\mathrm{L})
      }{(P\to Q)\to P \Rightarrow P}\;(\mathrm{CR})
    }{\Rightarrow ((P\to Q)\to P)\to P}\;(\to\mathrm{R}).
$$

  全推导完全无切，仅由两条公理 $P\Rightarrow P$、一次右弱化、一次右收缩与三条蕴含规则组成。

### 2.3

对无切命题 $\mathbf{LK}$ 推导高度作结构归纳（为避免空集，引入真假常量 $\top,\bot$）。设已得无切推导 $\pi$ 导出 $\Gamma\Rightarrow\Delta$，并任给分区 $(\Gamma_1;\Gamma_2 \Rightarrow \Delta_1;\Delta_2)$。记 $V_1=\mathrm{var}(\Gamma_1\cup\Delta_1)$、$V_2=\mathrm{var}(\Gamma_2\cup\Delta_2)$。

- **公理情形 $A\Rightarrow A$**：按两侧 $A$ 的归属有 $4$ 种分区：

- $A;\varnothing \Rightarrow A;\varnothing$：取 $I = \bot$（$\mathrm{var}=\varnothing$；$A\Rightarrow A,\bot$ 与 $\bot\Rightarrow$ 皆可导）；
- $\varnothing;A \Rightarrow \varnothing;A$：取 $I = \top$（$\Rightarrow\top$ 与 $\top,A\Rightarrow A$ 皆可导）；
- $A;\varnothing \Rightarrow \varnothing;A$：取 $I = A$（$A\in V_1\cap V_2$；$A\Rightarrow A$ 与 $A\Rightarrow A$）；
- $\varnothing;A \Rightarrow A;\varnothing$：取 $I = \neg A$（$A\in V_1\cap V_2$；$\Rightarrow A,\neg A$ 与 $\neg A,A\Rightarrow$）。
- **结构规则**：弱化、交换与收缩均不新增变元，直接沿用子推导的插值公式 $I$ 并施以相应结构规则即可。
- **单前提规则**（如 $(\neg\mathrm{L}),(\to\mathrm{R}),(\land\mathrm{L}_i),(\lor\mathrm{R}_i)$）：沿主公式所在分区边原样继承子推导分区，所得插值公式 $I$ 不变且变元集合不扩大；对原规则另一侧重施同一规则即得所需两推导。
- **双前提规则**（以 $(\land\mathrm{R})$ 为例，两前提为 $\Gamma\Rightarrow\Delta',A$ 与 $\Gamma\Rightarrow\Delta',B$）：

- 若 $A\land B$ 分入右部 $\Delta_1$，分别取分区 $(\Gamma_1;\Gamma_2\Rightarrow\Delta_1',A;\Delta_2)$ 与 $(\Gamma_1;\Gamma_2\Rightarrow\Delta_1',B;\Delta_2)$ 得插值 $I_A,I_B$，则令 $I\coloneqq I_A\lor I_B$（检验：$\Gamma_1\Rightarrow\Delta_1',A,I_A\lor I_B$ 与 $\Gamma_1\Rightarrow\Delta_1',B,I_A\lor I_B$ 由 $(\land\mathrm{R})$ 得 $\Gamma_1\Rightarrow\Delta_1,I_A\lor I_B$；$I_A,\Gamma_2\Rightarrow\Delta_2$ 与 $I_B,\Gamma_2\Rightarrow\Delta_2$ 由 $(\lor\mathrm{L})$ 得 $I_A\lor I_B,\Gamma_2\Rightarrow\Delta_2$）；
- 若 $A\land B$ 分入右部 $\Delta_2$，对称地令 $I\coloneqq I_A\land I_B$。

      $(\lor\mathrm{L})$ 与 $(\to\mathrm{L})$ 完全对称（如 $(\to\mathrm{L})$ 中主公式分入 $\Gamma_1$ 时取 $I\coloneqq I_1\lor I_2$，分入 $\Gamma_2$ 时取 $I\coloneqq I_1\land I_2$）。

  **推导出 Craig 插值**：若 $\models A\to B$，由完备性与切消定理存在无切推导导出 $A\Rightarrow B$。取分区 $(A;\varnothing \Rightarrow \varnothing;B)$，即得公式 $I$ 使 $\mathrm{var}(I)\subseteq\mathrm{var}(A)\cap\mathrm{var}(B)$，且 $A\Rightarrow I$ 与 $I\Rightarrow B$ 皆可导；由可靠性得 $\models A\to I$ 与 $\models I\to B$。

### 2.4

假设两前提推导皆无 Mix，且 $A$ 在两侧末步均为主公式，目标结论为 $\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda$。当 $r=2$ 时，两侧前提中不再含 $A$，下文“若 $A$ 仍出现”的降秩预处理可以跳过，只剩降度的 Mix；一并写出预处理，是为了同时覆盖 $A$ 另有副出现的高秩情形。

  **(1) 蕴含 $A = B\to C$**：左前提由 $(\to\mathrm{R})$ 从 $\pi_0 : B,\Gamma\Rightarrow\Delta',C$ 推出 $\Gamma\Rightarrow\Delta',A$（记 $\Delta'=\Delta_A$；若 $A$ 在 $\Delta'$ 中仍出现，则先对 $\pi_0$ 与原右前提按 $A$ 作一次**降秩** Mix，得 $B,\Gamma,\Pi_A\Rightarrow\Delta_A,C,\Lambda$，下记此情形为 $\tilde{\pi}_0$）。右前提由 $(\to\mathrm{L})$ 从 $\sigma_1 : \Pi_1\Rightarrow\Lambda_1,B$ 与 $\sigma_2 : C,\Pi_2\Rightarrow\Lambda_2$ 推出 $A,\Pi_1,\Pi_2\Rightarrow\Lambda_1,\Lambda_2$（若 $A$ 也在 $\Pi_1$ 或 $\Pi_2$ 中出现，先将左前提与 $\sigma_1,\sigma_2$ 各自按 $A$ 作**降秩** Mix，使残余 $A$ 悉数清除，得 $\tilde{\sigma}_1 : \Gamma,(\Pi_1)_A\Rightarrow\Delta_A,\Lambda_1,B$ 与 $\tilde{\sigma}_2 : C,\Gamma,(\Pi_2)_A\Rightarrow\Delta_A,\Lambda_2$）。

  随后执行两次度数严格下降的 Mix（因为 $d(B) < d(B\to C)$ 且 $d(C) < d(B\to C)$）：

1. 对 $\tilde{\sigma}_1$（后件含 $B$）与 $\tilde{\pi}_0$（前件含 $B$）应用 **度为 $d(B)$ 的 Mix**，导出 $\Gamma,(\Pi_1)_A,\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda_1,\Delta_A,C,\Lambda$；
2. 将上式（后件含 $C$）与 $\tilde{\sigma}_2$（前件含 $C$）应用 **度为 $d(C)$ 的 Mix**，再经交换与收缩消除重复的 $\Gamma,\Pi_A,\Delta_A,\Lambda$ 项，即得无 Mix 推导 $\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda$。

  **(2) 否定 $A = \neg B$**：左前提由 $(\neg\mathrm{R})$ 从 $\pi_0 : B,\Gamma\Rightarrow\Delta'$ 推出；右前提由 $(\neg\mathrm{L})$ 从 $\sigma_0 : \Pi'\Rightarrow\Lambda,B$ 推出。若 $\Delta'$ 或 $\Pi'$ 仍含 $A$，先分别对 $\pi_0$ 与原右前提、原左前提与 $\sigma_0$ 各执行一次**降秩** Mix（因左/右子推导高度严格减少 $1$），得出 $\tilde{\pi}_0 : B,\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda$ 与 $\tilde{\sigma}_0 : \Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda,B$。最后将 $\tilde{\sigma}_0$（作左前提，后件含 $B$）与 $\tilde{\pi}_0$（作右前提，前件含 $B$）执行一次**降度** Mix（$d(B) = d(\neg B) - 1 < d(A)$），经收缩与交换即得 $\Gamma,\Pi_A\Rightarrow\Delta_A,\Lambda$。

### 2.5

**(1) 鸽巢原理 $\mathrm{PHP}_n^{n+1}$ 的证明长度反差**：引入扩展变量（相当于允许在证明中使用定义引理 / Cut）时，可逐层构造“把 $n+1$ 只鸽子归约到 $n$ 只鸽子”的归纳映射：若鸽 $n+1$ 未占洞 $n$，则在前 $n$ 鸽中找占据洞 $n$ 的那只 $i$ 并把它改换至鸽 $n+1$ 所占之洞 $j$，从而将 $n+1\to n$ 的单射压为 $n\to (n-1)$ 的单射。如此仅需 $O(n)$ 轮嵌套引用，每轮为 $O(n^3)$ 条单射子句各推常数步，即可得规模 $O(n^4)$（多项式）的扩展归结 / 带切证明。相反，若禁用辅助定义并限制为树形无切 $\mathbf{LK}$ 或命题归结，由于每次分支仅能固定单个变量 $p_{i,j}$ 而无法复用“子规模鸽巢矛盾”这一归纳谓词，根据 Haken（1985）定理，任何命题归结反驳长度必达 $c^n$（$c>1$，指数级；树形无切更达 $2^{\Omega(n\log n)}$）。

  **(2) 指数塔压缩机制**：先验证 $A_{k+1}$ 继承两条性质。$A_{k+1}(0)$ 即 $\forall y\,(A_k(y)\to A_k(y+1))$，正是 $A_k$ 的第二条；若 $A_{k+1}(x)$ 成立，则由 $y+2^{x+1}=(y+2^x)+2^x$，连用两次 $A_{k+1}(x)$ 便得 $A_{k+1}(x+1)$。把 $A_k$ 的两条性质作为引理经 Cut 引用，每层只需常数步，故 $O(n)$ 步即得 $A_n(0)$。再逐层取 $y=0$ 下降：$A_{k+1}(t)$ 给出 $A_k(2^t)$，从 $A_n(0)$ 出发 $n$ 步便到达 $A_0(2_n(0))$。

  反之，设 $A_0$ 为谓词符号。由 Herbrand 定理，无切推导只能使用前提 $\forall x\,(A_0(x)\to A_0(x+1))$ 的有限个实例；若缺少 $x=j$（$j<2_n(0)$）的实例，把 $A_0$ 解释为 $\{0,1,\dots,j\}$ 便满足其余全部实例而否定 $A_0(2_n(0))$。故 $x=0,1,\dots,2_n(0)-1$ 的实例缺一不可，无切推导长度至少为 $2_n(0)$。

### 2.6

下面纯标准库 Python 脚本实现带重言子句过滤、子句去重与单位传播优先策略的命题归结反驳器，并在 $n=10$ 个变元、三种子句密度 $m/n \in \{2.0, 4.3, 6.0\}$ 的随机 3-SAT 实例上运行统计（每档固定随机种子测试 $5$ 个实例，输出饱和/导出空子句的平均子句数）。

```python
import random

def is_taut(cl):
    return any(-l in cl for l in cl)

def resolution_search(clauses, max_clauses=1500):
    known = set()
    for c in clauses:
        fc = frozenset(c)
        if not fc:
            return "UNSAT", 1, 0
        if not is_taut(fc):
            known.add(fc)
    steps = 0
    while len(known) < max_clauses:
        # 优先选取含单位子句参与归结，否则按长度排序
        lst = sorted(known, key=len)
        new = set()
        found_empty = False
        for i in range(len(lst)):
            c1 = lst[i]
            if len(c1) > 3 and i > 40:
                continue
            for j in range(i + 1, len(lst)):
                c2 = lst[j]
                if len(c1) + len(c2) > 6 and len(c1) > 1:
                    continue
                for lit in c1:
                    if -lit in c2:
                        res = (c1 - {lit}) | (c2 - {-lit})
                        steps += 1
                        if not res:
                            return "UNSAT", len(known) + len(new) + 1, steps
                        if not is_taut(res) and res not in known and len(res) <= 4:
                            new.add(res)
                            if len(known) + len(new) >= max_clauses:
                                return "LIMIT", len(known) + len(new), steps
        if not new:
            return "SAT_OR_BOUNDED", len(known), steps
        known |= new
    return "LIMIT", len(known), steps

def rand_3sat(n, m, rng):
    cls = []
    for _ in range(m):
        vs = rng.sample(range(1, n + 1), 3)
        cls.append([v if rng.random() < 0.5 else -v for v in vs])
    return cls

rng = random.Random(2026)
for ratio in (2.0, 4.3, 6.0):
    m = int(round(10 * ratio))
    stats = [resolution_search(rand_3sat(10, m, rng)) for _ in range(5)]
    unsat_cnt = sum(1 for st, _, _ in stats if st == "UNSAT")
    avg_cls = sum(c for _, c, _ in stats) / len(stats)
    print(f"ratio={ratio:.1f} (m={m:2d}): UNSAT={unsat_cnt}/5, avg_clauses={avg_cls:.1f}")
```

  运行结果（$n=10$、宽度上界 $4$、子句上限 $1500$、每档 $5$ 个随机种子）显示：在低密度 $m/n=2.0$ 处平均产生 $835.4$ 条子句（均未在预算内推出空子句），而在临界密度 $m/n=4.3$ 与高密度 $m/n=6.0$ 处子句池迅速触及上限 $1500.0$——这正直观暴露了无启发式纯广度饱和归结面对 3-SAT 子句爆炸时的算力瓶颈（对比第 1 章带冲突驱动学习的 CDCL 引擎）。

## 第 3 章\quad模态、直觉主义与亚结构逻辑

### 3.1

**(1) $\mathbf{S4}$ 有效性**：设 $(W,R)$ 自反且传递，任取赋值 $V$ 与世界 $w\in W$。

- 若 $w\models\Box p$，因自反性 $wRw$，按 $\Box$ 定义立得 $w\models p$，故 $\mathbf{T}:\Box p\to p$ 有效。
- 若 $w\models\Box p$，为证 $w\models\Box\Box p$，任取 $u$ 使 $wRu$，再任取 $v$ 使 $uRv$；由传递性得 $wRv$，从而 $v\models p$。故 $u\models\Box p$，进而 $w\models\Box\Box p$，故 $\mathbf{4}:\Box p\to\Box\Box p$ 有效。

  **(2) 证伪 $\mathbf{5}$ 与 $\mathbf{B}$**：构造 $2$-世界框架 $W=\{0,1\}$、可达关系 $R=\{(0,0),(0,1),(1,1)\}$（显然自反且传递，但不对称也非欧几里得）。取赋值 $V(p)=\{0\}$：

- 检验 $\mathbf{B}:p\to\Box\Diamond p$ 于世界 $0$：$0\models p$ 成立；但在后继世界 $1$ 处，唯一可达世界是 $1$ 本身且 $1\not\models p$，故 $1\not\models\Diamond p$，从而 $0\not\models\Box\Diamond p$。于是 $\mathbf{B}$ 在世界 $0$ 被证伪。
- 检验 $\mathbf{5}:\Diamond p\to\Box\Diamond p$ 于世界 $0$：因 $0R0$ 且 $0\models p$，有 $0\models\Diamond p$；但同上 $0R1$ 且 $1\not\models\Diamond p$，故 $0\not\models\Box\Diamond p$。于是 $\mathbf{5}$ 同样在世界 $0$ 被证伪。

### 3.2

**(1) 证伪排中律 $p\lor\neg p$**：取 $2$-世界偏序链 $W=\{0,1\}$（$0 < 1$，并带自反关系），遗传赋值 $V(p)=\{1\}$。在根世界 $0$ 处：因 $0\notin V(p)$，故 $0\not\Vdash p$；又因 $1\ge 0$ 且 $1\Vdash p$，故 $0\not\Vdash\neg p$。因此 $0\not\Vdash p\lor\neg p$。

  **(2) 证伪 Peirce 定律 $((p\to q)\to p)\to p$**：仍取同一 $2$-世界链 $0 < 1$，遗传赋值 $V(p)=\{1\}$、$V(q)=\varnothing$。检查世界 $0$ 与 $1$ 上的蕴含 $p\to q$：在世界 $1$，$1\Vdash p$ 而 $1\not\Vdash q$，故 $1\not\Vdash p\to q$；由此亦得 $0\not\Vdash p\to q$。接着检验前件 $(p\to q)\to p$ 在世界 $0$ 的真值：对一切 $u\ge 0$（即 $u=0,1$），前件 $u\Vdash p\to q$ 皆为假，故空真地有 $0\Vdash (p\to q)\to p$。然而 $0\not\Vdash p$，从而 $0\not\Vdash ((p\to q)\to p)\to p$。

### 3.3

**(1) $\mathbf{GL}$ 框架对应**：

- *充分性（传递且逆良基 $\implies \mathcal{F}\models\mathbf{GL}$）*：反设某赋值与世界 $w_0$ 使 $w_0\models\Box(\Box p\to p)$ 却 $w_0\not\models\Box p$。由后者存在 $w_1$ 使 $w_0 R w_1$ 且 $w_1\not\models p$。因 $w_0 R w_1$ 且 $w_0\models\Box(\Box p\to p)$，有 $w_1\models\Box p\to p$；结合 $w_1\not\models p$ 逆否得 $w_1\not\models\Box p$，故存在 $w_2$ 使 $w_1 R w_2$ 且 $w_2\not\models p$。由传递性 $w_0 R w_2$，重复上述过程即构造出无穷上升链 $w_0 R w_1 R w_2 R \cdots$，与逆良基性矛盾。
- *必要性（$\mathcal{F}\models\mathbf{GL} \implies R$ 传递且逆良基）*：(a) 先证**逆良基**：若存在无穷上升链 $w_0 R w_1 R w_2 R \cdots$，令集合 $S=\{w_n : n\ge 1\}$ 并取赋值 $V(p)=W\setminus S$。对任意世界 $u$ 若 $w_0 R u$：若 $u\notin S$ 则 $u\models p$（自动满足 $\Box p\to p$）；若 $u=w_n\in S$，则其后继 $w_{n+1}\in S$ 不满足 $p$，故 $u\not\models\Box p$（仍满足 $\Box p\to p$）。于是 $w_0\models\Box(\Box p\to p)$，但因 $w_0 R w_1$ 且 $w_1\not\models p$，故 $w_0\not\models\Box p$，矛盾。(b) 再证**传递**：反设 $wRu, uRv$ 但 $\neg(wRv)$。取赋值 $V(p)=W\setminus\{u,v\}$。检查每个满足 $wRz$ 的世界 $z$：由 $\neg(wRv)$ 知 $z\neq v$；若 $z\neq u$ 则 $z\models p$；若 $z=u$，因 $uRv$ 且 $v\not\models p$，故 $u\not\models\Box p$。因此 $w\models\Box(\Box p\to p)$，却因 $wRu$ 且 $u\not\models p$ 有 $w\not\models\Box p$，矛盾。

  **(2) 推导 Löb 规则与公理 $\mathbf{4}$**：

- *Löb 规则*：设 $\mathbf{GL}\vdash\Box\varphi\to\varphi$。应用必然化 $\mathrm{Nec}$ 得 $\mathbf{GL}\vdash\Box(\Box\varphi\to\varphi)$；再与公理 $\mathbf{GL}:\Box(\Box\varphi\to\varphi)\to\Box\varphi$ 用 `MP` 得 $\mathbf{GL}\vdash\Box\varphi$；最后与前提 $\Box\varphi\to\varphi$ 用 `MP` 即得 $\mathbf{GL}\vdash\varphi$。
- *公理 $\mathbf{4}:\Box p\to\Box\Box p$*：记辅助公式 $q \coloneqq p \land \Box p$。在 $\mathbf{K}$ 中由分配律得 $\vdash \Box q \to (\Box p\land\Box\Box p)$，特别地 $\vdash \Box q\to\Box p$；由此立得命题重言推论

$$
\vdash \bigl(p \land \Box q\bigr) \to (p \land \Box p),
$$

    即 $\vdash p \to (\Box q \to q)$。对该式施以 $\mathrm{Nec}$ 与 $\mathbf{K}$ 分配得 $\vdash \Box p \to \Box(\Box q\to q)$。再结合 $\mathbf{GL}$ 公理 $\Box(\Box q\to q)\to\Box q$ 得 $\vdash \Box p \to \Box(p\land\Box p)$，最后由 $\Box$ 对合取分配得 $\vdash \Box p \to \Box\Box p$。

### 3.4

**(1) 保持 `MP`**：按定义 $(A\to B)^N = A^N \to B^N$。若 $A^N$ 与 $(A\to B)^N = A^N\to B^N$ 均在 **LJ** 中可导，直接应用 **LJ** 的 `MP`（或 Cut）即导出 $B^N$。

  **(2) 翻译排中律 $(A\lor\neg A)^N$**：按定义展开（注意 $(\neg A)^N = A^N\to\bot = \neg A^N$）：

$$
(A\lor\neg A)^N = \neg\bigl(\neg A^N \land \neg\neg A^N\bigr).
$$

  在 **LJ** 中，假设 $\neg A^N\land\neg\neg A^N$，由 $(\land\mathrm{E}_1)$ 与 $(\land\mathrm{E}_2)$ 同时得到 $\neg A^N$ 与 $\neg\neg A^N = (\neg A^N\to\bot)$，一步 `MP` 导出 $\bot$；再经 $(\to\mathrm{I})$（即 $\neg\mathrm{I}$）即证得 $\neg(\neg A^N\land\neg\neg A^N)$（事实上对*任何*直觉主义公式 $X$ 都有 $\vdash_{\mathbf{LJ}}\neg(\neg X\land\neg\neg X)$）。

  **(3) 翻译双重否定消去 $(\neg\neg A\to A)^N$**：展开为 $\neg\neg A^N \to A^N$。先对公式结构归纳验证引理 $\vdash_{\mathbf{LJ}} \neg\neg X^N \leftrightarrow X^N$（关键情况：原子 $p^N=\neg\neg p$ 用 $\neg\neg\neg\neg p\to\neg\neg p$；合取用 $\neg\neg(X\land Y)\to\neg\neg X\land\neg\neg Y$；蕴含用 $\neg\neg(X\to\neg\neg Y)\to(X\to\neg\neg Y)$；析取与存在直接以 $\neg(\cdots)$ 开头，故满足 $\neg\neg\neg Z\leftrightarrow\neg Z$）。由此对 $X=A$ 即得 $\vdash_{\mathbf{LJ}} \neg\neg A^N\to A^N$。

### 3.5

设 $(\mathcal{M}_1, r_1)$ 与 $(\mathcal{M}_2, r_2)$ 为两不交的带根遗传 Kripke 模型，分别满足 $r_1\not\Vdash A$ 与 $r_2\not\Vdash B$（偏序分别为 $\le_1,\le_2$，赋值为 $V_1,V_2$）。构造新模型 $\mathcal{M}=(W,\le,V)$：

- $W \coloneqq W_1 \sqcup W_2 \sqcup \{r_0\}$（$r_0$ 为全新根世界）；
- $\le \;\coloneqq\; \le_1 \cup \le_2 \cup \{(r_0, w) : w\in W\}$（两旧分支互不可达，且皆在 $r_0$ 之上）；
- $V(p) \coloneqq V_1(p) \cup V_2(p)$（$r_0$ 不满足任何原子命题）。

  **遗传性检验**：对原子 $p$，若 $w\in V(p)$ 则 $w\in W_i$（$i\in\{1,2\}$）；任何 $u\ge w$ 必仍在 $W_i$ 中且 $w\le_i u$，由 $\mathcal{M}_i$ 遗传性知 $u\in V_i(p)\subseteq V(p)$。

  **旧世界真值保持引理**：对一切 $w\in W_i$（$i=1,2$）与任意直觉主义公式 $\varphi$，有 $\mathcal{M},w\Vdash\varphi \iff \mathcal{M}_i,w\Vdash\varphi$。证明对 $\varphi$ 结构归纳：因在 $\mathcal{M}$ 中 $w$ 的全部后继 $\{u\in W : w\le u\}$ 恰等于 $\mathcal{M}_i$ 中的后继集 $\{u\in W_i : w\le_i u\}$，原子、$\land,\lor,\to,\neg$ 的每一步均与原模型完全重合。

  **结论**：特别地 $\mathcal{M},r_1\not\Vdash A$ 且 $\mathcal{M},r_2\not\Vdash B$。因 $r_0\le r_1$ 且力迫关系单调遗传，必有 $\mathcal{M},r_0\not\Vdash A$（否则 $r_1\Vdash A$ 矛盾）；同理因 $r_0\le r_2$ 必有 $\mathcal{M},r_0\not\Vdash B$。于是 $\mathcal{M},r_0\not\Vdash A\lor B$，由可靠性立得 $\not\vdash_{\mathbf{IPC}} A\lor B$。

### 3.6

下面纯 Python 脚本实现 **MLL** 证明网 Danos–Regnier 切换检验器（每个 $\mathbin{\wp}$ 节点保留与一个前提边的连接，同时删去另一条前提边，再用 DFS 验证所有 $2^{|\mathbin{\wp}|}$ 种切换是否均为单连通无环树）。测试对象包含一张合法证明网 $(A\otimes B)\mathbin{\wp}(A^\perp\mathbin{\wp} B^\perp)$ 与一张将 $\mathbin{\wp}$ 误改写为 $\otimes$ 引发环路的非法结构。

```python
import itertools

def is_tree(nodes, edges):
    adj = {u: [] for u in nodes}
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    if len(edges) != len(nodes) - 1:
        return False
    seen, stack = {nodes[0]}, [nodes[0]]
    while stack:
        x = stack.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen) == len(nodes)

def check_danos_regnier(nodes, fixed_edges, par_choices, ax_links):
    # par-choices: list of ((par-node, left-child), (par-node, right-child))
    for choice in itertools.product(*par_choices):
        edges = list(fixed_edges) + list(ax_links) + list(choice)
        if not is_tree(nodes, edges):
            return False, choice
    return True, None

# 合法 MLL 证明网: (A tensor B) par (Aperp par Bperp)
# 叶: 0:A, 1:B, 2:Aperp, 3:Bperp; 节点: 4:(A tensor B), 5:(Aperp par Bperp), 6:root-par
nodes_ok = [0, 1, 2, 3, 4, 5, 6]
ax_ok = [(0, 2), (1, 3)]
fixed_ok = [(4, 0), (4, 1)]
pars_ok = [
    ((5, 2), (5, 3)),
    ((6, 4), (6, 5)),
]
ok1, bad1 = check_danos_regnier(nodes_ok, fixed_ok, pars_ok, ax_ok)
print("Valid net (A*B) par (Aperp par Bperp):", ok1, "counterexample:", bad1)

# 非法结构: 把节点 5 误改为 tensor, 导致 (4-0-2-5-3-1-4) 形成环
fixed_bad = [(4, 0), (4, 1), (5, 2), (5, 3)]
pars_bad = [((6, 4), (6, 5))]
ok2, bad2 = check_danos_regnier(nodes_ok, fixed_bad, pars_bad, ax_ok)
print("Invalid net (A*B) par (Aperp * Bperp):", ok2, "failing switch:", bad2)
```

  运行结果显示：合法证明网在全部 $2^2 = 4$ 种切换下均满足 $|E| = |V| - 1 = 6$ 且单连通（`True`）；非法结构在仅有的 $2$ 种切换下均出现 $6$-顶点环（`False`，因为 $7$ 个顶点上保留了 $7$ 条边，图连通但必含环），准确触发了 Danos–Regnier 否决条件。

## 第 4 章\quad模型论基础：紧致性、量词消去与范畴性

### 4.1

**(1) 算术非标准模型**：添入新常元 $c$，考察句子集 $\Gamma\coloneqq\mathrm{Th}({\mathbb{N}},+,\cdot,0,1,<)\cup\{c > \overline{n} : n\in{\mathbb{N}}\}$（其中 $\overline{n}=S^n(0)$ 由 $1$ 连加 $n$ 次写出）。对任意有限子集 $\Gamma_0\subseteq\Gamma$，设其中出现的 $\overline{n}$ 最大下标为 $N$；在标准模型 ${\mathbb{N}}$ 中将 $c$ 解释为 $N+1$ 即满足全部 $\Gamma_0$。由一阶紧致性定理，$\Gamma$ 存在模型 $\mathcal{M}$：它满足全部真算术一阶句子，却含大于一切标准自然数 $\overline{n}$ 的无穷大元 $c^{\mathcal{M}}$。

  **(2) 连通图不可一阶公理化**：反设句子集 $\Sigma$ 的模型恰好为全体连通图（无向图语言 $\{E\}$）。添入两新常元 $a,b$，令 $\delta_n$ 为断言“$a,b$ 间不存在长度恰好为 $n$ 的路径”的一阶句（$\delta_0: a\neq b$，$\delta_1: \neg E(a,b)$，$\delta_n: \neg\exists v_1\cdots v_{n-1}\,(E(a,v_1)\land\cdots\land E(v_{n-1},b))$）。对 $\Gamma=\Sigma\cup\{\delta_n : n\ge 0\}$ 的任意有限子集 $\Gamma_0$（最大下标为 $N$），取长为 $N+1$ 的有限路径图 $P_{N+2}$ 并把 $a,b$ 置于两端点，即满足 $\Gamma_0$。由紧致性得模型 $G\models\Gamma$：在 $G$ 中 $a^G,b^G$ 无任何有限路径相连，故 $G$ 不连通，矛盾。

### 4.2

反设 $1\notin I\coloneqq(f_1,\dots,f_m)\subseteq{\mathbb{C}}[x_1,\dots,x_n]$，则 $I$ 为真理想。由 Zorn 引理（Krull 定理）存在极大理想 $\mathfrak{m}\supseteq I$。商环 $F\coloneqq{\mathbb{C}}[x_1,\dots,x_n]/\mathfrak{m}$ 为含 ${\mathbb{C}}$ 的域，取其代数闭包 $K\coloneqq\overline{F}$。于是 ${\mathbb{C}}\subseteq K$ 均为 $\mathrm{ACF}_0$ 的模型。记 $\alpha_i\coloneqq x_i+\mathfrak{m}\in F\subseteq K$，因各 $f_j\in I\subseteq\mathfrak{m}$，在 $K$ 中恰有 $f_j(\alpha_1,\dots,\alpha_n)=0$（$j=1,\dots,m$）。

  考虑以 ${\mathbb{C}}$ 中全体系数为参数的一阶存在句

$$
\varphi \coloneqq \exists x_1\cdots\exists x_n\,\bigwedge_{j=1}^m f_j(x_1,\dots,x_n)=0.
$$

  已知 $K\models\varphi$。由于 $\mathrm{ACF}_0$ 具备量词消去，它必**模型完备**，即子域扩张 ${\mathbb{C}}\subseteq K$ 必为初等扩张 ${\mathbb{C}}\preceq K$。故 ${\mathbb{C}}\models\varphi$，即存在 $(c_1,\dots,c_n)\in{\mathbb{C}}^n$ 使所有 $f_j(c_1,\dots,c_n)=0$，与题设无共同零点矛盾。因此 $1\in (f_1,\dots,f_m)$。

### 4.3

**(1) $\mathrm{Th}({\mathbb{Z}},<)$ 无 QE**：考察含两自由变元的公式 $\varphi(x,y)\coloneqq \exists z\,(x < z \land z < y)$（即“$x,y$ 之间存在元素”）。在 ${\mathbb{Z}}$ 中取两对元素 $(0,1)$ 与 $(0,2)$：它们均满足 $x < y$ 且 $x\neq y$，故在语言 $\{<\}$ 中满足完全相同的无量词公式。然而 ${\mathbb{Z}}\not\models\varphi(0,1)$ 而 ${\mathbb{Z}}\models\varphi(0,2)$。因此 $\varphi(x,y)$ 不等价于任何无量词公式。

  **(2) $\mathrm{Th}({\mathbb{Z}},<,S,P,0)$ 有 QE**：任意闭项/多项式型项均化归为 $S^k(x)$ 或 $S^k(0)$（$k\in{\mathbb{Z}}$，负幂代表 $P^{|k|}$）。单个存在公式 $\exists x\,\psi(x,\vec{y})$ 化为有限合取：含 $x$ 的原子（或其否定）全部可化简为

$$
x = t_i,\qquad S^k(x) < t_j,\qquad t_\ell < S^k(x)
$$

  （注意到 $\neg(u < v)\equiv (v < u \lor v = u)$ 与 $\neg(u = v)\equiv (u < v \lor v < u)$，且同加偏移 $P^k$ 即可把 $x$ 单独分离至一侧）。

- 若存在等式 $x = t_i$，直接将全部 $x$ 替换为 $t_i$，量词瞬间消除；
- 否则仅含有限组严格下界 $L_a < x$（$a\in I$）与有限组严格上界 $x < U_b$（$b\in J$）。在离散无端点线性序 $({\mathbb{Z}},<,S,P,0)$ 中：若 $I$ 或 $J$ 为空则存在性恒真（$\top$）；若均非空，存在整数 $x$ 严格夹在所有 $L_a$ 与 $U_b$ 之间，当且仅当每个下界到每个上界至少相距 $2$，即无量词公式 $\bigwedge_{a\in I}\bigwedge_{b\in J} S(L_a) < U_b$。

  （注：亦可用引理 4.3 检验公共子结构延拓：子结构对 $S,P$ 封闭故含整个 ${\mathbb{Z}}$-拷贝，任意新 ${\mathbb{Z}}$-拷贝均可无冲突插入。）

### 4.4

设 $(R,0,1,+,-,\cdot,<)$ 为实闭域，$D=\{x\in R : R\models\varphi(x,\vec{a})\}$ 为任意带参数一阶可定义一元子集。由 Tarski–Seidenberg 定理（定理 4.4(3)），$\varphi(x,\vec{a})$ 等价于无量词公式 $\psi(x,\vec{a})$。将 $\psi(x,\vec{a})$ 化为析取范式（DNF），因有限并仍为有限个点与开区间之并，只需证每个合取枝（原子或其否定之有限合取）定义的集合具有该形式；再因有限交仍封闭于该族，只需证每个**文字**（单个多项式关系 $p(x)=0,\; p(x)\neq 0,\; p(x)>0,\; p(x)\ge 0$，其中 $p\in R[x]$）定义的集合是有限个点与开区间之并。

  若 $p\equiv 0$，解集为 $\varnothing$ 或 $R=(-\infty,+\infty)$。若 $p$ 为非常数多项式（$\deg p = d\ge 1$），它在有序域 $R$ 中至多有 $d$ 个实根，按序排为 $r_1 < r_2 < \cdots < r_k$（$0\le k\le d$）。这些根将 $R$ 划分为 $k$ 个单点 $\{r_i\}$ 与 $k+1$ 个开区间 $(-\infty,r_1),(r_1,r_2),\dots,(r_k,+\infty)$。因实闭域满足多项式介值定理（零点存在性），$p(x)$ 在每个开区间 $I_j$ 上不可能变号（否则在区间内必有根，矛盾），即符号恒正或恒负。于是 $p(x)=0$ 定义部分单点之并，$p(x)>0$ 定义部分开区间之并（$p(x)\neq 0, p(x)\ge 0$ 同理）。故任意一阶可定义一元子集皆为有限个点与开区间之并。

### 4.5

固定维数 $n\ge 1$ 与最高总次数 $d\ge 1$。一个多项式映射 $F=(F_1,\dots,F_n):\mathbb{A}^n\to\mathbb{A}^n$（每分量总次数 $\le d$）由有限个系数 $\vec{c}=(c_1,\dots,c_N)$ 唯一确定。

1. **写为一阶句子**：断言“不存在反例系数 $\vec{c}$ 使 $F_{\vec{c}}$ 单射却非满射”是环语言 $\{0,1,+,-,\cdot\}$ 中的单个一阶句子：

$$
\Phi_{n,d} \coloneqq \forall\vec{c}\,\Bigl[\bigl(\forall\vec{x}\,\forall\vec{y}\,(F_{\vec{c}}(\vec{x})=F_{\vec{c}}(\vec{y})\to\vec{x}=\vec{y})\bigr)
      \;\to\; \bigl(\forall\vec{z}\,\exists\vec{x}\,(F_{\vec{c}}(\vec{x})=\vec{z})\bigr)\Bigr].
$$
2. **在每个 $\overline{{\mathbb{F}}_p}$ 上成立**：设素数 $p$ 给定，任取 $F_{\vec{c}}:\overline{{\mathbb{F}}_p}^n\to\overline{{\mathbb{F}}_p}^n$ 单射但非满射，即存在 $\vec{z}_0\in\overline{{\mathbb{F}}_p}^n$ 不在像中。将 $\vec{c}$ 与 $\vec{z}_0$ 的全部有限个坐标生成 ${\mathbb{F}}_p$ 上的有限子域 ${\mathbb{F}}_q$（因 $\overline{{\mathbb{F}}_p}$ 中每个元素都位于某个有限域 ${\mathbb{F}}_{p^r}$ 内，有限个元素并入同一有限域 ${\mathbb{F}}_q$）。此时 $F_{\vec{c}}$ 把有限集 ${\mathbb{F}}_q^n$ 映回自身，且作为原单射的限制仍为单射。由鸽巢原理，有限集上的单射必满射，故存在 $\vec{x}_0\in{\mathbb{F}}_q^n\subseteq\overline{{\mathbb{F}}_p}^n$ 使 $F_{\vec{c}}(\vec{x}_0)=\vec{z}_0$，矛盾。故对每个素数 $p$，有 $\overline{{\mathbb{F}}_p}\models\Phi_{n,d}$。
3. **传递至 ${\mathbb{C}}$**：因 $\mathrm{ACF}_p$ 完备，故 $\mathrm{ACF}_p\vdash\Phi_{n,d}$（对一切素数 $p$）。反设 $\mathrm{ACF}_0\not\vdash\Phi_{n,d}$，则由 $\mathrm{ACF}_0$ 完备性，$\mathrm{ACF}_0\vdash\neg\Phi_{n,d}$。$\mathrm{ACF}_0$ 由 $\mathrm{ACF}$ 加上无穷句子集 $\{\chi_p : p\text{ 素数}\}$（$\chi_p$ 为 $p$ 个 $1$ 之和 $\neq 0$）组成，而证明仅用有限条公理，故存在有限素数集 $S$ 使 $\mathrm{ACF}\cup\{\chi_p : p\in S\}\vdash\neg\Phi_{n,d}$。挑选大于 $\max S$ 的素数 $p_0$，则 $\overline{{\mathbb{F}}_{p_0}}\models\mathrm{ACF}\cup\{\chi_p : p\in S\}$，故 $\overline{{\mathbb{F}}_{p_0}}\models\neg\Phi_{n,d}$，与 (2) 矛盾。因此 $\mathrm{ACF}_0\vdash\Phi_{n,d}$，特别地 ${\mathbb{C}}\models\Phi_{n,d}$，即任意单射多项式映射 ${\mathbb{C}}^n\to{\mathbb{C}}^n$ 必满射。

### 4.6

下面纯标准库 Python 脚本对一个 $4$-变量线性不等式系统逐层执行 Fourier–Motzkin 消元并记录规模变化，同时用记忆化极小极大 EF 博弈判定器核验 $r=2$ 与 $r=3$ 的临界阈值。

```python
from fractions import Fraction
from functools import lru_cache

def fm_eliminate(ineqs, var_idx):
    pos, neg, zero = [], [], []
    for row in ineqs:
        c = row[var_idx]
        if c > 0: pos.append(tuple(Fraction(v, c) for v in row))
        elif c < 0: neg.append(tuple(Fraction(v, -c) for v in row))
        else: zero.append(tuple(Fraction(v) for v in row))
    out = [r[:var_idx] + r[var_idx+1:] for r in zero]
    for nr in neg:
        for pr in pos:
            comb = tuple(nr[j] + pr[j] for j in range(len(nr)))
            out.append(comb[:var_idx] + comb[var_idx+1:])
    cleaned = []
    for r in out:
        if all(v == 0 for v in r[:-1]):
            if r[-1] < 0:
                return [(Fraction(0), Fraction(-1))]
            continue
        cleaned.append(r)
    return list(set(cleaned))

# 4 变量系统: 0<=x-i<=2, x1+x2+x3<=4, x2+x3+x4<=4, -x1-x4<=-1, x1-x3<=1
sys4 = [
    (-1, 0, 0, 0, 0), (1, 0, 0, 0, 2),
    (0, -1, 0, 0, 0), (0, 1, 0, 0, 2),
    (0, 0, -1, 0, 0), (0, 0, 1, 0, 2),
    (0, 0, 0, -1, 0), (0, 0, 0, 1, 2),
    (1, 1, 1, 0, 4), (0, 1, 1, 1, 4),
    (-1, 0, 0, -1, -1), (1, 0, -1, 0, 1),
]
cur = sys4
print(f"Start: {len(cur)} ineqs (4 vars)")
for step in range(4):
    cur = fm_eliminate(cur, 0)
    if cur and len(cur[0]) == 1:
        print(f"Step {step+1}: scalar check -> {'FEASIBLE' if cur[0][0] >= 0 else 'UNSAT'}")
    else:
        print(f"Step {step+1}: {len(cur)} ineqs ({3-step} vars)")

# EF 博弈临界阈值检验 (注意 r=3 在 L-6 vs L-7 规模稍大，优化为仅跟踪当前开区间距离)
def ef_linord_fast(m, n, r):
    @lru_cache(maxsize=None)
    def win(rem, a_pts, b_pts):
        if rem == 0:
            return True
        # 检查所有 Spoiler 走法: 仅需检查每个空区间内距端点至多 2 to (rem-1)-1 与中点代表
        cap = (1 << (rem - 1)) - 1
        def rep_choices(pts, lim):
            ext = (-1,) + pts + (lim,)
            out = set()
            for i in range(len(ext) - 1):
                lo, hi = ext[i] + 1, ext[i + 1] - 1
                if lo > hi: continue
                out.add(lo); out.add(hi)
                for d in range(1, min(cap, hi - lo) + 1):
                    out.add(lo + d); out.add(hi - d)
                out.add((lo + hi) // 2)
            return out
        # 合法回应须保持顺序一致
        def resp_ok(pts, x, b_pts_now, y):
            for pa, pb in zip(pts, b_pts_now):
                if (x < pa) != (y < pb) or (x == pa) != (y == pb):
                    return False
            return True
        for a in rep_choices(a_pts, m):
            found = False
            for b in rep_choices(b_pts, n):
                if resp_ok(a_pts, a, b_pts, b):
                    idx = 0
                    while idx < len(a_pts) and a_pts[idx] < a: idx += 1
                    na = a_pts[:idx] + (a,) + a_pts[idx:]
                    nb = b_pts[:idx] + (b,) + b_pts[idx:]
                    if win(rem - 1, na, nb):
                        found = True; break
            if not found: return False
        for b in rep_choices(b_pts, n):
            found = False
            for a in rep_choices(a_pts, m):
                if resp_ok(a_pts, a, b_pts, b):
                    idx = 0
                    while idx < len(a_pts) and a_pts[idx] < a: idx += 1
                    na = a_pts[:idx] + (a,) + a_pts[idx:]
                    nb = b_pts[:idx] + (b,) + b_pts[idx:]
                    if win(rem - 1, na, nb):
                        found = True; break
            if not found: return False
        return True
    return win(r, (), ())

print("EF_2(L_3, L_4):", ef_linord_fast(3, 4, 2))
print("EF_3(L_6, L_7):", ef_linord_fast(6, 7, 3))
print("EF_3(L_7, L_8):", ef_linord_fast(7, 8, 3))
```

  运行结果确认：Fourier–Motzkin 消元将 $12$ 条 $4$-变量不等式逐步变为 $12\to 12\to 10\to 9\to 0$ 条并判定可行；同时 EF 博弈精确复现了 $2^r - 1$ 临界阈值：$L_3 \equiv_2 L_4$（`True`），$L_6 \not\equiv_3 L_7$（`False`），$L_7 \equiv_3 L_8$（`True`）。

## 第 5 章\quad类型空间、Morley 秩与稳定理论导引

### 5.1

在 $\mathrm{DLO}$ 的可数模型 $({\mathbb{Q}},<)$ 上，为每个无理数 $r\in{\mathbb{R}}\setminus{\mathbb{Q}}$ 定义公式集合

$$
p_r(x) \coloneqq \{q < x : q\in{\mathbb{Q}},\; q < r\} \;\cup\; \{x < q' : q'\in{\mathbb{Q}},\; q' > r\}.
$$


- **一致性**：任意有限子集仅含有限个下界 $q_1,\dots,q_s < r$ 与有限个上界 $q'_1,\dots,q'_t > r$；因 $\max q_i < r < \min q'_j$ 且 ${\mathbb{Q}}$ 稠密，必存在有理数落在其间满足全部有限公式。
- **完全性与互异性**：因 $\mathrm{DLO}$ 具量词消去，任一含参数 ${\mathbb{Q}}$ 的原子公式形如 $x=q, x<q, q<x$，其真值全由 $p_r$ 唯一决定（因 $r$ 为无理数，所有 $x\neq q$ 亦被推出）。若 $r_1 < r_2$ 为两异无理数，取有理数 $q\in(r_1,r_2)$，则 $(x<q)\in p_{r_1}$ 而 $(q<x)\in p_{r_2}$，故 $p_{r_1}\neq p_{r_2}$。

  因 $|{\mathbb{R}}\setminus{\mathbb{Q}}|=2^{\aleph_0}$，故 $|S_1({\mathbb{Q}})|=2^{\aleph_0}>\aleph_0$（注意还含 $\aleph_0$ 个实现的孤立型及 $\pm\infty$ 两型），故 $\mathrm{DLO}$ 不是 $\omega$-稳定的。同时取公式 $\varphi(x,y)\coloneqq (x < y)$ 与序列 $a_i = b_i = i\in{\mathbb{Q}}$（$i<\omega$），显有 $({\mathbb{Q}},<)\models\varphi(a_i,b_j)\iff i<j$，直接见证序性质（OP），故 $\mathrm{DLO}$ 不稳定。

### 5.2

**(1) 完备性**：任取两可数模型 $\mathcal{M},\mathcal{N}\models T_{\mathrm{eq},2}$。因每个等价类大小恰为 $2$ 且总模型可数无限，二者均恰好由 $\aleph_0$ 个两两不交的 $2$-元等价类组成。将各自等价类按 $\omega$ 编号并在每对内任意双射配对，即得同构 $\mathcal{M}\cong\mathcal{N}$。故 $T_{\mathrm{eq},2}$ 为 $\aleph_0$-范畴且无有限模型，由 Ł{}o\'s–Vaught 判准知其完备（且具量词消去：若给 $x\in A$ 补唯一配偶，可将 $E$ 视作固定对合函数）。

  **(2) $S_1(A)$ 计数**：设有限参数集 $A$ 恰好触及 $m$ 个不同的等价类，其中 $s$ 个等价类已在 $A$ 中完整出现（两个元素全在 $A$ 内），其余 $m-s$ 个等价类各仅含 $1$ 个元素在 $A$ 内。新元素 $x$ 的 $1$-型恰好分为：

- 等于 $A$ 中已有某个元素：共 $|A| = m + s$ 个孤立主型（满足 $x=a$）；
- 与那 $m-s$ 个半空类中的某个代表 $b$ 等价但不相等：共 $m-s$ 个孤立主型（满足 $E(x,b)\land x\neq b$）；
- 落在所有 $A$ 所涉类之外的全新等价类中：因全部新类彼此自同构可互换，恰好仅余 $1$ 个完全型 $p_{\mathrm{new}}(x)=\{\neg E(x,a) : a\in A\}$。

  相加得 $|S_1(A)| = (m+s) + (m-s) + 1 = 2m + 1$。

  **(3) Morley 秩与阶**：任意含参公式 $\varphi(x)$ 定义的子集要不仅涉及有限个等价类（有限集，从而 $\mathrm{RM}=0$），要不包含了除有限个外所有等价类（余有限集）。因此无法把 $x=x$ 拆成无限个互斥的无限子集（即不可拆成无限个秩 $\ge 1$ 的互斥集），却可以拆成无限个互斥的 $2$-元类（均秩 $0$）。故 $\mathrm{RM}(x=x)=1$。又因任何两个余有限集必相交，无法拆成 $2$ 个互斥的秩 $1$ 子集，故 $\mathrm{dM}(x=x)=1$（$T_{\mathrm{eq},2}$ 是强极小理论）。

### 5.3

设 $a,b\in D=\delta(\mathbb{M})$，且 $a\in\mathrm{acl}(A\cup\{b\})\setminus\mathrm{acl}(A)$。按 $\mathrm{acl}$ 定义，存在含参数 $A$ 的公式 $\varphi(x,y)$，使得 $\mathbb{M}\models\varphi(a,b)$ 且集合 $\{x\in D : \mathbb{M}\models\varphi(x,b)\}$ 有限；记其确切基数为正整数 $k\ge 1$（同时可将 $\delta(x)\land\delta(y)$ 并入 $\varphi(x,y)$）。

  构造加强公式（限制在 $x$-纤维大小恰等于 $k$ 的那些 $y$ 上）：

$$
\psi(x, y) \;\coloneqq\; \varphi(x, y) \land \delta(x) \land \delta(y) \land \exists^{=k} z\,\bigl(\varphi(z, y) \land \delta(z)\bigr).
$$

  其中 $\exists^{=k}$ 是普通一阶缩写（恰好存在 $k$ 个互异元素）。显然 $\mathbb{M}\models\psi(a,b)$。现反设 $b\notin\mathrm{acl}(A\cup\{a\})$，则集合 $Y\coloneqq\{y\in D : \mathbb{M}\models\psi(a,y)\}$ 必为**无限集**。

  因 $D$ 是强极小集且 $Y\subseteq D$ 为含参可定义无限集，其补集 $D\setminus Y$ 必**有限**。记 $m\coloneqq |D\setminus Y|<\infty$。先考察公式 $\theta(x)\coloneqq \delta(x) \land \exists^{\ge\infty} y\,\psi(x,y)$——由于强极小集中“无限”等价于“余有限”（但须用一阶句表达），利用以下巧思：考虑集合

$$
B \;\coloneqq\; \bigl\{x\in D \;\big|\; |\{y\in D : \neg\psi(x, y)\}| \le m\bigr\}.
$$

  该条件可由单一不含 $b$ 的 $\mathcal{L}(A)$-公式表达。显然 $a\in B$（因为对 $x=a$，补集大小恰为 $m$）。又因 $a\notin\mathrm{acl}(A)$，$B$ 不可能有限，故由强极小性 $B$ 必在 $D$ 中**余有限**（从而无限）。

  现在在 $B$ 中任意挑选 $k+1$ 个互不相同的元素 $a_1, a_2, \dots, a_{k+1} \in B$。对每个 $i\in\{1,\dots,k+1\}$，不满足 $\psi(a_i, y)$ 的例外点 $y\in D$ 至多只有 $m$ 个，因此全部例外点总计至多 $(k+1)m$ 个。因为 $D$ 是无限集，必存在某个 $b'\in D$ 避开所有这些例外点，使

$$
\mathbb{M}\models \bigwedge_{i=1}^{k+1} \psi(a_i, b').
$$

  特别地，由 $\psi(a_1, b')$ 得知集合 $\{x\in D : \mathbb{M}\models\varphi(x, b')\}$ 的大小恰等于 $k$；然而它却同时装入了 $k+1$ 个互异元素 $a_1,\dots,a_{k+1}$，矛盾。故 $Y$ 必有限，即 $b\in\mathrm{acl}(A\cup\{a\})$。

### 5.4

**(1) 素理想双射**：因 $\mathrm{ACF}_0$ 在环语言 $\{0,1,+,-,\cdot\}$ 上具备量词消去，任一含参数 $K$ 的公式 $\varphi(\vec{x})$ 均等价于有限多项式等式 $f(\vec{x})=0$ 与不等式 $g(\vec{x})\neq 0$（$f,g\in K[\vec{x}]$）的布尔组合。故完全 $n$-型 $p\in S_n(K)$ 由它包含哪些等式原子 $f(\vec{x})=0$ 唯一决定（因 $(g(\vec{x})\neq 0)\in p \iff (g(\vec{x})=0)\notin p$）。记 $I_p\coloneqq\{f\in K[\vec{x}] : (f(\vec{x})=0)\in p\}$。验证 $I_p$ 为素理想：

- $0\in I_p$ 且 $1\notin I_p$（一致性）；
- 若 $f,g\in I_p$ 且 $h\in K[\vec{x}]$，则 $f+g=0$ 与 $hf=0$ 均由 $p$ 逻辑推出，故 $I_p$ 为理想；
- 若 $fg\in I_p$，则 $(f(\vec{x})=0 \lor g(\vec{x})=0)\in p$；由完全型对析取的极大性，必有 $f\in I_p$ 或 $g\in I_p$。

  反之任意素理想 $\mathfrak{p}\in\mathrm{Spec}(K[\vec{x}])$，在整环商域 $\operatorname{Frac}(K[\vec{x}]/\mathfrak{p})$ 的代数闭包中，$(\bar{x}_1,\dots,\bar{x}_n)$ 的完全型恰好满足 $I_p=\mathfrak{p}$。故 $S_n(K)\leftrightarrow\mathrm{Spec}(K[x_1,\dots,x_n])$ 为自然双射。

  **(2) $S_1(K)$ 与 Krull 维数直觉**：因为 $K[x]$ 是主理想整环（PID），其全部素理想只有：(a) 极大理想 $(x-c)$（$c\in K$），对应孤立型 $x=c$（仅 $1$ 个实现，故 $\mathrm{RM}=0$）；(b) 零理想 $(0)$，对应唯一超越泛型 $\{f(x)\neq 0 : f\in K[x]\setminus\{0\}\}$（因任意两个非零多项式的零点集之补皆余有限，$\mathrm{RM}=1$）。高维情形下，若素理想 $\mathfrak{p}$ 定义的不可约仿射簇 $V(\mathfrak{p})$ 的 Krull 维数为 $d$，则 $V(\mathfrak{p})$ 可沿超平面切出无穷族互不相交的 $d-1$ 维闭子簇（如 $f(x)=c$, $c\in K$），并按对 $d$ 的归纳即证 $\mathrm{RM}(\mathfrak{p}) = \dim V(\mathfrak{p})$（Zariski 拓扑下不可约闭集对应 $\mathrm{dM}=1$）。

### 5.5

**第一步：证明 $\mathcal{P}=\mathcal{M}$**。假设 $\mathcal{P}\preceq\mathcal{M}$ 是 $M_0\cup D(\mathcal{M})$ 上的素模型（由 $\omega$-稳定性存在）。由于 $D(\mathcal{M})\subseteq P\subseteq M$，故强极小公式 $\delta(x)$（定义于 $M_0\subseteq P$）在两模型上的实现集合完全相同：$\delta(\mathcal{P}) = D(\mathcal{M}) = \delta(\mathcal{M})$。因 $\delta$ 是无限公式，若 $\mathcal{P}\neq\mathcal{M}$（即 $\mathcal{P}\precneqq\mathcal{M}$），则三元组 $(\mathcal{P},\mathcal{M},\delta)$ 恰好构成 $T$ 的一个 Vaughtian 对，与题设“无 Vaughtian 对”直接矛盾。故必有 $\mathcal{P}=\mathcal{M}$。

  **第二步：确定不可数模型维数并得出同构**。设 $\mathcal{M},\mathcal{N}\models T$ 是任意两个基数均为不可数基数 $\lambda > \aleph_0$ 的模型。因 $\mathcal{M}_0$ 为 $T$ 的素模型，可将其视为二者的公共初等子结构 $\mathcal{M}_0\preceq\mathcal{M},\mathcal{N}$（$|M_0|=\aleph_0$）。由第一步，$\mathcal{M}$ 是 $M_0\cup D(\mathcal{M})$ 上的素模型，故其基数上界由素模型构造中的 $|M_0\cup D(\mathcal{M})| + |\mathcal{L}|$ 决定：

$$
\lambda = |M| = \max\bigl(\aleph_0,\, |D(\mathcal{M})|\bigr) \implies |D(\mathcal{M})| = \lambda.
$$

  在强极小集 $D$ 上取相对于 $M_0$ 的预几何独立基 $B_M\subseteq D(\mathcal{M})$。因每个元素落在某个有限子集 $B_0\subseteq B_M$ 加上 $M_0$ 的代数闭包中（每个有限公式仅贡献有限元），故 $|D(\mathcal{M})|\le \max(\aleph_0, |B_M|)$，从而 $|B_M| = \lambda$。同理 $\mathcal{N}$ 中的独立基 $B_N\subseteq D(\mathcal{N})$ 也满足 $|B_N|=\lambda$。

  任取双射 $f:B_M\to B_N$。因为 $B_M,B_N$ 在 $D$ 上是相对 $M_0$ 的 $\mathrm{acl}$-独立集，按强极小集上唯一独立元类型性质（对任一未落入 $\mathrm{acl}(M_0\cup B_0)$ 的 $b\in D$，其完全型 $\mathrm{tp}(b/M_0\cup B_0)$ 均由“$\delta(x)$ 且避开所有 $\mathrm{acl}(M_0\cup B_0)$ 中的有限定义集”唯一确定），映射 $f\cup\mathrm{id}_{M_0}$ 构成初等映射。由 $\mathrm{acl}$ 闭包及素模型的唯一性（向后往返或孤立型延伸），该初等映射延拓为从 $M_0\cup D(\mathcal{M})$ 之素模型 $\mathcal{M}$ 到 $M_0\cup D(\mathcal{N})$ 之素模型 $\mathcal{N}$ 的同构 $\mathcal{M}\cong\mathcal{N}$。故 $T$ 对一切不可数基数 $\lambda$ 均范畴。

### 5.6

下面纯标准库 Python 脚本验证 Paley 图 $P_p$（$p\equiv 1\pmod{4}$ 素数）的 $k$-扩张公理最高阶数，并在 ${\mathbb{F}}_2^4$ 预几何中随机生成多个极大 $\mathrm{acl}$-独立基验证基数恒等于 $4$。

```python
import itertools, random

def is_qr(x, p):
    x %= p
    return x != 0 and pow(x, (p - 1) // 2, p) == 1

def satisfies_ext(p, k):
    for S in itertools.combinations(range(p), k):
        for mask in range(1 << k):
            if not any(
                z not in S and all(is_qr(z - S[i], p) == bool((mask >> i) & 1) for i in range(k))
                for z in range(p)
            ):
                return False
    return True

for p in (5, 13, 17, 29, 37, 41):
    max_k = 0
    for k in (1, 2, 3):
        if satisfies_ext(p, k):
            max_k = k
        else:
            break
    print(f"Paley({p:2d}): max k-extension satisfied (up to 3) = {max_k}")

# F-2 to 4 极大 acl-独立基基数校验
def acl_f2(gens):
    span = {0}
    for g in gens:
        span |= {x ^ g for x in span}
    return span

rng = random.Random(2026)
sizes = []
all_vecs = list(range(1, 16))
for _ in range(20):
    order = all_vecs[:]
    rng.shuffle(order)
    basis, closed = [], {0}
    for v in order:
        if v not in closed:
            basis.append(v)
            closed = acl_f2(basis)
    sizes.append(len(basis))
print("F_2^4 maximal acl-independent basis sizes (20 trials):", set(sizes))
```

  运行结果显示：$20$ 次随机顺序贪心构造出的 ${\mathbb{F}}_2^4$ 极大 $\mathrm{acl}$-独立集大小恒为 $\{4\}$，验证了预几何维数的良定义性；同时 Paley 图随素数增大逐步满足更高阶的 Rado 扩张公理：$p=5$ 时最高阶数为 $1$，$p=13,17$ 时为 $2$，$p=29,37,41$ 时达到测试上限 $3$。

## 第 6 章\quado-极小性、NIP 理论与模型论群

### 6.1

**(1) 整数集 ${\mathbb{Z}}$ 不可定义**：由 Tarski–Seidenberg 定理，实闭域 $({\mathbb{R}},+,\cdot,<,0,1)$ 是 $o$-极小结构，即其一切带参数一阶可定义一元子集必为**有限个单点与开区间之并**。而 ${\mathbb{Z}}\subseteq{\mathbb{R}}$ 包含无穷多个孤立点且不包含任何非空开区间（任意开区间 $(a,b)$ 均含非整数实数），故 ${\mathbb{Z}}$ 无法写成有限个点与开区间之并。因此 ${\mathbb{Z}}$ 不可在该结构中一阶定义。

  **(2) 正弦函数 $\sin$ 不可定义**：反设 $\sin:{\mathbb{R}}\to{\mathbb{R}}$ 的图像可在该结构中一阶定义。则公式

$$
\psi(x) \;\coloneqq\; \bigl(\sin x = 0\bigr)
$$

  将定义出集合 $\pi{\mathbb{Z}} = \{k\pi : k\in{\mathbb{Z}}\}\subseteq{\mathbb{R}}$。该集合同样为无限离散点集、不含任何非空开区间，与 $o$-极小性直接矛盾。故 $\sin$ 不可一阶定义。

### 6.2

**下界 $\mathrm{VC}(\mathcal{H})\ge 3$**：取不共线三点 $A=(0,0)$、$B=(1,0)$、$C=(0,1)$。它们组成三角形的 $8$ 个子集均可由闭半平面精确截出：空集（如 $x\le -1$）、全集（$x\ge -1$）、单点（如 $x+y\le 0$ 仅含 $A$；$x\ge 1$ 仅含 $B$；$y\ge 1$ 仅含 $C$）、双点（如 $y\le 0$ 含 $\{A,B\}$；$x\le 0$ 含 $\{A,C\}$；$x+y\ge 1$ 含 $\{B,C\}$）。故 $\mathcal{H}$ 打碎 $\{A,B,C\}$，从而 $\mathrm{VC}(\mathcal{H})\ge 3$。

  **上界 $\mathrm{VC}(\mathcal{H})\le 3$**：任取 ${\mathbb{R}}^2$ 中 $4$ 个互异点组成的集合 $S$。由平面 **Radon 定理**（证明只需求解齐次线性方程组 $\sum_{i=1}^4 \lambda_i p_i = \mathbf{0},\;\sum_{i=1}^4 \lambda_i = 0$，因 $3$ 个方程 $4$ 个未知数必有非零解，按 $\lambda_i$ 正负号分为非空不相交两子集 $S_+, S_-$ 并归一化），必存在划分 $S = S_+\sqcup S_-$（均非空）使得两者的凸包相交：$\operatorname{conv}(S_+)\cap\operatorname{conv}(S_-)\neq\emptyset$。由于任意闭半平面 $H$ 及其补集（开半平面 $H^c$）均为**凸集**，不存在任何闭半平面同时包含 $S_+$ 且避开 $S_-$（否则 $\operatorname{conv}(S_+)\subseteq H$ 且 $\operatorname{conv}(S_-)\subseteq H^c$，与凸包相交矛盾）。故没有任何 $4$ 点集能被打碎，即 $\mathrm{VC}(\mathcal{H})=3$。

### 6.3

**(1) 有限或含开区间**：设 $H\le G$ 是可定义子群。因 $\dim G = 1$ 且 $H\subseteq G$ 可定义，由 $o$-极小胞腔分解，$H$ 仅由有限个 $0$-维点与有限个 $1$-维开区间组成。若 $H$ 不含任何 $1$-维开区间，则 $H$ 有限；若 $H$ 含某非空开区间 $I$，则对任意 $h\in H$，左平移 $hI$ 亦含于 $H$（在群拓扑下 $H$ 是开子群，同时其补集是其他陪集之并故亦为闭子群）。记 $G^0$ 为 $G$ 的单位连通分支，它在 $G$ 中指数有限。含开区间的 $H$ 既开又闭，故 $H\supseteq G^0$；$G$ 定义连通时即得 $H=G$。因此每个可定义子群或有限，或包含 $G^0$，后者只有有限多个，故严格递降的可定义子群链必在有限步内终止，即 $G$ 满足 DCC。

  **(2) 无挠 $1$-维 $o$-极小群必阿贝尔**：设 $G$ 定义连通且无挠，任取 $g\in G\setminus\{e\}$，考察中心化子 $C_G(g)=\{x\in G : xg=gx\}$。因 $G$ 无挠，诸幂 $g^n$（$n\in{\mathbb{Z}}$）互异且都属于 $C_G(g)$，故可定义子群 $C_G(g)$ 无限；由 (1) 得 $C_G(g)=G$，即 $g$ 属于中心。$g$ 任意，故 $G$ 为阿贝尔群。

### 6.4

记 $\mathrm{fr}(X)\coloneqq\overline{X}\setminus X$（拓扑闭包减去自身）。首先用 $n=1$ 完整验证：在 $o$-极小结构中，非空 $X\subseteq M$ 写为有限个点 $\{p_1,\dots,p_r\}$ 与开区间 $(a_1,b_1),\dots,(a_s,b_s)$ 之并。若 $s=0$（$\dim X=0$），$X$ 为有限集，在 Hausdorff 序拓扑下已闭，故 $\overline{X}\setminus X=\emptyset$，维数为 $-1 < 0$。若 $s\ge 1$（$\dim X=1$），闭区间端点的并集含于有限集合 $\{a_j, b_j\}_{j=1}^s$ 内，故 $\overline{X}\setminus X$ 为有限集，维数为 $0 < 1$。

  设 $n\ge 2$ 且结论对 $n-1$ 成立。对 $Y\subseteq M^n$ 与 $t\in M$，记 $Y$ 中第 $i$ 坐标等于 $t$ 的纤维为 $Y_t\subseteq M^{n-1}$。

  **引理**：对每个坐标 $i$，集合 $F_i\coloneqq\{t\in M : (\overline{X})_t\neq\overline{X_t}\}$ 有限。反设不然，则由 $o$-极小性 $F_i$ 含某开区间 $I$。恒有 $\overline{X_t}\subseteq(\overline{X})_t$，故对每个 $t\in I$ 存在开盒 $U\subseteq M^{n-1}$ 满足 $U\cap X_t=\emptyset$ 而 $U\cap(\overline{X})_t\neq\emptyset$。把 $U$ 稍作内缩，两条仍成立，故以 $2(n-1)$ 个端点为坐标，全体这样的 $U$ 构成的集合 $S_t$ 有内点。于是可定义集 $S\coloneqq\{(t,U) : t\in I,\; U\in S_t\}$ 达到满维数 $1+2(n-1)$，由胞腔分解它含一个开盒，即存在开区间 $J\subseteq I$ 与一个*固定*的 $U$，使 $U\in S_t$ 对一切 $t\in J$ 成立。此时开集 $J\times U$（$J$ 置于第 $i$ 坐标）与 $X$ 不交，从而与 $\overline{X}$ 不交，这与 $U\cap(\overline{X})_t\neq\emptyset$ 矛盾。

  **归纳步**：当 $t\notin F_i$ 时，$\mathrm{fr}(X)_t=\overline{X_t}\setminus X_t=\mathrm{fr}(X_t)$，由归纳假设 $X_t\neq\emptyset$ 时 $\dim\mathrm{fr}(X)_t<\dim X_t$，而 $X_t=\emptyset$ 时 $\mathrm{fr}(X)_t=\emptyset$。再由胞腔分解给出的纤维维数公式 $\dim Y=\max_e\bigl(e+\dim\{t : \dim Y_t=e\}\bigr)$，$\mathrm{fr}(X)$ 中第 $i$ 坐标不属于 $F_i$ 的部分维数小于 $\dim X$。对 $i=1,\dots,n$ 各用一次，$\mathrm{fr}(X)$ 剩下的点全部落在有限集 $F_1\times\cdots\times F_n$ 中。故 $\dim X\ge 1$ 时 $\dim\mathrm{fr}(X)<\dim X$；而 $\dim X=0$ 时 $X$ 为有限集，已闭，$\mathrm{fr}(X)=\emptyset$。

### 6.5

反设 Baldwin–Saxl 引理不成立：即对每个正整数 $n\ge 1$，均存在参数 $\vec{b}_1,\dots,\vec{b}_n$ 使有限交 $K\coloneqq\bigcap_{i=1}^n H_{\vec{b}_i}$ **严格小于**任意省去一个因子的子交 $K_{\setminus j}\coloneqq\bigcap_{i\neq j} H_{\vec{b}_i}$。由此对每个子集 $S\subseteq\{1,\dots,n\}$，取 $g_S$ 定义如下：对每个 $j\in\{1,\dots,n\}$，挑选元素 $a_j \in K_{\setminus j}\setminus H_{\vec{b}_j}$（这保证了 $a_j\in H_{\vec{b}_i} \iff i\neq j$）。现对任意子集 $S\subseteq\{1,\dots,n\}$，直接利用**群乘法**构造乘积元素

$$
g_S \;\coloneqq\; \prod_{j\in S} a_j \quad (\text{按固定下标序相乘}).
$$

  检查 $g_S$ 是否落在子群 $H_{\vec{b}_i}$ 中：对于所有 $j\neq i$，因 $a_j\in H_{\vec{b}_i}$ 且 $H_{\vec{b}_i}$ 是子群，这些因子全部被吸收；唯独当 $i\in S$ 时，单独出现了一个不属于 $H_{\vec{b}_i}$ 的因子 $a_i$。将 $g_S$ 写为 $u \cdot a_i \cdot v$（其中 $u,v\in H_{\vec{b}_i}$），由子群封闭性知：

$$
g_S \in H_{\vec{b}_i} \iff a_i \in H_{\vec{b}_i}, \quad \text{后者为假。}
$$

  因此精确得出：

$$
\mathbb{M}\models \varphi(g_S, \vec{b}_i) \iff i\notin S \qquad (\forall S\subseteq\{1,\dots,n\},\;\forall i\in\{1,\dots,n\}).
$$

  这意味着固定公式 $\psi(\vec{y}, x) \coloneqq \neg\varphi(x, \vec{y})$ 能够在任意大尺寸 $n$ 上打碎 $\{\vec{b}_1,\dots,\vec{b}_n\}$（即具有独立性质 IP，从而特别地通过紧致性给出序性质 OP——仅取前缀集 $S_k=\{1,\dots,k\}$ 即得 $\varphi(g_{S_k}, \vec{b}_i) \iff k < i$）。这与背景理论 $T$ 的稳定性直接矛盾。故必存在统一上界 $n$（不超过 $\varphi$ 的对偶 VC 维，即 $\psi$ 的 VC 维）。（注意该证明甚至仅用到了 NIP 而非全部稳定性。）

### 6.6

下面纯标准库 Python 脚本在高度界 $H\in\{10, 50, 200\}$ 下精确枚举既约有理数 $x=p/q$（$0\le p\le H,\; 1\le q\le H$），统计超越指数曲线 $y=e^x$ 与代数抛物线 $y=x^2$ 上同样满足有理高度 $\le H$ 的有理点个数。

```python
import math

def reduced_rationals_pos(H):
    rats = [(0, 1)]
    for q in range(1, H + 1):
        for p in range(1, H + 1):
            if math.gcd(p, q) == 1:
                rats.append((p, q))
    return rats

def count_points(H):
    import bisect
    rats = reduced_rationals_pos(H)
    # 精确检验 y = x squared (约分后分子分母 <= H)
    alg_cnt = 1  # (0, 0)
    for p, q in rats:
        if p == 0: continue
        if p * p <= H and q * q <= H:
            alg_cnt += 1
    # 排序有理值并以二分查找检验 y = exp(x) 是否接近高度 <= H 有理点
    rat_vals = sorted((r / s, r, s) for r, s in rats)
    keys = [t[0] for t in rat_vals]
    exp_pts = []
    for p, q in rats:
        val = math.exp(p / q)
        if val > H + 1e-9:
            continue
        if p == 0:
            exp_pts.append((0, 1, 1, 1))
        else:
            idx = bisect.bisect_left(keys, val)
            for j in (idx - 1, idx):
                if 0 <= j < len(rat_vals) and abs(val - rat_vals[j][0]) < 1e-12:
                    exp_pts.append((p, q, rat_vals[j][1], rat_vals[j][2]))
    return alg_cnt, len(exp_pts), exp_pts

for H in (10, 50, 200):
    alg_c, exp_c, pts = count_points(H)
    print(f"H={H:3d}: parabola y=x^2 pts={alg_c:4d}, exp curve y=e^x pts={exp_c} {pts}")
```

  运行结果显示：抛物线 $y=x^2$ 在 $H=10, 50, 200$ 上的有理点数从数个迅速增至百余个（按 $\Theta(H)$ 多项式增长），而超越曲线 $y=e^x$ 在全部测试高度下仅命中唯一平凡有理点 $(0, 1)$（事实上由 Lindemann–Weierstrass 定理，对一切非零有理数 $x$，$e^x$ 皆为超越数），鲜明印证了 Pila–Wilkie 定理对超越部分有理点稀疏性的刻画。

## 第 7 章\quad超积、Ł o\'s 定理与非标准分析

### 7.1

在环语言 $\mathcal{L}_{\mathrm{ring}}=\{0,1,+,-,\cdot\}$ 中，理论 $\mathrm{ACF}_0$ 的公理包括：有限条域公理、无穷多条“$n$ 次首一多项式必有根”的句子

$$
\rho_n \;\coloneqq\; \forall a_0\cdots\forall a_{n-1}\,\exists x\,\bigl(x^n + a_{n-1}x^{n-1} + \cdots + a_0 = 0\bigr) \qquad (n\ge 1),
$$

  以及无穷多条特征 $0$ 公理 $\chi_m \coloneqq (\underbrace{1+\dots+1}_{m\text{ 次}} \neq 0)$（$m\ge 2$）。

- **域公理与 $\rho_n$**：对任意素数 $p\in P$，代数闭域 $\overline{{\mathbb{F}}_p}$ 均满足全部域公理与每条 $\rho_n$。故对应指标集皆为全集 $P\in\mathcal{U}$。由 Ł{}o\'s 定理，$K\models\text{域公理}\cup\{\rho_n : n\ge 1\}$。
- **特征 $0$ 公理 $\chi_m$**：固定任意 $m\ge 2$，使 $\overline{{\mathbb{F}}_p}\models\chi_m$ 失败的素数仅可能是 $m$ 的素因子（至多**有限**个）。因 $\mathcal{U}$ 是**非主超滤子**（包含全部余有限集），集合 $\{p\in P : p\nmid m\} = \{p\in P : \overline{{\mathbb{F}}_p}\models\chi_m\}$ 属于 $\mathcal{U}$。再由 Ł{}o\'s 定理，$K\models\chi_m$（$\forall m\ge 2$）。

  综上 $K\models\mathrm{ACF}_0$。

### 7.2

**(1) ${\mathbb{N}}$ 是 ${}^*{\mathbb{N}}$ 的外集**：在标准自然数 ${\mathbb{N}}$ 中，数学归纳法断言：任意满足 $0\in S$ 且 $\forall n\,(n\in S\to n+1\in S)$ 的子集 $S\subseteq{\mathbb{N}}$ 都等于 ${\mathbb{N}}$。经迁移原理，对 ${}^*{\mathbb{N}}$ 的任意**内集** $S\subseteq {}^*{\mathbb{N}}$，只要 $0\in S$ 且 $\forall n\in {}^*{\mathbb{N}}\,(n\in S\to n+1\in S)$，必有 $S = {}^*{\mathbb{N}}$。

  现在反设 ${\mathbb{N}}\subseteq {}^*{\mathbb{N}}$ 是内集。显有 $0\in{\mathbb{N}}$ 且 ${\mathbb{N}}$ 对后继 $n\mapsto n+1$ 封闭，由内归纳原则立得 ${\mathbb{N}} = {}^*{\mathbb{N}}$，但这与非主超滤子存在无限大元 $\omega=[(1,2,3,\dots)]\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 矛盾。故 ${\mathbb{N}}$ 必为外集。

  **(2) 溢出原理**：设 $A\subseteq {}^*{\mathbb{N}}$ 为内集且 ${\mathbb{N}}\subseteq A$。若结论不成立，则不存在无限大 $\nu\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 使 $\{0,1,\dots,\nu\}\subseteq A$。换言之，对任意满足“$\forall k\le x,\; k\in A$”的 $x\in {}^*{\mathbb{N}}$，必有 $x\in{\mathbb{N}}$。考察内集

$$
B \;\coloneqq\; \bigl\{x\in {}^*{\mathbb{N}} \;\big|\; \forall k\le x,\; k\in A\bigr\}.
$$

  因 $A$ 是内集且 $B$ 由带参一阶公式从 $A$ 定义出，故 $B$ 仍是**内集**。一方面，因 ${\mathbb{N}}\subseteq A$ 且标准自然数 $x$ 的一切前驱亦在 ${\mathbb{N}}$ 中，有 ${\mathbb{N}}\subseteq B$；另一方面由反设知 $B\subseteq{\mathbb{N}}$。故 $B = {\mathbb{N}}$，推出 ${\mathbb{N}}$ 为内集，与 (1) 矛盾。因此必存在无限大 $\nu\in {}^*{\mathbb{N}}\setminus{\mathbb{N}}$ 使 $\{0,1,\dots,\nu\}\subseteq A$。

### 7.3

按非标准刻画，只需证明：对任意 $x, y\in {}^*[a, b]$，只要 $x\approx y$，便有 ${}^*f(x)\approx {}^*f(y)$。

  设 $x, y\in {}^*[a, b]$ 且 $x\approx y$。因 $a\le x\le b$，$x$ 是有限超实数；由命题 7.1 取其唯一标准部分 $r\coloneqq\operatorname{st}(x)\in{\mathbb{R}}$。因 $a\le x\le b$ 且 $\operatorname{st}$ 保序，有 $a = \operatorname{st}(a)\le r\le \operatorname{st}(b) = b$，即 $r\in[a,b]$（这正是 $[a,b]$ 紧致的体现）。又由 $y\approx x\approx r$，得 $y$ 同样无限接近同一个标准点 $r\in[a,b]$。

  因为标准函数 $f$ 在点 $r\in[a,b]$ 处连续，应用连续性的非标准刻画（若 $z\in {}^*[a,b]$ 且 $z\approx r$ 则 ${}^*f(z)\approx f(r)$）：

$$
{}^*f(x) \approx f(r) \qquad\text{且}\qquad {}^*f(y) \approx f(r).
$$

  由无限接近关系 $\approx$ 的对称性与传递性，立得 ${}^*f(x)\approx {}^*f(y)$。故 $f$ 在 $[a,b]$ 上一致连续。

### 7.4

用反证法。假设开覆盖 $\{U_i\}_{i\in I}$ 不存在任何有限子覆盖。考虑 ${}^*{\mathbb{R}}$ 中的一族内集 $\{C_i\}_{i\in I}$，其中 $C_i \coloneqq {}^*[a,b] \setminus {}^*U_i$。因假设无有限子覆盖，对任意有限子集 $F\subseteq I$，标准集合 $[a,b]\setminus\bigcup_{i\in F} U_i$ 非空；由迁移原理，有限交 $\bigcap_{i\in F} C_i = {}^*\bigl([a,b]\setminus\bigcup_{i\in F} U_i\bigr)$ 也非空。

  注意一般指标集 $I$ 可能不可数，故在足够饱和（$|I|^+$-饱和，或预先在实数集上用第二可数性/Lindelöf 性质将 $\{U_i\}$ 约简为可数开子覆盖 $\{U_{i_k}\}_{k<\omega}$）的超实数 ${}^*{\mathbb{R}}$ 中，直接调用引理 7.2(2) 的 **$\aleph_1$-饱和性**：对递减非空内集族 $D_m \coloneqq \bigcap_{k=0}^m ({}^*[a,b]\setminus {}^*U_{i_k})$，其交集非空。取出公共点 $x^*\in {}^*[a,b]$，满足对*每个* $k<\omega$ 均有 $x^*\notin {}^*U_{i_k}$。

  由于 $x^*\in {}^*[a,b]$ 有限，令 $r\coloneqq\operatorname{st}(x^*)\in[a,b]$。因为 $\{U_{i_k}\}$ 覆盖 $[a,b]$，必存在某个下标 $k_0$ 使 $r\in U_{i_{k_0}}$。又 $U_{i_{k_0}}$ 为开集，存在标准正实数 $\delta>0$ 使 $(r-\delta, r+\delta)\subseteq U_{i_{k_0}}$。经迁移原理得 ${}^*(r-\delta, r+\delta)\subseteq {}^*U_{i_{k_0}}$。但因 $x^*\approx r$，必有 $r-\delta < x^* < r+\delta$，故 $x^*\in {}^*U_{i_{k_0}}$，矛盾。因此必存在有限子覆盖。

### 7.5

**(1) 几乎处处/处处等式与可测性**：任取 $\omega\in\Omega=\{0,1,\dots,H-1\}$，记 $x\coloneqq\omega/H\in {}^*[0,1]$，则 $r\coloneqq\operatorname{st}(x)\in[0,1]$。由于标准函数 $f:[0,1]\to{\mathbb{R}}$ 在 $r$ 处连续，由 $x\approx r$ 立刻得到 $g(\omega) = {}^*f(x) \approx f(r)$，故 $\operatorname{st}(g(\omega)) = f(\operatorname{st}(\omega/H))$ 处处成立。进一步，对任意实数 $c\in{\mathbb{R}}$，证明子集 $E_c\coloneqq\{\omega\in\Omega : \operatorname{st}(g(\omega))\le c\}$ Loeb 可测：写

$$
E_c = \bigcap_{m=1}^\infty \underbrace{\bigl\{\omega\in\Omega : g(\omega) < c + \tfrac{1}{m}\bigr\}}_{\text{内集 } A_m \in \mathcal{A}}.
$$

  因 $L(\mathcal{A})$ 是 $\sigma$-代数且含全部内集，故 $E_c$ 为可数个内集之交，从而 Loeb 可测。

  **(2) 积分相等**：因为 $f$ 在 $[0,1]$ 上连续，故黎曼可积。对每个标准正整数 $n$，将 $[0,1]$ 均匀分为 $n$ 段，记下黎曼和 $s_n\le\int_0^1 f\le S_n$（上黎曼和），满足 $S_n - s_n \to 0$。记 $M\coloneqq\max|f|$。对标准的 $m\ge 1$，每个长 $1/n$ 的小段所含分点 $k/m$ 的个数与 $m/n$ 至多相差 $1$，故 $m$ 点黎曼和介于 $s_n-\frac{nM}{m}$ 与 $S_n+\frac{nM}{m}$ 之间。经迁移原理对无限大超自然数 $H$ 亦有：

$$
s_n - \frac{nM}{H} \;\le\; \frac{1}{H}\sum_{k=0}^{H-1} {}^*f\!\left(\frac{k}{H}\right) \;\le\; S_n + \frac{nM}{H} \qquad (\forall n\ge 1),
$$

  其中 $\frac{nM}{H}$ 为无穷小。取标准部分并令 $n\to\infty$，夹逼立得 $\operatorname{st}\!\left(\frac{1}{H}\sum_{k=0}^{H-1} {}^*f(k/H)\right) = \int_0^1 f(x)\,\mathrm{d} x$。

  另一方面，由于 $f$ 在 $[0,1]$ 上有界（$|f|\le M$），对任意标准 $\varepsilon > 0$，将 $[-M, M]$ 有限剖分为间隔 $<\varepsilon$ 的区间 $I_1,\dots,I_r$（左端点 $y_j$）。令内部集合 $B_j\coloneqq\{\omega\in\Omega : g(\omega)\in {}^*I_j\}\in\mathcal{A}$，则 $\{B_j\}$ 划分 $\Omega$，且在 $B_j$ 上恒有 $|g(\omega)-y_j|<\varepsilon$ 与 $|\operatorname{st}(g(\omega))-y_j|\le\varepsilon$。比较两项积分：

$$
\begin{aligned}
\left|\operatorname{st}\!\left(\frac{1}{H}\sum_{\omega\in\Omega} g(\omega)\right) - \sum_{j=1}^r y_j \mu_L(B_j)\right| &\le \varepsilon, \\
    \left|\int_\Omega \operatorname{st}(g(\omega))\,\mathrm{d}\mu_L(\omega) - \sum_{j=1}^r y_j \mu_L(B_j)\right| &\le \varepsilon
\end{aligned}
$$

  （此处用到了 $\mu_L(B_j)=\operatorname{st}(|B_j|/H)$）。由 $\varepsilon > 0$ 任意性，立得两者严格相等，全部等于 $\int_0^1 f(x)\,\mathrm{d} x$。

### 7.6

下面 Python（NumPy）脚本模拟 $5000$ 条 $N=10^4$ 步标度对称随机游走，统计其运行极大值 $M_1$ 的经验尾概率，并与布朗运动反射原理理论值 $\operatorname{erfc}(a/\sqrt{2})$ 对照。

```python
import math, numpy as np

rng = np.random.default_rng(7)
N, M = 10000, 5000
steps = rng.choice([-1.0, 1.0], size=(M, N)) / math.sqrt(N)
W = np.cumsum(steps, axis=1)
max_W = np.maximum(0.0, np.max(W, axis=1))
for a in (0.5, 1.0, 1.5, 2.0):
    emp = float(np.mean(max_W >= a))
    theo = math.erfc(a / math.sqrt(2.0))
    print(f"a={a:.1f}: emp P(M_1>=a)={emp:.4f}, theory erfc(a/sqrt2)={theo:.4f}, err={abs(emp-theo):.4f}")
```

  运行结果显示：在全部四个阈值 $a\in\{0.5, 1.0, 1.5, 2.0\}$ 上，经验尾概率与反射原理理论值 $\operatorname{erfc}(a/\sqrt{2})$ 高度吻合（误差在 $10^{-2}$ 以内，受 $O(M^{-1/2})$ 采样涨落与 $O(N^{-1/2})$ 离散边界效应共同控制），直观印证了 Anderson 定理。

## 第 8 章\quadZFC 公理、序数/基数算术与可构造宇宙 $L$

### 8.1

反设存在序列 $x:\omega\to V$ 满足对所有 $n\in\omega$ 均有 $x(n+1)\in x(n)$。由替换公理（作用在无穷集 $\omega$ 与函数 $n\mapsto x(n)$ 上），像集

$$
S \;\coloneqq\; \{x(n) : n\in\omega\}
$$

  是一个非空集合（因 $x(0)\in S$）。应用基础公理于 $S$，必存在元素 $y\in S$ 使得 $y\cap S = \emptyset$。按 $S$ 的定义，存在 $k\in\omega$ 使 $y = x(k)$。但此时 $x(k+1)$ 既属于 $S$ 又属于 $x(k)=y$，故 $x(k+1)\in y\cap S$，与 $y\cap S=\emptyset$ 矛盾。因此 ZF 中不存在无穷递降 $\in$-链。

### 8.2

**(1) 左分配律**：固定 $\alpha,\beta$，对序数 $\gamma$ 作超限归纳。

- $\gamma=0$：$\alpha\cdot(\beta+0)=\alpha\cdot\beta=\alpha\cdot\beta+0=\alpha\cdot\beta+\alpha\cdot 0$。
- 后继 $\gamma=\delta+1$：利用加法结合律与归纳假设，

$$
\alpha\cdot(\beta+(\delta+1)) = \alpha\cdot((\beta+\delta)+1) = \alpha\cdot(\beta+\delta)+\alpha = (\alpha\cdot\beta+\alpha\cdot\delta)+\alpha = \alpha\cdot\beta+(\alpha\cdot\delta+\alpha) = \alpha\cdot\beta+\alpha\cdot(\delta+1).
$$
- 极限 $\gamma=\lambda$：因 $\beta+\lambda=\sup_{\delta<\lambda}(\beta+\delta)$ 且 $\alpha\cdot(-)$ 与 $(\alpha\cdot\beta)+(-)$ 均在极限处连续，

$$
\alpha\cdot(\beta+\lambda)=\sup_{\delta<\lambda}\alpha\cdot(\beta+\delta)=\sup_{\delta<\lambda}(\alpha\cdot\beta+\alpha\cdot\delta)=\alpha\cdot\beta+\sup_{\delta<\lambda}(\alpha\cdot\delta)=\alpha\cdot\beta+\alpha\cdot\lambda.
$$

  **(2) 具体计算与右分配律反例**：

- $(\omega+1)\cdot\omega = \sup_{n<\omega} (\omega+1)\cdot n$。由有限归纳得 $(\omega+1)\cdot 1=\omega+1$，若 $(\omega+1)\cdot n = \omega\cdot n + 1$（$n\ge 1$），则 $(\omega+1)\cdot(n+1)=(\omega\cdot n+1)+(\omega+1)=\omega\cdot n+(1+\omega)+1=\omega\cdot n+\omega+1=\omega\cdot(n+1)+1$。取上确界得 $(\omega+1)\cdot\omega = \sup_{n<\omega}(\omega\cdot n+1) = \omega^2$。
- $\omega\cdot(\omega+1) = \omega\cdot\omega + \omega = \omega^2 + \omega$。
- $\omega\cdot\omega + 1\cdot\omega = \omega^2 + \omega$。

  由于 $(\omega+1)\cdot\omega = \omega^2 < \omega^2+\omega = \omega\cdot\omega + 1\cdot\omega$，右分配律失败。

### 8.3

**(a) 交集封闭性**：设 $\gamma<\kappa$ 且 $\{C_\xi\}_{\xi<\gamma}$ 为 $\kappa$ 中 Club 集族，令 $C\coloneqq\bigcap_{\xi<\gamma} C_\xi$。

- *闭性*：设极限序数 $\alpha<\kappa$ 满足 $\sup(C\cap\alpha)=\alpha$。因 $C\subseteq C_\xi$，对每个 $\xi<\gamma$ 均有 $\sup(C_\xi\cap\alpha)=\alpha$；由 $C_\xi$ 闭得 $\alpha\in C_\xi$，故 $\alpha\in C$。
- *无界性*：任给 $\beta_0<\kappa$，用递归构造递增序列 $\{\beta_n\}_{n<\omega}$：给定 $\beta_n<\kappa$，对每个 $\xi<\gamma$ 选出 $c_{n,\xi}\in C_\xi$ 使 $c_{n,\xi}>\beta_n$（因 $C_\xi$ 无界）。由于 $\gamma<\kappa$ 且 $\kappa$ 正则，令 $\beta_{n+1}\coloneqq\sup_{\xi<\gamma} c_{n,\xi} < \kappa$。再因 $\operatorname{cf}(\kappa)=\kappa>\omega$，极限 $\beta\coloneqq\sup_{n<\omega}\beta_n < \kappa$。对每个 $\xi<\gamma$，序列 $\{c_{n,\xi}\}_{n<\omega}\subseteq C_\xi\cap\beta$ 严格交替夹逼于 $\{\beta_n\}$ 间，故 $\sup(C_\xi\cap\beta)=\beta$；由 $C_\xi$ 闭得 $\beta\in C_\xi$，从而 $\beta\in C$ 且 $\beta>\beta_0$。

  **(b) 对角交封闭性**：令 $D\coloneqq\triangle_{\alpha<\kappa} C_\alpha=\{\beta<\kappa:\forall\alpha<\beta,\,\beta\in C_\alpha\}$。

- *闭性*：设极限序数 $\lambda<\kappa$ 满足 $\sup(D\cap\lambda)=\lambda$。任取 $\alpha<\lambda$，则 $\{\beta\in D : \alpha<\beta<\lambda\}$ 在 $\lambda$ 中无界；每个这样的 $\beta$ 均满足 $\beta\in C_\alpha$，故 $\sup(C_\alpha\cap\lambda)=\lambda$，由 $C_\alpha$ 闭得 $\lambda\in C_\alpha$。对一切 $\alpha<\lambda$ 皆成立，故 $\lambda\in D$。
- *无界性*：任给 $\beta_0<\kappa$，递归令 $\beta_{n+1}$ 为高于 $\beta_n$ 且同时落入 $\bigcap_{\alpha<\beta_n} C_\alpha$ 的序数（由 (a) 该交集无界且 $\beta_n<\kappa$）。令 $\beta\coloneqq\sup_{n<\omega}\beta_n<\kappa$（因 $\kappa$ 不可数正则）。对任一 $\alpha<\beta$，必存在 $N$ 使 $\alpha<\beta_N$，则对所有 $n\ge N$ 有 $\beta_{n+1}\in C_\alpha$，从而 $\sup(C_\alpha\cap\beta)=\beta$，故 $\beta\in C_\alpha$。于是 $\beta\in D$ 且 $\beta>\beta_0$。

### 8.4

假设某无限基数 $\mu$ 满足 $\operatorname{cf}(\mu)=\omega$，即存在严格递增共尾序列 $\mu_0<\mu_1<\cdots<\mu$ 使得 $\mu=\sup_{n<\omega}\mu_n$。令 $\kappa_n\coloneqq\mu_n$ 与 $\lambda_n\coloneqq\mu$（$\forall n<\omega$），则 $\kappa_n<\lambda_n$。由 König 不等式（定理 8.5），

$$
\mu \;=\; \sup_{n<\omega}\mu_n \;\le\; \sum_{n<\omega}\mu_n \;<\; \prod_{n<\omega}\mu \;=\; \mu^{\aleph_0}.
$$

  若假设 $2^{\aleph_0}=\mu$，则代入上式得

$$
2^{\aleph_0} \;=\; \mu \;<\; \mu^{\aleph_0} \;=\; (2^{\aleph_0})^{\aleph_0} \;=\; 2^{\aleph_0\cdot\aleph_0} \;=\; 2^{\aleph_0},
$$

  导出矛盾。因此 $2^{\aleph_0}$ 不可能等于任何共尾性为 $\omega$ 的基数。特别地，因为 $\aleph_\omega=\sup_{n<\omega}\aleph_n$ 且 $\aleph_{\omega_1+\omega}=\sup_{n<\omega}\aleph_{\omega_1+n}$ 的共尾性皆为 $\omega$，故 $2^{\aleph_0}\neq\aleph_\omega$ 且 $2^{\aleph_0}\neq\aleph_{\omega_1+\omega}$。

### 8.5

假设 $\mathrm{ZF}+(V=L)$（从而 AC 亦成立）。固定任意无限基数 $\kappa$，显然 $2^\kappa\ge\kappa^+$；以下证 $2^\kappa\le\kappa^+$，更具体地证明 $\mathcal{P}(\kappa)\subseteq L_{\kappa^+}$。

  任取子集 $a\subseteq\kappa$。$a\in L_{\kappa^+}$ 正是要证的结论，不可预先假设；由 $V=L$，把反射原理用于层级 $\{L_\beta\}$，可取极限序数 $\theta>\kappa$ 使 $a\in L_\theta$ 且 $L_\theta\models T_0$（$T_0$ 为凝聚引理所用的有限 ZF 片段）。

  令 $X\coloneqq\kappa\cup\{a\}\subseteq L_\theta$。对 $(L_\theta,\in)$ 的每条公式 $\exists y\,\varphi(y,\vec x)$ 配备 Skolem 函数（取 $<_L$-最小见证元），令 $M\prec L_\theta$ 为包含 $X$ 的最小初等子结构。因语言 $\mathcal{L}_\in$ 可数且 $|X|=\kappa\ge\aleph_0$，向下 Löwenheim–Skolem 估计给出

$$
|M| \;=\; \max(|X|,\aleph_0) \;=\; \kappa.
$$

  应用凝聚引理（引理 8.7）：$M$ 的 Mostowski 坍缩 $\pi:(M,\in)\cong (N,\in)$ 必有 $N=L_\alpha$ 对某个序数 $\alpha$ 成立。


- **验证 $\pi\upharpoonright\kappa=\mathrm{id}$**：因 $\kappa$ 是传递集且 $\kappa\subseteq M$，对 $\beta<\kappa$ 按超限归纳：假设对一切 $\gamma<\beta$ 有 $\pi(\gamma)=\gamma$。因 $\beta\subseteq\kappa\subseteq M$，按 Mostowski 递归定义得 $\pi(\beta)=\{\pi(\gamma):\gamma\in M\cap\beta\}=\{\gamma:\gamma<\beta\}=\beta$。
- **验证 $\pi(a)=a$**：由于 $a\subseteq\kappa\subseteq M$，有 $\pi(a)=\{\pi(\gamma):\gamma\in M\cap a\}=\{\gamma:\gamma\in a\}=a$。从而 $a=\pi(a)\in L_\alpha$。
- **验证 $\alpha<\kappa^+$**：因为 $\alpha = L_\alpha\cap\mathrm{Ord} \subseteq L_\alpha$ 且 $\pi$ 为双射，有 $|\alpha|\le |L_\alpha| = |M| = \kappa < \kappa^+$。因 $\kappa^+$ 是初始序数，故 $\alpha < \kappa^+$，于是 $a\in L_\alpha\subseteq L_{\kappa^+}$。

  因 $a\subseteq\kappa$ 任意，得 $\mathcal{P}(\kappa)\subseteq L_{\kappa^+}$。又对任意无限序数 $\beta$ 有 $|L_\beta|=|\beta|$，故

$$
2^\kappa \;=\; |\mathcal{P}(\kappa)| \;\le\; |L_{\kappa^+}| \;=\; |\kappa^+| \;=\; \kappa^+.
$$

  结合 Cantor 定理 $\kappa^+\le 2^\kappa$，即得 $2^\kappa = \kappa^+$。

### 8.6

下面 Python 脚本实现 `mostowski_collapse(nodes, edges)`：通过入度拓扑排序检验良基性（有环则报错），逐层验证外延性（前驱像集合唯一），计算 Mostowski 坍缩的规范集合记号与 Ackermann 编码，并分别测试 $4$-链与非外延反例。

```python
from collections import deque

def mostowski_collapse(nodes, edges):
    preds = {u: set() for u in nodes}
    succs = {u: set() for u in nodes}
    indeg = {u: 0 for u in nodes}
    for u, v in edges:  # u E v
        preds[v].add(u)
        succs[u].add(v)
        indeg[v] += 1
    # Topological sort checks well-foundedness for finite directed graphs
    q = deque([u for u in nodes if indeg[u] == 0])
    order = []
    while q:
        u = q.popleft()
        order.append(u)
        for v in succs[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    if len(order) != len(nodes):
        raise ValueError("Relation is not well-founded (contains a cycle).")
    # Check extensionality: distinct nodes must have distinct predecessor sets
    seen = {}
    for u in nodes:
        key = frozenset(preds[u])
        if key in seen:
            raise ValueError(f"Relation is not extensional: {seen[key]} and {u} share predecessors.")
        seen[key] = u
    # Compute collapse, Ackermann code, and von Neumann set notation
    ack = {}
    txt = {}
    for u in order:
        children = sorted(preds[u], key=lambda x: ack[x])
        ack[u] = sum(1 << ack[c] for c in children)
        txt[u] = "{" + ", ".join(txt[c] for c in children) + "}"
    return ack, txt

# Test 1: 4-element strict chain (represents ordinal 4 = {0,1,2,3})
nodes = ["a", "b", "c", "d"]
edges = [(nodes[i], nodes[j]) for i in range(4) for j in range(i + 1, 4)]
ack, txt = mostowski_collapse(nodes, edges)
for u in nodes:
    print(f"{u}: ack={ack[u]}, set={txt[u]}")

# Test 2: non-extensional example (two distinct leaves with no predecessors)
try:
    mostowski_collapse(["x", "y"], [])
except ValueError as e:
    print("Rejected non-extensional graph:", e)
```

  运行输出确认 $4$-链坍缩为 $0=\emptyset, 1=\{\emptyset\}, 2=\{\emptyset,\{\emptyset\}\}, 3=\{0,1,2\}$（对应 Ackermann 码 $0,1,3,11$，其中 $11=2^0+2^1+2^3$），并正确拒绝了具两个无前驱孤立点的非外延图。

## 第 9 章\quadCohen 力迫法、连续统假设独立性与 Martin 公理

### 9.1

反设 $G\in M$。考察补集 $D\coloneqq \mathbb{P}\setminus G$。因为 $\mathbb{P}, G\in M$，由分离公理立得 $D\in M$。验证 $D$ 在 $\mathbb{P}$ 中稠密：任取 $p\in\mathbb{P}$，因 $\mathbb{P}$ 无原子，存在 $q_1, q_2\le p$ 使得 $q_1\perp q_2$。由于 $G$ 是滤子，任意两个元素在 $G$ 内必相容，故 $q_1, q_2$ 不可能同时属于 $G$。于是至少有一个 $q_i\in\mathbb{P}\setminus G = D$，且满足 $q_i\le p$。因此 $D\in M$ 确为稠密子集。

  但 $G$ 是 $M$-泛型滤子，故应有 $G\cap D\neq\emptyset$，这与 $D=\mathbb{P}\setminus G$ 直接矛盾。因此 $G\notin M$。

### 9.2

**(1) 相容性刻画**：设 $p,q\in\mathrm{Fn}(\omega_1,2)$。

- 若 $p\parallel q$，存在 $r\in\mathrm{Fn}(\omega_1,2)$ 使 $r\le p$ 且 $r\le q$，即 $p\subseteq r$ 且 $q\subseteq r$。对任意 $\alpha\in\operatorname{dom}(p)\cap\operatorname{dom}(q)$，有 $p(\alpha)=r(\alpha)=q(\alpha)$。
- 反之，若 $p,q$ 在公共定义域上取值一致，则集合并 $r\coloneqq p\cup q$ 仍是从有限集 $\operatorname{dom}(p)\cup\operatorname{dom}(q)$ 到 $\{0,1\}$ 的函数，即 $r\in\mathrm{Fn}(\omega_1,2)$，且 $p\subseteq r, q\subseteq r$，即 $r\le p, r\le q$，故 $p\parallel q$。

  **(2) 无原子性**：任给 $p\in\mathrm{Fn}(\omega_1,2)$，由于 $\operatorname{dom}(p)$ 有限而 $\omega_1$ 无限，可任取 $\alpha\in\omega_1\setminus\operatorname{dom}(p)$，构造 $q_0\coloneqq p\cup\{(\alpha,0)\}$ 与 $q_1\coloneqq p\cup\{(\alpha,1)\}$。显有 $q_0, q_1\le p$ 且 $q_0(\alpha)=0\neq 1=q_1(\alpha)$，由 (1) 知 $q_0\perp q_1$。

### 9.3

**(1) 不添新 $<\kappa$-序列**：设 $\gamma<\kappa$、$A\in M$、$f\in M[G]$ 满足 $f:\gamma\to A$。取名字 $\dot{f}\in M^{\mathbb{P}}$ 与条件 $p\in G$ 使 $p\Vdash^*\text{“}\dot{f}:\check{\gamma}\to\check{A}\text{”}$。以下证明集合

$$
D \;\coloneqq\; \{q\le p : \exists g\in M\,(g:\gamma\to A \land q\Vdash^*\dot{f}=\check{g})\}
$$

  在 $p$ 下方稠密（于是 $G\cap D\neq\emptyset$，由真理引理得 $f=g\in M$）。

  任取 $r\le p$。在 $M$ 内利用 AC 与 $\mathbb{P}$ 的 $\kappa$-闭性，沿 $\xi<\gamma$ 递归构造递减条件序列 $\{q_\xi\}_{\xi<\gamma}$ 及值序列 $\{a_\xi\}_{\xi<\gamma}\subseteq A$：

- 令 $q_0'\coloneqq r$；在任意步 $\xi<\gamma$，若 $\xi>0$，由此前序列 $\{q_\eta\}_{\eta<\xi}$ 长度 $|\xi|<\kappa$ 与 $\mathbb{P}$ 的 $\kappa$-闭性，取出一个共同下界 $q_\xi'\in\mathbb{P}$（$\forall\eta<\xi,\,q_\xi'\le q_\eta$）。
- 因 $q_\xi'\le p\Vdash^*\dot{f}(\check{\xi})\in\check{A}$，由力迫关系的定义必存在 $q_\xi\le q_\xi'$ 与 $a_\xi\in A$ 使 $q_\xi\Vdash^*\dot{f}(\check{\xi})=\check{a}_\xi$。

  递归完毕后，再由 $\kappa$-闭性与 $\gamma<\kappa$ 取整个序列 $\{q_\xi\}_{\xi<\gamma}$ 的下界 $q\in\mathbb{P}$。在 $M$ 内令 $g\coloneqq\{(\xi,a_\xi):\xi<\gamma\}\in M$；则 $q\le r$ 且对每个 $\xi<\gamma$ 均有 $q\le q_\xi\Vdash^*\dot{f}(\check{\xi})=\check{g}(\check{\xi})$，从而 $q\Vdash^*\dot{f}=\check{g}$。故 $q\in D$。

  **(2) 基数与共尾性保持**：对任何序数 $\beta\le\kappa$，若 $\gamma<\beta$ 则 $\gamma<\kappa$，故任何在 $M[G]$ 中的函数 $f:\gamma\to\beta$（无论是满射还是共尾映射）事实上都属于 $M$。因此 $\operatorname{cf}^{M[G]}(\beta)=\operatorname{cf}^M(\beta)$ 对一切 $\beta\le\kappa$ 成立，且所有 $\le\kappa$ 的基数（包括 $\kappa$ 本身）在 $M[G]$ 中仍是基数。另一方面，仅靠 $\kappa$-闭性一般*不*保持 $\kappa^+$：例如 Lévy 坍缩 $\mathrm{Col}(\kappa, \kappa^+)$（从 $\kappa$ 到 $\kappa^+$ 的 $<\kappa$-大小偏函数按逆包含排序）是 $\kappa$-闭的，但会加入从 $\kappa$ 到 $\kappa^+$ 的满射从而将 $\kappa^+$ 坍缩为 $\kappa$（若要同时保持 $\kappa^+$，需另加 $\kappa^+$-c.c. 等链条件）。

### 9.4

定理 9.5 已证 $M[G]\models 2^{\aleph_0}\ge\aleph_2$；现证上界 $2^{\aleph_0}\le\aleph_2$。

  称 $\mathbb{P}$-名字 $\sigma$ 为 $\check{\omega}$ 子集的 **Nice Name**，若它形如

$$
\sigma \;=\; \bigcup_{n\in\omega} \bigl(\{\check{n}\}\times A_n\bigr),
$$

  其中每个 $A_n\subseteq\mathbb{P}$ 都是 $\mathbb{P}$ 中的一个反链。首先证明 $M[G]$ 中任意子集 $X\subseteq\omega$ 均具有某个 Nice Name $\sigma\in M^{\mathbb{P}}$ 使得 $\sigma_G = X$：取任意名字 $\tau\in M^{\mathbb{P}}$ 使 $\tau_G=X$。在 $M$ 内对每个 $n\in\omega$，利用 Zorn 引理选取一个极大反链 $A_n\subseteq\{p\in\mathbb{P} : p\Vdash^*\check{n}\in\tau\}$。按上式构成 Nice Name $\sigma\in M^{\mathbb{P}}$。验证 $\sigma_G = X$：

- 若 $n\in\sigma_G$，则存在 $p\in G\cap A_n$；由 $A_n$ 定义知 $p\Vdash^*\check{n}\in\tau$，由真理引理得 $n\in\tau_G=X$。
- 反之，若 $n\in X=\tau_G$，则有 $q\in G$ 使 $q\Vdash^*\check{n}\in\tau$。考察 $M$ 内稠密集合 $D_n\coloneqq\{r\in\mathbb{P} : (\exists p\in A_n,\,r\le p) \lor r\Vdash^*\check{n}\notin\tau\}$（任给 $s\in\mathbb{P}$，若无 $r\le s$ 力迫 $\check{n}\in\tau$ 则 $s\Vdash^*\check{n}\notin\tau$；若有 $r'\le s$ 力迫 $\check{n}\in\tau$，由 $A_n$ 极大必有 $p\in A_n$ 与 $r'$ 相容，取共同下界 $r$ 即入 $D_n$）。由泛型性取 $r\in G\cap D_n$；不可能 $r\Vdash^*\check{n}\notin\tau$（与 $q\in G$ 矛盾），故存在 $p\in A_n$ 使 $r\le p$，从而 $p\in G\cap A_n$，即 $n\in\sigma_G$。

  现于 $M$ 内估计 $\check{\omega}$ 子集 Nice Name 的总数：由于 $\mathbb{P}=\mathrm{Fn}(\omega_2\times\omega,2)$ 在 $M$ 内满足 c.c.c.，每条反链 $A_n$ 均至多可数，因此反链总数至多 $|\mathbb{P}|^{\aleph_0}$。一个 Nice Name 由函数 $n\mapsto A_n$ 唯一确定，故 Nice Name 总数 $\mathcal{N}$ 在 $M$ 内满足

$$
|\mathcal{N}|^M \;\le\; \bigl(|\mathbb{P}|^{\aleph_0}\bigr)^{\aleph_0} \;=\; |\mathbb{P}|^{\aleph_0}.
$$

  在 $M\models\mathrm{GCH}$ 下，一方面 $|\mathbb{P}|^M = |\omega_2\times\omega|^M = \aleph_2^M$；另一方面，因 $\operatorname{cf}(\aleph_2)=\aleph_2>\aleph_0$，每个 $\omega$-序列在 $\omega_2$ 中均有界（$\omega_2^{\aleph_0} = \sup_{\alpha<\omega_2}|\alpha|^{\aleph_0} \le \aleph_2\cdot 2^{\aleph_1} = \aleph_2\cdot\aleph_2 = \aleph_2$）。从而 $|\mathcal{N}|^M\le\aleph_2^M$。在 $M[G]$ 中，映射 $\sigma\mapsto\sigma_G$ 将 $\mathcal{N}$ 满射到 $\mathcal{P}^{M[G]}(\omega)$，故 $M[G]\models 2^{\aleph_0}\le|\mathcal{N}|=\aleph_2$（因 c.c.c. 保持 $\aleph_2$）。结合下界得 $M[G]\models 2^{\aleph_0}=\aleph_2$。

### 9.5

**(a) 无 Suslin 树**：反设存在一棵 Suslin 树 $(T, <_T)$（高度 $\omega_1$，无不可数链、无不可数反链）。先裁剪为*正规*子树 $T'\coloneqq\{t\in T : |\{s\in T : t\le_T s\}|=\aleph_1\}$。验证每个高度 $\alpha<\omega_1$ 在 $T'$ 中非空：由于 $T$ 无不可数反链，其第 $\alpha$ 层 $T_\alpha$ 至多可数；若 $T_\alpha\cap T'=\emptyset$，则 $T$ 中高于 $\alpha$ 层的元素将是可数个可数集合之并（至多可数），与 $T$ 高度 $\omega_1$ 矛盾。同理，任意 $t\in T'$ 在每个更高层 $\beta>\operatorname{ht}(t)$ 必有后继在 $T'$ 中（否则以 $t$ 为根的子树高度可数，因每层可数，总数可数，与 $t\in T'$ 矛盾）。

  定义力迫偏序 $\mathbb{P}\coloneqq(T', \le_{\mathbb{P}})$，其中 $s\le_{\mathbb{P}} t \iff t\le_T s$（越往上条件越强）。验证 $\mathbb{P}$ 满足 c.c.c.：若 $s,t\in T'$ 在 $\mathbb{P}$ 中不相容，则无共同上界，从而在树中不可比较（若 $s\le_T t$ 则 $t$ 即为共同上界），故 $\mathbb{P}$ 的反链恰为 $T'$ 的反链，因而至多可数。

  对每个 $\alpha<\omega_1$，集合 $D_\alpha\coloneqq\{t\in T' : \operatorname{ht}(t)\ge\alpha\}$ 在 $\mathbb{P}$ 中稠密（上述后继性质）。应用 $\mathrm{MA}(\aleph_1)$ 于这 $\aleph_1$ 个稠密子集，得到滤子 $G\subseteq T'$ 与每个 $D_\alpha$ 相交。因为 $G$ 中任两点在 $T'$ 中有共同上界而树的前驱线性有序，故 $G$ 是 $T'$ 的一条链，且命中所有层 $\ge\alpha$，因此 $G$ 是不可数链，与 $T$ 为 Suslin 树矛盾。

  **(b) $\aleph_1$ 个零测集之并仍零测**：设 $\{N_\alpha\}_{\alpha<\omega_1}$ 为 ${\mathbb{R}}$ 中一族 Lebesgue 零测集，记 $N\coloneqq\bigcup_{\alpha<\omega_1} N_\alpha$。只需证明对任意 $\varepsilon>0$，存在开集 $U\supseteq N$ 使得 $\lambda(U)\le\varepsilon$（再对 $\varepsilon=1/k$ 取交即知 $N$ 外测度为 $0$）。

  固定 $\varepsilon>0$，定义偏序

$$
\mathbb{P}_\varepsilon \;\coloneqq\; \{U\subseteq{\mathbb{R}} : U \text{ 为开集且 } \lambda(U) < \varepsilon\},
$$

  排序为逆包含：$V\le U \iff U\subseteq V$。

- *验证 c.c.c.*：设 $\{U_\xi\}_{\xi<\omega_1}\subseteq\mathbb{P}_\varepsilon$。对每个 $\xi$，记 $r_\xi\coloneqq\varepsilon-\lambda(U_\xi)>0$。由于 ${\mathbb{R}}$ 中任意开集都是可数个有理端点开区间之并，可选出一个*有限*有理区间并 $W_\xi\subseteq U_\xi$，使得 $\lambda(U_\xi\setminus W_\xi) < r_\xi/2$。因全部有限有理区间并之集仅*可数*，鸽巢原理给出 $\xi\neq\eta$ 使得 $W_\xi=W_\eta\eqqcolon W$。此时

$$
\lambda(U_\xi\cup U_\eta) \;\le\; \lambda(W) + \lambda(U_\xi\setminus W) + \lambda(U_\eta\setminus W)
      \;<\; \lambda(W) + \frac{\varepsilon-\lambda(U_\xi)}{2} + \frac{\varepsilon-\lambda(U_\eta)}{2} \;\le\; \varepsilon
$$

    （末步用了 $\lambda(W)\le\lambda(U_\xi)$ 且 $\lambda(W)\le\lambda(U_\eta)$）。故 $U_\xi\cup U_\eta\in\mathbb{P}_\varepsilon$ 为共同下界，即 $\mathbb{P}_\varepsilon$ 满足 c.c.c.。
- *稠密性与并集测度*：对每个 $\alpha<\omega_1$，定义 $D_\alpha\coloneqq\{U\in\mathbb{P}_\varepsilon : N_\alpha\subseteq U\}$。因 $N_\alpha$ 零测，对任何 $U\in\mathbb{P}_\varepsilon$，取开集 $V\supseteq N_\alpha$ 使 $\lambda(V)<\varepsilon-\lambda(U)$，则 $U\cup V\in D_\alpha$ 且 $U\cup V\le U$，故 $D_\alpha$ 稠密。由 $\mathrm{MA}(\aleph_1)$ 取滤子 $G$ 与一切 $D_\alpha$ 相交，令 $U_G\coloneqq\bigcup G$。显然 $U_G$ 为开集且 $N\subseteq U_G$。对 $U_G$ 的任意紧子集 $K\subseteq U_G$，有限开覆盖给出 $U_1,\dots,U_m\in G$ 覆盖 $K$；因 $G$ 为滤子，存在共同加强 $U\in G$ 满足 $U_1\cup\cdots\cup U_m\subseteq U$，故 $\lambda(K)\le\lambda(U)<\varepsilon$。由 Lebesgue 测度内正则性即得 $\lambda(U_G)=\sup\{\lambda(K):K\subseteq U_G\text{ 紧}\}\le\varepsilon$。

### 9.6

下面 Python 脚本构造顶 $1$、左支 $a, a_0, a_1$（$a_0, a_1 < a < 1$）、右支 $b < 1$ 的 $5$-元分叉树偏序，枚举全部正则开集组成 $\mathrm{RO}(\mathbb{P})$，检验双重伪补等式 $U^{\perp\perp}=\operatorname{int}(\overline{U})=U$，验证基数为 $2^3=8$（恰好对应三个原子 $\{a_0\},\{a_1\},\{b\}$），并输出全部极大反链。

```python
from itertools import combinations

nodes = ["1", "a", "b", "a0", "a1"]
edges = [("a", "1"), ("b", "1"), ("a0", "a"), ("a1", "a")]

le = {(x, x) for x in nodes} | set(edges)
changed = True
while changed:
    changed = False
    add = {(x, z) for (x, y) in le for (y2, z) in le if y == y2}
    if not add.issubset(le):
        le |= add
        changed = True

def pseudocomp(U):
    # U to perp = {q : no r <= q belongs to U}
    return frozenset(q for q in nodes if not any((r, q) in le and r in U for r in nodes))

def is_downset(S):
    return all(q in S for p in S for q in nodes if (q, p) in le)

ro = []
for mask in range(1 << len(nodes)):
    S = frozenset(nodes[i] for i in range(len(nodes)) if (mask >> i) & 1)
    if is_downset(S) and pseudocomp(pseudocomp(S)) == S:
        ro.append(S)

print(f"|RO(P)| = {len(ro)} (is power of 2: {len(ro) & (len(ro) - 1) == 0})")
for u in sorted(ro, key=lambda s: (len(s), sorted(s))):
    assert pseudocomp(pseudocomp(u)) == u
    print("  U =", sorted(u), "| U^perp =", sorted(pseudocomp(u)))

# Enumerate all maximal antichains
def compat(x, y):
    return any((r, x) in le and (r, y) in le for r in nodes)

max_ac = []
for k in range(1, len(nodes) + 1):
    for sub in combinations(nodes, k):
        if all(not compat(x, y) for x, y in combinations(sub, 2)):
            if not any(all(not compat(x, z) for x in sub) for z in nodes if z not in sub):
                max_ac.append(sub)
print("Maximal antichains:", max_ac)
```

  输出证实 $|\mathrm{RO}(\mathbb{P})|=8=2^3$（对应布尔代数 $\mathcal{P}(\{a_0,a_1,b\})$，因 $\{a,a_0,a_1\}$ 中 $a$ 处两分叉且 $a_0,a_1,b$ 为三个原子），且全部极大反链为 $\{1\}, \{a, b\}, \{a_0, a_1, b\}$。

## 第 10 章\quad大基数层级、基本嵌入与内模型导引

### 10.1

假设 $\kappa$ 为最小强不可达基数。那么对每一个小于 $\kappa$ 的不可数基数 $\alpha<\kappa$，$\alpha$ 要么是奇异基数，要么不是强极限基数（即存在 $\lambda<\alpha$ 使 $2^\lambda\ge\alpha$）。因此 $\kappa$ 下方的强不可达基数集合 $I_\kappa = \{\alpha<\kappa : \alpha\text{ 强不可达}\}$ 事实上是**空集** $\emptyset$。

  显然 $\kappa$ 本身是 $\kappa$ 中的 Club 集，而 $I_\kappa\cap\kappa = \emptyset$，故 $I_\kappa$ 不是驻留集，因此最小强不可达基数 $\kappa$ 不是 Mahlo 基数。
  *注*：即使 $I_\kappa$ 在 $\kappa$ 中无界，$\kappa$ 也未必是 Mahlo 基数。设 $\kappa$ 是最小的“本身强不可达，且为强不可达基数之极限”的基数，则 $I_\kappa$ 的极限点构成 $\kappa$ 中的 Club 集，而由 $\kappa$ 的最小性其中没有强不可达基数。

### 10.2

**(a) $j(\kappa)>\kappa$**：考虑超幂中的恒等函数等价类 $[\mathrm{id}]_{\mathcal{U}}\in\mathrm{Ult}(V,\mathcal{U})$，记其 Mostowski 坍缩像为 $\xi\coloneqq\pi([\mathrm{id}]_{\mathcal{U}})$。

- 对任意 $\alpha<\kappa$，由于 $\mathcal{U}$ 是 $\kappa$-完备非主超滤子，每个单点补集 $\kappa\setminus\{\beta\}\in\mathcal{U}$，故 $\{\eta<\kappa:\eta>\alpha\} = \bigcap_{\beta\le\alpha}(\kappa\setminus\{\beta\})\in\mathcal{U}$。按 Ł{}o\'s 定理，$M\models j(\alpha) < \xi$。因 $\operatorname{crit}(j)=\kappa$ 有 $j(\alpha)=\alpha$，故对一切 $\alpha<\kappa$ 均有 $\alpha<\xi$，即 $\kappa\le\xi$。
- 又集合 $\{\eta<\kappa : \eta<\kappa\} = \kappa\in\mathcal{U}$，故按 Ł{}o\'s 定理，$M\models \xi < j(\kappa)$。

  合并立得 $\kappa\le\xi < j(\kappa)$，故 $j(\kappa) > \kappa$。（若 $\mathcal{U}$ 正规，则事实上 $\xi=\kappa$。）

  **(b) $\kappa$ 下方强不可达基数集属于 $\mathcal{U}$**：由习题 10.3，在 $V$ 中 $\kappa$ 是强不可达基数。考察 $M$ 中“$\kappa$ 是强不可达基数”是否成立：

- 因为 $M\subseteq V$ 是传递类且 $M$ 含所有序数，若 $M$ 内有从某 $\gamma<\kappa$ 到 $\kappa$ 的共尾映射，则在 $V$ 中亦为共尾映射，与 $\kappa$ 在 $V$ 中正则矛盾，故 $M\models\text{“}\kappa\text{ 正则”}$。
- 对任意 $\lambda<\kappa$，任意 $X\in\mathcal{P}^M(\lambda)$ 亦属于 $\mathcal{P}^V(\lambda)$，即 $|\mathcal{P}^M(\lambda)|^M$ 不可能 $\ge\kappa$（否则在 $V$ 中有从 $\mathcal{P}^M(\lambda)$ 往 $\kappa$ 的满射，进而有 $2^\lambda\ge\kappa$，与 $\kappa$ 强极限矛盾），故 $M\models\text{“}\kappa\text{ 强极限”}$。

  由此 $M\models\text{“}\kappa\text{ 强不可达”}$。因正规性保证 $\pi([\mathrm{id}]_{\mathcal{U}})=\kappa$，按 Ł{}o\'s 定理立得

$$
\{\alpha<\kappa : \alpha\text{ 在 }V\text{ 中强不可达}\} \;\in\; \mathcal{U}.
$$

  因 $\mathcal{U}$ 是 $\kappa$-完备非主超滤子，每个属于 $\mathcal{U}$ 的集合必具有基数 $\kappa$（否则作为 $<\kappa$ 个单点之并，其补集属于 $\mathcal{U}$，矛盾），故 $\kappa$ 下方恰有 $\kappa$ 个强不可达基数。

### 10.3

**(1) 正则性**：反设 $\operatorname{cf}(\kappa)=\gamma<\kappa$，于是存在共尾映射 $f:\gamma\to\kappa$，使得 $\kappa = \bigcup_{\xi<\gamma} f(\xi)$（每段 $f(\xi)$ 视作小于 $\kappa$ 的序数）。由于 $\mathcal{U}$ 是非主且 $\kappa$-完备的超滤子，每个单点 $\{\alpha\}$ 都不在 $\mathcal{U}$ 中，从而对任意 $\xi<\gamma$，

$$
\kappa\setminus f(\xi) \;=\; \bigcap_{\alpha\in f(\xi)} (\kappa\setminus\{\alpha\}) \;\in\; \mathcal{U}
$$

  （因为 $|f(\xi)|<\kappa$）。再由 $\gamma<\kappa$ 与 $\kappa$-完备性，交集 $\bigcap_{\xi<\gamma}(\kappa\setminus f(\xi)) = \kappa\setminus\bigcup_{\xi<\gamma} f(\xi) = \emptyset$ 属于 $\mathcal{U}$，与超滤子不含空集矛盾。故 $\kappa$ 必正则。

  **(2) 强极限性**：反设存在基数 $\lambda<\kappa$ 使得 $2^\lambda\ge\kappa$。于是可取单射 $\iota:\kappa\hookrightarrow 2^\lambda$。对每个 $\xi<\lambda$，将 $\kappa$ 划分为两部分：

$$
A_\xi^0 \;\coloneqq\; \{\alpha<\kappa : \iota(\alpha)(\xi)=0\},\qquad A_\xi^1 \;\coloneqq\; \{\alpha<\kappa : \iota(\alpha)(\xi)=1\}.
$$

  因 $\mathcal{U}$ 是超滤子，对每个 $\xi<\lambda$ 恰好存在唯一 $i_\xi\in\{0,1\}$ 使得 $A_\xi^{i_\xi}\in\mathcal{U}$。由于 $\lambda<\kappa$ 且 $\mathcal{U}$ 是 $\kappa$-完备，交集

$$
A \;\coloneqq\; \bigcap_{\xi<\lambda} A_\xi^{i_\xi}
$$

  属于 $\mathcal{U}$。但 $A = \{\alpha<\kappa : \iota(\alpha) = \langle i_\xi:\xi<\lambda\rangle\}$ 最多只含**一个**元素（因 $\iota$ 为单射）。这与 $\mathcal{U}$ 为非主超滤子（不含空集也不含任何单点集）矛盾。故对一切 $\lambda<\kappa$ 均有 $2^\lambda<\kappa$，即 $\kappa$ 为强不可达基数。

### 10.4

假设存在可测基数，反设 $V = L$。取全宇宙中**最小**的可测基数 $\kappa$，并在 $\kappa$ 上固定一个 $\kappa$-完备非主超滤子 $\mathcal{U}$。由 $\mathcal{U}$ 构造超幂并经 Mostowski 坍缩得到非平凡基本嵌入 $j:V\to M$（临界点 $\kappa$，且由习题 10.2(a) 知 $j(\kappa)>\kappa$），其中 $M$ 为传递真类。

  因为 $\mathrm{Ord}\subseteq M$ 且 $M\equiv V\models (V=L)$，由 $L_\alpha$ 层级在所有包含相应有限公理片段的传递类间绝对（第 8 章），对一切序数 $\alpha$ 均有 $L_\alpha^M = L_\alpha$。故

$$
M \;=\; L^M \;=\; \bigcup_{\alpha\in M\cap\mathrm{Ord}} L_\alpha^M \;=\; \bigcup_{\alpha\in\mathrm{Ord}} L_\alpha \;=\; L \;=\; V.
$$

  因此 $\mathcal{U}\in V = M$，且“$\mathcal{U}$ 是 $\kappa$ 上 $\kappa$-完备非主超滤子”这一命题在 $M=V$ 中依然成立，故 $M\models\text{“}\kappa\text{ 是可测基数”}$。

  另一方面，由于 $\kappa$ 是 $V$ 中最小的可测基数，即

$$
V \;\models\; \text{“}\kappa\text{ 是可测基数}\;\land\;\forall\alpha<\kappa\,(\alpha\text{ 不是可测基数})\text{”},
$$

  由基本嵌入 $j:V\to M$ 的初等性，立得

$$
M \;\models\; \text{“}j(\kappa)\text{ 是可测基数}\;\land\;\forall\alpha<j(\kappa)\,(\alpha\text{ 不是可测基数})\text{”}.
$$

  这断言 $M$ 中不存在小于 $j(\kappa)$ 的可测基数，与 $M\models\text{“}\kappa\text{ 是可测基数”}$ 以及 $\kappa < j(\kappa)$ 直接矛盾。因此 $V\neq L$。

### 10.5

反设存在序数 $\lambda$ 与非平凡基本嵌入 $j:V_{\lambda+2}\to V_{\lambda+2}$。记临界点 $\kappa\coloneqq\operatorname{crit}(j)$（若 $j$ 固定所有序数，则对秩归纳可知 $j$ 为恒等，故 $\kappa$ 存在；又 $V_{\lambda+2}$ 的最大序数 $\lambda+1$ 及其前驱 $\lambda$ 必被 $j$ 固定，故 $\kappa<\lambda$）。

  **第 1 步：构造临界序列与强极限极限 $\lambda'$**。递归定义 $\kappa_0\coloneqq\kappa$，$\kappa_{n+1}\coloneqq j(\kappa_n)$。由 $j(\lambda)=\lambda$ 与初等性，$\kappa_0<\kappa_1<\kappa_2<\cdots<\lambda$。令 $\lambda'\coloneqq\sup_{n<\omega}\kappa_n\le\lambda$。若 $\lambda'<\lambda$，由下面验证的 $j(\lambda')=\lambda'$，$j\upharpoonright V_{\lambda'+2}:V_{\lambda'+2}\to V_{\lambda'+2}$ 仍是非平凡基本嵌入，可用 $\lambda'$ 代替 $\lambda$。故不妨设 $\lambda=\sup_{n<\omega}\kappa_n$，此时 $\operatorname{cf}(\lambda)=\omega$。

  验证 $j(\lambda')=\lambda'$：序列 $s_0\coloneqq\langle\kappa_n : n<\omega\rangle\subseteq V_{\lambda'}$，故 $s_0\in V_{\lambda'+1}\subseteq V_{\lambda+2}$。因 $\kappa=\operatorname{crit}(j)>\omega$（$j$ 固定所有有限序数，故 $j(\omega)=\omega$ 且 $j(n)=n$），有 $j(s_0)(n)=j(s_0)(j(n))=j(s_0(n))=j(\kappa_n)=\kappa_{n+1}$，于是 $j(\lambda')=j(\sup\operatorname{ran}(s_0))=\sup_{n\ge 1}\kappa_n=\lambda'$。

  验证 $\kappa$（从而每 $\kappa_n=j^n(\kappa)$，进而 $\lambda$）为强极限基数：先证 $\kappa\notin\operatorname{ran}(j)$（若 $\beta<\kappa$ 则 $j(\beta)=\beta<\kappa$；若 $\beta\ge\kappa$ 则 $j(\beta)\ge j(\kappa)>\kappa$）。若存在 $\mu<\kappa$ 使 $2^\mu\ge\kappa$，取满射 $h:\mathcal{P}(\mu)\to\kappa$（显然 $h\in V_{\lambda+2}$）。因 $\mu<\kappa$，每个 $x\subseteq\mu$ 均满足 $j(x)=x$（因 $j$ 逐点固定 $\mu$ 且 $\sup j(x)\le j(\mu)=\mu$）。由初等性 $j(h):\mathcal{P}(\mu)\to j(\kappa)$ 为满射，故存在 $x\in\mathcal{P}(\mu)$ 使 $\kappa=j(h)(x)=j(h)(j(x))=j(h(x))\in\operatorname{ran}(j)$，矛盾。故 $\kappa$ 强极限，进而每个 $\kappa_n$ 强极限，从而极限 $\lambda=\sup_n\kappa_n$ 为强极限基数。

  **第 2 步：构造 $\omega$-J\'onsson 函数 $f:[\lambda]^\omega\to\lambda$**。因 $\lambda=\sup_n\kappa_n$ 强极限且 $\operatorname{cf}(\lambda)=\omega$，有

$$
2^\lambda \;=\; \Bigl|\prod_{n<\omega}\mathcal{P}(\kappa_n)\Bigr| \;=\; \prod_{n<\omega} 2^{\kappa_n} \;\le\; \lambda^{\aleph_0} \;\le\; (2^\lambda)^{\aleph_0} \;=\; 2^\lambda,
$$

  故 $\lambda^{\aleph_0} = 2^\lambda$。利用 AC 将全部二元组 $(A,\xi)\in[\lambda]^\lambda\times\lambda$ 枚举为 $\langle(A_\alpha,\xi_\alpha) : \alpha<2^\lambda\rangle$（总数 $2^\lambda\cdot\lambda = 2^\lambda$）。对每个 $A_\alpha$，其可数子集族满足 $|[A_\alpha]^\omega| = \lambda^{\aleph_0} = 2^\lambda$。按超限递归 $\alpha<2^\lambda$，每次选取尚未被使用的新集合 $t_\alpha\in[A_\alpha]^\omega\setminus\{t_\beta:\beta<\alpha\}$，令 $f(t_\alpha)\coloneqq\xi_\alpha$；对其余 $t\in[\lambda]^\omega$ 令 $f(t)\coloneqq 0$。则对每个 $A\in[\lambda]^\lambda$ 均有 $f[[A]^\omega] = \lambda$。

  **第 3 步：导出矛盾**。$f$ 的元素 $(t,\xi)$ 中 $t$ 可在 $\lambda$ 中共尾，故 $f$ 本身不属于 $V_{\lambda+2}$，须先编码。每个序数唯一写成 $\delta+n$（$\delta$ 为 $0$ 或极限序数，$n<\omega$），记 $e(\delta+n)\coloneqq\delta+2n$、$o(\delta+n)\coloneqq\delta+2n+1$，并令

$$
c(t,\xi) \;\coloneqq\; \{e(\eta):\eta\in t\}\cup\{o(\xi)\} \;\subseteq\; \lambda,\qquad
    F \;\coloneqq\; \{c(t,f(t)) : t\in[\lambda]^\omega\}.
$$

  $c$ 为单射，且 $F\subseteq\mathcal{P}(\lambda)\subseteq V_{\lambda+1}$，故 $F\in V_{\lambda+2}$。“$F$ 编码一个 $\omega$-J\'onsson 函数”只须量化 $\lambda$ 的子集（“$|A|=\lambda$”与“$t$ 可数”所需的双射都是 $V_\lambda$ 的子集，已在 $V_{\lambda+1}$ 中），是 $V_{\lambda+2}$ 中关于 $F,\lambda$ 的一阶性质。因 $j(\lambda)=\lambda$，$j(F)$ 也编码一个 $\omega$-J\'onsson 函数 $f^*:[\lambda]^\omega\to\lambda$。

  集合 $A\coloneqq j[\lambda] = \{j(\alpha):\alpha<\lambda\}$ 是 $\lambda$ 的子集且 $|A|=\lambda$（因 $j$ 单射）。由 $f^*$ 的 $\omega$-J\'onsson 性质，必存在可数子集 $t\in[j[\lambda]]^\omega$ 使得 $f^*(t) = \kappa$。将 $t$ 写为 $\{j(\alpha_n) : n<\omega\}$（$\alpha_n<\lambda$），并置 $s\coloneqq\{\alpha_n:n<\omega\}\in[\lambda]^\omega$。取枚举函数 $g:\omega\to\lambda$（$g(n)=\alpha_n$），则 $g\in V_{\lambda+1}$ 且 $j(g)(n)=j(g(n))=j(\alpha_n)$ 对一切 $n<\omega$ 成立（因 $j(\omega)=\omega$），从而

$$
j(s) \;=\; j(\operatorname{ran}(g)) \;=\; \operatorname{ran}(j(g)) \;=\; \{j(\alpha_n):n<\omega\} \;=\; t.
$$

  因 $c$ 可定义，由 $c(s,f(s))\in F$ 得 $c\bigl(t,j(f(s))\bigr)=j\bigl(c(s,f(s))\bigr)\in j(F)$，即

$$
\kappa \;=\; f^*(t) \;=\; j\bigl(f(s)\bigr) \;\in\; \operatorname{ran}(j),
$$

  与 $\kappa\notin\operatorname{ran}(j)$ 直接矛盾。

### 10.6

下面 Python 脚本演示有限高度二元树的 König 分枝存在性追踪（从根起始终保持当前子树含达底节点），并在有限层上对比 $\omega$-树（可沿“无限后代”保持引理得无穷分枝）与 $\omega_1$-Aronszajn 树为何能够规避 König 结论。

```python
# Finite binary tree König branch tracing
def build_finite_binary_tree(height, alive_leaves):
    # alive-leaves: subset of bitstrings of length `height`
    nodes = set()
    for leaf in alive_leaves:
        for i in range(len(leaf) + 1):
            nodes.add(leaf[:i])
    return nodes

def trace_branch(nodes, height):
    # Maintain invariant: current node has descendants at depth `height`
    def max_depth_under(prefix):
        return max(len(u) for u in nodes if u.startswith(prefix))
    cur = ""
    path = [cur]
    for d in range(height):
        for bit in ("0", "1"):
            nxt = cur + bit
            if nxt in nodes and max_depth_under(nxt) == height:
                cur = nxt
                path.append(cur)
                break
    return path

alive = {"00101", "01100", "10111", "11000"}
tree = build_finite_binary_tree(5, alive)
branch = trace_branch(tree, 5)
print("Tree size:", len(tree), "| Traced height-5 branch:", branch)

# Verify an Aronszajn-like finite truncation: every node has height-h extension,
# yet all nodes are pairwise almost-equal (illustrating coherent sequences over Q)
def aronszajn_finite_level(n):
    # Increasing rational sequences of length n in [0, 1)
    # In true omega-1-Aronszajn construction, levels are indexed by countable ordinals
    # and sequences are strictly increasing bounded sequences of rationals;
    # at limit ordinals one preserves a tail-equivalence class so no cofinal branch exists.
    return [(k / (n + 2)) for k in range(1, n + 1)]

print("Sample coherent bounded Q-sequence at level 5:", aronszajn_finite_level(5))
print("Why Konig fails at omega_1: levels are countable, not finite, so pigeonhole breaks at limits.")
```

  该演示说明：在有限高度乃至 $\omega$-高度的有限分支树中，每个节点的后代集按有限个子节点划分，鸽巢原理保证必有至少一个子节点通达无限深处，从而递推得到一条无限分枝；而在 $\omega_1$-Aronszajn 树中，每层虽至多可数，但在可数极限层处需要从无穷多条路径中仅挑选可数个节点延拓，从而可通过“几乎一致的有理数递增序列”避免产生任何长度为 $\omega_1$ 的共尾分枝。

## 第 11 章\quad描述集合论：Borel/射影层级与决定性公理

### 11.1

**($\Leftarrow$)**：设 $T\subseteq\omega^{<\omega}$ 为树，$F=[T]$。取任意 $x\in\omega^\omega\setminus[T]$，按定义存在某个 $n<\omega$ 使 $s\coloneqq x\upharpoonright n\notin T$。此时基本开邻域 $N_s$ 包含 $x$，且对任何 $y\in N_s$ 均有 $y\upharpoonright n=s\notin T$，故 $N_s\cap[T]=\emptyset$。因此 $\omega^\omega\setminus[T]$ 为开集，即 $[T]$ 为闭集。

  **($\Rightarrow$)**：设 $F\subseteq\omega^\omega$ 为闭集。定义有限前缀集

$$
T \;\coloneqq\; \{x\upharpoonright n : x\in F,\; n<\omega\} \;\subseteq\; \omega^{<\omega}.
$$

  显见 $T$ 对前缀封闭（是树）且被修剪（每个 $s=x\upharpoonright n\in T$ 均具有延伸 $x\upharpoonright(n+1)\in T$）。验证 $F=[T]$：显然 $F\subseteq[T]$；反之，若 $y\in[T]$，则对每个 $n<\omega$ 均有 $y\upharpoonright n\in T$，按定义存在 $x_n\in F$ 满足 $x_n\upharpoonright n = y\upharpoonright n$。这说明序列 $x_n$ 的每个基本开邻域最终覆盖 $y$，即 $x_n\to y$。因 $F$ 闭，得 $y\in F$。

### 11.2

先证 $A\subseteq\omega^\omega$ 为**开集**的情形（闭集由交换 I、II 角色并多走一步首招立刻等价归约，或对称给出）。

  反设玩家 I 在 $G(A)$ 中**没有**必胜策略。称一个偶数长度有限历史 $s\in\omega^{<\omega}$ 为“对 II 安全的”，若玩家 I 从位置 $s$ 出发没有必胜策略。按假设，空序列 $\emptyset$ 对 II 安全。

  构造玩家 II 的策略 $\tau$ 如下：

- 设当前已达某个对 II 安全的偶数长位置 $s$，接下来轮到玩家 I 走任一步 $a\in\omega$ 得到奇数长位置 $s^\frown a$。
- 断言：必存在某个回应 $b\in\omega$ 使得 $s^\frown a^\frown b$ 仍对 II 安全。否则，对每个 $b\in\omega$ 均存在 I 从 $s^\frown a^\frown b$ 出发的必胜策略 $\sigma_b$；把它们拼合（I 先走 $a$，若 II 回 $b$ 则按 $\sigma_b$ 行棋），就得到 I 从 $s$ 出发的必胜策略，与 $s$ 对 II 安全矛盾。
- 令 $\tau(s^\frown a)$ 取使 $s^\frown a^\frown b$ 对 II 安全的最小 $b\in\omega$。

  验证 $\tau$ 是玩家 II 的必胜策略：任给按照 $\tau$ 进行的一盘完整对局 $x\in\omega^\omega$，其全部偶数前缀 $x\upharpoonright(2n)$ 均对 II 安全。反设 $x\in A$；因 $A$ 是**开集**，必存在足够大的 $n<\omega$ 使得基本开邻域 $N_{x\upharpoonright(2n)}\subseteq A$。但如此一来，玩家 I 从位置 $x\upharpoonright(2n)$ 出发只需随意出招即可保证最终结果落入 $A$，即拥有必胜策略，与 $x\upharpoonright(2n)$ 对 II 安全矛盾。故 $x\notin A$，即玩家 II 必胜。

  若 $A$ 为闭集，则 $B\coloneqq\omega^\omega\setminus A$ 为开集；假设 II 没有必胜策略，对调上述角色（考虑奇数长位置）即得 I 有必胜策略。

### 11.3

**(1) 构造通用解析集**：固定 $\omega^{<\omega}$ 的一个递归双射枚举 $\langle s_k : k<\omega\rangle$（使 $s_k$ 的真前缀总有下标 $<k$）。对每个 $c\in\omega^\omega$，用其特征函数编码一棵树 $T_c\subseteq\omega^{<\omega}\times\omega^{<\omega}$：令双射 $\langle\cdot,\cdot\rangle:\omega^{<\omega}\times\omega^{<\omega}\to\omega$（限制到等长有限序列对）把每个等长对 $(u,v)$ 编码进 $c$ 的比特位，规定 $(u,v)\in T_c \iff \forall i\le|u|,\, c(\langle u\upharpoonright i, v\upharpoonright i\rangle) > 0$。如此，$c\mapsto T_c$ 跑遍 $\omega^{<\omega}\times\omega^{<\omega}$ 上的**全部**树，且集合

$$
\widetilde{F} \;\coloneqq\; \bigl\{(c, x, y)\in(\omega^\omega)^3 : \forall n<\omega,\; (x\upharpoonright n, y\upharpoonright n)\in T_c\bigr\}
$$

  是闭集（对每个 $n$，条件 $(x\upharpoonright n, y\upharpoonright n)\in T_c$ 仅依赖有限个坐标，构成既开又闭集，取可数交即为闭集）。定义投影

$$
U \;\coloneqq\; \bigl\{(c, x)\in\omega^\omega\times\omega^\omega : \exists y\in\omega^\omega,\; (c, x, y)\in\widetilde{F}\bigr\}.
$$

  由于 $U$ 是闭集 $\widetilde{F}$ 的连续投影，故 $U\in\boldsymbol{\Sigma}^1_1(\omega^\omega\times\omega^\omega)$。而对任意非空解析集 $A\in\boldsymbol{\Sigma}^1_1(\omega^\omega)$，写 $A=\operatorname{proj}_1(F)$（$F\subseteq\omega^\omega\times\omega^\omega$ 闭）；由习题 11.1 的二维版本，$F=[T]$ 对某树 $T\subseteq(\omega\times\omega)^{<\omega}$。取编码 $T$ 的 $c_0\in\omega^\omega$（即 $T=T_{c_0}$），即得 $A = \{x : (c_0, x)\in U\} = U_{c_0}$。（空集对应 $c_0=\mathbf{0}$。）

  **(2) 存在 $\boldsymbol{\Sigma}^1_1\setminus\mathbf{B}$**：考虑对角集 $D\coloneqq\{x\in\omega^\omega : (x,x)\in U\}$。因 $D$ 是解析集 $U$ 在连续映射 $x\mapsto(x,x)$ 下的原像，故 $D\in\boldsymbol{\Sigma}^1_1(\omega^\omega)$。反设 $D$ 是 Borel 集；因 Borel 集对补封闭，$\omega^\omega\setminus D$ 亦为 Borel 集，从而属于 $\boldsymbol{\Sigma}^1_1(\omega^\omega)$。按通用性，存在 $c\in\omega^\omega$ 使得 $\omega^\omega\setminus D = U_c$。代入 $x=c$ 得：

$$
c\in D \iff (c,c)\in U \iff c\in U_c \iff c\in\omega^\omega\setminus D,
$$

  导出矛盾。因此 $D\in\boldsymbol{\Sigma}^1_1(\omega^\omega)\setminus\mathbf{B}(\omega^\omega)$。

### 11.4

**($\Leftarrow$) $A$ 为来集 $\implies$ II 有必胜策略**：设 $A\supseteq\bigcap_{n<\omega} U_n$，其中每个 $U_n\subseteq\omega^\omega$ 为稠密开集。第 $n$ 轮轮到 II 行棋时，若玩家 I 已给出 $s_{2n}\in\omega^{<\omega}$，因 $U_n$ 稠密，开集 $N_{s_{2n}}\cap U_n$ 非空；再因 $U_n$ 开，存在基本开集 $N_{s_{2n+1}}\subseteq N_{s_{2n}}\cap U_n$（且可取严格延伸 $s_{2n+1}\supsetneq s_{2n}$）。II 按此策略行棋，最终产生的序列 $x=\bigcup_k s_k$ 满足对一切 $n<\omega$ 均有 $x\in N_{s_{2n+1}}\subseteq U_n$，故 $x\in\bigcap_n U_n\subseteq A$，II 必胜。

  **($\Rightarrow$) II 有必胜策略 $\sigma$ $\implies$ $A$ 为来集**：设 $\sigma$ 为 II 的必胜策略（对 I 任意严格延伸位置 $s$，输出严格延伸 $\sigma(s)\supsetneq s$）。递归构造一列有限序列族 $\{P_n\}_{n<\omega}\subseteq\omega^{<\omega}$ 满足：(i) 每个 $P_n$ 内成员两两不可比较（即对应基本开集两两不交）；(ii) 每个 $t\in P_n$ 均为依据 $\sigma$ 走完 II 的一步后的合法历史；(iii) 开集 $U_n\coloneqq\bigcup_{t\in P_n} N_t$ 在 $\omega^\omega$ 中**稠密**；(iv) 每个 $t\in P_{n+1}$ 均严格延伸某个 $t'\in P_n$ 且由 I 一步及 II 按 $\sigma$ 回应得到。

- $n=0$：将 $\omega^{<\omega}$ 中所有非空序列枚举为 $\{r_k\}_{k<\omega}$。按贪心法遍历 $k$：若 $N_{r_k}$ 与已纳入 $P_0$ 的全部 $N_u$ 均不相交，则将 $\sigma(r_k)$ 纳入 $P_0$。验证 $U_0$ 稠密：任取基本开集 $N_w=N_{r_k}$；若未被跳过则 $N_{\sigma(r_k)}\subseteq N_w\cap U_0$，若被跳过则 $N_w$ 必与此前已入 $P_0$ 的某 $N_u$ 相交。显然 $P_0$ 中成员两两不交。
- $n\to n+1$：对每个 $t\in P_n$，将严格延伸 $t$ 的全部有限序列枚举为 $\{r_k^{(t)}\}_{k<\omega}$，重复上述贪心法在 $N_t$ 内部构造两两不交的 $\{\sigma(r_k^{(t)})\}$ 并汇总为 $P_{n+1}$。同理可证 $U_{n+1}$ 在每个 $N_t$ 中稠密，再因 $U_n$ 稠密得 $U_{n+1}$ 在 $\omega^\omega$ 中稠密。

  现取任一点 $x\in\bigcap_{n<\omega} U_n$。由 (i) 与 (iv)，对每个 $n$ 存在**唯一**的 $t_n\in P_n$ 使 $x\in N_{t_n}$，且构成严格递增历史链 $t_0\subsetneq t_1\subsetneq t_2\subsetneq\cdots$，其每一步跃迁均是由 I 出一步合法延伸并由 II 按 $\sigma$ 作答而成。故 $x=\bigcup_n t_n$ 正是遵循 $\sigma$ 的一局合法对局，因 $\sigma$ 为必胜策略得 $x\in A$。于是 $\bigcap_{n<\omega} U_n\subseteq A$，即 $A$ 是来集。

### 11.5

**(a) $\omega$ 与 ${\mathbb{R}}$ 上无自由超滤子**：先用 AD 证明每个子集 $A\subseteq 2^\omega$ 具有 Baire 性质（把习题 11.4 的 Banach–Mazur 博弈限制在基本开集 $N_s$ 内：若 II 有必胜策略，则 $A$ 在 $N_s$ 中为来集；若 I 有必胜策略且首招为 $t\supseteq s$，则 $A$ 在 $N_t$ 中为贫集。令 $U$ 为所有使 $A$ 在其中为来集的 $N_s$ 之并，便知 $A\triangle U$ 为贫集）。

  反设 $\mathcal{U}$ 是 $\omega$ 上的自由（非主）超滤子。经特征函数双射 $\mathcal{P}(\omega)\cong 2^\omega$ 将 $\mathcal{U}$ 视为 $2^\omega$ 的子集。

- 因为 $\mathcal{U}$ 是超滤子，补映射（逐比特翻转）$\Phi:2^\omega\to 2^\omega$（$\Phi(x)_n = 1-x_n$）是 $2^\omega$ 上的同胚，且满足 $\Phi(\mathcal{U}) = 2^\omega\setminus\mathcal{U}$。
- 因为 $\mathcal{U}$ 非主（包含所有余有限集），改动任意有限多个比特不改变是否属于 $\mathcal{U}$；即 $\mathcal{U}$ 是**尾集**（invariant under finite flips）。

  假设 $\mathcal{U}$ 具有 Baire 性质。则 $\mathcal{U}$ 不能既是贫集又是来集（由 Baire 纲定理）。若 $\mathcal{U}$ 是贫集，则同胚像 $2^\omega\setminus\mathcal{U}=\Phi(\mathcal{U})$ 也是贫集，故 $2^\omega=\mathcal{U}\cup(2^\omega\setminus\mathcal{U})$ 为贫集，矛盾。若 $\mathcal{U}$ 不是贫集，则存在某个基本开集 $N_s$ 使 $\mathcal{U}\cap N_s$ 在 $N_s$ 中来集（因 $N_s\setminus\mathcal{U}$ 贫集）；利用仅翻转前 $|s|$ 位的有限同胚可把 $N_s$ 映射为任意同长基本开集 $N_t$ 且保持 $\mathcal{U}$ 不变（因 $\mathcal{U}$ 为尾集），故 $\mathcal{U}$ 在**所有** $N_t$ 中皆来集，从而 $\mathcal{U}$ 在全空间 $2^\omega$ 来集。此时 $\Phi(\mathcal{U})=2^\omega\setminus\mathcal{U}$ 既应为贫集又因同胚为来集，矛盾。故 $\omega$ 上无自由超滤子。

  现推 ${\mathbb{R}}$ 上亦无自由超滤子：反设 $\mathcal{V}$ 为 ${\mathbb{R}}$ 上自由超滤子。分两情形：

- 若不存在 $n\in\omega$ 使 $[-n,n]\in\mathcal{V}$，令 $g:{\mathbb{R}}\to\omega$ 为 $g(x)=\lfloor|x|\rfloor$，则前推超滤子 $g_*\mathcal{V}=\{S\subseteq\omega : g^{-1}(S)\in\mathcal{V}\}$ 在 $\omega$ 上非主（否则某 $g^{-1}(\{n\})\subseteq[-n-1,n+1]\in\mathcal{V}$），矛盾。
- 若存在 $[-n_0,n_0]\in\mathcal{V}$，反复二分区间（利用 $\mathcal{V}$ 有限可加）得到一列长度趋于 $0$ 且皆在 $\mathcal{V}$ 中的闭区间 $I_0\supseteq I_1\supseteq\cdots$，交于唯一实数 $r\in{\mathbb{R}}$。因 $\mathcal{V}$ 非主，有 ${\mathbb{R}}\setminus\{r\}\in\mathcal{V}$。令 $h:{\mathbb{R}}\setminus\{r\}\to\omega$ 为 $h(x)=\max(0,\lfloor-\log_2|x-r|\rfloor)$，则 $h_*\mathcal{V}$ 为 $\omega$ 上超滤子且非主（对任意 $m\in\omega$，选取足够小的 $I_k\in\mathcal{V}$ 使直径 $<2^{-(m+1)}$，则 $I_k\cap h^{-1}(\{m\})=\emptyset$），矛盾。

  **(b) 无 Vitali 不可测集与全实数集可测性**：先证任意 $A\subseteq{\mathbb{R}}$ 在 $\mathrm{ZF}+\mathrm{AD}$ 下均具有 Baire 性质（同上由 Banach–Mazur 博弈决定性），据此直接排除 Vitali 集（若 $V\subseteq{\mathbb{R}}$ 为 ${\mathbb{Q}}$-陪集代表元集且具 Baire 性质，则 ${\mathbb{R}}=\bigcup_{q\in{\mathbb{Q}}}(V+q)$ 使 $V$ 不能贫集，故在某开区间 $I$ 上来集；取足够小非零有理数 $q\neq 0$ 使 $(I\cap(I+q))\neq\emptyset$，则 $V$ 与 $V+q$ 在该开区间内交集来集故非空，与两两不交矛盾）。更进一步，利用 Mycielski–\'Swierczkowski 覆盖博弈（I 逐位给出一点 $x$，II 在第 $n$ 步给出测度至多 $\varepsilon/4^{n+1}$ 的有限区间并 $G_n$，I 胜当且仅当 $x\in A\setminus\bigcup_n G_n$；II 有必胜策略则 $A$ 的外测度至多为 $\varepsilon$，I 有必胜策略则 $A$ 含正测度的可测子集），在 AD 下可将决定性转化为任意 $A\subseteq{\mathbb{R}}$ 的内外 Lebesgue 测度相等，即全部实数子集皆 Lebesgue 可测（因而在 AD 下不可能存在任何不可测集）。

### 11.6

下面 Python 脚本实现一般有限有向树（以节点元组路径表示）的良基环检测与 Kleene–Brouwer 线性序构造，逐对验证传递性、反对称性与“真延伸在前缀之前”性质，并以含环图演示非良基拒检。

```python
from functools import cmp_to_key

def check_tree_well_founded(adj):
    # DFS 3-color cycle detection: 0=unvisited, 1=visiting, 2=done
    color = {u: 0 for u in adj}
    def dfs(u):
        color[u] = 1
        for v in adj.get(u, []):
            if color.get(v, 0) == 1:
                return False
            if color.get(v, 0) == 0 and not dfs(v):
                return False
        color[u] = 2
        return True
    return all(color[u] != 0 or dfs(u) for u in adj)

def kb_cmp(s, t):
    if s == t: return 0
    if len(s) > len(t) and s[:len(t)] == t: return -1
    if len(t) > len(s) and t[:len(s)] == s: return 1
    for a, b in zip(s, t):
        if a != b:
            return -1 if a < b else 1
    return 0

nodes = [(), (0,), (1,), (0, 0), (0, 1), (1, 0), (1, 0, 2)]
# Verify strict total order axioms on nodes
for a in nodes:
    for b in nodes:
        assert kb_cmp(a, b) == -kb_cmp(b, a)  # antisymmetry / skew-symmetry
        if len(a) > len(b) and a[:len(b)] == b:
            assert kb_cmp(a, b) == -1         # proper extension precedes prefix
        for c in nodes:
            if kb_cmp(a, b) == -1 and kb_cmp(b, c) == -1:
                assert kb_cmp(a, c) == -1     # transitivity

kb_order = sorted(nodes, key=cmp_to_key(kb_cmp))
print("KB order verified:", kb_order)

good_adj = {(): [(0,), (1,)], (0,): [(0, 0), (0, 1)], (1,): [(1, 0)], (0, 0): [], (0, 1): [], (1, 0): []}
bad_adj = dict(good_adj)
bad_adj[(1, 0)] = [()]  # inject cycle back to root
print("Good tree well-founded?", check_tree_well_founded(good_adj))
print("Cyclic graph well-founded?", check_tree_well_founded(bad_adj))
```

  运行输出确认 Kleene–Brouwer 序排列为 $[(0,0), (0,1), (0,), (1,0,2), (1,0), (1,), ()]$，严格满足反对称性、传递性与真延伸在前公理，且正确检出回边 $(1,0)\to()$ 所导致的非良基环。

## 第 12 章\quad序数分析、Gentzen 相容性证明与证明挖掘

### 12.1

首先通过结构归纳验证两个基本性质（对任意 $b\ge 2$）：

1. **保持序关系**：若 $0\le m < n$，则 $\sigma_b(m) < \sigma_b(n)$（按最高项指数及其系数作字典序比较，因指数是更小的自然数，归结到递归假设）。
2. **基底提升不改序数**：$\sigma_{b+1}(B_{b\to b+1}(n)) = \sigma_b(n)$。事实上，把遗传 $b$-进制表示 $n = \sum_{i=1}^r c_i b^{e_i}$（$0 < c_i < b$，$e_1>\dots>e_r\ge 0$）的每个底数 $b$ 改为 $b+1$ 后，由于 $c_i < b < b+1$ 且由归纳假设指数 $e_i' = B_{b\to b+1}(e_i)$ 严格递减（$B_{b\to b+1}$ 保严格单调），所得表达恰好就是 $B_{b\to b+1}(n)$ 的合法**遗传 $(b+1)$-进制表示**；将其中全部 $b+1$ 换回 $\omega$ 并用归纳假设 $\sigma_{b+1}(e_i')=\sigma_b(e_i)$，即得 $\sigma_{b+1}(B_{b\to b+1}(n))=\sigma_b(n)$。

  现设 $n>0$。因 $B_{b\to b+1}(n) \ge n \ge 1$，有 $0 \le B_{b\to b+1}(n)-1 < B_{b\to b+1}(n)$。结合 (1) 与 (2) 立得

$$
\sigma_{b+1}\bigl(B_{b\to b+1}(n)-1\bigr) \;<\; \sigma_{b+1}\bigl(B_{b\to b+1}(n)\bigr) \;=\; \sigma_b(n).
$$

  因此 Goodstein 序列 $\{a_k\}$ 对应的序数序列 $\alpha_k \coloneqq \sigma_{k+2}(a_k)\in\varepsilon_0$ 在每次 $a_k>0$ 时均严格递降：$\alpha_0 > \alpha_1 > \alpha_2 > \cdots$。由序数 $\varepsilon_0$ 良序性（不存在无穷严格递降链），必存在有限步 $K$ 使得 $\alpha_K=0$，即 $a_K=0$。

### 12.2

逐项展开遗传进制表示并执行“底数加 $1$，再减 $1$”：

$$
\begin{aligned}
a_0 &= 3 = 2^1 + 1 && (\text{底 } 2,\; \sigma_2(a_0) = \omega + 1), \\
    a_1 &= (3^1 + 1) - 1 = 3 = 3^1 && (\text{底 } 3,\; \sigma_3(a_1) = \omega), \\
    a_2 &= 4^1 - 1 = 3 && (\text{底 } 4,\; \sigma_4(a_2) = 3), \\
    a_3 &= 3 - 1 = 2 && (\text{底 } 5,\; \sigma_5(a_3) = 2), \\
    a_4 &= 2 - 1 = 1 && (\text{底 } 6,\; \sigma_6(a_4) = 1), \\
    a_5 &= 1 - 1 = 0 && (\text{底 } 7,\; \sigma_7(a_5) = 0).
\end{aligned}
$$

  完整轨迹为 $3, 3, 3, 2, 1, 0$，共 $6$ 项，在第 $5$ 次迭代后归零。

### 12.3

先验证 $f_k$ 的三条初等单调性质（对所有 $k\ge 0$ 与 $n\ge 0$）：
  (i) $n < f_k(n) < f_k(n+1)$（对 $k$ 归纳：$k=0$ 显然；$k\to k+1$ 时 $f_{k+1}(n)=f_k^{n+1}(n) > n$，且 $f_k^{n+1}(n) < f_k^{n+1}(n+1) < f_k^{n+2}(n+1)=f_{k+1}(n+1)$）；
  (ii) $f_k(n) \le f_{k+1}(n)$（由 $f_k(n)\le f_k^{n+1}(n)$）；
  (iii) 对一切 $n\ge 1$，有 $f_k^2(n) \le f_{k+1}(n)$（因 $n+1\ge 2$ 且 $f_k(u)>u$）以及 $f_k(n+1) \le f_{k+1}(n)$（因 $n+1\le f_k(n)$，故 $f_k(n+1)\le f_k(f_k(n))=f_k^2(n)\le f_{k+1}(n)$）。

  现对原始递归函数 $g(x_1,\dots,x_r)$ 的生成推导作结构归纳，证明存在 $k\ge 1$ 使对一切 $\vec x\in{\mathbb{N}}^r$ 均有 $g(\vec x) < f_k(\max(\vec x)+1)$（记 $n\coloneqq\max(\vec x)+1\ge 1$）：

- **零函数** $Z(x)=0$：$0 < 2x+3 = f_1(x+1)$。
- **后继函数** $S(x)=x+1$：$x+1 < 2x+3 = f_1(x+1)$。
- **投影函数** $P^r_i(\vec x)=x_i$：$x_i < \max(\vec x)+1 < f_1(n)$。
- **复合** $g(\vec x)=h(p_1(\vec x),\dots,p_m(\vec x))$：由归纳假设与 (ii) 选取统一上界下标 $c\ge 1$ 使 $h(\vec y)<f_c(\max(\vec y)+1)$ 与 $p_j(\vec x)<f_c(n)$。因严格不等式给出 $\max_j p_j(\vec x)+1 \le f_c(n)$，故 $g(\vec x) < f_c(f_c(n)) = f_c^2(n) \le f_{c+1}(n)$（由 (iii) 与 $n\ge 1$）。
- **原始递归** $g(\vec x,0)=h(\vec x)$，$g(\vec x,y+1)=p(\vec x,y,g(\vec x,y))$：取统一上界 $c\ge 1$ 支配 $h$ 与 $p$。对 $y$ 作内层归纳证 $g(\vec x,y) < f_c^{y+1}(\max(\vec x,y)+1)$：$y=0$ 直接由 $h$ 得出；$y\to y+1$ 时，记 $m\coloneqq\max(\vec x,y+1)+1$，由归纳假设得 $g(\vec x,y)+1 \le f_c^{y+1}(\max(\vec x,y)+1) \le f_c^{y+1}(m)$，又 $\max(\vec x,y)+1\le m < f_c^{y+1}(m)$，故

$$
g(\vec x,y+1) \;<\; f_c\bigl(\max(\vec x,y,g(\vec x,y))+1\bigr) \;\le\; f_c\bigl(f_c^{y+1}(m)\bigr) \;=\; f_c^{y+2}(m).
$$

    最后因 $n=\max(\vec x,y)+1 \ge y+1$，立得 $g(\vec x,y) < f_c^{y+1}(n) \le f_c^n(n) < f_c^{n+1}(n) = f_{c+1}(n)$。

  特别地，对任意一元原始递归函数 $g(n)$，选取 $k\ge 1$ 使 $g(n)<f_k(n+1)$。当 $n\ge k$ 时，由 (iii) 与 (ii) 得 $g(n) < f_k(n+1) \le f_{k+1}(n) \le f_{n+1}(n) = f_\omega(n)$。故 $f_\omega$ 渐近支配所有原始递归函数。

### 12.4

先分别翻译前件 $\varphi\equiv\forall x\,\exists y\,A(x,y)$ 与后件 $\psi\equiv\forall u\,\exists v\,B(u,v)$（$A,B$ 无量词）：

$$
\varphi^D \;\equiv\; \exists Y\,\forall x\; A\bigl(x, Y(x)\bigr),\qquad
    \psi^D \;\equiv\; \exists V\,\forall u\; B\bigl(u, V(u)\bigr),
$$

  其中 $Y:{\mathbb{N}}\to{\mathbb{N}}$ 与 $V:{\mathbb{N}}\to{\mathbb{N}}$ 为一阶函数类型。

  再套用蕴涵式规则 $(\varphi\to\psi)^D \equiv \exists U, X\,\forall y_0, u_0\,\bigl(\varphi_D(y_0, X(y_0, u_0)) \to \psi_D(U(y_0), u_0)\bigr)$，并将见证变量名对齐为 $Y, X, U$，得到：

$$
\bigl(\varphi\to\psi\bigr)^D \;\equiv\; \exists U, X\;\forall Y, u\;\Bigl(A\bigl(X(Y, u),\, Y(X(Y, u))\bigr) \;\to\; B\bigl(u,\, U(Y)(u)\bigr)\Bigr).
$$

  各泛函的依赖关系与类型签名为：

- $U : ({\mathbb{N}}\to{\mathbb{N}})\to({\mathbb{N}}\to{\mathbb{N}})$（高阶泛函）：给定前件 Skolem 见证函数 $Y$ 与后件挑战参数 $u$，输出后件见证值 $v = U(Y)(u)\in{\mathbb{N}}$；
- $X : ({\mathbb{N}}\to{\mathbb{N}})\times{\mathbb{N}}\to{\mathbb{N}}$（高阶泛函）：给定 $Y$ 与挑战 $u$，输出一个前件反例查询点 $x = X(Y, u)\in{\mathbb{N}}$；若 $Y$ 在 $x$ 处确实满足 $A(x, Y(x))$，则 $U(Y)(u)$ 必满足 $B(u, U(Y)(u))$。

### 12.5

先陈述并易证两项无高度损失的**逆引理**（对规则直接超限归纳）：

- *$\land$-逆引理*：若 $\vdash^\alpha_\rho \Gamma, \psi_0\land\psi_1$，则对 $j=0,1$ 均有 $\vdash^\alpha_\rho \Gamma, \psi_j$。
- *$\forall$-逆引理*：若 $\vdash^\alpha_\rho \Gamma, \forall x\,\psi(x)$，则对每个 $n\in{\mathbb{N}}$ 均有 $\vdash^\alpha_\rho \Gamma, \psi(\bar n)$。

  （证明均通过对 $\alpha$ 归纳：公理情形 $\psi_0\land\psi_1$ 或 $\forall x\,\psi$ 不是原子文字故 $\Gamma$ 本身已是公理；末步引入目标公式时取对应前提再弱化；末步非目标公式时对前提施归纳假设并重施同规则。）

  现证引理 12.1：假设 $\mathrm{rk}(\varphi)=\rho$，且 $\vdash^\alpha_\rho \Gamma,\varphi$、$\vdash^\beta_\rho \Delta,\neg\varphi$。分两类：

  **情形 1：$\rho=0$（$\varphi$ 为闭原子文字）**。必有 $\varphi$ 与 $\neg\varphi$ 中恰有一真一假。若 $\varphi$ 为真，则 $\neg\varphi$ 为假；在证明 $\vdash^\beta_0\Delta,\neg\varphi$ 中，$\neg\varphi$ 绝不可能成为公理的真文字，也不是任何逻辑规则的主公式（因无割或仅含原子文字），故直接从整棵树中删除 $\neg\varphi$ 得到 $\vdash^\beta_0\Delta$，经弱化得 $\vdash^{\alpha\#\beta}_0\Gamma,\Delta$（因 $\beta\le\alpha\#\beta$）。若 $\varphi$ 为假，对称删除 $\varphi$ 得 $\vdash^\alpha_0\Gamma$，经弱化得 $\vdash^{\alpha\#\beta}_0\Gamma,\Delta$。

  **情形 2：$\rho>0$**。$\alpha\#\beta$ 关于 $\alpha,\beta$ 对称，故不妨设 $\varphi$ 是 $\land$-型或 $\forall$-型公式（否则交换 $\varphi$ 与 $\neg\varphi$ 的角色）。对 $\beta$ 作超限归纳：

- *子情形 2a：末步为公理*。因 $\mathrm{rk}(\neg\varphi)=\rho>0$，$\neg\varphi$ 不是文字，故 $\Delta$ 本身含真原子文字，故 $\vdash^{\alpha\#\beta}_\rho\Gamma,\Delta$。
- *子情形 2b：末步不以 $\neg\varphi$ 为主公式*。前提形如 $\vdash^{\beta_i}_\rho \Delta_i, \neg\varphi$（$\beta_i<\beta$）。由归纳假设得 $\vdash^{\alpha\#\beta_i}_\rho \Gamma, \Delta_i$，重施同规则（若是割规则，其割秩仍 $<\rho$）得高度 $\sup_i\bigl((\alpha\#\beta_i)+1\bigr)\le\alpha\#\beta$。
- *子情形 2c：$\varphi=\psi_0\land\psi_1$，$\neg\varphi=\neg\psi_0\lor\neg\psi_1$ 且末步引入 $\neg\varphi$*。前提形如 $\vdash^{\beta_0}_\rho \Delta, \neg\varphi, \neg\psi_j$（$\beta_0<\beta$，已允许保留主公式以涵盖隐式缩并）。先由归纳假设得 $\vdash^{\alpha\#\beta_0}_\rho \Gamma, \Delta, \neg\psi_j$；再由 $\land$-逆引理得 $\vdash^\alpha_\rho \Gamma, \psi_j$（并弱化为 $\Gamma,\Delta,\psi_j$）。因 $\mathrm{rk}(\psi_j) < \mathrm{rk}(\varphi) = \rho$，可执行一次合法的**割规则**，得高度 $(\alpha\#\beta_0)+1\le\alpha\#\beta$。
- *子情形 2d：$\varphi=\forall x\,\psi(x)$，$\neg\varphi=\exists x\,\neg\psi(x)$ 且末步引入 $\neg\varphi$*。前提为某自然数 $m$ 的 $\vdash^{\beta_0}_\rho \Delta, \neg\varphi, \neg\psi(\bar m)$（$\beta_0<\beta$）。先由归纳假设得 $\vdash^{\alpha\#\beta_0}_\rho \Gamma, \Delta, \neg\psi(\bar m)$；再由 $\forall$-逆引理得 $\vdash^\alpha_\rho \Gamma, \psi(\bar m)$（弱化至 $\Gamma,\Delta,\psi(\bar m)$）。因 $\mathrm{rk}(\psi(\bar m)) < \rho$，执行合法割规则得高度 $(\alpha\#\beta_0)+1 \le \alpha\#\beta$。

### 12.6

下面 Python 脚本定义含序数高度（使用 CNF 三元组编码）的微型 $\omega$-证明树节点，检查 $\mathrm{TI}(\omega^2)$ 阶梯割节点经过降秩归约与单步切消后的高度上界 $\omega^{\alpha_0}\#\omega^{\alpha_1} < \omega^\alpha$，并验证全部高度不等式。

```python
# Minimal ordinal-labeled omega-proof cut-elimination height verifier
def cnf_cmp(a, b):
    for (ea, ca), (eb, cb) in zip(a, b):
        c = cnf_cmp(ea, eb)
        if c != 0: return c
        if ca != cb: return -1 if ca < cb else 1
    return -1 if len(a) < len(b) else (1 if len(a) > len(b) else 0)

def cnf_add(a, b):
    if not a: return b
    if not b: return a
    eb0, cb0 = b[0]
    pre = [t for t in a if cnf_cmp(t[0], eb0) > 0]
    same = [t[1] for t in a if cnf_cmp(t[0], eb0) == 0]
    if same:
        return tuple(pre) + ((eb0, same[0] + cb0),) + b[1:]
    return tuple(pre) + b

def cnf_nsum(a, b):
    # Hessenberg natural sum: add coefficients of equal exponents
    out = list(a)
    for e, c in b:
        i = 0
        while i < len(out) and cnf_cmp(out[i][0], e) > 0: i += 1
        if i < len(out) and out[i][0] == e: out[i] = (e, out[i][1] + c)
        else: out.insert(i, (e, c))
    return tuple(out)

def cnf_omega_pow(a):
    return ((a, 1),)

def cnf_succ(a):
    return cnf_add(a, (((), 1),))

def cnf_str(a):
    if not a: return "0"
    out = []
    for e, c in a:
        if not e: out.append(str(c))
        else:
            b = "w" if e == (((), 1),) else f"w^{{{cnf_str(e)}}}"
            out.append(b if c == 1 else f"{b}*{c}")
    return " + ".join(out)

class ProofNode:
    def __init__(self, rule, concl, height, cut_rank=0, children=()):
        self.rule = rule
        self.concl = concl
        self.height = height
        self.cut_rank = cut_rank
        self.children = children

def elim_height(node, target_rank):
    # Check proof tree invariant and compute post-elimination height <= omega to height
    if node.rule == "axiom":
        h = cnf_omega_pow(())  # 1
        assert cnf_cmp(h, cnf_omega_pow(node.height)) <= 0
        return h
    ch = [elim_height(c, target_rank) for c in node.children]
    if node.rule == "cut" and node.cut_rank == target_rank:
        h = cnf_nsum(ch[0], ch[1])
    else:
        m = ch[0]
        for x in ch[1:]:
            if cnf_cmp(x, m) > 0: m = x
        h = cnf_succ(m)
    bound = cnf_omega_pow(node.height)
    assert cnf_cmp(h, bound) <= 0, f"Bound failed: {cnf_str(h)} > {cnf_str(bound)}"
    return h

ZERO = ()
ONE = (((), 1),)
W = ((ONE, 1),)
W2 = ((cnf_add(ONE, ONE), 1),) # omega to 2
W2_PLUS_1 = cnf_succ(W2)
W2_PLUS_2 = cnf_succ(W2_PLUS_1)

# Build a miniature TI(omega to 2) ladder with a rank-1 cut
ax1 = ProofNode("axiom", "true", ZERO)
step1 = ProofNode("omega", "forall x P(x)", W2, children=(ax1,))
step2 = ProofNode("exists", "exists x ~P(x)", W2_PLUS_1, children=(ax1,))
root = ProofNode("cut", "empty", W2_PLUS_2, cut_rank=1, children=(step1, step2))

res_h = elim_height(root, 1)
print("Original height:", cnf_str(root.height))
print("Post-elim height:", cnf_str(res_h))
print("Upper bound w^alpha:", cnf_str(cnf_omega_pow(root.height)))
print("Strictly <= w^alpha?", cnf_cmp(res_h, cnf_omega_pow(root.height)) <= 0)
```

  输出确认：原始高度标号为 $\omega^2+2$ 的割节点在消去割秩 $1$ 后，有限截断树实际计算高度为 $4$（对应的理论最坏高度上界为 $\omega^{\omega^2+2}$），严格满足 $\alpha'\le\omega^\alpha$ 不等式。

## 第 13 章\quad图灵度、算术/解析层级与逆向数学五大系统

### 13.1

首先构造一对**两两不交的递归不可分离 c.e. 集合** $A_0, A_1\subseteq{\mathbb{N}}$：

$$
A_0 \;\coloneqq\; \{e\in{\mathbb{N}} : \Phi_e(e)\downarrow = 0\},\qquad
    A_1 \;\coloneqq\; \{e\in{\mathbb{N}} : \Phi_e(e)\downarrow = 1\}.
$$

  显然 $A_0, A_1$ 为 c.e. 且 $A_0\cap A_1=\emptyset$。验证无任何可计算集合 $C$ 满足 $A_0\subseteq C$ 且 $C\cap A_1=\emptyset$：反设存在可计算特征函数 $\Phi_{e_0}$ 满足 $x\in A_0\implies\Phi_{e_0}(x)=1$ 且 $x\in A_1\implies\Phi_{e_0}(x)=0$。考察 $x=e_0$：若 $\Phi_{e_0}(e_0)=0$ 则 $e_0\in A_0$，故应得 $\Phi_{e_0}(e_0)=1$，矛盾；若 $\Phi_{e_0}(e_0)=1$ 则 $e_0\in A_1$，故应得 $\Phi_{e_0}(e_0)=0$，矛盾（全函数必停机输出 $0$ 或 $1$）。

  据此定义**Kleene 树** $T\subseteq 2^{<\omega}$：规定长度为 $n$ 的二元串 $\sigma\in 2^n$ 属于 $T$，当且仅当对所有 $e < n$：

$$
\bigl(\Phi_{e,n}(e)\downarrow = 0 \implies \sigma(e) = 1\bigr) \;\land\; \bigl(\Phi_{e,n}(e)\downarrow = 1 \implies \sigma(e) = 0\bigr),
$$

  其中 $\Phi_{e,n}(e)\downarrow$ 表示在第 $n$ 步计算内停机。

- *可计算性与树封闭性*：判定 $\sigma\in T$ 只需在有界步数 $n$ 内模拟至多 $n$ 台图灵机，显然可计算（$\Delta^0_1$）；若 $\sigma\in T$，则其任何前缀 $\tau\subset\sigma$ 长度更小、限制更弱，故 $\tau\in T$。
- *无限性*：对任意 $n\in{\mathbb{N}}$，定义 $\sigma_n(e)=1$ 若 $\Phi_{e,n}(e)\downarrow=0$，否则 $\sigma_n(e)=0$（$e<n$）；因 $A_0\cap A_1=\emptyset$，不会同时出现 $0$ 和 $1$，故 $\sigma_n\in T\cap 2^n$，因此 $T$ 无限。
- *无任何可计算无限路径*：设 $P\in[T]$ 为任意无限路径，将其视作集合 $C\coloneqq\{e\in{\mathbb{N}} : P(e)=1\}$。若 $e\in A_0$，则存在某步 $n>e$ 使 $\Phi_{e,n}(e)\downarrow=0$，由 $P\upharpoonright n\in T$ 得 $P(e)=1$，即 $e\in C$；同理若 $e\in A_1$，得 $P(e)=0$，即 $e\notin C$。故 $C$ 分离 $A_0$ 与 $A_1$，不可能可计算。

### 13.2

在 $\mathrm{RCA}_0$ 上，已知任意算术概括均等价于“对每个集合 $X$，任意单射 $f:{\mathbb{N}}\to{\mathbb{N}}$（可相对化于 $X$）的值域 $\operatorname{ran}(f)=\{m : \exists k\,(f(k)=m)\}$ 存在”。（原因：将任意 $\Sigma^0_1$ 集 $\{\exists k\,\theta(m,k)\}$ 枚举为单射之值域即可得到图灵跳跃 $X'$，进而迭代获得全部算术集合。）

  给定任意单射 $f:{\mathbb{N}}\to{\mathbb{N}}$，在 $\mathrm{RCA}_0$ 中定义递增有界实数序列：

$$
a_n \;\coloneqq\; \sum_{k=0}^n 2^{-f(k)} \qquad (n\in{\mathbb{N}}).
$$

  因 $f$ 单射，各项指数互不相同，故 $0 \le a_n \le \sum_{j=0}^\infty 2^{-j} = 2$，且 $\{a_n\}$ 严格递增。由假设的单调有界收敛定理，存在极限实数 $a = \lim_{n\to\infty} a_n \in [0, 2]$。

  下证 $\operatorname{ran}(f)$ 对 $a$ 与 $f$ 是**$\Delta^0_1$ 可定义的**（从而在 $\mathrm{RCA}_0$ 中存在）：固定任意 $m\in{\mathbb{N}}$。寻找一个足够大的下标 $N_m\in{\mathbb{N}}$ 使得 $a - a_{N_m} < 2^{-m}$（由 $\lim a_n = a$ 存在性，可有效搜索出这样的 $N_m$，这是一个全搜索故 $\Delta^0_1$）。断言：

$$
m\in\operatorname{ran}(f) \iff \exists k\le N_m,\; f(k) = m.
$$

  显然若 $\exists k\le N_m$ 使 $f(k)=m$ 则 $m\in\operatorname{ran}(f)$。反之，若存在 $k > N_m$ 使 $f(k)=m$，则

$$
a - a_{N_m} \;\ge\; a_k - a_{N_m} \;\ge\; 2^{-f(k)} \;=\; 2^{-m},
$$

  与 $a - a_{N_m} < 2^{-m}$ 直接矛盾。因右侧为有界量词判定式，故 $\operatorname{ran}(f)$ 属于 $\Delta^0_1$ 从而存在。由此得 $\mathrm{ACA}_0$。

### 13.3

**($\Rightarrow$) $\mathrm{WKL}_0\implies$ 连续函数达最大值**：设 $f:[0,1]\to{\mathbb{R}}$ 连续（以连续码给出，不预设一致连续模）。由 $\mathrm{WKL}_0$ 得 Heine–Borel 紧致性。对每个 $n$，连续码所给出的、使 $f$ 振幅小于 $2^{-n}$ 的有理开区间覆盖 $[0,1]$；搜索一个有限子覆盖，便得 $f$ 的一致连续模。于是在充分细的有理网格上取最大值 $M_k$，误差小于 $2^{-k}$，得到快速 Cauchy 列，其极限 $M=\sup_{x\in[0,1]} f(x)$ 存在。

  若 $M$ 不被达到，则 $f(x)<M$ 处处成立，开集 $U_k=\{x\in[0,1] : f(x)<M-2^{-k}\}$（$k\in{\mathbb{N}}$）递增地覆盖 $[0,1]$。由有限子覆盖，存在 $K$ 使 $f<M-2^{-K}$ 处处成立，与 $M=\sup f$ 矛盾。故存在 $x^*\in[0,1]$ 使 $f(x^*)=M$。

  **($\Leftarrow$) 达最大值 $\implies \mathrm{WKL}_0$**：反设某无限二元树 $T\subseteq 2^{<\omega}$ 没有无限路径。通过标准三分 Cantor 集 $\mathcal{C}\subseteq[0,1]$ 将每个节点 $\sigma\in 2^{<\omega}$ 对应闭区间 $J_\sigma\subseteq[0,1]$（长 $3^{-|\sigma|}$）。记极小死胡同族为 $L_T\coloneqq\{\sigma\in 2^{<\omega}\setminus T : \forall\tau\subsetneq\sigma,\,\tau\in T\}$（对应闭区间 $J_\sigma$ 两两不交，且任意同层节点间空隙宽至少 $3^{-|\sigma|}$）。对每个 $\sigma\in L_T$ 构造分段线性隆起函数 $h_\sigma:[0,1]\to[0,4^{-|\sigma|}]$：在 $J_\sigma$ 上恒等于 $4^{-|\sigma|}$，在左右各宽 $\frac{1}{3}\cdot 3^{-|\sigma|}$ 的邻近空隙内线性降至 $0$，其余处为 $0$。令

$$
g(x) \;\coloneqq\; \operatorname{dist}(x, \mathcal{C}) + \sum_{\sigma\in L_T} h_\sigma(x) \qquad (x\in[0,1]).
$$

  因各 $h_\sigma$ 支撑互不重叠且斜率上界为 $3\cdot(3/4)^{|\sigma|}\to 0$，级数在 $\mathrm{RCA}_0$ 中一致可计算收敛（具备显式连续模），故 $f(x)\coloneqq -g(x)$ 在 $[0,1]$ 上连续。验证 $g(x)>0$ 处处成立：若 $x\notin\mathcal{C}$ 则 $\operatorname{dist}(x,\mathcal{C})>0$；若 $x\in\mathcal{C}$，因 $T$ 无无限路径，$x$ 的二元前缀必命中某个极小死胡同 $\sigma\in L_T$，故 $g(x)\ge h_\sigma(x)=4^{-|\sigma|}>0$。另一方面，因 $T$ 无限，对每个 $n$ 可取 $\tau_n\in T\cap 2^n$，取 $J_{\tau_n}$ 左端点 $y_n\in\mathcal{C}$；则 $\operatorname{dist}(y_n,\mathcal{C})=0$ 且 $y_n$ 所属极小死胡同长度必 $>n$，于是 $0 < g(y_n) \le 4^{-(n+1)}\to 0$。从而 $\sup_{x\in[0,1]} f(x) = 0$ 但处处 $f(x) < 0$，与连续函数达到最大值矛盾。故 $T$ 必有无限路径。

### 13.4

按优先序 $R_0 > R_1 > R_2 > \cdots$ 记：

- $I_k$ 为需求 $R_k$ 在整个构造中**行动**（把见证元枚举入 $A$ 或 $B$ 并建立约束）的总次数；
- $J_k$ 为需求 $R_k$ 被高优先级需求 $R_j$（$j<k$）**伤害**的总次数。

  **关键观察**：在 $R_k$ 初始开始时以及每次遭受伤害重置后，直至下一次遭受伤害之前，一旦 $R_k$ 执行了一次行动（枚举其见证元 $x_k$ 并设置约束），该见证元即被标记为“已满足”，除非再次被某个 $j<k$ 伤害，否则 $R_k$ 绝不会再次行动。因此

$$
I_k \;\le\; J_k + 1.
$$

  又因为只有高优先级需求 $R_j$（$j<k$）的每一次行动才会伤害 $R_k$（最坏情形下每次行动均伤害 $R_k$），故

$$
J_k \;\le\; \sum_{j=0}^{k-1} I_j.
$$

  对 $k\ge 0$ 作强数学归纳，证明 $I_k \le 2^k$ 且 $J_k \le 2^k - 1$：

- *基础步 $k=0$*：$R_0$ 无更高优先级需求，故 $J_0 = 0 = 2^0 - 1$，从而 $I_0 \le 0 + 1 = 1 = 2^0$。
- *归纳步*：假设对一切 $j<k$ 均有 $I_j \le 2^j$。则

$$
J_k \;\le\; \sum_{j=0}^{k-1} I_j \;\le\; \sum_{j=0}^{k-1} 2^j \;=\; 2^k - 1,
$$

    进而 $I_k \le J_k + 1 \le (2^k - 1) + 1 = 2^k$。

  由于每个 $J_k$ 有限，存在最后一次伤害阶段 $s_k$；自 $s_k$ 以后 $R_k$ 的见证元 $x_k$（在尚未存在时选取一次即永久固定）和约束 $r_k$ 再也不被更改。故 $R_k$ 最终稳定并获满足：若 $\Phi_e^B(x_k)\downarrow=0$（对 $k=2e$），必在某个阶段 $t>s_k$ 被枚举入 $A$ 并冻结 $B$ 在其查询段（确保最终 $B$ 与 $B_t$ 在查询段一致），故 $\Phi_e^B(x_k)=0\neq 1=A(x_k)$；否则 $x_k\notin A$，故 $A(x_k)=0\neq\Phi_e^B(x_k)$。

### 13.5

**($\Leftarrow$) 素理想存在 $\implies \mathrm{WKL}_0$**：设 $T\subseteq 2^{<\omega}$ 为无限二元树。对 $\sigma\in 2^{<\omega}$，若有 $n>|\sigma|$ 使 $\sigma^\frown 0,\sigma^\frown 1$ 中恰有一个在 $T$ 中有长为 $n$ 的延伸，就说 $\sigma$ *已决*；取最小的这种 $n$ 记为 $n_\sigma$，并把没有延伸的一侧记为 $i_\sigma\in\{0,1\}$（一侧枯竭后不会复活，故 $i_\sigma$ 与 $n$ 的选取无关）。“$\sigma$ 已决”只是 $\Sigma^0_1$ 条件，$\mathrm{RCA}_0$ 未必能判定；下面的环把它藏进幂次。

  对已决的 $\sigma$，令 $q_\sigma\coloneqq(x_\sigma-1)^{n_\sigma}$（$i_\sigma=0$）或 $q_\sigma\coloneqq x_\sigma^{n_\sigma}$（$i_\sigma=1$），并取

$$
R_T \;\coloneqq\; {\mathbb{Q}}[x_\sigma : \sigma\in 2^{<\omega}] \big/ \bigl(q_\sigma : \sigma\text{ 已决}\bigr).
$$

  各 $q_\sigma$ 是不同变元的首一多项式，故每个元素有唯一的代表多项式，其中已决的 $x_\sigma$ 次数小于 $n_\sigma$。检验或化简一个多项式时，对其中次数为 $d$ 的 $x_\sigma$ 只需查看是否 $n_\sigma\le d$，这是有界搜索。故 $R_T$ 是 $\mathrm{RCA}_0$ 中存在的可数交换环，且 $1\neq 0$。

  由假设取 $R_T$ 的素理想 $P$。若 $\sigma$ 已决且 $i_\sigma=1$，则 $x_\sigma^{n_\sigma}=0\in P$，故 $x_\sigma\in P$；若 $i_\sigma=0$，则 $x_\sigma-1\in P$，故 $x_\sigma\notin P$。递归定义 $f$：记 $\sigma=f\upharpoonright k$，令 $f(k)=0$ 当且仅当 $x_\sigma\in P$。于是 $\sigma$ 已决时 $f(k)=1-i_\sigma$，总是走向未枯竭的一侧。对 $k$ 归纳证明：$f\upharpoonright k$ 对一切 $n\ge k$ 在 $T$ 中都有长为 $n$ 的延伸（$\Pi^0_1$ 归纳，在 $\mathrm{RCA}_0$ 中可用）。$k=0$ 时由 $T$ 无限得出。设对 $\sigma=f\upharpoonright k$ 成立，若 $\sigma^\frown f(k)$ 没有某个长度 $n$ 的延伸，则另一侧必有，从而 $\sigma$ 已决且 $i_\sigma=f(k)$，矛盾。特别地，每个 $f\upharpoonright k\in T$，即 $f\in[T]$。

  **($\Rightarrow$) $\mathrm{WKL}_0\implies$ 素理想存在**：设 $R=\{r_0, r_1, \dots\}$ 为可数交换环且 $1\neq 0$。在 $\mathrm{RCA}_0$ 中引入命题变元 $p_r$（意指 $r\in P$）与公理集 $\Gamma$：

$$
p_0,\quad \neg p_1,\quad p_a\land p_b\to p_{a+b},\quad p_a\to p_{ra},\quad p_{ab}\to p_a\lor p_b \qquad (\forall r,a,b\in R).
$$

  在 $\mathrm{RCA}_0$ 中，命题逻辑紧致性定理等价于 $\mathrm{WKL}_0$：若 $\Gamma$ 的每个有限子集 $\Gamma_0$ 皆可满足，则将所有满足 $\Gamma_0$（限制于前 $n$ 变元）的真值赋值构成一棵无限可计算二元树，由 $\mathrm{WKL}_0$ 抽取的无限路径即给出 $\Gamma$ 的全局真值赋值 $v$，进而 $P\coloneqq\{r\in R : v(p_r)=\top\}$ 即为 $R$ 的真素理想。

  余下验证 $\Gamma$ 的任意有限子集 $\Gamma_0$ 可满足：记 $\Gamma_0$ 提及的有限环元集为 $S=\{s_1,\dots,s_m\}\subseteq R$，并设它们满足的有限条加乘关系对应多项式 $f_1,\dots,f_k\in{\mathbb{Z}}[x_1,\dots,x_m]$（将 $s_i$ 映射至 $x_i$ 后在 $R$ 内归零），置理想 $J\coloneqq(f_1,\dots,f_k)\subseteq{\mathbb{Z}}[x_1,\dots,x_m]$。由于存在环同态 ${\mathbb{Z}}[\vec x]/J \to R$，若 $1\in J$ 则必有 $1=0$ 在 $R$ 中成立，矛盾；故 $1\notin J$。

- 若 $J\cap{\mathbb{Z}} = \{0\}$（即 $1\notin J{\mathbb{Q}}[\vec x]$），由 ${\mathbb{Q}}$ 上有效 Hilbert 零点定理，存在有限代数扩域 $K/{\mathbb{Q}}$ 及环同态 $\psi:{\mathbb{Z}}[\vec x]/J\to K$；
- 若存在正整数 $N\in J\cap{\mathbb{Z}}$（$N\ge 2$），分解 $N=\prod_i p_i^{e_i}$；必存在某素因子 $p\mid N$ 使 $1\notin J{\mathbb{F}}_p[\vec x]$（否则对每 $i$ 写 $1-p_i^{e_i}h_i\in J$，乘积得 $N\prod h_i\equiv 1\pmod J$，与 $N\in J$ 矛盾），由 ${\mathbb{F}}_p$ 上有效零点定理得有限扩域 $K={\mathbb{F}}_{p^d}$ 及同态 $\psi:{\mathbb{Z}}[\vec x]/J\to K$。

  在两情形下，$K$ 皆为域（无零因子），故令 $v(p_{s_i})=\top \iff \psi(x_i)=0$（若 $s_i=0$ 强制置 $\top$，$s_i=1$ 强制置 $\bot$）即满足 $\Gamma_0$ 中全部加、乘与素性公式（因 $\ker(\psi)$ 为素理想）。由此 $\Gamma$ 有限可满足，由 $\mathrm{WKL}_0$ 得 $R$ 的素理想。

### 13.6

下面 Python 脚本构造深度 $d=8$ 的有限 Kleene 树截断（依托合成的有限停机步骤模拟不交 c.e. 集 $A_0, A_1$），统计各层节点数，并演示 Jockusch–Soare 低基定理的“始终进入更大/未枯竭子树”分支选择启发式。

```python
# Finite truncation of Kleene tree and Low Basis branching heuristic
# Synthetic disjoint c.e. outputs at step e: 0->forced bit 1, 1->forced bit 0, None->free
forced_outputs = {
    0: (2, 0),  # machine 0 halts at step 2 with 0 -> sigma[0] must be 1
    1: (4, 1),  # machine 1 halts at step 4 with 1 -> sigma[1] must be 0
    2: (7, 0),  # machine 2 halts at step 7 with 0 -> sigma[2] must be 1
    4: (6, 1),  # machine 4 halts at step 6 with 1 -> sigma[4] must be 0
}

def in_kleene_tree(sigma):
    n = len(sigma)
    for e in range(n):
        if e in forced_outputs:
            t_halt, out = forced_outputs[e]
            if t_halt <= n:
                if out == 0 and sigma[e] != "1": return False
                if out == 1 and sigma[e] != "0": return False
    return True

depth = 8
layers = {0: [""]}
for d in range(1, depth + 1):
    nxt = []
    for s in layers[d - 1]:
        for b in ("0", "1"):
            cand = s + b
            if in_kleene_tree(cand):
                nxt.append(cand)
    layers[d] = nxt

for d in range(depth + 1):
    print(f"Level {d}: {len(layers[d]):3d} surviving nodes")

# Low-basis style greedy choice: pick bit that preserves reachability to max depth
cur = ""
for d in range(depth):
    left_ok = any(s.startswith(cur + "0") for s in layers[depth])
    right_ok = any(s.startswith(cur + "1") for s in layers[depth])
    # Always prefer 0 (leftmost infinite branch) if reachable, else 1
    cur += "0" if left_ok else "1"
    assert left_ok or right_ok
print("Selected low-basis style path to depth 8:", cur)
```

  输出显示受停机条件剪枝后，第 $8$ 层仍保留 $16$ 个存活节点，且“优先左支保持达底”策略成功选出满足全部有界停机分离条件的路径（注：在实际 $\omega$-树中，每步调用 $\emptyset'$ 判定左/右子树是否无限可严格将路径的跳跃压低在 $\emptyset'$ 内）。

## 第 14 章\quad依值类型论、构造演算与 Curry–Howard–Lambek 对应

### 14.1

统一采用基本 $J$-消去子 $J(C, d, a, b, p) : C(a,b,p)$（满足 $J(C,d,a,a,\mathrm{refl}_a)\equiv d(a)$）：

1. **对称性 $\mathrm{symm}$**：取动机 $C(x,y,p) \coloneqq \mathrm{Id}_A(y,x)$，基例 $d(x) \coloneqq \mathrm{refl}_x : \mathrm{Id}_A(x,x)$。则

$$
\mathrm{symm}(a,b,p) \;\coloneqq\; J\bigl(\lambda x\,y\,p.\,\mathrm{Id}_A(y,x),\; \lambda x.\,\mathrm{refl}_x,\; a,\; b,\; p\bigr) : \mathrm{Id}_A(b,a).
$$

    检验：$\mathrm{symm}(a,a,\mathrm{refl}_a) \equiv \mathrm{refl}_a$。
2. **传递性 $\mathrm{trans}$**：取动机 $C(x,y,p) \coloneqq \Pi_{z:A}\,\bigl(\mathrm{Id}_A(y,z)\to\mathrm{Id}_A(x,z)\bigr)$，基例 $d(x) \coloneqq \lambda z\,q.\,q : \Pi_{z:A}\,(\mathrm{Id}_A(x,z)\to\mathrm{Id}_A(x,z))$。则

$$
\mathrm{trans}(a,b,c,p,q) \;\coloneqq\; J(C, d, a, b, p)\,c\,q : \mathrm{Id}_A(a,c).
$$

    检验：$\mathrm{trans}(a,a,c,\mathrm{refl}_a,q) \equiv (\lambda z\,q.\,q)\,c\,q \equiv q$。
3. **函数同余 $\mathrm{ap}_f$**（对 $f:A\to B$）：取动机 $C(x,y,p)\coloneqq\mathrm{Id}_B(f(x),f(y))$，基例 $d(x)\coloneqq\mathrm{refl}_{f(x)}$。则

$$
\mathrm{ap}_f(a,b,p) \;\coloneqq\; J\bigl(\lambda x\,y\,p.\,\mathrm{Id}_B(f(x),f(y)),\; \lambda x.\,\mathrm{refl}_{f(x)},\; a,\; b,\; p\bigr) : \mathrm{Id}_B(f(a), f(b)).
$$

    检验：$\mathrm{ap}_f(a,a,\mathrm{refl}_a)\equiv\mathrm{refl}_{f(a)}$。

### 14.2

在 System F 中定义：

$$
\begin{aligned}
\mathrm{CNat} &\coloneqq \forall\alpha.\,(\alpha\to\alpha)\to\alpha\to\alpha, \\
    c_n &\coloneqq \Lambda\alpha.\,\lambda s:\alpha\to\alpha.\,\lambda z:\alpha.\, s^n(z), \\
    \mathrm{succ} &\coloneqq \lambda n:\mathrm{CNat}.\,\Lambda\alpha.\,\lambda s.\,\lambda z.\, s\,(n\,\alpha\,s\,z), \\
    \mathrm{add} &\coloneqq \lambda m:\mathrm{CNat}.\,\lambda n:\mathrm{CNat}.\,\Lambda\alpha.\,\lambda s.\,\lambda z.\, m\,\alpha\,s\,(n\,\alpha\,s\,z).
\end{aligned}
$$

  逐步 $\beta$-归约验证 $\mathrm{add}\,c_1\,c_2$：

$$
\begin{aligned}
\mathrm{add}\,c_1\,c_2
    &\to_\beta^* \Lambda\alpha.\,\lambda s.\,\lambda z.\, c_1\,\alpha\,s\,(c_2\,\alpha\,s\,z) \\
    &\to_\beta^* \Lambda\alpha.\,\lambda s.\,\lambda z.\, c_1\,\alpha\,s\,(s(s(z))) \\
    &\to_\beta^* \Lambda\alpha.\,\lambda s.\,\lambda z.\, s(s(s(z))) \;\equiv\; c_3.
\end{aligned}
$$

  可见 Church 编码把自然数 $n$ 直接等同为 $n$-次迭代泛函，其归约精确实现加法。

### 14.3

假设类型 `Bad` 配有构造子 $\mathrm{mk} : (\mathrm{Bad}\to\mathrm{Empty})\to\mathrm{Bad}$ 及对应模式匹配/消去子 $\mathrm{case}_{\mathrm{Bad}}$（将 `Bad.mk g` 映射至 $h\,g$）。定义：

$$
\mathrm{loop} \;\coloneqq\; \lambda b:\mathrm{Bad}.\; \text{match } b \text{ with } \mathrm{mk}(g) \mapsto g\,(\mathrm{mk}\,g) \;:\; \mathrm{Bad}\to\mathrm{Empty}.
$$

  检验类型：`g` 的类型为 $\mathrm{Bad}\to\mathrm{Empty}$，故 `mk g : Bad`，应用 `g (mk g)` 恰好具有类型 `Empty`（且定义体不含对 `loop` 的任何显式递归引用）。接下来构造闭合项：

$$
\mathrm{boom} \;\coloneqq\; \mathrm{loop}\,(\mathrm{mk}\,\mathrm{loop}) \;:\; \mathrm{Empty}.
$$

  系统因此得到空类型 `Empty` 的闭合居民，逻辑完全破坏。追踪其 $\beta\iota$-归约：

$$
\begin{aligned}
\mathrm{boom} &\;=\; \mathrm{loop}\,(\mathrm{mk}\,\mathrm{loop}) \\
    &\;\to_\beta\; \text{match } (\mathrm{mk}\,\mathrm{loop}) \text{ with } \mathrm{mk}(g)\mapsto g\,(\mathrm{mk}\,g) \\
    &\;\to_\iota\; \mathrm{loop}\,(\mathrm{mk}\,\mathrm{loop}) \;=\; \mathrm{boom},
\end{aligned}
$$

  陷入无穷自归约循环（无正规形式），直接破坏强正规化与逻辑相容性。

### 14.4

给定 $h : \Pi_{x:A}\Sigma_{y:B(x)} R(x,y)$，直接利用投影 $\mathrm{fst}$ 与 $\mathrm{snd}$ 构造证明项：

$$
\mathrm{ac}_{\mathrm{TT}} \;\coloneqq\; \lambda h.\;\Bigl(\lambda x.\,\mathrm{fst}(h\,x),\;\; \lambda x.\,\mathrm{snd}(h\,x)\Bigr).
$$

  逐项验证类型：对任意 $x:A$，有 $h\,x : \Sigma_{y:B(x)} R(x,y)$，故 $\mathrm{fst}(h\,x) : B(x)$，于是 $f \coloneqq \lambda x.\,\mathrm{fst}(h\,x) : \Pi_{x:A} B(x)$；进而 $\mathrm{snd}(h\,x) : R(x, \mathrm{fst}(h\,x)) \equiv R(x, f(x))$（由 $\beta$-归约定义相等），故 $\lambda x.\,\mathrm{snd}(h\,x) : \Pi_{x:A} R(x, f(x))$。因此整个依值对具有目标类型 $\Sigma_{f:\Pi_{x:A} B(x)}\Pi_{x:A} R(x, f(x))$。

  **与经典选择公理的本质差异**：在 MLTT 中，$\Sigma$-类型是*携带见证信息*的构造性直和，函数 $h$ 已经作为算法确定性地给出每个 $x$ 对应的见证对 $(y, r)$，故 $\mathrm{ac}_{\mathrm{TT}}$ 仅是“拆开再重组”的纯重排操作。而经典数学中的存在量词 $\exists y\,R(x,y)$ 擦除了见证信息（在同伦类型论中对应命题截断 $\|\Sigma_{y:B(x)} R(x,y)\|_{-1}$）：形如 $\Pi_{x:A}\|\Sigma_{y:B(x)} R(x,y)\|_{-1} \to \|\Sigma_{f:\Pi_x B(x)}\Pi_x R(x,f(x))\|_{-1}$ 的原则无法由投影导出（因不能从命题截断消去至一般类型 $B(x)$），才是真正的非构造选择公理。

### 14.5

**(1) 群胚模型构造**：令所有封闭类型为小群胚（对象集与可逆态射集构成的小范畴）；上下文 $\Gamma$ 为小群胚；依赖类型 $\Gamma\vdash A$ 解释为（协变）函子 $[\![ A]\!]:[\![\Gamma]\!]\to\mathbf{Grpd}$（忽略尺寸严格化，在固定 Grothendieck 宇宙内操作）。

- *上下文扩展* $\Gamma.A$：取 Grothendieck 构造（元素为对 $(\gamma, a)$，$a\in[\![ A]\!](\gamma)$；态射 $(\gamma,a)\to(\gamma',a')$ 为对 $(\theta:\gamma\to\gamma',\, \alpha:A(\theta)(a)\to a')$）。
- *项* $\Gamma\vdash t:A$：解释为投射 $\Gamma.A\to\Gamma$ 的截面函子（把 $\gamma\mapsto(\gamma, t(\gamma))$，对 $\theta:\gamma\to\gamma'$ 给出态射 $t(\theta):A(\theta)(t(\gamma))\to t(\gamma')$）。
- *$\Pi$-类型* $\Pi_{x:A} B(x)$：在每个 $\gamma\in[\![\Gamma]\!]$ 上取依赖截面群胚（对象为满足 $x\mapsto b(x)\in B(\gamma,x)$ 且对 $\alpha:x\to x'$ 相容的函子，态射为自然变换）；*$\Sigma$-类型* 逐点取 Grothendieck 构造（对象为对 $(a,b)$）。
- *恒等类型* $\mathrm{Id}_A(a,b)$：在 $\gamma$ 上解释为**离散群胚**，其对象集为态射集 $\operatorname{Hom}_{A(\gamma)}(a(\gamma), b(\gamma))$，无非恒等 $2$-态射；$\mathrm{refl}_a(\gamma) \coloneqq \mathrm{id}_{a(\gamma)}$。
- *$J$-消去子*：给定动机函子 $C$（作用在 $\Gamma.A.A.\mathrm{Id}_A$ 上）与基例 $d(\gamma, x)\in C(\gamma, x, x, \mathrm{id}_x)$，对任意 $p:x\to y$（在 $A(\gamma)$ 中），注意 $(\mathrm{id}_\gamma, \mathrm{id}_x, p)$ 是从 $(\gamma, x, x, \mathrm{id}_x)$ 到 $(\gamma, x, y, p)$ 的合法态射（因为 $p\circ \mathrm{id}_x = p = p\circ\mathrm{id}_x$）。定义 $J(C,d,\gamma,x,y,p) \coloneqq C(\mathrm{id}_\gamma, \mathrm{id}_x, p)(d(\gamma,x))$。当 $p=\mathrm{id}_x$ 时，该态射恰为恒等态射，由函子保恒等立得 $J(C,d,\gamma,x,x,\mathrm{id}_x) = d(\gamma,x)$，精确满足 $\beta$-计算规则。

  **(2) UIP 与 K-公理的反例**：取封闭类型 $G\coloneqq B({\mathbb{Z}}/2{\mathbb{Z}})$——它是一个仅含单个对象 $\star$、态射群为 $\operatorname{Hom}_G(\star,\star) = \{\mathrm{id}_\star, \tau\}$（满足 $\tau\circ\tau = \mathrm{id}_\star$, $\tau\neq\mathrm{id}_\star$）的小群胚。考察类型 $\mathrm{Id}_G(\star,\star)$ 的解释，它是集合 $\{\mathrm{id}_\star, \tau\}$ 上的离散群胚；进而二次恒等类型 $\mathrm{Id}_{\mathrm{Id}_G(\star,\star)}(\tau, \mathrm{id}_\star)$ 的解释是离散群胚中的态射集 $\operatorname{Hom}_{\mathrm{disc}}(\tau, \mathrm{id}_\star) = \emptyset$（因为 $\tau\neq\mathrm{id}_\star$）。
  若 K-公理（或 UIP）在 MLTT 中可证，则群胚模型必验证 $\forall p:\mathrm{Id}_G(\star,\star),\,\mathrm{Id}(p,\mathrm{refl}_\star)$ 非空，于是代入 $p=\tau$ 得出 $\emptyset$ 中有元素，矛盾。故 K-公理与 UIP 均独立于内涵 MLTT。

### 14.6

下面 Python 脚本在包含 `Nat`, `Id`, `refl`, `natRec`, `J` 的扩展迷你检查器上构造并验证了以下三条定理的完整良类型证明项（每一步均由 `check` 通过 NbE 判断相等严格校验）：

- `add_zero_r : forall n, Id Nat (add n 0) n`
- `add_succ_r : forall n m, Id Nat (add n (S m)) (S (add n m))`
- `add_comm : forall n m, Id Nat (add n m) (add m n)`

```python
# Complete type-checking of add-zero-r, add-succ-r, and add-comm in mini NbE DTT
class Term: pass
class Univ(Term):
    def __init__(self, l): self.l = l
class Var(Term):
    def __init__(self, x): self.x = x
class Pi(Term):
    def __init__(self, x, dom, cod): self.x, self.dom, self.cod = x, dom, cod
class Lam(Term):
    def __init__(self, x, body): self.x, self.body = x, body
class App(Term):
    def __init__(self, f, a): self.f, self.a = f, a
class NatTy(Term): pass
class Zero(Term): pass
class Succ(Term):
    def __init__(self, n): self.n = n
class NatRec(Term):
    def __init__(self, m, z, s, n): self.m, self.z, self.s, self.n = m, z, s, n
class IdTy(Term):
    def __init__(self, A, a, b): self.A, self.a, self.b = A, a, b
class Refl(Term):
    def __init__(self, a): self.a = a
class JExpr(Term):
    def __init__(self, m, d, a, b, p): self.m, self.d, self.a, self.b, self.p = m, d, a, b, p

class VUniv:
    def __init__(self, l): self.l = l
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
    def __init__(self, head, spine=()): self.head, self.spine = head, spine

class Clo:
    def __init__(self, env, x, body): self.env, self.x, self.body = env, x, body
    def apply(self, v):
        e = dict(self.env); e[self.x] = v
        return ev(e, self.body)

class VClo:
    def __init__(self, fn): self.fn = fn
    def apply(self, v): return self.fn(v)

def vapp(f, a):
    if isinstance(f, VLam): return f.clo.apply(a)
    if isinstance(f, VNeu): return VNeu(f.head, f.spine + (("app", a),))
    raise TypeError(f)

def vnr(m, z, s, n):
    if isinstance(n, VZero): return z
    if isinstance(n, VSucc): return vapp(vapp(s, n.n), vnr(m, z, s, n.n))
    if isinstance(n, VNeu): return VNeu(n.head, n.spine + (("nr", m, z, s),))
    raise TypeError(n)

def vJ(m, d, a, b, p):
    if isinstance(p, VRefl): return vapp(d, a)
    if isinstance(p, VNeu): return VNeu(p.head, p.spine + (("J", m, d, a, b, p),))
    raise TypeError(p)

def ev(env, t):
    if isinstance(t, Univ): return VUniv(t.l)
    if isinstance(t, Var): return env[t.x]
    if isinstance(t, NatTy): return VNat()
    if isinstance(t, Zero): return VZero()
    if isinstance(t, Succ): return VSucc(ev(env, t.n))
    if isinstance(t, Pi): return VPi(t.x, ev(env, t.dom), Clo(env, t.x, t.cod))
    if isinstance(t, Lam): return VLam(t.x, Clo(env, t.x, t.body))
    if isinstance(t, App): return vapp(ev(env, t.f), ev(env, t.a))
    if isinstance(t, NatRec): return vnr(ev(env, t.m), ev(env, t.z), ev(env, t.s), ev(env, t.n))
    if isinstance(t, IdTy): return VId(ev(env, t.A), ev(env, t.a), ev(env, t.b))
    if isinstance(t, Refl): return VRefl(ev(env, t.a))
    if isinstance(t, JExpr):
        return vJ(ev(env, t.m), ev(env, t.d), ev(env, t.a), ev(env, t.b), ev(env, t.p))
    raise TypeError(t)

def qt(lvl, v):
    if isinstance(v, VUniv): return ("U", v.l)
    if isinstance(v, VNat): return ("Nat",)
    if isinstance(v, VZero): return ("0",)
    if isinstance(v, VSucc): return ("S", qt(lvl, v.n))
    if isinstance(v, VPi):
        fr = VNeu(lvl)
        return ("Pi", qt(lvl, v.dom), qt(lvl + 1, v.clo.apply(fr)))
    if isinstance(v, VLam):
        fr = VNeu(lvl)
        return ("Lam", qt(lvl + 1, v.clo.apply(fr)))
    if isinstance(v, VId): return ("Id", qt(lvl, v.A), qt(lvl, v.a), qt(lvl, v.b))
    if isinstance(v, VRefl): return ("refl", qt(lvl, v.a))
    if isinstance(v, VNeu):
        out = ("v", v.head)
        for sp in v.spine:
            if sp[0] == "app": out = ("app", out, qt(lvl, sp[1]))
            elif sp[0] == "nr": out = ("nr", qt(lvl, sp[1]), qt(lvl, sp[2]), qt(lvl, sp[3]), out)
            elif sp[0] == "J": out = ("J", qt(lvl, sp[1]), qt(lvl, sp[2]), qt(lvl, sp[3]), qt(lvl, sp[4]), out)
        return out
    raise TypeError(v)

def conv(lvl, v1, v2): return qt(lvl, v1) == qt(lvl, v2)

def infer(ctx, env, lvl, t):
    if isinstance(t, Univ): return VUniv(t.l + 1)
    if isinstance(t, Var): return ctx[t.x]
    if isinstance(t, NatTy): return VUniv(0)
    if isinstance(t, Zero): return VNat()
    if isinstance(t, Succ): check(ctx, env, lvl, t.n, VNat()); return VNat()
    if isinstance(t, Pi):
        u1 = infer(ctx, env, lvl, t.dom); assert isinstance(u1, VUniv)
        dv = ev(env, t.dom)
        c2 = dict(ctx); c2[t.x] = dv
        e2 = dict(env); e2[t.x] = VNeu(lvl)
        u2 = infer(c2, e2, lvl + 1, t.cod); assert isinstance(u2, VUniv)
        return VUniv(max(u1.l, u2.l))
    if isinstance(t, App):
        ft = infer(ctx, env, lvl, t.f); assert isinstance(ft, VPi)
        check(ctx, env, lvl, t.a, ft.dom)
        return ft.clo.apply(ev(env, t.a))
    if isinstance(t, IdTy):
        u = infer(ctx, env, lvl, t.A); assert isinstance(u, VUniv)
        Av = ev(env, t.A)
        check(ctx, env, lvl, t.a, Av); check(ctx, env, lvl, t.b, Av)
        return u
    if isinstance(t, Refl):
        Av = infer(ctx, env, lvl, t.a); av = ev(env, t.a)
        return VId(Av, av, av)
    if isinstance(t, NatRec):
        check(ctx, env, lvl, t.m, VPi("_", VNat(), VClo(lambda _: VUniv(0))))
        mv = ev(env, t.m)
        check(ctx, env, lvl, t.z, vapp(mv, VZero()))
        st = VPi("k", VNat(), VClo(lambda kv: VPi("_", vapp(mv, kv), VClo(lambda _: vapp(mv, VSucc(kv))))))
        check(ctx, env, lvl, t.s, st)
        check(ctx, env, lvl, t.n, VNat())
        return vapp(mv, ev(env, t.n))
    if isinstance(t, JExpr):
        Av = infer(ctx, env, lvl, t.a)
        check(ctx, env, lvl, t.b, Av)
        av, bv = ev(env, t.a), ev(env, t.b)
        check(ctx, env, lvl, t.p, VId(Av, av, bv))
        m_ty = VPi("x", Av, VClo(lambda xv:
               VPi("y", Av, VClo(lambda yv:
               VPi("p", VId(Av, xv, yv), VClo(lambda _: VUniv(0)))))))
        check(ctx, env, lvl, t.m, m_ty)
        mv = ev(env, t.m)
        d_ty = VPi("x", Av, VClo(lambda xv: vapp(vapp(vapp(mv, xv), xv), VRefl(xv))))
        check(ctx, env, lvl, t.d, d_ty)
        return vapp(vapp(vapp(mv, av), bv), ev(env, t.p))
    raise TypeError(t)

def check(ctx, env, lvl, t, exp):
    if isinstance(t, Lam) and isinstance(exp, VPi):
        c2 = dict(ctx); c2[t.x] = exp.dom
        e2 = dict(env); e2[t.x] = VNeu(lvl)
        check(c2, e2, lvl + 1, t.body, exp.clo.apply(VNeu(lvl)))
        return
    if isinstance(t, Refl) and isinstance(exp, VId):
        check(ctx, env, lvl, t.a, exp.A)
        av = ev(env, t.a)
        assert conv(lvl, av, exp.a) and conv(lvl, av, exp.b)
        return
    got = infer(ctx, env, lvl, t)
    assert conv(lvl, got, exp), f"Mismatch: {qt(lvl, got)} != {qt(lvl, exp)}"

# Helpers: ap-S, symm, trans on Nat
def ap_S(a, b, p):
    return JExpr(Lam("x", Lam("y", Lam("q", IdTy(NatTy(), Succ(Var("x")), Succ(Var("y")))))),
                 Lam("x", Refl(Succ(Var("x")))), a, b, p)

def trans_nat(a, b, c, p, q):
    m = Lam("x", Lam("y", Lam("r", Pi("z", NatTy(), Pi("s", IdTy(NatTy(), Var("y"), Var("z")), IdTy(NatTy(), Var("x"), Var("z")))))))
    d = Lam("x", Lam("z", Lam("s", Var("s"))))
    return App(App(JExpr(m, d, a, b, p), c), q)

def symm_nat(a, b, p):
    m = Lam("x", Lam("y", Lam("r", IdTy(NatTy(), Var("y"), Var("x")))))
    return JExpr(m, Lam("x", Refl(Var("x"))), a, b, p)

# Build environment with verified add
add_tm = Lam("n", Lam("m", NatRec(Lam("_", NatTy()), Var("m"), Lam("k", Lam("ih", Succ(Var("ih")))), Var("n"))))
add_ty = VPi("n", VNat(), VClo(lambda _: VPi("m", VNat(), VClo(lambda _: VNat()))))
check({}, {}, 0, add_tm, add_ty)
def ADD(a, b): return App(App(Var("add"), a), b)
ctx0 = {"add": add_ty}
env0 = {"add": ev({}, add_tm)}

# 1. add-zero-r : forall n, add n 0 = n
azr_ty = VPi("n", VNat(), VClo(lambda nv: VId(VNat(), vapp(vapp(env0["add"], nv), VZero()), nv)))
azr_tm = Lam("n", NatRec(
    Lam("k", IdTy(NatTy(), ADD(Var("k"), Zero()), Var("k"))),
    Refl(Zero()),
    Lam("k", Lam("ih", ap_S(ADD(Var("k"), Zero()), Var("k"), Var("ih")))),
    Var("n")))
check(ctx0, env0, 0, azr_tm, azr_ty)
print("Verified add_zero_r")

# 2. add-succ-r : forall n m, add n (S m) = S (add n m)
asr_ty = VPi("n", VNat(), VClo(lambda nv: VPi("m", VNat(), VClo(lambda mv:
    VId(VNat(), vapp(vapp(env0["add"], nv), VSucc(mv)), VSucc(vapp(vapp(env0["add"], nv), mv)))))))
asr_tm = Lam("n", Lam("m", NatRec(
    Lam("k", IdTy(NatTy(), ADD(Var("k"), Succ(Var("m"))), Succ(ADD(Var("k"), Var("m"))))),
    Refl(Succ(Var("m"))),
    Lam("k", Lam("ih", ap_S(ADD(Var("k"), Succ(Var("m"))), Succ(ADD(Var("k"), Var("m"))), Var("ih")))),
    Var("n"))))
check(ctx0, env0, 0, asr_tm, asr_ty)
print("Verified add_succ_r")

# 3. add-comm : forall n m, add n m = add m n
ctx1 = dict(ctx0); ctx1["azr"] = azr_ty; ctx1["asr"] = asr_ty
env1 = dict(env0); env1["azr"] = ev(env0, azr_tm); env1["asr"] = ev(env0, asr_tm)
ac_ty = VPi("n", VNat(), VClo(lambda nv: VPi("m", VNat(), VClo(lambda mv:
    VId(VNat(), vapp(vapp(env0["add"], nv), mv), vapp(vapp(env0["add"], mv), nv))))))
# Induction on n: base add 0 m = m = add m 0 via symm(azr m);
# step: add (S k) m = S (add k m) = S (add m k) = add m (S k)
ac_step = Lam("k", Lam("ih",
    trans_nat(
        Succ(ADD(Var("k"), Var("m"))),
        Succ(ADD(Var("m"), Var("k"))),
        ADD(Var("m"), Succ(Var("k"))),
        ap_S(ADD(Var("k"), Var("m")), ADD(Var("m"), Var("k")), Var("ih")),
        symm_nat(ADD(Var("m"), Succ(Var("k"))), Succ(ADD(Var("m"), Var("k"))),
                 App(App(Var("asr"), Var("m")), Var("k"))))))
ac_tm = Lam("n", Lam("m", NatRec(
    Lam("k", IdTy(NatTy(), ADD(Var("k"), Var("m")), ADD(Var("m"), Var("k")))),
    symm_nat(ADD(Var("m"), Zero()), Var("m"), App(Var("azr"), Var("m"))),
    ac_step,
    Var("n"))))
check(ctx1, env1, 0, ac_tm, ac_ty)
print("Verified add_comm: forall n m, Id Nat (add n m) (add m n)!")
```

  运行结果显示，上述全部三条定理（`add_zero_r`、`add_succ_r`、`add_comm`）的显式证明项均一次性通过双向类型检查器与 NbE 判断相等校验，完整演示了依值证明助理内核的工作闭环。

## 第 15 章\quad同伦类型论（HoTT）、单值公理与高阶归纳类型

### 15.1

**(a) $\mathrm{isContr}(A)\implies\mathrm{isProp}(A)$**：设 $h=(a, c):\mathrm{isContr}(A)$，其中 $c:\Pi_{x:A}(a=x)$。对任意 $x,y:A$，构造路径 $(c\,x)^{-1}\cdot(c\,y) : x=y$。

  **(b) $\mathrm{isProp}(A)\implies\mathrm{isSet}(A)$**：设 $h:\Pi_{x,y:A}(x=y)$。为避免路径拼接依赖终点，定义辅助函数 $g(x,y) \coloneqq (h(x,x))^{-1}\cdot h(x,y) : x=y$。对任意 $x,y:A$ 与任意路径 $p:x=y$，我们对 $p$ 作路径归纳（$J$-消去子）证 $p = g(x,y)$：当 $p\equiv\mathrm{refl}_x$ 时，目标化为 $\mathrm{refl}_x = (h(x,x))^{-1}\cdot h(x,x)$，恰由路径左逆律给出。
  因此对任意两条路径 $p,q:x=y$，均同时满足 $p = g(x,y)$ 与 $q = g(x,y)$，由对称与传递立得 $p = q$（未使用 UIP/K 公理）。

### 15.2

记自由环路空间 $\mathcal{L}(X)\coloneqq\Sigma_{x:X}(x=_X x)$。定义往返映射：

- $\Phi:(S^1\to X)\to\mathcal{L}(X)$，令 $\Phi(f)\coloneqq\bigl(f(\mathrm{base}),\; \mathrm{ap}_f(\mathrm{loop})\bigr)$；
- $\Psi:\mathcal{L}(X)\to(S^1\to X)$，由 $S^1$ 非依赖递归原理将 $(x,\ell)$ 映射为满足 $\Psi(x,\ell)(\mathrm{base})\equiv x$ 与 $\mathrm{ap}_{\Psi(x,\ell)}(\mathrm{loop})=\ell$ 的函数 $f_{x,\ell}$。

  验证互为准逆（由第 15 章等价刻画，准逆即导出等价）：

1. $\Phi(\Psi(x,\ell)) = (f_{x,\ell}(\mathrm{base}), \mathrm{ap}_{f_{x,\ell}}(\mathrm{loop})) = (x,\ell)$，直接由 $S^1$-递归计算规则给出。
2. 对任意 $f:S^1\to X$，要证 $\Psi(\Phi(f)) = f$，由函数外延性只需对所有 $z:S^1$ 证 $f'(z) = f(z)$（其中 $f'\coloneqq\Psi(f(\mathrm{base}), \mathrm{ap}_f(\mathrm{loop}))$）。施 $S^1$-归纳：在 $\mathrm{base}$ 处有 $f'(\mathrm{base})\equiv f(\mathrm{base})$，取 $\mathrm{refl}_{f(\mathrm{base})}$；沿 $\mathrm{loop}$ 需证 $\mathrm{transport}^{z\mapsto f'(z)=f(z)}(\mathrm{loop}, \mathrm{refl}) = \mathrm{refl}$，其等价条件为 $\mathrm{ap}_{f'}(\mathrm{loop}) = \mathrm{ap}_f(\mathrm{loop})$，而按 $f'$ 定义此等式恰成立。

  故 $(S^1\to X)\simeq\Sigma_{x:X}(x=_X x)$。

### 15.3

由单值公理 $\mathrm{UA}$，有等价 $(\mathrm{Bool}=_{\mathcal{U}}\mathrm{Bool})\simeq(\mathrm{Bool}\simeq\mathrm{Bool})$。先分类所有等价 $e=(f,\text{isEq}):\mathrm{Bool}\simeq\mathrm{Bool}$：对 $f(\mathrm{true})$ 与 $f(\mathrm{false})$ 作 $\mathrm{Bool}$ 穷举分析（共 $4$ 种可能）：

- 若 $f(\mathrm{true})=f(\mathrm{false})=\mathrm{true}$：因 $f$ 是等价（单射），推出 $\mathrm{true}=\mathrm{false}$，导出空类型 $\bot$；
- 若 $f(\mathrm{true})=f(\mathrm{false})=\mathrm{false}$：同理导出 $\bot$；
- 若 $f(\mathrm{true})=\mathrm{true}, f(\mathrm{false})=\mathrm{false}$：由函数外延性及 $\mathrm{isProp}(\mathrm{isEquiv}(f))$ 得 $e = \mathrm{idEquiv}$；
- 若 $f(\mathrm{true})=\mathrm{false}, f(\mathrm{false})=\mathrm{true}$：同理得 $e = \mathrm{notEquiv}$。

  于是 $\mathrm{Bool}=_{\mathcal{U}}\mathrm{Bool}$ 中的任意元素皆等于 $\mathrm{refl}_{\mathrm{Bool}} = \mathrm{ua}(\mathrm{idEquiv})$ 或 $\mathrm{ua}(\mathrm{notEquiv})$。二者严格不等：反设 $\mathrm{refl}_{\mathrm{Bool}} = \mathrm{ua}(\mathrm{notEquiv})$，将 $\mathrm{transport}^{\mathrm{id}}(-, \mathrm{true})$ 作用两端，左端得 $\mathrm{true}$，右端由 $\mathrm{UA}$ 计算规则得 $\mathrm{not}(\mathrm{true})\equiv\mathrm{false}$，推出 $\mathrm{true}=\mathrm{false}$，矛盾。

  若 $\mathcal{U}$ 是 $0$-类型（集合），则按定义对任意两路径 $p,q:\mathrm{Bool}=\mathrm{Bool}$ 皆应有 $p=q$，与 $\mathrm{refl}_{\mathrm{Bool}}\neq\mathrm{ua}(\mathrm{notEquiv})$ 直接矛盾。因此 $\neg\mathrm{isSet}(\mathcal{U})$。

### 15.4

回忆 $\mathrm{Code}:S^1\to\mathcal{U}$ 满足 $\mathrm{Code}(\mathrm{base})\equiv{\mathbb{Z}}$ 与 $\mathrm{ap}_{\mathrm{Code}}(\mathrm{loop})=\mathrm{ua}(\mathrm{succEquiv})$，其中 $\mathrm{succEquiv}(n)=n+1$。因此由 $\mathrm{UA}$ 计算规则有：

$$
\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}, n) = n+1,\qquad
    \mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^{-1}, n) = n-1.
$$

  先定义 $\mathrm{loop}^n : \mathrm{base}=_{S^1}\mathrm{base}$（$n\in{\mathbb{Z}}$）：$\mathrm{loop}^0\equiv\mathrm{refl}_{\mathrm{base}}$，$\mathrm{loop}^{k+1}\equiv\mathrm{loop}^k\cdot\mathrm{loop}$，$\mathrm{loop}^{-(k+1)}\equiv\mathrm{loop}^{-k}\cdot\mathrm{loop}^{-1}$。按整数情形归纳易验 $\mathrm{loop}^n\cdot\mathrm{loop}=\mathrm{loop}^{n+1}$ 与 $\mathrm{loop}^{n-1}\cdot\mathrm{loop}=\mathrm{loop}^n$（对所有 $n\in{\mathbb{Z}}$）。


1. **$\mathrm{decode}$ 的相干性**：需沿 $\mathrm{loop}$ 验证依赖路径等式

$$
\mathrm{transport}^{x\mapsto \mathrm{Code}(x)\to(\mathrm{base}=x)}\bigl(\mathrm{loop},\; \mathrm{loop}^{(-)}\bigr) \;=\; \mathrm{loop}^{(-)}.
$$

    按函数类型输运公式，左端在 $n\in{\mathbb{Z}}$ 处等于 $\mathrm{transport}^{\mathrm{base}=-}\bigl(\mathrm{loop},\; \mathrm{loop}^{\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^{-1}, n)}\bigr) = \mathrm{loop}^{n-1}\cdot\mathrm{loop}$。此恰等于 $\mathrm{loop}^n$，再由函数外延性完成相干性检验。
2. **左逆 $\mathrm{decode}(x,\mathrm{encode}(x,p)) = p$**：对路径 $p:\mathrm{base}=x$ 作 $J$-路径归纳。当 $x\equiv\mathrm{base}$ 且 $p\equiv\mathrm{refl}_{\mathrm{base}}$ 时：

$$
\mathrm{decode}\bigl(\mathrm{base},\; \mathrm{transport}^{\mathrm{Code}}(\mathrm{refl}_{\mathrm{base}}, 0)\bigr)
      \;\equiv\; \mathrm{decode}(\mathrm{base}, 0) \;\equiv\; \mathrm{loop}^0 \;\equiv\; \mathrm{refl}_{\mathrm{base}}.
$$
3. **右逆 $\mathrm{encode}(\mathrm{base},\mathrm{decode}(\mathrm{base},n)) = n$**：即证 $\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^n, 0) = n$。对 $n\in{\mathbb{Z}}$ 分正负归纳：

- $n=0$：$\mathrm{transport}^{\mathrm{Code}}(\mathrm{refl}, 0)\equiv 0$；
- $n=k+1$（$k\ge 0$）：$\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^k\cdot\mathrm{loop}, 0) = \mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}, \mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^k, 0)) = \mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}, k) = k+1$；
- $n=-(k+1)$（$k\ge 0$）：同理利用 $\mathrm{transport}^{\mathrm{Code}}(\mathrm{loop}^{-1}, m)=m-1$ 归纳得 $-k-1$。

  综上 $(\mathrm{base}=_{S^1}\mathrm{base}) \simeq {\mathbb{Z}}$，因 ${\mathbb{Z}}$ 是 $0$-集合，故 $\pi_1(S^1,\mathrm{base})\simeq{\mathbb{Z}}$。

### 15.5

**引理（弱常数函数法）**：若对每个 $x,y:A$ 均存在映射 $f_{x,y}:(x=y)\to(x=y)$ 满足*弱常数性* $\forall p,q:x=y,\; f_{x,y}(p)=f_{x,y}(q)$，则 $\mathrm{isSet}(A)$。
  *引理证明*：固定 $x:A$，构造辅助函数 $g(x,y,p)\coloneqq (f_{x,x}(\mathrm{refl}_x))^{-1}\cdot f_{x,y}(p) : x=y$。对任意路径 $p:x=y$ 施 $J$-路径归纳：当 $p\equiv\mathrm{refl}_x$ 时，目标化为 $\mathrm{refl}_x = (f_{x,x}(\mathrm{refl}_x))^{-1}\cdot f_{x,x}(\mathrm{refl}_x)$，由路径左逆律成立。于是对任意 $p,q:x=y$：

$$
p \;=\; (f_{x,x}(\mathrm{refl}_x))^{-1}\cdot f_{x,y}(p)
      \;=\; (f_{x,x}(\mathrm{refl}_x))^{-1}\cdot f_{x,y}(q)
      \;=\; q
$$

  （中间等号正用了弱常数性 $f_{x,y}(p)=f_{x,y}(q)$）。

  **主定理证明**：设 $d:\Pi_{x,y:A}\bigl((x=y)+\neg(x=y)\bigr)$ 为可判定相等证据。对任意 $x,y:A$，按 $d(x,y)$ 定义 $f_{x,y}:(x=y)\to(x=y)$：

$$
f_{x,y}(p) \;\coloneqq\; \begin{cases}
      p_0, & \text{若 } d(x,y) = \mathrm{inl}(p_0), \\
      \mathrm{absurd}(h(p)), & \text{若 } d(x,y) = \mathrm{inr}(h).
    \end{cases}
$$

  验证弱常数性：固定 $x,y$ 并对 $d(x,y)$ 分两种情形讨论：

- 若 $d(x,y)=\mathrm{inl}(p_0)$，则对一切 $p,q:x=y$ 均有 $f_{x,y}(p)\equiv p_0 \equiv f_{x,y}(q)$，取 $\mathrm{refl}_{p_0}$；
- 若 $d(x,y)=\mathrm{inr}(h)$（即 $h:(x=y)\to\bot$），给定任意 $p:x=y$ 立得 $h(p):\bot$，由爆炸原理得一切等式 $f_{x,y}(p)=f_{x,y}(q)$。

  调用上述引理即证 $\mathrm{isSet}(A)$（全过程未用任何 K-公理/UIP，纯属内涵 MLTT 定理）。

### 15.6

下面给出基于 `Type u` 证明相关路径类型 `Path`（完全不使用 `Eq`、`Subsingleton.elim` 或 UIP）的 Lean 4 `eckmann_hilton` 与 `prop_is_set` 完整证明（已通过 `leanprover/lean4:v4.37.0-rc2` 编译核验，零公理依赖），并附 Cubical Agda 风格 $S^1$ 编码–解码对照代码。

```lean
-- Pure proof-relevant HoTT proof of Eckmann-Hilton + prop->set (no sorry, no UIP, no Eq)
namespace HoTTProofs

inductive Path {A : Type u} : A -> A -> Type u where
  | refl (a : A) : Path a a

def Path.symm {A : Type u} {a b : A} : Path a b -> Path b a
  | .refl _ => .refl _

def Path.trans {A : Type u} {a b c : A} : Path a b -> Path b c -> Path a c
  | .refl _, q => q

def Path.ap {A : Type u} {B : Type v} (f : A -> B) {a b : A} :
    Path a b -> Path (f a) (f b)
  | .refl _ => .refl _

def Path.inv_left {A : Type u} {a b : A} : (p : Path a b) -> Path (.refl b) (p.symm.trans p)
  | .refl _ => .refl _

def runit {A : Type u} {a b : A} : (r : Path a b) -> Path (Path.trans r (.refl b)) r
  | .refl _ => .refl _

def lunit {A : Type u} {a b : A} : (r : Path a b) -> Path (Path.trans (.refl a) r) r
  | .refl _ => .refl _

def nat_r {A : Type u} {a b : A} {r1 r2 : Path a b}
    (p : Path r1 r2) :
    Path (Path.trans (Path.symm (runit r1))
            (Path.trans (Path.ap (fun r => Path.trans r (.refl b)) p) (runit r2))) p := by
  cases p
  cases r1
  exact .refl _

def nat_l {A : Type u} {a b : A} {s1 s2 : Path a b}
    (q : Path s1 s2) :
    Path (Path.trans (Path.symm (lunit s1))
            (Path.trans (Path.ap (fun s => Path.trans (.refl a) s) q) (lunit s2))) q := by
  cases q
  cases s1
  exact .refl _

def interchange {A : Type u} {a b c : A} {r1 r2 : Path a b} {s1 s2 : Path b c}
    (p : Path r1 r2) (q : Path s1 s2) :
    Path (Path.trans (Path.ap (fun r => Path.trans r s1) p) (Path.ap (fun s => Path.trans r2 s) q))
         (Path.trans (Path.ap (fun s => Path.trans r1 s) q) (Path.ap (fun r => Path.trans r s2) p)) := by
  cases p
  cases q
  exact .refl _

def rewrite_comm {A : Type u} {a : A}
    {x1 x2 y1 y2 : Path (Path.refl a) (Path.refl a)}
    (hx : Path x1 x2) (hy : Path y1 y2)
    (h : Path (Path.trans x1 y1) (Path.trans y1 x1)) :
    Path (Path.trans x2 y2) (Path.trans y2 x2) := by
  cases hx
  cases hy
  exact h

def eckmann_hilton {A : Type u} {a : A}
    (alpha beta : Path (Path.refl a) (Path.refl a)) :
    Path (Path.trans alpha beta) (Path.trans beta alpha) :=
  let ha : Path (Path.ap (fun r => Path.trans r (.refl a)) alpha) alpha :=
    Path.trans (Path.symm (runit _)) (nat_r alpha)
  let hb : Path (Path.ap (fun s => Path.trans (.refl a) s) beta) beta :=
    Path.trans (Path.symm (runit _)) (nat_l beta)
  rewrite_comm ha hb (interchange alpha beta)

-- Also verify isProp -> isSet without UIP
def prop_is_set {A : Type u} (h : forall x y : A, Path x y)
    {x y : A} (p q : Path x y) : Path p q :=
  let rec aux {z w : A} (r : Path z w) :
      Path r (Path.trans (Path.symm (h z z)) (h z w)) := by
    cases r
    exact Path.inv_left (h _ _)
  Path.trans (aux p) (Path.symm (aux q))

#print axioms eckmann_hilton
#print axioms prop_is_set

end HoTTProofs
```

  对照 Cubical Agda 风格（此处作伪代码展示区间变元 `i : I` 与 `ua` 计算）：

```lean
-- Cubical Agda style sketch (not Lean syntax; conceptual comparison only)
-- data S1 where base : S1; loop : base == base
-- helix : S1 -> Type
-- helix base = Int
-- helix (loop i) = ua sucEquiv i
-- encode (x : S1) (p : base == x) = transp (fun i => helix (p i)) i0 (pos 0)
-- Under Cubical TT, encode base (loop . loop . loop) reduces strictly to (pos 3)
```

  说明：在 Lean 4 中显式定义 `Type u` 值的归纳路径类型 `Path` 后，`cases` 直接对端点与路径作归纳即可给出无 UIP、零公理的 Eckmann–Hilton 与 $\mathrm{isProp}\Rightarrow\mathrm{isSet}$ 证明；而在 Cubical 类型论中，区间变元 `i : I` 使 `transp` 沿 `ua` 直接完成计算归约，恢复了闭自然数项的规范性。

## 第 16 章\quadLean 4/Mathlib 元理论、策略引擎与 AI 核验

### 16.1

在 Lean 4 中，`decide` 要求可判定命题 `p` 具有 `Decidable p` 实例，并通过**内核自带的归约引擎**将布尔计算 `decide p` 逐 $\beta\delta\iota$-步化简为 `true`，最后构造证明项 `of_decide_eq_true rfl`；整个过程不引入任何额外公理，仅依赖约数千行内核代码。

  相比之下，`native_decide` 会把表达式 `decide p` 编译为原生 C/LLVM 机器码并直接执行，若运行结果返回 `true`，便以公理形式（旧版为 `Lean.ofReduceBool`，本书所用版本为每次调用生成的专用公理）强行断言 `decide p = true`。由此产生的信任链大幅扩张：不仅包含 Lean 编译器前端、代码生成器、优化器、C 编译器与运行时内存系统，甚至若用户先前声明了不安全的 `@[implemented_by]` 外部函数替换，便可直接在内核中证出 `False`（无需任何 `sorry`）。

  典型示例：对 `theorem eq_ok : (17 * 19 == 323) = true := by decide`，`#print axioms eq_ok` 输出空集（零公理）；若改用 `by native_decide`，则输出中会多出一条名为 `eq_ok._native.native_decide.ax_1_1` 的公理（旧版显示为 `Lean.ofReduceBool`）。

### 16.2

固定定义域类型 $\alpha$、依值余域族 $\beta:\alpha\to\mathrm{Sort}\,v$ 以及两个函数 $f,g:\Pi_{x:\alpha}\beta(x)$，假设逐点相等 $h:\forall x:\alpha,\; f(x)=g(x)$。在函数空间 $F\coloneqq\Pi_{x:\alpha}\beta(x)$ 上定义逐点相等关系：

$$
R(u, v) \;\coloneqq\; \forall x:\alpha,\; u(x) = v(x).
$$

  构造商类型 $Q\coloneqq\mathrm{Quot}\,R$。定义求值函数 $\mathrm{extApp} : Q \to (\Pi_{x:\alpha}\beta(x))$：

$$
\mathrm{extApp} \;\coloneqq\; \lambda q.\;\lambda x.\;\mathrm{Quot.lift}\,\bigl(\lambda u.\,u(x)\bigr)\,\bigl(\lambda u\,v\,e.\;e(x)\bigr)\,q.
$$

  检查两项要素：

1. 证明义务 $\lambda u\,v\,e.\,e(x)$ 类型为 $R(u,v)\to u(x)=v(x)$，直接成立，故 $\mathrm{extApp}$ 合法且满足计算等式 $\mathrm{extApp}(\mathrm{Quot.mk}\,R\,u) \equiv \lambda x.\,u(x) \equiv u$（由 $\eta$-等式）。
2. 由公理 `Quot.sound` 作用于 $h:R(f,g)$，立即得到 $\mathrm{Quot.mk}\,R\,f = \mathrm{Quot.mk}\,R\,g$。

  对两端施加 `congrArg extApp`，即得

$$
f \;\equiv\; \mathrm{extApp}(\mathrm{Quot.mk}\,R\,f) \;=\; \mathrm{extApp}(\mathrm{Quot.mk}\,R\,g) \;\equiv\; g.
$$

  全过程仅调用 `Quot.sound`（附 Lean 4 标准库核心定义 `Quot.mk`/`Quot.lift` 及 $\eta$-相等），未使用 `propext` 或 `Classical.choice`。

### 16.3

非直谓命题宇宙 `Prop` 之所以曾引发历史上的不相容担忧，是因为若允许从 `Prop` 向 `Type` 自由作大消去（例如在经典系统里把存在性证明中的见证元直接提取出来），便会与强选择或排中律冲突（如 Coq 早期 Berardi 悖论）。然而在 Lean 4 中，集合论模型清晰验证了 `Quot.sound`、`propext`、`Classical.choice` 与非直谓 `Prop` 完全相容：

- 将 `Prop`（即 `Sort 0`）解释为二元集合 $\Omega\coloneqq\{\emptyset, \{\emptyset\}\}$（分别代表假与真），每个命题 $P:\mathrm{Prop}$ 解释为真值 $[\![ P]\!]\in\Omega$；若 $P$ 为真（$[\![ P]\!]=\{\emptyset\}$），则其居民集合只有唯一元素 $\emptyset$（**证明无关性**天然满足）。
- 非直谓全称量化 $\forall x:A,\,P(x)$ 解释为真值：若对所有 $a\in[\![ A]\!]$ 均有 $[\![ P(a)]\!]=\{\emptyset\}$ 则为 $\{\emptyset\}$，否则为 $\emptyset$；因为不管 $A$ 居于多高的宇宙 $V_{\kappa_u}$，该真值永远仍落入二元集 $\Omega$ 内。
- **`propext`**：若 $P\leftrightarrow Q$，则在 $\Omega$ 中二者同为 $\emptyset$ 或同为 $\{\emptyset\}$，故相等。
- **`Quot.sound`**：商类型 $\mathrm{Quot}\,r$ 解释为集合 $[\![ A]\!]$ 按 $r$ 生成之等价关系的商集 $[\![ A]\!]/\sim$；因为 `Quot.lift` 只要求输出函数在等价类上常数，该商映射良定义，且 $r(a,b)\implies [a]=[b]$ 严格成立。
- **`Classical.choice`**：$\mathrm{Nonempty}\,A$ 解释为命题“$[\![ A]\!]\neq\emptyset$”；元理论 ZFC 的选择公理给出从非空集合族选取元素的函数 $\mathrm{ch}([\![ A]\!])\in[\![ A]\!]$；同时因析取与存在命题禁止向 `Type` 大消去，且 `Classical.choice` 只从 `Nonempty` 抽取某*未指定*元素而非解包任意构造性存在见证，模型绝不出现任何矛盾。

### 16.4

**案例 (a)：空集合/弱量化漂移**。AI 自动形式化“存在无穷多个素数”时，常见错误声明为：

- 错误版 1：`theorem inf_primes : forall n : Nat, exists p, p > n -> Nat.Prime p`（把合取 $\land$ 误写成蕴涵 $\to$。只需取 $p=0$，对所有 $n$ 均有 $0>n$ 为假，蕴涵空真，用 `omega` 即可直接导出假定理）。
- 错误版 2：`theorem foo (p : Nat) (h : p < 0) : ...`（前提自相矛盾，空真通过）。
- **修正版**：`theorem inf_primes : forall n : Nat, exists p, p > n /\ Nat.Prime p`（或用 Mathlib 集合无限性 `Set.Infinite {p : Nat | Nat.Prime p}`）。

  **案例 (b)：退化代数实例与类型类失配**。AI 自动形式化“每个有限整环均为域”或“非平凡环中 $1\neq 0$”时，常见错误声明：

- 错误版：`theorem unit_ne_zero (R : Type) [CommRing R] : (1 : R) != 0`——漏掉了 `[Nontrivial R]`（零环中 $1=0$，要么不可证，要么 AI 在误加 `h : (1 : R) != 0` 后写成同义反复）；另一类错误是在证明目标前私自构造一个单元素群 `Unit` 的具体实例充当“任意有限群”。
- **修正版**：显式约束非平凡性与类型类变量绑定：`theorem finite_domain_is_field (R : Type u) [CommRing R] [IsDomain R] [Finite R] : IsField R`（结论须写成命题 `IsField R`，而 `Field R` 是数据，不能作 `theorem` 的结论；确保 `R` 是全称泛化参数且含 `[IsDomain R]`，该实例内置 `exists_pair_ne` 即 $0\neq 1$），并在审计时人工核验全部隐式参数未被局部实例覆盖。

### 16.5

**(1) 证明有理 Farkas 引理（Fourier–Motzkin 消元法）**：记不等式组为 $\ell_i(\vec x) \coloneqq \vec a_i^\top \vec x - b_i \le 0$（$i=1,\dots,m$），且每个 $\ell_i$ 为 ${\mathbb{Q}}$-系数仿射函数。对变元数 $n$ 作归纳，证明：若 $\{\ell_i(\vec x)\le 0\}_{i=1}^m$ 在 ${\mathbb{Q}}^n$ 中无解，则存在非负有理系数 $y_1,\dots,y_m\in{\mathbb{Q}}_{\ge 0}$，使得恒等式

$$
\sum_{i=1}^m y_i \ell_i(\vec x) \;\equiv\; c \quad\text{（常函数，即 } A^\top\vec y = \vec 0\text{）且 } c = -\vec y^\top\vec b > 0,
$$

  从而 $\vec y^\top\vec b < 0$。

- *基础步 $n=0$*：所有 $\ell_i$ 均为常数 $-b_i$。因系统无解，必存在某个 $i_0$ 使 $-b_{i_0} > 0$（即 $b_{i_0}<0$）。取 $y_{i_0}=1$、其余 $y_i=0$，立得 $\sum_i y_i\ell_i = -b_{i_0} > 0$。
- *归纳步 $n-1\Rightarrow n$*（按末变元 $x_n$ 消元）：按 $x_n$ 系数符号将指标集 $\{1,\dots,m\}$ 划分为三类：$P=\{i : a_{in}>0\}$、$N=\{j : a_{jn}<0\}$、$Z=\{k : a_{kn}=0\}$。将正/负不等式归一化为 $x_n \le u_i(\vec x')$（$i\in P$，其中 $u_i=-\ell_i/a_{in}+x_n$，即 $\ell_i/a_{in} \le 0$）与 $x_n \ge l_j(\vec x')$（$j\in N$，即 $\ell_j/(-a_{jn})\le 0$）。构造消元后的 $(n-1)$-变元系统：保留所有 $k\in Z$ 的 $\ell_k(\vec x')\le 0$，以及对每对 $(i,j)\in P\times N$ 形成非负线性组合

$$
\widetilde{\ell}_{i,j}(\vec x') \;\coloneqq\; \frac{1}{a_{in}}\ell_i(\vec x) + \frac{1}{-a_{jn}}\ell_j(\vec x) \;\le\; 0
$$

    （其 $x_n$ 系数恰消去为 $0$）。显然新系统在 ${\mathbb{Q}}^{n-1}$ 上必然无解（否则任一解 $\vec x'$ 满足 $\max_{j\in N} l_j(\vec x') \le \min_{i\in P} u_i(\vec x')$，因 ${\mathbb{Q}}$ 稠密/有序必可选取 $x_n\in{\mathbb{Q}}$ 构成原系统之解，矛盾）。
    应用归纳假设于新系统，得非负有理乘子 $w_k\ge 0$（$k\in Z$）与 $w_{i,j}\ge 0$（$(i,j)\in P\times N$）使 $\sum_{k\in Z} w_k\ell_k + \sum_{i,j} w_{i,j}\widetilde{\ell}_{i,j} \equiv c > 0$。展开 $\widetilde{\ell}_{i,j}$ 即得原不等式的非负有理组合系数 $y_k=w_k,\; y_i=\sum_{j\in N} w_{i,j}/a_{in},\; y_j=\sum_{i\in P} w_{i,j}/(-a_{jn})\ge 0$，满足 $\sum_{i=1}^m y_i\ell_i(\vec x)\equiv c>0$。

  **(2) `linarith` 内核证明项重构**：当目标为反证一组假设 $h_1:\ell_1(\vec x)\le 0,\dots,h_m:\ell_m(\vec x)\le 0$（严格不等式 $<$ 同理）时，外部过程算出证书 $y_1,\dots,y_m\in{\mathbb{Q}}_{\ge 0}$（常通分转为正整数 $c_i\in{\mathbb{N}}_{>0}$），然后向 Lean 4 内核仅提交一段极短证明项：

1. 对每个 $c_i > 0$，由单调性引理证得 $c_i\cdot\ell_i(\vec x)\le 0$，累加得 $h_{\mathrm{sum}} : \sum_{i=1}^m c_i\ell_i(\vec x) \le 0$；
2. 由环正规化策略（`ring`-式等式证明）证得 $h_{\mathrm{id}} : \sum_{i=1}^m c_i\ell_i(\vec x) = C$（其中 $C>0$ 为具体有理常数）；
3. 改写得 $C \le 0$，最后由具体常数判定 `norm_num` 导出 `False`。

  可见寻找 $\vec y$ 的复杂运算完全被排除在 TCB 之外，内核只检验线性恒等式与正数非负性。

### 16.6

下面 Python 脚本实现多文件静态源码扫描与定理依赖有向图传递公理闭包审计器 `audit_lean_project`，精确定位间接引入 `sorryAx`、自定义 `axiom` 与 `native_decide` 的调用链。

```python
import re
from collections import deque

ALLOWED = {"propext", "Quot.sound", "Classical.choice"}
PATTERNS = {
    "sorry": r"\bsorry\b",
    "native_decide": r"\bnative_decide\b",
    "axiom_decl": r"^\s*axiom\s+(\w+)",
    "partial_def": r"^\s*partial\s+",
    "unsafe_def": r"^\s*unsafe\s+",
}

def find_chain(graph, start, targets):
    # BFS shortest dependency path from theorem `start` to any disallowed axiom in `targets`
    q = deque([(start, [start])])
    seen = {start}
    while q:
        node, path = q.popleft()
        if node in targets:
            return path
        for nxt in graph.get(node, []):
            if nxt not in seen:
                seen.add(nxt)
                q.append((nxt, path + [nxt]))
    return None

def audit_lean_project(files_dict, dep_graph, declared_axioms, targets):
    reports = []
    # 1. Static source scan
    for fname, src in files_dict.items():
        for lineno, line in enumerate(src.splitlines(), 1):
            code = line.split("--", 1)[0]
            for tag, pat in PATTERNS.items():
                if re.search(pat, code):
                    reports.append(f"[SRC] {fname}:{lineno}: detected {tag}")
    # 2. Transitive axiom closure check via BFS
    disallowed = set(declared_axioms) - ALLOWED
    for thm in targets:
        # Collect all reachable axioms
        bad_found = set()
        stack = [thm]
        visited = set()
        while stack:
            cur = stack.pop()
            if cur in visited: continue
            visited.add(cur)
            if cur in disallowed:
                bad_found.add(cur)
            for nxt in dep_graph.get(cur, []):
                stack.append(nxt)
        if bad_found:
            for ax in sorted(bad_found):
                chain = find_chain(dep_graph, thm, {ax})
                reports.append(f"[DEP] {thm}: illegal axiom {ax} via {' -> '.join(chain)}")
        else:
            reports.append(f"[OK]  {thm}: axiom closure within whitelist")
    return reports

files = {
    "Core.lean": "theorem lem_a : True := by trivial\n",
    "Helper.lean": "theorem lem_b : 1 + 1 = 2 := by sorry\n",
    "Main.lean": "theorem target_clean : True := lem_a\ntheorem target_dirty : 1 + 1 = 2 := lem_b\ntheorem target_nd : (3==3)=true := by native_decide\n",
}
dep_graph = {
    "target_clean": ["lem_a"],
    "lem_a": ["propext"],
    "target_dirty": ["lem_b"],
    "lem_b": ["sorryAx"],
    "target_nd": ["Lean.ofReduceBool"],
}
all_axioms = {"propext", "Quot.sound", "Classical.choice", "sorryAx", "Lean.ofReduceBool"}

for line in audit_lean_project(files, dep_graph, all_axioms, ["target_clean", "target_dirty", "target_nd"]):
    print(line)
```

  运行结果显示，脚本准确放行 `target_clean`，并对 `target_dirty` 输出 `target_dirty -> lem_b -> sorryAx` 完整违规调用链，对 `target_nd` 输出 `target_nd -> Lean.ofReduceBool` 报警。
