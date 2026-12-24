# 《超级数学》全十卷统一写作与排版协作规范（STYLE_GUIDE）

所有分卷与章节编写者必须严格遵守以下统一规范，以确保整套十卷本（ADR-0001 v2 架构）在 XeLaTeX 双栏编译（紧凑双栏版 **`7pt / \linespread{1.14}`**；单栏精读版 `zihao=5 / \linespread{1.24}`；目录统一为 `volumes/vol01-...` 至 `volumes/vol10-...`）、6 项质量门禁校验与 Markdown 转换后均零错误、体例高度一致。

---

## 0. 博取百家长：原典熔冶与正文纯粹性总纲

- **必须以本地原典库为骨，博取百家之长**：撰稿前必须先查阅对应分卷 `volumes/<vol>/sources_txt/INDEX.md` 与已提取的开放获取原典全文（`sources_txt/*.txt`），综合不同名著的各自所长——例如取 A 书最明快的公理骨架与结构证明、取 B 书最锐利的直觉与量纲标度洞察、取 C 书最经典的病理反例与精选习题，在同一套记号与连贯叙事下深度熔冶，而不是凭空泛写或照搬单一教材。
- **正文零元信息干扰（纯粹性铁律）**：尽管写作过程严格根植于原典，但**正文各章（含四大教学盒）与习题全解中严禁提及参考原典书名、作者文献归属或“据某讲义 / 原典溯源”等元表述**——正文只保留经熔冶后的原典精华内容与有价值的直觉、证明、反例与可运行代码，避免出戏和扰乱读者注意力（数学史上作为概念专名的定理人名如 Banach、Cantor、Arzelà–Ascoli 除外）。
- **溯源信息统一归口**：全部开放获取原典书单、作者定位与逐章“百家之长”溯源矩阵统一集中于每卷《前言》与《附录 B》，便于读者按需顺藤摸瓜（卷一～四源码文件名为 `app_c_reading_guide.tex`，因《习题全解》独立成册，编译后统编为附录 B；卷五～六已统一命名为 `app_b_reading_guide.tex`）。
- **平实学术语体与标点/术语统一规范**：
  - **语体与标点**：正文（含四大教学盒）与习题全解统一采用平实、客观、克制的学术中文，**严禁使用中文感叹号 `！`**（仅数学符号 `$n!$`、`$\exists!$` 与代码内逻辑非除外），禁用修辞化、网感或情绪化表述（如“皇冠、惊人、奇迹、震撼、绝妙、翻车、骗局、全线崩溃”等），亦不在正文中穿插人物名言、学术轶事或参考论文归属。正文引号统一使用中文弯引号 `“...”`（禁用英文 TeX 引号 ```` ``...'' ````）；行内小项编号统一使用半角 `(1) (2)`（禁用全角 `（1）`）。
  - **数学定义符与术语高亮**：数学公式中的定义等号统一使用 `\coloneqq` / `\eqqcolon`（代码块与 `\texorpdfstring` 纯文本书签除外）；首次定义术语附英文原名时，英文一律置于加粗或 `\term{...}` 之外的全角括号中，写作 `\textbf{中文术语}（English term）` 或 `\term{中文术语}（English term）`；跨卷引用统一写作 `卷X·第~Y 章`（禁用 `Ch.`/`Sec.`，附录阅读指南中引用英文原著章节除外），中文与 `定理~\ref{...}` 等之间不加多余空格。
  - **跨卷核心术语与译名标准**：统一使用 `全忠实`（非满忠实）、`瘦范畴`（非薄范畴）、`去环化`（非去环路化）、`逆变 / 协变`（非反变 / 共变）、`遗忘函子`（非忘却函子）、`双边逆`（非双侧逆）、`粘合`（非黏合）、`紧支 / 支集`（非紧支撑 / 支撑集）、`特征值`（非本征值）；微分流形语境统一用 `图卡 / 局部图卡` 与 `局部截面 / 局部平凡化 / 局部规范势`。数学家专名除高度固化的中文习惯词（如欧氏空间、黎曼流形/度量/几何、高斯分布/过程、阿贝尔群/范畴、米田引理、伽罗瓦理论、海森堡群、拉格朗日子流形）外，其余统一采用拉丁原名（如 `Cauchy`、`Euler`、`Fourier`、`Hilbert`、`Jacobian`、`Hessian`、`Lagrange`、`Laplace`、`Markov`、`Newton`）。

---

## 1. 共享 LaTeX 内核与宏分层

- **全书共享排版核**：`shared/latex/supermath-core.tex`（由各卷 `latex/preamble.tex` 通过 `\input{../../../shared/latex/supermath-core.tex}` 加载）。
- **全书共享基础宏**：`shared/latex/macros-common.tex`（包含 `\N, \Z, \Q, \R, \C` 以及第一卷核心范畴元语言 `\cat, \Set, \Grp, \Ab, \Vect, \Top, \Hom, \Ker, \Coker, \Colim, \adj, \iso, \eqv` 等）。
- **各卷私有宏**：仅写在对应卷的 `volumes/volX-.../latex/preamble.tex` 中，并在该文件末尾用 `\hypersetup{pdftitle=..., pdfauthor=..., pdfsubject=...}` 声明本卷 PDF 元数据。
- **严禁事项**：严禁使用未定义宏、严禁加载 `amssymb`/`mathrsfs`/`stmaryrd`/`bm`（已由 `unicode-math` + `Libertinus Math` 统一接管）、严禁使用 `\mathbbm` 或未经审定的外部位图文件；表格统一使用 `booktabs`（`\toprule`, `\midrule`, `\bottomrule`）。

---

## 2. 统一环境与标签命名规范

- **结构命令**：`\chapter{...}`, `\section{...}`, `\subsection{...}`（独立章节文件不写 `\documentclass` 与 `\begin{document}`）。章节标题含数学公式时必须使用 `\texorpdfstring{$...$}{纯文本书签}`。
- **编号数学环境**：`definition`, `theorem`, `proposition`, `lemma`, `corollary`, `example`, `remark`（共享按章编号计数器 `catitem`）。
- **无编号证明/解答环境**：`proof`, `solution`。
  - 标签命名规范：卷内使用 `def:chX-...`, `thm:chX-...`, `prop:chX-...`, `lem:chX-...`, `cor:chX-...`, `ex:chX-...`, `sec:chX-...`, `ch:X`；跨卷引用优先写作 `卷X·第~Y 章`（或 `卷X·定理 Y.Z`），均由合订本 PDF 与在线站点自动解析超链，践行“卷一作核、后五卷调用”的省页策略。
- **四大教学盒环境**：
  - `\begin{intuition}[标题] ... \end{intuition}`（直觉破冰）
  - `\begin{codemirror}[标题] ... \end{codemirror}`（代码 / 形式化镜像）
  - `\begin{pitfall}[标题] ... \end{pitfall}`（常见误区警示）
  - `\begin{masterbox}[标题] ... \end{masterbox}`（多维视角贯通 / 结构方法旁白）
- **正文纯粹性硬性规范（防注意力干扰）**：正文各章（含四大教学盒）与习题全解中**严禁提及参考原典书名、作者文献定位或“原典溯源 / 据某讲义”等元表述**，只保留纯粹有用的数学定义、定理、证明、直觉、反例与代码（数学史上作为概念专名的定理人名如 Banach、Cantor、Arzelà–Ascoli 除外）。全部开放获取原典书单、作者归属与逐章溯源定位表统一收敛至各卷《前言》与《附录 B》（卷一～四源码文件名为 `app_c_reading_guide.tex`，因全解独立成册，编译后统编为附录 B；卷五～六已统一命名为 `app_b_reading_guide.tex`）。
- **六卷代码镜像环境**（定义于 `shared/latex/supermath-core.tex`，开启 `texcl=true` 支持中文注释；代码主体保持纯 ASCII，注释避免裸 `_ ^ # % &`）：
  - 卷一：`\begin{haskellcode}` / `\begin{tscode}`
  - 卷二、卷四：`\begin{pythoncode}`（卷二 `SciPy`/`JAX`；卷四 `PyDEC`/`Gudhi`/`Geomstats`）
  - 卷三：`\begin{leancode}` / `\begin{pythoncode}`（SymPy）
  - 卷五：`\begin{rustcode}` / `\begin{pythoncode}`
  - 卷六：`\begin{pythoncode}`（`JAX`/`Optax`/`OTT-JAX`/`PyManopt`）
- **习题环境**：`\begin{exercises} \item \easy ... \item \med ... \item \hard ... \item \codeex ... \end{exercises}`，每章严格 6 题，与独立配套册《习题全解》（`solutions.tex`）一一对应。

---

## 3. `tikz-cd` 交换图与矢量图示规范

- 交换图统一置于 `\[ \begin{tikzcd} ... \end{tikzcd} \]` 中，便于 LaTeX 编译与 Markdown 自动转译 Mermaid。
- 含逗号的箭头标签必须用花括号包裹，如 `\ar[r, "{(f, g)}"]`；含方括号的对象单元格写成 `{[A, B]}`。
- 提交前可运行通用静态修复脚本：`python shared/tools/fix_tex_issues.py volumes/<vol>/latex/chapters`。

---

## 4. 质量深度与 6 项构建门禁

- **章节扎实度**：每章约 **240–380 行**高密度 LaTeX，涵盖：直觉破冰 + 严格定义与核心完整证明 + 跨领域实例 + 指定语言代码镜像 + 误区警示 + 多维视角贯通旁白 + 6 道分层习题。
- **6 项硬性门禁**（由 `shared/tools/check_tex_log.py` 自动执行）：
  1. `Errors = 0`（零编译错误）
  2. `UndefRef = 0`（零未定义引用/文献）
  3. `MultLbl = 0`（零重复标签）
  4. `MissingChar = 0`（零缺字告警）
  5. `PkgWarn = 0`（零 `fancyhdr`/`hyperref`/`amsthm` 警告）
  6. `Overfull >= 20pt = 0`（双栏零严重越界）

---

## 5. Git 仓库与分支协作约定

- **大文件隔离**：第三方下载的原典 PDF（`volumes/*/sources/*.pdf`）与全文提取文本（`volumes/*/sources_txt/*.txt`）严禁提交至 Git；每个下载项须登记在对应卷的 `sources/MANIFEST.md` 与 `sources_txt/INDEX.md`。
- **提交信息规范**（Conventional Commits）：
  - `feat(vol2): add chapter 01 set theory and topology`
  - `fix(vol1): resolve overfull hbox in ch14`
  - `chore(shared): update supermath-core listings syntax`
  - `docs: update roadmap and source manifest`
- **分支策略**：`main` 保持随时可通过 `.\build.ps1 -Volume all` 的洁净基线；新卷或整章编写建议按 `vol2/ch01-topology` 等特性分支推进，通过 6 项门禁后合并。
