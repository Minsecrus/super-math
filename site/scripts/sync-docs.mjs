#!/usr/bin/env node
/**
 * sync-docs.mjs — 自动汇总《超级数学》全六卷 Markdown、统筹文档与成品 PDF 到 site/docs/，
 * 并生成 site/.vitepress/sidebar.generated.json，实现零重复源文件的 VitePress 站点构建。
 */
import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const __dirname = path.dirname(fileURLToPath(import.meta.url))
const SITE_ROOT = path.resolve(__dirname, '..')
const REPO_ROOT = path.resolve(SITE_ROOT, '..')
const DOCS_DIR = path.join(SITE_ROOT, 'docs')
const PUBLIC_PDF_DIR = path.join(DOCS_DIR, 'public', 'pdfs')
const SIDEBAR_OUT = path.join(SITE_ROOT, '.vitepress', 'sidebar.generated.json')

const VOLUMES = [
  {
    key: 'vol1',
    dir: 'vol1-category-theory',
    num: '第一卷',
    name: '超级范畴论',
    subtitle: '结构、计算与高阶综合（全书元语言与结构内核）',
    lang: 'Haskell / TypeScript',
    status: '已完成 · 18 章 + 108 题全解'
  },
  {
    key: 'vol2',
    dir: 'vol2-analysis',
    num: '第二卷',
    name: '超级分析学',
    subtitle: '正则性、对偶、算子与随机演化',
    lang: 'Python (NumPy / SciPy)',
    status: '已完成 · 21 章 + 126 题全解'
  },
  {
    key: 'vol3',
    dir: 'vol3-algebra',
    num: '第三卷',
    name: '超级代数学',
    subtitle: '对称、分类、几何对偶与算术前沿',
    lang: 'Lean 4 (+ SymPy)',
    status: '已完成 · 20 章 + 120 题全解'
  },
  {
    key: 'vol4',
    dir: 'vol4-geometry',
    num: '第四卷',
    name: '超级几何学',
    subtitle: '流形、曲率、同伦与规范场',
    lang: 'Python (NumPy / SciPy)',
    status: '已完成 · 20 章 + 120 题全解'
  },
  {
    key: 'vol5',
    dir: 'vol5-computation-theory',
    num: '第五卷',
    name: '超级计算理论',
    subtitle: '组合、逻辑、复杂度与现代密码',
    lang: 'Rust / Python',
    status: '细目定稿 · 六编 20 章'
  },
  {
    key: 'vol6',
    dir: 'vol6-computational-math',
    num: '第六卷',
    name: '超级计算数学',
    subtitle: '逼近、数值、优化与高维随机',
    lang: 'Python (JAX / SciPy)',
    status: '细目定稿 · 五编 20 章'
  }
]

// 展开 tex_to_md.py 因 \b 与下划线毗邻而未展开的自定义数学宏
const MATH_MACROS = [
  ['esssup', '\\operatorname*{ess\\,sup}'],
  ['cHaus', '\\mathbf{cHaus}'],
  ['Hilb', '\\mathbf{Hilb}'],
  ['Prob', '\\mathbb{P}'],
  ['Unif', '\\mathbf{Unif}'],
  ['diam', '\\operatorname{diam}'],
  ['dist', '\\operatorname{dist}'],
  ['intr', '\\operatorname{int}'],
  ['supp', '\\operatorname{supp}'],
  ['BMO', '\\mathrm{BMO}'],
  ['Ban', '\\mathbf{Ban}'],
  ['Cov', '\\operatorname{Cov}'],
  ['Lip', '\\operatorname{Lip}'],
  ['Loc', '\\mathrm{loc}'],
  ['Sch', '\\mathcal{S}'],
  ['Var', '\\operatorname{Var}'],
  ['osc', '\\operatorname{osc}'],
  ['BV', '\\mathrm{BV}'],
  ['WF', '\\operatorname{WF}'],
  ['cl', '\\operatorname{cl}'],
  ['fint', '\\overline{\\int}'],
  ['Subset', '\\subset\\subset'],
  ['dd', '\\mathrm{d}'],
  ['T', '\\mathbb{T}'],
  ['K', '\\mathbb{K}'],
  ['E', '\\mathbb{E}'],
  ['Cospan', '\\mathbf{Cospan}'],
  ['FdVect', '\\mathbf{FdVect}'],
  ['FinSet', '\\mathbf{FinSet}'],
  ['Preord', '\\mathbf{Preord}'],
  ['SVect', '\\mathbf{SVect}'],
  ['Bimod', '\\mathbf{Bimod}'],
  ['Coalg', '\\operatorname{Coalg}'],
  ['CRing', '\\mathbf{CRing}'],
  ['Coker', '\\operatorname{coker}'],
  ['Colim', '\\operatorname{colim}'],
  ['uncurry', '\\operatorname{uncurry}'],
  ['curry', '\\operatorname{curry}'],
  ['Coim', '\\operatorname{coim}'],
  ['Cone', '\\operatorname{Cone}'],
  ['Grph', '\\mathbf{Grph}'],
  ['Poly', '\\mathbf{Poly}'],
  ['Prof', '\\mathbf{Prof}'],
  ['Span', '\\mathbf{Span}'],
  ['sSet', '\\mathbf{sSet}'],
  ['Vect', '\\mathbf{Vect}'],
  ['Ring', '\\mathbf{Ring}'],
  ['Hask', '\\mathbf{Hask}'],
  ['Type', '\\mathbf{Type}'],
  ['Set', '\\mathbf{Set}'],
  ['Grp', '\\mathbf{Grp}'],
  ['Mon', '\\mathbf{Mon}'],
  ['Mat', '\\mathbf{Mat}'],
  ['Mod', '\\mathbf{Mod}'],
  ['Top', '\\mathbf{Top}'],
  ['Met', '\\mathbf{Met}'],
  ['Pos', '\\mathbf{Pos}'],
  ['Cat', '\\mathbf{Cat}'],
  ['Rel', '\\mathbf{Rel}'],
  ['Ord', '\\mathbf{Ord}'],
  ['Fib', '\\mathbf{Fib}'],
  ['Alg', '\\operatorname{Alg}'],
  ['Ho', '\\operatorname{Ho}'],
  ['Tr', '\\operatorname{Tr}'],
  ['Hom', '\\operatorname{Hom}'],
  ['Obj', '\\operatorname{Ob}'],
  ['Mor', '\\operatorname{Mor}'],
  ['Fun', '\\operatorname{Fun}'],
  ['Nat', '\\operatorname{Nat}'],
  ['End', '\\operatorname{End}'],
  ['Aut', '\\operatorname{Aut}'],
  ['Ker', '\\operatorname{ker}'],
  ['Img', '\\operatorname{im}'],
  ['Lan', '\\operatorname{Lan}'],
  ['Ran', '\\operatorname{Ran}'],
  ['Sub', '\\operatorname{Sub}'],
  ['dom', '\\operatorname{dom}'],
  ['cod', '\\operatorname{cod}'],
  ['yon', '\\mathbf{y}'],
  ['adj', '\\dashv'],
  ['iso', '\\cong'],
  ['eqv', '\\simeq'],
  ['Ab', '\\mathbf{Ab}'],
  ['Sh', '\\mathbf{Sh}'],
  ['Ch', '\\mathbf{Ch}'],
  ['op', '^{\\mathrm{op}}'],
  ['id', '\\mathrm{id}'],
  ['ev', '\\operatorname{ev}'],
  ['N', '\\mathbb{N}'],
  ['Z', '\\mathbb{Z}'],
  ['Q', '\\mathbb{Q}'],
  ['R', '\\mathbb{R}'],
  ['C', '\\mathbb{C}']
].map(([k, v]) => [new RegExp(`\\\\${k}(?![A-Za-z])`, 'g'), v])

const MERMAID_LATEX_MAP = [
  [/\\bullet(?![A-Za-z])/g, '•'],
  [/\\ell(?![A-Za-z])/g, 'ℓ'],
  [/\\alpha(?![A-Za-z])/g, 'α'],
  [/\\beta(?![A-Za-z])/g, 'β'],
  [/\\gamma(?![A-Za-z])/g, 'γ'],
  [/\\delta(?![A-Za-z])/g, 'δ'],
  [/\\varepsilon(?![A-Za-z])/g, 'ε'],
  [/\\epsilon(?![A-Za-z])/g, 'ε'],
  [/\\eta(?![A-Za-z])/g, 'η'],
  [/\\theta(?![A-Za-z])/g, 'θ'],
  [/\\iota(?![A-Za-z])/g, 'ι'],
  [/\\lambda(?![A-Za-z])/g, 'λ'],
  [/\\mu(?![A-Za-z])/g, 'μ'],
  [/\\nu(?![A-Za-z])/g, 'ν'],
  [/\\pi(?![A-Za-z])/g, 'π'],
  [/\\rho(?![A-Za-z])/g, 'ρ'],
  [/\\sigma(?![A-Za-z])/g, 'σ'],
  [/\\tau(?![A-Za-z])/g, 'τ'],
  [/\\varphi(?![A-Za-z])/g, 'φ'],
  [/\\phi(?![A-Za-z])/g, 'φ'],
  [/\\psi(?![A-Za-z])/g, 'ψ'],
  [/\\omega(?![A-Za-z])/g, 'ω'],
  [/\\Gamma(?![A-Za-z])/g, 'Γ'],
  [/\\Delta(?![A-Za-z])/g, 'Δ'],
  [/\\Sigma(?![A-Za-z])/g, 'Σ'],
  [/\\Omega(?![A-Za-z])/g, 'Ω'],
  [/\\circ(?![A-Za-z])/g, '∘'],
  [/\\otimes(?![A-Za-z])/g, '⊗'],
  [/\\oplus(?![A-Za-z])/g, '⊕'],
  [/\\times(?![A-Za-z])/g, '×'],
  [/\\cong(?![A-Za-z])/g, '≅'],
  [/\\simeq(?![A-Za-z])/g, '≃'],
  [/\\Rightarrow(?![A-Za-z])/g, '⇒'],
  [/\\to(?![A-Za-z])/g, '→'],
  [/\\rightarrow(?![A-Za-z])/g, '→'],
  [/\\mapsto(?![A-Za-z])/g, '↦'],
  [/\\infty(?![A-Za-z])/g, '∞'],
  [/\\id(?![A-Za-z])/g, 'id'],
  [/\\mathrm\{([^{}]+)\}/g, '$1'],
  [/\\mathbf\{([^{}]+)\}/g, '$1'],
  [/\\mathcal\{([^{}]+)\}/g, '$1'],
  [/\\operatorname\{([^{}]+)\}/g, '$1']
]

const ALERT_MAP = {
  NOTE: 'info',
  TIP: 'tip',
  WARNING: 'warning',
  IMPORTANT: 'important',
  CAUTION: 'danger'
}

function ensureDir(dir) {
  fs.mkdirSync(dir, { recursive: true })
}

function expandMathExpr(expr, isBlock = false) {
  let out = expr
  if (isBlock) {
    out = out.replace(/^\s*\$(?!\$)/, '\n').replace(/(?<!\\)\$\s*$/, '\n')
  }
  out = out.replace(/\\qedhere(?![A-Za-z])/g, '')
  out = out.replace(/\\xlongequal\{([^{}]+)\}/g, '\\overset{$1}{=}')
  for (const [re, repl] of MATH_MACROS) {
    out = out.replace(re, repl)
  }
  return out
}

function cleanMermaidBlock(code) {
  let out = code
  for (const [re, repl] of MERMAID_LATEX_MAP) {
    out = out.replace(re, repl)
  }
  return out
}

function convertGithubAlertsToContainers(markdown) {
  const lines = markdown.split(/\r?\n/)
  const out = []
  let i = 0
  let inFence = false

  while (i < lines.length) {
    const line = lines[i]
    if (/^\s*```/.test(line)) {
      inFence = !inFence
      out.push(line)
      i++
      continue
    }
    if (!inFence) {
      const m = line.match(/^>\s*\[!(NOTE|TIP|WARNING|IMPORTANT|CAUTION)\]\s*(.*)$/)
      if (m) {
        const containerType = ALERT_MAP[m[1]] || 'info'
        const title = m[2].trim()
        out.push(title ? `::: ${containerType} ${title}` : `::: ${containerType}`)
        i++
        while (i < lines.length && /^>/.test(lines[i])) {
          // 去掉前导 "> " 或 ">"
          const bodyLine = lines[i].replace(/^>[ ]?/, '')
          out.push(bodyLine)
          i++
        }
        out.push(':::')
        out.push('')
        continue
      }
    }
    out.push(line)
    i++
  }
  return out.join('\n')
}

function escapeVueInProse(segment) {
  // 保护常见安全 HTML 标签，仅转义容易触发 Vue 模板解析错误的裸尖括号与双花括号
  const safeTags = /^(?:\/?(?:br|hr|sup|sub|a|img|div|span|details|summary|table|thead|tbody|tr|th|td|p|code|pre|em|strong|small|kbd|mark)\b|!--)/i
  let s = segment.replace(/\{\{/g, '&#123;&#123;').replace(/\}\}/g, '&#125;&#125;')
  s = s.replace(/<([^<>\n]+)>/g, (full, inner) => {
    const trimmed = inner.trim()
    if (safeTags.test(trimmed)) return full
    if (/^https?:\/\//i.test(trimmed)) return full
    return `&lt;${inner}&gt;`
  })
  return s
}

function transformMarkdown(raw) {
  // Step 1: 切分代码块（保留原样，仅清理 mermaid 内原始 LaTeX 符号）
  const codeSlots = []
  let text = raw.replace(/```([^\n]*)\r?\n([\s\S]*?)```/g, (full, lang, body) => {
    const idx = codeSlots.length
    const cleanLang = lang.trim()
    const finalBlock =
      cleanLang === 'mermaid'
        ? `\`\`\`mermaid\n${cleanMermaidBlock(body)}\`\`\``
        : full
    codeSlots.push(finalBlock)
    return `@@SM_CODE_${idx}@@`
  })

  // Step 2: 转换 GitHub Alerts 为 VitePress 带标题容器，并修复 $$ 与 $\blacksquare$ 同行粘连
  text = convertGithubAlertsToContainers(text)
  text = text.replace(
    /^([ \t]*)\$\$\s+(\$\\blacksquare\$)\s*$/gm,
    (_, indent, qed) => `${indent}$$\n\n${indent}${qed}`
  )

  // Step 3: 保护并展开块级公式 $$...$$ 与行内公式 $...$
  const mathSlots = []
  text = text.replace(/\$\$([\s\S]*?)\$\$/g, (_, expr) => {
    const idx = mathSlots.length
    mathSlots.push(`$$${expandMathExpr(expr, true)}$$`)
    return `@@SM_MATH_${idx}@@`
  })

  // 保护行内代码 `...`
  const inlineCodeSlots = []
  text = text.replace(/`[^`\n]+`/g, (m) => {
    const idx = inlineCodeSlots.length
    inlineCodeSlots.push(m)
    return `@@SM_ICODE_${idx}@@`
  })

  text = text.replace(/(?<!\\)\$([^$\n]+?)(?<!\\)\$/g, (_, expr) => {
    const idx = mathSlots.length
    mathSlots.push(`$${expandMathExpr(expr)}$`)
    return `@@SM_MATH_${idx}@@`
  })

  // Step 4: 对纯正文段转义 Vue 敏感语法
  text = escapeVueInProse(text)

  // Step 5: 按逆序还原槽位
  for (let i = mathSlots.length - 1; i >= 0; i--) {
    text = text.replace(`@@SM_MATH_${i}@@`, () => mathSlots[i])
  }
  for (let i = inlineCodeSlots.length - 1; i >= 0; i--) {
    text = text.replace(`@@SM_ICODE_${i}@@`, () => inlineCodeSlots[i])
  }
  for (let i = codeSlots.length - 1; i >= 0; i--) {
    text = text.replace(`@@SM_CODE_${i}@@`, () => codeSlots[i])
  }

  return text
}

function parseSummary(summaryText, volKey) {
  const groups = []
  let currentGroup = { text: '卷首导读', collapsed: false, items: [] }

  for (const rawLine of summaryText.split(/\r?\n/)) {
    const line = rawLine.trim()
    const h2 = line.match(/^##\s+(.+)$/)
    if (h2) {
      if (currentGroup.items.length > 0) groups.push(currentGroup)
      currentGroup = { text: h2[1].trim(), collapsed: false, items: [] }
      continue
    }
    const item = line.match(/^-\s+\[(.+?)\]\(\.\/([^)]+?)\.md\)$/)
    if (item) {
      currentGroup.items.push({
        text: item[1].trim(),
        link: `/${volKey}/${item[2].trim()}`
      })
    }
  }
  if (currentGroup.items.length > 0) groups.push(currentGroup)
  return groups
}

function copyVolumePdfs(vol) {
  const volRoot = path.join(REPO_ROOT, 'volumes', vol.dir)
  const pdfFiles = fs
    .readdirSync(volRoot)
    .filter((f) => f.toLowerCase().endsWith('.pdf'))
    .sort()

  if (pdfFiles.length === 0) return []
  const destDir = path.join(PUBLIC_PDF_DIR, vol.key)
  ensureDir(destDir)
  for (const pdf of pdfFiles) {
    fs.copyFileSync(path.join(volRoot, pdf), path.join(destDir, pdf))
  }
  return pdfFiles
}

function copyBookPdfs() {
  const pdfFiles = fs
    .readdirSync(REPO_ROOT)
    .filter((f) => f.toLowerCase().endsWith('.pdf') && f.startsWith('超级数学'))
    .sort()

  if (pdfFiles.length === 0) return []
  const destDir = path.join(PUBLIC_PDF_DIR, 'book')
  ensureDir(destDir)
  for (const pdf of pdfFiles) {
    fs.copyFileSync(path.join(REPO_ROOT, pdf), path.join(destDir, pdf))
  }
  return pdfFiles
}

function writeHomePage(bookPdfs, volPdfMap) {
  const allPdfLines = []
  for (const f of bookPdfs) {
    allPdfLines.push(`- **全书合订本**：[${f}](/pdfs/book/${encodeURIComponent(f)}){target="_blank"}`)
  }
  for (const vol of VOLUMES) {
    const pdfs = volPdfMap.get(vol.key) || []
    for (const f of pdfs) {
      allPdfLines.push(`- ${vol.num}：[${f}](/pdfs/${vol.key}/${encodeURIComponent(f)}){target="_blank"}`)
    }
  }
  const pdfLinks = allPdfLines.join('\n')

  const home = `---
layout: home

hero:
  name: "《超级数学》"
  text: "Super Math 六卷合订蓝本"
  tagline: "以第一卷范畴论为元语言与结构内核，贯通分析、代数、几何、计算理论与计算数学的现代数学与代码双修在线全书"
  actions:
    - theme: brand
      text: 阅读总前言
      link: /guide/preface
    - theme: alt
      text: 阅读第一卷《超级范畴论》
      link: /vol1/00-preface
    - theme: alt
      text: 阅读第二卷《超级分析学》
      link: /vol2/00-preface
    - theme: alt
      text: 阅读第三卷《超级代数学》
      link: /vol3/00-preface
    - theme: alt
      text: 阅读第四卷《超级几何学》
      link: /vol4/00-preface
    - theme: alt
      text: 六卷蓝图与依赖图
      link: /guide/roadmap
    - theme: alt
      text: 全六卷原典总库
      link: /guide/sources

features:
  - title: 第一卷《超级范畴论》
    details: 已完成（18 章 + 108 题全解）。全书元语言与结构内核，涵盖泛性质、米田/极限/伴随、单子与 Kan 扩张、CCC/阿贝尔/Topos/幺半/丰富/纤维化/导出/模型与高阶范畴；Haskell / TypeScript 镜像。
    link: /vol1/
    linkText: 进入第一卷
  - title: 第二卷《超级分析学》
    details: 已完成（21 章 + 126 题全解）。正则性、对偶、算子与随机演化：完备性与非线性分析、测度/GMT 与 L^p 插值、单/多复变与解析数论/现代调和、泛函/Fréchet/谱论与算子代数、ODE 动力系统/Sobolev/线性与非线性 PDE/微局部、概率/Markov-Lévy/鞅论/SDE 滤波控制与粗糙路径；Python (NumPy / SciPy) 镜像。
    link: /vol2/
    linkText: 进入第二卷
  - title: 第三卷《超级代数学》
    details: 已完成（20 章 + 120 题全解）。对称、分类、几何对偶与算术前沿：高等与多重线代/Clifford、有限/自由/几何群论与 S_n/模表示、环模/箭图/Stone 对偶与同调、Galois 与实闭域、交换/同调交换代数/数论/仿射与射影概形/平展上同调、李理论/约化代数群与量子群、同伦代数/椭圆曲线/Gröbner 与 Lean 4 架构；Lean 4 / SymPy 镜像。
    link: /vol3/
    linkText: 进入第三卷
  - title: 第四卷《超级几何学》
    details: 已完成（20 章 + 120 题全解）。流形、曲率、同伦与规范场：光滑流形与 de Rham、Riemann/极小曲面/Ricci-MCF 流/Lorentz/度量几何 CD(K,N)/现代辛拓扑与 Floer、代数拓扑/谱/有理同伦/低维拓扑与纽结、主丛/Yang–Mills/示性类/Spin-Dirac、Hodge/Morse/Kähler-Calabi–Yau/指标定理与计算几何/DEC/TDA；Python (NumPy / SciPy) 镜像。
    link: /vol4/
    linkText: 进入第四卷
  - title: 第五卷《超级计算理论》
    details: 细目定稿（六编 20 章）。组合、逻辑、复杂度与现代密码：生成函数与解析组合、极值/概率/加性组合/布尔分析/性质检测/谱图扩图、网络流/拟阵/次模/近似/算法博弈机制设计与分布式共识、一阶逻辑/证明论/SMT/时序逻辑/可计算性、时间空间/描述/电路通信证明/细粒度与 FPT/#P/VP/IP/PCP/量子信息与纠错、NTT/编码/密码基石与 MPC-ZK/LWE 与 FHE；Rust / Python 镜像。
    link: /vol5/
    linkText: 查看细目与原典
  - title: 第六卷《超级计算数学》
    details: 细目定稿（五编 20 章）。逼近、数值、优化与高维随机：浮点/AD/LU-QR-SVD 与非线性求解/稀疏 Krylov-多重网格-BEM-FMM/RandNLA 与张量、多项式与有理逼近/小波/RKHS/压缩感知、刚性 ODE-DAE-数值 SDE/辛积分/FDM-FVM-FEM-AMR-DG-谱方法/伴随法/高维积分 QMC-MLMC 与 UQ、凸分析-单纯形-SDP-SOS-MILP/现代与黎曼优化/最优控制-老虎机-RL、高维集中与 RMT/MCMC-VI/Sinkhorn OT 与扩散流匹配/统计推断与信息几何/极小极大下界与深度学习科学 ML 理论；Python (JAX / SciPy) 镜像。
    link: /vol6/
    linkText: 查看细目与原典
---

## 成品矢量 PDF 直链下载

${pdfLinks || '暂无可下载 PDF。'}
`
  fs.writeFileSync(path.join(DOCS_DIR, 'index.md'), home, 'utf-8')
}

function syncGuideDocs(sidebar) {
  const guideDir = path.join(DOCS_DIR, 'guide')
  ensureDir(guideDir)

  const guideFiles = [
    { src: 'PREFACE.md', out: 'preface.md', title: '总前言' },
    { src: 'ROADMAP.md', out: 'roadmap.md', title: '六卷蓝图与跨卷依赖图' },
    { src: 'SOURCES.md', out: 'sources.md', title: '全六卷原典参考总库' },
    { src: 'STYLE_GUIDE.md', out: 'style-guide.md', title: '全六卷统一写作与排版规范' }
  ]

  for (const g of guideFiles) {
    let raw = fs.readFileSync(path.join(REPO_ROOT, g.src), 'utf-8')
    raw = raw.replace(
      /\.\/volumes\/vol1-category-theory\/sources\/MANIFEST\.md/g,
      '/vol1/manifest'
    )
    fs.writeFileSync(path.join(guideDir, g.out), transformMarkdown(raw), 'utf-8')
  }

  sidebar['/guide/'] = [
    {
      text: '全书统筹文档',
      items: guideFiles.map((g) => ({
        text: g.title,
        link: `/guide/${g.out.replace(/\.md$/, '')}`
      }))
    },
    {
      text: '六卷快速入口',
      items: VOLUMES.map((v) => ({
        text: `${v.num}《${v.name}》`,
        link: `/${v.key}/`
      }))
    }
  ]
}

function splitSolutionsByChapter(rawSolutions, volDocsDir, volKey) {
  const lines = rawSolutions.split(/\r?\n/)
  const chapterStarts = []
  for (let i = 0; i < lines.length; i++) {
    const m = lines[i].match(/^##\s+第\s*(\d+)\s*章(.*)$/)
    if (m) {
      chapterStarts.push({ lineIdx: i, num: Number(m[1]), rest: m[2].trim() })
    }
  }
  if (chapterStarts.length === 0) return null

  const solDir = path.join(volDocsDir, 'solutions')
  ensureDir(solDir)

  const headerIntro = lines.slice(0, chapterStarts[0].lineIdx).join('\n').trim()
  const chapterItems = []

  for (let k = 0; k < chapterStarts.length; k++) {
    const cur = chapterStarts[k]
    const nextLine = k + 1 < chapterStarts.length ? chapterStarts[k + 1].lineIdx : lines.length
    const slug = `ch${String(cur.num).padStart(2, '0')}`
    const title = cur.rest ? `第 ${cur.num} 章习题全解 · ${cur.rest}` : `第 ${cur.num} 章习题全解`
    const bodyLines = lines.slice(cur.lineIdx + 1, nextLine)
    const chMd = `# ${title}\n\n${bodyLines.join('\n').trim()}\n`
    fs.writeFileSync(path.join(solDir, `${slug}.md`), transformMarkdown(chMd), 'utf-8')
    chapterItems.push({
      text: `第 ${cur.num} 章参考解答`,
      link: `/${volKey}/solutions/${slug}`
    })
  }

  const indexMd = `${headerIntro || '# 配套习题全解'}\n\n按章浏览全部参考解答与代码镜像：\n\n${chapterItems
    .map((it) => `- [${it.text}](${it.link})`)
    .join('\n')}\n`
  fs.writeFileSync(path.join(solDir, 'index.md'), transformMarkdown(indexMd), 'utf-8')

  return chapterItems
}

function syncVolumes(sidebar) {
  const volPdfMap = new Map()
  let totalMd = 0

  for (const vol of VOLUMES) {
    const volRepoDir = path.join(REPO_ROOT, 'volumes', vol.dir)
    const volDocsDir = path.join(DOCS_DIR, vol.key)
    ensureDir(volDocsDir)

    const pdfs = copyVolumePdfs(vol)
    volPdfMap.set(vol.key, pdfs)

    // 同步本卷原典清单 MANIFEST.md
    const manifestSrc = path.join(volRepoDir, 'sources', 'MANIFEST.md')
    const hasManifest = fs.existsSync(manifestSrc)
    if (hasManifest) {
      const mRaw = fs.readFileSync(manifestSrc, 'utf-8')
      fs.writeFileSync(path.join(volDocsDir, 'manifest.md'), transformMarkdown(mRaw), 'utf-8')
      totalMd++
    }

    const mdSrcDir = path.join(volRepoDir, 'markdown')
    const summaryPath = path.join(mdSrcDir, 'SUMMARY.md')

    if (fs.existsSync(summaryPath)) {
      // 已成书卷：自动解析 SUMMARY.md 并转换全部正文 Markdown
      const summaryText = fs.readFileSync(summaryPath, 'utf-8')
      const groups = parseSummary(summaryText, vol.key)

      const mdFiles = fs
        .readdirSync(mdSrcDir)
        .filter((f) => f.endsWith('.md') && f !== 'SUMMARY.md')
        .sort()

      let splitSolutionItems = null
      for (const f of mdFiles) {
        const raw = fs.readFileSync(path.join(mdSrcDir, f), 'utf-8')
        if (f === 'solutions.md' && raw.length > 60000) {
          splitSolutionItems = splitSolutionsByChapter(raw, volDocsDir, vol.key)
          if (splitSolutionItems) {
            totalMd += splitSolutionItems.length + 1
            continue
          }
        }
        fs.writeFileSync(path.join(volDocsDir, f), transformMarkdown(raw), 'utf-8')
        totalMd++
      }

      if (splitSolutionItems) {
        for (const g of groups) {
          const solIdx = g.items.findIndex((it) => it.link === `/${vol.key}/solutions`)
          if (solIdx !== -1) {
            g.items.splice(
              solIdx,
              1,
              { text: '习题全解总览', link: `/${vol.key}/solutions/` },
              ...splitSolutionItems
            )
            g.collapsed = true
          }
        }
      }

      const pdfSection =
        pdfs.length > 0
          ? `## 矢量 PDF 下载\n\n${pdfs
              .map((p) => `- [${p}](/pdfs/${vol.key}/${encodeURIComponent(p)}){target="_blank"}`)
              .join('\n')}\n`
          : ''

      const firstLink = groups[0]?.items?.[0]?.link || `/${vol.key}/`
      const tocLines = groups
        .map(
          (g) =>
            `### ${g.text}\n\n${g.items.map((it) => `- [${it.text}](${it.link})`).join('\n')}`
        )
        .join('\n\n')

      const indexMd = `# ${vol.num}《${vol.name}》\n\n> ${vol.subtitle}  \n> 状态：**${vol.status}** · 代码镜像：**${vol.lang}**\n\n[开始阅读第一章 / 卷首导言](${firstLink})${
        hasManifest ? ` · [查看本卷原典归档清单](./manifest)` : ''
      }\n\n${pdfSection}\n## 全卷在线目录\n\n${tocLines}\n`

      fs.writeFileSync(path.join(volDocsDir, 'index.md'), indexMd, 'utf-8')
      totalMd++

      const volSidebar = [
        {
          text: `${vol.num}《${vol.name}》`,
          items: [
            { text: '本卷概览与 PDF 下载', link: `/${vol.key}/` },
            ...(hasManifest ? [{ text: '开放获取原典清单', link: `/${vol.key}/manifest` }] : [])
          ]
        },
        ...groups
      ]
      sidebar[`/${vol.key}/`] = volSidebar
    } else {
      // 规划骨架卷：由 README.md + MANIFEST.md 构成在线预览页
      const readmeSrc = path.join(volRepoDir, 'README.md')
      let raw = fs.existsSync(readmeSrc)
        ? fs.readFileSync(readmeSrc, 'utf-8')
        : `# ${vol.num}《${vol.name}》\n\n> ${vol.subtitle}\n`
      raw = raw.replace(/\.\/sources\/MANIFEST\.md/g, './manifest')
      fs.writeFileSync(path.join(volDocsDir, 'index.md'), transformMarkdown(raw), 'utf-8')
      totalMd++

      sidebar[`/${vol.key}/`] = [
        {
          text: `${vol.num}《${vol.name}》`,
          items: [
            { text: '本卷蓝图与模块总纲', link: `/${vol.key}/` },
            ...(hasManifest ? [{ text: 'OA 原典待入库清单', link: `/${vol.key}/manifest` }] : [])
          ]
        },
        {
          text: '切换其他分卷',
          items: VOLUMES.map((v) => ({
            text: `${v.num}《${v.name}》`,
            link: `/${v.key}/`
          }))
        }
      ]
    }
  }

  return { volPdfMap, totalMd }
}

function main() {
  fs.rmSync(DOCS_DIR, { recursive: true, force: true })
  ensureDir(DOCS_DIR)

  const sidebar = {}
  syncGuideDocs(sidebar)
  const bookPdfs = copyBookPdfs()
  const { volPdfMap, totalMd } = syncVolumes(sidebar)
  writeHomePage(bookPdfs, volPdfMap)

  fs.writeFileSync(SIDEBAR_OUT, JSON.stringify(sidebar, null, 2) + '\n', 'utf-8')
  console.log(`[sync-docs] OK: synced ${totalMd + 5} Markdown pages + sidebar into site/docs/`)
}

main()
