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
    subtitle: '结构、计算与高阶综合',
    lang: 'Haskell / TypeScript'
  },
  {
    key: 'vol2',
    dir: 'vol2-analysis',
    num: '第二卷',
    name: '超级分析学',
    subtitle: '正则性、对偶、算子与随机演化',
    lang: 'Python (NumPy / SciPy)'
  },
  {
    key: 'vol3',
    dir: 'vol3-algebra',
    num: '第三卷',
    name: '超级代数学',
    subtitle: '对称、分类、几何对偶与算术前沿',
    lang: 'Lean 4 (+ SymPy)'
  },
  {
    key: 'vol4',
    dir: 'vol4-geometry',
    num: '第四卷',
    name: '超级几何学',
    subtitle: '流形、曲率、同伦与规范场',
    lang: 'Python (NumPy / SciPy)'
  },
  {
    key: 'vol5',
    dir: 'vol5-computation-theory',
    num: '第五卷',
    name: '超级计算理论',
    subtitle: '组合、逻辑、复杂度与现代密码',
    lang: 'Rust / Python'
  },
  {
    key: 'vol6',
    dir: 'vol6-computational-math',
    num: '第六卷',
    name: '超级计算数学',
    subtitle: '逼近、数值、优化与高维随机',
    lang: 'Python (JAX / SciPy)'
  }
]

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
  return out
    .replace(/\\LieL(?![A-Za-z])/g, '\\mathcal{L}')
    .replace(/(?<!\\)#(?=\\mathrm)/g, '\\#')
    .replace(/\\text\{!`\}/g, '\\text{¡}')
    .replace(/\\begin\{psmallmatrix\}/g, '\\left(\\begin{smallmatrix}')
    .replace(/\\end\{psmallmatrix\}/g, '\\end{smallmatrix}\\right)')
    .replace(/\\sideset\{\}\{\^\*\}\\sum/g, '\\sum^{*}')
    .replace(/\{\*\{(\d+)\}\{@\{\}w\{c\}\{\d+pt\}@\{\}\}\}/g, (_, n) => `{${'c'.repeat(Number(n))}}`)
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
  // 可选标题中的方括号和文本中的内嵌数学会干扰旧版 Markdown 的分隔符。
  text = text.replace(/(\$\S[^$\n]*\{\[[^\]\n]*)）\r?\n> \}\$\]/g, (_, title) => title + ']}$）')
    .replace(/\\text\{\$(\d+)\$ /g, '\\text{$1 ')
  // 旧版转换器将引文内的 tabular 输出成了用 $$ 包裹的 Markdown 表格。
  text = text.replace(/^> \$\$\r?\n>\r?\n> (\|[^\n]*\n(?:\|[^\n]*\n)+)>\r?\n> \$\$/gm,
    (_, table) => table.trimEnd().replace(/^/gm, '> '))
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

  // 从左至右一次识别行内代码与公式，避免 Koszul 对偶记号中的反引号吞掉公式。
  const inlineCodeSlots = []
  text = text.replace(/`[^`\n]+`|(?<!\\)\$([^$\n]+?)(?<!\\)\$/g, (full, expr) => {
    if (expr === undefined) return `@@SM_ICODE_${inlineCodeSlots.push(full)-1}@@`
    const idx = mathSlots.length
    mathSlots.push(`$${expandMathExpr(expr.trim())}$`)
    return `@@SM_MATH_${idx}@@`
  })

  // Step 4: 对纯正文段转义 Vue 敏感语法
  text = linkReferences(escapeVueInProse(text.replace(/\\qedhere\b/g, '')))

  // Step 5: 按逆序还原槽位
  const slots = { MATH: mathSlots, ICODE: inlineCodeSlots, CODE: codeSlots }
  return text.replace(/@@SM_(MATH|ICODE|CODE)_(\d+)@@/g, (_, type, i) => slots[type][i])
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

const chapters = new Map()
const terms = []
const read = (file) => fs.readFileSync(file, 'utf8').replace(/\r\n/g, '\n')
const write = (file, data) => fs.writeFileSync(file, data, 'utf8')
const slug = (n) => `ch${String(n).padStart(2, '0')}`

function loadCatalog() {
  // 先收齐六卷的实际路径，才可解析从前卷指向后卷的引用。
  for (const vol of VOLUMES) {
    vol.root = path.join(REPO_ROOT, 'volumes', vol.dir)
    vol.markdown = path.join(vol.root, 'markdown')
    const summary = path.join(vol.markdown, 'SUMMARY.md')
    vol.groups = parseSummary(read(summary), vol.key)
    vol.chapters = vol.groups.flatMap((g) => g.items)
      .filter(({ text }) => /^第\s*\d+\s*章/.test(text))
    if (!vol.chapters.length) throw new Error(`${vol.num}未找到正文`)
    for (const [i, ch] of vol.chapters.entries()) {
      const n = Number(ch.text.match(/^第\s*(\d+)/)[1])
      if (n !== i + 1 || !ch.link.startsWith(`/${vol.key}/${String(n).padStart(2, '0')}-`)) {
        throw new Error(`目录和路径不匹配 ${ch.text} ${ch.link}`)
      }
      chapters.set(`${vol.key}/${n}`, ch)
    }
  }
}

let crossLinks = 0
function linkReferences(text) {
  // 调用时公式和代码已经暂存。跳过现有链接，保留引用中的原始章号和标点。
  const re = /\[[^\]\n]+\]\([^)]+\)|(?:第([一二三四五六])卷|卷([一二三四五六]))[·\t ]*(?:第\s*(\d+(?:\s*(?:[–、,，/—–-]|[与和及]\s*第)\s*\d+)*)\s*章|第\s*(\d+)\.\d+(?:\.\d+)*\s*小?节|Ch\.\s*(\d+(?:\.\d+)?(?:\s*[–、,，/—–-]\s*\d+(?:\.\d+)?)*)|(?:定理|引理|命题|推论|定义|例|注|习题)\s*(\d+)\.\d+)/g
  return text.replace(re, (label, a, b, cnCh, cnSec, english, envCh) => {
    if (!a && !b) return label
    const key = 'vol' + ('一二三四五六'.indexOf(a || b) + 1)
    const attach = (name, n) => {
      const chapter = chapters.get(`${key}/${Number(n)}`)
      if (!chapter) throw new Error(`未找到跨卷引用 ${label}`)
      crossLinks++
      return `[${name}](${chapter.link})`
    }
    if (cnSec) return attach(label, cnSec)
    if (envCh) return attach(label, envCh)
    const nums = cnCh || english
    if (/^\d+(?:\.\d+)?$/.test(nums)) {
      return attach(label, nums.split('.')[0])
    }
    const idx = label.indexOf(nums)
    const linked = nums.replace(/\d+(?:\.\d+)?/g, (tok) => attach(tok, tok.split('.')[0]))
    return label.slice(0, idx) + linked + label.slice(idx + nums.length)
  })
}

function volumeIndex(vol, raw) {
  const tex = path.join(vol.root, 'latex', 'chapters')
  const locations = new Map()
  for (const file of fs.readdirSync(tex).filter((f) => /^\d\d.*\.tex$/.test(f))) {
    for (const [, target] of read(path.join(tex, file)).matchAll(/\\idxtarget\{([^}]+)\}/g)) {
      locations.set(target, Number(file.slice(0, 2)))
    }
  }
  // Markdown 保留了英中词条顺序，原始 LaTeX 则给出术语的定位标签。
  const labels = [...read(path.join(tex, 'app_d_index.tex')).matchAll(/^\s*\\catindexitem\[([^\]]+)\]/gm)]
  let count = 0
  const out = raw.replace(/^- \*\*(.+?)\*\* — (.+)$/gm, (line, en, zh) => {
    const id = labels[count++]?.[1]
    const n = locations.get(id)
    const ch = chapters.get(`${vol.key}/${n}`)
    if (!ch) throw new Error(`索引条目未定位 ${vol.key} ${id} ${en}`)
    terms.push({ en, zh, volume: vol.num, chapter: n, link: ch.link })
    return `${line}　[第 ${n} 章](${ch.link})`
  })
  if (!count || count !== labels.length) {
    throw new Error(`${vol.key} 索引与原稿不一致 ${count}/${labels.length}`)
  }
  return out
}

function withExercises(vol, n, raw) {
  const solutions = `/${vol.key}/solutions/${slug(n)}`
  const [body, questions] = raw.split(/^#{2,3}\s+本章习题[ \t]*$/m)
  if (!questions) throw new Error(`${vol.key} 第 ${n} 章未找到习题`)
  let count = 0
  // 只取带难度的顶层题目，排除其中另行编号的分项。
  const rows = questions.replace(/^(\d+)\.\s+(?:\*\*(\d+\.\d+)\*\*\s+)?\*\*\[?(基础|进阶|挑战|编程|代码|实验)\]?\*\*[ \t]*/gm,
    (_, number, label, level) => {
      count++
      const id = `${n}.${count}`
      if (Number(number) !== count || (label && label !== id)) throw new Error(`${vol.key} 习题编号 ${label}，预期 ${id}`)
      return `\n#### ${id} · ${level} {#exercise-${count}}\n\n[查看解答 →](${solutions}#answer-${count})\n\n`
    })
  if (count !== 6) throw new Error(`${vol.key} 第 ${n} 章有 ${count} 道习题`)
  const heading = body.replace(/^(# .+)$/m, `$1\n\n[${vol.num}目录](/${vol.key}/)　·　[本章习题](#exercises)　·　[习题全解](${solutions})`)
  return `${heading}\n## 本章习题 {#exercises}\n\n${rows.replace(/^    (?=\S)/gm, '')}`
}

function splitSolutions(vol, dir) {
  const raw = read(path.join(vol.markdown, 'solutions.md'))
  const parts = raw.split(/^##\s+第\s*(\d+)\s*章.*$/gm)
  if (parts.length !== vol.chapters.length * 2 + 1) throw new Error(`${vol.key} 全解章数与目录不符`)
  const entries = []
  const items = []
  const solDir = path.join(dir, 'solutions')
  ensureDir(solDir)
  for (const [i, chapter] of vol.chapters.entries()) {
    const n = i + 1
    if (Number(parts[2*n-1]) !== n) throw new Error(`${vol.key} 全解缺第 ${n} 章`)
    const title = `第 ${n} 章习题全解`
    const link = `/${vol.key}/solutions/${slug(n)}`
    let count = 0
    const body = parts[2*n].trim().replace(/^(?:\*\*(\d+\.\d+)\.\*\*|###\s+(\d+\.\d+)\b)[ \t]*/gm,
      (_, num, heading) => {
        const id = num || heading
        if (id !== `${n}.${++count}`) throw new Error(`${vol.key} 全解第 ${n} 章题号错位 ${id}`)
        return `### ${id} {#answer-${count}}\n\n[← 返回原题](${chapter.link}#exercise-${count})\n\n`
      })
    if (count !== 6) throw new Error(`${vol.key} 第 ${n} 章有 ${count} 道解答`)
    const header = `# ${title}\n\n[← ${chapter.text}](${chapter.link})　·　[全解目录](/${vol.key}/solutions/)\n\n`
    write(path.join(solDir, `${slug(n)}.md`), transformMarkdown(header + body + '\n'))
    items.push({ text: title, link })
    entries.push(`- [${chapter.text}](${link}) · [原题](${chapter.link}#exercises)`)
  }
  write(path.join(solDir, 'index.md'), `# ${vol.num} · ${vol.name}习题全解\n\n[本卷目录](/${vol.key}/) · 每章 6 题，共 ${items.length*6} 题。\n\n${entries.join('\n')}\n`)
  return items
}

const baseImport = "<script setup>\nimport { withBase } from 'vitepress'\n</script>\n"
const pdfUrl = (key, filename) => `/pdfs/${key}/${encodeURIComponent(filename)}`
function pdfLinks(key, files) {
  return files.map((name) => {
    const size = (fs.statSync(path.join(PUBLIC_PDF_DIR, key, name)).size / 1024 ** 2).toFixed(1)
    const label = name.replace('.pdf', '').replaceAll('_', ' · ')
    return `- <a :href="withBase('${pdfUrl(key, name)}')" download>${label}</a>　${size} MB`
  }).join('\n')
}

function syncVolume(vol, sidebar) {
  const dir = path.join(DOCS_DIR, vol.key)
  ensureDir(dir)
  vol.pdfs = copyVolumePdfs(vol)
  const manifest = read(path.join(vol.root, 'sources', 'MANIFEST.md'))
    .replaceAll('../sources_txt/INDEX.md)', `https://github.com/Minsecrus/super-math/blob/main/volumes/${vol.dir}/sources_txt/INDEX.md)`)
  write(path.join(dir, 'manifest.md'), transformMarkdown(manifest))
  const nav = {
    text: `${vol.num}《${vol.name}》`,
    items: [
      { text: '全卷目录与 PDF', link: `/${vol.key}/` },
      { text: '开放获取原典清单', link: `/${vol.key}/manifest` }
    ]
  }
  sidebar[`/${vol.key}/`] = [nav, ...vol.groups]

  for (const file of fs.readdirSync(vol.markdown).filter((f) => f.endsWith('.md'))) {
    if (file === 'SUMMARY.md' || file === 'solutions.md') continue
    let raw = read(path.join(vol.markdown, file))
    if (file === '00-preface.md') {
      raw = raw.replace(/^\{\}\s*\{ 前 言\}\s*\{ PREFACE\}\s*\{\}\s*>\s*/, `# ${vol.num} · 前言\n\n`)
      raw = raw.replace(/^\{\}\s*\{ 三套推荐阅读路线\}/m, '### 三套推荐阅读路线')
    }
    if (file === 'app-d-index.md') raw = volumeIndex(vol, raw)
    const n = Number(file.slice(0, 2))
    if (n > 0) raw = withExercises(vol, n, raw)
    write(path.join(dir, file), transformMarkdown(raw))
  }

  const solutionItems = splitSolutions(vol, dir)
  const summary = vol.groups.map((g) => {
    const list = g.items.map((it) => {
      if (it.link === `/${vol.key}/solutions`) {
        it.link += '/'
        g.collapsed = true
        g.items.push(...solutionItems)
      }
      const n = Number(it.text.match(/^第\s*(\d+)\s*章/)?.[1])
      const more = n ? `　[题解](${solutionItems[n-1].link})` : ''
      return `- [${it.text}](${it.link})${more}`
    })
    return `## ${g.text}\n\n${list.join('\n')}`
  }).join('\n\n')
  const count = vol.chapters.length
  write(path.join(dir, 'index.md'), `${baseImport}
# ${nav.text}

> ${vol.subtitle}<br>
> ${count} 章 · ${6*count} 题　/　${vol.lang}

[从第一章读起](${vol.chapters[0].link})　·　[习题全解](/${vol.key}/solutions/)　·　[名词索引](/${vol.key}/app-d-index)　·　[原典清单](/${vol.key}/manifest)

${summary}

## 本卷 PDF

${pdfLinks(vol.key, vol.pdfs)}

[查看合订本和其他分卷](/guide/downloads)
`)
}

const routes = [
  ['代数与算法', '怎样把对称性变成计数方法？', '从群作用与轨道出发，把置换分解对应到生成函数，再把有限域乘法用于快速卷积。', [[1, 2], [3, 2], [5, 1], [3, 7], [5, 17]]],
  ['几何与离散化', '曲面上的方程怎样变成矩阵？', '从切空间、外微分读到弱导数，比较离散外微分与有限元各自保留的结构。', [[4, 1], [4, 3], [2, 15], [4, 20], [6, 9]]],
  ['概率与计算', '随机游走何时接近平稳？', '比较谱隙、混合速度与采样误差，再用数值积分中的实验检验估计量的波动。', [[2, 19], [2, 20], [5, 6], [6, 16], [6, 10]]]
]

function syncGuides(sidebar, books) {
  const dir = path.join(DOCS_DIR, 'guide')
  ensureDir(dir)
  const sources = [
    ['PREFACE', 'preface', '总前言'],
    ['ROADMAP', 'roadmap', '全书总纲与依赖图'],
    ['SOURCES', 'sources', '原典参考书目'],
    ['STYLE_GUIDE', 'style-guide', '编写与排版规范']
  ]
  for (const [name, slug] of sources) {
    let raw = read(path.join(REPO_ROOT, name + '.md'))
    for (const [src, out] of sources) raw = raw.replaceAll(`](./${src}.md)`, `](/guide/${out})`)
    for (const vol of VOLUMES) {
      raw = raw.replaceAll(`./volumes/${vol.dir}/sources/MANIFEST.md`, `/${vol.key}/manifest`)
    }
    write(path.join(dir, slug + '.md'), transformMarkdown(raw))
  }
  sidebar['/guide/'] = [
    { text: '阅读指南', items: [
      { text: '总前言', link: '/guide/preface' },
      { text: '跨卷阅读路线', link: '/guide/routes' },
      { text: '术语索引', link: '/guide/terms' },
      { text: 'PDF 下载', link: '/guide/downloads' },
      ...sources.slice(1).map(([, slug, text]) => ({ text, link: `/guide/${slug}` }))
    ] },
    { text: '分卷阅读', items: VOLUMES.map((v) => ({ text: `${v.num}《${v.name}》`, link: `/${v.key}/` })) }
  ]

  write(path.join(dir, 'routes.md'), '# 跨卷阅读路线\n\n' + routes.map(([area, question, intro, stops]) => {
    const list = stops.map(([v, n]) => {
      const ch = chapters.get(`vol${v}/${n}`)
      return `1. [${VOLUMES[v-1].num} · ${ch.text}](${ch.link})`
    })
    return `## ${area}\n\n**${question}** ${intro}\n\n${list.join('\n')}`
  }).join('\n\n'))
  write(path.join(dir, 'downloads.md'), `${baseImport}
# PDF 下载

若希望在一个文件里对照题解，请下载 **超级数学 · 含习题全解**，点击各章的“本章习题”即可跳到对应解答。若希望分屏阅读，请将主书和习题全解放在同一目录，保留原文件名，使用支持跨文件跳转的 PDF 阅读器。

## 全书合订本

${pdfLinks('book', books)}

${VOLUMES.map((v) => `## ${v.num} · ${v.name}\n\n${pdfLinks(v.key, v.pdfs)}\n\n[在线阅读](/${v.key}/)`).join('\n\n')}
`)

  write(path.join(dir, 'terms.json'), JSON.stringify(terms))
  write(path.join(dir, 'terms.md'), `---
outline: false
---

<script setup>
import TermFinder from '../../.vitepress/theme/TermFinder.vue'
import entries from './terms.json'
</script>

# 术语索引

按中文、英文或符号查找。每个词条都链接到对应分卷的收录章节。

<TermFinder :entries="entries" />
`)
}

function home(books) {
  const volumes = VOLUMES.map((v) => ({
    key: v.key, name: v.name, num: v.num, subtitle: v.subtitle,
    count: v.chapters.length, first: v.chapters[0].link, lang: v.lang
  }))
  const downloads = books.map((f) => ({ name: f, href: pdfUrl('book', f) }))
  write(path.join(DOCS_DIR, 'library.json'), JSON.stringify({ volumes, downloads, count: chapters.size, terms: terms.length }))
  write(path.join(DOCS_DIR, 'index.md'), `---
layout: page
title: 超级数学
---

<script setup>
import LibraryHome from '../.vitepress/theme/LibraryHome.vue'
import library from './library.json'
</script>

<LibraryHome v-bind="library" />
`)
}

function main() {
  loadCatalog()
  fs.rmSync(DOCS_DIR, { recursive: true, force: true })
  ensureDir(DOCS_DIR)
  ensureDir(path.join(DOCS_DIR, 'public'))
  fs.copyFileSync(path.join(SITE_ROOT, '.vitepress/theme/favicon.svg'), path.join(DOCS_DIR, 'public/favicon.svg'))
  const sidebar = {}
  const books = copyBookPdfs()
  for (const vol of VOLUMES) syncVolume(vol, sidebar)
  syncGuides(sidebar, books)
  home(books)
  write(SIDEBAR_OUT, JSON.stringify(sidebar, null, 2) + '\n')
  console.log(`[sync-docs] ${chapters.size} 章，${chapters.size * 6} 题与解答，${terms.length} 条术语，${crossLinks} 处跨卷链接`)
}

main()
