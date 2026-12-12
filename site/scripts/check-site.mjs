#!/usr/bin/env node
// 检查发布后的实际 HTML。VitePress 内建检查不覆盖 PDF、动态路径与页内锚点。
import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const dist = fileURLToPath(new URL('../.vitepress/dist/', import.meta.url))
const root = new URL('https://minsecrus.github.io/super-math/')
const read = (file) => fs.readFileSync(path.join(dist, file), 'utf8')
const ids = new Map()
const links = []
const pairs = new Map()
const errors = []
const pdfs = new Set()
let math = 0
let answers = 0
let exercises = 0

function collect(dir) {
  for (const entry of fs.readdirSync(path.join(dist, dir), { withFileTypes: true })) {
    const file = path.posix.join(dir, entry.name)
    if (entry.isDirectory()) collect(file)
    if (!file.endsWith('.html')) continue
    const html = read(file)
    // Vue SSR 有时只记录组件异常并继续构建。逐页检查实际正文和标题。
    if (file !== '404.html' && !html.includes('<h1')) errors.push(`${file} 缺少页面标题`)
    if (/katex-error|@@SM_(?:MATH|CODE|ICODE)_\d+@@|\\IfFileExists\{chapters/.test(html)) {
      errors.push(`${file} 仍有渲染错误或未展开的标记`)
    }
    math += (html.match(/class="katex"/g) || []).length
    ids.set(file, new Set([...html.matchAll(/\sid="([^"]+)"/g)].map((m) => m[1])))
    for (const [, href] of html.matchAll(/<a\s[^>]*?\bhref="([^"]+)"/g)) {
      if (/^(?:[a-z]+:|\/\/)/i.test(href)) continue
      links.push({ file, href })
    }
  }
}

collect('')
for (const { file, href } of links) {
  const url = new URL(href, new URL(file, root))
  const fail = (reason) => errors.push(`${file} → ${href}（${reason}）`)
  if (!url.pathname.startsWith(root.pathname)) {
    fail('路径缺少 Pages 前缀')
    continue
  }
  let target = decodeURIComponent(url.pathname.slice(root.pathname.length))
  if (!target || target.endsWith('/')) target += 'index.html'
  if (target.endsWith('.pdf')) {
    if (!pdfs.has(target)) {
      const pdf = fs.readFileSync(path.join(dist, target))
      if (!pdf.subarray(0, 5).equals(Buffer.from('%PDF-'))) fail('PDF 文件损坏')
      pdfs.add(target)
    }
    continue
  }
  if (!target.endsWith('.html')) target += '.html'
  const anchors = ids.get(target)
  const hash = decodeURIComponent(url.hash.slice(1))
  if (!anchors) fail('页面不存在')
  else if (hash && !anchors.has(hash)) fail('锚点不存在')
  if (target !== file && /^(?:answer|exercise)-\d+$/.test(hash)) {
    const pair = `${file}→${target}#${hash}`
    pairs.set(pair, (pairs.get(pair) || 0) + 1)
  }
  if (target !== file && /^answer-\d+$/.test(hash)) answers++
  if (target !== file && /^exercise-\d+$/.test(hash)) exercises++
}

const chapters = [...ids.keys()].filter((file) => /^vol\d\/(?!00)\d\d-.*\.html$/.test(file))
for (const file of chapters) {
  const [, vol, n] = file.match(/^(vol\d)\/(\d\d)-/)
  const solution = `${vol}/solutions/ch${n}.html`
  for (let i = 1; i <= 6; i++) {
    if (pairs.get(`${file}→${solution}#answer-${i}`) !== 1 ||
        pairs.get(`${solution}→${file}#exercise-${i}`) !== 1) {
      errors.push(`${file} 与 ${solution} 缺少第 ${i} 题或解答`)
    }
  }
}
if (chapters.length !== 119 || answers !== 6 * chapters.length || exercises !== answers) {
  errors.push(`${chapters.length} 章与 ${answers} 条解答链接、${exercises} 条习题链接不匹配`)
}
// 站点同步从现有文件生成下载列表，须另外检查整册缺失的情况。
for (const name of ['超级数学', '超级数学_习题全解', '超级数学_含习题全解']) {
  const file = 'pdfs/book/' + name + '.pdf'
  if (!pdfs.has(file)) errors.push('缺少合订本下载入口 ' + file)
}
for (let i = 1; i <= 6; i++) {
  const files = [...pdfs].filter((f) => f.startsWith('pdfs/vol' + i + '/'))
  const main = files.find((f) => !f.includes('_'))
  if (!main || !files.includes(main.replace(/\.pdf$/, '_习题全解.pdf'))) {
    errors.push('卷 ' + i + ' 缺少主书或习题全解的下载入口')
  }
}
if (errors.length) {
  console.error(errors.slice(0, 30).join('\n'))
  throw new Error(`发布检查发现 ${errors.length} 处错误`)
}
console.log(`[check-site] ${ids.size} 页，${links.length} 个站内链接，${pdfs.size} 份 PDF，${math} 个公式，${exercises} 组习题与解答双向链接`)
