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
const images = []
const pairs = new Map()
const errors = []
const pdfs = new Set()
const svgs = new Set()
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
    if (/katex-error|@@SM_(?:MATH|CODE|ICODE)_\d+@@|\\IfFileExists\{chapters|本处矢量示意图详见配套 PDF 版本/.test(html)) {
      errors.push(`${file} 仍有渲染错误、占位提示或未展开的标记`)
    }
    math += (html.match(/class="katex"/g) || []).length
    ids.set(file, new Set([...html.matchAll(/\sid="([^"]+)"/g)].map((m) => m[1])))
    for (const [, href] of html.matchAll(/<a\s[^>]*?\bhref="([^"]+)"/g)) {
      if (/^(?:[a-z]+:|\/\/)/i.test(href)) continue
      links.push({ file, href })
    }
    for (const [, src] of html.matchAll(/<img\s[^>]*?\bsrc="([^"]+)"/g)) {
      if (/^(?:[a-z]+:|\/\/)/i.test(src)) continue
      images.push({ file, src })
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

for (const { file, src } of images) {
  const url = new URL(src, new URL(file, root))
  if (!url.pathname.startsWith(root.pathname)) {
    errors.push(`${file} → ${src}（图片路径缺少 Pages 前缀）`)
    continue
  }
  const target = decodeURIComponent(url.pathname.slice(root.pathname.length))
  const full = path.join(dist, target)
  if (!fs.existsSync(full)) {
    errors.push(`${file} → ${src}（图片文件不存在）`)
    continue
  }
  if (target.endsWith('.svg') && !svgs.has(target)) {
    const body = fs.readFileSync(full, 'utf8')
    if (!body.includes('<svg')) errors.push(`${file} → ${src}（SVG 文件损坏）`)
    svgs.add(target)
  }
}

const chapters = [...ids.keys()].filter((file) => /^vol\d{2}\/(?!00)\d\d-.*\.html$/.test(file))
const chSet = new Set(chapters)
// Verify every exercise link has a matching reverse link from its solution page and vice versa.
for (const [key, cnt] of pairs) {
  if (cnt !== 1) errors.push(`重复双向链接 ${key} (${cnt})`)
  const m = key.match(/^(vol\d{2})\/(\d\d)-.*\.html→\1\/solutions\/ch\2\.html#answer-(\d+)$/)
  if (m) {
    const [, vol, n, k] = m
    const src = key.split('→')[0]
    const sol = `${vol}/solutions/ch${n}.html`
    if (pairs.get(`${sol}→${src}#exercise-${k}`) !== 1) {
      errors.push(`${src} 与 ${sol} 缺少反向链接 exercise-${k}`)
    }
  }
  const m2 = key.match(/^(vol\d{2})\/solutions\/ch(\d\d)\.html→(\1\/\2-.*\.html)#exercise-(\d+)$/)
  if (m2) {
    const [, vol, n, src, k] = m2
    const sol = `${vol}/solutions/ch${n}.html`
    if (!chSet.has(src) || pairs.get(`${src}→${sol}#answer-${k}`) !== 1) {
      errors.push(`${sol} 与 ${src} 缺少正向链接 answer-${k}`)
    }
  }
}
if (chapters.length !== 209 || answers !== 1254 || exercises !== answers) {
  errors.push(`${chapters.length} 章与 ${answers} 条解答链接、${exercises} 条习题链接不匹配（预期 209 章、1254 对）`)
}
// 站点同步从现有文件生成下载列表，须另外检查整册缺失的情况。
for (const name of ['超级数学', '超级数学_习题全解', '超级数学_含习题全解']) {
  const file = 'pdfs/book/' + name + '.pdf'
  if (!pdfs.has(file)) errors.push('缺少合订本下载入口 ' + file)
}
for (const i of [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]) {
  const tag = String(i).padStart(2, '0')
  const files = [...pdfs].filter((f) => f.startsWith('pdfs/vol' + tag + '/'))
  const main = files.find((f) => !f.includes('_'))
  if (!main || !files.includes(main.replace(/\.pdf$/, '_习题全解.pdf'))) {
    errors.push('卷 ' + tag + ' 缺少主书或习题全解的下载入口')
  }
}
if (errors.length) {
  console.error(errors.slice(0, 30).join('\n'))
  throw new Error(`发布检查发现 ${errors.length} 处错误`)
}
console.log(`[check-site] ${ids.size} 页，${links.length} 个站内链接，${images.length} 处矢量图引用（${svgs.size} 份独立 SVG），${pdfs.size} 份 PDF，${math} 个公式，${exercises} 组习题与解答双向链接`)
