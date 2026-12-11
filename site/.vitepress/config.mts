import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'
import { defineConfig } from 'vitepress'
import container from 'markdown-it-container'
import { katex } from '@mdit/plugin-katex'

const __dirname = path.dirname(fileURLToPath(import.meta.url))
const sidebarPath = path.join(__dirname, 'sidebar.generated.json')

const sidebar = fs.existsSync(sidebarPath)
  ? JSON.parse(fs.readFileSync(sidebarPath, 'utf-8'))
  : {}

const KATEX_MACROS: Record<string, string> = {
  '\\cat': '\\mathcal{#1}',
  '\\Set': '\\mathbf{Set}',
  '\\FinSet': '\\mathbf{FinSet}',
  '\\Grp': '\\mathbf{Grp}',
  '\\Ab': '\\mathbf{Ab}',
  '\\Mon': '\\mathbf{Mon}',
  '\\Ring': '\\mathbf{Ring}',
  '\\CRing': '\\mathbf{CRing}',
  '\\Vect': '\\mathbf{Vect}',
  '\\FdVect': '\\mathbf{FdVect}',
  '\\Mat': '\\mathbf{Mat}',
  '\\Mod': '\\mathbf{Mod}',
  '\\Top': '\\mathbf{Top}',
  '\\Met': '\\mathbf{Met}',
  '\\Pos': '\\mathbf{Pos}',
  '\\Preord': '\\mathbf{Preord}',
  '\\Cat': '\\mathbf{Cat}',
  '\\Hask': '\\mathbf{Hask}',
  '\\Type': '\\mathbf{Type}',
  '\\Rel': '\\mathbf{Rel}',
  '\\Sh': '\\mathbf{Sh}',
  '\\Grph': '\\mathbf{Grph}',
  '\\Ch': '\\mathbf{Ch}',
  '\\Ord': '\\mathbf{Ord}',
  '\\SVect': '\\mathbf{SVect}',
  '\\Poly': '\\mathbf{Poly}',
  '\\Prof': '\\mathbf{Prof}',
  '\\Span': '\\mathbf{Span}',
  '\\Cospan': '\\mathbf{Cospan}',
  '\\sSet': '\\mathbf{sSet}',
  '\\Fib': '\\mathbf{Fib}',
  '\\Bimod': '\\mathbf{Bimod}',
  '\\Ho': '\\operatorname{Ho}',
  '\\Alg': '\\operatorname{Alg}',
  '\\Coalg': '\\operatorname{Coalg}',
  '\\Tr': '\\operatorname{Tr}',
  '\\Cone': '\\operatorname{Cone}',
  '\\Hom': '\\operatorname{Hom}',
  '\\Obj': '\\operatorname{Ob}',
  '\\Mor': '\\operatorname{Mor}',
  '\\Fun': '\\operatorname{Fun}',
  '\\Nat': '\\operatorname{Nat}',
  '\\End': '\\operatorname{End}',
  '\\Aut': '\\operatorname{Aut}',
  '\\Ker': '\\operatorname{ker}',
  '\\Coker': '\\operatorname{coker}',
  '\\Img': '\\operatorname{im}',
  '\\Coim': '\\operatorname{coim}',
  '\\Colim': '\\operatorname{colim}',
  '\\Lan': '\\operatorname{Lan}',
  '\\Ran': '\\operatorname{Ran}',
  '\\Sub': '\\operatorname{Sub}',
  '\\dom': '\\operatorname{dom}',
  '\\cod': '\\operatorname{cod}',
  '\\ev': '\\operatorname{ev}',
  '\\curry': '\\operatorname{curry}',
  '\\uncurry': '\\operatorname{uncurry}',
  '\\yon': '\\mathbf{y}',
  '\\op': '^{\\mathrm{op}}',
  '\\id': '\\mathrm{id}',
  '\\adj': '\\dashv',
  '\\iso': '\\cong',
  '\\eqv': '\\simeq',
  '\\N': '\\mathbb{N}',
  '\\Z': '\\mathbb{Z}',
  '\\Q': '\\mathbb{Q}',
  '\\R': '\\mathbb{R}',
  '\\C': '\\mathbb{C}',
  '\\T': '\\mathbb{T}',
  '\\K': '\\mathbb{K}',
  '\\E': '\\mathbb{E}',
  '\\Prob': '\\mathbb{P}',
  '\\Var': '\\operatorname{Var}',
  '\\Cov': '\\operatorname{Cov}',
  '\\supp': '\\operatorname{supp}',
  '\\esssup': '\\operatorname*{ess\\,sup}',
  '\\WF': '\\operatorname{WF}',
  '\\Loc': '\\mathrm{loc}',
  '\\dd': '\\mathrm{d}',
  '\\diam': '\\operatorname{diam}',
  '\\dist': '\\operatorname{dist}',
  '\\osc': '\\operatorname{osc}',
  '\\cl': '\\operatorname{cl}',
  '\\intr': '\\operatorname{int}',
  '\\Lip': '\\operatorname{Lip}',
  '\\BV': '\\mathrm{BV}',
  '\\BMO': '\\mathrm{BMO}',
  '\\Sch': '\\mathcal{S}',
  '\\cHaus': '\\mathbf{cHaus}',
  '\\Unif': '\\mathbf{Unif}',
  '\\Ban': '\\mathbf{Ban}',
  '\\Hilb': '\\mathbf{Hilb}',
  '\\fint': '\\overline{\\int}',
  '\\Subset': '\\subset\\subset',
  '\\F': '\\mathbb{F}',
  '\\A': '\\mathbb{A}',
  '\\PP': '\\mathbb{P}',
  '\\Gm': '\\mathbb{G}_m',
  '\\Ga': '\\mathbb{G}_a',
  '\\Qbar': '\\overline{\\mathbb{Q}}',
  '\\OO': '\\mathcal{O}',
  '\\fa': '\\mathfrak{a}',
  '\\fb': '\\mathfrak{b}',
  '\\fg': '\\mathfrak{g}',
  '\\fh': '\\mathfrak{h}',
  '\\fn': '\\mathfrak{n}',
  '\\ft': '\\mathfrak{t}',
  '\\fm': '\\mathfrak{m}',
  '\\fp': '\\mathfrak{p}',
  '\\fq': '\\mathfrak{q}',
  '\\fP': '\\mathfrak{P}',
  '\\fsl': '\\mathfrak{sl}',
  '\\fgl': '\\mathfrak{gl}',
  '\\fso': '\\mathfrak{so}',
  '\\fsp': '\\mathfrak{sp}',
  '\\GL': '\\mathrm{GL}',
  '\\SL': '\\mathrm{SL}',
  '\\PGL': '\\mathrm{PGL}',
  '\\PSL': '\\mathrm{PSL}',
  '\\SO': '\\mathrm{SO}',
  '\\SU': '\\mathrm{SU}',
  '\\Sp': '\\mathrm{Sp}',
  '\\Orth': '\\mathrm{O}',
  '\\Spin': '\\mathrm{Spin}',
  '\\Gal': '\\operatorname{Gal}',
  '\\Stab': '\\operatorname{Stab}',
  '\\Syl': '\\operatorname{Syl}',
  '\\Inn': '\\operatorname{Inn}',
  '\\Out': '\\operatorname{Out}',
  '\\Ind': '\\operatorname{Ind}',
  '\\Res': '\\operatorname{Res}',
  '\\Irr': '\\operatorname{Irr}',
  '\\sgn': '\\operatorname{sgn}',
  '\\Frob': '\\operatorname{Frob}',
  '\\Rep': '\\mathbf{Rep}',
  '\\tr': '\\operatorname{tr}',
  '\\Tr': '\\operatorname{Tr}',
  '\\Nm': '\\operatorname{N}',
  '\\rank': '\\operatorname{rank}',
  '\\disc': '\\operatorname{disc}',
  '\\Sym': '\\operatorname{Sym}',
  '\\Cliff': '\\operatorname{C\\ell}',
  '\\Char': '\\operatorname{char}',
  '\\Frac': '\\operatorname{Frac}',
  '\\Ann': '\\operatorname{Ann}',
  '\\rad': '\\operatorname{rad}',
  '\\nil': '\\operatorname{nil}',
  '\\Tor': '\\operatorname{Tor}',
  '\\Ext': '\\operatorname{Ext}',
  '\\Der': '\\operatorname{Der}',
  '\\HH': '\\mathit{HH}',
  '\\pd': '\\operatorname{pd}',
  '\\gldim': '\\operatorname{gl.dim}',
  '\\Depth': '\\operatorname{depth}',
  '\\htt': '\\operatorname{ht}',
  '\\Ass': '\\operatorname{Ass}',
  '\\Supp': '\\operatorname{Supp}',
  '\\gr': '\\operatorname{gr}',
  '\\lcm': '\\operatorname{lcm}',
  '\\Lcot': '\\mathbb{L}',
  '\\Br': '\\operatorname{Br}',
  '\\Spec': '\\operatorname{Spec}',
  '\\Specm': '\\operatorname{Specm}',
  '\\Proj': '\\operatorname{Proj}',
  '\\Cl': '\\operatorname{Cl}',
  '\\Pic': '\\operatorname{Pic}',
  '\\Div': '\\operatorname{Div}',
  '\\divv': '\\operatorname{div}',
  '\\ord': '\\operatorname{ord}',
  '\\Gr': '\\operatorname{Gr}',
  '\\Bl': '\\operatorname{Bl}',
  '\\sHom': '\\mathcal{H}\\!\\mathit{om}',
  '\\et': '\\text{ét}',
  '\\Lie': '\\operatorname{Lie}',
  '\\ad': '\\operatorname{ad}',
  '\\Ad': '\\operatorname{Ad}',
  '\\LT': '\\operatorname{LT}',
  '\\LM': '\\operatorname{LM}',
  '\\LC': '\\operatorname{LC}',
  '\\multideg': '\\operatorname{multideg}',
  '\\Alg': '\\mathbf{Alg}',
  '\\CAlg': '\\mathbf{CAlg}',
  '\\Schm': '\\mathbf{Sch}',
  '\\Coh': '\\mathbf{Coh}',
  '\\QCoh': '\\mathbf{QCoh}',
  '\\into': '\\hookrightarrow',
  '\\onto': '\\twoheadrightarrow',
  '\\xlongequal': '\\overset{#1}{=}',
  '\\qedhere': ''
}

function registerCustomContainer(md: any, name: string, defaultTitle: string) {
  md.use(container, name, {
    render(tokens: any[], idx: number) {
      const token = tokens[idx]
      const info = token.info.trim().slice(name.length).trim()
      if (token.nesting === 1) {
        const title = md.utils.escapeHtml(info || defaultTitle)
        return `<div class="${name} custom-block"><p class="custom-block-title">${title}</p>\n`
      }
      return '</div>\n'
    }
  })
}

export default defineConfig({
  srcDir: './docs',
  lang: 'zh-CN',
  title: '超级数学',
  description: '《超级数学》六卷合订蓝本：范畴论、分析学、代数学、几何学、计算理论与计算数学',
  base: '/super-math/',
  cleanUrls: true,
  lastUpdated: true,
  ignoreDeadLinks: true,

  head: [
    ['meta', { name: 'theme-color', content: '#16345c' }]
  ],

  markdown: {
    config: (md) => {
      // 使用 KaTeX 渲染公式，并在外层加 v-pre 避免 Vue 模板编译器遍历巨量数学 DOM 节点
      md.use(katex, {
        delimiters: 'dollars',
        output: 'html',
        throwOnError: false,
        strict: false,
        macros: KATEX_MACROS
      })

      for (const ruleName of ['math_inline', 'math_block']) {
        const orig = md.renderer.rules[ruleName]
        if (orig) {
          md.renderer.rules[ruleName] = (tokens, idx, options, env, self) => {
            const html = orig(tokens, idx, options, env, self)
            return ruleName === 'math_block'
              ? `<div class="sm-math-block" v-pre>${html}</div>\n`
              : `<span class="sm-math-inline" v-pre>${html}</span>`
          }
        }
      }

      registerCustomContainer(md, 'important', '核心定理')

      const defaultFence = md.renderer.rules.fence!
      md.renderer.rules.fence = (tokens, idx, options, env, self) => {
        const token = tokens[idx]
        if (token.info.trim() === 'mermaid') {
          const encoded = encodeURIComponent(token.content.trim())
          return `<MermaidDiagram code="${encoded}" />\n`
        }
        return defaultFence(tokens, idx, options, env, self)
      }
    }
  },

  themeConfig: {
    siteTitle: '超级数学 · Super Math',
    outline: {
      level: [2, 3],
      label: '本页目录'
    },
    nav: [
      { text: '首页', link: '/' },
      {
        text: '全书统筹',
        items: [
          { text: '总前言', link: '/guide/preface' },
          { text: '六卷蓝图与依赖图', link: '/guide/roadmap' },
          { text: '全六卷原典总库', link: '/guide/sources' },
          { text: '写作与排版规范', link: '/guide/style-guide' }
        ]
      },
      { text: '第一卷·范畴论', link: '/vol1/' },
      { text: '第二卷·分析学', link: '/vol2/' },
      { text: '第三卷·代数学', link: '/vol3/' },
      { text: '第四卷·几何学', link: '/vol4/' },
      {
        text: '后两卷蓝本',
        items: [
          { text: '第五卷·超级计算理论', link: '/vol5/' },
          { text: '第六卷·超级计算数学', link: '/vol6/' }
        ]
      }
    ],
    sidebar,
    socialLinks: [
      { icon: 'github', link: 'https://github.com/Minsecrus/super-math' }
    ],
    search: {
      provider: 'local',
      options: {
        translations: {
          button: {
            buttonText: '搜索全书',
            buttonAriaLabel: '搜索全书'
          },
          modal: {
            noResultsText: '未找到相关内容',
            resetButtonTitle: '清空查询',
            footer: {
              selectText: '选择',
              navigateText: '切换',
              closeText: '关闭'
            }
          }
        }
      }
    },
    docFooter: {
      prev: '上一节',
      next: '下一节'
    },
    lastUpdated: {
      text: '最后更新'
    },
    returnToTopLabel: '返回顶部',
    sidebarMenuLabel: '目录',
    darkModeSwitchLabel: '外观主题'
  }
})
