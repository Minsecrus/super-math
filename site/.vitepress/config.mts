import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'
import { defineConfig } from 'vitepress'
import container from 'markdown-it-container'
import { tex } from '@mdit/plugin-tex'

const __dirname = path.dirname(fileURLToPath(import.meta.url))
const sidebarPath = path.join(__dirname, 'sidebar.generated.json')

const sidebar = fs.existsSync(sidebarPath)
  ? JSON.parse(fs.readFileSync(sidebarPath, 'utf-8'))
  : {}

function registerCustomContainer(md: any, name: string, defaultTitle: string) {
  md.use(container, name, {
    render(tokens: any[], idx: number, _opts: unknown, env: any) {
      const token = tokens[idx]
      const info = token.info.trim().slice(name.length).trim()
      if (token.nesting === 1) {
        const title = md.renderInline(info || defaultTitle, { references: env.references })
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
  description: '《超级数学》六卷本，范畴论、分析学、代数学、几何学、计算理论与计算数学',
  base: '/super-math/',
  cleanUrls: true,
  // 长章节的公式和图表按需加载，目录上的链接不预取整卷。
  router: { prefetchLinks: false },
  // docs 由分卷源文件生成，缺失的章节必须在发布前暴露。
  ignoreDeadLinks: false,
  lastUpdated: false,

  head: [
    ['meta', { name: 'theme-color', content: '#16345c' }],
    ['link', { rel: 'icon', type: 'image/svg+xml', href: '/super-math/favicon.svg' }]
  ],

  markdown: {
    config: (md) => {
      // 分卷程序均使用围栏。避免把行间公式后缩进四格的正文误认成程序。
      md.disable('code')
      // 保持公式源串紧凑，避免将十万余个 KaTeX DOM 树分别编入 Vue 页面。
      // 传入转义后的 JS 字符串字面量，只有受限的 KaTeX 输出会写入 v-html。
      md.use(tex, {
        delimiters: 'dollars',
        render(source: string, display: boolean) {
          const tag = display ? 'div' : 'span'
          const css = display ? 'sm-math-block' : 'sm-math-inline'
          const literal = md.utils.escapeHtml(JSON.stringify(source))
          return `<${tag} class="${css}" v-html="$bookMath(${literal},${display})"></${tag}>` + (display ? '\n' : '')
        }
      })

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
      { text: '总前言', link: '/guide/preface' },
      {
        text: '分卷阅读',
        activeMatch: '^/vol',
        items: Object.entries(sidebar)
          .filter(([link]) => link.startsWith('/vol'))
          .map(([link, entries]: [string, any]) => ({ text: entries[0].text, link }))
      },
      { text: '术语索引', link: '/guide/terms' },
      { text: 'PDF 下载', link: '/guide/downloads' },
      {
        text: '阅读指南',
        items: [
          { text: '跨卷阅读路线', link: '/guide/routes' },
          { text: '章节总纲与依赖图', link: '/guide/roadmap' },
          { text: '原典参考书目', link: '/guide/sources' },
          { text: '编写与排版规范', link: '/guide/style-guide' }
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
        // 详细预览会在独立的空 Vue 应用中重绘长章节，无法访问数学渲染器。
        detailedView: false,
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
    returnToTopLabel: '返回顶部',
    sidebarMenuLabel: '目录',
    darkModeSwitchLabel: '外观主题'
  }
})
