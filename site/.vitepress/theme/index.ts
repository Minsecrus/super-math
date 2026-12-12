import DefaultTheme from 'vitepress/theme'
import type { Theme } from 'vitepress'
import 'katex/dist/katex.min.css'
import MermaidDiagram from './MermaidDiagram.vue'
import { renderMath } from './math'
import './custom.css'

export default {
  extends: DefaultTheme,
  enhanceApp({ app }) {
    app.component('MermaidDiagram', MermaidDiagram)
    app.config.globalProperties.$bookMath = renderMath
  }
} satisfies Theme
