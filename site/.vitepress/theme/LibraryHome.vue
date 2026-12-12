<script setup lang="ts">
import { withBase } from 'vitepress'

defineProps<{
  volumes: { key: string, num: string, name: string, subtitle: string, lang: string, count: number, first: string }[]
  downloads: { name: string, href: string }[]
  count: number
  terms: number
}>()
</script>

<template>
  <main class="library">
    <header class="cover">
      <div class="intro">
        <p class="eyebrow">Super Math &nbsp; / &nbsp; 六卷本</p>
        <h1>超级数学</h1>
        <p class="intro-text">沿着同一个数学问题，从定义读到证明，再用程序检验结论。</p>
        <div class="actions">
          <a class="start" :href="withBase('/guide/preface')">阅读总前言&nbsp; →</a>
          <a :href="withBase('/guide/routes')">按主题选读</a>
          <a :href="withBase('/guide/downloads')">下载 PDF</a>
        </div>
      </div>
      <svg aria-hidden="true" class="figure" viewBox="-206 -152 412 304" fill="none" stroke="currentColor">
        <g opacity=".36" stroke-width=".65">
          <path d="M-192 0H192M0-150V150" stroke-dasharray="3 4" />
          <circle r="131" />
          <circle r="96" />
          <circle r="60" />
        </g>
        <g transform="rotate(-22)">
          <ellipse v-for="i in 30" :key="i" rx="153" ry="63" :transform="`rotate(${2*i-30})`" stroke-width=".95"/>
          <ellipse rx="153" ry="63" stroke="var(--accent)" stroke-width="2.5" />
          <circle cx="153" cy="0" r="5.5" fill="var(--accent)" stroke="var(--vp-c-bg)" />
          <circle cx="-153" cy="0" r="4.5" fill="var(--accent)" stroke="var(--vp-c-bg)" />
        </g>
      </svg>
    </header>

    <section class="shelf" aria-labelledby="catalog">
      <div class="section-bar">
        <h2 id="catalog">分卷阅读</h2>
        <span>{{ count }} 章　/　{{ count * 6 }} 题全解</span>
      </div>
      <div class="volumes">
        <article v-for="v in volumes" :key="v.key">
          <a class="volume" :href="withBase('/' + v.key + '/')">
            <div class="folio"><span>{{ v.num }}</span><span>{{ v.count }} 章</span></div>
            <h3>{{ v.name }}<span aria-hidden="true">↗</span></h3>
            <p>{{ v.subtitle }}</p>
          </a>
          <div class="tools">
            <a :href="withBase(v.first)" :aria-label="v.name+'第一章'">第一章</a>
            <a :href="withBase('/'+v.key+'/solutions/')" :aria-label="v.name+'习题全解'">习题全解</a>
            <span>{{ v.lang }}</span>
          </div>
        </article>
      </div>
    </section>

    <section class="reference" aria-labelledby="resources">
      <div class="section-bar">
        <h2 id="resources">查阅与下载</h2>
        <a :href="withBase('/guide/downloads')">全部分卷 PDF →</a>
      </div>
      <div class="resources">
        <a :href="withBase('/guide/terms')">术语索引 · {{ terms }} 条</a>
        <a :href="withBase('/guide/roadmap')">总纲与依赖图</a>
        <a :href="withBase('/guide/sources')">原典参考书目</a>
        <a v-for="book in downloads" :key="book.href" :href="withBase(book.href)" download>
          {{ book.name.replace('超级数学','合订本').replace('_',' · ').replace('.pdf','') }} ↓
        </a>
      </div>
    </section>
  </main>
</template>

<style scoped>
.library {
  --ink: #16345c;
  --accent: #0d7167;
  --serif: "Noto Serif CJK SC", "Songti SC", "STSong", "SimSun", serif;
  max-width: 1160px;
  padding: 0 40px 72px;
  margin: 0 auto;
}
.dark .library { --ink: #dbe6fa; --accent: #83d9c9 }
.cover, .actions, .folio, .tools, .section-bar, .resources {
  display: flex;
  align-items: center;
  justify-content: space-between;
}
.cover { padding: 44px 0 50px; position: relative }
.eyebrow, .folio {
  color: var(--accent);
  font-size: 13px;
  font-weight: 650;
  letter-spacing: .12em;
  text-transform: uppercase;
}
h1, h2, h3 { color: var(--ink); font-family: var(--serif); font-weight: 700 }
h1 { font-size: clamp(52px, 7vw, 88px); line-height: 1.2; margin: 14px 0; letter-spacing: .06em }
.intro-text { max-width: 21em; text-wrap: pretty; font-size: 18px; line-height: 1.85; color: var(--vp-c-text-2) }
.actions { justify-content: flex-start; flex-wrap: wrap; gap: 22px; margin-top: 24px }
a { font-weight: 550; color: var(--ink); font-size: 14px }
a:hover, a:focus-visible, .volume:hover h3 { color: var(--accent) }
.start { background: var(--ink); color: var(--vp-c-bg); padding: 10px 20px; border-radius: 4px }
.start:hover, .start:focus-visible { background: var(--accent); color: var(--vp-c-bg) }
.figure { width: 42%; max-height: 332px; color: var(--ink) }
.section-bar { padding: 18px 0; border-top: 2px solid var(--ink) }
.section-bar span, .folio span + span, .tools span { color: var(--vp-c-text-2); font-size: 13px; font-weight: 450; letter-spacing: 0 }
h2 { font-size: 22px }
.volumes { display: grid; grid-template-columns: repeat(3,minmax(0,1fr)); gap: 18px }
article { background: var(--vp-c-bg-soft); padding: 0 22px; border-radius: 6px }
.volume { display: block; padding: 18px 0 }
h3 { display: flex; justify-content: space-between; font-size: 26px; line-height: 1.4; margin: 12px 0 5px }
h3 span { color: var(--accent); font-family: var(--vp-font-family-base); font-size: 20px; font-weight: 400 }
.volume p { font-size: 14px; color: var(--vp-c-text-2); font-weight: 400 }
.tools { border-top: 1px solid var(--vp-c-divider); padding: 12px 0; gap: 12px; flex-wrap: wrap }
.tools a { font-size: 13px; color: var(--accent) }
.tools span { margin-left: auto; font-size: 12px }
.reference { margin-top: 48px }
.resources { flex-wrap: wrap; gap: 16px }
.resources a, .actions a:not(.start), .tools a { text-decoration: underline; text-underline-offset: 5px; text-decoration-color: var(--vp-c-divider) }
.resources a:hover, .actions a:hover, .tools a:hover { text-decoration-color: currentColor }
@media (max-width: 1023px) {
  .volumes { grid-template-columns: repeat(2,minmax(0,1fr)) }
}
@media (max-width: 720px) {
  .library { padding: 0 22px 60px }
  .cover { padding: 40px 0 34px }
  .figure { position: absolute; top: 18px; right: -8px; width: 110px; z-index: -1; opacity: .85 }
  .volumes { grid-template-columns: 1fr; gap: 12px }
  .intro-text { font-size: 16px }
  .actions { gap: 16px }
  .start { padding: 9px 14px }
  .resources { justify-content: flex-start }
  .section-bar { flex-wrap: wrap; gap: 12px }
}
@media (max-width: 390px) {
  .figure { width: 80px }
  .actions { gap: 10px }
  .actions a { font-size: 13px }
  h1 { font-size: 46px }
}
</style>
