<script setup lang="ts">
import { withBase } from 'vitepress'

defineProps<{
  volumes: { key: string, num: string, name: string, subtitle: string }[]
}>()
</script>

<template>
  <main class="library">
    <header class="cover">
      <h1>超级数学</h1>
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

    <section class="shelf" aria-label="分卷阅读">
      <div class="volumes">
        <article v-for="v in volumes" :key="v.key">
          <a class="volume" :href="withBase('/' + v.key + '/')">
            <div class="folio"><span>{{ v.num }}</span></div>
            <h2>{{ v.name }}<span aria-hidden="true">↗</span></h2>
            <p>{{ v.subtitle }}</p>
          </a>
        </article>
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
.cover {
  display: flex;
  align-items: center;
  justify-content: space-between;
  padding: 40px 0 44px;
  position: relative;
}
.folio {
  color: var(--accent);
  font-size: 13px;
  font-weight: 650;
  letter-spacing: .12em;
}
h1, h2 { color: var(--ink); font-family: var(--serif); font-weight: 700 }
h1 { font-size: clamp(52px, 7vw, 88px); line-height: 1.2; margin: 0; letter-spacing: .06em }
a { font-weight: 550; color: var(--ink); font-size: 14px }
.volume:hover h2, .volume:focus-visible h2 { color: var(--accent) }
.figure { width: 40%; max-height: 280px; color: var(--ink) }
.shelf { border-top: 2px solid var(--ink); padding-top: 28px }
.volumes { display: grid; grid-template-columns: repeat(3,minmax(0,1fr)); gap: 18px }
article { background: var(--vp-c-bg-soft); border-radius: 6px }
.volume { display: block; padding: 20px 22px 22px }
h2 { display: flex; justify-content: space-between; font-size: 26px; line-height: 1.4; margin: 12px 0 6px }
h2 span { color: var(--accent); font-family: var(--vp-font-family-base); font-size: 20px; font-weight: 400 }
.volume p { font-size: 14px; color: var(--vp-c-text-2); font-weight: 400; margin: 0 }
@media (max-width: 1023px) {
  .volumes { grid-template-columns: repeat(2,minmax(0,1fr)) }
}
@media (max-width: 720px) {
  .library { padding: 0 22px 60px }
  .cover { padding: 36px 0 32px }
  .figure { position: absolute; top: 14px; right: -8px; width: 110px; z-index: -1; opacity: .85 }
  .volumes { grid-template-columns: 1fr; gap: 12px }
}
@media (max-width: 390px) {
  .figure { width: 80px }
  h1 { font-size: 46px }
}
</style>
