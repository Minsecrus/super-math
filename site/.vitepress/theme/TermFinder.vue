<script setup lang="ts">
import { computed, h, ref, watch } from 'vue'
import { withBase } from 'vitepress'
import { renderMath } from './math'

type Entry = { en: string, zh: string, volume: string, chapter: number, link: string }
const props = defineProps<{ entries: Entry[] }>()
const query = ref('')
const selected = ref('')
const page = ref(0)
const size = 40
const volumes = computed(() => [...new Set(props.entries.map((e) => e.volume))])
const normalize = (s: string) => s.toLowerCase().normalize('NFKD')
  .replace(/傅里叶|傅立叶/g, 'fourier').replace(/希尔伯特/g, 'hilbert').replace(/拉普拉斯/g, 'laplace')
  .replace(/\p{M}/gu, '').replace(/[\s\-–—$`\\{}]/g, '')

const sorted = computed(() => props.entries.map((entry) => ({
  ...entry, key: normalize(entry.en + ' ' + entry.zh)
})).sort((a, b) => a.key < b.key ? -1 : a.key > b.key ? 1 : 0))
const results = computed(() => {
  const term = normalize(query.value)
  return sorted.value.filter((e) =>
    (!selected.value || e.volume === selected.value) && e.key.includes(term))
})
const visible = computed(() => results.value.slice(page.value * size, (page.value + 1) * size))
watch([query, selected], () => { page.value = 0 })

function TermText({ value }: { value: string }) {
  return h('span', value.split(/(\$[^$]+\$|`[^`]+`)/g).map((s) => {
    if (s.startsWith('$')) return h('span', { innerHTML: renderMath(s.slice(1,-1), false) })
    if (s.startsWith('`')) return h('code', s.slice(1,-1))
    return s
  }))
}
</script>

<template>
  <div class="finder">
    <div class="filters">
      <input v-model="query" type="search" aria-label="检索英中术语" placeholder="如 伴随、Fourier、Gödel">
      <select v-model="selected" aria-label="按分卷筛选">
        <option value="">全部分卷</option>
        <option v-for="name in volumes" :key="name" :value="name">{{ name }}</option>
      </select>
    </div>
    <div class="toolbar">
      <span role="status">{{ results.length ? (page*size+1)+'–'+Math.min(results.length,(page+1)*size)+' / ' : '' }}{{ results.length }} 条</span>
      <button type="button" :disabled="page === 0" @click="page--">上页</button>
      <button type="button" :disabled="(page+1)*size >= results.length" @click="page++">下页</button>
    </div>
    <div v-if="!results.length">
      没有匹配的词条。
      <button type="button" @click="query = selected = ''">清除筛选</button>
    </div>
    <a v-for="entry in visible" :key="entry.link+entry.en" class="entry" :href="withBase(entry.link)">
      <TermText :value="entry.en" />
      <TermText :value="entry.zh" />
      <small>{{ entry.volume }} · 第 {{ entry.chapter }} 章 →</small>
    </a>
  </div>
</template>

<style scoped>
.finder { margin: 1.5rem 0 }
.filters { display: grid; grid-template-columns: minmax(0,1fr) auto; gap: 10px }
input, select, button {
  padding: 8px 12px;
  border: 1px solid var(--vp-c-divider);
  border-radius: 6px;
  background: var(--vp-c-bg-soft);
  color: var(--vp-c-text-1);
  font-size: 14px;
  min-width: 0;
}
select { appearance: auto }
input:focus, select:focus, button:focus-visible { outline: 2px solid var(--vp-c-brand-1) }
button:disabled { opacity: .48; cursor: default }
button:not(:disabled):hover { background-color: var(--vp-c-brand-soft) }
.toolbar { display: flex; gap: 10px; align-items: center; margin: 14px 0; font-size: 14px }
.toolbar span { margin-right: auto; color: var(--vp-c-text-2) }
a.entry {
  display: grid;
  grid-template-columns: 1fr 1fr auto;
  align-items: center;
  gap: 16px;
  text-decoration: none;
  color: var(--vp-c-text-1);
  font-size: 15px;
  border-top: 1px solid var(--vp-c-divider);
  padding: 12px 4px;
  overflow-wrap: anywhere;
}
.entry :deep(span) { min-width: 0 }
.entry :deep(.katex) { max-width: 100%; overflow-x: auto; overflow-y: hidden; vertical-align: middle; display: inline-block }
a.entry:hover { background: var(--vp-c-brand-soft) }
.entry small { white-space: nowrap; color: var(--vp-c-brand-1) }
@media(max-width: 620px) {
  a.entry { grid-template-columns: 1fr; gap: 4px }
  input, select { font-size: 16px; padding-inline: 8px }
}
</style>
