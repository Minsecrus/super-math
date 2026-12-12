<script setup lang="ts">
import { ref, onMounted, watch } from 'vue'
import { useData } from 'vitepress'

const props = defineProps<{
  code: string
}>()

const { isDark } = useData()
const svg = ref('')
const errorMsg = ref('')

let mermaidInstance: any = null

async function renderDiagram() {
  if (typeof window === 'undefined') return
  const source = decodeURIComponent(props.code)
  try {
    if (!mermaidInstance) {
      const mod = await import('mermaid')
      mermaidInstance = mod.default
    }
    mermaidInstance.initialize({
      startOnLoad: false,
      securityLevel: 'strict',
      theme: isDark.value ? 'dark' : 'neutral',
      flowchart: {
        useMaxWidth: true,
        htmlLabels: true,
        curve: 'basis'
      }
    })
    const id = `mmd-${Math.random().toString(36).slice(2, 10)}`
    const result = await mermaidInstance.render(id, source)
    svg.value = result.svg
    errorMsg.value = ''
  } catch (err: any) {
    errorMsg.value = String(err?.message || err)
    svg.value = ''
  }
}

onMounted(renderDiagram)
watch(isDark, renderDiagram)
</script>

<template>
  <div class="mermaid-diagram-wrap">
    <div v-if="svg" v-html="svg" />
    <pre v-else-if="errorMsg" class="mermaid-error">{{ decodeURIComponent(code) }}</pre>
    <div v-else class="mermaid-loading">图表渲染中...</div>
  </div>
</template>
