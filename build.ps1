# build.ps1 — 《超级数学》全十卷统一构建与质量门禁入口（ADR-0001）
# 用法：
#   .\build.ps1                     # 默认构建第一卷（vol01）
#   .\build.ps1 -Volume vol01       # 构建指定卷（vol01..vol10）
#   .\build.ps1 -Volume all         # 依序构建全部已有正文的分卷
#   .\build.ps1 -Volume book        # 构建整本《超级数学》合订本（调用 build-book.ps1）
#   .\build.ps1 -SingleColumn       # 输出单栏精读版 PDF
#   .\build.ps1 -SoftGate           # 忽略轻度日志告警继续执行
param(
  [ValidateSet('vol00', 'vol01', 'vol02', 'vol03', 'vol04', 'vol05', 'vol06', 'vol07', 'vol08', 'vol09', 'vol10', 'all', 'book')]
  [string]$Volume = 'vol01',
  [switch]$SingleColumn,
  [switch]$SoftGate
)

$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path -Parent $MyInvocation.MyCommand.Path

if ($Volume -eq 'book') {
  $bookBuild = Join-Path $repoRoot 'build-book.ps1'
  $invokeParams = @{}
  if ($SingleColumn) { $invokeParams['SingleColumn'] = $true }
  if ($SoftGate)     { $invokeParams['SoftGate'] = $true }
  & $bookBuild @invokeParams
  return
}

$volumeMap = [ordered]@{
  'vol00' = @{ Dir = 'volumes\vol00-elementary-math';       Title = '第零卷《超级初等数学》' }
  'vol01' = @{ Dir = 'volumes\vol01-category-theory';       Title = '第一卷《超级范畴论》' }
  'vol02' = @{ Dir = 'volumes\vol02-logic-foundations';     Title = '第二卷《超级逻辑与数学基础》' }
  'vol03' = @{ Dir = 'volumes\vol03-analysis';              Title = '第三卷《超级分析学》' }
  'vol04' = @{ Dir = 'volumes\vol04-algebra';               Title = '第四卷《超级代数学》' }
  'vol05' = @{ Dir = 'volumes\vol05-geometry';              Title = '第五卷《超级几何学》' }
  'vol06' = @{ Dir = 'volumes\vol06-number-theory';         Title = '第六卷《超级数论》' }
  'vol07' = @{ Dir = 'volumes\vol07-probability-statistics'; Title = '第七卷《超级概率统计》' }
  'vol08' = @{ Dir = 'volumes\vol08-mathematical-physics';  Title = '第八卷《超级数学物理》' }
  'vol09' = @{ Dir = 'volumes\vol09-computation-theory';    Title = '第九卷《超级计算理论》' }
  'vol10' = @{ Dir = 'volumes\vol10-computational-math';    Title = '第十卷《超级计算数学》' }
}

$targets = if ($Volume -eq 'all') {
  $volumeMap.Keys | Where-Object {
    Test-Path (Join-Path $repoRoot (Join-Path $volumeMap[$_].Dir 'latex\chapters\01_*.tex'))
  }
} else { @($Volume) }
$builtCount = 0

foreach ($key in $targets) {
  $info = $volumeMap[$key]
  $volDir = Join-Path $repoRoot $info.Dir
  $volBuild = Join-Path $volDir 'build.ps1'
  $mainTex = Join-Path $volDir 'latex\main.tex'

  if (-not (Test-Path $mainTex)) {
    throw "未找到 $($info.Title) 的排版入口 $mainTex"
  }
  if (-not (Test-Path $volBuild)) {
    throw "未找到 $($info.Title) 的构建脚本: $volBuild"
  }

  Write-Host "`n============================================================" -ForegroundColor Magenta
  Write-Host "  正在构建: $($info.Title) ($key)" -ForegroundColor Magenta
  Write-Host "============================================================" -ForegroundColor Magenta

  $invokeParams = @{}
  if ($SingleColumn) { $invokeParams['SingleColumn'] = $true }
  if ($SoftGate)     { $invokeParams['SoftGate'] = $true }
  & $volBuild @invokeParams
  $builtCount++
}

Write-Host "`n[DONE] 本次共完成 $builtCount 卷构建。" -ForegroundColor Green
