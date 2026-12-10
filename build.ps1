# build.ps1 — 《超级数学》全六卷统一构建与质量门禁入口
# 用法：
#   .\build.ps1                     # 默认构建第一卷（vol1）
#   .\build.ps1 -Volume vol1        # 构建指定卷（vol1..vol6）
#   .\build.ps1 -Volume all         # 构建所有已具备 latex/main.tex 的卷
#   .\build.ps1 -Volume book        # 构建整本《超级数学》合订本（调用 build-book.ps1）
#   .\build.ps1 -SingleColumn       # 输出单栏精读版 PDF
#   .\build.ps1 -SoftGate           # 忽略轻度日志告警继续执行
param(
  [ValidateSet('vol1', 'vol2', 'vol3', 'vol4', 'vol5', 'vol6', 'all', 'book')]
  [string]$Volume = 'vol1',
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
  'vol1' = @{ Dir = 'volumes\vol1-category-theory';   Title = '第一卷《超级范畴论》' }
  'vol2' = @{ Dir = 'volumes\vol2-analysis';          Title = '第二卷《超级分析学》' }
  'vol3' = @{ Dir = 'volumes\vol3-algebra';           Title = '第三卷《超级代数学》' }
  'vol4' = @{ Dir = 'volumes\vol4-geometry';          Title = '第四卷《超级几何学》' }
  'vol5' = @{ Dir = 'volumes\vol5-computation-theory'; Title = '第五卷《超级计算理论》' }
  'vol6' = @{ Dir = 'volumes\vol6-computational-math'; Title = '第六卷《超级计算数学》' }
}

$targets = if ($Volume -eq 'all') { $volumeMap.Keys } else { @($Volume) }
$builtCount = 0

foreach ($key in $targets) {
  $info = $volumeMap[$key]
  $volDir = Join-Path $repoRoot $info.Dir
  $volBuild = Join-Path $volDir 'build.ps1'
  $mainTex = Join-Path $volDir 'latex\main.tex'

  if (-not (Test-Path $mainTex)) {
    Write-Host "[SKIP] $($info.Title) 尚处于规划骨架阶段（缺少 latex\main.tex）" -ForegroundColor Yellow
    continue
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
