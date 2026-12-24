# build-book.ps1 — 构建整本《超级数学》合订本（总封面 + 总前言 + 全完稿分卷 + 配套习题全解）
# 用法：
#   .\build-book.ps1                      # 增量构建双栏合订本《超级数学.pdf》与《超级数学_习题全解.pdf》
#   .\build-book.ps1 -SingleColumn        # 构建单栏精读版合订本
#   .\build-book.ps1 -RebuildVolumes      # 强制重编所有已完稿分卷后再合订
#   .\build-book.ps1 -SkipVolumeBuild     # 直接复用现有分卷 PDF 快速合订
#   .\build-book.ps1 -MainOnly            # 仅构建主书《超级数学.pdf》，不构建习题全解合订本
#   .\build-book.ps1 -IncludeSolutions    # 将各卷习题全解合并进《超级数学_含习题全解.pdf》（册内精确跳转）
#   .\build-book.ps1 -TocOnly             # 仅输出总封面与各卷封面、目录《超级数学_封面与目录.pdf》与《超级数学_详细目录.txt》
#   .\build-book.ps1 -TocText             # 仅输出纯文本详细目录《超级数学_详细目录.txt》（跳过 XeLaTeX）
#   .\build-book.ps1 -Volumes vol01,vol02 # 仅合订指定分卷
#   .\build-book.ps1 -SoftGate            # 忽略轻度日志告警继续执行
#   .\build-book.ps1 -SyncSite            # 合订完成后同步更新 VitePress 站点文档与 PDF 列表
param(
  [string[]]$Volumes = @('all'),
  [switch]$SingleColumn,
  [switch]$RebuildVolumes,
  [switch]$SkipVolumeBuild,
  [switch]$MainOnly,
  [switch]$IncludeSolutions,
  [switch]$TocOnly,
  [switch]$TocText,
  [switch]$SoftGate,
  [switch]$SyncSite,
  [string]$OutputDir,
  [switch]$KeepTemp
)

$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$builder     = Join-Path $repoRoot 'shared\tools\build_book.py'
$syncScripts = @(
  (Join-Path $repoRoot 'shared\tools\sync_preface.py'),
  (Join-Path $repoRoot 'shared\tools\sync_roadmap.py'),
  (Join-Path $repoRoot 'shared\tools\sync_sources.py')
)

if (-not (Test-Path $builder)) {
  throw "未找到整书合订构建引擎: $builder"
}

# 自动查找 Python 解释器（优先仓库内 .venv，其次上级目录 .venv，最后系统 PATH）
$pyCandidates = @(
  (Join-Path $repoRoot '.venv\Scripts\python.exe'),
  (Join-Path (Split-Path -Parent $repoRoot) '.venv\Scripts\python.exe')
)
$py = 'python'
foreach ($cand in $pyCandidates) {
  if (Test-Path $cand) { $py = $cand; break }
}

$volArg = ($Volumes -join ',')
$pyArgs = @($builder, '--volumes', $volArg)
if ($SingleColumn)     { $pyArgs += '--single-column' }
if ($RebuildVolumes)   { $pyArgs += '--rebuild-volumes' }
if ($SkipVolumeBuild)  { $pyArgs += '--skip-volume-build' }
if ($MainOnly)         { $pyArgs += '--main-only' }
if ($IncludeSolutions) { $pyArgs += '--include-solutions' }
if ($TocOnly)          { $pyArgs += '--toc-only' }
if ($TocText)          { $pyArgs += '--toc-text' }
if ($SoftGate)         { $pyArgs += '--soft-gate' }
if ($KeepTemp)         { $pyArgs += '--keep-temp' }
if ($OutputDir)        { $pyArgs += @('--output-dir', $OutputDir) }

if (-not $TocText) {
  Write-Host "`n=== 正在同步总前言、README、ROADMAP 与 SOURCES ===" -ForegroundColor Cyan
  foreach ($s in $syncScripts) {
    if (Test-Path $s) {
      & $py $s
      if ($LASTEXITCODE -ne 0) {
        throw "文档同步脚本执行失败: $s（退出码 $LASTEXITCODE）"
      }
    }
  }
}

Write-Host "============================================================" -ForegroundColor Magenta
Write-Host "  正在构建整本《超级数学》合订本 (volumes=$volArg)" -ForegroundColor Magenta
Write-Host "============================================================" -ForegroundColor Magenta

& $py @pyArgs
if ($LASTEXITCODE -ne 0) {
  throw "整本《超级数学》构建失败（退出码 $LASTEXITCODE）"
}

if ($SyncSite) {
  $syncScript = Join-Path $repoRoot 'site\scripts\sync-docs.mjs'
  if (-not (Test-Path $syncScript)) {
    throw "未找到 VitePress 同步脚本: $syncScript"
  }
  Write-Host "`n=== 正在同步更新 VitePress 站点文档与 PDF 下载索引 ===" -ForegroundColor Cyan
  node $syncScript
  if ($LASTEXITCODE -ne 0) {
    throw "VitePress 同步脚本执行失败（退出码 $LASTEXITCODE）"
  }
}
