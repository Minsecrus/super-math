# build.ps1 — 第二卷《超级逻辑与数学基础》主书与《习题全解》双 PDF 构建 + 6 项质量门禁 + Markdown 同步
param(
  [switch]$SingleColumn,
  [switch]$SoftGate
)

$ErrorActionPreference = 'Stop'
$volRoot   = Split-Path -Parent $MyInvocation.MyCommand.Path
$repoRoot  = Split-Path -Parent (Split-Path -Parent $volRoot)
$latexDir  = Join-Path $volRoot 'latex'
$mainLog   = Join-Path $latexDir 'main.log'
$solLog    = Join-Path $latexDir 'solutions.log'
$checkTool = Join-Path $repoRoot 'shared\tools\check_tex_log.py'
$mdTool    = Join-Path $repoRoot 'shared\tools\computation_md.py'

$pyCandidates = @(
  (Join-Path $repoRoot '.venv\Scripts\python.exe'),
  (Join-Path (Split-Path -Parent $repoRoot) '.venv\Scripts\python.exe')
)
$py = 'python'
foreach ($cand in $pyCandidates) {
  if (Test-Path $cand) { $py = $cand; break }
}

$compactFlag = if ($SingleColumn) { 0 } else { 1 }
$mainPdfName = if ($SingleColumn) { '超级逻辑与数学基础_单栏精读版.pdf' } else { '超级逻辑与数学基础.pdf' }
$solPdfName  = if ($SingleColumn) { '超级逻辑与数学基础_习题全解_单栏精读版.pdf' } else { '超级逻辑与数学基础_习题全解.pdf' }
$mainInput   = "\def\catcompact{$compactFlag}\input{main.tex}"
$solInput    = "\def\catcompact{$compactFlag}\input{solutions.tex}"

Push-Location $latexDir
try {
  Write-Host "=== [1/5] 正在使用 XeLaTeX 编译主书 PDF（3 遍，catcompact=$compactFlag） ===" -ForegroundColor Cyan
  xelatex -interaction=nonstopmode -halt-on-error -jobname=main $mainInput | Out-Null
  if ($LASTEXITCODE -ne 0) { throw "主书 XeLaTeX 第 1 遍编译失败，请检查 $mainLog" }
  xelatex -interaction=nonstopmode -halt-on-error -jobname=main $mainInput | Out-Null
  if ($LASTEXITCODE -ne 0) { throw "主书 XeLaTeX 第 2 遍编译失败，请检查 $mainLog" }
  xelatex -interaction=nonstopmode -halt-on-error -jobname=main $mainInput | Out-Null
  if ($LASTEXITCODE -ne 0) { throw "主书目录和索引回填失败" }
  Copy-Item -Force (Join-Path $latexDir 'main.pdf') (Join-Path $volRoot $mainPdfName)
  Write-Host "[OK] 主书 PDF 已输出至: $(Join-Path $volRoot $mainPdfName)" -ForegroundColor Green

  if (Test-Path (Join-Path $latexDir 'solutions.tex')) {
    Write-Host "=== [2/5] 正在使用 XeLaTeX 编译配套册《习题全解》PDF（2 遍） ===" -ForegroundColor Cyan
    xelatex -interaction=nonstopmode -halt-on-error -jobname=solutions $solInput | Out-Null
    if ($LASTEXITCODE -ne 0) { throw "习题全解 XeLaTeX 第 1 遍编译失败，请检查 $solLog" }
    xelatex -interaction=nonstopmode -halt-on-error -jobname=solutions $solInput | Out-Null
    if ($LASTEXITCODE -ne 0) { throw "习题全解 XeLaTeX 第 2 遍编译失败，请检查 $solLog" }
    Copy-Item -Force (Join-Path $latexDir 'solutions.pdf') (Join-Path $volRoot $solPdfName)
    Write-Host "[OK] 配套册 PDF 已输出至: $(Join-Path $volRoot $solPdfName)" -ForegroundColor Green
  }
} finally {
  Pop-Location
}

Write-Host "=== [3/5] 正在执行主书日志 6 项质量门禁检查 ===" -ForegroundColor Cyan
& $py $checkTool $mainLog
if (($LASTEXITCODE -ne 0) -and (-not $SoftGate)) {
  throw "主书质量门禁未通过！"
}

if (Test-Path $solLog) {
  Write-Host "=== [4/5] 正在执行配套册《习题全解》日志 6 项质量门禁检查 ===" -ForegroundColor Cyan
  & $py $checkTool $solLog
  if (($LASTEXITCODE -ne 0) -and (-not $SoftGate)) {
    throw "习题全解质量门禁未通过！"
  }
}

Write-Host "=== [5/5] 正在生成并校验完整 Markdown 书稿 ===" -ForegroundColor Cyan
& $py $mdTool $volRoot
if ($LASTEXITCODE -ne 0) { throw "Markdown 转换校验发现警告或错误" }
Write-Host "=== 第二卷《超级逻辑与数学基础》构建与校验完成！ ===" -ForegroundColor Green
