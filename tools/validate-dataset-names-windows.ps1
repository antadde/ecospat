[CmdletBinding()]
param(
    [string]$RHome = 'C:\Program Files\R\R-4.5.2',
    [string]$ValidatedWork = 'C:\Users\Antoine Adde\AppData\Local\Temp\ecospat P10B é check-only-20261120-193347-80da4103',
    [string]$P16ELibrary = 'C:\work\eco-20261225-185156-5869d877\library',
    [string]$ScratchRoot = 'C:\work'
)

$ErrorActionPreference = 'Stop'
$Checkout = Split-Path -Parent $PSScriptRoot
$Baseline = 'bf86d26165f96aff46a1e2dd13ca8d4dc2cbdd29'
$Git = (Get-Command git.exe -CommandType Application).Source
$Rcmd = Join-Path $RHome 'bin\x64\Rcmd.exe'
$Rscript = Join-Path $RHome 'bin\Rscript.exe'
$Deps = Join-Path $ValidatedWork 'deps-check'

$Head = & $Git --no-optional-locks -C $Checkout rev-parse HEAD
if ($LASTEXITCODE -ne 0 -or $Head -cne $Baseline) { throw 'Unexpected delivery HEAD' }
foreach ($Path in @($Rcmd, $Rscript, $Deps, (Join-Path $P16ELibrary 'ape\DESCRIPTION'),
                     (Join-Path $P16ELibrary 'gbm\DESCRIPTION'))) {
    if (!(Test-Path -LiteralPath $Path)) { throw "Missing P16E prerequisite: $Path" }
}

$Work = Join-Path $ScratchRoot ('eco-data-' + [guid]::NewGuid().ToString('N').Substring(0,8))
$BaseSource = Join-Path $Work 'src'
$BaseLibrary = Join-Path $Work 'base'
$NewLibrary = Join-Path $Work 'new'
$Overlay = Join-Path $Work 'deps'
$Temp = Join-Path $Work 'tmp'
$Candidate = Join-Path $Work 'ecospat'
New-Item -ItemType Directory -Force -Path $BaseSource,$BaseLibrary,$NewLibrary,$Overlay,$Temp | Out-Null
Write-Host "Validation logs: $Work"

# Use the P16E native process launch pattern. R INSTALL writes progress to stderr.
function Quote-Argument([string]$Value) {
    $Escaped = [regex]::Replace($Value, '(\\*)"', '$1$1\"')
    $Escaped = [regex]::Replace($Escaped, '(\\+)$', '$1$1')
    return '"' + $Escaped + '"'
}
function Require-Step([string]$Name,[string]$Executable,[string[]]$StepArgs) {
    $Quoted = ($StepArgs | ForEach-Object { Quote-Argument $_ }) -join ' '
    $Process = Start-Process -FilePath $Executable -ArgumentList $Quoted -WorkingDirectory $Work -Wait -PassThru -NoNewWindow `
        -RedirectStandardOutput (Join-Path $Work ($Name + '.stdout.log')) `
        -RedirectStandardError (Join-Path $Work ($Name + '.stderr.log'))
    Write-Host "$Name exit=$($Process.ExitCode)"
    if ($Process.ExitCode -ne 0) { throw "$Name failed. Logs: $Work" }
}

$Zip = Join-Path $Work 'base.zip'
Require-Step 'archive' $Git @('--no-optional-locks','-C',$Checkout,'archive','--format=zip',"--output=$Zip",$Baseline,'ecospat')
Expand-Archive -LiteralPath $Zip -DestinationPath $BaseSource
Copy-Item -LiteralPath (Join-Path $Checkout 'ecospat') -Destination $Candidate -Recurse
$Validator = Join-Path $Work 'validate.R'
Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'validate-dataset-names.R') -Destination $Validator

$Original = Join-Path $BaseSource 'ecospat'
$Files = @('DESCRIPTION','NAMESPACE') + @(
    Get-ChildItem -LiteralPath (Join-Path $Original 'data') -Filter '*.txt' -File |
        ForEach-Object { 'data/' + $_.Name }
) + @(
    Get-ChildItem -LiteralPath (Join-Path $Original 'inst\extdata') -File |
        ForEach-Object { 'inst/extdata/' + $_.Name }
)
# Latin-1 maps each byte to a distinct character. Normalize only CRLF pairs.
$ByteEncoding = [Text.Encoding]::GetEncoding(28591)
foreach ($File in $Files) {
    $Left = Join-Path $Original $File
    $Right = Join-Path $Candidate $File
    if ([IO.Path]::GetExtension($File) -eq '.tif') {
        $Equal = (Get-FileHash -LiteralPath $Left).Hash -ceq (Get-FileHash -LiteralPath $Right).Hash
    } else {
        $Old = $ByteEncoding.GetString([IO.File]::ReadAllBytes($Left)).Replace("`r`n", "`n")
        $New = $ByteEncoding.GetString([IO.File]::ReadAllBytes($Right)).Replace("`r`n", "`n")
        $Equal = [string]::Equals($Old, $New, [StringComparison]::Ordinal)
    }
    if (!$Equal) { throw "Unexpected content change: $File" }
    "PASS $File" | Add-Content -LiteralPath (Join-Path $Work 'unchanged-files.log') -Encoding UTF8
}

foreach ($Package in @('ape','gbm')) {
    Copy-Item -LiteralPath (Join-Path $P16ELibrary $Package) -Destination (Join-Path $Overlay $Package) -Recurse
}
$EmptyStartup = Join-Path $Work 'empty-startup'
'' | Set-Content -LiteralPath $EmptyStartup -Encoding ASCII
$Settings = @{
    R_PROFILE=$EmptyStartup; R_PROFILE_USER=$EmptyStartup
    R_ENVIRON=$EmptyStartup; R_ENVIRON_USER=$EmptyStartup
    R_LIBS=$Overlay; R_LIBS_USER=$Overlay; R_LIBS_SITE=$Deps
    TMPDIR=$Temp; TEMP=$Temp; TMP=$Temp
    ECOSPAT_DATASET_PHASE=$null
}
$Previous = @{}
foreach ($Key in $Settings.Keys) {
    $Previous[$Key] = [Environment]::GetEnvironmentVariable($Key,'Process')
}

try {
    foreach ($Key in $Settings.Keys) {
        [Environment]::SetEnvironmentVariable($Key,$Settings[$Key],'Process')
    }
    Require-Step 'preflight' $Rscript @('--vanilla','-e',
        'print(.libPaths()); stopifnot(getRversion() == "4.5.2", as.character(packageVersion("ape")) == "5.8.1", as.character(packageVersion("gbm")) == "2.3.1"); print(sessionInfo())')
    Require-Step 'baseline-install' $Rcmd @('INSTALL',"--library=$BaseLibrary",$Original)
    Require-Step 'candidate-install' $Rcmd @('INSTALL',"--library=$NewLibrary",$Candidate)
    foreach ($Phase in @('examples','tests')) {
        $env:ECOSPAT_DATASET_PHASE = $Phase
        Require-Step $Phase $Rscript @('--vanilla',$Validator,$BaseLibrary,$NewLibrary)
    }
} finally {
    foreach ($Key in $Previous.Keys) {
        [Environment]::SetEnvironmentVariable($Key,$Previous[$Key],'Process')
    }
}
Write-Host "Dataset validation passed. Logs: $Work"
