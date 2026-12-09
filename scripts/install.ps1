# Install Auto-MD on native Windows, or repair an existing install, with fixed CUDA and OpenMM versions.
#
#   powershell -ExecutionPolicy Bypass -File scripts\install.ps1           install, or repair an existing install
#   powershell -ExecutionPolicy Bypass -File scripts\install.ps1 -Check    only report what would be installed
#
# The same rules as scripts/install.sh (Linux): the NVIDIA driver decides one of three fixed combinations
#   A. driver supports CUDA 12.9 or newer:  cuda-version 12.9 + OpenMM 8.6.1
#   B. driver supports CUDA 12.6 to 12.8:   cuda-version 12.6 or 12.8 + OpenMM 8.4.0
#   C. driver supports CUDA 11.8 to 12.5:   cuda-version 11.8 + OpenMM 8.2.0
# Without an NVIDIA GPU, combination A runs on the CPU, or on another GPU through OpenCL when its Windows driver
# provides OpenCL (AMD and Intel drivers usually do). AMD's HIP platform is supported only on Linux.
# The environment also gets PYTHONUTF8=1: Python 3.11 on Windows otherwise reads and writes text in the system
# code page (for example GBK), and the Chinese messages and reports would break.
# Last, the language model for the chat (Claude Code or Codex), installed into the environment with its own
# Node.js unless already on this computer, and logged in.
# Options (environment variables): MDAGENT_ENV (default mdagent); MDAGENT_LLM = claude, codex, both or none
# (otherwise the script asks; none also suits automatic tests); MDAGENT_FRESH=1 deletes the environment and
# creates it again.
param([switch]$Check)
# Not "Stop": Windows PowerShell 5.1 would stop at the first progress line that conda writes to stderr.
# Every step checks the exit code of the program instead.
$ErrorActionPreference = "Continue"

$EnvName = if ($env:MDAGENT_ENV) { $env:MDAGENT_ENV } else { "mdagent" }
$A_CUDA = "12.9"; $A_OPENMM = "8.6.1"
$B_CUDA = "12.6"; $B_OPENMM = "8.4.0"
$C_CUDA = "11.8"; $C_OPENMM = "8.2.0"
Set-Location (Split-Path -Parent $PSScriptRoot)
$env:PYTHONUTF8 = "1"     # also for conda itself, which is a Python program

function Say($text) { Write-Host ""; Write-Host "== $text" }
function VersionGe($a, $b) { return ([version]$a) -ge ([version]$b) }

# --- conda: the command, or the conda.exe of a usual Miniforge / Miniconda / Anaconda folder.
$Conda = $null
$cmd = Get-Command conda -ErrorAction SilentlyContinue
if ($cmd -and $cmd.CommandType -eq "Application") { $Conda = $cmd.Source }
if (-not $Conda) {
    $places = @($env:CONDA_EXE, (Join-Path "$env:CONDA" "Scripts\conda.exe"))
    foreach ($root in @($env:USERPROFILE, $env:LOCALAPPDATA, $env:ProgramData)) {
        foreach ($name in @("miniforge3", "miniconda3", "anaconda3")) {
            if ($root) { $places += (Join-Path $root "$name\Scripts\conda.exe") }
        }
    }
    foreach ($p in $places) { if ($p -and (Test-Path $p)) { $Conda = $p; break } }
}
if (-not $Check -and -not $Conda) {
    Write-Host "conda was not found. Install Miniforge (https://github.com/conda-forge/miniforge), open a new"
    Write-Host "PowerShell window, and run this script again."
    exit 1
}
# Runs a program in the environment, shows its output, and returns only its exit code.
# --no-capture-output: conda would otherwise print the program's output again in the old Windows code page and
# fail on characters such as the Greek letters in Auto-MD's help.
function CondaRun { & $Conda run --no-capture-output -n $EnvName @args | Out-Host; return $LASTEXITCODE }

# --- 1. The NVIDIA driver: the CUDA version it supports, and the GPUs with their compute capability.
$cuda = $null; $ccMin = $null
$smi = Get-Command nvidia-smi -ErrorAction SilentlyContinue
if ($smi) {
    $top = (& $smi.Source 2>$null) -join "`n"
    $m = [regex]::Match($top, "CUDA( UMD)? Version: *([0-9]+\.[0-9]+)")
    if ($m.Success) { $cuda = $m.Groups[2].Value }
    $gpus = & $smi.Source --query-gpu=name,compute_cap,driver_version --format=csv,noheader 2>$null
    if ($gpus) {
        Say "GPUs (name, compute capability, driver):"
        $gpus | ForEach-Object { Write-Host "    $_" }
        $caps = $gpus | ForEach-Object { ($_ -split ",\s*")[1] } | Where-Object { $_ -match "^[0-9]+\.[0-9]+$" }
        if ($caps) { $ccMin = ($caps | Sort-Object { [version]$_ } | Select-Object -First 1) }
    }
}

# --- 2. Choose the combination.
$cudaPin = "cuda-version=$A_CUDA"; $openmmPin = "openmm=$A_OPENMM"; $gpuPlatform = "CUDA"
if (-not $cuda) {
    $gpuPlatform = "OpenCL"
    Say "No NVIDIA driver found (nvidia-smi is missing or failed)."
    Write-Host "Auto-MD installs combination A (CUDA $A_CUDA, OpenMM $A_OPENMM). It runs on the CPU (short tests only),"
    Write-Host "or on another GPU through OpenCL if its driver provides OpenCL (checked at the end)."
} elseif ($ccMin -and -not (VersionGe $ccMin "5.0")) {
    $gpuPlatform = "OpenCL"
    $cudaPin = "cuda-version=$C_CUDA"; $openmmPin = "openmm=$C_OPENMM"
    $env:CONDA_OVERRIDE_CUDA = $C_CUDA
    Say "This GPU (compute capability $ccMin) is too old for OpenMM with CUDA."
    Write-Host "Auto-MD installs combination C (CUDA $C_CUDA, OpenMM $C_OPENMM) and will try OpenCL instead (slower)."
} elseif (-not (VersionGe $cuda $C_CUDA)) {
    Say "The NVIDIA driver supports CUDA $cuda, but Auto-MD needs a driver that supports CUDA $C_CUDA or newer."
    Write-Host "Please update the NVIDIA driver (driver 520 or newer supports CUDA $C_CUDA), restart Windows, and run"
    Write-Host "this script again."
    exit 1
} elseif (VersionGe $cuda $A_CUDA) {
    Say "The NVIDIA driver supports CUDA ${cuda}: installing combination A (CUDA $A_CUDA, OpenMM $A_OPENMM)."
} elseif (VersionGe $cuda $B_CUDA) {
    $cudaPin = "cuda-version>=$B_CUDA,<=$cuda"; $openmmPin = "openmm=$B_OPENMM"
    Say "The NVIDIA driver supports CUDA ${cuda}: installing combination B (CUDA 12.6 or 12.8, OpenMM $B_OPENMM)."
} else {
    $cudaPin = "cuda-version=$C_CUDA"; $openmmPin = "openmm=$C_OPENMM"
    Say "The NVIDIA driver supports CUDA ${cuda}: installing combination C (CUDA $C_CUDA, OpenMM $C_OPENMM)."
}

if ($Check) {
    Say "Check only: nothing was installed. Run the script without -Check to install."
    exit 0
}

# --- 3. Create the environment, or repair the existing one.
function EnvExists {
    $names = & $Conda env list | ForEach-Object { ($_ -split "\s+")[0] }
    return $names -contains $EnvName
}
if ((EnvExists) -and $env:MDAGENT_FRESH -eq "1") {
    Say "MDAGENT_FRESH=1: deleting the environment '$EnvName' to create it again."
    & $Conda env remove -y -n $EnvName
}
if (-not (EnvExists)) {
    Say "Creating the environment '$EnvName' from environment.yml ($cudaPin, $openmmPin)."
    $spec = Join-Path ([System.IO.Path]::GetTempPath()) ("mdagent-" + [guid]::NewGuid().ToString("N") + ".yml")
    # environment.yml holds combination A; replace its two pins with the chosen ones.
    (Get-Content environment.yml) `
        -replace "^  - cuda-version=.*", "  - $cudaPin" `
        -replace "^  - openmm=.*", "  - $openmmPin" | Set-Content -Encoding ascii $spec
    & $Conda env create -n $EnvName -f $spec
    $code = $LASTEXITCODE
    Remove-Item $spec -ErrorAction SilentlyContinue
    if ($code -ne 0) { Say "conda could not create the environment '$EnvName'."; exit 1 }
} else {
    Say "The environment '$EnvName' exists: setting it to $cudaPin and $openmmPin."
    & $Conda install -y -n $EnvName -c conda-forge $cudaPin $openmmPin
    if ($LASTEXITCODE -ne 0) {
        Say "conda could not change the existing environment '$EnvName'. Create it again with:"
        Write-Host '    $env:MDAGENT_FRESH = "1"; powershell -ExecutionPolicy Bypass -File scripts\install.ps1'
        Write-Host "This deletes only the environment; your runs and structures are in the MDAgent1 folder and stay."
        exit 1
    }
}
& $Conda env config vars set -n $EnvName PYTHONUTF8=1 | Out-Null

# --- 4. Auto-MD itself, then a check that OpenMM really runs on the GPU.
Say "Installing Auto-MD into '$EnvName'."
if ((CondaRun python -m pip install -e . --quiet) -ne 0) { Say "pip could not install Auto-MD."; exit 1 }
Say "Checking OpenMM."
$null = CondaRun python -m openmm.testInstallation
$gpuOk = $true
if ((CondaRun python -m mdagent.envcheck $gpuPlatform) -ne 0) {
    if ($cuda) {
        $gpuOk = $false
        Say "OpenMM is installed, but $gpuPlatform does not work on this computer."
        if ($gpuPlatform -eq "CUDA" -and (CondaRun python -m mdagent.envcheck OpenCL) -eq 0) {
            Write-Host "The OpenCL platform works on this GPU (slower than CUDA). Short tests can use it: --platform OpenCL"
        }
        Write-Host "Please send this whole output and the output of nvidia-smi to the person who invited you."
    } else {
        Write-Host "No GPU platform works: Auto-MD will run on the CPU (only good for short tests)."
    }
}

# --- 5. The language model for the chat. npm puts its programs in the environment folder itself, which is on
# PATH after 'conda activate', unless the program is already on this computer.
$Prefix = ((& $Conda run -n $EnvName python -c "import sys; print(sys.prefix)") | Select-Object -Last 1).Trim()
function Exe($name) {
    foreach ($ext in @(".exe", ".cmd")) {
        $p = Join-Path $Prefix "$name$ext"
        if (Test-Path $p) { return $p }
    }
    $c = Get-Command $name -ErrorAction SilentlyContinue
    if ($c) { return $c.Source }
    return $null
}
function LoggedIn($name) {
    $p = Exe $name
    if (-not $p) { return $false }
    $saved = $env:ANTHROPIC_API_KEY; $env:ANTHROPIC_API_KEY = $null
    try {
        if ($name -eq "claude") { & $p auth status *> $null } else { & $p login status *> $null }
        return ($LASTEXITCODE -eq 0)
    } finally { $env:ANTHROPIC_API_KEY = $saved }
}
function InstallCli($name) {
    if (Exe $name) { return }
    $npm = Join-Path $Prefix "npm.cmd"
    if (-not (Test-Path $npm)) {
        Say "Installing Node.js into '$EnvName' (needed by the $name program)."
        & $Conda install -y -n $EnvName -c conda-forge "nodejs>=22"
    }
    Say "Installing $name into '$EnvName'."
    $package = if ($name -eq "claude") { "@anthropic-ai/claude-code" } else { "@openai/codex" }
    & $npm install -g --prefix $Prefix $package
}
function LogIn($name, $how) {
    if (LoggedIn $name) { Write-Host "$name is logged in."; return }
    if (-not [Environment]::UserInteractive -or $env:CI) {
        Write-Host "$name is not logged in. Log in later with:  conda activate $EnvName; $how"
        return
    }
    Say "Log in to $name with your own account. A link appears: open it in a browser, sign in, and paste the"
    Write-Host "code back here if you are asked for one."
    $p = Exe $name
    if ($name -eq "claude") { & $p auth login } else { & $p login --device-auth }
    if (LoggedIn $name) { Write-Host "$name is logged in." }
    else { Write-Host "$name is not logged in yet. Try again later with:  conda activate $EnvName; $how" }
}

$choice = $env:MDAGENT_LLM
if (-not $choice) {
    $found = @()
    if (Exe "claude") { $found += "claude" }
    if (Exe "codex") { $found += "codex" }
    if ($found.Count -gt 0) {
        $choice = $found -join " "
        Say "Language model already on this computer: $choice."
    } else {
        Say "The chat needs one language model, with your own account (no API key needed):"
        Write-Host "  1) Claude   (Claude Pro, Max, Team or Enterprise plan)"
        Write-Host "  2) ChatGPT  (ChatGPT Plus, Pro, Team or Enterprise plan; the program is called Codex)"
        Write-Host "  3) both"
        Write-Host "  4) skip (I will install one myself)"
        $answer = Read-Host "Choose 1, 2, 3 or 4"
        switch ($answer) { "1" { $choice = "claude" } "2" { $choice = "codex" } "3" { $choice = "claude codex" } default { $choice = "none" } }
    }
}
if ($choice -eq "both") { $choice = "claude codex" }
$llmOk = $false
foreach ($name in ($choice -split " ")) {
    if ($name -eq "claude") { InstallCli "claude"; LogIn "claude" "claude auth login" }
    elseif ($name -eq "codex") { InstallCli "codex"; LogIn "codex" "codex login --device-auth" }
    else { continue }
    if (LoggedIn $name) { $llmOk = $true }
}

if (-not $llmOk -and $choice -ne "none") {
    Say "No logged-in language model yet: the chat (mdagent start) needs Claude Code or Codex."
    Write-Host "Run this script again and choose one, or log in later as shown above."
}
if ($gpuOk -and ($llmOk -or $choice -eq "none")) {
    Say "Done. Start Auto-MD with:  conda activate $EnvName; mdagent start"
    exit 0
}
exit 1
