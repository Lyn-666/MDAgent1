#!/usr/bin/env bash
# Install Auto-MD, or repair an existing install, with fixed CUDA and OpenMM versions that this computer can run.
#
#   bash scripts/install.sh           install, or repair an existing install
#   bash scripts/install.sh --check   only report what this computer supports and what would be installed
#
# Everyone gets one of three fixed combinations (the user's decisions, 2026-11-25 and 2026-12-02), so results are
# reproducible and problems are easy to trace:
#   A. driver supports CUDA 12.9 or newer (all CUDA 13 drivers too):  cuda-version 12.9 + OpenMM 8.6.1
#   B. driver supports CUDA 12.6 to 12.8:                              cuda-version 12.6 or 12.8 + OpenMM 8.4.0
#   C. driver supports CUDA 11.8 to 12.5:                              cuda-version 11.8 + OpenMM 8.2.0
#   below 11.8 (driver older than 520, from before October 2022): the driver must be updated.
# Why fixed versions and not the newest: a driver runs every CUDA version up to the one it reports, but not newer
# ones. Left alone, conda only checks the major version and installs parts newer than the driver (for example 13.5
# on a 13.3 driver), and OpenMM then fails with CUDA_ERROR_UNSUPPORTED_PTX_VERSION. CUDA 12.9 (A) runs on all newer
# drivers and, unlike CUDA 13, still supports GPUs from Maxwell (2014) to Blackwell (RTX 50). OpenMM 8.2 (C) is the
# last OpenMM built for CUDA 11.8; Blackwell GPUs need driver 570 or newer anyway, so they always get A or B.
# Other GPUs (2026-12-02, step 3 of the multi-platform plan; not yet tried on such computers):
#   H. AMD GPU on Linux x86-64 with ROCm 6 or 7: the official pip packages openmm[hip6] or openmm[hip7] 8.6.1 (the
#      HIP platform; the conda-forge openmm-hip package stopped at OpenMM 8.1) and pdbfixer from pip. ROCm itself is
#      installed by the user (AMD's instructions); the script finds its version and libraries.
#   M. macOS (Apple silicon or Intel): conda-forge OpenMM 8.6.1, which uses the GPU through OpenCL.
# No GPU found: combination A runs on the CPU, only for short tests.
# If the environment exists, it is repaired in place; otherwise it is created from environment.yml.
# Last, the language model for the chat: Claude Code (claude) or Codex (codex), installed into the environment with
# its own Node.js (no admin rights, no PATH changes) unless already on this computer, and logged in. Login works
# without a browser on this computer: it shows a link to open on any computer or phone.
# Options (environment variables): MDAGENT_ENV (default mdagent); MDAGENT_LLM = claude, codex, both or none
# (otherwise the script asks; none installs no language model and also suits automatic tests); MDAGENT_FRESH=1 deletes the environment and creates it again (needed when a repair in
# place fails, for example from CUDA 12 to CUDA 11.8 parts; runs and structures are not inside the environment).
set -euo pipefail

ENV_NAME="${MDAGENT_ENV:-mdagent}"
A_CUDA="12.9"; A_OPENMM="8.6.1"
B_CUDA="12.6"; B_OPENMM="8.4.0"      # B_CUDA: the lowest driver CUDA version for combination B
C_CUDA="11.8"; C_OPENMM="8.2.0"      # also the lowest driver CUDA version Auto-MD supports
H_OPENMM="8.6.1"; H_PDBFIXER="1.12.0"  # AMD: pip packages OpenMM-HIP-6 / OpenMM-HIP-7 exist for Linux x86-64
M_OPENMM="8.6.1"
CHECK_ONLY=0
[ "${1:-}" = "--check" ] && CHECK_ONLY=1
cd "$(dirname "$0")/.."

say() { printf '\n== %s\n' "$*"; }

if [ "$CHECK_ONLY" = 0 ] && ! command -v conda >/dev/null 2>&1; then
    echo "conda was not found. Install Miniforge (https://github.com/conda-forge/miniforge), open a new terminal,"
    echo "and run this script again."
    exit 1
fi

# A whole computer that stops responding during the install is almost always memory: conda's solver can use several
# GB (the old "classic" solver much more), and unpacking the large CUDA packages in parallel adds more. So everything
# below runs at low CPU and disk priority (children inherit it), unpacks one package at a time, and downloads two at a
# time. A tester's computer froze in this step (2026-12-09).
if [ "$CHECK_ONLY" = 0 ]; then
    renice -n 10 -p $$ >/dev/null 2>&1 || true
    if command -v ionice >/dev/null 2>&1; then ionice -c 2 -n 7 -p $$ >/dev/null 2>&1 || true; fi
    export CONDA_EXTRACT_THREADS="${CONDA_EXTRACT_THREADS:-1}"
    export CONDA_FETCH_THREADS="${CONDA_FETCH_THREADS:-2}"
fi
free_mb=""
if [ -r /proc/meminfo ]; then
    free_mb="$(awk '/^MemAvailable:/ {print int($2/1024)}' /proc/meminfo)"
fi
low_memory_note() {
    echo "Only ${free_mb} MB of memory is free. conda may need several GB, and the computer can stop responding."
    echo "Close other programs (web browser, IDE, running simulations) before you go on. In WSL2, give it more"
    echo "memory in %UserProfile%\\.wslconfig ([wsl2] memory=8GB) and run 'wsl --shutdown' in Windows."
}

version_ge() {   # version_ge A B: true when A >= B (major.minor)
    [ "$(printf '%s\n%s\n' "$1" "$2" | sort -V | head -n 1)" = "$2" ]
}

# --- 1. What the computer has. macOS first; then an NVIDIA driver: the CUDA version it supports ("CUDA Version",
# or "CUDA UMD Version" in newer drivers) and the GPUs with their compute capability (with several GPUs, the oldest
# one counts); then AMD GPUs with ROCm.
os_name="$(uname -s)"
cuda=""
gpus=""
cc_min=""
if [ "$os_name" != Darwin ] && command -v nvidia-smi >/dev/null 2>&1; then
    cuda="$(nvidia-smi 2>/dev/null | grep -oE 'CUDA( UMD)? Version: *[0-9]+\.[0-9]+' | grep -oE '[0-9]+\.[0-9]+$' | head -n 1 || true)"
    gpus="$(nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader 2>/dev/null || true)"
    cc_min="$(printf '%s\n' "$gpus" | awk -F', *' 'NF >= 2 && $2 ~ /^[0-9]+\.[0-9]+$/ {print $2}' | sort -V | head -n 1)"
    if [ -n "$gpus" ]; then
        say "GPUs (name, compute capability, driver):"
        printf '%s\n' "$gpus" | sed 's/^/    /'
    fi
fi
rocm_path="${ROCM_PATH:-/opt/rocm}"
amd_gpus=""
hip_major=""
if [ "$os_name" = Linux ] && [ -z "$cuda" ]; then
    rocminfo_exe="$(command -v rocminfo 2>/dev/null || true)"
    [ -z "$rocminfo_exe" ] && [ -x "$rocm_path/bin/rocminfo" ] && rocminfo_exe="$rocm_path/bin/rocminfo"
    if [ -n "$rocminfo_exe" ]; then
        amd_gpus="$("$rocminfo_exe" 2>/dev/null | awk '/^ *Name: *gfx/ {print $2}' | sort | uniq -c | awk '{print $2 " x" $1}' | paste -sd ' ' - || true)"
    fi
    if [ -r "$rocm_path/.info/version" ]; then
        hip_major="$(grep -oE '^[0-9]+' "$rocm_path/.info/version" | head -n 1 || true)"
    fi
    if [ -z "$hip_major" ]; then
        hip_major="$( (ldconfig -p 2>/dev/null; ls "$rocm_path/lib" 2>/dev/null) | grep -oE 'libamdhip64\.so\.[0-9]+' | grep -oE '[0-9]+$' | sort -n | tail -n 1 || true)"
    fi
fi

# --- 2. Choose the combination.
kind=nvidia                 # nvidia, amd, mac or cpu
cuda_pin="cuda-version=$A_CUDA"
openmm_pin="openmm=$A_OPENMM"
use_cuda=1
if [ "$os_name" = Darwin ]; then
    kind=mac; use_cuda=0
    cuda_pin=""; openmm_pin="openmm=$M_OPENMM"
    say "macOS ($(uname -m)): installing combination M (OpenMM $M_OPENMM from conda-forge, GPU through OpenCL)."
    echo "OpenCL on a Mac is usually much slower than CUDA on a recent NVIDIA GPU: good for tests and small systems."
elif [ -z "$cuda" ] && { [ -n "$amd_gpus" ] || [ -n "$hip_major" ]; }; then
    kind=amd; use_cuda=0
    say "AMD GPUs (ROCm): ${amd_gpus:-none listed by rocminfo}; ROCm ${hip_major:-?} in $rocm_path."
    glibc="$(ldd --version 2>/dev/null | head -n 1 | grep -oE '[0-9]+\.[0-9]+$' || true)"
    if [ "$(uname -m)" != x86_64 ]; then
        echo "OpenMM's HIP platform is built only for x86-64 computers; this one is $(uname -m)."
        exit 1
    elif [ -n "$glibc" ] && ! version_ge "$glibc" "2.34"; then
        echo "OpenMM's HIP packages need glibc 2.34 or newer (for example Ubuntu 22.04, RHEL 9); this computer has $glibc."
        exit 1
    elif [ -z "$hip_major" ] || [ "$hip_major" -lt 6 ]; then
        echo "Auto-MD needs ROCm 6 or 7 for AMD GPUs (found: ${hip_major:-no version}). Install it with AMD's"
        echo "instructions (https://rocm.docs.amd.com), reboot, and run this script again."
        exit 1
    elif [ "$hip_major" -gt 7 ]; then
        echo "ROCm $hip_major is newer than the OpenMM HIP packages (built for ROCm 6 and 7). Please tell the person"
        echo "who invited you; until then, install ROCm 7 next to it or run on the CPU."
        exit 1
    fi
    cuda_pin=""; openmm_pin=""
    echo "Installing combination H (OpenMM $H_OPENMM with the HIP platform for ROCm $hip_major, from pip)."
elif [ -z "$cuda" ]; then
    kind=cpu; use_cuda=0
    say "No NVIDIA driver and no AMD ROCm found."
    if command -v lspci >/dev/null 2>&1 && lspci 2>/dev/null | grep -iE 'VGA|Display|3D' | grep -qiE 'AMD|ATI'; then
        echo "This computer has an AMD graphics device. To use it, install ROCm 6 or 7 (https://rocm.docs.amd.com)"
        echo "and run this script again; integrated graphics are usually not supported by ROCm."
    fi
    echo "Auto-MD installs combination A (CUDA $A_CUDA, OpenMM $A_OPENMM) without a GPU. That is fine for short tests"
    echo "on the CPU, but real runs need a GPU (NVIDIA with its driver, or AMD with ROCm)."
elif [ -n "$cc_min" ] && ! version_ge "$cc_min" "5.0"; then
    # Kepler and older (compute capability below 5.0): their last drivers support at most CUDA 11.4.
    use_cuda=0
    cuda_pin="cuda-version=$C_CUDA"; openmm_pin="openmm=$C_OPENMM"
    export CONDA_OVERRIDE_CUDA="$C_CUDA"     # let conda install the CUDA parts; they are not used
    say "This GPU (compute capability $cc_min) is too old for OpenMM with CUDA."
    echo "Auto-MD installs combination C (CUDA $C_CUDA, OpenMM $C_OPENMM) and will try the OpenCL platform instead"
    echo "(slower). For real runs, use a newer NVIDIA GPU (2014 or later)."
elif ! version_ge "$cuda" "$C_CUDA"; then
    say "The NVIDIA driver supports CUDA $cuda, but Auto-MD needs a driver that supports CUDA $C_CUDA or newer."
    echo "Please update the NVIDIA driver (driver 520 or newer supports CUDA $C_CUDA; 575 or newer supports"
    echo "CUDA $A_CUDA), reboot, and run this script again. Without the update OpenMM cannot use this GPU with CUDA."
    exit 1
elif version_ge "$cuda" "$A_CUDA"; then
    say "The NVIDIA driver supports CUDA $cuda: installing combination A (CUDA $A_CUDA, OpenMM $A_OPENMM)."
elif version_ge "$cuda" "$B_CUDA"; then
    # CUDA 12.7 was never released (drivers of the 565 series report it), so take the newest of 12.6 and 12.8
    # that the driver can run.
    cuda_pin="cuda-version>=$B_CUDA,<=$cuda"
    openmm_pin="openmm=$B_OPENMM"
    say "The NVIDIA driver supports CUDA $cuda: installing combination B (CUDA 12.6 or 12.8, OpenMM $B_OPENMM)."
    echo "Combination A (CUDA $A_CUDA, OpenMM $A_OPENMM) would need driver 575 or newer; it is optional."
else
    cuda_pin="cuda-version=$C_CUDA"
    openmm_pin="openmm=$C_OPENMM"
    say "The NVIDIA driver supports CUDA $cuda: installing combination C (CUDA $C_CUDA, OpenMM $C_OPENMM)."
    echo "Combination A (CUDA $A_CUDA, OpenMM $A_OPENMM) would need driver 575 or newer; it is optional."
fi

if [ "$CHECK_ONLY" = 1 ]; then
    say "Check only: nothing was installed. Run 'bash scripts/install.sh' to install."
    exit 0
fi

# --- 3. Prefer the fast libmamba solver when conda has it (conda 23.10 and later use it by default).
if conda list -n base 2>/dev/null | grep -q '^conda-libmamba-solver'; then
    export CONDA_SOLVER=libmamba
else
    say "This conda has only the old 'classic' solver. It is slow and can use so much memory that the computer"
    echo "stops responding. Stop now (Ctrl+C) and add the fast solver first, then run this script again:"
    echo "    conda install -n base -c conda-forge conda-libmamba-solver"
    echo "Or install Miniforge (https://github.com/conda-forge/miniforge), which has it. Going on in 20 seconds."
    sleep 20
fi
if [ -n "$free_mb" ] && [ "$free_mb" -lt 4096 ]; then
    say "Little free memory."
    low_memory_note
fi

# --- 4. Create the environment, or repair the existing one.
create_env() {
    say "Creating the environment '$ENV_NAME' from environment.yml (${cuda_pin:-no CUDA}, ${openmm_pin:-OpenMM from pip})."
    spec_dir="$(mktemp -d)"
    spec="$spec_dir/environment.yml"
    # environment.yml holds combination A; replace its pins with the chosen ones, or drop them (an empty pin).
    # For AMD, OpenMM and pdbfixer come from pip below, so they are dropped too.
    sed -e "s|^  - cuda-version=.*|${cuda_pin:+  - $cuda_pin}|" -e "s|^  - openmm=.*|${openmm_pin:+  - $openmm_pin}|" \
        environment.yml | { if [ "$kind" = amd ]; then grep -v '^  - pdbfixer$'; else cat; fi; } | grep -v '^$' > "$spec"
    conda env create -n "$ENV_NAME" -f "$spec"
    rm -rf "$spec_dir"
}
env_exists() { conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; }
if env_exists && [ "${MDAGENT_FRESH:-0}" = 1 ]; then
    say "MDAGENT_FRESH=1: deleting the environment '$ENV_NAME' to create it again."
    conda env remove -y -n "$ENV_NAME"
fi
if ! env_exists; then
    create_env
elif [ "$kind" = amd ]; then
    say "The environment '$ENV_NAME' exists: replacing conda's OpenMM with OpenMM $H_OPENMM for ROCm $hip_major."
    for pkg in openmm pdbfixer cuda-version; do
        # Only conda's own copy; a copy from pip (channel "pypi") is replaced by pip below.
        if conda list -n "$ENV_NAME" "^$pkg\$" 2>/dev/null | grep "^$pkg " | grep -vq pypi; then
            conda remove -y -n "$ENV_NAME" --force "$pkg"
        fi
    done
else
    pins="$cuda_pin $openmm_pin"
    say "The environment '$ENV_NAME' exists: setting it to ${pins# }."
    # shellcheck disable=SC2086  # the pins have no spaces; an empty one must vanish
    if ! conda install -y -n "$ENV_NAME" -c conda-forge $pins; then
        say "conda could not change the existing environment '$ENV_NAME' to ${pins# }."
        echo "This happens when it holds CUDA parts of another major version. Create it again with:"
        echo "    MDAGENT_FRESH=1 bash scripts/install.sh"
        echo "This deletes only the environment; your runs and structures are in the MDAgent1 folder and stay."
        exit 1
    fi
fi
ENV_PREFIX="$(conda run -n "$ENV_NAME" python -c 'import sys; print(sys.prefix)')"
BIN="$ENV_PREFIX/bin"

if [ "$kind" = amd ]; then
    say "Installing OpenMM $H_OPENMM with the HIP platform (ROCm $hip_major) and pdbfixer $H_PDBFIXER from pip."
    conda run -n "$ENV_NAME" python -m pip install --upgrade "openmm[hip$hip_major]==$H_OPENMM" "pdbfixer==$H_PDBFIXER"
    # The HIP platform loads libamdhip64.so.N from ROCm. When ROCm did not register its library folder with the
    # system, add it whenever the environment is activated (and remove it again on deactivate).
    if ! ldconfig -p 2>/dev/null | grep -q "libamdhip64\.so\.$hip_major "; then
        mkdir -p "$ENV_PREFIX/etc/conda/activate.d" "$ENV_PREFIX/etc/conda/deactivate.d"
        cat > "$ENV_PREFIX/etc/conda/activate.d/mdagent-rocm.sh" <<EOF
export MDAGENT_LD_BEFORE="\${LD_LIBRARY_PATH:-}"
export LD_LIBRARY_PATH="$rocm_path/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
EOF
        cat > "$ENV_PREFIX/etc/conda/deactivate.d/mdagent-rocm.sh" <<'EOF'
if [ -n "${MDAGENT_LD_BEFORE:-}" ]; then export LD_LIBRARY_PATH="$MDAGENT_LD_BEFORE"; else unset LD_LIBRARY_PATH; fi
unset MDAGENT_LD_BEFORE
EOF
        echo "Added $rocm_path/lib to LD_LIBRARY_PATH inside '$ENV_NAME'."
    fi
fi

# --- 5. Auto-MD itself, then a check that OpenMM really runs on the GPU.
say "Installing Auto-MD into '$ENV_NAME'."
conda run -n "$ENV_NAME" python -m pip install -e . --quiet

say "Checking OpenMM."
conda run -n "$ENV_NAME" python -m openmm.testInstallation || true
platform_ok() {
    conda run -n "$ENV_NAME" python -c "
import sys
from mdagent.envcheck import try_platform
error = try_platform('$1')
print('$1 works.' if error is None else '$1 does not work: ' + error)
sys.exit(0 if error is None else 1)"
}
gpu_ok=1
if [ "$kind" = amd ]; then
    if ! platform_ok HIP; then
        gpu_ok=0
        say "OpenMM is installed, but its HIP platform does not work on this computer. Why it did not load:"
        conda run -n "$ENV_NAME" python -c "
import openmm
for failure in openmm.Platform.getPluginLoadFailures():
    print('   ', failure)"
        platform_ok OpenCL && echo "The OpenCL platform works (slower). Short tests can use it: --platform OpenCL"
        echo "Please send this whole output and the output of rocminfo to the person who invited you."
    fi
elif [ "$kind" = mac ]; then
    if ! platform_ok OpenCL; then
        gpu_ok=0
        say "OpenMM is installed, but OpenCL does not work on this Mac; Auto-MD would run on the CPU only."
        echo "Please send this whole output to the person who invited you."
    fi
elif [ "$use_cuda" = 1 ] && platform_ok CUDA; then
    :
elif [ -n "$cuda" ]; then
    gpu_ok=0
    say "OpenMM is installed, but CUDA does not work on this computer."
    if platform_ok OpenCL; then
        echo "The OpenCL platform works on this GPU (slower than CUDA). Short tests can use it:"
        echo "    mdagent run ... --platform OpenCL"
    fi
    echo "Please send this whole output and the output of nvidia-smi to the person who invited you."
fi

# --- 6. The language model for the chat. Its program lives in the environment's bin folder (on PATH after
# 'conda activate'), unless it is already on this computer.
exe() { if [ -x "$BIN/$1" ]; then echo "$BIN/$1"; else command -v "$1" 2>/dev/null || true; fi; }
logged_in() {   # claude auth status / codex login status: exit 0 when logged in
    local path; path="$(exe "$1")"
    [ -n "$path" ] || return 1
    if [ "$1" = claude ]; then env -u ANTHROPIC_API_KEY "$path" auth status >/dev/null 2>&1
    else "$path" login status >/dev/null 2>&1; fi
}
install_cli() {
    if [ -n "$(exe "$1")" ]; then return 0; fi
    if [ ! -x "$BIN/npm" ] || ! "$BIN/node" -e 'process.exit(+process.versions.node.split(".")[0] >= 22 ? 0 : 1)' 2>/dev/null; then
        say "Installing Node.js into '$ENV_NAME' (needed by the $1 program)."
        conda install -y -n "$ENV_NAME" -c conda-forge "nodejs>=22"
    fi
    say "Installing $1 into '$ENV_NAME'."
    if [ "$1" = claude ]; then "$BIN/npm" install -g --prefix "$ENV_PREFIX" @anthropic-ai/claude-code
    else "$BIN/npm" install -g --prefix "$ENV_PREFIX" @openai/codex; fi
}
log_in() {
    if logged_in "$1"; then echo "$1 is logged in."; return 0; fi
    if [ ! -t 0 ]; then
        echo "$1 is not logged in. Log in later with:  conda activate $ENV_NAME && $2"
        return 0
    fi
    say "Log in to $1 with your own account. A link appears: open it in a browser on any computer or phone,"
    echo "sign in, and paste the code back here if you are asked for one."
    if [ "$1" = claude ]; then env -u ANTHROPIC_API_KEY "$(exe claude)" auth login || true
    else "$(exe codex)" login --device-auth || true; fi
    if logged_in "$1"; then echo "$1 is logged in."
    else echo "$1 is not logged in yet. Try again later with:  conda activate $ENV_NAME && $2"; fi
}

choice="${MDAGENT_LLM:-}"
if [ -z "$choice" ]; then
    found=""
    [ -n "$(exe claude)" ] && found="claude"
    [ -n "$(exe codex)" ] && found="${found:+$found }codex"
    if [ -n "$found" ]; then
        choice="$found"
        say "Language model already on this computer: $found."
    elif [ -t 0 ]; then
        say "The chat needs one language model, with your own account (no API key needed):"
        echo "  1) Claude   (Claude Pro, Max, Team or Enterprise plan)"
        echo "  2) ChatGPT  (ChatGPT Plus, Pro, Team or Enterprise plan; the program is called Codex)"
        echo "  3) both"
        echo "  4) skip (I will install one myself)"
        read -r -p "Choose 1, 2, 3 or 4: " answer
        case "$answer" in 1) choice=claude ;; 2) choice=codex ;; 3) choice="claude codex" ;; *) choice=none ;; esac
    else
        choice=none
    fi
fi
[ "$choice" = both ] && choice="claude codex"
llm_ok=0
for name in $choice; do
    case "$name" in
        claude) install_cli claude && log_in claude "claude auth login" ;;
        codex)  install_cli codex && log_in codex "codex login --device-auth" ;;
        *) continue ;;
    esac
    logged_in "$name" && llm_ok=1
done

if [ "$llm_ok" = 0 ] && [ "$choice" != none ]; then
    say "No logged-in language model yet: the chat (mdagent start) needs Claude Code or Codex."
    echo "Run this script again and choose one, or log in later as shown above."
fi
if [ "$gpu_ok" = 1 ] && { [ "$llm_ok" = 1 ] || [ "$choice" = none ]; }; then
    say "Done. Start Auto-MD with:  conda activate $ENV_NAME && mdagent start"
else
    exit 1
fi
