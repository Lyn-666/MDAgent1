"""Which GPUs the replicas of one round can run on at the same time.

With several NVIDIA GPUs, each replica of a round runs in its own process on its own GPU (agent.run_loop, worker.py).
The total compute is the same; the waiting time falls by about the number of GPUs. With one GPU, or on another
platform (CPU, OpenCL), the replicas run one after another in the run's own process, as before.

The setting `gpus` (MDSettings, command-line option --gpus):
  "auto"   all GPUs this process may see (CUDA_VISIBLE_DEVICES if set, otherwise nvidia-smi)
  "0,2"    these GPUs
  "1"      one GPU only: no parallel replicas
"""

from __future__ import annotations

import os
import re
import subprocess


def parse(setting: str | None) -> str:
    """Check a --gpus value and return it in normal form. Raises ValueError with a plain reason."""
    s = (setting or "auto").strip().lower().replace(" ", "")
    if s in ("auto", "1"):
        return s
    if re.fullmatch(r"\d+(,\d+)*", s) and len(set(s.split(","))) == len(s.split(",")):
        return s
    raise ValueError(f"--gpus {setting!r}: use auto, 1, or a list of GPU numbers such as 0,1 (see nvidia-smi).")


def visible_gpus() -> list[str]:
    """The NVIDIA GPUs this process may use, as CUDA device numbers."""
    env = os.environ.get("CUDA_VISIBLE_DEVICES")
    if env is not None:
        return [x.strip() for x in env.split(",") if x.strip() and x.strip() != "-1"]
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=index", "--format=csv,noheader"],
                             capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.SubprocessError):
        return []
    if out.returncode != 0:
        return []
    return [line.strip() for line in out.stdout.splitlines() if line.strip().isdigit()]


def parallel_gpus(setting: str | None, platform: str | None) -> list[str]:
    """The GPUs to spread the replicas over, or [] to run them one after another in this process."""
    s = parse(setting)
    if s == "1":
        return []
    if platform is None:
        from .envcheck import fastest_platform

        platform = fastest_platform()
    if platform != "CUDA":
        return []
    gpus = visible_gpus() if s == "auto" else s.split(",")
    return gpus if len(gpus) > 1 else []
