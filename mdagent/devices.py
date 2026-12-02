"""Which GPUs the replicas of one round can run on at the same time.

With several NVIDIA GPUs (CUDA) or AMD GPUs (HIP), each replica of a round runs in its own process on its own GPU
(agent.run_loop, worker.py). The total compute is the same; the waiting time falls by about the number of GPUs. With one GPU, or on another
platform (CPU, OpenCL), the replicas run one after another in the run's own process, as before.

The setting `gpus` (MDSettings, command-line option --gpus):
  "auto"   all GPUs this process may see (CUDA_VISIBLE_DEVICES or HIP_VISIBLE_DEVICES if set, otherwise
           nvidia-smi or rocminfo)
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


VISIBLE = {"CUDA": "CUDA_VISIBLE_DEVICES", "HIP": "HIP_VISIBLE_DEVICES"}   # how a worker sees only its own GPU


def visible_gpus(platform: str = "CUDA") -> list[str]:
    """The GPUs this process may use with this platform, as device numbers."""
    env = os.environ.get(VISIBLE[platform])
    if env is not None:
        return [x.strip() for x in env.split(",") if x.strip() and x.strip() != "-1"]
    if platform == "CUDA":
        command = ["nvidia-smi", "--query-gpu=index", "--format=csv,noheader"]
    else:
        command = ["rocminfo"]
    try:
        out = subprocess.run(command, capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.SubprocessError):
        return []
    if out.returncode != 0:
        return []
    if platform == "CUDA":
        return [line.strip() for line in out.stdout.splitlines() if line.strip().isdigit()]
    # rocminfo lists every agent (CPUs too); the GPUs are the agents named gfx..., in device order.
    n = sum(1 for line in out.stdout.splitlines() if re.match(r"\s*Name:\s*gfx", line))
    return [str(i) for i in range(n)]


def parallel_gpus(setting: str | None, platform: str | None) -> tuple[str, list[str]]:
    """(platform, GPUs) to spread the replicas over; the list is empty to run them one after another here."""
    s = parse(setting)
    if platform is None:
        from .envcheck import fastest_platform

        platform = fastest_platform()
    if s == "1" or platform not in VISIBLE:
        return platform, []
    gpus = visible_gpus(platform) if s == "auto" else s.split(",")
    return platform, (gpus if len(gpus) > 1 else [])
