"""Run the segments of one replica in its own process, on the GPU that CUDA_VISIBLE_DEVICES leaves visible.

agent.run_loop starts one worker per replica when several GPUs are available (devices.py):

    python -m mdagent.worker <job.json>

job.json: {"run_dir": ..., "replica": i, "md": {MDSettings}, "segments": [{"part", "seed", "ns", "start",
"full_interval_ps"}, ...]}. The segments run in order (a replica added later first catches up with earlier rounds).
Each finished segment leaves its .state.xml, so a stopped worker loses at most the segment it was running.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path


def run_job(job: dict) -> None:
    from .simulate import MDSettings, load_inputs, run_segment

    run_dir = Path(job["run_dir"])
    settings = MDSettings(**job["md"])
    files = load_inputs(run_dir)
    log = lambda text: print(text, flush=True)  # noqa: E731
    for seg in job["segments"]:
        start = (Path(seg["start"][0]), int(seg["start"][1])) if seg.get("start") else None
        run_segment(files, run_dir, job["replica"], seg["part"], seg["seed"], seg["ns"], settings, log,
                    start_frame=start, full_interval_ps=seg.get("full_interval_ps"))


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    run_job(json.loads(Path(argv[0]).read_text()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
