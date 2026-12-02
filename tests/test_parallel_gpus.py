"""Replicas of one round on several GPUs at the same time (devices.py, worker.py, agent.round_jobs/run_parallel).

There is no GPU here: the scheduling is tested with a small fake worker, and the real worker with one tiny segment
on the CPU.
"""

import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from mdagent import agent, devices
from mdagent.simulate import MDSettings, part_path

DATA = Path(__file__).resolve().parent / "data"


def test_gpu_setting_is_checked():
    assert devices.parse(None) == "auto" and devices.parse(" 0, 2 ") == "0,2" and devices.parse("1") == "1"
    for bad in ("two", "0,0", "-1", "0;1"):
        with pytest.raises(ValueError):
            devices.parse(bad)


def test_parallel_only_on_cuda_or_hip_with_two_or_more_gpus(monkeypatch):
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0,1,3")
    assert devices.parallel_gpus("auto", "CUDA") == ("CUDA", ["0", "1", "3"])
    assert devices.parallel_gpus("0,2", "CUDA") == ("CUDA", ["0", "2"])
    assert devices.parallel_gpus("1", "CUDA") == ("CUDA", [])          # Turned off.
    assert devices.parallel_gpus("auto", "CPU") == ("CPU", [])         # Not on the CPU or OpenCL.
    assert devices.parallel_gpus("auto", "OpenCL") == ("OpenCL", [])
    monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "0")
    assert devices.parallel_gpus("auto", "CUDA") == ("CUDA", [])       # One GPU: as before.
    monkeypatch.setenv("HIP_VISIBLE_DEVICES", "1,2")                    # AMD reads its own variable.
    assert devices.parallel_gpus("auto", "HIP") == ("HIP", ["1", "2"])


def test_amd_gpus_are_counted_from_rocminfo(monkeypatch):
    import subprocess

    monkeypatch.delenv("HIP_VISIBLE_DEVICES", raising=False)
    listing = "  Name:                    AMD EPYC 7763\n  Name:                    gfx90a\n  Name:   gfx90a\n"
    monkeypatch.setattr(devices.subprocess, "run",
                        lambda cmd, **k: subprocess.CompletedProcess(cmd, 0, listing, ""))
    assert devices.visible_gpus("HIP") == ["0", "1"]


def test_fixed_platform_order(monkeypatch):
    from mdagent import envcheck

    for names, chosen in [(["Reference", "CPU", "OpenCL", "HIP"], "HIP"), (["Reference", "CPU", "OpenCL"], "OpenCL"),
                          (["Reference", "CPU", "OpenCL", "CUDA"], "CUDA"), (["Reference", "CPU"], "CPU")]:
        monkeypatch.setattr(envcheck, "available_platforms", lambda names=names: names)
        assert envcheck.fastest_platform() == chosen


def test_visible_gpus_reads_nvidia_smi(monkeypatch):
    import subprocess

    monkeypatch.delenv("CUDA_VISIBLE_DEVICES", raising=False)
    monkeypatch.setattr(devices.subprocess, "run",
                        lambda *a, **k: subprocess.CompletedProcess(a, 0, "0\n1\n", ""))
    assert devices.visible_gpus() == ["0", "1"]

    def missing(*a, **k):
        raise FileNotFoundError
    monkeypatch.setattr(devices.subprocess, "run", missing)
    assert devices.visible_gpus() == []


def _state(n, rounds=()):
    return SimpleNamespace(n_replicas=n, sampling="plain", rounds_ns=list(rounds), base_seed=7)


def test_jobs_catch_up_added_replicas_and_skip_finished_parts(tmp_path):
    for i in range(3):
        part_path(tmp_path, i, 0, ".state.xml").write_text("x")
    part_path(tmp_path, 1, 1, ".state.xml").write_text("x")      # Replica 1 already finished round 2.
    jobs = agent.round_jobs(tmp_path, _state(4, [2.0]), 1, 3.0, None, None, lambda line: None)
    assert [j["replica"] for j in jobs] == [0, 2, 3]
    assert [(s["part"], s["ns"], s["seed"]) for s in jobs[2]["segments"]] == [(0, 2.0, 10), (1, 3.0, 1010)]
    assert [(s["part"], s["seed"]) for s in jobs[0]["segments"]] == [(1, 1007)]


FAKE_WORKER = """
import json, os, sys, time
job = json.load(open(sys.argv[1]))
out = os.path.join(job["run_dir"], "log_%d.json" % job["replica"])
start = time.time()
print("working", flush=True)
time.sleep(0.6)
json.dump({"gpu": os.environ["CUDA_VISIBLE_DEVICES"], "start": start, "end": time.time(),
           "platform": job["md"]["platform"]}, open(out, "w"))
sys.exit(3 if job["replica"] == int(os.environ.get("FAIL", "-1")) else 0)
"""


def _fake(tmp_path):
    script = tmp_path / "fake_worker.py"
    script.write_text(FAKE_WORKER)
    return [sys.executable, str(script)]


def _jobs(tmp_path, n):
    return [{"run_dir": str(tmp_path), "replica": i, "segments": []} for i in range(n)]


def test_replicas_run_at_the_same_time_one_per_gpu(tmp_path):
    lines = []
    agent.run_parallel(tmp_path, MDSettings(), _jobs(tmp_path, 3), ["0", "1"], lines.append,
                       command=_fake(tmp_path))
    logs = [json.loads((tmp_path / f"log_{i}.json").read_text()) for i in range(3)]
    assert all(entry["platform"] == "CUDA" for entry in logs)
    # Never two replicas on one GPU at the same time; never more than two at once.
    for a in logs:
        for b in logs:
            if a is not b and a["gpu"] == b["gpu"]:
                assert a["end"] <= b["start"] or b["end"] <= a["start"]
    times = sorted([(e["start"], 1) for e in logs] + [(e["end"], -1) for e in logs])
    running = peak = 0
    for _, step in times:
        running += step
        peak = max(peak, running)
    assert peak == 2
    assert any(line.startswith("[GPU ") and line.endswith("working") for line in lines)


def test_amd_workers_see_one_gpu_each_through_hip_visible_devices(tmp_path, monkeypatch):
    script = tmp_path / "fake_hip_worker.py"
    script.write_text("import json, os, sys\njob = json.load(open(sys.argv[1]))\n"
                      "json.dump({'gpu': os.environ['HIP_VISIBLE_DEVICES'], 'platform': job['md']['platform'],"
                      " 'cuda': os.environ.get('CUDA_VISIBLE_DEVICES')},"
                      " open(os.path.join(job['run_dir'], 'log_%d.json' % job['replica']), 'w'))\n")
    monkeypatch.delenv("CUDA_VISIBLE_DEVICES", raising=False)
    agent.run_parallel(tmp_path, MDSettings(), _jobs(tmp_path, 2), ["0", "1"], lambda line: None,
                       command=[sys.executable, str(script)], platform="HIP")
    logs = [json.loads((tmp_path / f"log_{i}.json").read_text()) for i in range(2)]
    assert sorted(e["gpu"] for e in logs) == ["0", "1"]
    assert all(e["platform"] == "HIP" and e["cuda"] is None for e in logs)


def test_a_failed_replica_is_reported_after_the_others_finish(tmp_path, monkeypatch):
    monkeypatch.setenv("FAIL", "1")
    with pytest.raises(RuntimeError, match="replica 1 on GPU"):
        agent.run_parallel(tmp_path, MDSettings(), _jobs(tmp_path, 3), ["0", "1"], lambda line: None,
                           command=_fake(tmp_path))
    assert all((tmp_path / f"log_{i}.json").exists() for i in range(3))


def test_run_loop_uses_the_gpus_and_records_them(tmp_path, monkeypatch):
    from mdagent.agent import Decision, LoopSettings, RunState

    seen = []

    def fake_parallel(run_dir, md, jobs, gpus, log, command=None, platform="CUDA"):
        seen.append(([j["replica"] for j in jobs], gpus))
        for j in jobs:
            for s in j["segments"]:
                part_path(run_dir, j["replica"], s["part"], ".state.xml").write_text("x")
    monkeypatch.setattr(agent, "run_parallel", fake_parallel)
    monkeypatch.setattr(agent.devices, "parallel_gpus", lambda setting, platform: ("CUDA", ["0", "1"]))
    monkeypatch.setattr(agent, "_diagnose_and_decide", lambda run_dir, state: ([], [Decision("x", "done", "ok")], 0.0))
    monkeypatch.setattr(agent, "_record", lambda *a, **k: "")
    monkeypatch.setattr(agent, "format_report", lambda *a, **k: "")
    state = RunState(pdb="x", target_description="t", target=[], n_replicas=3, base_seed=1, md=MDSettings(),
                     loop=LoopSettings(first_ns=1.0))
    agent.run_loop(tmp_path, state, files=object(), log=lambda line: None)
    assert seen == [([0, 1, 2], ["0", "1"])]
    assert state.notes["rounds"][0]["n_gpus"] == 2

    from mdagent.cost import of_run
    one = dict(json.loads((tmp_path / "run.json").read_text()))
    two = of_run(one)
    for r in one["notes"]["rounds"]:
        r["n_gpus"] = 1
    single = of_run(one)
    assert two.compute_ns == single.compute_ns and two.wall_ns < single.wall_ns   # Same compute, shorter wait.


def test_old_run_settings_still_load():
    assert MDSettings(**{"equilibration_ps": 600.0, "platform": None}).gpus == "auto"


@pytest.mark.slow
def test_worker_runs_its_segments_in_order(tmp_path):
    """The real worker, on the CPU (the parent normally sets CUDA; here the job says CPU)."""
    from dataclasses import asdict

    from mdagent import worker
    from mdagent.build import SetupOptions, build_system
    from mdagent.simulate import write_inputs

    built = build_system(DATA / "fragment_108-114.pdb", SetupOptions(forcefield="amber14", padding_nm=0.8))
    write_inputs(built, tmp_path)
    md = MDSettings(equilibration_ps=1.0, save_interval_ps=0.5, platform="CPU")
    job = {"run_dir": str(tmp_path), "replica": 0, "md": asdict(md),
           "segments": [{"part": p, "seed": 1 + p, "ns": 0.002, "start": None, "full_interval_ps": None}
                        for p in (0, 1)]}
    path = tmp_path / "job.json"
    path.write_text(json.dumps(job))
    started = time.time()
    assert worker.main([str(path)]) == 0
    for p in (0, 1):
        assert part_path(tmp_path, 0, p, ".state.xml").stat().st_mtime >= started


def test_the_chat_form_passes_the_gpus():
    pytest.importorskip("pydantic")
    from mdagent.llm import RunPlan, to_argv

    plan = RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", gpus="0, 2")
    argv = to_argv(plan, "x.pdb", "runs/a")
    assert argv[argv.index("--gpus") + 1] == "0,2"
    with pytest.raises(ValueError):
        to_argv(RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", gpus="all of them"),
                "x.pdb", "runs/a")
