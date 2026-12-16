"""Adaptive sampling of backbone items (rama:, turn:), and the alanine dipeptide (Ac-A-NH2) it is used on.

- Segments that start in a rare basin on purpose: populations from the Markov state model, not time fractions.
- The precision check of adaptive items takes an uncertainty.Precision (it compared a float with it before).
- A capped chain end under CHARMM: the cap is merged into the end residue (CY, NT), and phi / psi still exist.
- One residue with both caps can be built (PDBFixer alone cannot place its caps).
"""

import sys
from pathlib import Path

import numpy as np
import pytest

md = pytest.importorskip("mdtraj")

from mdagent.backbone import diagnose_backbone_segments  # noqa: E402
from mdagent.basins import dihedral_atoms, parse_sets  # noqa: E402
from mdagent.peptide import parse_sequence  # noqa: E402
from mdagent.uncertainty import Precision  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
CENTRES = {"alpha_R": (-63.0, -43.0), "beta": (-120.0, 130.0), "alpha_L": (60.0, 45.0)}


def _segments(rng, n_seg=300, length=60, start_rare=True):
    """Segments of a reversible 3-basin chain (alpha_R, beta, alpha_L) with stationary populations 0.6, 0.35,
    0.05. Half of the segments start in the rare alpha_L basin, as adaptive restarts would."""
    pi = np.array([0.6, 0.35, 0.05])
    k = np.array([[0, 0.02, 0.002], [0, 0, 0.004], [0, 0, 0]])   # rates i -> j (i < j); detailed balance gives j -> i
    t = np.zeros((3, 3))
    for i in range(3):
        for j in range(i + 1, 3):
            t[i, j] = k[i, j]
            t[j, i] = k[i, j] * pi[i] / pi[j]
    for i in range(3):
        t[i, i] = 1 - t[i].sum()
    names = list(CENTRES)
    segs = []
    for s in range(n_seg):
        state = 2 if (start_rare and s % 2 == 0) else rng.choice(3, p=pi)
        frames = []
        for _ in range(length):
            frames.append(CENTRES[names[state]])
            state = rng.choice(3, p=t[state])
        segs.append(np.array(frames) + rng.normal(0, 8, (length, 2)))
    return pi, segs


def test_segment_populations_come_from_the_markov_model_not_the_time_fractions():
    rng = np.random.default_rng(4)
    pi, segs = _segments(rng)
    spec = parse_sets(["rama:A:1"])[0]
    reports = diagnose_backbone_segments({spec.label: (spec, segs)}, ns_per_replica=1.0, n_replicas=4,
                                         precision=Precision(0.05, "confidence", 0.05, 3))
    (r,) = reports
    assert r.extra["populations_from"] == "Markov state model of the segments"
    assert "landscape" in r.extra["not_estimated"]
    time_fraction = np.mean(np.concatenate([np.argmin([[np.hypot(*(f - np.array(c))) for c in CENTRES.values()]
                                                       for f in seg], axis=1) for seg in segs]) == 2)
    assert time_fraction > 0.10                      # The restarts over-count the rare basin ...
    assert abs(r.populations["alpha_L"] - pi[2]) < 0.04   # ... the Markov model does not.
    assert abs(r.populations["alpha_R"] - pi[0]) < 0.08
    assert r.verdict in ("ok", "imprecise")         # judged against the Precision without a TypeError


def test_adaptive_chi1_precision_check_takes_a_precision_object():
    from mdagent.diagnose import ResidueReport, judge_pooled, msm_judge

    rng = np.random.default_rng(1)
    segs = [rng.choice(3, size=50, p=[0.5, 0.3, 0.2]) for _ in range(6)]   # many changes, few segments
    r = ResidueReport("A", 1, "VAL", [10] * 6, [{} for _ in segs], ["g+"] * 6)
    judge_pooled(r, min_total_flips=8)
    assert r.verdict == "ok"
    msm_judge(r, segs, ["g+", "t", "g-"], Precision(0.001, "confidence", 0.05, 3))
    assert r.verdict == "imprecise" and "half-width" in r.reason


def test_capped_end_under_charmm_uses_the_merged_cap_atoms():
    top = md.Topology()
    chain = top.add_chain()
    res = top.add_residue("ALA", chain, resSeq=1)
    for name, el in [("CY", "C"), ("OY", "O"), ("CAY", "C"), ("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"),
                     ("CB", "C"), ("NT", "N"), ("CAT", "C")]:
        top.add_atom(name, md.element.get_by_symbol(el), res)
    spec = parse_sets(["rama:1"])[0]
    names = [[top.atom(i).name for i in q] for q in dihedral_atoms(top, spec)]
    assert names == [["CY", "N", "CA", "C"], ["N", "CA", "C", "NT"]]


def test_one_residue_needs_both_caps():
    p = parse_sequence("Ac-A-NH2")
    assert p.residues == ["ALA"] and p.n_cap and p.c_cap
    for bad in ("A", "Ac-A", "A-NH2"):
        with pytest.raises(ValueError, match="at least 2 residues"):
            parse_sequence(bad)


@pytest.mark.slow
@pytest.mark.parametrize("forcefield", ["amber14", "charmm36m"])
def test_alanine_dipeptide_builds_with_phi_and_psi(tmp_path, forcefield):
    from mdagent.build import SetupOptions, build_system
    from mdagent.peptide import write_pdb

    pdb = write_pdb(parse_sequence("Ac-A-NH2"), tmp_path / "ala2.pdb")
    built = build_system(pdb, SetupOptions(forcefield=forcefield), cap_ends={"A": (True, True)})
    from openmm import unit

    top = md.Topology.from_openmm(built.topology)
    xyz = np.array([[list(v) for v in built.positions.value_in_unit(unit.nanometer)]])
    t = md.Trajectory(xyz, top)
    spec = parse_sets(["rama:A:1"])[0]
    phi, psi = np.degrees(md.compute_dihedrals(t, dihedral_atoms(t.topology, spec)))[0]
    assert abs(phi + 135) < 1 and abs(psi - 135) < 1


@pytest.mark.slow
def test_adaptive_backbone_round_chooses_starts_from_phi_psi(tmp_path, monkeypatch):
    from dataclasses import asdict

    from test_adaptive import _fake_adaptivepy

    from mdagent.agent import LoopSettings, RunState, run_all
    from mdagent.build import SetupOptions, build_system
    from mdagent.simulate import MDSettings, SystemFiles, write_inputs

    calls = []
    monkeypatch.setitem(sys.modules, "adaptivepy", _fake_adaptivepy(calls))
    pdb = DATA / "fragment_108-114.pdb"
    opts = SetupOptions(forcefield="amber14", padding_nm=0.8)
    built = build_system(pdb, opts)
    write_inputs(built, tmp_path)
    state = RunState(
        pdb=str(pdb), target_description="test", target=[("A", 110), ("A", 111)],
        n_replicas=2, base_seed=1, backbone=["rama:A:110", "rama:A:111"],
        goal={"quantity": "backbone_basins", "allocation": "rounds", "permissions": ["stop_early"]},
        md=MDSettings(equilibration_ps=1.0, save_interval_ps=0.5, platform="CPU"),
        loop=LoopSettings(first_ns=0.002, extend_ns=0.002, max_ns=0.004, no_flip_patience_ns=1.0),
        setup=asdict(opts), enhanced={"enabled": False}, sampling="adaptive",
        adaptive={"policy": "least_counts", "n_clusters": 2, "full_interval_ps": 0.5},
    )
    state.save(tmp_path)
    decisions, _ = run_all(tmp_path, state, SystemFiles(built.topology, built.positions, built.system), print)

    assert len(calls) == 1 and calls[0][1] == [4, 4]
    feats = sorted((tmp_path / "adaptive" / "round_002" / "features").glob("traj_*.npy"))
    assert np.load(feats[0]).shape[1] == 8          # sin and cos of phi and psi of two residues
    import json

    status = json.loads((tmp_path / "status.json").read_text())
    items = {r["name"]: r for r in status["residues"]}
    assert set(items) == {"rama:A:110", "rama:A:111"}
    assert all(r["extra"]["populations_from"] == "Markov state model of the segments" for r in items.values())
