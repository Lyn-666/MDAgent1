"""MDAgent's protein-only CHARMM36m copy (mdagent/data, for OpenMM 8.2) gives the same energies and forces as the full file.

The comparison needs OpenMM 8.3 or newer, where the full charmm36_2024.xml exists.
"""

import dataclasses
from pathlib import Path

import openmm
import pytest
from openmm import app

from mdagent import build
from mdagent.build import FORCEFIELDS, SetupOptions, build_system
from mdagent.peptide import parse_sequence, write_pdb

DATA = Path(build.__file__).parent / "data"
TRIMMED = (str(DATA / "charmm36m_protein.xml"), str(DATA / "charmm36m_water.xml"))
FULL = ("charmm36_2024.xml", "charmm36_2024/water.xml")

pytestmark = pytest.mark.skipif(not (Path(app.__file__).parent / "data" / "charmm36_2024.xml").exists(),
                                reason="needs OpenMM 8.3+ (full charmm36_2024.xml)")

# All 20 amino acids, a proline after a glycine, and extra His/Asp/Glu/Lys/Cys for the variants below.
SEQUENCE = "ACDEFGHIKLMNPQRSTVWYHHDEKGPC"
VARIANTS = {"A:7": "HID", "A:21": "HIE", "A:22": "HIP", "A:23": "ASH", "A:24": "GLH", "A:25": "LYN"}


def _protein(termini):
    """One fast build with the trimmed copy; then the protein alone (water and ions use an identical file)."""
    old = FORCEFIELDS["charmm36m"]
    FORCEFIELDS["charmm36m"] = dataclasses.replace(old, files=TRIMMED)
    try:
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            pdb = write_pdb(parse_sequence(SEQUENCE), Path(tmp) / "pep.pdb", "helix")
            built = build_system(pdb, SetupOptions(forcefield="charmm36m", padding_nm=0.8, termini=termini,
                                                   protonation=dict(VARIANTS)))
    finally:
        FORCEFIELDS["charmm36m"] = old
    modeller = app.Modeller(built.topology, built.positions)
    modeller.delete([r for r in modeller.topology.residues() if r.name in ("HOH", "NA", "CL")])
    return modeller


def _energies_and_forces(files, topology, positions):
    """Energy of every force term and the force on every atom, on the exact Reference platform."""
    system = app.ForceField(*files).createSystem(topology, nonbondedMethod=app.NoCutoff)
    for i, force in enumerate(system.getForces()):
        force.setForceGroup(i)
    context = openmm.Context(system, openmm.VerletIntegrator(0.001), openmm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)
    kj = openmm.unit.kilojoule_per_mole
    terms = {}
    for i, force in enumerate(system.getForces()):
        terms[force.getName()] = context.getState(getEnergy=True, groups={i}).getPotentialEnergy().value_in_unit(kj)
    forces = context.getState(getForces=True).getForces(asNumpy=True).value_in_unit(kj / openmm.unit.nanometer)
    return terms, forces


def _same_system(modeller):
    """The Lennard-Jones type indices differ (the full file has more types), so compare physics, not files."""
    (ta, fa), (tb, fb) = (_energies_and_forces(f, modeller.topology, modeller.positions) for f in (FULL, TRIMMED))
    assert ta.keys() == tb.keys()
    for name in ta:
        assert tb[name] == pytest.approx(ta[name], rel=1e-9, abs=1e-6), name
    assert abs(fa - fb).max() < 1e-5
    return True


@pytest.mark.slow
@pytest.mark.parametrize("termini", ["capped", "charged"])
def test_trimmed_copy_gives_the_same_system(termini):
    modeller = _protein(termini)
    his = {r.index + 1: {a.name for a in r.atoms()} & {"HD1", "HE2"} for r in modeller.topology.residues()
           if r.name == "HIS"}
    assert [his[7], his[21], his[22]] == [{"HD1"}, {"HE2"}, {"HD1", "HE2"}]      # HSD, HSE, HSP
    assert _same_system(modeller)


@pytest.mark.slow
def test_trimmed_copy_handles_a_disulfide_bond():
    modeller = _protein("charged")
    cys = lambda: [r for r in modeller.topology.residues() if r.name == "CYS"]  # noqa: E731
    assert len(cys()) == 2
    modeller.delete([a for r in cys() for a in r.atoms() if a.name in ("HG", "HG1")])
    modeller.topology.addBond(*[a for r in cys() for a in r.atoms() if a.name == "SG"])
    assert _same_system(modeller)


def test_water_and_ion_file_is_openmms():
    assert Path(TRIMMED[1]).read_bytes() == (Path(app.__file__).parent / "data" / FULL[1]).read_bytes()
