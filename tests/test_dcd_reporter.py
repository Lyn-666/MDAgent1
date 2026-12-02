"""ProteinDCDReporter: the protein-only trajectory writer that also works on OpenMM 8.2."""

import openmm
import pytest
from openmm import app, unit

from mdagent.simulate import ProteinDCDReporter

md = pytest.importorskip("mdtraj")


def _water_box_simulation():
    """A tiny periodic system: 30 waters; atoms 0-8 (three waters) play the role of the protein."""
    modeller = app.Modeller(app.Topology(), [])
    ff = app.ForceField("amber14/tip3p.xml")
    modeller.addSolvent(ff, boxSize=openmm.Vec3(1.0, 1.0, 1.0) * unit.nanometer)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.PME, nonbondedCutoff=0.4 * unit.nanometer,
                             constraints=app.HBonds)
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picosecond)
    integrator.setRandomNumberSeed(1)
    sim = app.Simulation(modeller.topology, system, integrator, openmm.Platform.getPlatformByName("Reference"))
    sim.context.setPositions(modeller.positions)
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, 1)
    return sim


def test_writes_only_the_subset_with_the_box(tmp_path):
    sim = _water_box_simulation()
    subset = list(range(9))
    sim.reporters.append(ProteinDCDReporter(str(tmp_path / "p.dcd"), 5, subset))
    sim.step(20)
    sim.reporters[0].close()
    pdb = tmp_path / "top.pdb"
    sub = md.Topology.from_openmm(sim.topology).subset(subset)
    md.Trajectory([[[0, 0, 0]] * 9], sub).save_pdb(str(pdb))
    t = md.load(str(tmp_path / "p.dcd"), top=str(pdb))
    assert t.n_frames == 4 and t.n_atoms == 9
    assert t.unitcell_lengths[0] == pytest.approx([1.0, 1.0, 1.0], abs=0.1)
    last = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    box = t.unitcell_lengths[0]
    diff = t.xyz[-1] - last[:9]
    assert abs(diff - box * (diff / box).round()).max() < 1e-3      # equal up to whole box lengths (wrapping)


@pytest.mark.skipif(tuple(int(x) for x in openmm.__version__.split(".")[:2]) < (8, 3),
                    reason="DCDReporter(atomSubset) exists only from OpenMM 8.3")
def test_same_file_as_openmm_subset_reporter(tmp_path):
    sim = _water_box_simulation()
    subset = [0, 1, 2, 6, 7, 8]
    ours, theirs = tmp_path / "ours.dcd", tmp_path / "theirs.dcd"
    sim.reporters += [ProteinDCDReporter(str(ours), 4, subset), app.DCDReporter(str(theirs), 4, atomSubset=subset)]
    sim.step(12)
    sim.reporters[0].close()
    sim.reporters[1]._out.close()
    assert ours.read_bytes() == theirs.read_bytes()
