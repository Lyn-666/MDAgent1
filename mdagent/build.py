"""Build a simulation-ready system from a protein PDB file.

All choices are in one SetupOptions object. Each choice has a default.
The command line fills SetupOptions now; a chat interface can fill the same
object later.

Steps:
1. Remove ligands, ions and crystal waters.
2. Report missing residues. Model missing residues inside a chain. Do not
   model missing residues at chain ends (they are usually disordered).
3. Add missing heavy atoms. Remove any hydrogens in the input file.
4. Choose protonation states: defaults at the given pH, then PROPKA
   predictions (only if requested), then the user's manual choices.
5. Add hydrogens, a periodic water box, and ions.
6. Create the system with the nonbonded settings that belong to the force field.

Limitation: ligands are removed. The simulation is of the protein only.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import openmm
from openmm import app, unit
from pdbfixer import PDBFixer
from pdbfixer.pdbfixer import proteinResidues

from . import protonation

_PROTEIN = set(proteinResidues)


@dataclass(frozen=True)
class ForceFieldPreset:
    description: str
    files: tuple[str, ...]
    solvent_geometry: str        # Water model name that Modeller.addSolvent knows.
    cutoff_nm: float
    switch_nm: float | None      # Start of the Lennard-Jones switching function.
    dispersion_correction: bool  # Long-range correction for Lennard-Jones.


def _charmm36m_files() -> tuple[str, ...]:
    """OpenMM's CHARMM36m files (OpenMM 8.3 and newer), or Auto-MD's protein-only copy of them.

    OpenMM 8.2 (combination C of scripts/install.sh, for older NVIDIA drivers) does not have charmm36_2024.xml and
    runs out of memory reading it. mdagent/data holds a protein-only subset (scripts/trim_charmm36m.py) and the
    water and ion file, with unchanged parameters; tests/test_charmm_trim.py checks that both give the same system.
    """
    if (Path(app.__file__).parent / "data" / "charmm36_2024.xml").exists():
        return ("charmm36_2024.xml", "charmm36_2024/water.xml")
    data = Path(__file__).parent / "data"
    return (str(data / "charmm36m_protein.xml"), str(data / "charmm36m_water.xml"))


FORCEFIELDS = {
    "charmm36m": ForceFieldPreset(
        "CHARMM36m protein + CHARMM TIP3P water (July 2024 CHARMM release)",
        _charmm36m_files(),
        "tip3p", cutoff_nm=1.2, switch_nm=1.0, dispersion_correction=False),
    "amber14": ForceFieldPreset(
        "Amber ff14SB protein + TIP3P water",
        ("amber14-all.xml", "amber14/tip3p.xml"),
        "tip3p", cutoff_nm=1.0, switch_nm=None, dispersion_correction=True),
    "amber19": ForceFieldPreset(
        "Amber ff19SB protein + OPC water",
        ("amber19-all.xml", "amber19/opc.xml"),
        # OPC is a 4-site water. Modeller places 4-site TIP4P-Ew waters; the
        # OPC force field then assigns its own parameters.
        "tip4pew", cutoff_nm=1.0, switch_nm=None, dispersion_correction=True),
}
CATIONS = ("Na+", "K+")
BOX_SHAPES = ("cube", "dodecahedron", "octahedron")
TERMINI = ("auto", "charged", "capped")
LONG_GAP = 5          # A modeled gap longer than this gets a warning.
NEAR_TARGET = 4       # A modeled gap within this many residues of the target gets a warning.
MIN_BOX_FACTOR = 1.1  # The box must be at least 1.1 x (2 x cutoff) wide.


@dataclass
class SetupOptions:
    forcefield: str = "charmm36m"
    ph: float = 7.0
    ion_conc_molar: float = 0.15
    cation: str = "Na+"
    padding_nm: float = 1.0
    box_shape: str = "cube"
    check_protonation: bool = False
    protonation: dict[str, str] = field(default_factory=dict)  # "A:31" -> "HIP"
    hydrogen_mass_amu: float | None = None
    # Structure check (check.py) choices.
    chains: list[str] | None = None      # Keep only these protein chains. None: keep all.
    keep_tags: bool = False              # Keep tag residues at the chain ends.
    uniprot: str | None = None           # Reference sequence when the file has none.
    accept_problems: bool = False        # Build even if the structure check found problems.
    # Chain ends. "auto": a neutral cap (ACE at the N end, NME at the C end) where the structure is
    # missing residues at that end, so the end is not the real end of the protein; charged otherwise.
    # "charged": always NH3+ / COO-. "capped": always ACE / NME.
    termini: str = "auto"

    def validate(self) -> None:
        if self.forcefield not in FORCEFIELDS:
            raise ValueError(f"Unknown force field {self.forcefield!r}. Choose from {list(FORCEFIELDS)}.")
        if self.cation not in CATIONS:
            raise ValueError(f"Unknown cation {self.cation!r}. Choose from {list(CATIONS)}.")
        if self.box_shape not in BOX_SHAPES:
            raise ValueError(f"Unknown box shape {self.box_shape!r}. Choose from {list(BOX_SHAPES)}.")
        if not 0 <= self.ion_conc_molar <= 2:
            raise ValueError("Ion concentration must be between 0 and 2 M.")
        if not 0 < self.ph < 14:
            raise ValueError("pH must be between 0 and 14.")
        if self.termini not in TERMINI:
            raise ValueError(f"Unknown termini choice {self.termini!r}. Choose from {list(TERMINI)}.")
        if self.padding_nm < 0.8:
            raise ValueError("Padding below 0.8 nm lets the protein interact with its periodic image.")


@dataclass
class BuiltSystem:
    topology: app.Topology
    positions: unit.Quantity
    system: openmm.System
    notes: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def report(self) -> str:
        lines = list(self.notes)
        if self.warnings:
            lines.append("")
            lines += ["WARNING: " + w for w in self.warnings]
        return "\n".join(lines)


def _min_box_width_nm(vectors) -> float:
    """Smallest distance between opposite faces of a (possibly triclinic) box."""
    import numpy as np

    a, b, c = (np.array(v.value_in_unit(unit.nanometer)) for v in vectors)
    volume = abs(np.dot(a, np.cross(b, c)))
    return min(volume / np.linalg.norm(np.cross(b, c)),
               volume / np.linalg.norm(np.cross(c, a)),
               volume / np.linalg.norm(np.cross(a, b)))


def _amber14() -> app.ForceField:
    return app.ForceField(*FORCEFIELDS["amber14"].files)


def protein_atom_indices(topology: app.Topology) -> list[int]:
    """Atoms of amino acid residues. A residue counts as an amino acid when it has
    backbone atoms N, CA and C. This also works for Amber names such as HIE, CYX or ASH."""
    out = []
    for res in topology.residues():
        names = {a.name for a in res.atoms()}
        if res.name in _PROTEIN or res.name in ("ACE", "NME") or {"N", "CA", "C"} <= names:
            out.extend(a.index for a in res.atoms())
    return sorted(out)


def _gap_report(fixer: PDBFixer, target: set[tuple[str, int]], notes, warnings) -> set:
    """Describe missing residues, and drop the ones at chain ends.

    Returns the chain ends that miss residues, as (chain ID, "N" or "C").
    """
    chains = list(fixer.topology.chains())
    open_ends = set()
    for key in sorted(fixer.missingResidues):
        names = fixer.missingResidues[key]
        chain = chains[key[0]]
        residues = list(chain.residues())
        n = len(names)
        if key[1] == 0:
            first = int(residues[0].id) - n
            where, modeled = "N-terminal end", False
        elif key[1] == len(residues):
            first = int(residues[-1].id) + 1
            where, modeled = "C-terminal end", False
        else:
            first = int(residues[key[1] - 1].id) + 1
            where, modeled = "inside the chain", True
        last = first + n - 1
        span = f"chain {chain.id} residues {first}-{last} ({n} residues, {where})"
        if not modeled:
            notes.append(f"Missing {span}: not modeled, because chain ends are usually disordered.")
            del fixer.missingResidues[key]
            open_ends.add((chain.id, "N" if key[1] == 0 else "C"))
            continue
        notes.append(f"Missing {span}: modeled by PDBFixer.")
        near = any(c == chain.id and first - NEAR_TARGET <= r <= last + NEAR_TARGET for c, r in target)
        if n > LONG_GAP or near:
            reason = "it is long" if n > LONG_GAP else "it is near the target region"
            warnings.append(
                f"The modeled gap in {span} may be unreliable because {reason}. "
                "Consider a structure without this gap, for example an AlphaFold model.")
    return open_ends


def _add_caps(fixer: PDBFixer, opts: "SetupOptions", open_ends: set, cap_ends: dict | None, notes) -> None:
    """Put ACE / NME caps at the chain ends chosen by opts.termini.

    cap_ends (from the structure check) says, per chain, whether residues of the protein itself are
    missing at the N and C end; tags do not count. Without it, missing residues at an end count.
    """
    if opts.termini == "charged":
        notes.append("Chain ends: charged (NH3+ at the N end, COO- at the C end), as asked.")
        return
    capped, single = [], {}
    for ci, chain in enumerate(fixer.topology.chains()):
        residues = list(chain.residues())
        if not residues or not any(r.name in _PROTEIN for r in residues):
            continue
        for end, key in (("N", (ci, 0)), ("C", (ci, len(residues)))):
            if opts.termini == "capped":
                cap = True
            elif cap_ends is not None and chain.id in cap_ends:
                cap = cap_ends[chain.id][0 if end == "N" else 1]
            else:
                cap = (chain.id, end) in open_ends
            if cap:
                if len(residues) == 1:
                    single.setdefault(ci, set()).add(end)   # PDBFixer cannot place it; see _cap_single_residue.
                else:
                    fixer.missingResidues[key] = ["ACE"] if end == "N" else ["NME"]
                capped.append(f"{chain.id} {end}")
    if single:
        _cap_single_residue(fixer, single)
    if capped:
        notes.append(f"Chain ends capped with ACE (N end) / NME (C end), because the protein continues beyond "
                     f"them: {', '.join(capped)}. Other chain ends are charged (NH3+ / COO-).")
    else:
        notes.append("Chain ends: charged (NH3+ at the N end, COO- at the C end); they are the real ends.")


def _cap_single_residue(fixer: PDBFixer, ends: dict) -> None:
    """Cap chains of a single residue, such as the alanine dipeptide (Ac-A-NH2).

    PDBFixer places a missing end residue in the direction away from the other residues; with one residue there
    is no such direction (it divides by zero). So the heavy atoms of ACE (C, O, CH3) and NME (N, C) are placed here
    from the residue's N, CA, C and O with standard trans-peptide geometry (phi -135 degrees, psi from the
    carbonyl O). PDBFixer then adds the missing atoms as for any residue. `ends`: {chain index: {"N", "C"}}."""
    import numpy as np

    from .peptide import ANG_C_N_CA, ANG_CA_C_N, C_N, C_O, CA_C, N_CA, _place

    old_top, old_pos = fixer.topology, fixer.positions.value_in_unit(unit.nanometer)
    top, pos, amap = app.Topology(), [], {}

    def xyz(res, name):
        return np.array(old_pos[next(a.index for a in res.atoms() if a.name == name)])

    def add(res_name, chain, number, atoms):
        r = top.addResidue(res_name, chain, str(number))
        for name, element, x in atoms:
            top.addAtom(name, app.Element.getBySymbol(element), r)
            pos.append(openmm.Vec3(*x))

    for ci, chain in enumerate(old_top.chains()):
        new_chain = top.addChain(chain.id)
        for res in chain.residues():
            caps = ends.get(ci, set())
            if caps:
                n, ca, c = xyz(res, "N"), xyz(res, "CA"), xyz(res, "C")
            if "N" in caps:
                cp = _place(c, ca, n, C_N, ANG_C_N_CA, -135.0)        # C of ACE: phi = -135
                add("ACE", new_chain, int(res.id) - 1, [("C", "C", cp), ("O", "O", _place(ca, n, cp, C_O, 123.0, 0.0)),
                                       ("CH3", "C", _place(ca, n, cp, CA_C, ANG_CA_C_N, 180.0))])
            r = top.addResidue(res.name, new_chain, res.id, res.insertionCode)
            for a in res.atoms():
                amap[a] = top.addAtom(a.name, a.element, r, a.id)
                pos.append(openmm.Vec3(*old_pos[a.index]))
            if "C" in caps:
                names = {a.name for a in res.atoms()}
                psi = 135.0
                if "O" in names:   # N of the next residue is anti to O: psi = dihedral(N, CA, C, O) - 180
                    o = xyz(res, "O")
                    b0, b1, b2 = ca - n, c - ca, o - c
                    m0, m1 = np.cross(b0, b1), np.cross(b1, b2)
                    psi = np.degrees(np.arctan2(np.dot(np.cross(m0, m1), b1 / np.linalg.norm(b1)),
                                                np.dot(m0, m1))) - 180.0
                nn = _place(n, ca, c, C_N, ANG_CA_C_N, psi)
                add("NME", new_chain, int(res.id) + 1, [("N", "N", nn), ("C", "C", _place(ca, c, nn, N_CA, ANG_C_N_CA, 180.0))])
    for b in old_top.bonds():
        top.addBond(amap[b[0]], amap[b[1]])
    top.setPeriodicBoxVectors(old_top.getPeriodicBoxVectors())
    fixer.topology, fixer.positions = top, unit.Quantity(pos, unit.nanometer)


# Atom names of the caps when they become part of the end residue (CHARMM patches ACE and CT3).
_CHARMM_ACE = {"C": "CY", "O": "OY", "CH3": "CAY", "H1": "HY1", "H2": "HY2", "H3": "HY3"}
_CHARMM_NME = {"N": "NT", "H": "HNT", "C": "CAT", "H1": "HT1", "H2": "HT2", "H3": "HT3"}


def _merge_caps(topology: app.Topology) -> app.Topology:
    """CHARMM in OpenMM describes caps as patches on the end residue, not as residues of their own.

    Move the atoms of each ACE into the residue after it, and the atoms of each NME into the residue
    before it, with CHARMM atom names. The order of atoms does not change, so positions still fit.
    """
    new = app.Topology()
    new.setPeriodicBoxVectors(topology.getPeriodicBoxVectors())
    atom_map = {}
    for chain in topology.chains():
        c = new.addChain(chain.id)
        pending = []      # ACE atoms waiting for the next residue
        last = None
        for res in chain.residues():
            if res.name == "ACE":
                pending = list(res.atoms())
                continue
            if res.name == "NME" and last is not None:
                for a in res.atoms():
                    atom_map[a] = new.addAtom(_CHARMM_NME.get(a.name, a.name), a.element, last)
                continue
            r = new.addResidue(res.name, c, res.id, res.insertionCode)
            for a in pending:
                atom_map[a] = new.addAtom(_CHARMM_ACE.get(a.name, a.name), a.element, r)
            pending = []
            for a in res.atoms():
                atom_map[a] = new.addAtom(a.name, a.element, r, a.id)
            last = r
    for a, b in topology.bonds():
        new.addBond(atom_map[a], atom_map[b])
    return new


def _delete_residues(fixer: PDBFixer, keys: list[tuple[str, int, str]]) -> None:
    """Delete residues (chain, number, insertion code), for example tags found by the structure check."""
    wanted = {(c, n, i) for c, n, i in keys}
    modeller = app.Modeller(fixer.topology, fixer.positions)
    gone = [r for r in modeller.topology.residues()
            if (r.chain.id, int(r.id), (r.insertionCode or "").strip()) in wanted]
    modeller.delete(gone)
    fixer.topology, fixer.positions = modeller.topology, modeller.positions


def _chain_break_check(fixer: PDBFixer, warnings) -> None:
    """Find chain breaks that PDBFixer did not report.

    PDBFixer finds missing residues only from the SEQRES records. Without
    them, a gap is invisible, and the residues on both sides would be joined
    by one long peptide bond. We look for C(i)-N(i+1) distances above 2 Å.
    """
    pos = fixer.positions.value_in_unit(unit.angstrom)
    for ci, chain in enumerate(fixer.topology.chains()):
        residues = list(chain.residues())
        for k in range(len(residues) - 1):
            if (ci, k + 1) in fixer.missingResidues:
                continue  # A known gap that will be modeled.
            a, b = residues[k], residues[k + 1]
            c = next((x for x in a.atoms() if x.name == "C"), None)
            n = next((x for x in b.atoms() if x.name == "N"), None)
            if c is None or n is None:
                continue
            d = sum((pos[c.index][i] - pos[n.index][i]) ** 2 for i in range(3)) ** 0.5
            if d > 2.0:
                warnings.append(
                    f"Chain {chain.id} is broken between {a.name}{a.id} and {b.name}{b.id} "
                    f"(C-N distance {d:.1f} Å). The PDB file has no SEQRES information for this gap, "
                    "so it was not modeled, and the two residues would be joined by a stretched bond. "
                    "Fix the structure first, for example with an AlphaFold model.")


def build_system(
    pdb_path: str | Path,
    options: SetupOptions | None = None,
    target: list[tuple[str, int]] | None = None,
    remove_residues: list[tuple[str, int, str]] | None = None,
    cap_ends: dict | None = None,
) -> BuiltSystem:
    opts = options or SetupOptions()
    opts.validate()
    preset = FORCEFIELDS[opts.forcefield]
    target_set = set(target or [])
    notes: list[str] = [f"Force field: {preset.description}."]
    if any(f.endswith("charmm36m_protein.xml") for f in preset.files):
        notes.append("This OpenMM version has no charmm36_2024.xml, so Auto-MD uses its own protein-only copy of it "
                     "(same parameters).")
    warnings: list[str] = []

    fixer = PDBFixer(filename=str(pdb_path))
    if opts.chains:
        others = [c.id for c in fixer.topology.chains() if c.id not in opts.chains]
        fixer.removeChains(chainIds=others)
        notes.append(f"Kept chain(s) {', '.join(opts.chains)} only.")
    if remove_residues:
        _delete_residues(fixer, remove_residues)
        notes.append(f"Removed {len(remove_residues)} tag residue(s) at the chain ends.")
    removed = sorted({r.name for r in fixer.topology.residues()
                      if r.name not in _PROTEIN and r.name != "HOH"})
    fixer.removeHeterogens(keepWater=False)
    if removed:
        notes.append(f"Removed non-protein molecules: {', '.join(removed)}.")

    fixer.findMissingResidues()
    open_ends = _gap_report(fixer, target_set, notes, warnings)
    _chain_break_check(fixer, warnings)
    if not fixer.missingResidues:
        notes.append("No missing residues inside the chains.")
    _add_caps(fixer, opts, open_ends, cap_ends, notes)  # After the gap checks: caps are not gaps.

    fixer.findNonstandardResidues()
    if fixer.nonstandardResidues:
        names = ", ".join(sorted({r.name for r, _ in fixer.nonstandardResidues}))
        notes.append(f"Replaced nonstandard residues: {names}.")
    fixer.replaceNonstandardResidues()

    fixer.findMissingAtoms()
    n_missing_atoms = sum(len(v) for v in fixer.missingAtoms.values())
    if n_missing_atoms:
        notes.append(f"Added {n_missing_atoms} missing heavy atoms.")
    fixer.addMissingAtoms()

    modeller = app.Modeller(fixer.topology, fixer.positions)
    hydrogens = [a for a in modeller.topology.atoms()
                 if a.element is not None and a.element.symbol == "H"]
    if hydrogens:
        modeller.delete(hydrogens)
        notes.append(f"Removed {len(hydrogens)} hydrogens from the input, to add them again consistently.")

    variants = _choose_protonation(modeller, opts, target_set, notes, warnings)

    try:
        forcefield = app.ForceField(*preset.files)
    except ValueError as e:
        raise ValueError(f"This OpenMM version does not include the {opts.forcefield} files "
                         f"({', '.join(preset.files)}). Update OpenMM or choose another --forcefield.") from e
    # Without a force field, OpenMM places hydrogens with standard geometry.
    # Energy minimization before MD relaxes them. This is much faster for CHARMM.
    used = modeller.addHydrogens(None, pH=opts.ph, variants=variants)
    his = [f"{r.name}{r.id}->{v}" for r, v in zip(modeller.topology.residues(), used)
           if r.name == "HIS" and v]
    notes.append(f"Added hydrogens at pH {opts.ph:g}." + (f" Histidines: {', '.join(his)}." if his else ""))

    # addSolvent uses a force field only to get the net charge and the atom sizes
    # for placing water. These are the same in all presets for standard residues.
    # Setting up CHARMM templates is slow, so we use Amber for this step.
    solvation_ff = forcefield if preset.solvent_geometry != "tip3p" else _amber14()
    solute = app.Modeller(modeller.topology, modeller.positions)
    padding = opts.padding_nm
    min_width = MIN_BOX_FACTOR * 2 * preset.cutoff_nm
    while True:
        modeller = app.Modeller(solute.topology, solute.positions)
        modeller.addSolvent(
            solvation_ff,
            model=preset.solvent_geometry,
            padding=padding * unit.nanometer,
            boxShape=opts.box_shape,
            ionicStrength=opts.ion_conc_molar * unit.molar,
            positiveIon=opts.cation,
            negativeIon="Cl-",
            neutralize=True,
        )
        width = _min_box_width_nm(modeller.topology.getPeriodicBoxVectors())
        if width >= min_width:
            break
        padding = round(padding + 0.2, 3)
    if padding != opts.padding_nm:
        notes.append(
            f"Increased the padding from {opts.padding_nm:g} to {padding:g} nm. With {opts.padding_nm:g} nm "
            f"the box would be narrower than {min_width:.2f} nm (twice the {preset.cutoff_nm:g} nm cutoff "
            "plus 10%), and pressure coupling could shrink it below the cutoff limit.")
    n_water = sum(1 for r in modeller.topology.residues() if r.name == "HOH")
    salt = f"{opts.cation[:-1]}Cl"
    notes.append(
        f"Added a periodic water box ({opts.box_shape}, at least {padding:g} nm from the "
        f"protein to each face, {n_water} waters). Neutralized the charge and added "
        f"{salt} to {opts.ion_conc_molar:g} M.")

    kwargs = {}
    if preset.switch_nm is not None:
        kwargs["switchDistance"] = preset.switch_nm * unit.nanometer
    if opts.hydrogen_mass_amu:
        kwargs["hydrogenMass"] = opts.hydrogen_mass_amu * unit.amu
        notes.append(f"Hydrogen mass set to {opts.hydrogen_mass_amu:g} amu.")
    if opts.forcefield.startswith("charmm") and any(r.name in ("ACE", "NME") for r in modeller.topology.residues()):
        modeller.topology = _merge_caps(modeller.topology)
    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=preset.cutoff_nm * unit.nanometer,
        constraints=app.HBonds,
        **kwargs,
    )
    for force in system.getForces():
        if isinstance(force, openmm.NonbondedForce):
            force.setUseDispersionCorrection(preset.dispersion_correction)
        elif isinstance(force, openmm.CustomNonbondedForce):
            force.setUseLongRangeCorrection(preset.dispersion_correction)
    switch = f", switched from {preset.switch_nm:g} nm" if preset.switch_nm else ""
    notes.append(
        f"Electrostatics: PME. Lennard-Jones cutoff {preset.cutoff_nm:g} nm{switch}. "
        f"Long-range dispersion correction {'on' if preset.dispersion_correction else 'off'}. "
        f"System has {system.getNumParticles()} atoms.")
    return BuiltSystem(modeller.topology, modeller.positions, system, notes, warnings)


def _choose_protonation(modeller, opts: SetupOptions, target, notes, warnings) -> list[str | None]:
    residues = list(modeller.topology.residues())
    variants: list[str | None] = [None] * len(residues)
    index = {(r.chain.id, int(r.id)): i for i, r in enumerate(residues)}
    # Force fields lack templates for most changed states at a chain end
    # (for example a neutral Glu as the first residue), so we leave chain ends alone.
    chain_ends = set()
    for chain in modeller.topology.chains():
        rs = list(chain.residues())
        chain_ends |= {rs[0].index, rs[-1].index}

    if opts.check_protonation:
        preds = protonation.predict(modeller.topology, modeller.positions, opts.ph)
        notes.append(protonation.format_predictions(preds, opts.ph, target))
        for p in preds:
            i = index.get((p.chain, p.resseq))
            if not p.changed or i is None:
                continue
            if i in chain_ends:
                notes.append(f"{p.resname}{p.resseq} chain {p.chain} is at a chain end, so it keeps "
                             "the default state. The force field has no template for the predicted state there.")
                continue
            variants[i] = p.variant

    for spec, state in opts.protonation.items():
        chain, _, num = spec.rpartition(":")
        matches = [i for (c, n), i in index.items() if n == int(num) and (not chain or c == chain)]
        if not matches:
            raise ValueError(f"Protonation choice {spec}={state}: no such residue.")
        for i in matches:
            name = residues[i].name
            if i in chain_ends:
                raise ValueError(f"Protonation choice {spec}={state}: {name}{residues[i].id} is at a "
                                 "chain end. The force field has no template for a changed state there.")
            if state not in protonation.ALLOWED.get(name, ()):
                allowed = protonation.ALLOWED.get(name)
                raise ValueError(f"Protonation choice {spec}={state}: residue is {name}. "
                                 + (f"Allowed: {', '.join(allowed)}." if allowed
                                    else "Its protonation state cannot be changed."))
            variants[i] = state
            notes.append(f"User choice: {name}{residues[i].id} chain {residues[i].chain.id} set to {state}.")
    return variants


def load_amber(prmtop: str | Path, inpcrd: str | Path) -> BuiltSystem:
    """Use a system the user prepared with Amber tools (for example tleap with GAFF for a ligand).

    Nothing is changed: no atoms are added or removed, and ligands keep their parameters.
    The file must contain a periodic box (a solvated system).
    """
    prm = app.AmberPrmtopFile(str(prmtop))
    crd = app.AmberInpcrdFile(str(inpcrd))
    if crd.boxVectors is None:
        raise ValueError(f"{inpcrd} has no periodic box. Solvate the system first (for example with tleap).")
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    system = prm.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )
    names: dict[str, int] = {}
    prot = set(protein_atom_indices(prm.topology))
    for res in prm.topology.residues():
        if res.name != "WAT" and res.name != "HOH" and not any(a.index in prot for a in res.atoms()):
            names[res.name] = names.get(res.name, 0) + 1
    notes = [
        f"Using the prepared Amber system {Path(prmtop).name} / {Path(inpcrd).name} as it is.",
        f"System has {system.getNumParticles()} atoms. Lennard-Jones cutoff 1 nm, PME electrostatics.",
        "Non-protein residues: " + (", ".join(f"{k} x{v}" for k, v in sorted(names.items())) or "none") + ".",
    ]
    return BuiltSystem(prm.topology, crd.positions, system, notes, [])
