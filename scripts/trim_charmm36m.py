"""Make a protein-only CHARMM36m file that OpenMM 8.2 can read.

OpenMM 8.3 and newer contain charmm36_2024.xml (CHARMM36m, July 2024 CHARMM release). That file gives every atom
of every residue and patch its own atom type (about 100,000 types for proteins, nucleic acids, lipids, sugars and
small molecules), and OpenMM 8.2 runs out of memory when it reads it. OpenMM 8.2 is the last version built for
CUDA 11.8, which older NVIDIA drivers need (combination C of scripts/install.sh).

This script keeps only what Auto-MD builds: the protein residues, every patch they allow (termini, caps, protonation
variants), the multi-residue patches that apply only to them (the disulfide bond), and the atom types these use.
All force sections stay unchanged (their parameters are looked up by atom class). Water and ions are in the separate
file charmm36_2024/water.xml, which OpenMM 8.2 reads as it is.

    python scripts/trim_charmm36m.py charmm36_2024.xml charmm36m_protein.xml

tests/test_charmm_trim.py checks on OpenMM 8.3+ that systems built with the trimmed file have exactly the same
forces as with the full file.
"""

from __future__ import annotations

import sys
import xml.etree.ElementTree as ET

PROTEIN = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HSD", "HSE", "HSP", "ILE", "LEU", "LYS",
           "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "CYM"]


def trim(source: str, target: str) -> dict:
    tree = ET.parse(source)
    root = tree.getroot()
    residues, patches, types = root.find("Residues"), root.find("Patches"), root.find("AtomTypes")
    keep_res = [r for r in residues if r.get("name") in PROTEIN]
    missing = set(PROTEIN) - {r.get("name") for r in keep_res}
    if missing:
        raise ValueError(f"{source} has no residues {sorted(missing)}")
    allowed = {a.get("name") for r in keep_res for a in r.findall("AllowPatch")}
    keep_patch = []
    for p in patches:
        on = [a.get("name").split(":", 1)[-1] for a in p.findall("ApplyToResidue")]
        if p.get("name") in allowed or (on and all(n in PROTEIN for n in on)):
            keep_patch.append(p)
    used = {a.get("type") for x in keep_res + keep_patch for a in x.iter() if a.get("type")}
    keep_types = [t for t in types if t.get("name") in used]
    if len(keep_types) != len(used):
        raise ValueError("some atom types used by the protein residues are not defined")
    for parent, keep in ((residues, keep_res), (patches, keep_patch), (types, keep_types)):
        for child in list(parent):
            parent.remove(child)
        parent.extend(keep)
    info = root.find("Info")
    if info is not None:
        note = ET.SubElement(info, "Reference")
        note.text = ("Protein-only subset made by Auto-MD scripts/trim_charmm36m.py, so that OpenMM 8.2 can read it; "
                     "parameters unchanged.")
    ET.indent(tree, space="  ")
    tree.write(target, encoding="utf-8", xml_declaration=False)
    return {"residues": len(keep_res), "patches": len(keep_patch), "atom_types": len(keep_types)}


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    print(trim(sys.argv[1], sys.argv[2]))
