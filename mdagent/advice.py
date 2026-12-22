"""Notes that Auto-MD shows with a plan, before the user confirms it.

Testers asked for recommendations: which force field fits the system, whether to run all-atom or coarse-grained
MD, and how precise the run needs to be. Auto-MD does not choose for the user where a choice changes the science
(the force field and the numeric precision keep their defaults until the user says otherwise). It shows a short
note with the reason, so that the user can decide with the plan in front of them.

Every note is a pure function of a few plain facts, in two languages, with its source. The sources were read in
PubMed on 2026-12-11:

- Huang 2017, Nat Methods 14:71, doi:10.1038/nmeth.4067: CHARMM36m improves the backbone ensembles of
  intrinsically disordered peptides and proteins.
- Tian 2020, J Chem Theory Comput 16:528, doi:10.1021/acs.jctc.9b00591: ff19SB is recommended with OPC water;
  ff14SB underestimates helicity, which TIP3P's bias toward compact structures hides in part.
- Best 2014, J Chem Theory Comput 10:5113, doi:10.1021/ct500569b, and Piana 2015, J Phys Chem B 119:5113,
  doi:10.1021/jp508971m: disordered states come out too compact with common force fields and water models.
"""

from __future__ import annotations

from dataclasses import dataclass

# A chain this short, or a peptide given by sequence, is treated as flexible: it has no large folded core.
FLEXIBLE_MAX_RESIDUES = 30

# Why all-atom, for each kind of target. Coarse-grained models (Martini 3) keep the secondary structure fixed, hold
# the fold with an elastic network, and represent a side chain with one to four beads.
_ALL_ATOM = {
    "ligand": ("side-chain rotamers (chi1) need the side-chain atoms; a coarse-grained model has beads, not the chi1 angle",
               "侧链旋转异构体（chi1）需要侧链原子，而粗粒化模型只有珠子，没有 chi1 角"),
    "residues": ("side-chain rotamers (chi1) need the side-chain atoms; a coarse-grained model has beads, not the chi1 angle",
                 "侧链旋转异构体（chi1）需要侧链原子，而粗粒化模型只有珠子，没有 chi1 角"),
    "backbone": ("phi/psi angles need the backbone atoms N, CA and C; coarse-grained models fix the backbone dihedrals",
                 "φ/ψ 角需要骨架原子 N、CA、C，而粗粒化模型固定了骨架二面角"),
    "secondary": ("helix and strand content comes from backbone hydrogen bonds (DSSP); coarse-grained models set the "
                  "secondary structure in advance",
                  "螺旋和折叠的含量由骨架氢键（DSSP）得出，而粗粒化模型事先就设定了二级结构"),
    "stability": ("you want to know whether the protein stays folded, and a coarse-grained model holds the fold in place "
                  "with an elastic network",
                  "要检验蛋白是否保持折叠，而粗粒化模型用弹性网络把折叠结构固定住了"),
    "distance": ("the distances are between named atoms, so the atoms must be there",
                 "距离定义在具体原子之间，所以需要原子"),
    "change": ("the change to watch for is defined on atoms",
               "要等待的变化是用原子定义的"),
}


@dataclass(frozen=True)
class Note:
    topic: str   # "forcefield", "resolution", "precision" or "numeric"
    en: str
    zh: str

    def text(self, lang: str = "en") -> str:
        return self.zh if lang == "zh" else self.en


def is_flexible(sequence: str | None, n_residues: int | None, target_kind: str) -> bool:
    """A peptide, a short chain, or a question about helix and strand content."""
    if sequence or target_kind == "secondary":
        return True
    return n_residues is not None and n_residues <= FLEXIBLE_MAX_RESIDUES


def forcefield_note(forcefield: str | None, flexible: bool, prepared: bool = False) -> Note:
    ff = forcefield or "charmm36m"
    if prepared:
        return Note("forcefield",
                    "Force field: the one in your prepared Amber system (Auto-MD does not change it).",
                    "力场：使用你准备好的 Amber 体系自带的力场（Auto-MD 不会改动它）。")
    if flexible and ff == "amber14":
        return Note(
            "forcefield",
            "Force field: Amber ff14SB with TIP3P water. This pair makes disordered and flexible chains too compact "
            "and underestimates helicity (Best 2014, doi:10.1021/ct500569b; Tian 2020, doi:10.1021/acs.jctc.9b00591). "
            "For a peptide or flexible region, CHARMM36m or Amber ff19SB with OPC (--forcefield amber19) is "
            "the better-tested choice.",
            "力场：Amber ff14SB + TIP3P 水。这一组合会让无序和柔性的链过于紧缩，并低估螺旋度"
            "（Best 2014, doi:10.1021/ct500569b；Tian 2020, doi:10.1021/acs.jctc.9b00591）。"
            "对肽或柔性区域，CHARMM36m 或 Amber ff19SB + OPC（--forcefield amber19）经过更充分的检验。")
    if flexible:
        name = {"charmm36m": "CHARMM36m", "amber19": "Amber ff19SB with OPC water"}.get(ff, ff)
        zh_name = {"charmm36m": "CHARMM36m", "amber19": "Amber ff19SB + OPC 水"}.get(ff, ff)
        return Note(
            "forcefield",
            f"Force field: {name}. CHARMM36m (Huang 2017, doi:10.1038/nmeth.4067) and ff19SB with OPC (Tian 2020, "
            "doi:10.1021/acs.jctc.9b00591) were both built to describe flexible and disordered chains. Helix and "
            "strand populations of peptides still depend strongly on the force field. If the answer matters, run the "
            "other one too and compare.",
            f"力场：{zh_name}。"
            "CHARMM36m（Huang 2017, doi:10.1038/nmeth.4067）和 ff19SB + OPC（Tian 2020, doi:10.1021/acs.jctc.9b00591）"
            "都是为柔性和无序的链设计的。肽的螺旋和折叠比例仍然强烈依赖力场。结果很重要时，请用另一个力场再跑一次并比较。")
    name = {"charmm36m": "CHARMM36m", "amber14": "Amber ff14SB with TIP3P water",
            "amber19": "Amber ff19SB with OPC water"}.get(ff, ff)
    zh_name = {"charmm36m": "CHARMM36m", "amber14": "Amber ff14SB + TIP3P 水",
               "amber19": "Amber ff19SB + OPC 水"}.get(ff, ff)
    default = " (the default)" if ff == "charmm36m" else ""
    default_zh = "（默认）" if ff == "charmm36m" else ""
    return Note("forcefield",
                f"Force field: {name}{default}. CHARMM36m, ff14SB and ff19SB with OPC all describe folded proteins well; "
                "no one is best for every protein.",
                f"力场：{zh_name}{default_zh}。CHARMM36m、ff14SB 和 ff19SB + OPC 对折叠蛋白都描述得不错，"
                "没有哪一个对所有蛋白都最好。")


def resolution_note(target_kind: str) -> Note:
    """Say which resolution runs and why. Auto-MD runs all-atom MD with explicit water."""
    en, zh = _ALL_ATOM.get(target_kind, _ALL_ATOM["residues"])
    return Note("resolution",
                f"Resolution: all-atom with explicit water, because {en}.",
                f"分辨率：全原子 + 显式水，因为{zh}。")


def numeric_note(numeric_precision: str | None) -> Note | None:
    """Only when the user chose a numeric precision."""
    if numeric_precision is None:
        return None
    if numeric_precision == "single":
        return Note("numeric", "Numeric precision: single (32-bit), the default of OpenMM on GPUs and the fastest.",
                    "数值精度：single（32 位），是 OpenMM 在 GPU 上的默认设置，也是最快的。")
    return Note("numeric",
                f"Numeric precision: {numeric_precision}. This is slower than the default single (32-bit) precision and "
                "does not change the physics. Use it to check that a result does not depend on the precision.",
                f"数值精度：{numeric_precision}。比默认的 single（32 位）慢，且不改变物理模型。"
                "适合用来检查结果是否依赖数值精度。")


QUANTITY_KIND = {"chi1": "residues", "distance": "distance", "backbone": "backbone", "event": "change",
                 "stability": "stability", "secondary": "secondary"}


def plan_notes(*, forcefield: str | None, target_kind: str, sequence: str | None = None,
               n_residues: int | None = None, prepared: bool = False, precision_level: str | None = None,
               numeric_precision: str | None = None) -> list[Note]:
    """The notes for a plan, in the order the user reads them."""
    from .levels import describe

    notes = [forcefield_note(forcefield, is_flexible(sequence, n_residues, target_kind), prepared),
             resolution_note(target_kind)]
    if precision_level and precision_level != "standard":
        notes.append(Note("precision", describe(precision_level, "en"), describe(precision_level, "zh")))
    extra = numeric_note(numeric_precision)
    if extra:
        notes.append(extra)
    return notes
