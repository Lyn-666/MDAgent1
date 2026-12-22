"""Precision levels: one word sets every precision target of a run together.

A tester asked for a way to match the precision to the need, so that a quick look does not cost as much as a
careful answer. The levels scale all the targets that decide when a run may stop:

    level     scale   population   RMSD/Rg mean   rate error   free-energy error   departure-rate bound
    rough       2.0     0.10         0.06 nm        50 %         1.0 kcal/mol        20 per µs
    standard    1.0     0.05         0.03 nm        25 %         0.5 kcal/mol        10 per µs   (the defaults)
    careful     0.6     0.03         0.018 nm       15 %         0.3 kcal/mol         6 per µs

A mean gets its error from the standard error, which falls as 1 / sqrt(simulated time). So a target that is
twice as wide needs about a quarter of the sampling, and a target 0.6 times as wide needs about 2.8 times as
much. A bound on a rate that was never seen falls as 1 / time, so it changes less. The numbers are a rule of
thumb for the cost, not a promise: how long a run takes still depends on the system.

A number the user gives (--precision 0.03) always wins over the level.
"""

from __future__ import annotations

LEVELS = {"rough": 2.0, "standard": 1.0, "careful": 0.6}
NAMES_ZH = {"rough": "粗看", "standard": "标准", "careful": "仔细"}

# Run option (argparse name) -> its value at the "standard" level, which is the default of the option.
STANDARD = {"precision": 0.05, "stability_tolerance": 0.03, "rate_rel_error": 0.25, "fes_error_kcal": 0.5,
            "max_departure_rate": 10.0}

# Largest value that each option may have, so that a wide level stays a valid setting.
_LIMIT = {"precision": 0.5, "rate_rel_error": 0.9}


def values(level: str) -> dict[str, float]:
    """The value of every precision option at this level."""
    if level not in LEVELS:
        raise ValueError(f"Unknown precision level {level!r}. Choose from {list(LEVELS)}.")
    scale = LEVELS[level]
    return {k: round(min(v * scale, _LIMIT.get(k, float("inf"))), 4) for k, v in STANDARD.items()}


def relative_compute(level: str) -> float:
    """How much sampling the level needs compared with "standard", for a quantity limited by a standard error."""
    return 1.0 / LEVELS[level] ** 2


def apply(args) -> list[str]:
    """Set the precision options from args.precision_level, except those the user set to their own value.

    An option that still has its standard value counts as not set by the user. Returns the names it changed.
    """
    level = getattr(args, "precision_level", None)
    if level is None or level == "standard":
        return []
    changed = []
    for name, value in values(level).items():
        if getattr(args, name, STANDARD[name]) == STANDARD[name]:
            setattr(args, name, value)
            changed.append(name)
    return changed


def describe(level: str, lang: str = "en") -> str:
    """One sentence for the user: what the level means for the precision and for the cost."""
    v = values(level)
    ratio = relative_compute(level)
    if lang == "zh":
        cost = ("约为标准档的 1/{0:g}".format(round(1 / ratio)) if ratio < 1 else
                "约为标准档的 {0:.1f} 倍".format(ratio) if ratio > 1 else "与标准档相同")
        return (f"精度档位“{NAMES_ZH[level]}”：状态比例的误差不超过 "
                f"{v['precision']:g}，RMSD/Rg 均值误差不超过 {v['stability_tolerance']:g} nm。"
                f"所需采样量{cost}（粗略估计，实际取决于体系）。")
    cost = ("about 1/{0:g} of the standard sampling".format(round(1 / ratio)) if ratio < 1 else
            "about {0:.1f} times the standard sampling".format(ratio) if ratio > 1 else "the standard sampling")
    return (f"Precision level {level}: state populations within {v['precision']:g}, RMSD/Rg means within "
            f"{v['stability_tolerance']:g} nm. This needs {cost} (a rule of thumb; it depends on the system).")
