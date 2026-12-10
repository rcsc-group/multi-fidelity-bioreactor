"""Shared paths and style for the paper figures. Data live in the multi-fidelity-bioreactor repo and the talk data dir."""
import sys
from pathlib import Path

MFB = Path("/oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor")
TALK = Path("/oscar/data/dharri15/eaguerov/talks/dfd2026")
OUT = Path("/oscar/data/dharri15/eaguerov/Github/bioreactor-paper-overleaf/figures")  # Overleaf working copy
for p in (MFB, MFB / "scripts", TALK / "tools"):
    sys.path.insert(0, str(p))

from scripts.figstyle import rcparams, qoi_colour, level_colour, MK  # noqa: E402,F401

QOIS = ["tau_95_t", "edr_max_t", "dtmix_0.25", "kLa_1T_10"]
LABEL = {"tau_95_t": "shear stress", "edr_max_t": "dissipation",
         "dtmix_0.25": "mixing time", "kLa_1T_10": r"$k_La$"}
MARK = {"tau_95_t": MK["tau"], "edr_max_t": MK["ediss"], "dtmix_0.25": MK["chi_0.50"], "kLa_1T_10": MK["cstar_10"]}
