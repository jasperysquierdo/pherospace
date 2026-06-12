"""pherospace -- biosynthesis-aware enumeration and annotation of Type-I lepidopteran pheromone chemical space.

Quick start
-----------
>>> import pherospace as ps
>>> lib = ps.build_library()                  # annotated candidate library (defensible bracket + null tail)
>>> defensible = [r for r in lib if r["bracket"] == "defensible"]
>>> len(defensible)
960

Layers
------
- parse           : Arn-Toth-Priesner shorthand <-> SMILES (stereo-safe)
- biosynthesis    : forward enzymatic enumerator (Oracle A), desaturase-event complexity
- volatility      : SIMPOL.1 vapor pressure
- activespace     : Bossert-Wilson active-space coordinates + channel specificity
- kovats          : measured/predicted GC retention indices (DB-5, DB-WAX)
- pubchem         : PubChem occupancy / dark-space cross-reference (requires network)
- library         : build_library() convenience wrapper
"""
__version__ = "0.1.0"

from .parse import parse_shorthand, geometry_readback
from .biosynthesis import (
    enumerate_reachable,
    enumerate_reachable_with_events,
    DESAT_POSITIONS,
    run_panel,
)
from .volatility import simpol1_log10P_atm, log10P_from_smiles
from .activespace import performance_axes, specificity_scores, diffusivity_air_cm2s
from .kovats import measured_ki, saturated_ki, predict_ri, KI_FLOOR
from .pubchem import pubchem_status, darkspace, constitutionally_dark
from .library import build_library, CORE_SEED, EXTENDED_SEED
from .data import REALIZED, CITES

__all__ = [
    "__version__",
    "parse_shorthand", "geometry_readback",
    "enumerate_reachable", "enumerate_reachable_with_events", "DESAT_POSITIONS", "run_panel",
    "simpol1_log10P_atm", "log10P_from_smiles",
    "performance_axes", "specificity_scores", "diffusivity_air_cm2s",
    "measured_ki", "saturated_ki", "predict_ri", "KI_FLOOR",
    "pubchem_status", "darkspace", "constitutionally_dark",
    "build_library", "CORE_SEED", "EXTENDED_SEED",
    "REALIZED", "CITES",
]
