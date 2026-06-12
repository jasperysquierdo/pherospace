"""High-level convenience API: build an annotated candidate library in one call."""
from rdkit import Chem
from rdkit.Chem import Descriptors

from . import biosynthesis
from .biosynthesis import enumerate_reachable, enumerate_reachable_with_events
from .parse import _build_smiles, parse_shorthand
from .volatility import simpol1_log10P_atm
from .activespace import performance_axes, specificity_scores, diffusivity_air_cm2s
from .kovats import predict_ri
from .data import REALIZED

#: The biochemically defensible primary desaturase seed set (well-documented core + bifunctional).
CORE_SEED = {9: "ZE", 11: "ZE", 14: "ZE"}

#: The permissive set including rare, genus-specific desaturase regiochemistries (sensitivity bracket).
EXTENDED_SEED = {5: "Z", 7: "ZE", 8: "ZE", 9: "ZE", 10: "Z", 11: "ZE", 14: "ZE"}


def _realized_inchikeys():
    out = set()
    for sh, _genus, _cite in REALIZED:
        try:
            out.add(Chem.MolToInchiKey(Chem.MolFromSmiles(parse_shorthand(sh)["smiles"])))
        except Exception:
            pass
    return out


def build_library(seed=None, use_bifunctional=True, max_defensible_events=2,
                  with_activespace=True, with_kovats=True):
    """Enumerate the Type-I reachable set and annotate every candidate.

    Parameters
    ----------
    seed : dict or None
        Desaturase seed set as ``{position: "Z"|"E"|"ZE"}``. Defaults to :data:`CORE_SEED`.
    use_bifunctional : bool
        Include the bifunctional conjugating desaturase (the bombykol step).
    max_defensible_events : int
        Candidates reachable in this many desaturase enzyme events or fewer are flagged
        ``bracket="defensible"``; the rest ``bracket="null_tail"``.
    with_activespace, with_kovats : bool
        Toggle the active-space and retention-index annotation layers.

    Returns
    -------
    list of dict
        One record per reachable terminal, with keys: ``inchikey, smiles, n_carbons, terminal,
        n_double_bonds, desat_events, mw, log10_vapor_pressure, specificity, realized, bracket``
        and (optionally) ``log_broadcast, log_persistence, diffusivity_cm2s, kovats_db5,
        kovats_dbwax, kovats_domain``.
    """
    biosynthesis.DESAT_POSITIONS = dict(CORE_SEED if seed is None else seed)

    reach = enumerate_reachable(use_bifunctional=use_bifunctional)
    events = enumerate_reachable_with_events(use_bifunctional=use_bifunctional)
    spec = specificity_scores({(n, dbs, func): 1 for (n, dbs, func) in reach.values()})
    realized = _realized_inchikeys()

    records = []
    for ik, (n, dbs, func) in reach.items():
        smi, _ = _build_smiles(n, sorted(dbs), func, [])
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        ev = events.get(ik, (None, len(dbs)))[1]
        rec = {
            "inchikey": ik,
            "smiles": smi,
            "n_carbons": n,
            "terminal": func,
            "n_double_bonds": len(dbs),
            "desat_events": ev,
            "mw": round(Descriptors.MolWt(m), 3),
            "log10_vapor_pressure": round(simpol1_log10P_atm(m, 25.0), 4),
            "specificity": round(spec[(n, dbs, func)][1], 5),
            "realized": int(ik in realized),
            "bracket": "defensible" if (ev is not None and ev <= max_defensible_events) else "null_tail",
        }
        if with_activespace:
            ax = performance_axes(m)
            rec["log_broadcast"] = round(ax["log_B"], 4)
            rec["log_persistence"] = round(ax["log_T"], 4)
            rec["diffusivity_cm2s"] = round(diffusivity_air_cm2s(m), 5)
        if with_kovats:
            dbl = sorted(tuple(x) for x in dbs)
            ki5, dom = predict_ri("db5", n, dbl, func)
            kiw, _ = predict_ri("dbwax", n, dbl, func)
            rec["kovats_db5"] = ki5
            rec["kovats_dbwax"] = kiw
            rec["kovats_domain"] = dom
        records.append(rec)
    return records
