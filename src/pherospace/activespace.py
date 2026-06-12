"""
Oracle B' (signal-performance MANIFOLD) -- the Amendment-2 enrichment over the volatility-only Oracle B.

Three physically-grounded, separately-validated performance quantities, motivated by Bossert & Wilson
(1963, J. Theoret. Biol. 5:443-469) active-space theory and their volatility-vs-specificity trade-off:

  BROADCAST (range)      B = (1/3) ln P_vap        [continuous-source active-space range; volatility-led]
  PERSISTENCE (privacy)  T = -ln D                 [equal-burst puff fade-out time; diffusivity-led ~ MW^1/2]
  SPECIFICITY (private   S = 1 / (1 + n_confusable) [inverse local crowding in receptor-resolution
    channel)                                          chemical space; the orthogonal-to-MW axis]

The two REGIMES are biologically distinct pheromone FUNCTIONS (Bossert & Wilson distinguished them):
 - CONTINUOUS SOURCE (sex attractant): a steady plume from an evaporating source; emission rate q ~ vapor
   pressure P. Active-space reach grows with q/K -> BROADCAST is volatility-led (functional group + chain).
 - INSTANTANEOUS PUFF (alarm / burst): a fixed quantity Q released at once; the threshold contour expands then
   collapses. At equal released amount Q and threshold K, fade-out time t_fade = (1/(pi D)) (Q/8K)^(2/3) is set
   by DIFFUSIVITY D -> PERSISTENCE is diffusion-led (slower-diffusing = heavier = longer-lived signal).
 These two axes therefore have DIFFERENT molecular drivers (volatility vs size), giving a genuine 2-D trade-off
 rather than one collapsed volatility axis. (A high-broadcast molecule that is also light diffuses away fast =
 low persistence: the alarm corner. A heavy molecule persists but cannot broadcast: the territory corner.)

Physics provenance (all verifiable, NO fabricated constants):
 - Instantaneous point source, 3D diffusion: C(r,t) = Q / (8 (pi D t)^(3/2)) * exp(-r^2 / 4 D t)
   (standard; e.g. MIT 1.061 diffusion notes). Threshold contour C = K.
     * fade-out time at source (r->0):  t_fade = (1/(pi D)) (Q/(8K))^(2/3)  -> at equal Q,K:  T ~ 1/D
     * max radius ever reached (puff):  R_max ~ (Q/K)^(1/3), INDEPENDENT of D.
   (matches Bossert-Wilson: fade-out depends on Q/K and D; reach is set by Q/K.)
 - K (detection threshold) and the puff amount Q held CONSTANT across molecules -> these are RELATIVE
   performance coordinates (declared limitation: a per-molecule receptor threshold is unknown). With K,Q
   constant, BROADCAST is a function of volatility and PERSISTENCE a function of MW via D -- which is exactly
   why the H4 honest-negative (collapse to the 1-D MW window, Wilson-Bossert 1963) is a live, pre-committed result.
 - Diffusion coefficient D in air via Fuller-Schettler-Giddings (Fuller 1966/1969), the standard binary-gas
   estimator:  D = 1e-3 * T^1.75 * sqrt(1/M_a + 1/M_b) / ( P * ( Vd_a^(1/3) + Vd_b^(1/3) )^2 )  [cm^2/s],
   T[K], P[atm], M molar mass, Vd Fuller diffusion volumes. Atomic Vd: C 15.9, H 2.31, O 6.11; air 19.7.

All three are returned in LOG space (natural units arbitrary up to the constant K and the Q prefactor, which
cancel in any ranking / standardized-feature use). The volatility-only axis (log P) is also returned so the
conservative volatility-H2 and the H4 manifold test share one code path.
"""
import math
from rdkit import Chem
from .volatility import simpol1_log10P_atm

# Fuller-Schettler-Giddings atomic diffusion volumes (dimensionless), and air.
_FULLER_VD = {6: 15.9, 1: 2.31, 8: 6.11}     # C, H, O
_VD_AIR = 19.7
_M_AIR = 28.97

def _mol_weight(mol):
    from rdkit.Chem import Descriptors
    return Descriptors.MolWt(mol)

def fuller_diffusion_volume(mol):
    """Sum of Fuller atomic diffusion volumes over the molecule (H included explicitly)."""
    v = 0.0
    for a in mol.GetAtoms():
        z = a.GetAtomicNum()
        v += _FULLER_VD.get(z, 0.0)
        v += a.GetTotalNumHs() * _FULLER_VD[1]
    return v

def diffusivity_air_cm2s(mol, temp_c=25.0, pressure_atm=1.0):
    """FSG binary gas diffusivity of the molecule in air [cm^2/s]."""
    T = temp_c + 273.15
    M = _mol_weight(mol)
    Mab = math.sqrt(1.0 / M + 1.0 / _M_AIR)
    Vd = fuller_diffusion_volume(mol)
    denom = pressure_atm * (Vd ** (1.0 / 3.0) + _VD_AIR ** (1.0 / 3.0)) ** 2
    return 1.0e-3 * (T ** 1.75) * Mab / denom

def performance_axes(mol, temp_c=25.0):
    """
    Returns dict of LOG performance coordinates (natural log), all up to additive constants:
      log_vol  = ln P_vap            (the volatility-only Oracle B axis; conservative-H2 feature)
      log_B    = (1/3) ln P_vap      (continuous-source active-space range / broadcast; volatility-led)
      log_T    = -ln D               (equal-burst puff fade-out / persistence; diffusivity-led ~ MW^1/2)
      log_D    = ln D                (diagnostic)
    Specificity S is computed at the SET level (see specificity_scores), not per isolated molecule.
    """
    log10P = simpol1_log10P_atm(mol, temp_c)            # log10 atm
    lnP = log10P * math.log(10.0)                       # natural log, up to const
    D = diffusivity_air_cm2s(mol, temp_c)
    lnD = math.log(D)
    return {
        "log_vol": lnP,
        "log_B": (1.0 / 3.0) * lnP,
        "log_T": -lnD,
        "log_D": lnD,
    }

# ---- SPECIFICITY (the orthogonal axis): inverse local crowding in receptor-resolution chemical space ----
# Receptor-resolution confusability axes for Type-I (the documented discrimination dimensions): chain length n,
# double-bond POSITION (+/-1), double-bond GEOMETRY (Z/E flip), and TERMINAL group. A molecule's "confusable
# neighbors" = structures within ONE receptor-resolution step on exactly one axis that are ALSO in the candidate
# set. Fewer reachable confusables -> more private channel -> higher specificity. Pre-committed exact rule
# (Amendment 2): n_confusable counts members of the candidate set reachable by a single one-step move:
#   (a) shift ONE double bond by +/-1 position (staying 2..n-2), or
#   (b) flip ONE double bond Z<->E, or
#   (c) swap the terminal group (OH/Ac/Ald) to either of the other two.
# Chain-length +/-2 (beta-oxidation neighbor) is INCLUDED as move (d) (n -> n+/-2, same db pattern shifted),
# because chain length is a primary discrimination axis. S = 1/(1+n_confusable).

def _state_key(state):
    n, dbs, func = state
    return (n, frozenset(dbs), func)

def specificity_scores(states_by_key):
    """
    states_by_key: dict key=(n, frozenset(dbs), func) -> anything (membership set).
    Returns dict key -> (n_confusable, S). One-step moves computed within the SAME candidate set.
    """
    members = set(states_by_key.keys())
    TERMS = ("alcohol", "acetate", "aldehyde")
    out = {}
    for (n, dbs, func) in members:
        dbset = set(dbs)
        confus = set()
        # (a) shift one double bond +/-1
        for (p, g) in dbset:
            for dp in (-1, +1):
                np_ = p + dp
                if 2 <= np_ <= n - 2 and not any(q == np_ for q, _ in dbset - {(p, g)}):
                    cand = (n, frozenset((dbset - {(p, g)}) | {(np_, g)}), func)
                    if cand in members:
                        confus.add(cand)
        # (b) flip one Z/E
        for (p, g) in dbset:
            ng = "E" if g == "Z" else "Z"
            cand = (n, frozenset((dbset - {(p, g)}) | {(p, ng)}), func)
            if cand in members:
                confus.add(cand)
        # (c) terminal swap
        for t in TERMS:
            if t != func:
                cand = (n, frozenset(dbset), t)
                if cand in members:
                    confus.add(cand)
        # (d) chain length +/-2 (beta-oxidation / elongation neighbor): shift every db position by dn so the
        #     spacing relative to the carboxyl frame is preserved (matches the Oracle-A beta-oxidation op).
        for dn in (-2, +2):
            nn = n + dn
            if nn < 10:
                continue
            shifted = {(p + dn, g) for (p, g) in dbset}
            if all(2 <= p <= nn - 2 for p, _ in shifted):
                cand = (nn, frozenset(shifted), func)
                if cand in members:
                    confus.add(cand)
        out[(n, dbs, func)] = (len(confus), 1.0 / (1.0 + len(confus)))
    return out


# ---------------- self-validation (Gate-2 solver validation; NO occupancy peek) ----------------
def _selftest():
    from .parse import parse_shorthand
    ok = True
    def mol(sh):
        return Chem.MolFromSmiles(parse_shorthand(sh)["smiles"])

    # (1) FSG diffusivity sanity: small/light molecule diffuses faster than heavy; values in the
    #     physically reasonable 0.02-0.08 cm^2/s band for organic vapors in air at 25 C.
    d_c12oh = diffusivity_air_cm2s(mol("12:OH"))
    d_c18oh = diffusivity_air_cm2s(mol("18:OH"))
    print(f"[FSG] D(C12-OH)={d_c12oh:.4f} cm2/s   D(C18-OH)={d_c18oh:.4f} cm2/s")
    cond1 = d_c12oh > d_c18oh and 0.02 < d_c12oh < 0.09 and 0.02 < d_c18oh < 0.09
    print(f"   lighter diffuses faster AND both in 0.02-0.09 band: {cond1}")
    ok &= cond1

    # (2) persistence monotonicity: at fixed terminal+db, a HEAVIER (less volatile, slower-diffusing)
    #     molecule should persist LONGER (larger log_T). broadcast should DROP (smaller log_B).
    a = performance_axes(mol("Z9-14:Ac")); b = performance_axes(mol("Z11-16:Ac"))
    cond2 = b["log_T"] > a["log_T"] and b["log_B"] < a["log_B"]
    print(f"[range/persistence trade-off] C14:Ac -> C16:Ac : dlog_B={b['log_B']-a['log_B']:+.3f} "
          f"(expect <0), dlog_T={b['log_T']-a['log_T']:+.3f} (expect >0): {cond2}")
    ok &= cond2

    # (3) broadcast is a strictly monotone transform of volatility (sanity, by construction).
    import random
    shs = ["12:OH","Z9-14:Ac","Z11-16:Ald","E10,Z12-16:OH","14:Ald","Z11-16:OH"]
    vols = [performance_axes(mol(s))["log_vol"] for s in shs]
    brod = [performance_axes(mol(s))["log_B"] for s in shs]
    order_v = sorted(range(len(shs)), key=lambda i: vols[i])
    order_b = sorted(range(len(shs)), key=lambda i: brod[i])
    cond3 = order_v == order_b
    print(f"[broadcast == monotone(volatility)]: {cond3}")
    ok &= cond3

    # (4) specificity: a molecule in a DENSE neighborhood has lower S than an isolated one. Build a tiny
    #     candidate set and check the crowded member scores lower.
    def K(n, dbs, func): return (n, frozenset(dbs), func)
    tiny = {
        K(14, {(9,"Z")}, "acetate"): 1,     # crowded: pos-shift, ZE-flip, terminal-swap neighbors below
        K(14, {(10,"Z")}, "acetate"): 1,    # +1 position neighbor of the first
        K(14, {(9,"E")}, "acetate"): 1,     # Z/E flip neighbor
        K(14, {(9,"Z")}, "alcohol"): 1,     # terminal-swap neighbor
        K(16, {(5,"Z")}, "aldehyde"): 1,    # isolated (no one-step neighbor in set)
    }
    S = specificity_scores(tiny)
    s_crowded = S[K(14, {(9,"Z")}, "acetate")]
    s_isolated = S[K(16, {(5,"Z")}, "aldehyde")]
    cond4 = s_crowded[0] >= 3 and s_isolated[0] == 0 and s_isolated[1] > s_crowded[1]
    print(f"[specificity] crowded n_confusable={s_crowded[0]} S={s_crowded[1]:.3f} ; "
          f"isolated n_confusable={s_isolated[0]} S={s_isolated[1]:.3f}: {cond4}")
    ok &= cond4

    print(f"\nORACLE B' SELF-VALIDATION: {'ALL PASS' if ok else 'FAIL'}")
    return ok

if __name__ == "__main__":
    _selftest()
