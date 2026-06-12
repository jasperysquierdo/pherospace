"""
Mechanistic Oracle A (reachability): forward enumeration of the Type-I pheromone reachable set by applying
the documented enzyme toolkit as OPERATIONS on a structured chain representation (n, double-bonds, terminal),
starting from saturated fatty-acyl precursors. This is the conservative/mechanistic Oracle A (the pilot used a
liberal combinatorial set). Operations act on the (n, dbs, func) tuple rather than via SMARTS RunReactants, which
sidesteps RDKit's position-counting/stereo pitfalls; final structures are built through the convention-validated
parser (_build_smiles) and compared by InChIKey.

Documented operations, each tagged with enzyme evidence:
 - desaturase at Delta-k, Z or E. DEFAULT seed = the well-documented core {9, 11, 14}; acts on saturated OR
   already-unsaturated acyl (enables documented dienes). Rare, genus-specific positions {5, 7, 8, 10} (the
   New Zealand Planotortrix/Ctenopseustis leafroller complex) are available as a sensitivity bracket via
   ``EXTENDED_SEED`` -- they add no recovery for the standard reference set and inflate the polyene background,
   so they are NOT in the default. [Roelofs & Rooney 2003; Hagstrom et al. 2014; Lienard 2010]
 - BIFUNCTIONAL CONJUGATING desaturase (Bombyx Desat1 type): (11,Z) -> {(10,E),(12,Z)} conjugated diene
   (the bombykol step; a SINGLE enzyme does Delta11 then Delta10,12). [Moto et al. 2004 PNAS]
 - chain-shortening (beta-oxidation): n -> n-2, each db position -2 (positions <4 cannot survive), floor C10.
 - FAR: acyl -> alcohol.  acetyltransferase: alcohol -> acetate.  oxidase: alcohol -> aldehyde.

The Gate-3 5-route enzymology panel (blindspot-B empirical check) validates that this op set reproduces
structurally diverse KNOWN routes with correct regio/Z-E, AND correctly FAILS bombykol when the bifunctional
op is withheld (a generic two-independent-desaturation rule cannot make the conjugated diene).
"""
from collections import deque
from rdkit import Chem
from .parse import _build_smiles, parse_shorthand

DESAT_POSITIONS = {9: "ZE", 11: "ZE", 14: "ZE"}   # well-documented core; rare positions via EXTENDED_SEED
PRECURSORS = [12, 14, 16, 18]
TERMINI = {"alcohol", "acetate", "aldehyde"}

def _valid(n, dbs):
    return all(2 <= p <= n - 2 for p, _ in dbs)

def successors(state, use_bifunctional=True):
    n, dbs, func = state
    out = []
    dset = set(dbs)
    if func == "acyl":
        # desaturase: add an independent double bond at a documented position
        for k, geoms in DESAT_POSITIONS.items():
            if 2 <= k <= n - 2 and not any(p == k for p, _ in dset):
                for g in geoms:
                    out.append(((n, frozenset(dset | {(k, g)}), "acyl"), f"desat_d{k}{g}"))
        # bifunctional conjugating desaturase: (11,Z) -> (10,E),(12,Z)
        if use_bifunctional and (11, "Z") in dset and 10 >= 2 and 12 <= n - 2 \
                and not any(p in (10, 12) for p, _ in dset - {(11, "Z")}):
            nd = (dset - {(11, "Z")}) | {(10, "E"), (12, "Z")}
            out.append(((n, frozenset(nd), "acyl"), "desat1_conjugating_10E12Z"))
        # beta-oxidation chain shortening
        if n - 2 >= 10:
            shifted = {(p - 2, g) for p, g in dset}
            if shifted and all(2 <= p <= (n - 2) - 2 for p, _ in shifted) or not shifted:
                if _valid(n - 2, shifted):
                    out.append(((n - 2, frozenset(shifted), "acyl"), "beta_oxidation"))
        # reduction to alcohol
        out.append(((n, frozenset(dset), "alcohol"), "FAR"))
    elif func == "alcohol":
        out.append(((n, frozenset(dset), "acetate"), "acetyltransferase"))
        out.append(((n, frozenset(dset), "aldehyde"), "oxidase"))
    return out

def enumerate_reachable(use_bifunctional=True, max_steps=8):
    seen = set()
    start = [(n, frozenset(), "acyl") for n in PRECURSORS]
    q = deque((s, 0) for s in start)
    for s in start:
        seen.add(s)
    terminals = {}
    while q:
        state, d = q.popleft()
        if state[2] in TERMINI:
            ik = _inchikey(state)
            if ik:
                terminals[ik] = state
        if d >= max_steps:
            continue
        for ns, _ in successors(state, use_bifunctional):
            if ns not in seen:
                seen.add(ns)
                q.append((ns, d + 1))
    return terminals

def enumerate_reachable_with_events(use_bifunctional=True, max_steps=8):
    """Like enumerate_reachable, but returns ik -> (state, min_desat_events): the MINIMUM number of
    DESATURATION enzyme events on any path to the terminal. The bifunctional conjugating desaturase counts
    as ONE event (it makes a conjugated diene in a single enzyme action, Moto 2004); beta-oxidation, FAR,
    acetyltransferase, oxidase cost ZERO desaturation events (beta-ox relocates existing bonds for free).
    This is the biosynthetic-complexity metric (number of desaturase enzymes engaged), the honest replacement
    for raw double-bond count -- which conflates a one-enzyme conjugated diene with two independent desaturations.
    Uniform-cost (Dijkstra) search over desaturation-event cost.
    """
    import heapq
    start = [(n, frozenset(), "acyl") for n in PRECURSORS]
    best = {s: 0 for s in start}
    pq = [(0, i, s) for i, s in enumerate(start)]
    terminals = {}
    ctr = len(start)
    while pq:
        cost, _, state = heapq.heappop(pq)
        if cost > best.get(state, 1 << 30):
            continue
        if state[2] in TERMINI:
            ik = _inchikey(state)
            if ik is not None and cost < terminals.get(ik, (None, 1 << 30))[1]:
                terminals[ik] = (state, cost)
        # depth guard via cost proxy: desat events are bounded; allow up to max_steps total expansions implicitly
        for ns, op in successors(state, use_bifunctional):
            # a regular desaturase op = +1 enzyme event; the BIFUNCTIONAL conjugating desaturase is the SAME
            # enzyme that already introduced the Delta11 it consumes (Moto 2004), so it adds 0 further enzymes
            # (bombykol = ONE desaturase enzyme, not two). All non-desaturase ops cost 0.
            edge = 1 if (op.startswith("desat") and not op.startswith("desat1_conjugating")) else 0
            nc = cost + edge
            if nc < best.get(ns, 1 << 30):
                best[ns] = nc
                heapq.heappush(pq, (nc, ctr, ns)); ctr += 1
    return terminals

def _inchikey(state):
    n, dbs, func = state
    try:
        smi, _ = _build_smiles(n, sorted(dbs), func, [])
        m = Chem.MolFromSmiles(smi)
        return Chem.MolToInchiKey(m) if m else None
    except Exception:
        return None

def target_ikey(shorthand):
    r = parse_shorthand(shorthand)
    return Chem.MolToInchiKey(Chem.MolFromSmiles(r["smiles"]))

# ---- Gate-3 5-route enzymology validation panel ----
ROUTES = [
    ("R1 conjugated diene (bombykol)",      "E10,Z12-16:OH", "bifunctional conjugating desaturase"),
    ("R2 aldehyde terminus (heliothine)",   "Z11-16:Ald",    "Delta11 + FAR + oxidase"),
    ("R3 chain-shortened",                  "Z7-12:Ac",      "Delta11 + 2x beta-oxidation"),
    ("R4a terminus triad: alcohol",         "Z11-16:OH",     "Delta11 + FAR"),
    ("R4b terminus triad: acetate",         "Z11-16:Ac",     "Delta11 + FAR + acetyltransferase"),
    ("R4c terminus triad: aldehyde",        "Z11-16:Ald",    "Delta11 + FAR + oxidase"),
    ("R5 second desaturase identity (D9)",  "Z9-14:Ac",      "Delta9 + FAR + acetyltransferase"),
]

def run_panel():
    reach = enumerate_reachable(use_bifunctional=True)
    reach_no_bif = enumerate_reachable(use_bifunctional=False)
    print(f"== Mechanistic Oracle A: reachable Type-I terminals (conservative op set) = {len(reach)} ==")
    print("\n== GATE-3 5-ROUTE ENZYMOLOGY PANEL (blindspot-B empirical check) ==")
    npass = 0
    for name, target, mech in ROUTES:
        ik = target_ikey(target)
        ok = ik in reach
        npass += ok
        print(f"  [{'PASS' if ok else 'FAIL'}] {name:34s} {target:14s} via {mech}")
    print(f"  -> {npass}/{len(ROUTES)} documented routes reproduced with correct regio/Z-E")
    # adversarial control: bombykol must be UNREACHABLE without the bifunctional op
    bomb = target_ikey("E10,Z12-16:OH")
    without = bomb in reach_no_bif
    print("\n== ADVERSARIAL CONTROL (the panel's specific point) ==")
    print(f"  bombykol reachable WITHOUT bifunctional desaturase: {without}  "
          f"-> {'GOOD (correctly fails; generic 2-desaturation rule cannot make the conjugated diene)' if not without else 'BAD (false reachability)'}")
    print(f"  bombykol reachable WITH bifunctional desaturase:    {bomb in reach}")
    return npass, len(ROUTES), (not without)

if __name__ == "__main__":
    run_panel()
