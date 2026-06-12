"""
Arn-Toth-Priesner (Pherolist) shorthand -> SMILES parser.  Jasper Research / Pheromone Chemical-Space Map.

Scope: Type-I straight-chain fatty-acyl pheromone notation, e.g.
    Z9-14:Ac        (Z)-9-tetradecen-1-yl acetate
    Z9,E12-14:OAc   (9Z,12E)-tetradeca-9,12-dien-1-yl acetate
    Z11-16:OH       (Z)-11-hexadecen-1-ol
    Z9-14:Ald       (Z)-9-tetradecenal
    E10,Z12-16:OH   bombykol (conjugated, mixed E/Z)
    14:Ac           tetradecyl acetate (saturated)

Design notes (per the standing adversarial panel):
 - Z/E is set explicitly with RDKit STEREOCIS/STEREOTRANS using the CHAIN-CARBON stereo references, then
   read back to confirm no double bond silently collapsed to STEREONONE (the RDKit #5226 failure mode).
 - Notation Z == chain-cis: for an internal fatty-chain alkene each sp2 carbon bears one H and one chain
   carbon, the chain carbon is the higher-CIP substituent, so chain-cis == Z. We therefore encode Z as
   STEREOCIS with stereo atoms = the two flanking chain carbons.
 - Structural correctness is checked INDEPENDENTLY of any reference SMILES via molecular formula.
"""
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import re

# functional group -> (extra C, extra O, base saturated H for an n-carbon chain, label)
# saturated base H (no double bonds), as a function of chain length n:
#   alcohol  CnH(2n+2)O        acetate  C(n+2)H(2n+4)O2
#   aldehyde CnH(2n)O          formate  C(n+1)H(2n+2)O2
FUNC = {
    "OH":  "alcohol",
    "Ac":  "acetate",
    "OAc": "acetate",
    "Ald": "aldehyde",
    "CHO": "aldehyde",
    "Fo":  "formate",
}

class ParseError(Exception):
    pass

def expected_formula(n, ndb, func):
    """Independent structural ground truth: molecular formula from (n, #double bonds, group)."""
    if func == "alcohol":
        C, H, O = n, 2*n + 2 - 2*ndb, 1
    elif func == "acetate":
        C, H, O = n + 2, 2*n + 4 - 2*ndb, 2
    elif func == "aldehyde":
        C, H, O = n, 2*n - 2*ndb, 1
    elif func == "formate":
        C, H, O = n + 1, 2*n + 2 - 2*ndb, 2
    else:
        raise ParseError(f"no formula rule for {func}")
    parts = f"C{C}" + (f"H{H}" if H else "") + (f"O{O}" if O > 1 else ("O" if O == 1 else ""))
    return parts

_DB_TOKEN = re.compile(r"^([ZE]?)(\d+)$|^(\d+)([ZE]?)$")

def _parse_double_bonds(spec):
    """'Z9,E12' or '9Z,12E' -> [(9,'Z'),(12,'E')].  '' -> []."""
    if not spec:
        return []
    out = []
    for tok in spec.split(","):
        tok = tok.strip()
        m = _DB_TOKEN.match(tok)
        if not m:
            raise ParseError(f"bad double-bond token: {tok!r}")
        if m.group(2) is not None:      # geometry-first form  Z9
            geom, pos = m.group(1), int(m.group(2))
        else:                            # position-first form  9Z
            pos, geom = int(m.group(3)), m.group(4)
        out.append((pos, geom or ""))
    return out

def parse_shorthand(token):
    """Return dict(token, smiles, n, double_bonds, func, stereo_defined, errors)."""
    errors = []
    raw = token.strip()
    if ":" not in raw:
        raise ParseError(f"no functional-group suffix in {raw!r}")
    head, grp = raw.rsplit(":", 1)
    grp = grp.strip()
    if grp not in FUNC:
        raise ParseError(f"unknown functional group {grp!r}")
    func = FUNC[grp]

    if "-" in head:
        db_spec, chain = head.rsplit("-", 1)
    else:
        db_spec, chain = "", head
    if not chain.isdigit():
        raise ParseError(f"chain length not an integer in {raw!r}")
    n = int(chain)
    dbs = _parse_double_bonds(db_spec)

    smiles, stereo_defined = _build_smiles(n, dbs, func, errors)

    # independent structural check: formula
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ParseError(f"RDKit could not parse built SMILES {smiles!r}")
    got = rdMolDescriptors.CalcMolFormula(m)
    want = expected_formula(n, len(dbs), func)
    # CalcMolFormula returns e.g. 'C16H30O2'; compare ignoring trailing nothing
    if not _formula_match(got, want):
        errors.append(f"FORMULA MISMATCH got {got} want {want}")

    return dict(token=raw, smiles=smiles, n=n, double_bonds=dbs, func=func,
                stereo_defined=stereo_defined, errors=errors)

def _formula_match(got, want):
    # normalise both via RDKit by building from formula is overkill; compare canonical element counts
    def counts(f):
        d = {}
        for el, num in re.findall(r"([A-Z][a-z]?)(\d*)", f):
            if el:
                d[el] = d.get(el, 0) + (int(num) if num else 1)
        return d
    return counts(got) == counts(want)

def _build_smiles(n, dbs, func, errors):
    mol = Chem.RWMol()
    # C1..Cn  -> indices 0..n-1
    cidx = [mol.AddAtom(Chem.Atom(6)) for _ in range(n)]
    for i in range(n - 1):
        mol.AddBond(cidx[i], cidx[i + 1], Chem.BondType.SINGLE)

    # functional group at C1 (idx 0)
    if func == "alcohol":
        o = mol.AddAtom(Chem.Atom(8)); mol.AddBond(cidx[0], o, Chem.BondType.SINGLE)
    elif func == "acetate":
        o_ester = mol.AddAtom(Chem.Atom(8)); mol.AddBond(cidx[0], o_ester, Chem.BondType.SINGLE)
        c_carb = mol.AddAtom(Chem.Atom(6)); mol.AddBond(o_ester, c_carb, Chem.BondType.SINGLE)
        o_dbl = mol.AddAtom(Chem.Atom(8)); mol.AddBond(c_carb, o_dbl, Chem.BondType.DOUBLE)
        c_me = mol.AddAtom(Chem.Atom(6)); mol.AddBond(c_carb, c_me, Chem.BondType.SINGLE)
    elif func == "aldehyde":
        o_dbl = mol.AddAtom(Chem.Atom(8)); mol.AddBond(cidx[0], o_dbl, Chem.BondType.DOUBLE)
    elif func == "formate":
        o_ester = mol.AddAtom(Chem.Atom(8)); mol.AddBond(cidx[0], o_ester, Chem.BondType.SINGLE)
        c_form = mol.AddAtom(Chem.Atom(6)); mol.AddBond(o_ester, c_form, Chem.BondType.SINGLE)
        o_dbl = mol.AddAtom(Chem.Atom(8)); mol.AddBond(c_form, o_dbl, Chem.BondType.DOUBLE)

    # set double bonds Cp=Cp+1 (pos is 1-based lower carbon)
    for pos, geom in dbs:
        if pos < 1 or pos >= n:
            raise ParseError(f"double-bond position {pos} out of range for C{n}")
        b = mol.GetBondBetweenAtoms(cidx[pos - 1], cidx[pos])
        b.SetBondType(Chem.BondType.DOUBLE)

    m = mol.GetMol()
    Chem.SanitizeMol(m)

    # set stereo using chain-carbon references; Z(notation)=chain-cis=STEREOCIS
    stereo_defined = True
    for pos, geom in dbs:
        if not geom:
            stereo_defined = False
            continue
        lo, hi = cidx[pos - 1], cidx[pos]          # Cp, Cp+1
        ref_lo = cidx[pos - 2] if pos - 2 >= 0 else None   # C(p-1)
        ref_hi = cidx[pos + 1] if pos + 1 <= n - 1 else None  # C(p+2)
        if ref_lo is None or ref_hi is None:
            errors.append(f"terminal double bond at {pos}: stereo undefined")
            stereo_defined = False
            continue
        b = m.GetBondBetweenAtoms(lo, hi)
        b.SetStereoAtoms(ref_lo, ref_hi)
        b.SetStereo(Chem.BondStereo.STEREOCIS if geom == "Z" else Chem.BondStereo.STEREOTRANS)

    # propagate double-bond stereo to neighboring single-bond directions (/ \) so the SMILES
    # writer emits geometry; without this RDKit silently drops it (issue #5226).
    Chem.SetDoubleBondNeighborDirections(m)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)

    # READBACK GUARD (#5226): every requested-stereo bond must NOT be STEREONONE
    want_stereo = sum(1 for _, g in dbs if g)
    got_stereo = sum(1 for b in m.GetBonds()
                     if b.GetBondType() == Chem.BondType.DOUBLE
                     and b.GetStereo() in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOE,
                                           Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS))
    if got_stereo < want_stereo:
        errors.append(f"STEREO LOST: requested {want_stereo} defined bonds, readback {got_stereo}")

    return Chem.MolToSmiles(m), stereo_defined


def geometry_readback(smiles):
    """Re-parse output SMILES fresh and return list of (E/Z) per stereo double bond (independent of build)."""
    m = Chem.MolFromSmiles(smiles)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    out = []
    for b in m.GetBonds():
        if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() != Chem.BondStereo.STEREONONE:
            out.append(str(b.GetStereo()))
    return out
