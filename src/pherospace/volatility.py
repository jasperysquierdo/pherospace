"""
Oracle B (signal performance) -- volatility axis via SIMPOL.1 (Pankow & Asher 2008, ACP 8:2773).

SIMPOL.1: log10(P_L / atm) = sum_k nu_k * b_k(T),  b_k(T) = B1/T + B2 + B3*T + B4*ln(T).
Table-5 coefficients transcribed from the machine-readable volcalc implementation
(github.com/Meredith-Lab/volcalc, R/simpol1.R, "from table 5 of Pankow & Asher"), which is the
exact source-of-record (NOT a PDF paraphrase). Group->b-index mapping also per that file.

This is the REAL Oracle B volatility axis (replaces the pilot proxy). Validated:
 (1) implementation self-consistency vs volcalc's documented qualitative tests (isoprene > glucose;
     dVp/dT > 0), plus pheromone-class ordering;
 (2) quantitative -- predicted vs EXPERIMENTAL Vp, see validate_oracle_b.py.

Scope note: developed for 0-120 C; group set here covers the Type-I pheromone classes (carbon number,
C=C, alkyl-OH, aldehyde, ketone, acid, ester, ether). Groups absent from our chemistry default to 0.
"""
import math
from rdkit import Chem

# k: (B1, B2, B3, B4)  -- Pankow & Asher 2008 Table 5, via volcalc R/simpol1.R (verbatim)
_B = {
    0:  (-4.26938e+02,  2.89223e-01,  4.42057e-03,  2.92846e-01),
    1:  (-4.11248e+02,  8.96919e-01, -2.48607e-03,  1.40312e-01),
    2:  (-1.46442e+02,  1.54528e+00,  1.71021e-03, -2.78291e-01),
    3:  ( 3.50262e+01, -9.20839e-01,  2.24399e-03, -9.36300e-02),
    4:  (-8.72770e+01,  1.78059e+00, -3.07187e-03, -1.04341e-01),
    5:  ( 5.73335e+00,  1.69764e-02, -6.28957e-04,  7.55434e-03),
    6:  (-2.61268e+02, -7.63282e-01, -1.68213e-03,  2.89038e-01),
    7:  (-7.25373e+02,  8.26326e-01,  2.50957e-03, -2.32304e-01),
    8:  (-7.29501e+02,  9.86017e-01, -2.92664e-03,  1.78077e-01),
    9:  (-1.37456e+01,  5.23486e-01,  5.50298e-04, -2.76950e-01),
    10: (-7.98796e+02, -1.09436e+00,  5.24132e-03, -2.28040e-01),
    11: (-3.93345e+02, -9.51778e-01, -2.19071e-03,  3.05843e-01),
    12: (-1.44334e+02, -1.85617e+00, -2.37491e-05,  2.88290e-01),
    13: ( 4.05265e+01, -2.43780e+00,  3.60133e-03,  9.86422e-02),
    14: (-7.07406e+01, -1.06674e+00,  3.73104e-03, -1.44003e-01),
    15: (-7.83648e+02, -1.03439e+00, -1.07148e-03,  3.15535e-01),
    16: (-5.63872e+02, -7.18416e-01,  2.63016e-03, -4.99470e-02),
    17: (-4.53961e+02, -3.26105e-01, -1.39780e-04, -3.93916e-02),
    18: ( 3.71375e+01, -2.66753e+00,  1.01483e-03,  2.14233e-01),
    19: (-5.03710e+02,  1.04092e+00, -4.12746e-03,  1.82790e-01),
    20: (-3.59763e+01, -4.08458e-01,  1.67264e-03, -9.98919e-02),
    21: (-6.09432e+02,  1.50436e+00, -9.09024e-04, -1.35495e-01),
    22: (-1.02367e+02, -7.16253e-01, -2.90670e-04, -5.88556e-01),
    23: (-1.93802e+03,  6.48262e-01,  1.73245e-03,  3.47940e-02),
    24: (-5.26919e+00,  3.06435e-01,  3.25397e-03, -6.81506e-01),
    25: (-2.84042e+02, -6.25424e-01, -8.22474e-04, -8.80549e-02),
    26: ( 1.50093e+02,  2.39875e-02, -3.37969e-03,  1.52789e-02),
    27: (-2.03387e+01, -5.48718e+00,  8.39075e-03,  1.07884e-01),
    28: (-8.38064e+02, -1.09600e+00, -4.24385e-04,  2.81812e-01),
    29: (-5.27934e+01, -4.63689e-01, -5.11647e-03,  3.84965e-01),
    30: (-1.61520e+03,  9.01669e-01,  1.44536e-03,  2.66889e-01),
}

def b_k(k, temp_k):
    B1, B2, B3, B4 = _B[k]
    return B1 / temp_k + B2 + B3 * temp_k + B4 * math.log(temp_k)

# SMARTS for the groups present in Type-I pheromone chemistry (others default 0)
_SM = {
    "hydroxyl_aliphatic": Chem.MolFromSmarts("[C;!$(C=O)][OX2H]"),
    "aldehydes":          Chem.MolFromSmarts("[CX3H1](=O)[#6]"),
    "ketones":            Chem.MolFromSmarts("[#6][CX3](=[OX1])[#6]"),
    "carbox_acids":       Chem.MolFromSmarts("[CX3](=[OX1])[OX2H]"),
    "ester":              Chem.MolFromSmarts("[#6][CX3](=[OX1])[OX2][#6]"),
    "ether_alkyl":        Chem.MolFromSmarts("[OD2]([CX4])[CX4]"),
}

def count_groups(mol):
    """Return nu vector keyed by b-index for the groups our chemistry uses."""
    nu = {k: 0 for k in _B}
    nu[0] = 1  # zeroeth constant group, always *1
    nu[1] = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)            # carbons
    nu[5] = sum(1 for b in mol.GetBonds()                                       # C=C aliphatic
                if b.GetBondType() == Chem.BondType.DOUBLE and not b.GetIsAromatic()
                and b.GetBeginAtom().GetAtomicNum() == 6 and b.GetEndAtom().GetAtomicNum() == 6)
    def n(pat): return len(mol.GetSubstructMatches(_SM[pat], uniquify=True))
    nu[7]  = n("hydroxyl_aliphatic")
    nu[8]  = n("aldehydes")
    nu[9]  = n("ketones")
    nu[10] = n("carbox_acids")
    nu[11] = n("ester")
    # ether_alkyl: subtract ester oxygens are not [OD2] between two C with a carbonyl? ester O is OD2
    # between C(=O) and C; the SMARTS [OD2]([CX4])[CX4] requires BOTH neighbors sp3, so ester's
    # acyl carbon (CX3) is excluded -> safe. Count true dialkyl ethers only.
    nu[12] = n("ether_alkyl")
    return nu

def simpol1_log10P_atm(mol, temp_c=25.0):
    """log10 of liquid vapor pressure in atm at temp_c."""
    temp_k = temp_c + 273.15
    nu = count_groups(mol)
    return sum(nu[k] * b_k(k, temp_k) for k in _B)

def log10P_from_smiles(smiles, temp_c=25.0):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"bad SMILES {smiles!r}")
    return simpol1_log10P_atm(m, temp_c)
