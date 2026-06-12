"""Tests for pherospace. Fast offline checks (no network); the PubChem layer is exercised by mocking only."""
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

import pherospace as ps
from pherospace import biosynthesis


def test_parse_bombykol_formula_and_stereo():
    r = ps.parse_shorthand("E10,Z12-16:OH")
    m = Chem.MolFromSmiles(r["smiles"])
    assert rdMolDescriptors.CalcMolFormula(m) == "C16H30O"   # hexadecadienol
    assert not r["errors"]
    # both double bonds keep defined geometry (RDKit #5226 guard)
    assert len(ps.geometry_readback(r["smiles"])) == 2


def test_parser_rejects_garbage():
    import pytest
    with pytest.raises(Exception):
        ps.parse_shorthand("not-a-pheromone")


def test_enzymology_panel():
    npass, ntotal, control_ok = ps.run_panel()
    assert npass == ntotal          # every documented route reproduced
    assert control_ok               # bombykol correctly UNREACHABLE without the bifunctional desaturase


def test_core_seed_reachable_count():
    biosynthesis.DESAT_POSITIONS = dict(ps.CORE_SEED)
    reach = ps.enumerate_reachable()
    assert len(reach) == 2848       # F2-corrected core {9,11,14} + bifunctional


def test_volatility_ordering():
    # a heavier C16 acetate is less volatile (more negative log10 P) than a lighter C14 alcohol
    c16ac = ps.log10P_from_smiles(ps.parse_shorthand("Z11-16:Ac")["smiles"])
    c14oh = ps.log10P_from_smiles(ps.parse_shorthand("Z9-14:OH")["smiles"])
    assert c16ac < c14oh


def test_activespace_tradeoff():
    a = ps.performance_axes(Chem.MolFromSmiles(ps.parse_shorthand("Z9-14:Ac")["smiles"]))
    b = ps.performance_axes(Chem.MolFromSmiles(ps.parse_shorthand("Z11-16:Ac")["smiles"]))
    assert b["log_T"] > a["log_T"]   # heavier persists longer
    assert b["log_B"] < a["log_B"]   # heavier broadcasts less


def test_kovats_measured_and_out_of_domain():
    assert ps.predict_ri("db5", 14, [(9, "Z")], "alcohol") == (1667, "measured")
    assert ps.measured_ki("db5", 16, 11, "Z", "acetate") == 2004     # Z11-16:OAc measured
    # a diene is out of the measured domain -> no fabricated retention index
    ri_diene, dom_diene = ps.predict_ri("db5", 16, [(9, "Z"), (12, "E")], "acetate")
    assert ri_diene is None and dom_diene == "out_of_domain"
    # C18 monoene -> transparent chain extrapolation, value present and flagged
    ri, dom = ps.predict_ri("db5", 18, [(11, "Z")], "acetate")
    assert dom == "extrap_chain" and ri is not None


def test_build_library_brackets():
    lib = ps.build_library(with_kovats=False, with_activespace=False)
    assert len(lib) == 2848
    defensible = [r for r in lib if r["bracket"] == "defensible"]
    realized = [r for r in lib if r["realized"]]
    assert len(defensible) == 960
    assert len(realized) == 34
    # every realized component falls inside the defensible bracket
    assert all(r["bracket"] == "defensible" for r in realized)
