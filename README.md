# pherospace

**Biosynthesis-aware enumeration and annotation of Type-I lepidopteran pheromone chemical space.**

`pherospace` builds the set of moth Type-I (fatty-acyl, C10–C18 acetates, alcohols, and aldehydes) pheromone
structures that a documented enzymatic toolkit can reach, and annotates every candidate with biosynthetic
complexity, signal-performance coordinates, public-database occupancy, and predicted gas-chromatographic
retention indices. It turns a scattered set of analysis scripts into a reusable library for chemical-ecology
morphospace work and for placing unknown GC peaks.

## Why

The realized chemical space of insect sex pheromones is small, but the space biosynthesis can reach is much
larger and mostly unexamined. Researchers studying pheromone evolution, screening for new components, or
identifying unknown GC peaks need (1) a principled enumeration of what is *makeable*, partitioned by biochemical
defensibility, and (2) per-structure annotations they can compute without a wet lab. `pherospace` provides both,
with explicit, honest provenance flags on every predicted value.

## Install

```bash
pip install -e .          # from a clone
# requires Python >=3.9, rdkit, numpy
```

## Quick start

```python
import pherospace as ps

# 1. Build the annotated candidate library (well-documented core desaturase seed).
lib = ps.build_library()
defensible = [r for r in lib if r["bracket"] == "defensible"]   # <=2 desaturase events (mono/di-ene)
print(len(lib), len(defensible))                                # 2848  960

# 2. Parse Pherolist shorthand to a stereo-correct SMILES.
ps.parse_shorthand("E10,Z12-16:OH")["smiles"]                   # bombykol

# 3. Predicted Kovats retention indices, with an honest domain flag.
ps.predict_ri("db5",   14, [(9, "Z")], "alcohol")               # (1667, 'measured')
ps.predict_ri("dbwax", 18, [(11, "Z")], "acetate")              # (..., 'extrap_chain')
ps.predict_ri("db5",   16, [(9,"Z"),(12,"E")], "acetate")       # (None, 'out_of_domain')  -- never fabricated

# 4. Signal-performance (Bossert-Wilson) coordinates from a molecule.
from rdkit import Chem
ps.performance_axes(Chem.MolFromSmiles(ps.parse_shorthand("Z11-16:Ac")["smiles"]))

# 5. PubChem dark-space cross-reference (requires network).
keys = [r["inchikey"] for r in defensible]
results = ps.darkspace(keys)                                    # InChIKey -> {'status','cid'}
dark_skeletons = ps.constitutionally_dark(results)
```

## What it computes

| Layer | Function | Notes |
|---|---|---|
| Shorthand parser | `parse_shorthand` | Arn-Toth-Priesner notation to stereo-safe SMILES (guards RDKit #5226). |
| Biosynthetic enumerator | `enumerate_reachable`, `build_library` | Desaturase / chain-shortening / terminal toolkit; minimum desaturase-event complexity. |
| Volatility | `simpol1_log10P_atm` | SIMPOL.1 (Pankow & Asher 2008). |
| Active space | `performance_axes`, `specificity_scores` | Bossert-Wilson broadcast/persistence; channel specificity. |
| Retention indices | `predict_ri`, `measured_ki` | Measured (Marques et al. 2000) for C12/14/16 monoenes; transparent extrapolation for C10/C18; dienes flagged out-of-domain. |
| PubChem occupancy | `darkspace`, `constitutionally_dark` | Exact-InChIKey, date-honest ("not indexed" ≠ "never synthesised"). |

### Seed sets and honesty

- `CORE_SEED = {9, 11, 14}` — the well-documented desaturase regiochemistries (default).
- `EXTENDED_SEED = {5, 7, 8, 9, 10, 11, 14}` — adds rare, genus-specific positions (the New Zealand
  *Planotortrix*/*Ctenopseustis* complex) as a sensitivity bracket; it inflates the polyene background without
  adding recovery for the standard reference set.
- The `defensible` bracket (≤2 desaturase events) is the biochemically supportable set; the `null_tail`
  (>2 events) is a deliberately permissive background, never treated as candidate biology.
- `predict_ri` and the PubChem layer **never fabricate a value**: out-of-domain returns `None`, and database
  absence is reported as "not indexed as of the query date".

## Enzymology validation

`pherospace.run_panel()` reproduces a panel of published biosynthetic routes (bombykol, heliothine aldehyde,
chain-shortened products, terminus triad, a second desaturase identity) with correct regio/Z-E chemistry, and
confirms bombykol is **unreachable** without the bifunctional conjugating desaturase.

## Tests

```bash
pip install -e ".[test]"
pytest
```

## License

Code: MIT (see `LICENSE`). The bundled measured retention-index values are reproduced, with citation, from
Marques, McElfresh & Millar (2000), *J. Braz. Chem. Soc.* 11(6):592–599.

## Citation

If you use `pherospace`, please cite the JOSS paper (see `CITATION.cff`) and the underlying method sources listed
in `paper.bib`.
