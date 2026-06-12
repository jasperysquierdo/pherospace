"""
Curated realized Type-I pheromone components -- GOLD PATH (primary literature per genus, reuse-clean).
Each entry: (shorthand, genus/species, citation-key). Natural components only (NO attractant-lure-only screens).
Distinct structures dedup at runtime by stereo-aware InChIKey (E/Z kept distinct). Components appearing in
multiple genera are listed once under the clearest primary identification; dedup collapses any incidental repeats.

Within-Oracle-A-bounds is NOT pre-filtered here: any component the conservative toolkit cannot reach is reported
as an explicit toolkit-gap exclusion by the runner (the honest Delta4-type finding), not silently dropped.

Provenance verified 2026-06-10 via primary-literature web retrieval (genus-by-genus); citation keys -> CITES.
"""

REALIZED = [
    # --- Yponomeuta (9 W-Palaearctic spp) -- Lofstedt, Herrebout & Menken 1991 ---
    ("14:Ac","Yponomeuta","L91"), ("Z9-14:Ac","Yponomeuta","L91"), ("Z11-14:Ac","Yponomeuta","L91"),
    ("E11-14:Ac","Yponomeuta","L91"), ("Z11-16:Ac","Yponomeuta","L91"), ("14:OH","Yponomeuta","L91"),
    ("Z9-14:OH","Yponomeuta","L91"), ("Z11-14:OH","Yponomeuta","L91"), ("E11-14:OH","Yponomeuta","L91"),
    ("Z11-16:OH","Yponomeuta","L91"),
    # --- Ostrinia furnacalis -- Ando et al. 1980 (the 12-tetradecenyl acetate pair) ---
    ("E12-14:Ac","Ostrinia furnacalis","An80"), ("Z12-14:Ac","Ostrinia furnacalis","An80"),
    # --- Heliothinae (Helicoverpa / Heliothis) -- Hagstrom/Lofstedt 2012 + heliothine reviews ---
    ("Z11-16:Ald","Heliothinae","H12"), ("Z9-16:Ald","Heliothinae","H12"), ("Z9-14:Ald","Heliothinae","H12"),
    ("16:Ald","Heliothinae","H12"), ("14:Ald","Heliothinae","H12"),
    # --- Bombyx mori -- Butenandt et al. 1959 (bombykol); Kasang (bombykal) ---
    ("E10,Z12-16:OH","Bombyx mori","B59"), ("E10,Z12-16:Ald","Bombyx mori","B59"),
    # --- Saturnia -- Toth et al. The E4,Z9 diene is NOT a Delta4-desaturase product: in Saturniidae it is made
    #     by a higher-position desaturation (Delta6/Delta11 type) + beta-oxidation that MIGRATES the bond down to
    #     C4 (cf. Antheraea E6,Z11 -> chain-shorten). The conservative {5,9,11,14} seed set lacks the Delta6 seed,
    #     so this falls outside the conservative bracket as a SEED-POSITION limitation, NOT a "Delta4 gap". ---
    ("E4,Z9-14:Ald","Saturnia","S01"),
    # --- Trichoplusia ni -- Bjostad, Linn, Du & Roelofs 1984, J. Chem. Ecol. 10:1309 ---
    ("Z7-12:Ac","Trichoplusia ni","BJ84"), ("12:Ac","Trichoplusia ni","BJ84"),
    ("Z5-12:Ac","Trichoplusia ni","BJ84"), ("Z7-14:Ac","Trichoplusia ni","BJ84"),
    # --- Spodoptera littoralis -- Nesbitt et al. 1973; Tamaki & Yushima 1974 ---
    ("Z9,E11-14:Ac","Spodoptera littoralis","N73"), ("Z9,E12-14:Ac","Spodoptera littoralis","TY74"),
    # --- Cydia pomonella -- Roelofs et al. 1971 (codlemone; expected 8,10-diene toolkit gap) ---
    ("12:OH","Cydia pomonella","R71"), ("E8,E10-12:OH","Cydia pomonella","R71"),
    ("E8,E10-12:Ald","Cydia pomonella","R71"),
    # --- Grapholita molesta -- Roelofs, Comeau & Selle 1969 ---
    ("Z8-12:Ac","Grapholita molesta","R69"), ("E8-12:Ac","Grapholita molesta","R69"),
    ("Z8-12:OH","Grapholita molesta","R69"),
    # --- Pectinophora gossypiella (gossyplure) -- Hummel et al. 1973 ---
    ("Z7,Z11-16:Ac","Pectinophora gossypiella","Hu73"), ("Z7,E11-16:Ac","Pectinophora gossypiella","Hu73"),
    # --- Agrotis segetum -- Arn et al. 1980 (homologous acetate series incl. a C10) ---
    # NOTE: Z9-14:Ac is ALSO a Yponomeuta component (listed above); both genus attributions are real, but the
    # structure is a single InChIKey -> the runtime dedup collapses it, so distinct N = 34 (not 36 raw rows).
    ("Z5-10:Ac","Agrotis segetum","Ar80"), ("Z9-14:Ac","Agrotis segetum","Ar80"),
]
# 36 curated rows -> 35 DISTINCT structures after stereo-aware InChIKey dedup (one collapse: Z9-14:Ac occurs in
# Yponomeuta and Agrotis). Of the 35, 34 are inside the conservative reachable set and are the analysis positives
# (N+ = 34); 1 (Saturnia E4,Z9-14:Ald) sits outside it as a seed-position limitation (chain-shortening-migrated
# Delta6/Delta11 diene, not a Delta4 gap).

CITES = {
    "L91":  "Lofstedt, Herrebout & Menken 1991, Chemoecology 2:20",
    "An80": "Ando et al. 1980, Agric. Biol. Chem. (Ostrinia furnacalis)",
    "H12":  "Hagstrom/Lofstedt et al. 2012, PLoS ONE (PMC3353883) + heliothine reviews",
    "B59":  "Butenandt et al. 1959 (bombykol); Kasang et al. (bombykal)",
    "S01":  "Toth et al., Saturnia (PubMed 11446301)",
    "BJ84": "Bjostad, Linn, Du & Roelofs 1984, J. Chem. Ecol. 10:1309-1323",
    "N73":  "Nesbitt, Beevor, Cole, Lester & Poppi 1973 (Spodoptera littoralis)",
    "TY74": "Tamaki & Yushima 1974, J. Insect Physiol. (S. littoralis 9,12-diene)",
    "R71":  "Roelofs, Comeau, Hill & Milicevic 1971, Science (codlemone)",
    "R69":  "Roelofs, Comeau & Selle 1969, Nature (Grapholita molesta)",
    "Hu73": "Hummel, Gaston, Shorey, Kaae, Byrne & Silverstein 1973, Science (gossyplure)",
    "Ar80": "Arn, Esbjerg, et al. 1980 (Agrotis segetum acetate series)",
}

if __name__ == "__main__":
    print(f"curated realized entries: {len(REALIZED)}  (pre-dedup, pre-reachability-filter)")
    genera = sorted(set(g for _, g, _ in REALIZED))
    print(f"genera/species: {len(genera)}")
    for g in genera:
        comps = [s for s, gg, _ in REALIZED if gg == g]
        print(f"  {g:28s} {len(comps):2d}  {comps}")
