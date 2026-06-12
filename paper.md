---
title: 'pherospace: biosynthesis-aware enumeration and annotation of Type-I lepidopteran pheromone chemical space'
tags:
  - Python
  - chemical ecology
  - cheminformatics
  - pheromones
  - Lepidoptera
  - chemical space
  - gas chromatography
authors:
  - name: Jasper Ysquierdo
    orcid: 0009-0007-7023-299X
    affiliation: 1
affiliations:
  - name: Independent Researcher
    index: 1
date: 11 June 2026
bibliography: paper.bib
---

# Summary

The sex pheromones of moths are among the best-characterized chemical signals in biology, yet the structures
that recur across species are a small subset of what fatty-acyl biosynthesis can build. `pherospace` is a Python
library that constructs the Type-I (fatty-acyl, C10 to C18 acetates, alcohols, and aldehydes) pheromone
structures reachable from a documented enzymatic toolkit and annotates every candidate with four layers of
per-structure information: biosynthetic complexity (the minimum number of desaturase enzyme events), signal
performance (a SIMPOL.1 vapor-pressure axis and Bossert-Wilson active-space coordinates), public-database
occupancy (a PubChem cross-reference), and predicted gas-chromatographic retention indices on the two standard
column polarities. A single call returns an annotated candidate library partitioned into a biochemically
defensible bracket and a deliberately permissive combinatorial background. The package also provides a
stereochemistry-safe parser for the Arn-Toth-Priesner shorthand used throughout the chemical-ecology literature,
and an enzymology validation panel that reproduces published biosynthetic routes.

# Statement of need

Researchers studying pheromone evolution, screening for unidentified components, or placing an unknown
gas-chromatography peak need two things that are currently assembled ad hoc for each study: a principled
enumeration of which structures biosynthesis can reach, and per-structure annotations they can compute without a
wet lab. Existing pheromone resources are databases of *realized* compounds [@byers2006]; there is no reusable,
open tool for enumerating and annotating the *reachable* space around them. `pherospace` fills that gap. It
encodes the documented desaturase, chain-shortening, and terminal-group operations [@roelofs2003; @moto2004;
@hagstrom2014] as a forward enumerator, computes a minimum desaturase-event complexity coordinate, and layers on
validated physical and cheminformatic annotations: SIMPOL.1 volatility [@pankow2008], Fuller-Schettler-Giddings
diffusivity and Bossert-Wilson active-space geometry [@fuller1966; @bossert1963], measured Kovats retention
indices for the monounsaturated C12, C14, and C16 series [@marques2000] with transparent extrapolation elsewhere,
and an exact-InChIKey PubChem occupancy check.

The design emphasis is honesty about provenance, which makes the tool suitable for rigorous morphospace studies.
Every predicted value carries a flag describing how it was obtained: the well-documented desaturase core is the
default seed set, with rarer genus-specific regiochemistries available only as an explicit sensitivity bracket;
the reachable set is split into a biochemically defensible bracket and a labeled combinatorial null background so
that enumerator generosity is never mistaken for biology; retention-index predictions return `None` rather than a
fabricated number when out of the measured domain; and PubChem absence is reported as "not indexed as of the
query date", not as a biological claim. This mirrors the cautions that any chemical-morphospace occupancy study
must respect, where arrival and reachability, rather than database absence, dominate what is observed
[@dingle2022].

# Functionality

`pherospace.build_library()` returns the annotated candidate library as a list of records. Lower-level functions
expose each layer independently: `parse_shorthand`, `enumerate_reachable`, `simpol1_log10P_atm`,
`performance_axes`, `specificity_scores`, `predict_ri`, and `darkspace`. `run_panel()` runs the enzymology
validation, reproducing a panel of published routes (including bombykol via the bifunctional conjugating
desaturase) with correct regio- and Z/E-chemistry and confirming that bombykol is unreachable without that
enzyme. The package depends only on RDKit and NumPy; the PubChem layer additionally requires network access.

# Acknowledgements

Measured retention-index values are reproduced, with citation, from Marques, McElfresh and Millar (2000).

# References
