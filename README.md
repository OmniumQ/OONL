# OONL — Omnium Omega Number Line

**A higher-level geometric and dynamic research extension of ONL and OMNL**  
Researcher: Niyazi ÖCAL · [ORCID 0009-0003-6379-1479](https://orcid.org/0009-0003-6379-1479)  
Research record: **8 December 2026** · Candidate research model

[English](README.md) · [Türkçe](README_TR.md)

![OONL number line](figures/oonl_number_line.svg)
![OONL number line](figures/oonl_number_line_final.svg)

OONL preserves a single shared Source Number reference $\Omega_0$. Every number, including the source, may carry dynamically evolving positive and negative internal directions and a mathematical state geometry. A sphere is a representation, not a physical object, not a compulsory two-state system and not a restriction to three dimensions. Mathematical internal states and physical quantum superposition are distinguished. Existing ONL and OMNL mechanisms remain the foundation.

## Research record

| Revision | Result | Files |
|---|---|---|
| OONL R01 | Four operations in 1D–5D, up to 128D, and a convergent infinite-dimensional block example | [Arithmetic](experiments/OONL_ORNEK_R01/) |
| OONL R02 | 50 transition/norm tests, 21 order tests, five scaling conditions to 1,048,576 dimensions, 48 sorting tests | [Quantum operators and SORT](experiments/OONL_KUANTUM_SORT_R02/) |
| Geometrical analysis | Cartesian vs radial vs spherical state views; angles, norms, powers and ratios | [Equations and record](docs/ARASTIRMA_TR.md) |
| Related UCM work | Clifford algebra, fibre transport, adaptive tensor ranks and integrated candidate | [Shared UCM](related_ucm/) |

Infinite-block example: $\langle AB\rangle=6.3638850387+0.8254331699i$. At 20-qubit-equivalent dimension, the CPU vector-update median was 11.04 ms; theoretical explicit dense matrix size 16 TiB, state vector 16 MiB, explicit block coefficients 8 MiB. These are structured classical simulations, not hardware quantum advantages. Sorting: 2,274,048 → 884,352 key evaluations in 36 ordinary cases (61.11% fewer); 12 tie cases show no key-count advantage. The cached comparator used the same number of keys.

## Repository guide

- [Detailed equations and results (TR)](docs/ARASTIRMA_TR.md) · [Research record (EN)](docs/RESEARCH_EN.md)
- [Discussion and decisions (TR)](docs/KONUSMA_VE_KARARLAR_TR.txt)
- [Shared UCM record](docs/SHARED_UCM_EN.md) · [equations (TR)](docs/ORTAK_UCM_TR.md)
- [Reproduction](REPRODUCE.md) · [source inventory](SOURCE_MANIFEST.csv) · [checksums](SHA256SUMS.txt)

The code and raw results are preserved; parameters are illustrative, not established universal laws. No general infinite-dimensional theorem or full quantum hardware implementation is claimed. Experiments 1–12 were not reopened. No experiment was rerun for packaging. See [NOTICE.md](NOTICE.md); no public reuse licence has been selected.
