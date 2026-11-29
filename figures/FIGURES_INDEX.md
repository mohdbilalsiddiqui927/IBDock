# Figures index
Every panel is a separate file (SVG with live text, PDF, 900 dpi PNG). Figures 1-3 and 8 are artwork. File names contain no spaces.
Style: Palatino (TeX Gyre Pagella in the files), colours co-crystal #2b5aa0, fpocket #18512f, P2Rank #550022, blind #554400, no grid lines.

| Figure (manuscript) | Files in `Main/` | Content |
|---|---|---|
| 1-3 | Figure1_Workflow, Figure2_final, Figure3_final | Workflow, search-space provenance, validation architecture (artwork) |
| 4 | Figure_4a, 4b | Astex success by strategy; per-complex sPyRMSD |
| 5 | Figure_5a, 5b, 5c | Box volume; success by ligand enclosure; GEE odds ratios |
| 6 | Figure_6a, 6b, 6c | Exhaustiveness/seed sensitivity; seed consistency |
| 7 | Figure_7a, 7b | Coordinate bridge vs sPyRMSD (Top-1, best) |
| 8 | Figure_8 | Aging-associated case study (artwork) |
| 9 | Figure_9a, 9b, 9c | Cross-docking: Top-1; site capture; Top-1 given site |
| 10 | Figure_10a, 10b | Imatinib repurposing: RMSD; Vina score |

| SI figure | Files in `SI/` | Content |
|---|---|---|
| S1 | Figure_S1a, S1b | ECDF of sPyRMSD (Top-1, best) |
| S2 | Figure_S2 | Outcome breakdown |
| S3 | Figure_S3 | Correspondence-route coverage |
| S4 | Figure_S4a, S4b | Score distribution; score vs recovery (AUC) |

Reproduce: `python benchmark/scripts/make_pub_figures.py benchmark/data figures` (searches the data folder recursively for astex_merged.csv, astex_geometry.csv, gee_res.pkl, cross_main.csv, cross_cond.csv). The script names its cross-docking and repurposing outputs Figure_8 and Figure_9; they correspond to manuscript Figures 9 and 10. Figure 10 values are the Table 13 numbers embedded in the script.
