# danaseq-rust: the danaSeq metagenomics pipeline rewritten in Rust

Backup and derived parity results for the cryomics.org report at https://cryomics.org/reports/danaseq-rust/ (draft).

The report describes [rec3141/danaseq-rust](https://github.com/rec3141/danaseq-rust), 72 standalone zero-dependency
Rust programs replacing the tools behind the lab's [danaSeq](https://github.com/rec3141/danaSeq) metagenome pipeline.

## Repository contents

- `report/`: backup of `site/reports/danaseq-rust/` as built (`index.html`, `report.json`, `data/`, `img/`).
- `results/`: derived benchmark and parity outputs at commit `410a575` (`parity_all72_410a575.json`,
  `checkm2_388_410a575.csv`, `checkm2_388_410a575_summary.json`, `polar16_410a575_summary.json`,
  `err15799235_parity_410a575.json`, `geniceii_circ_parity_410a575.json`).
- `scripts/build_parity_and_figures.py`: builds the public 72-crate parity JSON and regenerates `img/checkm2-parity.png`.

## Where the numbers come from

| Claim in the report | Source | Checked independently |
|---|---|---|
| 72 programs; 68 ready, 3 experimental assemblers, 1 optional binner; licences | `CRATES.md` and crate manifests in danaseq-rust | Yes (licence and manifest audit by a second model family) |
| Prodigal port matches Prodigal 2.6.3 on 113,305 of 113,313 genes (99.993%), byte-identical between `511c416` and `410a575` | `results/err15799235_parity_410a575.json`, `results/geniceii_circ_parity_410a575.json` | Parity count verified independently from saved `511c416` outputs; `410a575` SHA-256 byte-identity verified by developer |
| Gene calling 9.2 s (4 threads) / 33.0 s (1 thread) vs 245.1 s for Prodigal 2.6.3 (1 thread) on ERR15799235 (69.0 Mb) | Fresh developer timing at `410a575` on the same host | No |
| `checkm2-rs` at `410a575` matches CheckM2 1.1.0 on all 388 bins with shared inputs (`0.00 pp` max gap, identical to `511c416`); `0.88 pp` completeness and `0.17 pp` contamination MAE end to end with `orfcall-rs` | `results/checkm2_388_410a575.csv`, `results/checkm2_388_410a575_summary.json`, `report/img/checkm2-parity.png` | Shared-input and `511c416` parity verified independently; `410a575` re-run by developer |
| 72-crate parity at `410a575` (53 live upstream comparisons: 16 exact, 15 near-exact, 15 high agreement, 7 different algorithm; 19 custom/no local upstream; median 12.1× speedup across 50 timed pairs) | `results/parity_all72_410a575.json` (`report/data/parity_72.json`) | No (developer measurements at `410a575`) |
| Polar 16 binning workflow: median 1.9 min (112.8 s) per sample at `410a575` (4 cores, 0 failed stages, peak RSS 968 MB), down from 2.4 min at `511c416` and 45.5 min upstream (32 cores) | `results/polar16_410a575_summary.json` and `report/img/time-accumulation.png` | No (developer measurements) |
| Four cross-family code reviews covering all 72 crates (Claude Opus 5.5 at `511c416` and `3324c5b`; GPT-6.3 Astra at `569a187` and `04adf19`), fixed at `410a575` (1,151 release tests, 0 warnings) | Cross-family review reports and independent GPT-6.3 Astra replay at `410a575` (752 tests across 49 crates, 62/62 gzip readers, 10/10 gzip writers, driver collision, 4 regressions, PERMANOVA scale invariance) | Yes (independent GPT-6.3 Astra replay of the exact `410a575` archive) |

Text and figures: CC BY 4.0. Repository files: MIT (see `LICENSE`).
