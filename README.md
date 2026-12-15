# danaseq-rust: the danaSeq metagenomics pipeline rewritten in Rust

Backup of the cryomics.org report at https://cryomics.org/reports/danaseq-rust/ (draft).

The report describes [rec3141/danaseq-rust](https://github.com/rec3141/danaseq-rust), a set of 72 Rust programs
that replace the tools behind the lab's [danaSeq](https://github.com/rec3141/danaSeq) metagenome pipeline. The
report has no analysis code of its own: every number in it comes from benchmark outputs produced while building
danaseq-rust, summarized below.

## Where the numbers come from

| Claim in the report | Source | Checked independently |
|---|---|---|
| 72 programs; 68 ready, 3 experimental assemblers, 1 optional binner; licences | `CRATES.md` and the crate manifests in danaseq-rust at commit 511c416 | Yes (licence and manifest audit by a second agent) |
| Prodigal port matches Prodigal 2.6.3 on 113,305 of 113,313 genes | Gene-by-gene comparison on ERR15799235 (69.0 Mb) and 27.1 Mb of circular nanopore contigs | Yes, recomputed from the saved outputs |
| Gene calling 11 s (4 threads) vs 155 s (Prodigal, 1 thread) | Developer timing on ERR15799235 | No |
| checkm2-rs matches CheckM2 1.1.0 on all 388 bins with shared inputs; 0.78 and 0.22 point mean gaps end to end | Paired score table, figure `img/checkm2-parity.png` | Yes, checked against the raw score reports |
| Binning workflow median 2.4 min (Rust, 4 cores) vs 45.5 min (upstream, 32 cores) per sample | Nextflow traces and Rust driver traces, figure `img/time-accumulation.png` | No |
| Two code reviews: 138 indexed findings (137 numbered and triaged) at 511c416 (Claude Opus 5.5), then data-loss paths at 569a187 (GPT-6.3 Astra); developers' fixes in 3324c5b | Review reports and the developers' triage, kept with the lab's working files | Findings yes (each marked by run or by reading); developers' fix verification (932 tests, 62/62 gzip readers) no |

`report/` holds the report folder as built (`index.html`, `report.json`, `img/`).

Text and figures: CC BY 4.0. Repository files: MIT (see `LICENSE`).
