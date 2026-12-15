#!/usr/bin/env python3
"""Generate Figure 4 (time-accumulation.png) using 410a575 Polar-16 and PRJEB101482 traces."""
import csv
import json
import os
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BACKUP_ROOT = Path(__file__).resolve().parent.parent
RES = BACKUP_ROOT / "results"
NCLB = Path(os.environ.get("UPSTREAM_BENCH_DIR", "bench_inputs"))
CRYO_RESULTS = Path(os.environ.get("CRYO_RESULTS_DIR", "cryo_results"))
OUT_PNG = Path(os.environ.get("OUT_PNG", str(BACKUP_ROOT / "report/img/time-accumulation.png")))


def parse_nf_dur(s: str) -> float:
    s = (s or "").strip()
    if not s or s == "-":
        return 0.0
    total = 0.0
    for val, unit in re.findall(r"([0-9.]+)\s*(d|h|ms|m|s)\b", s):
        v = float(val)
        if unit == "d":
            total += v * 86400.0
        elif unit == "h":
            total += v * 3600.0
        elif unit == "m":
            total += v * 60.0
        elif unit == "s":
            total += v
        elif unit == "ms":
            total += v / 1000.0
    return total


def load_nf_trace_sums(trace_path: Path) -> dict[str, float]:
    out: dict[str, float] = {}
    with trace_path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("status") not in ("COMPLETED", "CACHED"):
                continue
            proc = row["process"]
            out[proc] = out.get(proc, 0.0) + parse_nf_dur(row.get("realtime") or row.get("duration", "0s"))
    return out


MAG_STAGES = [
    "Pre/Screen",
    "ORF /\nAnnot",
    "Markers /\nDepths",
    "Binning\n(first group)",
    "VAMB /\nMaxBin",
    "Peel +\nConsensus",
    "QC +\nDownstream",
]


def map_upstream_mag(tr: dict[str, float]) -> list[float]:
    return [
        tr.get("STAGE_INPUTS", 0.0),
        tr.get("BAKTA_BASIC", 0.0),
        tr.get("CALCULATE_GENE_DEPTHS", 0.0),
        tr.get("BIN_METABAT2", 0.0) + tr.get("BIN_SEMIBIN2", 0.0) + tr.get("BIN_COMEBIN", 0.0) + tr.get("BIN_LORBIN", 0.0),
        tr.get("BIN_VAMB", 0.0) + tr.get("BIN_MAXBIN2", 0.0),
        tr.get("DASTOOL_CONSENSUS", 0.0) + tr.get("BINETTE_CONSENSUS", 0.0) + tr.get("MAGSCOT_CONSENSUS", 0.0),
        tr.get("CHECKM2", 0.0) + tr.get("GTDBTK", 0.0),
    ]


def map_rust_stages(st: dict[str, float]) -> list[float]:
    return [
        st.get("01_eukscreen", 0.0) + st.get("02a_filter_1kb", 0.0),
        st.get("02_orfcall", 0.0),
        st.get("03_hmmscan", 0.0) + st.get("03b_markers_json", 0.0),
        st.get("04a_metabat_rs", 0.0) + st.get("04b_semibin_rs", 0.0) + st.get("04c_comebin_rs", 0.0),
        st.get("04d_vamb_rs", 0.0) + st.get("04d_maxbin_rs", 0.0),
        (st.get("05_peel_metabat_rs", 0.0) + st.get("05_peel_semibin_rs", 0.0) +
         st.get("05_peel_comebin_rs", 0.0) + st.get("05_peel_vamb_rs", 0.0) + st.get("05_peel_maxbin_rs", 0.0) +
         st.get("06a_binette_rs", 0.0) + st.get("06b_magscot_rs", 0.0) + st.get("06c_extract_bins", 0.0)),
        (st.get("07a_checkm_rs", 0.0) + st.get("07b_rrna_sort_rs", 0.0) +
         st.get("08a_mge_scan_rs", 0.0) + st.get("08b_bgc_defense_rs", 0.0) + st.get("08c_vizprep_rs", 0.0)),
    ]


def style_axes(ax, grid_c: str, axis_c: str):
    ax.set_axisbelow(True)
    ax.grid(color=grid_c, linewidth=0.85)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(axis_c)
    ax.spines["bottom"].set_color(axis_c)


def main():
    # Cryomics report palette (STYLE.md)
    C_UP = "#2a78d6"      # --c1 blue
    C_DEF = "#eb6834"     # --c2 orange
    C_F4 = "#1baf7a"      # --c3 green
    C_AMBER = "#eda100"   # --c4 amber
    C_PINK = "#e87ba4"    # --c5 pink
    C_PURPLE = "#6250d6"  # --c7 purple
    INK = "#14232c"
    INK_SOFT = "#3f5560"
    GRID = "#e6ecef"
    AXIS = "#8a9aa3"

    # --- Panel A: Polar 16 (Upstream Nextflow vs 410a575 default & fast4) ---
    d16 = json.loads((NCLB / "rust_bench_polar_16sample_complete.json").read_text())
    samples16 = list(d16["samples_all16"].keys())
    p16_new = json.loads((RES / "polar16_410a575_stages.json").read_text())

    up_mag_cum, up_mag_wall, semibin_min = [], [], []
    rs_def_cum, rs_f4_cum = [], []
    for s in samples16:
        tr = load_nf_trace_sums(CRYO_RESULTS / s / "mag/pipeline_info/trace.txt")
        semibin_min.append(tr["BIN_SEMIBIN2"] / 60.0)
        up_mag_cum.append(np.cumsum(map_upstream_mag(tr)) / 60.0)
        up_mag_wall.append(d16["samples_all16"][s]["upstream_danaseq"]["resources_32cpu"]["wall_sec"] / 60.0)
        rs_def_cum.append(np.cumsum(map_rust_stages(p16_new["default"][s]["stage_wall_sec"])) / 60.0)
        rs_f4_cum.append(np.cumsum(map_rust_stages(p16_new["fast4"][s]["stage_wall_sec"])) / 60.0)

    up_mag_cum = np.array(up_mag_cum)
    rs_def_cum = np.array(rs_def_cum)
    rs_f4_cum = np.array(rs_f4_cum)

    # --- Panel B: Upstream illumina_assembly (n=16 Polar) ---
    ASM_GROUPS = [
        ("Clumpify", ["CLUMPIFY", "FILTER_BY_TILE"]),
        ("BBDuk\nTrim/Filt", ["BBDUK_TRIM", "BBDUK_FILTER"]),
        ("Host\nRemove", ["REMOVE_HUMAN"]),
        ("Error\nCorrect", ["ERROR_CORRECT_ECCO", "ERROR_CORRECT_ECC", "ERROR_CORRECT_TADPOLE"]),
        ("Norm +\nMerge", ["NORMALIZE_READS", "MERGE_READS", "QUALITY_TRIM"]),
        ("meta\nSPAdes", ["ASSEMBLE_METASPADES"]),
        ("MEGAHIT", ["ASSEMBLE_MEGAHIT"]),
        ("SPAdes", ["ASSEMBLE_SPADES"]),
        ("Tadpole +\nDedupe", ["ASSEMBLE_TADPOLE", "DEDUPE_ASSEMBLIES"]),
        ("Mapping\n+ depths", ["MAP_READS_BBMAP", "CALCULATE_DEPTHS"]),
    ]
    asm_cum, asm_shares = [], []
    for s in samples16:
        tr = load_nf_trace_sums(CRYO_RESULTS / s / "asm/pipeline_info/trace.txt")
        vals = [sum(tr.get(p, 0.0) for p in procs) for _, procs in ASM_GROUPS]
        asm_shares.append(sum(vals[5:8]) / sum(vals))
        asm_cum.append(np.cumsum(vals) / 60.0)
    asm_cum = np.array(asm_cum)

    # --- Panel C: Multi-sample co-assemblies (PRJEB101482 410a575 + GENICEII) ---
    dp = json.loads((NCLB / "rust_bench_prjeb101482_seaice9.json").read_text())
    prjeb_up_tr = load_nf_trace_sums(CRYO_RESULTS / "PRJEB101482_paired/mag/pipeline_info/trace.txt")
    prjeb_up_cum = np.cumsum(map_upstream_mag(prjeb_up_tr)) / 60.0
    prjeb_new = json.loads((RES / "prjeb101482_410a575_stages.json").read_text())
    prjeb_def_cum = np.cumsum(map_rust_stages(prjeb_new["default"]["stage_wall_sec"])) / 60.0
    prjeb_f4_cum = np.cumsum(map_rust_stages(prjeb_new["fast4"]["stage_wall_sec"])) / 60.0

    dg = json.loads((NCLB / "rust_bench_geniceii_ont_e2e.json").read_text())
    gen_f4_st = {x["name"]: x["wall_sec"] for x in dg["fast4_pipeline"]["stages"]}
    gen_f4_cum = np.cumsum(map_rust_stages(gen_f4_st)) / 60.0
    gen_5b_raw = map_rust_stages(gen_f4_st)
    gen_5b_raw[4] += dg["lorbin_and_5binner_stages"]["lorbin_rs"]["perf"]["wall_sec"]
    gen_5b_raw[5] += dg["lorbin_and_5binner_stages"]["nclb_peel_lorbin_rs"]["perf"]["wall_sec"]
    for stname in ("binette_rs_5binner", "magscot_rs_5binner"):
        gen_5b_raw[5] += dg["lorbin_and_5binner_stages"][stname]["perf"]["wall_sec"]
    gen_5b_cum = np.cumsum(gen_5b_raw) / 60.0

    # --- Panel D: CAMI III Human Gut 20-sample ablation presets ---
    d5 = json.loads((NCLB / "rust_bench_5binner_ablation.json").read_text())
    c3_st = d5["experiment_a_cami3_human_gut"]["stage_timings"]
    CAMI_STEPS = ["MetaBAT\n-rs", "+SemiBin\n-rs", "+COMEBin\n-rs", "+MaxBin\n-rs", "+VAMB\n-rs", "+M1\nPeel", "+Consensus"]
    cami_totals = d5["experiment_a_cami3_human_gut"]["pipeline_totals"]
    stage_groups = ("01a", "01b", "01c", ("01e", "01f"), "01d", "02", "03")
    cami_curves = {}
    for name, record in cami_totals.items():
        times = [sum(c3_st[key]["wall_sec"] for key in record["stages"] if key.startswith(prefix))
                 for prefix in stage_groups]
        cami_curves[name] = np.cumsum(times)

    # --- Plot ---
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK_SOFT,
        "ytick.color": INK_SOFT,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14.6, 10.6), facecolor="#ffffff")
    fig.subplots_adjust(left=0.065, right=0.98, top=0.875, bottom=0.095, hspace=0.38, wspace=0.19)

    fig.text(0.5, 0.962, "Cumulative task time by pipeline stage", ha="center", fontsize=17.5, weight="bold")
    fig.text(
        0.5, 0.933,
        "Polar 16 metagenomes and PRJEB101482 co-assembly measured on danaseq-rust commit 410a575",
        ha="center", fontsize=11.5, color=INK_SOFT,
    )

    # Panel A
    ax = axes[0, 0]
    style_axes(ax, GRID, AXIS)
    xA = np.arange(len(MAG_STAGES))
    up_med, up_q25, up_q75 = np.median(up_mag_cum, 0), np.percentile(up_mag_cum, 25, 0), np.percentile(up_mag_cum, 75, 0)
    def_med, def_q25, def_q75 = np.median(rs_def_cum, 0), np.percentile(rs_def_cum, 25, 0), np.percentile(rs_def_cum, 75, 0)
    f4_med, f4_q25, f4_q75 = np.median(rs_f4_cum, 0), np.percentile(rs_f4_cum, 25, 0), np.percentile(rs_f4_cum, 75, 0)

    ax.fill_between(xA, up_q25, up_q75, color=C_UP, alpha=0.16)
    ax.plot(xA, up_med, "-o", color=C_UP, lw=2.4, ms=5.5,
            label=f"Upstream danaSeq mag (32 CPU, n=16; med {up_med[-1]:.1f} m, wall {np.median(up_mag_wall):.1f} m)")
    ax.fill_between(xA, def_q25, def_q75, color=C_DEF, alpha=0.18)
    ax.plot(xA, def_med, "-s", color=C_DEF, lw=2.3, ms=5.0,
            label=f"danaseq-rs default w/ VAMB (4 CPU, n=16, 410a575; med {def_med[-1]:.1f} m)")
    ax.fill_between(xA, f4_q25, f4_q75, color=C_F4, alpha=0.16)
    ax.plot(xA, f4_med, "-^", color=C_F4, lw=2.3, ms=5.2,
            label=f"danaseq-rs fast4 no-VAMB (4 CPU, n=16, 410a575; med {f4_med[-1]:.1f} m)")

    ax.annotate(
        f"SemiBin2 alone\n{np.median(semibin_min):.1f} min median",
        xy=(3, up_med[3]), xytext=(1.1, up_med[3] * 0.90),
        arrowprops=dict(arrowstyle="->", color=C_UP, lw=1.3),
        fontsize=9.5, weight="bold", color=C_UP,
    )
    ax.set_xticks(xA)
    ax.set_xticklabels(MAG_STAGES, fontsize=8.8)
    ax.set_ylabel("Cumulative stage time (min, median & IQR)", fontsize=10.5)
    ax.set_title("A. Polar 16 metagenomes — MAG binning (commit 410a575)", loc="left", fontsize=11.8, weight="bold", pad=10)
    ax.set_ylim(0, up_q75[-1] * 1.32)
    ax.legend(loc="upper left", fontsize=8.6, frameon=True, facecolor="#ffffff", edgecolor=GRID)

    # Inset zoom for the two Rust curves in Panel A
    inset = ax.inset_axes([0.52, 0.16, 0.45, 0.34])
    inset.set_facecolor("#ffffff")
    inset.grid(color=GRID, linewidth=0.7)
    inset.set_axisbelow(True)
    for sp in inset.spines.values():
        sp.set_color(AXIS)
    inset.fill_between(xA, def_q25, def_q75, color=C_DEF, alpha=0.16)
    inset.plot(xA, def_med, "-s", color=C_DEF, lw=1.8, ms=3.8)
    inset.fill_between(xA, f4_q25, f4_q75, color=C_F4, alpha=0.14)
    inset.plot(xA, f4_med, "-^", color=C_F4, lw=1.8, ms=4.0)
    inset.set_xlim(-0.2, 6.2)
    inset.set_ylim(0, 3.2)
    inset.set_yticks([0, 1, 2, 3])
    inset.set_xticks([0, 2, 4, 6])
    inset.set_xticklabels(["Pre", "Markers", "Binner 4", "QC"], fontsize=7.8)
    inset.tick_params(axis="y", labelsize=8.0)
    inset.set_ylabel("min", fontsize=8.0, labelpad=2)
    inset.set_title("Rust zoom (410a575, n=16)", fontsize=8.5, color=INK_SOFT, pad=3)

    # Panel B
    ax = axes[0, 1]
    style_axes(ax, GRID, AXIS)
    xB = np.arange(len(ASM_GROUPS))
    asm_med, asm_q25, asm_q75 = np.median(asm_cum, 0), np.percentile(asm_cum, 25, 0), np.percentile(asm_cum, 75, 0)
    ax.axvspan(4.55, 7.45, color=C_AMBER, alpha=0.14, zorder=0, label="Three de novo assemblers")
    ax.fill_between(xB, asm_q25, asm_q75, color=C_UP, alpha=0.18, zorder=2)
    ax.plot(xB, asm_med, "-o", color=C_UP, lw=2.4, ms=5.5, zorder=3,
            label=f"Upstream illumina_assembly (n=16; med {asm_med[-1]:.1f} m, Q75 {asm_q75[-1]:.1f} m)")
    asm_frac = 100.0 * np.median(asm_shares)
    ax.text(2.0, asm_med[4] + asm_q75[-1] * 0.13, "Read preparation", ha="center", fontsize=9.2,
            color=INK_SOFT, bbox=dict(boxstyle="round,pad=0.3", fc="#ffffff", ec=AXIS, lw=0.8))
    ax.text(6.0, asm_med[6] * 0.42, f"Three assemblers\n{asm_frac:.0f}% median share",
            ha="center", fontsize=9.5, weight="bold", color="#a26f00")
    ax.set_xticks(xB)
    ax.set_xticklabels([g[0] for g in ASM_GROUPS], fontsize=8.3)
    ax.set_ylabel("Cumulative stage time (min, median & IQR)", fontsize=10.5)
    ax.set_title("B. Upstream illumina_assembly — n=16 Polar", loc="left", fontsize=11.8, weight="bold", pad=10)
    ax.set_ylim(0, asm_q75[-1] * 1.22)
    ax.legend(loc="upper left", fontsize=8.8, frameon=True, facecolor="#ffffff", edgecolor=GRID)

    # Panel C
    ax = axes[1, 0]
    style_axes(ax, GRID, AXIS)
    MAG_STAGES_C = list(MAG_STAGES)
    MAG_STAGES_C[4] = "Binner 4–5\n(VAMB/Max/Lor)"
    ax.plot(xA, prjeb_up_cum, "-o", color=C_UP, lw=2.4, ms=5.3,
            label=f"PRJEB101482 9-sample (432 Mb) Upstream (sum {prjeb_up_cum[-1]:.1f} m, wall {dp['resources']['upstream_danaseq_mag_analysis']['wall_min']:.1f} m)")
    ax.plot(xA, prjeb_def_cum, "-s", color=C_DEF, lw=2.3, ms=5.0,
            label=f"PRJEB101482 danaseq-rs default (6 CPU, 410a575; {prjeb_def_cum[-1]:.1f} m)")
    ax.plot(xA, prjeb_f4_cum, "-^", color=C_F4, lw=2.3, ms=5.2,
            label=f"PRJEB101482 danaseq-rs fast4 (6 CPU, 410a575; {prjeb_f4_cum[-1]:.1f} m)")
    ax.plot(xA, gen_5b_cum, "--D", color=C_PINK, lw=2.2, ms=4.8,
            label=f"GENICEII 17-sample ONT (1.38 Gb) fast4 + LorBin (6 CPU; {gen_5b_cum[-1]:.1f} m)")
    ax.plot(xA, gen_f4_cum, "--v", color=C_PURPLE, lw=2.2, ms=5.0,
            label=f"GENICEII 17-sample ONT (1.38 Gb) fast4 (6 CPU; {gen_f4_cum[-1]:.1f} m)")
    ax.set_xticks(xA)
    ax.set_xticklabels(MAG_STAGES_C, fontsize=8.7)
    ax.set_ylabel("Cumulative stage time (min)", fontsize=10.5)
    ax.set_title("C. Multi-sample co-assemblies (Sea Ice & 1.38 Gb ONT)", loc="left", fontsize=11.8, weight="bold", pad=10)
    ax.set_ylim(0, max(prjeb_up_cum[-1], gen_5b_cum[-1]) * 1.32)
    ax.legend(loc="upper left", fontsize=8.2, frameon=True, facecolor="#ffffff", edgecolor=GRID)

    # Panel D
    ax = axes[1, 1]
    style_axes(ax, GRID, AXIS)
    xD = np.arange(len(CAMI_STEPS))
    presets = [
        "peeled3", "fast4_nomk", "fast4_mk", "fast5_both",
        "peeled4", "peeled5_nomk", "peeled5_mk", "peeled6_both",
    ]
    d_colors = [C_F4, C_UP, C_PURPLE, C_DEF]
    for idx, preset in enumerate(presets):
        col = d_colors[idx % 4]
        ls = "--" if idx >= 4 else "-"
        binette = cami_curves[preset + "_binette_rs"]
        magscot = cami_curves[preset + "_magscot_rs"]
        ax.plot(xD, binette, ls, color=col, lw=2.1, marker="o", ms=4.6,
                label=f"{preset:12s} {binette[-1]:5.1f} / {magscot[-1]:5.1f}")
        ax.plot(xD, magscot, ls, color=col, lw=1.2, marker=".", ms=3.0, alpha=0.8)
    ax.set_xticks(xD)
    ax.set_xticklabels(CAMI_STEPS, fontsize=8.8)
    ax.set_ylabel("Cumulative task time (seconds)", fontsize=10.5)
    ax.set_title("D. CAMI III gut (20 samples, 4 CPUs) — dashed = +VAMB", loc="left", fontsize=11.8, weight="bold", pad=10)
    ax.set_ylim(0, 560)
    ax.legend(
        loc="upper left",
        prop={"family": "monospace", "size": 8.4},
        title="Preset       Binette / MAGScoT (s)",
        title_fontsize=8.6,
        frameon=True,
        facecolor="#ffffff",
        edgecolor=GRID,
    )

    fig.text(
        0.5, 0.018,
        "Each curve sums measured stage durations in a common display order; parallel tasks overlap in wall time. Rust workflows exclude external CheckM2.\n"
        "Panels A and B show medians with shaded interquartile ranges across all 16 polar samples (4 concurrent 4-CPU runs for 410a575 in Panel A). Panel C includes both consensus passes for GENICEII + LorBin.",
        ha="center", va="bottom", fontsize=9.2, color=INK_SOFT, linespacing=1.45,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=180)
    plt.close(fig)
    print(f"Wrote {OUT_PNG} ({OUT_PNG.stat().st_size} bytes)")
    print(f"Panel A: up={up_med[-1]:.2f}m, def(410a575)={def_med[-1]:.2f}m, fast4(410a575)={f4_med[-1]:.2f}m")
    print(f"Panel C: PRJEB up={prjeb_up_cum[-1]:.2f}m, def(410a575)={prjeb_def_cum[-1]:.2f}m, fast4(410a575)={prjeb_f4_cum[-1]:.2f}m")


if __name__ == "__main__":
    main()
