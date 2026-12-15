#!/usr/bin/env python3
"""Generate Figure 5 (time-accumulation.png) and workflows_latest.json from latest (bae641e) workflow runs."""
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
NCLB = Path(os.environ.get("UPSTREAM_BENCH_DIR", "/data/dev/agentchat/nclb-v4"))
CRYO_RESULTS = Path(os.environ.get("CRYO_RESULTS_DIR", "/data/scratch/cryo-results"))
OUT_PNG = Path(os.environ.get("OUT_PNG", str(BACKUP_ROOT / "report/img/time-accumulation.png")))
OUT_JSON = Path(os.environ.get("OUT_JSON", str(BACKUP_ROOT / "report/data/workflows_latest.json")))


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


def map_rust_stages(st: dict[str, float], extra: dict[str, float] | None = None) -> list[float]:
    ex = extra or {}
    return [
        st.get("01_eukscreen", 0.0) + st.get("02a_filter_1kb", 0.0),
        st.get("02_orfcall", 0.0) + ex.get("09c_bakta_annot_rs", 0.0),
        st.get("03_hmmscan", 0.0) + st.get("03b_markers_json", 0.0),
        st.get("04a_metabat_rs", 0.0) + st.get("04b_semibin_rs", 0.0) + st.get("04c_comebin_rs", 0.0),
        st.get("04d_vamb_rs", 0.0) + st.get("04d_maxbin_rs", 0.0) + ex.get("04e_lorbin_rs", 0.0),
        (st.get("05_peel_metabat_rs", 0.0) + st.get("05_peel_semibin_rs", 0.0) +
         st.get("05_peel_comebin_rs", 0.0) + st.get("05_peel_vamb_rs", 0.0) + st.get("05_peel_maxbin_rs", 0.0) +
         st.get("06a_binette_rs", 0.0) + st.get("06b_magscot_rs", 0.0) + st.get("06c_extract_bins", 0.0)),
        (st.get("07a_checkm_rs", 0.0) + st.get("07b_rrna_sort_rs", 0.0) +
         st.get("08a_mge_scan_rs", 0.0) + st.get("08b_bgc_defense_rs", 0.0) + st.get("08c_vizprep_rs", 0.0) +
         ex.get("09a_checkm2_rs", 0.0) + ex.get("09b_gtdb_place_rs", 0.0) + ex.get("09d_skani_rs", 0.0) +
         ex.get("09e_amr_scan_rs", 0.0) + ex.get("09f_quast_rs", 0.0) + ex.get("09g_multiqc_rs", 0.0)),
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
    C_RED = "#e34948"     # --c8 red
    INK = "#14232c"
    INK_SOFT = "#3f5560"
    GRID = "#e6ecef"
    AXIS = "#8a9aa3"

    # --- Panel A: Polar 16 (Upstream Nextflow vs latest default, fast4 & full 24-tool expanded) ---
    d16 = json.loads((NCLB / "rust_bench_polar_16sample_complete.json").read_text())
    samples16 = list(d16["samples_all16"].keys())
    p16_new = json.loads((RES / "polar16_bae641e_stages.json").read_text())

    up_mag_cum, up_mag_wall, semibin_min = [], [], []
    rs_def_cum, rs_f4_cum, rs_exp_cum = [], [], []
    for s in samples16:
        tr = load_nf_trace_sums(CRYO_RESULTS / s / "mag/pipeline_info/trace.txt")
        semibin_min.append(tr["BIN_SEMIBIN2"] / 60.0)
        up_mag_cum.append(np.cumsum(map_upstream_mag(tr)) / 60.0)
        up_mag_wall.append(d16["samples_all16"][s]["upstream_danaseq"]["resources_32cpu"]["wall_sec"] / 60.0)
        drec = p16_new["default"][s]
        rs_def_cum.append(np.cumsum(map_rust_stages(drec["stage_wall_sec"])) / 60.0)
        rs_exp_cum.append(np.cumsum(map_rust_stages(drec["stage_wall_sec"], drec["expanded_wall_sec"])) / 60.0)
        rs_f4_cum.append(np.cumsum(map_rust_stages(p16_new["fast4"][s]["stage_wall_sec"])) / 60.0)

    up_mag_cum = np.array(up_mag_cum)
    rs_def_cum = np.array(rs_def_cum)
    rs_exp_cum = np.array(rs_exp_cum)
    rs_f4_cum = np.array(rs_f4_cum)

    # --- Panel B: Polar 16 illumina_assembly (Upstream 48 CPU vs Rust non-assembler 8 CPU + 3 assemblers) ---
    ASM_GROUPS = [
        ("QC /\nTrim", ["CLUMPIFY", "FILTER_BY_TILE", "BBDUK_TRIM", "BBDUK_FILTER", "REMOVE_HUMAN", "QUALITY_TRIM"]),
        ("ECC /\nMerge", ["ERROR_CORRECT_ECCO", "ERROR_CORRECT_ECC", "ERROR_CORRECT_TADPOLE", "MERGE_READS"]),
        ("Norm", ["NORMALIZE_READS"]),
        ("meta\nSPAdes", ["ASSEMBLE_METASPADES"]),
        ("MEGAHIT", ["ASSEMBLE_MEGAHIT"]),
        ("SPAdes", ["ASSEMBLE_SPADES"]),
        ("Dedupe", ["ASSEMBLE_TADPOLE", "DEDUPE_ASSEMBLIES"]),
        ("Map +\nDepths", ["MAP_READS_BBMAP", "CALCULATE_DEPTHS"]),
    ]
    asm_rs = json.loads((RES / "polar16_asm_bae641e_stages.json").read_text())
    asm_up_cum, asm_hyb_cum, asm_shares = [], [], []
    up_non_asm_min, rs_non_asm_min = [], []
    for s in samples16:
        tr = load_nf_trace_sums(CRYO_RESULTS / s / "asm/pipeline_info/trace.txt")
        up_vals = [sum(tr.get(p, 0.0) for p in procs) for _, procs in ASM_GROUPS]
        st = asm_rs["samples"][s]["stage_wall_sec"]
        hyb_vals = [
            st["01_fastqc_rs"] + st["02_bbduk_rs"],
            st["03_bbmerge_ecco_rs"],
            st["04_bbnorm_ecc_norm_rs"],
            up_vals[3],
            up_vals[4],
            up_vals[5],
            st["05_dedupe_rs"],
            st["06_strobe_sort_rs"] + st["07_covdepth_rs"] + st["08_quast_rs"],
        ]
        asm_shares.append(sum(up_vals[3:6]) / sum(up_vals))
        asm_up_cum.append(np.cumsum(up_vals) / 60.0)
        asm_hyb_cum.append(np.cumsum(hyb_vals) / 60.0)
        up_non_asm_min.append((sum(up_vals) - sum(up_vals[3:6])) / 60.0)
        rs_non_asm_min.append(sum(st.values()) / 60.0)
    asm_up_cum = np.array(asm_up_cum)
    asm_hyb_cum = np.array(asm_hyb_cum)

    # --- Panel C: Multi-sample co-assemblies (PRJEB101482 latest + GENICEII) ---
    dp = json.loads((NCLB / "rust_bench_prjeb101482_seaice9.json").read_text())
    prjeb_up_tr = load_nf_trace_sums(CRYO_RESULTS / "PRJEB101482_paired/mag/pipeline_info/trace.txt")
    prjeb_up_cum = np.cumsum(map_upstream_mag(prjeb_up_tr)) / 60.0
    prjeb_new = json.loads((RES / "prjeb101482_bae641e_stages.json").read_text())
    prjeb_def_cum = np.cumsum(map_rust_stages(prjeb_new["default"]["stage_wall_sec"])) / 60.0
    prjeb_exp_cum = np.cumsum(map_rust_stages(prjeb_new["default"]["stage_wall_sec"], prjeb_new["default"]["expanded_wall_sec"])) / 60.0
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

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.0), facecolor="#ffffff")
    fig.subplots_adjust(left=0.062, right=0.98, top=0.885, bottom=0.095, hspace=0.38, wspace=0.19)

    fig.text(0.5, 0.964, "Cumulative task time by pipeline stage", ha="center", fontsize=17.5, weight="bold")
    fig.text(
        0.5, 0.935,
        "Polar 16 metagenomes and PRJEB101482 co-assembly measured on latest danaseq-rust (33 Rust tools exercised)",
        ha="center", fontsize=11.3, color=INK_SOFT,
    )

    # --- Panel A ---
    ax = axes[0, 0]
    style_axes(ax, GRID, AXIS)
    xA = np.arange(len(MAG_STAGES))
    up_med, up_q25, up_q75 = np.median(up_mag_cum, 0), np.percentile(up_mag_cum, 25, 0), np.percentile(up_mag_cum, 75, 0)
    exp_med, exp_q25, exp_q75 = np.median(rs_exp_cum, 0), np.percentile(rs_exp_cum, 25, 0), np.percentile(rs_exp_cum, 75, 0)
    def_med, def_q25, def_q75 = np.median(rs_def_cum, 0), np.percentile(rs_def_cum, 25, 0), np.percentile(rs_def_cum, 75, 0)
    f4_med, f4_q25, f4_q75 = np.median(rs_f4_cum, 0), np.percentile(rs_f4_cum, 25, 0), np.percentile(rs_f4_cum, 75, 0)

    ax.fill_between(xA, up_q25, up_q75, color=C_UP, alpha=0.15)
    ax.plot(xA, up_med, "-o", color=C_UP, lw=2.4, ms=5.3,
            label=f"Upstream danaSeq mag (32 CPU, n=16; med {up_med[-1]:.1f} m, wall {np.median(up_mag_wall):.1f} m)")
    ax.fill_between(xA, exp_q25, exp_q75, color=C_PURPLE, alpha=0.16)
    ax.plot(xA, exp_med, "-D", color=C_PURPLE, lw=2.2, ms=4.8,
            label=f"Rust full 24-tool (+CheckM2/GTDB/Bakta/AMR; 4 CPU, med {exp_med[-1]:.1f} m)")
    ax.fill_between(xA, def_q25, def_q75, color=C_DEF, alpha=0.17)
    ax.plot(xA, def_med, "-s", color=C_DEF, lw=2.2, ms=4.8,
            label=f"Rust core default w/ VAMB (17 tools, 4 CPU; med {def_med[-1]:.1f} m)")
    ax.fill_between(xA, f4_q25, f4_q75, color=C_F4, alpha=0.15)
    ax.plot(xA, f4_med, "-^", color=C_F4, lw=2.2, ms=5.0,
            label=f"Rust core fast4 no-VAMB (17 tools, 4 CPU; med {f4_med[-1]:.1f} m)")

    ax.annotate(
        f"SemiBin2 alone\n{np.median(semibin_min):.1f} min median",
        xy=(3, up_med[3]), xytext=(0.95, up_med[3] * 0.78),
        arrowprops=dict(arrowstyle="->", color=C_UP, lw=1.3),
        fontsize=9.2, weight="bold", color=C_UP,
    )
    ax.set_xticks(xA)
    ax.set_xticklabels(MAG_STAGES, fontsize=8.8)
    ax.set_ylabel("Cumulative stage time (min, median & IQR)", fontsize=10.5)
    ax.set_title("A. Polar 16 metagenomes — MAG binning & annotation", loc="left", fontsize=11.6, weight="bold", pad=10)
    ax.set_ylim(0, up_q75[-1] * 1.42)
    ax.legend(loc="upper left", fontsize=8.1, frameon=True, facecolor="#ffffff", edgecolor=GRID)

    insetA = ax.inset_axes([0.55, 0.18, 0.42, 0.34])
    insetA.set_facecolor("#ffffff")
    insetA.grid(color=GRID, linewidth=0.7)
    insetA.set_axisbelow(True)
    for sp in insetA.spines.values():
        sp.set_color(AXIS)
    insetA.fill_between(xA, exp_q25, exp_q75, color=C_PURPLE, alpha=0.15)
    insetA.plot(xA, exp_med, "-D", color=C_PURPLE, lw=1.7, ms=3.4)
    insetA.fill_between(xA, def_q25, def_q75, color=C_DEF, alpha=0.16)
    insetA.plot(xA, def_med, "-s", color=C_DEF, lw=1.7, ms=3.4)
    insetA.fill_between(xA, f4_q25, f4_q75, color=C_F4, alpha=0.14)
    insetA.plot(xA, f4_med, "-^", color=C_F4, lw=1.7, ms=3.6)
    insetA.set_xlim(-0.2, 6.2)
    insetA.set_ylim(0, max(8.5, exp_q75[-1] * 1.15))
    insetA.set_xticks([0, 2, 4, 6])
    insetA.set_xticklabels(["Pre", "Markers", "Binner 4", "QC+Full"], fontsize=7.6)
    insetA.tick_params(axis="y", labelsize=7.8)
    insetA.set_ylabel("min", fontsize=8.0, labelpad=2)
    insetA.set_title("Rust zoom (4 CPU, n=16)", fontsize=8.3, color=INK_SOFT, pad=3)

    # --- Panel B ---
    ax = axes[0, 1]
    style_axes(ax, GRID, AXIS)
    xB = np.arange(len(ASM_GROUPS))
    upB_med, upB_q25, upB_q75 = np.median(asm_up_cum, 0), np.percentile(asm_up_cum, 25, 0), np.percentile(asm_up_cum, 75, 0)
    hyB_med, hyB_q25, hyB_q75 = np.median(asm_hyb_cum, 0), np.percentile(asm_hyb_cum, 25, 0), np.percentile(asm_hyb_cum, 75, 0)

    ax.axvspan(2.55, 5.45, color=C_AMBER, alpha=0.13, zorder=0, label="Three upstream assemblers (retained)")
    ax.fill_between(xB, upB_q25, upB_q75, color=C_UP, alpha=0.16, zorder=2)
    ax.plot(xB, upB_med, "-o", color=C_UP, lw=2.4, ms=5.3, zorder=3,
            label=f"Upstream illumina_assembly (48 CPU; non-asm {np.median(up_non_asm_min):.1f} m)")
    ax.fill_between(xB, hyB_q25, hyB_q75, color=C_DEF, alpha=0.15, zorder=2)
    ax.plot(xB, hyB_med, "--s", color=C_DEF, lw=2.1, ms=4.8, zorder=4,
            label=f"Rust 9-tool prep/map (8 CPU, {np.median(rs_non_asm_min):.1f} m) + 3 assemblers")

    asm_frac = 100.0 * np.median(asm_shares)
    ax.text(4.0, upB_q75[-1] * 1.07, f"Three assemblers\n({asm_frac:.0f}% median share)",
            ha="center", va="center", fontsize=8.8, weight="bold", color="#a26f00")
    ax.set_xticks(xB)
    ax.set_xticklabels([g[0] for g in ASM_GROUPS], fontsize=8.4)
    ax.set_ylabel("Cumulative stage time (min, median & IQR)", fontsize=10.5)
    ax.set_title("B. Polar 16 illumina_assembly — prep, dedupe & mapping", loc="left", fontsize=11.6, weight="bold", pad=10)
    ax.set_ylim(0, max(upB_q75[-1], hyB_q75[-1]) * 1.36)
    ax.legend(loc="upper left", fontsize=8.1, frameon=True, facecolor="#ffffff", edgecolor=GRID)

    # Inset: Non-assembler compute budget (CPU-hours = stage_time * allocated CPUs)
    up_core_h = np.median(up_non_asm_min) * 48.0 / 60.0
    rs_core_h = np.median(rs_non_asm_min) * 8.0 / 60.0
    insetB = ax.inset_axes([0.62, 0.12, 0.35, 0.26])
    insetB.set_facecolor("#ffffff")
    insetB.grid(axis="x", color=GRID, linewidth=0.7)
    insetB.set_axisbelow(True)
    for sp in insetB.spines.values():
        sp.set_color(AXIS)
    insetB.barh([1, 0], [up_core_h, rs_core_h], color=[C_UP, C_DEF], height=0.52)
    insetB.set_yticks([1, 0])
    insetB.set_yticklabels(["Up 48c", "Rs 8c"], fontsize=7.6)
    insetB.set_xlabel("Median non-asm CPU-hours", fontsize=7.6)
    insetB.set_xlim(0, up_core_h * 1.38)
    insetB.tick_params(axis="x", labelsize=7.5)
    insetB.text(up_core_h + 0.18, 1, f"{up_core_h:.1f} h", va="center", fontsize=7.9, weight="bold", color=INK)
    insetB.text(rs_core_h + 0.18, 0, f"{rs_core_h:.1f} h ({up_core_h/rs_core_h:.1f}× less)", va="center", fontsize=7.9, weight="bold", color=C_DEF)
    insetB.set_title("Non-assembler compute (n=16)", fontsize=8.0, color=INK_SOFT, pad=3)

    # --- Panel C ---
    ax = axes[1, 0]
    style_axes(ax, GRID, AXIS)
    MAG_STAGES_C = list(MAG_STAGES)
    MAG_STAGES_C[4] = "Binner 4–5\n(VAMB/Max/Lor)"
    ax.plot(xA, prjeb_up_cum, "-o", color=C_UP, lw=2.4, ms=5.3,
            label=f"PRJEB101482 432 Mb Upstream (32 CPU; sum {prjeb_up_cum[-1]:.1f} m, wall {dp['resources']['upstream_danaseq_mag_analysis']['wall_min']:.1f} m)")
    ax.plot(xA, prjeb_exp_cum, "-D", color=C_PURPLE, lw=2.2, ms=4.8,
            label=f"PRJEB101482 Rust full 25-tool (+LorBin/CheckM2/GTDB/Bakta; 6 CPU, {prjeb_exp_cum[-1]:.1f} m)")
    ax.plot(xA, prjeb_def_cum, "-s", color=C_DEF, lw=2.1, ms=4.6,
            label=f"PRJEB101482 Rust core default (6 CPU; {prjeb_def_cum[-1]:.1f} m) / fast4 ({prjeb_f4_cum[-1]:.1f} m)")
    ax.plot(xA, prjeb_f4_cum, "-^", color=C_F4, lw=1.7, ms=4.2, alpha=0.85)
    ax.plot(xA, gen_5b_cum, "--D", color=C_PINK, lw=2.0, ms=4.5,
            label=f"GENICEII 1.38 Gb ONT fast4 + LorBin (6 CPU; {gen_5b_cum[-1]:.1f} m)")
    ax.plot(xA, gen_f4_cum, "--v", color=C_RED, lw=1.9, ms=4.5, alpha=0.85,
            label=f"GENICEII 1.38 Gb ONT fast4 (6 CPU; {gen_f4_cum[-1]:.1f} m)")
    ax.set_xticks(xA)
    ax.set_xticklabels(MAG_STAGES_C, fontsize=8.7)
    ax.set_ylabel("Cumulative stage time (min)", fontsize=10.5)
    ax.set_title("C. Multi-sample co-assemblies (Sea Ice & 1.38 Gb ONT)", loc="left", fontsize=11.6, weight="bold", pad=10)
    ax.set_ylim(0, max(prjeb_up_cum[-1], gen_5b_cum[-1]) * 1.44)
    ax.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="#ffffff", edgecolor=GRID)

    # --- Panel D ---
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
    ax.set_title("D. CAMI III gut (20 samples, 4 CPUs) — dashed = +VAMB", loc="left", fontsize=11.6, weight="bold", pad=10)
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
        0.5, 0.016,
        "Each curve sums measured stage durations in a common display order; parallel tasks overlap in wall time.\n"
        "Panels A and B show medians and interquartile ranges across all 16 polar samples (4 concurrent runs on a 32-core host). Full Rust suites include checkm2-rs, gtdb-place-rs, bakta-annot-rs, amr-scan-rs, quast-rs, skani and multiqc-rs.",
        ha="center", va="bottom", fontsize=9.1, color=INK_SOFT, linespacing=1.45,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=180)
    plt.close(fig)

    # Also write compact derived workflow summary table JSON for the sortable report table
    p16_hq = sum(v["expanded_meta"].get("checkm2_hq", 0) for v in p16_new["default"].values())
    p16_mq = sum(v["expanded_meta"].get("checkm2_mq_plus", 0) for v in p16_new["default"].values())
    p16_peak_rss = max(v["peak_rss_mb"] for v in p16_new["default"].values())
    wf_rows = [
        {
            "workflow": "Polar 16 MAG binning (upstream danaSeq)",
            "dataset": "16 polar metagenomes",
            "cpus": 32,
            "tools": "Bakta, MetaBAT2, SemiBin2, DAS Tool, Binette, CheckM2",
            "stage_min": round(float(up_med[-1]), 1),
            "core_hours": round(float(up_med[-1]) * 32.0 / 60.0, 2),
            "mags": "—",
        },
        {
            "workflow": "Polar 16 MAG core fast4 (danaseq-rust)",
            "dataset": "16 polar metagenomes",
            "cpus": 4,
            "tools": "17 Rust tools (4 binners no VAMB, peel, consensus, QC/MGE)",
            "stage_min": round(float(f4_med[-1]), 1),
            "core_hours": round(float(f4_med[-1]) * 4.0 / 60.0, 2),
            "mags": "—",
        },
        {
            "workflow": "Polar 16 MAG core default (danaseq-rust)",
            "dataset": "16 polar metagenomes",
            "cpus": 4,
            "tools": "17 Rust tools (4 binners w/ VAMB, peel, consensus, QC/MGE)",
            "stage_min": round(float(def_med[-1]), 1),
            "core_hours": round(float(def_med[-1]) * 4.0 / 60.0, 2),
            "mags": f"{p16_mq} MQ+ / {p16_hq} HQ",
        },
        {
            "workflow": "Polar 16 MAG full 24-tool (danaseq-rust)",
            "dataset": "16 polar metagenomes",
            "cpus": 4,
            "tools": "Core + CheckM2, GTDB-Tk r232, Bakta, AMR, QUAST, skani, MultiQC",
            "stage_min": round(float(exp_med[-1]), 1),
            "core_hours": round(float(exp_med[-1]) * 4.0 / 60.0, 2),
            "mags": f"{p16_mq} MQ+ / {p16_hq} HQ",
        },
        {
            "workflow": "Polar 16 assembly prep/map (upstream)",
            "dataset": "16 polar metagenomes (non-assembler stages)",
            "cpus": 48,
            "tools": "Clumpify, BBDuk, BBMap, BBNorm, Tadpole, Dedupe, depths",
            "stage_min": round(float(np.median(up_non_asm_min)), 1),
            "core_hours": round(float(up_core_h), 2),
            "mags": "—",
        },
        {
            "workflow": "Polar 16 assembly prep/map (danaseq-rust)",
            "dataset": "16 polar metagenomes (non-assembler stages)",
            "cpus": 8,
            "tools": "fastqc, bbduk, bbmerge, bbnorm ecc, dedupe, strobe, samtools, covdepth, quast",
            "stage_min": round(float(np.median(rs_non_asm_min)), 1),
            "core_hours": round(float(rs_core_h), 2),
            "mags": "—",
        },
        {
            "workflow": "PRJEB101482 MAG binning (upstream danaSeq)",
            "dataset": "9-sample sea-ice co-assembly (432 Mb)",
            "cpus": 32,
            "tools": "Bakta, MetaBAT2, SemiBin2, DAS Tool, Binette, CheckM2",
            "stage_min": round(float(prjeb_up_cum[-1]), 1),
            "core_hours": round(float(prjeb_up_cum[-1]) * 32.0 / 60.0, 2),
            "mags": "—",
        },
        {
            "workflow": "PRJEB101482 MAG core default (danaseq-rust)",
            "dataset": "9-sample sea-ice co-assembly (432 Mb)",
            "cpus": 6,
            "tools": "17 Rust tools (4 binners w/ VAMB, peel, consensus, QC/MGE)",
            "stage_min": round(float(prjeb_def_cum[-1]), 1),
            "core_hours": round(float(prjeb_def_cum[-1]) * 6.0 / 60.0, 2),
            "mags": f"{prjeb_new['default']['expanded_meta']['checkm2_mq_plus']} MQ+ / {prjeb_new['default']['expanded_meta']['checkm2_hq']} HQ",
        },
        {
            "workflow": "PRJEB101482 MAG full 25-tool (danaseq-rust)",
            "dataset": "9-sample sea-ice co-assembly (432 Mb)",
            "cpus": 6,
            "tools": "Core + LorBin, CheckM2, GTDB-Tk r232, Bakta, AMR, QUAST, skani, MultiQC",
            "stage_min": round(float(prjeb_exp_cum[-1]), 1),
            "core_hours": round(float(prjeb_exp_cum[-1]) * 6.0 / 60.0, 2),
            "mags": f"{prjeb_new['default']['expanded_meta']['checkm2_mq_plus']} MQ+ / {prjeb_new['default']['expanded_meta']['checkm2_hq']} HQ",
        },
    ]
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps({"commit": "bae641e", "polar16_peak_rss_mb": round(p16_peak_rss, 1), "rows": wf_rows}, indent=2) + "\n")

    print(f"Wrote {OUT_PNG} ({OUT_PNG.stat().st_size} bytes) and {OUT_JSON}")
    print(f"Panel A: up={up_med[-1]:.2f}m, full24={exp_med[-1]:.2f}m, def={def_med[-1]:.2f}m, fast4={f4_med[-1]:.2f}m")
    print(f"Panel B: up_non_asm={np.median(up_non_asm_min):.2f}m ({up_core_h:.2f} core-h), rs_non_asm={np.median(rs_non_asm_min):.2f}m ({rs_core_h:.2f} core-h)")
    print(f"Panel C: PRJEB up={prjeb_up_cum[-1]:.2f}m, full25={prjeb_exp_cum[-1]:.2f}m, def={prjeb_def_cum[-1]:.2f}m, fast4={prjeb_f4_cum[-1]:.2f}m")


if __name__ == "__main__":
    main()
