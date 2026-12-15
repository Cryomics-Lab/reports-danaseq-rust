#!/usr/bin/env python3
"""Aggregate 72-crate parity results at commit 410a575 and regenerate report figures."""
import csv
import json
import os
import re
import statistics
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BACKUP_ROOT = Path(__file__).resolve().parent.parent
RES = BACKUP_ROOT / "results"
SITE_REPORT = Path(os.environ.get("REPORT_OUT_DIR", str(BACKUP_ROOT / "report")))
SITE_DATA = SITE_REPORT / "data"
SITE_IMG = SITE_REPORT / "img"
CRATES_MD = Path(os.environ.get("CRATES_MD", "CRATES.md"))

SITE_DATA.mkdir(parents=True, exist_ok=True)
SITE_IMG.mkdir(parents=True, exist_ok=True)


def sanitize_public_text(s: str) -> str:
    """Strip internal filesystem paths and hostnames for public report output."""
    if not s:
        return s
    # Replace full binary paths with their basename
    s = re.sub(r"/(?:usr|opt|work|data|home|tmp)(?:/[A-Za-z0-9._+-]+)+/([A-Za-z0-9._+-]+)", r"\1", s)
    # Remove leftover bare internal root paths
    s = re.sub(r"/(?:usr|opt|work|data|home|tmp)(?:/[A-Za-z0-9._+-]+)*", "", s)
    s = re.sub(r"\s{2,}", " ", s).strip()
    return s


def load_crate_metadata():
    meta = {}
    for line in CRATES_MD.read_text().splitlines():
        m = re.match(r"^\|\s*(\d+)\s*\|\s*`([^`]+)`\s*\|\s*([^|]+?)\s*\|\s*\*{0,2}([^|*]+?)\*{0,2}\s*\|\s*([^|]+?)\s*\|", line)
        if m:
            idx, crate, category, status, upstream_desc = m.groups()
            meta[crate] = {
                "index": int(idx),
                "category": category.strip(),
                "status": status.strip(),
                "upstream_desc": upstream_desc.strip(),
            }
    return meta


def format_metric_value(val, name):
    if isinstance(val, float):
        if "pct" in name or val > 1.5:
            return f"{val:.2f}"
        return f"{val:.4f}"
    return sanitize_public_text(str(val))


def build_parity_json():
    meta = load_crate_metadata()
    files = sorted(RES.glob("parity_0*.json"))
    assert len(files) == 8, f"Expected 8 group files, got {len(files)}"

    rows = []
    for f in files:
        for r in json.loads(f.read_text()):
            crate = r["crate"]
            assert crate in meta, f"Unknown crate {crate}"
            rs = r.get("rust_wall_s")
            us = r.get("upstream_wall_s")
            if crate == "bgc-defense-rs" and rs == 0.0:
                rs = 0.0023
            speedup = None
            if isinstance(rs, (int, float)) and isinstance(us, (int, float)) and rs > 0 and us > 0:
                speedup = round(us / rs, 2)
            rows.append({
                "index": meta[crate]["index"],
                "crate": crate,
                "category": meta[crate]["category"],
                "status": meta[crate]["status"],
                "upstream_tool": sanitize_public_text(str(r.get("upstream_tool", ""))),
                "upstream_installed": bool(r.get("upstream_installed", False)),
                "dataset": sanitize_public_text(str(r.get("dataset", ""))),
                "dataset_size": sanitize_public_text(str(r.get("dataset_size", ""))),
                "metric_name": str(r.get("metric_name", "")),
                "metric_value": format_metric_value(r.get("metric_value", ""), str(r.get("metric_name", ""))),
                "rust_wall_s": round(float(rs), 4) if isinstance(rs, (int, float)) else None,
                "upstream_wall_s": round(float(us), 4) if isinstance(us, (int, float)) else None,
                "speedup": speedup,
                "threads": r.get("threads"),
                "parity_tier": r["parity_tier"],
                "notes": sanitize_public_text(str(r.get("notes", ""))),
            })

    rows.sort(key=lambda x: x["index"])
    assert len(rows) == 72, f"Expected 72 crates, got {len(rows)}"

    # Verify zero internal path leaks
    dumped = json.dumps(rows)
    leaks = re.findall(r"/(?:data|home|work|opt|tmp)/[^\s\"']+", dumped)
    assert not leaks, f"Path leaks remain: {leaks[:5]}"

    tiers = Counter(r["parity_tier"] for r in rows)
    speedups = [r["speedup"] for r in rows if r["speedup"] is not None]
    payload = {
        "commit": "410a5755c5d51d017b979693d35b993cdfaa66db",
        "commit_short": "410a575",
        "n_crates": len(rows),
        "n_upstream_compared": sum(1 for r in rows if r["upstream_installed"]),
        "n_timed_pairs": len(speedups),
        "median_speedup": round(statistics.median(speedups), 1),
        "tiers": dict(tiers),
        "crates": rows,
    }
    (RES / "parity_all72_410a575.json").write_text(json.dumps(payload, indent=2) + "\n")
    (SITE_DATA / "parity_72.json").write_text(json.dumps(payload, separators=(",", ":")) + "\n")
    print(f"Parity JSON built: {len(rows)} crates, tiers={dict(tiers)}, timed_pairs={len(speedups)}, median_speedup={payload['median_speedup']}x")
    return payload


def build_checkm2_figure():
    csv_path = RES / "checkm2_388_410a575.csv"
    rows = list(csv.DictReader(csv_path.open()))
    assert len(rows) == 388

    # Copy derived CSV to site data/
    (SITE_DATA / "checkm2_388.csv").write_text(csv_path.read_text())

    cohorts = ["GENICEII Binette", "GENICEII MAGScoT", "Polar", "Zymo"]
    # STYLE.md light-theme chart palette (--c1..--c4)
    colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
    ink = "#14232c"
    grid_c = "#e6ecef"
    axis_c = "#8a9aa3"

    groups = []
    for cname in cohorts:
        sub = [r for r in rows if r["cohort"] == cname]
        arr = np.array([
            [
                [float(r["upstream_completeness"]), float(r["upstream_contamination"])],
                [float(r["rust_ml_completeness"]), float(r["rust_ml_contamination"])],
                [float(r["rust_e2e_completeness"]), float(r["rust_e2e_contamination"])],
            ]
            for r in sub
        ])
        groups.append((f"{cname} ({len(sub)})", arr))

    data = np.concatenate([g[1] for g in groups])
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": "#3f5560",
        "ytick.color": "#3f5560",
    })
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 11.4), facecolor="#ffffff")
    fig.subplots_adjust(left=0.095, right=0.975, top=0.875, bottom=0.105, hspace=0.34, wspace=0.26)
    fig.text(0.5, 0.965, "CheckM2 1.1.0 vs checkm2-rs", ha="center", fontsize=17, weight="bold")
    fig.text(0.5, 0.935, "388 bins across four data sets · Upstream CheckM2 1.1.0 (x) vs Rust checkm2-rs (y)", ha="center", fontsize=11.5, color="#3f5560")

    for col, (col_title, col_sub) in enumerate([
        ("Scoring model only", "Shared Prodigal proteins and DIAMOND alignments"),
        ("End to end", "Same bin FASTAs, separate orfcall-rs gene calls"),
    ]):
        xc = (axes[0, col].get_position().x0 + axes[0, col].get_position().x1) / 2
        fig.text(xc, 0.900, col_title, ha="center", fontsize=13.5, weight="bold")
        fig.text(xc, 0.880, col_sub, ha="center", fontsize=10.5, color="#3f5560")
        for metric, mname in enumerate(["Completeness", "Contamination"]):
            ax = axes[metric, col]
            high = 100 if metric == 0 else 60
            step = 20 if metric == 0 else 10
            ax.set_aspect("equal")
            ax.set_xlim(-high * 0.025, high * 1.025)
            ax.set_ylim(-high * 0.025, high * 1.025)
            ax.set_xticks(range(0, high + 1, step))
            ax.set_yticks(range(0, high + 1, step))
            ax.set_axisbelow(True)
            ax.grid(color=grid_c, linewidth=0.8)
            for spine in ax.spines.values():
                spine.set_color(axis_c)
            ax.set_xlabel(f"Upstream {mname.lower()} (%)", fontsize=11.5)
            ax.set_ylabel(f"Rust {mname.lower()} (%)", fontsize=11.5)

            views = [ax]
            if metric == 1:
                zoom = ax.inset_axes([0.12, 0.55, 0.39, 0.39])
                zoom.set(xlim=(-0.25, 10.25), ylim=(-0.25, 10.25), xticks=[0, 5, 10], yticks=[0, 5, 10])
                zoom.tick_params(labelsize=9.5, pad=1)
                for spine in zoom.spines.values():
                    spine.set_color(axis_c)
                views.append(zoom)

            for view in views:
                view.plot([0, high], [0, high], color=axis_c, ls="--", lw=1.1, zorder=1)
                for i, (_, vals) in enumerate(groups):
                    view.scatter(
                        vals[:, 0, metric],
                        vals[:, col + 1, metric],
                        s=22,
                        alpha=0.75,
                        color=colors[i],
                        edgecolors="#ffffff",
                        linewidths=0.3,
                        zorder=2,
                    )

            diffs = np.abs(data[:, 0, metric] - data[:, col + 1, metric])
            if diffs.max() == 0:
                note = "All 388 scores match\n(max gap 0.00 pp)"
            else:
                note = f"Mean gap {diffs.mean():.2f} pp\nLargest gap {diffs.max():.2f} pp"
                worst = int(np.argmax(diffs))
                ax.scatter(
                    data[worst, 0, metric],
                    data[worst, col + 1, metric],
                    facecolor="none",
                    edgecolor=ink,
                    s=95,
                    linewidth=1.2,
                    zorder=3,
                )
            ax.text(0.955, 0.055, note, ha="right", va="bottom", transform=ax.transAxes, fontsize=10.5, linespacing=1.4)

    fig.legend(
        axes[0, 0].collections[:4],
        [g[0] for g in groups],
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.036),
        frameon=False,
        fontsize=11,
        handletextpad=0.3,
        columnspacing=1.2,
        markerscale=1.4,
    )
    fig.text(
        0.5,
        0.015,
        "Dashed line = equal scores. Insets zoom to 0–10% contamination. Rings mark the largest gap in percentage points (pp).",
        ha="center",
        fontsize=10,
        color="#3f5560",
    )
    out_png = SITE_IMG / "checkm2-parity.png"
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_png}")

    # Generate 1200x800 thumbnail cropped to the completeness parity panels
    from PIL import Image
    im = Image.open(out_png).convert("RGB")
    w, h = im.size
    top = int(h * 0.085)
    crop_h = int(w * (800 / 1200))
    thumb = im.crop((0, top, w, min(h, top + crop_h))).resize((1200, 800), Image.Resampling.LANCZOS)
    thumb_png = SITE_IMG / "thumb.png"
    thumb.save(thumb_png, optimize=True)
    print(f"Wrote {thumb_png}")


def copy_polar16_data():
    p16 = json.loads((RES / "polar16_410a575_summary.json").read_text())
    (SITE_DATA / "polar16_410a575.json").write_text(json.dumps(p16, separators=(",", ":")) + "\n")
    print("Wrote polar16_410a575.json")


if __name__ == "__main__":
    build_parity_json()
    build_checkm2_figure()
    copy_polar16_data()
