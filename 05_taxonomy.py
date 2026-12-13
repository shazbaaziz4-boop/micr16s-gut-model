"""Step 5: taxonomic composition (SINTAX vs SILVA 138.2) and which genera expand / decline in culture.

Usage:
  python 05_taxonomy.py <dataset_dir> <sintax.tsv> "<dataset label>"
    dataset_dir must contain zotu_table.tsv and zotus.fa (same files as step 4).
    sintax.tsv = vsearch --sintax --tabbedout output (4th column = ranks above the confidence cutoff).
"""
import importlib
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ds = importlib.import_module("04_diversity_stats")      # shared metadata, style, off-target filter
META, TIMES, SERIES, short = ds.META, ds.TIMES, ds.SERIES, ds.short
INK, INK2, MUTED, GRID, AXIS = ds.INK, ds.INK2, ds.MUTED, ds.GRID, ds.AXIS

CUTOFF_NOTE = "SINTAX, SILVA 138.2, confidence ≥ 0.8"
RANKS = [("d", "domain"), ("p", "phylum"), ("c", "class"), ("o", "order"), ("f", "family"), ("g", "genus")]
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]  # fixed order
OTHER = "#dcdbd5"
BLUES = ["#f4f8fd", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
PSEUDO = 0.01           # % pseudocount for fold changes (= detection floor of ~0.01 %)


def parse_sintax(path):
    """Read vsearch SINTAX output. Column 4 holds only the ranks whose bootstrap confidence passed the
    cutoff (0.8), e.g. 'd:Bacteria,p:Bacillota,...,f:Lachnospiraceae' when the genus was uncertain."""
    rows = {}
    for line in open(path):
        parts = line.rstrip("\n").split("\t")
        z = parts[0].split(";")[0]
        assigned = dict(x.split(":", 1) for x in parts[3].split(",") if ":" in x) if len(parts) > 3 else {}
        rows[z] = {name: assigned.get(code, "") for code, name in RANKS}
        rows[z]["sintax_full"] = parts[1] if len(parts) > 1 else ""
    return pd.DataFrame.from_dict(rows, orient="index")


def pretty(name):
    return name.replace("_", " ").strip()


def label_for(r):
    """Name used in plots: the genus if assigned, otherwise the lowest confidently assigned rank."""
    if r.genus:
        return pretty(r.genus)
    for rank in ["family", "order", "class", "phylum"]:
        if r[rank]:
            return f"{pretty(r[rank])} (unclassified)"
    return "Unassigned"


def main(ddir, sintax, label):
    tab, removed = ds.load(f"{ddir}/zotu_table.tsv", f"{ddir}/zotus.fa")
    order = [s for ser in SERIES for t in TIMES for s in META.index
             if META.loc[s, "series"] == ser and META.loc[s, "time"] == t]
    tab = tab[order]
    tax = parse_sintax(sintax).reindex(tab.index).fillna("")
    tax["label"] = tax.apply(label_for, axis=1)
    tax.to_csv(f"{ddir}/taxonomy_zotus.tsv", sep="\t")

    ra = tab / tab.sum() * 100                                  # % of retained reads per sample
    genus = ra.groupby(tax["label"]).sum()                      # sum zOTUs that share the same genus label
    phylum = ra.groupby(tax["phylum"].replace("", "Unassigned").map(pretty)).sum()
    genus.sort_values(by=list(genus.columns), ascending=False).to_csv(
        f"{ddir}/genus_relative_abundance_percent.tsv", sep="\t", float_format="%.4f")
    phylum.loc[phylum.mean(axis=1).sort_values(ascending=False).index].to_csv(
        f"{ddir}/phylum_relative_abundance_percent.tsv", sep="\t", float_format="%.3f")

    # ---- change vs native, per series (log2 fold change with a 0.01 % pseudocount)
    # log2 FC = 1 means doubled, -1 halved. The pseudocount avoids division by zero for genera that are
    # absent in one sample. n_up / n_down count in how many of the 3 series the change exceeds 2-fold.
    ch = pd.DataFrame(index=genus.index)
    for ser in SERIES:
        s0, s24, s48 = (s for t in TIMES for s in order if META.loc[s, "series"] == ser and META.loc[s, "time"] == t)
        ch[f"lfc24_{ser}"] = np.log2((genus[s24] + PSEUDO) / (genus[s0] + PSEUDO))
        ch[f"lfc48_{ser}"] = np.log2((genus[s48] + PSEUDO) / (genus[s0] + PSEUDO))
    for h in ("24", "48"):
        cols = [f"lfc{h}_{s}" for s in SERIES]
        ch[f"mean_lfc{h}"] = ch[cols].mean(axis=1)
        ch[f"n_up{h}"] = (ch[cols] > 1).sum(axis=1)             # > 2-fold up
        ch[f"n_down{h}"] = (ch[cols] < -1).sum(axis=1)          # > 2-fold down
    ch["mean_ra_native"] = genus[[s for s in order if META.loc[s, "time"] == TIMES[0]]].mean(axis=1)
    ch["mean_ra_48h"] = genus[[s for s in order if META.loc[s, "time"] == TIMES[2]]].mean(axis=1)
    ch["mean_ra_all"] = genus.mean(axis=1)
    ch.sort_values("mean_lfc48", ascending=False).to_csv(f"{ddir}/genus_change_vs_native.tsv", sep="\t",
                                                          float_format="%.3f")

    # ---- text summary
    cls = {r: (tax[r] != "").groupby(tax.index).first() for r in ["phylum", "family", "genus"]}
    reads = tab.sum(axis=1)
    lines = [f"Dataset: {label}", f"Removed {removed[0]} off-target zOTUs ({100 * removed[1]:.2f}% of reads)",
             f"Classification ({CUTOFF_NOTE}), share of retained reads:"]
    for r in ["phylum", "family", "genus"]:
        lines.append(f"  {r:7s}: {100 * reads[cls[r]].sum() / reads.sum():.1f}%")
    lines.append("\nPhylum composition (% of reads):")
    lines.append(phylum.loc[phylum.mean(axis=1).sort_values(ascending=False).index[:8]]
                 .rename(columns=short).round(1).to_string())
    common = ch[(ch.mean_ra_all >= 0.5)]
    up = common[(common.n_up48 == 3)].sort_values("mean_lfc48", ascending=False)
    dn = common[(common.n_down48 == 3)].sort_values("mean_lfc48")
    fold_str = lambda l: f"x{2 ** l:.1f}" if l >= 0 else f"/{2 ** -l:.1f}"
    fmt = lambda d: "\n".join(f"  {g}: mean {fold_str(r.mean_lfc48)} (native {r.mean_ra_native:.2f}% -> 48 h "
                              f"{r.mean_ra_48h:.2f}%)" for g, r in d.iterrows()) or "  none"
    lines += ["\nGenera (mean >= 0.5 %) >2-fold UP at 48 h in all 3 series:", fmt(up),
              "Genera (mean >= 0.5 %) >2-fold DOWN at 48 h in all 3 series:", fmt(dn)]
    with open(f"{ddir}/taxonomy_summary.txt", "w") as h:
        h.write("\n".join(lines) + "\n")
    with open(f"{ddir}/taxonomy_key_stats.json", "w") as h:   # used by 06_make_report.py
        json.dump({f"classified_{r}_pct": 100 * float(reads[cls[r]].sum() / reads.sum())
                   for r in ["phylum", "family", "genus"]} | {"up_all3": list(up.index), "down_all3": list(dn.index)},
                  h, indent=1)
    print("\n".join(lines))

    # ================================================================ figures
    xpos, x, ticks = {}, 0.0, []
    for si, ser in enumerate(SERIES):
        for t in TIMES:
            s = next(s for s in order if META.loc[s, "series"] == ser and META.loc[s, "time"] == t)
            xpos[s] = x; x += 1
        x += 0.6
    tlabel = {TIMES[0]: "0 h", TIMES[1]: "24 h", TIMES[2]: "48 h"}

    # ---- Figure 4: composition, top 8 genera + Other
    top = genus.mean(axis=1).sort_values(ascending=False).index[:8].tolist()
    fig, ax = plt.subplots(figsize=(8.6, 5.3))
    bottom = np.zeros(len(order))
    xs = np.array([xpos[s] for s in order])
    for i, g in enumerate(top):
        v = genus.loc[g, order].values
        ax.bar(xs, v, bottom=bottom, width=0.78, color=CAT[i], edgecolor="white", linewidth=1.0, zorder=2)
        bottom += v
    ax.bar(xs, 100 - bottom, bottom=bottom, width=0.78, color=OTHER, edgecolor="white", linewidth=1.0, zorder=2)
    ax.set_ylim(0, 100); ax.set_xlim(xs.min() - 0.6, xs.max() + 0.6)
    ax.set_ylabel("Relative abundance (%)")
    ax.grid(axis="x", visible=False)
    ax.set_xticks(xs, [f"{short(s)}\n{tlabel[META.loc[s, 'time']]}" for s in order], fontsize=8.8)
    for ser in SERIES:
        mid = np.mean([xpos[s] for s in order if META.loc[s, "series"] == ser])
        ax.text(mid, -0.17, ser, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=9.5,
                color=INK, fontweight="bold")
    handles = [Patch(fc=OTHER, ec="white", label=f"Other ({genus.shape[0] - 8} taxa)")] + \
              [Patch(fc=CAT[i], ec="white", label=g) for i, g in reversed(list(enumerate(top)))]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=8.8, title="Genus",
              title_fontsize=9, alignment="left", handlelength=1.2, handleheight=1.2)
    ax.set_title("Genus-level composition: native vs. 24 h vs. 48 h", pad=26)
    ax.text(0, 1.02, f"Top 8 genera by mean relative abundance · {CUTOFF_NOTE}", transform=ax.transAxes,
            fontsize=9, color=INK2)
    fig.text(0.01, 0.0, f"{label}. Legend order matches stacking order (top to bottom). "
             "'(unclassified)' = genus not assigned with confidence; lowest assigned rank shown.",
             fontsize=7.6, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(f"{ddir}/fig4_genus_composition.{ext}", bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 5: heatmap of the 25 most abundant genera, sorted by change native -> 48 h
    top25 = genus.mean(axis=1).sort_values(ascending=False).index[:25]
    rows = ch.loc[top25].sort_values("mean_lfc48", ascending=False).index
    data = genus.loc[rows, order]
    cmap = LinearSegmentedColormap.from_list("blues", BLUES[1:])
    cmap.set_under(BLUES[0])
    norm = LogNorm(vmin=0.01, vmax=max(50, data.values.max()))
    fig, ax = plt.subplots(figsize=(9.2, 9.6))
    cols_x = np.array([xpos[s] for s in order])
    def lum(rgb):   # WCAG relative luminance
        c = [x / 12.92 if x <= 0.03928 else ((x + 0.055) / 1.055) ** 2.4 for x in rgb[:3]]
        return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]

    for j, s in enumerate(order):
        for i, g in enumerate(rows):
            v = data.loc[g, s]
            fc = cmap(norm(v)) if v >= 0.01 else matplotlib.colors.to_rgba(BLUES[0])
            ax.add_patch(plt.Rectangle((cols_x[j] - 0.5, i - 0.5), 1, 1, fc=fc, ec="white", lw=1.2))
            L = lum(fc)   # text ink = whichever of white / near-black has the higher contrast on this cell
            ink = "white" if 1.05 / (L + 0.05) > (L + 0.05) / 0.0535 else INK
            txt = f"{v:.1f}" if v >= 0.1 else ("<0.1" if v > 0 else "0")
            ax.text(cols_x[j], i, txt, ha="center", va="center", fontsize=7, color=ink)
    ax.set_xlim(cols_x.min() - 0.5, cols_x.max() + 0.5); ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_yticks(range(len(rows)), list(rows), fontsize=8.6)
    ax.set_xticks(cols_x, [f"{short(s)}\n{tlabel[META.loc[s, 'time']]}" for s in order], fontsize=8.6)
    ax.xaxis.tick_top()
    ax.tick_params(length=0); ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for ser in SERIES:
        mid = np.mean([xpos[s] for s in order if META.loc[s, "series"] == ser])
        ax.text(mid, -2.35, ser, ha="center", va="bottom", fontsize=9.5, color=INK, fontweight="bold")
    # change column
    xc = cols_x.max() + 0.85
    ax.text(xc, -1.0, "48 h vs native:\nmean fold · series >2×", ha="left", va="bottom", fontsize=8, color=INK2)
    for i, g in enumerate(rows):
        r = ch.loc[g]
        fold = 2 ** r.mean_lfc48
        arrow = "▲" if r.mean_lfc48 > 1 else ("▼" if r.mean_lfc48 < -1 else "–")
        fstr = f"×{fold:.1f}" if fold >= 1 else f"÷{1 / fold:.1f}"
        cons = f"{int(r.n_up48)}/3 up" if r.mean_lfc48 > 0 else f"{int(r.n_down48)}/3 down"
        ax.text(xc, i, f"{arrow} {fstr}  {cons}", ha="left", va="center", fontsize=8,
                color=INK if abs(r.mean_lfc48) > 1 else MUTED)
    ax.set_xlim(cols_x.min() - 0.5, xc + 2.6)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.025, pad=0.02, aspect=40, shrink=0.55,
                      anchor=(0.0, 1.0))
    cb.set_label("Relative abundance (%), log scale; numbers in cells = %", color=INK2, fontsize=8.5)
    cb.outline.set_visible(False); cb.ax.tick_params(labelsize=8, color=MUTED)
    cb.set_ticks([0.01, 0.1, 1, 10]); cb.set_ticklabels(["0.01", "0.1", "1", "10"])
    ax.set_title("Top 25 genera, sorted from most enriched to most depleted after 48 h", pad=78, loc="left")
    fig.text(0.01, 0.005, f"{label}. {CUTOFF_NOTE}. Fold change uses a 0.01 % pseudocount; "
             "'up/down' counts series with > 2-fold change. Descriptive only (n = 3 series).",
             fontsize=7.6, color=MUTED)
    fig.tight_layout(rect=(0, 0.015, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(f"{ddir}/fig5_genus_heatmap.{ext}", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main(*sys.argv[1:4])
