"""Step 4: beta diversity (Bray-Curtis, NMDS, ANOSIM) and alpha diversity (Chao1, Friedman + Dunn).

Design (inferred from sample names): three independent series, each sampled as the native
inoculum (0 h) and after 24 h and 48 h of in vitro cultivation.
    Series A : micr_0   / micr_1.1  / micr_2.1
    Series 9 : micr_9.0 / micr_9.1  / micr_9.2
    Series 10: micr_10.0/ micr_10.1 / micr_10.2
Time point is the grouping factor; series is the block (repeated measures) factor.

Off-target zOTUs (short non-16S-V3V4 products that read through into the opposite primer site or the
Nextera adapter) are removed before any analysis.

Usage: python 04_diversity_stats.py <zotu_table.tsv> <zotus.fa> <out_dir> "<dataset label>"
"""
import itertools
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform
from skbio import DistanceMatrix
from skbio.diversity.alpha import chao1
from skbio.stats.distance import anosim
from sklearn.manifold import MDS

SEED = 42
N_RAREFY = 1000         # rarefaction iterations averaged for Chao1
PERMS = 9999            # ANOSIM permutations

META = pd.DataFrame(
    [("micr_0", "Series A", "Native (0 h)"), ("micr_1.1", "Series A", "24 h"), ("micr_2.1", "Series A", "48 h"),
     ("micr_9.0", "Series 9", "Native (0 h)"), ("micr_9.1", "Series 9", "24 h"), ("micr_9.2", "Series 9", "48 h"),
     ("micr_10.0", "Series 10", "Native (0 h)"), ("micr_10.1", "Series 10", "24 h"), ("micr_10.2", "Series 10", "48 h")],
    columns=["sample", "series", "time"]).set_index("sample")
TIMES = ["Native (0 h)", "24 h", "48 h"]
SERIES = ["Series A", "Series 9", "Series 10"]

# ---- style (reference palette: categorical slots 1-3, validated all-pairs; chrome inks) ----
COL = {"Native (0 h)": "#2a78d6", "24 h": "#eb6834", "48 h": "#1baf7a"}
MARK = {"Series A": "o", "Series 9": "s", "Series 10": "^"}
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "axes.titlecolor": INK,
    "axes.titlesize": 11.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 300,
    "figure.facecolor": "white", "axes.facecolor": "white", "pdf.fonttype": 42,
})


def short(s):
    return s.replace("micr_", "")


def fmt_p(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


# ------------------------------------------------------------------ data
OFFTARGET = re.compile("CTGTCTCTTATACACATCT|AGATGTGTATAAGAGACAG"      # Nextera overhang (both strands)
                       "|GGATTAGATACCC|GGGTATCTAATCC"                  # reverse-primer site (both strands)
                       "|CCTACGGG[ACGT]GGC[AT]GCAG|CTGC[AT]GCC[ACGT]CCCGTAGG")  # 341F site (both strands)


def load(table, fasta):
    t = pd.read_csv(table, sep="\t", index_col=0)
    seqs, name = {}, None
    for line in open(fasta):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split(";")[0]; seqs[name] = ""
        else:
            seqs[name] += line
    bad = [z for z, sq in seqs.items() if OFFTARGET.search(sq) and z in t.index]
    removed = (len(bad), t.loc[bad].values.sum() / t.values.sum())
    t = t.drop(index=bad)
    t = t[[s for s in META.index if s in t.columns]]
    missing = set(META.index) - set(t.columns)
    if missing:
        sys.exit(f"samples missing from table: {missing}")
    return t.loc[t.sum(axis=1) > 0], removed


def rarefy(counts, depth, rng):
    """Subsample one sample's counts to `depth` reads without replacement.

    Richness estimates grow with sequencing depth, so every sample is randomly subsampled to the depth of the
    shallowest sample before Chao1 is computed (otherwise deeper samples would look 'richer')."""
    reads = np.repeat(np.arange(len(counts)), counts)
    pick = rng.choice(reads, size=depth, replace=False)
    return np.bincount(pick, minlength=len(counts))


# ------------------------------------------------------------------ ANOSIM helpers
def anosim_r(dm, labels):
    """ANOSIM R statistic.

    All pairwise dissimilarities are ranked. R compares the mean rank of BETWEEN-group pairs (rB) with the mean
    rank of WITHIN-group pairs (rW): R = (rB - rW) / (n(n-1)/4).
    R ~ 1: samples are much more similar within groups than between groups; R ~ 0: no grouping."""
    n = len(labels)
    iu = np.triu_indices(n, 1)
    ranks = stats.rankdata(dm[iu])
    same = labels[iu[0]] == labels[iu[1]]
    return (ranks[~same].mean() - ranks[same].mean()) / (n * (n - 1) / 4)


def anosim_within_blocks(dm, labels, blocks):
    """Exact ANOSIM permutation test with time labels shuffled only within each series.

    Because every series contributes one sample per time point (a paired design), the fair null hypothesis is
    'time labels are exchangeable WITHIN a series'. We enumerate all 3! x 3! x 3! = 216 such relabelings and
    report the fraction whose R is >= the observed R (this fraction is the p-value)."""
    r_obs = anosim_r(dm, labels)
    idx = [np.where(blocks == b)[0] for b in np.unique(blocks)]
    rs = []
    for perms in itertools.product(*[list(itertools.permutations(i)) for i in idx]):
        lab = labels.copy()
        for orig, p in zip(idx, perms):
            lab[orig] = labels[list(p)]
        rs.append(anosim_r(dm, lab))
    rs = np.array(rs)
    return r_obs, np.mean(rs >= r_obs - 1e-12), len(rs)


# ------------------------------------------------------------------ Friedman helpers
def friedman_exact(mat):
    """Exact Friedman p-value: enumerate every within-block permutation of ranks.

    The Friedman test ranks the k time points within each series (block) and asks whether some time point gets
    consistently higher ranks. With only n = 3 blocks the chi-square approximation used by scipy is rough, so
    the exact null distribution is built by trying every possible within-series ordering (6^3 = 216)."""
    n, k = mat.shape
    ranks = np.apply_along_axis(stats.rankdata, 1, mat)

    def chi2(r):
        return 12 / (n * k * (k + 1)) * np.sum(r.sum(axis=0) ** 2) - 3 * n * (k + 1)

    obs = chi2(ranks)
    perm_rows = [list(itertools.permutations(row)) for row in ranks]
    vals = np.array([chi2(np.array(c)) for c in itertools.product(*perm_rows)])
    return obs, np.mean(vals >= obs - 1e-9)


def dunn_friedman(mat, names):
    """Dunn's post-hoc for Friedman (mean-rank differences, z test), Bonferroni & Holm adjusted.
    Same procedure as GraphPad Prism 'Friedman + Dunn's multiple comparisons' / SPSS pairwise."""
    n, k = mat.shape
    mr = np.apply_along_axis(stats.rankdata, 1, mat).mean(axis=0)   # mean within-series rank of each time point
    se = np.sqrt(k * (k + 1) / (6 * n))                             # standard error of a mean-rank difference
    rows = []
    for i, j in itertools.combinations(range(k), 2):
        z = (mr[j] - mr[i]) / se
        rows.append(dict(group1=names[i], group2=names[j], mean_rank1=mr[i], mean_rank2=mr[j],
                         z=z, p_raw=2 * stats.norm.sf(abs(z))))
    df = pd.DataFrame(rows)
    m = len(df)
    df["p_bonferroni"] = np.minimum(1, df.p_raw * m)                # Bonferroni: multiply by number of tests
    # Holm (step-down): smallest p x m, next x (m-1), ..., kept monotone
    order = np.argsort(df.p_raw.values)
    holm = np.empty(m); running = 0
    for rank, idx in enumerate(order):
        running = max(running, (m - rank) * df.p_raw.values[idx]); holm[idx] = min(1, running)
    df["p_holm"] = holm
    return df


# ------------------------------------------------------------------ main
def main(table, fasta, out, label):
    os.makedirs(out, exist_ok=True)
    rng = np.random.default_rng(SEED)
    tab, removed = load(table, fasta)
    meta = META.loc[tab.columns]
    depth = int(tab.sum().min())
    log = []

    def say(s=""):
        print(s); log.append(s)

    say(f"Dataset: {label}")
    say(f"Removed {removed[0]} off-target zOTUs ({100 * removed[1]:.2f}% of mapped reads)")
    say(f"zOTUs: {tab.shape[0]}   samples: {tab.shape[1]}")
    say("Reads per sample: " + ", ".join(f"{short(s)}={int(v):,}" for s, v in tab.sum().items()))
    say(f"Rarefaction depth for alpha diversity: {depth:,} reads ({N_RAREFY} iterations averaged)")

    # ================================================================ ALPHA DIVERSITY (Chao1)
    # Chao1 estimates total richness from observed zOTUs plus a correction based on how many zOTUs were seen
    # exactly once (singletons) or twice (doubletons). It is averaged over N_RAREFY random rarefactions.
    counts = tab.values.T.astype(int)                    # samples x zOTUs read counts
    ch, obs = np.zeros((N_RAREFY, len(meta))), np.zeros((N_RAREFY, len(meta)))
    for it in range(N_RAREFY):
        for si, c in enumerate(counts):
            r = rarefy(c, depth, rng)
            ch[it, si] = chao1(r, bias_corrected=True)
            obs[it, si] = (r > 0).sum()
    alpha = meta.copy()
    alpha["reads"] = tab.sum().values
    alpha["chao1_rarefied_mean"] = ch.mean(axis=0)
    alpha["chao1_rarefied_sd"] = ch.std(axis=0)
    alpha["observed_zotus_rarefied"] = obs.mean(axis=0)
    alpha["chao1_unrarefied"] = [chao1(c, bias_corrected=True) for c in counts]
    alpha.to_csv(f"{out}/alpha_diversity_chao1.tsv", sep="\t", float_format="%.2f")

    # Friedman test = non-parametric repeated-measures ANOVA: rows (blocks) = series, columns = time points
    mat = alpha.pivot(index="series", columns="time", values="chao1_rarefied_mean").loc[SERIES, TIMES]
    fr_stat, fr_p = stats.friedmanchisquare(*[mat[t].values for t in TIMES])
    fr_stat_exact, fr_p_exact = friedman_exact(mat.values)
    dunn = dunn_friedman(mat.values, TIMES)          # post-hoc pairwise comparisons, corrected for 3 tests
    # sensitivity check: paired Wilcoxon signed-rank tests with Holm correction
    wil = []
    for a, b in itertools.combinations(TIMES, 2):
        w = stats.wilcoxon(mat[a], mat[b], method="exact")
        wil.append(dict(group1=a, group2=b, W=w.statistic, p_raw=w.pvalue))
    wil = pd.DataFrame(wil); wil["p_holm"] = np.minimum(1, np.maximum.accumulate(
        np.sort(wil.p_raw.values) * np.arange(len(wil), 0, -1)))[np.argsort(np.argsort(wil.p_raw.values))]
    dunn.to_csv(f"{out}/chao1_posthoc_dunn.tsv", sep="\t", index=False, float_format="%.4f")

    say("\n=== Chao1 (rarefied, mean of iterations) ===")
    say(mat.round(1).to_string())
    say(f"Friedman test: chi2(2) = {fr_stat:.3f}, asymptotic p = {fr_p:.4f}, exact p = {fr_p_exact:.4f} "
        f"(n = {len(mat)} series, k = 3 time points)")
    say("Post-hoc: Dunn's test on Friedman mean ranks")
    say(dunn.round(4).to_string(index=False))
    say("Sensitivity: paired Wilcoxon signed-rank (exact) + Holm  [note: with n = 3 the smallest possible p is 0.25]")
    say(wil.round(4).to_string(index=False))

    # ================================================================ BETA DIVERSITY
    # Bray-Curtis dissimilarity between every pair of samples, computed on relative abundances
    # (0 = identical composition, 1 = no zOTUs in common). A rarefied version is computed as a check.
    rel = (tab / tab.sum()).T.values
    bc = squareform(pdist(rel, "braycurtis"))
    rare = np.array([rarefy(c, depth, np.random.default_rng(SEED + i)) for i, c in enumerate(counts)])
    bc_rare = squareform(pdist(rare, "braycurtis"))
    pd.DataFrame(bc, index=[short(s) for s in meta.index], columns=[short(s) for s in meta.index]) \
        .to_csv(f"{out}/bray_curtis_matrix.tsv", sep="\t", float_format="%.4f")

    ids = list(meta.index)
    labels, blocks = meta.time.values, meta.series.values
    # ANOSIM: do samples from the same time point resemble each other more than samples from different ones?
    an = anosim(DistanceMatrix(bc, ids), meta, column="time", permutations=PERMS, seed=SEED)
    an_rare = anosim(DistanceMatrix(bc_rare, ids), meta, column="time", permutations=PERMS, seed=SEED)
    an_ser = anosim(DistanceMatrix(bc, ids), meta, column="series", permutations=PERMS, seed=SEED)  # series effect
    r_str, p_str, n_str = anosim_within_blocks(bc, labels, blocks)
    assert abs(r_str - an["test statistic"]) < 1e-9

    say("\n=== Beta diversity: Bray-Curtis on relative abundances ===")
    say(f"ANOSIM, grouping = time point ({PERMS} free permutations): "
        f"R = {an['test statistic']:.3f}, p = {an['p-value']:.4f}")
    say(f"ANOSIM, grouping = time point, permutations restricted within series (exact, {n_str} perms): "
        f"R = {r_str:.3f}, p = {p_str:.4f}")
    say(f"ANOSIM on rarefied counts (sensitivity): R = {an_rare['test statistic']:.3f}, p = {an_rare['p-value']:.4f}")
    say(f"ANOSIM, grouping = series (donor/run effect): R = {an_ser['test statistic']:.3f}, p = {an_ser['p-value']:.4f}")

    # distance of each cultivated sample to its own native sample
    pos = {s: i for i, s in enumerate(ids)}
    rows = []
    for ser in SERIES:
        sm = meta[meta.series == ser]
        nat, h24, h48 = (sm[sm.time == t].index[0] for t in TIMES)
        rows.append(dict(series=ser, native_vs_24h=bc[pos[nat], pos[h24]], native_vs_48h=bc[pos[nat], pos[h48]],
                         h24_vs_48h=bc[pos[h24], pos[h48]]))
    to_nat = pd.DataFrame(rows).set_index("series")
    natives = meta[meta.time == TIMES[0]].index
    between_native = [bc[pos[a], pos[b]] for a, b in itertools.combinations(natives, 2)]
    to_nat.to_csv(f"{out}/bray_curtis_to_native.tsv", sep="\t", float_format="%.4f")
    say("\nBray-Curtis dissimilarity within each series (0 = identical, 1 = no shared zOTUs):")
    say(to_nat.round(3).to_string())
    say(f"Mean native->24 h = {to_nat.native_vs_24h.mean():.3f}, native->48 h = {to_nat.native_vs_48h.mean():.3f}; "
        f"between different series' native samples = {np.mean(between_native):.3f} "
        f"(range {min(between_native):.3f}-{max(between_native):.3f})")

    # NMDS: places the 9 samples in 2-D so that the RANK order of distances matches the rank order of
    # Bray-Curtis dissimilarities as well as possible. Stress-1 < 0.1 = good representation, < 0.2 = usable.
    # 200 random starts are tried and the best kept; the result is rotated to its principal axes.
    mds = MDS(n_components=2, metric=False, dissimilarity="precomputed", n_init=200, max_iter=5000,
              eps=1e-9, random_state=SEED, normalized_stress=True)
    xy = mds.fit_transform(bc)
    xy -= xy.mean(axis=0)
    _, _, vt = np.linalg.svd(xy, full_matrices=False)
    xy = xy @ vt.T
    stress = mds.stress_
    nm = meta.copy(); nm["NMDS1"], nm["NMDS2"] = xy[:, 0], xy[:, 1]
    nm.to_csv(f"{out}/nmds_coordinates.tsv", sep="\t", float_format="%.4f")
    say(f"NMDS stress (Kruskal stress-1) = {stress:.3f}")

    with open(f"{out}/stats_summary.txt", "w") as h:
        h.write("\n".join(log) + "\n")
    # machine-readable copy of the key numbers (used by 06_make_report.py)
    key = dict(label=label, zotus=int(tab.shape[0]), offtarget_zotus=int(removed[0]),
               offtarget_read_pct=100 * float(removed[1]), rarefaction_depth=depth,
               friedman_chi2=float(fr_stat), friedman_p=float(fr_p), friedman_p_exact=float(fr_p_exact),
               anosim_time_R=float(an["test statistic"]), anosim_time_p=float(an["p-value"]),
               anosim_time_p_within_series=float(p_str), anosim_within_series_perms=int(n_str),
               anosim_time_rarefied_R=float(an_rare["test statistic"]), anosim_time_rarefied_p=float(an_rare["p-value"]),
               anosim_series_R=float(an_ser["test statistic"]), anosim_series_p=float(an_ser["p-value"]),
               nmds_stress=float(stress), bc_native_24h_mean=float(to_nat.native_vs_24h.mean()),
               bc_native_48h_mean=float(to_nat.native_vs_48h.mean()), bc_24h_48h_mean=float(to_nat.h24_vs_48h.mean()),
               bc_between_natives=[float(min(between_native)), float(max(between_native)), float(np.mean(between_native))])
    with open(f"{out}/key_stats.json", "w") as h:
        json.dump(key, h, indent=1)

    # ================================================================ figures
    series_handles = [Line2D([], [], ls="", marker=MARK[s], ms=7, mfc="white", mec=INK2, mew=1.2, label=s)
                      for s in SERIES]
    time_handles = [Line2D([], [], ls="", marker="o", ms=8, mfc=COL[t], mec="white", label=t) for t in TIMES]

    # ---- Figure 1: NMDS + ANOSIM
    fig, ax = plt.subplots(figsize=(6.6, 5.4))
    # NMDS is rank-based: with 9 samples the smallest dissimilarities (24 h vs 48 h of one series) can be
    # mapped onto the same position. Dodge such points horizontally so both markers stay visible.
    disp = nm[["NMDS1", "NMDS2"]].copy()
    dodge = 0.035 * np.ptp(xy[:, 0])
    dodged = []
    for a, b in itertools.combinations(disp.index, 2):
        if np.hypot(*(disp.loc[a] - disp.loc[b])) < dodge:
            left, right = (a, b) if TIMES.index(nm.loc[a, "time"]) < TIMES.index(nm.loc[b, "time"]) else (b, a)
            disp.loc[left, "NMDS1"] -= dodge; disp.loc[right, "NMDS1"] += dodge
            dodged += [left, right]
    for ser in SERIES:   # trajectory native -> 24 h -> 48 h
        p = disp.loc[nm[nm.series == ser].sort_values("time", key=lambda c: c.map(TIMES.index)).index]
        for (_, ra), (_, rb) in zip(p.iloc[:-1].iterrows(), p.iloc[1:].iterrows()):
            if np.hypot(rb.NMDS1 - ra.NMDS1, rb.NMDS2 - ra.NMDS2) < 3 * dodge:
                continue   # points dodged side by side: an arrow would be shorter than the markers
            ax.annotate("", xy=(rb.NMDS1, rb.NMDS2), xytext=(ra.NMDS1, ra.NMDS2),
                        arrowprops=dict(arrowstyle="-|>", color=AXIS, lw=1.1, shrinkA=7, shrinkB=7,
                                        mutation_scale=9), zorder=1)
    for s, r in nm.iterrows():
        x0, y0 = disp.loc[s]
        ax.scatter(x0, y0, s=95, marker=MARK[r.series], c=COL[r.time], edgecolors="white",
                   linewidths=1.2, zorder=3)
        is_left = s in dodged and disp.loc[s, "NMDS1"] < nm.loc[s, "NMDS1"]
        ax.annotate(short(s), (x0, y0), xytext=(-7, 6) if is_left else (7, 6), textcoords="offset points",
                    ha="right" if is_left else "left", fontsize=8.5, color=INK2, zorder=4)
    ax.set_xlabel("NMDS1"); ax.set_ylabel("NMDS2")
    pad = 0.18 * np.ptp(xy, axis=0)
    ax.set_xlim(xy[:, 0].min() - pad[0], xy[:, 0].max() + pad[0])
    ax.set_ylim(xy[:, 1].min() - pad[1], xy[:, 1].max() + pad[1])
    ax.set_title("Community composition: native vs. 24 h vs. 48 h", pad=26)
    ax.text(0, 1.02, f"NMDS on Bray–Curtis dissimilarity (zOTU level) · stress = {stress:.3f}",
            transform=ax.transAxes, fontsize=9, color=INK2)
    ax.text(0.99, 0.02,
            f"ANOSIM (time point): R = {an['test statistic']:.2f}, {fmt_p(an['p-value'])}\n"
            f"within-series permutations: {fmt_p(p_str)}\n"
            f"ANOSIM (series): R = {an_ser['test statistic']:.2f}, {fmt_p(an_ser['p-value'])}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8.8, color=INK, linespacing=1.5,
            bbox=dict(boxstyle="round,pad=0.45", fc="white", ec=GRID))
    l1 = ax.legend(handles=time_handles, title="Time point", loc="upper left", bbox_to_anchor=(1.01, 1.0),
                   title_fontsize=9, fontsize=9, alignment="left")
    ax.add_artist(l1)
    ax.legend(handles=series_handles, title="Series", loc="upper left", bbox_to_anchor=(1.01, 0.62),
              title_fontsize=9, fontsize=9, alignment="left")
    note = f"{label}. Arrows follow each series native → 24 h → 48 h. ANOSIM: 9,999 permutations."
    if dodged:
        note += ("\nSamples " + " & ".join(f"{short(dodged[i])}/{short(dodged[i + 1])}" for i in range(0, len(dodged), 2))
                 + " share one NMDS position (most similar pairs); drawn side by side for visibility.")
    fig.text(0.01, 0.005, note, fontsize=7.8, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}/fig1_nmds_anosim.{ext}", bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 2: Chao1 + Friedman + Dunn
    fig, ax = plt.subplots(figsize=(5.8, 5.4))
    x = {t: i for i, t in enumerate(TIMES)}
    for ser in SERIES:
        v = mat.loc[ser]
        ax.plot(range(3), v.values, color=AXIS, lw=1.2, zorder=1)
        for t in TIMES:
            ax.scatter(x[t], v[t], s=95, marker=MARK[ser], c=COL[t], edgecolors="white", linewidths=1.2, zorder=3)
        ax.text(2.27, v[TIMES[2]], ser, va="center", fontsize=8.5, color=INK2)
    for t in TIMES:   # median bar
        ax.plot([x[t] - 0.18, x[t] + 0.18], [mat[t].median()] * 2, color=INK, lw=2, solid_capstyle="round", zorder=2)
    ymax, ymin = mat.values.max(), mat.values.min()
    span = ymax - ymin if ymax > ymin else ymax * 0.1
    step = 0.13 * span
    top = ymax + 0.12 * span
    for k, (_, r) in enumerate(dunn.sort_values("z", key=abs).iterrows()):
        i, j = x[r.group1], x[r.group2]
        yb = top + k * step
        ax.plot([i, i, j, j], [yb - 0.025 * span, yb, yb, yb - 0.025 * span], color=INK2, lw=0.9)
        ax.text((i + j) / 2, yb + 0.012 * span, f"p = {r.p_bonferroni:.3f}" if r.p_bonferroni < 1 else "p = 1.000",
                ha="center", va="bottom", fontsize=8.5, color=INK)
    ax.set_ylim(min(0, ymin - 0.1 * span) if ymin - 0.1 * span < 0 else ymin - 0.25 * span, top + 3.1 * step)
    ax.set_xticks(range(3), TIMES); ax.set_xlim(-0.45, 2.85)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel(f"Chao1 richness estimate (rarefied to {depth:,} reads)")
    ax.set_title("Richness (Chao1) across cultivation time", pad=26)
    ax.text(0, 1.02, f"Friedman χ²(2) = {fr_stat:.2f}, asymptotic {fmt_p(fr_p)}, exact {fmt_p(fr_p_exact)}",
            transform=ax.transAxes, fontsize=9, color=INK2)
    fig.text(0.01, 0.005, f"{label}. Lines join samples of one series; black bar = median.\n"
             "Brackets: Dunn's post-hoc test, Bonferroni-adjusted p.", fontsize=7.8, color=MUTED)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}/fig2_chao1_friedman.{ext}", bbox_inches="tight")
    plt.close(fig)

    # ---- Figure 3: how far each cultivated sample drifted from its own native community
    fig, ax = plt.subplots(figsize=(5.4, 4.8))
    lo, hi = min(between_native), max(between_native)
    ax.axhspan(lo, hi, color="#f0efec", zorder=0)
    ax.text(1.45, (lo + hi) / 2, "between-series\nnative samples", fontsize=8, color=MUTED, va="center")
    for ser in SERIES:
        v = to_nat.loc[ser, ["native_vs_24h", "native_vs_48h"]].values
        ax.plot([0, 1], v, color=AXIS, lw=1.2, zorder=1)
        for xi, t in zip([0, 1], TIMES[1:]):
            ax.scatter(xi, v[xi], s=95, marker=MARK[ser], c=COL[t], edgecolors="white", linewidths=1.2, zorder=3)
    ax.set_xticks([0, 1], ["Native → 24 h", "Native → 48 h"]); ax.set_xlim(-0.4, 2.0)
    ax.set_ylim(0, 1); ax.grid(axis="x", visible=False)
    ax.set_ylabel("Bray–Curtis dissimilarity to own native sample")
    ax.set_title("Shift from the native community", pad=26)
    ax.text(0, 1.02, "0 = identical composition, 1 = no shared zOTUs", transform=ax.transAxes, fontsize=9,
            color=INK2)
    ax.legend(handles=series_handles, title="Series", loc="upper right", title_fontsize=9, fontsize=9,
              alignment="left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}/fig3_bray_curtis_to_native.{ext}", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main(*sys.argv[1:5])
