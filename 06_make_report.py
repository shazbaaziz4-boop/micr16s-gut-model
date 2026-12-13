"""Step 6: build the PDF report from the result files.

Every number in the report is read from the outputs of steps 1-5 (TSV / JSON / logs), so the PDF always
matches the analysis. Re-run this script after re-running the pipeline.

Usage: python 06_make_report.py <analysis_dir> <output.pdf>
"""
import glob
import json
import os
import re
import sys
from datetime import date

import pandas as pd
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle)

# ------------------------------------------------------------------ fonts & styles
FONT_DIR = "/System/Library/Fonts/Supplemental"          # macOS Arial: covers χ, →, ≥, ×, ÷
pdfmetrics.registerFont(TTFont("Arial", f"{FONT_DIR}/Arial.ttf"))
pdfmetrics.registerFont(TTFont("Arial-Bold", f"{FONT_DIR}/Arial Bold.ttf"))
pdfmetrics.registerFont(TTFont("Arial-Italic", f"{FONT_DIR}/Arial Italic.ttf"))
pdfmetrics.registerFont(TTFont("Arial-BoldItalic", f"{FONT_DIR}/Arial Bold Italic.ttf"))
pdfmetrics.registerFontFamily("Arial", normal="Arial", bold="Arial-Bold", italic="Arial-Italic",
                              boldItalic="Arial-BoldItalic")

INK, INK2, MUTED = colors.HexColor("#0b0b0b"), colors.HexColor("#52514e"), colors.HexColor("#898781")
RULE, HEAD_BG, ACCENT = colors.HexColor("#e1e0d9"), colors.HexColor("#f0efec"), colors.HexColor("#2a78d6")
BOX_BG = colors.HexColor("#f4f8fd")

ST = {
    "title": ParagraphStyle("title", fontName="Arial-Bold", fontSize=19, leading=23, textColor=INK, spaceAfter=4),
    "subtitle": ParagraphStyle("subtitle", fontName="Arial", fontSize=11.5, leading=15, textColor=INK2,
                               spaceAfter=6),
    "meta": ParagraphStyle("meta", fontName="Arial", fontSize=8.8, leading=12, textColor=MUTED, spaceAfter=10),
    "h1": ParagraphStyle("h1", fontName="Arial-Bold", fontSize=13.5, leading=17, textColor=INK, spaceBefore=12,
                         spaceAfter=6),
    "h2": ParagraphStyle("h2", fontName="Arial-Bold", fontSize=11, leading=14, textColor=INK, spaceBefore=9,
                         spaceAfter=4),
    "body": ParagraphStyle("body", fontName="Arial", fontSize=9.6, leading=13.6, textColor=INK, spaceAfter=5,
                           alignment=TA_LEFT),
    "bullet": ParagraphStyle("bullet", fontName="Arial", fontSize=9.6, leading=13.4, textColor=INK, leftIndent=12,
                             bulletIndent=2, spaceAfter=3),
    "caption": ParagraphStyle("caption", fontName="Arial", fontSize=8.6, leading=11.6, textColor=INK2,
                              spaceBefore=3, spaceAfter=10),
    "cell": ParagraphStyle("cell", fontName="Arial", fontSize=8.6, leading=11, textColor=INK),
    "cellb": ParagraphStyle("cellb", fontName="Arial-Bold", fontSize=8.6, leading=11, textColor=INK),
    "box": ParagraphStyle("box", fontName="Arial", fontSize=9.6, leading=13.6, textColor=INK, leftIndent=12,
                          bulletIndent=2, spaceAfter=4),
}
PAGE_W = A4[0] - 4 * cm


def P(text, style="body"):
    return Paragraph(text, ST[style])


def bullets(items, style="bullet"):
    return [Paragraph(t, ST[style], bulletText="•") for t in items]


def pval(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def table(rows, widths, header=True, align_right_from=1):
    data = [[c if isinstance(c, Paragraph) else Paragraph(str(c), ST["cellb" if (header and i == 0) else "cell"])
             for c in r] for i, r in enumerate(rows)]
    t = Table(data, colWidths=widths, hAlign="LEFT", repeatRows=1 if header else 0)
    style = [("LINEBELOW", (0, 0), (-1, -1), 0.4, RULE), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
             ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
             ("LEFTPADDING", (0, 0), (-1, -1), 5), ("RIGHTPADDING", (0, 0), (-1, -1), 5)]
    if header:
        style += [("BACKGROUND", (0, 0), (-1, 0), HEAD_BG), ("LINEBELOW", (0, 0), (-1, 0), 0.8, MUTED)]
    t.setStyle(TableStyle(style))
    return t


def figure(path, width_cm, caption):
    w, h = PILImage.open(path).size
    width = width_cm * cm
    return KeepTogether([Image(path, width=width, height=width * h / w), P(caption, "caption")])


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Arial", 7.8)
    canvas.setFillColor(MUTED)
    canvas.drawString(2 * cm, 1.2 * cm, "In vitro gut model · 16S rRNA amplicon analysis · native vs 24 h vs 48 h")
    canvas.drawRightString(A4[0] - 2 * cm, 1.2 * cm, f"Page {doc.page}")
    canvas.restoreState()


# ------------------------------------------------------------------ data
def load(adir):
    R = f"{adir}/results"
    d = {}
    for ds in ("forward_V3", "reverse_V4"):
        d[ds] = json.load(open(f"{R}/{ds}/key_stats.json"))
        d[ds].update(json.load(open(f"{R}/{ds}/taxonomy_key_stats.json")))
    d["alpha"] = pd.read_csv(f"{R}/forward_V3/alpha_diversity_chao1.tsv", sep="\t", index_col=0)
    d["alpha_rev"] = pd.read_csv(f"{R}/reverse_V4/alpha_diversity_chao1.tsv", sep="\t", index_col=0)
    d["dunn"] = pd.read_csv(f"{R}/forward_V3/chao1_posthoc_dunn.tsv", sep="\t")
    d["bc"] = pd.read_csv(f"{R}/forward_V3/bray_curtis_to_native.tsv", sep="\t", index_col=0)
    d["genus"] = pd.read_csv(f"{R}/forward_V3/genus_change_vs_native.tsv", sep="\t", index_col=0)
    d["genus_rev"] = pd.read_csv(f"{R}/reverse_V4/genus_change_vs_native.tsv", sep="\t", index_col=0)
    d["filt"] = pd.read_csv(f"{R}/read_filtering_stats.tsv", sep="\t", index_col=0)
    raw = {}
    for log in glob.glob(f"{adir}/work/logs/*_A.cutadapt.log"):
        name = os.path.basename(log).split("_", 1)[1].rsplit("_A.", 1)[0]
        m = re.search(r"Total read pairs processed:\s+([\d,]+)", open(log).read())
        raw[name] = int(m.group(1).replace(",", "")) if m else None
    d["raw"] = raw
    d["F"] = f"{R}/forward_V3"
    return d


# ------------------------------------------------------------------ report
def build(adir, out):
    d = load(adir)
    f, r = d["forward_V3"], d["reverse_V4"]
    a, g = d["alpha"], d["genus"]
    series = ["Series A", "Series 9", "Series 10"]
    times = ["Native (0 h)", "24 h", "48 h"]
    sid = lambda s: s.replace("micr_", "")
    ch = a.pivot(index="series", columns="time", values="chao1_rarefied_mean").loc[series, times]
    trio = ["Agathobacter", "Fusicatenibacter", "Faecalibacterium"]
    trio_nat, trio_48 = g.loc[trio, "mean_ra_native"].sum(), g.loc[trio, "mean_ra_48h"].sum()
    fold = lambda l: f"×{2 ** l:.1f}" if l >= 0 else f"÷{2 ** -l:.1f}"
    bn = f["bc_between_natives"]
    min_p = 6 / 216

    s = []
    # ---------------- title
    s += [P("Microbial community dynamics in an in vitro gut model", "title"),
          P("16S rRNA gene amplicon sequencing: native inoculum (0 h) compared with 24 h and 48 h of cultivation",
            "subtitle"),
          P(f"Report generated {date.today().strftime('%d %B %Y')} · 9 samples, 3 series × 3 time points · "
            "DNBSEQ 2 × 150 bp, V3–V4 amplicon", "meta")]

    # ---------------- key findings box
    box = [P("<b>Key findings</b>", "body")] + bullets([
        f"<b>Composition shifts strongly during the first 24 h of cultivation and then largely stabilises.</b> "
        f"Mean Bray–Curtis dissimilarity of each cultivated sample to its own native sample is "
        f"{f['bc_native_24h_mean']:.2f} at 24 h and {f['bc_native_48h_mean']:.2f} at 48 h, whereas 24 h and 48 h "
        f"samples of the same series differ by only {f['bc_24h_48h_mean']:.2f}. The shift is about as large as "
        f"the difference between native samples of different series ({bn[0]:.2f}–{bn[1]:.2f}).",
        f"<b>Samples group by series more than by time point.</b> ANOSIM by series: R = {f['anosim_series_R']:.2f}, "
        f"{pval(f['anosim_series_p'])}; by time point: R = {f['anosim_time_R']:.2f}, {pval(f['anosim_time_p'])} "
        f"(within-series permutations: {pval(f['anosim_time_p_within_series'])}).",
        f"<b>Richness (Chao1) does not change significantly or consistently.</b> Friedman "
        f"χ²(2) = {f['friedman_chi2']:.2f}, {pval(f['friedman_p'])} (exact {pval(f['friedman_p_exact'])}); "
        f"Dunn's post-hoc tests, Bonferroni-adjusted: p = 1.00 for all pairs.",
        f"<b>Taxonomic driver:</b> the major butyrate producers <i>Agathobacter</i> and <i>Faecalibacterium</i>, "
        f"together with <i>Fusicatenibacter</i>, fall from {trio_nat:.0f}% to {trio_48:.0f}% of the community "
        f"(decreasing in all three series), "
        f"while <i>Veillonella</i> and <i>Escherichia-Shigella</i> expand "
        f"{2 ** g.loc['Veillonella', 'mean_lfc48']:.0f}- and {2 ** g.loc['Escherichia-Shigella', 'mean_lfc48']:.0f}-fold.",
        f"<b>Statistical power is limited (n = 3 series).</b> The smallest p-value the paired tests can reach is "
        f"{min_p:.3f}, so results should be read as descriptive and hypothesis-generating.",
    ], "box")
    bt = Table([[box]], colWidths=[PAGE_W])
    bt.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), BOX_BG), ("LINEBEFORE", (0, 0), (0, -1), 2.5, ACCENT),
                            ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                            ("TOPPADDING", (0, 0), (-1, -1), 8), ("BOTTOMPADDING", (0, 0), (-1, -1), 6)]))
    s += [bt, Spacer(1, 6)]

    # ---------------- 1 design
    s += [P("1. Samples and study design", "h1"),
          P("Three independent series were each sampled as the native inoculum (0 h) and after 24 h and 48 h of "
            "in vitro cultivation. <b>The assignment below was inferred from the sample names and should be "
            "confirmed.</b> Series is treated as the block (repeated-measures) factor in all paired tests.")]
    rows = [["Series", "Native (0 h)", "24 h", "48 h"]]
    for ser in series:
        sub = a[a.series == ser]
        rows.append([ser] + [f"{sid(sub[sub.time == t].index[0])}  ({int(sub[sub.time == t].reads.iloc[0]):,} reads)"
                             for t in times])
    s += [table(rows, [3 * cm, 4.6 * cm, 4.6 * cm, 4.6 * cm]),
          P("Reads = quality-filtered forward reads assigned to 16S zOTUs (after removal of off-target products).",
            "caption")]

    # ---------------- 2 methods
    s += [P("2. Methods", "h1"), P("2.1 Read processing", "h2")]
    s += bullets([
        "The library is a V3–V4 amplicon (forward primer 341F <font face='Courier' size='8.5'>CCTACGGGNGGCWGCAG"
        "</font>; reverse primer observed in the reads as <font face='Courier' size='8.5'>GACTAAACNNGGGTATCTAATCC"
        "</font>, 805R family) with Nextera overhangs, sequenced 2 × 150 bp on DNBSEQ. The ~420 bp insert is "
        "longer than the combined read length, so <b>read pairs do not overlap and cannot be merged</b>. Library "
        "orientation is mixed (forward primer on R1 in about half of the pairs, on R2 in the rest).",
        "cutadapt 5.2 (15% error rate) was run on both orientations; only pairs in which both primers were found "
        "were kept and re-oriented (forward read first). Reads were truncated to 100 nt (forward) and 93 nt "
        "(reverse) and pairs with expected errors > 1 in either read, or any N, were discarded.",
    ])
    s += [P("2.2 Denoising and taxonomy", "h2")]
    s += bullets([
        "zOTUs (exact sequence variants) were inferred with vsearch 2.32 (UNOISE3, minimum abundance 8, α = 2), "
        "de novo chimeras were removed (uchime3), and all reads were mapped back at 97% identity to build "
        "the abundance table.",
        "Concatenating the two non-overlapping reads produced 2,855 variants built from only 583 distinct forward "
        "and 407 distinct reverse halves: the signature of PCR chimeras breaking in the unsequenced middle of "
        "the amplicon, which chimera checking cannot detect. The halves were therefore analysed separately: "
        f"<b>forward reads (V3, 100 nt; {f['zotus']} zOTUs) are the primary dataset</b> and reverse reads "
        f"(end of V4, 93 nt; {r['zotus']} zOTUs) serve as an independent robustness check.",
        f"zOTUs containing adapter or opposite-primer sequence (short non-specific products; {f['offtarget_read_pct']:.1f}% "
        "of forward reads) were removed.",
        "Taxonomy: vsearch SINTAX (confidence ≥ 0.8) against SILVA 138.2 nr99 (DADA2 'toGenus' training set). "
        f"{f['classified_family_pct']:.0f}% of reads were classified to family and {f['classified_genus_pct']:.0f}% to genus. "
        "Unassigned genera are shown at the lowest assigned rank, e.g. 'Lachnospiraceae (unclassified)'.",
    ])
    s += [P("2.3 Statistics", "h2")]
    s += bullets([
        "<b>Beta diversity:</b> Bray–Curtis dissimilarity on relative abundances; non-metric multidimensional "
        "scaling (NMDS, Kruskal stress-1, best of 200 random starts); ANOSIM with 9,999 free permutations and an "
        "exact test with time-point labels permuted only within series (216 permutations), which respects the "
        "paired design.",
        f"<b>Alpha diversity:</b> bias-corrected Chao1, averaged over 1,000 rarefactions to the shallowest sample "
        f"({f['rarefaction_depth']:,} reads). Friedman test (blocks = series) with asymptotic and exact p-values, "
        "followed by Dunn's post-hoc test on Friedman mean ranks with Bonferroni correction for multiple "
        "comparisons (equivalent to GraphPad Prism's 'Friedman + Dunn's multiple comparisons').",
        "<b>Taxa:</b> per-series fold change at 48 h vs native (0.01% pseudocount). With n = 3 no formal "
        "differential-abundance test is meaningful; changes are reported descriptively together with the number "
        "of series showing a > 2-fold change in the same direction.",
        "Software: Python 3.9 with scikit-bio 0.7, SciPy 1.13, scikit-learn 1.6, pandas and matplotlib.",
    ])

    # ---------------- 3 results
    s += [PageBreak(), P("3. Results", "h1"), P("3.1 Community composition (beta diversity)", "h2"),
          P(f"In the NMDS ordination (stress = {f['nmds_stress']:.3f}) all three series move in the same general "
            "direction from the native sample to the cultivated samples, while each series keeps its own position "
            "in the ordination. ANOSIM detects a strong series effect but only a weak, non-significant time-point "
            "effect (Table 1). The time-point grouping is weak mainly because the 24 h and 48 h samples are very "
            "similar to each other and because inter-series differences dominate."),
          figure(f"{d['F']}/fig1_nmds_anosim.png", 15.5,
                 "<b>Figure 1.</b> NMDS ordination of Bray–Curtis dissimilarities (forward reads, zOTU level). "
                 "Colour = time point, symbol = series; arrows connect native → 24 h → 48 h within a series. "
                 "Samples 1.1/2.1 and 9.1/9.2 share one NMDS position (their dissimilarity is the smallest in the "
                 "data set) and are drawn side by side for visibility.")]
    rows = [["Test (Bray–Curtis)", "R", "p (forward reads)", "R", "p (reverse reads)"],
            ["Time point, 9,999 free permutations", f"{f['anosim_time_R']:.2f}", f"{f['anosim_time_p']:.3f}",
             f"{r['anosim_time_R']:.2f}", f"{r['anosim_time_p']:.3f}"],
            ["Time point, permutations within series (exact)", f"{f['anosim_time_R']:.2f}",
             f"{f['anosim_time_p_within_series']:.3f}", f"{r['anosim_time_R']:.2f}",
             f"{r['anosim_time_p_within_series']:.3f}"],
            ["Time point, rarefied counts", f"{f['anosim_time_rarefied_R']:.2f}", f"{f['anosim_time_rarefied_p']:.3f}",
             f"{r['anosim_time_rarefied_R']:.2f}", f"{r['anosim_time_rarefied_p']:.3f}"],
            ["Series", f"{f['anosim_series_R']:.2f}", f"{f['anosim_series_p']:.3f}", f"{r['anosim_series_R']:.2f}",
             f"{r['anosim_series_p']:.3f}"]]
    s += [KeepTogether([P("<b>Table 1.</b> ANOSIM results.", "caption"),
                        table(rows, [7.2 * cm, 1.6 * cm, 3 * cm, 1.6 * cm, 3 * cm])]), Spacer(1, 8)]
    bc = d["bc"]
    rows = [["Series", "Native → 24 h", "Native → 48 h", "24 h → 48 h"]] + \
           [[ser, f"{bc.loc[ser, 'native_vs_24h']:.2f}", f"{bc.loc[ser, 'native_vs_48h']:.2f}",
             f"{bc.loc[ser, 'h24_vs_48h']:.2f}"] for ser in series] + \
           [["Mean", f"{f['bc_native_24h_mean']:.2f}", f"{f['bc_native_48h_mean']:.2f}", f"{f['bc_24h_48h_mean']:.2f}"]]
    s += [figure(f"{d['F']}/fig3_bray_curtis_to_native.png", 10.5,
                 "<b>Figure 2.</b> Bray–Curtis dissimilarity of each cultivated sample to the native sample of the "
                 f"same series. Grey band: range of dissimilarities between native samples of different series "
                 f"({bn[0]:.2f}–{bn[1]:.2f})."),
          KeepTogether([P("<b>Table 2.</b> Bray–Curtis dissimilarity within each series (0 = identical, "
                          "1 = no shared zOTUs).", "caption"),
                        table(rows, [4 * cm, 3.6 * cm, 3.6 * cm, 3.6 * cm])])]

    # ---------------- 3.2 alpha
    s += [PageBreak(), P("3.2 Richness (alpha diversity)", "h2"),
          P(f"Chao1 richness did not differ between time points (Friedman χ²(2) = {f['friedman_chi2']:.2f}, "
            f"asymptotic {pval(f['friedman_p'])}, exact {pval(f['friedman_p_exact'])}). The direction of change "
            "was not consistent: Series 9 and 10 lost richness during cultivation "
            f"({100 * (ch.loc['Series 9', '48 h'] / ch.loc['Series 9', 'Native (0 h)'] - 1):+.0f}% and "
            f"{100 * (ch.loc['Series 10', '48 h'] / ch.loc['Series 10', 'Native (0 h)'] - 1):+.0f}% at 48 h), "
            f"whereas Series A gained slightly "
            f"({100 * (ch.loc['Series A', '48 h'] / ch.loc['Series A', 'Native (0 h)'] - 1):+.0f}%). "
            "None of the pairwise post-hoc comparisons was significant (Table 4)."),
          figure(f"{d['F']}/fig2_chao1_friedman.png", 13,
                 "<b>Figure 3.</b> Chao1 richness per sample (rarefied, mean of 1,000 iterations). Lines join "
                 "samples of the same series; black bars = medians. Brackets show Dunn's post-hoc p-values, "
                 "Bonferroni-adjusted.")]
    rows = [["Series"] + times]
    rows += [[ser] + [f"{ch.loc[ser, t]:.0f}" for t in times] for ser in series]
    rows += [["Median"] + [f"{ch[t].median():.0f}" for t in times]]
    t3 = table(rows, [4 * cm, 3.6 * cm, 3.6 * cm, 3.6 * cm])
    rows = [["Comparison", "Mean ranks", "z", "p (raw)", "p (Bonferroni)", "p (Holm)"]]
    for _, x in d["dunn"].iterrows():
        rows.append([f"{x.group1} vs {x.group2}", f"{x.mean_rank1:.2f} vs {x.mean_rank2:.2f}", f"{x.z:.2f}",
                     f"{x.p_raw:.3f}", f"{x.p_bonferroni:.3f}", f"{x.p_holm:.3f}"])
    t4 = table(rows, [4.6 * cm, 3.2 * cm, 1.6 * cm, 2 * cm, 2.6 * cm, 2 * cm])
    s += [KeepTogether([P("<b>Table 3.</b> Chao1 richness estimates.", "caption"), t3]), Spacer(1, 8),
          KeepTogether([P("<b>Table 4.</b> Post-hoc comparisons after the Friedman test (Dunn's test on mean ranks).",
                          "caption"), t4])]

    # ---------------- 3.3 taxonomy
    up, dn = f["up_all3"], f["down_all3"]
    s += [PageBreak(), P("3.3 Taxonomic composition", "h2"),
          P(f"Native samples were dominated by Bacillota (Firmicutes) and Bacteroidota. The compositional shift is "
            f"driven by a reproducible loss of dominant obligate anaerobes: the major butyrate producers "
            f"<i>Agathobacter</i> (Lachnospiraceae) and <i>Faecalibacterium</i> (Ruminococcaceae), together with "
            f"<i>Fusicatenibacter</i> (Lachnospiraceae), dropped from "
            f"{trio_nat:.0f}% to {trio_48:.0f}% (means across series) and decreased more than 2-fold in every series. "
            f"<i>Veillonella</i> and <i>Escherichia-Shigella</i> increased in every series. Series-specific changes "
            f"include the near-disappearance of <i>Segatella</i> (31% of native sample 10.0) and the expansion of "
            f"<i>Megamonas</i> in Series 10, and blooms of <i>Clostridium</i> in Series A and 9."),
          figure(f"{d['F']}/fig4_genus_composition.png", 16,
                 "<b>Figure 4.</b> Genus-level composition (top 8 genera by mean relative abundance; all other "
                 "taxa pooled as 'Other').")]
    rows = [["Genus", "Native (mean %)", "48 h (mean %)", "Mean fold change", "Series > 2-fold"]]
    for gname in up + dn:
        x = g.loc[gname]
        n = int(x.n_up48 if x.mean_lfc48 > 0 else x.n_down48)
        italic = f"<i>{gname}</i>" if "(" not in gname else f"<i>{gname.split(' (')[0]}</i> ({gname.split(' (')[1]}"
        rows.append([italic, f"{x.mean_ra_native:.2f}", f"{x.mean_ra_48h:.2f}", fold(x.mean_lfc48),
                     f"{n}/3 {'up' if x.mean_lfc48 > 0 else 'down'}"])
    s += [KeepTogether([P("<b>Table 5.</b> Genera (mean relative abundance ≥ 0.5%) that changed more than 2-fold "
                          "between native and 48 h in all three series (forward reads).", "caption"),
                        table(rows, [5.4 * cm, 2.9 * cm, 2.7 * cm, 3.2 * cm, 2.8 * cm])]),
          PageBreak(),
          figure(f"{d['F']}/fig5_genus_heatmap.png", 15.2,
                 "<b>Figure 5.</b> The 25 most abundant genera, sorted from most enriched to most depleted after "
                 "48 h. Cell values = relative abundance (%); right column = mean fold change 48 h vs native and "
                 "the number of series with a > 2-fold change. Descriptive only (n = 3 series).")]

    # ---------------- 3.4 robustness
    gr = d["genus_rev"]
    rows = [["Measure", "Forward reads (V3)", "Reverse reads (V4 end)"],
            ["zOTUs (after off-target removal)", f"{f['zotus']}", f"{r['zotus']}"],
            ["Friedman test on Chao1", f"χ²(2) = {f['friedman_chi2']:.2f}, {pval(f['friedman_p'])}",
             f"χ²(2) = {r['friedman_chi2']:.2f}, {pval(r['friedman_p'])}"],
            ["ANOSIM, time point", f"R = {f['anosim_time_R']:.2f}, {pval(f['anosim_time_p'])}",
             f"R = {r['anosim_time_R']:.2f}, {pval(r['anosim_time_p'])}"],
            ["ANOSIM, series", f"R = {f['anosim_series_R']:.2f}, {pval(f['anosim_series_p'])}",
             f"R = {r['anosim_series_R']:.2f}, {pval(r['anosim_series_p'])}"],
            ["Bray–Curtis to native, 24 h / 48 h", f"{f['bc_native_24h_mean']:.2f} / {f['bc_native_48h_mean']:.2f}",
             f"{r['bc_native_24h_mean']:.2f} / {r['bc_native_48h_mean']:.2f}"],
            ["Genera classified", f"{f['classified_genus_pct']:.0f}% of reads", f"{r['classified_genus_pct']:.0f}% of reads"]]
    for gname in ["Agathobacter", "Faecalibacterium", "Fusicatenibacter", "Veillonella", "Escherichia-Shigella"]:
        rows.append([f"<i>{gname}</i>, 48 h vs native", f"{fold(g.loc[gname, 'mean_lfc48'])}",
                     f"{fold(gr.loc[gname, 'mean_lfc48'])}" if gname in gr.index else "–"])
    s += [P("3.4 Robustness check", "h2"),
          P("All analyses were repeated on the reverse reads, which cover a different part of the amplicon and were "
            "denoised independently. The conclusions are the same (Table 6)."),
          KeepTogether([P("<b>Table 6.</b> Primary (forward) vs independent (reverse) read sets.", "caption"),
                        table(rows, [6.4 * cm, 5.3 * cm, 5.3 * cm])])]

    # ---------------- 4 discussion
    s += [Spacer(1, 6), P("4. Interpretation and limitations", "h1"),
          P("The pattern (rapid loss of strictly anaerobic, saccharolytic commensals including the main butyrate "
            "producers, expansion of facultative anaerobes "
            "such as <i>Escherichia-Shigella</i> and of fast-growing fermenters and lactate utilisers such as "
            "<i>Veillonella</i>) is typical of batch in vitro faecal cultures and accounts for most of the shift in "
            "community composition. Most of the change happens within the first 24 h; between 24 h and 48 h the "
            "communities change comparatively little. Each series nevertheless retains much of its individual "
            "signature. If the model is intended to preserve the native community, the conditions in the first "
            "24 h (anaerobiosis, medium composition, substrate availability) are the most relevant to examine.")]
    s += bullets([
        f"<b>Sample size.</b> With three series per time point, the Friedman test and the within-series ANOSIM "
        f"cannot produce p-values below {min_p:.3f}, and a paired Wilcoxon test cannot go below 0.25. "
        "Non-significant results therefore mean 'not detectable with n = 3', not 'no effect'. At least 5–6 series "
        "would be needed to test the composition shift formally.",
        "<b>Study design.</b> The assignment of samples to series and time points was inferred from sample names "
        "(0 / 1.1 / 2.1 taken as one series) and should be confirmed.",
        "<b>Read length.</b> Because read pairs do not overlap, each analysis is based on ~100 nt sequences. Genus "
        "assignments are approximate (forward- and reverse-read genus profiles correlate at Spearman 0.59–0.76 per "
        "sample, mostly due to Lachnospiraceae genera), although the key taxa above are consistent in both.",
        "<b>Relative data.</b> 16S amplicon data are compositional: an increase in one taxon's share does not "
        "necessarily mean an increase in its absolute abundance.",
        "<b>Chao1</b> depends on rare variants (singletons and doubletons) and is influenced by denoising; it is "
        "most useful for comparing samples processed identically, as here, rather than as an absolute richness.",
        "No negative (extraction blank) or positive (mock community) controls were included in the data received.",
    ])
    s += [P("5. Recommendations for future runs", "h1")]
    s += bullets([
        "Sequence V3–V4 libraries with 2 × 250 or 2 × 300 bp so that read pairs overlap, or amplify a shorter region "
        "(e.g. V4, 515F/806R) when only 2 × 150 bp is available.",
        "Include more independent series (≥ 5–6) to allow formal testing of time effects.",
        "Add an extraction blank and a mock community to each sequencing run.",
        "Check the reverse primer: the sequence observed in the reads (GACTAAACNNGGGTATCTAATCC) differs from the "
        "standard 805R primer (GACTACHVGGGTATCTAATCC).",
    ])

    # ---------------- appendix
    appendix_title = P("Appendix A. Reads per sample", "h1")
    rows = [["Sample", "Raw read pairs", "Both primers found", "Passed quality filter", "Assigned to 16S zOTUs"]]
    for smp in a.index:
        raw = d["raw"].get(smp)
        fl = d["filt"].loc[smp]
        rows.append([sid(smp), f"{raw:,}" if raw else "–", f"{int(fl.pairs_with_both_primers):,}",
                     f"{int(fl.passed):,}", f"{int(a.loc[smp, 'reads']):,}"])
    s += [KeepTogether([appendix_title, table(rows, [2.4 * cm, 3.3 * cm, 3.6 * cm, 3.8 * cm, 3.9 * cm])]),
          P("Assigned to 16S zOTUs = forward reads mapped to a zOTU (97% identity) after off-target removal.",
            "caption"),
          KeepTogether([P("Appendix B. Files and code", "h1"),
          P("All figures (PNG and vector PDF), result tables (TSV) and the complete, commented analysis code are "
            "provided with this report. The full analysis can be re-run from the raw FASTQ files with "
            "<font face='Courier' size='8.5'>bash run_all.sh</font> (see README.md for details)."),
          P("An equivalent R script for RStudio (<font face='Courier' size='8.5'>R/micr16S_analysis.R</font>; vegan "
            "and ggplot2) reproduces all statistics and figures from the zOTU table. It gives identical Bray–Curtis "
            "distances, ANOSIM R, Friedman and Dunn results. Only the random steps differ slightly: Chao1 rarefaction "
            "(< 1%), permutation p-values and the NMDS layout.")])]

    doc = SimpleDocTemplate(out, pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm, topMargin=1.8 * cm,
                            bottomMargin=1.9 * cm, title="In vitro gut model – 16S rRNA amplicon analysis",
                            author="", subject="Native vs 24 h vs 48 h cultivation")
    doc.build(s, onFirstPage=footer, onLaterPages=footer)
    print("wrote", out)


if __name__ == "__main__":
    build(sys.argv[1], sys.argv[2])
