# In vitro model 16S: native (0 h) vs 24 h vs 48 h

Main figures: `results/forward_V3/` (PNG for slides, PDF for papers).
The PDF report for sharing is `share/micr16S_report.pdf`. An **R version** of all statistics and figures is in `R/` (see "R version" below).

| File | What it shows |
|---|---|
| `fig1_nmds_anosim` | NMDS of Bray–Curtis dissimilarities and ANOSIM (3 groups: native, 24 h, 48 h) |
| `fig2_chao1_friedman` | Chao1 richness: Friedman test, then Dunn's post-hoc test with Bonferroni correction |
| `fig3_bray_curtis_to_native` | How far each cultivated sample moved from its own native sample |
| `fig4_genus_composition` | Stacked bars: top 8 genera per sample |
| `fig5_genus_heatmap` | Top 25 genera (% per sample), sorted from most enriched to most depleted after 48 h |
| `stats_summary.txt` | All test statistics in one place |
| `taxonomy_summary.txt` | Classification rates, phylum composition, genera that change in all 3 series |
| `*.tsv` | zOTU table, Chao1 per sample, Bray–Curtis matrix, NMDS coordinates, post-hoc table, taxonomy per zOTU, genus and phylum relative abundance, change vs native per genus |

`results/reverse_V4/` repeats everything on the reverse reads, as an independent check.

## Sample design (inferred from file names, please confirm)

| Series | Native (0 h) | 24 h | 48 h |
|---|---|---|---|
| A | micr_0 | micr_1.1 | micr_2.1 |
| 9 | micr_9.0 | micr_9.1 | micr_9.2 |
| 10 | micr_10.0 | micr_10.1 | micr_10.2 |

Series is used as the block (repeated-measures) factor in the Friedman test and in the restricted ANOSIM.

## Results (forward reads, V3)

**Composition changes strongly in the first 24 h, then mostly stabilises.**
- Bray–Curtis dissimilarity to the series' own native sample:
  - after 24 h: 0.51–0.64 (mean 0.58)
  - after 48 h: 0.61–0.67 (mean 0.64)
- 24 h vs 48 h within a series: only 0.22–0.31.
- For scale, native samples of *different* series differ by 0.59–0.74 (mean 0.66). So 24 h of cultivation shifts a community about as much as switching to a different series' inoculum.

**Samples group by series more than by time point.**
- ANOSIM by time point: R = 0.19, p = 0.18 with 9,999 free permutations; p = 0.083 with permutations restricted within series (exact, 216).
- ANOSIM by series: R = 0.74, p = 0.003.
- NMDS stress = 0.099 (good fit).
- In the NMDS, all three series move in the same general direction from native to cultivated. Each series still keeps its own identity.

**Richness (Chao1) does not change consistently.**

| Series | Native | 24 h | 48 h |
|---|---|---|---|
| A | 316 | 326 | 339 |
| 9 | 532 | 442 | 389 |
| 10 | 492 | 476 | 450 |

Values are rarefied to 49,878 reads and averaged over 1,000 rarefactions.
- Friedman χ²(2) = 0.67: asymptotic p = 0.72, exact p = 0.94.
- Dunn's post-hoc, Bonferroni-adjusted: p = 1.00 for all three pairs.
- Series 9 and 10 lose richness over time (−27% and −9% by 48 h). Series A gains slightly (+7%).

**Which taxa drive the shift** (figures 4 and 5)

Reads classified: 99% to family level, 81% to genus level.

Changes that happen in all 3 series and in both read sets:
- **Dominant obligate anaerobes collapse**, including the major butyrate producers *Agathobacter* and *Faecalibacterium*.
  - *Agathobacter*: 9.0% → 0.1% (÷25)
  - *Fusicatenibacter*: 3.1% → 0.2% (÷15)
  - *Faecalibacterium*: 12.7% → 1.7% (÷7.5)
  - Together they fall from about 25% of the native community to about 2% at 48 h (means across series).
- **Fast-growing taxa bloom.**
  - *Veillonella* (lactate utiliser): 0.1% → 7.5% (×39)
  - *Escherichia-Shigella* (facultative anaerobe): 0.05% → 3.1% (×22)

Changes in only some series:
- *Segatella* (formerly *Prevotella copri* group) makes up 31% of native sample 10.0 and drops to 0.2% at 48 h.
- *Megamonas* expands in Series 10 (5.9% → 26%).
- *Clostridium* blooms in Series A and 9.
- Pseudomonadota rise in Series 9 (1.8% → 12%).

This is the usual signature of batch in vitro faecal culture. Oxygen- and substrate-sensitive obligate anaerobes (including the main butyrate producers) are lost within the first 24 h, while facultative and fast-growing fermenters take over. It explains most of the Bray–Curtis shift above. If the model is meant to preserve the native community, conditions in the first 24 h (anaerobiosis, medium) are where to look.

The fold changes are descriptive: with n = 3, no formal differential-abundance test is meaningful.

The reverse reads give the same conclusions:
- Chao1: no significant change (Friedman χ²(2) = 2.67, p = 0.26). Two pairs of samples have practically equal richness here (Series A and Series 10, native vs 24 h), so this test is sensitive to tiny differences.
- ANOSIM by time: R = 0.20, p = 0.13 (restricted p = 0.083).
- ANOSIM by series: R = 0.54, p = 0.021.
- Mean Bray–Curtis to native: 0.58 at 24 h, 0.63 at 48 h.

### Statistical power: read before interpreting p-values

There are only 3 series per time point, so tests have a floor on how small p can be:
- **Friedman and the restricted ANOSIM:** the smallest p achievable is **0.028**, and only when all three series change in exactly the same direction.
- **Paired Wilcoxon:** with n = 3 its p can never go below 0.25. It is reported only as a sensitivity check, in `stats_summary.txt`.

Non-significant here means "not detectable with n = 3", not "no effect". The Bray–Curtis shift after cultivation is large and consistent in all three series. More series (at least 5–6) would be needed to test it formally.

## Methods

1. **Library and read structure.**
   - Amplicon: V3–V4, primers 341F (`CCTACGGGNGGCWGCAG`) and a reverse primer that appears in the reads as `GACTAAACNNGGGTATCTAATCC` (805R family), with Nextera overhangs.
   - Sequencing: DNBSEQ, paired-end 2×150.
   - The insert (~420 bp) is longer than two 150-nt reads combined, so **pairs do not overlap and cannot be merged**.
   - Orientation is mixed: in about half the pairs the forward primer is on R1, in the other half on R2.
2. **Primer trimming** (`01_trim_primers.sh`).
   - cutadapt 5.2, 15% error rate.
   - Run in both orientations; only pairs with both primers found are kept.
   - Every output pair is then oriented with the forward read first.
3. **Quality filtering** (`02_filter_join.py`).
   - Forward read truncated to 100 nt, reverse read to 93 nt.
   - Pairs removed if either read has expected errors > 1 or contains an N.
   - 66,000–424,000 clean pairs remained per sample (`results/read_filtering_stats.tsv`).
4. **Denoising** (`03_zotus.sh`, vsearch 2.32).
   - UNOISE3 (minsize 8, α = 2), then de novo chimera removal with uchime3.
   - All reads were mapped back to zOTUs at 97% identity to build the table.
   - Each read half was denoised separately. Joining the two halves end to end produced 2,855 "variants" built from only 583 distinct forward halves and 407 distinct reverse halves. That is the signature of PCR chimeras that break in the unsequenced middle of the amplicon, which chimera checking cannot detect.
   - **Primary dataset:** forward reads (V3), 663 zOTUs. **Check dataset:** reverse reads.
5. **Off-target removal.** zOTUs containing adapter or opposite-primer sequence were removed: short non-specific products, 7.9% of forward reads.
6. **Statistics** (`04_diversity_stats.py`, scikit-bio 0.7, SciPy, scikit-learn).
   - Bray–Curtis dissimilarity on relative abundances. A rarefied version gives the same ANOSIM result (R = 0.19, p = 0.18).
   - NMDS: non-metric MDS, best of 200 random starts, Kruskal stress-1.
   - ANOSIM: 9,999 permutations, plus an exact test with permutations restricted within series.
   - Chao1: bias-corrected, mean of 1,000 rarefactions to the shallowest sample.
   - Friedman test: asymptotic and exact p, blocks = series.
   - Post-hoc: Dunn's test on Friedman mean ranks, Bonferroni-adjusted (Holm also given). This is the same procedure as GraphPad Prism's "Friedman + Dunn's multiple comparisons".
7. **Taxonomy** (`05a_classify.sh`, `05_taxonomy.py`).
   - vsearch SINTAX, confidence cutoff 0.8.
   - Reference: SILVA 138.2 nr99 (the DADA2 "toGenus" training set, Zenodo record 14169026, MD5-verified).
   - When a genus isn't assigned confidently, the lowest assigned rank is shown, e.g. "Lachnospiraceae (unclassified)".
   - Fold changes are per series, 48 h (or 24 h) vs native, with a 0.01% pseudocount.
   - Genus calls from 93–100 nt reads are approximate. Forward- and reverse-read genus profiles correlate at Spearman 0.59–0.76 per sample, mostly because Lachnospiraceae genera are split differently. The headline taxa above are consistent in both read sets.

## Code guide

The pipeline is written in bash (running cutadapt and vsearch) and Python. Each script has a header explaining what it does, and the statistics are commented line by line.

| Step | Script | What it does | Main outputs |
|---|---|---|---|
| 1 | `01_trim_primers.sh` | Finds both primers in every read pair, removes adapter + primer, orients pairs (forward read first) | `work/trim/*.fq.gz` |
| 2 | `02_filter_join.py` | Truncates reads to 100 / 93 nt, drops pairs with expected errors > 1 | `work/all_joined.fa`, `results/read_filtering_stats.tsv` |
| 3 | `03_zotus.sh` | UNOISE3 denoising, chimera removal, read mapping (run separately on forward and reverse halves) | `results/*/zotus.fa`, `zotu_table.tsv` |
| 4 | `04_diversity_stats.py` | Off-target removal; Chao1 + Friedman + Dunn; Bray–Curtis, NMDS, ANOSIM; figures 1–3 | `fig1–3`, `stats_summary.txt`, `key_stats.json`, TSV tables |
| 5a | `05a_classify.sh` | Downloads SILVA 138.2 (MD5-checked) and classifies zOTUs with SINTAX | `results/*/sintax.tsv` |
| 5 | `05_taxonomy.py` | Genus/phylum tables, fold changes vs native, figures 4–5 | `fig4–5`, `taxonomy_summary.txt`, TSV tables |
| 6 | `06_make_report.py` | Builds the PDF report; every number is read from the files above | `share/micr16S_report.pdf` |
| R | `R/micr16S_analysis.R` | R version of steps 4–5: all statistics and figures 1–5 (vegan + ggplot2) | `results_R/*/` |

`run_all.sh` runs steps 1–6 in order. `requirements.txt` lists the Python packages.

Re-run everything with `bash run_all.sh`. It needs `brew install vsearch`; Python packages install automatically into `.venv`.

## R version

`R/micr16S_analysis.R` is one commented script for RStudio. It is the R equivalent of steps 4 and 5: off-target removal, Chao1 + Friedman + Dunn (Bonferroni/Holm), Bray–Curtis, NMDS, ANOSIM and taxonomy. It saves all 5 figures, the tables and `stats_summary.txt`. It starts from the zOTU table and taxonomy that steps 1–3 and 5a produce, because primer trimming and denoising use command-line tools (cutadapt, vsearch).

To run it:
- **RStudio:** Session › Set Working Directory › choose the `analysis` folder, open the script, click **Source**.
- **Terminal** (from `analysis/`): `Rscript R/micr16S_analysis.R results/forward_V3 results_R/forward_V3`
- **Packages:** `install.packages(c("vegan", "ggplot2"))`. Tested with R 4.6.2, vegan 2.7.8, ggplot2 4.0.4.

How the R and Python versions compare:
- **Identical:** Bray–Curtis distances, ANOSIM R, the exact within-series ANOSIM p, Friedman χ² and p, Dunn post-hoc p-values, and the genera that change in all series.
- **Slightly different, because these steps are random:**
  - Chao1 (within 0.6%, different random rarefactions)
  - ANOSIM permutation p-values (e.g. 0.184 vs 0.188)
  - NMDS layout and stress (0.099 vs 0.092; vegan's metaMDS uses a different optimiser, and the plot may be mirrored)

If installing ggplot2 on a Mac fails with `'algorithm' file not found`, the Xcode Command Line Tools are incomplete. Reinstall them (`sudo rm -rf /Library/Developer/CommandLineTools && xcode-select --install`), or use the binary R installer from CRAN, which installs prebuilt packages.

## Notes for future runs
- For V3–V4, sequence PE250 or PE300 so reads overlap, or use a shorter region (e.g. V4, 515F/806R) if PE150 is the only option. Merged reads give longer, chimera-checkable sequences.
- The reverse primer seen in the reads differs from standard 805R (`GACTACHVGGGTATCTAATCC`). It may be worth checking the primer order sheet.
- `refdb/` holds the downloaded SILVA file (144 MB). The unpacked SINTAX database (~670 MB) is rebuilt automatically when `05a_classify.sh` runs.
