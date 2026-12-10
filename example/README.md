# LoopBin example — DLD-1 (GSE178593), reproducing Fig 1D

This runs LoopBin end-to-end on the published DLD-1 data and produces the per-cluster
**Micro-C + CUT&Tag** average plots (`all_clusters.pdf`) that correspond to **Fig 1D** of the paper.

## Layout
```
example/
  scripts/
    0_download_GSE178593.sh   # download the bigWigs + Micro-C mcools from NCBI GEO
    1_run_pipeline.sh         # end-to-end: 8kb mcool -> preprocess -> ... -> train -> cluster
  references/hg38/            # hg38 chrom.sizes (optional override; the pipeline derives chroms from the mcool)
  example_data/              # (gitignored) the downloaded data + your loop .bedpe go here
  run_output/                # (gitignored) all pipeline outputs
```

## 1. Environment
```bash
conda env create -f ../loopbin.yml   # from the repo root: conda env create -f loopbin.yml
conda activate loopbin
```

## 2. Download the data
```bash
bash scripts/0_download_GSE178593.sh
```
Downloads **14 CUT&Tag bigWig tracks** (CTCF, SMC1A, H3K27ac, H3K27me3 — Ctrl + Aux/degron) and the
**2 merged-replicate Micro-C `.mcool`** matrices (`GSM5394172_control…`, `GSM5394173_degron…`) into
`example_data/`. Source: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178593>.
> Inside mainland China the direct NCBI download can stall — use a proxy (a `…_proxy.sh` variant) there.

## 3. Supply the loop calls (not redistributed here)
Place the two loop-anchor files in `example_data/`:
```
example_data/control_loops_labeled.bedpe
example_data/degron_loops_labeled.bedpe
```
These are the paper's loop calls — loops identified at **5 kb + 10 kb** (HiCCUPS / cooltools / mustache,
merged with pgltools), one BEDPE per condition (`chr1 s1 e1 chr2 s2 e2 …`).

## 4. Run the pipeline
```bash
bash scripts/1_run_pipeline.sh
```
Steps: (0) build a balanced **8 kb** mcool (LoopBin requires `/resolutions/8000`) → (1) preprocess bigWigs →
(2) process → (3) normalize/merge control+degron → (4) pretrain AE → (5) train VaDE (`num=7`, `ep=2000`) →
(6) cluster. **Output:** `run_output/05_cluster/{control,degron}/all_clusters.pdf`.

## ⚠️ Seeds & reproducibility — read this
LoopBin clustering is **stochastic**. VaDE has many local optima, and the **punctate** active marks
(CTCF / SMC1A / H3K27ac) are a *weak* attractor versus the **broad** H3K27me3, so the **active** loop
classes only resolve on some runs. Training is also **non-deterministic** (`TF_DETERMINISTIC_OPS` off and
the pretrain AE is unseeded), so even a fixed seed does not reproduce a result exactly.

**Performance of different seeds** (our 6-seed sweep at `num=7, ep=2000`):

| seed | result |
|---|---|
| **1** | **clean** — 2 active + 1 repressive + 3 lonely, no straggler ✅ (used for the Fig-1D reproduction) |
| 2 | clean — 1 large active + 2 repressive + lonely ✅ |
| 3 | clean — 2 active + 1 repressive + lonely ✅ |
| 4 | degenerate — 7 clusters, 3 tiny stragglers (incl. a ~40-loop noise cluster) ✗ |
| 5 | degenerate — active collapsed to a ~0.2 % straggler ✗ |
| 73 | mixed — active resolved (~14 %) but with a ~0.5 % straggler |

→ **~3 of 6 draws are clean.** The pipeline defaults to `LOOPBIN_SEED=1`, but **run a few seeds and keep a
clean draw** — one with **no cluster < ~2 %** and **all three axes** (active / repressive / lonely) present:
```bash
for s in 1 2 3 4 5; do LOOPBIN_SEED=$s bash scripts/1_run_pipeline.sh; done
```
A robust fix (per-channel normalization so the punctate active marks compete, + optional determinism) is planned.

## Notes
- The pipeline derives the chromosome set directly from the mcool (chr1–22, X). `references/hg38/` is an
  optional override (set `REF_SIZES` in `1_run_pipeline.sh`).
- Knobs are env-overridable: `NCLUST`, `EPOCHS`, `NCPU`, `LOOPBIN_SEED`.

---

# mESC seed sweep, consensus clustering & downstream analysis

The scripts below are a separate example from the DLD-1 walkthrough above: a mouse ESC (mm10)
seed sweep used for the paper's consensus-clustering and chromatin-state figures. They all live in
`scripts/` alongside the DLD-1 ones.

## Consensus across a seed sweep — `scripts/consensus_*.py`

Because a single VaDE run is seed-sensitive (see "Reproducibility" in the main [README](../README.md)),
`scripts/` ships two helpers that combine several fixed-seed runs into one **consensus** partition.
Neither retrains anything: both read only the `labels.npy` each seed run wrote.

```
run_seedsweep/
├── 02_process/           # the shared input matrix (merged_log_data.npy) — one copy for all seeds
├── seed1/ … seed5/       # one `loopbin train` run each: labels.npy, all_clusters.pdf, pie.pdf, …
├── consensus/            # consensus at k = the modal per-seed k
└── consensus_numselect/  # consensus at a data-driven k*
```

```bash
# k fixed to the modal per-seed k
python scripts/consensus_cluster.py   <sweep_dir> CTCF,H3K27ac,H3K27me3,H3K4me3

# k chosen from the data;  args: <sweep_dir> <marks> <seeds> [out_subdir] [n_sub] [kmin] [kmax]
python scripts/consensus_numselect.py <sweep_dir> CTCF,H3K27ac,H3K27me3,H3K4me3 1,2,3,4,5
```

**How `consensus_numselect/all_clusters.pdf` relates to `seed1…seed5/all_clusters.pdf`** — it is not a
further run; it is the five seed runs, post-processed:

1. load `seed<N>/labels.npy` for the listed seeds — and nothing else (not the model weights, `prob.npy`
   or `recon.npy`);
2. build the **co-association matrix** on a subsample (`n_sub`, default 8000 loops): `C[i,j]` = fraction
   of the seeds that put loops *i* and *j* in the same cluster;
3. **choose k** — average-linkage agglomerative clustering of `1 − C` for k = `kmin`..`kmax`
   (default 2..12), keeping the k with the best silhouette (PAC breaks ties); the scan is plotted to
   `k_selection.pdf`. `LOOPBIN_FORCE_K=<k>` overrides the choice;
4. take one **medoid** loop per consensus cluster and assign *every* loop to the medoid it co-clusters
   with most often across seeds → `labels.npy` plus `loop_confidence.npy` (that co-association fraction,
   per loop);
5. re-plot with the **same** `02_process/merged_log_data.npy` and the same `plot_all_clusters` a single
   run uses — only the label vector differs.

So `seedN/all_clusters.pdf` shows the clusters of *one* run (whose realized k varies across seeds), while
`consensus_numselect/all_clusters.pdf` shows the same loops and the same signal regrouped into the
partitions that are reproducible across the whole sweep.

`consensus_summary.txt` reports the selected k*, the cluster sizes, the confidence distribution, the
baseline pairwise-seed ARI and each seed's ARI **against the consensus**. Read that last line: if one
seed scores far higher than the others, the consensus is largely that seed rather than a balanced merge.

Other knobs: `LOOPBIN_MERGE_MIN_FRAC=<frac>` drops consensus clusters smaller than `frac` and reassigns
their loops to the nearest kept medoid. Companion plots for a sweep: `plot_pairwise_nmi.py` and
`plot_shared_loops_heatmap.py`.

## Per-cluster downstream analysis

Once a run (or a consensus) has assigned every loop a cluster, `scripts/` provides the
per-cluster views. All three take a **labels dir** — `seedN/`, `consensus/`, `consensus_numselect/`
— so nothing is specific to one clustering.

### Loops of each cluster as BED-PE

```bash
python scripts/labels_to_bedpe.py <labels_dir> [loops.bedpe] [min_conf]
```

Pastes `labels.npy[i]` (and `loop_confidence.npy[i]`, when present) onto line *i* of
`02_process/loop_file_analysis.bedpe` — the same row correspondence `loopbin cluster` uses for
`labels_loops.bedpe` — and splits by label into `<labels_dir>/bedpe/cluster_<k>.bedpe`, plus
`all_loops_labeled.bedpe`. A `min_conf` above 0 also writes `low_confidence.bedpe` with the loops
it excluded. Coordinates are the binned anchors in pipeline row order; `sort -k1,1 -k2,2n` first
if a downstream tool needs sorted input.

### Chromatin state of each cluster's anchors

Characterises the clusters against an annotation the model never saw — the Ernst-lab mouse
**full-stack ChromHMM** model (mm10, 100 states, 200 bp bins,
[github.com/ernstlab/mouse_fullStack_annotations](https://github.com/ernstlab/mouse_fullStack_annotations)).

```bash
# 0. annotation -> references/mm10_chromstates/  (verifies the 200 bp binning)
bash references/0_download_chrom_states.sh

# 1. one state per distinct anchor locus, plus a matched genome background   (~1 min)
python scripts/anchor_chrom_states.py <sweep_dir> references/mm10_chromstates

# 2. per-cluster composition figures
python scripts/plot_cluster_states.py <labels_dir> references/mm10_chromstates [rule]
```

**How an anchor gets a state.** An anchor is one bin wide (5 kb in the mESC example) and a
full-stack segment is a run of 200 bp bins, so an anchor typically spans ~10-25 segments. The
anchor takes the class covering the most base pairs of it, ties breaking on the lowest state id.
Two rules are computed from the same overlaps and both stored in `anchor_states.tsv`:

| `rule` | winner | why |
|---|---|---|
| `state` (default) | the single 100-state class with the largest overlap | the literal max-overlap rule |
| `group` | the state GROUP with the largest total overlap, summed over its states | the top *state* holds only ~a third of a 5 kb anchor, so aggregating first is more stable |

The two agree on the group for ~76 % of anchors in the mESC run; run both and check the
conclusions hold. Figures are plotted at the ~16-group level (Prom, Enh, Tx, ReprPC, Quies, …)
with the official ChromHMM colours — 100 slices is not a readable pie.

**Anchors are a set.** A locus used by several loops of one cluster counts once, so a hub anchor
does not inflate its state. A locus used by loops in *different* clusters appears in each of their
sets; `chrom_states_summary.txt` reports how many.

**Joining on the mnemonic, not the number.** The BED segment names are `<id>_<mnemonic>`
(`98_mTSS1`), and the `state` column of `state_annotation_processed.tsv` is a *different*
numbering (TSV state 98 is `mEnhA17`). `anchor_chrom_states.py` joins on the mnemonic and aborts
if any segment state is unmatched.

Outputs, in `<labels_dir>/chrom_states/` (`chrom_states_grouprule/` for `rule=group`):

| file | content |
|---|---|
| `cluster_state_counts.tsv` | cluster × group: n_anchors, %, background %, log2 obs/exp |
| `states_histogram.pdf/.png` | one panel per cluster, % of the cluster's anchors per group |
| `states_pie.pdf/.png` | the same composition as pies, groups under 1 % merged |
| `states_enrichment_log2.pdf/.png` | log2(cluster % / background %) — without it every pie is just dominated by Quies |
| `chrom_states_summary.txt` | anchor counts, shared loci, top enriched/depleted groups |

The background is every 5 kb window of chr1-19,chrX put through the same max-overlap rule
(`references/mm10_chromstates/genome_5kb_window_groups.tsv`), so observed and expected are
computed identically. Note the full-stack model is deliberately **cell-type agnostic** — one
annotation stacked over 901 mouse datasets — so it says what kind of element a locus generally is,
not what it is doing in the cell type being clustered.

### The mESC-specific annotation of Hsieh et al. 2020 (Fig 3E)

The full-stack model above is cell-type agnostic. For an mESC-specific alternative — the one Hsieh
et al. (*Mol Cell* 2020) use in Figure 3E — run:

```bash
bash references/0_prepare_hsieh_fig3E_states.sh
python scripts/anchor_chrom_states.py <sweep_dir> references/mESC_chromHMM_wei12 \
       references/mm10.main.chrom.sizes chrom_states_wei12
python scripts/plot_cluster_states.py <labels_dir> references/mESC_chromHMM_wei12 \
       state <sweep_dir>/chrom_states_wei12 chrom_states_hsieh_fig3E_all12
LOOPBIN_STATES_EXCLUDE=Intergenic \
python scripts/plot_cluster_states.py <labels_dir> references/mESC_chromHMM_wei12 \
       state <sweep_dir>/chrom_states_wei12 chrom_states_hsieh_fig3E
```

**Provenance** — the attribution is indirect, so the chain is worth recording. Hsieh's Fig S3F
legend: "The 11 ChromHMM states in mESCs were identified from (Pintacuda et al., 2017)". That
paper's STAR Methods in turn names the source by URL: "the pre-defined ChromHMM state
(https://github.com/guifengwei/ChromHMM_mESC_mm10) across chr2 and chr3 was used". The repo
(Guifeng Wei, Dec 2015) is ChromHMM on ENCODE E14 mESC ChIP-seq (H3K4me1/me3, H3K27me3, H3K27ac,
H3K9me3, H3K9ac, H3K36me3, CTCF, Nanog, Oct4), mm10, 200 bp bins, a **12**-state model.
(The main text's "(Ernst and Kellis, 2012)" is the ChromHMM *software* paper, not a state source.)

**Which repo file** — the repo ships the same segmentation twice, and only one of them is usable
here. Verified: 431,899 rows in both, identical intervals row for row, state labels 1:1.

| file | cols | state column | used |
|---|---|---|---|
| `mESC_E14_12_dense.annotated.bed.gz` | 9 | `2_Intergenic` + `itemRgb` colour | **yes** |
| `mESC_E14_12_segments.bed.gz` | 4 | `E2` | no — kept only as the raw ChromHMM output |

`segments.bed` is ChromHMM's raw output, whose states are anonymous `E1..E12`; `dense.bed` is the
browser track, and `.annotated` is Wei's addition of a **name and colour** per state. Both the
Fig-3E label mapping and the figure palette come from those names/colours, so the prep script
reads the dense file (`0_prepare_hsieh_fig3E_states.sh`, `zcat "$DENSE"`) and derives
`mESC_chromHMM_wei12/segments.sorted.bed` from it. That derived file is what
`anchor_chrom_states.py` intersects the anchors against.

Hsieh's Fig 3E shows **11** of those 12. The prep script maps them and records the mapping in
`mESC_chromHMM_wei12/annotation.tsv`:

| Wei state | Fig 3E label | | Wei state | Fig 3E label |
|---|---|---|---|---|
| `1_Insulator` | Insulator | | `7_ActivePromoter` | Active promoter |
| `3_Heterochromatin` | Heterochromatin | | `8_StrongEnhancer` | Strong Enhancer |
| `4_Enhancer` | Enhancer | | `10_TranscriptionElongation` | Elongation |
| `5_RepressedChromatin` | Repressive | | `11_WeakEnhancer` | Weak Enhancer |
| `6_BivalentChromatin` | Bivalent promoter | | `12_LowSignal/RepetitiveElements` | Repeats |
| `9_TranscriptionTransition` | **Weak promoter** (inferred) | | `2_Intergenic` | **not shown in Fig 3E** |

Ten map by name. `9_TranscriptionTransition` → "Weak promoter" is inferred by elimination — it is
the only state left, and Intergenic (76 % of the genome) cannot be a promoter class. `Repeats` is
40 kb genome-wide (42 segments), so it is absent from the plots for lack of any anchor; Hsieh
likewise print "Repeats (not shown)".

**Two output sets, on purpose.** `chrom_states_hsieh_fig3E_all12/` keeps Intergenic — the honest
denominator. `chrom_states_hsieh_fig3E/` drops it and renormalises to the Fig-3E vocabulary; the
panel titles then carry the retained fraction (`1389 of 6918 anchor loci = 20 %`), because the
excluded share differs hugely between clusters and the renormalised pies must not be read as
covering the whole cluster.

**This annotation fits 5 kb anchors far better than the 100-state model**: the winning state
covers a median 80 % of an anchor (vs 32 %), and only 1.8 % of anchors need a tie-break (vs 13.5 %).
Twelve broad mESC states are simply a better match to a 5 kb window than 100 fine-grained
universal ones.
