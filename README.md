# Can nine double mutants improve SH3 stability?

Given two preselected positions and nine picks from 361 double substitutions,
how often would we have improved on wild type, how good was the best pick,
and how soon did we find the most stable measured double mutant?

## Engineering results (FAMSA, 52 position pairs)

| Ranking | Mean number better than WT out of 9 | At least one ≥+0.5 | Mean best of 9 vs WT | Best of 361 in first 9 | Median rank of best |
|---|---:|---:|---:|---:|---:|
| ThermoMPNN-D epistatic ΔΔG | 2.04 | 17/52 | +0.062 | 27/52 | 8 |
| ThermoMPNN-D additive ΔΔG | 1.56 | 11/52 | −0.130 | 16/52 | 13.5 |
| tmol minimized energy | 0.83 | 9/52 | −0.269 | 6/52 | 86.5 |
| GREMLIN coupling | 0.69 | 9/52 | −0.321 | 9/52 | 164 |
| Random without replacement (expected) | 0.25 | 7.2% | −1.103 | 2.5% | 181 |

Each pair gets nine picks and equal weight. Improvement is the measured
Fig. 4 `dG` minus the WT cell **in the same matrix**, in kcal/mol. The
+0.5 threshold is descriptive, not a test of statistical significance.
Only 33/52 pairs have any measured improvement and only 24/52 reach +0.5.
ThermoMPNN-D's epistatic predictions found at least one improvement in
25/52 pairs and reached +0.5 in 17/24 where possible. The best of nine
excludes WT, so it can be worse than WT. Even recovering the best of 361
does not imply stabilization.

These are retrospective results, **not held-out success rates**. The public
ThermoMPNN-D training list covers 20/24 constructs (47/52 pairs), and
the measurements have finite precision. The best measured variant need
not be the true optimum. Repeated constructs and aligned pairs also limit
generalization.

Stage 07 ranks lower predicted ΔΔG or lower minimized double-mutant energy
first, without removing single-site effects. GREMLIN here is the centered
pair coupling, not a full sequence score. The random baseline averages
uniform nine-member samples analytically. With stages 00–06 cached, run
`./run.sh --full --stage 07` to regenerate `results/famsa_full/engineering.csv`,
including coupling-only controls for both structural models.

## Separate question: can the models predict coupling?

> Given two experimentally selected positions, does evolutionary
> coupling predict **which amino-acid combinations** belong there — and does it
> do so better than a structure-based ΔΔG model?

Contact prediction asks which positions are close. Here the positions are
given. We ask whether, for example, glycine at one position is unusually
favorable with phenylalanine at the other, beyond their individual effects.

Three predictors of the same quantity are scored on **exactly the same cells**
of 52 complete, experimentally measured 20×20 coupling matrices:

| arm | predictor | input |
|---|---|---|
| MSA | **GREMLIN** coupling `w[i,a,j,b]`, via [EvoGuide](https://github.com/nebiolabs/EvoGuide) | a multiple-sequence alignment, no structure |
| neural | **ThermoMPNN-D** additive − epistatic ΔΔG | an AlphaFold model |
| energy-based | **tmol** Rosetta beta_nov2016 energy cycle | the same AlphaFold model |

The measurements come from Tsuboyama et al. 2023, who reported complete 20×20
double-mutant matrices in **ΔG (kcal/mol)** and published the thermodynamic
coupling directly. This tests folding stability rather than a fitness proxy.

---

## Expanded benchmark (FAMSA, default)

The 52 matrices span 24 constructs but only **21 distinct aligned position
pairs**. Each contributes 361 double substitutions (18,772 total). Stage 06
reports matrix-, construct- and aligned-pair summaries. These are different
weightings of dependent observations, not three independent tests.

To distinguish alignment changes from changes in sampling, `strata.csv`
reports the original 17 matrices rescored with FAMSA, the additional 35,
and all 52. Compare the first subset with the historical Pfam run to assess
the alignment change. The original result below is **not** a result for
all 52 matrices.

| Predictor | Mean ρ, original 17 | Mean ρ, additional 35 | Mean ρ, all 52 | Median ρ, all 52 | Positive ρ | Top-9 gain | Top-36 gain |
|---|---:|---:|---:|---:|---:|---:|---:|
| GREMLIN | 0.136 | 0.034 | 0.067 | 0.048 | 38/52 | 0.163 | 0.072 |
| Rosetta/tmol | 0.079 | 0.068 | 0.072 | 0.066 | 48/52 | 0.053 | 0.049 |
| ThermoMPNN-D | 0.049 | −0.007 | 0.011 | 0.017 | 30/52 | 0.003 | 0.004 |

**The original GREMLIN advantage in mean rank correlation does not persist
on the expanded set.** GREMLIN still leads on the same 17 matrices with
FAMSA, but tmol leads on the additional 35. The mean GREMLIN-minus-tmol
difference changes with weighting: −0.004 by matrix (paired Wilcoxon
p = 0.709), −0.027 by construct (p = 0.241), and +0.018 by aligned pair
(p = 0.412). These exploratory comparisons establish neither a clear
overall winner nor equivalence.

**GREMLIN has the largest observed top-9 gain.** Gains are mean experimental
coupling in kcal/mol above the within-matrix average for the highest-ranked
9 or 36 of 361 cells, averaged across matrices. They measure enrichment,
not absolute folding stability. The cross-fitted GREMLIN + tmol combination
has the highest mean ρ (0.086) but lower top-9 gain than GREMLIN alone
(0.108 versus 0.163). This is an exploratory result within SH3, not an
independent family-level validation.

The two tmol seeds gave Pearson correlations of 0.997–0.999 across the
four 2M0Y matrices. This checks repeatability on one construct, not accuracy.

The public ThermoMPNN-D training metadata lists 20 of 24 constructs and
the double-mutant training table contains 4,436 of 18,772 substitutions.
This is not proof of exposure by a particular checkpoint. To repeat the
overlap audit, use the optional commands below with `RESULTS_DIR` set to
`$ROOT/results/famsa_full` after sourcing `env.sh`.

## Historical result (Pfam only)

Stage 06 reanalysis of the full cached predictions: 17 matrices × 361 double
substitutions. Each ρ ranks the cells within one matrix after double-centering.

| predictor | median ρ | mean ρ | positive |
|---|---:|---:|---:|
| GREMLIN | +0.100 | +0.128 | 16/17 |
| Rosetta/tmol | +0.064 | +0.081 | 17/17 |
| ThermoMPNN-D | +0.023 | +0.049 | 12/17 |

**GREMLIN leads on average, but all three correlations are weak.** The
17 matrices share seven domains and only ten distinct aligned position pairs.
Repeated aligned pairs reuse a GREMLIN block. Stage 06 averages paired
differences within each group, then gives each group equal weight:

| unit | GREMLIN − tmol, mean Δρ (p) | GREMLIN − ThermoMPNN-D, mean Δρ (p) |
|---|---:|---:|
| 17 matrices | +0.048 (0.0448) | +0.079 (0.0348) |
| 7 domains | +0.035 (0.0312) | +0.075 (0.0781) |
| 10 aligned pairs | +0.034 (0.105) | +0.077 (0.084) |

These two-sided Wilcoxon signed-rank tests are exploratory, not corrected
for multiple testing. Neither grouping removes all dependencies. The results
compare these protocols in one family, not what any structure could reveal.

Single-mutant controls gave median ρ = −0.741 over 34 ThermoMPNN profiles
and −0.440 over 32 tmol profiles. GREMLIN was not tested on single mutants.
Stage 07 found median ρ of +0.087 for tmol and +0.135 for GREMLIN on the
least-strained half of each matrix. The median partial correlation for
GREMLIN controlling for charge was +0.099.

### What this repository reproduces, and what it does not

For historical comparison **only**, `legacy_comparison.csv` uses the §3j
conventions: center the measurement and GREMLIN over 20×20, leave the
structural predictions uncentered and use epistatic minus additive for
ThermoMPNN-D. The following comparisons refer to that legacy analysis.

- The **GREMLIN** arm reproduces the published per-pair values to within
  **|Δρ| ≤ 0.0003** across all 17 pairs (worst: 1YP5 S37-T52, +0.1162 here
  against +0.1159 published). This is the load-bearing check, because the
  published run imported EvoGuide's internals while this one goes through the
  released `evoguide-coevo` command line.
- The **ThermoMPNN** arm is **identical**, |Δρ| = 0.0000 on every pair: same
  weights, same structures. The published run used a packaging fork; this one
  pins upstream Kuhlman-Lab and gets the same ddG values to full precision.
- The **tmol** arm **does not match, by design.** §3j used tmol 0.3.0 and
  built mutants with PyMOL's mutagenesis wizard at the lowest-strain rotamer.
  This repository uses tmol 1.1.0 and tmol's own packer (`mutate_to_sequence`),
  which drops the PyMOL dependency but is a *different protocol* — and a
  stochastic one, where PyMOL's was deterministic. It lands in the same place:
  median ρ **+0.060** against the published +0.055, 15/17 positive against
  14/17, p = 1.5 × 10⁻⁴ against 0.0013. Individual pairs move more than the
  median does (largest per-pair shift 0.163), which is what a changed
  side-chain-placement protocol should look like.

`scripts/compare_to_published.py` prints all three diffs against
`reference/expected_published.csv` at the end of `./run.sh --pfam --full`.

---

## Requirements

- **Apptainer** 1.3 or newer. Three images are built from the definitions in
  `containers/`; nothing is installed on the host.
- **An NVIDIA GPU**, compute capability 7.5 or newer, with a CUDA 12 driver.
  Both GPU images pin `torch==2.11.0+cu128`; a CUDA 13 driver needs the cu13
  variants instead (see the comments in `containers/tmol.def`).
- **Disk.** About 9 GB for the images as `.sif` (0.5 + 4.7 + 3.5), or ~18 GB
  as sandbox directories (see below), plus 15 GB of build scratch. Allow
  several GB for data, raw prediction tables and results.
  If `/tmp` is a small tmpfs, `containers/build.sh` already redirects the
  sandbox next to the images; override with `APPTAINER_TMPDIR`.
- **Network**, once, for the images and ~40 MB of data from Zenodo.
- `bash` and `curl`. No host Python: every stage runs inside a container.

Two host quirks `build.sh` handles on its own, both common on WSL2 and on
machines without apptainer's setuid helpers:

- Unprivileged `apptainer build` normally needs `newuidmap` from the `uidmap`
  package. Where that is missing but user namespaces work, the build runs
  inside `unshare -r` instead.
- Apptainer can only *mount* a `.sif` if it has `squashfuse` or a setuid
  starter. With neither, it falls back to extracting the whole image to scratch
  on **every** `exec` — minutes of I/O per call for a multi-gigabyte image, and
  an outright failure when scratch is smaller than the unpacked contents. On
  such a host `build.sh` builds unpacked **sandbox directories** instead, and
  `env.sh` picks up whichever format is present. Force the choice with
  `containers/build.sh --sif` or `--sandbox`.

A sandbox costs about twice the disk of the equivalent `.sif` — 18 GB against
9 GB for all three — so prefer `.sif` wherever apptainer can mount it.

---

## Running it

```bash
containers/build.sh      # ~30 min, mostly downloads; each image self-tests
./run.sh --quick         # one pair,  ~30 min   (default)
./run.sh --full          # FAMSA, 52 matrices
./run.sh --pfam --full   # historical Pfam, 17 matrices
```

The expanded run scores 20,658 tmol structures plus 1,578 for the seed-29
replicate (all four 2M0Y pairs). At the historical Quadro RTX 6000 rate
of ~1.5 s per structure, budget roughly nine hours for scoring alone.

`--quick` evaluates only 2M0Y D31–T47 (400 structures per seed).
Use `--no-replicate` to skip the second seed.

Restart with the same flags to reuse the fit, completed sweeps and tmol
checkpoints. `./run.sh --full --stage 05` runs just the expanded tmol stage.
Use a fresh `RESULTS_DIR` when changing inputs or settings.

FAMSA results land in `results/famsa_full/` or `results/famsa_quick/`.
Pfam uses `results/` for full runs and `results/pfam_quick/` for quick runs:

| file | what |
|---|---|
| `three_way_comparison.csv` | per-pair Spearman ρ for all three predictors |
| `legacy_comparison.csv` | Pfam only: historical scoring for comparison to §3j |
| `strata.csv` | full FAMSA only: subset summaries |
| `enrichment.csv` | full runs: per-matrix top-tail gains and cross-fitted comparison |
| `engineering.csv` | full runs: stability relative to WT, nine-pick outcomes and rank of the measured optimum |
| `cells.npz` | every compared cell, for re-analysis without re-running |
| `pairs.json` | the benchmarked pairs and their measured matrices |
| `evoguide/` | the full EvoGuide dashboard bundle, including the coupling tensor |
| `tmol_energy/` | per-domain beta_nov2016 energies |

---

## Troubleshooting

`scripts/check_containers.sh` exercises all three images on a real GPU,
including the parts their build-time `%test` cannot: a build sandbox has no
GPU, and ThermoMPNN has no CPU path at all. Run it first when something looks
wrong.

**No GPU inside the container.** On WSL2 the CUDA driver library lives in
`/usr/lib/wsl/lib`, which `--nv` does not know about, so the container gets
`nvidia-smi` but no `libcuda` and torch quietly reports no GPU. `env.sh`
detects this and adds the bind; the flags it uses are in `GPU_RUN`. Stage 05
treats a CPU device as an **error** rather than a warning, because falling back
silently would turn a four-hour run into a week-long one.

**Console noise that is expected and harmless.** tmol prints, on every
invocation:

- `Environment variable CCD_MIRROR_PATH not set` and the same for
  `PDB_MIRROR_PATH` — atomworks offering to use local mirrors of the PDB
  chemical component dictionary. Nothing here needs them.
- `failed to resolve a block type … atom H provided but absent from candidate
  TRP:nterm` — the AlphaFold models carry explicit hydrogens, and the
  N-terminal residue's extra proton does not match tmol's terminal block type
  exactly. tmol resolves it to the conventional backbone connection and
  rebuilds hydrogens; the pose comes out with the full residue count, which
  stage 05 asserts, and the energies are in the usual range.

**`apptainer build` fails with `newuidmap was not found`.** Install the
`uidmap` package, or let `build.sh` use its `unshare -r` fallback — it does
this automatically.

**`No space left on device` during a build.** The images install torch and its
CUDA libraries, around 8 GB unpacked. `build.sh` points `APPTAINER_TMPDIR` at
`containers/_build/tmp` rather than `/tmp`, which is a modest tmpfs on many
machines; override it if that filesystem is also small.

---

## The pipeline

| stage | what it does | where it runs |
|---|---|---|
| `00_fetch_data.py` | download and checksum the Zenodo archives; extract only what is used | evoguide.sif |
| `01_build_msa.py` | verify the alignment and map constructs to alignment columns | evoguide.sif |
| `02_gremlin.sh` | `evoguide-coevo` → `gremlin_couplings.npz` | evoguide.sif |
| `03_select_pairs.py` | select complete, position-annotated 20×20 matrices | evoguide.sif |
| `04_thermompnn.sh` | ThermoMPNN-D `additive` and `epistatic` sweeps; their difference | thermompnn.sif |
| `05_tmol_physics.py` | mutate → Cartesian-minimize → score; the four-energy cycle | tmol.sif |
| `06_compare.py` | the head-to-head, plus the single-mutant controls | evoguide.sif |
| `07_controls.py` | replicate noise, strain trim, trivial baselines | evoguide.sif |
| `compare_to_published.py` | historical Pfam only: diff against `reference/expected_published.csv` | evoguide.sif |
| `check_containers.sh` | GPU smoke test of all three images; not part of a run | all three |

`scripts/common.py` holds what the stages share: the alphabets, the gauge
projection, the Needleman–Wunsch used to align each construct to its Pfam row,
and the Tsuboyama table readers. It depends on numpy and nothing else, so the
same module imports inside all three containers.

### Choices that are easy to get silently wrong

**The amino-acid index order.** `dG_for_double_mutants_Fig4.csv` encodes amino
acids as integers 0–19 and never says what they mean. The order is
`QENHDRKTSAGMCLVIWYFP`. Stage 03 does not assume it: it reads the order out of
the `ddg_*` column names in the site table, then confirms it by correlating
each block's marginals against the measured single-mutant profiles (median
ρ = +0.89). A wrong order cannot pass quietly.

**The cells and gauge.** Drop the wild-type row and column to retain only
double substitutions. Require all 361 cells. For each measurement and
prediction matrix, subtract row and column means and add the grand mean
on that same 19×19 grid. A wild-type-referenced energy cycle cancels
additive effects but does not in general give zero row and column means.
Changing this reference can change cell ranks.

**The sign.** Positive means favorable. Lower predicted ΔΔG is more stable,
so subtract the epistatic prediction from the additive prediction and negate
the tmol energy cycle. Stage 06 uses the two raw ThermoMPNN-D mode values
even for old caches. To refresh existing results, rerun stages 06 then 07;
rerun stage 04 to refresh the cached derived coupling field as well.

**The reference sequence.** Use 1-based input MSA columns (`msa_pos`), not
positions in the first sequence. With `--no-filter-on-ref`, the pinned CLI
exports all 78 fitted FAMSA columns, including 24 gaps in 1YP5 (`ref_pos=0`,
`ref_aa=-`). The 60% gap cutoff retains column 926, needed by two matrices
that a 50% cutoff would exclude. This choice targets coverage, not accuracy.

**Distance.** Three selected pairs exceed the historical 13 Å Cα cutoff;
the most distant is 20.41 Å. FAMSA runs use 21 Å for both ThermoMPNN-D
sweeps. This changes output coverage, not model weights. Stage 04 requires
all 361 substitutions in both modes before proceeding.

**Packer repeatability.** Stage 05 passes seed 11 to each baseline packing
call and 29 to the 2M0Y replicate. Stage 07 compares the centered scores.
Older `tmol_energy_rep2` runs defaulted to the same seed as the baseline;
rerun stage 05 to populate `tmol_energy_seed29` rather than renaming old files.

**The sign of the single-mutant controls.** A predicted ΔΔG is *lower* when
more stable; Tsuboyama's `ddg` is *higher* when more stable. A strong
**negative** correlation is the correct result, and the controls in stage 06
would be the first thing to fail if a position mapping were wrong.

---

## Data

The default run starts from a frozen alignment and checksummed data archives.

**Tsuboyama et al. 2023**, *Mega-scale experimental analysis of protein folding
stability in biology and design*, Nature 620:434.
Zenodo [10.5281/zenodo.7992926](https://doi.org/10.5281/zenodo.7992926),
CC-BY-4.0. Two archives: `Data_tables_for_figs.zip` for the measured couplings
and single-mutant ΔΔG, `AlphaFold_model_PDBs.zip` for the structures. Their
numbering matches the construct numbering residue for residue, which stage 05
verifies rather than assumes.

**FAMSA (default).** `reference/SH3_FAMSA_alignment.fasta.gz` is the supplied
alignment (38,864 sequences, 1,450 columns), compressed with `gzip -nk9`.
Stage 01 verifies the decompressed SHA-256 from `env.sh`. No sequences are
removed; some distant rows may not be SH3 domains. The pipeline reproduces
the benchmark from this snapshot, not the upstream sequence search or alignment.
The ungapped rows must exactly match the experimental sequences in
`reference/sh3_constructs_28.fasta`. Exclude circular permutations 1TUC and
1TUD because they violate sequential mapping. Of the remaining 26 constructs,
2L0A and 6IPY have no eligible complete, position-annotated matrices.

**Historical Pfam PF00018 (SH3_1)**, full alignment, via the InterPro API. InterPro serves
the current Pfam release only, so this URL is *not* a pin. The alignment the
benchmark actually uses is vendored at `reference/sh3_40k.fasta.gz` (1.4 MB) —
a benchmark whose MSA changes underneath it is not reproducible. Pass
`--rebuild-msa` to rebuild from Pfam instead; stage 01 then reports the
checksum of what it built against the vendored one.

The seven SH3 domains are MYO5 and MYO3 (yeast), OSTF1, PTK6, DOCK1, TEC and
PLCγ1, giving 17 pairs.

---

## Upstream software

| | version | source |
|---|---|---|
| EvoGuide | `07ef12869bce4fb70ecc22027a23801ed5305420` | [nebiolabs/EvoGuide](https://github.com/nebiolabs/EvoGuide), GPL-3.0 |
| tmol | 1.1.0 | [RosettaCommons/tmol](https://github.com/RosettaCommons/tmol), BSD-3-Clause, arXiv:2611.21857 |
| ThermoMPNN-D | commit `df9a75a` | [Kuhlman-Lab/ThermoMPNN-D](https://github.com/Kuhlman-Lab/ThermoMPNN-D), MIT, [doi:10.1002/pro.70003](https://doi.org/10.1002/pro.70003) |

Build choices:

- **ThermoMPNN-D** is pinned to a commit because upstream has published no tags
  or releases. Its `environment.yaml` pins `pytorch-cuda=11.7` and
  `cudatoolkit=11.3`, which no longer solve and are unnecessary on a CUDA 12
  driver, so `thermompnn.def` installs the same dependency *set* against
  current builds. Upstream's code is unmodified except for
  `examples/configs/local.yaml`, whose `thermompnn_dir` upstream hard-codes to
  a path on the authors' cluster and whose README instructs the user to edit.
- **EvoGuide** is installed from a SHA-256-verified public commit archive.
  The image name includes the commit to avoid reusing pre-fix builds.

---

## Optional follow-up analyses (historical Pfam)

Start with the complete `--pfam --full` results. Run from the repository root:

```bash
source ./env.sh
EG=(apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" python)
curl -fLsS https://zenodo.org/records/13345274/files/Megascale.tar.gz -o "$RAW_DIR/Megascale.tar.gz"
"${EG[@]}" scripts/training_overlap.py
"${EG[@]}" scripts/enrichment.py
"${EG[@]}" scripts/gremlin_sensitivity.py
bash scripts/repacking.sh
```

**Training overlap.** The [ThermoMPNN-D data release](https://zenodo.org/records/13345274)
lists all seven constructs in the 239-entry `train` list in `splits.pkl`.
The separate `Megascale-D-train.csv` contains 1,759 of the 6,137 evaluated
double substitutions, across six matrices in 2BTT, 2KGT and 2M0Y. These
are matches by construct ID and both substitutions, not evidence that every
matching example reached a particular checkpoint. Absence from that CSV
does not establish a holdout. The separately named `cdna` splits are not
used to infer membership in the default training list.

`results/training_overlap.csv` also reports the nearest other training
construct by global sequence identity (matches divided by alignment length,
including gaps; unknown residues never count as matches). For example,
1YP5 and 2BTT share 78.7% identity. This screen does not exclude remote
homology. The script checks the archive checksum and reads only the first
string list as pickle opcodes without executing the pickle.

**Enrichment.** `results/enrichment.csv` compares the mean centered
experimental coupling among the highest-ranked 9 or 36 of 361 substitutions
with the mean over all 361 in that matrix. Boundary ties receive fractional
weight. The table averages matrices equally; gains are in kcal/mol.

| predictor | mean ρ | top 9 gain | top 36 gain |
|---|---:|---:|---:|
| GREMLIN | 0.128 | 0.160 | 0.102 |
| Rosetta/tmol | 0.081 | 0.045 | 0.049 |
| ThermoMPNN-D | 0.049 | 0.029 | 0.023 |
| GREMLIN + tmol, cross-fitted | 0.137 | 0.132 | 0.087 |

For each test matrix, fit nonnegative least squares on centered within-pair
ranks, excluding **every** matrix sharing its domain or aligned position
pair. Only the mixing weights are cross-fitted. ThermoMPNN-D is excluded
from the combination because of training overlap. The combination has
slightly higher mean rank correlation but lower top-tail gains than GREMLIN
alone. This is exploratory within SH3, not an independent family test.

**GREMLIN sensitivity.** Baseline effective depth is 10,824.73 from 40,000
sequences (225.52 per reference position; 48 reference positions, 47 modeled).
`results/sensitivity/gremlin/summary.csv` compares 50 and 200 iterations
with 100, identity thresholds 0.7 and 0.9 with 0.8, and pairwise L2 penalties
0.005 and 0.02 with 0.01, one change at a time. Two 20,000-sequence samples
retain the reference (seeds 11 and 29). Median within-matrix rank agreement
with baseline measures ranking stability, not optimizer convergence in loss.
The same 17 matrices and amino-acid labels are required for every fit.

| change from baseline | median ρ | mean ρ | median rank agreement with baseline |
|---|---:|---:|---:|
| none | 0.100 | 0.128 | 1.000 |
| 50 iterations | 0.065 | 0.113 | 0.979 |
| 200 iterations | 0.109 | 0.133 | 0.987 |
| 70% identity | 0.081 | 0.125 | 0.898 |
| 90% identity | 0.080 | 0.121 | 0.906 |
| pairwise L2 0.005 | 0.101 | 0.129 | 0.9998 |
| pairwise L2 0.020 | 0.095 | 0.127 | 0.9994 |
| half depth, seed 11 | 0.089 | 0.121 | 0.849 |
| half depth, seed 29 | 0.065 | 0.100 | 0.839 |

Mean ρ exceeded the baseline tmol mean (0.081) in all nine settings, but
the weakest medians were close to tmol's 0.064. Halving the alignment
changed rankings more than varying the pairwise penalty. The two samples
are not enough to estimate subsampling uncertainty. We retain 100 iterations
rather than choosing a setting on the evaluation data.

**Repacking sensitivity.** The GPU script runs both protocols with seeds
11 and 29, sequentially. The local protocol repacks all positions within
8 Å Cα distance of any tested site in that domain, including the sites
themselves, using the same mask for WT, singles and doubles. This requires
the pinned tmol 1.1 internal block packer because `mutate_to_sequence`
skips unchanged identities. Run the script again to resume checkpoints.
After all four runs, `"${EG[@]}" scripts/repacking_summary.py` reports
scoring seconds (excluding setup) and writes `results/sensitivity/repacking.csv`
with per-seed accuracy, replicate rank agreement and relative noise.
These are protocol comparisons, not a search for a new default.

| protocol | median ρ (11 / 29) | mean ρ across pairs and seeds | median replicate ρ | scoring hours, both seeds |
|---|---:|---:|---:|---:|
| mutated sites only | 0.054 / 0.058 | 0.079 | 0.9978 | 5.23 |
| local repacking | 0.040 / 0.045 | 0.073 | 0.9990 | 5.85 |

Local repacking improved seed-averaged ρ on 8 of 17 matrices and cost
about 12% more scoring time. Neither protocol showed a clear accuracy
advantage. Median relative noise was about 3% for both. The fresh seed-11
baseline differed from the original cached tmol results by up to 0.023
in per-matrix ρ. The cause is unresolved; use the matched reruns above
for the protocol comparison, not the original headline baseline.

## Caveats

**The pairs are preselected.** There is no matched non-contact set, so this
benchmark does not evaluate contact prediction. The neural arm is not
an independent held-out test (see training overlap above).

**The effect is small.** A weak global correlation and a usefully enriched
top-of-list are not contradictory —
in §3i, on the same data, the model's top 2.5 % of picks averaged +0.29
kcal/mol of measured coupling against 0.000 for chance — but nothing here
licenses treating a coupling score as a ΔΔG prediction.

**Energy scores are not folding free energies.** Rosetta beta_nov2016
combines physically motivated interactions with statistical terms such as
rotamer preferences. The tmol protocol scores minimized structures, not
ensembles of folded and unfolded states.

**Only the mutated side chains are repacked in the baseline.** `mutate_to_sequence` packs the
positions that differ from wild type and leaves every other side chain on its
input rotamer, to relax through Cartesian minimization alone. Repeatability
across seeds does not establish accuracy.

---

## License

GPL-3.0-or-later; see [LICENSE](LICENSE). This matches EvoGuide, the tool the
benchmark exists to evaluate.

Nothing from the upstreams is vendored here. The containers fetch each one at
build time, under its own license: EvoGuide GPL-3.0-or-later, ThermoMPNN-D MIT,
tmol BSD-3-Clause. The Tsuboyama et al. 2023 measurements and AlphaFold models
are downloaded by `scripts/00_fetch_data.py` from Zenodo record 7992926 under
CC-BY-4.0, and are not redistributed in this repository.

The historical alignment `reference/sh3_40k.fasta.gz` is
derived from Pfam PF00018 (InterPro, CC0) and is kept because the GREMLIN fit
has to see a byte-identical alignment for the published numbers to reproduce;
`scripts/01_build_msa.py --rebuild-msa` regenerates it from the Pfam release.
