# How well does coevolution predict coupling at known SH3 contacts?

A self-contained benchmark on one narrow, falsifiable question:

> Given two residues that you already know are in contact, does evolutionary
> coupling predict **which amino-acid combinations** belong there — and does it
> do so better than a structure-based ΔΔG model?

Contact prediction asks which positions are close. Here the positions are
given. We ask whether, for example, glycine at one position is unusually
favorable with phenylalanine at the other, beyond their individual effects.

Three predictors of the same quantity are scored on **exactly the same cells**
of 17 complete, experimentally measured 20×20 coupling matrices:

| arm | predictor | input |
|---|---|---|
| MSA | **GREMLIN** coupling `w[i,a,j,b]`, via [EvoGuide](https://github.com/nebiolabs/EvoGuide) | a multiple-sequence alignment, no structure |
| neural | **ThermoMPNN-D** additive − epistatic ΔΔG | an AlphaFold model |
| energy-based | **tmol** Rosetta beta_nov2016 energy cycle | the same AlphaFold model |

The measurements come from Tsuboyama et al. 2023, who reported complete 20×20
double-mutant matrices in **ΔG (kcal/mol)** and published the thermodynamic
coupling directly. This tests folding stability rather than a fitness proxy.

---

## The result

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
`reference/expected_published.csv` at the end of every full run.

---

## Requirements

- **Apptainer** 1.3 or newer. Three images are built from the definitions in
  `containers/`; nothing is installed on the host.
- **An NVIDIA GPU**, compute capability 7.5 or newer, with a CUDA 12 driver.
  Both GPU images pin `torch==2.11.0+cu128`; a CUDA 13 driver needs the cu13
  variants instead (see the comments in `containers/tmol.def`).
- **Disk.** About 9 GB for the images as `.sif` (0.5 + 4.7 + 3.5), or ~18 GB
  as sandbox directories (see below), plus 15 GB of build scratch and 100 MB
  of data.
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
./run.sh --full          # 17 pairs,  ~3 GPU-hours
```

Measured on a Quadro RTX 6000 (sm_75): `--full` took **2 h 50 min** wall
clock, 6,752 scored structures at ~1.5 s each, with stage 05 accounting for
almost all of it.

`--quick` runs the whole pipeline on a single domain (2M0Y, DOCK1_MOUSE, one
pair, 400 structures). It exercises every stage end to end and is the right
first thing to run; it does **not** reproduce the headline table, which needs
`--full`.

Every stage is idempotent and skips work already done, so an interrupted run
can just be started again. `./run.sh --stage 05` runs one stage.

Results land in `results/`:

| file | what |
|---|---|
| `three_way_comparison.csv` | per-pair Spearman ρ for all three predictors |
| `legacy_comparison.csv` | historical scoring only, for comparison to §3j |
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
| `01_build_msa.py` | PF00018 → 48 global match columns, 40,000 sequences, plus construct→column maps | evoguide.sif |
| `02_gremlin.sh` | `evoguide-coevo` → `gremlin_couplings.npz` | evoguide.sif |
| `03_select_pairs.py` | pick the 17 complete, mappable 20×20 matrices | evoguide.sif |
| `04_thermompnn.sh` | ThermoMPNN-D `additive` and `epistatic` sweeps; their difference | thermompnn.sif |
| `05_tmol_physics.py` | mutate → Cartesian-minimize → score; the four-energy cycle | tmol.sif |
| `06_compare.py` | the head-to-head, plus the single-mutant controls | evoguide.sif |
| `07_controls.py` | replicate noise, strain trim, trivial baselines | evoguide.sif |
| `compare_to_published.py` | diff against `reference/expected_published.csv` | evoguide.sif |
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

**The reference sequence.** EvoGuide numbers positions from the first sequence
in the alignment and drops every column where that sequence has a gap. Stage 01
therefore guarantees the first sequence is gapless, which keeps all modelled
columns and makes `--filter-on-ref` a no-op.

**The packer is stochastic, so it is measured.** `mutate_to_sequence` runs a
simulated annealer, where the published protocol's rotamer choice was
deterministic. Every call is seeded *per structure*, not per run, so a resumed
run and a fresh one give the same answer for the same structure. Whether that
is enough is not assumed: stage 07 scores one domain twice, independently, and
reports the coupling replicate SD as a fraction of the coupling spread.

**The sign of the single-mutant controls.** A predicted ΔΔG is *lower* when
more stable; Tsuboyama's `ddg` is *higher* when more stable. A strong
**negative** correlation is the correct result, and the controls in stage 06
would be the first thing to fail if a position mapping were wrong.

---

## Data

All inputs are pinned by URL and sha256 in `env.sh`.

**Tsuboyama et al. 2023**, *Mega-scale experimental analysis of protein folding
stability in biology and design*, Nature 620:434.
Zenodo [10.5281/zenodo.7992926](https://doi.org/10.5281/zenodo.7992926),
CC-BY-4.0. Two archives: `Data_tables_for_figs.zip` for the measured couplings
and single-mutant ΔΔG, `AlphaFold_model_PDBs.zip` for the structures. Their
numbering matches the construct numbering residue for residue, which stage 05
verifies rather than assumes.

**Pfam PF00018 (SH3_1)**, full alignment, via the InterPro API. InterPro serves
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
| EvoGuide | 1.0.0 | [nebiolabs/EvoGuide](https://github.com/nebiolabs/EvoGuide), GPL-3.0 |
| tmol | 1.1.0 | [RosettaCommons/tmol](https://github.com/RosettaCommons/tmol), BSD-3-Clause, arXiv:2611.21857 |
| ThermoMPNN-D | commit `df9a75a` | [Kuhlman-Lab/ThermoMPNN-D](https://github.com/Kuhlman-Lab/ThermoMPNN-D), MIT, [doi:10.1002/pro.70003](https://doi.org/10.1002/pro.70003) |

Two deviations from upstream, both deliberate and both recorded in the
definition files:

- **ThermoMPNN-D** is pinned to a commit because upstream has published no tags
  or releases. Its `environment.yaml` pins `pytorch-cuda=11.7` and
  `cudatoolkit=11.3`, which no longer solve and are unnecessary on a CUDA 12
  driver, so `thermompnn.def` installs the same dependency *set* against
  current builds. Upstream's code is unmodified except for
  `examples/configs/local.yaml`, whose `thermompnn_dir` upstream hard-codes to
  a path on the authors' cluster and whose README instructs the user to edit.
- **EvoGuide** is installed from its v1.0.0 release tarball. While
  `nebiolabs/EvoGuide` remains private, `containers/build.sh` stages that
  tarball on the host with `gh`, so no credential ever enters the image. When
  the repository is opened up this collapses to a plain `pip install` from the
  release URL — the line is already in `containers/evoguide.def`, commented.

---

## Caveats

**The pairs are preselected.** There is no matched non-contact set, so this
benchmark does not evaluate contact prediction. Training overlap with
ThermoMPNN-D has not been established.

**The effect is small.** A weak global correlation and a usefully enriched
top-of-list are not contradictory —
in §3i, on the same data, the model's top 2.5 % of picks averaged +0.29
kcal/mol of measured coupling against 0.000 for chance — but nothing here
licenses treating a coupling score as a ΔΔG prediction.

**Energy scores are not folding free energies.** Rosetta beta_nov2016
combines physically motivated interactions with statistical terms such as
rotamer preferences. The tmol protocol scores minimized structures, not
ensembles of folded and unfolded states.

**Only the mutated side chains are repacked.** `mutate_to_sequence` packs the
positions that differ from wild type and leaves every other side chain on its
input rotamer, to relax through Cartesian minimization alone. A second seed
on 2M0Y gave a centered coupling replicate SD of 3.0% of the score spread
(Pearson +0.999). This checks repeatability on one domain, not accuracy or
the effect of broader conformational sampling.

---

## License

GPL-3.0-or-later; see [LICENSE](LICENSE). This matches EvoGuide, the tool the
benchmark exists to evaluate.

Nothing from the upstreams is vendored here. The containers fetch each one at
build time, under its own license: EvoGuide GPL-3.0-or-later, ThermoMPNN-D MIT,
tmol BSD-3-Clause. The Tsuboyama et al. 2023 measurements and AlphaFold models
are downloaded by `scripts/00_fetch_data.py` from Zenodo record 7992926 under
CC-BY-4.0, and are not redistributed in this repository.

`reference/sh3_40k.fasta.gz` is the one piece of data that is tracked. It is
derived from Pfam PF00018 (InterPro, CC0) and is kept because the GREMLIN fit
has to see a byte-identical alignment for the published numbers to reproduce;
`scripts/01_build_msa.py --rebuild-msa` regenerates it from the Pfam release.
