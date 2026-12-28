# Does coevolution tell you anything a structure does not?

A self-contained benchmark on one narrow, falsifiable question:

> Given two residues that you already know are in contact, does evolutionary
> coupling predict **which amino-acid combinations** belong there — and does it
> do so better than a structure-based ΔΔG model?

The question matters because the first half of it is solved. A protein engineer
in 2026 gets a structure from AlphaFold and reads the contacts off it; nobody
needs coevolution to find contacts any more. What a structure does *not* tell
you is that a glycine at one position wants a phenylalanine at the other. That
is the only claim left for coevolution to make, and it is testable.

Three predictors of the same quantity are scored on **exactly the same cells**
of 17 complete, experimentally measured 20×20 coupling matrices:

| arm | predictor | input |
|---|---|---|
| MSA | **GREMLIN** coupling `w[i,a,j,b]`, via [EvoGuide](https://github.com/nebiolabs/EvoGuide) | a multiple-sequence alignment, no structure |
| learned | **ThermoMPNN-D** epistatic − additive ΔΔG | an AlphaFold model |
| physics | **tmol** beta_nov2016 thermodynamic cycle | the same AlphaFold model |

The measurements come from Tsuboyama et al. 2023, who reported complete 20×20
double-mutant matrices in **ΔG (kcal/mol)** and published the thermodynamic
coupling directly. That choice of readout is what makes the test clean: every
earlier attempt to measure epistasis this way used fitness or enrichment, where
apparent epistasis is contaminated by assay nonlinearity and the dead-variant
floor.

---

## The result

Produced by `./run.sh --full` in this repository, 17 matrices × 361 cells each.
The last column is the published FINDINGS §3j value for the same pair set:

| predictor | median ρ | mean ρ | positive | Wilcoxon p | §3j median |
|---|---|---|---|---|---|
| **GREMLIN coupling (MSA)** | **+0.116** | +0.143 | **17/17** | **1.5 × 10⁻⁵** | +0.116 |
| physics ΔΔG coupling (structure) | +0.060 | +0.060 | 15/17 | 1.5 × 10⁻⁴ | +0.055 |
| ThermoMPNN-D coupling (structure) | −0.004 | −0.006 | 8/17 | 0.71 | −0.004 |

Paired differences: GREMLIN − ThermoMPNN **+0.149** (p = 1.5 × 10⁻⁵),
GREMLIN − physics **+0.084** (p = 0.0011), physics − ThermoMPNN **+0.066**
(p = 8.4 × 10⁻⁴).

**Read this correctly.** ρ ≈ 0.12 is a weak global rank correlation — ρ² of
about 1.3 % on the median pair, and Pearson is no kinder: r² = 0.012 on the
median pair, 0.028 pooling all 6,137 compared cells. The claim
is not that coevolution predicts coupling well. It is
that it predicts coupling *better than the structure-based alternatives do*,
never negatively across 17 independent matrices, and that the ordering
**inverts** relative to single mutants, where the structural models win
comfortably (this run: median ρ = −0.741 over 34 ThermoMPNN profiles and
−0.440 over 32 physics profiles; negative is the correct sign, see below).
The three methods are not competitors. They answer different questions, and
the coevolutionary answer is not recoverable from a single structure.

Stage 07 adds the controls that keep this honest. The physics signal survives
dropping the most strained mutants (median ρ +0.060 → +0.049 → +0.070 → +0.064
as the top 10 / 25 / 50 % by strain are removed), so it is not a steric-clash
artefact, and GREMLIN strengthens as strain comes off (+0.116 → +0.148). Of the
trivial physicochemical baselines only charge complementarity competes at all
(median +0.061, 13/17, p = 0.0067); hydrophobicity product, total volume and
volume match are all at or below zero. GREMLIN's partial correlation
controlling for charge is unchanged at **+0.118**.

### What this repository reproduces, and what it does not

- The **GREMLIN** arm reproduces the published per-pair values to within
  **|Δρ| ≤ 0.0003** across all 17 pairs (worst: 1YP5 S37-T52, +0.1162 here
  against +0.1159 published). This is the load-bearing check, because the
  published run imported EvoGuide's internals while this one goes through the
  released `evoguide-coevo` command line.
- The **ThermoMPNN** arm is **identical**, |Δρ| = 0.0000 on every pair: same
  weights, same structures. The published run used a packaging fork; this one
  pins upstream Kuhlman-Lab and gets the same ddG values to full precision.
- The **physics** arm **does not match, by design.** §3j used tmol 0.3.0 and
  built mutants with PyMOL's mutagenesis wizard at the lowest-strain rotamer.
  This repository uses tmol 1.1.0 and tmol's own packer (`mutate_to_sequence`),
  which drops the PyMOL dependency but is a *different protocol* — and a
  stochastic one, where PyMOL's was deterministic. It lands in the same place:
  median ρ **+0.060** against the published +0.055, 15/17 positive against
  14/17, p = 1.5 × 10⁻⁴ against 0.0013. Individual pairs move more than the
  median does (largest per-pair shift 0.163), which is what a changed
  side-chain-placement protocol should look like.
- The packer's own run-to-run noise is **measured, not assumed** (stage 07):
  re-running the 400 2M0Y structures under a second seed gives a per-structure
  SD of 0.080 REU and a coupling SD of **2.8 % of the coupling spread**, with
  replicate Pearson +0.999. For scale, §3j's deterministic protocol sat at
  6.3 % and a FastRelax protocol that was rejected as unusable sat at 88 %.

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

**The gauge.** Both the measured matrix and the GREMLIN block are projected
into the zero-sum gauge before comparison, which removes every single-site
contribution by construction. Without that, a "coupling" comparison would
mostly be measuring how well each method predicts single-mutant effects — which
is a different question, and one the structural models win. The two structural
predictors are left alone: as thermodynamic-cycle differences their single-site
terms have already cancelled exactly, cell by cell.

**The cells.** 19×19 per pair, not 20×20: the wild-type row and column are
dropped, because there the "mutant" is the wild type and the coupling is zero
by construction for every predictor at once. A cell is used only when all three
predictors and the measurement have a value, so the three columns are strictly
comparable.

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

**Every pair here is a known contact.** Tsuboyama selected them that way. There
is no matched non-contact set, so this benchmark gives **no false-positive rate
for picking the pair in the first place**. That is a real limitation and it is
also the point: contact prediction is solved, so the only question worth asking
is the conditional one, and a benchmark made entirely of known contacts is
exactly the right instrument for it.

**The effect is small.** A weak global correlation and a usefully enriched
top-of-list are not contradictory —
in §3i, on the same data, the model's top 2.5 % of picks averaged +0.29
kcal/mol of measured coupling against 0.000 for chance — but nothing here
licenses treating a coupling score as a ΔΔG prediction.

**The physics arm is not null and must not be described as one.** It recovers
real signal (p = 1.5 × 10⁻⁴ here, 0.0013 as published). Three things keep the
conclusion intact:
it is about half the strength of the MSA signal, the difference survives a
paired test, and it costs GPU-hours per 17 pairs against seconds for one
GREMLIN fit that scores *every* pair in the domain at once. The honest summary
is "cheaper, stronger, and measuring something else", not "the only thing that
works".

**Only the mutated side chains are repacked.** `mutate_to_sequence` packs the
positions that differ from wild type and leaves every other side chain on its
input rotamer, to relax through cartesian minimization alone. So the physics
arm remains a conservative lower bound on what a full protocol could do. Whole-
structure repacking (FastRelax) was tested in the original work and rejected: its
run-to-run noise reached 88 % of its own signal spread, which means it could
not have detected this signal even if the signal were there. That is a
statement about the protocol's precision, not about repacking being
uninformative.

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
