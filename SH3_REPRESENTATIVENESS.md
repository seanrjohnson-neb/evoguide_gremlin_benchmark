# Does choosing SH3 favor GREMLIN?

**SH3 is unusually well sampled, not unusually strong by every measure.**
The 17 benchmark matrices have more moderately large couplings than the typical
matrix from another mapped family. But their wild-type couplings are weaker,
and their strongest individual couplings are ordinary. Against other SH3
matrices collected under the same naming scheme, their overall coupling
magnitude is nearly identical.

**The more consequential finding is that one aligned contact accounts for
much of GREMLIN's lead over tmol.** Removing all three measurements of that
contact reduces the mean rank-correlation advantage from 0.048 to 0.016.
The advantage remains positive after removing any one contact. This is a
reason to report sensitivity, not a reason to discard that contact.

This is a retrospective audit of experimental measurements and existing
predictions. No new families were scored. It can test whether the *measurements*
look unusual, not whether GREMLIN would outperform tmol in other families.

## What the paper singled out

[Tsuboyama et al. (2023), Fig. 4 and Methods](https://doi.org/10.1038/s41586-023-06328-6)
describe selecting polar interactions suggested by single-mutant stability data,
and using ConFind to select notable interactions plus a random subset of more
common contacts. This is not a random sample of residue pairs. The stated
criteria do not include GREMLIN scores.

- **Alpha-spectrin SH3 (1QKX, Fig. 4e)** is a striking example but is not in
  the benchmark. In the released table its Y10–Y52 matrix has a peak favorable
  coupling of 2.380 and RMS of 0.428 kcal/mol. The paper reports a bootstrap
  estimate of 2.5 ± 0.4 for the highlighted combination. A single exceptional
  cell is not the same thing as predictable rankings across 361 cells.
- **Myo3 SH3 (2BTT, Fig. 4f)** is in the benchmark. Removing both Y9–K24
  and D10–K24 leaves a GREMLIN minus tmol mean difference of +0.049,
  compared with +0.048 initially. Removing all three Myo3 matrices leaves
  +0.039. The highlighted example does not explain the overall lead.

## How representative are the measurements?

Each entry below is the **median of a per-matrix statistic** on complete
20×20 matrices, using the released `thermo_dynamics` values. Energies are in
kcal/mol. WT is the absolute wild-type coupling. Peak is the largest signed
value, absolute peak the largest magnitude, and RMS the square root of the
mean squared coupling. The last column counts both favorable and unfavorable
cells above 0.5 in magnitude, following the threshold used in Fig. 4c.

| Set | Matrices | Constructs | WT | Peak | Absolute peak | RMS | Cells with magnitude >0.5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Benchmark | 17 | 7 | 0.324 | 1.501 | 1.549 | 0.307 | 11.50% |
| Other PF00018 matrices | 52 | 28 | 0.573 | 1.271 | 1.429 | 0.295 | 8.00% |
| All PF00018, including benchmark | 69 | 28 | 0.572 | 1.350 | 1.471 | 0.297 | 8.25% |
| Other mapped, non-SH3 families | 153 | 70 | 0.698 | 1.514 | 1.553 | 0.264 | 6.25% |
| Identified de novo designs | 9 | 3 | 0.186 | 0.967 | 1.096 | 0.223 | 3.50% |

“Other PF00018” excludes the benchmark matrices, not their entire constructs.
Restricting it to the 21 constructs outside the benchmark leaves 36 matrices
and median RMS 0.291. The three complete design constructs are too few to
characterize designs generally.

**Where the benchmark sits.** Of the 153 other mapped non-SH3 matrices,
65% have RMS below the benchmark median, 77% have a smaller fraction above
the 0.5 threshold, and only 17% have smaller absolute WT coupling. About 50%
have a smaller absolute peak. These percentages compare a group median with
individual matrices; they are not probabilities of statistical significance.

**Shape matters.** The benchmark has a broader distribution of moderately
large values, not a few unusually extreme outliers. Median within-matrix
skewness and excess kurtosis are 0.325 and 2.68, versus 0.693 and 5.47 in
the other mapped families. These are population standardized third and fourth
central moments, subtracting three for excess kurtosis. Measurement noise
can also widen the distribution; RMS is not a signal-to-noise estimate.

### Compare like with like

All 17 benchmark blocks use the `dmutv5` naming scheme. Restricting to that
scheme permits a second calculation matching the benchmark exactly: remove
the WT row and column, then subtract row and column means and add the grand
mean on the remaining 19×19 grid. The RMS of that centered grid equals its
population standard deviation. The first column below still uses the raw
20×20 values.

| Complete `dmutv5` blocks | Count | Raw RMS | Centered 19×19 RMS |
|---|---:|---:|---:|
| Benchmark | 17 | 0.307 | 0.312 |
| Other PF00018 | 37 | 0.305 | 0.292 |
| Other mapped non-SH3 | 101 | 0.286 | 0.251 |
| All remaining blocks of this scheme, including other SH3 and unmapped | 199 | 0.299 | 0.279 |

The benchmark's centered RMS is about 24% higher than the mapped non-SH3
comparison, but only 7% higher than other PF00018 blocks. Among the 11 other
complete `dmutv5` blocks on the **same seven constructs**, the median is
0.310. Thus the choice of comparison group matters. Matching the naming scheme
does not necessarily match contact chemistry, solvent exposure or selection.

### Family context

PF00018 ranks **6th of 11** by median RMS among families with five or more
complete matrices, 8th of 20 with at least three, and 19th of 47 with at
least one. It has four times as many complete matrices as the next most
sampled family. Several families represent only one or two constructs.

| Pfam family | Complete matrices | Constructs with complete matrices | Median RMS |
|---|---:|---:|---:|
| SAM_1 | 5 | 2 | 0.355 |
| U-box | 6 | 1 | 0.343 |
| DnaJ | 9 | 4 | 0.342 |
| CSD | 12 | 4 | 0.326 |
| PSI_PsaE | 10 | 2 | 0.307 |
| **SH3_1 (PF00018)** | **69** | **28** | **0.297** |
| IgG_binding_B | 17 | 10 | 0.282 |
| YdgH_BhsA-like | 9 | 2 | 0.248 |
| SH3_9 | 5 | 2 | 0.248 |
| EF-hand_7 | 8 | 4 | 0.222 |
| VHP | 9 | 4 | 0.191 |

Three sensitivity checks gave similar results:

1. **Weight constructs equally.** Taking the median within each construct
   and then across constructs gives 0.294 for PF00018 versus 0.264 for the
   other mapped non-SH3 families. Construct IDs need not be independent homologs.
2. **Relax completeness.** Using observed cells only in blocks with at least
   360 cells gives 0.299 for PF00018 (94 blocks), 0.268 for other mapped
   non-SH3 families (236) and 0.214 for designs (45). No imputation. Missing
   cells may be systematically different.
3. **Broaden SH3.** Including SH3_3, SH3_9 and three unmapped SH3-titled
   entries (1A0N, 1V1C, 6SCW) gives 0.295 across 83 complete matrices.
   This is a label sensitivity check, not an assertion of a common alignment.

## Does stronger coupling explain GREMLIN's advantage?

Across the 17 benchmark matrices, Spearman correlation between centered
19×19 RMS and GREMLIN's advantage in per-matrix ρ is **−0.086 versus tmol**
and **−0.162 versus ThermoMPNN-D**. There is no positive trend in this
sample. These matrices share domains and aligned pairs, so this is weak
evidence, not a test ruling out selection bias. Multiplying every coupling
in a matrix by a positive constant cannot itself change Spearman ranks.
Better signal relative to measurement error could change them.

### Leave one aligned contact out

Each row drops all occurrences of one unordered pair of PF00018 match
columns, without refitting. Differences are GREMLIN minus the indicated
predictor. The final column first averages the tmol comparison within each
remaining contact, then weights those contacts equally.

| Removed columns | Matrices left | Δρ vs tmol | Δρ vs neural | Δρ vs tmol, equal contacts |
|---|---:|---:|---:|---:|
| None | 17 | 0.0476 | 0.0792 | 0.0340 |
| 4–18 | 15 | 0.0459 | 0.0691 | 0.0310 |
| 5–18 | 16 | 0.0474 | 0.0910 | 0.0320 |
| 6–32 | 16 | 0.0502 | 0.0779 | 0.0370 |
| 20–37 | 15 | 0.0580 | 0.0953 | 0.0411 |
| 24–36 | 16 | 0.0523 | 0.0834 | 0.0408 |
| **25–36** | **14** | **0.0165** | **0.0769** | **0.0163** |
| 27–33 | 14 | 0.0516 | 0.0653 | 0.0345 |
| 32–45 | 15 | 0.0547 | 0.0904 | 0.0384 |
| 33–48 | 16 | 0.0498 | 0.0660 | 0.0364 |
| 36–43 | 16 | 0.0477 | 0.0757 | 0.0325 |

Columns 25–36 occur in 1YP5, 1ZLM and 2BTT. Their centered RMS values
are 0.329, 0.284 and 0.360, not the three strongest matrices. Their
disproportionate influence is specific to the comparison against tmol.
All seven benchmark constructs appear in the public ThermoMPNN-D training
list; the neural comparison is not an independent test.

## Scope, provenance and reproduction

The paper describes 559 pairs across 190 domains. The [Zenodo release](https://doi.org/10.5281/zenodo.7992926)
has 725 distinct `dboule_mut_name` keys in the Fig. 4 CSV. **These are not
interchangeable counts.** This audit uses an explicit rule on the released
files, not a reconstruction of the paper's filtered cohort:

- Set aside 180 `hnet` keys with `|`-encoded additional backgrounds. Treat
  the remaining 310 `dmutv5` and 235 plain `hnet` blocks as separate records,
  not necessarily unique physical contacts. Of these 545 blocks, 216 and 93
  respectively have all 400 cells. The plain `hnet` identifiers lack the
  position labels needed for the 19×19 comparison.
- Of 309 complete blocks, 228 have a unique chain-A Pfam label, 70 are
  unmapped, two have multiple labels and nine are identified designs.
  The 228 comprise 69 PF00018, six other SH3-labelled and 153 non-SH3
  matrices. The comparator excludes unmapped and ambiguous entries rather
  than treating missing annotation as evidence against SH3.
- The [mapping snapshot](reference/fig4_chain_a_pfam.csv) records
  [PDBe/SIFTS Pfam mappings](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/2btt)
  for the public PDB IDs, filtered to author chain A. This is an entry-level
  proxy, not validation that a particular residue lies inside a Pfam interval.
  Non-PDB design identifiers and PDB entries 2A3D, 5KPH, 5UOI, 5UP5, 6MRR
  and 7BPM were classified as designs using the study labels and PDB titles.
  “Other mapped” means natural-family scaffolds, **not** exclusively natural
  sequences: engineered variants of existing folds remain. Distinct IDs can
  represent variants of the same protein. No claim of exhaustive provenance.
- WT comes from `wt_ep_dG` in `Double_DMS_list.csv`, checked against the
  corresponding cell for all 216 complete `dmutv5` blocks. Peaks and shape
  are computed directly from released cells. No extrapolation to missing cells.

With full benchmark outputs available, extract `Processed_K50_dG_datasets/Double_DMS_list.csv`
from the Zenodo `Processed_K50_dG_datasets.zip` into `data/raw/`. The
[audit script](scripts/representativeness.py) verifies its SHA-256. Run:

```bash
source ./env.sh
apptainer exec --bind "$ROOT:$ROOT" "$EVOGUIDE_SIF" python scripts/representativeness.py
```

Outputs in `results/`: `representativeness.csv` (all blocks),
`family_summary.csv` (all 69 uniquely mapped families represented after
background filtering, plus unresolved groups and designs), `group_summary.csv`
(sensitivity comparisons), and `contact_influence.csv` (all omissions).
In the family table, `observed_rms` uses all available blocks; other energy
and shape summaries use complete blocks only.

## Proposed rules before a future cross-family test

These are prospective recommendations, not a preregistration. No new
predictor runs are part of this audit.

1. Freeze the data release, family assignments, construct-to-alignment maps,
   quality filters and predictor versions before inspecting new predictions.
   Include every eligible natural-family scaffold; report designed backgrounds
   separately. Keep SH3 as discovery data, not independent validation.
2. Require complete 20×20 standard blocks, verified WT identities and both
   sites mapped to distinct model columns. Record every exclusion, including
   insufficient alignment coverage. Do not select by coupling magnitude,
   contact chemistry, published prominence or prediction performance.
3. Require at least two distinct constructs and three distinct aligned
   contacts per primary family, reporting smaller groups descriptively.
   Collapse near-duplicate constructs before counting them. Freeze the
   clustering rule and report effective alignment depth for every family.
4. Compare the same 361 centered cells for every arm. Average paired
   differences within contacts and then equally across families. Report
   leave-one-family-out estimates, coverage, training overlap and top-tail
   enrichment. Do not tune methods on these outcomes.

The decisive test is whether the advantage persists across independently
chosen families, not whether another exceptional SH3 example can be found.
