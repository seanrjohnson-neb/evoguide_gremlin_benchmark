# SH3 tables and figures: data dictionary

Start with [Table S2](table_s2_measurements.csv) for individual experimental
measurements. [Table S1](table_s1_pairs.csv) summarizes each 20 × 20 matrix
and links it to EvoGuide. The [1YP5 table](table_1yp5.csv) follows four
cells from one of those matrices. **`block` joins S2 to S1; `(msa_i, msa_j)`
joins S1 to EvoGuide.** Neither `pdb` nor the alignment coordinates alone
uniquely identify an experimental matrix.

All residue positions and alignment columns are **1-based**. Amino acids use
one-letter codes. Energies are in kcal/mol. Scores and ranks are dimensionless.
Paths beginning with `data/` below are inside the [dashboard ZIP](evoguide_sh3.zip).
The [repository README](../README.md) describes how to rebuild the files.

## Table S2 — experimental measurements

[table_s2_measurements.csv](table_s2_measurements.csv) · 25,600 rows · 400 per block

Source: Tsuboyama et al. (2023), [Zenodo 7992926](https://doi.org/10.5281/zenodo.7992926)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)), `Data_tables_for_figs.zip`,
`Data_tables_for_figs/dG_for_double_mutants_Fig4.csv`. The [extractor](../scripts/extract.py)
selects complete `dmutv5` and `hnet` blocks for the
[SH3 constructs](../reference/sh3_constructs_28.fasta), excluding the circular
permutations 1TUC and 1TUD. All remaining 26 constructs have eligible
blocks. Each block contains one reference state, 38 single substitutions and
361 double substitutions. Rows are sorted by block ID and then amino-acid letters.

| Column | Source or calculation |
|---|---|
| `block` | Original Fig. 4 `dboule_mut_name` value (spelling in source). Example: `1YP5.pdb_dmutv5_37S:52T`. |
| `pdb` | Construct identifier before `.pdb` in `block`, e.g. `1YP5`. |
| `pos_i` | First construct position, e.g. `37` in `dmutv5_37S:52T`. For `hnet` use the first Dataset 1 substitution below. Not alignment or coordinate-file numbering. |
| `wt_i` | Reference amino acid at `pos_i`, e.g. `S`. |
| `pos_j` | Second construct position, e.g. `52`. For `hnet` use the second Dataset 1 substitution. |
| `wt_j` | Reference amino acid at `pos_j`, e.g. `T`. |
| `aa_i` | Amino acid present at `pos_i` in this cell, decoded from Fig. 4 `aa1`. It can equal `wt_i`. |
| `aa_j` | Amino acid present at `pos_j` in this cell, decoded from Fig. 4 `aa2`. It can equal `wt_j`. |
| `dG` | Original Fig. 4 `dG`: experimental stability estimate for this state. Larger values indicate greater stability. Not a difference from wild type. |
| `thermo_dynamics` | Original Fig. 4 `thermo_dynamics`: the authors' signed coupling residual (`dG` minus their `recon_dG`). Copied as published, not recalculated from the four reference states. |

The source `aa1` and `aa2` integers are **zero-based** indices into
`QENHDRKTSAGMCLVIWYFP` (0 = Q, 19 = P). The extractor checks this order
against the `ddg_` column suffixes in `dG_site_feature_Fig3.csv`. This is
not the alphabet order of the GREMLIN tensor.

### Recovering the 12 `hnet` position pairs

The other source is `Processed_K50_dG_datasets.zip` from the same Zenodo
record, member `Processed_K50_dG_datasets/Tsuboyama2023_Dataset1_20230416.csv`.
Dataset 1 covers all twelve blocks, including 2L0A, which was absent from
the combined Dataset 2/3 file. For example, the `name` field
`2L0A.pdb_hnet0_2x_D9Q|K21E` gives block `2L0A.pdb_hnet0`, reference
residues D9 and K21 and the ordered Q/E cell. The first substitution
defines the row and the second defines the column.

The extractor requires consistent positions, unique cells and exact reference
residue matches. It checks all 400 cells per recovered block against Fig. 4:
Dataset 1 `deltaG` clipped to [−1, 5] agrees with `dG` within 10⁻⁷ kcal/mol.
The bounds apply only to the cross-check. S2 retains the published Fig. 4
values, including `thermo_dynamics`. No EvoGuide scores enter this mapping.

| Construct | Recovered blocks and ordered positions |
|---|---|
| 1GL5 | `hnet1` Q24–K42; `hnet2` E25–K57 |
| 1Y0M | `hnet0` K31–E56 |
| 2BTT | `hnet0` S14–E19 |
| 2KGT | `hnet0` S13–S20 |
| 2L0A | `hnet0` D9–K21; `hnet1` D30–S32; `hnet2` R2–D31 |
| 2ROT | `hnet0` Y15–E22; `hnet1` D14–K26 |
| 4HCK | `hnet0` R39–E46 |
| 6IPY | `hnet0` E24–S41 |

## Table S1 — experimental matrices and position-pair scores

[table_s1_pairs.csv](table_s1_pairs.csv) · 64 rows · one per experimental block

The [report](../scripts/report.py) matches each construct by FASTA identifier
in `data/alignment.fasta` and checks that removing gaps reproduces the full
reference sequence. For a construct position `p`, it takes the column of the
`p`-th non-gap character in **that construct's row**. The coordinates refer
to the original 1,450-column alignment, not to the 79-column fitted tensor.

| Column | Source or calculation |
|---|---|
| `block` | Shared identifier for the 400 S2 rows summarized here. |
| `pdb` | `pdb` from that S2 block. |
| `pair` | Construct label formed as `wt_i` + `pos_i` + `-` + `wt_j` + `pos_j`, e.g. `S37-T52`. |
| `msa_i` | Alignment column corresponding to S2 `pos_i` by the mapping above. |
| `msa_j` | Alignment column corresponding to S2 `pos_j` by the same mapping. |
| `rank` | One-based data-row number in `data/coevolution_contacts.csv`, highest score first, **before** restricting to experimental pairs. The 79 modeled columns give 79 × 78 / 2 = 3,081 pairs. Ties retain alignment-pair order. |
| `zscore` | `zscore` from the same contacts row, matched by `msa_i` and `msa_j`. EvoGuide's position-pair calculation is given below. |
| `rms_kcal_mol` | Root mean square of all 400 S2 `thermo_dynamics` values in the block: `sqrt(sum(value²) / 400)`. Includes reference and single substitutions. No mean subtraction, recentering or sign filtering. |
| `aligned_pair_n` | Number of S1 rows sharing the same `(msa_i, msa_j)`, including this row. |
| `aligned_mean_rms` | Arithmetic mean of `rms_kcal_mol` over those rows, with equal weight per matrix. Repeated on each row of the group. Units: kcal/mol. |
| `wt_dG` | S2 `dG` for the reference combination. |
| `max_double_dG` | Largest S2 `dG` among the 361 states changing both identities. |
| `max_gain` | `max_double_dG` minus `wt_dG`, including negative results. |
| `severe_loss_fraction` | Number of true double mutants with `dG − wt_dG < −1` kcal/mol divided by 361. A loss of exactly 1 does not count. |
| `mean_abs_change` | Mean of `abs(dG − wt_dG)` over the 361 true double mutants (kcal/mol), retaining the published stability bounds. |
| `aligned_mean_max_gain`, `aligned_mean_severe_loss_fraction`, `aligned_mean_abs_change` | Arithmetic means of `max_gain`, `severe_loss_fraction` and `mean_abs_change`, respectively, across matrices sharing `(msa_i, msa_j)`. Repeated on each row like `aligned_mean_rms`. |
| `stabilizing_fraction` | Fraction of those 361 states with `dG` strictly above `wt_dG`. |
| `max_coupling` | Largest signed S2 `thermo_dynamics` among those 361 states. |
| `default_pair` | Most frequent ordered combination among all 399 non-reference states, including singles, using the construct's own reference. Two letters in i,j order; semicolons separate ties. |
| `default_gain` | Mean S2 `dG` of `default_pair` minus `wt_dG`. |

**How EvoGuide calculates the position-pair z-score.** For each pair of
modeled columns, let `W[i,a,j,b]` be the fitted GREMLIN coupling for amino
acids `a` and `b`. The pinned [EvoGuide implementation](https://github.com/nebiolabs/EvoGuide/tree/07ef12869bce4fb70ecc22027a23801ed5305420)
uses these steps in `coevo_analysis.py`:

1. Take the Euclidean norm of the 400 raw parameters:
   `F[i,j] = sqrt(sum over a,b of W[i,a,j,b]²)`.
2. Apply average-product correction:
   `C[i,j] = F[i,j] − rowSum(F,i) × colSum(F,j) / sum(F)`.
   The denominator sums the full position-by-position matrix.
3. Take the upper triangle excluding the diagonal. Shift the 3,081 values
   by subtracting their minimum and adding 1. Apply SciPy's Box–Cox
   transformation with its exponent fitted by maximum likelihood.
4. Subtract the transformed mean and divide by the transformed population
   standard deviation. Round to six decimal places before sorting for export.

This score describes a **pair of positions**, not any specific amino-acid
combination. A negative value means below the transformed mean, not a
destabilizing interaction.

**Worked example.** 1YP5 S37–T52 and 1TG0 Y39–K57 both map to columns
806 and 1302. Both receive rank 9 and score 2.438946. Their experimental
RMS values are 0.492069 and 0.471692 kcal/mol, so both rows have
`aligned_pair_n = 2` and `aligned_mean_rms ≈ 0.481880` kcal/mol.

## Table S3 — SingleSite scenarios

[table_s3_single_site.csv](table_s3_single_site.csv) · 2,432 rows, 38 per block

| Column | Definition |
|---|---|
| `block` | S1/S2 experimental identifier. |
| `fixed_site`, `fixed_aa` | S2 site `i` or `j` and the non-reference amino acid held fixed. |
| `start_dG` | S2 `dG` with the other site at its reference identity. |
| `best_dG` | Maximum S2 `dG` over the 19 non-reference partners at the other site. |
| `visible_n` | Number of those 19 with absolute S4 `z` at least 3. |
| `absolute_partner`, `signed_partner` | Amino acids maximizing absolute or signed S4 `z`, respectively, without thresholding. Semicolons separate ties. |
| `absolute_gain`, `signed_gain` | Mean `dG` of the corresponding top partners minus `start_dG`. |
| `absolute_rank`, `signed_rank` | Mean experimental rank of those partners within the 19, descending by `dG`, ties assigned average rank. Percentile = (19 − rank)/18. |

## Table S4 — double mutants

[table_s4_double_mutants.csv](table_s4_double_mutants.csv) · 23,104 rows, 361 per block

| Column | Definition |
|---|---|
| `block`, `aa_i`, `aa_j`, `dG` | S2 fields restricted to substitutions at both sites. |
| `gain` | `dG` minus S1 `wt_dG`. |
| `count` | Number of alignment rows containing this exact pair at S1 `msa_i`, `msa_j`. |
| `marginal_product` | Product of the two individual residue counts across all 38,864 rows. Dividing by depth squared gives the independent frequency and leaves ranks unchanged. |
| `z` | Signed SingleSite coupling in the upper triangle at these columns and amino acids, rounded to thousandths as in Figure 2B. |
| `experimental_rank`, `joint_rank`, `independent_rank`, `signed_rank` | Descending ranks of `dG`, `count`, `marginal_product` and `z`, respectively, among the 361. Best is 1; ties use midranks. |

## Table S5 — SingleSite scores

[table_s5_single_site_scores.csv](table_s5_single_site_scores.csv) · 25,600 rows, 400 per block

| Column | Definition |
|---|---|
| `block`, `aa_i`, `aa_j` | S2 fields: one measured block and one amino-acid combination at S1 `msa_i`, `msa_j`. All 400 appear, including the reference and the 38 single substitutions that S4 leaves out. |
| `z` | Signed SingleSite coupling in the upper triangle at these columns and amino acids, rounded to thousandths as the dashboard packs it. |

S4 `z` repeats the 23,104 rows of this table that substitute at both sites,
and [report.py](../scripts/report.py) checks that the two agree. These are
EvoGuide scores, not measurements: join on `block`, `aa_i` and `aa_j` to pair
them with S2 `dG`.

## Screening methods

[screening.py](../scripts/screening.py) uses raw counts (no sequence
weights), including zero-count candidates. Scores are sorted descending.
SingleSite restricts S4 to the fixed substitution, reranks the remaining
partners and additionally tests absolute `z`. Both views use each construct's
own reference, not necessarily the dashboard's 1YP5 reference. These are
reconstructed rankings, not lists exported by the default views.

For each budget `k`, take the best measured `dG` among the first `k`
variants minus the starting `dG`. Do not include the starting sequence as
a free pick. Average the 38 SingleSite scenarios within each block, then
average blocks equally. A hit beats WT strictly; reaching WT includes ties.
Recovering an optimum means including **any** state tied for maximum `dG`,
even if below WT. Published bounds are retained (3,084 S4 states at −1
and 16 at 5 kcal/mol); differences near these limits may be unresolved.

Within a score tie of size `n`, consider every subset of `k` remaining
picks equally likely. In ascending stability order the probability that
ordinal `j` is the highest selected is `choose(j−1,k−1)/choose(n,k)`.
Compare that state with the best already selected before the tie. This
also gives the random baseline by treating the entire list as tied.
Expected hit fractions use the proportional share of hits within the tie.
For positive S1 `max_gain`, expected picks to 90% of that gain equal
one plus the sum over budgets 1–360 of the probability of still falling short.
The report prints selected budgets and repeats key comparisons after
dropping each construct or aligned pair separately.

## 1YP5 — four experimental states

[table_1yp5.csv](table_1yp5.csv) · 4 rows · S2 block `1YP5.pdb_dmutv5_37S:52T`

| Column | Source or calculation |
|---|---|
| `aa37` | S2 `aa_i` at residue 37 of 1YP5: S or W. |
| `aa52` | S2 `aa_j` at residue 52 of 1YP5: T or S. |
| `count` | Number of alignment rows with exactly `aa37` at column 806 **and** `aa52` at column 1302. Each row counts once; no GREMLIN sequence weights. |
| `dG` | S2 `dG` for this block and ordered amino-acid combination. |
| `change_vs_wt` | This row's `dG` minus the S/T reference `dG` (1.6633239747244408). Positive means more stable than the reference. |

The order is S/T, W/T, S/S, W/S. A slash separates positions 37 and 52;
**W/T means tryptophan/threonine, not wild type**. S/T is the wild type.

## Figure 1 — SH3 position pairs

[PDF](figure_1_sh3.pdf) · [SVG](figure_1_sh3.svg)

| Panel | Horizontal axis | Vertical axis | One point represents |
|---|---|---|---|
| A | S1 `zscore` | RMS coupling (kcal/mol) | S1 `rms_kcal_mol` or its aligned mean. Pale orange marks the six matrices whose `pdb` is 1YP5, drawn last so a mean does not hide them; the leader line labels S37–T52 (MSA columns 806/1302). The highlight adds no observation. |
| B | S1 `zscore` | Best double minus WT (kcal/mol) | S1 `max_gain` or its aligned mean. |
| C | S1 `zscore` | Fraction losing more than 1 kcal/mol vs WT | S1 `severe_loss_fraction` or its aligned mean. |
| D | S1 `zscore` | Mean absolute change vs WT (kcal/mol) | S1 `mean_abs_change` or its aligned mean. |
| E | Partners screened, 1–19 | Mean best `dG` minus S3 `start_dG` (kcal/mol) | One budget and ranking rule across all scenarios. |
| F | Doubles screened, 1–361 (log scale) | Mean best `dG` minus S1 `wt_dG` (kcal/mol) | One budget and ranking rule across all blocks. |

In A–D, dark points are the 29 aligned means; pale points are the 64
underlying matrices. All are drawn at 75% opacity, so overlapping observations
darken; a singleton mean sits directly on its one individual point.
Each panel reports two Spearman correlations: one for the 29 aligned-pair
means and one for all 64 individual matrices. Both use **`zscore`, not
`rank`**, with average ranks for ties. The leave-one-pair-out
range for coupling repeats that matrix-level calculation after removing all
rows of one aligned pair at a time. E–F still weight each matrix equally.

## Figure 2 — reading the 1YP5 dashboards

[PDF](figure_2_1yp5.pdf) · [SVG](figure_2_1yp5.svg)

All four panels use horizontal bars. The vertical axis lists categories.
Orange identifies the position pair, partner, or state followed in the example.

| Panel | Horizontal axis (bar length and direction) | Vertical axis (top to bottom) |
|---|---|---|
| A · Coevolution | S1 position-pair `zscore`, as in Figure 1. | All six S1 `pair` labels with `pdb = 1YP5`, in ascending global `rank` order. |
| B · SingleSite | Signed z-score of an individual GREMLIN amino-acid coupling to serine at reference position 52. Negative scores extend left. | Three highest-magnitude partners after the dashboard filters below. Labels are partner amino acid followed by 1YP5 position. |
| C · Pairs | Sequence counts, not percentages or z-scores. First two bars use `count` from the 1YP5 table. The third is the calculated expectation below. | Reference S/T, observed W/S, expected W/S under independence. |
| D · MegaScale | Measured `dG` from the 1YP5 table (kcal/mol), **not** `change_vs_wt` or `thermo_dynamics`. | S/T, W/T, S/S and W/S, in table order. |

### B. Signed SingleSite scores

`data/gremlin_couplings.npz` contains `scores`, `alphabet`, `ref_pos` and
`msa_pos`. EvoGuide's `couplings.py` standardizes individual fitted `W`
entries by subtracting the global mean and dividing by the population standard
deviation across all scored position pairs and amino-acid combinations.
Self-pairs are excluded. Unlike panel A, there is no norm, average-product
correction or Box–Cox transformation.

The [report](../scripts/report.py) reproduces the full HTML payload's
upper-triangle lookup and rounding to thousandths. It fixes residue 52 to
S, excludes position 52 itself and reference-gap positions, keeps
`|score| ≥ 3`, and sorts by decreasing absolute score. Reference amino acids
are allowed (“Mutations only” off). The first three signed values are
W37 **+12.920**, S37 **+9.748**, A37 **−8.905**.

### C. Expected alignment count

For these two columns the frequency matrix accepts standard amino acids and
gaps, excluding two rows with unknown symbols. Of 38,862 valid rows, 22,239
have W at column 806 and 10,776 have S at column 1302. Under independence:

`expected W/S = 22,239 × 10,776 / 38,862 = 6,166.63`, displayed as **6,167**.

The observed counts are **180** for S/T and **8,008** for W/S. The report
checks both against `ref_pair_count` and `nonref_pair_count` in
`data/pairs_pairs_all_nonref.csv`. The expected bar is calculated from the
valid-row marginals, not from the rounded frequencies in that export.

### D. Interaction shown below the panels

The four-state interaction is the difference between the effect of S37W
with serine at 52 and its effect with threonine at 52:

`[dG(W/S) − dG(S/S)] − [dG(W/T) − dG(S/T)] = +1.391 kcal/mol`.

This measures departure from additivity. The double substitution's change
from reference is instead `dG(W/S) − dG(S/T) = +0.274 kcal/mol`. Neither
quantity is the W/S cell's published `thermo_dynamics` value. The
[plotting script](../scripts/figures.py) labels scores and energies to three
decimal places and counts to the nearest integer; the cycle uses the
unrounded experimental values.

## Figure 3 — scores against stability inside 1YP5

[PDF](figure_3_score_vs_stability.pdf) · [SVG](figure_3_score_vs_stability.svg)

| Panel | Horizontal axis | Vertical axis | One point represents |
|---|---|---|---|
| A | S1 `zscore` | RMS coupling (kcal/mol) | Identical to Figure 1A; both call `pair_score_panel` in [figures.py](../scripts/figures.py). Only A adds a legend. |
| B | S5 `z` | S2 `dG` (kcal/mol) | One amino-acid combination of block `1YP5.pdb_dmutv5_37S:52T`. The 362 rows keep both reference residues or replace both; the 38 single substitutions are dropped. |
| C | Joint count in the alignment | S2 `dG` (kcal/mol) | One amino-acid combination of any of the six blocks whose `pdb` is 1YP5, all 400 per block. |

B takes its scores from S5, so the reference combination is included; S4
covers only the 361 doubles. C counts the exact pair of residues at S1
`msa_i`, `msa_j` across the 38,864 alignment rows, the same count as S4
`count`, which again exists only for the doubles. C uses a symmetric log
axis with its linear threshold at one sequence, so the 491 combinations no
sequence carries are drawn at zero rather than dropped.

The three combinations marked in both B and C are the reference S/T, the
case-study double W/S, and C/C, the most stable cell in the block. Panel C
colours every point by how many sites differ from the reference; the three
marks override that colour. B reports a Spearman coefficient and C does not:
C pools six matrices that are not independent, 40.7% of its `dG` values sit
at the assay floor, and 491 of its counts are tied at zero.

