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

[table_s2_measurements.csv](table_s2_measurements.csv) · 20,800 rows · 400 per block

Source: Tsuboyama et al. (2023), [Zenodo 7992926](https://doi.org/10.5281/zenodo.7992926)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)), `Data_tables_for_figs.zip`,
`Data_tables_for_figs/dG_for_double_mutants_Fig4.csv`. The [extractor](../scripts/extract.py)
selects complete, position-annotated `dmutv5` blocks for the
[SH3 constructs](../reference/sh3_constructs_28.fasta), excluding the circular
permutations 1TUC and 1TUD. Of the remaining 26 constructs, 24 have eligible
blocks. Each block contains one reference state, 38 single substitutions and
361 double substitutions. Rows are sorted by block ID and then amino-acid letters.

| Column | Source or calculation |
|---|---|
| `block` | Original Fig. 4 `dboule_mut_name` value (spelling in source). Example: `1YP5.pdb_dmutv5_37S:52T`. |
| `pdb` | Construct identifier before `.pdb` in `block`, e.g. `1YP5`. |
| `pos_i` | Number in the first position token after `dmutv5_`, e.g. `37`. Counts residues in the experimental construct, not alignment columns or coordinate-file residue IDs. |
| `wt_i` | Reference amino acid following `pos_i`, e.g. `S`. |
| `pos_j` | Number in the second position token, after the colon, e.g. `52`. |
| `wt_j` | Reference amino acid following `pos_j`, e.g. `T`. |
| `aa_i` | Amino acid present at `pos_i` in this cell, decoded from Fig. 4 `aa1`. It can equal `wt_i`. |
| `aa_j` | Amino acid present at `pos_j` in this cell, decoded from Fig. 4 `aa2`. It can equal `wt_j`. |
| `dG` | Original Fig. 4 `dG`: experimental stability estimate for this state. Larger values indicate greater stability. Not a difference from wild type. |
| `thermo_dynamics` | Original Fig. 4 `thermo_dynamics`: the authors' signed coupling residual (`dG` minus their `recon_dG`). Copied as published, not recalculated from the four reference states. |

The source `aa1` and `aa2` integers are **zero-based** indices into
`QENHDRKTSAGMCLVIWYFP` (0 = Q, 19 = P). The extractor checks this order
against the `ddg_` column suffixes in `dG_site_feature_Fig3.csv`. This is
not the alphabet order of the GREMLIN tensor.

## Table S1 — experimental matrices and position-pair scores

[table_s1_pairs.csv](table_s1_pairs.csv) · 52 rows · one per experimental block

The [report](../scripts/report.py) matches each construct by FASTA identifier
in `data/alignment.fasta` and checks that removing gaps reproduces the full
reference sequence. For a construct position `p`, it takes the column of the
`p`-th non-gap character in **that construct's row**. The coordinates refer
to the original 1,450-column alignment, not to the 78-column fitted tensor.

| Column | Source or calculation |
|---|---|
| `block` | Shared identifier for the 400 S2 rows summarized here. |
| `pdb` | `pdb` from that S2 block. |
| `pair` | Construct label formed as `wt_i` + `pos_i` + `-` + `wt_j` + `pos_j`, e.g. `S37-T52`. |
| `msa_i` | Alignment column corresponding to S2 `pos_i` by the mapping above. |
| `msa_j` | Alignment column corresponding to S2 `pos_j` by the same mapping. |
| `rank` | One-based data-row number in `data/coevolution_contacts.csv`, highest score first, **before** restricting to experimental pairs. The 78 modeled columns give 78 × 77 / 2 = 3,003 pairs. Ties retain alignment-pair order. |
| `zscore` | `zscore` from the same contacts row, matched by `msa_i` and `msa_j`. EvoGuide's position-pair calculation is given below. |
| `rms_kcal_mol` | Root mean square of all 400 S2 `thermo_dynamics` values in the block: `sqrt(sum(value²) / 400)`. Includes reference and single substitutions. No mean subtraction, recentering or sign filtering. |
| `aligned_pair_n` | Number of S1 rows sharing the same `(msa_i, msa_j)`, including this row. |
| `aligned_mean_rms` | Arithmetic mean of `rms_kcal_mol` over those rows, with equal weight per matrix. Repeated on each row of the group. Units: kcal/mol. |

**How EvoGuide calculates the position-pair z-score.** For each pair of
modeled columns, let `W[i,a,j,b]` be the fitted GREMLIN coupling for amino
acids `a` and `b`. The pinned [EvoGuide implementation](https://github.com/nebiolabs/EvoGuide/tree/07ef12869bce4fb70ecc22027a23801ed5305420)
uses these steps in `coevo_analysis.py`:

1. Take the Euclidean norm of the 400 raw parameters:
   `F[i,j] = sqrt(sum over a,b of W[i,a,j,b]²)`.
2. Apply average-product correction:
   `C[i,j] = F[i,j] − rowSum(F,i) × colSum(F,j) / sum(F)`.
   The denominator sums the full position-by-position matrix.
3. Take the upper triangle excluding the diagonal. Shift the 3,003 values
   by subtracting their minimum and adding 1. Apply SciPy's Box–Cox
   transformation with its exponent fitted by maximum likelihood.
4. Subtract the transformed mean and divide by the transformed population
   standard deviation. Round to six decimal places before sorting for export.

This score describes a **pair of positions**, not any specific amino-acid
combination. A negative value means below the transformed mean, not a
destabilizing interaction.

**Worked example.** 1YP5 S37–T52 and 1TG0 Y39–K57 both map to columns
806 and 1302. Both receive rank 9 and score 2.430652. Their experimental
RMS values are 0.492069 and 0.471692 kcal/mol, so both rows have
`aligned_pair_n = 2` and `aligned_mean_rms ≈ 0.481880` kcal/mol.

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
| A | S1 `zscore` | S1 `rms_kcal_mol` (kcal/mol) | One of 52 experimental matrices. The orange diamond marks 1YP5 S37–T52, not an extra observation. |
| B | S1 `zscore` | S1 `aligned_mean_rms` (kcal/mol) | One of 21 distinct `(msa_i, msa_j)` groups. Use only one row per group, regardless of `aligned_pair_n`. |

Each annotation is SciPy's Spearman correlation between the plotted x and y
values, using average ranks for ties. It uses **`zscore`, not `rank`**:
lower numerical ranks indicate higher scores. Panel A gives ρ = 0.488;
panel B gives ρ = 0.508. The leave-one-pair-out range in the main README
repeats panel A after removing all rows of one aligned pair at a time.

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
W37 **+12.849**, S37 **+9.698**, A37 **−8.902**.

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
