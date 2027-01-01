# SH3 tables and figure: data dictionary

Three supplementary tables support [Figure 3](figure_3_score_vs_stability.pdf).
[Table S2](table_s2_measurements.csv) holds the experimental measurements as
published. [Table S1](table_s1_position_pairs.csv) summarizes each 20 × 20
matrix and links it to EvoGuide; it is the source of panel A.
[Table S3](table_s3_combinations.csv) carries the two dashboard numbers for
every measured combination; it is the source of panels B and C.

**`block` joins all three tables; `(msa_i, msa_j)` joins S1 to EvoGuide.**
Neither `pdb` nor the alignment coordinates alone uniquely identify an
experimental matrix, because different constructs can map to the same pair
of alignment columns.

All residue positions and alignment columns are **1-based**. Amino acids use
one-letter codes. Energies are in kcal/mol. Scores and ranks are dimensionless.
Paths beginning with `data/` below are inside the [dashboard ZIP](evoguide_sh3.zip).
The [repository README](../README.md) describes how to rebuild the files, and
derives the two EvoGuide scores from the fitted GREMLIN tensor.

## Table S1 — experimental matrices and position-pair scores

[table_s1_position_pairs.csv](table_s1_position_pairs.csv) · 64 rows · one per experimental block

The [report](../scripts/report.py) matches each construct by FASTA identifier
in `data/alignment.fasta` and checks that removing gaps reproduces the full
reference sequence. For a construct position `p`, it takes the column of the
`p`-th non-gap character in **that construct's row**. The coordinates refer
to the original 1,450-column alignment, not to the 79-column fitted tensor.

| Column | Source or calculation |
|---|---|
| `block` | Shared identifier for the 400 S2 and S3 rows summarized here. |
| `pdb` | `pdb` from that S2 block. |
| `pair` | Construct label formed as `wt_i` + `pos_i` + `-` + `wt_j` + `pos_j`, e.g. `S37-T52`. |
| `msa_i` | Alignment column corresponding to S2 `pos_i` by the mapping above. |
| `msa_j` | Alignment column corresponding to S2 `pos_j` by the same mapping. |
| `rank` | One-based data-row number in `data/coevolution_contacts.csv`, highest score first, **before** restricting to experimental pairs. The 79 modeled columns give 79 × 78 / 2 = 3,081 pairs. Ties retain alignment-pair order. |
| `zscore` | `zscore` from the same contacts row, matched by `msa_i` and `msa_j`. The x-axis of Figure 3A. |
| `rms_kcal_mol` | Root mean square of all 400 S2 `thermo_dynamics` values in the block: `sqrt(sum(value²) / 400)`. Includes reference and single substitutions. No mean subtraction, recentering or sign filtering. The y-axis of Figure 3A for the pale points. |
| `aligned_pair_n` | Number of S1 rows sharing the same `(msa_i, msa_j)`, including this row. |
| `aligned_mean_rms` | Arithmetic mean of `rms_kcal_mol` over those rows, with equal weight per matrix. Repeated on each row of the group. The y-axis of Figure 3A for the dark points. |

**Worked example.** 1YP5 S37–T52 and 1TG0 Y39–K57 both map to columns
806 and 1302. Both receive rank 9 and score 2.438946. Their experimental
RMS values are 0.492069 and 0.471692 kcal/mol, so both rows have
`aligned_pair_n = 2` and `aligned_mean_rms ≈ 0.481880` kcal/mol. The figure
draws one dark point for the pair and two pale points for the matrices.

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
| `dG` | Original Fig. 4 `dG`: experimental stability estimate for this state. Larger values indicate greater stability. Not a difference from wild type. The y-axis of Figure 3B and 3C. |
| `thermo_dynamics` | Original Fig. 4 `thermo_dynamics`: the authors' signed coupling residual (`dG` minus their `recon_dG`). Copied as published, not recalculated from the four reference states. Aggregated to S1 `rms_kcal_mol` for Figure 3A. |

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

## Table S3 — dashboard scores for every combination

[table_s3_combinations.csv](table_s3_combinations.csv) · 25,600 rows · 400 per block

One row per measured cell, carrying the two EvoGuide numbers plotted in
Figure 3B and 3C. Blocks appear in S1 `rank` order; within a block, cells are
in alphabetical amino-acid order, so `(block, aa_i, aa_j)` joins row for row
onto S2.

| Column | Source or calculation |
|---|---|
| `block` | Shared identifier, as in S1 and S2. |
| `aa_i`, `aa_j` | Amino acids at the first and second position, as in S2. |
| `kind` | `WT` when both match the construct's reference residues, `single` when exactly one does not, `double` when neither does. Per block: 1, 38 and 361 rows. Figure 3C colours by this. |
| `coupling_z` | Signed amino-acid coupling z-score from `data/gremlin_couplings.npz`, read at the block's `(msa_i, msa_j)` and rounded to thousandths exactly as the SingleSite dashboard displays it. The x-axis of Figure 3B. |
| `msa_count` | Number of alignment rows carrying this ordered combination at those two columns, counted raw over all 38,864 sequences. The x-axis of Figure 3C, and the same number the Pairs dashboard reports. |
| `dG` | S2 `dG` for the same cell, repeated here so the table stands alone. |

`coupling_z` is a property of a pair of alignment columns, so two blocks
mapped to the same columns carry identical scores; `msa_count` likewise.
`dG` is what distinguishes them.

The Pairs dashboard shows a 21 × 21 matrix that includes a gap row and
column, and its displayed *frequency* divides by the rows where both
characters are a residue or a gap — 38,861 to 38,863 of 38,864, depending on
the column pair. That denominator does not affect `msa_count`, and the gap
cells are not measured, so S3 covers the 400 residue cells only.

## Figure 3 — dashboard scores against stability

[figure_3_score_vs_stability.pdf](figure_3_score_vs_stability.pdf) ·
[SVG](figure_3_score_vs_stability.svg) · two-column width, 7.1 × 6.3 in

Drawn by [figures.py](../scripts/figures.py) from the three tables. All
points are unstroked at 75% opacity, so overlapping measurements darken.

| Panel | x | y | Points |
|---|---|---|---|
| A | S1 `zscore` | S1 `rms_kcal_mol` (pale) and `aligned_mean_rms` (dark) | 64 matrices, 29 aligned-pair means. Pale orange marks the six matrices whose `pdb` is 1YP5, drawn last so a mean does not hide them; the leader line labels S37–T52 (columns 806/1302). |
| B | S3 `coupling_z` | S3 `dG` | The 362 rows of `1YP5.pdb_dmutv5_37S:52T` whose `kind` is not `single`. |
| C | S3 `msa_count` | S3 `dG` | All 2,400 rows of the six 1YP5 blocks, coloured by `kind`. Symmetric log x-axis, `linthresh=1`, so the 491 combinations with `msa_count = 0` stay on the plot. |

Two Spearman coefficients are printed in A, one for the 29 aligned-pair
means and one for all 64 individual matrices. Both use **`zscore`, not
`rank`**, so ties among aligned pairs are handled by the coefficient rather
than by export order. B prints one coefficient over its 362 points. C prints
none: its 2,400 points come from only six matrices, 41% of them sit at the
assay floor and 2,214 of them share a tied x value with another, so a pooled coefficient would
overstate what six matrices can support.

The same three combinations are marked in B and C — S37 / T52 (the
reference), S37W + T52S and S37C + T52C — in the colours given by `MARKED`
in [figures.py](../scripts/figures.py).
