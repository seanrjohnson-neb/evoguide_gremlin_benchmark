# Exploring SH3 coevolution with EvoGuide

**[Download the complete EvoGuide dashboard](paper/evoguide_sh3.zip)** ·
[Figure 1](paper/figure_1_sh3.pdf) · [Figure 2](paper/figure_2_1yp5.pdf) ·
[Figure 3](paper/figure_3_score_vs_stability.pdf) ·
[Table S1](paper/table_s1_pairs.csv) · [Table S2](paper/table_s2_measurements.csv) ·
[Table S3](paper/table_s3_single_site.csv) · [Table S4](paper/table_s4_double_mutants.csv) ·
[Table S5](paper/table_s5_single_site_scores.csv)

## Do strongly coevolving positions show stronger experimental coupling?

Across 29 distinct pairs of alignment columns, higher EvoGuide position-pair
scores were associated with larger mean experimental coupling magnitudes
(Spearman ρ = **0.335**). We averaged the 64 matrices from 26 SH3 constructs
within aligned pairs so each EvoGuide prediction counts once. Giving each
matrix equal weight instead gave ρ = **0.286**. Omitting one aligned
pair at a time gave matrix-level correlations of 0.162–0.376.

The matrix-level association is sensitive to which experiments are included. With the
same fit, ρ was 0.488 for the 52 `dmutv5` blocks and 0.189 for the 12 `hnet`
blocks. We report all 64 together as the primary result.

`dmutv5` and `hnet` are labels from the MegaScale experiment, not EvoGuide
settings. In both groups, a **block** is a 20 × 20 matrix covering all 400
amino-acid combinations at two positions in one construct. Both groups
report stability and thermodynamic coupling in **kcal/mol** using the
same [definitions and formulas](#experimental-values-and-units). The labels
differ in how they identify those positions:

- **`dmutv5`** gives the reference residues and positions directly.
  For example, `1YP5.pdb_dmutv5_37S:52T` means S37 and T52 in 1YP5.
- **`hnet`** uses a numbered identifier within a construct. For example,
  `2L0A.pdb_hnet0` does not give the positions. We recovered D9 and K21
  from [the original variant names](paper/README.md#recovering-the-12-hnet-position-pairs).

[Tsuboyama et al.](https://doi.org/10.1038/s41586-023-06328-6) manually
selected some polar interactions based on single-mutant stability data and
used the `confind` program to select other structural contacts. Their Methods
do not explicitly map these two selection strategies to the labels, so we
do not interpret the difference in correlations as a comparison of
hydrogen bonds versus other contacts.

## Do the rankings help prioritize variants?

![Coupling, stabilization opportunity, destabilization risk, mutational sensitivity and screening curves](paper/figure_1_sh3.svg)

**Figure 1.** A–D show 64 individual matrices (pale points) and 29 aligned-pair
means (dark points), drawn semi-transparent so that overlapping observations
darken. Pale orange in A marks the six matrices measured in 1YP5; the label
points to S37–T52, the case study below. E and F show the mean stability
change of the best variant screened at each budget relative to the starting
single mutant (E) or wild type (F). F uses a logarithmic horizontal axis.

**Coevolution (A–D).** Spearman correlations with the position-pair z-score:

| Experimental outcome | 29 aligned-pair means (ρ) | 64 matrices (ρ) |
|---|---:|---:|
| A. Coupling magnitude: RMS across all 400 states | 0.335 | 0.286 |
| B. Stabilization opportunity: best double minus WT | 0.005 | 0.136 |
| C. Destabilization risk: fraction losing more than 1 kcal/mol vs WT | 0.073 | −0.141 |
| D. Mutational sensitivity: mean absolute change from WT | 0.054 | −0.302 |

For B–D we first summarize the 361 true double mutants in each matrix.
Only 40 of 64 matrices contained a stabilizing double mutant. Across
aligned pairs, the score showed little monotonic association with either
stabilization opportunity or destabilization risk. The sign changes in C
and D show how strongly the result depends on weighting repeated positions.
The 1 kcal/mol threshold is descriptive; the assay floor can understate
the magnitude of large losses in D.

**SingleSite (E).** Fix each of 19 substitutions at either site and rank
the 19 substitutions at the other measured site. Across 2,432 such scenarios,
the first partner by absolute z-score had median experimental rank 6 of 19.
The table shows what screening three partners would recover. Improving
the starting mutant is much easier than regaining wild-type stability.

| Three partners ranked by | Improve starting single | Reach or exceed WT | Include best partner | Mean best gain vs single (kcal/mol) |
|---|---:|---:|---:|---:|
| Absolute z-score | 52.0% | 8.6% | 29.5% | +0.035 |
| Signed z-score | 48.0% | 9.8% | 23.0% | −0.087 |
| Joint count | 53.7% | 9.4% | 33.7% | +0.067 |
| Independent frequencies | 56.3% | 8.8% | 41.4% | +0.117 |
| Random | 42.3% | 7.2% | 16.4% | −0.227 |

This tests partner **identity**, not discovery of the partner position.
The curves remove the display threshold: only 787/2,432 scenarios had
any alternative at that site passing the default absolute z-score cutoff
of 3. Even among those, the first by magnitude averaged −0.366 kcal/mol
relative to the starting single. Conservation alone was competitive or
better on several endpoints.

**Pairs (F).** The most frequent non-reference combination (the default
rule, allowing single substitutions) beat WT in 10/64 matrices. Separately,
we extended the count ranking to all 361 true double mutants per matrix:

| Ten doubles ranked by | Stabilizing picks | At least one beats WT | Include best double | Mean best gain vs WT (kcal/mol) |
|---|---:|---:|---:|---:|
| Joint count | 9.7% | 32.8% | 28.1% | −0.239 |
| Independent frequencies | 8.8% | 26.6% | 21.9% | −0.320 |
| Signed z-score | 7.8% | 34.4% | 18.8% | −0.308 |
| Random | 3.2% | 18.6% | 3.2% | −0.949 |

Joint counts recovered an optimum in 18/64 screens, but even the best
of ten was below WT on average. In the 40 matrices with positive gains,
reaching 90% of the available gain took 114 picks on average by joint
count versus 164 at random.

**Sensitivity.** Excluding 1YP5, mean best gain over random was +0.272
kcal/mol for absolute z at three partners and +0.724 for joint count at
ten doubles. Omitting each construct or each aligned pair in turn gave
ranges of +0.167 to +0.284 and +0.568 to +0.786, respectively. These are
sensitivity ranges, not confidence intervals. Scenarios reuse observations
and the 64 matrices are not independent. All results are retrospective,
with equal weight per matrix and exact averaging over random draws and
score ties. See the [screening methods](paper/README.md#screening-methods).

## One interaction through three dashboards

In the yeast Myo5 SH3 domain (1YP5), S37–T52 ranked ninth among 3,081 modeled
column pairs and first among the six with complete experimental matrices for
this construct. It also had the largest measured coupling RMS of those six
(0.492 kcal/mol). The dashboards show the same interaction at three scales:

| View | How to reproduce the example | What the view shows |
|---|---|---|
| Coevolution | Select S37–T52, MSA columns 806 and 1302. | Position-pair z-score **2.439**. The W/S cell occurs 8,008 times versus 6,167 expected under independence. |
| SingleSite | Select position 52 and click the serine bar. Keep the default absolute-score sort and hide reference gaps. | W37 is the first partner, with signed amino-acid coupling z-score **+12.920**. |
| Pairs | Filter reference positions to 37 and 52 in “Show all non-reference pairs”. | W/S is the most frequent alternative (8,008 sequences, 20.6%); the reference S/T occurs 180 times. |

These views share an alignment; they are not independent validations.
Experimentally, each single substitution reduced measured stability, but the
double substitution was **0.274 kcal/mol above the reference**. The four
measurements give a WT-referenced interaction of **+1.391 kcal/mol**.
This retrospective example illustrates compensation, not a prospective hit
rate or a test of retained biological function.

![Six measured pairs, three SingleSite partners, alignment counts and experimental stability](paper/figure_2_1yp5.svg)

**Figure 2.** A–C summarize dashboard exports, not screenshots. D shows the
four measured states from the same MegaScale matrix. Residues are listed in
position order 37/52. [Download the four-state table](paper/table_1yp5.csv).

| Residues | Measured ΔG | Change from reference (kcal/mol) |
|---|---:|---:|
| S/T (reference) | 1.663 | 0.000 |
| W/T | 0.820 | −0.843 |
| S/S | 1.388 | −0.275 |
| W/S | 1.937 | +0.274 |

## How far do the scores track stability inside 1YP5?

Figure 2 follows one interaction that worked. Figure 3 asks how typical it
is, by scoring every measured combination in the same construct rather than
the four states of the case study.

![Coupling magnitude, SingleSite score against stability, and alignment count against stability](paper/figure_3_score_vs_stability.svg)

**Figure 3.** A repeats Figure 1A, with the six matrices measured in 1YP5
in pale orange. B plots the 362 combinations of the S37–T52 block that keep
both reference residues or replace both: signed SingleSite score against
measured ΔG. The 38 single substitutions are left out. C plots all 2,400
combinations of the six 1YP5 matrices against their joint count in the
alignment, on a symmetric log axis so that the 491 combinations no sequence
carries stay on the plot. The same three combinations are marked in B and C.
ΔG is an absolute unfolding free energy, not a change from the reference.

**SingleSite (B).** Over the 362 combinations the signed score and ΔG gave
ρ = **0.161**. S37W + T52S, the case study, ranked **first of 361** doubles
by signed score, by joint count and by independent frequency, and **tenth**
by measured ΔG. The most stable combination in the block was S37C + T52C at
**4.785 kcal/mol**, 3.122 above the reference, with a score of −0.808. The
score that picks the case study first does not pick the best variant.

**Pairs (C).** Rare combinations are mostly the ones the assay could not
measure, and the gradient is steady:

| Sequences carrying the combination | Combinations | At the assay floor | Median ΔG (kcal/mol) |
|---|---:|---:|---:|
| 0 | 491 | 58.5% | −1.000 |
| 1–9 | 908 | 51.8% | −1.000 |
| 10–99 | 699 | 25.6% | +0.255 |
| 100–999 | 269 | 14.5% | +0.877 |
| 1,000 or more | 33 | 3.0% | +1.630 |

It is a gradient and not a rule: one combination at the floor is carried by
1,112 sequences. The two extremes run the other way. Both combinations
above 3.6 kcal/mol in 1YP5 are double cysteines — S37C + T52C at 4.785 and
F9C + Y54C at 4.421 — carried by 10 and 7 sequences. C/C is not generally
stabilizing here: across the six matrices it ranges from +3.122 to −2.587
relative to each reference, which is what a disulfide that only forms at
some geometries would look like. The six reference combinations sit within
0.19 kcal/mol of one another, from 1.587 to 1.776, while their counts span
180 to 13,493 and their rank by count runs from 1st to 38th of 400.

**Why C carries no correlation coefficient.** One is computable, ρ = 0.476
pooled, but it would overstate what the panel shows. The 2,400 points come
from six matrices that each share a reference and a baseline, so the
independent units number six, not 2,400, and the six matrices separately
give 0.171 to 0.633. Of the ΔG values, 976 of 2,400 (40.7%) sit at the assay
floor of −1.000 and are censored rather than measured, and 491 of the counts
are the single tied value zero. Panel B reports ρ for one matrix, where the
pooling problem does not arise, though 100 of its 362 points (27.6%) are
also at the floor.

These panels reuse the observations behind Figures 1 and 2 and cover one
construct. They describe how the scores behaved here, not how they would
rank variants prospectively.

## Which SH3 constructs contributed to the analysis?

Of the [28 reference constructs](reference/sh3_constructs_28.fasta), **26
were included in the alignment and all 26 contributed to the 64 matrices in
Figure 1**. The [MegaScale Fig. 4 source table](https://doi.org/10.5281/zenodo.7992926)
contains 69 complete 20 × 20 matrices for these constructs. Both matrix
count columns below give totals for the entire row.

| Included per construct | Constructs | Construct count | Complete matrices | In Figure 1 | Reason for exclusion |
|---|---|---:|---:|---:|---|
| 6 | 1YP5 | 1 | 6 | 6 | None |
| 5 | 1GL5, 2BTT, 2KGT | 3 | 15 | 15 | None |
| 4 | 1Y0M, 1ZLM, 2M0Y, 2ROT | 4 | 16 | 16 | None |
| 3 | 2L0A, 4HCK, 6NMW | 3 | 9 | 9 | None |
| 2 | 1H92, 1TG0, 2CDT | 3 | 6 | 6 | None |
| 1 | 1E6H, 1H8K, 1PWT, 1QKX, 1QLY, 1SRM, 2KXD, 2LJ3, 2LP5, 5ECA, 5FW9, 6IPY | 12 | 12 | 12 | None |
| Excluded before alignment | 1TUC | 1 | 1 | 0 | Circular permutation; excluded W23–F34 |
| Excluded before alignment | 1TUD | 1 | 4 | 0 | Circular permutation; excluded F4–W54 and `hnet1`, `hnet2`, `hnet3` |
| **Total** | | **28** | **69** | **64** | **5 excluded** |

Circular permutation changes
the linear order of residues relative to the other constructs, so 1TUC and
1TUD were left out of the shared sequential alignment (5 matrices).
For all 12 complete `hnet` blocks in the remaining constructs, the original
Dataset 1 variant names supply the positions omitted from the Fig. 4 block
IDs. All 4,800 cells agree with the reported stability values after matching
the Fig. 4 bounds. See the [data dictionary](paper/README.md) for details.

## Why use 1YP5 as the case study?

**1YP5 has the most complete experimental matrices of any construct in this
dataset.** A reader can recover the example without sorting by experimental
outcome: choose the construct with the most measured pairs, take its
highest-ranked measured pair in Coevolution, then look up the most frequent
non-reference combination in Pairs. This gives 1YP5, S37–T52 and W/S.
This rationale is retrospective, not a prespecified selection rule.

For the within-construct comparison only, the table shows the 11 constructs
with at least three eligible matrices. The other 15 measured constructs remain
in Figure 1 and [Table S1](paper/table_s1_pairs.csv). The global rank is among 3,081
modeled column pairs. The last column ranks the same pair by experimental
coupling RMS **within that construct**, with 1 denoting the largest RMS.

| Construct | Measured pairs | Highest-ranked measured pair | Global GREMLIN rank | RMS rank within construct |
|---|---:|---|---:|---:|
| **1YP5** | **6** | **S37–T52** | **9** | **1/6** |
| 1GL5 | 5 | E25–K57 | 45 | 5/5 |
| 2BTT | 5 | D10–K24 | 27 | 2/5 |
| 2KGT | 5 | S13–S20 | 1 | 4/5 |
| 1Y0M | 4 | K31–W37 | 97 | 2/4 |
| 2M0Y | 4 | F57–I62 | 7 | 2/4 |
| 1ZLM | 4 | T40–T45 | 10 | 4/4 |
| 2ROT | 4 | D14–K26 | 6 | 4/4 |
| 2L0A | 3 | D9–K21 | 6 | 3/3 |
| 4HCK | 3 | R39–E46 | 10 | 2/3 |
| 6NMW | 3 | I50–V55 | 7 | 1/3 |

S37–T52 ranked sixth by RMS across all 64 matrices. Its compensation pattern
was unusual. In a retrospective check of all 64 matrices using each construct
as the reference, only this example met all four conditions:

1. The most frequent non-reference combination changed both residues.
2. The coupling score was at least +3 and ranked first by absolute magnitude
   in SingleSite in at least one direction, with reference gaps hidden.
3. Each single substitution had lower measured stability than the reference.
4. The double substitution had higher measured stability than the reference.

**The overall association persists without the example.** Repeating the
matrix-level coupling correlation after excluding all six 1YP5 matrices gave ρ = **0.278**
(58 matrices), compared with **0.286** for all 64. In a separate check,
excluding both matrices mapped to columns 806 and 1302 (1YP5 S37–T52 and
1TG0 Y39–K57) gave ρ = **0.235** (62 matrices). These checks concern the
association between position scores and coupling magnitude, not how often
compensation occurs.

## Explore or reproduce

Unzip the dashboard and open `navigation.html` in a current browser. Keep the
files together. The three featured views embed their data; the optional
Network view loads D3 from a CDN. The archive also contains the GroupSim
builder, alignment, fit parameters, contacts, coupling tensor and pair tables.

To rebuild from the repository root on Linux with Bash, gzip, GNU coreutils
and Apptainer (CPU only, user namespaces enabled):

```bash
./run.sh                 # build the image, fit GREMLIN, generate dashboards and report
./run.sh --report-only   # reuse results/dashboard/ without fitting
```

To generate just the dashboards with EvoGuide installed, run the same
command as [run.sh](run.sh) from the repository root:

```bash
mkdir -p results
gzip -dc reference/SH3_FAMSA_alignment.fasta.gz > results/SH3_FAMSA_alignment.fasta
evoguide-coevo results/SH3_FAMSA_alignment.fasta \
    --outdir results/dashboard --gap-cutoff 0.65 --eff-cutoff 0.8 \
    --opt-iter 100 --min-sep 0 --no-filter-on-ref --generate-pairwise --couplings full
```

The first `./run.sh` invocation downloads the image dependencies. The alignment and experimental
data are included. The [image definition](containers/evoguide.def) pins
[EvoGuide](https://github.com/nebiolabs/EvoGuide/tree/07ef12869bce4fb70ecc22027a23801ed5305420)
by commit and archive checksum. The [launcher](run.sh) uses 38,864 sequences,
1,450 input columns, a 65% gap cutoff, 80% identity reweighting, 100 iterations,
minimum separation zero and no reference filtering. The cutoff includes column
1036 (63.85% gaps), needed for 1GL5 Q24–K42. Of 79 modeled columns,
24 have a gap in 1YP5. Mapping therefore uses **1-based MSA columns**, not
1YP5 residue numbers. Generated publication files are in [paper/](paper/).

### Experimental values and units

For both `dmutv5` and `hnet`, [Table S2](paper/table_s2_measurements.csv)
copies two values per amino-acid combination $(a,b)$ from the MegaScale
Fig. 4 table. Dataset 1 supplied the missing `hnet` positions and a check
on the stability values; it did not replace either measurement.

| Column | Units | Meaning |
|---|---|---|
| `dG` | kcal/mol | Estimated unfolding free energy for this sequence. Higher means more stable. This is not a change from the reference. |
| `thermo_dynamics` | kcal/mol | Signed coupling residual: observed stability minus the authors' reconstruction from independent site contributions (`recon_dG`). |

Writing $G_{ab}$ for `dG` and $\widehat{G}_{ab}$ for `recon_dG`, the
published coupling is

$$
C_{ab} = G_{ab} - \widehat{G}_{ab}.
$$

A positive residual means the combination is more stable than the model
expects, not necessarily more stable than the reference. For reference
residues $(x,y)$, the change in stability is instead $G_{ab} - G_{xy}$.

Figure 1A compares the dimensionless EvoGuide position-pair z-score with
the root mean square (RMS) of the published residuals in **kcal/mol**:

$$
\mathrm{RMS} = \sqrt{\frac{1}{400}\sum_{a=1}^{20}\sum_{b=1}^{20} C_{ab}^{2}}.
$$

Both sums run over the 20 amino acids. We include the reference, 38 single
substitutions and 361 double substitutions without recentering or rescaling
either group.

### Data and calculations

- **Table S1** joins dashboard scores and global ranks to experimental blocks.
  Panels A–D average matrix summaries within aligned pairs, not individual
  cells. See [report.py](scripts/report.py).
- **Table S2** contains all 25,600 cells, including reference and single-mutant
  states, in the 52 complete `dmutv5` and 12 complete `hnet` blocks.
  The [reference sequences](reference/sh3_constructs_28.fasta) match the
  ungapped experimental rows in the [frozen FAMSA alignment](reference/SH3_FAMSA_alignment.fasta.gz)
  after excluding circular permutations 1TUC and 1TUD.
- **Table S5** gives the signed SingleSite coupling score for each of those
  25,600 cells, the reference and single substitutions included. Table S4
  carries the same score for the 23,104 cells that substitute at both sites.
- **Case study.** The position score summarizes a GREMLIN coupling matrix;
  SingleSite displays individual signed terms. The alignment expectation is
  the product of the two marginal counts divided by 38,862 valid rows
  (gaps included, two rows with unknown symbols excluded). Pairs reports raw
  counts, not GREMLIN scores. The experimental cycle is
  ΔG(W/S) − ΔG(W/T) − ΔG(S/S) + ΔG(S/T), using unrounded `dG` values.
  This is distinct from the published matrix used for RMS.

### Provenance

Table S2 is an attributed subset of Tsuboyama et al. (2023),
[*Mega-scale experimental analysis of protein folding stability in biology and design*](https://doi.org/10.1038/s41586-023-06328-6),
[Zenodo 7992926](https://doi.org/10.5281/zenodo.7992926), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The [extractor](scripts/extract.py) checks both archive SHA-256 hashes, decodes Fig. 4
residue indices using the Fig. 3 column order and retains the original block IDs.
Optional independent rebuild with Python 3:

```bash
curl -fL https://zenodo.org/records/7992926/files/Data_tables_for_figs.zip -o Data_tables_for_figs.zip
curl -fL https://zenodo.org/records/7992926/files/Processed_K50_dG_datasets.zip -o Processed_K50_dG_datasets.zip
python3 scripts/extract.py Data_tables_for_figs.zip Processed_K50_dG_datasets.zip
```

Reproduction starts from the supplied alignment, not the upstream sequence
search. Repository code: [GPL-3.0](LICENSE). Dashboard software: EvoGuide,
GPL-3.0-or-later, linked above.
