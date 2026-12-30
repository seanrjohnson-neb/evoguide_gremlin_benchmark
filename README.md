# Exploring SH3 coevolution with EvoGuide

**[Download the complete EvoGuide dashboard](paper/evoguide_sh3.zip)** ·
[Figure 1](paper/figure_1_sh3.pdf) · [Figure 2](paper/figure_2_1yp5.pdf) ·
[Table S1](paper/table_s1_pairs.csv) · [Table S2](paper/table_s2_measurements.csv)

## Do strongly coevolving positions show stronger experimental coupling?

Across 52 experimentally measured position pairs in 24 SH3 constructs, higher
EvoGuide position-pair scores were associated with larger thermodynamic
couplings (Spearman ρ = **0.488**). The 52 measurements map to only 21 distinct
pairs of alignment columns. Averaging the experimental magnitudes within each
aligned pair gave a similar association (ρ = **0.508**). Omitting one aligned
pair at a time gave matrix-level correlations of 0.321–0.577.

![Measured coupling versus GREMLIN position-pair score, by matrix and by aligned pair](paper/figure_1_sh3.svg)

**Figure 1.** Each point represents one complete experimental matrix (A) or
the mean of matrix RMS values for one aligned pair (B). The diamond marks
the example below. Larger RMS indicates stronger interactions of either sign,
not necessarily greater stability. These are descriptive results for a
preselected subset of one family, not 52 independent tests.

## One interaction through three dashboards

In the yeast Myo5 SH3 domain (1YP5), S37–T52 ranked ninth among 3,003 modeled
column pairs and first among the six with complete experimental matrices for
this construct. It also had the largest measured coupling RMS of those six
(0.492 kcal/mol). The dashboards show the same interaction at three scales:

| View | How to reproduce the example | What the view shows |
|---|---|---|
| Coevolution | Select S37–T52, MSA columns 806 and 1302. | Position-pair z-score **2.431**. The W/S cell occurs 8,008 times versus 6,167 expected under independence. |
| SingleSite | Select position 52 and click the serine bar. Keep the default absolute-score sort and hide reference gaps. | W37 is the first partner, with signed amino-acid coupling z-score **+12.849**. |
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

## Why use 1YP5 as the case study?

**1YP5 has the most complete experimental matrices of any construct in this
dataset.** A reader can recover the example without sorting by experimental
outcome: choose the construct with the most measured pairs, take its
highest-ranked measured pair in Coevolution, then look up the most frequent
non-reference combination in Pairs. This gives 1YP5, S37–T52 and W/S.
This rationale is retrospective, not a prespecified selection rule.

The table shows all eight constructs with at least three complete matrices
in [Table S1](paper/table_s1_pairs.csv). The global rank is among 3,003
modeled column pairs. The last column ranks the same pair by experimental
coupling RMS **within that construct**, with 1 denoting the largest RMS.

| Construct | Measured pairs | Highest-ranked measured pair | Global GREMLIN rank | RMS rank within construct |
|---|---:|---|---:|---:|
| **1YP5** | **6** | **S37–T52** | **9** | **1/6** |
| 2M0Y | 4 | F57–I62 | 7 | 2/4 |
| 1ZLM | 4 | T40–T45 | 10 | 4/4 |
| 2BTT | 4 | D10–K24 | 28 | 2/4 |
| 2KGT | 4 | W9–Y58 | 90 | 4/4 |
| 6NMW | 3 | I50–V55 | 7 | 1/3 |
| 1GL5 | 3 | K31–W37 | 97 | 3/3 |
| 1Y0M | 3 | K31–W37 | 97 | 2/3 |

S37–T52 ranked fifth by RMS across all 52 matrices. Its compensation pattern
was unusual. In a retrospective check of all 52 matrices using each construct
as the reference, only this example met all four conditions:

1. The most frequent non-reference combination changed both residues.
2. The coupling score was at least +3 and ranked first by absolute magnitude
   in SingleSite in at least one direction, with reference gaps hidden.
3. Each single substitution had lower measured stability than the reference.
4. The double substitution had higher measured stability than the reference.

**The overall association persists without the example.** Repeating the
Figure 1A correlation after excluding all six 1YP5 matrices gave ρ = **0.496**
(46 matrices), compared with **0.488** for all 52. In a separate check,
excluding both matrices mapped to columns 806 and 1302 (1YP5 S37–T52 and
1TG0 Y39–K57) gave ρ = **0.437** (50 matrices). These checks concern the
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

The first run downloads the image dependencies. The alignment and experimental
data are included. The [image definition](containers/evoguide.def) pins
[EvoGuide](https://github.com/nebiolabs/EvoGuide/tree/07ef12869bce4fb70ecc22027a23801ed5305420)
by commit and archive checksum. The [launcher](run.sh) uses 38,864 sequences,
1,450 input columns, a 60% gap cutoff, 80% identity reweighting, 100 iterations,
minimum separation zero and no reference filtering. Of 78 modeled columns,
24 have a gap in 1YP5. Mapping therefore uses **1-based MSA columns**, not
1YP5 residue numbers. Generated publication files are in [paper/](paper/).

### Data and calculations

- **Table S1** joins dashboard scores and global ranks to experimental blocks.
  For each block, RMS = √(Σ `thermo_dynamics`² / 400), using the published
  values without recentering. The aligned-pair analysis averages those RMS
  values, not individual cells. See [report.py](scripts/report.py).
- **Table S2** contains all 20,800 cells, including reference and single-mutant
  states, in the 52 complete, position-annotated `dmutv5` blocks.
  The [reference sequences](reference/sh3_constructs_28.fasta) match the
  ungapped experimental rows in the [frozen FAMSA alignment](reference/SH3_FAMSA_alignment.fasta.gz)
  after excluding circular permutations 1TUC and 1TUD. Of the remaining 26,
  2L0A and 6IPY lack eligible blocks. Unnumbered `hnet` blocks are not mapped.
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
The [extractor](scripts/extract.py) checks the archive SHA-256, decodes Fig. 4
residue indices using the Fig. 3 column order and retains the original block IDs.
Optional independent rebuild with Python 3:

```bash
curl -fL https://zenodo.org/records/7992926/files/Data_tables_for_figs.zip -o Data_tables_for_figs.zip
python3 scripts/extract.py Data_tables_for_figs.zip
```

Reproduction starts from the supplied alignment, not the upstream sequence
search. Repository code: [GPL-3.0](LICENSE). Dashboard software: EvoGuide,
GPL-3.0-or-later, linked above.
