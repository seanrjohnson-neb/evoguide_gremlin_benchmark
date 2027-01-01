# SH3 coevolution benchmark for EvoGuide

How well do the numbers an EvoGuide user reads off the **Coevolution**,
**SingleSite** and **Pairs** dashboards track measured protein stability?
This repository answers that question on the SH3 domain and produces
**Figure 3** of the EvoGuide manuscript. It holds the frozen alignment, the
dashboards built from it, the experimental comparison tables, and the code
that turns them into the figure.

**[Download the complete EvoGuide dashboard](paper/evoguide_sh3.zip)** ·
[Figure 3](paper/figure_3_score_vs_stability.pdf) ·
[Table S1](paper/table_s1_position_pairs.csv) ·
[Table S2](paper/table_s2_measurements.csv) ·
[Table S3](paper/table_s3_combinations.csv) ·
[data dictionary](paper/README.md)

## The comparison

[Tsuboyama et al.](https://doi.org/10.1038/s41586-023-06328-6) measured the
folding stability of every one of the 400 amino-acid combinations at each of
69 position pairs across 28 SH3 domains, and reported a thermodynamic
coupling alongside each stability value. Dropping the two non-natural
circular permutations leaves **64 complete 20 × 20 matrices from 26
domains**, covering **29 distinct pairs of alignment columns**.

EvoGuide was run once on a 38,864-sequence SH3 alignment, and the three
dashboards it produced were read without tuning. Each panel of Figure 3 puts
one dashboard number on the x-axis and a MegaScale measurement on the y-axis.

![Coupling magnitude, SingleSite score against stability, and alignment count against stability](paper/figure_3_score_vs_stability.svg)

**Figure 3.** **A** plots the RMS thermodynamic coupling of each of the 64
matrices against its GREMLIN position-pair z-score, with one dark point per
aligned column pair averaging the matrices that share it. The six matrices
measured in 1YP5 are pale orange. **B** plots the 362 combinations of the
1YP5 S37–T52 block that keep both reference residues or replace both: signed
SingleSite score against measured ΔG. The 38 single substitutions are left
out. **C** plots all 2,400 combinations of the six 1YP5 matrices against
their joint count in the alignment, on a symmetric log axis so that the 491
combinations no sequence carries stay on the plot. The same three
combinations are marked in B and C. ΔG is an absolute unfolding free energy,
not a change from the reference. All points are drawn at 75% opacity, so
overlapping measurements darken.

### Coevolution (A)

Strongly coevolving positions do show stronger experimental coupling.
Averaging the matrices within each aligned column pair, so that each EvoGuide
prediction counts once, gives Spearman ρ = **0.335** over 29 pairs. Giving
each matrix equal weight instead gives ρ = **0.286** over 64. Omitting one
aligned pair at a time moves the matrix-level value between **0.162 and
0.376**, so no single pair carries the association.

The correlation is real but loose: a high position-pair score is a reason to
look at a pair, not a prediction of how large its coupling will be.

### SingleSite (B)

The most-measured domain in the dataset is the yeast Myo5 SH3 domain
([1YP5](https://doi.org/10.2210/pdb1YP5/pdb)), with 6 of the 64 matrices.
Of those six, **S37–T52** has both the highest position-pair z-score
(**2.439**) and the largest RMS coupling (**0.492 kcal/mol**); it ranks
**9th of the 1,485** scored pairs inside the domain.

Neither reference residue is typical of the family. At the alignment column
for position 37, the 1YP5 serine appears in **2.5%** of sequences and
tryptophan in **57.2%**; at position 52, threonine appears in **4.4%** and
serine in **27.7%**. SingleSite scores that asymmetry: holding serine at 52,
the highest-scoring partner anywhere in the domain is **W37 at +12.920**. The
combination it points to, S37W + T52S, is carried by **8,008** sequences and
measures **1.937 kcal/mol**, the **10th most stable** of the 361 double
substitutions in that block.

Over all 362 combinations, though, the signed score and ΔG give ρ = **0.161**.
The score finds a good variant; it does not rank the block. The clearest
miss is **S37C + T52C** at **4.785 kcal/mol** — the most stable combination
measured, presumably a disulfide — which scores **−0.808**. Coevolution has
no reason to see it: an engineered disulfide is not something this family
does.

### Pairs (C)

Across all six 1YP5 matrices, how often a combination occurs in the alignment
tracks whether it is measurable at all. Of the 2,400 combinations, 976 (41%)
sit at the assay floor, and they are concentrated among the rare ones:

| Sequence count | Combinations | At the floor | Median ΔG |
|---|---:|---:|---:|
| 0 | 491 | 58.5% | −1.000 |
| 1–9 | 908 | 51.8% | −1.000 |
| 10–99 | 699 | 25.6% | +0.255 |
| 100–999 | 269 | 14.5% | +0.877 |
| ≥ 1,000 | 33 | 3.0% | +1.630 |

It is a gradient and not a rule: one combination at the floor is carried by
1,112 sequences. And frequency is not a stability ranking — the six
references span only 0.19 kcal/mol (1.587 to 1.776) while their counts run
from 180 to 13,493. What a user can take from the Pairs view is the negative
direction: a combination no SH3 sequence carries is usually one the assay
could not measure either.

## Which SH3 domains contributed

Of the [28 reference constructs](reference/sh3_constructs_28.fasta), **26
were included in the alignment and all 26 contributed to the 64 matrices**.
Both matrix count columns give totals for the entire row.

| Matrices per domain | Domains | Domain count | Complete matrices | In Figure 3 | Reason for exclusion |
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

Circular permutation changes the linear order of residues relative to the
other constructs, so 1TUC and 1TUD were left out of the shared sequential
alignment.

`dmutv5` and `hnet` in the block identifiers are labels from the MegaScale
experiment, not EvoGuide settings. `dmutv5` gives the reference residues and
positions directly — `1YP5.pdb_dmutv5_37S:52T` means S37 and T52 in 1YP5 —
while `hnet` uses a numbered identifier that omits them. We recovered the
positions of all 12 `hnet` blocks from
[the original variant names](paper/README.md#recovering-the-12-hnet-position-pairs);
all 4,800 of their cells agree with the reported stability values.

## How EvoGuide computes the two scores

Both axes in Figure 3A and 3B come from one GREMLIN Markov random field,
fitted once over the alignment, but they are read from it at different
granularities. With the settings in [run.sh](run.sh), columns at or above 65%
gaps are dropped, leaving **L = 79** modeled columns; sequences are
reweighted by $w_n = 1/|\{m : \mathrm{id}(n,m) \ge 0.8\}|$; and a field
$V$ (79 × 20) and a symmetric coupling tensor $W$ (79 × 20 × 79 × 20) are
fitted by maximizing the weighted pseudo-log-likelihood under L2
regularization. $W[i,a,j,b]$ is how much residue $a$ at column $i$ shifts the
log-odds of $b$ at column $j$, beyond the single-column preferences in $V$.

**Position-pair z-score (Figure 3A)** collapses each 400-parameter block to
one number, then reshapes the distribution of those numbers, in `get_mtx`
and `normalize` of EvoGuide's `coevo_analysis.py`:

1. Frobenius norm, $F_{ij} = \sqrt{\sum_{a,b} W[i,a,j,b]^2}$.
2. Average-product correction,
   $C_{ij} = F_{ij} - \left(\sum_k F_{kj}\right)\left(\sum_k F_{ik}\right) / \sum_{k,l} F_{kl}$,
   which removes the part of $F_{ij}$ predicted by how coupled each position
   is on average.
3. Box–Cox over the $\binom{79}{2} = 3{,}081$ upper-triangle values, shifted
   to $C - \min C + 1$, with the exponent fitted by maximum likelihood
   (λ = −3.291 for this alignment).
4. Standardize by the transformed mean and population standard deviation;
   round to six decimals.

The score therefore describes a **pair of positions**, not any amino-acid
combination, and its sign carries no biophysical meaning — a negative value
is simply below the transformed mean.

**Signed amino-acid coupling z-score (Figure 3B)** is a plain standardization
of individual entries of the same tensor, in `compute_couplings` of
EvoGuide's `couplings.py`:

$$z[i,a,j,b] = \frac{W[i,a,j,b] - \mu}{\sigma}$$

with $\mu$ and $\sigma$ the mean and population standard deviation over every
scored entry — all $79 \times 78$ ordered off-diagonal position pairs × 400
combinations = **2,464,800 numbers** ($\mu = 1.1 \times 10^{-8}$,
$\sigma = 0.0672$). No norm, no average-product correction, no Box–Cox.

Here the sign *is* meaningful: positive means the combination occurs more
often than the single-column preferences predict. The pool is far from
normal, because L2 regularization shrinks most parameters to near zero
(excess kurtosis 15.5): 19.8% of entries exceed |1|, 1.86% exceed |3| and
0.019% exceed |10|. So **+12.920** for W37/S52 sits in the top 0.02% of the
tensor, not at a normal-theory 12.9 σ.

**Sequence count (Figure 3C)** involves no model at all: it is the number of
alignment rows carrying that exact ordered residue combination at the two
columns, counted raw over all 38,864 sequences with no reweighting,
pseudocount or normalization. Gaps and unknown symbols fall outside the 400
cells rather than being redistributed. These are the same counts the Pairs
dashboard displays.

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

[report.py](scripts/report.py) prints every number quoted above and in the
manuscript.

To generate just the dashboards with EvoGuide installed, run the same
command as [run.sh](run.sh) from the repository root:

```bash
mkdir -p results
gzip -dc reference/SH3_FAMSA_alignment.fasta.gz > results/SH3_FAMSA_alignment.fasta
evoguide-coevo results/SH3_FAMSA_alignment.fasta \
    --outdir results/dashboard --gap-cutoff 0.65 --eff-cutoff 0.8 \
    --opt-iter 100 --min-sep 0 --no-filter-on-ref --generate-pairwise --couplings full
```

The first `./run.sh` invocation downloads the image dependencies. The
alignment and experimental data are included. The
[image definition](containers/evoguide.def) pins
[EvoGuide](https://github.com/nebiolabs/EvoGuide/tree/07ef12869bce4fb70ecc22027a23801ed5305420)
by commit and archive checksum. The [launcher](run.sh) uses 38,864 sequences,
1,450 input columns, a 65% gap cutoff, 80% identity reweighting, 100
iterations, minimum separation zero and no reference filtering. The cutoff
includes column 1036 (63.85% gaps), needed for 1GL5 Q24–K42. Of 79 modeled
columns, 24 have a gap in 1YP5. Mapping therefore uses **1-based MSA
columns**, not 1YP5 residue numbers. Generated publication files are in
[paper/](paper/).

### Experimental values and units

[Table S2](paper/table_s2_measurements.csv) copies two values per
amino-acid combination $(a,b)$ from the MegaScale Fig. 4 table. Dataset 1
supplied the missing `hnet` positions and a check on the stability values; it
did not replace either measurement.

| Column | Units | Meaning |
|---|---|---|
| `dG` | kcal/mol | Estimated unfolding free energy for this sequence. Higher means more stable. This is not a change from the reference. |
| `thermo_dynamics` | kcal/mol | Signed coupling residual: observed stability minus the authors' reconstruction from independent site contributions (`recon_dG`). |

Writing $G_{ab}$ for `dG` and $\widehat{G}_{ab}$ for `recon_dG`, the
published coupling is $C_{ab} = G_{ab} - \widehat{G}_{ab}$. A positive
residual means the combination is more stable than the model expects, not
necessarily more stable than the reference; for reference residues $(x,y)$
the change in stability is instead $G_{ab} - G_{xy}$.

Figure 3A compares the dimensionless position-pair z-score with the root mean
square of the published residuals in **kcal/mol**:

$$\mathrm{RMS} = \sqrt{\frac{1}{400}\sum_{a=1}^{20}\sum_{b=1}^{20} C_{ab}^{2}}.$$

Both sums run over the 20 amino acids. We include the reference, 38 single
substitutions and 361 double substitutions without recentering or rescaling
either group.

### Provenance

Table S2 is an attributed subset of Tsuboyama et al. (2023),
[*Mega-scale experimental analysis of protein folding stability in biology and design*](https://doi.org/10.1038/s41586-023-06328-6),
[Zenodo 7992926](https://doi.org/10.5281/zenodo.7992926),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The
[extractor](scripts/extract.py) checks both archive SHA-256 hashes, decodes
Fig. 4 residue indices using the Fig. 3 column order and retains the original
block IDs. Optional independent rebuild with Python 3:

```bash
curl -fL https://zenodo.org/records/7992926/files/Data_tables_for_figs.zip -o Data_tables_for_figs.zip
curl -fL https://zenodo.org/records/7992926/files/Processed_K50_dG_datasets.zip -o Processed_K50_dG_datasets.zip
python3 scripts/extract.py Data_tables_for_figs.zip Processed_K50_dG_datasets.zip
```

Reproduction starts from the supplied alignment, not the upstream sequence
search. Repository code: [GPL-3.0](LICENSE). Dashboard software: EvoGuide,
GPL-3.0-or-later, linked above.
