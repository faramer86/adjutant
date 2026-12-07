# Adjutant 🫡

![status: beta](https://img.shields.io/badge/status-beta-orange)
![license: GPL-3.0](https://img.shields.io/badge/license-GPL--3.0-blue)
![platform: macOS | Linux](https://img.shields.io/badge/platform-macOS%20%7C%20Linux-lightgrey)
![derived from PLINK 2](https://img.shields.io/badge/derived%20from-PLINK%202.0-informational)

**PLINK 2 cut down to polygenic scores, then extended.** One binary, no runtime
dependencies, a familiar plink-style command line. It does three things:

| | input | output |
|---|---|---|
| **[Scoring](#scoring)** | genotypes + weights | `.sscore` |
| **[Evaluation](#evaluation)** | scores + a phenotype | `.best_pgs`, `.pgs_corr` |
| **[Harmonisation](#harmonisation)** | weights + a `.bim` | `.matched` |

`--score` output is byte-identical to stock PLINK 2, checked on every build.
Most of the code is reduced PLINK 2, and [the credit belongs
there](#licence-and-credit).

> [!WARNING]
> **Beta.** The `--score` engine is unmodified upstream code, but the flags built
> on top of it are newer and less exercised. Check your results, and please
> [open an issue](https://github.com/faramer86/adjutant/issues) if something looks
> wrong — the command line and the log are enough to act on.

---

## Install

Download a binary. Neither needs anything installed:

| platform | file |
|---|---|
| Linux x86-64 | [`adjutant-linux-x86_64-static`](https://github.com/faramer86/adjutant/releases/latest/download/adjutant-linux-x86_64-static) |
| macOS Apple Silicon | [`adjutant-macos-arm64`](https://github.com/faramer86/adjutant/releases/latest/download/adjutant-macos-arm64) |

```sh
curl -LO https://github.com/faramer86/adjutant/releases/latest/download/adjutant-linux-x86_64-static
chmod +x adjutant-linux-x86_64-static
./adjutant-linux-x86_64-static --version
```

Or build it. Needs a C++17 compiler, zlib, and a BLAS/LAPACK (Accelerate on
macOS, OpenBLAS elsewhere); everything else is vendored.

```sh
make release          # -> bin/adjutant
```

## Quick start

Every example below runs as written from [`example/`](example/), a committed set
of working inputs:

```sh
cd example
adjutant --bfile demo --score weights.txt 1 2 4 header-read --out result
```

The numbers are **column positions in the weight file** — variant ID, effect
allele, weight. `header-read` takes score names from the first line, so column 4
comes out as `PGS_B`.

`result.sscore`:

| FID | IID | ALLELE_CT | NAMED_ALLELE_DOSAGE_SUM | PGS_B_AVG |
|---|---|---|---|---|
| 0 | per0 | 80 | 34 | 0.01375 |
| 0 | per1 | 80 | 34 | 0.0375 |

The inputs, and what reads each:

| file | flag | contents |
|---|---|---|
| `demo.bed/.bim/.fam` | `--bfile` | genotypes, PLINK 1 |
| `demo.pgen/.pvar/.psam` | `--pfile` | genotypes, PLINK 2 |
| `weights.txt` | `--score` | variant ID, effect allele, one weight column per model |
| `pheno.txt` | `--pheno` | `#IID`, then one column per trait |
| `covar.txt` | `--covar` | `#IID`, then one column per covariate |
| `partitions.txt` | `--score-partitions` | variant ID, then one 0/1 column per partition |
| `pairs.txt` | `--pgs-pheno-pairs` | phenotype, PGS |
| `target.bim` | `--bim` | the target's allele coding |
| `published_pgs.txt` | `--pgs-model` | chr, pos, effect allele, other allele, beta, freq |
| `demo.afreq` | `--read-freq` | allele frequencies |

See [example/README.md](example/README.md) for how they were generated.

---

## Scoring

### Several models in one pass

`--score-col-nums` scores any number of weight columns at once, one output
column per model.

```sh
adjutant --bfile demo --score weights.txt 1 2 header-read \
         --score-col-nums 3-5 --out result
```

| FID | IID | ALLELE_CT | NAMED_ALLELE_DOSAGE_SUM | PGS_A_AVG | PGS_B_AVG | PGS_C_AVG |
|---|---|---|---|---|---|---|
| 0 | per0 | 80 | 34 | -0.0175 | 0.01375 | 0.00125 |
| 0 | per1 | 80 | 34 | -0.03 | 0.0375 | -0.01 |

### Score variant subsets separately

`--score-partitions` takes a 0/1 mask per variant and scores each subset in the
same pass. The file defines the subsets, the header names them:

```
SNP    PART_A  PART_B
snp0   1       1
snp1   0       1
```

```sh
adjutant --bfile demo --score weights.txt 1 2 4 header-read \
         --score-partitions partitions.txt --out result
```

| FID | IID | PGS_B_AVG | PGS_B_PART_A_AVG | PGS_B_PART_B_AVG |
|---|---|---|---|---|
| 0 | per0 | 0.01375 | 0.0075 | 0.005 |
| 0 | per1 | 0.0375 | 0.04 | 0.0525 |

Each partition divides by **its own** variants' allele count, so subsets of
different sizes stay comparable — and therefore do **not** sum to the total.
`--score ... cols=+scoresums` gives sums, which do.

### Drop the MHC

Long-range LD and extreme polymorphism make the MHC unlike the rest of the
genome, so PGS work often excludes it. Pick the flag matching **your data's
build**: nothing auto-detects, and the wrong flag silently drops the wrong
window.

| flag | region | chr6 interval |
|---|---|---|
| `--exclude-mhc-hg19` | MHC | 28,477,797 – 33,448,354 |
| `--exclude-mhc-hg38` | MHC | 28,510,120 – 33,480,577 |
| `--exclude-xmhc-hg19` | extended MHC | 25,726,291 – 33,368,421 |
| `--exclude-xmhc-hg38` | extended MHC | 25,726,063 – 33,400,644 |

Bounds are inclusive; at most one flag per run.

```sh
adjutant --bfile mhc --exclude-mhc-hg19 --score mhc_weights.txt 1 2 3 --out result
```

```
--exclude-mhc-hg19: chr6:28477797-33448354, 10 variants excluded.
--score: 14 variants processed.
```

These flags also work on the harmonisation route, where they apply to **both**
the `.bim` and the weight file — excluded variants are absent from the
`.match_report` rather than reported as unmatched.

```sh
adjutant --bim mhc.bim --pgs-model mhc_pgs.txt 1 2 3 4 5 --exclude-xmhc-hg38 --out h
```

---

## Evaluation

### Rank models against a trait

`--give-best-pgs` fits each score against a phenotype and ranks them by the
variance each adds over covariates alone.

```sh
adjutant --bfile demo --score weights.txt 1 2 header-read --score-col-nums 3-5 \
         --pheno pheno.txt --pheno-name HEIGHT --covar covar.txt \
         --give-best-pgs --out result
```

`result.best_pgs`, sorted by `R2_INCR`:

| PGS_ID | PHENO | TYPE | N | BETA | P | R2_NULL | R2_FULL | R2_INCR | R2_INCR_L95 |
|---|---|---|---|---|---|---|---|---|---|
| PGS_B | HEIGHT | QT | 300 | 1.04992 | 7.77127e-14 | 0.00186797 | 0.173792 | 0.171924 | 0.099872 |
| PGS_C | HEIGHT | QT | 300 | 0.0495218 | 0.736581 | 0.00186797 | 0.00225011 | 0.000382137 | 0 |
| PGS_A | HEIGHT | QT | 300 | 0.00247 | 0.986608 | 0.00186797 | 0.00186892 | 9.51667e-07 | 0 |

`BETA` is per standard deviation of the score. Two models are fitted per row:
the phenotype on covariates alone (`R2_NULL`), then with the score added
(`R2_FULL`). `R2_INCR` is the difference and the sort key. `R2_NULL` is constant
down the column because the null model does not involve the score.

> [!IMPORTANT]
> **The winner's `R2_INCR` overstates its performance.** Ranking picks the
> largest of N noisy numbers, so the top row is biased upward by however much
> luck contributed. `R2_INCR_L95`/`_U95` do not correct for it — they describe a
> model chosen in advance. The ranking itself is unaffected. To quote a number
> for the winner, select on one subset of samples and report on another.

### Case/control traits

Trait type is detected automatically. Case/control traits get an odds ratio and
AUC; `--prevalence` adds liability-scale R².

```sh
adjutant --bfile demo --score weights.txt 1 2 header-read --score-col-nums 3-5 \
         --pheno pheno.txt --pheno-name DISEASE --covar covar.txt \
         --give-best-pgs --prevalence 0.05 --out result
```

| PGS_ID | PHENO | TYPE | N | N_CASE | OR | P | R2_INCR | R2L_INCR | AUC_FULL |
|---|---|---|---|---|---|---|---|---|---|
| PGS_B | DISEASE | CC | 300 | 148 | 2.38262 | 7.7551e-09 | 0.128126 | 0.108728 | 0.701814 |
| PGS_A | DISEASE | CC | 300 | 148 | 0.920839 | 0.478059 | 0.00167475 | 0.0014212 | 0.540985 |

### Evaluate one score against every trait

Omit `--pheno-name` and every phenotype in the file is evaluated.

```sh
adjutant --bfile demo --score weights.txt 1 2 4 header-read \
         --pheno pheno.txt --covar covar.txt --give-best-pgs --out result
```

| PGS_ID | PHENO | TYPE | N | N_CASE | R2_INCR | P |
|---|---|---|---|---|---|---|
| PGS_B | HEIGHT | QT | 300 | NA | 0.171924 | 7.77127e-14 |
| PGS_B | DISEASE | CC | 300 | 148 | 0.128126 | 7.7551e-09 |

### Evaluate only chosen pairs

To avoid the full cross-product, name the (phenotype, PGS) pairs:

```
# phenotype  PGS
HEIGHT       PGS_B
DISEASE      PGS_B
```

```sh
adjutant --sscore result.sscore --pheno pheno.txt --covar covar.txt \
         --give-best-pgs --pgs-pheno-pairs pairs.txt --out result
```

Two rows instead of six. An unknown name is an error, not a silently dropped row.

### Correlate the models

```sh
adjutant --bfile demo --score weights.txt 1 2 header-read --score-col-nums 3-5 \
         --give-corr-matrix --out result
```

| ID | PGS_A | PGS_B | PGS_C |
|---|---|---|---|
| PGS_A | 1 | -0.0248890537084 | -0.0589350562717 |
| PGS_B | -0.0248890537084 | 1 | -0.0752174055941 |

### Reuse a score matrix

`--sscore` evaluates any `.sscore` from plink2 or adjutant, reading no genotypes.

```sh
adjutant --sscore result.sscore --pheno pheno.txt --covar covar.txt \
         --give-best-pgs --out ranked
```

### Control the output columns

`.best_pgs` has 20 columns, eight of which describe binary traits. Two modifiers
change that, and they are alternatives:

**`no-na`** drops the columns the run cannot fill. A quantitative-only run leaves
all eight empty, so this removes them:

```sh
adjutant --sscore result.sscore --pheno pheno.txt --pheno-name HEIGHT \
         --covar covar.txt --give-best-pgs no-na --out ranked
```

| dropped | when |
|---|---|
| `N_CASE`, `OR`, `AUC_NULL`, `AUC_FULL`, `AUC_INCR` | no phenotype is case/control |
| `R2L_INCR`, `R2L_INCR_L95`, `R2L_INCR_U95` | that, or `--prevalence` is absent |

The rule is the configuration, not the data, so the same command always yields
the same layout. One binary phenotype anywhere keeps the case/control columns
for every row.

**`cols=`** names the columns and their order:

```sh
adjutant --sscore result.sscore --pheno pheno.txt --covar covar.txt \
         --give-best-pgs cols=PGS_ID,PHENO,R2_INCR,P --out ranked
```

| PGS_ID | PHENO | R2_INCR | P |
|---|---|---|---|
| PGS_B | HEIGHT | 0.171924 | 7.77127e-14 |

**Use this if you parse by column position.** `$3` is `R2_INCR` because you put
it there, and no later version can move it — adding a column changes the default
layout, never a named one. Otherwise index by name off the header line.
An unknown or repeated name is a parse error. Valid names are the header's,
without the leading `#`.

---

## Harmonisation

### Align a published PGS to your .bim

A published PGS rarely uses your dataset's allele coding. `--pgs-model` aligns
it, reimplementing [`bigsnpr::snp_match()`](https://github.com/privefl/bigsnpr/blob/master/R/snp_match.R).

```sh
adjutant --bim target.bim --pgs-model published_pgs.txt 1 2 3 4 5 --out harmonised
```

The five numbers are the columns holding chromosome, position, effect allele,
other allele and weight.

```
--pgs-model: 40 source variants, 40 found in the .bim by position.
--pgs-model: 14 ambiguous (A/T, C/G) dropped; use --allow-ambiguous to keep them.
--pgs-model: 26 matched (8 strand-flipped, 10 reversed), 0 unmatched on alleles.
```

`harmonised.matched` carries the target's coordinates and alleles, with each
weight reoriented onto the target's effect allele:

| CHR | POS | ID | A1 | A2 | BETA |
|---|---|---|---|---|---|
| 1 | 2 | snp2 | A | G | 0.4 |
| 1 | 3 | snp3 | T | C | 0.4 |
| 1 | 4 | snp4 | C | T | -0.1 |

It feeds straight back into `--score` — `ID` in column 3, `A1` in 4, `BETA` in 6:

```sh
adjutant --bfile demo --score harmonised.matched 3 4 6 header-read --out result
```

`harmonised.match_report` keeps every variant, including the dropped ones:

| STATUS | count | meaning |
|---|---|---|
| `EXACT` | 8 | alleles already match |
| `REVERSED` | 10 | effect/other swapped — **beta negated** |
| `FLIPPED` | 8 | opposite strand |
| `AMBIGUOUS` | 14 | A/T or C/G — strand undecidable, dropped |

> [!WARNING]
> **Weights must be betas.** Negating an odds ratio is meaningless. Adjutant
> warns if every weight is positive with a mean in [0.5, 2.0].

### Match on rsID instead of position

When the weight file and your target come from **different genome builds**,
`chr:pos` matching finds nothing. A leading `id` joins on variant ID instead —
useful with [PRS-CS](https://github.com/getian107/PRScs) output.

```sh
adjutant --bim target.bim --pgs-model pgs_rsid.txt id 1 4 5 6 --out harmonised
```

After `id`, the columns are ID, effect allele, other allele, weight. Chromosome
and position go unused.

> [!IMPORTANT]
> **This trades a build problem for an rsID-versioning one.** rsIDs get merged
> and retired, so files built against different dbSNP releases may fail to match
> — or match the wrong variant. Unlike a build mismatch it cannot be caught from
> coordinates, because coordinates are not compared. Adjutant reports the match
> rate on every run; a low one is the signal.

### Rescue strand-ambiguous variants

A/T and C/G variants look the same on either strand. Given frequencies from a
**comparable ancestry** on both sides, `--resolve-ambiguous` resolves them: the
source frequency from the weight file's sixth column, the target's from
`--read-freq`. Both must be below 0.4 or both above 0.6, otherwise the variant
is dropped rather than guessed.

```sh
adjutant --bim target.bim --pgs-model published_pgs.txt 1 2 3 4 5 6 \
         --read-freq demo.afreq --resolve-ambiguous --out resolved
```

```
--pgs-model: 14 ambiguous; 11 resolved by frequency (--resolve-ambiguous, MAF < 0.4 on both sides),
             3 unresolved and dropped.
--pgs-model: 37 matched (8 strand-flipped, 13 reversed), 0 unmatched on alleles.
```

26 matched becomes 37; the 3 left over sit too near MAF 0.5 to call.

### Merge several models

`--pgs-models-list` harmonises several models against the **same** target and
merges them into one matrix — one column per model, one row per variant matched
by at least one.

Pass a text file listing the weight files, one per line. **Absolute paths are
the safe choice**: a relative path resolves against the directory you run from,
not the directory the list lives in. Blank lines and `#` comments are skipped.
Each column takes its name from the file's basename up to the first dot, so
`PGS000123.txt.gz` becomes `PGS000123`; two paths yielding one name is an error.

Every model must share the **same column layout** — the five indices apply to
all of them.

```sh
adjutant --bim target.bim --pgs-models-list models.txt 1 2 3 4 5 --out merged
```

```
--pgs-models-list: pgs_alpha: 25 source variants, 16 matched (0 strand-flipped, 0 reversed).
--pgs-models-list: pgs_beta:  26 source variants, 15 matched (0 strand-flipped, 5 reversed).
--pgs-models-list: 2 models, 26 variants in the union.
```

`merged.matched` is directly usable as a `--score` input. A model that does not
carry a variant gets `0`, not a missing value:

| CHR | POS | ID | A1 | A2 | pgs_alpha | pgs_beta |
|---|---|---|---|---|---|---|
| 1 | 2 | snp2 | A | G | 0.4 | **0** |
| 1 | 14 | snp14 | C | T | -0.4 | 0.5 |
| 1 | 19 | snp19 | T | G | **0** | 0.4 |

**Models are harmonised before merging.** Two models can name opposite effect
alleles for the same variant; merging raw weight files on variant ID would put
one column's beta on the wrong allele, and nothing downstream would notice.
`merged.match_report` shows the reorientation:

| #MODEL | SRC_CHR | SRC_POS | SRC_EFFECT | SRC_OTHER | SRC_BETA | STATUS | BIM_ID | OUT_A1 | OUT_BETA |
|---|---|---|---|---|---|---|---|---|---|
| pgs_beta | 1 | 14 | T | C | -0.5 | **REVERSED** | snp14 | C | **0.5** |

`pgs_beta` measured its effect on `T`; the target's A1 is `C`, so the weight is
re-expressed as `+0.5` on `C`. Every column is then against the same A1, which
is what makes them comparable.

<details>
<summary><b>Reorienting a weight shifts raw score sums by a constant</b> — harmless for ranking, relevant if you compare absolute sums</summary>

For a biallelic variant `dosage(other) = 2 − dosage(effect)`, so

`β · dosage(effect) = 2β − β · dosage(other)`

Writing `−β` against the other allele reproduces the original contribution
**minus `2β`** — one constant, identical for every sample. Anything fitted with
an intercept absorbs it, so **rankings, correlations, R² and regression
coefficients are unchanged**; only raw `SCORE_SUM` moves. Measured on 5 variants
at |β| = 0.4, every sample's sum differed by exactly `4.0` (= 2 × 0.4 × 5), with
`r = 1.0` across 200 samples.

This is exact for **additive** models only. Dominant and recessive effect types
break the identity; adjutant is additive-only, so one merged file always
suffices.

If you need the raw sums themselves, `keep-allele` avoids the shift entirely.

</details>

### Keep each model's own effect allele

`keep-allele`, placed after the column numbers, skips the reorientation. Each
weight stays on the source's own effect allele at its own sign, so a harmonised
file scores exactly as the published model does.

```sh
adjutant --bim target.bim --pgs-models-list models.txt 1 2 3 4 5 keep-allele --out kept
```

It works the same on `--pgs-model`, with `id` matching, and after the optional
sixth frequency column.

After a strand flip the weight is written on the complement of the source's
allele — the allele the target carries. `STATUS` still reports `REVERSED` or
`FLIPPED`, so match quality stays visible, and `OUT_A1`/`OUT_BETA` show what was
written.

Two models can name opposite effect alleles for one variant. That variant then
gets one row per allele, with `0` under the models using the other one; rows
where the models agree stay merged:

| CHR | POS | ID | A1 | A2 | pgs_alpha | pgs_beta |
|---|---|---|---|---|---|---|
| 1 | 2 | snp2 | A | G | 0.4 | 0 |
| 1 | 14 | snp14 | C | T | -0.4 | **0** |
| 1 | 14 | snp14 | **T** | C | **0** | **-0.5** |
| 1 | 19 | snp19 | T | G | 0 | 0.4 |

```
--pgs-models-list: 1 variant written once per allele, where models name different effect alleles.
```

`--score` accepts a variant listed once per allele, as stock plink2 does, and
each column gives exactly the sum its model gives on its own.

---

## Output reference

### `.sscore`

| column | meaning |
|---|---|
| `IID` (and `FID`) | sample identifiers |
| `ALLELE_CT` | non-missing allele count behind the score |
| `NAMED_ALLELE_DOSAGE_SUM` | summed dosage of the named alleles |
| `<model>_AVG` | score, averaged over alleles |
| `<model>_SUM` | score, unaveraged (`cols=+scoresums`) |

### `.best_pgs`

20 columns, the same set for both trait types.

| column | meaning |
|---|---|
| `PGS_ID`, `PHENO` | which model, which phenotype |
| `TYPE` | `QT` or `CC` |
| `N`, `N_CASE` | complete cases; cases among them (`CC` only) |
| `BETA`, `SE`, `P` | per SD of the score. `CC`: log-odds from a logistic fit |
| `OR` | `exp(BETA)` (`CC` only) |
| `R2_NULL`, `R2_FULL` | variance explained without and with the score |
| `R2_INCR` | their difference — **the sort key** |
| `R2_INCR_L95` / `_U95` | 95% CI, Fisher z on the partial correlation |
| `R2L_INCR` + CI | liability scale (`CC`, needs `--prevalence`) |
| `AUC_NULL`, `AUC_FULL`, `AUC_INCR` | `CC` only; always in-sample |

`R2_INCR` is **observed-scale for both trait types** — for case/control it comes
from an OLS fit on the 0/1 outcome, not a pseudo-R² of the logistic fit, because
that is what the liability transform assumes. Non-converged rows sort last, `NA`
in every numeric field.

---

## Verifying a build

`--score` output is **byte-identical to stock plink2**. That is the design
contract, and why the build uses `-ffp-contract=off`: it stops the compiler
fusing multiply-add in the scoring dot product, keeping `-O3` identical to `-O2`
and to upstream.

Check it against your own data:

```sh
plink2   --bfile mydata --score w.txt 1 2 header-read --out ref
adjutant --bfile mydata --score w.txt 1 2 header-read --out mine
diff ref.sscore mine.sscore        # expected: no output
```

---

## Licence and credit

**Most of this is reduced [PLINK 2.0](https://github.com/chrchang/plink-ng)
code, and the credit belongs there.** Adjutant was made by deleting commands and
reusing functions, not by writing a scorer. Derived from `PLINK v2.0.0-a.7.1.a`;
the scoring engine, the `.pgen`/`.pvar`/`.psam` readers, the filters and the text
and compression layers are upstream, modified little or not at all.

- **[LICENSE](LICENSE)** — GPL v3, the application
- **[LICENSE.LESSER](LICENSE.LESSER)** — LGPL v3, the libraries under `include/`
- **[NOTICE](NOTICE)** — full attribution and vendored third-party licences

If you find adjutant useful, star the repository and cite PLINK 2:

> Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ (2015)
> Second-generation PLINK: rising to the challenge of larger and richer
> datasets. *GigaScience* 4.
