# Exact Null Thresholds Without Simulation in MutMap and QTL-seq v3

Previously, MutMap and QTL-seq estimated `p95` and `p99` significance cutoffs by simulating 10,000 random experiments at every observed sequencing depth. Starting in **v3.0.0**, both pipelines replace random simulation with an **exact discrete probability calculation** (`--null-method exact`, the default).

This guide explains how the calculation works without assuming a background in theoretical statistics, shows why it matches the old simulation model while eliminating random-seed variation, and summarizes practical design lessons for planning and interpreting BSA-seq experiments.

**Contents**
1. [Why MutMap and QTL-seq Need a Null Distribution (and How Exact Calculation Works)](#1-why-mutmap-and-qtl-seq-need-a-null-distribution-and-how-exact-calculation-works)
2. [Does Exact Calculation Match the Old Simulation?](#2-does-exact-calculation-match-the-old-simulation)
3. [Three Practical Pitfalls Exposed by Exact Calculation](#3-three-practical-pitfalls-exposed-by-exact-calculation)
4. [Experimental Design Guide: Bulk Size vs. Read Depth](#4-experimental-design-guide-bulk-size-vs-read-depth)
5. [Validation on Real Rice Whole-Genome Data](#5-validation-on-real-rice-whole-genome-data)
6. [Scope, Caveats, and Relation to Prior Work](#6-scope-caveats-and-relation-to-prior-work)
7. [References](#7-references)

> [!NOTE]
> **Key takeaways:**
> - **Same statistical model, zero random jitter:** Exact calculation evaluates the exact same two-stage sampling model and VCF variant filters used previously, without random-number seeds.
> - **Faster null computation:** On real rice sequencing depth sets, single-thread threshold calculation takes **0.76 ms** for MutMap (`63.0×` faster than vectorized 10,000-run simulation) and **7.67 ms** for QTL-seq F<sub>6</sub> (`177.6×` faster).
> - **Three biases fixed automatically:** Strict inequality calling (`>`), polymorphic conditioning in backcrosses (`BC`), and seed stability at low read depth.

---

## 1. Why MutMap and QTL-seq Need a Null Distribution (and How Exact Calculation Works)

### Two coin-flip steps happen before every SNP-index

At any SNP that is **unlinked** to the trait of interest (the null hypothesis, H<sub>0</sub>), mutant alleles should be present at a known theoretical frequency. In a standard F<sub>2</sub> population, for example, genotypes segregate `AA : Aa : aa = 1 : 2 : 1`, so the mutant allele frequency `a` averages `0.50`.

In real data, however, an unlinked SNP rarely has an observed `SNP-index = 0.50` because two separate sampling steps add noise (**Fig. 1A**):

1. **Stage 1 (Plant sampling):** You pool a finite number of plants ($`N`$, carrying $`2N`$ chromosomes). Even before sequencing, the DNA pool itself can easily carry `40%` or `60%` mutant alleles ($`K`$ out of $`2N`$) instead of `50%`.
2. **Stage 2 (Read sampling):** You sequence that DNA pool to a finite total read depth ($`D`$). Counting how many of those reads carry the mutant allele ($`X`$) adds a second layer of binomial noise, yielding `SNP-index = X / D`.

Earlier pipelines simulated Stage 1 and Stage 2 **10,000 times** with random numbers (`--null-method sim`) to estimate the 95% (`p95`) and 99% (`p99`) background cutoffs. In v3, we evaluate the exact discrete probability mass function (PMF) directly by adding and multiplying the exact binomial weights.

#### Symbols used in this guide

| Symbol | Meaning | Notes |
| :---: | :--- | :--- |
| $`N`$ | Plants pooled into a bulk | Provides $`2N`$ chromosomes in diploid plants |
| $`K`$ | Mutant alleles in the plant pool | Integer from `0` to `2N` |
| $`f = K / (2N)`$ | True mutant allele frequency in the pool | Hidden pool frequency before sequencing |
| $`D`$ | Total read depth at a SNP | Number of reads covering the site |
| $`X`$ | Reads supporting the mutant allele | Integer from `0` to `D` (not read depth) |
| $`S = X / D`$ | Observed `SNP-index` | Discrete fraction in steps of `1 / D` |

### A worked example you can check by hand (`F2, 2 plants, 4× depth`)

Suppose you pool just $`N = 2`$ F<sub>2</sub> plants ($`2N = 4`$ chromosomes) and sequence to total depth $`D = 4\times`$:

- **Stage 1:** The number of mutant alleles $`K \in \{0, 1, 2, 3, 4\}`$ in the pool follows $`\text{Binomial}(4, 0.5)`$, giving pool probabilities `[6.25%, 25.00%, 37.50%, 25.00%, 6.25%]` (`f = 0, 0.25, 0.50, 0.75, 1.00`).
- **Stage 2:** Out of $`D = 4`$ sequenced reads, what is the chance that all 4 reads support the mutant allele ($`X = 4`$, giving `SNP-index = 1.00`) by pure chance? You weight $`f^4`$ across those five Stage 1 pool states (**Fig. 1B**):

```math
\Pr(X = 4 \mid D = 4) = 0.0625(0^4) + 0.25(0.25^4) + 0.375(0.50^4) + 0.25(0.75^4) + 0.0625(1^4) = 0.166016 \approx 16.60\%
```

Notice that nearly all of that `16.60%` tail comes from Stage 1 pools that happened to carry `3` or `4` mutant alleles (`7.91% + 6.25% = 14.16%`; **Fig. 1B**). If read sampling alone occurred around a fixed `50%` pool, only `6.25%` of sites would reach `SNP-index = 1.00`. Doing the same arithmetic for $`X = 0, 1, 2, 3`$ gives the complete exact distribution `[16.60%, 21.09%, 24.61%, 21.09%, 16.60%]`. In general form, the marginal read-count probability $`q(x)`$ at depth $`D`$ is:

```math
f_k = \frac{k}{2N}, \qquad q(x) = \sum_{k=0}^{2N} \Pr(K = k) \, \binom{D}{x} f_k^x (1 - f_k)^{D - x}
```

where $`f_k = 0`$ puts weight only on $`x = 0`$ and $`f_k = 1`$ puts weight only on $`x = D`$. Mathematically, this is the exact infinite-replicate limit ($`N_{\text{rep}} \to \infty`$) of the traditional Monte Carlo simulation, with zero sampling noise.

![Two-stage null sampling schematic and worked 2-plant 4x probability breakdown](images/fig1_exact_null_basics.png)

**Figure 1.** Two-stage sampling mechanism behind exact null thresholds. (A) Two sequential sampling steps generate variation at unlinked SNPs: pooling $`N`$ plants carrying $`K`$ mutant alleles (Stage 1) and sampling $`D`$ reads containing $`X`$ mutant reads (Stage 2). Exact v3 sums directly across all Stage 1 pool states weighted by their Stage 2 binomial read probabilities. (B) Breakdown of the five Stage 1 pool states for the hand-calculable example ($`N = 2`$ F<sub>2</sub> plants, $`D = 4`$ total reads), summing to `16.60%` for `X = 4` (`SNP-index = 1.00`), more than double the `6.25%` expected from a fixed `50%` pool.

### Accounting for population structure (`F2`, `Fn`, `RIL`, and `BC`)

Stage 1 depends on how the mapping population was generated:

- **F<sub>2</sub> population:** `K` mutant alleles among $`2N`$ chromosomes follow $`\text{Binomial}(2N, 0.5)`$.
- **Selfed generations (F<sub>n</sub>) and RILs:** After $`n - 1`$ selfing generations from F<sub>1</sub>, heterozygosity drops to $`h = 2^{-(n-1)}`$, leaving single-plant genotype probabilities `[(1 - h)/2, h, (1 - h)/2]` for `0`, `1`, and `2` mutant alleles (`AA`, `Aa`, `aa`). We compute the exact $`N`$-plant allele distribution via binary-exponentiation discrete convolution. In fully inbred RILs ($`h \to 0`$), every plant carries either `0` or `2` mutant alleles, so $`K`$ takes only even integers and bulk allele-frequency variance doubles relative to F<sub>2</sub>.
- **Backcross (BC<sub>k</sub>) population:** Repeatedly backcrossing to the reference parent (`AA`, coded with `-F` $`= k + 1`$) eliminates `aa` plants and produces heterozygous carriers (`Aa`) at rate $`2^{-k}`$. Thus the carrier count $`K \in \{0, \dots, N\}`$ follows $`\text{Binomial}(N, 2^{-k})`$ with realized frequency $`f_k = k / (2N)`$.

| Population | Genotype ratio (`AA : Aa : aa`) | Expected ALT freq. ($`E[f]`$) | Plant-pool variance ($`\text{Var}(f)`$) |
| :--- | :---: | :---: | :---: |
| F<sub>2</sub> | `0.2500 : 0.5000 : 0.2500` | `0.5000` | $`\frac{1}{8N}`$ |
| F<sub>3</sub> | `0.3750 : 0.2500 : 0.3750` | `0.5000` | $`\frac{3}{16N}`$ |
| F<sub>6</sub> | `0.4844 : 0.0313 : 0.4844` | `0.5000` | $`\frac{31}{128N}`$ |
| Complete RIL ($`h = 0`$) | `0.5000 : 0.0000 : 0.5000` | `0.5000` | $`\frac{1}{4N}`$ (2× F<sub>2</sub>) |
| BC<sub>1</sub> | `0.5000 : 0.5000 : 0.0000` | `0.2500` | $`\frac{1}{16N}`$ |
| BC<sub>2</sub> | `0.7500 : 0.2500 : 0.0000` | `0.1250` | $`\frac{3}{64N}`$ |
| BC<sub>3</sub> | `0.8750 : 0.1250 : 0.0000` | `0.0625` | $`\frac{7}{256N}`$ |

### Two-bulk probability grids and matching VCF filters

In two-bulk designs (**QTL-seq** and **MutMap+**), the two pools are independent under H<sub>0</sub>, so their read-count distributions combine into a $`(D_1 + 1) \times (D_2 + 1)`$ probability grid $`J(x_1, x_2) = q_1(x_1) q_2(x_2)`$ over $`|\Delta\text{SNP-index}| = |s_2 - s_1|`$. Before computing quantiles, we mask out exactly the same outcomes that variant calling discards from the real VCF, then renormalize the surviving cells to sum to 1:

1. **Polymorphic sites only:** Drop cells where both bulks are `0` mutant reads or both are `100%` mutant reads (in single-bulk MutMap, drop `x = 0`).
2. **Minimum SNP-index filter (`--min-SNPindex`, default `0.3`):** Drop cells where neither bulk reaches the minimum SNP-index cutoff (`s1 < m` and `s2 < m`, or `s < m` in MutMap).
3. **MutMap+ fixed background filter:** Drop cells where both bulks have `SNP-index >= 0.9` (parental fixed background variants, assuming an M<sub>2</sub> heterozygous locus modeled by two F<sub>2</sub> pools).

---

## 2. Does Exact Calculation Match the Old Simulation?

To verify equivalence, we tested the released `mutmap.index` and `qtlseq.index` exact functions against an independent generation-by-generation Mendelian simulator (stepping meiosis across generations without sharing production code):

- **Full distribution match:** For an F<sub>2</sub> pool ($`N = 20`$, 30× depth, unfiltered), every bin across the support matches a 10,000-run simulation closely (`max difference = 0.00363`; **Fig. 2A**). Across 20 random seeds, increasing replicates from `1,000` to `1,000,000` shrinks median cumulative error from `0.02125` to `0.00645`, `0.00187`, and `0.00052`, tracking $`1 / \sqrt{\text{runs}}`$ Monte Carlo convergence.
- **600 randomized parameter sets:** Across MutMap, MutMap+, QTL-seq F<sub>n</sub> (F<sub>2</sub>–F<sub>10</sub>), and QTL-seq BC<sub>k</sub> (BC<sub>1</sub>–BC<sub>3</sub>) spanning 5–150× depth, 5–100 plants, equal and unequal bulk depths, and $`m \in \{0.0, 0.3\}`$, exact cutoffs correlate tightly with 10,000-run simulations (`r = 0.99864`, mean absolute error `0.00397` for `p99`; `r = 0.99876`, mean error `0.00262` for `p95`; **Fig. 2B**). Mean bias is essentially zero (`+0.00032` for `p99`, `-0.00009` for `p95`).
- **Residuals shrink with depth:** Above 40× (`41–150×`), 100.0% of all 200 tested conditions fall within `±0.02` (mean error `0.00247`). Larger scatter at low depth occurs mainly when bulk depths are unequal (`D1 ≠ D2`), where joint grids have sparse probability pockets.

![Exact calculation vs. 10,000-run Mendelian simulation for a single distribution and 600 randomized scenarios](images/fig2_simulation_validation.png)

**Figure 2.** Concordance between exact calculation and 10,000-run Mendelian simulation. (A) Full SNP-index distribution for F<sub>2</sub> ($`N = 20`$ plants, 30× depth, unfiltered). (B) Exact vs. 10,000-run simulated `p95` and `p99` cutoffs across 600 randomized parameter sets spanning MutMap, MutMap+, QTL-seq F<sub>n</sub>, and QTL-seq BC<sub>k</sub> (5–150× depth, 5–100 plants).

Because exact calculation operates directly on integer counts rather than sampling millions of random numbers, cold-cache single-thread threshold computation drops from seconds to milliseconds:

| Workload | Exact calculation | Vectorized sim (10k runs) | Sequential sim (10k runs) | Speedup (vs. Vec / vs. Seq) |
| :--- | :---: | :---: | :---: | :---: |
| Rice MutMap (`26` depths) | `0.76 ms` | `47.90 ms` | `55.82 ms` | `63.0×` / `73.4×` |
| Rice QTL-seq F<sub>6</sub> (`350` depth pairs) | `7.67 ms` | `1,361.64 ms` | `3,761.47 ms` | `177.6×` / `490.5×` |
| Synthetic grid `10–200×` (`400` pairs) | `114.84 ms` | `1,700.96 ms` | `4,588.58 ms` | `14.8×` / `40.0×` |

*(Benchmarks measure only the null-threshold calculation step, excluding alignment and variant calling.)*

---

## 3. Three Practical Pitfalls Exposed by Exact Calculation

Exact discrete analysis uncovered three edge-case pitfalls that can distort false-positive rates or reproducibility in real BSA-seq pipelines.

### Pitfall 1: Inclusive (`>=`) vs. strict (`>`) cutoff comparison

Unlike continuous statistics, `SNP-index = X / D` sits on discrete steps where a single value holds substantial probability mass. At depth 5× (F<sub>2</sub>, $`N = 20`$, $`m = 0.3`$), only four mutant-filtered states exist:

| Observed SNP-index | Exact null probability | Cumulative probability | Called under `>= 0.80`? | Called under `> 0.80`? |
| :---: | :---: | :---: | :---: | :---: |
| `0.40` (2/5) | `37.30%` | `37.30%` | No | No |
| `0.60` (3/5) | `37.30%` | `74.60%` | No | No |
| **`0.80` (4/5)** | **`20.46%`** | **`95.07%` (`p95 = 0.80`)** | **Yes** | **No** |
| `1.00` (5/5) | `4.93%` | `100.00%` | **Yes** | **Yes** |

Because `p95` is defined as the smallest value where cumulative probability reaches at least `95%`, comparing with `>= p95` sweeps all `20.46%` mass sitting on `0.80` into the significant tail, inflating false positives to **`25.4%`** instead of `5%`. At 10×, `>= p95` yields `8.28%` false positives versus `2.11%` under strict `> p95`; at 15×, `10.16%` versus `3.98%`. (Earlier MutMap v2.4.0 and QTL-seq v2.2.9 threshold tables used `>=`, whereas `QTLseqr` uses `>`. MutMap/QTL-seq v3 standardizes on strict `>` everywhere.)

### Pitfall 2: Unfiltered null distributions in backcrosses (`BC`)

In advanced backcross populations, most unlinked loci carry few mutant alleles, so many sites appear monomorphic in low-depth sequencing and are filtered out of the VCF. At 10× ($`N = 20`$ plants per bulk, $`m = 0.0`$), leaving those unseen zero-difference cells inside the null reference lowers `p95` in BC<sub>3</sub> and inflates the false-positive rate on kept polymorphic sites to **`6.33%`**, versus **`1.20%`** when monomorphic cells are masked identically to the VCF:

| Population (`10×`, `20 plants`) | Monomorphic null fraction | Unmasked `p95` (FP rate) | Masked `p95` (FP rate) |
| :---: | :---: | :---: | :---: |
| BC<sub>1</sub> | `0.51%` | `0.40` (`2.87%`) | `0.40` (`2.87%`) |
| BC<sub>2</sub> | `8.96%` | `0.30` (`3.56%`) | `0.30` (`3.56%`) |
| **BC<sub>3</sub>** | **`31.36%`** | **`0.20` (`6.33%`)** | **`0.30` (`1.20%`)** |

### Pitfall 3: Random-seed step jumps at low depth

When exact cumulative probability lands just above `95%` or `99%`, minor Monte Carlo sampling error shifts the discrete threshold by one full read step (`1 / D`). For example, in F<sub>2</sub> ($`N = 15`$ plants, 20× depth, unfiltered), exact `CDF(0.80) = 99.06%`, setting `p99 = 0.80`, whereas a 10,000-run simulation (`seed = 2`) yielded `CDF(0.80) = 98.91%` and jumped a full `0.05` step to `p99 = 0.85`. On real low-depth sequencing data, this same boundary instability shifts sliding-window cutoffs across runs (see the `-0.10` dip at `5×` sites in **Fig. 4C**). Exact calculation removes random seed jumps altogether.

---

## 4. Experimental Design Guide: Bulk Size vs. Read Depth

Exact variance decomposition clarifies why deeper sequencing yields diminishing returns once read noise drops below biological pool noise (**Fig. 3**). For any symmetric selfing generation F<sub>n</sub> with heterozygosity $`h = 2^{-(n-1)}`$, total variance of single-bulk `SNP-index = S` splits into two additive terms:

```math
\text{Var}(S) = \underbrace{\frac{1 - h}{4N}}_{\text{Stage 1: plant sampling}} + \underbrace{\frac{\frac{1}{4} - \frac{1 - h}{4N}}{D}}_{\text{Stage 2: read sampling}}
```

Equating both terms yields a simple rule of thumb for the **crossover depth $`D^*`$** where plant-pool noise and read noise each contribute `50%`:

```math
D^* = \frac{N}{1 - h} - 1
```

- **In F<sub>2</sub> ($`h = 0.5`$) with 20 plants:** $`D^* = 39\times`$ (**Fig. 3A**). By 30×, plant sampling already accounts for `43%` of total variance; raising depth from `30×` to `1,000×` lowers exact `p99` only from `0.767` to `0.686`. Increasing bulk size $`N`$ is required to push background thresholds lower.
- **In complete RILs ($`h = 0`$) with 20 plants:** Stage 1 variance doubles, so plant sampling hits `50%` at half the depth ($`D^* = 19\times`$) and reaches `84%` by 100×. Accordingly, two-bulk $`|\Delta\text{SNP-index}|`$ cutoffs at fixed depth (`D = 30×`, `N = 20`, `m = 0.0`) increase from `0.433` (F<sub>2</sub>) to `0.500` (RIL), while lower donor allele frequencies in backcrosses yield tighter cutoffs (`0.333` in BC<sub>1</sub>, `0.233` in BC<sub>3</sub>; **Fig. 3B**).

![Experimental design curves showing threshold plateaus by bulk size and population differences](images/fig3_experimental_design.png)

**Figure 3.** Bulk size and population generation constrain null thresholds. (A) Exact `99%` cutoffs in single-bulk F<sub>2</sub> (unfiltered) level off at a floor determined by bulk size (`10–100` plants); the open circle highlights `39×` (`p99 = 0.744`), where plant sampling reaches `50%` of total variance for `20` plants. (B) Two-bulk exact `99%` cutoffs (`20` plants per bulk, `m = 0.0`, polymorphic-conditioned) across `RIL (inbred)`, F<sub>2</sub>, BC<sub>1</sub>, and BC<sub>3</sub>. Late selfing generations (F<sub>6</sub>) closely track complete RILs (values in lookup table below).

### Breeder's quick-reference lookup table (`p95 / p99`, exact)

| Design (filter cutoff) | Plants / bulk | `10×` | `20×` | `30×` | `50×` | `100×` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Single-bulk F<sub>2</sub> (`m = 0.3`) | `10` | `0.800 / 0.900` | `0.750 / 0.850` | `0.733 / 0.833` | `0.720 / 0.800` | `0.700 / 0.780` |
| Single-bulk F<sub>2</sub> (`m = 0.3`) | `20` | `0.800 / 0.900` | `0.750 / 0.800` | `0.700 / 0.767` | `0.680 / 0.740` | `0.650 / 0.710` |
| Single-bulk F<sub>2</sub> (`m = 0.3`) | `50` | `0.800 / 0.900` | `0.700 / 0.800` | `0.667 / 0.733` | `0.640 / 0.700` | `0.620 / 0.660` |
| Single-bulk F<sub>2</sub> (`m = 0.3`) | `100` | `0.800 / 0.900` | `0.700 / 0.750` | `0.667 / 0.733` | `0.620 / 0.680` | `0.600 / 0.640` |
| Two-bulk F<sub>2</sub> (`m = 0.3`) | `20` | `0.500 / 0.600` | `0.350 / 0.500` | `0.333 / 0.433` | `0.300 / 0.380` | `0.260 / 0.340` |
| Two-bulk F<sub>3</sub> (`m = 0.3`) | `20` | `0.500 / 0.600` | `0.400 / 0.500` | `0.367 / 0.467` | `0.320 / 0.420` | `0.300 / 0.390` |
| Two-bulk F<sub>6</sub> (`m = 0.3`) | `20` | `0.500 / 0.700` | `0.450 / 0.550` | `0.400 / 0.500` | `0.360 / 0.460` | `0.330 / 0.430` |
| Two-bulk RIL (`m = 0.3`) | `20` | `0.500 / 0.700` | `0.450 / 0.550` | `0.400 / 0.500` | `0.360 / 0.480` | `0.340 / 0.440` |
| Two-bulk BC<sub>1</sub> (`m = 0.0`) | `20` | `0.400 / 0.500` | `0.300 / 0.400` | `0.267 / 0.333` | `0.220 / 0.300` | `0.200 / 0.260` |
| Two-bulk BC<sub>3</sub> (`m = 0.0`) | `20` | `0.300 / 0.400` | `0.200 / 0.250` | `0.167 / 0.233` | `0.140 / 0.200` | `0.120 / 0.170` |

---

## 5. Validation on Real Rice Whole-Genome Data

We evaluated exact vs. 20-seed simulation thresholds (`10,000` runs per seed) under identical sliding-window smoothing on two published rice datasets (**Fig. 4**):

1. **Rice MutMap (`Hit1917-pl1`, Chr 10, `89` SNPs, median depth `10×`, `2 Mb` window / `100 kb` step):**  
   Exact thresholds cleanly recovered the causal *CAO* locus at `22.48 Mb` (`15` windows above `p95`, `4` above `p99`; **Fig. 4A**). Notice the **`-0.10` dip** around `6.75 Mb` in **Fig. 4C**: at 5× depth (`7` SNPs on Chr 10), exact `CDF(0.80) = 95.065%` sits just above `95%`, so `4` of the `20` random seeds dipped below `95%` and jumped `p95` from `0.80` to `1.00` (`+0.20`). Averaged inside a sparse 2-SNP window, that single-site jump shifted the window `p95` curve by `-0.10` and flipped the significance call on a boundary window at `20.80 Mb` adjacent to *CAO*.
2. **Rice QTL-seq F<sub>6</sub> (`Nortai × Hitomebore`, Chr 6, `2,401` SNPs, median depths `10×` / `9×`, `1 Mb` window / `50 kb` step):**  
   Exact cutoffs cleanly isolated the chromosome 6 blast resistance QTL peak (`63` `p95` windows, `42` `p99` windows; **Fig. 4B**). Across 20 simulation seeds over the `566` valid windows, simulated `p99` cutoffs drifted by up to `0.0625` (`0.0264` at `p95`; **Fig. 4D**), flipping `1` boundary window at `p99`. Exact PMFs eliminate these seed-dependent discrepancies completely.

![Real rice whole-genome validation on MutMap Chr 10 and QTL-seq F6 Chr 6](images/fig4_real_rice_validation.png)

**Figure 4.** Validation on real rice whole-genome sequencing datasets across 20 random simulation seeds. (A) Rice MutMap profile on chromosome 10 (`Hit1917-pl1`), recovering the causal *CAO* gene (`22.48 Mb`). (B) Rice QTL-seq F<sub>6</sub> profile on chromosome 6 (`Nortai × Hitomebore`), recovering the blast resistance QTL peak. (C, D) Window-level cutoff differences (`Exact − Sim`) across 20 seeds along chromosome 10 (C) and chromosome 6 (D), showing the `-0.10` step jump caused by `5×` depth SNPs at `p95` and the boundary windows whose significance flipped with seed choice.

---

## 6. Scope, Caveats, and Relation to Prior Work

- **Window-averaged thresholds:** Following standard MutMap and QTL-seq conventions (Abe *et al.* 2012, Takagi *et al.* 2013), `mean_p95` and `mean_p99` curves average per-site exact cutoffs within each sliding window. They do not model linkage disequilibrium between adjacent markers or apply genome-wide multiple-testing corrections (a practical caveat on highly fragmented assemblies with thousands of short contigs).
- **Null-only experimental design:** The variance breakdown in Section 4 models background noise under H<sub>0</sub>; power optimization for linked minor QTLs also depends on QTL effect size, recombination rate, and selection intensity under H<sub>1</sub> (Huang *et al.* 2022).
- **Relation to prior BSA-seq theory:** Earlier statistical studies introduced smoothed $`G'`$-statistics (Magwene *et al.* 2011), block regression mapping (BRM; Huang *et al.* 2020), Fisher's exact tests (Zhang and Panthee 2020), and simulation-based optimization (James *et al.* 2013, Huang *et al.* 2022). Rather than replacing SNP-index with a different test statistic, v3 preserves the filter-conditioned SNP-index / $`\Delta\text{SNP-index}`$ framework used across empirical crop studies and makes its exact discrete thresholds deterministic on real sequencing data.
- **Usage:** MutMap v3.0.0 and QTL-seq v3.0.0 use `--null-method exact` by default (pass `--null-method sim` for the vectorized Monte Carlo fallback).

---

## 7. References

- Abe, A. *et al.* (2012) Genome sequencing reveals agronomically important loci in rice using MutMap. *Nat. Biotechnol.* 30: 174–178.
- Fekih, R. *et al.* (2013) MutMap+: genetic mapping and mutant identification without crossing in rice. *PLoS ONE* 8: e68529.
- Huang, L., Tang, W., Bu, S., and Wu, W. (2020) BRM: a statistical method for QTL mapping based on bulked segregant analysis by deep sequencing. *Bioinformatics* 36: 2150–2156.
- Huang, L., Tang, W., and Wu, W. (2022) Optimization of BSA-seq experiment for QTL mapping. *G3* 12: jkab370.
- James, G. V. *et al.* (2013) User guide for mapping-by-sequencing in *Arabidopsis*. *Genome Biol.* 14: R61.
- Magwene, P. M., Willis, J. H., and Kelly, J. K. (2011) The statistics of bulk segregant analysis using next generation sequencing. *PLoS Comput. Biol.* 7: e1002255.
- Mansfeld, B. N., and Grumet, R. (2018) QTLseqr: an R package for bulk segregant analysis with next-generation sequencing. *Plant Genome* 11: 180006.
- Sugihara, Y. *et al.* (2022) High-performance pipeline for MutMap and QTL-seq. *PeerJ* 10: e13170.
- Takagi, H. *et al.* (2013) QTL-seq: rapid mapping of quantitative trait loci in rice by whole genome resequencing of DNA from two bulked populations. *Plant J.* 74: 174–183.
- Zhang, J., and Panthee, D. R. (2020) PyBSASeq: a novel, simple, and effective algorithm for BSA-Seq data analysis. *G3* 10: 1471–1479.
