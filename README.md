# BSA-ED

[中文说明](README_CN.md) · [Example results](examples/results) · [Changelog](CHANGELOG.md) · [MIT license](LICENSE)

Scan a joint VCF for regions where two phenotypic bulks differ in allele frequency. BSA-ED computes Euclidean distance (ED) at biallelic SNPs, averages a chosen power of ED in physical windows and reports peaks above empirical thresholds. It uses Python 3.9+ and the standard library.

## Quick start

Download the [v1.0.0 source archive](https://github.com/Xinpeng-Gao/BSA-ED/archive/refs/tags/v1.0.0.zip), extract it and open a terminal in the extracted directory. For your own VCF, the only file you need is `ed_bsa.py`.

```bash
python ed_bsa.py examples/example.vcf -o demo
```

Open `demo/ED4.svg` and `demo/intervals.tsv`. The synthetic example retains 478 of 480 records and produces 202 eligible windows. At P99, three windows form two intervals. The highest peak is on chr2 at 2,850,000 bp with a mean ED⁴ of 0.987285.

![Window mean ED to the fourth power for the synthetic example. The main peak is on chromosome 2.](docs/ED4.svg)

On Windows you can substitute `py -3` for `python`. On Linux or macOS you can use `python3`. Choose a new output directory for each run.

## Run your data

```bash
python ed_bsa.py joint.vcf.gz --list-samples
python ed_bsa.py joint.vcf.gz --b0 Low --b1 High -o scan
```

Replace Low and High with the exact sample names. With two samples, omitting both options uses their VCF order. For more than two, specify both. Reversing the bulks reverses the signed difference and preserves ED. Run each population separately.

- Supply a coordinate-sorted joint variant VCF with a contiguous block per chromosome. Plain VCF, gzip and BGZF are read sequentially without an index. BCF and per-sample gVCFs are unsupported.
- Both bulks need complete FORMAT/GT and FORMAT/AD. AD gives REF and ALT read counts, in that order. A total depth alone cannot recover those counts.
- Contig lengths come from `##contig` lines or `--fai genome.fa.fai`. A headerless two-column name/length file also works. Conflicting lengths stop the run. Missing lengths fall back to the last observed POS with a warning, which can omit terminal windows.
- By default all contigs with records contribute. Restrict the analysis with `--chrom chr1,chr2`. Using a subset changes the empirical reference distribution. Use the intended full genome for genome-wide thresholds.
- Use `--filtered` only after upstream site quality, SNP cluster and genotype quality filtering. This skips the hard filters, cluster detection and GQ check while preserving FILTER, FT, genotype and read-count checks.

### Choose the score

```bash
python ed_bsa.py joint.vcf --power 5 --window 2000000 --step 50000 -o ed5_scan
python ed_bsa.py filtered.vcf.gz --filtered --power 2 --no-sites -o ed2_scan
```

| `--power` | Per-SNP score | Window column | Plot |
|---|---|---|---|
| 1 | ED | ED_mean | ED.svg |
| 2 | ED² | ED2_mean | ED2.svg |
| 4 (default) | ED⁴ | ED4_mean | ED4.svg |
| 5 | ED⁵ | ED5_mean | ED5.svg |

For bulk *i*, let *fᵢ* = ALTᵢ / (REFᵢ + ALTᵢ) and Δ = *f₁* − *f₀*. For biallelic SNPs, ED = √2 × |Δ|. A window's score is the arithmetic mean of **per-SNP ED raised to the selected power**. For *f₀* = 0.20 and *f₁* = 0.70, ED ≈ 0.707107 and ED⁴ = 0.25. Higher powers place more weight on large differences. Each run derives new thresholds from its own scores.

## Filtering and windows

1. Accept FILTER and sample FT values of PASS or `.`, including absent FT. In raw mode remove SNPs with QD < 2, ReadPosRankSum < −8, FS > 60, QUAL < 30 or INFO/DP < 4. On the survivors, reject clusters of at least three SNP records within four bases (last POS − first POS < 4). Multi-allelic SNPs can contribute to a cluster. Also reject QD < 4, MQ < 40 or either GQ < 5. Missing quality annotations skip the corresponding test and are counted in `run.json`.
2. Keep biallelic A/C/G/T SNPs with valid GT and two nonnegative AD counts per bulk. Require combined minor read count min(ΣREF, ΣALT) ≥ 3, depth REF + ALT ≥ 10 per bulk and at least one ALT fraction ≥ 0.30 after Python `.2f` formatting. Only this cutoff uses rounded fractions. Tune with `--min-mac`, `--min-depth` and `--min-alt`.
3. Start at 1 bp, using complete 1 Mb windows every 50 kb. Both endpoints are inclusive. The center is rounded down. Each window needs at least 20 SNPs and a maximum gap no larger than half the window width. Gaps include distances to both edges and differences between adjacent positions. Set `--window`, `--step`, `--min-snps` or `--max-gap` to change these settings. Physical distances are in bp.
4. Across eligible windows, estimate P95, P99 and P99.5 by linear interpolation at zero-based rank (n − 1) × q. Only scores strictly above each cutoff qualify. Combine consecutive qualifying starts on the same chromosome into intervals. A break splits the run even if physical spans overlap. Rank intervals by peak score, using the earliest center for tied peaks.

**Interpretation.** These percentiles describe the observed score distribution. Overlapping windows are correlated. Treat the intervals as candidates for follow-up. The cutoffs do not provide p-values, confidence intervals or evidence of causation. Ties or few eligible windows can leave no peaks.

## Output guide

| File | What to check |
|---|---|
| `intervals.tsv` | Filter by level, then inspect rank, interval bounds, peak center, score and peak-window bounds. |
| `thresholds.tsv` | Cutoffs, total and eligible windows, crossing counts and interval counts. |
| `windows.tsv` | Coordinates, SNP counts, maximum gaps, eligibility, mean Δ, mean absolute Δ, selected score and crossing flags. Ineligible windows use NA. |
| `sites.tsv.gz` | REF/ALT counts, frequencies, Δ, absolute Δ, raw ED and the selected power. Use `--no-sites` to omit this file. |
| `ED4.svg` or selected equivalent | Browser-readable vector plot with P95 and P99 lines. |
| `chromosomes.tsv`, `qc.tsv` | Length sources, per-contig totals and first-failure counts. |
| `run.json` | Version, inputs, bulk order, options, missing annotations, thresholds and warnings. |

A successful scan returns 0. With no eligible windows, the program exits with code 2, retains diagnostics and writes header-only threshold and interval tables without a plot. Check sample names, read depths, marker density and reference lengths. Discard partial outputs after input errors. Run `python ed_bsa.py --help` for all options.

## Tests

```bash
python -m unittest discover -s tests -v
```

The tests use synthetic data only. They check the four scoring modes, compressed input, bulk order, filtering, gap rules, interval boundaries and common input errors.
