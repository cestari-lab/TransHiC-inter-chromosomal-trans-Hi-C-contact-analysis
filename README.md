# TransHiC — inter-chromosomal Hi-C contact analysis

One script, `trans_contacts.py`, that measures which chromosome pairs contact each other more or less than expected, using Hi-C contact matrices in `.cool` format.

It was written for *Leishmania mexicana* (34 chromosomes), but it works for any genome.

## Install

```bash
pip install -r requirements.txt
```

## Run

Give each condition a name and its `.cool` file:

```bash
python trans_contacts.py \
    --cool WT=WT.cool CAS9=CAS9.cool DAC4=DAC4.cool DAC4_ab=DAC4_ab.cool \
    --outdir trans_results
```

Options:
- `--chrom-regex '^LmxM379c_chr\.\d+$'` keeps only the chromosomes whose names match (use it to drop scaffolds).
- For `.mcool` files, add the resolution: `WT=WT.mcool::resolutions/5000`.

## What it calculates

For each condition:

1. **Trans contacts per chromosome pair.** Contacts between bins on different chromosomes are summed for every pair (A, B). With 34 chromosomes that is 561 pairs.
2. **Enrichment against chromosome size.** The expected number of contacts assumes contacts are proportional to the two chromosome lengths:

   `E(A,B) = N_trans × L_A × L_B / Σ_{i<j} L_i × L_j`

   where `N_trans` is the total trans contacts in that condition. The expected values add up to `N_trans`.
   - `log2FC = log2[(observed + 1) / (expected + 1)]` (positive = more contacts than size predicts)
   - chi-square test, `χ² = (O − E)² / E`, df = 1
   - Benjamini–Hochberg FDR within each condition
3. **Row-normalized enrichment.** This removes the remaining size bias, so chromosomes of different sizes can be compared directly:
   - `frac(A→B) = contacts(A,B) / Σ_B contacts(A,B)`
   - `frac_sym(A,B) = [frac(A→B) + frac(B→A)] / 2`
   - `log2FC_rownorm = log2[frac_sym(A,B) / f̄]`, where `f̄` is the mean of all off-diagonal `frac_sym` values

## Output (`--outdir`)

| File | Content |
|---|---|
| `trans_enrichment.tsv` | condition, chromosome pair, lengths, observed, expected, log2FC, χ², p-value, BH-adjusted p-value |
| `trans_rownorm_enrichment.tsv` | condition, chromosome pair, `frac_sym`, `log2FC_rownorm` |
| `summary.tsv` | total trans contacts and number of significant pairs per condition |
| `plots/<condition>_size_log2FC.png` | chromosome × chromosome heatmap of the size enrichment |
| `plots/<condition>_rownorm_log2FC.png` | chromosome × chromosome heatmap of the row-normalized enrichment |

## Notes

- The script uses the values stored in the `.cool` file as they are. In our analysis these were KR-balanced, depth-matched 5 kb matrices.
- With millions of trans contacts, the chi-square test calls almost every pair significant. Use log2FC to judge effect size, and the adjusted p-value only as a filter.

## Citation

If you use this code, please cite the accompanying paper (reference to be added).

## License

MIT, see `LICENSE`.
