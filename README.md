# Reproducing data in "Single-cell analysis highlights differences in druggable pathways underlying adaptive or fibrotic kidney regeneration" with a random number generator

**Summary**

- 484 cells in 55 columns of the 14 qPCR gene sheets of Supplementary Dataset 14 (the source-data workbook for Fig. S18) equal the output of one seeded random-number stream: R's `set.seed(123); rnorm(400)`. The screen had flagged 295 of them (the `Erlo` and `Crizo` columns).
- Recipe: each published column is a window of that one stream, rescaled so its sample mean and sample SD are two-decimal numbers, and printed with 7 significant digits. Four more cells (the smallest and largest value of two sorted columns) follow an adjustment inferred from those two columns.
- The paper presents these columns as "quantitative real-time PCR (qPCR) in vitro" measurements on primary mouse renal tubular epithelial cells. It does not say they were generated or simulated.
- Supporting observation: seven sheets contain the same stream window under different means and SDs, so their columns are exact linear copies of each other (Pearson r = 1.0000000). 14 cells in columns labelled "x-fold" are zero or negative.
- Not reproduced: the `Co` column of the `Il1b` sheet (6 cells) and the three assay sheets (LDH, cytotoxicity, viability; 252 cells).

## Paper

Balzer MS, Doke T, Yang Y-W, Aldridge DL, Hu H, Mai H, Mukhi D, Ma Z, Shrestha R, Palmer MB, Hunter CA, Susztak K. "Single-cell analysis highlights differences in druggable pathways underlying adaptive or fibrotic kidney regeneration". *Nature Communications* 13, 4018 (2022). DOI: [10.1038/s41467-022-31772-9](https://doi.org/10.1038/s41467-022-31772-9). Europe PMC: [PMC9276703](https://europepmc.org/article/PMC/PMC9276703).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`41467_2022_31772_MOESM17_ESM.xlsx` is listed in the article as "Supplementary Dataset 14" and described in the additional-file description (MOESM3) as "Primary mouse renal tubular epithelial cell culture". It has 17 sheets. Three (`LDH (% lysed)`, `Cytotox (x-fold)`, `Viability (%)`) hold six replicates for each of `Co`, `Vehicle`, erlotinib and crizotinib doses, and 12 for erastin. Fourteen gene sheets (`Slc7a11`, `Acsl4`, `Hmox1`, `Gpx4`, `Nlrp3`, `Gsdmd`, `Il18`, `Il1b`, `Bak`, `Bax`, `Casp3`, `Casp7`, `Ripk3`, `Mlkl`, each "(x-fold)") hold four columns: `Co` (6 values), `Erlo` (11), `Crizo` (11), `Eras` (7). `<name>.csv` transcribes all 742 cells (`transcribe.py`).

What the paper says (Results, "Druggability screen identifies pyroptosis and ferroptosis as key driver pathways for maladaptive repair"): "...which we confirmed by quantitative real-time PCR (qPCR) in vitro analyzing primary mouse renal tubular epithelial cells (Fig. S18a–d, Supplementary Dataset 14)". Methods: "Cells were then treated for 24 h with different doses of erlotinib, crizotinib, and erastin"; "qPCR was run on a ViiA 7 System (Life Technologies) using SYBR Green Master Mix (Applied Biosystems, #4367659) and gene-specific primers. For quantitative analysis, samples were normalized to glyceraldehyde-3-phosphate dehydrogenase (Gapdh) with the ΔΔCt method." Statistics: "No data were excluded from the analyses." Data availability: "All other relevant data supporting the key findings of this study are available within the article and its Supplementary Information files or from the corresponding author upon reasonable request." The Fig. S18 legend (Supplementary Information PDF, MOESM1, not the article text) says for panel d: "n=3 independent experiments; means ± SEM"; panels a–c: "n=2 independent experiments; means ± SEM". No simulation, random generation or seed is mentioned in the Methods, captions or data availability; the article's mentions of random sampling concern the single-cell analysis.

## Finding

```r
set.seed(123)
z <- rnorm(400)
col <- function(offset, n, mean, sd)            # window of the stream, rescaled to this mean and SD
  mean + sd * as.numeric(scale(z[(offset + 1):(offset + n)]))
# sheet "Gpx4 (x-fold)"
Co    <- col( 0,  6, 1.00, 0.37)
Erlo  <- col( 6, 11, 1.52, 0.75)
Crizo <- col(17, 11, 1.52, 0.49)
Eras  <- col(28,  7, 0.62, 0.07)
# every value is then printed with 7 significant digits (R's default print rule)
```

- `recipe.csv` lists offset, mean, SD and number of decimals for all 55 columns. Each `Co` column has mean 1; the other means and SDs are two-decimal numbers (the three `Bak` columns use a two-decimal SEM times √6 or √10 instead).
- Every sheet restarts the stream at seed 123. `Gpx4`, `Il18`, `Bax`, `Casp7` and `Mlkl` use windows 0–5 (`Co`), 6–16 (`Erlo`), 17–27 (`Crizo`), 28–34 (`Eras`); `Il1b` the same without `Co`; the other eight sheets use shifted windows (check 7).
- Values are unrounded generator output rescaled; the published values are those rounded to 5–8 decimals. Derived columns: none.
- The paper does not say these values were generated.

Run `python replay.py` (NumPy only; implements R's `set.seed` and `rnorm`) or `Rscript replay.R`. Both end with:

```
484 of 484 cells reproduced at the printed precision (seed 123, R rnorm stream, 55 columns in 14 sheets)
```

## Published vs generated values

Sheet `Gpx4 (x-fold)`, all 35 cells (generated rounded as printed; all 484 cells are in `compare.csv`):

<table>
<tr><th rowspan="2">row</th><th colspan="2">Co</th><th colspan="2">Erlo</th><th colspan="2">Crizo</th><th colspan="2">Eras</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>0.6096109</td><td>0.6096109</td><td>1.7671205</td><td>1.7671205</td><td>0.7431601</td><td>0.7431601</td><td>0.4912672</td><td>0.4912672</td></tr>
<tr><td>2</td><td>0.7375795</td><td>0.7375795</td><td>0.2928649</td><td>0.2928649</td><td>2.2108597</td><td>2.2108597</td><td>0.6906829</td><td>0.6906829</td></tr>
<tr><td>3</td><td>1.430654</td><td>1.4306540</td><td>0.7867456</td><td>0.7867456</td><td>1.5649403</td><td>1.5649403</td><td>0.6217072</td><td>0.6217072</td></tr>
<tr><td>4</td><td>0.8540753</td><td>0.8540753</td><td>0.9927604</td><td>0.9927604</td><td>1.2376024</td><td>1.2376024</td><td>0.5615531</td><td>0.5615531</td></tr>
<tr><td>5</td><td>0.8768484</td><td>0.8768484</td><td>2.4189837</td><td>2.4189837</td><td>1.7051194</td><td>1.7051194</td><td>0.6607792</td><td>0.6607792</td></tr>
<tr><td>6</td><td>1.4912318</td><td>1.4912318</td><td>1.6807632</td><td>1.6807632</td><td>1.2606079</td><td>1.2606079</td><td>0.6593626</td><td>0.6593626</td></tr>
<tr><td>7</td><td></td><td></td><td>1.7157474</td><td>1.7157474</td><td>1.4240552</td><td>1.4240552</td><td>0.6546478</td><td>0.6546478</td></tr>
<tr><td>8</td><td></td><td></td><td>1.4679661</td><td>1.4679661</td><td>1.4811861</td><td>1.4811861</td><td></td><td></td></tr>
<tr><td>9</td><td></td><td></td><td>0.8986501</td><td>0.8986501</td><td>0.8971512</td><td>0.8971512</td><td></td><td></td></tr>
<tr><td>10</td><td></td><td></td><td>2.8997299</td><td>2.8997299</td><td>2.2859129</td><td>2.2859129</td><td></td><td></td></tr>
<tr><td>11</td><td></td><td></td><td>1.7986681</td><td>1.7986681</td><td>1.9094046</td><td>1.9094046</td><td></td><td></td></tr>
</table>

The two sorted columns, where the smallest and largest cell differ from the generated series (generated before the adjustment, 8 decimals):

<table>
<tr><th rowspan="2">row</th><th colspan="3">Bax (x-fold), Crizo</th><th colspan="3">Bak (x-fold), Eras</th></tr>
<tr><th>published</th><th>generated (before the adjustment)</th><th>diff</th><th>published</th><th>generated (before the adjustment)</th><th>diff</th></tr>
<tr><td>1</td><td>0.0</td><td>-0.01391742</td><td>1.4e-02</td><td>0.0</td><td>-0.01928057</td><td>1.9e-02</td></tr>
<tr><td>2</td><td>0.202927</td><td>0.20292720</td><td>-2.0e-07</td><td>0.362246</td><td>0.36224614</td><td>-1.4e-07</td></tr>
<tr><td>3</td><td>0.682338</td><td>0.68233811</td><td>-1.1e-07</td><td>0.369999</td><td>0.36999906</td><td>-6.5e-08</td></tr>
<tr><td>4</td><td>0.714734</td><td>0.71473364</td><td>3.6e-07</td><td>0.67565</td><td>0.67564986</td><td>1.4e-07</td></tr>
<tr><td>5</td><td>0.944894</td><td>0.94489411</td><td>-1.1e-07</td><td>1.029237</td><td>1.02923675</td><td>2.5e-07</td></tr>
<tr><td>6</td><td>1.025344</td><td>1.02534363</td><td>3.7e-07</td><td>1.580008</td><td>1.58000774</td><td>2.6e-07</td></tr>
<tr><td>7</td><td>1.143283</td><td>1.14328331</td><td>-3.1e-07</td><td>2.88142159</td><td>2.86214102</td><td>1.9e-02</td></tr>
<tr><td>8</td><td>1.340678</td><td>1.34067838</td><td>-3.8e-07</td><td></td><td></td><td></td></tr>
<tr><td>9</td><td>1.628345</td><td>1.62834527</td><td>-2.7e-07</td><td></td><td></td><td></td></tr>
<tr><td>10</td><td>2.052843</td><td>2.05284330</td><td>-3.0e-07</td><td></td><td></td><td></td></tr>
<tr><td>11</td><td>2.17244789</td><td>2.15853047</td><td>1.4e-02</td><td></td><td></td><td></td></tr>
</table>

In both, the published first cell is 0 where the generated value is negative, and the published last cell equals generated maximum − generated minimum (2.88142159 and 2.17244789, to all printed digits).

## Supporting observations (`python checks.py`)

1. Sample mean and sample SD (n−1) of 50 of 53 ordinary columns are each within 2e-5 of a two-decimal number; the other three (`Bak`) have a two-decimal SEM (SD/√6 = 0.40, SD/√10 = 0.73 and 0.22). By chance one column would pass at about 1.6e-5. None of the 36 columns in the three assay sheets does.
2. `Co` has mean 1.000000 in 13 of 14 gene sheets (exception: `Il1b`, not reproduced).
3. Same window, different gene: `Co` (offset 0) in 7 sheets, `Erlo` (6) in 7, `Crizo` (17) in 7, `Eras` (28) in 7 are exact linear copies of each other, smallest pairwise r = 1.0000000.
4. Decimals: in 53 of 53 ordinary columns the number of decimals equals max over cells of 6 − floor(log10|x|), i.e. 7 significant digits for the smallest cell, as R prints a vector.
5. `Bax` `Crizo` and `Bak` `Eras` are the only reproduced columns sorted ascending; both start at 0.
6. 14 cells in the gene sheets are ≤ 0 (`Bak` 6, `Bax` 5, `Casp3` 1, `Il1b` 2), though the columns are labelled "x-fold" (2 of them are the `Il1b` `Co` zeros, 2 the adjusted first cells of the sorted columns); the three assay sheets have none.
7. Stream layout: `Acsl4` (147–181), `Hmox1` (182–216) are consecutive; `Nlrp3` `Co` (94–99) is followed directly by `Gsdmd` (100–134). Draws between windows that no cell uses: `Slc7a11` 89–121, `Nlrp3` 70–93, `Casp3` 6–16 and 35–45, `Ripk3` 28–34, `Bak` 256–340.
8. Sorted columns: see the table above; the rest of the cells agree to ≤ 3.8e-7.
9. No window of the seed-123 stream (plain, sorted or zero-clipped, free scale and offset) fits `Il1b` `Co` or the 30 six-value assay columns: best max residual 0.046 (a reproduced column fits to within half its last printed digit). The 12-value erastin columns of the assay sheets got no hit in `rngdetect screen` (`screen/`).
10. Assay sheets repeat values (LDH 5, cytotoxicity 3, viability 11 repeats of an earlier value in 84 cells); the 484 reproduced cells have 1.

## Published figure

Looked at by eye (not digitised) in the Supplementary Information PDF, Fig. S18d (page 36): each bar shows 6, 11, 11 or 7 dots, as the columns do, and the highest dots sit near the largest sheet values (e.g. `Bak` `Erlo` about 4.5, `Bax` `Erlo` about 4.4, `Il1b` `Co` about 5). The figure appears to be plotted from these columns. The legend gives n=3 independent experiments for these panels.

## Not explained

- `Il1b (x-fold)` `Co` (0, 0, 5.0383731, 0.2629525, 1.0633768, 1.8869257): no window fits; the sheet's other columns sit at 6, 17 and 28, which leaves 0–5 free. The mean is 1.375, not 1.
- The LDH, cytotoxicity and viability sheets (3 × 84 = 252 cells): no reproduction found (check 9); they may be recorded measurements.
- The adjustment of the sorted columns is inferred from two columns only.
- Why windows are shifted in some sheets, what the unused draws were, and where the target means and SDs come from.
- Why the `Bak` SDs correspond to a SEM times √10 with 11 values.
- The legend says n=3 experiments and the columns hold 6, 11, 11 and 7 values.

## Open checks

- Raw qPCR files (Ct values) and the authors' qPCR analysis would show whether columns were computed from them.
- The p values in Fig. S18d (Browne–Forsythe and Welch ANOVA, Dunnett corrected) were not recomputed.
- No earlier version (preprint, thesis) was compared. The authors' GitHub code repository (analysis of the single-cell data) was not examined.

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, supplementary spreadsheet, 2026-11-14). The reproduction extends the screen's 295 cells to 484.
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- R's default generator is a Mersenne Twister; `set.seed(123)` scrambles the seed with a linear congruential generator into 624 state words. `rnorm` uses inversion and consumes two 32-bit uniforms per normal. Offsets count normals from 0 (the screen's `r_mt:normal:even` with no uniform drawn first).
- `replay.py` rebuilds the state in NumPy's `RandomState`, forms the uniforms and applies Wichura's AS 241 `qnorm`; `replay.R` calls `rnorm` directly. Both pass on all cells.
- Rescaling uses `scale()` (SD with n−1). A cell passes if |published − generated| ≤ half the last printed digit.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Acsl4 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(158, 1.14501864, 0.12649923)` | 147–157 | 11 of 11 |
| F1B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Acsl4 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(169, 1.798606, 0.0399423)` | 158–168 | 11 of 11 |
| F2B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Bak (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(352, 1.12916496, 2.037160976)` | 341–351 | 11 of 11 |
| F2B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Bak (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(256, 1.741819655, 0.722514735)` | 245–255 | 11 of 11 |
| F3B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Bax (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 0.35913522, 2.27775182)` | 6–16 | 11 of 11 |
| F4B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Casp3 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 1.39390567, 0.49398339)` | 17–27 | 11 of 11 |
| F4B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Casp3 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(56, 0.7731472, 1.34468283)` | 46–55 | 10 of 10 |
| F5B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Casp7 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 0.94664921, 0.66054804)` | 6–16 | 11 of 11 |
| F5B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Casp7 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 1.11410463, 0.40416822)` | 17–27 | 11 of 11 |
| F6B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Gpx4 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 1.3734257, 0.85415693)` | 6–16 | 11 of 11 |
| F6B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Gpx4 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 1.82503132, 0.55011786)` | 17–27 | 11 of 11 |
| F7B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Gsdmd (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(117, 10.68506773, 1.94613708)` | 106–116 | 11 of 11 |
| F7B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Gsdmd (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(128, 7.4895846, 0.6363438)` | 117–127 | 11 of 11 |
| F8B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Hmox1 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(199, 3.6910323, 0.3664864)` | 188–198 | 11 of 11 |
| F8B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Hmox1 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(210, 1.7154861, 0.88208216)` | 200–209 | 10 of 10 |
| F9B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Il18 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 4.4237813, 0.4441617)` | 6–16 | 11 of 11 |
| F9B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Il18 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 5.099136, 0.954286)` | 17–27 | 11 of 11 |
| F10B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Il1b (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 43.339718, 1.924699)` | 6–16 | 11 of 11 |
| F10B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Il1b (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 42.843637, 1.178824)` | 17–27 | 11 of 11 |
| F11B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Mlkl (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 0.90286784, 0.21638643)` | 6–16 | 11 of 11 |
| F11B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Mlkl (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 1.16205233, 0.20208413)` | 17–27 | 11 of 11 |
| F12B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Nlrp3 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(52, 4.3817651, 1.1661141)` | 41–51 | 11 of 11 |
| F12B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Nlrp3 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(63, 4.15661843, 2.24398149)` | 52–62 | 11 of 11 |
| F13B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Ripk3 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(17, 0.94205543, 0.51249418)` | 6–16 | 11 of 11 |
| F13B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Ripk3 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(28, 1.33768055, 0.48275651)` | 17–27 | 11 of 11 |
| F14B1 | 41467_2022_31772_MOESM17_ESM.xlsx [Slc7a11 (x-fold)], column 'Erlo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(89, 2.72115, 2.547399)` | 78–88 | 11 of 11 |
| F14B2 | 41467_2022_31772_MOESM17_ESM.xlsx [Slc7a11 (x-fold)], column 'Crizo' | — (R's generator) | R: `set.seed(123)`, then `rnorm(133, 1.61318989, 1.50048805)` | 122–132 | 11 of 11 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Nature-Communications-2022-PMC9276703-10.1038--s41467-022-31772-9-kidney-qpcr-source-data.csv` | all 742 published cells of Supplementary Dataset 14 |
| `transcribe.py` | builds that CSV from the workbook in `sources/` (needs openpyxl) |
| `recipe.csv` | offset, mean, SD or SEM, decimals per reproduced column |
| `replay.py` | NumPy replay; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | supporting observations |
| `compare.csv` | published, generated, diff for the 484 cells |
| `screen/` | input and saved `rngdetect screen` output for the 12-value erastin columns |
| `requirements.txt`, `.gitignore` | `numpy`; `sources/` is not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "Work in the Susztak lab is supported by the NIH DK076077, DK087635 and DK105821. M.S.B. is supported by a German Research Foundation (Deutsche Forschungsgemeinschaft, DFG) grant (BA 6205/2-1). We thank the University of Pennsylvania Diabetes Research Center (DRC) for the use of the next generation sequencing Core (P30-DK19525)."
