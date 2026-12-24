# Reproducing data in "Serologic and molecular evidence of avian metapneumovirus subtypes A and B in unvaccinated broiler breeder flocks in Egypt (2024–2025)" with a random number generator

**Summary**

- 1,222 rows of the paper's raw ELISA file (Additional file 4, 6,000 serum samples) have an `Antibody_Titer` equal to `round(230 + 1170 * u)`, where `u` are the first 1,200 draws of NumPy's legacy `RandomState(42)`. The rows lie in 81 runs spread over all 12 governorates. In each run, consecutive rows take consecutive draws.
- The same rows' `S/P ratio` and `Abs` follow from the titer. S/P is the kit formula solved for S/P, and Abs is a straight line in S/P. With them, 3,666 of 3,666 cells reproduce exactly.
- The paper presents the file as its "Raw ELISA dataset containing individual sample-level results" (Additional file 4 caption). It says nothing about simulated values.
- All 1,222 rows are seronegative samples. 95 draws appear twice, so 95 rows repeat in a second governorate: rows 244–256 (Beheira) equal rows 5832–5844 (Luxor) in titer, S/P and Abs.
- The paper's statistics come from this file: 78.2% seropositive, the 12 governorate seroprevalences, 2,363 ± 1,128 and 4,426 ± 2,057. So do 30 of the 32 bars of Figs. 1, 2 and 4. The other two bars (Fig. 1 Production, Fig. 2B Delta) differ from the file.

## Paper

Omar S. Saeed, Mirna Akram Labib, Mahmoud Gamal, Basem M. Ahmed, Ayman H. El-Deeb, Haitham M. Amer. "Serologic and molecular evidence of avian metapneumovirus subtypes A and B in unvaccinated broiler breeder flocks in Egypt (2024–2025)". *BMC Veterinary Research* 22, 273 (2026). DOI: [10.1186/s12917-026-05459-y](https://doi.org/10.1186/s12917-026-05459-y). Europe PMC: [PMC13156869](https://europepmc.org/article/PMC/PMC13156869).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at <https://doi.org/10.1186/s12917-026-05459-y>. Under "Supplementary Information", download **Additional file 4**, `12917_2026_5459_MOESM4_ESM.txt`. It is a tab-separated text file with a header line and 6,000 data lines. The same file is in the PMC Open Access set: <https://pmc-oa-opendata.s3.amazonaws.com/PMC13156869.1/12917_2026_5459_MOESM4_ESM.txt>. The reproduced values are in the columns `Abs`, `S/P ratio` and `Antibody_Titer`, on the 1,222 lines listed in `blocks.csv`. The first run is file lines 244–287, samples S243–S286 of Beheira (header = line 1). `elisa_dataset.csv` in this repository is a transcription of the whole file. Its added first column `file_row` is the line number in the original file.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/BMC-Veterinary-Research-2026-PMC13156869-10.1186--s12917-026-05459-y-elisa-titers.git
   cd BMC-Veterinary-Research-2026-PMC13156869-10.1186--s12917-026-05459-y-elisa-titers
   ```
3. **Install.** You need Python 3. Then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState`, whose stream has not changed between NumPy versions. `replay.R` needs R (base R only).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Additional file 4: 81 runs of rows, 1222 rows, pool positions from NumPy RandomState(42), first 1200 draws
     Antibody_Titer  1222 of 1222 reproduced
     S/P ratio       1222 of 1222 reproduced
     Abs             1222 of 1222 reproduced
   3666 of 3666 cells reproduced (titer, S/P ratio and Abs of 1222 rows).
   ```
   Success means the last line reads `3666 of 3666 ...` and the exit status is 0. The script writes `compare.csv` with published, generated and diff for every cell.
5. **Check it by hand, without this repository's code.** In a plain Python session:
   ```python
   import numpy as np
   u = np.random.RandomState(42).random_sample(5)
   print(np.round(230 + 1170 * u))
   ```
   It prints `[ 668. 1342. 1086.  930.  413.]`. These are the `Antibody_Titer` values on lines 244–248 of Additional file 4 (Beheira, flock Beh_5, samples S243–S247): 668, 1342, 1086, 930, 413. The same five numbers are on lines 5832–5836 (Luxor, flock Lux_2, samples S331–S335).
6. **The other language.** `Rscript replay.R` prints as its last line `3666 of 3666 cells reproduced in R (titer, S/P ratio and Abs of 1222 rows).`

## Dataset

Additional file 4 has 6,000 rows: 12 governorates × 5 flocks × 2 ages (16 and 35 weeks) × 50 birds. Its columns are `Governorate`, `Flock_ID`, `Sample_ID`, `Age`, `Abs`, `S/P ratio`, `Antibody_Titer` and `Status`.

- Caption (Supplementary Information): "Raw ELISA dataset containing individual sample-level results. The file contains the following variables: Governorate, Flock ID, Sample ID, Age, Abs (optical density), S/P ratio, Antibody Titer, and Status."
- Results: "The complete dataset of individual raw ELISA absorbance (OD) values and corresponding S/P ratios is provided in Additional file 4."
- Methods: "Within each flock, 50 serum samples were collected at 16 weeks (rearing phase) and 35 weeks (production phase)". The S/P ratio "was calculated as follows: (Sample OD – NC OD)/(PC OD – NC OD)", and "Antibody titers were calculated as Log10(Titer) = 1.09 Log10(S/P) + 3.360."
- Data availability: "The datasets generated and/or analyzed during the current study are included within the manuscript."

The only mention of randomness in the article is the choice of birds ("randomly selected birds", Methods). The words "simulated", "synthetic", "seed" and "hypothetical" do not occur in the article XML.

## Finding

```python
import csv
import math
from decimal import Decimal, ROUND_HALF_UP

import numpy as np

# 1. One pool of 1,200 titers, uniform on [230, 1400), from NumPy's legacy generator, seed 42.
rs = np.random.RandomState(42)
pool = 230 + 1170 * rs.random_sample(1200)

# 2. Where each run of pool values sits in Additional file 4:
#    (first file row, number of rows, first pool position). File row 1 is the header.
BLOCKS = {
    'Beheira': [(8, 5, 100), (24, 5, 200), (76, 9, 58), (97, 14, 44), (167, 12, 67), (244, 44, 0)],
    'Gharbia': [(521, 14, 279), (546, 13, 179), (595, 9, 79), (609, 12, 88), (693, 7, 293),
                (923, 21, 379)],
    'Kafr El-Sheikh': [(1009, 22, 477), (1065, 18, 579), (1127, 21, 778), (1196, 12, 879),
                       (1399, 16, 683)],
    'Qalyubia': [(1520, 22, 446), (1575, 19, 546), (1627, 10, 565), (1667, 7, 468)],
    'Sharqia': [(2008, 10, 823), (2050, 7, 664), (2091, 41, 623), (2174, 35, 735), (2414, 12, 723),
                (2426, 23, 833), (2453, 12, 860)],
    'Menoufia': [(2503, 17, 416), (2527, 7, 433), (2563, 21, 316), (2599, 18, 516), (2650, 13, 224),
                 (2675, 6, 540), (2681, 6, 440), (2691, 6, 534), (2799, 14, 237), (2853, 22, 337)],
    'Fayoum': [(3008, 23, 105), (3076, 51, 128), (3209, 20, 359), (3263, 19, 205), (3456, 11, 251),
               (3490, 12, 263)],
    'Beni-Suef': [(3507, 6, 700), (3520, 17, 600), (3543, 3, 720), (3615, 6, 617), (3747, 14, 706),
                  (3795, 5, 818), (3984, 18, 800)],
    'Giza': [(4002, 14, 500), (4112, 13, 403), (4140, 13, 303), (4177, 3, 300), (4210, 3, 400)],
    'Minya': [(4516, 23, 900), (4615, 15, 938), (4746, 28, 972), (4867, 15, 923), (4935, 18, 953)],
    'Asyut': [(5014, 20, 80), (5043, 10, 1000), (5054, 4, 1011), (5083, 14, 1030), (5105, 13, 1071),
              (5142, 16, 1084), (5193, 15, 1015), (5291, 16, 1055), (5344, 9, 1044)],
    'Luxor': [(5502, 7, 1100), (5520, 10, 1107), (5555, 15, 1117), (5615, 15, 1133), (5683, 11, 1189),
              (5729, 40, 1149), (5832, 13, 0), (5864, 12, 17), (5929, 8, 29), (5938, 9, 38),
              (5969, 33, 47)],
}

# 3. Each row: the titer (rounded to an integer), then the S/P ratio from the kit formula
#    Log10(Titer) = 1.09 Log10(S/P) + 3.36 solved for S/P, then the absorbance
#    Abs = 0.038 + 0.683 * S/P. Both are rounded to 3 decimals, halves rounded up.
def round3(x):
    return float(Decimal(repr(float(x))).quantize(Decimal('0.001'), ROUND_HALF_UP))


out = []
for governorate, blocks in BLOCKS.items():
    for first_row, n_rows, first_position in blocks:
        for j in range(n_rows):
            titer = int(round(pool[first_position + j]))
            sp = round3(10 ** ((math.log10(titer) - 3.36) / 1.09))
            absorbance = round3(0.038 + 0.683 * sp)
            out.append([first_row + j, governorate, absorbance, sp, titer, 'Negative'])

with open('generated_negative_rows.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['file_row', 'Governorate', 'Abs', 'S/P ratio', 'Antibody_Titer', 'Status'])
    w.writerows(sorted(out))
print(len(out), 'rows written to generated_negative_rows.csv')
```

(The same program is `generate.py`.)

- **Distribution.** Titers are uniform on [230, 1400), rounded to integers. Every reproduced row has `Status` "Negative".
- **Stream positions.** All 1,222 rows use positions 0–1199 of one seed-42 stream. Within each run, consecutive rows take consecutive draws. The runs do not follow file order: the first run in the file (line 8) starts at position 100, and positions 0–43 are on lines 244–287. 95 of positions 0–99 are used twice: by Beheira and Gharbia, and again by Luxor and Asyut (checks 11–12).
- **Derived columns.** `S/P ratio` is computed from the **rounded** titer and `Abs` from the **rounded** S/P. This holds for every one of the 6,000 rows of the file, not only the reproduced ones (checks 1–2). Going the other way, from the printed S/P ratio to the printed titer, works for only 2,417 of 6,000 rows.
- The paper does not say that any values were simulated.

To run and check it, see "How to reproduce".

## Published vs generated values

The first and last rows of three runs, from `compare.csv`. Generated values are rounded as printed.

<table>
<tr><th rowspan="2">file row</th><th rowspan="2">Flock_ID</th><th rowspan="2">Sample_ID</th><th rowspan="2">Age</th><th rowspan="2">pool position</th><th colspan="2">Antibody_Titer</th><th colspan="2">S/P ratio</th><th colspan="2">Abs</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>244</td><td>Beh_5</td><td>S243</td><td>16</td><td>0</td><td>668</td><td>668</td><td>0.323</td><td>0.323</td><td>0.259</td><td>0.259</td></tr>
<tr><td>245</td><td>Beh_5</td><td>S244</td><td>16</td><td>1</td><td>1342</td><td>1342</td><td>0.612</td><td>0.612</td><td>0.456</td><td>0.456</td></tr>
<tr><td>246</td><td>Beh_5</td><td>S245</td><td>16</td><td>2</td><td>1086</td><td>1086</td><td>0.504</td><td>0.504</td><td>0.382</td><td>0.382</td></tr>
<tr><td colspan="11">39 more rows of this run in compare.csv</td></tr>
<tr><td>286</td><td>Beh_1</td><td>S285</td><td>35</td><td>42</td><td>270</td><td>270</td><td>0.141</td><td>0.141</td><td>0.134</td><td>0.134</td></tr>
<tr><td>287</td><td>Beh_1</td><td>S286</td><td>35</td><td>43</td><td>1294</td><td>1294</td><td>0.592</td><td>0.592</td><td>0.442</td><td>0.442</td></tr>
<tr><td>3076</td><td>Fay_2</td><td>S75</td><td>16</td><td>128</td><td>238</td><td>238</td><td>0.125</td><td>0.125</td><td>0.123</td><td>0.123</td></tr>
<tr><td>3077</td><td>Fay_2</td><td>S76</td><td>16</td><td>129</td><td>828</td><td>828</td><td>0.393</td><td>0.393</td><td>0.306</td><td>0.306</td></tr>
<tr><td>3078</td><td>Fay_2</td><td>S77</td><td>16</td><td>130</td><td>718</td><td>718</td><td>0.345</td><td>0.345</td><td>0.274</td><td>0.274</td></tr>
<tr><td colspan="11">46 more rows of this run in compare.csv</td></tr>
<tr><td>3125</td><td>Fay_3</td><td>S124</td><td>16</td><td>177</td><td>682</td><td>682</td><td>0.329</td><td>0.329</td><td>0.263</td><td>0.263</td></tr>
<tr><td>3126</td><td>Fay_3</td><td>S125</td><td>16</td><td>178</td><td>1326</td><td>1326</td><td>0.606</td><td>0.606</td><td>0.452</td><td>0.452</td></tr>
<tr><td>5832</td><td>Lux_2</td><td>S331</td><td>35</td><td>0</td><td>668</td><td>668</td><td>0.323</td><td>0.323</td><td>0.259</td><td>0.259</td></tr>
<tr><td>5833</td><td>Lux_2</td><td>S332</td><td>35</td><td>1</td><td>1342</td><td>1342</td><td>0.612</td><td>0.612</td><td>0.456</td><td>0.456</td></tr>
<tr><td>5834</td><td>Lux_2</td><td>S333</td><td>35</td><td>2</td><td>1086</td><td>1086</td><td>0.504</td><td>0.504</td><td>0.382</td><td>0.382</td></tr>
<tr><td colspan="11">8 more rows of this run in compare.csv</td></tr>
<tr><td>5843</td><td>Lux_2</td><td>S342</td><td>35</td><td>11</td><td>1365</td><td>1365</td><td>0.622</td><td>0.622</td><td>0.463</td><td>0.463</td></tr>
<tr><td>5844</td><td>Lux_2</td><td>S343</td><td>35</td><td>12</td><td>1204</td><td>1204</td><td>0.554</td><td>0.554</td><td>0.416</td><td>0.416</td></tr>
</table>

Runs by governorate (from `blocks.csv`):

| governorate | runs | rows | pool positions used (merged) |
|---|---|---|---|
| Beheira | 6 | 89 | 0-78, 100-104, 200-204 |
| Gharbia | 6 | 76 | 79-99, 179-191, 279-299, 379-399 |
| Kafr El-Sheikh | 5 | 89 | 477-498, 579-596, 683-698, 778-798, 879-890 |
| Qalyubia | 4 | 58 | 446-474, 546-574 |
| Sharqia | 7 | 140 | 623-670, 723-769, 823-855, 860-871 |
| Menoufia | 10 | 130 | 224-250, 316-358, 416-445, 516-545 |
| Fayoum | 6 | 136 | 105-178, 205-223, 251-261, 263-274, 359-378 |
| Beni-Suef | 7 | 69 | 600-622, 700-722, 800-822 |
| Giza | 5 | 46 | 300-315, 400-415, 500-513 |
| Minya | 5 | 99 | 900-970, 972-999 |
| Asyut | 9 | 117 | 80-99, 1000-1009, 1011-1052, 1055-1099 |
| Luxor | 11 | 173 | 0-12, 17-36, 38-79, 1100-1131, 1133-1147, 1149-1199 |
| **total** | **81** | **1222** | 0-1199 (1,127 positions; 95 used twice) |

## Figures 1, 2 and 4 compared with Additional file 4

Figs. 1, 2 and 4 plot the titers as bars: "Bars represent the arithmetic mean ± standard deviation, and blue dashes indicate the geometric mean". `make_overlays.py` reads every bar, error-bar cap and dash from the vector drawing in the article PDF. It calibrates each panel's y axis on that panel's own ticks (residual at most 0.15 titer units). It then compares each bar with the mean and SD of the file's titers for the same group (regions as in Additional file 1). Tolerance: half a PDF point.

| panel | bars | file rows | bars whose top and caps agree | tolerance (titer units) |
|---|---|---|---|---|
| Fig. 1 (16 vs 35 weeks) | 2 | 6,000 (1,222 reproduced) | 1 | ±20 |
| Fig. 2A (regions, 16 weeks) | 3 | 3,000 (820 reproduced) | 3 | ±36 |
| Fig. 2B (regions, 35 weeks) | 3 | 3,000 (402 reproduced) | 2 | ±36 |
| Fig. 4A (governorates, 16 weeks) | 12 | 3,000 (820 reproduced) | 12 | ±43 |
| Fig. 4B (governorates, 35 weeks) | 12 | 3,000 (402 reproduced) | 12 | ±43 |

- **All other bars (30 of 32).** The bar tops and caps equal the file's mean and mean ± SD to within 0.2 titer units. These groups include the reproduced rows (`figure_comparison.csv` gives the count per bar).
- **Fig. 1, Production (35 weeks).** The bar is at 4,445 and the caps at 2,238 and 6,651 (half-width 2,206). The file gives a mean of 4,425.8 and an SD of 2,056.8. The Results text, "4,426 ± 2,057", agrees with the file, not with the bar.
- **Fig. 2B, Delta (35 weeks).** The bar is at 5,430 and the caps at 2,980 and 7,880 (half-width 2,450). The file gives 5,392.0 ± 2,189.7. In Fig. 4B, the six Delta governorates at 35 weeks all agree with the file. For both differing bars, (bar − file mean) × rows is about the same: 57,600 and 57,000 (checks 17–18).
- **Geometric-mean dashes.** In Fig. 4, each blue dash sits 0.83 pt below the recomputed geometric mean. In Fig. 2 the offset is 0.83 pt except Delta at 35 weeks (0.68 pt), and in Fig. 1 it is 1.08–1.18 pt. Within a figure the offset is the same for every bar, so the dashes follow the file's geometric means up to a fixed drawing offset.

## Figure overlays

On the right-hand image, red open circles with caps are the mean ± SD recomputed from Additional file 4. Orange dotted dashes are the recomputed geometric means.

![Fig. 1: published, and with the Additional file 4 values drawn on top](overlays/figure_1_overlay.png)

Fig. 1 of Saeed et al. 2026 (CC BY 4.0), with the Additional file 4 values drawn on top.

![Fig. 2: published, and with the Additional file 4 values drawn on top](overlays/figure_2_overlay.png)

Fig. 2 of Saeed et al. 2026 (CC BY 4.0), with the Additional file 4 values drawn on top.

![Fig. 4: published, and with the Additional file 4 values drawn on top](overlays/figure_4_overlay.png)

Fig. 4 of Saeed et al. 2026 (CC BY 4.0), with the Additional file 4 values drawn on top.

## Supporting observations

`python checks.py` prints 19 numbered observations. The main ones:

1. The S/P ratio equals the kit formula solved from the printed titer in 6,000 of 6,000 rows. The titer computed from the printed S/P ratio equals the printed titer in 2,417 of 6,000 rows.
2. Abs = 0.038 + 0.683 × S/P ratio in 6,000 of 6,000 rows. That is one straight line for all samples, which corresponds to a single NC OD of 0.038 and PC OD of 0.721. Methods: "Each ELISA plate included duplicate wells of the manufacturer-provided control sera".
3. `Status` is "Positive" exactly when Abs > 0.555 (6,000 of 6,000). The largest negative Abs is 0.487 and the smallest positive Abs is 0.56.
4. Seropositivity is 4,693 of 6,000 = 78.2%. The governorate seroprevalences equal Additional file 2 for 12 of 12 governorates, from 64.4% (Luxor) to 89.0% (Giza).
5. 16 weeks: 2,362.8 ± 1,128.4 (CV 47.76%). 35 weeks: 4,425.8 ± 2,056.7 (CV 46.47%). The paper prints "2,363 ± 1,128 (CV = 47.7%)" and "4,426 ± 2,057 (CV = 46.4%)", so its CVs are these values cut, not rounded, to one decimal.
6. All 1,222 reproduced rows are "Negative". The file has 1,307 negative rows. The reproduced rows fall in 76 of the 120 flock-and-age groups. Beh_1 at 35 weeks has 36 of its 50 rows in one run, which leaves 14 positives.
7. Reused positions give 74 Beheira rows repeated in Luxor, 20 Gharbia rows repeated in Asyut and 1 Gharbia row repeated in Luxor, identical in all three numeric columns.
8. Two rows inside a continuing run hold a different value from the pool: line 5053 (189 where position 1010 gives 489) and line 5937 (177 where position 37 gives 344).
9. By chance, a run of 3 matching consecutive pool values is expected about 0.001 times among the 1,307 negative rows. A run of 2 is expected about 1.1 times. Only runs of 3 or more are claimed. `find_blocks.py` lists the six 2-row runs (for example, lines 5861–5862 = positions 14–15, next to the run at 17–28).

## Not explained

- **The other 85 negative rows.** 27 have titers below 230 and one has 1,452, outside the pool's range. The other 57 are inside the range, but no pool run of 3 or more matches them. Two of them are the replaced values in observation 8.
- **The 4,693 positive titers.** None reproduced. The positives lie in governorate-specific ranges, for example 2,000–2,999 for Asyut, Minya and Luxor at 16 weeks and 3,000–3,999 for Asyut and Luxor at 35 weeks (check 15). The CPU screen of the positive titers, of their log10, and of the S/P ratios found no generator stream (`screen/`).
- **Fig. 1 Production and Fig. 2B Delta.** Both bars are higher, with larger error bars, than the file gives for the same groups. Both imply about 57,000 more titer units in the 35-week Delta rows. The Fig. 4B Delta bars agree with the file. One possible explanation is that these two bars were drawn from a different version of the 35-week Delta data. This was not checked.
- **The order of pool positions.** Why the runs use the pool in the order they do, and why 95 of positions 0–99 are used twice, is not known.
- **Additional file 5** (RT-qPCR Ct values, 80 pools). The screen found no match (`screen/`).

## Open checks

- No earlier version (preprint, thesis or conference abstract) of this work was searched for or found.
- The positive titers might come from another generator call (for example integer draws) that the screen does not model.
- The supplementary Fig. S1 (histogram of Abs) was not compared with the file.

## Status

- Found with `rngdetect` version 0.6.1 (Europe PMC table screen, with the article's supplementary files, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- `random_sample()` in NumPy's legacy `RandomState` returns a 53-bit double built from two 32-bit Mersenne Twister words. `RandomState(42)` is MT19937 started with `init_genrand(42)`, the same stream as MATLAB's `rng(42)`.
- `replay.R` does not use `set.seed(42)`, which scrambles the seed differently. It loads the MT19937 state after `init_genrand(42)` (`mt19937_seed42_state.txt`) into `.Random.seed`. It then rebuilds NumPy's doubles from R's 32-bit `runif()` words.
- Abs is rounded half up: Abs = 0.038 + 0.683 × 0.5 = 0.3795 is printed 0.38 on lines 1207, 2661 and 5568. Python's `round()` would give 0.379. Half-up rounding reproduces all 6,000 Abs values.
- In most governorates the pool positions sit in blocks near multiples of 100 (Giza 300–315, 400–415, 500–513; Beni-Suef 600, 700, 800; Minya 900–999; Asyut 1000–1099; Luxor 1100–1199).

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'Antibody_Titer' | `np.random.seed(42)`, then `230 + 1170 * np.random.random_sample(44)` | `rng(42)`, then `230 + 1170 * rand(44, 1)` | 0–43 | 44 of 44 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `elisa_dataset.csv` | Additional file 4 transcribed (6,000 rows), with its line number `file_row` |
| `table_s2_seroprevalence.csv` | Additional file 2 (governorate seroprevalence) |
| `find_blocks.py` | finds the runs of rows that equal consecutive pool values; writes `blocks.csv` |
| `blocks.csv` | the 81 runs: file lines and pool positions |
| `generate.py` | the generating program shown under "Finding" |
| `replay.py` | regenerates the 1,222 rows and compares titer, S/P ratio and Abs; writes `compare.csv` |
| `replay.R`, `mt19937_seed42_state.txt` | the same replay in base R |
| `compare.csv` | published, generated and diff for every reproduced cell |
| `checks.py` | consistency checks and recomputed statistics |
| `make_overlays.py`, `figure_comparison.csv`, `overlays/` | Figs. 1, 2 and 4 compared with the file |
| `screen/` | input CSVs and `rngdetect screen` output for the columns the original screen did not report |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
python make_overlays.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "Open access funding provided by The Science, Technology & Innovation Funding Authority (STDF) in cooperation with The Egyptian Knowledge Bank (EKB). This research received no external funding from public, commercial, or non-profit funding agencies."
