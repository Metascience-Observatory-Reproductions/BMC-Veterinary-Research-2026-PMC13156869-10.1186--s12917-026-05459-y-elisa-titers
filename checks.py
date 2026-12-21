"""Consistency checks on Additional file 4 that need no generator, plus the pool bookkeeping.

Reads elisa_dataset.csv (the transcribed file), blocks.csv (find_blocks.py) and
figure_comparison.csv (make_overlays.py). Prints numbered observations.
"""

import csv
import math
from collections import Counter, defaultdict
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / 'elisa_dataset.csv', encoding='utf-8')))
blocks = list(csv.DictReader(open(HERE / 'blocks.csv', encoding='utf-8')))
by_row = {int(r['file_row']): r for r in rows}
T = np.array([int(r['Antibody_Titer']) for r in rows])
SP = np.array([float(r['S/P ratio']) for r in rows])
ABS = np.array([float(r['Abs']) for r in rows])
AGE = np.array([int(r['Age']) for r in rows])
POS = np.array([r['Status'] == 'Positive' for r in rows])
N = len(rows)


def r3(x):
    return float(Decimal(repr(float(x))).quantize(Decimal('0.001'), ROUND_HALF_UP))


k = 0


def obs(text):
    global k
    k += 1
    print(f'{k}. {text}')


# --- the file's own arithmetic --------------------------------------------------------------
sp_from_t = np.array([r3(10 ** ((math.log10(t) - 3.36) / 1.09)) for t in T])
t_from_sp = np.array([round(10 ** (1.09 * math.log10(s) + 3.36)) for s in SP])
abs_from_sp = np.array([r3(0.038 + 0.683 * s) for s in SP])
obs(f'S/P ratio = the kit formula Log10(Titer) = 1.09 Log10(S/P) + 3.36 solved for S/P from the '
    f'printed integer titer, rounded to 3 decimals: {int((sp_from_t == SP).sum())} of {N} rows. '
    f'The other direction, the titer computed from the printed S/P ratio, equals the printed titer '
    f'in {int((t_from_sp == T).sum())} of {N} rows.')
obs(f'Abs = 0.038 + 0.683 x S/P ratio (3 decimals, halves up): {int((abs_from_sp == ABS).sum())} of {N} '
    f'rows, one straight line for all {N} samples (NC OD 0.038, PC OD 0.721 if S/P = (OD - NC)/(PC - NC)). '
    f'Methods: "Each ELISA plate included duplicate wells of the manufacturer-provided control sera".')
neg_max, pos_min = ABS[~POS].max(), ABS[POS].min()
obs(f'Status = "Positive" exactly when Abs > 0.555 (the paper\'s KDE cutoff): '
    f'{int(((ABS > 0.555) == POS).sum())} of {N} rows; largest negative Abs {neg_max}, smallest positive {pos_min}.')

# --- the paper's statistics -------------------------------------------------------------------
obs(f'Seropositive: {int(POS.sum())} of {N} = {100 * POS.mean():.1f}% (Results: "78.2% of serum samples tested positive").')
s2 = {}
with open(HERE / 'table_s2_seroprevalence.csv', encoding='utf-8') as f:
    for r in csv.DictReader(f):
        s2[r['Governorate']] = float(r['Seroprevalence'])
prev = defaultdict(list)
for r in rows:
    prev[r['Governorate']].append(r['Status'] == 'Positive')
same = sum(round(100 * np.mean(v), 1) == s2[g] for g, v in prev.items())
lo = min(prev, key=lambda g: np.mean(prev[g]))
hi = max(prev, key=lambda g: np.mean(prev[g]))
obs(f'Governorate seroprevalence recomputed from the file equals Additional file 2 for {same} of {len(s2)} '
    f'governorates; range {100 * np.mean(prev[lo]):.1f}% ({lo}) to {100 * np.mean(prev[hi]):.1f}% ({hi}) '
    f'(Results: "ranged from 64.4% in Luxor to 89% in Giza").')
for age, text in ((16, '2,363 ± 1,128 (CV = 47.7%)'), (35, '4,426 ± 2,057 (CV = 46.4%)')):
    t = T[AGE == age]
    obs(f'{age} weeks: n = {len(t)}, mean {t.mean():.1f} ± SD {t.std(ddof=1):.1f}, CV {100 * t.std(ddof=1) / t.mean():.2f}% '
        f'(Results: "{text}"; the printed CV is this value cut, not rounded, to one decimal).')
w = stats.ranksums(T[AGE == 16], T[AGE == 35])
p_txt = 'below 1e-300' if w.pvalue < 1e-300 else f'{w.pvalue:.1e}'
obs(f'Wilcoxon rank-sum test, 16 vs 35 weeks: z = {w.statistic:.1f}, p {p_txt} (Results: "p < 0.001").')

# --- the reproduced rows -------------------------------------------------------------------------
claimed = set()
pos_of = {}
for b in blocks:
    for j in range(int(b['n_rows'])):
        claimed.add(int(b['first_file_row']) + j)
        pos_of[int(b['first_file_row']) + j] = int(b['first_pool_position']) + j
neg_rows = [int(r['file_row']) for r in rows if r['Status'] == 'Negative']
rest = [by_row[i] for i in neg_rows if i not in claimed]
below = sum(int(r['Antibody_Titer']) < 230 for r in rest)
above = sum(int(r['Antibody_Titer']) > 1400 for r in rest)
obs(f'Reproduced rows: {len(claimed)} in {len(blocks)} runs, all with Status "Negative" '
    f'({sum(by_row[i]["Status"] == "Negative" for i in claimed)} of {len(claimed)}). The file has {len(neg_rows)} '
    f'negative rows; {len(rest)} are not reproduced: {below} below 230, {above} above 1,400 '
    f'(outside the pool\'s range) and {len(rest) - below - above} inside it.')
groups = Counter((by_row[i]['Flock_ID'], by_row[i]['Age']) for i in claimed)
n_groups = len({(r['Flock_ID'], r['Age']) for r in rows})
top = groups.most_common(3)
obs(f'The reproduced rows fall in {len(groups)} of the {n_groups} flock-and-age groups of 50 samples; most in '
    + ', '.join(f'{f} at {a} weeks ({n} rows)' for (f, a), n in top) + '.')
use = Counter(pos_of.values())
twice = sorted(p for p, n in use.items() if n == 2)
never = [p for p in range(1200) if p not in use]
obs(f'Pool positions: {sum(1 for n in use.values() if n == 1)} used once, {len(twice)} used twice '
    f'({twice[0]}-{twice[-1]}), {len(never)} not found in the file. A position used twice gives the same titer '
    f'(and S/P and Abs) in two rows of different governorates.')
dup = defaultdict(list)
for i, p in pos_of.items():
    dup[p].append(i)
pairs = defaultdict(int)
for p, ii in dup.items():
    if len(ii) == 2:
        a, b = sorted(ii)
        pairs[(by_row[a]['Governorate'], by_row[b]['Governorate'])] += 1
obs('Identical rows from reused pool positions: ' + '; '.join(
    f'{n} row{"s" if n > 1 else ""} of {a} repeated in {b}' for (a, b), n in sorted(pairs.items())) + '.')
order = sorted(blocks, key=lambda b: int(b['first_file_row']))
gaps = []
for a, b in zip(order, order[1:]):
    r_gap = int(b['first_file_row']) - int(a['last_file_row'])
    p_gap = int(b['first_pool_position']) - int(a['last_pool_position'])
    if r_gap == p_gap and 1 < r_gap <= 4:
        for j in range(1, r_gap):
            i = int(a['last_file_row']) + j
            gaps.append(f'row {i} ({by_row[i]["Flock_ID"]}, {by_row[i]["Antibody_Titer"]} where position '
                        f'{int(a["last_pool_position"]) + j} gives '
                        f'{round(230 + 1170 * np.random.RandomState(42).random_sample(1200)[int(a["last_pool_position"]) + j])})')
obs(f'{len(gaps)} rows sit inside a continuing run but hold another value than the pool: ' + '; '.join(gaps) + '.')
n_neg = len(neg_rows)
vals = 1171
obs(f'Chance check: a run of 3 consecutive negative-row titers matching 3 consecutive pool values by chance is '
    f'expected about {n_neg * 1200 / vals ** 3:.4f} times among the {n_neg} negative rows (1,171 possible '
    f'values, 1,200 positions); a run of 2 about {n_neg * 1200 / vals ** 2:.1f} times. find_blocks.py keeps runs '
    f'of 3 or more and lists the six 2-row runs without claiming them.')

# --- positive titers ----------------------------------------------------------------------------------
rng = defaultdict(list)
for r in rows:
    if r['Status'] == 'Positive':
        rng[(r['Governorate'], int(r['Age']))].append(int(r['Antibody_Titer']))
lines = [f'{g} {a}w {min(v)}-{max(v)}' for (g, a), v in sorted(rng.items(), key=lambda x: (x[0][1], x[0][0]))]
obs('Positive titers (not reproduced), min-max by governorate and age: ' + '; '.join(lines) + '.')

# --- figures ---------------------------------------------------------------------------------------------
fc = list(csv.DictReader(open(HERE / 'figure_comparison.csv', encoding='utf-8')))
ok = [r for r in fc if r['agree'] == 'yes']
obs(f'Figs. 1, 2 and 4 (bar = mean, error bar = SD): {len(ok)} of {len(fc)} bars have top and caps within half a '
    f'point of the file\'s mean and mean ± SD (largest difference among them '
    f'{max(float(r["max_abs_diff_mean_sd"]) for r in ok):.1f} titer units).')
for r in fc:
    if r['agree'] == 'no':
        sd_pub = (float(r['upper_cap_published']) - float(r['lower_cap_published'])) / 2
        sd_file = float(r['mean_plus_sd_file']) - float(r['mean_file'])
        extra = (float(r['bar_mean_published']) - float(r['mean_file'])) * int(r['n_file_rows'])
        obs(f'Fig. {r["figure_panel"]} {r["group"]}: bar {r["bar_mean_published"]} vs file mean {r["mean_file"]}; '
            f'half the error bar {sd_pub:.0f} vs file SD {sd_file:.1f}; caps {r["lower_cap_published"]}-'
            f'{r["upper_cap_published"]} vs {r["mean_minus_sd_file"]}-{r["mean_plus_sd_file"]}. '
            f'(bar - file mean) x {r["n_file_rows"]} rows = {extra:,.0f}.')
offs = defaultdict(list)
for r in fc:
    offs[r['figure_panel'][0]].append(float(r['geo_dash_minus_file_pt']))
obs('Blue geometric-mean dashes: centre below the recomputed geometric mean by '
    + '; '.join(f'Fig. {f}: {min(v):.2f}-{max(v):.2f} pt' for f, v in sorted(offs.items()))
    + ' (the same offset for every bar of Figs. 2 and 4 except Fig. 2B Delta).')
