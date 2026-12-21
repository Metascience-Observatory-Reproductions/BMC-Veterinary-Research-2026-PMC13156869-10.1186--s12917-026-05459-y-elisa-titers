"""Replay the seed-42 titers of Additional file 4 and compare every reproduced cell.

Additional file 4 of Saeed et al. 2026 (BMC Veterinary Research) is transcribed in
elisa_dataset.csv. blocks.csv (written by find_blocks.py) lists 81 runs of rows and the pool
positions they correspond to. For each row of those runs this script

  * draws the titer: 230 + 1170 * u, u from NumPy's legacy RandomState(42), printed rounded
    to an integer;
  * derives the S/P ratio from the rounded titer with the kit formula
    Log10(Titer) = 1.09 Log10(S/P) + 3.36, printed to 3 decimals;
  * derives the absorbance Abs = 0.038 + 0.683 * S/P from the rounded S/P, printed to
    3 decimals (halves rounded up).

It writes compare.csv (published, generated before rounding, diff = published - generated)
and exits non-zero unless every cell equals the published value at its printed precision.
"""

import csv
import math
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED, POOL_SIZE, LOW, WIDTH = 42, 1200, 230, 1170


def round_half_up(x, places):
    return float(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-places), ROUND_HALF_UP))


def diff(published, generated):
    d = published - generated
    return '0' if d == 0 else f'{d:.2e}'


pool = LOW + WIDTH * np.random.RandomState(SEED).random_sample(POOL_SIZE)

rows = {int(r['file_row']): r for r in csv.DictReader(open(HERE / 'elisa_dataset.csv', encoding='utf-8'))}
blocks = list(csv.DictReader(open(HERE / 'blocks.csv', encoding='utf-8')))

out = []
ok = {'Antibody_Titer': 0, 'S/P ratio': 0, 'Abs': 0}
n = 0
for b in blocks:
    first_row, n_rows, first_pos = int(b['first_file_row']), int(b['n_rows']), int(b['first_pool_position'])
    for j in range(n_rows):
        r = rows[first_row + j]
        pos = first_pos + j
        titer_gen = float(pool[pos])
        titer_printed = int(round(titer_gen))
        sp_gen = 10 ** ((math.log10(titer_printed) - 3.36) / 1.09)
        sp_printed = round_half_up(sp_gen, 3)
        abs_gen = 0.038 + 0.683 * sp_printed
        abs_printed = round_half_up(abs_gen, 3)

        t_pub, sp_pub, a_pub = int(r['Antibody_Titer']), float(r['S/P ratio']), float(r['Abs'])
        ok['Antibody_Titer'] += t_pub == titer_printed
        ok['S/P ratio'] += sp_pub == sp_printed
        ok['Abs'] += a_pub == abs_printed
        n += 1
        out.append({
            'file_row': r['file_row'], 'Governorate': r['Governorate'], 'Flock_ID': r['Flock_ID'],
            'Sample_ID': r['Sample_ID'], 'Age': r['Age'], 'Status': r['Status'],
            'block': b['block'], 'pool_position': pos,
            'Antibody_Titer_published': r['Antibody_Titer'], 'Antibody_Titer_generated': repr(titer_gen),
            'Antibody_Titer_diff': diff(t_pub, titer_gen),
            'S/P ratio_published': r['S/P ratio'], 'S/P ratio_generated': repr(sp_gen),
            'S/P ratio_diff': diff(sp_pub, sp_gen),
            'Abs_published': r['Abs'], 'Abs_generated': repr(abs_gen), 'Abs_diff': diff(a_pub, abs_gen),
        })

with open(HERE / 'compare.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f'Additional file 4: {len(blocks)} runs of rows, {n} rows, pool positions from '
      f'NumPy RandomState({SEED}), first {POOL_SIZE} draws')
for col in ('Antibody_Titer', 'S/P ratio', 'Abs'):
    print(f'  {col:15s} {ok[col]} of {n} reproduced')
total = sum(ok.values())
print(f'{total} of {3 * n} cells reproduced (titer, S/P ratio and Abs of {n} rows).')
sys.exit(0 if total == 3 * n else 1)
