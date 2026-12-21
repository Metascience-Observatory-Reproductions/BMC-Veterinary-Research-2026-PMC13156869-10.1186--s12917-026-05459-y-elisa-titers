"""Find the runs of Antibody_Titer values that equal consecutive values of the seed-42 pool.

The pool is round(230 + 1170 * u) for the first 1,200 draws u of NumPy's legacy
RandomState(42).random_sample(). Walking down the file, each row starts the longest run of
consecutive rows whose titers equal consecutive pool values; runs of 3 or more rows are kept
and written to blocks.csv (file rows and pool positions). Runs of exactly 2 rows are printed
but not kept: about one such run is expected by chance among the file's negative rows
(see checks.py).
"""

import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POOL_SIZE = 1200
MIN_RUN = 3

rows = list(csv.DictReader(open(HERE / 'elisa_dataset.csv', encoding='utf-8')))
titer = [int(r['Antibody_Titer']) for r in rows]
pool = np.round(230 + 1170 * np.random.RandomState(42).random_sample(POOL_SIZE)).astype(int)

where = {}
for k, v in enumerate(pool):
    where.setdefault(int(v), []).append(k)

blocks, pairs = [], []
i = 0
while i < len(rows):
    best_len, best_k = 0, None
    for k in where.get(titer[i], []):
        n = 0
        while i + n < len(rows) and k + n < POOL_SIZE and pool[k + n] == titer[i + n]:
            n += 1
        if n > best_len:
            best_len, best_k = n, k
    if best_len >= MIN_RUN:
        blocks.append((i, best_len, best_k))
        i += best_len
    else:
        if best_len == 2:
            pairs.append((i, best_k))
        i += 1

with open(HERE / 'blocks.csv', 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['block', 'first_file_row', 'last_file_row', 'n_rows', 'first_pool_position',
                'last_pool_position', 'first_flock', 'first_age', 'last_flock', 'last_age'])
    for b, (i, n, k) in enumerate(blocks, 1):
        w.writerow([b, rows[i]['file_row'], rows[i + n - 1]['file_row'], n, k, k + n - 1,
                    rows[i]['Flock_ID'], rows[i]['Age'], rows[i + n - 1]['Flock_ID'],
                    rows[i + n - 1]['Age']])
print(f'{len(blocks)} runs of {MIN_RUN} or more rows, {sum(n for _, n, _ in blocks)} rows -> blocks.csv')
for i, k in pairs:
    print(f'  run of 2 rows not kept: file rows {rows[i]["file_row"]}-{rows[i + 1]["file_row"]} '
          f'= pool positions {k}-{k + 1}')
