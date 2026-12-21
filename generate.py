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
