# SPDX-License-Identifier: LicenseRef-MITNC-1.1
# Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE
"""Repeat the main statistical test from the table: do wider trails have weaker magnesium?

    python width_ratio.py

Uses the original radii (radius1), which are the ones the test was defined with, and then the later, better fit (radius2).
"""
import csv
import os

import numpy as np
from scipy.stats import spearmanr

rows = list(csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "meteors.csv"))))
rng = np.random.default_rng(0)
for column, label in (("radius1_arcsec", "original radii (the test)"), ("radius2_arcsec", "refitted tracks and radii (made after the test)")):
    print(label)
    for sample in ("first", "new"):
        s = [r for r in rows if r["width_sample"] == sample and r[column] and r["metal_air_ratio"]]
        x, y = np.array([[float(r[column]), float(r["metal_air_ratio"])] for r in s]).T
        rho = spearmanr(x, y)[0]
        shuffled = np.array([spearmanr(rng.permutation(x), y)[0] for _ in range(20000)])
        boot = [spearmanr(x[i], y[i])[0] for i in rng.integers(0, len(x), (4000, len(x)))]
        lo, hi = np.percentile(boot, [2.5, 97.5])
        narrow, wide = np.median(y[x < 8]), np.median(y[x > 14])
        print(f"  {sample:5s} set: {len(x)} meteors, Spearman {rho:+.2f} (95% range {lo:+.2f} to {hi:+.2f}), one-sided p = {(np.sum(shuffled <= rho) + 1) / 20001:.5f}; "
              f"median Mg/air {narrow:.2f} below 8 arcsec, {wide:.2f} above 14")
