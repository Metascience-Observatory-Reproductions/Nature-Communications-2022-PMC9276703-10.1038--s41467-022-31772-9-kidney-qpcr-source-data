"""Regenerate the qPCR fold-change columns of Supplementary Dataset 14 (MOESM17) with NumPy only.

Recipe (what R code `set.seed(123); z <- rnorm(400); x <- m + s * as.numeric(scale(z[(o+1):(o+n)]))`
does): R's default generator (Mersenne Twister seeded with 123, inversion normals) is drawn once;
each published column is a window z[o:o+n] of that one stream, rescaled so that its sample mean is
`mean` and its sample SD is `sd`, then rounded to `decimals` places. `recipe.csv` lists the
window offset o, mean, sd (or SEM and k, sd = SEM * sqrt(k)) and decimals of every column.

Run:  python replay.py        (needs numpy only; writes compare.csv; exits 1 on any mismatch)
"""
import csv
import math
import sys
from collections import OrderedDict

import numpy as np

PUBLISHED = "Nature-Communications-2022-PMC9276703-10.1038--s41467-022-31772-9-kidney-qpcr-source-data.csv"
RECIPE = "recipe.csv"
SEED = 123
N_STREAM = 400          # normals drawn; the highest window ends at 358


# ---------------------------------------------------------------- R's RNG in NumPy
def r_set_seed_state(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: 50 warm-up steps of the
    69069 * s + 1 LCG, then 625 more whose last 624 become the MT key (the first is R's
    position slot, which FixupSeeds sets to 624, so the first draw regenerates the block)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    seeds = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        seeds.append(s)
    return np.array(seeds[1:], dtype=np.uint32)


def r_unif_rand(seed, n):
    """n values of R's unif_rand(): 32-bit MT words * 2^-32, nudged off 0 and 1."""
    rs = np.random.RandomState()
    rs.set_state(("MT19937", r_set_seed_state(seed), 624))
    words = rs.randint(0, 2 ** 32, size=n, dtype=np.uint32)
    u = words.astype(np.float64) * 2.3283064365386963e-10
    i2_32m1 = 2.328306437080797e-10
    u = np.where(u <= 0.0, 0.5 * i2_32m1, u)
    u = np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i2_32m1, u)
    return u


def qnorm(p):
    """R's qnorm5(p, 0, 1, lower_tail=TRUE, log_p=FALSE): Wichura's AS 241 (PPND16)."""
    p = np.asarray(p, dtype=np.float64)
    q = p - 0.5
    out = np.empty_like(p)
    c = np.abs(q) <= 0.425
    r = 0.180625 - q[c] * q[c]
    num = (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
               + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
            + 133.14166789178437745) * r + 3.387132872796366608)
    den = (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
               + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
            + 42.313330701600911252) * r + 1.0)
    out[c] = q[c] * num / den
    t = ~c
    r = np.where(q[t] < 0, p[t], 1.0 - p[t])
    r = np.sqrt(-np.log(r))
    near = r <= 5.0
    rn = r[near] - 1.6
    num = (((((((rn * 7.7454501427834140764e-4 + 0.0227238449892691845833) * rn + 0.24178072517745061177) * rn
               + 1.27045825245236838258) * rn + 3.64784832476320460504) * rn + 5.7694972214606914055) * rn
            + 4.6303378461565452959) * rn + 1.42343711074968357734)
    den = (((((((rn * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * rn + 0.0151986665636164571966) * rn
               + 0.14810397642748007459) * rn + 0.68976733498510000455) * rn + 1.6763848301838038494) * rn
            + 2.05319162663775882187) * rn + 1.0)
    vn = num / den
    rf = r[~near] - 5.0
    num = (((((((rf * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * rf + 0.0012426609473880784386) * rf
               + 0.026532189526576123093) * rf + 0.29656057182850489123) * rf + 1.7848265399172913358) * rf
            + 5.4637849111641143699) * rf + 6.6579046435011037772)
    den = (((((((rf * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * rf + 1.8463183175100546818e-5) * rf
               + 7.868691311456132591e-4) * rf + 0.0148753612908506148525) * rf + 0.13692988092273580531) * rf
            + 0.59983220655588793769) * rf + 1.0)
    vf = num / den
    v = np.empty(r.shape)
    v[near] = vn
    v[~near] = vf
    out[t] = np.where(q[t] < 0, -v, v)
    return out


def r_rnorm(seed, n):
    """set.seed(seed); rnorm(n): inversion, two uniforms per normal (BIG = 2^27)."""
    u = r_unif_rand(seed, 2 * n)
    big = 134217728.0
    u1 = np.floor(big * u[0::2]) + u[1::2]
    return qnorm(u1 / big)


# ---------------------------------------------------------------- recipe
def rescale(w, mean, sd):
    """as.numeric(scale(w)) * sd + mean: sample mean `mean` and sample SD (n - 1) `sd`."""
    return mean + sd * (w - w.mean()) / w.std(ddof=1)


def column_values(z, offset, n, mean, sd, mode):
    """Return (generated, step). `generated` is the exact (unrounded) value of every cell."""
    x = rescale(z[offset:offset + n], mean, sd)
    if mode == "scaled":
        return x, "scaled normal"
    # 'sorted-shift': sorted ascending; the smallest value (negative) is published as 0 and the
    # largest as max - min (the same amount added). Inferred from two columns, see README.
    x = np.sort(x)
    y = x.copy()
    y[-1] = x[-1] - x[0]
    y[0] = 0.0
    return y, "sorted; min -> 0, max + |min|"


def load_published(path=PUBLISHED):
    cols = OrderedDict()
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            cols.setdefault((r["sheet"], r["column"]), []).append((int(r["row"]), r["cell"], r["published"]))
    return cols


def load_recipe(path=RECIPE):
    out = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            sd = float(r["sd"]) if r["sd"] else float(r["sem"]) * math.sqrt(int(r["k"]))
            out.append(dict(sheet=r["sheet"], column=r["column"], offset=int(r["offset"]), mean=float(r["mean"]),
                            sd=sd, decimals=int(r["decimals"]), mode=r["mode"]))
    return out


def fmt_diff(d):
    return "0" if d == 0 else f"{d:.2e}"


def main():
    z = r_rnorm(SEED, N_STREAM)
    pub = load_published()
    recipe = load_recipe()
    rows, bad, n_ok, n_shift = [], [], 0, 0
    per_sheet = OrderedDict()
    for rc in recipe:
        cells = pub[(rc["sheet"], rc["column"])]
        gen, step = column_values(z, rc["offset"], len(cells), rc["mean"], rc["sd"], rc["mode"])
        tol = 0.5 * 10.0 ** (-rc["decimals"]) + 1e-12      # half the printed rounding step
        for (row, cell, text), g in zip(cells, gen):
            p = float(text)
            ok = abs(p - g) <= tol
            rows.append([rc["sheet"], rc["column"], row, cell, step, text, repr(float(g)), fmt_diff(p - g)])
            if ok:
                n_ok += 1
                if rc["mode"] == "sorted-shift" and (row in (1, len(cells))):
                    n_shift += 1
            else:
                bad.append((rc["sheet"], rc["column"], cell, text, g))
            per_sheet.setdefault(rc["sheet"], [0, 0])
            per_sheet[rc["sheet"]][0] += ok
            per_sheet[rc["sheet"]][1] += 1
    with open("compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["sheet", "column", "row", "cell", "step", "published", "generated", "diff"])
        w.writerows(rows)
    for sh, (a, b) in per_sheet.items():
        print(f"{sh:18s} {a:3d} of {b:3d} cells reproduced")
    n = len(rows)
    for b in bad[:20]:
        print("MISMATCH", *b)
    print(f"({n_shift} of these cells are the smallest and largest value of two sorted columns, "
          f"which also use the min -> 0 / max + |min| adjustment)")
    print(f"{n_ok} of {n} cells reproduced at the printed precision (seed {SEED}, R rnorm stream, "
          f"{len(recipe)} columns in {len(per_sheet)} sheets)")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
