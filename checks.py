"""Supporting observations for the reproduction of Supplementary Dataset 14 (MOESM17).

Most checks use only the published numbers and recipe.csv; checks 8 and 9 import replay.py to
draw the same stream. Run:  python checks.py
"""
import csv
import math
import sys
from collections import Counter, OrderedDict

import numpy as np

import replay

PUB = replay.load_published()
REC = replay.load_recipe()
REC_BY = {(r["sheet"], r["column"]): r for r in REC}
GENE_SHEETS = list(OrderedDict.fromkeys(r["sheet"] for r in REC))
OTHER_SHEETS = ["LDH (% lysed)", "Cytotox (x-fold)", "Viability (%)"]
failures = []


def vals(sheet, column):
    return np.array([float(t) for _, _, t in PUB[(sheet, column)]])


def texts(sheet, column):
    return [t for _, _, t in PUB[(sheet, column)]]


def is_2dp(x, tol=2e-5):
    return abs(x - round(x, 2)) <= tol


def head(n, title):
    print(f"\n[{n}] {title}")


# ---------------------------------------------------------------- 1
head(1, "Sample mean and sample SD of every reproduced column are two-decimal numbers")
n_cols = n_round = 0
exceptions = []
for r in REC:
    if r["mode"] != "scaled":
        continue
    v = vals(r["sheet"], r["column"])
    m, s = v.mean(), v.std(ddof=1)
    n_cols += 1
    if is_2dp(m) and is_2dp(s):
        n_round += 1
    else:
        exceptions.append((r["sheet"], r["column"], m, s))
print(f"{n_round} of {n_cols} columns have mean and SD (n-1) each within 2e-5 of a two-decimal number")
for sh, c, m, s in exceptions:
    print(f"   exception {sh} / {c}: mean {m:.6f}, SD {s:.6f}")
# Bak columns: SD = SEM * sqrt(k) with a two-decimal SEM
bak = [(r["sheet"], r["column"]) for r in REC if r["sheet"].startswith("Bak") and r["mode"] == "scaled"]
for sh, c in bak:
    v = vals(sh, c)
    for k in (v.size - 1, v.size):
        sem = v.std(ddof=1) / math.sqrt(k)
        if is_2dp(sem):
            print(f"   {sh} / {c}: SD / sqrt({k}) = {sem:.6f} (a two-decimal SEM; n = {v.size} cells)")
p_one = 4e-5 / 0.01
print(f"   if the last digits were arbitrary, one column would pass both tests with probability about "
      f"{p_one ** 2:.1e} ({p_one:.3f} for each)")
if n_round != n_cols - len(exceptions):
    failures.append("check 1")
ctrl = []
for sh in OTHER_SHEETS:
    for (s, c), cells in PUB.items():
        if s == sh:
            v = vals(s, c)
            ctrl.append(is_2dp(v.mean()) and is_2dp(v.std(ddof=1)))
print(f"   comparison: {sum(ctrl)} of {len(ctrl)} columns in the sheets {', '.join(OTHER_SHEETS)} pass the same test")

# ---------------------------------------------------------------- 2
head(2, "Control column ('Co') mean")
co = [(sh, vals(sh, "Co").mean()) for sh in GENE_SHEETS]
print("Co mean = 1.000000 (within 2e-6) in", sum(abs(m - 1) < 2e-6 for _, m in co), "of", len(co), "gene sheets;",
      "exception:", [(sh[:8], round(m, 5)) for sh, m in co if abs(m - 1) >= 2e-6])

# ---------------------------------------------------------------- 3
head(3, "Columns drawn from the same stream window are exact linear copies of each other")
groups = {}
for r in REC:
    if r["mode"] != "scaled":
        continue            # the two sorted/adjusted columns are not linear copies (check 5, 8)
    groups.setdefault((r["column"], r["offset"]), []).append(r)
for (c, off), rs in sorted(groups.items(), key=lambda t: (t[0][1], t[0][0])):
    if len(rs) < 2:
        continue
    mats = np.array([vals(r["sheet"], r["column"]) for r in rs])
    corr = np.corrcoef(mats)
    iu = np.triu_indices(len(rs), 1)
    print(f"   column '{c}', stream offset {off}: {len(rs)} sheets ({', '.join(r['sheet'].split()[0] for r in rs)}); "
          f"smallest pairwise Pearson r = {corr[iu].min():.7f}")
print("   (the same set of replicates in different genes would not be exact linear copies of each other)")

# ---------------------------------------------------------------- 4
head(4, "Number of decimals follows R's default print rule (7 significant digits for the smallest cell)")
n_ok = 0
for r in REC:
    if r["mode"] != "scaled":
        continue            # two sorted columns: last cell has 8 decimals (see check 8); not counted
    t = texts(r["sheet"], r["column"])
    v = np.array([float(x) for x in t])
    nz = np.abs(v[v != 0])
    pred = int(max(6 - math.floor(math.log10(a)) for a in nz))
    dp = max(len(x.split(".")[1]) if "." in x else 0 for x in t)
    if pred == r["decimals"] == dp:
        n_ok += 1
    else:
        print(f"   {r['sheet']} / {r['column']}: predicted {pred}, recipe {r['decimals']}, longest printed {dp}")
print(f"{n_ok} of {sum(r['mode'] == 'scaled' for r in REC)} columns: recipe decimals = longest printed decimals = max over cells of 6 - floor(log10|x|)")

# ---------------------------------------------------------------- 5
head(5, "Two columns are sorted ascending, start at 0 and end on a larger value")
for sh, c in [("Bax (x-fold)", "Crizo"), ("Bak (x-fold)", "Eras")]:
    v = vals(sh, c)
    print(f"   {sh} / {c}: sorted ascending = {bool(np.all(np.diff(v) >= 0))}, first = {v[0]}, last = {v[-1]}")
others = [(r["sheet"], r["column"]) for r in REC if r["mode"] == "scaled"
          and np.all(np.diff(vals(r["sheet"], r["column"])) >= 0)]
print(f"   other reproduced columns sorted ascending: {len(others)}")

# ---------------------------------------------------------------- 6
head(6, "Non-positive values in columns labelled 'x-fold' (fold change = 2^-ddCt is positive)")
tot = 0
for sh in GENE_SHEETS:
    neg = [(c, t) for (s, c), cells in PUB.items() if s == sh for _, _, t in cells if float(t) <= 0]
    if neg:
        tot += len(neg)
        print(f"   {sh}: {len(neg)} cells <= 0 ({', '.join(f'{c} {t}' for c, t in neg[:6])}{' ...' if len(neg) > 6 else ''})")
print(f"   total {tot} cells <= 0 in the 14 gene sheets;",
      "in the other three sheets:", sum(float(t) <= 0 for sh in OTHER_SHEETS for (s, c), cells in PUB.items() if s == sh for _, _, t in cells))

# ---------------------------------------------------------------- 7
head(7, "Where each column sits in the stream (draw index, 0-based) and draws between published windows")
std = ("Co 0", "Erlo 6", "Crizo 17", "Eras 28")
for sh in GENE_SHEETS:
    cols = [(REC_BY[(sh, c)]["offset"], c, len(PUB[(sh, c)])) for c in ("Co", "Erlo", "Crizo", "Eras") if (sh, c) in REC_BY]
    layout = {c: o for o, c, _ in cols}
    standard = all(f"{c} {layout.get(c)}" in std for c in layout)
    order = sorted(cols)
    pos, gaps = None, []
    for o, c, n in order:
        if pos is not None and o != pos:
            gaps.append(f"{pos}-{o - 1}")
        pos = o + n
    lay = "; ".join(f"{c} {o}-{o + n - 1}" for o, c, n in order)
    print(f"   {sh:17s} {lay}  | stream draws between windows that are not published: {', '.join(gaps) or 'none'}"
          f"{'  [standard 0/6/17/28 layout]' if standard else ''}")
print("   Il1b (x-fold) 'Co' (6 cells) is the missing first window 0-5 of that sheet's standard layout; it does not reproduce")

# ---------------------------------------------------------------- 8
head(8, "Sorted columns: published last value = generated maximum - generated minimum")
z = replay.r_rnorm(replay.SEED, replay.N_STREAM)
for sh, c in [("Bax (x-fold)", "Crizo"), ("Bak (x-fold)", "Eras")]:
    r = REC_BY[(sh, c)]
    n = len(PUB[(sh, c)])
    x = np.sort(replay.rescale(z[r["offset"]:r["offset"] + n], r["mean"], r["sd"]))
    v = vals(sh, c)
    print(f"   {sh} / {c}: generated min {x[0]:.8f}, max {x[-1]:.8f}, max - min = {x[-1] - x[0]:.8f}; "
          f"published first {v[0]}, last {v[-1]}; cells 2..{n - 1} agree to <= {np.abs(v[1:-1] - x[1:-1]).max():.1e}")
    print(f"      unadjusted generated series has mean {x.mean():.6f}, SD {x.std(ddof=1):.6f}; "
          f"published column has mean {v.mean():.6f}, SD {v.std(ddof=1):.6f}")

# ---------------------------------------------------------------- 9
head(9, "Columns that do not reproduce: best fit of any 'a + b * z' window of the seed-123 R stream")
zz = replay.r_rnorm(replay.SEED, 3000)


def best_fit(v, srt=False, clip0=False):
    n = v.size
    use = v > 0 if clip0 else np.ones(n, bool)
    if use.sum() < 4:
        return None
    best = (np.inf, None)
    for o in range(0, zz.size - n):
        w = zz[o:o + n]
        if srt:
            w = np.sort(w)
        A = np.c_[np.ones(use.sum()), w[use]]
        c, *_ = np.linalg.lstsq(A, v[use], rcond=None)
        res = np.abs(A @ c - v[use]).max()
        if res < best[0]:
            best = (res, o)
    return best


rows = [("Il1b (x-fold)", "Co")] + [(s, c) for s in OTHER_SHEETS for (s2, c) in PUB if s2 == s and len(PUB[(s2, c)]) == 6]
worst_resid = []
for sh, c in rows:
    v = vals(sh, c)
    cands = [best_fit(v), best_fit(v, srt=True)]
    if (v == 0).any():
        cands.append(best_fit(v, clip0=True))
    cands = [x for x in cands if x]
    b = min(cands)
    step = 0.5 * 10 ** -max(len(t.split(".")[1]) if "." in t else 0 for t in texts(sh, c))
    worst_resid.append((b[0] / step, sh, c, b[1], b[0]))
worst_resid.sort()
print(f"   {len(rows)} six-value columns (Il1b 'Co' and the 'Co' ... 'Crizo 5uM' columns of the three assay sheets):")
print(f"   smallest best-fit max residual: {worst_resid[0][4]:.3g} = {worst_resid[0][0]:.3g} half-steps of the printed rounding "
      f"({worst_resid[0][1]} / {worst_resid[0][2]}, offset {worst_resid[0][3]}); a reproduced column has <= 1")
print("   (plain, sorted and zero-clipped windows tried; offsets 0-2993 of the seed-123 stream)")
print("   The 12-value 'Erastin' columns of the three assay sheets were screened with rngdetect: see screen/")

# ---------------------------------------------------------------- 10
head(10, "Repeated values within a sheet")
for sh in GENE_SHEETS[:0] + ["LDH (% lysed)", "Cytotox (x-fold)", "Viability (%)"]:
    allv = [t for (s, c), cells in PUB.items() if s == sh for _, _, t in cells]
    rep = sum(k - 1 for k in Counter(allv).values() if k > 1)
    print(f"   {sh}: {len(allv)} cells, {rep} repeats of an earlier value")
allv = [t for sh in GENE_SHEETS for (s, c), cells in PUB.items() if s == sh and (s, c) in REC_BY for _, _, t in cells]
print(f"   the 14 gene sheets: {len(allv)} reproduced cells, {sum(k - 1 for k in Counter(allv).values() if k > 1)} repeats")

print()
if failures:
    print("FAILED:", ", ".join(failures))
    sys.exit(1)
print("checks done")
