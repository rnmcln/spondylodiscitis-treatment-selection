#!/usr/bin/env python3
"""Analyses added in version 1.2.0.

1. Age decomposition of the crude mortality difference between admissions with and without
   surgery (Kitagawa 1955, symmetric form), over the 54 data-year x age-group strata.
   The crude difference is split into a part due to the different age composition of the
   two groups and a part due to different age-specific mortality. Intervals from 2000
   parametric replicates of the stratum death counts (normal approximation, fixed seed).
2. One summary of every stratification: Mantel-Haenszel risk ratio and Mantel-Haenszel
   risk difference (Greenland-Robins weights), each stratified by data year and one other
   characteristic, with the crude estimate. These are alternative summaries of the same
   data, not successive levels of adjustment.
3. Alternative definitions, run on the same admissions: the procedure codes used by
   Ardelt et al. (Global Spine J 2026; OPS 5-838.g, 5-838.x, 5-838.y and 5-83b) and the
   cohort restricted to the specific codes M46.2 and M46.3. Crude and age-adjusted
   estimates for each.
4. Transfer: mortality after transfer to another acute hospital is unobserved. The
   year-stratified and the age-adjusted risk ratio are recomputed over a grid of assumed
   post-transfer mortality in each group (0 to 30%), and the combinations at which the
   risk ratio equals 1 are reported.
5. Hidden hospital cells: three components of uncertainty for the hospital-stratified
   estimates, from the draws written by 05b_hospital_reconstruction.py.

Inputs (SPONDYLO_DATA): arm_totals.csv, arm_distributions.csv, revision_series.csv,
revision_transfers.csv. Results of 05b (hospital_reconstruction_draws.csv,
hospital_reconstruction_vertex_draws.csv). Outputs in results/: age_decomposition.csv,
stratification_summary.csv, definition_sensitivity.csv, transfer_grid.csv,
transfer_threshold.csv, hospital_uncertainty.csv. Standard library only.
"""
import csv, math, os, random

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get('SPONDYLO_DATA', os.path.join(HERE, '..', 'data'))
OUT = os.environ.get('SPONDYLO_RESULTS', os.path.join(HERE, '..', 'results'))
Z = 1.959963984540054
AGE_KEYS = ['age_u30', 'age3039', 'age4049', 'age5054', 'age5559', 'age6064',
            'age6574', 'age7579', 'age80p']
STATES = ('cohort', 'operative', 'deaths_total', 'deaths_operative')

rd = lambda n, base=DATA: list(csv.DictReader(open(os.path.join(base, n), encoding='utf-8')))


def write(name, rows):
    with open(os.path.join(OUT, name), 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f'  -> results/{name}')


def mh_rr(cells):
    """Mantel-Haenszel risk ratio, Greenland-Robins variance. cells: (N1, D1, N0, D0)."""
    num = den = P = 0.0
    for N1, D1, N0, D0 in cells:
        T = N1 + N0
        if T <= 0 or N1 <= 0 or N0 <= 0:
            continue
        num += D1 * N0 / T
        den += D0 * N1 / T
        P += ((D1 + D0) * N1 * N0 - D1 * D0 * T) / T**2
    rr = num / den
    se = math.sqrt(P / (num * den))
    return rr, rr * math.exp(-Z * se), rr * math.exp(Z * se)


def mh_rd(cells):
    """Mantel-Haenszel risk difference (weights N1*N0/T), percentage points.

    Variance from the weighted sum of the stratum binomial variances, which is adequate
    when every stratum is large (Greenland and Robins 1985)."""
    num = W = V = 0.0
    for N1, D1, N0, D0 in cells:
        T = N1 + N0
        if T <= 0 or N1 <= 0 or N0 <= 0:
            continue
        w = N1 * N0 / T
        p1, p0 = D1 / N1, D0 / N0
        num += w * (p1 - p0)
        W += w
        V += w * w * (p1 * (1 - p1) / N1 + p0 * (1 - p0) / N0)
    rd_ = num / W
    se = math.sqrt(V) / W
    return 100 * rd_, 100 * (rd_ - Z * se), 100 * (rd_ + Z * se)


def katz_rr(a, n1, b, n2):
    rr = (a / n1) / (b / n2)
    se = math.sqrt(1/a - 1/n1 + 1/b - 1/n2)
    return rr, rr * math.exp(-Z * se), rr * math.exp(Z * se)


def crude_rd(a, n1, b, n2):
    p1, p0 = a / n1, b / n2
    se = math.sqrt(p1*(1-p1)/n1 + p0*(1-p0)/n2)
    return 100*(p1-p0), 100*(p1-p0-Z*se), 100*(p1-p0+Z*se)


def age_strata(series_rows):
    """series_rows: {(year, state): row with fallzahl and age columns}. Returns
    [(year, band, N1, D1, N0, D0)] with stratum counts reconstructed from the published
    percentages and rescaled to the exact query totals (as 01_analysis.py)."""
    years = sorted({y for y, _ in series_rows})
    out = []
    for y in years:
        cnt = {}
        for st in STATES:
            r = series_rows[(y, st)]
            tot = float(r['fallzahl'])
            raw = [float(r[k]) / 100 * tot for k in AGE_KEYS]
            s = sum(raw)
            cnt[st] = [x * tot / s if s > 0 else 0.0 for x in raw]
        for i, b in enumerate(AGE_KEYS):
            N1, D1 = cnt['operative'][i], cnt['deaths_operative'][i]
            N0 = max(cnt['cohort'][i] - N1, 0.0)
            D0 = max(cnt['deaths_total'][i] - D1, 0.0)
            out.append((y, b, N1, min(D1, N1), N0, min(D0, N0)))
    return out


# ------------------------------------------------------------------ primary series
tot = {int(r['year']): r for r in rd('arm_totals.csv')}
dist = {(int(r['year']), r['state']): r for r in rd('arm_distributions.csv')}
YEARS = sorted(tot)
strata = age_strata(dist)
year_cells = [(int(tot[y]['N_operative']), int(tot[y]['deaths_operative']),
               int(tot[y]['N_nonoperative']), int(tot[y]['deaths_nonoperative'])) for y in YEARS]
N1 = sum(c[0] for c in year_cells); D1 = sum(c[1] for c in year_cells)
N0 = sum(c[2] for c in year_cells); D0 = sum(c[3] for c in year_cells)

# ------------------------------------------------- 1. age decomposition (Kitagawa)
print('=== Age decomposition of the crude mortality difference ===')


def kitagawa(st):
    n1 = sum(s[2] for s in st); n0 = sum(s[4] for s in st)
    comp = rate = 0.0
    for _, _, a1, d1, a0, d0 in st:
        c1, c0 = a1 / n1, a0 / n0
        m1 = d1 / a1 if a1 > 0 else 0.0
        m0 = d0 / a0 if a0 > 0 else 0.0
        comp += (c1 - c0) * (m1 + m0) / 2
        rate += (m1 - m0) * (c1 + c0) / 2
    crude = sum(s[3] for s in st) / n1 - sum(s[5] for s in st) / n0
    return 100 * crude, 100 * comp, 100 * rate


est = kitagawa(strata)
rng = random.Random(20261208)
reps = []
for _ in range(2000):
    st = []
    for y, b, a1, d1, a0, d0 in strata:
        def dr(d, n):
            if n <= 0:
                return 0.0
            p = d / n
            return min(max(rng.gauss(d, math.sqrt(max(n * p * (1 - p), 0.0))), 0.0), n)
        st.append((y, b, a1, dr(d1, a1), a0, dr(d0, a0)))
    reps.append(kitagawa(st))


def pct(v, p):
    v = sorted(v)
    i = (len(v) - 1) * p
    lo, hi = math.floor(i), math.ceil(i)
    return v[lo] + (v[hi] - v[lo]) * (i - lo)


dec_rows = []
for j, lab in enumerate(('crude difference', 'age composition', 'age-specific mortality')):
    lo, hi = pct([r[j] for r in reps], .025), pct([r[j] for r in reps], .975)
    print(f'{lab:<24} {est[j]:+.2f} percentage points (95% interval {lo:+.2f} to {hi:+.2f})')
    dec_rows.append({'component': lab, 'percentage_points': round(est[j], 3),
                     'lo': round(lo, 3), 'hi': round(hi, 3)})
# annual decomposition
for y in YEARS:
    e = kitagawa([s for s in strata if s[0] == y])
    dec_rows.append({'component': f'{y}: crude | composition | rate',
                     'percentage_points': round(e[0], 3), 'lo': round(e[1], 3), 'hi': round(e[2], 3)})
write('age_decomposition.csv', dec_rows)

# ------------------------------------------------- 2-3. stratification summary, all definitions
print('\n=== Stratifications (each by data year and one characteristic) ===')
series = {}
sp = os.path.join(DATA, 'revision_series.csv')
if os.path.exists(sp):
    for r in rd('revision_series.csv'):
        series.setdefault(r['series'], {})[(int(r['year']), r['state'])] = r


def base_cells(ser):
    """Per-year (N1, D1, N0, D0) from a four-state series."""
    out = []
    for y in YEARS:
        g = {st: float(ser[(y, st)]['fallzahl']) for st in STATES}
        out.append((g['operative'], g['deaths_operative'], g['cohort'] - g['operative'],
                    g['deaths_total'] - g['deaths_operative']))
    return out


def two_level(cond, base):
    """Strata condition present / absent within each data year; base = per-year cells."""
    cells = []
    for (n1b, d1b, n0b, d0b), c in zip(base, base_cells(cond)):
        cells.append(c)
        cells.append((n1b - c[0], d1b - c[1], n0b - c[2], d0b - c[3]))
    return cells


summary = []


def add(defn, label, cells, rr=None, rd_=None, note=''):
    r_ = rr or mh_rr(cells)
    d_ = rd_ or mh_rd(cells)
    print(f'{defn[:18]:<18} {label:<44} RR {r_[0]:.2f} ({r_[1]:.2f}-{r_[2]:.2f})   '
          f'RD {d_[0]:+.2f} ({d_[1]:+.2f} to {d_[2]:+.2f})')
    summary.append({'definition': defn, 'stratification': label, 'rr': round(r_[0], 4),
                    'rr_lo': round(r_[1], 4), 'rr_hi': round(r_[2], 4), 'rd_pp': round(d_[0], 3),
                    'rd_lo': round(d_[1], 3), 'rd_hi': round(d_[2], 3), 'note': note})


DEFS = [('primary', 'Core operative codes, M46.2-M46.5', year_cells, strata, 'empyema', 'sepsis')]
if 'ardelt' in series:
    DEFS.append(('ardelt', 'Procedure codes of Ardelt et al., M46.2-M46.5', base_cells(series['ardelt']),
                 age_strata(series['ardelt']), None, 'ardeltsepsis'))
if 'specific' in series:
    DEFS.append(('specific', 'Core operative codes, M46.2-M46.3 only', base_cells(series['specific']),
                 age_strata(series['specific']), None, None))

def_rows = []
for key, defn, base, st, emp, sep in DEFS:
    n1 = sum(c[0] for c in base); d1 = sum(c[1] for c in base)
    n0 = sum(c[2] for c in base); d0 = sum(c[3] for c in base)
    add(defn, 'None (crude)', None, katz_rr(d1, n1, d0, n0), crude_rd(d1, n1, d0, n0), 'Katz interval')
    add(defn, 'Data year', base)
    add(defn, 'Data year and age group', [(s[2], s[3], s[4], s[5]) for s in st], note='54 strata')
    if emp and emp in series:
        add(defn, 'Data year and intraspinal empyema', two_level(series[emp], base), note='12 strata')
    if sep and sep in series:
        add(defn, 'Data year and sepsis', two_level(series[sep], base), note='12 strata')
    if key == 'primary':
        hosp = os.path.join(OUT, 'hospital_reconstruction_summary.csv')
        if os.path.exists(hosp):
            H = {r['quantity']: r for r in rd('hospital_reconstruction_summary.csv', OUT)}
            for hk, label in (('year_beds', 'Data year and hospital bed-size category'),
                              ('year_owner', 'Data year and hospital ownership')):
                a_, b_ = H[f'rr_{hk}_ci_at_median_draw'], H[f'rd_{hk}_ci_at_median_draw']
                add(defn, label, None, (float(a_['median']), float(a_['p2_5']), float(a_['p97_5'])),
                    (float(b_['median']), float(b_['p2_5']), float(b_['p97_5'])),
                    'median reconstruction of the hidden cells')
    k = kitagawa(st)
    n = n1 + n0
    c = katz_rr(d1, n1, d0, n0)
    a = mh_rr([(x[2], x[3], x[4], x[5]) for x in st])
    def_rows.append({'definition': defn, 'admissions': round(n), 'operative': round(n1),
                     'operative_pct': round(100*n1/n, 1), 'deaths_operative': round(d1),
                     'mort_operative_pct': round(100*d1/n1, 2), 'nonoperative': round(n0),
                     'deaths_nonoperative': round(d0), 'mort_nonoperative_pct': round(100*d0/n0, 2),
                     'crude_rr': round(c[0], 4), 'crude_lo': round(c[1], 4), 'crude_hi': round(c[2], 4),
                     'age_rr': round(a[0], 4), 'age_lo': round(a[1], 4), 'age_hi': round(a[2], 4),
                     'crude_rd_pp': round(k[0], 3), 'composition_pp': round(k[1], 3),
                     'rate_pp': round(k[2], 3)})
write('stratification_summary.csv', summary)
write('definition_sensitivity.csv', def_rows)

# ------------------------------------------------- 4. transfer grid
tp = os.path.join(DATA, 'revision_transfers.csv')
if os.path.exists(tp):
    print('\n=== Assumed mortality after transfer ===')
    tr = {(int(r['year']), r['arm']): int(r['n']) for r in rd('revision_transfers.csv')}
    T1 = {y: tr[(y, 'operative')] for y in YEARS}
    T0 = {y: tr[(y, 'cohort')] - tr[(y, 'operative')] for y in YEARS}
    # age composition of the transferred admissions is not available; they are assumed to
    # have the age distribution of their treatment group within each data year.
    n1y = {y: sum(s[2] for s in strata if s[0] == y) for y in YEARS}
    n0y = {y: sum(s[4] for s in strata if s[0] == y) for y in YEARS}

    def rr_year(p1, p0):
        return mh_rr([(c[0], c[1] + p1*T1[y], c[2], c[3] + p0*T0[y])
                      for y, c in zip(YEARS, year_cells)])[0]

    def rr_age(p1, p0):
        return mh_rr([(a1, d1 + p1*T1[y]*a1/n1y[y], a0, d0 + p0*T0[y]*a0/n0y[y])
                      for y, b, a1, d1, a0, d0 in strata])[0]

    grid = []
    steps = [i / 100 for i in range(0, 31)]
    for p1 in steps:
        for p0 in steps:
            grid.append({'post_transfer_mortality_operative_pct': round(100*p1),
                         'post_transfer_mortality_nonoperative_pct': round(100*p0),
                         'rr_year': round(rr_year(p1, p0), 4), 'rr_age': round(rr_age(p1, p0), 4)})
    write('transfer_grid.csv', grid)

    def solve(f, p1):
        lo, hi = 0.0, 1.0
        if f(p1, hi) > 1:
            return None
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(p1, mid) > 1 else (lo, mid)
        return 100 * lo

    def solve_equal(f):
        lo, hi = 0.0, 1.0
        if f(hi, hi) > 1:
            return None
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid, mid) > 1 else (lo, mid)
        return 100 * lo

    thr = []
    for lab, f in (('year-stratified', rr_year), ('age-adjusted', rr_age)):
        eq = solve_equal(f)
        row = {'estimate': lab, 'transferred_operative': sum(T1.values()),
               'transferred_nonoperative': sum(T0.values()),
               'equal_rate_for_rr_1_pct': round(eq, 1) if eq is not None else 'not reached'}
        for p1 in (0.0, 0.05, 0.10, 0.20):
            v = solve(f, p1)
            row[f'nonop_rate_for_rr_1_if_op_{round(100*p1)}pct'] = round(v, 1) if v is not None else '>100'
        print(row)
        thr.append(row)
    write('transfer_threshold.csv', thr)

# ------------------------------------------------- 5. hidden hospital cells
dp = os.path.join(OUT, 'hospital_reconstruction_draws.csv')
vp = os.path.join(OUT, 'hospital_reconstruction_vertex_draws.csv')
if os.path.exists(dp) and os.path.exists(vp):
    print('\n=== Hidden hospital cells: components of uncertainty ===')
    U, V = rd('hospital_reconstruction_draws.csv', OUT), rd('hospital_reconstruction_vertex_draws.csv', OUT)
    hidden = rd('hospital_hidden_rows.csv')
    q1_hidden = sum(int(r['hidden_admissions']) for r in hidden if r['query'] == 'Q1')
    rows = []
    rng2 = random.Random(20261209)
    for key, label in (('year_beds', 'bed-size category'), ('year_owner', 'ownership')):
        u = [float(r[f'rr_{key}']) for r in U]
        v = [float(r[f'rr_{key}']) for r in V]
        lo_all = min(float(r[f'rr_{key}_lo']) for r in U + V)
        hi_all = max(float(r[f'rr_{key}_hi']) for r in U + V)
        med = pct(u, .5)
        j = min(range(len(U)), key=lambda i: abs(u[i] - med))
        # combined: each uniform draw contributes its own sampling distribution
        mix = []
        for r in U:
            se = (math.log(float(r[f'rr_{key}_hi'])) - math.log(float(r[f'rr_{key}_lo']))) / (2 * Z)
            for _ in range(5):
                mix.append(math.exp(rng2.gauss(math.log(float(r[f'rr_{key}'])), se)))
        rows.append({'stratification': f'data year and {label}',
                     'rr_median_reconstruction': round(med, 4),
                     'sampling_ci_lo': round(float(U[j][f'rr_{key}_lo']), 4),
                     'sampling_ci_hi': round(float(U[j][f'rr_{key}_hi']), 4),
                     'reconstruction_p2_5': round(pct(u, .025), 4),
                     'reconstruction_p97_5': round(pct(u, .975), 4),
                     'reconstruction_min': round(min(u + v), 4),
                     'reconstruction_max': round(max(u + v), 4),
                     'combined_p2_5': round(pct(mix, .025), 4),
                     'combined_p97_5': round(pct(mix, .975), 4),
                     'envelope_lo': round(lo_all, 4), 'envelope_hi': round(hi_all, 4),
                     'hidden_admissions_cohort_query': q1_hidden})
        print(rows[-1])
    write('hospital_uncertainty.csv', rows)
print('\ndone')
