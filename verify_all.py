"""Check that every number quoted in the paper matches the R script output.

Run after `Rscript bibd_elearning.R` (which writes key_values.txt):
    python verify_all.py "../article_TAO_CMES(30-09-2026).tex"
"""
import sys

kv = dict(l.strip().split('=') for l in open('key_values.txt') if '=' in l)
kv = {k: float(v) for k, v in kv.items()}
tex = open(sys.argv[1] if len(sys.argv) > 1 else '../article_TAO_CMES(30-09-2026).tex', encoding='utf-8').read()

# (key, decimals, exact string that must appear in the paper)
checks = [
    # Part A: planning design BIBD(7,7,3,3,1)
    ('E', 2, '0.78'), ('mc', 3, '0.579'), ('exact_06_2', 3, '0.575'),
    ('power_04_6', 2, '0.83'), ('power_025_14', 2, '0.81'),
    # Part B: real data of Martins (2017)
    ('m_SS_stu', 2, '221279.26'), ('m_SS_dom', 2, '5006.90'), ('m_SS_err', 2, '108630.43'),
    ('m_SS_tot', 2, '334916.60'), ('m_MS_stu', 2, '2235.14'), ('m_MS_dom', 2, '1251.73'),
    ('m_MS_err', 2, '554.24'), ('m_F_dom', 2, '2.26'), ('m_p_dom', 3, '0.064'),
    ('m_SS_stu_adj', 2, '220894.72'), ('m_F_stu_adj', 2, '4.03'), ('m_grand', 2, '58.70'),
    ('m_se_diff', 2, '4.71'), ('m_hsd', 2, '12.96'),
    ('m_d_GM_ALG', 2, '13.33'), ('m_p_GM_ALG', 3, '0.041'),
    ('m_d_ALG_OTD', 2, '10.75'), ('m_p_ALG_OTD', 3, '0.155'),
    ('m_lrt', 2, '8.51'), ('m_p_lrt', 3, '0.075'), ('m_icc', 2, '0.50'),
    ('m_sd_stu', 2, '23.74'), ('m_sd_res', 2, '23.55'),
    ('m_E', 2, '0.83'), ('m_f_unbiased', 2, '0.14'), ('m_f025_total', 2, '0.18'), ('m_gain', 2, '1.68'), ('m_f', 2, '0.19'),
    ('m_pow_025', 2, '0.90'), ('m_pow_010', 2, '0.20'), ('m_max_raw_adj', 1, '3.5'),
    ('m_share100', 1, '21.3'), ('m_share0', 1, '9.7'),
    ('m_sd_min', 2, '23.30'), ('m_sd_max', 2, '39.24'),
    ('c_F_dom', 2, '1.77'), ('c_p_dom', 3, '0.136'),
    # added 28-09-2026: effect sizes, confidence intervals, carry-over structure of the Youden order
    ('m_tk_lwr_GM_ALG', 2, '0.36'), ('m_tk_upr_GM_ALG', 2, '26.29'), ('m_tk_half', 2, '12.96'),
    ('m_d_within', 2, '0.57'), ('m_d_total', 2, '0.40'), ('m_fe_lo', 0, '0'), ('m_fe_hi', 2, '0.29'),
    ('y_adj_distinct', 0, '14'), ('y_never_adj', 0, '7'), ('y_both', 0, '0'),
]
for d in ('NO', 'GM', 'FSS', 'ALG', 'OTD'):
    for pre in ('raw', 'adj', 'mix'):
        checks.append((f'{pre}_{d}', 2, f'{kv[f"{pre}_{d}"]:.2f}'))
bad = 0
for key, dec, printed in checks:
    calc = f'{kv[key]:.{dec}f}'
    ok = calc == printed and printed in tex
    bad += not ok
    print(f'{"OK " if ok else "BAD"} {key:14s} printed={printed:>10s} computed={calc:>10s} in_paper={printed in tex}')
# 1 - E and the means table row by row
extra = [('%.2f' % (1 - kv['m_E']), '0.17'), (str(int(kv['m_n_sig'])), '1')]
for calc, printed in extra:
    ok = calc == printed
    bad += not ok
    print(f'{"OK " if ok else "BAD"} derived        printed={printed:>10s} computed={calc:>10s}')
rows = {'raw': 'Raw mean', 'adj': 'Adjusted mean (intra-block)', 'mix': 'Mixed-model mean'}
for pre, label in rows.items():
    line = label + ' & ' + ' & '.join(f'{kv[f"{pre}_{d}"]:.2f}' for d in ('NO', 'GM', 'FSS', 'ALG', 'OTD'))
    ok = line in tex
    bad += not ok
    print(f'{"OK " if ok else "BAD"} row {label}')
ok = 'only one of the ten pairs is separated' in tex.lower()
bad += not ok
print(f'{"OK " if ok else "BAD"} n_sig_pairs text')
# Sects. 3 (learners within groups) and 5 (simulation study): values filled from
# key_values_nested.txt, key_values_balance.txt and key_values_sweep.txt
import csv, os
if os.path.exists('filled_values.txt'):
    for l in open('filled_values.txt'):
        k, v = l.strip().split('=')
        ok = v in tex
        bad += not ok
        print(f'{"OK " if ok else "BAD"} {k:14s} printed={v:>10s}')
    from decimal import Decimal, ROUND_HALF_EVEN
    r2 = lambda x: str(Decimal(x).quantize(Decimal('0.01'), rounding=ROUND_HALF_EVEN))   # as R prints
    rows = {(r['gamma'], r['delta'], r['rho'], r['design']): r['power']
            for r in csv.DictReader(open('sweep_results.csv'))}
    des = ['youden', 'allord', 'allord+carry', 'random', 'complete', 'between']
    for g in ('0', '0.5'):
        for d in ('0', '4'):
            for rho in ('0.2', '0.6'):
                line = f'{g} & {d} & {rho} & ' + ' & '.join(r2(rows[(g, d, rho, x)]) for x in des)
                ok = line in tex
                bad += not ok
                print(f'{"OK " if ok else "BAD"} sim row {g} {d} {rho}')
print('ALL OK' if bad == 0 else f'{bad} MISMATCHES')
sys.exit(bad > 0)
