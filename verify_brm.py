"""Checks specific to the BRM manuscript, after verify_all.py:
the v = 5 rows of the simulation table, every number filled from the R output
(filled_brm.txt), and the tutorial outputs, which must equal tutorial.out.
    python verify_brm.py manuscript.tex filled_brm.txt
"""
import csv, re, sys
from decimal import Decimal, ROUND_HALF_EVEN
tex = open(sys.argv[1], encoding='utf-8').read()
bad = 0
r2 = lambda x: str(Decimal(x).quantize(Decimal('0.01'), rounding=ROUND_HALF_EVEN))
des = ['youden', 'allord', 'allord+carry', 'random', 'complete', 'between']
for f in ('sweep_results.csv', 'sweep_results_v5.csv'):
    pw = {(x['gamma'], x['delta'], x['rho'], x['design']): x['power'] for x in csv.DictReader(open(f))}
    for g in ('0', '0.5'):
        for d in ('0', '4'):
            for rho in ('0.2', '0.6'):
                line = f'{g} & {d} & {rho} & ' + ' & '.join(r2(pw[(g, d, rho, x)]) for x in des)
                ok = line in tex; bad += not ok
                print(f'{"OK " if ok else "BAD"} {f} row {g} {d} {rho}')
for l in open(sys.argv[2]):
    k, v = l.strip().split('=')
    ok = v in tex; bad += not ok
    if not ok: print(f'BAD {k}={v}')
out = open('tutorial.out', encoding='utf-8').read()
for n, block in enumerate(re.findall(r'##OUT\d\n(.*?)##END', out, re.S), 1):
    ok = block.rstrip('\n') in tex; bad += not ok
    print(f'{"OK " if ok else "BAD"} tutorial output {n}')
print('ALL OK' if bad == 0 else f'{bad} MISMATCHES')
sys.exit(bad > 0)
