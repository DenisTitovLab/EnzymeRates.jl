#!/usr/bin/env python3
# Summarize the trial runs: run from this folder after the jobs end.  python3 score.py
import csv, glob, os, re
csv.field_size_limit(10**9)
# Each simulated case: the true rate equation's key and its fitted-parameter count.
truth = {'A': ('471a9b87d358a360e0427c264904e74dc575984fc867ad18dae62fd066dd0ec1', 8),
         'B': ('d54a3a07bb3c20631c79c21d67268eeb0c631faa806c60e4e1bff6c3c6aeb064', 12),
         'C': ('71035855586f03d512970255de6359e860fd0c370ba9af2f444f64805767c816', 9),
         'D': ('9e9238b716a096f0f06ff34086769bfc0c551409a8364ac2b8aad5059f13ef02', 9)}
print('%-6s %-6s %-5s %8s %9s %9s %10s  %s' % ('arm', 'case', 'rep', 'initial', 'selected', 'cv_score', 'best_loss', 'truth'))
for d in sorted(glob.glob('*/results_*')):
    arm, name = d.split('/'); case, rep = name.split('_')[1:3]; rep = rep[3:] + ('*' + name.split('restarts')[1] if 'restarts' in name else '')
    log = open(d + '/progress.log').read() if os.path.exists(d + '/progress.log') else ''
    init = re.search(r'Fitting (\d+) initial', log); sel = re.search(r'Selected: key=(\w+), n_params=(\d+)', log)
    if not sel:
        print('%-6s %-6s %-5s %8s  not finished' % (arm, case, rep, init.group(1) if init else '?')); continue
    rows = list(csv.DictReader(open(d + '/loocv_results.csv')))
    row = [r for r in rows if r['key'] == sel.group(1)][0]
    note = ''
    if case in truth:
        key, n = truth[case]
        in_cv = any(r['key'] == key for r in rows)
        note = 'SELECTED' if sel.group(1) == key else ('in the cross-validated set, not selected' if in_cv else 'not in the cross-validated set')
        note += ' (truth has %d parameters)' % n
    print('%-6s %-6s %-5s %8s %9s %9.4f %10.4f  %s' % (arm, case, rep, init.group(1), sel.group(2) + ' par', float(row['cv_score']), float(row['loss']), note))
