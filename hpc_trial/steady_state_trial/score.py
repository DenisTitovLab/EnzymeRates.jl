#!/usr/bin/env python3
# Summarize the trial runs: run from this folder after the jobs end.  python3 score.py
# One run in detail, every cross-validated mechanism and the selection's steps:
#   python3 score.py spike/results_B_rep1_foldstart
import csv, glob, os, re, sys
csv.field_size_limit(10**9)
# Each simulated case: the true rate equation's key and its fitted-parameter count.
truth = {'A': ('471a9b87d358a360e0427c264904e74dc575984fc867ad18dae62fd066dd0ec1', 8),
         'B': ('d54a3a07bb3c20631c79c21d67268eeb0c631faa806c60e4e1bff6c3c6aeb064', 12),
         'C': ('71035855586f03d512970255de6359e860fd0c370ba9af2f444f64805767c816', 9),
         'D': ('9e9238b716a096f0f06ff34086769bfc0c551409a8364ac2b8aad5059f13ef02', 9)}
if len(sys.argv) > 1:
    d = sys.argv[1].rstrip('/'); case = d.split('/')[-1].split('_')[1]
    sel = re.search(r'Selected: key=(\w+)', open(d + '/progress.log').read()).group(1)
    rows = list(csv.DictReader(open(d + '/loocv_results.csv')))
    best = min(rows, key=lambda r: float(r['cv_score']))
    print('%s: lowest cv_score %.5f + its standard error %.5f = cutoff %.5f' % (
        d, float(best['cv_score']), float(best['cv_score_se']), float(best['cv_score']) + float(best['cv_score_se'])))
    print('%8s %9s %9s %9s  %-16s %s' % ('n_params', 'loss', 'cv_score', 'se', 'mechanism_id', ''))
    for r in sorted(rows, key=lambda r: (int(r['n_params']), float(r['cv_score']))):
        mark = ' '.join(w for w, on in (('SELECTED', r['key'] == sel), ('TRUTH', case in truth and r['key'] == truth[case][0])) if on)
        print('%8s %9.5f %9.5f %9.5f  %-16s %s' % (r['n_params'], float(r['loss']), float(r['cv_score']), float(r['cv_score_se']), r['mechanism_id'], mark))
    print('\nSelected mechanism:\n' + [r for r in rows if r['key'] == sel][0]['mechanism'])
    sys.exit()
print('%-6s %-6s %-26s %8s %9s %9s %10s  %s' % ('arm', 'case', 'rep', 'initial', 'selected', 'cv_score', 'best_loss', 'truth'))
for d in sorted(glob.glob('*/results_*')):
    arm, name = d.split('/'); parts = name.split('_'); case = parts[1]; rep = parts[2][3:] + ''.join(' ' + x for x in parts[3:])
    log = open(d + '/progress.log').read() if os.path.exists(d + '/progress.log') else ''
    init = re.search(r'Fitting (\d+) initial', log); sel = re.search(r'Selected: key=(\w+), n_params=(\d+)', log)
    if not sel:
        print('%-6s %-6s %-26s %8s  not finished' % (arm, case, rep, init.group(1) if init else '?')); continue
    rows = list(csv.DictReader(open(d + '/loocv_results.csv')))
    row = [r for r in rows if r['key'] == sel.group(1)][0]
    note = ''
    if case in truth:
        key, n = truth[case]
        in_cv = any(r['key'] == key for r in rows)
        note = 'SELECTED' if sel.group(1) == key else ('in the cross-validated set, not selected' if in_cv else 'not in the cross-validated set')
        note += ' (truth has %d parameters)' % n
    print('%-6s %-6s %-26s %8s %9s %9.4f %10.4f  %s' % (arm, case, rep, init.group(1), sel.group(2) + ' par', float(row['cv_score']), float(row['loss']), note))
