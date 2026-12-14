#!/usr/bin/env python3
# Summarize the trial runs: run from this folder after the jobs end.  python3 score.py
# One run in detail, every cross-validated mechanism and the selection's steps:
#   python3 score.py spike/results_B_rep1_foldstart
# Two runs side by side, per fitted-parameter count: the number of fitted rate equations,
# the lowest loss and the lowest cv_score in each, and how many of the cross-validated
# rate equations the two runs share:
#   python3 score.py main/results_PFKP_rep1 spike/results_PFKP_rep1_perparam5_foldstart
# Why each simulated case missed its known mechanism: the known mechanism's loss and
# cv_score beside the selection's, and the run's cutoff (lowest cv_score + its standard error):
#   python3 score.py known
# How the search and the simplifying pass reached their selections: the line of descent of
# the search's selection; each mechanism from the one the search fitted down to the pass's
# selection, with what was simplified; and the search's cross-validated mechanisms at the
# pass's count. Each with its loss, its rank among the search's fits at its count and its text:
#   python3 score.py chain main/results_PGD_rep1
import csv, glob, os, re, sys
csv.field_size_limit(10**9)
# Each simulated case: the true rate equation's key and its fitted-parameter count.
truth = {'A': ('471a9b87d358a360e0427c264904e74dc575984fc867ad18dae62fd066dd0ec1', 8),
         'B': ('d54a3a07bb3c20631c79c21d67268eeb0c631faa806c60e4e1bff6c3c6aeb064', 12),
         'C': ('71035855586f03d512970255de6359e860fd0c370ba9af2f444f64805767c816', 9),
         'D': ('9e9238b716a096f0f06ff34086769bfc0c551409a8364ac2b8aad5059f13ef02', 9)}
# Cases T01, T02, …: the known mechanisms of the recovery benchmark (draw_truths.jl).
here = os.path.dirname(os.path.abspath(__file__))
if os.path.exists(here + '/truth_keys.tsv'):
    for r in csv.DictReader(open(here + '/truth_keys.tsv'), delimiter='\t'):
        truth[r['case']] = (r['key'], int(r['n_params']))
if len(sys.argv) == 3 and sys.argv[1] == 'chain':
    d = sys.argv[2].rstrip('/')
    num = lambda x: float(x) if x not in ('', 'Inf', 'NaN') else float('nan')
    searched, by_id = {}, {}  # the search's row with the lowest loss per rate-equation key; every row by mechanism_id
    for f in glob.glob(d + '/initial_mechanisms.csv') + glob.glob(d + '/equation_search_iteration_*.csv'):
        for r in csv.DictReader(open(f)):
            if r['loss'] in ('', 'Inf', 'NaN'):
                continue
            r = {k: r.get(k, '') for k in ('key', 'n_params', 'loss', 'mechanism', 'mechanism_id', 'parent_id', 'at_bound')}
            by_id[r['mechanism_id']] = r
            if r['key'] not in searched or float(r['loss']) < float(searched[r['key']]['loss']):
                searched[r['key']] = r
    expanded = {r['parent_id'] for r in by_id.values()}
    losses = {}
    for r in searched.values():
        losses.setdefault(r['n_params'], []).append(float(r['loss']))
    def rank(n, loss):  # where a loss stands among the search's fits with n fitted parameters
        ls = losses.get(n, [])
        return 'rank %d of %d, the best is %.5f' % (1 + sum(x < loss * (1 - 1e-9) for x in ls), len(ls), min(ls)) if ls else 'none fitted at this count'
    cv = {r['key']: r for r in csv.DictReader(open(d + '/loocv_results.csv'))}
    def show(r, what):
        c = cv.get(r['key']) or (r if r.get('cv_score') not in (None, '', 'NaN') else None)
        print('%s fitted | loss %.5f | %s | %s | %s' % (r['n_params'], float(r['loss']), rank(r['n_params'], float(r['loss'])),
              'cv_score %.5f ± %.5f' % (num(c['cv_score']), num(c['cv_score_se'])) if c else 'not cross-validated', what))
        if r.get('at_bound'):
            print('at_bound: ' + r['at_bound'])
        print(r['mechanism'] + '\n')
    selected = re.search(r'Selected: key=(\w+)', open(d + '/progress.log').read()).group(1)
    low = min(cv.values(), key=lambda r: num(r['cv_score']))
    print('=== The search: lowest cv_score %.5f at %s fitted, cutoff %.5f. Line of descent of its selection:\n' % (
        num(low['cv_score']), low['n_params'], num(low['cv_score']) + num(low['cv_score_se'])))
    line, r = [], searched[selected]
    while r is not None:
        line.append(r); r = by_id.get(r['parent_id'])
    for r in reversed(line):
        show(r, 'SELECTED' if r['key'] == selected else 'expanded')
    if not os.path.exists(d + '/simplify_pass.csv'):
        sys.exit()
    passed = {r['key']: r for r in csv.DictReader(open(d + '/simplify_pass.csv'))}
    log = open(d + '/simplify_pass.log').read()
    after = re.search(r'After the pass: key=(\w+)', log).group(1)
    if after == selected:
        print('=== The pass left the selection unchanged.'); sys.exit()
    # The pass's cutoff: among the five lowest losses per count of the search's cross-validated
    # mechanisms and the pass's, the lowest cv_score plus its standard error.
    table = list(cv.values()) + list(passed.values())
    finalists = [r for n in {r['n_params'] for r in table}
                 for r in sorted((x for x in table if x['n_params'] == n), key=lambda x: float(x['loss']))[:5]]
    low = min(finalists, key=lambda r: num(r['cv_score']) if num(r['cv_score']) == num(r['cv_score']) else 9e9)
    print('=== The pass: lowest cv_score %.5f at %s fitted, cutoff %.5f. From a mechanism the search fitted to the pass\'s selection:\n' % (
        num(low['cv_score']), low['n_params'], num(low['cv_score']) + num(low['cv_score_se'])))
    chain, key = [], after
    while key in passed and key not in searched:
        r = passed[key]; chain.append(r)
        prefix = r['what'].split(' | from ')[1]
        key = [k for k in list(passed) + list(searched) if k.startswith(prefix)][0]
    root = searched[key]
    ids = {r['mechanism_id'] for r in by_id.values() if r['key'] == key}
    in_line = 'on the selection\'s line of descent' if any(r['key'] == key for r in line) else 'not on the selection\'s line of descent'
    show(root, 'fitted by the search, %s, %s' % ('expanded' if ids & expanded else 'not expanded', in_line))
    for r in reversed(chain):
        show(r, r['what'].split(' | from ')[0])
    n = passed[after]['n_params'] if after in passed else searched[after]['n_params']
    print('=== The search\'s cross-validated mechanisms with %s fitted:\n' % n)
    for r in sorted((x for x in cv.values() if x['n_params'] == n), key=lambda x: float(x['loss'])):
        show(dict(searched.get(r['key'], r), **{k: r[k] for k in ('cv_score', 'cv_score_se')}), 'search')
    sys.exit()
if sys.argv[1:] == ['known']:
    num = lambda x: float(x) if x not in ('', 'Inf', 'NaN') else float('nan')
    print('%-6s %-5s %-12s | %-24s | %-24s | %7s | %s' % ('arm', 'case', 'rep', 'known: par loss cv_score', 'selected: par loss cv', 'cutoff', 'why the known mechanism is not selected'))
    for d in sorted(glob.glob('*/results_*')):
        arm, name = d.split('/'); parts = name.split('_'); case = parts[1]; rep = parts[2][3:] + ''.join(' ' + x for x in parts[3:])
        log = open(d + '/progress.log').read() if os.path.exists(d + '/progress.log') else ''
        sel = re.search(r'Selected: key=(\w+)', log)
        if case not in truth or not sel:
            continue
        key, n = truth[case]
        loss = {}  # rate-equation key -> (n_params, loss), over every fit of the run
        for f in glob.glob(d + '/initial_mechanisms.csv') + glob.glob(d + '/equation_search_iteration_*.csv'):
            for r in csv.DictReader(open(f)):
                if r['loss'] not in ('', 'Inf', 'NaN'):
                    loss[r['key']] = (int(r['n_params']), float(r['loss']))
        cv = {r['key']: (int(r['n_params']), float(r['loss']), float(r['cv_score']), float(r['cv_score_se'])) for r in csv.DictReader(open(d + '/loocv_results.csv'))}
        def line(label, cv, loss, chosen):
            low = min(cv.values(), key=lambda v: v[2]); cutoff = low[2] + low[3]; s = cv[chosen]
            at_count = sorted(l for m, l in loss.values() if m == n)
            if key == chosen:
                k, why = cv[key], 'SELECTED'
            elif key in cv:
                k = cv[key]
                if k[2] > cutoff:
                    why = 'its cv_score is above the cutoff'
                elif s[0] < k[0]:
                    why = 'under the cutoff; a mechanism with %d fewer fitted is under it too' % (k[0] - s[0])
                else:
                    why = 'same count; the selection\'s cv_score is %.1f%% lower' % (100 * (1 - s[2] / k[2]))
            elif key in loss:
                k = (n, loss[key][1], float('nan'))
                why = 'not cross-validated: loss rank %d of %d at %d fitted, %.2f x the best' % (1 + sum(l < k[1] for l in at_count), len(at_count), n, k[1] / at_count[0])
            else:
                k = (n, float('nan'), float('nan'))
                why = 'never fitted; best loss at %d fitted %.5f' % (n, at_count[0] if at_count else float('nan'))
            print('%-6s %-5s %-12s | %2d %9.5f %9.5f | %2d %9.5f %9.5f | %7.5f | %s' % (arm, case, label, k[0], k[1], k[2], s[0], s[1], s[2], cutoff, why))
        line(rep, cv, loss, sel.group(1))
        if os.path.exists(d + '/simplify_pass.csv'):
            after = re.search(r'After the pass: key=(\w+)', open(d + '/simplify_pass.log').read()).group(1)
            cv, loss = dict(cv), dict(loss)
            for r in csv.DictReader(open(d + '/simplify_pass.csv')):
                if r['loss'] not in ('', 'Inf', 'NaN') and (r['key'] not in loss or float(r['loss']) < loss[r['key']][1]):
                    loss[r['key']] = (int(r['n_params']), float(r['loss']))
                if r['cv_score'] not in ('', 'NaN'):
                    cv[r['key']] = (int(r['n_params']), float(r['loss']), float(r['cv_score']), float(r['cv_score_se']))
            line('  + pass', cv, loss, after)
    sys.exit()
if len(sys.argv) > 2:
    runs = []
    for d in (a.rstrip('/') for a in sys.argv[1:3]):
        loss = {}  # rate-equation key -> (n_params, loss), over every fit of the run
        for f in glob.glob(d + '/initial_mechanisms.csv') + glob.glob(d + '/equation_search_iteration_*.csv'):
            for r in csv.DictReader(open(f)):
                if r['loss'] not in ('', 'Inf', 'NaN'):
                    loss[r['key']] = (int(r['n_params']), float(r['loss']))
        cv = {r['key']: (int(r['n_params']), float(r['cv_score'])) for r in csv.DictReader(open(d + '/loocv_results.csv'))}
        sel = re.search(r'Selected: key=(\w+), n_params=(\d+)', open(d + '/progress.log').read())
        runs.append((d, loss, cv, sel.group(1), sel.group(2)))
    (d1, l1, c1, s1, n1), (d2, l2, c2, s2, n2) = runs
    print('1: %s selects %s fitted parameters\n2: %s selects %s fitted parameters' % (d1, n1, d2, n2))
    print('the two selections are ' + ('the same rate equation' if s1 == s2 else 'different rate equations'))
    print('%8s %7s %7s %10s %10s %9s %9s  %s' % ('n_params', 'fits 1', 'fits 2', 'loss 1', 'loss 2', 'cv 1', 'cv 2', 'cross-validated in both'))
    best = lambda t, n: min([v for m, v in t.values() if m == n], default=float('nan'))
    for n in sorted({m for m, _ in list(l1.values()) + list(l2.values())}):
        both = len({k for k, (m, _) in c1.items() if m == n} & {k for k, (m, _) in c2.items() if m == n})
        mark = ' <- selected' if str(n) in (n1, n2) else ''
        print('%8d %7d %7d %10.5f %10.5f %9.5f %9.5f  %d%s' % (n, sum(m == n for m, _ in l1.values()), sum(m == n for m, _ in l2.values()),
              best(l1, n), best(l2, n), best(c1, n), best(c2, n), both, mark))
    sys.exit()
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
print('%-6s %-5s %-14s %7s %7s %9s %9s %10s  %s' % ('arm', 'case', 'rep', 'initial', 'fits', 'selected', 'cv_score', 'best_loss', 'known mechanism | after the simplifying pass (SIMPLIFY=1)'))
for d in sorted(glob.glob('*/results_*')):
    arm, name = d.split('/'); parts = name.split('_'); case = parts[1]; rep = parts[2][3:] + ''.join(' ' + x for x in parts[3:])
    log = open(d + '/progress.log').read() if os.path.exists(d + '/progress.log') else ''
    init = re.search(r'Fitting (\d+) initial', log); sel = re.search(r'Selected: key=(\w+), n_params=(\d+)', log)
    if not sel:
        print('%-6s %-5s %-14s %7s  not finished' % (arm, case, rep, init.group(1) if init else '?')); continue
    fits = sum(int(n) for n in re.findall(r'(\d+) new fits', log))
    rows = list(csv.DictReader(open(d + '/loocv_results.csv')))
    row = [r for r in rows if r['key'] == sel.group(1)][0]
    note = ''
    if case in truth:
        key, n = truth[case]
        fitted = any(r['key'] == key for f in glob.glob(d + '/initial_mechanisms.csv') + glob.glob(d + '/equation_search_iteration_*.csv') for r in csv.DictReader(open(f)))
        in_cv = any(r['key'] == key for r in rows)
        note = 'SELECTED' if sel.group(1) == key else ('cross-validated, not selected' if in_cv else ('fitted, not cross-validated' if fitted else 'never fitted'))
        note += ' (it has %d)' % n
    if os.path.exists(d + '/simplify_pass.log'):
        text = open(d + '/simplify_pass.log').read()
        after = re.search(r'After the pass: key=(\w+), n_params=(\d+), loss=([\d.e-]+), cv_score=([\d.e-]+)', text)
        tried = re.search(r'tried: (\d+)', text).group(1)
        same = after.group(1) == sel.group(1)
        note += ' | %s simpler tried; ' % tried + ('selection unchanged' if same else 'selects %s par, cv_score %.4f, loss %.4f' % (after.group(2), float(after.group(4)), float(after.group(3))))
        if case in truth and not same:
            note += ': the KNOWN MECHANISM' if after.group(1) == truth[case][0] else ': not the known mechanism'
    print('%-6s %-5s %-14s %7s %7d %9s %9.4f %10.4f  %s' % (arm, case, rep, init.group(1), fits, sel.group(2) + ' par', float(row['cv_score']), float(row['loss']), note))
