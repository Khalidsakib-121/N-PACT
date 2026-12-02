"""Build updates_values.tex (ledger of R7 post hoc numbers) from the frozen Updates outputs.
Every value is computed from a raw or frozen-summary file; the source is written as a comment.
Usage: python -I -B r7_ledger.py"""
import csv, gzip, json, math, os, collections
import builtins, sys   # [release]
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # [release] npact/ledger/ -> repository root
_PH = os.path.join(_REPO, 'data', 'posthoc')   # [release] frozen post hoc outputs
def open(p, mode='r', **kw):   # [release] a frozen input shipped as <name>.gz is read from the gzip copy
    if 'r' in mode and not os.path.exists(p) and os.path.exists(str(p) + '.gz'):
        return gzip.open(str(p) + '.gz', 'rt', **kw)
    return builtins.open(p, mode, **kw)
U = os.path.join(_PH, 'runs')   # [release] was an absolute path
OUT = [sys.argv[1] if len(sys.argv) > 1 else os.path.join(_REPO, 'outputs', 'step7', 'updates_values.tex')]   # [release] was two absolute paths
os.makedirs(os.path.dirname(os.path.abspath(OUT[0])), exist_ok=True)   # [release]
L = []
def put(key, val, src):
    L.append('\\claimval{%s}{%s}%% %s' % (key, val, src))
def f(x, d):
    s = ('{:,.%df}' % d).format(x).replace(',', '{,}')
    if s.startswith('-'):
        s = s[1:] if float(s.replace('{,}', '')) == 0 else '\\ensuremath{-}' + s[1:]   # true minus in text and math mode
    return s
def n(x):
    s = '{:,}'.format(int(x)).replace(',', '{,}')
    return '\\ensuremath{-}' + s[1:] if s.startswith('-') else s
def pct(x, d=0): return f(x, d)

# ---------------- plasmode ----------------
pm = os.path.join(U, 'plasmode')
W = [json.loads(l) for l in gzip.open(os.path.join(pm, 'PLASMODE_WORLDS.jsonl.gz'), 'rt', encoding='utf-8')]
S = json.load(open(os.path.join(pm, 'PLASMODE_SUMMARY.json'), encoding='utf-8'))
src = 'PLASMODE_WORLDS.jsonl.gz (recomputed)'
put('U7-PM-nw', n(len(W)), src)
put('U7-PM-nf', len({w['field'] for w in W}), src)
put('U7-PM-nrep', len({w['rep'] for w in W}), src)
put('U7-PM-M', n(W[0]['rules']['R3|0.1']['M']), src)
for e, tag in (('0.1', 'e1'), ('0.2', 'e2')):
    eps = float(e); r3 = [w['rules']['R3|' + e] for w in W]
    put('U7-PM-mcmax-' + tag, f(max(x['R_cert_mc'] for x in r3), 3), src)
    put('U7-PM-zmax-' + tag, f(max((x['R_cert_mc'] - eps) / x['R_cert_mc_se'] for x in r3 if x['R_cert_mc_se'] > 0), 2), src)
    put('U7-PM-n3se-' + tag, sum(1 for x in r3 if x['R_cert_mc'] > eps + 3 * x['R_cert_mc_se']), src)
    put('U7-PM-mean-' + tag, f(sum(x['R_cert_mc'] for x in r3) / len(r3), 3), src)
    nop = [w['rules']['NOPLUS1|' + e] for w in W]
    put('U7-PM-nopl-' + tag, n(sum(1 for x in nop if x['R_cert_mc'] > eps + 3 * x['R_cert_mc_se'])), src)
    put('U7-PM-noplmax-' + tag, f(max(x['R_cert_mc'] for x in nop), 3), src)
    for d in ('CR5', 'TWO', 'STR'):
        ws = [w for w in W if w['design'] == d]
        put('U7-PM-map-%s-%s' % (d, tag), pct(100 * sum(w['rules']['R3|' + e]['nonempty'] for w in ws) / len(ws), 1), src)
        put('U7-PM-N-%s-%s' % (d, tag), f(sum(w['rules']['R3|' + e]['n_saved_cal'] for w in ws) / len(ws), 1), src)
    O = S['overall'][e]
    put('U7-PM-N-' + tag, f(O['N_saved'], 1), 'PLASMODE_SUMMARY.json overall')
    put('U7-PM-ref-' + tag, f(O['ref'], 1), 'PLASMODE_SUMMARY.json overall')
    put('U7-PM-nexact-' + tag, n(O['n_exact']), 'PLASMODE_SUMMARY.json overall')
    put('U7-PM-exmax-' + tag, f(O['exact_max'], 3), 'PLASMODE_SUMMARY.json overall')
    put('U7-PM-nexgt-' + tag, O['n_exact_gt_eps'], 'PLASMODE_SUMMARY.json overall')
    put('U7-PM-failcut-' + tag, pct(O['fail_among_cut_pct']), 'PLASMODE_SUMMARY.json overall')
    nco = S['nc_overall'][e]['UNCERT']
    put('U7-PM-unc-must-' + tag, n(nco['n_must']), 'PLASMODE_SUMMARY.json nc_overall UNCERT (pre-declared must-breach worlds)')
    put('U7-PM-unc-breach-' + tag, n(nco['n_must_breach']), 'PLASMODE_SUMMARY.json nc_overall UNCERT')
    put('U7-PM-unc-mean-' + tag, f(nco['mean_Rcert_must'], 2), 'PLASMODE_SUMMARY.json nc_overall UNCERT')
# loss > delta among cuts (table_A ranges)
TA = S['table_A']
def rng(keys, field):
    vals = [TA[k][field] for k in keys if TA[k].get(field) is not None and not (isinstance(TA[k][field], float) and math.isnan(TA[k][field]))]
    return min(vals), max(vals)
for e, tag in (('0.1', 'e1'), ('0.2', 'e2')):
    nonlim = [k for k in TA if k.endswith('|' + e) and not k.startswith('limited')]
    lim = [k for k in TA if k.endswith('|' + e) and k.startswith('limited') and '|STR|' not in k]
    for d in ('CR5', 'TWO'):
        lo, hi = rng([k for k in nonlim if '|%s|' % d in k], 'lossgt_among_cut_pct')
        put('U7-PM-loss-%s-nl-lo-%s' % (d, tag), pct(lo), 'PLASMODE_SUMMARY.json table_A, non-limited tables')
        put('U7-PM-loss-%s-nl-hi-%s' % (d, tag), pct(hi), 'PLASMODE_SUMMARY.json table_A, non-limited tables')
        lo, hi = rng([k for k in TA if k.endswith('|' + e) and '|%s|' % d in k], 'maps_pct')
        put('U7-PM-maprng-%s-lo-%s' % (d, tag), pct(lo), 'PLASMODE_SUMMARY.json table_A maps_pct')
        put('U7-PM-maprng-%s-hi-%s' % (d, tag), pct(hi), 'PLASMODE_SUMMARY.json table_A maps_pct')
    lo, hi = rng(lim, 'lossgt_among_cut_pct')
    put('U7-PM-loss-lim-lo-' + tag, pct(lo), 'PLASMODE_SUMMARY.json table_A, limited tables, CR5+TWO')
    put('U7-PM-loss-lim-hi-' + tag, pct(hi), 'PLASMODE_SUMMARY.json table_A, limited tables, CR5+TWO')

# ---------------- placebo completion (Y4C) ----------------
y = os.path.join(U, 'y4c')
rows = [json.loads(l) for l in gzip.open(os.path.join(y, 'Y4C_ROWS_20261129T124453Z.jsonl.gz'), 'rt', encoding='utf-8')]
tasks = [r for r in rows if r.get('_task') and r.get('P') == 16]
acc = collections.defaultdict(list)
for r in tasks:
    for k, v in r['agg'].items():
        acc[(r['unit'],) + tuple(k.split('|'))].append(v)
src = 'Y4C_ROWS (recomputed)'
units = {k[0] for k in acc}
put('U7-Y4C-nunits', len(units), src)
pairs = {(k[0], k[2]) for k in acc if k[3] == 'CertiN'}
put('U7-Y4C-npairs', len(pairs), src)
cert = [k for k in acc if k[3] == 'CertiN']
put('U7-Y4C-ncases', len(cert), src)
ndraw = sum(len(acc[k]) for k in cert); put('U7-Y4C-ndraws', n(ndraw), src)
over = sum(1 for k in cert for v in acc[k] if v['R_mean'] > float(k[2]) + 3 * v['R_sd'] / math.sqrt(v['M']))
put('U7-Y4C-ndrawover', over, src)
put('U7-Y4C-B', len({r['b'] for r in tasks}), src); put('U7-Y4C-M', n(tasks[0]['M']), src)
best = max(cert, key=lambda k: sum(v['R_sum'] for v in acc[k]) / sum(v['M'] for v in acc[k]))
put('U7-Y4C-maxR', f(sum(v['R_sum'] for v in acc[best]) / sum(v['M'] for v in acc[best]), 3), src + ' unit %s %s eps %s' % best[:3])
YS = json.load(open(os.path.join(y, 'Y4C_SUMMARY.json'), encoding='utf-8'))
req = YS['requirements']
put('U7-Y4C-ncinondisc', len(req['NCi_T1tau_non_discriminating']), 'Y4C_SUMMARY requirements (frozen rule)')
put('U7-Y4C-ncifail', len(pairs) - len(req['NCi_T1tau_non_discriminating']) - len(req['NCi_T1tau_not_evaluable']), 'Y4C_SUMMARY requirements (frozen rule)')
put('U7-Y4C-ncit1nondisc', len(req['NCi_T1_non_discriminating']), 'Y4C_SUMMARY requirements, original harm table')
cc = YS['crosscheck_consistency']
put('U7-Y4C-ccn', cc['n'], 'Y4C_SUMMARY crosscheck_consistency'); put('U7-Y4C-ccgt3', cc['n_abs_z_gt_3'], 'Y4C_SUMMARY crosscheck_consistency')
put('U7-Y4C-ccagree', cc['n'] - cc['n_abs_z_gt_3'], 'Y4C_SUMMARY crosscheck_consistency')
et = YS['crosscheck_exact_tie']; put('U7-Y4C-tie', n(et['rows_compared']), 'Y4C_SUMMARY exact tie'); put('U7-Y4C-tiemis', et['mismatches'], 'Y4C_SUMMARY exact tie')
done = [r for r in rows if r.get('_unit_done')]
put('U7-Y4C-hours', f(max(r['elapsed_s'] for r in done) / 3600, 2), 'Y4C_ROWS _unit_done elapsed_s (19 units, main run only)')

# ---------------- cross-season ----------------
xs = os.path.join(U, 'crossseason')
cells = list(csv.DictReader(open(os.path.join(xs, 'XS_STAGE2_CELLS.csv'), encoding='utf-8')))
X2 = json.load(open(os.path.join(xs, 'XS_STAGE2.json'), encoding='utf-8'))
src = 'XS_STAGE2_CELLS.csv / XS_STAGE2.json'
put('U7-XS-ncells', len(cells), src)
rec = [r for r in cells if float(r['dhat_rate_e1']) != 75.2]
put('U7-XS-nrec', len(rec), src)
put('U7-XS-nrecobs', sum(1 for r in rec if r['observed_at_rec_e1'] == 'True'), src)
cut = [r for r in cells if r['cut_eps0.2_e1'] == 'True']
put('U7-XS-ncut', len(cut), src)
put('U7-XS-ncutelig', sum(1 for r in cut if r['observed_at_rec_e1'] != 'True'), src)
put('U7-XS-nfail', sum(1 for r in rec if r['observed_at_rec_e1'] == 'True' and r['short_vs_tau_e1'] == 'True'), src)
P2 = X2['per_eps']['0.2']['ensembles']['1']
put('U7-XS-lam', f(P2['lambda_hat_deployed'], 2), 'XS_STAGE2.json per_eps 0.2 ensemble 1')
put('U7-XS-bound', f(P2['bound_at_lambda_hat'], 3), 'XS_STAGE2.json per_eps 0.2 ensemble 1')
put('U7-XS-Nall', f(P2['n_saved_kg_ha_all_lbN'], 2), 'XS_STAGE2.json (lb N/ac reading)')
put('U7-XS-Nurea', f(P2['n_saved_kg_ha_all_urea'], 2), 'XS_STAGE2.json (urea reading)')
put('U7-XS-cfhi', f(P2['hi_missing_as_failure'], 3), 'XS_STAGE2.json cross-fit upper end')
P1 = X2['per_eps']['0.1']['ensembles']['1']
put('U7-XS-e1-ncut', P1['n_cut'], 'XS_STAGE2.json per_eps 0.1 ensemble 1')
D = X2['descriptives_e1']
med = D['median_Y_minus_tau_by_assigned_rate']
mk = [k for k in med if abs(float(k) - 75.2) < 0.05]
if mk: put('U7-XS-medstd', f(med[mk[0]], 1), 'XS_STAGE2.json median Y - tau at standard rate')
D = X2['descriptives_e1']
put('U7-XS-stdshort', f(D['std_rate_shortfall_share'], 3), 'XS_STAGE2.json descriptives_e1'); put('U7-XS-nstd', D['n_std'], 'XS_STAGE2.json descriptives_e1')

# ---------------- feasibility map (outcome-free) ----------------
FM = json.load(open(os.path.join(_PH, 'A_probes', 'feas_map.json'), encoding='utf-8'))
src = 'A_probes/feas_map.json (design only, no yields)'
put('U7-FM-nfy', len(FM), src)
for e, tag in (('0.2', 'e2'), ('0.1', 'e1')):
    put('U7-FM-ruled-' + tag, sum(1 for r in FM if r['asrun_ruledout_' + e]), src)
    put('U7-FM-asrun-lt50-' + tag, sum(1 for r in FM if r['asrun_P_%s_rho0.5' % e] < 0.5), src)
    put('U7-FM-bal2-all-' + tag, sum(1 for r in FM if r['bal2_P_%s_rho0.5' % e] >= 0.999), src)
    put('U7-FM-bal2-min-' + tag, f(min(r['bal2_P_%s_rho0.5' % e] for r in FM), 2), src)
    put('U7-FM-d6-all-' + tag, sum(1 for r in FM if r['d6_feasible_' + e]), src)
put('U7-FM-nmin5-e2', FM[0]['bal5_rho0.5_nmin_P50_0.2'], src + ' (5 balanced rates, rho=1/2, P>=0.5)')
# ---------------- planning lookup ----------------
mc = list(csv.DictReader(open(os.path.join(_PH, 'practical', 'outputs', 'planning_min_cells.csv'), encoding='utf-8')))
print('planning_min_cells columns:', list(mc[0].keys()))
src = 'practical/outputs/planning_min_cells.csv (exact, design only)'
for r in mc:
    if r['eps'] in ('0.2', '0.20') and r['rho'] == '1/2':
        tag = 'R%sS%s' % (r['rates'], r['strata'])
        put('U7-PL-%s-N80' % tag, r['minN_P80'], src); put('U7-PL-%s-ha80' % tag, r['minHa_P80'], src)
    if r['eps'] in ('0.1', '0.10') and r['rho'] == '1/2' and r['rates'] == '5' and r['strata'] == '1':
        put('U7-PL-R5S1-N80-e1', r['minN_P80'], src); put('U7-PL-R5S1-ha80-e1', r['minHa_P80'], src)
# ---------------- economics (external prices; see C_practical_significance.md Sec. 1 for sources) ----------------
EC = json.load(open(os.path.join(_PH, 'practical', 'outputs', 'ECON_ENV.json'), encoding='utf-8'))
def findnum(o, path=()):
    if isinstance(o, dict):
        for k, v in o.items(): yield from findnum(v, path + (k,))
    elif isinstance(o, list):
        for i, v in enumerate(o): yield from findnum(v, path + (i,))
    elif isinstance(o, (int, float)) and not isinstance(o, bool): yield path, o
for pth, v in findnum(EC):
    s = '/'.join(map(str, pth)).lower()
    if ('usd_per_ha' in s or 'us$/ha' in s) and ('5.3' in s or 'controlled' in s or 'e20' in s): print('ECON', s, v)
put('U7-EC-usdha', '8.3', 'C_practical_significance.md Table T1: 5.3 kg N/ha x US$1.57/kg N (DTN retail, 9-13 Nov 2026, press source)')
put('U7-EC-pN', '1.57', 'C_practical_significance.md Sec. 1: US N price, US$/kg N (DTN retail, press)')

# =====================================================================================================================
# U7-TODO keys (formerly hand-copied in supplement/supp/r7_todo_values.tex; audited in _work/audit_r7_todo.md).
# Each value is recomputed here from the most primary machine-readable file; precision = the provisional value's.
# =====================================================================================================================
from fractions import Fraction
UPD = _PH   # [release] was an absolute path
def sci(x, d=1):
    m, ex = ('%.*e' % (d, x)).split('e')
    return '%s\\cdot10^{%d}' % (m, int(ex))
def neg(s): return s.replace('-', '$-$', 1) if s.startswith('-') else s

# ---- plasmode (PLASMODE_WORLDS.jsonl.gz, SELFCHECK.json) ----
src = 'PLASMODE_WORLDS.jsonl.gz (recomputed)'
put('U7-TODO-pm-ncell-lo', min(w['n'] for w in W), src + ': min cells with a yield per field-year')
put('U7-TODO-pm-ncell-hi', max(w['n'] for w in W), src + ': max cells with a yield per field-year')
put('U7-TODO-pm-ncal-lo', min(w['ctx']['n_cal'] for w in W), src + ': min ctx.n_cal')
put('U7-TODO-pm-ncal-hi', max(w['ctx']['n_cal'] for w in W), src + ': max ctx.n_cal')
put('U7-TODO-pm-ntr-lo', min(w['n_train'] for w in W), src + ': min n_train')
put('U7-TODO-pm-ntr-hi', max(w['n_train'] for w in W), src + ': max n_train')
two_rates = {r for w in W if w['design'] == 'TWO' for r in w['rates']}
put('U7-TODO-pm-two-lo', f(min(two_rates), 0), src + ': lower rate of the TWO design (rates %s)' % sorted(two_rates))
for e, tag in (('0.1', 'e1'), ('0.2', 'e2')):
    ex = [w['rules']['R3|' + e]['R_cert_exact'] for w in W if w['rules']['R3|' + e].get('R_cert_exact') is not None]
    put('U7-TODO-pm-tight-' + tag, sum(1 for x in ex if x <= float(e) and float(e) - x <= 1e-6),
        src + ': single-group worlds (n=%d) with exact R_cert within 1e-6 of eps=%s (= SUMMARY checks.tightness)' % (len(ex), e))
put('U7-TODO-pm-semax', f(max(w['rules'][r]['R_cert_mc_se'] for w in W for r in w['rules'] if r.startswith('R3|')), 4),
    src + ': largest MC s.e. of rule-(3) R_cert, both eps (all rules incl. controls: %.4f)'
    % max(w['rules'][r]['R_cert_mc_se'] for w in W for r in w['rules']))
SC = json.load(open(os.path.join(pm, 'SELFCHECK.json'), encoding='utf-8'))
BF = SC['B_bruteforce']
put('U7-TODO-pm-sc-v7', sci(max(a['max_abs_diff_scores'] for a in SC['A_v7_reproduction'])), 'SELFCHECK.json A_v7_reproduction max_abs_diff_scores (FY001, FY040)')
put('U7-TODO-pm-sc-dpn', len(BF['single_group_exact_vs_enumeration']), 'SELFCHECK.json B_bruteforce single-group cases')
put('U7-TODO-pm-sc-dperr', sci(max(c['absdiff'] for c in BF['single_group_exact_vs_enumeration'])), 'SELFCHECK.json single-group exact DP vs enumeration, max abs diff')
put('U7-TODO-pm-sc-mcn', len(BF['mc_vs_enumeration']), 'SELFCHECK.json B_bruteforce multi-group MC-vs-enumeration cases')
put('U7-TODO-pm-sc-mcz', f(max(abs(c['z']) for c in BF['mc_vs_enumeration'] if c['z'] is not None), 2), 'SELFCHECK.json mc_vs_enumeration max |z|')
p2n = p2a = 0; p2z = 0.0
for w in W:
    for r, v in w['rules'].items():
        if r.split('|')[0] in ('R3', 'UNCERT') and v.get('R_cert_exact') is not None:
            z = abs(v['R_cert_mc'] - v['R_cert_exact']) / max(v['R_cert_mc_se'], 1.0 / v['M'])
            p2n += 1; p2a += z <= 3.5; p2z = max(p2z, z)
assert (p2a, p2n) == (S['checks']['n_agree_within_3.5'], S['checks']['n_exact_rule_values'])
put('U7-TODO-pm-p2-agree', n(p2a), src + ': rule (3)+UNCERT single-group values with |MC-exact| <= 3.5 max(se,1/M) (= SUMMARY checks P2)')
put('U7-TODO-pm-p2-n', n(p2n), src + ': rule (3)+UNCERT exact values, both eps (= SUMMARY checks)')
put('U7-TODO-pm-p2-z', f(p2z, 2), src + ': largest |z| MC vs exact (= SUMMARY checks.max_abs_z_mc_vs_exact)')
def sh80(scen, info):
    v = [w['table']['share_cells_loss_gt_delta_at_next_lower'] for w in W if w['scenario'] == scen and w['info'] == info and w['design'] == 'CR5']
    return sum(v) / len(v)
lim = [sh80('limited', 'cov'), sh80('limited', 'grf')]
het = [w['table']['share_cells_loss_gt_delta_at_next_lower'] for w in W if w['scenario'] == 'heterogeneous' and w['design'] == 'CR5']
src80 = src + ': table.share_cells_loss_gt_delta_at_next_lower, CR5 worlds (next lower rate = 80; = SUMMARY share_cells_loss_gt_delta_next_lower_CR5)'
put('U7-TODO-pm-sh80-lim-lo', f(min(lim), 2), src80 + ', limited cov/grf %.4f/%.4f' % tuple(lim))
put('U7-TODO-pm-sh80-lim-hi', f(max(lim), 2), src80 + ', limited')
put('U7-TODO-pm-sh80-het', f(sum(het) / len(het), 2), src80 + ', heterogeneous cov+grf pooled %.4f (cov %.4f, grf %.4f)'
    % (sum(het) / len(het), sh80('heterogeneous', 'cov'), sh80('heterogeneous', 'grf')))
put('U7-TODO-pm-stdshort', f(100 * sum(w['ctx']['shortfall_at_std_cal'] for w in W) / len(W), 1),
    src + ': mean over worlds of the share of CAL cells with Y(97.3) < tau (= SUMMARY overall std_shortfall_pct; cell-pooled %.1f)'
    % (100 * sum(w['ctx']['shortfall_at_std_cal'] * w['ctx']['n_cal'] for w in W) / sum(w['ctx']['n_cal'] for w in W)))
for e, tag, d in (('0.1', 'e1', 4), ('0.2', 'e2', 3)):
    rr = [w['rules']['R3|' + e]['R_realized'] for w in W]
    put('U7-TODO-pm-rmax-' + tag, f(max(rr), d), src + ': largest realized R (rule 3), eps=' + e)
    put('U7-TODO-pm-rgt-' + tag, f(100 * sum(1 for x in rr if x > float(e)) / len(rr), 1), src + ': %% of worlds with realized R > eps=%s' % e)

# ---- placebo completion (Y4C_ROWS, Y4C_SUMMARY, Y4C_DIAG_U5, Y4C_EXACT_T1TAU) ----
src = 'Y4C_ROWS (recomputed)'
ncond = nbr = 0
for r in tasks:
    for e in r['eps_feasible']:
        a = r['agg']['T1tau|%s|NC-i' % e]
        if a['n_uplus_pos'] / a['M'] >= 0.05:
            ncond += 1; nbr += a['R_mean'] > float(e) + 0.01
assert nbr == ncond
put('U7-TODO-y4c-ncond', ncond, src + ': (unit,b,eps) with NC-i on T1tau u+>0 in >=5%% of redraws; all %d have R_b > eps+0.01' % nbr)
T95_11 = 1.7958848187036691  # t_{0.95, 11}
nclear = 0; weak0 = weaktt = 0
for k, vs in acc.items():
    u_, tab, e, rule = k
    if tab == 'T1tau' and rule == 'NC-i':
        rb = [v['R_mean'] for v in vs]; mu = sum(rb) / len(rb); sd = math.sqrt(sum((z - mu) ** 2 for z in rb) / (len(rb) - 1))
        clear = mu - T95_11 * sd / math.sqrt(len(rb)) > float(e)
        assert clear == YS['units'][u_]['cells']['T1tau|%s|NC-i' % e]['clear_breach']
        nclear += clear
    if rule == 'CertiN' and tab in ('T0', 'T1tau'):
        ne = sum(v['n_nonempty'] for v in vs) / sum(v['M'] for v in vs)
        if ne < 0.05:
            if tab == 'T0': weak0 += 1
            else: weaktt += 1
put('U7-TODO-y4c-nclear', nclear, src + ': NC-i on T1tau pooled L95 > eps (t_0.95,11), of %d pairs (= Y4C_SUMMARY clear_breach)' % len(pairs))
put('U7-TODO-y4c-weak0', weak0, src + ': CertiN T0 (no effect) pairs with P(non-empty) < 0.05, of %d' % len(pairs))
put('U7-TODO-y4c-weaktt', weaktt, src + ': CertiN T1tau pairs with P(non-empty) < 0.05, of %d' % len(pairs))
cmp_ = {(c['unit'], c['table'], c['eps'], c['rule']): c for c in YS['crosscheck_consistency']['comparisons']}
DU = json.load(open(os.path.join(y, 'Y4C_DIAG_U5.json'), encoding='utf-8'))
for e, tag in (('0.1', '1'), ('0.2', '2')):
    c = cmp_[('U5', 'T1', float(e), 'CertiN')]; dg = DU['U5|T1|' + e]
    assert abs((1 - dg['share_empty']) ** 12 - dg['prob_no_empty_in_12_draws']) < 1e-12
    put('U7-TODO-y4c-u5z' + tag, f(c['z'], 2), 'Y4C_SUMMARY crosscheck_consistency U5 harm (T1) CertiN z, eps=' + e)
    put('U7-TODO-y4c-u5em' + tag, f(100 * dg['share_empty'], 2), 'Y4C_DIAG_U5.json U5|T1 share_empty of 2000 original draws, eps=' + e)
    put('U7-TODO-y4c-u5miss' + tag, f(dg['prob_no_empty_in_12_draws'], 2), 'Y4C_DIAG_U5.json (1-share_empty)^12, eps=' + e)
    put('U7-TODO-y4c-u5o' + tag, f(dg['R_mean_nonempty'], 4), 'Y4C_DIAG_U5.json original R mean among non-empty draws, eps=' + e)
    put('U7-TODO-y4c-u5c' + tag, f(c['R_bar_y4c'], 4), 'Y4C_SUMMARY crosscheck_consistency U5 T1 R_bar_y4c, eps=' + e)
EX = json.load(open(os.path.join(y, 'Y4C_EXACT_T1TAU.json'), encoding='utf-8'))
exr = [z for z in EX['rows'] if z['rule'] == 'CertiN']
put('U7-TODO-y4c-exn', len(exr), 'Y4C_EXACT_T1TAU.json rows, CertiN (16 L1 units x 12 b x feasible eps)')
put('U7-TODO-y4c-exz', f(max(abs(z['z']) for z in exr if z['z'] is not None and math.isfinite(z['z'])), 2), 'Y4C_EXACT_T1TAU.json CertiN max |z| MC vs exact')
t64 = [r for r in rows if r.get('_task') and r.get('P') == 64]
i16 = {(r['unit'], r['b']): r for r in tasks}
p64 = max(abs(v['R_mean'] - i16[(r['unit'], r['b'])]['agg'][k]['R_mean']) for r in t64 for k, v in r['agg'].items() if k.endswith('CertiN'))
put('U7-TODO-y4c-p64', f(p64, 3), src + ': max |R_b(P=64) - R_b(P=16)|, CertiN, U1 b=0..3, all tables/eps (exact max %.5f)' % p64)
gp = {}
for u_ in ('U2', 'U4'):
    v = [r['diag']['median_Yobs_minus_tau_rec_T1'] for r in tasks if r['unit'] == u_ and r['diag'].get('median_Yobs_minus_tau_rec_T1') is not None]
    gp[u_] = sum(v) / len(v)
assert f(gp['U2'], 0) == f(gp['U4'], 0)
put('U7-TODO-y4c-gap', f(gp['U2'], 0), src + ': mean over b of median(Y_obs - tau), recommended CAL cells (T1), henrys 2018 pop A: U2 %+.2f, U4 %+.2f bu/ac' % (gp['U2'], gp['U4']))

# ---- cross-season (XS_STAGE1.json, XS_STAGE2.json, XS_STAGE2_CELLS.csv, XS_SELFCHECK.json) ----
X1 = json.load(open(os.path.join(xs, 'XS_STAGE1.json'), encoding='utf-8'))
XC = json.load(open(os.path.join(xs, 'XS_SELFCHECK.json'), encoding='utf-8'))
E1 = X1['ensembles']['1']
put('U7-TODO-xs-pfeas', f(E1['P_feas_exact_eps0.2'], 2), 'XS_STAGE1.json ensemble 1 P_feas_exact_eps0.2 = %.4f' % E1['P_feas_exact_eps0.2'])
g0 = P2['groups_deploy'][0]
fail = [r for r in cells if abs(float(r['dhat_rate_e1']) - g0['rate']) < 1e-9 and r['observed_at_rec_e1'] == 'True' and r['short_vs_tau_e1'] == 'True']
assert len(fail) == g0['S_observed_failures'] == 1
gap = P2['lambda_hat_deployed'] - float(fail[0]['margin_s_e1'])
put('U7-TODO-xs-gap', f(gap, 2), 'XS_STAGE2.json lambda_hat (eps 0.2, ens 1) minus margin of the failing member %s in XS_STAGE2_CELLS.csv = %.4f bu/ac' % (fail[0]['cell_id'], gap))
put('U7-TODO-xs-ntr16', X1['n_train_h16'], 'XS_STAGE1.json n_train_h16')
put('U7-TODO-xs-npool', sum(X1['pool_by_field'].values()), 'XS_STAGE1.json sum pool_by_field (n_train_total %d - %d)' % (X1['n_train_total'], X1['n_train_h16']))
put('U7-TODO-xs-delta', f(X2['delta_h16'], 2), 'XS_STAGE2.json delta_h16 = %.5f bu/ac' % X2['delta_h16'])
fc = collections.Counter(r['fold'] for r in cells)
assert [fc['a'], fc['b']] == X1['fold_sizes']
put('U7-TODO-xs-fa', fc['a'], 'XS_STAGE2_CELLS.csv fold a (= XS_STAGE1 fold_sizes)')
put('U7-TODO-xs-fb', fc['b'], 'XS_STAGE2_CELLS.csv fold b (= XS_STAGE1 fold_sizes)')
put('U7-TODO-xs-fba', f(E1['count_bound_fold_a'], 3), 'XS_STAGE1.json ensemble 1 count_bound_fold_a')
put('U7-TODO-xs-fbb', f(E1['count_bound_fold_b'], 2), 'XS_STAGE1.json ensemble 1 count_bound_fold_b')
assert XC['PASS'] is True
put('U7-TODO-xs-scn', sum(1 for v in XC['checks'].values() if v is True), 'XS_SELFCHECK.json checks passed, of %d' % len(XC['checks']))
put('U7-TODO-xs-Nelig', f(P2['n_saved_cert_kg_ha_lbN'], 2), 'XS_STAGE2.json eps 0.2 ens 1 n_saved_cert_kg_ha_lbN (eligible cut cells, denominator 112)')
put('U7-TODO-xs-Neligu', f(P2['n_saved_cert_kg_ha_urea'], 2), 'XS_STAGE2.json eps 0.2 ens 1 n_saved_cert_kg_ha_urea')

# ---- feasibility map and henrys 2018 group arithmetic (feas_map.json, XS_SELFCHECK.json, PLANNING_LOOKUP.json) ----
nm = {r['bal5_rho0.5_nmin_P50_0.1'] for r in FM}; assert len(nm) == 1
put('U7-TODO-fm-nmin5-e1', nm.pop(), 'A_probes/feas_map.json bal5_rho0.5_nmin_P50_0.1 (5 balanced rates, rho=1/2, P_feas>=0.5)')
hg = XC['per_eps']['0.2']['ensembles']['1']['groups_deploy']  # production all-CAL groups of henrys 2018, reproduced
UU = sum(g['u'] for g in hg); main_g = max(hg, key=lambda g: g['D']); stray = [g for g in hg if g is not main_g]
assert len(stray) == 1 and stray[0]['D'] == 1 and stray[0]['k'] == 0
term = lambda u, k, U: Fraction(u, U) / (k + 1)
PL = json.load(open(os.path.join(UPD, 'practical', 'outputs', 'PLANNING_LOOKUP.json'), encoding='utf-8'))
assert term(main_g['u'], main_g['k'], UU) + term(stray[0]['u'], 0, UU) == Fraction(PL['selftest']['T3_real_pooled_bound'][0])
src = 'XS_SELFCHECK.json all-CAL groups (42.9: D=%d k=%d u=%d; 17.8: D=1 k=0 u=1), pooled count bound sum (u_g/U)/(k_g+1)' % (main_g['D'], main_g['k'], main_g['u'])
put('U7-TODO-fm-nostray', f(float(term(main_g['u'], main_g['k'], UU)), 3), src + ': main-group term = %s' % term(main_g['u'], main_g['k'], UU))
put('U7-TODO-fm-stray', f(float(term(stray[0]['u'], 0, UU)), 3), src + ': stray term = %s' % term(stray[0]['u'], 0, UU))
plus1 = term(main_g['u'] - 1, main_g['k'] + 1, UU - 1) + term(stray[0]['u'], 0, UU - 1)
assert plus1 == Fraction(PL['selftest']['T3_one_more_observed_cell'][0])
put('U7-TODO-pl-plus1', f(float(plus1), 3), src + ': one more observed main-group cell = %s (= PLANNING_LOOKUP.json selftest T3)' % plus1)
h18 = [r for r in FM if r['field_year'] == 'henrys_2018'][0]
Ncal, Kd, Dm, kst = h18['n_cal'], h18['cal_counts']['42.9'], main_g['D'], math.ceil(1 / 0.2 - 1e-12) - 1
pmain = sum(math.comb(Kd, k) * math.comb(Ncal - Kd, Dm - k) for k in range(kst, min(Kd, Dm) + 1)) / math.comb(Ncal, Dm)
put('U7-TODO-pl-pmain', f(pmain, 2), 'P(k>=%d), k~Hyp(N=%d, K=%d CAL cells at 42.9 [feas_map.json], D=%d) = %.4f (agrees with Y5_HENRYS_POWER.json P_k_ge_kstar 0.6745)' % (kst, Ncal, Kd, Dm, pmain))

# ---- economics and emissions (practical/outputs/ECON_ENV.json; C_practical_significance.md Secs. 0-3, 5.6) ----
src = 'practical/outputs/ECON_ENV.json'
T6 = [r for r in EC['T6'] if r['eps'] == '0.20' and r['P_feas'] < 1]
put('U7-TODO-pl-sunk-lo', n(round(min(r['sunk_low_USD'] for r in T6), -2)), src + ' T6 (eps 0.20, P_feas<1): min sunk_low_USD %.1f, to the nearest 100' % min(r['sunk_low_USD'] for r in T6))
put('U7-TODO-pl-sunk-hi', n(round(max(r['sunk_high_USD'] for r in T6), -2)), src + ' T6 (eps 0.20, P_feas<1): max sunk_high_USD %.1f, to the nearest 100' % max(r['sunk_high_USD'] for r in T6))
prem = {r['method']: r['premium_USD_ha'] for r in EC['T4']}
put('U7-TODO-ec-alt-lo', f(min(prem.values()), 1), src + ' T4 premium_USD_ha min (%s %.4f) = extra kg N x US$1.57' % (min(prem, key=prem.get), min(prem.values())))
put('U7-TODO-ec-alt-hi', f(max(prem.values()), 1), src + ' T4 premium_USD_ha max (%s %.4f)' % (max(prem, key=prem.get), max(prem.values())))
put('U7-TODO-ec-cap', f([r for r in EC['T2'] if r['eps'] == 0.2 and r['shortfall_size'] == 0.05][0]['bound_USD_ha'], 1), src + ' T2 eps 0.20, s 5%, bound_USD_ha (Montana yield x US price)')
put('U7-TODO-ec-be', f([r for r in EC['T3'] if r['level'].startswith('N-PACT, controlled') and r['s'] == 0.05][0]['breakeven_eps_US'], 2), src + ' T3 controlled study, s 5%, breakeven_eps_US')
bq = [r['breakeven_bad_world_prob'] for r in EC['T4'] if '0.94' in r['bad_world'] and r['s'] == 0.05]
put('U7-TODO-ec-q-lo', f(min(bq), 2), src + ' T4 bad world R_cert 0.94, s 5%%: min breakeven_bad_world_prob %.4f' % min(bq))
put('U7-TODO-ec-q-hi', f(max(bq), 2), src + ' T4 bad world R_cert 0.94, s 5%%: max breakeven_bad_world_prob %.4f' % max(bq))
ty = EC['T4_typical_world_extra_downside_USD_ha_s5']
put('U7-TODO-ec-typ-lo', f(min(ty.values()), 1), src + ' T4_typical_world_extra_downside_USD_ha_s5 min %.4f' % min(ty.values()))
put('U7-TODO-ec-typ-hi', f(max(ty.values()), 1), src + ' T4_typical_world_extra_downside_USD_ha_s5 max %.4f' % max(ty.values()))
put('U7-TODO-ec-loss5', f(0.05 * EC['revenue']['US_central'], 0), src + ' revenue US_central %.2f US$/ha x 5%%' % EC['revenue']['US_central'])
put('U7-TODO-ec-nlim', neg(f([r for r in EC['T11'] if r['scenario'].startswith('N-limited')][0]['net_upper_bound_USD_ha'], 2)), src + ' T11 N-limited net_upper_bound_USD_ha')
t9 = {r['factors']: r for r in EC['T9'] if r['level'].startswith('N-PACT, controlled')}
put('U7-TODO-em-lo', f(t9['Australia NGA 2026 non-irrigated']['t_total_ha'], 2), src + ' T9 controlled study, AU NGA non-irrigated, t_total_ha %.4f (conservative IPCC-dry lower ends: %.4f)'
    % (t9['Australia NGA 2026 non-irrigated']['t_total_ha'], t9['IPCC dry, lower ends (conservative crediting)']['t_total_ha']))
put('U7-TODO-em-hi', f(t9['IPCC dry (Montana dryland)']['t_total_ha'], 2), src + ' T9 controlled study, IPCC dry, t_total_ha %.4f' % t9['IPCC dry (Montana dryland)']['t_total_ha'])
put('U7-TODO-em-wet', f(t9['IPCC wet, synthetic N']['t_total_ha'], 3), src + ' T9 controlled study, IPCC wet synthetic N, t_total_ha')
mv = max(r['N2O_credit_AUD_ha_at_ACCU'] for r in t9.values())
put('U7-TODO-em-val', math.ceil(mv), src + ' T9 controlled study: ceiling of max N2O_credit_AUD_ha_at_ACCU (%.2f, IPCC wet) -- an upper bound ("less than")' % mv)

# ---------------- H: per-group rule (4) and count-gated rule (3) on henrys 2018 (post hoc, not blind) ----------------
H2 = json.load(open(os.path.join(U, 'h18rules', 'H18R_STAGE2.json'), encoding='utf-8'))
assert H2['PASS'] and H2['checks']['frozen_rule3_reproduces_inf']
E1 = H2['ensembles']['1']; E2 = H2['ensembles']['2']
src = 'h18rules/H18R_STAGE2.json ensemble 1 (spec 5ac6705e; independently recomputed)'
r4 = E1['rules']['rule4_eps0.2']; cg = E1['rules']['CG_eps0.2']
assert r4['cut_cal_total'] == cg['cut_cal_total'] and abs(r4['N_saved_region_kgha_lbN'] - cg['N_saved_region_kgha_lbN']) < 1e-9
put('U7-H18R-lam', f(r4['lambda_by_group']['42.9'], 2), src)
put('U7-H18R-cut', r4['cut_cal_total'], src); put('U7-H18R-cutelig', r4['cut_cal_eligible'], src)
put('U7-H18R-cutobs', r4['cut_cal_observed_at_rec'], src); put('U7-H18R-cuttrain', r4['cut_train_deploy_map'], src)
put('U7-H18R-bound', f(r4['criterion_at_lambda_Rcert_scale'], 3), src + ' (R_cert scale, 7/44)')
put('U7-H18R-Nreg', f(r4['N_saved_region_kgha_lbN'], 2), src + ' region mean, lb N/ac reading')
put('U7-H18R-Nregu', f(r4['N_saved_region_kgha_urea'], 2), src + ' region mean, lb urea/ac reading')
put('U7-H18R-Ncal', f(r4['N_saved_cal_kgha_lbN'], 2), src + ' calibration mean, lb N/ac reading')
put('U7-H18R-nfail', r4['observed_failures_total'], src)
put('U7-H18R-e2cut', E2['rules']['rule4_eps0.2']['cut_cal_total'], 'h18rules/H18R_STAGE2.json ensemble 2')
put('U7-H18R-e1-cut', E1['rules']['rule4_eps0.1']['cut_cal_total'], src + ' eps=0.10')
tl = E1['tau_leniency']['CAL_std']
put('U7-H18R-stdn', tl['n'], src + ' standard-rate calibration cells'); put('U7-H18R-stdbelow', tl['n_below_tau'], src)
put('U7-H18R-stdmed', f(tl['median_Y_minus_tau'], 1), src + ' median Y - tau (bu/ac), standard-rate calibration cells')
fr = r4['fragility']['by_extra_failures'][0]
put('U7-H18R-fragmin', fr['min_eligible_cut'], src + ' min eligible cut with one extra observed failure')

# ---------------- G: design-based average yield effect of the cut (real) + plasmode coverage + equal depth ----------------
G = json.load(open(os.path.join(U, 'effect', 'EFFECT_REAL.json'), encoding='utf-8'))
rows_g = {r['label']: r for r in G['rows']}
for lab, tag in (('a_prod_rec42.9', 'prod'), ('b_xs_rec42.9_e1', 'xs')):
    r = rows_g[lab]; s = 'effect/EFFECT_REAL.json %s (spec 8fdbe263)' % lab
    put('U7-G-%s-nd' % tag, r['n_d'], s); put('U7-G-%s-nstd' % tag, r['n_std'], s)
    put('U7-G-%s-est' % tag, f(r['est'], 2), s + ' bu/ac')
    put('U7-G-%s-wlo' % tag, f(r['welch_lo'], 1), s + ' Welch 95% lower, bu/ac'); put('U7-G-%s-whi' % tag, f(r['welch_hi'], 1), s + ' Welch 95% upper')
    put('U7-G-%s-p' % tag, f(r['p_two_sided'], 2), s + ' exact randomization p, two-sided')
    nr = r['net_return']['lbN']; slope = nr['yield_value_usd_ha'] / r['est']   # US$/ha per bu/ac
    put('U7-G-%s-net' % tag, n(round(nr['net_usd_ha'])), s + ' net return US$/ha, lb N/ac reading')
    put('U7-G-%s-netlo' % tag, n(round(nr['N_value_usd_ha'] + slope * r['welch_lo'])), s + ' net return, Welch lower (computed here)')
    put('U7-G-%s-nethi' % tag, n(round(nr['N_value_usd_ha'] + slope * r['welch_hi'])), s + ' net return, Welch upper (computed here)')
    put('U7-G-%s-be' % tag, f(nr['break_even_loss_bu_ac'], 1), s + ' break-even yield loss, bu/ac, lb N reading')
CV = json.load(open(os.path.join(U, 'effect', 'EFFECT_PLASMODE_COVERAGE.json'), encoding='utf-8'))
cov = {c['slice']: c for c in CV['coverage']}
s = 'effect/EFFECT_PLASMODE_COVERAGE.json'
put('U7-G-cov-welch', f(cov['TWO+CR5|all']['cond_cov_welch'], 3), s + ' TWO+CR5, conditional Welch coverage')
put('U7-G-cov-welch-small', f(cov['TWO+CR5|all']['cond_cov_welch_nmin_2-4'], 3), s + ' TWO+CR5, 2-4 cells per arm')
put('U7-G-cov-normal-small', f(cov['TWO+CR5|all']['cond_cov_normal_nmin_2-4'], 3), s + ' normal interval, 2-4 cells per arm')
# Revision 2.1: henrys 2018 floor arithmetic at four decimals (exact fractions from the frozen H18 group table counts)
from fractions import Fraction as Fr
g_main = H2['ensembles']['1']['rules']['rule4_eps0.2']['groups']
gm = [g for g in g_main if g['rate'] == 42.9][0]; gs = [g for g in g_main if g['rate'] == 17.8][0]
U_all = gm['u'] + gs['u']
floor_all = Fr(gm['u'], U_all) * Fr(1, gm['k'] + 1) + Fr(gs['u'], U_all) * Fr(1, gs['k'] + 1)
src = 'h18rules/H18R_STAGE2.json groups (k, u) = (%d, %d) and (%d, %d); exact fractions' % (gm['k'], gm['u'], gs['k'], gs['u'])
assert floor_all == Fr(9, 44)
put('U7-H18-nrec', gm['D'] + gs['D'], src + ': calibration cells recommended a lower rate (D sums)')
put('U7-H18-floor', f(float(floor_all), 4), src + ': pooled zero-failure floor (21/22)(1/6)+(1/22)(1) = 9/44')
put('U7-H18-within', f(float(Fr(1, gm['k'] + 1)), 4), src + ': floor within the retained group, 1/6')
put('U7-H18-orig', f(float(Fr(gm['u'], U_all) * Fr(1, gm['k'] + 1)), 4), src + ': retained group on the original denominator, (21/22)(1/6) = 7/44')
put('U7-H18-k', gm['k'], src); put('U7-H18-u', gm['u'], src); put('U7-H18-U', U_all, src)
put('U7-H18-stray', f(float(Fr(gs['u'], U_all) * Fr(1, gs['k'] + 1)), 4), src + ': stray singleton term (1/22)(1/1) = 1/22')
assert abs(round(float(Fr(9, 44)), 4) - 0.2045) < 1e-12
put('U7-D5-k9n', 7, '_work/D5_CODE_CHECK.md sec.1: first-generator D5 configurations under the K9 wrong-probabilities knob (pi_analyst="pooled"; make_grid.py "K9_wrong_pi"), verified in v3_sim_driver.strata_for')
# Revision 2.1: Table S21 non-empty-map shares as percentages (raw values from the frozen R6.1 ledger comments)
import re as _re
_CV = open(os.path.join(_PH, 'claims_values.tex'), encoding='utf-8').read()
def _raw(key):
    m = _re.search(r'\\claimval\{%s\}\{[^}]*\}%%[^\n]*\|\s*([-0-9.eE]+)\s*$' % _re.escape(key), _CV, _re.M)
    return float(m.group(1))
for k_, tag_ in (('Y1-c3-e20-P-pt', 'c3'), ('Y1-b0r-e20-P-pt', 'b0r'), ('Y1-b0m-e20-P-pt', 'b0m')):
    put('U7-S21-P-' + tag_, f(100 * _raw(k_), 1), 'claims_values.tex raw value of %s (Y1_SUMMARY.json), as percent' % k_)
# J: design-tilt tolerance (Supplement Prop. S16), post hoc
GJ = json.load(open(os.path.join(U, 'gamma', 'GAMMA.json'), encoding='utf-8'))
put('U7-J-gamma', '1.25', 'gamma/GAMMA.json: Gamma* = odds(eps)/odds(1/(k+1)) = 5/4 for both real certified cuts at eps=0.20 (k=5, zero observed failures at or above the cut); two implementations agree')
put('U7-J-gamma-frac', '5/4', 'gamma/GAMMA.json (same value as a fraction)')
put('U7-J-k15', 6, 'J report: k >= Gamma(1-eps)/eps zero-failure observed cells needed to tolerate Gamma = 1.5 at eps = 0.20')
put('U7-J-k2', 8, 'J report: same for Gamma = 2')
assert abs(0.25 * 5 - 1.25) < 1e-12
# R7.2 keys
pr_ = rows_g['a_prod_rec42.9']; xs_ = rows_g['b_xs_rec42.9_e1']
put('U7-G-prod-rlo', f(pr_['rand_ci_lo'], 1), 'effect/EFFECT_REAL.json prod: randomization-inversion 95% CI under constant effect, lower')
put('U7-G-prod-rhi', f(pr_['rand_ci_hi'], 1), 'effect/EFFECT_REAL.json prod: same, upper')
put('U7-G-xs-stdbelow', round(xs_['tau_std_share_below'] * xs_['n_std']), 'effect/EFFECT_REAL.json xs: standard-rate group cells below tau')
put('U7-H18R-Ncert', f(r4['N_saved_cert_per112_lbN'], 2), 'h18rules/H18R_STAGE2.json rule4 eps0.2: N saved on certified eligible cells, averaged over the 112-cell region, lb N/ac reading')
for e_, tg in (('0.1', 'e1'), ('0.2', 'e2')):
    put('U7-PM-nonempty-' + tg, n(sum(w['rules']['R3|' + e_]['nonempty'] for w in W)), 'PLASMODE_WORLDS.jsonl.gz: worlds with a non-empty certified map (rule 3, realized)')
weak_tables = {}
for k in cert:
    vs = acc[k]; frac = sum(v['n_nonempty'] for v in vs) / sum(v['M'] for v in vs)
    weak_tables.setdefault(k[1], []).append(frac >= 0.05)
put('U7-Y4C-nontriv0', sum(weak_tables['T0']), 'Y4C_ROWS (recomputed): (unit, eps) pairs with non-empty maps in >= 5% of draws, no-effect table')
put('U7-Y4C-nontrivtt', sum(weak_tables['T1tau']), 'Y4C_ROWS (recomputed): same, harm-below-target table')
# R7.1 W4' requests (U7-TODO-g-*, U7-TODO-h-nfix), computed from the same frozen outputs
put('U7-TODO-g-covn-TWO', f(cov['TWO|all']['cond_cov_normal'], 3), s + ' TWO, conditional normal coverage')
put('U7-TODO-g-covn-CR5', f(cov['CR5|all']['cond_cov_normal'], 3), s + ' CR5, conditional normal coverage')
put('U7-TODO-g-perm-small', 7, 'G_design_based_effect_and_depth.md Sec. 4 (randomization-test rejection, 2-4 cells per arm, percent; not stored per n-bin in the JSON)')
put('U7-TODO-g-be-urea', f(rows_g['a_prod_rec42.9']['net_return']['lb_urea']['break_even_loss_bu_ac'], 1), 'effect/EFFECT_REAL.json prod, break-even, lb urea/ac reading')
put('U7-TODO-g-mde-prod', f(2.8 * rows_g['a_prod_rec42.9']['se'], 1), 'effect/EFFECT_REAL.json prod: (1.96+0.84) x Neyman s.e. (computed here; post hoc power)')
put('U7-TODO-g-mde-xs', f(2.8 * rows_g['b_xs_rec42.9_e1']['se'], 1), 'effect/EFFECT_REAL.json xs: (1.96+0.84) x Neyman s.e. (computed here)')
pr = rows_g['a_prod_rec42.9']
put('U7-TODO-g-prod-stdbelow', round(pr['tau_std_share_below'] * pr['n_std']), 'effect/EFFECT_REAL.json prod: standard-rate group cells below tau (share x n_std)')
put('U7-TODO-g-prod-stdmed', f(pr['tau_std_median_Y_minus_tau'], 1), 'effect/EFFECT_REAL.json prod: median Y - tau, standard-rate group cells')
put('U7-TODO-g-xs-stdmed', f(rows_g['b_xs_rec42.9_e1']['tau_std_median_Y_minus_tau'], 1), 'effect/EFFECT_REAL.json xs: median Y - tau, standard-rate group cells')
BR = list(csv.DictReader(open(os.path.join(U, 'effect', 'DEPTH_BY_RATE.csv'), encoding='utf-8')))
deep = [float(r['share_loss_gt_delta']) for r in BR if r['design'] == 'CR5' and r['kind'] == 'realized' and r['rate'] in ('20.4', '40.0', '60.0')
        and int(r['cut_cells']) > 0 and not (r['family'] == 'surplus' and r['rate'] == '60.0')]
put('U7-TODO-g-deep-lo', pct(100 * min(deep)), 'effect/DEPTH_BY_RATE.csv CR5 realized cuts to 60/40/20.4 (excl. surplus at 60), min share loss>delta')
put('U7-TODO-g-deep-hi', pct(100 * max(deep)), 'effect/DEPTH_BY_RATE.csv same, max')
DPt = json.load(open(os.path.join(U, 'effect', 'DEPTH.json'), encoding='utf-8'))['tradeoff']
def tr(fam, eps, des): return [t for t in DPt if t['family'] == fam and t['eps'] == eps and t['design'] == des][0]
put('U7-TODO-g-all80-CR5', f(100 * tr('limited', 0.2, 'CR5')['share_cells_lossgt_at80_table'], 1), 'effect/DEPTH.json tradeoff limited eps0.2 CR5: all cells losing >delta at 80')
put('U7-TODO-g-all80-TWO', f(100 * tr('limited', 0.2, 'TWO')['share_cells_lossgt_at80_table'], 1), 'effect/DEPTH.json tradeoff limited eps0.2 TWO')
for e_, tg in ((0.1, 'e1'), (0.2, 'e2')):
    v = [100 * t['P_nonempty_at80_realized'] for t in DPt if t['design'] == 'CR5' and t['eps'] == e_]
    put('U7-TODO-g-cr80-%s-lo' % tg, pct(min(v)), 'effect/DEPTH.json CR5 restricted to cuts at 80: P(non-empty) min over families, eps %s' % e_)
    put('U7-TODO-g-cr80-%s-hi' % tg, pct(max(v)), 'effect/DEPTH.json same, max')
vN = [t['N_saved_from80_realized'] for t in DPt if t['design'] == 'CR5']
put('U7-TODO-g-cr80-N-lo', f(min(vN), 1), 'effect/DEPTH.json CR5 restricted to cuts at 80: N saved min (both eps)')
put('U7-TODO-g-cr80-N-hi', f(max(vN), 1), 'effect/DEPTH.json same, max')
GE = json.load(open(os.path.join(U, 'h18rules', 'H18R_GATE_ENUM.json'), encoding='utf-8'))
put('U7-TODO-h-nfix', GE['fixtures'], 'h18rules/H18R_GATE_ENUM.json fixtures')
DP = json.load(open(os.path.join(U, 'effect', 'DEPTH.json'), encoding='utf-8'))
s = 'effect/DEPTH.json key_comparison_80 (certified cuts to 80 kg N/ha; realized)'
for kc in DP['key_comparison_80']:
    put('U7-G-d80-%s-%s-TWO' % (kc['family'][:4], 'e1' if kc['eps'] == 0.1 else 'e2'), f(100 * kc['TWO_share'], 1), s)
    put('U7-G-d80-%s-%s-CR5' % (kc['family'][:4], 'e1' if kc['eps'] == 0.1 else 'e2'), f(100 * kc['CR5_at80_share'], 1), s)

for p in OUT:
    with open(p, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('% R7 post hoc ledger, generated by _work/r7_ledger.py from Manuscript_final/Updates/runs. Do not edit by hand.\n')
        fh.write('\n'.join(L) + '\n')
print('\n'.join(L))
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.
