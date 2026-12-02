"""Fig. FeasMap: outcome-free probability that a zero-failure certificate is possible (P_feas, rho = 1/2)
on the 9 real field-years: as-run design vs a balanced two-rate layout of the same size, plus, for henrys 2018,
the value under the learner's actual recommendation groups (one stray singleton group).
Sources: Manuscript_final/Updates/A_probes/feas_map.json (design only; no yields read);
henrys 2018 actual groups: ledger keys Y5-Pfeas-all-e20 / -e10 (raw values read from claims_values.tex comments).
Usage: python -I -B fig_feasmap.py <feas_map.json> <claims_values.tex> <out.pdf>"""
import json, re, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

F = json.load(open(sys.argv[1], encoding='utf-8'))
CV = open(sys.argv[2], encoding='utf-8').read()
def raw(key):
    m = re.search(r'\\claimval\{%s\}\{[^}]*\}%%[^\n]*\|\s*([-0-9.eE]+)\s*$' % re.escape(key), CV, re.M)
    return float(m.group(1))
actual = {'0.2': raw('Y5-Pfeas-all-e20'), '0.1': raw('Y5-Pfeas-all-e10')}
names = [r['field_year'].replace('_', ' ') for r in F]
iH18 = [r['field_year'] for r in F].index('henrys_2018')
BLUE, ORANGE, INK, INK2, GRID = '#257de0', '#f47230', '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.family': 'serif', 'font.size': 7.5, 'axes.edgecolor': INK2, 'axes.linewidth': 0.6,
                     'xtick.color': INK2, 'ytick.color': INK, 'pdf.fonttype': 42})
fig, axes = plt.subplots(1, 2, figsize=(3.45, 2.6), sharey=True)
for ax, (e, title) in zip(axes, (('0.2', r'$\varepsilon=0.20$'), ('0.1', r'$\varepsilon=0.10$'))):
    y = list(range(len(F)))[::-1]
    asrun = [0.0 if r['asrun_ruledout_' + e] else r['asrun_P_%s_rho0.5' % e] for r in F]
    two = [r['bal2_P_%s_rho0.5' % e] for r in F]
    for yi, a, b in zip(y, asrun, two):
        ax.plot([a, b], [yi + 0.17, yi - 0.17], color=GRID, lw=1.6, zorder=1, solid_capstyle='round')
    ya = [v + 0.17 for v in y]; yb = [v - 0.17 for v in y]
    ax.scatter(asrun, ya, s=26, marker='o', color=BLUE, edgecolor='white', linewidth=0.8, zorder=3, label='as run (convention)')
    ax.scatter(two, yb, s=30, marker='D', color=ORANGE, edgecolor='white', linewidth=0.8, zorder=4, label='two rates')
    yh = y[iH18] + 0.17
    ax.plot([asrun[iH18], actual[e]], [yh, yh], color=INK2, lw=0.7, ls=(0, (2, 1.5)), zorder=2)
    ax.scatter([actual[e]], [yh], s=30, marker='o', facecolor='white', edgecolor=INK, linewidth=1.0, zorder=5,
               label='henrys 2018, actual groups')
    ax.set_xlim(-0.05, 1.05); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(['0', '0.5', '1'])
    ax.set_title(title, fontsize=8, color=INK, pad=3)
    ax.grid(axis='x', color=GRID, lw=0.5); ax.set_axisbelow(True)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.tick_params(length=2, width=0.5)
axes[0].set_yticks(list(range(len(F)))[::-1]); axes[0].set_yticklabels(names)
fig.supxlabel(r'$P_{\rm feas}$ (outcome-free; half of calibration cells recommended a cut)', fontsize=7, color=INK2, y=0.03)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=2, frameon=False, fontsize=6.5, bbox_to_anchor=(0.58, 1.01), handletextpad=0.2, columnspacing=0.8)
fig.tight_layout(rect=(0, 0.035, 1, 0.86), w_pad=0.6)
fig.savefig(sys.argv[3])
print('wrote', sys.argv[3], 'henrys2018 actual', actual)
