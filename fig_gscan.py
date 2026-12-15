"""Figure: lowest BS eigenvalue lambda vs annihilation strength g (A^(j) -> g A^(j)), data from gscan.py (gscan.json)."""
import sys, json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gscan.json')))
ink, ink2 = '#191919', '#666666'
spec = [('8', r'$\mathbf{8}$', '#257de0', '-', 'o'), ('10', r'$\mathbf{10}$', '#f47230', '--', 's'),
        ('1', r'$\mathbf{1}$', '#00b894', '-.', '^'),
        ('Nf2 I=1/2', r'$N_f=2$, $I=1/2$', '#ee7fac', '-', 'D'), ('Nf2 I=3/2', r'$N_f=2$, $I=3/2$', '#008a17', ':', 'v')]
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9, 'axes.linewidth': 0.6})
fig, ax = plt.subplots(figsize=(4.6, 3.0))
ax.axvline(1.0, color=ink2, lw=0.8); ax.text(1.01, 0.235, 'physical, $g=1$', fontsize=8, color=ink2, va='top')
ax.axvline(2/3, color=ink2, lw=0.8, ls=':'); ax.text(0.675, 0.235, '$N_f=3$ at two-flavor\nstrength, $g=2/3$', fontsize=8, color=ink2, va='top')
for key, lab, col, ls, mk in spec:
    r = d[key]; g = [x for x, l in zip(r['g'], r['lam']) if l < 0]; l = [-x for x in r['lam'] if x < 0]
    g = [r['gc']] + g; l = [0.0] + l
    ax.plot(g, l, color=col, ls=ls, lw=1.6, label=lab)
    ax.plot([r['gc']], [0], marker=mk, color=col, ms=6, mec='white', mew=0.6, zorder=3, clip_on=False)
ax.set_xlim(0.6, 1.5); ax.set_ylim(0, None)
ax.set_xlabel(r'annihilation strength $g$  ($\mathcal{A}^{(j)}\to g\,\mathcal{A}^{(j)}$)')
ax.set_ylabel(r'$-\lambda_{\min}=2\epsilon/\kappa^2$')
ax.grid(axis='y', lw=0.4, color='#dddddd')
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=8, loc='center left', bbox_to_anchor=(0.12, 0.55))
out = sys.argv[1] if len(sys.argv) > 1 else 'fig_gscan.pdf'
fig.tight_layout(); fig.savefig(out); fig.savefig(out.replace('.pdf', '.png'), dpi=200); print('wrote', out)
