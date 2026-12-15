"""Figure for broken SU(3)_f (Paper I, Sec. 5): critical splitting per sector vs kappa.
Data: output of crit3.py (expected_output/crit3.txt); delta_crit = ln(kappa/kappa_s) upper bound
of the bisection, Delta_crit = 2 delta_crit / kappa^2.  Theta+ never binds (not shown)."""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

kap = [0.1, 0.2, 0.3]
dcrit = {  # ln(kappa/kappa_s) at which the last bound state disappears (crit3.py)
    r'$N$':       [4.38e-3, 1.68e-2, 3.39e-2],
    r'$\Delta$':  [2.53e-3, 9.40e-3, 2.02e-2],
    r'$\Sigma$':  [6.79e-4, 1.60e-3, 2.45e-3],
    r'$\Lambda$': [4.04e-4, 1.60e-3, 3.43e-3],
    r'$\Xi$':     [1.88e-4, 5.65e-4, 1.11e-3],
    r'$\Omega$':  [8.50e-5, 2.80e-4, 5.16e-4],
}
cols = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17']
marks = ['o', 's', '^', 'v', 'D', 'p']
ls = ['-', '--', '-.', ':', '-', '--']

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.7))
for k, (name, d) in enumerate(dcrit.items()):
    D = [2*x/kk**2 for x, kk in zip(d, kap)]
    for i, (ax, y) in enumerate(zip(axs, (d, D))):
        dy = {r'$\Lambda$': 4, r'$\Sigma$': -4}.get(name, 0) if i == 0 else 0
        ax.plot(kap, y, ls=ls[k], marker=marks[k], color=cols[k], lw=1.5, ms=5,
                mec='white', mew=0.6, label=name)
        ax.annotate(name, (kap[-1], y[-1]), xytext=(6, dy), textcoords='offset points',
                    va='center', fontsize=9, color='#191919')
for ax in axs:
    ax.set_yscale('log'); ax.set_xticks(kap); ax.set_xlim(0.08, 0.335)
    ax.set_xlabel(r'$\kappa$'); ax.grid(axis='y', which='major', lw=0.4, color='#dddddd')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
axs[0].set_ylabel(r'$\delta_{\rm crit}=\ln(\kappa/\kappa_s)_{\rm crit}$')
axs[1].set_ylabel(r'$\Delta_{\rm crit}=2\delta_{\rm crit}/\kappa^2$')
axs[0].set_title('(a)', fontsize=9, loc='left'); axs[1].set_title('(b)', fontsize=9, loc='left')
fig.tight_layout()
out = sys.argv[1] if len(sys.argv) > 1 else 'fig_broken.pdf'
fig.savefig(out); fig.savefig(out.replace('.pdf', '.png'), dpi=200)
print('wrote', out)
