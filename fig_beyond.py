"""Figure: binding beyond the ladder approximation vs kappa (data of Table 3, from beyond.py).
At kappa -> 0 all corrections vanish and every curve starts from the ladder value."""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
k = [0.0, 0.1, 0.2, 0.3]
D = {  # -lambda: ladder, +k^3, +k^4, full (c4=0), full band c4 in [-3,3] (min, max)
 r'$\mathbf{1}$':  dict(lad=0.0015, k3=[0.0010, 0.0005, 0.0001], k4=[0.0019, 0.0036, 0.0073],
                        full=[0.0014, 0.0020, 0.0035], lo=[0.0012, 0.0011, 0.0013], hi=[0.0017, 0.0032, 0.0068]),
 r'$\mathbf{8}$':  dict(lad=0.0146, k3=[0.0132, 0.0112, 0.0088], k4=[0.0157, 0.0194, 0.0263],
                        full=[0.0143, 0.0157, 0.0189], lo=[0.0136, 0.0131, 0.0138], hi=[0.0150, 0.0185, 0.0252]),
 r'$\mathbf{10}$': dict(lad=0.0112, k3=[0.0100, 0.0083, 0.0062], k4=[0.0120, 0.0147, 0.0196],
                        full=[0.0108, 0.0114, 0.0132], lo=[0.0102, 0.0092, 0.0088], hi=[0.0114, 0.0139, 0.0187]),
}
ink2 = '#666666'; c3, c4, cf = '#f47230', '#00b894', '#257de0'
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9, 'axes.linewidth': 0.6})
fig, axs = plt.subplots(1, 3, figsize=(6.3, 2.5))
for ax, (name, r) in zip(axs, D.items()):
    L = r['lad']
    ax.fill_between(k, [L] + r['lo'], [L] + r['hi'], color=cf, alpha=0.15, lw=0, label=r'full, $c_4\in[-3,3]$')
    ax.plot(k, [L]*4, color=ink2, ls='--', lw=1.0, label='ladder')
    ax.plot(k, [L] + r['k3'], color=c3, ls='-.', marker='v', ms=4, lw=1.4, label=r'$+O(\kappa^3)$')
    ax.plot(k, [L] + r['k4'], color=c4, ls=':', marker='^', ms=4, lw=1.6, label=r'$+O(\kappa^4)$')
    ax.plot(k, [L] + r['full'], color=cf, ls='-', marker='o', ms=4, lw=1.6, label=r'full ($c_4=0$)')
    ax.set_title(name, fontsize=10); ax.set_xticks(k); ax.set_xlabel(r'$\kappa$'); ax.set_ylim(0, None)
    ax.grid(axis='y', lw=0.4, color='#dddddd')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
axs[0].set_ylabel(r'$-\lambda=2\epsilon/\kappa^2$')
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=8, ncol=5, loc='lower center', bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(rect=(0, 0.08, 1, 1))
out = sys.argv[1] if len(sys.argv) > 1 else 'fig_beyond.pdf'
fig.savefig(out); fig.savefig(out.replace('.pdf', '.png'), dpi=200); print('wrote', out)
