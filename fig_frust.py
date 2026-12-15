"""Figure: directional frustration of the exchange (Paper I, Sec. 4).
(a) schematic: the annihilation term on bond e_j projects the exchanged qqbar pair on spin 1 along e_j.
(b) per channel: largest eigenvalue of W_j (unfrustrated coupling, = 2N_f+3) vs effective uniform coupling
    mu_eff = mu_c / s_c, with s_c the critical scale of the exchange potential alone (no contact term).
Numbers from frust2.py (2026-12-15)."""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

chan = [r'$N_f=1$', r'$N_f=2$' '\n' r'$I=1/2$', r'$N_f=2$' '\n' r'$I=3/2$',
        r'$N_f=3$' '\n' r'$\mathbf{1}$', r'$N_f=3$' '\n' r'$\mathbf{8}$', r'$N_f=3$' '\n' r'$\mathbf{10}$']
mumax = [5, 7, 7, 9, 9, 9]
mueff = [3.499, 4.685, 4.599, 5.333, 5.810, 5.719]
muc = 5.8096
ink, ink2, blue, orange = '#191919', '#666666', '#257de0', '#f47230'

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9,
                     'axes.linewidth': 0.6})
fig = plt.figure(figsize=(6.3, 2.9))
axa = fig.add_axes([0.0, 0.02, 0.36, 0.9]); axb = fig.add_axes([0.45, 0.2, 0.53, 0.72])

# (a) schematic: baryon at origin, meson on e1, e2, e3 (oblique projection)
axa.set_aspect('equal'); axa.axis('off'); axa.set_xlim(-0.75, 1.75); axa.set_ylim(-0.85, 1.55)
O = np.array([0., 0.]); E = {1: np.array([1.3, 0.]), 2: np.array([0., 1.3]), 3: np.array([-0.45, -0.6])}
for j, P in E.items():
    axa.plot(*zip(O, P), color=ink2, lw=0.8, zorder=1)
    axa.plot(*P, 'o', ms=9, color=orange, mec='white', mew=1, zorder=3)
    u = P/np.linalg.norm(P); mid = 0.5*P; n = np.array([-u[1], u[0]])
    a0, a1 = mid - 0.22*u + 0.13*n, mid + 0.22*u + 0.13*n
    axa.annotate('', xy=a1, xytext=a0, arrowprops=dict(arrowstyle='<->', color=blue, lw=1.6))
    lab = P + 0.17*u + np.array([0.0, 0.07]) if j != 3 else P + np.array([-0.17, 0.0])
    axa.text(*lab, rf'$e^{j}$', ha='center', va='center', color=ink)
axa.plot(*O, 'o', ms=11, color=ink, mec='white', mew=1, zorder=3)
axa.text(0.1, -0.2, 'baryon', color=ink, fontsize=8)
axa.text(1.1, 0.2, 'meson', color=ink, fontsize=8, ha='center')
axa.text(-0.7, 1.45, '(a)', fontsize=9)
axa.text(0.3, 1.05, r'pair spin $\parallel e^j$', color=blue, fontsize=8)

# (b) unfrustrated vs effective coupling
x = np.arange(len(chan))
axb.axhline(muc, color=ink2, ls='--', lw=0.8)
axb.text(-0.4, muc + 0.12, r'$\mu_c=5.81$', ha='left', va='bottom', fontsize=8, color=ink2)
for i in x:
    axb.annotate('', xy=(i, mueff[i] + 0.12), xytext=(i, mumax[i] - 0.12),
                 arrowprops=dict(arrowstyle='->', color=ink2, lw=0.7))
axb.plot(x, mumax, 'o', ms=7, mfc='white', mec=blue, mew=1.5, ls='none', label=r'max eigenvalue of $W_j$')
axb.plot(x, mueff, 'o', ms=7, color=orange, mec='white', mew=0.6, ls='none', label=r'effective $\mu_{\rm eff}$')
axb.set_xticks(x); axb.set_xticklabels(chan, fontsize=8); axb.set_xlim(-0.5, len(chan) - 0.5)
axb.set_ylim(2.5, 10); axb.set_ylabel('exchange coupling')
axb.grid(axis='y', lw=0.4, color='#dddddd')
for s in ('top', 'right'): axb.spines[s].set_visible(False)
axb.legend(frameon=False, fontsize=8, loc='upper left')
axb.set_title('(b)', fontsize=9, loc='left')
out = sys.argv[1] if len(sys.argv) > 1 else 'fig_frust.pdf'
fig.savefig(out); fig.savefig(out.replace('.pdf', '.png'), dpi=200)
print('wrote', out)
