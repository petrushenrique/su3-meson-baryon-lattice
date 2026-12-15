"""Schematic figure: the two terms of the O(kappa^2) exchange W_j = -sum_i P_0i + A^(j) (Paper I, Sec. 4.1)."""
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch

ink, ink2, blue, orange = '#191919', '#666666', '#257de0', '#f47230'
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9})
fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.5))

def site(ax, x, label):
    ax.add_patch(Circle((x, 0), 0.62, fill=False, ls='--', lw=0.8, ec=ink2))
    ax.text(x, -0.82, label, ha='center', va='top', fontsize=9, color=ink)
def quark(ax, x, y, anti=False, col=ink, txt=None):
    ax.add_patch(Circle((x, y), 0.13, fc='white' if anti else col, ec=col, lw=1.2, zorder=3))
    if txt: ax.text(x, y + 0.2, txt, ha='center', va='bottom', fontsize=8, color=ink)
def arrow(ax, a, b, col, rad):
    ax.add_patch(FancyArrowPatch(a, b, connectionstyle=f'arc3,rad={rad}', arrowstyle='-|>', mutation_scale=9,
                                 color=col, lw=1.3, zorder=2))

for ax, tag in zip(axs, ('(a) quark interchange', r'(b) $q\bar q$ annihilation')):
    ax.set_xlim(-1.0, 3.6); ax.set_ylim(-1.75, 1.35); ax.set_aspect('equal'); ax.axis('off')
    site(ax, 0, r'meson at $x$'); site(ax, 2.6, r'baryon at $x+e^j$')
    ax.plot([0.62, 1.98], [0, 0], color=ink2, lw=0.6, ls=':')
    ax.text(-1.0, 1.35, tag, fontsize=9, va='top', color=ink)

# (a): meson quark (psibar) and one baryon quark swap sites
ax = axs[0]
quark(ax, -0.22, 0.18, col=blue, txt=r'$q$'); quark(ax, 0.22, -0.2, anti=True, col=ink)
quark(ax, 2.38, 0.22, col=orange, txt=r'$q$'); quark(ax, 2.85, 0.2, col=ink); quark(ax, 2.6, -0.25, col=ink)
arrow(ax, (-0.08, 0.3), (2.3, 0.42), blue, -0.35)
arrow(ax, (2.28, 0.1), (0.1, 0.05), orange, -0.25)
ax.text(1.3, -1.2, r'$-\Sigma_i\,\mathcal{P}_{0i}$: repulsive, direction independent', ha='center', va='top',
        fontsize=8, color=ink)

# (b): meson antiquark (psi) and a baryon quark of the same flavor annihilate; pair recreated with any flavor
ax = axs[1]
quark(ax, -0.22, 0.18, col=ink); quark(ax, 0.22, -0.2, anti=True, col=blue, txt=None)
quark(ax, 2.38, -0.2, col=blue); quark(ax, 2.85, 0.2, col=ink); quark(ax, 2.6, 0.32, col=ink)
ax.plot([0.35, 2.25], [-0.2, -0.2], color=blue, lw=2.2, alpha=0.35, solid_capstyle='round', zorder=1)
ax.add_patch(Ellipse((1.3, -0.2), 2.75, 0.55, fill=False, ec=blue, lw=1.0))
ax.plot([1.3, 1.3], [0.07, 0.72], color=blue, lw=0.6)
ax.text(1.3, 0.75, r'flavor singlet, spin 1 $\parallel e^j$', ha='center', va='bottom', fontsize=8,
        color=blue)
ax.text(1.3, -1.2, r'$\mathcal{A}^{(j)}$: attractive, flavor trace $N_f$', ha='center', va='top', fontsize=8,
        color=ink)
fig.text(0.5, 0.04, r'filled: quark ($\bar\psi$), open: antiquark ($\psi$)', ha='center', fontsize=8, color=ink2)
out = sys.argv[1] if len(sys.argv) > 1 else 'fig_mech.pdf'
fig.tight_layout(); fig.savefig(out); fig.savefig(out.replace('.pdf', '.png'), dpi=200); print('wrote', out)
