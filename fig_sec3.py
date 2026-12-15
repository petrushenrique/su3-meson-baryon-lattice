"""New schematic figures for Paper I: lattice problem (A), BS -> bound state (B), W_j spectra per channel (C),
bound-level scheme (D), open/closed thresholds (E). Data for C, D from Tables 1, 2 of the paper."""
import sys, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle, FancyBboxPatch
out = sys.argv[1] if len(sys.argv) > 1 else '.'
ink, ink2, ink3, blue, orange, green = '#191919', '#666666', '#b0b0b0', '#257de0', '#f47230', '#2e9a5e'
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 9})
def save(fig, name):
    fig.savefig(f'{out}/{name}.pdf', bbox_inches='tight'); fig.savefig(f'{out}/{name}.png', dpi=200, bbox_inches='tight')
def arr(ax, a, b, col=ink, rad=0.0, lw=1.1, style='-|>', ms=9, ls='-'):
    ax.add_patch(FancyArrowPatch(a, b, connectionstyle=f'arc3,rad={rad}', arrowstyle=style, mutation_scale=ms,
                                 color=col, lw=lw, ls=ls, zorder=2))

# ---------------- A: the lattice problem ----------------
fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.9), gridspec_kw={'width_ratios': [1.45, 1]})
ax = axs[0]; ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-2.6, 2.6); ax.set_ylim(-3.1, 2.75)
# oblique projection of the 3d axes
e = {1: (1.55, 0.0), 2: (0.0, 1.55), 3: (0.85, 0.62)}
for j, (dx, dy) in e.items():
    for s in (1, -1):
        p = (s*dx, s*dy)
        ax.plot([0, p[0]], [0, p[1]], color=blue, lw=2.0, zorder=1)
        ax.add_patch(Circle(p, 0.17, fc='white', ec=blue, lw=1.3, zorder=3))
        lab = ('+' if s > 0 else '-') + f'e^{j}'
        off = {1: (0.12, 0.3), 2: (0.38, 0.0), 3: (0.12, 0.3)}[j]
        ax.text(p[0]+s*off[0], p[1]+s*off[1], f'${lab}$', ha='center', va='center', fontsize=8, color=ink)
ax.add_patch(Circle((0, 0), 0.24, fc=orange, ec=orange, zorder=4))
ax.text(-0.33, 0.33, r'$0$', fontsize=8, ha='center', va='center')
ax.text(-2.55, 2.75, '(a) support of the potential of $H$', fontsize=9, va='top')
ax.annotate(r'contact $-\frac{\Omega}{4}Q$ on $\mathrm{Ran}\,Q$' '\n(Pauli projection, origin only)', xy=(-0.12, -0.2), xytext=(-2.55, -2.75),
            fontsize=8, color=ink, arrowprops=dict(arrowstyle='-', color=orange, lw=0.8))
ax.annotate(r'exchange $-\frac{1}{6}W_j$' '\n(all of $\\mathcal{V}$)', xy=(-1.1, 0.0), xytext=(-2.55, 1.3), fontsize=8, color=ink,
            arrowprops=dict(arrowstyle='-', color=blue, lw=0.8))
ax = axs[1]; ax.axis('off'); ax.set_xlim(0, 4); ax.set_ylim(-0.4, 4.2)
ax.text(0, 4.15, '(b) even parity: finite problem', fontsize=9, va='top')
pts = [(0.5, 2.6), (1.5, 2.6), (2.5, 2.6), (3.5, 2.6)]
for k, (p, lab) in enumerate(zip(pts, ['0', 'e^1', 'e^2', 'e^3'])):
    ax.add_patch(Circle(p, 0.2, fc=orange if k == 0 else 'white', ec=orange if k == 0 else blue, lw=1.3, zorder=3))
    ax.text(p[0], p[1]+0.42, f'${lab}$', ha='center', fontsize=8)
ax.text(2.0, 1.75, r'$\psi=(H_0-z)^{-1}V\psi$', ha='center', fontsize=9)
ax.text(2.0, 1.1, r'$V\psi$ lives on 4 sites $\Rightarrow$', ha='center', fontsize=8)
ax.text(2.0, 0.55, r'$\det[1-G(z)V]=0$,  $4n\times4n$', ha='center', fontsize=9)
ax.text(2.0, 0.0, r'(counted by the Birman–Schwinger formula)', ha='center', fontsize=7.5, color=ink2)
save(fig, 'fig_lattice'); plt.close(fig)

# ---------------- B: from BS to bound state ----------------
fig, axs = plt.subplots(1, 2, figsize=(6.3, 2.6), gridspec_kw={'width_ratios': [1.1, 1]})
ax = axs[0]; ax.axis('off'); ax.set_xlim(-0.2, 5.2); ax.set_ylim(-0.8, 3.6)
ax.text(-0.2, 3.55, r'(a) four-point function and ladder', fontsize=9, va='top')
def blob(ax, x, y, w, h, txt, fc='white', ec=ink):
    ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h, boxstyle='round,pad=0.04,rounding_size=0.12', fc=fc, ec=ec, lw=1.0, zorder=3))
    ax.text(x, y, txt, ha='center', va='center', fontsize=9, zorder=4)
# time axis and the two slices
ax.annotate('', xy=(0.15, 2.9), xytext=(0.15, 0.4), arrowprops=dict(arrowstyle='-|>', color=ink2, lw=0.8))
ax.text(0.02, 2.95, r'$x^0$', fontsize=8, color=ink2, ha='center', va='bottom')
ax.text(1.4, 0.25, r'$\bar\Lambda(u,v)$', ha='center', fontsize=8); ax.text(1.4, 2.85, r'$\Lambda(x,y)$', ha='center', fontsize=8)
ax.plot([0.95, 0.95], [0.55, 2.65], color=blue, lw=1.4); ax.plot([1.85, 1.85], [0.55, 2.65], color=orange, lw=2.4)
ax.text(0.78, 1.6, 'M', color=blue, fontsize=8, ha='center'); ax.text(2.05, 1.6, 'B', color=orange, fontsize=8, ha='center')
blob(ax, 1.4, 1.6, 0.75, 0.55, r'$D$')
ax.text(2.6, 1.6, r'$=$', fontsize=10, ha='center', va='center')
ax.plot([3.0, 3.0], [0.55, 2.65], color=blue, lw=1.4); ax.plot([3.4, 3.4], [0.55, 2.65], color=orange, lw=2.4)
ax.text(3.2, 0.25, r'$D_0$', ha='center', fontsize=8)
ax.text(3.75, 1.6, r'$+$', fontsize=10, ha='center', va='center')
ax.plot([4.2, 4.2], [0.55, 2.65], color=blue, lw=1.4); ax.plot([4.6, 4.6], [0.55, 2.65], color=orange, lw=2.4)
blob(ax, 4.4, 1.15, 0.7, 0.42, r'$K$', fc='#f3f3f3'); blob(ax, 4.4, 2.1, 0.7, 0.45, r'$D$')
ax.text(4.4, 0.25, r'$D_0\,K\,D$', ha='center', fontsize=8)
ax.text(3.1, -0.4, r'$\Rightarrow\ \hat D=(1-\hat D_0\hat K)^{-1}\hat D_0$', fontsize=9, ha='center', va='center')
ax = axs[1]; ax.set_xlim(-0.2, 4.4); ax.set_ylim(-0.9, 3.6); ax.axis('off')
ax.text(-0.2, 3.55, r'(b) singularities of $\hat D$ in $k^0=i\chi$', fontsize=9, va='top')
y = 1.3
ax.annotate('', xy=(4.3, y), xytext=(0.0, y), arrowprops=dict(arrowstyle='-|>', color=ink, lw=0.8))
ax.text(4.3, y-0.3, r'$\chi$', fontsize=9, ha='right', va='top')
thr = 3.0
ax.add_patch(Rectangle((thr, y-0.09), 1.15, 0.18, fc=ink2, ec='none'))
ax.text(thr+0.62, y+0.15, 'continuum', fontsize=8, ha='center', va='bottom')
ax.plot([thr, thr], [y-0.3, y+0.12], color=ink, lw=0.8)
ax.text(thr, y-0.45, r'$m_m+m_b\approx{-5}\ln\kappa$', fontsize=7.5, ha='center', va='top')
for xp in (2.55, 2.78):
    ax.plot(xp, y, 'x', color=blue, ms=7, mew=1.6)
ax.text(1.75, y+0.75, 'bound states:\n' r'$\ker(1-\hat D_0\hat K)\neq\{0\}$', fontsize=7.5, ha='center', color=blue)
arr(ax, (2.15, y+0.68), (2.6, y+0.15), blue, ms=7, lw=0.8)
ax.text(1.0, y-0.95, r'$\hat D_0,\ \hat K$ analytic' '\n below threshold', fontsize=7.5, ha='center', va='top', color=ink2)
save(fig, 'fig_bs'); plt.close(fig)

# ---------------- C: spectrum of W_j per channel (Table 1) ----------------
spec = {r'$\mathbf{1}$': {9: 2, 1: 6}, r'$\mathbf{8}$': {9: 6, 6: 2, 1: 24, 0: 2, -3: 6},
        r'$\mathbf{10}$': {9: 2, 6: 4, 1: 18, 0: 4, -3: 12}, r'$\overline{\mathbf{10}}$': {1: 6, -3: 2},
        r'$\mathbf{27}$': {1: 18, -3: 6}, r'$\mathbf{35}$': {1: 6, -3: 10}}
fig, ax = plt.subplots(figsize=(6.3, 2.9))
for i, (ch, sp) in enumerate(spec.items()):
    exotic = i >= 3
    for mu, m in sp.items():
        col = (orange if mu >= 6 else ink2) if not exotic else ink2
        ax.plot([i-0.3, i+0.3], [mu, mu], color=col, lw=2.2 if mu >= 6 else 1.4, solid_capstyle='butt')
        ax.text(i+0.34, mu, f'{m}', fontsize=7, va='center', color=ink2)
ax.axhline(5.81, color=blue, lw=0.9, ls='--')
ax.text(5.55, 6.05, r'$\mu_c=5.81$', color=blue, fontsize=8, ha='right', va='bottom')
ax.axvline(2.5, color=ink3, lw=0.6)
ax.text(1.0, -4.6, 'bound (hidden-flavor annihilation)', fontsize=8, ha='center')
ax.text(4.0, -4.6, 'exotic: no bound state', fontsize=8, ha='center')
ax.set_xticks(range(6)); ax.set_xticklabels(list(spec.keys()), fontsize=10)
ax.set_xlim(-0.6, 5.7); ax.set_ylim(-5.2, 10.2); ax.set_ylabel(r'eigenvalue $\mu$ of $W_j$')
ax.set_yticks([-3, 0, 1, 6, 9])
for s in ('top', 'right'): ax.spines[s].set_visible(False)
save(fig, 'fig_wspec'); plt.close(fig)

# ---------------- D: bound levels (Table 2) ----------------
lev = [(r'$\mathbf{8}$', -0.0148, 6, r'$J=5/2$'), (r'$\mathbf{10}$', -0.0113, 4, r'$J=3/2$'),
       (r'$\mathbf{8}$', -0.0087, 4, r'$J=3/2$'), (r'$\mathbf{1}$', -0.0015, 6, r'$J=1/2,\,3/2$')]
cols = {r'$\mathbf{1}$': 0, r'$\mathbf{8}$': 1, r'$\mathbf{10}$': 2}
fig, ax = plt.subplots(figsize=(5.2, 2.7))
ax.axhline(0, color=ink, lw=0.8); ax.text(2.55, 0.0006, 'meson–baryon threshold', fontsize=8, ha='right', va='bottom')
for ch, lam, deg, J in lev:
    x = cols[ch]
    ax.plot([x-0.28, x+0.28], [lam, lam], color=orange, lw=2.4, solid_capstyle='butt')
    ax.text(x+0.33, lam, f'{J}  ({deg})', fontsize=8, va='center')
ax.set_xticks(range(3)); ax.set_xticklabels([r'$\mathbf{1}$', r'$\mathbf{8}$', r'$\mathbf{10}$'], fontsize=10)
ax.set_xlim(-0.5, 2.95); ax.set_ylim(-0.0175, 0.0025); ax.set_ylabel(r'$\lambda=-2\epsilon/\kappa^2$')
for s in ('top', 'right'): ax.spines[s].set_visible(False)
save(fig, 'fig_levels'); plt.close(fig)

# ---------------- E: open and closed thresholds (Feshbach) ----------------
fig, ax = plt.subplots(figsize=(5.4, 2.8))
import numpy as np
d = np.linspace(0, 1.0, 50)
ax.plot(d, 0*d, color=ink, lw=1.4); ax.text(1.02, 0, r'open ($n_s$ minimal)', fontsize=8, va='center')
for n, ls in ((1, '-'), (2, '-')):
    ax.plot(d, 2*n*d, color=ink2, lw=1.1, ls=ls); ax.text(1.02, 2*n, rf'closed: $+{n}\,s\bar s$, $\Delta_c={2*n}\delta/\kappa^2$', fontsize=8, va='center', color=ink2)
ax.plot([0.12], [-0.25], marker='_', ms=22, mew=2.2, color=orange)
ax.text(0.2, -0.32, 'bound level', fontsize=8, color=orange, va='center')
arr(ax, (0.30, 0.03), (0.30, 0.57), blue); arr(ax, (0.36, 0.69), (0.36, 0.08), blue)
ax.text(0.03, 3.3, r'$V_{co}$, $(H_{cc}-\lambda)^{-1}$, $V_{oc}$' '\nvirtual excursion: attraction', fontsize=7.5, color=blue, va='center')
ax.set_xlabel(r'$\delta/\kappa^2$ (strange splitting)'); ax.set_ylabel(r'threshold $\Delta_c$ (units of $H$)')
ax.set_xlim(0, 1.0); ax.set_ylim(-0.6, 4.4); ax.set_yticks([0, 2, 4]); ax.set_xticks([0, 0.5, 1])
for s in ('top', 'right'): ax.spines[s].set_visible(False)
save(fig, 'fig_thresholds'); plt.close(fig)
print('done')
