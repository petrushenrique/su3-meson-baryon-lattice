# Meson–baryon bound states in strongly coupled lattice QCD with three flavors: code

Code for the paper

> P. H. R. dos Anjos and P. A. Faria da Veiga, *Meson–baryon bound states from dynamics in strongly coupled lattice QCD with three flavors* (in preparation).

It extends the two-flavor ladder Bethe–Salpeter (BS) analysis of
P. A. Faria da Veiga, M. O'Carroll, A. Francisco Neto and P. H. R. dos Anjos, Int. J. Mod. Phys. A **26** (2011) 71
to three flavors, at the SU(3)_f symmetric point and with κ_s = r κ. Below, "the two-flavor paper" refers to that reference.

## Install

Python ≥ 3.9.

```bash
pip install -r requirements.txt
```

## Reproduce everything

```bash
./reproduce.sh        # ~1.7 h; output goes to out/, compare with expected_output/
```

or run the scripts one by one (all from this folder):

| Result in the paper | Script | Time |
|---|---|---|
| Table 1, spectra of W_j and Pauli null dimensions, N_f = 2 and 3 (exact integer arithmetic, sympy) | `python3 exact.py 2`, `python3 exact.py 3` | seconds / several minutes |
| Sec. 3.2 (exact check of annihilation spectrum): the annihilation term has spectrum {0, 2N_f+2}, the swap {1, −3}, and max W = 2N_f+3 lives on {A = 2N_f+2} ∩ {swap = 1}, for N_f = 1, 2, 3 | `python3 annspec_exact.py 1 2 3` | ~20 s |
| Table 1, number of bound levels and λ_min per flavor channel | `python3 run3c.py` | ~20 s |
| Table 1, column "Scale" (factor on the exchange potential needed to bind) | `python3 scale.py` | ~25 s |
| Fig. 5, schematic of the two terms of the exchange (Sec. 4.1) | `python3 fig_mech.py fig_mech.pdf` | ~2 s |
| App. B, symbolic checks of the contact term: permanent identity, signs of the coincident and temporal-distance-one pieces, O(κ²) expansion and Eq. (V0) with its r = 1 limit 3Q/4 | `python3 appB_check.py` | ~3 s |
| App. B, T = C entrywise for N_f = 1, 2, 3, and T = −108 D⁽⁰⁾(0) on the meson ⊗ Sym³ space | `python3 T_equals_C.py` | ~9 min |
| Figs. 1–4 and 9 (BS → bound state, lattice support, W_j spectra per channel, bound-level scheme, open/closed thresholds; data of Tables 1 and 2) | `python3 fig_sec3.py <output_dir>` | ~5 s |
| Two-flavor check (N_f = 2): no bound states; bound states if W_1 = W_2 = W_3; Q = 1 test of Sec. 4.3(b) | `python3 run2.py` | ~2 s |
| Sec. 4.3(a)–(b): annihilation term scaled by 2/3, exchange only, contact with Q = 1 | `python3 run3d.py`, `python3 run3e.py` | ~15 s each |
| Fig. 6 and Sec. 4.2, directional frustration: spectra of W̄ = (W_1+W_2+W_3)/3 and overlaps of the top eigenspaces of W_j | `python3 frust.py` | a few min |
| Fig. 6(b), effective coupling μ_eff = μ_c/s_c per channel (N_f = 1, 2, 3) | `python3 frust2.py` | ~10 min |
| Sec. 4.2, the same in exact integer arithmetic (sympy ranks) | `python3 frust_exact.py` | tens of min |
| Fig. 6 (plots the `frust2.py` output, which is written into the script) | `python3 fig_frust.py fig_frust.pdf` | ~2 s |
| Fig. 7, lowest BS eigenvalue vs annihilation strength g, and critical g_c per channel (writes `gscan.json`) | `python3 gscan.py` | ~10 min |
| Fig. 7 (reads `gscan.json`) | `python3 fig_gscan.py fig_gscan.pdf` | ~2 s |
| Table 2, bound levels at the SU(3)_f point: energies, degeneracy, total spin, s-wave weight | `python3 spin2.py` | a few min |
| Sec. 3.5 / Table 2 (spin ordering via Wbar): largest eigenvalue of W̄ per channel and total spin, with its swap/annihilation split | `python3 spinW.py` | ~1 min |
| Sec. 3, odd-parity sector: needs W ≥ 14.3, max is 9, no bound states | `python3 odd.py` | ~15 s |
| Check: full 7-site support = even + odd sectors | `python3 fullcheck.py` | ~15 s |
| Sec. 4.4, critical scales (exchange only, contact only, whole kernel) and self-consistent Ω(λ) | `python3 stab1.py` | a few min |
| Sec. 4.4, rule for the Dirac blocks of a multi-hop path (checked on the one-hop W_j) | `python3 gam.py` | ~1 s |
| Table 3, beyond the ladder: baryon O(κ³) recoil and mass, O(κ⁴) range-two and diagonal exchange, meson O(κ⁴) mass c_4 | `python3 beyond.py` | ~10 min |
| Sec. 3.4 (exotic channels beyond ladder): Proposition 1, the channels 10bar, 27 and 35 stay unbound with the same corrections as Table 3 | `python3 beyond_exotic.py` | ~20 min |
| Fig. 8 (plots the Table 3 data, written into the script) | `python3 fig_beyond.py fig_beyond.pdf` | ~2 s |
| Table 4 and Sec. 4.5, N_f = 1 (W_j spectrum, Pauli null space, scale 1.42); N_f = 2, 3 rows come from `run3c.py`/`scale.py` | `python3 nf1.py` | ~2 s |
| Fig. 10 and Table 5 (App. D), broken SU(3)_f: levels at r = 1, Δ_crit and δ_crit for κ = 0.1, 0.2, 0.3; decoupled channels | `python3 crit3.py` | several min |
| Fig. 10 (plots the `crit3.py` output, which is written into the script) | `python3 fig_broken.py fig_broken.pdf` | ~2 s |

## Files

| File | Content |
|---|---|
| `su.py` | Builds, for N_f flavors, the exchange matrices W_j (j = 1, 2, 3) of Eq. (25) of the two-flavor paper (quark swap + qq̄ annihilation with flavor trace), the flavor generators and the Gram matrix at coincident points (Pauli null space → projector Q). |
| `bs.py` | Lattice Green functions G00, G01, G11, G12 of the even-parity sector and a Birman–Schwinger count of the negative eigenvalues of H = H0 − V. |
| `annspec_exact.py` | Self-contained exact (integer-rank) check of the spectra of the swap and annihilation terms (Sec. 3.2). |
| `run3c.py` | Splits the space into flavor irreps (highest-weight slices) and counts bound levels per channel. |
| `exact.py` | Independent rebuild (counts whole multiplets, i.e. the slice numbers of Table 1 times the irrep dimension) in an integer basis; eigenvalue multiplicities and Pauli null dimensions from exact ranks (sympy `DomainMatrix`, flint backend). |
| `broken3.py` | Coupled-channel kernel with κ_s = r κ: flavor weights on every hop, meson kinetic term and self-energy −(3/2)κ_f1 κ_f2, thresholds and the flavor-dependent contact term derived from App. C of the two-flavor paper. |
| `crit3.py` | Critical SU(3)_f breaking per sector (N, Δ, Λ, Σ, Ξ, Ω, Θ⁺). |
| `spin2.py` | Total spin and s-wave content of the bound levels. |
| `beyond_exotic.py` | The kernel of `beyond.py` applied to the exotic channels (Sec. 3.4, Proposition 1). |
| `spinW.py` | Explains the spin ordering of Table 2 through W̄ = (W_1+W_2+W_3)/3 restricted to each total spin (Sec. 3.5). |
| `appB_check.py` | Symbolic (sympy) checks of the contact potential of App. B. |
| `T_equals_C.py` | Entrywise check that the temporal-distance-one kernel T equals the coincident-point kernel C (App. B). |
| `stab1.py`, `beyond.py`, `gam.py` | Stability of the bound states beyond the ladder (Sec. 4.4). `beyond.py` rebuilds the exchange operator of each lattice path from the products of Γ matrices and validates it against W_j before use. |
| `frust.py`, `frust2.py`, `frust_exact.py`, `fig_frust.py` | Directional frustration (Sec. 4.2, Fig. 6). |
| `fig_sec3.py` | Figs. 1–4 and 9: `fig_bs`, `fig_lattice`, `fig_wspec`, `fig_levels`, `fig_thresholds` (pdf and png). |
| `fig_mech.py` | Fig. 5, schematic of the two terms of W_j (Sec. 4.1). |
| `gscan.py`, `fig_gscan.py` | Fig. 7: lowest BS eigenvalue against the strength g of the annihilation term. `gscan.py` writes `gscan.json` (included), which `fig_gscan.py` reads. |
| `fig_beyond.py` | Fig. 8 (data of Table 3). |
| `fig_broken.py` | Fig. 10. |
| `nf1.py` | One flavor with 4×4 Dirac matrices (Sec. 4.5). |
| `scale.py`, `run2.py`, `run3d.py`, `run3e.py`, `odd.py`, `fullcheck.py` | Checks and mechanism tests listed above. |

Conventions: λ is the eigenvalue of the BS operator H; the binding energy is ε ≈ |λ| κ²/2. β = 0 and the ladder kernel is kept to O(κ²), as in the two-flavor paper.
Figures need matplotlib. Floating-point scripts may print `IntegrationWarning`s from `scipy.integrate.quad` for the lattice Green functions; they do not affect the results (`reproduce.sh` silences them).

## License

MIT, see `LICENSE`.

## Citation

If you use this code, please cite the paper above (and the two-flavor paper).
