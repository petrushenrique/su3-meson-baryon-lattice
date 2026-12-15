# Meson–baryon bound states in strongly coupled lattice QCD with three flavors: code

Code for the paper

> P. H. R. dos Anjos and P. A. Faria da Veiga, *Meson–baryon bound states from dynamics in strongly coupled lattice QCD with three flavors* (in preparation).

It extends the two-flavor ladder Bethe–Salpeter (BS) analysis of
P. A. Faria da Veiga, M. O'Carroll, A. Francisco Neto and P. H. R. dos Anjos, Int. J. Mod. Phys. A **26** (2011) 71 ("Paper 0")
to three flavors, at the SU(3)_f symmetric point and with κ_s = r κ.

## Install

Python ≥ 3.9.

```bash
pip install -r requirements.txt
```

## Reproduce everything

```bash
./reproduce.sh        # ~15-25 min; output goes to out/, compare with expected_output/
```

or run the scripts one by one (all from this folder):

| Result in the paper | Script | Time |
|---|---|---|
| Table 2, spectra of W_j and Pauli null dimensions, N_f = 2 and 3 (exact integer arithmetic, sympy) | `python3 exact.py 2`, `python3 exact.py 3` | seconds / several minutes |
| Table 2, number of bound levels and λ_min per flavor channel | `python3 run3c.py` | ~20 s |
| Table 2, column "Scale" (factor on the exchange potential needed to bind) | `python3 scale.py` | ~25 s |
| Paper 0 check (N_f = 2): no bound states; bound states if W_1 = W_2 = W_3; Q = 1 test of Sec. 3.3(b) | `python3 run2.py` | ~2 s |
| Sec. 3.3(a)–(b): annihilation term scaled by 2/3, exchange-only, contact with Q = 1 | `python3 run3d.py`, `python3 run3e.py` | ~15 s each |
| Odd-parity sector (App. D of Paper 0): needs W ≥ 14.3, max is 9, no bound states | `python3 odd.py` | ~15 s |
| Check: full 7-site support = even + odd sectors | `python3 fullcheck.py` | ~15 s |
| Table 3, bound levels at the SU(3)_f point: energies, degeneracy, total spin, s-wave weight | `python3 spin2.py` | a few min |
| Table 4, broken SU(3)_f: levels at r = 1, Δ_crit and δ_crit for κ = 0.1, 0.2, 0.3; decoupled channels | `python3 crit3.py` | several min |

## Files

| File | Content |
|---|---|
| `su.py` | Builds, for N_f flavors, the exchange matrices W_j (j = 1, 2, 3) of Eq. (25) of Paper 0 (quark swap + qq̄ annihilation with flavor trace), the flavor generators and the Gram matrix at coincident points (Pauli null space → projector Q). |
| `bs.py` | Lattice Green functions G00, G01, G11, G12 of the even-parity sector and a Birman–Schwinger count of the negative eigenvalues of H = H0 − V. |
| `run3c.py` | Splits the space into flavor irreps (highest-weight slices) and counts bound levels per channel. |
| `exact.py` | Independent rebuild (counts whole multiplets, i.e. the slice numbers of Table 2 times the irrep dimension) in an integer basis; eigenvalue multiplicities and Pauli null dimensions from exact ranks (sympy `DomainMatrix`, flint backend). |
| `broken3.py` | Coupled-channel kernel with κ_s = r κ: flavor weights on every hop, meson kinetic term and self-energy −(3/2)κ_f1 κ_f2, thresholds and the flavor-dependent contact term derived from App. C of Paper 0. |
| `crit3.py` | Critical SU(3)_f breaking per sector (N, Δ, Λ, Σ, Ξ, Ω, Θ⁺). |
| `spin2.py` | Total spin and s-wave content of the bound levels. |
| `scale.py`, `run2.py`, `run3d.py`, `run3e.py`, `odd.py`, `fullcheck.py` | Checks and mechanism tests listed above. |

Conventions: λ is the eigenvalue of the BS operator H; the binding energy is ε ≈ |λ| κ²/2. β = 0 and the ladder kernel is kept to O(κ²), as in Paper 0.
Floating-point scripts may print `IntegrationWarning`s from `scipy.integrate.quad` for the lattice Green functions; they do not affect the results (`reproduce.sh` silences them).

## License

MIT, see `LICENSE`.

## Citation

If you use this code, please cite the paper above (and Paper 0).
