# Scientific Wombat (`wombat-sciw`)

Pure-Wombat4 + C99 framework for mathematical science, differential geometric algebra, discrete exterior calculus, exact-AD optimization/HMC, 2D/3D vector SVG plotting, and live-verified Literate Wombat PDFs — **zero Python**, cleanly separated from the core [Wombat4](../wombat) compiler repository.

## Contents

### Pure-Wombat4 Scientific Libraries (`wlib/sciw.wh` + `wlib/sciw/*.wh`)
- **Core Numerics & Intervals:** `rat.wh` (exact $\mathbb{Q}[i]$), `interval.wh` (outward-rounded IEEE-754 intervals), `linalg.wh` (unboxed C99 `Float64Array` dense LU/Cholesky/QR/SymEig/SVD, variance-tracked rank-$(p,q)$ tensors, `einsum`, `SparseCSR`, Conjugate Gradient & BiCGSTAB).
- **Geometric Algebra & Metric Spaces:** `space.wh` (arbitrary non-diagonal `MetricTensor`, null-split `cgaNullSpace`, `dualSpace`, `⊕`, `motherSpace`), `ga.wh` & `ga_ext.wh` (`Cl(p,q,r)`, exact `ClC(p,q,r)` up to 26D, metric Hodge star `⋆`, closed-form `exp`/`log`/`sqrt`/`sin`/`cos`, blade factorization, simplicial chains).
- **AD, Calculus, ODEs & Units:** `ad.wh` (forward `DualVal`, constructive non-Archimedean Levi-Civita field $\mathcal{R}$, differential lenses, reverse-mode Wengert tape), `cas.wh` (symbolic differentiation & Taylor expansion), `extcalc.wh` (exact $d$, $d^2=0$, $\iota_X$, $\mathcal{L}_X$, $\delta$, Hodge Laplacian), `ode.wh` (mechanically total pure `Stream` RK4, adaptive RK4(5), symplectic Verlet, Lie-group RK4), `torsor.wh` (affine torsors + 7D SI units), `usq.wh` (11D Unified System of Quantities).
- **Differential Geometry & GR:** `manifold.wh` & `cartan.wh` (smooth manifolds, bidirectional charts, exact AD/Levi-Civita Christoffel/Riemann/Ricci/Einstein/Kretschmann tensors, principal `FrameBundle`s, $\mathfrak{spin}(p,q)$ bivector spin connections, geodesics, parallel transport).
- **Simplicial Topology, DEC & PDEs:** `mesh.wh` & `pde.wh` (2D/3D triangulated meshes, Betti numbers via Hodge's Theorem, orthogonal Hodge–Helmholtz decomposition, Poisson, implicit heat, symplectic wave, curved-$S^2$ discrete Maxwell, 2D incompressible Navier–Stokes with Arakawa conservation).
- **Plotting, Spectral FFT, Optimization & Bayesian HMC:** `plot.wh` (zero-dependency 2D/3D depth-sorted vector SVG plotting + `#% @figure` PDF embedding), `curves.wh` (Frenet/Bishop frames, surface curvatures, multilinear Lie brackets, Gauss link number, da Rios vortex filament, disk Neumann eigenmodes, NACA airfoils), `fft.wh` (1D/2D FFT, spectral differentiation, Burgers' PDE), `optim.wh` (Bisection, Brent, exact-AD Newton, BFGS, L-BFGS, Nelder–Mead, Levenberg–Marquardt), `stats.wh` (pure PRNG, special functions, OLS, Metropolis–Hastings, exact-AD Hamiltonian Monte Carlo).
- **Theoretical Physics Engines:** `sym.wh` (26D bosonic string oscillators, Virasoro Verma modules, $A_n$ roots) & `oct_e7.wh` (Lasenby STA-Octonions, $G_2$, $\mathrm{SU}(3)_c$, Baez $E_7$ 3-generations).

### Specifications, Law Proofs & Documentation
- `wlib/spec/{ring,linalg,ga,torsor,units,diffgeom,mesh,lie,sm,symbolic,octonion,e7}.wh` — Topos algebraic & physics specifications.
- `tests/laws/{LAWS.wh,PROOF.w}` — Formally verified algebraic law contracts (`wombat_c verify-laws`, 0 `$TBS` holes + Mini-TLC).
- `docs/sciw.{typ,pdf}` — Complete Scientific Wombat reference guide.

### Live-Verified Examples & 10 Literate Wombat PDFs (`examples/`)
- Native verification suites: `sciw_ga_tensor_units.w`, `sciw_phase01_verify.w`, `sciw_phase2_verify.w`, `sciw_phase3_verify.w`, `sciw_phase4_verify.w`, `sciw_phase5_verify.w`.
- 10 live-verified Literate PDFs (with live `@eval`, `@table`, `@verify`, and vector SVG `@figure`):
  `clifford11_1_witt_demo`, `clifford11_1_geometry`, `clifford11_1_strings`, `lasenby_sta_octonions`, `baez_e7_three_generations`, `unified_sta_e7_clifford11_1`, `cartan_schwarzschild_gr`, `dec_maxwell_navier_stokes`, `reed_dga_plots`, and `spectral_optim_hmc`.

## Usage

Requires a built core Wombat4 compiler (default `../wombat/build/wombat_c`; override with `WOMBAT_DIR=/path/to/wombat`):

```bash
# Quick checks + Phases 0–5 native verification binaries + verify-laws (skips PDFs)
make test-quick

# Full suite: all native verification suites + verify-laws + all 10 live-verified PDFs (bounded concurrency, zero Python)
make test

# Rebuild and overwrite checked-in examples/*.pdf files
make pdfs

# Compile any individual Literate Wombat paper with -I wlib
../wombat/build/wombat_c -I wlib literate ../wombat/wlib ../wombat/runtime \
  examples/reed_dga_plots.w /tmp/reed_dga_plots.pdf
```
