# Scientific Wombat (`wombat-sciw`) — Agent Handoff & Context

This repository (`/home/rks/sw/wombat-sciw`) contains the **pure-Wombat4 scientific computing framework (`wlib/sciw/`)**, **Topos algebraic & theoretical physics specifications (`wlib/spec/`)**, **formal law contracts (`tests/laws/`)**, and **10 live-verified Literate Wombat physics & mathematics papers (`examples/`)**, split cleanly out of the core Wombat4 compiler repository (`/home/rks/sw/wombat`).

---

## How `wombat-sciw` Connects to Core `wombat`

- Requires a built core Wombat4 compiler at `../wombat/build/wombat_c` (override via `WOMBAT_DIR=/path/to/wombat`).
- Uses `wombat_c`'s repeatable `-I <dir>` include/import search path (`-I wlib`) so all `%/include` and `%^import wombat.sciw.*` directives resolve cleanly against this repo while core `wombat.wh` / `std/*` resolve against `../wombat/wlib`.
- Core `../wombat/runtime/wombat_rt.{h,c}` provides unboxed contiguous `Float64Array` (`W_F64ARR`), Shewchuk summation, C99 real & complex dense linear algebra kernels (LU, Cholesky, QR, SymEig, SVD, `c64Gemm`, `c64HermEig`, `c64Svd`), and zero-dependency arbitrary-precision `BigFloat` (`W_BIGFLOAT`, 64–4096 bits + `bfSymEig`/`bfSolve`).
- Core `../wombat/compiler_w/lit.wh` automatically detects `wlib/sciw/latex.wh` via `-I wlib` and renders live LaTeX math for `@eval` / `@verify` / `@table` tags plus native vector SVG figures via `#% @figure Caption : plotVar`.

### Commands (Zero Python)
```bash
# Quick static checks + Phases 0–5 native verification binaries + verify-laws (~2m, skips PDFs)
make test-quick

# Full bounded-parallel suite (WOMBAT_JOBS=3): all 23 checks including all 10 live-verified PDFs
make test

# Rebuild and overwrite checked-in examples/*.pdf files
make pdfs

# Compile any single paper manually
../wombat/build/wombat_c -I wlib literate ../wombat/wlib ../wombat/runtime \
  examples/cartan_schwarzschild_gr.w /tmp/cartan_gr.pdf
```

---

## Repository Contents

### Pure-Wombat4 Scientific Engines (`wlib/sciw/`)
- **Phase 0 — Numerics & Intervals:**
  - `rat.wh` — Exact Gaussian rationals $\mathbb{Q}[i]$ (`CFrac`).
  - `interval.wh` — Outward-rounded IEEE-754 `IntervalVal` (`ivMake`, `ivMid`, `ivRad`, `ivHull`, `ivInter`, transcendentals).
  - `linalg.wh` — Unboxed `Float64Array` `TensorVal` (variance-tracked rank-$(p,q)$ tensors, `einsum`, `cholesky`, `qr`, `eigSym`, `svd`), `SparseCSR` (`spmv`, `sparseTranspose`), Krylov `cgSolve` & `bicgstabSolve`.
- **Phase 1 — Generalized Spaces & Geometric Algebra:**
  - `space.wh` — `SpaceVal`, `sigSpace`, `diagSpace`, non-diagonal `metricSpace`, null-split `cgaNullSpace`, `dualSpace`, `⊕`, `motherSpace`, `flatVec`/`sharpCovec`, `subspaceEmbed`.
  - `ga.wh`, `ga_ext.wh` — Real `Cl(p,q,r)` (`VGA2/3`, `STA`, `PGA2/3`, `CGA3`), exact $\mathbb{Q}[i]$ `ClC(p,q,r)` (`Cl11_1`, `STAC`), general non-diagonal `SpaceMV`, metric Hodge star `⋆`, closed-form `exp`/`log`/`sqrt`/`sin`/`cos`, Fontijne–Dorst `factorize`, grade-$k$ tensor bridge, simplicial chains (`simplex`, `boundary`, `coboundary`).
- **Phase 2 — AD, Levi-Civita Field, CAS, Exterior Calculus, ODEs & Units:**
  - `ad.wh` — Forward `DualVal` (`deriv`, `gradFwd`, `jacobianFwd`), constructive non-Archimedean Levi-Civita field $\mathcal{R}$ (`LCVal`), differential lenses, reverse-mode Wengert tape (`revGrad`).
  - `cas.wh` — Symbolic CAS (`sym`, `symDiff`, `symSubst`, `symEval`, `symTaylor`, `symToLatex`).
  - `extcalc.wh` — Exact exterior/geometric calculus (`partialDeriv`, order-3 Levi-Civita polarized `partialDeriv2`, `extDeriv`, `extDeriv2`, `vecDeriv`, `interiorProd`, `lieDeriv`, `codiff`, `hodgeLaplacian`).
  - `ode.wh` — Mechanically total pure `Stream` `rk4Stream`, `rk4Solve`, adaptive Dormand–Prince `rk45Solve`, symplectic `verletSolve`, Lie-group `lieGroupRK4`.
  - `torsor.wh`, `usq.wh` — Affine `Torsor`s (`Point`/`Disp`, `TempC`/`Epoch`), lightweight 7D SI default, and companion 11D Unified System of Quantities (`USQ.*`, `usqConvert`, `usqCouplings`).
- **Phase 3 — Differential Geometry, Principal Bundles & Cartan GR:**
  - `manifold.wh` — Smooth manifolds, bidirectional charts (`chartTransition`, `chartJacobian`), `pushforward`, `pullback1Form`, `sphereManifold`, `torusManifold`, `hyperbolicPlane`, `schwarzschildManifold`.
  - `cartan.wh` — Exact AD/Levi-Civita Christoffel, Riemann, Ricci, Einstein, Kretschmann curvature; principal `FrameBundleVal`, `schwarzschildFrameBundle`, $\mathfrak{spin}(p,q)$ bivector spin connections (`cartanSpinConnection`), `cartanTorsionNorm`, `cartanCurvatureFrames`, `geodesicSolve`, `parallelTransport`, `tangentDot`.
- **Phase 4 — Simplicial Complexes, DEC / FEEC & PDEs:**
  - `mesh.wh` — `makeTriMesh`, `gridMesh2D`, `periodicTorusMesh`, `icosphereMesh`, `annulusMesh`, exact sparse $d_0, d_1$, cotangent Hodge stars $\star_0, \star_1, \star_2$, `eulerChar`, `meshBettiNumbers`, `decLaplacian0`, orthogonal `decHodgeDecompose`.
  - `pde.wh` — `decPoissonSolve`, `decHeatSolve`, `decWaveSolve`, `decMaxwellSolve` (exact Gauss's law & symplectic energy on curved $S^2$), `decNavierStokes2D` (Arakawa energy & enstrophy conservation on $T^2$).
- **Phase 5 — 2D/3D Vector SVG Plotting, FFT, Exact-AD Optimization & Bayesian HMC:**
  - `plot.wh`, `curves.wh` — Pure-Wombat4 2D/3D depth-sorted vector SVG plotting (`plotLines2D`, `plotStream2D`, `plotMesh2D`, `plotLines3D`, `plotWireframe3D`, `plotMesh3D`, `plotStream3D`, `plotSurfaceStream3D`, `plotScene3D`, `plotGrid`, `savePlot`) + Frenet/Bishop frames, surface curvatures, multilinear Lie brackets, Gauss link number, da Rios vortex filament, `diskMesh`/`diskNeumannEigenmodes`, `naca4Airfoil`.
  - `fft.wh` — 1D/2D Cooley–Tukey FFT/IFFT, `rfft`, `fftPowerSpectrum`, `fftConvolve`, `spectralDeriv`, `spectralBurgersSolve`.
  - `optim.wh` — `bisectRoot`, `brentRoot`, exact-AD `newtonRoot1D`, `newtonSystem`, `bfgsMinimize`, `lbfgsMinimize`, `nelderMeadMinimize`, `levenbergMarquardt`.
  - `stats.wh` — Overflow-free Park–Miller pure PRNG, summary stats, `statErf`, `logGamma`, `normalPdf`/`Cdf`, `gammaLogPdf`, `olsFit`, `mhSample`, exact-AD symplectic `hmcSample`.
- **Phase 6 — Spectral Frontiers (Complex LA, `BigFloat`, NCG, Quantum, Tropical, Cohomology & Zeta):**
  - `complex_la.wh` — Unboxed `ComplexMat`, `eigHerm`, `svdComplex`, `cmatOpNorm`, functional calculus (`cmatFuncHerm`, `cmatExpIHerm`, `cmatPowIHerm`), `cmatKron`, `cmatPartialTraceA`/`B`, `ctoeplitz`.
  - `bigfloat.wh` — Zero-dependency C99 arbitrary-precision `BigFloat` (`bf`, `bfPi`, `bfExp`/`Log`/`Sin`/`Cos`/`Sqrt`, `bfGaussLegendre`, `bfEigSym`, `bfLinSolve`).
  - `spectral.wh` — `SpectralTripleVal`, `koDimSigns`, `verifySpectralTriple`, `twoPointTriple`, `koDim6FermionTriple`, `innerFluctuationReal`, `connesDistanceSpan`, `circleTruncatedDistance`, `entropicSpectralAction`, `podlesSphereSpectrum`, `ncTorusClockShift`, `harperOperator`, smooth $C^\infty(\mathbb{T}^2_\theta)$ derivations & cyclic 2-cocycle.
  - `quantum.wh` — Density matrices, `bellDensity`, `chshExpectation`, `schmidtDecompose`, `vonNeumannEntropy`, `quantumRelativeEntropy`, `quantumMutualInfo`, `gibbsState`, `gibbsThermo`, `modularFlow`, `connesCocycle`.
  - `tropical.wh` — Characteristic-one `TropicalVal`, `maslovAdd`, `logMaslovAdd`, `tropMatMul`, `tropBidet`, `tropCharPoly`/`tropEvalMatPoly` (Tropical Cayley–Hamilton), `legendreTransform`.
  - `cohomology.wh` — `hochschildB1`/`B2`, `cyclicSymErr1`/`2`, `chernConnesPair0Exact`, `FredholmModuleVal`, `quantizedDiff`, `fredholmCocycle1`/`2`, `dixmierTracePartial`.
  - `zeta.wh` — `connesWilsonPi`, `riemannPiExplicit`, `prolateEvenSystem`, 256-bit `bfProlateFuchsLadder`, `bfFuchsAsymptotic`, `bfWeilEvenSpectrum`, `weilGroundMellin`.
  - `sm_spectral.wh` — Full 32D/96D $KO$-dim 6 SM/Pati–Salam spectral triple (`makeSM32Triple`, `smDirac96AndAction`), `smUnimodularHypercharges`, `smSpectralActionRG`, 256-bit `bfSeesawSpectrum`, `verifyHigherHeisenberg4D`.
- **Theoretical Physics & Glue:**
  - `sym.wh`, `oct_e7.wh` — 26D `BosonicString`, `Virasoro(c)`, $A_n$ roots, Lasenby STA-Octonions ($G_2$, $\mathrm{SU}(3)_c$), Baez $E_7$ 3-generations.
  - `dispatch.wh`, `latex.wh`, `all.wh` — Polymorphic `sciw.wh` operators and live LaTeX formatter.

### Specifications, Law Proofs & Documentation
- `wlib/spec/{ring,linalg,ga,torsor,units,diffgeom,mesh,lie,sm,symbolic,octonion,e7,ncg,semiring}.wh`
- `tests/laws/{LAWS.wh,PROOF.w}` — Checked via `wombat_c verify-laws` (0 `$TBS` holes + Mini-TLC).
- `docs/sciw.{typ,pdf}` — Recompile via `typst compile docs/sciw.typ docs/sciw.pdf`.

### Live-Verified Examples & 13 Literate Wombat PDFs (`examples/`)
- Native verification suites: `sciw_ga_tensor_units.w`, `sciw_phase01_verify.w` (15 suites), `sciw_phase2_verify.w` (7 pillars), `sciw_phase3_verify.w` (6 pillars), `sciw_phase4_verify.w` (7 pillars), `sciw_phase5_verify.w` (7 pillars), `sciw_phase6_verify.w` (8 pillars).
- 13 live-verified Literate PDFs:
  - `clifford11_1_witt_demo.{w,pdf}`, `clifford11_1_geometry.{w,pdf}`, `clifford11_1_strings.{w,pdf}`
  - `lasenby_sta_octonions.{w,pdf}`, `baez_e7_three_generations.{w,pdf}`, `unified_sta_e7_clifford11_1.{w,pdf}`
  - `cartan_schwarzschild_gr.{w,pdf}` (Cartan moving frames in `STA`, exact Schwarzschild curvature, holonomy, perihelion precession)
  - `dec_maxwell_navier_stokes.{w,pdf}` (Hodge's theorem, Hodge decomposition, Poisson $O(h^2)$, curved-$S^2$ Maxwell, 2D Navier–Stokes)
  - `reed_dga_plots.{w,pdf}` (All 17 vector SVG plot suites reproducing Reed `viXra:2505.0100`, pp. 21–39)
  - `spectral_optim_hmc.{w,pdf}` (FFT spectral Burgers, exact-AD BFGS/Levenberg–Marquardt, exact-AD Bayesian HMC)
  - `ncg_spectral_shapes.{w,pdf}` (Spectral triples, Connes distance, truncated $S^1$, $KO$-dim 6 SM/Pati–Salam, Podleś $S_q^2$, Hofstadter butterfly, quantum modular flow, tropical Cayley–Hamilton, Dixmier trace)
  - `prolate_weil_zeta.{w,pdf}` (256-bit `BigFloat`, Connes–Wilson prime formula, Riemann explicit formula, prolate Fuchs ladder, 256-bit semilocal Weil form $QW_\lambda^+$ & Riemann zeta zero $\gamma_1$ from primes $\{2, 3\}$)
  - `connes_hamilton_baez_lasenby.{w,pdf}` (Full 32D/96D $KO$-dim 6 SM/Pati–Salam spectral triple on Hamilton's $\mathrm{Cl}(10)$ + Baez's $E_7$ 3 generations + Lasenby's STA-Octonions, 1-loop RG Higgs mass, 256-bit Type-I seesaw neutrinos, 4D Higher Heisenberg punctuation)

---

## Important Implementation Notes

- **Agent Skill:** `.agents/skills/wombat4/SKILL.md` (plus `references/sciw_and_physics.md`) is installed in this repo — read it before editing `.w`/`.wh` files.
- **Wombat4 gotchas in `sciw.wh` user `.w` files:**
  - `*` is overridden to `sciwMulDiv`, so use untyped tuple destructuring `{ : (`a, `b) = $; ... }` (not typed `Float64`a * Float64`b`) inside `.w` files that include `sciw.wh`.
  - Use boolean comparisons `<?`/`>?`/`<=?`/`>=?`/`==` inside `allTrue([...])` (`<`/`>` are fail-or-left).
  - No scientific-notation float literals (`1e-12`); write `0.000000000001` or `mathPow(10.0, -12.0)`.
  - `tests/run_tests.sh` bounds concurrent literate builds via `WOMBAT_JOBS=2` to prevent `gcc -O2` OOM pressure.
