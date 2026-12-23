#set document(title: "Scientific Wombat (sciw): Mathematical Science in Pure Wombat4")
#set page(margin: (x: 2.1cm, y: 2.1cm), numbering: "1")
#set text(
  font: ("Libertinus Serif", "STIX Two Text", "Symbola", "Noto Sans Symbols 2", "Noto Sans Math"),
  size: 10.5pt,
)
#show raw: set text(
  font: ("DejaVu Sans Mono", "Noto Sans Mono", "Symbola", "Noto Sans Symbols 2", "Noto Sans Math"),
)
#set heading(numbering: "1.1")

= Scientific Wombat (`sciw`): Mathematical Science in Pure Wombat4

Core Wombat4 (`wlib/wombat.wh`) keeps its mathematical foundation strictly honest: exact types (`Nat isa Int isa Rational isa Real`) satisfy `CommutativeMonoid` axioms under `+` and `×`, whereas IEEE-754 floating-point numbers (`Float64`), outward-rounded intervals (`IntervalVal`), and probability distributions do *not* hijack exact `+` or `×`.

Yet because Wombat4's syntax is built from user-defined mixfix and repeating operators, including a single environment header — `%/include wlib/sciw.wh` — enters *Scientific Wombat* (`sciw`): a *zero-Python, self-hosted C99-compiled* framework for mathematical science spanning:

- *Phase 0 (Unboxed C99 Numerical Kernel & Validated Intervals):* Contiguous `Float64Array` (`W_F64ARR`), Shewchuk exact summation, dense C99 LU / Cholesky / QR / symmetric eigensolver / SVD, sparse CSR + Conjugate Gradient / BiCGSTAB, and outward-rounded IEEE-754 intervals (`interval.wh`).
- *Phase 1 (Generalized Metric Spaces & Geometric Algebra):* Non-diagonal `MetricTensor`, null-split `cgaNullSpace`, `dualSpace`, direct sum `⊕`, `motherSpace`, metric Hodge star `⋆`, closed-form multivector `exp`/`log`/`sqrt`/`sin`/`cos`, blade factorization, general grade-$k$ tensor bridges, and simplicial chains (`space.wh`, `ga.wh`, `ga_ext.wh`).
- *Phase 2 (Automatic Differentiation, CAS, Exterior Calculus, ODEs & 11D USQ):* Forward `DualVal`, constructive non-Archimedean *Levi-Civita field* $cal(R)$ (`LCVal`), categorical differential lenses, single-pass reverse-mode Wengert tape, pure-Wombat4 symbolic CAS (`cas.wh`), exact exterior/geometric calculus (`extcalc.wh`), mechanically total pure-`Stream` RK4 / adaptive RK4(5) / symplectic Verlet / Lie-group Munthe–Kaas integrators (`ode.wh`), and 11D Unified System of Quantities (`usq.wh`).
- *Phase 3 (Differential Geometry, Principal Frame Bundles & Cartan GR):* Smooth manifolds, bidirectional charts, pushforward/pullback, exact AD + order-3 Levi-Civita polarized Christoffel / Riemann / Ricci / Einstein / Kretschmann curvature (zero finite-difference error), Cartan moving frames in `STA = Cl(1,3)` with $frak("spin")(1,3)$ bivector spin connections, geodesics, and Gauss–Bonnet parallel transport (`manifold.wh`, `cartan.wh`).
- *Phase 4 (Simplicial Complexes, DEC / FEEC & Structure-Preserving PDEs):* General 2D/3D triangulated meshes (`gridMesh2D`, `periodicTorusMesh`, `icosphereMesh`, `annulusMesh`, `diskMesh`), exact sparse coboundaries $d_0, d_1$, cotangent Hodge stars $star_0, star_1, star_2$, Betti numbers via Hodge's Theorem, orthogonal Hodge–Helmholtz decomposition, elliptic Poisson, implicit heat, symplectic wave, curved-$S^2$ discrete Maxwell (exact Gauss's law & symplectic energy), and 2D incompressible Navier–Stokes with Arakawa energy/enstrophy conservation (`mesh.wh`, `pde.wh`).
- *Phase 5 (2D/3D Vector SVG Plotting, Spectral FFT, Exact-AD Optimization & Bayesian HMC):* Zero-dependency 2D/3D depth-sorted vector SVG plotting (`plot.wh`) with first-class `#% @figure` embedding in Literate Wombat PDFs, curve/surface differential geometry (`curves.wh`), radix-2 1D/2D FFT & pseudospectral PDEs (`fft.wh`), exact-AD root-finding / BFGS / L-BFGS / Nelder–Mead / Levenberg–Marquardt (`optim.wh`), and deterministic PRNG / distributions / OLS / Metropolis–Hastings / exact-AD Hamiltonian Monte Carlo (`stats.wh`).

= The `sciw.wh` Operator Environment

`sciw.wh` builds directly on `wombat.wh` using `%^overrideOperator`, keeping Wombat4's entire core type system, `isa` lattice, algebraic law proofs (`verify-laws`), and TLA+ machinery intact:

- *Preserving Wombat type signatures (`Type * Type`):* Inside `wlib/sciw/*.wh`, core `*` builds tuple types (`Float64 * Float64`); inside user `.w` files including `wlib/sciw.wh`, `*` dispatches polymorphically across scalars, intervals, duals, Levi-Civita numbers, symbolic expressions, vectors, matrices, tensors, dimensional quantities, and Clifford multivectors (use untyped tuple destructuring `{ : (`a, `b) = $; ... }` for multi-arg closures in `.w` files).
- *Single-rounding repeating chains:* Flat sums `a + b - c + d` accumulate via Shewchuk adaptive summation (`w_f64_sum`) with a single final rounding.

#table(
  columns: (auto, auto, 1fr),
  inset: 5pt,
  [*Operator / Name*], [*Precedence*], [*Meaning in `sciw.wh`*],
  [`a + b - c`], [75 (chain)], [Shewchuk `Float64`, `IntervalVal`, `DualVal`, `LCVal`, `SymVal`, `TensorVal`, `FloatMV`/`ExactMV`/`SpaceMV`, `ChainVal`, `Torsor` (`Point`/`Disp`/`TempC`/`Epoch`), `Quantity`/`USQ`],
  [`a * b / c`], [80 (chain)], [Polymorphic scalar, matrix/tensor, GA geometric product, versor inverse, `SparseCSR * Vec`, dimensional unit scaling],
  [`A \ b`], [80], [Left linear solve $A x = b$ via unboxed C99 LU partial pivoting],
  [`a ^ k`], [85], [Scalar, interval, dual, Levi-Civita, symbolic, matrix, or multivector exponentiation],
  [`a ∧ b`, `a ∨ b`], [78 (chain)], [GA exterior (wedge) and regressive (vee) products],
  [`a ⊕ b`], [78 (chain)], [Direct sum of metric spaces (`SpaceVal`)],
  [`a · b`, `a ⌋ b`, `a ⌊ b`], [79], [Symmetric inner product and Dorst left/right contractions],
  [`A ⊗ B`], [80 (chain)], [Tensor (Kronecker/outer) product],
  [`R >>> x`], [82], [Versor / rotor / motor sandwich action $R x R^(-1)$],
  [`⋆ M`], [90 (prefix)], [Metric Hodge star (exact on `Cl(p,q,0)` and arbitrary non-diagonal `MetricTensor(g)`)],
  [`M†`, `Aᵀ`], [95 (postfix)], [GA reverse $tilde(M)$; matrix transpose / adjoint],
)

= Core Linear Algebra, Intervals, and Generalized Geometric Algebra (Phases 0--1)

== Unboxed C99 Dense & Sparse Linear Algebra (`wlib/sciw/linalg.wh`)

All vectors, matrices, and variance-tracked rank-$(p,q)$ tensors (`TensorVal`) store contiguous unboxed `Float64Array` buffers (`W_F64ARR`) backed by native C99 kernels in `../wombat/runtime/wombat_rt.c`:

- *Constructors & variance:* `vec`, `covec`, `mat`, `eye`, `zeros`, `tensor(shape, variance, data)`, `SymTensor`, `AltTensor`.
- *Decompositions:* `det`, `inv`, `A \ b` (LU), `cholesky` (SPD $L L^T$), `qr` (Householder $Q R$), `eigSym` (Jacobi symmetric eigensolver), `svd` (Golub–Kahan/Jacobi SVD).
- *Tensor calculus & sparse Krylov:* `contract`, `raiseIdx`, `lowerIdx`, `einsum("ij,jk->ik", A, B)`, `sparseCSR`, `sparseFromDense`, `sparseToDense`, `sparseTranspose`, `spmv`, `cgSolve` (SPD Conjugate Gradient), `bicgstabSolve` (non-symmetric BiCGSTAB).
- *Validated Intervals (`wlib/sciw/interval.wh`):* IEEE-754 outward-rounded `ivMake`, `ivPoint`, `ivMid`, `ivRad`, `ivWidth`, `ivContains`, `ivSubset`, `ivHull`, `ivInter`, plus rigorous interval `+`, `-`, `*`, `/`, `^`, `sqrt`, `exp`, `log`, `sin`, `cos` composing directly with dimensional SI quantities.

== Generalized Metric Spaces & Clifford Algebras (`space.wh`, `ga.wh`, `ga_ext.wh`)

- *Metric spaces:* `sigSpace(p, q, r)`, `diagSpace(diag)`, non-diagonal symmetric `metricSpace(G)`, explicit null-split `cgaNullSpace(n)` ($e_0^2 = e_infinity^2 = 0, e_0 dot.op e_infinity = -1$), `dualSpace`, `directSum` (`⊕`), `motherSpace` ($V plus.o V^*$), `flatVec`, `sharpCovec`, `subspaceEmbed`.
- *Real & complex Clifford algebras:* `VGA2`, `VGA3`, `STA`, `PGA2`, `PGA3`, `CGA3`, `Cl(p,q,r)`, and exact $QQ[i]$ `ClC(p,q,r)` (`Cl11_1`, `STAC`, Witt spinors, Lie commutators `comm`/`anticomm`, `eigenval`, `spinorBasis`, `brauerWeylOuter`).
- *Transcendentals, factorization & chains:* Closed-form `exp`, `log`, `sqrt`, `sin`, `cos` (including exact `PGA3` Chasles screw motors), Fontijne–Dorst blade `factorize`, arbitrary grade-$k$ `multivectorToTensor` / `tensorToMultivector`, and oriented simplicial chains (`simplex`, `boundary`, `coboundary`, `chainPair`, satisfying $partial^2 = 0, delta^2 = 0$).

= Automatic Differentiation, Levi-Civita Field, CAS, Exterior Calculus, ODEs & Units (Phase 2)

- *Automatic Differentiation (`wlib/sciw/ad.wh`):*
  - Forward-mode dual numbers: `dual`, `deriv`, `gradFwd`, `jacobianFwd`.
  - Constructive non-Archimedean *Levi-Civita ordered field $cal(R)$*: `lcConst`, `lcTerm`, `lcEps`, `lcInf`, `lcCmp`, `lcCoeff`, `lcStdPart`, `lcDeriv`, `lcLimit`, `lcDiracDelta` — handles infinitesimals, infinities, fractional powers $sqrt(epsilon) = epsilon^(1\/2)$, and exact higher derivatives with zero external Choice axioms (even in Hyland's Effective Topos $bold("Eff")$).
  - Categorical differential lenses (`lensId`, `lensCompose`, `lensSin`, `lensCos`, `lensExp`, `lensSquare`, `lensLinear`) and single-pass reverse-mode Wengert tape (`revValueAndGrad`, `revGrad`).
- *Pure-Wombat4 Symbolic CAS (`wlib/sciw/cas.wh`):* `sym`, `symNum`, `symDiff`, `symSubst`, `symEval`, `symTaylor`, `symToLatex`.
- *Exact Exterior & Geometric Calculus (`wlib/sciw/extcalc.wh`):* `partialDeriv`, order-3 Levi-Civita polarized `partialDeriv2` (zero finite-difference error & zero exponent collisions), `extDeriv` ($d$), `extDeriv2` ($d^2 = 0$), `vecDeriv` ($nabla$), `interiorProd`, `lieDeriv` (Cartan's magic formula), `codiff` ($delta$), `hodgeLaplacian` ($Delta = d delta + delta d$).
- *Stream, Adaptive, Symplectic & Lie-Group ODEs (`wlib/sciw/ode.wh`):* Mechanically total-verified pure lazy `Stream` `rk4Stream`, `rk4Solve`, adaptive Dormand–Prince `rk45Solve`, symplectic Störmer–Verlet `verletSolve`, and Munthe–Kaas `lieGroupRK4` on `Spin(p,q,r)`.
- *Torsors, 7D SI & 11D USQ Units (`torsor.wh`, `usq.wh`):* Additive affine torsors (`Point`/`Disp` unified with `PGA3` motors, `TempC`/`Epoch`), lightweight 7D SI default (`m`, `kg`, `s`, `SI.N`, `SI.J`, `valueIn`), and companion 11D Unified System of Quantities (`USQ.SI`, `USQ.Gaussian`, `USQ.HeavisideLorentz`, `USQ.Planck`, `USQ.Hartree`, `USQ.Imperial`, `usqConvert`, `usqCouplings`).

= Differential Geometry, Principal Frame Bundles & Cartan GR (Phase 3)

- *Manifolds & Charts (`wlib/sciw/manifold.wh`, `wlib/spec/diffgeom.wh`):* Bidirectional charts (`makeChart`, `chartTransition`, exact AD `chartJacobian`), `pushforward`, `pullback1Form`, `metricAt`, `invMetricAt`, and built-in `sphereManifold`, `torusManifold`, `hyperbolicPlane`, `schwarzschildManifold`.
- *Exact Curvature & Cartan Moving Frames (`wlib/sciw/cartan.wh`):*
  - Zero finite-difference truncation error via `DualVal` 1st derivatives and order-3 Levi-Civita polarized 2nd derivatives: `christoffelAt`, `riemannAt`, `ricciAt`, `ricciScalarAt`, `einsteinAt`, `kretschmannAt`.
  - Principal `FrameBundleVal` (`makeFrameBundle`, `schwarzschildFrameBundle`), `coframeAt`, `cartanSpinConnection` (returning both matrices and $frak("spin")(p,q) subset.eq C l(p,q)$ Clifford bivectors), `cartanTorsionNorm` ($Theta = d theta + omega and theta$), `cartanCurvatureFrames` ($R^(hat(a))_(hat(b) hat(c) hat(d))$), `geodesicSolve`, `parallelTransport`, and `tangentDot`.
  - Live-verified in `examples/cartan_schwarzschild_gr.pdf`: 4D Schwarzschild $norm(G_(mu nu))_F = 1.55 times 10^(-16)$, exact Kretschmann $K = 48 M^2 \/ r^6$, zero torsion, Gauss–Bonnet holonomy on $S^2$, and relativistic perihelion precession.

= Simplicial Complexes, DEC / FEEC & Structure-Preserving PDEs (Phase 4)

- *Simplicial Complexes & DEC (`wlib/sciw/mesh.wh`, `wlib/spec/mesh.wh`):* `makeTriMesh`, `gridMesh2D`, `periodicTorusMesh`, `icosphereMesh`, `annulusMesh`, `diskMesh`; sparse coboundaries $d_0, d_1$; barycentric $star_0$, cotangent $star_1$, inverse-area $star_2$; `eulerChar`, `meshBettiNumbers` (Hodge's Theorem via `eigSym`), `decCodiff1`/`2`, `decLaplacian0`, and orthogonal `decHodgeDecompose`.
- *Structure-Preserving PDEs (`wlib/sciw/pde.wh`):*
  - `decPoissonSolve` (sparse CG on cotangent $L_0$, verified $O(h^2)$ convergence),
  - `decHeatSolve` (unconditionally stable implicit Backward Euler),
  - `decWaveSolve` (symplectic Störmer–Verlet),
  - `decMaxwellSolve` (symplectic leapfrog on acute/surface meshes; exact discrete Gauss's law to $7.5 times 10^(-15)$ and symplectic EM energy to $8.5 times 10^(-14)$ on curved $S^2$),
  - `decNavierStokes2D` (vorticity–streamfunction on $T^2$ with Arakawa Jacobian conserving inviscid kinetic energy to $5.2 times 10^(-16)$ and enstrophy to $1.9 times 10^(-15)$).

= 2D/3D Vector SVG Plotting, Spectral FFT, Exact-AD Optimization & HMC (Phase 5)

- *2D/3D Vector SVG Plotting (`wlib/sciw/plot.wh`, `wlib/sciw/curves.wh`):*
  - Zero-Python 2D (`plotLines2D`, `plotCurveWithArrows2D`, `plotStream2D`, `plotMesh2D`) and depth-sorted Lambert-shaded 3D (`plotLines3D`, `plotWireframe3D`, `plotMesh3D`, `plotStream3D`, `plotSurfaceStream3D`, composable `plotScene3D`, multi-panel `plotGrid`, standalone `savePlot`).
  - First-class `#% @figure Caption : plotVar` directive in `wombat_c literate` embeds vector SVG directly into Typst/LaTeX PDFs — demonstrated across all 17 figure suites from Michael Reed's `viXra:2505.0100` in `examples/reed_dga_plots.pdf`.
- *FFT & Spectral Methods (`wlib/sciw/fft.wh`):* Radix-2 Cooley–Tukey `fft` / `ifft` / `rfft`, arbitrary-$N$ fallback, `fft2D` / `ifft2D`, `fftPowerSpectrum`, `fftFreq`, `fftConvolve`, exponentially accurate `spectralDeriv` ($10^(-13)$), and `spectralBurgersSolve`.
- *Exact-AD Optimization & Root-Finding (`wlib/sciw/optim.wh`):* `bisectRoot`, `brentRoot`, exact-AD `newtonRoot1D`, damped `newtonSystem`, `bfgsMinimize` (2D Rosenbrock to $7.7 times 10^(-25)$), limited-memory `lbfgsMinimize`, derivative-free `nelderMeadMinimize`, and exact-AD `levenbergMarquardt`.
- *Statistics, OLS & Exact-AD HMC (`wlib/sciw/stats.wh`):* Overflow-free Park–Miller pure PRNG (`rngNext`, `rngNormal`, `rngUniformVec`, `rngNormalVec`), Shewchuk summary statistics (`statMean`, `statVar`, `statStd`, `statCov`, `statCorr`), `statErf`, `logGamma`, `normalPdf`/`Cdf`, `gammaLogPdf`, `olsFit`, `mhSample`, and symplectic exact-AD `hmcSample` ($>99\%$ acceptance on correlated 2D Gaussians).

= Verification & Live-Verified Literate Physics Suite

All capabilities are continuously verified with *zero Python* via `make test` (or `make test-quick` / `make pdfs`):

- *Native verification suites:* `examples/sciw_ga_tensor_units.w`, `examples/sciw_phase01_verify.w` (15 suites), `examples/sciw_phase2_verify.w` (7 pillars), `examples/sciw_phase3_verify.w` (6 pillars), `examples/sciw_phase4_verify.w` (7 pillars), `examples/sciw_phase5_verify.w` (7 pillars).
- *Formal algebraic laws:* `tests/laws/{LAWS.wh, PROOF.w}` verified via `wombat_c verify-laws` (0 `$TBS` holes + Mini-TLC).
- *10 live-verified Literate Wombat PDFs:*
  `clifford11_1_witt_demo`, `clifford11_1_geometry`, `clifford11_1_strings`, `lasenby_sta_octonions`, `baez_e7_three_generations`, `unified_sta_e7_clifford11_1`, `cartan_schwarzschild_gr`, `dec_maxwell_navier_stokes`, `reed_dga_plots`, and `spectral_optim_hmc`.
