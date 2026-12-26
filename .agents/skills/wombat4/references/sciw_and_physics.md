# Scientific Wombat (`sciw.wh`), Exact Physics Algebras & Literate PDFs

Include `%/include wlib/sciw.wh` (using the relative path from your `.w` file)
to enable Julia/Fortran-style operators (`+`, `-`, `*`, `/`, `\`, `^`, unary `-`, `⋆`, `⊕`, `∧`, `∨`, `·`, `⌋`, `⌊`, `⊗`, `>>>`, `†`, `ᵀ`)
with single-rounding repeating chains while preserving Wombat4's core type system.

> **Tips for `.w` files including `sciw.wh`:**
> - `sciw.wh` binds `e1, e2, e3, I3` (`VGA3`), `pi`, `e`, and lowercase SI units `m, kg, s, Hz, ...` (capital SI symbols live in `SI.N, SI.J, SI.K, SI.A, SI.V`).
> - Because `*` is overridden to `sciwMulDiv`, write multi-argument closures in `.w` files with untyped tuple destructuring `{ : (`a, `b) = $; ... }`.
> - Use `<?`, `>?`, `<=?`, `>=?`, `==` inside `allTrue([...])` (core `<`/`>` are fail-or-left).
> - Avoid scientific-notation literals (`1e-12`); use `0.000000000001` or `mathPow(10.0, -12.0)`.

## 1. Dense/Sparse Linear Algebra, Tensors & Intervals (`linalg.wh`, `interval.wh`)

- Dense C99 `Float64Array` backed: `vec`, `covec`, `mat`, `eye`, `zeros`, `tensor`, `A \ b`, `det`, `inv`, `Aᵀ`, `trace`, `dot`, `norm`, `cholesky`, `qr`, `eigSym`, `svd`.
- Variance-tracked rank-$(p,q)$ tensors: `contract`, `raiseIdx`, `lowerIdx`, `einsum("ij,jk->ik", A, B)`, `SymTensor`, `AltTensor`.
- Sparse CSR & Krylov: `sparseCSR`, `sparseFromDense`, `sparseToDense`, `sparseTranspose`, `spmv`, `cgSolve`, `bicgstabSolve`.
- Outward-rounded intervals: `ivMake`, `ivPoint`, `ivMid`, `ivRad`, `ivWidth`, `ivContains`, `ivSubset`, `ivHull`, `ivInter` (compose with arithmetic, transcendentals, and SI units).

## 2. Generalized Metric Spaces & Geometric Algebra (`space.wh`, `ga.wh`, `ga_ext.wh`)

- Spaces: `sigSpace`, `diagSpace`, non-diagonal `metricSpace(G)`, `cgaNullSpace(n)`, `dualSpace`, `⊕`, `motherSpace`, `flatVec`, `sharpCovec`, `subspaceEmbed`.
- Algebras: `VGA2`, `VGA3`, `STA`, `PGA2`, `PGA3`, `CGA3`, `Cl(p,q,r)`, exact $\mathbb{Q}[i]$ `ClC(p,q,r)` (`Cl11_1`, `STAC`), `SpaceMV` (`makeSpaceAlg`, `cgaNullPoint`).
- Ops: `*`, `∧`, `∨`, `·`, `⌋`, `⌊`, `>>>`, `†`, `⋆` (`hodge`), `exp`, `log`, `sqrt`, `sin`, `cos`, `factorize`, `outermorphism`, `toMatrix`, `fromMatrix`, `multivectorToTensor`, `tensorToMultivector`, simplicial chains (`simplex`, `boundary`, `coboundary`, `chainPair`).

## 3. AD, Levi-Civita Field $\mathcal{R}$, CAS, Exterior Calculus, ODEs & Units

- `ad.wh`: `dual`, `deriv`, `gradFwd`, `jacobianFwd`; non-Archimedean Levi-Civita `lcConst`, `lcTerm`, `lcEps`, `lcInf`, `lcCmp`, `lcCoeff`, `lcStdPart`, `lcDeriv`, `lcLimit`, `lcDiracDelta`; differential lenses (`lensCompose`, ...); reverse-mode `revValueAndGrad`, `revGrad`.
- `cas.wh`: `sym`, `symNum`, `symDiff`, `symSubst`, `symEval`, `symTaylor`, `symToLatex`.
- `extcalc.wh`: `partialDeriv`, `partialDeriv2` (exact order-3 Levi-Civita polarization), `extDeriv`, `extDeriv2`, `vecDeriv`, `interiorProd`, `lieDeriv`, `codiff`, `hodgeLaplacian`.
- `ode.wh`: `rk4Stream` (total pure `Stream`), `rk4Solve`, adaptive `rk45Solve`, symplectic `verletSolve`, `lieGroupRK4`.
- `torsor.wh` & `usq.wh`: `Point`/`Disp`, `TempC`/`Epoch`, 7D SI (`m`, `kg`, `s`, `SI.*`, `valueIn`), and 11D `USQ` (`USQ.SI`, `USQ.Gaussian`, `USQ.Planck`, `usqConvert`, `usqCouplings`).

## 4. Differential Geometry, Principal Frame Bundles & Cartan GR (`manifold.wh`, `cartan.wh`)

- `makeChart`, `makeManifold`, `chartTransition`, `chartJacobian`, `pushforward`, `pullback1Form`, `metricAt`, `invMetricAt`.
- Built-ins: `sphereManifold`, `torusManifold`, `hyperbolicPlane`, `schwarzschildManifold`, `schwarzschildFrameBundle`.
- Exact AD/Levi-Civita curvature: `christoffelAt`, `riemannAt`, `ricciAt`, `ricciScalarAt`, `einsteinAt`, `kretschmannAt`.
- Cartan frames & motion: `makeFrameBundle`, `coframeAt`, `cartanSpinConnection` (matrices + $\mathfrak{spin}(p,q)$ bivectors), `cartanTorsionNorm`, `cartanCurvatureFrames`, `geodesicSolve`, `parallelTransport`, `tangentDot`.

## 5. Simplicial Complexes, DEC / FEEC & PDEs (`mesh.wh`, `pde.wh`)

- Meshes: `makeTriMesh`, `gridMesh2D`, `periodicTorusMesh`, `icosphereMesh`, `annulusMesh`, `diskMesh`.
- Topology & DEC: `eulerChar`, `meshBettiNumbers`, `decD0`/`1`, `decStar0`/`1`/`2`, `decCodiff1`/`2`, `decLaplacian0`, `decHodgeDecompose`.
- PDEs: `decPoissonSolve`, `decHeatSolve`, `decWaveSolve`, `decMaxwellSolve`, `decNavierStokes2D`.

## 6. Vector SVG Plotting, FFT, Exact-AD Optimization & HMC (`plot.wh`, `curves.wh`, `fft.wh`, `optim.wh`, `stats.wh`)

- Plotting: `plotLines2D`, `plotCurveWithArrows2D`, `plotStream2D`, `plotMesh2D`, `plotLines3D`, `plotWireframe3D`, `plotMesh3D`, `plotStream3D`, `plotSurfaceStream3D`, `plotScene3D`, `plotGrid`, `savePlot`.
- Curves/Surfaces: `curveGeometry2D`, `planeCurveFromCurvature`, `bishopFrame3D`, `evalSurfaceDiffGeom`, `gaussLinkNumber`, `lieBracket2`, `lieBracket3`, `daRiosEvolve`, `diskNeumannEigenmodes`, `naca4Airfoil`.
- FFT: `complexArr`, `fft`, `ifft`, `rfft`, `fftAbs`, `fftPowerSpectrum`, `fftFreq`, `fftConvolve`, `spectralDeriv`, `spectralBurgersSolve`, `fft2D`, `ifft2D`.
- Optimization: `bisectRoot`, `brentRoot`, `newtonRoot1D`, `newtonSystem`, `bfgsMinimize`, `lbfgsMinimize`, `nelderMeadMinimize`, `levenbergMarquardt`.
- Stats & HMC: `rngNext`, `rngNormal`, `rngUniformVec`, `rngNormalVec`, `statMean`, `statVar`, `statStd`, `statCov`, `statCorr`, `statErf`, `logGamma`, `normalPdf`, `normalCdf`, `gammaLogPdf`, `olsFit`, `mhSample`, `hmcSample`.

## 7. Spectral Frontiers: Complex LA, `BigFloat`, NCG, Quantum, Tropical, Cohomology & Zeta

- Complex/Hermitian LA (`complex_la.wh`): `cmat`, `ceye`, `cdiag`, `ctoeplitz`, `eigHerm`, `svdComplex`, `cmatOpNorm`, `cmatFuncHerm`, `cmatExpIHerm`, `cmatPowIHerm`, `cmatKron`, `cmatPartialTraceA`/`B`, `†` (`cmatDag`).
- Arbitrary-precision `BigFloat` (`bigfloat.wh`): `bf`, `bf256`, `bf512`, `bfPi`, `bfToStr`, `bfGaussLegendre`, `bfEigSym`, `bfLinSolve` (polymorphic `+ - * / ^ exp log sin cos sqrt abs`).
- Spectral Geometry & NCG (`spectral.wh`, `spec/ncg.wh`): `twoPointTriple`, `koDim6FermionTriple`, `verifySpectralTriple`, `innerFluctuationReal`, `connesDistanceSpan`, `circleTruncatedDistance`, `entropicSpectralAction`, `podlesSphereSpectrum`, `ncTorusClockShift`, `harperOperator`, `ncTorusMode`/`Mul`/`Deriv`/`Cyclic2Cocycle`.
- Quantum & Modular Flow (`quantum.wh`): `bellDensity`, `chshExpectation`, `schmidtDecompose`, `vonNeumannEntropy`, `quantumRelativeEntropy`, `quantumMutualInfo`, `gibbsState`, `gibbsThermo`, `modularFlow`, `connesCocycle`.
- Tropical Semifield (`tropical.wh`, `spec/semiring.wh`): `trop`, `maslovAdd`, `logMaslovAdd`, `tropMatMul`, `tropBidet`, `tropCharPoly`, `tropEvalMatPoly`, `legendreTransform`.
- Cohomology & Zeta (`cohomology.wh`, `zeta.wh`): `hochschildB1`/`B2`, `chernConnesPair0Exact`, `quantizedDiff`, `fredholmCocycle1`/`2`, `dixmierTracePartial`, `connesWilsonPi`, `riemannPiExplicit`, `prolateEvenSystem`, `bfProlateFuchsLadder`, `bfWeilEvenSpectrum`, `weilGroundMellin`.
- Unified SM/Pati–Salam Spectral Synthesis (`sm_spectral.wh`): `makeSM32Triple`, `smUnimodularHypercharges`, `smDirac96AndAction`, `smSpectralActionRG`, `bfSeesawSpectrum`, `verifyHigherHeisenberg4D`.

## 8. Exact Physics Algebras & Literate Wombat4 (`--literate`)

- `wlib/spec/{lie,sm,symbolic,octonion,e7}.wh`: `Cl11_1`, `wittPair`, `spinorBasis`, `BosonicString`, `Virasoro`, `STAC`, `octG2Derivations`, `octSU3Derivations`, `e7Roots`, `e7Branch3Gen`.
- Literate directives (`#%`): `@title`, `@author`, `@date`, `@hide`/`@show`, `@eval <tex> = <var>`, `@verify <tex> : <bool>`, `@table H1 | H2 : <list>`, `@figure <caption_tex> : <plotVar>`, inline `@{var}`.
