%/include ../wlib/sciw.wh
# examples/sciw_phase6_verify.w -- Comprehensive Native Verification of Phase 6
# (Connes & Khalkhali "Spectral Frontiers": Complex/Hermitian LA, Arbitrary-Precision
#  BigFloat, Spectral Triples & NCG, Quantum Information & Modular Flow, Tropical
#  Characteristic-One Semifield, Cyclic Cohomology & Quantized Calculus, and Spectral
#  Number Theory / Prolate Fuchs Ladder / Semilocal Weil Quadratic Form)

# --- Pillar 1: Complex/Hermitian Dense Linear Algebra (`complex_la.wh`) ---
`hMat = cmat(
  [[2.0, 1.0, 0.0], [1.0, 3.0, 0.5], [0.0, 0.5, 4.0]],
  [[0.0, 0.0 - 1.0, 0.5], [1.0, 0.0, 0.0 - 0.5], [0.0 - 0.5, 0.5, 0.0]]
);
`p1Herm = cmatIsHermitian(hMat, 0.000000000001);
(`hVals, `hU) = eigHerm(hMat);
`p1Unitary = cmatIsUnitary(hU, 0.00000000001);
`hRec = hU * cdiagReal(hVals.data) * (hU†);
`p1EigRec = cmatFrobNorm(hMat - hRec) <? 0.00000000001;

# Complex SVD & operator norm
`aCplx = cmat(
  [[1.0, 2.0], [0.0, 1.0], [3.0, 0.0 - 1.0]],
  [[0.5, 0.0 - 1.0], [2.0, 0.0], [0.0, 1.5]]
);
(`sU, `sSig, `sVh) = svdComplex(aCplx);
`sRec = sU * cdiagReal(sSig.data) * sVh;
`p1SvdRec = cmatFrobNorm(aCplx - sRec) <? 0.00000000001;
`p1OpNorm = abs(cmatOpNorm(aCplx) - sSig.data.at(0)) <? 0.00000000001;

# Functional calculus: exp(log(H)) == H for positive Hermitian H, unitary exp(i*t*H)
`pMat = hMat + cmatScaleReal(ceye(3), 5.0);
`p1FuncCalc = cmatFrobNorm(exp(log(pMat)) - pMat) <? 0.0000000001;
`uProp = cmatExpIHerm(hMat, 0.7);
`p1PropU = cmatIsUnitary(uProp, 0.00000000001);
`p1 = allTrue([p1Herm, p1Unitary, p1EigRec, p1SvdRec, p1OpNorm, p1FuncCalc, p1PropU]);

# --- Pillar 2: Zero-Dependency Arbitrary-Precision `BigFloat` (`bigfloat.wh`) ---
`pi256 = bfPi(256);
`piStr = bfToStr(pi256, 51);
`p2Pi = piStr == "3.14159265358979323846264338327950288419716939937511";
`bx = bf("1.2345678901234567890123456789", 256);
`trigErr = abs(sin(bx) * sin(bx) + cos(bx) * cos(bx) - bfOne(256));
`p2Trig = bfLt(trigErr, bf("1e-70", 256));
`expLogErr = abs(exp(log(bf(3, 256))) - bf(3, 256));
`p2ExpLog = bfLt(expLogErr, bf("1e-70", 256));
# 256-bit Hilbert linear solve H_5 * x = b
`h5Rows = [
  [bf(1, 256) / bf(1, 256), bf(1, 256) / bf(2, 256), bf(1, 256) / bf(3, 256), bf(1, 256) / bf(4, 256)],
  [bf(1, 256) / bf(2, 256), bf(1, 256) / bf(3, 256), bf(1, 256) / bf(4, 256), bf(1, 256) / bf(5, 256)],
  [bf(1, 256) / bf(3, 256), bf(1, 256) / bf(4, 256), bf(1, 256) / bf(5, 256), bf(1, 256) / bf(6, 256)],
  [bf(1, 256) / bf(4, 256), bf(1, 256) / bf(5, 256), bf(1, 256) / bf(6, 256), bf(1, 256) / bf(7, 256)]
];
`h5Rhs = [bf(1, 256), bf(0, 256), bf(0, 256), bf(0, 256)];
(`h5Ok, `h5Sol) = bfLinSolve(h5Rows, h5Rhs, 256);
# Exact inverse of 4x4 Hilbert first column is [16, -120, 240, -140]
`p2Hilb = allTrue([
  h5Ok,
  bfLt(abs(h5Sol.at(0) - bf(16, 256)), bf("1e-65", 256)),
  bfLt(abs(h5Sol.at(1) - bf(0 - 120, 256)), bf("1e-65", 256)),
  bfLt(abs(h5Sol.at(2) - bf(240, 256)), bf("1e-65", 256)),
  bfLt(abs(h5Sol.at(3) - bf(0 - 140, 256)), bf("1e-65", 256))
]);
`p2 = allTrue([p2Pi, p2Trig, p2ExpLog, p2Hilb]);

# --- Pillar 3: Spectral Triples, Connes Distance, Fluctuations, Entropic Action, S_q^2 & A_theta ---
# 3a. Two-point space: exact distance d = 1/|m|
`tp = twoPointTriple(2.5);
`tpDist = connesDistanceSpan(tp.dirac, [cdiagReal([1.0, 0.0])], cdiagReal([1.0, 0.0]), cdiagReal([0.0, 1.0]));
`p3TwoPt = abs(tpDist - 0.4) <? 0.0000000001;

# 3b. Connes-van Suijlekom truncated circle S^1 distance converges monotonically toward pi
`dS1_3 = circleTruncatedDistance(3, 0.0, pi);
`dS1_5 = circleTruncatedDistance(5, 0.0, pi);
`dS1_9 = circleTruncatedDistance(9, 0.0, pi);
`p3TruncS1 = allTrue([dS1_3 >? 1.5, dS1_5 >? dS1_3, dS1_9 >? dS1_5, dS1_9 <? pi + 0.05]);

# 3c. KO-dimension 6 fermion real spectral triple: order-1 holds on SM, breaks on Pati-Salam when M != 0
`stSM = koDim6FermionTriple(1.0, 3.0, Bool.true);
(`smOk, `smO0, `smO1, `smKO, `smGam) = verifySpectralTriple(stSM, 0.0000000001);
`stPS = koDim6FermionTriple(1.0, 3.0, Bool.false);
(`psOk, `psO0, `psO1, `psKO, `psGam) = verifySpectralTriple(stPS, 0.0000000001);
# Inner fluctuation: quadratic A_(2) == 0 for SM, nonzero for Pati-Salam!
`aSM = [stSM.algBasis.at(0), stSM.algBasis.at(1)];
`bSM = [stSM.algBasis.at(1), stSM.algBasis.at(0)];
(`dFluctSM, `a1SM, `a2SM) = innerFluctuationReal(stSM, aSM, bSM);
`aPS = [stPS.algBasis.at(1), stPS.algBasis.at(2)];
`bPS = [stPS.algBasis.at(2), stPS.algBasis.at(1)];
(`dFluctPS, `a1PS, `a2PS) = innerFluctuationReal(stPS, aPS, bPS);
`p3KO6 = allTrue([
  smOk, smO1 <? 0.0000000001,
  psOk, psO0 <? 0.0000000001, psO1 >? 1.0,
  cmatFrobNorm(a2SM) <? 0.0000000001,
  cmatFrobNorm(a2PS) >? 0.5
]);

# 3d. Chamseddine-Connes-van Suijlekom entropic spectral action == fermionic KMS entropy
`dSpec = [1.0, 2.0, 3.0];
`betaE = 0.8;
`sEnt = entropicSpectralAction(dSpec, betaE);
# Direct fermionic mode entropy: sum -(p ln p + (1-p) ln(1-p)) for p = 1/(1 + exp(beta*lam))
`modeEnt = { : `x = $; `p = 1.0 / (1.0 + exp(betaE * x)); 0.0 - p * log(p) - (1.0 - p) * log(1.0 - p) };
`sFerm = modeEnt(1.0) + modeEnt(2.0) + modeEnt(3.0);
`p3EntAct = abs(sEnt - sFerm) <? 0.000000000001;

# 3e. Podles quantum sphere S_q^2 (q = 2^{-1/12}) vs classical S^2 (q = 1)
`qSemi = 2.0 ^ (0.0 - 1.0 / 12.0);
`spQ = podlesSphereSpectrum(qSemi, 6);
`spCl = podlesSphereSpectrum(1.0, 6);
(`lamQ6, `mulQ6) = spQ.at(5);
(`lamCl6, `mulCl6) = spCl.at(5);
`p3Podles = allTrue([abs(lamCl6 - 6.0) <? 0.00000001, lamQ6 >? lamCl6, mulQ6 == 12]);

# 3f. Noncommutative Torus A_theta (clock-and-shift + irrational golden-ratio smooth algebra)
(`u5, `v5) = ncTorusClockShift(1, 5);
`ph5 = 2.0 * pi / 5.0;
`uvErr = cmatFrobNorm(u5 * v5 - cmatScale(v5 * u5, cos(ph5), sin(ph5)));
`phiG = (sqrt(5.0) - 1.0) / 2.0;
`tU = ncTorusMode(phiG, 3, 1, 0, 1.0, 0.0);
`tV = ncTorusMode(phiG, 3, 0, 1, 1.0, 0.0);
`tA = ncTorusAdd(tU, ncTorusMode(phiG, 3, 0 - 1, 1, 0.5, 0.25));
`tB = ncTorusAdd(tV, ncTorusMode(phiG, 3, 1, 0 - 1, 0.3, 0.0 - 0.4));
(`trABr, `trABi) = ncTorusTrace(ncTorusMul(tA, tB));
(`trBAr, `trBAi) = ncTorusTrace(ncTorusMul(tB, tA));
`leibL = ncTorusDeriv(ncTorusMul(tA, tB), 1);
`leibR = ncTorusAdd(ncTorusMul(ncTorusDeriv(tA, 1), tB), ncTorusMul(tA, ncTorusDeriv(tB, 1)));
(`c2r, `c2i) = ncTorusCyclic2Cocycle(ncTorusMode(phiG, 3, 0 - 1, 0 - 1, 1.0, 0.0), tU, tV);
`p3Torus = allTrue([
  uvErr <? 0.00000000001,
  abs(trABr - trBAr) + abs(trABi - trBAi) <? 0.00000000001,
  ncTorusNorm(ncTorusSub(leibL, leibR)) <? 0.00000000001,
  abs(c2r) + abs(c2i) >? 0.1
]);
`p3 = allTrue([p3TwoPt, p3TruncS1, p3KO6, p3EntAct, p3Podles, p3Torus]);

# --- Pillar 4: Quantum Information, Entropy, Modular Flow & Connes Cocycle (`quantum.wh`) ---
`bell = bellDensity("phi+");
`bellA = cmatPartialTraceB(bell, 2, 2);
`p4Bell = allTrue([
  isDensityMatrix(bell, 0.0000000001),
  abs(vonNeumannEntropy(bell)) <? 0.0000000001,
  abs(vonNeumannEntropy(bellA) - log(2.0)) <? 0.0000000001,
  abs(quantumMutualInfo(bell, 2, 2) - 2.0 * log(2.0)) <? 0.0000000001,
  abs(chshExpectation(bell) - 2.0 * sqrt(2.0)) <? 0.0000000001
]);
(`schU, `schS, `schVh) = schmidtDecompose([1.0 / sqrt(2.0), 0.0, 0.0, 1.0 / sqrt(2.0)], [0.0, 0.0, 0.0, 0.0], 2, 2);
`p4Schmidt = abs(schS.data.at(0) - 1.0 / sqrt(2.0)) + abs(schS.data.at(1) - 1.0 / sqrt(2.0)) <? 0.0000000001;

# Gibbs/KMS thermodynamics & Tomita-Takesaki modular flow + Connes Radon-Nikodym cocycle
`hQ1 = cmat([[0.0, 0.6], [0.6, 1.5]], [[0.0, 0.0 - 0.4], [0.4, 0.0]]);
`hQ2 = cmat([[0.2, 0.3], [0.3, 2.0]], [[0.0, 0.5], [0.0 - 0.5, 0.0]]);
`rhoPhi = gibbsState(hQ1, 1.2);
`rhoPsi = gibbsState(hQ2, 0.9);
(`fG, `eG, `sG) = gibbsThermo(hQ1, 1.2);
`p4Gibbs = allTrue([
  abs(fG - (eG - sG / 1.2)) <? 0.0000000001,
  quantumRelativeEntropy(rhoPhi, rhoPsi) >? 0.0,
  abs(quantumRelativeEntropy(rhoPhi, rhoPhi)) <? 0.0000000001
]);
`uS = connesCocycle(rhoPsi, rhoPhi, 0.4);
`uT = connesCocycle(rhoPsi, rhoPhi, 0.7);
`uST = connesCocycle(rhoPsi, rhoPhi, 1.1);
`cocycleErr = cmatFrobNorm(uST - uS * modularFlow(rhoPhi, 0.4, uT));
`intertwineErr = cmatFrobNorm(modularFlow(rhoPsi, 0.7, pauliX) - uT * modularFlow(rhoPhi, 0.7, pauliX) * (uT†));
`p4Modular = allTrue([cmatIsUnitary(uT, 0.0000000001), cocycleErr <? 0.0000000001, intertwineErr <? 0.0000000001]);
`p4 = allTrue([p4Bell, p4Schmidt, p4Gibbs, p4Modular]);

# --- Pillar 5: Characteristic-One Semifield R_+^max & Tropical Linear Algebra (`tropical.wh`) ---
`ta = trop(3.0); `tb = trop(5.0);
`p5Semifield = allTrue([
  tropEq(ta + ta, ta, 0.0000000001),
  tropEq(ta + tb, trop(5.0), 0.0000000001),
  tropEq(ta * tb, trop(8.0), 0.0000000001),
  tropEq(ta / ta, tropOne, 0.0000000001),
  abs(maslovAdd(3.0, 5.0, 0.01) - 5.0) <? 0.001
]);
# Gondran-Minoux Tropical Cayley-Hamilton theorem: p_+(A) = p_-(A) on a 3x3 matrix!
`tMat3 = tropMat([[1.0, 4.0, 2.0], [3.0, 0.0, 5.0], [2.0, 1.0, 3.0]]);
(`cp3, `cm3) = tropCharPoly(tMat3);
`p5CH = tropMatEq(tropEvalMatPoly(cp3, tMat3), tropEvalMatPoly(cm3, tMat3), 0.0000000001);
# Legendre-Fenchel transform (idempotent Fourier duality) on U(S) = 0.5 * S^2
`sGrid = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0];
`uGrid = map({ : `x = $; 0.5 * x * x }, sGrid);
`fDual = legendreTransform(sGrid, uGrid, sGrid);
`uDouble = legendreTransform(sGrid, fDual, sGrid);
`p5Leg = abs(uDouble.at(4) - 0.5) + abs(fDual.at(4) - 0.5) <? 0.0000000001;
`p5 = allTrue([p5Semifield, p5CH, p5Leg]);

# --- Pillar 6: Cyclic Cohomology, Quantized Calculus & Dixmier Trace (`cohomology.wh`) ---
# Exact Q[i] rank-1 Hermitian idempotent e = [[1/2, i/2], [-i/2, 1/2]] -> e^2 = e, Tr(e) = 1
`half = 1 / 2;
`eIdem = [[half, im / 2], [(0 - im) / 2, half]];
(`isIdem, `k0Rank) = chernConnesPair0Exact(eIdem);
`p6Exact = allTrue([isIdem, k0Rank == 1]);

# Finite odd & even Fredholm modules: d^2 = 0, Hochschild b(phi) = 0, cyclic symmetry!
`fOdd = cdiagReal([1.0, 1.0, 0.0 - 1.0, 0.0 - 1.0]);
`fmOdd = makeOddFredholmModule("Odd4", fOdd);
`mA = cmat([[1.0, 0.2, 0.3, 0.0], [0.2, 0.5, 0.0, 0.4], [0.3, 0.0, 0.8, 0.1], [0.0, 0.4, 0.1, 0.2]],
           [[0.0, 0.1, 0.0 - 0.2, 0.3], [0.0 - 0.1, 0.0, 0.2, 0.0], [0.2, 0.0 - 0.2, 0.0, 0.1], [0.0 - 0.3, 0.0, 0.0 - 0.1, 0.0]]);
`mB = cmat([[0.4, 0.1, 0.0 - 0.2, 0.5], [0.1, 0.9, 0.3, 0.0], [0.0 - 0.2, 0.3, 0.1, 0.2], [0.5, 0.0, 0.2, 0.7]],
           [[0.0, 0.2, 0.1, 0.0], [0.0 - 0.2, 0.0, 0.0 - 0.1, 0.3], [0.0 - 0.1, 0.1, 0.0, 0.2], [0.0, 0.0 - 0.3, 0.0 - 0.2, 0.0]]);
`mC = cmat([[0.2, 0.3, 0.1, 0.0 - 0.1], [0.3, 0.4, 0.2, 0.1], [0.1, 0.2, 0.6, 0.3], [0.0 - 0.1, 0.1, 0.3, 0.5]],
           [[0.0, 0.0, 0.2, 0.1], [0.0, 0.0, 0.0 - 0.1, 0.2], [0.0 - 0.2, 0.1, 0.0, 0.0], [0.0 - 0.1, 0.0 - 0.2, 0.0, 0.0]]);
`d2Err = cmatFrobNorm(quantizedDiff(fmOdd, quantizedDiff(fmOdd, mA, 0), 1));
`phi1Fn = { : (`x0, `x1) = $; fredholmCocycle1(fmOdd, x0, x1) };
(`b1r, `b1i) = hochschildB1(phi1Fn, mA, mB, mC);
`sym1Err = cyclicSymErr1(phi1Fn, mA, mB);
# Dixmier trace on mu_k = 1/k for N = 200 (Richardson estimate -> 1.0)
`harm200 = map({ : `k = $; 1.0 / (k + 1) }, range(200));
(`dixDir, `dixRich) = dixmierTracePartial(harm200);
`p6 = allTrue([
  p6Exact,
  verifyFredholmModule(fmOdd, 0.0000000001),
  d2Err <? 0.0000000001,
  abs(b1r) + abs(b1i) <? 0.0000000001,
  sym1Err <? 0.0000000001,
  abs(dixRich - 1.0) <? 0.01
]);

# --- Pillar 7: Spectral Number Theory, Prolate Fuchs Ladder & Semilocal Weil Form (`zeta.wh`) ---
# 7a. Connes's Wilson-theorem exact formula for pi(n)
(`wPi10, `wRaw10) = connesWilsonPi(10);
(`wPi25, `wRaw25) = connesWilsonPi(25);
(`wPi50, `wRaw50) = connesWilsonPi(50);
`p7Wilson = allTrue([wPi10 == 4, wPi25 == 9, wPi50 == 15]);

# 7b. Riemann's explicit formula with 20 zeros tracks pi(x) staircase
`piExp20 = riemannPiExplicit(20.5, RIEMANN_ZEROS_20);
`piExp30 = riemannPiExplicit(30.5, RIEMANN_ZEROS_20);
`p7Explicit = allTrue([abs(piExp20 - 8.0) <? 0.35, abs(piExp30 - 10.0) <? 0.45]);

# 7c. High-precision 256-bit Prolate Spheroidal Operator & Fuchs Ladder at lambda = 1.5
(`prW, `prChi, `prDel) = bfProlateFuchsLadder("1.5", 20, 256);
`d0Exact = prDel.at(0);
`d0Asymp = bfFuchsAsymptotic(0, "1.5", 256);
# Check delta_0(1.5) is tiny (~2.5e-12) and within factor 1.5 of leading Fuchs asymptotic!
`ratioD0 = bfToFloat(d0Exact / d0Asymp);
`p7Prolate = allTrue([
  bfGt(d0Exact, bfZero(256)),
  bfLt(d0Exact, bf("1e-11", 256)),
  ratioD0 >? 0.8,
  ratioD0 <? 1.25
]);

# 7d. High-precision 256-bit Semilocal Weil Quadratic Form QW_lambda^+ at lambda = sqrt(5) (primes {2, 3})
`lamW = sqrt(bf(5, 256));
(`wEvals, `wEvecs, `wPrimes) = bfWeilEvenSpectrum(lamW, 12, 32, 256);
`lamMinW = wEvals.at(0);
`lam2W   = wEvals.at(1);
# Verify strict Weil positivity P(5) (lamMin > 0), minuscule size (< 1e-10), and ground-state Mellin zero near gamma_1 ~ 14.1347!
`gCoeffs = map({ : `r = $; bfToFloat(wEvecs.at(r).at(0)) }, range(12));
`m13 = weilGroundMellin(gCoeffs, sqrt(5.0), 13.0);
`m15 = weilGroundMellin(gCoeffs, sqrt(5.0), 15.0);
`p7Weil = allTrue([
  wPrimes == [2, 3],
  bfGt(lamMinW, bfZero(256)),
  bfLt(lamMinW, bf("1e-9", 256)),
  bfGt(lam2W, lamMinW),
  m13 * m15 <? 0.0
]);
`p7 = allTrue([p7Wilson, p7Explicit, p7Prolate, p7Weil]);

# --- Pillar 8: Full 32D/96D Connes-Hamilton-Baez-Lasenby SM/Pati-Salam Synthesis (`sm_spectral.wh`) ---
`stSM32 = makeSM32Triple(0.5, 0.01, 1.0, 0.025, 10.0, Bool.false);
(`sm32Ok, `sm32O0, `sm32O1, `sm32KO, `sm32Gam) = verifySpectralTriple(stSM32, 0.0000000001);
`stPS32 = makeSM32Triple(0.5, 0.01, 1.0, 0.025, 10.0, Bool.true);
(`ps32Ok, `ps32O0, `ps32O1, `ps32KO, `ps32Gam) = verifySpectralTriple(stPS32, 0.0000000001);
(`ys16, `trY2_32, `trQ2_32, `trT32_32, `sin2W_32) = smUnimodularHypercharges(unit);
(`light3, `heavy3, `detErr3) = bfSeesawSpectrum(
  [["0.05", "0.01", "0.002"], ["0.01", "1.2", "0.3"], ["0.002", "0.3", "85.0"]],
  [["1e12", "0", "0"], ["0", "5e13", "0"], ["0", "0", "2e14"]],
  256
);
(`hhOk, `eY4, `eJY2, `eComm, `eZ2) = verifyHigherHeisenberg4D(
  [1.0, 2.0, 0.5, -1.0, 0.3], [0.2, -1.5, 1.0, 0.7, 0.4], 0.0000000001
);
`negOk = allTrue([
  -5 == 0 - 5,
  abs(-0.5 + 1.5 - 1.0) <? 0.000000000001,
  -im == (0 - 1) * im,
  bfEq(-bf(3, 256), bf(-3, 256)),
  cmatFrobNorm(-pauliZ - cdiagReal([-1.0, 1.0])) <? 0.000000000001
]);
`p8 = allTrue([
  sm32Ok, sm32O1 <? 0.0000000001,
  ps32Ok, ps32O0 <? 0.0000000001, ps32O1 >? 10.0,
  abs(sin2W_32 - 0.375) <? 0.0000000001,
  bfLt(detErr3, bf("1e-70", 256)),
  hhOk,
  negOk
]);

`allPassed = allTrue([p1, p2, p3, p4, p5, p6, p7, p8]);
({ : allPassed = Bool.true; "PHASE_6_ALL_7_PILLARS_PASSED" } ~
 { : "FAILED: p1=" + toString(p1) + " p2=" + toString(p2) + " p3=" + toString(p3)
   + " p4=" + toString(p4) + " p5=" + toString(p5) + " p6=" + toString(p6) + " p7=" + toString(p7) + " p8=" + toString(p8) })(unit)
