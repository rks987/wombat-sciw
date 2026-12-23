%/include ../wlib/sciw.wh
# examples/sciw_phase01_verify.w -- Comprehensive Phase 0 + Phase 1 Verification Suite
#
# Tests every Phase 0 (unboxed C99 numerics, Shewchuk exact sum, outward-rounded
# Intervals, einsum, Cholesky/QR/SymEig/SVD, SparseCSR + CG/BiCGSTAB) and Phase 1
# (general non-diagonal MetricTensor, null-split CGA, Dual/Mother/DirectSum spaces,
# SubspaceEmbed, metric Hodge star ⋆, closed-form rotor/boost/PGA3 screw log & sqrt,
# blade factorization, general grade-k AltTensor bridge, simplicial ∂ & δ) feature!

# --- Helper for approximate float equality ---
`approxEq = { : (`a, `b, `eps) = $;
  ({ : abs(a - b) <= eps; Bool.true } ~ { : Bool.false })(unit)
};

# =========================================================================
# PHASE 0: Unboxed C99 Numerics, Shewchuk Sum, Intervals, Decompositions, Sparse
# =========================================================================

# 1. True Shewchuk exact single-rounding summation on flat repeating `+`/`-` chain
`big = 10.0 ^ 100;
`shewchuk_val = big + 1.0 - big;
`shewchuk_ok = approxEq(shewchuk_val, 1.0, 0.000000000001);

# 2. Outward-rounded validated Intervals (+ SI unit composition!)
`iv2 = ivPoint(2.0);
`ivSqrt2 = sqrt(iv2);
`ivBack2 = ivSqrt2 ^ 2;
`ivTrig = sin(ivPoint(pi / 6.0));
`ivVel = (ivMake(9.9, 10.1) * m) / (2.0 * s);
`ivVelVal = valueIn(ivVel, m / s);
`interval_ok = allTrue([
  ivContains(ivBack2, 2.0),
  ivWidth(ivBack2) >? 0.0,
  ivWidth(ivBack2) <? 0.000000000001,
  ivContains(ivTrig, 0.5),
  ivContains(ivVelVal, 5.0),
  ivContains(ivMake(1.0, 2.0) + ivMake(3.0, 4.0), 5.0)
]);

# 3. General Einstein Summation (`einsum`)
`A2 = mat([[1.0, 2.0], [3.0, 4.0]]);
`B2 = mat([[5.0, 6.0], [7.0, 8.0]]);
`einMul = einsum("ij,jk->ik", A2, B2);
`einTr  = einsum("ii->", A2);
`einT   = einsum("ij->ji", A2);
`T3 = tensor([2, 2, 2], ["up", "down", "down"], [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
`ein3 = einsum("ijk,jk->i", T3, A2);
`einsum_ok = allTrue([
  norm(einMul - A2 * B2) <? 0.000000000001,
  approxEq(einTr, 5.0, 0.000000000001),
  einT.data == A2ᵀ.data,
  approxEq(ein3.data.at(0), 30.0, 0.000000000001),
  approxEq(ein3.data.at(1), 70.0, 0.000000000001)
]);

# 4. Cholesky, QR, Symmetric Eigendecomposition, and SVD (tall & wide!)
`SPD = mat([[4.0, 2.0, 1.0], [2.0, 5.0, 2.0], [1.0, 2.0, 6.0]]);
`Lchol = cholesky(SPD);
`chol_ok = norm(Lchol * Lcholᵀ - SPD) <? 0.00000000001;

`M43 = mat([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 10.0], [2.0, -1.0, 3.0]]);
(`Qmat, `Rmat) = qr(M43);
`qr_ok = allTrue([
  norm(Qmatᵀ * Qmat - eye(3)) <? 0.00000000001,
  norm(Qmat * Rmat - M43) <? 0.00000000001
]);

(`evals, `evecs) = eigSym(SPD);
`diagEval = mat([
  [evals.data.at(0), 0.0, 0.0],
  [0.0, evals.data.at(1), 0.0],
  [0.0, 0.0, evals.data.at(2)]
]);
`eig_ok = allTrue([
  norm(evecsᵀ * evecs - eye(3)) <? 0.00000000001,
  norm(SPD * evecs - evecs * diagEval) <? 0.00000000001
]);

(`U43, `S43, `Vt43) = svd(M43);
`Sig43 = mat([
  [S43.data.at(0), 0.0, 0.0],
  [0.0, S43.data.at(1), 0.0],
  [0.0, 0.0, S43.data.at(2)]
]);
`M34 = M43ᵀ;
(`U34, `S34, `Vt34) = svd(M34);
`Sig34 = mat([
  [S34.data.at(0), 0.0, 0.0],
  [0.0, S34.data.at(1), 0.0],
  [0.0, 0.0, S34.data.at(2)]
]);
`svd_ok = allTrue([
  norm(U43 * Sig43 * Vt43 - M43) <? 0.00000000001,
  norm(U34 * Sig34 * Vt34 - M34) <? 0.00000000001,
  approxEq(S43.data.at(0), S34.data.at(0), 0.00000000001)
]);

# 5. Sparse CSR + Krylov Solvers (CG on SPD Poisson, BiCGSTAB on non-symmetric!)
`Pois5 = mat([
  [ 2.0, -1.0,  0.0,  0.0,  0.0],
  [-1.0,  2.0, -1.0,  0.0,  0.0],
  [ 0.0, -1.0,  2.0, -1.0,  0.0],
  [ 0.0,  0.0, -1.0,  2.0, -1.0],
  [ 0.0,  0.0,  0.0, -1.0,  2.0]
]);
`spPois = sparseFromDense(Pois5, 0.000000000001);
`rhs5 = vec([1.0, 2.0, 3.0, 4.0, 5.0]);
`xCG = cgSolve(spPois, rhs5, 0.000000000001, 50);
`xCG_mf = cgSolve({ : spmv(spPois, $) }, rhs5, 0.000000000001, 50);
`NonSym = mat([
  [ 4.0, -1.0,  0.5],
  [ 2.0,  5.0, -1.0],
  [-1.0,  1.0,  6.0]
]);
`spNS = sparseFromDense(NonSym, 0.000000000001);
`rhs3 = vec([7.0, 11.0, 13.0]);
`xBiCG = bicgstabSolve(spNS, rhs3, 0.000000000001, 50);
`sparse_ok = allTrue([
  norm(spPois * xCG - rhs5) <? 0.0000000001,
  norm(spPois * xCG_mf - rhs5) <? 0.0000000001,
  norm(spNS * xBiCG - rhs3) <? 0.0000000001,
  norm(sparseToDense(spPois) - Pois5) <? 0.000000000001
]);

# =========================================================================
# PHASE 1: DirectSum.jl + Grassmann.jl Parity
# =========================================================================

# 6. General Non-Diagonal Symmetric MetricTensor(g) + Hodge Star + Musical Maps (♭/♯)
`gMat = mat([[2.0, 1.0], [1.0, 3.0]]);
`G2 = metricSpace(gMat, "G2");
`GA2 = makeSpaceAlg(G2);
`ge0 = GA2.e0; `ge1 = GA2.e1;
# Verify Clifford relations e_i * e_j + e_j * e_i = 2 g_ij
`ac00 = scalar(ge0 * ge0);
`ac11 = scalar(ge1 * ge1);
`ac01 = scalar(ge0 * ge1 + ge1 * ge0);
# Verify metric Hodge star ⋆ on non-diagonal metric: ⋆(⋆v) == -v in 2D Euclidean!
`hs0 = ⋆ge0;
`hss0 = ⋆hs0;
`hs1 = ⋆ge1;
`hss1 = ⋆hs1;
# Verify e_0 ∧ (⋆e_1) == g_{01} * (1/sqrt(det g)) * e_0 ∧ e_1
`detG = det(gMat);
`volG = GA2.I / sqrt(detG);
`hodgePairingErr = norm(ge0 ∧ hs1 - 1.0 * volG);
# Musical isomorphisms flat / sharp
`v2 = vec([3.0, -2.0]);
`v2Back = sharpCovec(G2, flatVec(G2, v2));
`metric_ok = allTrue([
  approxEq(ac00, 2.0, 0.000000000001),
  approxEq(ac11, 3.0, 0.000000000001),
  approxEq(ac01, 2.0, 0.000000000001),
  norm(hss0 + ge0) <? 0.000000000001,
  norm(hss1 + ge1) <? 0.000000000001,
  hodgePairingErr <? 0.000000000001,
  norm(v2Back - v2) <? 0.000000000001
]);

# 7. Explicit Null-Split Conformal Geometric Algebra CGA3 (e_o^2 = e_∞^2 = 0, e_o · e_∞ = -1)
`CGA_SP = cgaNullSpace(3, 0, "CGA3_Null");
`CGA = makeSpaceAlg(CGA_SP);
`Emink = CGA.eo ∧ CGA.einf;
`P1 = cgaNullPoint(CGA, [1.0, 2.0, 3.0]);
`P2 = cgaNullPoint(CGA, [4.0, 6.0, 3.0]);
# Euclidean distance^2 = (4-1)^2 + (6-2)^2 + (3-3)^2 = 9 + 16 = 25 = -2 * (P1 · P2)!
`cgaDistSq = -2.0 * scalar(P1 · P2);
`cga_ok = allTrue([
  isZero(CGA.eo * CGA.eo),
  isZero(CGA.einf * CGA.einf),
  approxEq(scalar(CGA.eo · CGA.einf), -1.0, 0.000000000001),
  approxEq(scalar(Emink * Emink), 1.0, 0.000000000001),
  isZero(P1 * P1),
  approxEq(cgaDistSq, 25.0, 0.000000000001)
]);

# 8. Direct Sum (U ⊕ W), Mother Space (V ⊕ V*), & Bidirectional Subspace Embeddings
`U2 = sigSpace(2, 0, 0, "R2");
`W1 = sigSpace(1, 0, 0, "R1");
`UplusW = U2 ⊕ W1;
`embU = subspaceEmbed(U2, UplusW, [0, 1]);
`AU = makeSpaceAlg(U2);
`xU = 2.0 * AU.e0 + 3.0 * AU.e1 + 4.0 * (AU.e0 ∧ AU.e1);
`yU = -1.0 * AU.e0 + 5.0 * AU.e1;
`embX = embedSpaceMV(embU, xU);
`embY = embedSpaceMV(embU, yU);
`embBack = projectSpaceMV(embU, embX);
`M4 = motherSpace(U2);
`AM4 = makeSpaceAlg(M4);
`directsum_ok = allTrue([
  UplusW.dim == 3,
  norm(embBack - xU) <? 0.000000000001,
  norm(embedSpaceMV(embU, xU * yU) - embX * embY) <? 0.000000000001,
  approxEq(scalar(AM4.e0 · AM4.e2), 1.0, 0.000000000001),
  approxEq(scalar(AM4.e0 · AM4.e3), 0.0, 0.000000000001)
]);

# 9. Metric Hodge Star `⋆` on Orthogonal VGA3 & 4D Minkowski STA
`staF = STA.e1 ∧ STA.e2;
`hodge_orth_ok = allTrue([
  norm((⋆e1) - (e2 ∧ e3)) <? 0.000000000001,
  norm((⋆(⋆(e1 ∧ e2))) - (e1 ∧ e2)) <? 0.000000000001,
  norm((⋆(⋆staF)) + staF) <? 0.000000000001,
  norm((⋆(⋆STA.e1)) - STA.e1) <? 0.000000000001
]);

# 10. Closed-Form Multivector `log`, `sqrt`, `sin`, `cos` (VGA3 Rotor, STA Boost & PGA3 Screw!)
`R3 = exp(-0.35 * (e1 ∧ e2) + 0.25 * (e2 ∧ e3));
`R3Back = exp(log(R3));
`R3Half = sqrt(R3);

`Bsta = exp(0.4 * (STA.e1 ∧ STA.e2));
`BstaBack = exp(log(Bsta));

`Mscrew = PGA3.translator(1.5, -2.0, 5.0) * PGA3.rotor(pi / 2.0, PGA3.e12);
`logScrew = log(Mscrew);
`MscrewBack = exp(logScrew);
`MscrewHalf = sqrt(Mscrew);

`Btrig = 0.7 * (e1 ∧ e2);
`trigId = (sin(Btrig) ^ 2) + (cos(Btrig) ^ 2);
`transcend_ok = allTrue([
  norm(R3Back - R3) <? 0.00000000001,
  norm(R3Half * R3Half - R3) <? 0.00000000001,
  norm(BstaBack - Bsta) <? 0.00000000001,
  norm(MscrewBack - Mscrew) <? 0.00000000001,
  norm(MscrewHalf * MscrewHalf - Mscrew) <? 0.00000000001,
  norm(trigId - VGA3.one) <? 0.00000000001
]);

# 11. Fontijne-Dorst Blade Factorization & General Grade-3 AltTensor Round-Trip
`vA = 1.0 * e1 + 2.0 * e2 - 1.0 * e3;
`vB = 3.0 * e1 - 1.0 * e2 + 2.0 * e3;
`blade2 = vA ∧ vB;
(`fScale, `fVecs) = factorize(blade2);
`rebuilt2 = fScale * (fVecs.at(0) ∧ fVecs.at(1));
`orthDot = scalar(fVecs.at(0) · fVecs.at(1));

`triV = 2.5 * (e1 ∧ e2 ∧ e3);
`triTen = multivectorToTensor(triV, 3);
`triBack = tensorToMultivector(triTen, VGA3);
`blade_ok = allTrue([
  fVecs.length == 2,
  norm(rebuilt2 - blade2) <? 0.00000000001,
  abs(orthDot) <? 0.00000000001,
  triTen.shape == [3, 3, 3],
  isAntisymmetric(triTen),
  norm(triBack - triV) <? 0.00000000001
]);

# 12. Oriented Simplicial Chains, Boundary ∂ & Coboundary δ (∂² = 0, δ² = 0)
`tet = simplex([0, 1, 2, 3]);
`bdTet = boundary(tet);
`bd2Tet = boundary(bdTet);
`tris = [simplex([0, 1, 2]), simplex([0, 1, 3]), simplex([0, 2, 3]), simplex([1, 2, 3])];
`edges = [simplex([0, 1]), simplex([0, 2]), simplex([0, 3]), simplex([1, 2]), simplex([1, 3]), simplex([2, 3])];
`f0 = 1.0 * simplex([0]) + 3.0 * simplex([1]) + 7.0 * simplex([2]) + 11.0 * simplex([3]);
`df0 = coboundary(edges, f0);
`d2f0 = coboundary(tris, df0);
`chain_ok = allTrue([
  bdTet.terms.length == 4,
  isZero(bd2Tet),
  df0.terms.length == 6,
  isZero(d2f0)
]);

`all_ok = allTrue([
  shewchuk_ok,
  interval_ok,
  einsum_ok,
  chol_ok,
  qr_ok,
  eig_ok,
  svd_ok,
  sparse_ok,
  metric_ok,
  cga_ok,
  directsum_ok,
  hodge_orth_ok,
  transcend_ok,
  blade_ok,
  chain_ok
]);

all_ok = Bool.true;
"PHASE_0_1_ALL_15_SUITES_PASSED"
