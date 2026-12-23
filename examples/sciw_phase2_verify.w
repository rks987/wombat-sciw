%/include ../wlib/sciw.wh
# examples/sciw_phase2_verify.w -- Comprehensive Phase 2 Verification Suite
#
# Tests every Phase 2 pillar live:
#   1. Fast Dual AD (deriv, gradFwd, jacobianFwd)
#   2. Constructive Levi-Civita Non-Archimedean Ordered Field R (Dan Piponi insight:
#      non-Archimedean total order, fractional Puiseux sqrt(eps)=eps^(1/2), 5th-order
#      derivatives, automatic L'Hopital 0/0 limits, and Dirac delta distribution!)
#   3. Categorical Reverse-Mode AD (Composable Differential Lenses + Wengert Tape)
#   4. Pure-Wombat4 Symbolic CAS (simplification, exact symDiff, symTaylor, LaTeX)
#   5. Exterior & Geometric Calculus (d, d^2==0, Hestenes ∇, Lie derivative, δ, Δ)
#   6. Pure Lazy Stream RK4, Adaptive RK4(5), AD-powered Symplectic Verlet & Lie-Group RK4
#   7. 11D Unified System of Quantities (SI, Planck, Hartree, Gaussian, Imperial, angles)

`approxEq = { : (`a, `b, `eps) = $;
  ({ : abs(a - b) <= eps; Bool.true } ~ { : Bool.false })(unit)
};

# =========================================================================
# 1. Fast Dual Numbers (Forward AD: deriv, gradFwd, jacobianFwd)
# =========================================================================
`fScalar = { : sin($ ^ 2) + exp(2.0 * $) };
`dfAt05 = deriv(fScalar, 0.5);
`dfExact05 = 2.0 * 0.5 * cos(0.25) + 2.0 * exp(1.0);

`fMulti = { : `x = $; sin(x.at(0) * x.at(1)) + exp(x.at(1) * x.at(2)) - (x.at(0) ^ 3) };
`gFwd = gradFwd(fMulti, [1.2, 0.7, -0.4]);

`fVec = { : `x = $; [x.at(0) * x.at(1), x.at(0) ^ 2 + sin(x.at(1))] };
`jac = jacobianFwd(fVec, [2.0, 0.5]);
`dual_ok = allTrue([
  approxEq(dfAt05, dfExact05, 0.00000000001),
  approxEq(jac.data.at(0), 0.5, 0.00000000001),
  approxEq(jac.data.at(1), 2.0, 0.00000000001),
  approxEq(jac.data.at(2), 4.0, 0.00000000001),
  approxEq(jac.data.at(3), cos(0.5), 0.00000000001)
]);

# =========================================================================
# 2. Constructive Levi-Civita Non-Archimedean Ordered Field R (`LCVal`)
# =========================================================================
`eps = lcEps(8);
`inf = lcInf(8);
`epsHalf = sqrt(eps);
`epsSq = eps * eps;
# Non-Archimedean total order: 0 < eps^2 < eps < eps^(1/2) < 1 < eps^(-1)
`lcOrderOk = allTrue([
  lcCmp(lcConst(0.0), epsSq) == -1,
  lcCmp(epsSq, eps) == -1,
  lcCmp(eps, epsHalf) == -1,
  lcCmp(epsHalf, lcConst(1.0)) == -1,
  lcCmp(lcConst(1.0), inf) == -1
]);
# Fractional Puiseux root: sqrt(eps) = eps^(1/2), sqrt(eps)^2 == eps
`lcRootOk = allTrue([
  approxEq(lcCoeff(epsHalf, 1, 2), 1.0, 0.00000000001),
  approxEq(lcCoeff(epsHalf * epsHalf, 1, 1), 1.0, 0.00000000001)
]);
# Exact 5th-order derivatives via Levi-Civita series!
`d5Exp = lcDeriv({ : exp($) }, 0.0, 5);
`d5Sin = lcDeriv({ : sin($) }, 0.0, 5);
# Automatic L'Hopital 0/0 limits (impossible in R[d]/(d^2)!)
`limSinc = lcLimit({ : sin($) / $ }, 0.0);
`limCos  = lcLimit({ : (1.0 - cos($)) / ($ ^ 2) }, 0.0);
`limExp  = lcLimit({ : (exp($) - 1.0 - $) / ($ ^ 2) }, 0.0);
# Dan Piponi's Levi-Civita Dirac delta: delta(0) = (1/pi)*eps^(-1), delta(1) is infinitesimal!
`delta0 = lcDiracDelta(0.0, 6);
`delta1 = lcDiracDelta(1.0, 6);
`lc_ok = allTrue([
  lcOrderOk,
  lcRootOk,
  approxEq(d5Exp, 1.0, 0.00000000001),
  approxEq(d5Sin, 1.0, 0.00000000001),
  approxEq(limSinc, 1.0, 0.00000000001),
  approxEq(limCos, 0.5, 0.00000000001),
  approxEq(limExp, 0.5, 0.00000000001),
  approxEq(lcCoeff(delta0, -1, 1), 1.0 / pi, 0.00000000001),
  approxEq(lcStdPart(delta1), 0.0, 0.00000000001),
  approxEq(lcCoeff(delta1, 1, 1), 1.0 / pi, 0.00000000001)
]);

# =========================================================================
# 3. Categorical Reverse-Mode AD: Differential Lenses + Wengert Tape
# =========================================================================
`compLens = lensCompose(lensExp, lensCompose(lensSin, lensSquare));
(`lVal, `lPull) = compLens(0.8);
`lGrad = lPull(1.0);
`lGradExact = 2.0 * 0.8 * cos(0.64) * exp(sin(0.64));

(`rVal, `gRev) = revValueAndGrad(fMulti, [1.2, 0.7, -0.4]);
`rev_ok = allTrue([
  approxEq(lVal, exp(sin(0.64)), 0.00000000001),
  approxEq(lGrad, lGradExact, 0.00000000001),
  approxEq(rVal, sin(1.2 * 0.7) + exp(0.7 * (-0.4)) - (1.2 ^ 3), 0.00000000001),
  norm(gRev - gFwd) <? 0.00000000001
]);

# =========================================================================
# 4. Pure-Wombat4 Symbolic CAS (`SymVal`: diff, subst, eval, Taylor, LaTeX)
# =========================================================================
`sx = sym("x");
`sy = sym("y");
`sExpr = sin(sx ^ 2) + 3 * sx * sy + exp(sx);
`sDiffX = symDiff(sExpr, "x");
`sEvalAt = symEval(sDiffX, [("x", 0.7), ("y", 2.5)]);
`sNumRef = 2.0 * 0.7 * cos(0.49) + 3.0 * 2.5 + exp(0.7);
`sTaylorExp = symTaylor(exp(sx), "x", 0, 5);
`sTaylorVal = symEval(sTaylorExp, [("x", 0.2)]);
`sLatex = symToLatex(sDiffX);
`cas_ok = allTrue([
  approxEq(sEvalAt, sNumRef, 0.00000000001),
  approxEq(sTaylorVal, exp(0.2), 0.0000001),
  sLatex.length >? 0
]);

# =========================================================================
# 5. Exterior & Geometric Calculus (AD / Levi-Civita Exact — Zero FD Error!)
# =========================================================================
`pt3 = [1.1, 0.7, -0.5];
`omega1 = { : `x = $;
  ((x.at(0) ^ 2) * x.at(1)) * e1 + sin(x.at(0) * x.at(2)) * e2 + exp(x.at(1) * x.at(2)) * e3
};
`dOmega = extDeriv(omega1, pt3);
# Analytical d(omega1) = (z*cos(x*z) - x^2)*e12 + z*exp(y*z)*e23 - x*cos(x*z)*e13 (wait: + (0 - d(x^2 y)/dz)=0 for e13,
# actually e1 ∧ ∂_x(sin(xz)e2) + e2 ∧ ∂_y(x^2 y e1) + e2 ∧ ∂_y(exp(yz)e3) + e3 ∧ ∂_z(sin(xz)e2)
#   = (z cos(xz) - x^2) e12 + (z exp(yz) - x cos(xz)) e23!
`px = pt3.at(0); `py = pt3.at(1); `pz = pt3.at(2);
`dOmegaExact = (pz * cos(px * pz) - px * px) * (e1 ∧ e2) + (pz * exp(py * pz) - px * cos(px * pz)) * (e2 ∧ e3);
# Exact d(d(omega1)) == 0 via Levi-Civita 2nd partials!
`d2Omega = extDeriv2(omega1, pt3);

# Hestenes Geometric Vector Derivative ∇F = ∇·F + ∇∧F
`vecField = { : `x = $; (x.at(0) ^ 2) * e1 + (x.at(0) * x.at(1)) * e2 + (x.at(1) * x.at(2)) * e3 };
`nablaF = vecDeriv(vecField, pt3);
`divExact = 2.0 * px + px + py;
`dVecF = extDeriv(vecField, pt3);

# Codifferential δ(omega1) == -div(omega1)
`codF = codiff(vecField, pt3);

# Cartan's Magic Formula: Lie derivative L_X(omega) where X = -y e1 + x e2 (rotation), omega = x e1 + y e2 (radial 1-form -> invariant! L_X(omega) == 0!)
`rotX = { : `x = $; (0.0 - x.at(1)) * e1 + x.at(0) * e2 };
`radOm = { : `x = $; x.at(0) * e1 + x.at(1) * e2 };
`lieInv = lieDeriv(rotX, radOm, pt3);

# Hodge-de Rham Laplacian Δ = dδ + δd:
#   Harmonic 1-form u = (x^2 - y^2) e1 -> Δu == 0
#   Eigenform w = sin(x)*cos(y) e1 -> Δw == 2 * w!
`harmForm = { : `x = $; (x.at(0) ^ 2 - x.at(1) ^ 2) * e1 };
`eigForm  = { : `x = $; (sin(x.at(0)) * cos(x.at(1))) * e1 };
`lapHarm = hodgeLaplacian(harmForm, pt3);
`lapEig  = hodgeLaplacian(eigForm, pt3);
`eigValAt = (sin(px) * cos(py)) * e1;

`extcalc_ok = allTrue([
  norm(dOmega - dOmegaExact) <? 0.00000000001,
  norm(d2Omega) <? 0.00000000001,
  approxEq(scalar(nablaF), divExact, 0.00000000001),
  norm(grade(nablaF, 2) - dVecF) <? 0.00000000001,
  approxEq(scalar(codF), 0.0 - divExact, 0.00000000001),
  norm(lieInv) <? 0.00000000001,
  norm(lapHarm) <? 0.00000000001,
  norm(lapEig - 2.0 * eigValAt) <? 0.00000000001
]);

# =========================================================================
# 6. Pure Lazy Stream RK4, Adaptive RK4(5), AD-Powered Verlet & Lie-Group RK4
# =========================================================================
# Pure lazy RK4 Stream on 2D Harmonic Oscillator: q' = p, p' = -q -> q(t) = cos(t)
`shoRhs = { : (`t, `y) = $; vec([y.data.at(1), 0.0 - y.data.at(0)]) };
`shoStream = rk4Stream(shoRhs, vec([1.0, 0.0]), 0.0, 0.02, 100);
`shoPts = take(101, shoStream);
(`tShoEnd, `yShoEnd) = shoPts.at(100);

# Adaptive Dormand-Prince RK4(5) on y' = y, y(0) = 1, t ∈ [0, 2] -> e^2
`expTraj = rk45Solve({ : (`t, `y) = $; y }, 1.0, 0.0, 2.0, 0.0000000001, 0.000000000001);
(`tExpEnd, `yExpEnd) = expTraj.at(expTraj.length - 1);

# Structure-preserving Symplectic Verlet powered by Reverse-Mode AD gradient of V(q) = 0.5*(q0^2 + 4*q1^2)!
`potV = { : `q = $; 0.5 * ((q.at(0) ^ 2) + 4.0 * (q.at(1) ^ 2)) };
`adGradV = { : `qVec = $;
  `g = revGrad(potV, [qVec.data.at(0), qVec.data.at(1)]);
  vec([g.data.at(0), g.data.at(1)])
};
`q0 = vec([1.0, 0.5]);
`p0 = vec([0.0, 1.0]);
`H0 = 0.5 * (p0 · p0) + 0.5 * (1.0 + 4.0 * 0.25);
`vTraj = verletSolve(adGradV, q0, p0, 0.0, 10.0, 500);
(`tvEnd, `qvEnd, `pvEnd) = vTraj.at(vTraj.length - 1);
`HEnd = 0.5 * (pvEnd · pvEnd) + 0.5 * ((qvEnd.data.at(0) ^ 2) + 4.0 * (qvEnd.data.at(1) ^ 2));

# Geometric Lie-Group Munthe-Kaas RK4 on Spin(3): constant angular velocity Ω = (pi/2) * e12 over t ∈ [0, 1]
`rotTraj = lieGroupRK4({ : (`t, `r) = $; (pi / 2.0) * (e1 ∧ e2) }, VGA3.one, 0.0, 1.0, 40);
(`trEnd, `rEnd) = rotTraj.at(rotTraj.length - 1);
`rotVecEnd = rEnd >>> e1;
`rotUnitErr = norm(rEnd * (rEnd†) - VGA3.one);

`ode_ok = allTrue([
  approxEq(yShoEnd.data.at(0), cos(2.0), 0.000001),
  approxEq(yShoEnd.data.at(1), 0.0 - sin(2.0), 0.000001),
  approxEq(yExpEnd, exp(2.0), 0.00000001),
  approxEq(HEnd, H0, 0.001),
  rotUnitErr <? 0.000000000001,
  norm(rotVecEnd - e2) <? 0.000001
]);

# =========================================================================
# 7. 11D Unified System of Quantities (`USQ`: SI, Planck, Hartree, Imperial, Angles)
# =========================================================================
`cPlanck   = usqConvert(USQ.c, USQ.Planck);
`hbPlanck  = usqConvert(USQ.hbar, USQ.Planck);
`gPlanck   = usqConvert(USQ.G, USQ.Planck);
`meHartree = usqConvert(USQ.me, USQ.Hartree);
`eHartree  = usqConvert(USQ.eCharge, USQ.Hartree);
`oneFootSI = usqConvert(usqQty(1.0, [1, 0, 0, 0, 0, 0, 0, 0], USQ.Imperial), USQ.SI);
`halfTurn  = 180.0 * USQ.deg;
`invAlpha  = 1.0 / USQ.couplings.alphaFS;

`usq_ok = allTrue([
  approxEq(cPlanck.val, 1.0, 0.000000001),
  approxEq(hbPlanck.val, 1.0, 0.000000001),
  approxEq(gPlanck.val, 1.0, 0.000000001),
  approxEq(meHartree.val, 1.0, 0.000000001),
  approxEq(eHartree.val, 1.0, 0.000000001),
  approxEq(oneFootSI.val, 0.3048, 0.0000000001),
  approxEq(halfTurn.val, pi, 0.0000000001),
  approxEq(invAlpha, 137.035999, 0.001)
]);

`all_p2_ok = allTrue([
  dual_ok,
  lc_ok,
  rev_ok,
  cas_ok,
  extcalc_ok,
  ode_ok,
  usq_ok
]);

all_p2_ok = Bool.true;
"PHASE_2_ALL_7_PILLARS_PASSED"
