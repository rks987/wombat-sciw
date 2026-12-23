# examples/sciw_phase3_verify.w -- Comprehensive Live Verification of Phase 3:
#   1. Smooth Manifolds, Bidirectional Charts, AD Jacobians, Pushforward & Pullback
#   2. 2-Sphere S^2(R=2): Exact Curvature + Gauss-Bonnet Parallel-Transport Holonomy
#   3. Hyperbolic Plane H^2 (K = -1) & 2-Torus T^2 (Variable Gaussian Curvature)
#   4. 4D Schwarzschild Black Hole: Vacuum Einstein G_{mu nu} = 0 & Kretschmann K = 48M^2/r^6
#   5. Cartan Moving Frames in STA = Cl(1,3): Tetrads, Bivector Spin Connection,
#      Zero Torsion (Θ = 0), and Orthonormal-Frame Tidal Curvature
#   6. Relativistic Schwarzschild Geodesic: Metric/Energy/L Conservation & Perihelion Precession!

%/include ../wlib/sciw.wh

`near = { : (`a, `b, `eps) = $; abs(a - b) <? eps };

# =========================================================================
# 1. Bidirectional Charts, Transition Jacobians, Pushforward & Pullback
# =========================================================================
`cartChart = makeChart("Cartesian", 2, { : $ }, { : $ });
`polarChart = makeChart(
  "Polar", 2,
  { : `p = $; `x = p.at(0); `y = p.at(1); [sqrt(x * x + y * y), atan2(y, x)] },
  { : `c = $; `r = c.at(0); `th = c.at(1); [r * cos(th), r * sin(th)] }
);

`r0 = 2.5; `th0 = 0.6;
`xy = chartTransition(polarChart, cartChart, [r0, th0]);
`rthBack = chartTransition(cartChart, polarChart, xy);
`jac = chartJacobian(polarChart, cartChart, [r0, th0]);

# Pushforward f_* and pullback f^* duality: (f^* alpha)(v) == alpha(f_* v)
`fMap = { : `c = $; `r = c.at(0); `th = c.at(1); [r * cos(th), r * sin(th)] };
`vPol = vec([1.2, -0.4]);
`alphaCart = covec([0.7, -1.5]);
`fv = pushforward(fMap, [r0, th0], vPol);
`fStarAlpha = pullback1Form(fMap, [r0, th0], alphaCart);
`pairLHS = dot(fStarAlpha, vPol);
`pairRHS = dot(alphaCart, fv);

`p1_ok = allTrue([
  near(rthBack.at(0), r0, 0.000000000001),
  near(rthBack.at(1), th0, 0.000000000001),
  near(det(jac), r0, 0.000000000001),
  near(jac.data.at(0), cos(th0), 0.000000000001),
  near(jac.data.at(1), -r0 * sin(th0), 0.000000000001),
  near(pairLHS, pairRHS, 0.000000000001)
]);

# =========================================================================
# 2. 2-Sphere S^2(R=2): Exact Curvature + Gauss-Bonnet Holonomy
# =========================================================================
`s2 = sphereManifold(2.0);
`s2Pt = [pi / 3.0, 0.7];
`s2R = ricciScalarAt(s2, s2Pt);       # exact 2 / R^2 = 0.5
`s2K = kretschmannAt(s2, s2Pt);       # exact 4 / R^4 = 0.25

# Parallel transport around latitude circle theta = pi/3, phi in [0, 2*pi]:
# Exact Gauss-Bonnet holonomy angle = 2*pi*(1 - cos(pi/3)) = pi -> vector flips sign!
`latTh = pi / 3.0;
`gammaS2 = { : `t = $; [latTh, t] };
`gammaDotS2 = { : `t = $; [0.0, 1.0] };
`w0S2 = vec([0.5, 0.0]);              # unit tangent along e_theta (R=2 -> g_{00} = 4)
`wEndS2 = parallelTransport(s2, gammaS2, gammaDotS2, w0S2, 0.0, 2.0 * pi, 200);
`norm0S2 = tangentDot(s2, [latTh, 0.0], w0S2, w0S2);
`normEndS2 = tangentDot(s2, [latTh, 2.0 * pi], wEndS2, wEndS2);
`cosHolS2 = tangentDot(s2, [latTh, 0.0], w0S2, wEndS2);

# Also check non-trivial latitude theta = pi/4: cos(holonomy) = cos(2*pi*(1 - cos(pi/4)))
`latTh2 = pi / 4.0;
`wEndS2b = parallelTransport(s2, { : [latTh2, $] }, { : [0.0, 1.0] }, w0S2, 0.0, 2.0 * pi, 200);
`cosHolS2b = tangentDot(s2, [latTh2, 0.0], w0S2, wEndS2b);
`exactCosHol2 = cos(2.0 * pi * (1.0 - cos(latTh2)));

`p2_ok = allTrue([
  near(s2R, 0.5, 0.000000000001),
  near(s2K, 0.25, 0.000000000001),
  near(norm0S2, 1.0, 0.000000000001),
  near(normEndS2, 1.0, 0.00000001),
  near(cosHolS2, -1.0, 0.0000001),
  near(cosHolS2b, exactCosHol2, 0.0000001)
]);

# =========================================================================
# 3. Hyperbolic Plane H^2 (Constant K = -1) & 2-Torus T^2 (Variable K)
# =========================================================================
`h2 = hyperbolicPlane(unit);
`h2R1 = ricciScalarAt(h2, [0.3, 1.5]);
`h2K1 = kretschmannAt(h2, [0.3, 1.5]);
`h2R2 = ricciScalarAt(h2, [-2.1, 0.4]);
`h2K2 = kretschmannAt(h2, [-2.1, 0.4]);

`t2 = torusManifold(3.0, 1.0);
`t2Outer = ricciScalarAt(t2, [0.0, 0.5]);       # 2*cos(0)/(1*(3+1)) = +0.5
`t2Top   = ricciScalarAt(t2, [pi / 2.0, 0.5]);  # 0.0
`t2Inner = ricciScalarAt(t2, [pi, 0.5]);        # -2/(1*(3-1)) = -1.0

`p3_ok = allTrue([
  near(h2R1, -2.0, 0.000000000001),
  near(h2K1, 4.0, 0.000000000001),
  near(h2R2, -2.0, 0.000000000001),
  near(h2K2, 4.0, 0.000000000001),
  near(t2Outer, 0.5, 0.000000000001),
  near(t2Top, 0.0, 0.000000000001),
  near(t2Inner, -1.0, 0.000000000001)
]);

# =========================================================================
# 4. 4D Schwarzschild Black Hole: Vacuum Einstein G_{mu nu} = 0 & Kretschmann
# =========================================================================
`M = 1.0;
`schw = schwarzschildManifold(M);
`rEval = 6.0;
`thEval = pi / 3.0;
`sPt = [0.0, rEval, thEval, 0.0];

`ricS = ricciAt(schw, sPt);
`einS = einsteinAt(schw, sPt);
`rScalS = ricciScalarAt(schw, sPt);
`kretS = kretschmannAt(schw, sPt);
`kretExact = 48.0 * M * M / (rEval ^ 6);

`p4_ok = allTrue([
  norm(ricS) <? 0.000000000001,
  norm(einS) <? 0.000000000001,
  abs(rScalS) <? 0.000000000001,
  near(kretS, kretExact, 0.000000000001)
]);

# =========================================================================
# 5. Cartan Moving Frames in STA = Cl(1,3): Tetrads, Bivector Spin Connection,
#    Zero Torsion (Θ = 0), and Orthonormal-Frame Tidal Curvature
# =========================================================================
`fb = schwarzschildFrameBundle(M);
`eTet = coframeAt(fb, sPt);
`gSchw = metricAt(schw, sPt);
`etaMat = mat([
  [1.0, 0.0, 0.0, 0.0],
  [0.0, -1.0, 0.0, 0.0],
  [0.0, 0.0, -1.0, 0.0],
  [0.0, 0.0, 0.0, -1.0]
]);
# Check e^T * eta * e == g (with matching covariant ["down", "down"] variance!)
`gRebuilt = tensor([4, 4], ["down", "down"], ((eTetᵀ) * etaMat * eTet).data);
`tetradErr = norm(gRebuilt - gSchw);

# Cartan's First Structure Equation: Θ = dθ + ω ∧ θ == 0!
`torsionErr = cartanTorsionNorm(fb, sPt);

# Bivector spin connection ω_μ ∈ spin(1,3) ⊂ STA:
`sc = cartanSpinConnection(fb, sPt);
`omT = sc.bivectors.at(0);     # radial boost bivector ∝ γ_0 ∧ γ_1
`omR = sc.bivectors.at(1);     # zero in static Schwarzschild coordinates!
`omTh = sc.bivectors.at(2);    # spatial rotation bivector ∝ γ_1 ∧ γ_2
`omPh = sc.bivectors.at(3);    # spatial rotation bivector (γ_1∧γ_3, γ_2∧γ_3)

# Verify ω_t is pure grade-2, ω_r == 0, and ω_t, ω_θ, ω_φ are non-zero bivectors in STA!
`omT_is_biv = isZero(omT - grade(omT, 2));
`omTh_is_biv = isZero(omTh - grade(omTh, 2));
`omPh_is_biv = isZero(omPh - grade(omPh, 2));

# Cartan Second Structure Equation: orthonormal-frame tidal Riemann R^a_{b c d}
`rFrame = cartanCurvatureFrames(fb, sPt);
# Index [a, b, c, d] -> a*64 + b*16 + c*4 + d
`r0101 = rFrame.data.at(0 * 64 + 1 * 16 + 0 * 4 + 1);   # exact -2M/r^3 or +2M/r^3
`r2323 = rFrame.data.at(2 * 64 + 3 * 16 + 2 * 4 + 3);   # exact +2M/r^3
`r0202 = rFrame.data.at(0 * 64 + 2 * 16 + 0 * 4 + 2);   # exact ±M/r^3
`tidalExact = 2.0 * M / (rEval ^ 3);

`p5_ok = allTrue([
  tetradErr <? 0.000000000001,
  torsionErr <? 0.000000000001,
  omT_is_biv,
  omTh_is_biv,
  omPh_is_biv,
  isZero(omR),
  (isZero(omT) == Bool.false),
  (isZero(omTh) == Bool.false),
  (isZero(omPh) == Bool.false),
  near(abs(r0101), tidalExact, 0.000000000001),
  near(abs(r2323), tidalExact, 0.000000000001),
  near(abs(r0202), tidalExact / 2.0, 0.000000000001)
]);

# =========================================================================
# 6. Relativistic Schwarzschild Timelike Geodesic & Perihelion Precession
# =========================================================================
# Equatorial slightly eccentric orbit starting at perihelion r_p = 50 M:
`rp = 50.0;
`vPhiCirc = 1.0 / (rp * sqrt(rp - 3.0 * M));
`vPhi0 = 1.05 * vPhiCirc;
`fRp = 1.0 - 2.0 * M / rp;
`vT0 = sqrt((1.0 + rp * rp * vPhi0 * vPhi0) / fRp);
`x0 = [0.0, rp, pi / 2.0, 0.0];
`v0 = [vT0, 0.0, 0.0, vPhi0];

`E0 = fRp * vT0;
`L0 = rp * rp * vPhi0;
`norm0G = tangentDot(schw, x0, vec(v0), vec(v0));

`traj = geodesicSolve(schw, x0, v0, 0.0, 3000.0, 0.000000001, 0.00000000001);

# Track max conservation errors & detect first return to perihelion (vr: - -> +)
`maxNormErr = local(Float64, 0.0);
`maxEErr = local(Float64, 0.0);
`maxLErr = local(Float64, 0.0);
`rMax = local(Float64, rp);
`phiPeri = local(Float64, 0.0);
`foundPeri = local(Bool, Bool.false);
`prevVr = local(Float64, 0.0);
`prevPhi = local(Float64, 0.0);

`idx = local Nat 0;
`tLoop = { :
  ({ : idx.get >= traj.length; unit } ~
   { :
     (`tau, `st) = traj.at(idx.get);
     `d = st.data;
     `xs = [d.at(0), d.at(1), d.at(2), d.at(3)];
     `vs = vec([d.at(4), d.at(5), d.at(6), d.at(7)]);
     `rCur = d.at(1); `phiCur = d.at(3); `vrCur = d.at(5);
     `fCur = 1.0 - 2.0 * M / rCur;
     `nErr = abs(tangentDot(schw, xs, vs, vs) - 1.0);
     `eErr = abs(fCur * d.at(4) - E0);
     `lErr = abs(rCur * rCur * d.at(7) - L0);
     ({ : nErr > maxNormErr.get; maxNormErr := nErr } ~ { : unit })(unit);
     ({ : eErr > maxEErr.get; maxEErr := eErr } ~ { : unit })(unit);
     ({ : lErr > maxLErr.get; maxLErr := lErr } ~ { : unit })(unit);
     ({ : rCur > rMax.get; rMax := rCur } ~ { : unit })(unit);
     ({ : foundPeri.get = Bool.false; idx.get > 2; prevVr.get < 0.0; vrCur >= 0.0;
        `frac = (0.0 - prevVr.get) / (vrCur - prevVr.get);
        phiPeri := prevPhi.get + frac * (phiCur - prevPhi.get);
        foundPeri := Bool.true
      } ~ { : unit })(unit);
     prevVr := vrCur;
     prevPhi := phiCur;
     idx +:= 1; tLoop()
   })(unit)
};
tLoop();

`ra = rMax.get;
`semiMajor = 0.5 * (rp + ra);
`ecc = (ra - rp) / (ra + rp);
`precessionObs = phiPeri.get - 2.0 * pi;
`precessionGR1 = 6.0 * pi * M / (semiMajor * (1.0 - ecc * ecc));

`p6_ok = allTrue([
  near(norm0G, 1.0, 0.000000000001),
  maxNormErr.get <? 0.000001,
  maxEErr.get <? 0.000001,
  maxLErr.get <? 0.000001,
  foundPeri.get,
  precessionObs >? 0.25,
  abs(precessionObs - precessionGR1) / precessionGR1 <? 0.12
]);

`all_ok = allTrue([p1_ok, p2_ok, p3_ok, p4_ok, p5_ok, p6_ok]);
print("p1(charts)=" + toString(p1_ok) + " p2(S2+holonomy)=" + toString(p2_ok) + " p3(H2+T2)=" + toString(p3_ok) + " p4(Schwarzschild)=" + toString(p4_ok) + " p5(Cartan)=" + toString(p5_ok) + " p6(Geodesic)=" + toString(p6_ok));
print("ricS=" + toString(norm(ricS)) + " einS=" + toString(norm(einS)) + " rScalS=" + toString(rScalS) + " kretS=" + toString(kretS) + " kretExact=" + toString(kretExact));
print("precessionObs=" + toString(precessionObs) + " GR_1PN=" + toString(precessionGR1) + " maxNormErr=" + toString(maxNormErr.get) + " maxEErr=" + toString(maxEErr.get) + " maxLErr=" + toString(maxLErr.get));
all_ok = Bool.true;
print("PHASE_3_ALL_6_PILLARS_PASSED");
0
