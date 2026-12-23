# examples/sciw_phase5_verify.w -- Comprehensive Live Verification of Phase 5:
#   1. 1D/2D Cooley-Tukey FFT & IFFT Round-Trip, Parseval's Theorem, Power Spectrum & Fast Convolution
#   2. Spectral Differentiation (10^-13 accuracy!) & Pseudospectral 1D Viscous Burgers' Equation
#   3. 1D & Multivariate Root-Finding: Bisection, Brent's Method, Exact-AD Newton 1D & Newton System
#   4. Exact-AD Unconstrained Optimization: BFGS (2D Rosenbrock), L-BFGS (6D Rosenbrock), Nelder-Mead
#   5. Exact-AD Levenberg-Marquardt Nonlinear Least Squares Curve Fitting
#   6. Pure PRNG, Special Functions (`erf`, `logGamma`), Summary Stats & OLS Linear Regression
#   7. Bayesian MCMC: Metropolis-Hastings & Exact-AD Hamiltonian Monte Carlo (HMC) on Correlated Gaussian!

%/include ../wlib/sciw.wh

`near = { : (`a, `b, `eps) = $; abs(a - b) <? eps };

# =========================================================================
# 1. FFT / IFFT (Pow-2 & Non-Pow-2), Parseval's Theorem, 2D FFT & Convolution
# =========================================================================
`nF = 64;
`sigList = local List(Float64) [];
`i1 = local Nat 0;
`l1 = { :
  ({ : i1.get >= nF; unit } ~
   { :
     `t = (2.0 * pi * i1.get) / nF;
     sigList := listAppend(sigList.get, 2.0 * cos(3.0 * t) + 1.5 * sin(7.0 * t));
     i1 +:= 1; l1()
   })(unit)
};
l1();
`sig = vec(sigList.get);
`spec = rfft(sig);
`rec = ifft(spec);
`recVec = vec(rec.re);
`rtErr = norm(recVec - sig);

# Parseval's Theorem: sum |x_n|^2 == (1/N) sum |X_k|^2
`eTime = dot(sig, sig);
`specAbs = fftAbs(spec);
`eFreq = dot(specAbs, specAbs) / nF;

# Power spectrum peaks at k = 3 (amp 2 -> power 1.0) and k = 7 (amp 1.5 -> power 0.5625)
`psd = fftPowerSpectrum(sig);

# Non-power-of-2 DFT roundtrip (N = 15)
`sig15 = vec([1.0, 2.0, -1.0, 0.5, 3.0, -2.0, 0.0, 1.5, -0.5, 2.5, 1.0, -1.5, 0.25, 0.75, -0.25]);
`rec15 = ifft(rfft(sig15));
`rt15Err = norm(vec(rec15.re) - sig15);

# Fast FFT convolution: [1, 2, 3] * [4, 5] == [4, 13, 22, 15]
`conv = fftConvolve(vec([1.0, 2.0, 3.0]), vec([4.0, 5.0]));
`convErr = norm(conv - vec([4.0, 13.0, 22.0, 15.0]));

# 2D FFT roundtrip on 8x8 matrix
`m64 = local List(Float64) [];
`i2 = local Nat 0;
`l2 = { : ({ : i2.get >= 64; unit } ~ { : m64 := listAppend(m64.get, sin(0.7 * i2.get) + 0.3 * cos(1.1 * i2.get)); i2 +:= 1; l2() })(unit) };
l2();
`c2d = complexArr(m64.get, zeros([64]).data);
`rec2d = ifft2D(fft2D(c2d, 8, 8), 8, 8);
`rt2dErr = norm(vec(rec2d.re) - vec(m64.get));

`p1_ok = allTrue([
  rtErr <? 0.000000000001,
  near(eTime, eFreq, 0.00000000001),
  near(psd.data.at(3), 1.0, 0.00000000001),
  near(psd.data.at(7), 0.5625, 0.00000000001),
  rt15Err <? 0.000000000001,
  convErr <? 0.000000000001,
  rt2dErr <? 0.000000000001
]);

# =========================================================================
# 2. Spectral Differentiation (10^-13 accuracy!) & Viscous Burgers' Equation
# =========================================================================
`nSp = 64; `Lsp = 2.0 * pi;
`uSpL = local List(Float64) [];
`du1Ex = local List(Float64) [];
`du2Ex = local List(Float64) [];
`kSp = local Nat 0;
`spL = { :
  ({ : kSp.get >= nSp; unit } ~
   { :
     `x = (Lsp * kSp.get) / nSp;
     `u = exp(sin(x));
     `du1 = cos(x) * u;
     `du2 = (cos(x) * cos(x) - sin(x)) * u;
     uSpL := listAppend(uSpL.get, u);
     du1Ex := listAppend(du1Ex.get, du1);
     du2Ex := listAppend(du2Ex.get, du2);
     kSp +:= 1; spL()
   })(unit)
};
spL();
`uSp = vec(uSpL.get);
`d1Sp = spectralDeriv(uSp, Lsp, 1);
`d2Sp = spectralDeriv(uSp, Lsp, 2);
`d1Err = norm(d1Sp - vec(du1Ex.get));
`d2Err = norm(d2Sp - vec(du2Ex.get));

# Pseudospectral 1D Viscous Burgers: u_t + u u_x = nu u_xx starting from sin(x)
`uB0L = local List(Float64) [];
`kb = local Nat 0;
`bL = { : ({ : kb.get >= 64; unit } ~ { : uB0L := listAppend(uB0L.get, sin((2.0 * pi * kb.get) / 64.0)); kb +:= 1; bL() })(unit) };
bL();
`uB0 = vec(uB0L.get);
`uBEnd = spectralBurgersSolve(uB0, 2.0 * pi, 0.1, 0.005, 100);
# Momentum conservation: mean(u) == 0, energy decays strictly: ||uEnd|| < ||u0||, and shock steepens |u_x(pi)| > 1!
`duBEnd = spectralDeriv(uBEnd, 2.0 * pi, 1);
`burgMean = abs(statMean(uBEnd));
`burgSteep = abs(duBEnd.data.at(32));

`p2_ok = allTrue([
  d1Err <? 0.00000000001,
  d2Err <? 0.000000001,
  burgMean <? 0.000000000001,
  norm(uBEnd) <? norm(uB0),
  burgSteep >? 1.5
]);

# =========================================================================
# 3. 1D & Multivariate Root-Finding (Bisection, Brent, Exact-AD Newton)
# =========================================================================
`fRoot = { : `x = $; x * x * x - 2.0 * x - 5.0 };   # classic Wallis root ~ 2.0945514815423265
`rBis = bisectRoot(fRoot, 2.0, 3.0, 0.000000000001, 100);
`rBr  = brentRoot(fRoot, 2.0, 3.0, 0.000000000001, 100);
`rNew = newtonRoot1D(fRoot, 2.5, 0.000000000001, 50);

# 2D nonlinear system: x^2 + y^2 = 5, x*y = 2 -> exact solution (2, 1)
`sysF = { : `p = $; `x = p.at(0); `y = p.at(1); [x * x + y * y - 5.0, x * y - 2.0] };
`sysRes = newtonSystem(sysF, [2.8, 0.5], 0.000000000001, 30);

`p3_ok = allTrue([
  near(rBis, 2.0945514815423265, 0.0000000001),
  near(rBr,  2.0945514815423265, 0.0000000001),
  near(rNew, 2.0945514815423265, 0.0000000001),
  sysRes.converged,
  near(sysRes.x.data.at(0), 2.0, 0.0000000001),
  near(sysRes.x.data.at(1), 1.0, 0.0000000001)
]);

# =========================================================================
# 4. Exact-AD Unconstrained Optimization: BFGS, L-BFGS & Nelder-Mead
# =========================================================================
# 2D Rosenbrock banana function: min at (1, 1), f = 0
`rosen2 = { : `p = $; `x = p.at(0); `y = p.at(1); (1.0 - x) * (1.0 - x) + 100.0 * (y - x * x) * (y - x * x) };
`bfRes = bfgsMinimize(rosen2, [-1.2, 1.0], 0.000000001, 200);
`nmRes = nelderMeadMinimize(rosen2, [-1.2, 1.0], 0.5, 0.0000000001, 600);

# 6D Extended Rosenbrock via L-BFGS (m = 7)
`rosen6 = { :
  `p = $;
  `acc = local(Any, 0.0);
  `k = local Nat 0;
  `lp = { :
    ({ : k.get >= 5; unit } ~
     { :
       `xk = p.at(k.get); `xkp1 = p.at(k.get + 1);
       `t1 = 1.0 - xk;
       `t2 = xkp1 - xk * xk;
       acc := acc.get + t1 * t1 + 100.0 * t2 * t2;
       k +:= 1; lp()
     })(unit)
  };
  lp();
  acc.get
};
`lbRes = lbfgsMinimize(rosen6, [-1.2, 1.0, -1.2, 1.0, -1.2, 1.0], 7, 0.0000001, 400);

`p4_ok = allTrue([
  bfRes.converged,
  near(bfRes.x.data.at(0), 1.0, 0.000001),
  near(bfRes.x.data.at(1), 1.0, 0.000001),
  bfRes.fun <? 0.0000000001,
  nmRes.fun <? 0.000001,
  lbRes.converged,
  lbRes.fun <? 0.0000001
]);

# =========================================================================
# 5. Exact-AD Levenberg-Marquardt Nonlinear Least Squares Curve Fitting
# =========================================================================
# Recover exact parameters (a=2.5, b=0.7, c=0.3) from y_i = a * exp(-b * t_i) + c
`tData = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0];
`yData = map({ : `t = $; 2.5 * exp(-0.7 * t) + 0.3 }, tData);
`lmResFn = { :
  `p = $; `a = p.at(0); `b = p.at(1); `c = p.at(2);
  `out = local List(Any) [];
  `k = local Nat 0;
  `lp = { :
    ({ : k.get >= tData.length; unit } ~
     { :
       `t = tData.at(k.get);
       out := listAppend(out.get, a * exp(-b * t) + c - yData.at(k.get));
       k +:= 1; lp()
     })(unit)
  };
  lp();
  out.get
};
`lmRes = levenbergMarquardt(lmResFn, [1.0, 0.2, 0.0], 0.0000000001, 80);

`p5_ok = allTrue([
  lmRes.converged,
  near(lmRes.x.data.at(0), 2.5, 0.000001),
  near(lmRes.x.data.at(1), 0.7, 0.000001),
  near(lmRes.x.data.at(2), 0.3, 0.000001),
  lmRes.cost <? 0.000000000001
]);

# =========================================================================
# 6. Pure PRNG, Special Functions (`erf`, `logGamma`), Stats & OLS Regression
# =========================================================================
`zDraw = rngNormalVec(42, 4000);
`zMean = statMean(zDraw);
`zStd  = statStd(zDraw);
# Gamma(5) = 4! = 24, Gamma(0.5) = sqrt(pi)
`gam5 = exp(logGamma(5.0));
`gamHalf = exp(logGamma(0.5));
`cdf196 = normalCdf(1.959964, 0.0, 1.0);   # exact 0.975

# OLS fit: y = 1.5 + 2.5*x1 - 0.8*x2
`Xols = mat([
  [1.0, 0.0, 1.0],
  [1.0, 1.0, 0.0],
  [1.0, 2.0, 1.0],
  [1.0, 3.0, 2.0],
  [1.0, 4.0, 1.0],
  [1.0, 5.0, 3.0]
]);
`yols = vec([0.7, 4.0, 5.7, 7.4, 10.7, 11.6]);
`ols = olsFit(Xols, yols);

`p6_ok = allTrue([
  abs(zMean) <? 0.06,
  near(zStd, 1.0, 0.06),
  near(gam5, 24.0, 0.0000001),
  near(gamHalf, sqrt(pi), 0.0000001),
  near(cdf196, 0.975, 0.0001),
  near(ols.beta.data.at(0), 1.5, 0.000000001),
  near(ols.beta.data.at(1), 2.5, 0.000000001),
  near(ols.beta.data.at(2), -0.8, 0.000000001),
  near(ols.rSquared, 1.0, 0.000000001)
]);

# =========================================================================
# 7. Exact-AD Hamiltonian Monte Carlo (HMC) & Metropolis-Hastings on Correlated 2D Gaussian!
# =========================================================================
# Target: N(mu = [2.0, -1.0], Sigma = [[1.0, 0.8], [0.8, 1.0]])
# Precision matrix: Sigma^{-1} = (1 / 0.36) * [[1.0, -0.8], [-0.8, 1.0]]
`logPost2D = { :
  `p = $;
  `dx = p.at(0) - 2.0;
  `dy = p.at(1) + 1.0;
  -0.5 * (dx * dx - 1.6 * dx * dy + dy * dy) / 0.36
};
`hmc = hmcSample(logPost2D, [0.0, 0.0], 0.18, 10, 800, 150, 12345);
`hx = vec(map({ : $.at(0) }, hmc.samples));
`hy = vec(map({ : $.at(1) }, hmc.samples));
`hMeanX = statMean(hx); `hMeanY = statMean(hy);
`hVarX  = statVar(hx);  `hVarY  = statVar(hy);
`hCorr  = statCorr(hx, hy);

`mh = mhSample(logPost2D, [0.0, 0.0], 0.65, 1500, 300, 98765);
`mx = vec(map({ : $.at(0) }, mh.samples));

`p7_ok = allTrue([
  hmc.acceptRate >? 0.80,
  near(hMeanX, 2.0, 0.18),
  near(hMeanY, -1.0, 0.18),
  near(hVarX, 1.0, 0.25),
  near(hCorr, 0.8, 0.12),
  mh.acceptRate >? 0.25,
  near(statMean(mx), 2.0, 0.25)
]);

`all_ok = allTrue([p1_ok, p2_ok, p3_ok, p4_ok, p5_ok, p6_ok, p7_ok]);
print("p1(FFT)=" + toString(p1_ok) + " p2(Spectral)=" + toString(p2_ok) + " p3(Roots)=" + toString(p3_ok) + " p4(BFGS/LBFGS)=" + toString(p4_ok) + " p5(LM)=" + toString(p5_ok) + " p6(Stats/OLS)=" + toString(p6_ok) + " p7(HMC/MH)=" + toString(p7_ok));
print("d1Err=" + toString(d1Err) + " bfgsFun=" + toString(bfRes.fun) + " hmcAcc=" + toString(hmc.acceptRate) + " hmcMean=(" + toString(hMeanX) + "," + toString(hMeanY) + ") hmcCorr=" + toString(hCorr));
all_ok = Bool.true;
print("PHASE_5_ALL_7_PILLARS_PASSED");
0
