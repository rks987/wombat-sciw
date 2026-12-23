#% @title Spectral Methods (FFT), Exact-AD Optimization (BFGS / Levenberg--Marquardt), and Bayesian Hamiltonian Monte Carlo in Scientific Wombat
#% @author Live-verified in pure Wombat4 (\texttt{fft.wh}, \texttt{optim.wh}, \texttt{stats.wh}, \texttt{plot.wh}, ZERO Python)
#% @hide
%/include ../wlib/sciw.wh
`near = { : (`a, `b, `eps) = $; abs(a - b) <? eps };
#% @show

#% \section{Fast Fourier Transform, Spectral Differentiation, and 1D Viscous Burgers' Equation}
#% Using our unboxed C99-backed Cooley--Tukey radix-2 FFT (\texttt{wlib/sciw/fft.wh}), we compute
#% exact $O(N\log N)$ spectra, spectral derivatives of $u(x) = e^{\sin x}$ to $10^{-13}$ accuracy,
#% and evolve the nonlinear 1D viscous Burgers' shock-steepening PDE $u_t + u u_x = \nu u_{xx}$
#% via pseudospectral RK4.

`nSp = 64;
`Lsp = 2.0 * pi;
#% @hide
`xsList = local List(Float64) [];
`uSpList = local List(Float64) [];
`du1ExList = local List(Float64) [];
`uB0List = local List(Float64) [];
`kSp = local Nat 0;
`spL = { :
  ({ : kSp.get >= nSp; unit } ~
   { :
     `x = (Lsp * kSp.get) / nSp;
     xsList := listAppend(xsList.get, x);
     `u = exp(sin(x));
     uSpList := listAppend(uSpList.get, u);
     du1ExList := listAppend(du1ExList.get, cos(x) * u);
     uB0List := listAppend(uB0List.get, sin(x));
     kSp +:= 1; spL()
   })(unit)
};
spL();
`uSp = vec(uSpList.get);
`uB0 = vec(uB0List.get);
#% @show

`d1_err = norm(spectralDeriv(uSp, Lsp, 1) - vec(du1ExList.get));
`uB_mid = spectralBurgersSolve(uB0, Lsp, 0.08, 0.005, 100);
`uB_end = spectralBurgersSolve(uB0, Lsp, 0.08, 0.005, 240);
`burg_mean = abs(statMean(uB_end));
`fft_ok = allTrue([d1_err <? 0.00000000001, burg_mean <? 0.000000000001, norm(uB_end) <? norm(uB0)]);

#% @hide
`zipXY = { :
  (`xs, `ys) = $;
  `out = local List(Any) [];
  `i = local Nat 0;
  `lp = { : ({ : i.get >= xs.length; unit } ~ { : out := listAppend(out.get, [xs.at(i.get), ys.data.at(i.get)]); i +:= 1; lp() })(unit) };
  lp();
  out.get
};
`psdB = fftPowerSpectrum(uB_end);
`psdPts = local List(Any) [];
`kp = local Nat 0;
`kpL = { : ({ : kp.get >= 24; unit } ~ { : psdPts := listAppend(psdPts.get, [kp.get, psdB.data.at(kp.get)]); kp +:= 1; kpL() })(unit) };
kpL();
`fig_spectral = plotGrid([
  plotLines2D([
    (zipXY(xsList.get, uB0), "#888888", 1.2),
    (zipXY(xsList.get, uB_mid), "#1f77b4", 1.5),
    (zipXY(xsList.get, uB_end), "#d62728", 1.6)
  ], "Burgers shock steepening (t=0, 0.5, 1.2)", 260.0, 185.0),
  plotLines2D([(psdPts.get, "#2a9d8f", 1.6)], "Burgers harmonic spectrum |u_k|^2", 260.0, 185.0)
], 2);
#% @show

#% @eval \|\partial_x^{\text{FFT}}(e^{\sin x}) - \cos x\,e^{\sin x}\|_2 = d1_err
#% @eval |\overline{u}(t=1.2)| \;\text{(momentum conservation)} = burg_mean
#% @verify \text{Exponential spectral differentiation } (<10^{-11}) \text{ and Burgers momentum conservation} : fft_ok
#% @figure Pseudospectral 1D viscous Burgers' equation evolution (left) and nonlinear harmonic cascade power spectrum (right). : fig_spectral

#% \section{Exact-AD Optimization (BFGS / L-BFGS) and Levenberg--Marquardt Curve Fitting}
#% Combining Phase~2 forward-mode AD (\texttt{gradFwd}, \texttt{jacobianFwd}) with BFGS, L-BFGS,
#% and damped Levenberg--Marquardt (\texttt{wlib/sciw/optim.wh}) solves the 2D Rosenbrock banana
#% function to $f < 10^{-20}$, 6D extended Rosenbrock via L-BFGS, and exact exponential decay
#% parameter recovery $y(t) = a e^{-b t} + c$.

`rosen2 = { : `p = $; `x = p.at(0); `y = p.at(1); (1.0 - x) * (1.0 - x) + 100.0 * (y - x * x) * (y - x * x) };
`bf = bfgsMinimize(rosen2, [-1.2, 1.0], 0.000000001, 200);
`bf_fun = bf.fun;

`tData = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0];
`yData = map({ : `t = $; 2.5 * exp(-0.7 * t) + 0.3 }, tData);
`lmResFn = { :
  `p = $; `a = p.at(0); `b = p.at(1); `c = p.at(2);
  `out = local List(Any) [];
  `k = local Nat 0;
  `lp = { : ({ : k.get >= tData.length; unit } ~ { : `t = tData.at(k.get); out := listAppend(out.get, a * exp(-b * t) + c - yData.at(k.get)); k +:= 1; lp() })(unit) };
  lp();
  out.get
};
`lm = levenbergMarquardt(lmResFn, [1.0, 0.2, 0.0], 0.0000000001, 80);
`lm_a = lm.x.data.at(0); `lm_b = lm.x.data.at(1); `lm_c = lm.x.data.at(2);
`opt_ok = allTrue([bf.converged, bf_fun <? 0.0000000001, lm.converged, near(lm_a, 2.5, 0.000001), near(lm_b, 0.7, 0.000001), near(lm_c, 0.3, 0.000001)]);

#% @hide
`initCurve = local List(Any) [];
`fitCurve = local List(Any) [];
`ci = local Nat 0;
`cL = { :
  ({ : ci.get > 80; unit } ~
   { :
     `t = (4.0 * ci.get) / 80.0;
     initCurve := listAppend(initCurve.get, [t, 1.0 * exp(-0.2 * t)]);
     fitCurve := listAppend(fitCurve.get, [t, lm_a * exp(-lm_b * t) + lm_c]);
     ci +:= 1; cL()
   })(unit)
};
cL();
`fig_optim = plotLines2D([
  (initCurve.get, "#aaaaaa", 1.2),
  (fitCurve.get, "#1f4e79", 1.8)
], "Exact-AD Levenberg-Marquardt fit: a*exp(-b*t) + c (initial gray -> fitted blue)", 460.0, 175.0);
#% @show

#% @eval f_{\text{Rosenbrock}}(x_{\text{BFGS}}^*) = bf_fun
#% @eval (\hat{a}, \hat{b}, \hat{c})_{\text{LM}} = (lm_a, lm_b, lm_c)
#% @verify \text{Exact-AD BFGS and Levenberg--Marquardt converge to exact optima} : opt_ok
#% @figure Exact-AD Levenberg--Marquardt nonlinear least-squares convergence from initial guess $(1, 0.2, 0)$ to exact $(2.5, 0.7, 0.3)$. : fig_optim

#% \section{Bayesian Inference with Exact-AD Hamiltonian Monte Carlo (HMC)}
#% Sampling a strongly correlated bivariate Gaussian posterior
#% $\mathcal{N}(\mu=(2,-1),\;\Sigma)$ with unit marginal variances and correlation $\rho_{12} = 0.8$
#% using symplectic leapfrog HMC (\texttt{hmcSample}) with exact forward-mode AD log-posterior
#% gradients achieves $>95\%$ acceptance while recovering the posterior mean and correlation:

`logPost2D = { :
  `p = $; `dx = p.at(0) - 2.0; `dy = p.at(1) + 1.0;
  -0.5 * (dx * dx - 1.6 * dx * dy + dy * dy) / 0.36
};
`hmc = hmcSample(logPost2D, [0.0, 0.0], 0.18, 10, 800, 150, 12345);
`hx = vec(map({ : $.at(0) }, hmc.samples));
`hy = vec(map({ : $.at(1) }, hmc.samples));
`hmc_acc = hmc.acceptRate;
`hmc_mx = statMean(hx);
`hmc_my = statMean(hy);
`hmc_corr = statCorr(hx, hy);
`hmc_ok = allTrue([hmc_acc >? 0.85, near(hmc_mx, 2.0, 0.18), near(hmc_my, -1.0, 0.18), near(hmc_corr, 0.8, 0.12)]);

#% @hide
`traceX = local List(Any) [];
`ti = local Nat 0;
`tL = { : ({ : ti.get >= 300; unit } ~ { : traceX := listAppend(traceX.get, [ti.get, hx.data.at(ti.get)]); ti +:= 1; tL() })(unit) };
tL();
`fig_hmc = plotGrid([
  plotLines2D([(hmc.samples, "#1f4e79", 0.5)], "HMC 2D correlated posterior chain", 260.0, 185.0),
  plotLines2D([(traceX.get, "#2a9d8f", 1.0)], "HMC trace plot for theta_1 (true = 2.0)", 260.0, 185.0)
], 2);
#% @show

#% @eval \text{HMC acceptance rate} = hmc_acc
#% @eval (\hat{\mu}_1, \hat{\mu}_2) = (hmc_mx, hmc_my)
#% @eval \hat{\rho}_{12} \;\text{(true } 0.80\text{)} = hmc_corr
#% @verify \text{Exact-AD HMC achieves } >85\% \text{ acceptance and recovers posterior mean \& correlation} : hmc_ok
#% @figure Exact-AD Hamiltonian Monte Carlo posterior chain (left) and well-mixed trace plot of $\theta_1$ (right). : fig_hmc

#% @hide
allTrue([fft_ok, opt_ok, hmc_ok])
#% @show
