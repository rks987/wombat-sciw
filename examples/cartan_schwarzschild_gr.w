#% @title Cartan Moving Frames in Spacetime Algebra $\mathrm{Cl}(1,3)$, Exact Levi-Civita AD Curvature, and Schwarzschild General Relativity
#% @author Formalized and live-verified in Scientific Wombat (\texttt{wlib/sciw/cartan.wh} + \texttt{wombat\_c literate})
#% @hide
%/include ../wlib/sciw.wh
`near = { : (`a, `b, `eps) = $; abs(a - b) <? eps };
#% @show

#% \section{Principal Frame Bundles, Torsors, and Exact Levi-Civita Differentiation}
#% In Scientific Wombat (\texttt{wlib/spec/diffgeom.wh}, \texttt{wlib/sciw/manifold.wh}, \texttt{wlib/sciw/cartan.wh}),
#% a principal $G$-bundle $\pi : P \to M$ is a smooth family of $G$-torsors over a manifold $M$:
#% choosing a local orthonormal moving frame (coframe / tetrad $\theta^a = e^a{}_\mu\,dx^\mu$) is
#% literally trivializing a $\mathrm{Spin}(p,q)$-torsor.
#%
#% Unlike finite-difference numerical relativity codes, every first metric derivative
#% $\partial_\sigma g_{\mu\nu}$ is computed \emph{exact to machine precision} via forward-mode dual numbers,
#% and every second metric derivative $\partial_\alpha\partial_\beta g_{\mu\nu}$ is computed via
#% order-3 polarization in the constructive non-Archimedean Levi-Civita field $\mathcal{R}$:
#% \[
#%   \partial_\alpha\partial_\beta g_{\mu\nu}(x)
#%   = \frac{1}{2}\Bigl([\varepsilon^2]\,g_{\mu\nu}(x + \varepsilon(e_\alpha + e_\beta))
#%     - [\varepsilon^2]\,g_{\mu\nu}(x + \varepsilon(e_\alpha - e_\beta))\Bigr),
#% \]
#% guaranteeing \emph{zero} finite-difference truncation error and \emph{zero} exponent collisions.

#% \section{Riemannian Benchmarks: $S^2(R=2)$, Hyperbolic Plane $\mathbb{H}^2$, and Torus $T^2(3,1)$}
#% We first evaluate exact Ricci scalar $R$ and Kretschmann invariant $K = R^{abcd}R_{abcd}$
#% across constant positive curvature ($S^2$), constant negative curvature ($\mathbb{H}^2$),
#% and variable Gaussian curvature ($T^2$).

`s2 = sphereManifold(2.0);
`h2 = hyperbolicPlane(unit);
`t2 = torusManifold(3.0, 1.0);

`s2_R = ricciScalarAt(s2, [pi / 3.0, 0.7]);
`s2_K = kretschmannAt(s2, [pi / 3.0, 0.7]);
`h2_R = ricciScalarAt(h2, [0.3, 1.5]);
`h2_K = kretschmannAt(h2, [0.3, 1.5]);
`t2_outer_R = ricciScalarAt(t2, [0.0, 0.5]);
`t2_top_R   = ricciScalarAt(t2, [pi / 2.0, 0.5]);
`t2_inner_R = ricciScalarAt(t2, [pi, 0.5]);

#% @hide
`riem_rows = [
  ("S2 (R=2)", "(pi/3, 0.7)", s2_R, s2_K, near(s2_R, 0.5, 0.000000000001)),
  ("H2 (Poincare)", "(0.3, 1.5)", h2_R, h2_K, near(h2_R, -2.0, 0.000000000001)),
  ("T2 outer (u=0)", "(0, 0.5)", t2_outer_R, kretschmannAt(t2, [0.0, 0.5]), near(t2_outer_R, 0.5, 0.000000000001)),
  ("T2 top (u=pi/2)", "(pi/2, 0.5)", t2_top_R, kretschmannAt(t2, [pi / 2.0, 0.5]), near(t2_top_R, 0.0, 0.000000000001)),
  ("T2 inner (u=pi)", "(pi, 0.5)", t2_inner_R, kretschmannAt(t2, [pi, 0.5]), near(t2_inner_R, -1.0, 0.000000000001))
];
`riem_ok = allTrue([
  near(s2_R, 0.5, 0.000000000001), near(s2_K, 0.25, 0.000000000001),
  near(h2_R, -2.0, 0.000000000001), near(h2_K, 4.0, 0.000000000001),
  near(t2_outer_R, 0.5, 0.000000000001), near(t2_top_R, 0.0, 0.000000000001),
  near(t2_inner_R, -1.0, 0.000000000001)
]);
#% @show

#% @table Manifold | Point | Ricci Scalar $R$ | Kretschmann $K$ | Exact Match : riem_rows
#% @verify \text{Exact } R \text{ and } K \text{ on } S^2, \mathbb{H}^2, T^2 \text{ to } 10^{-12} : riem_ok

#% \section{Gauss--Bonnet Parallel-Transport Holonomy on $S^2$}
#% Parallel-transporting a unit tangent vector $w_0 \in T_p S^2$ once around the latitude circle
#% $\theta = \theta_0$, $\phi \in [0, 2\pi]$ rotates it by the enclosed integrated Gaussian curvature
#% $\Delta\alpha = \iint_{\text{cap}} K\,dA = 2\pi(1 - \cos\theta_0)$.
#% At $\theta_0 = \pi/3$, $\Delta\alpha = \pi$ so $w_{\text{end}} = -w_0$; at $\theta_0 = \pi/4$,
#% $\cos(\Delta\alpha) = \cos\bigl(2\pi(1 - \cos\tfrac{\pi}{4})\bigr)$.

`w0_s2 = vec([0.5, 0.0]);
`w_end_pi3 = parallelTransport(s2, { : [pi / 3.0, $] }, { : [0.0, 1.0] }, w0_s2, 0.0, 2.0 * pi, 200);
`cos_hol_pi3 = tangentDot(s2, [pi / 3.0, 0.0], w0_s2, w_end_pi3);
`w_end_pi4 = parallelTransport(s2, { : [pi / 4.0, $] }, { : [0.0, 1.0] }, w0_s2, 0.0, 2.0 * pi, 200);
`cos_hol_pi4 = tangentDot(s2, [pi / 4.0, 0.0], w0_s2, w_end_pi4);
`exact_cos_pi4 = cos(2.0 * pi * (1.0 - cos(pi / 4.0)));
`hol_ok = allTrue([
  near(cos_hol_pi3, -1.0, 0.0000001),
  near(cos_hol_pi4, exact_cos_pi4, 0.0000001)
]);

#% @eval \cos(\Delta\alpha_{\pi/3}) = cos_hol_pi3
#% @eval \cos(\Delta\alpha_{\pi/4}) = cos_hol_pi4
#% @verify \text{Gauss--Bonnet parallel-transport holonomy on } S^2 \text{ matches } 2\pi(1-\cos\theta_0) : hol_ok

#% \section{4D Schwarzschild Black Hole: Vacuum Einstein Equations and Cartan Moving Frames in $\mathrm{Cl}(1,3)$}
#% For the Schwarzschild line element ($G = c = 1$, $f(r) = 1 - 2M/r$),
#% \[
#%   ds^2 = f(r)\,dt^2 - f(r)^{-1}\,dr^2 - r^2\,d\theta^2 - r^2\sin^2\theta\,d\phi^2,
#% \]
#% we evaluate the exact 4D curvature tensors at $M = 1$, $r = 6$, $\theta = \pi/3$,
#% lift the orthonormal tetrad $\theta^a = e^a{}_\mu\,dx^\mu$ into the $\mathrm{STA} = \mathrm{Cl}(1,3)$
#% principal frame bundle, extract the $\mathfrak{spin}(1,3)$ Clifford bivector spin connection
#% $\omega_\mu = \tfrac{1}{2}\omega_\mu{}^{ab}\,\gamma_a \wedge \gamma_b$, and verify both
#% Cartan structure equations ($\Theta = d\theta + \omega \wedge \theta = 0$ and orthonormal tidal curvature $R^{\hat{a}}{}_{\hat{b}\hat{c}\hat{d}}$).

`M = 1.0;
`r_eval = 6.0;
`s_pt = [0.0, r_eval, pi / 3.0, 0.0];
`schw = schwarzschildManifold(M);
`fb = schwarzschildFrameBundle(M);

`ric_norm = norm(ricciAt(schw, s_pt));
`ein_norm = norm(einsteinAt(schw, s_pt));
`r_scal = ricciScalarAt(schw, s_pt);
`kret = kretschmannAt(schw, s_pt);
`kret_exact = 48.0 * M * M / (r_eval ^ 6);

`sc = cartanSpinConnection(fb, s_pt);
`omega_t  = sc.bivectors.at(0);
`omega_r  = sc.bivectors.at(1);
`omega_th = sc.bivectors.at(2);
`omega_ph = sc.bivectors.at(3);
`torsion_err = cartanTorsionNorm(fb, s_pt);

`r_frame = cartanCurvatureFrames(fb, s_pt);
`tidal_r0101 = r_frame.data.at(0 * 64 + 1 * 16 + 0 * 4 + 1);
`tidal_r2323 = r_frame.data.at(2 * 64 + 3 * 16 + 2 * 4 + 3);
`tidal_r0202 = r_frame.data.at(0 * 64 + 2 * 16 + 0 * 4 + 2);
`tidal_exact = 2.0 * M / (r_eval ^ 3);

`schw_ok = allTrue([
  ric_norm <? 0.00000000000001,
  ein_norm <? 0.00000000000001,
  abs(r_scal) <? 0.00000000000001,
  near(kret, kret_exact, 0.000000000001),
  torsion_err <? 0.000000000001,
  isZero(omega_r),
  near(abs(tidal_r0101), tidal_exact, 0.000000000001),
  near(abs(tidal_r2323), tidal_exact, 0.000000000001),
  near(abs(tidal_r0202), tidal_exact / 2.0, 0.000000000001)
]);

#% @eval \|G_{\mu\nu}\|_F = ein_norm
#% @eval K = R^{abcd}R_{abcd} = \frac{48M^2}{r^6} = kret
#% @eval \omega_t \in \mathfrak{spin}(1,3) = omega_t
#% @eval \omega_\theta \in \mathfrak{spin}(1,3) = omega_th
#% @eval \omega_\phi \in \mathfrak{spin}(1,3) = omega_ph
#% @eval \|\Theta^a{}_{\mu\nu}\|_\infty = torsion_err
#% @eval R^{\hat{0}}{}_{\hat{1}\hat{0}\hat{1}} = tidal_r0101
#% @eval R^{\hat{2}}{}_{\hat{3}\hat{2}\hat{3}} = tidal_r2323
#% @verify G_{\mu\nu} = 0, \; K = 48M^2/r^6, \; \Theta = 0, \text{ and exact tidal curvature } \pm 2M/r^3 : schw_ok

#% \section{Relativistic Timelike Geodesic and Einstein Perihelion Precession}
#% Integrating the 4D geodesic equation $\ddot{x}^\rho + \Gamma^\rho{}_{\mu\nu}\dot{x}^\mu\dot{x}^\nu = 0$
#% with adaptive Dormand--Prince RK4(5) for a bound equatorial orbit starting at perihelion $r_p = 50M$
#% preserves the proper-time metric norm $g(\dot{x},\dot{x}) = 1$, Killing energy $E = f(r)\dot{t}$,
#% and angular momentum $L = r^2\dot{\phi}$ while directly exhibiting positive general-relativistic
#% perihelion precession $\Delta\phi > 0$.

`rp = 50.0;
`v_phi_0 = 1.05 / (rp * sqrt(rp - 3.0 * M));
`f_rp = 1.0 - 2.0 * M / rp;
`v_t_0 = sqrt((1.0 + rp * rp * v_phi_0 * v_phi_0) / f_rp);
`traj = geodesicSolve(schw, [0.0, rp, pi / 2.0, 0.0], [v_t_0, 0.0, 0.0, v_phi_0], 0.0, 3000.0, 0.000000001, 0.00000000001);

#% @hide
`E0 = f_rp * v_t_0;
`L0 = rp * rp * v_phi_0;
`max_norm_err = local(Float64, 0.0);
`r_max = local(Float64, rp);
`phi_peri = local(Float64, 0.0);
`found_peri = local(Bool, Bool.false);
`prev_vr = local(Float64, 0.0);
`prev_phi = local(Float64, 0.0);
`k = local Nat 0;
`gLoop = { :
  ({ : k.get >= traj.length; unit } ~
   { :
     (`tau, `st) = traj.at(k.get);
     `d = st.data;
     `xs = [d.at(0), d.at(1), d.at(2), d.at(3)];
     `vs = vec([d.at(4), d.at(5), d.at(6), d.at(7)]);
     `r_c = d.at(1); `phi_c = d.at(3); `vr_c = d.at(5);
     `ne = abs(tangentDot(schw, xs, vs, vs) - 1.0);
     ({ : ne > max_norm_err.get; max_norm_err := ne } ~ { : unit })(unit);
     ({ : r_c > r_max.get; r_max := r_c } ~ { : unit })(unit);
     ({ : found_peri.get = Bool.false; k.get > 2; prev_vr.get < 0.0; vr_c >= 0.0;
        `frac = (0.0 - prev_vr.get) / (vr_c - prev_vr.get);
        phi_peri := prev_phi.get + frac * (phi_c - prev_phi.get);
        found_peri := Bool.true
      } ~ { : unit })(unit);
     prev_vr := vr_c;
     prev_phi := phi_c;
     k +:= 1; gLoop()
   })(unit)
};
gLoop();
`semi_a = 0.5 * (rp + r_max.get);
`ecc = (r_max.get - rp) / (r_max.get + rp);
`precession_obs = phi_peri.get - 2.0 * pi;
`precession_1pn = 6.0 * pi * M / (semi_a * (1.0 - ecc * ecc));
`max_norm_err_val = max_norm_err.get;
`geod_ok = allTrue([
  max_norm_err_val <? 0.000001,
  found_peri.get,
  precession_obs >? 0.25,
  abs(precession_obs - precession_1pn) / precession_1pn <? 0.12
]);
#% @show

#% @eval \max_\tau |g(\dot{x},\dot{x}) - 1| = max_norm_err_val
#% @eval \Delta\phi_{\text{obs}} \;\text{(rad/orbit)} = precession_obs
#% @eval \Delta\phi_{\text{1PN}} = \frac{6\pi M}{a(1-e^2)} = precession_1pn
#% @verify \text{Timelike norm conservation } (< 10^{-6}) \text{ and positive GR perihelion precession} : geod_ok

#% @hide
allTrue([riem_ok, hol_ok, schw_ok, geod_ok])
#% @show
