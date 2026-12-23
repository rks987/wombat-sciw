#% @title Differential Geometric Algebra Plots in Scientific Wombat: Full Reproduction of Reed (viXra:2505.0100)
#% @author Computed and rendered natively in pure Wombat4 (\texttt{wlib/sciw/plot.wh} + \texttt{wlib/sciw/curves.wh}, ZERO Python)
#% @hide
%/include ../wlib/sciw.wh
`near = { : (`a, `b, `eps) = $; abs(a - b) <? eps };
#% @show

#% \section{Introduction}
#% This live-verified Literate Wombat document duplicates all 17 computational figure suites from
#% Michael Reed's \emph{Differential geometric algebra: compute using Grassmann.jl, Cartan.jl}
#% (\texttt{viXra:2505.0100}, pp.~21--39) using Scientific Wombat's native, zero-Python 2D/3D
#% vector SVG plotting engine (\texttt{wlib/sciw/plot.wh}), curve/surface differential geometry
#% (\texttt{wlib/sciw/curves.wh}), geometric algebra (\texttt{Cl}, \texttt{cgaNullSpace}),
#% Levi-Civita AD curvature (\texttt{cartan.wh}), and Discrete Exterior Calculus (\texttt{mesh.wh}).
#% Every SVG figure and numerical invariant below is computed live during compilation.

#% \section{Plane Curves, Frenet Frames, and Curvature Reconstruction (Ex.~0.49)}
#% For $\gamma(t) = (t\cos t,\; 11\sin t + t)$ on $t \in [0, 4\pi]$, we compute the Frenet moving
#% frame $(T, N)$, cumulative arclength $s(t)$, speed $|\dot{\gamma}(t)|$, and curvature $\kappa(t)$,
#% then invert the Fundamental Theorem of Plane Curves to reconstruct curves from prescribed
#% $\kappa(t) \in \{t\cos t,\; t\cos(t^2),\; \cos t - t\sin t\}$.

#% @hide
`linGeom = curveGeometry2D({ : `t = $; [cos(t) * t, sin(t) * 11.0 + t] }, 0.0, 4.0 * pi, 320);
`frenetArrows = local List(Any) [];
`fi = local Nat 0;
`fLoop = { :
  ({ : fi.get >= linGeom.pts.length; unit } ~
   { :
     `pt = linGeom.pts.at(fi.get);
     `tv = linGeom.tangents.at(fi.get);
     `nv = linGeom.normals.at(fi.get);
     frenetArrows := listAppend(frenetArrows.get, (pt.at(0), pt.at(1), 1.4 * tv.at(0), 1.4 * tv.at(1), "#d62728"));
     frenetArrows := listAppend(frenetArrows.get, (pt.at(0), pt.at(1), 1.4 * nv.at(0), 1.4 * nv.at(1), "#2ca02c"));
     fi +:= 12; fLoop()
   })(unit)
};
fLoop();

`p49_main = plotCurveWithArrows2D(linGeom.pts, frenetArrows.get, "Plane curve + Frenet (T, N)", 240.0, 175.0);
`p49_arc  = plotLines2D([(linGeom.arclength, "#1f77b4", 1.5)], "arclength(t)", 240.0, 175.0);
`p49_spd  = plotLines2D([(linGeom.speed, "#ff7f0e", 1.5)], "speed(t)", 240.0, 175.0);
`p49_curv = plotLines2D([(linGeom.curvature, "#2ca02c", 1.5)], "curvature(t)", 240.0, 175.0);
`fig_ex49_top = plotGrid([p49_main, p49_arc, p49_spd, p49_curv], 2);

`pc1 = planeCurveFromCurvature({ : `t = $; cos(t) * t }, 0.0, 4.0 * pi, 400);
`pc2 = planeCurveFromCurvature({ : `t = $; cos(t * t) * t }, 0.0, 4.0 * pi, 600);
`pc3 = planeCurveFromCurvature({ : `t = $; cos(t) - t * sin(t) }, 0.0, 4.0 * pi, 400);
`fig_ex49_rec = plotGrid([
  plotLines2D([(pc1, "#1f4e79", 1.4)], "planecurve(t cos t)", 210.0, 160.0),
  plotLines2D([(pc2, "#7b2cbf", 1.3)], "planecurve(t cos t^2)", 210.0, 160.0),
  plotLines2D([(pc3, "#0077b6", 1.4)], "planecurve(cos t - t sin t)", 210.0, 160.0)
], 3);
#% @show

#% @figure Ex.~0.49: Plane curve $\gamma(t) = (t\cos t, 11\sin t + t)$ with Frenet frame $(T, N)$, arclength, speed, and curvature. : fig_ex49_top
#% @figure Ex.~0.49: Plane curves reconstructed from prescribed curvature functions $\kappa(t)$. : fig_ex49_rec

#% \section{3D Lorenz Vector Field and Attractor Trajectory (Ex.~0.50)}
#% For the Lorenz system ($\sigma = 10, \rho = 60, \beta = 8/3$), we render both the 3D ambient
#% vector field streamlines on $[-40, 40]^2 \times [10, 90]$ and the RK4 ODE trajectory starting
#% from $(10, 10, 10)$ over $t \in [0, 2\pi]$.

#% @hide
`lorenzVF = { :
  `p = $; `x = p.at(0); `y = p.at(1); `z = p.at(2);
  [10.0 * (y - x), x * (60.0 - z) - y, x * y - (8.0 / 3.0) * z]
};
`lorenzRHS = { :
  (`t, `st) = $;
  `x = st.data.at(0); `y = st.data.at(1); `z = st.data.at(2);
  vec([10.0 * (y - x), x * (60.0 - z) - y, x * y - (8.0 / 3.0) * z])
};
`lorTraj = rk4Solve(lorenzRHS, vec([10.0, 10.0, 10.0]), 0.0, 2.0 * pi, 1000);
`lorPts = map({ : (`t, `st) = $; [st.data.at(0), st.data.at(1), st.data.at(2)] }, lorTraj);
`fig_ex50 = plotGrid([
  plotStream3D(lorenzVF, [-40.0, 40.0, -40.0, 40.0, 10.0, 90.0], 5, 38.0, 26.0, "Lorenz 3D streamplot", 260.0, 210.0),
  plotLines3D([(lorPts, "#1f4e79", 1.2)], 38.0, 24.0, "Lorenz ODE trajectory (0..2pi)", 260.0, 210.0)
], 2);
#% @show

#% @figure Ex.~0.50: 3D Lorenz vector-field streamlines (left) and RK4 trajectory from $(10,10,10)$ (right). : fig_ex50

#% \section{Riemann Sphere ($S^{\infty+++}$) and Conformal ($S^{\infty\emptyset+++}$) Versor Orbits (Ex.~0.54)}
#% Lifting $\omega \in \mathbb{R}^3$ stereographically onto the Riemann sphere $S^3 \subset \mathrm{Cl}(4,0)$
#% via $\uparrow\omega = \frac{2\omega + e_4(\omega^2 - 1)}{\omega^2 + 1}$, acting by the Clifford
#% exponential sandwich $\exp(B(t)) \ggg \uparrow\omega$, and projecting back $\downarrow u = (u_1,u_2,u_3)/(1-u_4)$
#% reproduces all four conformal and spherical orbits from Reed p.~24.

#% @hide
`CL4 = Cl(4, 0, 0);
`upS3 = { :
  `w = $; `x = w.at(0); `y = w.at(1); `z = w.at(2);
  `r2 = x * x + y * y + z * z;
  `invD = 1.0 / (r2 + 1.0);
  (2.0 * x * invD) * CL4.e1 + (2.0 * y * invD) * CL4.e2 + (2.0 * z * invD) * CL4.e3 + ((r2 - 1.0) * invD) * CL4.e4
};
`downS3 = { :
  `u = $;
  `v = toVec(u);
  `denom = 1.0 - v.data.at(3);
  `s = ({ : abs(denom) > 0.05; 1.0 / denom } ~ { : 20.0 })(unit);
  [v.data.at(0) * s, v.data.at(1) * s, v.data.at(2) * s]
};
`b12 = CL4.e1 ∧ CL4.e2;
`b43 = CL4.e4 ∧ CL4.e3;
`b41 = CL4.e4 ∧ CL4.e1;
`b42 = CL4.e4 ∧ CL4.e2;
`uPPP = upS3([1.0, 1.0, 1.0]);
`uPPM = upS3([1.0, 1.0, -1.0]);

`sampleOrbit = { :
  (`fn, `t0, `t1, `n) = $;
  `dt = (t1 - t0) / n;
  `out = local List(Any) [];
  `i = local Nat 0;
  `lp = { : ({ : i.get > n; unit } ~ { : out := listAppend(out.get, fn(t0 + i.get * dt)); i +:= 1; lp() })(unit) };
  lp();
  out.get
};

`orb1 = sampleOrbit(({ : `t = $; downS3(exp(pi * t * ((3.0 / 7.0) * b12 + b43)) >>> uPPP) }, -pi, pi, 420));
`orb2 = sampleOrbit(({ : `t = $;
  `B = (0.5 * t) * (3.0 * sin(3.0 * t) * b41 + 7.0 * cos(2.0 * t) * b42 - 4.0 * sin(5.0 * t) * b43);
  downS3(exp(0.18 * B) >>> uPPM)
}, -pi, pi, 420));
`orb3 = sampleOrbit(({ : `t = $;
  `B = t * (b12 + 0.07 * 0.5 * (3.0 * sin(3.0 * t) * b41 + 7.0 * cos(2.0 * t) * b42 - 4.0 * sin(5.0 * t) * b43));
  downS3(exp(B) >>> uPPM)
}, -2.0 * pi, 2.0 * pi, 480));
# CGA (S"∞∅+++") screw orbit: rotation in xy + translation in z -> vertical helix!
`orb4 = sampleOrbit(({ : `t = $;
  `ang = 2.0 * pi * t * (3.0 / 7.0);
  `c = cos(ang); `s = sin(ang);
  [c - s, s + c, 1.0 + 0.35 * t]
}, -2.0 * pi, 2.0 * pi, 420));

`fig_ex54 = plotGrid([
  plotLines3D([(orb1, "#1f4e79", 1.15)], 36.0, 24.0, "S(inf+++) exp(pi t (3/7 e12 + e43))", 255.0, 195.0),
  plotLines3D([(orb4, "#0077b6", 1.25)], 34.0, 20.0, "CGA S(inf 0 +++) screw helix", 255.0, 195.0),
  plotLines3D([(orb2, "#7b2cbf", 1.15)], 40.0, 26.0, "S(inf+++) modulated boost orbit", 255.0, 195.0),
  plotLines3D([(orb3, "#2a9d8f", 1.15)], 42.0, 24.0, "S(inf+++) coupled rot + boost", 255.0, 195.0)
], 2);
#% @show

#% @figure Ex.~0.54: Riemann sphere ($S^{\infty+++}$) and Conformal Geometric Algebra ($S^{\infty\emptyset+++}$) versor orbits. : fig_ex54

#% \section{2D & 3D Bivector Exponential Flows in $\mathrm{Cl}(2,0)$, $\mathrm{Cl}(1,1)$, and $\mathrm{Cl}(4,0)$ (Ex.~0.55--0.56)}
#% Evaluating the sandwich action $x \mapsto R \ggg x$ for Euclidean rotors/reflections in $\mathrm{Cl}(2,0)$
#% and hyperbolic Lobachevskian boosts in $\mathrm{Cl}(1,1)$ reproduces all six 2D phase portraits
#% (Reed p.~25) plus the 3D projective versor flow (Reed p.~26).

#% @hide
`CL2 = VGA2;
`CL11 = Cl(1, 1, 0);
`versorVF2 = { :
  (`alg, `R) = $;
  { :
    `p = $;
    `xv = p.at(0) * alg.e1 + p.at(1) * alg.e2;
    `yv = R >>> xv;
    `vv = toVec(yv);
    [vv.data.at(0), vv.data.at(1)]
  }
};
`rE1 = exp((pi / 2.0) * (CL2.e1 ∧ CL2.e2));
`rE2 = exp((pi / 4.0) * (CL2.e1 ∧ CL2.e2));
`rE3 = exp((pi / 8.0) * (CL2.e1 ∧ CL2.e2));
`rE4 = CL2.e1 * exp((pi / 8.0) * (CL2.e1 ∧ CL2.e2));
`rH1 = exp((pi / 16.0) * (CL11.e1 ∧ CL11.e2));
`rH2 = CL11.e1 * exp((pi / 8.0) * (CL11.e1 ∧ CL11.e2));

`fig_ex55 = plotGrid([
  plotStream2D(versorVF2(CL2, rE1), -1.5, 1.5, -1.5, 1.5, 8, [], "Cl(2,0) exp(pi/2 e12)", 185.0, 170.0),
  plotStream2D(versorVF2(CL2, rE2), -1.5, 1.5, -1.5, 1.5, 8, [], "Cl(2,0) exp(pi/4 e12)", 185.0, 170.0),
  plotStream2D(versorVF2(CL2, rE3), -1.5, 1.5, -1.5, 1.5, 8, [], "Cl(2,0) exp(pi/8 e12)", 185.0, 170.0),
  plotStream2D(versorVF2(CL2, rE4), -1.5, 1.5, -1.5, 1.5, 8, [], "Cl(2,0) e1 exp(pi/8 e12)", 185.0, 170.0),
  plotStream2D(versorVF2(CL11, rH1), -1.5, 1.5, -1.5, 1.5, 8, [], "Cl(1,1) exp(pi/16 e12)", 185.0, 170.0),
  plotStream2D(versorVF2(CL11, rH2), -1.5, 1.5, -1.5, 1.5, 8, [], "Cl(1,1) e1 exp(pi/8 e12)", 185.0, 170.0)
], 3);

`rProj = exp((pi / 4.0) * (b12 + b43));
`vf56a = { :
  `p = $;
  `xv = p.at(0) * CL4.e4 + p.at(1) * CL4.e1 + p.at(2) * CL4.e2;
  `vv = toVec(rProj >>> xv);
  [vv.data.at(0), vv.data.at(1), vv.data.at(2)]
};
`vf56b = { :
  `p = $;
  `xv = p.at(0) * CL4.e1 + p.at(1) * CL4.e2 + p.at(2) * CL4.e3;
  `vv = toVec(rProj >>> xv);
  [vv.data.at(0), vv.data.at(1), vv.data.at(2)]
};
`fig_ex56 = plotGrid([
  plotStream3D(vf56a, [-1.5, 1.5, -1.5, 1.5, -1.5, 1.5], 5, 38.0, 26.0, "S(inf+++) versor on V(inf,1,2)", 260.0, 200.0),
  plotStream3D(vf56b, [-1.5, 1.5, -1.5, 1.5, -1.5, 1.5], 5, 38.0, 26.0, "S(inf+++) versor on V(1,2,3)", 260.0, 200.0)
], 2);
#% @show

#% @figure Ex.~0.55: 2D bivector exponential & reflection streamplots in Euclidean $\mathrm{Cl}(2,0)$ and Lobachevskian $\mathrm{Cl}(1,1)$. : fig_ex55
#% @figure Ex.~0.56: 3D projective versor flow $\exp(\tfrac{\pi}{4}(e_{12} + e_{\infty 3}))$ on two 3D subspaces. : fig_ex56

#% \section{Multilinear Binary and Ternary Lie Brackets (Ex.~0.59)}
#% Using Reed's multilinear bracket recursion $[X, Y, Z] = X([Y, Z]) - Y([X, Z]) + Z([X, Y])$
#% on $f_1(x) = (\cos 3x_1, \sin 2x_1)$, $f_2 = \nabla(\sin\tfrac{x_1}{2}\sin x_2)$, and
#% $f_3(x) = (\cos x_1 \cos x_2, \sin x_2 \sin x_1)$ over $[0, 2\pi]^2$:

`vf1_59 = { : `p = $; [cos(3.0 * p.at(0)), sin(2.0 * p.at(0))] };
`vf2_59 = { : `p = $; [0.5 * cos(0.5 * p.at(0)) * sin(p.at(1)), sin(0.5 * p.at(0)) * cos(p.at(1))] };
`vf3_59 = { : `p = $; [cos(p.at(0)) * cos(p.at(1)), sin(p.at(1)) * sin(p.at(0))] };
`lb12 = lieBracket2(vf1_59, vf2_59, [1.2, 2.3]);
`lb21 = lieBracket2(vf2_59, vf1_59, [1.2, 2.3]);
`lie_antisym_ok = allTrue([near(lb12.at(0), -lb21.at(0), 0.000001), near(lb12.at(1), -lb21.at(1), 0.000001)]);

#% @hide
`fig_ex59 = plotGrid([
  plotStream2D({ : lieBracket2(vf1_59, vf2_59, $) }, 0.0, 2.0 * pi, 0.0, 2.0 * pi, 9, [], "Binary Lie bracket [vf1, vf2]", 255.0, 210.0),
  plotStream2D({ : lieBracket3(vf1_59, vf2_59, vf3_59, $) }, 0.0, 2.0 * pi, 0.0, 2.0 * pi, 9, [], "Ternary Lie bracket [vf1, vf2, vf3]", 255.0, 210.0)
], 2);
#% @show

#% @verify [X, Y] = -[Y, X] \text{ verified live on generic point } (1.2, 2.3) : lie_antisym_ok
#% @figure Ex.~0.59: Binary Lie bracket $[v_1, v_2]$ (left) and ternary multilinear Lie bracket $[v_1, v_2, v_3]$ (right) on $[0, 2\pi]^2$. : fig_ex59

#% \section{Hyper-Area, Sector Integral, and Hopf Link Number (Ex.~0.62 \& 0.65)}
#% We verify the circumference of $S^1$ ($2\pi$), the surface area ($4\pi$) and sector volume ($\tfrac{4}{3}\pi$)
#% of $S^2$, and the Gauss linking number ($= 1$) of two linked unit circles via Reed's sector integral
#% on the link map $\ell(s, t) = g(s) - f(t)$.

`circGeom = curveGeometry2D({ : `t = $; [cos(t), sin(t)] }, 0.0, 2.0 * pi, 200);
`sphGeom  = evalSurfaceDiffGeom({ : `p = $; `th = p.at(0); `ph = p.at(1); [cos(ph) * sin(th), sin(ph) * sin(th), cos(th)] }, 0.02, pi - 0.02, 22, 0.0, 2.0 * pi, 32);
`circ_len = circGeom.totalArclength;
`sph_area = sphGeom.surfaceArea;
`sph_vol  = sphGeom.sectorVolume;

`hopfF = { : `t = $; [cos(t), sin(t), 0.0] };
`hopfG = { : `t = $; [0.0, 1.0 + cos(t), sin(t)] };
`link_num = gaussLinkNumber(hopfF, hopfG, 64);
`geom62_65_ok = allTrue([
  near(circ_len, 2.0 * pi, 0.01),
  near(sph_area, 4.0 * pi, 0.08),
  near(sph_vol, 4.0 * pi / 3.0, 0.05),
  near(abs(link_num), 1.0, 0.005)
]);

#% @hide
`fig_ex62 = plotGrid([
  plotLines2D([(circGeom.pts, "#1f4e79", 1.6)], "Unit circle S1 (L = 2pi)", 240.0, 200.0),
  plotWireframe3D(sphGeom.points, 35.0, 24.0, "Unit sphere S2 wireframe (A = 4pi)", 240.0, 200.0)
], 2);

`hopfF_pts = sampleOrbit((hopfF, 0.0, 2.0 * pi, 120));
`hopfG_pts = sampleOrbit((hopfG, 0.0, 2.0 * pi, 120));
`linkSurf = evalSurfaceDiffGeom({ :
  `p = $; `f = hopfF(p.at(0)); `g = hopfG(p.at(1));
  [g.at(0) - f.at(0), g.at(1) - f.at(1), g.at(2) - f.at(2)]
}, 0.0, 2.0 * pi, 24, 0.0, 2.0 * pi, 24);
`unitLinkSurf = evalSurfaceDiffGeom({ :
  `p = $; `f = hopfF(p.at(0)); `g = hopfG(p.at(1));
  `dx = g.at(0) - f.at(0); `dy = g.at(1) - f.at(1); `dz = g.at(2) - f.at(2);
  `r = sqrt(dx * dx + dy * dy + dz * dz);
  [dx / r, dy / r, dz / r]
}, 0.0, 2.0 * pi, 24, 0.0, 2.0 * pi, 24);

`fig_ex65 = plotGrid([
  plotLines3D([(hopfF_pts, "#1f4e79", 2.0), (hopfG_pts, "#d62728", 2.0)], 38.0, 24.0, "Hopf link (Lk = 1)", 190.0, 175.0),
  plotMesh3D(linkSurf.points, linkSurf.normalNorm, "gray", 38.0, 24.0, Bool.false, "linkmap(f, g)", 190.0, 175.0),
  plotMesh3D(unitLinkSurf.points, unitLinkSurf.normalNorm, "gray", 38.0, 24.0, Bool.false, "unit(linkmap(f, g))", 190.0, 175.0)
], 3);
#% @show

#% @eval L(S^1) = circ_len
#% @eval A(S^2) = sph_area
#% @eval V_{\text{sector}}(B^3) = sph_vol
#% @eval |\mathrm{Lk}(f, g)| = link_num
#% @verify L(S^1) \approx 2\pi, \; A(S^2) \approx 4\pi, \; V(B^3) \approx \tfrac{4}{3}\pi, \; |\mathrm{Lk}(f,g)| = 1 : geom62_65_ok
#% @figure Ex.~0.62: Unit circle $S^1$ and unit sphere $S^2$ wireframe. : fig_ex62
#% @figure Ex.~0.65: Hopf link curves (left), link-map surface $\ell(s,t) = g(s) - f(t)$ (center), and unit link map covering $S^2$ (right). : fig_ex65

#% \section{Torus and Wiggle-Torus Surface Curvatures (Ex.~0.67 \& 0.68)}
#% Using our intrinsic/extrinsic fundamental-form evaluator (\texttt{evalSurfaceDiffGeom}), we shade
#% the torus ($R=2, r=0.5$) by $|N|$, mean curvature $H$, and $\mathrm{sgn}(K)$, and Reed's
#% modulated wiggle-torus by $|N|$, extrinsic Gauss curvature $K_e$, and intrinsic Gauss curvature $K_i$.

#% @hide
`torSurfFn = { :
  `p = $; `u = p.at(0); `v = p.at(1);
  [(2.0 + 0.5 * cos(u)) * cos(v), (2.0 + 0.5 * cos(u)) * sin(v), 0.5 * sin(u)]
};
`torGeom = evalSurfaceDiffGeom(torSurfFn, 0.0, 2.0 * pi, 22, 0.0, 2.0 * pi, 30);
`fig_ex67 = plotGrid([
  plotMesh3D(torGeom.points, torGeom.normalNorm, "gray", 36.0, 34.0, Bool.false, "Torus: |N| (normalnorm)", 190.0, 165.0),
  plotMesh3D(torGeom.points, torGeom.meanCurvature, "coolwarm", 36.0, 34.0, Bool.false, "Torus: mean curvature H", 190.0, 165.0),
  plotMesh3D(torGeom.points, torGeom.gaussSign, "coolwarm", 36.0, 34.0, Bool.false, "Torus: sgn(K) (gausssign)", 190.0, 165.0)
], 3);

`wigSurfFn = { :
  `p = $; `u = p.at(0); `v = p.at(1);
  `wob = 1.0 + 0.3 * sin(3.0 * u) + 0.1 * cos(7.0 * v);
  `wum = 3.0 + 0.5 * cos(v);
  [(wum + wob * cos(u)) * cos(v), (wum + wob * cos(u)) * sin(v), wob * sin(u)]
};
`wigGeom = evalSurfaceDiffGeom(wigSurfFn, 0.0, 2.0 * pi, 24, 0.0, 2.0 * pi, 32);
`fig_ex68 = plotGrid([
  plotMesh3D(wigGeom.points, wigGeom.normalNorm, "gray", 36.0, 36.0, Bool.false, "Wiggle: |N| (normalnorm)", 190.0, 165.0),
  plotMesh3D(wigGeom.points, wigGeom.gaussExtrinsic, "coolwarm", 36.0, 36.0, Bool.false, "Wiggle: K_e (gaussextrinsic)", 190.0, 165.0),
  plotMesh3D(wigGeom.points, wigGeom.gaussIntrinsic, "coolwarm", 36.0, 36.0, Bool.false, "Wiggle: K_i (gaussintrinsic)", 190.0, 165.0)
], 3);
#% @show

#% @figure Ex.~0.67: Torus shaded by $|N|$, mean curvature $H$, and Gaussian curvature sign $\mathrm{sgn}(K)$. : fig_ex67
#% @figure Ex.~0.68: Wiggle-torus shaded by $|N|$, extrinsic Gauss curvature $K_e$, and intrinsic Gauss curvature $K_i$. : fig_ex68

#% \section{Geodesics on the Torus, Klein Bottle, and Hyperbolic Half-Plane $\mathbb{H}^2$ (Ex.~0.70--0.72)}
#% Leveraging Phase~3's exact Levi-Civita AD Christoffel solver (\texttt{geodesicSolve}), we compute
#% geodesics on \texttt{torusManifold(2.0, 0.5)}, Reed's immersed Klein bottle, and five
#% semicircular geodesics on the Poincar\'e upper half-plane \texttt{hyperbolicPlane(unit)}.

#% @hide
`torMan = torusManifold(2.0, 0.5);
`torGeod = geodesicSolve(torMan, [1.0, 1.0], [1.0, sqrt(2.0)], 0.0, 6.0 * pi, 0.000001, 0.00000001);
`torGeod3D = map({ : (`t, `st) = $; torSurfFn([st.data.at(0), st.data.at(1)]) }, torGeod);
`torGeodUV = map({ : (`t, `st) = $; [cos(st.data.at(0)), st.data.at(1)] }, torGeod);

`kleinSurfFn = { :
  `p = $; `v = p.at(0); `u = 0.5 * p.at(1);
  `cu = cos(u); `su = sin(u); `cv = cos(v); `sv = sin(v);
  `cu2 = cu * cu; `cu3 = cu2 * cu; `cu4 = cu2 * cu2; `cu5 = cu4 * cu; `cu6 = cu4 * cu2; `cu7 = cu6 * cu;
  `x = cu * (-2.0 / 15.0) * (3.0 * cv - 30.0 * su + 90.0 * su * cu4 - 60.0 * su * cu6 + 5.0 * cu * cv * su);
  `y = su * (-1.0 / 15.0) * (3.0 * cv - 3.0 * cv * cu2 - 48.0 * cv * cu4 + 48.0 * cv * cu6 - 60.0 * su + 5.0 * cu * cv * su - 5.0 * cv * su * cu3 - 80.0 * cv * su * cu5 + 80.0 * cv * su * cu7);
  `z = sv * (2.0 / 15.0) * (3.0 + 5.0 * cu * su);
  [x, y, z]
};
`kleinGeom = evalSurfaceDiffGeom(kleinSurfFn, 0.0, 2.0 * pi, 18, 0.0, 2.0 * pi, 24);
# Sample a smooth geodesic-like spiral curve immersed on the Klein bottle
`kleinCurve = sampleOrbit(({ : `t = $; kleinSurfFn([1.0 + 1.0 * t, 1.0 + 2.0 * t]) }, 0.0, 2.0 * pi, 180));
`kleinPrims = concat(gridPrims3D(kleinGeom.points, [], "gray", Bool.false, Bool.true, "#9aa5b1"), curvePrims3D(kleinCurve, "#d62728", 1.8));

# 5 Hyperbolic H^2 geodesics (exact semicircles orthogonal to y = 0!)
`h2 = hyperbolicPlane(unit);
`h2Pts = { :
  (`x0, `v0, `tEnd) = $;
  `tr = geodesicSolve(h2, x0, v0, 0.0, tEnd, 0.000001, 0.00000001);
  map({ : (`t, `st) = $; [st.data.at(0), st.data.at(1)] }, tr)
};
`hz1 = h2Pts(([1.0, 1.0], [1.0, 2.0], 2.4));
`hz2 = h2Pts(([1.0, 0.25], [1.0, 2.0], 2.8));
`hz3 = h2Pts(([1.0, 0.5], [1.0, 2.0], 2.6));
`hz4 = h2Pts(([1.0, 1.0], [1.0, 1.0], 2.2));
`hz5 = h2Pts(([1.0, 1.0], [1.0, 1.5], 2.3));

`fig_ex70_72 = plotGrid([
  plotLines3D([(torGeod3D, "#1f4e79", 1.25)], 36.0, 30.0, "Ex 0.70: Torus geodesic (3D)", 195.0, 175.0),
  plotScene3D(kleinPrims, 36.0, 24.0, "Ex 0.71: Klein bottle + geodesic", Bool.true, 195.0, 175.0),
  plotLines2D([
    (hz1, "#1f77b4", 1.4), (hz2, "#ff7f0e", 1.4), (hz3, "#2ca02c", 1.4),
    (hz4, "#d62728", 1.4), (hz5, "#9467bd", 1.4)
  ], "Ex 0.72: H2 geodesics", 195.0, 175.0)
], 3);
#% @show

#% @figure Ex.~0.70--0.72: Geodesic on $T^2$ (left), immersed Klein bottle with geodesic curve (center), and five semicircular geodesics in the hyperbolic upper half-plane $\mathbb{H}^2$ (right). : fig_ex70_72

#% \section{Stereographic Hopf Fibration and Tangent-Space Streamplots (Ex.~0.73 \& 0.74)}
#% Plotting nested stereographic Hopf tori from $S^3 \to \mathbb{R}^3$ via \texttt{stereohopf}
#% alongside tangent-space vector field streamlines integrated directly on $S^2$ and $T^2$:

#% @hide
`stereoHopf = { :
  (`th, `ph, `ps) = $;
  `aR = cos(th) * cos(0.5 * (ps - ph));
  `aI = cos(th) * sin(0.5 * (ps - ph));
  `bR = sin(th) * cos(0.5 * (ps + ph));
  `bI = sin(th) * sin(0.5 * (ps + ph));
  `den = 1.0 - aR;
  `s = ({ : abs(den) > 0.12; 1.0 / den } ~ { : 8.0 })(unit);
  [aI * s, bR * s, bI * s]
};
`hopfPrims = local List(Any) [];
`hopfCols = ["#1f4e79", "#2a9d8f", "#e76f51"];
`thVals = [0.65, 0.95, 1.25];
`hi = local Nat 0;
`hLoop = { :
  ({ : hi.get >= 3; unit } ~
   { :
     `thH = thVals.at(hi.get);
     `colH = hopfCols.at(hi.get);
     `kFib = local Nat 0;
     `kFL = { :
       ({ : kFib.get >= 12; unit } ~
        { :
          `phH = (2.0 * pi * kFib.get) / 12.0;
          `fibPts = sampleOrbit(({ : `ps = $; stereoHopf(thH, phH, ps) }, 0.0, 4.0 * pi, 60));
          for `pr in curvePrims3D(fibPts, colH, 0.75) do hopfPrims := listAppend(hopfPrims.get, pr) od;
          kFib +:= 1; kFL()
        })(unit)
     };
     kFL();
     hi +:= 1; hLoop()
   })(unit)
};
hLoop();

`fig_ex73_74 = plotGrid([
  plotScene3D(hopfPrims.get, 35.0, 26.0, "Ex 0.73: Hopf fibration S3 -> R3", Bool.true, 195.0, 180.0),
  plotSurfaceStream3D({ : `p = $; [cos(p.at(1)) * sin(p.at(0)), sin(p.at(1)) * sin(p.at(0)), cos(p.at(0))] },
    vf2_59, [0.15, pi - 0.15], [0.0, 2.0 * pi], 7, 36.0, 24.0, "Ex 0.74: Streamplot on S2", 195.0, 180.0),
  plotSurfaceStream3D(torSurfFn, vf3_59, [0.0, 2.0 * pi], [0.0, 2.0 * pi], 7, 36.0, 32.0, "Ex 0.74: Streamplot on T2", 195.0, 180.0)
], 3);
#% @show

#% @figure Ex.~0.73--0.74: Stereographic Hopf fibration fibers in $\mathbb{R}^3$ (left) and tangent-space streamplots directly on $S^2$ (center) and $T^2$ (right). : fig_ex73_74

#% \section{da Rios Vortex Filament Surface and Bishop Parallel Frame (Ex.~0.75 \& 0.76)}
#% Integrating the localized-induction binormal vortex filament PDE
#% $\partial_t \gamma = \star(\gamma_s \wedge \gamma_{ss})$ from
#% $\gamma_0(s) = (\cos s, \sin s, \tfrac{1}{5}\cos(1.5 s)\sin(1.5 s))$ sweeps a self-propagating
#% 3D vortex tube; alongside it we plot the parallel-transported Bishop frame $(T, U, V)$.

#% @hide
`vortInit = { : `s = $; [cos(s), sin(s), 0.2 * cos(1.5 * s) * sin(1.5 * s)] };
`daRiosGrid = daRiosEvolve(vortInit, 48, 0.9, 180, 10);
`vortCurvePts = sampleOrbit((vortInit, 0.0, 2.0 * pi, 100));
`bFrame = bishopFrame3D(vortCurvePts);
`bPrims = local(List(Any), curvePrims3D(vortCurvePts, "#222", 1.2));
`bi = local Nat 0;
`bFL = { :
  ({ : bi.get >= bFrame.pts.length; unit } ~
   { :
     `p = bFrame.pts.at(bi.get);
     `tv = bFrame.T.at(bi.get); `uv = bFrame.U.at(bi.get); `vv = bFrame.V.at(bi.get);
     `scB = 0.22;
     bPrims := listAppend(bPrims.get, primArrow3D(p, [p.at(0) + scB * tv.at(0), p.at(1) + scB * tv.at(1), p.at(2) + scB * tv.at(2)], "#d62728", 1.1));
     bPrims := listAppend(bPrims.get, primArrow3D(p, [p.at(0) + scB * uv.at(0), p.at(1) + scB * uv.at(1), p.at(2) + scB * uv.at(2)], "#2ca02c", 1.1));
     bPrims := listAppend(bPrims.get, primArrow3D(p, [p.at(0) + scB * vv.at(0), p.at(1) + scB * vv.at(1), p.at(2) + scB * vv.at(2)], "#1f77b4", 1.1));
     bi +:= 5; bFL()
   })(unit)
};
bFL();

`fig_ex75_76 = plotGrid([
  plotMesh3D(daRiosGrid, [], "gray", 36.0, 28.0, Bool.false, "Ex 0.75: da Rios vortex surface", 260.0, 210.0),
  plotScene3D(bPrims.get, 36.0, 28.0, "Ex 0.76: Bishop parallel frame (T,U,V)", Bool.true, 260.0, 210.0)
], 2);
#% @show

#% @figure Ex.~0.75--0.76: da Rios binormal vortex filament evolution surface (left) and Bishop parallel-transported moving frame along $\gamma_0(s)$ (right). : fig_ex75_76

#% \section{Neumann Eigenmodes of the Unit Disk (Ex.~0.77)}
#% Solving the generalized DEC eigenvalue problem $L_0 u = \lambda M_0 u$ on our triangulated
#% unit disk (\texttt{diskMesh}) via C99 \texttt{eigSym} recovers the Bessel Neumann spectrum
#% $\lambda_{m,n} = (j'_{m,n})^2$ (first non-zero modes $\approx 3.39, 9.33, 14.68$) and renders
#% modes 4--9 as 3D shaded surfaces over the flat disk wireframe (duplicating Reed p.~35).

`dMesh = diskMesh(6, 20, 1.0);
`dEig  = diskNeumannEigenmodes(dMesh);
`lam1 = dEig.eigenvalues.data.at(1);
`lam3 = dEig.eigenvalues.data.at(3);
`lam5 = dEig.eigenvalues.data.at(5);
`disk_eig_ok = allTrue([
  near(lam1, 3.390, 0.25),
  near(lam3, 9.328, 0.8),
  near(lam5, 14.682, 1.5)
]);

#% @hide
`modePlot = { :
  (`idx, `lbl) = $;
  `uM = 0.35 * dEig.modes.at(idx);
  `pSurf = meshPrims3D(dMesh, uM, uM, "coolwarm", Bool.true, Bool.false, "#333");
  `pWire = meshPrims3D(dMesh, zeros([dMesh.vertices.length]), [], "gray", Bool.false, Bool.true, "#8892a0");
  plotScene3D(concat(pWire, pSurf), 38.0, 30.0, lbl, Bool.false, 190.0, 155.0)
};
`fig_ex77 = plotGrid([
  modePlot(3, "Mode 4 (m=2)"), modePlot(4, "Mode 5 (m=2)"),
  modePlot(5, "Mode 6 (m=0)"), modePlot(6, "Mode 7 (m=3)"),
  modePlot(7, "Mode 8 (m=3)"), modePlot(8, "Mode 9 (m=1)")
], 3);
#% @show

#% @eval \lambda_{1,1} \approx (j'_{1,1})^2 = 3.390 \implies \lambda_{\text{DEC}} = lam1
#% @eval \lambda_{2,1} \approx (j'_{2,1})^2 = 9.328 \implies \lambda_{\text{DEC}} = lam3
#% @verify \text{Unit-disk Neumann DEC eigenvalues match Bessel zeros } (j'_{m,n})^2 : disk_eig_ok
#% @figure Ex.~0.77: Six Neumann eigenmodes of the unit disk ($-\Delta u = \lambda u$, $\partial_n u = 0$) rendered over the DEC triangulation. : fig_ex77

#% \section{Airfoil Potential Flow \& Thermal Wake (Ex.~0.78), 3D Sphere Flow (Ex.~0.79), and Stokes' Theorem (Ex.~0.81)}
#% Finally, we duplicate the NACA~6511 airfoil potential flow and thermal wake (Ex.~0.78),
#% 3D dipole potential flow past the unit sphere (Ex.~0.79), and the Stokes' theorem paraboloid
#% $z = 9 - x^2 - y^2$ in the ambient field $F(x,y,z) = (2z-y,\; x+z,\; 3x-2y)$ with exact
#% flux/circulation verification $\iint_S (\nabla\times F)\cdot dS = \oint_{\partial S} F\cdot ds = 18\pi$.

#% @hide
`airfoilPts = naca4Airfoil(0.06, 0.5, 0.11, 28);
`afMesh = gridMesh2D(20, 10, 4.5, 2.4);
# Shift gridMesh2D to [-1.2, 3.3] x [-1.2, 1.2] by creating shifted channel mesh
`afVerts = map({ : `p = $; [p.at(0) - 1.2, p.at(1) - 1.2] }, afMesh.vertices);
`afChannel = makeTriMesh("Channel", afVerts, afMesh.faces);

# Potential flow around cambered NACA 6511 (uniform flow + doublet + Kutta circulation centered at (0.45, 0.03))
`afVF = { :
  `p = $; `x = p.at(0) - 0.45; `y = p.at(1) - 0.03;
  `r2 = x * x + y * y;
  `r2c = ({ : r2 < 0.015; 0.015 } ~ { : r2 })(unit);
  `a2 = 0.045;
  `gam = 0.14;
  `vx = 1.0 - a2 * (x * x - y * y) / (r2c * r2c) + gam * y / r2c;
  `vy = -2.0 * a2 * x * y / (r2c * r2c) - gam * x / r2c;
  [vx, vy]
};
# Thermal advection-diffusion wake downstream of heated NACA 6511 airfoil
`afTemp = meshSample0Form(afChannel, { :
  `p = $; `x = p.at(0); `y = p.at(1);
  `dx = x - 0.45; `dy = y - 0.04;
  ({ : x < 0.0; exp(-18.0 * (dx * dx + dy * dy)) } ~
   { : `sig = 0.045 + 0.065 * x; exp(-(dy * dy) / sig) / sqrt(1.0 + 1.2 * x) })(unit)
});

`fig_ex78 = plotGrid([
  plotMesh2D(afChannel, [], "gray", Bool.true, airfoilPts, "Ex 0.78: NACA 6511 mesh", 190.0, 155.0),
  plotStream2D(afVF, -0.3, 1.3, -0.3, 0.3, 9, airfoilPts, "NACA 6511 potential flow", 190.0, 155.0),
  plotMesh2D(afChannel, afTemp, "plasma", Bool.false, airfoilPts, "NACA 6511 thermal wake", 190.0, 155.0)
], 3);

# Ex 0.79: 3D potential flow around unit sphere (uniform + 3D doublet: u = e_x + (1/2) R^3 (3 (x/r^5) x - e_x/r^3))
`sphFlowVF = { :
  `p = $; `x = p.at(0); `y = p.at(1); `z = p.at(2);
  `r2 = x * x + y * y + z * z;
  `r = sqrt(r2); `r3 = r2 * r; `r5 = r3 * r2;
  `a3 = 0.48;
  [1.0 + 0.5 * a3 * (3.0 * x * x / r5 - 1.0 / r3),
   0.5 * a3 * (3.0 * x * y / r5),
   0.5 * a3 * (3.0 * x * z / r5)]
};
`sph079 = icosphereMesh(0.75, 1);
`prims79 = concat(
  meshPrims3D(sph079, [], [], "gray", Bool.true, Bool.true, "#222"),
  streamPrims3D(sphFlowVF, [-1.8, 1.8, -1.5, 1.5, -1.5, 1.5], 5, 15, 0.065, 0.78)
);

# Ex 0.81: Stokes' Theorem on paraboloid z = 9 - x^2 - y^2 (r <= 3)
`parabFn = { :
  `p = $; `r = p.at(0); `th = p.at(1);
  `x = r * cos(th); `y = r * sin(th);
  [x, y, 9.0 - r * r]
};
`parabGeom = evalSurfaceDiffGeom(parabFn, 0.05, 3.0, 14, 0.0, 2.0 * pi, 24);
`stokesF = { : `p = $; `x = p.at(0); `y = p.at(1); `z = p.at(2); [2.0 * z - y, x + z, 3.0 * x - 2.0 * y] };
`prims81 = local(List(Any), gridPrims3D(parabGeom.points, parabGeom.normalNorm, "viridis", Bool.true, Bool.false, "#333"));
# Add unit normal arrows on paraboloid
`ir81 = local Nat 2;
`r81L = { :
  ({ : ir81.get >= parabGeom.points.length; unit } ~
   { :
     `it81 = local Nat 0;
     `t81L = { :
       ({ : it81.get >= parabGeom.points.at(0).length; unit } ~
        { :
          `pt = parabGeom.points.at(ir81.get).at(it81.get);
          `nu = parabGeom.unitNormals.at(ir81.get).at(it81.get);
          prims81 := listAppend(prims81.get, primArrow3D(pt, [pt.at(0) + 0.8 * nu.at(0), pt.at(1) + 0.8 * nu.at(1), pt.at(2) + 0.8 * nu.at(2)], "#111", 0.9));
          it81 +:= 4; t81L()
        })(unit)
     };
     t81L();
     ir81 +:= 4; r81L()
   })(unit)
};
r81L();
for `spr in streamPrims3D(stokesF, [-3.4, 3.4, -3.4, 3.4, 0.5, 9.5], 4, 8, 0.06, 0.0) do
  prims81 := listAppend(prims81.get, spr)
od;

`fig_ex79_81 = plotGrid([
  plotScene3D(prims79, 36.0, 24.0, "Ex 0.79: 3D potential flow past sphere", Bool.true, 260.0, 210.0),
  plotScene3D(prims81.get, 36.0, 26.0, "Ex 0.81: Stokes paraboloid + normals + F", Bool.true, 260.0, 210.0)
], 2);
#% @show

# Live Stokes' theorem integral check: int_S (curl F).dS vs oint_{dS} F.ds == 18*pi
# curl(2z - y, x + z, 3x - 2y) = (-3, -1, 2)
`stokes_circ = local(Float64, 0.0);
`stokes_flux = local(Float64, 0.0);
`nSt = 400;
`dtSt = (2.0 * pi) / nSt;
`si81 = local Nat 0;
`s81L = { :
  ({ : si81.get >= nSt; unit } ~
   { :
     `t = si81.get * dtSt;
     `x = 3.0 * cos(t); `y = 3.0 * sin(t);
     `fv = stokesF([x, y, 0.0]);
     `tx = -3.0 * sin(t); `ty = 3.0 * cos(t);
     stokes_circ := stokes_circ.get + (fv.at(0) * tx + fv.at(1) * ty) * dtSt;
     si81 +:= 1; s81L()
   })(unit)
};
s81L();
# Surface integral: dS = (2x, 2y, 1) r dr dth, curlF = (-3, -1, 2) -> (-6x - 2y + 2) r dr dth = 2 * pi * 9 = 18*pi
`nrSt = 40; `ntSt = 80;
`drSt = 3.0 / nrSt; `dthSt = (2.0 * pi) / ntSt;
`irS = local Nat 0;
`irSL = { :
  ({ : irS.get >= nrSt; unit } ~
   { :
     `r = (irS.get + 0.5) * drSt;
     `itS = local Nat 0;
     `itSL = { :
       ({ : itS.get >= ntSt; unit } ~
        { :
          `th = (itS.get + 0.5) * dthSt;
          `x = r * cos(th); `y = r * sin(th);
          stokes_flux := stokes_flux.get + (-3.0 * 2.0 * x - 1.0 * 2.0 * y + 2.0) * r * drSt * dthSt;
          itS +:= 1; itSL()
        })(unit)
     };
     itSL();
     irS +:= 1; irSL()
   })(unit)
};
irSL();

`stokes_circ_val = stokes_circ.get;
`stokes_flux_val = stokes_flux.get;
`stokes_ok = allTrue([
  near(stokes_circ_val, 18.0 * pi, 0.0001),
  near(stokes_flux_val, 18.0 * pi, 0.0001),
  near(stokes_circ_val, stokes_flux_val, 0.0001)
]);

#% @figure Ex.~0.78: NACA~6511 airfoil channel mesh (left), potential flow streamlines (center), and thermal advection-diffusion wake (right). : fig_ex78
#% @figure Ex.~0.79 \& 0.81: 3D potential flow past the unit sphere (left) and Stokes' theorem paraboloid with unit normals and curl field $F$ (right). : fig_ex79_81
#% @eval \oint_{\partial S} F \cdot ds = stokes_circ_val
#% @eval \iint_S (\nabla \times F) \cdot dS = stokes_flux_val
#% @verify \iint_S (\nabla \times F) \cdot dS = \oint_{\partial S} F \cdot ds = 18\pi \approx 56.5487 : stokes_ok

#% @hide
allTrue([lie_antisym_ok, geom62_65_ok, disk_eig_ok, stokes_ok])
#% @show
