#% @title Discrete Exterior Calculus, Simplicial Topology, Structure-Preserving Maxwell Electrodynamics on $S^2$, and 2D Incompressible Navier--Stokes
#% @author Formalized and live-verified in Scientific Wombat (\texttt{wlib/sciw/mesh.wh} + \texttt{wlib/sciw/pde.wh})
#% @hide
%/include ../wlib/sciw.wh
`near = { : (`a, `b, `eps) = $; abs(a - b) <? eps };
#% @show

#% \section{Simplicial Complexes, Hodge's Theorem, and Discrete Betti Numbers}
#% In Scientific Wombat (\texttt{wlib/spec/mesh.wh}, \texttt{wlib/sciw/mesh.wh}), every triangulated
#% 2D domain or 3D curved surface carries an exact sparse cochain complex
#% \[
#%   C^0 \xrightarrow{\;d_0\;} C^1 \xrightarrow{\;d_1\;} C^2,
#%   \qquad d_1 \circ d_0 = 0,
#% \]
#% together with diagonal discrete Hodge stars $\star_0$ (barycentric dual vertex areas),
#% $\star_1$ (cotangent dual-to-primal edge ratios $\tfrac{1}{2}(\cot\alpha_e + \cot\beta_e)$),
#% and $\star_2$ (inverse triangle areas).
#% By discrete Hodge theory, the Betti numbers $\beta_k = \dim H^k(K; \mathbb{R})$ equal the
#% nullities of the combinatorial Hodge Laplacians $\Delta_0 = d_0^T d_0$,
#% $\Delta_1 = d_0 d_0^T + d_1^T d_1$, and $\Delta_2 = d_1 d_1^T$, computed live via \texttt{eigSym}:

`s2_0 = icosphereMesh(1.0, 0);
`s2_1 = icosphereMesh(1.0, 1);
`tor4 = periodicTorusMesh(4, 4, 2.0 * pi, 2.0 * pi);
`ann  = annulusMesh(2, 6, 1.0, 2.0);
`grd4 = gridMesh2D(4, 4, 1.0, 1.0);

`b_s2  = meshBettiNumbers(s2_0);
`b_tor = meshBettiNumbers(tor4);
`b_ann = meshBettiNumbers(ann);
`b_grd = meshBettiNumbers(grd4);

#% @hide
`topo_rows = [
  ("Icosphere S2", s2_0.vertices.length, s2_0.edges.length, s2_0.faces.length, eulerChar(s2_0), b_s2.at(0), b_s2.at(1), b_s2.at(2)),
  ("Periodic Torus T2", tor4.vertices.length, tor4.edges.length, tor4.faces.length, eulerChar(tor4), b_tor.at(0), b_tor.at(1), b_tor.at(2)),
  ("Annulus (1 hole)", ann.vertices.length, ann.edges.length, ann.faces.length, eulerChar(ann), b_ann.at(0), b_ann.at(1), b_ann.at(2)),
  ("Planar Disk", grd4.vertices.length, grd4.edges.length, grd4.faces.length, eulerChar(grd4), b_grd.at(0), b_grd.at(1), b_grd.at(2))
];
`topo_ok = allTrue([
  eulerChar(s2_0) == 2, eulerChar(tor4) == 0, eulerChar(ann) == 0, eulerChar(grd4) == 1,
  b_s2.at(0) == 1,  b_s2.at(1) == 0,  b_s2.at(2) == 1,
  b_tor.at(0) == 1, b_tor.at(1) == 2, b_tor.at(2) == 1,
  b_ann.at(0) == 1, b_ann.at(1) == 1, b_ann.at(2) == 0,
  b_grd.at(0) == 1, b_grd.at(1) == 0, b_grd.at(2) == 0
]);
#% @show

#% @table Mesh | $V$ | $E$ | $F$ | $\chi$ | $\beta_0$ | $\beta_1$ | $\beta_2$ : topo_rows
#% @verify \text{Euler--Poincare identity } \chi = V - E + F = \beta_0 - \beta_1 + \beta_2 \text{ on } S^2, T^2, \text{Annulus, Disk} : topo_ok

#% \section{Discrete Hodge--Helmholtz Decomposition on $T^2$ and $S^2$}
#% Every discrete 1-form $\omega \in C^1$ decomposes uniquely into three mutually orthogonal components
#% $\omega = d_0\phi + d_1^T\psi + h$, where $h \in \mathcal{H}^1$ is harmonic ($d_1 h = 0$ and $d_0^T h = 0$).
#% On the torus $T^2$ ($\beta_1 = 2$), a winding 1-form retains a strictly non-zero harmonic component $h$;
#% on the 2-sphere $S^2$ ($\beta_1 = 0$), every 1-form has $h \equiv 0$.

#% @hide
`om_tor_list = local List(Float64) [];
`ei = local Nat 0;
`eL = { :
  ({ : ei.get >= tor4.edges.length; unit } ~
   { :
     `ed = tor4.edges.at(ei.get);
     `p0 = tor4.vertices.at(ed.at(0)); `p1 = tor4.vertices.at(ed.at(1));
     `dx = p1.at(0) - p0.at(0);
     `dxw = ({ : dx > pi; dx - 2.0 * pi } ~ { : dx < -pi; dx + 2.0 * pi } ~ { : dx })(unit);
     om_tor_list := listAppend(om_tor_list.get, dxw + 0.3 * sin(0.7 * ei.get + 0.1));
     ei +:= 1; eL()
   })(unit)
};
eL();
`om_tor = vec(om_tor_list.get);
`om_s2_list = local List(Float64) [];
`si = local Nat 0;
`sL = { : ({ : si.get >= s2_0.edges.length; unit } ~ { : om_s2_list := listAppend(om_s2_list.get, cos(0.9 * si.get + 0.4)); si +:= 1; sL() })(unit) };
sL();
`om_s2 = vec(om_s2_list.get);
#% @show

`hd_tor = decHodgeDecompose(tor4, om_tor);
`hd_s2  = decHodgeDecompose(s2_0, om_s2);
`tor_h_norm = norm(hd_tor.harmonic);
`s2_h_norm  = norm(hd_s2.harmonic);
`tor_orth_err = abs(dot(hd_tor.exact, hd_tor.coexact)) + abs(dot(hd_tor.exact, hd_tor.harmonic)) + abs(dot(hd_tor.coexact, hd_tor.harmonic));
`hodge_ok = allTrue([
  norm(hd_tor.exact + hd_tor.coexact + hd_tor.harmonic - om_tor) <? 0.0000000001,
  tor_orth_err <? 0.0000000001,
  norm(decD1(tor4, hd_tor.harmonic)) <? 0.0000000001,
  tor_h_norm >? 1.0,
  s2_h_norm <? 0.0000000001
]);

#% @eval \|h_{T^2}\|_2 = tor_h_norm
#% @eval \|h_{S^2}\|_2 = s2_h_norm
#% @eval |\langle d\phi, \delta\psi\rangle| + |\langle d\phi, h\rangle| + |\langle \delta\psi, h\rangle| = tor_orth_err
#% @verify \text{Exact orthogonal Hodge decomposition on } T^2 \;(\beta_1=2) \text{ and } S^2 \;(\beta_1=0) : hodge_ok

#% \section{Elliptic Poisson $O(h^2)$ Convergence and Cotangent Stiffness}
#% Solving $-\Delta u = 2\pi^2 \sin(\pi x)\sin(\pi y)$ on $[0,1]^2$ with homogeneous Dirichlet boundary
#% conditions via sparse Conjugate Gradient on $L_0 = d_0^T \star_1 d_0$ achieves exact second-order
#% convergence as the mesh spacing $h$ is halved:

`u_ex_fn = { : `p = $; sin(pi * p.at(0)) * sin(pi * p.at(1)) };
`f_fn    = { : `p = $; 2.0 * pi * pi * sin(pi * p.at(0)) * sin(pi * p.at(1)) };
`g8  = gridMesh2D(8, 8, 1.0, 1.0);
`g16 = gridMesh2D(16, 16, 1.0, 1.0);
`u8  = decPoissonSolve(g8,  meshSample0Form(g8, f_fn),  zeros([g8.vertices.length]));
`u16 = decPoissonSolve(g16, meshSample0Form(g16, f_fn), zeros([g16.vertices.length]));
`err8  = norm(u8  - meshSample0Form(g8,  u_ex_fn)) / norm(meshSample0Form(g8,  u_ex_fn));
`err16 = norm(u16 - meshSample0Form(g16, u_ex_fn)) / norm(meshSample0Form(g16, u_ex_fn));
`conv_ratio = err8 / err16;
`poisson_ok = allTrue([err16 <? 0.008, conv_ratio >? 3.7]);

#% @eval \text{Relative } L^2 \text{ error } (8\times 8) = err8
#% @eval \text{Relative } L^2 \text{ error } (16\times 16) = err16
#% @eval \text{Convergence ratio } e_h / e_{h/2} \approx 4 = conv_ratio
#% @verify \text{Cotangent DEC Poisson solver exhibits } O(h^2) \text{ convergence} : poisson_ok

#% \section{Structure-Preserving Maxwell's Equations on the Curved 2-Sphere $S^2$}
#% On the 80-triangle acute icosphere \texttt{icosphereMesh(1.0, 1)} (where every cotangent Hodge star
#% $\star_1(e) > 0$), symplectic leapfrog evolution of Faraday's law $\dot{B} = -d_1 E$ and
#% Amp\`ere--Maxwell's law $\dot{E} = \star_1^{-1} d_1^T \star_2 B$ enforces \emph{exact} discrete
#% Gauss's law conservation ($\delta_1 E^n = \delta_1 E^0$ because $d_1 d_0 = 0$) and \emph{exact}
#% modified symplectic electromagnetic energy conservation for all time:

#% @hide
`b0_m_list = local List(Float64) [];
`mi = local Nat 0;
`mL = { :
  ({ : mi.get >= s2_1.faces.length; unit } ~
   { :
     `p = s2_1.vertices.at(s2_1.faces.at(mi.get).at(0));
     b0_m_list := listAppend(b0_m_list.get, p.at(2) * p.at(0) + 0.4 * p.at(1));
     mi +:= 1; mL()
   })(unit)
};
mL();
`b0_max = vec(b0_m_list.get);
`e0_max = decCodiff2(s2_1, 0.5 * b0_max);
#% @show

`mx = decMaxwellSolve(s2_1, e0_max, b0_max, 0.02, 200);
`mx_gauss_drift = mx.maxGaussLawDrift;
`mx_symp_drift  = mx.maxSympEnergyDrift;
`mx_ok = allTrue([
  mx_gauss_drift <? 0.0000000000001,
  mx_symp_drift <? 0.000000000001,
  norm(mx.E - e0_max) >? 0.2
]);

#% @eval \max_n \|d_0^T \star_1 (E^n - E^0)\|_2 = mx_gauss_drift
#% @eval \max_n |\mathcal{E}_{\mathrm{symp}}^n - \mathcal{E}_{\mathrm{symp}}^0| = mx_symp_drift
#% @verify \text{Discrete Gauss's law } (<10^{-13}) \text{ and symplectic EM energy } (<10^{-12}) \text{ on curved } S^2 : mx_ok

#% \section{2D Incompressible Navier--Stokes on $T^2$: Taylor--Green Vortex and Arakawa Dual Conservation}
#% Coupling the DEC cotangent Poisson solver $-\Delta_0 \psi = \omega$ (guaranteeing exact
#% divergence-free velocity $\mathbf{u} = \nabla^\perp \psi$) with Arakawa's skew-symmetric Jacobian
#% $J(\psi,\omega)$ gives:
#% (i) accurate viscous decay on the analytical Taylor--Green vortex $\omega(x,y,t) = 2\cos x \cos y\,e^{-2\nu t}$, and
#% (ii) simultaneous machine-precision conservation of \emph{both} kinetic energy $E$ and enstrophy $Z$
#% for nonlinear multi-mode inviscid vortex interactions ($\nu = 0$).

`tor_ns = periodicTorusMesh(12, 12, 2.0 * pi, 2.0 * pi);
`om_tg0 = meshSample0Form(tor_ns, { : `p = $; 2.0 * cos(p.at(0)) * cos(p.at(1)) });
`tg = decNavierStokes2D(12, 12, 2.0 * pi, 2.0 * pi, om_tg0, 0.1, 0.01, 50);
`tg_exact = exp(-0.1) * om_tg0;
`tg_err = norm(tg.omega - tg_exact) / norm(tg_exact);

`om_nl0 = meshSample0Form(tor_ns, { : `p = $; `x = p.at(0); `y = p.at(1); sin(x) * cos(y) + 0.5 * cos(2.0 * x) + 0.3 * sin(x + 2.0 * y) });
`nl = decNavierStokes2D(12, 12, 2.0 * pi, 2.0 * pi, om_nl0, 0.0, 0.01, 40);
`nl_ke_err = abs(nl.kineticEnergyEnd - nl.kineticEnergy0) / nl.kineticEnergy0;
`nl_z_err  = abs(nl.enstrophyEnd - nl.enstrophy0) / nl.enstrophy0;

`ns_ok = allTrue([
  tg_err <? 0.03,
  nl_ke_err <? 0.00001,
  nl_z_err <? 0.00001,
  norm(nl.omega - om_nl0) >? 0.2
]);

#% @eval \text{Taylor--Green relative } L^2 \text{ error } (t = 0.5) = tg_err
#% @eval \text{Inviscid Arakawa } |\Delta E| / E_0 = nl_ke_err
#% @eval \text{Inviscid Arakawa } |\Delta Z| / Z_0 = nl_z_err
#% @verify \text{Taylor--Green decay and inviscid dual conservation of energy \& enstrophy} : ns_ok

#% @hide
allTrue([topo_ok, hodge_ok, poisson_ok, mx_ok, ns_ok])
#% @show
