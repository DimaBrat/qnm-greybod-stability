(* ::Package:: *)
(* ===================================================================
   Greybody factor vs quasinormal modes of the Schwarzschild potential
   with a Gaussian bump.  Wolfram Language port of the Python code in
   qnm-code/ (core.py, leaver.py, hpm.py).
   Units M = 1, tortoise coordinate x = r + 2 Log[r/2 - 1].
   Potential  V(x) = f [ l(l+1)/r^2 + (1 - s^2) 2/r^3 ] + eps Exp[-(x-x0)^2/(2 sig^2)]
   s = 0 scalar, s = 2 axial gravitational (Regge-Wheeler).
   All ODEs are integrated with NDSolve, Method -> "ExplicitRungeKutta"
   (DifferenceOrder 8 = embedded 8th-order pair, the analogue of DOP853).
   Run:  Get["qnm_greybody.wl"]   (or open in Mathematica and evaluate)
   =================================================================== *)

ClearAll["Global`*"];
$HistoryLength = 0;
rk = {"ExplicitRungeKutta", "DifferenceOrder" -> 8};

(* ---------- radius, potential, bump ---------- *)
rOfX[x_?NumericQ] := 2 (1 + ProductLog[Exp[x/2 - 1]]);   (* principal branch, fine near horizon and on the real axis *)
V0[r_, l_, s_] := (1 - 2/r) (l (l + 1)/r^2 + (1 - s^2) 2/r^3);
bump[x_, eps_, x0_, sig_] := eps Exp[-(x - x0)^2/(2 sig^2)];
Vfull[z_?NumericQ, l_, s_, eps_, x0_, sig_] := V0[rOfX[z], l, s] + bump[z, eps, x0, sig];

(* =================== 1. Leaver continued fraction =================== *)
(* units 2M = 1 inside, result converted to M = 1 *)
leaverCF[w_, l_, s_, n_: 3000] := Module[{a, b, g, t = 0},
  a[k_] := k^2 + (2 - 2 I w) k + 1 - 2 I w;
  b[k_] := -(2 k^2 + (2 - 8 I w) k - 8 w^2 - 4 I w + l (l + 1) + 1 - s^2);
  g[k_] := k^2 - 4 I w k - 4 w^2 - s^2;
  Do[t = g[k]/(b[k] - a[k] t), {k, n, 1, -1}];
  b[0] - a[0] t];
leaverQNM[l_, s_, guessM1_] := Module[{w},
  w /. FindRoot[leaverCF[w, l, s], {w, SetPrecision[2 guessM1, 30]}, WorkingPrecision -> 30]/2];

(* =================== 2. QNMs by complex scaling ===================
   real segment [xL, xR] + rays x = xR + t E^(I th), x = xL - t E^(I th), 0<=t<=T.
   On the rays the outgoing/ingoing solution decays, so integrating inward is stable. *)
Options[qnmShoot] = {"XL" -> -20., "XR" -> Automatic, "T" -> 250., "Theta" -> 30 Degree};
qnmSetup[l_, s_, eps_, x0_, sig_, OptionsPattern[qnmShoot]] := Module[
  {xL = OptionValue["XL"], xR, T = OptionValue["T"], th = OptionValue["Theta"], dR, dL, rRend, sol, rr, t},
  xR = If[OptionValue["XR"] === Automatic, Max[25., x0 + 6 sig], OptionValue["XR"]];
  dR = Exp[I th]; dL = -Exp[I th];
  (* r at the far end of the right ray: integrate dr/dx = f along the ray *)
  sol = NDSolveValue[{rr'[t] == (1 - 2/rr[t]) dR, rr[0] == rOfX[xR]}, rr[T], {t, 0, T},
     Method -> rk, PrecisionGoal -> 12, AccuracyGoal -> 14];
  <|"l" -> l, "s" -> s, "eps" -> eps, "x0" -> x0, "sig" -> sig, "xL" -> xL, "xR" -> xR, "T" -> T,
    "dR" -> dR, "dL" -> dL, "rRend" -> sol, "xm" -> (xL + xR)/2|>];

(* solution from one end to the matching point xm; returns {psi, psi'} *)
qnmSide[S_, w_, side_] := Module[{l = S["l"], s = S["s"], eps = S["eps"], x0 = S["x0"], sig = S["sig"],
   xa, d, T = S["T"], rend, sgn, xend, k, r, p, q, t, y1, y2},
  If[side === "R", xa = S["xR"]; d = S["dR"]; sgn = 1, xa = S["xL"]; d = S["dL"]; sgn = -1];
  xend = xa + T d;
  rend = If[side === "R", S["rRend"], rOfX[xend]];
  k = Sqrt[w^2 - V0[rend, l, s] - bump[xend, eps, x0, sig]];
  If[Re[k/w] < 0, k = -k];
  (* along the ray: x = xa + t d, t from T down to 0.  Near the horizon r from ProductLog. *)
  If[side === "R",
   y1 = NDSolveValue[{r'[t] == (1 - 2/r[t]) d, p'[t] == q[t] d,
       q'[t] == (V0[r[t], l, s] + bump[xa + t d, eps, x0, sig] - w^2) p[t] d,
       r[T] == rend, p[T] == 1, q[T] == sgn I k}, {r[0], p[0], q[0]}, {t, 0, T},
      Method -> rk, PrecisionGoal -> 12, AccuracyGoal -> 30],
   y1 = NDSolveValue[{p'[t] == q[t] d,
       q'[t] == (Vfull[xa + t d, l, s, eps, x0, sig] - w^2) p[t] d,
       p[T] == 1, q[T] == sgn I k}, {rOfX[xa], p[0], q[0]}, {t, 0, T},
      Method -> rk, PrecisionGoal -> 12, AccuracyGoal -> 30]];
  (* along the real axis from xa to xm *)
  y2 = NDSolveValue[{p'[t] == q[t], q'[t] == (Vfull[t, l, s, eps, x0, sig] - w^2) p[t],
      p[xa] == y1[[2]], q[xa] == y1[[3]]}, {p[S["xm"]], q[S["xm"]]}, {t, Min[xa, S["xm"]], Max[xa, S["xm"]]},
     Method -> rk, PrecisionGoal -> 12, AccuracyGoal -> 30];
  y2];
qnmWronskian[S_, w_?NumericQ] := Module[{L = qnmSide[S, w, "L"], R = qnmSide[S, w, "R"]},
  (L[[1]] R[[2]] - R[[1]] L[[2]])/(L[[1]] R[[1]])];
qnmFind[S_, w0_] := w /. FindRoot[qnmWronskian[S, w], {w, w0, w0 (1 + 10^-4)},
    AccuracyGoal -> 10, PrecisionGoal -> 10, MaxIterations -> 60];  (* two starting values = secant method *)

(* =================== 3. Greybody factor ===================
   psi -> e^{-i w x} at the horizon; at x = XR decompose into local WKB waves,
   Gamma = w / |B_-|^2 with B_- e^{-iS} = k^{1/2}(psi - psi'/(i k))/2 *)
greybody[w_?NumericQ, l_, s_, eps_: 0, x0_: 10, sig_: 2, XL_: -60., XR_: 600.] := Module[{p, q, x, y, V, k},
  y = NDSolveValue[{p'[x] == q[x], q'[x] == (V0[rOfX[x], l, s] + bump[x, eps, x0, sig] - w^2) p[x],
      p[XL] == Exp[-I w XL], q[XL] == -I w Exp[-I w XL]}, {p[XR], q[XR]}, {x, XL, XR},
     Method -> rk, PrecisionGoal -> 10, AccuracyGoal -> 12, MaxSteps -> 10^6];
  V = V0[rOfX[XR], l, s] + bump[XR, eps, x0, sig]; k = Sqrt[w^2 - V];
  w/(k Abs[y[[1]] - y[[2]]/(I k)]^2/4)];

(* greybody kernel K_w(x) = 2 Gamma Re[u_h u_+ / W] (checked against finite differences) *)
greybodyKernel[w_?NumericQ, l_, s_, XL_: -60., XR_: 800., xmax_: 130.] := Module[{p, q, x, uh, up, W, G},
  uh = NDSolveValue[{p'[x] == q[x], q'[x] == (V0[rOfX[x], l, s] - w^2) p[x],
      p[XL] == Exp[-I w XL], q[XL] == -I w Exp[-I w XL]}, {p, q}, {x, XL, xmax}, Method -> rk,
     PrecisionGoal -> 10, AccuracyGoal -> 12, MaxSteps -> 10^6];
  up = With[{k = Sqrt[w^2 - V0[rOfX[XR], l, s]]},
    NDSolveValue[{p'[x] == q[x], q'[x] == (V0[rOfX[x], l, s] - w^2) p[x], p[XR] == 1, q[XR] == I k},
     {p, q}, {x, -40., XR}, Method -> rk, PrecisionGoal -> 10, AccuracyGoal -> 12, MaxSteps -> 10^6]];
  W = uh[[1]][0.] up[[2]][0.] - uh[[2]][0.] up[[1]][0.];
  G = greybody[w, l, s];
  Function[xx, 2 G Re[uh[[1]][xx] up[[1]][xx]/W]]];

(* =================== 4. Homotopy (Volterra) series about Poschl-Teller ===================
   alpha_n' = -dV/(2 i w) [alpha_{n-1}|u|^2 + beta_{n-1} u*^2],
   beta_n'  =  dV/(2 i w) [alpha_{n-1} u^2 + beta_{n-1}|u|^2],  psi_n = alpha_n u + beta_n u*        *)
ptParams[l_, s_] := Module[{x, xm, Vm, Vpp, VV},
  VV[x_?NumericQ] := V0[rOfX[x], l, s];
  xm = x /. FindMaximum[VV[x], {x, 1.5}, WorkingPrecision -> 20][[2]];
  Vm = VV[xm]; Vpp = (VV[xm + 10^-3] - 2 Vm + VV[xm - 10^-3])/10^-6;
  {xm, Vm, Sqrt[-Vpp/(2 Vm)]}];
hpmSeries[w_?NumericQ, l_, s_, n_: 10, XL_: -60., XR_: 600.] := Module[
  {xm, Vm, kap, VPT, u, du, a, b, x, eqs, ics, vars, sol, psi, dpsi, k, Bn, dV},
  {xm, Vm, kap} = ptParams[l, s];
  VPT[x_] := Vm/Cosh[kap (x - xm)]^2;
  dV[x_] := V0[rOfX[x], l, s] - VPT[x];
  vars = Join[{u, du}, Table[a[j], {j, 0, n}], Table[b[j], {j, 0, n}]];
  eqs = Join[{u'[x] == du[x], du'[x] == (VPT[x] - w^2) u[x], a[0]'[x] == 0, b[0]'[x] == 0},
    Table[a[j]'[x] == -dV[x]/(2 I w) (a[j - 1][x] Abs[u[x]]^2 + b[j - 1][x] Conjugate[u[x]]^2), {j, 1, n}],
    Table[b[j]'[x] == dV[x]/(2 I w) (a[j - 1][x] u[x]^2 + b[j - 1][x] Abs[u[x]]^2), {j, 1, n}]];
  ics = Join[{u[XL] == Exp[-I w XL], du[XL] == -I w Exp[-I w XL], a[0][XL] == 1, b[0][XL] == 0},
    Table[a[j][XL] == 0, {j, 1, n}], Table[b[j][XL] == 0, {j, 1, n}]];
  sol = NDSolveValue[Join[eqs, ics], Through[vars[XR]], {x, XL, XR}, Method -> rk,
    PrecisionGoal -> 10, AccuracyGoal -> 13, MaxSteps -> 10^6];
  {u, du} = sol[[1 ;; 2]];
  psi = sol[[3 ;; n + 3]] u + sol[[n + 4 ;;]] Conjugate[u];
  dpsi = sol[[3 ;; n + 3]] du + sol[[n + 4 ;;]] Conjugate[du];
  k = Sqrt[w^2 - V0[rOfX[XR], l, s]];
  Bn = Sqrt[k] (psi - dpsi/(I k))/2/Sqrt[w];
  Table[1/Abs[Total[Bn[[1 ;; j + 1]]]]^2, {j, 0, n}]];   (* T^(N), N = 0..n *)

(* =================== 5. Examples (compare with the expected numbers) =================== *)
Print["Leaver l=2 scalar: ", leaverQNM[2, 0, 0.48 - 0.097 I]];          (* 0.4836438722 - 0.0967587760 I *)
Print["Leaver l=2 axial : ", leaverQNM[2, 2, 0.37 - 0.089 I]];          (* 0.3736716844 - 0.0889623157 I *)
S0 = qnmSetup[2, 0, 0., 10., 2.];
Print["Shooting, no bump: ", qnmFind[S0, 0.48 - 0.097 I]];             (* 0.48364387 - 0.09675878 I *)
S1 = qnmSetup[2, 0, 1.*^-5, 5., 1.];
Print["dw/eps, x0=5, sig=1: ", (qnmFind[S1, 0.4836438722 - 0.0967587760 I] - (0.4836438722 - 0.0967587760 I))/1.*^-5];
                                                                        (* 0.5980 + 0.1754 I *)
Print["Gamma(0.4), l=2: ", greybody[0.4, 2, 0]];                         (* 0.0528363 *)
Print["Gamma(0.5), l=2: ", greybody[0.5, 2, 0]];                         (* 0.609508 *)
Print["T^(N), l=2, w=0.4: ", hpmSeries[0.4, 2, 0, 10]];
   (* relative errors vs 0.0528363: 8.1e-2, ..., 2.6e-4 (N=6), ..., 3.2e-9 (N=10) *)
(* Kernel check: delta Gamma for eps=1e-4 bump at x0=8, sig=2, w=0.48:
   NIntegrate[greybodyKernel[0.48,2,0][x] bump[x,1,8,2], {x,-40,40}]  ->  1.01910 *)
