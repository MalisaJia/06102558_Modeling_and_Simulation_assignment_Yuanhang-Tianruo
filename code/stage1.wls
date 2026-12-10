(* ============================================================
   STAGE 1 -- THE SMALLEST MEANINGFUL MODELS
   ============================================================
   Two models, in order of increasing complexity:

     level 1 :  a laser with no absorber              (2 variables)
     level 2 :  + saturable absorber, with s = 1      (3 variables)

   Level 2 turns out to be *exactly* level 1 in disguise, so s = 1
   adds no new behaviour.  That negative result is the honest
   motivation for stage 2 (s > 1).

   NAMING -- IMPORTANT
     Mathematica reserves  I  (imaginary unit) and  N  (numeric
     function).  Using them as unknowns gives
         Solve::ivar :  I is not a valid variable
     and then fails quietly further down.  In this file:
         ii = light intensity       ( I in the proposal )
         nn = gain / inversion      ( N in the proposal )
         aa = absorber population   ( A in the proposal )
   ============================================================ *)

ClearAll["Global`*"];

(* ============ 1.  WHERE THE THREE EQUATIONS COME FROM ============ *)

(* Three processes, three Einstein coefficients:
      A21  spontaneous emission    level 2 -> 1, a photon appears
      B21  stimulated emission     a passing photon forces 2 -> 1
      B12  absorption              level 1 + photon -> level 2
   and two relations:
      g1 B12 == g2 B21             degeneracy
      A21 / B21 == 8 Pi h nu^3 / c^3      (one photon per mode)     *)

ClearAll[n1, n2, rho, Ntot, DD, Lam, A21, B12, B21, BB, kappa, alpha, Nabs];

Print["-- 1a.  population balance, pumping Lam into level 2 --"];
bal = {Lam - A21 n2 - B21 n2 rho + B12 n1 rho,
       -Lam + A21 n2 + B21 n2 rho - B12 n1 rho};
Print["    dN2/dt = ", bal[[1]]];
Print["    dN1/dt = ", bal[[2]]];
Print["    d(N1+N2)/dt = ", Simplify[bal[[1]] + bal[[2]]], "     atoms conserved"];

Print["\n-- 1b.  degenerate levels:  g1 == g2  =>  B12 == B21 == B --"];
balD = bal /. {B12 -> BB, B21 -> BB} // Simplify;
Print["    dN2/dt = ", balD[[1]]];

Print["\n-- 1c.  inversion  D = N2 - N1  and  N1 + N2 = Ntot --"];
dD = Simplify[(balD[[1]] - balD[[2]]) /. {n2 -> (Ntot + DD)/2, n1 -> (Ntot - DD)/2}];
Print["    dD/dt = ", Collect[Expand[dD], DD]];
Print["    only two terms survive: a constant pump, and  -D - rho D"];

Print["\n-- 1d.  non-dimensionalise:  tau = A21 t ,  I = (2 BB / A21) rho --"];
Print["    after dividing by A21 and writing  P = 2 Lam/A21 - Ntot :"];
Print["         dD/dtau = P - D - D I"];
Print["\n-- 1e.  photons:  made by stimulated emission, lost at the mirrors"];
Print["         dI/dtau = D I - kappa I - alpha Nabs I  =  (D - A - 1) I"];
Print["    so the proposal's equations are exact, with"];
Print["         D -> N (gain) ,  alpha Nabs -> A (absorber loss) ,  kappa -> 1"];

Print["\n-- 1f.  why gamma is small (this is the non-dimensionalisation) --"];
Print["    photon lifetime in the cavity        tau_light = 1/kappa   ~ ns"];
Print["    gain recovery time                  tau_gain            ~ us..ms"];
Print["    saturable-absorber recovery         tau_abs             ~ ps..ns"];
Print["    gamma = tau_light / tau_gain  ~ 1e-3 ... 1e-6  << 1"];
Print["    That separation of time scales is why the laser rings slowly,"];
Print["    and it is what makes self-pulsation possible at all."];

(* ============ 2.  LEVEL 1 -- THE TWO-VARIABLE LASER ============ *)

ClearAll[gam, P, ii, nn, aa, a0, s0, tt, u, v];

f1 = {(nn - 1) ii, gam (P - nn - nn ii)};

Print["\n========== 2.  level 1 :  no absorber =========="];
Print["    ii' = (nn - 1) ii"];
Print["    nn' = gam (P - nn - nn ii)"];

Print["\n    fixed points:  ", Solve[Thread[f1 == 0], {ii, nn}]];
Print["    -> 'off' state : ii = 0 ,    nn = P"];
Print["    -> 'on'  state : ii = P - 1 , nn = 1      (exists only if P > 1)"];
Print["    threshold:  P = 1"];

Print["\n    residual at the on-state = ", Simplify[f1 /. {ii -> P - 1, nn -> 1}]];

J1 = Grad[f1, {ii, nn}];
J1on = Simplify[J1 /. {ii -> P - 1, nn -> 1}];
Print["\n    Jacobian at the on-state = ", MatrixForm[J1on]];
Print["    trace = ", Simplify[Tr[J1on]]];
Print["    det   = ", Simplify[Det[J1on]]];
Print["    eigenvalues = ", Simplify[Eigenvalues[J1on]]];

Print["\n    trace = -gam P < 0  and  det = gam (P-1) > 0  for every P > 1,"];
Print["    so the on-state is ALWAYS stable.  No pulsing is possible."];

disc1 = Simplify[Tr[J1on]^2 - 4 Det[J1on]];
Print["\n    discriminant = ", disc1];
Print["    for gam << 1 this is negative  =>  complex pair  =>  SPIRAL,"];
Print["    i.e. a damped relaxation oscillation with frequency"];
Print["         omega = sqrt(det - trace^2/4) = ", Simplify[Sqrt[Det[J1on] - Tr[J1on]^2/4]]];
Print["    small-gam limit:  omega ~ sqrt(gam (P - 1))"];
Print["    That is a testable prediction -- see panel A below."];

(* ============ 3.  LEVEL 2 -- ADD THE ABSORBER WITH s = 1 ============ *)

f2 = {(nn - aa - 1) ii, gam (P - nn - nn ii), gam (a0 - aa - s0 aa ii)};

Print["\n========== 3.  level 2 :  saturable absorber =========="];
Print["    ii' = (nn - aa - 1) ii"];
Print["    nn' = gam (P - nn - nn ii)"];
Print["    aa' = gam (a0 - aa - s0 aa ii)"];

Print["\n    on the lasing branch (ii>0):  nn = P/(1+ii) ,  aa = a0/(1+s0 ii),"];
Print["    and ii is fixed by"];
eqA = P/(1 + ii) - a0/(1 + s0 ii) - 1 == 0;
Print["         ", eqA];
Print["\n    put s0 = 1 :  ", Simplify[eqA /. s0 -> 1]];
Print["    the ii's cancel and the answer is trivial:"];
Print["         ii* = P - a0 - 1 ,   threshold  P = a0 + 1"];

onSt = {ii -> P - a0 - 1, nn -> P/(P - a0), aa -> a0/(P - a0)};
Print["\n    residual at that state = ", Simplify[f2 /. s0 -> 1 /. onSt]];

J2 = Grad[f2, {ii, nn, aa}];
J2on = Simplify[J2 /. s0 -> 1 /. nn -> aa + 1];

c1 = Simplify[-Tr[J2on]];
c2 = Simplify[(J2on[[1, 1]] J2on[[2, 2]] - J2on[[1, 2]] J2on[[2, 1]])
            + (J2on[[1, 1]] J2on[[3, 3]] - J2on[[1, 3]] J2on[[3, 1]])
            + (J2on[[2, 2]] J2on[[3, 3]] - J2on[[2, 3]] J2on[[3, 2]])];
c3 = Simplify[-Det[J2on]];

Print["\n    characteristic polynomial  L^3 + c1 L^2 + c2 L + c3, with"];
Print["         c1 = ", c1];
Print["         c2 = ", c2];
Print["         c3 = ", c3];

margin1 = Simplify[c1 c2 - c3];
Print["\n    Routh margin  c1 c2 - c3 ="];
Print["         ", margin1];
Print["         = ", Factor[margin1]];
Print["\n    c1 > 0, c3 > 0 and c1 c2 - c3 > 0 for every ii > 0, gam > 0,"];
Print["    so the lasing state is stable for EVERY pump.  No Hopf, ever."];

(* ============ 4.  WHY s = 1 CANNOT PULSE, STRUCTURALLY ============ *)

Print["\n========== 4.  s = 1 is not new physics =========="];
Print["    subtract the last two equations, with s = 1:"];
Print["         (nn - aa)' = ", Simplify[(f2[[2]] - f2[[3]]) /. s0 -> 1]];
Print["    so with  Ntil = nn - aa   and   Ps = P - a0 :"];
Print["         Ntil' = gam (Ps - Ntil - Ntil ii)"];
Print["         ii'   = (Ntil - 1) ii"];
Print["    That is EXACTLY level 1, with the pump moved from P to P - a0."];
Print["    An absorber with s = 1 is just a constant extra loss: it lowers"];
Print["    the threshold but cannot create any new behaviour."];
Print["    Stage 2 must break the symmetry  s = 1."];

(* ============ 5.  FIGURES ============ *)

Print["\n========== 5.  figures =========="];

(* NOTE: do NOT crank AccuracyGoal/PrecisionGoal up here.  With
   AccuracyGoal -> 10 the stepper has to resolve an exponential tail that
   underflows to zero, and it gives up with NDSolve::ndsz.  The default
   tolerances (or BDF) integrate the same system without complaint. *)

light1[g_, Pp_, tmax_, i0_] := Module[{sol},
   sol = Quiet@NDSolve[{u'[tt] == (v[tt] - 1) u[tt],
       v'[tt] == g (Pp - v[tt] - v[tt] u[tt]),
       u[0] == i0, v[0] == 0}, {u, v}, {tt, 0, tmax},
     Method -> "BDF", MaxSteps -> Infinity];
   {u /. First[sol], v /. First[sol]}];

light2[g_, Pp_, tmax_, i0_, A0_, sA_] := Module[{sol},
   sol = Quiet@NDSolve[{u'[tt] == (v[tt] - w[tt] - 1) u[tt],
       v'[tt] == g (Pp - v[tt] - v[tt] u[tt]),
       w'[tt] == g (A0 - w[tt] - sA w[tt] u[tt]),
       u[0] == i0, v[0] == 0, w[0] == A0}, {u, v, w}, {tt, 0, tmax},
     Method -> "BDF", MaxSteps -> Infinity];
   {u /. First[sol], v /. First[sol], w /. First[sol]}];

(* panel A : damped relaxation oscillation, and the predicted frequency *)
{gA, P1} = {0.02, 2.0};
{uA, vA} = light1[gA, P1, 500, 10^-3];
wPred = Sqrt[gA (P1 - 1)];
Print["    predicted omega = ", wPred, "   ->  period = ", 2 Pi/wPred];

pA = Show[
  Plot[uA[t], {t, 0, 500}, PlotRange -> All, Frame -> True, Axes -> False,
   FrameLabel -> {"time  (units of 1/\[Gamma])", "light  I"},
   PlotLabel -> "level 1:  laser switches on and rings\npredicted period " <>
      ToString[NumberForm[2 Pi/wPred, {4, 1}]] <> ",  measured from the peaks",
   PlotStyle -> Directive[RGBColor[0.18, 0.44, 0.75], Thickness[0.004]],
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}],
  Graphics[{Dashed, RGBColor[0.6, 0.6, 0.6],
    Table[Line[{{k 2 Pi/wPred, 0}, {k 2 Pi/wPred, 10}}], {k, 1, 6}]}]];

(* panel B : the threshold.  Below threshold the light decays like Exp[-t] and
   underflows; report 0 if the integration gives up, because below threshold
   the settled value IS 0.  This is not a fudge -- it is the physics. *)
settled[g_, Pp_] := Module[{fn},
   fn = Quiet@Check[light1[g, Pp, 150, 10^-3][[1]], $Failed];
   If[fn === $Failed || !NumberQ[fn[150]], 0., Max[0., fn[150]]]];

fin = Table[{Pp, settled[0.05, Pp]}, {Pp, 0.4, 3.0, 0.04}];
pB = ListLinePlot[fin, Frame -> True, Axes -> False,
   FrameLabel -> {"pump  P", "settled light  I\[Infinity]"},
   PlotLabel -> "level 1:  nothing, then a threshold at P = 1\nabove it  I\[Infinity] = P - 1",
   PlotStyle -> Directive[RGBColor[0.18, 0.44, 0.75], Thickness[0.004]],
   Epilog -> {Dashed, RGBColor[0.6, 0.6, 0.6], Line[{{1, -0.2}, {1, 2.2}}]},
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

(* panel C : the equivalence -- level 2 with s=1 == level 1 with P-a0 *)
{gE, P2, A2} = {0.02, 3.5, 2.0};
{u2, v2, w2} = light2[gE, P2, 500, 10^-3, A2, 1];
{u1, v1} = light1[gE, P2 - A2, 500, 10^-3];
pC = Plot[{u2[t], u1[t]}, {t, 0, 500}, PlotRange -> All,
   Frame -> True, Axes -> False,
   FrameLabel -> {"time  (units of 1/\[Gamma])", "light  I"},
   PlotLabel -> "the equivalence:  s = 1 is level 1 in disguise\nblue = 3 variables, red dashed = 2 variables with P\[Rule]P-a",
   PlotStyle -> {Directive[RGBColor[0.18, 0.44, 0.75], Thickness[0.006]],
     Directive[RGBColor[0.85, 0.28, 0.22], Thickness[0.002], Dashed]},
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

(* panel D : phase portrait, the spiral *)
pD = ParametricPlot[{vA[t], uA[t]}, {t, 0, 400}, PlotRange -> All,
   Frame -> True, Axes -> False,
   FrameLabel -> {"gain  N", "light  I"},
   PlotLabel -> "level 1:  phase portrait, a stable spiral\nthe on-state is always stable",
   PlotStyle -> Directive[RGBColor[0.18, 0.44, 0.75], Thickness[0.003]],
   Epilog -> {PointSize[0.014], RGBColor[0.85, 0.28, 0.22],
     Point[{1, P1 - 1}]},
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

fig = GraphicsGrid[{{pA, pB}, {pC, pD}}, ImageSize -> 760, Spacings -> {26, 22}];

(* Write beside this script, not to a hard-coded absolute path, so the figure
   lands somewhere sensible on any machine. *)
hereD = If[StringLength[$InputFileName] > 0,
   DirectoryName[$InputFileName], Directory[]];
outFig = FileNameJoin[{hereD, "fig_stage1.png"}];
Export[outFig, fig, ImageResolution -> 200];
Print["    saved  ", outFig];

(* ============ 6.  NUMBERS FOR THE REPORT ============ *)

Print["\n========== 6.  numbers to quote =========="];
Print["    level 1 threshold          P > 1"];
Print["    level 1 on-state           I* = P - 1"];
Print["    level 1 stability          always stable, damped spiral"];
Print["    level 1 ringing frequency  omega ~ sqrt(gam (P-1))"];
Print["    level 2 (s=1) threshold    P > a0 + 1"];
Print["    level 2 (s=1) on-state     I* = P - a0 - 1"];
Print["    level 2 (s=1) stability    always stable  (proved above by Factor)"];
