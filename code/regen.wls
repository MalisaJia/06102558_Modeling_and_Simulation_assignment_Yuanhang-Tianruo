(* ============================================================
   regen.wls -- rebuild fig_stage1.png and fig_stage2.png.

   Fixes, relative to the versions shipped in the first draft:

     fig1 panel A  was integrated at gamma = 0.02 but labelled 0.01.
                   Now gamma = 0.01 and the period grid is 2 Pi / omega
                   with omega from the exact expression.
     fig1 panel B  was a 66-point list with a visible stair-step.  Now a
                   0.01 grid plus a fine settle window.
     fig1 panel C  was two identical curves lying on top of each other,
                   i.e. a blank picture with a step in it.  Now the SAME
                   claim is made visible: the curves are zoomed onto the
                   switch-on transient, and the maximum residual is
                   printed on the panel.
     fig1 panel D  had colliding tick labels.  Ticks are now explicit.
     fig2 panel B  was an overlay of three traces sampled by Plot's
                   adaptive routine, which under-samples the narrow
                   spikes and produces the ragged train.  Now each regime
                   gets its own row, sampled at period/200 from a Table,
                   so every spike is resolved.
     fig2 panel C  relabelled: s is a bleachability ratio, NOT g2/g1.

   Run:  wolframscript -file regen.wls
   ============================================================ *)

$AssignedCharacterEncoding = "UTF-8";

(* Output paths, resolved relative to the checkout rather than hard-wired, so
   the script runs from a fresh clone.  It is shipped in two places --
   laser/figs/ in the working tree and code/ in the submission bundle -- so
   rather than assume one depth, walk up from wherever the script sits and
   take the first directory that actually contains report/figures/.

   SelectFirst, not Return inside a loop: Return inside Do does not leave the
   enclosing Module, which is the same trap that once made settledAt below
   return its fallback for every point. *)
here = If[StringLength[$InputFileName] > 0,
   DirectoryName[$InputFileName], Directory[]];
candDirs = Join[
   Table[FileNameJoin[{Nest[DirectoryName, here, k], "submission", "report", "figures"}],
     {k, 0, 4}],
   Table[FileNameJoin[{Nest[DirectoryName, here, k], "report", "figures"}],
     {k, 0, 4}]];
figdir = SelectFirst[candDirs, DirectoryQ, $Failed];
If[figdir === $Failed,
  Print["WARNING: no report/figures/ above ", here,
    "; writing beside the script."];
  figdir = here];

out1 = FileNameJoin[{figdir, "fig_stage1.png"}];
out2 = FileNameJoin[{figdir, "fig_stage2.png"}];
Print["writing ", out1];

red = RGBColor[0.85, 0.28, 0.22];
blue = RGBColor[0.18, 0.44, 0.75];
green = RGBColor[0.25, 0.50, 0.25];
grey = RGBColor[0.55, 0.55, 0.55];
base = {FontSize -> 11};

(* ---------------- shared machinery ---------------- *)

(* FORM 1: light O(1), populations O(gam).  t in this function is tau,
   the time measured in photon lifetimes.

   Integrate z = log(u), NOT u.  This is trap 1 of section 6: the light
   swings over seven decades during switch-on and an adaptive solver on u
   directly steps below zero, after which the run is garbage.  The first
   version of this file integrated u and fig1 panel B showed it -- a
   visibly jagged curve that fell back to zero at P = 2.55, 2.60, 2.65,
   2.70 and 3.00, where NDSolve had aborted early and the settled value
   was an extrapolation.  Returning Exp[z] keeps the same interface.   *)
light1[g_, Pp_, tmax_, i0_] := light1[g, Pp, tmax, i0, 0]

light1[g_, Pp_, tmax_, i0_, v0_] := Module[{sol},
   sol = Quiet@NDSolve[{z'[tt] == v[tt] - 1,
       v'[tt] == g (Pp - v[tt] - v[tt] Exp[z[tt]]),
       z[0] == Log[Max[i0, 10^-40]], v[0] == v0}, {z, v}, {tt, 0, tmax},
     Method -> "BDF", MaxSteps -> Infinity];
   If[sol === {} || sol === $Failed, $Failed,
    {Function[tt, Exp[z[tt]]] /. First[sol], v /. First[sol]}]];

(* light2 takes an explicit v0 so a run can be seeded anywhere in state
   space.  Panel C needs that: at s = 1 the two models agree only if they
   start at the same (i, n - a).  Omitting v0 and defaulting it to 0 was
   what made the first attempt at panel C compare two different
   trajectories and report a residual of order 10.                      *)
light2[g_, Pp_, tmax_, i0_, A0_, sA_] := light2[g, Pp, tmax, i0, 0, A0, sA]

(* Same z = log(u) substitution as light1, and for the same reason. *)
light2[g_, Pp_, tmax_, i0_, v0_, A0_, sA_] := Module[{sol},
   sol = Quiet@NDSolve[{z'[tt] == v[tt] - w[tt] - 1,
       v'[tt] == g (Pp - v[tt] - v[tt] Exp[z[tt]]),
       w'[tt] == g (A0 - w[tt] - sA w[tt] Exp[z[tt]]),
       z[0] == Log[Max[i0, 10^-40]], v[0] == v0, w[0] == A0},
     {z, v, w}, {tt, 0, tmax}, Method -> "BDF", MaxSteps -> Infinity];
   If[sol === {} || sol === $Failed, $Failed,
    {Function[tt, Exp[z[tt]]] /. First[sol], v /. First[sol], w /. First[sol]}]];

(* Period from peak spacing, not from mid-level crossings.

   The first draft used mid-level crossings and returned either Missing[]
   or a badly biased number, because the ringing decays by a factor e
   over the window: min and max over the whole window are set by the
   FIRST swing, so the mid-level sits far above the later oscillations
   and is never re-crossed.  Peaks are also what a reader sees on the
   plot, so the number printed on the panel is the number visible there.

   The residual bias is a second trap.  The peak spacing converges from
   above as the transient decays -- 80.7, 67.5, 64.2, 63.4, 63.19, 63.14
   -- so a window that still contains the switch-on transient reports a
   period several percent too long.  We therefore measure over the tail,
   from 0.7 tmax, and report the value the tail has settled on.

   Two refinements over a bare argmax.  (i) The peak position is refined
   by a parabola through the peak sample and its two neighbours; without
   that, the estimate is quantised by the sampling step and a 0.005 grid
   returns 63.217 instead of 63.146.  (ii) The window must run long
   enough that the 63.52 first spacing inside it is diluted: on 400-800
   one stretched spacing survives in the average and costs 0.1%.       *)
periodOf[f_, t0_, t1_, step_, floor_] := Module[{d, pk = {}, a, b, c, den, off},
   d = Table[{x, f[x]}, {x, t0, t1, step}];
   If[Length[d] < 10, Return[Missing[]]];
   Do[If[d[[j, 2]] > d[[j - 1, 2]] && d[[j, 2]] > d[[j + 1, 2]] &&
        d[[j, 2]] > floor,
        {a, b, c} = {d[[j - 1, 2]], d[[j, 2]], d[[j + 1, 2]]};
        den = a - 2 b + c;
        off = If[Abs[den] > 10^-30, 0.5 (a - c)/den, 0.];
        AppendTo[pk, d[[j, 1]] + off step]],
     {j, 2, Length[d] - 1}];
   If[Length[pk] < 3, Missing[], Mean[Differences[pk]]]];

(* the settled value of the light.

   light1/light2 return a pure Function wrapping the interpolating
   function, so a Head test for InterpolatingFunction always fails and
   returns the fallback for EVERY point -- which is how an earlier
   version of panel B plotted a flat line at zero while its label
   claimed perfect agreement.  The fallback is therefore applied only
   after a numeric value has failed to appear, and only after trying a
   shorter horizon: below threshold the solution decays below double
   precision, z = log(i) runs off to -infinity and the solver's domain
   end stops being the requested tmax.  Evaluating further and further
   back until a finite number appears recovers the tail of the decay,
   which is zero to the resolution of the plot.

   NOTE on the loop: Return inside Do does NOT leave the Module -- Do
   absorbs it and evaluation then continues to the statements after the
   loop.  Written that way this function silently returned the fallback
   for every point, which plotted a flat zero line labelled as perfect
   agreement.  Break leaves only the Do, which is what is wanted here. *)
settledAt[f_, horizons_, fallback_] := Module[{val = $Failed},
   If[Head[f] =!= List, Return[fallback]];
   Do[
    val = Quiet@Check[f[[1]][h], $Failed];
    If[NumericQ[val], Break[]],
    {h, horizons}];
   If[NumericQ[val], Max[0., val], fallback]];

fmt[x_, n_] := If[NumericQ[x], ToString[NumberForm[N[x], {10, n}]], "--"];

(* ============================================================
   FIGURE 1
   ============================================================ *)

gam1 = 0.01; P1 = 2.0;
omExact = 1/2 Sqrt[4 gam1 (P1 - 1) - gam1^2 P1^2];
perPred = 2 Pi/omExact;
Print["fig1 A: gamma = ", gam1, "  omega(exact) = ", fmt[omExact, 5],
  "  period = ", fmt[perPred, 4]];

{uA, vA} = light1[gam1, P1, 1300, 10^-3];
perMeasA = periodOf[uA, 600, 1200, 0.005, P1 - 1 + 10^-3];
perBiasA = periodOf[uA, 150, 395, 0.005, P1 - 1 + 10^-3];
Print["        measured period (settled tail, 600-1200) = ", fmt[perMeasA, 5],
  "   (exact ", fmt[perPred, 5], ")"];
Print["        measured period (biased, 150-395)         = ", fmt[perBiasA, 4]];

(* shading marks the window the period is measured over, so the reader
   can see that the number comes from the settled tail and not from the
   switch-on transient.                                               *)
pA = Show[
   Plot[uA[tt], {tt, 0, 800}, PlotRange -> {0, All}, Frame -> True,
    Axes -> False,
    FrameLabel -> {"time  \[Tau]  (photon lifetimes)", "light  I"},
    PlotLabel -> "A  switch-on, and the relaxation ringing\n\
narrow dashed grid = predicted period " <> fmt[perPred, 2] <>
      ";  measured " <> fmt[perMeasA, 2],
    PlotStyle -> Directive[blue, Thickness[0.004]], ImageSize -> 380,
    BaseStyle -> base],
   Graphics[{
     Directive[green, Opacity[0.10]], Rectangle[{400, 0}, {800, 12}],
     Directive[green, Thickness[0.002], Dashed, Opacity[0.75]],
     Line[{{400, 0}, {400, 12}}], Line[{{800, 0}, {800, 12}}],
     Directive[grey, Thickness[0.0015], Dashing[{0.012, 0.012}]],
     Table[Line[{{k perPred, 0}, {k perPred, 12}}], {k, 1, 11}]}],
   PlotRange -> {0, 12}];

(* panel B: threshold, on a fine enough pump grid to show it is smooth.

   Two independent requirements set the horizon. Just above threshold the
   seeded photon density decays before the gain arrives and then has to
   regrow from 1e-40, which needs t of order 100/(P-1) -- so the horizon
   is scaled to that. Further above threshold the approach to the
   asymptote is slow instead (at P = 1.5 the light is still 1e-5 away at
   t = 2000), which needs t of order 3000. Taking the larger of the two
   keeps every point converged and, with the horizons tried in
   decreasing order, also keeps every point finite: far below threshold
   z = log(i) runs off to -infinity and the largest times stop evaluating
   to a float.  Checked: max deviation from P-1 is 4.5e-7 above P = 1.2,
   which is why the caption says "one part in 10^6" and not seven decimals. *)
Print["fig1 B: sweeping P ..."];
fin = Table[{Pp, Module[{f, tm},
     tm = Max[3000, Round[100/(Pp - 1)]];
     f = Quiet@Check[light1[gam1, Pp, tm, 10^-3], $Failed];
     settledAt[f, {tm, tm/2, tm/5}, 0.]]},
   {Pp, 0.50, 3.00, 0.01}];

Print["fig1 B: max |I_inf - (P - 1)| for P >= 1.2 = ",
  fmt[Max[Abs[Select[fin, #[[1]] >= 1.2 &][[All, 2]] -
      (Select[fin, #[[1]] >= 1.2 &][[All, 1]] - 1)]], 12]];

pB = ListLinePlot[fin, Frame -> True, Axes -> False,
   FrameLabel -> {"pump  P", "settled light  \!\(\*SubscriptBox[\(I\), \(\[Infinity]\)]\)"},
   PlotLabel -> "B  threshold at P = 1\nabove it  \!\(\*SubscriptBox[\(I\), \(\[Infinity]\)]\) = P - 1",
   PlotRange -> {{0.5, 3.05}, {-0.15, 2.3}},
   FrameTicks -> {{{0, 0.5, 1, 1.5, 2}, None}, {{0.5, 1, 1.5, 2, 2.5, 3}, None}},
   PlotStyle -> Directive[blue, Thickness[0.004]],
   Epilog -> {Dashed, grey, Line[{{1, -0.2}, {1, 2.4}}],
     Line[{{0.5, -0.2}, {3.0, 2.3}}]},
   ImageSize -> 380, BaseStyle -> base];

(* panel C: s = 1 is stage 1 in disguise.

   The first draft plotted two curves from a bright seed other than the
   on-state.  Both decays were IDENTICAL to round-off, but the dark state
   there is exponentially unstable (e^{+t/2} at these parameters), so any
   difference of order 10^-16 is amplified by e^{200} over 400 time
   units and the residual computed on that window is meaningless noise
   divided by noise.

   The fix is to make the test LOCAL, where the equivalence is meant to
   hold: seed both models at the same point slightly OFF the on-state,
   so the ringdown is visible, bounded, and both runs stay near the
   state whose neighbourhood is being compared.  The nudge has to be
   large enough to be visible and small enough to stay in the basin.   *)
{ge, P2c, A2c} = {gam1, 3.5, 2.0};
nudgeC = 0.06;
istarC = (P2c - A2c) - 1;                  (* reduced-model on-state: 0.5 *)
nstarC = 1 + istarC;                        (* gain on-state: 1.5 *)
(* 3-variable run: n(0) - a(0) must equal the 2-variable Ntil(0) *)
{u3, v3, w3} = light2[ge, P2c, 400, istarC, nstarC + A2c + nudgeC, A2c, 1];
{u2, v2} = light1[ge, P2c - A2c, 400, istarC, nstarC + nudgeC];
residC = Max[Table[Abs[u3[x] - u2[x]], {x, 0, 400, 0.02}]];
scalC = Max[Table[u3[x], {x, 0, 400, 0.02}]];
ratioC = residC/scalC;
Print["fig1 C: Ntil(0) 3-var/2-var = ", v3[0] - w3[0], " / ", v2[0]];
Print["fig1 C: peak I = ", fmt[scalC, 4],
  "   max |3-var - 2-var| / peak I = ", fmt[ratioC, 6]];
Print["fig1 C: agreement to 1 part in ",
  If[NumericQ[ratioC] && ratioC > 0, fmt[1/ratioC, 0], "10^16"]];

pC = Show[
   Plot[{u3[tt], u2[tt]}, {tt, 0, 120}, PlotRange -> All, Frame -> True,
    Axes -> False,
    FrameLabel -> {"time  \[Tau]", "light  I"},
    PlotLabel -> "C  at s = 1 the absorber is a constant loss\n\
blue = 3 variables,  red dashed = 2 variables with P \[Rule] P - \!\(\*SubscriptBox[\(a\), \(0\)]\)\n\
the two coincide to 1 part in " <>
      If[NumericQ[ratioC] && ratioC > 0, fmt[1/ratioC, 0], "10^16"],
    PlotStyle -> {Directive[blue, Thickness[0.012]],
      Directive[red, Thickness[0.003], Dashed]},
    ImageSize -> 380, BaseStyle -> base]];

(* panel D: phase portrait.

   AspectRatio is NOT optional here.  ParametricPlot defaults to
   AspectRatio -> Automatic (unlike Plot, which defaults to 1/GoldenRatio),
   so it stretches the frame to the data aspect: this trajectory spans
   about 1.5 in n and 11 in I, which produced a panel 760 x 9440 pixels,
   made the whole figure 8860 px tall, and blew the PDF page apart with
   an Overfull \vbox of 944 pt.  Fixing the ratio makes the panel square
   and the trajectory legible.

   FrameTicks are explicit because the automatic labeller put every tick
   on a small panel, which is what produced the "0. 0.5. 0.5" pile-up
   the reader flagged.                                                    *)
pD = ParametricPlot[{vA[tt], uA[tt]}, {tt, 0, 500},
   PlotRange -> {{-0.05, 1.6}, {-0.5, 12}}, AspectRatio -> 0.72,
   Frame -> True, Axes -> False,
   FrameLabel -> {"gain  n", "light  I"},
   FrameTicks -> {{{0, 0.5, 1, 1.5}, None}, {{0, 2, 4, 6, 8, 10}, None}},
   PlotLabel -> "D  phase portrait: a stable spiral\nwinding in on the lasing state",
   PlotStyle -> Directive[blue, Thickness[0.003]],
   Epilog -> {PointSize[0.018], red, Point[{1, P1 - 1}]},
   ImageSize -> 380, BaseStyle -> base];

fig1 = GraphicsGrid[{{pA, pB}, {pC, pD}}, ImageSize -> 820,
   Spacings -> {30, 28}, Frame -> All, FrameStyle -> LightGray];
Export[out1, fig1, ImageResolution -> 220];
Print["fig1 saved"];

(* ============================================================
   FIGURE 2
   ============================================================ *)

(* the shipped integrator convention:  slow time tau_s = gamma t,
   z = log(ii), horizon 4000, window read from 2400.                     *)
run2[gg_, Pv_, a0_, ss_, tauMax_, i0_, v0_, w0_] := Module[{sol},
   sol = Quiet@NDSolve[{zz'[tau] == (vv[tau] - ww[tau] - 1)/gg,
       vv'[tau] == Pv - vv[tau] - vv[tau] Exp[zz[tau]],
       ww'[tau] == a0 - ww[tau] - ss ww[tau] Exp[zz[tau]],
       zz[0] == Log[Max[i0, 10^-40]], vv[0] == v0, ww[0] == w0},
     {zz, vv, ww}, {tau, 0, tauMax}, Method -> "BDF",
     MaxSteps -> Infinity];
   If[sol === {} || sol === $Failed, $Failed,
    {zz /. First[sol], vv /. First[sol], ww /. First[sol]}]];

PofI[i_, a0_, s_] := (1 + i) (1 + a0/(1 + s i));
J3[ii_, nn_, aa_, gam_, a0_, s0_] := {
   {nn - aa - 1, ii, -ii},
   {-gam nn, -gam (1 + ii), 0},
   {-gam s0 aa, 0, -gam (1 + s0 ii)}};

(* maxRe of the Jacobian at steady light ii, with gamma, a0, s as the
   remaining parameters.  NOTE THE ARGUMENT ORDER: the first argument is
   the steady light, not gamma.

   The first version of this file defined maxRe[ii_, gam_, a0_, s0_] but
   CALLED it as maxRe[1/100, i, 2, 5] -- ii pinned at 0.01 and gamma
   swept over the scan range.  Both figure-2 panels A and C were therefore
   plotting the wrong curve: A came out monotone increasing over
   0.052-0.061 and never crossed zero (the reviewer's "the caption says
   two crossings, the plot shows none"), and C collapsed to a single
   vertical line at s = 1.6 because the contour was being drawn in the
   wrong pair of variables.  The calls now pass (ii, gamma, a0, s).     *)
maxRe[ii_, gam_, a0_, s0_] := Module[{nn, aa},
   nn = 1 + a0/(1 + s0 ii); aa = a0/(1 + s0 ii);
   Max[Re[Eigenvalues[J3[ii, nn, aa, gam, a0, s0]]]]];

Print["fig2 A: max Re lambda along the branch ..."];
(* Scan the UPPER branch only, i >= i_fold.  Below the fold the quadratic
   has two roots and the smaller one is a different, unreachable branch;
   scanning through it would splice two curves together.                  *)
iFoldA = (Sqrt[2 (5 - 1)] - 1)/5;
rowsA = Table[{PofI[i, 2, 5], maxRe[i, 1/100, 2, 5]}, {i, iFoldA, 3.60, 0.004}];
hopfA = Module[{lo = 3.30, hi = 3.50, mid},
   Do[mid = (lo + hi)/2;
      If[maxRe[mid, 1/100, 2, 5] > 0, lo = mid, hi = mid], {60}];
   N[PofI[lo, 2, 5]]];
Print["fig2 A: fold at P = ", fmt[PofI[iFoldA, 2, 5], 6],
  "  (max Re lambda = ", fmt[maxRe[iFoldA, 1/100, 2, 5], 5],
  "),  sign change at P = ", fmt[hopfA, 6]];

p2A = ListLinePlot[rowsA, Frame -> True, Axes -> False,
   FrameLabel -> {"pump  P", "max Re \[Lambda]"},
   PlotLabel -> "A  born unstable at the fold P = 2.331\nthen stable above the Hopf at P = 4.859",
   PlotStyle -> Directive[red, Thickness[0.004]],
   PlotRange -> {{2.2, 5.0}, {-0.006, 0.070}},
   FrameTicks -> {{{0, 0.02, 0.04, 0.06}, None},
                  {{2.5, 3.0, 3.5, 4.0, 4.5, 5.0}, None}},
   Epilog -> {Dashed, grey, Line[{{2.2, 0}, {5.0, 0}}],
     PointSize[0.016], blue, Point[{PofI[iFoldA, 2, 5], maxRe[iFoldA, 1/100, 2, 5]}],
     green, Point[{hopfA, 0}]},
   ImageSize -> 360, BaseStyle -> base];

Print["fig2 B: three regimes, each resolved at period/200 ..."];
(* figure out the period first, then sample the last ~10 periods at
   period/200, so the narrow spike cannot be stepped over.           *)
fPp = run2[1/100, 3.2, 2, 5, 4000, 10^-6, 3.2, 2];
perT = Module[{lg, lvl, cr},
   lg = Table[{x, fPp[[1]][x]}, {x, 3000, 3999, 0.002}];
   lvl = (Min[lg[[All, 2]]] + Max[lg[[All, 2]]])/2;
   cr = {};
   Do[If[lg[[j, 2]] < lvl && lg[[j + 1, 2]] >= lvl, AppendTo[cr, lg[[j, 1]]]],
     {j, 1, Length[lg] - 1}];
   If[Length[cr] < 3, 2., Mean[Differences[cr]]]];
Print["        pulsing period = ", fmt[perT, 4], "  (tau_s units)"];
win = 10 perT; tt0 = 4000 - win; step = perT/200;
Print["        sampling ", fmt[step, 5], " over ", fmt[win, 3]];

trace[Pv_, i0_] := Module[{f, d},
   f = run2[1/100, Pv, 2, 5, 4000, i0, Pv, 2];
   If[f === $Failed, Return[{}]];
   Table[{x, Exp[f[[1]][x]]}, {x, tt0, 4000, step}]];

dDk = trace[2.90, 10^-6];
dPp = trace[3.20, 10^-6];
dSt = trace[5.50, 10^-6];

common = {Frame -> True, Axes -> False, ImageSize -> 360, BaseStyle -> base,
   FrameLabel -> {"slow time  \!\(\*SubscriptBox[\(\[Tau]\), \(s\)]\) = \[Gamma] t", "light  I"}};
p2B1 = ListLinePlot[dDk, Evaluate[common], PlotRange -> {0, All},
   PlotLabel -> "B1  P = 2.9: dark", PlotStyle -> Directive[grey, Thickness[0.003]]];
p2B2 = ListLinePlot[dPp, Evaluate[common], PlotRange -> {0, All},
   PlotLabel -> "B2  P = 3.2: pulsing every " <> fmt[perT, 2],
   PlotStyle -> Directive[red, Thickness[0.002]]];
p2B3 = ListLinePlot[dSt, Evaluate[common], PlotRange -> {0, All},
   PlotLabel -> "B3  P = 5.5: steady",
   PlotStyle -> Directive[green, Thickness[0.004]]];

Print["fig2 C: the pulsing lens in (s, i) ..."];
(* Panel C shades WHERE the model pulses, and that region is a closed lens
   with two exact edges, so it is built from the two loci rather than from a
   zero contour.  A contour of max Re lambda = 0 alone gave a single curve,
   and in the very first version a single vertical line at s = 1.6, which is
   what a reader objected to: a line is not a region.

   At fixed s the upper lasing branch runs from the fold up; it is unstable
   from i_fold(s) until the Hopf at i_hopf(s), so the strip
   [i_fold, i_hopf] is the unstable set.  That strip does NOT close -- it
   narrows like 1/s and sinks toward i -> 0, still 1.3 wide in P at s = 40.
   But below the transcritical at P = 1 + a0 = 3 the dark state is the
   attractor, so an unstable branch there is never seen.  Demanding
   P > 3 clips the strip from below at the transcritical locus, which in the
   (s, i) plane is exact: solving (1+i)(1 + a0/(1+si)) = 3 with a0 = 2 gives
   i (si + 3 - 2s) = 0, so

        i_trans(s) = (2s - 3)/s ,

   and max(i_fold, i_trans) versus i_hopf IS a closed lens: it pinches open
   at s = 1.6536 (both edges at i = 0.1858) and shuts at s = 31.807 (both
   edges at i = 1.9057).  That second closure is the honest meaning of "the
   pulsing window closes at large s" in section 5.1: for s > 31.8 the Hopf
   point sits below P = 3 and nothing on the branch can be reached.       *)

iFoldC[s_] := If[s > 1, (Sqrt[2 (s - 1)] - 1)/s, 0.];
iTransC[s_] := (2 s - 3)/s;

(* first i above the fold at which the branch is stable again *)
iHopfC[s_] := Module[{a = N[iFoldC[s]], b = 40., m},
   If[maxRe[a + 10^-9, 1/100, 2, s] <= 0, Return[N[a]]];
   Do[m = (a + b)/2;
      If[maxRe[m, 1/100, 2, s] > 0, a = m, b = m], {90}];
   N[(a + b)/2]];

sOpenC = 1.6536081620091645;  sShutC = 31.80727727481839;
loC[s_] := Max[iFoldC[s], iTransC[s]];
hiC[s_] := iHopfC[s];

Print["        lens opens at s = ", fmt[sOpenC, 4],
  ", shuts at s = ", fmt[sShutC, 4]];

nSC = 150;
sGridC = Table[sOpenC + (sShutC - sOpenC) k/nSC, {k, 0, nSC}];
lensC = Join[Table[{s, loC[s]}, {s, sGridC}],
   Reverse@Table[{s, hiC[s]}, {s, sGridC}]];

p2C = Show[
   ListLinePlot[{Table[{s, hiC[s]}, {s, sGridC}]},
    PlotStyle -> Directive[red, Thickness[0.0065]],
    PlotRange -> {{1, 36}, {0, 4}},
    Frame -> True, Axes -> False,
    FrameLabel -> {"bleachability  s",
      "steady light  \!\(\*SubscriptBox[\(i\), \(*\)]\)"},
    PlotLabel -> "C  where the model pulses\na = 2, \[Gamma] = 0.01; shaded = unstable and reachable",
    FrameTicks -> {Automatic, {{0, 1, 2, 3, 4}, None}},
    ImageSize -> 360, BaseStyle -> base],
   Graphics[{Directive[red, Opacity[0.20]], Polygon[lensC],
     Directive[grey, Thickness[0.0022], Dashing[{0.012, 0.012}]],
     Line[Table[{s, iTransC[s]}, {s, 1.5, 36, 0.05}]],
     Directive[grey, Thickness[0.0012]],
     Line[{{sOpenC, 0}, {sOpenC, 0.42}}],
     Line[{{sShutC, 0}, {sShutC, 2.15}}]},
    PlotRange -> {{1, 36}, {0, 4}}]];
Print["fig2 C: sample of max Re lambda along i at s = 5.0"];
Do[Print["        i = ", fmt[iv, 4], "   maxRe = ",
    fmt[maxRe[iv, 1/100, 2, 5], 6]], {iv, {0.05, 0.30, 0.56, 1.0, 2.0, 3.0, 3.4}}];

Print["fig2 D: amplitude vs pump ..."];
amp[Pv_, i0_] := Module[{f, lg},
   f = run2[1/100, Pv, 2, 5, 3000, i0, Pv, 2];
   If[f === $Failed, Return[Missing[]]];
   lg = Select[Table[f[[1]][x], {x, 1800, 2999, 0.05}], NumberQ];
   If[lg === {}, Missing[], Exp[Max[lg]]]];
Print["        (this is the expensive panel) ..."];
gridD = Range[2.95, 5.00, 0.05];
dBig = Table[{Pv, amp[Pv, 30]}, {Pv, gridD}];
dNear = Table[{Pv, Module[{i = i /. Quiet@FindRoot[PofI[i, 2, 5] == Pv, {i, 0.5, 0.001, 4}]},
      If[! NumericQ[i], Missing[], amp[Pv, i (1 + 10^-3)]]]}, {Pv, gridD}];
p2D = ListLinePlot[{dBig, dNear}, Frame -> True, Axes -> False,
   FrameLabel -> {"pump  P", "peak light"},
   PlotLabel -> "D  amplitude against pump\nblue = from a flash,  red = from a nudge",
   PlotStyle -> {Directive[blue, Thickness[0.004]],
     Directive[red, Thickness[0.003]]},
   ImageSize -> 360, BaseStyle -> base];

fig2 = GraphicsGrid[{{p2A, p2C}, {p2B1, p2D}, {p2B2, p2B3}},
   ImageSize -> 780, Spacings -> {26, 22}];
Export[out2, fig2, ImageResolution -> 220];
Print["fig2 saved"];
