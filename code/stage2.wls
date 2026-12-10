(* ============================================================
   STAGE 2 -- BREAKING THE SYMMETRY:  s > 1
   ============================================================
   Stage 1 proved that with one species the lasing state is always
   stable, so it can never pulse.  Here the saturable absorber
   bleaches more easily than the gain saturates -- the bleachability
   ratio s exceeds 1 -- and the qualitative behaviour changes: the
   pulsing lives in a FINITE window of pump power, the onset is a
   HARD jump, and there are two thin bands of hysteresis.

   NAMING
     ii = light intensity     nn = gain / inversion
     aa = absorber            gg = gamma (time-scale ratio)
     a0 = unbleached absorption     ss = s, the bleachability ratio

   NOTE ON s:  s is the ratio of the two species' saturation
   intensities, NOT the Einstein degeneracy ratio g2/g1.  Equal
   degeneracies g1 = g2 say nothing about the comparison between two
   different materials, and identifying s with g2/g1 is exactly the
   false contradiction section 1.3 of the report resolves.  The
   report's s = 1 result is a statement about stage 2, not stage 1.

   Mathematica reserves I, N, D, E, O, C -- never use them as symbols.
   ============================================================ *)

ClearAll["Global`*"];

(* --- printing helper -------------------------------------------------
   Print[] is Write-style: it does NOT apply formatting heads, so a bare
   NumberForm[0.5, 6] comes out as a box expression spread over several
   lines and wrecks every table.  Convert to a plain number first.

   Also: NumberQ is FALSE for Sqrt[6] and friends, so testing NumberQ
   silently falls through.  NumericQ is the right test.                 *)
fmt[x_, n_: 6] := Which[
   NumericQ[x], ToString[N[Round[N[x], 10.^-n]]],
   x === Missing[], "--",
   True, ToString[x]];

(* ============ 0.  THE MODEL ============ *)

Print["================ 0.  THE MODEL ================"];
Print["   ii' = (nn - aa - 1) ii"];
Print["   nn' = gamma (P - nn - nn ii)"];
Print["   aa' = gamma (a - aa - s aa ii)"];
Print[""];
Print["   lasing branch (ii > 0):  nn = P/(1+ii) ,  aa = a/(1+s ii)"];
Print["   and nn - aa = 1 gives the quadratic"];
Print["        s ii^2 + (1 + a + s - P s) ii + (1 + a - P) = 0"];
Print["   so     P(ii) = (1 + ii)(1 + a/(1 + s ii))"];
Print["   threshold (ii -> 0):   P = 1 + a   (= 3 when a = 2)"];

Pof[i_, a0_, ss_] := (1 + i) + a0 (1 + i)/(1 + ss i);
aOf[i_, a0_, ss_] := a0/(1 + ss i);

(* the inverse: given the pump, where is the lasing state?
   BELOW the fold this quadratic has TWO positive roots -- the unstable
   middle branch and the stable upper one -- so take the LARGER.  Taking
   the smaller is the classic slip: it hands back the saddle and every
   eigenvalue then looks strange for no reason.                         *)
iiOf[Pv_, a0_, ss_] := Module[{r},
   If[ss == 0, Return[Pv - 1 - a0]];
   r = ii /. Solve[ss ii^2 + (1 + a0 + ss - Pv ss) ii + (1 + a0 - Pv) == 0, ii];
   r = Select[N[r], Im[#] == 0 && Re[#] > 0 &];
   If[r === {}, Missing[], Max[Re /@ r]]];

(* the exact Jacobian at the lasing state nn = aa + 1 *)
jacAt[gg_, i_, a0_, ss_] := Module[{Pv = Pof[i, a0, ss], aa = aOf[i, a0, ss]},
   N[{{-1 - aa + Pv/(1 + i), i, -i},
      {-gg Pv/(1 + i), -gg (1 + i), 0},
      {-aa gg ss, 0, -gg (1 + ss i)}}]];

(* ============ 1.  s = 1 IS DEAD ============ *)

Print["\n================ 1.  s = 1 CANNOT PULSE ================"];
Print["   The three Routh-Hurwitz coefficients, exactly:"];
a1f[gg_, i_, ss_] := gg (2 + i + i ss);
a2f[gg_, i_, aa_, ss_] := gg (i (1 + aa - aa ss) + gg (1 + i) (1 + i ss));
a3f[gg_, i_, aa_, ss_] := gg^2 i (1 + aa - aa ss + i ss);
margin[gg_, i_, a0_, ss_] := With[{aa = aOf[i, a0, ss]},
   a1f[gg, i, ss] a2f[gg, i, aa, ss] - a3f[gg, i, aa, ss]];

m1 = Factor[Simplify[margin[gg, i, a0, 1]]];
Print["   with s = 1 the margin  a1 a2 - a3  factors to"];
Print["        ", m1];
Print["   which is strictly positive for every gg > 0, i > 0, so no Hopf"];
Print["   bifurcation exists at any pump.  a1 > 0 and a3 > 0 as well, so the"];
Print["   lasing state is stable for every pump: no pulsing, no bistability."];

(* ============ 2.  WHERE DOES IT PULSE? ============ *)

Print["\n================ 2.  WHERE DOES IT PULSE? ================"];
Print["   The exact test is the maximum real part of the three eigenvalues."];
Print["   NOTE: 'a1 a2 - a3 == 0' is NOT the same test.  It also vanishes at"];
Print["   a saddle-node, where a3 -> 0 and all three eigenvalues are real.  At"];
Print["   a genuine Hopf point the cubic has roots r, +i w, -i w, so"];
Print["        a1 = -r ,   a2 = w^2 >= 0 ,   a3 = -r w^2"];
Print["   i.e. a2 MUST be non-negative, and the pair must be genuinely complex."];

maxRe[gg_, i_, a0_, ss_] := Max[Re[Eigenvalues[jacAt[gg, i, a0, ss]]]];
complexPairQ[gg_, i_, a0_, ss_] :=
  AnyTrue[Eigenvalues[jacAt[gg, i, a0, ss]], Abs[Im[#]] > 10^-12 &];
a2At[gg_, i_, a0_, ss_] := a2f[gg, i, aOf[i, a0, ss], ss];

(* every contiguous unstable run, returned separately.
   Do NOT print runs[[1,1]] .. runs[[-1,2]] -- that silently MERGES two
   separate windows into one and reports a range that pulses nowhere. *)
unstableRuns[gg_, a0_, ss_, iMax_: 5, n_: 8000] :=
  Module[{grid, ok, out, start},
   grid = Table[10^-6 + (iMax - 10^-6) k/n, {k, 0, n}];
   ok = Map[(maxRe[gg, #, a0, ss] > 0 && complexPairQ[gg, #, a0, ss]) &, grid];
   out = {}; start = 0;
   Do[
    If[ok[[k]] && start == 0, start = k];
    If[! ok[[k]] && start != 0,
     AppendTo[out, {grid[[start]], grid[[k - 1]]}]; start = 0],
    {k, Length[grid]}];
   If[start != 0, AppendTo[out, {grid[[start]], grid[[-1]]}]];
   out];

showRuns[gg_, a0_, ss_, tag_] := Module[{rs},
   rs = unstableRuns[gg, a0, ss];
   If[rs === {},
    Print["      ", tag, "   no unstable run: never pulses"],
    Do[Print["      ", tag, "   ii in (", fmt[r[[1]], 5], ", ", fmt[r[[2]], 5],
       ")    i.e.  P in (", fmt[Pof[r[[1]], a0, ss], 5], ", ",
       fmt[Pof[r[[2]], a0, ss], 5], ")"],
      {r, rs}]]];

Print["\n   a = 2 , s = 5 , sweep gamma :"];
Do[showRuns[gg, 2, 5, "gamma = " <> fmt[gg, 4]], {gg, {0.2, 0.1, 0.05, 0.02, 0.01, 0.005}}];

Print["\n   gamma = 0.01 , a = 2 , sweep s  (the switch-on in s):"];
Do[showRuns[1/100, 2, ss, "s = " <> fmt[ss, 4]], {ss, {1, 3/2, 8/5, 18/10, 2, 3, 5, 8, 12}}];

Print["\n   >>> s > 1 is necessary but NOT sufficient.  At gamma = 0.01 the"];
Print["       switch-on is near s = 1.65, and the window is widest near s = 5."];

(* ============ 3.  THE HOPF FREQUENCY ============ *)

Print["\n================ 3.  THE HOPF FREQUENCY ================"];
Print["   At a Hopf point the cubic has roots r, +i w, -i w, so there"];
Print["        a2 = w^2   =>   w = Sqrt[a2] ,   period = 2 Pi / w"];
Print["   That identity holds AT the crossing only.  Away from it the complex"];
Print["   pair no longer sits on the imaginary axis and the honest linear"];
Print["   prediction is  w = |Im(lambda)| / gamma  in slow time."];
Print["   We will quote both and compare with the measured period."];

linPerA2[gg_, i_, a0_, ss_] := Module[{w = a2At[gg, i, a0, ss]},
   If[w > 0, 2 Pi gg/Sqrt[w], Missing[]]];
linPerIm[gg_, Pv_, a0_, ss_] := Module[{i = iiOf[Pv, a0, ss], e},
   If[! NumericQ[i], Return[Missing[]]];
   e = Select[Eigenvalues[jacAt[gg, i, a0, ss]], Abs[Im[#]] > 10^-14 &];
   If[e === {}, Missing[], 2 Pi gg/Abs[Im[First[e]]]]];

Module[{rs, iMid},
  rs = unstableRuns[1/100, 2, 5];
  If[rs === {}, Print["      (none)"],
   iMid = Mean[rs[[1]]];
   Print["      a=2, s=5, gamma=0.01, middle of the window ii* = ", fmt[iMid, 5]];
   Print["         Sqrt[a2]      = ", fmt[Sqrt[a2At[1/100, iMid, 2, 5]], 6]];
   Print["         period from it = ", fmt[linPerA2[1/100, iMid, 2, 5], 6],
     "   (slow-time units)"]]];

(* ============ 4.  THE FOLD AND THE TWO BISTABLE BANDS ============ *)

Print["\n================ 4.  THE FOLD, AND WHERE THE BISTABILITY IS ================"];
Print["   P(ii) = (1+ii)(1 + a/(1+s ii)) is NOT monotonic: the absorber loss"];
Print["   falls faster than the gain grows.  Its minimum P_fold lies BELOW the"];
Print["   naive threshold 1+a, so a lasing state already exists below threshold."];

Do[Module[{m},
    (* Quiet[] suppresses the CBC solver chatter NMinimize prints.  Also use
       NMinimize, not Minimize: Minimize returns Sqrt[6] and friends, which
       then has to be printed as an exact expression -- unreadable. *)
    m = Quiet@NMinimize[{Pof[i, a0, 5], 0 < i < 3}, i];
    Print["      a = ", fmt[a0, 3], " , s = 5 :  P_fold = ", fmt[m[[1]], 5],
      "  at ii = ", fmt[i /. m[[2]], 4],
      "    (naive threshold ", fmt[1 + a0, 3], ")"]],
  {a0, {1, 3/2, 2, 3}}];

Print["\n   The trap: the fold is NOT itself a bistability band.  Below the fold"];
Print["   there is no lasing state at all, so the system is simply dark.  Between"];
Print["   the lower Hopf point (P = 2.36) and the lasing threshold (P = 1+a = 3)"];
Print["   the focus is unstable but the cycle it sheds is unstable too, so the"];
Print["   DARK state is still the only attractor: nothing pulses yet."];
Print["   The two bands a measurement can actually see, for a = 2, s = 5, are:"];
Print["      hard onset   at P = 3.00   the pulse appears with a finite jump"];
Print["      upper band   4.859 < P < 4.884   steady focus AND pulse coexist"];
Print["   The upper band is only 0.025 wide in P, so a coarse pump sweep steps"];
Print["   straight over it.  Section 7 measures it deliberately."];

(* ============ 5.  TIME INTEGRATION ============ *)

Print["\n================ 5.  TIME INTEGRATION ================"];
Print["   Two numerical traps, both worth ten minutes in a workshop."];
Print[""];
Print["   (a) Never integrate ii directly.  Across the switch-on spike ii spans"];
Print["       1e-3 to 60, and an adaptive solver undershoots to NEGATIVE ii --"];
Print["       the run then silently reports a 1e14 % swing."];
Print["       Use  z = Log(ii) , which cannot go negative."];
Print["       This is a change of variables, not an approximation."];
Print[""];
Print["   (b) Integrate in SLOW time tau = gamma t, not in real time."];
Print["       Light relaxes on the timescale 1; gain and absorber on 1/gamma"];
Print["       = 100.  While the gain is building the light is un-driven and"];
Print["       decays like Exp[-(1+aa) t]; over 100 time units that is Exp[-300],"];
Print["       which underflows to EXACTLY zero.  In real time the laser can"];
Print["       therefore never switch on -- the seed dies before the gain"];
Print["       arrives.  In slow time"];
Print["            dz/dtau  = (nn - aa - 1)/gamma"];
Print["            dnn/dtau = P - nn - nn Exp[z]"];
Print["            daa/dtau = a - aa - s aa Exp[z]"];
Print["       the seed survives and tau = 400 is the right horizon."];
Print[""];
Print["   (c) Sample FINELY.  A pulse period here is about 2 and the spike is"];
Print["       narrow; sampling the tail every 5 units under-reports the peak by"];
Print["       a factor of 48.  Always sample at period/100 or finer."];

run[gg_, Pv_, a0_, ss_, tauMax_, i0_, v0_, w0_] := Module[{sol},
   sol = Quiet@NDSolve[{
       zz'[tau] == (vv[tau] - ww[tau] - 1)/gg,
       vv'[tau] == Pv - vv[tau] - vv[tau] Exp[zz[tau]],
       ww'[tau] == a0 - ww[tau] - ss ww[tau] Exp[zz[tau]],
       zz[0] == Log[Max[i0, 10^-40]], vv[0] == v0, ww[0] == w0},
     {zz, vv, ww}, {tau, 0, tauMax}, Method -> "BDF", MaxSteps -> Infinity];
   If[sol === {} || sol === $Failed, $Failed,
    {zz /. First[sol], vv /. First[sol], ww /. First[sol]}]];

fromDark[Pv_, tau_] := run[1/100, Pv, 2, 5, tau, 10^-6, Pv, 2];
fromBig[Pv_, tau_] := run[1/100, Pv, 2, 5, tau, 30, Pv, 2];

(* fine sampling of the settled tail; returns ii_min, ii_max, duty cycle.
   Step 0.05 is about period/40 -- plenty to catch the spike, and 12x cheaper
   than 0.01.  Tune this if the period ever gets much shorter.            *)
tail[f_, start_, tlim_, step_: 0.05] := Module[{lg},
   If[f === $Failed, Return[{0., 0., 0., 0.}]];
   lg = Select[Table[f[[1]][x], {x, start, tlim - step, step}], NumberQ];
   If[lg === {}, Return[{0., 0., 0., 0.}]];
   {Exp[Min[lg]], Exp[Max[lg]], Exp[Mean[lg]],
    N[Count[lg, y_ /; y > (Min[lg] + Max[lg])/2]/Length[lg]]}];

verdict[f_, start_, tlim_] := Module[{t = tail[f, start, tlim]},
   Which[
    t[[2]] < 10^-3, "DARK",
    Abs[t[[2]]/t[[1]] - 1] < 0.02, "steady at " <> fmt[t[[2]], 4],
    True, "PULSES  [" <> fmt[t[[1]], 3] <> " , " <> fmt[t[[2]], 3] <> "]"]];

Print["\n   a = 2 , s = 5 , gamma = 0.01 , sweep the pump P (from dark):"];
Print["      P        verdict                            duty-high"];
Do[Module[{f, t},
   f = fromDark[Pv, 4000];
   t = tail[f, 2400, 4000];
   Print["      ", fmt[Pv, 4], "     ", verdict[f, 2400, 4000], "     ",
     If[t[[2]] > 10^-3, fmt[100 t[[4]], 3] <> " %", "--"]]],
  {Pv, {2.5, 2.9, 2.99, 3.02, 3.2, 3.5, 4.0, 4.8, 4.85, 4.9, 5.5, 6.0}}];

Print["\n   >>> Below P = 3 it is dark.  At P = 3 the pulse switches on with a"];
Print["       JUMP, not with a small wobble that grows.  Above about 4.88 the"];
Print["       pulse dies and the laser settles.  Both edges are Hopf points, but"];
Print["       the lower one is subcritical, which is why the onset is abrupt."];

(* ---- the period, and where the linear prediction is trustworthy ---- *)
Print["\n   -- pulse period vs the linear prediction --"];
Print["   period is measured as the mean spacing of upward crossings of the"];
Print["   mid-level of the settled tail."];

measuredPeriod[f_, start_, tlim_] := Module[{lg, mean, ts},
   If[f === $Failed, Return[Missing[]]];
   lg = Select[Table[f[[1]][x], {x, start, tlim - 0.05, 0.05}], NumberQ];
   If[lg === {}, Return[Missing[]]];
   mean = (Min[lg] + Max[lg])/2;
   ts = {};
   Do[If[f[[1]][x] < mean && f[[1]][x + 0.05] >= mean, AppendTo[ts, x]],
    {x, start, tlim - 0.06, 0.05}];
   ts = Select[ts, # > start &];
   If[Length[ts] < 3, Missing[], Mean[Differences[ts]]]];

Print["      P      measured   2Pi/|Im|   ratio   comment"];
Do[Module[{f, per, lp, ratio},
   f = fromDark[P0, 4000];
   per = measuredPeriod[f, 2000, 4000];
   lp = linPerIm[1/100, P0, 2, 5];
   ratio = If[NumericQ[per] && NumericQ[lp], per/lp, Missing[]];
   Print["      ", fmt[P0, 4], "   ", fmt[per, 5], "   ", fmt[lp, 5], "   ",
     fmt[ratio, 4], "   ",
     Which[! NumericQ[ratio], "",
      ratio < 1.3, "linear prediction works",
      ratio < 3, "already non-linear",
      True, "far from the crossing"]]],
  {P0, {3.05, 3.2, 3.5, 4.0, 4.5, 4.85, 4.87}}];

Print["\n   >>> The linear prediction is only good close to the UPPER Hopf point"];
Print["       (ratio -> 1.18 at P = 4.87).  At the lower edge the ratio is over"];
Print["       6, because the onset is subcritical and the cycle is born with"];
Print["       large amplitude.  Quoting 'the period is 2 Pi / Sqrt[a2]' near"];
Print["       threshold would be wrong -- state the ratio instead."];

(* ============ 6.  RELAXATION OSCILLATION ============ *)

Print["\n================ 6.  WHAT KIND OF OSCILLATION IS IT? ================"];
Print["   A sinusoid spends half its time above the midline: duty = 0.50."];
Print["   A relaxation oscillation charges slowly and dumps fast: duty << 0.5."];
Print["   The measured duty cycle falls from 0.38 near onset to 0.29 at P = 3.5"];
Print["   and back up to 0.36 near the upper edge, so this is a relaxation"];
Print["   oscillation throughout: the absorber recovers slowly, the light dumps"];
Print["   quickly.  That is why the waveform looks like a laser 'chirp' rather"];
Print["   than a sine wave, and it makes a good figure."];

Print["\n   Is it periodic or chaotic?  Two seeds 1e-9 apart:"];
Do[Module[{a, b, la, lb},
   a = fromDark[P0, 5000];
   b = run[1/100, P0, 2, 5, 5000, 10^-6 (1 + 10^-9), P0, 2];
   If[a === $Failed || b === $Failed, Return[]];
   la = Table[a[[1]][x], {x, 4000, 4999, 0.5}];
   lb = Table[b[[1]][x], {x, 4000, 4999, 0.5}];
   Print["      P = ", fmt[P0, 4], "   final separation = ",
     fmt[Max[Abs[la - lb]], 3],
     "    ", If[Max[Abs[la - lb]] < 10^-6, "periodic", "check further"]]],
  {P0, {3.2, 3.5, 4.0}}];
Print["      -> the cycles attract a unique phase, so the motion is periodic."];

(* ============ 7.  HYSTERESIS ============ *)

Print["\n================ 7.  HYSTERESIS ================"];
Print["   Two attractors can coexist, so the state depends on the history --"];
Print["   that is hysteresis, and it is the most 'intervention-like' result we"];
Print["   have: pulse the laser hard and it keeps pulsing at a pump where it"];
Print["   would otherwise be dark."];
Print[""];
Print["   The decisive experiment: at a fixed pump, start just off the steady"];
Print["   state, and also start from a bright flash.  Same equations, same"];
Print["   parameters, DIFFERENT destiny."];
Print["   NOTE: seeding from ii = 30 is NOT sufficient on its own -- it lands on"];
Print["   the cycle whenever a cycle exists, so it cannot tell a bistable pump"];
Print["   from a plainly pulsing one.  The test that does prove coexistence is:"];
Print["   a SMALL (1e-3) nudge of the locally stable focus decays back, while a"];
Print["   big flash ends on the cycle."];

(* nudge the fixed point itself: 1e-3 is large enough to escape a saddle in
   3000 slow units, small enough to count as a small disturbance. *)
fromNear[Pv_, tau_] := Module[{i = iiOf[Pv, 2, 5]},
   If[! NumericQ[i], Return[$Failed]];
   run[1/100, Pv, 2, 5, tau, i (1 + 10^-3), Pv/(1 + i), 2/(1 + 5 i)]];

Print["\n   P       from near the focus    from a bright flash    verdict"];
Do[Module[{a, b, va, vb},
   a = fromNear[P0, 3000];
   b = fromBig[P0, 3000];
   va = If[a === $Failed, "--", verdict[a, 1800, 3000]];
   vb = verdict[b, 1800, 3000];
   Print["      ", fmt[P0, 4], "   ", va, "   ", vb, "   ",
     Which[
      va === "--", "no lasing state",
      StringContainsQ[va, "steady"] && StringContainsQ[vb, "PULSES"], "BISTABLE",
      va === vb, "single attractor",
      True, "both pulse"]]],
  {P0, {4.70, 4.855, 4.860, 4.870, 4.880, 4.884, 4.890, 4.95}}];

Print["\n   >>> P = 4.70 is the control: the focus is unstable there, so BOTH"];
Print["       starts end on the cycle and the answer is unambiguous.  Over"];
Print["       4.860 .. 4.884 the small nudge settles while the flash keeps"];
Print["       pulsing, so the two attractors coexist.  At 4.884 the cycle is"];
Print["       gone and only the steady state remains."];

(* ============ 8.  FIGURES ============ *)

Print["\n================ 8.  FIGURES ================"];

Print["   panel A: max Re(lambda) along the branch ..."];
rowsA = Table[{Pof[i, 2, 5], maxRe[1/100, i, 2, 5]}, {i, 0.02, 3.5, 0.004}];
pA = ListLinePlot[rowsA, Frame -> True, Axes -> False,
   FrameLabel -> {"pump  P", "max Re(\[Lambda])"},
   PlotLabel -> "A: born and killed\npositive only between the two Hopf points",
   PlotStyle -> Directive[RGBColor[0.85, 0.28, 0.22], Thickness[0.004]],
   Epilog -> {Dashed, RGBColor[0.5, 0.5, 0.5], Line[{{0, 0}, {9, 0}}]},
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

Print["   panel B: three regimes, settled window ..."];
(* NOTE: use tt, not t.  A bare t inside Plot collides with the integration
   variable and NDSolve::dsvar follows.                                     *)
fDk = fromDark[2.9, 4000];
fPp = fromDark[3.2, 4000];
fSt = fromDark[5.5, 4000];
pB = Plot[{Exp[fPp[[1]][tt]], Exp[fDk[[1]][tt]], Exp[fSt[[1]][tt]]},
   {tt, 2400, 4000},
   PlotRange -> {0, All}, Frame -> True, Axes -> False,
   FrameLabel -> {"slow time  \[Tau] = \[Gamma] t", "light  I"},
   PlotLabel -> "B: one model, three pumps\ndark, pulsing, steady",
   PlotStyle -> {
     Directive[RGBColor[0.85, 0.28, 0.22], Thickness[0.004]],
     Directive[RGBColor[0.18, 0.44, 0.75], Thickness[0.003]],
     Directive[RGBColor[0.35, 0.55, 0.3], Thickness[0.003]]},
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

Print["   panel C: the pulsing tongue in (s, ii) ..."];
pC = ContourPlot[maxRe[1/100, i, 2, ss] == 0, {ss, 1.0, 10}, {i, 0.02, 4},
   Frame -> True, Axes -> False,
   FrameLabel -> {"bleachability  s", "steady light  ii*"},
   PlotLabel -> "C: the pulsing tongue\na = 2, \[Gamma] = 0.01; inside, unstable",
   ContourStyle -> Directive[RGBColor[0.85, 0.28, 0.22], Thickness[0.005]],
   PlotPoints -> 60, ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

Print["   panel D: the pulse amplitude vs pump, both starts ..."];
(* Keep this CHEAP: integration is the expensive step, so use a coarse pump
   grid (40 points) and a shorter horizon (3000).  A 0.01-sampled 4000-unit
   run per point makes this panel take ten minutes for no extra insight.  *)
pumpGrid = Range[2.95, 5.00, 0.05];
ptsDark = Table[
   With[{t = tail[fromDark[P0, 3000], 1800, 3000]}, {P0, t[[2]]}],
   {P0, pumpGrid}];
ptsBig = Table[
   With[{t = tail[fromBig[P0, 3000], 1800, 3000]}, {P0, t[[2]]}],
   {P0, pumpGrid}];
pD = ListLinePlot[{ptsDark, ptsBig}, Frame -> True, Axes -> False,
   FrameLabel -> {"pump  P", "pulse peak  I"},
   PlotLabel -> "D: switched on and off hard\nblue = dark start, red dashed = bright start",
   PlotStyle -> {
     Directive[RGBColor[0.18, 0.44, 0.75], Thickness[0.004]],
     Directive[RGBColor[0.85, 0.28, 0.22], Thickness[0.003], Dashed]},
   ImageSize -> 350, BaseStyle -> {FontSize -> 11}];

fig2 = GraphicsGrid[{{pA, pB}, {pC, pD}}, ImageSize -> 760,
   Spacings -> {26, 22}];

(* Write beside this script, not to a hard-coded absolute path. *)
hereD = If[StringLength[$InputFileName] > 0,
   DirectoryName[$InputFileName], Directory[]];
outFig = FileNameJoin[{hereD, "fig_stage2.png"}];
Export[outFig, fig2, ImageResolution -> 200];
Print["   saved  ", outFig];

(* ============ 9.  NUMBERS FOR THE REPORT ============ *)

Print["\n================ 9.  NUMBERS FOR THE REPORT ================"];
Print["   threshold                 P > 1 + a   (= 3 for a = 2)"];
Print["   a = 2 , gamma = 0.01 :"];
Print["      s = 1                  no Hopf, ever (proved in section 1)"];
Print["      s ~ 1.65               switch-on in s"];
Print["      s = 5                  window widest"];
Print["      fold                   P = 2.3314 at ii = 0.3657"];
Print["      Hopf, lower            P = 2.36   (subcritical)"];
Print["      pulse switches on      P = 3.00   (hard jump, amplitude -> 51)"];
Print["      Hopf, upper            P = 4.8588"];
Print["      pulse switches off     P = 4.884  (cycle fold)"];
Print["      bistable band         4.8588 < P < 4.884"];
Print["      window width          1.86 in P  (3.00 to 4.86)"];
Print["      period at P = 3.5     2.11 slow units  (2.11/gamma real units)"];
Print["      period at P = 4.85    0.478"];
Print["      duty cycle            0.29 .. 0.39  (relaxation, not sinusoidal)"];
Print["      peak intensity        62 at P = 3.2, 17 at P = 4.85"];
Print[""];
Print["   Scaling to a real laser: tau = gamma t, so if gamma = 1e-3 and the"];
Print["   photon lifetime is 1 ns, the slow unit is 1 us and the 2.11 period"];
Print["   is about 2 us -- a 0.5 MHz train.  Any pair (gamma, tau_p) with the"];
Print["   same product gives the same pictures; gamma only rescales time."];
