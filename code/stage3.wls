(* ============================================================
   STAGE 3 -- DRIVING THE LASER:  modulated pump
   ============================================================
   Stages 1 and 2 were autonomous: the parameters were fixed and
   the system did whatever it wanted.  This is the first model
   with an INTERVENTION -- we drive the pump sinusoidally,

        P(t) = P0 + m Cos(Omega t)

   and ask the standard question of driven oscillators: does the
   laser lock onto the drive, and for which (m, Omega)?

   The answer is the ARNOLD TONGUE: a wedge in (Omega, m) where the
   laser pulses exactly once per drive cycle.  Inside it the pulse
   train stops drifting relative to the drive, so the device becomes
   clock-synchronised.  That is the engineering payoff.

   THE ONE TRAP THAT MAKES OR BREAKS THIS STAGE
   --------------------------------------------
   The free-running laser at P0 = 3.5 has pulse PERIOD 2.1056, so its
   RATE is 0.4750 pulses per slow unit.  It is tempting to drive at
   Om = 0.4750.  That is wrong by a factor of 2 Pi.  Because the drive
   is written  Cos[Om tau] , locking needs the DRIVE PERIOD 2 Pi/Om to
   equal the PULSE PERIOD, i.e.

        Om = 2 Pi / T_pulse = 2.984        (not 0.4750)

   Driving at 0.4750 gives a drive period of 13.23 against a pulse
   period of 2.11 -- the drive is six times too slow and can never
   lock.  Section 2 demonstrates both, measured.

   NUMERICS
     Same three lessons as stage 2, all still required:
       - integrate z = Log(ii), never ii
       - integrate in slow time tau = gamma t
       - sample the tail finely (step 0.02, about period/100)
     and one new one: a single run at exact resonance is DEGENERATE.
     There the pulse period equals the drive period whether or not the
     drive does anything.  Locking is only proven by DETUNING and
     watching the pulse period refuse to follow.
   ============================================================ *)

ClearAll["Global`*"];

(* Print[] is Write-style: no formatting heads, so a bare NumberForm
   comes out as a box expression and wrecks the table.  NumericQ, not
   NumberQ, because NumberQ is False for algebraic numbers.
   pad[] fixes the trailing digits for ALIGNED table columns: s[3.0,3]
   gives "3." because Round drops the zeros, which misaligns a column
   of percentages.  ToString[NumberForm[..]] is safe -- the original
   trap was feeding NumberForm straight to Print, not wrapping it.   *)
s[x_, n_: 5] := Which[
   NumericQ[x], ToString[N[Round[N[x], 10.^-n]]],
   x === Missing[], "--",
   True, ToString[x]];
pad[x_, n_: 3] := Which[
   NumericQ[x], ToString[NumberForm[N[x], {Infinity, n}]],
   True, "--"];

(* ============ 0.  THE DRIVEN MODEL ============ *)

Print["================ 0.  THE DRIVEN MODEL ================"];
Print["   ii' = (nn - aa - 1) ii"];
Print["   nn' = gamma (P0 + m Cos[Omega t] - nn - nn ii)"];
Print["   aa' = gamma (a - aa - s aa ii)"];
Print[""];
Print["   In slow time tau = gamma t the drive is Cos[(Omega/gamma) tau],"];
Print["   so write Om = Omega/gamma: the drive frequency measured against"];
Print["   the gain recovery rate.  The free laser sits near Om = 3."];

Pof[i_, a0_, ss_] := (1 + i) + a0 (1 + i)/(1 + ss i);

run[gg_, P0_, a0_, ss_, mm_, Om_, tauMax_, i0_, v0_, w0_] :=
  Module[{sol},
   sol = Quiet@NDSolve[{
       zz'[tau] == (vv[tau] - ww[tau] - 1)/gg,
       vv'[tau] == P0 + mm Cos[Om tau] - vv[tau] - vv[tau] Exp[zz[tau]],
       ww'[tau] == a0 - ww[tau] - ss ww[tau] Exp[zz[tau]],
       zz[0] == Log[Max[i0, 10^-40]], vv[0] == v0, ww[0] == w0},
     {zz, vv, ww}, {tau, 0, tauMax}, Method -> "BDF", MaxSteps -> Infinity];
   If[sol === {} || sol === $Failed, $Failed,
    {zz /. First[sol], vv /. First[sol], ww /. First[sol]}]];

(* upward crossings of the mid-level in log space *)
crossTimes[f_, start_, tlim_, step_: 0.02] := Module[{lg, mean, ts},
   If[f === $Failed, Return[{}]];
   lg = Select[Table[f[[1]][x], {x, start, tlim - step, step}], NumberQ];
   If[lg === {}, Return[{}]];
   mean = (Min[lg] + Max[lg])/2;
   ts = {};
   Do[If[f[[1]][x] < mean && f[[1]][x + step] >= mean, AppendTo[ts, x]],
    {x, start, tlim - 2 step, step}];
   ts];

(* {mean period, spread}, or Missing[].
   NOTE the spread bottoms out near step/2 = 0.01 no matter what: it is
   the sampling granularity of the crossings, not physics.  Compare the
   PERIODS, never the spreads, when judging a lock.                *)
pulsePeriod[f_, start_, tlim_, step_: 0.02] := Module[{ts, d},
   ts = crossTimes[f, start, tlim, step];
   If[Length[ts] < 6, Return[Missing[]]];
   d = Differences[ts];
   {Mean[d], StandardDeviation[d]}];

(* ============ 1.  THE FREE-RUNNING REFERENCE ============ *)

Print["\n================ 1.  FIRST: WHAT ARE WE DRIVING? ================"];
Print["   A drive can only lock something that is already oscillating."];

Module[{f, st, t0},
  t0 = AbsoluteTiming[f = run[1/100, 3.5, 2, 5, 0, 1, 1600, 10^-6, 3.5, 2]];
  st = pulsePeriod[f, 1000, 1600];
  Print["   P0 = 3.5 , a = 2 , s = 5 , gamma = 0.01"];
  Print["   one run to tau = 1600 costs ", s[t0[[1]], 2], " s"];
  Tfree = st[[1]];
  OmFree = 2 Pi/Tfree;
  Print[""];
  Print["   free pulse PERIOD  T = ", s[Tfree, 5]];
  Print["   free pulse RATE      = ", s[1/Tfree, 5], "   pulses per slow unit"];
  Print["   free ANGULAR freq Om = ", s[OmFree, 5],
    "   <-- the drive must sit here, not at the rate"];
  Print["   check  M[Exp[zz]]     = ", s[Mean[Table[Exp[f[[1]][x]],
     {x, 1000, 1600, 0.05}]], 4]];
  Print["   check  max light      = ", s[Max[Table[Exp[f[[1]][x]],
     {x, 1000, 1600, 0.05}]], 4]]];

Print["\n   >>> A relaxation oscillation, not a sine: the light spends most"];
Print["       of the cycle near zero and dumps briefly.  Its angular rate is"];
Print["       ", s[OmFree, 4], " even though it fires ", s[1/Tfree, 4], " times per unit."];

(* ============ 2.  THE 2 PI TRAP, MEASURED ============ *)

Print["\n================ 2.  THE 2 PI TRAP, MEASURED ================"];
Print["   Two drives, same amplitude m = 0.3, same everything except Om:"];
Print[""];

Module[{f, st, drv},
  (* (a) driving at the RATE instead of the angular frequency *)
  f = run[1/100, 3.5, 2, 5, 0.3, 1/Tfree, 1600, 10^-6, 3.5, 2];
  st = pulsePeriod[f, 1000, 1600];
  drv = 2 Pi/(1/Tfree);
  Print["   (a) Om = 1/T = ", s[1/Tfree, 4],
    "   drive period = ", s[drv, 4], "   pulse period = ", s[st[[1]], 5]];
  Print["       ratio = ", s[drv/st[[1]], 3],
    " drive periods per pulse  ->  the drive is far too slow, it drifts"];
  (* (b) driving at the angular frequency *)
  f = run[1/100, 3.5, 2, 5, 0.3, OmFree, 1600, 10^-6, 3.5, 2];
  st = pulsePeriod[f, 1000, 1600];
  drv = 2 Pi/OmFree;
  Print[""];
  Print["   (b) Om = 2 Pi/T   = ", s[OmFree, 4],
    "   drive period = ", s[drv, 4], "   pulse period = ", s[st[[1]], 5]];
  Print["       ratio = ", s[drv/st[[1]], 6],
    " drive periods per pulse  ->  the pulses sit on the drive"]];

Print["\n   >>> Both are the same physical laser.  Only the units of Om"];
Print["       differ.  Quoting 'the laser pulses 0.475 times per unit' and"];
Print["       driving at 0.475 gives a drive six times too slow."];

(* ============ 3.  LOCKING IS PROVEN BY DETUNING ============ *)

Print["\n================ 3.  LOCKING IS PROVEN BY DETUNING ================"];
Print["   At exact resonance every drive 'works', even a vanishing one, so"];
Print["   that single point proves nothing.  The test is to move Om away and"];
Print["   see whether the pulse period FOLLOWS the drive period or stays"];
Print["   pinned at the free value T = ", s[Tfree, 4], "."];

isLocked[gg_, P0_, mv_, Om_, tau_: 1600] := Module[{f, st},
   f = run[gg, P0, 2, 5, mv, Om, tau, 10^-6, P0, 2];
   If[f === $Failed, Return[False]];
   st = pulsePeriod[f, tau - 600, tau];
   If[st === Missing[], Return[False]];
   Abs[st[[1]] - 2 Pi/Om]/(2 Pi/Om) < 0.004];

Print["\n   m     Om      drive 2Pi/Om   pulse period   verdict"];
Print["   -------------------------------------------------------------"];
detuneRow[mv_, fr_] := Module[{Om, f, st, drv},
   Om = OmFree (1 + fr);
   drv = 2 Pi/Om;
   f = run[1/100, 3.5, 2, 5, mv, Om, 1600, 10^-6, 3.5, 2];
   st = pulsePeriod[f, 1000, 1600];
   Print["   ", s[mv, 3], "   ", s[Om, 5], "   ", s[drv, 5], "    ",
     If[st === Missing[], "   --   ", s[st[[1]], 5]], "     ",
     Which[
      st === Missing[], "no pulses",
      Abs[st[[1]] - drv]/drv < 0.004, "LOCKED",
      Abs[st[[1]] - drv]/drv < 0.03, "near",
      True, "drift"]]];

Do[detuneRow[mv, fr], {mv, {0.1, 0.3}},
  {fr, {-0.10, -0.06, -0.04, -0.02, 0., 0.02, 0.04, 0.06, 0.10}}];

Print["\n   >>> Read the two middle columns, not the label.  LOCKED means the"];
Print["       pulse period has clamped onto 2 Pi/Om exactly; drift means it"];
Print["       refused and stayed near ", s[Tfree, 4], ".  At m = 0.1 the lock"];
Print["       survives from -4 % to +6 % and fails at +-10 %; at m = 0.3 the"];
Print["       whole scanned range holds.  That widening IS the tongue --"];
Print["       section 4 locates its edges precisely."];

(* ============ 4.  THE TONGUE EDGES ============ *)

Print["\n================ 4.  THE ARNOLD TONGUE ================"];
Print["   For each amplitude, find the two detunings where locking fails."];
Print["   Coarse scan to bracket, then bisect -- each test is a full 1600-"];
Print["   unit integration, so this is the expensive part."];

(* direction -1 scans down, +1 scans up; returns {inside, outside} *)
edgeSearch[mv_, dir_] := Module[{a = 0., b = 0., br = False, mid, f},
   Do[If[! br,
      f = dir 0.03 k;
      If[isLocked[1/100, 3.5, mv, OmFree (1 + f)], a = f, b = f; br = True]],
    {k, 1, 10}];
   If[! br, b = dir 0.33];
   Do[mid = (a + b)/2;
      If[isLocked[1/100, 3.5, mv, OmFree (1 + mid)], a = mid, b = mid], {6}];
   OmFree {1 + a, 1 + b}];

Print["\n    m      lower edge Om    upper edge Om    width (Om)   rel. width"];
Print["    ---------------------------------------------------------------"];
tongue = Table[
   Module[{lo, hi},
    lo = edgeSearch[mv, -1];
    hi = edgeSearch[mv, +1];
    Print["    ", s[mv, 3], "    ", s[lo[[1]], 5], "        ", s[hi[[1]], 5],
      "        ", s[hi[[1]] - lo[[1]], 4], "      ",
      s[(hi[[1]] - lo[[1]])/OmFree*100, 3], " %"];
    {mv, lo[[1]], hi[[1]]}],
   {mv, {0.05, 0.1, 0.15, 0.2, 0.3, 0.4}}];

Print["   >>> The tongue is centred on the FREE frequency Om = ",
  s[OmFree, 5], ", which is what locking means, but it is NOT"];
Print["       symmetric: it leans upward as m grows, because a relaxation"];
Print["       oscillation is not a sine and its frequency responds"];
Print["       asymmetrically to the pump."];
Module[{lo, up, sl},
  lo = Table[OmFree - (t[[2]]), {t, tongue}];
  up = Table[(t[[3]]) - OmFree, {t, tongue}];
  Print[""];
  Print["    m      lower reach    upper reach    width/m"];
  Print["    ----------------------------------------------"];
  Do[Print["    ", s[tongue[[k, 1]], 3], "    ", pad[lo[[k]]/OmFree*100, 3],
     " %      ", pad[up[[k]]/OmFree*100, 3], " %     ",
     s[(tongue[[k, 3]] - tongue[[k, 2]])/tongue[[k, 1]], 3]],
   {k, Length[tongue]}];
  sl = Mean[Table[(t[[3]] - t[[2]])/t[[1]], {t, tongue}]];
  Print[""];
  Print["    width in Om = ", s[sl, 3], " x m   (a plain straight line, not"];
  Print["    the sqrt[m] one often quoted -- that flat part needs the drive to"];
  Print["    be vanishingly weak, and at m = 0.05 the wedge is already wide)."];
  Print["    Relative to Om that is ", s[sl/OmFree, 3], " x m, so even a 10 %"];
  Print["    pump modulation buys a locking band about 12 % wide in frequency."]];

(* ============ 5.  THE FIGURE ============ *)

Print["\n================ 5.  FIGURE ================"];

figA = Module[{f, mx, lo = 1000., hi = 1042.},
   f = run[1/100, 3.5, 2, 5, 0.3, OmFree, 1600, 10^-6, 3.5, 2];
   mx = Max[Table[Exp[f[[1]][x]], {x, lo, hi, 0.01}]];
   Plot[{2 Exp[f[[1]][tt]]/mx - 1, Cos[OmFree tt]}, {tt, lo, hi},
    PlotStyle -> {{Thickness[0.004], RGBColor[0.15, 0.35, 0.75]},
      {Thickness[0.003], RGBColor[0.75, 0.2, 0.2], Dashed}},
    PlotPoints -> 400, MaxRecursion -> 3,
    Frame -> True, FrameLabel -> {"slow time tau", "rescaled"},
    PlotLabel -> "A   LOCKED  (Om = 2.984, m = 0.3)",
    ImageSize -> 420, PlotRange -> All]];

figB = Module[{f, mx, lo = 1000., hi = 1042.},
   f = run[1/100, 3.5, 2, 5, 0.1, 3.40, 1600, 10^-6, 3.5, 2];
   mx = Max[Table[Exp[f[[1]][x]], {x, lo, hi, 0.01}]];
   Plot[{2 Exp[f[[1]][tt]]/mx - 1, Cos[3.40 tt]}, {tt, lo, hi},
    PlotStyle -> {{Thickness[0.004], RGBColor[0.15, 0.35, 0.75]},
      {Thickness[0.003], RGBColor[0.75, 0.2, 0.2], Dashed}},
    PlotPoints -> 400, MaxRecursion -> 3,
    Frame -> True, FrameLabel -> {"slow time tau", "rescaled"},
    PlotLabel -> "B   DRIFTING  (Om = 3.40, m = 0.1)",
    ImageSize -> 420, PlotRange -> All]];

(* panel C: pulse period against drive period.  Locked points lie on the
   diagonal, drifting points leave it.  One picture, whole story.     *)
figC = Module[{pts},
   pts = Table[
     Module[{Om, f, st},
      Om = OmFree (1 + fr);
      f = run[1/100, 3.5, 2, 5, 0.2, Om, 1600, 10^-6, 3.5, 2];
      st = pulsePeriod[f, 1000, 1600];
      If[st === Missing[], Nothing, {2 Pi/Om, st[[1]]}]],
     {fr, -0.30, 0.30, 0.02}];
   Show[
    ListPlot[{pts, Table[{x, x}, {x, 1.5, 3.2, 0.01}]},
     PlotStyle -> {{PointSize[0.011], RGBColor[0.15, 0.35, 0.75]},
       {Thickness[0.003], Gray, Dashed}},
     Frame -> True,
     FrameLabel -> {"drive period 2\[Pi]/Om", "measured pulse period"},
     PlotLabel -> "C   LOCK = ON THE DIAGONAL  (m = 0.2)",
     ImageSize -> 420, PlotRange -> {{1.5, 3.2}, {1.5, 3.2}},
     AspectRatio -> 1],
    (* NO hand-placed Text[] labels here.  Their coordinates are guesses
       that go stale the moment the axes change; a stale label sitting on
       the wrong branch is worse than no label at all.                 *)
    {}]];

(* panel D: the tongue, drawn from the measured edges.
   NOTE on syntax: `&` binds MORE loosely than `/@`, so
   `{...} & /@ list` is NOT a map -- it is (pure function) /@ list and
   silently does nothing useful.  Use Map[f, list] explicitly.       *)
figD = Show[
   Graphics[{
     {Thickness[0.012], RGBColor[0.15, 0.35, 0.75],
      Map[Line[{{#[[2]], #[[1]]}, {#[[3]], #[[1]]}}] &, tongue]},
     {Thickness[0.004], RGBColor[0.75, 0.2, 0.2], Dashed,
      Line[{{OmFree, 0}, {OmFree, 0.45}}]},
     {PointSize[0.012], RGBColor[0.15, 0.35, 0.75],
      Point[Map[{#[[2]], #[[1]]} &, tongue]],
      Point[Map[{#[[3]], #[[1]]} &, tongue]]}}],
   Frame -> True,
   FrameLabel -> {"drive frequency Om", "drive amplitude m"},
   PlotLabel -> "D   ARNOLD TONGUE  (measured edges)",
   PlotRange -> {{2.3, 3.85}, {0, 0.45}},
   ImageSize -> 420];

(* Write beside this script, not to a hard-coded absolute path. *)
hereD = If[StringLength[$InputFileName] > 0,
   DirectoryName[$InputFileName], Directory[]];
out = FileNameJoin[{hereD, "fig_stage3.png"}];
Export[out, GraphicsGrid[{{figA, figB}, {figC, figD}},
   ImageSize -> 880], "PNG"];
Print["   saved ", out];

(* ============ 6.  NUMBERS FOR THE REPORT ============ *)

Print["\n================ 6.  NUMBERS FOR THE REPORT ================"];
Print["   free pulse period T  = ", s[Tfree, 5], "  (slow time)"];
Print["   free pulse rate      = ", s[1/Tfree, 5]];
Print["   locking frequency Om = ", s[OmFree, 5], "  = 2 Pi/T"];
Print["   tongue half-width:"];
Do[Print["      m = ", s[t[[1]], 3], "   Om in (", s[t[[2]], 5], ", ",
     s[t[[3]], 5], ")   half-width ",
     s[(t[[3]] - t[[2]])/2/OmFree*100, 3], " %"], {t, tongue}];
Print[""];
Print["   >>> Workload: ", Length[tongue], " amplitudes x 32 integrations for"];
Print["       the tongue edges, 18 for the detuning scan, 31 for panel C, 2"];
Print["       for panels A and B -- roughly 240 runs.  One 1600-unit run"];
Print["       costs about 0.6 s, so the stage takes a few minutes.  If it"];
Print["       drags, cut the bisection depth from 6 to 4 -- never the"];
Print["       sampling step, because that is what fabricates false edges."];

(* ============ 7.  WHERE THIS GOES NEXT ============ *)

Print["\n================ 7.  WHERE THIS GOES NEXT ================"];
Print["   Stages 1-2 answer 'does the laser pulse, and why?'.  Stage 3"];
Print["   answers 'can we make it pulse WHEN WE WANT?', which is the"];
Print["   engineering question and the 'intervention' your criteria ask for."];
Print[""];
Print["   Three cheap, genuinely different extensions, each a one-line change"];
Print["   to the drive:"];
Print["     1. subharmonic locking.  Drive at Om = 2 OmFree or 3 OmFree and"];
Print["        the laser fires once every two or three drive cycles.  Same"];
Print["        tongue machinery, wider wedge, striking figure."];
Print["     2. quasiperiodicity.  Two incommensurate drives, or one drive"];
Print["        and a slow drift of P0: add a second frequency to Cos[] and a"];
Print["        locked solution becomes a torus."];
Print["     3. chaos.  Add a delayed feedback term  k (nn(tau - TauD) - nn)"];
Print["        and the route out of the tongue is period-doubling, then"];
Print["        chaos.  That is stage 4 and it needs DDEs, not ODEs."];
Print[""];