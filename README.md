# Self-pulsation and clock recovery in a laser with a saturable absorber

DESE71019 Modelling and Simulation — Yuanhang, Tianruo — December 2026

## What to read first

`report/report.pdf` — the report, 22 pages. Appendix A maps every
assessment criterion to the section that meets it, so the marker can go
straight to any of them.

## Contents

```
report/
  report.pdf              22 pages, A4
  report.tex              LaTeX source (compiles with `tectonic -X compile report.tex`)
  figures/
    fig_stage1.png        stage 1: ring-down, threshold, model equivalence
    fig_stage2.png        stage 2: stability, regimes, (s, i) window, hysteresis
    fig_stage3.png        stage 3: locked vs drifting, Arnold tongue

code/
  laser_model.nb          the Wolfram notebook, 154 cells in nine sections
  notebook_output.txt     console output of the notebook body (proof it runs)
  notebook_mirror.wls     the notebook's code cells as a plain script
  stage1.wls              stage 1 alone: figure + numbers
  stage2.wls              stage 2 alone: figure + numbers
  stage3.wls              stage 3 alone: figure + numbers
  regen.wls               rebuilds fig_stage1.png and fig_stage2.png (about 13 min)
  parsechk.wls            syntax check of stage1/2/3 and regen (about 2 s)
```

## Running the code

The notebook is the readable narrative. Open `code/laser_model.nb` in
Mathematica and choose **Evaluation > Evaluate Notebook**. It uses no
external data and no absolute paths, so it works from any folder. On one
core it takes about seven minutes. Section 5 holds the interactive
material: two `Manipulate` cells (drag the pump and the bleachability;
drag across the linear stability map) and two `Animate` cells (the
trajectory spiralling onto the limit cycle; locked versus drifting side
by side).

For a single number, prefer the plain scripts:

```
wolframscript -file code/stage2.wls
```

Each script is self-contained, prints its results to standard output, and
documents at the point of use the numerical trap it avoids. Run
`parsechk.wls` first if you intend to edit anything: it catches a missing
bracket in about two seconds, which is much cheaper than discovering it after
four minutes of integration.

## Note on time units

Two rulers appear and both are defined in §2 of the report. **τ** is
measured in cavity photon lifetimes: `tau = t / tau_ph = A21 t / gamma`.
**τ_s** is the slower ruler the integrator uses: `tau_s = gamma tau = A21 t`.
The report quotes ringdown periods in τ; the scripts' printout is in τ_s,
larger by a factor of `1/gamma = 100` at `gamma = 0.01`. Equation (11)
of the report states the conversion explicitly, and §6.2 records the
trap of mixing them. Ratios of a period to the linear prediction are
unaffected by the choice.
