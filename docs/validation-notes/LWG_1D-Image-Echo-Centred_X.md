# Validation note: LWG_1D-Image-Echo-Centred_X

- **File:** `sequences/imaging/LWG_1D-Image-Echo-Centred_X.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample)

## What was checked
- Written by Claude (AI-assisted) on 03/12/2026 as a copy of
  `LWG_1D-Image-Echo_X.py` v3.5, which is left untouched. Not yet run on
  hardware.
- Why the copy: traced at the original's defaults, the gradient echo (k=0)
  is 1288 us after the spin echo, the receiver opens 229.5 us after it, and
  79% of a 1024-point, 10 us-dwell window is sampled off the 2.2 ms read
  plateau.
- What the copy does: the read lobe (plateau 2*D71 + D70) and the
  acquisition window (point NP/2) are anchored on the computed spin echo.
  Dead1 becomes a guard instead of a delay, and every run logs RECOMMENDED
  NP (the largest even NP with NP x dwell <= read plateau), with a warning
  that counts off-plateau points when NP is larger. NP defaults to 210, the
  recommended value at the default D71/D70/Filter. Full reasoning in the
  file header.
- Mock-harness trace (`tools/pp_visualizer.py`, with the mock filter's dwell
  set to 1e6/Filter; the stock mock fixes it at 1 us): spin echo, gradient
  echo (k=0 of the traced gradient waveform), point NP/2 and read-plateau
  centre coincide to 0.01 us at the defaults and for variations of NP,
  Filter, TAU, D71, D70, P90, TXEnable, PreGrad, GradSettle and Dead1, all
  nonzero. With NP at the logged RECOMMENDED NP, no point falls off the read
  plateau.
- `time_calculation()` differs from the traced scan only by the fixed
  one-off set-up block (10555 us in the mock), for every setting tried.
- `check_echo_layout()` stops the run with a named cause when TAU is too
  short (encode lobe into the 180, read lobe before the 180 ends, first
  point within Dead1 of the 180).
- Compiles (`py_compile`), CRLF line endings, no raw `&` in Parameter
  strings, no new Parameter names that `PhasesManager` would pick up.

## Results / evidence
- None yet -- draft, unrun on real hardware.

## Known limitations or open questions
1. Never run on the instrument.
2. The receiver uses the vendor `CPMG_X.py` group-delay convention (Receiver
   opens `group_delay` after the real time of the first point). Whether
   point NP/2 then lands exactly on the echo on this instrument is untested.
   Check that the echo top in the raw, pre-FT data sits at point NP/2; a
   dwell or two off shows up as a linear phase across the profile.
3. Gradient-amplifier delay and eddy currents are not modelled. They would
   shift k=0 against the window in the same way as (2).
4. As in `LWG_1D-Image-Echo_X.py`, the pulse and power defaults are 1H
   values: recalibrate SFX, P90, P180, RFA0 and RA for the nucleus.
5. Pulse-timing effects are not corrected (~13 us B0-echo offset at P90 =
   9.58 us, see the `_H` note).
