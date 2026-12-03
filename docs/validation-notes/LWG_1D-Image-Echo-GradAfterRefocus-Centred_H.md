# Validation note: LWG_1D-Image-Echo-GradAfterRefocus-Centred_H

- **File:** `sequences/imaging/LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample)

## What was checked
- Written by Claude (AI-assisted) on 03/12/2026 as a copy of
  `LWG_1D-Image-Echo-GradAfterRefocus_H.py` v1.3, which is left untouched.
  Not yet run on hardware.
- Why the copy: traced at the original's defaults, the gradient echo (k=0)
  is 1190 us after the spin echo, at 9% of the window; the receiver opens
  229.5 us after the echo; 79% of a 1024-point, 10 us-dwell window is
  sampled off the 2.2 ms read plateau; and the dephase and read lobes are
  ~TAU apart, not back-to-back as the original's header says, so b grows
  with TAU.
- What the copy does: the dephase lobe (-G1) runs straight into the read
  lobe (gradient off for only D73 + D75 + 2 us between them), and the read
  lobe (plateau 2*D71 + D70) and the acquisition window (point NP/2) are
  anchored on the computed spin echo. Dead1 becomes a guard instead of a
  delay, and every run logs RECOMMENDED NP (the largest even NP with NP x
  dwell <= read plateau), with a warning that counts off-plateau points when
  NP is larger. NP defaults to 210, the recommended value at the default
  D71/D70/Filter. Full reasoning in the file header.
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
  short (dephase lobe into the 180, read lobe before the 180 ends, first
  point within Dead1 of the 180).
- Compiles (`py_compile`), CRLF line endings, no raw `&` in Parameter
  strings, no new Parameter names that `PhasesManager` would pick up.
- b at the echo, integrated from the traced gradient waveform (1H, G1 = FPZ
  = 1, HFX z): 30.0 s/mm^2 at TAU 3, 5, 10 and 20 ms, against 60-554 s/mm^2
  in `LWG_1D-Image-Echo-GradAfterRefocus_H.py` and 148-1136 s/mm^2 in
  `LWG_1D-Image-Echo_H.py` over the same TAU range.

## Results / evidence
- None yet -- draft, unrun on real hardware.

## Known limitations or open questions
1. Never run on the instrument.
2. The receiver uses the vendor `CPMG_H.py` group-delay convention (Receiver
   opens `group_delay` after the real time of the first point). Whether
   point NP/2 then lands exactly on the echo on this instrument is untested.
   Check that the echo top in the raw, pre-FT data sits at point NP/2; a
   dwell or two off shows up as a linear phase across the profile.
3. Gradient-amplifier delay and eddy currents are not modelled. They would
   shift k=0 against the window in the same way as (2).
4. Diffusion weighting is now small and independent of TAU (b = 30 s/mm^2 at
   G1 = 1), so a TAU array is no longer biased by the imaging gradients. In
   `LWG_1D-Image-Echo-GradAfterRefocus_H.py` the growth of b with TE adds
   ~33 s^-1 to the apparent R2 of free water at G1 = 1 (scales with G1^2).
5. Untested on hardware: the read lobe now follows the opposite-polarity
   dephase lobe by only D73 + D75 + 2 us (202 us at the defaults), so eddy
   currents from that reversal could distort the start of the read plateau.
   If the profile looks skewed, lengthen D73 (about +0.03 s/mm^2 per us).
6. Pulse-timing effects are not corrected (~13 us B0-echo offset at P90 =
   9.58 us).
7. Suggested first test: free water, same TAU and G1 here and in
   `LWG_1D-Image-Echo-Centred_H.py` (same RF, TE, read lobe and window; only
   the dephase lobe moves). Predicted profile-integral ratio, this/that:
   exp((534 - 30) x D) = 3.2 at G1 = 1 (D = 2.3e-3 mm^2/s at 25 C), 1.3 at
   G1 = 0.5. A ratio far from that points at the gradient calibration or at
   eddy currents.
