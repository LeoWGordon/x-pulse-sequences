# Validation note: LWG_CPMG-Image-Echo-Centred_H

- **File:** `sequences/imaging/LWG_CPMG-Image-Echo-Centred_H.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample)

## What was checked
- Written by Claude (AI-assisted) on 03/12/2026 as a copy of
  `LWG_CPMG-Image-Echo_H.py` v2.2, which is left untouched. Not yet run on
  hardware.
- Why the copy: traced at the original's defaults, `pulse()` used a 1 us
  phase-set with the vendor gap formulas, which assume 10 us, so every
  refocusing pulse fired 9 us early (spacings TAU-9 and 2*TAU-9, the imaged
  echo 72 us early at NECH 8); the gradient echo (k=0) is 1160 us after the
  spin echo, at 9% of the window; the receiver opens 241 us after the echo;
  80% of a 1024-point, 10 us-dwell window is sampled off the 2.2 ms read
  plateau; and the final dephase and read lobes are ~TAU apart, not the
  "diffusion-compensated" readout the description promises.
- What the copy does: `pulse()` uses the vendor 10 us phase-set (refocusing
  centres at exactly TAU + k*2*TAU); the final dephase lobe runs straight
  into the read lobe (D73 + D75 + 2 us gap); and the read lobe (plateau
  2*D71 + D70) and acquisition window (point NP/2) are anchored on the final
  echo. The logged TE and JCAMP `ImagedEchoTEus` are now the echo time
  2*NECH*TAU. Dead1 becomes a guard instead of a delay, and every run logs
  RECOMMENDED NP (the largest even NP with NP x dwell <= read plateau), with
  a warning that counts off-plateau points when NP is larger. NP defaults to
  210, the recommended value at the default D71/D70/Filter. Full reasoning
  in the file header.
- Mock-harness trace (`tools/pp_visualizer.py`, with the mock filter's dwell
  set to 1e6/Filter; the stock mock fixes it at 1 us): spin echo, gradient
  echo (k=0 of the traced gradient waveform), point NP/2 and read-plateau
  centre coincide to 0.01 us at the defaults and for variations of NECH (1,
  2, 8, 16), NP, Filter, TAU, D71, D70, P90, P180, TXEnable, PreGrad,
  GradSettle and Dead1, all nonzero. With NP at the logged RECOMMENDED NP,
  no point falls off the read plateau.
- `time_calculation()` differs from the traced scan only by the fixed
  one-off set-up block (10555 us in the mock), for every setting tried.
- `check_echo_layout()` stops the run with a named cause when TAU is too
  short (dephase lobe into the final 180, read lobe before it ends, first
  point within Dead1 of it).
- Compiles (`py_compile`), CRLF line endings, no raw `&` in Parameter
  strings, no new Parameter names that `PhasesManager` would pick up.
- b at the echo, integrated from the traced gradient waveform (1H, G1 = FPZ
  = 1, HFX z): 30.0 s/mm^2 for every NECH, against 61 s/mm^2 in
  `LWG_CPMG-Image-Echo_H.py` at TAU 3 ms (264 at 10 ms).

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
4. With TAU 3000 the centred window fits only NP <= 576 at 10 us dwell
   (Dead1 100); the default NP is 210. The original's NP 1024 fails the
   guard here, deliberately.
5. Everything in `LWG_CPMG-Image-Echo_H.md` about the quasi-2D NECH sweep
   and duty cycle still applies. The final-echo comparison suggested there
   is now best made against
   `LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py` at NECH 1 (same echo,
   lobe and window placement; plain P180 here, composite there).
6. Imaging b is the same for every NECH (here and in the original), so it
   scales a NECH sweep uniformly and does not bias T2. The polarity-reversal
   / eddy-current caveat of back-to-back lobes in the
   `LWG_1D-Image-Echo-GradAfterRefocus-Centred_H` note applies here too.
