# Validation note: LWG_1D-Image-Echo-Selective-Centred_H

- **File:** `sequences/imaging/LWG_1D-Image-Echo-Selective-Centred_H.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample)

## What was checked
- Written by Claude (AI-assisted) on 03/12/2026 as a copy of
  `LWG_1D-Image-Echo-Selective_H.py` v4.5, which is left untouched. Not yet
  run on hardware.
- Why the copy: traced at the original's defaults, the gradient branch's
  waits assume hard-pulse widths, so with the 5 ms / 10 ms shaped pulses the
  gradient echo (k=0) is 8770 us after the spin echo, at 83% of the window;
  the receiver opens 225 us after the echo, and 79% of a 1024-point, 10
  us-dwell window is sampled off the 2.2 ms read plateau.
- What the copy does: the 180 is placed TAU after the moment the shaped 90
  effectively acts (both moments Bloch-simulated each run), and the read
  lobe (plateau 2*D71 + D70) and the acquisition window (point NP/2) are
  anchored on the resulting spin echo. Dead1 becomes a guard instead of a
  delay, and every run logs RECOMMENDED NP (the largest even NP with NP x
  dwell <= read plateau), with a warning that counts off-plateau points when
  NP is larger. NP defaults to 210, the recommended value at the default
  D71/D70/Filter. Full reasoning in the file header.
- Mock-harness trace (`tools/pp_visualizer.py`, with the mock filter's dwell
  set to 1e6/Filter; the stock mock fixes it at 1 us): spin echo, gradient
  echo (k=0 of the traced gradient waveform), point NP/2 and read-plateau
  centre coincide to 0.01 us at the defaults and for variations of NP,
  Filter, TAU, P90sh, P180sh, ExShape, RefocusShape, ExOrigin, D71, D70,
  TXEnable, PreGrad, GradSettle and Dead1, all nonzero. With NP at the
  logged RECOMMENDED NP, no point falls off the read plateau.
- `time_calculation()` differs from the traced scan only by the fixed
  one-off set-up block (10550 us in the mock), for every setting tried.
- `check_echo_layout()` stops the run with a named cause when TAU is too
  short (encode lobe into the shaped 180, read lobe before it ends, first
  point within Dead1 of it).
- Compiles (`py_compile`), CRLF line endings, no raw `&` in Parameter
  strings, no new Parameter names that `PhasesManager` would pick up.
- A separate Bloch simulation of the whole traced 90-TAU-180 train (echo
  pathway only) puts the echo of a band-centre line within 0.2 us of k=0 and
  point NP/2 for EBURP2, EBURP1, GAUSSIAN and SINC excitation, and at P90sh
  2 ms / TAU 12 ms. With ExOrigin = 0 (the original's envelope-centre
  timing) it is 2537 us before them.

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
4. The pulse time origins come from a Bloch simulation that assumes
   calibrated flip angles and no relaxation during the pulses (default
   EBURP2: +0.510*P90sh from its centre; REBURP +5.4 us). A line away from
   the band centre (PulseOffset) echoes slightly off k=0: within 5 us up to
   100 Hz away for EBURP2 at 5 ms, ~120 us at 50 Hz for EBURP1 or GAUSSIAN.
   Hardware check: G1 = 0, a deliberately detuned shim (line ~50-100 Hz
   wide) and NP ~1024. The echo top should sit at point NP/2; with ExOrigin
   = 0 it should sit ~254 points earlier.
5. Suggested first test: as for `LWG_1D-Image-Echo-Centred_H`, against
   `LWG_1D-Image-Echo-Selective_H.py` with the same calibrated shaped-pulse
   powers.
