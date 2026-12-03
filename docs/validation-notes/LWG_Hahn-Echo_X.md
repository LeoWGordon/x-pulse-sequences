# Validation note: LWG_Hahn-Echo_X

- **File:** `sequences/relaxation/LWG_Hahn-Echo_X.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample, target nucleus)

## What was checked
- Written by Claude (AI-assisted), not yet run on hardware.
- Mechanical X-channel port of `LWG_Hahn-Echo_H.py` (all
  Channel1/Transmit1/Receiver1/TX0 -> Channel2/Transmit2/Receiver2/TX1,
  per the vendor's own H/X sequence-pair convention) -- see that file's
  own validation note for the full timing-formula derivation/cross-checks
  (identical algebra, only the hardware channel differs).
- Confirmed `time_calculation()` gives the identical numeric result to
  `LWG_Hahn-Echo_H.py` at matching default Parameters (32085564.64us at
  Tau=2000us) -- expected, since only the channel-selector hardware calls
  differ, not the timing arithmetic.
- Confirmed `time_calculation()` matches `LWG_CPMG_X.py`'s own
  `time_calculation()` at NECH=1 (32085564.64us, matching Tau) -- same
  cross-check as the H-channel pair.
- Ran cleanly through the mock hardware harness at default Parameters
  (which includes Channel2/Transmit2/Receiver2/TX1 stubs).
- Python syntax checked, no raw un-escaped `&` in Parameter strings, file
  saved with CRLF line endings.

## Timing fix (03/12/2026)
- `pulse()` now sets the phase in 10 us, as the vendor `CPMG_H.py` does.
  Before this, it used 1 us while keeping the vendor gap formula, which
  subtracts 12 us for a 10 + 1 + 1 us block, so the 180 fired 9 us early
  and the echo top sat 18 us before 2*TAU. A constant offset like that
  shifts the fitted amplitude of a TAU array, not T2.
- The `Delay(P.Dead1)` before the receiver is gone; the vendor file has
  none. With Dead1 = 100 the receiver had opened 100 us past the echo top.
- Traced after the fix: 90-180 centres exactly TAU apart, echo top exactly
  at 2*TAU (TAU 150, 500, 2000 us), receiver opening at echo top +
  group_delay, the same as the vendor `CPMG_X.py` at NECH 1.
- `time_calculation()` re-derived (+9 us, no Dead1); it now differs from
  the trace by the same constant set-up block at every setting. The
  cross-checks listed above, including the 32085564.64 us figure, were
  made on the pre-fix formula.

## Probe dropdown (03/12/2026)
- Added `Probe`/`ProbeList` (`HFX,Low Gamma`), the same dropdown pairing
  as the gradient sequences, so the .par records which probe was fitted.
  Nothing uses it (no gradients); `report_probe()` logs it after the
  sequence time and warns if the value is not one of `ProbeList`'s options.
- Mock harness: traced events and total time identical to the pre-edit
  file; the log line appears for HFX and Low Gamma, and the warning for
  `Probe = LOWGAMMA`.

## Results / evidence
- None yet -- draft, unrun on real hardware.

## Known limitations or open questions
1. Never run on the instrument.
2. **X-CHANNEL CALIBRATION**: `SFX` defaults to a placeholder 15.01 MHz (SpinFlow fills
   `SFX`/`O1X` from the observe nucleus since 03/12/2026);
   `P90`/`P180`/`RFA0` (TXAmplitude)/`RA` (ReceiverAttenuation) are still
   the 1H-calibrated values ported from `LWG_Hahn-Echo_H.py` and are
   almost certainly WRONG for whatever nucleus is actually on the X
   channel. Recalibrate SFX/P90/P180/RFA0/RA for the target nucleus (e.g.
   via a simple pulse-acquire nutation curve) before running this on a
   sample -- see the X-CHANNEL CALIBRATION note at the top of the file.
3. Same diffusion-attenuation caveat as `LWG_Hahn-Echo_H.py` applies
   (arraying TAU directly couples some diffusion attenuation into the
   apparent T2 at long TAU) -- see that file's note and
   `LWG_CPMG_X.py` for the comparison sequence.
