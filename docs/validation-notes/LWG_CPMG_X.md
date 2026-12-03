# Validation note: LWG_CPMG_X

- **File:** `sequences/relaxation/LWG_CPMG_X.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample, target nucleus)

## What was checked
- Written by Claude (AI-assisted), not yet run on hardware.
- Mechanical X-channel port of `LWG_CPMG_H.py` (all
  Channel1/Transmit1/Receiver1/TX0 -> Channel2/Transmit2/Receiver2/TX1,
  per the vendor's own H/X sequence-pair convention) -- see that file's
  own validation note for the full timing-formula derivation/cross-checks
  (identical algebra, only the hardware channel differs).
- Ran the actual file through the mock hardware harness (which includes
  Channel2/Transmit2/Receiver2/TX1 stubs) at default Parameters (NECH=8)
  -- completed without error, scan time (32148556.64us) matches
  `LWG_CPMG_H.py`'s own result at the same default Parameters exactly.
- Confirmed `time_calculation()` at NECH=1 matches `LWG_Hahn-Echo_X.py`'s
  own `time_calculation()` exactly (32085564.64us at matching Tau=2000us)
  -- same cross-check as the H-channel pair.
- Python syntax checked, no raw un-escaped `&` in Parameter strings, file
  saved with CRLF line endings.

## Timing fix (03/12/2026)
- `pulse()` now sets the phase in 10 us, as the vendor `CPMG_H.py` does.
  Before this, it used 1 us while keeping the vendor gap formulas, which
  subtract 12 us for a 10 + 1 + 1 us block. Every refocusing pulse
  therefore fired 9 us early: spacings TAU-9 and 2*TAU-9, the echo top up
  to ~9 us per echo before NECH*2*TAU (72 us at NECH 8). Against
  NECH*2*TAU that fits T2 ~0.9% long at TAU 500 us and ~3% at 150 us.
- The `Delay(P.Dead1)` before the receiver is gone; the vendor file has
  none. With Dead1 = 100 the receiver had opened 100 us past the echo top.
- Traced after the fix: refocusing centres exactly TAU and 2*TAU apart,
  echo top exactly at NECH*2*TAU (NECH 1, 2, 3, 4, 8; TAU 150, 500,
  2000 us), and the receiver opening at echo top + group_delay, the same
  as the vendor `CPMG_X.py` trace (e.g. 4005 us at NECH 4, TAU 500).
- `time_calculation()` re-derived (+9 us per pulse, no Dead1); it now
  differs from the trace by the same constant set-up block at every
  setting. The cross-checks listed above, including the 32085564.64 us
  figure, were made on the pre-fix formula.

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
   the 1H-calibrated values ported from `LWG_CPMG_H.py` and are almost
   certainly WRONG for whatever nucleus is actually on the X channel.
   Recalibrate SFX/P90/P180/RFA0/RA for the target nucleus before running
   this on a sample -- see the X-CHANNEL CALIBRATION note at the top of
   the file.
3. Same RF duty-cycle caveat as `LWG_CPMG_H.py` applies (duty scales with
   NECH; `MaxRFDuty` threshold is a conservative placeholder, not a
   vendor-confirmed rating) -- check before running a large-NECH train
   unattended.
