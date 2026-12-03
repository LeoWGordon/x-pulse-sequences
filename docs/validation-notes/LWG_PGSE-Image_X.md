# Validation note: LWG_PGSE-Image_X

- **File:** `sequences/diffusion/LWG_PGSE-Image_X.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample, target nucleus)

## What was checked
- Mechanical X-channel port of `LWG_PGSE-Image_H.py` -- see that file's
  validation note for the full design cross-check against
  `LWG_1D-Image-Echo-GradAfterRefocus_H.py`/`gradafterrefocus.lwg`.
- Syntax (`py_compile`) and a mock-hardware-harness run through the full
  scan loop at default Parameters, and with DiffAxis/ReadAxis
  independently set (including same-axis).
- `time_calculation()` at default Parameters (24502128.0us) matches
  `LWG_PGSE-Image_H.py`'s own result at matching defaults exactly, as
  expected (timing is RF-channel-agnostic).

## Results / evidence
- Not yet run on real hardware.

## Known limitations or open questions
- X-CHANNEL CALIBRATION: `P90`, `TXAmplitude`/`RFA0`, and
  `ReceiverAttenuation`/`RA` are still the 1H-calibrated values carried
  over from `LWG_PGSE-Image_H.py` and are almost certainly wrong for
  whatever nucleus is actually on the X channel -- recalibrate before
  running on a sample (see the file's own header note).
- Same one-sided-k-space and `Delta ≈ TAU` caveats as
  `LWG_PGSE-Image_H.py` -- see that file's validation note.
