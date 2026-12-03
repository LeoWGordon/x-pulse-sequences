# Validation note: LWG_PGSE-Image_H

- **File:** `sequences/diffusion/LWG_PGSE-Image_H.py`
- **Status:** draft
- **Validated by:**
- **Date:**
- **Hardware:** (instrument, probe, sample)

## What was checked
- Syntax (`py_compile`) and a mock-hardware-harness run through the full
  scan loop at default Parameters, and with DiffAxis/ReadAxis set to each
  of x/y/z independently (including DiffAxis==ReadAxis).
- `time_calculation()` cross-checked against an independent term-by-term
  Python re-implementation (not calling `compute_timing()`): exact match
  (24502128.0us at default mock-Filter Parameters).
- A deliberately too-short `TAU` correctly raises the expected
  `safe_delay()` FATAL TIMING ERROR (`ValueError`) rather than silently
  producing a negative delay.
- Cross-checked design/timing conventions against
  `LWG_1D-Image-Echo-GradAfterRefocus_H.py` and its Bruker translation
  `gradafterrefocus.lwg` (per Leo's request) -- same house helpers
  (`safe_delay`, `mains_lock_trigger`, `estimate_duty_cycles`,
  `report_probe_gradient`/`MAXGRAD_TABLE`), same `apply_gradient()`
  signature/convention. Deliberately does NOT copy GradAfterRefocus's
  bipolar back-to-back imaging-gradient geometry -- see the file's own
  design notes for why (this sequence wants a large, well-defined
  diffusion time, whereas GradAfterRefocus's whole point is to minimise
  one).

## Results / evidence
- Not yet run on real hardware.

## Known limitations or open questions
- Acquires one-sided k-space (UTE-style: k=0 at the start of the held
  read-gradient plateau, out to +kmax), not a symmetric phased profile --
  see file header design notes for the reasoning and the alternative if a
  symmetric profile is needed.
- `Delta ≈ TAU` (approximate, not an exact identity) -- see the
  Stejskal-Tanner b-value note in the file header before relying on this
  for quantitative b-value calculations.
- Needs: confirm the profile is one-sided as expected; confirm a b=0
  reference (`DiffGrad=0` or very short `GradientOnTime`) profile matches
  a plain image-echo profile in shape; confirm attenuation vs. b tracks a
  known diffusion coefficient on a reference sample.
