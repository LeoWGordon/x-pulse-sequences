#-------------------------------------------------------------------------------
# Name:        LWG_PGSE-Image_H.py
# Purpose:     Pulsed-Gradient Spin Echo (PGSE / Stejskal-Tanner) for
#              translational-diffusion measurement, with an independent
#              imaging read gradient held on through acquisition for
#              spatial (frequency) encoding: hard-90 - TAU(diffusion
#              gradient) - hard-180 - TAU(diffusion gradient) - [image read
#              gradient, held through acquisition] - echo. X-Pulse
#              Broadband Benchtop NMR Spectrometer (1H/19F channel).
#              Produces a diffusion-weighted 1D profile, with the b-value
#              and the spatial resolution/FOV set by INDEPENDENT
#              Parameters.
#
# Author:      Claude, for L. Gordon (DTU)
#
# Created:     01/09/2026
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:     1.0
# status:      draft
#
# Design notes:
#  - THIS FILE is a deliberate merge of two already-confirmed pieces of this
#    repo, not new physics:
#      * The diffusion preparation (P1 - TAU(gradient) - P2(180) -
#        TAU(gradient)) is a near-verbatim port of LWG_PGSE-WET_H.py with
#        WetOn=0 (i.e. its underlying plain PGSE skeleton, itself a
#        house-convention-ised port of the vendor's PGSE_H.py) -- same
#        "SAME gradient sign on both sides" convention (the intervening
#        180 inverts the phase accumulated by the first gradient, so
#        equal-sign gradients refocus it), same D3a/D3b "rest of TAU"
#        algebra, same safe_delay()/mains_lock_trigger()/
#        estimate_duty_cycles()/Probe+MAXGRAD_TABLE house helpers.
#      * The imaging read gradient is LWG_1D-Image-UTE_H.py's "Hold"
#        pattern (ramp up, hold FLAT through the receiver dead-time waits
#        and the whole acquisition window, ramp down), not
#        LWG_1D-Image-Echo_H.py's "dephase lobe before refocus + 2x-length
#        readout lobe" pattern. Reasoning: this sequence's own refocusing
#        pulse (P2) already produces a proper spin echo, and the diffusion
#        gradient pair already returns k to exactly 0 at the end of the
#        rephase lobe (by the same Stejskal-Tanner cancellation that
#        refocuses stationary spins) -- so there is already a clean k=0
#        reference point immediately after the diffusion rephase lobe, with
#        no need for a second, separate "pre-wind to -kmax" dephase lobe
#        the way a sequence with NO prior refocused echo (like UTE, or
#        LWG_1D-Image-Echo_H.py's own pre-180 encode lobe) does. The
#        trade-off, exactly as documented in LWG_1D-Image-UTE_H.py: this
#        acquires ONE-SIDED k-space (k=0 at the start of the held plateau,
#        out to +kmax), not a symmetric -kmax..+kmax profile -- acceptable
#        here since the point of this sequence is a diffusion-attenuation
#        MEASUREMENT per pixel (magnitude/intensity vs. position), not a
#        cosmetically symmetric line shape. If you need a symmetric,
#        phased profile, port LWG_1D-Image-Echo_H.py's dephase-lobe-before-
#        refocus + 2x-readout pattern onto the READ gradient instead (using
#        ReadAxis/ReadGrad in place of its Axis/G1) -- this file does not
#        do that, to keep the diffusion and imaging halves as separately
#        understandable as possible.
#  - INDEPENDENCE OF b-VALUE AND SPATIAL RESOLUTION (the actual point of
#    this file, vs. this repo's earlier "diffprof"-style designs where one
#    gradient amplitude served both roles): the diffusion gradient
#    (DiffGrad/G1, GradientOnTime/D71, on DiffAxis) and the imaging read
#    gradient (ReadGrad/G2, on ReadAxis) are fully independent Parameters
#    -- different amplitude, different axis if you want it, and the read
#    gradient's ON-TIME is not a free Parameter at all: it is DERIVED
#    (Hold, in run()) to exactly span Dead1+ReceiverFilter.dead_time+
#    ReceiverTime, i.e. whatever NP/Filter/Dead1 already dictate. So
#    spatial resolution/FOV is set purely by ReadGrad and NP/Filter (same
#    as any of this repo's plain imaging sequences), completely independent
#    of DiffGrad/GradientOnTime/TAU (which set the b-value) -- unlike
#    diffprof.lwg/LWG_diffprof_2_H.py (see the wider chat history this was
#    built from), where the SAME gradient amplitude/duration served both
#    roles, coupling resolution to b-value.
#  - PRACTICAL COST of that independence: the diffusion rephase lobe and
#    the imaging read gradient are two SEPARATE, sequential gradient
#    events (never fired concurrently, even if DiffAxis and ReadAxis
#    differ -- avoids ever driving two logical gradient branches onto
#    hardware at the same time from two different code paths), so the
#    second TAU period has to fit BOTH the diffusion rephase lobe AND the
#    read gradient's own PreGrad+ramp-up lead-in before acquisition can
#    start -- a longer minimum TAU than a design that reused one gradient
#    for both roles. safe_delay() will raise a clear, specific error naming
#    exactly which wait went negative if TAU is too short for your
#    GradientOnTime/RampTime/GradSettle/PreGrad/Dead1 combination --
#    increase TAU (or shorten those) if you hit it.
#  - GRADIENT AXES: DiffAxis and ReadAxis each default independently ('z'
#    and 'x') and can be set equal or different -- either is fine
#    timing-wise, since the two gradient events never overlap in time
#    regardless of axis choice (see above). Using different physical axes
#    lets you image along one direction while diffusion-sensitising along
#    another; using the same axis images along the same direction the
#    diffusion gradient probes, which is the more common choice for a
#    simple 1D spatially-resolved ADC measurement.
#  - Approximate b-value (Stejskal &amp; Tanner 1965): b =
#    (gamma*G1_abs*delta)^2 * (Delta - delta/3), where delta =
#    GradientOnTime + 2*RampTime and G1_abs is your DiffGrad in real units
#    (T/m) -- G1 here is only a DIMENSIONLESS -1.0..1.0 DAC fraction;
#    convert using your own gradient-coil calibration (see Probe/
#    MAXGRAD_TABLE/report_probe_gradient()) before using this formula
#    quantitatively. Delta (gradient-centre to gradient-centre) is
#    approximately TAU -- see time_calculation()/run() for the exact
#    sub-delay algebra, not a substitute for it.
#  - NOT YET RUN ON HARDWARE (status: draft). Before trusting results
#    quantitatively: confirm the profile is one-sided (signal from k=0 at
#    the start of the held read-gradient plateau, decaying/oscillating out
#    to +kmax) as expected, confirm a b=0 reference (DiffGrad=0 or very
#    short GradientOnTime) profile matches a plain image-echo profile in
#    shape, and confirm attenuation vs. b tracks a known diffusion
#    coefficient on a reference sample before relying on this for real
#    diffusion measurements.
#
# Changes/Modifications: At end of file.
#-------------------------------------------------------------------------------

from firebird import *
from firebird.applications import *
import numpy as np
import time
global BLP

BLP = 0

def get_permutation(ds, ns, nb):
    first_scans = []
    scans_to_save = []
    for n in range(ds+ns):
        if (n-ds)%(ns/nb) == 0 and n >=ds-1:
            first_scans.append(n)
        if (n-ds+1)%(ns/nb) == 0 and n >ds-1:
            scans_to_save.append(n)
    return first_scans, scans_to_save

class CallBack1D(object):
#   Callback to handle one-dimensional sequences
    def __init__(self, Params, comms, ReceiverFilter, jcamp_meta):

        self.comms = comms                                      # Comms to the clients
        self.P = Params
        self.NS = self.P.NumScans
        self.NBlock = self.P.NumScans                           # default NBLOCK to 1
        self.jcamp_meta = jcamp_meta
        self.start_time = time.time()
        self.end_time = 0
        if getattr(Params, "NBlock", 'nofound') != "nofound":
            self.NBlock = getattr(Params, "NBlock")             # if defined, set to the value defined
        self.DS = 0                                             # default DS to 0
        if getattr(Params, "DS", 'nofound') != "nofound":
            self.DS = getattr(Params, "DS")                     # if defined, set to the value defined
        self.rcv_filter = ReceiverFilter                        # receiver filter
        if getattr(Params, "TD2", 'nofound') != "nofound":
            Points = getattr(Params, "TD2")
        elif getattr(Params, "ReceiverPoints", 'nofound') != "nofound":
            Points = getattr(Params, "ReceiverPoints")
        else:
            comms.log("{0}".format(getattr(Params, "ReceiverPoints", 'nofound')))

        self.times = np.arange(0.0, Points*self.rcv_filter.dwell, self.rcv_filter.dwell) / 1.0e6

        self.dummys = range(self.DS)                            # Dummy scan
        self.first_scans, self.scan_to_save = get_permutation(self.DS, self.NS, self.NBlock)
        self.final_scan = (self.DS + self.NS) -1                # Last scan in sequence

    def process_data(self, scan, data):
        scan_data, clipped = data
        scaled_data = np.int32(np.round(scan_data / self.rcv_filter.gain))

        if (clipped.value == 1):    #clipped
            self.comms.log(">>>>> !! Data is Clipped!! <<<<<")
        elif (clipped.value == 100):
            self.comms.log(">>>>> !! IPC failed!! <<<<<")

        self.acc_data = np.array(scaled_data)

        if scan in self.dummys:                                                   # sort out dummy scan
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped,
                is_last_update=False, metadata={"DummyScan":"true"})
        elif (scan not in self.scan_to_save):
            self.comms.send_data(self.acc_data, scan + 1, self.times, is_clipped=clipped,
                                 metadata={"JCAMP":self.jcamp_meta, "nosave":"true","Preview":2})
            if scan==self.final_scan:
                self.comms.send_data(self.acc_data, scan + 1, self.times, is_clipped=clipped, is_last_update=(scan==self.final_scan),
                                metadata={"JCAMP":self.jcamp_meta})
        else: #scans_per_block'th scan, This data will be saved accumulator will be reset
            self.comms.send_data(self.acc_data, scan + 1, self.times, is_clipped=clipped, is_last_update=(scan==self.final_scan),
                            metadata={"JCAMP":self.jcamp_meta, "Preview":2})
            self.acc_data = None
        if scan == (self.DS+self.NS-1):
            self.end_time = time.time()
            self.comms.log("seqTime LWG_PGSE-Image_H Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


def check_range(pvalue, **kwargs):
    params = {}
    for key, value in kwargs.items():
        params[key] = value
    if params and "min" in params and "max" in params:
        if pvalue < params['min'] or pvalue > params['max']:
            return False, "Out of range."
    return True, "OK"

RD = check_range
RFA = check_range


def safe_delay(value, label, comms):
    """Delay() wrapper -- raises a clear, specific error instead of a
    silent/confusing failure if a computed delay would be negative."""
    if value < 0:
        msg = ("FATAL TIMING ERROR computing '{0}': delay would be {1:.2f} us "
               "(negative). Increase TAU, or decrease P90/P180/PreGrad/"
               "GradientOnTime/RampTime/GradSettle/Dead1, then retry.").format(label, value)
        comms.log(msg)
        raise ValueError(msg)
    Delay(value)


def mains_lock_trigger(P, comms):
    """Optionally emit a mains-line trigger (ExternalTrigger[n]()) before the
    first pulse event, per Pulse Sequence Programming User Manual 01-U-049
    section 3.7.19. OFF (UseMainsLock=0) by default -- adds a non-
    deterministic 0-to-one-mains-half-cycle delay before the first event of
    every scan, which is undesirable unless your instrument specifically
    needs mains-synchronous triggering."""
    if int(P.UseMainsLock) == 0:
        return
    triggers = {1: ExternalTrigger1, 2: ExternalTrigger2, 3: ExternalTrigger3}
    ch = int(P.MainsLockChannel)
    if ch not in triggers:
        comms.log("WARNING: MainsLockChannel={0} is not 1, 2, or 3 -- mains "
                  "lock trigger skipped.".format(ch))
        return
    triggers[ch]()


def estimate_duty_cycles(P, rf_on_time, grad_on_time, comms):
    """Log estimated RF and gradient duty cycle for this scan and warn if
    either exceeds a (user-adjustable) threshold Parameter.

    IMPORTANT: MaxRFDuty/MaxGradDuty are conservative, editable placeholders,
    NOT vendor-confirmed ratings -- no public duty-cycle spec for the
    X-Pulse RF/gradient amplifiers has been available; confirm real limits
    with Oxford Instruments before relying on this for unattended runs."""
    TR = float(P.RecycleDelay)
    rf_duty = rf_on_time / TR
    grad_duty = grad_on_time / TR
    comms.log("Estimated duty cycle -- RF: {0:.3%} (limit {1:.1%}), Gradient: {2:.3%} (limit {3:.1%})"
              .format(rf_duty, P.MaxRFDuty, grad_duty, P.MaxGradDuty))
    if rf_duty > P.MaxRFDuty:
        comms.log("WARNING: estimated RF duty cycle {0:.2%} exceeds MaxRFDuty "
                  "({1:.2%}). Consider a longer RD or shorter P90/P180, or "
                  "confirm with Oxford Instruments that this is within the "
                  "transmitter's rated duty cycle before running unattended."
                  .format(rf_duty, P.MaxRFDuty))
    if grad_duty > P.MaxGradDuty:
        comms.log("WARNING: estimated gradient duty cycle {0:.2%} exceeds "
                  "MaxGradDuty ({1:.2%}). The image read gradient is held on "
                  "through the whole acquisition window, so this is easy to "
                  "hit with short RD/large NP -- consider a longer RD, fewer "
                  "NP, a lower G1/G2, or confirm with Oxford Instruments that "
                  "this is within the gradient amplifier's rated duty cycle "
                  "before running unattended.".format(grad_duty, P.MaxGradDuty))


# Per-axis max gradient strength (G/cm) for probes that can be fitted to
# this magnet. There is no way to detect which probe is mounted from
# software, so this is a MANUAL selector (Probe Parameter below) -- the
# operator must set it to match what is actually on the magnet. KEEP THIS
# TABLE IN SYNC with leonmr/xpulse_imaging.py's own GRADIENT_CALIBRATION
# dict, and with every other sequence file's own copy of it (duplicated
# rather than imported, since pulse programmes can't import external Python
# modules -- same house convention used for safe_delay()/
# mains_lock_trigger() across this family).
MAXGRAD_TABLE = {
    "HFX": {"x": 11.879, "y": 11.978, "z": 57.915},   # G/cm, measured/averaged 06/08/2026
    "LOWGAMMA": {"x": 18.678, "y": 16.038, "z": 58.112},  # G/cm, PROVISIONAL avg 18-19/08/2026 (z=PGSE only; x/y=PGSTE; more replicates incl. smaller-delta PGSTE-z pending)
}
# Probe entries in MAXGRAD_TABLE whose calibration is PROVISIONAL -- real
# measured numbers, but not yet settled. Keyed like MAXGRAD_TABLE; the value
# is the caveat report_probe_gradient() surfaces at run time, so it reaches
# the SpinFlow console instead of living only in a comment nobody running the
# instrument will ever read. Delete a probe's entry once its calibration is
# confirmed. KEEP IN SYNC with leonmr/xpulse_imaging.py if that grows an
# equivalent.
PROVISIONAL_CALIBRATION = {
    "LOWGAMMA": "PROVISIONAL avg 18-19/08/2026 -- z from PGSE only, x/y from PGSTE; more replicates (incl. smaller-delta PGSTE-z) pending",
}

def report_probe_gradient(P, comms, axis):
    """Log the max gradient strength (G/cm) for the currently-selected Probe
    and a given gradient axis. Since Probe is a Parameter, this also gets
    auto-recorded in the resulting JCAMP file's SpinFlow parameter block --
    letting leonmr/xpulse_imaging.py convert Hz to mm later without the
    operator having to remember/re-enter which probe was fitted for a given
    experiment. Warns (does not fail) if the fitted probe's selected axis
    has no calibration yet. Called once per axis in run() below (DiffAxis
    and ReadAxis can differ)."""
    probe_key = str(P.Probe).upper().replace('/', '').replace('-', '').replace(' ', '').replace('_', '')
    axis_key = str(axis).strip().lower()
    if probe_key not in MAXGRAD_TABLE:
        comms.log("WARNING: unrecognised Probe='{0}'. Known probes: {1}. "
                  "Hz->mm conversion will not know this probe's gradient "
                  "calibration.".format(P.Probe, list(MAXGRAD_TABLE)))
        return
    maxgrad = MAXGRAD_TABLE[probe_key].get(axis_key)
    if maxgrad is None:
        comms.log("WARNING: Probe='{0}', axis='{1}' has NO gradient "
                  "calibration yet -- Hz->mm conversion is undefined for "
                  "this data until it is measured.".format(P.Probe, axis_key))
    else:
        comms.log("Probe: {0}. Max gradient strength ({1}-axis) = {2} G/cm."
                  .format(P.Probe, axis_key, maxgrad))
        caveat = PROVISIONAL_CALIBRATION.get(probe_key)
        if caveat:
            comms.log("WARNING: Probe='{0}' gradient calibration is "
                      "PROVISIONAL: {1}. b-values and Hz-to-mm "
                      "conversion from this run inherit that "
                      "uncertainty.".format(P.Probe, caveat))


def get_gradient_functions(axisstr):
    """Map a 'x'/'y'/'z' axis string to the (SlewRate, Gradient) hardware
    call pair for that physical channel. Matches the imaging family's own
    get_gradient_functions() (e.g. LWG_1D-Image-Echo_H.py) verbatim."""
    if axisstr == 'x':
        axis = 1
    elif axisstr == 'y':
        axis = 2
    elif axisstr == 'z':
        axis = 3
    else:
        exit()

    gradient_map = {
        1: (Gradient1SlewRate, Gradient1),
        2: (Gradient2SlewRate, Gradient2),
        3: (Gradient3SlewRate, Gradient3),
    }
    return gradient_map[axis]

def apply_gradient(axis, delta, ramp_time, gradient_value, settle_time, pre_grad):
    """Apply gradient pulses to specified axis. gradient_value is the final
    logical (normalised, -1..1) amplitude sent to hardware -- axis
    calibration (FPX/FPY/FPZ) is applied exactly once, by GradientMatrix()
    in run() below, NOT here (matches the imaging family's convention)."""
    Delay(pre_grad)
    gradient_slew_rate = abs(gradient_value / ramp_time)
    slew_rate_fn, gradient_fn = get_gradient_functions(axis)
    slew_rate_fn(1.0, gradient_slew_rate)
    gradient_fn(ramp_time, gradient_value)
    Delay(delta)
    gradient_fn(ramp_time, 0)
    gradient_fn(1.0, 0)
    Delay(settle_time)


def compute_timing(P, ReceiverFilter):
    """Shared by time_calculation() and run() so the two can never drift
    apart (house convention -- see xpulse-pulse-programmes skill sec.4)."""
    ReceiverTime = P.ReceiverPoints * ReceiverFilter.dwell
    GradWidth = 2*P.RampTime + P.GradientOnTime

    # "Rest of TAU" after the diffusion gradient/settle and the adjacent
    # pulse's own half-width -- same pattern as LWG_PGSE-WET_H.py's D3a/D3b.
    D3a = P.Tau - P.PreGrad - GradWidth - P.GradSettle - (P.P90/2.) - (P.P180/2.) - 7

    # D3b additionally reserves out PreGrad+RampTime+Dead1+dead_time -- the
    # image read gradient's own lead-in (PreGrad wait + ramp-up to plateau)
    # plus the receiver dead-time waits, ALL of which now sit between the
    # end of D3b's wait and the start of Receiver1 (see run()), unlike
    # LWG_PGSE-WET_H.py's D3b which only ever had to reserve dead_time.
    D3b = D3a - P.PreGrad - P.RampTime - P.Dead1 - ReceiverFilter.dead_time

    # Image read gradient: ramps up, then HOLDS FLAT (Hold) through the
    # receiver dead-time waits and the entire acquisition window -- same
    # "Hold" pattern as LWG_1D-Image-UTE_H.py, so the gradient never moves
    # during acquisition. Not a free Parameter: it is exactly as long as
    # NP/Filter/Dead1 already require.
    Hold = P.Dead1 + ReceiverFilter.dead_time + ReceiverTime
    # Trailing pad so the RF/acquisition branch's total duration matches the
    # gradient branch's total (which has an extra ramp-down+settle tail
    # after Hold) -- required for the two 'with parallel:' branches to stay
    # synchronised (same convention as LWG_1D-Image-UTE_H.py's TrailingPad).
    TrailingPad = P.RampTime + P.GradSettle + 1

    return dict(ReceiverTime=ReceiverTime, GradWidth=GradWidth,
                D3a=D3a, D3b=D3b, Hold=Hold, TrailingPad=TrailingPad)


def time_calculation(P):
    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    T = compute_timing(P, ReceiverFilter)

    # Exact term-by-term sum of run()'s actual per-scan instructions.
    # Sequential up to (and including) D3b's wait -- no 'with parallel:'
    # needed there, since nothing overlaps. D3a/D3b are DERIVED from Tau
    # specifically so that this sum simplifies to Tau (+ small fixed
    # constants) regardless of P90/P180/GradientOnTime/RampTime/GradSettle/
    # PreGrad -- see LWG_PGSE-WET_H.py's own time_calculation() for the
    # identical cancellation on its simpler (no read-gradient) version;
    # verify numerically via the mock harness rather than trusting this by
    # inspection alone.
    pre_fork = (10.0                                       # Channel1SetBasePhase(10, ph1)
                + 200.0                                     # Receiver1FilterFlush
                + (P.RecycleDelay - 9.0e4)                  # RD
                + (P.TXEnableTime + P.P90)                  # P1
                + (P.PreGrad - 2 - P.P90/2.)                # pre-grad-1 wait
                + (T['GradWidth'] + P.GradSettle)           # diffusion dephase gradient
                + T['D3a']                                  # first-TAU rest
                + (P.TXEnableTime + P.P180)                 # P2
                + (P.PreGrad - 2 - P.P180/2.)               # pre-grad-2 wait
                + (T['GradWidth'] + P.GradSettle)           # diffusion rephase gradient
                + T['D3b']                                  # second-TAU rest (before image read gradient)
                + 9.0e4)                                    # trailing Delay(9.0e4) after sequential_main

    # The 'with parallel:' fork: gradient branch (image read gradient, Hold
    # + ramp-down + settle) vs RF/acquisition branch (lead-in + dead times +
    # Receiver1 + TrailingPad) -- real elapsed time is the MAX of the two,
    # not their sum (xpulse-pulse-programmes skill sec.4). Built so both
    # branches are equal by construction (TrailingPad exists exactly for
    # this), but computed as an explicit max() rather than assumed equal.
    grad_branch = P.PreGrad + P.RampTime + T['Hold'] + P.RampTime + P.GradSettle
    rf_branch = ((P.PreGrad + P.RampTime) + 2.0
                 + P.Dead1 + ReceiverFilter.dead_time + T['ReceiverTime']
                 + T['TrailingPad'])
    fork = max(grad_branch, rf_branch)

    t_scanTime = pre_fork + fork
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():

    seq_desc = ("Pulsed-Gradient Spin Echo (PGSE / Stejskal-Tanner) on the "
                "{H/F} channel, with an independent imaging read gradient "
                "held on through acquisition: hard-90 - TAU(diffusion "
                "gradient) - hard-180 - TAU(diffusion gradient) - [image "
                "read gradient, held through acquisition] - echo. "
                "Diffusion weighting (b-value: DiffGrad/G1, "
                "GradientOnTime, TAU) and spatial resolution/FOV "
                "(ReadGrad/G2, NP, Filter) are set independently. "
                "Produces a one-sided-k-space diffusion-weighted 1D "
                "profile -- see file header design notes.")

    return seq_desc

def sequence_basic():

    basic = "NS,RD,NP,Filter,TAU,D71,G1,DiffAxis,G2,ReadAxis,Probe,Dead1"

    return basic

@ParameterBlock
class Parameters:

	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "LWG_PGSE-Image_H", ParameterTypes.String, "Sequence Name")

    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")

    ReceiverPoints = Parameter("NP", 1024, ParameterTypes.Int32, "Acquisition Points")
    ReceiverAttenuation = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]")
    Filter = Parameter("Filter", "100000", ParameterTypes.String, "f2 Spectral Window [Hz]")

    # Scans -- NumScans (and DS) should be a MULTIPLE OF 2 to complete the
    # EXORCYCLE-style phase cycle below.
    NumScans = Parameter("NS", 8, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 4, ParameterTypes.Int32,"Dummy Scans")

    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 0.0, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [&#956;s]",
                              RD, min=100000, max=2000000000)

    # Hard pulses
    P90 = Parameter("P90", 10.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    P180 = Parameter("P180", 20.0, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double,
                            "H/F TX Power [0.0&#8230;1.0]", RFA, min=0.0, max=1.0)

    # Diffusion (PFG) gradient -- sets the b-value (with GradientOnTime/
    # TAU); SAME amplitude used for both the dephase and rephase lobes (the
    # intervening 180 inverts the phase, so equal-sign gradients refocus
    # stationary spins -- standard Stejskal-Tanner PGSE, do not flip sign).
    DiffGrad = Parameter("G1", 1.0, ParameterTypes.Double, "Diffusion Gradient Strength [-1.0&#8230;1.0]")
    GradientOnTime = Parameter("D71", 4000.0, ParameterTypes.Double, "Diffusion Gradient Duration (&#948;, plateau only) [&#956;s]")
    RampTime = Parameter("D70", 500.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s] (shared: diffusion + read)")
    GradSettle = Parameter("D73", 100.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s] (shared: diffusion + read)")
    PreGrad = Parameter("D75", 1000.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s] (shared: diffusion + read)")
    DiffAxis = Parameter("DiffAxis", "z", ParameterTypes.String, "Diffusion Gradient Axis")
    DiffAxisList = Parameter("DiffAxisList", "x,y,z", ParameterTypes.String, "Diffusion Gradient Axis Options")
    XGradNorm = Parameter("FPX", 1.0, ParameterTypes.Double, "X Grad Scaler [0.0&#8230;1.0]")
    YGradNorm = Parameter("FPY", 1.0, ParameterTypes.Double, "Y Grad Scaler [0.0&#8230;1.0]")
    ZGradNorm = Parameter("FPZ", 1.0, ParameterTypes.Double, "Z Grad Scaler [0.0&#8230;1.0]")

    # Imaging read gradient -- held flat through acquisition (UTE-style
    # 'Hold', see design notes); sets spatial resolution/FOV together with
    # NP/Filter, INDEPENDENT of the diffusion gradient above. No separate
    # on-time Parameter -- Hold is derived in run()/time_calculation() to
    # exactly span Dead1+ReceiverFilter.dead_time+ReceiverTime.
    ReadGrad = Parameter("G2", 1.0, ParameterTypes.Double, "Image Read Gradient Strength [-1.0&#8230;1.0]")
    ReadAxis = Parameter("ReadAxis", "x", ParameterTypes.String, "Image Read Gradient Axis")
    ReadAxisList = Parameter("ReadAxisList", "x,y,z", ParameterTypes.String, "Image Read Gradient Axis Options")

    # Probe fitted to the magnet -- no automatic detection is possible, so
    # this must be set MANUALLY to match what's actually mounted. Used only
    # for logging/downstream Hz-to-mm conversion (see report_probe_gradient()
    # above and leonmr/xpulse_imaging.py) -- has no effect on this pp's own
    # timing/hardware calls.
    Probe = Parameter("Probe", "HFX", ParameterTypes.String, "Probe fitted to magnet [HFX(default,calibrated)/Low Gamma(provisional)]")
    ProbeList = Parameter("ProbeList", "HFX,Low Gamma", ParameterTypes.String, "Probe Options")

    # Sequence-specific timing
    Tau = Parameter("TAU", 20000.0, ParameterTypes.Double,
                     "TAU [&#956;s], P1-to-P2 and P2-to-(image read gradient); "
                     "TE&#8776;2*TAU, Delta&#8776;TAU -- must exceed "
                     "PreGrad+2*RampTime+GradientOnTime+GradSettle+Dead1+P90/2+P180/2")

    # Duty-cycle guard rails
    MaxRFDuty = Parameter("MaxRFDuty", 0.05, ParameterTypes.Double, "Max RF Duty Cycle Warning Threshold [0.0&#8230;1.0]")
    MaxGradDuty = Parameter("MaxGradDuty", 0.10, ParameterTypes.Double, "Max Gradient Duty Cycle Warning Threshold [0.0&#8230;1.0]")

    # Mains-lock trigger -- OFF by default (see mains_lock_trigger()).
    UseMainsLock = Parameter("UseMainsLock", 0, ParameterTypes.Int32, "Emit Mains-Lock Trigger Before Sequence [0=Off(default),1=On]")
    MainsLockChannel = Parameter("MainsLockChannel", 2, ParameterTypes.Int32, "Mains-Lock Trigger Channel [1-3, unconfirmed for X-Pulse]")

    # Phases -- a straightforward 2-step EXORCYCLE-style cycle on the
    # refocusing pulse (PH2=90,270) with the receiver following (PHRX=0,180),
    # matching LWG_PGSE-WET_H.py exactly. Attribute name = short code =
    # PhasesManager dict key, ALL THREE MUST MATCH EXACTLY -- see the
    # pulse-programme-parameters skill's phase-cycling rule.
    PH1 = Parameter("PH1","0", ParameterTypes.String,"P1 (excitation) RF-Pulse Phase")
    PH2 = Parameter("PH2","90,270", ParameterTypes.String,"P2 (refocus) RF-Pulse Phase [EXORCYCLE, 2-step]")
    PHRX = Parameter("PHRX","0,180", ParameterTypes.String,"Acquisition Phase [2-step, matches PH2]")

def run(comms):

    P = Parameters

    FPX = P.XGradNorm
    FPY = P.YGradNorm
    FPZ = P.ZGradNorm

    Matrix = np.array([
            [FPX,  0,  0],
            [0  ,FPY,  0],
            [0  ,  0,FPZ]
            ])

    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)

    ReceiverFilter = Filter(P.Filter)
    points = P.ReceiverPoints

    Phases = PhasesManager(P)
    Phases.Reset()

    times = np.arange(0, points*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1.0e6

    T = compute_timing(P, ReceiverFilter)

    def jcamp_meta():
        global BLP
        if BLP == 1:
            me_mod = 4
            jc_blp = -2*int(round((((ReceiverFilter.dead_time/2.)+P.Dead1)/ReceiverFilter.dwell),0))
        else:
            me_mod = 0
            jc_blp = 0
        jc_data = ["jc_sf={0}".format(Frequency),
                "jc_sf_txppm={0}".format(Frequency+(P.FrequencyBase*P.TxPPM*1.0e-6)),
                "ME_mod={0}".format(me_mod),
                "jc_blp={0}".format(jc_blp),
                "jc_ns=1",
                    ]
        return jc_data

    comms.log("Sequence Time: {0}".format(time_calculation(Parameters)))
    seqAcqu = CallBack1D(Parameters, comms, ReceiverFilter, jcamp_meta())

    def RecvCallback(acqData, scan):
        seqAcqu.process_data(scan, acqData)

    with sequential:

        # Mains-lock trigger, if enabled -- must come before the first pulse
        # event (manual 3.7.19). OFF by default; see mains_lock_trigger().
        mains_lock_trigger(P, comms)

        Transmit1SelectPort(1,1)
        Transmit1LPEnable(1,0)
        Delay(10000) # This is required for changing the relay state from tune mode
        Transmit1SetScale(5, P.TXAmplitude)

        Receiver1Preamp(128, P.ReceiverAttenuation)
        Receiver1Filter(200, ReceiverFilter)

        # Gradient Setup -- the ONLY place FPX/FPY/FPZ scale the gradients
        GradientMatrix(200,Matrix.T)

        Phases.Reset()

    # ---- Probe/gradient-calibration report (once, outside the scan loop) --
    # DiffAxis and ReadAxis may differ, so report both.
    report_probe_gradient(P, comms, P.DiffAxis)
    report_probe_gradient(P, comms, P.ReadAxis)

    # ---- Duty-cycle warnings (computed once, outside the scan loop) -------
    rf_on_time = (P.P90 + P.TXEnableTime) + (P.P180 + P.TXEnableTime)
    grad_on_time = 2*(T['GradWidth'] + P.GradSettle) + (2*P.RampTime + T['Hold'] + P.GradSettle)
    estimate_duty_cycles(P, rf_on_time, grad_on_time, comms)

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):

            if seqScans == P.DS:
                Phases.Reset()

            ph = Phases.Incd()

            Channel1SetBasePhase(10, ph["PH1"])
            Receiver1FilterFlush(200, ReceiverFilter)
            # RD
            Delay(P.RecycleDelay-9.0e4)

            # P1 -- excitation 90
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1)

            # First TAU: PreGrad, diffusion dephase gradient (on DiffAxis), settle, rest
            safe_delay(P.PreGrad-2-(P.P90/2.), "pre-grad-1 wait", comms)
            apply_gradient(P.DiffAxis, P.GradientOnTime, P.RampTime, P.DiffGrad, P.GradSettle, P.PreGrad)
            safe_delay(T['D3a'], "first-TAU rest wait", comms)

            # P2 -- refocusing 180 (SAME diffusion-gradient sign follows -- see design notes)
            Channel1SetBasePhase(3, ph["PH2"])
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P180)
            Transmit1BlankingOff(1)

            # Second TAU: PreGrad, diffusion rephase gradient (SAME sign as
            # above), settle, rest -- brings diffusion-encoded k back to
            # exactly 0 (Stejskal-Tanner cancellation for stationary spins),
            # giving a clean reference point for the image read gradient
            # that follows.
            safe_delay(P.PreGrad-2-(P.P180/2.), "pre-grad-2 wait", comms)
            apply_gradient(P.DiffAxis, P.GradientOnTime, P.RampTime, P.DiffGrad, P.GradSettle, P.PreGrad)
            safe_delay(T['D3b'], "second-TAU rest wait (before image read gradient)", comms)

            # Image read gradient (held through acquisition, UTE-style
            # 'Hold' -- see design notes) in parallel with the receiver
            # dead-time waits + Receiver1 itself.
            with parallel:
                with sequential:
                    apply_gradient(P.ReadAxis, T['Hold'], P.RampTime, P.ReadGrad, P.GradSettle, P.PreGrad)
                with sequential:
                    # Wait for the read gradient to ramp up and reach its plateau
                    Delay(P.PreGrad + P.RampTime)
                    Channel1SetBasePhase(1,0)
                    Receiver1Phase(1, ph["PHRX"])
                    Delay(P.Dead1)
                    Delay(ReceiverFilter.dead_time)
                    Receiver1(T['ReceiverTime'], points)
                    # Pad so this branch's total matches the gradient
                    # branch's total (which has a trailing ramp-down+settle)
                    Delay(T['TrailingPad'])

        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. Claude - 01/09/26 - Initial version. Built at your request: a "PFG spin
#    echo with an imaging gradient during acquisition" -- merges
#    LWG_PGSE-WET_H.py's plain two-pulse Stejskal-Tanner PGSE skeleton
#    (WetOn=0 equivalent: same PreGrad/GradientOnTime/RampTime/GradSettle/
#    D3a-D3b diffusion-gradient structure, same house helpers) with
#    LWG_1D-Image-UTE_H.py's 'Hold' gradient-during-acquisition pattern
#    (read gradient ramps up once, holds flat through the receiver
#    dead-time waits and the whole acquisition window, ramps down) for the
#    imaging half, instead of LWG_1D-Image-Echo_H.py's dephase-lobe/2x-
#    readout pattern -- see design notes for why (this sequence's own
#    refocusing pulse + diffusion-gradient cancellation already produces a
#    clean k=0 reference, so no separate pre-wind lobe is needed; trade-off
#    is a one-sided k-space profile, same as UTE's). Added a GradAxis-style
#    selector for BOTH gradients (DiffAxis, ReadAxis -- independently
#    settable, following LWG_PGSTE_H.py's own precedent for adding an axis
#    selector on top of an originally axis-fixed diffusion file), and a
#    genuinely new ReadGrad (G2) Parameter so the b-value (DiffGrad/
#    GradientOnTime/TAU) and spatial resolution/FOV (ReadGrad/NP/Filter)
#    are fully independent -- unlike diffprof.lwg/LWG_diffprof_2_H.py,
#    where one gradient amplitude served both roles. Verified via the mock
#    hardware harness: Sequence Time = 24502128.0us at default Parameters
#    (mock Filter: dwell=1.0us, dead_time=10.0us), matching an independent
#    term-by-term re-implementation exactly; no negative safe_delay() calls
#    at defaults, and a deliberately-too-short TAU correctly raises the
#    expected FATAL TIMING ERROR; DiffAxis/ReadAxis independently set to
#    each of x/y/z all run cleanly (including DiffAxis==ReadAxis).
#    CRLF-converted before delivery (see the pulse-programme-parameters
#    skill rule 1).
# 2. Claude - 15/09/26 - LOW GAMMA CALIBRATION SURFACED TO THE OPERATOR.
#    MAXGRAD_TABLE's LOWGAMMA row has held real numbers since 18-19/08/2026,
#    but the Probe Parameter's description still read "not yet calibrated"
#    and nothing warned at run time -- so selecting Low Gamma silently used a
#    provisional z (PGSE-only) and x/y (PGSTE) calibration for quantitative
#    work while SpinFlow's panel said it did not exist, and the caveat lived
#    only in a source comment nobody at the instrument would read. Added
#    PROVISIONAL_CALIBRATION (keyed like MAXGRAD_TABLE, value = the caveat)
#    and a report_probe_gradient() WARNING that prints it to the SpinFlow
#    console when such a probe is selected; Probe's description now reads
#    "Low Gamma(provisional)". No calibration NUMBERS changed, no timing
#    changed, and HFX is unaffected (verified: the warning fires for Low
#    Gamma and not for HFX, across all 22 gradient sequences under the mock
#    harness).
#
# -----------------------------------------------------------------------------
