#-------------------------------------------------------------------------------
# Name:        LWG_1D-Image-Echo-Centred_X.py
# Purpose:     Copy of LWG_1D-Image-Echo_X.py (v3.5) with the read gradient and
#              the acquisition window both centred on the spin echo, plus a
#              recommended NP so the window does not run off the read
#              plateau. 1D frequency-encoded profile on the X (2nd RF) channel.
#              Axis-selectable (x/y/z).
#
# Author:      Claude for L. Gordon (DTU), copied from LWG_1D-Image-Echo_X.py
#              (CM/LWG base, Claude revisions)
# Created:     03/12/2026
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:     1.0
# status: draft
#
# Basis:       LWG_1D-Image-Echo_X.py v3.5, which is left untouched. The RF
#              branch up to and including the refocusing pulse, the encode
#              lobe, the Parameters block (bar Sequence, the NP default and
#              Dead1's description) and every helper are unchanged. Only
#              the read lobe, the receiver timing and time_calculation()
#              differ.
#
# X-CHANNEL CALIBRATION: as in LWG_1D-Image-Echo_X.py, P90/P180/RFA0/RA are 1H
# defaults. Recalibrate SFX, P90, P180, RFA0 and RA for your nucleus.
#
# Design notes -- why this copy exists. Traced 03/12/2026 with
# tools/pp_visualizer.py at the shipped defaults (Filter 100000 = 10 us
# dwell, NP 1024, TAU 10000, D71 1000, D70 100):
#   - In v3.5 the read lobe only ramps up after the spin echo, so its
#     k=0 point (the gradient echo) is 1288 us after the spin echo.
#   - The receiver opens 229.5 us after the spin echo (TXEnable x 1.5 +
#     PreGrad + Dead1), so the echo top is never at the window centre.
#   - The window is NP x dwell = 10.24 ms but the read plateau is only
#     2*D71 + 2*D70 = 2.2 ms: 79% of the points are sampled with the read
#     gradient ramping or off. They add noise and unencoded signal to the
#     profile, not resolution.
#
# What this copy does instead. All times come from echo_layout(), which
# run() and time_calculation() both use:
#   - Spin echo = 2*c180 - c90, from the RF-envelope centres of the 90 and
#     the 90-270 composite. TE is unchanged from v3.5.
#   - Read lobe: plateau 2*D71 + D70, centred on the spin echo. The encode
#     lobe area is G1*(D71 + D70); the read lobe reaches that area at its
#     plateau centre, so the gradient echo (k=0) IS the spin echo. (The
#     original's 2*D71 + 2*D70 plateau would put k=0 D70/2 before its
#     centre.)
#   - Receiver: point NP/2 sits on the echo. Receiver2 opens group_delay
#     late, as in the vendor CPMG_X.py, to allow for the digital
#     filter's group delay.
#   - Dead1 is now a guard, not a delay: the run stops with a clear error if
#     the first point would fall within Dead1 of the refocusing pulse.
#   - NP advice: every run logs RECOMMENDED NP (the largest even NP with
#     NP x dwell <= read plateau) and warns, with the count of off-plateau
#     points, if NP is larger. To keep a larger NP instead, lengthen the
#     plateau: D71 >= (NP x dwell - D70)/2. NP defaults to 210, the
#     recommended value at the default D71/D70/Filter (was 1024).
#
# Not corrected: first-order pulse-timing effects. The hard 90's effective
# time origin is ~0.14*P90 before its centre, and the 90x-270-x composite
# refocuses ~(2/pi)*P90 after its RF-envelope centre, so the B0 /
# chemical-shift echo sits ~13 us after the gradient echo at P90 = 9.58 us.
# That is far below T2* and adds only a small linear phase across the
# profile. Gradient-amplifier delay and eddy currents are not modelled
# either; if the profile shows a linear phase, that is where to look.
#
# NOTE ON FILE ENCODING: CRLF line endings are required by the X-Pulse
# compiler (see LWG_1D-Image-Echo_X.py changelog item 10g).
#
# Changes/Modifications: At end of file. Entries 1-17 are the
# original's history; this copy starts at entry 18.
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
            self.comms.log("seqTime LWG_1D-Image-Echo-Centred_X Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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

def time_calculation(P):
    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    points = P.ReceiverPoints

    # Every event time comes from echo_layout(), the same function run()
    # uses, so this estimate follows the real timing. The 'with parallel:'
    # block lasts as long as its longer branch (gradient or RF).
    L = echo_layout(P, ReceiverFilter, points)

    # Receiver2FilterFlush's 200 us is the only fixed cost outside the
    # parallel block (RD is split 9e4 us inside / the rest outside the
    # main block, which sums back to RD).
    t_scanTime = P.RecycleDelay + 200.0 + max(L['grad_end'], L['rf_end'])
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():

    seq_desc = ("1D MRI / image-echo (frequency-encoded profile) sequence on "
                "the {X} channel.\nSpin-echo (90-TAU-[90-270 composite "
                "180]-TAU-echo) with a dephase gradient before the "
                "refocusing pulse; readout gradient and acquisition "
                "window both centred on the spin echo (recommended NP "
                "logged). Gradient axis selectable via "
                "GradAxis (x/y/z).")

    return seq_desc

def sequence_basic():

    basic = "NS,RD,NP,Filter,TAU,D70,D73,D71,D75,G1,GradAxis,Probe,Dead1"

    return basic

def get_gradient_functions(axisstr):
    """Map axis number to gradient functions."""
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
    in run() below, NOT here (see changelog item (a))."""
    Delay(pre_grad)
    gradient_slew_rate = abs(gradient_value / ramp_time)
    slew_rate_fn, gradient_fn = get_gradient_functions(axis)
    slew_rate_fn(1.0, gradient_slew_rate)
    gradient_fn(ramp_time, gradient_value)
    Delay(delta)
    gradient_fn(ramp_time, 0)
    gradient_fn(1.0, 0)
    Delay(settle_time)

def pulse(length, phase, txenabletime):
    """Apply a pulse of given length and phase."""
    Channel2SetBasePhase(1, phase)
    Transmit2BlankingOn(1)
    Delay(txenabletime)
    Transmit2(length)
    Transmit2BlankingOff(1)

def ninety270(length90, phase90, phase270, txenabletime):
    """Composite 90(x)-270(y) refocusing pulse. Total duration is
    TXEnableTime + 4*length90 -- every Delay() around this call in run()
    accounts for that true duration (see changelog item (b) /
    RefocusPulseWidth)."""
    Channel2SetBasePhase(1, phase90)
    Transmit2BlankingOn(1)
    Delay(txenabletime)
    Transmit2(length90)
    Channel2SetBasePhase(1, phase270)
    Transmit2(length90*3)
    Transmit2BlankingOff(1)


def safe_delay(value, label, comms):
    """Delay() wrapper for every timing-formula-derived (as opposed to
    fixed) delay in the sequence. If TAU/GradientOnTime/RampTime/PreGrad
    don't leave enough room, the raw formula would go negative -- which can
    silently desynchronise the read gradient from the acquisition window
    ('leaking' signal/artefacts outside the intended echo) instead of
    failing loudly. This turns that failure mode into a specific,
    immediate error instead."""
    if value < 0:
        msg = ("FATAL TIMING ERROR computing '{0}': delay would be {1:.2f} us "
               "(negative). Increase TAU and/or PreGrad, or decrease "
               "GradientOnTime/RampTime/GradSettle, then retry.").format(label, value)
        comms.log(msg)
        raise ValueError(msg)
    Delay(value)


def mains_lock_trigger(P, comms):
    """Optionally emit a mains-line trigger (ExternalTrigger[n]()) before the
    first pulse event, per Pulse Sequence Programming User Manual 01-U-049
    section 3.7.19. The manual's trigger-channel table only lists MQC+
    (mains lock = ExternalTrigger2()) and MQR (mains lock =
    ExternalTrigger3()) -- no X-Pulse row is given, so the channel is a
    Parameter for you to confirm/correct rather than hard-coded.

    OFF (UseMainsLock=0) by default for every sequence in this imaging
    family, per your instruction. Reasoning: a mains-lock trigger waits for
    the next AC zero-crossing before firing, adding a non-deterministic
    delay (0 up to one mains half-cycle -- up to ~10 ms @ 50 Hz / ~8.3 ms @
    60 Hz) before the very first RF/gradient event of EVERY scan. That is
    harmless for ordinary spectroscopy but works against exactly what this
    sequence family is trying to guarantee: tight, reproducible scan-to-scan
    timing for gradient-echo imaging. Set UseMainsLock=1 (and confirm
    MainsLockChannel) if you determine your X-Pulse needs mains-synchronous
    triggering for interference suppression.
    """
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
    """Log estimated RF and gradient duty cycles for this scan and warn if
    they exceed the (user-adjustable) MaxRFDuty / MaxGradDuty parameters.

    IMPORTANT: MaxRFDuty and MaxGradDuty are conservative, editable
    placeholders (5% / 10%), NOT a vendor-confirmed rating -- no public duty
    cycle specification for the X-Pulse 60 MHz RF/gradient amplifiers was
    available when this was written. Confirm the real limits with Oxford
    Instruments (or your instrument's service documentation) and adjust
    accordingly, especially before running long, low-RD, high-NS
    experiments unattended.
    """
    TR = float(P.RecycleDelay)
    rf_duty = rf_on_time / TR
    grad_duty = grad_on_time / TR

    comms.log("Estimated duty cycle -- RF: {0:.3%} (limit {1:.1%}), "
              "Gradient [{2}-axis]: {3:.3%} (limit {4:.1%})".format(
              rf_duty, P.MaxRFDuty, P.Axis, grad_duty, P.MaxGradDuty))

    if rf_duty > P.MaxRFDuty:
        comms.log("WARNING: estimated RF duty cycle {0:.2%} exceeds MaxRFDuty "
                  "({1:.2%}). Consider a longer RD or shorter pulses/TXEnable, "
                  "or confirm with Oxford Instruments that this is within the "
                  "transmitter's rated duty cycle before running unattended."
                  .format(rf_duty, P.MaxRFDuty))
    if grad_duty > P.MaxGradDuty:
        comms.log("WARNING: estimated gradient duty cycle {0:.2%} on the "
                  "{1}-axis coil exceeds MaxGradDuty ({2:.2%}). Consider a "
                  "longer RD or shorter GradientOnTime, or confirm the rated "
                  "duty cycle for the X-Pulse gradient amplifier/coil with "
                  "Oxford Instruments -- this limit is a conservative "
                  "placeholder, not a vendor spec."
                  .format(grad_duty, P.Axis, P.MaxGradDuty))


# Per-axis max gradient strength (G/cm) for probes that can be fitted to
# this magnet. There is no way to detect which probe is mounted from
# software, so this is a MANUAL selector (Probe Parameter below) -- the
# operator must set it to match what is actually on the magnet. KEEP THIS
# TABLE IN SYNC with leonmr/xpulse_imaging.py's own GRADIENT_CALIBRATION
# dict (duplicated here rather than imported, since pulse programmes can't
# import external Python modules -- same house convention used for
# generate_shape()/safe_delay()/mains_lock_trigger() across this family).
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

def report_probe_gradient(P, comms, axis=None):
    """Log the max gradient strength (G/cm) for the currently-selected Probe
    and gradient axis. Since Probe and GradAxis are both Parameters, this
    also gets auto-recorded in the resulting JCAMP file's SpinFlow
    parameter block -- letting leonmr/xpulse_imaging.py convert Hz to mm
    later without the operator having to remember/re-enter which probe was
    fitted for a given experiment. Warns (does not fail) if the fitted
    probe's axis has no calibration yet."""
    probe_key = str(P.Probe).upper().replace('/', '').replace('-', '').replace(' ', '').replace('_', '')
    axis_key = str(axis if axis is not None else getattr(P, "Axis", "z")).strip().lower()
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


def apply_gradient_elapsed(P, delta):
    """Elapsed time of one apply_gradient() call with plateau `delta`:
    Delay(PreGrad) + slew(1) + ramp(D70) + Delay(delta) + ramp(D70) +
    off(1) + Delay(D73). Re-derive if apply_gradient() changes."""
    return P.PreGrad + 1 + P.RampTime + delta + P.RampTime + 1 + P.GradSettle

def echo_layout(P, ReceiverFilter, points):
    """Event times for one scan, in us from the start of run()'s
    'with parallel:' block. run() and time_calculation() both use this, so
    the logged sequence time and the real timing cannot drift apart.

    Block widths are sums of the duration arguments in pulse(),
    ninety270() and apply_gradient(); re-derive them if those change."""
    L = {}
    # ---- RF branch: identical to LWG_1D-Image-Echo_X.py v3.5 ----
    L['exc_w'] = P.P90 + P.TXEnableTime + 3              # pulse(): 1+1+TXEn+P90+1
    L['ref_w'] = P.P90*4 + 4 + P.TXEnableTime            # ninety270(): 1+1+TXEn+P90+1+3*P90+1
    L['c_exc'] = 2 + P.TXEnableTime + P.P90/2.0          # centre of the 90
    L['ref_start'] = L['exc_w'] + (P.Tau - L['exc_w']/2.0 - L['ref_w']/2.0)
    L['ref_end'] = L['ref_start'] + L['ref_w']
    # centre of the 90-270 RF envelope (the 1 us phase step sits inside it)
    L['c_ref'] = L['ref_start'] + 2.5 + P.TXEnableTime + 2*P.P90
    L['echo'] = 2*L['c_ref'] - L['c_exc']                # = c_exc + 2*TAU

    # ---- Encode lobe: unchanged, PreGrad after the 90, before the 180 ----
    L['enc_call'] = L['exc_w']
    L['enc_end'] = L['enc_call'] + apply_gradient_elapsed(P, P.GradientOnTime)
    L['enc_limit_key'] = 'ref_start'
    L['enc_limit_name'] = "the start of the refocusing pulse"

    # ---- Read lobe: plateau 2*D71 + D70, centred on the spin echo ----
    # The lobe reaches the encode area G1*(D71 + D70) at its plateau centre,
    # so the gradient echo (k=0) is the spin echo.
    R = P.RampTime
    L['plateau'] = 2*P.GradientOnTime + R
    L['plat_start'] = L['echo'] - L['plateau']/2.0
    L['plat_end'] = L['plat_start'] + L['plateau']
    # apply_gradient() spends PreGrad + 1 (slew) + D70 (ramp) before the
    # plateau starts.
    L['read_call'] = L['plat_start'] - R - 1 - P.PreGrad
    L['grad_end'] = L['read_call'] + apply_gradient_elapsed(P, L['plateau'])

    # ---- Receiver: sample NP/2 on the spin echo ----
    # Data leave the digital filter group_delay late, so Receiver2 opens
    # group_delay after the real time of the first sample (the vendor
    # CPMG_X.py convention: its receiver opens at echo + group_delay).
    DW = ReceiverFilter.dwell
    L['first_sample'] = L['echo'] - (points//2)*DW
    L['rx'] = L['first_sample'] + ReceiverFilter.group_delay
    # Channel2SetBasePhase(TXEn) + Receiver2Phase(TXEn) + Delay(dead_time)
    # run just before Receiver2.
    L['rx_prep'] = L['rx'] - 2*P.TXEnableTime - ReceiverFilter.dead_time
    L['rf_end'] = L['rx'] + DW*(points+1)
    return L

def check_echo_layout(P, L, ReceiverFilter, comms):
    """Stop the run, naming the cause and the fix, if TAU is too short for
    the centred layout. Same purpose as safe_delay(), with a clearer
    message."""
    DW = ReceiverFilter.dwell
    problems = []
    enc_limit = L[L['enc_limit_key']]
    if L['enc_end'] > enc_limit:
        problems.append("encode lobe overruns {0} by {1:.1f} us -- increase "
                        "TAU or shorten D71/D70/D73/D75"
                        .format(L['enc_limit_name'], L['enc_end'] - enc_limit))
    # The read lobe (including its PreGrad lead-in) must not start before
    # the refocusing pulse has ended.
    if L['read_call'] < L['ref_end']:
        problems.append("read lobe would start {0:.1f} us before the "
                        "refocusing pulse ends -- increase TAU or shorten "
                        "D71/D70/D75"
                        .format(L['ref_end'] - L['read_call']))
    # The first point must be at least Dead1 after the refocusing pulse, and
    # the receiver set-up (2*TXEnable + filter dead time) must also fit.
    setup = 2*P.TXEnableTime + ReceiverFilter.dead_time - ReceiverFilter.group_delay
    need = max(P.Dead1, setup)
    gap = L['first_sample'] - L['ref_end']
    if gap < need:
        np_max = 2*int((L['echo'] - L['ref_end'] - need)/DW)
        problems.append("first acquisition point would be {0:.1f} us from the "
                        "end of the refocusing pulse (needs at least {1:.1f} us: "
                        "Dead1 or the receiver set-up) -- use NP <= {2} or "
                        "increase TAU"
                        .format(gap, need, max(np_max, 0)))
    if problems:
        msg = ("FATAL TIMING ERROR (centred echo layout): " +
               "; ".join(problems) + ".")
        comms.log(msg)
        raise ValueError(msg)


def report_acquisition_advice(P, L, ReceiverFilter, points, comms):
    """Log where the echo, read plateau and acquisition window sit, and the
    NP that fills the read plateau without running off it.

    Points sampled off the plateau see the read gradient ramping or off:
    they add noise and unencoded signal to the profile, not resolution.
    RECOMMENDED NP is the largest even NP with NP*dwell <= plateau
    (2*D71 + D70)."""
    DW = ReceiverFilter.dwell
    plateau = L['plateau']
    window = points*DW
    np_rec = 2*int(plateau/(2.0*DW))
    np_pow2 = 2**int(np.floor(np.log2(np_rec))) if np_rec >= 2 else 0
    t = L['first_sample'] + DW*np.arange(points)
    tol = 1.0e-6*DW
    n_off = int(np.sum((t < L['plat_start'] - tol) | (t > L['plat_end'] + tol)))

    comms.log("Echo layout (us from the start of the excitation block): "
              "spin echo = read "
              "k=0 = point NP/2 at {0:.1f}; read plateau {1:.1f} to {2:.1f} "
              "({3:.0f} us); points {4:.1f} to {5:.1f} (NP {6} x dwell "
              "{7:.4g} us = {8:.0f} us)."
              .format(L['echo'], L['plat_start'], L['plat_end'], plateau,
                      t[0], t[-1], points, DW, window))
    extra = ""
    if np_pow2 and np_pow2 != np_rec:
        extra = ", or {0} for a power of two".format(np_pow2)
    comms.log("RECOMMENDED NP = {0} for this D71/D70/Filter (fills the "
              "{1:.0f} us read plateau{2})."
              .format(np_rec, plateau, extra))
    if n_off > 0:
        comms.log("WARNING: {0} of NP={1} points ({2:.0f}%) are sampled off "
                  "the read plateau, where the gradient is ramping or off -- "
                  "they add noise and unencoded signal. Set NP <= {3}, or "
                  "keep NP and set D71 >= {4:.0f} us."
                  .format(n_off, points, 100.0*n_off/points, np_rec,
                          (window - P.RampTime)/2.0))
    elif points < np_rec/2:
        comms.log("NOTE: NP={0} covers only {1:.0f}% of the read plateau. "
                  "NP up to {2} gives finer resolution with no extra "
                  "gradient time, or shorten D71 to about {3:.0f} us to cut "
                  "gradient duty."
                  .format(points, 100.0*window/plateau, np_rec,
                          max((window - P.RampTime)/2.0, 0.0)))


@ParameterBlock
class Parameters:

	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "LWG_1D-Image-Echo-Centred_X", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,NP,Filter,D71,D74,G1", ParameterTypes.String, "List of basic parameters")

    # General acquisition
    FrequencyBaseX = Parameter("SFX", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1X", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")

    # 210 = RECOMMENDED NP at the default D71/D70/Filter (2100 us read
    # plateau / 10 us dwell); the log gives it for your settings.
    ReceiverPoints = Parameter("NP", 210, ParameterTypes.Int32, "Acquisition Points -- RECOMMENDED NP is logged each run")
    ReceiverAttenuation = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]")
    Filter = Parameter("Filter", "100000", ParameterTypes.String, "f2 Spectral Window [Hz]")

    # Scans
    NumScans = Parameter("NS", 4, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 0, ParameterTypes.Int32,"Dummy Scans")

    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100.0, ParameterTypes.Double, "X Probe Ringdown [&#956;s] -- min gap, refocus pulse to 1st point")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 500000, ParameterTypes.Int32, "Relaxation Delay [s]",
                              RD, min=100000, max=2000000000)

    # Hard pulses
    P90 = Parameter("P90", 9.58, ParameterTypes.Double, "X 90&#176; Pulse Width [&#956;s]")
    P180 = Parameter("P180", 19.16, ParameterTypes.Double, "X 180&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double,
                            "X TX Power [0.0&#8230;1.0]", RFA, min=0.0, max=1.0)

    # Decoupling

    # Gradients -- FPX/FPY/FPZ are the ONLY place per-axis calibration is
    # applied (via GradientMatrix() in run()); G1 is the single logical
    # gradient-strength knob used for both encode and readout lobes (see
    # changelog item (a) -- LWG_diffprof_2_H.py applied FPX/FPY/FPZ a
    # second time via 'G1*gradscaler', which double-scales the current).
    G1 = Parameter("G1", 1.0, ParameterTypes.Double, "Gradient Strength [-1.0&#8230;1.0]")
    XGradNorm = Parameter("FPX", 1.0, ParameterTypes.Double, "X Grad Scaler [0.0&#8230;1.0]")
    YGradNorm = Parameter("FPY", 1.0, ParameterTypes.Double, "Y Grad Scaler [0.0&#8230;1.0]")
    ZGradNorm = Parameter("FPZ", 1.0, ParameterTypes.Double, "Z Grad Scaler [0.0&#8230;1.0]")
    # Probe fitted to the magnet -- no automatic detection is possible, so
    # this must be set MANUALLY to match what's actually mounted. Used only
    # for logging/downstream Hz-to-mm conversion (see report_probe_gradient()
    # above and leonmr/xpulse_imaging.py) -- has no effect on this pp's own
    # timing/hardware calls.
    Probe = Parameter("Probe", "HFX", ParameterTypes.String, "Probe fitted to magnet [HFX(default, calibrated)/Low Gamma(provisional)]")
    ProbeList = Parameter("ProbeList", "HFX,Low Gamma", ParameterTypes.String, "Probe Options")
    # Soft/Selective pulses

    # Special acquisition

    # Sequence specific
    GradientOnTime = Parameter("D71", 1000.0, ParameterTypes.Double, "Gradient Duration [&#956;s]")
    RampTime = Parameter("D70", 100.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s]")
    GradSettle = Parameter("D73", 100.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s]")
    Tau = Parameter("TAU", 10000, ParameterTypes.Int32, "Echo Time [&#956;s]")
    PreGrad = Parameter("D75", 100.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s]")
    Axis = Parameter("GradAxis", "z", ParameterTypes.String, "Gradient Axis")
    AxisList = Parameter("GradAxisList", "x,y,z,none", ParameterTypes.String, "Gradient Axes")

    # Mains-lock trigger -- OFF by default for imaging (see
    # mains_lock_trigger() docstring for why). Channel is unconfirmed for
    # X-Pulse specifically; 2 (MQC+'s mains-lock channel) is used as a
    # placeholder default, only relevant if you turn this on.
    UseMainsLock = Parameter("UseMainsLock", 0, ParameterTypes.Int32, "Emit Mains-Lock Trigger Before Sequence [0=Off(default),1=On]")
    MainsLockChannel = Parameter("MainsLockChannel", 2, ParameterTypes.Int32, "Mains-Lock ExternalTrigger Channel [1-3, unconfirmed for X-Pulse]")

    # Duty-cycle guard rails (see estimate_duty_cycles() docstring: these are
    # conservative, user-adjustable placeholders, not vendor-confirmed specs)
    MaxRFDuty = Parameter("MaxRFDuty", 0.05, ParameterTypes.Double, "Max RF Duty Cycle Warning Threshold [0.0&#8230;1.0]")
    MaxGradDuty = Parameter("MaxGradDuty", 0.10, ParameterTypes.Double, "Max Gradient Duty Cycle Warning Threshold [0.0&#8230;1.0]")

    # Phases
    PH1 = Parameter("PH1", "0,180,90,270,180,0,270,90", ParameterTypes.String, "X 180&#176; Pulse Phase")
    PH2 = Parameter("PH2", "0",ParameterTypes.String, "X 180&#176; Pulse Phase")
    PH3 = Parameter("PH3", "180",ParameterTypes.String, "X 180&#176; Pulse Phase")
    PHRX = Parameter("PHRX", "0,180,270,90,180,0,90,270", ParameterTypes.String, "Acquisition Phase")

def run(comms):

    P = Parameters

    Phases = PhasesManager(P)
    Phases.Reset()

    FPX = P.XGradNorm
    FPY = P.YGradNorm
    FPZ = P.ZGradNorm

    Matrix = np.array([
                        [FPX,  0,  0],
                        [0  ,FPY,  0],
                        [0  ,  0,FPZ]
                        ])

    Frequency = P.FrequencyBaseX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyBaseX*P.TxPPMX*1.0e-6)
    Channel2SetFrequency(10,Frequency)
    Channel2RestartSynth(10)

    ReceiverFilter = Filter(P.Filter)
    points = P.ReceiverPoints
    DW = ReceiverFilter.dwell

    # Total acquisition-window duration, i.e. what Receiver2() actually
    # needs as its 'duration' argument (NOT the per-point dwell -- see
    # changelog item (i), this was the compile-breaking bug in v2.0).
    ReceiverTime = DW*(points+1)

    times = np.arange(0, points*DW, DW) / 1.0e6

    # Duration of the refocusing element used below (composite 90-270,
    # via ninety270()): TXEnableTime + 4*P90. Used consistently in every
    # surrounding wait so the echo stays centred on TAU regardless of P90.
    RefocusPulseWidth = P.P90*4 + 4 + P.TXEnableTime

    def jcamp_meta():
        global BLP
        if BLP == 1:
            me_mod = 4
            jc_blp = -2*int(round((((ReceiverFilter.dead_time/2.)+P.Dead1)/ReceiverFilter.dwell),0))
        else:
            me_mod = 0
            jc_blp = 0
        jc_data = ["jc_sf={0}".format(Frequency),
                "jc_sf_txppm={0}".format(Frequency+(P.FrequencyBaseX*P.TxPPMX*1.0e-6)),
                "ME_mod={0}".format(me_mod),
                "jc_blp={0}".format(jc_blp),
                "jc_ns=1"
                    ]
        return jc_data

    comms.log("Sequence Time: {0}".format(time_calculation(Parameters)))
    seqAcqu = CallBack1D(Parameters, comms, ReceiverFilter, jcamp_meta())

    def RecvCallback(acqData, scan):
        seqAcqu.process_data(scan, acqData)

    # ---- Echo layout, guards and NP advice (once, outside the scan loop) --
    # echo_layout() puts the read plateau and the acquisition window on the
    # computed spin echo; check_echo_layout() stops the run with a clear
    # message if TAU is too short for that; report_acquisition_advice() logs
    # the recommended NP for the current D71/D70/Filter. This replaces
    # LWG_1D-Image-Echo_X's plateau-vs-window warning.
    L = echo_layout(P, ReceiverFilter, points)
    check_echo_layout(P, L, ReceiverFilter, comms)
    report_acquisition_advice(P, L, ReceiverFilter, points, comms)

    with sequential:

        # Mains-lock trigger, if enabled -- must come before the first pulse
        # event (manual 3.7.19). OFF by default; see mains_lock_trigger().
        mains_lock_trigger(P, comms)

        Transmit2SelectPort(1,1)
        Transmit2LPEnable(1,0)
        Delay(10000) # This is required for changing the relay state from tune mode
        Transmit2SetScale(5, P.TXAmplitude)

        Receiver2Preamp(128, P.ReceiverAttenuation)
        Receiver2Filter(200, ReceiverFilter)

        # Gradient Setup -- the ONLY place FPX/FPY/FPZ scale the gradients
        GradientMatrix(200,Matrix.T)

        Phases.Reset()

    # ---- Duty-cycle warnings (computed once, outside the scan loop) ------
    rf_on_time = (P.P90 + P.TXEnableTime) + (RefocusPulseWidth)
    grad_on_time = (P.PreGrad + 2*P.RampTime + P.GradientOnTime + P.GradSettle
                    + P.PreGrad + 2*P.RampTime + L['plateau'] + P.GradSettle)
    # ---- Probe/gradient-calibration report (once, outside the scan loop) -
    report_probe_gradient(P, comms)

    estimate_duty_cycles(P, rf_on_time, grad_on_time, comms)

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):

            if seqScans == P.DS:
                Phases.Reset()

            ph = Phases.Incd()

            Receiver2FilterFlush(200, ReceiverFilter)
            # RD
            Delay(P.RecycleDelay-9.0e4)

            with parallel:
                with sequential:
                    # Gradient branch. Waits come from echo_layout() (L),
                    # whose times are measured from the start of this
                    # parallel block, so the read lobe is placed on the
                    # computed spin echo instead of being chained off TAU.
                    # 90 delay -- the excitation block's width, as before
                    Delay(L['enc_call'])
                    # Encode Gradient -- unchanged
                    apply_gradient(P.Axis, P.GradientOnTime, P.RampTime, P.G1, P.GradSettle, P.PreGrad)
                    # Wait for the read lobe
                    safe_delay(L['read_call'] - L['enc_end'],
                               "gradient wait to read lobe", comms)
                    # Read Gradient: plateau 2*D71 + D70 centred on the echo
                    apply_gradient(P.Axis, L['plateau'], P.RampTime, P.G1, P.GradSettle, P.PreGrad)
                with sequential:
                    # P1
                    pulse(P.P90, ph["PH1"], P.TXEnableTime)
                    # TAU -- unchanged
                    safe_delay(L['ref_start'] - L['exc_w'],
                               "RF first-TAU wait", comms)
                    # P2
                    ninety270(P.P90, ph["PH2"], ph["PH3"], P.TXEnableTime)
                    # Wait so that point NP/2 lands on the spin echo
                    safe_delay(L['rx_prep'] - L['ref_end'],
                               "RF wait to acquisition", comms)
                    # ACQU
                    Channel2SetBasePhase(P.TXEnableTime,0)
                    Receiver2Phase(P.TXEnableTime, ph["PHRX"])
                    # Dead1 is no longer waited out here: check_echo_layout()
                    # has already made sure the first point is at least Dead1
                    # after the refocusing pulse.
                    # ReceiverFilter.dead_time: digital-filter settling time,
                    # as in LWG_1D-Image-Echo_X.
                    Delay(ReceiverFilter.dead_time)
                    Receiver2(ReceiverTime, points)

        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX1.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX1.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))
        comms.log("Encode Time %s" % (P.GradientOnTime))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. CM  - 05/08/20 - Initial Version for X-Pulse
# 2. AS  - 25/05/21 - "Preview" instruction added
# 3. RJB - 01/10/21 - Updated List of Basic Parameters
# 4. AS  - 22/12/21 - Updated to run RD>=0.1s
# 5. RJB - 27/02/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
# 6. LWG - 10/03/26 - Updated with consolidated functions for gradients, pulses, and phases.
# 7. LWG - 17/03/26 - Updated to a 1D profile experiment using a 90-tau-90-270-acq sequence.
# 8. LWG - ??/??/26 - "This version I will change the timing according to my older sequence"
#                      (-> LWG_diffprof_2_H.py, confirmed to compile on this X-Pulse).
# 9. Claude - 04/08/26 (v2.0, SUPERSEDED) - Rebuilt around timing derived from
#      NP*Filter (matching the official 1D-profile-{x,y,z}_H.py algebra).
#      Reported as not compiling -- most likely cause identified below (i).
#      Kept for reference in git history/chat, not carried forward here.
# 10. Claude - 04/08/26 (v3.0, THIS VERSION) - Rebuilt starting from
#      LWG_diffprof_2_H.py (your confirmed-working sequence) instead, making
#      only small, additive changes on top of it:
#      a) GRADIENT DOUBLE-SCALING: LWG_diffprof_2_H.py computes
#         'gradscaler' (= FPX/FPY/FPZ depending on GradAxis) and passes
#         'P.G1*gradscaler' as the gradient amplitude into apply_gradient(),
#         while GradientMatrix() (built from the same FPX/FPY/FPZ) ALSO
#         scales that amplitude again in hardware. With the shipped
#         defaults (FPX=FPY=FPZ=1.0) this is invisible, but once you
#         calibrate FPZ to a real value (e.g. ~0.17-0.34, see the
#         'optimised parameters' table in your imaging docs) the true
#         current becomes G1*FPZ^2 instead of G1*FPZ. Removed the
#         '*gradscaler' multiply; G1 is now the sole logical gradient
#         knob and FPX/FPY/FPZ calibration is applied exactly once, by
#         GradientMatrix(). (This is the same class of bug patched
#         separately in the vendor's 1D-profile-z_H.py, where the
#         SlewRate calculation was hard-coded to FPX instead of FPZ.)
#      b) READ-GRADIENT COVERAGE CHECK: GradientOnTime (D71) and RampTime
#         (D70) are free parameters, independent of NP/Filter, so nothing
#         stops you from setting an acquisition window (NP*dwell) longer
#         than the readout gradient's flat plateau -- part of the FID would
#         then be sampled with the gradient off/ramping (truncation/
#         'leakage'). Added a comms.log WARNING (not a hard stop, since
#         these are legitimately independent, user-tunable parameters) that
#         compares the two and tells you which parameter to change.
#      c) GUARD RAILS: wrapped every TAU/PreGrad/RampTime-derived Delay()
#         in safe_delay(), which raises a clear, specific error (naming the
#         exact wait) instead of a silent/confusing failure if TAU is too
#         short for your PreGrad/GradientOnTime/RampTime combination.
#      d) DUTY-CYCLE WARNINGS: added estimate_duty_cycles(), logging
#         estimated RF and per-axis gradient duty cycle and warning if they
#         exceed MaxRFDuty/MaxGradDuty (new parameters, conservative
#         user-adjustable placeholders -- no public duty-cycle spec for the
#         X-Pulse 60 MHz RF/gradient amplifiers was available when this was
#         written; confirm real limits with Oxford Instruments).
#      e) Everything else (Parameters defaults, apply_gradient()'s pre_grad
#         argument, pulse()'s Channel2SetBasePhase(1,...), the composite
#         90-270 refocusing pulse and its RefocusPulseWidth-based timing,
#         Receiver2(ReceiverTime, points), PhasesManager spelling) is
#         unchanged from LWG_diffprof_2_H.py.
#      f) SUSPECTED (BUT NOT THE ACTUAL) ROOT CAUSE OF THE v2.0 COMPILE
#         FAILURE: v2.0 called Receiver2(DW, points) -- DW being the
#         per-point dwell, not the total acquisition duration -- which is
#         still fixed here (see Receiver2(ReceiverTime, points) below), but
#         turned out not to be why v2.0 failed to compile; see (g).
#      g) ACTUAL ROOT CAUSE OF THE COMPILE FAILURE: the file had plain
#         Unix LF line endings. The X-Pulse pulse-sequence compiler only
#         accepts Windows CRLF line endings (confirmed: every vendor/
#         working .py in 'Default pps' and your own LWG_diffprof_2_H.py use
#         CRLF; the broken v1.0/v2.0 files used LF). This file is saved
#         with CRLF endings -- if you ever re-save it from an editor that
#         defaults to LF, convert back to CRLF before loading it.
#      h) DEAD TIME: previously only Dead1 (probe ring-down) was waited out
#         before Receiver2(). Added an explicit Delay(ReceiverFilter.dead_time)
#         (the digital filter's own settling time, which depends on the
#         Filter/bandwidth parameter) immediately before Receiver2(), so
#         Receiver2() only starts once BOTH the probe ring-down AND the
#         filter's settling transient are over -- otherwise the first part
#         of the 'signal' acquired is filter transient, not the NMR signal.
#         This time is reserved out of (not added on top of) the preceding
#         TAU wait, so the RF branch's total duration -- and therefore its
#         sync with the gradient branch -- is unchanged.
# 11. Claude - 04/08/26 - MAINS LOCK: added UseMainsLock/MainsLockChannel
#      parameters and mains_lock_trigger(), called at the very start of the
#      first 'with sequential:' block. Defaults to OFF (UseMainsLock=0) for
#      this and every other sequence in the imaging family, per your
#      instruction -- see mains_lock_trigger() docstring for the reasoning
#      (mains triggering adds a non-deterministic pre-scan delay that works
#      against reproducible gradient-echo timing). The manual doesn't list
#      an X-Pulse row for the mains-lock trigger channel (only MQC+/MQR), so
#      MainsLockChannel is left as a Parameter, not hard-coded -- confirm
#      the right channel before ever setting UseMainsLock=1.
# 12. Claude - 06/08/26 - PROBE SELECTOR: added a Probe Parameter ('HFX'
#      default, or 'LOWGAMMA') plus MAXGRAD_TABLE/report_probe_gradient(),
#      since there is no way to detect which probe is fitted from software.
#      report_probe_gradient() logs the selected probe's max gradient
#      strength (G/cm) for the current GradAxis once per run, and -- because
#      Probe is a Parameter -- it is auto-recorded in the resulting JCAMP
#      file's SpinFlow block, so leonmr/xpulse_imaging.py can convert the
#      acquired Hz axis to mm without the operator re-entering which probe
#      was used. MAXGRAD_TABLE currently has real calibration numbers for
#      'HFX' (x=11.879, y=11.978, z=57.915 G/cm, measured/averaged) and
#      placeholder None entries for 'LOWGAMMA' (not yet calibrated) -- keep
#      this table in sync with leonmr/xpulse_imaging.py's own
#      GRADIENT_CALIBRATION dict if either is updated.
# 13. Claude - 10/08/26 - FIXED time_calculation(): mirrors
#     LWG_1D-Image-Echo_H.py's identical fix -- the reported 'Sequence
#     Time' was a bare P.P90*5 + P.Tau*2 + points*DW guess that omitted
#     RecycleDelay (RD, by far the dominant term) AND every gradient
#     timing parameter entirely. Rewrote to derive the actual per-scan
#     time from run()'s real structure (MAX of the gradient/RF parallel
#     branches, each summed term for term, + RD + Receiver2FilterFlush).
#     Verified via the mock harness against LWG_1D-Image-Echo_H.py's
#     result at matching default Parameters (2091462.96us, identical).
#
# 14. Claude - 18/08/26 - Added a ProbeList Parameter ("HFX,Low Gamma")
#    paired with Probe (same convention as an existing GradAxis/
#    GradAxisList pairing elsewhere in this repo, e.g.
#    LWG_CPMG-Image-Echo_H.py) -- this is how this framework exposes a
#    real dropdown (a Parameter plus a comma-separated "...List"
#    companion), not a distinct enum ParameterType. Probe's description
#    now reads "Low Gamma" (matching your wording) instead of "LOWGAMMA"
#    -- report_probe_gradient()'s existing normalization (strip spaces/
#    hyphens, uppercase) already maps that to the unchanged MAXGRAD_TABLE
#    key "LOWGAMMA", so no table changes were needed. Purely a Parameter-
#    panel change -- no effect on timing/hardware calls.
#
# 15. Claude - 18/08/26 - Added Probe and Dead1 to sequence_basic() at
#    your request, so both already-existing Parameters show up in
#    SpinFlow's quick "basic parameters" panel rather than requiring the
#    full parameter list to find/set them. No change to the Parameters
#    themselves or to timing/hardware calls.
# 16. Claude - 15/09/26 - LOW GAMMA CALIBRATION SURFACED TO THE OPERATOR.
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
# 17. Claude - 03/12/26 - X-CHANNEL FREQUENCY SHORT CODES. SF/O1/TxPPM
#    renamed to SFX/O1X/TxPPMX (attributes FrequencyBaseX/FrequencyOffsetX/
#    TxPPMX), the spelling every vendor _X sequence uses (FID_X, CPMG_X,
#    PGSE_X, PFGSTE_X, ...) and LWG_PFGSTE_X/LWG_DPFGSTE_X already use.
#    SpinFlow fills these system parameters from the observe nucleus's own
#    setup; SF/O1/TxPPM are the 1H channel's codes, so the X base frequency
#    and calibrated X offset were never picked up automatically here. The
#    frequency formula and all timing are unchanged. A .par saved under the
#    old codes will not carry SF/O1 across -- check SFX/O1X on first load.
#
#
# ---- Copied 03/12/2026 to LWG_1D-Image-Echo-Centred_X.py; entries below apply to the copy ----
#
# 18. Claude - 03/12/26 - v1.0 of LWG_1D-Image-Echo-Centred_X.py, copied from
#     LWG_1D-Image-Echo_X.py v3.5 (left untouched). Timing traced with
#     tools/pp_visualizer.py showed the gradient echo 1288 us after the spin
#     echo, the receiver opening 229.5 us after it, and 79% of a default
#     window (NP 1024, 10 us dwell) sampled off the 2.2 ms read plateau.
#     Changes, all driven by the new echo_layout():
#     a) Read lobe plateau is 2*D71 + D70 (was 2*D71 + 2*D70), centred on
#        the spin echo, so k=0 falls on the echo.
#     b) Receiver opens so point NP/2 is on the echo, with the vendor's
#        group_delay convention. Dead1 is a guard, not a delay.
#     c) check_echo_layout() stops the run with a named cause if TAU is too
#        short; report_acquisition_advice() logs RECOMMENDED NP and warns
#        about off-plateau points (replaces the plateau-vs-window warning).
#     d) time_calculation() takes its branch lengths from echo_layout().
#     e) Gradient duty estimate uses the new read plateau.
#     f) NP defaults to 210 (RECOMMENDED NP at the default D71/D70/Filter),
#        was 1024. Vendor sequences use non-power-of-two NP (257, 8096),
#        so 210 should be accepted; use 128, or 256 with D71 >= 1230, if
#        you prefer a power of two.
#     Verified in the mock harness: spin echo, gradient echo, point NP/2
#     and read-plateau centre coincide (to 0.01 us) for several
#     TAU/D71/D70/NP/Filter/P90 settings, and the traced scan differs from
#     time_calculation() only by the fixed one-off set-up block.
#     Not yet run on the instrument.
#
# -----------------------------------------------------------------------------
