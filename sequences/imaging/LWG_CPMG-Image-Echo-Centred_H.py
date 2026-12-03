#-------------------------------------------------------------------------------
# Name:        LWG_CPMG-Image-Echo-Centred_H.py
# Purpose:     Copy of LWG_CPMG-Image-Echo_H.py (v2.2) with exact CPMG pulse
#              spacing, the final echo's read gradient and acquisition
#              window both centred on that echo, and a recommended NP so
#              the window does not run off the read plateau. NECH
#              refocusing pulses per scan, only the last one imaged; run as
#              a quasi-2D sweep of NECH. 1H/19F channel.
#
# Author:      Claude for L. Gordon (DTU), copied from LWG_CPMG-Image-Echo_H.py
# Created:     03/12/2026
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:     1.0
# status: draft
#
# Basis:       LWG_CPMG-Image-Echo_H.py v2.2, which is left untouched. Read its
#              header ("BEFORE YOU RUN THIS") first: everything there
#              still applies, except the final-echo timing described
#              below. The phase cycle, the gap formulas, the Parameters
#              block (bar Sequence, the NP default, D71's and Dead1's
#              descriptions) and the non-timing helpers are unchanged.
#
# Design notes -- why this copy exists. Traced 03/12/2026 with
# tools/pp_visualizer.py at the shipped defaults (Filter 100000 = 10 us
# dwell, NP 1024, NECH 8, TAU 3000, D71 1000, D70 100):
#   - pulse() used a 1 us phase-set where the vendor CPMG_H.py uses 10 us,
#     but kept CPMG_H.py's gap formulas, which subtract 12 us for that
#     block. Every refocusing pulse therefore fired 9 us early (spacings
#     TAU-9 and 2*TAU-9; at NECH 8 the imaged echo came 72 us early). The
#     same bug was fixed in LWG_CPMG_H/X and LWG_Hahn-Echo_H/X on
#     03/12/2026.
#   - The final read lobe only reaches its plateau after the spin echo, so
#     the gradient echo (k=0) is 1160 us after the spin echo.
#   - The receiver opens 241 us after the spin echo, so k=0 lands at 9% of
#     the window instead of the centre.
#   - The window is NP x dwell = 10.24 ms but the read plateau is only
#     2*D71 + 2*D70 = 2.2 ms: 80% of the points are sampled with the read
#     gradient ramping or off. They add noise and unencoded signal to the
#     profile, not resolution.
#   - The description promises a "diffusion-compensated gradient readout",
#     but the final dephase lobe starts just after the last refocusing
#     pulse and the read lobe ~TAU later: b = 61 s/mm^2 at the defaults
#     (G1 = FPZ = 1, HFX z), 264 s/mm^2 at TAU 10 ms.
#
# What this copy does instead. All times come from echo_layout(), which
# run() and time_calculation() both use:
#   - pulse() is CPMG_H.py's block exactly (10 us phase-set), so the
#     refocusing pulses sit at TAU, 3*TAU, 5*TAU... after the 90's centre
#     and the imaged echo is at exactly 2*NECH*TAU. The logged TE and the
#     JCAMP ImagedEchoTEus are now that value (they were the scan's
#     pulse-plus-acquisition length).
#   - Dephase lobe: -G1 for D71, back-to-back with the read lobe (gap
#     D73 + D75 + 2 us), as in
#     LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py. b = 30 s/mm^2 at
#     the defaults, independent of TAU and NECH.
#   - Read lobe: plateau 2*D71 + D70, centred on the echo. It cancels the
#     dephase area G1*(D71 + D70) at its plateau centre, so the gradient
#     echo (k=0) IS the spin echo.
#   - Receiver: point NP/2 sits on the echo. Receiver1 opens group_delay
#     late, the same convention CPMG_H.py uses for its own acquisition
#     (which starts at the echo rather than centring on it). This settles
#     the original header's "WHY THE FINAL ECHO DOESN'T REUSE CPMG_H.py's
#     OWN PRE-ACQUISITION FORMULA": both now refer to the computed echo.
#   - Dead1 is now a guard, not a delay: the run stops with a clear error if
#     the first point would fall within Dead1 of the final refocusing
#     pulse. With TAU 3000 that allows NP up to 576 at 10 us dwell.
#   - NP advice: every run logs RECOMMENDED NP (the largest even NP with
#     NP x dwell <= read plateau) and warns, with the count of off-plateau
#     points, if NP is larger. To keep a larger NP instead, lengthen the
#     plateau: D71 >= (NP x dwell - D70)/2. NP defaults to 210, the
#     recommended value at the default D71/D70/Filter (was 1024, which
#     does not fit a centred window at TAU 3000).
#
# Diffusion weighting: only the final echo carries gradients, so the
# imaging b is the same for every NECH, in v2.2 (61 s/mm^2 at TAU
# 3 ms) and here (30 s/mm^2). In a NECH sweep it scales every profile
# equally and does not bias T2; the gain here is signal (a 7% loss for
# free water at G1 = 1, was 13%) and a b that stays put if TAU changes.
# Diffusion through background gradients during the train is separate,
# as in any CPMG. The eddy-current trade-off of back-to-back lobes is
# described in LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py.
#
# Not corrected: gradient-amplifier delay and eddy currents.
#
# NOTE ON FILE ENCODING: CRLF line endings are required by the X-Pulse
# compiler (see LWG_1D-Image-Echo_H.py changelog item 10g).
#
# Changes/Modifications: At end of file. Entries 1-5 are the
# original's history; this copy starts at entry 6.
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
#   Callback to handle one-dimensional sequences. Each scan returns exactly
#   ReceiverPoints samples (the FINAL echo only) -- same shape/semantics as
#   every other sequence in this repo, NOT NECH*ReceiverPoints (see "WHAT
#   CHANGED IN v2.0" -- unlike v1.0, this version images only one echo per
#   scan, so no multi-echo reshaping is needed here).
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
            self.comms.log("seqTime LWG_CPMG-Image-Echo-Centred_H Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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


def _lobe_elapsed(P, delta):
    """Elapsed time of a single apply_gradient() lobe call with plateau
    duration 'delta' -- see LWG_1D-Image-Echo-GradAfterRefocus_H.py."""
    return P.PreGrad + 2.0*P.RampTime + delta + P.GradSettle


def _first_gap(P):
    """Delay between P1 (excitation) and the first refocusing pulse.
    Verbatim from CPMG_H.py."""
    return P.Tau - P.TXEnableTime - ((P.P90+P.P180)/2.0) - 12.0


def _subsequent_gap(P):
    """Delay between one refocusing pulse and the next. Verbatim from
    CPMG_H.py."""
    return 2.0*P.Tau - P.TXEnableTime - P.P180 - 12.0


def time_calculation(P):
    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    points = P.ReceiverPoints

    # Every event time comes from echo_layout(), the same function run()
    # uses, so this estimate follows the real timing. The 'with parallel:'
    # block lasts as long as its longer branch (gradient or RF).
    L = echo_layout(P, ReceiverFilter, points)

    # Receiver1FilterFlush's 200 us is the only fixed cost outside the
    # parallel block (RD is split 9e4 us inside / the rest outside the
    # main block, which sums back to RD).
    t_scanTime = P.RecycleDelay + 200.0 + max(L['grad_end'], L['rf_end'])
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():

    seq_desc = ("Multi-echo (CPMG) 1D MRI / image-echo sequence on the "
                "{H/F} channel. Applies NECH refocusing pulses per scan "
                "(blind-pulse loop timed exactly per the vendor's own "
                "CPMG_H.py) and images only the LAST one, with "
                "back-to-back dephase and read lobes and the readout "
                "gradient and acquisition window both centred on that "
                "echo (recommended NP logged). Run as a "
                "quasi-2D sweep of NECH to build a T2(x) decay curve with "
                "short, fixed echo spacing. DRAFT, not yet run on "
                "hardware -- see file header before use.")

    return seq_desc

def sequence_basic():

    basic = "NS,RD,NP,Filter,TAU,NECH,D70,D73,D71,D75,G1,GradAxis,Probe,Dead1"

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
    in run() below, NOT here."""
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
    """Apply a hard pulse of given length and phase -- the vendor's
    CPMG_H.py pulse block exactly, INCLUDING its 10 us phase-set. The gap
    formulas subtract 12 us = SetBasePhase(10) + BlankingOn(1) +
    BlankingOff(1); with the 1 us phase-set in LWG_CPMG-Image-Echo_H.py every
    refocusing pulse fired 9 us early. Keep this at 10."""
    Channel1SetBasePhase(10, phase)
    Transmit1BlankingOn(1)
    Delay(txenabletime)
    Transmit1(length)
    Transmit1BlankingOff(1)


def safe_delay(value, label, comms):
    """Delay() wrapper for every timing-formula-derived (as opposed to
    fixed) delay in the sequence. Raises a clear, specific error (naming
    the exact wait) instead of a silent/confusing failure if the formula
    goes negative."""
    if value < 0:
        msg = ("FATAL TIMING ERROR computing '{0}': delay would be {1:.2f} us "
               "(negative). Increase TAU and/or PreGrad, or decrease "
               "GradientOnTime/RampTime/GradSettle, then retry.").format(label, value)
        comms.log(msg)
        raise ValueError(msg)
    Delay(value)


def mains_lock_trigger(P, comms):
    """Optionally emit a mains-line trigger before the first pulse event.
    OFF by default (UseMainsLock=0) -- see LWG_1D-Image-Echo_H.py for full
    reasoning (mains triggering adds a non-deterministic pre-scan delay
    that works against reproducible gradient-echo timing)."""
    if int(P.UseMainsLock) == 0:
        return
    triggers = {1: ExternalTrigger1, 2: ExternalTrigger2, 3: ExternalTrigger3}
    ch = int(P.MainsLockChannel)
    if ch not in triggers:
        comms.log("WARNING: MainsLockChannel={0} is not 1, 2, or 3 -- mains "
                  "lock trigger skipped.".format(ch))
        return
    triggers[ch]()


def estimate_duty_cycles(P, comms):
    """Log estimated RF and gradient duty cycles for this scan and warn if
    they exceed MaxRFDuty/MaxGradDuty.

    UNLIKE v1.0: RF duty cycle scales with NECH (P90 once + P180 x NECH,
    every refocusing pulse transmits regardless of whether it's imaged).
    Gradient duty cycle does NOT scale with NECH -- only the final,
    imaged echo ever drives the gradient coil, exactly one dephase +
    readout lobe pair per scan regardless of how many blind pulses
    preceded it.

    MaxRFDuty/MaxGradDuty are the SAME conservative, NOT vendor-confirmed
    placeholders used throughout this repo -- confirm real limits with
    Oxford Instruments, especially for large NECH.
    """
    TR = float(P.RecycleDelay)
    N = int(P.EchoNumber)
    rf_on_time = P.P90 + N*P.P180
    grad_on_time = P.GradientOnTime + (P.GradientOnTime*2 + P.RampTime)   # read plateau 2*D71 + D70

    rf_duty = rf_on_time / TR
    grad_duty = grad_on_time / TR

    comms.log("Estimated duty cycle (NECH={0}) -- RF: {1:.3%} (limit {2:.1%}), "
              "Gradient [{3}-axis, final echo only]: {4:.3%} (limit {5:.1%})".format(
              N, rf_duty, P.MaxRFDuty, P.Axis, grad_duty, P.MaxGradDuty))

    if rf_duty > P.MaxRFDuty:
        comms.log("WARNING: estimated RF duty cycle {0:.2%} (P90 + {1} x P180) exceeds "
                  "MaxRFDuty ({2:.2%}). Consider a longer RD, fewer echoes, or shorter "
                  "pulses/TXEnable, or confirm with Oxford Instruments that this is "
                  "within the transmitter's rated duty cycle before running unattended."
                  .format(rf_duty, N, P.MaxRFDuty))
    if grad_duty > P.MaxGradDuty:
        comms.log("WARNING: estimated gradient duty cycle {0:.2%} on the {1}-axis coil "
                  "exceeds MaxGradDuty ({2:.2%}). Consider a longer RD or shorter "
                  "GradientOnTime, or confirm the rated duty cycle for the X-Pulse "
                  "gradient amplifier/coil with Oxford Instruments."
                  .format(grad_duty, P.Axis, P.MaxGradDuty))


# Per-axis max gradient strength (G/cm). Kept in sync with
# LWG_1D-Image-Echo_H.py / leonmr/xpulse_imaging.py's own tables.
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
    and gradient axis -- see LWG_1D-Image-Echo_H.py for full rationale."""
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
    """Event times for one scan, in us from the start of P1's pulse()
    block (the first RF event after RD). run() and time_calculation() both
    use this, so the logged sequence time and the real timing cannot drift
    apart. run()'s 'with parallel:' block (final gap, final refocusing
    pulse, gradients, acquisition) starts at L['par_start'].

    pulse() is CPMG_H.py's block, 10 + 1 + TXEnable + width + 1 us, which
    is what _first_gap()/_subsequent_gap() assume; apply_gradient() is
    summed in apply_gradient_elapsed(). Re-derive if either changes."""
    L = {}
    N = int(P.EchoNumber)
    over = 12 + P.TXEnableTime     # pulse() block minus the pulse itself
    lead = 11 + P.TXEnableTime     # RF starts after SetBasePhase 10 + BlankingOn 1 + TXEnable
    L['exc_w'] = over + P.P90
    L['c_exc'] = lead + P.P90/2.0  # centre of P1
    centres = [L['c_exc']]
    t = L['exc_w']
    for k in range(N):
        gap = _first_gap(P) if k == 0 else _subsequent_gap(P)
        if k == N - 1:
            L['par_start'] = t     # the parallel block opens with the final gap
            L['final_gap'] = gap
        t += gap
        if k == N - 1:
            L['ref_start'] = t
        centres.append(t + lead + P.P180/2.0)
        t += over + P.P180
    L['ref_end'] = t
    L['c_ref'] = centres[-1]
    # Echo of the last refocusing pulse: each echo is the previous one
    # mirrored about the next refocusing centre. With this pulse() and the
    # gap formulas it is exactly c_exc + 2*NECH*TAU.
    echo = centres[0]
    for c in centres[1:]:
        echo = 2*c - echo
    L['echo'] = echo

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
    # Data leave the digital filter group_delay late, so Receiver1 opens
    # group_delay after the real time of the first sample (the vendor
    # CPMG_H.py convention: its receiver opens at echo + group_delay).
    DW = ReceiverFilter.dwell
    L['first_sample'] = L['echo'] - (points//2)*DW
    L['rx'] = L['first_sample'] + ReceiverFilter.group_delay
    # Channel1SetBasePhase(TXEn) + Receiver1Phase(TXEn) + Delay(dead_time)
    # run just before Receiver1.
    L['rx_prep'] = L['rx'] - 2*P.TXEnableTime - ReceiverFilter.dead_time
    L['rf_end'] = L['rx'] + DW*(points+1)

    # ---- Dephase lobe: -G1 for D71, back-to-back with the read lobe ----
    # Placed last because it hangs off the read lobe: its apply_gradient()
    # ends exactly where the read lobe's begins, so the only gradient-free
    # time between them is D73 (GradSettle) + D75 (PreGrad) + 2 us of slew.
    # With no refocusing pulse between the lobes, k is away from zero only
    # for the length of the pair, which keeps the diffusion weighting small.
    L['enc_end'] = L['read_call']
    L['enc_call'] = L['enc_end'] - apply_gradient_elapsed(P, P.GradientOnTime)
    L['enc_limit_key'] = 'read_call'
    L['enc_limit_name'] = "the start of the read lobe"
    return L

def check_echo_layout(P, L, ReceiverFilter, comms):
    """Stop the run, naming the cause and the fix, if TAU is too short for
    the centred layout. Same purpose as safe_delay(), with a clearer
    message."""
    DW = ReceiverFilter.dwell
    problems = []
    enc_limit = L[L['enc_limit_key']]
    if L['enc_end'] > enc_limit:
        problems.append("dephase lobe overruns {0} by {1:.1f} us -- increase "
                        "TAU or shorten D71/D70/D73/D75"
                        .format(L['enc_limit_name'], L['enc_end'] - enc_limit))
    # The read lobe (including its PreGrad lead-in) must not start before
    # the refocusing pulse has ended.
    if L['read_call'] < L['ref_end']:
        problems.append("read lobe would start {0:.1f} us before the "
                        "refocusing pulse ends -- increase TAU or shorten "
                        "D71/D70/D75"
                        .format(L['ref_end'] - L['read_call']))
    # The dephase lobe (including its PreGrad lead-in) is the first gradient
    # event after the final refocusing pulse, so it must not start before that
    # pulse has ended.
    if L['enc_call'] < L['ref_end']:
        problems.append("dephase lobe would start {0:.1f} us before the "
                        "final refocusing pulse ends -- increase TAU or shorten "
                        "D71/D70/D73/D75"
                        .format(L['ref_end'] - L['enc_call']))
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
    Sequence = Parameter("Sequence", "LWG_CPMG-Image-Echo-Centred_H", ParameterTypes.String, "Sequence Name")

    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")

    # 210 = RECOMMENDED NP at the default D71/D70/Filter (2100 us read
    # plateau / 10 us dwell); the log gives it for your settings.
    ReceiverPoints = Parameter("NP", 210, ParameterTypes.Int32, "Acquisition Points -- RECOMMENDED NP is logged each run")
    ReceiverAttenuation = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]")
    Filter = Parameter("Filter", "100000", ParameterTypes.String, "f2 Spectral Window [Hz]")

    # Scans
    NumScans = Parameter("NS", 4, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 0, ParameterTypes.Int32,"Dummy Scans")

    # CPMG train -- run as a quasi-2D sweep of NECH, see file header
    EchoNumber = Parameter("NECH", 8, ParameterTypes.Int32, "Refocusing pulses/scan [last one imaged]")

    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100.0, ParameterTypes.Double, "H/F Probe Ringdown [&#956;s] -- min gap, refocus pulse to 1st point")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 500000, ParameterTypes.Int32, "Relaxation Delay [s]",
                              RD, min=100000, max=2000000000)

    # Hard pulses -- P180 (plain 180, not the composite 90-270 used
    # elsewhere in the imaging family) is used for EVERY refocusing pulse,
    # blind or final, per CPMG_H.py's own convention.
    P90 = Parameter("P90", 9.58, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    P180 = Parameter("P180", 19.16, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double,
                            "H/F TX Power [0.0&#8230;1.0]", RFA, min=0.0, max=1.0)

    # Gradients -- FPX/FPY/FPZ are the ONLY place per-axis calibration is
    # applied (via GradientMatrix() in run()); G1 is the single logical
    # gradient-strength knob, used only on the final (imaged) echo.
    G1 = Parameter("G1", 1.0, ParameterTypes.Double, "Gradient Strength [-1.0&#8230;1.0]")
    XGradNorm = Parameter("FPX", 1.0, ParameterTypes.Double, "X Grad Scaler [0.0&#8230;1.0]")
    YGradNorm = Parameter("FPY", 1.0, ParameterTypes.Double, "Y Grad Scaler [0.0&#8230;1.0]")
    ZGradNorm = Parameter("FPZ", 1.0, ParameterTypes.Double, "Z Grad Scaler [0.0&#8230;1.0]")
    Probe = Parameter("Probe", "HFX", ParameterTypes.String, "Probe fitted to magnet [HFX(default, calibrated)/Low Gamma(provisional)]")
    ProbeList = Parameter("ProbeList", "HFX,Low Gamma", ParameterTypes.String, "Probe Options")

    # Sequence specific -- same meaning/units as LWG_1D-Image-Echo-
    # GradAfterRefocus_H.py, applied only to the final echo.
    GradientOnTime = Parameter("D71", 1000.0, ParameterTypes.Double, "Gradient Duration [&#956;s] -- dephase lobe plateau (readout = 2*this+RampTime), final echo only")
    RampTime = Parameter("D70", 100.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s]")
    GradSettle = Parameter("D73", 100.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s] -- both lobes incl. polarity reversal")
    Tau = Parameter("TAU", 3000.0, ParameterTypes.Double, "&#964; Delay [&#956;s] -- half the echo spacing, same convention as CPMG_H.py")
    PreGrad = Parameter("D75", 100.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s]")
    Axis = Parameter("GradAxis", "z", ParameterTypes.String, "Gradient Axis")
    AxisList = Parameter("GradAxisList", "x,y,z,none", ParameterTypes.String, "Gradient Axes")

    UseMainsLock = Parameter("UseMainsLock", 0, ParameterTypes.Int32, "Emit Mains-Lock Trigger Before Sequence [0=Off(default),1=On]")
    MainsLockChannel = Parameter("MainsLockChannel", 2, ParameterTypes.Int32, "Mains-Lock ExternalTrigger Channel [1-3, unconfirmed for X-Pulse]")

    # Duty-cycle guard rails (conservative, user-adjustable placeholders --
    # see estimate_duty_cycles() for how these are computed for this
    # sequence specifically)
    MaxRFDuty = Parameter("MaxRFDuty", 0.05, ParameterTypes.Double, "Max RF Duty Cycle Warning Threshold [0.0&#8230;1.0]")
    MaxGradDuty = Parameter("MaxGradDuty", 0.10, ParameterTypes.Double, "Max Gradient Duty Cycle Warning Threshold [0.0&#8230;1.0]")

    # Phases -- verbatim from CPMG_H.py's own 8-step Meiboom-Gill-style
    # cycle. PH2 (P180) is applied identically to EVERY refocusing pulse
    # within a scan (blind and final alike) -- standard CPMG: constant
    # refocus phase relative to excitation across the whole train.
    PH1 = Parameter("PH1", "0,0,180,180,90,90,270,270", ParameterTypes.String, "H/F 90&#176; Pulse Phase")
    PH2 = Parameter("PH2", "90,270,90,270,0,180,0,180", ParameterTypes.String, "H/F 180&#176; Pulse Phase")
    PHRX = Parameter("PHRX", "0,0,180,180,90,90,270,270", ParameterTypes.String, "Acquisition Phase")

def run(comms):

    P = Parameters
    N = int(P.EchoNumber)
    if N < 1:
        raise ValueError("EchoNumber (NECH) must be >= 1.")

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

    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)

    ReceiverFilter = Filter(P.Filter)
    points = P.ReceiverPoints
    DW = ReceiverFilter.dwell
    ReceiverTime = DW*(points+1)

    # Whole-train layout (see echo_layout()). With pulse() matching
    # CPMG_H.py the imaged echo is exactly 2*NECH*TAU after P1's centre.
    L = echo_layout(P, ReceiverFilter, points)
    total_TE = L['echo'] - L['c_exc']
    comms.log("CPMG-Image-Echo: NECH={0}, imaged echo TE = {1:.1f} us ({2:.3f} ms) "
              "from the centre of P1 (= 2*NECH*TAU).".format(N, total_TE, total_TE/1000.0))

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
                "EchoNumber={0}".format(N),
                "ImagedEchoTEus={0:.3f}".format(total_TE),
                    ]
        return jc_data

    comms.log("Sequence Time: {0}".format(time_calculation(Parameters)))
    seqAcqu = CallBack1D(Parameters, comms, ReceiverFilter, jcamp_meta())

    def RecvCallback(acqData, scan):
        seqAcqu.process_data(scan, acqData)

    # ---- Echo-layout guards and NP advice (once, outside the scan loop) --
    # L was computed above. check_echo_layout() stops the run with a clear
    # message if TAU is too short for the centred final echo;
    # report_acquisition_advice() logs the recommended NP for the current
    # D71/D70/Filter. This replaces LWG_CPMG-Image-Echo_H's plateau-vs-window warning.
    check_echo_layout(P, L, ReceiverFilter, comms)
    report_acquisition_advice(P, L, ReceiverFilter, points, comms)

    with sequential:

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

    report_probe_gradient(P, comms)
    estimate_duty_cycles(P, comms)

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):

            if seqScans == P.DS:
                Phases.Reset()

            ph = Phases.Incd()

            Receiver1FilterFlush(200, ReceiverFilter)
            # RD
            Delay(P.RecycleDelay-9.0e4)

            # ---- P1 excitation ----
            pulse(P.P90, ph["PH1"], P.TXEnableTime)

            # ---- NECH-1 blind refocusing pulses (no gradient, no
            # acquisition) -- single sequential timeline, timed exactly
            # per CPMG_H.py. Skipped entirely when NECH==1 (that single
            # pulse is then the final, imaged one, handled below).
            for echo_idx in range(N-1):
                gap = _first_gap(P) if echo_idx == 0 else _subsequent_gap(P)
                safe_delay(gap, "blind inter-pulse gap, echo {0}".format(echo_idx+1), comms)
                pulse(P.P180, ph["PH2"], P.TXEnableTime)

            # ---- Final refocusing pulse: gradient dephase/readout +
            # acquisition, exactly like LWG_1D-Image-Echo-
            # GradAfterRefocus_H.py's own single echo.
            with parallel:
                with sequential:
                    # Gradient branch. Waits come from echo_layout() (L),
                    # whose times are measured from the start of P1; this
                    # block starts at L['par_start']. Idle through the final
                    # gap and pulse, then dephase (-G1) and read (+G1)
                    # back-to-back.
                    safe_delay(L['enc_call'] - L['par_start'],
                               "gradient wait to dephase lobe", comms)
                    apply_gradient(P.Axis, P.GradientOnTime, P.RampTime, -P.G1, P.GradSettle, P.PreGrad)
                    # Read Gradient: plateau 2*D71 + D70 centred on the echo,
                    # back-to-back with the dephase lobe (gap D73 + D75 + 2 us)
                    apply_gradient(P.Axis, L['plateau'], P.RampTime, P.G1, P.GradSettle, P.PreGrad)
                with sequential:
                    safe_delay(L['final_gap'], "final inter-pulse gap", comms)
                    pulse(P.P180, ph["PH2"], P.TXEnableTime)
                    # Wait so that point NP/2 lands on the spin echo
                    safe_delay(L['rx_prep'] - L['ref_end'],
                               "RF wait to acquisition", comms)
                    # ACQU
                    Channel1SetBasePhase(P.TXEnableTime,0)
                    Receiver1Phase(P.TXEnableTime, ph["PHRX"])
                    # Dead1 is no longer waited out here: check_echo_layout()
                    # has already made sure the first point is at least Dead1
                    # after the refocusing pulse.
                    # ReceiverFilter.dead_time: digital-filter settling time,
                    # as in LWG_CPMG-Image-Echo_H.
                    Delay(ReceiverFilter.dead_time)
                    Receiver1(ReceiverTime, points)

        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))
        comms.log("NECH %s, Encode Time %s" % (N, P.GradientOnTime))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. Claude - 11/08/26 (v1.0, draft, SUPERSEDED) - Initial version. Called
#      Receiver1() NumEchoes times per scan, acquiring every echo from a
#      single excitation. No precedent for this in the repo; not carried
#      forward once a real reference (CPMG_H.py) became available. Kept in
#      git history, not in this file.
# 2. Claude - 11/08/26 (v2.0, draft, THIS VERSION) - Rebuilt around the
#      vendor's own CPMG_H.py (supplied by L. Gordon), which images only
#      the LAST of NECH refocusing pulses per scan and gets the full decay
#      curve from a quasi-2D sweep of NECH across separate scans. NECH-1
#      blind pulses' timing/phase-cycling copied verbatim from CPMG_H.py;
#      final (imaged) echo's gradient geometry and RF timing copied
#      verbatim from LWG_1D-Image-Echo-GradAfterRefocus_H.py -- see "WHAT
#      CHANGED IN v2.0" and "WHY THE FINAL ECHO DOESN'T REUSE CPMG_H.py's
#      OWN PRE-ACQUISITION FORMULA" at the top of this file for why these
#      two references were kept separate rather than blended. Removes
#      v1.0's multi-Receiver1-per-scan assumption and inter-echo branch-
#      padding math entirely -- there is now only one parallel
#      (gradient vs RF) block per scan. STILL NOT RUN ON HARDWARE -- see
#      "BEFORE YOU RUN THIS" at the top of this file.
#
# 3. Claude - 18/08/26 - Added a ProbeList Parameter ("HFX,Low Gamma")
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
# 4. Claude - 18/08/26 - Added Probe and Dead1 to sequence_basic() at
#    your request, so both already-existing Parameters show up in
#    SpinFlow's quick "basic parameters" panel rather than requiring the
#    full parameter list to find/set them. No change to the Parameters
#    themselves or to timing/hardware calls.
# 5. Claude - 15/09/26 - LOW GAMMA CALIBRATION SURFACED TO THE OPERATOR.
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
#
# ---- Copied 03/12/2026 to LWG_CPMG-Image-Echo-Centred_H.py; entries below apply to the copy ----
#
# 6. Claude - 03/12/26 - v1.0 of LWG_CPMG-Image-Echo-Centred_H.py, copied from
#     LWG_CPMG-Image-Echo_H.py v2.2 (left untouched). Timing traced with
#     tools/pp_visualizer.py showed every refocusing pulse 9 us early, the
#     gradient echo 1160 us after the spin echo, the receiver opening
#     241 us after it, k=0 at 9% of the window, and 80% of a default window
#     (NP 1024, 10 us dwell) sampled off the 2.2 ms read plateau; the
#     final dephase and read lobes were ~TAU apart. Changes:
#     a) pulse() uses CPMG_H.py's 10 us phase-set, matching the gap
#        formulas: pulses at TAU, 3*TAU, ... and the echo at 2*NECH*TAU.
#     b) Read lobe plateau is 2*D71 + D70 (was 2*D71 + 2*D70), centred on
#        the final echo, so k=0 falls on the echo. D71's description
#        updated to match.
#     c) Receiver opens so point NP/2 is on the echo, with the vendor's
#        group_delay convention. Dead1 is a guard, not a delay.
#     d) check_echo_layout() stops the run with a named cause if TAU is too
#        short; report_acquisition_advice() logs RECOMMENDED NP and warns
#        about off-plateau points (replaces the plateau-vs-window warning).
#     e) time_calculation(), the logged TE and the JCAMP ImagedEchoTEus
#        come from echo_layout(); TE is now the echo time 2*NECH*TAU.
#     f) Gradient duty estimate uses the new read plateau.
#     g) NP defaults to 210 (RECOMMENDED NP at the default D71/D70/Filter),
#        was 1024, which cannot be centred on the echo at TAU 3000.
#     h) Final dephase and read lobes are back-to-back (gap D73 + D75 +
#        2 us), the low-diffusion readout the description promised:
#        b = 30 s/mm^2 at the defaults (G1 = FPZ = 1, HFX z), independent
#        of TAU and NECH (was 61 at TAU 3 ms, 264 at 10 ms). Minimum TAU
#        is unchanged; the guard now names the dephase lobe.
#     Verified in the mock harness: refocusing centres at exactly TAU +
#     k*2*TAU, and spin echo, gradient echo, point NP/2 and read-plateau
#     centre coincide (to 0.01 us) for NECH 1, 2, 8 and 16 and several
#     TAU/D71/D70/NP/Filter/P90/P180 settings; the traced scan differs from
#     time_calculation() only by the fixed one-off set-up block; b from
#     the traced gradient waveform is 30.0 s/mm^2 for every NECH. Not yet
#     run on the instrument.
#
# -----------------------------------------------------------------------------
