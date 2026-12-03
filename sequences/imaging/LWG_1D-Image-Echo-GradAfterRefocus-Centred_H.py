#-------------------------------------------------------------------------------
# Name:        LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py
# Purpose:     Copy of LWG_1D-Image-Echo-GradAfterRefocus_H.py (v1.3)
#              with the dephase (-G1) and read (+G1) lobes genuinely
#              back-to-back after the refocusing pulse, the read gradient
#              and acquisition window both centred on the spin echo, and a
#              recommended NP so the window does not run off the read
#              plateau. 1H/19F channel. Axis-selectable (x/y/z).
#
# Author:      Claude for L. Gordon (DTU), copied from LWG_1D-Image-Echo-GradAfterRefocus_H.py
# Created:     03/12/2026
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:     1.0 (experimental, like its original)
# status: draft
#
# Basis:       LWG_1D-Image-Echo-GradAfterRefocus_H.py v1.3, which is left untouched. Read its
#              header for why the dephase lobe sits after the 180. The RF
#              branch up to and including the refocusing pulse, the
#              Parameters block (bar Sequence, the NP default and Dead1's
#              description) and every helper are unchanged. Only the lobe
#              timing, the receiver timing and time_calculation() differ.
#
# Design notes -- why this copy exists. Traced 03/12/2026 with
# tools/pp_visualizer.py at the shipped defaults (Filter 100000 = 10 us
# dwell, NP 1024, TAU 10000, D71 1000, D70 100):
#   - The read lobe only reaches its plateau after the spin echo, so the
#     gradient echo (k=0) is 1190 us after the spin echo.
#   - The receiver opens 229.5 us after the spin echo, so k=0 lands at 9%
#     of the window instead of the centre.
#   - The window is NP x dwell = 10.24 ms but the read plateau is only
#     2*D71 + 2*D70 = 2.2 ms: 79% of the points are sampled with the read
#     gradient ramping or off. They add noise and unencoded signal to the
#     profile, not resolution.
#   - The header says the two lobes are back-to-back and the diffusion
#     weighting "greatly reduced". They are not: the dephase lobe starts
#     just after the 180 and the read lobe ~TAU later, so k sits at -kmax
#     for most of the second TAU and b grows with TAU (table below).
#
# What this copy does instead. All times come from echo_layout(), which
# run() and time_calculation() both use:
#   - Spin echo = 2*c180 - c90, from the RF-envelope centres of the 90 and
#     the 90-270 composite. TE is unchanged from v1.3.
#   - Dephase lobe: -G1 for D71, ending where the read lobe's
#     apply_gradient() starts, so the gradient is off between the two
#     lobes only for D73 + D75 + 2 us (202 us at the defaults). There is no
#     gradient between the refocusing pulse and the dephase lobe.
#   - Read lobe: plateau 2*D71 + D70, centred on the spin echo. It cancels
#     the dephase area G1*(D71 + D70) at its plateau centre, so the
#     gradient echo (k=0) IS the spin echo.
#   - Receiver: point NP/2 sits on the echo. Receiver1 opens group_delay
#     late, as in the vendor CPMG_H.py, to allow for the digital
#     filter's group delay.
#   - Dead1 is now a guard, not a delay: the run stops with a clear error if
#     the first point would fall within Dead1 of the refocusing pulse.
#   - NP advice: every run logs RECOMMENDED NP (the largest even NP with
#     NP x dwell <= read plateau) and warns, with the count of off-plateau
#     points, if NP is larger. To keep a larger NP instead, lengthen the
#     plateau: D71 >= (NP x dwell - D70)/2. NP defaults to 210, the
#     recommended value at the default D71/D70/Filter (was 1024).
#
# Diffusion weighting. b = integral of k^2 from the 90 to the echo, from
# the traced gradient waveform (1H, G1 = FPZ = 1 on HFX z = 0.579 T/m,
# other Parameters at their defaults):
#   b [s/mm^2] at                                    TAU 3      10   20 ms
#   LWG_1D-Image-Echo_H.py (lobes straddle the 180)    148     555    1136
#   the original, v1.3 (lobes ~TAU apart)               60     264     554
#   this copy (back-to-back)                            30      30      30
# b no longer depends on TAU. That matters most for a TAU array: in
# v1.3 the extra b per unit TE adds D*db/dTE to the apparent R2, 33 s^-1
# for free water (D = 2.3e-3 mm^2/s at 25 C) at G1 = 1, scaling with G1^2;
# here that term is gone (diffusion through background gradients remains,
# as in any spin echo). The 30 s/mm^2 left also scales with G1^2: about
# 80% comes from the two lobes themselves, 20% from the D73 + D75 gap
# (~0.03 s/mm^2 per us).
#
# Trade-off: the read lobe now follows an opposite-polarity lobe by only
# D73 + D75 + 2 us instead of ~TAU, so eddy currents from that reversal
# could distort the start of the read plateau (v1.3's changelog item
# 1 already flagged this). If the profile looks skewed, lengthen D73: the
# read lobe stays on the echo and the dephase lobe moves earlier. The
# minimum TAU is unchanged, since the pair needs the same room after the
# refocusing pulse wherever the dephase lobe sits.
#
# Not corrected: first-order pulse-timing effects (the 90x-270-x
# composite refocuses ~(2/pi)*P90 after its RF-envelope centre, so the
# B0 / chemical-shift echo sits ~13 us after the gradient echo at
# P90 = 9.58 us), gradient-amplifier delay and eddy currents.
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
            self.comms.log("seqTime LWG_1D-Image-Echo-GradAfterRefocus-Centred_H Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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

    # Receiver1FilterFlush's 200 us is the only fixed cost outside the
    # parallel block (RD is split 9e4 us inside / the rest outside the
    # main block, which sums back to RD).
    t_scanTime = P.RecycleDelay + 200.0 + max(L['grad_end'], L['rf_end'])
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():

    seq_desc = ("1D MRI / image-echo (frequency-encoded profile) sequence on "
                "the {H/F} channel -- GradAfterRefocus variant.\nSpin-echo "
                "(90-TAU-[90-270 composite 180]-TAU-echo) with BOTH the "
                "dephase and readout gradient lobes placed after the "
                "refocusing pulse (bipolar, back-to-back), instead of "
                "splitting them before/after as in LWG_1D-Image-Echo_H.py. "
                "TE (T2 weighting) is unchanged; diffusion weighting is "
                "small and independent of TAU. Readout gradient and "
                "acquisition window both centred on the spin echo "
                "(recommended NP logged). Gradient axis "
                "selectable via GradAxis (x/y/z).")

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
    in run() below, NOT here. gradient_value's SIGN sets the lobe's
    polarity -- this file calls it with -P.G1 for the post-refocus dephase
    lobe and +P.G1 for the readout lobe, unlike v3.1 which only ever uses
    +P.G1 (relying on the refocusing pulse to flip the dephase lobe's
    effective sign instead)."""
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
    Channel1SetBasePhase(1, phase)
    Transmit1BlankingOn(1)
    Delay(txenabletime)
    Transmit1(length)
    Transmit1BlankingOff(1)

def ninety270(length90, phase90, phase270, txenabletime):
    """Composite 90(x)-270(y) refocusing pulse. Total duration is
    TXEnableTime + 4*length90 -- every Delay() around this call in run()
    accounts for that true duration via RefocusPulseWidth."""
    Channel1SetBasePhase(1, phase90)
    Transmit1BlankingOn(1)
    Delay(txenabletime)
    Transmit1(length90)
    Channel1SetBasePhase(1, phase270)
    Transmit1(length90*3)
    Transmit1BlankingOff(1)


def safe_delay(value, label, comms):
    """Delay() wrapper for every timing-formula-derived (as opposed to
    fixed) delay in the sequence. If TAU/GradientOnTime/RampTime/PreGrad
    don't leave enough room, the raw formula would go negative -- which can
    silently desynchronise the read gradient from the acquisition window
    ('leaking' signal/artefacts outside the intended echo) instead of
    failing loudly. This turns that failure mode into a specific,
    immediate error instead.

    NOTE for this variant: the second-TAU wait now has to make room for
    the dephase lobe as well as the readout lobe (v3.1 only had the
    readout lobe there), so this is more likely to go negative than in
    v3.1 for the same TAU/GradientOnTime -- if you hit this on the
    'gradient second-TAU wait (after dephase)' label, increase TAU."""
    if value < 0:
        msg = ("FATAL TIMING ERROR computing '{0}': delay would be {1:.2f} us "
               "(negative). Increase TAU and/or PreGrad, or decrease "
               "GradientOnTime/RampTime/GradSettle, then retry.").format(label, value)
        comms.log(msg)
        raise ValueError(msg)
    Delay(value)


def mains_lock_trigger(P, comms):
    """Optionally emit a mains-line trigger before the first pulse event.
    OFF by default -- see LWG_1D-Image-Echo_H.py's docstring for the full
    rationale (unchanged here)."""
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
    Same conservative-placeholder caveat as v3.1 applies."""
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
    """Event times for one scan, in us from the start of run()'s
    'with parallel:' block. run() and time_calculation() both use this, so
    the logged sequence time and the real timing cannot drift apart.

    Block widths are sums of the duration arguments in pulse(),
    ninety270() and apply_gradient(); re-derive them if those change."""
    L = {}
    # ---- RF branch: identical to LWG_1D-Image-Echo-GradAfterRefocus_H.py v1.3 ----
    L['exc_w'] = P.P90 + P.TXEnableTime + 3              # pulse(): 1+1+TXEn+P90+1
    L['ref_w'] = P.P90*4 + 4 + P.TXEnableTime            # ninety270(): 1+1+TXEn+P90+1+3*P90+1
    L['c_exc'] = 2 + P.TXEnableTime + P.P90/2.0          # centre of the 90
    L['ref_start'] = L['exc_w'] + (P.Tau - L['exc_w']/2.0 - L['ref_w']/2.0)
    L['ref_end'] = L['ref_start'] + L['ref_w']
    # centre of the 90-270 RF envelope (the 1 us phase step sits inside it)
    L['c_ref'] = L['ref_start'] + 2.5 + P.TXEnableTime + 2*P.P90
    L['echo'] = 2*L['c_ref'] - L['c_exc']                # = c_exc + 2*TAU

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
    # event after the refocusing pulse, so it must not start before that
    # pulse has ended.
    if L['enc_call'] < L['ref_end']:
        problems.append("dephase lobe would start {0:.1f} us before the "
                        "refocusing pulse ends -- increase TAU or shorten "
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
    Sequence = Parameter("Sequence", "LWG_1D-Image-Echo-GradAfterRefocus-Centred_H", ParameterTypes.String, "Sequence Name")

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

    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100.0, ParameterTypes.Double, "H/F Probe Ringdown [&#956;s] -- min gap, refocus pulse to 1st point")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 500000, ParameterTypes.Int32, "Relaxation Delay [s]",
                              RD, min=100000, max=2000000000)

    # Hard pulses
    P90 = Parameter("P90", 9.58, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    P180 = Parameter("P180", 19.16, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double,
                            "H/F TX Power [0.0&#8230;1.0]", RFA, min=0.0, max=1.0)

    # Gradients -- FPX/FPY/FPZ are the ONLY place per-axis calibration is
    # applied (via GradientMatrix() in run()); G1 is the single logical
    # gradient-strength knob used for both the dephase and readout lobes.
    G1 = Parameter("G1", 1.0, ParameterTypes.Double, "Gradient Strength [-1.0&#8230;1.0]")
    XGradNorm = Parameter("FPX", 1.0, ParameterTypes.Double, "X Grad Scaler [0.0&#8230;1.0]")
    YGradNorm = Parameter("FPY", 1.0, ParameterTypes.Double, "Y Grad Scaler [0.0&#8230;1.0]")
    ZGradNorm = Parameter("FPZ", 1.0, ParameterTypes.Double, "Z Grad Scaler [0.0&#8230;1.0]")
    Probe = Parameter("Probe", "HFX", ParameterTypes.String, "Probe fitted to magnet [HFX(default, calibrated)/Low Gamma(provisional)]")
    ProbeList = Parameter("ProbeList", "HFX,Low Gamma", ParameterTypes.String, "Probe Options")

    # Sequence specific
    GradientOnTime = Parameter("D71", 1000.0, ParameterTypes.Double, "Gradient Duration [&#956;s] -- dephase lobe plateau (readout = 2*this+2*RampTime)")
    RampTime = Parameter("D70", 100.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s]")
    GradSettle = Parameter("D73", 100.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s] -- used for both lobes incl. polarity reversal")
    Tau = Parameter("TAU", 10000, ParameterTypes.Int32, "Echo Time [&#956;s]")
    PreGrad = Parameter("D75", 100.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s]")
    Axis = Parameter("GradAxis", "z", ParameterTypes.String, "Gradient Axis")
    AxisList = Parameter("GradAxisList", "x,y,z,none", ParameterTypes.String, "Gradient Axes")

    UseMainsLock = Parameter("UseMainsLock", 0, ParameterTypes.Int32, "Emit Mains-Lock Trigger Before Sequence [0=Off(default),1=On]")
    MainsLockChannel = Parameter("MainsLockChannel", 2, ParameterTypes.Int32, "Mains-Lock ExternalTrigger Channel [1-3, unconfirmed for X-Pulse]")

    # Duty-cycle guard rails (conservative, user-adjustable placeholders)
    MaxRFDuty = Parameter("MaxRFDuty", 0.05, ParameterTypes.Double, "Max RF Duty Cycle Warning Threshold [0.0&#8230;1.0]")
    MaxGradDuty = Parameter("MaxGradDuty", 0.10, ParameterTypes.Double, "Max Gradient Duty Cycle Warning Threshold [0.0&#8230;1.0]")

    # Phases
    PH1 = Parameter("PH1", "0,180,90,270,180,0,270,90", ParameterTypes.String, "H/F 180&#176; Pulse Phase")
    PH2 = Parameter("PH2", "0",ParameterTypes.String, "H/F 180&#176; Pulse Phase")
    PH3 = Parameter("PH3", "180",ParameterTypes.String, "H/F 180&#176; Pulse Phase")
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

    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)

    ReceiverFilter = Filter(P.Filter)
    points = P.ReceiverPoints
    DW = ReceiverFilter.dwell

    # Total acquisition-window duration -- Receiver1()'s 'duration' arg.
    ReceiverTime = DW*(points+1)

    times = np.arange(0, points*DW, DW) / 1.0e6

    # Duration of the refocusing element (composite 90-270, via
    # ninety270()): TXEnableTime + 4*P90. Identical to v3.1.
    RefocusPulseWidth = P.P90*4 + 4 + P.TXEnableTime

    # Elapsed time of a single apply_gradient() lobe call, given its own
    # plateau duration 'delta' -- used to keep the gradient-branch timing
    # formulas below self-documenting instead of repeating the same sum.
    def lobe_elapsed(delta):
        return P.PreGrad + 2.0*P.RampTime + delta + P.GradSettle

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
    # LWG_1D-Image-Echo-GradAfterRefocus_H's plateau-vs-window warning.
    L = echo_layout(P, ReceiverFilter, points)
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

    # ---- Duty-cycle warnings (computed once, outside the scan loop) ------
    # Total gradient on-time is the same two lobes as v3.1 (one of duration
    # GradientOnTime, one of 2*GradientOnTime+RampTime here) -- just
    # both now on the post-refocus side.
    rf_on_time = (P.P90 + P.TXEnableTime) + (RefocusPulseWidth)
    grad_on_time = lobe_elapsed(P.GradientOnTime) + lobe_elapsed(L['plateau'])
    estimate_duty_cycles(P, rf_on_time, grad_on_time, comms)

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):

            if seqScans == P.DS:
                Phases.Reset()

            ph = Phases.Incd()

            Receiver1FilterFlush(200, ReceiverFilter)
            # RD
            Delay(P.RecycleDelay-9.0e4)

            with parallel:
                with sequential:
                    # Gradient branch. Waits come from echo_layout() (L),
                    # whose times are measured from the start of this
                    # parallel block, so the read lobe is placed on the
                    # computed spin echo instead of being chained off TAU.
                    # No gradient during the first TAU in this variant,
                    # nor until the dephase lobe is due: it runs straight
                    # into the read lobe.
                    safe_delay(L['enc_call'],
                               "gradient wait to dephase lobe", comms)
                    # Dephase Gradient: -G1 (no 180 left to flip its sign)
                    apply_gradient(P.Axis, P.GradientOnTime, P.RampTime, -P.G1, P.GradSettle, P.PreGrad)
                    # Read Gradient: plateau 2*D71 + D70 centred on the echo,
                    # back-to-back with the dephase lobe (gap D73 + D75 + 2 us)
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
                    Channel1SetBasePhase(P.TXEnableTime,0)
                    Receiver1Phase(P.TXEnableTime, ph["PHRX"])
                    # Dead1 is no longer waited out here: check_echo_layout()
                    # has already made sure the first point is at least Dead1
                    # after the refocusing pulse.
                    # ReceiverFilter.dead_time: digital-filter settling time,
                    # as in LWG_1D-Image-Echo-GradAfterRefocus_H.
                    Delay(ReceiverFilter.dead_time)
                    Receiver1(ReceiverTime, points)

        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))
        comms.log("Dephase/Encode Time %s" % (P.GradientOnTime))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. Claude - 06/08/26 - Branched from LWG_1D-Image-Echo_H.py v3.1 as an
#      experimental A/B test. Only the gradient branch of run() changed:
#      the dephase lobe moved from before the refocusing pulse (same
#      polarity as the readout lobe, relying on the 180 to flip its
#      effective sign) to immediately after it (explicit opposite
#      polarity, back-to-back with the readout lobe). RF branch, Parameters,
#      helper functions, and CallBack1D are otherwise unchanged from v3.1.
#      See the file header for the full T2-vs-diffusion-weighting rationale
#      and the practical timing/duty-cycle trade-offs of the swap.
#      NOT YET VALIDATED ON HARDWARE -- before trusting results
#      quantitatively, confirm (as was done for v3.1) that the profile
#      comes out symmetric, positive after phasing, and centred in the
#      acquisition window, and watch for a new artefact at the dephase/
#      readout polarity-reversal boundary if GradSettle turns out to be
#      too short for your amplifier's eddy-current behaviour there.
# 2. Claude - 10/08/26 - FIXED time_calculation(): the reported 'Sequence
#    Time' was a bare P.P90*5 + P.Tau*2 + points*DW guess that omitted
#    RecycleDelay (RD, by far the dominant term) AND every gradient timing
#    parameter entirely (found while auditing every pp file's
#    time_calculation() after you reported the reported time never
#    reflecting real parameters). Rewrote to derive the actual per-scan
#    time from run()'s real structure: MAX of the gradient/RF parallel
#    branches (RF branch identical to LWG_1D-Image-Echo_H.py's; gradient
#    branch reflects this variant's post-refocus dephase-lobe placement),
#    each summed term for term, + RD + Receiver1FilterFlush. Verified via
#    the mock harness (2091054.96us at default Parameters -- differs from
#    LWG_1D-Image-Echo_H.py's 2091462.96us by exactly the expected 408us,
#    i.e. 102us/scan x 4 scans, matching the gradient-branch structural
#    difference between the two variants).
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
# ---- Copied 03/12/2026 to LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py; entries below apply to the copy ----
#
# 6. Claude - 03/12/26 - v1.0 of LWG_1D-Image-Echo-GradAfterRefocus-Centred_H.py, copied from
#     LWG_1D-Image-Echo-GradAfterRefocus_H.py v1.3 (left untouched). Timing traced with
#     tools/pp_visualizer.py showed the gradient echo 1190 us after the spin
#     echo, the receiver opening 229.5 us after it, k=0 at 9% of the window,
#     and 79% of a default window (NP 1024, 10 us dwell) sampled off the
#     2.2 ms read plateau; the dephase and read lobes were ~TAU apart, not
#     back-to-back as the header says. Changes, all driven by the new
#     echo_layout():
#     a) Read lobe plateau is 2*D71 + D70 (was 2*D71 + 2*D70), centred on
#        the spin echo, so k=0 falls on the echo.
#     b) Receiver opens so point NP/2 is on the echo, with the vendor's
#        group_delay convention. Dead1 is a guard, not a delay.
#     c) check_echo_layout() stops the run with a named cause if TAU is too
#        short; report_acquisition_advice() logs RECOMMENDED NP and warns
#        about off-plateau points (replaces the plateau-vs-window warning).
#     d) time_calculation() takes its branch lengths from echo_layout().
#     e) Gradient duty estimate uses the new read plateau.
#     f) Dephase lobe moved up against the read lobe (gap D73 + D75 +
#        2 us), so the pair is back-to-back as the header and
#        sequence_description() of v1.3 already claimed. b at the
#        defaults (G1 = FPZ = 1, HFX z) falls from 264 to 30 s/mm^2 and no
#        longer grows with TAU. Minimum TAU is unchanged; the guard now
#        names the dephase lobe.
#     g) NP defaults to 210 (RECOMMENDED NP at the default D71/D70/Filter),
#        was 1024. Vendor sequences use non-power-of-two NP (257, 8096),
#        so 210 should be accepted; use 128, or 256 with D71 >= 1230, if
#        you prefer a power of two.
#     Verified in the mock harness: spin echo, gradient echo, point NP/2
#     and read-plateau centre coincide (to 0.01 us) for several
#     TAU/D71/D70/NP/Filter/P90 settings, the traced scan differs from
#     time_calculation() only by the fixed one-off set-up block, and b
#     integrated from the traced gradient waveform is 30.0 s/mm^2 at TAU
#     3, 5, 10 and 20 ms. Not yet run on the instrument.
#
# -----------------------------------------------------------------------------
