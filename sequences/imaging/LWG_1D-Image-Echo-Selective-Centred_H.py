#-------------------------------------------------------------------------------
# Name:        LWG_1D-Image-Echo-Selective-Centred_H.py
# Purpose:     Copy of LWG_1D-Image-Echo-Selective_H.py (v4.5) with the read gradient and
#              the acquisition window both centred on the spin echo, plus a
#              recommended NP so the window does not run off the read
#              plateau. 1D frequency-encoded profile with shaped,
#              chemical-shift-selective 90 and 180 pulses, on the
#              1H/19F channel. Axis-selectable (x/y/z).
#
# Author:      Claude for L. Gordon (DTU), copied from LWG_1D-Image-Echo-Selective_H.py
# Created:     03/12/2026
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:     1.0
# status: draft
#
# Basis:       LWG_1D-Image-Echo-Selective_H.py v4.5, which is left untouched. Read its
#              header for the shaped-pulse design, LP-port use and power
#              calibration; none of that changes here. The pulses
#              themselves, the encode lobe, the Parameters block (bar
#              Sequence, the NP default, the TAU and Dead1 descriptions
#              and the new ExOrigin) and every helper are unchanged. Only
#              the refocusing pulse's position, the read lobe, the
#              receiver timing and time_calculation() differ.
#
# Design notes -- why this copy exists. Traced 03/12/2026 with
# tools/pp_visualizer.py at the shipped defaults (Filter 100000 = 10 us
# dwell, NP 1024, TAU 20000, P90sh 5000, P180sh 10000, D71 1000, D70 100):
#   - The gradient branch assumed hard-pulse-sized waits, so with 5-10 ms
#     shaped pulses its read lobe ramps up 7.5 ms after the spin echo: the
#     gradient echo (k=0) is 8770 us after the spin echo.
#   - The receiver opens 225 us after the spin echo, so k=0 lands at 83% of
#     the window instead of the centre.
#   - The window is NP x dwell = 10.24 ms but the read plateau is only
#     2*D71 + 2*D70 = 2.2 ms: 79% of the points are sampled with the read
#     gradient ramping or off. They add noise and unencoded signal to the
#     profile, not resolution.
#
# What this copy does instead. All times come from echo_layout(), which
# run() and time_calculation() both use:
#   - Spin echo = 2*t180 - t90, where t90 and t180 are the moments the
#     shaped 90 and 180 effectively act ("Pulse time origins" below), not
#     the centres of their RF envelopes (each envelope starts 12 us +
#     TXEnable into its shaped_pulse() block). TAU runs from t90 to t180,
#     so the echo is 2*TAU after the 90 acts. With the default
#     EBURP2/REBURP pair the 180's envelope centre sits 2543 us later
#     than in v4.5, whose envelope centres are TAU apart.
#   - Read lobe: plateau 2*D71 + D70, centred on the spin echo. The encode
#     lobe area is G1*(D71 + D70); the read lobe reaches that area at its
#     plateau centre, so the gradient echo (k=0) IS the spin echo.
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
# Pulse time origins. Close to the resonance it targets (the band centre,
# set by PulseOffset; the gradients are off during the pulses), a shaped
# pulse leaves a phase that is linear in offset, as if it had acted at one
# moment. pulse_origins() finds that moment for the 90 and the 180 by
# Bloch-simulating the shapes exactly as shaped_pulse() plays them (once
# per setting, cached; ~0.1 s) and run() logs it. At the band centre, from
# each RF envelope's centre:
#   90   EBURP2 (default) +0.510*P90sh (2548 us at 5 ms, near its end)
#        EBURP1           +0.538*P90sh
#        GAUSSIAN         -0.088*P90sh
#        SINC             -0.010*P90sh
#   180  REBURP (default) +5.4 us at 10 ms; GAUSSIAN -9.7 us; SINC 0
# v4.5 assumed envelope centres, which at the defaults put the B0 /
# chemical-shift echo 2537 us before k=0, outside a 210-point, 10 us
# window. Checked 03/12/2026 by a separate simulation of the whole traced
# 90-TAU-180 train (echo pathway only): the echo of a line at the band
# centre now falls within 0.2 us of k=0 and point NP/2 for all four
# excitation shapes. A line away from the band centre echoes slightly off
# k=0: within 5 us up to 100 Hz away for EBURP2 and SINC at 5 ms, but
# ~120 us at 50 Hz and ~340 us at 100 Hz for EBURP1 and GAUSSIAN, so keep
# PulseOffset on the line you image. ExOrigin overrides the simulation (a
# fraction of P90sh for the 90, the 180 at its centre; 0 = v4.5's
# timing). The simulation assumes calibrated flip angles and no
# relaxation during the pulses. Gradient-amplifier delay and eddy
# currents are not modelled.
#
# NOTE ON FILE ENCODING: CRLF line endings are required by the X-Pulse
# compiler (see LWG_1D-Image-Echo_H.py changelog item 10g).
#
# Changes/Modifications: At end of file. Entries up to 17 are the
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
            self.comms.log("seqTime LWG_1D-Image-Echo-Selective-Centred_H Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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

    seq_desc = ("1D MRI / image-echo (frequency-encoded profile) sequence, "
                "with SHAPED, chemical-shift-selective excitation and "
                "refocusing pulses, on the {H/F} channel.\nSpin-echo "
                "(shaped-90-TAU-shaped-180-TAU-echo) with a dephase gradient "
                "before the refocusing pulse; readout gradient and "
                "acquisition window both centred on the spin echo, timed "
                "from where the shaped pulses act (recommended NP "
                "logged). Gradients are OFF during "
                "both shaped pulses (chemical-shift selectivity, not slice "
                "selectivity). Gradient axis selectable via GradAxis (x/y/z).")

    return seq_desc

def sequence_basic():

    basic = "NS,RD,NP,Filter,TAU,D70,D73,D71,D75,G1,GradAxis,P90sh,P180sh,PulseOffset,Probe,Dead1"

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

# E-BURP-2 (90 deg excitation) and RE-BURP (180 deg refocusing), each as a
# 1000-point SIGNED b1(tau) table (peak-normalised to 1.0, tau uniformly
# spaced over [0,1)) -- exported DIRECTLY from real Bruker TopSpin shape
# files (JCAMP-DX 'Shape Data', ##$SHAPE_PARAMETERS= Type: EBurp2/ReBurp),
# supplied by L. Gordon 07/08/2026. Used instead of hand-entered Fourier-
# coefficient reconstructions (as EBURP1/BURP still are, via ExBurpCoeffsA/
# B or RefocusBurpCoeffsA/B) because these are numerically EXACT to
# Bruker's own reference shapes, with no risk of a transcribed-coefficient
# error driving real hardware. amp/phase are recovered from each table's
# sign (amp=|value|, phase=0 or 180) by _resample_burp_table() below -- see
# shape_integration_factor()'s docstring for why the SIGNED (not absolute-
# value) profile matters.
#
# CROSS-VALIDATED 07/08/2026: recomputing shape_integration_factor() on
# each table reproduces that shape file's own quoted SHAPE_INTEGFAC to 6
# significant figures (EBURP2: 6.102960E-02, REBURP: 7.981016E-02) --
# independent confirmation both that these tables were transcribed
# correctly AND that shape_integration_factor()'s coherent/signed-mean
# definition is the same one Bruker itself uses (see LWG_Selective-
# PulseAcquire_H.py's changelog for the full validation story).
_EBURP2_TABLE_B1 = (
    0.054881, 0.053111, 0.051408, 0.049769, 0.048195, 0.046685, 0.045236, 0.043849, 0.042521, 0.041253,
    0.040042, 0.038888, 0.037789, 0.036744, 0.035752, 0.034812, 0.033922, 0.033082, 0.032289, 0.031543,
    0.030842, 0.030184, 0.029569, 0.028995, 0.028461, 0.027965, 0.027505, 0.027081, 0.026690, 0.026332,
    0.026005, 0.025707, 0.025437, 0.025193, 0.024974, 0.024778, 0.024604, 0.024450, 0.024316, 0.024198,
    0.024097, 0.024010, 0.023935, 0.023873, 0.023820, 0.023776, 0.023739, 0.023709, 0.023682, 0.023659,
    0.023638, 0.023618, 0.023597, 0.023574, 0.023549, 0.023519, 0.023484, 0.023443, 0.023395, 0.023338,
    0.023272, 0.023196, 0.023109, 0.023010, 0.022899, 0.022774, 0.022635, 0.022482, 0.022313, 0.022128,
    0.021927, 0.021710, 0.021475, 0.021222, 0.020952, 0.020663, 0.020356, 0.020030, 0.019685, 0.019322,
    0.018939, 0.018537, 0.018117, 0.017677, 0.017219, 0.016741, 0.016245, 0.015731, 0.015199, 0.014648,
    0.014080, 0.013494, 0.012892, 0.012273, 0.011637, 0.010986, 0.010319, 0.009637, 0.008940, 0.008230,
    0.007505, 0.006768, 0.006018, 0.005256, 0.004482, 0.003697, 0.002901, 0.002095, 0.001280, 0.000456,
    -0.000377, -0.001218, -0.002066, -0.002921, -0.003783, -0.004651, -0.005525, -0.006403, -0.007286, -0.008174,
    -0.009065, -0.009960, -0.010858, -0.011758, -0.012661, -0.013565, -0.014471, -0.015379, -0.016287, -0.017197,
    -0.018106, -0.019016, -0.019926, -0.020836, -0.021745, -0.022654, -0.023562, -0.024469, -0.025375, -0.026280,
    -0.027184, -0.028086, -0.028987, -0.029886, -0.030784, -0.031680, -0.032574, -0.033466, -0.034357, -0.035245,
    -0.036132, -0.037017, -0.037900, -0.038781, -0.039660, -0.040537, -0.041412, -0.042285, -0.043155, -0.044024,
    -0.044890, -0.045754, -0.046615, -0.047474, -0.048331, -0.049185, -0.050037, -0.050885, -0.051731, -0.052574,
    -0.053413, -0.054249, -0.055082, -0.055911, -0.056736, -0.057558, -0.058375, -0.059187, -0.059995, -0.060797,
    -0.061595, -0.062387, -0.063173, -0.063953, -0.064727, -0.065493, -0.066253, -0.067005, -0.067750, -0.068486,
    -0.069214, -0.069933, -0.070643, -0.071343, -0.072034, -0.072713, -0.073382, -0.074040, -0.074686, -0.075320,
    -0.075942, -0.076551, -0.077147, -0.077729, -0.078297, -0.078851, -0.079390, -0.079914, -0.080423, -0.080916,
    -0.081392, -0.081852, -0.082295, -0.082721, -0.083130, -0.083521, -0.083894, -0.084248, -0.084584, -0.084901,
    -0.085199, -0.085478, -0.085737, -0.085977, -0.086196, -0.086396, -0.086576, -0.086735, -0.086874, -0.086993,
    -0.087090, -0.087168, -0.087224, -0.087260, -0.087274, -0.087268, -0.087241, -0.087193, -0.087124, -0.087034,
    -0.086923, -0.086792, -0.086639, -0.086466, -0.086271, -0.086056, -0.085820, -0.085564, -0.085286, -0.084988,
    -0.084670, -0.084330, -0.083971, -0.083590, -0.083189, -0.082768, -0.082326, -0.081864, -0.081381, -0.080878,
    -0.080354, -0.079810, -0.079245, -0.078659, -0.078053, -0.077426, -0.076778, -0.076109, -0.075419, -0.074707,
    -0.073974, -0.073220, -0.072444, -0.071646, -0.070826, -0.069983, -0.069118, -0.068230, -0.067319, -0.066385,
    -0.065427, -0.064445, -0.063439, -0.062408, -0.061353, -0.060272, -0.059166, -0.058034, -0.056876, -0.055692,
    -0.054480, -0.053242, -0.051976, -0.050682, -0.049359, -0.048008, -0.046628, -0.045219, -0.043781, -0.042312,
    -0.040813, -0.039284, -0.037724, -0.036132, -0.034510, -0.032856, -0.031170, -0.029452, -0.027702, -0.025920,
    -0.024105, -0.022258, -0.020378, -0.018466, -0.016521, -0.014543, -0.012532, -0.010489, -0.008414, -0.006306,
    -0.004166, -0.001995, 0.000209, 0.002444, 0.004710, 0.007007, 0.009334, 0.011692, 0.014079, 0.016495,
    0.018939, 0.021412, 0.023912, 0.026439, 0.028992, 0.031570, 0.034174, 0.036801, 0.039452, 0.042124,
    0.044819, 0.047534, 0.050269, 0.053023, 0.055795, 0.058584, 0.061389, 0.064209, 0.067043, 0.069889,
    0.072748, 0.075618, 0.078497, 0.081385, 0.084280, 0.087182, 0.090089, 0.093001, 0.095915, 0.098831,
    0.101749, 0.104666, 0.107582, 0.110495, 0.113405, 0.116310, 0.119209, 0.122102, 0.124986, 0.127862,
    0.130728, 0.133584, 0.136427, 0.139258, 0.142074, 0.144877, 0.147663, 0.150434, 0.153186, 0.155921,
    0.158637, 0.161334, 0.164009, 0.166664, 0.169297, 0.171907, 0.174494, 0.177058, 0.179597, 0.182110,
    0.184599, 0.187061, 0.189497, 0.191906, 0.194287, 0.196640, 0.198966, 0.201262, 0.203529, 0.205766,
    0.207974, 0.210151, 0.212298, 0.214414, 0.216499, 0.218552, 0.220574, 0.222563, 0.224521, 0.226445,
    0.228337, 0.230195, 0.232020, 0.233812, 0.235569, 0.237292, 0.238980, 0.240634, 0.242252, 0.243834,
    0.245381, 0.246891, 0.248365, 0.249801, 0.251200, 0.252561, 0.253884, 0.255167, 0.256412, 0.257616,
    0.258780, 0.259904, 0.260985, 0.262025, 0.263021, 0.263975, 0.264884, 0.265748, 0.266567, 0.267340,
    0.268065, 0.268743, 0.269372, 0.269952, 0.270481, 0.270959, 0.271386, 0.271759, 0.272078, 0.272343,
    0.272552, 0.272704, 0.272798, 0.272834, 0.272810, 0.272725, 0.272579, 0.272370, 0.272098, 0.271760,
    0.271358, 0.270888, 0.270351, 0.269745, 0.269070, 0.268324, 0.267507, 0.266617, 0.265654, 0.264616,
    0.263504, 0.262315, 0.261050, 0.259707, 0.258285, 0.256785, 0.255204, 0.253543, 0.251800, 0.249976,
    0.248069, 0.246079, 0.244005, 0.241847, 0.239605, 0.237277, 0.234864, 0.232365, 0.229780, 0.227109,
    0.224351, 0.221506, 0.218574, 0.215555, 0.212449, 0.209255, 0.205974, 0.202606, 0.199150, 0.195608,
    0.191978, 0.188261, 0.184458, 0.180568, 0.176592, 0.172530, 0.168382, 0.164149, 0.159830, 0.155427,
    0.150940, 0.146368, 0.141713, 0.136975, 0.132154, 0.127251, 0.122267, 0.117201, 0.112054, 0.106827,
    0.101520, 0.096134, 0.090670, 0.085127, 0.079506, 0.073808, 0.068034, 0.062183, 0.056256, 0.050255,
    0.044178, 0.038028, 0.031804, 0.025506, 0.019136, 0.012694, 0.006180, -0.000406, -0.007062, -0.013789,
    -0.020586, -0.027452, -0.034387, -0.041390, -0.048462, -0.055602, -0.062808, -0.070081, -0.077421, -0.084826,
    -0.092296, -0.099831, -0.107430, -0.115093, -0.122819, -0.130607, -0.138457, -0.146368, -0.154340, -0.162371,
    -0.170461, -0.178608, -0.186814, -0.195075, -0.203392, -0.211763, -0.220188, -0.228664, -0.237191, -0.245768,
    -0.254393, -0.263065, -0.271782, -0.280544, -0.289347, -0.298190, -0.307072, -0.315991, -0.324944, -0.333930,
    -0.342946, -0.351990, -0.361059, -0.370151, -0.379264, -0.388394, -0.397540, -0.406697, -0.415863, -0.425034,
    -0.434208, -0.443381, -0.452550, -0.461711, -0.470860, -0.479993, -0.489108, -0.498198, -0.507262, -0.516294,
    -0.525289, -0.534245, -0.543156, -0.552017, -0.560825, -0.569574, -0.578259, -0.586876, -0.595421, -0.603887,
    -0.612270, -0.620564, -0.628766, -0.636869, -0.644868, -0.652759, -0.660535, -0.668192, -0.675725, -0.683128,
    -0.690396, -0.697524, -0.704506, -0.711338, -0.718015, -0.724530, -0.730880, -0.737059, -0.743063, -0.748886,
    -0.754523, -0.759971, -0.765225, -0.770279, -0.775130, -0.779774, -0.784206, -0.788422, -0.792419, -0.796192,
    -0.799739, -0.803055, -0.806138, -0.808984, -0.811591, -0.813955, -0.816074, -0.817945, -0.819567, -0.820938,
    -0.822054, -0.822916, -0.823520, -0.823867, -0.823955, -0.823783, -0.823350, -0.822656, -0.821700, -0.820484,
    -0.819006, -0.817267, -0.815267, -0.813008, -0.810490, -0.807715, -0.804683, -0.801396, -0.797856, -0.794065,
    -0.790025, -0.785737, -0.781205, -0.776431, -0.771418, -0.766167, -0.760684, -0.754969, -0.749028, -0.742863,
    -0.736477, -0.729875, -0.723060, -0.716035, -0.708806, -0.701375, -0.693748, -0.685927, -0.677917, -0.669723,
    -0.661348, -0.652798, -0.644076, -0.635187, -0.626135, -0.616924, -0.607560, -0.598045, -0.588386, -0.578585,
    -0.568648, -0.558578, -0.548381, -0.538059, -0.527617, -0.517059, -0.506390, -0.495612, -0.484730, -0.473748,
    -0.462668, -0.451496, -0.440234, -0.428885, -0.417452, -0.405940, -0.394351, -0.382687, -0.370952, -0.359149,
    -0.347279, -0.335346, -0.323351, -0.311298, -0.299187, -0.287022, -0.274804, -0.262534, -0.250215, -0.237848,
    -0.225435, -0.212976, -0.200474, -0.187930, -0.175344, -0.162717, -0.150052, -0.137348, -0.124606, -0.111828,
    -0.099013, -0.086164, -0.073279, -0.060360, -0.047408, -0.034423, -0.021406, -0.008357, 0.004723, 0.017834,
    0.030975, 0.044145, 0.057345, 0.070572, 0.083826, 0.097107, 0.110414, 0.123746, 0.137101, 0.150479,
    0.163879, 0.177299, 0.190738, 0.204195, 0.217667, 0.231154, 0.244654, 0.258164, 0.271682, 0.285207,
    0.298736, 0.312267, 0.325797, 0.339323, 0.352842, 0.366352, 0.379849, 0.393330, 0.406792, 0.420230,
    0.433641, 0.447022, 0.460367, 0.473674, 0.486936, 0.500151, 0.513313, 0.526418, 0.539460, 0.552436,
    0.565338, 0.578163, 0.590905, 0.603558, 0.616118, 0.628577, 0.640931, 0.653174, 0.665299, 0.677301,
    0.689174, 0.700912, 0.712509, 0.723958, 0.735253, 0.746389, 0.757359, 0.768157, 0.778777, 0.789213,
    0.799458, 0.809508, 0.819355, 0.828994, 0.838420, 0.847625, 0.856606, 0.865356, 0.873870, 0.882143,
    0.890169, 0.897944, 0.905462, 0.912720, 0.919712, 0.926435, 0.932883, 0.939054, 0.944943, 0.950547,
    0.955862, 0.960886, 0.965615, 0.970048, 0.974180, 0.978011, 0.981538, 0.984760, 0.987675, 0.990283,
    0.992581, 0.994570, 0.996249, 0.997618, 0.998677, 0.999426, 0.999867, 1.000000, 0.999826, 0.999347,
    0.998564, 0.997480, 0.996096, 0.994416, 0.992441, 0.990175, 0.987621, 0.984783, 0.981663, 0.978267,
    0.974598, 0.970660, 0.966458, 0.961996, 0.957280, 0.952315, 0.947106, 0.941658, 0.935976, 0.930067,
    0.923937, 0.917592, 0.911037, 0.904279, 0.897324, 0.890178, 0.882850, 0.875344, 0.867667, 0.859827,
    0.851830, 0.843682, 0.835392, 0.826966, 0.818410, 0.809731, 0.800937, 0.792034, 0.783030, 0.773930,
    0.764743, 0.755474, 0.746130, 0.736719, 0.727246, 0.717718, 0.708141, 0.698523, 0.688868, 0.679184,
    0.669476, 0.659750, 0.650012, 0.640268, 0.630523, 0.620783, 0.611053, 0.601337, 0.591642, 0.581972,
    0.572331, 0.562725, 0.553158, 0.543633, 0.534155, 0.524729, 0.515357, 0.506044, 0.496793, 0.487607,
    0.478490, 0.469444, 0.460473, 0.451580, 0.442766, 0.434034, 0.425387, 0.416827, 0.408355, 0.399974,
    0.391686, 0.383491, 0.375393, 0.367391, 0.359487, 0.351682, 0.343978, 0.336374, 0.328873, 0.321475,
    0.314179, 0.306988, 0.299900, 0.292917, 0.286039, 0.279265, 0.272597, 0.266033, 0.259574, 0.253220,
    0.246971, 0.240826, 0.234785, 0.228847, 0.223013, 0.217282, 0.211653, 0.206126, 0.200700, 0.195376,
    0.190151, 0.185026, 0.180000, 0.175072, 0.170242, 0.165508, 0.160871, 0.156329, 0.151882, 0.147529,
    0.143269, 0.139101, 0.135025, 0.131040, 0.127145, 0.123340, 0.119623, 0.115993, 0.112451, 0.108995,
    0.105624, 0.102338, 0.099136, 0.096017, 0.092979, 0.090024, 0.087148, 0.084353, 0.081636, 0.078998,
    0.076437, 0.073952, 0.071543, 0.069208, 0.066947, 0.064759, 0.062643, 0.060598, 0.058624, 0.056718,
)

_REBURP_TABLE_B1 = (
    -0.074916, -0.074916, -0.074855, -0.074733, -0.074552, -0.074310, -0.074011, -0.073655, -0.073244, -0.072780,
    -0.072266, -0.071702, -0.071093, -0.070442, -0.069749, -0.069020, -0.068258, -0.067465, -0.066645, -0.065801,
    -0.064937, -0.064057, -0.063164, -0.062260, -0.061351, -0.060438, -0.059525, -0.058615, -0.057711, -0.056815,
    -0.055930, -0.055058, -0.054201, -0.053361, -0.052539, -0.051737, -0.050955, -0.050195, -0.049456, -0.048740,
    -0.048045, -0.047372, -0.046720, -0.046087, -0.045474, -0.044878, -0.044298, -0.043732, -0.043178, -0.042635,
    -0.042099, -0.041568, -0.041040, -0.040512, -0.039982, -0.039446, -0.038902, -0.038346, -0.037777, -0.037191,
    -0.036586, -0.035959, -0.035307, -0.034629, -0.033921, -0.033182, -0.032410, -0.031602, -0.030759, -0.029877,
    -0.028956, -0.027995, -0.026993, -0.025950, -0.024866, -0.023741, -0.022574, -0.021367, -0.020120, -0.018833,
    -0.017509, -0.016149, -0.014754, -0.013325, -0.011865, -0.010376, -0.008859, -0.007318, -0.005755, -0.004171,
    -0.002570, -0.000954, 0.000673, 0.002311, 0.003955, 0.005604, 0.007254, 0.008903, 0.010549, 0.012190,
    0.013822, 0.015445, 0.017056, 0.018652, 0.020234, 0.021798, 0.023343, 0.024869, 0.026374, 0.027858,
    0.029319, 0.030757, 0.032171, 0.033562, 0.034930, 0.036274, 0.037595, 0.038894, 0.040170, 0.041424,
    0.042658, 0.043872, 0.045067, 0.046244, 0.047404, 0.048548, 0.049678, 0.050794, 0.051898, 0.052990,
    0.054073, 0.055146, 0.056212, 0.057270, 0.058322, 0.059369, 0.060411, 0.061449, 0.062483, 0.063514,
    0.064542, 0.065567, 0.066589, 0.067608, 0.068623, 0.069634, 0.070641, 0.071643, 0.072638, 0.073627,
    0.074608, 0.075579, 0.076541, 0.077490, 0.078426, 0.079348, 0.080254, 0.081141, 0.082010, 0.082857,
    0.083681, 0.084480, 0.085254, 0.085999, 0.086715, 0.087400, 0.088052, 0.088669, 0.089251, 0.089795,
    0.090301, 0.090767, 0.091193, 0.091576, 0.091917, 0.092214, 0.092467, 0.092674, 0.092836, 0.092952,
    0.093022, 0.093046, 0.093023, 0.092953, 0.092838, 0.092676, 0.092468, 0.092214, 0.091915, 0.091572,
    0.091184, 0.090753, 0.090279, 0.089763, 0.089205, 0.088606, 0.087968, 0.087289, 0.086573, 0.085818,
    0.085026, 0.084198, 0.083333, 0.082434, 0.081499, 0.080531, 0.079529, 0.078494, 0.077426, 0.076326,
    0.075193, 0.074029, 0.072834, 0.071607, 0.070348, 0.069059, 0.067739, 0.066387, 0.065005, 0.063591,
    0.062146, 0.060670, 0.059163, 0.057624, 0.056054, 0.054452, 0.052818, 0.051153, 0.049456, 0.047727,
    0.045966, 0.044174, 0.042349, 0.040493, 0.038606, 0.036687, 0.034737, 0.032757, 0.030746, 0.028705,
    0.026634, 0.024535, 0.022406, 0.020250, 0.018067, 0.015856, 0.013620, 0.011359, 0.009073, 0.006764,
    0.004432, 0.002078, -0.000297, -0.002691, -0.005105, -0.007537, -0.009986, -0.012451, -0.014931, -0.017426,
    -0.019933, -0.022454, -0.024986, -0.027529, -0.030081, -0.032643, -0.035212, -0.037790, -0.040373, -0.042963,
    -0.045558, -0.048158, -0.050761, -0.053367, -0.055977, -0.058588, -0.061200, -0.063814, -0.066427, -0.069041,
    -0.071653, -0.074264, -0.076872, -0.079478, -0.082080, -0.084678, -0.087272, -0.089860, -0.092441, -0.095015,
    -0.097581, -0.100138, -0.102685, -0.105221, -0.107744, -0.110255, -0.112750, -0.115230, -0.117692, -0.120136,
    -0.122560, -0.124961, -0.127340, -0.129693, -0.132019, -0.134317, -0.136585, -0.138820, -0.141022, -0.143187,
    -0.145314, -0.147402, -0.149448, -0.151449, -0.153405, -0.155313, -0.157171, -0.158977, -0.160730, -0.162427,
    -0.164067, -0.165647, -0.167167, -0.168624, -0.170016, -0.171343, -0.172602, -0.173792, -0.174912, -0.175961,
    -0.176936, -0.177838, -0.178664, -0.179414, -0.180087, -0.180682, -0.181197, -0.181633, -0.181989, -0.182263,
    -0.182456, -0.182566, -0.182593, -0.182536, -0.182395, -0.182169, -0.181858, -0.181461, -0.180978, -0.180407,
    -0.179750, -0.179004, -0.178169, -0.177245, -0.176231, -0.175125, -0.173928, -0.172638, -0.171255, -0.169777,
    -0.168203, -0.166532, -0.164763, -0.162895, -0.160926, -0.158855, -0.156681, -0.154401, -0.152015, -0.149521,
    -0.146916, -0.144201, -0.141372, -0.138428, -0.135367, -0.132188, -0.128889, -0.125468, -0.121923, -0.118253,
    -0.114456, -0.110530, -0.106474, -0.102286, -0.097964, -0.093508, -0.088916, -0.084187, -0.079319, -0.074312,
    -0.069164, -0.063874, -0.058442, -0.052867, -0.047148, -0.041285, -0.035276, -0.029122, -0.022823, -0.016377,
    -0.009786, -0.003048, 0.003836, 0.010867, 0.018044, 0.025367, 0.032837, 0.040452, 0.048213, 0.056120,
    0.064172, 0.072370, 0.080713, 0.089201, 0.097833, 0.106611, 0.115533, 0.124600, 0.133811, 0.143166,
    0.152666, 0.162311, 0.172100, 0.182033, 0.192111, 0.202333, 0.212700, 0.223211, 0.233866, 0.244665,
    0.255608, 0.266694, 0.277924, 0.289295, 0.300808, 0.312462, 0.324255, 0.336185, 0.348252, 0.360453,
    0.372786, 0.385249, 0.397837, 0.410549, 0.423379, 0.436325, 0.449380, 0.462541, 0.475801, 0.489154,
    0.502594, 0.516112, 0.529702, 0.543354, 0.557061, 0.570811, 0.584595, 0.598402, 0.612221, 0.626040,
    0.639845, 0.653625, 0.667364, 0.681050, 0.694667, 0.708200, 0.721633, 0.734951, 0.748136, 0.761172,
    0.774043, 0.786730, 0.799216, 0.811483, 0.823513, 0.835289, 0.846793, 0.858006, 0.868910, 0.879489,
    0.889725, 0.899600, 0.909099, 0.918204, 0.926900, 0.935171, 0.943002, 0.950380, 0.957291, 0.963722,
    0.969661, 0.975097, 0.980019, 0.984419, 0.988288, 0.991618, 0.994403, 0.996637, 0.998317, 0.999439,
    1.000000, 1.000000, 0.999439, 0.998317, 0.996637, 0.994403, 0.991618, 0.988288, 0.984419, 0.980019,
    0.975097, 0.969661, 0.963722, 0.957291, 0.950380, 0.943002, 0.935171, 0.926900, 0.918204, 0.909099,
    0.899600, 0.889725, 0.879489, 0.868910, 0.858006, 0.846793, 0.835289, 0.823513, 0.811483, 0.799216,
    0.786730, 0.774043, 0.761172, 0.748136, 0.734951, 0.721633, 0.708200, 0.694667, 0.681050, 0.667364,
    0.653625, 0.639845, 0.626040, 0.612221, 0.598402, 0.584595, 0.570811, 0.557061, 0.543354, 0.529702,
    0.516112, 0.502594, 0.489154, 0.475801, 0.462541, 0.449380, 0.436325, 0.423379, 0.410549, 0.397837,
    0.385249, 0.372786, 0.360453, 0.348252, 0.336185, 0.324255, 0.312462, 0.300808, 0.289295, 0.277924,
    0.266694, 0.255608, 0.244665, 0.233866, 0.223211, 0.212700, 0.202333, 0.192111, 0.182033, 0.172100,
    0.162311, 0.152666, 0.143166, 0.133811, 0.124600, 0.115533, 0.106611, 0.097833, 0.089201, 0.080713,
    0.072370, 0.064172, 0.056120, 0.048213, 0.040452, 0.032837, 0.025367, 0.018044, 0.010867, 0.003836,
    -0.003048, -0.009786, -0.016377, -0.022823, -0.029122, -0.035276, -0.041285, -0.047148, -0.052867, -0.058442,
    -0.063874, -0.069164, -0.074312, -0.079319, -0.084187, -0.088916, -0.093508, -0.097964, -0.102286, -0.106474,
    -0.110530, -0.114456, -0.118253, -0.121923, -0.125468, -0.128889, -0.132188, -0.135367, -0.138428, -0.141372,
    -0.144201, -0.146916, -0.149521, -0.152015, -0.154401, -0.156681, -0.158855, -0.160926, -0.162895, -0.164763,
    -0.166532, -0.168203, -0.169777, -0.171255, -0.172638, -0.173928, -0.175125, -0.176231, -0.177245, -0.178169,
    -0.179004, -0.179750, -0.180407, -0.180978, -0.181461, -0.181858, -0.182169, -0.182395, -0.182536, -0.182593,
    -0.182566, -0.182456, -0.182263, -0.181989, -0.181633, -0.181197, -0.180682, -0.180087, -0.179414, -0.178664,
    -0.177838, -0.176936, -0.175961, -0.174912, -0.173792, -0.172602, -0.171343, -0.170016, -0.168624, -0.167167,
    -0.165647, -0.164067, -0.162427, -0.160730, -0.158977, -0.157171, -0.155313, -0.153405, -0.151449, -0.149448,
    -0.147402, -0.145314, -0.143187, -0.141022, -0.138820, -0.136585, -0.134317, -0.132019, -0.129693, -0.127340,
    -0.124961, -0.122560, -0.120136, -0.117692, -0.115230, -0.112750, -0.110255, -0.107744, -0.105221, -0.102685,
    -0.100138, -0.097581, -0.095015, -0.092441, -0.089860, -0.087272, -0.084678, -0.082080, -0.079478, -0.076872,
    -0.074264, -0.071653, -0.069041, -0.066427, -0.063814, -0.061200, -0.058588, -0.055977, -0.053367, -0.050761,
    -0.048158, -0.045558, -0.042963, -0.040373, -0.037790, -0.035212, -0.032643, -0.030081, -0.027529, -0.024986,
    -0.022454, -0.019933, -0.017426, -0.014931, -0.012451, -0.009986, -0.007537, -0.005105, -0.002691, -0.000297,
    0.002078, 0.004432, 0.006764, 0.009073, 0.011359, 0.013620, 0.015856, 0.018067, 0.020250, 0.022406,
    0.024535, 0.026634, 0.028705, 0.030746, 0.032757, 0.034737, 0.036687, 0.038606, 0.040493, 0.042349,
    0.044174, 0.045966, 0.047727, 0.049456, 0.051153, 0.052818, 0.054452, 0.056054, 0.057624, 0.059163,
    0.060670, 0.062146, 0.063591, 0.065005, 0.066387, 0.067739, 0.069059, 0.070348, 0.071607, 0.072834,
    0.074029, 0.075193, 0.076326, 0.077426, 0.078494, 0.079529, 0.080531, 0.081499, 0.082434, 0.083333,
    0.084198, 0.085026, 0.085818, 0.086573, 0.087289, 0.087968, 0.088606, 0.089205, 0.089763, 0.090279,
    0.090753, 0.091184, 0.091572, 0.091915, 0.092214, 0.092468, 0.092676, 0.092838, 0.092953, 0.093023,
    0.093046, 0.093022, 0.092952, 0.092836, 0.092674, 0.092467, 0.092214, 0.091917, 0.091576, 0.091193,
    0.090767, 0.090301, 0.089795, 0.089251, 0.088669, 0.088052, 0.087400, 0.086715, 0.085999, 0.085254,
    0.084480, 0.083681, 0.082857, 0.082010, 0.081141, 0.080254, 0.079348, 0.078426, 0.077490, 0.076541,
    0.075579, 0.074608, 0.073627, 0.072638, 0.071643, 0.070641, 0.069634, 0.068623, 0.067608, 0.066589,
    0.065567, 0.064542, 0.063514, 0.062483, 0.061449, 0.060411, 0.059369, 0.058322, 0.057270, 0.056212,
    0.055146, 0.054073, 0.052990, 0.051898, 0.050794, 0.049678, 0.048548, 0.047404, 0.046244, 0.045067,
    0.043872, 0.042658, 0.041424, 0.040170, 0.038894, 0.037595, 0.036274, 0.034930, 0.033562, 0.032171,
    0.030757, 0.029319, 0.027858, 0.026374, 0.024869, 0.023343, 0.021798, 0.020234, 0.018652, 0.017056,
    0.015445, 0.013822, 0.012190, 0.010549, 0.008903, 0.007254, 0.005604, 0.003955, 0.002311, 0.000673,
    -0.000954, -0.002570, -0.004171, -0.005755, -0.007318, -0.008859, -0.010376, -0.011865, -0.013325, -0.014754,
    -0.016149, -0.017509, -0.018833, -0.020120, -0.021367, -0.022574, -0.023741, -0.024866, -0.025950, -0.026993,
    -0.027995, -0.028956, -0.029877, -0.030759, -0.031602, -0.032410, -0.033182, -0.033921, -0.034629, -0.035307,
    -0.035959, -0.036586, -0.037191, -0.037777, -0.038346, -0.038902, -0.039446, -0.039982, -0.040512, -0.041040,
    -0.041568, -0.042099, -0.042635, -0.043178, -0.043732, -0.044298, -0.044878, -0.045474, -0.046087, -0.046720,
    -0.047372, -0.048045, -0.048740, -0.049456, -0.050195, -0.050955, -0.051737, -0.052539, -0.053361, -0.054201,
    -0.055058, -0.055930, -0.056815, -0.057711, -0.058615, -0.059525, -0.060438, -0.061351, -0.062260, -0.063164,
    -0.064057, -0.064937, -0.065801, -0.066645, -0.067465, -0.068258, -0.069020, -0.069749, -0.070442, -0.071093,
    -0.071702, -0.072266, -0.072780, -0.073244, -0.073655, -0.074011, -0.074310, -0.074552, -0.074733, -0.074855,
)


def _resample_burp_table(table, n_steps):
    """Resample a fixed reference SIGNED b1(tau) table (e.g.
    _EBURP2_TABLE_B1/_REBURP_TABLE_B1, uniformly spaced over [0,1)) onto
    n_steps points via linear interpolation of the SIGNED profile -- NOT of
    separately-folded amp/phase, which would create spurious intermediate
    phase values (e.g. ~90 deg) right at a 0/180 sign-flip boundary.
    Returns (amp, phase_deg) in the same convention as the rest of
    generate_shape()."""
    table = np.asarray(table, dtype=float)
    tau_table = np.linspace(0.0, 1.0, len(table), endpoint=False)
    tau_out = np.linspace(0.0, 1.0, n_steps, endpoint=False)
    signed = np.interp(tau_out, tau_table, table)
    return np.abs(signed), np.where(signed < 0, 180.0, 0.0)


def generate_shape(shape_name, n_steps, burp_coeffs_A=None, burp_coeffs_B=None):
    """Synthesise a (amplitude[0..1], phase[deg]) pair of length n_steps
    ON THE FLY -- no external .csv shape file needed. Driven into the pulse
    step-by-step (1 us/step) via Transmit1SetScale/Channel1SetBasePhase,
    exactly the technique already proven for the WURST-20 pulse in your
    'sequence elements.py' / FID_1D_WURST_HX.py (there it modulates
    amplitude+FREQUENCY; here it modulates amplitude+PHASE instead, which is
    the right pair of controls for an amplitude/phase-modulated selective
    pulse like a Gaussian, sinc, or BURP-family shape).

    shape_name options:
      'GAUSSIAN' -- truncated Gaussian (+/-2.5 sigma, <1% truncation),
                    constant phase. Exact closed-form, no external data
                    needed. Good general-purpose selective excitation --
                    similar behaviour to the vendor's 'GAUSS201'.
      'SINC'     -- truncated sinc x Hamming window (+/-5 main-lobe widths
                    each side). Sharper/more rectangular excitation profile
                    than a Gaussian. Exact closed-form.
      'EBURP2' / 'REBURP' -- exact Bruker-sourced 1000-point shape tables
                    (see _EBURP2_TABLE_B1/_REBURP_TABLE_B1 above), no
                    coefficients needed.
      'EBURP1' / 'BURP' -- reconstructs a Geen &amp; Freeman
                    (J. Magn. Reson. 93, 93-141, 1991) BURP-family pulse
                    from its truncated Fourier series (burp_coeffs_A /
                    burp_coeffs_B) -- use for a custom shape not covered by
                    the fixed EBURP2/REBURP tables above.
    """
    shape_name = shape_name.upper()

    if shape_name == 'GAUSSIAN':
        tau = np.linspace(-2.5, 2.5, n_steps)
        amp = np.exp(-0.5*tau**2)
        phase = np.zeros(n_steps)

    elif shape_name == 'SINC':
        tau = np.linspace(-5.0, 5.0, n_steps)
        with np.errstate(divide='ignore', invalid='ignore'):
            raw = np.where(tau == 0, 1.0, np.sin(np.pi*tau)/(np.pi*tau))
        window = 0.54 + 0.46*np.cos(np.pi*tau/5.0)
        raw = raw*window
        amp = np.abs(raw)
        phase = np.where(raw < 0, 180.0, 0.0)

    elif shape_name == 'EBURP2':
        amp, phase = _resample_burp_table(_EBURP2_TABLE_B1, n_steps)

    elif shape_name == 'REBURP':
        amp, phase = _resample_burp_table(_REBURP_TABLE_B1, n_steps)

    elif shape_name in ('EBURP1', 'BURP'):
        # Only the cosine (A_n) coefficients are required -- a BURP pulse
        # with no B_n terms is a perfectly valid, purely-real Fourier
        # series, not a missing-data error.
        if not burp_coeffs_A:
            raise ValueError(
                "shape '{0}' requested but no Fourier A-coefficients were "
                "supplied (BurpCoeffsA is empty). EBURP1 is defined in "
                "Geen, H. &amp; Freeman, R., J. Magn. Reson. 93, 93-141 "
                "(1991) as a truncated Fourier series -- enter "
                "coefficients as ExBurpCoeffsA/B or RefocusBurpCoeffsA/B "
                "(comma-separated A0,A1,A2,... and B0,B1,B2,...), or use "
                "'GAUSSIAN' / 'SINC' / 'EBURP2' / 'REBURP' instead, which "
                "need no coefficients."
                .format(shape_name))
        tau = np.linspace(0.0, 1.0, n_steps, endpoint=False)
        b1 = np.full(n_steps, burp_coeffs_A[0], dtype=float)
        for n in range(1, max(len(burp_coeffs_A), len(burp_coeffs_B))):
            An = burp_coeffs_A[n] if n < len(burp_coeffs_A) else 0.0
            Bn = burp_coeffs_B[n] if n < len(burp_coeffs_B) else 0.0
            b1 = b1 + An*np.cos(2*np.pi*n*tau) + Bn*np.sin(2*np.pi*n*tau)
        amp = np.abs(b1)
        phase = np.where(b1 < 0, 180.0, 0.0)

    else:
        raise ValueError("Unknown on-the-fly shape '{0}'. Known: GAUSSIAN, "
                          "SINC, EBURP2, REBURP, EBURP1/BURP (needs "
                          "BurpCoeffsA/B).".format(shape_name))

    peak = np.max(np.abs(amp))
    if peak > 0:
        amp = amp/peak
    return amp, phase


SHAPED_PULSE_FIXED_OVERHEAD = 14
# Exact fixed (non-parallel) instruction cost of shaped_pulse(), in us:
#   Channel1SetFrequency(1,...)  [pulse-offset ON]   = 1
#   Transmit1SetScale(5,...)                         = 5
#   Channel1SetBasePhase(5,...)                       = 5
#   Transmit1BlankingOn(1)                             = 1
#   Transmit1BlankingOff(1)                            = 1
#   Channel1SetFrequency(1,...)  [pulse-offset OFF]  = 1
#                                                      -----
#                                                        14
# (plus txenabletime and n_steps, added separately wherever this constant
# is used). Every hardware-instruction argument here is itself a real
# elapsed-time cost in this framework (confirmed against LWG_diffprof_2_H.py
# / ninety270()'s '+4' overhead, which is the same kind of sum) -- so this
# is an exact count, not a guess. Used consistently below (and in run())
# wherever shaped_pulse()'s true elapsed time needs to be known, so the
# echo stays centred on TAU as accurately as this framework allows.

def shaped_pulse(duration, phase, shape, amplitude, txenabletime,
                  base_frequency, pulse_offset,
                  burp_coeffs_A=None, burp_coeffs_B=None):
    """Apply a chemical-shift-selective shaped RF pulse, SYNTHESISED ON THE
    FLY in Python -- no external .csv shape file needed (see
    generate_shape() above). Mechanism: a single continuous Transmit1
    (duration) call runs in one 'with parallel:' branch, while two other
    branches step Transmit1SetScale (amplitude) and Channel1SetBasePhase
    (phase) once per microsecond -- identical in structure to the WURST-20
    pulse already proven in your 'sequence elements.py' template, just
    modulating amplitude+phase instead of amplitude+frequency.

    base_frequency / pulse_offset: the RF carrier is set to
    (base_frequency + pulse_offset*1e-6, i.e. pulse_offset [Hz] converted
    to MHz before adding to base_frequency [MHz]) for the duration of THIS shaped pulse
    ONLY, then restored to base_frequency immediately afterward. This keeps
    acquisition referenced to a stable base_frequency (SF+O1) while the
    selective pulse itself targets an independently-tunable PulseOffset --
    exactly what you want for calibration: sweep PulseOffset to find/tune
    the pulse's frequency response without the acquired spectrum's
    frequency axis shifting every time you retune it.

    duration is in microseconds and is rounded to the nearest integer
    number of 1 us steps (n_steps); the shape is resolved at n_steps points,
    so duration should be at least a few tens of microseconds for a
    reasonable profile (your P90sh/P180sh defaults of 5000/10000 us give
    5000/10000 points, far more than enough)."""
    n_steps = int(round(duration))
    if n_steps < 4:
        raise ValueError("shaped_pulse duration too short for step-wise "
                          "synthesis (need >=4 us so the shape has enough "
                          "points to be meaningful): got {0} us"
                          .format(duration))
    amp_profile, phase_profile = generate_shape(shape, n_steps, burp_coeffs_A, burp_coeffs_B)

    # pulse_offset is in Hz (see PulseOffset Parameter); base_frequency
    # is in MHz -- *1.0e-6 converts Hz->MHz before adding. Omitting this
    # conversion sends the synth a frequency off by ~1e6x whenever
    # PulseOffset != 0, which fails hardware init (a real bug fixed
    # 06/08/2026 -- it was invisible with PulseOffset=0, the default).
    Channel1SetFrequency(1, base_frequency + pulse_offset*1.0e-6)
    Transmit1SetScale(5, amplitude)
    Channel1SetBasePhase(5, phase)
    Transmit1BlankingOn(1)
    Delay(txenabletime)
    with parallel:
        with sequential:
            Transmit1(float(n_steps))
        with sequential:
            for a in amp_profile:
                Transmit1SetScale(1.0, amplitude*float(a))
        with sequential:
            for p in phase_profile:
                Channel1SetBasePhase(1.0, phase + float(p))
    Transmit1BlankingOff(1)
    Channel1SetFrequency(1, base_frequency)


def safe_delay(value, label, comms):
    """Delay() wrapper for every timing-formula-derived (as opposed to
    fixed) delay in the sequence. If TAU/GradientOnTime/RampTime/PreGrad/
    P90sh/P180sh don't leave enough room, the raw formula would go negative
    -- which can silently desynchronise the read gradient from the
    acquisition window ('leaking' signal/artefacts outside the intended
    echo) instead of failing loudly. This turns that failure mode into a
    specific, immediate error instead."""
    if value < 0:
        msg = ("FATAL TIMING ERROR computing '{0}': delay would be {1:.2f} us "
               "(negative). Increase TAU and/or PreGrad, or decrease "
               "P90sh/P180sh/GradientOnTime/RampTime/GradSettle, then retry."
               ).format(label, value)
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
    family, per your instruction -- mains triggering adds a non-
    deterministic pre-scan delay that works against reproducible
    gradient-echo timing. Set UseMainsLock=1 (and confirm MainsLockChannel)
    only if you determine your X-Pulse needs mains-synchronous triggering.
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


def parse_burp_coeffs(s):
    """Parse a comma-separated 'A0,A1,A2,...' string Parameter into a list
    of floats. Returns [] for an empty/whitespace-only string (the safe
    default -- generate_shape() then raises a clear error if EBURP1/REBURP
    is selected without real coefficients, instead of silently using
    zeros)."""
    s = (s or "").strip()
    if not s:
        return []
    return [float(x) for x in s.split(",") if x.strip() != ""]


def estimate_duty_cycles(P, rf_on_time, grad_on_time, comms):
    """Log estimated RF and gradient duty cycles for this scan and warn if
    they exceed the (user-adjustable) MaxRFDuty / MaxGradDuty parameters.

    IMPORTANT: MaxRFDuty and MaxGradDuty are conservative, editable
    placeholders (5% / 10%), NOT a vendor-confirmed rating -- no public duty
    cycle specification for the X-Pulse 60 MHz RF/gradient amplifiers was
    available when this was written. Confirm the real limits with Oxford
    Instruments and adjust accordingly. Shaped pulses here are typically
    MUCH longer (ms) than hard pulses (us), so RF duty cycle is worth
    watching more closely on this sequence than on the hard-pulse version.
    """
    TR = float(P.RecycleDelay)
    rf_duty = rf_on_time / TR
    grad_duty = grad_on_time / TR

    comms.log("Estimated duty cycle -- RF: {0:.3%} (limit {1:.1%}), "
              "Gradient [{2}-axis]: {3:.3%} (limit {4:.1%})".format(
              rf_duty, P.MaxRFDuty, P.Axis, grad_duty, P.MaxGradDuty))

    if rf_duty > P.MaxRFDuty:
        comms.log("WARNING: estimated RF duty cycle {0:.2%} exceeds MaxRFDuty "
                  "({1:.2%}). Shaped pulses here can be a large fraction of "
                  "RD -- consider a longer RD, shorter P90sh/P180sh, or lower "
                  "RFAsh0/RFAsh1, or confirm with Oxford Instruments that "
                  "this is within the transmitter's rated duty cycle before "
                  "running unattended.".format(rf_duty, P.MaxRFDuty))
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


def shape_integration_factor(amp_profile, phase_profile_deg):
    """COHERENT (signed) average/peak ratio of a synthesised shape envelope
    (a.k.a. Bp/B1, or Bruker's 'Integ. Factor'): a shape spending most of
    its duration at low amplitude needs a higher PEAK amplitude than a
    rectangular pulse to deliver the same net rotation, since on-resonance
    rotation depends on the AVERAGE B1 over the pulse, not the peak.

    MUST use the SIGNED profile (amp*cos(radians(phase)), reconstructing
    the real-valued Fourier-series b1(t) that generate_shape() folds into
    amp=|b1|/phase=0-or-180), NOT mean(|amp_profile|) -- BURP-family shapes
    (and SINC) have genuine negative lobes that partially CANCEL in the
    on-resonance rotation (all sub-pulses share the same fixed axis when
    phase is 0/180 and offset=0, so the rotations commute and simply add
    algebraically). Using mean(|amp|) instead double-counts those lobes as
    if they always added constructively, overestimating the effective
    average B1 by a large factor for shapes with substantial negative
    lobes (EBURP1: ~4.9x too high -- see LWG_Selective-PulseAcquire_H.py's
    changelog for the full validation story, confirmed by Bloch-simulating
    the resulting 'default' RFAsh0 in leonmr/bloch_sim.py).

    Used once, at import time below, to turn a calibrated hard-90 into
    approximate starting RFAsh0/RFAsh1 defaults. VERIFY any shape/power
    combination with leonmr/bloch_sim.py (or a real nutation curve) before
    trusting it quantitatively -- this is still only an approximation.
    """
    peak = np.max(np.abs(amp_profile))
    if peak <= 0:
        raise ValueError("shape_integration_factor: shape has zero peak amplitude")
    signed_profile = np.asarray(amp_profile) * np.cos(np.deg2rad(phase_profile_deg))
    return float(np.mean(signed_profile) / peak)


# ---- Approximate default RFAsh0/RFAsh1, calculated ONCE (at import time,
# not per run) from a calibrated hard 90 pulse on the HP port -- a
# reasonable STARTING VALUE for a Parameter meant to be swept/recalibrated
# by hand (see design notes at top of file for the nutation-curve
# calibration procedure). ALWAYS verify with a real nutation curve or
# leonmr/bloch_sim.py before trusting this quantitatively; it doesn't know
# your actual coil/sample.
#
#   RFAsh_x (LP-relative) ~= HardAmplitude * HardWidth * TargetRotation
#                            / (ShapeWidth * 90 * IntegrationFactor) / LPMaxFraction
#
_HARD_P90_WIDTH_US = 9.58          # this repo's usual calibrated hard-90 width (P90/P1Hard)
_HARD_P90_AMPLITUDE = 0.4          # ...at this HP-relative amplitude (RFA0)
_LP_MAX_FRACTION = 0.10            # measured LP-vs-HP max-power ratio (LPMaxFraction default, below)
_DEFAULT_EX_SHAPE_NAME = 'EBURP2'      # exact Bruker-sourced table -- see _EBURP2_TABLE_B1 above
_DEFAULT_REFOCUS_SHAPE_NAME = 'REBURP' # exact Bruker-sourced table -- see _REBURP_TABLE_B1 above
_DEFAULT_EX_SHAPE_WIDTH_US = 5000.0    # matches P90sh's own default, below
_DEFAULT_REFOCUS_SHAPE_WIDTH_US = 10000.0  # matches P180sh's own default, below

# Precomputed 07/08/2026 from the formula above (generate_shape('EBURP2',
# 5000)/('REBURP', 10000) -> shape_integration_factor(...) =
# 0.0610296/0.0798102, matching each shape file's own SHAPE_INTEGFAC to 6
# s.f.). Deliberately NOT evaluated at import time: SpinFlow executes this
# entire file just to LOAD the sequence into the parameter panel (before
# run() is ever called), so any on-the-fly shape synthesis at module scope
# runs on EVERY load, not just every scan -- a needless dependency for
# values that are meant to be swept by hand anyway.
# generate_shape()/shape_integration_factor() remain fully available and
# are used normally inside run(); only these one-time calibration
# defaults are now literals.
_DEFAULT_RFASH0 = 0.1256
_DEFAULT_RFASH1 = 0.096


def apply_gradient_elapsed(P, delta):
    """Elapsed time of one apply_gradient() call with plateau `delta`:
    Delay(PreGrad) + slew(1) + ramp(D70) + Delay(delta) + ramp(D70) +
    off(1) + Delay(D73). Re-derive if apply_gradient() changes."""
    return P.PreGrad + 1 + P.RampTime + delta + P.RampTime + 1 + P.GradSettle

# ---- Effective time origins of the shaped pulses ---------------------------
# A shaped pulse does not act at the centre of its RF envelope. Close to
# the resonance it targets (PulseOffset puts that at the band centre; the
# gradients are off during the pulses), it leaves a phase that is linear
# in offset, as if it had acted instantly at one moment. For the 90 that
# moment, t90, is where the B0 / chemical-shift echo is timed from;
# E-BURP-1/2 put it near the END of the pulse. For the 180 it is where
# the refocusing happens, close to the centre for symmetric shapes.
# echo_layout() places the pulses so that TAU runs from one to the other.

_SHAPE_ORIGIN_CACHE = {}

def _bloch_end_state(b1, flip_deg, m0, f_hz):
    """Bloch-simulate one shaped pulse, one 1 us step per point as
    shaped_pulse() plays it (signed amplitude b1: phase 0 or 180 deg),
    scaled to flip_deg on resonance, for each offset in f_hz, starting
    from m0 = (mx, my, mz). Returns the final (mx, my, mz) arrays."""
    dt = 1.0e-6
    w1 = b1*np.radians(flip_deg)/(b1.sum()*dt)    # rad/s, one value per step
    dw = 2*np.pi*np.asarray(f_hz, dtype=float)
    mx = np.zeros(len(dw)) + m0[0]
    my = np.zeros(len(dw)) + m0[1]
    mz = np.zeros(len(dw)) + m0[2]
    for w in w1:
        # Rotate M about (w, 0, dw) by |(w, 0, dw)|*dt (Rodrigues).
        a = np.sqrt(w*w + dw*dw)
        a_safe = np.where(a == 0, 1.0, a)
        kx = w/a_safe
        kz = dw/a_safe
        c = np.cos(a*dt)
        s = np.sin(a*dt)
        kd = (kx*mx + kz*mz)*(1.0 - c)
        mx, my, mz = (mx*c - kz*my*s + kx*kd,
                      my*c + (kz*mx - kx*mz)*s,
                      mz*c + kx*my*s + kz*kd)
    return mx, my, mz

def simulate_shape_origin(amp, phase_deg, refocus):
    """Effective time origin of a shaped pulse, in us from the centre of
    its RF envelope (+ = later), at the band centre. The pulse is
    simulated at 11 offsets within +-0.05/width (+-10 Hz for 5 ms) and the
    slope of the transverse phase against offset is read off:
      excitation (90 from +z): an instant pulse at t0 then free
        precession leaves phase 2*pi*f*(T - t0);
      refocusing (180 on transverse M): phase 2*pi*f*(T - 2*t0).
    Returns None if the pulse leaves too little transverse signal there.
    Checked 03/12/2026 against an independent simulation, which also
    reproduces the hard 90's t0 = end - 2*width/pi."""
    b1 = (np.asarray(amp, dtype=float)
          *np.where(np.asarray(phase_deg, dtype=float) > 90.0, -1.0, 1.0))
    n = len(b1)
    if n < 2 or abs(b1.sum()) < 1.0e-12:
        return None
    T = n*1.0e-6
    f = np.linspace(-0.05, 0.05, 11)/T
    if refocus:
        mx, my, mz = _bloch_end_state(b1, 180.0, (0.0, 1.0, 0.0), f)
    else:
        mx, my, mz = _bloch_end_state(b1, 90.0, (0.0, 0.0, 1.0), f)
    if np.min(np.sqrt(mx*mx + my*my)) < 0.5:
        return None
    slope = np.polyfit(2*np.pi*f, np.unwrap(np.arctan2(my, mx)), 1)[0]   # s
    t0 = (T - slope)/2.0 if refocus else T - slope
    return (t0 - T/2.0)*1.0e6

def pulse_origins(P, n90, n180):
    """(origin of the 90, origin of the 180, note, warning or None), the
    origins in us from each RF envelope's centre. ExOrigin = SIM (default)
    simulates the current shapes, widths and coefficients, cached so that
    time_calculation() stays fast. A number sets the 90's origin as a
    fraction of P90sh and takes the 180 at its centre (0 = both centres,
    as in LWG_1D-Image-Echo-Selective_H.py)."""
    warn = None
    spec = str(P.ExcitationOrigin).strip()
    if spec.upper() != 'SIM':
        try:
            frac = float(spec)
            return (frac*n90, 0.0,
                    "set by hand: 90 at {0:+g}*P90sh from its centre, 180 at "
                    "its centre".format(frac), None)
        except ValueError:
            warn = ("ExOrigin '{0}' is neither SIM nor a number -- "
                    "simulated instead".format(spec))
    res = []
    for shape, n, ca, cb, refocus in (
            (P.ExcitationShape, n90, P.ExBurpCoeffsA, P.ExBurpCoeffsB, False),
            (P.RefocusShape, n180, P.RefocusBurpCoeffsA, P.RefocusBurpCoeffsB, True)):
        key = (str(shape).upper(), int(n), str(ca), str(cb), refocus)
        if key not in _SHAPE_ORIGIN_CACHE:
            try:
                amp, phase = generate_shape(shape, int(n), parse_burp_coeffs(ca),
                                            parse_burp_coeffs(cb))
                _SHAPE_ORIGIN_CACHE[key] = simulate_shape_origin(amp, phase, refocus)
            except Exception as ex:
                _SHAPE_ORIGIN_CACHE[key] = str(ex)
        res.append((str(shape).upper(), _SHAPE_ORIGIN_CACHE[key]))
    bad = [(s, r) for s, r in res if not isinstance(r, float)]
    if bad:
        why = "; ".join("{0}: {1}".format(s, r if r is not None else
                                         "too little signal at the band centre")
                        for s, r in bad)
        return (0.0, 0.0, "not simulated: both pulses taken at their centres",
                "pulse time origins not simulated ({0}); the spin echo "
                "assumes both pulses act at their envelope centres. Set "
                "ExOrigin to a fraction of P90sh to override.".format(why))
    (s90, o90), (s180, o180) = res
    note = ("90 ({0}) acts {1:+.1f} us from its envelope centre "
            "({2:+.3f}*P90sh), 180 ({3}) {4:+.1f} us from its centre "
            "(Bloch-simulated at the band centre)".format(
                s90, o90, o90/float(n90), s180, o180))
    return (o90, o180, note, warn)

def report_pulse_origins(P, L, comms):
    """Log where the shaped pulses are taken to act, and warn if that
    could not be simulated."""
    comms.log("Pulse time origins: {0}. The 180 acts TAU = {1:.1f} us after "
              "the 90 (RF envelope centres {2:.1f} us apart), so the spin "
              "echo is 2*TAU after the 90 acts.".format(
                  L['origin_note'], float(P.Tau), L['c_ref'] - L['c_exc']))
    if L['origin_warn']:
        comms.log("WARNING: " + L['origin_warn'])

def echo_layout(P, ReceiverFilter, points):
    """Event times for one scan, in us from the start of run()'s
    'with parallel:' block. run() and time_calculation() both use this, so
    the logged sequence time and the real timing cannot drift apart.

    Block widths are sums of the duration arguments in shaped_pulse() and
    apply_gradient(); re-derive them if those change."""
    L = {}
    # ---- RF branch: as in LWG_1D-Image-Echo-Selective_H.py v4.5 ----
    # shaped_pulse() runs n = int(round(width)) 1-us steps; its block is
    # n + TXEnable + SHAPED_PULSE_FIXED_OVERHEAD, and the RF starts after
    # 12 us of set-up (SetFrequency 1 + SetScale 5 + SetBasePhase 5 +
    # BlankingOn 1) plus TXEnable.
    n90 = int(round(P.P90sh))
    n180 = int(round(P.P180sh))
    L['exc_w'] = n90 + P.TXEnableTime + SHAPED_PULSE_FIXED_OVERHEAD
    L['ref_w'] = n180 + P.TXEnableTime + SHAPED_PULSE_FIXED_OVERHEAD
    L['c_exc'] = 12 + P.TXEnableTime + n90/2.0           # centre of the shaped 90's envelope
    # Where each pulse actually acts (see pulse_origins()). TAU runs from
    # the 90's moment to the 180's, so the spin echo is 2*TAU after the
    # 90 acts. LWG_1D-Image-Echo-Selective_H.py v4.5 put the envelope centres TAU apart.
    (L['o90'], L['o180'], L['origin_note'],
     L['origin_warn']) = pulse_origins(P, n90, n180)
    L['t_exc'] = L['c_exc'] + L['o90']
    L['ref_start'] = (L['exc_w'] + (P.Tau - L['exc_w']/2.0 - L['ref_w']/2.0)
                      + L['o90'] - L['o180'])
    L['ref_end'] = L['ref_start'] + L['ref_w']
    L['c_ref'] = L['ref_start'] + 12 + P.TXEnableTime + n180/2.0   # centre of the shaped 180's envelope
    L['t_ref'] = L['c_ref'] + L['o180']                  # = t_exc + TAU
    L['echo'] = 2*L['t_ref'] - L['t_exc']                # = t_exc + 2*TAU

    # ---- Encode lobe: unchanged, PreGrad after the shaped 90 ----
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
    Sequence = Parameter("Sequence", "LWG_1D-Image-Echo-Selective-Centred_H", ParameterTypes.String, "Sequence Name")

    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz] -- sequence-wide ref.; use PulseOffset to target the selective pulses")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")
    # THE clear, dedicated place to set the selective pulses' target
    # frequency: applied ONLY during the shaped pulses (see shaped_pulse()),
    # NOT to acquisition, so the acquired spectrum's frequency axis stays
    # fixed at SF+O1 while you tune/calibrate this independently.
    PulseOffset = Parameter("PulseOffset", 0.0, ParameterTypes.Double, "Selective-Pulse Freq Offset [Hz] from SF+O1 -- SWEEP to target the shaped 90/180 pulses")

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

    # Shaped (chemical-shift-selective) pulses -- replace the hard 90 /
    # composite 90-270 refocusing pulse used in LWG_1D-Image-Echo_H.py.
    # Shapes are SYNTHESISED ON THE FLY (see generate_shape()/shaped_pulse()
    # above) -- no external shape file needed. Now default to the real
    # literature pulses: EXCITATION = EBURP1 (Geen &amp; Freeman 1991, Table 2,
    # nmax=8), REFOCUSING = REBURP (Table 8, Np=256) -- coefficients
    # transcribed from the two files you provided. 'GAUSSIAN'/'SINC' remain
    # available (no coefficients needed) if you want a simpler fallback.
    ExcitationShape = Parameter("ExShape", _DEFAULT_EX_SHAPE_NAME, ParameterTypes.String, "Excitation (90) Shape [EBURP1/EBURP2(default)/GAUSSIAN/SINC/BURP] -- see ExBurpCoeffsA/B")
    RefocusShape = Parameter("RefocusShape", _DEFAULT_REFOCUS_SHAPE_NAME, ParameterTypes.String, "Refocusing (180) Shape [REBURP(default)/GAUSSIAN/SINC/BURP] -- see RefocusBurpCoeffsA/B")
    # E-BURP-1 (excitation), Geen &amp; Freeman 1991, Table 2, nmax=8 column --
    # only used if ExShape=EBURP1/BURP (EBURP2's default shape above is a
    # fixed Bruker-sourced table, not a coefficient reconstruction).
    ExBurpCoeffsA = Parameter("ExBurpCoeffsA", "0.23,0.89,-1.02,-0.25,0.14,0.03,0.04,-0.03,0.00", ParameterTypes.String, "E-BURP-1 cosine coeffs A0..A8 (Geen &amp; Freeman'91 Tbl.2) -- for ExShape=EBURP1/BURP")
    ExBurpCoeffsB = Parameter("ExBurpCoeffsB", "0.00,-0.40,-1.42,0.74,0.06,0.03,-0.04,-0.02,0.01", ParameterTypes.String, "E-BURP-1 sine coeffs B0..B8 (Geen &amp; Freeman'91 Tbl.2) -- for ExShape=EBURP1/BURP")
    # RE-BURP coefficients -- only used if RefocusShape=BURP (RefocusShape's
    # default 'REBURP' above is a fixed Bruker-sourced table, not this
    # coefficient reconstruction).
    RefocusBurpCoeffsA = Parameter("RefocusBurpCoeffsA", "0.49,-1.02,1.11,-1.57,0.83,-0.42,0.26,-0.16,0.10,-0.07,0.04,-0.03,0.01,-0.02,0.00,-0.01", ParameterTypes.String, "RE-BURP cosine coeffs A0..A15 (Geen &amp; Freeman'91 Tbl.8) -- for RefocusShape=BURP")
    RefocusBurpCoeffsB = Parameter("RefocusBurpCoeffsB", "", ParameterTypes.String, "RE-BURP sine coeffs -- none published, leave empty -- for RefocusShape=BURP")
    P90sh = Parameter("P90sh", _DEFAULT_EX_SHAPE_WIDTH_US, ParameterTypes.Double, "Shaped 90&#176; Width [&#956;s] (=shape resolution, 1pt/&#956;s)")
    P180sh = Parameter("P180sh", _DEFAULT_REFOCUS_SHAPE_WIDTH_US, ParameterTypes.Double, "Shaped 180&#176; Width [&#956;s] (=shape resolution, 1pt/&#956;s)")
    # Where the shaped pulses act, for the spin-echo timing: SIM (default)
    # Bloch-simulates the current shapes each run (see pulse_origins()); a
    # number sets the 90's origin as a fraction of P90sh from its envelope
    # centre and takes the 180 at its centre (0 = both centres, as in
    # LWG_1D-Image-Echo-Selective_H.py; EBURP2 simulates to +0.510).
    ExcitationOrigin = Parameter("ExOrigin", "SIM", ParameterTypes.String, "90 time origin: SIM (default) or fraction of P90sh from centre")
    # Defaults are a ONE-TIME approximate calculation from a calibrated hard
    # 90 pulse on the HP port (see _HARD_P90_WIDTH_US/_HARD_P90_AMPLITUDE/
    # _DEFAULT_RFASH0/_DEFAULT_RFASH1 above) -- these now scale power on the
    # LOW-POWER (LP) port (see run(), 'Switch to LOW-POWER TX port'). Use
    # LWG_Selective-Echo_H.py (the calibration-only pp, no imaging/
    # gradients) to find the real 90/180 condition via a nutation sweep
    # before trusting quantitative results from this sequence -- a wrong
    # flip angle here is why a selective image can just 'burn a hole'
    # rather than forming a clean echo: without coherent refocusing you
    # mostly destroy/saturate signal at that frequency instead.
    TXAmplitude90 = Parameter("RFAsh0", _DEFAULT_RFASH0, ParameterTypes.Double,
                              "Shaped 90&#176; TX Power [0&#8230;1.0 of LP max] -- default approx. from hard 90, see LWG_Selective-Echo_H.py to calibrate", RFA, min=0.0, max=1.0)
    TXAmplitude180 = Parameter("RFAsh1", _DEFAULT_RFASH1, ParameterTypes.Double,
                               "Shaped 180&#176; TX Power [0&#8230;1.0 of LP max] -- default approx. from hard 90, see LWG_Selective-Echo_H.py to calibrate", RFA, min=0.0, max=1.0)
    LPMaxFraction = Parameter("LPMaxFraction", _LP_MAX_FRACTION, ParameterTypes.Double, "LP Port Max as Fraction of HP [0&#8230;1.0] -- your measured value")

    # Gradients -- FPX/FPY/FPZ are the ONLY place per-axis calibration is
    # applied (via GradientMatrix() in run()); G1 is the single logical
    # gradient-strength knob used for both encode and readout lobes.
    G1 = Parameter("G1", 1.0, ParameterTypes.Double, "Gradient Strength [-1.0&#8230;1.0]")
    XGradNorm = Parameter("FPX", 1.0, ParameterTypes.Double, "X Grad Scaler [0.0&#8230;1.0]")
    YGradNorm = Parameter("FPY", 1.0, ParameterTypes.Double, "Y Grad Scaler [0.0&#8230;1.0]")
    ZGradNorm = Parameter("FPZ", 1.0, ParameterTypes.Double, "Z Grad Scaler [0.0&#8230;1.0]")
    # Probe fitted to the magnet -- no automatic detection is possible, so
    # this must be set MANUALLY to match what's actually mounted. Used only
    # for logging/downstream Hz-to-mm conversion (see report_probe_gradient()
    # above and leonmr/xpulse_imaging.py) -- has no effect on this pp's own
    # timing/hardware calls.
    Probe = Parameter("Probe", "HFX", ParameterTypes.String, "Probe on magnet [HFX=H/FX imaging(gradient-calibrated), Low Gamma=low-gamma(provisional)]")
    ProbeList = Parameter("ProbeList", "HFX,Low Gamma", ParameterTypes.String, "Probe Options")

    # Sequence specific
    GradientOnTime = Parameter("D71", 1000.0, ParameterTypes.Double, "Gradient Duration [&#956;s]")
    RampTime = Parameter("D70", 100.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s]")
    GradSettle = Parameter("D73", 100.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s]")
    Tau = Parameter("TAU", 20000, ParameterTypes.Int32, "&#964; [&#956;s]: from where the 90 acts to where the 180 acts; TE = 2&#964;")
    PreGrad = Parameter("D75", 100.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s]")
    Axis = Parameter("GradAxis", "z", ParameterTypes.String, "Gradient Axis")
    AxisList = Parameter("GradAxisList", "x,y,z,none", ParameterTypes.String, "Gradient Axes")

    # Mains-lock trigger -- OFF by default for imaging (see
    # mains_lock_trigger() docstring for why). Channel is unconfirmed for
    # X-Pulse specifically.
    UseMainsLock = Parameter("UseMainsLock", 0, ParameterTypes.Int32, "Emit Mains-Lock Trigger Before Sequence [0=Off(default),1=On]")
    MainsLockChannel = Parameter("MainsLockChannel", 2, ParameterTypes.Int32, "Mains-Lock ExternalTrigger Channel [1-3, unconfirmed for X-Pulse]")

    # Duty-cycle guard rails (see estimate_duty_cycles() docstring: these are
    # conservative, user-adjustable placeholders, not vendor-confirmed specs)
    MaxRFDuty = Parameter("MaxRFDuty", 0.05, ParameterTypes.Double, "Max RF Duty Cycle Warning Threshold [0&#8230;1.0]")
    MaxGradDuty = Parameter("MaxGradDuty", 0.10, ParameterTypes.Double, "Max Gradient Duty Cycle Warning Threshold [0&#8230;1.0]")

    # Phases (simple 2-step, since there's no composite-pulse phase cycle
    # to account for any more)
    PH1 = Parameter("PH1", "0,180", ParameterTypes.String, "Shaped 90&#176; Pulse Phase")
    PH2 = Parameter("PH2", "0", ParameterTypes.String, "Shaped 180&#176; Pulse Phase")
    PHRX = Parameter("PHRX", "0,180", ParameterTypes.String, "Acquisition Phase")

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

    # Total acquisition-window duration -- Receiver1()'s 'duration' argument
    # is the TOTAL window (points*dwell), NOT the per-point dwell.
    ReceiverTime = DW*(points+1)

    times = np.arange(0, points*DW, DW) / 1.0e6

    # Exact elapsed time of a shaped_pulse() call for the excitation/
    # refocusing pulses respectively -- see SHAPED_PULSE_FIXED_OVERHEAD
    # above for the derivation (this is an exact instruction-cost sum, not
    # an estimate). Used consistently in every surrounding wait so the echo
    # stays centred on TAU.
    ExcitationPulseWidth = P.P90sh + P.TXEnableTime + SHAPED_PULSE_FIXED_OVERHEAD
    RefocusPulseWidth = P.P180sh + P.TXEnableTime + SHAPED_PULSE_FIXED_OVERHEAD

    # Parsed once, outside the scan loop -- see generate_shape()/
    # parse_burp_coeffs() above. Excitation and refocusing pulses use
    # DIFFERENT published coefficient sets (E-BURP-1 vs RE-BURP), so they
    # are kept as separate pairs and each is only used if the matching
    # ExShape/RefocusShape is actually set to EBURP1/REBURP/BURP.
    ExBurpA = parse_burp_coeffs(P.ExBurpCoeffsA)
    ExBurpB = parse_burp_coeffs(P.ExBurpCoeffsB)
    RefocusBurpA = parse_burp_coeffs(P.RefocusBurpCoeffsA)
    RefocusBurpB = parse_burp_coeffs(P.RefocusBurpCoeffsB)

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
    # LWG_1D-Image-Echo-Selective_H's plateau-vs-window warning.
    L = echo_layout(P, ReceiverFilter, points)
    report_pulse_origins(P, L, comms)
    check_echo_layout(P, L, ReceiverFilter, comms)
    report_acquisition_advice(P, L, ReceiverFilter, points, comms)

    with sequential:

        # Mains-lock trigger, if enabled -- must come before the first pulse
        # event (manual 3.7.19). OFF by default; see mains_lock_trigger().
        mains_lock_trigger(P, comms)

        # Switch to the LOW-POWER (LP) TX port for these shaped pulses --
        # per your measurement, LP tops out at ~LPMaxFraction (default 10%)
        # of the high-power port's full scale, and the vendor's own long
        # shaped-pulse sequence (WET-FID_H.py) uses LP for exactly this
        # reason. This sequence's RF is 100% shaped pulses (no hard pulses
        # to switch back for), so LP is engaged once here, for the whole
        # experiment. Using the wrong (high-power) port at an uncalibrated
        # low relative-scale is the most likely reason the selective image
        # was 'burning a hole' instead of forming a clean echo -- see the
        # RFAsh0/RFAsh1 Parameter comments and design notes for more.
        Transmit1SelectPort(1,0)
        Transmit1LPEnable(1,1)
        Delay(10000) # relay settle -- same caution/value as the HP-path
                      # settle used elsewhere in this pp family; not
                      # vendor-confirmed as the true minimum for this
                      # specific transition, but this is a one-off setup
                      # cost, so kept conservative.

        Receiver1Preamp(128, P.ReceiverAttenuation)
        Receiver1Filter(200, ReceiverFilter)

        # Gradient Setup -- the ONLY place FPX/FPY/FPZ scale the gradients
        GradientMatrix(200,Matrix.T)

        Phases.Reset()

    comms.log("LP port engaged for shaped pulses -- LPMaxFraction={0:.2%} "
              "of HP full scale (your measured value; RFAsh0/RFAsh1 are "
              "relative to LP's OWN max, i.e. LPMaxFraction*HP). Pulse "
              "offset for the selective pulses: PulseOffset={1} Hz "
              "(applied on top of SF+O1={2:.6f} MHz)."
              .format(P.LPMaxFraction, P.PulseOffset, Frequency))

    # ---- Probe/gradient-calibration report (once, outside the scan loop) -
    report_probe_gradient(P, comms)

    # ---- Duty-cycle warnings (computed once, outside the scan loop) ------
    rf_on_time = ExcitationPulseWidth + RefocusPulseWidth
    grad_on_time = (P.PreGrad + 2*P.RampTime + P.GradientOnTime + P.GradSettle
                    + P.PreGrad + 2*P.RampTime + L['plateau'] + P.GradSettle)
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
                    # 90 delay -- the shaped excitation block's width
                    Delay(L['enc_call'])
                    # Encode Gradient -- unchanged
                    apply_gradient(P.Axis, P.GradientOnTime, P.RampTime, P.G1, P.GradSettle, P.PreGrad)
                    # Wait for the read lobe
                    safe_delay(L['read_call'] - L['enc_end'],
                               "gradient wait to read lobe", comms)
                    # Read Gradient: plateau 2*D71 + D70 centred on the echo
                    apply_gradient(P.Axis, L['plateau'], P.RampTime, P.G1, P.GradSettle, P.PreGrad)
                with sequential:
                    # Shaped 90 (excitation) pulse -- gradients are off here,
                    # so this selects a resonance (chemical shift), not a
                    # spatial slice. PulseOffset targets this pulse (and the
                    # refocusing pulse below) at the desired resonance,
                    # independent of the sequence-wide O1.
                    shaped_pulse(P.P90sh, ph["PH1"], P.ExcitationShape, P.TXAmplitude90, P.TXEnableTime, Frequency, P.PulseOffset, ExBurpA, ExBurpB)
                    # TAU -- from where the 90 acts to the 180's centre
                    safe_delay(L['ref_start'] - L['exc_w'],
                               "RF first-TAU wait", comms)
                    # Shaped 180 (refocusing) pulse
                    shaped_pulse(P.P180sh, ph["PH2"], P.RefocusShape, P.TXAmplitude180, P.TXEnableTime, Frequency, P.PulseOffset, RefocusBurpA, RefocusBurpB)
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
                    # as in LWG_1D-Image-Echo-Selective_H.
                    Delay(ReceiverFilter.dead_time)
                    Receiver1(ReceiverTime, points)

        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))
        comms.log("Encode Time %s" % (P.GradientOnTime))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. Claude - 04/08/26 (v1.0, SUPERSEDED) - Initial version, adapted from
#    LWG_1D-Image-Echo_H.py (v3.0) by replacing the hard 90 pulse and
#    composite 90-270 refocusing pulse with independent shaped
#    (Transmit1ShapedPulse) excitation and refocusing pulses, using the
#    shaped-pulse pattern proven in the vendor's WET-FID_H.py (Default
#    pps). This version required an external .csv shape file ('GAUSS201')
#    to already exist on the X-Pulse hardware computer.
# 2. Claude - 04/08/26 (v2.0, THIS VERSION) - ON-THE-FLY SHAPE SYNTHESIS:
#    you confirmed you don't have eBURP1/REBURP shape files, so
#    Transmit1ShapedPulse() + external .csv is replaced with
#    generate_shape()/shaped_pulse(), which synthesise the RF envelope in
#    Python and drive it into the pulse step-by-step (1 us/step) via
#    Transmit1SetScale (amplitude) + Channel1SetBasePhase (phase) run in
#    parallel with a single continuous Transmit1(duration) call -- the same
#    technique already proven for the WURST-20 pulse in your 'sequence
#    elements.py' template (there: amplitude+frequency; here:
#    amplitude+phase). 'GAUSSIAN' (new default for both ExShape/RefocusShape,
#    replacing 'GAUSS201') and 'SINC' are exact, closed-form, ready to use.
#    'EBURP1'/'REBURP'/'BURP' reconstruct a genuine Geen &amp; Freeman (1991)
#    Fourier-series pulse IF you supply BurpCoeffsA/BurpCoeffsB (new string
#    Parameters, empty by default) -- I deliberately did NOT hard-code
#    published BURP coefficients from memory, since I don't have a verified
#    copy of the original table and didn't want to risk silently shipping
#    wrong numbers for something that drives real RF hardware;
#    generate_shape() raises a clear, specific error instead if you select
#    EBURP1/REBURP without filling these in. Also added mains-lock support
#    (see item 3) for consistency with the rest of the imaging family.
#    Everything else (gradient encode/decode structure, apply_gradient(),
#    safe_delay() guards, dead-time handling, duty-cycle warnings, CRLF
#    line endings) is carried over unchanged. See the design notes at the
#    top of this file for the chemical-shift-vs-slice-selectivity
#    distinction.
# 3. Claude - 04/08/26 - MAINS LOCK: added UseMainsLock/MainsLockChannel
#    parameters and mains_lock_trigger(), called at the very start of the
#    first 'with sequential:' block. Defaults to OFF (UseMainsLock=0), per
#    your instruction -- see mains_lock_trigger() docstring for the
#    reasoning. MainsLockChannel is a Parameter, not hard-coded, since the
#    manual doesn't list an X-Pulse row for the mains-lock trigger channel.
# 4. Claude - 04/08/26 (v3.0, THIS VERSION) - REAL EBURP1/REBURP
#    COEFFICIENTS: you provided the actual Geen &amp; Freeman (1991)
#    coefficient tables (Table 2, E-BURP-1; Table 8, RE-BURP), so:
#      a) Fixed a validation bug in generate_shape(): it previously
#         required BOTH BurpCoeffsA and BurpCoeffsB to be non-empty before
#         reconstructing an EBURP1/REBURP/BURP shape. RE-BURP is purely
#         real (amplitude/0-180-phase only, no B_n terms in the published
#         table) -- requiring a non-empty B array made it impossible to
#         ever select REBURP correctly. Now only the A (cosine)
#         coefficients are required; missing/empty B is correctly treated
#         as all-zero.
#      b) Split the single BurpCoeffsA/BurpCoeffsB pair into two pairs --
#         ExBurpCoeffsA/ExBurpCoeffsB (used when ExcitationShape is
#         EBURP1/BURP) and RefocusBurpCoeffsA/RefocusBurpCoeffsB (used when
#         RefocusShape is REBURP/BURP) -- since E-BURP-1 and RE-BURP are
#         different pulses with different coefficients; the previous
#         single shared pair could not represent both at once.
#      c) Pre-populated real defaults: ExBurpCoeffsA/B from Table 2's
#         nmax=8 column (the most complete fit given in the paper),
#         RefocusBurpCoeffsA from Table 8's Np=256 column (RefocusBurpCoeffsB left
#         empty -- correctly so, see (a)). ExcitationShape/RefocusShape now
#         default to 'EBURP1'/'REBURP' (previously 'GAUSSIAN'/'GAUSSIAN',
#         used as a stand-in while coefficients were unavailable).
#      d) Sanity-checked the reconstructed envelopes numerically before
#         shipping: RE-BURP reconstructs as expected for a refocusing
#         pulse (symmetric about the pulse centre); E-BURP-1 reconstructs
#         asymmetric, matching its known literature behaviour (E-BURP-1 is
#         intentionally asymmetric so magnetization outside the excited
#         band returns to +z rather than to some other net phase).
#         'GAUSSIAN'/'SINC' remain available as a simpler, coefficient-free
#         fallback if you ever want one.
# 5. Claude - 04/08/26 (v4.0, THIS VERSION) - You reported the selective
#    image just 'burned a hole' at the target frequency rather than forming
#    a clean image. Diagnosis/fixes:
#      a) LOW-POWER PORT: v1.0-v3.0 left the transmitter on the HIGH-power
#         port (set once, at the top, for the whole sequence) and applied
#         RFAsh0/RFAsh1=0.10 there -- i.e. an UNCALIBRATED 10% of full HIGH
#         power for a multi-millisecond shaped pulse. You confirmed the
#         selective pulses should instead use the LOW-power port (which
#         tops out at ~10% of HP), matching the vendor's own long-shaped-
#         pulse sequence (WET-FID_H.py). Added the LP switch in run()'s
#         setup block (new LPMaxFraction Parameter documents the ~10%
#         relationship). This is the most likely root cause of the
#         hole-burning: at the wrong power on the wrong port, the pulses
#         almost certainly delivered a badly wrong flip angle, so instead
#         of a coherent 90-180 spin echo you got something closer to
#         partial saturation/dephasing at that frequency -- which looks
#         exactly like a 'hole' rather than a clean, refocused signal.
#      b) NEW PulseOffset PARAMETER: added a dedicated Hz offset, applied
#         ONLY during the two shaped pulses (via Channel1SetFrequency,
#         set before each shaped pulse and restored immediately after --
#         see SHAPED_PULSE_FIXED_OVERHEAD/shaped_pulse()), separate from
#         the sequence-wide O1. Acquisition stays referenced to SF+O1;
#         PulseOffset is the one clear, dedicated place to target/calibrate
#         which resonance the selective pulses act on, per your request
#         that all frequency-selective pps have this. Added to
#         sequence_basic() so it's prominent in the parameter list.
#      c) EXACT PULSE-WIDTH ACCOUNTING: replaced the previous approximate
#         '+6'/'+5' fixed-overhead guesses (used when estimating a
#         shaped_pulse() call's elapsed time, for centring the echo on TAU)
#         with an exact instruction-cost sum, SHAPED_PULSE_FIXED_OVERHEAD=14
#         (verified against the same accounting method used successfully in
#         LWG_1D-Image-Echo_H.py's ninety270()/RefocusPulseWidth). Also
#         confirmed numerically that 'with parallel:' branches do NOT need
#         to be exactly equal-duration for this framework to work (the
#         block's real time is the max of its branches) -- so this was a
#         precision improvement, not a fix for a compile-breaking bug.
#      d) RFAsh0/RFAsh1 bumped from 0.10 to 0.30 as a more reasonable (but
#         still explicitly UNCALIBRATED) LP-relative starting point --
#         calibrate for real with LWG_Selective-Echo_H.py before trusting
#         quantitative flip angles.
# 2. Claude - 06/08/26 - PROBE SELECTOR: added a Probe Parameter ('HFX'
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
# 3. Claude - 07/08/26 - Same treatment as LWG_Selective-Echo_H.py v3.0
#      (see that file's changelog for the full story): added
#      _EBURP2_TABLE_B1/_REBURP_TABLE_B1 (1000-point signed b1(tau) tables,
#      transcribed directly from real Bruker TopSpin shape-file exports)
#      and _resample_burp_table() -- generate_shape()'s 'EBURP2'/'REBURP'
#      paths now resample these exact tables instead of the previous
#      hand-entered Fourier-coefficient reconstruction. ExShape/
#      RefocusShape default to 'EBURP2'/'REBURP' accordingly; EBURP1/BURP
#      (coefficient-based) remain available for a custom shape.
#      Also added shape_integration_factor() (COHERENT/signed mean, not
#      mean(|amp|) -- see LWG_Selective-PulseAcquire_H.py's changelog for
#      why the signed profile matters) and a one-time import-time
#      calculation of RFAsh0/RFAsh1's defaults from a calibrated hard 90
#      (previously a flat, explicitly-UNCALIBRATED 0.30 for both).
#      CROSS-VALIDATION: shape_integration_factor() on each table
#      reproduces that shape file's own quoted SHAPE_INTEGFAC to 6
#      significant figures (EBURP2: 6.102960E-02, REBURP: 7.981016E-02),
#      and the resulting defaults give a clean 90/180 degree on-resonance
#      rotation in leonmr/bloch_sim.py.
# 14. Claude - 10/08/26 - FIXED time_calculation(): the reported 'Sequence
#     Time' was a bare P90sh+P180sh+Tau*2+points*DW guess that omitted
#     RecycleDelay (RD, by far the dominant term) AND every gradient
#     timing parameter entirely (found while auditing every pp file's
#     time_calculation() after you reported the reported time never
#     reflecting real parameters). Rewrote to derive the actual per-scan
#     time from run()'s real structure: the pulse/gradient event is TWO
#     PARALLEL branches (gradient timing vs shaped-RF timing) inside a
#     'with parallel:' block, whose real elapsed time is the MAX of the
#     two branches (not their sum) -- each branch total is now computed by
#     summing every Delay()/duration argument in that branch, term for
#     term, matching run() exactly. Verified via the mock harness: hand-
#     derived and code-computed totals agree to the last decimal
#     (2211412.0us at default Parameters).
#
# 15. Claude - 18/08/26 - Added a ProbeList Parameter ("HFX,Low Gamma")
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
# 16. Claude - 18/08/26 - Added Probe and Dead1 to sequence_basic() at
#    your request, so both already-existing Parameters show up in
#    SpinFlow's quick "basic parameters" panel rather than requiring the
#    full parameter list to find/set them. No change to the Parameters
#    themselves or to timing/hardware calls.
# 17. Claude - 15/09/26 - LOW GAMMA CALIBRATION SURFACED TO THE OPERATOR.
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
# ---- Copied 03/12/2026 to LWG_1D-Image-Echo-Selective-Centred_H.py; entries below apply to the copy ----
#
# 18. Claude - 03/12/26 - v1.0 of LWG_1D-Image-Echo-Selective-Centred_H.py, copied from
#     LWG_1D-Image-Echo-Selective_H.py v4.5 (left untouched). Timing traced with
#     tools/pp_visualizer.py showed the gradient echo 8770 us after the spin
#     echo (the gradient branch's waits did not allow for the 5-10 ms shaped
#     pulses), the receiver opening 225 us after it, k=0 at 83% of the
#     window, and 79% of a default window (NP 1024, 10 us dwell) sampled off
#     the 2.2 ms read plateau. Changes, all driven by the new echo_layout():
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
#     g) The spin echo is timed from where the shaped pulses act, not
#        from their envelope centres: pulse_origins() Bloch-simulates the
#        90 and 180 at the band centre (cached) and echo_layout() places
#        the 180 TAU after the 90 acts. New ExOrigin Parameter (SIM by
#        default; a fraction of P90sh sets the 90 by hand, 0 = v4.5's
#        envelope centres); TAU's description now says what it spans.
#        With the default EBURP2/REBURP the 180 moves 2543 us later and
#        the B0 / chemical-shift echo, which sat 2537 us before k=0, now
#        coincides with it.
#     Verified in the mock harness: gradient echo, point NP/2 and
#     read-plateau centre coincide (to 0.01 us) with the computed spin
#     echo for several TAU/P90sh/P180sh/D71/D70/NP/Filter/shape settings;
#     a separate Bloch simulation of the whole traced 90-TAU-180 train
#     puts the echo of a band-centre line within 0.2 us of them for
#     EBURP2, EBURP1, GAUSSIAN and SINC; and the traced scan differs from
#     time_calculation() only by the fixed one-off set-up block. Not yet
#     run on the instrument.
#
# -----------------------------------------------------------------------------
