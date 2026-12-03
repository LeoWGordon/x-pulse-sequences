#-------------------------------------------------------------------------------
# Name:         DPFGSE_HX.py
# Purpose:      Double Pulse-Field Gradient Stimulated Echo pulse sequence
#               on the {H/F} channel, with GARP decoupling on the {X} channel.
#
# Reference:    J. Mag. Res., 1997, 125, 372-375
#
# Authors:      RJB
#
# Created:      00/00/2024
# Copyright:    (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:      1.0
#
# Changes/Modifications: At end of file
#-------------------------------------------------------------------------------

from firebird import *
from firebird.applications import *
import numpy as np
import time

global BLP
BLP = 1

def get_permutation(ds, ns, nb):
    first_scans = []
    scans_to_save = []
    for n in range(ds+ns):
        if (n-ds)%(ns/nb) == 0 and n >=ds-1:
            first_scans.append(n)
        if (n-ds+1)%(ns/nb) == 0 and n >ds-1:
            scans_to_save.append(n)
    return first_scans, scans_to_save

def scan_data_flip_imag(data):
    '''
    Flip the sign of the imaginary component of data acquired from spectrometer.
    This is done to account for the flip of the orientation when oversampling
    as this causes a reversal of the frequencies in the acquisition
    
    Parameters
    ==========
    data    : Interleaved real imaginary data from wait_for_data function
              
    Returns
    =======
    rotated_data  : Data rotated output in same format as input data
    '''
    re = data[::2]
    im = data[1::2]

    data[1::2] = -data[1::2]
    
    return data

class CallBack1D(object):
#   Callback to handle one-dimensional sequences, _H & _HX (NOT NBlock compatible)
    def __init__(self, Params, comms, ReceiverFilter, jcamp_meta, template):
        
        self.comms = comms                                      # comms to the clients
        self.P = Params
        self.NS = self.P.NumScans
        self.NBlock = self.P.NumScans                           # default NBLOCK to NS
        self.jcamp_meta = jcamp_meta
        self.template = template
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
          
        self.dummys = range(self.DS)                            # dummy scan
        self.first_scans, self.scan_to_save = get_permutation(self.DS, self.NS, self.NBlock) 
        self.final_scan = (self.DS + self.NS) - 1               # last scan in sequence    

    def process_data(self, scan, data):
        scan_data, clipped = data
        if (self.P.FrequencyBase > 66.6):                       # for data acquired on HyB (SF > 66.6 MHz)
            scan_data = scan_data_flip_imag(scan_data)
        scaled_data = np.int32(np.round(scan_data / self.rcv_filter.gain))
        
        if (clipped.value == 1):                                # clipped
            self.comms.log(">>>>> !! Data is Clipped!! <<<<<")
        elif (clipped.value == 100):
            self.comms.log(">>>>> !! IPC failed!! <<<<<")

        self.acc_data = np.array(scaled_data)
        
        if scan in self.dummys:                                 # sort out dummy scan
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped,
                is_last_update=False, metadata={"DummyScan":"true"})
        elif (scan not in self.scan_to_save):
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped, 
                                 metadata={"JCAMP":self.jcamp_meta, "jc_template":"{0}".format(self.template), "nosave":"true","Preview":2})
            if scan==self.final_scan:
                self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=False, is_last_update=(scan==self.final_scan),
                                metadata={"JCAMP":self.jcamp_meta, "jc_template":"{0}".format(self.template)})
        else:                                                   # scans_per_block'th scan, This data will be saved accumulator will be reset
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped, is_last_update=(scan==self.final_scan),
                            metadata={"JCAMP":self.jcamp_meta, "jc_template":"{0}".format(self.template), "Preview":2})
            self.acc_data = None
        if scan == (self.DS+self.NS-1):
            self.end_time = time.time()
            self.comms.log("seqTime DPFGSTE_HX Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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
    
    t_scanTime = ( 261 + P.RecycleDelay + 3*(P.TXEnableTime + P.P90)
                  + 2*(P.PreGrad + 2*P.RampTime + P.GradientOnTime + P.GradSettle)
                  + P.DiffDelta + P.EddyCurrentDelay + P.Dead1 + ReceiverFilter.dead_time
                  + P.ReceiverPoints*ReceiverFilter.dwell )

    t_acqTime = 20710 + t_scanTime * (P.NumScans + P.DS)

    return t_acqTime

def sequence_description():
    
    seq_desc = "Double Pulse-Field Gradient STimulated Echo pulse sequence, on the {H/F} channel, with GARP decoupling on the {X} channel."
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,NP,Filter,D71,D74,G1,GradAxis"
    
    return basic

@ParameterBlock
class Parameters:

    Sequence = Parameter("Sequence", "DPFGSTE_HX", ParameterTypes.String, "Sequence Name")
    
    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")
    
    ReceiverPoints = Parameter("NP", 32768, ParameterTypes.Int32, "Acquisition Points")
    ReceiverAttenuation = Parameter("RA", 30, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]")
    Filter = Parameter("Filter", "5000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 8, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 4, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100.0, ParameterTypes.Double, "Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [s]",
                              RD, min=100000, max=1800000000)
    
    # Hard pulses
    P90 = Parameter("P90", 10.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, 
                            "H/F TX Power [0.0&#8230;1.0]", RFA, min=0.0, max=1.0)
    
    # Decoupling
    FrequencyBaseX = Parameter("SFD", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1D", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")
    P20D = Parameter("P90XD", 87.0, ParameterTypes.Double, "Decoupler 90&#176; Pulse Width [&#956;s]")
    TXAmplitudeD = Parameter("RFAXD", 0.07, ParameterTypes.Double, "Decoupler TX Power [0.0&#8230;1.0]")
    
    # Gradients
    Gx_max = Parameter("Gx_max", 0.01, ParameterTypes.Double, "x-Axis Gradient Strength [T/m]")
    Gy_max = Parameter("Gy_max", 0.01, ParameterTypes.Double, "y-Axis Gradient Strength [T/m]")
    Gz_max = Parameter("Gz_max", 0.05, ParameterTypes.Double, "z-Axis Gradient Strength [T/m]")
    
    G1 = Parameter("G1", 1.00, ParameterTypes.Double, "Gradient Strength [-1.0&#8230;1.0]")
    G2 = Parameter("G2", -0.13, ParameterTypes.Double, "Spoil Gradient Strength [-1.0&#8230;1.0]")
    G3 = Parameter("G3", -0.17, ParameterTypes.Double, "Spoil Gradient Strength [-1.0&#8230;1.0]")
    G4 = Parameter("G4", -0.15, ParameterTypes.Double, "Spoil Gradient Strength [-1.0&#8230;1.0]")

    RampTime = Parameter("D70", 500.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s]")
    GradientOnTime = Parameter("D71", 4000.0, ParameterTypes.Double, "Gradient Duration [&#956;s]")
    GradSpoil = Parameter("D72", 1000.0, ParameterTypes.Double, "Gradient Homospoil Duration [&#956;s]")
    GradSettle = Parameter("D73", 500.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s]")
    DiffDelta = Parameter("D74", 20000.0, ParameterTypes.Double, "Diffusion Time (&#916;) [&#956;s]")
    PreGrad = Parameter("D75", 500.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s]")

    # Soft/Selective pulses
    
    # Special acquisition
    
    # Sequence specific
    Axis = Parameter("GradAxis","z", ParameterTypes.String,"Gradient Axis")
    AxisList = Parameter("GradAxisList","x,y,z,none", ParameterTypes.String,"Gradient Axes")

    EddyCurrentDelay = Parameter("D80", 5000.0, ParameterTypes.Double, "Eddy Current Delay (T&#8337;) [&#956;s]")
    
    # Phases
    P1Phase = Parameter("PH1","0,90,180,270", ParameterTypes.String,"p1 RF-Pulse Phase")
    P2Phase = Parameter("PH2","0", ParameterTypes.String,"p2 RF-Pulse Phase")
    P3Phase = Parameter("PH3","180,270", ParameterTypes.String,"p3 RF-Pulse Phase")
    P4Phase = Parameter("PH4","180,180,180,180,0,0,0,0", ParameterTypes.String,"p4 RF-Pulse Phase")
    P5Phase = Parameter("PH5","0", ParameterTypes.String,"p5 RF-Pulse Phase")
    P6Phase = Parameter("PH6","0", ParameterTypes.String,"p6 RF-Pulse Phase")
    P7Phase = Parameter("PH7","0", ParameterTypes.String,"p7 RF-Pulse Phase")
    RXPhase = Parameter("PHRX","0,0,180,180,180,180,0,0", ParameterTypes.String,"Acquisition Phase")

def run(comms):

    P = Parameters

    if (P.Axis == 'none'):

        axis = 0

        Matrix = np.array([
                [  0,  0,  0],
                [  0,  0,  0],
                [  0,  0,  0]
                ])

        grad = 0.0

    elif (P.Axis == 'x'):

        axis = 1

        Matrix = np.array([
                [1.0,  0,  0],
                [  0,  0,  0],
                [  0,  0,  0]
                ])

        grad = abs(P.G1 * P.Gx_max)     # Calculation of Absolute x-axis Gradient Strength [T/m]

    elif (P.Axis == 'y'):

        axis = 2

        Matrix = np.array([
                [  0,  0,  0],
                [  0,1.0,  0],
                [  0,  0,  0]
                ])

        grad = abs(P.G1 * P.Gy_max)     # Calculation of Absolute y-axis Gradient Strength [T/m]

    elif (P.Axis == 'z'):

        axis = 3

        Matrix = np.array([
                [  0,  0,  0],
                [  0,  0,  0],
                [  0,  0,1.0]
                ])

        grad = abs(P.G1 * P.Gz_max)     # Calculation of Absolute z-axis Gradient Strength [T/m]

    else:
        exit()
    
    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)

    Channel1SetFrequency(10.0, Frequency)
    Channel1RestartSynth(10.0)
    
    FrequencyX = P.FrequencyBaseX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyBaseX * P.TxPPMX * 1.0e-6)

    Channel2SetFrequency(10.0, FrequencyX)
    Channel2RestartSynth(10.0)
    
    ReceiverFilter = Filter(P.Filter)
    ReceiverTime = ReceiverFilter.dwell*(P.ReceiverPoints+0.99)

    P1Phase = PhaseListContainer(P.P1Phase)
    P2Phase = PhaseListContainer(P.P2Phase)
    P3Phase = PhaseListContainer(P.P3Phase)
    P4Phase = PhaseListContainer(P.P4Phase)
    P5Phase = PhaseListContainer(P.P5Phase)
    P6Phase = PhaseListContainer(P.P6Phase)
    P7Phase = PhaseListContainer(P.P7Phase)
    RXPhase = PhaseListContainer(P.RXPhase)

    GARP = CPD.make_GARP(P.P20D)
    GARP_length = GARP.get_supercycle_length()
    GARP_pulses = GARP.get_supercycle_events()
    CPD_events = GARP.get_supercycle()
    
    CPD_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/GARP_length)
    dead_time_blocks = np.int(np.ceil((ReceiverFilter.dead_time + P.Dead1 + 100.0) / GARP_length) + 1)

    comms.log("GARP Length : %s" %str(GARP_length))
    comms.log("GARP durations" + str(np.sum([duration for duration,phase in CPD_events])))
    comms.log("GARP Pulses" + str(GARP_pulses))
    comms.log("CPD on time " + str((GARP_length + GARP_pulses*0.025)))

    points = P.ReceiverPoints
    times = np.arange(0, points*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1.0e6

    def jcamp_meta():
        global BLP
        if BLP == 1:
            me_mod = 4
            jc_blp = -2*int(round((((ReceiverFilter.dead_time/2.0)+P.Dead1)/ReceiverFilter.dwell),0))
        else:
            me_mod = 0
            jc_blp = 0
        jc_data = ["jc_sf={0}".format(Frequency),
                "jc_sf_txppm={0}".format(Frequency+(P.FrequencyBase*P.TxPPM*1.0e-6)),
                "ME_mod={0}".format(me_mod),
                "jc_blp={0}".format(jc_blp),
                "jc_grad={0}".format(grad),
                "jc_axis={0}".format(P.Axis),
                "jc_bigDELTA={0}".format(P.DiffDelta / 1000),
                "jc_smallDELTA={0}".format((P.GradientOnTime + P.RampTime) / 1000),
                "jc_ns=1"
                    ] 
        return jc_data

    comms.log("Sequence Time: {0}".format(time_calculation(Parameters)))
    
    template = "JCamp1D_Diffusion"      # JCAMP-DX Template = "JCamp1D_Diffusion.txt"
    seqAcqu = CallBack1D(Parameters, comms, ReceiverFilter, jcamp_meta(), template)
   
    def RecvCallback(acqData, scan):
        seqAcqu.process_data(scan, acqData)

    d1 = ( (P.DiffDelta/2.0) - 2*(P.TXEnableTime + P.P90)
          - P.GradientOnTime - P.GradSpoil - 2*(P.PreGrad + 2*P.RampTime + P.GradSettle) )

    d2 = ( P.EddyCurrentDelay - (P.PreGrad + 2*P.RampTime + P.GradSpoil + P.GradSettle) )

    with sequential:

        Transmit1SelectPort(1.0, 1)
        Transmit1LPEnable(1.0, 0)
        Delay(10000)    # This is required for changing the relay state from tune mode
        
        Transmit1SetScale(5.0, P.TXAmplitude)
        
        Transmit2SelectPort(1.0, 1)
        Transmit2LPEnable(1.0, 0)
        Delay(10000)    # This is required for changing the relay state from tune mode

        Transmit2SetScale(5.0, P.TXAmplitudeD)

        Receiver1Preamp(128, P.ReceiverAttenuation)
        Receiver1Filter(200, ReceiverFilter)
        
        Receiver2Preamp(128, 75)

        # Gradient Setup
        GradientMatrix(200, Matrix.T)

        P1Phase.Reset()
        P2Phase.Reset()
        P3Phase.Reset()
        P4Phase.Reset()
        P5Phase.Reset()
        P6Phase.Reset()
        P7Phase.Reset()
        RXPhase.Reset()
        
    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans, P.NumScans+P.DS):
            
            if seqScans == P.DS:
                P1Phase.Reset()
                P2Phase.Reset()
                P3Phase.Reset()
                P4Phase.Reset()
                P5Phase.Reset()
                P6Phase.Reset()
                P7Phase.Reset()
                RXPhase.Reset()
            
            p1_Phase = P1Phase.Inc()
            p2_Phase = P2Phase.Inc()
            p3_Phase = P3Phase.Inc()
            p4_Phase = P4Phase.Inc()
            p5_Phase = P5Phase.Inc()
            p6_Phase = P6Phase.Inc()
            p7_Phase = P7Phase.Inc()
            RX_Phase = RXPhase.Inc()

            Channel1SetFrequency(10.0, Frequency)
            Channel1SetBasePhase(10.0, 0)
            Channel1RestartSynth(10.0)

            Channel2SetFrequency(10.0, FrequencyX)
            Channel2SetBasePhase(10.0, 0)
            Channel2RestartSynth(10.0)

            Receiver1FilterFlush(200, ReceiverFilter)

            # RD
            Delay(P.RecycleDelay-5.0e5-4.0)

            # p1 [P90]
            Channel1SetBasePhase(3.0, p1_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            Delay(P.PreGrad-2.0)

            # g1 [G1]
            GradientSlewRate = abs(P.G1/P.RampTime)
            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradientOnTime)

            Delay(P.GradSettle-5.0)

            # p2 [P90]
            Channel1SetBasePhase(3.0, p2_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            Delay(P.PreGrad-2.0)

            # g2 [G2] spoil
            GradientSlewRate = abs(P.G2/P.RampTime)
            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G2)
                Delay(P.GradSpoil)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G2)
                Delay(P.GradSpoil)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G2)
                Delay(P.GradSpoil)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradSpoil)
            
            Delay(P.GradSettle-5.0)

            # d1
            Delay(d1)

            # p3 [P90]
            Channel1SetBasePhase(3.0, p3_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            Delay(P.PreGrad-2.0)

            # g3 [G1]
            GradientSlewRate = abs(P.G1/P.RampTime)
            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradientOnTime)

            Delay(P.GradSettle-1.0)

            Delay(P.PreGrad-1.0)

            # g4 [G1]
            GradientSlewRate = abs(P.G1/P.RampTime)
            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradientOnTime)
            
            Delay(P.GradSettle-5.0)

            # p4 [P90]
            Channel1SetBasePhase(3.0, p4_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            Delay(P.PreGrad-2.0)

            # g6 [G3] spoil
            GradientSlewRate = abs(P.G3/P.RampTime)

            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G3)
                Delay(P.GradSpoil)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G3)
                Delay(P.GradSpoil)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G3)
                Delay(P.GradSpoil)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradSpoil)
            
            Delay(P.GradSettle-5.0)

            # d1
            Delay(d1)

            # p5 [P90]
            Channel1SetBasePhase(3.0, p5_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            # g7 [G1]
            GradientSlewRate = abs(P.G1/P.RampTime)
            Delay(P.PreGrad-1.0)
            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradientOnTime)
            
            Delay(P.GradSettle-5.0)

            # p6 [P90]
            Channel1SetBasePhase(3.0, p6_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            Delay(P.PreGrad-2.0)

            # g8 [G4] spoil
            GradientSlewRate = abs(P.G4/P.RampTime)
            if (axis == 1):     # x-axis
                Gradient1SlewRate(1.0, GradientSlewRate)
                Gradient1(P.RampTime, P.G4)
                Delay(P.GradSpoil)
                Gradient1(P.RampTime, 0)
                Gradient1(1.0, 0)
            elif (axis == 2):   # y-axis
                Gradient2SlewRate(1.0, GradientSlewRate)
                Gradient2(P.RampTime, P.G4)
                Delay(P.GradSpoil)
                Gradient2(P.RampTime, 0)
                Gradient2(1.0, 0)
            elif (axis == 3):   # z-axis
                Gradient3SlewRate(1.0, GradientSlewRate)
                Gradient3(P.RampTime, P.G4)
                Delay(P.GradSpoil)
                Gradient3(P.RampTime, 0)
                Gradient3(1.0, 0)
            else:
                Delay(2.0 + 2*P.RampTime + P.GradSpoil)
            
            Delay(P.GradSettle-5.0)

            # d2
            Delay(d2)

            # p7 [P90]
            Channel1SetBasePhase(3.0, p7_Phase)
            Transmit1BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1.0)

            # acq & GARP
            Transmit2BlankingOn(1.0)
            with parallel:
                with sequential:
                    Channel1SetBasePhase(1.0, 0)
                    Receiver1Phase(1.0, RX_Phase)
                    Delay(P.Dead1-4.0)
                    Delay(ReceiverFilter.dead_time)
                    Receiver1(1.0, P.ReceiverPoints)
                with sequential:
                    for i in range(dead_time_blocks):
                        with parallel:
                            with sequential:
                                Transmit2(GARP_length + 0.1)
                            with sequential:
                                for duration, phase in CPD_events:
                                    Channel2SetBasePhase(duration, phase)
            with repeat(np.int(CPD_Blocks)):
                with parallel:
                    with sequential:
                        Transmit2(GARP_length + 0.1)
                    with sequential:
                        for duration, phase in CPD_events:
                            Channel2SetBasePhase(duration, phase)
            Transmit2BlankingOff(1.0)

        Delay(5.0e5)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points, 32, scan=seqScans, circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
#  1. RJB - 05/10/24 - Initial Version for X-Pulse, SpinFlow 3.3.0.5
#  2. RJB - 09/01/25 - addition of 'def scan_data_flip_imag(data):' to support HyB / X-Pulse90
#  3. 
# 
# -----------------------------------------------------------------------------