#-------------------------------------------------------------------------------
# Name:        J-PGSE_HX.py
# Purpose:     Pulsed Gradient Spin Echo X-Pulse work-flow software
#              with J-coupling compensation 
#
# Author:      CM
#
# Created:     05/08/2020
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2013-
# Version:     1.0
#
# Changes/Modifications: At end of file
#      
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
#   Callback to handle one-dimensional sequences, _H & _HX (NOT NBlock compatible)
    def __init__(self, Params, comms, ReceiverFilter, jcamp_meta):
 
        self.comms = comms                                      # comms to the clients
        self.P = Params
        self.NS = self.P.NumScans
        self.NBlock = self.P.NumScans                           # default NBLOCK to NS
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
          
        self.dummys = range(self.DS)                            # dummy scan
        self.first_scans, self.scan_to_save = get_permutation(self.DS, self.NS, self.NBlock) 
        self.final_scan = (self.DS + self.NS) - 1               # last scan in sequence    

    def process_data(self, scan, data):
        scan_data, clipped = data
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
                                 metadata={"JCAMP":self.jcamp_meta, "nosave":"true","Preview":2})
            if scan==self.final_scan:
                self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=False, is_last_update=(scan==self.final_scan),
                                metadata={"JCAMP":self.jcamp_meta})
        else:                                                   # scans_per_block'th scan, This data will be saved accumulator will be reset
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped, is_last_update=(scan==self.final_scan),
                            metadata={"JCAMP":self.jcamp_meta, "Preview":2})
            self.acc_data = None
        if scan == (self.DS+self.NS-1):
            self.end_time = time.time()
            self.comms.log("seqTime J-PGSE_HX Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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
    DW = ReceiverFilter.dwell
    
    t_scanTime = ( 234 + P.RecycleDelay + 4*(P.TXEnableTime + 1.5*P.P90)
                 + 4*(P.GradientOnTime+2*P.RampTime+P.GradSettle)
                 + 4*P.PreGrad + P.DiffDelta + ( DW * P.ReceiverPoints ))
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():
    
    seq_desc = "J-coupling compensated Pulsed-field Gradient Spin Echo sequence on the {X} channel, with gated MLEV16 decoupling on the {H/F} channel.\nUsed for measurement of diffusion constants. "
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,NP,Filter,D71,D74,G1"
    
    return basic

@ParameterBlock
class Parameters:

	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "J-PGSE_HX", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,NP,Filter,D71,D74,G1", ParameterTypes.String, "List of basic parameters") 
    
    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")
    
    ReceiverPoints = Parameter("NP", 32768, ParameterTypes.Int32, "Acquisition Points")
    ReceiverAttenuation = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0&#8230;78dB]")
    Filter = Parameter("Filter", "10000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 4, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 4, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 0.0, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [s]",
                              RD, min=100000, max=2000000000)
    
    # Hard pulses
    P90 = Parameter("P90", 10.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    P180 = Parameter("P180", 20.0, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, 
                            "H/F TX Power [0.0..1.0]", RFA, min=0.0, max=1.0)
    
    # Decoupling
    FrequencyX = Parameter("SFD", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1D", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")
    P20D = Parameter("P90XD", 87.0, ParameterTypes.Double, "Decoupler 90&#176; Pulse Width [&#956;s]")
    TXAmplitudeD = Parameter("RFAXD", 0.07, ParameterTypes.Double, "Decoupler TX Power [0.0&#8230;1.0]")
    
    # Gradients
    G1 = Parameter("G1", 1.0, ParameterTypes.Double, "Gradient Strength [-1.0&#8230;1.0]")
    
    # Soft/Selective pulses
    
    # Special acquisition
    
    # Sequence specific
    GradientOnTime = Parameter("D71", 4000.0, ParameterTypes.Double, "Gradient Duration [&#956;s]")
    RampTime = Parameter("D70", 500.0, ParameterTypes.Double, "Gradient Ramp Time [&#956;s]")
    GradSettle = Parameter("D73", 100.0, ParameterTypes.Double, "Gradient Settling Duration [&#956;s]")
    DiffDelta = Parameter("D74", 20000.0, ParameterTypes.Double, "Diffusion Time (&#916;) [&#956;s]")
    PreGrad = Parameter("D75", 1000.0, ParameterTypes.Double, "Pre-Gradient Time [&#956;s]")
    
    # Phases
    P1Phase = Parameter("PH1","90,270", ParameterTypes.String,"P1 RF-Pulse Phase")
    P2Phase = Parameter("PH2","90,90,270,270", ParameterTypes.String,"P2 RF-Pulse Phase")
    RXPhase = Parameter("PHRX","0", ParameterTypes.String,"Acquisition Phase")

def run(comms):

    P = Parameters

    Matrix = np.array([
            [0,  0,  0],
            [0  ,0,  0],
            [0  ,0,1.0]
            ]) 
    
    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)
    
    FrequencyX = P.FrequencyX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyX * P.TxPPMX * 1.0e-6)
    Channel2SetFrequency(10,FrequencyX)
    Channel2RestartSynth(10)

    ReceiverFilter = Filter(P.Filter)
    ReceiverTime = ReceiverFilter.dwell*(P.ReceiverPoints+0.99)

    P1Phase = PhaseListContainer(P.P1Phase)
    P2Phase = PhaseListContainer(P.P2Phase)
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

    with sequential:

        Transmit1SelectPort(1,1)
        Transmit1LPEnable(1,0)
        Delay(10000) # This is required for changing the relay state from tune mode
        Transmit1SetScale(5, P.TXAmplitude)
        
        Transmit2SelectPort(1.0,1)
        Transmit2LPEnable(1.0,0)
        Delay(10000.0) # This is required for changing the relay state from tune mode
        Transmit2SetScale(5.0, P.TXAmplitudeD*0.3)
        
        Receiver1Preamp(128, P.ReceiverAttenuation)
        Receiver1Filter(200, ReceiverFilter)
        
        #Minimize indirect channel Receiver Gain
        Receiver2Preamp(128, 75)
        
        # Gradient Setup
        GradientMatrix(200,Matrix.T)
        #Gradient3SlewRate(10.0, abs(P.GradSlew))

        P1Phase.Reset()
        P2Phase.Reset()
        RXPhase.Reset()

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):
            
            if seqScans == P.DS:
                P1Phase.Reset()
                P2Phase.Reset()
                RXPhase.Reset()
            
            P1_Phase = P1Phase.Inc()
            P2_Phase = P2Phase.Inc()
            RX_Phase = RXPhase.Inc()

            Channel1SetBasePhase(10, 0)
            Receiver1FilterFlush(200, ReceiverFilter)
            Channel2SetFrequency(10,FrequencyX)
            Channel2SetBasePhase(10,0)
            Channel2RestartSynth(10)
            # RD
            Delay(P.RecycleDelay-9.0e4)
            # P1 [P90]
            Transmit2SetScale(5.0, P.TXAmplitudeD*0.3)
            Transmit2BlankingOn(1)
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1)
            # D2 [P90 - G1]
            Delay(P.PreGrad-2-(P.P90/2.))
            # G1
            GradientSlewRate = abs(P.G1/P.RampTime)
            Gradient3SlewRate(1.0, GradientSlewRate)
            Gradient3(P.RampTime, P.G1)
            Delay(P.GradientOnTime)
            Gradient3(P.RampTime, 0)
            Gradient3(1,0) #Turn Gradient off explicitly for safety 
            Delay(P.GradSettle)       
            # D3 [G1 - P180]
            Delay((((P.DiffDelta/2.)-P.GradientOnTime-P.P180)/2.)-P.TXEnableTime-5)
            # P2 [P180]
            Channel1SetBasePhase(3, P1_Phase)
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P180)
            Transmit1BlankingOff(1)
            # D4 [P180 - G2]
            Delay((((P.DiffDelta/2.)-P.GradientOnTime-P.P180)/2.)-2)
            # G2
            GradientSlewRate = abs(P.G1/P.RampTime)
            Gradient3SlewRate(1.0, GradientSlewRate)
            Gradient3(P.RampTime, P.G1)
            Delay(P.GradientOnTime)
            Gradient3(P.RampTime, 0)
            Gradient3(1,0) #Turn Gradient off explicitly for safety 
            Delay(P.GradSettle)       
            # D5 [G2 - P90]
            Delay(P.PreGrad-2-(P.P90/2.))
            # P3 [P90]
            Channel1SetBasePhase(3, P2_Phase)
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1)
            # D6 [P90 - G3]
            Delay(P.PreGrad-2-(P.P90/2.))
            # G3
            GradientSlewRate = abs(P.G1/P.RampTime)
            Gradient3SlewRate(1.0, GradientSlewRate)
            Gradient3(P.RampTime, P.G1)
            Delay(P.GradientOnTime)
            Gradient3(P.RampTime, 0)
            Gradient3(1,0) #Turn Gradient off explicitly for safety 
            Delay(P.GradSettle)       
            # D7 [G3 - P180]
            Delay((((P.DiffDelta/2.)-P.GradientOnTime-P.P180)/2.)-P.TXEnableTime-5)
            # P4 [P180]
            Channel1SetBasePhase(3, P1_Phase)
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P180)
            Transmit1BlankingOff(1)
            Transmit2BlankingOn(1)
            with parallel:
                # Receiver Filter Dead Time Branch
                with sequential:
                    Channel1SetBasePhase(1,0)
                    Receiver1Phase(1, RX_Phase)
                    Delay(ReceiverFilter.dead_time)
                    for i in range(dead_time_blocks+np.int(CPD_Blocks)):
                        Transmit2BlankingOn(1)
                        with parallel:
                            with sequential:
                                Transmit2(GARP_length + 0.1)
                            with sequential:
                                for duration, phase in CPD_events:
                                    #if ((i == 1) and (seqScans ==1)):
                                    #    comms.log(str(duration) + " " + str(phase))
                                    Channel2SetBasePhase(duration, phase)
                # Gradient Branch
                with sequential:
                    # D8 [P180 - G4]
                    Delay((((P.DiffDelta/2.)-P.GradientOnTime-P.P180)/2.)-2)
                    # G4
                    GradientSlewRate = abs(P.G1/P.RampTime)
                    Gradient3SlewRate(1.0, GradientSlewRate)
                    Gradient3(P.RampTime, P.G1)
                    Delay(P.GradientOnTime)
                    Gradient3(P.RampTime, 0)
                    Gradient3(1,0) #Turn Gradient off explicitly for safety 
                    Delay(P.GradSettle)        
                    # D9 [G4 - ACQU]
                    Delay(P.PreGrad-2-(P.P90/2.0)+ReceiverFilter.group_delay)
                    # ACQU
                    Receiver1(1, P.ReceiverPoints)
                
        with sequential:
            Transmit2BlankingOff(1)
            Transmit1BlankingOff(1)
            Channel2SetBasePhase(10,0)
            Channel1SetBasePhase(10,0)
            Delay(100)

        
        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. CM  - 05/08/20 - Initial Version for X-Pulse
# 2. AS  - 25/05/21 - "Preview" instruction added
# 3. CM  - 03/09/21 - Trapezoidal gradient scheme fix
# 4. RJB - 01/10/21 - Updated List of Basic Parameters
# 5. AS  - 22/12/21 - Updated to run RD>=0.1s
# 6. RJB - 17/05/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
#                     addition of 'ReceiverFilter.group_delay' to pre-acquisition delay (CLD fix)
# 
# -----------------------------------------------------------------------------
