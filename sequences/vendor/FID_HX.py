#-------------------------------------------------------------------------------
# Name:         FID_HX.py
# Purpose:      fid pulse sequence for {H} channel on the X-Pulse spectrometer
#               with GARP decoupling on {X} channel
#               
#
# Author:       HP, CM
#
# Created:     21/01/2020
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2015-
# Version:     2.0
#
# Changes/Modifications: At end of file
#      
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
            self.comms.log("seqTime FID_HX Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))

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
RA = check_range

def time_calculation(P):
    
    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    Dead2 = ReceiverFilter.dead_time
    
    GARP = CPD.make_GARP(P.P20D)
    GARP_length = GARP.get_supercycle_length()
    CPD_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/GARP_length)
    dead_time_blocks = np.int(np.ceil((ReceiverFilter.dead_time + P.Dead1 + 100.0) / GARP_length) + 1)
    
    t_scanTime = (500 + P.RecycleDelay + P.TXEnableTime + P.P90 +
                GARP_length*(CPD_Blocks+dead_time_blocks))

    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    
    return t_acqTime

def sequence_description():
    
    seq_desc = "one-dimensional NMR spectrum on the {H/F} channel, with GARP decoupling on the {X} channel."
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,NP,Filter"
    
    return basic

@ParameterBlock
class Parameters:
	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "FID_HX", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,NP,Filter", ParameterTypes.String, "List of basic parameters")
    
    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")
    
    ReceiverAttenuation = Parameter("RA", 30, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]",
                                RA, min=0, max=77)
    ReceiverPoints = Parameter("NP", 32768, ParameterTypes.Int32, "Acquisition Points")
    Filter = Parameter("Filter", "10000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 16, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 4, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100.0, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [s]",
                              RD, min=100000, max=2000000000)
    
    # Hard pulses
    P90 = Parameter("P90", 9.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, "H/F TX Power [0.0&#8230;1.0]", 
                             RFA, min=0.0, max=1.0)
    
    # Decoupling
    FrequencyX   = Parameter("SFD", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1D", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX       = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")
    P20D         = Parameter("P90XD", 87.0, ParameterTypes.Double, "Decoupler 90&#176; Pulse Width [&#956;s]")
    TXAmplitudeD = Parameter("RFAXD", 0.07, ParameterTypes.Double, "Decoupler TX Power [0.0&#8230;1.0]")
    
    # Gradients
    
    # Soft/Selective pulses
    
    # Special acquisition
    
    # Sequence specific
    
    # Phases
    TX90Phase = Parameter("PH1","0,180,90,270", ParameterTypes.String,"P1 RF-Pulse Phase")
    RXPhase = Parameter("PHRX","0,180,90,270", ParameterTypes.String,"Acquisition Phase")

def run(comms):

    P = Parameters

    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)
    
    FrequencyX = P.FrequencyX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyX * P.TxPPMX * 1.0e-6)
    Channel2SetFrequency(10,FrequencyX)
    Channel2RestartSynth(10)

    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    ReceiverTime = ReceiverFilter.dwell*(P.ReceiverPoints+0.99)

    TX90Phase = PhaseListContainer(P.TX90Phase)
    RXPhase = PhaseListContainer(P.RXPhase )
    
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
        Delay(10000)                # This is required for changing the relay state from tune mode
        Transmit1SetScale(5, P.TXAmplitude)
        
        Transmit2SelectPort(1.0,1)
        Transmit2LPEnable(1.0,0)
        Delay(10000)                # This is required for changing the relay state from tune mode
        Transmit2SetScale(5.0, P.TXAmplitudeD*0.3)
        
        Receiver1Preamp(128, P.ReceiverAttenuation)
        Receiver1Filter(200, ReceiverFilter)
        
        Receiver2Preamp(128, 75)

        TX90Phase.Reset()
        RXPhase.Reset()

    for seqScans in range(P.DS+P.NumScans):
        with sequential_main(seqScans,P.NumScans+P.DS):
            if seqScans == P.DS:
                TX90Phase.Reset()
                RXPhase.Reset()
            
            TXPhase = TX90Phase.Inc()
            RX_Phase = RXPhase.Inc()
            
            Channel1SetFrequency(10, Frequency)
            Channel1SetBasePhase(10, TXPhase)
            Channel1RestartSynth(10)
            Receiver1FilterFlush(200, ReceiverFilter)
            
            Channel2SetFrequency(10,FrequencyX)
            Channel2SetBasePhase(10,0)
            Channel2RestartSynth(10)
            
            Delay(P.RecycleDelay-9.0e4)
            
            Transmit2SetScale(5.0, P.TXAmplitudeD*0.3)
            Transmit2BlankingOn(1)
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Channel1SetBasePhase(5, TXPhase)
            Channel1RestartSynth(5)
            Transmit1(P.P90)
            Transmit1BlankingOff(1)
            
            with parallel:
                with sequential:
                    Channel1SetBasePhase(1.0, 0)        # Setting base (reference) phase for receiver, takes 1us
                    Receiver1Phase(1.0, RX_Phase)       # Setting phase for receiver/detection
                    Delay(P.Dead1-3)                    # Wait for probe ringing time, Dead1 (us)
                    Delay(ReceiverFilter.dead_time)     # Wait for Dead2
                    Receiver1(1.0, P.ReceiverPoints)    # Acquisition
                with sequential:
                    for i in range(dead_time_blocks):
                        Transmit2BlankingOn(1.0)
                        with parallel:
                            with sequential:
                                Transmit2(GARP_length + 0.1)
                            with sequential:
                                for duration, phase in CPD_events:
                                    Channel2SetBasePhase(duration, phase)

            Transmit2BlankingOn(1.0)
            with repeat(np.int(CPD_Blocks)):            # Decouple on X
                Transmit2BlankingOn(1)
                with parallel:
                    with sequential:
                        Transmit2(GARP_length + 0.1)
                    with sequential:
                        for duration, phase in CPD_events:
                            Channel2SetBasePhase(duration, phase)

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
# 1. CM  - 21/01/20 - Incremental + callback, JCAMP, parameter validation, time calculation
# 2. AS  - 25/05/21 - "Preview" instruction added
# 3. CM  - 07/07/21 - Renamed from "FID-GARP_HX" to "FID_HX"
# 4. AS  - 22/12/21 - Updated to run RD>=0.1s
# 5. RJB - 12/10/22 - 
# 6. RJB - 27/02/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
# 
# -----------------------------------------------------------------------------