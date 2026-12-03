#--------------------------------------------------------------------------------------------------------------------
# Name:         FID-NOE_XH.py
# Purpose:      fid pulse sequence for {X} channel on the X-Pulse spectrometer
#               with MLEV16 decoupling on {H} channel
#               (CPD = composite Pulse Decoupling)
#
# Author:       HP, DW, AS
#
# Created:      28/10/2015
# Copyright:    (c) Oxford Instruments Magnetic Resonance, 2015-
# Version:      2.1
#
# Changes/Modifications: At end of file
#--------------------------------------------------------------------------------------------------------------------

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
#   Callback to handle one-dimensional sequences, _X & _XH (NBlock compatible)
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
            if self.NBlock > self.NS:
                self.NBlock = self.NS
                self.comms.log("Error: NBlock > NS. Defaulting to NBlock == NS.")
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
        
        if scan in self.first_scans or scan in self.dummys:
            self.acc_data = np.array(scaled_data)               # this assume dummy scan doesn't need accumulation
        else: 
            self.acc_data += scaled_data       
        
        if scan in self.dummys:                                 # sort out dummy scan
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=False,
                is_last_update=False, metadata={"DummyScan":"true"})
        elif (scan not in self.scan_to_save):
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=False, 
                                 metadata={"JCAMP":self.jcamp_meta, "nosave":"true","Preview":4})
            if scan==self.final_scan:
                self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=False, is_last_update=(scan==self.final_scan),
                                metadata={"JCAMP":self.jcamp_meta})
        else:                                                   # scans_per_block'th scan, this data will be saved accumulator will be reset
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=False, is_last_update=(scan==self.final_scan),
                            metadata={"JCAMP":self.jcamp_meta, "Preview":4})
            self.acc_data = None
        if scan == (self.DS+self.NS-1):
            self.end_time = time.time()
            self.comms.log("seqTime FID-NOE_XH Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))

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
    MLEV16 = (90+180+90)/90.0 * P.P3 * 16 
    MLEV16_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/((90.0+180.0+90.0)/90.0 * P.P3 * 16 ))
    
    t_scanTime = 10000 + P.Dead1 + P.RecycleDelay + Dead2 + MLEV16*MLEV16_Blocks # + ( 1.0 / float(P.Filter) ) * P.ReceiverPoints
    t_acqTime = t_scanTime * (P.DS + P.NumScans)
    
    return t_acqTime

def sequence_description():
    
    seq_desc = "one-dimensional NMR spectrum on the {X} channel, with full MLEV16 decoupling on the {H/F} channel."
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,NP,Filter,NBlock"
    
    return basic

@ParameterBlock
class Parameters:
	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "FID-NOE_XH", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,NP,Filter,NBlock", ParameterTypes.String, "List of basic parameters")
    
    # General acquisition
    FrequencyBaseX = Parameter("SFX", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1X", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")
    
    ReceiverAttenuation = Parameter("RA", 24, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]",
                                    RA, min=0, max=77)    
    ReceiverPoints = Parameter("NP", 32768, ParameterTypes.Int32, "Acquisition Points")
    Filter = Parameter("Filter", "10000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 64, ParameterTypes.Int32,"Scans")
    NBlock = Parameter("NBlock", 4, ParameterTypes.Int32,"Blocks (NS/NBlock=integer)")
    DS = Parameter("DS", 4, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32,"Relaxation Delay [s]", 
                             RD, min=100000, max=2000000000)
    
    # Hard pulses
    P90X = Parameter("P90X", 18.0, ParameterTypes.Double, "X 90&#176; Pulse Width [&#956;s]")
    TXAmplitudeX = Parameter("RFAX", 0.4, ParameterTypes.Double, "X TX Power [0.0&#8230;1.0]",
                             RFA, min=0.0, max=1.0)
    
    # Decoupling
    FrequencyBaseD = Parameter("SFD", 59.7, ParameterTypes.Double, "Decoupler Base Freq [MHz]")
    FrequencyOffsetD = Parameter("O1D", 0.0, ParameterTypes.Double, "Decoupler Freq Offset [Hz]")
    TxPPMD = Parameter("TxPPMD", 0.0, ParameterTypes.Double, "Decoupler TX Freq Offset [ppm]")
    P3 = Parameter("P90D", 14.5, ParameterTypes.Double, "Decoupler 90&#176; Pulse Width [&#956;s]")
    TXAmplitudeD = Parameter("RFAD", 0.2, ParameterTypes.Double, "Decoupler TX Power [0.0&#8230;1.0]")
    
    # Gradients
    
    # Soft/Selective pulses
    
    # Special acquisition
    
    # Sequence specific
    
    # Phases
    TX90Phase = Parameter("PH1","0,180,90,270", ParameterTypes.String,"P1 RF-Pulse Phase")
    RXPhase = Parameter("PHRX","0,180,90,270", ParameterTypes.String,"Acquisition Phase")

def run(comms):
    
    P = Parameters

    FrequencyX = P.FrequencyBaseX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyBaseX*P.TxPPMX*1.0e-6)
    Channel2SetFrequency(10.0, FrequencyX)
    Channel2RestartSynth(10.0)

    FrequencyD = P.FrequencyBaseD + (P.FrequencyOffsetD*1.0e-6) + (P.FrequencyBaseD*P.TxPPMD*1.0e-6)
    Channel1SetFrequency(10.0, FrequencyD)
    Channel1RestartSynth(10.0)

    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)

    TX90Phase = PhaseListContainer(P.TX90Phase)
    RXPhase = PhaseListContainer(P.RXPhase )

    MLEV16_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/((90.0+180.0+90.0)/90.0 * P.P3 * 16.0 +12))
    RD_Blocks = np.ceil((P.RecycleDelay-9.0e4)/((90.0+180.0+90.0)/90.0 * P.P3 * 16.0 +12))
    dead_time_blocks = np.int(np.ceil((ReceiverFilter.dead_time)/((90.0+180.0+90.0)/90.0 * P.P3 * 16.0 +12)) + 1)
    
    points = P.ReceiverPoints
    scans_per_block = int(np.ceil(float(P.NumScans)/float(P.NBlock)))
    times=np.arange(0.0, points*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1.0e6

    def jcamp_meta():
        global BLP
        if BLP == 1:
            me_mod = 4
            jc_blp = -2*int(round((((ReceiverFilter.dead_time/2.)+P.Dead1)/ReceiverFilter.dwell),0))
        else:
            me_mod = 0
            jc_blp = 0
        jc_data = ["jc_sf={0}".format(FrequencyX),
                "jc_sf_txppm={0}".format(FrequencyX+(P.FrequencyBaseX*P.TxPPMX*1.0e-6)),
                "Spin_P_P90={0}".format(P.P90X),
                "ME_mod={0}".format(me_mod),
                "jc_blp={0}".format(jc_blp),
                "jc_ns={0}".format(P.NumScans/P.NBlock)
                    ] 
        return jc_data
            
    comms.log("Sequence Time: {0}".format(time_calculation(Parameters)))
    seqAcqu = CallBack1D(Parameters, comms, ReceiverFilter, jcamp_meta())
   
    def RecvCallback(acqData, scan):
        seqAcqu.process_data(scan, acqData)

    with sequential:

        Transmit1SelectPort(1.0,1) #This redirects transmit signal to low power output
        Transmit1SetScale(5.0, 0.04)
        Delay(10000) # This is required for changing the relay state from tune mode
        Transmit1LPEnable(1.0,0)

        Delay(1)
        Transmit2SelectPort(1.0,1)
        Transmit2LPEnable(1.0,0)
        Transmit2SetScale(5.0, P.TXAmplitudeX)

        Receiver2Preamp(128.0, P.ReceiverAttenuation)
        Receiver2Filter(200.0, ReceiverFilter)
        
        Receiver1Preamp(128.0, 75)
        
        TX90Phase.Reset()
        RXPhase.Reset()

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):
            
            # MLEV-16 with composite pulses
            durations = [P.P3, 2 * P.P3, P.P3] * 16
            R = [0, 90, 0]
            r = [180, 270, 180]
            phases = []
            phases.extend(R * 2)
            phases.extend(r * 3)
            phases.extend(R * 2)
            phases.extend(r * 3)
            phases.extend(R * 3)
            phases.extend(r * 2)
            phases.extend(R)

            # Incrementation of phases:
            if seqScans == P.DS:
                TX90Phase.Reset()
                RXPhase.Reset()

            TXPhase = TX90Phase.Inc()
            RX_Phase = RXPhase.Inc()

            Channel2SetFrequency(10.0, FrequencyX)
            Channel2SetBasePhase(10.0, TXPhase)
            Channel2RestartSynth(10.0)
            Receiver2FilterFlush(200.0, ReceiverFilter)

            Channel1SetFrequency(10.0, FrequencyD)
            Channel1SetBasePhase(10.0, TXPhase)
            Channel1RestartSynth(10.0)
            Transmit1SetScale(5.0, 0.04)
            Transmit1BlankingOn(1.0)

            with repeat(np.int(RD_Blocks)): #Decouple on 1H
                with parallel:
                    with sequential:
                        Transmit1((90+180+90)/90.0 * P.P3 * 16 )

                    with sequential:
                        for phase,duration in zip(phases,durations):
                            Channel1SetBasePhase(duration,phase)
                            #Receiver1Phase(0.25,0)
                    Receiver1Phase(0.25,0)
                Receiver1Phase(0.25,0)
            Transmit1SetScale(5.0, P.TXAmplitudeD)
            Transmit1BlankingOn(1.0)
            Transmit2BlankingOn(1.0)
            Delay(P.TXEnableTime)
            Transmit2(P.P90X)
            Transmit2BlankingOff(1.0)

            with parallel:
                with sequential:
                    Channel2SetBasePhase(1.0,0)
                    Receiver2Phase(1.0, RX_Phase)
                    Delay(P.Dead1-3.0)
                    Delay(ReceiverFilter.dead_time)
                    Receiver2(1.0, P.ReceiverPoints)

                with sequential:
                    
                    for i in range(dead_time_blocks):
                        Receiver1Phase(1.0,0)
                        with parallel:
                            with sequential:
                                Transmit1((90+180+90)/90.0 * P.P3 * 16 )
                                
                            with sequential:
                                for phase,duration in zip(phases,durations):
                                    Channel1SetBasePhase(duration,phase)
                                    #Receiver1Phase(0.25,0)
                            Receiver1Phase(0.25,0)
                        Receiver1Phase(0.25,0)

            Receiver1Phase(1.0,0)
            with repeat(np.int(MLEV16_Blocks)): #Decouple on 1H
                with parallel:
                    with sequential:
                        Transmit1((90+180+90)/90.0 * P.P3 * 16 )

                    with sequential:
                        for phase,duration in zip(phases,durations):
                            Channel1SetBasePhase(duration,phase)
                            #Receiver1Phase(0.25,0)
                    Receiver1Phase(0.25,0)
                Receiver1Phase(0.25,0)
            #with sequential:
            if seqScans == P.NumScans-1:
                Transmit1BlankingOff(1.0)
                Channel1SetBasePhase(10,0)
                Channel2SetBasePhase(10,0)
                Delay(100)
        
        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX1.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX1.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))

# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
# 1.  AiS -          - FID2_D_TX1HP_MLEV_Fast modified; MLEV-16 replaced by WALTZ-4
# 2.  DW  -          - Recommendations: change parameters so SF, O1 and P90 refer to the observe channel (13) and SFD O1D RFAD refer to the decoupler/non observe channel
# 3.  RMB - 24/06/19 - Updated to meet new style guide for pulse sequence parameter naming.
# 4.  RMB - 04/07/19 - Updated for system parameters
# 5.  RMB - 09/07/19 - Updated Receiver Attenuation to RA
# 6.  RMB - 23/07/19 - OffsetPPM parameter and calculation added.
# 7.  RMB - 24/07/19 - Filter parameter name reinstated.
# 8.  AS  - 28/08/19 - Changed SF -> SFD, O1 -> O1D, commented OffsetPPM off, Alpha-test
# 9.  AS  - 16/09/19 - Changed OffsetPPMX -> TxPPMX, added TxPPMD
# 10. AS  - 17/09/19 - Alpha-tests
# 11. CM  - 11/12/19 - Incremental compilation, JCAMP, parameter validation, time calculation
# 12. GH  - 23/12/19 - Parameter description updates
# 13. CM  - 06/02/20 - Ported from WALTZ-4 to MLEV-16
# 14. AS  - 26/05/21 - "Preview" instruction added
# 15. AS  - 22/12/21 - Updated to run RD>=0.1s 
# 16. RJB - 12/10/22 - support for dummy scans (DS) added
# 17. GH  - 04/01/23 - Always pass "is_clipped=False"
# 18. RJB - 27/02/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
#
# -----------------------------------------------------------------------------