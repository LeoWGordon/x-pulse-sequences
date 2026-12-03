#-------------------------------------------------------------------------------
# Name:         CPMG-JMC_XH.py
# Purpose:      CPMG pulse sequence for X-Pulse spectrometer; 
#               a quasi 2D experiment (FFT data [ppm] vs. EchoNumber) without J-modulations (PROJECT)
#               each Echo [tau - P180(y) - tau - P90(y) - tau - P180(y) - tau]
#               therefore each Echo duration = 4*tau
#
# Reference:    J.A. Aguilar, M. Nilsson, G. Bodenhausen & G. Morris,
#               Chem. Commun., 2012, 48, 811-813
#
# Author(s):    AS
#
# Created:      03/02/2014
# Copyright:    (c) Oxford Instruments Magnetic Resonance, 2014-
# Version:      2.0
#
# Changes/Modifications: At end of file 
#
#              Notes:
#              - VC-List (Variable Counter list) must be prepared; 
#                the list contains varous counter values (Number of Echoes, 
#                interger value) to be tested in the experiment
#              - Number of Scans = n * 8, with n = interger
#              - Dummy Scans = 8 (Optional)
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
            self.comms.log("seqTime CPMG-JMC_XH Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))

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
    
    t_scanTime = 270 + P.RecycleDelay + 4.0*P.Tau*P.EchoNumber + \
                 P.Dead1 + Dead2 + P.ReceiverPoints*ReceiverFilter.dwell
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():
    
    seq_desc = "Carr-Purcell-Meiboom-Gill without J-Modulation Couplings spin-echo sequence on the {X} channel, with gated MLEV16 decoupling on the {H/F} channel.\nUsed for measurement of T2 relaxation times."
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,NECH,TAU,NP,Filter,NBlock"
    
    return basic

@ParameterBlock
class Parameters:
    # Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "CPMG-JMC_XH", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,NECH,TAU,NP,Filter,NBlock", ParameterTypes.String, "List of basic parameters")
    
    # General acquisition
    FrequencyBaseX = Parameter("SFX", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1X", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")
    
    ReceiverAttenuation = Parameter("RA", 30, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]",
                                    RA, min=0, max=77)
    ReceiverPoints = Parameter("NP", 32768, ParameterTypes.Int32, "Acquisition Points")     # Number of signal decay (basically FID for FFT) points
    Filter = Parameter("Filter", "10000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 64, ParameterTypes.Int32,"Scans")
    NBlock = Parameter("NBlock", 4, ParameterTypes.Int32,"Blocks (NS/NBlock=integer)")
    DS = Parameter("DS", 8, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 0.0, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [s]",
                             RD, min=100000, max=2000000000)
        
    # Hard pulses
    P1 = Parameter("P90X", 10.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")    # The first pulse used in CPMG is 90-Deg pulse
    P2 = Parameter("P180X", 20.0, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")  # The second pulse used in CPMG is 180-Deg pulse
    TXAmplitude = Parameter("RFAX", 0.4, ParameterTypes.Double, "H/F TX Power [0.0&#8230;1.0]",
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
    Tau = Parameter("TAU", 1500.0, ParameterTypes.Double, "&#964; Delay [&#956;s]")     # Delay between the first 90-Deg and 180-Deg pulses, a quarter of echo-time
    EchoNumber = Parameter("NECH", 8, ParameterTypes.Int32, "Echoes")           # to be defined by an Array
    
    # Phases
    TXPH1 = Parameter("PH1","0,0,180,180,90,90,270,270", ParameterTypes.String,"P1 RF-Pulse Phase") # Phase cycle for 90-Deg pulse
    TXPH2 = Parameter("PH2","90,270,90,270,0,180,0,180", ParameterTypes.String,"P2 RF-Pulse Phase") # Phase cycle for 180-Deg pulse
    RXPhase = Parameter("PHRX","0,0,180,180,90,90,270,270", ParameterTypes.String,"Acquisition Phase") # Phase cycle for Receiver

def run(comms):

    P = Parameters

    FrequencyX = P.FrequencyBaseX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyBaseX*P.TxPPMX*1.0e-6)
    Channel2SetFrequency(10, FrequencyX)
    Channel2RestartSynth(10)
    
    FrequencyD = P.FrequencyBaseD + (P.FrequencyOffsetD*1.0e-6) + (P.FrequencyBaseD*P.TxPPMD*1.0e-6)
    Channel1SetFrequency(10.0, FrequencyD)
    Channel1RestartSynth(10.0)

    FilterFile = ChooseFilter(P.Filter)

    ReceiverFilter = Filter(FilterFile)
    ReceiverTime = ReceiverFilter.dwell * (P.ReceiverPoints+0.99)

    TXPH1 = PhaseListContainer(P.TXPH1)
    TXPH2 = PhaseListContainer(P.TXPH2)
    RXPhase = PhaseListContainer(P.RXPhase)
    
    # The length of WALTZ-4 sandwich -> (WALTZ4_Blocks + dead_time_blocks)
    MLEV16_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/((90.0+180.0+90.0)/90.0 * P.P3 * 16.0 +12))
    dead_time_blocks = np.int(np.ceil((ReceiverFilter.dead_time)/((90.0+180.0+90.0)/90.0 * P.P3 * 16.0 +12)) + 1)
    
    points = P.ReceiverPoints
    scans_per_block = int(np.ceil(float(P.NumScans)/float(P.NBlock)))
    times = np.arange(0, points*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1.0e6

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
                "Spin_P_P90={0}".format(P.P1),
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

        Transmit1SelectPort(1,1)  # This redirects transmit signal to low power output
        Transmit1LPEnable(1,0)
        Delay(10000)    # This is required for changing the relay state from tune mode
        Transmit1SetScale(5, P.TXAmplitudeD)
                
        # Prepare TX
        Transmit2SelectPort(1,1)
        Transmit2LPEnable(1,0)
        Delay(10000)    # This is required for changing the relay state from tune mode
        Transmit2SetScale(5, P.TXAmplitude)

        # Prepare receiver
        Receiver2Preamp(128, P.ReceiverAttenuation)
        Receiver2Filter(200, ReceiverFilter)
        
        # Minimize indirect channel Receiver Gain
        Receiver1Preamp(128, 75)

        # Resetting phase lists:
        TXPH1.Reset()
        TXPH2.Reset()
        RXPhase.Reset()

    for seqScans in range(P.NumScans+P.DS):
        time.sleep(0.5)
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
                TXPH1.Reset()
                TXPH2.Reset()
                RXPhase.Reset()

            TX_PH1 = TXPH1.Inc()
            TX_PH2 = TXPH2.Inc()
            RX_Phase = RXPhase.Inc()

            Channel2SetFrequency(10, FrequencyX)        # Setting working frequency for Channel2, takes 10us
            Channel2SetBasePhase(10, 0)                 # Clean phase list for Channel2, takes 10us
            Channel2RestartSynth(10)                    # Re-setting synthesizer, takes 10us
            Receiver2FilterFlush(200, ReceiverFilter)   # Setting Filter for Receiver, takes 200us
            
            Channel1SetFrequency(10.0, FrequencyD)
            Channel1SetBasePhase(10.0, 0)
            Channel1RestartSynth(10.0)

            Delay(P.RecycleDelay-9.0e4)                 # Wait for Relaxation Delay (3..5 x T1max)

            Channel2SetBasePhase(10, TX_PH1)            # Setting transmit phase for P1, takes 10us

            Transmit2BlankingOn(1)                      # TX unblank, takes 1us
            Delay(P.TXEnableTime)                       # Waiting for 20us (otherwise as defined)
            Transmit2(P.P1)                             # P1 applied (first 90-degree)
            Transmit2BlankingOff(1)                     # TX blank, takes 1us

            Delay(P.Tau-P.TXEnableTime-12.0-(P.P1+P.P2)/2.0)    # Tau - delay between first 90-deg and 180-deg pulses

            Channel2SetBasePhase(10, TX_PH2)            # Setting transmit phase for P2, takes 10us

            Transmit2BlankingOn(1)                      # TX unblank, takes 1us
            Delay(P.TXEnableTime)                       # Waiting for 20us (otherwise as defined)
            Transmit2(P.P2)                             # P2 applied (180-degree)
            Transmit2BlankingOff(1)                     # TX blank, takes 1us

            Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

            Transmit2BlankingOn(1)                      # TX unblank, takes 1us
            Delay(P.TXEnableTime)                       # Waiting for 20us (otherwise as defined)
            Transmit2(P.P1)                             # P1 applied (90-degree)
            Transmit2BlankingOff(1)                     # TX blank, takes 1us

            Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

            Transmit2BlankingOn(1)                      # TX unblank, takes 1us
            Delay(P.TXEnableTime)                       # Waiting for 20us (otherwise as defined)
            Transmit2(P.P2)                             # P1 applied (90-degree)
            Transmit2BlankingOff(1)                     # TX blank, takes 1us

            if (P.EchoNumber > 1):
                for echo in range (P.EchoNumber-1):
                    Delay(2*P.Tau-P.P2-P.TXEnableTime-12.0) # Delay before second and further 180-Deg pulses

                    Channel2SetBasePhase(10, TX_PH2)    # Setting transmit phase for P2, takes 10us

                    Transmit2BlankingOn(1)              # TX unblank, takes 1us
                    Delay(P.TXEnableTime)               # Waiting for 20us (otherwise as defined)
                    Transmit2(P.P2)                     # P2 applied (180-degree)
                    Transmit2BlankingOff(1)             # TX blank, takes 1us

                    Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

                    Transmit2BlankingOn(1)              # TX unblank, takes 1us
                    Delay(P.TXEnableTime)               # Waiting for 20us (otherwise as defined)
                    Transmit2(P.P1)                     # P1 applied (90-degree)
                    Transmit2BlankingOff(1)             # TX blank, takes 1us

                    Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

                    Transmit2BlankingOn(1)              # TX unblank, takes 1us
                    Delay(P.TXEnableTime)               # Waiting for 20us (otherwise as defined)
                    Transmit2(P.P2)                     # P1 applied (90-degree)
                    Transmit2BlankingOff(1)             # TX blank, takes 1us

            Delay(P.Tau-P.P2/2.0-3.0-ReceiverFilter.dead_time+ReceiverFilter.group_delay)   # Pre-acquisition delay

            with parallel:
                with sequential:
                    Channel2SetBasePhase(1.0, 0)        # Setting base (reference) phase for receiver, takes 1us
                    Receiver2Phase(1.0, RX_Phase)       # Setting phase for receiver/detection
                    Delay(ReceiverFilter.dead_time)     # Wait for Dead2
                    Receiver2(1.0, P.ReceiverPoints)    # Acquisition

                with sequential:
                    Transmit1BlankingOn(1.0)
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
            with repeat(np.int(MLEV16_Blocks)):     #Decouple on H/F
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
                Transmit1BlankingOff(1)
                Transmit2BlankingOff(1)
                Channel1SetBasePhase(10,0)
                Channel2SetBasePhase(10,0)
                Delay(100)
        
        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX1.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX1.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))

#-------------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1.                   P1, PH1 (TXPH1, TX_PH1) - the first pulse in sequence and its phase instructions
# 2.                   P2, PH2 (TXPH2, TX_PH2) - the second pulse in sequence and its phase instructions
# 3.                   Phase list number follows in the order of appearance in the program
# 4.                   Pulse sandwich [P180 - tau - P90 - tau P180] was added to cancel J-modulation issues
# 5.  ME  - 22/10/14 - removed accumulation of data so that the sequence works in SpinFlow
# 6.  RMB - 04/07/19 - Updated for system parameters
# 7.  RMB - 22/07/19 - ReceiverAttenuation now "RA" and Filter changed to "SW" for system parameters
# 8.  RMB - 23/07/19 - OffsetPPM parameter and calculation added.
# 9.  RMB - 24/07/19 - Filter parameter name reinstated.
# 10. AS  - 28/08/19 - Tau variable type changed to Double, comms-command for dummies was commented, Alpha-test
# 11. AS  - 16/09/19 - OffsetPPM -> TxPPM
# 12. AS  - 17/09/19 - Alpha-tests
# 13. CM  - 06/01/20 - JCAMP, Incremental, Callback, Parameter validation, time calculation, parameter descriptions
# 14. AS  - 25/05/21 - "Preview" instruction added
# 15. AS  - 22/12/21 - Updated to run RD>=0.1s
# 16. RJB - 29/19/22
# 17. GH  - 04/01/23 - Always pass "is_clipped=False"
# 18. RJB - 23/02/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
# 
#-------------------------------------------------------------------------------