#-------------------------------------------------------------------------------
# Name:         CPMG-JMC_HX.py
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
#              Notes:
#              - VC-List (Variable Counter list) must be prepared; 
#                the list contains various counter values (Number of Echoes, 
#                integer value) to be tested in the experiment
#              - Number of Scans = n * 8, with n = integer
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
            self.comms.log("seqTime CPMG-JMC_HX Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))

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
    
    t_scanTime = 280 + P.RecycleDelay + 2.0*P.Tau*P.EchoNumber + \
                 P.Dead1 + Dead2 + P.ReceiverPoints*ReceiverFilter.dwell
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    return t_acqTime

def sequence_description():
    
    seq_desc = "Carr-Purcell-Meiboom-Gill without J-Modulation Couplings spin-echo sequence on the {H/F} channel, with GARP decoupling on the {X} channel.\nUsed for measurement of T2 relaxation times."
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,NECH,TAU,NP,Filter"
    
    return basic

@ParameterBlock
class Parameters:
    # Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "CPMG-JMC_HX", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,NECH,TAU,NP,Filter", ParameterTypes.String, "List of basic parameters")
    
    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")
    
    ReceiverAttenuation = Parameter("RA", 30, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]",
                                    RA, min=0, max=77)
    ReceiverPoints = Parameter("NP", 32768, ParameterTypes.Int32, "Acquisition Points")     # Number of signal decay (basically FID for FFT) points
    Filter = Parameter("Filter", "5000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 8, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 8, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 0.0, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [s]",
                             RD, min=100000, max=2000000000)
    
    # Hard pulses
    P1 = Parameter("P90", 9.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")      # The first pulse used in CPMG is 90-Deg pulse
    P2 = Parameter("P180", 18.0, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")   # The second pulse used in CPMG is 180-Deg pulse
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, 
                            "H/F TX Power [0.0&#8230;1.0]", RFA, min=0.0, max=1.0)
    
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
    Tau = Parameter("TAU", 1500.0, ParameterTypes.Double, "&#964; Delay [&#956;s]")     # Delay between the first 90-Deg and 180-Deg pulses, a quarter of echo-time
    EchoNumber = Parameter("NECH", 8, ParameterTypes.Int32, "Echoes")           # to be defined by an Array
    
    # Phases
    TXPH1 = Parameter("PH1","0,0,180,180,90,90,270,270", ParameterTypes.String,"P1 RF-Pulse Phase")     # Phase cycle for 90-Deg pulse
    TXPH2 = Parameter("PH2","90,270,90,270,0,180,0,180", ParameterTypes.String,"P2 RF-Pulse Phase")     # Phase cycle for 180-Deg pulse
    RXPhase = Parameter("PHRX","0,0,180,180,90,90,270,270", ParameterTypes.String,"Acquisition Phase")  # Phase cycle for Receiver

def run(comms):

    P = Parameters

    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10, Frequency)
    Channel1RestartSynth(10)
    
    FrequencyX = P.FrequencyX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyX * P.TxPPMX * 1.0e-6)
    Channel2SetFrequency(10,FrequencyX)
    Channel2RestartSynth(10)

    FilterFile = ChooseFilter(P.Filter)

    ReceiverFilter = Filter(FilterFile)
    ReceiverTime = ReceiverFilter.dwell * (P.ReceiverPoints+0.99)

    TXPH1 = PhaseListContainer(P.TXPH1)
    TXPH2 = PhaseListContainer(P.TXPH2)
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

        # Prepare TX
        Transmit1SelectPort(1,1)
        Transmit1LPEnable(1,0)
        Delay(10000)    # This is required for changing the relay state from tune mode
        Transmit1SetScale(5, P.TXAmplitude)
        
        Transmit2SelectPort(1,1)
        Transmit2LPEnable(1,0)
        Delay(10000)    # This is required for changing the relay state from tune mode
        Transmit2SetScale(5, P.TXAmplitudeD*0.3)

        # Prepare receiver
        Receiver1Preamp(128, P.ReceiverAttenuation)
        Receiver1Filter(200, ReceiverFilter)
        
        #Minimize indirect channel Receiver Gain
        Receiver2Preamp(128, 75)

        # Resetting phase lists:
        TXPH1.Reset()
        TXPH2.Reset()
        RXPhase.Reset()

    for seqScans in range(P.NumScans+P.DS):
        time.sleep(0.5)
        with sequential_main(seqScans,P.NumScans+P.DS):

            # Incrementation of phases:
            if seqScans == P.DS:
                TXPH1.Reset()
                TXPH2.Reset()
                RXPhase.Reset()

            TX_PH1 = TXPH1.Inc()
            TX_PH2 = TXPH2.Inc()
            RX_Phase = RXPhase.Inc()

            Channel1SetFrequency(10, Frequency)             # Setting working frequency for channel1, takes 10us
            Channel1SetBasePhase(10, 0)                     # Clean phase list for channel1, takes 10us
            Channel1RestartSynth(10)                        # Re-setting synthesizer, takes 10us
            Receiver1FilterFlush(200, ReceiverFilter)       # Setting Filter for Receiver, takes 200us
            
            Channel2SetFrequency(10,FrequencyX)
            Channel2SetBasePhase(10,0)
            Channel2RestartSynth(10)
            
            Delay(P.RecycleDelay-9.0e4)                     # Wait for Relaxation Delay (3..5 x T1max)
            
            Transmit2SetScale(5.0, P.TXAmplitudeD*0.3)
            Transmit2BlankingOn(1)
            
            Channel1SetBasePhase(10, TX_PH1)                # Setting transmit phase for P1, takes 10us

            Transmit1BlankingOn(1)                          # TX unblank, takes 1us
            Delay(P.TXEnableTime)                           # Waiting for 20us (otherwise as defined)
            Transmit1(P.P1)                                 # P1 applied (first 90-degree)
            Transmit1BlankingOff(1)                         # TX blank, takes 1us

            Delay(P.Tau-P.TXEnableTime-12.0-(P.P1+P.P2)/2.0)    # Tau - delay between first 90-deg and 180-deg pulses

            Channel1SetBasePhase(10, TX_PH2)                # Setting transmit phase for P2, takes 10us

            Transmit1BlankingOn(1)                          # TX unblank, takes 1us
            Delay(P.TXEnableTime)                           # Waiting for 20us (otherwise as defined)
            Transmit1(P.P2)                                 # P2 applied (180-degree)
            Transmit1BlankingOff(1)                         # TX blank, takes 1us

            Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

            Transmit1BlankingOn(1)                          # TX unblank, takes 1us
            Delay(P.TXEnableTime)                           # Waiting for 20us (otherwise as defined)
            Transmit1(P.P1)                                 # P1 applied (90-degree)
            Transmit1BlankingOff(1)                         # TX blank, takes 1us

            Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

            Transmit1BlankingOn(1)                          # TX unblank, takes 1us
            Delay(P.TXEnableTime)                           # Waiting for 20us (otherwise as defined)
            Transmit1(P.P2)                                 # P1 applied (90-degree)
            Transmit1BlankingOff(1)                         # TX blank, takes 1us

            if (P.EchoNumber > 1):
                for echo in range (P.EchoNumber-1):
                    Delay(2*P.Tau-P.P2-P.TXEnableTime-12.0) # Delay before second and further 180-Deg pulses

                    Channel1SetBasePhase(10, TX_PH2)        # Setting transmit phase for P2, takes 10us

                    Transmit1BlankingOn(1)                  # TX unblank, takes 1us
                    Delay(P.TXEnableTime)                   # Waiting for 20us (otherwise as defined)
                    Transmit1(P.P2)                         # P2 applied (180-degree)
                    Transmit1BlankingOff(1)                 # TX blank, takes 1us

                    Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

                    Transmit1BlankingOn(1)                  # TX unblank, takes 1us
                    Delay(P.TXEnableTime)                   # Waiting for 20us (otherwise as defined)
                    Transmit1(P.P1)                         # P1 applied (90-degree)
                    Transmit1BlankingOff(1)                 # TX blank, takes 1us

                    Delay(P.Tau-P.TXEnableTime-2.0-(P.P1+P.P2)/2.0)

                    Transmit1BlankingOn(1)                  # TX unblank, takes 1us
                    Delay(P.TXEnableTime)                   # Waiting for 20us (otherwise as defined)
                    Transmit1(P.P2)                         # P1 applied (90-degree)
                    Transmit1BlankingOff(1)                 # TX blank, takes 1us

            Delay(P.Tau-P.P2/2.0-3.0-ReceiverFilter.dead_time+ReceiverFilter.group_delay)   # Pre-acquisition delay

            Transmit2BlankingOn(1)

            with parallel:
                with sequential:
                    Channel1SetBasePhase(1.0, 0)            # Setting base (reference) phase for receiver, takes 1us
                    Receiver1Phase(1.0, RX_Phase)           # Setting phase for receiver/detection
                    Delay(ReceiverFilter.dead_time)         # Wait for Dead2
                    Receiver1(1.0, P.ReceiverPoints)        # Acquisition
                with sequential:
                    for i in range(dead_time_blocks):
                        Transmit2BlankingOn(1.0)
                        with parallel:
                            with sequential:
                                Transmit2(GARP_length + 0.1)
                            with sequential:
                                for duration, phase in CPD_events:
                                    #if ((i == 1) and (seqScans ==1)):
                                    #    comms.log(str(duration) + " " + str(phase))
                                    Channel2SetBasePhase(duration, phase)

            Transmit2BlankingOn(1.0)
            with repeat(np.int(CPD_Blocks)):  # Decouple on X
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
# 15. HP  - 03/12/21 - Set indirect channel preamp attenuation to 77dB
# 16. AS  - 21/12/21 - Updated to run RD>=0.1s
# 17. RJB - 29/09/22 
# 18. RJB - 23/02/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
# 
#-------------------------------------------------------------------------------