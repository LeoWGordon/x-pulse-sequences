# -----------------------------------------------------------------------------
# Name:         DEPT_XH.py
# Purpose:      DEPT (Distortionless Enhancement by Polarisation Transfer {1H}->{X}) sequence
#               with MLEV16 {H} decoupling for X-Pulse spectrometer
#               (CPD = composite Pulse Decoupling)
#
# Authors:      HP, WD, AS
#
# Created:      28/10/2015
# Copyright:    (c) Oxford Instruments Magnetic Resonance, 2015-
# Version:      2.0
#
# Changes/Modifications: At end of file
# 
# -----------------------------------------------------------------------------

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
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped,
                is_last_update=False, metadata={"DummyScan":"true"})
        elif (scan not in self.scan_to_save):
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped, 
                                 metadata={"JCAMP":self.jcamp_meta, "nosave":"true","Preview":4})
            if scan==self.final_scan:
                self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped, is_last_update=(scan==self.final_scan),
                                metadata={"JCAMP":self.jcamp_meta})
        else:                                                   # scans_per_block'th scan, this data will be saved accumulator will be reset
            self.comms.send_data(self.acc_data, scan+1, self.times, is_clipped=clipped, is_last_update=(scan==self.final_scan),
                            metadata={"JCAMP":self.jcamp_meta, "Preview":4})
            self.acc_data = None
        if scan == (self.DS+self.NS-1):
            self.end_time = time.time()
            self.comms.log("seqTime DEPT_XH Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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
    
    MLEV16 = (90+180+90)/90.0 * P.P20 * 16 
    MLEV16_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/((90.0+180.0+90.0)/90.0 * P.P20 * 16 ))
    
    t_scanTime = (P.RecycleDelay + P.P90X + P.P180X + 3.0e6/(2.0*P.JCH) + Dead2 + P.Dead1 + MLEV16*MLEV16_Blocks)
    
    t_acqTime = t_scanTime * (P.DS + P.NumScans)
    
    return t_acqTime

def sequence_description():
    
    seq_desc = "Distortionless Enhancement by Polarization Transfer"
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,FlipAngle,JXH,NP,Filter,NBlock"
    
    return basic

@ParameterBlock
class Parameters:
	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "DEPT_XH", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,FlipAngle,JXH,NP,Filter,NBlock", ParameterTypes.String, "List of basic parameters")
        
    # General acquisition
    FrequencyX   = Parameter("SFX", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffsetX = Parameter("O1X", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    TxPPMX       = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [ppm]")
    
    FrequencyBaseD   = Parameter("SFD", 59.7, ParameterTypes.Double, "Decoupler Base Freq [MHz]")
    FrequencyOffsetD = Parameter("O1D", 0.0, ParameterTypes.Double, "Decoupler Freq Offset [Hz]")
    TxPPMD    = Parameter("TxPPMD", 0.0, ParameterTypes.Double, "Decoupler TX Freq Offset [ppm]")
    
    ReceiverAttenuation = Parameter("RA", 24, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]",
                                RA, min=0, max=77)
    ReceiverPoints      = Parameter("NP", 8192, ParameterTypes.Int32, "Acquisition Points")
    Filter              = Parameter("Filter", "10000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 64, ParameterTypes.Int32,"Scans")
    NBlock = Parameter("NBlock", 4, ParameterTypes.Int32,"Blocks (NS/NBlock=integer)")
    DS = Parameter("DS", 0, ParameterTypes.Int32,"Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100.0, ParameterTypes.Double, "X Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32,"Relaxation Delay [s]", RD, \
                                min=100000, max=2000000000)
    
    # Hard pulses
    P90X         = Parameter("P90X", 13.0, ParameterTypes.Double, "X 90&#176; Pulse Width [&#956;s]")
    P180X        = Parameter("P180X", 26.0, ParameterTypes.Double, "X 180&#176; Pulse Width [&#956;s]")
    TXAmplitudeX = Parameter("RFAX", 0.4, ParameterTypes.Double, "X TX Power [0.0&#8230;1.0]", 
                                RFA, min=0.0, max=1.0)
    
    P90       = Parameter("P90", 10.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    P180      = Parameter("P180", 20.0, ParameterTypes.Double, "H/F 180&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, "H/F TX Power [0.0&#8230;1.0]")
    
    # Decoupling
    TXAmplitudeD = Parameter("RFAD", 0.2, ParameterTypes.Double, "Decoupler TX Power [0.0&#8230;1.0]")
    P20       = Parameter("P90D", 13.8, ParameterTypes.Double, "Decoupler 90&#176; Pulse Width [&#956;s]")
    
    # Gradients
    
    # Soft/Selective pulses
    
    # Special acquisition
    
    # Sequence specific
    FlipAngle = Parameter("FlipAngle", 45.0, ParameterTypes.Double, "DEPT Flip Angle [&#176;]")
    JCH = Parameter("JXH", 140.0, ParameterTypes.Double, "J-Coupling [Hz]")
    
    # Phases
    PH1 = Parameter("PH1","0", ParameterTypes.String,"P1 RF-Pulse Phase")
    PH2 = Parameter("PH2","0,180,90,270", ParameterTypes.String,"P2 RF-Pulse Phase")
    PH3 = Parameter("PH3","90,90,90,90,270,270,270,270", ParameterTypes.String,"P3 RF-Pulse Phase")
    PH4 = Parameter("PH4","0,0,0,0,0,0,0,0,90,90,90,90,90,90,90,90,180,180,180,180,180,180,180,180,270,270,270,270,270,270,270,270",
                    ParameterTypes.String,"P4 RF-Pulse Phase")
    PH5 = Parameter("PH5","0,180,0,180,0,180,0,180,90,270,90,270,90,270,90,270",
                    ParameterTypes.String,"P5 RF-Pulse Phase")
    PHRX = Parameter("PHRX","90,90,270,270,270,270,90,90,180,180,0,0,0,0,180,180,270,270,90,90,90,90,270,270,0,0,180,180,180,180,0,0",
                    ParameterTypes.String,"Acquisition Phase")

def run(comms):

    P = Parameters

    # Setting up frequencies
    # {X}
    FrequencyX = P.FrequencyX + (P.FrequencyOffsetX*1.0e-6) + (P.FrequencyX*P.TxPPMX*1.0e-6)
    Channel2SetFrequency(10.0, FrequencyX)
    Channel2RestartSynth(10.0)

    # {1H/19F}
    FrequencyD = P.FrequencyBaseD + (P.FrequencyOffsetD*1.0e-6) + (P.FrequencyBaseD*P.TxPPMD*1.0e-6)
    Channel1SetFrequency(10.0, FrequencyD)
    Channel1RestartSynth(10.0)

    # Setting up RX
    FilterFile     = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    Receiver2Filter(200.0, ReceiverFilter)
    Receiver2FilterFlush(100, ReceiverFilter)

    PH1 = PhaseListContainer(P.PH1)
    PH2 = PhaseListContainer(P.PH2)
    PH3 = PhaseListContainer(P.PH3)
    PH4 = PhaseListContainer(P.PH4)
    PH5 = PhaseListContainer(P.PH5)
    PHRX = PhaseListContainer(P.PHRX)

    D2 = 1.0e6/(2.0*P.JCH)  # Microseconds

    # Set up DEPT Pulse
    PDEPT = (P.FlipAngle/90.0)*P.P90    # PDEPT is an {H} pulse of P.FlipAngle degrees, required for DEPT
    
    MLEV16_Blocks = np.ceil((P.ReceiverPoints * ReceiverFilter.dwell)/((90.0+180.0+90.0)/90.0 * P.P20 * 16.0 +12)) + 1
    dead_time_blocks = np.int(np.ceil((ReceiverFilter.dead_time + P.Dead1) / ((90.0+180.0+90.0)/90.0 * P.P20 * 16.0 +12)) + 1)
    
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
                "jc_sf_txppm={0}".format(FrequencyX+(P.FrequencyX*P.TxPPMX*1.0e-6)),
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

        # {H} TX preparations/not-Decoupling
        Transmit1SelectPort(1.0,1)
        Transmit1LPEnable(1.0,0)
        Transmit1SetScale(5.0, P.TXAmplitude)                                                                                      

        # {X} TX preparations
        Transmit2SelectPort(1.0,1)
        Transmit2LPEnable(1.0,0)                        
        Transmit2SetScale(5.0, P.TXAmplitudeX)
        
        Delay(10000.0) # This is required for changing the relay state from tune mode

        # {X} RX preparations
        Receiver2Preamp(128.0, P.ReceiverAttenuation)
        Receiver2Filter(200.0, ReceiverFilter)
    
        Receiver1Preamp(128, 75)

        # Phase lists reset
        PH1.Reset()
        PH2.Reset()
        PH3.Reset()
        PH4.Reset()
        PH5.Reset()
        PHRX.Reset()

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):

            # MLEV-16 with composite pulses
            durations = [P.P20, 2 * P.P20, P.P20] * 16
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
                PH1.Reset()
                PH2.Reset()
                PH3.Reset()
                PH4.Reset()
                PH5.Reset()
                PHRX.Reset()

            with sequential:
                PH_1  = PH1.Inc()
                PH_2  = PH2.Inc()
                PH_3  = PH3.Inc()
                PH_4  = PH4.Inc()
                PH_5  = PH5.Inc()
                PH_RX = PHRX.Inc()

                Channel1SetBasePhase(10.0,0)                # Re-setting H-Channel phase
                Channel1SetFrequency(10.0, FrequencyD)      # Re-setting H-Channel frequency (SF)
                Channel1RestartSynth(10.0)                  # Re-starting H-Channel synthesiser

                Channel2SetBasePhase(10.0,0)                # Re-setting X-Channel phase
                Channel2SetFrequency(10.0, FrequencyX)      # Re-setting X-Channel frequency (SFX)
                Channel2RestartSynth(10.0)                  # Re-starting X-Channel synthesiser

                Delay(P.RecycleDelay-9.0e4)                 # Wait for recycling delay

                Channel1SetBasePhase(1.0, PH_1)             # Setting phase for P1, PH1 {H}
                Transmit1SetScale(5.0, P.TXAmplitude)
                Transmit1BlankingOn(1.0)                    # {H} TX unblank
                Delay(P.TXEnableTime)                       # Wait for TX enable time
                Transmit1(P.P90)                            # P1 {H}
                Transmit1BlankingOff(1.0)                   # {H} TX blank

                with parallel:                              # Parallel command instructions for H- and X-Channels

                    with sequential:                        # H-Channel commands

                        Delay(D2 - P.P90/2.0 - P.P180/2.0 - 3.0 - P.TXEnableTime) # Wait for delay between P1 and P2, {H}

                        Channel1SetBasePhase(1.0, PH_2)     # Setting phase for P2, PH2 {H}
                        Transmit1BlankingOn(1.0)
                        Delay(P.TXEnableTime)
                        Transmit1(P.P180)                   # P2, {H}
                        Transmit1BlankingOff(1.0)

                        Delay(D2 - P.P180/2.0 - PDEPT/2.0 - 3.0 - P.TXEnableTime) # Wait for delay between
                                                                                  # P2 and P3, {H}

                        Channel1SetBasePhase(1.0,PH_3)      # Setting phase for P3, PH3 {H}
                        Transmit1BlankingOn(1.0)
                        Delay(P.TXEnableTime)
                        Transmit1(PDEPT)                    # PDEPT, {H}, DEPT Pulse.
                        Transmit1BlankingOff(1.0)

                        Delay(D2 - (PDEPT)/2.0 - 7.0)       # Wait for delay between

                    with sequential:                        # X-Channel commands

                        Delay(D2 - P.P90/2 - P.P90X/2.0 - 2.0 - P.TXEnableTime) # Wait for P1 and D2, {X}

                        Channel2SetBasePhase(1.0, PH_4)     # Setting phase for P4, PH4 {X}
                        Transmit2BlankingOn(1.0)            # TX unblank, {X}
                        Delay(P.TXEnableTime)               # {X} TX Enable
                        Transmit2(P.P90X)                   # P4 {X}
                        Transmit2BlankingOff(1.0)           # TX blank, {X}

                        Delay(D2 - P.P90X/2.0 - P.P180X/2.0 - 3.0 - P.TXEnableTime) # Wait for delay between P4 and
                                                                                    # P5, {x}

                        Channel2SetBasePhase(1.0, PH_5)     # Setting phase for P5, PH5 {X}
                        Transmit2BlankingOn(1.0)            # TX unblank, {X}
                        Delay(P.TXEnableTime - 2.0)         # {X} TX Enable.. -2 for Transmit1 Events
                        Transmit2(P.P180X)                  # P5 {X}
                        Transmit2BlankingOff(P.Dead1)       # TX blank, {X}

                        Delay(D2 - P.P180X/2.0 - P.Dead1 - ReceiverFilter.dead_time +\
                              ReceiverFilter.group_delay - P.TXEnableTime - 2.0) # Wait for delay between P5 and Acquisition
                        
                        Transmit1SetScale(1.0, P.TXAmplitudeD)  # Enable Decoupler
                        Transmit1BlankingOn(1.0)
                        Delay(P.TXEnableTime)

                with parallel:
                
                    with sequential:                        # Starts Acq. on {X} Channel
                        Channel2SetBasePhase(1.0,0)
                        Receiver2Phase(1.0, PH_RX)
                        Delay(P.Dead1 - 2.0)
                        Delay(ReceiverFilter.dead_time)
                        Receiver2(1.0, P.ReceiverPoints)

                    with sequential:
                        Receiver1Phase(1.0,0)
                        for i in range(dead_time_blocks):
                            Receiver1Phase(1.0,0)
                            with parallel:
                                with sequential:
                                    Transmit1((90+180+90)/90.0 * P.P20 * 16 + 0.25*len(phases))
                                with sequential:
                                    for phase,duration in zip(phases,durations ):
                                        Channel1SetBasePhase(duration,phase)
                                        Receiver1Phase(0.25,0)
                                Receiver1Phase(0.25,0)
                            Receiver1Phase(0.25,0)

                Receiver1Phase(1.0,0)
                with repeat(np.int(MLEV16_Blocks)): # Decouple on 1H
                    with parallel:
                        with sequential:
                            Transmit1((90+180+90)/90.0 * P.P20 * 16 + 0.25*len(phases))
                        with sequential:
                            for phase,duration in zip(phases,durations):
                                Channel1SetBasePhase(duration,phase)
                                Receiver1Phase(0.25,0)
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
#
# 1.  AiS - 04/08/15 - Written with MLEV16
# 2.  AiS - 28/10/15 - MLEV in DEPT_MLEV pulse sequence was replaced by WALTZ4
# 3.  DCW - 08/05/16 - change parameters so SF, O1, RFA refer to the observe channel and SFD, O1D RFAD, etc refer to the decoupler channel
# 4.  DCW - 09/05/16 - add Nblock parameter for averaging raw data.
# 5.  RMB - 24/06/19 - Updated to meet new style guide for pulse sequence parameter naming.
# 6.  RMB - 04/07/19 - Updated for system parameters
# 7.  RMB - 22/07/19 - Filter updated to "SW" for system parameters
# 8.  RMB - 22/07/19 - "C P3" to "P3" for system parameters (it is an arbitrary pulse), ReceiverAttenuation updated to RA 
# 9.  RMB - 22/07/19 - "P3" change back to "C P3" as it was updated in error
# 10. RMB - 23/07/19 - OffsetPPM parameter and calculation added.  
# 11. RMB - 24/07/19 - Filter parameter name reinstated.
# 12. ML  - 12/08/18 - Removed C_P3 parameter. Substituted with "FlipAngle" for user-friendliness; used to calculate PDEPT = (FlipAngle/90) * P90
# 13. RMB - 13/08/19 - TxPPMX description text corrected  and FrequencyX definition corrected from Frequency to FrequencyX
# 14. AS  - 16/09/19 - Added TxPPMD, changed OffsetPPMX -> TxPPMX
# 15. AS  - 17/09/19 - Alpha-tests
# 16. CM  - 20/12/19 - Incremental compilation + callback, JCAMP, parameter validation, time calculation
# 17. CM  - 06/01/20 - Parameter descriptions
# 18. AS  - 25/05/21 - "Preview" instruction added
# 19. AS  - 22/12/21 - Updated to run RD>=0.1s
# 20. RJB - 08/03/23 - addition of 'def sequence_description():' and 'def sequence_basic():', Dummy Scans added
# 
# -----------------------------------------------------------------------------