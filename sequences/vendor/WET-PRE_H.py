#-------------------------------------------------------------------------------
# Name:        WET-PRE_H.py
# Purpose:     Sequence for solvent suppression using WET with Shaped Pulse selective excitation
#              and DANTE pre-saturation
#              on X-Pulse spectrometer
#
#Experimet 11.18 
#200 and more NMR experiments: A Practical Course 2nd Edition
#Stefan Berger and Siegmar Braun
# Wiley-VCH
# 
# Author(s):   DW
#
# Copyright: (c) Oxford Instruments Magnetic Resonance, 2018-
#
# Created:     08/11/2018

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
            self.comms.log("seqTime WET-PRE_H Estimated: {0}, Real: {1}".format(1e-6*time_calculation(Parameters), self.end_time-self.start_time))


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
P1SH = check_range
RFASH1 = check_range

def time_calculation(P):
    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    Dead2 = ReceiverFilter.dead_time
    DW = ReceiverFilter.dwell
    
    t_scanTime = (328 + P.RecycleDelay + 5*P.TXEnableTime + 4*P.P90LP +
                 4*(2*(1+P.RampTime)+P.GradientOnTime) + 3*P.D1 + P.D2 +
                 4*P.P90 + P.Dead1-23 + Dead2 + ( DW * P.ReceiverPoints ) +
                 P.D43*1e6)
    
    t_acqTime = t_scanTime * (P.NumScans + P.DS)
    
    return t_acqTime

def sequence_description():
    
    seq_desc = "one-dimensional NMR spectrum on the {H/F} channel, with dual signal suppression using 'Water suppression Enhanced through T1 effects' (WET) and PREsaturation"
    
    return seq_desc

def sequence_basic():
    
    basic = "NS,RD,TxPPM,NP,Filter,D43,RFA1,P1SH,RFASH1,TxPPMP"
    
    return basic

@ParameterBlock
class Parameters:

	# Sequence name and basic parameter list for SpinFlow
    Sequence = Parameter("Sequence", "WET-PRE_H", ParameterTypes.String, "Sequence Name")
#   Basic = Parameter("Basic", "NS,RD,TxPPM,NP,Filter,D43,RFA1,P1SH,RFASH1,TxPPMP", ParameterTypes.String, "List of basic parameters")
        
    # General acquisition
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0, ParameterTypes.Double, "H/F TX Freq Offset [ppm]")
    
    ReceiverPoints = Parameter("NP", 16384, ParameterTypes.Int32, "Acquisition Points")
    ReceiverAttenuation = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0&#8230;77dB]",
                                RA, min=0, max=77)
    Filter = Parameter("Filter", "5208", ParameterTypes.String, "f2 Spectral Window [Hz]")
    
    # Scans
    NumScans = Parameter("NS", 8, ParameterTypes.Int32,"Scans")
    DS = Parameter("DS", 0, ParameterTypes.Int32, "Dummy Scans")
    
    # Hardware and other standard delays
    Dead1 = Parameter("Dead1", 100, ParameterTypes.Double, "H/F Probe Ringdown Time [&#956;s]")
    TXEnableTime = Parameter("TXEnable", 20, ParameterTypes.Double, "TX Enable Time [&#956;s]")
    RecycleDelay = Parameter("RD", 5000000, ParameterTypes.Int32,"Relaxation Delay [s]",
                              RD, min=100000, max=2000000000)
    
    D1 = Parameter("D2", 2000, ParameterTypes.Int32,"Refocus Delay [&#956;s]")
    D2 = Parameter("D3", 10000, ParameterTypes.Int32,"Final Delay [&#956;s]")
    
    # Hard pulses
    P90 = Parameter("P90", 1, ParameterTypes.Double, "H/F 90&#176; Pulse Width [&#956;s]")
    TXAmplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, 
                            "H/F TX Power [0.0..1.0]", RFA, min=0.0, max=1.0)
    
    # Decoupling
    
    # Gradients
    G1 = Parameter("G1",0.80,ParameterTypes.Double,"Gradient Strength [-1.0&#8230;1.0]")
    G2 = Parameter("G2",0.40,ParameterTypes.Double,"Gradient Strength [-1.0&#8230;1.0]")
    G3 = Parameter("G3",0.20,ParameterTypes.Double,"Gradient Strength [-1.0&#8230;1.0]")
    G4 = Parameter("G4",0.10,ParameterTypes.Double,"Gradient Strength [-1.0&#8230;1.0]")
    RampTime = Parameter("D70",500,ParameterTypes.Double,"Gradient Ramp Time [&#956;s]")
    GradientOnTime = Parameter("D71",1000, ParameterTypes.Double,"Gradient Duration [&#956;s]")
    
    # Soft/Selective pulses
    Shape1 = Parameter("SH1", "GAUSS201",  ParameterTypes.String,"P1 Pulse Shape")
    Shape2 = Parameter("SH2", "GAUSS201",  ParameterTypes.String,"P2 Pulse Shape")
    Shape3 = Parameter("SH3", "GAUSS201",  ParameterTypes.String,"P3 Pulse Shape")
    Shape4 = Parameter("SH4", "GAUSS201",  ParameterTypes.String,"P4 Pulse Shape")
    Scale1 = Parameter("Scale1", 0.9044, ParameterTypes.Double,"81.4&#176; Scale Factor")	
    Scale2 = Parameter("Scale2", 1.1267, ParameterTypes.Double,"101.4&#176; Scale Factor")	
    Scale3 = Parameter("Scale3", 0.7700, ParameterTypes.Double,"69.3&#176; Scale Factor")	
    Scale4 = Parameter("Scale4", 1.7889, ParameterTypes.Double,"161.0&#176; Scale Factor")
    
    # Special acquisition
    
    # Sequence specific
    P90LP = Parameter("P1SH", 150000, ParameterTypes.Double, 
                      "P1 Shaped Pulse Width [&#956;s]", P1SH, min=1000.0, max=300000.0)
    TXAmplitudeSP = Parameter("RFASH1", 0.100, ParameterTypes.Double, 
                              "Shaped Pulse TX Power [0.0&#8230;0.1]", RFASH1, min=0.0, max=0.555)
    
    D41 = Parameter("D41", 1.01, ParameterTypes.Double, "Dante P1 Duration (P90/n) [&#956;s]")
    D42 = Parameter("D42", 3570, ParameterTypes.Int32,"Dante D1 Duration [&#956;s]")	
    D43 = Parameter("D43", 1, ParameterTypes.Double,"Presat Duration [s]")
    PresatAmp = Parameter("RFA1", 0.4, ParameterTypes.Double, "Presat TX Power [0.0&#8230;1.0]")
    TxPPMP = Parameter("TxPPMP", 0, ParameterTypes.Double, "Presat Freq Offset [ppm]")
    
    # Phases
    TX_PH1 = Parameter("PH1","0", ParameterTypes.String,"P1 RF-Pulse Phase")
    TX_PH2 = Parameter("PH2","90", ParameterTypes.String,"P2 RF-Pulse Phase")
    TX_PH3 = Parameter("PH3","90", ParameterTypes.String,"P3 RF-Pulse Phase")
    TX_PH4 = Parameter("PH4","90", ParameterTypes.String,"P4 RF-Pulse Phase")
    TX_PH5 = Parameter("PH5","90,270,270,90,180,0,0,180", ParameterTypes.String,"P5 RF-Pulse Phase")
    TX_PH6 = Parameter("PH6","180,0,180,0,270,90,270,90", ParameterTypes.String,"P6 RF-Pulse Phase")
    TX_PH7 = Parameter("PH7","270,90,90,270,0,180,180,0", ParameterTypes.String,"P7 RF-Pulse Phase")
    TX_PH8 = Parameter("PH8","0,180,0,180,90,270,90,270", ParameterTypes.String,"P8 RF-Pulse Phase")
    RX_Phase = Parameter("PHRX","0,180,0,180,90,270,90,270", ParameterTypes.String,"Acquisition Phase")

def run(comms):

    P = Parameters

    Frequency = (P.FrequencyBase + P.FrequencyOffset * 1e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)

    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    ReceiverTime = ReceiverFilter.dwell * ( P.ReceiverPoints + 0.99 )

    TXPH1 = PhaseListContainer(P.TX_PH1)
    TXPH2 = PhaseListContainer(P.TX_PH2)
    TXPH3 = PhaseListContainer(P.TX_PH3)	
    TXPH4 = PhaseListContainer(P.TX_PH4)	
    TXPH5 = PhaseListContainer(P.TX_PH5)
    TXPH6 = PhaseListContainer(P.TX_PH6)
    TXPH7 = PhaseListContainer(P.TX_PH7)
    TXPH8 = PhaseListContainer(P.TX_PH8)
    RXPhase = PhaseListContainer(P.RX_Phase)
    
    Matrix = np.array([
                       [0,0,0],
                       [0,0,0],
                       [0,0,1]
                       ])     


    GradientMatrix(200,Matrix.T)
    
    dloop = P.D43*1e6/(P.D41+P.D42)
    
    points = P.ReceiverPoints
    times=np.arange(0, points*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1000000.0
    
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

# Prepare transmit1 channel for Dante
        Delay(1)
        Transmit1SelectPort(1,1)
        Transmit1LPEnable(1,0)
        Delay(10000) # This is required for changing the relay state from tune mode
        Transmit1SetScale( 5, P.TXAmplitude )
    

        # Prepare receiver
        Receiver1Preamp(128,P.ReceiverAttenuation)
        Receiver1Filter(200,ReceiverFilter)

        # Setting phase value to first one in phase lists
        TXPH1.Reset()
        TXPH2.Reset()
        TXPH3.Reset()	
        TXPH4.Reset()		
        TXPH5.Reset()
        TXPH6.Reset()
        TXPH7.Reset()
        TXPH8.Reset()
        RXPhase.Reset()

    for seqScans in range(P.NumScans+P.DS):
        with sequential_main(seqScans,P.NumScans+P.DS):
        
            if seqScans == P.DS:
               TXPH1.Reset()
               TXPH2.Reset()
               TXPH3.Reset()	
               TXPH4.Reset()		   
               TXPH5.Reset()
               TXPH6.Reset()
               TXPH7.Reset()
               TXPH8.Reset()
               RXPhase.Reset()

            with sequential:

                # Increments phase value
                TX_PH1 = TXPH1.Inc() + 105.13          #phase shift between HP and LP TX!!!
                TX_PH2 = TXPH2.Inc() + 105.13          #phase shift between HP and LP TX!!!
                TX_PH3 = TXPH3.Inc() + 105.13          #phase shift between HP and LP TX!!!
                TX_PH4 = TXPH4.Inc() + 105.13          #phase shift between HP and LP TX!!!	
                TX_PH5 = TXPH5.Inc()
                TX_PH6 = TXPH6.Inc()
                TX_PH7 = TXPH7.Inc()
                TX_PH8 = TXPH8.Inc()
                RX_Phase = RXPhase.Inc()
     
                Receiver1FilterFlush(200,ReceiverFilter)   # Clean filter, take 200us

                Delay(P.RecycleDelay-9.0e4)                # Wait for relaxation delay (repetition time RD), (3..5 * T1max)

                # set transmit frequency for shaped pulses
                Channel1SetFrequency(1, Frequency+(P.TxPPMP * P.FrequencyBase/1E6)) # set transmit frequency for selective pulse
                Channel1RestartSynth(1)	
                
                # Presat (for D1)
                Channel1SetBasePhase(10,0)
                Transmit1SetScale( 5, P.PresatAmp )
                #Transmit1BlankingOn(1)
                #Delay(P.TXEnableTime)
                comms.log("Dante time is {0} seconds".format(1e-6*dloop*(P.D41+P.D42)))
                with repeat(dloop):
                    Delay((P.D42/2.)-P.TXEnableTime)
                    Transmit1BlankingOn(1)
                    Delay(P.TXEnableTime)
                    Transmit1(P.D41)
                    Transmit1BlankingOff(1)
                    Delay(P.D42/2.)
                Transmit1BlankingOff(1)
                
                Channel1SetFrequency(1, Frequency+(P.TxPPM * P.FrequencyBase/1E6)) # set transmit frequency for selective pulse
                Channel1RestartSynth(1)	
                
                # set channel to LP
                Transmit1SelectPort(1,0)
                Transmit1LPEnable(1,1) 

                # selective Pulse 1 81.4 degree flip angle ph1
                
                Channel1SetBasePhase(10,TX_PH1)
                Transmit1SetScale( 5, P.TXAmplitudeSP*P.Scale1)
                #Transmit1BlankingOn(1)
                Delay(P.TXEnableTime)
                Transmit1ShapedPulse(P.P90LP, TX_PH1, P.Shape1)
                #Transmit1BlankingOff(1)			
                    
                # Gradient 1
                Gradient3SlewRate(1,P.G1/P.RampTime)
                Gradient3(P.RampTime, P.G1)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0.0)                         
                Gradient3(1,0)                     # Turn Gradient off explicitly
                    
                # refocus delay
                Delay(P.D1)

                # selective Pulse 2 101.4 degree flip angle ph2
                
                Channel1SetBasePhase(10,TX_PH2)
                Transmit1SetScale( 5, P.TXAmplitudeSP*P.Scale2)
                #Transmit1BlankingOn(1)
                Delay(P.TXEnableTime)
                Transmit1ShapedPulse(P.P90LP,TX_PH2,P.Shape2)
                #Transmit1BlankingOff(1)					
                                
                # Gradient 2
                Gradient3SlewRate(1,P.G2/P.RampTime)
                Gradient3(P.RampTime, P.G2)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0.0)                         
                Gradient3(1,0)                     # Turn Gradient off explicitly
                    
                # refocus delay
                Delay(P.D1)
                
                # selective Pulse 3 69.3 degree flip angle ph3
                
                Channel1SetBasePhase(10,TX_PH3)
                Transmit1SetScale( 5, P.TXAmplitudeSP*P.Scale3)
                #Transmit1BlankingOn(1)
                Delay(P.TXEnableTime)
                Transmit1ShapedPulse(P.P90LP,TX_PH3,P.Shape3)
                #Transmit1BlankingOff(1)	
                

                # Gradient 3
                Gradient3SlewRate(1,P.G3/P.RampTime)
                Gradient3(P.RampTime, P.G3)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0.0)                         
                Gradient3(1,0)                     # Turn Gradient off explicitly
                    
                # refocus delay
                Delay(P.D1)
        
                # selective Pulse 4 161.0 degree flip angle ph4
                
                Channel1SetBasePhase(10,TX_PH4)
                Transmit1SetScale( 5, P.TXAmplitudeSP*P.Scale4)
                #Transmit1BlankingOn(1)
                Delay(P.TXEnableTime)
                Transmit1ShapedPulse(P.P90LP,TX_PH4,P.Shape4)
                #Transmit1BlankingOff(1)				
                
                
                # Gradient 4
                Gradient3SlewRate(1,P.G4/P.RampTime)
                Gradient3(P.RampTime, P.G4)
                Delay(P.GradientOnTime)
                Gradient3(P.RampTime, 0.0)                         
                Gradient3(1,0)                     # Turn Gradient off explicitly

                # set channel to HP
                Transmit1SelectPort(1,1)  
                Transmit1LPEnable(1,0)
                
                # set transmit frequency to centre frequency
                #Channel1SetFrequency(1, Frequency)  
                #Channel1RestartSynth(1)					
                    
                # final delay
                Delay(P.D2)
                
                # Composite Excitation: 4 Hard 90 degree Pulses P5, P6, P7, P8, PH5, PH6, PH7, PH8
                #Frequency = P.FrequencyBase + ((P.FrequencyOffset) * 1e-6) # reset receiver frequency to O1
                #Channel1SetFrequency(10,Frequency)
                Transmit1SetScale(5,P.TXAmplitude)
                Transmit1BlankingOn(1)
                Delay(P.TXEnableTime)
                Channel1SetBasePhase(10,TX_PH5)
                Transmit1(P.P90) 
                Channel1SetBasePhase(10,TX_PH6)
                Transmit1(P.P90) 
                Channel1SetBasePhase(10,TX_PH7)
                Transmit1(P.P90) 
                Channel1SetBasePhase(10,TX_PH8)
                Transmit1(P.P90) 
                
                Transmit1BlankingOff(1)                     # Blanking TX, takes 1us
                
                Channel1SetBasePhase(1,0)                   # Setting base (reference) phase for receiver, takes 1us
                Receiver1Phase(1,RX_Phase)                  # Setting phase for receiver/detection
                Delay(P.Dead1-23)                           # Wait for probe ringing time, Dead1 (us)
                Delay(ReceiverFilter.dead_time)             # Wait for Dead2
                Receiver1(P.ReceiverPoints*ReceiverFilter.dwell, P.ReceiverPoints)  # Acquisition
        
        Delay(9.0e4)
        WriteToHardware(seqScans, P.NumScans+P.DS)
        TX0.setup_receive(points,32,scan=seqScans,circular=True)
        start(seqScans, P.NumScans+P.DS)
        TX0.wait_for_data(seqScans, P.NumScans+P.DS, RecvCallback)
        comms.log("Loop = %s exec time = %s compile %s" % (seqScans, get_single_scan_execution_time(), Get_Compilation_Time()))

# --------------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
#
# 1. CM  - 13/01/20 - Updated for SpinFlow v3.0 with incremental, JCAMP, callback, 
#                     sequence time and parameter validation
# 2. CM  - 21/01/20 - Added DANTE pre-saturation
# 3. AS  - 25/05/21 - "Preview" instruction added
# 4. RJB - 01/10/21 - Updated List of Basic Parameters
# 5. AS  - 23/12/21 - Updated to run RD>=0.1s
# 6. RJB - 24/03/22 - Added TxPPMP as Basic Parameter
# 7. RJB - 17/05/23 - addition of 'def sequence_description():' and 'def sequence_basic():'
# 
# -----------------------------------------------------------------------------