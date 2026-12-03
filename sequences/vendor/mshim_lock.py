from firebird import *
from firebird.YamlFilter import Filter
from firebird.parallel import *
from firebird.Parameter import ParameterTypes, Parameter, ParameterBlock
import numpy as np
import time

class PhaseList(object):
    def __init__(self, s):
        self._list = [ int(x) for x in s.split(",") ]
        self._current = 0

    def __call__(self):
        return self._list[self._current]

    def Inc(self):
        v = self._list[self._current]
        self._current += 1
        self._current = self._current % len(self._list)
        return v

    def Dec(self):
        v = self._list[self._current]
        self._current -= 1
        self._current = self._current % len(self._list)
        return v

    def Reset(self):
        self._current = 0



@ParameterBlock
class Parameters:
    Sequence = Parameter("Sequence", "mshim", ParameterTypes.String, "Sequence Name")

    #Frequency Parameters
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [PPM]")

    #Transmit Parameters
    P90 = Parameter("P90", 10.0, ParameterTypes.Double, "H/F 90&#176; Pulse Width [us]")
    P90Amplitude = Parameter("RFA0", 0.4, ParameterTypes.Double, "H/F TX Power [0.0..1.0]")

    P180 = Parameter("P180", 20.0, ParameterTypes.Double, "H/F 180&#176; Pulse Width [us]")
    #P180Amplitude = Parameter("RFA1", 0.4, ParameterTypes.Double, "H/F TX Power [0.0..1.0]")

    TXEnableTime = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [us]")

    #Receive Parameters
    ReceiverPoints = Parameter("NP", 32, ParameterTypes.Int32, "Acquisition Points")
    ReceiverGain = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0..78dB]")
    Filter = Parameter("Filter", "1000000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    Dead1 = Parameter("Dead1", 100.0 ,ParameterTypes.Double,"H/F Probe Ringdown Time [us]")

    #Phase Lists
    TX90Phase = Parameter("PH1", "0,180,90,270", ParameterTypes.String,"P1 RF-Pulse Phase")
    TX180Phase = Parameter("PH2", "0,0,90,90", ParameterTypes.String,"P2 RF-Pulse Phase")
    RXPhase = Parameter("PHRX", "0,180,90,270", ParameterTypes.String,"Acquisition Phase")

    #Gradient Parameters
    PhaseYSteps = Parameter("IG4", 2, ParameterTypes.Int32, "Phase Encode Dimension")
    PhaseZSteps = Parameter("IG6", 2, ParameterTypes.Int32, "Phase Encode Dimension")
    YGradientAmplitude = Parameter("GYPhase", 2000, ParameterTypes.Int32, "Y Phase Grad Amplitude [0..32767]")    
    ZGradientAmplitude = Parameter("GZPhase", 2000, ParameterTypes.Int32, "Z Phase Grad Amplitude [0..32767]")
       
    RampTime = Parameter("D70", 1.0, ParameterTypes.Int32,"Gradient Ramp Time [us]")

    XGradNorm = Parameter("FPX", 0.00003, ParameterTypes.Double, "X Grad Scaler [0.0..1.0]")
    YGradNorm = Parameter("FPY", 0.00003, ParameterTypes.Double, "Y Grad Scaler [0.0..1.0]")
    ZGradNorm = Parameter("FPZ", 0.00003, ParameterTypes.Double, "Z Grad Scaler [0.0..1.0]")

    ReadEncodeGradient = Parameter("G3", 2000, ParameterTypes.Int32, "Gradient Strength [0.0..1.0]")
                                                                                                  
                                                                                                  


                                                                                                    
    ReadDecodeGradient = Parameter("G7", 2000, ParameterTypes.Int32, "Gradient Strength [0.0..1.0]")
    SpoilerGradient = Parameter("G10", 1000, ParameterTypes.Int32, "Spoiler Grad Strength [0..32767]")
    CrusherGradient = Parameter("G50", 1000, ParameterTypes.Int32, "Crusher Grad Strength [0..32767]")
    
    ReadSettleTime = Parameter("D27", 500.0, ParameterTypes.Double, "Gradient Settle Time [us]")
    SpoilerDuration = Parameter("D13", 1000.0, ParameterTypes.Double, "Spoiler Grad Duration [us]")
    CrusherDuration = Parameter("D23", 500.0, ParameterTypes.Double, "Crusher Grad Duration [us]")
    


    #Sequence Timing Events
    Tau = Parameter("TAU", 30000.0, ParameterTypes.Double, "Tau Delay [us]")      
                                                               
                                                                                
    P90LeftOffset = Parameter("D29", 100.0, ParameterTypes.Double, "Pre-P90 Time Offset [us]")
    P90RightOffset = Parameter("D30", 100,ParameterTypes.Int32,"Post-P90 Time Offset [us]")
    NumScans = Parameter("NS", 4, ParameterTypes.Int32, "Scans")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32, "Relaxation Delay [s]")
    WalkDelay = Parameter("D34", 0.01, ParameterTypes.Double, "Anti-Walk Delay [us]")
    DeadTimeOffset=Parameter("D50", 10.0, ParameterTypes.Double, "Addition to Dead2 [us]")
 
def Grad1Ramp(RampTime, GradientAmplitude):
    Gradient1SlewRate(1,Parameters.XGradNorm*GradientAmplitude/RampTime)

def Grad2Ramp(RampTime, GradientAmplitude):
    Gradient1SlewRate(1,Parameters.YGradNorm*GradientAmplitude/RampTime)

def Grad3Ramp(RampTime, GradientAmplitude):
    Gradient1SlewRate(1,Parameters.ZGradNorm*GradientAmplitude/RampTime)
        
def run(comms):

    P = Parameters
    Frequency = P.FrequencyBase + (P.FrequencyOffset * 1e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)
    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)


    Phase90 = PhaseList( P.TX90Phase )
    Phase180 = PhaseList( P.TX180Phase )
    PhaseRX = PhaseList( P.RXPhase )
    
    RXPoints = P.ReceiverPoints
    RXFilter = Filter(P.Filter)
    RXTime = (RXFilter.dwell * RXPoints) #+ (RXFilter.dwell * 0.0000000005)
    
    Receiver1Preamp( 128, 30 )

    
     
    GradientSlewRateTime=0.003

    if P.PhaseYSteps > 1:   
        IG4 = np.linspace(-P.YGradientAmplitude, P.YGradientAmplitude, P.PhaseYSteps)
    else:
        IG4 = [0]
        
    if P.PhaseZSteps > 1:
        IG6 = np.linspace(-P.ZGradientAmplitude, P.ZGradientAmplitude ,P.PhaseZSteps)
    else:
        IG6 = [0]
        
    FPX = P.XGradNorm
    FPY = P.YGradNorm
    FPZ = P.ZGradNorm

    Matrix = np.array([
                        [FPX,  0,  0],
                        [0  ,FPY,  0],
                        [0  ,  0,FPZ]
                        ])     


    RampTime = P.RampTime

    #TX/RX Calculated Delays
    VirtualP90Offset = P.P90LeftOffset + P.P90RightOffset + P.P90/2

      
    #Phase on for Equivalent of SI*DW. Subtracting Ramp time to account for average duration of (rampup and down)/2  added during ramp up and down  
    PhaseOnTime = int( (P.ReceiverPoints * RXFilter.dwell)/2. - RampTime )
    
    #
    ReadEncodeTime = P.ReadSettleTime  + RXTime/2 - RampTime/2.
    ReadEncodeOffset = 2 * VirtualP90Offset + 3*P.TXEnableTime     
    ReadOffTo180 = P.Tau - 2*VirtualP90Offset  - ReadEncodeTime - PhaseOnTime - P.P180/2 - 3*RampTime
    P180ToReadOn = P.Tau - P.P180/2 - ReadEncodeTime - PhaseOnTime - 2*RampTime
    ReadDecodeTime = 2*(ReadEncodeTime + PhaseOnTime + 3*RampTime)
    
    comms.log("ReadEncodeTime %f, ReadEncodeOffset %f, ReadOffTo180 %f, P180ToReadOn %f, ReadDecodeTime  %f" %(ReadEncodeTime,
                                                                                                               ReadEncodeOffset,
                                                                                                               ReadOffTo180,
                                                                                                               P180ToReadOn,
                                                                                                               ReadDecodeTime ))
 
 
    loopCount = 0
    PhaseOn = RXTime/2. - RampTime
    StartOffset = P.P90LeftOffset + P.P90RightOffset
    
    #Sequence Starts Here
    comms.log("Starting Sequence Generation")
    with sequential:
        Channel1RestartSynth(10)
        
        
        Gradient1SlewRate(10,GradientSlewRateTime)
        Gradient2SlewRate(10,GradientSlewRateTime)
        Gradient3SlewRate(10,GradientSlewRateTime) 
        
        GradientMatrix(200,Matrix.T)
        
        Delay(1)
        Transmit1SelectPort(1,1)
        Transmit1LPEnable(1,0)
        Delay(10000)
        

        #Transmit1SetScale( 5, Parameters.TXAmplitude )
        Phase90.Reset()
        Phase180.Reset()
        PhaseRX.Reset()

        Receiver1Filter(200,RXFilter)
        Receiver1FilterFlush(200, RXFilter)
        Receiver1Preamp( 128, Parameters.ReceiverGain )

    # # for GZPhase in IG6: #Z Phase Encode Steps
        # # #comms.log("GZPhase : %s" %GZPhase)
    GZPhase = P.ZGradientAmplitude
    
    for i, GYPhase in enumerate(IG4): # Y Phase Encode Steps
        #comms.log("    GYPhase : %s" %GYPhase)
        #if i % 8 == 0:
            #do FID
        for NumScans in range(P.NumScans):  #Number of Scans
            #comms.log("        Scan : %s" %NumScans)
            
            loopCount +=1
                
            Ph90 = Phase90.Inc()
            Ph180 = Phase180.Inc()
            PhRX = PhaseRX.Inc()
                          
            with parallel:
                    
                with sequential_fixed:
                    Delay(P.RecycleDelay - 200)

                with sequential: # Shifted P90 Pulse
                    
                    Delay(VirtualP90Offset - P.P90LeftOffset + P.P90RightOffset)
                    Channel1SetFrequency(1.0, Frequency)
                    Channel1SetBasePhase(1.0,Ph90)
                    Transmit1SetScale(1.0,P.P90Amplitude)
                    Transmit1BlankingOn(P.TXEnableTime)
                    Transmit1(P.P90)
                    Transmit1BlankingOff(1.0)

                #Transmit and Receive Events
                with sequential:
                    Delay(VirtualP90Offset)
                    Delay(P.TXEnableTime + 3)
                    Delay(P.P90/2.)
                    # Wait for Tau
                    
                    Delay(P.Tau - P.P180/2.  
                          - 2*P.TXEnableTime-2*RampTime
                          - P.CrusherDuration-2-P.ReadSettleTime )
                    
                    
                    #Do crusher pulse
                    Gradient3SlewRate(1,P.CrusherGradient*FPX/(P.RampTime*32767.))
                    Gradient3(RampTime, P.CrusherGradient/32767.)
                    Delay(P.CrusherDuration)
                    Gradient3(RampTime, 0.0)
                    #Turn Gradient off                            
                    Gradient3(1,0)
                    Delay(P.ReadSettleTime)
                    
                    #Apply 180deg Pulse
                    Channel1SetBasePhase(1.0, Ph180)
                    Transmit1SetScale(1.0, P.P90Amplitude)
                    Transmit1BlankingOn(P.TXEnableTime)
                    Transmit1(P.P180)
                    Transmit1BlankingOff(1.0)
                    
                    #Do crusher pulse
                    Gradient3SlewRate(1,P.CrusherGradient*FPX/(P.RampTime*32767.))
                    Gradient3(RampTime, P.CrusherGradient/32767.)
                    Delay(P.CrusherDuration)
                    Gradient3(RampTime, 0.0)
                    #Turn Gradient off                            
                    Gradient3(1,0)
                    
                    
                    #Wait for tau
                    Delay(P.Tau - P.P180/2 - 2 - RXTime/2.- RXFilter.dead_time 
                          - 200 + RXFilter.group_delay
                          -2*RampTime-P.CrusherDuration-2)
                    
                    #Setup Receiver and Acquire Data
                    Receiver1FilterFlush(200.5, RXFilter)
                    #Transmit1Setup(P.TXEnableTime, 0, 1)
                    Channel1SetBasePhase(1,0)
                    Receiver1Phase(1, PhRX)
                    Delay(RXFilter.dead_time)
                    Receiver1(10,Parameters.ReceiverPoints)
                    Transmit1BlankingOff(RXTime)
                

                #Read Gradient Events
                with sequential:          
                    #Wait for P90 offset and gradient delay
                    Delay(VirtualP90Offset)
                    Delay(P.TXEnableTime + 3)
                    Delay(P.P90/2.)   #Centre of P90 Here
                    Delay(P.Tau - 3*P.RampTime - ReadEncodeTime - PhaseOnTime - P.P180/2.
                          - 1  - P.ReadSettleTime)
                    #Dephase Pulse
                    Gradient1SlewRate(1,np.absolute(P.ReadEncodeGradient)*FPX/(P.RampTime*32767.))
                    Gradient1(P.RampTime,P.ReadEncodeGradient/32767.)
                    #comms.log("%lf %lf" %(P.ReadEncodeGradient*FPX/(P.RampTime*32767.),P.ReadEncodeGradient/32767.))
                    Delay(ReadEncodeTime)
                    Delay(P.RampTime)
                    Delay(PhaseOnTime)
                    Gradient1(P.RampTime,0.0)
                    Gradient1(1,0)
                    Delay(P.ReadSettleTime)
                    #Wait for Echo
                    #Delay(ReadOffTo180)
                    Delay(P180ToReadOn)
                    #Rephase Pulse
                    Gradient1SlewRate(1,np.absolute(P.ReadDecodeGradient)*FPX/(P.RampTime*32767.))
                    Gradient1(RampTime, P.ReadDecodeGradient/32767.)
                    Delay(ReadDecodeTime)
                    Gradient1(RampTime, 0.0)
                    #Turn Gradient off                            
                    Gradient1(1,0)
                    Delay(500)
                    #Do spoiler pulse
                    with parallel:
                        with sequential:
                            Gradient1SlewRate(1,P.SpoilerGradient*FPX/(P.RampTime*32767.))
                            Gradient1(RampTime, P.SpoilerGradient/32767.)
                            Delay(P.SpoilerDuration)
                            Gradient1(RampTime, 0.0)
                            Gradient1(1,0)
                        with sequential:
                            Gradient2SlewRate(1,P.SpoilerGradient*FPY/(P.RampTime*32767.))
                            Gradient2(RampTime, P.SpoilerGradient/32767.)
                            Delay(P.SpoilerDuration)
                            Gradient2(RampTime, 0.0)
                            Gradient2(1,0)    
                        with sequential:
                            Gradient3SlewRate(1,P.SpoilerGradient*FPZ/(P.RampTime*32767.))
                            Gradient3(RampTime, P.SpoilerGradient/32767.)
                            Delay(P.SpoilerDuration)
                            Gradient3(RampTime, 0.0)
                            Gradient3(1,0)
                    
                with sequential:
                    Delay(VirtualP90Offset)
                    Delay(P.TXEnableTime + 3)
                    Delay(P.P90/2.)   #Centre of P90 Here
                    
                    Delay(P.Tau - 2*P.RampTime - PhaseOnTime - P.P180/2. - 1 
                          - P.ReadSettleTime-2*P.CrusherDuration)
                    with parallel:
                    
                        with sequential:
                            Gradient3SlewRate(1, abs(GZPhase*FPZ/(P.RampTime*32767.)))
                            Gradient3(P.RampTime, GZPhase/32767.)
                            Delay(PhaseOnTime)
                            Gradient3(P.RampTime, 0)
                            #Turn Gradient off off explicitly for safety                           
                            Gradient3(1,0)
                        
                        with sequential:
                            Gradient2SlewRate(1, abs(GYPhase*FPY/(P.RampTime*32767.)))
                            Gradient2(P.RampTime, GYPhase/32767.)
                            Delay(PhaseOnTime)
                            Gradient2(P.RampTime, 0)
                            #Turn Gradient off explicitly for safety                           
                            Gradient2(1,0)    

    comms.log("Writing to HW")
    #print_stack(GR0)
    WriteToHardware()
  
    comms.log("Setting up DMA for %d points and %d scans %d YSteps and %d ZSteps" %(RXPoints , P.NumScans ,  P.PhaseYSteps , P.PhaseZSteps))
    #TX0.setup_receive(RXPoints, P.NumScans * P.PhaseYSteps * P.PhaseZSteps)
    TX0.setup_receive(RXPoints, (P.NumScans) * P.PhaseYSteps)


    comms.log("Starting execution")
    start()
      
      
    finalData = []
    idx = 0
    
    totalscans=P.NumScans*P.PhaseYSteps
    
    #for phaseZSteps in range(P.PhaseZSteps):
    for i, phaseYSteps in enumerate(range(P.PhaseYSteps)):
        #calculate B0 shift
        for scans in range(P.NumScans):
            #comms.log("Waiting for data...")
            if scans == 0:
                data, clipped = TX0.wait_for_data()
            else:
                d, clipped = TX0.wait_for_data()
                data+=d
            #comms.log(data.shape)
            #comms.log("Got %d data points for scan %d phaseYstep %d  and phaseZstep %d" %(data.shape[0],scans,phaseYSteps, phaseZSteps) )
            comms.send_data(data, idx, times=np.arange(0, RXPoints*RXFilter.dwell, RXFilter.dwell) / 1000000.0,is_clipped=clipped)
            idx += 1

        finalData.append(data)
    
    dataTimes = np.arange(0,RXPoints*P.PhaseYSteps *RXFilter.dwell,RXFilter.dwell)/1000000.0
    comms.log("final data send sending %d points" %(len(dataTimes)))
    comms.send_data(np.concatenate(finalData),totalscans,times = dataTimes,is_last_update=(idx==totalscans))

#####
# 06/04/2020 HP Removed Extra TXEnable durations from various commands as the pre calculates
#            delays did not take those into account. This caused errors when TXEnable times > 100us at short P90 offsets.
#            also removed sections of commented out gradient sequential blocks.