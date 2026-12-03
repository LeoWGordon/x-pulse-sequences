#Source Type :  X-Pulse Pulse Sequence
#Name:          tune
#Description:   Pulse sequence for probe tuning and matching
#Author:        Hetal Patel
#Date Created:  05/02/2013
#History:

from firebird import *
from firebird.YamlFilter import Filter
from firebird.parallel import *
from firebird.Parameter import ParameterTypes, Parameter, ParameterBlock
import numpy as np
import time

@ParameterBlock
class Parameters(object):

    Sequence = Parameter("Sequence", "tuneD-x", ParameterTypes.String, "Sequence Name")
    FrequencyCentre = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyCentreX = Parameter("SFX", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyCentreX2 = Parameter("SFX2", 15.01, ParameterTypes.Double, "X Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    FrequencyOffsetX = Parameter("O1X", 0.0, ParameterTypes.Double, "X Freq Offset [Hz]")
    FrequencyOffsetX2 = Parameter("O1X2", 0.0, ParameterTypes.Double, "X2 Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [PPM]")
    TxPPMX = Parameter("TxPPMX", 0.0, ParameterTypes.Double, "X TX Freq Offset [PPM]")
    TxPPMX2 = Parameter("TxPPMX2", 0.0, ParameterTypes.Double, "X TX Freq Offset [PPM]")
    FrequencyRange  = Parameter("FrequencyRange", 4000000.0, ParameterTypes.Double, "Freq Range [Hz]")
    FrequencySteps  = Parameter("NP", 257, ParameterTypes.Int32, "Acquisition Points")
    SourceAmplitude = Parameter("RFA0", 0.5, ParameterTypes.Double, "H/F TX Power [0.0..1.0]")
    Filter = Parameter("Filter", "1000000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    Scans = Parameter("NS", 1, ParameterTypes.Int32, "Scans")
    META = Parameter("META", "{}", ParameterTypes.String,"Additional Information")

def run(comms):

    P = Parameters

    ReceiverFilter = Filter(P.Filter)
    filter_flush_time = 200.0

    frequency_range_Hz = np.linspace(-P.FrequencyRange/2.0, P.FrequencyRange/2.0, P.FrequencySteps)

    # Channel 1 Frequencies 
    FixedFrequency = P.FrequencyCentre + P.FrequencyOffset*1.0e-6 + P.FrequencyCentre*P.TxPPM*1.0E-6
    frequencies_MHz = FixedFrequency + frequency_range_Hz*1e-6 
    comms.log("CH1 Frequency = %3.7lf" %FixedFrequency)

    # Channel 2 Frequencies
    FixedFrequencyX = P.FrequencyCentreX + P.FrequencyOffsetX*1.0e-6 + P.FrequencyCentreX*P.TxPPMX*1.0E-6
    frequencies_MHz_X = FixedFrequencyX + frequency_range_Hz*1e-6 
    comms.log("CH2 Frequency = %3.7lf" %FixedFrequencyX)

    FixedFrequencyX2 = P.FrequencyCentreX2 + P.FrequencyOffsetX2*1.0e-6 + P.FrequencyCentreX2 * P.TxPPMX2*1.0E-6
    frequencies_MHz_X2 = FixedFrequencyX2 + frequency_range_Hz*1e-6 

    with parallel:
        # Channel 2 Tune Events
        with sequential:
            
            Transmit2SelectPort(1,0) #This redirects transmit signal to low power output
            Transmit2SetScale(5, P.SourceAmplitude)
            Transmit2LPEnable(1,1)

            #Setup Receiver
            Receiver2TuneMode(1000) #Set to tune mode
            Receiver2Filter(128, ReceiverFilter)
            Receiver2FilterFlush(filter_flush_time, ReceiverFilter)

            Channel2SetFrequency(5, FixedFrequencyX)
            Channel2SetBasePhase(5, 0)
            Channel2RestartSynth(10)

            for scan in range(P.Scans):
                Delay(200000)
                for frequency in frequencies_MHz_X:

                    Channel2SetFrequency(10, frequency)
                    Channel2RestartSynth(10)
                    #comms.log(frequency)

                    with parallel:
                        #Transmitter on
                        with sequential:
                            Transmit2(filter_flush_time + ReceiverFilter.dead_time + ReceiverFilter.dwell + 100)
                            Delay(100)

                        with sequential:
                            Receiver2FilterFlush(filter_flush_time,ReceiverFilter)
                            Delay(ReceiverFilter.dead_time)
                            Receiver2(ReceiverFilter.dwell,1)

                #Second X Nucleus
                for frequency in frequencies_MHz_X2:

                    Channel2SetFrequency(10, frequency)
                    Channel2RestartSynth(10)
                    #comms.log(frequency)

                    with parallel:
                        #Transmitter on
                        with sequential:
                            Transmit2(filter_flush_time + ReceiverFilter.dead_time + ReceiverFilter.dwell + 100)
                            Delay(100)

                        with sequential:
                            Receiver2FilterFlush(filter_flush_time,ReceiverFilter)
                            Delay(ReceiverFilter.dead_time)
                            Receiver2(ReceiverFilter.dwell,1)


            Receiver2Preamp(10000,40) #Resets Preamp to Normal Mode
            
        # Channel 1 Tune Events
        with sequential:
            
            Transmit1SelectPort(1,0) #This redirects transmit signal to low power output
            Transmit1SetScale(5, P.SourceAmplitude)
            Transmit1LPEnable(1,1)

            #Setup Receiver
            Receiver1TuneMode(1000) #Set to tune mode
            Receiver1Filter(128, ReceiverFilter)
            Receiver1FilterFlush(filter_flush_time, ReceiverFilter)

            Channel1SetFrequency(5, FixedFrequency)
            Channel1SetBasePhase(5, 0)
            Channel1RestartSynth(10)

            for scan in range(P.Scans):
                Delay(200000)
                for frequency in frequencies_MHz:

                    Channel1SetFrequency(10, frequency)
                    Channel1RestartSynth(10)
                    #comms.log(frequency)

                    with parallel:
                        #Transmitter on
                        with sequential:
                            Transmit1(filter_flush_time + ReceiverFilter.dead_time + ReceiverFilter.dwell + 100)
                            Delay(100)

                        with sequential:
                            Receiver1FilterFlush(filter_flush_time,ReceiverFilter)
                            Delay(ReceiverFilter.dead_time)
                            Receiver1(ReceiverFilter.dwell,1)

            Receiver1Preamp(10000,40) #Resets Preamp to Normal Mode


    WriteToHardware()
    TX0.setup_receive(len(frequency_range_Hz), 32, True) #P.Scans)
    TX1.setup_receive(len(frequency_range_Hz), 32, True) #P.Scans)
    comms.log("Setting up DMA for %d points" %len(frequency_range_Hz))

    data = []
    start()
    time.sleep(0.01)
    for i in range(P.Scans):
        data,isclipped = TX0.wait_for_data()
        data_x,isclippedx = TX1.wait_for_data()
        data_x2,isclippedx2 = TX1.wait_for_data()
        data_to_send = 0*data[:] # Create a data array with correct size
        
        # Magnitude, Normalise and Rescale 1H/19F Tune. Scaled to make it much smaller than the 13C trace  
        tune_curve = np.abs(data[::2] + 1j*data[1::2])
        tune_curve = np.int64(400000 * tune_curve / np.max(tune_curve)) # Scaled to fit into spinflow Tune Window

        # Magnitude, Normalise and Rescale X Tune
        tune_curve_x = np.abs(data_x[::2] + 1j*data_x[1::2])
        tune_curve_x = np.int64(800000 * tune_curve_x / np.max(tune_curve_x))  # Scaled to fit into spinflow Tune Window
        
        # Magnitude, Normalise and Rescale X2 Tune
        tune_curve_x2 = np.abs(data_x2[::2] + 1j*data_x2[1::2])
        tune_curve_x2 = np.int64(800000 * tune_curve_x2 / np.max(tune_curve_x2))  # Scaled to fit into spinflow Tune Window
              
        if isclipped:
            comms.log("CLIPPED!!!")
        
        # example dummy data that works:
        #x= "-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,0,1,2,3,4,5,6,7,8,9,10"
        #y1= "1000000,900000,800000,700000,600000,500000,400000,300000,200000,100000,0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000"
        #y2= "1100000,1000000,900000,800000,700000,600000,500000,400000,300000,200000,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000"
        #y3= "1200000,1100000,1000000,900000,800000,700000,600000,500000,400000,300000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000"
        
        x = ','.join(map(str, frequency_range_Hz)) 
        y1 = ','.join(map(str, tune_curve)) 
        y2= ','.join(map(str, tune_curve_x)) 
        y3= ','.join(map(str, tune_curve_x2)) 
        graphData = "{\"XValues\":\"" + x + "\",\"Y1Values\":\"" + y1 + "\",\"Y2Values\":\"" + y2 + "\",\"Y3Values\":\"" + y3 + "\"}"        
        data_to_send = 0*data[:]
        data_to_send[::2] = tune_curve
        comms.send_data(data_to_send, i+1, times=frequency_range_Hz, is_clipped=isclipped, is_last_update=(i==P.Scans-1), metadata={"Channels":"1", "GraphData":graphData})
