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

    Sequence = Parameter("Sequence", "tune", ParameterTypes.String, "Sequence Name")
    FrequencyCentre = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [PPM]")
    FrequencyRange  = Parameter("FrequencyRange", 4000000.0, ParameterTypes.Double, "Freq Range [Hz]")
    FrequencySteps  = Parameter("NP", 257, ParameterTypes.Int32, "Acquisition Points")
    SourceAmplitude = Parameter("RFA0", 0.5, ParameterTypes.Double, "H/F TX Power [0.0..1.0]")
    Filter = Parameter("Filter", "1000000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    Scans = Parameter("NS", 1, ParameterTypes.Int32, "Scans")

def run(comms):

    P = Parameters

    filter_flush_time = 200.0

    FixedFrequency = P.FrequencyCentre + P.FrequencyOffset*1.0e-6 #+ (P.FrequencyCentre*P.TxPPM*1.0e-6) #Fixed Frequency Coming out of TX port
    ReceiverFilter = Filter(P.Filter)

    frequency_range_Hz = np.linspace(-P.FrequencyRange/2.0, P.FrequencyRange/2.0, P.FrequencySteps)
    frequencies_MHz = FixedFrequency + frequency_range_Hz*1e-6

    #comms.log(FixedFrequency)
    #comms.log(frequency_range_Hz)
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
    comms.log("Setting up DMA for %d points" %len(frequency_range_Hz))

    data = []
    start()
    time.sleep(0.01)
    for i in range(P.Scans):
        data,isclipped = TX0.wait_for_data()

        data_to_send = 0*data
        complex_signal = data[::2] + 1j*data[1::2]
        magnitude_signal = np.abs(complex_signal)
        data_to_send[::2] = 50*magnitude_signal 

        if isclipped:
            comms.log("CLIPPED!!!")

        comms.send_data(data_to_send, i+1, times=frequency_range_Hz, is_clipped=isclipped, is_last_update=(i==P.Scans-1))
