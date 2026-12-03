# v8 
# Modifications at end of code

from firebird import *
from firebird.parallel import *
from firebird.YamlFilter import *
from firebird.Parameter import ParameterTypes, Parameter, ParameterBlock
from firebird.view.spectroscopy import ChooseFilter
from firebird.view.spectroscopy.PhaseListContainer import PhaseListContainer
from firebird.Helpers import LogStat
import numpy as np
import time
import datetime
import os as os
import struct
import pickle
import json

os.nice(-50)

@ParameterBlock
class Parameters:

#   Lock Parameters
    SF = Parameter("SF", 9.165, ParameterTypes.Double, "Lock Base Freq [MHz]")
    O1 = Parameter("O1", 0.0, ParameterTypes.Double, "Lock Freq Offset [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "Lock TX Freq Offset [PPM]")
    Dead1 = Parameter("Dead1", 30.0, ParameterTypes.Double, "Lock Probe Ringdown Time [us]")
    RD = Parameter("RD", 2000000, ParameterTypes.Int32,"Relaxation Delay [s]")
    RFA0 = Parameter("RFA0", 0.2, ParameterTypes.Double, "Lock TX Power [0.0..1.0]")
    TXEnable = Parameter("TXEnable", 20.0, ParameterTypes.Double, "TX Enable Time [us]")
    P90 = Parameter("P90", 150.0, ParameterTypes.Double, "Lock 90&#176; Pulse Width [us]")
    FlipAngleCoefficient = Parameter("FlipAngleCoefficient", 1.0, ParameterTypes.Double, "Lock Flip Angle Coefficient [0.0..1.0]")
    ReceiverAttenuation = Parameter("RA", 34, ParameterTypes.Int32, "RX Attenuation [0..77dB]")
    Filter = Parameter("Filter", "500000", ParameterTypes.String, "f2 Spectral Window [Hz]")
    NS = Parameter("NS", 5, ParameterTypes.Int32,"Scans")
    ReceiverPoints = Parameter("NP", 8096, ParameterTypes.Int32, "Acquisition Points")
    
    StartIntegratorPoint = Parameter("StartIntegratorPoint", 11, ParameterTypes.Int32,"First Integration Point")
    NumIntegratorPoints = Parameter("NumIntegratorPoints", 240, ParameterTypes.Int32, "Integrator Points")
    intGain = Parameter("intGain", 0.0038, ParameterTypes.Double, "Integrator Gain [0.0..1.0]") #0.0001
    DetPhase = Parameter("DetPhase", 0.0, ParameterTypes.Double, "Detection Phase [deg]")
    InitB0 = Parameter("InitB0", "0", ParameterTypes.Int32, "Initialise B0 at 0 [0=No, 1=Yes]")
    SendBackgroundData = Parameter("SendBackgroundData", "1", ParameterTypes.Int32, "Background Data [0=No, Num=Yes,how often]")
    Average = Parameter("Average", 0, ParameterTypes.Int32, "Average All Scans [0=No, 1=Yes]")
    ReportStatusHowOften = Parameter("ReportStatusHowOften", 50, ParameterTypes.Int32, "Number of Repeats to Report")


def run(comms):

    P = Parameters

    Params={'SF':P.SF,
            'O1':P.O1,
            'Dead1':P.Dead1,
            'RD':P.RD,
            'RFA0':P.RFA0,
            'TXEnable':P.TXEnable,
            'TxPPM':P.TxPPM,
            'P90':P.P90,
            'FlipAngleCoefficient':P.FlipAngleCoefficient,
            'ReceiverAttenuation':P.ReceiverAttenuation,
            'Filter':P.Filter,
            'NS':P.NS,
            'ReceiverPoints':P.ReceiverPoints,
            'StartIntegratorPoint':P.StartIntegratorPoint,
            'NumIntegratorPoints':P.NumIntegratorPoints,
            'intGain':P.intGain,
            'DetPhase':P.DetPhase,
            'InitB0':P.InitB0,
            'SendBackgroundData':P.SendBackgroundData,
            'Average':P.Average,
            'ReportStatusHowOften':P.ReportStatusHowOften,
            }

    def SaveAllotherparameters(Params):
        jfile= open('lockparameters8',"w")
        json.dump(Params,jfile,indent=0)
        jfile.close
        return

    def GetAllotherparameters():
        jfile=open('lockparameters8','r')
        pars=json.load(jfile)
        jfile.close
        return pars

    def checkandreport(B0_val):

        Bzero=(B0_val/2147483647.0)*1825.0         #B0 cal is +/-1825Hz
        if abs(Bzero)<=1700.0:
            statusstring="B0: %10.2fHz" %(Bzero)
        else:
            statusstring="B0 over range lock lost"
        comms.lock_status("Running : "+statusstring)
        LogStat("B0", Bzero, "Hz", "Lock", comms)

    def setphase32(phase):
        while phase>=360:
            phase=phase-360
        while phase<0:
            phase=phase+360
        hexphase = struct.unpack("I", struct.pack("I", int((phase/360.0) * 0xFFFFFFFE)))[0]
        Channel3WriteRegisterImmediate(0x123, hexphase)

    if not(onLockChannel==1):                      # only allow save Parameters if it's a foreground task
        SaveAllotherparameters(Params)

    Params=GetAllotherparameters()

    comms.log("Using SF              " +str(Params['SF']))
    comms.log("Using Offset Frequency " +str(Params['O1']))
    comms.log("Using Detector Phase   " +str(Params['DetPhase']))

    Frequency = Params['SF'] + (Params['O1']*1e-6) #+ (Params['TxPPM']*Params['SF']*1.0e-6)
    RX_Phase = 0.0
    FilterFile = ChooseFilter(Params['Filter'])
    ReceiverFilter = Filter(FilterFile)
    ReceiverTime = ReceiverFilter.dwell * Params['ReceiverPoints']

    IntegrationTime = ReceiverFilter.dwell *Params['NumIntegratorPoints']
    # PreIntegratorDelay = (ReceiverFilter.dwell*Params['StartIntegratorPoint'])-(ReceiverFilter.dwell*0.5)-1 # half a dwell fiddle to open just before actual sample point
    PreIntegratorDelay = ReceiverFilter.dwell*(Params['StartIntegratorPoint']-0.5)-1.0 # fraction of dwell fiddle to open just before actual sample point
    PostIntegratorDelay = ReceiverTime-PreIntegratorDelay-IntegrationTime

    if PostIntegratorDelay<=10.0: # need to check that the integrator is acquiring inside the RX data window (10uS guard band added)
        comms.log("Error: The Requested Lock Integration does not fit inside Lock Receiver data window ")
        return 1

    SetB0(0.0) # not used so just set to zero

    SendtoDMA=1                                 # send the data to the PCI express
    SendtoFeedback=1                            # send the data to the feedback integrator
    LockSetDataPath(1,SendtoDMA,SendtoFeedback) # Configure the lock data routing

    with sequential:

        Transmit3SelectPort(1,0)
        Transmit3LPEnable(1,0)
        Delay(10000.0)           # This is required for changing the relay state from tune mode

        Transmit3SetScale(5, Params['RFA0'])
        Receiver3Preamp(128, Params['ReceiverAttenuation'])
        Receiver3Filter(200, ReceiverFilter)
        Channel3SetFrequency(10, Frequency)

        LockSetScale(1,0)          # Set the lock scale

        if Params['InitB0']==1:    # If we want to start the B0 at zero then
            LockResetIntegrator(1) # clear the integrator
            LockTransfer(1)        # transfer the zero to B0
            comms.log("Integrator is reset")
            Delay(5000000.0)

        LockSetScale(1,Params['intGain']) # Set the lock scale

        if onLockChannel==1:
            Myloop = repeat_forever       # loop forever if lock sequence is a background task
            FlipAngleCoefficient = Params['FlipAngleCoefficient']
        else:
            Myloop = repeat(Params['NS']) # or just run for NS scans if lock sequence is a foreground task
            FlipAngleCoefficient = 1

        with Myloop:
            Channel3RestartSynth(10)
#            Channel3SetBasePhase(10, FromRegister(0x123)) # use phase value from hardware register that was written asynchronously
            Channel3SetBasePhase(10,Params['DetPhase'])
            Receiver3FilterFlush(20,ReceiverFilter)
            Transmit3BlankingOn(1)
            Delay(Params['TXEnable'])
            Transmit3(Params['P90'] * FlipAngleCoefficient)
            Transmit3BlankingOff(1)
            Channel3SetBasePhase(1,0)
            Receiver3Phase(1,RX_Phase)
            Delay(Params['Dead1']-3)
            Delay(ReceiverFilter.dead_time)
            Receiver3(1, Params['ReceiverPoints'])
            Delay(PreIntegratorDelay)                         # calc to allow gate to open just before required Sample point
            LockSetNumPoints(1,Params['NumIntegratorPoints']) # set up acquire for n data points into integrator
            LockEnableGate(1)                                 # trigger the gate for the integrator
            Delay(IntegrationTime)                            # Wait while hardware integrator accumulates
            Delay(PostIntegratorDelay)                        # wait for the receiver to acquire rest of data'
            LockTransfer(1)                                   # transfer the zero to B0
            Delay(Params['RD'])

    WriteToHardware()

    fid_data=[]
    host_data=[]

    TX2.setup_receive(Params['ReceiverPoints'],500,True)
    times=np.arange(0,Params['ReceiverPoints']*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1.0e6

    start()
    comms.log("started ")

    time.sleep(0.01) # Wait before trying to get data

    scans=0
    ReportStatusCount=0
    
    def get_FWHM(nmr_data, point_gap):
        '''get_line_height(nmr_data)
        This function returns the NMR line height of the tallest line in nmr_data and it's frequency in Hz

        Parameters
        ----------
        nmr_data    :   [complex]


        Returns
        -------
        Height of tallest line
        Frequency of tallest Line
        '''
        extended_data = np.zeros(4*len(nmr_data), dtype = np.complex)
        extended_data[:len(nmr_data)] = nmr_data
        ft = np.abs(np.fft.fft(extended_data))
        freqs = np.fft.fftfreq(len(extended_data),point_gap)

        line_height = ft.max()
        line_freq = freqs[ft.argmax()]
        
        for i in list(np.array(range(int(ft.argmax()),(int(ft.argmax())-128),-1))%(2**14)):
            if ft[i] < 0.5*ft[ft.argmax()]:
                leftwidth = 1e6*freqs[i]
                comms.log("i {0} left {1}".format(i, leftwidth))
                break
        for j in list(np.array(range(int(ft.argmax()),(int(ft.argmax())+128),1))%(2**14)):
            if ft[j] < 0.5*ft[ft.argmax()]:
                rightwidth = 1e6*freqs[j]
                comms.log("j {0} right {1}".format(j, rightwidth))
                break
                
        FWHM_out = (rightwidth - leftwidth)

        return line_height, line_freq, FWHM_out

    def scan_get_homogeneity(scan_data): #using scans as a static variable here
        '''get_scan_data()
        This function gets data from a single scan and returns it as a complex array
        
        Returns
        -------
        FID as an array of complex numbers
        '''
        nmr_data = [ scan_data[2*i] + 1j*scan_data[2*i+1] for i in range(len(scan_data)/2)]
        
        line_height, line_freq, FWHM_out = get_FWHM(nmr_data, ReceiverFilter.dwell)
        return line_height, line_freq, FWHM_out

    doloop=1
    while doloop==1:
        fid_data, fid_clipped = Receiver3WaitForData()
        scans=scans+1

        #comms.log("Scan Counter = "+str(scans))

        if fid_clipped:
            comms.log("Data is Clipped !!!!!!!!!!")

        if ReportStatusCount==Params['ReportStatusHowOften']: # Only report occasionally and this is probably quicker than checking time elapsed
            checkandreport(GetLockB0(2))                      # check if locked and report the condition
            ReportStatusCount=0
        else:
            ReportStatusCount=ReportStatusCount+1

        if Params['Average']==1:
            if scans==1:
                host_data = fid_data
            else:
                host_data += fid_data
        else:
            host_data = fid_data

        if TX2.data_ready() > 0: # There really should not be another data block ready to read if we are keeping up
            comms.log("Data is coming more in more quickly than we can process")
            

        if not(onLockChannel==1):
            if scans==Params['NS']:
                if len(host_data) == 8192 and scans == 5:           #
                    sigmagnitude = (np.array(host_data[::2], dtype='int64')**2 + np.array(host_data[1::2], dtype='int64')**2)**0.5
                    #snr_check = np.abs(host_data)                   #  Check during phase optimisation 
                    #snr_max = np.max(snr_check[:128])               #  if sample is inside the probe
                    #snr_noise = float(np.average(snr_check[-128:])) #
                    snr_max = float(np.max(sigmagnitude[:128]))
                    snr_noise = float(np.average(sigmagnitude[-128:]))
                    comms.log("first 128: {0}, last 128 {1}, SNR {2}".format(snr_max,snr_noise,(snr_max/snr_noise)))
                    #height, freq, FWHM = scan_get_homogeneity(host_data)
                    #comms.log("height {0} freq {1} FWHM = {2} Hz".format(height, freq,FWHM))
                    if (snr_max/snr_noise) < 6:
                        comms.error("No sample in probe")
                        comms.send_data(host_data, scans , times, is_clipped=fid_clipped, is_last_update=1,metadata={"NoSample":"true"} )
                    else:
                        comms.send_data(host_data, scans , times, is_clipped=fid_clipped, is_last_update=1,metadata={"LockData":"true"} )
                    doloop=0
                else:
                    comms.send_data(host_data, scans , times, is_clipped=fid_clipped, is_last_update=1,metadata={"LockData":"true"} )
                    doloop=0
            else:
                comms.send_data(host_data, scans , times, is_clipped=fid_clipped, is_last_update=0,metadata={"LockData":"true"} )
        else:
            if Params['SendBackgroundData']>0:
                if scans==Params['SendBackgroundData']:
                    comms.send_data(host_data, scans , times, is_clipped=fid_clipped, is_last_update=0,metadata={"LockData":"true"} )
                    #comms.log("Lock Data sent")
                    scans=0

#----------------------------------------------------------
# 1. AS - 05/09/19 - Modified from 'lock7.py'; 
#                       P90 = 150.0, 
#                       introduced PPM-parameter; 
#                       Alpha-test
# 2. AS - 16/09/19 - PPM -> TxPPM
# 3. AS - 17/09/19 - Alpha-tests done
# 4. CM - 23/10/19 - Added SNR check during the phase optimisation to detect sample in. If no sample return error status.
# ---------------------------------------------------------