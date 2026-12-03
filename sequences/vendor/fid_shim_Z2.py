#-------------------------------------------------------------------------------
# Name:        fid_shim.py
# Purpose:     Auto xyz shimming pulse sequence for pulsar spectrometer. Optimization built in.
#
# Author:      HP
#
# Created:     23/10/2019
# Copyright:   (c) Oxford Instruments Magnetic Resonance, 2019
# Version:     1.0
 
                                       
       
#-------------------------------------------------------------------------------

from firebird import *
from firebird.parallel import *
from firebird.YamlFilter import *
from firebird.Parameter import ParameterTypes, Parameter, ParameterBlock
from firebird.view.spectroscopy import ChooseFilter
from firebird.view.spectroscopy.PhaseListContainer import PhaseListContainer
import numpy as np
import time



class Shims(object):
    ''' This class is designed to contol shim values on the Firebird hardware.
    The aim is to make getting ans setting of shims robust and efficient
    '''
    def __init__(self,shims = ['X','Y','Z','z2'], orders_multiplier=[1,1,1,5], comms=""):
        self.shim_dict = {}
        self.orders_multiplier = orders_multiplier
        for shim in shims:
            self.shim_dict[shim] = self.get_shim(shim)
            comms.log( shim + str(self.shim_dict[shim]))
        
    def get_shim(self,shim):
        '''get_shim(shim)
        This function gets the current value of the shim named shim. The shim values are stored at the following location http://localhost/shimData
    
        Parameters
        ----------
        shim : string shim to get

        Returns
        -------
        current value of shim
        '''
        system_shim_url = "http://localhost/shimData"
        #read shim value
        try:
            current_value = urllib.urlopen(system_shim_url + "/" + shim).read()
        except:
            return "Error : Error: Could not connect to shim {0} " + str("~" + system_shim_url + "/" + shim) 
        #Split shim,value combination string in current_valur to a shim name and value
        try:
            shim,value = current_value.split(':')[0][2:-1], float(current_value.split(':')[1][:-1])
            self.shim_dict[shim] = value
        except:
            return "Error : Could not read value of shim {}" + "~" + str(shim)
    
        return value
        
    def set_shim(self,shim, value):
        '''set_shim(shim, value)
        This function sets the current value of the shim named shim to value. The shim values are stored at the following location http://localhost/shimData
    
        Parameters
        ----------
        shim : string 
            shim to set
        value: float
            Shim value to set
        Returns
        -------
        The actual value the shimhas been set to. Note: this may not be the value requested as there is a fixed set of values the shims can be set to
        '''
        system_shim_url = "http://localhost/shimData"
        try:
            f=urllib.urlopen(system_shim_url, 'data='+ urllib.quote('{' + '"' + shim + '"' + ':' + str(value) + '}'))
            f.close()
            time.sleep(1)
            new_value = self.get_shim(shim)
            self.shim_dict[shim] = new_value
        except Exception, e:
            comms.log(str(e))
            return "Error: Could not set shim {0} to value {1} at URL {2} ~" + ",".join(str(shim), str(value), system_shim_url)
        
        return new_value

    def increment_shim(self,shim,increment):
        '''increment_shim(shim, increment)
        This function changes the value of shim by increment. 
        if abs(change) <0.01 change = 0, 
        if 0.1<abs(change)<0.03 change = 0.2 *
        if abs(change) > 0.03 change = change *
        * As shim values are quantised the shim will be incremented to the next value based on the above consitions  

        Parameters
        ----------
        shim : string
            shim to chnage
        increment : float
            change in shim value

        Result
        ------
            new shim value

        '''
        if abs(increment) < 0.01:
            return self.shim_dict[shim]
        if abs(increment) >= 0.01 and abs(increment) < 0.3:
            real_increment = 0.02*np.sign(increment) + 0.001 
        if abs(increment) >= 0.03:
            real_increment = increment

        new_shim_value = self.set_shim(shim, self.shim_dict[shim]+real_increment)
        self.shim_dict[shim] = new_shim_value

        return new_shim_value

@ParameterBlock
class Parameters:

                                                                                        

    Sequence = Parameter("Sequence", "fid_shim_z2", ParameterTypes.String, "Sequence Name")
    FrequencyBase = Parameter("SF", 59.7, ParameterTypes.Double, "H/F Base Freq [MHz]")
    FrequencyOffset = Parameter("O1", 0.0, ParameterTypes.Double, "H/F Offset Freq [Hz]")
    TxPPM = Parameter("TxPPM", 0.0, ParameterTypes.Double, "H/F TX Freq Offset [PPM]")

    P90 = Parameter("P90", 10, ParameterTypes.Double, "H/F 90&#176; Pulse Width [us]")
    Dead1 = Parameter("Dead1", 100, ParameterTypes.Double, "H/F Probe Ringdown Time [us]")

    TXAmplitude = Parameter("RFA0", 0.2, ParameterTypes.Double, "H/F TX Power [0.0..1.0]")
    TXEnableTime = Parameter("TXEnable", 20, ParameterTypes.Double, "TX Enable Time [us]")

    ReceiverPoints = Parameter("NP", 16384, ParameterTypes.Int32, "Acquisition Points")
    ReceiverAttenuation = Parameter("RA", 24, ParameterTypes.Int32, "RX Attenuation [0..77dB]")
    Filter = Parameter("Filter", "10000", ParameterTypes.String, "f2 Spectral Window [Hz]")

    NumScans = Parameter("NS", 1000, ParameterTypes.Int32,"Scans")
    RecycleDelay = Parameter("RD", 2000000, ParameterTypes.Int32,"Relaxation Delay [s]")

    TX90Phase = Parameter("PH1","0,180,90,270", ParameterTypes.String,"P1 RF-Pulse Phase")
    RXPhase = Parameter("PHRX","0,180,90,270", ParameterTypes.String,"Acquisition Phase")

    ShimStep = Parameter("ShimStep",2.2,ParameterTypes.Double, "Shim Step Size")

def run(comms):

    P = Parameters

    Frequency = P.FrequencyBase + (P.FrequencyOffset*1.0e-6) + (P.FrequencyBase*P.TxPPM*1.0e-6)

    Channel1SetFrequency(10,Frequency)
    Channel1RestartSynth(10)

    FilterFile = ChooseFilter(P.Filter)
    ReceiverFilter = Filter(FilterFile)
    ReceiverTime = ReceiverFilter.dwell * (P.ReceiverPoints + 0.99)

    TX90Phase = PhaseListContainer(P.TX90Phase)
    RXPhase = PhaseListContainer(P.RXPhase )

    # Reset BO when doing XYZ shim
    LockResetIntegrator(1) # clear the integrator
    LockTransfer(1)        # transfer the zero to B0
    comms.log("Integrator is reset")
    Delay(5000000.0)


    with sequential:


        Transmit1SelectPort(1,1)
        Transmit1LPEnable(1,0)
        Delay(10000) # This is required for changing the relay state from tune mode
        Transmit1SetScale(5, P.TXAmplitude )
        
        Receiver1Preamp(128, P.ReceiverAttenuation )
        Receiver1Filter(200, ReceiverFilter)

        TX90Phase.Reset()
        RXPhase.Reset()

    for seqScans in range(P.NumScans):

        with sequential:
            TXPhase = TX90Phase.Inc()
            RX_Phase = RXPhase.Inc()
            Channel1SetFrequency(10, Frequency)
            Channel1SetBasePhase(10, TXPhase)
            Channel1RestartSynth(10)
            Receiver1FilterFlush(200, ReceiverFilter)

            Delay(P.RecycleDelay)
            Transmit1BlankingOn(1)
            Delay(P.TXEnableTime)
            Transmit1(P.P90)
            Transmit1BlankingOff(1)
            Channel1SetBasePhase(1,0)
            Receiver1Phase(1,RX_Phase)
            Delay(P.Dead1-3)
            Delay(ReceiverFilter.dead_time)
            Receiver1(P.ReceiverPoints*ReceiverFilter.dwell, P.ReceiverPoints)

    WriteToHardware()

    points = P.ReceiverPoints
    TX0.setup_receive(points,32, True)
    times=np.arange(0, points*ReceiverFilter.dwell, ReceiverFilter.dwell) / 1.0e6
    start()


    def get_line_height(nmr_data, point_gap):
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

        return line_height, line_freq

    def scan_get_homogeneity(is_last_scan = False, message = "", progress = 0, scans = {'count':0}): #using scans as a static variable here
        '''get_scan_data()
        This function gets data from a single scan and returns it as a complex array
        
        Returns
        -------
        FID as an array of complex numbers
        '''
        scan_data,clipped = TX0.wait_for_data()
        scan_data = np.int32(np.round(scan_data / ReceiverFilter.gain))
        scans['count'] +=1
        comms.send_data(scan_data, scans['count'], times, is_clipped=clipped, is_last_update = is_last_scan, 
                        metadata = {'message':message, 'progress': progress} )
        nmr_data = [ scan_data[2*i] + 1j*scan_data[2*i+1] for i in range(P.ReceiverPoints)]
        
        line_height, line_freq = get_line_height(nmr_data, ReceiverFilter.dwell)
        lock_lag = TX0.data_ready()
        return clipped, line_height, line_freq, lock_lag
  
    progress = 0 #Measures progress of shimming
    #Run 10 dummy scans to get system into steady state
    comms.log("Getting into steady state") 
    for dummy_scans in range(10):
        progress = (dummy_scans/10.0)*8   #This dives dummy scans a progree up to 8 percent
        scan_get_homogeneity( is_last_scan = False, message = "Getting into steady state", progress = progress )
    
    shims = Shims(shims = ['X','Y','Z','z2'], comms=comms)
    order_multiplier = [1,1,1,5]
    #Shimming Variables Initialization
    x_shim = shims.shim_dict["X"]
    y_shim = shims.shim_dict["Y"]
    z_shim = shims.shim_dict["Z"]
    z2_shim = shims.shim_dict["z2"]
    comms.log(str(shims.shim_dict))
    comms.log("Start values for shims X:%lf Y:%lf Z:%lf z2:%lf" %(x_shim, y_shim, z_shim, z2_shim))

    shim_map = np.zeros(5*1000).reshape(1000,5) #Create an empty array to hold shim map 
    #shim_map[[X,Y,Z,Signal]............]
    
    #Get starting position
    map_count = 0
    current_homogeneity  = scan_get_homogeneity(is_last_scan = False, message = "Starting shimming" , progress = progress)[1]
    shim_map[map_count][...] = [x_shim, y_shim, z_shim, z2_shim, current_homogeneity]

    #shim optimization-----------------------------------------------------------------------------
    np.random.seed()
    delta_pattern = P.ShimStep*np.array([-0.02, 0.02, 0.02, 0.02, 0.02])
    change_pattern = ['X','Y','Z','Y','Z','X','z2','Z','Y','X','z2','Y','Z','X']
    
    for j, shim in enumerate(change_pattern):
        #delta_pattern = pow(-1,np.random.randint(2))*delta_pattern 
        
        coarse_scalar = 10 if (j < 7) else 1
        if shim == "z2":
            multiplier = 5.0 * coarse_scalar 
        elif shim == "Z":
            multiplier = 0.5 * coarse_scalar 
        else:
            multiplier = 1.0 * coarse_scalar
            
        comms.log("changing shim %s with delta pattern %s" %(str(shim), str(delta_pattern * multiplier)))

        maximised_current = False
        while(not(maximised_current)):
            #Run through changes in change pattern
                                                                                                
            shim_start = shims.shim_dict[shim]
            shim_values = []#holds shim values for current run through delta pattern

            homogeneity = np.zeros(len(delta_pattern)) #Holds homogeneity values for current run through delta pattern
            for i,delta in enumerate(delta_pattern):

                shims.increment_shim(shim, multiplier*delta)
                map_count +=1
                shim_values.append(shims.shim_dict[shim])
                #Do scan and get homogeneity
                clipped, homogeneity[i], freq, lock_lag = scan_get_homogeneity(is_last_scan = False, 
                                                                                message = "Optimizing shim {0}~" + str(shim) , 
                                                                                progress = progress + i)

                shim_map[map_count][...] = [shims.shim_dict['X'], shims.shim_dict['Y'], shims.shim_dict['Z'], shims.shim_dict['z2'], homogeneity[i]]
                comms.log("X: %lf Y: %lf Z: %lf z2: %lf -> %lf" %(  shims.shim_dict['X'], 
                                                                    shims.shim_dict['Y'], 
                                                                    shims.shim_dict['Z'], 
                                                                    shims.shim_dict['z2'], 
                                                                    homogeneity[i]))
            #If best shim is either the first or last in the current change set then do another iteration in the direction of maximum signal
            max_value_at = homogeneity.argmax()
            if max_value_at == len(homogeneity)-1: #Last trial was maximum so continue in current direction
                continue
            elif max_value_at == 0: #First trial was maximum so go in opposite direction
                delta_pattern  = delta_pattern * -1 
                shims.set_shim(shim,shim_start+0.001) #Need to add this to ensure shim changes to the start value
            else:
                shims.set_shim(shim,shim_values[homogeneity.argmax()])
                maximised_current = True
        
        progress = progress + 92/12.0
    #shim optimization-----------------------------------------------------------------------------

    #Finished... Leave shims with the values for best homogeneity
    comms.log("Shimming finished. Setting Best Shim Values")
    best_shim_index = np.argmax(shim_map[...,4])
    shims.set_shim('X', shim_map[best_shim_index,0])
    shims.set_shim('Y', shim_map[best_shim_index,1])
    shims.set_shim('Z', shim_map[best_shim_index,2])
    shims.set_shim('z2', shim_map[best_shim_index,3])
    
    scan_get_homogeneity(is_last_scan = True, message = 'Shimming complete', progress = 100)
    stop()


# -----------------------------------------------------------------------------
# Changes/Modifications (Initials - Date - Description):
 
                                                             
                                
 
                                                                               

# -----------------------------------------------------------------------------