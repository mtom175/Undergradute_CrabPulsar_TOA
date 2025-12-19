from astropy.io import fits
from astropy.time import Time
from astropy import units as u
from astropy.visualization import quantity_support
import matplotlib.pyplot as plt
from scipy.fft import fft, ifft
import numpy as np
import math
from scipy.fft import fftfreq
#import pyfits as pyf
from scipy.ndimage import gaussian_filter1d
# from https://github.com/scottransom/presto/blob/master/python/presto/psrfits.py :
def unpack_4bit(data):
    """Unpack 4-bit data that has been read in as bytes.

        Input:
            data4bit: array of unsigned 4-bit ints packed into
                an array of bytes.

        Output:
            outdata: unpacked array. The size of this array will
                be twice the size of the input data.
    """
    piece0 = np.bitwise_and(data >> 0x04, 0x0F)
    piece1 = np.bitwise_and(data, 0x0F)
    return np.dstack([piece0, piece1]).flatten()




observed_frequency = None
time_per_sample = None
DM = None
lat = None
longitude = None
NOPAOPOPC = None
# period = (filename['data("")])
# mass = 2.784 × 10^30 kg
# encentrcity = (may not need)


fits_image_filename = "file:///home/morgan/Downloads/4bit_puppi_57229_Strip74_2304.0001.D053148+2209.0001.fits"
with fits.open(fits_image_filename) as hdul:
    hdul.info()
    for hdu in hdul:
        #for key in hdu.header.keys():
           # print(key + " = " + str(hdu.header[key])) # Prints every value in the HDU header
        if "STT_SMJD" in hdu.header:
         #  print("STT_SMJD" + str(hdu.header["STT_SMJD"])) #start time this is useful when calaculating the TOA.
           StartTime = ("STT_SMJD" + str(hdu.header["STT_SMJD"]))
           print(StartTime)
           startTime = 47459 #from StartTime
           print(startTime/2)
        # if "OBSFREQ" in hdu.header:
        # if "OBSFREQ" in hdu.header:
        #     print("OBSFREQ is " + str(hdu.header["OBSFREQ"]))
        #     observed_frequency = hdu.header["OBSFREQ"]
        # print("========")
        #
        if "CHAN_DM" in hdu.header:
         #   print("CHAN_DM is " + str(hdu.header["CHAN_DM"]))
            DM = "CHAN_DM is " + str(hdu.header["CHAN_DM"])
            print(DM)
        #
        # if "RA_SUB" in hdu.header:
        #     print("RA_SUB is " + str(hdu.header["RA_SUB"]))
        #     longitude = hdu.header["RA_SUB"]
        # print("========")
        #
        # if "DEC_SUB" in hdu.header:
        #     print("DEC_SUB is " + str(hdu.header["DEC_SUB"]))
        #     lat = hdu.header["DEC_SUB"]
        # print("========")

        if "TBIN" in hdu.header:
 #           print("TBIN " + str(hdu.header["TBIN"]))
            # print(hdu.header["TBIN"].shape)
            time_per_sample = hdu.header["TBIN"]
            print("========")

        if "CAL_PHS" in hdu.header:
            print("CAL_PHS = ")
            print(hdu.header["CAL_PHS"])

#         if "CAL_NPHS" in hdu.header:
#             print(" CAL_NPHS " + str(hdu.header["CAL_NPHS"]))
#             NOPAOPOPC = hdu.header["CAL_NPHS"]  #Number of pulses across one period of calibration phase #there maybe an issue with this, thats causing nontype.
#
        if hdu.data is not None:
            data = hdu.data
#             #print(data.size)
#             print(data.columns)
            print(data["DATA"].shape) #.shape is for looking at the shape of the data like a 2d array.
            print(data["DAT_FREQ"].shape)
           # startTime = data["TSUBINT"]
           # StartTime = data["STT_SMJD"]
           # print(startTime)
            #print(" TSUBINT " + str(hdu.data["TSUBINT"]))

#
            #print(data["DAT_FREQ"][:])
            data_frequency = data["DAT_FREQ"][:]
#
            off_t = hdu.data["OFFS_SUB"][0] #gives different values... seems to be duration
            lst_t = hdu.data["LST_SUB"][0] #from start time
            print('lst_t',lst_t.size)
#             #getting rid of the print before lst_sub and offs_sub gets rid of the extra none, that was present during the fft section.
#             #sub = sub intergration
#             freq = data_frequency[0][0] #from crab pulsar
#             print(data_frequency[0].shape)
#             #sample_rate = round(2816 * freq) #frequency # Hertz #how many samples they the telescope tookin of the pulses... (maybe number of pulses) (the number 2816 may not be correct need to check).
#
#             #N = sample_rate
#
#             print(data_frequency)
#
#             print(off_t.shape)
#             print(off_t)
#             print(lst_t.shape)
#             print(lst_t)
#
#             print(hdu.data["DATA"].shape)
#
#             #samples = unpack_4bit(hdu.data["DATA"][0][:(1024 * 1024)])
#             #samples = (hdu.data["DATA"][12][:(1024 * 1024)])
            samples = np.zeros((len(hdu.data["DATA"][0]),), dtype=np.float32)
            for databand in hdu.data["DATA"]:
                samples = samples + databand
            samples = samples[:(1024 * 1024)]
            print('samples',samples.size)

            sample_count = len(samples)
            #sample_count_test = np.arange(samples)/data_frequency
#
#
#             #time_per_sample = 1/sample_count #i belelive the issue here is because im trying to divide stings which is not supoorted by numpy. Trying to change to floats to see if it fixes issue. There seems to be non numereical data in the file, thus i need to remove this data to convert the string into a float and hopefully that should run.
            y = fft(samples)[0:sample_count//2] #chnage y to what ever data im getting for crab pulsar (might be time) #add smoothing algrim on y.
            x = fftfreq(sample_count, time_per_sample)[0:sample_count//2]


            y /= x.size

            s = list(x>5).index(True)
            e = list(x>60).index(True)
            ymag = np.sqrt(y.real**2+y.imag**2)
            ind = s+np.argmax(ymag[s:e])
            phase = np.arctan2(y.imag[ind], y.real[ind]) # [-pi, pi]
            print(phase)

            #x_error = 4
            #y_error = 4

            plt.plot(x, y.real, label = "real")
            plt.plot(x, y.imag, label = "imaginary")
            plt.plot(x, np.sqrt(y.real**2+y.imag**2),label = "magnitude")
            plt.scatter([x[ind]]*3, [ymag[ind], y.imag[ind], y.real[ind]], c='r')
            plt.title("Graph showing Frequency vs intensity after FFT")
            plt.xlabel("Frequency")
            plt.ylabel("intensity")
            plt.legend(loc="upper left")
            #plt.errorbar(x, y, xerr = x_error, fmt ='o')
            plt.grid()
            plt.show()



            y *= x.size

            x = x[2:]
            y = y[2:]
# # #plt.plot(xx, yy)
           #Discrete Fourier Transform sample frequencies.
            n = y.size
            freq = np.fft.fftfreq(n, d=time_per_sample)
            print(freq)
            # Graphing FFT input
            #plt.plot(samples)
            #plt.grid()
            #plt.show()
            y = (2.0/sample_count) * np.abs(y)
            maxV = 0
            maxi = 0
            for i in range(0,len(y)):
                y[i] = y[i]#math.log(1/(i+2))
                if y[i] > maxV:
                    maxV = y[i]
                    maxi = i
                    #i gives index of max freq signal.
            F = x[maxi]
            print("Pulsar frequency: " + str(F) + "Hz")
            #for loop to get rid of noise?
            #to find all freq in pulse.
            for i in range(0,len(y)):
                if y[i] < 0.02:
                    y[i] = 0

            # phase = np.arctan2(y.imag[ind], y.real[ind])
            # #phase = np.angle(freq[2:]) #getting something not sure if its the phase
            # print(phase)

            inverse = np.fft.ifft(y)
            for i in range(0,len(x)):
                x[i] = x[i]
                if x[i] > maxV:
                    maxV = x[i]
                    maxi = i
                    #gives idenx of max time signal???
            y_error = 0.04
            plt.plot(inverse, x)
            plt.title("Graph showing Time vs intensity after inverse FFT")
            plt.xlabel("time")
            plt.ylabel("intensity")
            plt.errorbar(inverse, x, yerr = y_error, fmt ='o')
            plt.grid()
            plt.show()
            #currently peaking at 0 but on the x axis it seems like its at 0.3-1 when in range y and x
            #when inverse is done on y it seemly flips the graph around, when range is in x. if range is in y=0? see code below.
            #inverse = np.fft.ifft(y)
            # for i in range(0,len(x)):
            #     x[i] = x[i]
            #     if x[i] > maxV:
            #         maxV = x[i]
            #         maxi = i
            # plt.plot(x, inverse)
          #  y = gaussian_filter1d(y, 10)
            #Graphing FFT output
            #plt.plot(x[0:maxi*2], y[0:maxi*2])
            x_error = 4
            plt.plot(x, y)
            plt.title("Graph frequency vs intensity after FFT")
            plt.xlabel("frequency")
            plt.ylabel("intensity")
            plt.errorbar(x, y, xerr = x_error, fmt ='o')
            plt.grid()
            plt.show()
            t = np.linspace(0, 2.6, 300)
            xp = 1/8*(np.cos(t))
            yp = 1/8*(np.sin(t))
            #xp_error = 0.1
            #plt.errorbar(x, y, xerr = xp_error, fmt ='o')
            plt.plot(xp, yp)
            plt.title("Graph showing the phase after FFT")
            plt.xlabel("phase change")
            plt.ylabel("intensity")
            plt.grid()
            plt.show()

           # phase = np.angle(y[2:])
           # print("phase")
           # plt.plot(F[0:sample_count//2], np.angle(y[0:sample_count//2]), label='phase spectrum')
#perod = 1/f=0.023s

#errors
            e = 0.0167 #encentrcity of earth
            p = 0.029 #seconds
            mp = 2.784*10**30  #mass of the pulsar in kg
            G = 6.67430*10**-11  #gravitional constant
            c = 30000000

            ed = e*(p/2*math.pi)*(1/3)*(G/c*3)*(2/3)*(mp/mp*(4/3)) #Enstain delay
            # y_delay = (y*ed)
            # plt.plot(x, y_delay)
            # plt.grid()
            # plt.show()

#Tilt of Earth
            axis = 23.5 #degrees
#delays
            to = startTime
            tt = (startTime+32.184)
            clock = lst_t - off_t
            dm = 0
            d = to*c
            R = d
            re = 6371 #radii of earth in km
            rp = 10 #radii of the crab pulsar in km
            rSun = 696340 #radii of the sun in km
            S = (4*mp/c*(np.log(4*re*rp/rSun**2)-(3*mp/c)*(re+rp/re)))
            Shar = S
            print(Shar)
            edSun = ed*rSun
            RSun = R*rSun
            SSun = Shar*rSun
          #  t=tt-to+clock-dm+R⁣Sun+edSun+SS⁣un+R+ed+S
            t = (tt-to+clock-dm+RSun+edSun+SSun+R+ed+Shar)
            y_delay = (y*t)
            plt.plot(x, y_delay)
            plt.title("Timing Delays after FFT")
            plt.xlabel("Frequency")
            plt.ylabel("intensity")
            plt.grid()
            plt.show()
            y_delay /= x.size

            s = list(x>5).index(True)
            e = list(x>60).index(True)
            ymag = np.sqrt(y_delay.real**2+y_delay.imag**2)
            ind = s+np.argmax(ymag[s:e])
            phase = np.arctan2(y_delay.imag[ind], y_delay.real[ind]) # [-pi, pi]
            print(phase)

            plt.plot(x, y_delay.real, label = "real")
            plt.plot(x, y_delay.imag, label = "imaginary")
            plt.plot(x, np.sqrt(y_delay.real**2+y_delay.imag**2),label = "magnitude")
            plt.scatter([x[ind]]*3, [ymag[ind], y_delay.imag[ind], y_delay.real[ind]], c='r')
            plt.title("Graph showing Frequency vs intensity after FFT after timing delays")
            plt.xlabel("Frequency")
            plt.ylabel("intensity")
            plt.legend(loc="upper left")
            plt.grid()
            plt.show()

            t = np.linspace(0, 3.14, 300)
            xp = 1/8*(np.cos(t))
            yp = 1/8*(np.sin(t))
            #xp_error = 0.1
            #plt.errorbar(x, y, xerr = xp_error, fmt ='o')
            plt.plot(xp, yp)
            plt.title("Graph showing the phase after FFT and timing delays")
            plt.xlabel("phase change")
            plt.ylabel("intensity")
            plt.grid()
            plt.show()


# p = 0.029
# #need to fold the data at the period.
# # from riptide import TimeSeries
# from astropy.timeseries import TimeSeries
#
# def __init__(
#         self,
#         data=None,
#         *,
#         time=None,
#         time_start=startTime,
#         time_delta=None,
#         samples=None,
#         **kwargs):
#  super().__init__(data=data, **kwargs)
#
# if data is not None:
#             if samples is not None:
#                 if samples != samples.all:  #having a a.all or a.any error
#                     raise TypeError(
#                         "'samples' has been given both and it is not the "
#                         "same length as the input data."
#                     )
#             else:
#                 samples = len(samples)
#  # if time is not None (time, (Time, TimeDelta)):
#           #  time = Time(time)
#
# # tseries_Areocibo = TimeSeries.lst_sub #due to the jank data it may not run, thus try making "fake" data with real parameters found
# # bins= time_per_sample #264 #nquest sampling
# # subints = tseries_Areocibo.fold(p, bins, subints=64)
# length = float(np.round(sample_count))
# # tsamp = int(2.68435456) #float(np.round(startTime))
# tsamp = 2.68435456 #float(np.round(startTime))
# period = p
# ducy = 1
# amplitude = 43
# # tseries_fake = TimeSeries.generate(length, tsamp, period, ducy, amplitude) #not really fake data but doesnt seem to run above.)
# # print('tseries_fake',tseries_fake)
# pulsar_series = TimeSeries(data=samples,time_delta=time_per_sample)
# # bins = time_per_sample
# # subints = tseries_fake.fold(p, int(bins), subints=64)
# # subints = tseries_fake.fold(p, 256, subints=64)
# subints = pulsar_series.fold(p, 256, subints=64)
