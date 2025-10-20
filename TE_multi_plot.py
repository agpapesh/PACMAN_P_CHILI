import numpy as np
import pylab
from all_classes_NPM import *
import pylab as plt
import matplotlib.pyplot as pplt
import plot_function
import os
import shutil
import sys
import csv
#from Melt_volatile_partitoning_EXP_v4 import Iron_speciation_smooth2_Sossi, Iron_speciation_smooth_Sossi

#plot_function.find_hab_data(24,599)

#plot_function.find_data(24,612)

l = [2964, 2973, 3020, 3041, 3046, 3115, 3141, 3190, 3260, 3261, 3332, 3368, 3620, 3634, 3658, 3674, 3847, 3934, 3979, 4067]
# 34 habitable: [3064, 3205, 3209, 3269, 3291, 3329, 3387, 3422, 3453, 3456, 3560, 3679, 3720, 3737, 3767, 3988, 4185]
# 35 habitable: [2964, 2973, 3020, 3041, 3046, 3115, 3141, 3190, 3260, 3261, 3332, 3368, 3620, 3634, 3658, 3674, 3847, 3934, 3979, 4067]
# 36 habitable: [2743, 2887, 2980, 3065, 3177, 3209, 3237, 3260, 3264, 3333, 3362, 3401, 3488, 3581, 3651, 3716, 3740, 3776, 3939, 4167]
# 37 habitable: [3043, 3083, 3157, 3164, 3217, 3244, 3264, 3314, 3339, 3360, 3381, 3437, 3464, 3471, 3484, 3516, 3524, 3546, 3552, 3642, 3714, 3740, 3777, 3846]
'''
for i in range(0,len(l)):
    g = l[i]
    plot_function.find_data(37,g)'''

#plot_function.Compare_Redox_TE([34,35,36,37])

#plot_function.Compare_Redox_TE([39,41,43])

#plot_function.find_CHILI_protocol_data(63,0)
plot_function.find_CHILI_protocol_data(73,0)

#plot_function.find_data(60,0)

#plot_function.Compare_Redox_TE([53,55])

#plot_function.Compare_Atmos_TE([55])

#plot_function.find_final_data([34,35,36,37,38,44])

def check(fO2,P,T):
    [A,B,C] = [27215 ,6.57 ,0.0552]
    fO2_IW= 10**(-A/T + B + C*(P/1e5-1)/T)
    delta_IW = np.log10(fO2) - np.log10(fO2_IW)
    XFe_O1pt5_over_XFeO = ((0.252*(delta_IW)-1.53))
    XFe2O3_over_XFeO_log = ((0.252*(delta_IW)-1.53))-np.log(2)
    XFe2O3_over_XFeO_log10 = ((0.252*(delta_IW)-1.53))-np.log10(2)
    #XFe2O3_over_XFeO_log = ((0.252*(np.log10(fO2)-np.log10(fO2_IW))-1.53))-np.log(2)
    #XFe2O3_over_XFeO_log10 = ((0.252*(np.log10(fO2)-np.log10(fO2_IW))-1.53))-np.log10(2)
    return delta_IW,XFe_O1pt5_over_XFeO , XFe2O3_over_XFeO_log, XFe2O3_over_XFeO_log10

#print(check(0.01,1,2173))

#print(Iron_speciation_smooth_Sossi(0.01,1,2173,0.06)[0])

