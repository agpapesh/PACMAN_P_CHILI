import numpy as np
import pylab
from all_classes_NPM import *
import matplotlib
matplotlib.use("TkAgg")
import pylab as plt
import os
import shutil
import glob
import re

### Load Monte Carlo outputs
### USE THIS METHOD FOR ONE FILE
'''
run_num = 39

ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)

'''
### Or collect data from multiple Monte Carlo outputs

# === Specific run IDs to include ===
run_numbers = [53,55]
# === Helper function to extract run number from filename ===
def get_run_number(filename):
    match = re.search(r"run(\d+)", filename)
    return int(match.group(1)) if match else -1

# === Get all files and filter by run number ===
output_files_all = sorted(glob.glob("simulation_results/Model_outputs_run*.npy"))
input_files_all  = sorted(glob.glob("simulation_results/Model_inputs_run*.npy"))

# === Filter based on specific run numbers ===
filtered_outputs = [f for f in output_files_all if get_run_number(f) in run_numbers]
filtered_inputs  = [f for f in input_files_all if get_run_number(f) in run_numbers]

# === Initialize and load data ===
ET_outputs = []
ET_inputs = []
for out_file, in_file in zip(filtered_outputs, filtered_inputs):
    ET_outputs.extend(np.load(out_file, allow_pickle=True))
    ET_inputs.extend(np.load(in_file, allow_pickle=True))

ET_outputs = np.array(ET_outputs, dtype=object)
ET_inputs = np.array(ET_inputs, dtype=object)
#'''

EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen
rv = 6.051*10**6 #m radius of venus
mv = 4.867*10**24 #kg mass of venus
G = 6.674*10**-11

### Check original number of runs
print("number of runs in ET_outputs: ", np.shape(ET_outputs)[0])

converged_indices = []
converged_inputs = []
converged_outputs = []
failed_indices = []
failed_inputs = []

for i in range(0, np.shape(ET_outputs)[0]):
    try:
        y_out = ET_outputs[i].total_y

        converged_indices.append(i)
        converged_inputs.append(ET_inputs[i])
        converged_outputs.append(ET_outputs[i])
    except:
        failed_indices.append(i)
        failed_inputs.append(ET_inputs[i])

print("number of converged runs new way = ", len(converged_indices))
print("number of failed runs = ", len(failed_indices))

### Print number of runs that converged 
conv = []
for i in range(0,np.shape(ET_outputs)[0]):
    try:
        run = ET_outputs[i]

        if (
            run.total_y[27, -1] > 0
        ):
            conv.append(i)
    except Exception as e:
        pass  # skip runs that failed or have malformed output
print("number of converged runs = ", len(conv))

###################################################################
# Analyze MC run and downselect for modern Venus final conditions #
###################################################################

### Calculate the number of runs which condense liquid water
oceans = []
for i in range(0,np.shape(ET_outputs)[0]):
    try: 
        y_out = ET_outputs[i].total_y
        water = y_out[25,:]-y_out[24,:]/1e5
        if(
            max(water) > 0.1
        ):
            oceans.append(i)
    except:
        pass
print('number of runs that condense water = ', len(oceans))

### Down-select for modern Venus values
### IF YOU CHANGE THIS HERE, ALSO CHANGE WITH IN "COMPARE_xxx_TE()"
selected_indices = []
selected_inputs = []
selected_outputs = []
for i in range(0,np.shape(ET_outputs)[0]):
    try:
        CO2 = ET_outputs[i].total_y[27, -1]               # CO2
        CO =  ET_outputs[i].total_y[28, -1]               # CO
        H2 = ET_outputs[i].total_y[26,-1]                 # H2
        CH4 = ET_outputs[i].total_y[29, -1]               # CH4
        H2O = ET_outputs[i].total_y[24, -1]/1e5           # H2O atmos
        O2 = ET_outputs[i].total_y[22, -1]/1e5            # O2
        initO2 = ET_inputs[i][2].Init_fluid_O             # O2 initial
        initH = ET_inputs[i][2].Init_fluid_H2O            # H initial
        Surf_T = ET_outputs[i].total_y[8, -1]             #final surface temp
        total_H2O = ET_outputs[i].total_y[25, -1]  
        fmredox = ET_outputs[i].redox_state_solid[-1]
        water = ET_outputs[i].total_y[25,:]- ET_outputs[i].total_y[24,:]/1e5 #bar
        final_total_H2O = ET_outputs[i].total_y[25,-1] #bar
        final_liquid_water = ET_outputs[i].total_y[25,-1]- ET_outputs[i].total_y[24,-1]/1e5 #bar
        final_solid_H = ET_outputs[i].total_y[0,-1] #kg
        albedo = ET_inputs[i][1].albedoH
        mol_C_total = ET_outputs[i].total_y[18,-1]+ET_outputs[i].total_y[19,-1]+ET_outputs[i].total_y[20,-1]+ET_outputs[i].total_y[13,-1]/0.012
        final_tot_C = ET_outputs[i].total_y[13,-1]/0.012 + ET_outputs[i].total_y[12,-1]/0.012
        mass_C_total = mol_C_total*0.044 #kg based on CO2
        pres_C_total = (8.87*mass_C_total/(4*3.1415*rv**2))/(1e5)
        finC = (ET_outputs[i].total_y[18,-1]+ET_outputs[i].total_y[19,-1]+ET_outputs[i].total_y[20,-1]+ET_outputs[i].total_y[13,-1]/0.012) *0.012
        initC = ET_inputs[i][2].Init_fluid_CO2 + ET_inputs[i][2].Init_solid_CO2

        if (
            H2 < 1e-5 and
            CH4 < 1e-5 and
            CO < 10 and
            CO2 < 300 and
            O2 < 30 and
            H2O < 0.01 and
            #initC < 5e19 and
            pres_C_total > 40 #and

            #albedo > 0.2
            #max(water) < 1e-10 and
            #final_liquid_water < 0.001 and
            #final_solid_H > 1.57e19 #and
            #initH < 2e20
            #max(water) < 5
            #initO2 > 4.2e21 
            #fmredox < -2.5
            #Surf_T < 500
            #H2 > 0
            #finC - initC > 1
            ):
                selected_indices.append(i)
                selected_inputs.append(ET_inputs[i])
                selected_outputs.append(ET_outputs[i])


    except Exception as e:
        #print(f"Skipping run {i} due to error: {e}")
        pass  # skip runs that failed or have malformed output

print("number of downselected runs new way = ", len(selected_outputs))
print("selected inidices: ", selected_indices)

### Calculate the number of runs which condense liquid water
dsoceans = []
dsoceans_inputs = []
dsoceans_outputs = []
for i in range(0,len(selected_indices)):
    k = selected_indices[i]
    try: 
        y_out = selected_outputs[i].total_y
        water = y_out[25,:] - y_out[24,:]/1e5
        #water = y_out[25,:]-y_out[24,:]/1e5
        if(
            max(water) > 0.1
        ):
            dsoceans.append(selected_indices[i])
            dsoceans_inputs.append(ET_inputs[k])
            dsoceans_outputs.append(ET_outputs[k])
    except:
        pass

print('number of downselected runs that condense water = ', len(dsoceans))

print("habitable inidices: ", dsoceans)

for i in range(0,len(dsoceans)):
    print("albedo for run", dsoceans[i], dsoceans_inputs[i][1].albedoH)

### Check that the number of downselected runs = selected inputs and outputs
#print("# downselected runs = # selected inputs = # selected outputs: ", 
#      len(selected_indices), np.shape(selected_inputs)[0],np.shape(selected_outputs)[0])

### 
# Check low albedo habitable cases time evolution by downselecting 
# for modern Venus criteria, water condensation, and inital albedo 
# less than 0.2 

low_a_hab = []
low_a_hab_inputs = []
low_a_hab_outputs = []

for i in range(0,len(selected_indices)):
    k = selected_indices[i]
    try: 
        y_out = selected_outputs[i].total_y
        water = y_out[25,:]-y_out[24,:]/1e5
        if(
            max(water) > 0.1 and
            selected_inputs[i][1].albedoH < 0.2
        ):
            low_a_hab.append(selected_indices[i])
            low_a_hab_inputs.append(ET_inputs[k])
            low_a_hab_outputs.append(ET_outputs[k])
    except:
        pass


#########################################################################
# Collect initial conditions for full and downselected Monte Carlo data #
#########################################################################

init_H_plot_full = [] #includes failed runs
init_H_plot_conv = [] #converged range
init_H_plot_fail = [] #failed initial values
init_C_plot_full = [] 
init_C_plot_conv = [] 
init_C_plot_fail = [] 
init_O_plot_full = [] 
init_O_plot_conv = [] 
init_O_plot_fail = [] 
albedoH_full = []
albedoH_conv = []
albedoH_fail = []
albedoC_full = []
albedoC_conv = []
albedoC_fail = []
beta0_full = []
epsilon_full = []
fsat_full = []
tsat_full = []
ThermoTemp_full = []
Tstrat_full = []
esc_a_full = []
esc_b_full = []
esc_c_full = []
esc_d_full = []
esc_e_full = []
esc_f_full = []
interiora_full = []
interiore_full = []
Tsurf_min_full=[]

init_H_plot_ds = []
init_C_plot_ds =[]
init_O_plot_ds = []
albedoH_ds = []
albedoC_ds = []
beta0_ds = []
epsilon_ds = []
fsat_ds = []
tsat_ds = []
ThermoTemp_ds = []
Tstrat_ds = []
esc_a_ds = []
esc_b_ds = []
esc_c_ds = []
esc_d_ds = []
esc_e_ds = []
esc_f_ds = []
interiora_ds = []
interiore_ds = []
Tsurf_min_ds = []

init_H_plot_dso = []
init_C_plot_dso =[]
init_O_plot_dso = []
albedoH_dso = []
albedoC_dso = []
beta0_dso = []
epsilon_dso = []
fsat_dso = []
tsat_dso = []
ThermoTemp_dso = []
Tstrat_dso = []
esc_a_dso = []
esc_b_dso = []
esc_c_dso = []
esc_d_dso = []
esc_e_dso = []
esc_f_dso = []
interiora_dso = []
interiore_dso = []
Tsurf_min_dso = []

final_H_plot_full = []
final_C_plot_full =[]
final_O_plot_full = []
final_CO2_atmos_full = []
final_H2O_atmos_full = []
final_mant_H_full = []

final_H_plot_conv = []
final_C_plot_conv = []
final_O_plot_conv = []
final_CO2_atmos_conv = []
final_H2O_atmos_conv = []
final_mant_H_conv = []

final_H_plot_ds = []
final_C_plot_ds =[]
final_O_plot_ds = []
final_CO2_atmos_ds = []
final_H2O_atmos_ds = []
final_mant_H_ds = []

final_H_plot_dso = []
final_C_plot_dso =[]
final_O_plot_dso = []
final_CO2_atmos_dso = []
final_H2O_atmos_dso = []
final_mant_H_dso = []
Magma_solid_time_dso = []

"""    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        total_H = y_out[21,:]+y_out[23,:] + y_out[0,:]/0.001
        H_solid = np.array((y_out[0,:]/0.001))
        Mantle_hydrogen = solid_y[23,:] + solid_y[0,:]/0.001"""

for i in range(0,np.shape(ET_outputs)[0]):
    
    try:
        total_y = ET_outputs[i].total_y
        fmt = ET_outputs[i].fmt
        solid_y = total_y[:,fmt:]
        
        total_H = ET_outputs[i].total_y[21,-1]*0.001 + ET_outputs[i].total_y[23,-1]*0.001 + ET_outputs[i].total_y[0,-1]
        total_C = ET_outputs[i].total_y[18,-1]*0.012 + ET_outputs[i].total_y[19,-1]*0.012 + ET_outputs[i].total_y[20,-1]*0.012+ ET_outputs[i].total_y[13,-1]
        total_O = ET_outputs[i].total_y[3,-1] + ET_outputs[i].total_y[4,-1] 
        final_H2O_atmos = ET_outputs[i].total_y[24,-1]/1e5
        final_CO2_atmos = ET_outputs[i].total_y[27,-1]
        final_mant_H = solid_y[23,-1] + solid_y[0,-1]/0.001
        Tsurf_min = min(ET_outputs[i].total_y[8])
    except:
        total_H = np.nan
        total_C = np.nan
        total_O = np.nan
        final_H2O_atmos = np.nan
        final_CO2_atmos = np.nan
        final_mant_H = np.nan
        Tsurf_min = np.nan

    init_H_plot_full.append(ET_inputs[i][2].Init_fluid_H2O)
    init_C_plot_full.append(ET_inputs[i][2].Init_fluid_CO2)
    init_O_plot_full.append(ET_inputs[i][2].Init_fluid_O)
    albedoH_full.append(ET_inputs[i][1].albedoH)
    albedoC_full.append(ET_inputs[i][1].albedoC)
    beta0_full.append(ET_inputs[i][4].beta0)
    epsilon_full.append(ET_inputs[i][4].epsilon)
    fsat_full.append(ET_inputs[i][4].fsat)
    tsat_full.append(ET_inputs[i][4].tsat_XUV)
    ThermoTemp_full.append(ET_inputs[i][5].ThermoTemp)
    Tstrat_full.append(ET_inputs[i][5].Tstrat)
    esc_a_full.append(ET_inputs[i][5].esc_a)
    esc_b_full.append(ET_inputs[i][5].esc_b)
    esc_c_full.append(ET_inputs[i][5].esc_c)
    esc_d_full.append(ET_inputs[i][5].esc_d)
    esc_e_full.append(ET_inputs[i][5].esc_e)
    esc_f_full.append(ET_inputs[i][5].esc_f)
    interiora_full.append(ET_inputs[i][5].interiora)
    interiore_full.append(ET_inputs[i][5].interiore)
    final_H2O_atmos_full.append(final_H2O_atmos)
    final_CO2_atmos_full.append(final_CO2_atmos)
    final_mant_H_full.append(final_mant_H)
    final_H_plot_full.append(total_H)
    final_C_plot_full.append(total_C)
    final_O_plot_full.append(total_O)
    Tsurf_min_full.append(Tsurf_min)

for i in range(0,len(converged_indices)):
    
    try:
        total_y = converged_outputs[i].total_y
        fmt = converged_outputs[i].fmt
        solid_y = total_y[:,fmt:]

        total_H = converged_outputs[i].total_y[21,-1]*0.001 + converged_outputs[i].total_y[23,-1]*0.001 + converged_outputs[i].total_y[0,-1]
        total_C = converged_outputs[i].total_y[18,-1]*0.012 + converged_outputs[i].total_y[19,-1]*0.012 + converged_outputs[i].total_y[20,-1]*0.012+ converged_outputs[i].total_y[13,-1]
        total_O = converged_outputs[i].total_y[3,-1] + converged_outputs[i].total_y[4,-1] 
        final_H2O_atmos = converged_outputs[i].total_y[24,-1]/1e5
        final_CO2_atmos = converged_outputs[i].total_y[27,-1]
        final_mant_H = solid_y[23,-1] + solid_y[0,-1]/0.001
    except:
        total_H = np.nan
        total_C = np.nan
        total_O = np.nan
        final_H2O_atmos = np.nan
        final_CO2_atmos = np.nan   
        final_mant_H = np.nan

    init_H_plot_conv.append(converged_inputs[i][2].Init_fluid_H2O)
    init_C_plot_conv.append(converged_inputs[i][2].Init_fluid_CO2)
    init_O_plot_conv.append(converged_inputs[i][2].Init_fluid_O)
    albedoH_conv.append(converged_inputs[i][1].albedoH)
    albedoC_conv.append(converged_inputs[i][1].albedoC)
    final_H_plot_conv.append(total_H)
    final_C_plot_conv.append(total_C)
    final_O_plot_conv.append(total_O)
    final_H2O_atmos_conv.append(final_H2O_atmos)
    final_CO2_atmos_conv.append(final_CO2_atmos)
    final_mant_H_conv.append(final_mant_H)

for i in range(0,len(failed_indices)):
    init_H_plot_fail.append(failed_inputs[i][2].Init_fluid_H2O)
    init_C_plot_fail.append(failed_inputs[i][2].Init_fluid_CO2)
    init_O_plot_fail.append(failed_inputs[i][2].Init_fluid_O)
    albedoH_fail.append(failed_inputs[i][1].albedoH)
    albedoC_fail.append(failed_inputs[i][1].albedoC)

for i in range(0,len(selected_indices)):
    
    try:
        total_y = selected_outputs[i].total_y
        fmt = selected_outputs[i].fmt
        solid_y = total_y[:,fmt:]

        total_H = selected_outputs[i].total_y[21,-1]*0.001 + selected_outputs[i].total_y[23,-1]*0.001 + selected_outputs[i].total_y[0,-1]
        total_C = selected_outputs[i].total_y[18,-1]*0.012 + selected_outputs[i].total_y[19,-1]*0.012 + selected_outputs[i].total_y[20,-1]*0.012+ selected_outputs[i].total_y[13,-1]
        total_O = selected_outputs[i].total_y[3,-1] + selected_outputs[i].total_y[4,-1] 
        final_H2O_atmos = selected_outputs[i].total_y[24,-1]/1e5
        final_CO2_atmos = selected_outputs[i].total_y[27,-1]
        final_mant_H = solid_y[23,-1] + solid_y[0,-1]/0.001
        Tsurf_min = min(selected_outputs[i].total_y[8])
    except:
        total_H = np.nan
        total_C = np.nan
        total_O = np.nan
        final_H2O_atmos = np.nan
        final_CO2_atmos = np.nan
        final_mant_H = np.nan
        Tsurf_min = np.nan

    init_H_plot_ds.append(selected_inputs[i][2].Init_fluid_H2O)
    init_C_plot_ds.append(selected_inputs[i][2].Init_fluid_CO2)
    init_O_plot_ds.append(selected_inputs[i][2].Init_fluid_O)
    albedoH_ds.append(selected_inputs[i][1].albedoH)
    albedoC_ds.append(selected_inputs[i][1].albedoC)
    beta0_ds.append(selected_inputs[i][4].beta0)
    epsilon_ds.append(selected_inputs[i][4].epsilon)
    fsat_ds.append(selected_inputs[i][4].fsat)
    tsat_ds.append(selected_inputs[i][4].tsat_XUV)
    ThermoTemp_ds.append(selected_inputs[i][5].ThermoTemp)
    Tstrat_ds.append(selected_inputs[i][5].Tstrat)
    esc_a_ds.append(selected_inputs[i][5].esc_a)
    esc_b_ds.append(selected_inputs[i][5].esc_b)
    esc_c_ds.append(selected_inputs[i][5].esc_c)
    esc_d_ds.append(selected_inputs[i][5].esc_d)
    esc_e_ds.append(selected_inputs[i][5].esc_e)
    esc_f_ds.append(selected_inputs[i][5].esc_f)
    interiora_ds.append(selected_inputs[i][5].interiora)
    interiore_ds.append(selected_inputs[i][5].interiore)
    final_H2O_atmos_ds.append(final_H2O_atmos)
    final_CO2_atmos_ds.append(final_CO2_atmos)
    final_H_plot_ds.append(total_H)
    final_C_plot_ds.append(total_C)
    final_O_plot_ds.append(total_O)
    final_mant_H_ds.append(final_mant_H)
    Tsurf_min_ds.append(Tsurf_min)

for i in range(0,len(dsoceans)):
    
    try:
        total_y = dsoceans_outputs[i].total_y
        fmt = dsoceans_outputs[i].fmt
        solid_y = total_y[:,fmt:]

        total_H = dsoceans_outputs[i].total_y[21,-1]*0.001 + dsoceans_outputs[i].total_y[23,-1]*0.001 + dsoceans_outputs[i].total_y[0,-1]
        total_C = dsoceans_outputs[i].total_y[18,-1]*0.012 + dsoceans_outputs[i].total_y[19,-1]*0.012 + dsoceans_outputs[i].total_y[20,-1]*0.012+ dsoceans_outputs[i].total_y[13,-1]
        total_O = dsoceans_outputs[i].total_y[3,-1] + dsoceans_outputs[i].total_y[4,-1] 
        final_H2O_atmos = dsoceans_outputs[i].total_y[24,-1]/1e5
        final_CO2_atmos = dsoceans_outputs[i].total_y[27,-1]
        final_mant_H = solid_y[23,-1] + solid_y[0,-1]/0.001
        Tsurf_min = min(dsoceans_outputs[i].total_y[8])
        MO_solid = ((dsoceans_outputs[i].total_time[dsoceans_outputs[i].fmt])/(365*24*60*60))-3e7

    except:
        total_H = np.nan
        total_C = np.nan
        total_O = np.nan
        final_H2O_atmos = np.nan
        final_CO2_atmos = np.nan
        final_mant_H = np.nan
        Tsurf_min = np.nan
        MO_solid = np.nan

    init_H_plot_dso.append(dsoceans_inputs[i][2].Init_fluid_H2O)
    init_C_plot_dso.append(dsoceans_inputs[i][2].Init_fluid_CO2)
    init_O_plot_dso.append(dsoceans_inputs[i][2].Init_fluid_O)
    albedoH_dso.append(dsoceans_inputs[i][1].albedoH)
    albedoC_dso.append(dsoceans_inputs[i][1].albedoC)
    beta0_dso.append(dsoceans_inputs[i][4].beta0)
    epsilon_dso.append(dsoceans_inputs[i][4].epsilon)
    fsat_dso.append(dsoceans_inputs[i][4].fsat)
    tsat_dso.append(dsoceans_inputs[i][4].tsat_XUV)
    ThermoTemp_dso.append(dsoceans_inputs[i][5].ThermoTemp)
    Tstrat_dso.append(dsoceans_inputs[i][5].Tstrat)
    esc_a_dso.append(dsoceans_inputs[i][5].esc_a)
    esc_b_dso.append(dsoceans_inputs[i][5].esc_b)
    esc_c_dso.append(dsoceans_inputs[i][5].esc_c)
    esc_d_dso.append(dsoceans_inputs[i][5].esc_d)
    esc_e_dso.append(dsoceans_inputs[i][5].esc_e)
    esc_f_dso.append(dsoceans_inputs[i][5].esc_f)
    interiora_dso.append(dsoceans_inputs[i][5].interiora)
    interiore_dso.append(dsoceans_inputs[i][5].interiore)
    final_H2O_atmos_dso.append(final_H2O_atmos)
    final_CO2_atmos_dso.append(final_CO2_atmos)
    final_H_plot_dso.append(total_H)
    final_C_plot_dso.append(total_C)
    final_O_plot_dso.append(total_O)
    final_mant_H_dso.append(final_mant_H)
    Tsurf_min_dso.append(Tsurf_min)
    Magma_solid_time_dso.append(MO_solid)


init_H_plot_full = np.array(init_H_plot_full)
init_H_plot_conv = np.array(init_H_plot_conv)
init_H_plot_fail = np.array(init_H_plot_fail)
init_C_plot_full = np.array(init_C_plot_full)
init_C_plot_conv = np.array(init_C_plot_conv)
init_C_plot_fail = np.array(init_C_plot_fail)
init_O_plot_full = np.array(init_O_plot_full)
init_O_plot_conv = np.array(init_O_plot_conv)
init_O_plot_fail = np.array(init_O_plot_fail)
albedoH_full = np.array(albedoH_full)
albedoH_conv = np.array(albedoH_conv)
albedoH_fail = np.array(albedoH_fail)
albedoC_full = np.array(albedoC_full)
albedoC_conv = np.array(albedoC_conv)
albedoC_fail = np.array(albedoC_fail)
beta0_full = np.array(beta0_full)
epsilon_full = np.array(epsilon_full)
fsat_full = np.array(fsat_full)
tsat_full = np.array(tsat_full)
ThermoTemp_full = np.array(ThermoTemp_full)
Tstrat_full = np.array(Tstrat_full)
esc_a_full = np.array(esc_a_full)
esc_b_full = np.array(esc_b_full)
esc_c_full = np.array(esc_c_full)
esc_d_full = np.array(esc_d_full)
esc_e_full = np.array(esc_e_full)
esc_f_full = np.array(esc_f_full)
interiora_full = np.array(interiora_full)
interiore_full = np.array(interiore_full)
final_H_plot_full = np.array(final_H_plot_full)
final_C_plot_full =np.array(final_C_plot_full)
final_O_plot_full = np.array(final_O_plot_full)
final_H2O_atmos_full = np.array(final_H2O_atmos_full)
final_CO2_atmos_full = np.array(final_CO2_atmos_full)
final_mant_H_full = np.array(final_mant_H_full)
Tsurf_min_full = np.array(Tsurf_min_full)

init_H_plot_ds = np.array(init_H_plot_ds)
init_C_plot_ds = np.array(init_C_plot_ds)
init_O_plot_ds = np.array(init_O_plot_ds)
albedoH_ds = np.array(albedoH_ds)
albedoC_ds = np.array(albedoC_ds)
beta0_ds = np.array(beta0_ds)
epsilon_ds = np.array(epsilon_ds)
fsat_ds = np.array(fsat_ds)
tsat_ds = np.array(tsat_ds)
ThermoTemp_ds = np.array(ThermoTemp_ds)
Tstrat_ds = np.array(Tstrat_ds)
esc_a_ds = np.array(esc_a_ds)
esc_b_ds = np.array(esc_b_ds)
esc_c_ds = np.array(esc_c_ds)
esc_d_ds = np.array(esc_d_ds)
esc_e_ds = np.array(esc_e_ds)
esc_f_ds = np.array(esc_f_ds)
interiora_ds = np.array(interiora_ds)
interiore_ds = np.array(interiore_ds)
final_H_plot_ds = np.array(final_H_plot_ds)
final_C_plot_ds = np.array(final_C_plot_ds)
final_O_plot_ds = np.array(final_O_plot_ds)
final_H2O_atmos_ds = np.array(final_H2O_atmos_ds)
final_CO2_atmos_ds = np.array(final_CO2_atmos_ds)
final_mant_H_ds = np.array(final_mant_H_ds)
Tsurf_min_ds = np.array(Tsurf_min_ds)

init_H_plot_dso = np.array(init_H_plot_dso)
init_C_plot_dso = np.array(init_C_plot_dso)
init_O_plot_dso = np.array(init_O_plot_dso)
albedoH_dso = np.array(albedoH_dso)
albedoC_dso = np.array(albedoC_dso)
beta0_dso = np.array(beta0_dso)
epsilon_dso = np.array(epsilon_dso)
fsat_dso = np.array(fsat_dso)
tsat_dso = np.array(tsat_dso)
ThermoTemp_dso = np.array(ThermoTemp_dso)
Tstrat_dso = np.array(Tstrat_dso)
esc_a_dso = np.array(esc_a_dso)
esc_b_dso = np.array(esc_b_dso)
esc_c_dso = np.array(esc_c_dso)
esc_d_dso = np.array(esc_d_dso)
esc_e_dso = np.array(esc_e_dso)
esc_f_dso = np.array(esc_f_dso)
interiora_dso = np.array(interiora_dso)
interiore_dso = np.array(interiore_dso)
final_H_plot_dso = np.array(final_H_plot_dso)
final_C_plot_dso = np.array(final_C_plot_dso)
final_O_plot_dso = np.array(final_O_plot_dso)
final_H2O_atmos_dso = np.array(final_H2O_atmos_dso)
final_CO2_atmos_dso = np.array(final_CO2_atmos_dso)
final_mant_H_dso = np.array(final_mant_H_dso)
Tsurf_min_dso = np.array(Tsurf_min_dso)
Magma_solid_time_dso = np.array(Magma_solid_time_dso)

print('MO solid time: ', Magma_solid_time_dso)

print ("are init_c_conv and init_h_conv the same length:", len(init_C_plot_conv), "?=?", len(init_H_plot_conv))
### Compare inital volatile compositions that produce modern Venus
def init_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.loglog((init_C_plot_conv/init_H_plot_conv), (init_H_plot_conv),'yx',alpha=0.2)
    plt.loglog((init_C_plot_ds/init_H_plot_ds), (init_H_plot_ds),'kx')
    plt.loglog((init_C_plot_dso/init_H_plot_dso), (init_H_plot_dso),'bX')
    plt.ylabel('initial H ')
    plt.xlabel('inital C/H ratio') 
    
    plt.subplot(1,4,2)
    plt.loglog((init_C_plot_conv/init_H_plot_conv), (init_C_plot_conv),'yx',alpha=0.2)
    plt.loglog((init_C_plot_ds/init_H_plot_ds), (init_C_plot_ds),'kx')
    plt.loglog((init_C_plot_dso/init_H_plot_dso), (init_C_plot_dso),'bX')
    plt.ylabel('initial C ')
    plt.xlabel('inital C/H ratio') 

    plt.subplot(1,4,3)
    plt.loglog((init_C_plot_conv/init_H_plot_conv), (init_O_plot_conv),'yx',alpha=0.2)
    plt.loglog((init_C_plot_ds/init_H_plot_ds), (init_O_plot_ds),'kx')
    plt.loglog((init_C_plot_dso/init_H_plot_dso), (init_O_plot_dso),'bX')
    plt.ylabel('initial O ')
    plt.xlabel('inital C/H ratio') 
    
    plt.subplot(1,4,4)
    plt.loglog((init_C_plot_conv/init_H_plot_conv), (init_C_plot_conv/init_O_plot_conv),'yx',alpha=0.2)
    plt.loglog((init_C_plot_ds/init_H_plot_ds), (init_C_plot_ds/init_O_plot_ds),'kx')
    plt.loglog((init_C_plot_dso/init_H_plot_dso), (init_C_plot_dso/init_O_plot_dso),'bX')
    plt.ylabel('initial C/O ')
    plt.xlabel('inital C/H ratio')   

def vols_v_albedo (index):

    plt.figure(figsize=(20,10))
    #plt.suptitle('Monte Carlo evolutionary calculations', fontsize=30, y=0.93)
    plt.subplot(1,4,1)
    plt.semilogx((init_H_plot_conv), albedoH_conv,'yx',alpha=0.6, label='All runs      ')
    plt.semilogx((init_H_plot_ds), albedoH_ds,'kx', label='Recover\nmodern\nVenus')
    plt.semilogx((init_H_plot_dso), albedoH_dso,'bX', label='Transient\nhabitability\nrecover\nmodern\nVenus')
    plt.ylabel('Albedo', fontsize=28)
    plt.xlabel('Initial H (kg)', fontsize=28)
    plt.xticks(fontsize=15)
    plt.yticks(fontsize=15)
    #plt.legend(loc='center right') 
    #'''
    plt.subplot(1,4,2)
    plt.semilogx(init_O_plot_conv, albedoH_conv,'yx',alpha=0.6)
    plt.semilogx((init_O_plot_ds), albedoH_ds,'kx')
    plt.semilogx((init_O_plot_dso), albedoH_dso,'bX')
    #plt.ylabel('albedo')
    plt.xlabel('Initial O (kg)', fontsize=28)
    plt.xticks(fontsize=15)
    plt.yticks(fontsize=15) 

    plt.subplot(1,4,3)
    plt.semilogx(init_C_plot_conv, albedoH_conv,'yx',alpha=0.6)
    plt.semilogx((init_C_plot_ds), albedoH_ds,'kx')
    plt.semilogx((init_C_plot_dso), albedoH_dso,'bX')
    #plt.ylabel('albedo')
    plt.xlabel('Initial C (kg)', fontsize=28)
    plt.xticks(fontsize=15)
    plt.yticks(fontsize=15) 

    plt.subplot(1,4,4)
    plt.semilogx(((init_C_plot_conv/0.012)/(init_H_plot_conv/0.001)), albedoH_conv,'yx',alpha=0.6, label='All runs      ')
    plt.semilogx(((init_C_plot_ds/0.012)/(init_H_plot_ds/0.001)), albedoH_ds,'kx', label='Recover\nmodern\nVenus')
    plt.semilogx(((init_C_plot_dso/0.012)/(init_H_plot_dso/0.001)), albedoH_dso,'bX', label='Transient\nhabitability\nrecover\nmodern\nVenus')
    #plt.xlim([0,5])
    #plt.ylabel('albedo')
    plt.xlabel('Initial C/H ratio', fontsize=28)
    plt.xticks(fontsize=15)
    plt.yticks(fontsize=15) 
    #'''
    #plt.gcf().legend([all,ds,hab],["All model runs","Model runs that recover modern Venus", "Habitable model runs that recover modern Venus"], loc='center left')
    plt.legend(loc='upper left', bbox_to_anchor=(1,1), labelspacing=1.1, fontsize=13)
    plt.tight_layout() 

def vols_v_albedoC (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.semilogx((init_H_plot_full), albedoC_full,'kx',alpha=0.1)
    plt.semilogx((init_H_plot_conv), albedoC_conv,'cx')
    plt.semilogx((init_H_plot_ds), albedoC_ds,'kx')
    plt.semilogx((init_H_plot_dso), albedoC_dso,'bX')
    plt.ylabel('albedoC')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.semilogx(init_O_plot_full, albedoC_full,'kx',alpha=0.1)
    plt.semilogx(init_O_plot_conv, albedoC_conv,'yx')
    plt.semilogx((init_O_plot_ds), albedoC_ds,'kx')
    plt.semilogx((init_O_plot_dso), albedoC_dso,'bX')
    plt.ylabel('albedoC')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.semilogx((init_C_plot_full), albedoC_full,'kx',alpha=0.1)
    plt.semilogx(init_C_plot_conv, albedoC_conv,'gx')
    plt.semilogx((init_C_plot_ds), albedoC_ds,'kx')
    plt.semilogx((init_C_plot_dso), albedoC_dso,'bX')
    plt.ylabel('albedoC')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.semilogx((init_C_plot_full/init_H_plot_full), albedoC_full,'kx',alpha=0.1)
    plt.semilogx((init_C_plot_conv/init_H_plot_conv), albedoC_conv,'mx',alpha=0.4)
    plt.semilogx((init_C_plot_ds/init_H_plot_ds), albedoC_ds,'kx')
    plt.semilogx((init_C_plot_dso/init_H_plot_dso), albedoC_dso,'bX')
    #plt.xlim([0,5])
    plt.ylabel('albedoC')
    plt.xlabel('inital C/H ratio')  

def tsat_vs_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.loglog(init_H_plot_full, tsat_full,'cx',alpha=0.2)
    plt.loglog(init_H_plot_ds, tsat_ds,'kx')
    plt.loglog(init_H_plot_dso, tsat_dso,'bX')
    plt.ylabel('tsat')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.loglog(init_O_plot_full, tsat_full,'yx',alpha=0.2)
    plt.loglog(init_O_plot_ds, tsat_ds,'kx')
    plt.loglog(init_O_plot_dso, tsat_dso,'bX')
    plt.ylabel('tsat')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.loglog(init_C_plot_full, tsat_full,'gx',alpha=0.2)
    plt.loglog(init_C_plot_ds, tsat_ds,'kx')
    plt.loglog(init_C_plot_dso, tsat_dso,'bX')
    plt.ylabel('tsat')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.loglog((init_C_plot_full/init_H_plot_full), tsat_full,'gx',alpha=0.2)
    plt.loglog((init_C_plot_ds/init_H_plot_ds), tsat_ds,'kx')
    plt.loglog((init_C_plot_dso/init_H_plot_dso), tsat_dso,'bX')
    plt.ylabel('tsat')
    plt.xlabel('inital C/H ratio')

def ThermoTemp_vs_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.semilogx(init_H_plot_full, ThermoTemp_full,'cx',alpha=0.2)
    plt.semilogx(init_H_plot_ds, ThermoTemp_ds,'kx')
    plt.semilogx(init_H_plot_dso, ThermoTemp_dso,'bX')
    plt.ylabel('ThermoTemp')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.semilogx(init_O_plot_full, ThermoTemp_full,'yx',alpha=0.2)
    plt.semilogx(init_O_plot_ds, ThermoTemp_ds,'kx')
    plt.semilogx(init_O_plot_dso, ThermoTemp_dso,'bX')
    plt.ylabel('ThermoTemp')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.semilogx(init_C_plot_full, ThermoTemp_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds, ThermoTemp_ds,'kx')
    plt.semilogx(init_C_plot_dso, ThermoTemp_dso,'bX')
    plt.ylabel('ThermoTemp')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.semilogx(init_C_plot_full/init_H_plot_full, ThermoTemp_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds/init_H_plot_ds, ThermoTemp_ds,'kx')
    plt.semilogx(init_C_plot_dso/init_H_plot_dso, ThermoTemp_dso,'bX')
    plt.ylabel('ThermoTemp')
    plt.xlabel('inital C/H ratio')

def fsat_vs_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.loglog(init_H_plot_full, fsat_full,'cx',alpha=0.2)
    plt.loglog(init_H_plot_ds, fsat_ds,'kx')
    plt.loglog(init_H_plot_dso, fsat_dso,'bX')
    plt.ylabel('fsat')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.loglog(init_O_plot_full, fsat_full,'yx',alpha=0.2)
    plt.loglog(init_O_plot_ds, fsat_ds,'kx')
    plt.loglog(init_O_plot_dso, fsat_dso,'bX')
    plt.ylabel('fsat')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.loglog(init_C_plot_full, fsat_full,'gx',alpha=0.2)
    plt.loglog(init_C_plot_ds, fsat_ds,'kx')
    plt.loglog(init_C_plot_dso, fsat_dso,'bX')
    plt.ylabel('fsat')
    plt.xlabel('inital C (kg)')    
    plt.subplot(1,4,4)
    plt.loglog(init_C_plot_full/init_H_plot_full, fsat_full,'gx',alpha=0.2)
    plt.loglog(init_C_plot_ds/init_H_plot_ds, fsat_ds,'kx')
    plt.loglog(init_C_plot_dso/init_H_plot_dso, fsat_dso,'bX')
    plt.ylabel('fsat')
    plt.xlabel('inital C/H ratio')   

def beta_vs_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.semilogx(init_H_plot_full, beta0_full,'cx',alpha=0.2)
    plt.semilogx(init_H_plot_ds, beta0_ds,'kx')
    plt.semilogx(init_H_plot_dso, beta0_dso,'bX')
    plt.ylabel('beta0')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.semilogx(init_O_plot_full, beta0_full,'yx',alpha=0.2)
    plt.semilogx(init_O_plot_ds, beta0_ds,'kx')
    plt.semilogx(init_O_plot_dso, beta0_dso,'bX')
    plt.ylabel('beta0')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.semilogx(init_C_plot_full, beta0_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds, beta0_ds,'kx')
    plt.semilogx(init_C_plot_dso, beta0_dso,'bX')
    plt.ylabel('beta0')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.semilogx(init_C_plot_full/init_H_plot_full, beta0_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds/init_H_plot_ds, beta0_ds,'kx')
    plt.semilogx(init_C_plot_dso/init_H_plot_dso, beta0_dso,'bX')
    plt.ylabel('beta0')
    plt.xlabel('inital C/H ratio')

def epsilon_vs_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.semilogx(init_H_plot_full, epsilon_full,'cx',alpha=0.2)
    plt.semilogx(init_H_plot_ds, epsilon_ds,'kx')
    plt.semilogx(init_H_plot_dso, epsilon_dso,'bX')
    plt.ylabel('epsilon')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.semilogx(init_O_plot_full, epsilon_full,'yx',alpha=0.2)
    plt.semilogx(init_O_plot_ds, epsilon_ds,'kx')
    plt.semilogx(init_O_plot_dso, epsilon_dso,'bX')
    plt.ylabel('epsilon')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.semilogx(init_C_plot_full, epsilon_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds, epsilon_ds,'kx')
    plt.semilogx(init_C_plot_dso, epsilon_dso,'bX')
    plt.ylabel('epsilon')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.semilogx(init_C_plot_full/init_H_plot_full, epsilon_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds/init_H_plot_ds, epsilon_ds,'kx')
    plt.semilogx(init_C_plot_dso/init_H_plot_dso, epsilon_dso,'bX')
    plt.ylabel('epsilon')
    plt.xlabel('inital C/H')

def Tstrat_vs_vol (index):

    plt.figure()
    plt.subplot(1,4,1)
    plt.semilogx(init_H_plot_full, Tstrat_full,'cx',alpha=0.2)
    plt.semilogx(init_H_plot_ds, Tstrat_ds,'kx')
    plt.semilogx(init_H_plot_dso, Tstrat_dso,'bX')
    plt.ylabel('Tstrat')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.semilogx(init_O_plot_full, Tstrat_full,'yx',alpha=0.2)
    plt.semilogx(init_O_plot_ds, Tstrat_ds,'kx')
    plt.semilogx(init_O_plot_dso, Tstrat_dso,'bX')
    plt.ylabel('Tstrat')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.semilogx(init_C_plot_full, Tstrat_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds, Tstrat_ds,'kx')
    plt.semilogx(init_C_plot_dso, Tstrat_dso,'bX')
    plt.ylabel('Tstrat')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.semilogx(init_C_plot_full/init_H_plot_full, Tstrat_full,'gx',alpha=0.2)
    plt.semilogx(init_C_plot_ds/init_H_plot_ds, Tstrat_ds,'kx')
    plt.semilogx(init_C_plot_dso/init_H_plot_dso, Tstrat_dso,'bX')
    plt.ylabel('Tstrat')
    plt.xlabel('inital C/H ratio')

def escape_vs_vol (index):

    fig, axs = plt.subplots(3, 4, figsize=(16, 10))  # 3 rows, 4 columns

    # --- Row 1: esc_a ---
    axs[0, 0].semilogx(init_H_plot_full, esc_a_full, 'cx', alpha=0.2)
    axs[0, 0].semilogx(init_H_plot_ds, esc_a_ds, 'kx')
    axs[0, 0].semilogx(init_H_plot_dso, esc_a_dso, 'bX')
    axs[0, 0].set_ylabel('esc_a')
    axs[0, 0].set_xlabel('initial H (kg)')

    axs[0, 1].semilogx(init_O_plot_full, esc_a_full, 'yx', alpha=0.2)
    axs[0, 1].semilogx(init_O_plot_ds, esc_a_ds, 'kx')
    axs[0, 1].semilogx(init_O_plot_dso, esc_a_dso, 'bX')
    axs[0, 1].set_xlabel('initial O (kg)')

    axs[0, 2].semilogx(init_C_plot_full, esc_a_full, 'gx', alpha=0.2)
    axs[0, 2].semilogx(init_C_plot_ds, esc_a_ds, 'kx')
    axs[0, 2].semilogx(init_C_plot_dso, esc_a_dso, 'bX')
    axs[0, 2].set_xlabel('initial C (kg)')

    axs[0, 3].semilogx(init_C_plot_full / init_H_plot_full, esc_a_full, 'gx', alpha=0.2)
    axs[0, 3].semilogx(init_C_plot_ds / init_H_plot_ds, esc_a_ds, 'kx')
    axs[0, 3].semilogx(init_C_plot_dso / init_H_plot_dso, esc_a_dso, 'bX')
    axs[0, 3].set_xlabel('initial C/H ratio')

    # --- Row 2: esc_c ---
    axs[1, 0].semilogx(init_H_plot_full, esc_c_full, 'cx', alpha=0.2)
    axs[1, 0].semilogx(init_H_plot_ds, esc_c_ds, 'kx')
    axs[1, 0].semilogx(init_H_plot_dso, esc_c_dso, 'bX')
    axs[1, 0].set_ylabel('esc_c')
    axs[1, 0].set_xlabel('initial H (kg)')

    axs[1, 1].semilogx(init_O_plot_full, esc_c_full, 'yx', alpha=0.2)
    axs[1, 1].semilogx(init_O_plot_ds, esc_c_ds, 'kx')
    axs[1, 1].semilogx(init_O_plot_dso, esc_c_dso, 'bX')
    axs[1, 1].set_xlabel('initial O (kg)')

    axs[1, 2].semilogx(init_C_plot_full, esc_c_full, 'gx', alpha=0.2)
    axs[1, 2].semilogx(init_C_plot_ds, esc_c_ds, 'kx')
    axs[1, 2].semilogx(init_C_plot_dso, esc_c_dso, 'bX')
    axs[1, 2].set_xlabel('initial C (kg)')

    axs[1, 3].semilogx(init_C_plot_full / init_H_plot_full, esc_c_full, 'gx', alpha=0.2)
    axs[1, 3].semilogx(init_C_plot_ds / init_H_plot_ds, esc_c_ds, 'kx')
    axs[1, 3].semilogx(init_C_plot_dso / init_H_plot_dso, esc_c_dso, 'bX')
    axs[1, 3].set_xlabel('initial C/H ratio')

    # --- Row 3: esc_d ---
    axs[2, 0].semilogx(init_H_plot_full, esc_d_full, 'cx', alpha=0.2)
    axs[2, 0].semilogx(init_H_plot_ds, esc_d_ds, 'kx')
    axs[2, 0].semilogx(init_H_plot_dso, esc_d_dso, 'bX')
    axs[2, 0].set_ylabel('esc_d')
    axs[2, 0].set_xlabel('initial H (kg)')

    axs[2, 1].semilogx(init_O_plot_full, esc_d_full, 'yx', alpha=0.2)
    axs[2, 1].semilogx(init_O_plot_ds, esc_d_ds, 'kx')
    axs[2, 1].semilogx(init_O_plot_dso, esc_d_dso, 'bX')
    axs[2, 1].set_xlabel('initial O (kg)')

    axs[2, 2].semilogx(init_C_plot_full, esc_d_full, 'gx', alpha=0.2)
    axs[2, 2].semilogx(init_C_plot_ds, esc_d_ds, 'kx')
    axs[2, 2].semilogx(init_C_plot_dso, esc_d_dso, 'bX')
    axs[2, 2].set_xlabel('initial C (kg)')

    axs[2, 3].semilogx(init_C_plot_full / init_H_plot_full, esc_d_full, 'gx', alpha=0.2)
    axs[2, 3].semilogx(init_C_plot_ds / init_H_plot_ds, esc_d_ds, 'kx')
    axs[2, 3].semilogx(init_C_plot_dso / init_H_plot_dso, esc_d_dso, 'bX')
    axs[2, 3].set_xlabel('initial C/H ratio')

    # --- Final layout tweaks and show ---
    plt.tight_layout()

def interior_vs_vol (index):

    fig, axs = plt.subplots(2, 4, figsize=(16, 8))  # 2 rows, 4 columns

    # --- First row: interiora ---
    axs[0, 0].semilogx(init_H_plot_full, interiora_full, 'cx', alpha=0.2)
    axs[0, 0].semilogx(init_H_plot_ds, interiora_ds, 'kx')
    axs[0, 0].semilogx(init_H_plot_dso, interiora_dso, 'bX')
    axs[0, 0].set_ylabel('interiora')
    axs[0, 0].set_xlabel('initial H (kg)')

    axs[0, 1].semilogx(init_O_plot_full, interiora_full, 'yx', alpha=0.2)
    axs[0, 1].semilogx(init_O_plot_ds, interiora_ds, 'kx')
    axs[0, 1].semilogx(init_O_plot_dso, interiora_dso, 'bX')
    axs[0, 1].set_xlabel('initial O (kg)')

    axs[0, 2].semilogx(init_C_plot_full, interiora_full, 'gx', alpha=0.2)
    axs[0, 2].semilogx(init_C_plot_ds, interiora_ds, 'kx')
    axs[0, 2].semilogx(init_C_plot_dso, interiora_dso, 'bX')
    axs[0, 2].set_xlabel('initial C (kg)')

    axs[0, 3].semilogx(init_C_plot_full/init_H_plot_full, interiora_full, 'gx', alpha=0.2)
    axs[0, 3].semilogx(init_C_plot_ds/init_H_plot_ds, interiora_ds, 'kx')
    axs[0, 3].semilogx(init_C_plot_dso/init_H_plot_dso, interiora_dso, 'bX')
    axs[0, 3].set_xlabel('initial C/H ratio')

    # --- Second row: interiore ---
    axs[1, 0].semilogx(init_H_plot_full, interiore_full, 'cx', alpha=0.2)
    axs[1, 0].semilogx(init_H_plot_ds, interiore_ds, 'kx')
    axs[1, 0].semilogx(init_H_plot_dso, interiore_dso, 'bX')
    axs[1, 0].set_ylabel('interiore')
    axs[1, 0].set_xlabel('initial H (kg)')

    axs[1, 1].semilogx(init_O_plot_full, interiore_full, 'yx', alpha=0.2)
    axs[1, 1].semilogx(init_O_plot_ds, interiore_ds, 'kx')
    axs[1, 1].semilogx(init_O_plot_dso, interiore_dso, 'bX')
    axs[1, 1].set_xlabel('initial O (kg)')

    axs[1, 2].semilogx(init_C_plot_full, interiore_full, 'gx', alpha=0.2)
    axs[1, 2].semilogx(init_C_plot_ds, interiore_ds, 'kx')
    axs[1, 2].semilogx(init_C_plot_dso, interiore_dso, 'bX')
    axs[1, 2].set_xlabel('initial C (kg)')

    axs[1, 3].semilogx(init_C_plot_full/init_H_plot_full, interiore_full, 'gx', alpha=0.2)
    axs[1, 3].semilogx(init_C_plot_ds/init_H_plot_ds, interiore_ds, 'kx')
    axs[1, 3].semilogx(init_C_plot_dso/init_H_plot_dso, interiore_dso, 'bX')
    axs[1, 3].set_xlabel('initial C/H ratio')

    # Layout and show
    plt.tight_layout()
    #plt.show()

def init_vs_final_vols(index):
    
    plt.figure()
    plt.subplot(1,4,1)
    plt.loglog((init_H_plot_full), final_H_plot_full,'cx',alpha=0.4)
    plt.loglog((init_H_plot_ds), final_H_plot_ds,'kx')
    plt.loglog((init_H_plot_dso), final_H_plot_dso,'bX')
    plt.ylabel('final H (kg)')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,4,2)
    plt.loglog((init_O_plot_full), final_O_plot_full,'yx',alpha=0.4)
    plt.loglog((init_O_plot_ds), final_O_plot_ds,'kx')
    plt.loglog((init_O_plot_dso), final_O_plot_dso,'bX')
    plt.ylabel('final O (kg)')
    plt.xlabel('inital O (kg)')
    plt.subplot(1,4,3)
    plt.loglog(init_C_plot_full, final_C_plot_full,'gx',alpha=0.4)
    plt.loglog((init_C_plot_ds), final_C_plot_ds,'kx')
    plt.loglog((init_C_plot_dso), final_C_plot_dso,'bX')
    plt.ylabel('final C (kg)')
    plt.xlabel('inital C (kg)')
    plt.subplot(1,4,4)
    plt.loglog((init_C_plot_full/init_H_plot_full), (final_C_plot_full/final_H_plot_full),'mx',alpha=0.4)
    plt.loglog((init_C_plot_ds/init_H_plot_ds), (final_C_plot_ds/final_H_plot_ds),'kx')
    plt.loglog((init_C_plot_dso/init_H_plot_dso), (final_C_plot_dso/final_H_plot_dso),'bX')
    plt.ylabel('final C/H ratio')
    plt.xlabel('inital C/H ratio') 

def final_atmos_H2O_v_CO2(index):
    plt.figure()
    plt.loglog(final_H2O_atmos_full,(final_CO2_atmos_full), 'cx',alpha=0.4)
    plt.loglog(final_H2O_atmos_ds,(final_CO2_atmos_ds), 'kx')
    plt.loglog(final_H2O_atmos_dso,(final_CO2_atmos_dso), 'bX')
    plt.ylabel('final atmospheric CO2 (bar)')
    plt.xlabel('final atmospheric H2O (bar)')

def final_mantle_H2O_v_atmos_CO2(index):
    plt.figure()
    plt.loglog(final_mant_H_full,(final_CO2_atmos_full), 'cx',alpha=0.4)
    plt.loglog(final_mant_H_ds,(final_CO2_atmos_ds), 'kx')
    plt.loglog(final_mant_H_dso,(final_CO2_atmos_dso), 'bX')
    plt.ylabel('final atmospheric CO2 (bar)')
    plt.xlabel('final mantle H (mol)')

def final_mantle_H2O_v_albedo(index):
    plt.figure()
    plt.semilogx(final_mant_H_full,(albedoH_full), 'cx',alpha=0.4)
    plt.semilogx(final_mant_H_ds,(albedoH_ds), 'kx')
    plt.semilogx(final_mant_H_dso,(albedoH_dso), 'bX')
    plt.ylabel('albedo')
    plt.xlabel('final mantle H (mol)')

def final_mantle_H2O_v_min_Tsurf(index):
    plt.figure()
    plt.loglog(final_mant_H_full,(Tsurf_min_full), 'cx',alpha=0.4)
    plt.loglog(final_mant_H_ds,(Tsurf_min_ds), 'kx')
    plt.loglog(final_mant_H_dso,(Tsurf_min_dso), 'bX')
    plt.ylabel('Tsurf min (K)')
    plt.xlabel('final mantle H (mol)')

def Tstrat_vs_H2O (index):

    plt.figure()
    plt.semilogy(Tstrat_full, final_H2O_full, 'cx',alpha=0.2)
    plt.semilogy(Tstrat_ds, final_H2O_ds, 'kx')
    plt.semilogy(Tstrat_dso, final_H2O_dso, 'bX')
    plt.ylabel('final atmospheric H2O')
    plt.xlabel('Tstrat')

def mass_cons_H(index):
    massdif_full = final_H_plot_full - init_H_plot_full
    massdif_ds = final_H_plot_ds - init_H_plot_ds
    massdif_dso = final_H_plot_dso - init_H_plot_dso

    plt.figure()
    plt.hist(massdif_full, bins=40, color = "green", alpha = 0.4, edgecolor="green")
    plt.hist(massdif_ds, bins=40, color = "cyan", alpha = 0.6, linewidth = 1, edgecolor="black")
    plt.hist(massdif_dso, bins=40, color = "blue", linewidth = 1, edgecolor="black")
    plt.ylabel('number of runs')
    plt.xlabel('final - inital H (kg)')

def mass_cons_C(index):
    massdif_full = final_C_plot_full - init_C_plot_full
    massdif_ds = final_C_plot_ds - init_C_plot_ds
    massdif_dso = final_C_plot_dso - init_C_plot_dso

    plt.figure()
    plt.hist(massdif_full, bins=100, color = "green", alpha = 0.4, edgecolor="green")
    plt.hist(massdif_ds, bins=100, color = "cyan", alpha = 0.6, linewidth = 1, edgecolor="black")
    plt.hist(massdif_dso, bins=100, color = "blue", linewidth = 1, edgecolor="black")
    plt.ylabel('number of runs')
    plt.xlabel('final - inital C (kg)')

def failure_space(index):
    fig,ax = plt.subplots(2,3,figsize=(12,6))

    #Subplot 1: initial H reservoir
    log_bins_H = np.logspace(np.log10(init_H_plot_full.min()), np.log10(init_H_plot_full.max()), num = 50)
    ax[0,0].set_xscale('log')
    ax[0,0].hist(init_H_plot_full, bins=log_bins_H, color = "green", alpha = 0.4, edgecolor="green")
    ax[0,0].hist(init_H_plot_conv, bins=log_bins_H, color = "green", alpha = 0.5, linewidth = 1, edgecolor="black")    
    ax[0,0].hist(init_H_plot_fail, bins=log_bins_H, color = "black", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[0,0].hist(init_H_plot_ds, bins=log_bins_H, color = "cyan", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[0,0].hist(init_H_plot_dso, bins=log_bins_H, color = "blue", alpha = 0.9, linewidth = 1, edgecolor="black")
    ax[0,0].set_ylabel('number of runs')
    ax[0,0].set_xlabel('Initial H inventory')
    #Subplot 2: initial C reservoir  
    log_bins_C = np.logspace(np.log10(init_C_plot_full.min()), np.log10(init_C_plot_full.max()), num = 50)
    ax[0,1].set_xscale('log')  
    ax[0,1].hist(init_C_plot_full, bins=log_bins_C, color = "green", alpha = 0.4, edgecolor="green")
    ax[0,1].hist(init_C_plot_conv, bins=log_bins_C, color = "green", alpha = 0.5, linewidth = 1, edgecolor="black")    
    ax[0,1].hist(init_C_plot_fail, bins=log_bins_C, color = "black", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[0,1].hist(init_C_plot_ds, bins=log_bins_C, color = "cyan", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[0,1].hist(init_C_plot_dso, bins=log_bins_C, color = "blue", alpha = 0.9, linewidth = 1, edgecolor="black")
    ax[0,1].set_xlabel('Initial C inventory')
    #Subplot 3: initial O reservoir  
    log_bins_O = np.logspace(np.log10(init_O_plot_full.min()), np.log10(init_O_plot_full.max()), num = 50)
    ax[0,2].set_xscale('log') 
    ax[0,2].hist(init_O_plot_full, bins=log_bins_O, color = "green", alpha = 0.4, edgecolor="green")
    ax[0,2].hist(init_O_plot_conv, bins=log_bins_O, color = "green", alpha = 0.5, linewidth = 1, edgecolor="black")    
    ax[0,2].hist(init_O_plot_fail, bins=log_bins_O, color = "black", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[0,2].hist(init_O_plot_ds, bins=log_bins_O, color = "cyan", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[0,2].hist(init_O_plot_dso, bins=log_bins_O, color = "blue", alpha = 0.9, linewidth = 1, edgecolor="black")
    ax[0,2].set_xlabel('Initial O inventory')
    #Subplot 4: inital C/H ratio ###CHANGE TO MOLAR RATIO
    CH_full = ((init_C_plot_full/0.012)/(init_H_plot_full/0.001))
    CH_conv = ((init_C_plot_conv/0.012)/(init_H_plot_conv/0.001))
    CH_fail = ((init_C_plot_fail/0.012)/(init_H_plot_fail/0.001))
    CH_ds = (init_C_plot_ds/0.012)/(init_H_plot_ds/0.001)
    CH_dso = (init_C_plot_dso/0.012)/(init_H_plot_dso/0.001)
    log_bins_CH = np.logspace(np.log10(CH_full.min()), np.log10(CH_full.max()), num = 50)
    ax[1,0].set_xscale('log') 
    ax[1,0].hist(CH_full, bins=log_bins_CH, color = "green", alpha = 0.4, edgecolor="green")
    ax[1,0].hist(CH_conv, bins=log_bins_CH, color = "green", alpha = 0.5, linewidth = 1, edgecolor="black")    
    ax[1,0].hist(CH_fail, bins=log_bins_CH, color = "black", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[1,0].hist(CH_ds, bins=log_bins_CH, color = "cyan", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[1,0].hist(CH_dso, bins=log_bins_CH, color = "blue", alpha = 0.9, linewidth = 1, edgecolor="black")
    ax[1,0].set_ylabel('number of runs')
    ax[1,0].set_xlabel('Initial C/H ratio')
    
    #Subplot 5: albedo space
    ax[1,1].hist(albedoH_full, bins=50, color = "green", alpha = 0.4, edgecolor="green")
    ax[1,1].hist(albedoH_conv, bins=50, color = "green", alpha = 0.5, linewidth = 1, edgecolor="black")    
    ax[1,1].hist(albedoH_fail, bins=50, color = "black", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[1,1].hist(albedoH_ds, bins=50, color = "cyan", alpha = 0.65, linewidth = 1, edgecolor="black")
    ax[1,1].hist(albedoH_dso, bins=50, color = "blue", alpha = 0.9, linewidth = 1, edgecolor="black")
    ax[1,1].set_xlabel('Albedo')   

    #Subplot 6: final mantle H space
    # Filter to positive values only
    mant_H_full_pos = final_mant_H_full[final_mant_H_full > 0]
    mant_H_ds_pos = final_mant_H_ds[final_mant_H_ds > 0]
    mant_H_dso_pos = final_mant_H_dso[final_mant_H_dso > 0]
    # Use only positive values to compute bins
    log_bins_mantH = np.logspace(
        np.log10(min(mant_H_full_pos.min(), mant_H_ds_pos.min(), mant_H_dso_pos.min())),
        np.log10(max(mant_H_full_pos.max(), mant_H_ds_pos.max(), mant_H_dso_pos.max())),
        num=50
    )
    # Plot
    ax[1,2].set_xscale('log')
    ax[1,2].hist(mant_H_full_pos, bins=log_bins_mantH, color="green", alpha=0.5, linewidth=1, edgecolor="black")
    ax[1,2].hist(mant_H_ds_pos, bins=log_bins_mantH, color="cyan", alpha=0.65, linewidth=1, edgecolor="black")
    ax[1,2].hist(mant_H_dso_pos, bins=log_bins_mantH, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[1,2].set_xlabel('Final Mantle H')

def habitability(index):
    fig,ax = plt.subplots(3,3,figsize=(10,10))
    if len(dsoceans)<50:
        dso_length = len(dsoceans)
    else:
        dso_length = 50

    #Subplot 1: albedo
    ax[0,0].hist(albedoH_dso, bins=dso_length, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[0,0].set_xlabel('Albedo')

    #Subplot 2: magma ocean duration
    #Magma_solid_time_dso = (((Magma_solid_time_dso)/(365*24*60*60))-3e7)
    log_bins_MO = np.logspace(np.log10(Magma_solid_time_dso.min()), np.log10(Magma_solid_time_dso.max()), num=dso_length)
    ax[0,1].set_xscale('log')
    ax[0,1].hist(Magma_solid_time_dso, bins=log_bins_MO, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[0,1].set_xlabel('Magma Ocean Duration (Yr)')

    #Subplot 3: minimum surface temp
    ax[0,2].hist(Tsurf_min_dso, bins=dso_length, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[0,2].set_xlabel('Min Tsurf (K)')

    #Subplot 4: initial H
    log_bins_H = np.logspace(np.log10(init_H_plot_dso.min()), np.log10(init_H_plot_dso.max()), num = dso_length)
    ax[1,0].set_xscale('log')
    ax[1,0].hist(init_H_plot_dso, bins=log_bins_H, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[1,0].set_xlabel('Initial H Reservoir (kg)')

    #Subplot 5: inital C
    log_bins_C = np.logspace(np.log10(init_C_plot_dso.min()), np.log10(init_C_plot_dso.max()), num = dso_length)
    ax[1,1].set_xscale('log')
    ax[1,1].hist(init_C_plot_dso, bins=log_bins_C, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[1,1].set_xlabel('Initial C Reservoir (kg)')

    #Subplot 6: initial O
    log_bins_O = np.logspace(np.log10(init_O_plot_dso.min()), np.log10(init_O_plot_dso.max()), num = dso_length)
    ax[1,2].set_xscale('log')
    ax[1,2].hist(init_O_plot_dso, bins=log_bins_O, color="blue", alpha=0.9, linewidth=1, edgecolor="black")
    ax[1,2].set_xlabel('Initial O Reservoir (kg)')

    #Subplot 7: max liquid water (bar)
    ax[2,0].set_xlabel('Max Liquid Water (bar)')

    #Subplot 8: duration of habitability
    ax[2,1].set_xlabel('Duration of Habitability (Myr)')

    #Subplot 9: time at end of habitability
    ax[2,2].set_xlabel('Time at End of Habitability (Gyr)')

###################################################
# Plot the time evolution of the Monte Carlo runs #
###################################################

### Plotting function for time evolution of multiple model runs

### Figure 1: Temperature (Mantle and Surface)
def Temp_TE(index):

    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)

        plt.suptitle("Surface and Mantle Temperature Time Evolution")

        plt.subplot(1,2,1)
        plt.semilogx(time,y_out[7,:])
        plt.xlabel('Time (yrs)')
        plt.ylabel('Mantle Temperature (K)')

        plt.subplot(1,2,2)
        plt.semilogx(time,y_out[8,:])
        plt.xlabel('Time (yrs)')
        plt.ylabel('Surface Temperature (K)')

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

### Figure 2: Fluxes (OLR, ASR, Interior)
def Flux_TE(index):
    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)

        plt.suptitle("Flux Time Evolution")

        plt.subplot(1,3,1)
        plt.loglog(time,y_out[9,:])
        plt.ylabel('OLR Flux (W/m$^2$)')
        #plt.plot([np.max(time),np.max(time)],[0.9*np.min(y_out[11,:]),10.1*np.max(y_out[9,:])],'k--')

        plt.subplot(1,3,2)
        plt.loglog(time,y_out[10,:])
        plt.ylabel('ASR Flux (W/m$^2$)')
        #plt.plot([np.max(time),np.max(time)],[0.9*np.min(y_out[11,:]),10.1*np.max(y_out[9,:])],'k--')

        plt.subplot(1,3,3)
        plt.loglog(time,y_out[11,:])
        #plt.plot([np.max(time),np.max(time)],[0.9*np.min(y_out[11,:]),10.1*np.max(y_out[9,:])],'k--')
        plt.xlabel('Time (yrs)')
        plt.ylabel('Interior Flux (W/m$^2$)')

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

### Figure 3: Atmospheric pressures ()
def Atmos_TE(index):
    plt.figure()
    plt.suptitle("Atmospheric Composition Time Evolution")
    
    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)

        
        
        plt.subplot(2,4,1)
        plt.loglog(time,y_out[25,:])
        plt.ylabel('Pressure H$_2$O (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

        plt.subplot(2,4,2)
        plt.loglog(time,y_out[26,:])
        plt.ylabel('Pressure H$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

        plt.subplot(2,4,3)
        plt.loglog(time,y_out[27,:])
        plt.ylabel('Pressure CO$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

        plt.subplot(2,4,4)
        plt.loglog(time,y_out[28,:])
        plt.ylabel('Pressure CO (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

        plt.subplot(2,4,5)
        plt.loglog(time,y_out[29,:])
        plt.ylabel('Pressure CH$_4$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.xlabel('Time (yrs)')
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

        plt.subplot(2,4,6)
        plt.loglog(time,y_out[22,:]/1e5)
        plt.xlabel('Time (yrs)')
        plt.ylabel('Pressure O$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

        plt.subplot(2,4,7)
        plt.loglog(time,y_out[24,:]/1e5)
        plt.xlabel('Time (yrs)')
        plt.ylabel('Pressure Atmo H$_2$O (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])
        
        plt.subplot(2,4,8)
        plt.loglog(time,y_out[25,:]-y_out[24,:]/1e5)
        plt.xlabel('Time (yrs)')
        plt.ylabel('Pressure Liquid H$_2$O (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(y_out[25:29,:])])

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

### Figure 4: Redox state ()
def Redox_TE(index):
    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        total_time_plot = (np.copy(total_time)/(365*24*60*60)-3e7)
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        
        redox_state = ET_outputs[i].redox_state
        redox_state_solid = ET_outputs[i].redox_state_solid

        '''plt.semilogx(total_time_plot,redox_state,linestyle='--')
        plt.semilogx(total_time_plot,redox_state_solid)
        plt.ylabel('Oxygen fugacity of solid mantle ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')'''
     
        plt.subplot(1,2,1)
        plt.semilogx(total_time_plot,redox_state)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim(-10,10)
        plt.ylabel('Oxygen fugacity of magma ocean ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')

        plt.subplot(1,2,2)
        plt.semilogx(total_time_plot,redox_state_solid)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim(-10,10)
        plt.ylabel('Oxygen fugacity of solid mantle ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')
                

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

def H_TE(index):
    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        total_H = y_out[21,:]+y_out[23,:] + y_out[0,:]/0.001
        H_solid = np.array((y_out[0,:]/0.001))
        Mantle_hydrogen = solid_y[23,:] + solid_y[0,:]/0.001

        plt.suptitle("Hydrogen Reservoir Time Evolution")
        
        plt.subplot(2,3,1)
        plt.loglog(time,total_H)
        plt.loglog(solid_time,solid_time*0 + total_H[-1])
        plt.ylabel('Total H (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_H)])

        plt.subplot(2,3,2)
        plt.loglog(time,y_out[21,:])
        plt.loglog(solid_time,solid_y[21,:])
        plt.ylabel('Atmospheric H (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_H)])

        plt.subplot(2,3,3)
        plt.loglog(time,y_out[23,:])
        plt.ylabel('H in Melt (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_H)])

        plt.subplot(2,3,4)
        plt.loglog(time,y_out[31,:])
        plt.xlabel('Time (yrs)')
        plt.ylabel('H in H$_2$O in Melt (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_H)])

        plt.subplot(2,3,5)
        plt.loglog(time,H_solid)
        plt.loglog(solid_time,Mantle_hydrogen)
        plt.xlabel('Time (yrs)')
        plt.ylabel('H Solid (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_H)])

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

def C_TE(index):
    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        total_C = y_out[18,:]+y_out[19,:] +y_out[20,:]+ y_out[13,:]/0.012
        C_solid = np.array((y_out[13,:]/0.012))
        Mantle_carbon = solid_y[18,:]+solid_y[20,:] + solid_y[13,:]/0.012

        plt.suptitle("Carbon Reservoir Time Evolution")
        
        plt.subplot(2,3,1)
        plt.loglog(time,total_C)
        plt.loglog(solid_time,solid_time*0 + total_C[-1])
        plt.ylabel('Total C (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_C)])

        plt.subplot(2,3,2)
        plt.loglog(time,y_out[19,:])
        plt.loglog(solid_time,solid_y[19,:])
        plt.ylabel('Atmospheric C (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_C)])

        plt.subplot(2,3,3)
        plt.loglog(time,y_out[18,:])
        plt.ylabel('C in Melt (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_C)])

        plt.subplot(2,3,4)
        plt.loglog(time,y_out[20,:])
        plt.xlabel('Time (yrs)')
        plt.ylabel('C in Graphite (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_C)])

        plt.subplot(2,3,5)
        plt.loglog(time,C_solid)
        plt.loglog(solid_time,Mantle_carbon)
        plt.xlabel('Time (yrs)')
        plt.ylabel('C Solid (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_C)])

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

def O_TE(index):
    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        O_solid_res = y_out[3,:]/0.016
        O_solid_res_solid = solid_y[3,:]/0.016
        total_O =  y_out[3,:]/0.016+y_out[4,:]/0.016 
        total_O_solid = solid_y[3,:]/0.016+solid_y[4,:]/0.016 
        Sum = y_out[16,:]+y_out[14,:] + y_out[15,:] # + O_solid_res
        Sum_solid = solid_y[16,:]+solid_y[14,:] + solid_y[15,:]#+O_solid_res_solid

        plt.suptitle("Oxygen Reservoir Time Evolution")
        
        plt.subplot(2,3,1)
        plt.loglog(time,total_O)
        plt.loglog(solid_time,total_O_solid)
        plt.ylabel('Total free O (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_O)])

        plt.subplot(2,3,2)
        plt.loglog(time,y_out[16,:])
        plt.loglog(solid_time,solid_y[16,:])
        plt.ylabel('Atmospheric O (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_O)])

        plt.subplot(2,3,3)
        plt.loglog(time,y_out[15,:])
        plt.ylabel('O Molten Fe$_2$O$_3$(mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_O)])

        plt.subplot(2,3,4)
        plt.loglog(time,y_out[14,:])
        plt.xlabel('Time (yrs)')
        plt.ylabel('Dissolved O(mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_O)])

        plt.subplot(2,3,5)
        plt.loglog(time,O_solid_res)
        plt.xlabel('Time (yrs)')
        plt.ylabel('Solid O (mol)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e18,5*np.max(total_O)])

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

def Fe_TE(index):
    plt.figure()

    for k in range(0,len(index)):
        i = index[k]
        fmt = ET_outputs[i].fmt
        total_time = ET_outputs[i].total_time
        total_y = ET_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        solid_y = total_y[:,fmt:]
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        total_time_plot = (np.copy(total_time)/(365*24*60*60)-3e7)
        MoltenFe_in_FeO = ET_outputs[i].MoltenFe_in_FeO
        MoltenFe_in_FeO1pt5 = ET_outputs[i].MoltenFe_in_FeO1pt5
        MoltenFe_in_Fe = ET_outputs[i].MoltenFe_in_Fe
        redox_state = ET_outputs[i].redox_state
        redox_state_solid = ET_outputs[i].redox_state_solid
        summ = total_y[5,:]*1000.0/(56+1.5*16) + total_y[6,:]*1000.0/(56+16.)+total_y[30,:]*1000/56.0 + MoltenFe_in_FeO*1000.0/(56) + MoltenFe_in_FeO1pt5*1000.0/(56) + MoltenFe_in_Fe*1000/56.0
        plt.suptitle("Iron Reservoir Time Evolution")
        
        plt.subplot(2,4,1)
        plt.loglog(time,summ)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylabel('Total Fe (mol)')
        
        plt.subplot(2,4,2)
        plt.loglog(total_time_plot,total_y[5,:]*1000.0/(56+1.5*16))
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylabel('Solid FeO$_{1.5}$ (mol)')
        
        plt.subplot(2,4,3)
        plt.loglog(total_time_plot,total_y[6,:]*1000.0/(56+16.))
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylabel('Solid FeO (mol)')

        plt.subplot(2,4,4)
        plt.loglog(total_time_plot,total_y[30,:]*1000/56.0)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylabel('Solid Fe (mol)')

        plt.subplot(2,4,5)
        plt.loglog(time,MoltenFe_in_FeO*1000.0/(56))
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylabel('Molten FeO (mol)')

        plt.subplot(2,4,6)
        plt.loglog(time,MoltenFe_in_FeO1pt5*1000.0/(56))
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylabel('Molten FeO$_{1.5}$ (mol)')

        plt.subplot(2,4,7)
        plt.loglog(time,MoltenFe_in_Fe*1000/56.0)
        plt.xlim([1.0,np.max(solid_time)])
        plt.xlabel('Time (yrs)')
        plt.ylabel('Motlen Fe (mol)')
        

    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )

###
# Comparative time evolution plots: 
# Compare all cases to those downselected and those that are habitable

def Compare_Redox_TE(index):

    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen
    ds_indices = []
    ds_inputs = []
    ds_outputs = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]               # CO2
            CO =  ET_outputs[i].total_y[28, -1]               # CO
            H2 = ET_outputs[i].total_y[26,-1]                 # H2
            CH4 = ET_outputs[i].total_y[29, -1]               # CH4
            H2O = ET_outputs[i].total_y[24, -1]/1e5           # H2O atmos
            O2 = ET_outputs[i].total_y[22, -1]/1e5            # O2
            initO2 = ET_inputs[i][2].Init_fluid_O             # O2 initial
            Surf_T = ET_outputs[i].total_y[8, -1]             #final surface temp
            total_H2O = ET_outputs[i].total_y[25, -1]  
            fmredox = ET_outputs[i].redox_state_solid[-1]
            water = ET_outputs[i].total_y[25,:]- ET_outputs[i].total_y[24,:]/1e5
            final_water = ET_outputs[i].total_y[25,-1]

            mol_C_total = ET_outputs[i].total_y[18,-1]+ET_outputs[i].total_y[19,-1]+ET_outputs[i].total_y[20,-1]+ET_outputs[i].total_y[13,-1]/0.012
            final_tot_C = ET_outputs[i].total_y[13,-1]/0.012 + ET_outputs[i].total_y[12,-1]/0.012
            mass_C_total = mol_C_total*0.044 #kg based on CO2
            pres_C_total = (8.87*mass_C_total/(4*3.1415*rv**2))/(1e5)
            finC = (ET_outputs[i].total_y[18,-1]+ET_outputs[i].total_y[19,-1]+ET_outputs[i].total_y[20,-1]+ET_outputs[i].total_y[13,-1]/0.012) *0.012
            initC = ET_inputs[i][2].Init_fluid_CO2 + ET_inputs[i][2].Init_solid_CO2

            if (
                H2 < 1e-5 and
                CH4 < 1e-5 and
                CO < 10 and
                CO2 < 300 and
                O2 < 30 and
                H2O < 0.01 and
                #initC < 5e19 and
                #initC > 1e19 and
                #CO + CO2 > 40
                final_water < 25 and
                pres_C_total > 40 #and
                #initC < 20
                #max(water) > 1e-10 #and
                #max(water) < 5
                #initO2 > 4.2e21 
                #fmredox < -2.5
                #Surf_T < 500
                #H2 > 0
                #finC - initC > 1
                ):
                    ds_indices.append(i)
                    ds_inputs.append(ET_inputs[i])
                    ds_outputs.append(ET_outputs[i])

        except:
            pass  # skip runs that failed or have malformed output

    hab_indices = []
    hab_inputs = []
    hab_outputs = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]               # CO2
            CO =  ET_outputs[i].total_y[28, -1]               # CO
            H2 = ET_outputs[i].total_y[26,-1]                 # H2
            CH4 = ET_outputs[i].total_y[29, -1]               # CH4
            H2O = ET_outputs[i].total_y[24, -1]/1e5           # H2O atmos
            O2 = ET_outputs[i].total_y[22, -1]/1e5            # O2
            initO2 = ET_inputs[i][2].Init_fluid_O             # O2 initial
            Surf_T = ET_outputs[i].total_y[8, -1]             #final surface temp
            total_H2O = ET_outputs[i].total_y[25, -1]  
            fmredox = ET_outputs[i].redox_state_solid[-1]
            water = ET_outputs[i].total_y[25,:]- ET_outputs[i].total_y[24,:]/1e5
            final_water = ET_outputs[i].total_y[25,-1]

            mol_C_total = ET_outputs[i].total_y[18,-1]+ET_outputs[i].total_y[19,-1]+ET_outputs[i].total_y[20,-1]+ET_outputs[i].total_y[13,-1]/0.012
            final_tot_C = ET_outputs[i].total_y[13,-1]/0.012 + ET_outputs[i].total_y[12,-1]/0.012
            mass_C_total = mol_C_total*0.044 #kg based on CO2
            pres_C_total = (8.87*mass_C_total/(4*3.1415*rv**2))/(1e5)
            finC = (ET_outputs[i].total_y[18,-1]+ET_outputs[i].total_y[19,-1]+ET_outputs[i].total_y[20,-1]+ET_outputs[i].total_y[13,-1]/0.012) *0.012
            initC = ET_inputs[i][2].Init_fluid_CO2 + ET_inputs[i][2].Init_solid_CO2

            if (
                H2 < 1e-5 and
                CH4 < 1e-5 and
                CO < 10 and
                CO2 < 300 and
                O2 < 30 and
                H2O < 0.01 and
                #initC < 5e19 and
                #initC > 1e19 and
                #CO + CO2 > 40
                final_water < 25 and
                pres_C_total > 40 and
                #initC < 20
                max(water) > 1e-10 #and
                #max(water) < 5
                #initO2 > 4.2e21 
                #fmredox < -2.5
                #Surf_T < 500
                #H2 > 0
                #finC - initC > 1
                ):
                    hab_indices.append(i)
                    hab_inputs.append(ET_inputs[i])
                    hab_outputs.append(ET_outputs[i])
        except:
            pass  # skip runs that failed or have malformed output


    plt.figure()
    for i in range(0,len(ds_indices)):
        fmt = ds_outputs[i].fmt
        total_time = ds_outputs[i].total_time
        total_y = ds_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        total_time_plot = (np.copy(total_time)/(365*24*60*60)-3e7)
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        
        redox_state = ds_outputs[i].redox_state
        redox_state_solid = ds_outputs[i].redox_state_solid

        plt.semilogx(total_time_plot,redox_state, alpha = 0.5)
        plt.semilogx(total_time_plot,redox_state_solid, alpha=0.5)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim(-10,10)
        plt.ylabel('Oxygen fugacity of magma ocean ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')

        '''plt.semilogx(total_time_plot,redox_state,linestyle='--')
        plt.semilogx(total_time_plot,redox_state_solid)
        plt.ylabel('Oxygen fugacity of solid mantle ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')'''
     
        '''plt.subplot(1,2,1)
        plt.semilogx(total_time_plot,redox_state)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim(-10,10)
        plt.ylabel('Oxygen fugacity of magma ocean ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')

        plt.subplot(1,2,2)
        plt.semilogx(total_time_plot,redox_state_solid)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim(-10,10)
        plt.ylabel('Oxygen fugacity of solid mantle ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')'''

    for i in range(0,len(hab_indices)):
        fmt = hab_outputs[i].fmt
        total_time = hab_outputs[i].total_time
        total_y = hab_outputs[i].total_y
        if 2>1:
            time = np.copy(total_time)
            y_out = np.copy(total_y)
        else:
            y_out = total_y[:,0:fmt]
            time = total_time[0:fmt]

        solid_time = total_time[fmt:]
        total_time_plot = (np.copy(total_time)/(365*24*60*60)-3e7)
        solid_time = (solid_time/(365*24*60*60)-3e7)
        time = (time/(365*24*60*60)-3e7)
        
        redox_state = hab_outputs[i].redox_state
        redox_state_solid = hab_outputs[i].redox_state_solid

        plt.semilogx(total_time_plot,redox_state, alpha = 1)
        plt.semilogx(total_time_plot,redox_state_solid, alpha=1)
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim(-10,10)
        plt.ylabel('Oxygen fugacity of magma ocean ($\Delta$FMQ)')
        plt.xlabel('Time (yrs)')
                

    ''' plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots)'''
    

#################################################################################
# Call the plotting functions and the indices you want to explore!              #
#                                                                               #      
# Options for TE (time-evolution) indices are:                                  #
#   selected_indices: (runs satisfying the downselection criteria),             # 
#   ET_outputs: (all),                                                          #
#   conv: (all converged runs - should be same as ET_outputs),                  #
#   oceans: (runs that condense liquid water at any point), and                 #
#   dsoceans: (runs that satisfy downselection criteria and condense water)     #
#################################################################################
'''
try:
    Temp_TE(selected_indices)
except:
    print ('Temp time evolution plot failed')

try:
    Flux_TE(selected_indices)
except:
    print ('Flux time evolution plot failed')

'''
try:
    Atmos_TE(selected_indices)
except:
    print ('Atmospheric time evolution plot failed')
'''
try:
    Redox_TE(selected_indices)
except:
    print ('Redox time evolution plot failed')


try:
    C_TE(selected_indices)
except:
    print ('Carbon time evolution plot failed')

try:
    H_TE(selected_indices)
except:
    print ('Hydrogen time evolution plot failed')

try:
    O_TE(selected_indices)
except:
    print ('Oxygen time evolution plot failed')

try:
    Fe_TE(selected_indices)
except:
    print ('Iron time evolution plot failed')
'''
'''
try:
    init_vol(low_a_hab)
except:
    print('initial volatiles plot failed')
'''   
try:
    vols_v_albedo(low_a_hab)
except:
    print('volatiles vs albedo plot failed')
 
'''
try:
    vols_v_albedoC(low_a_hab)
except:
    print('volatiles vs albedo plot failed')

try:
    init_vs_final_vols(selected_indices)
except:
    print('initial vs final volatiles plot failed')


''''''
try:
    final_atmos_H2O_v_CO2(selected_indices)
except:
    print('final H2O v CO2 plot failed')

try:
    mass_cons_H(selected_indices)
except:
    print('H initial vs final-initial plot failed')
'''
try:
    final_mantle_H2O_v_atmos_CO2(selected_indices)
except:
    print('final mantle H vs final atmos CO2 plot failed')

try:
    final_mantle_H2O_v_albedo(selected_indices)
except:
    print('final mantle H vs final atmos CO2 plot failed')

try:
    final_mantle_H2O_v_min_Tsurf(selected_indices)
except:
    print('final mantle H vs minimum surface temp plot failed')
'''
try:
    mass_cons_C(selected_indices)
except:
    print('C initial vs final-initial plot failed')
''''''
try:
    failure_space(ET_inputs)
except: 
    print("Plot of failures in the parameter space failed")

try: 
    habitability(dsoceans)
except:
    print('habitability plot failed')
''''''
try:
    Tstrat_vs_H2O(selected_indices)
except:
    print('final Tstrat vs H2O plot failed')

try:
    beta_vs_vol(low_a_hab)
except:
    print('volatiles vs beta plot failed')

try:
    epsilon_vs_vol(low_a_hab)
except:
    print('volatiles vs epsilon plot failed')

try:
    tsat_vs_vol(low_a_hab)
except:
    print('volatiles vs tsat plot failed')

try:
    ThermoTemp_vs_vol(low_a_hab)
except:
    print('volatiles vs fsat plot failed')

try:
    Tstrat_vs_vol(low_a_hab)
except:
    print('volatiles vs Tstrat plot failed')

try:
    escape_vs_vol(low_a_hab)
except:
    print('volatiles vs Tstrat plot failed')

try:
    interior_vs_vol(low_a_hab)
except:
    print('volatiles vs Tstrat plot failed')

try:
    Redox_TE(low_a_hab)
except:
    print ('Redox time evolution plot failed')

try:
    Atmos_TE(low_a_hab)
except:
    print ('Redox time evolution plot failed')

try:
    C_TE(low_a_hab)
except:
    print ('Redox time evolution plot failed')

try:
    Temp_TE(dsoceans)
except:
    print ('Temp time evolution plot failed')

try:
    Redox_TE(dsoceans)
except:
    print ('Redox time evolution plot failed')

try:
    Atmos_TE(dsoceans)
except:
    print ('atmos time evolution plot failed')
'''

plt.show()