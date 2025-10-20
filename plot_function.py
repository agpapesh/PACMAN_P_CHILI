# Plotting and analysis functions

import numpy as np
import pylab
from all_classes_NPM import *
import pylab as plt
import os
import shutil
import csv
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import glob
import re
import pandas as pd



def find_hab_data(run_number,ind):
    run_num = run_number
    index = ind
    run_label = f"Habitable_data_run_{run_num}_{index}"
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen
    # I am going to just look at ALL of the initial parameters
    Max_time = ET_inputs[index][0].Max_time
    Metal_sink_switch = ET_inputs[index][0].Metal_sink_switch
    Start_time = ET_inputs[index][0].Start_time
    do_solid_evo = ET_inputs[index][0].do_solid_evo
    heating_switch = ET_inputs[index][0].heating_switch
    ME = ET_inputs[index][1].ME
    Planet_sep = ET_inputs[index][1].Planet_sep
    RE = ET_inputs[index][1].RE
    Total_Fe_mol_fraction = ET_inputs[index][1].Total_Fe_mol_fraction
    albedoC = ET_inputs[index][1].albedoC
    albedoH = ET_inputs[index][1].albedoH
    pm = ET_inputs[index][1].pm
    rc = ET_inputs[index][1].rc
    Init_fluid_CO2 = ET_inputs[index][2].Init_fluid_CO2
    Init_fluid_H2O = ET_inputs[index][2].Init_fluid_H2O
    Init_fluid_O = ET_inputs[index][2].Init_fluid_O
    Init_solid_CO2 = ET_inputs[index][2].Init_solid_CO2
    Init_solid_FeO = ET_inputs[index][2].Init_solid_FeO
    Init_solid_FeO1_5 = ET_inputs[index][2].Init_solid_FeO1_5
    Init_solid_H2O = ET_inputs[index][2].Init_solid_H2O
    Init_solid_O = ET_inputs[index][2].Init_solid_O
    step0 = ET_inputs[index][3].step0
    step1 = ET_inputs[index][3].step1
    step2 = ET_inputs[index][3].step2
    step3 = ET_inputs[index][3].step3
    step4 = ET_inputs[index][3].step4
    tfin0 = ET_inputs[index][3].tfin0
    tfin1 = ET_inputs[index][3].tfin1
    tfin2 = ET_inputs[index][3].tfin2
    tfin3 = ET_inputs[index][3].tfin3
    tfin4 = ET_inputs[index][3].tfin4
    total_steps = ET_inputs[index][3].total_steps
    Stellar_Mass = ET_inputs[index][4].Stellar_Mass
    beta0 = ET_inputs[index][4].beta0
    epsilon = ET_inputs[index][4].epsilon
    fsat = ET_inputs[index][4].fsat
    tsat_XUV = ET_inputs[index][4].tsat_XUV
    ThermoTemp = ET_inputs[index][5].ThermoTemp
    Tstrat = ET_inputs[index][5].Tstrat
    esc_a = ET_inputs[index][5].esc_a
    esc_b = ET_inputs[index][5].esc_b
    esc_c = ET_inputs[index][5].esc_c
    esc_d = ET_inputs[index][5].esc_d
    esc_e = ET_inputs[index][5].esc_e
    esc_f = ET_inputs[index][5].esc_f
    interiora = ET_inputs[index][5].interiora
    interiore = ET_inputs[index][5].interiore

    ### Check original number of runs
    print("number of runs in ET_outputs: ", np.shape(ET_outputs)[0])
    
    time_ar = []
    tsurf_ar = []
    OLR_ar = []
    ASR_ar = []
    water_ar = []
    CO2_ar = []
    CO_ar = []
    H2O_ar = []
    H2_ar = []
    O2_ar = []
    CH4_ar = []

    index = ind
    fmt = ET_outputs[index].fmt
    total_time = ET_outputs[index].total_time
    total_y = ET_outputs[index].total_y
    if 2>1:
        time = np.copy(total_time)
        y_out = np.copy(total_y)
    else:
        y_out = total_y[:,0:fmt]
        time = total_time[0:fmt]

    time = (time/(365*24*60*60)-3e7)

    print("y_out shape:", y_out.shape)
    print("time shape:", time.shape)

    water = y_out[25,:] - y_out[24,:]/1e5

    for i in range(0, len(water)):
         
        try:    

            if (water[i] > 1e-10):
                time_ar.append(time[i])
                tsurf_ar.append(y_out[8,i])
                OLR_ar.append(y_out[9,i])
                ASR_ar.append(y_out[10,i])
                water_ar.append(water[i])
                CO2_ar.append(y_out[27,i])
                CO_ar.append(y_out[28,i])
                H2O_ar.append(y_out[25,i])
                H2_ar.append(y_out[26,i])
                O2_ar.append(y_out[22,i]/1e5)
                CH4_ar.append(y_out[29,i])
            
        except:
            pass

    # === Metadata block ===
    metadata = [
        ["# Individual run data"],
        ["Monte Carlo Run", "Index", "AlbedoH", "AlbedoC", "Init_fluid_H2O", "Init_fluid_CO2", "Init_fluid_O"],
        [run_num, index, albedoH, albedoC, Init_fluid_H2O, Init_fluid_CO2, Init_fluid_O],
        ["beta0", "epsilon", "fsat", "tsat_XUV", "ThermoTemp", "Tstrat", "Init_solid_H2O", "Init_solid_CO2", "Init_solid O"],
        [beta0, epsilon, fsat, tsat_XUV, ThermoTemp, Tstrat, Init_solid_H2O, Init_solid_CO2, Init_solid_O],
        ["Init_solid_FeO", "Init_solid_FeO1_5", "Total_Fe_mol_fraction", "ME", "RE", "Planet_sep"],
        [Init_solid_FeO, Init_solid_FeO1_5, Total_Fe_mol_fraction, ME, RE, Planet_sep],
        ["Max_time", "Metal_sink_switch", "Start_time", "do_solid_evo", "heating_switch", "pm", "rc", "Stellar_Mass"],
        [Max_time, Metal_sink_switch, Start_time, do_solid_evo, heating_switch, pm, rc, Stellar_Mass],
        ["step0", "step1", "step2", "step3", "step4", "tfin0", "tfin1", "tfin2", "tfin3", "tfin4", "total_steps]"],
        [step0, step1, step2, step3, step4, tfin0, tfin1, tfin2, tfin3, tfin4, total_steps],
        ["esc_a", "esc_b", "esc_c", "esc_d", "esc_e", "esc_f", "interiora", "interiore"],
        [esc_a, esc_b, esc_c, esc_d, esc_e, esc_f, interiora, interiore]
    ]


    # === Create output directory and filename ===
    output_folder = "Data_CSVs"
    os.makedirs(output_folder, exist_ok=True)
    filename = f"{run_label}.csv"
    filepath = os.path.join(output_folder, filename)

    # === Save to CSV with metadata ===
    with open(filepath, "w", newline="") as f:
        #for line in metadata:
            #f.write(line + "\n")
        writer = csv.writer(f)

        # Write metadata rows
        writer.writerows(metadata)

        # Optional blank line between metadata and data
        writer.writerow([])

        writer.writerow(["Time (yr)", "Tsurf (K)", "OLR (W/m^2)", "ASR (W/m^2)", "Water (bar)", "CO2 (bar)", "H2O (bar)", "O2 (bar)", "CO (bar)", "H2 (bar)", "CH4 (bar)"])
        writer.writerows(zip(time_ar, tsurf_ar, OLR_ar, ASR_ar, water_ar, CO2_ar, H2O_ar, O2_ar, CO_ar, H2_ar, CH4_ar))
    print(f"\n✅ Saved habitability data to:\n{filepath}")


def find_data(run_number,ind):
    run_num = run_number
    index = ind
    run_label = f"Data_run_{run_num}_{index}"
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen

    # I am going to just look at ALL of the initial parameters
    Max_time = ET_inputs[index][0].Max_time
    Metal_sink_switch = ET_inputs[index][0].Metal_sink_switch
    Start_time = ET_inputs[index][0].Start_time
    do_solid_evo = ET_inputs[index][0].do_solid_evo
    heating_switch = ET_inputs[index][0].heating_switch
    ME = ET_inputs[index][1].ME
    Planet_sep = ET_inputs[index][1].Planet_sep
    RE = ET_inputs[index][1].RE
    Total_Fe_mol_fraction = ET_inputs[index][1].Total_Fe_mol_fraction
    albedoC = ET_inputs[index][1].albedoC
    albedoH = ET_inputs[index][1].albedoH
    pm = ET_inputs[index][1].pm
    rc = ET_inputs[index][1].rc
    Init_fluid_CO2 = ET_inputs[index][2].Init_fluid_CO2
    Init_fluid_H2O = ET_inputs[index][2].Init_fluid_H2O
    Init_fluid_O = ET_inputs[index][2].Init_fluid_O
    Init_solid_CO2 = ET_inputs[index][2].Init_solid_CO2
    Init_solid_FeO = ET_inputs[index][2].Init_solid_FeO
    Init_solid_FeO1_5 = ET_inputs[index][2].Init_solid_FeO1_5
    Init_solid_H2O = ET_inputs[index][2].Init_solid_H2O
    Init_solid_O = ET_inputs[index][2].Init_solid_O
    step0 = ET_inputs[index][3].step0
    step1 = ET_inputs[index][3].step1
    step2 = ET_inputs[index][3].step2
    step3 = ET_inputs[index][3].step3
    step4 = ET_inputs[index][3].step4
    tfin0 = ET_inputs[index][3].tfin0
    tfin1 = ET_inputs[index][3].tfin1
    tfin2 = ET_inputs[index][3].tfin2
    tfin3 = ET_inputs[index][3].tfin3
    tfin4 = ET_inputs[index][3].tfin4
    total_steps = ET_inputs[index][3].total_steps
    Stellar_Mass = ET_inputs[index][4].Stellar_Mass
    beta0 = ET_inputs[index][4].beta0
    epsilon = ET_inputs[index][4].epsilon
    fsat = ET_inputs[index][4].fsat
    tsat_XUV = ET_inputs[index][4].tsat_XUV
    ThermoTemp = ET_inputs[index][5].ThermoTemp
    Tstrat = ET_inputs[index][5].Tstrat
    esc_a = ET_inputs[index][5].esc_a
    esc_b = ET_inputs[index][5].esc_b
    esc_c = ET_inputs[index][5].esc_c
    esc_d = ET_inputs[index][5].esc_d
    esc_e = ET_inputs[index][5].esc_e
    esc_f = ET_inputs[index][5].esc_f
    interiora = ET_inputs[index][5].interiora
    interiore = ET_inputs[index][5].interiore


    ### Check original number of runs
    #print("number of runs in ET_outputs: ", np.shape(ET_outputs)[0])
    
    time_ar = []
    tsurf_ar = []
    OLR_ar = []
    ASR_ar = []
    water_ar = []
    CO2_ar = []
    CO_ar = []
    H2O_ar = []
    H2_ar = []
    O2_ar = []
    CH4_ar = []
    water_yn = []

    index = ind
    fmt = ET_outputs[index].fmt
    total_time = ET_outputs[index].total_time
    total_y = ET_outputs[index].total_y
    if 2>1:
        time = np.copy(total_time)
        y_out = np.copy(total_y)
    else:
        y_out = total_y[:,0:fmt]
        time = total_time[0:fmt]

    time = (time/(365*24*60*60)-3e7)
    MO_solid = ((ET_outputs[index].total_time[ET_outputs[index].fmt])/(365*24*60*60))-3e7
    #print("y_out shape:", y_out.shape)
    #print("time shape:", time.shape)

    water = y_out[25,:] - y_out[24,:]/1e5 #bar

    for i in range(0, np.shape(ET_outputs)[0]):
         
        try:    

            if (time[i] > 0 and time[i] < 5e9):
                time_ar.append(time[i]/1e6)
                tsurf_ar.append(y_out[8,i])
                OLR_ar.append(y_out[9,i])
                ASR_ar.append(y_out[10,i])
                water_ar.append(water[i])
                CO2_ar.append(y_out[27,i])
                CO_ar.append(y_out[28,i])
                H2O_ar.append(y_out[25,i])
                H2_ar.append(y_out[26,i])
                O2_ar.append(y_out[22,i]/1e5)
                CH4_ar.append(y_out[29,i])

                if(water[i]>0.1):
                    water_tf = 1
                else: 
                    water_tf = 0
                
                water_yn.append(water_tf)
            
        except:
            pass

    if (max(water_yn)==1):
        hab = 1
    else:
        hab = 0

    # === Metadata block ===
    metadata = [
        ["# Monte Carlo Run", "Index", "AlbedoH", "Habitable (T/F)", "MO Solidification (yr)", "AlbedoC", "Init_fluid_H2O", "Init_fluid_CO2", "Init_fluid_O", 
         "beta0", "epsilon", "fsat", "tsat_XUV", "ThermoTemp", "Tstrat", "Init_solid_H2O", "Init_solid_CO2", 
         "Init_solid O", "Init_solid_FeO", "Init_solid_FeO1_5", "Total_Fe_mol_fraction", "ME", "RE", "Planet_sep", 
         "Max_time", "Metal_sink_switch", "Start_time", "do_solid_evo", "heating_switch", "pm", "rc", "Stellar_Mass", 
         "step0", "step1", "step2", "step3", "step4", "tfin0", "tfin1", "tfin2", "tfin3", "tfin4", "total_steps", 
         "esc_a", "esc_b", "esc_c", "esc_d", "esc_e", "esc_f", "interiora", "interiore"],
        [run_num, index, albedoH, hab, MO_solid, albedoC, Init_fluid_H2O, Init_fluid_CO2, Init_fluid_O, 
         beta0, epsilon, fsat, tsat_XUV, ThermoTemp, Tstrat, Init_solid_H2O, Init_solid_CO2, Init_solid_O, 
         Init_solid_FeO, Init_solid_FeO1_5, Total_Fe_mol_fraction, ME, RE, Planet_sep, 
         Max_time, Metal_sink_switch, Start_time, do_solid_evo, heating_switch, pm, rc, Stellar_Mass, 
         step0, step1, step2, step3, step4, tfin0, tfin1, tfin2, tfin3, tfin4, total_steps, 
         esc_a, esc_b, esc_c, esc_d, esc_e, esc_f, interiora, interiore],
    ]

    # === Create output directory and filename ===
    output_folder = "Data_CSVs"
    os.makedirs(output_folder, exist_ok=True)
    filename = f"{run_label}.csv"
    filepath = os.path.join(output_folder, filename)

    # === Save to CSV with metadata ===
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)

        # Write metadata rows
        writer.writerows(metadata)

        # Optional blank line between metadata and data
        writer.writerow([])

        writer.writerow(["Time (yr)", "Tsurf (K)", "OLR (W/m^2)", "ASR (W/m^2)", "Water (bar)", "CO2 (bar)", "H2O (bar)", "O2 (bar)", "CO (bar)", "H2 (bar)", "CH4 (bar)","Habitability T/F"])
        writer.writerows(zip(time_ar, tsurf_ar, OLR_ar, ASR_ar, water_ar, CO2_ar, H2O_ar, O2_ar, CO_ar, H2_ar, CH4_ar,water_yn))
    print(f"\n✅ Saved data to:\n{filepath}")

def find_CHILI_protocol_data(run_number,ind):
    run_num = run_number
    index = ind
    run_label = f"Data_run_{run_num}_{index}"
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen

    time_ar = []
    tsurf_ar = []
    pH2O_ar = []
    melt_vol_frac_ar = []

    index = ind
    fmt = ET_outputs[index].fmt
    total_time = ET_outputs[index].total_time
    total_y = ET_outputs[index].total_y
    if 2>1:
        time = np.copy(total_time)
        y_out = np.copy(total_y)
    else:
        y_out = total_y[:,0:fmt]
        time = total_time[0:fmt]
    start_time = ET_inputs[index][0].Start_time #in yrs i am pretty sure
    time = ((time/(365*24*60*60))-start_time)
    MO_solid = ((ET_outputs[index].total_time[ET_outputs[index].fmt])/(365*24*60*60))-start_time
    #print("y_out shape:", y_out.shape)
    #print("time shape:", time.shape)

    for i in range(min(y_out.shape[1],len(time))):

        try:    
            if (time[i] > 0 and time[i] <= MO_solid):
                time_ar.append(time[i])
                tsurf_ar.append(y_out[8,i])
                pH2O_ar.append(y_out[25,i])
                melt_vol_frac_ar.append(y_out[14,i])
            
        except:
            pass

    # === Create output directory and filename ===
    output_folder = "CHILI_CSVs"
    os.makedirs(output_folder, exist_ok=True)
    filename = f"{run_label}.csv"
    filepath = os.path.join(output_folder, filename)

    # === Save to CSV with metadata ===
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time (yr)", "Tsurf (K)", "pH2O (bar)", "phi (vol_frac)"])
        writer.writerows(zip(time_ar, tsurf_ar, pH2O_ar, melt_vol_frac_ar))
    print(f"\n✅ Saved data to:\n{filepath}")

def find_CHILI_data(run_number,ind):
    run_num = run_number
    index = ind
    run_label = f"Data_run_{run_num}_{index}"
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen

    time_ar = []
    tsurf_ar = []
    Tp_ar = []
    melt_vol_frac_ar = []
    massC_solid_ar = []
    massC_melt_ar = []
    massC_atm_ar = []
    massH_solid_ar = []
    massH_melt_ar = []
    massH_atm_ar = []
    massO_atm_ar = []
    pCO2_ar = []
    pH2O_ar = []


    index = ind
    fmt = ET_outputs[index].fmt
    total_time = ET_outputs[index].total_time[0:fmt]
    total_y = ET_outputs[index].total_y[:,0:fmt]
    if 2>1:
        time = np.copy(total_time)
        y_out = np.copy(total_y)
    else:
        y_out = total_y[:,0:fmt]
        time = total_time[0:fmt]
    start_time = ET_inputs[index][0].Start_time #in yrs i am pretty sure
    time = ((time/(365*24*60*60))-start_time)
    MO_solid = ((ET_outputs[index].total_time[ET_outputs[index].fmt])/(365*24*60*60))-start_time
    #print("y_out shape:", y_out.shape)
    #print("time shape:", time.shape)

    for i in range(0, np.shape(ET_outputs)[0]):
        try:    
            time_ar.append(time[i])
            tsurf_ar.append(y_out[8,i])
            Tp
            pH2O_ar.append(y_out[25,i])
            melt_vol_frac_ar.append(y_out[14,i])
            
        except:
            pass

    # === Create output directory and filename ===
    output_folder = "CHILI_CSVs"
    os.makedirs(output_folder, exist_ok=True)
    filename = f"{run_label}.csv"
    filepath = os.path.join(output_folder, filename)

    # === Save to CSV with metadata ===
    with open(filepath, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["time (yr)", "Tsurf (K)", "pH2O (bar)", "phi (vol_frac)"])
        writer.writerows(zip(time_ar, tsurf_ar, pH2O_ar, melt_vol_frac_ar))
    print(f"\n✅ Saved data to:\n{filepath}")


def find_final_data(run_numbers):


    def get_run_number(filename):
        match = re.search(r"run(\d+)", filename)
        return int(match.group(1)) if match else -1


    # === Locate files
    output_files_all = sorted(glob.glob("simulation_results/Model_outputs_run*.npy"))
    input_files_all  = sorted(glob.glob("simulation_results/Model_inputs_run*.npy"))


    # === Filter files by run number
    filtered_outputs = [f for f in output_files_all if get_run_number(f) in run_numbers]
    filtered_inputs  = [f for f in input_files_all  if get_run_number(f) in run_numbers]


    if not filtered_outputs or not filtered_inputs:
        print("❌ No matching files found for specified run numbers.")
        return


    # === Load all output and input data
    ET_outputs = []
    ET_inputs = []
    for out_f, in_f in zip(filtered_outputs, filtered_inputs):
        ET_outputs.extend(np.load(out_f, allow_pickle=True))
        ET_inputs.extend(np.load(in_f, allow_pickle=True))


    if len(ET_outputs) == 0 or len(ET_inputs) == 0:
        print("❌ Loaded arrays are empty.")
        return

    
    ET_outputs = np.array(ET_outputs, dtype=object)
    ET_inputs  = np.array(ET_inputs, dtype=object)
    indices = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try:
            final_CO2 = ET_outputs[i].total_y[27,-1]
            if final_CO2 is not None and not np.isnan(final_CO2):
                indices.append(i)
        except: 
            pass

    # === Initialize data lists
    data_rows = []


    for ind in indices:
        try:
            row = {}
            row["Biotic Y/N"] = "N"
            row["fCO2"]  = ET_outputs[ind].total_y[27, -1]
            row["fCO"]   = ET_outputs[ind].total_y[28, -1]
            row["fCH4"]  = ET_outputs[ind].total_y[29, -1]
            row["fH2"]   = ET_outputs[ind].total_y[26, -1]
            row["fO2"]   = ET_outputs[ind].total_y[22, -1] / 1e5
            row["fH2O"]  = ET_outputs[ind].total_y[24, -1] / 1e5
            row["fN2"]   = np.random.uniform(0.1, 10)
            row["Pressure (bar)"] = (
                row["fCO2"] + row["fCO"] + row["fCH4"] + row["fH2"] +
                row["fO2"] + row["fH2O"] + row["fN2"]
            )
            row["Stellar Mass"] = ET_inputs[ind][4].Stellar_Mass
            row["Temp (K)"] = ET_outputs[ind].total_y[8, -1]
        except Exception as e:
            row = {
                "Biotic Y/N": "N",
                "fCO2": np.nan, "fCO": np.nan, "fCH4": np.nan, "fH2": np.nan,
                "fO2": np.nan, "fN2": np.nan, "fH2O": np.nan,
                "Pressure (bar)": np.nan,
                "Stellar Mass": np.nan,
                "Temp (K)": np.nan
            }
        data_rows.append(row)


    # === Convert to DataFrame
    df = pd.DataFrame(data_rows)


    # === Save to CSV
    output_dir = "final_atmospheres"
    os.makedirs(output_dir, exist_ok=True)
    run_label = f"Data_run_{run_numbers}_final_atmospheres"
    out_path = os.path.join(output_dir, f"{run_label}.csv")


    df.to_csv(out_path, index=False)
    print(f"\n✅ Saved CSV with {len(df)} rows to:\n{out_path}")


    return df

def Compare_Atmos_TE(run_numbers):
    EO = 1.57e20  # one Earth-Ocean mass of hydrogen
    rv = 6.051e6  # planetary radius in meters


    # Helper function to extract run number
    def get_run_number(filename):
        match = re.search(r"run(\d+)", filename)
        return int(match.group(1)) if match else -1


    # Find all relevant files
    output_files_all = sorted(glob.glob("simulation_results/Model_outputs_run*.npy"))
    input_files_all = sorted(glob.glob("simulation_results/Model_inputs_run*.npy"))


    # Filter files by specified run numbers
    filtered_outputs = [f for f in output_files_all if get_run_number(f) in run_numbers]
    filtered_inputs  = [f for f in input_files_all if get_run_number(f) in run_numbers]


    # Load and combine data
    ET_outputs = []
    ET_inputs = []
    for out_f, in_f in zip(filtered_outputs, filtered_inputs):
        ET_outputs.extend(np.load(out_f, allow_pickle=True))
        ET_inputs.extend(np.load(in_f, allow_pickle=True))
    ET_outputs = np.array(ET_outputs, dtype=object)
    ET_inputs = np.array(ET_inputs, dtype=object)

    conv_indices, conv_inputs, conv_outputs = [], [], []
    ds_indices, ds_inputs, ds_outputs = [], [], []
    hab_indices, hab_inputs, hab_outputs = [], [], []


    for i in range(len(ET_outputs)):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]
            CO = ET_outputs[i].total_y[28, -1]
            H2 = ET_outputs[i].total_y[26, -1]
            CH4 = ET_outputs[i].total_y[29, -1]
            H2O = ET_outputs[i].total_y[24, -1] / 1e5
            O2 = ET_outputs[i].total_y[22, -1] / 1e5
            initO2 = ET_inputs[i][2].Init_fluid_O
            Surf_T = ET_outputs[i].total_y[8, -1]
            total_H2O = ET_outputs[i].total_y[25, -1]
            final_water = ET_outputs[i].total_y[25, -1]
            water = ET_outputs[i].total_y[25, :] - ET_outputs[i].total_y[24, :] / 1e5
            mol_C_total = ET_outputs[i].total_y[18, -1] + ET_outputs[i].total_y[19, -1] + \
                          ET_outputs[i].total_y[20, -1] + ET_outputs[i].total_y[13, -1] / 0.012
            mass_C_total = mol_C_total * 0.044
            pres_C_total = (8.87 * mass_C_total / (4 * np.pi * rv ** 2)) / 1e5
            initC = ET_inputs[i][2].Init_fluid_CO2 + ET_inputs[i][2].Init_solid_CO2
            fmt = ET_outputs[i].fmt
            total_time = ET_outputs[i].total_time
            solid_time = total_time[fmt:]/(365*24*60*60)-3e7
            rs = ET_outputs[i].redox_state_solid

            if rs is not None and np.isfinite(rs).any():
                conv_indices.append(i)
                conv_inputs.append(ET_inputs[i])
                conv_outputs.append(ET_outputs[i])

            if (
                H2 < 1e-5 and CH4 < 1e-5 and CO < 10 and CO2 < 300 and O2 < 30 and H2O < 0.01
                and final_water < 25 and pres_C_total > 40
            ):
                ds_indices.append(i)
                ds_inputs.append(ET_inputs[i])
                ds_outputs.append(ET_outputs[i])

            if (
                H2 < 1e-5 and CH4 < 1e-5 and CO < 10 and CO2 < 300 and O2 < 30 and H2O < 0.01
                and final_water < 25 and pres_C_total > 40 and max(water) > 1e-10
            ):
                hab_indices.append(i)
                hab_inputs.append(ET_inputs[i])
                hab_outputs.append(ET_outputs[i])
        except Exception as e:
            continue


    # === Plotting ===
    plt.figure()
    #plt.suptitle("Atmospheric Evolution", fontsize=30)

    #SUBPLOT 1 - H2O total
    plt.subplot(2,4,1)
    '''for i in range (len(conv_indices)):
        label = 'All runs' if i == 0 else None
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[25,:], color='tab:blue', alpha=0.7, label=label)
        plt.ylabel('Pressure H$_2$O (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    for i in range(len(ds_indices)):
        label = 'Model runs that recover modern Venus' if i == 0 else None
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[25,:], color='black', label=label)
        plt.ylabel('Pressure H$_2$O (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        label = 'Transiently habitable model runs that\nrecover modern Venus' if i == 0 else None
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[25,:], alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure H$_2$O (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    #SUBPLOT 2 - H2
    plt.subplot(2,4,2)
    '''for i in range (len(conv_indices)):
        label = 'All runs' if i == 0 else None
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[26,:], color='tab:orange', alpha=0.7, label=label)
        plt.ylabel('Pressure H$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''
    
    for i in range(len(ds_indices)):
        label = 'Model runs that recover modern Venus' if i == 0 else None
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[26,:], color='black', label=label)
        plt.ylabel('Pressure H$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        label = 'Transiently habitable model runs that\nrecover modern Venus' if i == 0 else None
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[26,:], alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure H$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])
        '''
    
    #SUBPLOT 3 - CO2
    plt.subplot(2,4,3)
    '''for i in range (len(conv_indices)):
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[27,:], color='tab:green', alpha=0.7, label=label)
        plt.ylabel('Pressure CO$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''
    
    for i in range(len(ds_indices)):
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[27,:], color='black', label=label)
        plt.ylabel('Pressure CO$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[27,:], alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure CO$_2$ (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])
        '''

    #SUBPLOT 4 - CO
    plt.subplot(2,4,4)
    '''for i in range (len(conv_indices)):
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[28,:], color='tab:red', alpha=0.7, label=label)
        plt.ylabel('Pressure CO (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    for i in range(len(ds_indices)):
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[28,:], color='black', label=label)
        plt.ylabel('Pressure CO (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[28,:], alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure CO (bar)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    #SUBPLOT 5 - CH4
    plt.subplot(2,4,5)
    '''for i in range (len(conv_indices)):
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[29,:], color='tab:purple', alpha=0.7, label=label)
        plt.ylabel('Pressure CH$_4$ (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    for i in range(len(ds_indices)):
        label = 'Model runs that recover modern Venus' if i == 0 else None
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[29,:], color='black', label=label)
        plt.ylabel('Pressure CH$_4$ (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        label = 'Transiently habitable model runs that\nrecover modern Venus' if i == 0 else None
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[29,:], alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure CH$_4$ (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    #SUBPLOT 6 - O2
    plt.subplot(2,4,6)
    '''for i in range (len(conv_indices)):
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[22,:]/1e5, color='tab:brown', alpha=0.7, label=label)
        plt.ylabel('Pressure O$_2$ (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    for i in range(len(ds_indices)):
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[22,:]/1e5, color='black', label=label)
        plt.ylabel('Pressure O$_2$ (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        label = 'Transiently habitable model runs that\nrecover modern Venus' if i == 0 else None
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[22,:]/1e5, alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure O$_2$ (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    #SUBPLOT 7 - H2O ATMOS
    plt.subplot(2,4,7)
    '''for i in range (len(conv_indices)):
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[24,:]/1e5, color='tab:cyan', alpha=0.7, label=label)
        plt.ylabel('Pressure atmos H$_2$O (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    for i in range(len(ds_indices)):
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[24,:]/1e5, color='black', label=label)
        plt.ylabel('Pressure atmos H$_2$O (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[24,:]/1e5, alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure atmos H$_2$O (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    #SUBPLOT 8 - H2O WATER
    plt.subplot(2,4,8)
    '''for i in range (len(conv_indices)):
        out = conv_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[25,:] - out.total_y[24,:]/1e5, color='blue', alpha=0.1, label=label)
        plt.ylabel('Pressure liquid H$_2$O (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    for i in range(len(ds_indices)):
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[25,:] - out.total_y[24,:]/1e5, color='black', label=label)
        plt.ylabel('Pressure liquid H$_2$O (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])

    '''for i in range(len(hab_indices)):
        out = hab_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.loglog(total_time_plot, out.total_y[25,:] - out.total_y[24,:]/1e5, alpha=1, color='blue', lw=2, label=label)
        plt.ylabel('Pressure liquid H$_2$O (bar)')
        plt.xlabel('Time (yrs)')
        plt.xlim([1.0,np.max(solid_time)])
        plt.ylim([1e-6,5.1*np.max(out.total_y[25:29,:])])'''

    #plt.xlim([1.0, 5e9])
    #plt.ylim(-6, 6)
    #plt.ylabel('Oxygen fugacity of solid mantle ($\Delta$FMQ)', fontsize=23)
    #plt.xlabel('Time (yrs)', fontsize=25)
    #plt.xticks(fontsize=15)
    #plt.yticks(fontsize=15)
    #plt.legend(loc='upper left', fontsize=18)
    plt.subplots_adjust(
        left = 0.08,        #space from left edge
        right = 0.97,       #space from right
        top = 0.95,         #space from top
        bottom = 0.08,      #space from bottom
        wspace = 0.3,       #width between subplots
        hspace = 0.3        #height between subplots
    )
    plt.show()

def Compare_Redox_TE(run_numbers):
    EO = 1.57e20  # one Earth-Ocean mass of hydrogen
    rv = 6.051e6  # planetary radius in meters


    # Helper function to extract run number
    def get_run_number(filename):
        match = re.search(r"run(\d+)", filename)
        return int(match.group(1)) if match else -1


    # Find all relevant files
    output_files_all = sorted(glob.glob("simulation_results/Model_outputs_run*.npy"))
    input_files_all = sorted(glob.glob("simulation_results/Model_inputs_run*.npy"))


    # Filter files by specified run numbers
    filtered_outputs = [f for f in output_files_all if get_run_number(f) in run_numbers]
    filtered_inputs  = [f for f in input_files_all if get_run_number(f) in run_numbers]


    # Load and combine data
    ET_outputs = []
    ET_inputs = []
    for out_f, in_f in zip(filtered_outputs, filtered_inputs):
        ET_outputs.extend(np.load(out_f, allow_pickle=True))
        ET_inputs.extend(np.load(in_f, allow_pickle=True))
    ET_outputs = np.array(ET_outputs, dtype=object)
    ET_inputs = np.array(ET_inputs, dtype=object)


    ds_indices, ds_inputs, ds_outputs = [], [], []
    hab_indices, hab_inputs, hab_outputs = [], [], []


    for i in range(len(ET_outputs)):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]
            CO = ET_outputs[i].total_y[28, -1]
            H2 = ET_outputs[i].total_y[26, -1]
            CH4 = ET_outputs[i].total_y[29, -1]
            H2O = ET_outputs[i].total_y[24, -1] / 1e5
            O2 = ET_outputs[i].total_y[22, -1] / 1e5
            initO2 = ET_inputs[i][2].Init_fluid_O
            Surf_T = ET_outputs[i].total_y[8, -1]
            total_H2O = ET_outputs[i].total_y[25, -1]
            final_water = ET_outputs[i].total_y[25, -1]
            water = ET_outputs[i].total_y[25, :] - ET_outputs[i].total_y[24, :] / 1e5
            mol_C_total = ET_outputs[i].total_y[18, -1] + ET_outputs[i].total_y[19, -1] + \
                          ET_outputs[i].total_y[20, -1] + ET_outputs[i].total_y[13, -1] / 0.012
            mass_C_total = mol_C_total * 0.044
            pres_C_total = (8.87 * mass_C_total / (4 * np.pi * rv ** 2)) / 1e5
            initC = ET_inputs[i][2].Init_fluid_CO2 + ET_inputs[i][2].Init_solid_CO2


            if (
                H2 < 1e-5 and CH4 < 1e-5 and CO < 10 and CO2 < 300 and O2 < 30 and H2O < 0.01
                and final_water < 25 and pres_C_total > 40
            ):
                ds_indices.append(i)
                ds_inputs.append(ET_inputs[i])
                ds_outputs.append(ET_outputs[i])


            if (
                H2 < 1e-5 and CH4 < 1e-5 and CO < 10 and CO2 < 300 and O2 < 30 and H2O < 0.01
                and final_water < 25 and pres_C_total > 40 and max(water) > 1e-10
            ):
                hab_indices.append(i)
                hab_inputs.append(ET_inputs[i])
                hab_outputs.append(ET_outputs[i])
        except Exception as e:
            continue


    # === Plotting ===
    plt.figure(figsize=(12, 4))
    plt.title("Redox Evolution", fontsize=30)


    for i in range(len(ds_indices)):
        label = 'Model runs that recover modern Venus' if i == 0 else None
        out = ds_outputs[i]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.semilogx(total_time_plot, out.redox_state_solid, color='black', alpha=0.15, linestyle=':', label=label)


    vivid_colors = ['tab:blue', 'maroon', 'tab:orange', 'tab:green', 'tab:red',
                    'tab:purple', 'tab:pink', 'crimson', 'indigo', 'tab:olive', 'tab:cyan']


    for i in range(len(hab_indices)):
        label = 'Transiently habitable model runs that\nrecover modern Venus' if i == 0 else None
        out = hab_outputs[i]
        color = vivid_colors[i % len(vivid_colors)]
        total_time_plot = out.total_time / (365 * 24 * 60 * 60) - 3e7
        plt.semilogx(total_time_plot, out.redox_state_solid, alpha=1, color='blue', lw=2, label=label)


    plt.xlim([1.0, 5e9])
    plt.ylim(-6, 6)
    plt.ylabel('Oxygen fugacity of solid mantle ($\Delta$FMQ)', fontsize=23)
    plt.xlabel('Time (yrs)', fontsize=25)
    plt.xticks(fontsize=15)
    plt.yticks(fontsize=15)
    plt.legend(loc='upper left', fontsize=18)
    plt.show()

def analyze_run(run_number):
    run_num = run_number
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen

    ### Check original number of runs
    print("number of runs in ET_outputs: ", np.shape(ET_outputs)[0])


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
    print('success rate = ', len(conv)/(np.shape(ET_outputs)[0]))

    ### Calculate the number of runs which condense liquid water
    oceans = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try: 
            y_out = ET_outputs[i].total_y
            water = y_out[25,:]-y_out[24,:]/1e5
            if(
                max(water) > 1e-10
            ):
                oceans.append(i)
        except:
            pass
    print('number of runs that condense water = ', len(oceans))
    #print("indices 1-10 of oceans are: ", oceans[0:9])

    ### Down-select for modern Venus values
    selected_indices = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]               # CO2
            CO =  ET_outputs[i].total_y[28, -1]               # CO
            H2 = ET_outputs[i].total_y[26,-1]                 # H2
            CH4 = ET_outputs[i].total_y[29, -1]               # CH4
            H2O = ET_outputs[i].total_y[24, -1]               # H2O total
            O2 = ET_outputs[i].total_y[22, -1]/1e5            # O2
            Surf_T = ET_outputs[i].total_y[8, -1]             #final surface temp
            water = ET_outputs[i].total_y[25, -1]  
            fmredox = ET_outputs[i].redox_state_solid[-1]
            
            if (
                H2 < 1e-5 and
                CH4 < 1e-5 and
                CO < 10 and
                CO2 < 300 and
                O2 < 30 and
                water < 0.01 
                #fmredox < -3
                #Surf_T < 500
                #H2 > 0
            ):
                selected_indices.append(i)

        except Exception as e:
            #print(f"Skipping run {i} due to error: {e}")
            pass  # skip runs that failed or have malformed output

    print("number of downselected runs = ", len(selected_indices))
    #print("indices 1-10 are: ", selected_indices[0:9])

    ### Create new arrays from the data of the down-selected indices
    selected_inputs = []
    selected_outputs = []

    for i in range(0, len(selected_indices)):
        k = selected_indices[i]
        selected_inputs.append(ET_inputs[k])
        selected_outputs.append(ET_outputs[k])

    ### Check how many of downselected cases condense water 
    ### Calculate the number of runs which condense liquid water
    dsoceans = []
    for i in range(0,len(selected_indices)):
        try: 
            y_out = selected_outputs[i].total_y
            water = y_out[25,:]-y_out[24,:]/1e5
            if(
                max(water) > 1e-10
            ):
                dsoceans.append(selected_outputs[i])
        except:
            pass

    print('number of downselected runs that condense water = ', len(dsoceans))
    ### Check that the number of downselected runs = selected inputs and outputs
    print("# downselected runs = # selected inputs = # selected outputs: ", len(selected_indices), np.shape(selected_inputs)[0],np.shape(selected_outputs)[0])

def init_plots(run_number):
    run_num = run_number
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen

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

    #################################################################
    # Analyze MC run and downselect for modern Venus final conditions
    #################################################################

    ### Calculate the number of runs which condense liquid water
    oceans = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try: 
            y_out = ET_outputs[i].total_y
            water = y_out[25,:]-y_out[24,:]/1e5
            if(
                max(water) > 1e-10
            ):
                oceans.append(ET_outputs[i])
        except:
            pass

    ### Down-select for modern Venus values
    selected_indices = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]               # CO2
            CO =  ET_outputs[i].total_y[28, -1]               # CO
            H2 = ET_outputs[i].total_y[26,-1]                 # H2
            CH4 = ET_outputs[i].total_y[29, -1]               # CH4
            H2O = ET_outputs[i].total_y[24, -1]               # H2O total
            O2 = ET_outputs[i].total_y[22, -1]/1e5            # O2
            Surf_T = ET_outputs[i].total_y[8, -1]             #final surface temp
            water = ET_outputs[i].total_y[25, -1]  
            fmredox = ET_outputs[i].redox_state_solid[-1]
            
            if (
                H2 < 1e-5 and
                CH4 < 1e-5 and
                CO < 10 and
                CO2 < 300 and
                O2 < 30 and
                water < 0.01 
                #fmredox < -3
                #Surf_T < 500
                #H2 > 0
            ):
                selected_indices.append(i)

        except Exception as e:
            pass  # skip runs that failed or have malformed output

    ### Create new arrays from the data of the down-selected indices
    selected_inputs = []
    selected_outputs = []

    for i in range(0, len(selected_indices)):
        k = selected_indices[i]
        selected_inputs.append(ET_inputs[k])
        selected_outputs.append(ET_outputs[k])

    ### Compare inital volatile compositions that produce modern Venus
    init_H_plot_full = []
    init_C_plot_full =[]
    init_O_plot_full = []
    albedoH_full = []

    init_H_plot_ds = []
    init_C_plot_ds =[]
    init_O_plot_ds = []
    albedoH_ds = []

    for i in range(0,np.shape(ET_outputs)[0]):
        init_H_plot_full.append(ET_inputs[i][2].Init_fluid_H2O)
        init_C_plot_full.append(ET_inputs[i][2].Init_fluid_CO2)
        init_O_plot_full.append(ET_inputs[i][2].Init_fluid_O)
        albedoH_full.append(ET_inputs[i][1].albedoH)

    for i in range(0,len(selected_indices)):
        init_H_plot_ds.append(selected_inputs[i][2].Init_fluid_H2O)
        init_C_plot_ds.append(selected_inputs[i][2].Init_fluid_CO2)
        init_O_plot_ds.append(selected_inputs[i][2].Init_fluid_O)
        albedoH_ds.append(selected_inputs[i][1].albedoH)


    init_H_plot_full = np.array(init_H_plot_full)
    init_C_plot_full = np.array(init_C_plot_full)
    init_O_plot_full = np.array(init_O_plot_full)
    init_H_plot_ds = np.array(init_H_plot_ds)
    init_C_plot_ds = np.array(init_C_plot_ds)
    init_O_plot_ds = np.array(init_O_plot_ds)
    
    fig_name = f"Inital_Volatiles_Run{run_num}"
    plt.figure(num=fig_name)
    plt.subplot(1,3,1)
    plt.loglog((init_H_plot_full), init_C_plot_full,'bx',alpha=0.4)
    plt.loglog((init_H_plot_ds), init_C_plot_ds,'kx')
    plt.ylabel('initial C (kg)')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,3,2)
    plt.loglog((init_H_plot_full), init_O_plot_full,'yx',alpha=0.4)
    plt.loglog((init_H_plot_ds), init_O_plot_ds,'kx')
    plt.ylabel('initial O (kg)')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,3,3)
    plt.loglog(init_C_plot_full, init_O_plot_full,'gx',alpha=0.4)
    plt.loglog((init_C_plot_ds), init_O_plot_ds,'kx')
    plt.ylabel('initial O (kg)')
    plt.xlabel('inital C (kg)')
    
    fig_name = f"Inital_Volatiles_v_Albedo_Run{run_num}"
    plt.figure(num=fig_name)
    plt.subplot(1,3,1)
    plt.semilogx((init_H_plot_full), albedoH_full,'bx',alpha=0.4)
    plt.semilogx((init_H_plot_ds), albedoH_ds,'kx')
    plt.ylabel('albedo')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,3,2)
    plt.semilogx((init_H_plot_full), albedoH_full,'yx',alpha=0.4)
    plt.semilogx((init_H_plot_ds), albedoH_ds,'kx')
    plt.ylabel('albedo')
    plt.xlabel('inital H (kg)')
    plt.subplot(1,3,3)
    plt.semilogx(init_C_plot_full, albedoH_full,'gx',alpha=0.4)
    plt.semilogx((init_C_plot_ds), albedoH_ds,'kx')
    plt.ylabel('albedo')
    plt.xlabel('inital C (kg)')

    plt.show()

def Atmos_TE_plot(run_number, index):
    run_num = run_number
    ET_outputs = np.load(f"simulation_results/Model_outputs_run{run_num}.npy",allow_pickle=True)   
    ET_inputs = np.load(f"simulation_results/Model_inputs_run{run_num}.npy",allow_pickle=True)
    EO = (1.57*10**20)  #one Earth-Ocean mass of hydrogen

    ### Find number of runs that converged 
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

    ### Calculate the number of runs which condense liquid water
    oceans = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try: 
            y_out = ET_outputs[i].total_y
            water = y_out[25,:]-y_out[24,:]/1e5
            if(
                max(water) > 1e-10
            ):
                oceans.append(i)
        except:
            pass

    ### Down-select for modern Venus values
    selected_indices = []
    for i in range(0,np.shape(ET_outputs)[0]):
        try:
            CO2 = ET_outputs[i].total_y[27, -1]               # CO2
            CO =  ET_outputs[i].total_y[28, -1]               # CO
            H2 = ET_outputs[i].total_y[26,-1]                 # H2
            CH4 = ET_outputs[i].total_y[29, -1]               # CH4
            H2O = ET_outputs[i].total_y[24, -1]               # H2O total
            O2 = ET_outputs[i].total_y[22, -1]/1e5            # O2
            Surf_T = ET_outputs[i].total_y[8, -1]             #final surface temp
            water = ET_outputs[i].total_y[25, -1]  
            fmredox = ET_outputs[i].redox_state_solid[-1]
            
            if (
                H2 < 1e-5 and
                CH4 < 1e-5 and
                CO < 10 and
                CO2 < 300 and
                O2 < 30 and
                water < 0.01 
                #fmredox < -3
                #Surf_T < 500
                #H2 > 0
            ):
                selected_indices.append(i)

        except Exception as e:
            pass  # skip runs that failed or have malformed output

    ### Create new arrays from the data of the down-selected indices
    selected_inputs = []
    selected_outputs = []

    for i in range(0, len(selected_indices)):
        k = selected_indices[i]
        selected_inputs.append(ET_inputs[k])
        selected_outputs.append(ET_outputs[k])

    ### Check how many of downselected cases condense water 
    ### Calculate the number of runs which condense liquid water
    dsoceans = []
    for i in range(0,len(selected_indices)):
        try: 
            y_out = selected_outputs[i].total_y
            water = y_out[25,:]-y_out[24,:]/1e5
            if(
                max(water) > 1e-10
            ):
                dsoceans.append(selected_outputs[i])
        except:
            pass
    
    fig_name = f"Atmosphere_TE_Run{run_num}"
    plt.figure(num=fig_name)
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

        plt.suptitle("Atmospheric Composition Time Evolution")
        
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

    plt.show()
























