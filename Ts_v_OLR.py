import numpy as np
import matplotlib.pyplot as plt
from radiative_functions_6dim_CO_as_N2 import my_interp,correction
import csv
import os

# <<< UPDATE THESE EACH TIME >>>
run_label = '19.2400' # Set this for each run (MC# . individialrun -- eg 21 . 345) 
logL = -0.36 # GET THIS VALUE FROM LogL BARAFFE3.TXT for the appropriate time
AB = 0.36 # either get from run data or use the bond albedo calculated in clima for the atmosphere composition
grid = 'petitRADTRANS'
#grid = 'clima'

Planet_sep = 0.7
L = (10**logL) #*3.828e26 
ASR_new = (L/(16*3.14159*(Planet_sep*1.496e11)**2) ) #ASR flux through time (not accounting for bond albedo)
ASR_input= float((1-AB)*ASR_new)
Te_ar = (ASR_input/5.67e-8)**0.25
Te_input_escape = Te_ar*(0.5**0.25)
print("Te_input_escape 1 = ", Te_input_escape)
if Te_input_escape > 350:
    Te_input_escape = 350.0
if Te_input_escape < 150.0:
    Te_input_escape = 150.0
print("Te_input_escape 2 = ", Te_input_escape)
print("ASR = ", ASR_input)

timega = 4.0 #set the time in Ga for the appropriate Te


# === Constants ===

RE = 0.95 # for Venus
ME = 0.815 # for Venus

MEarth = 5.972e24 #Mass of Earth (kg)
G = 6.67e-11 #gravitational constant
R_earth = 6.371e6 #Earth radius (m)
g = 9.8 #Earth gravity
R_planet = RE * 6.371e6 #Planet radius (m)
Mp = ME * MEarth #Planet mass (kg)
gravity = G*Mp/(R_planet**2) # gravity (m/s2)

# <<< ENTER PRESSURES IN BAR >>>
P_CO2_bar = 2.59
P_H2O_bar = 45.7
P_O2_bar = 1e-10
P_CO_bar = 0.969
P_H2_bar = 27
P_CH4_bar = 14.6


# <<< Convert to Pa (1 bar = 1e5 Pa) for mass calculation >>>
P_CO2 = P_CO2_bar * 1e5
P_H2O = P_H2O_bar * 1e5
P_O2 = P_O2_bar * 1e5
P_CO  = P_CO_bar  * 1e5
P_H2  = P_H2_bar  * 1e5
P_CH4 = P_CH4_bar * 1e5


P_tot = P_CO2 + P_H2O + P_O2 + P_CO + P_H2 + P_CH4
m_tot = P_tot * ((4 * np.pi * (R_planet**2))/gravity)


# <<< Molar masses (kg/mol) >>>
M_CO2 = 44.01e-3
M_H2O = 18.015e-3
M_O2 = 31.999e-3
M_CO  = 28.01e-3
M_H2  = 2.016e-3
M_CH4 = 16.04e-3

#Calculate the mean molecular weight
MMW = ( P_CO2 * M_CO2 + P_H2O * M_H2O + P_O2 * M_O2 + P_CO * M_CO + P_H2 * M_CO + P_CH4 * M_CH4 ) / P_tot

#Find masses of each species
m_CO2 = m_tot * (M_CO2 / MMW) * (P_CO2/P_tot)
m_H2O = m_tot * (M_H2O / MMW) * (P_H2O/P_tot)
m_O2 = m_tot * (M_O2 / MMW) * (P_O2/P_tot)
m_CO = m_tot * (M_CO / MMW) * (P_CO/P_tot)
m_H2 = m_tot * (M_H2 / MMW) * (P_H2/P_tot)
m_CH4 = m_tot * (M_CH4 / MMW) * (P_CH4/P_tot)

#Find the mols of each species
mol_CO2 = m_CO2/M_CO2
mol_H2O = m_H2O/M_H2O
mol_O2 = m_O2/M_O2
mol_CO = m_CO/M_CO
mol_H2 = m_H2/M_H2
mol_CH4 = m_CH4/M_CH4

#print(f"Masses at T = {T_ref} K")
print(f"CO₂: {m_CO2:.4e} kg")
print(f"H₂O: {m_H2O:.4e} kg")
print(f"O₂: {m_O2:.4e} kg")
print(f"CO : {m_CO :.4e} kg")
print(f"H₂ : {m_H2 :.4e} kg")
print(f"CH4: {m_CH4:.4e} kg")

# === Compute OLR using my_interp with pressures in bar ===
Tsurf_values = np.arange(275, 1001, 25)
OLR_values_my_interp = []
OLR_values_my_interp_mol = []
OLR_values_correction = []
OLR_values_correction_mol = []

for T in Tsurf_values:
    OLR_mi = my_interp(T, Te_ar, m_H2O, m_CO2, m_CO, m_H2)
    #OLR_MI = my_interp(T, Te_ar, mol_H2O, mol_CO2, mol_CO, mol_H2)
    OLR_values_my_interp.append(OLR_mi)
    #OLR_values_my_interp_mol.append(OLR_MI)

for T in Tsurf_values:
    #correction(Tsurf,Te,PH2O,PCO2,PCO,PH2,rp,g,CO3,PN2,MMW,PO2)
    #Last 6 values are hard coded in Simple_Climate_test.py
    OLR_c = correction(T, Te_ar, m_H2O, m_CO2, m_CO, m_H2, 6371000.0,9.8,5e-5,1e18,0.028,1e-6 )
    #OLR_C = correction(T, Te_ar, mol_H2O, mol_CO2, mol_CO, mol_H2, 6371000.0,9.8,5e-5,1e18,0.028,1e-6 )
    OLR_c = OLR_c[0]
    #OLR_C = OLR_C[0]
    OLR_values_correction.append(OLR_c)
    #OLR_values_correction_mol.append(OLR_C)


OLR_values_my_interp = np.array(OLR_values_my_interp)
OLR_values_correction = np.array(OLR_values_correction)
#OLR_values_my_interp_mol = np.array(OLR_values_my_interp_mol)
#OLR_values_correction_mol = np.array(OLR_values_correction_mol)


# === Create output directory and filename ===
output_folder = "Climate_CSVs"
os.makedirs(output_folder, exist_ok=True)
filename = f"{run_label}.csv"
filepath = os.path.join(output_folder, filename)

# === Metadata block ===
metadata = [
    "# Climate simulation results",
    f"# grid =  {grid}",
    f"# albedo = {AB}",
    f"# LogL = {logL}",
    f"# p_CO2  = {P_CO2_bar:.2f} bar, mass = {m_CO2:.3e} kg, moles = {mol_CO2:.3e} mol",
    f"# p_H2O  = {P_H2O_bar:.2f} bar, mass = {m_H2O:.3e} kg, moles = {mol_H2O:.3e} mol",
    f"# p_O2  = {P_O2_bar:.2f} bar, mass = {m_O2:.3e} kg, moles = {mol_O2:.3e} mol",
    f"# p_CO   = {P_CO_bar :.2f} bar, mass = {m_CO :.3e} kg, moles = {mol_CO:.3e} mol",
    f"# p_H2   = {P_H2_bar :.2f} bar, mass = {m_H2 :.3e} kg, moles = {mol_H2:.3e} mol",
    f"# p_CH4  = {P_CH4_bar:.2f} bar, mass = {m_CH4:.3e} kg, moles = {mol_H2:.3e} mol",
    f"# Te_input_escape     = {Te_input_escape} K",
    #["CO2 mols", "H2O mols", ]
]

# === Save to CSV with metadata ===
with open(filepath, "w", newline="") as f:
    for line in metadata:
        f.write(line + "\n")
    writer = csv.writer(f)
    writer.writerow(["Tsurf (K)", "OLR my_interp (W/m^2)", "OLR correction (W/m^2)"])
    writer.writerows(zip(Tsurf_values, OLR_values_my_interp, OLR_values_correction))
print(f"\n✅ Saved climate output to:\n{filepath}")

# === Plot ===

plt.figure(figsize=(8, 5))
plt.plot(Tsurf_values, OLR_values_my_interp, 'b-o', label="OLR my_interp")
#plt.plot(Tsurf_values, OLR_values_my_interp_mol, 'g-o', label="OLR my_interp_mol")
plt.plot(Tsurf_values, OLR_values_correction, 'r-o', alpha = 0.5, label="OLR correction")
#plt.plot(Tsurf_values, OLR_values_correction_mol, 'y-o', alpha = 0.5, label="OLR correction_mol")

#plt.plot(751, 472, 'g-o', label="by inspection")
#plt.plot(446, 296, 'g-o', label="by inspection")
#plt.plot(445, 293, 'g-o', label="by inspection")
plt.xlabel("Surface Temperature (K)")
plt.ylabel("OLR (W/m²)")
plt.title("OLR vs. Tsurf with Atmospheric Composition")
plt.grid(True)
plt.legend()
plt.tight_layout()

plt.show()

