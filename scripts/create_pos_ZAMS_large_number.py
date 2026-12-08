# Required environment: posydon_v2

import os
import pandas as pd
import numpy as np

import argparse


parser = argparse.ArgumentParser()

parser.add_argument("--default_directory", type=str, default='./', help="default directory. ")
parser.add_argument("--path_to_posydon", type=str, required=True, help="path to where POSYDON code is stored")
parser.add_argument("--path_to_posydon_data", type=str, required=True, help="path to where POSYDON data is stored")
parser.add_argument("--indir", type=str, default = "./", help="directory where POSYDON population lives. default: './' ")
parser.add_argument("--seed", type=int, help="Random seed, default: 42. NOTE: do not change if you want to reproduce results.", default=42)
parser.add_argument("--Z", type=str, required=True, help="Metallicity of input POSYDON data grid as a factor of Z_sun. Format e.g.: '1e+00'")
parser.add_argument("--Zsun", type=str, help="Solar metallicity. Default: 0.0142", default=0.0142)
parser.add_argument("--outdir", type=str, default='./', help="Output directory to save evolved ZAMS file")
parser.add_argument("--enforce_q", type=bool, default=False, help="DEPRICATED - keep False. Boolean on whether to enforce q_ZAMS < 1. Default: False")
parser.add_argument("--no_kicks",type=bool,default=False, help="Flag to identify if using the POSYDON runs that have supernova kicks or do not. Default=False. However, this flag should be True for main results in BPS code comp paper.")
#####

args = parser.parse_args()

defaultdir = args.default_directory
os.chdir(defaultdir)

######################
# Setting up POSYDON requirements
######################

path_to_posydon = args.path_to_posydon
path_to_posydon_data = args.path_to_posydon_data

# On local:
os.environ['PATH_TO_POSYDON']=path_to_posydon
os.environ['PATH_TO_POSYDON_DATA']=path_to_posydon_data

from posydon.popsyn.synthetic_population import Population

no_kicks = args.no_kicks
if no_kicks:
    fname_quali="_no-kicks" # Filename qualifier to denote if you do not consider SN kicks.
    print("Using no kicks population.")
else:
    fname_quali=""

######################
# Setting script arguments
######################


# Set random seed
np.random.seed(args.seed)


indir = args.indir
met = args.Z
Z_solar = args.Zsun
enforce_q = args.enforce_q
print(f"enforce_q set to {enforce_q}")
f = indir + f"{met}_Zsun_population{fname_quali}.h5" # NOTE: have to manually change the file name of POSYDON runs to make sure these files are identifiable. POSYDON defaults to "XeXX_Zsun_population.h5" no matter the run.
pop = Population(f)
print(f"Number of binaries in {met} Zsun population: {pop.number_of_systems}")
# Generating necessary other data for POSYDON populations that aren't automatically created in Evolve runs.
pop.mass_per_metallicity
try:
    pop.calculate_underlying_mass(f_bin=1.0, overwrite=True)
except:
    pass

if pop.formation_channels is None:
    pop.calculate_formation_channels(mt_history=True)

# Save ZAMS as different file for use as input into COSMIC 
output_cols = ['time_i','time_f','S1_state_i','S2_state_i','S1_mass_i','S2_mass_i', 'orbital_period_i','eccentricity_i',"metallicity"]

if enforce_q:
    print("Enforcing q_ZAMS < 1...")
    tmp_data = pop.oneline.select(columns=['S1_mass_i', 'S2_mass_i'])#, 'event_i'])
    good_idx = tmp_data.loc[tmp_data.S1_mass_i >= tmp_data.S2_mass_i].index.unique()
    s = "index == " + str(list(good_idx))
    del tmp_data

    df_pos_ZAMS = pop.oneline.select(columns = output_cols,where=s)
else:
    df_pos_ZAMS = pop.oneline.select(columns = output_cols)

df_pos_ZAMS.rename(columns={"S1_mass_i": "mass_1", "S2_mass_i": "mass_2", "time_i":"tphysf", "eccentricity_i":"ecc", "orbital_period_i":"porb",
                        "S1_state_i":"kstar_1", "S2_state_i":"kstar_2"}, inplace=True) 

max_evolution_time = df_pos_ZAMS.time_f.max() / 10**(6) # in Myr
# Make sure max_evolution_time makes sense
print(f"Is maximum evolution time either 13.7 or 13.8 Gyr? :{np.logical_or(max_evolution_time == 13700.0, max_evolution_time == 13800.0)}")


df_pos_ZAMS.drop("time_f", axis=1, inplace=True)
df_pos_ZAMS.loc[df_pos_ZAMS["kstar_1"] == 'H-rich_Core_H_burning', 'kstar_1'] = 1.0
df_pos_ZAMS.loc[df_pos_ZAMS["kstar_2"] == 'H-rich_Core_H_burning', 'kstar_2'] = 1.0
df_pos_ZAMS.loc[df_pos_ZAMS["kstar_2"] == 'massless_remnant', 'kstar_2'] = 15.0
df_pos_ZAMS = df_pos_ZAMS.loc[df_pos_ZAMS["kstar_2"] != 15] # Ignore single stars
df_pos_ZAMS = df_pos_ZAMS.loc[df_pos_ZAMS["kstar_1"] != 15] # Ignore single stars
# Add all columns POSYDON df needs
df_pos_ZAMS["mass0_1"] = df_pos_ZAMS["mass_1"]
df_pos_ZAMS["mass0_2"] = df_pos_ZAMS["mass_2"]
#print(df_POS["metallicity"])
df_pos_ZAMS["metallicity"] = df_pos_ZAMS["metallicity"] * Z_solar

df_pos_ZAMS["tphysf"] = max_evolution_time # [Myr]


add_col_heads = list(['rad_1', 'rad_2', 'lum_1', 'lum_2',
    'massc_1', 'massc_2', 'radc_1', 'radc_2', 'menv_1', 'menv_2', 'renv_1',
    'renv_2', 'omega_spin_1', 'omega_spin_2', 'B_1', 'B_2', 'bacc_1',
    'bacc_2', 'tacc_1', 'tacc_2', 'epoch_1', 'epoch_2', 'tms_1', 'tms_2',
    'bhspin_1', 'bhspin_2', 'tphys', 'binfrac'])

for col in add_col_heads:
    if col == "binfrac":
        df_pos_ZAMS[col] = np.ones_like(df_pos_ZAMS["mass_1"]) # All initial binaries are binaries -- no singles
    else:
        df_pos_ZAMS[col] = np.zeros_like(df_pos_ZAMS["mass_1"])


if enforce_q:
    print("Creating filename based on enforced_q")
    save_parsed_fn = args.outdir + f"POSYDON_ZAMS_{met}_Zsun_parsed-for-COSMIC_q-enforced{fname_quali}.h5"
else:
    save_parsed_fn = args.outdir + f"POSYDON_ZAMS_{met}_Zsun_parsed-for-COSMIC{fname_quali}.h5"
df_pos_ZAMS.to_hdf(save_parsed_fn, key = "df") 
print(f"saved file to {save_parsed_fn}")
