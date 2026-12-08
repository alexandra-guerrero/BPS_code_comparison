# environment: cosmic_410
import cosmic
print(cosmic.__version__) # Checking that the correct version of COSMIC is loaded. BPS code comp paper uses COSMICv4.1.0

from cosmic.evolve import Evolve
from cosmic.sample.initialbinarytable import InitialBinaryTable
import pandas as pd
import argparse
import numpy as np
from tqdm import tqdm
import os



parser = argparse.ArgumentParser()

parser.add_argument("--default_directory", type=str, default='./', help="default directory. ")

parser.add_argument("--code", type=str, required=True, help="REQUIRED: need the name of the code to use. Options: 'COSMIC' or 'METISSE' ")
parser.add_argument("--pos_df_indir", type=str,required=True,  help="Directory where Initial binary table taken from initial binaries created with POSYDONv2 , pre-parsed to create correct column names taken by COSMIC, is located")
#parser.add_argument("--seed", type=int, help="Random seed, default: 42", default=42) # DO NOT CHANGE IF WANT TO REPRODUCE RESULTS.
parser.add_argument("--nproc", type=int, help="Number of processors used to parallelize computation, default: 4", default=4)
parser.add_argument("--outdir", type=str, default='./cosmic_data/', help="Output directory to save evolved COSMIC binaries")
parser.add_argument("--Z", type=str, required=True, help="Metallicity, in units of solar metallicity. Options: '1e+00' , '1e-01', '1e-02'. ")
parser.add_argument("--met_tracks_indir", type=str, help="Directory where METISSE eep files are located - Required if code='METISSE' ")
parser.add_argument("--met_he_tracks_indir", type=str, help="Directory where METISSE He track eep files are located  - Required if code='METISSE' ")
parser.add_argument("--enforce_q", type=bool, default=False, help="DEPRICATED - keep False. Boolean on whether to enforce q_ZAMS < 1. Default: False")
parser.add_argument("--single_stars",type=bool, default=False, help="Flag to call if you want to run single stars instead of binaries")
parser.add_argument("--fine_timestep_singles",type=bool,default=False, help="Flag to add a fine timestep into bcm dictionary (for single stars only! Fine timesteps for binaries will require a lot of memory)")
parser.add_argument("--fine_timestep_binaries",type=bool,default=False, help="Flag to add a fine timestep into bcm dictionary (for binary stars)")
parser.add_argument("--no_kicks",type=bool,default=False, help="Flag to define whether to ignore supernova kicks. Default: False. Note: main results in BPS comp paper sets this to True.")

#####

args = parser.parse_args()

defaultdir = args.default_directory
os.chdir(defaultdir)

######################
# Setting script arguments
######################

codename = args.code
no_kicks = args.no_kicks

if codename == "METISSE":
    try:
        met_tracks_indir = args.met_tracks_indir
        met_he_tracks_indir = args.met_he_tracks_indir
    except:
        print("Need to define METISSE MESA track paths if code='METISSE'.")

enforce_q = args.enforce_q
seed = 42 #args.seed -- hard-coding to be consistent between METISSE and COSMIC runs. Do not change.
nproc = args.nproc
Z = args.Z
print(Z)

single_stars = args.single_stars
fine_timestep_singles = args.fine_timestep_singles
fine_timestep_binaries = args.fine_timestep_binaries


met_solar = float(Z)
Z_solar = 0.0142 # Value of solar metallicity -- Fixed to be consistent across METISSE, COSMIC, and POSYDON
metallicity = met_solar*Z_solar # Metallicity in absolute units
print(f"Absolute metallicity of initial binaries: {metallicity:.3e}")

outdir = args.outdir


if codename == "COSMIC":
    BSEDict = {'xi': 0., 'bhflag': 1, 'neta': 0.5, 'windflag': 3, 'wdflag': 1, 'alpha1': [1.0,1.0], 'pts1': 0.001, 
            'pts3': 0.02, 'pts2': 0.01, 'epsnov': 0.001, 'hewind': 0.5, 'ck': 1000, 'bwind': 0.0, 'lambdaf':0,
                'mxns': 2.5, 'beta': -1.0, 'tflag': 1, 'acc2': 1.5, 'grflag' : 1, 'remnantflag': 4, 'ceflag': 0, 'eddfac': 1.0, 
                'ifflag': 0, 'bconst': 3000, 'sigma': 265.0, 'gamma': -2.0, 'pisn': -4,
                'natal_kick_array' :[[-100.0,-100.0,-100.0,-100.0,0],[-100.0,-100.0,-100.0,-100.0,0.0]], 
                    'bhsigmafrac' : 1.0, 'polar_kick_angle' : 90, 'qcrit_array' : [0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0], 
                    'cekickflag' : 2, 'cehestarflag' : 0, 'cemergeflag' : 0, 'ecsn' : 2.95, 'ecsn_mlow' : 2.60, 'aic' : 1, 'ussn' : 0, 'sigmadiv' :-20.0,
                    'qcflag' : 1, 'eddlimflag' : 0, 
                    'fprimc_array' : [2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0], 
                    'bhspinflag' : 0, 'bhspinmag' : 0.0, 'rejuv_fac' : 1.0, 'rejuvflag' : 0, 'htpmb' : 1, 'ST_cr' : 1, 'ST_tide' : 1, 
                    'bdecayfac' : 1, 'rembar_massloss' : 0.5, 'kickflag' : 1, 'zsun' : Z_solar, 'bhms_coll_flag' : 0, 'don_lim' : -1,
                    'maltsev_mode': 0, 'maltsev_fallback': 0.5, 'maltsev_pf_prob': 0.1, 'fryer_fmix': 1.0, 'fryer_mcrit_nsbh': 5.75, 'mm_mu_ns': 400.0, 'mm_mu_bh': 200.0,  
                    'acc_lim' : [-1,-1], 'rtmsflag' : 0, 'wd_mass_lim': 1, 'LBV_flag':2, 'ppi_co_shift':0.0, 'ppi_extra_ml': 0.0, 'fryer_mass_limit': 1, 'smt_periastron_check': 0}
elif codename == "METISSE":
    BSEDict = {'xi': 0., 'bhflag': 1, 'neta': 0.5, 'windflag': 3, 'wdflag': 1, 'alpha1': [1.0,1.0], 'pts1': 0.001, 
           'pts3': 0.02, 'pts2': 0.01, 'epsnov': 0.001, 'hewind': 0.5, 'ck': 1000, 'bwind': 0.0, 'lambdaf':1,
             'mxns': 2.5, 'beta': -1.0, 'tflag': 1, 'acc2': 1.5, 'grflag' : 1, 'remnantflag': 4, 'ceflag': 0, 'eddfac': 1.0, 
             'ifflag': 0, 'bconst': 3000, 'sigma': 265.0, 'gamma': -2.0, 'pisn': -4,
               'natal_kick_array' : [[-100.0,-100.0,-100.0,-100.0,0],[-100.0,-100.0,-100.0,-100.0,0.0]],
                 'bhsigmafrac' : 1.0, 'polar_kick_angle' : 90, 'qcrit_array' : [0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0], 
                 'cekickflag' : 2, 'cehestarflag' : 0, 'cemergeflag' : 0, 'ecsn' : 2.95, 'ecsn_mlow' : 2.60, 'aic' : 1, 'ussn' : 0, 'sigmadiv' :-20.0,
                 'qcflag' : 1, 'eddlimflag' : 0, 
                 'fprimc_array' : [2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0,2.0/21.0], 
                 'bhspinflag' : 0, 'bhspinmag' : 0.0, 'rejuv_fac' : 1.0, 'rejuvflag' : 0, 'htpmb' : 1, 'ST_cr' : 1, 'ST_tide' : 1, 
                 'bdecayfac' : 1, 'rembar_massloss' : 0.5, 'kickflag' : 1, 'zsun' : Z_solar, 'bhms_coll_flag' : 0, 'don_lim' : -1,
                 'maltsev_mode': 0, 'maltsev_fallback': 0.5, 'maltsev_pf_prob': 0.1, 'fryer_fmix': 1.0, 'fryer_mcrit_nsbh': 5.75, 'mm_mu_ns': 400.0, 'mm_mu_bh': 200.0,  
                 'acc_lim' : [-1,-1], 'rtmsflag' : 0, 'wd_mass_lim': 1, 'LBV_flag':2, 'ppi_co_shift':0.0, 'ppi_extra_ml': 0.0, 'fryer_mass_limit': 1, 'smt_periastron_check': 0}
else:
    print("Not a valid code. Options: 'COSMIC' or 'METISSE'.")


if no_kicks:
    BSEDict["natal_kick_array"] = [[0.,0.,0.,0.,0.],[0.,0.,0.,0.,0.0]]
    fname_quali = "_no-kicks" # File name qualifier to denote whether you do not consider SN kicks.
else:
    fname_quali = ""

if not single_stars:
    print("Running binaries given from POSYDON initial binaries dataframe")
    pos_df_indir = args.pos_df_indir
    if enforce_q:
        print("Using POS_df_raw with q_ZAMS < 1 enforced")
        pos_df_filename = pos_df_indir + f"POSYDON_ZAMS_{Z}_Zsun_parsed-for-COSMIC_q-enforced{fname_quali}.h5"
    else:
        pos_df_filename = pos_df_indir + f"POSYDON_ZAMS_{Z}_Zsun_parsed-for-COSMIC{fname_quali}.h5"
    df_POS = pd.read_hdf(pos_df_filename, key = 'df')
    
    # Enforce df_POS has same Z_sun as COSMIC:
    print(df_POS.metallicity)
    df_POS["metallicity"] = metallicity
    print(df_POS.metallicity)
    # if fine_timestep_binaries:
    #     # Need to choose a subset of systems due to out of memory handler:
    #     df_POS = df_POS[:100000]
    # Check that df_POS has the correct absolute metallicity:
    print(f"POSYDON ZAMS DataFrame contains same absolute metallicity as specified here? {np.all(df_POS.metallicity == metallicity)}")

    # Define SSE options for COSMIC v4 onwards:
    if codename == "COSMIC":
        SSEDict = {'stellar_engine': 'sse'}
    elif codename == "METISSE":
        SSEDict = {'stellar_engine': 'metisse', 'path_to_tracks': met_tracks_indir, 'path_to_he_tracks':met_he_tracks_indir, 'z_accuracy_limit': 0.015, 'metisse_verbose': True}

    if fine_timestep_binaries:
        timestep_conditions = [["kstar_1<10", "dtp=0.0"]]#, ['RRLO_1>=1', 'dtp=0.0'], ['RRLO_2>=1', 'dtp=0.0']] # Fine timestep (0) if star enters a mass transfer state, and if star 1 has not gone through SN.
        bpp, bcm, initC, kick_info = Evolve.evolve(initialbinarytable=df_POS, BSEDict=BSEDict,nproc=nproc, randomseed=seed, SSEDict=SSEDict, timestep_conditions=timestep_conditions)
    else:
        bpp, bcm, initC, kick_info = Evolve.evolve(initialbinarytable=df_POS, BSEDict=BSEDict, nproc=nproc, randomseed=seed, SSEDict=SSEDict)
    

    bpp["q"] = bpp.mass_2 / bpp.mass_1

    # Add in flag of whether q_ZAMS < 1 (1), or q_ZAMS > 1 (0)
    bpp["q_enforced_flag"] = 1
    bad_inds = bpp.loc[np.logical_and(bpp.evol_type == 1, bpp.q > 1)].index.to_list()
    print(f"Initial binaries provided by POSYDON contain {len(bad_inds)} systems where q_ZAMS > 1. Setting q_enforced_flag = 0 for these systems")
    bpp.loc[bad_inds,"q_enforced_flag"] = 0
    bcm["q_enforced_flag"] = 1
    bcm.loc[bad_inds,"q_enforced_flag"] = 0

    if enforce_q:
        filename = f"{codename}_population_{Z}_Zsun_q-enforced{fname_quali}.h5"
    else:
        if fine_timestep_binaries:
            filename = f"{codename}_population_{Z}_Zsun{fname_quali}_fine-timestep.h5" 
        else:
            filename = f"{codename}_population_{Z}_Zsun{fname_quali}.h5" 
    savefile = outdir + filename


    bpp.to_hdf(savefile, key = f"bpp")
    bcm.to_hdf(savefile, key = f"bcm") 
    kick_info.to_hdf(savefile, key=f"kick_info")
    initC.to_hdf(savefile, key = f"initC")

else:
    mass_range = np.arange(1,151) 
    # Add in exact POSYDON MESA grid point masses:
    m_extra = np.array([14.9804570269, 25.0412404737, 49.6779355556, 74.6120095575, 76.2264778126, 100.6858304268]) 

    mass_range = np.append(mass_range,m_extra)
    mass_range = np.sort(mass_range) # Just for nice dataFrame ordering 

    n_singles = len(mass_range)
    initially_singles = InitialBinaryTable.InitialBinaries(m1=mass_range,
                                                 m2=np.zeros(n_singles),
                                                 porb=np.ones(n_singles)*6000,
                                                 ecc=np.zeros(n_singles),
                                                 tphysf=np.ones(n_singles)*13700.0,
                                                 kstar1=np.ones(n_singles),
                                                 kstar2=np.ones(n_singles)*15,
                                                 metallicity=np.ones(n_singles)*met_solar*Z_solar)



    if codename == "COSMIC":
        SSEDict = {'stellar_engine': 'sse'}
    elif codename == "METISSE":
        SSEDict = {'stellar_engine': 'metisse', 'path_to_tracks': met_tracks_indir, 'path_to_he_tracks':met_he_tracks_indir, 'z_accuracy_limit': 0.015, 'metisse_verbose': True}
    
    if fine_timestep_singles:
        timestep_conditions = [["kstar_1<10", "dtp=0.0"], ['RRLO_1>=1', 'dtp=0.0'], ['RRLO_2>=1', 'dtp=0.0'],['binstate>0', 'dtp=1.0']] # Fine timestep of 1 Myr until star merges or gets disrupted, and 0 if star enters a mass transfer state
        bpp, bcm, initC, kick_info = Evolve.evolve(initialbinarytable=initially_singles, BSEDict=BSEDict,nproc=nproc, randomseed=seed, SSEDict=SSEDict, timestep_conditions=timestep_conditions)
    else:
        bpp, bcm, initC, kick_info = Evolve.evolve(initialbinarytable=initially_singles, BSEDict=BSEDict, nproc=nproc, randomseed=seed, SSEDict=SSEDict) #, timestep_conditions=timestep_conditions
    bpp["q_enforced_flag"] = 1
    if fine_timestep_singles:
        save_single_name = outdir + f"{codename}_SingleStar_for-POS-HR_{Z}_Zsun_fine-time{fname_quali}.h5"
    else:
        save_single_name = outdir + f"{codename}_SingleStar_population_{Z}_Zsun{fname_quali}.h5"

    bpp.to_hdf(save_single_name, key='bpp')
    bcm.to_hdf(save_single_name, key='bcm')
    initC.to_hdf(save_single_name, key='initC')
    kick_info.to_hdf(save_single_name, key='kick_info')
