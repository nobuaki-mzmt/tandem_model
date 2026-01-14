"""
data_prep_heatmap.py
N. Mizumoto

This script formats all data and then create feather files for visualization/statistical analysis using R

Note on body part place
0: antennatipr, 1: antennabaser, 2: antennatipl, 3: antennabasel
4: headtip, 5: pronotumfront, 6: pronotumend, 7: abdomentip, 8: abdomenfront
"""

import sys
import os
import glob

import h5py

import numpy as np
from numpy.linalg import norm

import pandas as pd

import scipy
from scipy.interpolate import interp1d

import math

import matplotlib.pyplot as plt

#------------------------------------------------------------------------------#
#

def obtain_df(files):
  #print(files)
  df = pd.DataFrame()
  df2 = pd.DataFrame()

  for f_name in files:
    pair_name = os.path.basename(f_name.replace(".h5", ""))
    print(pair_name)
    ## load data
    with h5py.File(f_name, "r") as f:
      locations = f['locations'][:]
      total_frame = locations.shape[0]
    
   # print(locations.shape)

    Head_x = locations[:, 4, 0, 0]
    Head_y = locations[:, 4, 1, 0]
    #Body_x = locations[:, 8, 0, 0]
    #Body_y = locations[:, 8, 1, 0]
    Tip_x = locations[:, 7, 0, 0]
    Tip_y = locations[:, 7, 1, 0]
    
    df_temp = {
      "frame": list(range(0,locations.shape[0],1)),
      "Head_x": Head_x,
      "Head_y": Head_y,
      #"Body_x": Body_x,
      #"Body_y": Body_y,
      "Tip_x": Tip_x,
      "Tip_y": Tip_y,
      "video": pair_name
    }
    df_temp = pd.DataFrame(df_temp)
    df2 = pd.concat([df2, pd.DataFrame(df_temp)])
  return df2

files = glob.glob("data_raw/solo/Cop_for_control_F_20/*.h5")
df2 = obtain_df(files)
df2.reset_index().to_feather("data_raw/solo/Cop_for_df.feather")

files = files = glob.glob("data_raw/solo/Ret_spe_control_F_20/*.h5")
df2 = obtain_df(files)
df2.reset_index().to_feather("data_raw/solo/Ret_spe_df.feather")
