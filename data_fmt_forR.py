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
def data_preparation(in_dir, species):
  files = glob.glob(in_dir + "/*.h5")
  
  df = pd.DataFrame()
  df2 = pd.DataFrame()
  
  for f_name in files:
    pair_name = os.path.basename(f_name.replace(".h5", ""))
    print(pair_name)
    ## load data
    with h5py.File(f_name, "r") as f:
      locations = f['locations'][:]
      total_frame = locations.shape[0]
    
    fHead_x = locations[:, 4, 0, 0]
    fHead_y = locations[:, 4, 1, 0]
    fBody_x = locations[:, 8, 0, 0]
    fBody_y = locations[:, 8, 1, 0]
    fTip_x = locations[:, 7, 0, 0]
    fTip_y = locations[:, 7, 1, 0]
    mHead_x = locations[:, 4, 0, 1]
    mHead_y = locations[:, 4, 1, 1]
    mBody_x = locations[:, 8, 0, 1]
    mBody_y = locations[:, 8, 1, 1]
    mTip_x = locations[:, 7, 0, 1]
    mTip_y = locations[:, 7, 1, 1]    
    
    df_temp = {
      "frame": list(range(0,locations.shape[0],1)),
      "fHead_x": fHead_x,
      "fHead_y": fHead_y,
      "fBody_x": fBody_x,
      "fBody_y": fBody_y,
      "fTip_x": fTip_x,
      "fTip_y": fTip_y,
      "mHead_x": mHead_x,
      "mHead_y": mHead_y,
      "mBody_x": mBody_x,
      "mBody_y": mBody_y,
      "mTip_x": mTip_x,
      "mTip_y": mTip_y,
      "video": pair_name
    }
    df_temp = pd.DataFrame(df_temp)
    df2 = pd.concat([df2, pd.DataFrame(df_temp)])


  filename = "pos_" + species + "_df.feather"
  df2.reset_index().to_feather("data_fmt/" + filename)
    
  return 0
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
def main():
  place = "data_fmt/data_extract/Ret-spe"
  species = "Ret_spe"
  data_preparation(place, species)

  place = "data_fmt/data_extract/Cop-for"
  species = "Cop_for"
  data_preparation(place, species)
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
if __name__ == "__main__":
  main()
#------------------------------------------------------------------------------#
