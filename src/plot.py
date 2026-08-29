import numpy as np
from equations import trans_calc
import astropy.units as u
import matplotlib.pyplot as plt

def convert_index(wv_vals, wv_lower, wv_upper):
    index1 = np.abs(wv_vals.value - wv_lower).argmin()
    index2 = np.abs(wv_vals.value - wv_upper).argmin()
    return index1, index2

def plot_trans(filter, ref, dark, wv_lower, wv_upper, dtype, svo_input, label, color, ls):
    transmission = trans_calc(filter, ref, dark, dtype, svo_input)
    plt.plot(wv_AA_chroma[wv_lower:wv_upper], transmission[wv_lower:wv_upper], color = color, label = label, linestyle = ls)
