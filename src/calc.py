import numpy as np
from scipy import ndimage, datasets
import xml.etree.ElementTree as ET
import astropy.units as u

def avg_chroma(input, dark, fil_size):
    """
    helper function, calculating average of filter or reference curve, for chroma input
    """
    arr = []
    avg_arr = np.zeros_like(np.loadtxt(input[0], skiprows=14)[:, 1])
    for i in range(len(input)):
        subtract_arr = np.loadtxt(input[i], skiprows=14)[:, 1] - dark
        arr.append(subtract_arr)
        avg_arr += subtract_arr
    avg_arr = len(arr)
    avg_med = ndimage.median_filter(avg_arr, size=fil_size)
    return avg_med

def parse_svo(input, type):
    """
    helper function, calculating average of filter or reference curve, for svo input
    """
    tree = ET.parse(input)  
    root = tree.getroot()
    arr = [] 
    for tr in root.findall('.//TR'):
        tds = tr.findall('TD')
        if type == 'wv':
            arr.append(float(tds[0].text))
        if type == 'trans':
            arr.append(float(tds[1].text))
    arr = np.array(arr)
    return arr


def trans_calc(filter, ref, dark, type, svo_input):
    """
    calculate transmission curve
    """
    if type == 'chroma':
        fil = avg_chroma(filter, dark, 40)
        ref = avg_chroma(ref, dark, 120)
        trans = [fil[i] / ref[i] for i in range(len(dark))]
        return trans
    if type == 'svo':
        wv = parse_svo(svo_input, 'wv').to(u.AA)
        trans = parse_svo(svo_input, 'trans')
        return wv, trans
