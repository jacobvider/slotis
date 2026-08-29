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


def trans_calc(filter, ref, dark, dtype, svo_input):
    """
    calculate transmission curve
    """
    if dtype == 'chroma':
        fil = avg_chroma(filter, dark, 40)
        ref = avg_chroma(ref, dark, 120)
        trans = [fil[i] / ref[i] for i in range(len(dark))]
        return trans
    if dtype == 'svo':
        wv = parse_svo(svo_input, 'wv').to(u.AA)
        trans = parse_svo(svo_input, 'trans')
        return wv, trans


def throughput_calc(transient_target,wavelengths,filter_transmission,detector_qe,atmosphere=None,normalize_filter=True,):
    """
    Calculate the total system throughput for a transient source.

    Parameters
    ----------
    transient_target : array_like
        Flux of the transient (already interpolated onto wavelengths).
    wavelengths : array_like
        Wavelength grid (Angstroms).
    filter_transmission : array_like
        Filter transmission curve.
    detector_qe : array_like
        Detector quantum efficiency.
    atmosphere : array_like, optional
        Atmospheric transmission. If None, assumes space/no atmosphere.
    normalize_filter : bool
        Normalize the filter transmission to its maximum.

    Returns
    -------
    throughput : ndarray
        Total instrument response.
    """

    filter_transmission = np.asarray(filter_transmission)
    detector_qe = np.asarray(detector_qe)
    transient_target = np.asarray(transient_target)

    if normalize_filter:
        norm_filter = filter_transmission / np.max(filter_transmission)
    else:
        norm_filter = filter_transmission

    if atmosphere is None:
        throughput = (
            detector_qe
            * transient_target
            * 1e14
            * norm_filter
        )
    else:
        throughput = (
            detector_qe
            * atmosphere
            * transient_target
            * 1e14
            * norm_filter
        )

    return throughput
def fwhm_calc()

# def zero_point_calc()

