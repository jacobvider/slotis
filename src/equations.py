# equations.py

import numpy as np
from scipy import ndimage
import astropy.units as u
from astropy.constants import h, c
from synphot import SpectralElement
from synphot.models import Empirical1D

from data.filters.ref_curves import load_filter_transmission

def avg_list(
    spectra,
    darks,
    filter_size,
):
    """
    Calculate the average dark-subtracted spectrum and standard deviation.
    """

    spectra = np.asarray(spectra)
    darks = np.asarray(darks)

    spectrum_signal = spectra[:, :, 1]
    dark_signal = darks[:, :, 1]

    average_spectrum = np.mean(spectrum_signal, axis=0)
    average_dark = np.mean(dark_signal, axis=0)

    std_spectrum = np.std(
        spectrum_signal,
        axis=0,
        ddof=1,
    )

    std_dark = np.std(
        dark_signal,
        axis=0,
        ddof=1,
    )

    average = average_spectrum - average_dark

    std = np.sqrt(
        std_spectrum**2
        + std_dark**2
    )

    average = ndimage.median_filter(
        average,
        size=filter_size,
    )

    return average, std


def detector_count_rate(
    data,
    dark_data,
    exptime,
    filter_size,
):
    """
    Calculate the dark-subtracted count rate (from values measured in the lab).
    """

    average, std = avg_list(
        data,
        dark_data,
        filter_size,
    )

    rate = average / exptime
    rate_std = std / exptime

    return rate, rate_std


def transmission(
    filter_rate,
    reference_rate,
    filter_rate_std,
    reference_rate_std,
):
    """
    Calculate transmission and its propagated uncertainty.
    """

    trans = filter_rate / reference_rate

    trans_std = np.abs(trans) * np.sqrt(
        (filter_rate_std / filter_rate)**2
        + (reference_rate_std / reference_rate)**2
    )

    valid = reference_rate > 0.1 * np.nanmax(reference_rate)

    trans[~valid] = np.nan
    trans_std[~valid] = np.nan

    return trans, trans_std


def trans_calc(
    dtype,
    *,
    filter_data=None,
    ref_data=None,
    filter_dark_data=None,
    ref_dark_data=None,
    filter_exptime=None,
    ref_exptime=None,
    xml_input=None,
):
    """
    Calculate a filter transmission curve.

    Filter and reference measurements may have different exposure times.
    """

    if dtype == "lab":
        wavelength = np.asarray(filter_data)[0, :, 0] * u.nm

        filter_rate, filter_rate_std = detector_count_rate(
            filter_data,
            filter_dark_data,
            filter_exptime,
            40,
        )

        reference_rate, reference_rate_std = detector_count_rate(
            ref_data,
            ref_dark_data,
            ref_exptime,
            120,
        )

        trans, trans_std = transmission(
            filter_rate,
            reference_rate,
            filter_rate_std,
            reference_rate_std,
        )

        return wavelength, trans, trans_std

    if dtype == "xml":
        return load_filter_transmission(
            xml_input,
            wavelength_unit=u.AA,
        )

    raise ValueError(
        "dtype must be either 'lab' or 'xml'"
    )

def throughput(
    wavelengths,
    filter_wv,
    filter_trans,
    ccd_wv,
    ccd_qe,

    primary_wv,
    primary_reflectivity,

    secondary_wv,
    secondary_reflectivity,

    atmo_wv,
    atmo_trans,
):
    """
    Calculate total system throughput for a two-mirror telescope.

    Throughput =
        filter transmission
        * CCD QE
        * primary mirror reflectivity
        * secondary mirror reflectivity
        * atmospheric transmission
    """

    filter_bandpass = SpectralElement(
        Empirical1D,
        points=filter_wv,
        lookup_table=filter_trans,
    )

    ccd_bandpass = SpectralElement(
        Empirical1D,
        points=ccd_wv,
        lookup_table=ccd_qe,
    )

    primary_bandpass = SpectralElement(
        Empirical1D,
        points=primary_wv,
        lookup_table=primary_reflectivity,
    )

    secondary_bandpass = SpectralElement(
        Empirical1D,
        points=secondary_wv,
        lookup_table=secondary_reflectivity,
    )

    atmo_bandpass = SpectralElement(
        Empirical1D,
        points=atmo_wv,
        lookup_table=atmo_trans,
    )

    system_bandpass = (
        filter_bandpass
        * ccd_bandpass
        * primary_bandpass
        * secondary_bandpass
        * atmo_bandpass
    )

    system_throughput = system_bandpass(wavelengths)

    return wavelengths, system_throughput


def source_count_rate(
    wavelengths,
    flux_lambda,
    throughput,
    collecting_area,
):
    """
    Calculate the predicted source photoelectron rate.

    Parameters
    ----------
    wavelengths : astropy.units.Quantity
        Wavelength grid.

    flux_lambda : astropy.units.Quantity
        Source spectral flux density.

    throughput : array-like
        Dimensionless end-to-end throughput, e.g. atmosphere * primary mirror
        reflectivity * secondary mirror reflectivity * filter transmission *
        CCD QE.

    collecting_area : astropy.units.Quantity
        Geometric collecting area of the telescope.

    Returns
    -------
    rate : astropy.units.Quantity
        Expected detected photoelectron rate in 1 / s.
    """

    # Work on a single wavelength unit.
    lam = wavelengths.to(u.AA)

    F_lambda = flux_lambda.to(
        u.erg / (u.s * u.cm**2 * u.AA)
    )

    area = collecting_area.to(u.cm**2)

    # Energy per photon.
    photon_energy = (h * c / lam).to(u.erg)

    # Photon flux density: photons / (s cm^2 Angstrom).
    photon_flux_density = F_lambda / photon_energy

    # Expected detected electrons / (s Angstrom).
    detected_rate_density = (
        photon_flux_density
        * area
        * throughput
    )

    # Integrate over wavelength.
    rate = np.trapezoid(
        detected_rate_density.value,
        x=lam.value,
    ) * detected_rate_density.unit * u.AA

    return rate.to(1 / u.s)

def photometric_count_rate(
    source_wavelengths,
    flux_lambda,
    collecting_area,

    filter_dtype,
    filter_data=None,
    ref_data=None,
    filter_dark_data=None,
    ref_dark_data=None,
    filter_exptime=None,
    ref_exptime=None,
    xml_input=None,

    ccd_wv=None,
    ccd_qe=None,

    primary_wv=None,
    primary_reflectivity=None,

    secondary_wv=None,
    secondary_reflectivity=None,

    atmo_wv=None,
    atmo_trans=None,
):
    """
    Calculate predicted astronomical source count rate.

    Pipeline:
        filter transmission
        -> system throughput
        -> source photoelectron rate
    """

    # 1. Get filter transmission
    filter_wv, filter_trans, *_ = trans_calc(
        filter_dtype,
        filter_data=filter_data,
        ref_data=ref_data,
        filter_dark_data=filter_dark_data,
        ref_dark_data=ref_dark_data,
        filter_exptime=filter_exptime,
        ref_exptime=ref_exptime,
        xml_input=xml_input,
    )

    # 2. Calculate full system throughput
    wavelengths, system_throughput = throughput(
        wavelengths=source_wavelengths,

        filter_wv=filter_wv,
        filter_trans=filter_trans,

        ccd_wv=ccd_wv,
        ccd_qe=ccd_qe,

        primary_wv=primary_wv,
        primary_reflectivity=primary_reflectivity,

        secondary_wv=secondary_wv,
        secondary_reflectivity=secondary_reflectivity,

        atmo_wv=atmo_wv,
        atmo_trans=atmo_trans,
    )

    # 3. Fold source through telescope response
    rate = source_count_rate(
        wavelengths=wavelengths,
        flux_lambda=flux_lambda,
        throughput=system_throughput,
        collecting_area=collecting_area,
    )

    return rate

# # import numpy as np
# # from scipy import ndimage
# # import xml.etree.ElementTree as ET
# # import astropy.units as u
# # from synphot import SpectralElement
# # from synphot.models import Empirical1D

# # def avg_list(
# #     spectra,
# #     darks,
# #     filter_size,
# # ):
# #     """
# #     Calculate the average dark-subtracted spectrum and standard deviation.
# #     """

# #     spectra = np.asarray(spectra)
# #     darks = np.asarray(darks)

# #     spectrum_signal = spectra[:, :, 1]
# #     dark_signal = darks[:, :, 1]

# #     # Mean at each wavelength
# #     average_spectrum = np.mean(spectrum_signal, axis=0)
# #     average_dark = np.mean(dark_signal, axis=0)

# #     # Standard deviation at each wavelength
# #     std_spectrum = np.std(
# #         spectrum_signal,
# #         axis=0,
# #         ddof=1,
# #     )

# #     std_dark = np.std(
# #         dark_signal,
# #         axis=0,
# #         ddof=1,
# #     )

# #     # Dark-subtracted average
# #     average = average_spectrum - average_dark

# #     # Propagate standard deviations
# #     std = np.sqrt(
# #         std_spectrum**2
# #         + std_dark**2
# #     )

# #     average = ndimage.median_filter(
# #         average,
# #         size=filter_size,
# #     )

# #     return average, std

# # # def effective_area():
    
    
    
    
# # def parse_xml(xml_file, data_type):
# #     """
# #     Extract wavelength or transmission data from another SVO XML file.
# #     """
# #     tree = ET.parse(xml_file)
# #     root = tree.getroot()

# #     column = {
# #         "wv": 0,
# #         "trans": 1,
# #     }

# #     if data_type not in column:
# #         raise ValueError("data_type must be 'wv' or 'trans'")

# #     return np.array([
# #         float(tr.findall("TD")[column[data_type]].text)
# #         for tr in root.findall(".//TR")
# #     ])

# # def detector_count_rate(
# #     data,
# #     dark_data,
# #     exptime,
# #     filter_size,
# # ):
# #     """
# #     Calculate the dark-subtracted count rate (from values measured in the lab)
# #     """

# #     average, std = avg_list(
# #         data,
# #         dark_data,
# #         filter_size,
# #     )

# #     rate = average / exptime
# #     rate_std = std / exptime

# #     return rate, rate_std


# # def transmission(
# #     filter_rate,
# #     reference_rate,
# #     filter_rate_std,
# #     reference_rate_std,
# # ):
# #     """
# #     Calculate transmission and its propagated uncertainty.
# #     """

# #     trans = filter_rate / reference_rate

# #     trans_std = np.abs(trans) * np.sqrt(
# #         (filter_rate_std / filter_rate)**2
# #         + (reference_rate_std / reference_rate)**2
# #     )

# #     # Only trust wavelengths where the reference signal is strong
# #     valid = reference_rate > 0.1 * np.nanmax(reference_rate)

# #     trans[~valid] = np.nan
# #     trans_std[~valid] = np.nan

# #     return trans, trans_std


# # def trans_calc(
# #     dtype,
# #     *,
# #     filter_data=None,
# #     ref_data=None,
# #     filter_dark_data=None,
# #     ref_dark_data=None,
# #     filter_exptime=None,
# #     ref_exptime=None,
# #     xml_input=None,
# # ):
# #     """
# #     Calculate a filter transmission curve.

# #     Filter and reference measurements may have different exposure times.
# #     """

# #     if dtype == "lab":
# #         wavelength = np.asarray(filter_data)[0, :, 0] * u.nm

# #         filter_rate, filter_rate_std = detector_count_rate(
# #             filter_data,
# #             filter_dark_data,
# #             filter_exptime,
# #             40,
# #         )

# #         reference_rate, reference_rate_std = detector_count_rate(
# #             ref_data,
# #             ref_dark_data,
# #             ref_exptime,
# #             120,
# #         )

# #         trans, trans_std = transmission(
# #             filter_rate,
# #             reference_rate,
# #             filter_rate_std,
# #             reference_rate_std,
# #         )

# #         return wavelength, trans, trans_std

# #     if dtype == "xml":
# #         wavelength = parse_xml(
# #             xml_file=xml_input,
# #             data_type="wv",
# #         ) * u.AA

# #         trans = parse_xml(
# #             xml_file=xml_input,
# #             data_type="trans",
# #         )

# #         return wavelength, trans

# #     raise ValueError(
# #         "dtype must be either 'lab' or 'xml'"
# #     )

# # def throughput(
# #     wavelengths,
# #     filter_wv,
# #     filter_trans,
# #     ccd_wv,
# #     ccd_qe,
# #     mirror_wv,
# #     mirror_trans,
# #     atmo_wv,
# #     atmo_trans,
# # ):
# #     """
# #     Calculate total system throughput on one wavelength grid.
# #     """

# #     filter_bandpass = SpectralElement(
# #         Empirical1D,
# #         points=filter_wv,
# #         lookup_table=filter_trans,
# #     )

# #     ccd_bandpass = SpectralElement(
# #         Empirical1D,
# #         points=ccd_wv,
# #         lookup_table=ccd_qe,
# #     )

# #     mirror_bandpass = SpectralElement(
# #         Empirical1D,
# #         points=mirror_wv,
# #         lookup_table=mirror_trans,
# #     )

# #     atmo_bandpass = SpectralElement(
# #         Empirical1D,
# #         points=atmo_wv,
# #         lookup_table=atmo_trans,
# #     )

# #     system_bandpass = (
# #         filter_bandpass
# #         * ccd_bandpass
# #         * mirror_bandpass 
# #         * mirror_bandpass
# #         * atmo_bandpass
# #     )

# #     system_throughput = system_bandpass(wavelengths)

# #     return wavelengths, system_throughput


# # # # def fwhm_calc()

# # # # def zero_point_calc()
