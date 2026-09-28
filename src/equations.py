# equations.py

import numpy as np
from scipy import ndimage
import astropy.units as u
from astropy.constants import h, c
from synphot import SpectralElement
from synphot.models import Empirical1D
from specutils import Spectrum
from specutils.manipulation import FluxConservingResampler
from astropy.nddata import StdDevUncertainty
from astropy.stats import sigma_clip as astropy_sigma_clip, mad_std
from data.filters.ref_curves import load_filter_transmission

def _spectral_stack(data, wavelength_grid=None):
    """Return spectra on one wavelength grid as ``(wavelength, signals)``.

    Parameters
    ----------
    data : array-like
        One spectrum with shape ``(n_wave, >=2)`` or repeated spectra with
        shape ``(n_repeat, n_wave, >=2)``. Column 0 is wavelength and column 1
        is detector signal.
    wavelength_grid : array-like, optional
        Grid to interpolate onto. If omitted, the first spectrum defines the
        grid.

    Notes
    -----
    Repeated laboratory scans are not assumed to have perfectly identical
    wavelength samples. Each scan is interpolated onto a common grid before it
    is combined.
    """
    arr = np.asarray(data, dtype=float)
    if arr.ndim == 2:
        arr = arr[None, ...]
    if arr.ndim != 3 or arr.shape[-1] < 2:
        raise ValueError('spectral data must have shape (n_wave, >=2) or (n_repeat, n_wave, >=2)')
    if wavelength_grid is None:
        wavelength_grid = np.asarray(arr[0, :, 0], dtype=float)
    else:
        wavelength_grid = np.asarray(wavelength_grid, dtype=float)
    stack = np.full((arr.shape[0], wavelength_grid.size), np.nan, dtype=float)
    for i, scan in enumerate(arr):
        wv = np.asarray(scan[:, 0], dtype=float)
        signal = np.asarray(scan[:, 1], dtype=float)
        good = np.isfinite(wv) & np.isfinite(signal)
        if np.count_nonzero(good) < 2:
            continue
        wv = wv[good]
        signal = signal[good]
        order = np.argsort(wv)
        wv = wv[order]
        signal = signal[order]
        unique_wv, inverse = np.unique(wv, return_inverse=True)
        if unique_wv.size != wv.size:
            sums = np.bincount(inverse, weights=signal)
            counts = np.bincount(inverse)
            signal = sums / counts
            wv = unique_wv
        stack[i] = np.interp(wavelength_grid, wv, signal, left=np.nan, right=np.nan)
    return (wavelength_grid, stack)

def _robust_mean_sem(values, sigma=4.0, maxiters=3):
    """Robust mean and uncertainty on the mean along repeat axis 0.

    Outliers are rejected independently at each wavelength using Astropy
    sigma clipping with a median center and MAD-based scatter estimate.
    The returned uncertainty is the standard error of the retained
    measurements, not the raw scatter of individual scans.
    """
    values = np.asarray(values, dtype=float)
    if values.ndim != 2:
        raise ValueError('values must have shape (n_repeat, n_wavelength)')
    masked = astropy_sigma_clip(values, sigma=sigma, maxiters=maxiters, axis=0, cenfunc='median', stdfunc=mad_std, masked=True, copy=True)
    work = masked.filled(np.nan)
    n = np.sum(np.isfinite(work), axis=0)
    mean = np.nanmean(work, axis=0)
    with np.errstate(invalid='ignore', divide='ignore'):
        std = np.nanstd(work, axis=0, ddof=1)
        sem = std / np.sqrt(n)
    sem[n < 2] = np.nan
    return (mean, sem, n)

def avg_list(spectra, darks, filter_size=None, *, sigma_clip=4.0, maxiters=3):
    """Combine repeated spectra after dark subtraction.

    This version is designed for the repeated laboratory transmission scans:

    1. put all scans onto the same wavelength grid;
    2. robustly combine the light and dark measurements separately;
    3. subtract the mean dark signal;
    4. propagate the uncertainty on each mean.

    ``filter_size`` is retained for backwards compatibility but is deliberately
    not used to smooth the science curve. Wavelength-domain smoothing can make
    the plotted curve look quieter while biasing real filter edges and should
    not be used to manufacture a smaller measurement uncertainty.
    """
    wavelength, spectrum_stack = _spectral_stack(spectra)
    _, dark_stack = _spectral_stack(darks, wavelength_grid=wavelength)
    average_spectrum, sem_spectrum, _ = _robust_mean_sem(spectrum_stack, sigma=sigma_clip, maxiters=maxiters)
    average_dark, sem_dark, _ = _robust_mean_sem(dark_stack, sigma=sigma_clip, maxiters=maxiters)
    average = average_spectrum - average_dark
    average_std = np.sqrt(sem_spectrum ** 2 + sem_dark ** 2)
    return (average, average_std)

def detector_count_rate(data, dark_data, exptime, filter_size=None, *, sigma_clip=4.0, maxiters=3):
    """Calculate the robust dark-subtracted laboratory count rate."""
    if exptime is None or exptime <= 0:
        raise ValueError('exptime must be positive')
    average, std = avg_list(data, dark_data, filter_size, sigma_clip=sigma_clip, maxiters=maxiters)
    rate = average / exptime
    rate_std = std / exptime
    return (rate, rate_std)

def transmission(filter_rate, reference_rate, filter_rate_std, reference_rate_std, *, reference_snr_min=5.0, reference_floor_fraction=0.01):
    """Calculate transmission and propagate statistical uncertainty.

    The transmission is the ratio of the dark-subtracted filter and reference
    count rates. Points are retained only where the reference measurement is
    both positive and sufficiently well measured. A small relative reference
    floor additionally prevents division by the weak tails of the lamp/source
    spectrum from creating very large, nonphysical transmission excursions.
    """
    filter_rate = np.asarray(filter_rate, dtype=float)
    reference_rate = np.asarray(reference_rate, dtype=float)
    filter_rate_std = np.asarray(filter_rate_std, dtype=float)
    reference_rate_std = np.asarray(reference_rate_std, dtype=float)
    with np.errstate(divide='ignore', invalid='ignore'):
        trans = filter_rate / reference_rate
        trans_std = np.sqrt((filter_rate_std / reference_rate) ** 2 + (filter_rate * reference_rate_std / reference_rate ** 2) ** 2)
        reference_snr = reference_rate / reference_rate_std
    positive_reference = reference_rate[np.isfinite(reference_rate) & (reference_rate > 0)]
    if positive_reference.size:
        reference_floor = reference_floor_fraction * np.nanmax(positive_reference)
    else:
        reference_floor = np.inf
    valid = np.isfinite(trans) & np.isfinite(trans_std) & np.isfinite(reference_snr) & (reference_rate > reference_floor) & (reference_snr >= reference_snr_min)
    trans = np.where(valid, trans, np.nan)
    trans_std = np.where(valid, trans_std, np.nan)
    return (trans, trans_std)

def combine_transmission_curves(curves, *, wavelength_grid=None, min_std=1e-12):
    """Inverse-variance combine independent transmission measurements.

    Parameters
    ----------
    curves : iterable of (wavelength, transmission, transmission_std)
        Wavelength can be an Astropy Quantity or a plain array. All curves are
        interpolated onto one common grid before weighting.
    wavelength_grid : optional
        Output wavelength grid. Defaults to the wavelength grid of the first
        curve.

    Returns
    -------
    wavelength, transmission, transmission_std
        Weighted transmission and its formal uncertainty on the weighted mean.

    This is the helper to use for your 15 s + 60 s V measurements instead of
    manually assuming their array indices correspond wavelength-for-wavelength.
    """
    curves = list(curves)
    if not curves:
        raise ValueError('curves must contain at least one transmission curve')
    first_wv = curves[0][0]
    unit = getattr(first_wv, 'unit', None)

    def _wv_values(wv):
        if hasattr(wv, 'to_value'):
            if unit is not None:
                return np.asarray(wv.to_value(unit), dtype=float)
            return np.asarray(wv.value, dtype=float)
        return np.asarray(wv, dtype=float)
    if wavelength_grid is None:
        grid = _wv_values(first_wv)
    else:
        grid = _wv_values(wavelength_grid)
    trans_stack = []
    std_stack = []
    for wv, trans, std in curves:
        x = _wv_values(wv)
        y = np.asarray(trans, dtype=float)
        s = np.asarray(std, dtype=float)
        good = np.isfinite(x) & np.isfinite(y) & np.isfinite(s) & (s > 0)
        if np.count_nonzero(good) < 2:
            trans_stack.append(np.full(grid.size, np.nan))
            std_stack.append(np.full(grid.size, np.nan))
            continue
        order = np.argsort(x[good])
        xg = x[good][order]
        yg = y[good][order]
        sg = s[good][order]
        trans_stack.append(np.interp(grid, xg, yg, left=np.nan, right=np.nan))
        std_stack.append(np.interp(grid, xg, sg, left=np.nan, right=np.nan))
    trans_stack = np.asarray(trans_stack)
    std_stack = np.asarray(std_stack)
    valid = np.isfinite(trans_stack) & np.isfinite(std_stack) & (std_stack > min_std)
    weights = np.where(valid, 1.0 / std_stack ** 2, 0.0)
    weight_sum = np.sum(weights, axis=0)
    with np.errstate(divide='ignore', invalid='ignore'):
        weighted_trans = np.sum(weights * np.where(valid, trans_stack, 0.0), axis=0) / weight_sum
        weighted_std = np.sqrt(1.0 / weight_sum)
    weighted_trans[weight_sum == 0] = np.nan
    weighted_std[weight_sum == 0] = np.nan
    if unit is not None:
        grid = grid * unit
    return (grid, weighted_trans, weighted_std)

def trans_calc(dtype, *, filter_data=None, ref_data=None, filter_dark_data=None, ref_dark_data=None, filter_exptime=None, ref_exptime=None, xml_input=None, sigma_clip=4.0, maxiters=3, reference_snr_min=5.0, reference_floor_fraction=0.01):
    """Calculate or load a filter transmission curve.

    For laboratory data, repeated spectra are robustly combined and the ratio
    uncertainty is propagated from the standard errors of the light and dark
    measurements. XML/reference curves return ``transmission_std=None``.
    """
    if dtype == 'lab':
        filter_arr = np.asarray(filter_data, dtype=float)
        if filter_arr.ndim == 2:
            wavelength = filter_arr[:, 0] * u.nm
        elif filter_arr.ndim == 3:
            wavelength = filter_arr[0, :, 0] * u.nm
        else:
            raise ValueError('filter_data has an unsupported shape')
        filter_rate, filter_rate_std = detector_count_rate(filter_data, filter_dark_data, filter_exptime, sigma_clip=sigma_clip, maxiters=maxiters)
        reference_rate, reference_rate_std = detector_count_rate(ref_data, ref_dark_data, ref_exptime, sigma_clip=sigma_clip, maxiters=maxiters)
        trans, trans_std = transmission(filter_rate, reference_rate, filter_rate_std, reference_rate_std, reference_snr_min=reference_snr_min, reference_floor_fraction=reference_floor_fraction)
        return (wavelength, trans, trans_std)
    if dtype == 'xml':
        wavelength, trans = load_filter_transmission(xml_input, wavelength_unit=u.AA)
        return (wavelength, trans, None)
    raise ValueError("dtype must be either 'lab' or 'xml'")

def trans_calc_combined(measurements, *, wavelength_grid=None, sigma_clip=4.0, maxiters=3, reference_snr_min=5.0, reference_floor_fraction=0.01):
    """Process and inverse-variance combine multiple lab transmissions.

    Each item in ``measurements`` is a dictionary containing:

        filter_data, ref_data, filter_dark_data, ref_dark_data,
        filter_exptime, ref_exptime

    Every measurement is processed independently with wavelength alignment,
    Astropy median/MAD sigma clipping, dark subtraction, propagated SEM, and
    reference-SNR masking. The resulting transmission curves are then
    interpolated onto a common wavelength grid and inverse-variance combined.

    This is intended for cases such as combining the 15 s and 60 s V-filter
    measurements without manually matching array indices.
    """
    curves = []
    for measurement in measurements:
        required = ('filter_data', 'ref_data', 'filter_dark_data', 'ref_dark_data', 'filter_exptime', 'ref_exptime')
        missing = [key for key in required if key not in measurement]
        if missing:
            raise ValueError('measurement is missing required key(s): ' + ', '.join(missing))
        curve = trans_calc('lab', filter_data=measurement['filter_data'], ref_data=measurement['ref_data'], filter_dark_data=measurement['filter_dark_data'], ref_dark_data=measurement['ref_dark_data'], filter_exptime=measurement['filter_exptime'], ref_exptime=measurement['ref_exptime'], sigma_clip=sigma_clip, maxiters=maxiters, reference_snr_min=reference_snr_min, reference_floor_fraction=reference_floor_fraction)
        curves.append(curve)
    return combine_transmission_curves(curves, wavelength_grid=wavelength_grid)

def evaluate_curve(wavelengths, curve_wv, curve_values):
    return np.interp(wavelengths, curve_wv, curve_values, left=0.0, right=0.0)

def telescope_transmission(wavelengths, ccd_wv, ccd_qe, primary_wv, primary_reflectivity, secondary_wv, secondary_reflectivity):
    """

    Calculate the telescope + detector transmission.



    This intentionally EXCLUDES:

        - filter transmission

        - atmospheric transmission

        - collecting area

    """
    qe = evaluate_curve(wavelengths, ccd_wv, ccd_qe)
    r1 = evaluate_curve(wavelengths, primary_wv, primary_reflectivity)
    r2 = evaluate_curve(wavelengths, secondary_wv, secondary_reflectivity)
    telescope_trans = r1 * r2 * qe
    return telescope_trans

def geometric_collecting_area(primary_diameter=60 * u.cm, secondary_diameter=24 * u.cm):
    """

    Geometric collecting area of the obstructed Cassegrain aperture.

    """
    primary_diameter = u.Quantity(primary_diameter)
    secondary_diameter = u.Quantity(secondary_diameter)
    area = np.pi / 4 * ((primary_diameter ** 2) - (secondary_diameter ** 2))
    return area.to(u.cm ** 2)

def effective_area(wavelengths, filter_wv, filter_trans, telescope_trans, *, primary_diameter=60 * u.cm, secondary_diameter=24 * u.cm, filter_trans_std=None):
    """

    Calculate the above-atmosphere effective area.



    The returned uncertainty currently propagates the laboratory filter

    transmission uncertainty. Mirror/QE uncertainties can be added later.

    """
    collecting_area = geometric_collecting_area(primary_diameter=primary_diameter, secondary_diameter=secondary_diameter)
    filter_on_grid = evaluate_curve(wavelengths, filter_wv, filter_trans)
    a_eff = collecting_area * filter_on_grid * telescope_trans
    a_eff_std = None
    if filter_trans_std is not None:
        filter_std_on_grid = evaluate_curve(wavelengths, filter_wv, filter_trans_std)
        a_eff_std = collecting_area * telescope_trans * filter_std_on_grid
    return (a_eff, a_eff_std, filter_on_grid)

def ground_effective_area(wavelengths, a_eff, atmo_wv, atmo_trans, *, a_eff_std=None):
    """

    Apply atmospheric transmission to the effective-area curve.

    """
    atmosphere = evaluate_curve(wavelengths, atmo_wv, atmo_trans)
    a_eff_ground = a_eff * atmosphere
    a_eff_ground_std = None
    if a_eff_std is not None:
        a_eff_ground_std = a_eff_std * atmosphere
    return (a_eff_ground, a_eff_ground_std, atmosphere)

def throughput(wavelengths, filter_wv, filter_trans, ccd_wv, ccd_qe, primary_wv, primary_reflectivity, secondary_wv, secondary_reflectivity, atmo_wv, atmo_trans):
    """

    Calculate dimensionless end-to-end throughput:

        T_system =

            T_filter

            * R1

            * R2

            * QE

            * T_atmosphere

    """
    telescope_trans = telescope_transmission(wavelengths=wavelengths, ccd_wv=ccd_wv, ccd_qe=ccd_qe, primary_wv=primary_wv, primary_reflectivity=primary_reflectivity, secondary_wv=secondary_wv, secondary_reflectivity=secondary_reflectivity)
    filter_on_grid = evaluate_curve(wavelengths, filter_wv, filter_trans)
    atmosphere = evaluate_curve(wavelengths, atmo_wv, atmo_trans)
    system_throughput = filter_on_grid * telescope_trans * atmosphere
    return (wavelengths, system_throughput)

def source_count_rate(wavelengths, flux_lambda, throughput, collecting_area):
    """

    Calculate predicted detected photoelectron rate.

    """
    lam = u.Quantity(wavelengths).to(u.AA)
    F_lambda = u.Quantity(flux_lambda).to(u.erg / (u.s * u.cm ** 2 * u.AA))
    area = u.Quantity(collecting_area).to(u.cm ** 2)
    photon_energy = (h * c / lam).to(u.erg)
    photon_flux_density = F_lambda / photon_energy
    detected_rate_density = photon_flux_density * area * np.asarray(throughput, dtype=float)
    rate = np.trapezoid(detected_rate_density.value, x=lam.value) * detected_rate_density.unit * u.AA
    return rate.to(1 / u.s)

def photometric_zero_point(magnitude, count_rate, magnitude_std=0.0, count_rate_std=0.0):
    """Calculate photometric zero point and propagated uncertainty."""

    if isinstance(count_rate, u.Quantity):
        rate = count_rate.to_value(1 / u.s)
    else:
        rate = np.asarray(count_rate, dtype=float)

    if isinstance(count_rate_std, u.Quantity):
        rate_std = count_rate_std.to_value(1 / u.s)
    else:
        rate_std = np.asarray(count_rate_std, dtype=float)

    magnitude = np.asarray(magnitude, dtype=float)
    magnitude_std = np.asarray(magnitude_std, dtype=float)

    if np.any(rate <= 0):
        raise ValueError("count_rate must be positive.")

    zero_point = magnitude + 2.5 * np.log10(rate)

    zero_point_std = np.sqrt(
        magnitude_std**2
        + ((2.5 / np.log(10)) * (rate_std / rate))**2
    )

    return zero_point, zero_point_std

def instrumental_magnitude(count_rate):
    """

    m_inst = -2.5 log10(C)

    """
    if isinstance(count_rate, u.Quantity):
        rate = count_rate.to_value(1 / u.s)
    else:
        rate = np.asarray(count_rate, dtype=float)
    if np.any(rate <= 0):
        raise ValueError('count_rate must be positive.')
    return -2.5 * np.log10(rate)

def fit_color_transformation(standard_magnitudes, count_rates, colors, order=1):
    """

    Test whether the inferred zero point changes systematically with color.



    order = 1:

        m_standard

            = m_inst

            + ZP

            + c1 * color



    order = 2:

        m_standard

            = m_inst

            + ZP

            + c1 * color

            + c2 * color^2



    For a U-band calibration, `colors` could be (U - B).



    Returns coefficients in ascending order:

        [ZP, c1]

    or

        [ZP, c1, c2]

    """
    if order not in (0, 1, 2):
        raise ValueError('order must be 0, 1, or 2')
    standard_magnitudes = np.asarray(standard_magnitudes, dtype=float)
    colors = np.asarray(colors, dtype=float)
    m_inst = instrumental_magnitude(count_rates)
    inferred_zp = standard_magnitudes - m_inst
    coefficients = np.polynomial.polynomial.polyfit(colors, inferred_zp, deg=order)
    fitted_zp = np.polynomial.polynomial.polyval(colors, coefficients)
    residuals = inferred_zp - fitted_zp
    return {'coefficients': coefficients, 'zero_point': coefficients[0], 'inferred_zero_points': inferred_zp, 'fitted_zero_points': fitted_zp, 'residuals': residuals}

def count_rate_from_magnitude(magnitude, zero_point):
    """

    Calculate expected count rate for a target magnitude.

    """
    rate = 10 ** ((zero_point - magnitude) / 2.5)
    return rate / u.s

def source_electrons(count_rate, exptime):
    """

    Calculate expected source electrons during one exposure.

    """
    if isinstance(count_rate, u.Quantity):
        rate = count_rate.to_value(1 / u.s)
    else:
        rate = np.asarray(count_rate, dtype=float)
    if isinstance(exptime, u.Quantity):
        t = exptime.to_value(u.s)
    else:
        t = float(exptime)
    return rate * t

def signal_to_noise(count_rate, exptime, n_pix, sky_rate_per_pix, *, dark_current=0.0001, read_noise=3.5):
    """

    Calculate SNR.



    Parameters

    ----------

    count_rate

        Source count rate in e-/s.



    exptime

        Exposure time in seconds.



    n_pix

        Number of pixels in the photometric aperture.



    sky_rate_per_pix

        Sky-background rate in e-/s/pixel.



    dark_current

        Dark current in e-/s/pixel.

        Default from your plan: 1e-4.



    read_noise

        Read noise in e-/pixel/read.

        Default from your plan: 3.5.

    """
    if isinstance(exptime, u.Quantity):
        t = exptime.to_value(u.s)
    else:
        t = float(exptime)
    S = source_electrons(count_rate, t)
    variance = S + n_pix * (sky_rate_per_pix * t + dark_current * t + read_noise ** 2)
    return S / np.sqrt(variance)

def synthetic_superlotis_calibration(source_wavelengths, flux_lambda, standard_magnitude, filter_dtype, filter_data=None, ref_data=None, filter_dark_data=None, ref_dark_data=None, filter_exptime=None, ref_exptime=None, xml_input=None, ccd_wv=None, ccd_qe=None, primary_wv=None, primary_reflectivity=None, secondary_wv=None, secondary_reflectivity=None, atmo_wv=None, atmo_trans=None, primary_diameter=60 * u.cm, secondary_diameter=24 * u.cm, uvot_count_rate=None, target_magnitude=None, exptime=300 * u.s, n_pix=None, sky_rate_per_pix=None, dark_current=0.0001, read_noise=3.5, snr_threshold=None):
    """

    Run the synthetic Super-LOTIS calibration in the order in your outline.



    The returned dictionary contains all major intermediate products so they

    can be plotted and checked individually.

    """
    wavelengths = u.Quantity(source_wavelengths)
    filter_wv, filter_trans, filter_trans_std = trans_calc(filter_dtype, filter_data=filter_data, ref_data=ref_data, filter_dark_data=filter_dark_data, ref_dark_data=ref_dark_data, filter_exptime=filter_exptime, ref_exptime=ref_exptime, xml_input=xml_input)
    telescope_trans = telescope_transmission(wavelengths=wavelengths, ccd_wv=ccd_wv, ccd_qe=ccd_qe, primary_wv=primary_wv, primary_reflectivity=primary_reflectivity, secondary_wv=secondary_wv, secondary_reflectivity=secondary_reflectivity)
    collecting_area = geometric_collecting_area(primary_diameter=primary_diameter, secondary_diameter=secondary_diameter)
    a_eff, a_eff_std, filter_on_grid = effective_area(wavelengths=wavelengths, filter_wv=filter_wv, filter_trans=filter_trans, telescope_trans=telescope_trans, primary_diameter=primary_diameter, secondary_diameter=secondary_diameter, filter_trans_std=filter_trans_std)
    a_eff_ground, a_eff_ground_std, atmosphere_on_grid = ground_effective_area(wavelengths=wavelengths, a_eff=a_eff, atmo_wv=atmo_wv, atmo_trans=atmo_trans, a_eff_std=a_eff_std)
    system_throughput = (a_eff_ground / collecting_area).to_value(u.dimensionless_unscaled)
    predicted_count_rate = source_count_rate(wavelengths=wavelengths, flux_lambda=flux_lambda, throughput=system_throughput, collecting_area=collecting_area)
    uvot_count_rate_ratio = None
    if uvot_count_rate is not None:
        if isinstance(uvot_count_rate, u.Quantity):
            uvot_rate = uvot_count_rate.to(1 / u.s)
        else:
            uvot_rate = uvot_count_rate / u.s
        uvot_count_rate_ratio = (predicted_count_rate / uvot_rate).to_value(u.dimensionless_unscaled)
    zero_point = photometric_zero_point(magnitude=standard_magnitude, count_rate=predicted_count_rate)
    results = {'wavelengths': wavelengths, 'collecting_area': collecting_area, 'filter_transmission': filter_on_grid, 'telescope_transmission': telescope_trans, 'atmospheric_transmission': atmosphere_on_grid, 'effective_area': a_eff, 'effective_area_std': a_eff_std, 'ground_effective_area': a_eff_ground, 'ground_effective_area_std': a_eff_ground_std, 'system_throughput': system_throughput, 'predicted_count_rate': predicted_count_rate, 'synthetic_zero_point': zero_point, 'uvot_count_rate_ratio': uvot_count_rate_ratio}
    if target_magnitude is not None:
        target_rate = count_rate_from_magnitude(magnitude=target_magnitude, zero_point=zero_point)
        S = source_electrons(count_rate=target_rate, exptime=exptime)
        results['target_count_rate'] = target_rate
        results['source_electrons'] = S
        if n_pix is not None and sky_rate_per_pix is not None:
            snr = signal_to_noise(count_rate=target_rate, exptime=exptime, n_pix=n_pix, sky_rate_per_pix=sky_rate_per_pix, dark_current=dark_current, read_noise=read_noise)
            results['snr'] = snr
            if snr_threshold is not None:
                results['detected'] = snr >= snr_threshold
    return results

def photometric_count_rate(source_wavelengths, flux_lambda, collecting_area, filter_dtype, filter_data=None, ref_data=None, filter_dark_data=None, ref_dark_data=None, filter_exptime=None, ref_exptime=None, xml_input=None, ccd_wv=None, ccd_qe=None, primary_wv=None, primary_reflectivity=None, secondary_wv=None, secondary_reflectivity=None, atmo_wv=None, atmo_trans=None):
    """

    Calculate predicted source count rate using the reorganized response model.

    """
    filter_wv, filter_trans, _ = trans_calc(filter_dtype, filter_data=filter_data, ref_data=ref_data, filter_dark_data=filter_dark_data, ref_dark_data=ref_dark_data, filter_exptime=filter_exptime, ref_exptime=ref_exptime, xml_input=xml_input)
    wavelengths, system_throughput = throughput(wavelengths=source_wavelengths, filter_wv=filter_wv, filter_trans=filter_trans, ccd_wv=ccd_wv, ccd_qe=ccd_qe, primary_wv=primary_wv, primary_reflectivity=primary_reflectivity, secondary_wv=secondary_wv, secondary_reflectivity=secondary_reflectivity, atmo_wv=atmo_wv, atmo_trans=atmo_trans)
    return source_count_rate(wavelengths=wavelengths, flux_lambda=flux_lambda, throughput=system_throughput, collecting_area=collecting_area)
