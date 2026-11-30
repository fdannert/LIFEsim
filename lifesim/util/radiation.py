import warnings

import numpy as np
import astropy.units as u
from typing import Optional, Sequence, Tuple, Union

from lifesim.util import constants


def planck_law(x: np.ndarray,
               temp: Union[float, np.ndarray],
               mode: str):
    """
    Calculates the photon flux emitted from a black body according to Planck's law in the
    wavelength or frequency regime

    Parameters
    ----------
    x : np.ndarray
        The frequency of wavelength at which the photon fluxes are calculated in [Hz] or [m]
    temp : Union[float, np.ndarray]
        The temperature of the black body
    mode : str
        If ``x`` is given in [Hz], set ``mode = 'frequency'. If ``x`` is given in [m], set
        ``mode = 'wavelength'

    Raises
    ------
    ValueError
        If the mode is not recognized

    Returns
    -------
    fgamma : np.ndarray
        The photon flux at the respective wavelengths or frequencies
    """

    # select the correct mode
    if mode == 'wavelength':

        # account for the temperature being zero at some pixels
        with np.errstate(divide='ignore'):

            # the Planck law divided by the photon energy to obtain the photon flux
            fgamma = 2 * constants.c / (x**4) / \
               (np.exp(constants.h * constants.c / x / constants.k / temp) - 1)
    elif mode == 'frequency':

        # account for the temperature being zero at some pixels
        with np.errstate(divide='ignore'):

            # the Planck law divided by the photon energy to obtain the photon flux
            fgamma = np.where(temp == 0,
                              0,
                              2 * x**2 / (constants.c**2) /
                              (np.exp(constants.h * x / constants.k / temp))-1.)
    else:
        raise ValueError('Mode not recognised')

    return fgamma


def black_body(mode: str,
               bins: np.ndarray,
               width: np.ndarray,
               temp: Union[float, np.ndarray],
               radius: float = None,
               distance: float = None):
    """
    Calculates the black body photon flux in wavelength or frequency as well as for planetary or
    stellar sources

    Parameters
    ----------
    mode : str
        Defines the mode of the ``black_body`` function.
            - ``mode = 'wavelength'`` : Clean photon flux black body spectrum over wavelength is
              returned. Parameters used are ``bins``, ``width`` and ``temp``
            - ``mode = 'frequency'`` : Clean photon flux black body spectrum over frequency is
              returned. Parameters used are ``bins``, ``width`` and ``temp``
            - ``mode = 'star'`` : Photon flux black body spectrum received from a star of specified
              radius from the specified distance. All parameters are used. In this mode, the
              parameter ``bins`` needs to be in wavelength
            - ``mode = 'planet'`` : Photon flux black body spectrum received from a planet of
              specified radius from the specified distance. All parameters are used. In this mode,
              the parameter ``bins`` needs to be in wavelength
    bins : np.ndarray
        The wavelength or frequency bins at which the black body is evaluated in [m] or [Hz]
        respectively
    width : np.ndarray
        The width of the wavelength or frequency bins to integrate over the black body spectrum in
        [m] or [Hz] respectively
    temp : Union[float, np.ndarray]
        The temperature of the black body
    radius : float
        The radius of the spherical black body object. For ``mode = 'star'`` in [sun_radii], for
        ``mode = 'planet'`` in [earth_radii]
    distance : float
        The distance between the instrument and the observed object in [pc]

    Raises
    ------
    ValueError
        If the mode is not recognized

    Returns
    -------
    fgamma : np.ndarray
        The photon flux at the respective wavelengths or frequencies in units [ph / s / m2 / sr]
    """

    if mode == 'star':
        fgamma = planck_law(x=bins,
                            temp=temp,
                            mode='wavelength') * width \
                 * np.pi * ((radius * constants.radius_sun) / (distance * constants.m_per_pc)) ** 2
    elif mode == 'planet':
        fgamma = planck_law(x=bins,
                            temp=temp,
                            mode='wavelength') * width \
                 * np.pi * ((radius * constants.radius_earth) / (distance * constants.m_per_pc)) ** 2
    elif mode == 'wavelength':
        fgamma = planck_law(x=bins,
                            temp=temp,
                            mode='wavelength') * width
    elif mode == 'frequency':
        # TODO remove hardcoded np.newaxis solution. The redim is needed for the PhotonNoiseExozodi
        #   class
        fgamma = planck_law(x=bins,
                            temp=temp,
                            mode='frequency') * width[:, np.newaxis, np.newaxis]
    else:
        raise ValueError('Mode not recognised')

    return fgamma


def import_spectrum(pathtofile: str,
                    wl_bin_edges: np.ndarray,
                    radius_p: float,
                    distance_s: float,
                    radius_spec: float,
                    distance_spec: float,
                    clean: bool = False):
    spec = np.loadtxt(pathtofile).T
    spec[0] *= 1e-6  # per micron to per m
    # spec[1] /= 3600.  # hours to seconds
    spec[1] *= 1e6  # per micron to per m

    bins = np.digitize(spec[0], wl_bin_edges)
    bins_mean = [spec[1][bins == i].mean() for i in range(1, len(wl_bin_edges))]
    bins_mean = np.array(bins_mean)

    fgamma = bins_mean * ((radius_p / radius_spec) / (distance_s / distance_spec)) ** 2

    if clean:
        return spec
    else:
        return fgamma


def load_planet_spectrum(spectrum_file: str,
                         flux_units: str = 'W/m2/um',
                         wavelength_units: str = 'um',
                         columns: Sequence[int] = (0, 1),
                         observed_radius: Optional[float] = None,
                         observed_distance: Optional[float] = None,
                         radius: Optional[float] = None,
                         distance: Optional[float] = None,
                         wl_range: Optional[Tuple[float, float]] = None):
    """
    Loads a planet spectrum from a text file and converts it to a photon flux density in
    [ph s-1 m-3] (photons per second, per square meter of collecting area, per meter of
    wavelength) as received at the instrument.

    The spectrum is returned on its native wavelength sampling. ``Instrument.get_spectrum``
    rebins it onto the instrument's ``wl_bin_edges`` with ``spectres``, which integrates the
    spectrum over each bin (flux conserving) instead of sampling it at the bin centres.

    Three ways of giving the flux are supported (same conventions as PHRINGE's ``SEDLoader``):

    - **Observed flux, used as is** (``flux_units`` without ``sr``, no ``observed_*``): the file
      already holds the flux received from the target.
    - **Observed flux, rescaled** (``flux_units`` without ``sr``, ``observed_radius`` and
      ``observed_distance`` given): the file holds the flux of a planet with radius
      ``observed_radius`` at distance ``observed_distance``. It is scaled by
      ``(radius / observed_radius)**2 * (observed_distance / distance)**2``. If ``radius`` or
      ``distance`` is not given, the observed value is used in its place.
    - **Per steradian** (``flux_units`` with ``sr``, e.g. ``'W/m2/um/sr'``): the file holds the
      surface brightness of the planet. It is multiplied by the planet's solid angle
      ``pi * (radius / distance)**2``, so ``radius`` and ``distance`` are required.

    Parameters
    ----------
    spectrum_file : str
        Path to a text file with the wavelength and the flux in columns. Lines starting with
        ``#`` are ignored.
    flux_units : str
        Units of the flux column, any spectral flux density astropy understands, e.g.
        ``'W/m2/um'`` (default), ``'W/m2/um/sr'``, ``'Jy'``, ``'erg/s/cm2/AA'`` or
        ``'ph/s/m2/um'``.
    wavelength_units : str
        Units of the wavelength column, e.g. ``'um'`` (default) or ``'m'``. Frequency units
        are also accepted.
    columns : Sequence[int]
        Indices of the wavelength and flux columns in the file. Default ``(0, 1)``.
    observed_radius : float
        Radius of the planet the spectrum in the file was computed or scaled for in
        [earth_radii].
    observed_distance : float
        Distance the spectrum in the file was computed or scaled for in [pc].
    radius : float
        Radius of the simulated planet in [earth_radii].
    distance : float
        Distance between the simulated system and the instrument in [pc].
    wl_range : Tuple[float, float]
        Wavelength range in [m] the spectrum must cover, usually
        ``(wl_bin_edges[0], wl_bin_edges[-1])``. An error is raised if it does not.

    Raises
    ------
    ValueError
        If the units are not a spectral flux density, if the radius / distance inputs do not fit
        the units, or if the spectrum does not cover ``wl_range``.

    Returns
    -------
    flux_planet_spectrum : list
        ``[wavelength * u.meter, flux * u.photon / u.second / u.meter**3]``, sorted by
        increasing wavelength. This is the format ``Instrument.get_spectrum`` takes as
        ``flux_planet_spectrum``.
    """
    with warnings.catch_warnings():
        # 'W/m2/um' style strings are fine, but astropy warns about the repeated slashes
        warnings.simplefilter('ignore', u.UnitsWarning)
        flux_units = u.Unit(flux_units)
        wavelength_units = u.Unit(wavelength_units)

    if not (wavelength_units.is_equivalent(u.m)
            or wavelength_units.is_equivalent(u.Hz, equivalencies=u.spectral())):
        raise ValueError(f"'{wavelength_units}' is not a wavelength or frequency unit.")

    per_sr = u.sr in flux_units.bases
    if (observed_radius is None) != (observed_distance is None):
        raise ValueError('Give both observed_radius and observed_distance, or neither.')
    if per_sr:
        if observed_radius is not None:
            raise ValueError('A spectrum given per steradian cannot be rescaled with '
                             'observed_radius / observed_distance. Give radius and distance '
                             'instead.')
        if radius is None or distance is None:
            raise ValueError('A spectrum given per steradian needs the planet radius and the '
                             'distance to turn it into a flux.')

    data = np.loadtxt(spectrum_file, usecols=tuple(columns), comments='#', ndmin=2)
    wl = (data[:, 0] * wavelength_units).to(u.m, equivalencies=u.spectral())
    flux = data[:, 1] * flux_units
    if per_sr:
        flux = flux * u.sr

    try:
        flux = flux.to(u.photon / u.s / u.m ** 3,
                       equivalencies=u.spectral_density(wl))
    except u.UnitConversionError:
        raise ValueError(f"'{flux_units}' is not a spectral flux density unit.")

    order = np.argsort(wl.value)
    wl = wl[order]
    flux = flux[order]

    if per_sr:
        flux = flux * np.pi * ((radius * constants.radius_earth)
                               / (distance * constants.m_per_pc)) ** 2
    elif observed_radius is not None:
        r = observed_radius if radius is None else radius
        d = observed_distance if distance is None else distance
        flux = flux * (r / observed_radius) ** 2 * (observed_distance / d) ** 2

    if wl_range is not None:
        # spectres treats each sample as a bin reaching half-way to its neighbours
        lo = wl.value[0] - (wl.value[1] - wl.value[0]) / 2
        hi = wl.value[-1] + (wl.value[-1] - wl.value[-2]) / 2
        if (lo > wl_range[0]) or (hi < wl_range[1]):
            raise ValueError(f'The spectrum in {spectrum_file} covers '
                             f'{wl.value[0] * 1e6:.3f}-{wl.value[-1] * 1e6:.3f} um, but '
                             f'{wl_range[0] * 1e6:.3f}-{wl_range[1] * 1e6:.3f} um is needed.')

    return [wl, flux]
