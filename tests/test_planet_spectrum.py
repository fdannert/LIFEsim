"""Tests for reading a planet spectrum from a file (``load_planet_spectrum`` and ``etc``)."""
import numpy as np
import pytest
import yaml
import astropy.units as u
from astropy.constants import h, c
from spectres import spectres

import lifesim
from lifesim.core.core import convert_to_list
from lifesim.util import constants
from lifesim.util.radiation import black_body, load_planet_spectrum, planck_law

TEMP_P = 1000.  # K
RADIUS_P = 12.  # earth radii
DISTANCE = 20.  # pc


def _instrument_options():
    """L-band single-Bracewell options close to the LIFE prototype (D = 0.2 m, 4-5 um, R = 100)."""
    bus = lifesim.Bus()
    bus.data.options.set_scenario('baseline')
    bus.data.options.set_manual(diameter=0.2, wl_min=4., wl_max=5., spec_res=100.,
                                throughput=0.12, quantum_eff=0.7, baseline=1., bl_min=0.5,
                                bl_max=2., num_apertures=2, num_outputs=2, image_size=64,
                                fixed_baseline=True)
    return bus


@pytest.fixture
def wl_grid():
    bus = _instrument_options()
    inst = lifesim.Instrument(name='inst')
    bus.add_module(inst)
    inst.apply_options()
    return bus.data.inst['wl_bins'], bus.data.inst['wl_bin_widths'], bus.data.inst['wl_bin_edges']


def _write_blackbody(path, temp, radius, distance, per_sr=False, wl_um=None):
    """Writes a blackbody planet spectrum as F_lambda in W m-2 um-1 (or W m-2 um-1 sr-1)."""
    if wl_um is None:
        wl_um = np.linspace(3., 6., 30001)
    wl = wl_um * 1e-6
    # planck_law gives ph s-1 m-2 m-1 sr-1; times photon energy and 1e-6 gives W m-2 um-1 sr-1
    b_lambda = planck_law(x=wl, temp=temp, mode='wavelength') * constants.h * constants.c / wl \
        * 1e-6
    if not per_sr:
        b_lambda = b_lambda * np.pi * ((radius * constants.radius_earth)
                                       / (distance * constants.m_per_pc)) ** 2
    np.savetxt(path, np.c_[wl_um, b_lambda], header='wavelength_um flux')
    return path


def _builtin_blackbody(wl_bins, wl_bin_widths, temp=TEMP_P, radius=RADIUS_P, distance=DISTANCE):
    return black_body(mode='planet', bins=wl_bins, width=wl_bin_widths, temp=temp,
                      radius=radius, distance=distance) / wl_bin_widths


def _rebin(spec, wl_bin_edges):
    return spectres(new_wavs=wl_bin_edges, spec_wavs=spec[0].value, spec_fluxes=spec[1].value,
                    edge_mode=True)


@pytest.mark.parametrize('temp', [300., 1000., 2500.])
def test_blackbody_file_matches_builtin(tmp_path, wl_grid, temp):
    """A blackbody written to a file reproduces the built-in blackbody path to < 0.1 %."""
    wl_bins, wl_bin_widths, wl_bin_edges = wl_grid
    path = _write_blackbody(tmp_path / 'bb.txt', temp, RADIUS_P, DISTANCE)

    spec = load_planet_spectrum(str(path), radius=RADIUS_P, distance=DISTANCE,
                                wl_range=(wl_bin_edges[0], wl_bin_edges[-1]))
    assert spec[1].unit == u.photon / u.s / u.m ** 3

    binned = _rebin(spec, wl_bin_edges)
    builtin = _builtin_blackbody(wl_bins, wl_bin_widths, temp=temp)
    np.testing.assert_allclose(binned, builtin, rtol=1e-3)


def test_unit_conversion_single_point(tmp_path):
    """W m-2 um-1 -> ph s-1 m-3 is F_lambda * 1e6 / (h c / lambda)."""
    path = tmp_path / 'flat.txt'
    np.savetxt(path, np.c_[[4., 4.5, 5.], [1e-17, 2e-17, 3e-17]])
    spec = load_planet_spectrum(str(path))
    wl = np.array([4., 4.5, 5.]) * 1e-6
    expected = np.array([1e-17, 2e-17, 3e-17]) * 1e6 / (h.value * c.value / wl)
    np.testing.assert_allclose(spec[0].value, wl)
    np.testing.assert_allclose(spec[1].value, expected, rtol=1e-12)


def test_other_units_agree(tmp_path):
    """The same spectrum in um / W m-2 um-1 and in m / Jy gives the same photon flux."""
    wl_um = np.linspace(3.5, 5.5, 201)
    f_lambda = 1e-17 * (wl_um / 4.5) ** -2  # W m-2 um-1
    f_nu = (f_lambda * u.W / u.m ** 2 / u.um).to(u.Jy, equivalencies=u.spectral_density(wl_um * u.um))
    np.savetxt(tmp_path / 'a.txt', np.c_[wl_um, f_lambda])
    # reversed order (decreasing wavelength) and a third dummy column
    np.savetxt(tmp_path / 'b.txt', np.c_[np.zeros_like(wl_um), wl_um * 1e-6, f_nu.value][::-1])

    a = load_planet_spectrum(str(tmp_path / 'a.txt'))
    b = load_planet_spectrum(str(tmp_path / 'b.txt'), flux_units='Jy', wavelength_units='m',
                             columns=(1, 2))
    np.testing.assert_allclose(b[0].value, a[0].value)
    np.testing.assert_allclose(b[1].value, a[1].value, rtol=1e-10)


def test_observed_rescaling(tmp_path, wl_grid):
    """A spectrum made for (R_obs, d_obs) rescales to (R, d) by (R/R_obs)^2 (d_obs/d)^2."""
    wl_bins, wl_bin_widths, wl_bin_edges = wl_grid
    path = _write_blackbody(tmp_path / 'bb.txt', TEMP_P, radius=10., distance=40.)

    spec = load_planet_spectrum(str(path), observed_radius=10., observed_distance=40.,
                                radius=RADIUS_P, distance=DISTANCE)
    np.testing.assert_allclose(_rebin(spec, wl_bin_edges),
                               _builtin_blackbody(wl_bins, wl_bin_widths), rtol=1e-3)

    # without a radius, the observed radius is kept; only the distance changes
    spec = load_planet_spectrum(str(path), observed_radius=10., observed_distance=40.,
                                distance=DISTANCE)
    np.testing.assert_allclose(_rebin(spec, wl_bin_edges),
                               _builtin_blackbody(wl_bins, wl_bin_widths, radius=10.), rtol=1e-3)


def test_per_steradian(tmp_path, wl_grid):
    """A surface brightness (W m-2 um-1 sr-1) is multiplied by the planet's solid angle."""
    wl_bins, wl_bin_widths, wl_bin_edges = wl_grid
    path = _write_blackbody(tmp_path / 'bb_sr.txt', TEMP_P, RADIUS_P, DISTANCE, per_sr=True)
    spec = load_planet_spectrum(str(path), flux_units='W/m2/um/sr', radius=RADIUS_P,
                                distance=DISTANCE)
    np.testing.assert_allclose(_rebin(spec, wl_bin_edges),
                               _builtin_blackbody(wl_bins, wl_bin_widths), rtol=1e-3)


def test_bin_integration_not_centre_sampling(tmp_path, wl_grid):
    """A narrow line is averaged over its bin, not picked up or missed by a centre sample."""
    wl_bins, wl_bin_widths, wl_bin_edges = wl_grid
    wl_um = np.linspace(3., 6., 300001)
    f = np.full_like(wl_um, 1e-17)
    j = 10
    # a box line covering 10 % of bin j, away from its centre
    lo = wl_bin_edges[j] * 1e6 + 0.05 * wl_bin_widths[j] * 1e6
    hi = lo + 0.1 * wl_bin_widths[j] * 1e6
    f[(wl_um >= lo) & (wl_um < hi)] += 1e-16
    np.savetxt(tmp_path / 'line.txt', np.c_[wl_um, f])

    spec = load_planet_spectrum(str(tmp_path / 'line.txt'))
    binned = _rebin(spec, wl_bin_edges)
    continuum = 1e-17 * 1e6 / (constants.h * constants.c / wl_bins)
    ratio = binned / continuum
    assert ratio[j] == pytest.approx(1 + 0.1 * 10, rel=2e-2)
    np.testing.assert_allclose(np.delete(ratio, j), 1., rtol=1e-3)


def test_errors(tmp_path, wl_grid):
    _, _, wl_bin_edges = wl_grid
    path = _write_blackbody(tmp_path / 'bb.txt', TEMP_P, RADIUS_P, DISTANCE,
                            wl_um=np.linspace(4.2, 6., 100))
    with pytest.raises(ValueError, match='covers'):
        load_planet_spectrum(str(path), wl_range=(wl_bin_edges[0], wl_bin_edges[-1]))
    with pytest.raises(ValueError, match='both'):
        load_planet_spectrum(str(path), observed_radius=1.)
    with pytest.raises(ValueError, match='per steradian'):
        load_planet_spectrum(str(path), flux_units='W/m2/um/sr', radius=1.)
    with pytest.raises(ValueError, match='per steradian'):
        load_planet_spectrum(str(path), flux_units='W/m2/um/sr', radius=1., distance=1.,
                             observed_radius=1., observed_distance=1.)
    with pytest.raises(ValueError, match='spectral flux density'):
        load_planet_spectrum(str(path), flux_units='W/m2')


def test_etc_spectrum_file_matches_blackbody(tmp_path):
    """End to end: etc() with a blackbody spectrum file gives the same time as the built-in path."""
    from lifesim.analysis.etc import etc

    bus = _instrument_options()
    # the default options carry a stale 'habitable' key in `models` next to the one in
    # `optimization`; build_from_config rejects duplicates, so drop the stale one
    bus.data.options.models.pop('habitable', None)
    instrument_config = tmp_path / 'instrument.yaml'
    with open(instrument_config, 'w') as f:
        yaml.dump({'array': convert_to_list(bus.data.options.array),
                   'thermal': convert_to_list(bus.data.options.thermal),
                   'models': convert_to_list(bus.data.options.models),
                   'optimization': convert_to_list(bus.data.options.optimization),
                   'other': convert_to_list(bus.data.options.other)}, f)

    _write_blackbody(tmp_path / 'bb.txt', TEMP_P, RADIUS_P, DISTANCE)
    star = {'temperature': 5778., 'radius': 1., 'distance': DISTANCE, 'latitude': 0.,
            'l_sun': 1., 'name': 'Sol'}
    common = {'name': 'test', 'separation': 0.2 * DISTANCE, 'angsep': 0.2}
    builtin = {'star': star, 'exozodi': {'z': 3.},
               'planet': {**common, 'temperature': TEMP_P, 'radius': RADIUS_P}}
    from_file = {'star': star, 'exozodi': {'z': 3.},
                 'planet': {**common, 'radius': RADIUS_P, 'spectrum_file': 'bb.txt',
                            'flux_units': 'W/m2/um', 'observed_radius': RADIUS_P,
                            'observed_distance': DISTANCE}}
    sources_config = tmp_path / 'sources.yaml'
    with open(sources_config, 'w') as f:
        yaml.dump(from_file, f)

    t_builtin, _ = etc(str(instrument_config), builtin, target_snr=7., verbose=False)
    # given as a path, so the relative spectrum_file is found next to the config
    t_file, _ = etc(str(instrument_config), str(sources_config), target_snr=7., verbose=False)
    assert t_file == pytest.approx(t_builtin, rel=2e-3)


def test_source_config_planet_from_spectrum(tmp_path):
    """SourceConfig.planet_from_spectrum writes the keys etc() reads and checks the file."""
    from lifesim.analysis.etc import SourceConfig

    _write_blackbody(tmp_path / 'bb.txt', TEMP_P, RADIUS_P, DISTANCE)
    sc = SourceConfig(str(tmp_path / 'sources.yaml'), verbose=False)
    with pytest.raises(ValueError, match='add_star'):
        sc.planet_from_spectrum('test b', str(tmp_path / 'bb.txt'), angsep=0.2)

    sc.sources['star'] = {'temperature': 5778., 'radius': 1., 'distance': DISTANCE,
                          'latitude': 0., 'l_sun': 1., 'name': 'Sol'}
    with pytest.raises(ValueError, match='per steradian'):
        sc.planet_from_spectrum('test b', str(tmp_path / 'bb.txt'), angsep=0.2,
                                flux_units='W/m2/um/sr')
    sc.planet_from_spectrum('test b', str(tmp_path / 'bb.txt'), angsep=0.2, radius=RADIUS_P,
                            observed_radius=RADIUS_P, observed_distance=DISTANCE)
    sc.save()

    with open(tmp_path / 'sources.yaml') as f:
        planet = yaml.safe_load(f)['planet']
    assert planet['spectrum_file'] == str(tmp_path / 'bb.txt')
    assert planet['separation'] == pytest.approx(0.2 * DISTANCE)
    assert planet['observed_radius'] == RADIUS_P
    assert planet['columns'] == [0, 1]


def test_source_config_relative_spectrum_path(tmp_path, monkeypatch):
    """A relative spectrum_file is checked against the sources config folder, like etc() reads it."""
    from lifesim.analysis.etc import SourceConfig

    cfg_dir = tmp_path / 'configs'
    cfg_dir.mkdir()
    _write_blackbody(cfg_dir / 'bb.txt', TEMP_P, RADIUS_P, DISTANCE)
    monkeypatch.chdir(tmp_path)          # working directory is NOT the config folder

    sc = SourceConfig('configs/sources.yaml', verbose=False)
    sc.sources['star'] = {'temperature': 5778., 'radius': 1., 'distance': DISTANCE,
                          'latitude': 0., 'l_sun': 1., 'name': 'Sol'}
    sc.planet_from_spectrum('test b', 'bb.txt', angsep=0.2)
    assert sc.sources['planet']['spectrum_file'] == 'bb.txt'   # saved config-relative

    # a path relative to the working directory is not where etc() would look, so it is rejected
    with pytest.raises(FileNotFoundError):
        sc.planet_from_spectrum('test b', 'configs/bb.txt', angsep=0.2)
