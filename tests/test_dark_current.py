"""Tests for the detector dark current (``ElectronNoiseDarkCurrent`` and its use in ``etc``)."""
import numpy as np
import pytest
import yaml
import astropy.units as u

import lifesim
from lifesim.core.core import convert_to_list
from lifesim.util.radiation import black_body

DISTANCE = 10.  # pc

# The 10 setups of the LIFEsim / PHRINGE comparison (D = 0.2 m single Bracewell, 4-5 um, R = 100,
# 2.2 px per spectral bin; 'cold': 0.035 e-/s/px, 'warm': 0.35 e-/s/px).
SETUPS = [(baseline, dc)
          for baseline in (0.5, 0.75, 1., 1.5, 2.)
          for dc in (0.035, 0.35)]


def _options(**kwargs):
    """L-band single-Bracewell options close to the LIFE prototype (D = 0.2 m, 4-5 um, R = 100)."""
    bus = lifesim.Bus()
    bus.data.options.set_scenario('baseline')
    options = dict(diameter=0.2, wl_min=4., wl_max=5., spec_res=100., throughput=0.12,
                   quantum_eff=0.7, baseline=1., bl_min=0.5, bl_max=2., num_apertures=2,
                   num_outputs=1, image_size=64, fixed_baseline=True, pix_per_wl=2.2,
                   dc_per_pix=0.)
    options.update(kwargs)
    bus.data.options.set_manual(**options)
    return bus


def _dark_current_per_bin(**kwargs):
    bus = _options(**kwargs)
    inst = lifesim.Instrument(name='inst')
    bus.add_module(inst)
    inst.apply_options()
    darkcurrent = lifesim.ElectronNoiseDarkCurrent(name='darkcurrent')
    bus.add_module(darkcurrent)
    bus.connect(('inst', 'darkcurrent'))
    return darkcurrent.noise(index=None), bus


def _phringe_count_wavelength_bins(wavelength_min, wavelength_max, resolving_power):
    """Copy of PHRINGE ``Instrument._count_wavelength_bins`` (phringe/core/instrument.py)."""
    current_min_wavelength = wavelength_min
    count = 0
    while current_min_wavelength < wavelength_max:
        center_wavelength = current_min_wavelength / (1 - 1 / (2 * resolving_power))
        bin_width = 2 * (center_wavelength - current_min_wavelength)
        if center_wavelength + bin_width / 2 <= wavelength_max:
            count += 1
            current_min_wavelength = center_wavelength + bin_width / 2
        else:
            break
    return count


def _phringe_dark_current_rate(dark_current, pixels_per_wavelength_bin, n_bins_simulator,
                               wavelength_min, wavelength_max,
                               spectral_resolving_power_instrument=None):
    """Re-implementation of PHRINGE ``PHRINGE._get_dark_current_rate`` (phringe/main.py, commit
    60c8081 and the ``_get_pixels_per_wavelength_bin`` refactoring on the detector_noise branch).
    PHRINGE needs torch, so it is not imported here. The rate is in e-/s per wavelength bin and per
    output and is not multiplied by the quantum efficiency."""
    resolution_correction = 1.
    if spectral_resolving_power_instrument is not None:
        n_bins_instrument = _phringe_count_wavelength_bins(wavelength_min, wavelength_max,
                                                           spectral_resolving_power_instrument)
        resolution_correction = n_bins_instrument / n_bins_simulator
    return np.full(n_bins_simulator,
                   dark_current * pixels_per_wavelength_bin * resolution_correction)


@pytest.mark.parametrize('wl_max, spec_res', [(5., 100.), (5., 20.), (18.5, 100.), (10., 50.)])
def test_dark_current_per_bin_independent_of_number_of_bins(wl_max, spec_res):
    """Every spectral bin gets the dark current of its own pixels: dc_per_pix * pix_per_wl."""
    dc_leak, bus = _dark_current_per_bin(dc_per_pix=0.35, pix_per_wl=2.2, wl_max=wl_max,
                                         spec_res=spec_res)
    assert dc_leak.shape == bus.data.inst['wl_bins'].shape
    np.testing.assert_allclose(dc_leak, 0.35 * 2.2, rtol=1e-12)


def test_dark_current_zero_and_missing_pixels():
    dc_leak, _ = _dark_current_per_bin(dc_per_pix=0., pix_per_wl=0.)
    np.testing.assert_array_equal(dc_leak, 0.)
    with pytest.raises(ValueError, match='pix_per_wl'):
        _dark_current_per_bin(dc_per_pix=0.35, pix_per_wl=0.)


@pytest.mark.parametrize('baseline, dc_per_pix', SETUPS)
def test_dark_current_matches_phringe(baseline, dc_per_pix):
    """The 10 project setups give the same dark current per bin as PHRINGE."""
    dc_leak, bus = _dark_current_per_bin(dc_per_pix=dc_per_pix, pix_per_wl=2.2,
                                         baseline=baseline)
    assert len(bus.data.inst['wl_bins']) == 23
    wl_min, wl_max = 4e-6, 5e-6
    # PHRINGE drops the last, partial bin that LIFEsim keeps (22 instead of 23 bins at
    # 4-5 um, R = 100). Running PHRINGE at the instrument's resolving power gives a resolution
    # correction of 1 (LIFEsim has no separate simulation resolution), so the dark current per
    # bin is the same, and the same in every bin.
    n_bins_phringe = _phringe_count_wavelength_bins(wl_min, wl_max, 100.)
    assert n_bins_phringe == 22
    for r_instrument in (None, 100.):
        expected = _phringe_dark_current_rate(dc_per_pix, 2.2, n_bins_phringe, wl_min, wl_max,
                                              spectral_resolving_power_instrument=r_instrument)
        np.testing.assert_allclose(dc_leak, expected[0], rtol=1e-12)
        np.testing.assert_allclose(expected, expected[0], rtol=1e-12)


def _write_instrument_config(path, **kwargs):
    bus = _options(**kwargs)
    # the default options carry a stale 'habitable' key in `models` next to the one in
    # `optimization`; build_from_config rejects duplicates, so drop the stale one
    bus.data.options.models.pop('habitable', None)
    with open(path, 'w') as f:
        yaml.dump({'array': convert_to_list(bus.data.options.array),
                   'thermal': convert_to_list(bus.data.options.thermal),
                   'models': convert_to_list(bus.data.options.models),
                   'optimization': convert_to_list(bus.data.options.optimization),
                   'other': convert_to_list(bus.data.options.other)}, f)
    return str(path)


SOURCES = {'star': {'temperature': 5778., 'radius': 1., 'distance': DISTANCE, 'latitude': 0.3,
                    'l_sun': 1., 'name': 'Sol'},
           'exozodi': {'z': 3.},
           'planet': {'name': 'test', 'separation': 2., 'angsep': 2. / DISTANCE,
                      'temperature': 500., 'radius': 2.}}


@pytest.mark.parametrize('num_outputs', [1, 2])
def test_etc_includes_dark_current(tmp_path, num_outputs):
    """etc() adds the dark current: the integration time grows as predicted from the 1 h noise."""
    from lifesim.analysis.etc import etc

    target_snr = 7.
    dc_per_pix, pix_per_wl = 0.35, 2.2
    config_dc = _write_instrument_config(tmp_path / 'dc.yaml', dc_per_pix=dc_per_pix,
                                         pix_per_wl=pix_per_wl, num_outputs=num_outputs)
    config_0 = _write_instrument_config(tmp_path / 'no_dc.yaml', dc_per_pix=0.,
                                        pix_per_wl=pix_per_wl, num_outputs=num_outputs)

    t_dc, bus_dc = etc(config_dc, SOURCES, target_snr=target_snr, verbose=False)
    t_0, bus_0 = etc(config_0, SOURCES, target_snr=target_snr, verbose=False)
    assert 'darkcurrent' in bus_dc.modules
    assert 'darkcurrent' not in bus_0.modules
    assert t_dc > t_0

    # signal and noise after 1 h without dark current
    inst = bus_0.modules['inst']
    wl_bins, wl_bin_widths = bus_0.data.inst['wl_bins'], bus_0.data.inst['wl_bin_widths']
    flux = (black_body(mode='planet', bins=wl_bins, width=wl_bin_widths,
                       temp=SOURCES['planet']['temperature'],
                       radius=SOURCES['planet']['radius'], distance=DISTANCE)
            / wl_bin_widths * u.photon / u.second / (u.meter ** 3))
    _, signal, noise_0 = inst.get_spectrum(
        temp_s=SOURCES['star']['temperature'], radius_s=SOURCES['star']['radius'],
        distance_s=DISTANCE, lat_s=SOURCES['star']['latitude'], z=SOURCES['exozodi']['z'],
        angsep=SOURCES['planet']['separation'] / DISTANCE,
        flux_planet_spectrum=[wl_bins * u.meter, flux], integration_time=3600., safe_mode=False)

    # dark current: dc_per_pix * pix_per_wl electrons per second, per bin and output
    noise_dc_1h = dc_per_pix * pix_per_wl * 3600. * num_outputs
    t_expected = 3600. * target_snr ** 2 / np.sum(signal ** 2 / (noise_0 + noise_dc_1h))
    assert t_0 == pytest.approx(3600. * target_snr ** 2 / np.sum(signal ** 2 / noise_0),
                                rel=1e-9)
    assert t_dc == pytest.approx(t_expected, rel=1e-9)
    # the dark current is not negligible for this faint planet, so the test is meaningful
    assert t_dc / t_0 > 1.05
