"""Tests for the planet signal of the single Bracewell (two-aperture) array.

The single Bracewell has no second output to chop against, so only the part of the planet signal
that varies with array rotation is usable signal: the rotation-averaged part of the planet flux is
indistinguishable from the constant backgrounds. ``tm_chop`` is therefore the transmission minus
its rotation (azimuthal) mean, and the signal efficiency ``transm_eff`` is the standard deviation of
the transmission over one rotation. The photon noise of the planet still comes from its full flux.
"""
import os

import numpy as np
import pytest
import yaml
import astropy.units as u

import lifesim
from lifesim.instrument.transmission_sbw import _bessel_j0
from lifesim.util.radiation import load_planet_spectrum

PROJECT = '/home/user/sandbox/lifesim_mc_verification'
INSTRUMENT_CONFIG = os.path.join(PROJECT, 'configs', 'instrument', 'D0.2_B1_cold.yaml')
SOURCES = os.path.join(PROJECT, 'configs', 'sources', 'hr_8799_e.yaml')


def test_imports_from_this_checkout():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    assert os.path.dirname(os.path.dirname(os.path.abspath(lifesim.__file__))) == here


def _sbw_bus(baseline=1., diameter=0.2, wl_min=4., wl_max=5., null_depth=1e-4, taper='gaussian'):
    bus = lifesim.Bus()
    bus.data.options.set_scenario('baseline')
    bus.data.options.set_manual(diameter=diameter, wl_min=wl_min, wl_max=wl_max, spec_res=100.,
                                throughput=0.12, quantum_eff=0.7, baseline=baseline, bl_min=0.1,
                                bl_max=10., num_apertures=2, num_outputs=1, image_size=64,
                                fixed_baseline=True, on_axis_null_depth=null_depth,
                                fov_taper=taper)
    inst = lifesim.Instrument(name='inst')
    bus.add_module(inst)
    transm = lifesim.TransmissionMapSBW(name='transm')
    bus.add_module(transm)
    bus.connect(('inst', 'transm'))
    inst.apply_options()
    return bus, inst, transm


def _sbw_formula(bus, angsep, phi_n=360):
    """Independent single-Bracewell transmission over one rotation, shape (n_wl, phi_n)."""
    inst, opt = bus.data.inst, bus.data.options
    wl = np.asarray(inst['wl_bins'])[:, None]
    hfov = np.asarray(inst['hfov'])[:, None]
    r = angsep / 3600 / 180 * np.pi
    phi = np.linspace(0, 2 * np.pi, phi_n, endpoint=False)[None, :]
    tm = np.sin(np.pi * inst['bl'] * r * np.cos(phi) / wl) ** 2
    if opt.models['fov_taper'] == 'gaussian':
        tm = tm * np.exp(-(np.pi / 4 / hfov * r) ** 2)
    if opt.array['on_axis_null_depth'] is not None:
        vis = 1 - 2 * opt.array['on_axis_null_depth']
        tm = tm * vis + (1 - vis) / 2
    return tm


@pytest.mark.parametrize('baseline', [0.5, 1., 2.])
@pytest.mark.parametrize('angsep', [0.05, 0.2, 0.423, 1.0])
@pytest.mark.parametrize('band', [(4., 5.), (6., 16.)])
def test_transm_eff_is_std_over_rotation(baseline, angsep, band):
    bus, _, transm = _sbw_bus(baseline=baseline, wl_min=band[0], wl_max=band[1])
    bus.data.single['angsep'] = angsep
    tm = _sbw_formula(bus, angsep)

    transm_eff, transm_noise = transm.transmission_efficiency(index=None)
    transm_eff, transm_noise = np.ravel(transm_eff), np.ravel(transm_noise)

    np.testing.assert_allclose(transm_eff, tm.std(axis=-1), rtol=1e-10, atol=1e-15)
    # the photon noise of the planet still uses the full (unmodulated) transmission, unchanged
    np.testing.assert_allclose(transm_noise, np.sqrt((tm ** 2).mean(axis=-1)), rtol=1e-10)
    # signal efficiency is lower than the old RMS
    assert np.all(transm_eff < transm_noise)


def test_transmission_curve_is_modulated_part():
    bus, _, transm = _sbw_bus()
    tc_chop, tc_tm4 = transm.transmission_curve(angsep=0.3, phi_n=180)
    tm = _sbw_formula(bus, 0.3, phi_n=180)
    np.testing.assert_allclose(np.squeeze(tc_tm4, axis=1), tm, rtol=1e-12)
    np.testing.assert_allclose(np.squeeze(tc_chop, axis=1), tm - tm.mean(-1, keepdims=True),
                               rtol=1e-10, atol=1e-15)
    np.testing.assert_allclose(tc_chop.mean(axis=-1), 0., atol=1e-14)


def test_bessel_j0():
    # J0(x) = mean over phi of cos(x cos(phi)), exact for many samples
    x = np.linspace(0., 60., 2001)
    phi = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
    ref = np.cos(x[:, None] * np.cos(phi)[None, :]).mean(-1)
    np.testing.assert_allclose(_bessel_j0(x), ref, atol=2e-7)
    # a few tabulated values
    np.testing.assert_allclose(_bessel_j0(np.array([0., 1., 2.404825557695773, 5.])),
                               [1., 0.7651976866, 0., -0.1775967713], atol=2e-7)


@pytest.mark.parametrize('taper,null_depth', [('gaussian', 1e-4), ('none', None)])
def test_map_mode_tm_chop_has_zero_azimuthal_mean(taper, null_depth):
    """In map mode tm_chop is tm minus its azimuthal mean at the same radius (analytic)."""
    bus, _, transm = _sbw_bus(baseline=2., taper=taper, null_depth=null_depth)
    _, _, _, tm4, tm_chop = transm.transmission_map(map_selection=['tm4', 'tm_chop'])
    assert tm_chop.shape == tm4.shape

    # direct mode on rings: the analytic azimuthal mean equals the mean over many samples
    for angsep in [0.05, 0.3, 0.9]:
        r = angsep / 3600 / 180 * np.pi
        phi = np.linspace(0, 2 * np.pi, 2048, endpoint=False)
        _, _, _, tm4_ring, chop_ring = transm.transmission_map(
            map_selection=['tm4', 'tm_chop'], direct_mode=True,
            d_alpha=r * np.cos(phi), d_beta=r * np.sin(phi))
        np.testing.assert_allclose(chop_ring.mean(axis=-1), 0., atol=5e-7)
        np.testing.assert_allclose(chop_ring, tm4_ring - tm4_ring.mean(-1, keepdims=True),
                                   atol=5e-7)


def _xarray_bus():
    bus = lifesim.Bus()
    bus.data.options.set_scenario('baseline')
    bus.data.options.set_manual(num_apertures=4, image_size=64)
    inst = lifesim.Instrument(name='inst')
    bus.add_module(inst)
    transm = lifesim.TransmissionMap(name='transm')
    bus.add_module(transm)
    bus.connect(('inst', 'transm'))
    inst.apply_options()
    return bus, inst, transm


@pytest.mark.parametrize('angsep', [0.03, 0.1, 0.5])
def test_xarray_unchanged(angsep):
    """The X-array (four apertures) still uses tm3 - tm4, which has zero rotation mean."""
    bus, _, transm = _xarray_bus()
    bus.data.single['angsep'] = angsep
    inst, opt = bus.data.inst, bus.data.options
    wl = np.asarray(inst['wl_bins'])[:, None]
    hfov = np.asarray(inst['hfov'])[:, None]
    r = angsep / 3600 / 180 * np.pi
    phi = np.linspace(0, 2 * np.pi, 360, endpoint=False)[None, :]
    a, b = r * np.cos(phi), r * np.sin(phi)
    L, q = inst['bl'] / 2, opt.array['ratio']
    taper = np.exp(-(np.pi / 4 / hfov * r) ** 2)
    tm3 = np.sin(2 * np.pi * L * a / wl) ** 2 * np.cos(2 * q * np.pi * L * b / wl - np.pi / 4) ** 2
    tm4 = np.sin(2 * np.pi * L * a / wl) ** 2 * np.cos(2 * q * np.pi * L * b / wl + np.pi / 4) ** 2
    tm3, tm4 = tm3 * taper, tm4 * taper

    transm_eff, transm_noise = transm.transmission_efficiency(index=None)
    np.testing.assert_allclose(np.ravel(transm_eff), np.sqrt(((tm3 - tm4) ** 2).mean(-1)),
                               rtol=1e-10)
    np.testing.assert_allclose(np.ravel(transm_noise), np.sqrt((tm4 ** 2).mean(-1)), rtol=1e-10)


# ------------------------------------------------------------------------------------------------
# End to end: SNR of the project configuration D0.2_B1_cold + HR 8799 e
# ------------------------------------------------------------------------------------------------

def _old_transmission_curve(transm):
    """The transmission curve before the fix: tm_chop was the full transmission tm."""
    def curve(angsep, phi_n=360):
        _, tc_tm4 = type(transm).transmission_curve(transm, angsep=angsep, phi_n=phi_n)
        return tc_tm4, tc_tm4
    return curve


def _build_project_bus():
    bus = lifesim.Bus()
    bus.build_from_config(INSTRUMENT_CONFIG)
    inst = lifesim.Instrument(name='inst')
    bus.add_module(inst)
    transm = lifesim.TransmissionMapSBW(name='transm')
    bus.add_module(transm)
    for module in (lifesim.PhotonNoiseExozodi(name='exo'),
                   lifesim.PhotonNoiseLocalzodi(name='local'),
                   lifesim.PhotonNoiseStar(name='star'),
                   lifesim.PhotonNoiseThermal(name='mirror'),
                   lifesim.ElectronNoiseDarkCurrent(name='darkcurrent')):
        bus.add_module(module)
    for pair in (('inst', 'transm'), ('inst', 'exo'), ('inst', 'local'), ('inst', 'star'),
                 ('star', 'transm'), ('inst', 'mirror'), ('inst', 'darkcurrent')):
        bus.connect(pair)
    inst.apply_options()
    return bus, inst, transm


def _project_spectrum(transm_curve=None):
    with open(SOURCES) as f:
        sources = yaml.load(f, Loader=yaml.FullLoader)
    star, planet = sources['star'], sources['planet']
    bus, inst, transm = _build_project_bus()
    if transm_curve is not None:
        transm.transmission_curve = transm_curve(transm)
    edges = bus.data.inst['wl_bin_edges']
    path = os.path.join(os.path.dirname(SOURCES), planet['spectrum_file'])
    flux = load_planet_spectrum(spectrum_file=path, flux_units=planet['flux_units'],
                                wavelength_units='um', columns=tuple(planet['columns']),
                                observed_radius=planet['observed_radius'],
                                observed_distance=planet['observed_distance'],
                                distance=star['distance'], wl_range=(edges[0], edges[-1]))
    angsep = planet['separation'] / star['distance']
    snr, signal, noise = inst.get_spectrum(temp_s=star['temperature'], radius_s=star['radius'],
                                           distance_s=star['distance'], lat_s=star['latitude'],
                                           z=sources['exozodi']['z'], angsep=angsep,
                                           flux_planet_spectrum=flux, integration_time=3600.)
    tc, _ = transm.transmission_curve(angsep=angsep)
    return snr[1], signal, noise, np.squeeze(tc, axis=1)


@pytest.mark.skipif(not (os.path.exists(INSTRUMENT_CONFIG) and os.path.exists(SOURCES)),
                    reason='project configuration not available')
def test_project_snr_scales_by_std_over_rms():
    snr_new, signal_new, noise_new, tc_new = _project_spectrum()
    snr_old, signal_old, noise_old, tc_old = _project_spectrum(_old_transmission_curve)

    # old curve is the full transmission, new one its modulated part
    np.testing.assert_allclose(tc_new, tc_old - tc_old.mean(-1, keepdims=True), atol=1e-15)

    mod_factor = np.sqrt(((tc_old - tc_old.mean(-1, keepdims=True)) ** 2).mean(-1)
                         / (tc_old ** 2).mean(-1))
    np.testing.assert_allclose(noise_new, noise_old, rtol=1e-12)
    np.testing.assert_allclose(signal_new, signal_old * mod_factor, rtol=1e-10)
    np.testing.assert_allclose(snr_new, snr_old * mod_factor, rtol=1e-10)

    # RMS / std is 1.5 - 2.1 for this configuration
    assert np.all((1 / mod_factor > 1.4) & (1 / mod_factor < 2.2))
    print('\nRMS/std per bin: %.3f - %.3f; bulk SNR(1 h) old %.4f, new %.4f'
          % ((1 / mod_factor).min(), (1 / mod_factor).max(),
             np.sqrt((snr_old ** 2).sum()), np.sqrt((snr_new ** 2).sum())))


def test_inline_snr_scales_by_std_over_rms():
    """Same as above with an inline configuration and a flat spectrum (no project files)."""
    def spectrum(curve=None):
        bus, inst, transm = _sbw_bus()
        for module in (lifesim.PhotonNoiseExozodi(name='exo'),
                       lifesim.PhotonNoiseLocalzodi(name='local'),
                       lifesim.PhotonNoiseStar(name='star')):
            bus.add_module(module)
        for pair in (('inst', 'exo'), ('inst', 'local'), ('inst', 'star'), ('star', 'transm')):
            bus.connect(pair)
        if curve is not None:
            transm.transmission_curve = curve(transm)
        wl = bus.data.inst['wl_bins']
        flux = [wl * u.meter, np.full_like(wl, 1e9) * u.photon / u.second / u.meter ** 3]
        snr, signal, noise = inst.get_spectrum(temp_s=5778., radius_s=1., distance_s=10.,
                                               lat_s=0.78, z=1., angsep=0.15,
                                               flux_planet_spectrum=flux,
                                               integration_time=3600.)
        tc, _ = transm.transmission_curve(angsep=0.15)
        return snr[1], noise, np.squeeze(tc, axis=1)

    snr_new, noise_new, _ = spectrum()
    snr_old, noise_old, tc_old = spectrum(_old_transmission_curve)
    mod_factor = tc_old.std(-1) / np.sqrt((tc_old ** 2).mean(-1))
    np.testing.assert_allclose(noise_new, noise_old, rtol=1e-12)
    np.testing.assert_allclose(snr_new, snr_old * mod_factor, rtol=1e-10)
