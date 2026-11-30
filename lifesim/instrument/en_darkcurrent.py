import numpy as np
from typing import Union

from lifesim.core.modules import ElectronNoiseDetectorModule


class ElectronNoiseDarkCurrent(ElectronNoiseDetectorModule):
    """
    This class simulates the dark current noise contribution of the detector to the interferometric
    measurement of LIFE.

    Every spectral bin of an output is read out by its own `pix_per_wl` detector pixels, so the
    dark current per spectral bin is `dc_per_pix * pix_per_wl`, independent of the number of
    spectral bins. This is the same model as in PHRINGE (`PHRINGE._get_dark_current_rate`, with
    the simulation running at the instrument's spectral resolving power, i.e. no resolution
    correction).
    """

    def __init__(self,
                 name: str):
        super().__init__(name=name)
        """
        Parameters
        ----------
        name : str
            Name of the module.
        """

    def noise(self,
              index: Union[int, type(None)]):
        """
        Simulates the amount of electron noise originating from the dark current of the detector
        leaking into the LIFE array measurement.

        Parameters
        ----------
        index: Union[int, type(None)]
            Specifies the planet for which to calculate the noise contribution. If an integer n is
            given, the noise will be calculated for the n-th row in the `data.catalog`. If `None`
            is given, the noise is caluculated for the parameters located in `data.single`.

        Returns
        -------
        dc_leak
            Dark current of the detector in [electron s-1] per wavelength bin and per output,
            i.e. `dc_per_pix * pix_per_wl` in every bin. The dark current is generated in the
            detector, so it is already an electron rate: it must not be multiplied by the quantum
            efficiency or the throughput. `Instrument` multiplies it by the integration time and by
            `num_outputs` (every output has its own pixels), like the other incoherent
            backgrounds.

        Raises
        ------
        ValueError
            If `dc_per_pix` is non-zero but `pix_per_wl` is not positive.

        Notes
        -----
        All of the following parameters are needed for the calculation of the dark current noise
        contribution and should be specified either in `data.catalog` or `data.single` or 'data.inst' or 'data.options'.

        data.inst['wl_bins'] : np.ndarray
            Central values of the spectral bins in the wavelength regime in [m].
        data.options.array['dc_per_pix'] : float
            Dark current per pixel in [electron s-1 px-1].
        data.options.array['pix_per_wl'] : float
            Number of detector pixels per spectral bin (and output) in [px].
        """

        # read data on detector
        dc_per_pix = self.data.options.array['dc_per_pix']
        pix_per_wl = self.data.options.array['pix_per_wl']

        if (dc_per_pix != 0) and not (pix_per_wl > 0):
            raise ValueError('dc_per_pix is set, but pix_per_wl is not positive. pix_per_wl is '
                             'required to compute the number of pixels per spectral bin.')

        # dark current of the pixels of one spectral bin, the same for every bin
        dc_leak = np.full(self.data.inst['wl_bins'].shape, dc_per_pix * pix_per_wl, dtype=float)

        return dc_leak
