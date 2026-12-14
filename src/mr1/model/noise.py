"""Receiver noise applied after deterministic spin simulation."""

from __future__ import annotations

from dataclasses import dataclass

import torch


@dataclass(frozen=True)
class ReceiverNoise:
    """Independent circular complex Gaussian noise in raw ADC units.

    ``power_spectral_density`` is the total complex noise power per Hz in
    ADC-unit²/Hz, and ``bandwidth`` is the effective noise bandwidth [Hz].
    The convention is ``E[abs(n)**2] = PSD * bandwidth = rms**2``;
    each real quadrature has SD ``rms / sqrt(2)``. Both arguments may be
    tensors broadcastable to the ADC data, e.g. per-channel levels.

    The PSD includes receiver gain and digital scaling. Hold it fixed across
    geometries and RF schedules for the same calibrated receiver. Bandwidth is
    explicitly supplied: dwell alone does not specify a receiver filter. For
    ideal independent complex Nyquist samples, one possible convention is
    ``bandwidth = 1 / dwell``. This model does not simulate temporal filtering,
    coil covariance, sample correlations, or physiological noise.
    """

    power_spectral_density: float | torch.Tensor
    bandwidth: float | torch.Tensor

    @property
    def rms(self) -> torch.Tensor:
        """Complex RMS in ADC units, independent of the clean signal."""
        return self._rms()

    def _rms(self, device: torch.device | None = None) -> torch.Tensor:
        """Evaluate on one device in float64 before casting to the ADC precision."""
        parameters = (self.power_spectral_density, self.bandwidth)
        if any(isinstance(v, complex) or (isinstance(v, torch.Tensor) and v.is_complex()) for v in parameters):
            raise ValueError('PSD and bandwidth must be real')
        if device is None:
            device = next(
                (v.device for v in parameters if isinstance(v, torch.Tensor) and v.device.type != 'cpu'),
                torch.device('cpu'),
            )
        psd, bandwidth = torch.broadcast_tensors(
            *(torch.as_tensor(v, device=device, dtype=torch.float64) for v in parameters)
        )
        if not bool((torch.isfinite(psd) & (psd >= 0) & torch.isfinite(bandwidth) & (bandwidth > 0)).all()):
            raise ValueError('PSD must be finite and nonnegative; bandwidth must be finite and positive')
        # Separate roots also avoid underflow/overflow of the intermediate power.
        return psd.sqrt() * bandwidth.sqrt()

    def __call__(self, clean: torch.Tensor, *, generator: torch.Generator | None = None) -> torch.Tensor:
        """Add receiver noise to complex raw samples, preserving the clean-signal gradient."""
        if not clean.is_complex():
            raise ValueError('Receiver noise requires complex ADC data')
        rms = self._rms(clean.device).to(dtype=clean.real.dtype).broadcast_to(clean.shape)
        real = torch.randn(clean.shape, device=clean.device, dtype=clean.real.dtype, generator=generator)
        imag = torch.randn(clean.shape, device=clean.device, dtype=clean.real.dtype, generator=generator)
        return clean + torch.complex(real, imag) * (rms / 2**0.5)
