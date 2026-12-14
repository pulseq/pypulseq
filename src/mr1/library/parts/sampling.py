# Follows mrseq (https://github.com/PTB-MR/mrseq), Apache-2.0, modified.
"""K-space sampling: Cartesian phase encoding orders, golden angles and spiral design."""

import numpy as np

import mr1.seq as pp
from mr1.library.parts.system import rasters

GOLDEN_ANGLE_HALF_CIRCLE = 0.618034 * np.pi
"""Golden angle for spokes on a half circle [rad]."""


def cartesian_phase_encoding(
    n_phase_encoding: int, acceleration: int = 1, n_fully_sampled_center: int = 0, n_per_shot: int | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Get undersampled Cartesian phase encoding steps in low-high order, and the fully sampled center.

    With `n_per_shot`, steps are added around the center until the number of steps is a multiple of it.
    """
    n_fully_sampled_center = min(n_fully_sampled_center, n_phase_encoding)
    positive = np.arange(0, n_phase_encoding // 2, acceleration)
    negative = -np.arange(acceleration, n_phase_encoding // 2 + 1, acceleration)
    center = np.arange(-n_fully_sampled_center // 2, -n_fully_sampled_center // 2 + n_fully_sampled_center)
    steps = np.unique(np.concatenate((negative, positive, center)))
    if n_per_shot:
        extended = np.arange(-n_phase_encoding, n_phase_encoding)
        extended = extended[np.argsort(np.abs(extended), kind='stable')]
        for step in extended:
            if len(steps) % n_per_shot == 0:
                break
            steps = np.unique(np.concatenate((steps, (step,))))
    return steps[np.argsort(np.abs(steps), kind='stable')], center


def variable_density_spiral(
    system: pp.Opts,
    n_interleaves: int,
    fov_coefficients: list[float],
    max_kspace_radius: float,
    limits_fraction: float = 0.9,
) -> np.ndarray:
    """Design a variable-density spiral; returns the gradient waveform [Hz/m].

    The FOV varies with the k-space radius as ``sum(c_i (k / k_max)**i)`` [Hargreaves, vdsmex]. The spiral
    uses the fraction `limits_fraction` of the gradient amplitude and slew rate limits of `system`.
    """
    if not 0 < limits_fraction <= 1:
        raise ValueError('limits_fraction must be in (0, 1]')
    max_slew = system.max_slew * limits_fraction
    max_grad = system.max_grad * limits_fraction
    raster = rasters(system).grad
    oversampling = 12
    dt = raster / oversampling
    angle = angular_velocity = radius = radial_velocity = 0.0
    angles, radii = [angle], [radius]
    while radius < max_kspace_radius:
        fov = sum(c * (radius / max_kspace_radius) ** i for i, c in enumerate(fov_coefficients))
        dfov = sum(
            i * c * (radius / max_kspace_radius) ** (i - 1) / max_kspace_radius
            for i, c in enumerate(fov_coefficients)
            if i > 0
        )
        max_radial_velocity = np.sqrt(
            min(1 / fov / raster, max_grad) ** 2 / (1 + (2 * np.pi * fov * radius / n_interleaves) ** 2)
        )
        if radial_velocity > max_radial_velocity:
            radial_acceleration = (max_radial_velocity - radial_velocity) / dt
        else:
            w = 2 * np.pi * fov / n_interleaves
            w2 = w**2
            a = radius**2 * w2 + 1
            b = 2 * w2 * radius * radial_velocity**2 + 2 * w2 / fov * dfov * radius**2 * radial_velocity**2
            c = (
                w2**2 * radius**2 * radial_velocity**4
                + 4 * w2 * radial_velocity**4
                + (2 * np.pi / n_interleaves * dfov) ** 2 * radius**2 * radial_velocity**4
                + 4 * w2 / fov * dfov * radius * radial_velocity**4
                - max_slew**2
            )
            discriminant = b**2 - 4 * a * c
            radial_acceleration = (-b + np.sqrt(discriminant)) / (2 * a) if discriminant >= 0 else -b / (2 * a)
            tangential = (
                2 * radial_velocity**2 + radius * radial_acceleration + dfov / fov * radius * radial_velocity**2
            )
            slew = radial_acceleration - w2 * radius * radial_velocity**2 + 1j * w * tangential
            if np.abs(slew) / max_slew > 1.0 + 1e-6:
                raise ValueError(f'Slew rate violation at radius {radius}.')
        angular_acceleration = (
            2 * np.pi / n_interleaves * dfov * radial_velocity**2
            + 2 * np.pi * fov / n_interleaves * radial_acceleration
        )
        angular_velocity += angular_acceleration * dt
        angle += angular_velocity * dt
        radial_velocity += radial_acceleration * dt
        radius += radial_velocity * dt
        angles.append(angle)
        radii.append(radius)
    keep = slice(round(oversampling / 2), len(radii), oversampling)
    radii_arr, angles_arr = np.array(radii)[keep], np.array(angles)[keep]
    n = 4 * (len(radii_arr) // 4)
    k = radii_arr[:n] * np.exp(1j * angles_arr[:n])
    return -np.diff(k, prepend=0) / raster
