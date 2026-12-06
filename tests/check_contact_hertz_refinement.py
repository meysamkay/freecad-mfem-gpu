# SPDX-License-Identifier: MIT
"""CPU Hertz reference solve with piecewise-constant pressure on square cells."""

import numpy as np


def rectangular_primitive(x, y):
    """Double primitive of 1/r. Each term extends to zero on its axis."""
    x_abs = np.where(x == 0, 1.0, np.abs(x))
    y_abs = np.where(y == 0, 1.0, np.abs(y))
    return x * np.arcsinh(y / x_abs) + y * np.arcsinh(x / y_abs)


def half_space_compliance(n, h, modulus):
    # Embed the two-sided, cell-integrated Green function for a linear convolution.
    offsets = np.arange(1 - n, n)
    x, y = h * offsets[:, None], h * offsets[None, :]
    lo_x, hi_x = x - h / 2, x + h / 2
    lo_y, hi_y = y - h / 2, y + h / 2
    influence = (rectangular_primitive(hi_x, hi_y) - rectangular_primitive(lo_x, hi_y)
                 - rectangular_primitive(hi_x, lo_y) + rectangular_primitive(lo_x, lo_y))
    shape = (2 * n, 2 * n)
    padded = np.zeros(shape)
    indices = offsets % (2 * n)
    padded[np.ix_(indices, indices)] = influence / (np.pi * modulus)
    kernel = np.fft.rfft2(padded)

    def apply(pressure):
        spectrum = np.fft.rfft2(pressure, s=shape, axes=(0, 1))
        return np.fft.irfft2(kernel * spectrum, s=shape, axes=(0, 1))[:n, :n]

    return apply


def solve_pressure(gap, compliance, penalty):
    # Minimize the complementary energy over nonnegative pressures. The largest
    # row sum bounds the Lipschitz constant of the symmetric compliance matrix.
    inverse_lipschitz = 1 / (np.max(compliance(np.ones_like(gap))) + 1 / penalty)
    pressure = np.zeros_like(gap)
    extrapolated = pressure
    acceleration = 1.0
    for iteration in range(1, 5001):
        gradient = gap + compliance(extrapolated) + extrapolated / penalty
        trial = np.maximum(0, extrapolated - inverse_lipschitz * gradient)
        deformed_gap = gap + compliance(trial)
        gradient = deformed_gap + trial / penalty
        violation = np.where(trial > 0, gradient, np.minimum(gradient, 0))
        error = np.max(np.abs(violation))
        if error <= 1e-10:
            return trial, deformed_gap, iteration, error
        next_acceleration = (1 + np.sqrt(1 + 4 * acceleration**2)) / 2
        extrapolated = trial + (acceleration - 1) / next_acceleration * (trial - pressure)
        pressure, acceleration = trial, next_acceleration
    raise RuntimeError(f"Hertz pressure equilibrium did not converge, KKT residual {error:g} mm")


def main():
    radius, indentation, modulus = 10.0, 0.1, 1000.0  # mm, mm, MPa
    contact_radius = np.sqrt(radius * indentation)
    peak_ref = 2 * modulus * contact_radius / (np.pi * radius)
    force_ref = 4 * modulus * contact_radius**3 / (3 * radius)
    print(f"Hertz reference radius={contact_radius:.9g} mm peak={peak_ref:.9g} MPa "
          f"force={force_ref:.9g} N penetration=0 mm")
    print("cells_per_axis h_mm penalty_MPa_per_mm peak_MPa load_N penetration_mm "
          "pressure_rel_L2 peak_rel_error load_rel_error KKT_mm iterations")
    errors = []
    for n in (17, 33, 65):
        h = 3 * contact_radius / n
        penalty = 40 * modulus / h
        x = h * (np.arange(n) - n // 2)
        radius_squared = x[:, None] ** 2 + x[None, :] ** 2
        gap = radius_squared / (2 * radius) - indentation
        compliance = half_space_compliance(n, h, modulus)
        pressure, deformed_gap, iterations, kkt = solve_pressure(gap, compliance, penalty)
        reference = peak_ref * np.sqrt(np.maximum(0, 1 - radius_squared / contact_radius**2))
        penetration = np.maximum(0, -deformed_gap)
        np.testing.assert_allclose(penetration, pressure / penalty, rtol=0, atol=1e-10)
        if np.any(pressure[[0, -1], :]) or np.any(pressure[:, [0, -1]]):
            raise RuntimeError("active contact touches the edge of the half-space grid")
        force, peak = pressure.sum() * h**2, pressure.max()
        pressure_error = np.linalg.norm(pressure - reference) / np.linalg.norm(reference)
        peak_error, force_error = abs(peak / peak_ref - 1), abs(force / force_ref - 1)
        print(f"{n} {h:.9g} {penalty:.9g} {peak:.9g} {force:.9g} {penetration.max():.9g} "
              f"{pressure_error:.9g} {peak_error:.9g} {force_error:.9g} {kkt:.9g} {iterations}")
        errors.append((pressure_error, peak_error, force_error, penetration.max()))

    errors = np.array(errors)
    # Cell centers cross the circular contact edge as the grid changes, so
    # sample-based and integrated errors can fluctuate between adjacent grids.
    if not (np.all(errors[-1, :3] < errors[0, :3]) and np.all(np.diff(errors[:, 3]) < 0)):
        raise RuntimeError("Hertz pressure, force or penetration failed to improve under refinement")
    if not np.all(errors[-1] < (0.01, 0.002, 0.002, 1e-4)):
        raise RuntimeError("finest Hertz grid exceeds a pressure, force or penetration tolerance")
    print("PASS CPU Hertz pressure, load and penetration refinement")


if __name__ == "__main__":
    main()
