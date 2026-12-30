"""Reproduce Fig. 3 and numerically check the Gaussian expansion residual.

All coordinates are normalized. The checks use synthetic analytic fields,
not measured camera data. Run with Python 3.9 or later.
"""
from math import atan, cos, degrees, exp, hypot, isclose, pi, sin


def check_figure():
    # The figure uses a=1, with twelve samples at 15,45,...,345 degrees.
    radius = 0.25
    angles = [i * pi / 180 for i in range(15, 360, 30)]
    normals = [(cos(t), sin(t)) for t in angles]
    points = [(radius * nx, radius * ny) for nx, ny in normals]
    count = len(points)
    print("图 3，a=1    逐点速度误差    通量/面积    航向角误差")
    for label, gain, shift, error in [
        ("a", 1, 0, 0), ("b", 2, 0, 0.25), ("c", 1, 0.1, 0.1)
    ]:
        vectors = [(gain * (x - shift), gain * y) for x, y in points]
        errors = [hypot(u-x, v-y) for (x, y), (u, v) in zip(points, vectors)]
        mean_radial = sum(nx*u + ny*v for (nx, ny), (u, v)
                          in zip(normals, vectors)) / count
        slope = mean_radial / radius
        center = [-sum(component) / (count * slope) for component in zip(*vectors)]
        heading = degrees(atan(hypot(*center)))
        flux_per_area = 2 * mean_radial / radius
        if not (all(isclose(e, error, abs_tol=1e-12) for e in errors)
                and isclose(flux_per_area, 2 * gain)
                and isclose(center[0], shift, abs_tol=1e-12)
                and isclose(center[1], 0, abs_tol=1e-12)
                and isclose(heading, degrees(atan(shift)), abs_tol=1e-12)):
            raise ValueError(f"图 3({label}) 复算不符")
        print(f"    ({label})           {errors[0]:.2f}          {flux_per_area:.2f}         {heading:.4f}°")


def check_residual():
    # Back-warp a smooth texture by an expanding similarity, convolve
    # numerically, and differentiate along a point path. The sampled
    # Gaussian is truncated at eight standard deviations on each axis.
    a, s = 0.8, 0.003
    mesh = [(i / 6, exp(-0.5 * (i / 6)**2)) for i in range(-48, 49)]
    weight = sum(w for _, w in mesh)**2

    def blurred(x, y, t, rate):
        sigma = (s + t * rate)**0.5
        scale = exp(-a * t)
        return sum(wx * wy * (1 + cos(scale * (12*(x-sigma*i) + 7*(y-sigma*j)) + 0.6))
                   for i, wx in mesh for j, wy in mesh) / weight

    dt, dx = 1e-5, 1e-4
    worst = 0
    for rate in (0, -0.003, 2*a*s, 0.009):
        for x, y in ((0, 0), (0.25, 0), (0.1, -0.15)):
            def along(t):
                return blurred(x*exp(a*t), y*exp(a*t), t, rate)

            measured = (along(dt) - along(-dt)) / (2*dt)
            laplacian = (sum(blurred(x+i, y+j, 0, rate)
                             for i, j in [(dx, 0), (-dx, 0), (0, dx), (0, -dx)])
                         - 4*along(0)) / dx**2
            predicted = (0.5*rate - a*s) * laplacian
            difference = abs(measured - predicted)
            worst = max(worst, difference)
            if difference > 1e-6 or (rate == x == y == 0 and abs(measured) < 0.1):
                raise ValueError((rate, x, y, measured, predicted))
    print(f"高斯核扩张残差的 12 个数值算例，最大绝对差 {worst:.3g}")


if __name__ == "__main__":
    check_figure()
    check_residual()
