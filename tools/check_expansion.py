"""Check Figs. 3 and 4, weak expansion and the Gaussian expansion residual.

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


def check_weak_expansion():
    # Keep the ratio of a constant velocity bias to expansion rate fixed.
    q = (0.12, -0.05)
    for a in (1, 0.1, 0.01, 0.001):
        bias = (a*q[0], a*q[1])
        center = tuple(-e/a for e in bias)
        if not (isclose(hypot(*bias), 0.13*a)
                and isclose(atan(hypot(*center)), atan(0.13))):
            raise ValueError((a, bias, center))
    print(f"弱扩张算例，速度误差从 0.13 降至 0.00013，航向偏差恒为 {degrees(atan(0.13)):.4f}°")


def check_split():
    # Bisection brackets the positive root. The root count follows from
    # concavity in the text, not from discrete sampling of the field.
    lo, hi = pi/2, 2.0
    for _ in range(52):
        t = (lo + hi) / 2
        if t < 2*sin(t):
            lo = t
        else:
            hi = t
    root = (lo + hi) / 2
    if not isclose(root, 1.89549427, abs_tol=5e-9):  # Fig. 4, rounded to eight decimals
        raise ValueError(root)
    for eps in (0.1, 0.01, 0.001):
        def horizontal(x):
            return x - 2*eps*sin(x/eps)

        dx = eps * 1e-5
        indices = []
        for x in (-eps*root, 0., eps*root):
            slope = (horizontal(x+dx)-horizontal(x-dx)) / (2*dx)
            if abs(horizontal(x)) > 1e-12 or not isclose(slope, 1-2*cos(x/eps), abs_tol=1e-9):
                raise ValueError((eps, x, slope))
            indices.append(1 if slope > 0 else -1)
        if indices != [1, -1, 1] or not isclose(abs(horizontal(eps*pi/2)-eps*pi/2), 2*eps):
            raise ValueError((eps, indices))
    print(f"零点分裂算例，正根 t* = {root:.8f}，三个指数为 {indices}，和为 {sum(indices)}")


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
    check_weak_expansion()
    check_split()
    check_residual()
