"""Exact checks for Section 6.2. Run with Python 3.9+ from the repository root."""
from fractions import Fraction as Q
from math import isqrt


def root(x):
    """Use only exact positive or zero rational roots in these test cases."""
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert y * y == x
    return y


def optics(s, z, f=30, radius=3):
    """Sensor and object distances in mm. Return magnification and disk PSF."""
    m = s / z
    delta = s / f - 1 - m
    v = f * z / (z - f)
    assert s > f and z > f and Q(1, f) == 1 / v + 1 / z
    assert delta == s / v - 1
    return m, delta, radius * abs(delta)


def observe(s, z, tx, ty, gain=1):
    """Integrate six raw moments over three projected disks convolved with a disk.

    Source disks have radius one mm. Omit the same factor pi in every moment.
    Normalize nothing per frame. A unit disk has variance 1/4 on either axis.
    """
    m, _, r = optics(s, z)
    moments = [Q(0)] * 6
    for x, y, brightness in ((-3, 1, 2), (2, 4, 1), (6, -2, 3)):
        u, v = m * (x - tx), m * (y - ty)
        mass = gain * brightness * m**2 / s**2
        variance = (m**2 + r**2) / 4
        for j, value in enumerate((1, u, v, u*u + variance, u*v, v*v + variance)):
            moments[j] += mass * value
    return moments


def features(raw):
    mass, mx, my, mxx, mxy, myy = raw
    x, y = mx / mass, my / mass
    xx, xy, yy = mxx / mass - x*x, mxy / mass - x*y, myy / mass - y*y
    dev2 = (xx - yy)**2 / 2 + 2 * xy**2
    hu = ((mxx - myy - mass * (x*x - y*y))**2 +
          4 * (mxy - mass * x*y)**2) / mass**4
    assert hu * mass**2 == 2 * dev2
    return mass, (x, y), (xx, xy, yy), dev2, hu


def recover(first, second, s1):
    a, q, _, dev1, hu1 = features(first)
    b, p, _, dev2, hu2 = features(second)
    lam = root(b / a)
    scale = root(root(dev2 / dev1))
    rho = root(root(hu2 / hu1))
    assert scale == lam * rho
    w = tuple((x - y / scale) / s1 for x, y in zip(q, p)) + (1 - 1 / lam,)
    return lam, scale, rho, w


def check_recovery():
    s1, z1 = Q(39), Q(150)
    m1, _, r1 = optics(s1, z1)
    for sign in (-1, 1):
        first = observe(s1, z1, 0, 0, sign)
        for tx, ty, tz in ((3, -2, 30), (-2, 8, -15), (3, 1, 0), (0, 0, 0)):
            z2 = z1 - tz
            for s2 in map(Q, (35, 39, 40, 43)):
                second = observe(s2, z2, tx, ty, sign)
                m2, _, r2 = optics(s2, z2)
                lam, scale, rho, w = recover(first, second, s1)
                assert (lam, scale, rho) == (z1 / z2, m2 / m1, s2 / s1)
                assert w == (tx / z1, ty / z1, tz / z1)
                delta = (r2**2 - scale**2 * r1**2) / 4
                expected = tuple(scale**2 * v + d for v, d in
                                 zip(features(first)[2], (delta, 0, delta)))
                assert features(second)[2] == expected
                # Additional unknown photometric gain gamma = 121/100.
                biased = [x * Q(121, 100) for x in second]
                assert recover(first, biased, s1)[:3] == (lam * Q(11, 10), scale, rho * Q(10, 11))


def check_sign_ambiguity():
    s1, z1, tx = Q(40), Q(120), Q(8, 7)
    m1, d1, r1 = optics(s1, z1)
    assert (m1, d1, r1) == (Q(1, 3), 0, 0)
    for s, z, sign, e, ratio in ((Q(40), Q(800, 7), -1, Q(1, 5), Q(441, 400)),
                                 (Q(41), Q(820, 7), 1, Q(2, 5), Q(1764, 1681))):
        m, d, r = optics(s, z)
        scale = m / m1
        # The map and kernel coincide for every source point after gain removal.
        assert (scale, -m * tx, r) == (Q(21, 20), Q(-2, 5), Q(1, 20))
        assert d == Q(sign, 60) and tx / (z1 - z) == e
        assert m * (z1 - z) == 30 * (scale - 1 + scale * d1 - d)
        assert (z1 / z)**2 == ratio
        # With absolute photometry the same two motions can be separated.
        assert recover(observe(s1, z1, 0, 0), observe(s, z, tx, 0), s1)[3][2] == 1 - z / z1


def check_disk_cumulants():
    """Optional radius recovery in Section 6.2, independent of the six-moment solution."""
    def cumulants(p, r):
        # Convolution of two centered disks. The mixed fourth moment occurs six times.
        var = (p**2 + r**2) / 4
        fourth = (p**4 + r**4) / 8 + 6 * p**2 * r**2 / 16
        return var, fourth - 3 * var**2

    scale, p, r1 = Q(21, 20), Q(2, 5), Q(1, 10)
    v1, k1 = cumulants(p, r1)
    for r2 in (Q(0), Q(1, 20), scale * r1, Q(1, 4)):
        v2, k2 = cumulants(scale * p, r2)
        a = 4 * (v2 - scale**2 * v1)
        b = -16 * (k2 - scale**4 * k1)
        if a:
            assert (b / a + a) / 2 == r2**2
            assert (b / a - a) / (2 * scale**2) == r1**2
        else:
            assert b == 0 and r2 == scale * r1


def check_disk_exchange():
    a, z1, z2 = Q(9, 10), Q(150), Q(120)
    assert optics(Q(75, 2), z1)[2] == 0
    profiles, slopes = [], []
    for s, tx in ((Q(3600, 101), Q(101, 30)), (Q(4400, 101), Q(303, 110))):
        m, _, r = optics(s, z2)
        p = m * a
        # A profile consists of its center, flux / pi and unordered kernel radii.
        profiles.append((-m * tx, p**2 / s**2, sorted((p, r))))
        slopes.append(tx / (z1 - z2))
    assert profiles[0] == profiles[1] == (-1, (a / z2)**2, [Q(27, 101), Q(33, 101)])
    assert slopes[0] != slopes[1]


def ellipse_pair(s1, s2, z1, z2, tx, axes=(Q(1, 3), Q(3, 5)), brightness=1):
    """Project a uniform ellipse with given *first-image* sharp semiaxes.

    The physical semiaxes stay fixed within each pair. A profile specifies the
    entire image by center, sharp semiaxes, irradiance and disk PSF radius.
    """
    m1 = s1 / z1
    a, b = (axis / m1 for axis in axes)
    raws, profiles = [], []
    for s, z, shift in ((s1, z1, 0), (s2, z2, tx)):
        m, _, r = optics(s, z)
        x, p, q = -m * shift, m * a, m * b
        intensity = brightness / s**2
        mass = intensity * p * q  # omit pi, as in observe()
        profiles.append((x, p, q, intensity, r))
        raws.append(tuple(mass * value for value in
                          (1, x, 0, x*x + (p*p + r*r) / 4, 0, (q*q + r*r) / 4)))
    return raws, profiles


def recover_body(first, second, s1, f=30, radius=3):
    """Recover metric translation from the two sets of six moments when possible."""
    lam, scale, rho, w = recover(first, second, s1)
    s2 = rho * s1
    a1, a2 = s1 / f - 1, s2 / f - 1
    delta = a2 - scale * a1
    xx1, _, yy1 = features(first)[2]
    xx2, _, yy2 = features(second)[2]
    e = 2 * (xx2 + yy2 - scale**2 * (xx1 + yy1)) / radius**2
    if not delta:
        assert e == 0
        return delta, e, None
    m1 = (a2 + scale * a1 - e / delta) / (2 * scale)
    z1 = s1 / m1
    z2 = z1 / lam
    _, _, r1 = optics(s1, z1, f, radius)
    _, _, r2 = optics(s2, z2, f, radius)
    assert e == (r2**2 - scale**2 * r1**2) / radius**2
    t = tuple(z1 * v for v in w)
    body = (t[0], t[1], t[2] - (s2 - s1))
    return delta, e, (s2, m1, z1, z2, t, body)


def check_body_recovery():
    s1, s2 = Q(40), Q(45)
    # Opposite signed defocus, zero trace residual, unique metric solution.
    z1, z2, tx = Q(320, 3), Q(100), Q(20, 3)
    raws, _ = ellipse_pair(s1, s2, z1, z2, tx)
    assert [features(raw)[1] for raw in raws] == [(0, 0), (-3, 0)]
    assert recover(*raws, s1)[:2] == (Q(16, 15), Q(6, 5))
    assert recover_body(*raws, s1) == (
        Q(1, 10), 0, (s2, Q(3, 8), z1, z2, (tx, 0, tx), (tx, 0, Q(5, 3))))

    # Same scale ratios, nonzero trace residual and mixed moment.
    z1, z2 = Q(120), Q(225, 2)
    first, second = observe(s1, z1, 0, 0), observe(s2, z2, 3, -2)
    assert first[4] and second[4]
    assert recover(first, second, s1)[:2] == (Q(16, 15), Q(6, 5))
    assert recover_body(first, second, s1) == (
        Q(1, 10), Q(1, 100), (s2, Q(1, 3), z1, z2, (3, -2, Q(15, 2)), (3, -2, Q(5, 2))))

    # Focusing with a stationary sensor moves the lens center by five mm.
    z2 = Q(115)
    _, _, result = recover_body(first, observe(s2, z2, 0, 0), s1)
    assert result == (s2, Q(1, 3), z1, z2, (0, 0, 5), (0, 0, 0))


def check_body_ambiguity():
    s1, s2 = Q(40), Q(45)
    samples, slopes = [], []
    for z1, z2, tx in ((Q(96), Q(72), Q(6)), (Q(160), Q(120), Q(10)),
                       (Q(120), Q(90), Q(15, 2))):
        # Keep p^2+r1^2, q^2+r1^2 and the flux fixed while varying m1.
        # At the middle depth, r1 vanishes and the sharp ellipse is wider.
        if z1 == 120:
            sample = ellipse_pair(s1, s2, z1, z2, tx, (Q(5, 12), Q(13, 20)), Q(48, 65))
        else:
            sample = ellipse_pair(s1, s2, z1, z2, tx)
        raws, profiles = sample
        samples.append(sample)
        assert [features(raw)[1] for raw in raws] == [(0, 0), (-Q(15, 4), 0)]
        assert recover(*raws, s1) == (Q(4, 3), Q(3, 2), Q(9, 8), (Q(1, 16), 0, Q(1, 4)))
        assert recover_body(*raws, s1) == (0, 0, None)
        assert tx / (z1 - z2) == Q(1, 4)
        slopes.append(tx / (z1 - z2 - (s2 - s1)))
    # Reflect the first magnification about the in-focus value.
    m1 = s1 / 96
    k = (2 * (s1 / 30 - 1) - m1) / m1
    assert k == Q(3, 5) and (96 / k, 72 / k) == (160, 120)
    assert Q(6) / k == 10 and 35 - 19 / k == (1 / k - 1) * (s2 - s1)
    assert samples[0] == samples[1]  # identical full profiles in both frames
    assert samples[0][0] == samples[2][0] and samples[0][1] != samples[2][1]
    assert slopes == [Q(6, 19), Q(2, 7), Q(3, 10)]

    # Even the sign of a purely axial sensor displacement can be ambiguous.
    s1, s2 = Q(45), Q(90)
    axial = []
    for m1, expected_bz in ((Q(2, 5), Q(45, 4)), (Q(3, 5), -Q(15, 2))):
        z1 = s1 / m1
        z2 = z1 / 2
        raws, profiles = ellipse_pair(s1, s2, z1, z2, 0)
        axial.append(profiles)
        assert recover(*raws, s1) == (2, 4, 2, (0, 0, Q(1, 2)))
        assert recover_body(*raws, s1) == (0, 0, None)
        assert z1 - z2 - (s2 - s1) == expected_bz
    assert axial[0] == axial[1]


if __name__ == "__main__":
    check_recovery()
    check_disk_cumulants()
    check_sign_ambiguity()
    check_disk_exchange()
    check_body_recovery()
    check_body_ambiguity()
    print("Exact checks passed: 32 six-moment cases, gain errors, disk cumulants and both ambiguities.")
    print("Body checks passed: zero and nonzero trace residuals, stationary sensor, "
          "three equal-moment pairs, identical images and opposite axial directions.")
