"""Exact synthetic checks for the moment identities and focus breathing example.

Run with Python 3.9+. Project disjoint constant-contrast rectangles, integrate
their moments analytically and convolve with finite sums of point masses.
These checks do not model sensor sampling or validate a physical lens.
"""
from fractions import Fraction as F


def require(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: {actual} != {expected}")


# Coordinates in the first camera frame, plane depth 10.
PATCHES = ((-3, -1, 0, 3, 2), (0, 4, -2, 1, 1), (1, 2, 2, 4, -3))
SHARP = ((0, 0, F(1)),)
EVEN = ((-1, 0, F(1, 2)), (1, 0, F(1, 2)))
ASYMMETRIC = ((-2, 0, F(1, 4)), (1, -1, F(1, 2)), (0, 2, F(1, 4)))
OFFSET = ((1, -1, F(1)),)


def image(motion, kernel, breathing=F(1), polarity=1):
    """Return a superposition of constant rectangles in normalized coordinates."""
    tx, ty, tz = motion
    scale = F(breathing) / (10 - tz)
    return tuple(((x0-tx)*scale + F(i, 100), (x1-tx)*scale + F(i, 100),
                  (y0-ty)*scale + F(j, 100), (y1-ty)*scale + F(j, 100),
                  polarity * intensity * weight)
                 for x0, x1, y0, y1, intensity in PATCHES
                 for i, j, weight in kernel)


def moments(rectangles, right=None):
    mass = mx = my = F(0)
    for x0, x1, y0, y1, intensity in rectangles:
        if right is not None:
            x1 = max(x0, min(x1, right))
        value = (x1-x0)*(y1-y0)*intensity
        mass += value
        mx += value*(x0+x1)/2
        my += value*(y0+y1)/2
    return mass, mx, my


def recover(first, second):
    from math import isqrt
    m1, x1, y1 = first
    m2, x2, y2 = second
    ratio = m2/m1
    scale = F(isqrt(ratio.numerator), isqrt(ratio.denominator))
    require(scale**2, ratio, "squared magnification")
    return scale*x1/m1 - x2/m2, scale*y1/m1 - y2/m2, scale-1


def check_translation():
    cases = 0
    for sign in (-1, 1):
        baseline = image((0, 0, 0), SHARP, polarity=sign)
        first = moments(image((0, 0, 0), EVEN, polarity=sign))
        require(first, moments(baseline), "first frame")
        for motion in [(1, -2, 3), (1, 2, -3), (-1, 2, 0), (0, 0, 0)]:
            clear = moments(image(motion, SHARP, polarity=sign))
            for kernel in (EVEN, ASYMMETRIC):
                second = moments(image(motion, kernel, polarity=sign))
                require(second, clear, "centered kernel")
                u, v, w = recover(first, second)
                tx, ty, tz = motion
                require((u, v, w), tuple(F(t, 10-tz) for t in motion), "motion")
                if tz:
                    require((u/w, v/w), (F(tx, tz), F(ty, tz)), "center")
                cases += 1
    print(f"等深投影与固定、帧间不同的居中核通过 {cases} 组精确有理数检查")


def check_limits():
    still = (0, 0, 0)
    clear = image(still, SHARP)
    m, x, y = moments(clear)
    require(moments(image(still, OFFSET)), (m, x+m/100, y-m/100), "offset")
    # The unblurred right edge touches the crop, so a blur tail is lost.
    cropped = moments(image(still, EVEN), right=F(2, 5))
    require(cropped[0] < m and cropped[1]/cropped[0] != x/m, True, "crop")
    print("偏心核移动质心，边界截断改变零阶矩和质心")


def check_breathing():
    # Build two independent images by projecting world points. Equality of
    # every rectangle and every weight implies equality everywhere.
    first = moments(image((0, 0, 0), EVEN))
    a = (F(10, 105), 0, F(10, 21))
    b = (F(10, 105), 0, F(10, 42))
    view_a = image(a, ASYMMETRIC)
    view_b = image(b, ASYMMETRIC, F(41, 40))
    require(view_a, view_b, "second frames")
    require((a[0]/a[2], b[0]/b[2]), (F(1, 5), F(2, 5)), "true centers")
    u, v, w = recover(first, moments(view_b))
    require((w+1, u/w, v/w), (F(21, 20), F(1, 5), 0), "apparent center")
    m, x, y = moments(view_b)
    k = F(41, 40)
    corrected = (m/k**2, x/k**3, y/k**3)
    require(recover(first, corrected), tuple(t/(10-b[2]) for t in b), "calibration")
    print("呼吸反例的两幅次帧完全相同，真实中心横坐标为 0.2 和 0.4，已知倍率可消歧")


if __name__ == "__main__":
    check_translation()
    check_limits()
    check_breathing()
