"""Section 6.2: exact regression cases for E = 0 (Python 3.9+, lengths in mm).

Run python tools/check_zero_trace.py from the repository root. Finite checks do
not replace the all-orders, spectral-zero or cardinality proofs in the text.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

from check_thin_lens import ellipse_pair, optics, recover, recover_body


def physical_pair(t, m, lam, rho, p):
    """Reproject one fixed physical target in both frames; p is lateral (x only)."""
    s = 30*t
    z = s/m
    tx = p/m
    raw, images = ellipse_pair(s, rho*s, z, z/lam, tx, (Q(1), Q(1, 2)), s*s)
    assert recover(*raw, s)[:3] == (lam, lam*rho, rho)
    assert recover_body(*raw, s)[1] == 0
    bz = z - z/lam - (rho*s - s)
    assert m*bz == s*(1 - 1/lam - (rho - 1)*m)
    return (tx, bz), images


def candidates(lam, rho, p, r):
    """Enumerate both signed disk radii (aperture radius 3, focal length 30)."""
    scale = lam*rho
    for a, b in product((-1, 1) if r else (0,), repeat=2):
        d1, d2 = a*r/3, b*scale*r/3
        t = (d2 - scale*d1 + 1 - scale)/(rho - scale)
        m = t - 1 - d1
        if t <= max(1, 1/rho) or not 0 < m < min(t, t/lam):
            continue
        assert optics(30*t, 30*t/m)[1:] == (d1, r)
        assert optics(30*rho*t, 30*t/(lam*m))[1:] == (d2, scale*r)
        body, images = physical_pair(t, m, lam, rho, p)
        yield (a, b), (t, m), body, images


def j1_sign(x):
    """Bracket J1(x) by consecutive partial sums of its alternating series."""
    term = total = x/2
    for n in range(1, 22):
        term *= -x*x/(4*n*(n+1))
        total += term
    assert x < 8 and total*(total-term) > 0  # tail decreases, signs agree
    return 1 if total > 0 else -1


def check_unique():
    # Consecutive zeros including 0 are > pi apart by Sturm comparison
    # for sqrt(x)*J1(x). The two brackets end before 3*pi.
    endpoints = [Q(x, 10**6) for x in (3831705, 3831706, 7015586, 7015587)]
    assert list(map(j1_sign, endpoints)) == [1, -1, -1, 1]
    bound = Q(3, 4)*endpoints[1]/endpoints[2]
    assert bound < Q(409629, 10**6) < Q(1, 2)
    args = Q(2), Q(3, 4), Q(5, 12)
    # Same-sign t=2/3 is forbidden. Opposite signs require rho*t>1, hence r>1/2.
    assert not list(candidates(*args, Q(0)))
    assert not list(candidates(*args, Q(1, 2)))
    (signs, params, body, images), = candidates(*args, Q(3, 4))
    assert (signs, params, body) == ((1, -1), (Q(5, 3), Q(5, 12)), (1, Q(145, 2)))
    assert [frame[-1] for frame in images] == [Q(3, 4), Q(9, 8)]


def check_five():
    # The proof in the text excludes all positive radii except 3/16.
    expected = {
        (1, 1): ((Q(3, 2), Q(7, 16)), (Q(16, 7), Q(45, 7))),
        (-1, -1): ((Q(3, 2), Q(9, 16)), (Q(16, 9), -5)),
        (1, -1): ((Q(7, 4), Q(11, 16)), (Q(16, 11), Q(-315, 22))),
        (-1, 1): ((Q(5, 4), Q(5, 16)), (Q(16, 5), Q(45, 2))),
        (0, 0): ((Q(3, 2), Q(1, 2)), (2, 0)),
    }
    profiles, branches, directions = set(), {}, set()
    for r in (Q(3, 16), Q(0)):
        for signs, params, body, images in candidates(Q(2), Q(2), Q(1), r):
            branches[signs] = params, body
            directions.add(body[1]/body[0])
            # For double focus, put the entire first-frame disk into the target.
            # Its projected radius scales with the ellipse in frame two.
            hidden = Q(0) if r else Q(3, 16)
            assert all(not psf or not hidden for *_, psf in images)
            profiles.add(tuple((x, a, b, intensity, psf + hidden*4**i)
                               for i, (x, a, b, intensity, psf) in enumerate(images)))
    assert branches == expected and len(directions) == 5 and len(profiles) == 1


def solve(matrix, rhs):
    """Exact elimination for matrices with nonzero leading principal minors."""
    rows = [list(row) + [v] for row, v in zip(matrix, rhs)]
    for i, row in enumerate(rows):
        pivot = row[i]
        assert pivot
        row[:] = [v / pivot for v in row]
        for j, other in enumerate(rows):
            if j != i and other[i]:
                other[:] = [v - other[i]*w for v, w in zip(other, row)]
    return [row[-1] for row in rows]


def disk(i, j):
    """Integral of x^i y^j on the unit disk with mass 1."""
    if i % 2 or j % 2:
        return Q(0)
    n = (i+j)//2
    return Q(factorial(i)*factorial(j),
             4**n * factorial(i//2)*factorial(j//2)*factorial(n+1))


def blur(raw, r, inverse=False):
    """Convolve or triangularly deconvolve raw moments, sorted by total degree."""
    out = {}
    source = out if inverse else raw
    for i, j in sorted(raw, key=sum):
        extra = sum(comb(i, a)*comb(j, b)*r**(a+b)*disk(a, b)*source[i-a, j-b]
                    for a in range(0, i+1, 2) for b in range(0, j+1, 2) if a+b)
        out[i, j] = raw[i, j] - extra if inverse else raw[i, j] + extra
    return out


def second_frame(sharp, t, m):
    """Reproject first-example sharp moments before applying the second PSF."""
    s, z = 30*t, 30*t/m
    m2, _, r2 = optics(Q(3, 4)*s, z/2)
    scale, tx = m2/m, Q(5, 12)/m
    second = {(i, j): 4 * scale**j * sum(
        comb(i, a)*scale**a*(-m2*tx)**(i-a)*sharp[a, j] for a in range(i+1))
        for i, j in sharp}  # mass ratio lambda^2
    return blur(second, r2)


def check_gram():
    # First example: a unit-mass sharp ellipse with semiaxes 1 and 1/2.
    def ellipse(i, j):
        return disk(i, j) / 2**j

    indices = [(n-j, j) for n in range(7) for j in range(n+1)]
    clean = {ij: ellipse(*ij) for ij in indices}
    first = blur(clean, Q(3, 4))
    second = second_frame(clean, Q(5, 3), Q(5, 12))
    gram = [[ellipse(i+a, j+b) for a, b in indices] for i, j in indices]
    for step in (Q(-1, 10**6), Q(1, 10**6)):
        d = Q(1, 4) + step
        t, m = Q(2, 3) + 4*d, 3*d - Q(1, 3)
        (bx, bz), _ = physical_pair(t, m, Q(2), Q(3, 4), Q(5, 12))
        assert bz / bx != Q(145, 2)
        desired = blur(first, 3*d, inverse=True)
        c = solve(gram, [desired[ij] - clean[ij] for ij in indices])
        # On the ellipse |x| <= 1, |y| <= 1/2, so the multiplier stays positive.
        bound = sum(abs(w)/2**j for w, (_, j) in zip(c, indices))
        assert 0 < bound < Q(39, 100)
        adjusted = {(i, j): ellipse(i, j) + sum(
            weight*ellipse(i+a, j+b) for weight, (a, b) in zip(c, indices))
            for i, j in indices}
        assert adjusted != clean and blur(adjusted, 3*d) == first
        assert second_frame(adjusted, t, m) == second


def check_boundaries():
    for rho in (Q(6, 5), Q(1)):
        motions, profiles = [], []
        for s in (Q(40), Q(45)):
            t = s/30
            body, images = physical_pair(t, t-(rho+1)/(2*rho), Q(1), rho, 1/rho)
            motions.append(body)
            profiles.append(images)
        assert profiles[0] == profiles[1] and motions[0] != motions[1]
        slopes = {bz / bx for bx, bz in motions}
        assert len(slopes) == 2 if rho != 1 else slopes == {0}

    # A finite 3-by-4 grid admits exact recovery from a subset of order <=5.
    grid = list(product(range(3), range(4)))
    values = [Q(1+x*x+2*x*y+y, 17) for x, y in grid]
    matrix = [[Q(x**i * y**j) for x, y in grid] for i, j in grid]
    raw = [sum(a*b for a, b in zip(row, values)) for row in matrix]
    assert solve(matrix, raw) == values


if __name__ == "__main__":
    check_unique()
    check_five()
    check_gram()
    check_boundaries()
    print("E=0 checks passed: J1 brackets, one and five motions, degree-6 Gram "
          "compensation in both frames, equal depths and discrete reconstruction.")
