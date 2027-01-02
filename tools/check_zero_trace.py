"""Section 6.2: exact regression cases for E = 0 (Python 3.9+, lengths in mm).

Run python tools/check_zero_trace.py from the repository root. These checks
cover finite identities. The text proves the weak-limit, regularity, all-orders,
zero-circle, jump and cardinality statements analytically.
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


def second_frame(sharp, t, m, rho=Q(3, 4), p=Q(5, 12)):
    """Reproject sharp moments for depth ratio 2, then apply the second PSF."""
    s, z = 30*t, 30*t/m
    m2, _, r2 = optics(rho*s, z/2)
    scale, tx = m2/m, p/m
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


def rectangle(i, j):
    """Moments of the unit-mass rectangle [-1,1] x [-1/2,1/2]."""
    if i % 2 or j % 2:
        return Q(0)
    return Q(1, (i+1)*(j+1)*2**j)


def radial_test(raw, n, d2):
    """Integrate (1 - (x^2 + y^2)/d2)^n by its monomial expansion."""
    return sum(comb(n, b)*(-1/d2)**b * sum(
        comb(b, a)*raw[2*a, 2*(b-a)] for a in range(b+1))
        for b in range(n+1))


def check_peak_polynomial(b):
    """Expand V^(b)/((b+1)! u) and integrate powers of u exactly."""
    q = [Q((-1)**i * comb(b, i) * factorial(b+1+i),
           factorial(b+1)*factorial(i+1)) for i in range(b+1)]
    assert q[0] == 1
    assert all(sum(c / (i+j+2) for i, c in enumerate(q)) == 0
               for j in range(b))
    square = [Q(0)] * (2*b+1)
    for i, a in enumerate(q):
        for j, c in enumerate(q):
            square[i+j] += a*c
    integral = sum(c / (i+1) for i, c in enumerate(square))
    assert integral == Q(1, (b+1)**2)
    test = [a-c for a, c in zip(square+[Q(0)], [Q(0)]+square)]
    assert 0 < sum(c / (i+1) for i, c in enumerate(test)) <= integral
    return test


def check_intersection():
    """Finite witnesses for the four extra motions in the intersection."""
    r, atom = Q(3, 16), Q(1, 2)
    # Only the point mass contributes to the jump. Work in units of 1/pi.
    jump_pi = atom/r**2
    assert jump_pi == Q(128, 9) and jump_pi*r**2 == Q(1, 2)
    lam, rho, p = Q(2), Q(2), Q(1)
    branches = list(candidates(lam, rho, p, r))
    (_, (t0, m0), body0, _), = candidates(lam, rho, p, Q(0))
    assert body0 == (2, 0) and (30*t0, 30*t0/m0) == (45, 90)
    assert len({bz/bx for _, _, (bx, bz), _ in branches} | {Q(0)}) == 5

    for k in (2, 6, 10):
        indices = [(b-j, j) for b in range(k+1) for j in range(b+1)]
        point = {ij: Q(ij == (0, 0)) for ij in indices}
        mu = {ij: (rectangle(*ij) + point[ij])/2 for ij in indices}
        first = blur(mu, r)  # Actual sharp image at double focus, not mu.
        second = second_frame(first, t0, m0, rho, p)
        assert first[0, 0] == 1 and second[0, 0] == 4
        assert first[2, 0] - first[0, 2] == Q(1, 8)
        six = [[frame[ij] for ij in indices[:6]] for frame in (first, second)]
        assert recover(*six, 30*t0)[:3] == (lam, 4, rho)
        assert recover_body(*six, 30*t0)[1] == 0

        # Replace the atom by a small disk and correct the rectangle weight.
        eps = Q(1, 10**4)
        spot = {(i, j): eps**(i+j)*disk(i, j) for i, j in indices}
        gram = [[rectangle(i+a, j+b) for a, b in indices] for i, j in indices]
        c = solve(gram, [point[ij] - spot[ij] for ij in indices])
        assert sum(abs(w)/2**j for w, (_, j) in zip(c, indices)) < Q(1, 2)
        sharp = {(i, j): (spot[i, j] + rectangle(i, j) + sum(
            w*rectangle(i+a, j+b) for w, (a, b) in zip(c, indices)))/2
            for i, j in indices}
        assert sharp == mu == blur(first, r, inverse=True)
        for _, (t, m), _, _ in branches:
            assert blur(sharp, optics(30*t, 30*t/m)[2]) == first
            assert second_frame(sharp, t, m, rho, p) == second

        # Integrate the positive part of the odd test polynomial over the
        # disk of radius D. d2*disk() accounts for its area divided by pi.
        d2, n = Q(5, 4), k//2
        assert n % 2 == 1
        area = {(i, j): d2**(1+(i+j)//2)*disk(i, j) for i, j in indices}
        volume_pi = radial_test(area, n, d2)
        observed = radial_test(sharp, n, d2)
        assert volume_pi == d2/(n+1) and observed >= atom
        # Bounds on pi times the required peak. The chosen witness already
        # supplies atom/eps^2 from its small disk alone.
        assert atom/volume_pi == Q(2*(n+1), 5)
        assert atom/volume_pi <= observed/volume_pi <= atom/eps**2

        # A sharper bound from (1-u) Q_b(u)^2. Integrate over both the
        # radius-D disk and the actual finite-order witness.
        b = (k-2)//4
        poly = check_peak_polynomial(b)
        assert 2*(len(poly)-1) <= k
        def integral_over(raw):
            return sum(c / d2**j * sum(comb(j, a)*raw[2*a, 2*(j-a)]
                                       for a in range(j+1))
                       for j, c in enumerate(poly))
        assert integral_over(sharp) == integral_over(mu) >= atom
        assert 0 < integral_over(area) <= d2/(b+1)**2
        assert atom*(b+1)**2/d2 == Q(2*(b+1)**2, 5)
        assert atom*(b+1)**2/d2 <= integral_over(sharp)/integral_over(area)
        assert integral_over(sharp)/integral_over(area) <= atom/eps**2


def check_strict_defocus():
    """Example 10. Check the physical branch, both motions and the control."""
    lam, rho, p = Q(2), Q(3, 4), Q(5, 12)
    scale = lam*rho
    # For equal signs t=t0 is forbidden. For opposite signs, t=t0+t1*d,
    # m=m0+m1*d. Enforce rho*t > 1, m > 0 and t > lambda*m.
    t0, t1 = (1-scale)/(rho-scale), 2*scale/(scale-rho)
    m0, m1 = t0-1, t1-1
    assert t0 == Q(2, 3) < 1 and lam*m1 > t1 > 0 and m1 > 0
    lower = max((1/rho-t0)/t1, -m0/m1)
    upper = (t0-lam*m0)/(lam*m1-t1)
    assert (lower, upper) == (Q(1, 6), Q(2, 3))
    for d in (lower, upper):
        assert not list(candidates(lam, rho, p, 3*d))
    # Positive linear and quadratic coefficients give a strictly increasing slope.
    z0, z1 = 1-1/lam+(1-rho)*m0, (1-rho)*m1
    slope = tuple(30*c/p for c in (t0*z0, t0*z1+t1*z0, t1*z1))
    assert slope == (20, 156, 216)
    # Check just the rectangular background in the convolution identity:
    # sharp profiles h_2*Z and h_1*Z, with length unit 3/4 mm.
    r, q = Q(3, 4), Q(3, 2)
    cases = (
        (Q(1, 4), (50, Q(75, 2)), (120, 60), (r, Q(9, 8)), (1, Q(145, 2)), q),
        (Q(1, 2), (80, 60), (Q(480, 7), Q(240, 7)), (q, Q(9, 4)),
         (Q(5, 14), Q(380, 7)), r),
    )
    indices = [(n-j, j) for n in range(7) for j in range(n+1)]
    # Z has mass 48 on [-4,4] x [-3,3] before the 3/4 mm pushforward.
    base = {(i, j): 48*3**i*Q(9, 2)**j*rectangle(i, j) for i, j in indices}
    assert (base[0, 0], base[2, 0], base[0, 2]) == (48, 144, 81)
    pairs = []
    for d, spacings, depths, radii, body, other_radius in cases:
        (signs, (t, m), motion, profiles), = candidates(lam, rho, p, 3*d)
        assert signs == (1, -1) and (t, m) == (t0+t1*d, m0+m1*d)
        assert (30*t, 30*rho*t) == spacings and (30*t/m, 30*t/(lam*m)) == depths
        assert tuple(frame[-1] for frame in profiles) == radii
        assert motion == body and motion[1]/motion[0] == sum(c*d**j for j, c in enumerate(slope))
        sharp = blur(base, other_radius)
        pairs.append((blur(sharp, radii[0]), second_frame(sharp, t, m)))
    assert pairs[0] == pairs[1]

    # Control H(x,y)=x^(-1/2) on the unit square, in dimensionless coordinates.
    control = [Q(2, (2*i+1)*(j+1)) for i, j in indices[:6]]
    mass, mx, my, mxx, mxy, myy = control
    assert mass == 2 and mxy*mass == mx*my
    assert mxx/mass-(mx/mass)**2 == Q(4, 45)
    assert myy/mass-(my/mass)**2 == Q(1, 12)


def check_quadratic_phases():
    """Check all modes of one finite three-prime packet without floating point."""
    primes, peaks = (7, 11, 13), (-2, 1, -3)
    shifts = [sign*a-1 for a in (1, 2) for sign in (1, -1)]
    assert shifts == [0, *peaks]
    modulus = primes[0]*primes[1]*primes[2]
    steps = [modulus//p for p in primes]
    modes, gamma = [], Q(1, 2)
    for p, d, peak in zip(primes, steps, peaks):
        m = (p+1)//2
        modes.append(range(1-m, m))
        energy = sum((1-Q(abs(n), m))**2 for n in modes[-1])/p
        assert energy == Q(2*m*m+1, 3*m*p)
        gamma *= energy
        for t in shifts:
            c = (t-peak)*d % p
            assert (c == 0) == (t == peak)
            if c:
                # Count phase differences in the squared Gauss sum. The equal
                # counts on all roots cancel, leaving p copies of the unit root.
                for b in range(p):
                    phases = [(c*n*n+b*n) % p for n in modes[-1]]
                    counts = [0]*p
                    for x, y in product(phases, repeat=2):
                        counts[(x-y) % p] += 1
                    assert counts == [2*p-1] + [p-1]*(p-1)
    assert gamma >= Q(1, 54)
    frequencies = set()
    for mode in product(*modes):
        terms = [d*n for d, n in zip(steps, mode)]
        frequency = sum(terms)
        frequencies.add(frequency % modulus)
        # The input phase at -1 acquires sign*a*S^2/D turns, i.e. (t+1)
        # times the sum of the three separate phases d_j*n_j^2/p_j mod 1.
        assert (frequency**2-sum(x*x for x in terms)) % modulus == 0
    assert len(frequencies) == modulus


def check_compensation():
    """Double the complex coefficients so both components are integers."""
    u = [(2, 0), (2, 1), (2, 2), (0, 2), (0, 1)]
    expected = {
        1: [(2, 0), (2, -1), (3, 0), (2, 0), (2, 1), (1, 0)],
        2: [(2, 0), (2, 1), (2, 0), (1, 0), (2, -1), (2, 0), (1, 0)],
    }
    for a in (1, 2):
        pad = [(0, 0)]*a
        # u_j - i*u_(j-a) belongs to the same sector for both disk radii.
        coeffs = [(x+v, y-z) for (x, y), (z, v) in zip(u+pad, pad+u)]
        assert coeffs == expected[a]
        assert all(x > 0 and x >= 2*abs(y) for x, y in coeffs)
    # Uniform margin in the high-frequency test. The tail after step j
    # equals delta_j, whose largest value occurs at j=1.
    assert Q(1, 432)-Q(3, 2)*Q(1, 2**15) > Q(1, 500)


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
    check_intersection()
    check_strict_defocus()
    check_quadratic_phases()
    check_compensation()
    for b in range(13):
        check_peak_polynomial(b)
    check_boundaries()
    print("E=0 checks passed: J1 brackets, one and five motions, degree-6 Gram "
          "compensation, equal depths and discrete reconstruction.")
    print("Intersection example: four extra motions, both frames at orders "
          "2, 6 and 10, jump coefficient, linear and quadratic peak bounds verified.")
    print("Strict defocus: optical branch, slopes, background moments, control "
          "variances, 7/11/13 Gauss and CRT identities and compensation coefficients verified.")
