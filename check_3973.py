"""Finite independent checks on PC-3973. No third-party imports or network reads."""

from fractions import Fraction as F
from math import erf, exp, factorial, fsum, pi, sin, sqrt


def gaussian_derivative(poly: list[F]) -> list[F]:
    # If h = g*poly this returns h'/g.
    out = [F(0)] * (len(poly) + 1)
    for i, coefficient in enumerate(poly):
        if i:
            out[i - 1] += i * coefficient
        out[i + 1] -= coefficient / 2
    return out


def gaussian_inner(left: list[F], right: list[F]) -> F:
    moments = [F(1), F(0)]
    for i in range(2, len(left) + len(right) - 1):
        moments.append(2 * (i - 1) * moments[i - 2])
    return sum(a * b * moments[i + j]
               for i, a in enumerate(left) for j, b in enumerate(right))


def hermite_dissipation() -> None:
    basis = [[F(1)]]
    for _ in range(17):
        basis.append(gaussian_derivative(basis[-1]))
    for n in range(15):
        # Apply h''+(eta*h)'/2 directly.
        generator = basis[n + 2].copy()
        for i, coefficient in enumerate(basis[n]):
            generator[i] += coefficient / 2
        for i, coefficient in enumerate(basis[n + 1]):
            generator[i + 1] += coefficient / 2
        assert generator == [-F(n, 2) * v for v in basis[n]] + [0, 0]
        for m in range(n + 1):
            expected = F(factorial(n), 2**n) if m == n else 0
            assert gaussian_inner(basis[m], basis[n]) == expected
        for j in range(3):
            if n:
                loss = -gaussian_inner(generator, basis[n+j])
                extra = basis[n+j+1]
                assert (j+2)*loss >= gaussian_inner(extra, extra)
            generator = gaussian_derivative(generator)
    print("Hermite orthogonality, generator and three dissipation levels verified through n=14")


def mixed_metric_and_jump() -> None:
    # Compute vertical flux by differentiating sqrt(det(g))*g^{-1} F
    # via the 2x2 adjugate. Compare with the shape-operator formula.
    for b in (F(-2), F(-1, 3), F(1), F(3, 2)):
        for e in (F(-2, 7), F(4), F(3, 5)):
            a, c = F(3), F(5)
            d, f = F(-4, 3), F(8, 5)
            det = a*c-b*b
            mean = (d*c+a*f-2*b*e)/(2*det)
            v, w = F(5, 3), F(-8, 11)
            x, y = (c*v-b*w)/det, (a*w-b*v)/det
            shape = (mean*v-d*x-e*y, mean*w-e*x-f*y)
            q = (f*v-e*w)/det-mean*x
            r = (d*w-e*v)/det-mean*y
            assert shape == (a*q+b*r, b*q+c*r)
            # Exact integral over a signed piecewise-constant 2-component density.
            values = [(F(i, 5), F((-1)**i, i + 2)) for i in range(8)]
            widths = [F(i+1, 13) for i in range(8)]
            mx = sum(length*u for length, (u, _) in zip(widths, values))
            my = sum(length*v for length, (_, v) in zip(widths, values))
            xx, yy, total = -mx/2, -my/2, F(0)
            for length, (u, v) in zip(widths, values):
                sx, sy = xx+length*u/2, yy+length*v/2
                total += length*(u*(c*sx-b*sy)+v*(a*sy-b*sx))/det
                xx, yy = xx+length*u, yy+length*v
            assert total == 0
    print("Mixed curvature flux and exact signed jump cancellation verified for 12 metrics")


def planar_mode() -> None:
    # Flat nonconstant mode parallel to k=(3,4). Tangential and normal
    # components are scalar coefficients of k/5 and i, respectively.
    q, mass, primitive = 5.0, 1.7, -0.9
    for a in (2**-8, 2**-12, 2**-16):
        error = 0.0
        for eta in (-3.0, -0.2, 0.0, 0.8, 2.4):
            s = a*q
            density = exp(-eta**2/4)/(2*sqrt(pi))
            jump = erf(eta/2)/2
            below = exp(s*s-s*eta)*(1+erf((eta-2*s)/2))/2
            above = exp(s*s+s*eta)*(1-erf((eta+2*s)/2))/2
            tangential = mass*(below-above)/2+primitive*density-s*primitive*(below+above)/2
            normal = mass*(below+above)/2-s*primitive*(below-above)/2
            target_t = -q*(eta*mass+primitive)/2
            target_n = -q*(mass*(eta*jump+2*density)+primitive*jump)
            error = max(error, abs((tangential-mass*jump-primitive*density)/a-target_t),
                        abs((normal-mass/2)/a-target_n))
        assert error < 160*a
        print(f"Flat Fourier mode a={a:.8g}, max first variation error={error:.6g}")


def circular_probability() -> None:
    # Integrate in the direction of isotropic Gaussian displacement.
    n = 16384
    step = pi/(2*n)
    for ratio in (0.1, 0.05, 0.025, 0.0125):
        lost = step/pi * fsum(exp(-(sin((i+0.5)*step)/ratio)**2) for i in range(n))
        coefficient = lost/ratio
        limit = 1/(2*sqrt(pi))
        assert 0 < coefficient-limit < 0.08*ratio**2
        print(f"Circle a/R={ratio:.4g}, normalized deficit={coefficient:.9g}, limit={limit:.9g}")


if __name__ == "__main__":
    hermite_dissipation()
    mixed_metric_and_jump()
    planar_mode()
    circular_probability()
