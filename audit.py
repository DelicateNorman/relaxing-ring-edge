"""Independent density/flux resolvent experiment, without the Liouville transform."""

from math import sqrt, exp, pi
import numpy as np
from scipy.integrate import quad, solve_ivp


def insist(x, tag):
    if not x:
        raise ValueError(tag)


def rhs(x, y):
    U = x**-4
    D = y[0] - U**2
    return [U * (1 - 8 * x**-5) * y[0] / D, U / D]


def steady(edge=1.0):
    sol = solve_ivp(
        rhs,
        (edge, 4000),
        [2.0 * edge**-8, 0.0],
        method="DOP853",
        rtol=3e-13,
        atol=5e-15,
        dense_output=True,
    )
    insist(sol.success, "steady")
    return sol.sol


def bump(x):
    if abs(x - 2.5) >= 0.4:
        return 0.0
    return exp(-1 / (1 - ((x - 2.5) / 0.4) ** 2))


area = quad(bump, 2, 3, epsabs=1e-14, epsrel=1e-13)[0]


def pulse(x):
    v = (x - 2.5) / 0.4
    h = bump(x) / area
    return np.array([h, v * h, 0.0]), np.array([0.0, 0.0, h])


def laplace(sol, z, far):
    # r and w are transformed density and total flux variations.
    # Write w=Z*r+C and integrate inward from the outer decaying branch.
    def ode(x, values):
        R = sol(x)[0]
        U = x**-4
        D = R - U**2
        Rp = rhs(x, [R])[0]
        P = (U * (1 + 2 * z) - Rp - 8 * x**-9) / D
        Q = -(1 + z - 4 * x**-5) / D
        a, b = pulse(x)
        Z = values[0]
        return np.r_[
            -z - Z * P - Z * Z * Q, a - Z * (b - U * a) / D - Z * Q * values[1:]
        ]

    init = np.r_[sqrt(z * sol(far)[0] / (1 + z)), np.zeros(3)]
    for lft, rgt in ((far, 3.0), (3.0, 2.0), (2.0, 1.0)):
        res = solve_ivp(
            ode,
            (lft, rgt),
            init,
            method="DOP853",
            rtol=1e-11,
            atol=1e-14,
            max_step=0.02 if lft == 3 else np.inf,
        )
        insist(res.success, "impedance")
        init = res.y[:, -1]
    # w(1)=2z xi and r(1)=-(2+4z) xi.
    return sqrt(z / pi) * init[1:] / (2 * z + (2 + 4 * z) * init[0])


def jump(x, V, rho, j):
    v = x**-4 - V
    insist(rho > 0 and v > 0, "branch")
    insist(abs(v * rho + j) < 1e-12, "mass jump")
    insist(abs(v * j + rho**2 / 2) < 1e-12, "flux jump")


def test():
    u = 1 / 1.09**4
    v = u + 0.18
    jump(1.09, -0.18, 2 * v * v, -2 * v**3)
    for rho, j, speed, why in [
        (2 * v * v, 2 * v**3, -0.18, "mass jump"),
        (v * v, -(v**3), -0.18, "flux jump"),
        (2.0, 2.0, 1 + u, "branch"),
    ]:
        try:
            jump(1.09, speed, rho, j)
        except ValueError as e:
            insist(str(e) == why, "unexpected rejection")
            print("rejected", why)
        else:
            raise ArithmeticError("bad jump accepted")
    sol = steady()
    R, H = sol(4000)
    c = exp(-H) * sqrt(R / pi) / 2
    print("direct finite radius 4000", R, H, c)
    insist(abs(c - 0.16164747) < 1e-8, "steady coefficient")
    for eps in (1e-3, 1e-4, 1e-5):
        slope = (steady(1 + eps)(4000)[0] - steady(1 - eps)(4000)[0]) / (2 * eps)
        guess = -1 / (slope * sqrt(pi * R))
        print("static experiment", eps, slope, guess)
    insist(abs(guess - c) < 1e-8, "static slope")
    print("sqrt(z/pi) times displacement transform: mass one, mass zero, pure flux")
    for k in [2, 4, 6, 8, 10, 12]:
        z = 10.0**-k
        a = laplace(sol, z, 400)
        b = laplace(sol, z, 1600)
        insist(max(abs(a - b)) < 3e-8, "far-field truncation diagnostic")
        print(k, *["%.10g" % v for v in b], "cutoff shift %.3g" % max(abs(a - b)))
    insist(abs(b[0] + c) < 1e-6 and max(abs(b[1:])) < 1e-6, "tail diagnostic")


if __name__ == "__main__":
    test()
