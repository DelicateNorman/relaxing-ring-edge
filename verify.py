"""Enclose the ring-edge coefficient. See note for the analytic tail theorem."""

from flint import arb as R, ctx
import sympy as s


def need(ok, what):
    if not ok:
        raise ValueError(what)


def algebra():
    d, r = s.symbols("d r", positive=True)
    j = s.Symbol("j", real=True)

    # Relative speed d = drift minus interface speed; use j = -d r.
    def eq(x):
        return s.expand(x.subs({j: -d * r}).subs({r: 2 * d**2}))

    need(eq(d * r + j) == eq(d * j + r * r / 2) == 0, "jump")
    need(eq(d * (r**3 / 6 + j * j / 2) + j * r * r / 2 + d * r**3 / 12) == 0, "entropy")
    u, D, U1, z = s.symbols("u D U1 z")
    need(
        s.cancel(
            -z * U1
            - z**2 * u**2 / D
            + (z * z + (1 + U1) * z)
            + (1 + 2 * z) * z * u**2 / D
            - z * (1 + z) * (1 + u**2 / D)
        )
        == 0,
        "gauge",
    )
    need(s.expand((1 + U1) - (U1 - u * u / D) - 1 - u * u / D) == 0, "bulk energy")
    x, L = s.symbols("x ell", positive=True)
    power = s.limit((x - L) * x ** (-4) / (1 - (L / x) ** 8), x, L, dir="+") - 1
    need(s.simplify(power - (1 / (8 * L**3) - 1)) == 0, "power")
    print("moving jump, entropy, gauge and damping passed; edge power", power)


def enclosure(N):
    # Integrate in t=1-1/x. 0<=dF/dt<=2 by section 3.
    step = R(1) / N
    unit = R("0.5", "0.5")
    F = H = R(0)
    for k in range(N):
        y = R(N - k) / N
        d = (y**16 + 2 * F).sqrt()
        start_f = y * y * (y**8 + d)
        start_h = y * y / d
        t = step * unit
        Y = y - t
        hull = F + 2 * t
        # Enclose first and second t-derivatives over the whole step.
        D = (Y**16 + 2 * hull).sqrt()
        need(D > 0, "strict branch")
        Rho = Y**8 + D
        f = Y**2 * Rho
        dprime = (f - 8 * Y**15) / D
        fprime = -2 * Y * Rho + Y * Y * (dprime - 8 * Y**7)
        hprime = -2 * Y / D - Y * Y * dprime / (D * D)
        F += step * (start_f + step * fprime / 2)
        H += step * (start_h + step * hprime / 2)
    far = (2 * F).sqrt()
    return far, H, (-H).exp() * (far / R.pi()).sqrt() / 2


if __name__ == "__main__":
    ctx.prec = 96
    algebra()
    for N in [4096, 16384, 65536]:
        rho, H, c = enclosure(N)
        print(N, *[v.str(14) for v in (rho, H, c)])
    need(R("0.16164746") < c < R("0.16164748"), "coefficient")
    need(R("0.82007411") < rho < R("0.82007414"), "outer density")
    need(R("0.45764500") < H < R("0.45764503"), "drift integral")
    print("three enclosures passed")
