"""Numerical branch diagnostic for the high-Q law J in Appendix S6.

Integrate the TOV background and two linear zero-frequency radial solutions.
Keep the displacement and flux separate so a flux zero is regular. This
calculation samples a sequence. It is independent of the interval checker
for the specified stars and does not compute a pulsation spectrum.
"""
from functools import lru_cache
from math import isclose, isfinite, sqrt
from pathlib import Path
from typing import NamedTuple

from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar


PT = 0.16
MATCH = 0.73
# Lower pressure, density on the inner side, d(epsilon)/dp.
PHASES = ((0.34, 3.23 + 0.18 / 0.68, 1.0),
          (PT, 3.23, 1 / 0.68), (0.0, 1.0, 1 / 0.36))
OUTER = 1 + PT / 0.36
SAMPLES = (0.15, 0.159, PT, 0.1601, 0.17, 0.20, 0.25, 0.30,
           0.31, 0.311, 0.32, 0.34, 0.50, 0.729, MATCH, 0.731, 4.0)


class Star(NamedTuple):
    mass: float
    rapid: float
    slow: float


def star(pc, tol):
    # p decreases outwards. At exactly PT there is no inner core.
    phases = [(p, e, k) for p, e, k in PHASES if p < pc]
    bottom, e0, k = phases[0]
    ec = e0 + k * (pc - bottom)
    # X = 4 pi epsilon_0 r^2, z = m/r. Start on the regular branch.
    delta = min(pc * tol * 0.01, (pc - bottom) / 4)
    x = 2 * delta / ((ec + pc) * (ec / 3 + pc))
    a = k / (3 * (ec + pc))
    state = [x, x * ec / 3, a, 1.0, a, 1.0]
    start = pc - delta
    for bottom, e0, k in phases:
        def rhs(p, y):
            x, z, a_fast, b_fast, a_slow, b_slow = y
            e = e0 + k * (p - bottom)
            h, f = e + p, 1 - 2 * z
            g = (z + x * p) / f
            dn = (x * e - z) / f + 3 * g
            source = h * (g * g + 4 * g - 2 * x * p / f)
            # a = zeta/r^3, b = exp(-N_m) F_s / epsilon_0 (see RADIAL.md).
            rates = (2 * x, x * e - z,
                     k * b_fast / h - 3 * a_fast, -source * a_fast - dn * b_fast,
                     k * b_slow / h - 3 * a_slow, -source * a_slow - dn * b_slow)
            return [-v / (h * g) for v in rates]

        solution = solve_ivp(rhs, (start, bottom), state, method="DOP853",
                             first_step=min(delta, start - bottom),
                             rtol=tol, atol=tol * 1e-4)
        if not solution.success:
            raise ArithmeticError(f"p_c={pc}: {solution.message}")
        state = solution.y[:, -1].copy()
        if bottom == PT:
            x, z = state[:2]
            g = (z + x * PT) / (1 - 2 * z)
            # Continuous flux for both prescriptions. Only rapid conversion
            # changes the displacement at the outward crossing.
            state[2] += state[3] * (1 / (OUTER + PT) - 1 / (e0 + PT)) / g
        start = bottom
    result = Star(state[1] * sqrt(state[0]), state[3], state[5])
    if not all(map(isfinite, result)) or result.mass <= 0:
        raise ArithmeticError(f"Invalid surface values at p_c={pc}")
    return result


def sequence(tol):
    @lru_cache(None)
    def at(p):
        return star(p, tol)

    scale = 1.4 / at(MATCH).mass
    minimum = minimize_scalar(lambda p: at(p).mass, bracket=(0.29, 0.31, 0.33),
                              method="brent", tol=1e-9)
    if not minimum.success:
        raise ArithmeticError(minimum.message)
    zero = brentq(lambda p: at(p).rapid, 0.30, 0.32, xtol=1e-10)
    rows = {p: at(p)._replace(mass=scale * at(p).mass) for p in SAMPLES}
    return minimum.x, zero, rows


def check_printed_rows(rows):
    """Compare the independent calculation with all rounded entries in S6."""
    appendix = Path(__file__).resolve().parents[1] / "paper" / "appendix.tex"
    text = appendix.read_text(encoding="utf-8").split(r"\sub{Branch structure", 1)[1]
    body = text.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    pressures = []
    for line in body.strip().splitlines():
        p, *values = line.replace("$", "").removesuffix(r"\\").split("&")
        pressures.append(float(p))
        computed = rows[float(p)]
        assert len(values) == 3 and all(
            abs(float(value) - target) <= 0.5e-6
            for value, target in zip(values, computed)
        ), (line, computed)
    assert pressures == [PT, 0.1601, 0.20, 0.31, 0.311, MATCH]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    coarse_min, coarse_zero, coarse = sequence(2e-8)
    pmin, zero, rows = sequence(2e-11)
    assert 0.31083 < pmin < 0.31085 and abs(pmin - zero) < 2e-6
    assert abs(pmin - coarse_min) < 2e-6 and abs(zero - coarse_zero) < 2e-6
    assert rows[0.159].mass < rows[PT].mass > rows[0.1601].mass
    assert rows[0.729].mass < rows[MATCH].mass < rows[0.731].mass
    assert isclose(rows[4.0].mass, 2.09991, abs_tol=0.00001)
    check_printed_rows(rows)
    print("   pc       M/M_sun     rapid flux      slow flux")
    for p, row in rows.items():
        assert all(abs(a - b) < 2e-6 for a, b in zip(row, coarse[p])), p
        assert row.slow > 0 and (row.rapid < 0 if PT < p < zero else row.rapid > 0), p
        if p <= PT:
            assert row.slow == row.rapid
        print(f"{p:7.4f}  {row.mass:11.8f}  {row.rapid:13.8f}  {row.slow:13.8f}")
    print(f"Density ratio {3.23/OUTER:.8f}. Local mass minimum at pc={pmin:.7f}.")
    print(f"Rapid surface flux zero at pc={zero:.7f}. Numerical diagnostics only.")


if __name__ == "__main__":
    main()
