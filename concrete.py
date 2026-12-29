"""Strength of rectangular reinforced concrete sections, ACI 318-19 in SI units (N, mm, MPa)."""
import math

STEEL_E = 200000.0


def beta(fc):
    return max(0.65, min(0.85, 0.85 - 0.05 * (fc - 28) / 7))


def beam_steel(moment, b, h, fc, fy, cover=60.0):
    """Tension steel (mm2) for a moment in N mm, or None when the section is too small to fail gently."""
    d = h - cover
    least = max(0.25 * math.sqrt(fc) / fy, 1.4 / fy) * b * d
    r = abs(moment) / (0.9 * b * d * d)
    inside = 1 - 2 * r / (0.85 * fc)
    if inside <= 0:
        return None
    area = 0.85 * fc / fy * (1 - math.sqrt(inside)) * b * d
    c = area * fy / (0.85 * fc * b * beta(fc))
    if c > d * 0.003 / (0.003 + fy / STEEL_E + 0.003):          # tension-controlled limit
        return None
    return max(area, least)


def beam_shear(shear, b, h, fc, cover=60.0):
    """Return (strength still needed from stirrups in N, largest allowed). The concrete share is the simple one, 0.17 sqrt(fc)."""
    d, root = h - cover, math.sqrt(fc)
    return max(0.0, abs(shear) / 0.75 - 0.17 * root * b * d), 0.66 * root * b * d


def column_point(c, b, h, ratio, fc, fy, cover):
    """Design axial force and moment for a neutral axis at depth c. Half of the steel lies on each of the two bending faces."""
    d, area = h - cover, ratio * b * h / 2
    a = min(h, beta(fc) * c)
    concrete = 0.85 * fc * a * b
    force, turn, strain = concrete, concrete * (h - a) / 2, 0.0
    for depth in (cover, d):
        e = 0.003 * (c - depth) / c
        s = max(-fy, min(fy, e * STEEL_E))
        if depth < a:
            s -= 0.85 * fc                                      # the bar replaces concrete
        force += s * area
        turn += s * area * (h / 2 - depth)
        strain = -e
    yields = fy / STEEL_E
    phi = 0.65 + 0.25 * max(0.0, min(1.0, (strain - yields) / 0.003))
    most = 0.65 * 0.80 * (0.85 * fc * b * h * (1 - ratio) + fy * ratio * b * h)
    return min(phi * force, most), phi * turn


def column_moment(axial, b, h, ratio, fc, fy, cover=60.0):
    """Largest design moment (N mm) that goes with this axial compression (N), or None if the axial force
    alone is too large. A negative axial force pulls."""
    most = 0.65 * 0.80 * (0.85 * fc * b * h * (1 - ratio) + fy * ratio * b * h)
    if axial > most or axial < -0.9 * fy * ratio * b * h:
        return None
    low, high = 1e-3 * h, 20.0 * h
    for _ in range(80):
        middle = math.sqrt(low * high)
        if column_point(middle, b, h, ratio, fc, fy, cover)[0] < axial:
            low = middle
        else:
            high = middle
    return max(0.0, column_point(low, b, h, ratio, fc, fy, cover)[1])


def column_steel(cases, b, h, fc, fy, cover=60.0):
    """Smallest steel ratio from 1 % to 4 % that carries every (axial N, moment N mm) pair, or None."""
    for n in range(100, 401, 5):
        ratio = n / 10000
        for axial, moment in cases:
            can = column_moment(axial, b, h, ratio, fc, fy, cover)
            if can is None or can < abs(moment):
                break
        else:
            return ratio
    return None
