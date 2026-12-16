"""Independent references for testing LUNA. Nothing here shares code with luna.f90.

ref_area: the moon's actively transiting area (inside the star, outside the planet) by
    integration in polar coordinates about the moon's centre. On each ray the allowed radii
    are [0, s] within the star and outside the planet; int r dr over them is exact, and the
    rays are summed by the midpoint rule. Star at the origin, planet at (SP, 0), the moon
    placed by the law of cosines.
separations: LUNA's geometry (Kipping 2011, appendix A; v1.5+ inclination convention) in
    numpy, with Kepler's equation solved to machine precision, returning the sky separations
    and the line-of-sight coordinates of both bodies.
"""
import numpy as np

PI = np.pi


def ref_area(SP, SS, SPS, p, s, nray=10000, chunk=500):
    SP, SS, SPS = (np.atleast_1d(np.asarray(v, float)) for v in (SP, SS, SPS))
    th = (np.arange(nray) + 0.5) * 2 * PI / nray
    ux, uy = np.cos(th), np.sin(th)
    out = np.empty(SP.size)
    F = lambda a, b: np.where(b > a, 0.5 * (b * b - a * a), 0.0)
    for k in range(0, SP.size, chunk):
        sp, ss, sps = SP[k:k + chunk, None], SS[k:k + chunk, None], SPS[k:k + chunk, None]
        mx = (sp ** 2 + ss ** 2 - sps ** 2) / (2 * sp)
        my = np.sqrt(np.maximum(ss ** 2 - mx ** 2, 0))

        def interval(cx, cy, R):            # radii r with |(cx, cy) + r u| < R
            b = cx * ux + cy * uy
            d = b * b - (cx * cx + cy * cy - R * R)
            sd = np.sqrt(np.maximum(d, 0))
            return np.where(d <= 0, 0, -b - sd), np.where(d <= 0, 0, -b + sd)
        a1, a2 = interval(mx, my, 1.0)
        a1, a2 = np.clip(a1, 0, s), np.clip(a2, 0, s)
        q1, q2 = interval(mx - sp, my, p)
        q1, q2 = np.clip(q1, 0, s), np.clip(q2, 0, s)
        out[k:k + chunk] = (F(a1, a2) - F(np.maximum(a1, q1), np.minimum(a2, q2))).sum(1) * (2 * PI / nray)
    return out


def alpha(R, r, S):
    """Closed-form lens area of two circles (radii R, r, separation S), for self-checks."""
    k0 = np.arccos((S * S + r * r - R * R) / (2 * S * r))
    k1 = np.arccos((S * S + R * R - r * r) / (2 * S * R))
    return r * r * k0 + R * R * k1 - np.sqrt(0.25 * (4 * S * S * R * R - (R * R + S * S - r * r) ** 2))


def _true_anomaly(t, P, e, fref):
    Eref = 2 * np.arctan(np.tan(fref / 2) * np.sqrt((1 - e) / (1 + e)))
    M = 2 * PI * t / P + Eref - e * np.sin(Eref)
    E = np.array(M, float)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def separations(t, q):
    """(S_P, S_S, S_PS, Z_P, Z_S) for LUNA parameters q (dict, luna's argument names)."""
    tb = t - q['T_b']
    ts = tb - q['phi_s'] * q['Ps'] / (2 * PI)
    eb, es, wb, ws = q['eb'], q['es'], q['wb'], q['ws']
    fb = _true_anomaly(tb, q['Pb'], eb, q['fplan'])
    fs = _true_anomaly(ts, q['Ps'], es, (PI / 2 - ws) % (2 * PI))
    rb = q['ab'] * (1 - eb ** 2) / (1 + eb * np.cos(fb))
    rs = q['as'] * (1 - es ** 2) / (1 + es * np.cos(fs))
    cib = q['bb'] / (q['ab'] * (1 - eb ** 2) / (1 + eb * np.sin(wb)))
    sib = np.sqrt(1 - cib ** 2)
    ci, si, O = np.cos(q['is']), np.sin(q['is']), wb + q['Os']
    u = fs + ws
    x = rs * (np.cos(u) * np.cos(O) - np.sin(u) * ci * np.sin(O))
    y = rs * (np.cos(u) * np.sin(O) + np.sin(u) * ci * np.cos(O))
    z = rs * np.sin(u) * si
    dX, dY, dZ = x, y * cib - z * sib, y * sib + z * cib          # R_x(ib) of the moon's offset
    XB, YB, ZB = rb * np.cos(fb + wb), rb * cib * np.sin(fb + wb), rb * sib * np.sin(fb + wb)
    m = q['Msp']
    return (np.hypot(XB - m * dX, YB - m * dY), np.hypot(XB + dX, YB + dY), (1 + m) * np.hypot(dX, dY),
            ZB - m * dZ, ZB + dZ)


_GLX, _GLW = np.polynomial.legendre.leggauss(160)
def quad_flux(z, p, u1, u2):
    """Quadratic-law flux by Gauss-Legendre in the stellar radius r (no series, no elliptic
    integrals). Integrates the light of each circle of radius r inside the occulting disc
    (blocked) and outside it (free), and uses the smaller, so neither a tiny occultor nor a
    nearly covered star loses accuracy. Each segment between the breakpoints |z-p|, z+p and
    1 is mapped by r = a + (b-a)(1-cos t)/2, which smooths the square-root behaviour at
    both ends."""
    if z >= 1 + p: return 1.0
    pts = sorted({0.0, 1.0, *[x for x in (abs(z - p), z + p) if 0 < x < 1]})
    blocked = free = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        t = 0.5*np.pi*(_GLX + 1); r = a + (b - a)*(1 - np.cos(t))/2
        jac = (b - a)/2*np.sin(t)*0.5*np.pi
        mu = np.sqrt(np.maximum(1 - r*r, 0)); I = 1 - u1*(1 - mu) - u2*(1 - mu)**2
        if z == 0:
            inside = np.where(r < p, 2*np.pi*r, 0.0); outside = 2*np.pi*r - inside
        else:
            c = np.clip((r*r + z*z - p*p)/(2*r*z), -1, 1)
            inside = 2*r*np.arccos(c); outside = 2*r*np.arccos(-c)
        blocked += np.sum(_GLW*I*inside*jac)
        free += np.sum(_GLW*I*outside*jac)
    total = 2*np.pi*(0.5 - u1/6 - u2/12)
    return 1 - blocked/total if abs(blocked) < abs(free) else free/total
