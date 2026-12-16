"""LUNA vs elome (https://github.com/davidkipping/elome), float64, the same systems with the
elements converted as elome's own tests convert them (tests/test_moons.py: from_luna).
Needs elome and MLX (Apple silicon); run run_tests.sh first to build the drivers."""
import math
import numpy as np
import mlx.core as mx
import elome
from harness import light_curves

PI = math.pi


def Rx(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def Rz(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def m_conj(e, w):
    f = PI / 2 - w
    E = 2 * math.atan2(math.sqrt(1 - e) * math.sin(f / 2), math.sqrt(1 + e) * math.cos(f / 2))
    return E - e * math.sin(E)


def elome_flux(t, q, law, u):
    rb_mid = q['ab'] * (1 - q['eb'] ** 2) / (1 + q['eb'] * math.sin(q['wb']))
    ib = math.acos(q['bb'] / rb_mid)
    R = Rx(ib) @ Rz(q['wb'] + q['Os']) @ Rx(q['is']) @ Rz(q['ws'])
    node, minc, mw = math.atan2(R[0, 2], -R[1, 2]), math.acos(max(-1, min(1, R[2, 2]))), math.atan2(R[2, 0], R[2, 1])
    p = elome.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = q['T_b'], q['Pb'], q['p'], q['ab'], math.degrees(ib), q['eb'], math.degrees(q['wb'])
    p.limb_dark, p.u = law, u
    p.moon_r, p.moon_a, p.moon_per, p.moon_q = q['s'] / q['p'], q['as'] * (1 + q['Msp']) / q['p'], q['Ps'], q['Msp']
    p.moon_inc, p.moon_node = math.degrees(minc), math.degrees(node)
    p.moon_phase = math.degrees(-q['phi_s'] + m_conj(q['es'], q['ws']) + mw - PI / 2)
    p.moon_ecc, p.moon_w = q['es'], math.degrees(mw)
    with mx.stream(mx.cpu):
        return np.array(elome.TransitModel(p, np.asarray(t, float), dtype=mx.float64).light_curve(p))


def system(rng, s):
    wb = rng.uniform(0, 2 * PI)
    q = dict(Pb=rng.uniform(15, 60), T_b=rng.uniform(-0.1, 0.1), p=rng.uniform(0.07, 0.12), ab=rng.uniform(25, 80),
             eb=rng.uniform(0, 0.3), wb=wb, bb=rng.uniform(0, 0.7), Ps=rng.uniform(0.3, 3), phi_s=rng.uniform(0, 2 * PI),
             s=s, es=rng.uniform(0, 0.2), ws=rng.uniform(0, 2 * PI), Os=rng.uniform(0, 2 * PI), Msp=rng.uniform(0, 0.1),
             u1=0.4, u2=0.25, fplan=(PI / 2 - wb) % (2 * PI))
    q['is'] = rng.uniform(0, PI)
    q['as'] = rng.uniform(1.6 * q['p'] + s, 3.5 * q['p']) / (1 + q['Msp'])
    return q


if __name__ == '__main__':
    for law in ('uniform', 'quadratic'):
        print(f"{law}: max |F_LUNA - F_elome| over 20 random eccentric systems")
        for s in (0.01, 0.03, 0.06):
            rng, worst = np.random.default_rng(int(100 * s)), 0.0
            for _ in range(20):
                q = system(rng, s)
                t = np.concatenate([q['T_b'] + k * q['Pb'] + np.linspace(-0.5, 0.5, 1201) for k in (0, 3, 11)])
                FE = elome_flux(t, q, law, [] if law == 'uniform' else [q['u1'], q['u2']])
                FL = light_curves(t, q, limb=0 if law == 'uniform' else 1)[0]
                worst = max(worst, np.abs(FL - FE).max())
            print(f"  s = {s}: {worst:.2e}")
