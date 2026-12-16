"""LUNA test suite: luna.f90 (and transit.f90's luna_inreach) against independent references.
Run through run_tests.sh, which builds the drivers first. --full runs larger sweeps."""
import sys, time
import numpy as np
from reference import ref_area, alpha, separations, quad_flux
from harness import areas, light_curves, ldsmall, ldplanet

PI = np.pi
FULL = '--full' in sys.argv
N = 60000 if FULL else 8000
failures = []


def check(name, ok, detail):
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    if not ok:
        failures.append(name)


def triangles(rng, n, SPr, SSr, SPSr):
    SP, SS, SPS = (rng.uniform(*r, n) for r in (SPr, SSr, SPSr))
    ok = (np.abs(SP - SS) < SPS) & (SPS < SP + SS)
    return SP[ok], SS[ok], SPS[ok]


def system(rng, ecc=True):
    """A random but realistic planet + moon (moon smaller than the planet)."""
    wb = rng.uniform(0, 2 * PI)
    e = rng.uniform(0, 0.4) if ecc else 0.0
    q = dict(Pb=rng.uniform(5, 60), T_b=rng.uniform(-0.1, 0.1), p=rng.uniform(0.05, 0.15),
             ab=rng.uniform(12, 80), eb=e, wb=wb, bb=rng.uniform(0, 0.9), Ps=rng.uniform(0.3, 3),
             phi_s=rng.uniform(0, 2 * PI), es=rng.uniform(0, 0.2) if ecc else 0.0,
             ws=rng.uniform(0, 2 * PI), Os=rng.uniform(0, 2 * PI), Msp=rng.uniform(0, 0.1),
             u1=0.4, u2=0.25, fplan=(PI / 2 - wb) % (2 * PI))
    q['s'] = q['p'] * rng.uniform(0.05, 0.6)
    q['as'] = q['p'] * rng.uniform(1.8, 4.0)
    q['is'] = rng.uniform(0, PI)
    return q


def uniform_reference(t, q):
    """Exact uniform-source flux: closed-form planet area, numerical moon area, front/back."""
    SP, SS, SPS, ZP, ZS = separations(t, q)
    p, s = q['p'], q['s']
    SPe = np.where(ZP > 0, SP, 10.0)                 # a body behind the star blocks nothing
    SSe = np.where(ZS > 0, SS, 10.0)
    Ap = np.where(SPe >= 1 + p, 0.0, np.where(SPe <= 1 - p, PI * p * p,
                  alpha(1.0, p, np.clip(SPe, 1 - p + 1e-15, 1 + p - 1e-15))))
    As = np.zeros_like(t)
    m = SSe < 1 + s
    if m.any():
        sp = np.where(ZP[m] > 0, SP[m], 10.0)       # planet behind: cannot hide the moon
        As[m] = ref_area(sp, SS[m], np.where(ZP[m] > 0, SPS[m], 10.0), p, s, nray=20000)
    return 1 - (Ap + As) / PI


# ---------------------------------------------------------------------------------------
print("1. Reference self-check (closed forms)")
rng = np.random.default_rng(0)
s, p = 0.03, 0.1
SS = rng.uniform(1 - s, 1 + s, 300)
e1 = np.abs(ref_area(SS + 0.5, SS, np.full(300, 0.5), p, s) - alpha(1, s, SS)).max() / (PI * s * s)
SPS = rng.uniform(p - s + 1e-3, p + s - 1e-3, 300)
SSd = rng.uniform(0.3, 0.8, 300)
SPd = np.sqrt(SSd ** 2 + SPS ** 2 - 2 * SSd * SPS * np.cos(rng.uniform(0.5, 2.5, 300)))
e2 = np.abs(ref_area(SPd, SSd, SPS, p, s) - (PI * s * s - alpha(p, s, SPS))).max() / (PI * s * s)
check("moon-star and moon-planet lenses", max(e1, e2) < 1e-5, f"max error {max(e1, e2):.1e} pi s^2")

# ---------------------------------------------------------------------------------------
print("2. Case 14 (planet, moon and limb overlapping) vs reference; 'wrong' = error > 1e-3 pi s^2")
names = {1: '14.1a', 2: '14.1b', 3: '14.2a', 4: '14.2b', 5: '14.3a', 6: '14.3b', 7: '14.7a', 8: '14.7b'}
rng = np.random.default_rng(2026)
for p, s in [(0.1, 0.01), (0.1, 0.03), (0.1, 0.06), (0.3, 0.2), (0.4, 0.36)]:
    SP, SS, SPS = triangles(rng, N, (1 - p, 1 + p), (1 - s, 1 + s), (p - s, p + s))
    pr, sb, Ap, As = areas(SP, SS, SPS, p, s)
    err = np.abs(As - ref_area(SP, SS, SPS, p, s)) / (PI * s * s)
    m = pr == 14
    counts = ' '.join(f"{names[k]}:{(sb[m] == k).sum()}" for k in sorted(names) if (sb[m] == k).any())
    check(f"p={p} s={s}", np.isfinite(As).all() and err.max() < 1e-3,
          f"{len(SP)} samples, max error {err.max():.1e} [{counts}]")

# ---------------------------------------------------------------------------------------
print("3. All principal cases, random triangles, vs reference")
rng = np.random.default_rng(3)
for p, s in [(0.1, 0.01), (0.1, 0.05), (0.3, 0.2)]:
    n = 4 * N
    SP = rng.uniform(0, 1.4, n)
    SPS = rng.uniform(0, p + s + 0.2, n)
    SS = np.sqrt(SP ** 2 + SPS ** 2 - 2 * SP * SPS * np.cos(rng.uniform(0, PI, n)))
    keep = (SS < 1 + s + 0.05) & (SS > 1e-3) & (SP > 1e-3) & (SPS > 1e-3)
    SP, SS, SPS = SP[keep], SS[keep], SPS[keep]
    pr, sb, Ap, As = areas(SP, SS, SPS, p, s)
    err = np.abs(As - ref_area(SP, SS, SPS, p, s)) / (PI * s * s)
    check(f"p={p} s={s}", np.isfinite(As).all() and err.max() < 1e-3,
          f"{len(SP)} samples, {len(np.unique(pr))} principal cases, max error {err.max():.1e}")

# ---------------------------------------------------------------------------------------
print("4. Star, planet and moon exactly in line (v1.7)")
rng = np.random.default_rng(4)
for p, s in [(0.1, 0.03), (0.3, 0.2)]:
    n = N // 2
    SP = rng.uniform(1 - p, 1 + p, n)
    SS = np.abs(SP + rng.choice([-1, 1], n) * rng.uniform(p - s, p + s, n))
    SPS = np.abs(SP - SS)
    pr, sb, Ap, As = areas(SP, SS, SPS, p, s)
    err = np.abs(As - ref_area(SP, SS, SPS, p, s, nray=20000)) / (PI * s * s)
    check(f"p={p} s={s}", np.isfinite(As).all() and err.max() < 1e-3,
          f"{(pr == 14).sum()} case-14 samples, max error {err.max():.1e}")

# ---------------------------------------------------------------------------------------
print("5. No NaN at contacts, nested discs, or a zero-size moon (v1.7)")
rng = np.random.default_rng(5)
p, s, n = 0.1, 0.04, 20000
bad = 0
for rel in (1e-16, 1e-15, 1e-14, 1e-13, 1e-12):
    x = rng.uniform(0, rel, n)
    for SP, SS, SPS in [(np.full(n, 1.5), (1 + s) * (1 - x), np.full(n, 0.5)),
                        ((1 + p) * (1 - x), np.full(n, 1.5), np.full(n, 0.5)),
                        (rng.uniform(1 - p, 1 + p, n), (1 + s) * (1 - x), np.full(n, p + s - 1e-3))]:
        bad += (~np.isfinite(areas(SP, SS, SPS, p, s)[3])).sum() + (~np.isfinite(areas(SP, SS, SPS, p, s)[2])).sum()
check("within 1e-16..1e-12 of 1+s and 1+p", bad == 0, f"{bad} non-finite areas")
SP = rng.uniform(0.5, 1.1, 5000)
SPS = rng.uniform(0, 0.059, 5000)
SS = np.sqrt(SP ** 2 + SPS ** 2 - 2 * SP * SPS * np.cos(rng.uniform(0, PI, 5000)))
A = areas(SP, SS, SPS, 0.04, 0.1)[3]
R = ref_area(SP, SS, SPS, 0.04, 0.1)
check("planet inside a larger moon (s > p)", np.isfinite(A).all(),
      f"{(~np.isfinite(A)).sum()} NaN; max error {np.nanmax(np.abs(A - R)) / (PI * 0.01):.1e} pi s^2 (s > p is outside the method's assumptions)")
q = system(np.random.default_rng(6), ecc=False); q['s'] = 0.0
F, G = light_curves(np.linspace(-0.4, 0.4, 2001), q)
check("s = 0", np.isfinite(F).all(), f"{(~np.isfinite(F)).sum()} NaN")

# ---------------------------------------------------------------------------------------
print("6. Uniform-source light curves (limb=0) vs exact reference flux")
rng = np.random.default_rng(7)
nsys = 12 if FULL else 4
for label, inline in [("random eccentric systems", False), ("in line: bb = 0, is = 0 or pi (v1.7)", True)]:
    worst = 0.0
    for _ in range(nsys):
        q = system(rng, ecc=not inline)
        if inline:
            q['bb'], q['is'] = 0.0, rng.choice([0.0, PI])
        t = np.concatenate([q['T_b'] + k * q['Pb'] + np.linspace(-0.4, 0.4, 801) for k in (0, 3)])
        F, _ = light_curves(t, q, limb=0)
        worst = max(worst, np.abs(F - uniform_reference(t, q)).max())
    check(label, worst < 1e-8, f"max |F - F_ref| = {worst:.1e}")

# ---------------------------------------------------------------------------------------
print("7. Kepler's equation (v1.6, v1.8)")
q = system(np.random.default_rng(8), ecc=False)
q.update(Ps=0.6, bb=0.2)
q['as'] = 3 * q['p']
t = np.linspace(-0.5, 0.5, 4001)
for who in ('eb', 'es'):
    lo, hi = dict(q), dict(q)
    lo[who], hi[who] = 0.9e-4 - 1e-7, 0.9e-4 + 1e-7
    jump = np.abs(light_curves(t, hi)[0] - light_curves(t, lo)[0]).max()
    check(f"continuous in {who} across 0.9e-4", jump < 1e-7, f"jump {jump:.1e} for de = 2e-7")
a, b = dict(q, eb=0.0, es=0.0), dict(q, eb=1e-12, es=1e-12)
d = np.abs(light_curves(t, a)[0] - light_curves(t, b)[0]).max()
check("e = 0 vs e = 1e-12", d < 1e-12, f"max |dF| = {d:.1e}")

# ---------------------------------------------------------------------------------------
print("8. Front/back test (v1.6) and invalid orbits (v1.7)")
q = system(np.random.default_rng(9), ecc=False)
q.update(Pb=10.0, ab=15.0)
t = np.linspace(-5, 5, 20001)
F, _ = light_curves(t, q)
_, _, _, ZP, ZS = separations(t, q)
behind = (ZP < 0) & (ZS < 0)
check("no dip with both bodies behind the star", (F[behind] == 1.0).all(),
      f"min flux there {F[behind].min():.9f}; in front {F[~behind].min():.6f}")
F, G = light_curves(t, dict(q, eb=0.96, wb=PI / 2, ab=20.0, bb=0.9, fplan=0.0))
check("impossible orbit (bb beyond reach) gives NaN", np.isnan(F).all() and np.isnan(G).all(), "all NaN")
try:
    F, G = light_curves(t, dict(q, eb=1.0))
    check("e = 1 gives NaN", np.isnan(F).all(), "all NaN")
except Exception as err:
    check("e = 1 gives NaN", False, f"driver failed: {type(err).__name__}")

# ---------------------------------------------------------------------------------------
print("9. ldsmall at its case boundaries (v1.7)")
r, c = 0.03, (0.0, 0.4 + 2 * 0.25, 0.0, -0.25)
A = PI * r * r
I = ldsmall([r, r * (1 + 1e-12), 1 + r, 1 + r - 1e-12], [A, A, 0.0, 1e-20], r, c)
check("continuous at S = r", abs(I[0] - I[1]) < 1e-9, f"{I[0]:.12f} vs {I[1]:.12f}")
check("S = 1 + r gives 1", I[2] == 1.0 and np.isfinite(I).all(), f"{I[2]}")

# ---------------------------------------------------------------------------------------
print("10. transit.f90's luna_inreach is luna (to an ulp or two: v1.8's warm-started Kepler)")
rng = np.random.default_rng(10)
nd = tot = 0
dmax = 0.0
for k in range(120 if FULL else 40):
    q = system(rng, ecc=bool(k % 2))
    q.update(bb=rng.choice([0.0, rng.uniform(0, 1.05)]), Msp=rng.choice([0.0, rng.uniform(0, 3)]))
    q['ab'] = rng.uniform(4, 80)
    if q['bb'] > q['ab'] * (1 - q['eb'] ** 2) / (1 + q['eb'] * np.sin(q['wb'])):
        q['bb'] = 0.3
    t = np.sort(rng.uniform(-3 * q['Pb'], 3 * q['Pb'], 20000))
    F, G = light_curves(t, q, limb=int(rng.integers(0, 2)), reverse=int(rng.integers(0, 2)))
    same = (F == G) | (np.isnan(F) & np.isnan(G))
    nd += (~same).sum()
    tot += t.size
    if (~same).any():
        dmax = max(dmax, np.abs(F - G)[~same].max())     # NaN here (one side only) fails below
check("random systems", nd < 1e-4 * tot and dmax <= 2e-15,
      f"{nd} of {tot} points differ, by at most {dmax:.1e}")

# ---------------------------------------------------------------------------------------
print("11. Planet limb darkening, ldplanet (v1.9)")
rng = np.random.default_rng(11)
worst = (0.0, None)
for k in range(400 if FULL else 120):
    p = float(rng.choice([rng.uniform(0.002, 0.05), rng.uniform(0.05, 0.3), rng.uniform(0.3, 1.0),
                          rng.uniform(1.0, 1.6)]))
    u1, u2 = rng.uniform(-0.2, 1.2), rng.uniform(-0.5, 0.8)
    z = list(rng.uniform(0, 1 + p, 8))
    for c in (p, abs(1 - p), 1 + p):          # every contact, from 1e-3 to 1e-15 away
        z += list(c + rng.choice([-1, 1], 4) * 10.0 ** -rng.uniform(3, 15, 4))
    z = np.array([x for x in z if 0 <= x < 1 + p])
    e = np.abs(ldplanet(z, p, u1, u2) - np.array([quad_flux(x, p, u1, u2) for x in z]))
    if e.max() > worst[0]:
        worst = (e.max(), (p, z[e.argmax()]))
check("against a numerical integral, incl. within 1e-15 of contacts", worst[0] < 3e-13,
      f"max error {worst[0]:.1e} (p = {worst[1][0]:.3g}, z = {worst[1][1]:.15g})")
F = ldplanet([np.nan, 0.0, 2.0], 0.1, 0.4, 0.25)
check("NaN in gives NaN; z beyond 1 + p gives 1", np.isnan(F[0]) and F[2] == 1.0, f"{F}")

# ---------------------------------------------------------------------------------------
print()
if failures:
    print(f"{len(failures)} FAILED: {', '.join(failures)}")
    sys.exit(1)
print("all tests passed")
