"""Runs the compiled test drivers in build/ (see run_tests.sh)."""
import os, subprocess
import numpy as np

TIMEOUT = 120      # seconds per driver call: a hang (e.g. an unbounded Kepler loop) fails the test

BUILD = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'build')
KEYS = ['Pb', 'T_b', 'p', 'ab', 'eb', 'wb', 'bb', 'Ps', 'phi_s', 's', 'as', 'es', 'ws', 'is', 'Os',
        'Msp', 'u1', 'u2', 'fplan']


def areas(SP, SS, SPS, p, s):
    """LUNA's (prinny, subby, A_p, A_s) at the given separations."""
    SP, SS, SPS = (np.atleast_1d(np.asarray(v, float)) for v in (SP, SS, SPS))
    n = SP.size
    with open(os.path.join(BUILD, 'area_in.bin'), 'wb') as f:
        np.array([n], np.int32).tofile(f)
        np.array([p, s]).tofile(f)
        for a in (SP, SS, SPS):
            a.tofile(f)
    subprocess.run(['./drv_area'], cwd=BUILD, check=True, timeout=TIMEOUT)
    b = open(os.path.join(BUILD, 'area_out.bin'), 'rb').read()
    return (np.frombuffer(b, np.int32, n, 0), np.frombuffer(b, np.int32, n, 4 * n),
            np.frombuffer(b, float, n, 8 * n), np.frombuffer(b, float, n, 16 * n))


def light_curves(t, q, limb=1, reverse=0):
    """(luna, luna_inreach) light curves for parameters q (dict of luna's arguments)."""
    t = np.asarray(t, float)
    with open(os.path.join(BUILD, 'lc_in.bin'), 'wb') as f:
        np.array([t.size, limb, reverse], np.int32).tofile(f)
        np.array([q[k] for k in KEYS] + [0.0]).tofile(f)
        t.tofile(f)
    subprocess.run(['./drv_lc'], cwd=BUILD, check=True, timeout=TIMEOUT)
    o = np.fromfile(os.path.join(BUILD, 'lc_out.bin'))
    return o[:t.size], o[t.size:]


def ldsmall(S, A, r, c):
    """ldsmall's I0 for separations S, occulted areas A, radius r, nonlinear coefficients c."""
    S, A = np.atleast_1d(np.asarray(S, float)), np.atleast_1d(np.asarray(A, float))
    with open(os.path.join(BUILD, 'ld_in.bin'), 'wb') as f:
        np.array([S.size], np.int32).tofile(f)
        np.array([r] + list(c)).tofile(f)
        S.tofile(f)
        A.tofile(f)
    subprocess.run(['./drv_ld'], cwd=BUILD, check=True, timeout=TIMEOUT)
    return np.fromfile(os.path.join(BUILD, 'ld_out.bin'))


def ldplanet(z, p, u1, u2):
    """ldplanet's quadratic-law flux at separations z for a disc of radius p."""
    z = np.atleast_1d(np.asarray(z, float))
    with open(os.path.join(BUILD, 'pl_in.bin'), 'wb') as f:
        np.array([z.size], np.int32).tofile(f)
        np.array([p, u1, u2]).tofile(f)
        z.tofile(f)
    subprocess.run(['./drv_planet'], cwd=BUILD, check=True, timeout=TIMEOUT)
    return np.fromfile(os.path.join(BUILD, 'pl_out.bin'))
