"""Regression test for ykr0's normalization when switching radial profiles."""
import ctypes as C
import json
import os
import subprocess
import sys
import unittest


def measure_radii():
    from psrpoppy import galacticops as go
    try:
        from unittest.mock import patch
    except ImportError:  # Python 2.7
        from mock import patch

    ykarea = go.yklib.ykarea_
    ykarea.restype = C.c_float
    ykarea.argtypes = [C.POINTER(C.c_float)] * 5

    def area_or_radius(target, profile):
        args = [C.c_float(value) for value in (500.0, target) + profile]
        return ykarea(*(C.byref(value) for value in args))

    yk04 = (1.64, 4.01, 0.55)
    lfl06 = (3.51, 7.89, 0.0)
    amax_yk04 = area_or_radius(0.0, yk04)
    amax_lfl06 = area_or_radius(0.0, lfl06)

    psrran = go.yklib.psrran_
    psrran.restype = C.c_float
    psrran.argtypes = [C.POINTER(C.c_int)]
    u = psrran(C.byref(C.c_int(-42)))
    expected = area_or_radius(u * amax_lfl06, lfl06)
    stale = area_or_radius(u * amax_yk04, lfl06)

    with patch.object(go, 'seed', side_effect=lambda: C.c_int(-42)):
        go.ykr()
        actual = go.lfl06()

    return actual, expected, stale


class TestRadialAmax(unittest.TestCase):
    def test_lfl06_after_yk04(self):
        # A fresh interpreter starts with ykr0's Fortran FIRST flag set.
        env = os.environ.copy()
        env['PYTHONPATH'] = os.pathsep.join(os.path.abspath(p) for p in sys.path)
        output = subprocess.check_output(
            [sys.executable, os.path.abspath(__file__), '--measure'], env=env)
        actual, expected, stale = json.loads(output.splitlines()[-1])

        self.assertNotEqual(expected, stale,
                            'The chosen draw must distinguish the two normalizations.')
        self.assertEqual(actual, expected,
                         'lfl06 after yk04: actual=%r, expected=%r, '
                         'radius with stale amax=%r' % (actual, expected, stale))


if __name__ == '__main__':
    if sys.argv[1:] == ['--measure']:
        print(json.dumps(measure_radii()))
    else:
        unittest.main()
