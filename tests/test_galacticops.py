import sys
import os
import ctypes as C
import math
import unittest
import numpy as np
from mock import patch
from scipy import stats
import psrpoppy.galacticops as go

psrran = go.yklib.psrran_
psrran.argtypes = [C.POINTER(C.c_int)]
psrran.restype = C.c_float

class test_double_sided_exp(unittest.TestCase):

    def test_double_sided_exp_zero(self):
        result = go._double_sided_exp(0.0, origin=0.0)
        self.assertEqual(result, 0.0)

    def test_double_sided_exp_origin(self):
        result = go._double_sided_exp(0.0, origin=10.0)
        self.assertEqual(result, 10.0)

    def test_double_sided_exp_positive_sign(self):
        """
        Mock random.random and choice.choice to make the test deterministic
        """
        old_random = go.random.random
        old_choice = go.random.choice
        try:
            go.random.random = lambda: math.exp(-1.0)
            go.random.choice = lambda x: 1.0

            result = go._double_sided_exp(10.0, origin=0.0)
            self.assertAlmostEqual(result, -10.0)
        finally:
            go.random.random = old_random
            go.random.choice = old_choice

    def test_double_sided_exp_negative_sign(self):
        """
        Mock random.random and choice.choice to make the test deterministic
        """
        old_random = go.random.random
        old_choice = go.random.choice
        try:
            go.random.random = lambda: math.exp(-1.0)
            go.random.choice = lambda x: -1.0

            result = go._double_sided_exp(10.0, origin=0.0)
            self.assertAlmostEqual(result, 10.0)
        finally:
            go.random.random = old_random
            go.random.choice = old_choice

class test_vcirc(unittest.TestCase):
    """
    Test implementation of Kuijken & Gilmore (1989) galactic potential
    for computing circular velocity 
    """

    def test_vcirc_zero_at_GC(self):
        self.assertAlmostEqual(go.vcirc(0), 0.0)

    def test_vcirc_at_R0(self):
        """See K&J (89) Table 2"""
        np.testing.assert_allclose(go.vcirc(7.8), 222., rtol=0.01)

class test_scale_bhat(unittest.TestCase):

    def test_default_tscatter_increases_as_frequency_increases(self):
        tscatter_1400 = go.scale_bhat(1., 1400.)
        tscatter_2000 = go.scale_bhat(1., 2000.)
        np.testing.assert_array_less(tscatter_2000, tscatter_1400)

class test_scatter_bhat(unittest.TestCase):
    """
    patch random.gauss so result is deterministic
    """
    def test_tscatter_1GHz(self):
        with patch('psrpoppy.galacticops.random.gauss',
                   side_effect=lambda mu, sigma: mu):
            np.testing.assert_allclose(go.scatter_bhat(100., freq_mhz=1000.),
                                       10 ** -1.872)                

class test_lfl06(unittest.TestCase):

    def setUp(self):
        # psrran needs a negative seed
        self.seed = -42
        self.Rsun = 8.5
        self.u = psrran(C.byref(C.c_int(self.seed)))
        
    def test_lfl06_gamma_density_at_quantile(self):
        """
        For historical parameters B=3.51, C=7.89
        PDF of gamma density profile is gamma dist with
        alpha = B + 2 and scale = 1 / beta = Rsun / C
        """
        B = 3.51
        C = 7.89
        with patch.object(go, 'seed', return_value=go.C.c_int(self.seed)):
            r0 = go.lfl06(b=B, c=C)
        expected_r0 = stats.gamma.ppf(self.u, a=B + 2, scale=self.Rsun / C)
        self.assertAlmostEqual(r0, expected_r0, delta=0.01)

    def test_lfl06_HolstHooper25_gamma_ppf(self):
        """
        For Holst & Hooper (2025) re-fit with parameters B=3.51, C=7.89
        PDF of gamma density profile is gamma dist with
        alpha = B + 2 and scale = 1 / beta = Rsun / C
        """
        B = 3.51
        C = 7.89
        with patch.object(go, 'seed', return_value=go.C.c_int(self.seed)):
            r0 = go.lfl06(b=B, c=C)
        expected_r0 = stats.gamma.ppf(self.u, a=B + 2, scale=self.Rsun / C)
        self.assertAlmostEqual(r0, expected_r0, delta=0.01)

    def test_lfl06_HolstHooper25_gamma_ppf(self):
        """
        For Holst & Hooper (2025) re-fit with parameters B=3.51, C=7.89
        PDF of gamma density profile is gamma dist with
        alpha = B + 2 and scale = 1 / beta = Rsun / C
        """
        B = 3.7
        C = 7.73
        with patch.object(go, 'seed', return_value=go.C.c_int(self.seed)):
            r0 = go.lfl06(b=B, c=C)
        expected_r0 = stats.gamma.ppf(self.u, a=B + 2, scale=self.Rsun / C)
        self.assertAlmostEqual(r0, expected_r0, delta=0.01)

