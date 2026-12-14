# vim: set sw=4 sts=4 et tw=120 :

# Copyright (c) 2026 Danny van Dyk
#
# This file is part of the EOS project. EOS is free software;
# you can redistribute it and/or modify it under the terms of the GNU General
# Public License version 2, as published by the Free Software Foundation.
#
# EOS is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
# details.
#
# You should have received a copy of the GNU General Public License along with
# this program; if not, write to the Free Software Foundation, Inc., 59 Temple
# Place, Suite 330, Boston, MA  02111-1307  USA

import math
import unittest

import scipy.stats

from eos._pvalue import local_pvalue, global_pvalue


class LocalPValueTests(unittest.TestCase):

    def test_positive_dof(self):
        "With positive d.o.f. the p-value is the chi^2 survival function."
        self.assertAlmostEqual(local_pvalue(1.0, 1), 1.0 - scipy.stats.chi2(1).cdf(1.0))
        self.assertAlmostEqual(local_pvalue(3.5, 2), 1.0 - scipy.stats.chi2(2).cdf(3.5))
        self.assertEqual(local_pvalue(0.0, 1), 1.0)
        self.assertEqual(local_pvalue(math.inf, 1), 0.0)

    def test_upper_tail(self):
        "Far in the upper tail the p-value stays positive."
        self.assertGreater(local_pvalue(200.0, 1), 0.0)

    def test_zero_dof(self):
        "With 0 d.o.f. a vanishing chi^2 yields 1 and any positive chi^2 yields 0."
        self.assertEqual(local_pvalue(0.0, 0), 1.0)
        self.assertEqual(local_pvalue(1.0e-12, 0), 0.0)
        self.assertEqual(local_pvalue(4.0, 0), 0.0)
        self.assertEqual(local_pvalue(math.inf, 0), 0.0)

    def test_undefined(self):
        "A NaN or negative chi^2, or negative d.o.f., yield NaN."
        self.assertTrue(math.isnan(local_pvalue(math.nan, 0)))
        self.assertTrue(math.isnan(local_pvalue(math.nan, 1)))
        self.assertTrue(math.isnan(local_pvalue(-1.0, 0)))
        self.assertTrue(math.isnan(local_pvalue(1.0, -1)))


class GlobalPValueTests(unittest.TestCase):

    def test_positive_dof(self):
        "With positive d.o.f. the p-value is the chi^2 survival function."
        self.assertAlmostEqual(global_pvalue(2.0, 3), 1.0 - scipy.stats.chi2(3).cdf(2.0))
        self.assertEqual(global_pvalue(0.0, 1), 1.0)
        self.assertEqual(global_pvalue(math.inf, 1), 0.0)

    def test_undefined(self):
        "Zero or negative d.o.f., or a NaN or negative chi^2, yield None."
        self.assertIsNone(global_pvalue(0.0, 0))
        self.assertIsNone(global_pvalue(1.0, 0))
        self.assertIsNone(global_pvalue(1.0, -1))
        self.assertIsNone(global_pvalue(math.nan, 2))
        self.assertIsNone(global_pvalue(-1.0, 2))


if __name__ == '__main__':
    unittest.main(verbosity=5)
