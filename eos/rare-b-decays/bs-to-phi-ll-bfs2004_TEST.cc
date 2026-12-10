/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2021 Méril Reboud
 * Copyright (c) 2025-2026 Danny van Dyk
 * Copyright (c) 2025 Florian Herren
 *
 * This file is part of the EOS project. EOS is free software;
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License version 2, as published by the Free Software Foundation.
 *
 * EOS is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License along with
 * this program; if not, write to the Free Software Foundation, Inc., 59 Temple
 * Place, Suite 330, Boston, MA  02111-1307  USA
 */

#include <eos/maths/complex.hh>
#include <eos/observable.hh>
#include <eos/rare-b-decays/bs-to-phi-ll.hh>

#include <test/test.hh>

#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

using namespace test;
using namespace eos;

class BsToPhiDileptonBFS2004NaiveTest : public TestCase
{
    public:
        BsToPhiDileptonBFS2004NaiveTest() :
            TestCase("bs_to_phi_dilepton_BFS2004_naive_test")
        {
        }

        virtual void
        run() const
        {
            {
                Parameters p = Parameters::Defaults();

                Options oo{
                    {          "model"_ok,       "WET"_ov },
                    {      "scan-mode"_ok, "cartesian"_ov },
                    {            "tag"_ok,   "BFS2004"_ov },
                    { "qcdf-integrals"_ok,     "mixed"_ov },
                    {   "form-factors"_ok,   "BSZ2015"_ov },
                    {              "l"_ok,        "mu"_ov },
                    {              "q"_ok,         "s"_ov }
                };

                static const double eps = 1e-3;
                static const double q2  = 6.0;

                BsToPhiDilepton d(p, oo);
                auto            amps = d.amplitudes(q2);

                TEST_CHECK_RELATIVE_ERROR_C(amps.a_long_left, complex<double>(-1.23992e-10, -2.9118e-16), eps);
                TEST_CHECK_RELATIVE_ERROR_C(amps.a_long_right, complex<double>(7.0666e-12, -2.9118e-16), eps);
                TEST_CHECK_RELATIVE_ERROR_C(amps.a_para_left, complex<double>(-5.56888e-11, 1.78336e-12), eps);
                TEST_CHECK_RELATIVE_ERROR_C(amps.a_para_right, complex<double>(2.50162e-11, 1.78336e-12), eps);
                TEST_CHECK_RELATIVE_ERROR_C(amps.a_perp_left, complex<double>(4.86108e-11, -1.64376e-12), eps);
                TEST_CHECK_RELATIVE_ERROR_C(amps.a_perp_right, complex<double>(-2.30925e-11, -1.64376e-12), eps);
            }
        }
} bs_to_phi_dilepton_BFS2004_naive_test;
