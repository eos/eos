/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2021-2026 Danny van Dyk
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
#include <eos/rare-b-decays/b-to-vec-nu-nu.hh>
#include <eos/utils/wilson-polynomial.hh>

#include <test/test.hh>

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>


using namespace test;
using namespace eos;

class BToKDineutrinoTest : public TestCase
{
    public:
        BToKDineutrinoTest() :
            TestCase("b_to_kstar_nu_nu_test")
        {
        }

        virtual void
        run() const
        {
            {
                Parameters p                     = Parameters::Defaults();
                p["CKM::abs(V_tb)"]              = 1.00;
                p["CKM::abs(V_ts)"]              = 4.00e-2;
                p["B->K::alpha^f+_0@BSZ2015"]    = +3.2909e-01;
                p["B->K::alpha^f+_1@BSZ2015"]    = -8.6695e-01;
                p["B->K::alpha^f+_2@BSZ2015"]    = +6.0957e-03;
                p["B->K^*::alpha^A0_0@BSZ2015"]  = +3.3357e-01;
                p["B->K^*::alpha^A0_1@BSZ2015"]  = -1.1164e+00;
                p["B->K^*::alpha^A0_2@BSZ2015"]  = +2.4971e+00;
                p["B->K^*::alpha^A12_1@BSZ2015"] = +5.0415e-01;
                p["B->K^*::alpha^A12_2@BSZ2015"] = +5.2375e-01;
                p["B->K^*::alpha^A1_0@BSZ2015"]  = +2.8900e-01;
                p["B->K^*::alpha^A1_1@BSZ2015"]  = +4.5661e-01;
                p["B->K^*::alpha^A1_2@BSZ2015"]  = +1.1830e+00;
                p["B->K^*::alpha^V_0@BSZ2015"]   = +3.6417e-01;
                p["B->K^*::alpha^V_1@BSZ2015"]   = -1.0925e+00;
                p["B->K^*::alpha^V_2@BSZ2015"]   = +2.5955e+00;
                p["mass::B_d"]                   = 5.2793;
                p["mass::K_d^*"]                 = 8.9555e-01;

                Options oo{
                    {        "model"_ok,     "CKM"_ov },
                    { "form-factors"_ok, "BSZ2015"_ov },
                    {            "D"_ok,       "s"_ov },
                    {            "q"_ok,       "d"_ov },
                    {            "I"_ok,     "1/2"_ov }
                };

                BToVectorDineutrino d(p, oo);

                const double eps = 1e-4;

                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0.00, 8.00), 2.851034e-06, eps);
                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(8.00, 16.00), 4.078386e-06, eps);
                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(16.00, 19.21), 1.112016e-06, eps);

                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0.00, 19.21), 8.04144e-06, eps);
            }
        }
} b_to_kstar_nu_nu_test;
