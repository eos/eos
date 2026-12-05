/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2023 Méril Reboud
 * Copyright (c) 2025-2026 Danny van Dyk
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

#include <eos/c-decays/d-to-psd-l-nu.hh>
#include <eos/maths/complex.hh>
#include <eos/observable.hh>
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

class DToKLeptonNeutrinoTest : public TestCase
{
    public:
        DToKLeptonNeutrinoTest() :
            TestCase("d_to_k_l_nu_test")
        {
        }

        virtual void
        run() const
        {
            {
                Parameters p        = Parameters::Defaults();
                p["CKM::abs(V_cs)"] = 0.9734;
                p["mass::D_u"]      = 1.86483;
                p["mass::K_u"]      = 0.493677;

                p["D->K::alpha^f+_0@BSZ2015"] = 1.;
                p["D->K::alpha^f+_1@BSZ2015"] = 0.;
                p["D->K::alpha^f+_2@BSZ2015"] = 0.;
                p["D->K::alpha^f0_1@BSZ2015"] = 0.;
                p["D->K::alpha^f0_2@BSZ2015"] = 0.;
                p["D->K::alpha^fT_0@BSZ2015"] = 1.;
                p["D->K::alpha^fT_1@BSZ2015"] = 0.;
                p["D->K::alpha^fT_2@BSZ2015"] = 0.;

                Options oo{
                    {        "model"_ok,     "CKM"_ov },
                    { "form-factors"_ok, "BSZ2015"_ov },
                    {            "P"_ok,       "K"_ov },
                    {            "q"_ok,       "u"_ov },
                    {            "l"_ok,       "e"_ov },
                };

                DToPseudoscalarLeptonNeutrino d(p, oo);

                const double eps = 1e-5;

                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0.01, 1.), 0.04916404, eps);
                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0., 1.88), 0.06059538, eps);
            }
        }
} d_to_k_l_nu_test;

class CToDLeptonNeutrinoTest : public TestCase
{
    public:
        CToDLeptonNeutrinoTest() :
            TestCase("c_to_d_l_nu_test")
        {
        }

        virtual void
        run() const
        {
            // single-pole form factors, f_+ = 1 / (1 - q2 / m_{D^*}^2) and f_0 = 1 / (1 - q2 / m_{D_0}^2);
            // reference values from an independent implementation of dGamma/dq2, including the SM value of C_VL
            Parameters p           = Parameters::Defaults();
            p["CKM::abs(V_cd)"]    = 0.221;
            p["CKM::arg(V_cd)"]    = 0.0;
            p["WET::G_Fermi"]      = 1.1663787e-5;
            p["QM::hbar"]          = 6.582119569e-25;
            p["mass::e"]           = 0.000510999;
            p["mass::D_u"]         = 1.86484;
            p["mass::D_d"]         = 1.86966;
            p["mass::D_s"]         = 1.96835;
            p["mass::pi^+"]        = 0.13957;
            p["mass::pi^0"]        = 0.134977;
            p["mass::K_d"]         = 0.497611;
            p["life_time::D_u"]    = 4.101e-13;
            p["life_time::D_d"]    = 1.033e-12;
            p["life_time::D_s"]    = 5.04e-13;
            p["mass::D_u^*@HME"]   = 2.0103;
            p["mass::D_u,0@HME"]   = 2.105;
            p["QED::alpha_e(m_c)"] = 1.0 / 134.0;
            p["mass::Z"]           = 91.1876;
            p["dcnuee::mu"]        = 1.275;

            for (const auto & process : { "D->pi", "D_s->K" })
            {
                p[std::string(process) + "::alpha^f+_0@BSZ2015"] = 1.0;
                p[std::string(process) + "::alpha^f+_1@BSZ2015"] = 0.0;
                p[std::string(process) + "::alpha^f+_2@BSZ2015"] = 0.0;
                p[std::string(process) + "::alpha^f0_1@BSZ2015"] = 0.0;
                p[std::string(process) + "::alpha^f0_2@BSZ2015"] = 0.0;
            }

            const double eps = 1e-5;

            // D^0 -> pi^- e^+ nu
            {
                Options o{
                    {        "model"_ok,     "CKM"_ov },
                    { "form-factors"_ok, "BSZ2015"_ov },
                    {            "P"_ok,      "pi"_ov },
                    {            "q"_ok,       "u"_ov },
                    {            "l"_ok,       "e"_ov },
                };
                DToPseudoscalarLeptonNeutrino d(p, o);

                TEST_CHECK_RELATIVE_ERROR(d.differential_branching_ratio(0.5), 3.66393427e-03, eps);
                TEST_CHECK_RELATIVE_ERROR(d.differential_branching_ratio(1.5), 1.98325382e-03, eps);
                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0.01, 1.0), 3.62064332e-03, eps);
            }

            // D^+ -> pi^0 e^+ nu
            {
                Options o{
                    {        "model"_ok,     "CKM"_ov },
                    { "form-factors"_ok, "BSZ2015"_ov },
                    {            "P"_ok,      "pi"_ov },
                    {            "q"_ok,       "d"_ov },
                    {            "l"_ok,       "e"_ov },
                };
                DToPseudoscalarLeptonNeutrino d(p, o);

                TEST_CHECK_RELATIVE_ERROR(d.differential_branching_ratio(0.5), 4.67137418e-03, eps);
                TEST_CHECK_RELATIVE_ERROR(d.differential_branching_ratio(1.5), 2.56238176e-03, eps);
                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0.01, 1.0), 4.61616842e-03, eps);
            }

            // D_s^+ -> K^0 e^+ nu
            {
                Options o{
                    {        "model"_ok,     "CKM"_ov },
                    { "form-factors"_ok, "BSZ2015"_ov },
                    {            "P"_ok,       "K"_ov },
                    {            "q"_ok,       "s"_ov },
                    {            "l"_ok,       "e"_ov },
                };
                DToPseudoscalarLeptonNeutrino d(p, o);

                TEST_CHECK_RELATIVE_ERROR(d.differential_branching_ratio(0.5), 4.21098780e-03, eps);
                TEST_CHECK_RELATIVE_ERROR(d.differential_branching_ratio(1.5), 1.53088937e-03, eps);
                TEST_CHECK_RELATIVE_ERROR(d.integrated_branching_ratio(0.01, 1.0), 4.14544746e-03, eps);
            }
        }
} c_to_d_l_nu_test;
