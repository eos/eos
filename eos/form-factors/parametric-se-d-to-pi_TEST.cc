/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2026-2027 Danny van Dyk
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

#include <eos/form-factors/parametric-se-impl-p-to-p.hh>

#include <test/test.hh>

using namespace test;
using namespace eos;

class DToPiSEFormFactorsTest : public TestCase
{
    public:
        DToPiSEFormFactorsTest() :
            TestCase("d_to_pi_se_form_factors_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            {
                Parameters p          = Parameters::Defaults();
                p["mass::D_u"]        = 1.86483;
                p["D->pi::a^f+_0@SE"] = 0.01;
                p["D->pi::a^f+_1@SE"] = -0.02;
                p["D->pi::a^fT_0@SE"] = 0.03;
                p["D->pi::a^fT_1@SE"] = -0.04;
                p["D->pi::a^f0_1@SE"] = 0.05;

                SEFormFactors<DToPi, PToP> ff(p, Options{});

                // t_+ lies above (m_D + m_pi)^2, so the measure covers the full unit circle and
                // f_+ = (a_0 + a_1 z) / (sqrt(2 pi) phi_+); no pole lies below t_+
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(-1.0), 0.078429619, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(0.5), 0.124441085, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(1.5), 0.186557004, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(2.5), 0.334684070, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(-1.0), 0.122827734, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(0.5), 0.0951038336, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(1.5), 0.0705271685, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(2.5), 0.0338566392, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(-1.0), 0.121540679, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(0.5), 0.187083081, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(1.5), 0.279883658, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(2.5), 0.512609916, eps);

                TEST_CHECK_NEARLY_EQUAL(ff.saturation_0p_v(), 0.00257959051, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_0m_a(), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_1m_v(), 0.0005, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_1p_a(), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_1m_t(), 0.0025, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_1p_t5(), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(ff.f_0(0.0), ff.f_p(0.0), eps);

                // f_- = (f_0 - f_+) (m_B^2 - m_P^2) / q^2, including its limit for q^2 -> 0
                TEST_CHECK_RELATIVE_ERROR(ff.f_m(1.5), (0.0705271685 - 0.186557004) * (1.867 * 1.867 - 0.135 * 0.135) / 1.5, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_m(0.0), (ff.f_m(-0.001) + ff.f_m(+0.001)) / 2.0, eps);
            }

            {
                Parameters p           = Parameters::Defaults();
                p["mass::D_s"]         = 1.96834;
                p["D_s->K::a^f+_0@SE"] = 0.01;
                p["D_s->K::a^f+_1@SE"] = -0.02;
                p["D_s->K::a^fT_0@SE"] = 0.03;
                p["D_s->K::a^fT_1@SE"] = -0.04;
                p["D_s->K::a^f0_1@SE"] = 0.05;

                SEFormFactors<DsToK, PToP> ff(p, Options{});

                TEST_CHECK_RELATIVE_ERROR(ff.f_p(-1.0), 0.324655632, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(0.5), 0.387916787, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(1.5), 0.454553539, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_p(2.0), 0.501893059, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(-1.0), 0.405976574, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(0.5), 0.339704235, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(1.5), 0.285822655, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_0(2.0), 0.253844280, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(-1.0), 0.403288519, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(0.5), 0.517229781, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(1.5), 0.644907261, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_t(2.0), 0.740037457, eps);

                TEST_CHECK_NEARLY_EQUAL(ff.saturation_0p_v(), 0.00791202553, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_1m_v(), 0.0005, eps);
                TEST_CHECK_NEARLY_EQUAL(ff.saturation_1m_t(), 0.0025, eps);

                TEST_CHECK_NEARLY_EQUAL(ff.f_0(0.0), ff.f_p(0.0), eps);

                // f_- = (f_0 - f_+) (m_B^2 - m_P^2) / q^2, including its limit for q^2 -> 0
                TEST_CHECK_RELATIVE_ERROR(ff.f_m(1.5), (0.285822655 - 0.454553539) * (1.968 * 1.968 - 0.492 * 0.492) / 1.5, eps);
                TEST_CHECK_RELATIVE_ERROR(ff.f_m(0.0), (ff.f_m(-0.001) + ff.f_m(+0.001)) / 2.0, eps);
            }
        }
} d_to_pi_se_form_factors_test;
