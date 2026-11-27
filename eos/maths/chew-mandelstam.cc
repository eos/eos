/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2023 Méril Reboud
 * Copyright (c) 2026 Simon Mutke
 * Copyright (c) 2026 Danny van Dyk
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

#include <eos/maths/chew-mandelstam.hh>
#include <eos/utils/kinematic.hh>

#include <cmath>

namespace eos
{
    namespace chew_mandelstam
    {
        namespace impl
        {
            // std::atan has branch points at +-i. The Chew-Mandelstam functions evaluate it at
            // z = s / sqrt(s * (mp^2 - s)), for which Re z >= 0 in the entire complex s plane,
            // with Re z = 0 only on the real axis. As mp -> 0 (physically negligible channel masses,
            // e.g. the e^+e^- channel), z approaches +-i on the cut s > mp^2, and Re z falls far
            // below the rounding error of std::sqrt; in libc++, which computes std::sqrt via
            // std::polar, even its sign is lost. Since the sign of Re z selects the side of atan's
            // branch cut, restore it.
            complex<double>
            atan_near_branch_point(const complex<double> & z)
            {
                return std::atan(complex<double>(std::abs(z.real()), z.imag()));
            }

            // Mean of f over the circle of radius r around s. For f analytic in the disc of radius R > r around s,
            // the trapezoidal rule on n points converges as (r / R)^n. The unequal-mass Chew-Mandelstam function is
            // analytic in the disc |s| < (m1 + m2)^2, but its closed form cancels catastrophically near s = 0.
            // Evaluating it on a circle with r = 1e-2 (m1 + m2)^2 instead avoids this cancellation.
            template <typename F_>
            complex<double>
            circle_mean(const F_ & f, const complex<double> & s, const double & r)
            {
                static constexpr unsigned n = 16;

                complex<double> result = 0.0;
                for (unsigned k = 0; k < n; ++k)
                {
                    result += f(s + std::polar(r, 2.0 * M_PI * (k + 0.5) / n));
                }

                return result / double(n);
            }

            // Limit of s_wave(s, m1, m2) for m2 -> 0. The logarithms of the general expression diverge
            // individually as log(m2), and only their sum remains finite.
            complex<double>
            s_wave_massless(const complex<double> & S, const double & m)
            {
                static const double pi = M_PI;

                // Adapt s to match Mathematica's behaviour on the branch cut
                const complex<double> s = S + complex<double>(0.0, 1e-15);

                // -log(1 - s / m^2) rather than log(m^2 / (m^2 - s)), since a complex division can flip the sign of a zero
                // imaginary part (e.g. Smith's algorithm in libgcc) and thereby select the wrong side of the cut.
                return -1.0 / 16.0 / pi / pi * (s - m * m) / s * std::log(1.0 - s / (m * m));
            }

            complex<double>
            s_wave_massless_prime(const complex<double> & S, const double & m)
            {
                static const double pi = M_PI;

                // Adapt s to match Mathematica's behaviour on the branch cut
                const complex<double> s = S + complex<double>(0.0, 1e-15);

                return -1.0 / 16.0 / pi / pi / s * (m * m / s * std::log(1.0 - s / (m * m)) + 1.0);
            }

            // The derivative of s_wave with respect to s.
            complex<double>
            s_wave_prime(const complex<double> & S, const double & m)
            {
                static const double pi = M_PI;

                // Near s = 0 the closed form cancels catastrophically. There, expand the dispersion relation
                // s_wave'(s) = 1/pi int ds' rho(s') / (s' - s)^2 in s / s_th with s_th = 4 m^2, which yields
                // s_wave'(s) = 1 / (16 pi^2 s_th) sum_k (k + 1) B(k + 1, 3/2) (s / s_th)^k.
                const double s_th = 4.0 * m * m;
                if (std::abs(S) < 1e-3 * s_th)
                {
                    const complex<double> z      = S / s_th;
                    complex<double>       zk     = 1.0;
                    complex<double>       result = 0.0;
                    double                beta   = 2.0 / 3.0;
                    for (unsigned k = 0; k < 8; ++k)
                    {
                        result += (k + 1.0) * beta * zk;
                        beta   *= (k + 1.0) / (k + 2.5);
                        zk     *= z;
                    }

                    return result / 16.0 / pi / pi / s_th;
                }

                // Adapt s to match Mathematica's behaviour on the branch cut
                const complex<double> s = S + complex<double>(0.0, 1e-15);

                const complex<double> sqkallen = std::sqrt(-lambda(s, { m, m }));

                return -1.0 / 16.0 / pi / pi / s * (1.0 - 4.0 * m * m / sqkallen * atan_near_branch_point(s / sqkallen));
            }

            complex<double>
            s_wave_prime(const complex<double> & S, const double & m1, const double & m2)
            {
                if (m1 == m2)
                {
                    return s_wave_prime(S, m1);
                }

                const double s_th = (m1 + m2) * (m1 + m2);
                // Below |s| = 1e-3 s_th the closed form loses more than six digits to cancellation. A radius of 1e-2 s_th keeps the
                // circle outside that disc, and far enough from the cut at s_th that the 16-point rule converges as (1e-2)^16.
                if (std::abs(S) < 1e-3 * s_th)
                {
                    return circle_mean([&](const complex<double> & z) { return s_wave_prime(z, m1, m2); }, S, 1e-2 * s_th);
                }

                if ((m1 == 0.0) || (m2 == 0.0))
                {
                    return s_wave_massless_prime(S, m1 + m2);
                }

                static const double pi = M_PI;

                const double mp = m1 + m2;
                const double mm = m1 - m2;

                // Adapt s to match Mathematica's behaviour on the branch cut
                const complex<double> s = S + complex<double>(0.0, 1e-15);

                const complex<double> sqkallen = std::sqrt(lambda(s, { m1, m2 }));

                return -1.0 / 16.0 / pi / pi / s
                       * (1.0 + (sqkallen / s + (m1 * m1 + m2 * m2 - s) / sqkallen) * std::log((m1 * m1 + m2 * m2 - s + sqkallen) / 2.0 / m1 / m2)
                          - mp * mm / s * std::log(m1 / m2));
            }

            // One pole of the partial-fraction decomposition of n_L(s)^2 [DGHHKvT:2025A], regular at s = pole.
            complex<double>
            L_wave_pole(const complex<double> & S, const complex<double> & pole, const double & m1, const double & m2)
            {
                const double mp = m1 + m2;

                // The difference quotient degenerates at the pole; use its limit there.
                if (std::abs(S - pole) < 1e-7)
                {
                    return s_wave(pole, m1, m2) / (mp * mp - pole) + s_wave_prime(pole, m1, m2);
                }

                return (s_wave(S, m1, m2) + (S - mp * mp) / (mp * mp - pole) * s_wave(pole, m1, m2)) / (S - pole);
            }

            // The pair of poles s_+- = a +- b of the partial-fraction decomposition of n_L(s)^2, contributing
            // (s_+ L(s_+) - s_- L(s_-)) / b. The pair is even in b and regular as b -> 0, where the poles coincide
            // and the difference quotient cancels catastrophically. For |b| below 1e-4 (|a| + (m1 + m2)^2), evaluate
            // the pair at that value of |b| instead, which approximates the limit to relative accuracy O(1e-8).
            complex<double>
            pole_pair(const complex<double> & S, const complex<double> & a, const complex<double> & b, const double & m1, const double & m2)
            {
                const double          h = 1e-4 * (std::abs(a) + (m1 + m2) * (m1 + m2));
                const complex<double> c = (std::abs(b) < h) ? complex<double>(h, 0.0) : b;

                return ((a + c) * L_wave_pole(S, a + c, m1, m2) - (a - c) * L_wave_pole(S, a - c, m1, m2)) / c;
            }

            // 2 i rho(s) n_l(s)^2 with i rho(s) = -sqrt(-lambda(s)) / (16 pi s), where n_l(s)^2 is rational in
            // u = lambda(s) / (4 s q0^2). The principal square root of -lambda = (s_+ - s) (s - s_-) is negative
            // real only for real s above threshold s_+ or below pseudothreshold s_-, which places the branch
            // cuts there and nowhere else. On the cut above threshold, the small positive imaginary part
            // added to s selects the upper lip, where i rho(s) = +i |rho(s)|.
            template <unsigned l_>
            complex<double>
            l_wave_disc(const complex<double> & S, const double & m1, const double & m2, const double & q0)
            {
                static const double pi = M_PI;

                const complex<double> s       = S + complex<double>(0.0, 1e-15);
                const complex<double> mlambda = -lambda(s, { m1, m2 });
                const complex<double> disc    = -2.0 * std::sqrt(mlambda) / 16.0 / pi / s;

                const complex<double> u = -mlambda / (4.0 * s * q0 * q0);

                if constexpr (l_ == 0)
                {
                    return disc;
                }
                else if constexpr (l_ == 1)
                {
                    return disc * u / (u + 1.0);
                }
                else if constexpr (l_ == 2)
                {
                    return disc * u * u / (u * u + 3.0 * u + 9.0);
                }
                else if constexpr (l_ == 3)
                {
                    return disc * u * u * u / (u * u * u + 6.0 * u * u + 45.0 * u + 225.0);
                }
                else if constexpr (l_ >= 4)
                {
                    static_assert(l_ <= 3, "Partial waves beyond l = 3 are not implemented");
                }
            }
        } // namespace impl

        complex<double>
        s_wave(const complex<double> & S, const double & m)
        {
            static const double pi = M_PI;

            // Adapt s to match Mathematica's behaviour on the branch cut
            const complex<double> s = S + complex<double>(0.0, 1e-15);

            return -1.0 / 8.0 / pi / pi * std::sqrt(4.0 * m * m - s) * impl::atan_near_branch_point(s / std::sqrt(-lambda(s, { m, m }))) / std::sqrt(s);
        }

        complex<double>
        s_wave(const complex<double> & S, const double & m1, const double & m2)
        {
            if (m1 == m2)
            {
                return s_wave(S, m1);
            }

            const double s_th = (m1 + m2) * (m1 + m2);
            // Below |s| = 1e-3 s_th the closed form loses more than three digits to cancellation. A radius of 1e-2 s_th keeps the
            // circle outside that disc, and far enough from the cut at s_th that the 16-point rule converges as (1e-2)^16.
            if (std::abs(S) < 1e-3 * s_th)
            {
                return impl::circle_mean([&](const complex<double> & z) { return s_wave(z, m1, m2); }, S, 1e-2 * s_th);
            }

            if ((m1 == 0.0) || (m2 == 0.0))
            {
                return impl::s_wave_massless(S, m1 + m2);
            }

            static const double pi = M_PI;

            const double mp = m1 + m2;
            const double mm = m1 - m2;

            // Adapt s to match Mathematica's behaviour on the branch cut
            const complex<double> s = S + complex<double>(0.0, 1e-15);

            const complex<double> sqkallen = std::sqrt(lambda(s, { m1, m2 }));

            return 1.0 / 16.0 / pi / pi * (sqkallen / s * std::log((m1 * m1 + m2 * m2 - s + sqkallen) / 2.0 / m1 / m2) - mp * mm / s * (1.0 - s / mp / mp) * std::log(m1 / m2));
        }

        complex<double>
        p_wave(const complex<double> & S, const double & m, const double & q0)
        {
            const double          mp    = 2.0 * m;
            const complex<double> delta = mp * mp - 4.0 * q0 * q0;

            // Partial fractions leave a single difference quotient of s_wave, singular only at s = delta.
            if (std::abs(S - delta) < 1e-7)
            {
                return -4.0 * q0 * q0 * impl::s_wave_prime(delta, m);
            }

            return (S - mp * mp) / (S - delta) * (s_wave(S, m) - s_wave(delta, m));
        }

        complex<double>
        p_wave(const complex<double> & S, const double & m1, const double & m2, const double & q0)
        {
            if (m1 == m2)
            {
                return p_wave(S, m1, q0);
            }

            const double          mp   = m1 + m2;
            const double          mm   = m1 - m2;
            const double          q0sq = q0 * q0;
            const complex<double> a    = m1 * m1 + m2 * m2 - 2.0 * q0sq;
            const complex<double> b    = std::sqrt(a * a - mp * mp * mm * mm);

            return s_wave(S, m1, m2) - 2.0 * q0sq * impl::pole_pair(S, a, b, m1, m2);
        }

        complex<double>
        d_wave(const complex<double> & S, const double & m, const double & q0)
        {
            return d_wave(S, m, m, q0);
        }

        complex<double>
        d_wave(const complex<double> & S, const double & m1, const double & m2, const double & q0)
        {
            const double          mp   = m1 + m2;
            const double          mm   = m1 - m2;
            const double          q0sq = q0 * q0;
            const complex<double> u1   = 3.0 / 2.0 * complex<double>(-1, std::sqrt(3.0));
            const complex<double> u2   = -3.0 / 2.0 * complex<double>(1, std::sqrt(3.0));
            const complex<double> a1   = m1 * m1 + m2 * m2 + 2.0 * q0sq * u1;
            const complex<double> b1   = std::sqrt(a1 * a1 - mp * mp * mm * mm);
            const complex<double> a2   = m1 * m1 + m2 * m2 + 2.0 * q0sq * u2;
            const complex<double> b2   = std::sqrt(a2 * a2 - mp * mp * mm * mm);

            return s_wave(S, m1, m2)
                   + 2.0 * q0sq * (u1 * u1 / (2.0 * u1 + 3.0) * impl::pole_pair(S, a1, b1, m1, m2) + u2 * u2 / (2.0 * u2 + 3.0) * impl::pole_pair(S, a2, b2, m1, m2));
        }

        complex<double>
        f_wave(const complex<double> & S, const double & m, const double & q0)
        {
            return f_wave(S, m, m, q0);
        }

        complex<double>
        f_wave(const complex<double> & S, const double & m1, const double & m2, const double & q0)
        {
            const double          mp   = m1 + m2;
            const double          mm   = m1 - m2;
            const double          q0sq = q0 * q0;
            const double          acbr = std::cbrt((75.0 * std::sqrt(5.0) - 151.0) / 2.0);
            const double          u1   = -2.0 + acbr - 11.0 / acbr;
            const complex<double> u2   = -2.0 + acbr * complex<double>(-1, std::sqrt(3.0)) / 2.0 + 5.5 / acbr * complex<double>(1, std::sqrt(3.0));
            const complex<double> u3   = -2.0 - acbr * complex<double>(1, std::sqrt(3.0)) / 2.0 - 5.5 / acbr * complex<double>(-1, std::sqrt(3.0));
            const complex<double> a1   = m1 * m1 + m2 * m2 + 2.0 * q0sq * u1;
            const complex<double> b1   = std::sqrt(a1 * a1 - mp * mp * mm * mm);
            const complex<double> a2   = m1 * m1 + m2 * m2 + 2.0 * q0sq * u2;
            const complex<double> b2   = std::sqrt(a2 * a2 - mp * mp * mm * mm);
            const complex<double> a3   = m1 * m1 + m2 * m2 + 2.0 * q0sq * u3;
            const complex<double> b3   = std::sqrt(a3 * a3 - mp * mp * mm * mm);

            return s_wave(S, m1, m2)
                   + 2.0 * q0sq
                             * (u1 * u1 * u1 / (3.0 * u1 * u1 + 12.0 * u1 + 45.0) * impl::pole_pair(S, a1, b1, m1, m2)
                                + u2 * u2 * u2 / (3.0 * u2 * u2 + 12.0 * u2 + 45.0) * impl::pole_pair(S, a2, b2, m1, m2)
                                + u3 * u3 * u3 / (3.0 * u3 * u3 + 12.0 * u3 + 45.0) * impl::pole_pair(S, a3, b3, m1, m2));
        }

        complex<double>
        s_wave_disc(const complex<double> & S, const double & m)
        {
            return impl::l_wave_disc<0>(S, m, m, 1.0);
        }

        complex<double>
        s_wave_disc(const complex<double> & S, const double & m1, const double & m2)
        {
            return impl::l_wave_disc<0>(S, m1, m2, 1.0);
        }

        complex<double>
        p_wave_disc(const complex<double> & S, const double & m, const double & q0)
        {
            return impl::l_wave_disc<1>(S, m, m, q0);
        }

        complex<double>
        p_wave_disc(const complex<double> & S, const double & m1, const double & m2, const double & q0)
        {
            return impl::l_wave_disc<1>(S, m1, m2, q0);
        }

        complex<double>
        d_wave_disc(const complex<double> & S, const double & m, const double & q0)
        {
            return impl::l_wave_disc<2>(S, m, m, q0);
        }

        complex<double>
        d_wave_disc(const complex<double> & S, const double & m1, const double & m2, const double & q0)
        {
            return impl::l_wave_disc<2>(S, m1, m2, q0);
        }

        complex<double>
        f_wave_disc(const complex<double> & S, const double & m, const double & q0)
        {
            return impl::l_wave_disc<3>(S, m, m, q0);
        }

        complex<double>
        f_wave_disc(const complex<double> & S, const double & m1, const double & m2, const double & q0)
        {
            return impl::l_wave_disc<3>(S, m1, m2, q0);
        }
    } // namespace chew_mandelstam
} // namespace eos
