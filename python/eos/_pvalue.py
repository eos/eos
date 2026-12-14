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

import scipy.stats as _stats


def local_pvalue(chi2, dof):
    r"""Return the p-value of the :math:`\chi^2` test statistic of a single likelihood element.

    With 0 d.o.f., :math:`\chi^2 = 0` is interpreted as :math:`p = 1` and :math:`\chi^2 > 0` as :math:`p = 0`.

    :param chi2: The value of the test statistic.
    :type chi2: float
    :param dof: The number of degrees of freedom.
    :type dof: int
    :returns: The p-value, or NaN if ``chi2`` is NaN or negative, or if ``dof`` is negative.
    :rtype: float
    """
    if dof < 0 or not chi2 >= 0.0:
        return float('nan')

    if dof == 0:
        return float(chi2 == 0.0)

    return float(_stats.chi2.sf(chi2, dof))


def global_pvalue(chi2, dof):
    r"""Return the p-value of the total :math:`\chi^2` test statistic at a best-fit point.

    :param chi2: The total value of the test statistic.
    :type chi2: float
    :param dof: The total number of degrees of freedom.
    :type dof: int
    :returns: The p-value, or ``None`` if ``chi2`` is NaN or negative, or if ``dof`` is not positive.
    :rtype: float | None
    """
    # a minimized chi^2 is rarely exactly 0, so the 0-d.o.f. interpretation of local_pvalue does not apply
    if dof <= 0 or not chi2 >= 0.0:
        return None

    return float(_stats.chi2.sf(chi2, dof))
