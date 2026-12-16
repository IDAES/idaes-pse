#################################################################################
# The Institute for the Design of Advanced Energy Systems Integrated Platform
# Framework (IDAES IP) was produced under the DOE Institute for the
# Design of Advanced Energy Systems (IDAES).
#
# Copyright (c) 2018-2026 by the software owners: The Regents of the
# University of California, through Lawrence Berkeley National Laboratory,
# National Technology & Engineering Solutions of Sandia, LLC, Carnegie Mellon
# University, West Virginia University Research Corporation, et al.
# All rights reserved.  Please see the files COPYRIGHT.md and LICENSE.md
# for full copyright and license information.
#################################################################################

import pyomo.environ as pyo
import pytest

from idaes.apps.grid_integration.pricetaker.price_taker_model import PriceTakerModel


@pytest.mark.unit
def test_overall_cashflow_bounds():
    """Cashflow lower bounds can be relaxed independently of the variable domain."""

    def build_flowsheet(m):
        m.LMP = pyo.Param(mutable=True, initialize=0)

    model = PriceTakerModel()
    model.append_lmp_data(lmp_data=[10, 20])
    model.build_multiperiod_model(flowsheet_func=build_flowsheet)
    model.add_hourly_cashflows()
    model.add_overall_cashflows()

    cf = model.cashflows
    for var in (cf.capex, cf.fom, cf.depreciation, cf.corporate_tax):
        assert var.domain is pyo.Reals
        assert var.lb == 0
        var.setlb(-1)
        assert var.lb == -1
