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

__author__ = (
    "Costing Team (A. Noring, A. Deshpande, B. Paul, D. Caballero, and M. Zamarripa)"
)
__version__ = "1.0.0"

import os
import re
from pyomo.core.base.expression import ScalarExpression
from pyomo.core.base.units_container import InconsistentUnitsError, UnitsError
import pyomo.environ as pyo
import pytest
from idaes.core import FlowsheetBlock, UnitModelBlock, UnitModelCostingBlock
from idaes.core.solvers import get_solver
import idaes.core.util.scaling as iscale
from idaes.core.util.model_diagnostics import DiagnosticsToolbox
from idaes.core.util.model_statistics import degrees_of_freedom
from idaes.models_extra.power_generation.costing.power_plant_costing import (
    PowerPlantCosting,
    PowerPlantCostingData,
)
from pyomo.environ import units as pyunits


@pytest.mark.parametrize(
    "tech",
    [
        1,
        2,
        3,
        4,
        5,
        6,
        7,
        8,
        9,
        10,  # this is not a power plant tech, but test for coverage and to ensure it works as expected
    ],
)
@pytest.mark.component
def test_PP_costing_with_all_methods(tech, capsys):
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        Lang_factor=2,
        has_fixed_OM=True,
        has_variable_OM=True,
        has_taxes_and_credits=True,
        has_production_credit_phaseout=True,
        phaseout_fractions=dict(zip([2031, 2032, 2033], [75, 50, 25])),
        has_net_present_value=True,
        has_capital_expenditure_period=True,
        capital_expenditure_percentages=[10, 60, 30],
        has_economy_of_numbers=True,
        CEPCI_year="2018",
        tech=tech,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.2", "1.3", "1.4", "2.1", "2.2", "4.11", "4.15", "4.16"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler.coal_mass_flow.fix()
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # total fuel feed
    # accounts 3.x are for start up systems and miscellaneous plant equipment
    # accounts 7.x are for ductwork and stack foundations
    fuel_accounts = ["3.6", "3.9", "7.3", "7.5"]
    m.fs.fuel_feed = UnitModelBlock()
    m.fs.fuel_feed.total_fuel_feed = pyo.Var(
        initialize=603246, units=pyunits.lb / pyunits.hr
    )
    m.fs.fuel_feed.total_fuel_feed.fix()
    m.fs.fuel_feed.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": fuel_accounts,
            "scaled_param": m.fs.fuel_feed.total_fuel_feed,
            "tech": 2,
            "ccs": "A",
        },
    )

    # HP BFW flow rate
    # accounts 3.x are for feedwater systems
    # account 4.9 is for the boiler
    # account 8.4 is steam piping
    BFW_accounts = ["3.1", "3.3", "3.5", "4.9", "8.4"]
    m.fs.bfp = UnitModelBlock()
    m.fs.bfp.BFW_mass_flow = pyo.Var(initialize=5316158, units=pyunits.lb / pyunits.hr)
    m.fs.bfp.BFW_mass_flow.fix()
    m.fs.bfp.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": BFW_accounts,
            "scaled_param": m.fs.bfp.BFW_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Steam turbine power
    # accounts 8.x are for the steam turbine and its foundations
    power_accounts = ["8.1"]
    m.fs.turb = UnitModelBlock()
    m.fs.turb.power = pyo.Var(initialize=769600, units=pyunits.kW)
    m.fs.turb.power.fix()
    m.fs.turb.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": power_accounts,
            "scaled_param": m.fs.turb.power,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Condernser duty
    cond_accounts = ["8.3"]
    m.fs.condenser = UnitModelBlock()
    m.fs.condenser.duty_MMBtu = pyo.Var(
        initialize=2016, units=pyunits.MBtu / pyunits.hr
    )
    m.fs.condenser.duty_MMBtu.fix()
    m.fs.condenser.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": cond_accounts,
            "scaled_param": m.fs.condenser.duty_MMBtu,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Circulating water flow rate
    # accounts 9.x are for circulating water systems
    # account 14.5 is for the pumphouse
    circ_accounts = ["9.2", "9.3", "9.4", "9.6", "9.7", "14.5"]
    m.fs.circulating_water = UnitModelBlock()
    m.fs.circulating_water.vol_flow = pyo.Var(
        initialize=463371, units=pyunits.gal / pyunits.min
    )
    m.fs.circulating_water.vol_flow.fix()
    m.fs.circulating_water.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": circ_accounts,
            "scaled_param": m.fs.circulating_water.vol_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Ash flow rate
    # accounts are for ash storage and handling
    ash_accounts = ["10.6", "10.7", "10.9"]
    m.fs.ash_handling = UnitModelBlock()
    m.fs.ash_handling.ash_mass_flow = pyo.Var(
        initialize=66903, units=pyunits.lb / pyunits.hr
    )
    m.fs.ash_handling.ash_mass_flow.fix()
    m.fs.ash_handling.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": ash_accounts,
            "scaled_param": m.fs.ash_handling.ash_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    resources = ["natural_gas", "solvent"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
        feedstock=[
            "natural_gas",
        ],
        feedstock_rate=m.fs.NG_rate[0],
        chemicals=[
            "solvent",
        ],
        chemicals_inventory=[
            "solvent",
        ],
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    if tech == 1:  # check power plant reports methods
        # some values will be different for other PP tech values, don't need to check them all here

        PowerPlantCostingData.display_total_plant_costs(m.fs.costing)
        PowerPlantCostingData.display_bare_erected_costs(m.fs.costing)

        PowerPlantCostingData.report(m.fs.costing, export=True)

        # check exported file
        assert os.path.exists(os.path.join(os.getcwd(), "costing_report.csv"))
        # cleanup
        os.remove(os.path.join(os.getcwd(), "costing_report.csv"))
        assert not os.path.exists(os.path.join(os.getcwd(), "costing_report.csv"))

        # check report - the indents are intentional for formatting
        expected = {
            "Value": {
                "Capacity Factor": 0.85000,
                "Estimated Operating Days Per Year": 310.46,
                "Plant Cost Units": "MUSD_2018",
                "Total TPC [$MM]": 906.53,
                "    Total Bare Erected Cost [$MM]": 737.39,
                "    Installation Cost [$MM]": 169.14,
                "    Other Plant Costs [$MM]": 1.0000e-12,
                "Total Overnight Cost [$MM]": 1135.2,
                "    Land Cost [$MM]": 0.0000,
                "    Additional Waste Cost [$MM]": 0.0000,
                "    Additional Chemicals Cost [$MM]": 0.0000,
                "Total As Spent Cost [$MM]": 1240.7,
                "Annualized Capital Cost [$MM/year]": 87.719,
                "Total Fixed O&M Cost [$MM/year]": 28.673,
                "    Annual Labor Costs [$MM/year]": 2.6324,
                "        Annual Operating Labor Cost [$MM/year]": 2.6324,
                "        Annual Technical Labor Cost [$MM/year]": 1.0000e-12,
                "    Maintenance Labor Cost [$MM/year]": 5.8018,
                "    Admin Support and Labor Cost [$MM/year]": 2.1086,
                "    Property Taxes and Insurance Cost [$MM/year]": 18.131,
                "    Other Fixed Costs [$MM/year]": 1.0000e-12,
                "    Fixed Costs From Custom Cost Models [$MM/year]": 1.0000e-12,
                "Total Variable O&M Cost Operating Capacity [$MM/year]": 157.19,
                "Total Variable O&M Cost Full Capacity [$MM/year]": 184.92,
                "    Total Variable Waste Cost [$MM/year]": 0,
                "    Total Variable Chemicals Cost [$MM/year]": 7.3050,
                "    Other Variable Costs [$MM/year]": 1.0000e-12,
                "    Variable Costs From Custom Cost Models [$MM/year]": 1.0000e-12,
                "Annualized Cost excluding all transport [$MM/year]": 273.58,
                "Cost of Production [$/megawatt_hour]": 56.487,
                "Transport Cost Of Product [$MM]": 0.0000,
                "Cost of Feedstock [$/megabritish_thermal_unit]": 8.4992,
                "Transport Cost Of Feedstock [$MM]": 0.0000,
                "Transport Cost of Captured CO2 [$MM]": 0.0000,
                "Total Sales Revenue [$MM/year]": 1.7532e-08,
                "Net Present Value [$MM]": -1486.6,
                "Net Tax Owed [$MM/year]": 2.6065e-11,
                "    Royalty Charge [$MM/year]": 1.1396e-09,
                "    Mineral Depletion Charge [$MM/year]": 2.2949e-09,
                "    Production Incentive Charge [$MM/year]": 21.360,
                "    Income Tax [$MM/year]": -78.343,
                "    Additional Tax Owed [$MM/year]": 1.0000e-12,
                "    Additional Tax Credit [$MM/year]": 1.0000e-12,
            }
        }

        assert m.fs.costing.report_dir["Value"].keys() == expected["Value"].keys()

        for k in m.fs.costing.report_dir["Value"]:
            if k == "Plant Cost Units":
                assert m.fs.costing.report_dir["Value"][k] == "MUSD_2018"
            else:
                assert m.fs.costing.report_dir["Value"][k] == pytest.approx(
                    expected["Value"][k], rel=1e-4
                ), f"Value mismatch for key {k}"


@pytest.mark.unit
def test_PP_costing_exp():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.2", "1.3", "1.4", "2.1", "2.2", "4.11", "4.15", "4.16"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Expression(
        expr=7238.95 * pyunits.ton / pyunits.day
    )
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )


@pytest.mark.unit
def test_PP_costing_err1():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.2", "1.3", "1.4", "2.1", "2.2", "4.11", "4.15", "4.16"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Expression(
        expr=7238.95 * pyunits.ton / pyunits.day + 1 * pyunits.gal
    )
    with pytest.raises(UnitsError):
        m.fs.boiler.costing = UnitModelCostingBlock(
            flowsheet_costing_block=m.fs.costing,
            costing_method=PowerPlantCostingData.get_equipment_costing,
            costing_method_arguments={
                "cost_accounts": coal_accounts,
                "scaled_param": m.fs.boiler.coal_mass_flow,
                "tech": 2,
                "ccs": "A",
            },
        )


@pytest.mark.unit
def test_PP_costing_err2():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.2", "1.3", "1.4", "2.1", "2.2", "4.11", "4.15", "4.16"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Expression(expr=7238.95 * pyunits.ton)
    with pytest.raises(UnitsError):
        m.fs.boiler.costing = UnitModelCostingBlock(
            flowsheet_costing_block=m.fs.costing,
            costing_method=PowerPlantCostingData.get_equipment_costing,
            costing_method_arguments={
                "cost_accounts": coal_accounts,
                "scaled_param": m.fs.boiler.coal_mass_flow,
                "tech": 2,
                "ccs": "A",
            },
        )


@pytest.mark.unit
def test_invalid_currency_units():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)

    with pytest.raises(
        AttributeError,
        match=re.escape(
            "CEPCI_year notavalidvalue is not a valid currency base "
            "option. Valid CEPCI options include CE500, CE394, years from 1990 "
            "to 2023, or user-defined units such as 2019_Sep and UKy_2019."
        ),
    ):
        m.fs.costing = PowerPlantCosting(tech=2, CEPCI_year="notavalidvalue")


@pytest.mark.component
def test_PP_costing():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.2", "1.3", "1.4", "2.1", "2.2", "4.11", "4.15", "4.16"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler.coal_mass_flow.fix()
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # total fuel feed
    # accounts 3.x are for start up systems and miscellaneous plant equipment
    # accounts 7.x are for ductwork and stack foundations
    fuel_accounts = ["3.6", "3.9", "7.3", "7.5"]
    m.fs.fuel_feed = UnitModelBlock()
    m.fs.fuel_feed.total_fuel_feed = pyo.Var(
        initialize=603246, units=pyunits.lb / pyunits.hr
    )
    m.fs.fuel_feed.total_fuel_feed.fix()
    m.fs.fuel_feed.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": fuel_accounts,
            "scaled_param": m.fs.fuel_feed.total_fuel_feed,
            "tech": 2,
            "ccs": "A",
        },
    )

    # HP BFW flow rate
    # accounts 3.x are for feedwater systems
    # account 4.9 is for the boiler
    # account 8.4 is steam piping
    BFW_accounts = ["3.1", "3.3", "3.5", "4.9", "8.4"]
    m.fs.bfp = UnitModelBlock()
    m.fs.bfp.BFW_mass_flow = pyo.Var(initialize=5316158, units=pyunits.lb / pyunits.hr)
    m.fs.bfp.BFW_mass_flow.fix()
    m.fs.bfp.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": BFW_accounts,
            "scaled_param": m.fs.bfp.BFW_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Steam turbine power
    # accounts 8.x are for the steam turbine and its foundations
    power_accounts = ["8.1"]
    m.fs.turb = UnitModelBlock()
    m.fs.turb.power = pyo.Var(initialize=769600, units=pyunits.kW)
    m.fs.turb.power.fix()
    m.fs.turb.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": power_accounts,
            "scaled_param": m.fs.turb.power,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Condernser duty
    cond_accounts = ["8.3"]
    m.fs.condenser = UnitModelBlock()
    m.fs.condenser.duty_MMBtu = pyo.Var(
        initialize=2016, units=pyunits.MBtu / pyunits.hr
    )
    m.fs.condenser.duty_MMBtu.fix()
    m.fs.condenser.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": cond_accounts,
            "scaled_param": m.fs.condenser.duty_MMBtu,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Circulating water flow rate
    # accounts 9.x are for circulating water systems
    # account 14.5 is for the pumphouse
    circ_accounts = ["9.2", "9.3", "9.4", "9.6", "9.7", "14.5"]
    m.fs.circulating_water = UnitModelBlock()
    m.fs.circulating_water.vol_flow = pyo.Var(
        initialize=463371, units=pyunits.gal / pyunits.min
    )
    m.fs.circulating_water.vol_flow.fix()
    m.fs.circulating_water.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": circ_accounts,
            "scaled_param": m.fs.circulating_water.vol_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Ash flow rate
    # accounts are for ash storage and handling
    ash_accounts = ["10.6", "10.7", "10.9"]
    m.fs.ash_handling = UnitModelBlock()
    m.fs.ash_handling.ash_mass_flow = pyo.Var(
        initialize=66903, units=pyunits.lb / pyunits.hr
    )
    m.fs.ash_handling.ash_mass_flow.fix()
    m.fs.ash_handling.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": ash_accounts,
            "scaled_param": m.fs.ash_handling.ash_mass_flow,
            "tech": 2,
            "ccs": "A",
        },
    )

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    resources = ["natural_gas", "solvent"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    assert results.solver.termination_condition == pyo.TerminationCondition.optimal

    #  all numbers come from the NETL excel file:
    # "201.001.001_BBR4 COE Spreadsheet_Rev0U_20190919_njk.xlsm"
    m.fs.boiler.costing.display()
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.1"]), abs=1e-1)
        == 2306 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.2"]), abs=1e-1)
        == 6385 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.3"]), abs=1e-1)
        == 59527 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.4"]), abs=1e-1)
        == 8086 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["2.1"]), abs=1e-1)
        == 4073 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["2.2"]), abs=1e-1)
        == 13976 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["4.11"]), abs=1e-1)
        == 3751 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["4.15"]), abs=1e-1)
        == 197 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["4.16"]), abs=1e-1)
        == 1014 / 1e3
    )

    assert (
        pytest.approx(
            pyo.value(m.fs.fuel_feed.costing.total_plant_cost["3.6"]), abs=1e-1
        )
        == 4864 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.fuel_feed.costing.total_plant_cost["3.9"]), abs=1e-1
        )
        == 522 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.fuel_feed.costing.total_plant_cost["7.3"]), abs=1e-1
        )
        == 1710 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.fuel_feed.costing.total_plant_cost["7.5"]), abs=1e-1
        )
        == 647 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.bfp.costing.total_plant_cost["3.1"]), abs=1e-1)
        == 19233 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.bfp.costing.total_plant_cost["3.3"]), abs=1e-1)
        == 6897 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.bfp.costing.total_plant_cost["3.5"]), abs=1e-1)
        == 2366 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.bfp.costing.total_plant_cost["4.9"]), abs=1e-1)
        == 572550 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.bfp.costing.total_plant_cost["8.4"]), abs=1e-1)
        == 81916 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.turb.costing.total_plant_cost["8.1"]), abs=1e-1)
        == 110166 / 1e3
    )

    assert (
        pytest.approx(
            pyo.value(m.fs.condenser.costing.total_plant_cost["8.3"]), abs=1e-1
        )
        == 21223 / 1e3
    )

    assert (
        pytest.approx(
            pyo.value(m.fs.circulating_water.costing.total_plant_cost["9.2"]), abs=1e-1
        )
        == 4133 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.circulating_water.costing.total_plant_cost["9.3"]), abs=1e-1
        )
        == 25518 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.circulating_water.costing.total_plant_cost["9.4"]), abs=1e-1
        )
        == 19859 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.circulating_water.costing.total_plant_cost["9.6"]), abs=1e-1
        )
        == 2870 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.circulating_water.costing.total_plant_cost["9.7"]), abs=1e-1
        )
        == 2690 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.circulating_water.costing.total_plant_cost["14.5"]), abs=1e-1
        )
        == 464 / 1e3
    )

    assert (
        pytest.approx(
            pyo.value(m.fs.ash_handling.costing.total_plant_cost["10.6"]), abs=1e-1
        )
        == 6429 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.ash_handling.costing.total_plant_cost["10.7"]), abs=1e-1
        )
        == 10725 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.ash_handling.costing.total_plant_cost["10.9"]), abs=1e-1
        )
        == 2564 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.costing.total_TPC), abs=1e-1) == 996662 / 1e3
    )  # 993753 / 1e3


@pytest.mark.component
def test_PP_costing_CEPCI_year():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(tech=2)

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.2", "1.3", "1.4", "2.1", "2.2", "4.11", "4.15", "4.16"]
    m.fs.boiler_2018 = UnitModelBlock()
    m.fs.boiler_2018.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler_2018.coal_mass_flow.fix()
    m.fs.boiler_2018.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler_2018.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
            # the default is 2018
        },
    )

    m.fs.boiler_2019_Sep = UnitModelBlock()
    m.fs.boiler_2019_Sep.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler_2019_Sep.coal_mass_flow.fix()
    m.fs.boiler_2019_Sep.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler_2019_Sep.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
            "CEPCI_year": "2019_Sep",
        },
    )

    m.fs.boiler_2020 = UnitModelBlock()
    m.fs.boiler_2020.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler_2020.coal_mass_flow.fix()
    m.fs.boiler_2020.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler_2020.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
            "CEPCI_year": "2020",
        },
    )

    m.fs.boiler_CE500 = UnitModelBlock()
    m.fs.boiler_CE500.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler_CE500.coal_mass_flow.fix()
    m.fs.boiler_CE500.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler_CE500.coal_mass_flow,
            "tech": 2,
            "ccs": "A",
            "CEPCI_year": "CE500",
        },
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    # check that total plant cost ratios match expected currency conversions
    for account in coal_accounts:
        # USD_2018 = CE 603.1
        assert (
            pytest.approx(
                pyo.value(
                    m.fs.boiler_2018.costing.total_plant_cost[account]
                    / m.fs.boiler_CE500.costing.total_plant_cost[account]
                ),
                abs=1e-1,
            )
            == 603.1 / 500
        )

        # USD_2019_Sep = CE 599.3
        assert (
            pytest.approx(
                pyo.value(
                    m.fs.boiler_2019_Sep.costing.total_plant_cost[account]
                    / m.fs.boiler_CE500.costing.total_plant_cost[account]
                ),
                abs=1e-1,
            )
            == 599.3 / 500
        )

        # USD_2020 = CE 596.2
        assert (
            pytest.approx(
                pyo.value(
                    m.fs.boiler_2020.costing.total_plant_cost[account]
                    / m.fs.boiler_CE500.costing.total_plant_cost[account]
                ),
                abs=1e-1,
            )
            == 596.2 / 500
        )


@pytest.mark.component
def test_PP_costing_additional_costing_params_no_conflicts():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(tech=2)

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # create new account to test, this doesn't match any existing accounts
    # this is just a test, so just change year on 1.1 for new "data"
    additional_costing_params = {
        "1": {
            "A": {
                "1.1.newaccount": {
                    "Account Name": "Coal Receive & Unload",
                    "BEC": 1504.0143517610745,
                    "BEC_units": "K$2020",
                    "Eng Fee": 0.175,
                    "Exponent": 0.62,
                    "Process Contingency": 0.0,
                    "Process Parameter": "Coal Feed Rate",
                    "Project Contingency": 0.15,
                    "RP Value": 5904.5598,
                    "Units": "ton/d",
                },
            }
        }
    }

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1", "1.1.newaccount"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler.coal_mass_flow.fix()
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler.coal_mass_flow,
            "tech": 1,
            "ccs": "A",
            "additional_costing_params": [
                additional_costing_params,
            ],
            # default to no overwrite, should matter since it doesn't match
        },
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    # check that the two accounts have expected, different values
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.1"]), abs=1e-1)
        == 2306 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.boiler.costing.total_plant_cost["1.1.newaccount"]), abs=1e-1
        )
        == 2333 / 1e3
    )


@pytest.mark.unit
def test_PP_costing_additional_costing_params_no_overwrite():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(tech=2)

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # create new account to test, this is a "new" entry for 1.1
    additional_costing_params = {
        "1": {
            "A": {
                "1.1": {
                    "Account Name": "Coal Receive & Unload",
                    "BEC": 1504.0143517610745,
                    "BEC_units": "K$2020",
                    "Eng Fee": 0.175,
                    "Exponent": 0.62,
                    "Process Contingency": 0.0,
                    "Process Parameter": "Coal Feed Rate",
                    "Project Contingency": 0.15,
                    "RP Value": 5904.5598,
                    "Units": "ton/d",
                },
            }
        }
    }

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler.coal_mass_flow.fix()
    # check that existing account was not replaced, and duplicate throws error
    with pytest.raises(
        ValueError,
        match="Data already exists for Account 1.1 "
        "using technology 1 with CCS A. "
        "Please confirm that the custom "
        "account dictionary is correct, or "
        "add the new parameters as a new "
        "account. To use the custom account "
        "dictionary for all conflicts, please "
        "pass the argument use_additional_costing_params "
        "as True.",
    ):
        m.fs.boiler.costing = UnitModelCostingBlock(
            flowsheet_costing_block=m.fs.costing,
            costing_method=PowerPlantCostingData.get_equipment_costing,
            costing_method_arguments={
                "cost_accounts": coal_accounts,
                "scaled_param": m.fs.boiler.coal_mass_flow,
                "tech": 1,
                "ccs": "A",
                "additional_costing_params": [
                    additional_costing_params,
                ],
                "use_additional_costing_params": False,
            },
        )


@pytest.mark.unit
def test_PP_costing_additional_costing_params_no_overwrite_different_account():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(tech=2)

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # create new account to test, this is a "new" entry for 1.1
    additional_costing_params = {
        "1": {
            "A": {
                "1.1": {
                    "Account Name": "Coal Receive & Unload",
                    "BEC": 1504.0143517610745,
                    "BEC_units": "K$2020",
                    "Eng Fee": 0.175,
                    "Exponent": 0.62,
                    "Process Contingency": 0.0,
                    "Process Parameter": "Coal Feed Rate",
                    "Project Contingency": 0.15,
                    "RP Value": 5904.5598,
                    "Units": "ton/d",
                },
            }
        }
    }

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.2"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler.coal_mass_flow.fix()
    # check that error is not thrown because this is not account 1.1
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler.coal_mass_flow,
            "tech": 1,
            "ccs": "A",
            "additional_costing_params": [
                additional_costing_params,
            ],
            "use_additional_costing_params": False,
        },
    )

    # adding a check just to make sure everything works as expected
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.2"]), abs=1e-1)
        == 4165 / 1e3
    )


@pytest.mark.component
def test_PP_costing_additional_costing_params_allow_overwrite():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(tech=2)

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # create new account to test, this is a "new" entry for 1.1
    additional_costing_params = {
        "1": {
            "A": {
                "1.1": {
                    "Account Name": "Coal Receive & Unload",
                    "BEC": 1504.0143517610745,
                    "BEC_units": "K$2020",
                    "Eng Fee": 0.175,
                    "Exponent": 0.62,
                    "Process Contingency": 0.0,
                    "Process Parameter": "Coal Feed Rate",
                    "Project Contingency": 0.15,
                    "RP Value": 5904.5598,
                    "Units": "ton/d",
                },
            }
        }
    }

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # coal flow rate
    # accounts 1.x and 2.x are coal handling, preparation and feed
    # accounts 4.x are for boiler BOP and foundations
    coal_accounts = ["1.1"]
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.coal_mass_flow = pyo.Var(
        initialize=7238.95, units=pyunits.ton / pyunits.day
    )
    m.fs.boiler.coal_mass_flow.fix()
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.boiler.coal_mass_flow,
            "tech": 1,
            "ccs": "A",
            "additional_costing_params": [
                additional_costing_params,
            ],
            "use_additional_costing_params": True,
        },
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    # check that existing account was replaced, and the new data was used
    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.total_plant_cost["1.1"]), abs=1e-1)
        == 2333 / 1e3
    )


@pytest.mark.unit
def test_build_process_costs_emptymodel():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    resources = ["natural_gas", "solvent"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    assert not hasattr(m.fs.costing, "total_TPC")
    assert not hasattr(m.fs.costing, "total_TPC_eq")

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
    )

    assert hasattr(m.fs.costing, "total_TPC")
    assert isinstance(m.fs.costing.total_TPC, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "total_TPC_eq")
    assert isinstance(m.fs.costing.total_TPC_eq, pyo.Constraint)


@pytest.mark.unit
def test_build_process_costs_emptymodel_noarguments():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
    )

    # Fixed and Variable Costs:
    # build variable costs components

    assert not hasattr(m.fs.costing, "total_TPC")
    assert not hasattr(m.fs.costing, "total_TPC_eq")

    m.fs.costing.build_process_costs()

    assert hasattr(m.fs.costing, "total_TPC")
    assert isinstance(m.fs.costing.total_TPC, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "total_TPC_eq")
    assert isinstance(m.fs.costing.total_TPC_eq, pyo.Constraint)


@pytest.mark.unit
def test_build_process_costs_fixedonly():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    m.fs.costing.build_process_costs()

    assert hasattr(m.fs.costing, "annual_operating_labor_cost")
    assert isinstance(m.fs.costing.annual_operating_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "maintenance_labor_cost")
    assert isinstance(m.fs.costing.maintenance_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "admin_and_support_labor_cost")
    assert isinstance(m.fs.costing.admin_and_support_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "property_taxes_and_insurance_cost")
    assert isinstance(m.fs.costing.property_taxes_and_insurance_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "total_fixed_OM_cost")
    assert isinstance(m.fs.costing.total_fixed_OM_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "other_fixed_costs")
    assert isinstance(m.fs.costing.other_fixed_costs, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "maintenance_material_cost")
    assert isinstance(m.fs.costing.maintenance_material_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "annual_labor_cost_eq")
    assert isinstance(m.fs.costing.annual_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "maintenance_labor_cost_eq")
    assert isinstance(m.fs.costing.maintenance_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "admin_and_support_labor_cost_eq")
    assert isinstance(m.fs.costing.admin_and_support_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "property_taxes_and_insurance_cost_eq")
    assert isinstance(m.fs.costing.property_taxes_and_insurance_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "total_fixed_OM_cost_eq")
    assert isinstance(m.fs.costing.total_fixed_OM_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "maintenance_material_cost_eq")
    assert isinstance(m.fs.costing.maintenance_material_cost_eq, pyo.Constraint)


@pytest.mark.unit
def test_build_process_costs_fixedonly_noarguments():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components

    m.fs.costing.build_process_costs()

    assert hasattr(m.fs.costing, "annual_operating_labor_cost")
    assert isinstance(m.fs.costing.annual_operating_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "maintenance_labor_cost")
    assert isinstance(m.fs.costing.maintenance_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "admin_and_support_labor_cost")
    assert isinstance(m.fs.costing.admin_and_support_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "property_taxes_and_insurance_cost")
    assert isinstance(m.fs.costing.property_taxes_and_insurance_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "total_fixed_OM_cost")
    assert isinstance(m.fs.costing.total_fixed_OM_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "other_fixed_costs")
    assert isinstance(m.fs.costing.other_fixed_costs, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "maintenance_material_cost")
    assert isinstance(m.fs.costing.maintenance_material_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "annual_labor_cost_eq")
    assert isinstance(m.fs.costing.annual_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "maintenance_labor_cost_eq")
    assert isinstance(m.fs.costing.maintenance_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "admin_and_support_labor_cost_eq")
    assert isinstance(m.fs.costing.admin_and_support_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "property_taxes_and_insurance_cost_eq")
    assert isinstance(m.fs.costing.property_taxes_and_insurance_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "total_fixed_OM_cost_eq")
    assert isinstance(m.fs.costing.total_fixed_OM_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "maintenance_material_cost_eq")
    assert isinstance(m.fs.costing.maintenance_material_cost_eq, pyo.Constraint)


@pytest.mark.unit
def test_build_process_costs_variableonly():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    resources = ["natural_gas", "solvent"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
    )

    assert hasattr(m.fs.costing, "variable_operating_costs")
    assert isinstance(m.fs.costing.variable_operating_costs, pyo.Var)
    assert hasattr(m.fs.costing, "other_variable_costs")
    assert isinstance(m.fs.costing.other_variable_costs, pyo.Var)
    assert hasattr(m.fs.costing, "total_variable_OM_cost")
    assert isinstance(m.fs.costing.total_variable_OM_cost, pyo.Var)
    assert hasattr(m.fs.costing, "variable_cost_eq")
    assert isinstance(m.fs.costing.variable_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "total_variable_cost_eq")
    assert isinstance(m.fs.costing.total_variable_cost_eq, pyo.Constraint)


@pytest.mark.unit
def test_build_process_costs_variableonly_noarguments():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components

    # methods don't require net_power, will fail on next error
    with pytest.raises(TypeError, match="resources argument must be a dictionary"):
        m.fs.costing.build_process_costs()

    # checking that same error occurs whether net_power is passed or not
    delattr(m.fs, "costing")
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()
    with pytest.raises(TypeError, match="resources argument must be a dictionary"):
        m.fs.costing.build_process_costs(
            production_rate=m.fs.net_power[0],
        )

    delattr(m.fs, "costing")
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    resources = list()
    rates = list()
    with pytest.raises(TypeError, match="prices argument must be a dictionary"):
        m.fs.costing.build_process_costs(
            production_rate=m.fs.net_power[0],
            resources=dict(zip(resources, rates)),
            resource_prices="foo",
        )

    delattr(m.fs, "costing")
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    prices = dict()
    # fuel being None should not raise an Exception

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=None,
    )


@pytest.mark.unit
def test_build_process_costs_allOM():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(
        expr=156000 * pyunits.USD_2018 * (30 / 120) ** (0.78)
    )
    m.fs.CO2_capture_rate = pyo.Var(initialize=1, units=pyunits.ton / pyunits.year)
    m.fs.transport_cost = pyo.Var(
        initialize=10e-6, units=pyunits.MUSD_2018 / pyunits.ton
    )  # $MM/ton
    m.fs.costing.testing = True
    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
        waste=[
            "waste_sorbent",
        ],
        chemicals=[
            "sorbent",
        ],
        chemicals_inventory=[
            "solvent",
        ],
        land_cost=m.fs.costing.land_cost,
        transport_per_unit_CO2_cost=m.fs.transport_cost,
        CO2_capture_rate=m.fs.CO2_capture_rate,
    )

    assert hasattr(m.fs.costing, "annual_operating_labor_cost")
    assert isinstance(m.fs.costing.annual_operating_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "maintenance_labor_cost")
    assert isinstance(m.fs.costing.maintenance_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "admin_and_support_labor_cost")
    assert isinstance(m.fs.costing.admin_and_support_labor_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "property_taxes_and_insurance_cost")
    assert isinstance(m.fs.costing.property_taxes_and_insurance_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "total_fixed_OM_cost")
    assert isinstance(m.fs.costing.total_fixed_OM_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "other_fixed_costs")
    assert isinstance(m.fs.costing.other_fixed_costs, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "maintenance_material_cost")
    assert isinstance(m.fs.costing.maintenance_material_cost, pyo.ScalarVar)
    assert hasattr(m.fs.costing, "annual_labor_cost_eq")
    assert isinstance(m.fs.costing.annual_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "maintenance_labor_cost_eq")
    assert isinstance(m.fs.costing.maintenance_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "admin_and_support_labor_cost_eq")
    assert isinstance(m.fs.costing.admin_and_support_labor_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "property_taxes_and_insurance_cost_eq")
    assert isinstance(m.fs.costing.property_taxes_and_insurance_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "total_fixed_OM_cost_eq")
    assert isinstance(m.fs.costing.total_fixed_OM_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "maintenance_material_cost_eq")
    assert isinstance(m.fs.costing.maintenance_material_cost_eq, pyo.Constraint)

    assert hasattr(m.fs.costing, "variable_operating_costs")
    assert isinstance(m.fs.costing.variable_operating_costs, pyo.Var)
    assert hasattr(m.fs.costing, "other_variable_costs")
    assert isinstance(m.fs.costing.other_variable_costs, pyo.Var)
    assert hasattr(m.fs.costing, "total_variable_OM_cost")
    assert isinstance(m.fs.costing.total_variable_OM_cost, pyo.Var)
    assert hasattr(m.fs.costing, "variable_cost_eq")
    assert isinstance(m.fs.costing.variable_cost_eq, pyo.Constraint)
    assert hasattr(m.fs.costing, "total_variable_cost_eq")
    assert isinstance(m.fs.costing.total_variable_cost_eq, pyo.Constraint)

    assert hasattr(m.fs.costing, "waste_cost_OC")
    assert isinstance(m.fs.costing.waste_cost_OC, ScalarExpression)
    assert hasattr(m.fs.costing, "chemicals_cost_OC")
    assert isinstance(m.fs.costing.chemicals_cost_OC, ScalarExpression)
    assert hasattr(m.fs.costing, "chemicals_inventory_cost_OC")
    assert isinstance(m.fs.costing.chemicals_inventory_cost_OC, ScalarExpression)
    assert hasattr(m.fs.costing, "land_cost")
    assert isinstance(m.fs.costing.land_cost, ScalarExpression)
    assert hasattr(m.fs.costing, "transport_production_cost")
    assert isinstance(m.fs.costing.transport_production_cost, ScalarExpression)
    assert hasattr(m.fs.costing, "transport_feedstock_cost")
    assert isinstance(m.fs.costing.transport_feedstock_cost, ScalarExpression)
    assert hasattr(m.fs.costing, "transport_CO2_cost")
    assert isinstance(m.fs.costing.transport_CO2_cost, ScalarExpression)
    assert hasattr(m.fs.costing, "cost_of_production")
    assert isinstance(m.fs.costing.cost_of_production, ScalarExpression)
    assert hasattr(m.fs.costing, "cost_of_CO2_capture")
    assert isinstance(m.fs.costing.cost_of_CO2_capture, ScalarExpression)
    assert not hasattr(m.fs.costing, "cost_of_feedstock")
    assert hasattr(m.fs.costing, "total_TPC")
    assert isinstance(m.fs.costing.total_TPC, pyo.ScalarVar)


@pytest.mark.unit
def test_build_process_costs_allOM_nonearguments():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components

    # methods don't require net_power, will fail on next error
    with pytest.raises(TypeError, match="resources argument must be a dictionary"):
        m.fs.costing.build_process_costs()

    # checking that same error occurs whether net_power is passed or not
    delattr(m.fs, "costing")
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()
    with pytest.raises(TypeError, match="resources argument must be a dictionary"):
        m.fs.costing.build_process_costs(
            production_rate=m.fs.net_power[0],
        )

    delattr(m.fs, "costing")
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    resources = list()
    rates = list()
    with pytest.raises(TypeError, match="prices argument must be a dictionary"):
        m.fs.costing.build_process_costs(
            production_rate=m.fs.net_power[0],
            resources=dict(zip(resources, rates)),
            resource_prices="foo",
        )

    delattr(m.fs, "costing")
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_variable_OM=True,
    )

    prices = dict()
    # fuel being None should not raise an Exception
    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
    )


@pytest.mark.unit
def test_build_process_costs_inventory_with_tpc():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(
        expr=156000 * pyunits.USD_2018 * (30 / 120) ** (0.78)
    )
    m.fs.CO2_capture_rate = pyo.Var(initialize=1, units=pyunits.ton / pyunits.year)
    m.fs.transport_cost = pyo.Var(
        initialize=10e-6, units=pyunits.MUSD_2018 / pyunits.ton
    )  # $MM/ton

    m.fs.costing.build_process_costs(
        total_purchase_cost=100 * pyunits.MUSD_2018,
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
        waste=[
            "waste_sorbent",
        ],
        chemicals=[
            "sorbent",
        ],
        chemicals_inventory=[
            "solvent",
        ],
        land_cost=m.fs.costing.land_cost,
        transport_per_unit_CO2_cost=m.fs.transport_cost,
        CO2_capture_rate=m.fs.CO2_capture_rate,
    )

    assert hasattr(m.fs.costing, "chemicals_inventory_cost_OC")
    assert isinstance(m.fs.costing.chemicals_inventory_cost_OC, ScalarExpression)
    assert hasattr(m.fs.costing, "total_TPC")
    assert isinstance(m.fs.costing.total_TPC, pyo.ScalarVar)


@pytest.mark.unit
def test_build_process_costs_landcost_nounitsdefined():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(expr=156000 * (30 / 120) ** (0.78))

    with pytest.raises(
        UnitsError, match=re.escape("Expression land_cost has no units defined.")
    ):
        m.fs.costing.build_process_costs(
            feedstock_rate=1 * pyunits.kg / pyunits.s,
            production_rate=m.fs.net_power[0],
            CO2_capture_rate=1 * pyunits.ton / pyunits.year,
            resources=dict(zip(resources, rates)),
            resource_prices=prices,
            fuel=[
                "natural_gas",
            ],
            waste=[
                "waste_sorbent",
            ],
            chemicals=[
                "sorbent",
            ],
            chemicals_inventory=[
                "solvent",
            ],
            land_cost=m.fs.costing.land_cost,
            transport_per_unit_feedstock_cost=10e-6 * pyunits.MUSD_2018 / pyunits.kg,
            transport_per_unit_production_cost=10e-6 * pyunits.MUSD_2018 / pyunits.MWh,
            transport_per_unit_CO2_cost=10e-6 * pyunits.MUSD_2018 / pyunits.ton,
        )


@pytest.mark.unit
def test_build_process_costs_invalidunits_transportfeedstockcost():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(
        expr=156000 * pyunits.USD_2018 * (30 / 120) ** (0.78)
    )

    with pytest.raises(
        InconsistentUnitsError,
        match=re.escape(
            "Expression transport_feedstock_cost failed to build with error: "
            "Error in convert: units not compatible.: megaUSD_2018 not compatible "
            "with megaUSD_2018 / year. : feedstock_rate * "
            "transport_per_unit_feedstock_cost not compatible with "
            "transport_feedstock_cost."
        ),
    ):
        m.fs.costing.build_process_costs(
            feedstock_rate=1 * pyunits.kg,
            production_rate=m.fs.net_power[0],
            CO2_capture_rate=1 * pyunits.ton / pyunits.year,
            resources=dict(zip(resources, rates)),
            resource_prices=prices,
            fuel=[
                "natural_gas",
            ],
            waste=[
                "waste_sorbent",
            ],
            chemicals=[
                "sorbent",
            ],
            chemicals_inventory=[
                "solvent",
            ],
            land_cost=m.fs.costing.land_cost,
            transport_per_unit_feedstock_cost=10e-6 * pyunits.MUSD_2018 / pyunits.kg,
            transport_per_unit_production_cost=10e-6 * pyunits.MUSD_2018 / pyunits.MWh,
            transport_per_unit_CO2_cost=10e-6 * pyunits.MUSD_2018 / pyunits.ton,
        )


@pytest.mark.unit
def test_build_process_costs_invalidunits_transportproductioncost():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(
        expr=156000 * pyunits.USD_2018 * (30 / 120) ** (0.78)
    )

    with pytest.raises(
        InconsistentUnitsError,
        match=re.escape(
            "Expression transport_production_cost failed to build with error: "
            "Error in convert: units not compatible.: hour * megaUSD_2018 * "
            "megawatt / megawatt_hour not compatible with megaUSD_2018 / year. "
            ": production_rate * transport_per_unit_production_cost not "
            "compatible with transport_production_cost."
        ),
    ):
        m.fs.costing.build_process_costs(
            feedstock_rate=1 * pyunits.kg / pyunits.s,
            production_rate=m.fs.net_power[0] * pyunits.h,
            CO2_capture_rate=1 * pyunits.ton / pyunits.year,
            resources=dict(zip(resources, rates)),
            resource_prices=prices,
            fuel=[
                "natural_gas",
            ],
            waste=[
                "waste_sorbent",
            ],
            chemicals=[
                "sorbent",
            ],
            chemicals_inventory=[
                "solvent",
            ],
            land_cost=m.fs.costing.land_cost,
            transport_per_unit_feedstock_cost=10e-6 * pyunits.MUSD_2018 / pyunits.kg,
            transport_per_unit_production_cost=10e-6 * pyunits.MUSD_2018 / pyunits.MWh,
            transport_per_unit_CO2_cost=10e-6 * pyunits.MUSD_2018 / pyunits.ton,
        )


@pytest.mark.unit
def test_build_process_costs_invalidunits_transportCO2cost():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(
        expr=156000 * pyunits.USD_2018 * (30 / 120) ** (0.78)
    )

    with pytest.raises(
        InconsistentUnitsError,
        match=re.escape(
            "Expression transport_CO2_cost failed to build with error: "
            "Error in convert: units not compatible.: megaUSD_2018 not compatible "
            "with megaUSD_2018 / year. : CO2_capture_rate * "
            "transport_per_unit_CO2_cost not compatible with "
            "transport_CO2_cost."
        ),
    ):
        m.fs.costing.build_process_costs(
            feedstock_rate=1 * pyunits.kg / pyunits.s,
            production_rate=m.fs.net_power[0],
            CO2_capture_rate=1 * pyunits.ton,
            resources=dict(zip(resources, rates)),
            resource_prices=prices,
            fuel=[
                "natural_gas",
            ],
            waste=[
                "waste_sorbent",
            ],
            chemicals=[
                "sorbent",
            ],
            chemicals_inventory=[
                "solvent",
            ],
            land_cost=m.fs.costing.land_cost,
            transport_per_unit_feedstock_cost=10e-6 * pyunits.MUSD_2018 / pyunits.kg,
            transport_per_unit_production_cost=10e-6 * pyunits.MUSD_2018 / pyunits.MWh,
            transport_per_unit_CO2_cost=10e-6 * pyunits.MUSD_2018 / pyunits.ton,
        )


@pytest.mark.unit
def test_build_process_costs_transportcost_norates():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # check that the model solved properly and has 0 degrees of freedom
    assert degrees_of_freedom(m) == 0

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.costing.sorbent = pyo.Var(
        m.fs.time, initialize=1.0, units=pyunits.ft**3 / pyunits.d
    )  # ft**3/day (EPAT: 6971.75)

    resources = ["natural_gas", "solvent", "waste_sorbent", "sorbent"]
    rates = [
        m.fs.NG_rate,
        m.fs.solvent_rate,
        m.fs.costing.sorbent,
        m.fs.costing.sorbent,
    ]
    prices = {
        "solvent": 500 * pyunits.USD_2018 / pyunits.ton,
        "sorbent": 4 * pyunits.USD_2018 / pyunits.ft**3,
        "waste_sorbent": 0.86 * pyunits.USD_2018 / pyunits.ft**3,
    }

    m.fs.costing.land_cost = pyo.Expression(
        expr=156000 * pyunits.USD_2018 * (30 / 120) ** (0.78)
    )

    m.fs.costing.build_process_costs(
        feedstock_rate=None,
        production_rate=None,
        CO2_capture_rate=None,
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
        waste=[
            "waste_sorbent",
        ],
        chemicals=[
            "sorbent",
        ],
        chemicals_inventory=[
            "solvent",
        ],
        land_cost=m.fs.costing.land_cost,
        transport_per_unit_feedstock_cost=10e-6 * pyunits.MUSD_2018 / pyunits.kg,
        transport_per_unit_production_cost=10e-6 * pyunits.MUSD_2018 / pyunits.MWh,
        transport_per_unit_CO2_cost=10e-6 * pyunits.MUSD_2018 / pyunits.ton,
    )

    assert not hasattr(m.fs.costing, "cost_of_feedstock")
    assert not hasattr(m.fs.costing, "cost_of_production")
    assert not hasattr(m.fs.costing, "cost_of_CO2_capture")


@pytest.mark.component
def test_power_plant_costing():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    ###########################################################################
    #  Create costing constraints                                             #
    ###########################################################################

    # subcritical PC
    coal_accounts = ["1.1", "1.2", "1.3"]
    m.fs.subcritical_PC = UnitModelBlock()
    m.fs.subcritical_PC.coal_feed_rate = pyo.Var(
        initialize=7613.37, units=pyunits.ton / pyunits.day
    )
    m.fs.subcritical_PC.coal_feed_rate.fix()
    m.fs.subcritical_PC.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": coal_accounts,
            "scaled_param": m.fs.subcritical_PC.coal_feed_rate,
            "tech": 1,
            "ccs": "A",
        },
    )

    # two-stage, slurry-feed IGCC
    feedwater_accounts = ["3.1", "3.3", "3.5"]
    m.fs.IGCC_1 = UnitModelBlock()
    m.fs.IGCC_1.feedwater_flow_rate = pyo.Var(
        initialize=1576062.15, units=pyunits.lb / pyunits.hr
    )
    m.fs.IGCC_1.feedwater_flow_rate.fix()
    m.fs.IGCC_1.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": feedwater_accounts,
            "scaled_param": m.fs.IGCC_1.feedwater_flow_rate,
            "tech": 3,
            "ccs": "A",
        },
    )

    # single-stage, slurry-feed, IGCC
    syngas_accounts = ["6.1", "6.2", "6.3"]
    m.fs.IGCC_2 = UnitModelBlock()
    m.fs.IGCC_2.syngas_flow_rate = pyo.Var(
        initialize=182335.921, units=pyunits.lb / pyunits.hr
    )
    m.fs.IGCC_2.syngas_flow_rate.fix()
    m.fs.IGCC_2.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": syngas_accounts,
            "scaled_param": m.fs.IGCC_2.syngas_flow_rate,
            "tech": 4,
            "ccs": "A",
        },
    )

    # single-stage, dry-feed, IGCC
    HRSG_accounts = ["7.1", "7.2"]
    m.fs.IGCC_3 = UnitModelBlock()
    m.fs.IGCC_3.HRSG_duty = pyo.Var(initialize=1777.86, units=pyunits.MBtu / pyunits.hr)
    m.fs.IGCC_3.HRSG_duty.fix()
    m.fs.IGCC_3.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": HRSG_accounts,
            "scaled_param": m.fs.IGCC_3.HRSG_duty,
            "tech": 5,
            "ccs": "A",
        },
    )

    # NGCC
    steam_turbine_accounts = ["8.1", "8.2", "8.5"]
    m.fs.NGCC = UnitModelBlock()
    m.fs.NGCC.turbine_power = pyo.Var(initialize=212500, units=pyunits.kW)
    m.fs.NGCC.turbine_power.fix()
    m.fs.NGCC.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": steam_turbine_accounts,
            "scaled_param": m.fs.NGCC.turbine_power,
            "tech": 6,
            "ccs": "A",
        },
    )

    # AUSC PC
    AUSC_accounts = ["4.9", "8.4"]
    m.fs.AUSC = UnitModelBlock()
    m.fs.AUSC.feedwater_flow = pyo.Var(
        initialize=3298815.58, units=pyunits.lb / pyunits.hr
    )
    m.fs.AUSC.feedwater_flow.fix()
    m.fs.AUSC.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": AUSC_accounts,
            "scaled_param": m.fs.AUSC.feedwater_flow,
            "tech": 7,
            "ccs": "B",
        },
    )

    # custom carbon capture
    CCS_accounts = ["5.1.a.epri"]
    m.fs.CCS = UnitModelBlock()
    m.fs.CCS.CO2_flow = pyo.Var(initialize=493587.88, units=pyunits.lb / pyunits.hr)
    m.fs.CCS.CO2_flow.fix()
    m.fs.CCS.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_equipment_costing,
        costing_method_arguments={
            "cost_accounts": CCS_accounts,
            "scaled_param": m.fs.CCS.CO2_flow,
            "tech": 6,
            "ccs": "B",
        },
    )

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    resources = ["natural_gas", "solvent"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    assert results.solver.termination_condition == pyo.TerminationCondition.optimal
    #  all numbers come from the NETL excel file
    # "201.001.001_BBR4 COE Spreadsheet_Rev0U_20190919_njk.xlsm"
    assert (
        pytest.approx(
            pyo.value(m.fs.subcritical_PC.costing.total_plant_cost["1.1"]), abs=1e-1
        )
        == 2379 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.subcritical_PC.costing.total_plant_cost["1.2"]), abs=1e-1
        )
        == 6588 / 1e3
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.subcritical_PC.costing.total_plant_cost["1.3"]), abs=1e-1
        )
        == 61409 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.IGCC_1.costing.total_plant_cost["3.1"]), abs=1e-1)
        == 10807 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.IGCC_1.costing.total_plant_cost["3.3"]), abs=1e-1)
        == 2564 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.IGCC_1.costing.total_plant_cost["3.5"]), abs=1e-1)
        == 923 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.IGCC_2.costing.total_plant_cost["6.1"]), abs=1e-1)
        == 110873 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.IGCC_2.costing.total_plant_cost["6.2"]), abs=1e-1)
        == 3207 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.IGCC_2.costing.total_plant_cost["6.3"]), abs=1e-1)
        == 3770 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.IGCC_3.costing.total_plant_cost["7.1"]), abs=1e-1)
        == 53530 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.IGCC_3.costing.total_plant_cost["7.2"]), abs=1e-1)
        == 19113 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.NGCC.costing.total_plant_cost["8.1"]), abs=1e-1)
        == 49468 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.NGCC.costing.total_plant_cost["8.2"]), abs=1e-1)
        == 565 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.NGCC.costing.total_plant_cost["8.5"]), abs=1e-1)
        == 4094 / 1e3
    )

    assert (
        pytest.approx(pyo.value(m.fs.AUSC.costing.bare_erected_cost["4.9"]), abs=1e-1)
        == 295509 / 1e3
    )
    assert (
        pytest.approx(pyo.value(m.fs.AUSC.costing.bare_erected_cost["8.4"]), abs=1e-1)
        == 57265 / 1e3
    )


@pytest.mark.component
def test_sCO2_costing():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        has_fixed_OM=True,
        has_variable_OM=True,
        CEPCI_year="2017",
    )

    # ######################################################
    # Primary Heater
    m.fs.boiler = UnitModelBlock()
    m.fs.boiler.heat_duty = pyo.Var(initialize=1461.5, units=pyunits.MW)
    m.fs.boiler.heat_duty.fix()
    m.fs.boiler.temp = pyo.Var(initialize=620, units=pyunits.C)  # C
    m.fs.boiler.temp.fix()
    m.fs.boiler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Coal-fired heater",
            "scaled_param": m.fs.boiler.heat_duty,
            "temp_C": m.fs.boiler.temp,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # CO2 Turbine
    m.fs.turbine = UnitModelBlock()
    m.fs.turbine.work_isentropic = pyo.Var(initialize=1006.2, units=pyunits.MW)
    m.fs.turbine.work_isentropic.fix()
    m.fs.turbine.temp = pyo.Var(initialize=620, units=pyunits.C)
    m.fs.turbine.temp.fix()
    m.fs.turbine.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Axial turbine",
            "scaled_param": m.fs.turbine.work_isentropic,
            "temp_C": m.fs.turbine.temp,
            "n_equip": 1,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # Generator
    m.fs.generator = UnitModelBlock()
    m.fs.generator.work_isentropic = pyo.Var(initialize=1006.2, units=pyunits.MW)
    m.fs.generator.work_isentropic.fix()
    m.fs.generator.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Generator",
            "scaled_param": m.fs.generator.work_isentropic,
            "n_equip": 1,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # High Temperature Recuperator
    m.fs.HTR = UnitModelBlock()
    m.fs.HTR.heat_duty = pyo.Var(initialize=1461e6, units=pyunits.W)
    m.fs.HTR.heat_duty.fix()
    m.fs.HTR.LMTD = pyo.Var(initialize=21.45, units=pyunits.C)
    m.fs.HTR.LMTD.fix()
    m.fs.HTR.temp = pyo.Var(initialize=453, units=pyunits.C)
    m.fs.HTR.temp.fix()

    m.fs.HTR.UA = pyo.Var(initialize=1e8, units=pyunits.W / pyunits.C)

    # gives units of W/C = W/K
    @m.fs.Constraint()
    def HTR_UA_rule(b):
        return b.HTR.UA * b.HTR.LMTD == b.HTR.heat_duty

    m.fs.HTR.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Recuperator",
            "scaled_param": m.fs.HTR.UA,
            "temp_C": m.fs.HTR.temp,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # Low Temperature Recuperator
    m.fs.LTR = UnitModelBlock()
    m.fs.LTR.heat_duty = pyo.Var(initialize=911.7e6, units=pyunits.W)
    m.fs.LTR.heat_duty.fix()
    m.fs.LTR.LMTD = pyo.Var(initialize=5.21, units=pyunits.C)
    m.fs.LTR.LMTD.fix()
    m.fs.LTR.temp = pyo.Var(initialize=216, units=pyunits.C)
    m.fs.LTR.temp.fix()
    m.fs.LTR.UA = pyo.Var(initialize=1e8, units=pyunits.W / pyunits.C)

    @m.fs.Constraint()
    def LTR_UA_rule(b):
        return b.LTR.UA * b.LTR.LMTD == b.LTR.heat_duty

    m.fs.LTR.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Recuperator",
            "scaled_param": m.fs.LTR.UA,
            "temp_C": m.fs.LTR.temp,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # CO2 Cooler, costed using the recouperator not dry cooler
    m.fs.co2_cooler = UnitModelBlock()
    m.fs.co2_cooler.heat_duty = pyo.Var(initialize=739.421217e6, units=pyunits.W)
    m.fs.co2_cooler.heat_duty.fix()
    m.fs.co2_cooler.temp = pyo.Var(initialize=81, units=pyunits.C)
    m.fs.co2_cooler.temp.fix()

    # Estimating LMTD
    # Cost from report: $27,780 thousand
    # Back-calculated UA: 41819213 W/K
    # Heat duty from report: 2523 MMBTu/hr --> 739421217 W
    # Estimated LMTD: 17.68 K
    m.fs.co2_cooler.LMTD = pyo.Var(initialize=5, units=pyunits.C)
    m.fs.co2_cooler.UA = pyo.Var(initialize=1e5, units=pyunits.W / pyunits.C)
    m.fs.co2_cooler.LMTD.fix(17.68 * pyunits.C)

    @m.fs.Constraint()
    def co2_cooler_UA_rule(b):
        return b.co2_cooler.UA * b.co2_cooler.LMTD == b.co2_cooler.heat_duty

    m.fs.co2_cooler.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Recuperator",
            "scaled_param": m.fs.co2_cooler.UA,
            "temp_C": m.fs.co2_cooler.temp,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # Main Compressor - 5.99 m^3/s in Baseline620
    m.fs.main_compressor = UnitModelBlock()
    m.fs.main_compressor.flow_vol = pyo.Var(
        initialize=5.99, units=pyunits.m**3 / pyunits.s
    )
    m.fs.main_compressor.flow_vol.fix()
    m.fs.main_compressor.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Barrel type compressor",
            "scaled_param": m.fs.main_compressor.flow_vol,
            "n_equip": 5.0,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # Main Compressor Motor
    m.fs.main_compressor_motor = UnitModelBlock()
    m.fs.main_compressor_motor.work_isentropic = pyo.Var(
        initialize=159.7, units=pyunits.MW
    )
    m.fs.main_compressor_motor.work_isentropic.fix()
    m.fs.main_compressor_motor.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Open drip-proof motor",
            "scaled_param": m.fs.main_compressor_motor.work_isentropic,
            "n_equip": 5.0,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # Recompressor - 6.89 m^3/s in Baseline620
    m.fs.bypass_compressor = UnitModelBlock()
    m.fs.bypass_compressor.flow_vol = pyo.Var(
        initialize=6.89, units=pyunits.m**3 / pyunits.s
    )
    m.fs.bypass_compressor.flow_vol.fix()
    m.fs.bypass_compressor.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Barrel type compressor",
            "scaled_param": m.fs.bypass_compressor.flow_vol,
            "n_equip": 4.0,
            "CEPCI_year": "2017",
        },
    )

    # ######################################################
    # Recompressor Motor
    m.fs.bypass_compressor_motor = UnitModelBlock()
    m.fs.bypass_compressor_motor.work_isentropic = pyo.Var(
        initialize=124.3, units=pyunits.MW
    )
    m.fs.bypass_compressor_motor.work_isentropic.fix()

    m.fs.bypass_compressor_motor.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Open drip-proof motor",
            "scaled_param": m.fs.bypass_compressor_motor.work_isentropic,
            "n_equip": 4.0,
            "CEPCI_year": "2017",
        },
    )

    # Fixed and Variable Costs:
    # build variable costs components
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    resources = ["natural_gas", "solvent"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    m.fs.costing.build_process_costs(
        production_rate=m.fs.net_power[0],
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
        fuel=[
            "natural_gas",
        ],
    )

    # add initialize
    PowerPlantCostingData.initialize(m.fs.costing)

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    # TODO many extreme Jacobians and a few parallel components
    # everything else is fine so skip for now since that's not the point of this test
    # dt.assert_no_numerical_warnings()

    assert results.solver.termination_condition == pyo.TerminationCondition.optimal

    assert (
        pytest.approx(pyo.value(m.fs.boiler.costing.equipment_cost), abs=1e-1)
        == 216.291
    )
    assert (
        pytest.approx(pyo.value(m.fs.turbine.costing.equipment_cost), abs=1e-1)
        == 13.180
    )
    assert (
        pytest.approx(pyo.value(m.fs.generator.costing.equipment_cost), abs=1e-1)
        == 4.758
    )
    assert pytest.approx(pyo.value(m.fs.HTR.costing.equipment_cost), abs=1e-1) == 40.156
    assert pytest.approx(pyo.value(m.fs.LTR.costing.equipment_cost), abs=1e-1) == 81.807
    assert (
        pytest.approx(pyo.value(m.fs.co2_cooler.costing.equipment_cost), abs=1e-1)
        == 27.784
    )
    assert (
        pytest.approx(pyo.value(m.fs.main_compressor.costing.equipment_cost), abs=1e-1)
        == 31.732
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.bypass_compressor.costing.equipment_cost), abs=1e-1
        )
        == 26.434
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.main_compressor_motor.costing.equipment_cost)
            + pyo.value(m.fs.bypass_compressor_motor.costing.equipment_cost),
            abs=1e-1,
        )
        == 29.133
    )
    assert (
        pytest.approx(
            pyo.value(m.fs.bypass_compressor.costing.equipment_cost), abs=1e-1
        )
        == 26.434
    )

    # test bound check utility
    PowerPlantCostingData.check_sCO2_costing_bounds(m.fs.costing)


@pytest.mark.component
def test_ASU_costing():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(
        tech=2,
        CEPCI_year="2017",
    )

    m.fs.ASU = UnitModelBlock()
    m.fs.ASU.O2_flow = pyo.Var(initialize=13078, units=pyunits.ton / pyunits.d)
    m.fs.ASU.O2_flow.fix()

    m.fs.ASU.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_ASU_cost,
        costing_method_arguments={
            "scaled_param": m.fs.ASU.O2_flow,
            "CEPCI_year": "2017",
        },
    )

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()

    assert results.solver.termination_condition == pyo.TerminationCondition.optimal

    assert pytest.approx(pyo.value(m.fs.ASU.costing.bare_erected_cost), abs=1) == 3.4725


@pytest.mark.component
def test_OM_costing():
    # Create a Concrete Model as the top level object
    m = pyo.ConcreteModel()

    # Add a flowsheet object to the model
    m.fs = FlowsheetBlock(dynamic=True, time_units=pyunits.s)
    m.fs.costing = PowerPlantCosting(
        tech=1,
        has_fixed_OM=True,
        has_variable_OM=True,
    )

    # set fixed cost parameters
    m.fs.costing.nameplate_capacity.set_value(650 * pyunits.MW)
    m.fs.costing.labor_rates["operator"].set_value(40 * pyunits.USD_2018 / pyunits.hr)
    m.fs.costing.labor_burden.set_value(30 * pyunits.percent)
    m.fs.costing.operators_per_shift["operator"].set_value(10)
    m.fs.costing.capacity_factor.set_value(0.85)

    # build variable costs
    m.fs.net_power = pyo.Var(m.fs.time, initialize=650, units=pyunits.MW)
    m.fs.net_power.fix()

    m.fs.NG_rate = pyo.Var(m.fs.time, initialize=1.2, units=pyunits.MBtu / pyunits.s)
    m.fs.NG_rate.fix()

    m.fs.solvent_rate = pyo.Var(
        m.fs.time, initialize=40, units=pyunits.ton / pyunits.day
    )
    m.fs.solvent_rate.fix()

    m.fs.electricity = pyo.Var(m.fs.time, initialize=1, units=pyunits.MW)
    m.fs.electricity.fix()

    resources = ["natural_gas", "solvent", "electricity"]
    rates = [m.fs.NG_rate, m.fs.solvent_rate, m.fs.electricity]
    prices = {"solvent": 500 * pyunits.USD_2018 / pyunits.ton}

    m.fs.costing.build_process_costs(
        total_purchase_cost=800 * pyunits.MUSD_2018,
        resources=dict(zip(resources, rates)),
        resource_prices=prices,
    )

    PowerPlantCostingData.initialize(m.fs.costing)

    assert hasattr(m.fs, "costing")
    assert hasattr(m.fs.costing, "total_fixed_OM_cost")
    assert hasattr(m.fs.costing, "total_variable_OM_cost")

    assert degrees_of_freedom(m) == 0

    # check diagnostics
    dt = DiagnosticsToolbox(m)
    dt.assert_no_structural_warnings()

    solver = get_solver()
    results = solver.solve(m, tee=True)
    pyo.assert_optimal_termination(results)
    dt.assert_no_numerical_warnings()
    m.fs.costing.report()

    assert results.solver.termination_condition == pyo.TerminationCondition.optimal

    assert pytest.approx(28.094, abs=0.1) == (
        pyo.value(m.fs.costing.total_fixed_OM_cost)
    )

    assert pytest.approx(182.98, abs=0.1) == (
        pyo.value(m.fs.costing.total_variable_OM_cost[0])
    )


@pytest.fixture
def unit_costs():
    m = pyo.ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.costing = PowerPlantCosting(tech=2)
    m.fs.generator = UnitModelBlock()
    m.fs.generator.power = pyo.Var(initialize=100, units=pyunits.MW)
    m.fs.generator.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_sCO2_unit_cost,
        costing_method_arguments={
            "equipment": "Generator",
            "scaled_param": m.fs.generator.power,
        },
    )
    m.fs.asu = UnitModelBlock()
    m.fs.asu.flow = pyo.Var(initialize=13078, units=pyunits.ton / pyunits.d)
    m.fs.asu.costing = UnitModelCostingBlock(
        flowsheet_costing_block=m.fs.costing,
        costing_method=PowerPlantCostingData.get_ASU_cost,
        costing_method_arguments={"scaled_param": m.fs.asu.flow},
    )
    return m


@pytest.mark.parametrize(
    "power, message",
    [
        (1, "below the lower bound"),
        (100, "within the bounds"),
        (1000, "above the upper bound"),
    ],
)
@pytest.mark.unit
def test_sco2_bounds(unit_costs, power, message, caplog):
    fs = unit_costs.fs
    fs.generator.costing.scaled_param.set_value(power)
    caplog.clear()
    fs.costing.check_sCO2_costing_bounds()
    output = caplog.text
    assert fs.generator.costing.name in output
    assert message in output
    assert caplog.records[-1].levelname == ("INFO" if power == 100 else "WARNING")
    assert fs.asu.costing.name not in output


@pytest.mark.unit
def test_unit_cost_initialization_and_scaling(unit_costs):
    fs = unit_costs.fs
    for block in (fs.generator.costing, fs.asu.costing):
        expected = pyo.value(
            pyunits.convert(block.ref_cost, to_units=pyunits.MUSD_2018)
        )
        for cost in (block.bare_erected_cost, block.total_plant_cost):
            assert 0 < cost.value < 1e4
            assert cost.value == pytest.approx(expected)
    generator = fs.generator.costing
    assert generator.equipment_cost.value == pytest.approx(
        generator.bare_erected_cost.value
    )
    for constraint in (generator.bare_erected_cost_eq, generator.total_plant_cost_eq):
        assert iscale.get_constraint_transform_applied_scaling_factor(constraint) == 1e3


@pytest.mark.parametrize("unit", ["generator", "asu"])
@pytest.mark.unit
def test_duplicate_costing(unit_costs, unit):
    block = getattr(unit_costs.fs, unit).costing
    with pytest.raises(AttributeError, match="already has a costing block"):
        block.config.costing_method(block, **block.config.costing_method_arguments)
    parent = block.parent_block()
    parent.other = pyo.Block()
    parent.other.config = block.config
    with pytest.raises(AttributeError, match="already has a costing block"):
        block.config.costing_method(
            parent.other, **block.config.costing_method_arguments
        )
