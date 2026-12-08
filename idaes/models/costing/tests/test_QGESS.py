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

__author__ = "Costing Team (B. Paul, L. Deng, A. Fritz, A. Ojo, A. Dasgupta, A. Noring, A. Deshpande, D. Caballero, and M. Zamarripa)"
__version__ = "1.0.0"

from pyomo.core.base.units_container import InconsistentUnitsError, UnitsError
import pyomo.environ as pyo
import pytest
from idaes.core import FlowsheetBlock
from idaes.core.base.costing_base import load_location_factors
from idaes.core.solvers import get_solver
from idaes.core.util.exceptions import ConfigurationError
from idaes.core.util.model_diagnostics import DiagnosticsToolbox
from idaes.models.costing.QGESS import QGESSCosting
from idaes.models_extra.power_generation.costing.power_plant_costing_dictionaries import (
    load_fixed_OM_data,
)
from pyomo.core.base.expression import ScalarExpression
from pyomo.environ import units as pyunits
import re


class TestQGESSConfigParameters(object):
    @pytest.mark.unit
    def test_no_config_set(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match=re.escape(
                "Must set a technology type. Valid options include: \n"
                "1. Supercritical Pulverized Coal, air-fired, with and without CO2 capture, Illinois No. 6 coal \n"
                "2. Subcritical Pulverized Coal, air-fired, with and without CO2 capture, Illinois No. 6 coal \n"
                "3. Two-stage, slurry-feed, oxygen-blown gasifier with and without CO2 capture, Illinois No. 6 coal \n"
                "4. Single-stage, slurry-feed, oxygen-blown gasifier with and without CO2 capture, Illinois No. 6 coal \n"
                "5. Single-stage, dry-feed, oxygen-blown, up-flow gasifier with and without CO2 capture, Illinois No. 6 coal \n"
                "6. Natural gas, air-fired, with and without CO2 capture \n"
                "7. Advanced Ultrasupercritical Pulverized Coal \n"
                "8. Polymer Layers accounts \n"
                "9. Sensors & Controls accounts \n"
                "10. University of Kentucky Fire Clay Seam (Hazard No. 4) Rejects \n"
            ),
        ):
            m.fs.costing = QGESSCosting()

    @pytest.mark.unit
    def test_use_defaults(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(tech=1)

        expected = {
            "Value": {
                "base_currency": 1,
                "CEPCI_units": 1,
                "base_period": 1,
                "fs.costing.location_factor": 1,
                "fs.costing.capacity_factor": 0.85,
                "fs.costing.Lang_factor": 1,
                "fs.costing.pct_TPC": 0.2020,
                "fs.costing.tasc_toc_factor": 1.093,
                "fs.costing.fixed_charge_factor": 0.0707,
            },
            "Units": {
                "base_currency": "USD_2018",
                "CEPCI_units": "MUSD_2018",
                "base_period": "a",
                "fs.costing.location_factor": "dimensionless",
                "fs.costing.capacity_factor": "dimensionless",
                "fs.costing.Lang_factor": "dimensionless",
                "fs.costing.pct_TPC": "dimensionless",
                "fs.costing.tasc_toc_factor": "dimensionless",
                "fs.costing.fixed_charge_factor": "dimensionless",
            },
        }

        assert m.fs.costing.param_dir["Value"].keys() == expected["Value"].keys()

        for k in m.fs.costing.param_dir["Value"]:
            assert m.fs.costing.param_dir["Value"][k] == pytest.approx(
                expected["Value"][k], rel=1e-4
            ), f"Value mismatch for key {k}"

        for k in m.fs.costing.param_dir["Units"]:
            assert (
                str(m.fs.costing.param_dir["Units"][k]) == expected["Units"][k]
            ), f"Units mismatch for key {k}"

    @pytest.mark.unit
    def test_invalid_CEPCI_year(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            AttributeError,
            match="CEPCI_year notayear is not a valid currency base option. "
            "Valid CEPCI options include CE500, CE394, years from 1990 to 2023, or user-defined "
            "units such as 2019_Sep and UKy_2019.",
        ):
            m.fs.costing = QGESSCosting(tech=1, CEPCI_year="notayear")

    @pytest.mark.unit
    def test_invalid_year_for_phaseout(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match=re.escape(
                "CEPCI_year must contain a valid 4‑digit year at the start or end "
                "(e.g. 2019, 2019_Sep, UKy_2019)"
            ),
        ):
            m.fs.costing = QGESSCosting(
                tech=1, CEPCI_year="CE500", has_production_credit_phaseout=True
            )

    @pytest.mark.parametrize(
        "CEPCI_year",
        [
            "2021",
            "2023",
            "2019_Sep",
            "UKy_2019",
            "2008_Nov",
            "2018_Dec",
        ],
    )
    @pytest.mark.unit
    def test_valid_years_for_phaseout(self, CEPCI_year):

        # mock UKy_2019 for the purpose of this test
        pyunits.load_definitions_from_strings(
            [
                "USD_UKy_2019 = 500/609.495 * USD_CE500",
            ]
        )

        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1, CEPCI_year=CEPCI_year, has_production_credit_phaseout=True
        )

        if CEPCI_year == "UKy_2019":
            assert m.fs.costing.current_year.value == int(CEPCI_year[-4:])
        else:
            assert m.fs.costing.current_year.value == int(CEPCI_year[:4])

    @pytest.mark.unit
    def test_location_default(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.costing = QGESSCosting(tech=1)

        assert isinstance(m.fs.costing.location_factor, pyo.Param)
        assert pyo.value(m.fs.costing.location_factor) == 1
        assert (
            m.fs.costing.location_factor.doc
            == "Location factor for United States, Washington DC / Northeast, average"
        )

    @pytest.mark.unit
    def test_location_defaultval(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.costing = QGESSCosting(tech=1, location=["United States", "West Coast"])

        assert isinstance(m.fs.costing.location_factor, pyo.Param)
        assert pyo.value(m.fs.costing.location_factor) == 1.1363
        assert (
            m.fs.costing.location_factor.doc
            == "Location factor for United States, West Coast, average"
        )

    @pytest.mark.unit
    def test_location_config(self):
        location_factor_dictionary = load_location_factors()
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.costing = QGESSCosting(
            tech=1, location=["United States", "West Coast", "min"]
        )

        assert isinstance(m.fs.costing.location_factor, pyo.Param)
        assert pyo.value(m.fs.costing.location_factor) == pytest.approx(
            1.1363, rel=1e-4
        )
        assert (
            m.fs.costing.location_factor.doc
            == "Location factor for United States, West Coast, min"
        )
        assert m.fs.costing.location_factor_dictionary == location_factor_dictionary

    @pytest.mark.unit
    def test_location_invalidNone(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            TypeError,
            match="object of type 'NoneType' has no len()",
        ):
            m.fs.costing = QGESSCosting(tech=1, location=None)

    @pytest.mark.unit
    def test_location_invalidnotalist1(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match=re.escape(
                "Argument 'location' must be a list of strings in form ['country', 'city/region', 'val'] "
                "where 'val' can be 'min', 'max', or 'average'. Must define `country` and `city`. If `val` "
                "is not defined, the default value is `average`."
            ),
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                location={
                    "country": "United States",
                    "city": "West Coast",
                    "val": "min",
                },
            )

    @pytest.mark.unit
    def test_location_invalidnotalist2(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match=re.escape(
                "Argument 'location' must be a list of strings in form ['country', 'city/region', 'val'] "
                "where 'val' can be 'min', 'max', or 'average'. Must define `country` and `city`. If `val` "
                "is not defined, the default value is `average`."
            ),
        ):
            m.fs.costing = QGESSCosting(tech=1, location="United States")

    @pytest.mark.unit
    def test_location_invalidlistbutnotstrings(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match=re.escape(
                "Argument 'location' must be a list of strings in form ['country', 'city/region', 'val'] "
                "where 'val' can be 'min', 'max', or 'average'. Must define `country` and `city`. If `val` "
                "is not defined, the default value is `average`."
            ),
        ):
            m.fs.costing = QGESSCosting(tech=1, location=["United States", 0])

    @pytest.mark.unit
    def test_location_invalidlisttooshort(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            TypeError,
            match="Argument 'location' must contain either 2 or 3 items.",
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                location=[
                    "United States",
                ],
            )

    @pytest.mark.unit
    def test_location_invalidlistnocomma(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            TypeError,
            match="Argument 'location' must contain either 2 or 3 items.",
        ):
            m.fs.costing = QGESSCosting(tech=1, location=["United States"])

    @pytest.mark.unit
    def test_location_invalidlisttoolong(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            TypeError,
            match="Argument 'location' must contain either 2 or 3 items.",
        ):
            m.fs.costing = QGESSCosting(
                tech=1, location=["United States", "West Coast", "min", "extra string"]
            )

    @pytest.mark.unit
    def test_location_invalidcountry(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            KeyError,
            match=re.escape(
                "Country notacountry not supported; please check the data file at "
                "IDAES.idaes-pse.idaes.core.base.location_factors.json for spelling and supported countries."
            ),
        ):
            m.fs.costing = QGESSCosting(
                tech=1, location=["notacountry", "notacity", "notaval"]
            )

    @pytest.mark.unit
    def test_location_invalidcity(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            KeyError,
            match=re.escape(
                "City notacity not supported for country United States; valid cities include "
                "['Washington DC / Northeast', 'Gulf Coast', 'Southwest', 'Midwest', 'West Coast']"
            ),
        ):
            m.fs.costing = QGESSCosting(
                tech=1, location=["United States", "notacity", "notaval"]
            )

    @pytest.mark.unit
    def test_location_invalidval(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            KeyError,
            match=re.escape(
                "Must specify 'min', 'max', or 'average' for location factor value; only "
                "passing [country, city] with no third entry will default to 'average'."
            ),
        ):
            m.fs.costing = QGESSCosting(
                tech=1, location=["United States", "West Coast", "notaval"]
            )

    @pytest.mark.unit
    def test_taxes_no_fixed_OM(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ConfigurationError,
            match="Cannot set has_taxes_and_credits to True if has_fixed_OM is False. Calculations of income tax, royalties, "
            "and mineral depletion require sales revenue, and production incentive is only applicable to plants "
            "producing saleable product streams. Sale revenue and associated administrative costs are included in "
            "the fixed O&M calculations.",
        ):
            m.fs.costing = QGESSCosting(
                tech=1, CEPCI_year="CE500", has_taxes_and_credits=True
            )

    @pytest.mark.unit
    def test_no_phaseout_years_set(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match="Must set phaseout_fractions as dict of fractions indexed by integer years.",
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                has_production_credit_phaseout=True,
                has_taxes_and_credits=True,
                has_fixed_OM=True,
            )

    @pytest.mark.unit
    def test_phaseout_years_not_ascending(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError, match="Years for phaseout_fractions must be in ascending order."
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                has_fixed_OM=True,
                has_taxes_and_credits=True,
                has_production_credit_phaseout=True,
                phaseout_fractions=dict(
                    zip(
                        ["2049", "2029", "2030", "2031", "2032", "2033"],
                        [90, 75, 60, 45, 30, 15],
                    )
                ),
            )

    @pytest.mark.unit
    def test_phaseout_fractions_not_descending(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match="Fractions for phaseout_fractions must be in descending order.",
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                has_fixed_OM=True,
                has_taxes_and_credits=True,
                has_production_credit_phaseout=True,
                phaseout_fractions=dict(
                    zip(
                        ["2028", "2029", "2030", "2031", "2032", "2033"],
                        [70, 75, 60, 45, 30, 15],
                    )
                ),
            )

    @pytest.mark.parametrize(
        "CEPCI_year",
        [
            "2021",
            "2023",
            "2027",
            "2028",
            "2029",
            "2030",
            "2031",
            "2032",
            "2033",
            "2034",
            "2035",
        ],
    )
    @pytest.mark.unit
    def test_phaseout_factors(self, CEPCI_year):

        # mock future years for the purpose of this test
        for year in range(27, 36):
            pyunits.load_definitions_from_strings(
                [
                    "USD_20" + str(year) + " = 500/500 * USD_CE500",
                ]
            )

        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
            CEPCI_year=CEPCI_year,
            has_fixed_OM=True,
            has_taxes_and_credits=True,
            has_production_credit_phaseout=True,
            phaseout_fractions=dict(
                zip(
                    ["2028", "2029", "2030", "2031", "2032", "2033"],
                    [90, 75, 60, 45, 30, 15],
                )
            ),
        )

        expected = dict(
            zip(
                [
                    "2021",
                    "2023",
                    "2027",
                    "2028",
                    "2029",
                    "2030",
                    "2031",
                    "2032",
                    "2033",
                    "2034",
                    "2035",
                ],
                [
                    1.00,
                    1.00,
                    1.00,
                    0.90,
                    0.75,
                    0.60,
                    0.45,
                    0.30,
                    0.15,
                    0.00,
                    0.00,
                ],
            )
        )

        assert (
            pyo.value(m.fs.costing.phaseout_factor) == expected[CEPCI_year]
        ), f"Expected {expected[CEPCI_year]}, got {pyo.value(m.fs.costing.phaseout_factor)}"

    @pytest.mark.unit
    def test_capital_expenditure_percentages_not_set(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match=re.escape(
                "Must set capital_expenditure_percentages as list of integer values on [0, 100]."
            ),
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                has_net_present_value=True,
                has_capital_expenditure_period=True,
            )

    @pytest.mark.unit
    def test_capital_expenditure_percentages_not_sum_to_100(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        with pytest.raises(
            ValueError,
            match="Argument capital_expenditure_percentages has a sum of 105.0. List must sum to 100 percent.",
        ):
            m.fs.costing = QGESSCosting(
                tech=1,
                has_net_present_value=True,
                has_capital_expenditure_period=True,
                capital_expenditure_percentages=[10, 60, 35],
            )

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
            10,
        ],
    )
    @pytest.mark.unit
    def test_all_config_set(self, tech):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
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
            CEPCI_year="2023",
            location=["United States", "Washington DC / Northeast", "average"],
            tech=tech,
        )

        # tech-dependent expected values to check against
        _, _, maintenance_percentages = load_fixed_OM_data()

        if tech == 10:
            operators_per_shift = [2, 5, 2, 3, 1, 2, 0]
            labor_burden = 25
            capacity_factor = 0.92
        else:
            operators_per_shift = [0, 0, 0, 0, 0, 0, 6]
            labor_burden = 30
            capacity_factor = 0.85

        if tech == 10:
            tasc_toc_factor = 1.144
            fixed_charge_factor = 0.1002
        elif tech == 9:
            pct_TPC = (15 + 2.7 + 0.5 + 2) / 100
            tasc_toc_factor = 1.070
            fixed_charge_factor = 0.0690
        elif tech == 8:
            pct_TPC = (15 + 2.7 + 0.5 + 2) / 100
            tasc_toc_factor = 1.047
            fixed_charge_factor = 0.0664
        else:
            pct_TPC = 20.2 / 100
            tasc_toc_factor = 1.093
            fixed_charge_factor = 0.0707

        if tech == 10:
            expected = {
                "Value": {
                    "base_currency": 1,
                    "CEPCI_units": 1,
                    "base_period": 1,
                    "fs.costing.location_factor": 1,
                    "fs.costing.current_year": 2023,
                    "fs.costing.capacity_factor": capacity_factor,
                    "fs.costing.Lang_factor": 2,
                    "fs.costing.labor_rates[skilled]": 27.9,
                    "fs.costing.labor_rates[unskilled]": 23.26,
                    "fs.costing.labor_rates[supervisor]": 30.290,
                    "fs.costing.labor_rates[maintenance]": 24.06,
                    "fs.costing.labor_rates[technician]": 23.43,
                    "fs.costing.labor_rates[engineer]": 46.82,
                    "fs.costing.labor_rates[operator]": 38.5,
                    "fs.costing.labor_burden": labor_burden,
                    "fs.costing.operators_per_shift[skilled]": operators_per_shift[0],
                    "fs.costing.operators_per_shift[unskilled]": operators_per_shift[1],
                    "fs.costing.operators_per_shift[supervisor]": operators_per_shift[
                        2
                    ],
                    "fs.costing.operators_per_shift[maintenance]": operators_per_shift[
                        3
                    ],
                    "fs.costing.operators_per_shift[technician]": operators_per_shift[
                        4
                    ],
                    "fs.costing.operators_per_shift[engineer]": operators_per_shift[5],
                    "fs.costing.operators_per_shift[operator]": operators_per_shift[6],
                    "fs.costing.mixed_product_sale_price_realization_factor": 0.65,
                    "fs.costing.income_tax_percentage": 26,
                    "fs.costing.mineral_depletion_percentage": 14,
                    "fs.costing.production_incentive_percentage": 10,
                    "fs.costing.royalty_charge_percentage_of_revenue": 6.5,
                    "fs.costing.phaseout_fractions[2031]": 75,
                    "fs.costing.phaseout_fractions[2032]": 50,
                    "fs.costing.phaseout_fractions[2033]": 25,
                    "fs.costing.phaseout_factor": 1,
                    "fs.costing.discount_percentage": 10,
                    "fs.costing.plant_lifetime": 20,
                    "fs.costing.capital_expenditure_percentages[0]": 10,
                    "fs.costing.capital_expenditure_percentages[1]": 60,
                    "fs.costing.capital_expenditure_percentages[2]": 30,
                    "fs.costing.capital_escalation_percentage": 3.6,
                    "fs.costing.capital_loan_interest_percentage": 6,
                    "fs.costing.capital_loan_repayment_period": 10,
                    "fs.costing.debt_percentage_of_capex": 50,
                    "fs.costing.operating_inflation_percentage": 3,
                    "fs.costing.revenue_inflation_percentage": 3,
                    "fs.costing.cum_num_units": 5,
                    "fs.costing.learning_rate": 0.04,
                    "fs.costing.tasc_toc_factor": tasc_toc_factor,
                    "fs.costing.fixed_charge_factor": fixed_charge_factor,
                },
                "Units": {
                    "base_currency": "USD_2023",
                    "CEPCI_units": "MUSD_2023",
                    "base_period": "a",
                    "fs.costing.location_factor": "dimensionless",
                    "fs.costing.current_year": "dimensionless",
                    "fs.costing.capacity_factor": "dimensionless",
                    "fs.costing.Lang_factor": "dimensionless",
                    "fs.costing.labor_rates[skilled]": "USD_2023/h",
                    "fs.costing.labor_rates[unskilled]": "USD_2023/h",
                    "fs.costing.labor_rates[supervisor]": "USD_2023/h",
                    "fs.costing.labor_rates[maintenance]": "USD_2023/h",
                    "fs.costing.labor_rates[technician]": "USD_2023/h",
                    "fs.costing.labor_rates[engineer]": "USD_2023/h",
                    "fs.costing.labor_rates[operator]": "USD_2023/h",
                    "fs.costing.labor_burden": "%",
                    "fs.costing.operators_per_shift[skilled]": "dimensionless",
                    "fs.costing.operators_per_shift[unskilled]": "dimensionless",
                    "fs.costing.operators_per_shift[supervisor]": "dimensionless",
                    "fs.costing.operators_per_shift[maintenance]": "dimensionless",
                    "fs.costing.operators_per_shift[technician]": "dimensionless",
                    "fs.costing.operators_per_shift[engineer]": "dimensionless",
                    "fs.costing.operators_per_shift[operator]": "dimensionless",
                    "fs.costing.mixed_product_sale_price_realization_factor": "dimensionless",
                    "fs.costing.income_tax_percentage": "%",
                    "fs.costing.mineral_depletion_percentage": "%",
                    "fs.costing.production_incentive_percentage": "%",
                    "fs.costing.royalty_charge_percentage_of_revenue": "%",
                    "fs.costing.phaseout_fractions[2031]": "dimensionless",
                    "fs.costing.phaseout_fractions[2032]": "dimensionless",
                    "fs.costing.phaseout_fractions[2033]": "dimensionless",
                    "fs.costing.phaseout_factor": "dimensionless",
                    "fs.costing.discount_percentage": "%",
                    "fs.costing.plant_lifetime": "a",
                    "fs.costing.capital_expenditure_percentages[0]": "dimensionless",
                    "fs.costing.capital_expenditure_percentages[1]": "dimensionless",
                    "fs.costing.capital_expenditure_percentages[2]": "dimensionless",
                    "fs.costing.capital_escalation_percentage": "%",
                    "fs.costing.capital_loan_interest_percentage": "%",
                    "fs.costing.capital_loan_repayment_period": "a",
                    "fs.costing.debt_percentage_of_capex": "%",
                    "fs.costing.operating_inflation_percentage": "%",
                    "fs.costing.revenue_inflation_percentage": "%",
                    "fs.costing.cum_num_units": "dimensionless",
                    "fs.costing.learning_rate": "dimensionless",
                    "fs.costing.tasc_toc_factor": "dimensionless",
                    "fs.costing.fixed_charge_factor": "dimensionless",
                },
            }
        else:
            expected = {
                "Value": {
                    "base_currency": 1,
                    "CEPCI_units": 1,
                    "base_period": 1,
                    "fs.costing.location_factor": 1,
                    "fs.costing.current_year": 2023,
                    "fs.costing.capacity_factor": capacity_factor,
                    "fs.costing.Lang_factor": 2,
                    "fs.costing.nameplate_capacity": 650,
                    "fs.costing.maintenance_labor_TPC_split": maintenance_percentages[
                        tech
                    ][0],
                    "fs.costing.maintenance_labor_percent": maintenance_percentages[
                        tech
                    ][1],
                    "fs.costing.maintenance_material_TPC_split": 1
                    - maintenance_percentages[tech][0],
                    "fs.costing.maintenance_material_percent": maintenance_percentages[
                        tech
                    ][2],
                    "fs.costing.labor_rates[skilled]": 27.9,
                    "fs.costing.labor_rates[unskilled]": 23.26,
                    "fs.costing.labor_rates[supervisor]": 30.290,
                    "fs.costing.labor_rates[maintenance]": 24.06,
                    "fs.costing.labor_rates[technician]": 23.43,
                    "fs.costing.labor_rates[engineer]": 46.82,
                    "fs.costing.labor_rates[operator]": 38.5,
                    "fs.costing.labor_burden": labor_burden,
                    "fs.costing.operators_per_shift[skilled]": operators_per_shift[0],
                    "fs.costing.operators_per_shift[unskilled]": operators_per_shift[1],
                    "fs.costing.operators_per_shift[supervisor]": operators_per_shift[
                        2
                    ],
                    "fs.costing.operators_per_shift[maintenance]": operators_per_shift[
                        3
                    ],
                    "fs.costing.operators_per_shift[technician]": operators_per_shift[
                        4
                    ],
                    "fs.costing.operators_per_shift[engineer]": operators_per_shift[5],
                    "fs.costing.operators_per_shift[operator]": operators_per_shift[6],
                    "fs.costing.mixed_product_sale_price_realization_factor": 0.65,
                    "fs.costing.income_tax_percentage": 26,
                    "fs.costing.mineral_depletion_percentage": 14,
                    "fs.costing.production_incentive_percentage": 10,
                    "fs.costing.royalty_charge_percentage_of_revenue": 6.5,
                    "fs.costing.phaseout_fractions[2031]": 75,
                    "fs.costing.phaseout_fractions[2032]": 50,
                    "fs.costing.phaseout_fractions[2033]": 25,
                    "fs.costing.phaseout_factor": 1,
                    "fs.costing.discount_percentage": 10,
                    "fs.costing.plant_lifetime": 20,
                    "fs.costing.capital_expenditure_percentages[0]": 10,
                    "fs.costing.capital_expenditure_percentages[1]": 60,
                    "fs.costing.capital_expenditure_percentages[2]": 30,
                    "fs.costing.capital_escalation_percentage": 3.6,
                    "fs.costing.capital_loan_interest_percentage": 6,
                    "fs.costing.capital_loan_repayment_period": 10,
                    "fs.costing.debt_percentage_of_capex": 50,
                    "fs.costing.operating_inflation_percentage": 3,
                    "fs.costing.revenue_inflation_percentage": 3,
                    "fs.costing.cum_num_units": 5,
                    "fs.costing.learning_rate": 0.04,
                    "fs.costing.pct_TPC": pct_TPC,
                    "fs.costing.tasc_toc_factor": tasc_toc_factor,
                    "fs.costing.fixed_charge_factor": fixed_charge_factor,
                },
                "Units": {
                    "base_currency": "USD_2023",
                    "CEPCI_units": "MUSD_2023",
                    "base_period": "a",
                    "fs.costing.location_factor": "dimensionless",
                    "fs.costing.current_year": "dimensionless",
                    "fs.costing.capacity_factor": "dimensionless",
                    "fs.costing.Lang_factor": "dimensionless",
                    "fs.costing.nameplate_capacity": "MW",
                    "fs.costing.maintenance_labor_TPC_split": "dimensionless",
                    "fs.costing.maintenance_labor_percent": "dimensionless",
                    "fs.costing.maintenance_material_TPC_split": "dimensionless",
                    "fs.costing.maintenance_material_percent": "dimensionless",
                    "fs.costing.labor_rates[skilled]": "USD_2023/h",
                    "fs.costing.labor_rates[unskilled]": "USD_2023/h",
                    "fs.costing.labor_rates[supervisor]": "USD_2023/h",
                    "fs.costing.labor_rates[maintenance]": "USD_2023/h",
                    "fs.costing.labor_rates[technician]": "USD_2023/h",
                    "fs.costing.labor_rates[engineer]": "USD_2023/h",
                    "fs.costing.labor_rates[operator]": "USD_2023/h",
                    "fs.costing.labor_burden": "%",
                    "fs.costing.operators_per_shift[skilled]": "dimensionless",
                    "fs.costing.operators_per_shift[unskilled]": "dimensionless",
                    "fs.costing.operators_per_shift[supervisor]": "dimensionless",
                    "fs.costing.operators_per_shift[maintenance]": "dimensionless",
                    "fs.costing.operators_per_shift[technician]": "dimensionless",
                    "fs.costing.operators_per_shift[engineer]": "dimensionless",
                    "fs.costing.operators_per_shift[operator]": "dimensionless",
                    "fs.costing.mixed_product_sale_price_realization_factor": "dimensionless",
                    "fs.costing.income_tax_percentage": "%",
                    "fs.costing.mineral_depletion_percentage": "%",
                    "fs.costing.production_incentive_percentage": "%",
                    "fs.costing.royalty_charge_percentage_of_revenue": "%",
                    "fs.costing.phaseout_fractions[2031]": "dimensionless",
                    "fs.costing.phaseout_fractions[2032]": "dimensionless",
                    "fs.costing.phaseout_fractions[2033]": "dimensionless",
                    "fs.costing.phaseout_factor": "dimensionless",
                    "fs.costing.discount_percentage": "%",
                    "fs.costing.plant_lifetime": "a",
                    "fs.costing.capital_expenditure_percentages[0]": "dimensionless",
                    "fs.costing.capital_expenditure_percentages[1]": "dimensionless",
                    "fs.costing.capital_expenditure_percentages[2]": "dimensionless",
                    "fs.costing.capital_escalation_percentage": "%",
                    "fs.costing.capital_loan_interest_percentage": "%",
                    "fs.costing.capital_loan_repayment_period": "a",
                    "fs.costing.debt_percentage_of_capex": "%",
                    "fs.costing.operating_inflation_percentage": "%",
                    "fs.costing.revenue_inflation_percentage": "%",
                    "fs.costing.cum_num_units": "dimensionless",
                    "fs.costing.learning_rate": "dimensionless",
                    "fs.costing.pct_TPC": "dimensionless",
                    "fs.costing.tasc_toc_factor": "dimensionless",
                    "fs.costing.fixed_charge_factor": "dimensionless",
                },
            }

        assert set(m.fs.costing.param_dir["Value"].keys()) == set(
            expected["Value"].keys()
        ), f"Expected {expected['Value'].keys()}, got {m.fs.costing.param_dir['Value'].keys()}"

        for k in m.fs.costing.param_dir["Value"]:
            if expected["Value"][k] == 0:
                assert m.fs.costing.param_dir["Value"][k] == pytest.approx(
                    expected["Value"][k], abs=1e-4
                ), f"Value mismatch for key {k}"
            else:
                assert m.fs.costing.param_dir["Value"][k] == pytest.approx(
                    expected["Value"][k], rel=1e-4
                ), f"Value mismatch for key {k}"

        for k in m.fs.costing.param_dir["Units"]:
            assert (
                str(m.fs.costing.param_dir["Units"][k]) == expected["Units"][k]
            ), f"Units mismatch for key {k}"


class TestQGESSBuildProcessCosts(object):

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
            10,
        ],
    )
    @pytest.mark.component
    def test_default_arguments(self, tech):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=tech,
        )

        m.fs.costing.build_process_costs()

        for var in ["total_BEC", "total_TPC", "other_plant_costs"]:
            assert isinstance(getattr(m.fs.costing, var), pyo.Var)
        for con in ["total_BEC_eq", "total_TPC_eq"]:
            assert isinstance(getattr(m.fs.costing, con), pyo.Constraint)
        for expr in [
            "land_cost",
            "additional_chemicals_cost",
            "additional_waste_cost",
            "total_overnight_capital",
            "total_as_spent_cost",
            "annualized_cost",
            "transport_feedstock_cost",
            "transport_production_cost",
            "transport_CO2_cost",
        ]:
            assert isinstance(getattr(m.fs.costing, expr), ScalarExpression)

        if tech == 10:
            assert isinstance(m.fs.costing.Lang_factor, ScalarExpression)
        else:
            assert isinstance(m.fs.costing.Lang_factor, pyo.Param)

        # check diagnostics
        dt = DiagnosticsToolbox(m)
        dt.assert_no_structural_warnings()

        # try solving
        solver = get_solver()
        results = solver.solve(m, tee=True)
        pyo.assert_optimal_termination(results)
        dt.assert_no_numerical_warnings()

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
            10,
        ],
    )
    @pytest.mark.component
    def test_all_arguments(self, tech):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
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
            CEPCI_year="2023",
            location=["United States", "Washington DC / Northeast", "average"],
            tech=tech,
        )

        m.fs.coal = pyo.Var(m.fs.time, initialize=1, units=pyunits.tonne / pyunits.h)
        m.fs.coal.fix()

        m.fs.natural_gas = pyo.Var(
            m.fs.time, initialize=1, units=pyunits.MBtu / pyunits.s
        )
        m.fs.natural_gas.fix()

        m.fs.water = pyo.Var(m.fs.time, initialize=1, units=pyunits.gallon / pyunits.s)
        m.fs.water.fix()

        m.fs.chemicals = pyo.Var(m.fs.time, initialize=1, units=pyunits.kg / pyunits.s)
        m.fs.chemicals.fix()

        m.fs.nonhazardous_waste_disposal = pyo.Var(
            m.fs.time, initialize=1, units=pyunits.kg / pyunits.s
        )
        m.fs.nonhazardous_waste_disposal.fix()

        m.fs.pure_product = pyo.Var(
            m.fs.time, initialize=1, units=pyunits.kg / pyunits.s
        )
        m.fs.pure_product.fix()

        m.fs.mixed_product = pyo.Var(
            m.fs.time, initialize=0.1, units=pyunits.kg / pyunits.s
        )
        m.fs.mixed_product.fix()

        m.fs.costing.build_process_costs(
            # optional arguments that directly fix cost variables and bypass calculations
            total_purchase_cost=100 * pyunits.MUSD_2018,
            annual_fixed_operating_cost=10 * pyunits.MUSD_2018 / pyunits.year,
            annual_revenue=15 * pyunits.MUSD_2018 / pyunits.year,
            debt_expression=50 * pyunits.MUSD_2018,  # for NPV method
            # optional arguments for additional calculations and reporting
            feedstock_rate=m.fs.coal[0],
            production_rate=m.fs.pure_product[0]
            + m.fs.mixed_product[0],  # this could be power, total REE, water, CO2
            # required arguments for fixed_OM calculations
            pure_product_output_rates={"main_product": m.fs.pure_product[0]},
            mixed_product_output_rates={
                "main_product": 0.5 * m.fs.mixed_product[0],
                "byproduct": 0.5 * m.fs.mixed_product[0],
            },
            sale_prices={
                "main_product": 1 * pyunits.USD_2018 / pyunits.kg,
                "byproduct": 0.25 * pyunits.USD_2018 / pyunits.kg,
            },
            # required arguments for variable_OM calculations
            resources={
                "coal1": m.fs.coal,
                "coal2": m.fs.coal,
                "natural_gas1": m.fs.natural_gas,
                "natural_gas2": m.fs.natural_gas,
                "water": m.fs.water,
                "chemicals1": m.fs.chemicals,
                "chemicals2": m.fs.chemicals,
                "waste1": m.fs.nonhazardous_waste_disposal,
                "waste2": m.fs.nonhazardous_waste_disposal,
            },  # for annual OPEX costs
            resource_prices={
                "coal1": 1 * pyunits.USD_2018 / pyunits.tonne,
                "coal2": 1 * pyunits.USD_2018 / pyunits.tonne,
                "natural_gas1": 1 * pyunits.USD_2018 / pyunits.MBtu,
                "natural_gas2": 1 * pyunits.USD_2018 / pyunits.MBtu,
                "chemicals1": 1 * pyunits.USD_2018 / pyunits.kg,
                "chemicals2": 1 * pyunits.USD_2018 / pyunits.kg,
                "waste1": 1 * pyunits.USD_2018 / pyunits.kg,
                "waste2": 1 * pyunits.USD_2018 / pyunits.kg,
            },
            # optional arguments related to overnight costs
            land_cost=0.30
            * pyunits.USD_2018
            / pyunits.kg
            * 1
            * pyunits.kg
            / pyunits.s,  # for startup and/or annual leasing costs
            # test two fuels
            fuel=[
                "natural_gas1",
                "natural_gas2",
            ],  # extra inventory required as part of overnight costs
            # test two feedstocks
            feedstock=[
                "coal1",
                "coal2",
            ],  # extra inventory required as part of overnight costs
            # test two waste streams
            waste=[
                "waste1",
                "waste2",
            ],  # extra storage required as part of overnight costs
            additional_waste_cost=1 * pyunits.USD_2018 / pyunits.d,
            # test two chemicals
            chemicals=[
                "chemicals1",
                "chemicals2",
            ],  # extra inventory required as part of overnight costs
            additional_chemicals_cost=1 * pyunits.USD_2018 / pyunits.d,
            chemicals_inventory=[
                "chemicals1",
                "chemicals2",
            ],
            transport_per_unit_feedstock_cost=10 * pyunits.USD_2018 / pyunits.kg,
            transport_per_unit_production_cost=10 * pyunits.USD_2018 / pyunits.kg,
            transport_per_unit_CO2_cost=10 * pyunits.USD_2018 / pyunits.kg,
        )

        for var in [
            "total_BEC",
            "total_TPC",
            "other_plant_costs",
            "NOAK_factor",
            "other_fixed_costs",
            "custom_fixed_costs",
            "total_sales_revenue",
            "total_fixed_OM_cost",
            "custom_variable_costs",
            "net_tax_owed",
            "income_tax",
            "additional_tax_credit",
            "additional_tax_owed",
            "min_net_tax_owed",
            "pv_capital_cost",
            "loan_debt",
            "pv_loan_interest",
            "pv_operating_cost",
            "pv_revenue",
            "pv_taxes",
            "pv_production_incentive",
            "npv",
            "additional_cost_of_production",
        ]:
            assert isinstance(getattr(m.fs.costing, var), pyo.Var)
        for con in [
            "total_BEC_eq",
            "NOAK_eq",
            "total_TPC_eq",
            "sum_custom_fixed_costs",
            "total_sales_revenue_eq",
            "total_fixed_OM_cost_eq",
            "sum_custom_variable_costs",
            "income_tax_eq",
            "net_tax_owed_eq",
            "pv_capital_cost_constraint",
            "loan_debt_constraint",
            "pv_loan_interest_constraint",
            "pv_operating_cost_constraint",
            "pv_revenue_constraint",
            "pv_taxes_constraint",
            "pv_production_incentive_constraint",
            "npv_constraint",
        ]:
            assert isinstance(getattr(m.fs.costing, con), pyo.Constraint)
        for expr in [
            "learning_rate_exponent",
            "land_cost",
            "additional_chemicals_cost",
            "additional_waste_cost",
            "total_overnight_capital",
            "total_as_spent_cost",
            "annualized_cost",
            "royalty_charge",
            "mineral_depletion_charge",
            "production_incentive_charge",
            "capex",
            "opex",
            "transport_feedstock_cost",
            "transport_production_cost",
            "transport_CO2_cost",
        ]:
            assert isinstance(getattr(m.fs.costing, expr), ScalarExpression)
        assert isinstance(m.fs.costing.Lang_factor, pyo.Param)

        if tech != 10:
            for expr in [
                "fuel_cost_OC",
                "feedstock_cost_OC",
                "waste_cost_OC",
                "non_fuel_feedstock_waste_OC",
                "chemicals_cost_OC",
                "chemicals_inventory_cost_OC",
            ]:
                assert isinstance(getattr(m.fs.costing, expr), ScalarExpression)

        # check diagnostics
        dt = DiagnosticsToolbox(m)
        dt.assert_no_structural_warnings()

        # try solving
        solver = get_solver()
        results = solver.solve(m, tee=True)
        pyo.assert_optimal_termination(results)
        dt.assert_no_numerical_warnings()

    @pytest.mark.component
    def test_location(self):
        def create_model(location):
            # Create a Concrete Model as the top level object
            m = pyo.ConcreteModel()

            # Add a flowsheet object to the model
            m.fs = FlowsheetBlock(dynamic=False)
            m.fs.costing = QGESSCosting(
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
                CEPCI_year="2023",
                location=location,
                tech=10,
            )

            m.fs.coal = pyo.Var(
                m.fs.time, initialize=1, units=pyunits.tonne / pyunits.h
            )
            m.fs.coal.fix()

            m.fs.natural_gas = pyo.Var(
                m.fs.time, initialize=1, units=pyunits.MBtu / pyunits.s
            )
            m.fs.natural_gas.fix()

            m.fs.water = pyo.Var(
                m.fs.time, initialize=1, units=pyunits.gallon / pyunits.s
            )
            m.fs.water.fix()

            m.fs.chemicals = pyo.Var(
                m.fs.time, initialize=1, units=pyunits.kg / pyunits.s
            )
            m.fs.chemicals.fix()

            m.fs.nonhazardous_waste_disposal = pyo.Var(
                m.fs.time, initialize=1, units=pyunits.kg / pyunits.s
            )
            m.fs.nonhazardous_waste_disposal.fix()

            m.fs.pure_product = pyo.Var(
                m.fs.time, initialize=1, units=pyunits.kg / pyunits.s
            )
            m.fs.pure_product.fix()

            m.fs.mixed_product = pyo.Var(
                m.fs.time, initialize=0.1, units=pyunits.kg / pyunits.s
            )
            m.fs.mixed_product.fix()

            m.fs.costing.build_process_costs(
                # optional arguments that directly fix cost variables and bypass calculations
                total_purchase_cost=100 * pyunits.MUSD_2018,
                annual_revenue=15 * pyunits.MUSD_2018 / pyunits.year,
                debt_expression=50 * pyunits.MUSD_2018,  # for NPV method
                # optional arguments for additional calculations and reporting
                feedstock_rate=m.fs.coal[0],
                production_rate=m.fs.pure_product[0]
                + m.fs.mixed_product[0],  # this could be power, total REE, water, CO2
                # required arguments for fixed_OM calculations
                pure_product_output_rates={"main_product": m.fs.pure_product[0]},
                mixed_product_output_rates={
                    "main_product": 0.5 * m.fs.mixed_product[0],
                    "byproduct": 0.5 * m.fs.mixed_product[0],
                },
                sale_prices={
                    "main_product": 1 * pyunits.USD_2018 / pyunits.kg,
                    "byproduct": 0.25 * pyunits.USD_2018 / pyunits.kg,
                },
                # required arguments for variable_OM calculations
                resources={
                    "coal1": m.fs.coal,
                    "coal2": m.fs.coal,
                    "natural_gas1": m.fs.natural_gas,
                    "natural_gas2": m.fs.natural_gas,
                    "water": m.fs.water,
                    "chemicals1": m.fs.chemicals,
                    "chemicals2": m.fs.chemicals,
                    "waste1": m.fs.nonhazardous_waste_disposal,
                    "waste2": m.fs.nonhazardous_waste_disposal,
                },  # for annual OPEX costs
                resource_prices={
                    "coal1": 1 * pyunits.USD_2018 / pyunits.tonne,
                    "coal2": 1 * pyunits.USD_2018 / pyunits.tonne,
                    "natural_gas1": 1 * pyunits.USD_2018 / pyunits.MBtu,
                    "natural_gas2": 1 * pyunits.USD_2018 / pyunits.MBtu,
                    "chemicals1": 1 * pyunits.USD_2018 / pyunits.kg,
                    "chemicals2": 1 * pyunits.USD_2018 / pyunits.kg,
                    "waste1": 1 * pyunits.USD_2018 / pyunits.kg,
                    "waste2": 1 * pyunits.USD_2018 / pyunits.kg,
                },
                # optional arguments related to overnight costs
                land_cost=0.30
                * pyunits.USD_2018
                / pyunits.kg
                * 1
                * pyunits.kg
                / pyunits.s,  # for startup and/or annual leasing costs
                # test two fuels
                fuel=[
                    "natural_gas1",
                    "natural_gas2",
                ],  # extra inventory required as part of overnight costs
                # test two feedstocks
                feedstock=[
                    "coal1",
                    "coal2",
                ],  # extra inventory required as part of overnight costs
                # test two waste streams
                waste=[
                    "waste1",
                    "waste2",
                ],  # extra storage required as part of overnight costs
                additional_waste_cost=1 * pyunits.USD_2018 / pyunits.d,
                # test two chemicals
                chemicals=[
                    "chemicals1",
                    "chemicals2",
                ],  # extra inventory required as part of overnight costs
                additional_chemicals_cost=1 * pyunits.USD_2018 / pyunits.d,
                chemicals_inventory=[
                    "chemicals1",
                    "chemicals2",
                ],
                transport_per_unit_feedstock_cost=10 * pyunits.USD_2018 / pyunits.kg,
                transport_per_unit_production_cost=10 * pyunits.USD_2018 / pyunits.kg,
                transport_per_unit_CO2_cost=10 * pyunits.USD_2018 / pyunits.kg,
            )

            # check diagnostics
            dt = DiagnosticsToolbox(m)
            dt.assert_no_structural_warnings()

            # try solving
            solver = get_solver()
            results = solver.solve(m, tee=True)
            pyo.assert_optimal_termination(results)
            dt.assert_no_numerical_warnings()

            return m

        m1 = create_model(
            location=["United States", "Washington DC / Northeast", "average"]
        )
        m2 = create_model(location=["United States", "West Coast", "average"])
        m3 = create_model(location=["United States", "Midwest", "average"])

        # check that components that should scale with TPC have been scaled by the location factor

        assert (
            pytest.approx(
                pyo.value(m2.fs.costing.total_TPC / m1.fs.costing.total_TPC), abs=1e-4
            )
            == 1.1363
        )
        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.maintenance_and_material_cost
                    / m1.fs.costing.maintenance_and_material_cost
                ),
                abs=1e-4,
            )
            == 1.1363
        )
        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.property_taxes_and_insurance_cost
                    / m1.fs.costing.property_taxes_and_insurance_cost
                ),
                abs=1e-4,
            )
            == 1.1363
        )

        assert (
            pytest.approx(
                pyo.value(m3.fs.costing.total_TPC / m1.fs.costing.total_TPC), abs=1e-4
            )
            == 1.0455
        )
        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.maintenance_and_material_cost
                    / m1.fs.costing.maintenance_and_material_cost
                ),
                abs=1e-4,
            )
            == 1.0455
        )
        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.property_taxes_and_insurance_cost
                    / m1.fs.costing.property_taxes_and_insurance_cost
                ),
                abs=1e-4,
            )
            == 1.0455
        )

        # check that components that shouldn't scale with TPC have not changed

        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.annual_operating_labor_cost
                    / m1.fs.costing.annual_operating_labor_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.annual_technical_labor_cost
                    / m1.fs.costing.annual_technical_labor_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.quality_assurance_and_control_cost
                    / m1.fs.costing.quality_assurance_and_control_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.sales_patenting_and_research_cost
                    / m1.fs.costing.sales_patenting_and_research_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m2.fs.costing.admin_and_support_labor_cost
                    / m1.fs.costing.admin_and_support_labor_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        # plant overhead includes some fixed OM components that depend on TPC, so just compare the non-overhead variable OM
        assert (
            pytest.approx(
                (
                    pyo.value(
                        m2.fs.costing.total_variable_OM_cost[0]
                        - m2.fs.costing.plant_overhead_cost[0]
                    )
                    / pyo.value(
                        m1.fs.costing.total_variable_OM_cost[0]
                        - m1.fs.costing.plant_overhead_cost[0]
                    )
                ),
                abs=1e-4,
            )
            == 1.0000
        )

        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.annual_operating_labor_cost
                    / m1.fs.costing.annual_operating_labor_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.annual_technical_labor_cost
                    / m1.fs.costing.annual_technical_labor_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.quality_assurance_and_control_cost
                    / m1.fs.costing.quality_assurance_and_control_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.sales_patenting_and_research_cost
                    / m1.fs.costing.sales_patenting_and_research_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        assert (
            pytest.approx(
                pyo.value(
                    m3.fs.costing.admin_and_support_labor_cost
                    / m1.fs.costing.admin_and_support_labor_cost
                ),
                abs=1e-4,
            )
            == 1.0000
        )
        # plant overhead includes some fixed OM components that depend on TPC, so just compare the non-overhead variable OM
        assert (
            pytest.approx(
                (
                    pyo.value(
                        m3.fs.costing.total_variable_OM_cost[0]
                        - m3.fs.costing.plant_overhead_cost[0]
                    )
                    / pyo.value(
                        m1.fs.costing.total_variable_OM_cost[0]
                        - m1.fs.costing.plant_overhead_cost[0]
                    )
                ),
                abs=1e-4,
            )
            == 1.0000
        )

    @pytest.mark.unit
    def test_call_costing_twice(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs()

        with pytest.raises(
            AttributeError,
            match=re.escape(
                "Costing for the block fs.costing already exists. Please ensure that "
                "the costing build method is not called twice on the same "
                "model. Create a new flowsheet costing block, or if needed "
                "use delattr() to remove the preexisting costing."
            ),
        ):
            m.fs.costing.build_process_costs()

    @pytest.mark.unit
    def test_dimensionless_feedstock_rate_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match="The argument feedstock_rate was passed as a dimensionless "
            "quantity with no units. Please ensure that the feed "
            "rate is passed in units of consumption / time.",
        ):
            m.fs.costing.build_process_costs(
                feedstock_rate=1,
            )

    @pytest.mark.unit
    def test_dimensionless_land_cost_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError, match="Expression land_cost has no units defined."
        ):
            m.fs.costing.build_process_costs(
                land_cost=1,
            )

    @pytest.mark.unit
    def test_one_time_land_cost(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs(
            land_cost=1 * pyunits.USD_2018,
        )

        assert m.fs.costing.land_cost_reoccurrence == "one_time"

    @pytest.mark.unit
    def test_annual_land_cost(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs(
            land_cost=1 * pyunits.USD_2018 / pyunits.year,
        )

        assert m.fs.costing.land_cost_reoccurrence == "annual"

    @pytest.mark.unit
    def test_invalid_land_cost_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match="Expression land_cost units USD_2018/kg are not compatible with "
            "MUSD_2018 or MUSD_2018/a. The "
            "expression must be compatible with cost units to be included in "
            "the overnight cost, or cost per time units to be included in the "
            "total variable operating cost.",
        ):
            m.fs.costing.build_process_costs(
                land_cost=1 * pyunits.USD_2018 / pyunits.kg,
            )

    @pytest.mark.unit
    def test_dimensionless_additional_chemicals_cost_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match="Expression additional_chemicals_cost has no units defined.",
        ):
            m.fs.costing.build_process_costs(
                additional_chemicals_cost=1,
            )

    @pytest.mark.unit
    def test_one_time_additional_chemicals_cost(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs(
            additional_chemicals_cost=1 * pyunits.USD_2018,
        )

        assert m.fs.costing.additional_chemicals_cost_reoccurrence == "one_time"

    @pytest.mark.unit
    def test_annual_additional_chemicals_cost(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs(
            additional_chemicals_cost=1 * pyunits.USD_2018 / pyunits.year,
        )

        assert m.fs.costing.additional_chemicals_cost_reoccurrence == "annual"

    @pytest.mark.unit
    def test_invalid_additional_chemicals_cost_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match="Expression additional_chemicals_cost units USD_2018/kg are not compatible with "
            "MUSD_2018 or MUSD_2018/a. The "
            "expression must be compatible with cost units to be included in "
            "the overnight cost, or cost per time units to be included in the "
            "total variable operating cost.",
        ):
            m.fs.costing.build_process_costs(
                additional_chemicals_cost=1 * pyunits.USD_2018 / pyunits.kg,
            )

    @pytest.mark.unit
    def test_dimensionless_additional_waste_cost_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError, match="Expression additional_waste_cost has no units defined."
        ):
            m.fs.costing.build_process_costs(
                additional_waste_cost=1,
            )

    @pytest.mark.unit
    def test_one_time_additional_waste_cost(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs(
            additional_waste_cost=1 * pyunits.USD_2018,
        )

        assert m.fs.costing.additional_waste_cost_reoccurrence == "one_time"

    @pytest.mark.unit
    def test_annual_additional_waste_cost(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        m.fs.costing.build_process_costs(
            additional_waste_cost=1 * pyunits.USD_2018 / pyunits.year,
        )

        assert m.fs.costing.additional_waste_cost_reoccurrence == "annual"

    @pytest.mark.unit
    def test_invalid_additional_waste_cost_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match="Expression additional_waste_cost units USD_2018/kg are not compatible with "
            "MUSD_2018 or MUSD_2018/a. The "
            "expression must be compatible with cost units to be included in "
            "the overnight cost, or cost per time units to be included in the "
            "total variable operating cost.",
        ):
            m.fs.costing.build_process_costs(
                additional_waste_cost=1 * pyunits.USD_2018 / pyunits.kg,
            )

    @pytest.mark.unit
    def test_invalid_production_transport_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            InconsistentUnitsError,
            match=re.escape(
                "Expression transport_production_cost failed to build with error: "
                "Error in convert: units not compatible.: kilogram / second not compatible with "
                "megaUSD_2018 / year. : production_rate * transport_per_unit_production_cost "
                "not compatible with transport_production_cost."
            ),
        ):
            m.fs.costing.build_process_costs(
                production_rate=1 * pyunits.kg / pyunits.s,
                transport_per_unit_production_cost=1,
            )

    @pytest.mark.unit
    def test_invalid_feedstock_transport_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            InconsistentUnitsError,
            match=re.escape(
                "Expression transport_feedstock_cost failed to build with error: "
                "Error in convert: units not compatible.: kilogram / second not compatible with "
                "megaUSD_2018 / year. : feedstock_rate * transport_per_unit_feedstock_cost "
                "not compatible with transport_feedstock_cost."
            ),
        ):
            m.fs.costing.build_process_costs(
                feedstock_rate=1 * pyunits.kg / pyunits.s,
                transport_per_unit_feedstock_cost=1,
            )

    @pytest.mark.unit
    def test_invalid_CO2_transport_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            InconsistentUnitsError,
            match=re.escape(
                "Expression transport_CO2_cost failed to build with error: "
                "Error in convert: units not compatible.: kilogram / second not compatible with "
                "megaUSD_2018 / year. : CO2_capture_rate * transport_per_unit_CO2_cost "
                "not compatible with transport_CO2_cost."
            ),
        ):
            m.fs.costing.build_process_costs(
                CO2_capture_rate=1 * pyunits.kg / pyunits.s,
                transport_per_unit_CO2_cost=1,
            )

    @pytest.mark.unit
    def test_invalid_production_rate_units_no_time_dimension(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument production_rate was passed with the units kg "
                "with dimensions [mass]. Please ensure that the production rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                production_rate=1 * pyunits.kg,
            )

    @pytest.mark.unit
    def test_invalid_production_rate_units_time_not_in_denominator(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument production_rate was passed with the units kg*s "
                "with dimensions [mass] * [time]. Please ensure that the production rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                production_rate=1 * pyunits.kg * pyunits.s,
            )

    @pytest.mark.unit
    def test_invalid_production_rate_units_invalid_nonpertime_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument production_rate was passed with the units kg "
                "with dimensions [mass]. Please ensure that the production rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                production_rate=1 * pyunits.kg,
            )

    @pytest.mark.unit
    def test_invalid_feedstock_rate_units_no_time_dimension(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument feedstock_rate was passed with the units kg "
                "with dimensions [mass]. Please ensure that the feedstock rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                feedstock_rate=1 * pyunits.kg,
            )

    @pytest.mark.unit
    def test_invalid_feedstock_rate_units_time_not_in_denominator(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument feedstock_rate was passed with the units kg*s "
                "with dimensions [mass] * [time]. Please ensure that the feedstock rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                feedstock_rate=1 * pyunits.kg * pyunits.s,
            )

    @pytest.mark.unit
    def test_invalid_feedstock_rate_units_invalid_nonpertime_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument feedstock_rate was passed with the units kg "
                "with dimensions [mass]. Please ensure that the feedstock rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                feedstock_rate=1 * pyunits.kg,
            )

    @pytest.mark.unit
    def test_invalid_CO2_capture_rate_units_no_time_dimension(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument CO2_capture_rate was passed with the units kg "
                "with dimensions [mass]. Please ensure that the CO2 capture rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                CO2_capture_rate=1 * pyunits.kg,
            )

    @pytest.mark.unit
    def test_invalid_CO2_capture_rate_units_time_not_in_denominator(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument CO2_capture_rate was passed with the units kg*s "
                "with dimensions [mass] * [time]. Please ensure that the CO2 capture rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                CO2_capture_rate=1 * pyunits.kg * pyunits.s,
            )

    @pytest.mark.unit
    def test_invalid_CO2_capture_rate_units_invalid_nonpertime_units(self):
        # Create a Concrete Model as the top level object
        m = pyo.ConcreteModel()

        # Add a flowsheet object to the model
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.costing = QGESSCosting(
            tech=1,
        )

        with pytest.raises(
            UnitsError,
            match=re.escape(
                "The argument CO2_capture_rate was passed with the units kg "
                "with dimensions [mass]. Please ensure that the CO2 capture rate has units of valid_units/time."
            ),
        ):
            m.fs.costing.build_process_costs(
                CO2_capture_rate=1 * pyunits.kg,
            )

    @pytest.mark.unit
    def test_variableOM_resourcenotinpricelist(self):
        m = pyo.ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=True, time_units=pyunits.s)
        m.fs.costing = QGESSCosting(
            tech=1,
            has_variable_OM=True,
        )

        m.fs.feedstock = pyo.Var(initialize=500, units=pyunits.ton / pyunits.hr)
        m.fs.feedstock.fix()

        m.fs.H2O = pyo.Var(
            m.fs.time, initialize=1000, units=pyunits.gallon / pyunits.hr
        )
        m.fs.H2O.fix()

        with pytest.raises(
            AttributeError,
            match=re.escape(
                "A resource was included that does not contain a price. Prices"
                " exist for the following resources: ['natural_gas', 'coal', 'water',"
                " 'water_treatment_chemicals', 'ammonia', 'SCR_catalyst', 'triethylene_glycol',"
                " 'SCR_catalyst_waste', 'triethylene_glycol_waste', 'amine_purification_unit_waste',"
                " 'thermal_reclaimer_unit_waste', 'PSA_adsorbent', 'amine_entrainer',"
                " 'electricity', 'reactive_membrane_replacement', 'PSA_adsorbent_waste_disposal',"
                " 'nonhazardous_waste_disposal', 'cooling_water', 'chilled_water',"
                " 'lp_heating_steam', 'mp_heating_steam', 'hp_heating_steam', 'sulfolane_entrainer',"
                " 'ZnO_sulfur_guard_catalyst', 'prereformer_catalyst', 'reformer_catalyst',"
                " 'ZnO_sulfur_guard_catalyst_waste_disposal', 'prereformer_catalyst_waste_disposal',"
                " 'reformer_catalyst_waste_disposal']"
            ),
        ):
            m.fs.costing.build_process_costs(
                pure_product_output_rates={
                    "Sc2O3": 1.9 * pyunits.kg / pyunits.hr,
                },
                mixed_product_output_rates={
                    "Sc2O3": 0.00143 * pyunits.kg / pyunits.hr,
                },
                feedstock_rate=m.fs.feedstock,
                resources={
                    "H2O": m.fs.H2O,
                },
            )
