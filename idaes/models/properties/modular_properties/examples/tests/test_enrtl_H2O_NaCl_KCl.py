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
"""
Tests for eNRTL example with aqueous NaCl and KCL

Reference:

[1] Local Composition Model for Excess Gibbs Energy of Electrolyte Systems, Pt 1.
Chen, C.-C., Britt, H.I., Boston, J.F., Evans, L.B.,
AIChE Journal, 1982, Vol. 28(4), pgs. 588-596

[2] Song, Y. and Chen, C.-C., Symmetric Electrolyte Nonrandom Two-Liquid Activity
Coefficient Model, Ind. Eng. Chem. Res., 2009, Vol. 48, pgs. 7788–7797

[3] New Data on Activity Coefficients of Potassium, Nitrate, and Chloride Ions
in Aqueous Solutions of KNO3 and KCl by Ion Selective Electrodes
Dash, D., Kumar, S., Mallika, C., Kamachi Mudali, U.,
ISRN Chemical Engineering, 2012, doi:10.5402/2012/730154

Figures digitized using WebPlotDigitizer, https://apps.automeris.io/wpd/,
May 2021

Author: Andrew Lee
"""

import pytest

from pyomo.environ import ConcreteModel, units as pyunits, value

from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock,
    StateIndex,
)
from idaes.models.properties.modular_properties.examples.enrtl_H2O_NaCl_KCl import (
    configuration,
)


class TestSymmetric_0KCl:
    # Test case for having parameters for a second salt with 0 concentration
    # Results should be the same as for the single salt case
    @pytest.fixture(scope="class")
    def model(self):
        m = ConcreteModel()
        m.params = GenericParameterBlock(**configuration)

        m.state = m.params.build_state_block([1])

        # Need to set a value of T for checking expressions later
        m.state[1].temperature.set_value(298.15)

        # Set parameters to those used in 1982 paper
        m.params.Liq.tau["H2O", "Na+, Cl-"].set_value(8.885)
        m.params.Liq.tau["Na+, Cl-", "H2O"].set_value(-4.549)

        return m

    @pytest.mark.unit
    def test_parameters(self, model):
        assert model.params.Liq.tau["H2O", "Na+, Cl-"].value == 8.885
        assert model.params.Liq.tau["Na+, Cl-", "H2O"].value == -4.549

    @pytest.mark.unit
    def test_log_gamma(self, model):
        # start with pure water
        # Using 0 results in division by zero errors
        for k in model.state[1].mole_frac_phase_comp:
            model.state[1].mole_frac_phase_comp[k].set_value(1e-12)

        # Data digitized from Fig 6 [1]
        data = {
            0.01620941361168171: 1.4776225827856462,
            0.03630284789262042: 1.4722881224536513,
            0.05640439199500977: 1.4714951621340302,
            0.07650593609739911: 1.4707022018144094,
            0.09660453117380643: 1.468257786944834,
            0.11669575368525856: 1.4616847357003733,
            0.13678697619671068: 1.4551116844559127,
            0.1568759869386763: 1.4473000422989863,
            0.17697310750209252: 1.4440299001544339,
            0.19706727903952678: 1.4391083034599275,
            0.21714891721653726: 1.4271680249281156,
            0.2372312926500432: 1.415640610033792,
            0.2573195661355132: 1.4074161042393771,
            0.27739235723457745: 1.3905214620577024,
            0.29747473266808344: 1.378994047163379,
            0.3175489982801387: 1.3629251322566815,
            0.3376203148662119: 1.3452047628000297,
            0.3576997412737358: 1.332025893355752,
            0.3777658970643405: 1.3114154784366803,
            0.3978268920594765: 1.2879150180551888,
            0.41788714979811703: 1.2640016940362084,
            0.43794077222829786: 1.2363725972798314,
            0.4579907083760012: 1.2066791823360115,
            0.47803400921524486: 1.1732699946547944,
            0.49807952182397497: 1.1410993978860429,
            0.5181139755852725: 1.102735846554963,
            0.5381454803205878: 1.0627208406739292,
            0.5581718242604347: 1.0198157893304751,
            0.5781907956353264: 0.9727821016121361,
            0.5982009199322718: 0.9207940502439338,
            0.618197773612298: 0.8613744534009378,
            0.6381975763183062: 0.8036063111078957,
            0.6581877946898728: 0.7404709415275024,
            0.6781794875744304: 0.678161299222086,
            0.6981645451505283: 0.6121358841792732,
            0.718139281135689: 0.5403303782116202,
            0.7381140171208497: 0.46852487224396766,
            0.7580821177975509: 0.39300359353891734,
            0.7780472694482699: 0.3158308602839135,
            0.7980079975600158: 0.2361809452039778,
            0.8209839409036424: 0.13934585427154245,
            0.8379095478581289: 0.06573379683191538,
            0.8569581176584067: -0.013013060958402267,
            0.8772461460653336: -0.10618700754926813,
            0.8913177190714701: -0.15982445783107968,
            0.9086308771904323: -0.24383529059164832,
            0.928588656276196: -0.3251366602215384,
            0.9486120511900609: -0.3696931661149465,
            0.9686917233497501: -0.3827344143467273,
            0.9855967963455463: -0.3541317749389892,
            # Error gets too large at this point
            # 0.9946128753251389: -0.19481723605693535
        }

        # Need to correct for different reference state
        OFFSET = 1.462

        for x, g in data.items():
            model.state[1].mole_frac_phase_comp["Liq", "H2O"].set_value(x)
            model.state[1].mole_frac_phase_comp["Liq", "Na+"].set_value((1 - x) / 2)
            model.state[1].mole_frac_phase_comp["Liq", "Cl-"].set_value((1 - x) / 2)

            assert pytest.approx(g - OFFSET, rel=4e-2, abs=2e-2) == value(
                model.state[1].Liq_log_gamma["Na+"]
            )
            assert pytest.approx(g - OFFSET, rel=4e-2, abs=2e-2) == value(
                model.state[1].Liq_log_gamma["Cl-"]
            )


# Molecular weights for every species, so that both apparent and true
# properties can be built (the example only gives one for water).
# Sources:
# - H2O: 18e-3 kg/mol, the value in the enrtl_H2O_NaCl_KCl example.
# - Na, K and Cl: standard atomic weights from the IUPAC Commission on
#   Isotopic Abundances and Atomic Weights (CIAAW), https://www.ciaaw.org,
#   rounded to five significant figures: Na 22.990, K 39.098, Cl 35.453
#   (35.453 lies inside the CIAAW interval for Cl, [35.446, 35.457]).
# - Ions use the atomic weight of their element; the electron mass
#   (5.5e-7 kg/mol) is too small to matter here.
# - Salts are the sum of their ions: NaCl 22.990 + 35.453 = 58.443 and
#   KCl 39.098 + 35.453 = 74.551.
MW = {
    "H2O": 18e-3,
    "NaCl": 58.443e-3,
    "KCl": 74.551e-3,
    "Na+": 22.990e-3,
    "K+": 39.098e-3,
    "Cl-": 35.453e-3,
}

# Liquid phase mole fractions to set for each species basis. These are test
# inputs chosen for this test, not measured data. Each set sums to 1 and the
# true set is electrically neutral (Na+ + K+ = Cl-). The two sets are not
# linked by dissociation, because each property is checked only against
# mole fractions of its own basis.
MOLE_FRAC = {
    "apparent": {"H2O": 0.94, "NaCl": 0.04, "KCl": 0.02},
    "true": {"H2O": 0.88, "Na+": 0.04, "K+": 0.02, "Cl-": 0.06},
}


class TestApparentTrueProperties:
    # Apparent and true properties must build and be correct whichever
    # species basis the state variables use. They read the species list and
    # molecular weights of their own basis, not those of the state basis.
    @pytest.fixture(scope="class", params=[StateIndex.true, StateIndex.apparent])
    def state(self, request):
        # Build new dicts for the levels that change, so the shared example
        # configuration stays as it is for the other tests
        config = {
            **configuration,
            "state_components": request.param,
            "components": {
                j: {
                    **comp,
                    "parameter_data": {
                        **comp.get("parameter_data", {}),
                        "mw": (MW[j], pyunits.kg / pyunits.mol),
                    },
                }
                for j, comp in configuration["components"].items()
            },
        }

        m = ConcreteModel()
        m.params = GenericParameterBlock(**config)
        m.state = m.params.build_state_block([1], defined_state=True)
        state = m.state[1]

        state.pressure.set_value(1e5)
        for basis, mole_frac in MOLE_FRAC.items():
            x = getattr(state, f"mole_frac_phase_comp_{basis}")
            for j, v in mole_frac.items():
                x["Liq", j].set_value(v)

        # Yield rather than return so m stays referenced until teardown.
        # Blocks only hold weak references to their parents, so if m were
        # garbage collected, properties built on demand would never be
        # constructed.
        yield state

    @pytest.mark.unit
    @pytest.mark.parametrize("basis", ["apparent", "true"])
    def test_mass_frac(self, state, basis):
        x = MOLE_FRAC[basis]
        total = sum(MW[k] * x[k] for k in x)
        mass_frac = getattr(state, f"mass_frac_phase_comp_{basis}")
        assert set(j for _, j in mass_frac) == set(x)
        for j in x:
            assert pytest.approx(MW[j] * x[j] / total, rel=1e-8) == value(
                mass_frac["Liq", j]
            )
        # The log form uses the same index, so it must build too
        getattr(state, f"log_mass_frac_phase_comp_{basis}")

    @pytest.mark.unit
    @pytest.mark.parametrize("basis", ["apparent", "true"])
    def test_molality(self, state, basis):
        x = MOLE_FRAC[basis]
        molality = getattr(state, f"molality_phase_comp_{basis}")
        assert set(j for _, j in molality) == set(x)
        for j in x:
            assert pytest.approx(x[j] / (MW["H2O"] * x["H2O"]), rel=1e-8) == value(
                molality["Liq", j]
            )
        getattr(state, f"log_molality_phase_comp_{basis}")

    @pytest.mark.unit
    @pytest.mark.parametrize("basis", ["apparent", "true"])
    def test_pressure(self, state, basis):
        x = MOLE_FRAC[basis]
        pressure = getattr(state, f"pressure_phase_comp_{basis}")
        assert set(j for _, j in pressure) == set(x)
        for j in x:
            assert pytest.approx(x[j] * 1e5, rel=1e-8) == value(pressure["Liq", j])
        getattr(state, f"log_pressure_phase_comp_{basis}")
