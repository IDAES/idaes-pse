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
Tests for Cubic equation of state methods

Author: Andrew Lee
"""

import pytest
from copy import deepcopy
from sys import modules
from unittest.mock import MagicMock

from pyomo.environ import (
    assert_optimal_termination,
    ConcreteModel,
    Constraint,
    Expression,
    log,
    sqrt,
    value,
    Var,
    units as pyunits,
)
from pyomo.core.expr.numeric_expr import ExternalFunctionExpression
from pyomo.util.check_units import assert_units_consistent

from idaes.core import declare_process_block_class, LiquidPhase, VaporPhase, SolidPhase
from idaes.models.properties.modular_properties.eos import ceos
from idaes.models.properties.modular_properties.examples import BT_PR
from idaes.models.properties.modular_properties.eos.ceos import Cubic, CubicType
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock,
    GenericParameterData,
    ModularPropertiesInitializer,
)
from idaes.models.properties.modular_properties.examples.BT_PR import configuration
from idaes.models.properties.modular_properties.pure import RPP4
from idaes.core.util.exceptions import (
    BurntToast,
    PropertyNotSupportedError,
    ConfigurationError,
)
from idaes.core.util.constants import Constants as const
from idaes.models.properties.modular_properties.eos.ceos import (
    cubic_roots_available,
    calculate_equilibrium_cubic_coefficients,
    EoS_param,
)
from idaes.core.solvers import get_solver
from idaes.core.initialization.initializer_base import InitializationStatus
from idaes.models.properties.modular_properties.state_definitions import FTPx


# Dummy method for property method calls
def dummy_call(b, j, T):
    return 42


# Dummy method to avoid errors when setting metadata dict
def set_metadata(b):
    pass


# Dummy methods for dummied submodules
class dummy_pe:
    def return_expression(b, *args):
        # Return a dummy expression for the constraint
        return b.temperature == 100


def phase_equil(b, *args):
    pass


@declare_process_block_class("DummyParameterBlock")
class DummyParameterData(GenericParameterData):
    def configure(self):
        self.configured = True

    def parameters(self):
        self.parameters_set = True


def define_state(b):
    # Add common variables
    b.pressure = Var(initialize=101325, units=pyunits.Pa)
    b.temperature = Var(initialize=300, units=pyunits.K)
    b.mole_frac_phase_comp = Var(
        b.params.phase_list, b.params.component_list, initialize=0.5
    )
    b.log_mole_frac_phase_comp = Var(
        b.params.phase_list, b.params.component_list, initialize=0
    )

    # Set mole fractions for each phase so they can be distinguished
    if "Sol" not in b.params.phase_list:
        b.mole_frac_phase_comp["Vap", "a"].value = 0.1
        b.mole_frac_phase_comp["Vap", "b"].value = 0.2
        b.mole_frac_phase_comp["Vap", "c"].value = 0.7
        b.mole_frac_phase_comp["Liq", "a"].value = 0.6
        b.mole_frac_phase_comp["Liq", "b"].value = 0.3
        b.mole_frac_phase_comp["Liq", "c"].value = 0.1

        for p in ["Liq", "Vap"]:
            for j in "abc":
                b.log_mole_frac_phase_comp[p, j].value = log(
                    b.mole_frac_phase_comp[p, j].value
                )


@pytest.fixture()
def m():
    m = ConcreteModel()

    # Dummy params block
    m.params = DummyParameterBlock(
        components={
            "a": {
                "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                "parameter_data": {
                    "omega": 0.1,
                    "pressure_crit": 100000.0,
                    "temperature_crit": 100,
                },
            },
            "b": {
                "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                "parameter_data": {
                    "omega": 0.2,
                    "pressure_crit": 200000.0,
                    "temperature_crit": 200,
                },
            },
            "c": {
                "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                "parameter_data": {
                    "omega": 0.3,
                    "pressure_crit": 300000.0,
                    "temperature_crit": 300,
                },
            },
        },
        phases={
            "Vap": {
                "type": VaporPhase,
                "equation_of_state": Cubic,
                "equation_of_state_options": {"type": CubicType.PR},
            },
            "Liq": {
                "type": LiquidPhase,
                "equation_of_state": Cubic,
                "equation_of_state_options": {"type": CubicType.PR},
            },
        },
        base_units={
            "time": pyunits.s,
            "length": pyunits.m,
            "mass": pyunits.kg,
            "amount": pyunits.mol,
            "temperature": pyunits.K,
        },
        state_definition=modules[__name__],
        pressure_ref=100000.0,
        temperature_ref=300,
        phases_in_equilibrium=[("Vap", "Liq")],
        phase_equilibrium_state={("Vap", "Liq"): modules[__name__]},
        parameter_data={
            "PR_kappa": {
                ("a", "a"): 0.0,
                ("a", "b"): 0.0,
                ("a", "c"): 0.0,
                ("b", "a"): 0.0,
                ("b", "b"): 0.0,
                ("b", "c"): 0.0,
                ("c", "a"): 0.0,
                ("c", "b"): 0.0,
                ("c", "c"): 0.0,
            }
        },
    )

    m.props = m.params.state_block_class(
        [1], defined_state=False, parameters=m.params, has_phase_equilibrium=True
    )

    # Set a distinct value for _teq so it can be distinguished from temperature
    m.props[1]._teq[("Vap", "Liq")].value = 100

    m.props[1].energy_internal_mol_phase_comp = Var(
        m.params.phase_list, m.params.component_list, initialize=1
    )
    m.props[1].enth_mol_phase_comp = Var(m.params.phase_list, m.params.component_list)
    m.props[1].vol_mol_phase_comp = Var(m.params.phase_list, m.params.component_list)
    m.props[1].entr_mol_phase_comp = Var(
        m.params.phase_list, m.params.component_list, initialize=1
    )

    m.props[1].enth_mol_phase = Var(m.params.phase_list)
    m.props[1].entr_mol_phase = Var(m.params.phase_list)

    m.props[1].dens_mol_phase = Var(m.params.phase_list)
    m.props[1].mw_phase = Var(m.params.phase_list)

    for j in m.params.component_list:
        m.params.config.include_enthalpy_of_formation = False
        m.params.get_component(j).config.enth_mol_liq_comp = dummy_call
        m.params.get_component(j).config.enth_mol_ig_comp = dummy_call

        m.params.get_component(j).config.entr_mol_liq_comp = dummy_call
        m.params.get_component(j).config.entr_mol_ig_comp = dummy_call

    return m


# Expected values for A and B
Al = 0.0419062
Bl = 0.0262770
Av = 0.1180005
Bv = 0.0262769
Zl = 0.9870125
Zv = 0.9067390

Al_eq = 0.8325554
Bl_eq = 0.0788309
Av_eq = 1.9805792
Bv_eq = 0.0788309

Hl = -212.211
Hv = -779.305
Ul = Hl - value(const.gas_constant) * 300 * Zl
Uv = Hv - value(const.gas_constant) * 300 * Zv


@pytest.mark.unit
@pytest.mark.parametrize(
    "function,args",
    [
        ("_log_fug_coeff_phase_comp", ("Sol", "a")),
        ("_log_fug_coeff_phase_comp_eq", ("Sol", "a", ("Sol", "Vap"))),
    ],
)
def test_log_fug_coeff_unsupported_phase(monkeypatch, function, args):
    blk = MagicMock()
    blk.name = "test"
    phase = blk.params.get_phase.return_value
    phase._cubic_type = CubicType.PR
    phase._mixing_rule_a = ceos.MixingRuleA.default
    phase._mixing_rule_b = ceos.MixingRuleB.default
    phase.is_vapor_phase.return_value = False
    phase.is_liquid_phase.return_value = False
    monkeypatch.setattr(ceos, "CubicThermoExpressions", MagicMock())

    with pytest.raises(BurntToast, match="requires a vapor or liquid phase"):
        getattr(ceos, function)(blk, *args)


@pytest.mark.unit
def test_wrong_phase():
    m = ConcreteModel()
    with pytest.raises(PropertyNotSupportedError):
        m.params = DummyParameterBlock(
            components={
                "a": {
                    "phase_equilibrium_form": {("Sol", "Liq"): dummy_pe},
                    "parameter_data": {
                        "omega": 0.1,
                        "pressure_crit": 100000.0,
                        "temperature_crit": 100,
                    },
                }
            },
            phases={
                "Sol": {
                    "type": SolidPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR},
                }
            },
            base_units={
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.kg,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            },
            state_definition=modules[__name__],
            pressure_ref=100000.0,
            temperature_ref=300,
            phases_in_equilibrium=[("Vap", "Liq")],
            phase_equilibrium_state={("Vap", "Liq"): modules[__name__]},
            parameter_data={"PR_kappa": {("a", "a"): 0.0}},
        )


@pytest.mark.unit
def test_unknown_eos_option():
    m = ConcreteModel()
    with pytest.raises(ConfigurationError):
        m.params = DummyParameterBlock(
            components={
                "a": {
                    "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                    "parameter_data": {
                        "omega": 0.1,
                        "pressure_crit": 100000.0,
                        "temperature_crit": 100,
                    },
                }
            },
            phases={
                "Vap": {
                    "type": VaporPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": "PR"},
                }
            },
            base_units={
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.kg,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            },
            state_definition=modules[__name__],
            pressure_ref=100000.0,
            temperature_ref=300,
            phases_in_equilibrium=[("Vap", "Liq")],
            phase_equilibrium_state={("Vap", "Liq"): modules[__name__]},
            parameter_data={"PR_kappa": {("a", "a"): 0.0}},
        )


@pytest.mark.unit
def test_mixing_rule_fail():
    m = ConcreteModel()

    # Dummy params block
    with pytest.raises(ValueError):
        m.params = DummyParameterBlock(
            components={
                "a": {
                    "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                    "parameter_data": {
                        "omega": 0.1,
                        "pressure_crit": 100000.0,
                        "temperature_crit": 100,
                    },
                },
                "b": {
                    "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                    "parameter_data": {
                        "omega": 0.2,
                        "pressure_crit": 200000.0,
                        "temperature_crit": 200,
                    },
                },
            },
            phases={
                "Vap": {
                    "type": VaporPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {
                        "type": CubicType.PR,
                        "mixing_rule_a": "wong_sandler",
                    },
                },
                "Liq": {
                    "type": LiquidPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR},
                },
            },
            base_units={
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.kg,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            },
            state_definition=modules[__name__],
            pressure_ref=100000.0,
            temperature_ref=300,
            phases_in_equilibrium=[("Vap", "Liq")],
            phase_equilibrium_state={("Vap", "Liq"): modules[__name__]},
            parameter_data={
                "PR_kappa": {
                    ("a", "a"): 0.0,
                    ("a", "b"): 0.0,
                    ("b", "a"): 0.0,
                    ("b", "b"): 0.0,
                }
            },
        )


# This test can be resuscitated when we actually implement another mixing rule
# @pytest.mark.unit
# def test_mixing_rule_mismatch():
#     m = ConcreteModel()

#     # Dummy params block
#     with pytest.raises(ConfigurationError):
#         m.params = DummyParameterBlock(default={
#                     "components": {
#                         "a": {"phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
#                               "parameter_data": {
#                                   "omega": 0.1,
#                                   "pressure_crit": 1e5,
#                                   "temperature_crit": 100}},
#                         "b": {"phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
#                               "parameter_data": {
#                                   "omega": 0.2,
#                                   "pressure_crit": 2e5,
#                                   "temperature_crit": 200}}},
#                     "phases": {
#                         "Vap": {"type": VaporPhase,
#                                 "equation_of_state": Cubic,
#                                 "equation_of_state_options": {
#                                     "type": CubicType.PR,
#                                     "mixing_rule_a": MixingRuleA.default}},
#                         "Liq": {"type": LiquidPhase,
#                                 "equation_of_state": Cubic,
#                                 "equation_of_state_options": {
#                                     "type": CubicType.PR,
#                                     "mixing_rule_a": MixingRuleA.dummy}}},
#                     "base_units": {"time": pyunits.s,
#                                     "length": pyunits.m,
#                                     "mass": pyunits.kg,
#                                     "amount": pyunits.mol,
#                                     "temperature": pyunits.K},
#                     "state_definition": modules[__name__],
#                     "pressure_ref": 1e5,
#                     "temperature_ref": 300,
#                     "phases_in_equilibrium": [("Vap", "Liq")],
#                     "phase_equilibrium_state": {("Vap", "Liq"): modules[__name__]},
#                     "parameter_data": {"PR_kappa": {("a", "a"): 0.000,
#                                                     ("a", "b"): 0.000,
#                                                     ("b", "a"): 0.000,
#                                                     ("b", "b"): 0.000,}}})


@pytest.mark.unit
def test_config_fail():
    m = ConcreteModel()

    # Dummy params block
    with pytest.raises(ValueError):
        m.params = DummyParameterBlock(
            components={
                "a": {
                    "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                    "parameter_data": {
                        "omega": 0.1,
                        "pressure_crit": 100000.0,
                        "temperature_crit": 100,
                    },
                },
                "b": {
                    "phase_equilibrium_form": {("Vap", "Liq"): dummy_pe},
                    "parameter_data": {
                        "omega": 0.2,
                        "pressure_crit": 200000.0,
                        "temperature_crit": 200,
                    },
                },
            },
            phases={
                "Vap": {
                    "type": VaporPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {
                        "type": CubicType.PR,
                        "mixing_rule_a": "wong_sandler",
                    },
                },
                "Liq": {
                    "type": LiquidPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR},
                },
            },
            base_units={
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.kg,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            },
            state_definition=modules[__name__],
            pressure_ref=100000.0,
            temperature_ref=300,
            phases_in_equilibrium=[("Vap", "Liq")],
            phase_equilibrium_state={("Vap", "Liq"): modules[__name__]},
            parameter_data={
                "PR_kappa": {
                    ("a", "a"): 0.0,
                    ("a", "b"): 0.0,
                    ("b", "a"): 0.0,
                    ("b", "b"): 0.0,
                }
            },
        )


@pytest.mark.unit
def test_common(m):
    # Test cubic components
    assert isinstance(m.props[1].PR_fw, Expression)
    assert len(m.props[1].PR_fw) == len(m.params.component_list)
    for i in m.params.component_list:
        omega = m.params.get_component(i).omega
        assert value(m.props[1].PR_fw[i]) == value(
            0.37464 + 1.54226 * omega - 0.26992 * omega**2
        )

    assert isinstance(m.props[1].PR_a, Expression)
    assert len(m.props[1].PR_a) == len(m.params.component_list)
    for i in m.params.component_list:
        Tc = m.params.get_component(i).temperature_crit
        Pc = m.params.get_component(i).pressure_crit
        assert pytest.approx(value(m.props[1].PR_a[i]), rel=1e-5) == value(
            0.45724
            * ((const.gas_constant * Tc) ** 2 / Pc)
            * (
                (
                    (1 + m.props[1].PR_fw[i] * (1 - sqrt(m.props[1].temperature / Tc)))
                    ** 2
                )
            )
        )

    assert isinstance(m.props[1].PR_b, Expression)
    assert len(m.props[1].PR_b) == len(m.params.component_list)
    for i in m.params.component_list:
        Tc = m.params.get_component(i).temperature_crit
        Pc = m.params.get_component(i).pressure_crit
        assert value(m.props[1].PR_b[i]) == value(
            0.07780 * const.gas_constant * Tc / Pc
        )

    assert isinstance(m.props[1].PR_am, Expression)
    assert len(m.props[1].PR_am) == len(m.params.phase_list)
    for p in m.params.phase_list:
        assert pytest.approx(value(m.props[1].PR_am[p]), rel=1e-5) == value(
            sum(
                sum(
                    m.props[1].mole_frac_phase_comp[p, i]
                    * m.props[1].mole_frac_phase_comp[p, j]
                    * sqrt(m.props[1].PR_a[i] * m.props[1].PR_a[j])
                    * (1 - m.params.PR_kappa[i, j])
                    for j in m.params.component_list
                )
                for i in m.params.component_list
            )
        )

    assert isinstance(m.props[1].PR_bm, Expression)
    assert len(m.props[1].PR_bm) == len(m.params.phase_list)
    for p in m.params.phase_list:
        assert pytest.approx(value(m.props[1].PR_bm[p]), rel=1e-5) == value(
            sum(
                m.props[1].mole_frac_phase_comp[p, i] * m.props[1].PR_b[i]
                for i in m.props[1].params.component_list
            )
        )

    assert isinstance(m.props[1].PR_A, Expression)
    assert len(m.props[1].PR_A) == len(m.params.phase_list)
    for p in m.params.phase_list:
        assert pytest.approx(value(m.props[1].PR_A[p]), rel=1e-5) == value(
            m.props[1].PR_am[p]
            * m.props[1].pressure
            / (const.gas_constant * m.props[1].temperature) ** 2
        )
    assert pytest.approx(value(m.props[1].PR_A["Liq"]), rel=1e-5) == Al
    assert pytest.approx(value(m.props[1].PR_A["Vap"]), rel=1e-5) == Av

    assert isinstance(m.props[1].PR_B, Expression)
    assert len(m.props[1].PR_B) == len(m.params.phase_list)
    for p in m.params.phase_list:
        assert pytest.approx(value(m.props[1].PR_B[p]), rel=1e-5) == value(
            m.props[1].PR_bm[p]
            * m.props[1].pressure
            / (const.gas_constant * m.props[1].temperature)
        )
    assert pytest.approx(value(m.props[1].PR_B["Liq"]), rel=1e-5) == Bl
    assert pytest.approx(value(m.props[1].PR_B["Vap"]), rel=1e-5) == Bv

    assert isinstance(m.props[1].PR_delta, Expression)
    assert len(m.props[1].PR_delta) == 6
    for p in m.params.phase_list:
        for i in m.params.component_list:
            assert pytest.approx(value(m.props[1].PR_delta[p, i]), rel=1e-5) == value(
                2
                * sqrt(m.props[1].PR_a[i])
                / m.props[1].PR_am[p]
                * sum(
                    m.props[1].mole_frac_phase_comp[p, j]
                    * sqrt(m.props[1].PR_a[j])
                    * (1 - m.params.PR_kappa[i, j])
                    for j in m.params.component_list
                )
            )

    assert isinstance(m.props[1].PR_daij_dT, Expression)
    assert len(m.props[1].PR_daij_dT) == len(m.params.component_list) ** 2
    for i in m.params.component_list:
        for j in m.params.component_list:
            assert value(m.props[1].PR_daij_dT[i, j]) == pytest.approx(
                value(
                    -(const.gas_constant / 2)
                    * sqrt(0.45724)
                    * (1 - m.params.PR_kappa[i, j])
                    / sqrt(m.props[1].temperature)
                    * (
                        m.props[1].PR_fw[j]
                        * sqrt(
                            m.props[1].PR_a[i]
                            * m.params.get_component(j).temperature_crit
                            / m.params.get_component(j).pressure_crit
                        )
                        + m.props[1].PR_fw[i]
                        * sqrt(
                            m.props[1].PR_a[j]
                            * m.params.get_component(i).temperature_crit
                            / m.params.get_component(i).pressure_crit
                        )
                    )
                )
            )

    assert isinstance(m.props[1].PR_dam_dT, Expression)
    assert len(m.props[1].PR_dam_dT) == len(m.params.phase_list)
    for p in m.params.phase_list:
        assert pytest.approx(value(m.props[1].PR_dam_dT[p]), rel=1e-5) == value(
            -(
                (const.gas_constant / 2)
                * sqrt(0.45724)
                * sum(
                    sum(
                        m.props[1].mole_frac_phase_comp[p, i]
                        * m.props[1].mole_frac_phase_comp[p, j]
                        * (1 - m.params.PR_kappa[i, j])
                        * (
                            m.props[1].PR_fw[j]
                            * sqrt(
                                m.props[1].PR_a[i]
                                * m.params.get_component(j).temperature_crit
                                / m.params.get_component(j).pressure_crit
                            )
                            + m.props[1].PR_fw[i]
                            * sqrt(
                                m.props[1].PR_a[j]
                                * m.params.get_component(i).temperature_crit
                                / m.params.get_component(i).pressure_crit
                            )
                        )
                        for j in m.params.component_list
                    )
                    for i in m.params.component_list
                )
                / sqrt(m.props[1].temperature)
            )
        )

    assert isinstance(m.props[1].PR_d2am_dT2, Expression)
    assert len(m.props[1].PR_d2am_dT2) == len(m.params.phase_list)
    T = m.props[1].temperature
    R = const.gas_constant
    for p in m.params.phase_list:
        assert pytest.approx(value(m.props[1].PR_d2am_dT2[p])) == value(
            -(0.5 / T) * m.props[1].PR_dam_dT[p]
            + ((R**2 * 0.45724) / (2 * T))
            * sum(
                sum(
                    m.props[1].mole_frac_phase_comp[p, i]
                    * m.props[1].mole_frac_phase_comp[p, j]
                    * (1 - m.params.PR_kappa[i, j])
                    * m.props[1].PR_fw[i]
                    * m.props[1].PR_fw[j]
                    * sqrt(
                        (
                            m.params.get_component(i).temperature_crit
                            * m.params.get_component(j).temperature_crit
                        )
                        / (
                            m.params.get_component(i).pressure_crit
                            * m.params.get_component(j).pressure_crit
                        )
                    )
                    for j in m.params.component_list
                )
                for i in m.params.component_list
            )
        )

    # Test equilibrium state Expressions
    assert isinstance(m.props[1]._PR_a_eq, Expression)
    assert len(m.props[1]._PR_a_eq) == len(m.params.component_list)
    for i in m.props[1]._PR_a_eq:
        Tc = m.params.get_component(i[2]).temperature_crit
        Pc = m.params.get_component(i[2]).pressure_crit
        assert pytest.approx(value(m.props[1]._PR_a_eq[i]), rel=1e-5) == value(
            0.45724
            * ((const.gas_constant * Tc) ** 2 / Pc)
            * (
                (
                    (
                        1
                        + m.props[1].PR_fw[i[2]]
                        * (1 - sqrt(m.props[1]._teq[i[0], i[1]] / Tc))
                    )
                    ** 2
                )
            )
        )

    assert isinstance(m.props[1]._PR_am_eq, Expression)
    assert len(m.props[1]._PR_am_eq) == len(m.params.phase_list)
    for idx in m.props[1]._PR_am_eq:
        assert pytest.approx(value(m.props[1]._PR_am_eq[idx]), rel=1e-5) == value(
            sum(
                sum(
                    m.props[1].mole_frac_phase_comp[idx[2], i]
                    * m.props[1].mole_frac_phase_comp[idx[2], j]
                    * sqrt(
                        m.props[1]._PR_a_eq[idx[0], idx[1], i]
                        * m.props[1]._PR_a_eq[idx[0], idx[1], j]
                    )
                    * (1 - m.params.PR_kappa[i, j])
                    for j in m.params.component_list
                )
                for i in m.params.component_list
            )
        )

    assert isinstance(m.props[1]._PR_A_eq, Expression)
    assert len(m.props[1]._PR_A_eq) == len(m.params.phase_list)
    for i in m.props[1]._PR_A_eq:
        assert pytest.approx(value(m.props[1]._PR_A_eq[i]), rel=1e-5) == value(
            m.props[1]._PR_am_eq[i]
            * m.props[1].pressure
            / (const.gas_constant * m.props[1]._teq[i[0], i[1]]) ** 2
        )
    assert (
        pytest.approx(value(m.props[1]._PR_A_eq[("Vap", "Liq"), "Liq"]), rel=1e-5)
        == Al_eq
    )
    assert (
        pytest.approx(value(m.props[1]._PR_A_eq[("Vap", "Liq"), "Vap"]), rel=1e-5)
        == Av_eq
    )

    assert isinstance(m.props[1]._PR_B_eq, Expression)
    assert len(m.props[1]._PR_B_eq) == len(m.params.phase_list)
    for i in m.props[1]._PR_B_eq:
        assert pytest.approx(value(m.props[1]._PR_B_eq[i]), rel=1e-5) == value(
            m.props[1].PR_bm[i[2]]
            * m.props[1].pressure
            / (const.gas_constant * m.props[1]._teq[i[0], i[1]])
        )
    assert (
        pytest.approx(value(m.props[1]._PR_B_eq[("Vap", "Liq"), "Liq"]), rel=1e-5)
        == Bl_eq
    )
    assert (
        pytest.approx(value(m.props[1]._PR_B_eq[("Vap", "Liq"), "Vap"]), rel=1e-5)
        == Bv_eq
    )

    assert isinstance(m.props[1]._PR_delta_eq, Expression)
    assert len(m.props[1]._PR_delta_eq) == 6
    for idx in m.props[1]._PR_delta_eq:
        assert pytest.approx(value(m.props[1]._PR_delta_eq[idx]), rel=1e-5) == value(
            2
            * sqrt(m.props[1]._PR_a_eq[idx[0], idx[1], idx[3]])
            / m.props[1]._PR_am_eq[idx[0], idx[1], idx[2]]
            * sum(
                m.props[1].mole_frac_phase_comp[idx[2], j]
                * sqrt(m.props[1]._PR_a_eq[idx[0], idx[1], j])
                * (1 - m.params.PR_kappa[idx[3], j])
                for j in m.params.component_list
            )
        )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_compress_fact_phase_Liq(m):
    assert isinstance(
        Cubic.compress_fact_phase(m.props[1], "Liq"), ExternalFunctionExpression
    )
    assert (
        pytest.approx(value(Cubic.compress_fact_phase(m.props[1], "Liq")), rel=1e-5)
        == Zl
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_compress_fact_phase_Vap(m):
    assert isinstance(
        Cubic.compress_fact_phase(m.props[1], "Vap"), ExternalFunctionExpression
    )
    assert (
        pytest.approx(value(Cubic.compress_fact_phase(m.props[1], "Vap")), rel=1e-5)
        == Zv
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_dens_mass_phase(m):
    for p in m.params.phase_list:
        assert str(Cubic.dens_mass_phase(m.props[1], p)) == str(
            m.props[1].dens_mol_phase[p] * m.props[1].mw_phase[p]
        )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_dens_mol_phase(m):
    assert value(Cubic.dens_mol_phase(m.props[1], "Vap")) == pytest.approx(
        44.800, rel=1e-3
    )
    assert value(Cubic.dens_mol_phase(m.props[1], "Liq")) == pytest.approx(
        41.157, rel=1e-3
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
@pytest.mark.parametrize("phase", ["Liq", "Vap"])
def test_speed_sound_phase(phase):
    config = deepcopy(configuration)
    for component in config["components"].values():
        component["cp_mol_ig_comp"] = RPP4

    m = ConcreteModel()
    m.params = GenericParameterBlock(**config)
    m.props = m.params.build_state_block([1], defined_state=True)
    state = m.props[1]
    state.temperature.set_value(375)
    state.pressure.set_value(101325)
    for p, x in (("Liq", 0.2), ("Vap", 0.8)):
        state.mole_frac_phase_comp[p, "benzene"].set_value(x)
        state.mole_frac_phase_comp[p, "toluene"].set_value(1 - x)

    # Differentiate the Peng-Robinson pressure at fixed phase composition.
    mw = value(state.mw_phase[phase])
    a = value(state.PR_am[phase])
    b = value(state.PR_bm[phase])
    rt = value(const.gas_constant * state.temperature)

    def pressure(density):
        v = mw / density
        return rt / (v - b) - a / (v**2 + 2 * b * v - b**2)

    rho = value(state.dens_mass_phase[phase])
    step = 1e-5 * rho
    dp_drho = (pressure(rho + step) - pressure(rho - step)) / (2 * step)

    isothermal = state.isothermal_speed_sound_phase[phase]
    isentropic = state.isentropic_speed_sound_phase[phase]
    assert_units_consistent(isothermal)
    assert_units_consistent(isentropic)

    # Vary only the phase amounts, without performing an equilibrium flash.
    state.phase_frac["Vap"].set_value(0.2)
    state.phase_frac["Liq"].set_value(0.8)
    ct = value(isothermal)
    cs = value(isentropic)
    state.phase_frac["Vap"].set_value(0.8)
    state.phase_frac["Liq"].set_value(0.2)
    assert value(isothermal) == pytest.approx(ct)
    assert value(isentropic) == pytest.approx(cs)
    assert ct**2 == pytest.approx(dp_drho)
    assert ct == pytest.approx(dp_drho**0.5)


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_energy_internal_mol_phase(m):
    m.props[1].enth_mol_phase["Vap"].set_value(Hv)
    m.props[1].enth_mol_phase["Liq"].set_value(Hl)
    assert pytest.approx(Uv, rel=1e-4) == value(
        Cubic.energy_internal_mol_phase(m.props[1], "Vap")
    )
    assert pytest.approx(Ul, rel=1e-4) == value(
        Cubic.energy_internal_mol_phase(m.props[1], "Liq")
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
@pytest.mark.parametrize("cubic_type", [CubicType.PR, CubicType.SRK])
@pytest.mark.parametrize("include_formation", [False, True])
def test_internal_energy_identity(cubic_type, include_formation):
    config = deepcopy(BT_PR.configuration)
    config["include_enthalpy_of_formation"] = include_formation
    for phase in config["phases"].values():
        phase["equation_of_state_options"]["type"] = cubic_type
    config["parameter_data"][cubic_type.name + "_kappa"] = config["parameter_data"].pop(
        "PR_kappa"
    )

    m = ConcreteModel()
    m.params = GenericParameterBlock(**config)
    m.props = m.params.build_state_block([1], defined_state=True)
    b = m.props[1]
    b.temperature.set_value(350)
    b.pressure.set_value(101325)

    b.mole_frac_phase_comp[:, :].set_value(0.5)

    def total_energy(p, j, dn):
        # Perturb one species in an initially equimolar, one-mole mixture.
        for i in b.component_list:
            n = 0.5 + dn if i == j else 0.5
            b.mole_frac_phase_comp[p, i].set_value(n / (1 + dn))
        return (1 + dn) * value(b.enth_mol_phase[p] - b.pressure / b.dens_mol_phase[p])

    for p in b.phase_list:
        u = value(b.energy_internal_mol_phase[p])
        pv = value(b.pressure / b.dens_mol_phase[p])
        assert value(b.enth_mol_phase[p]) - u == pytest.approx(pv)
        assert pv == pytest.approx(
            value(b.compress_fact_phase[p] * const.gas_constant * b.temperature)
        )
        assert value(
            sum(
                b.mole_frac_phase_comp[p, j] * b.energy_internal_mol_phase_comp[p, j]
                for j in b.component_list
            )
        ) == pytest.approx(u)

        dn = 1e-4
        for j in b.component_list:
            partial = value(b.energy_internal_mol_phase_comp[p, j])
            derivative = (total_energy(p, j, dn) - total_energy(p, j, -dn)) / (2 * dn)
            b.mole_frac_phase_comp[:, :].set_value(0.5)
            assert partial == pytest.approx(derivative, rel=1e-7)


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_energy_internal_mol_phase_comp(m):
    for p in m.params.phase_list:
        for j in m.params.component_list:
            assert str(Cubic.energy_internal_mol_phase_comp(m.props[1], p, j)) == str(
                m.props[1].enth_mol_phase_comp[p, j]
                - m.props[1].pressure * m.props[1].vol_mol_phase_comp[p, j]
            )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_enth_mol_phase(m):
    assert pytest.approx(value(Cubic.enth_mol_phase(m.props[1], "Vap")), rel=1e-5) == Hv
    assert pytest.approx(value(Cubic.enth_mol_phase(m.props[1], "Liq")), rel=1e-5) == Hl


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_enth_mol_phase_comp(m):
    enth = {
        ("Liq", "a"): -23.8270,
        ("Vap", "a"): 345.7288,
        ("Liq", "b"): -407.3709,
        ("Vap", "b"): -385.7457,
        ("Liq", "c"): -757.0346,
        ("Vap", "c"): -1052.4697,
    }
    for j in m.params.component_list:
        assert pytest.approx(enth["Liq", j], rel=1e-5) == value(
            Cubic.enth_mol_phase_comp(m.props[1], "Liq", j)
        )
        assert pytest.approx(enth["Vap", j], rel=1e-5) == value(
            Cubic.enth_mol_phase_comp(m.props[1], "Vap", j)
        )

    assert pytest.approx(Hl, rel=1e-5) == value(
        sum(
            Cubic.enth_mol_phase_comp(m.props[1], "Liq", j)
            * m.props[1].mole_frac_phase_comp["Liq", j]
            for j in m.params.component_list
        )
    )
    assert pytest.approx(Hv, rel=1e-5) == value(
        sum(
            Cubic.enth_mol_phase_comp(m.props[1], "Vap", j)
            * m.props[1].mole_frac_phase_comp["Vap", j]
            for j in m.params.component_list
        )
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_entr_mol_phase(m):
    assert (
        pytest.approx(value(Cubic.entr_mol_phase(m.props[1], "Vap")), rel=1e-5)
        == 46.58858
    )
    assert (
        pytest.approx(value(Cubic.entr_mol_phase(m.props[1], "Liq")), rel=1e-5)
        == 48.62807
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_entr_mol_phase_comp(m):
    entr = {
        ("Liq", "a"): 45.8181,
        ("Vap", "a"): 61.5670,
        ("Liq", "b"): 50.7494,
        ("Vap", "b"): 54.1797,
        ("Liq", "c"): 59.1236,
        ("Vap", "c"): 42.2799,
    }
    for j in m.params.component_list:
        assert pytest.approx(entr[("Liq", j)], rel=1e-5) == value(
            Cubic.entr_mol_phase_comp(m.props[1], "Liq", j)
        )
        assert pytest.approx(entr[("Vap", j)], rel=1e-5) == value(
            Cubic.entr_mol_phase_comp(m.props[1], "Vap", j)
        )

    # With real partial molar quantities implemented, we should have that
    # the sum weighted by mole fraction is equal to the molar entropy
    assert pytest.approx(
        value(Cubic.entr_mol_phase(m.props[1], "Liq")), rel=1e-5
    ) == value(
        sum(
            Cubic.entr_mol_phase_comp(m.props[1], "Liq", j)
            * m.props[1].mole_frac_phase_comp["Liq", j]
            for j in m.params.component_list
        )
    )
    assert pytest.approx(
        value(Cubic.entr_mol_phase(m.props[1], "Vap")), rel=1e-5
    ) == value(
        sum(
            Cubic.entr_mol_phase_comp(m.props[1], "Vap", j)
            * m.props[1].mole_frac_phase_comp["Vap", j]
            for j in m.params.component_list
        )
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.component
def test_fug_phase_comp(m):
    for p in m.params.phase_list:
        for j in m.params.component_list:
            assert str(Cubic.fug_phase_comp(m.props[1], p, j)) == str(
                m.props[1].mole_frac_phase_comp[p, j]
                * m.props[1].pressure
                * m.props[1].fug_coeff_phase_comp[p, j]
            )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.component
def test_fug_phase_comp_eq(m):
    for p in m.params.phase_list:
        for j in m.params.component_list:
            assert str(
                Cubic.fug_phase_comp_eq(m.props[1], p, j, ("Vap", "Liq"))
            ) == str(
                m.props[1].mole_frac_phase_comp[p, j]
                * m.props[1].pressure
                * Cubic.fug_coeff_phase_comp_eq(m.props[1], p, j, ("Vap", "Liq"))
            )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_fug_coeff_phase_comp_Liq(m):
    assert pytest.approx(1.01213, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp(m.props[1], "Liq", "a")
    )
    assert pytest.approx(0.95919, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp(m.props[1], "Liq", "b")
    )
    assert pytest.approx(0.91356, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp(m.props[1], "Liq", "c")
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_fug_coeff_phase_comp_Vap(m):
    assert pytest.approx(1.05952, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp(m.props[1], "Vap", "a")
    )
    assert pytest.approx(0.96070, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp(m.props[1], "Vap", "b")
    )
    assert pytest.approx(0.87903, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp(m.props[1], "Vap", "c")
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_fug_coeff_phase_comp_eq_Liq(m):
    assert pytest.approx(1.22431, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp_eq(m.props[1], "Liq", "a", ("Vap", "Liq"))
    )
    assert pytest.approx(0.0049604, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp_eq(m.props[1], "Liq", "b", ("Vap", "Liq"))
    )
    assert pytest.approx(3.19128e-05, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp_eq(m.props[1], "Liq", "c", ("Vap", "Liq"))
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_fug_coeff_phase_comp_eq_Vap(m):
    assert pytest.approx(86.9140, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp_eq(m.props[1], "Vap", "a", ("Vap", "Liq"))
    )
    assert pytest.approx(0.0049878, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp_eq(m.props[1], "Vap", "b", ("Vap", "Liq"))
    )
    assert pytest.approx(6.49776e-07, rel=1e-5) == value(
        Cubic.fug_coeff_phase_comp_eq(m.props[1], "Vap", "c", ("Vap", "Liq"))
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_gibbs_mol_phase(m):
    for p in m.params.phase_list:
        assert str(Cubic.gibbs_mol_phase(m.props[1], p)) == str(
            m.props[1].enth_mol_phase[p]
            - m.props[1].entr_mol_phase[p] * m.props[1].temperature
        )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_gibbs_mol_phase_comp(m):
    for p in m.params.phase_list:
        for j in m.params.component_list:
            assert pytest.approx(
                value(Cubic.gibbs_mol_phase_comp(m.props[1], p, j)), rel=1e-5
            ) == value(
                Cubic.enth_mol_phase_comp(m.props[1], p, j)
                - Cubic.entr_mol_phase_comp(m.props[1], p, j) * m.props[1].temperature
            )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_vol_mol_phase(m):
    assert value(Cubic.vol_mol_phase(m.props[1], "Vap")) == pytest.approx(
        1 / 44.800, rel=1e-3
    )
    assert value(Cubic.vol_mol_phase(m.props[1], "Liq")) == pytest.approx(
        1 / 41.157, rel=1e-3
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_vol_mol_phase_comp(m):
    vol = {
        ("Liq", "a"): 0.0249368,
        ("Vap", "a"): 0.0262974,
        ("Liq", "b"): 0.0236340,
        ("Vap", "b"): 0.0237075,
        ("Liq", "c"): 0.0224518,
        ("Vap", "c"): 0.0213573,
    }
    for j in m.params.component_list:
        assert pytest.approx(vol[("Liq", j)], rel=1e-5) == value(
            Cubic.vol_mol_phase_comp(m.props[1], "Liq", j)
        )
        assert pytest.approx(vol[("Vap", j)], rel=1e-5) == value(
            Cubic.vol_mol_phase_comp(m.props[1], "Vap", j)
        )

    # With real partial molar quantities implemented, we should have that
    # the sum weighted by mole fraction is equal to the molar volume
    assert pytest.approx(
        value(Cubic.vol_mol_phase(m.props[1], "Liq")), rel=1e-5
    ) == value(
        sum(
            Cubic.vol_mol_phase_comp(m.props[1], "Liq", j)
            * m.props[1].mole_frac_phase_comp["Liq", j]
            for j in m.params.component_list
        )
    )
    assert pytest.approx(
        value(Cubic.vol_mol_phase(m.props[1], "Vap")), rel=1e-5
    ) == value(
        sum(
            Cubic.vol_mol_phase_comp(m.props[1], "Vap", j)
            * m.props[1].mole_frac_phase_comp["Vap", j]
            for j in m.params.component_list
        )
    )


@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
@pytest.mark.unit
def test_calculate_equilibrium_cubic_coefficients(m):
    b, c, d = calculate_equilibrium_cubic_coefficients(
        m.props[1], "PR", CubicType.PR, "Vap", "Liq", "Liq"
    )

    A_eq = m.props[1]._PR_A_eq["Vap", "Liq", "Liq"]
    B_eq = m.props[1]._PR_B_eq["Vap", "Liq", "Liq"]
    EoS_u = EoS_param[CubicType.PR]["u"]
    EoS_w = EoS_param[CubicType.PR]["w"]

    assert str(b) == str(-(1 + B_eq - EoS_u * B_eq))
    assert str(c) == str(A_eq - EoS_u * B_eq - EoS_u * B_eq**2 + EoS_w * B_eq**2)
    assert str(d) == str(-(A_eq * B_eq + EoS_w * B_eq**2 + EoS_w * B_eq**3))


class TestCEOSCriticalProps:
    @pytest.fixture(scope="class")
    def model(self):
        m = ConcreteModel()

        # Dummy params block
        m.params = GenericParameterBlock(
            components={
                "a": {
                    "parameter_data": {
                        "omega": 0.1,
                        "compress_fact_crit": 1,
                        "dens_mol_crit": 1,
                        "pressure_crit": 1e5,
                        "temperature_crit": 100,
                    }
                },
                "b": {
                    "parameter_data": {
                        "omega": 0.2,
                        "compress_fact_crit": 1,
                        "dens_mol_crit": 1,
                        "pressure_crit": 2e5,
                        "temperature_crit": 200,
                    }
                },
                "c": {
                    "parameter_data": {
                        "omega": 0.3,
                        "compress_fact_crit": 1,
                        "dens_mol_crit": 1,
                        "pressure_crit": 3e5,
                        "temperature_crit": 300,
                    }
                },
            },
            phases={
                "Liq": {
                    "type": LiquidPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR},
                },
            },
            base_units={
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.kg,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            },
            state_definition=FTPx,
            pressure_ref=100000.0,
            temperature_ref=300,
            parameter_data={
                "PR_kappa": {
                    ("a", "a"): 0.0,
                    ("a", "b"): 0.0,
                    ("a", "c"): 0.0,
                    ("b", "a"): 0.0,
                    ("b", "b"): 0.0,
                    ("b", "c"): 0.0,
                    ("c", "a"): 0.0,
                    ("c", "b"): 0.0,
                    ("c", "c"): 0.0,
                },
            },
        )

        m.props = m.params.build_state_block(
            [1], defined_state=True, parameters=m.params
        )

        # Fix state variables
        m.props[1].flow_mol.fix(1)
        m.props[1].pressure.fix(1e5)
        m.props[1].temperature.fix(300)

        m.props[1].mole_frac_comp["a"].fix(0.4)
        m.props[1].mole_frac_comp["b"].fix(0.6)
        m.props[1].mole_frac_comp["c"].fix(1e-8)

        # Build critical properties
        m.props[1]._critical_props()

        return m

    @pytest.mark.unit
    def test_build_critical_props(self, model):
        assert isinstance(model.props[1].a_crit, Expression)
        assert isinstance(model.props[1].am_crit, Expression)
        assert isinstance(model.props[1].bm_crit, Expression)

        base_units = model.params.get_metadata().default_units

        assert str(model.props[1].a_crit["a"].expr) == str(
            0.45724
            * (
                (
                    pyunits.convert(
                        const.gas_constant, to_units=base_units.GAS_CONSTANT
                    )
                    * model.params.a.temperature_crit
                )
                ** 2
                / model.params.a.pressure_crit
            )
            * (
                1
                + model.props[1].PR_fw["a"]
                * (
                    1
                    - sqrt(
                        model.props[1].temperature_crit
                        / model.params.a.temperature_crit
                    )
                )
            )
            ** 2
        )
        assert str(model.props[1].a_crit["b"].expr) == str(
            0.45724
            * (
                (
                    pyunits.convert(
                        const.gas_constant, to_units=base_units.GAS_CONSTANT
                    )
                    * model.params.b.temperature_crit
                )
                ** 2
                / model.params.b.pressure_crit
            )
            * (
                1
                + model.props[1].PR_fw["b"]
                * (
                    1
                    - sqrt(
                        model.props[1].temperature_crit
                        / model.params.b.temperature_crit
                    )
                )
            )
            ** 2
        )
        assert str(model.props[1].a_crit["c"].expr) == str(
            0.45724
            * (
                (
                    pyunits.convert(
                        const.gas_constant, to_units=base_units.GAS_CONSTANT
                    )
                    * model.params.c.temperature_crit
                )
                ** 2
                / model.params.c.pressure_crit
            )
            * (
                1
                + model.props[1].PR_fw["c"]
                * (
                    1
                    - sqrt(
                        model.props[1].temperature_crit
                        / model.params.c.temperature_crit
                    )
                )
            )
            ** 2
        )

        assert str(model.props[1].am_crit.expr) == str(
            (
                model.props[1].mole_frac_comp["a"]
                * model.props[1].mole_frac_comp["a"]
                * sqrt(model.props[1].a_crit["a"] * model.props[1].a_crit["a"])
                * (1 - model.params.PR_kappa["a", "a"])
            )
            + (
                model.props[1].mole_frac_comp["a"]
                * model.props[1].mole_frac_comp["b"]
                * sqrt(model.props[1].a_crit["a"] * model.props[1].a_crit["b"])
                * (1 - model.params.PR_kappa["a", "b"])
            )
            + (
                model.props[1].mole_frac_comp["a"]
                * model.props[1].mole_frac_comp["c"]
                * sqrt(model.props[1].a_crit["a"] * model.props[1].a_crit["c"])
                * (1 - model.params.PR_kappa["a", "c"])
            )
            + (
                model.props[1].mole_frac_comp["b"]
                * model.props[1].mole_frac_comp["a"]
                * sqrt(model.props[1].a_crit["b"] * model.props[1].a_crit["a"])
                * (1 - model.params.PR_kappa["b", "a"])
            )
            + (
                model.props[1].mole_frac_comp["b"]
                * model.props[1].mole_frac_comp["b"]
                * sqrt(model.props[1].a_crit["b"] * model.props[1].a_crit["b"])
                * (1 - model.params.PR_kappa["b", "b"])
            )
            + (
                model.props[1].mole_frac_comp["b"]
                * model.props[1].mole_frac_comp["c"]
                * sqrt(model.props[1].a_crit["b"] * model.props[1].a_crit["c"])
                * (1 - model.params.PR_kappa["b", "c"])
            )
            + (
                model.props[1].mole_frac_comp["c"]
                * model.props[1].mole_frac_comp["a"]
                * sqrt(model.props[1].a_crit["c"] * model.props[1].a_crit["a"])
                * (1 - model.params.PR_kappa["c", "a"])
            )
            + (
                model.props[1].mole_frac_comp["c"]
                * model.props[1].mole_frac_comp["b"]
                * sqrt(model.props[1].a_crit["c"] * model.props[1].a_crit["b"])
                * (1 - model.params.PR_kappa["c", "b"])
            )
            + (
                model.props[1].mole_frac_comp["c"]
                * model.props[1].mole_frac_comp["c"]
                * sqrt(model.props[1].a_crit["c"] * model.props[1].a_crit["c"])
                * (1 - model.params.PR_kappa["c", "c"])
            )
        )

        assert str(model.props[1].bm_crit.expr) == str(
            model.props[1].mole_frac_comp["a"] * model.props[1].PR_b["a"]
            + model.props[1].mole_frac_comp["b"] * model.props[1].PR_b["b"]
            + model.props[1].mole_frac_comp["c"] * model.props[1].PR_b["c"]
        )

        assert isinstance(model.props[1].A_crit, Constraint)
        assert isinstance(model.props[1].B_crit, Constraint)

        assert str(model.props[1].A_crit.expr) == str(
            0.45724
            * (
                pyunits.convert(const.gas_constant, to_units=base_units.GAS_CONSTANT)
                * model.props[1].temperature_crit
            )
            ** 2
            == model.props[1].am_crit * model.props[1].pressure_crit
        )

        assert str(model.props[1].B_crit.expr) == str(
            0.07780
            * pyunits.convert(const.gas_constant, to_units=base_units.GAS_CONSTANT)
            * model.props[1].temperature_crit
            == model.props[1].bm_crit * model.props[1].pressure_crit
        )

        assert_units_consistent(model)

        # Check list_critical_property_constraint_names
        con_list = Cubic.list_critical_property_constraint_names()

        assert con_list == [
            "dens_mol_crit_eq",
            "compress_fact_crit_eq",
            "A_crit",
            "B_crit",
        ]

        # Check that names match constraints that were built
        for c in con_list:
            assert isinstance(getattr(model.props[1], c), Constraint)

    @pytest.mark.component
    @pytest.mark.solver
    def test_initialize_with_critical_props(self, model):
        initializer = ModularPropertiesInitializer()

        status = initializer.initialize(model.props)

        assert status == InitializationStatus.Ok

        # Confirm results
        assert value(model.props[1].compress_fact_crit) == pytest.approx(
            0.321379, rel=1e-5
        )
        assert value(model.props[1].pressure_crit) == pytest.approx(1.58138e5, rel=1e-5)
        assert value(model.props[1].temperature_crit) == pytest.approx(
            158.138, rel=1e-5
        )
        assert value(model.props[1].dens_mol_crit) == pytest.approx(374.238, rel=1e-5)

    @pytest.mark.component
    @pytest.mark.solver
    def test_solve_critical_props(self, model):
        # Solve model
        solver = get_solver("ipopt_v2")
        res = solver.solve(model, tee=True)
        assert_optimal_termination(res)

        # Confirm results
        assert value(model.props[1].compress_fact_crit) == pytest.approx(
            0.321379, rel=1e-5
        )
        assert value(model.props[1].pressure_crit) == pytest.approx(1.58138e5, rel=1e-5)
        assert value(model.props[1].temperature_crit) == pytest.approx(
            158.138, rel=1e-5
        )
        assert value(model.props[1].dens_mol_crit) == pytest.approx(374.238, rel=1e-5)
