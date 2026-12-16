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
"""Check the internal energy reference by filling a rigid adiabatic tank."""

import pytest

from pyomo.environ import (
    ConcreteModel,
    TransformationFactory,
    assert_optimal_termination,
    units as pyunits,
    value,
)
from pyomo.util.check_units import assert_units_consistent

from idaes.core import Component, ControlVolume0DBlock, FlowsheetBlock
from idaes.core.solvers import get_solver
from idaes.core.util.constants import Constants as const
from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock,
)
from idaes.models.properties.modular_properties.examples import BT_ideal
from idaes.models.properties.modular_properties.pure import Constant


def _fill_tank(component, include_formation):
    config = BT_ideal.configuration
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=True, time_set=[0, 100], time_units=pyunits.s)
    m.fs.params = GenericParameterBlock(
        components={"gas": component},
        phases={"Vap": config["phases"]["Vap"]},
        base_units=config["base_units"],
        state_definition=config["state_definition"],
        state_bounds=config["state_bounds"],
        pressure_ref=1e5,
        temperature_ref=300,
        include_enthalpy_of_formation=include_formation,
    )
    tank = m.fs.tank = ControlVolume0DBlock(property_package=m.fs.params)
    tank.add_geometry()
    tank.add_state_blocks(has_phase_equilibrium=False)
    tank.add_material_balances()
    tank.add_energy_balances()
    assert_units_consistent(m)
    TransformationFactory("dae.finite_difference").apply_to(
        m, wrt=m.fs.time, nfe=5, scheme="BACKWARD"
    )

    tank.volume.fix(1)
    for t in m.fs.time:
        inlet = tank.properties_in[t]
        inlet.flow_mol.fix(1)
        inlet.mole_frac_comp["gas"].fix(1)
        inlet.temperature.fix(300)
        inlet.pressure.fix(5e5)
        tank.properties_out[t].flow_mol.fix(0)
    tank.properties_out[0].temperature.fix(300)
    tank.properties_out[0].pressure.fix(1e5)

    assert_optimal_termination(get_solver().solve(m))
    for t in m.fs.time:
        assert value(tank.material_balances[t, "gas"].body) == pytest.approx(
            0, abs=1e-7
        )
        assert value(tank.enthalpy_balances[t].body) == pytest.approx(0, abs=1e-6)
    return tank.properties_out


@pytest.mark.component
def test_benzene_fill():
    states = _fill_tank(BT_ideal.configuration["components"]["benzene"], False)
    # Integrating Cp from 300 K gives Nf * (integral Cp dT - R Tf) = -N0 R T0.
    assert value(states[100].temperature) == pytest.approx(322.763111)
    assert value(states[100].pressure) == pytest.approx(375947.886)


@pytest.mark.component
@pytest.mark.parametrize("elemental_composition", [{"C": 2, "H": 6}, None])
def test_constant_cp_fill(elemental_composition):
    cp = 50
    component = {
        "type": Component,
        "elemental_composition": elemental_composition,
        "enth_mol_ig_comp": Constant,
        "parameter_data": {
            "cp_mol_ig_comp_coeff": (cp, pyunits.J / pyunits.mol / pyunits.K),
            "enth_mol_form_ig_comp_ref": (-84000, pyunits.J / pyunits.mol),
        },
    }
    with_formation = _fill_tank(component, True)
    without_formation = _fill_tank(component, False)
    R = value(const.gas_constant)
    cv = cp - R
    n0 = 1e5 / (R * 300)
    # The feed adds one mole per second with constant enthalpy, so backward
    # differences integrate both extensive balances exactly at each time point.
    for t in with_formation:
        temperature = (n0 * cv * 300 + t * cp * 300) / ((n0 + t) * cv)
        pressure = (n0 + t) * R * temperature
        for states in (with_formation, without_formation):
            assert value(states[t].temperature) == pytest.approx(temperature, rel=1e-8)
            assert value(states[t].pressure) == pytest.approx(pressure, rel=1e-8)
