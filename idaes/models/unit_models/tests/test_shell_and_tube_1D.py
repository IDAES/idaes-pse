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
Tests for Shell and Tube 1D unit model.

Author: Jaffer Ghouse
"""

from math import pi

import pytest

from pyomo.environ import (
    check_optimal_termination,
    ConcreteModel,
    value,
    units as pyunits,
)
from pyomo.common.config import ConfigBlock
from pyomo.util.calc_var_value import calculate_variable_from_constraint
from pyomo.util.check_units import assert_units_consistent, assert_units_equivalent

import idaes
from idaes.core import (
    FlowsheetBlock,
    MaterialBalanceType,
    EnergyBalanceType,
    MomentumBalanceType,
    useDefault,
)
from idaes.models.unit_models.shell_and_tube_1d import (
    ShellAndTube1D as HX1D,
    ShellAndTubeInitializer,
)
from idaes.models.unit_models.heat_exchanger import HeatExchangerFlowPattern

from idaes.models.properties.modular_properties.base.generic_property import (
    GenericParameterBlock,
)
from idaes.models.properties.modular_properties.examples.BT_PR import configuration
from idaes.models.properties.modular_properties.examples.BT_ideal import (
    configuration as ideal_configuration,
)
from idaes.models.properties.activity_coeff_models.BTX_activity_coeff_VLE import (
    BTXParameterBlock,
)
from idaes.models.properties import iapws95
from idaes.core.initialization import (
    BlockTriangularizationInitializer,
    InitializationStatus,
)
from idaes.core.util.exceptions import ConfigurationError, InitializationError
from idaes.core.util.model_statistics import (
    degrees_of_freedom,
    number_variables,
    number_total_constraints,
    number_unused_variables,
)
from idaes.core.util.testing import PhysicalParameterTestBlock, initialization_tester
from idaes.core.util import scaling as iscale
from idaes.core.solvers import get_solver
from idaes.core.util import DiagnosticsToolbox

# Imports to assemble BT-PR with different units
from idaes.core import LiquidPhase, VaporPhase, Component
from idaes.models.properties.modular_properties.state_definitions import FTPx
from idaes.models.properties.modular_properties.eos.ceos import Cubic, CubicType
from idaes.models.properties.modular_properties.phase_equil import SmoothVLE
from idaes.models.properties.modular_properties.phase_equil.bubble_dew import (
    LogBubbleDew,
)
from idaes.models.properties.modular_properties.phase_equil.forms import log_fugacity
import idaes.models.properties.modular_properties.pure.RPP4 as RPP
from idaes.models.properties.modular_properties.eos.ceos import cubic_roots_available

# -----------------------------------------------------------------------------
# Get default solver for testing
solver = get_solver("ipopt_v2")


# -----------------------------------------------------------------------------
@pytest.mark.unit
@pytest.mark.parametrize("shell_is_hot", [True, False])
@pytest.mark.parametrize("h_hot, h_cold", [(2000, 51000), (51000, 2000)])
def test_film_conductance(shell_is_hot, h_hot, h_cold):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = BTXParameterBlock(valid_phase="Liq")
    unit = m.fs.unit = HX1D(
        shell_is_hot=shell_is_hot,
        finite_elements=2,
        hot_side={"property_package": m.fs.properties},
        cold_side={"property_package": m.fs.properties},
    )
    unit.tube_outer_diameter.fix(0.01167)
    unit.tube_inner_diameter.fix(0.01067)
    unit.number_of_tubes.fix(10)
    unit.hot_side_heat_transfer_coefficient.fix(h_hot)
    unit.cold_side_heat_transfer_coefficient.fix(h_cold)
    unit.hot_side.properties[0, 0].temperature.fix(365)
    unit.cold_side.properties[0, 0].temperature.fix(300)

    # The two film resistances are in series on their respective wetted surfaces.
    d_hot, d_cold = (0.01167, 0.01067) if shell_is_hot else (0.01067, 0.01167)
    conductance = 10 * pi / (1 / (h_hot * d_hot) + 1 / (h_cold * d_cold))
    duty = conductance * (365 - 300)
    unit.temperature_wall[0, 0].set_value(365 - duty / (10 * pi * h_hot * d_hot))
    calculate_variable_from_constraint(
        unit.hot_side.heat[0, 0], unit.hot_side_heat_transfer_eq[0, 0]
    )
    calculate_variable_from_constraint(
        unit.cold_side.heat[0, 0], unit.cold_side_heat_transfer_eq[0, 0]
    )
    assert value(unit.hot_side.heat[0, 0]) == pytest.approx(-duty)
    assert value(unit.cold_side.heat[0, 0]) == pytest.approx(duty)


def _build_mixed_units_model(shell_is_hot):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.hot_properties = BTXParameterBlock(valid_phase="Liq")
    config = dict(ideal_configuration)
    config["base_units"] = dict(config["base_units"], length=pyunits.cm)
    m.fs.cold_properties = GenericParameterBlock(**config)
    m.fs.unit = HX1D(
        shell_is_hot=shell_is_hot,
        finite_elements=2,
        hot_side={"property_package": m.fs.hot_properties},
        cold_side={"property_package": m.fs.cold_properties},
    )
    return m


@pytest.mark.unit
@pytest.mark.parametrize("shell_is_hot", [True, False])
def test_cross_section_units(shell_is_hot):
    m = _build_mixed_units_model(shell_is_hot)
    unit = m.fs.unit
    unit.shell_diameter.fix(1)
    unit.tube_outer_diameter.fix(0.04)
    unit.tube_inner_diameter.fix(0.03)
    unit.number_of_tubes.fix(10)
    assert_units_consistent(unit)
    calculate_variable_from_constraint(unit.Shell.area, unit.shell_side_xsec_area_calc)
    calculate_variable_from_constraint(unit.Tube.area, unit.tube_side_xsec_area_calc)
    assert value(
        pyunits.convert(unit.Shell.area, to_units=pyunits.m**2)
    ) == pytest.approx(pi / 4 * (1 - 10 * 0.04**2))
    assert value(
        pyunits.convert(unit.Tube.area, to_units=pyunits.m**2)
    ) == pytest.approx(pi / 4 * 10 * 0.03**2)


@pytest.mark.unit
def test_shared_length():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False, time_set=[0, 1, 2])
    m.fs.properties = BTXParameterBlock(valid_phase="Liq")
    unit = m.fs.unit = HX1D(
        finite_elements=2,
        hot_side={"property_package": m.fs.properties},
        cold_side={"property_package": m.fs.properties},
    )
    unit.length.fix(4.85)
    unit.shell_diameter.fix(1.04)
    unit.tube_outer_diameter.fix(0.01167)
    unit.tube_inner_diameter.fix(0.01067)
    unit.number_of_tubes.fix(10)
    unit.hot_side_heat_transfer_coefficient.fix(2000)
    unit.cold_side_heat_transfer_coefficient.fix(51000)
    for port, flow, temperature in (
        (unit.hot_side_inlet, 5, 365),
        (unit.cold_side_inlet, 10, 300),
    ):
        port.flow_mol.fix(flow)
        port.temperature.fix(temperature)
        port.pressure.fix(101325)
        port.mole_frac_comp.fix(0.5)

    assert len(unit.length_equality) == 1
    assert not unit.length_equality.is_indexed()
    assert degrees_of_freedom(m) == 0


@pytest.mark.unit
@pytest.mark.parametrize("shell_is_hot", [True, False])
@pytest.mark.parametrize("overwrite", [True, False])
def test_scaling(shell_is_hot, overwrite):
    m = _build_mixed_units_model(shell_is_hot)
    unit = m.fs.unit
    state_scaler = m.fs.cold_properties.default_state_scaler_class()
    state_scaler.default_scaling_factors["flow_mol_phase"] = 1
    m.fs.cold_properties.default_state_scaler_object = state_scaler
    scaler = unit.default_scaler(overwrite=overwrite)
    scaler.default_scaling_factors.update(
        length=0.2,
        shell_diameter=1,
        tube_outer_diameter=25,
        tube_inner_diameter=50,
        number_of_tubes=0.1,
        hot_side_heat_transfer_coefficient=1 / 2000,
        cold_side_heat_transfer_coefficient=1 / 51000,
    )
    scaler.set_variable_scaling_factor(unit.Tube.area, 123)
    scaler.set_constraint_scaling_factor(unit.cold_side_heat_transfer_eq[0, 0], 456)
    scaler.scale_model(unit)

    get_factor = scaler.get_scaling_factor
    assert get_factor(unit.length) == 0.2
    assert get_factor(unit.cold_side.length) == pytest.approx(0.002)
    assert get_factor(unit.length_equality) == 0.2
    assert get_factor(unit.shell_diameter) == 1
    assert get_factor(unit.tube_outer_diameter) == 25
    assert get_factor(unit.tube_inner_diameter) == 50
    assert get_factor(unit.number_of_tubes) == 0.1
    # The cold side uses square centimetres.
    shell_factor = 4 / pi
    tube_factor = 4 / (pi * 10 * 0.02**2)
    if shell_is_hot:
        tube_factor /= 1e4
    else:
        shell_factor /= 1e4
    if not overwrite:
        tube_factor = 123
    assert get_factor(unit.Shell.area) == pytest.approx(shell_factor)
    assert get_factor(unit.Tube.area) == pytest.approx(tube_factor)
    assert get_factor(unit.shell_side_xsec_area_calc) == pytest.approx(shell_factor)
    assert get_factor(unit.tube_side_xsec_area_calc) == pytest.approx(tube_factor)
    for side in (unit.hot_side, unit.cold_side):
        assert get_factor(side.heat[0, 0]) is not None
        assert get_factor(side.enthalpy_balances[0, 1]) is not None
    for idx, heat in unit.hot_side.heat.items():
        assert get_factor(unit.temperature_wall[idx]) == 1e-2
        assert get_factor(unit.hot_side_heat_transfer_coefficient[idx]) == 1 / 2000
        assert get_factor(unit.cold_side_heat_transfer_coefficient[idx]) == 1 / 51000
        heat_factor = get_factor(heat)
        assert heat_factor is not None
        assert get_factor(unit.hot_side_heat_transfer_eq[idx]) == heat_factor
        assert get_factor(unit.heat_conservation[idx]) == heat_factor
        expected = 456 if idx == (0, 0) and not overwrite else heat_factor
        assert get_factor(unit.cold_side_heat_transfer_eq[idx]) == expected


@pytest.mark.unit
@pytest.mark.parametrize(
    "shell_d_sf, n_tubes_sf, tube_od_sf, tube_id_sf",
    [
        (1, 1e-4, 100, 100),
        (1, 1e-2, 10, 20),
    ],
)
def test_scaling_order_of_magnitude_shell_area(
    shell_d_sf, n_tubes_sf, tube_od_sf, tube_id_sf
):
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = BTXParameterBlock(valid_phase="Liq")
    unit = m.fs.unit = HX1D(
        finite_elements=2,
        hot_side={"property_package": m.fs.properties},
        cold_side={"property_package": m.fs.properties},
    )
    scaler = unit.default_scaler()
    scaler.default_scaling_factors.update(
        length=0.2,
        shell_diameter=shell_d_sf,
        number_of_tubes=n_tubes_sf,
        tube_outer_diameter=tube_od_sf,
        tube_inner_diameter=tube_id_sf,
    )
    scaler.scale_model(unit)

    expected_shell = 4 * shell_d_sf**2 / pi
    assert scaler.get_scaling_factor(unit.Shell.area) == pytest.approx(expected_shell)
    assert scaler.get_scaling_factor(unit.shell_side_xsec_area_calc) == pytest.approx(
        expected_shell
    )


@pytest.mark.unit
def test_bad_option():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(KeyError):
        m.fs.unit = HX1D(**{"I'm a bad option": "hot"})


@pytest.mark.unit
def test_bad_option2():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(
        ConfigurationError, match="cold_side_name cannot be 'hot_side'."
    ):
        m.fs.unit = HX1D(cold_side_name="hot_side")


@pytest.mark.unit
def test_bad_option3():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(
        ConfigurationError, match="hot_side_name cannot be 'cold_side'."
    ):
        m.fs.unit = HX1D(hot_side_name="cold_side")


@pytest.mark.unit
def test_bad_option4():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(
        ConfigurationError, match="cold_side_name cannot be 'cold_side'."
    ):
        m.fs.unit = HX1D(cold_side_name="cold_side")


@pytest.mark.unit
def test_bad_option5():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(ConfigurationError, match="hot_side_name cannot be 'hot_side'."):
        m.fs.unit = HX1D(hot_side_name="hot_side")


@pytest.mark.unit
def test_hot_and_cold_names_same():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    with pytest.raises(
        NameError,
        match="HeatExchanger hot and cold side cannot have the same name 'shell'.",
    ):
        m.fs.unit = HX1D(hot_side_name="shell", cold_side_name="shell")


@pytest.mark.unit
def test_hot_side_name_clash():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = PhysicalParameterTestBlock()

    with pytest.raises(
        ValueError,
        match="fs.unit could not assign hot side alias "
        "build as an attribute of that name already "
        "exists.",
    ):
        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            hot_side_name="build",
        )


@pytest.mark.unit
def test_cold_side_name_clash():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = PhysicalParameterTestBlock()

    with pytest.raises(
        ValueError,
        match="fs.unit could not assign cold side alias "
        "build as an attribute of that name already "
        "exists.",
    ):
        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            cold_side_name="build",
        )


@pytest.mark.unit
def test_user_names():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.properties = PhysicalParameterTestBlock()

    m.fs.unit = HX1D(
        hot_side_name="shell",
        cold_side_name="tube",
        shell={"property_package": m.fs.properties},
        tube={"property_package": m.fs.properties},
    )

    assert m.fs.unit.config.hot_side.property_package is m.fs.properties
    assert m.fs.unit.config.cold_side.property_package is m.fs.properties

    assert m.fs.unit.shell is m.fs.unit.hot_side
    assert m.fs.unit.tube is m.fs.unit.cold_side

    assert m.fs.unit.shell_inlet is m.fs.unit.hot_side_inlet
    assert m.fs.unit.tube_inlet is m.fs.unit.cold_side_inlet
    assert m.fs.unit.shell_outlet is m.fs.unit.hot_side_outlet
    assert m.fs.unit.tube_outlet is m.fs.unit.cold_side_outlet


@pytest.mark.unit
def test_config():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = PhysicalParameterTestBlock()

    m.fs.unit = HX1D(
        hot_side={"property_package": m.fs.properties},
        cold_side={"property_package": m.fs.properties},
    )

    # Check unit config arguments
    assert len(m.fs.unit.config) == 10
    assert isinstance(m.fs.unit.config.hot_side, ConfigBlock)
    assert isinstance(m.fs.unit.config.cold_side, ConfigBlock)
    assert m.fs.unit.config.flow_type == HeatExchangerFlowPattern.cocurrent
    assert m.fs.unit.config.finite_elements == 20
    assert m.fs.unit.config.collocation_points == 5

    assert m.fs.unit.config.hot_side_name == "Shell"
    assert m.fs.unit.config.cold_side_name == "Tube"
    assert m.fs.unit.config.shell_is_hot == True

    # Check hot side config arguments
    assert len(m.fs.unit.config.hot_side) == 11
    assert m.fs.unit.config.hot_side.dynamic == useDefault
    assert m.fs.unit.config.hot_side.has_holdup == useDefault
    assert (
        m.fs.unit.config.hot_side.material_balance_type
        == MaterialBalanceType.useDefault
    )
    assert m.fs.unit.config.hot_side.energy_balance_type == EnergyBalanceType.useDefault
    assert (
        m.fs.unit.config.hot_side.momentum_balance_type
        == MomentumBalanceType.pressureTotal
    )
    assert not m.fs.unit.config.hot_side.has_pressure_change
    assert not m.fs.unit.config.hot_side.has_phase_equilibrium
    assert m.fs.unit.config.hot_side.transformation_method == "dae.finite_difference"
    assert m.fs.unit.config.hot_side.transformation_scheme == "BACKWARD"

    # Check cold side config arguments
    assert len(m.fs.unit.config.cold_side) == 11
    assert m.fs.unit.config.cold_side.dynamic == useDefault
    assert m.fs.unit.config.cold_side.has_holdup == useDefault
    assert (
        m.fs.unit.config.cold_side.material_balance_type
        == MaterialBalanceType.useDefault
    )
    assert (
        m.fs.unit.config.cold_side.energy_balance_type == EnergyBalanceType.useDefault
    )
    assert (
        m.fs.unit.config.cold_side.momentum_balance_type
        == MomentumBalanceType.pressureTotal
    )
    assert not m.fs.unit.config.cold_side.has_pressure_change
    assert not m.fs.unit.config.cold_side.has_phase_equilibrium
    assert m.fs.unit.config.cold_side.transformation_method == "dae.finite_difference"
    assert m.fs.unit.config.cold_side.transformation_scheme == "BACKWARD"

    assert m.fs.unit.default_initializer is ShellAndTubeInitializer


@pytest.mark.unit
def test_default_names_shell_is_cold():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = PhysicalParameterTestBlock()

    m.fs.unit = HX1D(
        shell_is_hot=False,
        hot_side={"property_package": m.fs.properties},
        cold_side={"property_package": m.fs.properties},
    )
    # Check unit config arguments
    assert m.fs.unit.config.hot_side_name == "Tube"
    assert m.fs.unit.config.cold_side_name == "Shell"
    assert m.fs.unit.config.shell_is_hot == False


@pytest.mark.unit
def test_config_validation():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = BTXParameterBlock(valid_phase="Liq")

    with pytest.raises(ConfigurationError):
        m.fs.HX_counter_current = HX1D(
            hot_side={
                "property_package": m.fs.properties,
                "transformation_method": "dae.finite_difference",
            },
            cold_side={
                "property_package": m.fs.properties,
                "transformation_method": "dae.collocation",
            },
            flow_type=HeatExchangerFlowPattern.countercurrent,
        )


# -----------------------------------------------------------------------------
class TestBTX_cocurrent(object):
    @pytest.fixture(scope="class")
    def btx(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock(valid_phase="Liq")

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            hot_side_name="Shell",
            cold_side_name="Tube",
            flow_type=HeatExchangerFlowPattern.cocurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)  # mol/s
        m.fs.unit.hot_side_inlet.temperature[0].fix(365)  # K
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(10)  # mol/s
        m.fs.unit.cold_side_inlet.temperature[0].fix(300)  # K
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        iscale.calculate_scaling_factors(m)

        return m

    @pytest.mark.unit
    def test_build(self, btx):
        assert btx.fs.unit.Shell is btx.fs.unit.hot_side
        assert btx.fs.unit.Tube is btx.fs.unit.cold_side

        assert hasattr(btx.fs.unit, "Shell_inlet")
        assert len(btx.fs.unit.Shell_inlet.vars) == 4
        assert hasattr(btx.fs.unit.Shell_inlet, "flow_mol")
        assert hasattr(btx.fs.unit.Shell_inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Shell_inlet, "temperature")
        assert hasattr(btx.fs.unit.Shell_inlet, "pressure")

        assert hasattr(btx.fs.unit, "Tube_inlet")
        assert len(btx.fs.unit.Tube_inlet.vars) == 4
        assert hasattr(btx.fs.unit.Tube_inlet, "flow_mol")
        assert hasattr(btx.fs.unit.Tube_inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Tube_inlet, "temperature")
        assert hasattr(btx.fs.unit.Tube_inlet, "pressure")

        assert hasattr(btx.fs.unit, "hot_side_outlet")
        assert len(btx.fs.unit.Shell_outlet.vars) == 4
        assert hasattr(btx.fs.unit.Shell_outlet, "flow_mol")
        assert hasattr(btx.fs.unit.Shell_outlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Shell_outlet, "temperature")
        assert hasattr(btx.fs.unit.Shell_outlet, "pressure")

        assert hasattr(btx.fs.unit, "Tube_outlet")
        assert len(btx.fs.unit.Tube_outlet.vars) == 4
        assert hasattr(btx.fs.unit.Tube_outlet, "flow_mol")
        assert hasattr(btx.fs.unit.Tube_outlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Tube_outlet, "temperature")
        assert hasattr(btx.fs.unit.Tube_outlet, "pressure")

        assert hasattr(btx.fs.unit, "shell_diameter")
        assert hasattr(btx.fs.unit, "tube_inner_diameter")
        assert hasattr(btx.fs.unit, "tube_outer_diameter")
        assert hasattr(btx.fs.unit, "number_of_tubes")
        assert hasattr(btx.fs.unit, "length")
        assert hasattr(btx.fs.unit, "tube_side_xsec_area_calc")
        assert hasattr(btx.fs.unit, "shell_side_xsec_area_calc")

        assert hasattr(btx.fs.unit, "hot_side_heat_transfer_coefficient")
        assert hasattr(btx.fs.unit, "cold_side_heat_transfer_coefficient")
        assert hasattr(btx.fs.unit, "temperature_wall")
        assert hasattr(btx.fs.unit, "hot_side_heat_transfer_eq")
        assert hasattr(btx.fs.unit, "cold_side_heat_transfer_eq")
        assert hasattr(btx.fs.unit, "heat_conservation")

        assert number_variables(btx) == 869
        assert number_total_constraints(btx) == 804
        assert number_unused_variables(btx) == 8

    @pytest.mark.integration
    def test_structural_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, btx):
        perf_dict = btx.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Length": btx.fs.unit.hot_side.length,
                "Shell Diameter": btx.fs.unit.shell_diameter,
                "Tube Inner Diameter": btx.fs.unit.tube_inner_diameter,
                "Tube Outer Diameter": btx.fs.unit.tube_outer_diameter,
                "Number of Tubes": btx.fs.unit.number_of_tubes,
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, btx):
        stable = btx.fs.unit._get_stream_table_contents()

        expected = {
            "Units": {
                "flow_mol": getattr(pyunits.pint_registry, "mole/second"),
                "mole_frac_comp benzene": getattr(
                    pyunits.pint_registry, "dimensionless"
                ),
                "mole_frac_comp toluene": getattr(
                    pyunits.pint_registry, "dimensionless"
                ),
                "temperature": getattr(pyunits.pint_registry, "kelvin"),
                "pressure": getattr(pyunits.pint_registry, "Pa"),
            },
            "Shell Inlet": {
                "flow_mol": pytest.approx(5.0, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(365, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Shell Outlet": {
                "flow_mol": pytest.approx(1, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(298.15, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Tube Inlet": {
                "flow_mol": pytest.approx(10.0, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(300, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Tube Outlet": {
                "flow_mol": pytest.approx(1, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(298.15, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
        }

        assert stable.to_dict() == expected

    @pytest.mark.component
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    def test_initialize(self, btx):
        initialization_tester(btx)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, btx):
        results = solver.solve(btx)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, btx):
        assert pytest.approx(5, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(322.669, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(10, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(322.463, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, btx):
        assert (
            abs(
                value(
                    btx.fs.unit.hot_side_inlet.flow_mol[0]
                    - btx.fs.unit.hot_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )
        assert (
            abs(
                value(
                    btx.fs.unit.cold_side_inlet.flow_mol[0]
                    - btx.fs.unit.cold_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )

        hot_side = value(
            btx.fs.unit.hot_side_outlet.flow_mol[0]
            * (
                btx.fs.unit.hot_side.properties[0, 0].enth_mol_phase["Liq"]
                - btx.fs.unit.hot_side.properties[0, 1].enth_mol_phase["Liq"]
            )
        )
        cold_side = value(
            btx.fs.unit.cold_side_outlet.flow_mol[0]
            * (
                btx.fs.unit.cold_side.properties[0, 1].enth_mol_phase["Liq"]
                - btx.fs.unit.cold_side.properties[0, 0].enth_mol_phase["Liq"]
            )
        )
        assert abs(hot_side - cold_side) <= 1e-6

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_numerical_warnings()


# -----------------------------------------------------------------------------
class TestBTX_countercurrent(object):
    @pytest.fixture(scope="class")
    def btx(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock(valid_phase="Liq")

        m.fs.unit = HX1D(
            shell_is_hot=False,
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            flow_type=HeatExchangerFlowPattern.countercurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)  # mol/s
        m.fs.unit.hot_side_inlet.temperature[0].fix(365)  # K
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(10)  # mol/s
        m.fs.unit.cold_side_inlet.temperature[0].fix(300)  # K
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        iscale.calculate_scaling_factors(m.fs.unit)

        return m

    @pytest.mark.unit
    def test_build(self, btx):
        assert btx.fs.unit.Shell is btx.fs.unit.cold_side
        assert btx.fs.unit.Tube is btx.fs.unit.hot_side

        assert hasattr(btx.fs.unit, "Shell_inlet")
        assert len(btx.fs.unit.Shell_inlet.vars) == 4
        assert hasattr(btx.fs.unit.Shell_inlet, "flow_mol")
        assert hasattr(btx.fs.unit.Shell_inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Shell_inlet, "temperature")
        assert hasattr(btx.fs.unit.Shell_inlet, "pressure")

        assert hasattr(btx.fs.unit, "Tube_inlet")
        assert len(btx.fs.unit.Tube_inlet.vars) == 4
        assert hasattr(btx.fs.unit.Tube_inlet, "flow_mol")
        assert hasattr(btx.fs.unit.Tube_inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Tube_inlet, "temperature")
        assert hasattr(btx.fs.unit.Tube_inlet, "pressure")

        assert hasattr(btx.fs.unit, "Shell_outlet")
        assert len(btx.fs.unit.Shell_outlet.vars) == 4
        assert hasattr(btx.fs.unit.Shell_outlet, "flow_mol")
        assert hasattr(btx.fs.unit.Shell_outlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Shell_outlet, "temperature")
        assert hasattr(btx.fs.unit.Shell_outlet, "pressure")

        assert hasattr(btx.fs.unit, "Tube_outlet")
        assert len(btx.fs.unit.Tube_outlet.vars) == 4
        assert hasattr(btx.fs.unit.Tube_outlet, "flow_mol")
        assert hasattr(btx.fs.unit.Tube_outlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.Tube_outlet, "temperature")
        assert hasattr(btx.fs.unit.Tube_outlet, "pressure")

        assert hasattr(btx.fs.unit, "shell_diameter")
        assert hasattr(btx.fs.unit, "tube_inner_diameter")
        assert hasattr(btx.fs.unit, "tube_outer_diameter")
        assert hasattr(btx.fs.unit, "number_of_tubes")
        assert hasattr(btx.fs.unit, "length")
        assert hasattr(btx.fs.unit, "tube_side_xsec_area_calc")
        assert hasattr(btx.fs.unit, "shell_side_xsec_area_calc")

        assert hasattr(btx.fs.unit, "hot_side_heat_transfer_coefficient")
        assert hasattr(btx.fs.unit, "cold_side_heat_transfer_coefficient")
        assert hasattr(btx.fs.unit, "temperature_wall")
        assert hasattr(btx.fs.unit, "hot_side_heat_transfer_eq")
        assert hasattr(btx.fs.unit, "cold_side_heat_transfer_eq")
        assert hasattr(btx.fs.unit, "heat_conservation")

        assert number_variables(btx) == 869
        assert number_total_constraints(btx) == 804
        assert number_unused_variables(btx) == 8

    @pytest.mark.integration
    def test_structural_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, btx):
        perf_dict = btx.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Length": btx.fs.unit.hot_side.length,
                "Shell Diameter": btx.fs.unit.shell_diameter,
                "Tube Inner Diameter": btx.fs.unit.tube_inner_diameter,
                "Tube Outer Diameter": btx.fs.unit.tube_outer_diameter,
                "Number of Tubes": btx.fs.unit.number_of_tubes,
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, btx):
        stable = btx.fs.unit._get_stream_table_contents()

        expected = {
            "Units": {
                "flow_mol": getattr(pyunits.pint_registry, "mole/second"),
                "mole_frac_comp benzene": getattr(
                    pyunits.pint_registry, "dimensionless"
                ),
                "mole_frac_comp toluene": getattr(
                    pyunits.pint_registry, "dimensionless"
                ),
                "temperature": getattr(pyunits.pint_registry, "kelvin"),
                "pressure": getattr(pyunits.pint_registry, "Pa"),
            },
            "Tube Inlet": {
                "flow_mol": pytest.approx(5.0, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(365, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Tube Outlet": {
                "flow_mol": pytest.approx(1, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(298.15, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Shell Inlet": {
                "flow_mol": pytest.approx(10.0, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(300, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Shell Outlet": {
                "flow_mol": pytest.approx(1, rel=1e-4),
                "mole_frac_comp benzene": pytest.approx(0.5, rel=1e-4),
                "mole_frac_comp toluene": pytest.approx(0.5, rel=1e-4),
                "temperature": pytest.approx(298.15, rel=1e-4),
                "pressure": pytest.approx(101325.0, rel=1e-4),
            },
        }

        assert stable.to_dict() == expected

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, btx):
        initialization_tester(btx)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, btx):
        results = solver.solve(btx)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, btx):
        assert pytest.approx(5, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(305.112, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(10, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(331.044, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, btx):
        assert (
            abs(
                value(
                    btx.fs.unit.hot_side_inlet.flow_mol[0]
                    - btx.fs.unit.hot_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )
        assert (
            abs(
                value(
                    btx.fs.unit.cold_side_inlet.flow_mol[0]
                    - btx.fs.unit.cold_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )

        hot_side = value(
            btx.fs.unit.hot_side_outlet.flow_mol[0]
            * (
                btx.fs.unit.hot_side.properties[0, 0].enth_mol_phase["Liq"]
                - btx.fs.unit.hot_side.properties[0, 1].enth_mol_phase["Liq"]
            )
        )
        cold_side = value(
            btx.fs.unit.cold_side_outlet.flow_mol[0]
            * (
                btx.fs.unit.cold_side.properties[0, 0].enth_mol_phase["Liq"]
                - btx.fs.unit.cold_side.properties[0, 1].enth_mol_phase["Liq"]
            )
        )
        assert abs(hot_side - cold_side) <= 1e-6

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_numerical_warnings()


# -----------------------------------------------------------------------------
@pytest.mark.iapws
@pytest.mark.skipif(not iapws95.iapws95_available(), reason="IAPWS not available")
class TestIAPWS_cocurrent(object):
    @pytest.fixture(scope="class")
    def iapws(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = iapws95.Iapws95ParameterBlock(
            phase_presentation=iapws95.PhaseType.LG
        )

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            flow_type=HeatExchangerFlowPattern.cocurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)
        m.fs.unit.hot_side_inlet.enth_mol[0].fix(50000)
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(5)
        m.fs.unit.cold_side_inlet.enth_mol[0].fix(7000)
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)

        return m

    @pytest.mark.unit
    def test_build(self, iapws):
        assert len(iapws.fs.unit.hot_side_inlet.vars) == 3
        assert hasattr(iapws.fs.unit.hot_side_inlet, "flow_mol")
        assert hasattr(iapws.fs.unit.hot_side_inlet, "enth_mol")
        assert hasattr(iapws.fs.unit.hot_side_inlet, "pressure")

        assert hasattr(iapws.fs.unit, "hot_side_outlet")
        assert len(iapws.fs.unit.hot_side_outlet.vars) == 3
        assert hasattr(iapws.fs.unit.hot_side_outlet, "flow_mol")
        assert hasattr(iapws.fs.unit.hot_side_outlet, "enth_mol")
        assert hasattr(iapws.fs.unit.hot_side_outlet, "pressure")

        assert len(iapws.fs.unit.cold_side_inlet.vars) == 3
        assert hasattr(iapws.fs.unit.cold_side_inlet, "flow_mol")
        assert hasattr(iapws.fs.unit.cold_side_inlet, "enth_mol")
        assert hasattr(iapws.fs.unit.cold_side_inlet, "pressure")

        assert hasattr(iapws.fs.unit, "cold_side_outlet")
        assert len(iapws.fs.unit.cold_side_outlet.vars) == 3
        assert hasattr(iapws.fs.unit.cold_side_outlet, "flow_mol")
        assert hasattr(iapws.fs.unit.cold_side_outlet, "enth_mol")
        assert hasattr(iapws.fs.unit.cold_side_outlet, "pressure")

        assert hasattr(iapws.fs.unit, "shell_diameter")
        assert hasattr(iapws.fs.unit, "tube_inner_diameter")
        assert hasattr(iapws.fs.unit, "tube_outer_diameter")
        assert hasattr(iapws.fs.unit, "number_of_tubes")
        assert hasattr(iapws.fs.unit, "length")
        assert hasattr(iapws.fs.unit, "tube_side_xsec_area_calc")
        assert hasattr(iapws.fs.unit, "shell_side_xsec_area_calc")

        assert hasattr(iapws.fs.unit, "hot_side_heat_transfer_coefficient")
        assert hasattr(iapws.fs.unit, "cold_side_heat_transfer_coefficient")
        assert hasattr(iapws.fs.unit, "temperature_wall")
        assert hasattr(iapws.fs.unit, "hot_side_heat_transfer_eq")
        assert hasattr(iapws.fs.unit, "cold_side_heat_transfer_eq")
        assert hasattr(iapws.fs.unit, "heat_conservation")

        assert number_variables(iapws) == 617
        assert number_total_constraints(iapws) == 554
        assert number_unused_variables(iapws) == 10

    @pytest.mark.integration
    def test_structural_issues(self, iapws):
        dt = DiagnosticsToolbox(iapws)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, iapws):
        perf_dict = iapws.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Length": iapws.fs.unit.hot_side.length,
                "Shell Diameter": iapws.fs.unit.shell_diameter,
                "Tube Inner Diameter": iapws.fs.unit.tube_inner_diameter,
                "Tube Outer Diameter": iapws.fs.unit.tube_outer_diameter,
                "Number of Tubes": iapws.fs.unit.number_of_tubes,
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, iapws):
        stable = iapws.fs.unit._get_stream_table_contents()

        expected = {
            "Units": {
                "Molar Flow": getattr(pyunits.pint_registry, "mole/second"),
                "Mass Flow": getattr(pyunits.pint_registry, "kg/second"),
                "T": getattr(pyunits.pint_registry, "K"),
                "P": getattr(pyunits.pint_registry, "Pa"),
                "Vapor Fraction": getattr(pyunits.pint_registry, "dimensionless"),
                "Molar Enthalpy": getattr(pyunits.pint_registry, "J/mole"),
            },
            "Shell Inlet": {
                "Molar Flow": pytest.approx(5, rel=1e-4),
                "Mass Flow": pytest.approx(0.090076, rel=1e-4),
                "T": pytest.approx(422.6, rel=1e-4),
                "P": pytest.approx(101325, rel=1e-4),
                "Vapor Fraction": pytest.approx(1, abs=1e-4),
                "Molar Enthalpy": pytest.approx(50000, rel=1e-4),
            },
            "Shell Outlet": {
                "Molar Flow": pytest.approx(1, rel=1e-4),
                "Mass Flow": pytest.approx(1.8015e-2, rel=1e-4),
                "T": pytest.approx(270.4877112932, rel=1e-4),
                "P": pytest.approx(11032305.8275, rel=1e-4),
                "Vapor Fraction": pytest.approx(0, abs=1e-4),
                "Molar Enthalpy": pytest.approx(0.01102138712926277, rel=1e-4),
            },
            "Tube Inlet": {
                "Molar Flow": pytest.approx(5, rel=1e-4),
                "Mass Flow": pytest.approx(0.090076, rel=1e-4),
                "T": pytest.approx(365.88, rel=1e-4),
                "P": pytest.approx(101325, rel=1e-4),
                "Vapor Fraction": pytest.approx(0, abs=1e-4),
                "Molar Enthalpy": pytest.approx(7000.0, rel=1e-4),
            },
            "Tube Outlet": {
                "Molar Flow": pytest.approx(1, rel=1e-4),
                "Mass Flow": pytest.approx(1.8015e-2, rel=1e-4),
                "T": pytest.approx(270.4877112932, rel=1e-4),
                "P": pytest.approx(11032305.8275, rel=1e-4),
                "Vapor Fraction": pytest.approx(0, abs=1e-4),
                "Molar Enthalpy": pytest.approx(0.01102138712926277, rel=1e-4),
            },
        }

        assert stable.to_dict() == expected

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, iapws):
        initialization_tester(iapws)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.unit
    def test_solve(self, iapws):
        results = solver.solve(iapws)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, iapws):
        assert pytest.approx(5, rel=1e-4) == value(
            iapws.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(5, rel=1e-4) == value(
            iapws.fs.unit.cold_side_outlet.flow_mol[0]
        )

        assert pytest.approx(48200.5, rel=1e-4) == value(
            iapws.fs.unit.hot_side_outlet.enth_mol[0]
        )
        assert pytest.approx(8799.463, rel=1e-4) == value(
            iapws.fs.unit.cold_side_outlet.enth_mol[0]
        )

        assert pytest.approx(101325, rel=1e-4) == value(
            iapws.fs.unit.hot_side_outlet.pressure[0]
        )
        assert pytest.approx(101325, rel=1e-4) == value(
            iapws.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, iapws):
        assert (
            abs(
                value(
                    iapws.fs.unit.hot_side_inlet.flow_mol[0]
                    - iapws.fs.unit.hot_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )
        assert (
            abs(
                value(
                    iapws.fs.unit.cold_side_inlet.flow_mol[0]
                    - iapws.fs.unit.cold_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )

        hot_side = value(
            iapws.fs.unit.hot_side_outlet.flow_mol[0]
            * (
                iapws.fs.unit.hot_side_inlet.enth_mol[0]
                - iapws.fs.unit.hot_side_outlet.enth_mol[0]
            )
        )
        cold_side = value(
            iapws.fs.unit.cold_side_outlet.flow_mol[0]
            * (
                iapws.fs.unit.cold_side_inlet.enth_mol[0]
                - iapws.fs.unit.cold_side_outlet.enth_mol[0]
            )
        )
        assert abs(hot_side + cold_side) <= 1e-6

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, iapws):
        dt = DiagnosticsToolbox(iapws)
        dt.assert_no_numerical_warnings()


# -----------------------------------------------------------------------------
@pytest.mark.iapws
@pytest.mark.skipif(not iapws95.iapws95_available(), reason="IAPWS not available")
class TestIAPWS_countercurrent(object):
    @pytest.fixture(scope="class")
    def iapws(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = iapws95.Iapws95ParameterBlock(
            phase_presentation=iapws95.PhaseType.LG
        )

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            flow_type=HeatExchangerFlowPattern.countercurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)
        m.fs.unit.hot_side_inlet.enth_mol[0].fix(50000)
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(5)
        m.fs.unit.cold_side_inlet.enth_mol[0].fix(7000)
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)

        return m

    @pytest.mark.unit
    def test_build(self, iapws):
        assert len(iapws.fs.unit.hot_side_inlet.vars) == 3
        assert hasattr(iapws.fs.unit.hot_side_inlet, "flow_mol")
        assert hasattr(iapws.fs.unit.hot_side_inlet, "enth_mol")
        assert hasattr(iapws.fs.unit.hot_side_inlet, "pressure")

        assert hasattr(iapws.fs.unit, "hot_side_outlet")
        assert len(iapws.fs.unit.hot_side_outlet.vars) == 3
        assert hasattr(iapws.fs.unit.hot_side_outlet, "flow_mol")
        assert hasattr(iapws.fs.unit.hot_side_outlet, "enth_mol")
        assert hasattr(iapws.fs.unit.hot_side_outlet, "pressure")

        assert len(iapws.fs.unit.cold_side_inlet.vars) == 3
        assert hasattr(iapws.fs.unit.cold_side_inlet, "flow_mol")
        assert hasattr(iapws.fs.unit.cold_side_inlet, "enth_mol")
        assert hasattr(iapws.fs.unit.cold_side_inlet, "pressure")

        assert hasattr(iapws.fs.unit, "cold_side_outlet")
        assert len(iapws.fs.unit.cold_side_outlet.vars) == 3
        assert hasattr(iapws.fs.unit.cold_side_outlet, "flow_mol")
        assert hasattr(iapws.fs.unit.cold_side_outlet, "enth_mol")
        assert hasattr(iapws.fs.unit.cold_side_outlet, "pressure")

        assert hasattr(iapws.fs.unit, "shell_diameter")
        assert hasattr(iapws.fs.unit, "tube_inner_diameter")
        assert hasattr(iapws.fs.unit, "tube_outer_diameter")
        assert hasattr(iapws.fs.unit, "number_of_tubes")
        assert hasattr(iapws.fs.unit, "length")
        assert hasattr(iapws.fs.unit, "tube_side_xsec_area_calc")
        assert hasattr(iapws.fs.unit, "shell_side_xsec_area_calc")

        assert hasattr(iapws.fs.unit, "hot_side_heat_transfer_coefficient")
        assert hasattr(iapws.fs.unit, "cold_side_heat_transfer_coefficient")
        assert hasattr(iapws.fs.unit, "temperature_wall")
        assert hasattr(iapws.fs.unit, "hot_side_heat_transfer_eq")
        assert hasattr(iapws.fs.unit, "cold_side_heat_transfer_eq")
        assert hasattr(iapws.fs.unit, "heat_conservation")

        assert number_variables(iapws) == 617
        assert number_total_constraints(iapws) == 554
        assert number_unused_variables(iapws) == 10

    @pytest.mark.integration
    def test_structural_issues(self, iapws):
        dt = DiagnosticsToolbox(iapws)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, iapws):
        perf_dict = iapws.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Length": iapws.fs.unit.hot_side.length,
                "Shell Diameter": iapws.fs.unit.shell_diameter,
                "Tube Inner Diameter": iapws.fs.unit.tube_inner_diameter,
                "Tube Outer Diameter": iapws.fs.unit.tube_outer_diameter,
                "Number of Tubes": iapws.fs.unit.number_of_tubes,
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, iapws):
        stable = iapws.fs.unit._get_stream_table_contents()

        expected = {
            "Units": {
                "Molar Flow": getattr(pyunits.pint_registry, "mole/second"),
                "Mass Flow": getattr(pyunits.pint_registry, "kg/second"),
                "T": getattr(pyunits.pint_registry, "K"),
                "P": getattr(pyunits.pint_registry, "Pa"),
                "Vapor Fraction": getattr(pyunits.pint_registry, "dimensionless"),
                "Molar Enthalpy": getattr(pyunits.pint_registry, "J/mole"),
            },
            "Shell Inlet": {
                "Molar Flow": pytest.approx(5, rel=1e-4),
                "Mass Flow": pytest.approx(0.090076, rel=1e-4),
                "T": pytest.approx(422.6, rel=1e-4),
                "P": pytest.approx(101325, rel=1e-4),
                "Vapor Fraction": pytest.approx(1, abs=1e-4),
                "Molar Enthalpy": pytest.approx(50000, rel=1e-4),
            },
            "Shell Outlet": {
                "Molar Flow": pytest.approx(1, rel=1e-4),
                "Mass Flow": pytest.approx(1.8015e-2, rel=1e-4),
                "T": pytest.approx(270.487711293264, rel=1e-4),
                "P": pytest.approx(11032305.8275, rel=1e-4),
                "Vapor Fraction": pytest.approx(0, abs=1e-4),
                "Molar Enthalpy": pytest.approx(0.01102138712926277, rel=1e-4),
            },
            "Tube Inlet": {
                "Molar Flow": pytest.approx(5, rel=1e-4),
                "Mass Flow": pytest.approx(0.090076, rel=1e-4),
                "T": pytest.approx(365.88285844581947, rel=1e-4),
                "P": pytest.approx(101325, rel=1e-4),
                "Vapor Fraction": pytest.approx(0, abs=1e-4),
                "Molar Enthalpy": pytest.approx(7000.0, rel=1e-4),
            },
            "Tube Outlet": {
                "Molar Flow": pytest.approx(1, rel=1e-4),
                "Mass Flow": pytest.approx(1.8015e-2, rel=1e-4),
                "T": pytest.approx(270.487711293264, rel=1e-4),
                "P": pytest.approx(11032305.8275, rel=1e-4),
                "Vapor Fraction": pytest.approx(0, abs=1e-4),
                "Molar Enthalpy": pytest.approx(0.01102138712926277, rel=1e-4),
            },
        }

        assert stable.to_dict() == expected

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, iapws):
        initialization_tester(iapws)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, iapws):
        results = solver.solve(iapws)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, iapws):
        assert pytest.approx(5, rel=1e-5) == value(
            iapws.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(5, rel=1e-5) == value(
            iapws.fs.unit.cold_side_outlet.flow_mol[0]
        )

        assert pytest.approx(47654.1, rel=1e-5) == value(
            iapws.fs.unit.hot_side_outlet.enth_mol[0]
        )
        assert pytest.approx(9345.86, rel=1e-4) == value(
            iapws.fs.unit.cold_side_outlet.enth_mol[0]
        )

        assert pytest.approx(101325, rel=1e-5) == value(
            iapws.fs.unit.hot_side_outlet.pressure[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            iapws.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, iapws):
        assert (
            abs(
                value(
                    iapws.fs.unit.hot_side_inlet.flow_mol[0]
                    - iapws.fs.unit.hot_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )
        assert (
            abs(
                value(
                    iapws.fs.unit.cold_side_inlet.flow_mol[0]
                    - iapws.fs.unit.cold_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )

        hot_side = value(
            iapws.fs.unit.hot_side_outlet.flow_mol[0]
            * (
                iapws.fs.unit.hot_side_inlet.enth_mol[0]
                - iapws.fs.unit.hot_side_outlet.enth_mol[0]
            )
        )
        cold_side = value(
            iapws.fs.unit.cold_side_outlet.flow_mol[0]
            * (
                iapws.fs.unit.cold_side_inlet.enth_mol[0]
                - iapws.fs.unit.cold_side_outlet.enth_mol[0]
            )
        )
        assert abs(hot_side + cold_side) <= 1e-6

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, iapws):
        dt = DiagnosticsToolbox(iapws)
        dt.assert_no_numerical_warnings()


# -----------------------------------------------------------------------------
@pytest.mark.skipif(not cubic_roots_available(), reason="Cubic functions not available")
class TestBT_Generic_cocurrent(object):
    @pytest.fixture(scope="class")
    def btx(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        # As we lack other example prop packs with units, take the generic
        # BT-PR package and change the base units
        configuration2 = {
            # Specifying components
            "components": {
                "benzene": {
                    "type": Component,
                    "enth_mol_ig_comp": RPP,
                    "entr_mol_ig_comp": RPP,
                    "pressure_sat_comp": RPP,
                    "phase_equilibrium_form": {("Vap", "Liq"): log_fugacity},
                    "parameter_data": {
                        "mw": (78.1136e-3, pyunits.kg / pyunits.mol),  # [1]
                        "pressure_crit": (48.9e5, pyunits.Pa),  # [1]
                        "temperature_crit": (562.2, pyunits.K),  # [1]
                        "omega": 0.212,  # [1]
                        "cp_mol_ig_comp_coeff": {
                            "A": (-3.392e1, pyunits.J / pyunits.mol / pyunits.K),  # [1]
                            "B": (4.739e-1, pyunits.J / pyunits.mol / pyunits.K**2),
                            "C": (-3.017e-4, pyunits.J / pyunits.mol / pyunits.K**3),
                            "D": (7.130e-8, pyunits.J / pyunits.mol / pyunits.K**4),
                        },
                        "enth_mol_form_vap_comp_ref": (
                            82.9e3,
                            pyunits.J / pyunits.mol,
                        ),  # [3]
                        "entr_mol_form_vap_comp_ref": (
                            -269,
                            pyunits.J / pyunits.mol / pyunits.K,
                        ),  # [3]
                        "pressure_sat_comp_coeff": {
                            "A": (-6.98273, None),  # [1]
                            "B": (1.33213, None),
                            "C": (-2.62863, None),
                            "D": (-3.33399, None),
                        },
                    },
                },
                "toluene": {
                    "type": Component,
                    "enth_mol_ig_comp": RPP,
                    "entr_mol_ig_comp": RPP,
                    "pressure_sat_comp": RPP,
                    "phase_equilibrium_form": {("Vap", "Liq"): log_fugacity},
                    "parameter_data": {
                        "mw": (92.1405e-3, pyunits.kg / pyunits.mol),  # [1]
                        "pressure_crit": (41e5, pyunits.Pa),  # [1]
                        "temperature_crit": (591.8, pyunits.K),  # [1]
                        "omega": 0.263,  # [1]
                        "cp_mol_ig_comp_coeff": {
                            "A": (-2.435e1, pyunits.J / pyunits.mol / pyunits.K),  # [1]
                            "B": (5.125e-1, pyunits.J / pyunits.mol / pyunits.K**2),
                            "C": (-2.765e-4, pyunits.J / pyunits.mol / pyunits.K**3),
                            "D": (4.911e-8, pyunits.J / pyunits.mol / pyunits.K**4),
                        },
                        "enth_mol_form_vap_comp_ref": (
                            50.1e3,
                            pyunits.J / pyunits.mol,
                        ),  # [3]
                        "entr_mol_form_vap_comp_ref": (
                            -321,
                            pyunits.J / pyunits.mol / pyunits.K,
                        ),  # [3]
                        "pressure_sat_comp_coeff": {
                            "A": (-7.28607, None),  # [1]
                            "B": (1.38091, None),
                            "C": (-2.83433, None),
                            "D": (-2.79168, None),
                        },
                    },
                },
            },
            # Specifying phases
            "phases": {
                "Liq": {
                    "type": LiquidPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR},
                },
                "Vap": {
                    "type": VaporPhase,
                    "equation_of_state": Cubic,
                    "equation_of_state_options": {"type": CubicType.PR},
                },
            },
            # Set base units of measurement
            "base_units": {
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.t,
                "amount": pyunits.mol,
                "temperature": pyunits.degR,
            },
            # Specifying state definition
            "state_definition": FTPx,
            "state_bounds": {
                "flow_mol": (0, 100, 1000, pyunits.mol / pyunits.s),
                "temperature": (273.15, 300, 500, pyunits.K),
                "pressure": (5e4, 1e5, 1e6, pyunits.Pa),
            },
            "pressure_ref": (101325, pyunits.Pa),
            "temperature_ref": (298.15, pyunits.K),
            # Defining phase equilibria
            "phases_in_equilibrium": [("Vap", "Liq")],
            "phase_equilibrium_state": {("Vap", "Liq"): SmoothVLE},
            "bubble_dew_method": LogBubbleDew,
            "parameter_data": {
                "PR_kappa": {
                    ("benzene", "benzene"): 0.000,
                    ("benzene", "toluene"): 0.000,
                    ("toluene", "benzene"): 0.000,
                    ("toluene", "toluene"): 0.000,
                }
            },
        }

        m.fs.properties = GenericParameterBlock(**configuration)
        m.fs.properties2 = GenericParameterBlock(**configuration2)

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties2},
            flow_type=HeatExchangerFlowPattern.cocurrent,
        )

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)  # mol/s
        m.fs.unit.hot_side_inlet.temperature[0].fix(365)  # K
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(1)  # mol/s
        m.fs.unit.cold_side_inlet.temperature[0].fix(540)  # degR
        m.fs.unit.cold_side_inlet.pressure[0].fix(101.325)  # kPa
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        # Set small values of epsilon to get sufficiently accurate results
        # Only need hot side, as cold side uses old SmoothVLE
        for i in m.fs.unit.hot_side.properties.keys():
            m.fs.unit.hot_side.properties[i].eps_t_Vap_Liq.set_value(1e-4)
            m.fs.unit.hot_side.properties[i].eps_z_Vap_Liq.set_value(1e-4)

        return m

    @pytest.mark.component
    def test_build(self, btx):
        assert hasattr(btx.fs.unit, "hot_side_inlet")
        assert len(btx.fs.unit.hot_side_inlet.vars) == 4
        assert hasattr(btx.fs.unit.hot_side_inlet, "flow_mol")
        assert hasattr(btx.fs.unit.hot_side_inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.hot_side_inlet, "temperature")
        assert hasattr(btx.fs.unit.hot_side_inlet, "pressure")

        assert hasattr(btx.fs.unit, "cold_side_inlet")
        assert len(btx.fs.unit.cold_side_inlet.vars) == 4
        assert hasattr(btx.fs.unit.cold_side_inlet, "flow_mol")
        assert hasattr(btx.fs.unit.cold_side_inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.cold_side_inlet, "temperature")
        assert hasattr(btx.fs.unit.cold_side_inlet, "pressure")

        assert hasattr(btx.fs.unit, "hot_side_outlet")
        assert len(btx.fs.unit.hot_side_outlet.vars) == 4
        assert hasattr(btx.fs.unit.hot_side_outlet, "flow_mol")
        assert hasattr(btx.fs.unit.hot_side_outlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.hot_side_outlet, "temperature")
        assert hasattr(btx.fs.unit.hot_side_outlet, "pressure")

        assert hasattr(btx.fs.unit, "cold_side_outlet")
        assert len(btx.fs.unit.cold_side_outlet.vars) == 4
        assert hasattr(btx.fs.unit.cold_side_outlet, "flow_mol")
        assert hasattr(btx.fs.unit.cold_side_outlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.cold_side_outlet, "temperature")
        assert hasattr(btx.fs.unit.cold_side_outlet, "pressure")

        assert hasattr(btx.fs.unit, "shell_diameter")
        assert hasattr(btx.fs.unit, "tube_inner_diameter")
        assert hasattr(btx.fs.unit, "tube_outer_diameter")
        assert hasattr(btx.fs.unit, "number_of_tubes")
        assert hasattr(btx.fs.unit, "length")
        assert hasattr(btx.fs.unit, "tube_side_xsec_area_calc")
        assert hasattr(btx.fs.unit, "shell_side_xsec_area_calc")

        assert hasattr(btx.fs.unit, "hot_side_heat_transfer_coefficient")
        assert hasattr(btx.fs.unit, "cold_side_heat_transfer_coefficient")
        assert hasattr(btx.fs.unit, "temperature_wall")
        assert hasattr(btx.fs.unit, "hot_side_heat_transfer_eq")
        assert hasattr(btx.fs.unit, "cold_side_heat_transfer_eq")
        assert hasattr(btx.fs.unit, "heat_conservation")

        assert number_variables(btx) == 1874
        assert number_total_constraints(btx) == 1743
        assert number_unused_variables(btx) == 34

    @pytest.mark.integration
    def test_structural_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_structural_warnings(
            ignore_evaluation_errors=True,
        )

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, btx):
        perf_dict = btx.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Length": btx.fs.unit.hot_side.length,
                "Shell Diameter": btx.fs.unit.shell_diameter,
                "Tube Inner Diameter": btx.fs.unit.tube_inner_diameter,
                "Tube Outer Diameter": btx.fs.unit.tube_outer_diameter,
                "Number of Tubes": btx.fs.unit.number_of_tubes,
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, btx):
        stable = btx.fs.unit._get_stream_table_contents()

        expected = {
            "Units": {
                "Total Molar Flowrate": getattr(pyunits.pint_registry, "mole/second"),
                "Total Mole Fraction benzene": getattr(
                    pyunits.pint_registry, "dimensionless"
                ),
                "Total Mole Fraction toluene": getattr(
                    pyunits.pint_registry, "dimensionless"
                ),
                "Temperature": getattr(pyunits.pint_registry, "kelvin"),
                "Pressure": getattr(pyunits.pint_registry, "Pa"),
            },
            "Shell Inlet": {
                "Total Molar Flowrate": pytest.approx(5.0, rel=1e-4),
                "Total Mole Fraction benzene": pytest.approx(0.5, rel=1e-4),
                "Total Mole Fraction toluene": pytest.approx(0.5, rel=1e-4),
                "Temperature": pytest.approx(365, rel=1e-4),
                "Pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Shell Outlet": {
                "Total Molar Flowrate": pytest.approx(100.0, rel=1e-4),
                "Total Mole Fraction benzene": pytest.approx(0.5, rel=1e-4),
                "Total Mole Fraction toluene": pytest.approx(0.5, rel=1e-4),
                "Temperature": pytest.approx(300, rel=1e-4),
                "Pressure": pytest.approx(1e5, rel=1e-4),
            },
            "Tube Inlet": {
                "Total Molar Flowrate": pytest.approx(1.0, rel=1e-4),
                "Total Mole Fraction benzene": pytest.approx(0.5, rel=1e-4),
                "Total Mole Fraction toluene": pytest.approx(0.5, rel=1e-4),
                "Temperature": pytest.approx(300, rel=1e-4),
                "Pressure": pytest.approx(101325.0, rel=1e-4),
            },
            "Tube Outlet": {
                "Total Molar Flowrate": pytest.approx(100.0, rel=1e-4),
                "Total Mole Fraction benzene": pytest.approx(0.5, rel=1e-4),
                "Total Mole Fraction toluene": pytest.approx(0.5, rel=1e-4),
                "Temperature": pytest.approx(300, rel=1e-4),
                "Pressure": pytest.approx(1e5, rel=1e-4),
            },
        }

        assert stable.to_dict() == expected

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.integration
    def test_initialize(self, btx):
        initialization_tester(btx)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.integration
    def test_solve(self, btx):
        results = solver.solve(btx)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.integration
    def test_solution(self, btx):
        # Note hot side in K and cold side in degR
        assert pytest.approx(5, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(354.878, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            btx.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(1, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(638.780, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101.325, rel=1e-5) == value(
            btx.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.integration
    def test_conservation(self, btx):
        assert (
            abs(
                value(
                    btx.fs.unit.hot_side_inlet.flow_mol[0]
                    - btx.fs.unit.hot_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )
        assert (
            abs(
                value(
                    btx.fs.unit.cold_side_inlet.flow_mol[0]
                    - btx.fs.unit.cold_side_outlet.flow_mol[0]
                )
            )
            <= 1e-6
        )

        hot_side = value(
            btx.fs.unit.hot_side_outlet.flow_mol[0]
            * (
                btx.fs.unit.hot_side.properties[0, 0].enth_mol_phase["Liq"]
                - btx.fs.unit.hot_side.properties[0, 1].enth_mol_phase["Liq"]
            )
        )
        cold_side = value(
            pyunits.convert(
                btx.fs.unit.cold_side_outlet.flow_mol[0]
                * (
                    btx.fs.unit.cold_side.properties[0, 1].enth_mol_phase["Liq"]
                    - btx.fs.unit.cold_side.properties[0, 0].enth_mol_phase["Liq"]
                ),
                to_units=pyunits.W,
            )
        )
        assert abs((hot_side - cold_side) / hot_side) <= 3e-4

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.integration
    def test_numerical_issues(self, btx):
        # The hot side inlet sits just below its bubble point, so the vapor phase
        # nearly vanishes (phase_frac ~1e-7) and its enthalpy flow linking
        # constraint is left with an absolute residual of ~5e-5 W
        dt = DiagnosticsToolbox(btx, constraint_residual_tolerance=1e-4)
        # TODO: Complementarity formulation results in near-parallel components
        # when unscaled
        dt.assert_no_numerical_warnings(ignore_parallel_components=True)

    @pytest.mark.component
    def test_initialization_error(self, btx):
        btx.fs.unit.hot_side_outlet.flow_mol[0].fix(20)

        with idaes.temporary_config_ctx():
            with pytest.raises(InitializationError):
                btx.fs.unit.initialize(optarg={"max_iter": 1})


class TestInitializersBTXCoCurrent:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock(valid_phase="Liq")

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            hot_side_name="Shell",
            cold_side_name="Tube",
            flow_type=HeatExchangerFlowPattern.cocurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)  # mol/s
        m.fs.unit.hot_side_inlet.temperature[0].fix(365)  # K
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(10)  # mol/s
        m.fs.unit.cold_side_inlet.temperature[0].fix(300)  # K
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        iscale.calculate_scaling_factors(m)

        return m

    @pytest.mark.integration
    def test_general_hierarchical(self, model):
        initializer = ShellAndTubeInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(322.669, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(10, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(322.463, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.integration
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(constraint_tolerance=2e-5)
        initializer.initialize(model.fs.unit, exclude_unused_vars=True)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(322.669, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(10, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(322.463, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )


class TestInitializersBTXCounterCurrent:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock(valid_phase="Liq")

        m.fs.unit = HX1D(
            shell_is_hot=False,
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            flow_type=HeatExchangerFlowPattern.countercurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)  # mol/s
        m.fs.unit.hot_side_inlet.temperature[0].fix(365)  # K
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.hot_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(10)  # mol/s
        m.fs.unit.cold_side_inlet.temperature[0].fix(300)  # K
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.cold_side_inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        iscale.calculate_scaling_factors(m.fs.unit)

        return m

    @pytest.mark.integration
    def test_general_hierarchical(self, model):
        initializer = ShellAndTubeInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(305.112, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(10, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(331.044, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.integration
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(constraint_tolerance=2e-5)
        initializer.initialize(model.fs.unit, exclude_unused_vars=True)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(305.112, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )

        assert pytest.approx(10, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )
        assert pytest.approx(331.044, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.temperature[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )


class TestInitializersIAPWSCoCurrent:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = iapws95.Iapws95ParameterBlock(
            phase_presentation=iapws95.PhaseType.LG
        )

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            flow_type=HeatExchangerFlowPattern.cocurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].fix(5)
        m.fs.unit.hot_side_inlet.enth_mol[0].fix(50000)
        m.fs.unit.hot_side_inlet.pressure[0].fix(101325)

        m.fs.unit.cold_side_inlet.flow_mol[0].fix(5)
        m.fs.unit.cold_side_inlet.enth_mol[0].fix(7000)
        m.fs.unit.cold_side_inlet.pressure[0].fix(101325)

        return m

    @pytest.mark.integration
    def test_general_hierarchical(self, model):
        initializer = ShellAndTubeInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-4) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(5, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )

        assert pytest.approx(48200.5, rel=1e-4) == value(
            model.fs.unit.hot_side_outlet.enth_mol[0]
        )
        assert pytest.approx(8799.463, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.enth_mol[0]
        )

        assert pytest.approx(101325, rel=1e-4) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )
        assert pytest.approx(101325, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )

    @pytest.mark.integration
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(constraint_tolerance=2e-5)
        initializer.initialize(model.fs.unit, exclude_unused_vars=True)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-4) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(5, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )

        assert pytest.approx(48200.5, rel=1e-4) == value(
            model.fs.unit.hot_side_outlet.enth_mol[0]
        )
        assert pytest.approx(8799.463, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.enth_mol[0]
        )

        assert pytest.approx(101325, rel=1e-4) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )
        assert pytest.approx(101325, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )


class TestInitializersIAPWSCounterCurrent:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = iapws95.Iapws95ParameterBlock(
            phase_presentation=iapws95.PhaseType.LG
        )

        m.fs.unit = HX1D(
            hot_side={"property_package": m.fs.properties},
            cold_side={"property_package": m.fs.properties},
            flow_type=HeatExchangerFlowPattern.countercurrent,
        )

        m.fs.unit.length.fix(4.85)

        m.fs.unit.shell_diameter.fix(1.04)
        m.fs.unit.tube_outer_diameter.fix(0.01167)
        m.fs.unit.tube_inner_diameter.fix(0.01067)
        m.fs.unit.number_of_tubes.fix(10)
        m.fs.unit.length.fix(4.85)
        m.fs.unit.hot_side_heat_transfer_coefficient.fix(2000)
        m.fs.unit.cold_side_heat_transfer_coefficient.fix(51000)

        m.fs.unit.hot_side_inlet.flow_mol[0].set_value(5)
        m.fs.unit.hot_side_inlet.enth_mol[0].set_value(50000)
        m.fs.unit.hot_side_inlet.pressure[0].set_value(101325)

        m.fs.unit.cold_side_inlet.flow_mol[0].set_value(5)
        m.fs.unit.cold_side_inlet.enth_mol[0].set_value(7000)
        m.fs.unit.cold_side_inlet.pressure[0].set_value(101325)

        return m

    @pytest.mark.component
    def test_general_hierarchical(self, model):
        initializer = ShellAndTubeInitializer(always_estimate_states=True)
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )

        assert pytest.approx(47654.1, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.enth_mol[0]
        )
        assert pytest.approx(9345.86, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.enth_mol[0]
        )

        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )

        assert not model.fs.unit.hot_side_inlet.flow_mol[0].fixed
        assert not model.fs.unit.hot_side_inlet.enth_mol[0].fixed
        assert not model.fs.unit.hot_side_inlet.pressure[0].fixed

        assert not model.fs.unit.cold_side_inlet.flow_mol[0].fixed
        assert not model.fs.unit.cold_side_inlet.enth_mol[0].fixed
        assert not model.fs.unit.cold_side_inlet.pressure[0].fixed

    @pytest.mark.component
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(constraint_tolerance=2e-5)
        initializer.initialize(model.fs.unit, exclude_unused_vars=True)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.flow_mol[0]
        )
        assert pytest.approx(5, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.flow_mol[0]
        )

        assert pytest.approx(47654.1, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.enth_mol[0]
        )
        assert pytest.approx(9345.86, rel=1e-4) == value(
            model.fs.unit.cold_side_outlet.enth_mol[0]
        )

        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.hot_side_outlet.pressure[0]
        )
        assert pytest.approx(101325, rel=1e-5) == value(
            model.fs.unit.cold_side_outlet.pressure[0]
        )

        assert not model.fs.unit.hot_side_inlet.flow_mol[0].fixed
        assert not model.fs.unit.hot_side_inlet.enth_mol[0].fixed
        assert not model.fs.unit.hot_side_inlet.pressure[0].fixed

        assert not model.fs.unit.cold_side_inlet.flow_mol[0].fixed
        assert not model.fs.unit.cold_side_inlet.enth_mol[0].fixed
        assert not model.fs.unit.cold_side_inlet.pressure[0].fixed
