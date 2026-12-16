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
Tests for Separator unit model.

Author: Andrew Lee, Douglas Allan, Lingyan Deng
"""

import pytest
import pandas

from pyomo.environ import (
    check_optimal_termination,
    ComponentMap,
    ConcreteModel,
    Constraint,
    Set,
    TransformationFactory,
    value,
    Var,
    units as pyunits,
)
from pyomo.core.expr.calculus.derivatives import differentiate
from pyomo.network import Port
from pyomo.common.config import ConfigBlock
from pyomo.util.check_units import assert_units_consistent, assert_units_equivalent

from idaes.core import (
    FlowsheetBlock,
    declare_process_block_class,
    MaterialBalanceType,
    MomentumBalanceType,
    StateBlockData,
    StateBlock,
    PhysicalParameterBlock,
    Phase,
    Component,
    MaterialFlowBasis,
)
from idaes.models.unit_models.separator import (
    Separator,
    SeparatorData,
    SplittingType,
    EnergySplittingType,
    SeparatorInitializer,
    SeparatorScaler,
)
from idaes.models.unit_models.tests.leach_solution import LeachSolutionParameters
from idaes.core.util.exceptions import (
    BurntToast,
    ConfigurationError,
    InitializationError,
)
from idaes.core.util.initialization import (
    fix_state_vars,
)
from idaes.core.scaling import CustomScalerBase

from idaes.models.properties.examples.saponification_thermo import (
    SaponificationParameterBlock,
)
from idaes.models.properties.activity_coeff_models.BTX_activity_coeff_VLE import (
    BTXParameterBlock,
)
from idaes.models.properties import iapws95

from idaes.core.util.model_statistics import (
    degrees_of_freedom,
    number_variables,
    number_total_constraints,
    number_unused_variables,
)
from idaes.core.util.testing import (
    PhysicalParameterTestBlock,
    StateBlockForTesting,
    initialization_tester,
)
from idaes.core.solvers import get_solver
import idaes.core.util.scaling as iscale
from idaes.core.initialization import (
    BlockTriangularizationInitializer,
    InitializationStatus,
)
from idaes.core.util import DiagnosticsToolbox
from idaes.core.util.scaling import (
    get_jacobian,
    jacobian_cond,
)

# -----------------------------------------------------------------------------
# Get default solver for testing
solver = get_solver("ipopt_v2")


# -----------------------------------------------------------------------------
# Mockup classes for testing
@declare_process_block_class("SeparatorFrame")
class SeparatorFrameData(SeparatorData):
    def build(self):
        super(SeparatorData, self).build()


# -----------------------------------------------------------------------------
# Tests of Separator unit model construction methods
@pytest.mark.build
class TestBaseConstruction(object):
    @pytest.fixture(scope="function")
    def build(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(property_package=m.fs.pp)

        return m

    @pytest.mark.unit
    def test_separator_config(self, build):
        assert len(build.fs.sep.config) == 15
        assert build.fs.sep.config.dynamic is False
        assert build.fs.sep.config.has_holdup is False
        assert build.fs.sep.config.property_package == build.fs.pp
        assert isinstance(build.fs.sep.config.property_package_args, ConfigBlock)
        assert len(build.fs.sep.config.property_package_args) == 0
        assert build.fs.sep.config.outlet_list is None
        assert build.fs.sep.config.num_outlets is None
        assert build.fs.sep.config.split_basis == SplittingType.totalFlow
        assert build.fs.sep.config.ideal_separation is False
        assert build.fs.sep.config.ideal_split_map is None
        assert build.fs.sep.config.mixed_state_block is None
        assert build.fs.sep.config.construct_ports is True
        assert (
            build.fs.sep.config.material_balance_type == MaterialBalanceType.useDefault
        )
        assert build.fs.sep.config.has_phase_equilibrium is False

        assert build.fs.sep.default_initializer is SeparatorInitializer

    @pytest.mark.unit
    def test_validate_config_arguments(self, build):
        build.fs.sep.config.has_phase_equilibrium = True
        build.fs.sep.config.ideal_separation = True

        with pytest.raises(ConfigurationError):
            build.fs.sep._validate_config_arguments()

    @pytest.mark.unit
    def test_create_outlet_list_default(self, build):
        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        outlet_list = build.fs.sep.create_outlet_list()

        for o in outlet_list:
            assert o in ["outlet_1", "outlet_2"]

    @pytest.mark.unit
    def test_create_outlet_list_outlet_list(self, build):
        build.fs.sep.config.outlet_list = ["foo", "bar"]

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        outlet_list = build.fs.sep.create_outlet_list()

        for o in outlet_list:
            assert o in ["foo", "bar"]

    @pytest.mark.unit
    def test_create_outlet_list_num_outlets(self, build):
        build.fs.sep.config.num_outlets = 3

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        outlet_list = build.fs.sep.create_outlet_list()

        for o in outlet_list:
            assert o in ["outlet_1", "outlet_2", "outlet_3"]

    @pytest.mark.unit
    def test_create_outlet_list_both_args_consistent(self, build):
        build.fs.sep.config.outlet_list = ["foo", "bar"]
        build.fs.sep.config.num_outlets = 2

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        outlet_list = build.fs.sep.create_outlet_list()

        for o in outlet_list:
            assert o in ["foo", "bar"]

    @pytest.mark.unit
    def test_create_outlet_list_both_args_inconsistent(self, build):
        build.fs.sep.config.outlet_list = ["foo", "bar"]
        build.fs.sep.config.num_outlets = 3

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        with pytest.raises(ConfigurationError):
            build.fs.sep.create_outlet_list()

    @pytest.mark.unit
    def test_add_outlet_state_blocks(self, build):
        build.fs.sep.config.outlet_list = ["foo", "bar"]

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        outlet_list = build.fs.sep.create_outlet_list()
        outlet_blocks = build.fs.sep.add_outlet_state_blocks(outlet_list)

        assert isinstance(build.fs.sep.foo_state, StateBlock)
        assert isinstance(build.fs.sep.bar_state, StateBlock)

        assert len(outlet_blocks) == 2
        for o in outlet_blocks:
            assert isinstance(o, StateBlock)
            assert o.local_name in ["foo_state", "bar_state"]
            assert o[0].config.has_phase_equilibrium is False
            assert o[0].config.defined_state is False
            assert len(o[0].config) == 3

    @pytest.mark.unit
    def test_add_outlet_state_blocks_prop_pack_args(self, build):
        build.fs.sep.config.property_package_args = {"test": 1}
        build.fs.sep.config.outlet_list = ["foo", "bar"]

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        outlet_list = build.fs.sep.create_outlet_list()
        outlet_blocks = build.fs.sep.add_outlet_state_blocks(outlet_list)

        assert isinstance(build.fs.sep.foo_state, StateBlock)
        assert isinstance(build.fs.sep.bar_state, StateBlock)

        assert len(outlet_blocks) == 2
        for o in outlet_blocks:
            assert isinstance(o, StateBlock)
            assert o.local_name in ["foo_state", "bar_state"]
            assert o[0].config.has_phase_equilibrium is False
            assert o[0].config.defined_state is False
            assert len(o[0].config) == 4
            assert o[0].config.test == 1

    @pytest.mark.unit
    def test_add_mixed_state_block(self, build):
        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        mixed_block = build.fs.sep.add_mixed_state_block()

        assert isinstance(mixed_block, StateBlock)
        assert hasattr(build.fs.sep, "mixed_state")
        assert not build.fs.sep.mixed_state[0].config.has_phase_equilibrium
        assert build.fs.sep.mixed_state[0].config.defined_state
        assert len(build.fs.sep.mixed_state[0].config) == 3

    @pytest.mark.unit
    def test_add_mixed_state_block_prop_pack_args(self, build):
        build.fs.sep.config.property_package_args = {"test": 1}

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        mixed_block = build.fs.sep.add_mixed_state_block()

        assert isinstance(mixed_block, StateBlock)
        assert hasattr(build.fs.sep, "mixed_state")
        assert not build.fs.sep.mixed_state[0].config.has_phase_equilibrium
        assert build.fs.sep.mixed_state[0].config.defined_state
        assert len(build.fs.sep.mixed_state[0].config) == 4
        assert build.fs.sep.mixed_state[0].config.test == 1

    @pytest.mark.unit
    def test_get_mixed_state_block(self, build):
        build.fs.sb = StateBlockForTesting(build.fs.time, parameters=build.fs.pp)

        build.fs.sep.config.mixed_state_block = build.fs.sb

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        mixed_block = build.fs.sep.get_mixed_state_block()

        assert mixed_block == build.fs.sb

    @pytest.mark.unit
    def test_get_mixed_state_block_none(self, build):
        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        with pytest.raises(BurntToast):
            build.fs.sep.get_mixed_state_block()

    @pytest.mark.unit
    def test_get_mixed_state_block_mismatch(self, build):
        build.fs.sb = StateBlockForTesting(build.fs.time, parameters=build.fs.pp)

        # Change parameters arg to create mismatch
        build.fs.sb[0].config.parameters = None

        build.fs.sep.config.mixed_state_block = build.fs.sb

        build.fs.sep._get_property_package()
        build.fs.sep._get_indexing_sets()

        with pytest.raises(ConfigurationError):
            build.fs.sep.get_mixed_state_block()


# -----------------------------------------------------------------------------
# Tests of Separator unit model scaling factors
@pytest.mark.unit
class TestBaseScaling(object):
    """Test scaling calculations.  For now they just make sure there are no
    exceptions. This can be expanded in the future.
    """

    @pytest.fixture(scope="function")
    def m(self):
        b = ConcreteModel()
        b.fs = FlowsheetBlock(dynamic=False)
        b.fs.pp = PhysicalParameterTestBlock()
        return b

    def test_no_exception_legacy_scaling_external_mixed_state(self, m):
        m.fs.sb = StateBlockForTesting(m.fs.time, parameters=m.fs.pp)
        m.fs.sep1 = Separator(property_package=m.fs.pp, mixed_state_block=m.fs.sb)
        iscale.calculate_scaling_factors(m)

    def test_no_exception_legacy_scaling_internal_mixed_state(self, m):
        m.fs.sep1 = Separator(property_package=m.fs.pp)
        iscale.calculate_scaling_factors(m)

    def test_default_scaler_object(self, m):
        m.fs.sep1 = Separator(property_package=m.fs.pp)
        assert m.fs.sep1.default_scaler is SeparatorScaler

    def test_scaler_object_external_mixed_state(self, m):
        m.fs.sb = StateBlockForTesting(m.fs.time, parameters=m.fs.pp)
        m.fs.sep1 = Separator(property_package=m.fs.pp, mixed_state_block=m.fs.sb)

        scaler_object = m.fs.sep1.default_scaler()
        scaler_object.set_component_scaling_factor(
            m.fs.sb[0].flow_mol_phase_comp["p2", "c1"], 4649
        )
        scaler_object.set_component_scaling_factor(
            m.fs.sb[0].flow_mol_phase_comp["p1", "c2"], 5683
        )
        scaler_object.set_component_scaling_factor(m.fs.sb[0].pressure, 4051)

        scaler_object.scale_model(m.fs.sep1)

        assert not hasattr(m.fs.sb, "variables_scaled")
        assert not hasattr(m.fs.sb, "constraints_scaled")
        for outlet in ["outlet_1", "outlet_2"]:
            state = getattr(m.fs.sep1, outlet + "_state")
            assert state[0].variables_scaled
            assert state[0].constraints_scaled
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p1", "c1"]
                )
                == 1 / 7
            )
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p1", "c2"]
                )
                == 5683
            )
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p2", "c1"]
                )
                == 4649
            )
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p2", "c2"]
                )
                == 1 / 7
            )
            assert scaler_object.get_scaling_factor(state[0].temperature) == 1 / 17
            assert scaler_object.get_scaling_factor(state[0].pressure) == 4051

    def test_scaler_object_internal_mixed_state(self, m):
        m.fs.sep1 = Separator(property_package=m.fs.pp)

        scaler_object = m.fs.sep1.default_scaler()
        scaler_object.set_component_scaling_factor(
            m.fs.sep1.mixed_state[0].flow_mol_phase_comp["p2", "c1"], 4649
        )
        scaler_object.set_component_scaling_factor(
            m.fs.sep1.mixed_state[0].flow_mol_phase_comp["p1", "c2"], 5683
        )
        scaler_object.set_component_scaling_factor(
            m.fs.sep1.mixed_state[0].pressure, 4051
        )

        scaler_object.scale_model(m.fs.sep1)

        assert hasattr(m.fs.sep1.mixed_state[0], "variables_scaled")
        assert hasattr(m.fs.sep1.mixed_state[0], "constraints_scaled")
        for outlet in ["outlet_1", "outlet_2"]:
            state = getattr(m.fs.sep1, outlet + "_state")
            assert state[0].variables_scaled
            assert state[0].constraints_scaled
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p1", "c1"]
                )
                == 1 / 7
            )
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p1", "c2"]
                )
                == 5683
            )
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p2", "c1"]
                )
                == 4649
            )
            assert (
                scaler_object.get_scaling_factor(
                    state[0].flow_mol_phase_comp["p2", "c2"]
                )
                == 1 / 7
            )
            assert scaler_object.get_scaling_factor(state[0].temperature) == 1 / 17
            assert scaler_object.get_scaling_factor(state[0].pressure) == 4051


# -----------------------------------------------------------------------------
# Tests of Separator unit model non-ideal construction methods
@pytest.mark.build
class TestSplitConstruction(object):
    @pytest.fixture(scope="function")
    def build(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(property_package=m.fs.pp)

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.outlet_blocks = m.fs.sep.add_outlet_state_blocks(m.outlet_list)
        m.fs.sep.add_mixed_state_block()

        return m

    @pytest.mark.unit
    def test_add_split_fractions_total(self, build):
        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.outlet_idx, Set)
        assert len(build.fs.sep.outlet_idx) == len(build.outlet_list)
        assert isinstance(build.fs.sep.split_fraction, Var)
        assert len(build.fs.sep.split_fraction) == 2
        assert isinstance(build.fs.sep.sum_split_frac, Constraint)
        assert len(build.fs.sep.sum_split_frac) == 1

    @pytest.mark.unit
    def test_scale_split_fractions_total(self, build):
        sep = build.fs.sep
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 3

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_split_fractions_phase(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseFlow

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.outlet_idx, Set)
        assert len(build.fs.sep.outlet_idx) == len(build.outlet_list)
        assert isinstance(build.fs.sep.split_fraction, Var)
        assert len(build.fs.sep.split_fraction) == 4

        for t in build.fs.time:
            for o in build.fs.sep.outlet_idx:
                for p in build.fs.sep.config.property_package.phase_list:
                    assert build.fs.sep.split_fraction[t, o, p].value == 0.5

        assert isinstance(build.fs.sep.sum_split_frac, Constraint)
        assert len(build.fs.sep.sum_split_frac) == 2

    @pytest.mark.unit
    def test_scale_split_fractions_phase(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseFlow
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 6

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_split_fractions_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.componentFlow

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.outlet_idx, Set)
        assert len(build.fs.sep.outlet_idx) == len(build.outlet_list)
        assert isinstance(build.fs.sep.split_fraction, Var)
        assert len(build.fs.sep.split_fraction) == 4

        for t in build.fs.time:
            for o in build.fs.sep.outlet_idx:
                for j in build.fs.sep.config.property_package.component_list:
                    assert build.fs.sep.split_fraction[t, o, j].value == 0.5

        assert isinstance(build.fs.sep.sum_split_frac, Constraint)
        assert len(build.fs.sep.sum_split_frac) == 2

    @pytest.mark.unit
    def test_scale_split_fractions_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.componentFlow
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 6

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_split_fractions_phase_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseComponentFlow

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.outlet_idx, Set)
        assert len(build.fs.sep.outlet_idx) == len(build.outlet_list)
        assert isinstance(build.fs.sep.split_fraction, Var)
        assert len(build.fs.sep.split_fraction) == 8

        for t in build.fs.time:
            for o in build.fs.sep.outlet_idx:
                for p in build.fs.sep.config.property_package.phase_list:
                    for j in build.fs.sep.config.property_package.component_list:
                        assert 0.5 == build.fs.sep.split_fraction[t, o, p, j].value

        assert isinstance(build.fs.sep.sum_split_frac, Constraint)
        assert len(build.fs.sep.sum_split_frac) == 4

    @pytest.mark.unit
    def test_scale_split_fractions_phase_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseComponentFlow
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 12

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_total_no_equil(self, build):
        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert not hasattr(build.fs.sep, "phase_equilibrium_generation")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_total_no_equil(self, build):
        sep = build.fs.sep
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 11

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_phase_no_equil(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseFlow

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert not hasattr(build.fs.sep, "phase_equilibrium_generation")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_phase_no_equil(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseFlow
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 14

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_component_no_equil(self, build):
        build.fs.sep.config.split_basis = SplittingType.componentFlow

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert not hasattr(build.fs.sep, "phase_equilibrium_generation")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_component_no_equil(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.componentFlow
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 14

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_phase_component_no_equil(
        self, build
    ):
        build.fs.sep.config.split_basis = SplittingType.phaseComponentFlow

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert not hasattr(build.fs.sep, "phase_equilibrium_generation")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_phase_component_no_equil(
        self, build
    ):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseComponentFlow
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 20

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_total_equil(self, build):
        build.fs.sep.config.has_phase_equilibrium = True

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert isinstance(build.fs.sep.phase_equilibrium_generation, Var)
        assert len(build.fs.sep.phase_equilibrium_generation) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_total_equil(self, build):
        sep = build.fs.sep
        sep.config.has_phase_equilibrium = True
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 15

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1
        for vardata in sep.phase_equilibrium_generation.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_phase_equil(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseFlow
        build.fs.sep.config.has_phase_equilibrium = True

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert isinstance(build.fs.sep.phase_equilibrium_generation, Var)
        assert len(build.fs.sep.phase_equilibrium_generation) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_phase_equil(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseFlow
        sep.config.has_phase_equilibrium = True
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 18

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1
        for vardata in sep.phase_equilibrium_generation.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_component_equil(self, build):
        build.fs.sep.config.split_basis = SplittingType.componentFlow
        build.fs.sep.config.has_phase_equilibrium = True

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert isinstance(build.fs.sep.phase_equilibrium_generation, Var)
        assert len(build.fs.sep.phase_equilibrium_generation) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_component_equil(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.componentFlow
        sep.config.has_phase_equilibrium = True
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 18

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1
        for vardata in sep.phase_equilibrium_generation.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_pc_phase_component_equil(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseComponentFlow
        build.fs.sep.config.has_phase_equilibrium = True

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 8
        assert isinstance(build.fs.sep.phase_equilibrium_generation, Var)
        assert len(build.fs.sep.phase_equilibrium_generation) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_pc_phase_component_equil(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseComponentFlow
        sep.config.has_phase_equilibrium = True
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 24

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1
        for vardata in sep.phase_equilibrium_generation.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_tc_total(self, build):
        build.fs.sep.config.material_balance_type = MaterialBalanceType.componentTotal

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_tc_total(self, build):
        sep = build.fs.sep
        sep.config.material_balance_type = MaterialBalanceType.componentTotal
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 7

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_tc_phase(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.componentTotal

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_tc_phase(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseFlow
        sep.config.material_balance_type = MaterialBalanceType.componentTotal
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 10

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_tc_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.componentFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.componentTotal

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_tc_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.componentFlow
        sep.config.material_balance_type = MaterialBalanceType.componentTotal
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 10

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_tc_phase_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseComponentFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.componentTotal

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 4

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_tc_phase_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseComponentFlow
        sep.config.material_balance_type = MaterialBalanceType.componentTotal
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 16

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_t_total(self, build):
        build.fs.sep.config.material_balance_type = MaterialBalanceType.total

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 2

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_t_total(self, build):
        sep = build.fs.sep
        build.fs.sep.config.material_balance_type = MaterialBalanceType.total
        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 5

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_t_phase(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.total

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 2

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_t_phase(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseFlow
        sep.config.material_balance_type = MaterialBalanceType.total
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 8

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_t_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.componentFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.total

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 2

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_t_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.componentFlow
        sep.config.material_balance_type = MaterialBalanceType.total
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 8

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_t_phase_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseComponentFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.total

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.material_splitting_eqn, Constraint)
        assert len(build.fs.sep.material_splitting_eqn) == 2

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_t_phase_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseComponentFlow
        sep.config.material_balance_type = MaterialBalanceType.total
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 14

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for vardata in sep.material_splitting_eqn.values():
            assert sep.scaling_factor[vardata] == 1 / 43

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_te_total(self, build):
        build.fs.sep.config.material_balance_type = MaterialBalanceType.elementTotal

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        with pytest.raises(ConfigurationError):
            build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

    @pytest.mark.unit
    def test_add_material_splitting_constraints_none_total(self, build):
        build.fs.sep.config.material_balance_type = MaterialBalanceType.none

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert not hasattr(build.fs.sep, "material_splitting_eqn")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_none_total(self, build):
        sep = build.fs.sep
        sep.config.material_balance_type = MaterialBalanceType.none
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 3

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_none_phase(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.none

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert not hasattr(build.fs.sep, "material_splitting_eqn")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_none_phase(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseFlow
        sep.config.material_balance_type = MaterialBalanceType.none
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 6

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_none_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.componentFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.none

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert not hasattr(build.fs.sep, "material_splitting_eqn")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_none_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.componentFlow
        sep.config.material_balance_type = MaterialBalanceType.none
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 6

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_material_splitting_constraints_none_phase_component(self, build):
        build.fs.sep.config.split_basis = SplittingType.phaseComponentFlow
        build.fs.sep.config.material_balance_type = MaterialBalanceType.none

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        build.fs.sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        assert not hasattr(build.fs.sep, "material_splitting_eqn")

    @pytest.mark.unit
    def test_scale_material_splitting_constraints_none_phase_component(self, build):
        sep = build.fs.sep
        sep.config.split_basis = SplittingType.phaseComponentFlow
        sep.config.material_balance_type = MaterialBalanceType.none
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_material_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 12

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.parametrize("balance_type", MomentumBalanceType)
    @pytest.mark.parametrize("split_type", SplittingType)
    @pytest.mark.unit
    def test_momentum_splitting(self, build, balance_type, split_type):
        build.fs.sep.config.split_basis = split_type
        build.fs.sep.config.momentum_balance_type = balance_type

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)

        if balance_type is MomentumBalanceType.none:
            build.fs.sep.add_momentum_splitting_constraints(build.fs.sep.mixed_state)
            assert not hasattr(build.fs.sep, "pressure_equality_eqn")
        elif balance_type is MomentumBalanceType.pressureTotal:
            build.fs.sep.add_momentum_splitting_constraints(build.fs.sep.mixed_state)
            assert isinstance(build.fs.sep.pressure_equality_eqn, Constraint)
        else:
            with pytest.raises(
                NotImplementedError,
                match=f"Separators do not yet support momentum balances of type "
                f"{balance_type}",
            ):
                build.fs.sep.add_momentum_splitting_constraints(
                    build.fs.sep.mixed_state
                )

    @pytest.mark.parametrize("balance_type", MomentumBalanceType)
    @pytest.mark.parametrize("split_type", SplittingType)
    @pytest.mark.unit
    def test_scale_momentum_splitting(self, build, balance_type, split_type):
        sep = build.fs.sep
        sep.config.split_basis = split_type
        sep.config.momentum_balance_type = balance_type
        sep.add_split_fractions(build.outlet_list, sep.mixed_state)

        if balance_type is MomentumBalanceType.none:
            sep.add_momentum_splitting_constraints(sep.mixed_state)

            scaler_obj = sep.default_scaler()
            scaler_obj.scale_model(sep)

            assert len(sep.scaling_factor) == (
                len(sep.split_fraction) + len(sep.sum_split_frac)
            )

            # Variables
            for vardata in sep.split_fraction.values():
                assert sep.scaling_factor[vardata] == 1

            # Constraints
            for condata in sep.sum_split_frac.values():
                assert sep.scaling_factor[condata] == 1

            # Expressions
            assert not hasattr(sep, "scaling_hint")

        elif balance_type is MomentumBalanceType.pressureTotal:
            sep.add_momentum_splitting_constraints(sep.mixed_state)

            scaler_obj = sep.default_scaler()
            scaler_obj.scale_model(sep)

            assert len(sep.scaling_factor) == (
                len(sep.split_fraction) + len(sep.sum_split_frac) + 2
            )

            # Variables
            for vardata in sep.split_fraction.values():
                assert sep.scaling_factor[vardata] == 1

            # Constraints
            for condata in sep.sum_split_frac.values():
                assert sep.scaling_factor[condata] == 1

            for condata in sep.pressure_equality_eqn.values():
                assert sep.scaling_factor[condata] == 1 / 13

            # Expressions
            assert not hasattr(sep, "scaling_hint")

        else:
            with pytest.raises(
                NotImplementedError,
                match=f"Separators do not yet support momentum balances of type "
                f"{balance_type}",
            ):
                build.fs.sep.add_momentum_splitting_constraints(
                    build.fs.sep.mixed_state
                )

    @pytest.mark.unit
    def test_add_energy_splitting_constraints(self, build):
        assert (
            build.fs.sep.config.energy_split_basis
            == EnergySplittingType.equal_temperature
        )

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        build.fs.sep.add_energy_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.temperature_equality_eqn, Constraint)
        assert len(build.fs.sep.temperature_equality_eqn) == 2

    @pytest.mark.unit
    def test_scale_energy_splitting_constraints(self, build):
        sep = build.fs.sep
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_energy_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 5

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for condata in sep.temperature_equality_eqn.values():
            assert sep.scaling_factor[condata] == 1 / 17

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_energy_splitting_constraints_enthalpy(self, build):
        build.fs.sep.config.energy_split_basis = (
            EnergySplittingType.equal_molar_enthalpy
        )
        assert (
            build.fs.sep.config.energy_split_basis
            == EnergySplittingType.equal_molar_enthalpy
        )

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        build.fs.sep.add_energy_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.molar_enthalpy_equality_eqn, Constraint)
        assert len(build.fs.sep.molar_enthalpy_equality_eqn) == 2

    @pytest.mark.unit
    def test_scale_energy_splitting_constraints_enthalpy(self, build):
        sep = build.fs.sep
        sep.config.energy_split_basis = EnergySplittingType.equal_molar_enthalpy
        sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        sep.add_energy_splitting_constraints(build.fs.sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 5

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

        for condata in sep.molar_enthalpy_equality_eqn.values():
            assert sep.scaling_factor[condata] == 1 / 19

        # Expressions
        assert not hasattr(sep, "scaling_hint")

    @pytest.mark.unit
    def test_add_energy_splitting_constraints_none(self, build):
        build.fs.sep.config.energy_split_basis = EnergySplittingType.none
        assert build.fs.sep.config.energy_split_basis == EnergySplittingType.none

        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        build.fs.sep.add_energy_splitting_constraints(build.fs.sep.mixed_state)

        assert not hasattr(build.fs.sep, "temperature_equality_eqn")
        assert not hasattr(build.fs.sep, "molar_enthalpy_equality_eqn")

    @pytest.mark.unit
    def test_scale_energy_splitting_constraints_none(self, build):
        sep = build.fs.sep
        sep.config.energy_split_basis = EnergySplittingType.none
        sep.add_split_fractions(build.outlet_list, sep.mixed_state)
        sep.add_energy_splitting_constraints(sep.mixed_state)

        scaler_obj = sep.default_scaler()
        scaler_obj.scale_model(sep)

        assert len(sep.scaling_factor) == 3

        # Variables
        for vardata in sep.split_fraction.values():
            assert sep.scaling_factor[vardata] == 1

        # Constraints
        for condata in sep.sum_split_frac.values():
            assert sep.scaling_factor[condata] == 1

    @pytest.mark.unit
    def test_add_momentum_splitting_constraints(self, build):
        build.fs.sep.add_split_fractions(build.outlet_list, build.fs.sep.mixed_state)
        build.fs.sep.add_momentum_splitting_constraints(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.pressure_equality_eqn, Constraint)
        assert len(build.fs.sep.pressure_equality_eqn) == 2

    @pytest.mark.unit
    def test_add_inlet_port_objects(self, build):
        build.fs.sep.add_inlet_port_objects(build.fs.sep.mixed_state)

        assert isinstance(build.fs.sep.inlet, Port)

    @pytest.mark.unit
    def test_add_inlet_port_objects_construct_ports_False(self, build):
        build.fs.sep.config.construct_ports = False

        build.fs.sep.add_inlet_port_objects(build.fs.sep.mixed_state)

        assert hasattr(build.fs.sep, "inlet") is False

    @pytest.mark.unit
    def test_add_outlet_port_objects(self, build):
        build.fs.sep.add_outlet_port_objects(build.outlet_list, build.outlet_blocks)

        assert isinstance(build.fs.sep.outlet_1, Port)
        assert isinstance(build.fs.sep.outlet_2, Port)

    @pytest.mark.unit
    def test_add_outlet_port_objects_construct_ports_False(self, build):
        build.fs.sep.config.construct_ports = False

        build.fs.sep.add_outlet_port_objects(build.outlet_list, build.outlet_blocks)

        assert hasattr(build.fs.sep, "outlet_1") is False
        assert hasattr(build.fs.sep, "outlet_2") is False


# -----------------------------------------------------------------------------
class TestSaponification(object):
    @pytest.fixture(scope="class")
    def sapon(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = SaponificationParameterBlock()

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.totalFlow,
            outlet_list=["a", "B", "c"],
            ideal_separation=False,
            has_phase_equilibrium=False,
        )

        m.fs.unit.inlet.flow_vol.fix(1)
        m.fs.unit.inlet.conc_mol_comp[0, "H2O"].fix(55388.0)
        m.fs.unit.inlet.conc_mol_comp[0, "NaOH"].fix(100.0)
        m.fs.unit.inlet.conc_mol_comp[0, "EthylAcetate"].fix(100.0)
        m.fs.unit.inlet.conc_mol_comp[0, "SodiumAcetate"].fix(1e-8)
        m.fs.unit.inlet.conc_mol_comp[0, "Ethanol"].fix(1e-8)

        m.fs.unit.inlet.temperature.fix(303.15)
        m.fs.unit.inlet.pressure.fix(101325.0)

        m.fs.unit.split_fraction[0, "a"].fix(0.3)
        m.fs.unit.split_fraction[0, "B"].fix(0.5)

        return m

    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, sapon):

        assert hasattr(sapon.fs.unit, "inlet")
        assert len(sapon.fs.unit.inlet.vars) == 4
        assert hasattr(sapon.fs.unit.inlet, "flow_vol")
        assert hasattr(sapon.fs.unit.inlet, "conc_mol_comp")
        assert hasattr(sapon.fs.unit.inlet, "temperature")
        assert hasattr(sapon.fs.unit.inlet, "pressure")

        assert hasattr(sapon.fs.unit, "a")
        assert len(sapon.fs.unit.a.vars) == 4
        assert hasattr(sapon.fs.unit.a, "flow_vol")
        assert hasattr(sapon.fs.unit.a, "conc_mol_comp")
        assert hasattr(sapon.fs.unit.a, "temperature")
        assert hasattr(sapon.fs.unit.a, "pressure")

        assert hasattr(sapon.fs.unit, "B")
        assert len(sapon.fs.unit.B.vars) == 4
        assert hasattr(sapon.fs.unit.B, "flow_vol")
        assert hasattr(sapon.fs.unit.B, "conc_mol_comp")
        assert hasattr(sapon.fs.unit.B, "temperature")
        assert hasattr(sapon.fs.unit.B, "pressure")

        assert hasattr(sapon.fs.unit, "c")
        assert len(sapon.fs.unit.c.vars) == 4
        assert hasattr(sapon.fs.unit.c, "flow_vol")
        assert hasattr(sapon.fs.unit.c, "conc_mol_comp")
        assert hasattr(sapon.fs.unit.c, "temperature")
        assert hasattr(sapon.fs.unit.c, "pressure")

        assert isinstance(sapon.fs.unit.split_fraction, Var)

        assert number_variables(sapon) == 35
        assert number_total_constraints(sapon) == 25
        assert number_unused_variables(sapon) == 0

    @pytest.mark.component
    def test_structural_issues(self, sapon):
        dt = DiagnosticsToolbox(sapon)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, sapon):
        perf_dict = sapon.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Split Fraction [('a',)]": sapon.fs.unit.split_fraction[0, "a"],
                "Split Fraction [('B',)]": sapon.fs.unit.split_fraction[0, "B"],
                "Split Fraction [('c',)]": sapon.fs.unit.split_fraction[0, "c"],
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, sapon):
        stable = sapon.fs.unit._get_stream_table_contents()

        expected = pandas.DataFrame.from_dict(
            {
                "Units": {
                    "Volumetric Flowrate": getattr(
                        pyunits.pint_registry, "m**3/second"
                    ),
                    "Molar Concentration H2O": getattr(
                        pyunits.pint_registry, "mole/m**3"
                    ),
                    "Molar Concentration NaOH": getattr(
                        pyunits.pint_registry, "mole/m**3"
                    ),
                    "Molar Concentration EthylAcetate": getattr(
                        pyunits.pint_registry, "mole/m**3"
                    ),
                    "Molar Concentration SodiumAcetate": getattr(
                        pyunits.pint_registry, "mole/m**3"
                    ),
                    "Molar Concentration Ethanol": getattr(
                        pyunits.pint_registry, "mole/m**3"
                    ),
                    "Temperature": getattr(pyunits.pint_registry, "K"),
                    "Pressure": getattr(pyunits.pint_registry, "Pa"),
                },
                "Inlet": {
                    "Volumetric Flowrate": 1.00,
                    "Molar Concentration H2O": 55388,
                    "Molar Concentration NaOH": 100.00,
                    "Molar Concentration EthylAcetate": 100.00,
                    "Molar Concentration SodiumAcetate": 0,
                    "Molar Concentration Ethanol": 0,
                    "Temperature": 303.15,
                    "Pressure": 1.0132e05,
                },
                "a": {
                    "Volumetric Flowrate": 1.00,
                    "Molar Concentration H2O": 100.00,
                    "Molar Concentration NaOH": 100.00,
                    "Molar Concentration EthylAcetate": 100.00,
                    "Molar Concentration SodiumAcetate": 100.00,
                    "Molar Concentration Ethanol": 100.00,
                    "Temperature": 298.15,
                    "Pressure": 1.0132e05,
                },
                "B": {
                    "Volumetric Flowrate": 1.00,
                    "Molar Concentration H2O": 100.00,
                    "Molar Concentration NaOH": 100.00,
                    "Molar Concentration EthylAcetate": 100.00,
                    "Molar Concentration SodiumAcetate": 100.00,
                    "Molar Concentration Ethanol": 100.00,
                    "Temperature": 298.15,
                    "Pressure": 1.0132e05,
                },
                "c": {
                    "Volumetric Flowrate": 1.00,
                    "Molar Concentration H2O": 100.00,
                    "Molar Concentration NaOH": 100.00,
                    "Molar Concentration EthylAcetate": 100.00,
                    "Molar Concentration SodiumAcetate": 100.00,
                    "Molar Concentration Ethanol": 100.00,
                    "Temperature": 298.15,
                    "Pressure": 1.0132e05,
                },
            }
        )

        pandas.testing.assert_frame_equal(stable, expected, rtol=1e-4, atol=1e-4)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialize(self, sapon):
        initialization_tester(sapon)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, sapon):
        results = solver.solve(sapon)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, sapon):
        assert pytest.approx(0.3, abs=1e-5) == value(sapon.fs.unit.a.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(sapon.fs.unit.a.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(sapon.fs.unit.a.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            sapon.fs.unit.a.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            sapon.fs.unit.a.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            sapon.fs.unit.a.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            sapon.fs.unit.a.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            sapon.fs.unit.a.conc_mol_comp[0, "Ethanol"]
        )

        assert pytest.approx(0.5, abs=1e-5) == value(sapon.fs.unit.B.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(sapon.fs.unit.B.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(sapon.fs.unit.B.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            sapon.fs.unit.B.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            sapon.fs.unit.B.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            sapon.fs.unit.B.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            sapon.fs.unit.B.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            sapon.fs.unit.B.conc_mol_comp[0, "Ethanol"]
        )

        assert pytest.approx(0.2, abs=1e-5) == value(sapon.fs.unit.c.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(sapon.fs.unit.c.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(sapon.fs.unit.c.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            sapon.fs.unit.c.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            sapon.fs.unit.c.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            sapon.fs.unit.c.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            sapon.fs.unit.c.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            sapon.fs.unit.c.conc_mol_comp[0, "Ethanol"]
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, sapon):
        assert (
            abs(
                value(
                    sapon.fs.unit.inlet.flow_vol[0]
                    - sapon.fs.unit.a.flow_vol[0]
                    - sapon.fs.unit.B.flow_vol[0]
                    - sapon.fs.unit.c.flow_vol[0]
                )
            )
            <= 1e-6
        )

        assert (
            abs(
                value(
                    sapon.fs.unit.inlet.flow_vol[0]
                    * sum(
                        sapon.fs.unit.inlet.conc_mol_comp[0, j]
                        for j in sapon.fs.properties.component_list
                    )
                    - sapon.fs.unit.a.flow_vol[0]
                    * sum(
                        sapon.fs.unit.a.conc_mol_comp[0, j]
                        for j in sapon.fs.properties.component_list
                    )
                    - sapon.fs.unit.B.flow_vol[0]
                    * sum(
                        sapon.fs.unit.B.conc_mol_comp[0, j]
                        for j in sapon.fs.properties.component_list
                    )
                    - sapon.fs.unit.c.flow_vol[0]
                    * sum(
                        sapon.fs.unit.c.conc_mol_comp[0, j]
                        for j in sapon.fs.properties.component_list
                    )
                )
            )
            <= 1e-5
        )

        assert (
            abs(
                value(
                    (
                        sapon.fs.unit.inlet.flow_vol[0]
                        * sapon.fs.properties.dens_mol
                        * sapon.fs.properties.cp_mol
                        * (
                            sapon.fs.unit.inlet.temperature[0]
                            - sapon.fs.properties.temperature_ref
                        )
                    )
                    - (
                        sapon.fs.unit.a.flow_vol[0]
                        * sapon.fs.properties.dens_mol
                        * sapon.fs.properties.cp_mol
                        * (
                            sapon.fs.unit.a.temperature[0]
                            - sapon.fs.properties.temperature_ref
                        )
                    )
                    - (
                        sapon.fs.unit.B.flow_vol[0]
                        * sapon.fs.properties.dens_mol
                        * sapon.fs.properties.cp_mol
                        * (
                            sapon.fs.unit.B.temperature[0]
                            - sapon.fs.properties.temperature_ref
                        )
                    )
                    - (
                        sapon.fs.unit.c.flow_vol[0]
                        * sapon.fs.properties.dens_mol
                        * sapon.fs.properties.cp_mol
                        * (
                            sapon.fs.unit.c.temperature[0]
                            - sapon.fs.properties.temperature_ref
                        )
                    )
                )
            )
            <= 1e-3
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, sapon):
        dt = DiagnosticsToolbox(sapon)
        dt.assert_no_numerical_warnings()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_scaling(self, sapon):
        jac, _ = get_jacobian(sapon, scaled=False)
        assert (jacobian_cond(jac=jac, scaled=False)) == pytest.approx(
            1.450471e6, rel=1e-3
        )
        sapon_scaler = sapon.fs.unit.mixed_state[0].default_scaler()
        sapon_scaler.default_scaling_factors["flow_vol"] = 1

        submodel_scalers = ComponentMap()
        submodel_scalers[sapon.fs.unit.mixed_state] = sapon_scaler
        submodel_scalers[sapon.fs.unit.a_state] = sapon_scaler
        submodel_scalers[sapon.fs.unit.B_state] = sapon_scaler
        submodel_scalers[sapon.fs.unit.c_state] = sapon_scaler

        scaler_object = sapon.fs.unit.default_scaler()
        scaler_object.scale_model(sapon.fs.unit, submodel_scalers=submodel_scalers)

        sm = TransformationFactory("core.scale_model").create_using(sapon, rename=False)
        jac, _ = get_jacobian(sm, scaled=False)
        assert (jacobian_cond(jac=jac, scaled=False)) == pytest.approx(157.69, rel=1e-3)


# -----------------------------------------------------------------------------
class TestBTXIdeal(object):
    @pytest.fixture(scope="class")
    def btx(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock(
            valid_phase=("Liq", "Vap"), activity_coeff_model="Ideal"
        )

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.phaseFlow,
            ideal_separation=False,
            has_phase_equilibrium=True,
        )

        m.fs.unit.inlet.flow_mol[0].fix(1)  # mol/s
        m.fs.unit.inlet.temperature[0].fix(368)  # K
        m.fs.unit.inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.split_fraction[0, "outlet_1", "Vap"].fix(0.8)
        m.fs.unit.split_fraction[0, "outlet_2", "Liq"].fix(0.8)

        # Legacy property package, does not bound many variables which triggers
        # warnings for potential evaluation errors.
        # Fixing property package is out of scope for now.
        m.fs.unit.mixed_state[0.0].temperature_bubble.setlb(300)
        m.fs.unit.mixed_state[0.0].temperature_bubble.setub(550)
        m.fs.unit.mixed_state[0.0].temperature_dew.setlb(300)
        m.fs.unit.mixed_state[0.0].temperature_dew.setub(550)
        m.fs.unit.mixed_state[0.0]._temperature_equilibrium.setlb(300)
        m.fs.unit.mixed_state[0.0]._temperature_equilibrium.setub(550)
        m.fs.unit.mixed_state[0.0].pressure_sat_comp.setlb(1e4)
        m.fs.unit.mixed_state[0.0].pressure_sat_comp.setub(5e6)

        m.fs.unit.outlet_1_state[0.0].temperature_bubble.setlb(300)
        m.fs.unit.outlet_1_state[0.0].temperature_bubble.setub(550)
        m.fs.unit.outlet_1_state[0.0].temperature_dew.setlb(300)
        m.fs.unit.outlet_1_state[0.0].temperature_dew.setub(550)
        m.fs.unit.outlet_1_state[0.0]._temperature_equilibrium.setlb(300)
        m.fs.unit.outlet_1_state[0.0]._temperature_equilibrium.setub(550)
        m.fs.unit.outlet_1_state[0.0].pressure_sat_comp.setlb(1e4)
        m.fs.unit.outlet_1_state[0.0].pressure_sat_comp.setub(5e6)

        m.fs.unit.outlet_2_state[0.0].temperature_bubble.setlb(300)
        m.fs.unit.outlet_2_state[0.0].temperature_bubble.setub(550)
        m.fs.unit.outlet_2_state[0.0].temperature_dew.setlb(300)
        m.fs.unit.outlet_2_state[0.0].temperature_dew.setub(550)
        m.fs.unit.outlet_2_state[0.0]._temperature_equilibrium.setlb(300)
        m.fs.unit.outlet_2_state[0.0]._temperature_equilibrium.setub(550)
        m.fs.unit.outlet_2_state[0.0].pressure_sat_comp.setlb(1e4)
        m.fs.unit.outlet_2_state[0.0].pressure_sat_comp.setub(5e6)

        return m

    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, btx):
        assert hasattr(btx.fs.unit, "inlet")
        assert len(btx.fs.unit.inlet.vars) == 4
        assert hasattr(btx.fs.unit.inlet, "flow_mol")
        assert hasattr(btx.fs.unit.inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.inlet, "temperature")
        assert hasattr(btx.fs.unit.inlet, "pressure")

        assert hasattr(btx.fs.unit, "outlet_1")
        assert len(btx.fs.unit.outlet_1.vars) == 4
        assert hasattr(btx.fs.unit.outlet_1, "flow_mol")
        assert hasattr(btx.fs.unit.outlet_1, "mole_frac_comp")
        assert hasattr(btx.fs.unit.outlet_1, "temperature")
        assert hasattr(btx.fs.unit.outlet_1, "pressure")

        assert hasattr(btx.fs.unit, "outlet_2")
        assert len(btx.fs.unit.outlet_2.vars) == 4
        assert hasattr(btx.fs.unit.outlet_2, "flow_mol")
        assert hasattr(btx.fs.unit.outlet_2, "mole_frac_comp")
        assert hasattr(btx.fs.unit.outlet_2, "temperature")
        assert hasattr(btx.fs.unit.outlet_2, "pressure")

        assert isinstance(btx.fs.unit.split_fraction, Var)

        assert number_variables(btx) == 59
        assert number_total_constraints(btx) == 52
        assert number_unused_variables(btx) == 0

    @pytest.mark.unit
    def test_mole_frac_units(self, btx):
        m = btx
        t0 = m.fs.time.first()
        comp = next(iter(m.fs.properties.component_list))

        mf_in = m.fs.unit.inlet.mole_frac_comp[t0, comp]
        mf_out1 = m.fs.unit.outlet_1.mole_frac_comp[t0, comp]
        mf_out2 = m.fs.unit.outlet_2.mole_frac_comp[t0, comp]

        assert_units_equivalent(mf_in, pyunits.dimensionless)
        assert_units_equivalent(mf_out1, pyunits.dimensionless)
        assert_units_equivalent(mf_out2, pyunits.dimensionless)

    @pytest.mark.unit
    def test_eps_flow_units_ideal_separator(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()
        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()
        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, outlet_list)

        assert hasattr(m.fs.sep, "eps_flow")

        t0 = m.fs.time.first()
        units_meta = m.fs.pp.get_metadata()

        flow_basis = m.fs.sep.mixed_state[t0].get_material_flow_basis()

        if flow_basis == MaterialFlowBasis.molar:
            expected_flow_units = units_meta.get_derived_units("flow_mole")
        elif flow_basis == MaterialFlowBasis.mass:
            expected_flow_units = units_meta.get_derived_units("flow_mass")
        else:
            expected_flow_units = None

        if expected_flow_units is not None:
            assert_units_equivalent(m.fs.sep.eps_flow, expected_flow_units)

            sb = m.fs.sep.mixed_state[t0]
            if hasattr(sb, "flow_mol"):
                assert_units_equivalent(sb.flow_mol, expected_flow_units)
            if hasattr(sb, "flow_mass"):
                assert_units_equivalent(sb.flow_mass, expected_flow_units)
        else:
            assert_units_equivalent(m.fs.sep.eps_flow, pyunits.dimensionless)

        assert hasattr(m.fs.sep, "eps_frac")
        assert_units_equivalent(m.fs.sep.eps_frac, pyunits.dimensionless)

    @pytest.mark.component
    def test_structural_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, btx):
        perf_dict = btx.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Split Fraction [('outlet_1', 'Liq')]": btx.fs.unit.split_fraction[
                    0, "outlet_1", "Liq"
                ],
                "Split Fraction [('outlet_1', 'Vap')]": btx.fs.unit.split_fraction[
                    0, "outlet_1", "Vap"
                ],
                "Split Fraction [('outlet_2', 'Liq')]": btx.fs.unit.split_fraction[
                    0, "outlet_2", "Liq"
                ],
                "Split Fraction [('outlet_2', 'Vap')]": btx.fs.unit.split_fraction[
                    0, "outlet_2", "Vap"
                ],
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, btx):
        stable = btx.fs.unit._get_stream_table_contents()

        expected = pandas.DataFrame.from_dict(
            {
                "Units": {
                    "flow_mol": getattr(pyunits.pint_registry, "mole/s"),
                    "mole_frac_comp benzene": getattr(
                        pyunits.pint_registry, "dimensionless"
                    ),
                    "mole_frac_comp toluene": getattr(
                        pyunits.pint_registry, "dimensionless"
                    ),
                    "temperature": getattr(pyunits.pint_registry, "K"),
                    "pressure": getattr(pyunits.pint_registry, "Pa"),
                },
                "Inlet": {
                    "flow_mol": 1.00,
                    "mole_frac_comp benzene": 0.5,
                    "mole_frac_comp toluene": 0.5,
                    "temperature": 368,
                    "pressure": 101325,
                },
                "outlet_1": {
                    "flow_mol": 1.0,
                    "mole_frac_comp benzene": 0.5,
                    "mole_frac_comp toluene": 0.5,
                    "temperature": 298.15,
                    "pressure": 101325.0,
                },
                "outlet_2": {
                    "flow_mol": 1.0,
                    "mole_frac_comp benzene": 0.5,
                    "mole_frac_comp toluene": 0.5,
                    "temperature": 298.15,
                    "pressure": 101325.0,
                },
            }
        )

        pandas.testing.assert_frame_equal(stable, expected, rtol=1e-4, atol=1e-4)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialiszation(self, btx):
        btx.fs.unit.initialize()

        assert pytest.approx(1, abs=1e-4) == value(btx.fs.unit.mixed_state[0].flow_mol)
        assert pytest.approx(0.604, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].flow_mol_phase["Liq"]
        )
        assert pytest.approx(0.396, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].flow_mol_phase["Vap"]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            btx.fs.unit.mixed_state[0].temperature
        )
        assert pytest.approx(101325, abs=1e3) == value(
            btx.fs.unit.mixed_state[0].pressure
        )
        assert pytest.approx(0.412, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Liq", "benzene"]
        )
        assert pytest.approx(0.588, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Liq", "toluene"]
        )
        assert pytest.approx(0.634, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Vap", "benzene"]
        )
        assert pytest.approx(0.366, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Vap", "toluene"]
        )

        # Also trigger build of phase enthalpy vars.
        btx.fs.unit.mixed_state[0].enth_mol_phase["Vap"] = 0.5
        btx.fs.unit.outlet_1_state[0].enth_mol_phase["Vap"] = 0.5
        btx.fs.unit.outlet_2_state[0].enth_mol_phase["Vap"] = 0.5

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, btx):
        results = solver.solve(btx)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, btx):
        assert pytest.approx(0.438, abs=1e-3) == value(btx.fs.unit.outlet_1.flow_mol[0])
        assert pytest.approx(368.0, abs=1e-1) == value(
            btx.fs.unit.outlet_1.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(btx.fs.unit.outlet_1.pressure[0])
        assert pytest.approx(0.573, abs=1e-3) == value(
            btx.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.427, abs=1e-3) == value(
            btx.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
        )

        assert pytest.approx(0.562, abs=1e-3) == value(btx.fs.unit.outlet_2.flow_mol[0])
        assert pytest.approx(368.0, abs=1e-1) == value(
            btx.fs.unit.outlet_2.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(btx.fs.unit.outlet_2.pressure[0])
        assert pytest.approx(0.443, abs=1e-3) == value(
            btx.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.557, abs=1e-3) == value(
            btx.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, btx):
        assert (
            abs(
                value(
                    btx.fs.unit.inlet.flow_mol[0]
                    - btx.fs.unit.outlet_1.flow_mol[0]
                    - btx.fs.unit.outlet_2.flow_mol[0]
                )
            )
            <= 1e-5
        )

        assert (
            abs(
                value(
                    btx.fs.unit.inlet.flow_mol[0]
                    * btx.fs.unit.inlet.mole_frac_comp[0, "benzene"]
                    - btx.fs.unit.outlet_1.flow_mol[0]
                    * btx.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
                    - btx.fs.unit.outlet_2.flow_mol[0]
                    * btx.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
                )
            )
            <= 1e-5
        )

        assert (
            abs(
                value(
                    btx.fs.unit.inlet.flow_mol[0]
                    * btx.fs.unit.inlet.mole_frac_comp[0, "toluene"]
                    - btx.fs.unit.outlet_1.flow_mol[0]
                    * btx.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
                    - btx.fs.unit.outlet_2.flow_mol[0]
                    * btx.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
                )
            )
            <= 1e-5
        )

        assert (
            abs(
                value(
                    btx.fs.unit.mixed_state[0].flow_mol_phase["Vap"]
                    * btx.fs.unit.mixed_state[0].enth_mol_phase["Vap"]
                    + btx.fs.unit.mixed_state[0].flow_mol_phase["Liq"]
                    * btx.fs.unit.mixed_state[0].enth_mol_phase["Liq"]
                    - btx.fs.unit.outlet_1_state[0].flow_mol_phase["Vap"]
                    * btx.fs.unit.outlet_1_state[0].enth_mol_phase["Vap"]
                    - btx.fs.unit.outlet_1_state[0].flow_mol_phase["Liq"]
                    * btx.fs.unit.outlet_1_state[0].enth_mol_phase["Liq"]
                    - btx.fs.unit.outlet_2_state[0].flow_mol_phase["Vap"]
                    * btx.fs.unit.outlet_2_state[0].enth_mol_phase["Vap"]
                    - btx.fs.unit.outlet_2_state[0].flow_mol_phase["Liq"]
                    * btx.fs.unit.outlet_2_state[0].enth_mol_phase["Liq"]
                )
            )
            <= 1e-1
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_numerical_warnings()


# -----------------------------------------------------------------------------
@pytest.mark.iapws
@pytest.mark.skipif(not iapws95.iapws95_available(), reason="IAPWS not available")
class TestIAPWS(object):
    @pytest.fixture(scope="class")
    def iapws(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = iapws95.Iapws95ParameterBlock()

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.componentFlow,
            num_outlets=3,
            ideal_separation=False,
            has_phase_equilibrium=False,
        )

        m.fs.unit.inlet.flow_mol[0].fix(100)
        m.fs.unit.inlet.enth_mol[0].fix(5000)
        m.fs.unit.inlet.pressure[0].fix(101325)

        m.fs.unit.split_fraction[0, "outlet_1", "H2O"].fix(0.4)
        m.fs.unit.split_fraction[0, "outlet_2", "H2O"].fix(0.5)

        return m

    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, iapws):
        assert len(iapws.fs.unit.inlet.vars) == 3
        assert hasattr(iapws.fs.unit.inlet, "flow_mol")
        assert hasattr(iapws.fs.unit.inlet, "enth_mol")
        assert hasattr(iapws.fs.unit.inlet, "pressure")

        assert hasattr(iapws.fs.unit, "outlet_1")
        assert len(iapws.fs.unit.outlet_1.vars) == 3
        assert hasattr(iapws.fs.unit.outlet_1, "flow_mol")
        assert hasattr(iapws.fs.unit.outlet_1, "enth_mol")
        assert hasattr(iapws.fs.unit.outlet_1, "pressure")

        assert hasattr(iapws.fs.unit, "outlet_2")
        assert len(iapws.fs.unit.outlet_2.vars) == 3
        assert hasattr(iapws.fs.unit.outlet_2, "flow_mol")
        assert hasattr(iapws.fs.unit.outlet_2, "enth_mol")
        assert hasattr(iapws.fs.unit.outlet_2, "pressure")

        assert hasattr(iapws.fs.unit, "outlet_3")
        assert len(iapws.fs.unit.outlet_3.vars) == 3
        assert hasattr(iapws.fs.unit.outlet_3, "flow_mol")
        assert hasattr(iapws.fs.unit.outlet_3, "enth_mol")
        assert hasattr(iapws.fs.unit.outlet_3, "pressure")

        assert isinstance(iapws.fs.unit.split_fraction, Var)

        assert number_variables(iapws) == 15
        assert number_total_constraints(iapws) == 10
        assert number_unused_variables(iapws) == 0

    @pytest.mark.component
    def test_structural_issues(self, iapws):
        dt = DiagnosticsToolbox(iapws)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, iapws):
        perf_dict = iapws.fs.unit._get_performance_contents()

        assert perf_dict == {
            "vars": {
                "Split Fraction [('outlet_1', 'H2O')]": iapws.fs.unit.split_fraction[
                    0, "outlet_1", "H2O"
                ],
                "Split Fraction [('outlet_2', 'H2O')]": iapws.fs.unit.split_fraction[
                    0, "outlet_2", "H2O"
                ],
                "Split Fraction [('outlet_3', 'H2O')]": iapws.fs.unit.split_fraction[
                    0, "outlet_3", "H2O"
                ],
            }
        }

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, iapws):
        stable = iapws.fs.unit._get_stream_table_contents()

        expected = pandas.DataFrame.from_dict(
            {
                "Units": {
                    "Molar Flow": getattr(pyunits.pint_registry, "mole/second"),
                    "Mass Flow": getattr(pyunits.pint_registry, "kg/second"),
                    "T": getattr(pyunits.pint_registry, "K"),
                    "P": getattr(pyunits.pint_registry, "Pa"),
                    "Vapor Fraction": getattr(pyunits.pint_registry, "dimensionless"),
                    "Molar Enthalpy": getattr(pyunits.pint_registry, "J/mole"),
                },
                "Inlet": {
                    "Molar Flow": 100,
                    "Mass Flow": 1.8015,
                    "T": 339.43,
                    "P": 101325,
                    "Vapor Fraction": 0,
                    "Molar Enthalpy": 5000,
                },
                "outlet_1": {
                    "Molar Flow": 1,
                    "Mass Flow": 1.8015e-2,
                    "T": 270.4877112932641,
                    "P": 11032305.8275,
                    "Vapor Fraction": 0,
                    "Molar Enthalpy": 0.01102138712926277,
                },
                "outlet_2": {
                    "Molar Flow": 1,
                    "Mass Flow": 1.8015e-2,
                    "T": 270.4877112932641,
                    "P": 11032305.8275,
                    "Vapor Fraction": 0,
                    "Molar Enthalpy": 0.01102138712926277,
                },
                "outlet_3": {
                    "Molar Flow": 1,
                    "Mass Flow": 1.8015e-2,
                    "T": 270.4877112932641,
                    "P": 11032305.8275,
                    "Vapor Fraction": 0,
                    "Molar Enthalpy": 0.01102138712926277,
                },
            }
        )

        pandas.testing.assert_frame_equal(stable, expected, rtol=1e-4, atol=1e-4)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialiszation(self, iapws):
        iapws.fs.unit.initialize()

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, iapws):
        results = solver.solve(iapws)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, iapws):
        assert pytest.approx(40, abs=1e-3) == value(iapws.fs.unit.outlet_1.flow_mol[0])
        assert pytest.approx(50, abs=1e-3) == value(iapws.fs.unit.outlet_2.flow_mol[0])
        assert pytest.approx(10, abs=1e-3) == value(iapws.fs.unit.outlet_3.flow_mol[0])

        assert pytest.approx(5000, abs=1e0) == value(iapws.fs.unit.outlet_1.enth_mol[0])
        assert pytest.approx(5000, abs=1e0) == value(iapws.fs.unit.outlet_2.enth_mol[0])
        assert pytest.approx(5000, abs=1e0) == value(iapws.fs.unit.outlet_3.enth_mol[0])

        assert pytest.approx(101325, abs=1e2) == value(
            iapws.fs.unit.outlet_1.pressure[0]
        )
        assert pytest.approx(101325, abs=1e2) == value(
            iapws.fs.unit.outlet_2.pressure[0]
        )
        assert pytest.approx(101325, abs=1e2) == value(
            iapws.fs.unit.outlet_3.pressure[0]
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, iapws):
        assert (
            abs(
                value(
                    iapws.fs.unit.inlet.flow_mol[0]
                    - iapws.fs.unit.outlet_1.flow_mol[0]
                    - iapws.fs.unit.outlet_2.flow_mol[0]
                    - iapws.fs.unit.outlet_3.flow_mol[0]
                )
            )
            <= 1e-6
        )

        assert (
            abs(
                value(
                    iapws.fs.unit.inlet.flow_mol[0] * iapws.fs.unit.inlet.enth_mol[0]
                    - iapws.fs.unit.outlet_1.flow_mol[0]
                    * iapws.fs.unit.outlet_1.enth_mol[0]
                    - iapws.fs.unit.outlet_2.flow_mol[0]
                    * iapws.fs.unit.outlet_2.enth_mol[0]
                    - iapws.fs.unit.outlet_3.flow_mol[0]
                    * iapws.fs.unit.outlet_3.enth_mol[0]
                )
            )
            <= 1e-2
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, iapws):
        dt = DiagnosticsToolbox(iapws)
        dt.assert_no_numerical_warnings()


# -----------------------------------------------------------------------------
# Define some generic Property Block classes for testing ideal separations
class IdealTestBlockScaler(CustomScalerBase):
    def variable_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: ComponentMap = None
    ):
        model.variables_scaled = True

    def constraint_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: ComponentMap = None
    ):
        model.constraints_scaled = True


@declare_process_block_class("IdealTestBlock")
class _IdealParameterBlock(PhysicalParameterBlock):
    def build(self):
        super(_IdealParameterBlock, self).build()

        self.p1 = Phase()
        self.p2 = Phase()
        self.c1 = Component()
        self.c2 = Component()

        self._phase_component_set = Set(
            initialize=[("p1", "c1"), ("p1", "c2"), ("p2", "c1"), ("p2", "c2")]
        )

        self._state_block_class = IdealStateBlock

    @classmethod
    def define_metadata(cls, obj):
        obj.add_default_units(
            {
                "time": pyunits.s,
                "length": pyunits.m,
                "mass": pyunits.g,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            }
        )


@declare_process_block_class("IdealStateBlock", block_class=StateBlock)
class IdealTestBlockData(StateBlockData):
    variables_scaled = False
    constraints_scaled = False
    default_scaler = IdealTestBlockScaler
    CONFIG = ConfigBlock(implicit=True)

    def build(self):
        super(IdealTestBlockData, self).build()

        # Add an attribute to allow us to change the state variable definition
        self._state_var_switch = 1

        self.flow_mol_phase_comp = Var(
            self.params.phase_list, self.params.component_list, initialize=2
        )
        self.flow_mol_phase = Var(self.params.phase_list, initialize=2)
        self.flow_mol_comp = Var(self.params.component_list, initialize=2)
        self.flow_mol = Var(initialize=2)

        self.pressure = Var(initialize=1e5)
        self.temperature = Var(initialize=300)

        self.mole_frac_comp = Var(self.params.component_list, initialize=0.5)
        self.mole_frac_phase_comp = Var(
            self.params.phase_list, self.params.component_list, initialize=0.5
        )

        self.mass_frac_phase_comp = Var(
            self.params.phase_list, self.params.component_list, initialize=0.5
        )

        self.test_var = Var(initialize=1)
        self.test_var_comp = Var(self.params.component_list, initialize=1)
        self.test_var_phase = Var(self.params.phase_list, initialize=1)
        self.test_var_phase_comp = Var(
            self.params.phase_list, self.params.component_list, initialize=1
        )

        # Set some values to make sure partitioning is correct
        self.flow_mol_phase_comp["p1", "c1"] = 1
        self.flow_mol_phase_comp["p1", "c2"] = 2
        self.flow_mol_phase_comp["p2", "c1"] = 3
        self.flow_mol_phase_comp["p2", "c2"] = 4

        self.flow_mol_phase["p1"] = 5
        self.flow_mol_phase["p2"] = 6

        self.flow_mol_comp["c1"] = 7
        self.flow_mol_comp["c2"] = 8

        self.flow_mol = 9

        self.mole_frac_phase_comp["p1", "c1"] = 0.9
        self.mole_frac_phase_comp["p1", "c2"] = 0.7
        self.mole_frac_phase_comp["p2", "c1"] = 0.5
        self.mole_frac_phase_comp["p2", "c2"] = 0.3

        self.test_var_comp["c1"] = 2000
        self.test_var_comp["c2"] = 3000

        self.test_var_phase["p1"] = 4000
        self.test_var_phase["p2"] = 5000

        self.test_var_phase_comp["p1", "c1"] = 6000
        self.test_var_phase_comp["p1", "c2"] = 7000
        self.test_var_phase_comp["p2", "c1"] = 8000
        self.test_var_phase_comp["p2", "c2"] = 9000

    def define_state_vars(self):
        if self._state_var_switch == 1:
            return {"mole_frac_comp": self.mole_frac_comp}
        elif self._state_var_switch == 2:
            return {"mole_frac_phase_comp": self.mole_frac_phase_comp}
        elif self._state_var_switch == 3:
            return {"flow_mol_phase_comp": self.flow_mol_phase_comp}
        elif self._state_var_switch == 4:
            return {"flow_mol_phase": self.flow_mol_phase}
        elif self._state_var_switch == 5:
            return {"flow_mol_comp": self.flow_mol_comp}
        elif self._state_var_switch == 6:
            return {"temperature": self.temperature, "pressure": self.pressure}
        elif self._state_var_switch == 7:
            return {"test_var": self.test_var}


# -----------------------------------------------------------------------------
# Tests of Separator unit model ideal construction methods
@pytest.mark.build
class TestIdealConstruction(object):
    @pytest.mark.unit
    def test_phase_component(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert isinstance(m.fs.sep.outlet_1, Port)
        assert isinstance(m.fs.sep.outlet_2, Port)
        assert isinstance(m.fs.sep.outlet_3, Port)
        assert isinstance(m.fs.sep.outlet_4, Port)

        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p1", "c1"]) == 2.0
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p2", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.temperature[0]) == 300
        assert value(m.fs.sep.outlet_1.pressure[0]) == 1e5

        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p1", "c2"]) == 2.0
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p2", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_2.temperature[0]) == 300
        assert value(m.fs.sep.outlet_2.pressure[0]) == 1e5

        assert value(m.fs.sep.outlet_3.component_flow_phase[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_3.component_flow_phase[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_3.component_flow_phase[0, "p2", "c1"]) == 2.0
        assert value(m.fs.sep.outlet_3.component_flow_phase[0, "p2", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_3.temperature[0]) == 300
        assert value(m.fs.sep.outlet_3.pressure[0]) == 1e5

        assert value(m.fs.sep.outlet_4.component_flow_phase[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.component_flow_phase[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_4.component_flow_phase[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.component_flow_phase[0, "p2", "c2"]) == 2.0
        assert value(m.fs.sep.outlet_4.temperature[0]) == 300
        assert value(m.fs.sep.outlet_4.pressure[0]) == 1e5

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_phase(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert isinstance(m.fs.sep.outlet_1, Port)
        assert isinstance(m.fs.sep.outlet_2, Port)

        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p1", "c1"]) == 2.0
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p1", "c2"]) == 2.0
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p2", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.temperature[0]) == 300
        assert value(m.fs.sep.outlet_1.pressure[0]) == 1e5

        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p2", "c1"]) == 2.0
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p2", "c2"]) == 2.0
        assert value(m.fs.sep.outlet_2.temperature[0]) == 300
        assert value(m.fs.sep.outlet_2.pressure[0]) == 1e5

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_component(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert isinstance(m.fs.sep.outlet_1, Port)
        assert isinstance(m.fs.sep.outlet_2, Port)

        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p1", "c1"]) == 2.0
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p2", "c1"]) == 2.0
        assert value(m.fs.sep.outlet_1.component_flow_phase[0, "p2", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.temperature[0]) == 300
        assert value(m.fs.sep.outlet_1.pressure[0]) == 1e5

        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p1", "c2"]) == 2.0
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.component_flow_phase[0, "p2", "c2"]) == 2.0
        assert value(m.fs.sep.outlet_2.temperature[0]) == 300
        assert value(m.fs.sep.outlet_2.pressure[0]) == 1e5

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_ideal_w_no_ports(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
            construct_ports=False,
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_ideal_w_total_flow(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.totalFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_ideal_w_no_split_map(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.totalFlow,
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_phase_component_mismatch(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={("p1", "c1"): "outlet_1", ("p1", "c2"): "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_component_mismatch(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_phase_mismatch(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_split_map_mismatch(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = PhysicalParameterTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=1,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_mole_frac_w_component_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.mole_frac_comp[0, "c1"]) == 1
        assert value(m.fs.sep.outlet_1.mole_frac_comp[0, "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_comp[0, "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_comp[0, "c2"]) == 1

        eps = m.fs.sep.eps_frac
        assert m.fs.sep.outlet_1.mole_frac_comp[0, "c2"].expr is eps
        assert m.fs.sep.outlet_2.mole_frac_comp[0, "c1"].expr is eps
        assert m.fs.sep.outlet_1.mole_frac_comp[0, "c1"].expr is not eps
        assert m.fs.sep.outlet_2.mole_frac_comp[0, "c2"].expr is not eps

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_mole_frac_w_phase_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.mole_frac_comp[0, "c1"]) == 0.9
        assert value(m.fs.sep.outlet_1.mole_frac_comp[0, "c2"]) == 0.7
        assert value(m.fs.sep.outlet_2.mole_frac_comp[0, "c1"]) == 0.5
        assert value(m.fs.sep.outlet_2.mole_frac_comp[0, "c2"]) == 0.3

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_mole_frac_w_phase_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.mole_frac_comp[0, "c1"]) == 1
        assert value(m.fs.sep.outlet_1.mole_frac_comp[0, "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_comp[0, "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_comp[0, "c2"]) == 1
        assert value(m.fs.sep.outlet_3.mole_frac_comp[0, "c1"]) == 1
        assert value(m.fs.sep.outlet_3.mole_frac_comp[0, "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_4.mole_frac_comp[0, "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.mole_frac_comp[0, "c2"]) == 1

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_mole_frac_w_phase_split_no_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        # Delete mole_frac_phase_comp so that the fallback should fail
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].mole_frac_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_mole_frac_phase_w_component_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 2

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p1", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p2", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p1", "c2"]) == 1
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p2", "c2"]) == 1

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    @pytest.mark.parametrize("member", ["mole_frac_phase_comp", "mass_frac_phase_comp"])
    @pytest.mark.parametrize("phase, outlet", [("p1", "outlet_1"), ("p2", "outlet_2")])
    def test_phase_split_composition_over_time(
        self, monkeypatch, member, phase, outlet
    ):
        def define_state_vars(state):
            return {member: state.component(member)}

        monkeypatch.setattr(IdealTestBlockData, "define_state_vars", define_state_vars)
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False, time_set=[0, 1])
        m.fs.pp = IdealTestBlock()
        m.fs.sep = Separator(
            property_package=m.fs.pp,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        for t, fraction in [(0, 0.9), (1, 0.2)]:
            composition = m.fs.sep.mixed_state[t].component(member)
            composition[phase, "c1"] = fraction
            composition[phase, "c2"] = 1 - fraction

        fractions = getattr(m.fs.sep, outlet).vars[member]
        current = m.fs.sep.mixed_state[1].component(member)
        for j, expected in [("c1", 0.2), ("c2", 0.8)]:
            assert value(fractions[1, phase, j]) == pytest.approx(expected)
            assert fractions[1, phase, j].expr is current[phase, j]

    @pytest.mark.unit
    def test_mole_frac_phase_w_phase_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 2

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p1", "c1"]) == 0.9
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p1", "c2"]) == 0.7
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p2", "c1"]) == 0.5
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p2", "c2"]) == 0.3

        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p1", "c1"]) == 0.9
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p1", "c2"]) == 0.7
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p2", "c1"]) == 0.5
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p2", "c2"]) == 0.3

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_mole_frac_phase_w_phase_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 2

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p1", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p2", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.mole_frac_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p1", "c2"]) == 1
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.mole_frac_phase_comp[0, "p2", "c2"]) == 1

        assert value(m.fs.sep.outlet_3.mole_frac_phase_comp[0, "p1", "c1"]) == 1
        assert value(m.fs.sep.outlet_3.mole_frac_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_3.mole_frac_phase_comp[0, "p2", "c1"]) == 1
        assert value(m.fs.sep.outlet_3.mole_frac_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_4.mole_frac_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.mole_frac_phase_comp[0, "p1", "c2"]) == 1
        assert value(m.fs.sep.outlet_4.mole_frac_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.mole_frac_phase_comp[0, "p2", "c2"]) == 1

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_comp_w_phase_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 3

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p1", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p1", "c2"]) == 2
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_3.flow_mol_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_3.flow_mol_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_3.flow_mol_phase_comp[0, "p2", "c1"]) == 3
        assert value(m.fs.sep.outlet_3.flow_mol_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_4.flow_mol_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.flow_mol_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_4.flow_mol_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.flow_mol_phase_comp[0, "p2", "c2"]) == 4

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_comp_w_phase_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 3

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p1", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p1", "c2"]) == 2
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p2", "c1"]) == 3
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p2", "c2"]) == 4

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_comp_w_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 3

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p1", "c1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p1", "c2"]) == 1e-8
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p2", "c1"]) == 3
        assert value(m.fs.sep.outlet_1.flow_mol_phase_comp[0, "p2", "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p1", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p1", "c2"]) == 2
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p2", "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase_comp[0, "p2", "c2"]) == 4

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_w_phase_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 4

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_phase[0, "p1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_phase[0, "p2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_phase[0, "p1"]) == 2
        assert value(m.fs.sep.outlet_2.flow_mol_phase[0, "p2"]) == 1e-8

        assert value(m.fs.sep.outlet_3.flow_mol_phase[0, "p1"]) == 1e-8
        assert value(m.fs.sep.outlet_3.flow_mol_phase[0, "p2"]) == 3

        assert value(m.fs.sep.outlet_4.flow_mol_phase[0, "p1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.flow_mol_phase[0, "p2"]) == 4

        eps_flow = m.fs.sep.eps_flow
        assert m.fs.sep.outlet_1.flow_mol_phase[0, "p2"].expr is eps_flow
        assert m.fs.sep.outlet_2.flow_mol_phase[0, "p2"].expr is eps_flow
        assert m.fs.sep.outlet_3.flow_mol_phase[0, "p1"].expr is eps_flow
        assert m.fs.sep.outlet_4.flow_mol_phase[0, "p1"].expr is eps_flow
        assert m.fs.sep.outlet_1.flow_mol_phase[0, "p1"].expr is not eps_flow
        assert m.fs.sep.outlet_2.flow_mol_phase[0, "p1"].expr is not eps_flow
        assert m.fs.sep.outlet_3.flow_mol_phase[0, "p2"].expr is not eps_flow
        assert m.fs.sep.outlet_4.flow_mol_phase[0, "p2"].expr is not eps_flow

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_w_phase_comp_split_no_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 4
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].flow_mol_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_flow_phase_w_phase_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 4

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_phase[0, "p1"]) == 5
        assert value(m.fs.sep.outlet_1.flow_mol_phase[0, "p2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_phase[0, "p1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_phase[0, "p2"]) == 6

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_w_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 4

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_phase[0, "p1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_phase[0, "p2"]) == 3

        assert value(m.fs.sep.outlet_2.flow_mol_phase[0, "p1"]) == 2
        assert value(m.fs.sep.outlet_2.flow_mol_phase[0, "p2"]) == 4

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_phase_w_comp_split_no_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 4
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].flow_mol_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_flow_comp_w_phase_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 5

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_comp[0, "c1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_comp[0, "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_comp[0, "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_comp[0, "c2"]) == 2

        assert value(m.fs.sep.outlet_3.flow_mol_comp[0, "c1"]) == 3
        assert value(m.fs.sep.outlet_3.flow_mol_comp[0, "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_4.flow_mol_comp[0, "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_4.flow_mol_comp[0, "c2"]) == 4

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_comp_w_phase_comp_split_no_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 5
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].flow_mol_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_flow_comp_w_phase_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 5

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_comp[0, "c1"]) == 1
        assert value(m.fs.sep.outlet_1.flow_mol_comp[0, "c2"]) == 2

        assert value(m.fs.sep.outlet_2.flow_mol_comp[0, "c1"]) == 3
        assert value(m.fs.sep.outlet_2.flow_mol_comp[0, "c2"]) == 4

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_flow_comp_w_phase_split_no_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 5
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].flow_mol_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_flow_comp_w_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 5

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.flow_mol_comp[0, "c1"]) == 7
        assert value(m.fs.sep.outlet_1.flow_mol_comp[0, "c2"]) == 1e-8

        assert value(m.fs.sep.outlet_2.flow_mol_comp[0, "c1"]) == 1e-8
        assert value(m.fs.sep.outlet_2.flow_mol_comp[0, "c2"]) == 8

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_t_p(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 6

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.temperature[0]) == 300
        assert value(m.fs.sep.outlet_1.pressure[0]) == 1e5

        assert value(m.fs.sep.outlet_2.temperature[0]) == 300
        assert value(m.fs.sep.outlet_2.pressure[0]) == 1e5

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_general_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.test_var[0]) == 2000

        assert value(m.fs.sep.outlet_2.test_var[0]) == 3000

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_general_comp_split_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7
        m.fs.sep.mixed_state[0].del_component(m.fs.sep.mixed_state[0].test_var_comp)

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.test_var[0]) == 14000

        assert value(m.fs.sep.outlet_2.test_var[0]) == 16000

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_general_comp_split_fallback_fail(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.componentFlow,
            ideal_split_map={"c1": "outlet_1", "c2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7
        m.fs.sep.mixed_state[0].del_component(m.fs.sep.mixed_state[0].test_var_comp)
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].test_var_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_general_phase_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.test_var[0]) == 4000

        assert value(m.fs.sep.outlet_2.test_var[0]) == 5000

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_general_phase_split_fallback(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7
        m.fs.sep.mixed_state[0].del_component(m.fs.sep.mixed_state[0].test_var_phase)

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.test_var[0]) == 13000

        assert value(m.fs.sep.outlet_2.test_var[0]) == 17000

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_general_phase_split_fallback_fail(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=2,
            ideal_separation=True,
            split_basis=SplittingType.phaseFlow,
            ideal_split_map={"p1": "outlet_1", "p2": "outlet_2"},
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7
        m.fs.sep.mixed_state[0].del_component(m.fs.sep.mixed_state[0].test_var_phase)
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].test_var_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

    @pytest.mark.unit
    def test_general_phase_comp_split(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7

        m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)

        assert value(m.fs.sep.outlet_1.test_var[0]) == 6000
        assert value(m.fs.sep.outlet_2.test_var[0]) == 7000
        assert value(m.fs.sep.outlet_3.test_var[0]) == 8000
        assert value(m.fs.sep.outlet_4.test_var[0]) == 9000

        # No model-level variables or constraints are created,
        # so just check that no errors are raised and that
        # the mixed state block is scaled.
        scaler_obj = m.fs.sep.default_scaler()
        scaler_obj.scale_model(m.fs.sep)
        assert not hasattr(m.fs.sep, "scaling_factor")
        assert not hasattr(m.fs.sep, "scaling_hint")
        assert m.fs.sep.mixed_state[0].variables_scaled
        assert m.fs.sep.mixed_state[0].constraints_scaled

    @pytest.mark.unit
    def test_general_phase_comp_split_fallback_fail(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)
        m.fs.pp = IdealTestBlock()

        m.fs.sep = SeparatorFrame(
            property_package=m.fs.pp,
            num_outlets=4,
            ideal_separation=True,
            split_basis=SplittingType.phaseComponentFlow,
            ideal_split_map={
                ("p1", "c1"): "outlet_1",
                ("p1", "c2"): "outlet_2",
                ("p2", "c1"): "outlet_3",
                ("p2", "c2"): "outlet_4",
            },
        )

        m.fs.sep._get_property_package()
        m.fs.sep._get_indexing_sets()

        m.outlet_list = m.fs.sep.create_outlet_list()
        m.fs.sep.add_mixed_state_block()

        m.fs.sep.mixed_state[0]._state_var_switch = 7
        m.fs.sep.mixed_state[0].del_component(
            m.fs.sep.mixed_state[0].test_var_phase_comp
        )

        with pytest.raises(ConfigurationError):
            m.fs.sep.partition_outlet_flows(m.fs.sep.mixed_state, m.outlet_list)


# -----------------------------------------------------------------------------
class TestBTX_IdealSep(object):
    @pytest.fixture(scope="class")
    def btx(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock()

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.phaseFlow,
            ideal_separation=True,
            ideal_split_map={"Vap": "outlet_1", "Liq": "outlet_2"},
            has_phase_equilibrium=False,
        )

        m.fs.unit.inlet.flow_mol[0].fix(1)  # mol/s
        m.fs.unit.inlet.temperature[0].fix(368)  # K
        m.fs.unit.inlet.pressure[0].fix(101325)  # Pa

        m.fs.unit.inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        # Legacy property package, does not bound many variables which triggers
        # warnings for potential evaluation errors.
        # Fixing property package is out of scope for now.
        m.fs.unit.mixed_state[0.0].temperature_bubble.setlb(300)
        m.fs.unit.mixed_state[0.0].temperature_bubble.setub(550)
        m.fs.unit.mixed_state[0.0].temperature_dew.setlb(300)
        m.fs.unit.mixed_state[0.0].temperature_dew.setub(550)
        m.fs.unit.mixed_state[0.0]._temperature_equilibrium.setlb(300)
        m.fs.unit.mixed_state[0.0]._temperature_equilibrium.setub(550)
        m.fs.unit.mixed_state[0.0].pressure_sat_comp.setlb(1e4)
        m.fs.unit.mixed_state[0.0].pressure_sat_comp.setub(5e6)

        return m

    @pytest.mark.build
    @pytest.mark.unit
    def test_build(self, btx):
        assert hasattr(btx.fs.unit, "inlet")
        assert len(btx.fs.unit.inlet.vars) == 4
        assert hasattr(btx.fs.unit.inlet, "flow_mol")
        assert hasattr(btx.fs.unit.inlet, "mole_frac_comp")
        assert hasattr(btx.fs.unit.inlet, "temperature")
        assert hasattr(btx.fs.unit.inlet, "pressure")

        assert hasattr(btx.fs.unit, "outlet_1")
        assert len(btx.fs.unit.outlet_1.vars) == 4
        assert hasattr(btx.fs.unit.outlet_1, "flow_mol")
        assert hasattr(btx.fs.unit.outlet_1, "mole_frac_comp")
        assert hasattr(btx.fs.unit.outlet_1, "temperature")
        assert hasattr(btx.fs.unit.outlet_1, "pressure")

        assert hasattr(btx.fs.unit, "outlet_2")
        assert len(btx.fs.unit.outlet_2.vars) == 4
        assert hasattr(btx.fs.unit.outlet_2, "flow_mol")
        assert hasattr(btx.fs.unit.outlet_2, "mole_frac_comp")
        assert hasattr(btx.fs.unit.outlet_2, "temperature")
        assert hasattr(btx.fs.unit.outlet_2, "pressure")

        assert number_variables(btx) == 17
        assert number_total_constraints(btx) == 12
        assert number_unused_variables(btx) == 0

    @pytest.mark.component
    def test_structural_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_structural_warnings()

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_performance_contents(self, btx):
        perf_dict = btx.fs.unit._get_performance_contents()

        assert perf_dict is None

    @pytest.mark.ui
    @pytest.mark.unit
    def test_get_stream_table_contents(self, btx):
        stable = btx.fs.unit._get_stream_table_contents()

        expected = pandas.DataFrame.from_dict(
            {
                "Units": {
                    "flow_mol": getattr(pyunits.pint_registry, "mole/s"),
                    "mole_frac_comp benzene": getattr(
                        pyunits.pint_registry, "dimensionless"
                    ),
                    "mole_frac_comp toluene": getattr(
                        pyunits.pint_registry, "dimensionless"
                    ),
                    "temperature": getattr(pyunits.pint_registry, "K"),
                    "pressure": getattr(pyunits.pint_registry, "Pa"),
                },
                "inlet": {
                    "flow_mol": 1.00,
                    "mole_frac_comp benzene": 0.5,
                    "mole_frac_comp toluene": 0.5,
                    "temperature": 368,
                    "pressure": 101325,
                },
                "outlet_1": {
                    "flow_mol": 0.5,
                    "mole_frac_comp benzene": 0.5,
                    "mole_frac_comp toluene": 0.5,
                    "temperature": 368,
                    "pressure": 101325.0,
                },
                "outlet_2": {
                    "flow_mol": 0.5,
                    "mole_frac_comp benzene": 0.5,
                    "mole_frac_comp toluene": 0.5,
                    "temperature": 368,
                    "pressure": 101325.0,
                },
            }
        )

        pandas.testing.assert_frame_equal(stable, expected, rtol=1e-4, atol=1e-4)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_initialiszation(self, btx):
        btx.fs.unit.initialize()

        assert pytest.approx(1, abs=1e-4) == value(btx.fs.unit.mixed_state[0].flow_mol)
        assert pytest.approx(0.604, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].flow_mol_phase["Liq"]
        )
        assert pytest.approx(0.396, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].flow_mol_phase["Vap"]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            btx.fs.unit.mixed_state[0].temperature
        )
        assert pytest.approx(101325, abs=1e3) == value(
            btx.fs.unit.mixed_state[0].pressure
        )
        assert pytest.approx(0.412, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Liq", "benzene"]
        )
        assert pytest.approx(0.588, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Liq", "toluene"]
        )
        assert pytest.approx(0.634, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Vap", "benzene"]
        )
        assert pytest.approx(0.366, abs=1e-3) == value(
            btx.fs.unit.mixed_state[0].mole_frac_phase_comp["Vap", "toluene"]
        )

        assert degrees_of_freedom(btx) == 0

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solve(self, btx):
        results = solver.solve(btx)

        # Check for optimal solution
        assert check_optimal_termination(results)

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_solution(self, btx):
        assert pytest.approx(0.396, abs=1e-3) == value(btx.fs.unit.outlet_1.flow_mol[0])
        assert pytest.approx(368.0, abs=1e-1) == value(
            btx.fs.unit.outlet_1.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(btx.fs.unit.outlet_1.pressure[0])
        assert pytest.approx(0.634, abs=1e-3) == value(
            btx.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.366, abs=1e-3) == value(
            btx.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
        )

        assert pytest.approx(0.604, abs=1e-3) == value(btx.fs.unit.outlet_2.flow_mol[0])
        assert pytest.approx(368.0, abs=1e-1) == value(
            btx.fs.unit.outlet_2.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(btx.fs.unit.outlet_2.pressure[0])
        assert pytest.approx(0.412, abs=1e-3) == value(
            btx.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.588, abs=1e-3) == value(
            btx.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
        )

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_conservation(self, btx):
        assert (
            abs(
                value(
                    btx.fs.unit.inlet.flow_mol[0]
                    - btx.fs.unit.outlet_1.flow_mol[0]
                    - btx.fs.unit.outlet_2.flow_mol[0]
                )
            )
            <= 1e-5
        )

        assert (
            abs(
                value(
                    btx.fs.unit.inlet.flow_mol[0]
                    * btx.fs.unit.inlet.mole_frac_comp[0, "benzene"]
                    - btx.fs.unit.outlet_1.flow_mol[0]
                    * btx.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
                    - btx.fs.unit.outlet_2.flow_mol[0]
                    * btx.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
                )
            )
            <= 1e-5
        )

        assert (
            abs(
                value(
                    btx.fs.unit.inlet.flow_mol[0]
                    * btx.fs.unit.inlet.mole_frac_comp[0, "toluene"]
                    - btx.fs.unit.outlet_1.flow_mol[0]
                    * btx.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
                    - btx.fs.unit.outlet_2.flow_mol[0]
                    * btx.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
                )
            )
            <= 1e-5
        )

        # Assume energy conservation is covered by control volume tests

    @pytest.mark.solver
    @pytest.mark.skipif(solver is None, reason="Solver not available")
    @pytest.mark.component
    def test_numerical_issues(self, btx):
        dt = DiagnosticsToolbox(btx)
        dt.assert_no_numerical_warnings()


@pytest.mark.unit
def test_initialization_error():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)
    m.fs.pp = PhysicalParameterTestBlock()

    m.fs.sep = Separator(property_package=m.fs.pp)

    m.fs.sep.outlet_1_state[0].material_flow_mol.fix(10)
    m.fs.sep.outlet_2_state[0].material_flow_mol.fix(10)
    m.fs.sep.mixed_state[0].material_flow_mol.fix(100)

    m.fs.sep.split_fraction.fix()

    with pytest.raises(InitializationError):
        m.fs.sep.initialize()


class TestInitializersBTX_IdealSep:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock()

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.phaseFlow,
            ideal_separation=True,
            ideal_split_map={"Vap": "outlet_1", "Liq": "outlet_2"},
            has_phase_equilibrium=False,
        )

        m.fs.unit.inlet.flow_mol[0].fix(1)  # mol/s
        m.fs.unit.inlet.temperature[0].fix(368)  # K
        m.fs.unit.inlet.pressure[0].fix(101325)  # Pa

        m.fs.unit.inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        return m

    @pytest.mark.integration
    def test_separator_initializer(self, model):
        initializer = SeparatorInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(0.396, abs=1e-3) == value(
            model.fs.unit.outlet_1.flow_mol[0]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            model.fs.unit.outlet_1.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(
            model.fs.unit.outlet_1.pressure[0]
        )
        assert pytest.approx(0.634, abs=1e-3) == value(
            model.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.366, abs=1e-3) == value(
            model.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
        )

        assert pytest.approx(0.604, abs=1e-3) == value(
            model.fs.unit.outlet_2.flow_mol[0]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            model.fs.unit.outlet_2.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(
            model.fs.unit.outlet_2.pressure[0]
        )
        assert pytest.approx(0.412, abs=1e-3) == value(
            model.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.588, abs=1e-3) == value(
            model.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
        )

    @pytest.mark.integration
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(constraint_tolerance=2e-5)
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(0.396, abs=1e-3) == value(
            model.fs.unit.outlet_1.flow_mol[0]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            model.fs.unit.outlet_1.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(
            model.fs.unit.outlet_1.pressure[0]
        )
        assert pytest.approx(0.634, abs=1e-3) == value(
            model.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.366, abs=1e-3) == value(
            model.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
        )

        assert pytest.approx(0.604, abs=1e-3) == value(
            model.fs.unit.outlet_2.flow_mol[0]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            model.fs.unit.outlet_2.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(
            model.fs.unit.outlet_2.pressure[0]
        )
        assert pytest.approx(0.412, abs=1e-3) == value(
            model.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.588, abs=1e-3) == value(
            model.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
        )


class TestInitializersSapon:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = SaponificationParameterBlock()

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.totalFlow,
            outlet_list=["a", "B", "c"],
            ideal_separation=False,
            has_phase_equilibrium=False,
        )

        m.fs.unit.inlet.flow_vol.fix(1)
        m.fs.unit.inlet.conc_mol_comp[0, "H2O"].fix(55388.0)
        m.fs.unit.inlet.conc_mol_comp[0, "NaOH"].fix(100.0)
        m.fs.unit.inlet.conc_mol_comp[0, "EthylAcetate"].fix(100.0)
        m.fs.unit.inlet.conc_mol_comp[0, "SodiumAcetate"].fix(0.0)
        m.fs.unit.inlet.conc_mol_comp[0, "Ethanol"].fix(0.0)

        m.fs.unit.inlet.temperature.fix(303.15)
        m.fs.unit.inlet.pressure.fix(101325.0)

        m.fs.unit.split_fraction[0, "a"].fix(0.3)
        m.fs.unit.split_fraction[0, "B"].fix(0.5)

        return m

    @pytest.mark.integration
    def test_separator_initializer(self, model):
        initializer = SeparatorInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(0.3, abs=1e-5) == value(model.fs.unit.a.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(model.fs.unit.a.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(model.fs.unit.a.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            model.fs.unit.a.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "Ethanol"]
        )

        assert pytest.approx(0.5, abs=1e-5) == value(model.fs.unit.B.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(model.fs.unit.B.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(model.fs.unit.B.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            model.fs.unit.B.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "Ethanol"]
        )

        assert pytest.approx(0.2, abs=1e-5) == value(model.fs.unit.c.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(model.fs.unit.c.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(model.fs.unit.c.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            model.fs.unit.c.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "Ethanol"]
        )

    @pytest.mark.integration
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(constraint_tolerance=2e-5)
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(0.3, abs=1e-5) == value(model.fs.unit.a.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(model.fs.unit.a.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(model.fs.unit.a.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            model.fs.unit.a.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.a.conc_mol_comp[0, "Ethanol"]
        )

        assert pytest.approx(0.5, abs=1e-5) == value(model.fs.unit.B.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(model.fs.unit.B.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(model.fs.unit.B.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            model.fs.unit.B.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.B.conc_mol_comp[0, "Ethanol"]
        )

        assert pytest.approx(0.2, abs=1e-5) == value(model.fs.unit.c.flow_vol[0])
        assert pytest.approx(101325.0, abs=1e-2) == value(model.fs.unit.c.pressure[0])
        assert pytest.approx(303.15, abs=1e-2) == value(model.fs.unit.c.temperature[0])
        assert pytest.approx(55388, abs=1e0) == value(
            model.fs.unit.c.conc_mol_comp[0, "H2O"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "NaOH"]
        )
        assert pytest.approx(100.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "EthylAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "SodiumAcetate"]
        )
        assert pytest.approx(0.0, abs=1e-3) == value(
            model.fs.unit.c.conc_mol_comp[0, "Ethanol"]
        )


class TestInitializersBTX:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = BTXParameterBlock(
            valid_phase=("Liq", "Vap"), activity_coeff_model="Ideal"
        )

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.phaseFlow,
            ideal_separation=False,
            has_phase_equilibrium=True,
        )

        m.fs.unit.inlet.flow_mol[0].fix(1)  # mol/s
        m.fs.unit.inlet.temperature[0].fix(368)  # K
        m.fs.unit.inlet.pressure[0].fix(101325)  # Pa
        m.fs.unit.inlet.mole_frac_comp[0, "benzene"].fix(0.5)
        m.fs.unit.inlet.mole_frac_comp[0, "toluene"].fix(0.5)

        m.fs.unit.split_fraction[0, "outlet_1", "Vap"].fix(0.8)
        m.fs.unit.split_fraction[0, "outlet_2", "Liq"].fix(0.8)

        return m

    @pytest.mark.integration
    def test_separator_initializer(self, model):
        initializer = SeparatorInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(0.438, abs=1e-3) == value(
            model.fs.unit.outlet_1.flow_mol[0]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            model.fs.unit.outlet_1.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(
            model.fs.unit.outlet_1.pressure[0]
        )
        assert pytest.approx(0.573, abs=1e-3) == value(
            model.fs.unit.outlet_1.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.427, abs=1e-3) == value(
            model.fs.unit.outlet_1.mole_frac_comp[0, "toluene"]
        )

        assert pytest.approx(0.562, abs=1e-3) == value(
            model.fs.unit.outlet_2.flow_mol[0]
        )
        assert pytest.approx(368.0, abs=1e-1) == value(
            model.fs.unit.outlet_2.temperature[0]
        )
        assert pytest.approx(101325, abs=1e3) == value(
            model.fs.unit.outlet_2.pressure[0]
        )
        assert pytest.approx(0.443, abs=1e-3) == value(
            model.fs.unit.outlet_2.mole_frac_comp[0, "benzene"]
        )
        assert pytest.approx(0.557, abs=1e-3) == value(
            model.fs.unit.outlet_2.mole_frac_comp[0, "toluene"]
        )

    # TODO: BT Initializer cannot solve this - note that even the
    # hierarchical routine cannot solve with the BT solver.


class TestInitializersIAPWS:
    @pytest.fixture
    def model(self):
        m = ConcreteModel()
        m.fs = FlowsheetBlock(dynamic=False)

        m.fs.properties = iapws95.Iapws95ParameterBlock()

        m.fs.unit = Separator(
            property_package=m.fs.properties,
            material_balance_type=MaterialBalanceType.componentPhase,
            split_basis=SplittingType.componentFlow,
            num_outlets=3,
            ideal_separation=False,
            has_phase_equilibrium=False,
        )

        m.fs.unit.inlet.flow_mol[0].set_value(100)
        m.fs.unit.inlet.enth_mol[0].set_value(5000)
        m.fs.unit.inlet.pressure[0].set_value(101325)

        m.fs.unit.split_fraction[0, "outlet_1", "H2O"].fix(0.4)
        m.fs.unit.split_fraction[0, "outlet_2", "H2O"].fix(0.5)

        return m

    @pytest.mark.component
    def test_separator_initializer(self, model):
        initializer = SeparatorInitializer()
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(40, abs=1e-3) == value(model.fs.unit.outlet_1.flow_mol[0])
        assert pytest.approx(50, abs=1e-3) == value(model.fs.unit.outlet_2.flow_mol[0])
        assert pytest.approx(10, abs=1e-3) == value(model.fs.unit.outlet_3.flow_mol[0])

        assert pytest.approx(5000, abs=1e0) == value(model.fs.unit.outlet_1.enth_mol[0])
        assert pytest.approx(5000, abs=1e0) == value(model.fs.unit.outlet_2.enth_mol[0])
        assert pytest.approx(5000, abs=1e0) == value(model.fs.unit.outlet_3.enth_mol[0])

        assert pytest.approx(101325, abs=1e2) == value(
            model.fs.unit.outlet_1.pressure[0]
        )
        assert pytest.approx(101325, abs=1e2) == value(
            model.fs.unit.outlet_2.pressure[0]
        )
        assert pytest.approx(101325, abs=1e2) == value(
            model.fs.unit.outlet_3.pressure[0]
        )

        assert not model.fs.unit.inlet.flow_mol[0].fixed
        assert not model.fs.unit.inlet.enth_mol[0].fixed
        assert not model.fs.unit.inlet.pressure[0].fixed

    @pytest.mark.component
    def test_block_triangularization(self, model):
        initializer = BlockTriangularizationInitializer(
            calculate_variable_options={
                "diff_mode": differentiate.Modes.reverse_numeric
            },
            constraint_tolerance=2e-5,
        )
        initializer.initialize(model.fs.unit)

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert initializer.summary[model.fs.unit]["status"] == InitializationStatus.Ok

        assert pytest.approx(40, abs=1e-3) == value(model.fs.unit.outlet_1.flow_mol[0])
        assert pytest.approx(50, abs=1e-3) == value(model.fs.unit.outlet_2.flow_mol[0])
        assert pytest.approx(10, abs=1e-3) == value(model.fs.unit.outlet_3.flow_mol[0])

        assert pytest.approx(5000, abs=1e0) == value(model.fs.unit.outlet_1.enth_mol[0])
        assert pytest.approx(5000, abs=1e0) == value(model.fs.unit.outlet_2.enth_mol[0])
        assert pytest.approx(5000, abs=1e0) == value(model.fs.unit.outlet_3.enth_mol[0])

        assert pytest.approx(101325, abs=1e2) == value(
            model.fs.unit.outlet_1.pressure[0]
        )
        assert pytest.approx(101325, abs=1e2) == value(
            model.fs.unit.outlet_2.pressure[0]
        )
        assert pytest.approx(101325, abs=1e2) == value(
            model.fs.unit.outlet_3.pressure[0]
        )

        assert not model.fs.unit.inlet.flow_mol[0].fixed
        assert not model.fs.unit.inlet.enth_mol[0].fixed
        assert not model.fs.unit.inlet.pressure[0].fixed


# -----------------------------------------------------------------------------
# Li-Co Diafiltration example - only material balances
@declare_process_block_class("LiCoParameters")
class LiCoParameterData(PhysicalParameterBlock):
    def build(self):
        super().build()

        self.phase1 = Phase()

        self.solvent = Component()
        self.Li = Component()
        self.Co = Component()

        self._state_block_class = LiCoStateBlock

    @classmethod
    def define_metadata(cls, obj):
        obj.add_default_units(
            {
                "time": pyunits.hour,
                "length": pyunits.m,
                "mass": pyunits.kg,
                "amount": pyunits.mol,
                "temperature": pyunits.K,
            }
        )


class LiCoSBlockBase(StateBlock):
    def fix_initialization_states(blk):
        return fix_state_vars(blk)


@declare_process_block_class("LiCoStateBlock", block_class=LiCoSBlockBase)
class LiCoStateBlock1Data(StateBlockData):
    CONFIG = ConfigBlock(implicit=True)

    def build(self):
        super().build()

        self.flow_vol = Var(
            units=pyunits.m**3 / pyunits.hour,
            bounds=(1e-8, None),
        )
        self.conc_mass_solute = Var(
            ["Li", "Co"],
            units=pyunits.kg / pyunits.m**3,
            bounds=(1e-8, None),
        )

    def get_material_flow_terms(self, p, j):
        if j == "solvent":
            # Assume constant density of pure water
            return self.flow_vol * 1000 * pyunits.kg / pyunits.m**3
        else:
            return self.flow_vol * self.conc_mass_solute[j]

    def get_material_flow_basis(self):
        return MaterialFlowBasis.mass

    def define_state_vars(self):
        return {
            "flow_vol": self.flow_vol,
            "conc_mass_solute": self.conc_mass_solute,
        }


@pytest.mark.integration
def test_material_only():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = LiCoParameters()

    m.fs.sep = Separator(
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentPhase,
        split_basis=SplittingType.totalFlow,
        num_outlets=2,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
        ideal_separation=False,
        has_phase_equilibrium=False,
    )

    m.fs.sep.inlet.flow_vol[0].fix(10)
    m.fs.sep.inlet.conc_mass_solute[0, "Li"].fix(2)
    m.fs.sep.inlet.conc_mass_solute[0, "Co"].fix(3)

    m.fs.sep.split_fraction[0, "outlet_1"].fix(0.4)

    assert degrees_of_freedom(m) == 0

    initializer = SeparatorInitializer()
    initializer.initialize(m.fs.sep)

    assert initializer.summary[m.fs.sep]["status"] == InitializationStatus.Ok

    assert value(m.fs.sep.outlet_1.flow_vol[0]) == pytest.approx(4, rel=1e-6)
    assert value(m.fs.sep.outlet_2.flow_vol[0]) == pytest.approx(6, rel=1e-6)

    assert value(m.fs.sep.outlet_1.conc_mass_solute[0, "Li"]) == pytest.approx(
        2, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_solute[0, "Co"]) == pytest.approx(
        3, rel=1e-6
    )

    assert value(m.fs.sep.outlet_2.conc_mass_solute[0, "Li"]) == pytest.approx(
        2, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_solute[0, "Co"]) == pytest.approx(
        3, rel=1e-6
    )


# -----------------------------------------------------------------------------
# Inherent reaction case
# -----------------------------------------------------------------------------
@pytest.mark.component
@pytest.mark.solver
def test_total_flow_w_inherent_rxns():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = LeachSolutionParameters()

    m.fs.sep = Separator(
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentPhase,
        split_basis=SplittingType.totalFlow,
        num_outlets=2,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
        ideal_separation=False,
        has_phase_equilibrium=False,
    )

    m.fs.sep.inlet.flow_vol[0].fix(10)
    m.fs.sep.inlet.conc_mass_comp[0, "H2O"].fix(1e6 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "H"].fix(57.54848 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "HSO4"].fix(4117.798 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "SO4"].fix(724.6539 * pyunits.mg / pyunits.L)

    m.fs.sep.split_fraction[0, "outlet_1"].fix(0.4)

    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)

    initializer = BlockTriangularizationInitializer()
    initializer.initialize(m.fs.sep)

    results = solver.solve(m)
    assert check_optimal_termination(results)

    assert initializer.summary[m.fs.sep]["status"] == InitializationStatus.Ok

    assert value(m.fs.sep.outlet_1.flow_vol[0]) == pytest.approx(4, rel=1e-6)
    assert value(m.fs.sep.outlet_2.flow_vol[0]) == pytest.approx(6, rel=1e-6)

    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_1", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)
    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_2", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)


@pytest.mark.component
@pytest.mark.solver
def test_component_flow_w_inherent_rxns():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = LeachSolutionParameters()

    m.fs.sep = Separator(
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentPhase,
        split_basis=SplittingType.componentFlow,
        num_outlets=2,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
        ideal_separation=False,
        has_phase_equilibrium=False,
    )

    m.fs.sep.inlet.flow_vol[0].fix(10)
    m.fs.sep.inlet.conc_mass_comp[0, "H2O"].fix(1e6 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "H"].fix(57.54848 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "HSO4"].fix(4117.798 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "SO4"].fix(724.6539 * pyunits.mg / pyunits.L)

    m.fs.sep.split_fraction[0, "outlet_1", :].fix(0.4)

    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)

    initializer = BlockTriangularizationInitializer()
    initializer.initialize(m.fs.sep)

    results = solver.solve(m)
    assert check_optimal_termination(results)

    assert initializer.summary[m.fs.sep]["status"] == InitializationStatus.Ok

    assert value(m.fs.sep.outlet_1.flow_vol[0]) == pytest.approx(4, rel=1e-6)
    assert value(m.fs.sep.outlet_2.flow_vol[0]) == pytest.approx(6, rel=1e-6)

    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_1", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)
    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_2", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)


@pytest.mark.component
@pytest.mark.solver
def test_phase_flow_w_inherent_rxns():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = LeachSolutionParameters()

    m.fs.sep = Separator(
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentPhase,
        split_basis=SplittingType.phaseFlow,
        num_outlets=2,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
        ideal_separation=False,
        has_phase_equilibrium=False,
    )

    m.fs.sep.inlet.flow_vol[0].fix(10)
    m.fs.sep.inlet.conc_mass_comp[0, "H2O"].fix(1e6 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "H"].fix(57.54848 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "HSO4"].fix(4117.798 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "SO4"].fix(724.6539 * pyunits.mg / pyunits.L)

    m.fs.sep.split_fraction[0, "outlet_1", :].fix(0.4)

    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)

    initializer = BlockTriangularizationInitializer()
    initializer.initialize(m.fs.sep)

    results = solver.solve(m)
    assert check_optimal_termination(results)

    assert initializer.summary[m.fs.sep]["status"] == InitializationStatus.Ok

    assert value(m.fs.sep.outlet_1.flow_vol[0]) == pytest.approx(4, rel=1e-6)
    assert value(m.fs.sep.outlet_2.flow_vol[0]) == pytest.approx(6, rel=1e-6)

    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_1", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)
    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_2", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)

    jac, _ = get_jacobian(m, scaled=False)
    assert (jacobian_cond(jac=jac, scaled=False)) == pytest.approx(6.11018e11, rel=1e-3)

    scaler_object = m.fs.sep.default_scaler()
    scaler_object.scale_model(m.fs.sep)  # , submodel_scalers=submodel_scalers)

    sm = TransformationFactory("core.scale_model").create_using(m, rename=False)
    jac, _ = get_jacobian(sm, scaled=False)
    assert (jacobian_cond(jac=jac, scaled=False)) == pytest.approx(5.0297e4, rel=1e-3)


@pytest.mark.component
@pytest.mark.solver
def test_phase_component_flow_w_inherent_rxns():
    m = ConcreteModel()
    m.fs = FlowsheetBlock(dynamic=False)

    m.fs.properties = LeachSolutionParameters()

    m.fs.sep = Separator(
        property_package=m.fs.properties,
        material_balance_type=MaterialBalanceType.componentPhase,
        split_basis=SplittingType.phaseComponentFlow,
        num_outlets=2,
        energy_split_basis=EnergySplittingType.none,
        momentum_balance_type=MomentumBalanceType.none,
        ideal_separation=False,
        has_phase_equilibrium=False,
    )

    m.fs.sep.inlet.flow_vol[0].fix(10)
    m.fs.sep.inlet.conc_mass_comp[0, "H2O"].fix(1e6 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "H"].fix(57.54848 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "HSO4"].fix(4117.798 * pyunits.mg / pyunits.L)
    m.fs.sep.inlet.conc_mass_comp[0, "SO4"].fix(724.6539 * pyunits.mg / pyunits.L)

    m.fs.sep.split_fraction[0, "outlet_1", ...].fix(0.4)

    assert degrees_of_freedom(m) == 0
    assert_units_consistent(m)

    initializer = BlockTriangularizationInitializer()
    initializer.initialize(m.fs.sep)

    results = solver.solve(m)
    assert check_optimal_termination(results)

    assert initializer.summary[m.fs.sep]["status"] == InitializationStatus.Ok

    assert value(m.fs.sep.outlet_1.flow_vol[0]) == pytest.approx(4, rel=1e-6)
    assert value(m.fs.sep.outlet_2.flow_vol[0]) == pytest.approx(6, rel=1e-6)

    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_1.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H2O"]) == pytest.approx(
        1e6, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "H"]) == pytest.approx(
        57.54848, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "HSO4"]) == pytest.approx(
        4117.798, rel=1e-6
    )
    assert value(m.fs.sep.outlet_2.conc_mass_comp[0, "SO4"]) == pytest.approx(
        724.6539, rel=1e-6
    )

    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_1", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)
    assert value(
        m.fs.sep.inherent_reaction_extent[0, "outlet_2", "Ka2"]
    ) == pytest.approx(0, abs=1e-6)

    jac, _ = get_jacobian(m, scaled=False)
    assert (jacobian_cond(jac=jac, scaled=False)) == pytest.approx(6.11018e11, rel=1e-3)

    scaler_object = m.fs.sep.default_scaler()
    scaler_object.scale_model(m.fs.sep)  # , submodel_scalers=submodel_scalers)

    sm = TransformationFactory("core.scale_model").create_using(m, rename=False)
    jac, _ = get_jacobian(sm, scaled=False)
    assert (jacobian_cond(jac=jac, scaled=False)) == pytest.approx(6.5233e4, rel=1e-3)
