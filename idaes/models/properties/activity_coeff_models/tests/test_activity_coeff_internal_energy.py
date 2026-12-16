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
"""Internal energy and density tests for activity coefficient property packages."""

import pytest
from pyomo.environ import ConcreteModel, value
from pyomo.util.calc_var_value import calculate_variable_from_constraint
from pyomo.util.check_units import assert_units_consistent

from idaes.core.util.constants import Constants as const
from idaes.core.util import scaling as iscale
from idaes.models.properties.activity_coeff_models.BTX_activity_coeff_VLE import (
    BTXParameterBlock,
)
from idaes.models.properties.activity_coeff_models.methane_combustion_ideal import (
    MethaneParameterBlock,
)


@pytest.mark.unit
@pytest.mark.parametrize("state_vars", ["FTPz", "FcTP"])
@pytest.mark.parametrize(
    "package, phases, temperature",
    [
        (BTXParameterBlock, "Vap", 368),
        (BTXParameterBlock, "Liq", 368),
        (BTXParameterBlock, ("Liq", "Vap"), 368),
        (MethaneParameterBlock, "Vap", 1500),
    ],
)
def test_internal_energy(package, phases, temperature, state_vars):
    m = ConcreteModel()
    m.params = package(valid_phase=phases, state_vars=state_vars)
    m.state = m.params.build_state_block(
        [0], defined_state=True, has_phase_equilibrium=False
    )
    s = m.state[0]
    s.temperature.set_value(temperature)
    rt = value(const.gas_constant * s.temperature)
    n = len(m.params.component_list)

    s.calculate_scaling_factors()
    assert not s.is_property_constructed("dens_mol")

    for p in m.params.phase_list:
        energy_density = s.get_energy_density_terms(p)
        assert value(s.dens_mol[p]) > 0
        for i, j in enumerate(m.params.component_list, 1):
            x = 2 * i / (n * (n + 1))
            s.mole_frac_phase_comp[p, j].set_value(x)
            calculate_variable_from_constraint(
                s.enth_mol_phase_comp[p, j], s.eq_enth_mol_phase_comp[p, j]
            )
        calculate_variable_from_constraint(s.enth_mol_phase[p], s.eq_enth_mol_phase[p])

        for pressure in (101325, 250000):
            s.pressure.set_value(pressure)
            calculate_variable_from_constraint(
                s.dens_mol[p], s.density_mol_calculation[p]
            )
            rho = value(s.dens_mol[p])
            if p == "Vap":
                assert rho * rt == pytest.approx(pressure)
                pv = rt
            else:
                assert rho == pytest.approx(11100)
                pv = pressure / rho

            for j in m.params.component_list:
                calculate_variable_from_constraint(
                    s.energy_internal_mol_phase_comp[p, j],
                    s.eq_energy_internal_mol_phase_comp[p, j],
                )
                assert value(
                    s.enth_mol_phase_comp[p, j] - s.energy_internal_mol_phase_comp[p, j]
                ) == pytest.approx(pv)
                assert value(s.get_material_density_terms(p, j)) == pytest.approx(
                    rho * value(s.mole_frac_phase_comp[p, j])
                )

            calculate_variable_from_constraint(
                s.energy_internal_mol_phase[p], s.eq_energy_internal_mol_phase[p]
            )
            h = value(s.enth_mol_phase[p])
            assert h - value(s.energy_internal_mol_phase[p]) == pytest.approx(pv)
            assert value(energy_density) == pytest.approx(rho * h - pressure)

    assert_units_consistent(m)
    assert m.params.get_default_scaling("dens_mol") == 1
    for i, p in enumerate(m.params.phase_list, 1):
        iscale.set_scaling_factor(s.dens_mol[p], i * 0.01)
    s.calculate_scaling_factors()
    for p, con in s.density_mol_calculation.items():
        assert iscale.get_constraint_transform_applied_scaling_factor(
            con
        ) == iscale.get_scaling_factor(s.dens_mol[p])
