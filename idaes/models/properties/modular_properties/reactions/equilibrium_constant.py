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
Methods for calculating equilibrium constants
"""

# TODO: Missing docstrings
# pylint: disable=missing-function-docstring

# TODO: Look into protected access issues
# pylint: disable=protected-access

from pyomo.core.base.units_container import InconsistentUnitsError
from pyomo.environ import exp, log, Var, units as pyunits, value
from pyomo.util.check_units import check_units_equivalent

from idaes.models.properties.modular_properties.base.utility import ConcentrationForm
from idaes.core.util.misc import set_param_from_config
from idaes.core.util.constants import Constants as c
from idaes.core.util.exceptions import BurntToast, ConfigurationError
from idaes.core.scaling import CustomScalerBase
from .dh_rxn import constant_dh_rxn


# -----------------------------------------------------------------------------
# Constant Keq
class ConstantKeqScaler(CustomScalerBase):
    """
    Scaler object for the ConstantKeq method for calculating
    the equilibrium constant
    """

    def variable_scaling_routine(
        self,
        model,
        reaction,
        overwrite: bool = False,
    ):
        rblock = getattr(model.params, "reaction_" + reaction)
        if model.is_property_constructed("k_eq"):
            self.set_component_scaling_factor(
                model.k_eq[reaction],
                scaling_factor=1 / value(rblock.k_eq_ref),
                overwrite=overwrite,
            )
        if model.is_property_constructed("log_k_eq"):
            # Log variables well-scaled by default
            self.set_component_scaling_factor(
                model.log_k_eq[reaction], scaling_factor=1, overwrite=overwrite
            )

    def constraint_scaling_routine(self, model, reaction, overwrite: bool = False):
        if model.is_property_constructed("log_k_eq_constraint"):
            # log constraint is well scaled by default
            self.set_component_scaling_factor(
                model.log_k_eq_constraint[reaction], 1, overwrite=overwrite
            )


class ConstantKeq:
    """Methods for invariant equilibrium constant."""

    default_scaler = ConstantKeqScaler

    @staticmethod
    def build_parameters(rblock, config):
        parent = rblock.parent_block()
        units = parent.get_metadata().derived_units

        c_form = config.concentration_form
        if c_form is None:
            raise ConfigurationError(
                "{} concentration_form configuration argument was not set. "
                "Please ensure that this argument is included in your "
                "configuration dict.".format(rblock.name)
            )
        elif (
            c_form == ConcentrationForm.moleFraction
            or c_form == ConcentrationForm.massFraction
            or c_form == ConcentrationForm.activity
        ):
            e_units = pyunits.dimensionless
        else:
            order = 0

            try:
                # This will work for Reaction Packages
                pc_set = parent.config.property_package._phase_component_set
            except AttributeError:
                # Need to allow for inherent reactions in Property Packages
                if not parent._electrolyte:
                    # In most cases ,should have _phase_component_set
                    pc_set = parent._phase_component_set
                else:
                    # However, for electrolytes need true species set
                    pc_set = parent.true_phase_component_set

            for p, j in pc_set:
                order += rblock.reaction_order[p, j].value

            if c_form == ConcentrationForm.molarity:
                c_units = units.DENSITY_MOLE
            elif c_form == ConcentrationForm.molality:
                c_units = units.AMOUNT * units.MASS**-1
            elif c_form == ConcentrationForm.partialPressure:
                c_units = units.PRESSURE
            else:
                raise BurntToast(
                    "{} received unrecognised ConcentrationForm ({}). "
                    "This should not happen - please contact the IDAES "
                    "developers with this bug.".format(rblock.name, c_form)
                )

            e_units = c_units**order

        rblock.k_eq_ref = Var(
            doc="Equilibrium constant at reference state", units=e_units
        )
        set_param_from_config(rblock, param="k_eq_ref", config=config)

    @staticmethod
    def return_expression(b, rblock, r_idx, T):
        return rblock.k_eq_ref

    @staticmethod
    def return_log_expression(b, rblock, r_idx, T):
        units = pyunits.get_units(rblock.k_eq_ref)
        if units is None or units == pyunits.dimensionless:
            expr = rblock.k_eq_ref
        else:
            expr = rblock.k_eq_ref / units
        return b.log_k_eq[r_idx] == log(expr)

    @staticmethod
    def calculate_scaling_factors(b, rblock):
        return 1 / value(rblock.k_eq_ref)


def _molar_heat_of_reaction(rblock, method, dh_rxn):
    units = rblock.parent_block().get_metadata().derived_units
    if check_units_equivalent(dh_rxn, units.ENERGY_MOLE):
        return dh_rxn
    try:
        return pyunits.convert(dh_rxn, to_units=units.ENERGY_MOLE)
    except InconsistentUnitsError as err:
        raise ConfigurationError(
            f"{rblock.name} {method.__name__} requires a molar heat of reaction "
            f"(energy per mole), received {pyunits.get_units(dh_rxn)}."
        ) from err


# -----------------------------------------------------------------------------
# van't Hoff equation (constant dh_rxn)
class van_t_hoff:
    """Methods for equilibrium constant using van t'Hoff equation"""

    # Just like the old scaling tools, use 1/K_ref as the
    # scaling factor for K_eq
    default_scaler = ConstantKeqScaler

    @staticmethod
    def build_parameters(rblock, config):
        parent = rblock.parent_block()
        units = parent.get_metadata().derived_units

        c_form = config.concentration_form
        if c_form is None:
            raise ConfigurationError(
                "{} concentration_form configuration argument was not set. "
                "Please ensure that this argument is included in your "
                "configuration dict.".format(rblock.name)
            )
        elif (
            c_form == ConcentrationForm.moleFraction
            or c_form == ConcentrationForm.massFraction
            or c_form == ConcentrationForm.activity
        ):
            e_units = pyunits.dimensionless
        else:
            order = 0

            try:
                # This will work for Reaction Packages
                pc_set = parent.config.property_package._phase_component_set
            except AttributeError:
                # Need to allow for inherent reactions in Property Packages
                if not parent._electrolyte:
                    # In most cases ,should have _phase_component_set
                    pc_set = parent._phase_component_set
                else:
                    # However, for electrolytes need true species set
                    pc_set = parent.true_phase_component_set

            for p, j in pc_set:
                order += rblock.reaction_order[p, j].value

            if c_form == ConcentrationForm.molarity:
                c_units = units.DENSITY_MOLE
            elif c_form == ConcentrationForm.molality:
                c_units = units.AMOUNT * units.MASS**-1
            elif c_form == ConcentrationForm.partialPressure:
                c_units = units.PRESSURE
            else:
                raise BurntToast(
                    "{} received unrecognised ConcentrationForm ({}). "
                    "This should not happen - please contact the IDAES "
                    "developers with this bug.".format(rblock.name, c_form)
                )

            e_units = c_units**order

        rblock.k_eq_ref = Var(
            doc="Equilibrium constant at reference state", units=e_units
        )
        set_param_from_config(rblock, param="k_eq_ref", config=config)

        rblock.T_eq_ref = Var(
            doc="Reference temperature for equilibrium constant",
            units=units.TEMPERATURE,
        )
        set_param_from_config(rblock, param="T_eq_ref", config=config)

    @staticmethod
    def return_expression(b, rblock, r_idx, T):
        units = pyunits.get_units(rblock.k_eq_ref)
        if units is None or units is pyunits.dimensionless:
            return exp(b.log_k_eq[r_idx])
        else:
            return exp(b.log_k_eq[r_idx]) * units

    @staticmethod
    def return_log_expression(b, rblock, r_idx, T):
        units = rblock.parent_block().get_metadata().derived_units

        k_units = pyunits.get_units(rblock.k_eq_ref)

        if k_units is None or k_units is pyunits.dimensionless:
            l_keq_ref = log(rblock.k_eq_ref)
        else:
            l_keq_ref = log(rblock.k_eq_ref / k_units)

        return (b.log_k_eq[r_idx] - l_keq_ref) == (
            -_molar_heat_of_reaction(rblock, van_t_hoff, b.dh_rxn[r_idx])
            / pyunits.convert(c.gas_constant, to_units=units.GAS_CONSTANT)
            * (1 / T - 1 / rblock.T_eq_ref)
        )

    @staticmethod
    def calculate_scaling_factors(b, rblock):
        return 1 / value(rblock.k_eq_ref)


# -----------------------------------------------------------------------------
# Constant dh_rxn and ds_rxn
class GibbsEnergyScaler(CustomScalerBase):
    """
    Scaler class for the gibbs_energy method for computing equilibrium constants
    """

    def variable_scaling_routine(self, model, reaction, overwrite: bool = False):
        rblock = getattr(model.params, "reaction_" + reaction)
        if model.is_property_constructed("k_eq"):
            units = model.parent_block().get_metadata().derived_units
            R = pyunits.convert(c.gas_constant, to_units=units.GAS_CONSTANT)

            keq_val = value(
                exp(-rblock.dh_rxn_ref / (R * rblock.T_eq_ref) + rblock.ds_rxn_ref / R)
                * rblock._keq_units
            )
            self.set_component_scaling_factor(
                model.k_eq[reaction], 1 / keq_val, overwrite=overwrite
            )
        if model.is_property_constructed("log_k_eq"):
            # Log variables well-scaled by default
            self.set_scaling_factor(model.log_k_eq[reaction], 1)

    def constraint_scaling_routine(self, model, reaction, overwrite: bool = False):
        # No constraints generated
        if model.is_property_constructed("log_k_eq_constraint"):
            # log constraint is well scaled by default
            self.set_component_scaling_factor(
                model.log_k_eq_constraint[reaction], 1, overwrite=overwrite
            )


class gibbs_energy:
    """Methods for equilibrium constant based of constant heat and entropy of reaction."""

    default_scaler = GibbsEnergyScaler

    @staticmethod
    def build_parameters(rblock, config):
        parent = rblock.parent_block()
        units = parent.get_metadata().derived_units

        c_form = config.concentration_form
        if c_form is None:
            raise ConfigurationError(
                "{} concentration_form configuration argument was not set. "
                "Please ensure that this argument is included in your "
                "configuration dict.".format(rblock.name)
            )
        elif not (
            c_form == ConcentrationForm.moleFraction
            or c_form == ConcentrationForm.activity
        ):
            raise ConfigurationError(
                "{} calculation of equilibrium constant based on Gibbs energy "
                "is only supported for mole fraction or activity forms. "
                "Currently selected form: {}".format(rblock.name, c_form)
            )

        # Check that heat of reaction is constant
        if config.heat_of_reaction is not constant_dh_rxn:
            raise ConfigurationError(
                "{} calculating equilibrium constants from Gibbs energy "
                "assumes constant heat of reaction. Please ensure you are "
                "using the constant_dh_rxn method for this reaction".format(rblock.name)
            )

        rblock.ds_rxn_ref = Var(
            doc="Specific molar entropy of reaction at reference state",
            units=units.ENTROPY_MOLE,
        )
        set_param_from_config(rblock, param="ds_rxn_ref", config=config)

        rblock.T_eq_ref = Var(
            doc="Reference temperature for equilibrium constant",
            units=units.TEMPERATURE,
        )
        set_param_from_config(rblock, param="T_eq_ref", config=config)

    @staticmethod
    def return_expression(b, rblock, r_idx, T):
        return exp(b.log_k_eq[r_idx])

    @staticmethod
    def return_log_expression(b, rblock, r_idx, T):
        units = rblock.parent_block().get_metadata().derived_units
        R = pyunits.convert(c.gas_constant, to_units=units.GAS_CONSTANT)

        dh_rxn = _molar_heat_of_reaction(rblock, gibbs_energy, rblock.dh_rxn_ref)
        return b.log_k_eq[r_idx] == (-dh_rxn / (R * T)) + (rblock.ds_rxn_ref / R)

    @staticmethod
    def calculate_scaling_factors(b, rblock):
        units = rblock.parent_block().get_metadata().derived_units
        R = pyunits.convert(c.gas_constant, to_units=units.GAS_CONSTANT)

        keq_val = value(
            exp(-rblock.dh_rxn_ref / (R * rblock.T_eq_ref) + rblock.ds_rxn_ref / R)
            * rblock._keq_units
        )
        return 1 / keq_val
