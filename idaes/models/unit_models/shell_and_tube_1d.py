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
1D Single pass shell and tube HX model with 0D wall conduction model.

This model derives from the HeatExchanger1D unit model.
"""

# Import Pyomo libraries
from pyomo.environ import (
    Block,
    ComponentMap,
    Var,
    check_optimal_termination,
    Constraint,
    value,
    units as pyunits,
)
from pyomo.common.config import ConfigValue, Bool

# Import IDAES cores
from idaes.core import declare_process_block_class, UnitModelBlockData
from idaes.models.unit_models.heat_exchanger_1D import (
    HeatExchanger1DData,
)
from idaes.core.util.misc import add_object_reference
from idaes.core.util.exceptions import InitializationError
from idaes.core.util.constants import Constants as c
from idaes.core.util import scaling as iscale
from idaes.core.util.tables import create_stream_table_dataframe
from idaes.core.solvers import get_solver
from idaes.core.scaling import CustomScalerBase, DefaultScalingRecommendation
from idaes.core.initialization import SingleControlVolumeUnitInitializer
import idaes.logger as idaeslog

__author__ = "Jaffer Ghouse"

# Set up logger
_log = idaeslog.getLogger(__name__)


def _get_shell_and_tube(model):
    if model.config.shell_is_hot:
        return model.hot_side, model.cold_side
    return model.cold_side, model.hot_side


class ShellAndTube1DScaler(CustomScalerBase):
    """
    Modular scaler for ShellAndTube1D.

    Supply a length scaling factor. The shell cross section is scaled from the
    gross shell area using the shell diameter, and the tube cross section is
    scaled from the tube count and inner diameter. Users can provide scaling
    factors for these design variables and the film coefficients.
    """

    DEFAULT_SCALING_FACTORS = {
        "length": DefaultScalingRecommendation.userInputRequired,
        "shell_diameter": DefaultScalingRecommendation.userInputRecommended,
        "tube_outer_diameter": DefaultScalingRecommendation.userInputRecommended,
        "tube_inner_diameter": DefaultScalingRecommendation.userInputRecommended,
        "number_of_tubes": DefaultScalingRecommendation.userInputRecommended,
        "hot_side_heat_transfer_coefficient": DefaultScalingRecommendation.userInputRecommended,
        "cold_side_heat_transfer_coefficient": DefaultScalingRecommendation.userInputRecommended,
    }

    def variable_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: ComponentMap = None
    ):
        for var in (
            model.length,
            model.shell_diameter,
            model.tube_outer_diameter,
            model.tube_inner_diameter,
            model.number_of_tubes,
        ):
            self.scale_variable_by_default(var, overwrite=overwrite)
        self.scale_variable_by_definition_constraint(
            model.cold_side.length, model.length_equality, overwrite=overwrite
        )
        for idx, wall_temperature in model.temperature_wall.items():
            self.scale_variable_by_units(wall_temperature, overwrite=overwrite)
            self.scale_variable_by_default(
                model.hot_side_heat_transfer_coefficient[idx], overwrite=overwrite
            )
            self.scale_variable_by_default(
                model.cold_side_heat_transfer_coefficient[idx], overwrite=overwrite
            )

        shell, tube = _get_shell_and_tube(model)
        submodel_scalers = ComponentMap(submodel_scalers or {})
        shell_d_sf = self.get_scaling_factor(model.shell_diameter, default=1)
        shell_area_nominal = pyunits.convert_value(
            0.25 * c.pi / shell_d_sf**2,
            from_units=pyunits.get_units(model.shell_diameter) ** 2,
            to_units=pyunits.get_units(shell.area),
        )
        self.set_variable_scaling_factor(
            shell.area, 1 / shell_area_nominal, overwrite=overwrite
        )
        self.scale_variable_by_definition_constraint(
            tube.area, model.tube_side_xsec_area_calc, overwrite=overwrite
        )
        for side in (shell, tube):
            # With overwrite enabled the control volume requires explicit
            # defaults even for geometry already scaled by the unit model.
            if overwrite and side not in submodel_scalers:
                scaler = side.default_scaler(**self.config)
                scaler.default_scaling_factors.update(
                    area=self.get_scaling_factor(side.area),
                    length=self.get_scaling_factor(side.length),
                )
                submodel_scalers[side] = scaler
            self.call_submodel_scaler_method(
                side,
                method="variable_scaling_routine",
                submodel_scalers=submodel_scalers,
                overwrite=overwrite,
            )

    def constraint_scaling_routine(
        self, model, overwrite: bool = False, submodel_scalers: ComponentMap = None
    ):
        shell, tube = _get_shell_and_tube(model)
        for side, constraint in (
            (shell, model.shell_side_xsec_area_calc),
            (tube, model.tube_side_xsec_area_calc),
        ):
            self.call_submodel_scaler_method(
                side,
                method="constraint_scaling_routine",
                submodel_scalers=submodel_scalers,
                overwrite=overwrite,
            )
            self.scale_constraint_by_component(
                constraint, side.area, overwrite=overwrite
            )
        self.scale_constraint_by_component(
            model.length_equality, model.length, overwrite=overwrite
        )
        # Both films and the heat balance are written in hot-side power per length.
        for constraint in (
            model.hot_side_heat_transfer_eq,
            model.cold_side_heat_transfer_eq,
            model.heat_conservation,
        ):
            for idx, condata in constraint.items():
                self.scale_constraint_by_component(
                    condata, model.hot_side.heat[idx], overwrite=overwrite
                )


class ShellAndTubeInitializer(SingleControlVolumeUnitInitializer):
    """
    Initializer for 1D Shell and Tube Heat Exchanger units.

    """

    def initialization_routine(
        self,
        model: Block,
        plugin_initializer_args: dict = None,
    ):
        """
        Common initialization routine for 1D Shell and Tube Heat Exchangers.

        This routine starts by initializing the hot and cold side properties. Next, the hot side is solved with
        the wall temperature fixed to the average of the hot and cold side temperatures and the heat
        transfer constraints deactivated. Finally, full model is solved with the wall temperature unfixed.

        Args:
            model: Pyomo Block to be initialized
            plugin_initializer_args: dict-of-dicts containing arguments to be passed to plug-in Initializers.
                Keys should be submodel components.

        Returns:
            Pyomo solver results object
        """
        return super(SingleControlVolumeUnitInitializer, self).initialization_routine(
            model=model,
            plugin_initializer_args=plugin_initializer_args,
        )

    def initialize_main_model(
        self,
        model: Block,
    ):
        """
        Initialization routine for main 1D Shell and Tube HX models.

        Args:
            model: Pyomo Block to be initialized.

        Returns:
            Pyomo solver results object.

        """
        init_log = idaeslog.getInitLogger(
            model.name, self.get_output_level(), tag="unit"
        )
        solve_log = idaeslog.getSolveLogger(
            model.name, self.get_output_level(), tag="unit"
        )

        # Create solver
        solver = self._get_solver()

        # ---------------------------------------------------------------------
        # Initialize control volumes
        self.initialize_control_volume(model.hot_side)
        self.initialize_control_volume(model.cold_side)

        init_log.info_high("Initialization Step 1 Complete.")

        # ---------------------------------------------------------------------
        # Solve hot side
        hot_side_units = (
            model.hot_side.config.property_package.get_metadata().get_derived_units
        )
        for t in model.flowsheet().time:
            for z in model.hot_side.length_domain:
                model.temperature_wall[t, z].fix(
                    0.5
                    * (
                        model.hot_side.properties[t, 0].temperature
                        + pyunits.convert(
                            model.cold_side.properties[t, 0].temperature,
                            to_units=hot_side_units("temperature"),
                        )
                    )
                )

        model.cold_side.deactivate()
        model.cold_side_heat_transfer_eq.deactivate()
        model.heat_conservation.deactivate()

        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            res = solver.solve(model, tee=slc.tee)
        init_log.info_high(f"Initialization Step 2 {idaeslog.condition(res)}.")

        # ---------------------------------------------------------------------
        # Solve full unit
        model.cold_side.activate()
        model.cold_side_heat_transfer_eq.activate()
        model.heat_conservation.activate()
        model.temperature_wall.unfix()

        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            res = solver.solve(model, tee=slc.tee)
        init_log.info_high(f"Initialization Step 3 {idaeslog.condition(res)}.")

        return res


@declare_process_block_class("ShellAndTube1D")
class ShellAndTube1DData(HeatExchanger1DData):
    """1D Shell and Tube HX Unit Model Class."""

    default_initializer = ShellAndTubeInitializer
    default_scaler = ShellAndTube1DScaler

    CONFIG = HeatExchanger1DData.CONFIG(implicit=True)
    CONFIG.declare(
        "shell_is_hot",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Shell side contains hot fluid",
            doc="""Boolean flag indicating whether shell side contains hot fluid (default=True).
    If True, shell side will be the hot_side, if False shell side will be cold_side.""",
        ),
    )

    def _process_config(self):
        super()._process_config()

        # Check for custom names, and if not present assign defaults
        if self.config.hot_side_name is None:
            if self.config.shell_is_hot:
                self.config.hot_side_name = "Shell"
            else:
                self.config.hot_side_name = "Tube"

        if self.config.cold_side_name is None:
            if self.config.shell_is_hot:
                self.config.cold_side_name = "Tube"
            else:
                self.config.cold_side_name = "Shell"

    def _make_geometry(self):
        # Add reference to control volume geometry
        add_object_reference(self, "hot_side_area", self.hot_side.area)
        add_object_reference(self, "length", self.hot_side.length)

        # Equate hot and cold side geometries
        hot_side_units = (
            self.hot_side.config.property_package.get_metadata().get_derived_units
        )

        @self.Constraint(doc="Equating hot and cold side lengths")
        def length_equality(self):
            return (
                pyunits.convert(
                    self.cold_side.length, to_units=hot_side_units("length")
                )
                == self.hot_side.length
            )

        shell, tube = _get_shell_and_tube(self)

        # New Unit model variables and constraints
        self.shell_diameter = Var(
            initialize=0.011,
            doc="Diameter of shell",
            units=hot_side_units("length"),
        )
        self.tube_outer_diameter = Var(
            initialize=1,
            doc="Outer diameter of tubes",
            units=hot_side_units("length"),
        )
        self.tube_inner_diameter = Var(
            initialize=0.010,
            doc="Inner diameter of tubes",
            units=hot_side_units("length"),
        )
        self.number_of_tubes = Var(
            initialize=1, doc="Number of tubes", units=pyunits.dimensionless
        )

        # Calculate cross-sectional area of control volumes
        self.tube_side_xsec_area_calc = Constraint(
            expr=4 * tube.area
            == pyunits.convert(
                self.number_of_tubes * c.pi * self.tube_inner_diameter**2,
                to_units=tube.area.get_units(),
            ),
            doc="Tube side cross-sectional area",
        )
        # Need to account for area occupied by tubes
        self.shell_side_xsec_area_calc = Constraint(
            expr=4 * shell.area
            == pyunits.convert(
                c.pi
                * (
                    self.shell_diameter**2
                    - self.number_of_tubes * self.tube_outer_diameter**2
                ),
                to_units=shell.area.get_units(),
            ),
            doc="Shell side cross-sectional area",
        )

    def _make_performance(self):
        hot_side_units = (
            self.hot_side.config.property_package.get_metadata().get_derived_units
        )

        # Each film coefficient is based on the surface wetted by its fluid.
        if self.config.shell_is_hot:
            hot_diameter = self.tube_outer_diameter
            cold_diameter = self.tube_inner_diameter
        else:
            hot_diameter = self.tube_inner_diameter
            cold_diameter = self.tube_outer_diameter

        # Performance variables
        self.hot_side_heat_transfer_coefficient = Var(
            self.flowsheet().time,
            self.hot_side.length_domain,
            initialize=50,
            doc="Hot side heat transfer coefficient",
            units=hot_side_units("heat_transfer_coefficient"),
        )
        self.cold_side_heat_transfer_coefficient = Var(
            self.flowsheet().time,
            self.cold_side.length_domain,
            initialize=50,
            doc="Cold side heat transfer coefficient",
            units=hot_side_units("heat_transfer_coefficient"),
        )
        self.temperature_wall = Var(
            self.flowsheet().time,
            self.hot_side.length_domain,
            initialize=298.15,
            units=hot_side_units("temperature"),
        )

        @self.Constraint(
            self.flowsheet().time,
            self.hot_side.length_domain,
            doc="Heat transfer between hot_side and wall",
        )
        def hot_side_heat_transfer_eq(self, t, x):
            return self.hot_side.heat[t, x] == -(
                self.hot_side_heat_transfer_coefficient[t, x]
                * self.number_of_tubes
                * c.pi
                * hot_diameter
                * (
                    self.hot_side.properties[t, x].temperature
                    - self.temperature_wall[t, x]
                )
            )

        @self.Constraint(
            self.flowsheet().time,
            self.cold_side.length_domain,
            doc="Heat transfer between cold_side and wall",
        )
        def cold_side_heat_transfer_eq(self, t, x):
            return pyunits.convert(
                self.cold_side.heat[t, x],
                to_units=hot_side_units("power") / hot_side_units("length"),
            ) == (
                self.cold_side_heat_transfer_coefficient[t, x]
                * self.number_of_tubes
                * c.pi
                * cold_diameter
                * (
                    self.temperature_wall[t, x]
                    - pyunits.convert(
                        self.cold_side.properties[t, x].temperature,
                        to_units=hot_side_units("temperature"),
                    )
                )
            )

    def initialize_build(
        self,
        hot_side_state_args=None,
        cold_side_state_args=None,
        outlvl=idaeslog.NOTSET,
        solver=None,
        optarg=None,
    ):
        """
        Initialization routine for the unit.

        Keyword Arguments:
            state_args : a dict of arguments to be passed to the property
                         package(s) to provide an initial state for
                         initialization (see documentation of the specific
                         property package) (default = {}).
            outlvl : sets output level of initialization routine
            optarg : solver options dictionary object (default=None, use
                     default solver options)
            solver : str indicating which solver to use during
                     initialization (default = None, use default solver)

        Returns:
            None
        """
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        solve_log = idaeslog.getSolveLogger(self.name, outlvl, tag="unit")

        # Create solver
        opt = get_solver(solver, optarg)

        # ---------------------------------------------------------------------
        # Initialize hot_side block
        flags_hot_side = self.hot_side.initialize(
            outlvl=outlvl,
            optarg=optarg,
            solver=solver,
            state_args=hot_side_state_args,
        )

        flags_cold_side = self.cold_side.initialize(
            outlvl=outlvl,
            optarg=optarg,
            solver=solver,
            state_args=cold_side_state_args,
        )

        init_log.info_high("Initialization Step 1 Complete.")

        # ---------------------------------------------------------------------
        # Solve unit
        hot_side_units = (
            self.hot_side.config.property_package.get_metadata().get_derived_units
        )
        for t in self.flowsheet().time:
            for z in self.hot_side.length_domain:
                self.temperature_wall[t, z].fix(
                    value(
                        0.5
                        * (
                            self.hot_side.properties[t, 0].temperature
                            + pyunits.convert(
                                self.cold_side.properties[t, 0].temperature,
                                to_units=hot_side_units("temperature"),
                            )
                        )
                    )
                )

        self.cold_side.deactivate()
        self.cold_side_heat_transfer_eq.deactivate()
        self.heat_conservation.deactivate()

        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            res = opt.solve(self, tee=slc.tee)
        init_log.info_high("Initialization Step 2 {}.".format(idaeslog.condition(res)))

        self.cold_side.activate()
        self.cold_side_heat_transfer_eq.activate()
        self.heat_conservation.activate()
        self.temperature_wall.unfix()

        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            res = opt.solve(self, tee=slc.tee)
        init_log.info_high("Initialization Step 3 {}.".format(idaeslog.condition(res)))

        self.hot_side.release_state(flags_hot_side)
        self.cold_side.release_state(flags_cold_side)

        if res is not None and not check_optimal_termination(res):
            raise InitializationError(
                f"{self.name} failed to initialize successfully. Please check "
                f"the output logs for more information."
            )

        init_log.info("Initialization Complete.")

    def _get_performance_contents(self, time_point=0):
        var_dict = {}
        var_dict["Shell Diameter"] = self.shell_diameter
        var_dict["Length"] = self.length
        var_dict["Tube Outer Diameter"] = self.tube_outer_diameter
        var_dict["Tube Inner Diameter"] = self.tube_inner_diameter
        var_dict["Number of Tubes"] = self.number_of_tubes

        return {"vars": var_dict}

    def _get_stream_table_contents(self, time_point=0):
        # Get names for hot and cold sides
        hot_name = self.config.hot_side_name
        cold_name = self.config.cold_side_name
        return create_stream_table_dataframe(
            {
                f"{hot_name} Inlet": self.hot_side_inlet,
                f"{hot_name} Outlet": self.hot_side_outlet,
                f"{cold_name} Inlet": self.cold_side_inlet,
                f"{cold_name} Outlet": self.cold_side_outlet,
            },
            time_point=time_point,
        )

    def calculate_scaling_factors(self):
        super(UnitModelBlockData, self).calculate_scaling_factors()

        for i, c in self.hot_side_heat_transfer_eq.items():
            iscale.constraint_scaling_transform(
                c,
                iscale.get_scaling_factor(
                    self.hot_side.heat[i], default=1, warning=True
                ),
                overwrite=False,
            )

        for i, c in self.cold_side_heat_transfer_eq.items():
            iscale.constraint_scaling_transform(
                c,
                iscale.get_scaling_factor(
                    self.hot_side.heat[i], default=1, warning=True
                ),
                overwrite=False,
            )

        for i, c in self.heat_conservation.items():
            iscale.constraint_scaling_transform(
                c,
                iscale.get_scaling_factor(
                    self.hot_side.heat[i], default=1, warning=True
                ),
                overwrite=False,
            )
