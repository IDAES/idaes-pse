# -*- coding: utf-8 -*-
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
This module was the original container for the diagnostics tools.

As these have grown significantly, the code has been broken out into sub-modules in the
diagnostics_tools subpackage. This module is retained for backward compatibility,
including helpers previously imported from other IDAES modules.
"""

__author__ = "Alexander Dowling, Douglas Allan, Andrew Lee, Robby Parker, Ben Knueven"


from pyomo.common.deprecation import relocated_module_attribute

relocated_module_attribute(
    "ConstraintTermAnalysisVisitor",
    "idaes.core.util.diagnostics_tools.constraint_term_analysis.ConstraintTermAnalysisVisitor",
    version="2.12.0",
)

relocated_module_attribute(
    "compute_ill_conditioning_certificate",
    "idaes.core.util.diagnostics_tools.ill_conditioning.compute_ill_conditioning_certificate",
    version="2.12.0",
)

relocated_module_attribute(
    "DegeneracyHunter",
    "idaes.core.util.diagnostics_tools.deprecated.degeneracy_hunter_legacy.DegeneracyHunter",
    version="2.12.0",
)
relocated_module_attribute(
    "DegeneracyHunter2",
    "idaes.core.util.diagnostics_tools.degeneracy_hunter.DegeneracyHunter",
    version="2.12.0",
)
relocated_module_attribute(
    "DHCONFIG",
    "idaes.core.util.diagnostics_tools.degeneracy_hunter.DHCONFIG",
    version="2.12.0",
)

relocated_module_attribute(
    "DiagnosticsToolbox",
    "idaes.core.util.diagnostics_tools.diagnostics_toolbox.DiagnosticsToolbox",
    version="2.12.0",
)
relocated_module_attribute(
    "CONFIG",
    "idaes.core.util.diagnostics_tools.diagnostics_toolbox.CONFIG",
    version="2.12.0",
)


relocated_module_attribute(
    "IpoptConvergenceAnalysis",
    "idaes.core.util.diagnostics_tools.convergence_analysis.IpoptConvergenceAnalysis",
    version="2.12.0",
)
relocated_module_attribute(
    "psweep_runner_validator",
    "idaes.core.util.diagnostics_tools.convergence_analysis.psweep_runner_validator",
    version="2.12.0",
)
relocated_module_attribute(
    "CACONFIG",
    "idaes.core.util.diagnostics_tools.convergence_analysis.CACONFIG",
    version="2.12.0",
)

relocated_module_attribute(
    "ipopt_solve_halt_on_error",
    "idaes.core.util.diagnostics_tools.ipopt_halt_on_error.ipopt_solve_halt_on_error",
    version="2.12.0",
)

relocated_module_attribute(
    "get_valid_range_of_component",
    "idaes.core.util.diagnostics_tools.bounds.get_valid_range_of_component",
    version="2.12.0",
)
relocated_module_attribute(
    "list_components_with_values_outside_valid_range",
    "idaes.core.util.diagnostics_tools.bounds.list_components_with_values_outside_valid_range",
    version="2.12.0",
)
relocated_module_attribute(
    "set_bounds_from_valid_range",
    "idaes.core.util.diagnostics_tools.bounds.set_bounds_from_valid_range",
    version="2.12.0",
)

relocated_module_attribute(
    "SVDToolbox",
    "idaes.core.util.diagnostics_tools.svd_toolbox.SVDToolbox",
    version="2.12.0",
)
relocated_module_attribute(
    "SVDCONFIG",
    "idaes.core.util.diagnostics_tools.svd_toolbox.SVDCONFIG",
    version="2.12.0",
)
relocated_module_attribute(
    "svd_callback_validator",
    "idaes.core.util.diagnostics_tools.svd_toolbox.svd_callback_validator",
    version="2.12.0",
)
relocated_module_attribute(
    "svd_dense",
    "idaes.core.util.diagnostics_tools.svd_toolbox.svd_dense",
    version="2.12.0",
)
relocated_module_attribute(
    "svd_sparse",
    "idaes.core.util.diagnostics_tools.svd_toolbox.svd_sparse",
    version="2.12.0",
)

relocated_module_attribute(
    "check_parallel_jacobian",
    "idaes.core.util.diagnostics_tools.utils.check_parallel_jacobian",
    version="2.12.0",
)

relocated_module_attribute(
    "get_solver",
    "idaes.core.solvers.get_solver.get_solver",
    version="2.12.0",
)

relocated_module_attribute(
    "compact_expression_to_string",
    "idaes.core.util.misc.compact_expression_to_string",
    version="2.12.0",
)

relocated_module_attribute(
    "activated_blocks_set",
    "idaes.core.util.model_statistics.activated_blocks_set",
    version="2.12.0",
)
relocated_module_attribute(
    "deactivated_blocks_set",
    "idaes.core.util.model_statistics.deactivated_blocks_set",
    version="2.12.0",
)
relocated_module_attribute(
    "activated_equalities_set",
    "idaes.core.util.model_statistics.activated_equalities_set",
    version="2.12.0",
)
relocated_module_attribute(
    "deactivated_equalities_set",
    "idaes.core.util.model_statistics.deactivated_equalities_set",
    version="2.12.0",
)
relocated_module_attribute(
    "activated_inequalities_set",
    "idaes.core.util.model_statistics.activated_inequalities_set",
    version="2.12.0",
)
relocated_module_attribute(
    "deactivated_inequalities_set",
    "idaes.core.util.model_statistics.deactivated_inequalities_set",
    version="2.12.0",
)
relocated_module_attribute(
    "activated_objectives_set",
    "idaes.core.util.model_statistics.activated_objectives_set",
    version="2.12.0",
)
relocated_module_attribute(
    "deactivated_objectives_set",
    "idaes.core.util.model_statistics.deactivated_objectives_set",
    version="2.12.0",
)
relocated_module_attribute(
    "variables_in_activated_constraints_set",
    "idaes.core.util.model_statistics.variables_in_activated_constraints_set",
    version="2.12.0",
)
relocated_module_attribute(
    "variables_not_in_activated_constraints_set",
    "idaes.core.util.model_statistics.variables_not_in_activated_constraints_set",
    version="2.12.0",
)
relocated_module_attribute(
    "variables_with_none_value_in_activated_equalities_set",
    "idaes.core.util.model_statistics.variables_with_none_value_in_activated_equalities_set",
    version="2.12.0",
)
relocated_module_attribute(
    "number_activated_greybox_equalities",
    "idaes.core.util.model_statistics.number_activated_greybox_equalities",
    version="2.12.0",
)
relocated_module_attribute(
    "number_deactivated_greybox_equalities",
    "idaes.core.util.model_statistics.number_deactivated_greybox_equalities",
    version="2.12.0",
)
relocated_module_attribute(
    "activated_greybox_block_set",
    "idaes.core.util.model_statistics.activated_greybox_block_set",
    version="2.12.0",
)
relocated_module_attribute(
    "deactivated_greybox_block_set",
    "idaes.core.util.model_statistics.deactivated_greybox_block_set",
    version="2.12.0",
)
relocated_module_attribute(
    "greybox_block_set",
    "idaes.core.util.model_statistics.greybox_block_set",
    version="2.12.0",
)
relocated_module_attribute(
    "unfixed_greybox_variables",
    "idaes.core.util.model_statistics.unfixed_greybox_variables",
    version="2.12.0",
)
relocated_module_attribute(
    "greybox_variables",
    "idaes.core.util.model_statistics.greybox_variables",
    version="2.12.0",
)
relocated_module_attribute(
    "degrees_of_freedom",
    "idaes.core.util.model_statistics.degrees_of_freedom",
    version="2.12.0",
)
relocated_module_attribute(
    "large_residuals_set",
    "idaes.core.util.model_statistics.large_residuals_set",
    version="2.12.0",
)
relocated_module_attribute(
    "variables_near_bounds_set",
    "idaes.core.util.model_statistics.variables_near_bounds_set",
    version="2.12.0",
)

relocated_module_attribute(
    "get_jacobian",
    "idaes.core.scaling.util.get_jacobian",
    version="2.12.0",
)
relocated_module_attribute(
    "get_scaling_factor",
    "idaes.core.scaling.util.get_scaling_factor",
    version="2.12.0",
)
relocated_module_attribute(
    "jacobian_cond",
    "idaes.core.scaling.util.jacobian_cond",
    version="2.12.0",
)

relocated_module_attribute(
    "SequentialSweepRunner",
    "idaes.core.util.parameter_sweep.SequentialSweepRunner",
    version="2.12.0",
)
relocated_module_attribute(
    "ParameterSweepBase",
    "idaes.core.util.parameter_sweep.ParameterSweepBase",
    version="2.12.0",
)
relocated_module_attribute(
    "is_psweepspec",
    "idaes.core.util.parameter_sweep.is_psweepspec",
    version="2.12.0",
)

relocated_module_attribute(
    "MAX_STR_LENGTH",
    "idaes.core.util.diagnostics_tools.writer_utils.MAX_STR_LENGTH",
    version="2.12.0",
)
relocated_module_attribute(
    "TAB",
    "idaes.core.util.diagnostics_tools.writer_utils.TAB",
    version="2.12.0",
)

relocated_module_attribute(
    "YTOL",
    "idaes.core.util.diagnostics_tools.degeneracy_hunter.YTOL",
    version="2.12.0",
)
relocated_module_attribute(
    "MMULT",
    "idaes.core.util.diagnostics_tools.degeneracy_hunter.MMULT",
    version="2.12.0",
)
