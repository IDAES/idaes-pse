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
"""Unit tests for the explicit pseudo-second-order enhancement factor model."""

from unittest.mock import Mock

import pytest
from pyomo.environ import AbstractModel, RangeSet, Var

from idaes.models_extra.column_models.enhancement_factor_model_pseudo_second_order_explicit import (
    PseudoSecondOrderExplicit,
)


@pytest.mark.unit
@pytest.mark.parametrize("species", ["MEA", "H2O"])
@pytest.mark.parametrize("kinetics", ["unknown", None])
def test_invalid_kinetics(species, kinetics):
    # Defer construction so each rate rule can be evaluated independently.
    model = AbstractModel()
    model.flowsheet = Mock(return_value=Mock(time=[0]))
    model.liquid_phase = Mock(length_domain=RangeSet(0, 1))
    model.log_enhancement_factor = Var()
    PseudoSecondOrderExplicit.make_model(model, kinetics=kinetics)
    constraint = getattr(model, f"log_rate_constant_{species}_eqn")
    with pytest.raises(ValueError, match=f"an unknown option {kinetics} was passed"):
        constraint.rule(model, (0, 0))
