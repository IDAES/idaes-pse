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
"""Unit tests for uncertainty propagation without external solvers."""

from inspect import signature
from unittest.mock import Mock

import numpy as np
import pytest
from pyomo.environ import ConcreteModel, Var
from scipy import sparse

from idaes.apps.uncertainty_propagation import sens, uncertainties
from idaes.apps.uncertainty_propagation.uncertainties import propagate_uncertainty


@pytest.mark.unit
@pytest.mark.parametrize("var_dic", [None, {"x": "x", "y": "y"}])
@pytest.mark.parametrize("tee", [False, True])
@pytest.mark.parametrize("solver_options", [None, {"max_iter": 42}])
def test_get_dsdp(monkeypatch, tmp_path, tee, solver_options, var_dic):
    monkeypatch.chdir(tmp_path)
    calculate = Mock()
    monkeypatch.setattr(sens, "sensitivity_calculation", calculate)
    model = ConcreteModel()
    model.x = Var()
    model.y = Var()

    assert signature(sens.get_dsdp).parameters["var_dic"].default is None
    for name in ("x", "y"):
        directory = tmp_path / "dsdp"
        directory.mkdir()
        (directory / "col_row.col").write_text("x\ny\n")
        (directory / "col_row.row").write_text("extra[1]\n")
        (directory / "dsdp_in_.in").write_text("-1 -2\n")
        kwargs = {} if var_dic is None else {"var_dic": var_dic}
        sens.get_dsdp(
            model, [name], {name: 1}, tee=tee, solver_options=solver_options, **kwargs
        )
        clone = calculate.call_args.args[1]
        assert clone is not model
        calculate.assert_called_once_with(
            "kaug",
            clone,
            [clone.original_0],
            [clone.perturbed_0],
            cloneModel=False,
            tee=tee,
            solver_options=solver_options,
        )
        calculate.reset_mock()


@pytest.mark.unit
@pytest.mark.parametrize(
    "method, solver_name", [("kaug", "ipopt"), ("sipopt", "ipopt_sens")]
)
@pytest.mark.parametrize("solver_options", [None, {"tol": 1e-7}])
def test_sensitivity_calculation(
    monkeypatch, tmp_path, method, solver_name, solver_options
):
    monkeypatch.chdir(tmp_path)
    interface = Mock()
    monkeypatch.setattr(sens, "SensitivityInterface", interface)
    solvers = {name: Mock(options={}) for name in (solver_name, "k_aug", "dot_sens")}
    monkeypatch.setattr(sens, "SolverFactory", lambda name, solver_io: solvers[name])
    expected = dict(solver_options or {})
    if method == "sipopt":
        expected["run_sens"] = "yes"

    sens.sensitivity_calculation(
        method, ConcreteModel(), [], [], tee=True, solver_options=solver_options
    )

    solver = solvers[solver_name]
    assert solver.options == expected
    assert solver.solve.call_args.kwargs["tee"] is True
    if solver_options is not None:
        assert "run_sens" not in solver_options


@pytest.mark.unit
def test_propagate_uncertainty_invalid_model():
    with pytest.raises(
        TypeError,
        match="model_uncertain must be either a Python callable or a Pyomo ConcreteModel",
    ) as exc:
        propagate_uncertainty(model_uncertain=123, theta={}, cov=[], theta_names=[])
    assert isinstance(exc.value.__cause__, TypeError)


@pytest.mark.unit
@pytest.mark.parametrize(
    "theta, message",
    [({"x": 1}, "cov must be a n x n matrix"), ({}, "same number")],
)
def test_parameter_dimensions(theta, message):
    with pytest.raises(ValueError, match=message):
        propagate_uncertainty(ConcreteModel(), theta, np.eye(2 if theta else 1), ["x"])


@pytest.mark.unit
def test_propagate_objective_variance(monkeypatch):
    model = ConcreteModel()
    model.x = Var()
    monkeypatch.setattr(
        uncertainties, "get_dsdp", Mock(return_value=(sparse.eye(1), ["x"]))
    )
    monkeypatch.setattr(
        uncertainties,
        "get_dfds_dcds",
        Mock(return_value=(np.array([3.0]), None, ["x"], ["obj"], {})),
    )
    result = propagate_uncertainty(model, {"x": 2}, np.array([[4.0]]), ["x"])
    assert result.propagation_f == 36.0
    assert model.x.bounds == (2, 2)


@pytest.mark.unit
def test_clean_parameter_names():
    assert uncertainties.clean_variable_name(["x['a b']", "y"]) == (
        ["x[ab]", "y"],
        {"x[ab]": "x['a b']", "y": "y"},
        True,
    )
