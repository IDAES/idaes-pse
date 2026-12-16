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
"""Tests for surrogate expression evaluation."""

import math

import pytest
from pyomo.environ import Var
from pyomo.core.expr.relational_expr import EqualityExpression

from idaes.core.surrogate.base.safe_eval import evaluate_expression, parse_expression

pytestmark = pytest.mark.unit


def test_arithmetic():
    tree = parse_expression(" +x ** 2 - -3.5 * p['a'] / p[0] + sin(x)")
    for x in (0, 1):
        variables = {"x": x, "p": {"a": 4, 0: 2}}
        assert evaluate_expression(tree, variables, {"sin": math.sin}) == pytest.approx(
            x**2 + 7 + math.sin(x)
        )


def test_indexed_param_labels():
    tree = parse_expression("IndexedParam[x1] + IndexedParam['x 1']")
    variables = {"IndexedParam": {"x1": 2, "x 1": 3}, "x1": 7}
    assert evaluate_expression(tree, variables, {}) == 5


def test_equality():
    x = Var()
    x.construct()
    result = evaluate_expression(
        parse_expression("x == 2"), {"x": x}, {}, allow_equality=True
    )
    assert isinstance(result, EqualityExpression)
    assert result.arg(0) is x
    assert result.arg(1) == 2


@pytest.mark.parametrize(
    "expression",
    [
        "__import__('os').system('false')",
        "(1).__class__.__base__.__subclasses__()",
        "x.real",
        "[x for x in (1, 2)]",
        "{x for x in p}",
        "{x:x for x in p}",
        "(x for x in p)",
        "(lambda: 1)()",
        "sin(*x)",
        "sin(x=1)",
        "unknown(x)",
        "sin",
        "abs",
        "missing",
        "x // 2",
        "~x",
        "x < 1",
        "x == 1 == 2",
        "p[0][0]",
        "missing[0]",
        "p[x]",
        "p[True]",
        "p[0.5]",
        "p[:]",
        "True",
        "'a' * 1000000000",
        "1j",
        "None",
        "x and x",
        "(x := 1)",
        "x if x else 0",
        "[x]",
        "(x,)",
        "{x: x}",
        "{x}",
        "f'{x}'",
        "(",
        1,
    ],
)
def test_invalid_expression(expression):
    with pytest.raises(ValueError):
        evaluate_expression(
            parse_expression(expression),
            {"x": 1, "p": {0: 1}},
            {"sin": math.sin},
            allow_equality=True,
        )


def test_equality_disabled():
    with pytest.raises(ValueError):
        evaluate_expression(parse_expression("1 == 1"), {}, {})
