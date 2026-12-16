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
"""Evaluate surrogate arithmetic using only explicitly supplied names and functions."""

import ast
import operator

_BINARY = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}
_UNARY = {ast.UAdd: operator.pos, ast.USub: operator.neg}


def parse_expression(expression):
    """Parse a surrogate expression for repeated evaluation.

    Args:
        expression: String containing a single expression.

    Returns:
        The root AST node of the expression. Evaluation checks supported syntax.

    Raises:
        ValueError: If the input is not a string or has invalid syntax.
    """
    if not isinstance(expression, str):
        raise ValueError("Expected a string expression")
    try:
        return ast.parse(expression.strip(), mode="eval").body
    except SyntaxError as err:
        raise ValueError("Invalid surrogate expression") from err


def evaluate_expression(tree, variables, functions, *, allow_equality=False):
    """Interpret a parsed expression with numeric or symbolic variable values.

    Args:
        tree: Expression node returned by parse_expression.
        variables: Mapping of allowed names to values. Indexed values accept
            string or integer keys. Bare labels in IndexedParam[label] are
            literal strings in serialized Pyomo expressions.
        functions: Mapping of allowed function names to callables.
        allow_equality: Whether to allow a single equality comparison.

    Returns:
        The numeric or symbolic result of the expression.

    Raises:
        ValueError: If the expression uses unsupported syntax or unknown names.
        LookupError: If an indexed value has no matching key.
        TypeError: If an operation or function receives invalid arguments.
        ArithmeticError: If an arithmetic operation fails.
    """

    def evaluate(node):
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return node.value
        if isinstance(node, ast.Name) and node.id in variables:
            return variables[node.id]
        if (
            isinstance(node, ast.Subscript)
            and isinstance(node.value, ast.Name)
            and node.value.id in variables
        ):
            if node.value.id == "IndexedParam" and isinstance(node.slice, ast.Name):
                return variables[node.value.id][node.slice.id]
            if isinstance(node.slice, ast.Constant) and type(node.slice.value) in (
                str,
                int,
            ):
                return variables[node.value.id][node.slice.value]
        if isinstance(node, ast.BinOp) and type(node.op) in _BINARY:
            return _BINARY[type(node.op)](evaluate(node.left), evaluate(node.right))
        if isinstance(node, ast.UnaryOp) and type(node.op) in _UNARY:
            return _UNARY[type(node.op)](evaluate(node.operand))
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id in functions
            and not node.keywords
        ):
            return functions[node.func.id](*(evaluate(arg) for arg in node.args))
        if (
            allow_equality
            and isinstance(node, ast.Compare)
            and len(node.ops) == len(node.comparators) == 1
            and isinstance(node.ops[0], ast.Eq)
        ):
            return evaluate(node.left) == evaluate(node.comparators[0])
        raise ValueError(f"Unsupported surrogate expression: {ast.dump(node)}")

    return evaluate(tree)
