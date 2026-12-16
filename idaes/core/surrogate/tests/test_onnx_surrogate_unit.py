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
"""ONNX surrogate tests independent of optional inference and modeling packages."""

from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest

from idaes.core.surrogate import onnx_surrogate
from idaes.core.surrogate.onnx_surrogate import ONNXSurrogate
from idaes.core.surrogate.sampling.scaling import OffsetScaler


@pytest.mark.unit
@pytest.mark.parametrize("options", [None, {}])
def test_populate_block(monkeypatch, options):
    model, block, scaling = Mock(), Mock(), Mock()
    surrogate = ONNXSurrogate(model, ["x"], ["y"], {"x": (2, 4)})
    bounds = {0: (0, 1)}
    monkeypatch.setattr(
        surrogate,
        "generate_omlt_scaling_objecets",
        Mock(return_value=(scaling, bounds)),
    )
    loader, formulation, populate = Mock(), Mock(), Mock()
    monkeypatch.setattr(
        onnx_surrogate, "load_onnx_neural_network", loader, raising=False
    )
    monkeypatch.setattr(
        onnx_surrogate, "ReducedSpaceSmoothNNFormulation", formulation, raising=False
    )
    monkeypatch.setattr(surrogate, "populate_block_with_net", populate)

    surrogate.populate_block(block, options)

    loader.assert_called_once_with(model, scaling_object=scaling, input_bounds=bounds)
    formulation.assert_called_once_with(loader.return_value)
    populate.assert_called_once_with(block, formulation.return_value)


@pytest.mark.unit
@pytest.mark.parametrize("scale_inputs", [True, False])
@pytest.mark.parametrize("scale_outputs", [True, False])
def test_evaluate_surrogate(monkeypatch, scale_inputs, scale_outputs):
    runtime, model = Mock(), Mock()
    monkeypatch.setattr(onnx_surrogate, "onnxruntime_available", True)
    monkeypatch.setattr(onnx_surrogate, "onnxruntime", runtime)
    session = runtime.InferenceSession.return_value
    session.get_inputs.return_value = [Mock()]
    session.get_inputs.return_value[0].name = "features"
    session.run.return_value = [np.array([[1], [3]], dtype=np.float32)]
    inputs = pd.DataFrame({"b": [8, 12], "extra": [0, 0], "a": [3, 5]}, index=[9, 4])
    input_scaler = OffsetScaler(
        ["a", "b"], pd.Series({"a": 1, "b": 4}), pd.Series({"a": 2, "b": 4})
    )
    output_scaler = OffsetScaler(["y"], pd.Series({"y": 2}), pd.Series({"y": 3}))
    surrogate = ONNXSurrogate(
        model,
        ["a", "b"],
        ["y"],
        None,
        input_scaler=input_scaler if scale_inputs else None,
        output_scaler=output_scaler if scale_outputs else None,
    )

    outputs = surrogate.evaluate_surrogate(inputs)

    runtime.InferenceSession.assert_called_once_with(
        model.SerializeToString.return_value
    )
    features = session.run.call_args.args[1]["features"]
    assert features.dtype == np.float32
    np.testing.assert_array_equal(
        features, [[1, 1], [2, 2]] if scale_inputs else [[3, 8], [5, 12]]
    )
    expected = pd.DataFrame(
        {"y": [5.0, 11.0] if scale_outputs else [1.0, 3.0]}, index=[9, 4]
    )
    pd.testing.assert_frame_equal(outputs, expected)


@pytest.mark.unit
def test_evaluate_surrogate_missing_runtime(monkeypatch):
    monkeypatch.setattr(onnx_surrogate, "onnxruntime_available", False)
    surrogate = ONNXSurrogate(Mock(), ["x"], ["y"], None)
    with pytest.raises(ImportError, match="onnxruntime"):
        surrogate.evaluate_surrogate(pd.DataFrame({"x": [1]}))
