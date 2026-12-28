# MIT License
#
# Copyright (c) 2025 CTLab-ITMO
#
# Authors: Daniil Smutin, Aleksandr Serdiukov, Vitalii Dravgelis, Artem Ivanov,
# Aleksei Zabashta, Sergey Muravyov, and the CTLab-ITMO university team.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.


from pathlib import Path
import numpy as np
import pandas as pd
import pytest
import torch
import torch.nn as nn

from PROBESt.AI import TorchClassifier, load_torch_classifier
from PROBESt.models_registry import (
    GAILDeep,
    GAILDiscriminator,
    GAILNarrow,
    GAILWide,
    GAILWideBalanced,
    GAILWideBatchNorm,
    GAILWideDeep,
    GAILWideDropout,
    GAILWideExtra,
    GAILWithDropout,
    ResidualNet,
    ShallowNet,
    TabTransformer,
    WideNet,
)

ALL_MODELS = [
    ShallowNet,
    WideNet,
    ResidualNet,
    GAILDiscriminator,
    GAILDeep,
    GAILWide,
    GAILWideDeep,
    GAILWideDropout,
    GAILWideBatchNorm,
    GAILWideExtra,
    GAILWideBalanced,
    GAILNarrow,
    GAILWithDropout,
    TabTransformer,
]


@pytest.mark.parametrize("model_cls", ALL_MODELS)
def test_registry_models_output_raw_logits_without_double_sigmoid(model_cls):
    """All registry models must output unbounded logits for TorchClassifier."""
    input_size = 14
    model = model_cls(input_size)

    # Zero the final linear weights and force a negative bias (-5.0) so a
    # trailing Sigmoid would produce ~0.0067 (and double sigmoid ~0.5017 -> class 1),
    # whereas raw logits return -5.0 (single sigmoid ~0.0067 -> class 0).
    last_linear = [m for m in model.modules() if isinstance(m, nn.Linear)][-1]
    with torch.no_grad():
        last_linear.weight.zero_()
        last_linear.bias.fill_(-5.0)

    X = pd.DataFrame(np.zeros((4, input_size)), columns=[f"f{i}" for i in range(input_size)])
    clf = TorchClassifier(model)
    clf.preprocess_data(X)

    model.eval()
    with torch.no_grad():
        raw_logits = model(torch.zeros((4, input_size)))
    assert torch.all(raw_logits < 0)

    probs_neg = clf.predict_proba(X)
    preds_neg = clf.predict(X)
    assert np.all(probs_neg < 0.5)
    assert np.all(preds_neg == 0)

    # Positive bias (+5.0) should produce logits > 0, probabilities > 0.5, and class 1
    with torch.no_grad():
        last_linear.bias.fill_(5.0)
    probs_pos = clf.predict_proba(X)
    preds_pos = clf.predict(X)
    assert np.all(probs_pos > 0.5)
    assert np.all(preds_pos == 1)


def test_existing_ail_checkpoint_loads_cleanly():
    """Removing parameterless nn.Sigmoid must preserve data/AIL.pt state_dict compatibility."""
    ckpt_path = Path(__file__).resolve().parents[2] / "data" / "AIL.pt"
    if not ckpt_path.is_file():
        pytest.skip("data/AIL.pt not found")

    clf = load_torch_classifier(str(ckpt_path), input_size=14)
    X = pd.DataFrame(np.zeros((2, 14)), columns=list(clf.scaler.feature_names_in_))
    probs = clf.predict_proba(X)
    assert probs.shape == (2, 1)
    assert np.all((probs >= 0.0) & (probs <= 1.0))
