import sys
from pathlib import Path

import pytest

# shared helpers in tests/unit (not a package)
sys.path.insert(0, str(Path(__file__).parent / "unit"))
sys.path.insert(0, str(Path(__file__).parent / "shelxl"))


@pytest.fixture(autouse=True)
def _no_plan_of_the_card_left():
    """What `--gpu` decided for a test (gpu.PLAN) is not left to the tests after it.  A test that makes cycles without job.run leaves
    it (with TAKANAWA_GPU=always, where there is a card: in the state "gpu"), and then an `L.S. 0` of a later test makes the matrix of
    its su on the card, in float."""
    yield
    gpu = sys.modules.get("takanawa.gpu")
    if gpu is not None:
        gpu.configure(False)
