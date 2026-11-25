"""Phase 5: DEVSIM must reproduce the in-house Poisson solver in 1D."""
import importlib.util
import sys
from pathlib import Path

import pytest

TCAD = Path(__file__).resolve().parents[1] / "tcad"


def _devsim_available():
    if importlib.util.find_spec("devsim") is None:
        return False
    sys.path.insert(0, str(TCAD))
    try:
        import devsim_setup  # noqa: F401  (sets DEVSIM_MATH_LIBS, imports devsim)
        return True
    except Exception:
        return False


@pytest.mark.skipif(not _devsim_available(), reason="devsim not installed / not loadable")
def test_devsim_1d_matches_poisson_solver():
    import mos1d
    assert mos1d.main() < 0.02    # max relative difference in LF C-V
