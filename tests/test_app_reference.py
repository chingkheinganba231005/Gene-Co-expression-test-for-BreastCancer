import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "app" / "test-fixtures" / "golden.json"


@pytest.mark.skipif(not GOLDEN.exists(), reason="golden fixture not exported")
def test_reference_reproduces_golden_cases():
    """The Python reference (what the app's TypeScript engine is tested against) is itself stable."""
    import pandas as pd
    from coexpr.app.reference import Reference
    ref = Reference()
    cases = json.loads(GOLDEN.read_text())[:4]
    for c in cases:
        x = pd.Series(c["values"], index=[ref.universe[i] for i in c["genes"]])
        r = ref.run(x, c["input_type"], c["subtype"], c["platform"], c["no_taxane"], c["her2_no_antiher2"])
        assert r["withheld"] == c["expected"]["withheld"]
        assert abs(r["score"]["p_resistance"] - c["expected"]["score"]["p_resistance"]) < 1e-12
