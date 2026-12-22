import numpy as np
import pandas as pd
import pytest

from coexpr.drugs.o11 import CUR, FROZEN, MarkerLayer, ROOT


@pytest.mark.skipif(not (FROZEN / "markers.json").exists(), reason="frozen marker reference not built")
@pytest.mark.skipif(not (ROOT / "data/processed/counts_ensembl/GSE240671.parquet").exists(),
                    reason="processed counts_ensembl parquet not downloaded yet")
def test_marker_layer_reproduces_stored_levels_one_sample_at_a_time():
    L = pd.read_csv(CUR / "o11_markers.tsv", sep="\t", index_col=0)
    ml = MarkerLayer.load()
    gse = "GSE240671"
    x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet")
    for s in L.index[L.cohort == gse][:5]:
        lv = ml.levels(x[[s]], "rnaseq_counts").loc[s]
        assert np.allclose(lv.to_numpy(float), L.loc[s, lv.index].to_numpy(float))
        rep = ml.report(lv, L.loc[s, "subtype"], "RNA-seq")
        assert set(rep["markers"]) == {"ERBB2", "ESR1", "PGR", "AR", "CD274", "TACSTD2"}
        assert 0 <= rep["markers"]["ESR1"]["percentile_on_platform"] <= 1
        assert rep["markers"]["ERBB2"]["check"] is None          # hidden on RNA-seq by the display guard
