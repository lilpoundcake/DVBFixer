from types import SimpleNamespace

import numpy as np
import pytest

from dvbfixer import cluster


def test_cluster_legends_are_independent_of_dense_scatter_markers(tmp_path, monkeypatch):
    go = pytest.importorskip("plotly.graph_objects")
    figures = []
    monkeypatch.setattr(go.Figure, "write_html", lambda fig, path: figures.append(fig))
    data = np.array([[10, 20], [30, 40], [50, 60]])
    args = (str(tmp_path / "angles"), data, ["phi", "psi"], np.array([0, 1, 0]))
    cluster.plot_timeseries(*args, range(3))
    cluster.plot_ramachandran(*args, [SimpleNamespace(label="link")], [(0, [0, 1])], range(3))
    timeseries, rama = figures
    for fig, size in ((timeseries, 2), (rama, 3)):
        assert fig.layout.legend.itemsizing == "constant"
        points = [trace for trace in fig.data if trace.type == "scattergl"]
        assert all(trace.marker.size == size for trace in points)
        assert sum(trace.showlegend is not False for trace in points) == 2
