from pathlib import Path
import pytest

from upgma import (
    Node,
    identity_to_distance,
    read_identity_csv,
    run_upgma,
    to_newick,
    upgma,
)


def _root_to_leaf_lengths(node: Node, acc: float = 0.0) -> list[float]:
    if node.left is None or node.right is None:
        return [acc]
    len_l = node.height - node.left.height
    len_r = node.height - node.right.height
    return _root_to_leaf_lengths(node.left, acc + len_l) + _root_to_leaf_lengths(
        node.right, acc + len_r
    )


def test_upgma_hand_example_and_weighted_average():
    # Ví dụ tay 4 nút:
    # A-B = 2 -> gộp (A, B) ở height=1.0, size=2
    # d((A,B), C) = (1*4 + 1*6)/2 = 5.0; d((A,B), D) = (1*8 + 1*8)/2 = 8.0
    # C-D = 6.0; cặp nhỏ nhất tiếp là ((A,B), C) = 5.0 -> height=2.5, nhánh (A,B)=1.5, C=2.5
    # Bước cuối gộp ((A,B),C) [size=3] với D [size=1]:
    # d(((A,B),C), D) = (2*8 + 1*6)/3 = 22/3 -> height = 11/3 (3.666667)
    # Kiểm chứng trọng số UPGMA (khác WPGMA là (8+6)/2 = 7 -> height = 3.5)
    names = ["A", "B", "C", "D"]
    dist = [
        [0.0, 2.0, 4.0, 8.0],
        [2.0, 0.0, 6.0, 8.0],
        [4.0, 6.0, 0.0, 6.0],
        [8.0, 8.0, 6.0, 0.0],
    ]

    tree = upgma(names, dist)
    assert tree.size == 4
    assert tree.height == pytest.approx(11.0 / 3.0)

    nwk = to_newick(tree, digits=4)
    assert nwk == "(((A:1.0000,B:1.0000):1.5000,C:2.5000):1.1667,D:3.6667);"

    # Tính chất ultrametric: tổng độ dài nhánh từ gốc đến mọi lá đều bằng root.height
    for path_len in _root_to_leaf_lengths(tree):
        assert path_len == pytest.approx(tree.height)


@pytest.mark.parametrize(
    "names,dist",
    [
        (["A"], [[0.0]]),
        (["A", "B"], [[0.0, 1.0]]),
        (["A", "B"], [[0.0, -0.5], [-0.5, 0.0]]),
        (["A", "B"], [[0.0, 1.0], [2.0, 0.0]]),
    ],
)
def test_upgma_invalid_inputs_raise(names, dist):
    with pytest.raises(ValueError):
        upgma(names, dist)


def test_read_identity_csv_and_run_upgma_end_to_end(tmp_path):
    results_dir = tmp_path / "results"
    results_dir.mkdir(parents=True)
    csv_path = results_dir / "family_identity.csv"
    csv_path.write_text(
        "variant,TEM-1,SHV-1,OXA-48\n"
        "TEM-1,1.0,0.7,0.2\n"
        "SHV-1,0.7,1.0,0.2\n"
        "OXA-48,0.2,0.2,1.0\n",
        encoding="utf-8",
    )

    names, ident = read_identity_csv(csv_path)
    assert names == ["TEM-1", "SHV-1", "OXA-48"]
    dist = identity_to_distance(ident)
    assert dist[0][1] == pytest.approx(0.3)

    nwk_path, fig_path = run_upgma(project_dir=tmp_path)
    assert nwk_path == results_dir / "family_tree.nwk"
    assert fig_path == results_dir / "figures" / "family_tree.png"

    nwk = nwk_path.read_text(encoding="utf-8").strip()
    assert nwk == "((TEM-1:0.150000,SHV-1:0.150000):0.250000,OXA-48:0.400000);"
    assert fig_path.exists() and fig_path.stat().st_size > 1000
