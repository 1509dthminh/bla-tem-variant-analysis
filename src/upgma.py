import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


@dataclass
class Node:
    name: str | None = None
    height: float = 0.0
    size: int = 1
    left: "Node | None" = None
    right: "Node | None" = None


def read_identity_csv(path: str | Path) -> tuple[list[str], list[list[float]]]:
    """Đọc ma trận tương đồng vuông N×N (cột đầu là nhãn biến thể)."""
    csv_path = Path(path)
    if not csv_path.exists():
        raise FileNotFoundError(f"Không tìm thấy ma trận identity: {csv_path}")

    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = [r for r in csv.reader(f) if r]

    if len(rows) < 3:
        raise ValueError(f"{csv_path}: ma trận phải có ít nhất 2 trình tự")

    col_names = [c.strip() for c in rows[0][1:]]
    n = len(col_names)
    if len(rows) - 1 != n:
        raise ValueError(f"{csv_path}: số hàng ({len(rows) - 1}) khác số cột ({n})")

    row_names: list[str] = []
    matrix: list[list[float]] = []
    for row in rows[1:]:
        if len(row) != n + 1:
            raise ValueError(f"{csv_path}: độ dài hàng không khớp header")
        row_names.append(row[0].strip())
        vals = [float(x) for x in row[1:]]
        if any(v < 0.0 or v > 1.0 for v in vals):
            raise ValueError(f"{csv_path}: giá trị identity phải nằm trong [0, 1]")
        matrix.append(vals)

    if row_names != col_names:
        raise ValueError(f"{csv_path}: tên hàng không khớp tên cột")

    for i in range(n):
        for j in range(i + 1, n):
            if abs(matrix[i][j] - matrix[j][i]) > 1e-6:
                raise ValueError(f"{csv_path}: ma trận không đối xứng tại ({i}, {j})")

    return col_names, matrix


def identity_to_distance(identity_matrix: list[list[float]]) -> list[list[float]]:
    """Chuyển ma trận tương đồng [0, 1] sang khoảng cách d = 1 - identity."""
    n = len(identity_matrix)
    return [
        [0.0 if i == j else max(0.0, 1.0 - identity_matrix[i][j]) for j in range(n)]
        for i in range(n)
    ]


def upgma(names: list[str], dist_matrix: list[list[float]]) -> Node:
    """Dựng cây phân cấp theo thuật toán UPGMA (trọng số theo kích thước cụm)."""
    n = len(names)
    if n < 2:
        raise ValueError("Cần ít nhất 2 trình tự để dựng cây UPGMA")
    if len(dist_matrix) != n or any(len(row) != n for row in dist_matrix):
        raise ValueError("Ma trận khoảng cách không vuông")

    for i in range(n):
        for j in range(n):
            if dist_matrix[i][j] < 0:
                raise ValueError("Khoảng cách không được âm")
            if abs(dist_matrix[i][j] - dist_matrix[j][i]) > 1e-6:
                raise ValueError("Ma trận khoảng cách không đối xứng")

    clusters: dict[int, Node] = {i: Node(name=name) for i, name in enumerate(names)}
    dists: dict[tuple[int, int], float] = {
        (i, j): float(dist_matrix[i][j])
        for i in range(n)
        for j in range(i + 1, n)
    }
    next_id = n

    while len(clusters) > 1:
        active = sorted(clusters)
        best_i, best_j = min(
            ((active[a], active[b]) for a in range(len(active)) for b in range(a + 1, len(active))),
            key=lambda pair: dists[pair],
        )
        d_ij = dists[(best_i, best_j)]
        c_i = clusters.pop(best_i)
        c_j = clusters.pop(best_j)

        left_node, right_node = (c_j, c_i) if c_j.size > c_i.size else (c_i, c_j)
        parent = Node(
            height=d_ij / 2.0,
            size=c_i.size + c_j.size,
            left=left_node,
            right=right_node,
        )

        for k in active:
            if k in (best_i, best_j):
                continue
            d_ik = dists.pop((min(best_i, k), max(best_i, k)))
            d_jk = dists.pop((min(best_j, k), max(best_j, k)))
            dists[(k, next_id)] = (c_i.size * d_ik + c_j.size * d_jk) / parent.size

        dists.pop((best_i, best_j), None)
        clusters[next_id] = parent
        next_id += 1

    return next(iter(clusters.values()))


def _newick_subtree(node: Node, digits: int) -> str:
    if node.left is None or node.right is None:
        return node.name or ""
    len_l = max(0.0, node.height - node.left.height)
    len_r = max(0.0, node.height - node.right.height)
    left_s = f"{_newick_subtree(node.left, digits)}:{len_l:.{digits}f}"
    right_s = f"{_newick_subtree(node.right, digits)}:{len_r:.{digits}f}"
    return f"({left_s},{right_s})"


def to_newick(root: Node, digits: int = 6) -> str:
    """Xuất cây UPGMA sang chuỗi Newick có độ dài nhánh."""
    return f"{_newick_subtree(root, digits)};"


def _assign_y(node: Node, coords: dict[int, tuple[float, float]], counter: list[int]) -> float:
    if node.left is None or node.right is None:
        y = float(counter[0])
        counter[0] += 1
        coords[id(node)] = (node.height, y)
        return y
    y_l = _assign_y(node.left, coords, counter)
    y_r = _assign_y(node.right, coords, counter)
    y = 0.5 * (y_l + y_r)
    coords[id(node)] = (node.height, y)
    return y


def plot_tree(
    root: Node,
    out_path: str | Path,
    title: str = "Cây phân loại họ β-lactamase (UPGMA)",
) -> Path:
    """Vẽ dendrogram UPGMA nằm ngang và lưu PNG."""
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    coords: dict[int, tuple[float, float]] = {}
    _assign_y(root, coords, [0])

    n_leaves = root.size
    fig_h = max(4.2, 0.55 * n_leaves + 1.6)
    fig, ax = plt.subplots(figsize=(8.6, fig_h))

    def draw(node: Node) -> None:
        if node.left is None or node.right is None:
            return
        x_p, y_p = coords[id(node)]
        x_l, y_l = coords[id(node.left)]
        x_r, y_r = coords[id(node.right)]

        ax.plot([x_p, x_p], [y_l, y_r], color="#334155", linewidth=1.6, zorder=2)
        ax.plot([x_p, x_l], [y_l, y_l], color="#334155", linewidth=1.6, zorder=2)
        ax.plot([x_p, x_r], [y_r, y_r], color="#334155", linewidth=1.6, zorder=2)

        if x_p > 0.01:
            ax.scatter([x_p], [y_p], color="#1f77b4", s=24, zorder=3)
            ax.annotate(
                f"{x_p:.3f}",
                xy=(x_p, y_p),
                xytext=(-6, 4),
                textcoords="offset points",
                ha="right",
                fontsize=8,
                color="#475569",
            )

        draw(node.left)
        draw(node.right)

    draw(root)

    # Vẽ nhãn lá ở x = 0.0 bên phải (trục X đảo chiều từ root.height về 0)
    def draw_leaves(node: Node) -> None:
        if node.left is None or node.right is None:
            x, y = coords[id(node)]
            label = node.name or ""
            is_tem = label.startswith("TEM-")
            ax.scatter([x], [y], color="#d62728" if is_tem else "#1f77b4", s=34, zorder=4)
            ax.annotate(
                f"  {label}",
                xy=(x, y),
                va="center",
                ha="left",
                fontsize=10,
                fontweight="bold" if is_tem else "normal",
                color="#b91c1c" if is_tem else "#0f172a",
            )
            return
        draw_leaves(node.left)
        draw_leaves(node.right)

    draw_leaves(root)

    max_h = max(root.height, 0.05)
    ax.set_xlim(max_h * 1.18, -max_h * 0.22)
    ax.set_ylim(n_leaves - 0.4, -0.6)
    ax.set_yticks([])
    ax.set_xlabel("Chiều cao nút / khoảng cách tiến hóa (d / 2 = (1 - identity) / 2)")
    ax.set_title(title)
    ax.grid(True, axis="x", alpha=0.3)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)

    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def run_upgma(
    project_dir: str | Path | None = None,
    input_csv: str | Path | None = None,
) -> tuple[Path, Path]:
    root_dir = Path(__file__).resolve().parent.parent if project_dir is None else Path(project_dir)
    csv_path = root_dir / "results" / "family_identity.csv" if input_csv is None else Path(input_csv)

    names, identity_mat = read_identity_csv(csv_path)
    dist_mat = identity_to_distance(identity_mat)
    tree = upgma(names, dist_mat)

    nwk_path = root_dir / "results" / "family_tree.nwk"
    nwk_path.parent.mkdir(parents=True, exist_ok=True)
    nwk_path.write_text(to_newick(tree) + "\n", encoding="utf-8")

    fig_path = plot_tree(tree, root_dir / "results" / "figures" / "family_tree.png")
    return nwk_path, fig_path


if __name__ == "__main__":
    nwk_out, png_out = run_upgma()
    print(f"Đã ghi cây Newick: {nwk_out}")
    print(f"Đã vẽ hình cây: {png_out}")
