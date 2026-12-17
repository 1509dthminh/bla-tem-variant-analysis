from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

from manim import (
    BOLD,
    DEGREES,
    DOWN,
    LEFT,
    NORMAL,
    RIGHT,
    UP,
    Arrow,
    Create,
    CurvedArrow,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    Line,
    MathTex,
    Rectangle,
    RoundedRectangle,
    Scene,
    SurroundingRectangle,
    Text,
    TexTemplate,
    Transform,
    ValueTracker,
    VGroup,
    Write,
    always_redraw,
    config,
)

ROOT = Path(__file__).resolve().parent.parent
VIDEO_DIR = Path(__file__).resolve().parent
AUDIO_DIR = VIDEO_DIR / "audio"
OUTPUT_DIR = VIDEO_DIR / "output"
sys.path.insert(0, str(ROOT / "src"))

from protein_align import load_blosum62  # noqa: E402

# ---------------- Beamer-Matched Light Palette ----------------
BG_WHITE = "#FFFFFF"
CARD_BG = "#F8FAFC"
BORDER = "#CBD5E1"
INK = "#0F172A"
MUTED = "#64748B"
TEAL = "#0F766E"
TEAL_BG = "#F0FDFA"
CORAL = "#DC2626"
CORAL_BG = "#FEF2F2"
AMBER = "#D97706"
AMBER_BG = "#FFFBEB"

FONT_UI = "Segoe UI"
FONT_MONO = "JetBrains Mono"

AA_20 = list("ARNDCQEGHILKMFPSTWYV")
BREADCRUMB_LABELS = [
    "01 · Tiền xử lý & ORF",
    "02 · DNA & Codon",
    "03 · Protein & BLOSUM62",
    "04 · Tác động & Họ hàng",
]


def _configure_env() -> None:
    tinytex_bin = Path(os.environ.get("LOCALAPPDATA", "")) / "TinyTeX" / "TinyTeX" / "bin" / "windows"
    if tinytex_bin.exists():
        path_str = str(tinytex_bin)
        if path_str not in os.environ.get("PATH", ""):
            os.environ["PATH"] = f"{path_str};{os.environ.get('PATH', '')}"
    config.background_color = BG_WHITE


_configure_env()


def _tex_template() -> TexTemplate:
    tpl = TexTemplate()
    tpl.add_to_preamble(r"\usepackage{amsmath}")
    return tpl


TEX_TPL = _tex_template()


def txt(s: str, size: int = 22, color: str = INK, weight: str = NORMAL, font: str = FONT_UI) -> Text:
    return Text(s, font=font, font_size=size, color=color, weight=weight)


def mono(s: str, size: int = 18, color: str = INK, weight: str = NORMAL) -> Text:
    return Text(s, font=FONT_MONO, font_size=size, color=color, weight=weight)


def mtex(expr: str, size: int = 34, color: str = INK) -> MathTex:
    return MathTex(expr, tex_template=TEX_TPL, font_size=size, color=color)


def card_box(
    width: float,
    height: float,
    fill: str = CARD_BG,
    stroke: str = BORDER,
    stroke_width: float = 1.6,
    radius: float = 0.12,
) -> RoundedRectangle:
    return RoundedRectangle(
        width=width,
        height=height,
        corner_radius=radius,
        fill_color=fill,
        fill_opacity=1.0,
        stroke_color=stroke,
        stroke_width=stroke_width,
    )


def make_breadcrumb(active_idx: int, done_upto: int = -1) -> VGroup:
    pills = VGroup()
    xs = [-4.95, -1.65, 1.65, 4.95]
    for idx, (label, x) in enumerate(zip(BREADCRUMB_LABELS, xs)):
        is_active = idx == active_idx
        is_done = idx <= done_upto
        fill = TEAL_BG if is_active else (CARD_BG if not is_done else "#ECFDF5")
        stroke = TEAL if (is_active or is_done) else BORDER
        tcolor = TEAL if (is_active or is_done) else MUTED
        weight = BOLD if is_active else NORMAL
        box = card_box(3.05, 0.42, fill=fill, stroke=stroke, stroke_width=2.2 if is_active else 1.2, radius=0.08)
        t = txt(label, size=14, color=tcolor, weight=weight)
        if t.width > 2.8:
            t.scale_to_fit_width(2.8)
        t.move_to(box.get_center())
        grp = VGroup(box, t).move_to([x, 3.52, 0])
        pills.add(grp)
    divider = Line([-6.6, 3.16, 0], [6.6, 3.16, 0], color=BORDER, stroke_width=1.2)
    return VGroup(pills, divider)


def blosum_cell_color(val: int) -> tuple[str, str]:
    """Return (fill_hex, text_hex) for a BLOSUM62 score."""
    if val >= 7:
        return ("#0F766E", "#FFFFFF")
    if val >= 4:
        return ("#14B8A6", "#FFFFFF")
    if val >= 1:
        return ("#CCFBF1", INK)
    if val == 0:
        return ("#FEF3C7", INK)
    if val >= -2:
        return ("#FEE2E2", INK)
    return ("#FCA5A5", INK)


def build_blosum_heatmap(
    matrix: dict[str, dict[str, int]],
    cell_size: float = 0.25,
    show_numbers: bool = False,
    show_labels: bool = True,
) -> tuple[VGroup, dict[tuple[str, str], VGroup]]:
    """Build 20x20 BLOSUM62 heatmap centered at origin."""
    n = len(AA_20)
    grid = VGroup()
    cells: dict[tuple[str, str], VGroup] = {}
    offset = (n - 1) * cell_size / 2.0

    for i, a in enumerate(AA_20):
        for j, b in enumerate(AA_20):
            val = matrix[a][b]
            fill, tcolor = blosum_cell_color(val)
            sq = Rectangle(
                width=cell_size,
                height=cell_size,
                fill_color=fill,
                fill_opacity=1.0,
                stroke_color="#FFFFFF",
                stroke_width=0.6,
            )
            x = j * cell_size - offset
            y = (n - 1 - i) * cell_size - offset
            sq.move_to([x, y, 0])
            items = [sq]
            if show_numbers:
                num = mono(str(val), size=max(7, int(cell_size * 34)), color=tcolor, weight=BOLD if i == j else NORMAL)
                num.move_to(sq.get_center())
                items.append(num)
            cell = VGroup(*items)
            cells[(a, b)] = cell
            grid.add(cell)

    labels = VGroup()
    if show_labels:
        lbl_size = max(9, int(cell_size * 42))
        for idx, aa in enumerate(AA_20):
            x = idx * cell_size - offset
            y = (n - 1 - idx) * cell_size - offset
            top_l = mono(aa, size=lbl_size, color=INK, weight=BOLD).move_to([x, offset + cell_size * 0.9, 0])
            left_l = mono(aa, size=lbl_size, color=INK, weight=BOLD).move_to([-offset - cell_size * 0.9, y, 0])
            labels.add(top_l, left_l)

    return VGroup(grid, labels), cells


def load_manifest_durations() -> dict[str, float]:
    mpath = AUDIO_DIR / "manifest.json"
    if not mpath.exists():
        return {}
    data = json.loads(mpath.read_text(encoding="utf-8"))
    return {s["id"]: float(s["duration"]) for s in data["segments"]}


class SyncedScene(Scene):
    def begin_scene(
        self,
        seg_id: str,
        active_bc: int,
        done_upto: int,
        title_str: str,
        title_size: int = 24,
        title_y: float = 2.58,
    ) -> Text:
        self.start_segment(seg_id)
        self.add(make_breadcrumb(active_bc, done_upto=done_upto))
        title = txt(title_str, size=title_size, color=INK, weight=BOLD).move_to([0, title_y, 0])
        self.splay(FadeIn(title, shift=DOWN * 0.12), run_time=0.7)
        return title

    def start_segment(self, seg_id: str) -> None:
        self._seg_id = seg_id
        self._elapsed = 0.0
        durations = load_manifest_durations()
        dur = durations.get(seg_id, 12.0)
        self._target = dur + 0.35
        mp3 = AUDIO_DIR / f"{seg_id}.mp3"
        if mp3.exists():
            self.add_sound(str(mp3), time_offset=0.10)

    def splay(self, *anims, run_time: float = 1.0, **kwargs) -> None:
        self.play(*anims, run_time=run_time, **kwargs)
        self._elapsed += run_time

    def swait(self, duration: float = 0.5) -> None:
        if duration > 0:
            self.wait(duration)
            self._elapsed += duration

    def finish_segment(self) -> None:
        rem = self._target - self._elapsed
        print(f"[SYNC] {self._seg_id}: anim={self._elapsed:.2f}s / target={self._target:.2f}s", flush=True)
        if rem > 0.02:
            self.wait(rem)
            self._elapsed += rem


# ================================================================ SCENE 1
class Scene01Hook(SyncedScene):
    def construct(self) -> None:
        self.begin_scene("s01_hook", 0, -1, "Mở hộp đen thuật toán: Theo chân biến thể TEM-3", title_size=28, title_y=2.55)

        # Stack of 231 variants collapsing to TEM-3
        stack = VGroup()
        for k in range(5):
            r = card_box(2.55, 1.35, fill=CARD_BG, stroke=BORDER, stroke_width=1.2)
            r.shift([k * 0.07 - 0.14, k * 0.06 - 0.12, 0])
            stack.add(r)
        stack.move_to([-4.6, 0.35, 0])
        lbl_231 = txt("231 biến thể NCBI", size=17, color=MUTED, weight=BOLD).next_to(stack, DOWN, buff=0.22)
        self.splay(FadeIn(stack), FadeIn(lbl_231), run_time=0.8)

        tem3_box = card_box(2.65, 1.55, fill=TEAL_BG, stroke=TEAL, stroke_width=2.2)
        tem3_t = VGroup(
            mono("TEM-3_cds.fasta", size=15, color=TEAL, weight=BOLD),
            mono("TEM-3.gb (861 nt)", size=14, color=INK),
            txt("vs chuẩn TEM-1", size=14, color=MUTED),
        ).arrange(DOWN, buff=0.12).move_to(tem3_box.get_center())
        tem3_card = VGroup(tem3_box, tem3_t).move_to([-4.6, 0.35, 0])

        self.splay(Transform(stack, tem3_card), FadeOut(lbl_231), run_time=1.3)
        self.swait(0.6)

        # 4 Pipeline stages
        stage_specs = [
            ("01 · Chuẩn hóa\n& ORF 6 khung", "proteins.fasta", CARD_BG, BORDER, INK),
            ("02 · Gióng DNA\n& Lọc Codon", "mutations_protein.csv", CARD_BG, BORDER, INK),
            ("03 · Gióng Protein\n& BLOSUM62", "protein_compare.csv", TEAL_BG, TEAL, TEAL),
            ("04 · Ambler\n& Cây UPGMA", "family_tree.nwk", CARD_BG, BORDER, INK),
        ]
        stages = VGroup()
        xs = [-1.55, 0.90, 3.40, 5.80]
        for (st_name, out_f, fill, stroke, tcol), x in zip(stage_specs, xs):
            b = card_box(1.92, 1.55, fill=fill, stroke=stroke, stroke_width=1.8 if stroke == TEAL else 1.4)
            t1 = txt(st_name, size=15, color=tcol, weight=BOLD)
            t2 = mono(out_f, size=10, color=MUTED)
            grp_in = VGroup(t1, t2).arrange(DOWN, buff=0.18).move_to(b.get_center())
            if grp_in.width > 1.74:
                grp_in.scale_to_fit_width(1.74)
            stages.add(VGroup(b, grp_in).move_to([x, 0.35, 0]))

        arrows = VGroup()
        arr0 = Arrow(tem3_card.get_right(), stages[0].get_left(), buff=0.08, color=TEAL, stroke_width=2.5, max_tip_length_to_length_ratio=0.18)
        arrows.add(arr0)
        for idx in range(3):
            arr = Arrow(stages[idx].get_right(), stages[idx + 1].get_left(), buff=0.06, color=TEAL, stroke_width=2.2, max_tip_length_to_length_ratio=0.22)
            arrows.add(arr)

        self.splay(
            FadeIn(stages, lag_ratio=0.18),
            Create(arrows, lag_ratio=0.18),
            run_time=2.6,
        )
        self.swait(0.8)

        # Spotlight Stage 3 (Protein & BLOSUM62)
        focus_rect = SurroundingRectangle(stages[2], color=CORAL, buff=0.10, corner_radius=0.14, stroke_width=3.0)
        focus_tag = card_box(2.6, 0.42, fill=CORAL_BG, stroke=CORAL, stroke_width=1.5, radius=0.08)
        focus_txt = txt("Kiến thức mới trọng tâm", size=14, color=CORAL, weight=BOLD).move_to(focus_tag.get_center())
        focus_lbl = VGroup(focus_tag, focus_txt).next_to(focus_rect, DOWN, buff=0.22)

        self.splay(
            stages[0].animate.set_opacity(0.45),
            stages[1].animate.set_opacity(0.45),
            stages[3].animate.set_opacity(0.45),
            stages[2].animate.scale(1.04),
            Create(focus_rect),
            FadeIn(focus_lbl, shift=UP * 0.1),
            run_time=1.4,
        )

        bottom_note = txt(
            "Từ chính sách chấm điểm đồng phục (DNA) → ma trận tiến hóa 20×20 (Protein)",
            size=18,
            color=MUTED,
        ).move_to([0, -2.05, 0])
        self.splay(FadeIn(bottom_note), run_time=0.9)
        self.finish_segment()


# ================================================================ SCENE 2
class Scene02DnaCodon(SyncedScene):
    def construct(self) -> None:
        self.begin_scene("s02_dna_codon", 1, 0, "Nửa đầu pipeline: Tách 2 luồng xử lý từ dữ liệu thô TEM-3", title_size=25)

        # Input node
        in_box = card_box(2.35, 1.35, fill=TEAL_BG, stroke=TEAL, stroke_width=2.0)
        in_lbl = VGroup(
            mono("TEM-3", size=18, color=TEAL, weight=BOLD),
            txt("861 nt thô", size=15, color=INK),
            txt("(CDS + GenBank)", size=13, color=MUTED),
        ).arrange(DOWN, buff=0.08).move_to(in_box.get_center())
        in_card = VGroup(in_box, in_lbl).move_to([-5.15, 0.25, 0])
        self.splay(FadeIn(in_card), run_time=0.7)

        # Lower Track: ORF 6 frames -> proteins.fasta
        orf_box = card_box(4.4, 1.65, fill=CARD_BG, stroke=BORDER, stroke_width=1.5)
        orf_title = txt("Nhánh Protein: Quét ORF 6 khung đọc", size=15, color=INK, weight=BOLD)
        bars = VGroup()
        for idx, fl in enumerate(["+0", "+1", "+2", "-0", "-1", "-2"]):
            is_best = idx == 0
            bar = Rectangle(
                width=2.8 if is_best else 1.5 + (idx % 3) * 0.2,
                height=0.12,
                fill_color=TEAL if is_best else BORDER,
                fill_opacity=1.0,
                stroke_width=0,
            )
            fl_t = mono(fl, size=10, color=TEAL if is_best else MUTED, weight=BOLD if is_best else NORMAL)
            row = VGroup(fl_t, bar).arrange(RIGHT, buff=0.12)
            bars.add(row)
        bars.arrange(DOWN, aligned_edge=LEFT, buff=0.06)
        orf_inner = VGroup(orf_title, bars).arrange(DOWN, buff=0.12).move_to(orf_box.get_center())
        orf_group = VGroup(orf_box, orf_inner).move_to([-1.25, -1.25, 0])

        prot_box = card_box(2.7, 1.2, fill=TEAL_BG, stroke=TEAL, stroke_width=1.8)
        prot_lbl = VGroup(
            mono("proteins.fasta", size=14, color=TEAL, weight=BOLD),
            txt("TEM-3: 286 aa", size=15, color=INK, weight=BOLD),
        ).arrange(DOWN, buff=0.08).move_to(prot_box.get_center())
        prot_card = VGroup(prot_box, prot_lbl).move_to([3.4, -1.25, 0])

        arr_low1 = Arrow(in_card.get_right(), orf_group.get_left(), buff=0.1, color=TEAL, stroke_width=2.2)
        arr_low2 = Arrow(orf_group.get_right(), prot_card.get_left(), buff=0.1, color=TEAL, stroke_width=2.2)

        self.splay(Create(arr_low1), FadeIn(orf_group), run_time=2.0)
        self.splay(Create(arr_low2), FadeIn(prot_card), run_time=1.8)
        self.swait(1.2)

        # Upper Track: Validate -> DNA Alignment -> 8 DNA mutations
        dna_box = card_box(4.4, 1.65, fill=CARD_BG, stroke=BORDER, stroke_width=1.5)
        dna_title = txt("Nhánh DNA: {A,C,G,T} ✓ → Needleman–Wunsch", size=13, color=INK, weight=BOLD)
        if dna_title.width > 4.05:
            dna_title.scale_to_fit_width(4.05)
        seq_bar = Rectangle(width=3.6, height=0.28, fill_color=TEAL_BG, fill_opacity=1.0, stroke_color=TEAL, stroke_width=1.3)
        ticks = VGroup()
        for frac in [0.06, 0.14, 0.18, 0.35, 0.46, 0.55, 0.82, 0.84]:
            x_t = seq_bar.get_left()[0] + frac * 3.6
            tick = Line([x_t, seq_bar.get_bottom()[1] - 0.04, 0], [x_t, seq_bar.get_top()[1] + 0.04, 0], color=CORAL, stroke_width=3.0)
            ticks.add(tick)
        dna_sub = mono("mutations_dna.csv: 8 đột biến thay thế", size=12, color=CORAL, weight=BOLD)
        dna_inner = VGroup(dna_title, VGroup(seq_bar, ticks), dna_sub).arrange(DOWN, buff=0.16).move_to(dna_box.get_center())
        dna_group = VGroup(dna_box, dna_inner).move_to([-1.25, 1.15, 0])

        arr_up1 = Arrow(in_card.get_right(), dna_group.get_left(), buff=0.1, color=TEAL, stroke_width=2.2)
        self.splay(Create(arr_up1), FadeIn(dna_group), run_time=2.8)
        self.swait(1.5)

        # Codon filter box
        cod_box = card_box(4.4, 2.05, fill=CARD_BG, stroke=BORDER, stroke_width=1.8)
        cod_title = txt("Gom nhóm theo bộ ba Codon ⌈p/3⌉", size=15, color=INK, weight=BOLD)
        syn_line = txt("5 đồng nghĩa (F6F, E46E, A132A, T158T, G239G)", size=12, color=MUTED)
        mis_pills = VGroup()
        for lbl in ["37: Q→K", "102: E→K", "236: G→S"]:
            pb = card_box(1.22, 0.44, fill=CORAL_BG, stroke=CORAL, stroke_width=1.6, radius=0.07)
            pt = mono(lbl, size=12, color=CORAL, weight=BOLD).move_to(pb.get_center())
            mis_pills.add(VGroup(pb, pt))
        mis_pills.arrange(RIGHT, buff=0.12)
        mis_out = mono("mutations_protein.csv (3 missense)", size=12, color=TEAL, weight=BOLD)
        cod_inner = VGroup(cod_title, syn_line, mis_pills, mis_out).arrange(DOWN, buff=0.13).move_to(cod_box.get_center())
        cod_group = VGroup(cod_box, cod_inner).move_to([3.95, 1.15, 0])

        arr_up2 = Arrow(dna_group.get_right(), cod_group.get_left(), buff=0.1, color=CORAL, stroke_width=2.2)
        self.splay(Create(arr_up2), FadeIn(cod_box), FadeIn(cod_title), run_time=1.5)
        self.splay(FadeIn(syn_line), run_time=1.5)
        self.swait(1.0)
        self.splay(syn_line.animate.set_opacity(0.45), FadeIn(mis_pills, lag_ratio=0.2), FadeIn(mis_out), run_time=2.6)
        self.finish_segment()


# ================================================================ SCENE 3
class Scene03ScoringContrast(SyncedScene):
    def construct(self) -> None:
        self.begin_scene("s03_policy_contrast", 2, 1, "Bước ngoặt: Chính sách tính điểm DNA đối đầu Protein", title_size=25)

        # Needleman-Wunsch 3-branch DP recurrence
        eq = mtex(
            r"D(i,j) = \max\begin{cases}"
            r"D(i-1,j-1) + {{s(x_i, y_j)}} & \text{(diag)} \\"
            r"D(i-1,j) + g & \text{(up)} \\"
            r"D(i,j-1) + g & \text{(left)}"
            r"\end{cases}",
            size=24,
            color=INK,
        ).move_to([0, 1.72, 0])
        self.splay(Write(eq), run_time=2.4)
        self.swait(1.8)

        s_highlight = SurroundingRectangle(eq.get_part_by_tex("s(x_i, y_j)"), color=CORAL, buff=0.05, corner_radius=0.06, stroke_width=2.2)

        # Left Panel: DNA 4x4 uniform matrix
        dna_panel_bg = card_box(5.4, 3.85, fill=CARD_BG, stroke=BORDER, stroke_width=1.6).move_to([-3.35, -1.20, 0])
        dna_hdr = txt("Chính sách DNA (4 × 4)", size=18, color=INK, weight=BOLD).move_to([-3.35, 0.42, 0])
        dna_bases = ["A", "C", "G", "T"]
        dna_grid = VGroup()
        cs = 0.46
        grid_cy = -1.06
        for i in range(4):
            for j in range(4):
                is_diag = i == j
                sq = Rectangle(
                    width=cs,
                    height=cs,
                    fill_color=TEAL_BG if is_diag else CORAL_BG,
                    fill_opacity=1.0,
                    stroke_color=TEAL if is_diag else "#FECACA",
                    stroke_width=1.2,
                ).move_to([-3.35 + (j - 1.5) * cs, grid_cy + (1.5 - i) * cs, 0])
                val = mono("+2" if is_diag else "-1", size=12, color=TEAL if is_diag else CORAL, weight=BOLD).move_to(sq.get_center())
                dna_grid.add(VGroup(sq, val))
        dna_lbls = VGroup()
        for k, b in enumerate(dna_bases):
            dna_lbls.add(mono(b, size=12, color=INK, weight=BOLD).move_to([-3.35 + (k - 1.5) * cs, grid_cy + 2.0 * cs + 0.14, 0]))
            dna_lbls.add(mono(b, size=12, color=INK, weight=BOLD).move_to([-3.35 - 2.0 * cs - 0.16, grid_cy + (1.5 - k) * cs, 0]))
        dna_foot = VGroup(
            txt("Nhị phân: Khớp (+2) · Lệch (-1)", size=15, color=MUTED),
            mono("gap g = -2", size=15, color=INK, weight=BOLD),
        ).arrange(DOWN, buff=0.05).move_to([-3.35, -2.64, 0])
        dna_all = VGroup(dna_panel_bg, dna_hdr, dna_grid, dna_lbls, dna_foot)

        self.splay(FadeIn(dna_all), run_time=2.8)
        self.swait(2.5)

        # Morph copy to Right Panel: Protein 20x20 BLOSUM62
        blosum = load_blosum62(ROOT / "data" / "blosum62.txt")
        prot_panel_bg = card_box(5.6, 3.85, fill=CARD_BG, stroke=TEAL, stroke_width=2.0).move_to([3.35, -1.20, 0])
        prot_hdr = txt("Chính sách Protein (20 × 20)", size=18, color=TEAL, weight=BOLD).move_to([3.35, 0.42, 0])
        hm, _ = build_blosum_heatmap(blosum, cell_size=0.105, show_numbers=False, show_labels=True)
        hm.move_to([3.35, -0.98, 0])
        prot_foot = VGroup(
            txt("Thang điểm tiến hóa BLOSUM62 (-4 → +11)", size=14, color=TEAL, weight=BOLD),
            mono("gap g = -4", size=15, color=CORAL, weight=BOLD),
        ).arrange(DOWN, buff=0.05).move_to([3.35, -2.64, 0])

        morph_copy = dna_grid.copy()
        vs_arrow = Arrow([-0.55, -1.05, 0], [0.45, -1.05, 0], color=TEAL, stroke_width=3.5)

        self.splay(Create(s_highlight), GrowArrow(vs_arrow), run_time=1.2)
        self.splay(
            FadeIn(prot_panel_bg),
            FadeIn(prot_hdr),
            morph_copy.animate.move_to(hm.get_center()),
            run_time=1.2,
        )
        self.splay(FadeOut(morph_copy), FadeIn(hm), run_time=2.2)
        self.swait(1.2)
        self.splay(FadeIn(prot_foot), run_time=1.4)
        self.finish_segment()


# ================================================================ SCENE 4
class Scene04BlosumAnatomy(SyncedScene):
    def construct(self) -> None:
        self.begin_scene("s04_blosum_anatomy", 2, 1, "Giải phẫu ma trận BLOSUM62: Hai quy luật khác hẳn DNA")

        blosum = load_blosum62(ROOT / "data" / "blosum62.txt")
        hm, cells = build_blosum_heatmap(blosum, cell_size=0.245, show_numbers=False, show_labels=True)
        hm.move_to([-2.75, -0.42, 0])
        self.splay(FadeIn(hm), run_time=1.8)
        self.swait(1.5)

        # Rule 1 Card: Unequal diagonal
        r1_box = card_box(5.6, 2.15, fill=CARD_BG, stroke=TEAL, stroke_width=1.8).move_to([3.45, 0.95, 0])
        r1_hdr = txt("1. Đường chéo chính không đồng đều", size=17, color=TEAL, weight=BOLD).move_to([3.45, 1.72, 0])
        diag_examples = [("A–A", "+4"), ("E–E", "+5"), ("Y–Y", "+7"), ("C–C", "+9"), ("W–W", "+11")]
        diag_pills = VGroup()
        for pair, sc in diag_examples:
            is_hi = pair in ("C–C", "W–W")
            pb = card_box(0.98, 0.72, fill=TEAL if is_hi else TEAL_BG, stroke=TEAL, stroke_width=1.5, radius=0.07)
            pt = VGroup(
                mono(pair, size=12, color="#FFFFFF" if is_hi else INK, weight=BOLD),
                mono(sc, size=15, color="#FFFFFF" if is_hi else TEAL, weight=BOLD),
            ).arrange(DOWN, buff=0.04).move_to(pb.get_center())
            diag_pills.add(VGroup(pb, pt))
        diag_pills.arrange(RIGHT, buff=0.10).move_to([3.45, 0.90, 0])
        r1_sub = txt("Amino acid hiếm & cồng kềnh → thưởng bảo tồn cao", size=13, color=MUTED).move_to([3.45, 0.16, 0])

        # Highlight A-A and W-W on heatmap
        hl_aa = SurroundingRectangle(cells[("A", "A")], color=INK, buff=0.02, stroke_width=2.5)
        hl_ww = SurroundingRectangle(cells[("W", "W")], color=CORAL, buff=0.03, stroke_width=3.0)
        hl_cc = SurroundingRectangle(cells[("C", "C")], color=INK, buff=0.02, stroke_width=2.5)

        self.splay(FadeIn(r1_box), FadeIn(r1_hdr), run_time=1.0)
        self.splay(
            Create(hl_aa),
            Create(hl_cc),
            Create(hl_ww),
            FadeIn(diag_pills, lag_ratio=0.18),
            FadeIn(r1_sub),
            run_time=3.6,
        )
        self.swait(3.2)

        # Rule 2 Card: Off-diagonal 3 regimes (matching TEM-3 mutations)
        r2_box = card_box(5.6, 2.55, fill=CARD_BG, stroke=BORDER, stroke_width=1.8).move_to([3.45, -1.75, 0])
        r2_hdr = txt("2. Ngoài đường chéo: 3 miền tiến hóa", size=17, color=INK, weight=BOLD).move_to([3.45, -0.78, 0])

        rows_data = [
            ("Gần gũi (> 0)", "Q–K = +1, E–K = +1 (TEM-3)", TEAL, TEAL_BG),
            ("Trung tính (= 0)", "G–S = 0 (TEM-3)", AMBER, AMBER_BG),
            ("Xa lạ (< 0)", "R–S = -1, D–W = -4", CORAL, CORAL_BG),
        ]
        r2_rows = VGroup()
        for tag, desc, col, bg in rows_data:
            tb = card_box(1.55, 0.44, fill=bg, stroke=col, stroke_width=1.5, radius=0.06)
            tt = txt(tag, size=12, color=col, weight=BOLD).move_to(tb.get_center())
            dt = mono(desc, size=13, color=INK, weight=BOLD)
            r2_rows.add(VGroup(VGroup(tb, tt), dt).arrange(RIGHT, buff=0.18))
        r2_rows.arrange(DOWN, aligned_edge=LEFT, buff=0.14).move_to([3.45, -1.92, 0])

        # Highlight (Q,K), (E,K), (G,S), (D,W) on heatmap
        hl_qk = SurroundingRectangle(cells[("Q", "K")], color=TEAL, buff=0.03, stroke_width=2.8)
        hl_ek = SurroundingRectangle(cells[("E", "K")], color=TEAL, buff=0.03, stroke_width=2.8)
        hl_gs = SurroundingRectangle(cells[("G", "S")], color=AMBER, buff=0.03, stroke_width=2.8)
        hl_dw = SurroundingRectangle(cells[("D", "W")], color=CORAL, buff=0.03, stroke_width=2.8)

        self.splay(FadeOut(hl_aa), FadeOut(hl_cc), FadeOut(hl_ww), FadeIn(r2_box), FadeIn(r2_hdr), run_time=1.2)
        self.splay(Create(hl_qk), Create(hl_ek), FadeIn(r2_rows[0]), run_time=2.8)
        self.swait(1.5)
        self.splay(Create(hl_gs), FadeIn(r2_rows[1]), run_time=2.4)
        self.swait(1.2)
        self.splay(Create(hl_dw), FadeIn(r2_rows[2]), run_time=2.4)
        self.finish_segment()


# ================================================================ SCENE 5
class Scene05DpSimilarity(SyncedScene):
    def construct(self) -> None:
        self.begin_scene("s05_dp_similarity", 2, 1, "BLOSUM62 trong bảng DP & Sinh ra chỉ số Similarity")

        # Left: 5x5 DP table for TEM-1 (L V E Y) vs TEM-3 (L V K Y) at pos 100..103
        seq_ref = ["-", "L", "V", "E", "Y"]
        seq_var = ["-", "L", "V", "K", "Y"]
        dp_vals = [
            [0, -4, -8, -12, -16],
            [-4, 4, 0, -4, -8],
            [-8, 0, 8, 4, 0],
            [-12, -4, 4, 9, 5],
            [-16, -8, 0, 5, 16],
        ]

        cw, ch = 0.72, 0.56
        origin_x, origin_y = -4.25, 1.45
        dp_cells: dict[tuple[int, int], VGroup] = {}
        dp_group = VGroup()

        for i in range(5):
            lbl_r = mono(seq_ref[i], size=17, color=CORAL if i == 3 else TEAL, weight=BOLD)
            lbl_r.move_to([origin_x - 0.55, origin_y - i * ch, 0])
            dp_group.add(lbl_r)
        for j in range(5):
            lbl_c = mono(seq_var[j], size=17, color=CORAL if j == 3 else TEAL, weight=BOLD)
            lbl_c.move_to([origin_x + j * cw, origin_y + 0.48, 0])
            dp_group.add(lbl_c)

        tag_ref = txt("TEM-1 (100–103)", size=13, color=MUTED).move_to([origin_x - 1.35, origin_y - 1.1, 0]).rotate(90 * DEGREES)
        tag_var = txt("TEM-3 (100–103)", size=13, color=MUTED).move_to([origin_x + 2 * cw, origin_y + 0.85, 0])
        dp_group.add(tag_ref, tag_var)

        for i in range(5):
            for j in range(5):
                is_init = i == 0 or j == 0
                sq = Rectangle(
                    width=cw,
                    height=ch,
                    fill_color="#F1F5F9" if is_init else "#FFFFFF",
                    fill_opacity=1.0,
                    stroke_color=BORDER,
                    stroke_width=1.2,
                ).move_to([origin_x + j * cw, origin_y - i * ch, 0])
                num = mono(str(dp_vals[i][j]), size=15, color=MUTED if is_init else INK, weight=BOLD if i == j else NORMAL)
                num.move_to(sq.get_center())
                if not is_init:
                    num.set_opacity(0.0)
                cell = VGroup(sq, num)
                dp_cells[(i, j)] = cell
                dp_group.add(cell)

        # Right: BLOSUM62 mini lookup card
        lu_box = card_box(4.7, 2.75, fill=CARD_BG, stroke=TEAL, stroke_width=1.8).move_to([3.3, 0.50, 0])
        lu_hdr = txt("Tra bảng BLOSUM62 (g = -4)", size=17, color=TEAL, weight=BOLD).move_to([3.3, 1.52, 0])
        lu_rows = VGroup(
            mono("L – L :  +4", size=16, color=INK),
            mono("V – V :  +4", size=16, color=INK),
            mono("E – K :  +1   ← ô (102)", size=16, color=TEAL, weight=BOLD),
            mono("Y – Y :  +7", size=16, color=INK),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.18).move_to([3.3, 0.42, 0])
        ek_hl = SurroundingRectangle(lu_rows[2], color=TEAL, fill_opacity=0.0, buff=0.08, corner_radius=0.06, stroke_width=2.2)
        lu_group = VGroup(lu_box, lu_hdr, lu_rows)

        self.splay(FadeIn(dp_group), FadeIn(lu_group), run_time=1.8)
        self.swait(1.2)

        # Fill (1,1), (2,2) and neighbor gap predecessors (2,3)=4, (3,2)=4
        self.splay(
            dp_cells[(1, 1)][0].animate.set_fill(TEAL_BG),
            dp_cells[(1, 1)][1].animate.set_opacity(1.0).set_color(TEAL),
            dp_cells[(2, 2)][0].animate.set_fill(TEAL_BG),
            dp_cells[(2, 2)][1].animate.set_opacity(1.0).set_color(TEAL),
            dp_cells[(2, 3)][1].animate.set_opacity(0.85).set_color(MUTED),
            dp_cells[(3, 2)][1].animate.set_opacity(0.85).set_color(MUTED),
            run_time=1.3,
        )

        # Spotlight at (E, K) -> cell (3, 3): diagonal beats up/left gap arrows
        beam = CurvedArrow(lu_rows[2].get_left(), dp_cells[(3, 3)][0].get_right(), angle=0.25, color=TEAL, stroke_width=3.0)
        gap_up = Arrow(dp_cells[(2, 3)][0].get_bottom(), dp_cells[(3, 3)][0].get_top(), buff=0.04, color=MUTED, stroke_width=1.8, max_tip_length_to_length_ratio=0.35)
        gap_left = Arrow(dp_cells[(3, 2)][0].get_right(), dp_cells[(3, 3)][0].get_left(), buff=0.04, color=MUTED, stroke_width=1.8, max_tip_length_to_length_ratio=0.35)
        calc_note = card_box(4.7, 0.65, fill=TEAL_BG, stroke=TEAL, stroke_width=1.6, radius=0.08).move_to([3.3, -1.25, 0])
        calc_txt = mono("Chéo: 8 + (+1) = 9  >  Gap: 4 - 4 = 0", size=14, color=TEAL, weight=BOLD).move_to(calc_note.get_center())

        self.splay(Create(ek_hl), Create(beam), Create(gap_up), Create(gap_left), run_time=1.2)
        self.splay(
            dp_cells[(3, 3)][0].animate.set_fill(CORAL_BG).set_stroke(CORAL, width=2.4),
            dp_cells[(3, 3)][1].animate.set_opacity(1.0).set_color(CORAL),
            FadeIn(calc_note),
            FadeIn(calc_txt),
            run_time=2.0,
        )
        self.swait(2.0)

        # Fill (4,4) = 16 and highlight diagonal traceback path cleanly behind/around values
        diag_highlights = VGroup(*[
            SurroundingRectangle(dp_cells[(k, k)][0], color=TEAL if k != 3 else CORAL, buff=0.0, stroke_width=2.4)
            for k in range(5)
        ])
        self.splay(
            FadeOut(beam),
            FadeOut(gap_up),
            FadeOut(gap_left),
            dp_cells[(4, 4)][0].animate.set_fill(TEAL_BG).set_stroke(TEAL, width=2.4),
            dp_cells[(4, 4)][1].animate.set_opacity(1.0).set_color(TEAL),
            Create(diag_highlights, lag_ratio=0.12),
            run_time=1.8,
        )
        self.swait(1.5)

        # Bottom: Full 286 aa Identity vs Similarity comparison
        comp_box = card_box(12.5, 1.55, fill=CARD_BG, stroke=BORDER, stroke_width=1.6).move_to([0, -2.52, 0])
        comp_hdr = txt("Trên toàn chuỗi TEM-3 (286 aa · Score = 1454):", size=16, color=INK, weight=BOLD).move_to([-3.45, -2.02, 0])
        self.splay(FadeIn(comp_box), FadeIn(comp_hdr), run_time=0.7)

        metric_specs = [
            ("Identity (khớp hệt)", -2.48, 283, INK, ""),
            ("Similarity (BLOSUM > 0)", -2.96, 285, TEAL, "(+Q39K, +E104K)"),
        ]
        for idx, (label_text, row_y, target_n, bar_color, suffix) in enumerate(metric_specs):
            lbl = txt(label_text, size=15, color=bar_color, weight=BOLD).move_to([-4.65, row_y, 0])
            bg = Rectangle(width=4.3, height=0.24, fill_color="#E2E8F0", fill_opacity=1.0, stroke_width=0).move_to([-0.75, row_y, 0])
            self.splay(FadeIn(lbl), FadeIn(bg), run_time=0.35)

            tracker = ValueTracker(0.0)
            fill_bar = always_redraw(
                lambda tr=tracker, r_bg=bg, col=bar_color: Rectangle(
                    width=max(0.01, r_bg.width * (tr.get_value() / 286.0)),
                    height=0.24,
                    fill_color=col,
                    fill_opacity=1.0,
                    stroke_width=0,
                )
                .move_to(r_bg.get_center())
                .align_to(r_bg, LEFT)
            )
            val_mob = always_redraw(
                lambda tr=tracker, r_bg=bg, col=bar_color: mono(
                    f"{int(round(tr.get_value())):>3}/286 = {tr.get_value() / 286.0 * 100:5.2f}%".replace(".", ","),
                    size=13,
                    color=col,
                    weight=BOLD,
                ).next_to(r_bg, RIGHT, buff=0.24)
            )
            self.add(fill_bar, val_mob)
            self.splay(tracker.animate.set_value(float(target_n)), run_time=1.8)
            fill_bar.clear_updaters()
            val_mob.clear_updaters()
            if suffix:
                suf_mob = mono(suffix, size=12, color=bar_color, weight=BOLD).next_to(val_mob, RIGHT, buff=0.14)
                self.splay(FadeIn(suf_mob, shift=LEFT * 0.08), run_time=0.45)
            if idx == 0:
                self.swait(0.6)

        self.finish_segment()


# ================================================================ SCENE 6
class Scene06EndToEndClose(SyncedScene):
    def construct(self) -> None:
        self.begin_scene("s06_end_to_end_close", 3, 2, "Khép vòng End-to-End: Chuẩn Ambler, Kiểm tra chéo & Cây UPGMA", title_size=23)

        # Left Panel: Ambler + Cross-Check
        left_box = card_box(5.85, 3.6, fill=CARD_BG, stroke=BORDER, stroke_width=1.6).move_to([-3.25, 0.30, 0])
        left_hdr = txt("1. Chuẩn hóa Ambler & Kiểm tra chéo", size=17, color=INK, weight=BOLD).move_to([-3.25, 1.78, 0])

        seq_pos = mono("Chuỗi: (37: Q→K, 102: E→K, 236: G→S)", size=13, color=MUTED).move_to([-3.25, 1.25, 0])
        ambler_lbl = mono("Ambler (+2): Q39K · E104K · G238S", size=15, color=TEAL, weight=BOLD).move_to([-3.25, 0.65, 0])
        arr_amb = Arrow(seq_pos.get_bottom(), ambler_lbl.get_top(), buff=0.06, color=TEAL, stroke_width=2.0)

        chk_a = card_box(2.3, 0.56, fill="#FFFFFF", stroke=BORDER, stroke_width=1.4, radius=0.07).move_to([-4.65, -0.30, 0])
        chk_at = mono("Codon: n_missense = 3", size=11, color=INK, weight=BOLD).move_to(chk_a.get_center())
        chk_b = card_box(2.3, 0.56, fill="#FFFFFF", stroke=BORDER, stroke_width=1.4, radius=0.07).move_to([-1.85, -0.30, 0])
        chk_bt = mono("Protein: mismatches = 3", size=11, color=INK, weight=BOLD).move_to(chk_b.get_center())

        badge = card_box(4.6, 0.58, fill=TEAL_BG, stroke=TEAL, stroke_width=2.2, radius=0.09).move_to([-3.25, -1.08, 0])
        badge_t = mono("check = True  (3 == 3 · protein_compare.csv)", size=12, color=TEAL, weight=BOLD).move_to(badge.get_center())

        self.splay(FadeIn(left_box), FadeIn(left_hdr), FadeIn(seq_pos), run_time=1.0)
        self.splay(Create(arr_amb), FadeIn(ambler_lbl), run_time=1.5)
        self.splay(FadeIn(chk_a), FadeIn(chk_at), FadeIn(chk_b), FadeIn(chk_bt), run_time=1.2)
        self.splay(FadeIn(badge), FadeIn(badge_t), run_time=1.5)
        self.swait(1.2)

        # Right Panel: Distance matrix -> UPGMA tree
        right_box = card_box(6.0, 3.6, fill=CARD_BG, stroke=AMBER, stroke_width=1.8).move_to([3.25, 0.30, 0])
        right_hdr = txt("2. Gióng BLOSUM62 liên họ → Cây UPGMA", size=17, color=AMBER, weight=BOLD).move_to([3.25, 1.78, 0])
        dist_eq = mtex(r"d = 1 - \text{identity}", size=26, color=INK).move_to([3.25, 1.24, 0])

        # Clean UPGMA dendrogram matching results/family_tree.nwk:
        # ((((TEM-1:0.175,SHV-1:0.175):0.131,CTX-M-15:0.307):0.077,AmpC:0.383):0.006,OXA-48:0.390)
        leaf_x = 4.02
        ys = [0.65, 0.15, -0.35, -0.85, -1.30]
        names = [
            "TEM-1 (Lớp A)",
            "SHV-1 (64,9% · Lớp A)",
            "CTX-M-15 (37,8% · Lớp A)",
            "AmpC (23,9% · Lớp C)",
            "OXA-48 (22,6% · Lớp D)",
        ]
        cols = [TEAL, TEAL, TEAL, CORAL, CORAL]

        x_n1 = leaf_x - 1.02  # TEM-1 + SHV-1
        x_n2 = leaf_x - 1.82  # + CTX-M-15
        x_n3 = leaf_x - 2.38  # + AmpC
        x_n4 = leaf_x - 2.58  # + OXA-48

        y_n1 = 0.5 * (ys[0] + ys[1])
        y_n2 = 0.5 * (y_n1 + ys[2])
        y_n3 = 0.5 * (y_n2 + ys[3])
        y_n4 = 0.5 * (y_n3 + ys[4])

        leaf_nodes = [
            VGroup(
                Dot([leaf_x, y, 0], radius=0.05, color=col),
                txt(nm, size=11, color=col, weight=BOLD if col == TEAL else NORMAL).move_to([leaf_x + 0.12, y, 0]),
            )
            for nm, y, col in zip(names, ys, cols)
        ]
        for node in leaf_nodes:
            node[1].next_to(node[0], RIGHT, buff=0.08)

        root_stem = Line([x_n4 - 0.22, y_n4, 0], [x_n4, y_n4, 0], color=INK, stroke_width=2.2)
        tree_levels = [
            (
                VGroup(
                    Line([x_n4, y_n4, 0], [x_n4, y_n3, 0], color=INK, stroke_width=2.2),
                    Line([x_n4, y_n4, 0], [x_n4, ys[4], 0], color=INK, stroke_width=2.2),
                ),
                VGroup(
                    Line([x_n4, y_n3, 0], [x_n3, y_n3, 0], color=INK, stroke_width=2.2),
                    Line([x_n4, ys[4], 0], [leaf_x, ys[4], 0], color=CORAL, stroke_width=2.2),
                ),
                [leaf_nodes[4]],
            ),
            (
                VGroup(
                    Line([x_n3, y_n3, 0], [x_n3, y_n2, 0], color=INK, stroke_width=2.2),
                    Line([x_n3, y_n3, 0], [x_n3, ys[3], 0], color=INK, stroke_width=2.2),
                ),
                VGroup(
                    Line([x_n3, y_n2, 0], [x_n2, y_n2, 0], color=INK, stroke_width=2.2),
                    Line([x_n3, ys[3], 0], [leaf_x, ys[3], 0], color=CORAL, stroke_width=2.2),
                ),
                [leaf_nodes[3]],
            ),
            (
                VGroup(
                    Line([x_n2, y_n2, 0], [x_n2, y_n1, 0], color=TEAL, stroke_width=2.4),
                    Line([x_n2, y_n2, 0], [x_n2, ys[2], 0], color=TEAL, stroke_width=2.4),
                ),
                VGroup(
                    Line([x_n2, y_n1, 0], [x_n1, y_n1, 0], color=TEAL, stroke_width=2.4),
                    Line([x_n2, ys[2], 0], [leaf_x, ys[2], 0], color=TEAL, stroke_width=2.4),
                ),
                [leaf_nodes[2]],
            ),
            (
                VGroup(
                    Line([x_n1, y_n1, 0], [x_n1, ys[0], 0], color=TEAL, stroke_width=2.6),
                    Line([x_n1, y_n1, 0], [x_n1, ys[1], 0], color=TEAL, stroke_width=2.6),
                ),
                VGroup(
                    Line([x_n1, ys[0], 0], [leaf_x, ys[0], 0], color=TEAL, stroke_width=2.6),
                    Line([x_n1, ys[1], 0], [leaf_x, ys[1], 0], color=TEAL, stroke_width=2.6),
                ),
                [leaf_nodes[0], leaf_nodes[1]],
            ),
        ]

        self.splay(FadeIn(right_box), FadeIn(right_hdr), Write(dist_eq), run_time=1.3)
        self.splay(Create(root_stem), run_time=0.2)
        for splits, branches, leaves in tree_levels:
            self.splay(Create(splits, lag_ratio=0), run_time=0.28)
            self.splay(
                Create(branches, lag_ratio=0),
                *[FadeIn(lf, shift=RIGHT * 0.06) for lf in leaves],
                run_time=0.52,
            )
        self.swait(1.1)

        # Bottom End-to-End Ribbon
        ribbon_box = card_box(12.5, 1.05, fill=TEAL_BG, stroke=TEAL, stroke_width=2.0).move_to([0, -2.55, 0])
        ribbon_txt = txt(
            "Pipeline khép kín:  NCBI FASTA  →  ORF & DNA DP  →  Protein BLOSUM62  →  Ambler · Check True · UPGMA",
            size=16,
            color=TEAL,
            weight=BOLD,
        ).move_to(ribbon_box.get_center())
        if ribbon_txt.width > 12.0:
            ribbon_txt.scale_to_fit_width(12.0)

        self.splay(FadeIn(ribbon_box), FadeIn(ribbon_txt), run_time=1.6)
        self.finish_segment()


SCENES = [
    Scene01Hook,
    Scene02DnaCodon,
    Scene03ScoringContrast,
    Scene04BlosumAnatomy,
    Scene05DpSimilarity,
    Scene06EndToEndClose,
]


def _render_scene(scene_cls: type[Scene], quality_flag: str, preview_frame: bool) -> Path:
    args = [
        sys.executable,
        "-m",
        "manim",
        f"-{quality_flag}",
        "--media_dir",
        str(VIDEO_DIR / "media"),
    ]
    if preview_frame:
        args.extend(["-s", "--format", "png"])
    args.extend([str(Path(__file__).resolve()), scene_cls.__name__])
    subprocess.run(args, check=True)

    if preview_frame:
        pngs = sorted((VIDEO_DIR / "media" / "images").rglob(f"{scene_cls.__name__}*.png"))
        return pngs[-1]
    mp4s = sorted((VIDEO_DIR / "media" / "videos").rglob(f"{scene_cls.__name__}.mp4"))
    return mp4s[-1]


def build_full_video(
    quality: str = "high",
    preview_frames: bool = False,
    skip_tts: bool = False,
) -> Path:
    if skip_tts:
        from generate_voiceover import generate_audio_and_manifest

        generate_audio_and_manifest(AUDIO_DIR, skip_tts=True)

    qflag = {"low": "ql", "medium": "qm", "high": "qh"}[quality]
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    rendered: list[Path] = []
    for cls in SCENES:
        out = _render_scene(cls, qflag, preview_frames)
        rendered.append(out)
        print(f"Rendered {cls.__name__} -> {out}", flush=True)

    if preview_frames:
        return OUTPUT_DIR

    concat_list = OUTPUT_DIR / "concat_list.txt"
    concat_list.write_text(
        "".join(f"file '{p.resolve().as_posix()}'\n" for p in rendered),
        encoding="utf-8",
    )
    final_mp4 = OUTPUT_DIR / "blatem_algorithm_overview.mp4"
    subprocess.run(
        [
            "ffmpeg",
            "-y",
            "-loglevel",
            "error",
            "-f",
            "concat",
            "-safe",
            "0",
            "-i",
            str(concat_list),
            "-c:v",
            "libx264",
            "-pix_fmt",
            "yuv420p",
            "-r",
            "60",
            "-c:a",
            "aac",
            "-b:a",
            "192k",
            str(final_mp4),
        ],
        check=True,
    )
    concat_list.unlink(missing_ok=True)
    return final_mp4


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Render 6 cảnh Manim và ghép video tổng kết.")
    parser.add_argument("--quality", choices=("low", "medium", "high"), default="high")
    parser.add_argument("--preview-frames", action="store_true", help="Chỉ xuất PNG khung cuối để duyệt bố cục.")
    parser.add_argument("--skip-tts", action="store_true", help="Đo lại ffprobe từ MP3 có sẵn trong video/audio/ trước khi render.")
    args = parser.parse_args()

    res = build_full_video(quality=args.quality, preview_frames=args.preview_frames, skip_tts=args.skip_tts)
    print(f"Done: {res}")
