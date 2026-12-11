#!/usr/bin/env python3
"""Draw transparent PNG diagrams of parallel-prefix adders.

Supported structures
--------------------
- Kogge-Stone: dense radix-2 prefix network (log2(n) levels).
- Ladner-Fischer: grouped upper-half fanout network.
- Brent-Kung: an up-sweep reduction tree followed by a down-sweep distribution
  tree.

Three functional sections:
1. Pre-processing: p_i = A_i XOR B_i, g_i = A_i AND B_i
2. Carry generation: (G_H, P_H) o (G_L, P_L)
3. Post-processing: S_i = p_i XOR C_i
"""

from __future__ import annotations

import argparse
import math
from dataclasses import dataclass
from pathlib import Path
from typing import List, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, RegularPolygon


# ---------------------------------------------------------------------------
# Visual theme & layout constants
# ---------------------------------------------------------------------------
PITCH = 0.96
LEVEL_GAP = 0.92

COLORS = {
    "ink": "#1E293B",
    "wire": "#475569",
    "rail": "#94A3B8",
    "propagate": "#2563EB",
    "generate": "#0F9D78",
    "preprocess": "#D97706",
    "carry": "#2563EB",
    "postprocess": "#7C3AED",
}

TOPOLOGY_COLORS = {
    "kogge_stone": ["#2563EB", "#0D9488", "#7C3AED", "#DB2777", "#D97706"],
    "ladner_fischer": ["#F97316", "#EA580C", "#C026D3", "#7C3AED", "#2563EB"],
    "brent_kung_up": ["#0F766E", "#0D9488", "#0891B2", "#2563EB", "#4F46E5"],
    "brent_kung_down": ["#F59E0B", "#E8792E", "#D946EF", "#8B5CF6", "#6366F1"],
}

DISPLAY_NAMES = {
    "kogge_stone": "Kogge–Stone Prefix Adder",
    "ladner_fischer": "Ladner–Fischer Prefix Adder",
    "brent_kung": "Brent–Kung Prefix Adder",
}


# ---------------------------------------------------------------------------
# Prefix-network data structures and topology builders
# ---------------------------------------------------------------------------
@dataclass
class SignalRef:
    """A paired (G, P) signal at a bit/prefix position."""
    bit_index: int
    x: float
    y: float
    interval_low: int
    interval_high: int
    is_input: bool = False


@dataclass
class PrefixCell:
    """One prefix operator cell, with its two source signals."""
    bit_index: int
    lower_source_index: int
    high_source: SignalRef
    low_source: SignalRef
    level: int
    phase: str
    x: float
    y: float
    interval_low: int
    interval_high: int
    color: str

    def as_signal(self) -> SignalRef:
        return SignalRef(
            bit_index=self.bit_index,
            x=self.x,
            y=self.y,
            interval_low=self.interval_low,
            interval_high=self.interval_high,
            is_input=False,
        )


@dataclass
class PrefixNetwork:
    cells_by_level: List[List[PrefixCell]]
    final_state: List[SignalRef]
    level_labels: List[str]
    phases: List[str]


def bit_x(bit_index: int, n: int) -> float:
    """Place bits from MSB (n-1) on the left to LSB (0) on the right."""
    return (n - 1 - bit_index) * PITCH


def topology_level_count(kind: str, n: int) -> int:
    k = int(math.log2(n))
    if kind in ("kogge_stone", "ladner_fischer"):
        return k
    if kind == "brent_kung":
        return 2 * k - 2
    raise ValueError(f"Unknown adder topology: {kind}")


def brent_kung_down_targets(n: int, stage: int) -> List[int]:
    """Return bit indices updated during Brent-Kung down-sweep stage `stage`.

    `stage` counts down from k-2 to 0, where `step = 1 << stage`.
    Odd multiples of `step` starting at `3 * step - 1` receive prefixes
    from `i - step`.
    """
    step = 1 << stage
    stride = 2 * step
    return list(range(3 * step - 1, n, stride))


def expected_cell_count(kind: str, n: int) -> int:
    k = int(math.log2(n))
    if kind == "kogge_stone":
        return n * k - n + 1
    if kind == "ladner_fischer":
        return (n // 2) * k
    if kind == "brent_kung":
        up_cells = sum(max(0, (n + 1) // (1 << (s + 1)) - 1) for s in range(k))
        down_cells = sum(len(brent_kung_down_targets(n, s)) for s in range(k - 2, -1, -1))
        return up_cells + down_cells
    raise ValueError(kind)


def make_prefix_network(kind: str, n: int, source_y: float, first_y: float) -> PrefixNetwork:
    """Construct cells and source links for a radix-2 prefix network."""
    levels = topology_level_count(kind, n)
    initial = [
        SignalRef(i, bit_x(i, n), source_y, i, i, is_input=True)
        for i in range(n)
    ]
    state = initial[:]
    cells_by_level: List[List[PrefixCell]] = []
    level_labels: List[str] = []
    phases: List[str] = []

    def add_level(
        level: int,
        merge_pairs: Sequence[Tuple[int, int]],
        phase: str,
        label: str,
    ) -> None:
        nonlocal state
        y = first_y + level * LEVEL_GAP
        palette = (
            TOPOLOGY_COLORS["brent_kung_up"] if phase == "up" else
            TOPOLOGY_COLORS["brent_kung_down"] if phase == "down" else
            TOPOLOGY_COLORS[kind]
        )
        cells: List[PrefixCell] = []
        updated = state[:]
        for i, low_i in merge_pairs:
            high_ref = state[i]
            low_ref = state[low_i]
            low_interval = min(high_ref.interval_low, low_ref.interval_low)
            high_interval = max(high_ref.interval_high, low_ref.interval_high)
            cell = PrefixCell(
                bit_index=i,
                lower_source_index=low_i,
                high_source=high_ref,
                low_source=low_ref,
                level=level,
                phase=phase,
                x=bit_x(i, n),
                y=y,
                interval_low=low_interval,
                interval_high=high_interval,
                color=palette[level % len(palette)],
            )
            cells.append(cell)
            updated[i] = cell.as_signal()
        cells_by_level.append(cells)
        state = updated
        level_labels.append(label)
        phases.append(phase)

    k = int(math.log2(n))

    if kind == "kogge_stone":
        for level in range(k):
            distance = 1 << level
            pairs = [(i, i - distance) for i in range(distance, n)]
            add_level(level, pairs, "ks", f"L{level + 1} · d={distance}")

    elif kind == "ladner_fischer":
        for level in range(k):
            half = 1 << level
            group = 2 * half
            pairs: List[Tuple[int, int]] = []
            for base in range(0, n, group):
                middle = base + half - 1
                for i in range(middle + 1, min(base + group, n)):
                    pairs.append((i, middle))
            add_level(level, pairs, "lf", f"L{level + 1} · grp={group}")

    elif kind == "brent_kung":
        level = 0
        for stage in range(k):
            distance = 1 << stage
            stride = 2 * distance
            pairs = [(i, i - distance) for i in range(stride - 1, n, stride)]
            add_level(level, pairs, "up", f"UP {stage + 1} · d={distance}")
            level += 1
        for stage in range(k - 2, -1, -1):
            distance = 1 << stage
            pairs = [(i, i - distance) for i in brent_kung_down_targets(n, stage)]
            add_level(level, pairs, "down", f"DN · d={distance}")
            level += 1

    else:
        raise ValueError(f"Unknown adder topology: {kind}")

    if len(cells_by_level) != levels:
        raise RuntimeError(
            f"Internal topology error: expected {levels} levels, got {len(cells_by_level)}"
        )

    return PrefixNetwork(cells_by_level, state, level_labels, phases)


# ---------------------------------------------------------------------------
# Routing & drawing helpers
# ---------------------------------------------------------------------------
def signal_output_y(ref: SignalRef, node_half_height: float = 0.17) -> float:
    return ref.y + (0.08 if ref.is_input else node_half_height)


def draw_angled_bus_wire(
    ax,
    start: Tuple[float, float],
    end: Tuple[float, float],
    y_bus: float,
    color: str,
    lw: float = 1.05,
    alpha: float = 0.9,
    zorder: int = 2,
) -> None:
    """Draw a 3-segment path: angled drop -> horizontal run -> angled drop."""
    x0, y0 = start
    x1, y1 = end

    # Clamp y_bus strictly inside (y0, y1) when possible.
    if y1 > y0 + 0.04:
        y_bus = max(y0 + 0.02, min(y1 - 0.02, y_bus))

    dx_total = x1 - x0
    slope_dx = min(0.14, abs(dx_total) * 0.25) if abs(dx_total) > 0.02 else 0.0
    sign_x = 1.0 if dx_total >= 0 else -1.0

    p0 = (x0, y0)
    p1 = (x0 + sign_x * slope_dx, y_bus)
    p2 = (x1 - sign_x * slope_dx, y_bus)
    p3 = (x1, y1)

    xs = [p0[0], p1[0], p2[0], p3[0]]
    ys = [p0[1], p1[1], p2[1], p3[1]]
    ax.plot(xs, ys, color=color, linewidth=lw, alpha=alpha,
            solid_capstyle="round", solid_joinstyle="round", zorder=zorder)


def add_stage_heading(
    ax, x_center: float, y: float, number: str, title: str,
    subtitle: str, color: str, x_left: float
) -> None:
    badge = Circle((x_left + 0.18, y), 0.17, facecolor=color,
                   edgecolor="none", zorder=8)
    ax.add_patch(badge)
    ax.text(x_left + 0.18, y, number, color="white", ha="center", va="center",
            fontsize=8.5, fontweight="bold", zorder=9)
    ax.text(x_left + 0.45, y - 0.02, title.upper(), color=color,
            ha="left", va="center", fontsize=9.0, fontweight="bold", zorder=8)
    ax.text(x_center, y + 0.24, subtitle, color="#475569", ha="center",
            va="center", fontsize=7.0, zorder=8)


def add_round_box(
    ax, center: Tuple[float, float], width: float, height: float,
    face: str, edge: str, lw: float = 1.0, radius: float = 0.06,
    alpha: float = 1.0, zorder: int = 4
) -> None:
    x, y = center
    patch = FancyBboxPatch(
        (x - width / 2, y - height / 2), width, height,
        boxstyle=f"round,pad=0.015,rounding_size={radius}",
        facecolor=face, edgecolor=edge, linewidth=lw, alpha=alpha, zorder=zorder,
    )
    ax.add_patch(patch)


def draw_prefix_cell(ax, cell: PrefixCell, kind: str, node_w: float, node_h: float) -> None:
    if kind == "kogge_stone":
        patch = RegularPolygon(
            (cell.x, cell.y), numVertices=4, radius=node_w * 0.64,
            orientation=math.pi / 4, facecolor=cell.color,
            edgecolor="#FFFFFF", linewidth=1.0, zorder=5,
        )
        ax.add_patch(patch)
    elif kind == "ladner_fischer":
        patch = Circle(
            (cell.x, cell.y), radius=node_w * 0.42,
            facecolor=cell.color, edgecolor="#FFFFFF",
            linewidth=1.0, zorder=5,
        )
        ax.add_patch(patch)
    else:
        patch = FancyBboxPatch(
            (cell.x - node_w * 0.52, cell.y - node_h * 0.48),
            node_w * 1.04, node_h * 0.96,
            boxstyle="round,pad=0.01,rounding_size=0.035",
            facecolor=cell.color, edgecolor="#FFFFFF",
            linewidth=1.0, zorder=5,
        )
        ax.add_patch(patch)
    ax.text(cell.x, cell.y, "PG", ha="center", va="center",
            color="white", fontsize=5.6, fontweight="bold", zorder=6)


def draw_input_and_preprocessing(
    ax, n: int, input_y: float, pg_y: float, source_y: float, card_w: float
) -> None:
    input_h = 0.42
    pg_h = 0.46
    for i in range(n - 1, -1, -1):
        x = bit_x(i, n)
        add_round_box(ax, (x, input_y), card_w, input_h,
                      face="#F8FAFC", edge="#94A3B8", lw=0.9, radius=0.045)
        ax.text(x, input_y - 0.05, f"{i}", ha="center", va="center",
                color="#0F172A", fontsize=7.0, fontweight="bold", zorder=7)
        ax.text(x, input_y + 0.11, "A, B", ha="center", va="center",
                color="#64748B", fontsize=5.5, zorder=7)

        ax.plot([x, x], [input_y + input_h / 2, pg_y - pg_h / 2],
                color="#94A3B8", linewidth=0.85, alpha=0.85, zorder=1)

        add_round_box(ax, (x, pg_y), card_w * 1.05, pg_h,
                      face="#FFFFFF", edge="#D97706", lw=1.0, radius=0.05)
        inner_w = card_w * 0.48
        inner_h = pg_h * 0.68
        add_round_box(ax, (x - card_w * 0.245, pg_y), inner_w, inner_h,
                      face=COLORS["propagate"], edge=COLORS["propagate"],
                      lw=0.5, radius=0.04, zorder=5)
        add_round_box(ax, (x + card_w * 0.245, pg_y), inner_w, inner_h,
                      face=COLORS["generate"], edge=COLORS["generate"],
                      lw=0.5, radius=0.04, zorder=5)
        ax.text(x - card_w * 0.245, pg_y, "P", ha="center", va="center",
                color="white", fontsize=6.3, fontweight="bold", zorder=7)
        ax.text(x + card_w * 0.245, pg_y, "G", ha="center", va="center",
                color="white", fontsize=6.3, fontweight="bold", zorder=7)

        ax.plot([x, x], [pg_y + pg_h / 2, source_y - 0.08],
                color="#64748B", linewidth=0.9, zorder=1)
        ax.add_patch(Circle((x, source_y), 0.075, facecolor="#334155",
                            edgecolor="white", linewidth=0.75, zorder=4))


def draw_network(
    ax, kind: str, n: int, network: PrefixNetwork,
    node_w: float, node_h: float, first_y: float, right_label_x: float
) -> None:
    y_last = first_y + (len(network.cells_by_level) - 1) * LEVEL_GAP

    for i in range(n):
        x = bit_x(i, n)
        ax.plot([x, x], [network.cells_by_level[0][0].high_source.y, y_last + 0.22],
                color=COLORS["rail"], linewidth=0.55, alpha=0.20,
                linestyle=(0, (2.0, 3.2)), zorder=0)

    for level, cells in enumerate(network.cells_by_level):
        y_level = first_y + level * LEVEL_GAP
        num_cells = max(1, len(cells))

        for idx, cell in enumerate(cells):
            # Stagger horizontal bus lanes across cells in the same level.
            frac = (idx + 0.5) / num_cells
            low_start = (cell.low_source.x, signal_output_y(cell.low_source, node_h / 2))
            low_end = (cell.x, cell.y - node_h * 0.48)
            y_bus_low = low_start[1] + (0.22 + 0.42 * frac) * (low_end[1] - low_start[1])
            draw_angled_bus_wire(
                ax, low_start, low_end, y_bus_low,
                color=cell.color, lw=1.05, alpha=0.88, zorder=2
            )

            high_start = (cell.high_source.x, signal_output_y(cell.high_source, node_h / 2))
            high_end = (cell.x, cell.y - node_h * 0.48)
            y_bus_high = high_start[1] + (0.14 + 0.30 * ((idx + 0.2) / num_cells)) * (
                high_end[1] - high_start[1]
            )
            draw_angled_bus_wire(
                ax, high_start, high_end, y_bus_high,
                color=COLORS["wire"], lw=1.0, alpha=0.85, zorder=2
            )

        for cell in cells:
            draw_prefix_cell(ax, cell, kind, node_w, node_h)

        phase = network.phases[level]
        phase_color = (
            TOPOLOGY_COLORS["brent_kung_up"][level % 5] if phase == "up" else
            TOPOLOGY_COLORS["brent_kung_down"][level % 5] if phase == "down" else
            TOPOLOGY_COLORS[kind][level % len(TOPOLOGY_COLORS[kind])]
        )
        ax.text(right_label_x, y_level, network.level_labels[level],
                color=phase_color, fontsize=6.4, ha="left", va="center",
                fontweight="bold", zorder=7)


def draw_carry_and_postprocessing(
    ax, n: int, network: PrefixNetwork, carry_y: float,
    xor_y: float, output_y: float, node_h: float, x_max: float
) -> None:
    """Connect final prefix signals to C_{i+1} (with C0=0), then compute S_i = P_i ^ C_i."""
    chip_w = min(0.56, PITCH * 0.62)
    chip_h = 0.28
    xor_r = 0.16
    sum_w = min(0.62, PITCH * 0.70)

    # Place carry chips C_0 .. C_{n-1} aligned under each bit column i.
    carry_pos = {}
    for i in range(n):
        x = bit_x(i, n)
        cy = carry_y
        carry_pos[i] = (x, cy)
        add_round_box(ax, (x, cy), chip_w, chip_h,
                      face="#E0F2FE", edge="#0284C7", lw=0.9,
                      radius=0.05, zorder=5)
        ax.text(x, cy, f"C{i}", ha="center", va="center",
                color="#075985", fontsize=5.6, fontweight="bold", zorder=7)

    # C0 = 0 chip on the right beside LSB (bit 0).
    c0_x = x_max + 0.68
    add_round_box(ax, (c0_x, carry_y), 0.62, chip_h,
                  face="#F1F5F9", edge="#64748B", lw=0.9,
                  radius=0.05, zorder=5)
    ax.text(c0_x, carry_y, "C0 = 0", ha="center", va="center",
            color="#334155", fontsize=5.4, fontweight="bold", zorder=7)
    ax.add_patch(FancyArrowPatch(
        (c0_x - 0.31, carry_y), (bit_x(0, n) + chip_w / 2, carry_y),
        arrowstyle="-|>", mutation_scale=5.2, linewidth=0.85,
        color="#64748B", zorder=3,
    ))

    # Route prefix output at column i to C_{i+1} (for i < n-1) or Cout (for i == n-1).
    for i in range(n):
        src = network.final_state[i]
        start = (src.x, signal_output_y(src, node_h / 2))
        if i + 1 < n:
            dst_x, dst_y = carry_pos[i + 1]
            draw_angled_bus_wire(
                ax, start, (dst_x, dst_y - chip_h / 2),
                y_bus=(start[1] + dst_y) * 0.5,
                color="#0284C7", lw=0.95, alpha=0.82, zorder=2,
            )
            ax.add_patch(FancyArrowPatch(
                (dst_x, dst_y - chip_h / 2 - 0.04),
                (dst_x, dst_y - chip_h / 2),
                arrowstyle="-|>", mutation_scale=5.2, linewidth=0.9,
                color="#0284C7", zorder=3,
            ))
        else:
            cout_x = bit_x(n - 1, n)
            cout_y = carry_y - 0.42
            add_round_box(ax, (cout_x, cout_y), 0.62, chip_h,
                          face="#CCFBF1", edge="#0F9D78", lw=0.9,
                          radius=0.05, zorder=5)
            ax.text(cout_x, cout_y, "Cout", ha="center", va="center",
                    color="#047857", fontsize=5.5, fontweight="bold", zorder=7)
            ax.add_patch(FancyArrowPatch(
                start, (cout_x, cout_y + chip_h / 2),
                arrowstyle="-|>", mutation_scale=5.2, linewidth=0.9,
                color="#0F9D78", zorder=3,
            ))

    # Post-processing XOR: S_i = P_i XOR C_i
    for i in range(n):
        x = bit_x(i, n)
        cx, cy = carry_pos[i]

        ax.add_patch(FancyArrowPatch(
            (cx, cy + chip_h / 2), (x, xor_y - xor_r),
            arrowstyle="-|>", mutation_scale=5.5, linewidth=0.9,
            color="#0284C7", zorder=3,
        ))
        ax.add_patch(Circle((x, xor_y), xor_r, facecolor="#F3E8FF",
                            edgecolor=COLORS["postprocess"], linewidth=1.15, zorder=5))
        ax.text(x, xor_y, "⊕", ha="center", va="center", fontsize=10.5,
                color=COLORS["postprocess"], fontweight="bold", zorder=6)

        ax.add_patch(FancyArrowPatch(
            (x, xor_y + xor_r), (x, output_y - 0.17),
            arrowstyle="-|>", mutation_scale=6.0, linewidth=0.95,
            color=COLORS["postprocess"], zorder=3,
        ))
        add_round_box(ax, (x, output_y), sum_w, 0.34,
                      face="#F5F3FF", edge="#8B5CF6", lw=1.0,
                      radius=0.05, zorder=5)
        ax.text(x, output_y, f"S{i}", ha="center", va="center",
                color="#5B21B6", fontsize=6.2, fontweight="bold", zorder=7)


def draw_legend(ax, x_center: float, y: float) -> None:
    items = [
        (COLORS["propagate"], "P: propagate"),
        (COLORS["generate"], "G: generate"),
        ("#475569", "PG: prefix cell"),
    ]
    total_w = 4.9
    start_x = x_center - total_w / 2
    for j, (color, label) in enumerate(items):
        x = start_x + j * 1.65
        ax.add_patch(Circle((x, y), 0.055, facecolor=color, edgecolor="none", zorder=6))
        ax.text(x + 0.12, y, label, fontsize=6.0, color="#475569",
                ha="left", va="center", zorder=6)


def render_adder(kind: str, n: int, outdir: Path, dpi: int = 220) -> Path:
    if n not in (8, 16, 32):
        raise ValueError("Supported bit-widths are 8, 16, and 32.")

    levels = topology_level_count(kind, n)
    x_max = (n - 1) * PITCH
    x_left = -1.55
    x_right_label = x_max + 0.55
    x_right = x_max + 1.95
    x_center = x_max / 2

    title_y = 0.23
    subtitle_y = 0.53
    pre_heading_y = 0.96
    input_y = 1.67
    pg_y = 2.46
    source_y = 3.08
    carry_heading_y = 3.55
    first_network_y = 4.65
    last_network_y = first_network_y + (levels - 1) * LEVEL_GAP
    post_heading_y = last_network_y + 0.65
    carry_y = post_heading_y + 0.95
    xor_y = carry_y + 0.68
    output_y = xor_y + 0.68
    footer_y = output_y + 0.55
    fig_h = footer_y + 0.50
    fig_w = max(10.0, x_right - x_left + 0.4)

    node_w = min(0.52, PITCH * 0.58)
    node_h = 0.34
    card_w = min(0.68, PITCH * 0.76)

    network = make_prefix_network(kind, n, source_y, first_network_y)
    total_cells = sum(len(row) for row in network.cells_by_level)
    expected = expected_cell_count(kind, n)
    if total_cells != expected:
        raise RuntimeError(
            f"{kind}: generated {total_cells} cells, expected {expected} for n={n}"
        )

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=dpi)
    fig.patch.set_alpha(0.0)
    ax.set_facecolor("none")
    ax.set_xlim(x_left, x_right)
    ax.set_ylim(fig_h, 0.0)
    ax.axis("off")

    ax.text(x_center, title_y, DISPLAY_NAMES[kind], ha="center", va="center",
            fontsize=15 if n <= 16 else 17, fontweight="bold", color=COLORS["ink"])
    ax.text(x_center, subtitle_y, f"{n}-bit implementation   •   bit order: MSB → LSB",
            ha="center", va="center", fontsize=7.5, color="#64748B")

    add_stage_heading(
        ax, x_center, pre_heading_y, "1", "Pre-processing stage",
        "pᵢ = Aᵢ ⊕ Bᵢ     •     gᵢ = Aᵢ · Bᵢ",
        COLORS["preprocess"], x_left,
    )
    draw_input_and_preprocessing(ax, n, input_y, pg_y, source_y, card_w)

    add_stage_heading(
        ax, x_center, carry_heading_y, "2", "Carry-generation stage",
        "(Gᴴ, Pᴴ) ∘ (Gᴸ, Pᴸ) = (Gᴴ ∨ PᴴGᴸ,  PᴴPᴸ)",
        COLORS["carry"], x_left,
    )
    draw_network(ax, kind, n, network, node_w, node_h,
                 first_network_y, x_right_label)

    add_stage_heading(
        ax, x_center, post_heading_y, "3", "Final / post-processing stage",
        "Cᵢ = Gᵢ₋₁:₀     •     Sᵢ = pᵢ ⊕ Cᵢ",
        COLORS["postprocess"], x_left,
    )
    draw_carry_and_postprocessing(ax, n, network, carry_y, xor_y, output_y, node_h, x_max)

    draw_legend(ax, x_center, footer_y)
    ax.text(x_center, footer_y + 0.27,
            f"Carry levels: {levels}     •     Prefix cells: {total_cells}",
            ha="center", va="center", fontsize=6.5, color="#64748B")

    outdir.mkdir(parents=True, exist_ok=True)
    path = outdir / f"{kind}_n{n}.png"
    fig.savefig(path, format="png", dpi=dpi, transparent=True,
                bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    return path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate colorful, transparent PNG diagrams of prefix adders."
    )
    parser.add_argument(
        "--n", nargs="+", type=int, choices=(8, 16, 32), default=(8, 16, 32),
        help="Bit widths to generate (default: 8 16 32).",
    )
    parser.add_argument(
        "--adder", nargs="+",
        choices=("all", "kogge_stone", "ladner_fischer", "brent_kung"),
        default=("all",),
        help="Topologies to generate (default: all).",
    )
    parser.add_argument(
        "--outdir", type=Path, default=Path("prefix_adder_png"),
        help="Output directory (default: ./prefix_adder_png).",
    )
    parser.add_argument(
        "--dpi", type=int, default=220,
        help="PNG resolution in dots per inch (default: 220).",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.dpi < 72 or args.dpi > 600:
        raise SystemExit("--dpi must be between 72 and 600.")

    topologies = (
        ["kogge_stone", "ladner_fischer", "brent_kung"]
        if "all" in args.adder else args.adder
    )

    generated: List[Path] = []
    for kind in topologies:
        for n in args.n:
            path = render_adder(kind, n, args.outdir, dpi=args.dpi)
            generated.append(path)
            print(
                f"Created {path}  "
                f"(levels={topology_level_count(kind, n)}, "
                f"cells={expected_cell_count(kind, n)})"
            )

    print(f"\nGenerated {len(generated)} transparent PNG file(s) in: {args.outdir.resolve()}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError) as exc:
        raise SystemExit(f"Error: {exc}")