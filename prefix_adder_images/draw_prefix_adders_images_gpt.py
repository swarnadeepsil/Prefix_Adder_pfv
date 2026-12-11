#!/usr/bin/env python3
"""Draw transparent PNG diagrams of parallel-prefix adders.

Supported structures
--------------------
* Kogge-Stone: dense radix-2 prefix network (log2(n) levels).
* Ladner-Fischer: grouped upper-half fanout network, matching the topology
  in the supplied Ladner-Fischer reference image.
* Brent-Kung: an up-sweep reduction tree followed by a down-sweep distribution
  tree.

The drawings use the same three functional sections:
  1. Pre-processing: p_i = A_i XOR B_i, g_i = A_i AND B_i
  2. Carry generation: (G_H, P_H) o (G_L, P_L)
  3. Post-processing: S_i = p_i XOR C_i

Long-range prefix connections use an angled -> horizontal -> angled route.
Overlapping x-spans are assigned separate horizontal routing lanes to make
parallel connections easier to distinguish. Same-column links remain short
and slightly angled.

Examples
--------
    python3 draw_prefix_adders.py
    python3 draw_prefix_adders.py --n 8 16 32 --adder all
    python3 draw_prefix_adders.py --n 16 --adder kogge_stone brent_kung
    python3 draw_prefix_adders.py --outdir figures --dpi 250

Requirements: matplotlib (tested with matplotlib 3.x).
"""

from __future__ import annotations

import argparse
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, RegularPolygon


# ---------------------------------------------------------------------------
# Visual theme
# ---------------------------------------------------------------------------
PITCH = 0.88
LEVEL_GAP = 1.00

COLORS = {
    "ink": "#1E293B",
    "wire": "#64748B",
    "rail": "#94A3B8",
    "propagate": "#2563EB",
    "generate": "#0F9D78",
    "preprocess": "#D97706",
    "carry": "#2563EB",
    "postprocess": "#7C3AED",
    "sum": "#6D28D9",
    "output": "#111827",
    "white": "#FFFFFF",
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
    """A paired (G,P) signal at a bit/prefix position."""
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
    """Place bits from MSB on the left to LSB on the right."""
    return (n - 1 - bit_index) * PITCH


def topology_level_count(kind: str, n: int) -> int:
    k = int(math.log2(n))
    if kind in ("kogge_stone", "ladner_fischer"):
        return k
    if kind == "brent_kung":
        return 2 * k - 1
    raise ValueError(f"Unknown adder topology: {kind}")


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
        for j, (i, low_i) in enumerate(merge_pairs):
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
            add_level(level, pairs, "ks", f"L{level + 1}  ·  d={distance}")

    elif kind == "ladner_fischer":
        # Reproduces the supplied grouped-fanout reference: at each stage,
        # every bit in the upper half of a 2^(level+1)-bit group combines with
        # the prefix at the end of that group's lower half.
        for level in range(k):
            half = 1 << level
            group = 2 * half
            pairs: List[Tuple[int, int]] = []
            for base in range(0, n, group):
                middle = base + half - 1
                for i in range(middle + 1, base + group):
                    pairs.append((i, middle))
            add_level(level, pairs, "lf", f"L{level + 1}  ·  group={group}")

    elif kind == "brent_kung":
        level = 0
        # Up-sweep: reduce adjacent groups to larger group prefixes.
        for stage in range(k):
            distance = 1 << stage
            stride = 2 * distance
            pairs = [(i, i - distance) for i in range(stride - 1, n, stride)]
            add_level(level, pairs, "up", f"UP {stage + 1}  ·  d={distance}")
            level += 1
        # Down-sweep: distribute the available prefixes to the remaining bits.
        for stage in range(k - 2, -1, -1):
            distance = 1 << stage
            stride = 2 * distance
            pairs = [(i, i - distance) for i in range(3 * distance - 1, n, stride)]
            add_level(level, pairs, "down", f"DOWN  ·  d={distance}")
            level += 1

    else:
        raise ValueError(f"Unknown adder topology: {kind}")

    if len(cells_by_level) != levels:
        raise RuntimeError(
            f"Internal topology error: expected {levels} levels, got {len(cells_by_level)}"
        )

    return PrefixNetwork(cells_by_level, state, level_labels, phases)


def expected_cell_count(kind: str, n: int) -> int:
    k = int(math.log2(n))
    if kind == "kogge_stone":
        return n * k - n + 1
    if kind == "ladner_fischer":
        return (n // 2) * k
    if kind == "brent_kung":
        return 2 * n - k - 2
    raise ValueError(kind)


# ---------------------------------------------------------------------------
# Drawing helpers
# ---------------------------------------------------------------------------
def add_stage_heading(ax, x_center: float, y: float, number: str, title: str,
                      subtitle: str, color: str, x_left: float) -> None:
    badge = Circle((x_left + 0.18, y), 0.17, facecolor=color,
                   edgecolor="none", zorder=8)
    ax.add_patch(badge)
    ax.text(x_left + 0.18, y, number, color="white", ha="center", va="center",
            fontsize=8.5, fontweight="bold", zorder=9)
    ax.text(x_left + 0.45, y - 0.03, title.upper(), color=color,
            ha="left", va="center", fontsize=9.2, fontweight="bold", zorder=8)
    ax.text(x_center, y + 0.23, subtitle, color="#475569", ha="center",
            va="center", fontsize=7.0, zorder=8)


def add_round_box(ax, center: Tuple[float, float], width: float, height: float,
                  face: str, edge: str, lw: float = 1.0, radius: float = 0.07,
                  alpha: float = 1.0, zorder: int = 4) -> None:
    x, y = center
    patch = FancyBboxPatch(
        (x - width / 2, y - height / 2), width, height,
        boxstyle=f"round,pad=0.015,rounding_size={radius}",
        facecolor=face, edgecolor=edge, linewidth=lw, alpha=alpha, zorder=zorder,
    )
    ax.add_patch(patch)


def signal_output_y(ref: SignalRef, node_half_height: float = 0.18) -> float:
    return ref.y + (0.08 if ref.is_input else node_half_height)


def draw_prefix_cell(ax, cell: PrefixCell, kind: str, node_w: float, node_h: float) -> None:
    if kind == "kogge_stone":
        patch = RegularPolygon(
            (cell.x, cell.y), numVertices=4, radius=node_w * 0.66,
            orientation=math.pi / 4, facecolor=cell.color,
            edgecolor="#FFFFFF", linewidth=0.95, zorder=5,
        )
        ax.add_patch(patch)
    elif kind == "ladner_fischer":
        patch = Circle(
            (cell.x, cell.y), radius=node_w * 0.43,
            facecolor=cell.color, edgecolor="#FFFFFF",
            linewidth=0.95, zorder=5,
        )
        ax.add_patch(patch)
    else:
        patch = FancyBboxPatch(
            (cell.x - node_w * 0.52, cell.y - node_h * 0.50),
            node_w * 1.04, node_h,
            boxstyle="round,pad=0.01,rounding_size=0.035",
            facecolor=cell.color, edgecolor="#FFFFFF",
            linewidth=0.95, zorder=5,
        )
        ax.add_patch(patch)
    ax.text(cell.x, cell.y, "PG", ha="center", va="center",
            color="white", fontsize=5.6, fontweight="bold", zorder=6)


def draw_input_and_preprocessing(ax, n: int, input_y: float, pg_y: float,
                                 source_y: float, card_w: float) -> None:
    input_h = 0.43
    pg_h = 0.48
    for i in range(n - 1, -1, -1):
        x = bit_x(i, n)
        # Input bit card (the A and B operands for this bit).
        add_round_box(ax, (x, input_y), card_w, input_h,
                      face="#F8FAFC", edge="#94A3B8", lw=0.9, radius=0.045)
        ax.text(x, input_y - 0.055, f"{i}", ha="center", va="center",
                color="#0F172A", fontsize=7.0, fontweight="bold", zorder=7)
        ax.text(x, input_y + 0.115, "A, B", ha="center", va="center",
                color="#64748B", fontsize=5.5, zorder=7)

        # Both input operands feed the propagate and generate functions.
        ax.plot([x, x], [input_y + input_h / 2, pg_y - pg_h / 2],
                color="#94A3B8", linewidth=0.85, alpha=0.85, zorder=1)

        # A split P/G card makes the preprocessing outputs explicit.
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

        # Pair output entering the carry network.
        ax.plot([x, x], [pg_y + pg_h / 2, source_y - 0.08],
                color="#64748B", linewidth=0.9, zorder=1)
        ax.add_patch(Circle((x, source_y), 0.075, facecolor="#334155",
                            edgecolor="white", linewidth=0.75, zorder=4))


def _target_port(cell: PrefixCell, edge_kind: str, node_w: float, node_h: float) -> Tuple[float, float]:
    """Return a distinct entry port for the high- and low-group inputs."""
    if edge_kind == "high":
        # The high-group signal enters near the upper-left edge of the cell.
        return cell.x - node_w * 0.16, cell.y - node_h * 0.50
    # The low-group signal enters from the right-hand side of the cell.
    return cell.x + node_w * 0.50, cell.y


def _assign_horizontal_tracks(edges: List[dict], clearance: float = 0.18) -> int:
    """Assign different horizontal lanes to edges with overlapping x-spans.

    This is interval-graph colouring using a greedy left-to-right sweep.  Any
    two wires whose horizontal spans overlap are placed on different tracks,
    which prevents long horizontal runs from being drawn on top of one another.
    """
    for edge in edges:
        sx = edge["source"].x
        tx = edge["target_port"][0]
        edge["xmin"] = min(sx, tx) - clearance
        edge["xmax"] = max(sx, tx) + clearance

    edges.sort(key=lambda item: (item["xmin"], -item["xmax"], item["cell"].bit_index))
    track_ends: List[float] = []
    for edge in edges:
        chosen = None
        for track, last_end in enumerate(track_ends):
            if last_end < edge["xmin"]:
                chosen = track
                break
        if chosen is None:
            chosen = len(track_ends)
            track_ends.append(edge["xmax"])
        else:
            track_ends[chosen] = edge["xmax"]
        edge["track"] = chosen
    return max(1, len(track_ends))


def draw_network(ax, kind: str, n: int, network: PrefixNetwork,
                 node_w: float, node_h: float, first_y: float,
                 right_label_x: float) -> None:
    """Draw angled long-range links with non-overlapping horizontal lanes.

    Same-column (high-group) links stay as short, slightly angled wires.  The
    longer low-group links leave their source diagonally, run horizontally on
    a lane assigned by interval overlap, and enter the destination diagonally.
    """
    y_last = first_y + (len(network.cells_by_level) - 1) * LEVEL_GAP

    for level, cells in enumerate(network.cells_by_level):
        y_level = first_y + level * LEVEL_GAP
        low_edges: List[dict] = []

        # The high-group input is in the destination bit column; these wires
        # do not compete for horizontal routing tracks.
        for cell in cells:
            high = cell.high_source
            start_high = (high.x, signal_output_y(high, node_h / 2))
            end_high = (cell.x - node_w * 0.16, cell.y - node_h * 0.50)
            ax.plot([start_high[0], end_high[0]],
                    [start_high[1], end_high[1]],
                    color=COLORS["wire"], linewidth=0.95, alpha=0.84,
                    solid_capstyle="round", zorder=2)

            low = cell.low_source
            target_port = _target_port(cell, "low", node_w, node_h)
            low_edges.append({
                "cell": cell,
                "source": low,
                "target_port": target_port,
            })

        track_count = _assign_horizontal_tracks(low_edges, clearance=0.13)
        source_floor = max(
            signal_output_y(edge["source"], node_h / 2) for edge in low_edges
        )
        target_ceiling = min(edge["target_port"][1] for edge in low_edges)
        lane_low = source_floor + 0.075
        lane_high = target_ceiling - 0.075
        if lane_high <= lane_low:
            raise RuntimeError(
                f"Not enough routing space at {kind} level {level + 1}; "
                "increase LEVEL_GAP."
            )

        for edge in low_edges:
            source = edge["source"]
            target = edge["target_port"]
            track = edge["track"]
            lane_y = lane_low + (track + 1) * (lane_high - lane_low) / (track_count + 1)
            track_fraction = 0.0 if track_count == 1 else track / (track_count - 1)
            offset = 0.12 + 0.08 * track_fraction
            direction = 1.0 if target[0] > source.x else -1.0

            start = (source.x, signal_output_y(source, node_h / 2))
            departure = (source.x + direction * offset, lane_y)
            arrival = (target[0] - direction * offset, lane_y)
            ax.plot(
                [start[0], departure[0], arrival[0], target[0]],
                [start[1], departure[1], arrival[1], target[1]],
                color=COLORS["wire"], linewidth=1.05, alpha=0.88,
                solid_capstyle="round", zorder=2,
            )

        # Draw cells on top of their wires.
        for cell in cells:
            draw_prefix_cell(ax, cell, kind, node_w, node_h)

        # Stage label to the right of the LSB column.
        phase_color = (
            TOPOLOGY_COLORS["brent_kung_up"][level % 5] if cell_phase(network, level) == "up" else
            TOPOLOGY_COLORS["brent_kung_down"][level % 5] if cell_phase(network, level) == "down" else
            TOPOLOGY_COLORS[kind][level % len(TOPOLOGY_COLORS[kind])]
        )
        ax.text(right_label_x, y_level, network.level_labels[level],
                color=phase_color, fontsize=6.3, ha="left", va="center",
                fontweight="bold", zorder=7)


def cell_phase(network: PrefixNetwork, level: int) -> str:
    return network.phases[level]


def draw_carry_outputs(ax, n: int, network: PrefixNetwork, carry_out_y: float,
                       node_h: float, x_max: float) -> None:
    """Show each final prefix generate as C_(i+1), plus C0=0."""
    chip_w = min(0.57, PITCH * 0.66)
    chip_h = 0.29
    for i in range(n):
        x = bit_x(i, n)
        source = network.final_state[i]
        start = (source.x, signal_output_y(source, node_h / 2))
        end = (x, carry_out_y - chip_h / 2)
        ax.add_patch(FancyArrowPatch(
            start, end, arrowstyle="-|>", mutation_scale=5.5,
            linewidth=0.9, color="#0E7490", alpha=0.78, zorder=2,
        ))
        label = "Cout" if i == n - 1 else f"C{i + 1}"
        add_round_box(ax, (x, carry_out_y), chip_w, chip_h,
                      face="#E0F2FE", edge="#0284C7", lw=0.9,
                      radius=0.05, zorder=5)
        ax.text(x, carry_out_y, label, ha="center", va="center",
                color="#075985", fontsize=5.7, fontweight="bold", zorder=7)

    # The least-significant sum bit has a constant-zero carry-in.
    c0_x = x_max + 0.62
    add_round_box(ax, (c0_x, carry_out_y), 0.58, chip_h,
                  face="#E0F2FE", edge="#0284C7", lw=0.9,
                  radius=0.05, zorder=5)
    ax.text(c0_x, carry_out_y, "C0 = 0", ha="center", va="center",
            color="#075985", fontsize=5.4, fontweight="bold", zorder=7)


def draw_postprocessing(ax, n: int, xor_y: float, output_y: float) -> None:
    """Draw the final P_i XOR C_i operation and sum outputs."""
    xor_r = 0.16
    input_y = xor_y - 0.48
    input_w = min(0.36, PITCH * 0.40)
    sum_w = min(0.62, PITCH * 0.72)

    for i in range(n):
        x = bit_x(i, n)
        p_x = x - 0.235
        c_x = x + 0.235

        # P_i and C_i are the two operands of the final XOR.
        add_round_box(ax, (p_x, input_y), input_w, 0.25,
                      face="#DBEAFE", edge="#2563EB", lw=0.85,
                      radius=0.045, zorder=5)
        ax.text(p_x, input_y, f"P{i}", ha="center", va="center",
                color="#1D4ED8", fontsize=5.1, fontweight="bold", zorder=7)

        add_round_box(ax, (c_x, input_y), input_w, 0.25,
                      face="#CCFBF1", edge="#0F9D78", lw=0.85,
                      radius=0.045, zorder=5)
        ax.text(c_x, input_y, f"C{i}", ha="center", va="center",
                color="#047857", fontsize=5.1, fontweight="bold", zorder=7)

        # Short arrows into the XOR gate.
        ax.add_patch(FancyArrowPatch(
            (p_x + input_w / 2, input_y + 0.09),
            (x - xor_r * 0.60, xor_y - 0.02),
            arrowstyle="-|>", mutation_scale=5.2, linewidth=0.8,
            color="#2563EB", zorder=3,
        ))
        ax.add_patch(FancyArrowPatch(
            (c_x - input_w / 2, input_y + 0.09),
            (x + xor_r * 0.60, xor_y - 0.02),
            arrowstyle="-|>", mutation_scale=5.2, linewidth=0.8,
            color="#0F9D78", zorder=3,
        ))

        ax.add_patch(Circle((x, xor_y), xor_r, facecolor="#F3E8FF",
                            edgecolor=COLORS["postprocess"], linewidth=1.15, zorder=5))
        ax.text(x, xor_y, "⊕", ha="center", va="center", fontsize=10.5,
                color=COLORS["postprocess"], fontweight="bold", zorder=6)
        ax.add_patch(FancyArrowPatch(
            (x, xor_y + xor_r), (x, output_y - 0.18),
            arrowstyle="-|>", mutation_scale=6.0, linewidth=0.9,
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
        ("#64748B", "PG: prefix cell"),
    ]
    # Centered compact legend.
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
    x_right = x_max + 1.85
    x_center = x_max / 2

    title_y = 0.23
    subtitle_y = 0.53
    pre_heading_y = 0.96
    input_y = 1.67
    pg_y = 2.46
    source_y = 3.62
    carry_heading_y = 3.05
    first_network_y = 4.95
    last_network_y = first_network_y + (levels - 1) * LEVEL_GAP
    carry_out_y = last_network_y + 0.62
    post_heading_y = carry_out_y + 0.63
    xor_y = post_heading_y + 1.18
    output_y = post_heading_y + 1.90
    footer_y = post_heading_y + 2.58
    fig_h = footer_y + 0.55
    fig_w = max(10.0, x_right - x_left + 0.4)

    node_w = min(0.51, PITCH * 0.60)
    node_h = 0.34
    card_w = min(0.68, PITCH * 0.80)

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
    ax.set_ylim(fig_h, 0.0)  # coordinates grow downward, like the supplied diagrams
    ax.axis("off")

    # Main title and bit-order subtitle.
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
    draw_carry_outputs(ax, n, network, carry_out_y, node_h, x_max)
    draw_postprocessing(ax, n, xor_y, output_y)

    draw_legend(ax, x_center, footer_y)
    ax.text(x_center, footer_y + 0.27,
            f"Carry levels: {levels}     •     Prefix cells: {total_cells}",
            ha="center", va="center", fontsize=6.5, color="#64748B")

    outdir.mkdir(parents=True, exist_ok=True)
    filename = f"{kind}_n{n}.png"
    path = outdir / filename
    fig.savefig(path, format="png", dpi=dpi, transparent=True,
                bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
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

# python3 draw_prefix_adders_images_gpt.py --n 8 16 32 --adder all --dpi 220