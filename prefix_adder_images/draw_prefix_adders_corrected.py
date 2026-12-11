#!/usr/bin/env python3
"""Draw transparent PNG diagrams of parallel-prefix adders.

Supported structures
--------------------
* Kogge-Stone: dense radix-2 prefix network (log2(n) levels).
* Ladner-Fischer (minimum-depth form, i.e. the Sklansky / grouped-fanout
  network): every bit in the upper half of a group combines with the prefix
  at the end of the group's lower half.
* Brent-Kung: an up-sweep reduction tree followed by a down-sweep tree.

Three functional sections are drawn:
  1. Pre-processing:  p_i = A_i XOR B_i, g_i = A_i AND B_i
  2. Carry generation: (G_H, P_H) o (G_L, P_L)
  3. Post-processing:  S_i = p_i XOR C_i,   C_i = G_{i-1:0}

Wire routing (new)
------------------
Every signal leaves its node on a vertical "trunk".  Where it is needed as
the *low* operand of other cells, a branch splits off the trunk with a 45-degree
chamfer, runs on its own horizontal "track" inside the channel between two
levels, and then drops to every target cell with another 45-degree chamfer.
Buses whose horizontal spans would overlap are put on different tracks, so no
two wires lie on top of each other (wires may still cross).

Self-check
----------
Before drawing, each network is simulated on random operands and compared with
A + B, so a wrong topology raises an error instead of producing a wrong figure.

Examples
--------
    python3 draw_prefix_adders_corrected.py
    python3 draw_prefix_adders_corrected.py --n 8 16 32 --adder all
    python3 draw_prefix_adders_corrected.py --n 16 --adder kogge_stone brent_kung
    python3 draw_prefix_adders_corrected.py --outdir figures --dpi 250

Requirements: matplotlib.
"""

from __future__ import annotations

import argparse
import math
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, RegularPolygon


# ---------------------------------------------------------------------------
# Visual theme / geometry
# ---------------------------------------------------------------------------
PITCH = 0.88          # horizontal distance between bit columns
CHAMFER = 0.11        # size of the 45-degree corner cuts on routed wires
PORT_DX = 0.11        # low operand enters a cell this far right of its centre
TRACK_GAP = 0.075     # vertical distance between parallel horizontal buses
SPAN_MARGIN = 0.18    # minimum x-gap between two buses sharing a track
SOURCE_HALF = 0.035   # half height of the small input pin bar
SCALE = 0.8           # inches per drawing unit

COLORS = {
    "ink": "#1E293B",
    "wire": "#64748B",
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
    """A (G,P) pair living at a bit column. level == -1 means pre-processing."""
    bit_index: int
    level: int
    interval_low: int
    interval_high: int

    @property
    def key(self) -> Tuple[int, int]:
        return (self.bit_index, self.level)


@dataclass
class PrefixCell:
    bit_index: int
    level: int
    phase: str
    high_source: SignalRef
    low_source: SignalRef
    interval_low: int
    interval_high: int
    color: str

    def as_signal(self) -> SignalRef:
        return SignalRef(self.bit_index, self.level,
                         self.interval_low, self.interval_high)


@dataclass
class PrefixNetwork:
    cells_by_level: List[List[PrefixCell]]
    final_state: List[SignalRef]
    level_labels: List[str]
    phases: List[str]


@dataclass
class Bus:
    """All cells of one level that take the same signal as low operand."""
    source: SignalRef
    level: int
    targets: List[PrefixCell]
    track: int = 0


def bit_x(bit_index: int, n: int) -> float:
    """MSB on the left, LSB on the right."""
    return (n - 1 - bit_index) * PITCH


def topology_level_count(kind: str, n: int) -> int:
    k = int(math.log2(n))
    if kind in ("kogge_stone", "ladner_fischer"):
        return k
    if kind == "brent_kung":
        return 2 * k - 1
    raise ValueError(f"Unknown adder topology: {kind}")


def expected_cell_count(kind: str, n: int) -> int:
    k = int(math.log2(n))
    if kind == "kogge_stone":
        return n * k - n + 1
    if kind == "ladner_fischer":
        return (n // 2) * k
    if kind == "brent_kung":
        return 2 * n - k - 2
    raise ValueError(kind)


def make_prefix_network(kind: str, n: int) -> PrefixNetwork:
    state = [SignalRef(i, -1, i, i) for i in range(n)]
    cells_by_level: List[List[PrefixCell]] = []
    level_labels: List[str] = []
    phases: List[str] = []

    def add_level(level: int, merge_pairs: Sequence[Tuple[int, int]],
                  phase: str, label: str) -> None:
        nonlocal state
        palette = (
            TOPOLOGY_COLORS["brent_kung_up"] if phase == "up" else
            TOPOLOGY_COLORS["brent_kung_down"] if phase == "down" else
            TOPOLOGY_COLORS[kind]
        )
        updated = state[:]
        cells: List[PrefixCell] = []
        for (i, low_i) in merge_pairs:
            high_ref, low_ref = state[i], state[low_i]
            cell = PrefixCell(
                bit_index=i, level=level, phase=phase,
                high_source=high_ref, low_source=low_ref,
                interval_low=min(high_ref.interval_low, low_ref.interval_low),
                interval_high=max(high_ref.interval_high, low_ref.interval_high),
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
            d = 1 << level
            add_level(level, [(i, i - d) for i in range(d, n)],
                      "ks", f"L{level + 1}  ·  d={d}")

    elif kind == "ladner_fischer":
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
        for stage in range(k):
            d = 1 << stage
            stride = 2 * d
            add_level(level, [(i, i - d) for i in range(stride - 1, n, stride)],
                      "up", f"UP {stage + 1}  ·  d={d}")
            level += 1
        for stage in range(k - 2, -1, -1):
            d = 1 << stage
            stride = 2 * d
            add_level(level, [(i, i - d) for i in range(3 * d - 1, n, stride)],
                      "down", f"DOWN  ·  d={d}")
            level += 1
    else:
        raise ValueError(f"Unknown adder topology: {kind}")

    if len(cells_by_level) != topology_level_count(kind, n):
        raise RuntimeError("Internal topology error: wrong number of levels")
    return PrefixNetwork(cells_by_level, state, level_labels, phases)


def verify_network(kind: str, n: int, network: PrefixNetwork, trials: int = 300) -> None:
    """Structural + functional check of the generated prefix network."""
    total = sum(len(r) for r in network.cells_by_level)
    if total != expected_cell_count(kind, n):
        raise RuntimeError(f"{kind}-{n}: {total} cells, expected {expected_cell_count(kind, n)}")

    for row in network.cells_by_level:
        for c in row:
            if c.high_source.interval_low != c.low_source.interval_high + 1:
                raise RuntimeError(f"{kind}-{n}: non-contiguous merge at bit {c.bit_index}, level {c.level}")
    for i, s in enumerate(network.final_state):
        if (s.interval_low, s.interval_high) != (0, i):
            raise RuntimeError(f"{kind}-{n}: bit {i} ends with prefix {s.interval_low}:{s.interval_high}")

    rng = random.Random(2024)
    mask = (1 << n) - 1
    cases = [(mask, 1), (mask, mask), (0, 0), (0x5555 & mask, 0xAAAA & mask)]
    cases += [(rng.getrandbits(n), rng.getrandbits(n)) for _ in range(trials)]
    for a, b in cases:
        p = [((a >> i) ^ (b >> i)) & 1 for i in range(n)]
        g = [((a >> i) & (b >> i)) & 1 for i in range(n)]
        st = [(g[i], p[i]) for i in range(n)]
        for row in network.cells_by_level:
            new = st[:]
            for c in row:
                gh, ph = st[c.high_source.bit_index]
                gl, pl = st[c.low_source.bit_index]
                new[c.bit_index] = (gh | (ph & gl), ph & pl)
            st = new
        carries = [0] + [st[i][0] for i in range(n)]          # C0 .. Cn
        s = sum((p[i] ^ carries[i]) << i for i in range(n)) | (carries[n] << n)
        if s != a + b:
            raise RuntimeError(f"{kind}-{n}: functional mismatch for {a} + {b}")


# ---------------------------------------------------------------------------
# Routing: group fan-out into buses, assign tracks, derive vertical layout
# ---------------------------------------------------------------------------
def bus_span(bus: Bus, n: int) -> Tuple[float, float]:
    right = bit_x(bus.source.bit_index, n)
    left = min(bit_x(t.bit_index, n) for t in bus.targets) + PORT_DX
    return left, right


def assign_tracks(buses: List[Bus], n: int) -> int:
    ends: List[float] = []
    for b in sorted(buses, key=lambda b: bus_span(b, n)[0]):
        left, right = bus_span(b, n)
        for t, end in enumerate(ends):
            if end + SPAN_MARGIN < left:
                ends[t] = right
                b.track = t
                break
        else:
            ends.append(right)
            b.track = len(ends) - 1
    return len(ends)


def build_buses(network: PrefixNetwork, n: int) -> List[List[Bus]]:
    per_level: List[List[Bus]] = []
    for level, cells in enumerate(network.cells_by_level):
        groups: Dict[Tuple[int, int], Bus] = {}
        for cell in cells:
            groups.setdefault(cell.low_source.key,
                              Bus(cell.low_source, level, [])).targets.append(cell)
        buses = list(groups.values())
        for b in buses:
            b.targets.sort(key=lambda c: c.bit_index)
        assign_tracks(buses, n)
        per_level.append(buses)
    return per_level


def cell_half_height(kind: str, node_w: float, node_h: float) -> float:
    if kind == "kogge_stone":                 # square drawn via RegularPolygon
        return node_w * 0.66 * math.cos(math.pi / 4)
    if kind == "ladner_fischer":
        return node_w * 0.43
    return node_h * 0.50


def layout_levels(buses_per_level: List[List[Bus]], source_y: float,
                  half: float) -> Tuple[List[float], List[float]]:
    """Return (y of each level's cells, y of each level's first track)."""
    level_y, track0 = [], []
    prev_y, prev_half = source_y, SOURCE_HALF
    for buses in buses_per_level:
        tracks = max(b.track for b in buses) + 1
        t0 = prev_y + prev_half + 0.07 + CHAMFER
        y = t0 + (tracks - 1) * TRACK_GAP + CHAMFER + 0.07 + half
        level_y.append(y)
        track0.append(t0)
        prev_y, prev_half = y, half
    return level_y, track0


# ---------------------------------------------------------------------------
# Drawing helpers
# ---------------------------------------------------------------------------
def add_stage_heading(ax, y: float, number: str, title: str, subtitle: str,
                      color: str, x_left: float) -> None:
    ax.add_patch(Circle((x_left + 0.18, y), 0.17, facecolor=color,
                        edgecolor="none", zorder=8))
    ax.text(x_left + 0.18, y, number, color="white", ha="center", va="center",
            fontsize=8.5, fontweight="bold", zorder=9)
    ax.text(x_left + 0.45, y - 0.03, title.upper(), color=color, ha="left",
            va="center", fontsize=9.2, fontweight="bold", zorder=8)
    ax.text(x_left + 0.45, y + 0.28, subtitle, color="#475569", ha="left",
            va="center", fontsize=7.0, zorder=8)


def add_round_box(ax, center: Tuple[float, float], width: float, height: float,
                  face: str, edge: str, lw: float = 1.0, radius: float = 0.07,
                  zorder: int = 4) -> None:
    x, y = center
    ax.add_patch(FancyBboxPatch(
        (x - width / 2, y - height / 2), width, height,
        boxstyle=f"round,pad=0.015,rounding_size={radius}",
        facecolor=face, edgecolor=edge, linewidth=lw, zorder=zorder))


def polyline(ax, pts: Sequence[Tuple[float, float]], color: str,
             lw: float = 1.05, zorder: float = 2.5) -> None:
    ax.plot([p[0] for p in pts], [p[1] for p in pts], color=color,
            linewidth=lw, zorder=zorder,
            solid_joinstyle="round", solid_capstyle="round")


def junction(ax, x: float, y: float, color: str) -> None:
    ax.add_patch(Circle((x, y), 0.034, facecolor=color, edgecolor="white",
                        linewidth=0.5, zorder=4))


def draw_prefix_cell(ax, cell: PrefixCell, kind: str, x: float, y: float,
                     node_w: float, node_h: float) -> None:
    if kind == "kogge_stone":
        patch = RegularPolygon((x, y), numVertices=4, radius=node_w * 0.66,
                               orientation=math.pi / 4, facecolor=cell.color,
                               edgecolor="#FFFFFF", linewidth=0.95, zorder=5)
    elif kind == "ladner_fischer":
        patch = Circle((x, y), radius=node_w * 0.43, facecolor=cell.color,
                       edgecolor="#FFFFFF", linewidth=0.95, zorder=5)
    else:
        patch = FancyBboxPatch(
            (x - node_w * 0.52, y - node_h * 0.50), node_w * 1.04, node_h,
            boxstyle="round,pad=0.01,rounding_size=0.035",
            facecolor=cell.color, edgecolor="#FFFFFF", linewidth=0.95, zorder=5)
    ax.add_patch(patch)
    ax.text(x, y, "PG", ha="center", va="center", color="white",
            fontsize=5.6, fontweight="bold", zorder=6)


def draw_input_and_preprocessing(ax, n: int, input_y: float, pg_y: float,
                                 source_y: float, card_w: float) -> None:
    input_h, pg_h = 0.43, 0.48
    for i in range(n - 1, -1, -1):
        x = bit_x(i, n)
        add_round_box(ax, (x, input_y), card_w, input_h, face="#F8FAFC",
                      edge="#94A3B8", lw=0.9, radius=0.045)
        ax.text(x, input_y - 0.055, f"{i}", ha="center", va="center",
                color="#0F172A", fontsize=7.0, fontweight="bold", zorder=7)
        ax.text(x, input_y + 0.115, "A, B", ha="center", va="center",
                color="#64748B", fontsize=5.5, zorder=7)
        ax.plot([x, x], [input_y + input_h / 2, pg_y - pg_h / 2],
                color="#94A3B8", linewidth=0.85, alpha=0.85, zorder=1)

        add_round_box(ax, (x, pg_y), card_w * 1.05, pg_h, face="#FFFFFF",
                      edge="#D97706", lw=1.0, radius=0.05)
        inner_w, inner_h = card_w * 0.48, pg_h * 0.68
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

        # (G,P) pair enters the carry network through a small pin bar.
        ax.plot([x, x], [pg_y + pg_h / 2, source_y - SOURCE_HALF],
                color="#64748B", linewidth=0.9, zorder=1)
        add_round_box(ax, (x, source_y), 0.30, 2 * SOURCE_HALF, face="#334155",
                      edge="white", lw=0.5, radius=0.02, zorder=4)


def draw_network(ax, kind: str, n: int, network: PrefixNetwork,
                 buses_per_level: List[List[Bus]], level_y: List[float],
                 track0: List[float], source_y: float, node_w: float,
                 node_h: float, right_label_x: float, final_end_y: float) -> None:
    c = CHAMFER

    def sig_y(sig: SignalRef) -> float:
        return source_y if sig.level < 0 else level_y[sig.level]

    # --- how far down must each signal's vertical trunk run? -------------
    last_use: Dict[Tuple[int, int], float] = {}

    def use(key: Tuple[int, int], y: float) -> None:
        last_use[key] = max(last_use.get(key, -1e9), y)

    for cells in network.cells_by_level:
        for cell in cells:
            use(cell.high_source.key, level_y[cell.level])
    for level, buses in enumerate(buses_per_level):
        for b in buses:
            use(b.source.key, track0[level] + b.track * TRACK_GAP - c)
    for s in network.final_state:
        use(s.key, final_end_y)

    final_keys = {s.key for s in network.final_state}
    for key, end_y in last_use.items():
        bit, level = key
        x = bit_x(bit, n)
        y0 = source_y if level < 0 else level_y[level]
        ax.plot([x, x], [y0, end_y], color=COLORS["wire"], linewidth=1.05,
                zorder=2, solid_capstyle="butt")
        if key in final_keys and abs(end_y - final_end_y) < 1e-9:
            ax.add_patch(FancyArrowPatch(
                (x, final_end_y - 0.28), (x, final_end_y), arrowstyle="-|>",
                mutation_scale=6.0, linewidth=1.0, color="#0E7490", zorder=3))

    # --- horizontal buses with 45-degree fork / branch corners -----------
    for level, buses in enumerate(buses_per_level):
        for b in buses:
            yb = track0[level] + b.track * TRACK_GAP
            xs = bit_x(b.source.bit_index, n)
            color = b.targets[0].color
            branch_x = [bit_x(t.bit_index, n) + PORT_DX for t in b.targets]
            x_end = min(branch_x) + c

            polyline(ax, [(xs, yb - c), (xs - c, yb), (x_end, yb)], color)
            if last_use[b.source.key] > yb - c + 1e-9:     # trunk continues
                junction(ax, xs, yb - c, color)

            for t, xb in zip(b.targets, branch_x):
                polyline(ax, [(xb + c, yb), (xb, yb + c), (xb, level_y[level])], color)
                if xb + c > x_end + 1e-9:                    # bus continues left
                    junction(ax, xb + c, yb, color)

    # --- cells on top of the wires, level labels at the right ------------
    for level, cells in enumerate(network.cells_by_level):
        for cell in cells:
            draw_prefix_cell(ax, cell, kind, bit_x(cell.bit_index, n),
                             level_y[level], node_w, node_h)
        phase = network.phases[level]
        label_color = (
            TOPOLOGY_COLORS["brent_kung_up"][level % 5] if phase == "up" else
            TOPOLOGY_COLORS["brent_kung_down"][level % 5] if phase == "down" else
            TOPOLOGY_COLORS[kind][level % len(TOPOLOGY_COLORS[kind])]
        )
        ax.text(right_label_x, level_y[level], network.level_labels[level],
                color=label_color, fontsize=6.3, ha="left", va="center",
                fontweight="bold", zorder=7)


def angled_arrow(ax, start: Tuple[float, float], end: Tuple[float, float],
                 color: str) -> None:
    """vertical stub -> 45-degree run -> vertical stub with arrow head."""
    (x0, y0), (x1, y1) = start, end
    run = abs(x1 - x0)
    stub = (y1 - y0 - run) / 2
    if stub < 0.08:
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=5.5,
                                     linewidth=0.9, color=color, zorder=3))
        return
    polyline(ax, [(x0, y0), (x0, y0 + stub), (x1, y0 + stub + run), (x1, y1 - 0.12)],
             color, lw=0.9, zorder=3)
    ax.add_patch(FancyArrowPatch((x1, y1 - 0.14), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=5.5, linewidth=0.9, color=color, zorder=3))


def draw_carry_outputs(ax, n: int, carry_out_y: float, x_max: float,
                       xor_input_y: float) -> None:
    """Chip above column i shows C_(i+1); it is wired to the XOR of bit i+1."""
    chip_w, chip_h = min(0.57, PITCH * 0.66), 0.29
    target_y = xor_input_y - 0.125
    for i in range(n):
        x = bit_x(i, n)
        label = "Cout" if i == n - 1 else f"C{i + 1}"
        add_round_box(ax, (x, carry_out_y), chip_w, chip_h, face="#E0F2FE",
                      edge="#0284C7", lw=0.9, radius=0.05, zorder=5)
        ax.text(x, carry_out_y, label, ha="center", va="center", color="#075985",
                fontsize=5.7, fontweight="bold", zorder=7)
        if i < n - 1:
            angled_arrow(ax, (x, carry_out_y + chip_h / 2),
                         (bit_x(i + 1, n) + 0.235, target_y), "#0E7490")

    c0_x = x_max + 0.62
    add_round_box(ax, (c0_x, carry_out_y), 0.58, chip_h, face="#E0F2FE",
                  edge="#0284C7", lw=0.9, radius=0.05, zorder=5)
    ax.text(c0_x, carry_out_y, "C0 = 0", ha="center", va="center",
            color="#075985", fontsize=5.4, fontweight="bold", zorder=7)
    angled_arrow(ax, (c0_x, carry_out_y + chip_h / 2),
                 (bit_x(0, n) + 0.235, target_y), "#0E7490")


def draw_postprocessing(ax, n: int, xor_y: float, output_y: float) -> None:
    xor_r = 0.16
    input_y = xor_y - 0.48
    input_w = min(0.36, PITCH * 0.40)
    sum_w = min(0.62, PITCH * 0.72)
    for i in range(n):
        x = bit_x(i, n)
        p_x, c_x = x - 0.235, x + 0.235
        add_round_box(ax, (p_x, input_y), input_w, 0.25, face="#DBEAFE",
                      edge="#2563EB", lw=0.85, radius=0.045, zorder=5)
        ax.text(p_x, input_y, f"P{i}", ha="center", va="center", color="#1D4ED8",
                fontsize=5.1, fontweight="bold", zorder=7)
        add_round_box(ax, (c_x, input_y), input_w, 0.25, face="#CCFBF1",
                      edge="#0F9D78", lw=0.85, radius=0.045, zorder=5)
        ax.text(c_x, input_y, f"C{i}", ha="center", va="center", color="#047857",
                fontsize=5.1, fontweight="bold", zorder=7)
        ax.add_patch(FancyArrowPatch((p_x + input_w / 2, input_y + 0.09),
                                     (x - xor_r * 0.60, xor_y - 0.02),
                                     arrowstyle="-|>", mutation_scale=5.2,
                                     linewidth=0.8, color="#2563EB", zorder=3))
        ax.add_patch(FancyArrowPatch((c_x - input_w / 2, input_y + 0.09),
                                     (x + xor_r * 0.60, xor_y - 0.02),
                                     arrowstyle="-|>", mutation_scale=5.2,
                                     linewidth=0.8, color="#0F9D78", zorder=3))
        ax.add_patch(Circle((x, xor_y), xor_r, facecolor="#F3E8FF",
                            edgecolor=COLORS["postprocess"], linewidth=1.15, zorder=5))
        ax.text(x, xor_y, "⊕", ha="center", va="center", fontsize=10.5,
                color=COLORS["postprocess"], fontweight="bold", zorder=6)
        ax.add_patch(FancyArrowPatch((x, xor_y + xor_r), (x, output_y - 0.18),
                                     arrowstyle="-|>", mutation_scale=6.0,
                                     linewidth=0.9, color=COLORS["postprocess"], zorder=3))
        add_round_box(ax, (x, output_y), sum_w, 0.34, face="#F5F3FF",
                      edge="#8B5CF6", lw=1.0, radius=0.05, zorder=5)
        ax.text(x, output_y, f"S{i}", ha="center", va="center", color="#5B21B6",
                fontsize=6.2, fontweight="bold", zorder=7)


def draw_legend(ax, x_center: float, y: float) -> None:
    items = [(COLORS["propagate"], "P: propagate"),
             (COLORS["generate"], "G: generate"),
             ("#64748B", "PG: prefix cell"),
             ("#334155", "● : fan-out tap")]
    total_w = 6.6
    start_x = x_center - total_w / 2
    for j, (color, label) in enumerate(items[:3]):
        x = start_x + j * 1.65
        ax.add_patch(Circle((x, y), 0.055, facecolor=color, edgecolor="none", zorder=6))
        ax.text(x + 0.12, y, label, fontsize=6.0, color="#475569",
                ha="left", va="center", zorder=6)
    x = start_x + 3 * 1.65
    junction(ax, x, y, "#334155")
    ax.text(x + 0.12, y, "fan-out tap", fontsize=6.0, color="#475569",
            ha="left", va="center", zorder=6)


def render_adder(kind: str, n: int, outdir: Path, dpi: int = 220) -> Path:
    if n not in (8, 16, 32):
        raise ValueError("Supported bit-widths are 8, 16, and 32.")

    network = make_prefix_network(kind, n)
    verify_network(kind, n, network)
    buses_per_level = build_buses(network, n)
    levels = len(network.cells_by_level)
    total_cells = sum(len(r) for r in network.cells_by_level)

    node_w = min(0.51, PITCH * 0.60)
    node_h = 0.34
    card_w = min(0.68, PITCH * 0.80)
    half = cell_half_height(kind, node_w, node_h)

    x_max = (n - 1) * PITCH
    x_left = -4.4
    x_right_label = x_max + 0.55
    x_right = x_max + 1.85
    x_center = x_max / 2

    title_y, subtitle_y = 0.23, 0.53
    input_y, pg_y, source_y = 1.20, 1.99, 2.61
    level_y, track0 = layout_levels(buses_per_level, source_y, half)
    carry_out_y = level_y[-1] + half + 0.62
    chip_top = carry_out_y - 0.145
    xor_input_y = carry_out_y + 1.42
    xor_y = xor_input_y + 0.48
    output_y = xor_y + 0.72
    footer_y = output_y + 0.68
    fig_h = footer_y + 0.55

    fig = plt.figure(figsize=((x_right - x_left) * SCALE, fig_h * SCALE), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    fig.patch.set_alpha(0.0)
    ax.set_facecolor("none")
    ax.set_xlim(x_left, x_right)
    ax.set_ylim(fig_h, 0.0)
    ax.axis("off")

    ax.text(x_center, title_y, DISPLAY_NAMES[kind], ha="center", va="center",
            fontsize=15 if n <= 16 else 17, fontweight="bold", color=COLORS["ink"])
    ax.text(x_center, subtitle_y, f"{n}-bit implementation   •   bit order: MSB → LSB",
            ha="center", va="center", fontsize=7.5, color="#64748B")

    add_stage_heading(ax, input_y, "1", "Pre-processing stage",
                      "pᵢ = Aᵢ ⊕ Bᵢ     •     gᵢ = Aᵢ · Bᵢ",
                      COLORS["preprocess"], x_left)
    draw_input_and_preprocessing(ax, n, input_y, pg_y, source_y, card_w)

    add_stage_heading(ax, source_y + 0.55, "2", "Carry-generation stage",
                      "(Gᴴ, Pᴴ) ∘ (Gᴸ, Pᴸ) = (Gᴴ ∨ PᴴGᴸ,  PᴴPᴸ)",
                      COLORS["carry"], x_left)
    draw_network(ax, kind, n, network, buses_per_level, level_y, track0,
                 source_y, node_w, node_h, x_right_label, chip_top)

    add_stage_heading(ax, carry_out_y + 0.45, "3", "Final / post-processing stage",
                      "Cᵢ = Gᵢ₋₁:₀     •     Sᵢ = pᵢ ⊕ Cᵢ",
                      COLORS["postprocess"], x_left)
    draw_carry_outputs(ax, n, carry_out_y, x_max, xor_input_y)
    draw_postprocessing(ax, n, xor_y, output_y)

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


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate colorful, transparent PNG diagrams of prefix adders.")
    parser.add_argument("--n", nargs="+", type=int, choices=(8, 16, 32),
                        default=(8, 16, 32),
                        help="Bit widths to generate (default: 8 16 32).")
    parser.add_argument("--adder", nargs="+",
                        choices=("all", "kogge_stone", "ladner_fischer", "brent_kung"),
                        default=("all",), help="Topologies to generate (default: all).")
    parser.add_argument("--outdir", type=Path, default=Path("prefix_adder_png"),
                        help="Output directory (default: ./prefix_adder_png).")
    parser.add_argument("--dpi", type=int, default=220,
                        help="PNG resolution in dots per inch (default: 220).")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.dpi < 72 or args.dpi > 600:
        raise SystemExit("--dpi must be between 72 and 600.")
    topologies = (["kogge_stone", "ladner_fischer", "brent_kung"]
                  if "all" in args.adder else args.adder)
    generated: List[Path] = []
    for kind in topologies:
        for n in args.n:
            path = render_adder(kind, n, args.outdir, dpi=args.dpi)
            generated.append(path)
            print(f"Created {path}  (levels={topology_level_count(kind, n)}, "
                  f"cells={expected_cell_count(kind, n)}, functional check OK)")
    print(f"\nGenerated {len(generated)} transparent PNG file(s) in: {args.outdir.resolve()}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError) as exc:
        raise SystemExit(f"Error: {exc}")
