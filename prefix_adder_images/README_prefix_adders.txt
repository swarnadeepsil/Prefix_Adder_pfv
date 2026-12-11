Prefix Adder PNG Generator
==========================

Files
-----
- draw_prefix_adders.py: Python source code.
- prefix_adder_png/: nine transparent PNG diagrams for 8-, 16-, and 32-bit
  Kogge-Stone, Ladner-Fischer, and Brent-Kung prefix adders.

Requirements
------------
Python 3 and Matplotlib.

Install Matplotlib if needed:
    python3 -m pip install matplotlib

Run
---
Generate all nine diagrams:
    python3 draw_prefix_adders.py

Select bit widths and topologies:
    python3 draw_prefix_adders.py --n 8 16 32 --adder all
    python3 draw_prefix_adders.py --n 16 --adder kogge_stone brent_kung

Choose output folder and resolution:
    python3 draw_prefix_adders.py --outdir figures --dpi 250

Wire routing
------------
Long-range prefix connections are routed as three segments:
  1. an angled segment leaving the source node;
  2. a horizontal segment on a dedicated routing lane;
  3. an angled segment entering the destination node.

Connections with overlapping horizontal spans are assigned different lanes,
so their horizontal runs do not lie on top of each other. Same-column
high-group connections remain short, slightly angled links because they do
not need the long-range routing treatment.

Diagram organization
--------------------
Each diagram contains:
  1. Pre-processing: p_i = A_i XOR B_i and g_i = A_i AND B_i.
  2. Carry generation: the topology-specific prefix network.
  3. Final/post-processing: S_i = p_i XOR C_i.

All PNGs are saved with transparent backgrounds. The bit order is MSB to LSB
from left to right. The Ladner-Fischer generator follows the grouped
upper-half fanout pattern shown in the supplied reference image.
