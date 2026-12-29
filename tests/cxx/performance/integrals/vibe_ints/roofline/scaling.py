# Copyright 2026 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Strong scaling of every unique ERI block from eri_roof timings.

Usage: python scaling.py <results dir> <out prefix> <workload>...

Reads <results dir>/s_<workload>.txt: lines of eri_roof's vibeu, libintu
and libcintu output, each prefixed by its thread count; writes
<out prefix>.png and <out prefix>.md. See README.md.
"""
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402 (after selecting the backend)

LIBS = ["vibeu", "libintu", "libcintu"]
LABEL = {
    "vibeu": "vibe_ints (HGP)",
    "libintu": "libint 2.9.0",
    "libcintu": "libcint 6.2.1",
}
COLOR = {"vibeu": "#2ca02c", "libintu": "#d62728", "libcintu": "#ff7f0e"}
# Performance cores of this M3 Max; more threads use efficiency cores.
P_CORES = 12


def read(path):
    """Returns {lib: {threads: seconds}} from one s_<workload>.txt."""
    t = defaultdict(dict)
    for line in Path(path).read_text().splitlines():
        f = line.split()
        if len(f) == 6 and f[1] in LIBS:
            n = int(f[0])
            t[f[1]][n] = min(float(f[5]), t[f[1]].get(n, float("inf")))
    return t


def main(results, prefix, workloads):
    data = {w: read(Path(results) / f"s_{w}.txt") for w in workloads}
    fig, axes = plt.subplots(
        2, len(workloads), figsize=(5 * len(workloads), 8), squeeze=False
    )
    md = []
    for col, w in enumerate(workloads):
        top, bottom = axes[0][col], axes[1][col]
        for lib in LIBS:
            if lib not in data[w]:
                continue
            ns = sorted(data[w][lib])
            ts = [data[w][lib][n] for n in ns]
            t1 = data[w][lib][1]
            top.loglog(ns, ts, "o-", color=COLOR[lib], label=LABEL[lib])
            top.loglog(ns, [t1 / n for n in ns], ":", color=COLOR[lib])
            bottom.plot(
                ns,
                [t1 / (n * t) for n, t in zip(ns, ts)],
                "o-",
                color=COLOR[lib],
                label=LABEL[lib],
            )
        for ax in (top, bottom):
            ax.axvline(P_CORES, color="gray", lw=0.8, ls="--")
            ax.set_xlabel("threads")
            ax.grid(True, which="both", alpha=0.3)
        ns = sorted(data[w]["vibeu"])
        top.set_xticks(ns, [str(n) for n in ns])
        top.minorticks_off()
        top.set_title(f"{w}: every unique block")
        top.set_ylabel("wall time, s (dotted: ideal)")
        top.legend()
        bottom.set_xticks(ns, [str(n) for n in ns])
        bottom.set_ylim(0, 1.1)
        bottom.set_ylabel("parallel efficiency, T1 / (n Tn)")
        bottom.text(
            P_CORES, 0.05, " efficiency cores ->", color="gray", fontsize=8
        )

        md.append(f"## {w}\n")
        md.append(
            "| threads | "
            + " | ".join(f"{LABEL[lib]} (s)" for lib in LIBS)
            + " | vs libint | vs libcint |"
        )
        md.append("|" + "---|" * (len(LIBS) + 3))
        for n in ns:
            t = [data[w][lib].get(n, float("nan")) for lib in LIBS]
            md.append(
                f"| {n} | "
                + " | ".join(f"{x:.4g}" for x in t)
                + f" | {t[1] / t[0]:.2f}x | {t[2] / t[0]:.2f}x |"
            )
        md.append("")
    fig.tight_layout()
    fig.savefig(f"{prefix}.png", dpi=150)
    Path(f"{prefix}.md").write_text("\n".join(md))


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
