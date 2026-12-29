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

"""Single-core ERI roofline from eri_roof timings and flopcount counts.

Usage: python roofline.py <results dir> <out prefix> <workload>...

Reads <results dir>/t_<workload>.txt (eri_roof, one thread) and
<results dir>/c_<workload>.txt (eri_roof under flopcount); writes
<out prefix>.png and <out prefix>.md. See README.md.
"""
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402 (after selecting the backend)

# In the order of eri_roof's lib_names, which numbers its regions.
LIBS = ["md", "hgp", "rys", "auto", "libint", "libcint", "hgpb", "autob"]
LABEL = {
    "md": "vibe MD",
    "hgp": "vibe HGP",
    "rys": "vibe Rys",
    "auto": "vibe automatic",
    "libint": "libint 2.9.0",
    "libcint": "libcint 6.2.1",
    "hgpb": "vibe HGP, batched",
    "autob": "vibe automatic, batched",
}
COLOR = {
    "md": "#1f77b4",
    "hgp": "#17becf",
    "rys": "#9467bd",
    "auto": "#2ca02c",
    "libint": "#d62728",
    "libcint": "#ff7f0e",
    "hgpb": "#8c564b",
    "autob": "#e377c2",
}
# Measured on this M3 Max, one P-core (ceilings.cpp).
CEIL = {
    "vector FMA peak": 63.6,
    "vector, no FMA": 31.7,
    "scalar FMA": 31.2,
    "scalar, no FMA": 15.6,
}
BW = {"L1": 181.5, "DRAM": 82.2}  # GB/s read, one core
GHZ = 3.95  # from the scalar FMA and vector mul ceilings (4 per cycle)
AM = "spdf"
RESULTS = Path(".")


def class_code(name):
    c = 0
    for ch in name:
        c = c * 4 + AM.index(ch)
    return c


def load_times(w):
    t = {}
    reps = 1
    for line in (RESULTS / f"t_{w}.txt").read_text().splitlines():
        if line.startswith("# basis"):
            reps = int(line.split("reps")[1])
        if line.startswith("#"):
            continue
        lib, cls, nq, nint, sec = line.split()
        t[lib, cls] = dict(
            quartets=int(nq), integrals=float(nint), seconds=float(sec)
        )
    return t, reps


def load_counts(w, reps):
    p = RESULTS / f"c_{w}.txt"
    if not p.exists():
        return None
    cnt = {}
    for line in p.read_text().splitlines():
        if line.startswith("# basis"):
            reps = int(line.split("reps")[1])
        f = line.split()
        if (
            len(f) < 9
            or f[0] != "FLOPCOUNT"
            or not f[1].isdigit()
            or f[1] == "0"
        ):
            continue
        rid = int(f[1]) - 1
        lib, code = LIBS[rid // 256], rid % 256
        cls = "".join(AM[(code >> s) & 3] for s in (6, 4, 2, 0))
        v = [int(x) for x in f[2:]]
        cnt[lib, cls] = dict(
            flops=v[0] / reps,
            sp=v[1] / reps,
            vec=v[2] / reps,
            scal=v[3] / reps,
            ins=v[4] / reps,
            ld=v[5] / reps,
            st=v[6] / reps,
            ldi=v[7] / reps,
            sti=v[8] / reps,
            br=v[9] / reps,
        )
    return cnt


def main():
    global RESULTS
    RESULTS = Path(sys.argv[1])
    out, workloads = sys.argv[2], sys.argv[3:]
    rows = []
    for w in workloads:
        t, reps = load_times(w)
        c = load_counts(w, reps)
        for (lib, cls), v in t.items():
            r = dict(workload=w, lib=lib, cls=cls, **v)
            if c and (lib, cls) in c:
                r.update(c[lib, cls])
            rows.append(r)
    have = all("flops" in r for r in rows)
    agg = defaultdict(lambda: defaultdict(float))
    for r in rows:
        a = agg[r["workload"], r["lib"]]
        for k in (
            "seconds",
            "integrals",
            "flops",
            "ld",
            "st",
            "vec",
            "scal",
            "sp",
            "ins",
            "ldi",
            "sti",
            "br",
        ):
            a[k] += r.get(k, 0.0)
    # Fewest FLOPs any library spends on each class: the "useful" work.
    best = {}
    for r in rows:
        if have:
            k = (r["workload"], r["cls"])
            best[k] = min(best.get(k, float("inf")), r["flops"])
    for r in rows:
        if have:
            agg[r["workload"], r["lib"]]["useful"] += best[
                r["workload"], r["cls"]
            ]

    lines = [
        "| workload | library | time (s) | GFLOP/s | % of peak | FLOP/integral | "
        "useful GFLOP/s | vector share | FLOP/byte (L1) |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for (w, lib), a in sorted(
        agg.items(), key=lambda x: (x[0][0], LIBS.index(x[0][1]))
    ):
        if have:
            gf = a["flops"] / a["seconds"] * 1e-9
            lines.append(
                f"| {w} | {LABEL[lib]} | {a['seconds']:.3f} | {gf:.2f} | "
                f"{100 * gf / CEIL['vector FMA peak']:.1f} | "
                f"{a['flops'] / a['integrals']:.0f} | "
                f"{a['useful'] / a['seconds'] * 1e-9:.2f} | "
                f"{a['vec'] / max(a['vec'] + a['scal'], 1):.2f} | "
                f"{a['flops'] / max(a['ld'] + a['st'], 1):.2f} |"
            )
        else:
            lines.append(
                f"| {w} | {LABEL[lib]} | {a['seconds']:.3f} | | | | | | |"
            )
    if have:
        lines += [
            "",
            "Per cycle at %.2f GHz (one P-core): instructions, FP/SIMD-unit FLOP "
            "instructions (4 pipes), loads (~3/cycle), stores (~2/cycle)"
            % GHZ,
            "",
            "| workload | library | instructions/integral | IPC | FP ins/cycle | "
            "loads/cycle | stores/cycle | branches/cycle | loads per FP ins |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for (w, lib), a in sorted(
            agg.items(), key=lambda x: (x[0][0], LIBS.index(x[0][1]))
        ):
            cyc = a["seconds"] * GHZ * 1e9
            fp = a["vec"] + a["scal"]
            lines.append(
                f"| {w} | {LABEL[lib]} | {a['ins'] / a['integrals']:.0f} | "
                f"{a['ins'] / cyc:.2f} | {fp / cyc:.2f} | {a['ldi'] / cyc:.2f} | "
                f"{a['sti'] / cyc:.2f} | {a['br'] / cyc:.2f} | {a['ldi'] / fp:.2f} |"
            )
    Path(out + ".md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if not have:
        return

    plot(out, agg, rows)


PLOT_LIBS = ["md", "hgp", "hgpb", "rys", "libint", "libcint"]
MARK = {"sto3g_8": "o", "dz_8": "s", "tz_1": "^"}
WNAME = {
    "sto3g_8": "8 waters STO-3G",
    "dz_8": "8 waters cc-pVDZ",
    "tz_1": "1 water cc-pVTZ",
}


def ceilings(ax, xmax):
    lab = {
        "vector FMA peak": "vector FMA peak 63.6",
        "scalar FMA": "scalar FMA = vector without FMA, 31",
        "scalar, no FMA": "scalar without FMA, 16",
    }
    for name, v in CEIL.items():
        if name not in lab:
            continue
        ax.axhline(
            v,
            color="0.3",
            lw=1.3 if "peak" in name else 0.8,
            ls="-" if "peak" in name else "--",
        )
        ax.text(
            xmax / 1.1,
            v * 1.05,
            lab[name],
            fontsize=8,
            color="0.25",
            ha="right",
        )
    b = BW["DRAM"]
    x = [0.1, CEIL["vector FMA peak"] / b]
    ax.plot(x, [b * xx for xx in x], color="0.55", lw=0.9)
    ax.text(
        0.13,
        b * 0.2,
        f"DRAM {b:.0f} GB/s",
        fontsize=8,
        color="0.4",
        rotation=40,
    )


def plot(out, agg, rows):
    from matplotlib.lines import Line2D

    fig = plt.figure(figsize=(15, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.05])
    axes = [fig.add_subplot(gs[0]), None, fig.add_subplot(gs[2])]
    axes[1] = fig.add_subplot(gs[1], sharey=axes[0])
    for ax, mode in zip(axes[:2], ("executed", "useful")):
        ceilings(ax, 1e3)
        for (w, lib), a in agg.items():
            if lib not in PLOT_LIBS:
                continue
            num = a["flops"] if mode == "executed" else a["useful"]
            ax.scatter(
                [num / (8.0 * a["integrals"])],
                [num / a["seconds"] * 1e-9],
                s=75,
                marker=MARK[w],
                color=COLOR[lib],
                edgecolor="k",
                zorder=3,
            )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.1, 1e3)
        ax.set_ylim(1, 100)
        ax.grid(True, which="both", alpha=0.2)
    axes[0].set_xlabel("executed FLOP per byte of integrals produced")
    axes[1].set_xlabel("useful FLOP per byte of integrals produced")
    axes[0].set_title("(a) executed FLOP rate")
    axes[1].set_title(
        "(b) useful FLOP rate\n(useful = fewest FLOPs any library spends on a class)",
        fontsize=10,
    )
    axes[0].set_ylabel("GFLOP/s (double), one M3 Max performance core")
    h = [
        Line2D(
            [],
            [],
            marker="o",
            ls="",
            color=COLOR[k],
            markeredgecolor="k",
            label=LABEL[k],
        )
        for k in PLOT_LIBS
    ]
    h += [
        Line2D(
            [],
            [],
            marker=MARK[w],
            ls="",
            color="w",
            markeredgecolor="k",
            label=WNAME[w],
        )
        for w in MARK
    ]
    fig.legend(
        handles=h, fontsize=9, loc="lower center", ncol=8, frameon=False
    )
    # (c) instruction mix per integral, cc-pVDZ.
    ax = axes[2]
    w = "dz_8"
    kinds = [
        ("FP arithmetic", lambda a: a["vec"] + a["scal"], "#1f77b4"),
        ("load", lambda a: a["ldi"], "#ff7f0e"),
        ("store", lambda a: a["sti"], "#d62728"),
        ("branch", lambda a: a["br"], "#9467bd"),
        (
            "other (integer, moves, compares)",
            lambda a: a["ins"]
            - a["vec"]
            - a["scal"]
            - a["ldi"]
            - a["sti"]
            - a["br"],
            "0.7",
        ),
    ]
    for i, lib in enumerate(PLOT_LIBS):
        a = agg[w, lib]
        bottom = 0.0
        for name, f, col in kinds:
            v = f(a) / a["integrals"]
            ax.bar(
                i, v, bottom=bottom, color=col, label=name if i == 0 else None
            )
            bottom += v
        ipc = a["ins"] / (a["seconds"] * GHZ * 1e9)
        ax.text(i, bottom * 1.01, f"IPC {ipc:.1f}", ha="center", fontsize=8)
    ax.set_xticks(
        range(len(PLOT_LIBS)),
        [LABEL[k] for k in PLOT_LIBS],
        rotation=20,
        fontsize=9,
    )
    ax.set_ylabel("instructions per integral")
    ax.set_title("(c) instruction mix, 8 waters cc-pVDZ")
    ax.set_ylim(
        0,
        1.45
        * max(agg[w, k]["ins"] / agg[w, k]["integrals"] for k in PLOT_LIBS),
    )
    ax.legend(fontsize=8, loc="upper center", ncol=3)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out + ".png", dpi=150)


if __name__ == "__main__":
    main()
