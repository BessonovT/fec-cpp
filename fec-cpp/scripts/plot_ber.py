#!/usr/bin/env python3
"""Plot a BER/failure-rate curve from the output of an fec-cpp example.

The example programs in ``examples/`` print a small table: an arbitrary number
of header/intro lines, then rows of whitespace-separated numbers whose first
column is the x-axis (SNR in dB, or injected errors per block) and whose
remaining columns are the curves to plot.

This script does not need to know how to locate or run the C++ binaries on a
given platform; instead it consumes their stdout. Pipe a program into it, or
pass a saved capture as a file argument:

    ./build/hamming_ber          | python scripts/plot_ber.py --title "Hamming(7,4)" -o hamming.png
    ./build/rs_ber               | python scripts/plot_ber.py --title "RS(255,239)" --linear -o rs.png
    python scripts/plot_ber.py rs_capture.txt -o rs.png

Requires matplotlib (`pip install matplotlib`).
"""
import argparse
import sys


def parse_table(text):
    """Return (header_tokens_or_None, rows) where rows is a list of float lists.

    A data row is any line whose whitespace-separated tokens all parse as
    floats (and there are at least two of them). The header is taken to be the
    line immediately preceding the first data row, if it splits into the same
    number of tokens; otherwise None (generic labels are used).
    """
    lines = text.splitlines()
    rows = []
    first_data_idx = None
    for i, line in enumerate(lines):
        toks = line.split()
        if len(toks) >= 2:
            try:
                rows.append([float(t) for t in toks])
                if first_data_idx is None:
                    first_data_idx = i
                continue
            except ValueError:
                pass
        # Non-data line after data has started ends the table.
        if rows:
            break

    if not rows:
        raise SystemExit("error: no numeric data rows found in input")

    ncol = len(rows[0])
    rows = [r for r in rows if len(r) == ncol]

    header = None
    if first_data_idx is not None and first_data_idx > 0:
        htoks = lines[first_data_idx - 1].split()
        if len(htoks) == ncol:
            header = htoks
    return header, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", nargs="?", help="captured output file (default: stdin)")
    ap.add_argument("-o", "--out", default="ber.png", help="output image path")
    ap.add_argument("--title", default="BER curve", help="plot title")
    ap.add_argument("--xlabel", default=None, help="x-axis label (default: 1st header token)")
    ap.add_argument("--linear", action="store_true",
                    help="use a linear y-axis (for failure rates in [0,1]); "
                         "default is semilog-y for BER")
    ap.add_argument("--show", action="store_true", help="also display the window")
    args = ap.parse_args()

    try:
        import matplotlib
        if not args.show:
            matplotlib.use("Agg")  # headless backend for file-only output
        import matplotlib.pyplot as plt
    except ImportError:
        raise SystemExit("error: matplotlib is required (pip install matplotlib)")

    text = open(args.input).read() if args.input else sys.stdin.read()
    header, rows = parse_table(text)

    ncol = len(rows[0])
    x = [r[0] for r in rows]
    labels = header[1:] if header else [f"series {j}" for j in range(1, ncol)]
    xlabel = args.xlabel or (header[0] if header else "x")

    fig, ax = plt.subplots(figsize=(7, 5))
    for j in range(1, ncol):
        y = [r[j] for r in rows]
        if not args.linear:
            # semilog-y cannot show exact zeros (perfect decode); drop them so
            # the rest of the curve still plots as a clean waterfall.
            xs = [xv for xv, yv in zip(x, y) if yv > 0.0]
            ys = [yv for yv in y if yv > 0.0]
            ax.semilogy(xs, ys, "o-", label=labels[j - 1])
        else:
            ax.plot(x, y, "o-", label=labels[j - 1])

    ax.set_xlabel(xlabel)
    ax.set_ylabel("failure rate" if args.linear else "BER")
    ax.set_title(args.title)
    ax.grid(True, which="both", linestyle=":", alpha=0.6)
    if ncol > 2:
        ax.legend()

    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    print(f"wrote {args.out}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
