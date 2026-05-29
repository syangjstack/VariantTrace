"""
visualization.py — Plot Sanger sequencing chromatogram traces.

Takes the "traces" dictionary from ab1_parser.parse_ab1()
and renders A/C/G/T peak intensity line plots via matplotlib.
"""

import matplotlib.pyplot as plt

# Channel colours — standardised for consistency
_BASE_COLORS = {"A": "#1f77b4", "C": "#ff7f0e", "G": "#2ca02c", "T": "#d62728"}


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def plot_chromatogram(traces: dict, output_path: str = "chromatogram.png"):
    """Plot and save the full four-channel chromatogram."""
    fig, ax = _make_figure(traces, start=0, end=_trace_length(traces))
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_region(traces: dict, start: int, end: int,
                output_path: str = "region.png"):
    """Plot and save a selected region of the chromatogram.

    Useful for inspecting the peak pattern around a suspected mutation.
    """
    n = _trace_length(traces)
    start = max(0, start)
    end = min(n, end)
    title = f"Chromatogram region [{start} – {end}]"
    fig, ax = _make_figure(traces, start=start, end=end, title=title)
    fig.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _trace_length(traces: dict) -> int:
    """Return the total number of data points in the first trace channel."""
    return len(next(iter(traces.values()), []))


def _make_figure(traces: dict, start: int, end: int, title: str = ""):
    """Build and return (fig, ax) for the given trace region."""
    fig, ax = plt.subplots(figsize=(14, 5))
    x = range(start, end)

    for base, color in _BASE_COLORS.items():
        arr = traces.get(base)
        if arr is None:
            continue
        ax.plot(x, arr[start:end], color=color, linewidth=0.6, label=base)

    ax.set_title(title or "Sanger Chromatogram", fontsize=13)
    ax.set_xlabel("Signal index")
    ax.set_ylabel("Peak intensity")
    ax.legend(loc="upper right", fontsize=9, framealpha=0.7)

    fig.tight_layout()
    return fig, ax


# ---------------------------------------------------------------------------
# Example usage
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    from ab1_parser import parse_ab1

    result = parse_ab1("sample.ab1")
    plot_chromatogram(result["traces"])
    plot_region(result["traces"], 100, 250)
