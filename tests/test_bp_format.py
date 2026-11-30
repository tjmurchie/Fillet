"""bp_format: human-readable base-pair axis ticks shared by the PDF coverage panel and the GUI."""
import pytest

from fillet.bp_format import bp_axis_ticks, bp_unit_for_span, format_bp, nice_step


@pytest.mark.parametrize("span,unit", [(0, "bp"), (999, "bp"), (1000, "K"), (999_999, "K"),
                                       (1_000_000, "K"), (1_700_000, "K"), (2_000_000, "M"),
                                       (5_000_000, "M")])
def test_unit(span, unit):
    assert bp_unit_for_span(span) == unit


@pytest.mark.parametrize("v,unit,txt", [
    (0, "M", "0"), (0, "K", "0"), (250, "bp", "250"), (5000, "K", "5K"), (12500, "K", "12.5K"),
    (250_000, "K", "250K"), (500_000, "M", "0.5M"), (1_000_000, "M", "1M"), (1_500_000, "M", "1.5M"),
    (3_500_000, "M", "3.5M"), (250_000, "M", "0.25M"), (12_000_000, "M", "12M"),
])
def test_format(v, unit, txt):
    assert format_bp(v, unit) == txt


def test_k_axis_below_2mb_never_fractional_m():
    assert bp_axis_ticks(1_700_000)[1] == ["0", "250K", "500K", "750K", "1M", "1.5M"]
    for span in (1_000_000, 1_200_000, 1_700_000, 1_999_999):
        labs = bp_axis_ticks(span)[1]
        assert not any(x.startswith("0.") for x in labs), labs
        assert not any(x.endswith("M") and "." in x and not x.endswith(".5M") for x in labs)
    assert format_bp(1_250_000, "K") == "1250K"


def test_bin_width_label():
    from fillet.bp_format import format_bin_width
    assert format_bin_width(82.8) == "83 bp"
    assert format_bin_width(310) == "310 bp"
    assert format_bin_width(1200) == "1.2 kb"
    assert "0.0" not in format_bin_width(82.8)


def test_no_scientific_notation_anywhere():
    for span in (300, 5_000, 16_569, 62_000, 250_000, 900_000, 1_500_000, 3_900_000, 5_000_000, 12_400_000, 250_000_000):
        ticks, labels = bp_axis_ticks(span)
        assert not any("E" in x or "e" in x for x in labels)
        assert ticks[0] == 0 and labels[0] == "0"
        assert max(ticks) <= span + 1e-6
        assert len(ticks) >= 2 and len(set(labels)) == len(labels)


def test_small_organelle_and_genome_examples():
    assert bp_axis_ticks(16_569)[1] == ["0", "2.5K", "5K", "7.5K", "10K", "12.5K", "15K"]
    assert bp_axis_ticks(5_000_000)[1] == ["0", "1M", "2M", "3M", "4M", "5M"]
    assert bp_axis_ticks(500)[1][0] == "0" and bp_axis_ticks(500)[1][-1] == "500"


def test_round_steps_and_tick_budget():
    import math
    for span in (700, 16_000, 62_000, 3_900_000, 12_400_000):
        ticks, labels = bp_axis_ticks(span)
        assert len(ticks) <= 8
        step = ticks[1] - ticks[0]
        mant = step / 10 ** math.floor(math.log10(step))
        assert any(abs(mant - m) < 1e-9 for m in (1.0, 2.0, 2.5, 5.0))
        assert sum(len(x) for x in labels) <= 26 or len(ticks) <= 3


def test_degenerate_span():
    assert bp_axis_ticks(0) == ([0.0], ["0"])
    assert nice_step(0, 5) == 1.0


def test_matplotlib_axis_uses_it():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from fillet.damage_plots import _apply_bp_axis_formatter
    fig, ax = plt.subplots()
    ax.set_xlim(0, 3_900_000)
    _apply_bp_axis_formatter(ax, 3_900_000)
    fig.canvas.draw()
    labs = [t.get_text() for t in ax.get_xticklabels() if t.get_text()]
    assert labs[0] == "0" and all(x.endswith("M") or x == "0" for x in labs)
    plt.close(fig)
