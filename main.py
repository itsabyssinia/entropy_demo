import argparse
from itertools import combinations, islice
from pathlib import Path
from math import comb, log
from queue import Empty, Queue
from random import Random
from threading import Thread

default = "coins"
default_size = 4
default_trials = None
default_expected = True
default_band = 10
default_seed = None
default_left_vol = 50
left_vol = (25, 50, 75)

max_size = 500
max_trials = 1_000_000
list_micro = 10
symbols = {"coins": "HT", "gas": "LR"}
ink, dark, mid, light, paper, white = ("#222222", "#555555", "#888888", "#dddddd", "#f2f2f2", "#ffffff")


def parse_args():
    parser = argparse.ArgumentParser(description="try a few coin tosses or see how gas spreads out")
    parser.add_argument("--mode", choices=("coins", "gas"), help="choose a view")
    sizes = parser.add_mutually_exclusive_group()
    sizes.add_argument("--coins", type=int, metavar="n", help="use this many coins")
    sizes.add_argument("--particles", type=int, metavar="n", help="use this many gas particles")
    parser.add_argument("--trials", type=int, default=default_trials,
                        help="run a fresh batch with this many trials")
    parser.add_argument("--expected", action=argparse.BooleanOptionalAction,
                        default=default_expected, help="show expected batch counts")
    parser.add_argument("--band", type=int, metavar="pp",
                        help="gas only: how wide the range is on either side of the expected percent")
    parser.add_argument("--left-volume", type=int, choices=left_vol,
                        help="gas only: percent of the box initially accessible to the gas")
    parser.add_argument("--inspect", type=int, metavar="k",
                        help="explain the outcome with k heads or particles on the left")
    parser.add_argument("--seed", type=int, default=default_seed,
                        help="repeat the same random experiment")
    args = parser.parse_args()

    if args.coins is not None:
        inferred, args.size = "coins", args.coins
    elif args.particles is not None:
        inferred, args.size = "gas", args.particles
    else:
        inferred, args.size = None, default_size
    if args.mode and inferred and args.mode != inferred:
        parser.error("--mode conflicts with the chosen size option")
    args.mode = args.mode or inferred or default
    if args.left_volume is not None and args.mode != "gas":
        parser.error("--left-volume requires gas mode")
    args.left_volume = (args.left_volume or default_left_vol) if args.mode == "gas" else 50
    if args.left_volume not in left_vol:
        parser.error("Left volume must be 25, 50, or 75")
    if not 1 <= args.size <= max_size:
        parser.error(f"system size must be between 1 and {max_size}")
    if args.trials is not None and not 1 <= args.trials <= max_trials:
        parser.error(f"--trials must be between 1 and {max_trials:,}")
    if args.band is not None and args.mode != "gas":
        parser.error("--band is for gas only")
    if args.mode == "gas":
        if args.band is None:
            args.band = default_band
        if not 0 <= args.band <= 50:
            parser.error(" gotta pick a band from 0 to 50 pp")
    if args.inspect is not None and not 0 <= args.inspect <= args.size:
        parser.error("has be between 0 and the system size")
    return args


def describe(count, size, mode):
    if mode == "coins":
        return f"Macrostate: Heads: {count} | Tails: {size - count} "
    return f"Left: {count} | Right: {size - count}"


def pattern_probability(size, count, left_volume):
    p = left_volume / 100
    return p ** count * (1 - p) ** (size - count)


def analytic_counts(size, trials, left_volume=50):

    return [trials * comb(size, k) * pattern_probability(size, k, left_volume)
            for k in range(size + 1)]


def sample_mask(size, rng, left_volume):

    first = rng.getrandbits(size)
    if left_volume == 50:
        return first
    second = rng.getrandbits(size)

    return first & second if left_volume == 25 else first | second


def run_batch(size, trials, rng, left_volume=50):
    observed = [0] * (size + 1)
    for _ in range(trials):
        count = sample_mask(size, rng, left_volume).bit_count()
        observed[count] += 1
    return observed


def math_report(size, count, mode, trials=None, observed=None, *, left_volume=50):
    ways = comb(size, count)
    per_pattern = pattern_probability(size, count, left_volume)
    probability = ways * per_pattern
    lines = [
        describe(count, size, mode),
        "",
        f"degeneracy g = C(N, k) = N! / [k!(N−k)!] = {ways:,}",
        f"total possible patterns = 2^N = {1 << size:,}",
        f"chance of one pattern = p^k (1−p)^(N−k) = {per_pattern:.6g}",
        f"P(k) = g × pattern probability = {probability:.6g} ({100 * probability:.6g}%)",
        f"entropy : ln(g) = {log(ways):.5f} (in units of k_B)",
    ]
    if left_volume != 50:
        lines.append("When one side is bigger, patterns with different left counts can have different chances. "
                     "ln(g) just counts the patterns.")
    if trials is not None:
        lines.extend([
            f"Expected count = trials × P(k) = {trials * probability:.6g}",
            f"Observed count = {observed:,} out of {trials:,} trials",
        ])
    if mode == "gas":
        p = left_volume / 100
        entropy_per_particle = -log(p)
        lines.extend([
            "",
            f"starting space: {left_volume}% of the box, so p = {p:g}",
            f"Average particles in the original box: Np = {size * p:g}",
            f"Free expansion: ΔS/(N k_B) = ln(1/p) = {entropy_per_particle:.5f}",
            f"Total entropy increase: ΔS/k_B = {size * entropy_per_particle:.5f}",
            "This is the entropy change from the starting space to the full box.",
            f"P(all back in original compartment) = p^N = {p ** size:.6g}",
        ])

    first, second = symbols[mode]
    lines.append("")
    patterns = combinations(range(size), count)
    if size <= list_micro:
        lines.append("all the ways to get this result:")
    else:
        lines.append("example:")
        patterns = islice(patterns, 3)
    for positions in patterns:
        lineup = [second] * size
        for index in positions:
            lineup[index] = first
        lines.append("".join(lineup))
    return "\n".join(lines)


def probability_table(size, mode, left_volume, observed=None):
    outcome = "heads" if mode == "coins" else "on left"
    heading = f"{outcome:<9} {'microstates':>13} {'probability':>14}"
    if observed is not None:
        heading += f" {'observed':>10} {'expected':>12}"
        expected = analytic_counts(size, sum(observed), left_volume)
    rows = [heading, "-" * len(heading)]
    for count in range(size + 1):
        ways = comb(size, count)
        probability = ways * pattern_probability(size, count, left_volume)
        ways_text = f"{ways:,}" if ways < 1_000_000_000 else f"{ways:.4e}"
        row = f"{count:<9} {ways_text:>13} {100 * probability:>13.6g}%"
        if observed is not None:
            row += f" {observed[count]:>10,} {expected[count]:>12.6g}"
        rows.append(row)
    return "\n".join(rows)


def math_window(figure, report, table):
    import tkinter as tk
    from tkinter.scrolledtext import ScrolledText

    popup = tk.Toplevel(figure.canvas.manager.window)
    popup.configure(bg=paper)
    popup.title("Probability & entropy")
    popup.geometry("780x620")
    popup.minsize(450, 340)
    panel = ScrolledText(
        popup, wrap="word", background=white, foreground=ink,
        padx=18, pady=14, font=("TkDefaultFont", 11),
    )
    panel.pack(fill="both", expand=True, padx=12, pady=12)
    panel.tag_configure("heading", font=("TkDefaultFont", 14, "bold"), spacing1=12)
    panel.insert("end", "probability and entropy\n", "heading")
    panel.insert("end", report + "\n")
    panel.tag_configure("table", font="TkFixedFont", wrap="none")
    panel.insert("end", "\nprobability by outcome\n", "heading")
    panel.insert("end", table + "\n", "table")
    panel.configure(state="disabled")

def print_snapshot(mask, size, mode):
    first, second = symbols[mode]
    lineup = " ".join(first if mask & (1 << i) else second for i in range(size))
    print(f"microstate: {lineup}" if mode == "coins" else lineup)
    print(describe(mask.bit_count(), size, mode))


def manual_coins(size, rng):
    while True:
        answer = input("enter to toss, q to quit > ").strip().lower()
        if answer == "q":
            return
        if not answer:
            print_snapshot(rng.getrandbits(size), size, "coins")


def plotting():
    import matplotlib

    matplotlib.use("TkAgg")
    from matplotlib import pyplot as plt

    plt.rcParams.update({
        "figure.facecolor": paper, "axes.facecolor": white,
        "axes.edgecolor": dark, "text.color": ink, "axes.labelcolor": ink,
        "xtick.color": ink, "ytick.color": ink,
        "axes.prop_cycle": matplotlib.cycler(color=[dark, mid]),
    })
    return plt


def terminal_input_with_plot(plt, figure, prompt):

    answers = Queue()
    def read_line():
        try:
            answers.put(input(prompt))
        except EOFError:
            answers.put("q")

    if not plt.fignum_exists(figure.number):
        return "q"
    Thread(target=read_line, daemon=True).start()
    while plt.fignum_exists(figure.number):
        try:
            return answers.get_nowait().strip().lower()
        except Empty:
            plt.pause(0.05)
    return "q"


def draw_gas(ax, size, mask, confined, positions, left_volume=50):
    divider = 2 * left_volume / 100
    ax.clear()
    ax.set(xlim=(0, 2), ylim=(0, 1), aspect="equal", xticks=[], yticks=[])
    ax.axvline(divider, color=dark, linestyle="-" if confined else "--")
    title = "before" if confined else "equilibrium snapshot"
    xs = [divider * x if mask & (1 << i) else divider + (2 - divider) * x
          for i, (x, _) in enumerate(positions)]
    ys = [y for _, y in positions]
    ax.scatter(xs, ys, color=dark, s=80 if size <= 20 else 14, zorder=3)
    if size <= 12:
        for i, (x, y) in enumerate(zip(xs, ys), start=1):
            ax.annotate(str(i), (x, y), xytext=(5, 5), textcoords="offset points")
    ax.set_title(f"{title}\nstarting space: {left_volume}% of total volume", pad=12)
    count = mask.bit_count()
    ways = comb(size, count)
    ways_text = f"{ways:,}" if ways < 1_000_000_000 else f"{ways:.4e}"
    probability = 1 if confined else ways * pattern_probability(size, count, left_volume)
    ax.set_xlabel(
        f"{describe(count, size, 'gas')}\n"
        f"probability: {100 * probability:.6g}%   |   "
        f"microstates: {ways_text}",
        labelpad=8,
    )
    ax.figure.canvas.draw_idle()


def manual_gas(size, rng, seed, left_volume):
    plt = plotting()
    from matplotlib.widgets import Button, RadioButtons

    figure, ax = plt.subplots(figsize=(8, 5.2))
    figure.subplots_adjust(bottom=0.27, top=0.83)
    divider_controls = figure.add_axes([0.12, 0.035, 0.20, 0.18])
    divider_controls.set_title("starting volume", fontsize=10)
    choices = [f"{volume}%" for volume in left_vol]
    radio = RadioButtons(divider_controls, choices,
                         active=left_vol.index(left_volume),
                         radio_props={"facecolor": dark, "edgecolor": dark})
    live_count = size
    button = Button(figure.add_axes([0.75, 0.06, 0.20, 0.08]), "Probability & entropy",
                    color=light, hovercolor=mid)
    button.on_clicked(lambda event: math_window(
        figure, "These are the chances after you remove the divider.\n\n"
        + math_report(size, live_count, "gas", left_volume=left_volume),
        probability_table(size, "gas", left_volume),
    ))

    drawing_rng = Random(seed)

    full_mask = (1 << size) - 1

    def new_positions():
        return [(drawing_rng.uniform(0.07, 0.93), drawing_rng.uniform(0.09, 0.89))
                for _ in range(size)]

    initial_positions = new_positions()

    def move_divider(label):
        nonlocal left_volume
        left_volume = int(label.rstrip("%"))
        draw_gas(ax, size, full_mask, True, initial_positions, left_volume)

    radio.on_clicked(move_divider)
    draw_gas(ax, size, full_mask, True, initial_positions, left_volume)
    plt.show(block=False)
    if terminal_input_with_plot(plt, figure, "enter to remove the divider, q to quit > ") == "q":
        plt.close(figure)
        return

    radio.active = False
    divider_controls.set_visible(False)
    while plt.fignum_exists(figure.number):
        mask = sample_mask(size, rng, left_volume)
        live_count = mask.bit_count()
        draw_gas(ax, size, mask, False, new_positions(), left_volume)
        print_snapshot(mask, size, "gas")
        if terminal_input_with_plot(plt, figure, "enter for another snapshot, q to quit > ") == "q":
            break
    plt.close(figure)


def band_indices(size, half_width, center=50):
    return [k for k in range(size + 1)
            if (center - half_width) * size <= 100 * k <= (center + half_width) * size]


def draw_batch(args, observed):
    plt = plotting()
    from matplotlib.widgets import Button, Slider

    size, trials, mode = args.size, args.trials, args.mode
    figure, ax = plt.subplots(figsize=(10, 6.5))
    figure.subplots_adjust(left=0.11, right=0.96, top=0.87,
                           bottom=0.31 if mode == "gas" else 0.19)
    outcomes = range(size + 1)
    center = args.left_volume
    expected = analytic_counts(size, trials, center)
    positions = [k - 0.20 for k in outcomes] if args.expected else outcomes
    ax.bar(positions, observed, width=0.2 if args.expected else 0.76,
           color=dark, label="Observed", zorder=3)
    if args.expected:
        ax.bar([k + 0.20 for k in outcomes], expected, width=0.2,
               facecolor=light, edgecolor=dark, label="Expected", zorder=3)
        ax.legend()
    if size <= 20:
        ax.set_xticks(list(outcomes))
    ax.set_xlim(-0.6, size + 0.6)
    ax.set_ylim(bottom=0)
    ax.grid(False)
    ax.spines[["right", "top"]].set_visible(False)
    if mode == "coins":
        title, axis = f"{size} coins per toss", "Number of heads"
    else:
        title = f"{size} particles per snapshot · original volume {center}%"
        axis = "Number of particles on the left"
    ax.set(title=f"{title}  |  {trials:,} trials", xlabel=axis, ylabel="Count (trials)")

    selected = max(outcomes, key=observed.__getitem__)
    marker = ax.axvline(selected, color=ink, linestyle="--", linewidth=1, zorder=4)
    selection = figure.text(0.11, 0.08, describe(selected, size, mode), fontsize=10)
    button = Button(figure.add_axes([0.72, 0.045, 0.24, 0.07]), "Probability & entropy",
                    color=light, hovercolor=mid)

    def select_outcome(event):
        nonlocal selected
        if event.inaxes is ax and event.xdata is not None:
            selected = min(size, max(0, round(event.xdata)))
            marker.set_xdata([selected, selected])
            selection.set_text(describe(selected, size, mode))
            figure.canvas.draw_idle()

    def _math(event):
        report = math_report(size, selected, mode, trials, observed[selected],
                             left_volume=center)
        math_window(figure, report, probability_table(size, mode, center, observed))

    figure.canvas.mpl_connect("button_press_event", select_outcome)
    button.on_clicked(_math)
    if mode == "gas":
        summary = figure.text(0.11, 0.225, "", fontsize=10)
        slider = Slider(figure.add_axes([0.26, 0.145, 0.60, 0.035]), "range ± (pp)",
                        0, 50, valinit=args.band, valstep=1, valfmt="%d", color=mid)
        band_fill = None

        def update_band(value):
            nonlocal band_fill
            if band_fill is not None:
                band_fill.remove()
                band_fill = None
            width = int(value)

            indices = band_indices(size, width, center)
            if indices:
                band_fill = ax.axvspan(indices[0] - 0.5, indices[-1] + 0.5,
                                      color=paper, zorder=0)
            observed_fraction = sum(observed[k] for k in indices) / trials
            predicted_fraction = sum(expected[k] for k in indices) / trials
            low, high = max(0, center - width), min(100, center + width)
            summary.set_text(f"{low}% to {high}% on the left:"
                             f"   observed {observed_fraction:.2%}   |   predicted {predicted_fraction:.2%}")
            figure.canvas.draw_idle()

        slider.on_changed(update_band)
        update_band(args.band)

    plt.show()


def main():
    args = parse_args()
    rng = Random(args.seed)

    if args.inspect is not None:
        print(math_report(args.size, args.inspect, args.mode, left_volume=args.left_volume))
        if args.trials is None:
            return

    if args.trials is not None:
        observed = run_batch(args.size, args.trials, rng, args.left_volume)
        peak = max(observed)
        leaders = [str(index) for index, count in enumerate(observed) if count == peak]
        quantity = "heads" if args.mode == "coins" else "particles on the left"
        for leader in leaders:
            print(f"most common result: {leader} {quantity} "
                  f"({peak:,} of {args.trials:,} trials)")
        draw_batch(args, observed)
        return

    if args.mode == "coins":
        manual_coins(args.size, rng)
    else:
        manual_gas(args.size, rng, args.seed, args.left_volume)


if __name__ == "__main__":
    try:
        main()
    except (EOFError, KeyboardInterrupt):
        pass
