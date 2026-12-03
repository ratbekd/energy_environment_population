"""Check the warning and rescue dates under positive logistic stock updates."""

import json
from math import exp
from pathlib import Path

from model import Lbar_bound, P, RB_star, period, simulate, tau_safe


INITIAL = (1.0, 1.0, 5.0, 0.98, 1.96)
WEAK_TAX = 0.015
HORIZON = 150
CUTOFFS = (0.0, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075, 0.10, 0.15, 0.20, 0.30, 0.40)
TABLE_CUTOFFS = (0.05, 0.055, 0.06, 0.075, 0.10, 0.20, 0.30, 0.40)
RESCUE_TAXES = (0.05, 0.075, 0.10, 0.15, 0.25, 0.50, 0.95)
TOLERANCE = 1e-12


def positive_stock(p, q, stock, weight):
    """Exact logistic update before applying the separate viability threshold."""
    steady = RB_star(p, q)
    candidate = stock / (weight + (1 - weight) * stock / steady)
    # The exact solution lies between the inherited and stationary stocks.
    # Enforce this interval at machine precision, including at the quality floor.
    return min(max(candidate, min(stock, steady)), max(stock, steady))


def step(p, state, tax, weight, cutoff):
    candidate = positive_stock(p, state[3], state[4], weight)
    # Keep production, household decisions, and the quality law from the core model.
    next_state, row = period(p, state, tax)
    next_state[4] = 0.0 if candidate < cutoff else candidate
    row["candidate_stock"] = candidate
    row["next_stock"] = float(next_state[4])
    return tuple(next_state), row


def trajectory(p, weight, cutoff, switch=None, rescue_tax=None):
    state = INITIAL
    states, rows = [], []
    for t in range(HORIZON):
        states.append(state)
        tax = WEAK_TAX if switch is None or t < switch else rescue_tax
        state, row = step(p, state, tax, weight, cutoff)
        rows.append(row)
    return states, rows


def first_fall(rows, variable, start=1):
    return next(
        (
            t for t in range(start, len(rows))
            if rows[t][variable] < rows[t - 1][variable] - TOLERANCE
        ),
        None,
    )


def verify_rescue(p, weight, cutoff, states, date):
    """Find one constant tax that certifies rescue at the preceding date."""
    adoption = date - 1
    population_bound = Lbar_bound(p, INITIAL[2])
    for tax in RESCUE_TAXES:
        next_state, _ = step(p, states[adoption], tax, weight, cutoff)
        quality, stock = next_state[3:]
        safe_tax = tau_safe(p, quality, population_bound)
        if stock >= cutoff and RB_star(p, quality) >= cutoff and tax >= safe_tax:
            # From this state quality is non-decreasing and both stocks in the
            # logistic update are viable. Also check the simulated rescue path.
            _, rows = trajectory(p, weight, cutoff, adoption, tax)
            assert all(row["next_stock"] > 0 for row in rows)
            assert first_fall(rows, "q", date + 1) is None
            return {
                "adoption": adoption,
                "tax": tax,
                "quality_after_adoption": float(quality),
                "safe_tax_after_adoption": float(safe_tax),
            }
    raise RuntimeError(f"No rescue certificate for cutoff {cutoff} at date {adoption}")


def scenario(p, weight, fraction):
    cutoff = fraction * RB_star(p, p.q_bar)
    states, rows = trajectory(p, weight, cutoff)
    no_return = next(
        (
            t for t, row in enumerate(rows)
            if row["RB"] > 0 and row["next_stock"] == 0
        ),
        None,
    )
    q_fall = first_fall(rows, "q")
    output_fall = first_fall(rows, "Y", q_fall)
    rescue = None
    if no_return is not None:
        rescue = verify_rescue(p, weight, cutoff, states, no_return)
        # The current quality and stock are inherited at the point of no return.
        for tax in RESCUE_TAXES:
            _, row = step(p, states[no_return], tax, weight, cutoff)
            assert row["next_stock"] == 0
    result = {
        "cutoff_fraction": fraction,
        "cutoff_stock": float(cutoff),
        "q_first_fall": q_fall,
        "output_first_fall_after_q": output_fall,
        "no_return": no_return,
        "extinction_date": None if no_return is None else no_return + 1,
        "last_rescue": rescue,
        "min_stock": float(min(row["RB"] for row in rows)),
        "min_population": float(min(row["L"] for row in rows)),
        "population_at_end": float(rows[-1]["L"]),
    }
    if fraction == 0:
        first_downturn_stock = min(row["candidate_stock"] for row in rows[:output_fall + 1])
        result["cutoff_at_warning_boundary"] = float(first_downturn_stock / RB_star(p, p.q_bar))
    return result


def table(results):
    continuous = {row["cutoff_fraction"]: row for row in results["continuous_harvest"]["cases"]}
    pulse = {row["cutoff_fraction"]: row for row in results["pulse_harvest"]["cases"]}
    lines = [
        r"\begin{tabular}{ccccc}",
        r"\toprule",
        r"& \multicolumn{2}{c}{Proportional harvest} & \multicolumn{2}{c}{Harvest at period start} \\",
        r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}",
        r"Cutoff (\% of $R^*(\bar q)$) & No return & Rescue tax & No return & Rescue tax \\",
        r"\midrule",
    ]
    for cutoff in TABLE_CUTOFFS:
        fields = [f"{100 * cutoff:g}"]
        for case in (continuous[cutoff], pulse[cutoff]):
            if case["no_return"] is None:
                fields.extend(("--", "--"))
            else:
                fields.extend((str(case["no_return"]), f"{100 * case['last_rescue']['tax']:g}\\%"))
        lines.append(" & ".join(fields) + r" \\")
    lines.extend((r"\bottomrule", r"\end{tabular}"))
    return "\n".join(lines) + "\n"


def main():
    p = P()
    steady_fraction = 1 - p.chi / p.r_B
    weights = {
        "continuous_harvest": exp(-(p.r_B - p.chi)),
        "pulse_harvest": (1 - steady_fraction) / (1 - (1 - p.chi) * steady_fraction),
    }
    base = simulate(p, INITIAL, HORIZON, lambda _: WEAK_TAX)
    base_rows = base.to_dict("records")
    base_q_fall = first_fall(base_rows, "q")
    results = {
        "horizon": HORIZON,
        "pristine_stationary_stock": RB_star(p, p.q_bar),
        "floor_stationary_stock": RB_star(p, p.q_min),
        "benchmark": {
            "q_first_fall": base_q_fall,
            "output_first_fall_after_q": first_fall(base_rows, "Y", base_q_fall),
            "no_return": int(base.index[base.RB == 0][0] - 1),
        },
    }
    for name, weight in weights.items():
        results[name] = {
            "weight": weight,
            "cases": [scenario(p, weight, cutoff) for cutoff in CUTOFFS],
        }
    Path("results_stock_robustness.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    Path("tab_stock_robustness.tex").write_text(table(results), encoding="utf-8")
    print(table(results), end="")


if __name__ == "__main__":
    main()
