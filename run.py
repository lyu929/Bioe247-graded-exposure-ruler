"""Regenerate every figure and number in the M3 write-up into outputs/.

A graded exposure ruler is a panel of bistable memory strains whose commit
thresholds are staggered across a signal range.  This package asks whether the
rungs are narrow enough to be told apart.

Pipeline
    1. Read the Cello 2.0 UCF gate response functions from data/.
    2. For every cross-family repressor pair, locate the saddle-node of the
       composed toggle.  That gives f_crit, the sensor output at which the OFF
       state ceases to exist, which is the rung's commit threshold.
    3. Take the largest repressor-disjoint set of bistable pairs: K_avail rungs.
    4. Place rung j at its target signal level by solving for the sensor RBS
       scaling rho_j.
    5. Draw cell-to-cell parameter variation, recompute each cell's commit
       threshold, and measure w, the factor in S between the 10th and 90th
       percentile of the population commit curve.
    6. Sweep the span, the promoter leak and the variation.

Outputs: outputs/rungs.png, outputs/width.png, outputs/numbers.json
"""
import csv
import json
import itertools
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
UCF = HERE / "data" / "Eco1C1G1T1.UCF.json"


# ----------------------------------------------------------------- inputs
def load_parameters(path=HERE / "parameters.csv"):
    with open(path, newline="") as f:
        return {row["symbol"]: float(row["value"]) for row in csv.DictReader(f)}


def load_gates(path=UCF):
    """Gate response parameters and repressor family, from the UCF as deposited."""
    doc = json.loads(path.read_text())
    items = doc if isinstance(doc, list) else doc.get("collection", [])
    family = {g["name"]: (g.get("group_name") or g.get("group"))
              for g in items if g.get("collection") == "gates"}
    gates = {}
    for m in items:
        if m.get("collection") != "models":
            continue
        name = m.get("name", "").replace("_model", "")
        pr = {p["name"]: p["value"] for p in m.get("parameters", []) if "name" in p}
        if {"ymax", "ymin", "K", "n"} <= set(pr) and name in family:
            gates[name] = pr
    return gates, family


# ------------------------------------------------------------------ model
def gate(x, ymax, ymin, K, n):
    """Cello NOT-gate response, output promoter activity in RPU."""
    return ymin + (ymax - ymin) / (1.0 + (x / K) ** n)


def commit_threshold_rpu(pA, pB, ugrid):
    """f_crit: sensor output at which the toggle's OFF state is annihilated.

    Steady state of the pair is u = g_B(g_A(u)) + f.  Write Phi(u) = u -
    g_B(g_A(u)); fixed points solve Phi(u) = f.  In the bistable regime Phi is
    N-shaped, and the OFF branch merges with the saddle at Phi's local maximum.
    Above that value of f no OFF state exists and the cell commits.
    """
    phi = ugrid - gate(gate(ugrid, pA["ymax"], pA["ymin"], pA["K"], pA["n"]),
                       pB["ymax"], pB["ymin"], pB["K"], pB["n"])
    s = np.sign(np.diff(phi))
    i = np.where((s[:-1] > 0) & (s[1:] < 0))[0]
    return float(phi[i[0] + 1]) if len(i) else None


def signal_for(f_crit, rho, p):
    """Invert f_0 + rho*f_max*theta(S) = f_crit for S."""
    theta = (f_crit - p["f_0"]) / (rho * p["f_max"])
    if not (0.0 < theta < 1.0):
        return np.nan
    return p["K_S"] * (theta / (1.0 - theta)) ** (1.0 / p["h"])


def theta_of(S, p):
    return 1.0 / (1.0 + (p["K_S"] / S) ** p["h"])


# -------------------------------------------------- enumeration + matching
def bistable_pairs(gates, family, ugrid):
    """Best (lowest-threshold) bistable orientation for each repressor family pair."""
    best = {}
    for a, b in itertools.combinations(sorted(gates), 2):
        if family[a] == family[b]:
            continue
        for x, y in ((a, b), (b, a)):
            fc = commit_threshold_rpu(gates[x], gates[y], ugrid)
            if fc is None or fc <= 0:
                continue
            key = tuple(sorted((family[x], family[y])))
            if key not in best or fc < best[key][0]:
                best[key] = (fc, x, y)
    return best


def max_matching(edges, weight):
    """Largest set of pairs sharing no repressor family.

    Among all maximum-cardinality matchings there are many; a designer would
    not take an arbitrary one, so we break the tie by maximising the smallest
    commit threshold in the set. A rung whose f_crit sits near the promoter
    leak is committed before any signal arrives and is worthless, so the
    maximin rule is what picks a usable ladder. Exact; the graph is tiny.
    """
    nodes = sorted({n for e in edges for n in e})
    adj = {n: set() for n in nodes}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    best = {"size": -1, "floor": -np.inf, "m": []}

    def rec(remaining, cur, floor):
        key = (len(cur), floor)
        if key > (best["size"], best["floor"]):
            best.update(size=len(cur), floor=floor, m=list(cur))
        if not remaining or len(cur) + len(remaining) // 2 < best["size"]:
            return
        v, rest = remaining[0], remaining[1:]
        for u in adj[v]:
            if u in rest:
                w = weight[tuple(sorted((v, u)))]
                rec([x for x in rest if x != u], cur + [(v, u)], min(floor, w))
        rec(rest, cur, floor)

    rec(nodes, [], np.inf)
    return best["m"]


# ------------------------------------------------------------- population
def commit_distribution(pair, rho, p, sigma, n_cells, rng, gates, ugrid):
    """Per-cell commit threshold. 0 means committed with no signal (leak above
    f_crit); inf means never commits (sensor saturates below the requirement).
    Both stay in the denominator: they are cells, not failed computations."""
    _, _, gx, gy = pair
    pA, pB = gates[gx], gates[gy]
    col = lambda mu: mu * np.exp(rng.normal(0.0, sigma, (n_cells, 1)))
    yA, KA = col(pA["ymax"]), col(pA["K"])
    yB, KB = col(pB["ymax"]), col(pB["K"])
    rho_c = rho * np.exp(rng.normal(0.0, sigma, n_cells))

    u = ugrid[None, :]
    phi = u - gate(gate(u, yA, pA["ymin"], KA, pA["n"]), yB, pB["ymin"], KB, pB["n"])
    s = np.sign(np.diff(phi, axis=1))
    up = (s[:, :-1] > 0) & (s[:, 1:] < 0)
    has = up.any(axis=1)
    idx = np.argmax(up, axis=1) + 1
    fc = np.where(has, phi[np.arange(n_cells), idx], -np.inf)

    theta = (fc - p["f_0"]) / (rho_c * p["f_max"])
    Sc = np.full(n_cells, np.inf)
    Sc[theta <= 0.0] = 0.0
    mid = (theta > 0.0) & (theta < 1.0)
    Sc[mid] = p["K_S"] * (theta[mid] / (1.0 - theta[mid])) ** (1.0 / p["h"])
    return Sc


def rung_width(Sc, tol=0.10):
    """w = S(F=0.9) / S(F=0.1). Undefined if more than tol of the population
    commits with no signal or never commits: then F never spans 0.1 to 0.9."""
    frac_always = float(np.mean(Sc == 0.0))
    frac_never = float(np.mean(np.isinf(Sc)))
    if frac_always > tol or frac_never > tol:
        return np.nan, frac_always, frac_never
    good = Sc[np.isfinite(Sc) & (Sc > 0.0)]
    q10, q90 = np.percentile(good, [10, 90])
    return float(q90 / q10), frac_always, frac_never


def ladder(pairs, p, span, leak, sigma, n_cells, seed, gates, ugrid):
    """Place K rungs geometrically across `span`, centred on K_S, and measure each."""
    p = dict(p, f_0=leak)
    rng = np.random.default_rng(seed)
    K = len(pairs)
    S_lo = p["K_S"] / np.sqrt(span)
    rows = []
    for j, pair in enumerate(pairs):
        S_t = S_lo * span ** (j / (K - 1))
        rho = (pair[0] - leak) / (p["f_max"] * theta_of(S_t, p))
        if not (0.0 < rho <= 1.0):
            rows.append(dict(name=pair[1], S_t=S_t, rho=rho, w=np.nan,
                             always=np.nan, never=np.nan, reason="rho out of range"))
            continue
        Sc = commit_distribution(pair, rho, p, sigma, n_cells, rng, gates, ugrid)
        w, fa, fn = rung_width(Sc)
        rows.append(dict(name=pair[1], S_t=S_t, rho=rho, w=w,
                         always=fa, never=fn, reason=""))
    return rows


# ------------------------------------------------- open-loop fit sensitivity
def n_sensitivity(gates, family, ugrid, selected, scales):
    """The bistability condition rests on n_X, which Cello fits open-loop, one
    gate at a time. A gate's effective cooperativity inside mutual repression
    need not match that fit, so the enumeration is only as good as n_X. Two
    tests: rescale every n in the library and recount, and for each selected
    rung find how far its own n can fall before the pair stops being bistable.
    """
    counts = []
    for sc in scales:
        g2 = {k: dict(v, n=v["n"] * sc) for k, v in gates.items()}
        best = bistable_pairs(g2, family, ugrid)
        m = max_matching(list(best.keys()), {k: v[0] for k, v in best.items()})
        counts.append({"n_scale": sc, "bistable_pairs": len(best),
                       "K_avail": len(m)})

    margins = []
    for fc, name, gx, gy in selected:
        lo, hi = 0.2, 1.0
        for _ in range(34):                       # bisect on the scale factor
            mid = 0.5 * (lo + hi)
            pA = dict(gates[gx], n=gates[gx]["n"] * mid)
            pB = dict(gates[gy], n=gates[gy]["n"] * mid)
            if commit_threshold_rpu(pA, pB, ugrid) is None:
                lo = mid
            else:
                hi = mid
        margins.append({"pair": name, "loses_bistability_at_n_scale": round(hi, 3),
                        "margin": round(1.0 - hi, 3)})
    return counts, margins


def figure_nsens(counts, margins, path):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    sc = [c["n_scale"] for c in counts]
    a1.plot(sc, [c["bistable_pairs"] for c in counts], "o-", color="0.45",
            label="bistable pairs")
    a1.set_xlabel(r"all $n_X$ scaled by")
    a1.set_ylabel("bistable pairs", color="0.45")
    a1b = a1.twinx()
    a1b.plot(sc, [c["K_avail"] for c in counts], "s-", color="C0")
    a1b.set_ylabel(r"$K_{\rm avail}$", color="C0")
    a1b.set_ylim(0, 7)
    a1.axvline(1.0, color="C3", lw=1.0, ls=":")
    a1.set_title("Enumeration against the open-loop fit")
    names = [m["pair"] for m in margins]
    vals = [100 * m["margin"] for m in margins]
    order = np.argsort(vals)
    a2.barh([names[i] for i in order], [vals[i] for i in order], color="C0")
    a2.set_xlabel(r"margin in $n_X$ before bistability is lost (%)")
    a2.set_title("Cooperativity each rung can spare")
    a2.tick_params(axis="y", labelsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------- figures
def figure_rungs(best, selected, p, path):
    fc_all = np.array(sorted(v[0] for v in best.values()))
    sel_fc = np.array(sorted(s[0] for s in selected))
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    ax.semilogy(np.arange(1, len(fc_all) + 1), fc_all, "o", ms=4,
                color="0.65", label=f"bistable family pairs (n={len(fc_all)})")
    pos = [int(np.where(np.isclose(fc_all, v))[0][0]) + 1 for v in sel_fc]
    ax.semilogy(pos, sel_fc, "o", ms=7, mfc="none", mew=1.6, color="C0",
                label=f"largest disjoint set (n={len(sel_fc)})")
    ax.axhline(p["f_0"], color="C3", lw=1.2, ls="--",
               label=f"promoter leak $f_0$ = {p['f_0']:g} RPU")
    ax.set_xlabel("pair, ordered by commit threshold")
    ax.set_ylabel(r"$f_{\rm crit}$  (RPU)")
    ax.set_title("Commit thresholds available from Cello Eco1C1G1T1")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def figure_width(sig, per_rung, readable, target_w, path):
    """Left: each rung's width as variation grows, with gaps where the rung
    stops being readable at all. Right: how many rungs are left."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.2))
    for name, ws in per_rung:
        ws = np.array(ws, dtype=float)
        ok = np.isfinite(ws)
        a1.plot(np.array(sig)[ok], ws[ok], "o-", ms=4, lw=1.2, label=name)
    a1.axhline(target_w, color="C3", lw=1.4, ls="--")
    a1.text(sig[0], target_w * 1.06, f"M2 requirement  $w \\leq$ {target_w:g}",
            color="C3", fontsize=8, va="bottom")
    a1.set_xlabel(r"cell-to-cell variation  $\sigma$")
    a1.set_ylabel(r"rung width  $w$")
    a1.set_title("Width of each rung (gaps: rung unreadable)")
    a1.legend(frameon=False, fontsize=6.5, ncol=2)
    a2.plot(sig, readable, "s-", color="C1")
    a2.axhline(len(per_rung), color="0.6", lw=1.0, ls=":")
    a2.text(sig[-1], len(per_rung) + 0.08, "all rungs", ha="right",
            fontsize=8, color="0.4")
    a2.set_xlabel(r"cell-to-cell variation  $\sigma$")
    a2.set_ylabel("rungs that can be read")
    a2.set_ylim(-0.3, len(per_rung) + 0.6)
    a2.set_title("How many rungs survive")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# -------------------------------------------------------------------- main
def main():
    OUT.mkdir(exist_ok=True)
    p = load_parameters()
    gates, family = load_gates()
    ugrid = np.logspace(-4, 1.4, int(p["u_grid_points"]))
    N = int(p["n_cells"])

    best = bistable_pairs(gates, family, ugrid)
    matching = max_matching(list(best.keys()),
                            {k: v[0] for k, v in best.items()})
    selected = sorted(
        [(best[tuple(sorted(e))][0], f"{e[0]}/{e[1]}",
          best[tuple(sorted(e))][1], best[tuple(sorted(e))][2]) for e in matching]
    )
    K_avail = len(selected)

    numbers = {
        "enumeration": {
            "gates_including_rbs_variants": len(gates),
            "orthogonal_repressor_families": len(set(family.values())),
            "cross_family_pairs_tested": len(list(itertools.combinations(
                sorted(set(family.values())), 2))),
            "bistable_family_pairs": len(best),
            "K_avail_largest_disjoint_set": K_avail,
            "f_crit_min_rpu": round(min(v[0] for v in best.values()), 5),
            "f_crit_max_rpu": round(max(v[0] for v in best.values()), 5),
            "rungs": [{"pair": s[1], "gates": f"{s[2]}->{s[3]}",
                       "f_crit_rpu": round(s[0], 5)} for s in selected],
        }
    }

    # headline: the M2 nominal case
    nominal = ladder(selected, p, p["Sigma_target"], p["f_0"], p["sigma"],
                     N, int(p["seed"]), gates, ugrid)
    fin = [r["w"] for r in nominal if np.isfinite(r["w"])]
    numbers["m2_nominal"] = {
        "Sigma": p["Sigma_target"], "leak_rpu": p["f_0"], "sigma": p["sigma"],
        "target_w": p["w_target"],
        "rungs_readable": len(fin), "rungs_total": K_avail,
        "worst_w_among_readable": round(max(fin), 3) if fin else None,
        "verdict": "pass" if (len(fin) == K_avail and max(fin) <= p["w_target"]) else "fail",
        "per_rung": [{"pair": r["name"], "S_target_uM": round(r["S_t"], 5),
                      "rho": round(r["rho"], 5) if np.isfinite(r["rho"]) else None,
                      "w": round(r["w"], 3) if np.isfinite(r["w"]) else None,
                      "frac_commits_with_no_signal": round(r["always"], 3)
                      if np.isfinite(r["always"]) else None,
                      "frac_never_commits": round(r["never"], 3)
                      if np.isfinite(r["never"]) else None} for r in nominal],
    }

    # root cause: how much does f_crit itself vary?
    rng = np.random.default_rng(int(p["seed"]) + 1)
    amp = []
    for fc0, name, gx, gy in selected:
        pA, pB = gates[gx], gates[gy]
        col = lambda mu: mu * np.exp(rng.normal(0.0, 0.10, (N, 1)))
        yA, KA, yB, KB = col(pA["ymax"]), col(pA["K"]), col(pB["ymax"]), col(pB["K"])
        u = ugrid[None, :]
        phi = u - gate(gate(u, yA, pA["ymin"], KA, pA["n"]),
                       yB, pB["ymin"], KB, pB["n"])
        s = np.sign(np.diff(phi, axis=1))
        up = (s[:, :-1] > 0) & (s[:, 1:] < 0)
        has = up.any(axis=1)
        v = phi[np.arange(N), np.argmax(up, axis=1) + 1][has]
        amp.append({"pair": name, "f_crit_rpu": round(fc0, 4),
                    "cv_in": 0.10, "cv_f_crit": round(float(np.std(v) / np.mean(v)), 3),
                    "amplification": round(float(np.std(v) / np.mean(v)) / 0.10, 2),
                    "frac_lost_bistability": round(float(1 - has.mean()), 3)})
    numbers["root_cause_noise_amplification"] = amp

    # sweeps
    sig_grid = [0.025, 0.05, 0.075, 0.10, 0.15, 0.20, 0.30]
    worst, readable, per_rung = [], [], {r[1]: [] for r in selected}
    for sg in sig_grid:
        rows = ladder(selected, p, p["Sigma_relaxed"], p["f_0_low"], sg,
                      int(p["n_cells_sweep"]), int(p["seed"]) + 2, gates, ugrid)
        for r in rows:
            per_rung[r["name"]].append(r["w"])
        f = [r["w"] for r in rows if np.isfinite(r["w"])]
        readable.append(len(f))
        worst.append(max(f) if f else np.nan)
    numbers["sweep_sigma"] = {"Sigma": p["Sigma_relaxed"], "leak_rpu": p["f_0_low"],
                              "sigma": sig_grid,
                              "worst_w": [None if not np.isfinite(x) else round(x, 3)
                                          for x in worst],
                              "rungs_readable": readable,
                              "per_rung_w": {k: [None if not np.isfinite(x) else round(x, 3)
                                                 for x in v] for k, v in per_rung.items()}}

    span_grid = [3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]
    span_rows = []
    for sp in span_grid:
        rows = ladder(selected, p, sp, p["f_0_low"], p["sigma_low"],
                      int(p["n_cells_sweep"]), int(p["seed"]) + 3, gates, ugrid)
        f = [r["w"] for r in rows if np.isfinite(r["w"])]
        span_rows.append({"Sigma": sp, "rungs_readable": len(f),
                          "worst_w_among_readable": round(max(f), 3) if f else None,
                          "all_rungs_readable": len(f) == K_avail})
    numbers["sweep_span"] = {"leak_rpu": p["f_0_low"], "sigma": p["sigma_low"],
                             "rows": span_rows}

    passing = [r for r in span_rows if r["all_rungs_readable"]
               and r["worst_w_among_readable"] <= p["w_target"]]
    numbers["largest_span_meeting_target"] = (max(r["Sigma"] for r in passing)
                                              if passing else None)

    n_scales = [0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.3]
    n_counts, n_margins = n_sensitivity(gates, family, ugrid, selected, n_scales)
    numbers["open_loop_fit_sensitivity"] = {
        "why": ("Cello fits n_X open-loop, one gate at a time, at steady state; "
                "effective cooperativity inside mutual repression need not match it"),
        "rescale_all_n": n_counts, "per_rung_margin": n_margins}

    figure_nsens(n_counts, n_margins, OUT / "nsens.png")
    figure_rungs(best, selected, p, OUT / "rungs.png")
    figure_width(sig_grid, [(k, v) for k, v in per_rung.items()], readable,
                 p["w_target"], OUT / "width.png")
    (OUT / "numbers.json").write_text(json.dumps(numbers, indent=2) + "\n")

    print(json.dumps({k: numbers[k] for k in
                      ["enumeration", "m2_nominal", "largest_span_meeting_target"]},
                     indent=2)[:2600])


if __name__ == "__main__":
    main()
