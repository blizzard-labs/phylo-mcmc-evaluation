#!/usr/bin/env python3
"""Write the supplementary tables (S1-S4) from the clock-like rerun results.

Usage: python3 make_supp_tables.py   (run from this directory)
Reads ../clockrerun/results/*.csv and writes per_dataset_table.tex,
between_chain_table.tex, move_table.tex and diagnostics_table.tex.
"""
import csv
import math
import os
import statistics as st
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "clockrerun", "results")


def rows(name):
    with open(os.path.join(RES, name)) as f:
        return list(csv.DictReader(f))


def ds_label(d):
    return f"{d[:2]}/{d[2:]}"


def num(x, nd=0):
    v = float(x)
    if math.isinf(v):
        return r"$\infty$"
    if nd == 0:
        return f"{v:,.0f}"
    return f"{v:,.{nd}f}"


def ess(x):
    v = float(x)
    return f"{v:.1f}" if v < 10 else f"{v:,.0f}"


def rhat(x):
    v = float(x)
    if math.isinf(v) or v > 1e6:
        return r"$\infty$"
    return f"{v:.3f}" if v < 10 else f"{v:,.0f}"


sizes = {r["dataset"]: r for r in rows("dataset_sizes.csv")}
chains = rows("chains.csv")
c1 = {(r["dataset"], r["tool"]): r for r in chains if r["chain"] == "1"}
between = {(r["dataset"], r["tool"]): r for r in rows("between_chains.csv")}
datasets = sorted(sizes)

# S1: per-dataset, default-start chain.
out = [r"\footnotesize", r"\setlength{\tabcolsep}{5pt}",
       r"\begin{tabular}{lrrrrrrrrrrrrr}", r"\toprule",
       r" & & & \multicolumn{2}{c}{$N$} & \multicolumn{2}{c}{$U$} & \multicolumn{2}{c}{Topology ESS} & \multicolumn{2}{c}{SP recall (\%)} & \multicolumn{3}{c}{RF error}\\",
       r"\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(lr){10-11}\cmidrule(lr){12-14}",
       r"Dataset & Seqs & Cols & H & B & H & B & H & B & H & B & H & B & H start\\",
       r"\midrule"]
for d in datasets:
    h, b = c1[(d, "historian")], c1[(d, "baliphy")]
    dag = r"$^\dagger$" if h["frozen"] == "1" else ""
    out.append(" & ".join([
        ds_label(d) + dag, sizes[d]["n_seqs"], sizes[d]["true_columns"],
        num(h["samples"]), num(b["samples"]),
        num(h["distinct_topologies"]), num(b["distinct_topologies"]),
        ess(h["topology_ess"]), ess(b["topology_ess"]),
        f"{100*float(h['sp_recall']):.1f}", f"{100*float(b['sp_recall']):.1f}",
        f"{float(h['modal_rf']):.3f}", f"{float(b['modal_rf']):.3f}",
        f"{float(h['start_rf']):.3f}"]) + r"\\")
out += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(HERE, "per_dataset_table.tex"), "w").write("\n".join(out) + "\n")

# S2: between-chain agreement and pooled trees.
out = [r"\footnotesize", r"\setlength{\tabcolsep}{5pt}",
       r"\begin{tabular}{lrrrrrrcrrrr}", r"\toprule",
       r" & \multicolumn{2}{c}{ASDSF} & \multicolumn{2}{c}{$\hat R$, log-lik.} & \multicolumn{2}{c}{$\hat R$, topology} & Same mode & \multicolumn{2}{c}{RF, pooled mode} & \multicolumn{2}{c}{RF, pooled mean}\\",
       r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){9-10}\cmidrule(lr){11-12}",
       r"Dataset & H & B & H & B & H & B & H/B & H & B & H & B\\",
       r"\midrule"]
yn = {"1": "y", "0": "n", "True": "y", "False": "n"}
for d in datasets:
    h, b = between[(d, "historian")], between[(d, "baliphy")]
    out.append(" & ".join([
        ds_label(d), f"{float(h['asdsf']):.3f}", f"{float(b['asdsf']):.4f}",
        rhat(h["rhat_loglik"]), rhat(b["rhat_loglik"]),
        rhat(h["rhat_topology"]), rhat(b["rhat_topology"]),
        yn[h["chains_agree_on_modal_topology"]] + "/" + yn[b["chains_agree_on_modal_topology"]],
        f"{float(h['pooled_modal_rf']):.3f}", f"{float(b['pooled_modal_rf']):.3f}",
        f"{float(h['pooled_mean_rf']):.3f}", f"{float(b['pooled_mean_rf']):.3f}"]) + r"\\")
out += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(HERE, "between_chain_table.tex"), "w").write("\n".join(out) + "\n")

# S3: Historian move acceptance over all 80 chains.
moves = defaultdict(lambda: {"dec": 0, "acc": 0, "per": []})
per_chain = defaultdict(lambda: [0, 0])
for r in rows("historian_move_summary.csv"):
    k = (r["dataset"], r["chain"], r["move_type"])
    per_chain[k][0] += int(r["decided"])
    per_chain[k][1] += int(r["accepted"])
for (d, c, m), (dec, acc) in per_chain.items():
    moves[m]["dec"] += dec
    moves[m]["acc"] += acc
    if dec:
        moves[m]["per"].append(acc / dec)
order = ["Prune-and-regraft", "Node alignment", "Node height", "Rescale", "Branch alignment"]
names = {m: m for m in moves}
out = [r"\begin{tabular}{lrrrr}\toprule",
       r"Move & Decisions & Accepted & Pooled rate & Median per chain \\\midrule"]
for m in sorted(moves, key=lambda m: order.index(m) if m in order else 99):
    v = moves[m]
    out.append(f"{names[m]} & {v['dec']:,} & {v['acc']:,} & {100*v['acc']/v['dec']:.2f}\\% & {100*st.median(v['per']):.2f}\\% \\\\")
out[-1] += r"\bottomrule"
out.append(r"\end{tabular}")
open(os.path.join(HERE, "move_table.tex"), "w").write("\n".join(out) + "\n")

# S4: sampling diagnostics, medians over the 20 default-start chains.
extras = {(r["dataset"], r["tool"]): r for r in rows("chain_extras.csv") if r["chain"] == "1"}


def med(tool, src, key, scale=1.0):
    return st.median(float(src[(d, tool)][key]) * scale for d in datasets)


def pair(key, src, fmt, scale=1.0):
    return " & ".join(fmt(med(t, src, key, scale)) for t in ("historian", "baliphy"))


out = [r"\begin{tabular}{lrr}\toprule", r"Diagnostic & Historian & BAli-Phy \\\midrule",
       r"Saved samples $N$ & " + pair("samples", c1, lambda v: f"{v:,.1f}".replace(".0", "")) + r" \\",
       r"Topology ESS & " + pair("topology_ess", c1, lambda v: f"{v:.1f}" if v < 10 else f"{v:,.0f}") + r" \\",
       r"Distinct unrooted topologies & " + pair("distinct_topologies", c1, lambda v: f"{v:,.1f}".replace(".0", "")) + r" \\",
       r"Transition fraction (adjacent samples with different tree) & " + pair("topology_transition_fraction", extras, lambda v: f"{v:.2f}\\%", 100) + r" \\",
       r"Longest run on one topology (saved samples) & " + pair("longest_topology_run", extras, lambda v: f"{v:,.1f}".replace(".0", "")) + r" \\",
       r"Modal topology occupancy & " + pair("modal_topology_occupancy", extras, lambda v: f"{v:.1f}\\%", 100) + r" \\",
       r"Likelihood autocorrelation, lag 1 / lag 100 & "
       + " & ".join(f"{med(t, extras, 'loglik_acf_lag1'):.3f} / {med(t, extras, 'loglik_acf_lag100'):.3f}" for t in ("historian", "baliphy")) + r" \\",
       r"Likelihood ESS & " + pair("loglik_ess", c1, lambda v: f"{v:,.1f}" if v < 100 else f"{v:,.0f}") + r" \\\bottomrule",
       r"\end{tabular}"]
open(os.path.join(HERE, "diagnostics_table.tex"), "w").write("\n".join(out).replace(" -0.", " $-$0.") + "\n")
print("wrote per_dataset_table.tex, between_chain_table.tex, move_table.tex, diagnostics_table.tex")
