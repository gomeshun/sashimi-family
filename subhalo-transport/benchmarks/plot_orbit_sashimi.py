#!/usr/bin/env python3
"""Render spatially marginalized comparisons from saved counts only.

Input directories contain comparison.json/comparison.npz written by
distribution_comparison.PopulationComparison. No physical trajectory or
reference-program calculations occur while plotting.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, SymLogNorm
from matplotlib.ticker import FuncFormatter, LogLocator
import numpy as np

COLORS = ("#e07a2d", "#217f83", "#a75c91", "#746bb2", "#9a7b32", "#39814a")
REFERENCE_COLOR = "#33465f"
LINESTYLES = ("-", "--", ":", "-.")


def load_comparison(directory):
    root = Path(directory)
    summary = json.loads((root/"comparison.json").read_text())
    with np.load(root/"comparison.npz") as stored:
        arrays = {name: stored[name] for name in stored.files}
    return summary, arrays


def _selection_text(arrays, index):
    value = float(arrays["resolved_mass_cuts_msun"][index])
    if value == 0:
        return "all final masses"
    power = int(np.floor(np.log10(value)))
    coefficient = value/10.**power
    number = rf"10^{{{power}}}" if np.isclose(coefficient, 1.) else rf"{coefficient:g}\times10^{{{power}}}"
    return rf"final $m\geq {number}\,M_\odot$"


def _prefix(index):
    return f"cut_{index:02d}_"


def _positive(values):
    return np.ma.masked_less_equal(np.asarray(values), 0.)


def _safe_ratio(numerator, denominator):
    result = np.full(np.broadcast_shapes(np.shape(numerator), np.shape(denominator)), np.nan)
    np.divide(numerator, denominator, out=result, where=np.asarray(denominator) > 0)
    return result


def mass_function_figure(comparisons, destination, *, cut_index=0,
                         reference_label="SASHIMI-C", title=None):
    """Overlay (label, arrays) models against one common absolute reference."""
    comparisons = list(comparisons)
    if not comparisons: raise ValueError("Provide at least one comparison")
    label0, base = comparisons[0]
    prefix = _prefix(cut_index)
    edges = base["mass_edges_msun"]
    minimum_mass = float(base["resolved_mass_cuts_msun"][cut_index])
    lower_plot_mass = max(float(edges[0]), minimum_mass)
    centers = np.sqrt(edges[:-1]*edges[1:])
    ref = base[prefix+"ref_mass_density"]
    ref_cumulative = base[prefix+"ref_cumulative_above"]
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.3), sharex="col",
                             gridspec_kw={"height_ratios": (2.5, 1)}, layout="constrained")
    axes[0,0].stairs(_positive(ref), edges, color=REFERENCE_COLOR, lw=2.2, label=reference_label)
    axes[0,1].plot(edges, _positive(ref_cumulative), color=REFERENCE_COLOR, lw=2.2, label=reference_label)
    for k, (label, arrays) in enumerate(comparisons):
        if not np.array_equal(edges, arrays["mass_edges_msun"]):
            raise ValueError("Overlay mass-function comparisons must use identical bin edges")
        if not np.allclose(base[prefix+"ref_mass_counts"], arrays[prefix+"ref_mass_counts"], rtol=1e-10, atol=1e-12):
            raise ValueError("An overlay requires the same absolute reference population")
        color = COLORS[k % len(COLORS)]
        linestyle = LINESTYLES[k % len(LINESTYLES)]
        model = arrays[prefix+"model_mass_density"]
        cumulative = arrays[prefix+"model_cumulative_above"]
        axes[0,0].stairs(_positive(model), edges, color=color, lw=1.9 if k == 0 else 1.6, ls=linestyle, label=label)
        axes[0,1].plot(edges, _positive(cumulative), color=color, lw=1.9 if k == 0 else 1.6, ls=linestyle, label=label)
        axes[1,0].plot(centers, _safe_ratio(model, ref), marker=".", ls=linestyle, ms=3, lw=1.1, color=color)
        axes[1,1].plot(edges, _safe_ratio(cumulative, ref_cumulative), color=color, lw=1.3, ls=linestyle)
    for ax in axes[0]:
        ax.set(xscale="log", yscale="log", xlim=(lower_plot_mass, edges[-1]))
        ax.grid(alpha=.16, which="major")
    for ax in axes[1]:
        ax.set(xscale="log", xlim=(lower_plot_mass, edges[-1]), xlabel=r"Final bound mass $m$ [$M_\odot$]",
               ylabel="Model / reference")
        ax.axhline(1., lw=.9, color=".5", ls="--")
        ax.grid(alpha=.16)
    axes[0,0].set(ylabel=r"$dN/d\log_{10}m$ per host", title="Absolute subhalo mass function")
    axes[0,1].set(ylabel=r"$N(m'\geq m)$ per host", title="Cumulative abundance, including overflow")
    axes[0,0].legend(fontsize=8, loc="best")
    axes[1,0].text(.02, .04, "Ratios shown where reference bins are populated", transform=axes[1,0].transAxes,
                    fontsize=7.5, color=".35")
    fig.suptitle((title or "Orbit-response population versus SASHIMI: spatially marginalized")
                 +"\n"+_selection_text(base, cut_index), fontsize=12)
    fig.savefig(destination, dpi=190, bbox_inches="tight")
    plt.close(fig)


def _common_norm(first, second):
    positive = np.r_[first[first > 0], second[second > 0]]
    if len(positive) == 0:
        return LogNorm(1e-8, 1.)
    vmax = float(positive.max())
    vmin = max(float(positive.min()), vmax*1e-7)
    if vmin >= vmax: vmin = vmax/10.
    return LogNorm(vmin=vmin, vmax=vmax)


def _occupied_limits(reference, model, velocity_edges, radius_edges):
    """One-bin padding around the union of occupied finite bins."""
    vi, ri = np.nonzero((reference > 0) | (model > 0))
    if len(vi) == 0:
        return (velocity_edges[0], velocity_edges[-1]), (radius_edges[0], radius_edges[-1])
    vlo = max(0, int(vi.min())-1)
    vhi = min(len(velocity_edges)-1, int(vi.max())+2)
    rlo = max(0, int(ri.min())-1)
    rhi = min(len(radius_edges)-1, int(ri.max())+2)
    return (velocity_edges[vlo], velocity_edges[vhi]), (radius_edges[rlo], radius_edges[rhi])


def joint_figure(arrays, destination, *, cut_index=0, model_label="Independent orbital response",
                 reference_label="SASHIMI-C", title=None):
    """Show absolute abundance and normalized shape on separately labelled rows."""
    prefix = _prefix(cut_index)
    ve, re = arrays["vmax_edges_km_s"], arrays["rmax_edges_kpc"]
    reference = arrays[prefix+"ref_joint_density"]
    model = arrays[prefix+"model_joint_density"]
    vlimits, rlimits = _occupied_limits(reference, model, ve, re)
    nr = float(arrays[prefix+"ref_surviving_number"])
    nm = float(arrays[prefix+"model_surviving_number"])
    ref_shape = reference/nr if nr > 0 else np.zeros_like(reference)
    mod_shape = model/nm if nm > 0 else np.zeros_like(model)
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.5), sharex=True, sharey=True, layout="constrained")
    for row, (ref, mod) in enumerate(((reference, model), (ref_shape, mod_shape))):
        norm = _common_norm(ref, mod)
        for col, data in enumerate((ref, mod)):
            mesh = axes[row,col].pcolormesh(ve, re, _positive(data.T), shading="flat", cmap="viridis", norm=norm,
                                           rasterized=True)
        units = r"$d^2N/(d\log_{10}V\,d\log_{10}r)$ per host" if row == 0 else r"$d^2P/(d\log_{10}V\,d\log_{10}r)$"
        fig.colorbar(mesh, ax=axes[row,:2], label=units, shrink=.82)
        delta = mod-ref
        maximum = max(float(np.max(np.abs(delta))), 1e-12)
        linear_threshold = maximum*1e-3
        error = axes[row,2].pcolormesh(ve, re, np.ma.masked_where(delta.T == 0, delta.T), shading="flat", cmap="RdBu_r",
                                       norm=SymLogNorm(linthresh=linear_threshold, vmin=-maximum, vmax=maximum, base=10),
                                       rasterized=True)
        tick_powers = np.arange(np.ceil(np.log10(2*linear_threshold)), np.floor(np.log10(maximum))+1)
        positive_ticks = 10.**tick_powers
        difference_ticks = np.r_[-positive_ticks[::-1], 0., positive_ticks]
        fig.colorbar(error, ax=axes[row,2], label="Signed model minus reference", shrink=.82,
                     ticks=difference_ticks)
        for ax in axes[row]:
            ax.set(xscale="log", yscale="log", xlabel=r"$V_{\max}$ [km/s]", ylabel=r"$r_{\max}$ [kpc]",
                   xlim=vlimits, ylim=rlimits)
            ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1., 2., 5.), numticks=12))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda value, position: f"{value:g}"))
        axes[row,0].set_title(reference_label+(" — absolute" if row == 0 else " — shape"), fontsize=10)
        axes[row,1].set_title(model_label+(" — absolute" if row == 0 else " — shape"), fontsize=10)
        axes[row,2].set_title("Abundance-density difference" if row == 0 else "Conditional-shape difference", fontsize=10)
    def tail_number(counts):
        return float(counts[0].sum()+counts[-1].sum()
                     +counts[1:-1,0].sum()+counts[1:-1,-1].sum())
    tail_r = tail_number(arrays[prefix+"ref_joint_counts"])
    tail_m = tail_number(arrays[prefix+"model_joint_counts"])
    fig.suptitle((title or r"$V_{\max}$–$r_{\max}$ map after integrating out spatial coordinates")
                 +"\n"+_selection_text(arrays, cut_index)
                 +f"; expected N: reference {nr:.5g}, model {nm:.5g}", fontsize=12)
    fig.supxlabel(f"All populated finite bins are shown with common limits. Outside stored bounds: reference N={tail_r:.3g}, model N={tail_m:.3g}.\n"
                   "White abundance cells have zero quadrature weight; fine-bin occupancy depends on quadrature resolution.", fontsize=8, color=".3")
    fig.savefig(destination, dpi=190, bbox_inches="tight")
    plt.close(fig)


def conditional_structure_figure(comparisons, destination, *, cut_index=0,
                                 reference_label="SASHIMI-C", title=None):
    comparisons = list(comparisons)
    prefix = _prefix(cut_index)
    base = comparisons[0][1]
    edges = base["conditional_mass_edges_msun"]
    minimum_mass = float(base["resolved_mass_cuts_msun"][cut_index])
    lower_plot_mass = max(float(edges[0]), minimum_mass)
    mass = np.sqrt(edges[:-1]*edges[1:])
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.1), sharex="col", layout="constrained",
                             gridspec_kw={"height_ratios": (2.5, 1.)})
    for col, (field, ylabel) in enumerate((("vmax_quantiles_km_s", r"$V_{\max}$ [km/s]"),
                                          ("rmax_quantiles_kpc", r"$r_{\max}$ [kpc]"))):
        ref = base[prefix+"ref_conditional_"+field]
        axes[0,col].plot(mass, ref[:,1], color=REFERENCE_COLOR, lw=2, label=reference_label)
        axes[0,col].fill_between(mass, ref[:,0], ref[:,2], color=REFERENCE_COLOR, alpha=.12)
        for k, (label, arrays) in enumerate(comparisons):
            if not np.array_equal(edges, arrays["conditional_mass_edges_msun"]):
                raise ValueError("Structural overlays require identical final-mass bins")
            data = arrays[prefix+"model_conditional_"+field]
            color = COLORS[k % len(COLORS)]
            linestyle = LINESTYLES[k % len(LINESTYLES)]
            axes[0,col].plot(mass, data[:,1], color=color, lw=1.7, ls=linestyle, label=label)
            axes[0,col].fill_between(mass, data[:,0], data[:,2], color=color, alpha=.12)
            axes[1,col].plot(mass, _safe_ratio(data[:,1], ref[:,1]), color=color, lw=1.3, ls=linestyle)
        axes[0,col].set(xscale="log", yscale="log", ylabel=ylabel, xlim=(lower_plot_mass, edges[-1]),
                        title="Number-weighted median and 16–84% population range")
        axes[1,col].set(xscale="log", xlim=(lower_plot_mass, edges[-1]), xlabel=r"Final bound mass $m$ [$M_\odot$]", ylabel="Median / reference")
        axes[1,col].axhline(1, color=".5", ls="--", lw=.9)
    for ax in axes.ravel(): ax.grid(alpha=.15)
    axes[0,0].legend(fontsize=8)
    fig.suptitle((title or "Internal structure at matched final bound mass")
                 +"\n"+_selection_text(base, cut_index)+"; bands describe predicted spread, not measurement uncertainty", fontsize=11)
    fig.savefig(destination, dpi=190, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model-label", default="Independent orbital response")
    parser.add_argument("--reference-label", default="SASHIMI-C")
    parser.add_argument("--cut-index", type=int, default=0)
    parser.add_argument("--overlay", action="append", default=[], metavar="LABEL=DIRECTORY")
    parser.add_argument("--mass-overlay", action="append", default=[], metavar="LABEL=DIRECTORY",
                        help="Add an ablation only to the SHMF/cumulative figure")
    parser.add_argument("--structure-overlay", action="append", default=[], metavar="LABEL=DIRECTORY",
                        help="Add a structural diagnostic only to the fixed-mass figure")
    args = parser.parse_args()
    summary, arrays = load_comparison(args.comparison)
    if not 0 <= args.cut_index < len(arrays["resolved_mass_cuts_msun"]):
        raise ValueError("cut-index is outside the stored comparison selections")
    def overlays(specs):
        result = []
        for spec in specs:
            label, directory = spec.split("=",1)
            result.append((label, load_comparison(directory)[1]))
        return result
    comparisons = [(args.model_label, arrays)]+overlays(args.overlay)
    args.output.mkdir(parents=True, exist_ok=True)
    mass_function_figure(comparisons+overlays(args.mass_overlay), args.output/"mass_function.png", cut_index=args.cut_index,
                         reference_label=args.reference_label)
    joint_figure(arrays, args.output/"vmax_rmax.png", cut_index=args.cut_index,
                 reference_label=args.reference_label, model_label=args.model_label)
    conditional_structure_figure(comparisons+overlays(args.structure_overlay), args.output/"structure_at_fixed_mass.png", cut_index=args.cut_index,
                                 reference_label=args.reference_label)
    print(json.dumps({"output": str(args.output), "selection": summary["selections"][args.cut_index]}, indent=2))


if __name__ == "__main__": main()
