#!/usr/bin/env python3
"""Compare independently evolved orbital distributions with native SASHIMI-C.

Only initial source prescriptions are common. Native evolved masses are
never inputs to the orbital response. Structural remapping retains the
orbital masses and is saved as an explicitly counterfactual diagnostic.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import platform
import time

import numpy as np
from scipy import sparse

from subhalo_transport.cosmological import CosmologicalModel
from subhalo_transport.cosmological_host import GrowingNFWHost
from subhalo_transport.orbital_cosmological_response import (
    accretion_source, project_source, as_weighted_population, compile_observable_operator)
from subhalo_transport.distribution_comparison import compare_populations, weighted_quantile
from subhalo_transport.observables import WeightedPopulation
from subhalo_transport.orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR
from subhalo_transport.response_interpolation import transport_barycenter

ROOT=Path(__file__).resolve().parents[1]
MASS_EDGES=10.**np.arange(2.,10.0001,.25)
V_EDGES=10.**np.arange(-1.,2.0001,.12)
R_EDGES=10.**np.arange(-3.,1.5001,.15)
CUTS=(0.,1e6,1e8)


def write_json(path,value):
    Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")


def load_npz(path):
    with np.load(path) as stored: return {key:stored[key] for key in stored.files}


def native_population(arrays,metadata,parameter_peaks=False):
    # Same physical constant and finite-profile peak definition in both models.
    key="parameter" if parameter_peaks else "physical"
    scale=np.sqrt((G_ORBIT/KM_S_TO_KPC_GYR**2)/metadata["G_kpc_kms2_msun"])
    return WeightedPopulation(arrays["mass_msun"],arrays[f"rmax_{key}_kpc"],
                              arrays[f"vmax_{key}_km_s"]*scale,
                              arrays["comparison_source_weight"],arrays["survival"])


def abundance_table(population):
    result=[]
    for cut in (0.,1e4,1e5,1e6,1e7,1e8,1e9):
        w=population.effective_weight*(population.mass_msun>=cut)
        quant=lambda x:weighted_quantile(x,w).tolist()
        result.append({"minimum_mass_msun":cut,"number":float(w.sum()),
                       "bound_mass_msun":float(w@population.mass_msun),
                       "vmax_quantiles_km_s":quant(population.vmax_km_s),
                       "rmax_quantiles_kpc":quant(population.rmax_kpc)})
    return result


def source_parameters(metadata):
    c=metadata["config"];common=metadata["common_support"]
    return dict(host_m200_msun=c["M0_msun"],z_obs=c["redshift"],
                z_min=common["requested_z_min"],z_max=common["requested_z_max"],
                dz=c["dz"],n_mass=c["N_ma"],logm_min=c["logmamin"],logm_max=c["logmamax"],
                n_concentration=c["N_herm"],sigma_logc=c["sigmalogc"],n_herm_eps=c["N_hermNa"])


def source_check(source,native):
    selected=native["comparison_source_mask"].astype(bool)
    checks={}
    for key in ("m200_acc_msun","mvir_acc_msun","z_acc","rs_acc_kpc","rhos_acc_msun_kpc3","weight"):
        other=native["comparison_source_weight"] if key=="weight" else native[key]
        other=other[selected]
        if source[key].shape!=other.shape: raise ValueError("Independent and reference source support differ")
        scale=np.maximum(np.abs(other),1e-300)
        checks[key]=float(np.max(np.abs(source[key]-other)/scale))
    if max(checks.values())>2e-11: raise RuntimeError("Common-source verification failed")
    return checks


def ledger(expanded,source_number):
    labels=("surviving","merged","disrupted","unresolved")
    counts=np.bincount(expanded["status_code"],weights=expanded["weight"],minlength=4)
    input_mass=np.bincount(expanded["status_code"],weights=expanded["weight"]*expanded["mvir_acc_msun"],minlength=4)
    result={name:{"number":float(n),"fraction_of_infall_number":float(n/counts.sum()),
                  "infall_mass_msun":float(m)} for name,n,m in zip(labels,counts,input_mass)}
    result["source_number"]=float(source_number)
    result["number_closure_relative_error"]=float((counts.sum()-source_number)/source_number)
    return result


def cohort_diagnostics(expanded,reference,source):
    # Both means include absorbed objects as zero surviving bound mass.
    idx=expanded["source_index"];live=expanded["survival"]
    expected_mass=np.bincount(idx,weights=expanded["response_fraction"]*live*expanded["mass_msun"],minlength=len(source["weight"]))
    probability=np.bincount(idx,weights=expanded["response_fraction"]*live,minlength=len(source["weight"]))
    rows=[]
    for za in np.unique(source["z_acc"]):
        mask=source["z_acc"]==za;w=source["weight"][mask];ma=source["mvir_acc_msun"][mask]
        rows.append({"z_acc":float(za),"infall_number":float(w.sum()),
                     "orbit_survival_probability":float(w@probability[mask]/w.sum()),
                     "orbit_number_weighted_retained_fraction":float(w@(expected_mass[mask]/ma)/w.sum()),
                     "reference_number_weighted_retained_fraction":float(w@(reference.mass_msun[mask]*reference.survival[mask]/ma)/w.sum())})
    return rows


def median_runtime(fn,repeats=9,loops=1):
    fn();samples=[]
    for _ in range(repeats):
        start=time.perf_counter()
        for _ in range(loops): fn()
        samples.append((time.perf_counter()-start)/loops)
    return {"median_s":float(np.median(samples)),"min_s":float(min(samples)),"samples_s":samples}


def benchmark_operator(bank,source,expanded,reference,source_kwargs,output,interpolation="mixture"):
    radius_edges=np.linspace(0.,450.,46)
    start=time.perf_counter()
    operator,opmeta=compile_observable_operator(expanded,len(source["weight"]),MASS_EDGES,V_EDGES,R_EDGES,radius_edges)
    compile_time=time.perf_counter()-start
    sparse.save_npz(output/"observable_operator.npz",operator)
    write_json(output/"observable_operator_metadata.json",opmeta)
    np.savez_compressed(output/"operator_edges.npz",mass_edges=MASS_EDGES,vmax_edges=V_EDGES,rmax_edges=R_EDGES,radius_edges=radius_edges)
    value=operator@source["weight"]
    mass_slice=slice(*opmeta["slices"]["mass"])
    expected=as_weighted_population(expanded).mass_function(MASS_EDGES).counts
    if not np.allclose(value[mass_slice],expected,rtol=4e-13,atol=2e-12):
        raise RuntimeError("Compiled operator and direct quadrature histograms differ")
    comparable=operator[opmeta["slices"]["mass"][0]:opmeta["slices"]["vmax_rmax"][1]]
    # Apply the identical cache opportunity to SASHIMI for a fair reuse comparison.
    n=len(reference.weight);col=np.arange(n)
    mb=np.searchsorted(MASS_EDGES,reference.mass_msun,side="right")
    vb=np.searchsorted(V_EDGES,reference.vmax_km_s,side="right")
    rb=np.searchsorted(R_EDGES,reference.rmax_kpc,side="right")
    nr=len(MASS_EDGES)+1;nj=(len(V_EDGES)+1)*(len(R_EDGES)+1)
    native_operator=sparse.coo_matrix((np.r_[reference.survival,reference.survival],
                    (np.r_[mb,nr+vb*(len(R_EDGES)+1)+rb],np.r_[col,col])),shape=(nr+nj,n)).tocsr()
    def projected(src):
        x=project_source(bank,src)
        return transport_barycenter(x) if interpolation=="transport" else x
    def all_distributions(x):
        p=as_weighted_population(x)
        return (p.mass_function(MASS_EDGES),p.vmax_rmax(V_EDGES,R_EDGES),
                p.histogram(("radius_kpc",),(radius_edges,)),
                p.histogram(("mass_msun","radius_kpc"),(MASS_EDGES,radius_edges)))
    out={"python":platform.python_version(),"numpy":np.__version__,"interpolation":interpolation,
         "source_cells":len(source["weight"]),"response_nodes":len(bank["nodes"]),
         "expanded_quadrature_components":len(expanded["weight"]),
         "offline_bank":bank["timing"],"operator_compile_s":compile_time,"operator":opmeta,
         "fresh_source":median_runtime(lambda:accretion_source(**source_kwargs),repeats=5),
         "existing_bank_projection":median_runtime(lambda:projected(source),repeats=5),
         "direct_four_histograms_from_components":median_runtime(lambda:all_distributions(expanded),repeats=5),
         "fresh_source_to_four_histograms_with_existing_bank":median_runtime(lambda:all_distributions(projected(accretion_source(**source_kwargs))),repeats=5),
         "prepared_all_observables":median_runtime(lambda:operator@source["weight"],loops=100),
         "prepared_mass_and_vmax_rmax":median_runtime(lambda:comparable@source["weight"],loops=100),
         "reference_prepared_mass_and_vmax_rmax":median_runtime(lambda:native_operator@reference.weight,loops=100),
         "scope":"prepared operations change only source counts on fixed cells and fixed physical response; fresh host/orbit physics needs a new bank",
         "cache_fairness":"the reference receives its own compiled mass-and-structure operator; compare cached with cached and fresh with fresh"}
    write_json(output/"performance.json",out)
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--bank",type=Path,default=ROOT/"results/orbit_sashimi/banks/full/bank.json")
    parser.add_argument("--reference",type=Path,default=ROOT/"results/orbit_sashimi/reference/refined")
    parser.add_argument("--no-heating-bank",type=Path)
    parser.add_argument("--output",type=Path,default=ROOT/"results/orbit_sashimi/comparison")
    parser.add_argument("--skip-performance",action="store_true")
    parser.add_argument("--interpolation",choices=("mixture","transport"),default="transport")
    args=parser.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True)
    bank=json.loads(args.bank.read_text());native=load_npz(args.reference/"reference_catalogue.npz")
    meta=json.loads((args.reference/"reference_metadata.json").read_text());kwargs=source_parameters(meta)
    start=time.perf_counter();source=accretion_source(**kwargs);source_time=time.perf_counter()-start
    validation=source_check(source,native)
    np.savez_compressed(out/"independent_accretion_source.npz",**source)
    np.savez_compressed(out/"bins.npz",mass=MASS_EDGES,vmax=V_EDGES,rmax=R_EDGES)
    reference=native_population(native,meta)
    selected=native["comparison_source_mask"].astype(bool)
    reference_common=WeightedPopulation(reference.mass_msun[selected],reference.rmax_kpc[selected],reference.vmax_km_s[selected],reference.weight[selected],reference.survival[selected])
    def selected_projection(x):
        return transport_barycenter(x) if args.interpolation=="transport" else x
    started=time.perf_counter();mixed=project_source(bank,source);expanded=selected_projection(mixed);projection_time=time.perf_counter()-started
    np.savez_compressed(out/"orbital_components.npz",**expanded)
    population=as_weighted_population(expanded)
    host=GrowingNFWHost(CosmologicalModel(),kwargs["host_m200_msun"],kwargs["z_max"],kwargs["z_obs"])
    rvir=host.final_host.virial_radius_kpc
    result={"source_parameters":kwargs,"source_validation_maximum_relative_errors":validation,
            "reference_metadata":meta,"bank_configuration":bank["configuration"],
            "physical_mass_loss":"each model's original independent prescription; no fitted matching or mass substitution",
            "interpolation":args.interpolation,
            "response_interpolation":"positive corner profiles in physical homology coordinates; optional log-observable barycenter within each source/eta/terminal state",
            "common_observables":"actual Vmax,rmax of finite retained profiles; common physical G",
            "rvir_observation_kpc":rvir,"source_one_call_s":source_time,"projection_one_call_s":projection_time,
            "reference":abundance_table(reference),"models":{},"ledgers":{"full":ledger(expanded,source["weight"].sum())},
            "cohorts":cohort_diagnostics(expanded,reference_common,source)}

    def compare(label,pop):
        calculation=compare_populations(reference,pop,MASS_EDGES,V_EDGES,R_EDGES,
                                        resolved_mass_cuts=CUTS,conditional_mass_edges=10.**np.arange(2.,10.001,.5))
        calculation.save(out/label)
        result["models"][label]={"abundances":abundance_table(pop),"comparison":calculation.summary}
        print(label,json.dumps({"N":pop.effective_weight.sum(),"M":pop.moment("mass_msun"),
               "N_gt_1e6":result["models"][label]["abundances"][3]["number"],
               "joint_TV_gt_1e6":calculation.summary["selections"][1]["joint_histogram"]["shape_total_variation"]}),flush=True)

    compare("full",population)
    if args.interpolation=="transport":
        compare("mixture_interpolation_diagnostic",as_weighted_population(mixed))
    else:
        compare("transport_interpolation_diagnostic",as_weighted_population(transport_barycenter(mixed)))
    del mixed
    compare("inside_rvir",as_weighted_population(expanded,radial_limit_kpc=rvir))
    compare("orbital_mass_empirical_structure",as_weighted_population(expanded,empirical_structure=True))
    df_off=selected_projection(project_source(bank,source,ignore_friction=True))
    compare("no_friction",as_weighted_population(df_off));result["ledgers"]["no_friction"]=ledger(df_off,source["weight"].sum())
    del df_off
    if args.no_heating_bank:
        noheat=json.loads(args.no_heating_bank.read_text());x=selected_projection(project_source(noheat,source))
        if noheat["configuration"]["axes"]!=bank["configuration"]["axes"]:
            raise ValueError("A physical heating ablation must use the same response grid")
        compare("no_heating",as_weighted_population(x));result["ledgers"]["no_heating"]=ledger(x,source["weight"].sum())
        result["no_heating_bank_configuration"]=noheat["configuration"]
        del x
    # Reweight exactly normalized alternate priors on the same eta quadrature.
    # Beta(2,3)/Beta(2,2)=2(1-eta), Beta(3,2)/Beta(2,2)=2eta.
    for label,factor in (("radial_prior",2*(1-expanded["eta"])),("circular_prior",2*expanded["eta"])):
        alternative={**expanded,"weight":expanded["weight"]*factor}
        compare(label,as_weighted_population(alternative))
    convention=compare_populations(reference,native_population(native,meta,True),MASS_EDGES,V_EDGES,R_EDGES,resolved_mass_cuts=CUTS)
    convention.save(out/"native_peak_convention")
    result["native_peak_convention"]=convention.summary
    peak_fraction=expanded["vmax_km_s"]**2*expanded["rmax_kpc"]/(G_ORBIT/KM_S_TO_KPC_GYR**2*expanded["mass_msun"])
    result["physical_peak_check"]={"maximum_enclosed_peak_mass_fraction":float(peak_fraction.max()),
        "violating_components_above_roundoff":int(np.count_nonzero(peak_fraction>1+1e-10)),
        "criterion":"Vmax**2*rmax/G <= total retained mass, preserved by full-profile homology"}
    if not args.skip_performance:
        result["performance"]=benchmark_operator(bank,source,expanded,reference_common,kwargs,out,args.interpolation)
    write_json(out/"summary.json",result)
    print(out/"summary.json",flush=True)


if __name__=="__main__":main()
