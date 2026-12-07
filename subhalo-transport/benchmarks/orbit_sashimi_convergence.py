#!/usr/bin/env python3
"""Numerical controls for the orbital/SASHIMI distribution comparison."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
from subhalo_transport.orbital_cosmological_response import accretion_source,project_source,as_weighted_population
from subhalo_transport.distribution_comparison import compare_populations
from subhalo_transport.response_interpolation import transport_barycenter,moment_barycenter
from compare_orbit_sashimi import MASS_EDGES,V_EDGES,R_EDGES,abundance_table,write_json,source_parameters

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=ROOT/"results/orbit_sashimi")
    args=p.parse_args();base=args.root;out=base/"numerical_controls";out.mkdir(exist_ok=True)
    banks={name:json.loads((base/f"banks/{name}/bank.json").read_text()) for name in ("full","refined")}
    native={name:json.loads((base/f"reference/{name}/reference_metadata.json").read_text()) for name in ("refined","twice_refined")}
    source={name:accretion_source(**source_parameters(meta)) for name,meta in native.items()}
    full=project_source(banks["refined"],source["refined"])
    primary=as_weighted_population(full)
    result={"comparison_orientation":"reference is the higher-resolution result; model is the tested approximation",
            "coarse_bank":banks["full"]["configuration"],"fine_bank":banks["refined"]["configuration"],
            "primary_abundance":abundance_table(primary),"controls":{}}

    def compare(name,ref,mod,meaning):
        c=compare_populations(ref,mod,MASS_EDGES,V_EDGES,R_EDGES,resolved_mass_cuts=(0.,1e6,1e8),
                              conditional_mass_edges=10.**np.arange(2.,10.001,.5))
        c.save(out/name)
        result["controls"][name]={"meaning":meaning,"reference_abundance":abundance_table(ref),
                                  "model_abundance":abundance_table(mod),"comparison":c.summary}
        print(name,c.summary["selections"][1]["joint_histogram"]["shape_total_variation"],flush=True)

    coarse=project_source(banks["full"],source["refined"])
    compare("response_grid",primary,as_weighted_population(coarse),
            "Combined z/c response-grid and eta3-to5 refinement at identical EPS source. Held-out direct controls separate those effects.")
    transport_primary=as_weighted_population(transport_barycenter(full))
    compare("transport_response_grid",transport_primary,as_weighted_population(transport_barycenter(coarse)),
            "Recommended log-transport interpolation on both grids; combined z/c response-grid and eta3-to5 refinement at identical EPS source.")
    del coarse
    transported=transport_barycenter(full)
    compare("log_transport",primary,as_weighted_population(transported),
            "Log-observable point barycenter versus positive kernel mixing; changes linear first moments. A numerical alternative, not a physical model change.")
    del transported
    compare("moment_interpolant",transport_primary,as_weighted_population(moment_barycenter(full)),
            "Arithmetic m,rmax,Mpeak barycenter versus log transport; preserves mass/radius moments of the original mixture.")
    finer=project_source(banks["refined"],source["twice_refined"])
    compare("source_grid",as_weighted_population(finer),primary,
            "Identical orbital bank; source dz0.1,Nmass128 versus dz0.05,Nmass256 on the same z=[0.2,4] support. Concentration order remains3.")
    compare("transport_source_grid",as_weighted_population(transport_barycenter(finer)),transport_primary,
            "Recommended log transport on the same orbital bank; source dz0.1,Nmass128 versus dz0.05,Nmass256, identical infall support.")
    del finer
    write_json(out/"summary.json",result)


if __name__=="__main__":main()
