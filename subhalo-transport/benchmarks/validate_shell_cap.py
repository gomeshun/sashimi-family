#!/usr/bin/env python3
"""Convergence of orbital heating across the energy-bound mass cap.

This exercises trajectories that cross the first outer-shell escape energy,
rather than merely testing a profile identity. Heating-only and heat+stripping
are both integrated, with independent timestep/tolerance refinements. It records
monotonic physical mass, cumulative heat, retained mass cap, and raw constrained
coordinate overshoot in the dense numerical solution.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]


def validate(output, *, duration=3., samples=601):
    from subhalo_transport.orbital import SatelliteInitial,OrbitPhysics,evolve_orbit
    from subhalo_transport.orbital_profiles import IsothermalHost,G_ORBIT
    from subhalo_transport.orbital_shells import EnergyShellNFW
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    host=IsothermalHost(circular_velocity_km_s=200.,virial_radius_kpc=250.)
    initial=SatelliteInitial(name='cap_crossing',mass_msun=1e8,scale_radius_kpc=.5,
                             virial_radius_kpc=12.,position_kpc=(100.,0.,0.),
                             velocity_km_s=(0.,120.,0.),family='cap_validation')
    q_escape=G_ORBIT*initial.mass_msun/(2*initial.virial_radius_kpc**3)
    settings=[dict(name='coarse',rtol=1e-6,atol=1e-8,max_step=.04),
              dict(name='production_default',rtol=2e-7,atol=1e-9,max_step=.05),
              dict(name='standard',rtol=1e-8,atol=1e-10,max_step=.02),
              dict(name='fine',rtol=1e-10,atol=1e-12,max_step=.01)]
    cases=[];data={};all_gates=True
    for stripping in (False,True):
        case='heating_and_stripping' if stripping else 'heating_only'
        physics=OrbitPhysics(structure_model='shells',dynamical_friction=False,
             tidal_stripping=stripping,tidal_heating=True,heating_efficiency=5.3,
             merger_radius_fraction=0.,disruption_density_fraction=0.,
             resolution_mass_fraction=1e-12,extended_friction=False,recoil_correction=False)
        solutions=[]
        for setting in settings:
            t0=time.perf_counter()
            track=evolve_orbit(host,initial,duration,physics=physics,
                               rtol=setting['rtol'],atol=setting['atol'],max_step=setting['max_step'])
            elapsed=time.perf_counter()-t0
            end=track.terminal_age_gyr if track.terminal_age_gyr is not None else duration
            ages=np.linspace(0.,end,samples)
            states=[track.at(float(age),side='left') for age in ages]
            masses=np.array([r['mass_msun'] for r in states])
            qs=np.array([r['heating_q_gyr2'] for r in states])
            cap=np.array([track._system.structures[0].mass_limit(float(q))[0] for q in qs])
            j_dense=[]
            for segment in track._system.segments:
                probes=np.linspace(segment.start,segment.stop,max(33,int((segment.stop-segment.start)/.001)+1))
                j_dense.extend(np.asarray(segment.solution(probes))[6].tolist())
            max_j=max([0.]+j_dense)
            solution=dict(setting=setting,elapsed_seconds=elapsed,terminal_kind=track.terminal_kind,
                          terminal_age_gyr=track.terminal_age_gyr,
                          reached_energy_escape_cap=bool(qs[-1]>q_escape),
                          final_heat_to_first_escape=float(qs[-1]/q_escape),
                          final_mass_fraction=float(masses[-1]/initial.mass_msun),
                          max_mass_increase_fraction_infall=float(max(0.,np.max(np.diff(masses))/initial.mass_msun)),
                          max_heat_decrease=float(max(0.,-np.min(np.diff(qs)))),
                          maximum_raw_positive_cap_coordinate=float(max_j),
                          max_bound_mass_over_cap=float(np.max(masses/cap)),
                          integration_metadata=track.metadata.get('integration',{}),
                          metadata_diagnostics=track.metadata.get('diagnostics',{}))
            solutions.append((solution,ages,masses,qs,cap))
            prefix=case+'__'+setting['name']+'__'
            data.update({prefix+'age_gyr':ages,prefix+'mass_msun':masses,
                         prefix+'heat_q':qs,prefix+'energy_bound_mass_cap_msun':cap})
            print(json.dumps(dict(case=case,**solution)),flush=True)
        ref,ages_ref,m_ref,q_ref,_=solutions[-1]
        comparisons=[]
        for result,ages,mass,heat,_ in solutions[:-1]:
            end=min(ages[-1],ages_ref[-1]); mask=ages<=end
            mi=np.interp(ages[mask],ages_ref,m_ref);qi=np.interp(ages[mask],ages_ref,q_ref)
            comp=dict(setting=result['setting']['name'],
                      max_mass_difference_fraction_infall=float(np.max(np.abs(mass[mask]-mi))/initial.mass_msun),
                      max_mass_relative_difference=float(np.max(np.abs(mass[mask]-mi)/mi)),
                      max_heat_difference_fraction_final=float(np.max(np.abs(heat[mask]-qi))/q_ref[-1]),
                      same_terminal_kind=result['terminal_kind']==ref['terminal_kind'])
            comparisons.append(comp)
        by_name={s[0]['setting']['name']:s[0] for s in solutions}
        production=by_name['production_default']
        standard,fine=by_name['standard'],by_name['fine']
        coarse=by_name['coarse']
        reductions={}
        for key in ['maximum_raw_positive_cap_coordinate','max_mass_increase_fraction_infall']:
            if coarse[key]<1e-14:
                reductions[key]=None
            else:
                reductions[key]=float(coarse[key]/max(standard[key],1e-30))
        gates=dict(energy_cap_crossed=all(s[0]['reached_energy_escape_cap'] for s in solutions),
                   production_mass_upturn_within_accuracy=production['max_mass_increase_fraction_infall']<1e-6,
                   production_coordinate_overshoot_within_accuracy=production['maximum_raw_positive_cap_coordinate']<1e-6,
                   refined_mass_upturn_within_accuracy=all(s['max_mass_increase_fraction_infall']<1e-7 for s in [standard,fine]),
                   refined_coordinate_overshoot_within_accuracy=all(s['maximum_raw_positive_cap_coordinate']<1e-6 for s in [standard,fine]),
                   heat_monotonic_within_accuracy=all(s[0]['max_heat_decrease']<1e-10 for s in solutions),
                   physical_cap_respected=all(s[0]['max_bound_mass_over_cap']<1+2e-12 for s in solutions),
                   coarse_to_standard_reduction=all(value is None or value>10 for value in reductions.values()),
                   standard_to_fine_mass_converged=comparisons[-1]['max_mass_difference_fraction_infall']<1e-5,
                   event_class_consistent=all(c['same_terminal_kind'] for c in comparisons))
        all_gates=all_gates and all(gates.values())
        cases.append(dict(case=case,solutions=[s[0] for s in solutions],comparisons_to_fine=comparisons,gates=gates,
                          coarse_to_standard_error_reduction=reductions,
                          coarse_diagnostic=dict(claimed_production_accuracy=False,
                            raw_positive_coordinate=coarse['maximum_raw_positive_cap_coordinate'],
                            mass_upturn_fraction_infall=coarse['max_mass_increase_fraction_infall'])))
    source_paths=[ROOT/'src/subhalo_transport'/name for name in ['orbital.py','orbital_shells.py','orbital_profiles.py']]
    report=dict(schema_version=1,first_outer_shell_escape_q_gyr2=q_escape,
                duration_gyr=duration,samples_per_track=samples,
                acceptance_scope='Production default and refined solutions satisfy their stated targets. The coarse run diagnoses convergence and is not claimed to satisfy production accuracy.',
                numerical_monotonicity='Bounded dense-output mass upturns are reported explicitly; exact floating-point monotonicity is not asserted.',
                source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths},
                all_gates_passed=all_gates,cases=cases)
    (output/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savez_compressed(output/'validation_series.npz',**data)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'results/independent_orbits/shell_cap_validation')
    parser.add_argument('--duration',type=float,default=3.)
    args=parser.parse_args(); result=validate(args.output,duration=args.duration)
    print(json.dumps({'all_gates_passed':result['all_gates_passed']},indent=2))
    if not result['all_gates_passed']:
        raise SystemExit(1)

if __name__=='__main__':main()
