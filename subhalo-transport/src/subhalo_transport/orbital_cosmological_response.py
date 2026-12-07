"""Infall-conditioned independent orbital responses and positive source maps.

This module consumes initial source cells, never their evolved masses. Banks
are conditional on accretion redshift, concentration, infall mass ratio and
orbital circularity. The host history is fixed by the requested cosmology.
No age translation of a nonstationary host is assumed.
"""
from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, replace
import hashlib
import inspect
import itertools
import json
import math
from pathlib import Path
import time

import numpy as np
from scipy import sparse
from scipy.integrate import simpson
from numpy.polynomial.hermite import hermgauss

from .cosmological import CosmologicalModel, CosmologyParameters, nfw_f, inverse_nfw_f
from .cosmological_host import GrowingNFWHost
from .orbital import SatelliteInitial, OrbitPhysics, evolve_orbit
from .orbital_profiles import G_ORBIT, KM_S_TO_KPC_GYR, NFW_VMAX_X, nfw_mass_function
from .observables import WeightedPopulation


def accretion_source(*, host_m200_msun=1e12, z_obs=0., z_min=.2, z_max=4.,
                     dz=.1, n_mass=128, logm_min=6., logm_max=10.,
                     n_concentration=3, sigma_logc=.128, n_herm_eps=40,
                     cosmology=None):
    """Independent EPS initial number measure, with no post-infall evolution.

    The public SASHIMI-compatible positive source quadrature convention is
    explicit here; no native code or orbit-averaged mass-loss solve is called.
    """
    model=CosmologicalModel(cosmology=cosmology)
    if not (0 <= z_obs < z_max and z_obs < z_min < z_max and dz>0 and n_mass>=2
            and n_concentration>=1 and logm_min<logm_max and sigma_logc>=0):
        raise ValueError("Use physical source limits and positive quadrature orders")
    za=np.arange(z_obs+dz,z_max+dz,dz)
    za=za[(za>=z_min-1e-12)&(za<=z_max+1e-12)]
    if len(za)<2: raise ValueError("At least two accretion-redshift nodes are needed")
    m200=np.logspace(logm_min,logm_max,int(n_mass))
    ma=model.mvir_from_m200(m200[None,:],za[:,None])
    rvir=(3*ma/(4*np.pi*model.rhocrit0*model.expansion_squared(za[:,None])
                   *model.virial_overdensity(za[:,None])))**(1/3)
    r200=(3*m200[None,:]/(4*np.pi*200*model.rhocrit0*model.expansion_squared(za[:,None])))**(1/3)
    mean_c=model.concentration(m200[None,:],za[:,None])*rvir/r200
    xi,wi=hermgauss(int(n_concentration))
    c=10**(np.log10(mean_c[:,None,:])+np.sqrt(2)*sigma_logc*xi[None,:,None])
    rs=rvir[:,None,:]/c
    rho=ma[:,None,:]/(4*np.pi*rs**3*nfw_f(c))
    na=model.eps_source(m200,za,host_m200_msun,N_herm=n_herm_eps,Na_model=3)
    number=float(simpson(simpson(na,x=np.log(m200),axis=-1),x=np.log1p(za)))
    if number<0 or not np.isfinite(number): raise ValueError("Source number is invalid")
    counts=na/(1+za[:,None]);counts*=number/counts.sum() if counts.sum()>0 else 0.
    weight=counts[:,None,:]*wi[None,:,None]/np.sqrt(np.pi)
    flatten=lambda a:np.broadcast_to(a,rs.shape).copy().ravel()
    return {"m200_acc_msun":flatten(m200[None,None,:]),"mvir_acc_msun":flatten(ma[:,None,:]),
            "z_acc":flatten(za[:,None,None]),"concentration_acc":c.ravel(),
            "virial_radius_acc_kpc":flatten(rvir[:,None,:]),"rs_acc_kpc":rs.ravel(),
            "rhos_acc_msun_kpc3":rho.ravel(),"weight":weight.ravel()}


def circularity_quadrature(order=3):
    """Positive Gauss quadrature of declared p(eta)=6eta(1-eta), 0<eta<1.

    This is an explicit controlled orbit prior, not a fitted claim for every
    cosmological host. Orbit-prior sensitivity is measured separately.
    """
    if order < 2: raise ValueError("Use at least two circularity nodes")
    x,w = np.polynomial.legendre.leggauss(order)
    eta=(x+1)/2
    weights=w/2*6*eta*(1-eta)
    return eta, weights/weights.sum()


def _write(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")


def _one_response(task):
    config, index, coordinates = task
    za, concentration, mu, eta = coordinates
    model=CosmologicalModel(cosmology=CosmologyParameters(**config["cosmology"]))
    growing=GrowingNFWHost(model, config["host_m200_msun"], za, config["z_obs"])
    initial_host=growing.initial_host
    mode=config["host_mode"]
    host=growing if mode == "growing" else (growing.final_host if mode == "fixed_final" else initial_host)
    # Reference mass at mu=0 only fixes units; DF is exactly disabled there.
    mass=(1e-5 if mu == 0 else mu)*initial_host.mass_msun
    rho_vir=model.rhocrit0*model.expansion_squared(za)*model.virial_overdensity(za)
    rvir=(3*mass/(4*np.pi*rho_vir))**(1/3)
    radius=initial_host.virial_radius_kpc
    speed=math.sqrt(G_ORBIT*initial_host.mass_msun/radius)/KM_S_TO_KPC_GYR
    initial=SatelliteInitial(f"node_{index:05d}",mass,rvir/concentration,rvir,
                             (radius,0.,0.),(-math.sqrt(1-eta*eta)*speed,eta*speed,0.))
    physics=OrbitPhysics(**config["physics"])
    if mu == 0: physics=replace(physics,dynamical_friction=False)
    started=time.perf_counter()
    track=evolve_orbit(host,initial,growing.duration_gyr,physics=physics,**config["integration"])
    wall=time.perf_counter()-started
    start=track.at(0.,side="left")
    age=track.terminal_age_gyr if track.terminal_age_gyr is not None else growing.duration_gyr
    row=track.at(age,side="left")
    return {"index":index,"coordinates":list(coordinates),"status":track.terminal_kind,
            "terminal_age_gyr":track.terminal_age_gyr,"duration_gyr":growing.duration_gyr,
            "mass_fraction":row["mass_msun"]/mass,
            "vmax_ratio":row["vmax_km_s"]/start["vmax_km_s"],
            "rmax_ratio":row["rmax_kpc"]/start["rmax_kpc"],
            "radius_kpc":row["radius_kpc"],"radial_velocity_km_s":float(np.dot(row["position_kpc"],row["velocity_km_s"])/row["radius_kpc"]),
            "q_gyr2":row["heating_q_gyr2"],"nfev":track.metadata["integration"]["system_nfev"],
            "wall_s":wall,"maximum_cap_coordinate":track.metadata["integration"].get("max_positive_cap_log_coordinate",0.)}


def build_response_bank(output, *, z_nodes=(.2,.5,1.,2.,3.,4.),
                         concentration_nodes=(2.3,5.,10.,20.,45.),
                         mass_ratio_nodes=(0.,.001,.01,.15), circularity_order=3,
                         host_m200_msun=1e12,z_obs=0.,cosmology=None,physics=None,
                         host_mode="growing",rtol=2e-6,atol=1e-9,max_step=.1,workers=6):
    """Compute/reuse a reproducible sparse bank of representative trajectories."""
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    if host_mode not in ("growing","fixed_final","fixed_infall"): raise ValueError("Unknown host history mode")
    z,c,mu=map(lambda x:np.asarray(x,dtype=float),(z_nodes,concentration_nodes,mass_ratio_nodes))
    for axis in (z,c,mu):
        if len(axis)<2 or np.any(np.diff(axis)<=0): raise ValueError("Each response axis needs increasing nodes")
        if np.any(~np.isfinite(axis)): raise ValueError("Response nodes must be finite")
    if z[0]<=z_obs or c[0]<=0 or mu[0]<0: raise ValueError("Response nodes must have physical redshifts, concentrations and mass ratios")
    eta,ew=circularity_quadrature(circularity_order)
    selected_physics=physics or OrbitPhysics()
    if selected_physics.recoil_correction or selected_physics.resolution_mass_msun != 0:
        raise ValueError("Scale-aware banks require recoil_correction=False and resolution_mass_msun=0")
    config={"host_m200_msun":float(host_m200_msun),"z_obs":float(z_obs),"host_mode":host_mode,
            "cosmology":asdict(cosmology or CosmologyParameters()),"physics":asdict(selected_physics),
            "integration":{"rtol":rtol,"atol":atol,"max_step":max_step},
            "axes":{"z_acc":z.tolist(),"concentration":c.tolist(),"mass_ratio":mu.tolist(),"eta":eta.tolist()},
            "eta_weights":ew.tolist(),"orbit_prior":"Beta(2,2) circularity; speed Vvir at infall Rvir; inward radial component",
            "mass_scaling":"exact for DF-off at fixed concentration and accretion epoch; mass-ratio dependence retained for DF",
            "position_angles":"isotropic orientation in a spherical host; stored radial distribution suffices",
            "response_function_sha256":hashlib.sha256(inspect.getsource(_one_response).encode()).hexdigest(),
            "source_sha256":{name:hashlib.sha256((Path(__file__).parent/name).read_bytes()).hexdigest()
                             for name in ("orbital.py","orbital_profiles.py","orbital_shells.py","orbital_structure.py","cosmological_host.py","cosmological.py")}}
    fingerprint=hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest()
    config["fingerprint"]=fingerprint
    manifest=output/"configuration.json"
    if manifest.exists() and json.loads(manifest.read_text()).get("fingerprint") != fingerprint:
        raise ValueError("Existing response bank has different physics/numerics; choose a new output directory")
    _write(manifest,config)
    node_dir=output/"nodes";node_dir.mkdir(exist_ok=True)
    coords=list(itertools.product(z,c,mu,eta));results=[None]*len(coords);tasks=[]
    for i,point in enumerate(coords):
        path=node_dir/f"{i:05d}.json"
        if path.exists(): results[i]=json.loads(path.read_text())
        else: tasks.append((config,i,tuple(float(x) for x in point)))
    started=time.perf_counter()
    if workers <= 1:
        for task in tasks:
            row=_one_response(task);results[row["index"]]=row;_write(node_dir/f"{row['index']:05d}.json",row)
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures={pool.submit(_one_response,task):task[1] for task in tasks}
            for n,future in enumerate(as_completed(futures),1):
                row=future.result();results[row["index"]]=row;_write(node_dir/f"{row['index']:05d}.json",row)
                if n%30 == 0: print(f"{output.name}: {n}/{len(tasks)} fresh responses",flush=True)
    wall=time.perf_counter()-started
    bank={"configuration":config,"nodes":results,
          "timing":{"fresh_nodes":len(tasks),"wall_s":wall,"sum_fresh_worker_s":sum(results[t[1]]["wall_s"] for t in tasks),"workers":workers}}
    _write(output/"bank.json",bank)
    return bank


def _bracket(axis, values, name):
    values=np.asarray(values,dtype=float)
    tol=1e-10*max(1.,abs(axis[-1]))
    if np.any(values<axis[0]-tol) or np.any(values>axis[-1]+tol):
        raise ValueError(f"Source {name} lies outside response support [{axis[0]}, {axis[-1]}]")
    values=np.clip(values,axis[0],axis[-1])
    lo=np.clip(np.searchsorted(axis,values,side="right")-1,0,len(axis)-2)
    frac=(values-axis[lo])/(axis[lo+1]-axis[lo])
    return lo,frac


def project_source(bank, source, *, weights=None, ignore_friction=False, include_zero_weight=False,
                   structural_coordinates="profile_homology"):
    """Positive interpolation of *response distributions*, preserving source N.

    Each corner retains its own terminal state and shape. The returned rows
    are quadrature components, not independently evolved realized objects.
    Native final masses/Vmax/rmax in source mappings are intentionally unused.
    Set include_zero_weight=True to compile operators whose initially empty
    source cells can later be activated. Otherwise support is fixed to w>0.
    The default scales a whole node profile by its mass and length, retaining
    M(<rmax)/m. Thus Vmax**2*rmax <= G*m is preserved even between different
    concentration nodes. Independent peak-ratio interpolation is retained
    only as an explicitly named diagnostic of the earlier approximation.
    """
    cfg=bank["configuration"];axes=cfg["axes"]
    model=CosmologicalModel(cosmology=CosmologyParameters(**cfg["cosmology"]))
    za=np.asarray(source["z_acc"],dtype=float);ma=np.asarray(source["mvir_acc_msun"],dtype=float)
    rs=np.asarray(source["rs_acc_kpc"],dtype=float);rho=np.asarray(source["rhos_acc_msun_kpc3"],dtype=float)
    w=np.asarray(source["weight"] if weights is None else weights,dtype=float)
    if ma.ndim != 1 or any(a.shape != ma.shape for a in (za,rs,rho,w)):
        raise ValueError("Source arrays must be aligned one-dimensional arrays")
    if any(np.any(~np.isfinite(a)) for a in (ma,za,rs,rho,w)) or np.any(w<0):
        raise ValueError("Source arrays must be finite with nonnegative weights")
    if np.any(ma<=0) or np.any(rs<=0) or np.any(rho<=0) or np.any(za<0):
        raise ValueError("Source masses, radii and densities must be positive and redshifts nonnegative")
    keep=np.arange(len(w)) if include_zero_weight else np.flatnonzero(w>0)
    rv=(3*ma/(4*np.pi*model.rhocrit0*model.expansion_squared(za)*model.virial_overdensity(za)))**(1/3)
    concentration=rv/rs
    mh=model.mvir_from_m200(model.host_mass_m200(cfg["host_m200_msun"],za),za)
    mu=ma/mh
    zaxis=np.log1p(axes["z_acc"]);caxis=np.log(axes["concentration"])
    uaxis=np.log1p(np.asarray(axes["mass_ratio"])/.001)
    query_mu=np.zeros_like(mu) if ignore_friction else mu
    brackets=[_bracket(a,v[keep],name) for a,v,name in ((zaxis,np.log1p(za),"redshift"),(caxis,np.log(concentration),"concentration"),(uaxis,np.log1p(query_mu/.001),"mass ratio"))]
    dims=tuple(len(axes[key]) for key in ("z_acc","concentration","mass_ratio","eta"))
    nodes=bank["nodes"]
    status=np.array([{"surviving":0,"merged":1,"disrupted":2,"unresolved":3}[x["status"]] for x in nodes])
    arrays={key:np.array([row[key] for row in nodes]) for key in ("mass_fraction","vmax_ratio","rmax_ratio","radius_kpc","radial_velocity_km_s","q_gyr2")}
    origins=[];indices=[];fractions=[]
    for bits in itertools.product((0,1),repeat=3):
        indices3=[b[0]+bit for b,bit in zip(brackets,bits)]
        corner=np.prod([b[1] if bit else 1-b[1] for b,bit in zip(brackets,bits)],axis=0)
        for ie,eta_weight in enumerate(cfg["eta_weights"]):
            fraction=corner*eta_weight
            active=fraction>0
            bankindex=np.ravel_multi_index(tuple(idx[active] for idx in indices3)+(np.full(active.sum(),ie),),dims)
            origins.append(keep[active]);indices.append(bankindex);fractions.append(fraction[active])
    origin=np.concatenate(origins);index=np.concatenate(indices);fraction=np.concatenate(fractions)
    closure=np.bincount(origin,weights=fraction,minlength=len(w))
    if not np.allclose(closure[keep],1.,rtol=0,atol=3e-14): raise RuntimeError("Positive response projection lost source number")
    x=np.minimum(NFW_VMAX_X,concentration)
    racc=x*rs
    vacc=np.sqrt(4*np.pi*(G_ORBIT/KM_S_TO_KPC_GYR**2)*rho*rs**2*nfw_mass_function(x)/x)
    live=status[index]==0
    final_mass=ma[origin]*arrays["mass_fraction"][index]
    final_rmax=racc[origin]*arrays["rmax_ratio"][index]
    if structural_coordinates == "profile_homology":
        node_c=np.array([row["coordinates"][1] for row in nodes])
        peak_fraction=(nfw_f(np.minimum(NFW_VMAX_X,node_c))/nfw_f(node_c)
                       *arrays["vmax_ratio"]**2*arrays["rmax_ratio"]/arrays["mass_fraction"])
        if np.any(peak_fraction>1+2e-10) or np.any(peak_fraction<=0):
            raise ValueError("A response node violates the physical enclosed peak-mass bound")
        peak_fraction=np.minimum(peak_fraction,1.)  # Floating-point roundoff only.
        final_vmax=np.sqrt((G_ORBIT/KM_S_TO_KPC_GYR**2)*final_mass*peak_fraction[index]/final_rmax)
    elif structural_coordinates == "independent_ratios":
        final_vmax=vacc[origin]*arrays["vmax_ratio"][index]
    else:
        raise ValueError("Unknown structural interpolation coordinates")
    output={"source_index":origin,"bank_index":index,"response_fraction":fraction,
            "weight":w[origin]*fraction,"survival":live.astype(float),"status_code":status[index],
            "mass_msun":final_mass,"vmax_km_s":final_vmax,"rmax_kpc":final_rmax,
            "radius_kpc":arrays["radius_kpc"][index],"radial_velocity_km_s":arrays["radial_velocity_km_s"][index],
            "mvir_acc_msun":ma[origin],"rmax_acc_kpc":racc[origin],"vmax_acc_km_s":vacc[origin],
            "z_acc":za[origin],"concentration_acc":concentration[origin],"mass_ratio_acc":mu[origin],
            "eta":np.asarray(axes["eta"])[index%dims[-1]],"q_gyr2":arrays["q_gyr2"][index]}
    return output


def as_weighted_population(expanded, *, radial_limit_kpc=None, empirical_structure=False):
    survival=expanded["survival"].copy()
    if radial_limit_kpc is not None: survival*=expanded["radius_kpc"]<=radial_limit_kpc
    vmax,rmax=expanded["vmax_km_s"],expanded["rmax_kpc"]
    if empirical_structure:
        # Diagnostic structural substitution at the ORIGINAL orbital masses.
        f=expanded["mass_msun"]/expanded["mvir_acc_msun"]
        vmax=expanded["vmax_acc_km_s"]*2**.4*f**.3/(1+f)**.4
        rmax=expanded["rmax_acc_kpc"]*2**-.3*f**.4*(1+f)**.3
        # Retain the same finite-profile observable convention as the main
        # comparison, including any peak at the truncation boundary.
        rs=rmax/NFW_VMAX_X
        mass_scale=vmax**2*rs/(G_ORBIT/KM_S_TO_KPC_GYR**2)*NFW_VMAX_X/nfw_f(NFW_VMAX_X)
        ct=inverse_nfw_f(expanded["mass_msun"]/mass_scale)
        peak_x=np.minimum(NFW_VMAX_X,ct)
        vmax*=np.sqrt((nfw_f(peak_x)/peak_x)/(nfw_f(NFW_VMAX_X)/NFW_VMAX_X))
        rmax=rs*peak_x
    return WeightedPopulation(expanded["mass_msun"],rmax,vmax,expanded["weight"],survival,
                              marks={"radius_kpc":expanded["radius_kpc"]})


def compile_observable_operator(expanded, n_source, mass_edges, vmax_edges, rmax_edges, radius_edges):
    """Compile source counts -> terminal ledgers and mass/shape/spatial maps."""
    source=expanded["source_index"];coefficient=expanded["response_fraction"]
    status=expanded["status_code"];live=status==0
    rows=[];cols=[];values=[];slices={};offset=0
    def block(name,bins,data,size):
        nonlocal offset
        rows.append(offset+np.asarray(bins));cols.append(source);values.append(np.asarray(data))
        slices[name]=[offset,offset+size];offset+=size
    block("injected",np.zeros(len(source),dtype=int),coefficient,1)
    block("outcomes",status,coefficient,4)
    block("bound_mass",np.zeros(len(source),dtype=int),coefficient*live*expanded["mass_msun"],1)
    indexes=[]
    for key,edges in (("mass_msun",mass_edges),("vmax_km_s",vmax_edges),("rmax_kpc",rmax_edges),("radius_kpc",radius_edges)):
        indexes.append(np.searchsorted(edges,expanded[key],side="right"))
    mb,vb,rb,orb=indexes
    block("mass",mb,coefficient*live,len(mass_edges)+1)
    block("vmax_rmax",vb*(len(rmax_edges)+1)+rb,coefficient*live,(len(vmax_edges)+1)*(len(rmax_edges)+1))
    block("radius",orb,coefficient*live,len(radius_edges)+1)
    block("mass_radius",mb*(len(radius_edges)+1)+orb,coefficient*live,(len(mass_edges)+1)*(len(radius_edges)+1))
    matrix=sparse.coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),shape=(offset,n_source)).tocsr()
    matrix.eliminate_zeros()
    return matrix,{"slices":slices,"shape":list(matrix.shape),"nnz":matrix.nnz,
                   "histogram_tails":"explicit underflow and overflow","spatial_orientation":"isotropic"}
