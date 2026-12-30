"""Reproduce advanced studies; all output is screening-level, not plant data."""
from pathlib import Path
import csv
import json
import itertools
import math
import sys

# Support both python advanced/run.py and python -m advanced.run.
if __package__ in (None,""):
    from model import Column, RaoultVLE
else:
    from .model import Column, RaoultVLE

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parent
OUT=ROOT/"outputs"
cfg=json.loads((ROOT/"config.json").read_text())

def make_column(pressure=None,zf=None,q=None):
    return Column(RaoultVLE(cfg["pressure_bar"] if pressure is None else pressure),
        cfg["feed_kmol_h"],cfg["zf"] if zf is None else zf,cfg["xd"],cfg["xb"],
        cfg["q"] if q is None else q,cfg["latent_heat_kj_mol"])

def compact(r): return {k:v for k,v in r.items() if k!="trace"}

def write_csv(name,rows):
    with (OUT/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def annual_proxy(r):
    return (r["reboiler_kw"]*cfg["assumed_annual_hours"]*cfg["assumed_heat_cost_usd_per_kwh"]+
            r["whole_stages"]*cfg["assumed_annual_stage_cost_usd"])

def main():
    OUT.mkdir(exist_ok=True)
    col=make_column()
    base=col.solve(cfg["baseline_reflux_factor"]*col.minimum_reflux)
    selected=col.minimize_reflux(cfg["stage_cap"])
    study=[]
    for cap in cfg["stage_caps"]:
        try:
            r=col.minimize_reflux(cap)
            study.append({"stage_cap":cap,**compact(r),"annual_cost_proxy_usd":annual_proxy(r)})
        except ValueError:
            continue
    proxy_opt=min(study,key=lambda r:r["annual_cost_proxy_usd"])
    scenarios=[]
    for pressure,z,q in itertools.product(cfg["pressure_grid_bar"],cfg["feed_fraction_grid"],cfg["feed_quality_grid"]):
        case=make_column(pressure,z,q)
        result=case.minimize_reflux(cfg["stage_cap"])
        scenarios.append({"pressure_bar":pressure,"feed_light_fraction":z,"q":q,
          "minimum_reflux":case.minimum_reflux,"distillate_kmol_h":case.distillate,**compact(result)})
    vle_rows=[]
    for x in np.linspace(0,1,101):
        t,y=col.vle.bubble(float(x))
        alpha=col.vle.light.psat(t)/col.vle.heavy.psat(t)
        vle_rows.append({"x_benzene":float(x),"y_benzene":y,"bubble_temperature_k":t,"relative_volatility":alpha})
    write_csv("stage_cost_study.csv",study);write_csv("scenario_sensitivity.csv",scenarios);write_csv("vle_curve.csv",vle_rows)
    stage_saving=100*(base["reboiler_kw"]-selected["reboiler_kw"])/base["reboiler_kw"]
    summary={
      "model":"Raoult-law benzene/toluene with NIST Antoine pure-component vapor pressures; CMO; assumed constant latent heat",
      "basis":{k:cfg[k] for k in ("pressure_bar","feed_kmol_h","zf","xd","xb","q","latent_heat_kj_mol","stage_cap")},
      "distillate_kmol_h":col.distillate,"bottoms_kmol_h":col.bottoms,"minimum_reflux":col.minimum_reflux,
      "baseline":compact(base),"stage_constrained":compact(selected),"estimated_reboiler_reduction_pct":stage_saving,
      "minimum_proxy_cost_case":proxy_opt,"stage_caps_evaluated":len(study),"sensitivity_cases":len(scenarios),
      "relative_volatility_range":[min(r["relative_volatility"] for r in vle_rows),max(r["relative_volatility"] for r in vle_rows)],
      "temperature_range_k":[min(r["bubble_temperature_k"] for r in vle_rows),max(r["bubble_temperature_k"] for r in vle_rows)],
      "cost_assumptions":{k:cfg[k] for k in ("assumed_annual_hours","assumed_heat_cost_usd_per_kwh","assumed_annual_stage_cost_usd")},
      "limits":"Ideal mixture, constant pressure and molar overflow, approximate heat duties, ideal equilibrium contacts. Proxy excludes condenser/cooling, feed conditioning, pressure/vacuum and equipment costs. No Aspen or experimental validation."}
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,"svg.fonttype":"none"})
    fig,(a,b)=plt.subplots(1,2,figsize=(10.5,4.9))
    x=[r["x_benzene"] for r in vle_rows]; y=[r["y_benzene"] for r in vle_rows]
    a.plot(x,x,ls="--",color="#a0aab2");a.plot(x,y,color="#176d8a",label="Raoult-law VLE",lw=2)
    mr,br,ms,bs,xi,yi=col.operating_lines(selected["reflux_ratio"])
    a.plot([xi,col.xd],[yi,col.xd],color="#a65e2b",label="Rectifying line")
    a.plot([col.xb,xi],[col.xb,yi],color="#43835d",label="Stripping line")
    u,v=zip(*selected["trace"]);a.plot(u,v,color="#273448",lw=1,label="Stage stepping")
    a.set(xlim=(0,1),ylim=(0,1),xlabel="Liquid benzene mole fraction",ylabel="Vapor benzene mole fraction",title="Equilibrium-stage construction")
    a.legend(fontsize=8,loc="lower right");a.grid(alpha=.16)
    b.plot(x,[r["bubble_temperature_k"]-273.15 for r in vle_rows],color="#a65e2b",lw=2,label="Bubble curve")
    b.plot(y,[r["bubble_temperature_k"]-273.15 for r in vle_rows],color="#176d8a",lw=2,label="Dew curve")
    b.set(xlim=(0,1),xlabel="Benzene mole fraction",ylabel="Temperature (°C)",title=f"T–x–y diagram at {cfg['pressure_bar']:.2f} bar")
    b.legend(fontsize=9);b.grid(alpha=.16)
    fig.tight_layout();fig.savefig(OUT/"vle_and_stages.svg");plt.close(fig)
    fig,(a,b)=plt.subplots(1,2,figsize=(10.5,4.6))
    caps=[r["stage_cap"] for r in study]
    a.plot(caps,[r["reboiler_kw"] for r in study],marker="o",ms=3,color="#176d8a",lw=2)
    a.axvline(cfg["stage_cap"],color="#b65c35",ls="--",label="Design cap")
    a.set(xlabel="Maximum equilibrium contacts",ylabel="Estimated reboiler duty (kW)",title="Energy/stage trade-off");a.legend();a.grid(alpha=.18)
    b.plot(caps,[r["annual_cost_proxy_usd"]/1000 for r in study],marker="o",ms=3,color="#43835d",lw=2)
    b.scatter([proxy_opt["stage_cap"]],[proxy_opt["annual_cost_proxy_usd"]/1000],marker="*",s=125,color="#d38c32",label="Lowest proxy cost")
    b.set(xlabel="Maximum equilibrium contacts",ylabel="Illustrative proxy (USD thousands/year)",title="Illustrative screening cost")
    b.legend(fontsize=8);b.grid(alpha=.18);fig.tight_layout();fig.savefig(OUT/"stage_tradeoff.svg");plt.close(fig)
    print(json.dumps(summary,indent=2))

if __name__=="__main__": main()
