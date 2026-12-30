from pathlib import Path
import base64
import csv
import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from src.column import Column

ROOT=Path(__file__).resolve().parent
OUT=ROOT/"outputs"
def image_tag(name):
    return 'data:image/png;base64,'+base64.b64encode((OUT/name).read_bytes()).decode()
def main():
    OUT.mkdir(exist_ok=True)
    c=json.loads((ROOT/"config.json").read_text())
    model=Column(**{k:c[k] for k in Column.__dataclass_fields__})
    rmin=model.minimum_reflux
    baseline=model.solve(c["baseline_reflux_factor"]*rmin)
    rows=[]
    for factor in np.linspace(c["minimum_reflux_factor"],c["maximum_reflux_factor"],c["sweep_points"]):
        result=model.solve(float(factor*rmin))
        rows.append({k:v for k,v in result.items() if k!="trace"})
    feasible=[r for r in rows if r["whole_stages"]<=c["maximum_equilibrium_stages"]]
    if not feasible: raise RuntimeError("No feasible case; increase maximum reflux or stage cap")
    optimum=model.solve(min(feasible,key=lambda r:r["reboiler_kw"])["reflux_ratio"])
    reduction=100*(baseline["reboiler_kw"]-optimum["reboiler_kw"])/baseline["reboiler_kw"]
    summary={"model":"Ideal binary, saturated liquid, constant relative volatility and latent heat",
        "feed_kmol_h":model.feed_kmol_h,"distillate_kmol_h":model.distillate,"bottoms_kmol_h":model.bottoms,
        "feed_light_fraction":model.feed_light_fraction,"distillate_light_fraction":model.distillate_light_fraction,
        "bottoms_light_fraction":model.bottoms_light_fraction,"minimum_reflux":rmin,
        "fenske_minimum_stages":model.fenske_minimum_stages,"stage_cap":c["maximum_equilibrium_stages"],
        "baseline":{k:v for k,v in baseline.items() if k!="trace"},"selected":{k:v for k,v in optimum.items() if k!="trace"},
        "duty_reduction_vs_baseline_pct":reduction,"candidate_count":len(rows),"feasible_count":len(feasible),
        "limits":"Grid-search result, illustrative parameters, no capital costs, constant molar overflow, no tray hydraulics or pressure profile"}
    (OUT/"results.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    with (OUT/"reflux_sweep.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    # McCabe-Thiele diagram for selected operating point.
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(figsize=(7.3,6.4))
    x=np.linspace(0,1,400); m,b,ms,bs,yi=model.operating_lines(optimum["reflux_ratio"])
    ax.plot(x,x,"--",color="#9aa5ad",label="Diagonal")
    ax.plot(x,model.equilibrium(x),color="#176d8a",lw=2,label="Equilibrium")
    xr=np.linspace(model.feed_light_fraction,model.distillate_light_fraction,100)
    xs=np.linspace(model.bottoms_light_fraction,model.feed_light_fraction,100)
    ax.plot(xr,m*xr+b,color="#ae7033",lw=2,label="Rectifying line")
    ax.plot(xs,ms*xs+bs,color="#447953",lw=2,label="Stripping line")
    ax.plot([model.feed_light_fraction]*2,[model.feed_light_fraction,yi],":",color="#8257a3",lw=2,label="q-line (q=1)")
    tx,ty=zip(*optimum["trace"]); ax.plot(tx,ty,color="#263548",lw=1.3,label="Equilibrium contacts")
    ax.set(xlim=(0,1),ylim=(0,1),xlabel="Liquid light-component mole fraction, x",ylabel="Vapor light-component mole fraction, y",title="McCabe–Thiele construction • selected reflux")
    ax.grid(alpha=.18); ax.legend(loc="lower right",fontsize=9); fig.tight_layout(); fig.savefig(OUT/"mccabe_thiele.png",dpi=160); plt.close(fig)
    # Trade-off chart; retain both stage and duty, distinct axes clearly labelled.
    fig,(a1,a2)=plt.subplots(2,1,figsize=(8.4,6.4),sharex=True)
    data_x=[r["reflux_ratio"] for r in rows]
    a1.plot(data_x,[r["fractional_stages"] for r in rows],color="#176d8a",lw=2)
    a1.axhline(c["maximum_equilibrium_stages"],color="#a05235",ls="--",label="Stage cap")
    a1.set_ylabel("Equilibrium contacts");a1.legend(loc="upper right")
    a2.plot(data_x,[r["reboiler_kw"] for r in rows],color="#447953",lw=2)
    a2.set(xlabel="Reflux ratio, R",ylabel="Reboiler duty (kW)")
    for ax in (a1,a2):
        ax.axvline(optimum["reflux_ratio"],color="#e59232",ls="--",label="Selected case")
        ax.axvline(baseline["reflux_ratio"],color="#657180",ls=":",label="Baseline")
        ax.grid(alpha=.2)
    a2.legend(); fig.suptitle("Energy and stage trade-off");fig.tight_layout();fig.savefig(OUT/"reflux_tradeoff.png",dpi=160);plt.close(fig)
    def metric(title,value):return f'<div class="kpi"><small>{title}</small><strong>{value}</strong></div>'
    html=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>DistillWise simulation report</title><style>
    *{{box-sizing:border-box}}body{{margin:0;background:#f4f7f8;color:#193140;font:15px system-ui}}header{{background:#163e50;color:white;padding:30px 5vw}}h1,p,h2{{margin:0}}header p{{color:#c6e1e8;margin-top:8px}}main{{max-width:1100px;margin:auto;padding:24px}}.note{{color:#637784;font-size:13px;margin:12px 0}}.kpis{{display:grid;grid-template-columns:repeat(4,1fr);gap:12px}}.kpi,section{{background:#fff;border:1px solid #d9e4e7;padding:18px;border-radius:12px}}.kpi small{{display:block;color:#637784}}.kpi strong{{font-size:27px;margin-top:6px;display:block}}section{{margin-top:16px}}h2{{font-size:18px;margin-bottom:14px}}.figs{{display:grid;grid-template-columns:1fr 1fr;gap:16px}}img{{width:100%;height:auto}}table{{width:100%;border-collapse:collapse}}td,th{{padding:10px;text-align:left;border-bottom:1px solid #e0e7e8}}@media(max-width:750px){{.kpis{{grid-template-columns:repeat(2,1fr)}}.figs{{grid-template-columns:1fr}}main{{padding:13px}}}}
    </style><header><h1>DistillWise</h1><p>Binary distillation • reflux and energy trade-off</p></header><main>
    <p class="note">Illustrative ideal-binary Python model. Not Aspen results, experimental measurements, or an industrial equipment design.</p>
    <div class="kpis">{metric("Product purity",f'{model.distillate_light_fraction*100:.0f}%')}{metric("Selected reflux",f'{optimum["reflux_ratio"]:.3f}')}{metric("Equilibrium stages",optimum["whole_stages"])}{metric("Estimated duty reduction",f'{reduction:.1f}%')}</div>
    <section><h2>Design basis and comparison</h2><table><thead><tr><th>Parameter</th><th>Baseline</th><th>Selected</th></tr></thead><tbody>
    <tr><td>Reflux ratio</td><td>{baseline["reflux_ratio"]:.3f}</td><td>{optimum["reflux_ratio"]:.3f}</td></tr>
    <tr><td>Equilibrium stages (rounded up)</td><td>{baseline["whole_stages"]}</td><td>{optimum["whole_stages"]}</td></tr>
    <tr><td>Reboiler duty (kW)</td><td>{baseline["reboiler_kw"]:.2f}</td><td>{optimum["reboiler_kw"]:.2f}</td></tr>
    <tr><td>Distillate flow (kmol/h)</td><td>{model.distillate:.2f}</td><td>{model.distillate:.2f}</td></tr></tbody></table>
    <p class="note">Minimum reflux: {rmin:.3f}; selected from {len(rows)} candidate ratios under a {c["maximum_equilibrium_stages"]}-stage cap. Feed is saturated liquid, {model.feed_kmol_h:.0f} kmol/h. Relative volatility and latent heat are assumed constant.</p></section>
    <section class="figs"><div><h2>Equilibrium-stage construction</h2><img src="{image_tag("mccabe_thiele.png")}" alt="McCabe Thiele staircase"></div><div><h2>Reflux sensitivity</h2><img src="{image_tag("reflux_tradeoff.png")}" alt="Reflux versus stages and duty"></div></section>
    <section><h2>Interpretation</h2><p>Higher reflux increases internal vapor flow and estimated energy duty, but reduces the number of theoretical contacts required. The selected case is the lowest estimated reboiler duty among the sampled ratios meeting the stage cap. A rigorous simulator may give different results because actual thermodynamics, enthalpies and pressure are not constant.</p></section></main></html>"""
    (OUT/"report.html").write_text(html,encoding="utf-8")
    print(json.dumps(summary,indent=2))
if __name__=="__main__": main()
