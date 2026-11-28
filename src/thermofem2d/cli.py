"""Command-line entry point; creates auditable figures and data outputs."""
import argparse,json
from pathlib import Path
import numpy as np
from . import __version__
from .solve import solve_model
from .plot import make_figures
from .fem import element_heat_flux
from .element import element_type_for_mesh


def main(argv=None):
    p=argparse.ArgumentParser(description="ThermoFEM-2D: finite element analysis of perforated plates")
    p.add_argument("--config",default="examples/steady_plate.json",help="JSON model input")
    p.add_argument("--out",default="results",help="output directory")
    args=p.parse_args(argv)
    config=json.loads(Path(args.config).read_text(encoding="utf-8"))
    sol=solve_model(config)
    out=Path(args.out);(out/"data").mkdir(parents=True,exist_ok=True)
    images=make_figures(sol,out/"figures")
    n=len(sol.mesh.nodes)
    np.savetxt(out/"data"/"nodal_fields.csv",
               np.column_stack((sol.mesh.nodes,sol.temperature,sol.displacement[::2],sol.displacement[1::2])),
               delimiter=",",header="x_m,y_m,temperature_K,ux_m,uy_m",comments="")
    np.savetxt(out/"data"/"element_stresses.csv",
               np.column_stack((sol.sigma,sol.von_mises)),
               delimiter=",",header="sigma_xx_Pa,sigma_yy_Pa,tau_xy_Pa,von_mises_Pa",comments="")
    flux = element_heat_flux(sol.mesh, config["material"], sol.temperature)
    centroids = sol.mesh.nodes[sol.mesh.elements[:,:3]].mean(axis=1)
    np.savetxt(out/"data"/"element_heat_flux.csv",
               np.column_stack((centroids, flux)),
               delimiter=",",header="centroid_x_m,centroid_y_m,heat_flux_x_W_per_m2,heat_flux_y_W_per_m2",comments="")
    nodes=sol.mesh.nodes
    tri=sol.mesh.elements[:,:3]
    p0,p1,p2=nodes[tri[:,0]],nodes[tri[:,1]],nodes[tri[:,2]]
    material_area = 0.5 * np.sum((p1[:,0]-p0[:,0])*(p2[:,1]-p0[:,1]) - (p1[:,1]-p0[:,1])*(p2[:,0]-p0[:,0]))
    # Rows in the nodal and element tables use zero-based mesh ordering.
    kind=element_type_for_mesh(sol.mesh)
    np.savetxt(out/"data"/"element_connectivity.csv",sol.mesh.elements,fmt="%d",
               delimiter=",",header=",".join(f"node_{i}" for i in range(sol.mesh.elements.shape[1])),
               comments="")
    if len(sol.times)>1:
        np.savetxt(out/"data"/"temperature_history.csv",
                   np.column_stack([sol.times,sol.temperature_history]),delimiter=",",
                   header="time_s,"+",".join(f"T_{i}_K" for i in range(n)),comments="")
    if sol.displacement_history is not None:
        np.savetxt(out/"data"/"mechanical_displacement_history.csv",
                   np.column_stack([sol.times, sol.displacement_history]), delimiter=",",
                   header="time_s,"+",".join(f"u_{i}_m" for i in range(2*n)), comments="")
        np.savetxt(out/"data"/"mechanical_velocity_history.csv",
                   np.column_stack([sol.times, sol.velocity_history]), delimiter=",",
                   header="time_s,"+",".join(f"v_{i}_m_per_s" for i in range(2*n)), comments="")
    # Remove only obsolete optional files owned by this exporter.
    if sol.displacement_history is None:
        for name in ("mechanical_displacement_history.csv","mechanical_velocity_history.csv"):
            (out/"data"/name).unlink(missing_ok=True)
        (out/"figures"/"mechanical_history.png").unlink(missing_ok=True)
    if len(sol.times)==1:
        (out/"data"/"temperature_history.csv").unlink(missing_ok=True)
        (out/"figures"/"thermal_history.png").unlink(missing_ok=True)
    summary={"version":__version__,"source_config":str(args.config),
             "nodes":n,"element_type":kind,
             "plate_material_area_m2":float(material_area),
             "max_element_heat_flux_W_per_m2":float(np.linalg.norm(flux,axis=1).max()),"elements":len(sol.mesh.elements),
             "temperature_min_K":float(sol.temperature.min()),
             "temperature_max_K":float(sol.temperature.max()),
             "max_displacement_m":float(np.max(np.linalg.norm(sol.displacement.reshape(-1,2),axis=1))),
             "max_element_centroid_von_mises_Pa":float(sol.von_mises.max()),
             "analysis_type":("two-way coupled transient plane-stress thermoelasticity"
                              if sol.displacement_history is not None and sol.two_way_feedback
                              else "dynamic one-way thermal to structural mechanics"
                              if sol.displacement_history is not None
                              else "one-way thermal to quasi-static plane stress"),
             "validation_status":"Research computation; see documented verification scope and limitations."}
    (out/"data"/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps(summary,indent=2));print("Figures:",*[str(x) for x in images],sep="\n  ")
    return summary


def console_main():
    """Run the installed command with a conventional successful exit status."""
    main()
    return 0


if __name__=="__main__":
    raise SystemExit(console_main())
