"""Measure the two registered classroom trajectories in the receptor frame."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
from scipy.spatial import cKDTree


def analyze(folder, coordinates=None):
    locks = json.loads((folder/"checksums.json").read_bytes())
    for name,digest in locks.items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest() != digest:
            raise ValueError("Trajectory checksum failed")
    if "reference.npz" not in locks:
        raise ValueError("Missing reference")
    with np.load(folder/"reference.npz") as ref:
        x,ca,lig,protein = [ref[k] for k in ("xyz","ca","ligand","protein")]
    result = {}
    for seed in ("17","41"):
        frames = []
        for i in range(1,101):
            name = f"{seed}/{i:03}.npz"
            if name not in locks:
                raise ValueError("Unverified frame")
            with np.load(folder/name) as f:
                y, box = f["xyz"], f["box"]
                if int(f["step"]) != i*5000:
                    raise ValueError("Production steps not continuous")
                shift = (y[lig].mean(0)-y[ca].mean(0)) @ np.linalg.inv(box)
                y[lig] -= np.rint(shift) @ box
                cx,cy = x[ca].mean(0),y[ca].mean(0)
                u,_,vt = np.linalg.svd((y[ca]-cy).T @ (x[ca]-cx))
                rot = u @ np.diag([1,1,np.linalg.det(u@vt)]) @ vt
                aligned = (y-cy) @ rot + cx
                if coordinates is not None:
                    coordinates.setdefault(seed, []).append(np.round(aligned[lig], 3).tolist())
                dist = float(cKDTree(aligned[protein]).query(aligned[lig])[0].min())
                rms = float(np.sqrt(np.mean(np.sum((aligned[lig]-x[lig])**2,axis=1))))
                frames.append(dict(ps=i*10, rmsd_A=rms, distance_A=dist,
                                   temperature_K=float(f["temperature"]), potential_kJ_mol=float(f["energy"])))
        result[seed] = dict(frames=frames,mean_rmsd_A=float(np.mean([r["rmsd_A"] for r in frames])),
                            mean_temperature_K=float(np.mean([r["temperature_K"] for r in frames])),
                            contact_fraction=sum(r["distance_A"]<=4.5 for r in frames)/100)
    means = [v["mean_rmsd_A"] for v in result.values()]
    return dict(replicas=result,between_run_sample_sd_A=float(np.std(means,ddof=1)))


if __name__ == "__main__":
    base = Path(sys.argv[1])
    result = analyze(base)
    with (base/"analysis.json").open("x") as f:
        json.dump(result, f, allow_nan=False, indent=2)
    for seed, values in result["replicas"].items():
        print(seed, {k:v for k,v in values.items() if k != "frames"})
    print(result["between_run_sample_sd_A"])
