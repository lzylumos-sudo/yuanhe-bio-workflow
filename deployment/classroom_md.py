"""CUDA teaching run for the separately registered soluble complex."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import openmm as mm
from openmm import app, unit


def run(src, out):
    out.mkdir()
    parm = app.AmberPrmtopFile(str(src / "system.prmtop"))
    crd = app.AmberInpcrdFile(str(src / "system.inpcrd"))
    top = parm.topology
    system = parm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1*unit.nanometer,
                               constraints=app.HBonds, rigidWater=True)
    pressure = mm.MonteCarloBarostat(1*unit.bar, 300*unit.kelvin)
    pressure.setRandomNumberSeed(107)
    system.addForce(pressure)
    plat = mm.Platform.getPlatformByName("CUDA")
    atoms = list(top.atoms())
    lig = [a.index for a in atoms if a.residue.name == "LIG" and a.element.symbol != "H"]
    prot = [a.index for a in atoms if a.index < min(lig) and a.element.symbol != "H"]
    ca = [i for i in prot if atoms[i].name == "CA"]
    if len(ca) != 186 or len(lig) < 10:
        raise ValueError("Unexpected complex")
    n = max(lig + [a.index for a in atoms if a.residue.name == "LIG"]) + 1
    (out / "system.xml").write_text(mm.XmlSerializer.serialize(system))
    ref = crd.positions.value_in_unit(unit.angstrom)
    ref = np.array(ref)
    np.savez(out/"reference.npz", xyz=ref[:n], ca=ca, ligand=lig, protein=prot)
    dof = 3*system.getNumParticles()-system.getNumConstraints()-3

    def create(seed):
        integ = mm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 2*unit.femtoseconds)
        integ.setRandomNumberSeed(seed)
        return app.Simulation(top, system, integ, plat, {"Precision":"mixed"})

    eq = create(107)
    eq.context.setPeriodicBoxVectors(*crd.boxVectors)
    eq.context.setPositions(crd.positions)
    eq.minimizeEnergy(maxIterations=4000)
    eq.context.setVelocitiesToTemperature(300*unit.kelvin, 107)
    eq.step(50000)
    eq.saveState(str(out/"equilibrated.xml"))
    print("Equilibration finished", flush=True)
    del eq
    for seed in (17,41):
        pressure.setRandomNumberSeed(seed)
        sim = create(seed)
        sim.loadState(str(out/"equilibrated.xml"))
        sim.context.setVelocitiesToTemperature(300*unit.kelvin, seed)
        start = sim.currentStep
        directory = out / str(seed)
        directory.mkdir()
        for i in range(1,101):
            sim.step(5000)
            state = sim.context.getState(getEnergy=True,getPositions=True,enforcePeriodicBox=False)
            energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            kinetic = state.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
            temp = 2*kinetic/(dof*unit.MOLAR_GAS_CONSTANT_R.value_in_unit(unit.kilojoule_per_mole/unit.kelvin))
            xyz = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)[:n]
            box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.angstrom)
            if not np.isfinite([energy,temp]).all() or not np.isfinite(xyz).all() or sim.currentStep != start+i*5000:
                raise ValueError("Nonfinite or discontinuous trajectory")
            np.savez(directory/f"{i:03}.npz", xyz=xyz,box=box,temperature=temp,energy=energy,step=sim.currentStep-start)
            if i % 10 == 0:
                print(seed,i*10,round(temp,2),round(energy,2),flush=True)
            if i in (50,100):
                chk = str(directory/f"{i}.chk")
                sim.saveCheckpoint(chk)
                if i == 50:
                    del sim
                    sim = create(seed)
                    sim.loadCheckpoint(chk)
                    if sim.currentStep != start+250000:
                        raise ValueError("Restart step mismatch")
        del sim
    locks = {str(f.relative_to(out)):hashlib.sha256(f.read_bytes()).hexdigest()
             for f in sorted(out.rglob("*")) if f.is_file()}
    (out/"checksums.json").write_text(json.dumps(locks,indent=2))


if __name__ == "__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
