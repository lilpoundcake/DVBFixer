"""Private diagnostics for solvated arginine scoring (no reference inputs)."""
import numpy as np
from openmm import NonbondedForce, unit
from scipy.spatial import cKDTree

HEAD = {"NE", "CZ", "NH1", "NH2"}


def shell_hydrogens(accepted, site, original, graph, elements, owned, topology):
    head = [(*site, n) for n in sorted(HEAD)]
    centers = [topology(str(path))[0][k] for path, _ in accepted for k in head]
    neighbors = cKDTree(centers)
    parents = {k for k, point in original.items() if k[:3] != site and elements[k] != "H"
               and neighbors.query(point)[0] <= 4.5}
    return {k for k in owned if elements[k] == "H" and graph[k] & parents}


def head_terms(system, pdb, keys, graph, elements, site, positions):
    """Direct head/environment LJ and shifted Coulomb, not GB free-energy attribution."""
    nb, = [f for f in system.getForces() if isinstance(f, NonbondedForce)]
    if nb.getReactionFieldDielectric() != 1 or nb.getUseSwitchingFunction():
        raise ValueError("unexpected reaction-field/switching convention")
    head = {(*site, n) for n in HEAD}
    head |= {k for k in keys if elements[k] == "H" and graph[k] & head}
    indices = [i for i, k in enumerate(keys) if k in head]
    environment = [i for i, k in enumerate(keys) if k[:3] != site]
    index_set, env_set = set(indices), set(environment)
    residue = [i for i, k in enumerate(keys) if k[:3] == site]
    exceptions = {}
    for j in range(nb.getNumExceptions()):
        a, b, q, sigma, epsilon = nb.getExceptionParameters(j)
        if (a in index_set and b in env_set) or (b in index_set and a in env_set):
            raise ValueError("unexpected head/environment nonbonded exception")
        if a in residue and b in residue:
            exceptions[tuple(sorted((a, b)))] = (q.value_in_unit(unit.elementary_charge**2),
                                                 sigma.value_in_unit(unit.nanometer),
                                                 epsilon.value_in_unit(unit.kilojoule_per_mole))
    params = np.array([[q.value_in_unit(u) for q, u in zip(nb.getParticleParameters(i),
                        (unit.elementary_charge, unit.nanometer, unit.kilojoule_per_mole), strict=True)]
                       for i in range(len(keys))])
    water = np.array([a.residue.name == "HOH" for a in pdb.topology.atoms()])[environment]
    cutoff = nb.getCutoffDistance().value_in_unit(unit.nanometer)
    xyz = positions * .1  # Å to nm
    result = {}
    for name, env in (("water", np.array(environment)[water]), ("other", np.array(environment)[~water])):
        d = np.linalg.norm(xyz[indices, None] - xyz[env], axis=2)
        left, right = np.where(d < cutoff)
        distances = d[left, right]
        a, b = params[np.array(indices)[left]], params[env[right]]
        sixth = ((a[:, 1]+b[:, 1]) / (2*distances))**6
        result[name+"_lj"] = float(np.sum(4*np.sqrt(a[:, 2]*b[:, 2])*sixth*(sixth-1)))
        result[name+"_coulomb"] = float(np.sum(138.935456*a[:, 0]*b[:, 0]*(1/distances-1/cutoff)))
    internal = 0.
    for i, a in enumerate(residue):
        for b in residue[i+1:]:
            d = np.linalg.norm(xyz[a] - xyz[b])
            if (a, b) in exceptions:
                # OpenMM evaluates scaled 1–4 exceptions without reaction field.
                q, sig, eps = exceptions[a, b]
                electrostatic = q/d
            elif d < cutoff:
                q = params[a, 0]*params[b, 0]
                sig = .5*(params[a, 1]+params[b, 1])
                eps = np.sqrt(params[a, 2]*params[b, 2])
                electrostatic = q*(1/d-1/cutoff)
            else:
                continue
            sixth = (sig/d)**6
            internal += 138.935456*electrostatic + 4*eps*sixth*(sixth-1)
    result["residue_internal_nonbonded"] = float(internal)
    return result
