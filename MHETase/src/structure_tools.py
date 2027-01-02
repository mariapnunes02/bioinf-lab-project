"""Analise estrutural com Bio.PDB: triade catalitica e bolso de ligacao."""
import numpy as np
from Bio.PDB import PDBParser, NeighborSearch

WATER = {"HOH", "WAT", "DOD"}


def load(pdb_file, pid="x"):
    return PDBParser(QUIET=True).get_structure(pid, str(pdb_file))[0]


def ligands(model):
    out = []
    for ch in model:
        for r in ch:
            if r.id[0].startswith("H_") and r.get_resname() not in WATER:
                out.append((ch.id, r.get_resname(), r.id[1]))
    return out


def pocket(model, chain, resname, resseq, cutoff=5.0):
    lig = model[chain][(f"H_{resname}", resseq, " ")]
    atoms = [a for a in model.get_atoms() if a.get_parent().id[0] == " "]
    ns = NeighborSearch(atoms)
    res = set()
    for la in lig:
        for a in ns.search(la.coord, cutoff):
            r = a.get_parent()
            res.add((r.get_resname(), r.id[1]))
    return sorted(res, key=lambda x: x[1])


def dist(model, chain, r1, a1, r2, a2):
    return float(np.linalg.norm(model[chain][r1][a1].coord - model[chain][r2][a2].coord))


def triad_distances(model, chain, ser, his, asp):
    """Ser OG - His NE2 e His ND1 - Asp OD1/OD2 (distancias de H-bond ~2.6-3.2 A)."""
    d = {"Ser OG - His NE2": dist(model, chain, ser, "OG", his, "NE2")}
    d["His ND1 - Asp OD1"] = dist(model, chain, his, "ND1", asp, "OD1")
    d["His ND1 - Asp OD2"] = dist(model, chain, his, "ND1", asp, "OD2")
    return d
