import os
import sys
import numpy as np

significant_figure = 6
float_format = '%.6f'

keys4atoms = ["id", "type", "cartes_x", "cartes_y", "cartes_z", "fx", "fy", "fz"]
keys4atoms_no_force = ["id", "type", "cartes_x", "cartes_y", "cartes_z"]

EPA_min = -20.0
EPA_max = 20.0
IMPVALUE = 999999

Thresholds = {"forces": 0.1, "stress": 0.1}

nele_total = 118
def update_mytypes(atomicnumbers):
    mytypes = [-1] * (nele_total + 1)
    mytypes = np.array(mytypes).astype(int)
    for i in range(len(atomicnumbers)):
        ind = atomicnumbers[i]
        mytypes[ind] = i
    return mytypes

def normalize_fract_coords(fcs, style=0):
    fcs = np.array(fcs)
    fcs = fcs - np.around(fcs, decimals=0)
    if style == 1:
        for i in range(3):
            if fcs[i] < 0.0: fcs[i] += 1.0
    return fcs


def coords2fracts(cs, latt):
    return np.dot(cs, latt.inv_matrix)


def fracts2coords(fcs, latt):
    return np.dot(fcs, latt.matrix)


def coords_pbc(cs, latt, style=0):
    fcs = np.dot(cs, latt.inv_matrix)
    fcs = normalize_fract_coords(fcs, style=style)
    return fracts2coords(fcs, latt)


def distance_pbc(cs, latt):
    fcs = coords2fracts(cs, latt)
    fcs = normalize_fract_coords(fcs, style=0)
    thiscs = fracts2coords(fcs, latt)
    return np.linalg.norm(thiscs)


def to_atom_dict(thisid, itype, coords, forces):
    thisdict = {}
    for i in range(len(keys4atoms)):
        key = keys4atoms[i]
        if i == 0:
            thisdict[key] = thisid
        elif i == 1:
            thisdict[key] = itype
        elif 1 < i <= 4:
            thisdict[key] = coords[i - 2]
        elif 4 < i <= 7:
            thisdict[key] = forces[i - 5]
    return thisdict
