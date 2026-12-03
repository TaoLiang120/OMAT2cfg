import os, sys
import pickle5 as pickle
import shutil
import torch

from fairchem.core.datasets import AseDBDataset

DataPath = "/lustre/isaac/proj/UTK0035/Tao/OMat24/Datasets/"
FNAMES = ["aimd-from-PBE-1000-npt", "aimd-from-PBE-3000-nvt", \
         "rattled-500-subsampled", "aimd-from-PBE-1000-nvt", \
         "rattled-1000-subsampled", "rattled-500", \
         "aimd-from-PBE-3000-npt", "rattled-1000", "rattled-relax", \
         "rattled-300", "rattled-300-subsampled"]

OMAT_Folds = ["Train", "Valid"]
sAlex_Folds = ["train", "val"]
THISPATH = "/lustre/isaac24/scratch/tliang7/OMAT24_DataExtract/"
MAX_CFGs = 500000

def to_file(atoms_list, filename):
    with open(filename, 'wb') as f:
        pickle.dump(atoms_list, f)

def from_file(filename):
    with open(filename, 'rb') as f:
        atoms_list = pickle.load(f)
    return atoms_list

def untar_file(filename):
    filename =  filename + ".tar.gz"
    os.system("tar -xvf " + filename)

def display_atoms(atoms_list, itest):
    print(f"nconfigs: {len(atoms_list)} idisplay:{itest}")
    atoms = atoms_list[itest]
    print(atoms.get_atomic_numbers())
    print(atoms.get_masses())
    print(atoms.get_forces())
    print(atoms.get_positions())
    print(atoms.get_global_number_of_atoms())
    print(atoms.get_cell())
    print(atoms.get_volume())
    print(atoms.get_stress())
    print(atoms.get_total_energy())
    print("===")

def test_extract(filename, itest=-1):
    atoms_list = from_file(filename)
    display_atoms(atoms_list, itest)

def get_atoms_list(dataset_path, atoms_list, foutheader, ifout, i, fheader):
    if not os.path.isdir(dataset_path):
        pass
    else:
        config_kwargs = {} # see tutorial on additional configuration
        dataset = AseDBDataset(config=dict(src=dataset_path, **config_kwargs))
        inds = dataset._load_dataset_get_ids(config=dict(src=dataset_path, **config_kwargs))
        print(f"--- fheader:{fheader} i(0:train 1:test):{i} nconfigs:{len(inds)}---")
        for i in inds:
            atoms = dataset.get_atoms(i)
            atoms_list.append(atoms)
            ncfgs = len(atoms_list)
            if ncfgs >= MAX_CFGs:
                fout = os.path.join(foutheader, str(ifout) + ".pickle")
                to_file(atoms_list, fout)
                atoms_list = []
                ifout += 1
                print(f"finished ifile:{ifout}")
            if i%10000==0:
                print(f"finished i:{i}")
    return atoms_list, ifout

def get_both_atoms_list(fheader, isAlex=False):
    ifout = 0
    atoms_list = []
    for i in range(2):
        if isAlex:
            dataset_path = os.path.join(DataPath, fheader, sAlex_Folds[i])
            foutheader = os.path.join(THISPATH, "sAlex")
        else:
            dataset_path =  os.path.join(DataPath, OMAT_Folds[i], fheader)
            foutheader = os.path.join(THISPATH, "OMAT", fheader)
        if not os.path.isdir(foutheader): os.makedirs(foutheader)
        atoms_list, ifout = get_atoms_list(dataset_path, atoms_list, foutheader, ifout, i, fheader)

    if len(atoms_list)>0:
        fout = os.path.join(foutheader, str(ifout) + ".pickle")
        to_file(atoms_list, fout)
        ifout += 1

    display_atoms(atoms_list, -1)
    print(f"=== finished {fheader} nfiles:{ifout} ===")
