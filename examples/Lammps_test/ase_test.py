import ase.io
import os
import numpy as np
import pandas as pd

from omat2cfg.cfgs.cfgs import ASE_config, ASE_LMP_config

pressure2ase = 6.24150907446e-7
Z_of_type={1:24, 2:26}
atom_style="atomic"
specorder = [24, 26]

filepath = os.getcwd()
dataASE = ASE_LMP_config.from_lammps_data(filepath, "out.dat", atom_style, Z_of_type, title="LAMMPS")
for i in range(len(dataASE.configs)):
    config = dataASE.configs[i]
    #potential_energy = config.get_potential_energy()
    anums = config.get_atomic_numbers()
    #stress = config.get_stress()
    v = config.get_volume()
    #stress = -stress * v
    #fs = config.get_forces()
    #print(potential_energy)
    print(v)
    print(dataASE.stresses[i])
    print(anums)
    #print(stress)
    print("---")


dumpASE = ASE_LMP_config.from_lammps_dump(filepath, "dump.ase", specorder, index=":",
                         nskip=0, stepsize=1, maxsteps=None, take_last=False,
                         get_stress=True, header4pressure="p", logfile="log.lammps", title="lammps_dump")

for i in range(len(dumpASE.configs)):
    config = dumpASE.configs[i]
    potential_energy = config.get_potential_energy()
    anums = config.get_atomic_numbers()
    v = config.get_volume()
    #stress = -stress * v
    #fs = config.get_forces()
    #print(potential_energy)
    for j in range(3):
        print(config.cell[j])
    #print(stress)
    print("---")


'''
configs = ase.io.read('dump.ase', specorder=specorder, index=":", format='lammps-dump-text')
print(len(configs))
for i in range(len(configs)):
    config = configs[i]
    potential_energy = config.get_potential_energy()
    anums = config.get_atomic_numbers()
    #stress = config.get_stress()
    v = config.get_volume()
    #stress = -stress * v
    fs = config.get_forces()
    print(potential_energy)
    print(v)
    #print(stress)
    print(anums)
    print(fs)
    print("---")
'''

'''
Z_of_type={1:24, 2:26}
config = ase.io.read('SIL010_r7.5.dat', Z_of_type=None, style="atomic", format='lammps-data')
print(config.get_atomic_numbers())
print(config.numbers)
'''

def get_pressures_from_lammps(filepath, header="p", filename="log.lammps"):
        from pymatgen.io.lammps.outputs import parse_lammps_log
        #thispath = os.getcwd()
        #os.chdir(filepath)
        filename = os.path.join(filepath, filename)
        runs = parse_lammps_log(filename=filename)
        #os.chdir(thispath)
        cols = []
        for i in range(6):
            cols.append("c_" + header + "[" + str(i+1) + "]")
            
        
        for irun in range(len(runs)):
            df_run = runs[irun]
            if irun == 0:
                df_all = df_run.copy(deep=True)
            else:
                df_all = pd.concat([df_all, df_run])

        stresses = []   
        if len(df_all) > 0:
            for i in range(6):
                stresses.append(df_all[cols[i]].to_numpy())
        stresses = np.array(stresses)
        stresses = - stresses * pressure2ase
        return stresses.T


'''
stresses = get_pressures_from_lammps(filepath, header="p", filename="log.lammps")
stresses = stresses[len(stresses) - 1, :]
print(stresses.shape)
print(stresses*19683)
'''

