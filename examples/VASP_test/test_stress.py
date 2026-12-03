import os
from omat2cfg.cfgs.cfgs import ASE_config
'''
fpath = os.getcwd()
thisASE = ASE_config.from_vasprunxml(fpath, index=-1, title="VASP")
print(thisASE.nconfigs)
for i in range(thisASE.nconfigs):
    v = thisASE.configs[i].get_volume()
    s = thisASE.configs[i].get_stress()
    ss = - v * s
    print(s)
    print(ss)
'''


files = ["f1", "f2", "f10"]
files.sort()
print(files)