import os
import numpy as np
import shutil

from omat2cfg.cfgs.cfgs import MTPcfg, MTPcfgs, ASE_config

atomicnumbers = [26, 1, 2]

Root_Path = "/lustre/isaac24/scratch/tliang7/Fe_H_He/"

def get_cfg_from_vasprunxml(WORKPATH, folders, fheader, foutcfg, fapp,
                            fheader_mode = "equal", index=-1,
                            get_mindist=True, get_composition=True, to_feature=True,
                            auto_output_tags=False, to_supercell=True, to_forces=True,
                            to_energy=True, to_stress=True, modify_energy=False):
    listcfgs = []
    for fold in folders:
        for subfold in os.listdir(os.path.join(WORKPATH, fold)):
            isvalid = False
            if fheader_mode == "equal":
                if fheader == subfold:
                    isvalid = True
            elif fheader_mode == "in":
                if fheader in subfold:
                    isvalid = True
            if isvalid:
                fpath = os.path.join(WORKPATH, fold, subfold)
                fout = os.path.join(WORKPATH,fold)+ "_" + fapp + ".cfg"
                print("Start " + fpath)
                thisASE = ASE_config.from_vasprunxml(fpath, index=index, title=fold)
                thisASE.to_cfg(fout, atomicnumbers, nsteps=1, input_ns=None,
                   get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                   auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                   to_energy=to_energy, to_stress=to_stress,
                   modify_energy=modify_energy)

                tmpcfgs = MTPcfgs.from_file(fout)
                listcfgs += tmpcfgs.cfgs
                print("Finished " + fpath)

    tmpcfgs = MTPcfgs(listcfgs)
    tmpcfgs.to_file(foutcfg)

def get_cfg_from_vasprunxmls(WORKPATH, folders, fheader, foutcfg,
                             index=-1, nstep=1, nskip=0, offset4file=1, maxsteps=None,
                             get_mindist=True, get_composition=True, to_feature=True,
                             auto_output_tags=False, to_supercell=True, to_forces=True,
                             to_energy=True, to_stress=True, modify_energy=False):
    listcfgs = []
    for fold in folders:
        print("Start " + fold)
        fpath = os.path.join(WORKPATH, fold)
        fout = os.path.join(WORKPATH, fold)+".cfg"
        thisASE = ASE_config.from_vasprunxmls(fpath, fheader, index=index,
                                stepsize=nstep, nskip=nskip, offset4file=offset4file, maxsteps=maxsteps, title=fold)

        thisASE.to_cfg(fout, atomicnumbers, nsteps=1, input_ns=None,
               get_mindist=get_mindist, get_composition=get_composition, to_feature=to_feature,
               auto_output_tags=auto_output_tags, to_supercell=to_supercell, to_forces=to_forces,
               to_energy=to_energy, to_stress=to_stress,
               modify_energy=modify_energy)

        tmpcfgs = MTPcfgs.from_file(fout)
        listcfgs += tmpcfgs.cfgs
        print("Finished " + fpath)

    tmpcfgs = MTPcfgs(listcfgs)
    tmpcfgs.to_file(foutcfg)

def get_surface():
    thisfold = "Surfaces"
    WORKPATH = os.path.join(Root_Path, thisfold)

    foutcfg = "Surface.cfg"
    folders = ["Fe96H0He0"]
    subfold = "/surface"
    fheader = "x"
    modify_energy = False
    get_mindist =  True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress=False
    to_forces=True
    index = -1 #":": for all steps
    nstep = 1
    nskip = 0
    offset4file = 0
    listcfgs = []
    thres = "-772.0"
    thres2 = "-791.0"
    for fold in folders:
        print("Start " + fold)
        fpath = os.path.join(WORKPATH, fold + subfold)
        for scanfold in os.listdir(fpath):
            if fheader == scanfold[0:1]:
                thispath = os.path.join(fpath, scanfold)
                fout = os.path.join(WORKPATH, fold, scanfold) + ".cfg"
                try:
                    thisASE = ASE_config.from_vasprunxml(thispath, index=index,
                                title=scanfold)
                    thisASE.to_cfg(fout, atomicnumbers, nsteps=1, input_ns=None,
                        get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                        auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                        to_energy=to_energy, to_stress=to_stress,
                        modify_energy=modify_energy)

                    tmpcfgs = MTPcfgs.from_file(fout)
                    tmpcfgs.remove_cfg_by_energy(thres, condition=">")
                    tmpcfgs.remove_cfg_by_energy(thres2, condition="<")
                    listcfgs += tmpcfgs.cfgs
                except:
                    print("Doesnot read vasprunxml properly")
            print("Finished " + scanfold)
        print("Finished " + fpath)

    tmpcfgs = MTPcfgs(listcfgs)
    print(f"--- ncfgs: {tmpcfgs.ncfgs} ---")
    tmpcfgs.to_file(foutcfg)

def get_Elastic():
    thisfold = "Elastic"
    WORKPATH = os.path.join(Root_Path, thisfold)

    foutcfg = "Elastic.cfg"
    folders = ["Fe16H0He0"]
    fheaders = ["EOS", "OD", "MD"]
    modify_energy = False
    get_mindist = True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress = True
    to_forces = True
    index = -1  # ":": for all steps

    listcfgs = []
    for fold in folders:
        for fheader in fheaders:
            fpath = os.path.join(WORKPATH, fold)
            print("Start " + fpath)
            fout = os.path.join(WORKPATH, fold) + fheader + ".cfg"
            thisASE = ASE_config.from_vasprunxmls(fpath, fheader, index=index,
                                                  stepsize=1, nskip=0, offset4file=0, title=fheader)
            thisASE.to_cfg(fout, atomicnumbers, nsteps=1, input_ns=None,
                           get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                           auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                           to_energy=to_energy, to_stress=to_stress,
                           modify_energy=modify_energy)

            tmpcfgs = MTPcfgs.from_file(fout)
            listcfgs += tmpcfgs.cfgs
            print("Finished " + fpath)

    tmpcfgs = MTPcfgs(listcfgs)
    print(tmpcfgs.ncfgs)
    tmpcfgs.to_file(foutcfg)

def get_NEB():
    thisfold = "NEB"
    WORKPATH = os.path.join(Root_Path, thisfold)
    foutcfg = "NEB.cfg"
    folders = ["Fe159H0He0"]
    fheader = "0"
    modify_energy = False
    get_mindist =  True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress=True
    to_forces=True
    index = -1 #":": for all steps
    nstep = 1
    nskip = 0
    offset4file = 0
    maxsteps  = None

    get_cfg_from_vasprunxmls(WORKPATH, folders, fheader, foutcfg,
                             index=index, nstep=nstep, nskip=nskip, offset4file=offset4file, maxsteps=maxsteps,
                             get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                             auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                             to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_AIMD(mode="SPIN"):
    thisfold = "AIMD"
    WORKPATH = os.path.join(Root_Path, thisfold)

    fheader = "nose"
    modify_energy = False
    get_mindist =  True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress=True
    to_forces=True
    index = ":" #":": for all steps
    nstep = 500
    nskip = 0
    offset4file = 1
    maxsteps = 10000
    folderss = [["Fe49H2He2", "Fe49H3He2", "Fe52H2He2", "Fe54H0He0"],
                ["Fe29H3He1", "Fe30H2He1", "Fe32H0He0"],
                ["Fe49H2He2", "Fe49H3He2", "Fe52H2He2", "Fe54H0He0", "Fe29H3He1", "Fe30H2He1", "Fe32H0He0"]]
    foutcfgs = ["AIMD_Spin.cfg", "AIMD_noSpin.cfg", "AIMD_both.cfg"]

    if mode == "SPIN":
        i = 0
    elif mode == "NOSPIN":
        i = 1
    else:
        i = 2
    folders = folderss[i]
    foutcfg = foutcfgs[i]
    get_cfg_from_vasprunxmls(WORKPATH, folders, fheader, foutcfg,
                             index=index, nstep=nstep, nskip=nskip, offset4file=offset4file, maxsteps = maxsteps,
                             get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                             auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                             to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_AIMD_relax(mode="SPIN"):
    thisfold = "AIMD"
    WORKPATH = os.path.join(Root_Path, thisfold)

    fheader = "nose"
    modify_energy = False
    get_mindist =  True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress=False
    to_forces=False
    index = -1 #":": for all steps
    fheader_mode = "equal"
    fapp = "relax"
    folderss = [["Fe54H0He0"],
                ["Fe32H0He0"],
                ["Fe54H0He0", "Fe32H0He0"]]
    foutcfgs = ["AIMD_relax_Spin.cfg", "AIMD_relax_noSpin.cfg", "AIMD_relax_both.cfg"]

    if mode == "SPIN":
        i = 0
    elif mode == "NOSPIN":
        i = 1
    else:
        i = 2

    folders = folderss[i]
    foutcfg = foutcfgs[i]
    get_cfg_from_vasprunxml(WORKPATH, folders, fheader, foutcfg,
                            index=index, fheader_mode=fheader_mode, fapp=fapp,
                            get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                            auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                            to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_amorphous():
    thisfold = "Amorphous"
    WORKPATH = os.path.join(Root_Path, thisfold)
    folders = []
    for fold in os.listdir(WORKPATH):
        if "Fe49" in fold or "Fe50" in fold or "Fe51" in fold \
                or "Fe52" in fold or "Fe53" in fold or "Fe54" in fold:
            if ".cfg" not in fold:
                folders.append(fold)
    foutcfg = "Amorphous.cfg"
    fheader = "nose"
    modify_energy = False
    get_mindist = True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress = True
    to_forces = True
    index = ":"  # ":": for all steps
    nstep = 500
    nskip = 0
    maxsteps = 10000
    offset4file = 1

    get_cfg_from_vasprunxmls(WORKPATH, folders, fheader, foutcfg,
                             index=index, nstep=nstep, nskip=nskip, offset4file=offset4file, maxsteps=maxsteps,
                             get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                             auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                             to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_AIMD_Mol():
    thisfold = "AIMD_Mol"
    WORKPATH = os.path.join(Root_Path, thisfold)
    folders = ["Fe0H6He3"]

    foutcfg = "AIMD_Mol.cfg"
    fheader = "nose"
    modify_energy = False
    get_mindist = True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress = True
    to_forces = True
    index = ":"  # ":": for all steps
    nstep = 200
    nskip = 1000
    offset4file = 1
    maxsteps = 10000
    get_cfg_from_vasprunxmls(WORKPATH, folders, fheader, foutcfg,
                             index=index, nstep=nstep, nskip=nskip, offset4file=offset4file, maxsteps=maxsteps,
                             get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                             auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                             to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_Molecules():
    thisfold = "Molecules"
    WORKPATH = os.path.join(Root_Path, thisfold)
    foutcfg = "Molecular.cfg"
    folders = ["Fe0H0He2", "Fe0H0He3", "Fe0H2He0", "Fe0H3He0"]
    fheader = "relax"
    modify_energy = False
    get_mindist = True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress = False
    to_forces = False
    index = -1  # ":": for all steps
    fheader_mode = "equal"
    fapp = "relax"
    get_cfg_from_vasprunxml(WORKPATH, folders, fheader, foutcfg,
                            index=index, fheader_mode=fheader_mode, fapp=fapp,
                            get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                            auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                            to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_Molecules_scan():
    thisfold = "Molecules"
    WORKPATH = os.path.join(Root_Path, thisfold)
    foutcfg = "Molecular_scan.cfg"
    folders = ["Fe0H0He2", "Fe0H0He3", "Fe0H0He4",
               "Fe0H2He0", "Fe0H3He0", "Fe0H4He0",
               "Fe2H0He0", "Fe3H0He0", "Fe4H0He0",
               "Fe1H0He1", "Fe1H0He2", "Fe1H0He3", "Fe1H1He0",
               "Fe1H1He1", "Fe1H1He2", "Fe1H2He0", "Fe1H2He1",
               "Fe1H3He0", "Fe2H0He1", "Fe2H0He2",
               "Fe2H1He0", "Fe2H1He1", "Fe2H2He0"]

    fheader = "scan"
    modify_energy = False
    get_mindist = True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_forces = True
    to_stress = False
    index = -1  # ":": for all steps
    fheader_mode = "in"
    fapp = "scan"
    get_cfg_from_vasprunxml(WORKPATH, folders, fheader, foutcfg,
                            index=index, fheader_mode=fheader_mode, fapp=fapp,
                            get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                            auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                            to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

def get_SILs():
    thisfold = "Fe_sils"
    WORKPATH = os.path.join(Root_Path, thisfold)
    foutcfg = "SILs_relax.cfg"
    folders = ["Fe310H0He0_SIL","Fe320H0He0_SIL","Fe374H0He0_SIL", "Fe384H0He0_SIL"]

    fheader = "relax_SPIN2"
    modify_energy = False
    get_mindist = True
    to_supercell = True
    to_energy = True
    to_feature = True

    to_stress = False
    to_forces = False
    index = -1  # ":": for all steps
    fheader_mode = "equal"
    fapp = "relax"
    get_cfg_from_vasprunxml(WORKPATH, folders, fheader, foutcfg,
                            index=index, fheader_mode=fheader_mode, fapp=fapp,
                            get_mindist=get_mindist, get_composition=True, to_feature=to_feature,
                            auto_output_tags=False, to_supercell=to_supercell, to_forces=to_forces,
                            to_energy=to_energy, to_stress=to_stress, modify_energy=modify_energy)

Folds = ["AIMD", "AIMD", "AIMD_Mol", "Molecules", "Molecules",
        "NEB", "Elastic", "Surfaces",
        "Amorphous", "Fe_sils",
        "AIMD", "AIMD", "AIMD", "AIMD"]

Files = ["AIMD_relax_Spin.cfg", "AIMD_Spin.cfg", "AIMD_Mol.cfg", "Molecular.cfg", "Molecular_scan.cfg",
         "NEB.cfg", "Elastic.cfg", "Surface.cfg",
         "Amorphous.cfg", "SILs_relax.cfg",
         "AIMD_relax_noSpin.cfg", "AIMD_noSpin.cfg",
         "AIMD_relax_both.cfg", "AIMD_both.cfg"]

def make_database(foldlist, remove_ratios, ftrain, ftest, Ratios=None, mode="New", Global_Ratio=0.1):
    FIT_Path = "/lustre/isaac/scratch/tliang7/MLIPs/FeHHe"
    if isinstance(foldlist, int):
        foldlist = np.arange(foldlist, dtype=int)
    nfolds = len(foldlist)
    if Ratios is None:
        Ratios = [0.1]*nfolds

    thisMTPcfgs = MTPcfgs([])
    for i in foldlist:
        thisfname = os.path.join(Root_Path, Folds[i], Files[i])
        if os.path.isfile(thisfname):
            thisratio = Ratios[i]
            remove_ratio = remove_ratios[i]
            thisins = MTPcfgs.from_file(thisfname)
            print(f"---  start fname: {Files[i]} ncfgsthis:{thisins.ncfgs} remove_ratio:{remove_ratio} ---")
            if remove_ratio > 1.0e-6:
                thisins.remove_cfgs_by_ratio(remove_ratio)
            thisMTPcfgs.concate(thisins)
            print(f"--- finished fname: {Files[i]} ncfgsthis:{thisins.ncfgs} ncfgs: {thisMTPcfgs.ncfgs} ---")
    print(f"=== final ncfgs: {thisMTPcfgs.ncfgs} ===")
    thisMTPcfgs.cfg2database(ratio=Global_Ratio, outtrain=ftrain, outtest=ftest, mode=mode)

    shutil.copy(ftrain, FIT_Path + "/" + ftrain)
    shutil.copy(ftest, FIT_Path + "/" + ftest)