import os
import numpy as np
import pandas as pd
import copy
import pickle
from monty.io import zopen
from pymatgen.core.lattice import Lattice
from pymatgen.core.composition import Composition

import ase
import ase.io
from omat2cfg.myglobal import float_format, significant_figure, EPA_min, EPA_max, IMPVALUE
from omat2cfg.myglobal import keys4atoms, keys4atoms_no_force
from omat2cfg.myglobal import coords_pbc, to_atom_dict, Thresholds, update_mytypes

pressure2ase = 6.24150907446e-7

class MTPcfg:
    def __init__(self, size, supercell, atoms, potential_energy, stress, features,
                 total_energy=None, kinetic_energy=None):
        """
        :param size: number of atoms
        :param supercell: lattice a 3X3 array
        :param atoms: a dataframe of id, itype, x, y, z, fx, fy, fz
        :param potential_energy: potential energy of the system
        :param stress: stress in eV, a positive number means a compressed box
        :param features: a list of feature dict
        """
        self.size = size
        self.supercell = supercell
        self.atoms = atoms
        self.potential_energy = potential_energy
        self.stress = stress
        self.features = features

        self.to_supercell = True
        self.to_energy = True
        self.to_forces = True
        self.to_stress = True
        self.to_feature = True

        if supercell is None:
            self.to_supercell = False
        elif len(supercell) == 0:
            self.to_supercell = False
        else:
            self.supercell = np.array(self.supercell).round(decimals=significant_figure)

        if self.to_supercell:
            self.lattice = Lattice(self.supercell)
        else:
            self.lattice = None

        if potential_energy is None:
            self.to_energy = False
        else:
            self.potential_energy = round(self.potential_energy, significant_figure)

        if total_energy is None:
            self.total_energy = total_energy
        else:
            self.total_energy = round(total_energy, significant_figure)

        if kinetic_energy is None:
            self.kinetic_energy = kinetic_energy
        else:
            self.kinetic_energy = round(kinetic_energy, significant_figure)

        if self.to_energy:
            self.epa = self.potential_energy / (self.size + 1.0e-20)
        else:
            self.epa = None

        if len(atoms.columns) < 8:
            self.to_forces = False

        if stress is None:
            self.to_stress = False
        elif len(stress) == 0:
            self.to_stress = False
        else:
            self.stress = np.array(self.stress).round(decimals=significant_figure)

        if features is None:
            self.to_feature = False
        elif len(features) == 0:
            self.to_feature = False

    @classmethod
    def from_asm_config(cls, config, atomicnumbers, single_atom_energies=None, features=[],
                        to_supercell=True, to_forces=True, to_energy=True, to_stress=True,
                        modify_energy=False, in_stress=None,
                        scale_cfg=False, app_scale=1.0):
        """
        :param config: an instance of  asm.atom.Atoms
        :param atomicnumbers: a list of atomic numbers index is type
         example: an input of [26, 1, 2, 27] means Fe: type 0, H type 1 He type2 and Cr type 3
        :param single_atom_energies: energy of single isolated atom of atomicnumbers
        :param features: a list of feature dict
        :param to_supercell: write supercell?
        :param to_forces: write forces?
        :param to_energy: write energy?
        :param to_stress: write stress?
        :param modify_energy: modify_energy?
        :return: an instance of MTPcfg
        """
        if scale_cfg:
            pass
        else:
            app_scale = 1.0
        mytypes = update_mytypes(atomicnumbers)
        anums = config.numbers
        atypes = mytypes[anums]
        if single_atom_energies is None:
            single_atom_energies = np.zeros(len(atomicnumbers))
        single_atom_energies = np.array(single_atom_energies)
        singleatoms = single_atom_energies[atypes]
        energy_singleatoms = np.sum(singleatoms)

        size = config.get_global_number_of_atoms()
        cs = config.get_positions()
        cs *= app_scale
        cs = cs.round(decimals=significant_figure)
        if to_forces:
            fs = config.get_forces()
            fs = fs.round(decimals=significant_figure)
        else:
            fs = None

        if to_energy:
            potential_energy = config.get_potential_energy() - energy_singleatoms
            total_energy = config.get_total_energy() - energy_singleatoms
            kinetic_energy = config.get_kinetic_energy() - energy_singleatoms
            #print(energy, total_energy, kinetic_energy)
            #print("****")
            if isinstance(modify_energy, float):
                potential_energy = modify_energy - energy_singleatoms
        else:
            potential_energy = None
            total_energy = None
            kinetic_energy = None

        if to_stress:
            if isinstance(in_stress, np.ndarray) and len(in_stress) == 6:
                stress = copy.deepcopy(in_stress)
            else:
                try:
                    stress = config.get_stress()
                    v = config.get_volume()
                    stress = -stress * v
                except:
                    stress = None
        else:
            stress = None

        if to_supercell:
            supercell = []
            for i in range(3):
                supercell.append(config.cell[i]*app_scale)
        else:
            supercell = None

        ids = np.arange(size) + 1
        if to_forces:
            atom_data = zip(ids, atypes, cs[:, 0], cs[:, 1], cs[:, 2], fs[:, 0], fs[:, 1], fs[:, 2])
            atoms = pd.DataFrame(atom_data, columns=keys4atoms)
        else:
            atom_data = zip(ids, atypes, cs[:, 0], cs[:, 1], cs[:, 2])
            atoms = pd.DataFrame(atom_data, columns=keys4atoms_no_force)
        thisins = cls(size, supercell, atoms, potential_energy, stress, features,
                      total_energy=total_energy, kinetic_energy=kinetic_energy)
        return thisins

    @classmethod
    def from_lines(cls, lines, modify_energy=False):
        """
        :param lines: lines of a cfg
        :modify_energy: a float or boolean
        :return: MTPcfg instances
        """
        if lines[0].strip() != "BEGIN_CFG":
            print("string must start with BEGIN_CFG!")
            quit()

        inext = 0
        for i in range(0, len(lines)):
            if inext < len(lines):
                line = lines[inext].strip()
                if line == "":
                    pass
                elif line[0:9] == "BEGIN_CFG":
                    potential_energy = None
                    stress = None
                    features = []
                    supercell = None
                elif line[0:4] == "Size":
                    inext += 1
                    size = str(lines[inext]).strip()
                    size = int(size)
                elif line[0:9] == "Supercell":
                    supercell = []
                    for j in range(3):
                        inext += 1
                        line = lines[inext].strip()
                        cell = list(filter(None, list(map(lambda strings: strings.strip(), line.split(" ")))))
                        if len(cell) != 3:
                            cell = list(filter(None, list(map(lambda strings: strings.strip(), line.split("\t")))))
                        for k in range(3):
                            cell[k] = float(cell[k].strip())
                        supercell.append(cell)
                elif line[0:8] == "AtomData":
                    lineheads = list(filter(None, list(map(lambda strings: strings.strip(), line.split(" ")))))
                    if len(lineheads) < 7:
                        thiscols = copy.deepcopy(keys4atoms_no_force)
                    else:
                        thiscols = copy.deepcopy(keys4atoms)

                    atoms = pd.DataFrame(columns=thiscols)
                    for j in range(size):
                        inext += 1
                        line = lines[inext].strip()
                        vals = list(filter(None, list(map(lambda strings: strings.strip(), line.split(" ")))))
                        cs = np.zeros(3, dtype=float)
                        fs = np.zeros(3, dtype=float)
                        for k in range(len(thiscols)):
                            v = vals[k].strip()
                            if k == 0:
                                thisid = int(v)
                            elif k == 1:
                                itype = int(v)
                            elif k < 5:
                                cs[k - 2] = float(v)
                            elif k < 8:
                                fs[k - 5] = float(v)
                        thisdict = to_atom_dict(thisid, itype, cs, fs)
                        atoms.loc[len(atoms)] = thisdict
                elif line[0:6] == "Energy":
                    inext += 1
                    line = str(lines[inext]).strip()
                    potential_energy = float(line)
                    if isinstance(modify_energy, float):
                        potential_energy = modify_energy

                elif line[0:10] == "PlusStress":
                    inext += 1
                    line = lines[inext].strip()
                    line = list(filter(None, list(map(lambda strings: strings.strip(), line.split(" ")))))
                    stress = np.zeros(6, dtype=float)
                    for k in range(6):
                        stress[k] = float(line[k].strip())
                elif line[0:7] == "Feature":
                    fdict = list(filter(None, list(map(lambda strings: strings.strip(), line.split(" ")))))
                    thisdict = {}
                    key = fdict[1].strip()
                    v = fdict[2].strip()
                    thisdict[key] = v
                    features.append(thisdict)
                elif line[0:7] == "END_CFG":
                    break
                inext += 1
        thisins = cls(size, supercell, atoms, potential_energy, stress, features)
        return thisins

    @classmethod
    def from_file(cls, fname, modify_energy=False):
        """
        :param fname: filename of one cfg
        :param modify_energy: boolean or float
        :return:  a MTPcfg instances
        """
        with open(fname, 'r') as fh:
            lines = fh.readlines()
        thisins = cls.from_lines(lines, modify_energy=modify_energy)
        return thisins

    @classmethod
    def from_string(cls, cfgstring, modify_energy=False):
        """
        :param cfgstring: a file with a list of CFGs
        :param modify_energy: boolean or float
        :return: a MTPcfg instance
        """
        cfgstring = cfgstring.strip()
        lines = cfgstring.split("\n")
        if lines[0].strip() != "BEGIN_CFG":
            print("string must start with BEGIN_CFG!")
            quit()
        thisins = cls.from_lines(lines, modify_energy=modify_energy)
        return thisins

    def add_a_feature(self, featdict):
        self.features.append(featdict)

    def set_energy_to(self, en):
        self.potential_energy = en

    def to_lines(self):
        lines = ["BEGIN_CFG", " " + "Size", "  " + str(self.size)]
        if self.to_supercell:
            lines.append(" " + "Supercell")
            for i in range(3):
                line = " " + str(self.supercell[i, 0]) + "    " + str(self.supercell[i, 1]) + "    " + str(
                    self.supercell[i, 2])
                lines.append(line)

        if self.to_forces:
            thisatoms = self.atoms.copy()
        else:
            thisatoms = self.atoms[keys4atoms_no_force]
        line = thisatoms.to_string(index=False, float_format=float_format)
        atomlines = line.split("\n")
        atomlines[0] = " AtomData: " + atomlines[0]
        for i in range(1, len(atomlines)):
            atomlines[i] = "          " + atomlines[i]
        lines += atomlines
        if self.to_energy:
            lines.append(" " + "Energy")
            lines.append("  " + str(self.potential_energy))
        if self.to_stress:
            lines.append(" " + "PlusStress:  xx    yy    zz    yz    xz    xy")
            line = "          "
            for i in range(6):
                line += "    " + str(self.stress[i])
            lines.append(line)
        if self.to_feature:
            for i in range(len(self.features)):
                thisfeat = self.features[i]
                line = "Feature"
                for k, v in thisfeat.items():
                    line += "    " + str(k) + "    " + str(v)
                lines.append(line)
        lines.append("END_CFG")
        return lines

    def to_string(self):
        lines = self.to_lines()
        thisstring = ""
        for i in range(len(lines)):
            if i == len(lines) - 1:
                thisstring += lines[i]
            else:
                thisstring += lines[i] + "\n"
        return thisstring

    def to_file(self, fname):
        lines = self.to_lines()
        with zopen(fname, "wt", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")

    def get_mindist(self):
        mindist = 1000.0
        for i in range(self.size - 1):
            ics = np.array([self.atoms.at[i, "cartes_x"], self.atoms.at[i, "cartes_y"], self.atoms.at[i, "cartes_z"]])
            for j in range(i + 1, self.size):
                jcs = np.array(
                    [self.atoms.at[j, "cartes_x"], self.atoms.at[j, "cartes_y"], self.atoms.at[j, "cartes_z"]])
                cs = ics - jcs
                dist = np.linalg.norm(coords_pbc(cs, self.lattice))
                if dist < mindist:
                    mindist = dist
        return round(mindist, significant_figure)

class MTPcfgs:
    def __init__(self, cfgs):
        self.cfgs = cfgs
        self.ncfgs = len(self.cfgs)

    @classmethod
    def from_file(cls, fname):
        """
        :param fname: a file with a list of CFGs
        :return: a list of MTPcfg instances
        """
        with open(fname, 'r') as fh:
            lines = fh.readlines()

        list_ins = []
        ncfgs = 0
        for i in range(0, len(lines)):
            line = lines[i].strip()
            if line == "":
                pass
            elif line[0:9] == "BEGIN_CFG":
                thislines = []
                thislines.append(line)
            elif line[0:7] == "END_CFG":
                thislines.append(line)
                thisins = MTPcfg.from_lines(thislines)
                list_ins.append(thisins)
                ncfgs += 1
            else:
                thislines.append(line)
            if ncfgs > 0 and ncfgs % 1000 == 0:
                print(f"Have loaded {ncfgs} configurations.")
        return cls(list_ins)

    def to_file(self, fname):
        with zopen(fname, "wt", encoding="utf-8") as f:
            for i in range(self.ncfgs):
                lines = self.cfgs[i].to_lines()
                if i == 0:
                    f.write("\n".join(lines) + "\n")
                else:
                    f.write("\n")
                    f.write("\n".join(lines) + "\n")

    def select_cfgs(self, inds):
        if isinstance(inds, int):
            inds = np.array([inds])
        else:
            inds = np.array(inds)
        self.cfgs = np.array(self.cfgs)[inds]
        self.cfgs = list(self.cfgs)
        self.ncfgs = len(self.cfgs)

    def select_cfgs_by_elements(self, elements, style="INC"):
        inds = []
        for i in range(self.ncfgs):
            cfg = self.cfgs[i]
            thisc = ""
            for feat in cfg.features:
                if "composition" in feat:
                    thisc = feat["composition"]

            if len(thisc) > 0:
                comp = Composition(thisc)
                eles = []
                for el in comp.elements:
                    eles.append(el.symbol)

                isvalid = True
                if style[0:3].upper() == "EXA":
                    if len(eles) != len(elements):
                        isvalid = False
                if isvalid:
                    for sym in elements:
                        if sym in eles:
                            if style[0:3].upper() == "EXC":
                                isvalid = False
                                break
                        else:
                            if style[0:3].upper() == "INC" or style[0:3].upper() == "EXA":
                                isvalid = False
                                break
            else:
                isvalid = False

            if isvalid:
                    inds.append(i)

        if len(inds) > 0:
            self.select_cfgs(inds)

    def select_cfgs_by_ncompons(self, ncompons):
        if isinstance(ncompons, int):
            ncompons = [ncompons]

        inds = []
        for i in range(self.ncfgs):
            cfg = self.cfgs[i]
            thisc = ""
            for feat in cfg.features:
                if "composition" in feat:
                    thisc = feat["composition"]

            isvalid = False
            if len(thisc) > 0:
                comp = Composition(thisc)
                neles = len(comp.elements)
                if neles in ncompons:
                    isvalid = True
            if isvalid:
                    inds.append(i)
        if len(inds) > 0:
            self.select_cfgs(inds)

    def remove_cfgs(self, inds):
        if isinstance(inds, int):
            inds = np.array([inds])
        else:
            inds = np.array(inds)
        if self.ncfgs >= len(inds):
            goodinds = np.delete(np.arange(self.ncfgs, dtype=int), inds)
            self.cfgs = np.array(self.cfgs)[goodinds]
            self.cfgs = list(self.cfgs)
            self.ncfgs = len(self.cfgs)
        print(f"Number of configures after removal is {self.ncfgs}!")

    def remove_multiply_cfgs_by_ratio(self, ratio):
        if ratio <= 1:
            nremove = int(self.ncfgs * ratio)
            inds = np.arange(self.ncfgs, dtype=int)
            np.random.shuffle(inds)
            inds = inds[0:nremove]
            if len(inds) > 0:
                self.remove_cfgs(inds)
        else:
            ratio = int(ratio)
            self.cfgs *= ratio
            self.ncfgs = len(self.cfgs)


    def remove_cfg_by_energy(self, thres, condition=">"):
        inds = []
        for i in range(self.ncfgs):
            cfg = self.cfgs[i]
            e = cfg.potential_energy
            if isinstance(e, float):
                thisstring = "e " + condition + str(thres)
                if eval(thisstring):
                    inds.append(i)
        if len(inds) > 0:
            self.remove_cfgs(inds)


    def remove_cfg_by_mindist(self, minv, maxv=None):
        if isinstance(maxv, float) or isinstance(maxv, int):
            pass
        else:
            maxv = 1000000

        inds = []
        for i in range(self.ncfgs):
            cfg = self.cfgs[i]
            isvalid = True
            for featdict in cfg.features:
                if "mindist" in featdict:
                    mindist = featdict["mindist"]
                    if float(mindist) < minv:
                        isvalid = False
                    if float(mindist) > maxv:
                        isvalid = False
            if not isvalid:
                inds.append(i)

        if len(inds) > 0:
            self.remove_cfgs(inds)

    def concate(self, ins):
        self.cfgs = self.cfgs + ins.cfgs
        self.ncfgs = len(self.cfgs)


    def potential2cohesive(self, symbols, single_atom_energies):
        def compstr2energy_single_atoms(compstr, symbols, single_atom_energies):
            c = Composition(compstr)
            e = 0
            for sym in c.as_dict():
                n = c.as_dict()[sym]
                try:
                    i = symbols.index(sym)
                except:
                    raise ValueError(f"{sym} is not included in {symbols}!")
                e += single_atom_energies[i] * n
            return e

        for i in range(self.ncfgs):
            cfg = self.cfgs[i]
            isvalid = True
            if not isinstance(cfg.potential_energy, float):
                isvalid = False

            if isvalid:
                compstr = ""
                for feature in cfg.features:
                    if "composition" in feature:
                        compstr = feature["composition"]
                if len(compstr) > 0:
                    e = compstr2energy_single_atoms(compstr, symbols, single_atom_energies)
                cfg.potential_energy -= e
                if isinstance(cfg.total_energy, float):
                    cfg.total_energy -= e

    def cfg2database(self, ratio=0.1, outtrain="train.cfg", outtest="test.cfg", mode="APP"):
        if mode[0:3].upper() == "NEW":
            if os.path.isfile(outtest):
                os.remove(outtest)
            if os.path.isfile(outtrain):
                os.remove(outtrain)

        rannums = np.random.rand(self.ncfgs)
        for i in range(self.ncfgs):
            rannum = rannums[i]
            lines = self.cfgs[i].to_lines()
            if rannum < ratio:
                if os.path.isfile(outtest):
                    with zopen(outtest, "at", encoding="utf-8") as f:
                        f.write("\n")
                        f.write("\n".join(lines) + "\n")
                else:
                    with zopen(outtest, "wt", encoding="utf-8") as f:
                        f.write("\n".join(lines) + "\n")
            else:
                if os.path.isfile(outtrain):
                    with zopen(outtrain, "at", encoding="utf-8") as f:
                        f.write("\n")
                        f.write("\n".join(lines) + "\n")
                else:
                    with zopen(outtrain, "wt", encoding="utf-8") as f:
                        f.write("\n".join(lines) + "\n")
class ASE_config:
    def __init__(self, configs, title="VASP"):
        if isinstance(configs, list):
            pass
        elif isinstance(configs, np.ndarray):
            configs = list(configs)
        elif isinstance(configs, ase.atoms.Atoms):
            configs = [configs]
        else:
            print("configs must be ase.atoms.Atoms or a list of ase.atoms.Atoms.")
            quit()
        self.configs = configs
        self.nconfigs = len(self.configs)
        self.title = title

    def to_pickle(self, filename):
        with open(filename, 'wb') as f:
            pickle.dump(self, f)

    @classmethod
    def from_pickle(cls, filename):
        thisins = None
        if os.path.isfile(filename):
            with open(filename, 'rb') as f:
                try:
                    thisins = pickle.load(f)
                except:
                    raise ValueError("Cannot load pickle file to ASE_config!")
        else:
            raise ValueError(filename + " is not existed.")
        return thisins

    @staticmethod
    def dump_to_pickle(configs, filename):
        '''
        :param configs: List of ASE Atoms. Use to convert OMAT Atoms module to ASE Atoms module
        :param filename:
        :return: None
        '''
        with open(filename, 'wb') as f:
            pickle.dump(configs, f)

    @staticmethod
    def load_from_pickle(filename):
        """
        :param filename: Load a list of ASE Atoms objects from file
        :return: List of ASE Atoms objects
        """

        with open(filename, 'rb') as f:
            configs = pickle.load(f)
        return configs

    @staticmethod
    def selected_by_atomicnumbers(thiscfgs, atomicnumbers):
        ncfgs = len(thiscfgs)
        selcfgs = []
        for i in range(ncfgs):
            config = thiscfgs[i]
            thisANs = config.numbers
            thisANs = np.unique(thisANs)
            isvalid = True
            for AN in thisANs:
                if AN in atomicnumbers:
                    pass
                else:
                    isvalid = False
                    break
            if isvalid:
                selcfgs.append(config)
        return selcfgs

    @staticmethod
    def validate_by_epa(config, vmin=EPA_min, vmax=EPA_max):
        isvalid = True
        try:
             potential_energy = config.get_potential_energy()
        except:
            isvalid = False
        if isvalid:
            size = config.get_global_number_of_atoms()
            if size < 1:
                isvalid = False
            else:
                epa = potential_energy / size
                if epa < vmin or epa > vmax:
                    isvalid = False
        return isvalid

    @staticmethod
    def get_mindist(config):
        size = config.get_global_number_of_atoms()
        cs = config.get_positions()
        latt = Lattice(config.cell[:])
        mindist = 1000.0
        for i in range(size - 1):
            ics = cs[i]
            for j in range(i + 1, size):
                jcs = cs[j]
                dc = ics - jcs
                dist = np.linalg.norm(coords_pbc(dc, latt))
                if dist < mindist:
                    mindist = dist
        return round(mindist, significant_figure)

    @staticmethod
    def get_composition_string(config):
        thissyms = config.symbols
        vals, counts = np.unique(thissyms, return_counts=True)
        s = ""
        for i in range(len(vals)):
            sym = vals[i]
            count = counts[i]
            s += str(sym) + str(count)
        return s

    @staticmethod
    def is_to_supercell(config):
        to_supercell = True
        pbcs = config.get_pbc()
        if not pbcs[0]:
            to_supercell = False
        return to_supercell

    @staticmethod
    def is_to_forces(config, thresholds=Thresholds):
        to_forces = True
        forces = config.get_forces()
        fmax = np.max(np.absolute(forces))
        if fmax < thresholds["forces"]:
            to_forces = False
        return to_forces

    @staticmethod
    def is_to_stress(config, thresholds=Thresholds):
        to_stress = True
        stress = config.get_stress()
        v = config.get_volume()
        stress = -stress * v
        smax = np.max(np.absolute(stress))
        if smax < thresholds["stress"]:
            to_stress = False
        return to_stress
    @staticmethod
    def auto_output_tags(config, thresholds=Thresholds, check_supercell=True, check_forces=False, check_stress=False):
        to_supercell = True
        to_forces = True
        to_stress = True
        if check_supercell:
            to_supercell = ASE_config.is_to_supercell(config)
        if check_forces:
            to_forces = ASE_config.is_to_forces(config, thresholds=thresholds)
        if to_supercell:
            if check_stress:
                to_stress = ASE_config.is_to_stress(config, thresholds=thresholds)
        else:
            to_stress = False
        return to_supercell, to_forces, to_stress

    def summarize_and_print(self, forces=False, nmax=40):
        pes = []
        maxfs = []
        for i in range(self.nconfigs):
            conf = self.configs[i]
            pe = conf.get_potential_energy()
            pes.append(pe)
            if forces:
                fs = conf.get_forces()
                maxf = np.max(np.absolute(fs))
                maxfs.append(maxf)
            if self.nconfigs < nmax:
                if forces:
                    print(f" i:{i} pot_energy:{pe} max force:{maxf}")
                else:
                    print(f" i:{i} pot_energy:{pe}")
                print("-----")

        if self.nconfigs >= 5:
            pes = np.array(pes)
            pe_mean = np.mean(pes)
            pe_std = np.std(pes)
            print(f"pe mean:{pe_mean} pe stdev:{pe_std}")
            if forces:
                maxfs = np.array(maxfs)
                maxf_mean = np.mean(maxfs)
                maxf_std = np.std(maxfs)
                print(f"maxforce mean:{maxf_mean} maxforce stdev:{maxf_std}")
        print(f"== finished fold:{self.title} ==")


    @classmethod
    def from_vasprunxml(cls, filepath, index=":", filename="vasprun.xml",
                        nskip=0, stepsize=1, maxsteps=None, take_last=True, title="VASP"):
        """
        :param filepath: filepath for vasprun.xml
        :param index:
            index = 0 : first configuration
            index=-2: second to last
            index=':' or index=slice(None): all
            index='-3:' or index=slice(-3, None): three last
            index='::2' or index=slice(0, None, 2): even
            index='1::2' or index=slice(1, None, 2): odd
        :param filename: default from vasprun.xml. Options is OUTCAR
        :param title: a string shows the title of this vasp run
        :return: list of ASE.atoms.Atoms
        """
        if not isinstance(maxsteps, int):
            maxsteps = 1000000000000

        try:
            ase.io.write("out" + ".traj", ase.io.read(os.path.join(filepath, filename), index=index))
            configs = ase.io.read("out.traj", index=index)
        except:
            print("WARNING: ASE does NOT extract Atoms objects properly!")
            configs = []

        #ase.io.write("out" + ".traj", ase.io.read(os.path.join(filepath, filename), index=index))
        #configs = ase.io.read("out.traj", index=index)
        if isinstance(configs, ase.atoms.Atoms):
            configs = [configs]
        n = len(configs)
        nsteps = int(n/stepsize)
        nskip = min(nskip, n - 1)
        cs = []
        if nsteps == 0:
            if n > 0:
                cs.append(configs[-1])
        else:
            for i in range(nsteps):
                ithis = (i + 1) * stepsize - 1
                if nskip <= ithis and ithis <= maxsteps:
                    cs.append(configs[ithis])
            if take_last and ithis < n - 1:
                cs.append(configs[-1])
        thisins = cls(cs, title=title)
        return thisins

    @classmethod
    def from_OUTCAR(cls, filepath, index=":", nskip=0, stepsize=1, maxsteps=None, take_last=True, title="VASP"):
        """
        :param filepath: filepath for vasprun.xml
        :param index:
            index = 0 : first configuration
            index=-2: second to last
            index=':' or index=slice(None): all
            index='-3:' or index=slice(-3, None): three last
            index='::2' or index=slice(0, None, 2): even
            index='1::2' or index=slice(1, None, 2): odd
        :param title: a string shows the title of this vasp run
        :return: list of ASE.atoms.Atoms
        """
        if not isinstance(maxsteps, int):
            maxsteps = 1000000000000
        try:
            ase.io.write("out" + ".traj", ase.io.read(filepath + "/OUTCAR", index=index))
            configs = ase.io.read("out.traj", index=index)
        except:
            print("WARNING: ASE does NOT extract Atoms objects properly!")
            configs = []
        if isinstance(configs, ase.atoms.Atoms):
            configs = [configs]
        n = len(configs)
        nsteps = int(n/stepsize)
        nskip = min(nskip, n - 1)
        cs = []
        if nsteps == 0:
            if n > 0:
                cs.append(configs[-1])
        else:
            for i in range(nsteps):
                ithis = (i + 1) * stepsize - 1
                if nskip <= ithis and ithis <= maxsteps:
                    cs.append(configs[ithis])
            if take_last and ithis < n - 1:
                cs.append(configs[-1])
        thisins = cls(cs, title=title)
        return thisins

    @classmethod
    def from_vasprunxmls(cls, filepath, fileheader, condition="start", input_files=None, index=":",
                         last_file_only=False, filename="vasprun.xml",
                         stepsize=100, nskip=0, offset4file=0, maxsteps=None, take_last=False, title="VASP"):
        """
        :param filepath: filepath for vasp runs
        :param fileheader: fileheader for sequential vasp runs
        :param stepsize: increment MD step for each folder with fileheader
        :param condition: condition for filename and fileheader
        :param index: ase.io.read for index
        :param filename: default is vasprun.xml. OUTCAR is another option
        :param title: a string shows the title of this vasp run
        :param nskip: skip first nskip runs
        :param offset4file: offset first steps to avoid wild value in continuous run (especially for magmom)
        :param maxsteps: maximum steps
        :return: list of ASE.atoms.Atoms
        """
        condition = condition.upper()
        if not isinstance(maxsteps, int):
            maxsteps = 1000000000000

        files = []
        for f in os.listdir(filepath):
            if condition[0:3] == "INC":
                if fileheader in f:
                    files.append(f)
            elif condition[0:3] == "STA":
                if f[0:len(fileheader)] == fileheader:
                    files.append(f)
            else:
                if fileheader == f:
                    files.append(f)
        if isinstance(input_files, list):
            files = input_files[0:len(input_files)]
        files.sort()
        nfiles = len(files)
        ifilestart = 0
        ifileend = nfiles
        if index != ":":
            stepsize = 1
            nskip = 0
            offset4file = 0
        if last_file_only:
            ifilestart = nfiles - 1
            ifileend = nfiles

        if offset4file < stepsize:
            offset4file = 0

        configs = []
        istart = 0
        iglobal = 0
        cs = []
        nsteps = 0
        for ifile in range(ifilestart, ifileend):
            f = files[ifile]
            thisf = os.path.join(filepath, f, filename)
            if os.path.isfile(thisf):
                print(f"starting file: {f} ...")
                ase.io.write("out" + ".traj", ase.io.read(thisf, index=index))
                cs = ase.io.read("out.traj", index=index)
                if isinstance(cs, ase.atoms.Atoms):
                    cs = [cs]
                n = len(cs)
                nsteps = int(n / stepsize)
                offset4file_this = min(offset4file, n - 1)
                if ifile == 0:
                    nskip_this = min(nskip, n - 1)
                else:
                    nskip_this = nskip

                thiscs = []
                if stepsize > n:
                    thiscs.append(cs[-1])
                else:
                    if ifile != nfiles - 1:
                        cs = cs[0: nsteps * stepsize]
                    for i in range(nsteps):
                        ithis = (i + 1) * stepsize - 1
                        iglobal = istart + ithis
                        if iglobal >= nskip_this and iglobal <= maxsteps:
                            if offset4file_this <= ithis:
                                thiscs.append(cs[(i + 1) * stepsize - 1])

                istart += nsteps * stepsize
                configs += thiscs
                print(f"finished file: {f} ...")

        if iglobal < maxsteps:
            ithis = nsteps * stepsize - 1
            if (nsteps + 1) * stepsize < len(cs):
                configs += [cs[(nsteps + 1) * stepsize - 1]]
                ithis = (nsteps + 1) * stepsize - 1

        if take_last and ithis < len(cs) - 1:
            configs += [cs[n - 1]]
                
        thisins = cls(configs, title=title)
        return thisins

    @classmethod
    def from_omat_pickle(cls, filepath, atomicnumbers, index=":",
                         select_by_elements=False, title="OMAT"):
        files = []
        for f in os.listdir(filepath):
            if ".pickle" in f:
                files.append(f)
        files.sort()
        nfiles = len(files)

        if index == ":":
            inds = np.arange(nfiles, dtype=int)
        elif isinstance(index, int):
            inds = [index]
        elif isinstance(index, list) or isinstance(index, np.ndarray):
            inds = copy.deepcopy(index)
        else:
            print("Invalid index")
            quit()

        configs = []
        for f in files:
            thisf = os.path.join(filepath, f)
            thiscfgs = ASE_config.load_from_pickle(thisf)
            print(f"=== start file:{f} ncfgs:{len(thiscfgs)} ===")
            if select_by_elements:
                selcfgs = ASE_config.selected_by_atomicnumbers(thiscfgs, atomicnumbers)
                configs += selcfgs
            else:
                configs += thiscfgs
            print(f"=== finished file:{f} ncfgs:{len(configs)} ===")
        thisins = cls(configs, title=title)
        return thisins

    def get_features(self, ind, get_mindist=True, get_composition=True):
        features = []
        featdict = {}
        featdict["from"] = self.title + "_" + str(ind) + ".traj"
        features.append(featdict)
        mindist = IMPVALUE
        if get_mindist:
            mindist = ASE_config.get_mindist(self.configs[ind])
            featdict = {}
            featdict["mindist"] = mindist
            features.append(featdict)
        if get_composition:
            s = ASE_config.get_composition_string(self.configs[ind])
            featdict = {}
            featdict["composition"] = s
            features.append(featdict)
        return features, mindist

    def to_cfg(self, fname, atomicnumbers, nsteps=1, input_ns=None,
               single_atom_energies=None, get_mindist=True, get_composition=True, to_feature=True,
               auto_output_tags=False, thresholds=Thresholds,
               to_supercell=True, to_forces=True, to_energy=True, to_stress=True,
               modify_energy=False, stresses=None,
               scale_cfg=False, app_scale=1.0,
               validate=True, vmin=EPA_min, vmax=EPA_max):
        if input_ns is None:
            input_ns = np.arange(self.nconfigs, dtype=int)
        else:
            nsteps = 1

        print(f"Number of configures in {self.title} is {self.nconfigs}!")

        with zopen(fname, "wt", encoding="utf-8") as f:
            ifile = 0
            mindist_all = IMPVALUE
            for i in range(len(input_ns)):
                if i % nsteps == 0:
                    ic = input_ns[i]
                    config = self.configs[ic]
                    if isinstance(stresses, np.ndarray):
                        thisstress = stresses[ic, :]
                    else:
                        thisstress = None

                    if to_feature:
                        features, mindist = self.get_features(ic, get_mindist=get_mindist,
                                                              get_composition=get_composition)
                        if mindist < mindist_all:
                            mindist_all = mindist
                    else:
                        features = []

                    isvalid = True
                    if validate:
                        isvalid = ASE_config.validate_by_epa(config, vmin=vmin, vmax=vmax)

                    if isvalid and auto_output_tags:
                        to_supercell, to_forces, to_stress = \
                                         ASE_config.auto_output_tags(config, thresholds=thresholds)

                    if isvalid:
                        thismtp = MTPcfg.from_asm_config(config, atomicnumbers=atomicnumbers,
                                                         single_atom_energies=single_atom_energies, features=features,
                                                         to_supercell=to_supercell, to_forces=to_forces,
                                                         to_energy=to_energy, to_stress=to_stress,
                                                         modify_energy=modify_energy, in_stress=thisstress,
                                                         scale_cfg=scale_cfg, app_scale=app_scale)
                        lines = thismtp.to_lines()
                        if ifile == 0:
                            f.write("\n".join(lines) + "\n")
                        else:
                            f.write("\n")
                            f.write("\n".join(lines) + "\n")
                        ifile += 1
        print(f"Minimum distance of all configures is {mindist_all}!")

class ASE_LMP_config(ASE_config):
    def __init__(self, configs, stresses, title="LAMMPS"):
        super().__init__(configs, title=title)
        if stresses is None:
            stresses = [[] for _ in range(self.nconfigs)]
        elif isinstance(stresses, list):
            stresses = np.array(stresses)
        if len(stresses.shape) == 1:
            stresses = np.array([stresses])
        if stresses.shape[1] == 0 or stresses.shape[1] == 6:
            pass
        else:
            raise ValueError("Stress is either empty or 6 components (xx, yy, zz, yz, xz, xy) array. ")
        self.stresses=stresses

    @staticmethod
    def get_pressures_from_lammps(filepath, header="p", filename="log.lammps"):
        from pymatgen.io.lammps.outputs import parse_lammps_log
        ####both ASE and MTP in traditional Voigt order(xx, yy, zz, yz, xz, xy)
        ###lammps is in xx, yy, zz, xy, xz, yz
        ###ASE and lammps uses different signs.
        cols = []
        for i in range(3):
            cols.append("c_" + header + "[" + str(i+1) + "]")
        cols.append("c_" + header + "[6]")
        cols.append("c_" + header + "[5]")
        cols.append("c_" + header + "[4]")
        filename = os.path.join(filepath, filename)
        runs = parse_lammps_log(filename=filename)

        if len(runs) == 0:
            return np.array([])
        else:
            for irun in range(len(runs)):
                df_run = runs[irun]
                if irun == 0:
                    df_all = df_run.copy(deep=True)
                else:
                    df_all = pd.concat([df_all, df_run])

            if cols[0] in df_all.columns:
                stresses = []
                if len(df_all) > 0:
                    for i in range(6):
                        stresses.append(df_all[cols[i]].to_numpy())
                stresses = np.array(stresses)
                ###ASE and lammps uses different signs
                stresses = - stresses * pressure2ase
                return stresses.T
            else:
                print("WARNING: LAMMPS log does NOT contain pressure!")
                print("Use 'compute pressure' and output 6 pressure components in LAMMPS log file.")
                return np.array([])

    @classmethod
    def from_lammps_data(cls, filepath, filename, atom_style, Z_of_type, title="LAMMPS"):
        f = os.path.join(filepath, filename)
        try:
            config = ase.io.read(f, Z_of_type=Z_of_type, style=atom_style, format='lammps-data')
            configs = [config]
        except:
            print("WARNING: ASE does NOT extract Atoms objects from LAMMPS data properly!")
            configs = []
        stresses = np.array([])
        thisins = cls(configs, stresses, title=title)
        return thisins

    @classmethod
    def from_lammps_dump(cls, filepath, filename, specorder, index=":",
                         nskip=0, stepsize=1, maxsteps=None, take_last=False,
                         get_stress=True, header4pressure="p", logfile="log.lammps", title="lammps_dump"):
        """
        :param filepath: filepath for vasprun.xml
        :param index:
            index = 0 : first configuration
            index=-2: second to last
            index=':' or index=slice(None): all
            index='-3:' or index=slice(-3, None): three last
            index='::2' or index=slice(0, None, 2): even
            index='1::2' or index=slice(1, None, 2): odd
        :param filename: default from vasprun.xml. Options is OUTCAR
        :param title: a string shows the title of this vasp run
        :return: list of ASE.atoms.Atoms
        """
        if not isinstance(maxsteps, int):
            maxsteps = 1000000000000

        if index != ":":
            stepsize = 1
            nskip = 0

        try:
            f = os.path.join(filepath, filename)
            configs = ase.io.read(f, specorder=specorder, index=index, format='lammps-dump-text')
        except:
            print("WARNING: ASE does NOT extract Atoms objects from LAMMPS dump properly!")
            configs = []

        if isinstance(configs, ase.atoms.Atoms):
            configs = [configs]

        n = len(configs)
        pressures = []
        if get_stress:
            if index == -1 or index == ":":
                pass
            else:
                raise ValueError("Get 6 stress can only use when index is ':' or -1.")
            pressures = ASE_LMP_config.get_pressures_from_lammps(filepath, header=header4pressure, filename=logfile)
            if index == -1:
                pressures = np.array([pressures[len(pressures) - 1, :]])
            npressures = len(pressures)
            if npressures != n:
                raise ValueError("Inconsistent length of configurations and stresses!")

        nsteps = int(n/stepsize)
        nskip = min(nskip, n - 1)
        cs = []
        stresses = []
        if nsteps == 0:
            if n > 0:
                cs.append(configs[-1])
                if get_stress:
                    stresses.append(pressures[len(pressures) - 1, :])
        else:
            ithis = 0
            for i in range(nsteps):
                ithis = (i + 1) * stepsize - 1
                if nskip <= ithis and ithis <= maxsteps:
                    cs.append(configs[ithis])
                    if get_stress:
                        stresses.append(pressures[ithis, :])
            if take_last and ithis < n - 1:
                cs.append(configs[-1])
                if get_stress:
                    stresses.append(pressures[len(pressures) - 1, :])
        thisins = cls(cs, np.array(stresses), title=title)
        return thisins

    @classmethod
    def from_lammps_dumps(cls, filepath, fileheader, specorder, index=":",
                          nskip=0, stepsize=1, maxsteps=None, take_last=False,
                          get_stress=True, header4pressure="p", logfile="log.lammps", title="lammps_dump"):
        if not isinstance(maxsteps, int):
            maxsteps = 1000000000000

        files = []
        for f in os.listdir(filepath):
            if fileheader in f:
                files.append(f)
        configs = []
        for i in range(len(files)):
            f = files[i]
            thisins, tmpstress = cls.from_lammps_dump(filepath, f, specorder, index=index)
            configs += thisins.configs

        n = len(configs)
        pressures = []
        if get_stress:
            if index == -1 or index == ":":
                pass
            else:
                raise ValueError("Get 6 stresses can only use when index is ':' or -1.")
            pressures = ASE_config.get_pressures_from_lammps(filepath, header=header4pressure, filename=logfile)
            if index == -1:
                pressures = np.array([pressures[len(pressures) - 1, :]])
            npressures = len(pressures)
            if npressures != n:
                raise ValueError("Inconsistent length of configurations and stresses!")

        nsteps = int(n / stepsize)
        nskip = min(nskip, n - 1)
        cs = []
        stresses = []
        if nsteps == 0:
            if n > 0:
                cs.append(configs[-1])
                if get_stress:
                    stresses.append(pressures[len(pressures) - 1, :])
        else:
            for i in range(nsteps):
                ithis = (i + 1) * stepsize - 1
                if nskip <= ithis and ithis <= maxsteps:
                    cs.append(configs[ithis])
                    if get_stress:
                        stresses.append(pressures[ithis, :])

            if take_last and ithis < n - 1:
                cs.append(configs[-1])
                if get_stress:
                    stresses.append(pressures[len(pressures) - 1, :])
        thisins = cls(cs, np.array(stresses), title=title)
        return thisins

    def ASE_LMP_to_cfg(self, fname, atomicnumbers, nsteps=1, input_ns=None,
                       single_atom_energies=None, get_mindist=True, get_composition=True, to_feature=True,
                       auto_output_tags=False, thresholds=Thresholds,
                       to_supercell=True, to_forces=True, to_energy=True, to_stress=True,
                       scale_cfg=False, app_scale=1.0,
                       modify_energy=False):

        self.to_cfg(fname, atomicnumbers, nsteps=nsteps, input_ns=input_ns,
                    single_atom_energies=single_atom_energies, get_mindist=get_mindist,
                    get_composition=get_composition, to_feature=to_feature,
                    auto_output_tags=auto_output_tags, thresholds=thresholds,
                    to_supercell=to_supercell, to_forces=to_forces, to_energy=to_forces, to_stress=to_stress,
                    modify_energy=modify_energy, stresses=self.stresses,
                    scale_cfg=scale_cfg, app_scale=app_scale)

