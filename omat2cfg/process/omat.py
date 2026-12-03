import os

FNAMES = ["aimd-from-PBE-1000-nvt", "aimd-from-PBE-3000-nvt", "rattled-relax",
              "rattled-300", "rattled-300-subsampled",
              "rattled-500", "rattled-500-subsampled",
              "rattled-1000", "rattled-1000-subsampled",
              "aimd-from-PBE-1000-npt", "aimd-from-PBE-3000-npt"]

ncfgs_RCCAs = [57281, 11992, 18899, 86, 109, 8606, 9360, 12306, 9474,
               43444, 3570, 29016]

Root_Path = "/lustre/isaac24/proj/UTK0035/Tao/OMat24_pickles/"

Work_Path = "/lustre/isaac24/scratch/tliang7/RHEAs_MTP_fitting/OMAT24_DataExtract/"

single_atom_energies_RCCAs = [-1.45454401, -1.81022854, -5.43583568,
                              -1.59061733, -0.63195108, -0.63572157,
                              -2.88695257, -2.72497731, -2.43046863]

single_atom_energies_FeHHeCr = [-3.08823469, -0.01417409, 0.00096153, -5.43583507]

def generate_ANstring(atomicnumbers):
    anstr = ""
    for i in atomicnumbers:
        anstr += "Z" + str(i)
    return anstr


def make_python(i, atomicnumbers, fname4custom=None):
    if i == "summary":
        fout = "summarize.py"
        fname = os.path.join(os.path.dirname(__file__), "summarize.tmp")
        with open(fname, 'r') as f:
            lines = f.readlines()
        lines[7] = "atomicnumbers =" + str(atomicnumbers) + "\n"
        with open(fout, 'w') as f:
            for line in lines:
                f.write(line)
        return fout
    elif i == "custom":
        if not isinstance(fname4custom, str):
            raise ValueError("Must provide filename ('fname4custom') for custom code.")
        fout = "myCUSTOM.py"
        with open(fname4custom, 'r') as f:
            lines = f.readlines()
        with open(fout, 'w') as f:
            for line in lines:
                f.write(line)
        return fout
    else:
        fout = "select_" + str(i) + ".py"
        if i == "sAlex":
            fname = os.path.join(os.path.dirname(__file__), "sAlex.tmp")
            with open(fname, 'r') as f:
                lines = f.readlines()
            lines[7] = "atomicnumbers =" + str(atomicnumbers) + "\n"
            with open(fout, 'w') as f:
                for line in lines:
                    f.write(line)
        else:
            fname = os.path.join(os.path.dirname(__file__), "0.tmp")
            with open(fname, 'r') as f:
                lines = f.readlines()
            lines[7] = "atomicnumbers =" + str(atomicnumbers) + "\n"
            with open(fout, 'w') as f:
                for line in lines:
                    if line[0:5] == "i = 0":
                        f.write("i = " + str(i) + "\n")
                    else:
                        f.write(line)
        return fout


def make_submission(i, fpy, Source="OPEN", ncpu=16, runtime="720:00:00"):
    fout = str(i) + ".JOB"
    fname = os.path.join(os.path.dirname(__file__), Source + ".JOB")
    with open(fname, "r") as f:
        lines = f.readlines()
    lines[1] = "#SBATCH -J " + str(i) + "JOB" + "\n"
    with open(fout, 'w') as f:
        for line in lines:
            if line[0:16] == "#SBATCH --ntasks":
                f.write("#SBATCH --ntasks=" + str(ncpu) + "\n")
            elif line[0:14] == "#SBATCH --time":
                f.write("#SBATCH --time=" + str(runtime) + "\n")
            elif line[0:7] == "python ":
                f.write("python " + fpy + "\n")
            else:
                f.write(line)
    return fout


def submit_job(fout):
    os.system("sbatch " + fout)


def run_ijob(i, atomicnumbers, Source="OPEN", ncpu=16, runtime="720:00:00", Execute=True, fname4custom=None):
    fpy = make_python(i, atomicnumbers, fname4custom=fname4custom)
    fjob = make_submission(i, fpy, Source=Source, ncpu=ncpu, runtime=runtime)

    if Execute:
        submit_job(fjob)
