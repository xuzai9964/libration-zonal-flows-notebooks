import os

import h5py
import numpy as np

# data/ folder at the repository root, independent of the working directory
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")

datan = {}


def load_nonlinear_data():
    global datan
    with h5py.File(os.path.join(DATA_DIR, "nonlinearcuts.h5"), "r") as file:
        for ekman in ["E=1e-10", "E=1e-9", "E=1e-8", "E=1e-7", "E=3e-9"]:
            if ekman in file:
                datan[ekman] = {}
                for dataset in file[ekman].keys():
                    datan[ekman][dataset] = {}
                    for field in file[f"{ekman}/{dataset}"].keys():
                        datan[ekman][dataset][field] = np.array(
                            file[f"{ekman}/{dataset}/{field}"]
                        )


def load_all_data():
    load_nonlinear_data()
    return datan
