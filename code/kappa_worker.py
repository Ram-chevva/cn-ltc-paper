#!/usr/bin/env python
"""
kappa_worker.py: lattice thermal conductivity with NequIP-OAM-L + phono3py (RTA, 300 K).

Usage:
    KAPPA_DEVICE=cuda|cpu RELAXED_DIR=<dir> python kappa_worker.py nequip_l <idx> <cif> <mode>

Modes:
    baseline          FC2 4x4x4, FC3 2x2x2, no pair cutoff (Table 2 uniform settings)
    cutoff_4_fc2_333  FC2 3x3x3, FC3 2x2x2, 4 A pair cutoff (reduced settings)
q-mesh 21x21x21, displacement 0.03 A, BFGS + ExpCellFilter to fmax 1e-4 eV/A.
Prints one JSON line with the full kappa tensor (Voigt: xx yy zz yz xz xy).
"""
import json, os, sys, time, traceback, warnings
from pathlib import Path

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)

MODEL_REGISTRY = {
    "nequip_l": {
        "checkpoint": "NequIP-OAM-L-0.1.nequip.zip",   # override with $NEQUIP_MODEL; https://zenodo.org/records/18775904
        "loader": "nequip_ase",
        "optimizer": "BFGS",
        "filter": "ExpCellFilter",
        "fmax": 1e-4,
    },
}

# Default supercells
SUPERCELL_FC3 = [2, 2, 2]
SUPERCELL_FC2 = [4, 4, 4]
DISPLACEMENT = 0.03
MESH = [21, 21, 21]
TEMPERATURE = 300.0
RELAX_STEPS = 300

# Per-mode config. Optional keys:
#   "fc2_sc": override default FC2 supercell (else uses SUPERCELL_FC2)
#   "fc3_sc": override default FC3 supercell (else uses SUPERCELL_FC3)
MODE_CONFIG = {
    # Uniform settings used for Table 2 (24 of 25 structures)
    "baseline":         {"cutoff_pair": None, "n_snapshots": None, "fc_calc": None},
    # Reduced settings used in the initial screen for larger cells, and for C24N32 in Table 2
    "cutoff_4_fc2_333": {"cutoff_pair": 4.0,  "n_snapshots": None, "fc_calc": None,
                         "fc2_sc": [3, 3, 3], "fc3_sc": [2, 2, 2]},
}


def log(msg):
    print(f"[worker] {msg}", file=sys.stderr, flush=True)


def load_calculator(model_id):
    cfg = MODEL_REGISTRY[model_id]
    if cfg["loader"] == "nequip_ase":
        from nequip.ase import NequIPCalculator
        return NequIPCalculator._from_saved_model(model_path=os.environ.get("NEQUIP_MODEL", cfg["checkpoint"]), device=os.environ.get("KAPPA_DEVICE", "cuda"))
    raise ValueError(f"unknown loader: {cfg['loader']}")


def get_optimizer_class(name):
    from ase.optimize import BFGS, FIRE
    return {"BFGS": BFGS, "FIRE": FIRE}[name]


def get_filter_class(name):
    from ase.filters import ExpCellFilter, FrechetCellFilter
    return {"ExpCellFilter": ExpCellFilter, "FrechetCellFilter": FrechetCellFilter}[name]


def compute_one(model_id, sample_idx, cif_path, mode):
    import numpy as np
    from pymatgen.core import Structure
    from ase import Atoms
    from phonopy.structure.atoms import PhonopyAtoms
    from phono3py import Phono3py

    cfg = MODEL_REGISTRY[model_id]
    mcfg = MODE_CONFIG[mode]
    result = {
        "model_id": model_id, "sample_idx": sample_idx, "cif_path": cif_path,
        "cif_name": Path(cif_path).name, "mode": mode,
        "cutoff_pair": mcfg["cutoff_pair"], "n_snapshots": mcfg["n_snapshots"],
        "fc_calculator": mcfg["fc_calc"],
        "fc2_supercell": mcfg.get("fc2_sc", SUPERCELL_FC2),
        "fc3_supercell": mcfg.get("fc3_sc", SUPERCELL_FC3),
        "status": "started", "stage": None,
        "n_atoms": None, "formula": None, "space_group": None,
        "kappa_xx": None, "kappa_yy": None, "kappa_zz": None, "kappa_raw": None,
        "max_force_after_relax": None, "energy_after_relax": None,
        "model_load_sec": None, "relax_sec": None, "fc2_sec": None,
        "fc3_sec": None, "bte_sec": None, "n_fc3_calls": None,
        "error_msg": None, "runtime_sec": None, "mesh": MESH, "temperature_K": TEMPERATURE, "displacement_A": DISPLACEMENT, "device": os.environ.get("KAPPA_DEVICE", "cuda"),
    }
    t_start = time.time()

    try:
        result["stage"] = "parse"
        s = Structure.from_file(cif_path)
        result["n_atoms"] = s.num_sites
        result["formula"] = s.composition.formula.replace(" ", "")
        try:
            sg = s.get_space_group_info()
            result["space_group"] = f"{sg[0]} ({sg[1]})"
        except Exception:
            result["space_group"] = "unknown"

        atoms = Atoms(
            symbols=[sp.symbol if hasattr(sp, "symbol") else str(sp) for sp in s.species],
            positions=s.cart_coords, cell=s.lattice.matrix, pbc=True,
        )

        result["stage"] = "load_model"
        t0 = time.time()
        calc = load_calculator(model_id)
        atoms.calc = calc
        result["model_load_sec"] = round(time.time() - t0, 2)

        result["stage"] = "relax"
        t0 = time.time()
        FilterCls = get_filter_class(cfg["filter"])
        OptCls = get_optimizer_class(cfg["optimizer"])
        ucf = FilterCls(atoms)
        opt = OptCls(ucf, logfile=None)
        opt.run(fmax=cfg["fmax"], steps=RELAX_STEPS)
        max_force = float(np.abs(atoms.get_forces()).max())
        e0 = float(atoms.get_potential_energy())
        result["max_force_after_relax"] = max_force
        result["energy_after_relax"] = e0
        result["relax_sec"] = round(time.time() - t0, 2)
        if not np.isfinite(e0):
            raise RuntimeError(f"non-finite energy after relax: {e0}")
        relaxed_dir = os.environ.get("RELAXED_DIR")
        if relaxed_dir:
            from ase.io import write as ase_write
            out_cif = Path(relaxed_dir) / (Path(cif_path).stem + "_nequipL_relaxed.cif")
            ase_write(str(out_cif), atoms, format="cif")
            result["relaxed_cif"] = str(out_cif)

        result["stage"] = "phono3py_setup"
        unitcell = PhonopyAtoms(
            symbols=atoms.get_chemical_symbols(), cell=atoms.get_cell(),
            scaled_positions=atoms.get_scaled_positions(),
        )
        # Use per-mode supercell overrides if defined, else fall back to globals
        fc3_sc = mcfg.get("fc3_sc", SUPERCELL_FC3)
        fc2_sc = mcfg.get("fc2_sc", SUPERCELL_FC2)
        log(f"using FC3 supercell={fc3_sc}, FC2 supercell={fc2_sc}")
        ph3 = Phono3py(unitcell, supercell_matrix=fc3_sc,
                       phonon_supercell_matrix=fc2_sc)

        # Apply mode-specific displacement generation
        gen_kwargs = {"distance": DISPLACEMENT}
        if mcfg["cutoff_pair"] is not None:
            gen_kwargs["cutoff_pair_distance"] = mcfg["cutoff_pair"]
        if mcfg["n_snapshots"] is not None:
            gen_kwargs["number_of_snapshots"] = mcfg["n_snapshots"]
            gen_kwargs["random_seed"] = 42
        ph3.generate_displacements(**gen_kwargs)

        # FC2 — always uses systematic phonon supercells (separate from FC3 mode)
        result["stage"] = "fc2"
        t0 = time.time()
        psc = ph3.phonon_supercell
        a_p = Atoms(symbols=psc.symbols, cell=psc.cell, positions=psc.positions, pbc=True)
        a_p.calc = calc
        fb2 = a_p.get_forces()
        ff2 = []
        for sc in ph3.phonon_supercells_with_displacements:
            if sc is not None:
                a = Atoms(symbols=sc.symbols, cell=sc.cell, positions=sc.positions, pbc=True)
                a.calc = calc
                ff2.append(a.get_forces() - fb2)
        ph3.phonon_forces = np.array(ff2)
        ph3.produce_fc2()
        if not np.all(np.isfinite(ph3.fc2)):
            raise RuntimeError("FC2 contains NaN/inf")
        result["fc2_sec"] = round(time.time() - t0, 2)

        # Dynamical stability check: build Phonopy from FC2, diagonalize at q-mesh,
        # count imaginary modes. FC2 already exists from produce_fc2() above.
        try:
            from phonopy import Phonopy
            # Correct construction: use the original unitcell and the actual
            # FC2 supercell matrix that phono3py used. Approach 1 with
            # phonon_primitive+identity gives wrong frequencies (validated on BAs).
            stab_phonon = Phonopy(
                unitcell=unitcell,
                supercell_matrix=ph3.phonon_supercell_matrix,
            )
            stab_phonon.force_constants = ph3.fc2
            stab_phonon.run_mesh(MESH)  # use same mesh as BTE for consistency
            mesh_dict = stab_phonon.get_mesh_dict()
            frequencies_THz = mesh_dict["frequencies"]  # shape (n_qpoints, n_branches)
            # Threshold: modes more negative than -0.05 THz are real imaginary modes
            # (ignore numerical noise near Gamma which can give tiny negative values)
            IMAG_THRESHOLD = -0.05
            n_imag = int(np.sum(frequencies_THz < IMAG_THRESHOLD))
            min_freq = float(frequencies_THz.min())
            max_freq = float(frequencies_THz.max())
            result["dynamically_stable"] = n_imag == 0
            result["n_imaginary_modes"] = n_imag
            result["min_frequency_THz"] = min_freq
            result["max_frequency_THz"] = max_freq
            log(f"stability: stable={n_imag==0}, n_imag={n_imag}, min_freq={min_freq:.3f} THz")
        except Exception as e:
            result["dynamically_stable"] = None
            result["n_imaginary_modes"] = None
            result["min_frequency_THz"] = None
            result["max_frequency_THz"] = None
            log(f"WARN stability check failed: {type(e).__name__}: {e}")

        # FC3 — different supercell iteration based on mode
        result["stage"] = "fc3"
        t0 = time.time()
        sc3 = ph3.supercell
        a_3 = Atoms(symbols=sc3.symbols, cell=sc3.cell, positions=sc3.positions, pbc=True)
        a_3.calc = calc
        fb3 = a_3.get_forces()
        # When cutoff_pair_distance is set, some entries in supercells_with_displacements
        # are None (skipped pairs). phono3py still expects an entry per index, so we pad
        # with zeros for skipped displacements.
        n_atoms_sc3 = len(sc3.symbols)
        ff3 = []
        n_actual_calls = 0
        for sc in ph3.supercells_with_displacements:
            if sc is not None:
                a = Atoms(symbols=sc.symbols, cell=sc.cell, positions=sc.positions, pbc=True)
                a.calc = calc
                ff3.append(a.get_forces() - fb3)
                n_actual_calls += 1
            else:
                # Padding for skipped (cutoff_pair) displacements
                ff3.append(np.zeros((n_atoms_sc3, 3), dtype=np.float64))
        ph3.forces = np.array(ff3)
        # Use symfc for random displacements, default phono3py code otherwise
        if mcfg["fc_calc"] is not None:
            ph3.produce_fc3(fc_calculator=mcfg["fc_calc"])
        else:
            ph3.produce_fc3()
        if not np.all(np.isfinite(ph3.fc3)):
            raise RuntimeError("FC3 contains NaN/inf")
        result["fc3_sec"] = round(time.time() - t0, 2)
        result["n_fc3_calls"] = n_actual_calls  # actual force calls (excludes cutoff-skipped pads)

        result["stage"] = "bte"
        t0 = time.time()
        ph3.mesh_numbers = MESH
        ph3.init_phph_interaction()
        ph3.run_thermal_conductivity(temperatures=[TEMPERATURE])
        kappa_tensor = ph3.thermal_conductivity.kappa[0]
        if not np.all(np.isfinite(kappa_tensor)):
            raise RuntimeError(f"kappa contains NaN/inf: {kappa_tensor}")
        result["kappa_xx"] = float(kappa_tensor.flat[0])
        result["kappa_yy_v"] = float(kappa_tensor.flat[1])
        result["kappa_zz_v"] = float(kappa_tensor.flat[2])
        result["kappa_yz"] = float(kappa_tensor.flat[3])
        result["kappa_xz"] = float(kappa_tensor.flat[4])
        result["kappa_xy"] = float(kappa_tensor.flat[5])
        result["kappa_yy"] = float(kappa_tensor.flat[1])
        result["kappa_zz"] = float(kappa_tensor.flat[2])
        result["kappa_raw"] = float(np.mean(np.asarray(kappa_tensor).ravel()[:3]))
        result["bte_sec"] = round(time.time() - t0, 2)

        result["status"] = "success"
        result["stage"] = "done"

    except Exception as e:
        result["status"] = "failed"
        result["error_msg"] = f"{type(e).__name__}: {e}"
        log(f"FAILED stage={result['stage']}: {result['error_msg']}")
        log(traceback.format_exc())

    result["runtime_sec"] = round(time.time() - t_start, 2)
    return result


def main():
    if len(sys.argv) != 5:
        print("usage: kappa_worker.py <model_id> <sample_idx> <cif_path> <mode>",
              file=sys.stderr)
        print(f"available modes: {list(MODE_CONFIG)}", file=sys.stderr)
        sys.exit(2)
    model_id   = sys.argv[1]
    sample_idx = int(sys.argv[2])
    cif_path   = sys.argv[3]
    mode       = sys.argv[4]
    if model_id not in MODEL_REGISTRY:
        print(f"unknown model_id={model_id}", file=sys.stderr); sys.exit(2)
    if mode not in MODE_CONFIG:
        print(f"unknown mode={mode}; available: {list(MODE_CONFIG)}", file=sys.stderr); sys.exit(2)
    try:
        result = compute_one(model_id, sample_idx, cif_path, mode)
        print(json.dumps(result), flush=True)
        sys.exit(0 if result["status"] == "success" else 1)
    except Exception:
        traceback.print_exc()
        sys.exit(2)


if __name__ == "__main__":
    main()
