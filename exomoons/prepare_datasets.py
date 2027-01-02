"""Convert the saved P27d runs to PyORBIT datasets and paired fit configurations."""

import argparse
import importlib.util
import json
from pathlib import Path
import pickle
import re

import numpy as np
import yaml


DEFAULT_SOURCE = Path.home() / "CODE/RM_REVOLUTIONS/paper_update_P27d"
NOTEBOOK = "RMR_paper_numbers_figures.ipynb"
RUN_NAME = re.compile(
    r"(?P<system>.+)_(?P<case>vsini(?P<vsini>\d+)_macro(?P<macro>\d+)"
    r"_onbary(?P<onbary>True|False)_(?:moon|nomoon))"
)


def load_settings(notebooks):
    """Reuse the settings cell defining the injected parameters and noise levels."""
    constants_file = notebooks / "constants.py"
    spec = importlib.util.spec_from_file_location("p27d_constants", constants_file)
    constants = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(constants)

    notebook = notebooks / NOTEBOOK
    cells = json.loads(notebook.read_text(encoding="utf-8"))["cells"]
    settings_cell, = (
        source
        for cell in cells
        if cell["cell_type"] == "code"
        for source in ["".join(cell["source"])]
        if "def make_star(" in source and "systems = {" in source
    )
    settings = {"np": np, "constants": constants}
    exec(compile(settings_cell, str(notebook), "exec"), settings)
    return settings


def save_series(path, times, values, uncertainty, exptime, description):
    disabled = np.full(times.size, -1, dtype=int)
    np.savetxt(
        path,
        np.column_stack((
            times, values, np.full(times.size, uncertainty),
            disabled, disabled, disabled, np.full(times.size, exptime),
        )),
        fmt=("%.10f", "%.14g", "%.9g", "%d", "%d", "%d", "%.3f"),
        header=(
            "epoch value error jitter offset subset exptime\n"
            f"epoch in days relative to the simulated Tc=0; exptime in seconds; {description}"
        ),
    )


def save_datasets(folder, run, settings):
    out = run["out"]
    times = settings["x0"]
    exptime = settings["exptime"]
    rv = run["rv"]
    observed = out["ccf_observed"]
    blocked = out["ccf_eclipsed"]
    master = out["ccf_star"]
    axis = out["ccf_rv_grid"]
    if (
        rv.shape != times.shape
        or run["flag"].shape != times.shape
        or np.any(run["flag"] < 0)
        or observed.shape != (times.size, axis.size)
        or observed.shape != blocked.shape
        or master.shape != axis.shape
        or not all(np.isfinite(values).all() for values in (rv, observed, blocked, master, axis))
    ):
        raise ValueError(f"Inconsistent source arrays or unsuccessful RV extraction for {folder}")
    if not np.allclose(np.diff(axis), 0.125):
        raise ValueError(f"Unexpected CCF velocity sampling for {folder}")

    folder.mkdir(parents=True, exist_ok=True)
    save_series(folder / "rv.dat", times, rv, settings["sigma_rv"], exptime, "RV in m/s")
    flux = 1.0 - blocked.max(axis=1)
    save_series(
        folder / "photometry.dat", times, flux, settings["sigma_plato"] * 1e-6,
        exptime, "relative flux",
    )

    # Select one sample per independent 0.5 km/s velocity interval in the paper.
    ccf_axis = axis[::4].copy()
    data = (observed / observed.max(axis=1, keepdims=True))[:, ::4].copy()
    master = (master / master.max())[::4]
    ccf = {
        "data": data,
        "errs": np.full_like(data, settings["sigma_espresso_pix"]),
        "ccf_master": np.broadcast_to(master, data.shape).copy(),
        "bjd": times.copy(),
        "exptime": np.full(times.size, exptime),
        "2nd_axis": ccf_axis,
        "jitter": -1,
        "offset": -1,
        "subset": -1,
    }
    with (folder / "ccf.pkl").open("wb") as stream:
        pickle.dump(ccf, stream, protocol=4)


def make_configuration(relative_case, system, star, out, exptime, observable, include_moon):
    planet = system["planet"]
    moon = system["moon"]
    ccf = out["ccf_variables"]
    planet_radius = planet["R_Rs"]
    model_settings = {
        key: out[key]
        for key in ("star_ngrid", "planet_ngrid", "moon_ngrid", "time_step",
                    "edge_subsamples", "edge_limb_cells", "cell_quad")
    }
    model_settings["exposure_time"] = exptime
    model_settings["orbital_parameters_of_planet"] = out["orbital_parameters_of_planet"]

    common = {
        "planets": {
            "b": {
                "orbit": "circular",
                "parametrization": "Standard_Tc",
                "use_time_inferior_conjunction": True,
                "use_scaled_semimajor_axis": True,
                "use_inclination": True,
                "boundaries": {
                    "Tc": [-0.15, 0.15],
                    "R_Rs": [0.8 * planet_radius, 1.2 * planet_radius],
                },
                # PyORBIT skips exactly zero coordinates in its starts mapping.
                "starts": {"Tc": planet["Tc"] + 1e-8, "R_Rs": planet_radius},
                "fixed": {k: v for k, v in planet.items() if k not in ("Tc", "R_Rs")}
                | {"Omega": 0.0},
            },
        },
        "star": {
            "star_parameters": {
                "convective_order": 0,
                "priors": {},
                "use_stellar_radius": True,
                "fixed": {
                    key: star[key]
                    for key in ("radius", "mass", "v_sini", "i_star",
                                "alpha_rotation", "macroturbulence")
                } | {
                    key: ccf[key] for key in ("natural_contrast", "natural_broadening")
                },
            },
            "limb_darkening": {
                "model": "ld_quadratic",
                "parametrization": "Standard",
                "fixed": dict(zip(("ld_c1", "ld_c2"), star["ld_coeff"])),
            },
        },
        "spectrograph": {
            "model": "spectrograph",
            "rv_min": ccf["rv_min"],
            "rv_max": ccf["rv_max"],
            "rv_step": 4 * ccf["rv_step"] if observable == "ccf" else ccf["rv_step"],
            "fixed": {"instrumental_broadening": ccf["instrumental_broadening"]},
        },
    }

    association = {"planets": ["b"], "limb_darkening": "limb_darkening"}
    if include_moon:
        moon_radius = moon["R_Rs"]
        common["exomoons"] = {
            "moon": {
                "orbit": "circular",
                "parametrization": "Standard_Tc",
                "boundaries": {
                    "em_Tc": [moon["Tc"] - 0.1 * moon["P"], moon["Tc"] + 0.1 * moon["P"]],
                    "em_R_Rs": [0.1 * moon_radius, 2.0 * moon_radius],
                },
                "starts": {"em_Tc": moon["Tc"], "em_R_Rs": moon_radius},
                "fixed": {f"em_{k}": v for k, v in moon.items() if k not in ("Tc", "R_Rs")},
            },
        }
        association["exomoon"] = "moon"

    def dataset(filename, kind, model, **options):
        return {
            "file": f"./{relative_case}/{filename}",
            "kind": kind,
            "models": [model],
            **options,
        }

    if observable == "rv_photometry":
        inputs = {
            "rv": dataset("rv.dat", "radial_velocities", "rm"),
            "photometry": dataset("photometry.dat", "photometry", "rm"),
        }
        models = {
            "rm": {
                "model": "rml_classic_exomoon" if include_moon else "rml_classic",
                "spectrograph": "spectrograph",
                **association,
                **model_settings,
            },
        }
    else:
        inputs = {"ccf": dataset("ccf.pkl", "spectral_profile", "rm", dataset_2d=True)}
        models = {
            "rm": {
                "model": "rml_fullmodel_exomoon" if include_moon else "rml_fullmodel_multiplanets",
                "spectrograph": "spectrograph",
                **association,
                **model_settings,
            },
        }

    hypothesis = "planet_moon" if include_moon else "planet"
    return {
        "output": f"{'_'.join(relative_case.parts)}_{observable}_{hypothesis}",
        "inputs": inputs,
        "common": common,
        "models": models,
        "parameters": {"reference_time": 0.0, "gpu": False},
        "solver": {
            "emcee": {
                "npop_mult": 4,
                "nsteps": 1000,
                "nburn": 200,
                "thin": 1,
                "starts_relative_dispersion": False,
            },
            "recenter_bounds": False,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    notebooks = args.source / "notebooks"
    settings = load_settings(notebooks)
    paths = sorted((notebooks / "results_paper").glob("*.p"))
    if not paths:
        raise FileNotFoundError(f"No simulation pickles in {notebooks / 'results_paper'}")

    for path in paths:
        match = RUN_NAME.fullmatch(path.stem)
        if match is None:
            raise ValueError(f"Unexpected simulation name: {path.name}")
        relative_case = Path(match["system"]) / match["case"]
        folder = args.output / relative_case
        system = settings["systems"][match["system"]]
        star = settings["make_star"](int(match["vsini"]) / 10, int(match["macro"]) / 10)
        with path.open("rb") as stream:
            run = pickle.load(stream)
        out = run["out"]
        if (
            out["macroturbulence"] != star["macroturbulence"]
            or out["orbital_parameters_of_planet"] != (match["onbary"] == "False")
        ):
            raise ValueError(f"Inconsistent settings in {path.name}")
        save_datasets(folder, run, settings)

        for observable in ("rv_photometry", "ccf"):
            for hypothesis, include_moon in (("planet", False), ("planet_moon", True)):
                config = make_configuration(relative_case, system, star, out,
                                            settings["exptime"], observable, include_moon)
                filename = folder / f"{observable}_{hypothesis}.yaml"
                filename.write_text(yaml.safe_dump(config, sort_keys=False), encoding="utf-8")

    print(f"Prepared {len(paths)} simulation cases in {args.output}")


if __name__ == "__main__":
    main()
