"""Pipeline config: shared defaults + per-target table (targets.csv).

targets.csv columns
  required: source_fits_path, pa_deg_initial, x_cen_initial, vsys_initial (blank -> estimated)
  optional: source_name  (default: FITS file name without .fits / .image)
            r_interp     radius [arcsec] of the circular fit region (= MirrorProcessingConfig.inp_max;
                         a column named `inp_max` is also accepted)
            n_points     grid points across the diameter of the fit region
            vec_offsets  velocity offsets [km/s] from vsys_initial used in the fit, either
                           "start:stop:step"  (stop included), e.g. -1.4:-0.2:0.2
                           "a;b;c;..."        explicit list,    e.g. -2.0;-1.8;-1.0;-0.8
  A blank optional cell (or a missing column) falls back to MIRROR_DEFAULT_PARAMS below.
  Relative source_fits_path is resolved relative to the CSV's folder. Lines starting with "#"
  are ignored. Rows that cannot be parsed are skipped with a warning; if the same source_name
  appears twice, the later row wins.
"""

import csv
import warnings
from pathlib import Path

import numpy as np

from mirrordisk.workflows import (
    ChannelMapConfig,
    HtmlConfig,
    MirrorProcessingConfig,
    ResidualAnalysisConfig,
    build_mirror_paths,
)


DEFAULT_OUTPUT_ROOT = Path("/Volumes/T7 Shield/exoalma_for_code/output")
DEFAULT_TARGETS_CSV = Path(__file__).with_name("targets.csv")

# Common mirror-fitting defaults shared across targets.
MIRROR_DEFAULT_PARAMS = {
    "run_optimization": True,
    "inp_max": 6.0,
    "n_points": 120,
    "vec_offsets": np.array([-1.4, -1.2, -1.0, -0.8, -0.6, -0.4, -0.2]),
}

CHANNEL_MAP_PARAMS = {
    "dv": 0.1,
    "vlim": 2.5,
    "plot_lim": 7.5,
    "font_size": 22,
    "axes_labelsize": 22,
}

HTML_PARAMS = {
    "skip1": 3,
    "skip2": 1,
    "vlim": 2.5,
    "plot_lim": 5.0,
    "contour_sigma": 6.5,
}

RESIDUAL_ANALYSIS_PARAMS = {
    "skip1": 1,
    "skip2": 1,
    "vlim": 2.5,
    "min_npix": 1000,
    "nsigma": 5,
    "plot_lim": 5.0,
}

DEFAULT_DATASET = "J1615"


def parse_vec_offsets(text: str) -> np.ndarray:
    """"-1.4:-0.2:0.2" -> [-1.4, -1.2, ..., -0.2] (stop included); "-2;-1.8;-1" -> list."""
    text = text.strip()
    if ":" in text:
        start, stop, step = (float(t) for t in text.split(":"))
        if step == 0 or (stop - start) * step < 0:
            raise ValueError(f"bad vec_offsets range '{text}'")
        n = int(np.floor((stop - start) / step + 1e-9)) + 1
        return np.round(start + step * np.arange(n), 10)
    values = [float(t) for t in text.replace(",", ";").split(";") if t.strip()]
    if not values:
        raise ValueError(f"empty vec_offsets '{text}'")
    return np.array(values)


# Optional per-target CSV columns -> (MIRROR_DEFAULT_PARAMS key, parser)
OVERRIDE_COLUMNS = {
    "r_interp": ("inp_max", float),
    "inp_max": ("inp_max", float),
    "n_points": ("n_points", lambda t: int(float(t))),
    "vec_offsets": ("vec_offsets", parse_vec_offsets),
}


def _name_from_fits(path: Path) -> str:
    name = path.name
    for suffix in (".fits", ".image"):
        name = name.removesuffix(suffix)
    return name


def load_targets(targets_csv: str | Path = DEFAULT_TARGETS_CSV) -> dict[str, dict[str, object]]:
    targets_csv = Path(targets_csv).resolve()
    datasets: dict[str, dict[str, object]] = {}
    with targets_csv.open(newline="", encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    # (line number, text) of non-comment, non-blank lines; the first one is the header.
    numbered = [(i + 1, line) for i, line in enumerate(lines) if line.strip() and not line.lstrip().startswith("#")]
    reader = csv.DictReader([line for _, line in numbered])
    for (lineno, _), row in zip(numbered[1:], reader):
        try:
            fits_path = Path(row["source_fits_path"].strip())
            if not fits_path.is_absolute():
                fits_path = targets_csv.parent / fits_path
            source_name = (row.get("source_name") or "").strip() or _name_from_fits(fits_path)
            vsys = (row.get("vsys_initial") or "").strip()
            entry = {
                "source_fits_path": fits_path,
                "pa_deg_initial": float(row["pa_deg_initial"]),
                "x_cen_initial": float(row["x_cen_initial"]),
                "vsys_initial": None if vsys == "" else float(vsys),
                "overrides": {
                    key: parse(row[column].strip())
                    for column, (key, parse) in OVERRIDE_COLUMNS.items()
                    if (row.get(column) or "").strip()
                },
            }
        except (KeyError, ValueError, TypeError, AttributeError) as exc:
            warnings.warn(f"{targets_csv.name} line {lineno}: skipped ({exc}): {row}")
            continue
        datasets[source_name] = entry
    return datasets


def list_datasets(targets_csv: str | Path = DEFAULT_TARGETS_CSV) -> list[str]:
    return sorted(load_targets(targets_csv))


def make_configs(
    dataset_name: str = DEFAULT_DATASET,
    output_root: str | Path = DEFAULT_OUTPUT_ROOT,
    targets_csv: str | Path = DEFAULT_TARGETS_CSV,
) -> dict[str, object]:
    datasets = load_targets(targets_csv)
    if dataset_name not in datasets:
        available = ", ".join(sorted(datasets))
        raise KeyError(f"Unknown dataset '{dataset_name}'. Available datasets: {available}")

    dataset_row = datasets[dataset_name]
    output_root_path = Path(output_root)
    mirror_params = {
        **MIRROR_DEFAULT_PARAMS,
        **dataset_row["overrides"],
        "source_name": dataset_name,
        "source_fits_name": Path(dataset_row["source_fits_path"]).name,
        "pa_deg_initial": dataset_row["pa_deg_initial"],
        "x_cen_initial": dataset_row["x_cen_initial"],
        "vsys_initial": dataset_row["vsys_initial"],
    }
    offsets = np.asarray(mirror_params["vec_offsets"], dtype=float)
    if np.any(offsets > 0):
        # Each channel v is compared with the mirrored channel 2*vsys - v, so negative offsets
        # alone already use both sides; positive ones just re-count the same channel pairs.
        warnings.warn(
            f"{dataset_name}: vec_offsets contain positive values {offsets[offsets > 0].tolist()}; "
            "negative offsets alone already cover both sides (v and 2*vsys - v), "
            "positive ones only duplicate the same channel pairs."
        )
    mirror_config = MirrorProcessingConfig(**mirror_params)
    channel_map_config = ChannelMapConfig(**CHANNEL_MAP_PARAMS)
    html_config = HtmlConfig(**HTML_PARAMS)
    residual_analysis_config = ResidualAnalysisConfig(**RESIDUAL_ANALYSIS_PARAMS)

    source_fits = Path(dataset_row["source_fits_path"])
    mirror_dir = output_root_path / "result" / "mirror"
    mirror_paths = build_mirror_paths(source_fits, mirror_dir)

    return {
        "source_name": mirror_config.source_name,
        "source_fits": source_fits,
        "mirror_config": mirror_config,
        "channel_map_config": channel_map_config,
        "html_config": html_config,
        "residual_analysis_config": residual_analysis_config,
        "output_root": output_root_path,
        "mirror_dir": mirror_dir,
        "mirror_paths": mirror_paths,
        "channel_map_dir": output_root_path / "result" / "channel_maps" / mirror_config.source_name,
        "moment_dir": output_root_path / "moms",
        "html_dir": output_root_path / "html",
    }
