"""Load and resolve Snapseed annotation config / marker YAML paths."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from hkoca.config import annotation_config_path as packaged_config_path
from hkoca.config import snapseed_markers_path as packaged_markers_path

DEFAULT_RESOLUTIONS: tuple[float, ...] = (0.4, 0.6, 1.0)

DEFAULT_PARAMS: dict[str, Any] = {
    "seed": 42,
    "scanpy_verbosity": 1,
    "resolutions": list(DEFAULT_RESOLUTIONS),
    "hvg_n_top_genes": 3000,
    "pca_n_comps": 50,
    "neighbors_n_neighbors": 20,
    "neighbors_n_pcs": 30,
    "scale_max_value": 10,
    "normalize_target_sum": 10000,
    "save_plots": True,
    "dpi": 150,
    "skip_existing": True,
    "devkidcc": None,
    "devkidcc_threshold": 0.7,
}

# Tissues with packaged defaults. Other tissues run Snapseed with a user marker YAML.
TISSUE_PROFILES: dict[str, dict[str, Any]] = {
    "kidney": {"markers": packaged_markers_path, "devkidcc": True},
}


def load_yaml(path: Path | str) -> Any:
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def load_marker_hierarchy(path: Path | str | None = None) -> dict:
    markers_path = Path(path) if path else packaged_markers_path()
    data = load_yaml(markers_path)
    if not isinstance(data, dict) or not data:
        raise ValueError(f"Marker YAML is empty or invalid: {markers_path}")
    # Drop comment-only / non-dict leaves used as notes.
    cleaned = {k: v for k, v in data.items() if isinstance(v, dict)}
    if not cleaned:
        raise ValueError(f"No hierarchical marker entries found in: {markers_path}")
    return cleaned


def export_markers(dest: Path | str, *, source: Path | str | None = None) -> Path:
    """Copy marker YAML to an editable location (creates parent dirs)."""
    src = Path(source) if source else packaged_markers_path()
    dest_path = Path(dest).expanduser().resolve()
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    dest_path.write_text(src.read_text(encoding="utf-8"), encoding="utf-8")
    return dest_path


def _as_bool(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"1", "true", "yes", "y", "on"}


def _as_float_list(value: Any) -> list[float]:
    if value is None:
        return list(DEFAULT_RESOLUTIONS)
    if isinstance(value, (int, float)):
        return [float(value)]
    if isinstance(value, str):
        parts = [p.strip() for p in value.replace(";", ",").split(",") if p.strip()]
        return [float(p) for p in parts]
    return [float(v) for v in value]


def resolve_tissue(
    tissue: str | None,
    *,
    markers: Path | str | None = None,
    devkidcc: bool | None = None,
) -> tuple[str, Path, bool]:
    """Return (tissue, Snapseed marker YAML, run DevKidCC) for a tissue name.

    ``markers`` overrides the tissue default; ``devkidcc=None`` uses the tissue default.
    """
    name = str(tissue or "").strip().lower()
    known = ", ".join(sorted(TISSUE_PROFILES))
    if not name:
        raise ValueError(
            f"Tissue name is required for annotation (--tissue or 'tissue' in config). "
            f"Packaged profiles: {known}; other tissues need a Snapseed marker YAML (--markers)."
        )
    profile = TISSUE_PROFILES.get(name)
    if profile is None:
        if not markers:
            raise ValueError(
                f"No packaged Snapseed markers for tissue '{name}' (packaged: {known}). "
                "Provide a marker YAML with --markers."
            )
        if devkidcc:
            raise ValueError(f"DevKidCC classifies kidney cells only; disable it for tissue '{name}'.")
        return name, Path(markers), False
    marker_path = Path(markers) if markers else profile["markers"]()
    return name, marker_path, bool(profile["devkidcc"] if devkidcc is None else devkidcc)


def resolve_path(value: Any, base: Path) -> Path | None:
    if value is None or (isinstance(value, str) and not value.strip()):
        return None
    p = Path(str(value)).expanduser()
    if not p.is_absolute():
        p = (base / p).resolve()
    return p


def load_annotation_config(
    config_path: Path | str | None = None,
    *,
    working_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Return merged config dict with resolved paths and parameters."""
    cfg_path = Path(config_path).expanduser().resolve() if config_path else None
    raw: dict[str, Any] = {}
    if cfg_path and cfg_path.is_file():
        loaded = load_yaml(cfg_path) or {}
        if not isinstance(loaded, dict):
            raise ValueError(f"Config must be a mapping: {cfg_path}")
        raw = loaded
        base = cfg_path.parent
    else:
        base = Path(working_dir).expanduser().resolve() if working_dir else Path.cwd()

    if working_dir:
        base = Path(working_dir).expanduser().resolve()

    paths_raw = dict(raw.get("paths") or {})
    params = {**DEFAULT_PARAMS, **dict(raw.get("parameters") or {})}
    params["resolutions"] = _as_float_list(params.get("resolutions"))
    params["save_plots"] = _as_bool(params.get("save_plots"), True)
    params["skip_existing"] = _as_bool(params.get("skip_existing"), True)
    if params.get("devkidcc") is not None:
        params["devkidcc"] = _as_bool(params["devkidcc"])
    params["devkidcc_threshold"] = float(params.get("devkidcc_threshold") or 0.7)

    tissue = str(raw.get("tissue") or "").strip() or None
    output_dir = resolve_path(paths_raw.get("output_dir"), base) or (base / "annotation_results")
    annotated_subdir = str(paths_raw.get("annotated_subdir") or "annotated_obj")
    clustered_subdir = str(paths_raw.get("clustered_subdir") or "clustered_obj")
    plots_subdir = str(paths_raw.get("plots_subdir") or paths_raw.get("figures_subdir") or "plots")

    return {
        "config_path": cfg_path,
        "base_dir": base,
        "input": resolve_path(paths_raw.get("input"), base),
        "tissue": tissue,
        "markers": resolve_path(paths_raw.get("markers"), base),
        "output_dir": output_dir,
        "annotated_dir": output_dir / annotated_subdir,
        "clustered_dir": output_dir / clustered_subdir,
        "plots_dir": output_dir / plots_subdir,
        "parameters": params,
    }
