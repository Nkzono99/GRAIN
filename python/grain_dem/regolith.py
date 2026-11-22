# SPDX-License-Identifier: MPL-2.0
"""Offline access to the bundled Apollo CT models (no shape extras required)."""
from importlib.resources import files
import json
from pathlib import Path
import tempfile


def resources():
    return files("grain_dem").joinpath("data", "regolith")


def catalog():
    """Return independent metadata records for all bundled measured grains."""
    return json.loads(resources().joinpath("library.json").read_text(encoding="utf-8"))


def _copy_tree(source, target):
    target.mkdir()
    for entry in source.iterdir():
        destination = target / entry.name
        if entry.is_dir():
            _copy_tree(entry, destination)
        else:
            destination.write_bytes(entry.read_bytes())


def export_models(output, model="all"):
    """Export models and notices to a new directory; never alter installed data.

    A single model is exported directly into output. For 'all', the output
    contains the catalog and one subdirectory per model.
    """
    entries = catalog()
    if model != "all" and model not in {entry["directory"] for entry in entries}:
        raise ValueError(f"Unknown bundled model: {model}")
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".grain-models-", dir=output.parent) as temporary:
        stage = Path(temporary) / "models"
        _copy_tree(resources() if model == "all" else resources().joinpath(model), stage)
        if model != "all":
            for name in ("LICENSE.txt", "CITATION.txt", "README.txt"):
                (stage / name).write_bytes(resources().joinpath(name).read_bytes())
        # Renaming a populated stage avoids publishing partial exports.
        if output.exists():
            raise FileExistsError(f"Output already exists: {output}")
        stage.rename(output)
    return output


def add_parser(commands):
    parser = commands.add_parser("models", help="list, export or convert reusable regolith models")
    sub = parser.add_subparsers(dest="model_command", required=True)
    listing = sub.add_parser("list", help="list the 24 bundled Apollo models")
    listing.add_argument("--json", action="store_true")
    export = sub.add_parser("export", help="export a model or all models with their notices")
    export.add_argument("model", help="model ID (e.g. compact-01) or all")
    export.add_argument("--output", type=Path, required=True)
    convert = sub.add_parser("convert", help="convert local STL/STL.gz to OBJ and rigid clump")
    convert.add_argument("input", type=Path)
    convert.add_argument("--output", type=Path, required=True)
    convert.add_argument("--units", choices=("m", "mm", "um"), required=True)
    convert.add_argument("--spheres", type=int, default=24)
    convert.add_argument("--resolution", type=int, default=100)
    convert.add_argument("--display-faces", type=int, default=400)
    convert.add_argument("--source", help="source URL or DOI for a new input")
    convert.add_argument("--license-file", type=Path, help="terms to retain for a new input")
    levelset = sub.add_parser("levelset", help="build level-set (GRAINLS1) shapes from bundled models (needs scipy)")
    levelset.add_argument("model", help="model ID (e.g. compact-01) or all")
    levelset.add_argument("--output", type=Path, required=True)
    levelset.add_argument("--pitch", type=float, default=0.02, help="grid pitch in equivalent radii")
    levelset.add_argument("--margin", type=float, default=0.1, help="grid margin around the surface")
    levelset.add_argument("--spacing", type=float, default=0.05, help="surface node spacing")
    levelset.add_argument("--processes", type=int, default=1)


def dispatch(args):
    if args.model_command == "list":
        entries = catalog()
        if args.json:
            print(json.dumps(entries, indent=2))
        else:
            print("ID             group       source diameter (um)  proxy spheres")
            for entry in entries:
                print(f"{entry['directory']:14} {entry['group']:11} "
                      f"{entry['table_diameter_um']:20.3f}  {entry['fitting']['spheres']}")
    elif args.model_command == "export":
        print(export_models(args.output, args.model))
    elif args.model_command == "levelset":
        from .levelset import build_library
        print(build_library(args.output, args.model, pitch=args.pitch, margin=args.margin,
                            spacing=args.spacing, processes=args.processes))
    else:
        from .shape_conversion import convert_stl
        convert_stl(args.input, args.output, units=args.units, spheres=args.spheres,
                    resolution=args.resolution, display_faces=args.display_faces,
                    source=args.source, license_file=args.license_file)
        print(args.output)
    return 0
