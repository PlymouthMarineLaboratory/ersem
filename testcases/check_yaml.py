#!/usr/bin/env python3
"""Check testcase YAML files.

Each file must:
- be parseable by PyYAML;
- contain no duplicate keys. PyYAML and FABM silently keep the last value, so a
  duplicated key loses the first setting (e.g. P4 in the 26.02 testcases had
  xqcpx twice, so xqcnx fell back to its default);
- have each sediment layer depth set by at most one solute (see
  check_layer_depth_drivers).
"""

import argparse
import sys
from pathlib import Path

try:
    import yaml
except ImportError:
    sys.stderr.write(
        "PyYAML is required. Install it with: python -m pip install PyYAML\n"
    )
    sys.exit(2)


YAML_PATTERNS = ("*.yaml", "*.yml", "*.yaml.template", "*.yml.template")

# Number of sediment layers in ersem/benthic_column_dissolved_matter
# (src/benthic_column_dissolved_matter.F90: integer, parameter :: nlayers = 3).
BENTHIC_NLAYERS = 3
LAYER_DEPTH_NAMES = {1: "D1m", 2: "D2m"}


class UniqueKeyLoader(yaml.SafeLoader):
    """SafeLoader that raises an error on duplicate mapping keys."""

    def construct_mapping(self, node, deep=False):
        seen = {}
        for key_node, _ in node.value:
            key = self.construct_object(key_node, deep=deep)
            try:
                first = seen.get(key)
            except TypeError:  # unhashable key; left to the standard loader
                continue
            if first is not None:
                raise yaml.constructor.ConstructorError(
                    "while constructing a mapping",
                    node.start_mark,
                    f"found duplicate key {key!r} (first defined on line {first})",
                    key_node.start_mark,
                )
            seen[key] = key_node.start_mark.line + 1
        return super().construct_mapping(node, deep=deep)


def check_layer_depth_drivers(path, data):
    """Check that each sediment layer depth is set by at most one solute.

    In ersem/benthic_column_dissolved_matter, a solute with last_layer below the
    deepest layer also relaxes the depth of the bottom interface of that layer
    (D1m for last_layer 1, D2m for last_layer 2). That is intended for oxygen (D1m)
    and nitrate (D2m) only. If two solutes set the same depth, it settles between
    their targets. In the 26.02 N2O testcase, G5 (benthic N2O, last_layer: 2) pulled
    D2m to the bottom of the sediment column and trapped phosphate in the sediment.
    """
    if not isinstance(data, dict) or not isinstance(data.get("instances"), dict):
        return None
    drivers = {}
    for name, instance in data["instances"].items():
        if not isinstance(instance, dict):
            continue
        if instance.get("model") != "ersem/benthic_column_dissolved_matter":
            continue
        if instance.get("use", True) is False:
            continue
        parameters = instance.get("parameters") or {}
        last_layer = parameters.get("last_layer", BENTHIC_NLAYERS)
        if last_layer != BENTHIC_NLAYERS:
            drivers.setdefault(last_layer, []).append(name)
    problems = [
        f"depth of sediment layer {layer} ({LAYER_DEPTH_NAMES.get(layer, '?')}) is set "
        f"by more than one solute (last_layer: {layer} in {', '.join(names)}); "
        "only one solute per layer should set last_layer"
        for layer, names in sorted(drivers.items(), key=lambda item: str(item[0]))
        if len(names) > 1
    ]
    if problems:
        return f"{path}: " + "; ".join(problems)
    return None


def iter_yaml_files(paths):
    seen = set()

    for path in paths:
        path = path.resolve()
        if path.is_dir():
            candidates = (
                candidate
                for pattern in YAML_PATTERNS
                for candidate in path.rglob(pattern)
            )
        elif path.is_file():
            candidates = (path,)
        else:
            raise FileNotFoundError(path)

        for candidate in candidates:
            if candidate.is_file() and candidate not in seen:
                seen.add(candidate)
                yield candidate


def format_yaml_error(path, error):
    mark = getattr(error, "problem_mark", None)
    if mark is not None:
        location = f"{path}:{mark.line + 1}:{mark.column + 1}"
    else:
        location = str(path)

    problem = getattr(error, "problem", None)
    if problem:
        return f"{location}: {problem}"
    return f"{location}: {error}"


def check_yaml(path):
    try:
        with path.open("r", encoding="utf-8") as stream:
            data = yaml.load(stream, Loader=UniqueKeyLoader)
    except yaml.YAMLError as error:
        return format_yaml_error(path, error)
    except OSError as error:
        return f"{path}: {error}"
    return check_layer_depth_drivers(path, data)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Check that testcase YAML files can be parsed by PyYAML, contain no "
            "duplicate keys, and set each sediment layer depth by one solute only."
        )
    )
    parser.add_argument(
        "paths",
        nargs="*",
        type=Path,
        default=[Path(__file__).resolve().parent],
        help="YAML files or directories to check; defaults to this script's directory.",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Print each file as it is successfully parsed.",
    )
    args = parser.parse_args()

    try:
        paths = sorted(iter_yaml_files(args.paths))
    except FileNotFoundError as error:
        print(f"Path does not exist: {error}", file=sys.stderr)
        return 2

    if not paths:
        print("No YAML files found.", file=sys.stderr)
        return 2

    failures = []
    for path in paths:
        error = check_yaml(path)
        if error is None:
            if args.verbose:
                print(f"OK {path}")
        else:
            failures.append(error)
            print(f"FAILED {error}", file=sys.stderr)

    checked = len(paths)
    if failures:
        print(f"Checked {checked} YAML files: {len(failures)} failed.", file=sys.stderr)
        return 1

    print(f"Checked {checked} YAML files: all OK.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
