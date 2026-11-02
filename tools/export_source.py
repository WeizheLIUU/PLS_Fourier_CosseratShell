"""Export portable plugin source, excluding local results and compiled binaries."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path

PLUGIN = Path(__file__).resolve().parents[1]
MANIFEST = PLUGIN / "distribution_manifest.json"


def source_files():
    """Yield only reviewed files; missing entries are errors, never silent skips."""
    manifest = json.loads(MANIFEST.read_text())
    if manifest["schema"] != 1:
        raise ValueError("Unsupported distribution manifest")
    seen = set()
    for group in ("build_files", "runtime_files"):
        for name in manifest[group]:
            relative = Path(name)
            if (
                relative.is_absolute()
                or relative.as_posix() != name
                or any(part in {".", ".."} for part in relative.parts)
                or "\\" in name
                or ";" in name
                or name in seen
            ):
                raise ValueError(f"Invalid or duplicate distribution file: {name}")
            path = PLUGIN / relative
            if not path.is_file() or path.is_symlink() or path.resolve() != path:
                raise ValueError(f"Missing or linked distribution file: {name}")
            seen.add(name)
            yield path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    files = sorted(source_files())
    output = args.output.resolve()
    report_path = output.with_suffix(output.suffix + ".json")
    if output.is_relative_to(PLUGIN) or report_path.is_relative_to(PLUGIN):
        parser.error("Write the export outside the plugin source tree")
    if output.exists() or report_path.exists():
        parser.error("Output already exists; choose an unused temporary path")
    args.output = output
    args.output.parent.mkdir(parents=True, exist_ok=True)
    manifest = {}
    with tarfile.open(args.output, "w:gz") as archive:
        for path in files:
            name = path.relative_to(PLUGIN).as_posix()
            archive.add(path, arcname=f"ext/CosseratShell/{name}", recursive=False)
            manifest[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    report = dict(
        archive=args.output.name,
        files=manifest,
        sha256=hashlib.sha256(args.output.read_bytes()).hexdigest(),
        allowlist_sha256=hashlib.sha256(MANIFEST.read_bytes()).hexdigest(),
    )
    args.output.with_suffix(args.output.suffix + ".json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    print(f"{len(files)} files -> {args.output} ({args.output.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
